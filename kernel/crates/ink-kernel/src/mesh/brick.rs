use super::contour::{EDGES, REFINE_STEPS, face_center, face_key, faces, patches, qef, refine_crossings};
use super::proof::{CROSSED, Proofs, unshown};
use super::report::Ran;
use crate::octree::{Cell, Grid};
use ink_core::V3;
use ink_core::eval::{Ctx, eval_grads, eval_interval, eval_points};
use ink_core::interval::I;
use ink_core::sign::{drawn, inside};
use ink_core::tape::{Pass, Tape};
use std::collections::HashMap;
use std::sync::Arc;
use std::sync::atomic::{AtomicUsize, Ordering::Relaxed};

pub(super) const B: i64 = 8;
pub(super) const N: usize = B as usize + 1;

pub(super) struct Brick {
    pub(super) i0: [i64; 3],
    pub(super) vals: Vec<f64>,
    pub(super) patches: Vec<([i64; 3], u16, V3, V3)>,
    pub(super) open: Vec<(u16, u8)>,
    pub(super) zeros: Vec<V3>,
    pub(super) thin: Vec<f64>,
    pub(super) tape: Option<Arc<Tape>>,
    pub(super) untried: Vec<(u16, u8)>,
}

#[inline]
pub(super) fn vidx(i: usize, j: usize, k: usize) -> usize {
    ink_core::grid::index([i, j, k], [N; 3])
}

pub(super) fn cell_of(i0: [i64; 3], k: u16) -> [i64; 3] {
    let (b, k) = (B as u16, k);
    [i0[0] + (k % b) as i64, i0[1] + (k / b % b) as i64, i0[2] + (k / (b * b)) as i64]
}

#[allow(clippy::too_many_arguments)]
pub(super) fn brick(
    tape: &Arc<Tape>,
    whole: &Tape,
    ctx: &Ctx,
    grid: &Grid,
    c: Cell,
    meshed: Option<&(dyn Fn([i64; 3]) -> bool + Sync)>,
    (sampled, most): (&AtomicUsize, usize),
    ran: Option<&Ran>,
    root_focused: bool,
) -> Option<Brick> {
    let check = ran.is_some();
    let own = grid.cell_box(c);
    let near = {
        let mut ch = vec![ink_core::tape::BOTH; tape.len()];
        eval_interval(tape, ctx, own, Some(&mut ch));
        let near = if ch.iter().any(|&x| x != ink_core::tape::BOTH) { Arc::new(tape.simplify(&ch)) } else { tape.clone() };
        let simplified = if Arc::ptr_eq(&near, tape) { 0 } else { tape.simplify_work(&near) };
        _ = ran.map(|r| r.boxes.fetch_add(tape.work(Pass::Box) + simplified, Relaxed));
        near
    };
    let count = |points: usize, grads: usize, t: &Tape| _ = ran.map(|r| r.points.fetch_add(points * t.work(Pass::Point) + grads * t.work(Pass::Gradient), Relaxed));
    let zeros_ran = |vals: &[f64]| {
        let z = vals.iter().filter(|v| **v == 0.0).count();
        count(2 * z, z, tape);
        _ = ran.map(|r| r.boxes.fetch_add(4 * z * tape.work(Pass::Box), Relaxed));
    };
    let i0 = c.i;
    let mut pts = Vec::with_capacity(N * N * N);
    for k in 0..N {
        for j in 0..N {
            for i in 0..N {
                pts.push(grid.pos([i0[0] + i as i64, i0[1] + j as i64, i0[2] + k as i64]));
            }
        }
    }
    let meshed_given = meshed.is_some();
    let cells_meshed: Vec<bool> =
        (0..(B * B * B) as usize).map(|q| meshed.is_none_or(|m| m([i0[0] + q as i64 % B, i0[1] + q as i64 / B % B, i0[2] + q as i64 / (B * B)]))).collect();
    let meshed = |c: [usize; 3]| cells_meshed[c[0] + B as usize * (c[1] + B as usize * c[2])];
    let mut corner = vec![false; N * N * N];
    for (q, _) in cells_meshed.iter().enumerate().filter(|m| *m.1) {
        let (i, j, k) = (q % B as usize, q / B as usize % B as usize, q / (B * B) as usize);
        for c in 0..8 {
            corner[vidx(i + (c & 1), j + ((c >> 1) & 1), k + ((c >> 2) & 1))] = true;
        }
    }
    let at: Vec<usize> = (0..N * N * N).filter(|&q| corner[q]).collect();
    if at.is_empty() || sampled.fetch_add(at.len(), Relaxed) + at.len() > most {
        return None;
    }
    let taken: Vec<V3> = at.iter().map(|&q| pts[q]).collect();
    let mut got = Vec::new();
    eval_points(&near, ctx, &taken, &mut got);
    count(taken.len(), 0, &near);
    let held: [I; 3] = std::array::from_fn(|a| I::new(pts[0][a] - 0.5 * grid.h, pts[pts.len() - 1][a] + 0.5 * grid.h));
    let within = Some((held, whole));
    zeros_ran(&got);
    let mut zeros = drawn(tape, ctx, &taken, &mut got, within);
    if !check {
        zeros.clear();
    }
    let mut vals = vec![f64::NAN; N * N * N];
    for (&q, v) in at.iter().zip(got) {
        vals[q] = v;
    }
    let mut mixed: Vec<([usize; 3], [bool; 8])> = Vec::new();
    let mut face_keys: HashMap<([i64; 3], usize), usize> = HashMap::new();
    let mut centers: Vec<V3> = Vec::new();
    for k in 0..B as usize {
        for j in 0..B as usize {
            for i in 0..B as usize {
                if !meshed([i, j, k]) {
                    continue;
                }
                let corner = |c: usize| vals[vidx(i + (c & 1), j + ((c >> 1) & 1), k + ((c >> 2) & 1))];
                let ins: [bool; 8] = std::array::from_fn(|c| inside(corner(c)));
                if ins.iter().all(|&v| v) || ins.iter().all(|&v| !v) {
                    continue;
                }
                for f in faces() {
                    let r = f.ring.map(|c| ins[c]);
                    if r[0] == r[2] && r[1] == r[3] && r[0] != r[1] {
                        let key = face_key([i0[0] + i as i64, i0[1] + j as i64, i0[2] + k as i64], f);
                        face_keys.entry(key).or_insert_with(|| {
                            centers.push(face_center(grid, key));
                            centers.len() - 1
                        });
                    }
                }
                mixed.push(([i, j, k], ins));
            }
        }
    }
    let (mut open, mut thin, mut searched, mut untried) = (Vec::new(), Vec::new(), None, Vec::new());
    if let Some(ran) = ran {
        let mut crossed = vec![false; (B * B * B) as usize];
        for (c, _) in &mixed {
            crossed[c[0] + B as usize * (c[1] + B as usize * c[2])] = true;
        }
        let mut p = Proofs { settled: !zeros.is_empty(), meshed: meshed_given.then_some(&cells_meshed[..]), root_focused, ..Default::default() };
        unshown(tape, ctx, grid, &pts, &vals, &crossed, [0; 3], B as usize, false, false, 16, &mut p);
        ran.tapes.fetch_add(p.tapes, Relaxed);
        ran.boxes.fetch_add(p.read, Relaxed);
        p.open.sort_unstable_by_key(|o| o.0);
        (open, thin) = p.open.into_iter().map(|(k, state, t)| ((k, state), t)).unzip();
        untried = p.untried;
        searched = (open.iter().any(|o: &(u16, u8)| o.1 & CROSSED == 0) || !untried.is_empty()).then(|| tape.clone());
    }
    if mixed.is_empty() {
        thin.resize(open.len(), 0.0);
        return (!open.is_empty() || !zeros.is_empty()).then(|| Brick { i0, vals: Vec::new(), patches: Vec::new(), open, zeros, thin, tape: searched, untried });
    }
    let mut center_vals = Vec::new();
    eval_points(&near, ctx, &centers, &mut center_vals);
    count(centers.len(), 0, &near);
    zeros_ran(&center_vals);
    let open_centres = drawn(tape, ctx, &centers, &mut center_vals, within);
    if check {
        zeros.extend(open_centres);
    }

    let mut owners: Vec<([i64; 3], u16, usize, usize)> = Vec::new();
    let mut brackets: Vec<(V3, f64, V3, f64)> = Vec::new();
    for ([i, j, k], ins) in &mixed {
        let cell = [i0[0] + *i as i64, i0[1] + *j as i64, i0[2] + *k as i64];
        let corner = |c: usize| vidx(i + (c & 1), j + ((c >> 1) & 1), k + ((c >> 2) & 1));
        let fc = |fi: usize| inside(center_vals[face_keys[&face_key(cell, &faces()[fi])]]);
        for mask in patches(ins, fc) {
            let start = brackets.len();
            for (e, &(a, b)) in EDGES.iter().enumerate() {
                if mask & (1 << e) == 0 {
                    continue;
                }
                let (a, b) = (corner(a), corner(b));
                let (pa, va, pb, vb) = (pts[a], vals[a], pts[b], vals[b]);
                brackets.push(if inside(va) { (pa, va, pb, vb) } else { (pb, vb, pa, va) });
            }
            owners.push((cell, mask, start, brackets.len() - start));
        }
    }
    let (cross, steps) = refine_crossings(&near, Some((own, whole)), ctx, &mut brackets);
    if check {
        zeros.extend(steps);
    }
    let grads = eval_grads(&near, ctx, &cross);
    count(brackets.len() * REFINE_STEPS, cross.len(), &near);
    let placed: Vec<(V3, V3)> = owners.iter().map(|&(cell, _, s, n)| qef(&cross[s..s + n], &grads[s..s + n], grid.pos(cell), grid.h)).collect();
    let patches = owners.iter().zip(placed).map(|(&(cell, mask, _, _), (v, q))| (cell, mask, v, q)).collect();
    thin.resize(open.len(), 0.0);
    Some(Brick { i0, vals, patches, open, zeros, thin, tape: searched, untried })
}
