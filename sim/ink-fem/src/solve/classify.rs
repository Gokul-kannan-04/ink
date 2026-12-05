//! Cells classified on the grid, then split where a feature (material, air, or a property step)
//! is thinner than THIN cells across, to MAX_DEPTH; one still left decides no claim.
//! An oblique or curved material interface errs independent of cell size, so its claims stay unknown.

use crate::cells::{AIR, ALL, K, MATERIAL, MAX_DEPTH, MIN_FRACTION, PROPERTY, THIN, cell_box, place, sample_chords};
use crate::element::sample_xi;
use crate::eval::{Ctx, eval_interval, eval_points};
use crate::occupancy::{Classified, SECANT_STEPS, at_xi, center};
use crate::octree::{Cell, descend};
use crate::report::{NamedMessage, Subject};
use crate::tape::Tape;
use crate::{Boundary, Refinement, RegionSel};
use crate::{memory, slivers};
use ink_core::{V3, eval, interval, v3};
use ink_kernel::mesh::find;
use rayon::prelude::*;
use std::collections::BTreeMap;
use std::sync::Arc;

use super::SolveError;
use super::study::Study;

/// The cells, sorted; whether the memory warning was said; missed material that changes how
/// the part connects (`slivers`); else where the walk took missed material as the part's own.
pub(super) fn classify(st: &Study) -> (Vec<Classified>, bool, Option<(V3, String)>, CellMisses) {
    let Study { s, ctx, h, ref grid, root, .. } = *st;
    enum Out {
        Block(Cell),
        Cut(Vec<Classified>),
    }
    let to_walk: std::sync::Mutex<Vec<([i64; 3], V3, [interval::I; 3], Arc<Tape>)>> = std::sync::Mutex::new(Vec::new());
    let absent = std::sync::Mutex::new(Vec::new());
    let masks: std::sync::Mutex<std::collections::HashMap<[i64; 3], u64>> = std::sync::Mutex::new(std::collections::HashMap::new());
    let out: Vec<Out> = descend(
        &s.shape,
        ctx,
        grid,
        root,
        1,
        &|t: &Arc<Tape>, c| {
            if !st.in_grid(c.i) {
                return None;
            }
            let ctr = center(grid, c.i);
            let (pts, occ, material) = st.sampled(t, ctr, h);
            if let Some(p) = slivers::ThinBranch::missed_in(&st.thin_branches, &s.shape, t, ctx, ctr, h, &pts, &st.xis, &occ) {
                absent.lock().unwrap().push(((c.i, 0, [0; 3]), p));
            }
            if material != u64::MAX || occ.iter().any(|o| o.0 < 1.0) {
                to_walk.lock().unwrap().push((c.i, ctr, grid.cell_box(c), t.clone()));
            }
            if material == 0 {
                return None;
            }
            masks.lock().unwrap().insert(c.i, material);
            // Every sample whole is a full cell: intervals cannot prove one whose side lies on the
            // face (the field reaches 0 there), and cut-cell moments would only approximate it.
            if occ.iter().all(|&(o, _, _)| o == 1.0) {
                return Some(Out::Block(c));
            }
            Some(Out::Cut(with_property(st, st.pieces_of(t, c.i, 0, [0; 3], h, &pts, &occ, material), ctr, h, 0)))
        },
        &|_: &Arc<Tape>, c| Some(Out::Block(c)),
    );

    let masks = masks.into_inner().unwrap();
    let full: std::collections::HashMap<[i64; 3], i64> = out.iter().filter_map(|o| if let Out::Block(b) = o { Some((b.i, b.size)) } else { None }).collect();
    let sizes: Vec<i64> = full.values().copied().collect::<std::collections::BTreeSet<_>>().into_iter().collect();
    let in_full = |i: [i64; 3]| sizes.iter().any(|&z| full.get(&i.map(|v| v - v.rem_euclid(z))).is_some_and(|&b| b == z));
    let seen = |i: [i64; 3]| masks.contains_key(&i) || in_full(i);
    let cell_bits = |c: [i64; 3]| masks.get(&c).copied().unwrap_or(if in_full(c) { u64::MAX } else { 0 });
    let lat = slivers::Lattice { o: center(grid, [0; 3]).map(|v| v - 0.5 * h), s: h / 4.0, cell: &cell_bits, shape: &s.shape, planes: slivers::Planes::new() };
    // Grid order, not descent order: what is said is the same on any number of threads.
    let mut to_walk = to_walk.into_inner().unwrap();
    to_walk.sort_unstable_by_key(|w| w.0);
    let walk = |(i, ctr, cell, t): &([i64; 3], V3, [interval::I; 3], Arc<Tape>), on: bool| slivers::missed_in_cell(t, ctx, *i, *ctr, *cell, h, &lat, on);
    let walked: Vec<slivers::Missed> = to_walk.par_iter().map(|w| walk(w, false)).collect();
    let missed: Vec<([i64; 3], V3)> = to_walk.iter().zip(&walked).filter_map(|(w, m)| m.found.first().map(|&at| (w.0, at))).collect();
    let missed_at = slivers::changes_connection(missed, &seen).map(|(_, at, what)| (at, what));
    // A find sorted as a tip ended its cell's walk, so that cell is walked again past all it finds.
    let taken: Vec<V3> = if missed_at.is_some() {
        Vec::new()
    } else {
        let all = |m: slivers::Missed| m.found.into_iter().chain(m.joined);
        to_walk.par_iter().zip(walked).flat_map_iter(|(w, m)| if m.found.is_empty() { all(m) } else { all(walk(w, true)) }).collect()
    };
    let mut classified: Vec<Classified> = Vec::new();
    let mut blocks = Vec::new();
    for o in out {
        match o {
            Out::Cut(c) => classified.extend(c),
            Out::Block(b) => blocks.push(b),
        }
    }
    let cut = classified.iter().filter(|c| c.frac >= MIN_FRACTION).count() as f64;
    let said = memory::warn(s, h, memory::Cells { full: blocks.iter().map(|b| b.size.pow(3) as f64).sum(), cut, surface: cut }, false);
    let full: Vec<Classified> = blocks
        .par_iter()
        .flat_map_iter(|b| {
            let mut v = Vec::new();
            for z in 0..b.size {
                for y in 0..b.size {
                    for x in 0..b.size {
                        let idx = [b.i[0] + x, b.i[1] + y, b.i[2] + z];
                        if st.in_grid(idx) {
                            v.push((idx, [0; 3], center(grid, idx)));
                        }
                    }
                }
            }
            whole_cells(st, &v, h, 0)
        })
        .collect();
    classified.extend(full);
    classified.par_sort_unstable_by_key(|c| st.order(c));
    (classified, said, missed_at, CellMisses { taken, branches: absent.into_inner().unwrap().into_iter().collect() })
}

/// Cut pieces carry the cell's property flags; an unconfirmed piece never counts its property resolved.
fn with_property(st: &Study, mut kept: Vec<Classified>, ctr: V3, size: f64, level: u8) -> Vec<Classified> {
    let (thin, resolved) = st.property(ctr, size, level);
    for k in &mut kept {
        k.thin |= thin;
        k.resolved |= if k.unconfirmed_material { resolved & !PROPERTY } else { resolved };
    }
    kept
}

fn whole_cells(st: &Study, cells: &[([i64; 3], [u16; 3], V3)], size: f64, level: u8) -> Vec<Classified> {
    let pts: Vec<V3> = cells.iter().map(|c| c.2).collect();
    let measured = st.full_cells(&pts, size);
    cells
        .iter()
        .zip(st.coef_at(&pts).into_iter().zip(st.nu_at(&pts)))
        .zip(measured)
        .map(|(((idx, sub, ctr), (coef, nu)), (thin, resolved, thinnest))| {
            let (pt, pr) = st.property(*ctr, size, level);
            Classified {
                idx: *idx,
                frac: 1.0,
                coef,
                nu,
                moments: None,
                tape: None,
                mask: ALL,
                thin: thin | pt,
                resolved: resolved | pr,
                unconfirmed_material: false,
                level,
                sub: *sub,
                thinnest,
                lam: None,
            }
        })
        .collect()
}

pub(super) fn key(c: &Classified) -> ([i64; 3], u8, [u16; 3]) {
    (c.idx, c.level, c.sub)
}

type BranchMisses = BTreeMap<([i64; 3], u8, [u16; 3]), V3>;

pub(super) struct CellMisses {
    pub(super) taken: Vec<V3>,
    pub(super) branches: BranchMisses,
}

/// The cells split into an octree where thin; whether the budget stopped splitting short;
/// where a parent sample saw material its children miss, and any unrepresented branch.
pub(super) fn refine(
    st: &Study,
    classified: Vec<Classified>,
    refinements: &[Refinement],
    mut absent: BranchMisses,
) -> Result<(Vec<Classified>, bool, Vec<V3>, Option<(V3, String)>), SolveError> {
    let Study { s, ctx, h, judge, ref grid, .. } = *st;
    // Depth from the claim's own grid (`judge`), so comparison grids split alike.
    let mut local = Vec::new();
    for Refinement { region, res } in refinements {
        if !res.is_finite() || *res <= 0.0 {
            return Err("local refinement needs a finite positive cell size".into());
        }
        let depth = (0..MAX_DEPTH).take_while(|&level| judge / f64::from(1u32 << level) > *res).count() as u8;
        if depth > 0 {
            local.push((region, depth));
        }
    }
    let refine_here = |c: &Classified| {
        local.iter().any(|&(region, depth)| {
            if c.level >= depth {
                return false;
            }
            let (center, size) = place(grid, c);
            // A region can cross a cell even when no sample lies in it.
            !(eval_interval(region, ctx, cell_box(center, size), None).lo >= 0.0)
        })
    };
    let children = |pieces: &[Classified]| {
        let b = &pieces[0];
        let level = b.level + 1;
        let size = h / f64::from(1u32 << level);
        let lo = grid.pos(b.idx);
        let (mut out, mut whole, mut lost) = (Vec::new(), Vec::new(), Vec::new());
        let mut absent = Vec::new();
        let saw = pieces.iter().fold(0u64, |m, p| m | p.mask);
        for i in 0..8usize {
            let sub: [u16; 3] = std::array::from_fn(|a| 2 * b.sub[a] + ((i >> a) & 1) as u16);
            let ctr: V3 = std::array::from_fn(|a| lo[a] + size * (sub[a] as f64 + 0.5));
            let Some(t) = &b.tape else {
                whole.push((b.idx, sub, ctr));
                continue;
            };
            let (pts, occ, material) = st.sampled(t, ctr, size);
            if let Some(p) = slivers::ThinBranch::missed_in(&st.thin_branches, &s.shape, t, ctx, ctr, size, &pts, &st.xis, &occ) {
                absent.push(((b.idx, level, sub), p));
            }
            let corner: V3 = std::array::from_fn(|a| lo[a] + size * sub[a] as f64);
            lost.extend(lost_in(t, ctx, saw, material, i, corner, size));
            if material == 0 {
                continue;
            }
            if occ.iter().all(|&(o, _, _)| o == 1.0) {
                whole.push((b.idx, sub, ctr));
                continue;
            }
            out.extend(with_property(st, st.pieces_of(t, b.idx, level, sub, size, &pts, &occ, material), ctr, size, level));
        }
        out.extend(whole_cells(st, &whole, size, level));
        (out, lost, absent)
    };
    let budget = classified.iter().filter(|c| c.frac >= MIN_FRACTION).count().max(1 << 18);
    // A held slab thinner than THIN cells is split like a thin feature: else the free material
    // on both its sides shares the nodes across it and is held as one. Still parted at the floor: refused.
    let regions: Vec<(usize, &Arc<Tape>)> = s
        .fixes
        .iter()
        .enumerate()
        .filter(|(_, f)| f.film.is_none() && !f.normal && !matches!(f.boundary, Boundary::Mirror { .. }))
        .filter_map(|(fi, f)| if let RegionSel::Field(t) = &f.region { Some((fi, t)) } else { None })
        .collect();
    let sample_at = sample_xi(K);
    // Whether the region parts the free material in an n^3 sample box into two pieces. Free samples
    // join only where interval bounds prove the region absent between them (unproven: split for nothing).
    // A free strip between a held sample and the face, thinner than the samples see, is a piece too.
    let parted = |fi: usize, ctr: V3, step: f64, n: usize| -> bool {
        let RegionSel::Field(rt) = &s.fixes[fi].region else { return false };
        let pts: Vec<V3> = (0..n * n * n).map(|k| std::array::from_fn(|a| ctr[a] + step * ([k % n, (k / n) % n, k / (n * n)][a] as f64 + 0.5 - 0.5 * n as f64))).collect();
        let (mut v, mut m) = (Vec::new(), Vec::new());
        eval_points(rt, ctx, &pts, &mut v);
        eval_points(&s.shape, ctx, &pts, &mut m);
        let free = |k: usize| m[k] < 0.0 && v[k] > 0.0;
        // (held sample, axis, direction to the sample outside the part)
        let mut strips: Vec<(usize, usize, bool)> = Vec::new();
        for k in 0..pts.len() {
            for (d, at) in [1, n, n * n].into_iter().enumerate() {
                for up in [true, false] {
                    if (k / at) % n == if up { n - 1 } else { 0 } {
                        continue;
                    }
                    let j = if up { k + at } else { k - at };
                    if !(m[k] < 0.0 && v[k] < 0.0 && m[j] >= 0.0) {
                        continue;
                    }
                    let along = |t: f64| -> V3 { std::array::from_fn(|a| pts[k][a] + t * (pts[j][a] - pts[k][a])) };
                    let (mut lo, mut hi, mut flo, mut fhi) = (0.0, 1.0, m[k], m[j]);
                    for _ in 0..SECANT_STEPS {
                        if !(fhi > flo) || fhi == 0.0 {
                            break;
                        }
                        let t = lo - flo * (hi - lo) / (fhi - flo);
                        let f = eval::eval_point(&s.shape, ctx, along(t));
                        if f < 0.0 { (lo, flo) = (t, f) } else { (hi, fhi) = (t, f) }
                    }
                    let face = if fhi > flo { (lo - flo * (hi - lo) / (fhi - flo)).clamp(lo, hi) } else { lo };
                    // Under a cut cell's material floor it is held with the region.
                    if eval::eval_point(rt, ctx, along(face)) > MIN_FRACTION * K as f64 * step {
                        strips.push((k, d, up));
                    }
                }
            }
        }
        let (mut joined, mut free_joined): (Vec<u32>, Vec<u32>) = ((0..pts.len() as u32).collect(), (0..(pts.len() + strips.len()) as u32).collect());
        for k in 0..pts.len() {
            for (d, at) in [1, n, n * n].into_iter().enumerate() {
                let j = k + at;
                if (k / at) % n == n - 1 || !(m[k] < 0.0 && m[j] < 0.0) {
                    continue;
                }
                let (a, b) = (find(&mut joined, k as u32), find(&mut joined, j as u32));
                joined[a as usize] = b;
                let segment: [interval::I; 3] = std::array::from_fn(|a| if a == d { interval::I::new(pts[k][a], pts[j][a]) } else { interval::I::point(pts[k][a]) });
                if free(k) && free(j) && eval_interval(rt, ctx, segment, None).lo > 0.0 {
                    let (a, b) = (find(&mut free_joined, k as u32), find(&mut free_joined, j as u32));
                    free_joined[a as usize] = b;
                }
            }
        }
        for (i, &(k, d, up)) in strips.iter().enumerate() {
            for at in [1, n, n * n].into_iter().enumerate().filter(|x| x.0 != d).map(|x| x.1) {
                for side in [true, false] {
                    if (k / at) % n == if side { n - 1 } else { 0 } {
                        continue;
                    }
                    let j = if side { k + at } else { k - at };
                    let other = if free(j) { Some(j) } else { strips.iter().position(|x| *x == (j, d, up)).map(|q| pts.len() + q) };
                    if let Some(o) = other {
                        let (a, b) = (find(&mut free_joined, (pts.len() + i) as u32), find(&mut free_joined, o as u32));
                        free_joined[a as usize] = b;
                    }
                }
            }
        }
        let mut piece_of: std::collections::HashMap<u32, u32> = std::collections::HashMap::new();
        let pieces: Vec<(usize, usize)> = (0..pts.len()).filter(|&k| free(k)).map(|k| (k, k)).chain(strips.iter().enumerate().map(|(i, x)| (x.0, pts.len() + i))).collect();
        pieces.into_iter().any(|(k, node)| {
            let (m, f) = (find(&mut joined, k as u32), find(&mut free_joined, node as u32));
            *piece_of.entry(m).or_insert(f) != f
        })
    };
    let thin_hold = |c: &Classified| -> Option<usize> {
        let (ctr, size) = place(grid, c);
        let cell: [interval::I; 3] = std::array::from_fn(|a| interval::I::new(ctr[a] - 0.5 * size, ctr[a] + 0.5 * size));
        let pts: Vec<V3> = sample_at.iter().map(|&xi| at_xi(ctr, size, xi)).enumerate().filter(|(k, _)| c.mask >> k & 1 == 1).map(|x| x.1).collect();
        regions.iter().find_map(|&(fi, rt)| {
            let r = eval_interval(rt, ctx, cell, None);
            if !(r.lo < 0.0 && r.hi > 0.0) {
                return None;
            }
            let mut v = Vec::new();
            eval_points(rt, ctx, &pts, &mut v);
            let held: Vec<V3> = pts.iter().zip(&v).filter(|x| *x.1 < 0.0).map(|x| *x.0).collect();
            let thin = held.is_empty() || sample_chords(rt, ctx, &held, size, THIN * size).iter().any(|ch| ch[0].is_some_and(|l| l < THIN * size));
            // A slab within one sample (free half a sample either way along the gradient) traces only
            // one face, leaving a sliver no sample centre sees, which `parted` misses.
            let sub = size / K as f64;
            let hair = sub * f64::EPSILON.sqrt();
            let within = held.iter().any(|&p| {
                let probe: Vec<V3> = (0..6).map(|q| std::array::from_fn(|a| p[a] + if a == q / 2 { if q % 2 == 0 { hair } else { -hair } } else { 0.0 })).collect();
                let mut g = Vec::new();
                eval_points(rt, ctx, &probe, &mut g);
                let Some(n) = v3::direction(std::array::from_fn(|a| g[2 * a] - g[2 * a + 1])) else { return false };
                let ends: Vec<V3> = [0.5, -0.5].iter().map(|&t| v3::add(p, v3::scale(n, t * sub))).collect();
                let (mut r, mut at) = (Vec::new(), Vec::new());
                eval_points(rt, ctx, &[p, ends[0], ends[1]], &mut r);
                if !(r[1] > 0.0 && r[2] > 0.0) {
                    return false;
                }
                // Midway past each face, since the part's face may lie on the end itself.
                let mid: Vec<V3> = (0..2)
                    .map(|e| {
                        let t = r[0] / (r[0] - r[1 + e]);
                        let face = v3::add(p, v3::scale(v3::sub(ends[e], p), t));
                        v3::scale(v3::add(face, ends[e]), 0.5)
                    })
                    .collect();
                eval_points(&s.shape, ctx, &mid, &mut at);
                at.iter().all(|m| *m < 0.0)
            });
            ((thin && parted(fi, ctr, sub, 2 * K)) || within).then_some(fi)
        })
    };
    let wants = |c: &Classified| c.thin & PROPERTY != 0 || c.thinnest.is_some_and(|t| t < THIN * judge / f64::from(1u32 << c.level));
    let mut cur = classified;
    let beside = |c: &Classified| {
        let (level, n) = (c.level, 1i64 << c.level);
        let g: [i64; 3] = std::array::from_fn(|a| c.idx[a] * n + i64::from(c.sub[a]));
        (0..27).filter(|&k| k != 13).map(move |k| {
            let o = [k % 3 - 1, k / 3 % 3 - 1, k / 9 - 1];
            let at: [i64; 3] = std::array::from_fn(|a| g[a] + o[a]);
            (at.map(|v| v.div_euclid(n)), level, at.map(|v| v.rem_euclid(n) as u16))
        })
    };
    let mut missed: Vec<V3> = Vec::new();
    let mut wanted = std::collections::HashSet::new();
    let short = loop {
        cur.par_iter_mut().for_each(|c| {
            if c.thin & PROPERTY != 0 && !c.unconfirmed_material {
                let (ctr, size) = place(grid, c);
                if st.material_held(ctr, size, c.level) {
                    c.thin &= !PROPERTY;
                }
            }
        });
        // A sliver splits beside a directly split cell, never beside a split sliver: a run would cascade.
        let cells: Vec<&[Classified]> = cur.chunk_by(|a, b| key(a) == key(b)).collect();
        let direct: Vec<bool> =
            cells.par_iter().map(|cell| cell[0].level < MAX_DEPTH && (refine_here(&cell[0]) || cell.iter().any(wants) || cell.iter().any(|c| thin_hold(c).is_some()))).collect();
        wanted.extend(cells.iter().zip(&direct).filter(|&(_, &d)| d).map(|(cell, _)| key(&cell[0])));
        let split: Vec<bool> = cells
            .iter()
            .zip(direct)
            .map(|(cell, d)| d || (cell[0].level < MAX_DEPTH && cell.iter().any(|c| c.frac < MIN_FRACTION) && beside(&cell[0]).any(|k| wanted.contains(&k))))
            .collect();
        let n_split = split.iter().filter(|&&s| s).count();
        if n_split == 0 {
            break false;
        }
        if cur.iter().filter(|c| c.level > 0 && c.frac >= MIN_FRACTION).count() + 8 * n_split > budget {
            if cells.par_iter().any(|cell| refine_here(&cell[0])) {
                return Err("local refinement exceeds the cells' splitting budget. Shrink its region or request larger local cells".into());
            }
            break true;
        }
        let made: Vec<_> = cells.par_iter().zip(&split).filter(|&(_, &s)| s).map(|(cell, _)| children(cell)).collect();
        for (cell, &split) in cells.iter().zip(&split) {
            if split {
                absent.remove(&key(&cell[0]));
            }
        }
        let mut keep = cells.iter().zip(&split).flat_map(|(cell, &s)| std::iter::repeat_n(!s, cell.len())).collect::<Vec<_>>().into_iter();
        cur.retain(|_| keep.next().unwrap());
        for (made, lost, uncounted) in made {
            cur.extend(made);
            missed.extend(lost);
            absent.extend(uncounted);
        }
        cur.par_sort_unstable_by_key(|c| st.order(c));
    };
    if let Some((c, fi)) = cur.par_iter().find_map_first(|c| thin_hold(c).map(|fi| (c, fi))) {
        let (ctr, size) = place(grid, c);
        return Err(SolveError::named(
            s,
            NamedMessage::with_subject(
                "fix '",
                Subject::Fix(fi),
                format!(
                    "' holds a slab of the part thinner than its cells resolve near {:?} mm: its region leaves free material on both its sides within a cell of {size} mm, {}. Write the hold at least two cells thick; where it leaves a sliver of the part free beyond it, extend the hold to the face; where it stands for a plane of symmetry, model one side and declare the cut (mirror name axis coordinate); or refine (res r)",
                    ctr.map(|v| (v * 1000.0).round() / 1000.0),
                    if short { "where the cells' budget stopped their splitting" } else { "the finest they split to" }
                ),
            ),
        ));
    }
    let uncounted = absent.into_values().next().map(|at| (at, "belonged to a union branch whose material the samples did not fully count".to_string()));
    Ok((cur, short, missed, uncounted))
}

/// Material a parent's sample saw that none of child `i`'s samples see: it lies between them,
/// thinner, and unfollowed would leave a ribbon untied with nothing said (`settle::tied`).
fn lost_in(tape: &Tape, ctx: &Ctx, saw: u64, material: u64, i: usize, corner: V3, size: f64) -> Vec<V3> {
    let k = K as u64;
    let o: [u64; 3] = std::array::from_fn(|a| (i >> a & 1) as u64);
    let bit = |j: [u64; 3]| j[0] + k * j[1] + k * k * j[2];
    (0..8u64)
        .filter_map(|q| {
            let q: [u64; 3] = std::array::from_fn(|a| q >> a & 1);
            let theirs: [u64; 3] = std::array::from_fn(|a| 2 * o[a] + q[a]);
            if saw >> bit(theirs) & 1 == 0 || (0..8u64).any(|r| material >> bit(std::array::from_fn(|a| 2 * q[a] + (r >> a & 1))) & 1 == 1) {
                return None;
            }
            let half = 0.5 * size;
            let b: [interval::I; 3] = std::array::from_fn(|a| interval::I::new(corner[a] + q[a] as f64 * half, corner[a] + (q[a] + 1) as f64 * half));
            material_in(tape, ctx, b, half / LOST_FLOOR)
        })
        .collect()
}

/// A 512th of a sample: the sliver walk's floor (`slivers`).
pub(super) const LOST_FLOOR: f64 = 512.0;

/// A point of material in `b`, halving to `floor` the box whose middle reads least first
/// (depth-first took 12.7 s for a foil, best-first 0.05 s), pruned by interval and Lipschitz bounds.
pub(super) fn material_in(tape: &Tape, ctx: &Ctx, b: [interval::I; 3], floor: f64) -> Option<V3> {
    let mid = |b: &[interval::I; 3]| -> V3 { std::array::from_fn(|a| b[a].mid()) };
    // f64 bits mapped to a u64 that orders as the values do.
    let order = |v: f64| {
        let b = v.to_bits();
        if b >> 63 == 1 { !b } else { b | 1 << 63 }
    };
    let mut v = Vec::new();
    eval_points(tape, ctx, &[mid(&b)], &mut v);
    let mut boxes = vec![(b, v[0])];
    let mut queue = std::collections::BinaryHeap::from([(std::cmp::Reverse(order(v[0])), 0usize)]);
    while let Some((_, i)) = queue.pop() {
        let (b, at) = boxes[i];
        let c = mid(&b);
        if at <= 0.0 {
            return Some(c);
        }
        let w: V3 = std::array::from_fn(|a| b[a].hi - b[a].lo);
        if w.iter().all(|&w| w <= floor)
            || eval_interval(tape, ctx, b, None).lo > 0.0
            || at >= interval::lipschitz(&eval::eval_interval_grad(tape, ctx, b)) * 0.5 * interval::norm(w)
        {
            continue;
        }
        let halves: Vec<[interval::I; 3]> =
            (0..8usize).map(|o| std::array::from_fn(|a| if o >> a & 1 == 1 { interval::I::new(c[a], b[a].hi) } else { interval::I::new(b[a].lo, c[a]) })).collect();
        eval_points(tape, ctx, &halves.iter().map(mid).collect::<Vec<V3>>(), &mut v);
        for (h, &f) in halves.into_iter().zip(&v) {
            queue.push((std::cmp::Reverse(order(f)), boxes.len()));
            boxes.push((h, f));
        }
    }
    None
}

/// Thin features left at the floor, with the phases left. Within THIN cells of where the phase is
/// resolved it is a taper's edge, whose error the claim's coarser grids measure, so it is not left.
pub(super) fn left_at_floor(st: &Study, cur: &[Classified]) -> Vec<(V3, u8)> {
    let Study { h, ref grid, .. } = *st;
    let at_lin = |l: usize| -> std::ops::Range<usize> {
        let a = cur.partition_point(|c| st.lin(c.idx) < l);
        a..a + cur[a..].iter().take_while(|c| st.lin(c.idx) == l).count()
    };
    let resolved_at = |p: V3, phase: u8| -> bool {
        let i: [i64; 3] = std::array::from_fn(|a| ((p[a] - grid.origin[a]) / h).floor() as i64);
        st.in_grid(i)
            && at_lin(st.lin(i)).any(|k| {
                let (ctr, size) = place(grid, &cur[k]);
                cur[k].resolved & phase != 0 && (0..3).all(|a| (p[a] - ctr[a]).abs() <= 0.5 * size)
            })
    };
    let reach = THIN as i64;
    let offsets = || (-reach..=reach).flat_map(|x| (-reach..=reach).flat_map(move |y| (-reach..=reach).map(move |z| [x as f64, y as f64, z as f64])));
    cur.par_iter()
        .filter(|c| c.thin != 0)
        .filter_map(|c| {
            let (ctr, size) = place(grid, c);
            let near = |phase: u8| offsets().any(|o| resolved_at(std::array::from_fn(|a| ctr[a] + o[a] * size), phase));
            let left = [MATERIAL, AIR].into_iter().filter(|&p| c.thin & p != 0 && !near(p)).fold(0, |m, p| m | p) | c.thin & PROPERTY;
            (left != 0).then_some((ctr, left))
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Fix, Held, Physics, Setup};
    use ink_core::graph::{BinOp, Graph, UnOp, Var};
    use ink_core::tape::Tape;

    #[test]
    fn thin_hold_sliver_beside_wanted_cell_splits_once() {
        let mut g = Graph::new();
        let (x, y, z) = (g.var(Var::X), g.var(Var::Y), g.var(Var::Z));
        // Box [0, 2] x [0, 2.01] x [0, 2] on h = 0.5: a sliver layer in y ∈ [2.0, 2.5].
        let one = g.constant(1.0);
        let y_mid = g.constant(1.005);
        let y_half = g.constant(1.005);
        let dx = {
            let t = g.bin(BinOp::Sub, x, one);
            let a = g.un(UnOp::Abs, t);
            g.bin(BinOp::Sub, a, one)
        };
        let dy = {
            let t = g.bin(BinOp::Sub, y, y_mid);
            let a = g.un(UnOp::Abs, t);
            g.bin(BinOp::Sub, a, y_half)
        };
        let dz = {
            let t = g.bin(BinOp::Sub, z, one);
            let a = g.un(UnOp::Abs, t);
            g.bin(BinOp::Sub, a, one)
        };
        let dxy = g.bin(BinOp::Max, dx, dy);
        let root = g.bin(BinOp::Max, dxy, dz);
        // Held slab x ∈ [0.60, 0.90], thinner than THIN cells: `thin_hold` in the sliver and the cell below it.
        let x0 = g.constant(0.75);
        let half_w = g.constant(0.15);
        let rx = g.bin(BinOp::Sub, x, x0);
        let arx = g.un(UnOp::Abs, rx);
        let fix = g.bin(BinOp::Sub, arx, half_w);

        let setup = Setup {
            physics: Physics::Heat,
            shape: Arc::new(Tape::new(&g, root)),
            coef: Arc::new(Tape::new(&g, one)),
            coef_const: Some(1.0),
            nu: None,
            strength: None,
            body: None,
            fixes: vec![Fix {
                boundary: Boundary::Support,
                name: "slab".into(),
                region: RegionSel::Field(Arc::new(Tape::new(&g, fix))),
                dofs: [true, false, false],
                value: [Held::Number(0.0), Held::Number(0.0), Held::Number(0.0)],
                film: None,
                normal: false,
                free: vec![],
                rigid: false,
            }],
            loads: vec![],
            lo: [0.0, 0.0, 0.0],
            hi: [2.0, 2.01, 2.0],
            h: 0.5,
            pressure_grid: 0.5,
            tol: 1e-9,
            support_margin: 0.0,
            modes: 0,
            density: None,
            transient: None,
            split_as: None,
            both_ways: false,
        };
        let ctx = Ctx::new(0.0, vec![]);
        let st = Study::new(&setup, &ctx).unwrap();
        let (classified, _, _, missed) = classify(&st);
        let has_sliver = classified.iter().any(|c| c.frac < MIN_FRACTION);
        assert!(has_sliver, "setup should produce at least one sliver cell");

        let (refined, _, _, _) = refine(&st, classified, &[], missed.branches).unwrap();
        assert!(refined.iter().any(|c| c.idx == [2, 5, 1] && c.level > 0), "thin-hold sliver should split");
        assert!(refined.iter().any(|c| c.idx == [3, 5, 1] && c.level > 0), "sliver beside wanted cell should split");
        assert!(refined.iter().filter(|c| c.idx == [4, 5, 1]).all(|c| c.level == 0), "sliver beside only a sliver-split cell must not cascade");

        // A cell's pieces partition its samples: double-queued children would overlap.
        let mut seen = std::collections::HashMap::new();
        for c in &refined {
            let k = key(c);
            let prev = seen.entry(k).or_insert(0u64);
            assert_eq!(*prev & c.mask, 0, "duplicate/overlapping child piece at cell {k:?} (mask {:#018x}, already had {:#018x})", c.mask, *prev);
            *prev |= c.mask;
        }
    }
}
