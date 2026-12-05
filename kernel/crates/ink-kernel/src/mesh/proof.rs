use super::brick::{B, Brick, N, cell_of, vidx};
use super::report::Ran;
use crate::octree::Grid;
use ink_core::V3;
use ink_core::eval::{Ctx, eval_grads, eval_interval, eval_interval_grad_live};
use ink_core::interval::I;
use ink_core::sign::inside;
use ink_core::tape::{Pass, PointValues, Sheet, SheetScratch, Tape};
use ink_core::v3::norm;
use rayon::prelude::*;

pub(super) const INSIDE: u8 = 1;
pub(super) const PROVEN: u8 = 2;
pub(super) const FOUND: u8 = 4;
pub(super) const CROSSED: u8 = 8;
pub(super) const SEAM: u8 = 16;

pub(super) fn proven(tape: &Tape, ctx: &Ctx, grid: &Grid, lo: V3, hi: V3, inside_: bool) -> bool {
    let b: [I; 3] = std::array::from_fn(|a| I::new(lo[a].max(grid.clip.0[a]), hi[a].min(grid.clip.1[a])));
    if b.iter().any(|i| !(i.lo <= i.hi)) {
        return true;
    }
    if inside_ { ink_core::sign::solid(tape, ctx, b) } else { ink_core::sign::air(tape, ctx, b) }
}

#[derive(Default)]
pub(super) struct Proofs<'a> {
    pub(super) open: Vec<(u16, u8, f64)>,
    pub(super) read: usize,
    pub(super) tapes: usize,
    pub(super) settled: bool,
    pub(super) untried: Vec<(u16, u8)>,
    pub(super) only: Option<(&'a [bool], &'a [u8])>,
    pub(super) meshed: Option<&'a [bool]>,
    pub(super) root_focused: bool,
}

#[allow(clippy::too_many_arguments)]
pub(super) fn unshown(
    tape: &Tape,
    ctx: &Ctx,
    grid: &Grid,
    pts: &[V3],
    vals: &[f64],
    crossed: &[bool],
    c: [usize; 3],
    n: usize,
    drawn: bool,
    untry: bool,
    tried_n: u8,
    p: &mut Proofs,
) {
    let (b, h) = (B as usize, grid.h);
    let cell = (c[0] + b * (c[1] + b * c[2])) as u16;
    let (lo, hi) = (pts[vidx(c[0], c[1], c[2])], pts[vidx(c[0] + n, c[1] + n, c[2] + n)]);
    let block = |q: usize| (c[0] + q % n) + b * ((c[1] + q / n % n) + b * (c[2] + q / (n * n)));
    if p.only.is_some_and(|(only, _)| !(0..n * n * n).any(|q| only[block(q)])) {
        return;
    }
    let Some(first) = (0..n * n * n).map(block).find(|&k| p.meshed.is_none_or(|m| m[k])) else { return };
    let any_crossed = (0..n * n * n).any(|q| crossed[block(q)]);
    let mut next_tried = tried_n;
    let (focused, drawn) = match (any_crossed, drawn) {
        (false, _) => {
            let side = inside(vals[vidx(first % b, first / b % b, first / (b * b))]);
            let bx: [I; 3] = std::array::from_fn(|a| I::new(lo[a].max(grid.clip.0[a]), hi[a].min(grid.clip.1[a])));
            if bx.iter().any(|i| !(i.lo <= i.hi)) {
                return;
            }
            let focused = match n {
                1 => {
                    p.read += tape.work(Pass::Box);
                    let r = eval_interval(tape, ctx, bx, None);
                    if if side { r.all_inside() } else { r.none_inside() } {
                        return;
                    }
                    None
                }
                _ => {
                    p.read += tape.work(Pass::Box);
                    let mut ch = vec![ink_core::tape::BOTH; tape.len()];
                    let r = eval_interval(tape, ctx, bx, Some(&mut ch));
                    if if side { r.all_inside() } else { r.none_inside() } {
                        return;
                    }
                    let simple = ch.iter().any(|&x| x != ink_core::tape::BOTH).then(|| tape.simplify(&ch));
                    p.read += simple.as_ref().map_or(0, |s| tape.simplify_work(s));
                    simple
                }
            };
            p.tapes += focused.is_some() as usize;
            let t = focused.as_ref().unwrap_or(tape);
            p.read += 4 * t.work(Pass::Box);
            if if side { ink_core::sign::solid(t, ctx, bx) } else { ink_core::sign::air(t, ctx, bx) } {
                return;
            }
            if n == 1 {
                p.open.push((cell, if side { INSIDE } else { 0 }, 0.0));
                return;
            }
            (focused, true)
        }
        (true, true) => (None, true),
        (true, false) => {
            let settling = untry || (p.settled && p.only.is_none());
            if settling && n == 1 {
                p.untried.push((cell, tried_n));
                return;
            }
            if settling
                && (0..n * n * n).all(|q| {
                    let k = block(q);
                    crossed[k] || p.meshed.is_some_and(|m| !m[k])
                })
            {
                for q in 0..n * n * n {
                    let k = block(q);
                    if crossed[k] && p.meshed.is_none_or(|m| m[k]) {
                        p.untried.push((k as u16, tried_n));
                    }
                }
                return;
            }
            if settling {
                let focused = if n > 1 && !(n == b && p.root_focused) {
                    let bx: [I; 3] = std::array::from_fn(|a| I::new(lo[a], hi[a]));
                    focus(tape, ctx, bx, &mut p.read).1
                } else {
                    None
                };
                p.tapes += focused.is_some() as usize;
                let (t, m) = (focused.as_ref().unwrap_or(tape), n / 2);
                for k in 0..8 {
                    unshown(t, ctx, grid, pts, vals, crossed, [c[0] + (k & 1) * m, c[1] + (k >> 1 & 1) * m, c[2] + (k >> 2 & 1) * m], m, false, true, tried_n, p);
                }
                return;
            }
            let (lo, hi) = (lo.map(|x| x - 0.5 * h), hi.map(|x| x + 0.5 * h));
            let bx: [I; 3] = std::array::from_fn(|a| I::new(lo[a], hi[a]));
            let only_count = p.only.map_or(usize::MAX, |(only, _)| (0..n * n * n).filter(|&q| only[block(q)]).count());
            let do_focus = n > 1 && !(n == b && p.root_focused);
            let (focused, all_both) = if do_focus {
                let f = focus(tape, ctx, bx, &mut p.read).1;
                let ab = f.is_none();
                (f, ab)
            } else {
                (None, n == b && p.root_focused)
            };
            p.tapes += focused.is_some() as usize;
            let t = focused.as_ref().unwrap_or(tape);
            let blocks_untried = |q: usize| p.only.is_some_and(|(only, tried)| only[block(q)] && tried[block(q)] > n as u8);
            if n > 1 && p.only.is_some() && (only_count <= 1 || !(0..n * n * n).any(blocks_untried)) {
                (focused, false)
            } else {
                let need_thin = n == 1 && p.only.is_none();
                let (held, seam) = sheet_in(t, ctx, lo, hi, need_thin, all_both, n > 1, &mut p.read);
                if n == 1 && held != Sheet::One {
                    let thin = match held {
                        Sheet::Thin(t) => t.min(2.0 * h),
                        _ => 2.0 * h,
                    };
                    p.settled |= thin >= 2.0 * h;
                    p.open.push((cell, CROSSED | if seam { SEAM } else { 0 }, thin));
                }
                if n > 1 && held != Sheet::One {
                    next_tried = next_tried.min(n as u8);
                }
                (focused, held == Sheet::One)
            }
        }
    };
    if n == 1 {
        return;
    }
    let (t, m) = (focused.as_ref().unwrap_or(tape), n / 2);
    for k in 0..8 {
        unshown(t, ctx, grid, pts, vals, crossed, [c[0] + (k & 1) * m, c[1] + (k >> 1 & 1) * m, c[2] + (k >> 2 & 1) * m], m, drawn, untry, next_tried, p);
    }
}

fn focus(tape: &Tape, ctx: &Ctx, b: [I; 3], read: &mut usize) -> (I, Option<Tape>) {
    *read += tape.work(Pass::Box);
    let mut ch = vec![ink_core::tape::BOTH; tape.len()];
    let r = eval_interval(tape, ctx, b, Some(&mut ch));
    let simple = ch.iter().any(|&x| x != ink_core::tape::BOTH).then(|| tape.simplify(&ch));
    *read += simple.as_ref().map_or(0, |s| tape.simplify_work(s));
    (r, simple)
}

/// One sheet changes sign at most once along a direction, so it and the vertex lie within 2 sqrt 3 h.
#[cfg(test)]
pub(super) fn sheet(tape: &Tape, ctx: &Ctx, lo: V3, hi: V3, read: &mut usize) -> (Sheet, bool) {
    sheet_in(tape, ctx, lo, hi, true, false, false, read)
}

fn sheet_in(tape: &Tape, ctx: &Ctx, lo: V3, hi: V3, need_thin: bool, all_both: bool, skip_seam: bool, read: &mut usize) -> (Sheet, bool) {
    let b: [I; 3] = std::array::from_fn(|a| I::new(lo[a], hi[a]));
    let mut ch = vec![ink_core::tape::BOTH; tape.len()];
    if !all_both {
        *read += tape.work(Pass::Box);
        eval_interval(tape, ctx, b, Some(&mut ch));
    }
    let live = tape.live(&ch);
    if skip_seam && tape.has_seam(&ch, &live) {
        return (Sheet::Unknown, true);
    }
    *read += 3 * tape.work(Pass::Box);
    let g = eval_interval_grad_live(tape, ctx, b, &ch, &live);
    let g_root = g[g.len() - 1].d;
    if g_root.iter().any(|i| i.lo > 0.0 || i.hi < 0.0) {
        return (Sheet::One, false);
    }
    let mid: V3 = std::array::from_fn(|a| 0.5 * (g_root[a].lo + g_root[a].hi));
    let unit = |v: V3| {
        let n = norm(v);
        (n > 0.0 && n.is_finite()).then(|| v.map(|x| x / n))
    };
    let u_mid = unit(mid);
    if let Some(u) = u_mid {
        let dot = ink_core::interval::add_o(
            ink_core::interval::add_o(ink_core::interval::mul_o(g_root[0], I::point(u[0])), ink_core::interval::mul_o(g_root[1], I::point(u[1]))),
            ink_core::interval::mul_o(g_root[2], I::point(u[2])),
        );
        if dot.lo > 0.0 || dot.hi < 0.0 {
            return (Sheet::One, false);
        }
    }
    let sheets = tape.sheets_live(&ch, &g, live);
    let seam = sheets.switches();
    let mut scratch = SheetScratch::default();
    let axes = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    *read += 3 * sheets.reads();
    if axes.iter().any(|&d| sheets.way_in(d, &mut scratch).0 == Sheet::One) {
        return (Sheet::One, seam);
    }
    let centre: V3 = std::array::from_fn(|a| b[a].mid());
    let at = eval_grads(tape, ctx, &[centre])[0];
    let dirs = [u_mid, unit([at[1], at[2], at[3]])];
    if seam {
        let mut pv = PointValues::new(tape, ctx, centre, &ch, sheets.live());
        let half: V3 = std::array::from_fn(|a| ink_core::interval::mag(ink_core::interval::sub_o(b[a], I::point(centre[a]))));
        let mut best = Sheet::Unknown;
        for d in dirs.into_iter().flatten() {
            *read += sheets.reads();
            let held = sheets.sheet_lazy(&mut pv, half, need_thin, d, &mut scratch);
            if held == Sheet::One {
                *read += pv.read;
                return (Sheet::One, seam);
            }
            best = least(best, held);
        }
        *read += pv.read;
        return (best, seam);
    }
    let dirs: Vec<V3> = dirs.into_iter().flatten().chain(axes).collect();
    *read += 2 * sheets.reads();
    if dirs[..dirs.len() - 3].iter().any(|&d| sheets.way_in(d, &mut scratch).0 == Sheet::One) || {
        let ls = ink_core::sign::levels_in(tape, &ch);
        split(tape, ctx, b, &dirs, ink_core::sign::SPLITS, &ls, read).iter().any(|&w| w != 0)
    } {
        return (Sheet::One, seam);
    }
    (Sheet::Unknown, seam)
}

fn least(a: Sheet, b: Sheet) -> Sheet {
    match (a, b) {
        (Sheet::One, _) | (_, Sheet::One) => Sheet::One,
        (Sheet::Thin(x), Sheet::Thin(y)) => Sheet::Thin(x.min(y)),
        (Sheet::Unknown, x) | (x, Sheet::Unknown) => x,
    }
}

fn ways(tape: &Tape, ctx: &Ctx, b: [I; 3], dirs: &[V3], depth: usize, ls: &[(u32, f64)], read: &mut usize) -> Vec<i8> {
    *read += 4 * tape.work(Pass::Box);
    let mut ch = vec![ink_core::tape::BOTH; tape.len()];
    eval_interval(tape, ctx, b, Some(&mut ch));
    let live = tape.live(&ch);
    let g = eval_interval_grad_live(tape, ctx, b, &ch, &live);
    let sheets = tape.sheets_live(&ch, &g, live);
    let mut scratch = SheetScratch::default();
    let mut w: Vec<i8> = dirs
        .iter()
        .map(|&d| {
            *read += sheets.reads();
            match sheets.way_in(d, &mut scratch) {
                (Sheet::One, w) => w,
                _ => 0,
            }
        })
        .collect();
    let open: Vec<usize> = (0..dirs.len()).filter(|&k| w[k] == 0).collect();
    if depth > 0 && !open.is_empty() {
        let found = split(tape, ctx, b, &open.iter().map(|&k| dirs[k]).collect::<Vec<_>>(), depth, ls, read);
        open.iter().zip(found).for_each(|(&k, f)| w[k] = f);
    }
    w
}

pub(super) fn split(tape: &Tape, ctx: &Ctx, b: [I; 3], dirs: &[V3], depth: usize, ls: &[(u32, f64)], read: &mut usize) -> Vec<i8> {
    let plane = ls.iter().find_map(|&(i, c)| ink_core::sign::axis(tape, i as usize).filter(|&k| b[k].lo < c && c < b[k].hi).map(|k| (k, c)));
    let Some((k, c)) = plane else { return vec![0; dirs.len()] };
    let (mut lower, mut upper) = (b, b);
    lower[k] = I::new(b[k].lo, c);
    upper[k] = I::new(c, b[k].hi);
    let mut halves: [Option<Vec<i8>>; 2] = [None, None];
    let mut airs: [Option<bool>; 2] = [None, None];
    let mut solids: [Option<bool>; 2] = [None, None];
    let mut half = |h: usize, read: &mut usize| -> Vec<i8> { halves[h].get_or_insert_with(|| ways(tape, ctx, [lower, upper][h], dirs, depth - 1, ls, read)).clone() };
    let mut out = vec![0; dirs.len()];
    for (q, d) in dirs.iter().enumerate() {
        // d along the plane: each line along d stays in one half, so the halves need only agree.
        if d[k] == 0.0 {
            let (wl, wu) = (half(0, read)[q], half(1, read)[q]);
            let agreed = match (wl, wu) {
                (0, _) | (_, 0) => 0,
                (2, w) | (w, 2) => w,
                (a, b) if a == b => a,
                _ => 0,
            };
            if agreed != 0 {
                out[q] = agreed;
                continue;
            }
        }
        for (air, other, s) in [(0, 1, -1.0), (1, 0, 1.0)] {
            let is_air = *airs[air].get_or_insert_with(|| {
                *read += 2 * tape.work(Pass::Box);
                ink_core::sign::air(tape, ctx, [lower, upper][air])
            });
            if !is_air {
                continue;
            }
            let toward = d[k] * s;
            let mut w = half(other, read)[q];
            if w == 0
                && *solids[other].get_or_insert_with(|| {
                    let h = [lower, upper][other];
                    let at = |c: usize, a: usize| match c {
                        8 => h[a].mid(),
                        _ if c >> a & 1 == 0 => h[a].lo,
                        _ => h[a].hi,
                    };
                    let pts: Vec<V3> = (0..9).map(|c| std::array::from_fn(|a| at(c, a))).collect();
                    let mut v = Vec::new();
                    *read += 9 * tape.work(Pass::Point);
                    ink_core::eval::eval_points(tape, ctx, &pts, &mut v);
                    !v.iter().any(|&x| x > 0.0) && {
                        *read += 4 * tape.work(Pass::Box);
                        ink_core::sign::solid(tape, ctx, h)
                    }
                })
            {
                w = 2;
            }
            out[q] = match w {
                w @ (1 | -1) if toward == 0.0 || f64::from(w) * toward > 0.0 => w,
                2 if toward == 0.0 => 2,
                2 => {
                    if toward > 0.0 {
                        1
                    } else {
                        -1
                    }
                }
                _ => 0,
            };
            break;
        }
    }
    out
}

pub(super) fn resolve_untried(bricks: &mut [Brick], by_brick: &std::collections::HashMap<usize, Vec<u16>>, ctx: &Ctx, grid: &Grid, ran: &Ran) -> Vec<[i64; 3]> {
    bricks
        .par_iter_mut()
        .enumerate()
        .filter_map(|(bi, b)| {
            let ks = by_brick.get(&bi)?;
            let (mut only, mut blocks) = (vec![false; (B * B * B) as usize], vec![0u8; (B * B * B) as usize]);
            let mut any = false;
            for &k in ks {
                if let Some(&(_, tried)) = b.untried.iter().find(|&&(u, _)| u == k) {
                    (only[k as usize], blocks[k as usize], any) = (true, tried, true);
                }
            }
            let tape = b.tape.clone().filter(|_| any)?;
            let pts: Vec<V3> = (0..N * N * N).map(|q| grid.pos([b.i0[0] + (q % N) as i64, b.i0[1] + (q / N % N) as i64, b.i0[2] + (q / (N * N)) as i64])).collect();
            let crossed: Vec<bool> = (0..(B * B * B) as usize)
                .map(|k| {
                    let (i, j, l) = (k % B as usize, k / B as usize % B as usize, k / (B * B) as usize);
                    let at = |c: usize| b.vals[vidx(i + (c & 1), j + (c >> 1 & 1), l + (c >> 2 & 1))];
                    (0..8).all(|c| !at(c).is_nan()) && (1..8).any(|c| inside(at(c)) != inside(at(0)))
                })
                .collect();
            let mut p = Proofs { only: Some((&only, &blocks)), root_focused: true, ..Default::default() };
            unshown(&tape, ctx, grid, &pts, &b.vals, &crossed, [0; 3], B as usize, false, false, 16, &mut p);
            ran.tapes.fetch_add(p.tapes, std::sync::atomic::Ordering::Relaxed);
            ran.boxes.fetch_add(p.read, std::sync::atomic::Ordering::Relaxed);
            b.untried.retain(|&(k, _)| !only[k as usize]);
            let failed: Vec<[i64; 3]> = p.open.iter().map(|&(k, _, _)| cell_of(b.i0, k)).collect();
            for (k, state, t) in p.open {
                b.open.push((k, state));
                b.thin.push(t);
            }
            Some(failed)
        })
        .flatten()
        .collect()
}
