//! Points sampled on the exact surface (interval octree cells, Newton-projected onto the zero set),
//! the names that can form it, and wall thickness by rays.

use crate::octree::{Cell, Grid, Local, descend_padded, root_for};
use crate::query::{Side, crossing_bracket, ray_candidate_within, segment_box};
use crate::stop::Stopped;
use ink_core::V3;
use ink_core::eval::{Ctx, decided_names, eval_grads, eval_interval, eval_interval_grad, eval_point, eval_points, names_on_paths};
use ink_core::graph::UnOp;
use ink_core::interval::{I, add_o, div_o, mul_o, sub_o, un};
use ink_core::sign::inside;
use ink_core::tape::{BOTH, Names, Tape};
use ink_core::v3::{add, cross, direction, dot, norm, scale, sub, unit};
use rayon::prelude::*;
use std::collections::{HashMap, HashSet};
use std::sync::{Arc, Mutex};

pub fn surface_tolerance(ext: f64) -> f64 {
    1e-9 * ext
}

/// Shared by surface() and plane_area_in_cell() so rounding cannot let two cells keep one sample.
const CELL_TOL: f64 = 1e-7;

pub fn surface(shape: &Arc<Tape>, ctx: &Ctx, lo: V3, hi: V3, cells: f64) -> (Vec<(V3, V3, f64)>, f64) {
    let (blocks, h) = surface_blocks(shape, ctx, lo, hi, cells);
    (blocks.into_iter().flat_map(|b| b.0).collect(), h)
}

fn surface_blocks(shape: &Arc<Tape>, ctx: &Ctx, lo: V3, hi: V3, cells: f64) -> (Vec<(Vec<(V3, V3, f64)>, usize)>, f64) {
    const B: i64 = 4;
    let ext = crate::query::max_extent(lo, hi);
    let h = ext / cells;
    let (pad, padhi) = ([lo[0] - h, lo[1] - h, lo[2] - h], [hi[0] + h, hi[1] + h, hi[2] + h]);
    // Clipped to lo..hi: a field not bounded along an axis it does not read is sampled there alone.
    let (grid, top) = root_for(pad, padhi, h, B);
    let grid = Grid { clip: (pad, padhi), ..grid };
    let blocks: Vec<(Vec<(V3, V3, f64)>, usize)> = descend_padded(
        shape,
        ctx,
        &grid,
        top,
        B,
        1.0,
        &|t: &Arc<Tape>, blk| {
            let (blo, bhi) = grid.cell_bounds(blk);
            let mut boxes = Vec::with_capacity(64);
            for z in 0..B {
                for y in 0..B {
                    for x in 0..B {
                        boxes.push(grid.cell_bounds(Cell { i: [blk.i[0] + x, blk.i[1] + y, blk.i[2] + z], size: 1 }));
                    }
                }
            }
            let tol = surface_tolerance(ext);
            let mut p: Vec<V3> = boxes.iter().map(|(a, b)| scale(add(*a, *b), 0.5)).collect();
            let g = newton(t, ctx, &mut p, tol, |_| {});
            let n1 = (B + 1) as usize;
            let corners: Vec<V3> = (0..n1 * n1 * n1)
                .map(|i| {
                    let q = ink_core::grid::ijk(i, [n1; 3]);
                    std::array::from_fn(|k| blo[k] + h * q[k] as f64)
                })
                .collect();
            let mut fc = Vec::new();
            eval_points(t, ctx, &corners, &mut fc);
            let mut out = Vec::new();
            for (ci, ((q, g), (a, b))) in p.iter().zip(&g).zip(&boxes).enumerate() {
                // Skip cells whose 8 corners are all outside unless the surface point lies strictly
                // inside the cell: boundary-only contact would double neighbours' area, whereas an
                // interior surface (all corners outside) is kept.
                let [cx, cy, cz] = ink_core::grid::ijk(ci, [B as usize; 3]);
                let outside = (0..8).all(|k| !inside(fc[ink_core::grid::index([cx + (k & 1), cy + ((k >> 1) & 1), cz + ((k >> 2) & 1)], [n1; 3])]));
                let strictly_in = (0..3).all(|k| q[k] > a[k] + 1e-9 * h && q[k] < b[k] - 1e-9 * h);
                if outside && !strictly_in {
                    continue;
                }
                // The block's tape is valid only within one cell of the block.
                if (0..3).any(|k| q[k] < blo[k] - h || q[k] > bhi[k] + h) {
                    continue;
                }
                let ctr = scale(add(*a, *b), 0.5);
                if let Some(n) = crossing_cell(ctr, h, *q, *g, tol) {
                    out.push((*q, n, plane_area_in_cell(ctr, h, *q, n)));
                }
            }
            air_beside(t, ctx, &mut out, tol);
            Some((out, t.len()))
        },
        &|_, _| None,
    );
    (blocks, h)
}

/// Up to 8 Newton steps onto the zero set; a point that stops moving keeps its gradient.
fn newton(t: &Tape, ctx: &Ctx, p: &mut [V3], tol: f64, pin: impl Fn(&mut V3)) -> Vec<[f64; 4]> {
    let mut g = eval_grads(t, ctx, p);
    let mut active: Vec<usize> = (0..p.len()).collect();
    let mut moved = Vec::with_capacity(p.len());
    for _ in 0..8 {
        moved.clear();
        active.retain(|&i| {
            let (q, gr) = (&mut p[i], g[i]);
            let gg = gr[1] * gr[1] + gr[2] * gr[2] + gr[3] * gr[3];
            if gg > 0.0 && gr[0].is_finite() && gr[0].abs() > 1e-3 * tol * gg.sqrt() {
                *q = sub(*q, scale([gr[1], gr[2], gr[3]], gr[0] / gg));
                pin(q);
                moved.push(*q);
                true
            } else {
                false
            }
        });
        if moved.is_empty() {
            break;
        }
        for (&i, gr) in active.iter().zip(eval_grads(t, ctx, &moved)) {
            g[i] = gr;
        }
    }
    g
}

/// The normal at `q` if on the zero set and its tangent plane crosses the cell at `ctr`: half-open
/// and tolerant, so a surface on a cell boundary is kept by exactly one cell.
fn crossing_cell(ctr: V3, h: f64, q: V3, g: [f64; 4], tol: f64) -> Option<V3> {
    let grad = [g[1], g[2], g[3]];
    let n = direction(grad)?;
    let d = sub(ctr, q);
    let (s, reach) = (dot(d, n), 0.5 * h * (n[0].abs() + n[1].abs() + n[2].abs()));
    if !((g[0] / norm(grad)).abs() < tol) || s >= reach * (1.0 - CELL_TOL) || s < -reach * (1.0 + CELL_TOL) || norm(d) > h {
        return None;
    }
    Some(n)
}

/// Keeps samples with air beside them: a small value over its slope alone is no evidence (a term
/// 1e-10 under 0 everywhere reads as a surface where nothing is outside).
fn air_beside(t: &Tape, ctx: &Ctx, out: &mut Vec<(V3, V3, f64)>, tol: f64) {
    let step = 4.0 * tol;
    let probes: Vec<V3> = out.iter().flat_map(|(q, n, _)| [add(*q, scale(*n, step)), sub(*q, scale(*n, step))]).collect();
    let mut fp = Vec::new();
    eval_points(t, ctx, &probes, &mut fp);
    let mut k = 0;
    out.retain(|_| {
        let keep = !inside(fp[2 * k]) && fp[2 * k + 1] <= 0.0;
        k += 1;
        keep
    });
}

#[derive(Clone, Debug, serde::Serialize, serde::Deserialize)]
pub struct Sketch {
    pub area: f64,
    pub ops: f64,
}

impl Sketch {
    fn of(blocks: &[(Vec<(V3, V3, f64)>, usize)], whole: usize) -> Sketch {
        let (mut weighed, mut area) = (0.0, 0.0);
        for (b, len) in blocks {
            for (_, _, a) in b {
                (weighed, area) = (weighed + a * *len as f64, area + a);
            }
        }
        Sketch { area, ops: if area > 0.0 { weighed / area } else { whole as f64 } }
    }
}

#[derive(Clone, Debug, serde::Serialize, serde::Deserialize)]
pub struct Survey {
    pub h: f64,
    pub formed: Vec<u32>,
    pub unseen: Vec<(u32, usize, usize)>,
    pub loose: Option<Loose>,
    pub undefined: Vec<Case>,
    pub points: usize,
    pub interior: bool,
    pub sketch: Sketch,
}

#[derive(Clone, Debug, serde::Serialize, serde::Deserialize)]
pub struct Loose {
    pub p90: f64,
    pub share: f64,
    pub max: f64,
    pub at: V3,
}

#[derive(Clone, Debug, serde::Serialize, serde::Deserialize)]
pub struct Case {
    pub what: String,
    pub name: Option<u32>,
    pub count: usize,
    pub at: V3,
}

const SURVEYED: usize = 4000;

pub fn survey(shape: &Arc<Tape>, ctx: &Ctx, lo: V3, hi: V3, cells: f64, names: bool) -> Survey {
    surveys(&[(shape, lo, hi, names)], ctx, cells).pop().unwrap()
}

/// Each part surveyed once: instances of one part (one tape and inputs, but naming their own tags and
/// params) have one key, as for the cache, and one answer, kept in the part's own names.
pub fn surveys(asks: &[(&Arc<Tape>, V3, V3, bool)], ctx: &Ctx, cells: f64) -> Vec<Survey> {
    let asks: Vec<Part> = asks.par_iter().map(|&(shape, lo, hi, names)| Part::of(shape, ctx, lo, hi, cells, names)).collect();
    let parts = crate::cache::once_per_key(&asks.iter().map(|a| a.key).collect::<Vec<_>>(), |i| asks[i].part(cells));
    asks.par_iter().zip(parts).map(|(a, p)| p.and_then(|p| p.renamed(|k| a.names.tags().get(k as usize).copied())).unwrap_or_else(|| a.compute(cells))).collect()
}

/// `zero_volume` of each shape, each part once (as `surveys`) and all at once.
pub fn zero_volumes(shapes: &[Arc<Tape>], ctx: &Ctx, lo: V3, hi: V3, work: usize) -> Vec<Option<V3>> {
    let keys: Vec<_> = shapes.par_iter().map(|t| crate::cache::region_key(crate::code(), "zero-volume", &[t], ctx, (lo, hi), |fp| _ = fp.word(work as u64)).0).collect();
    crate::cache::once_per_key(&keys, |i| zero_volume(&shapes[i], ctx, lo, hi, work))
}

struct Part<'a> {
    shape: &'a Arc<Tape>,
    ctx: Ctx,
    lo: V3,
    hi: V3,
    names: Names,
    named: bool,
    key: Option<u128>,
}

impl<'a> Part<'a> {
    fn of(shape: &'a Arc<Tape>, ctx: &Ctx, lo: V3, hi: V3, cells: f64, named: bool) -> Part<'a> {
        let (key, ctx) = crate::cache::region_key(crate::code(), "survey", &[shape], ctx, (lo, hi), |fp| _ = fp.f64(cells).word(named as u64));
        let names = Names::of(&[shape], &ctx);
        Part { shape, ctx, lo, hi, names, named, key }
    }

    /// In the part's names (`Names::tag`); None where an answer names a tag its tape does not.
    fn part(&self, cells: f64) -> Option<Survey> {
        let own = |t| Some(self.names.tag(t)).filter(|&k| k != u32::MAX);
        crate::cache::answer_if(crate::cache::stored(self.key), || self.compute(cells).renamed(own), Option::is_some)
    }

    fn compute(&self, cells: f64) -> Survey {
        let (shape, ctx, lo, hi) = (self.shape, &self.ctx, self.lo, self.hi);
        let ((h, sketch, interior, undefined, points, loose), (formed, unseen)) = rayon::join(
            || {
                let (blocks, h) = samples(shape, ctx, lo, hi, cells);
                let sketch = Sketch::of(&blocks, shape.len());
                let samples: Vec<(V3, V3, f64)> = blocks.into_iter().flat_map(|b| b.0).collect();
                let interior = interior(shape, ctx, &samples, h);
                let pts: Vec<V3> = samples.into_iter().map(|p| p.0).collect();
                let ((undefined, points), loose) = rayon::join(|| undefined(shape, ctx, &pts, lo, hi), || loose(shape, ctx, &pts, crate::query::max_extent(lo, hi) / cells));
                (h, sketch, interior, undefined, points, loose)
            },
            || {
                if self.named { surface_names(shape, ctx, lo, hi, cells) } else { Default::default() }
            },
        );
        Survey { h, formed, unseen, loose, undefined, points, interior, sketch }
    }
}

impl Survey {
    /// Each tag `t` named as `to(t)`; None where one has no name there.
    fn renamed(mut self, to: impl Fn(u32) -> Option<u32>) -> Option<Survey> {
        self.formed = self.formed.into_iter().map(&to).collect::<Option<_>>()?;
        self.unseen = self.unseen.into_iter().map(|(t, n, f)| Some((to(t)?, n, f))).collect::<Option<_>>()?;
        for c in &mut self.undefined {
            c.name = c.name.map(|t| to(t).ok_or(())).transpose().ok()?;
        }
        self.formed.sort_unstable();
        self.unseen.sort_unstable();
        Some(self)
    }
}

fn survey_inputs(shape: &Tape, ctx: &Ctx, cells: f64, names: bool, fp: &mut ink_core::graph::Fingerprint) {
    ink_core::tape::Names::of(&[shape], &ctx.project(&[shape])).raw(fp.f64(cells).word(names as u64));
}

pub fn survey_cached(shape: &Arc<Tape>, ctx: &Ctx, lo: V3, hi: V3, cells: f64, names: bool) -> Option<Survey> {
    let a = Part::of(shape, ctx, lo, hi, cells, names);
    crate::cache::stored_answer::<Option<Survey>>(a.key)??.renamed(|k| a.names.tags().get(k as usize).copied())
}

pub fn zero_volume(shape: &Arc<Tape>, ctx: &Ctx, lo: V3, hi: V3, work: usize) -> Option<V3> {
    let mut queue = std::collections::VecDeque::from([(std::array::from_fn::<_, 3, _>(|k| I::new(lo[k], hi[k])), shape.clone())]);
    let mut spent = 0;
    while let Some((b, t)) = queue.pop_front() {
        spent += t.len();
        if spent > work {
            return None;
        }
        let mut ch = vec![BOTH; t.len()];
        let r = eval_interval(&t, ctx, b, Some(&mut ch));
        if r.lo > 0.0 || r.hi < 0.0 {
            continue;
        }
        if r == I::point(0.0) && b.iter().all(|x| x.hi > x.lo) {
            return Some(b.map(|x| x.mid()));
        }
        let k = (0..3).max_by(|&i, &j| (b[i].hi - b[i].lo).total_cmp(&(b[j].hi - b[j].lo))).unwrap();
        let m = b[k].mid();
        if !(b[k].lo < m && m < b[k].hi) {
            continue;
        }
        let sub = t.narrowed(&ch);
        let (mut a, mut c) = (b, b);
        a[k] = I::new(b[k].lo, m);
        c[k] = I::new(m, b[k].hi);
        queue.extend([(a, sub.clone()), (c, sub)]);
    }
    None
}

fn samples(shape: &Arc<Tape>, ctx: &Ctx, lo: V3, hi: V3, cells: f64) -> (Vec<(Vec<(V3, V3, f64)>, usize)>, f64) {
    let first = surface_blocks(shape, ctx, lo, hi, cells.min(16.0));
    let n: usize = first.0.iter().map(|b| b.0.len()).sum();
    if n >= SURVEYED || cells <= 16.0 {
        return first;
    }
    surface_blocks(shape, ctx, lo, hi, (16.0 * (SURVEYED as f64 / n.max(1) as f64).sqrt()).min(cells))
}

fn interior(shape: &Tape, ctx: &Ctx, samples: &[(V3, V3, f64)], h: f64) -> bool {
    let mut f = Vec::new();
    samples.chunks(1024).any(|c| {
        let inner: Vec<V3> = c.iter().map(|(p, n, _)| sub(*p, scale(*n, 1e-3 * h))).collect();
        eval_points(shape, ctx, &inner, &mut f);
        f.iter().any(|&v| inside(v))
    })
}

/// (formed, unseen): a name on no path of any cell's simplified tape is proven to form none;
/// unseen is a sample's answer, not a bound.
pub fn surface_names(shape: &Arc<Tape>, ctx: &Ctx, lo: V3, hi: V3, cells: f64) -> (Vec<u32>, Vec<(u32, usize, usize)>) {
    let ext = crate::query::max_extent(lo, hi);
    let h = ext / cells / FINER as f64;
    let (grid, top) = root_for(sub(lo, [h * FINER as f64; 3]), add(hi, [h * FINER as f64; 3]), h, 1);
    let found = Found { tol: surface_tolerance(ext), names: Mutex::new((HashMap::new(), HashSet::new())), later: Mutex::new(Vec::new()) };
    names_below(shape, ctx, &grid, top, &found);
    let mut later = std::mem::take(&mut *found.later.lock().unwrap());
    later.sort_by_key(|(c, _)| c.i);
    let (on, seen) = found.names.lock().unwrap().clone();
    let paths: Vec<Vec<u32>> = later.iter().map(|(_, sub)| names_on_paths(sub)).collect();
    let mut pick = vec![false; later.len()];
    let unseen_names: Vec<u32> = on.keys().filter(|t| !seen.contains(t)).copied().collect();
    for t in &unseen_names {
        let mine: Vec<usize> = (0..later.len()).filter(|&k| paths[k].contains(t)).collect();
        let m = mine.len().min(SOUGHT);
        (0..m).for_each(|k| pick[mine[k * mine.len() / m]] = true);
    }
    let sought: HashMap<u32, usize> = unseen_names.iter().map(|t| (*t, (0..later.len()).filter(|&k| pick[k] && paths[k].contains(t)).count())).collect();
    let later: Vec<_> = later.into_iter().zip(pick).filter_map(|(c, p)| p.then_some(c)).collect();
    later.par_iter().for_each(|(cell, sub)| cell.children().par_iter().for_each(|k| names_below(sub, ctx, &grid, *k, &found)));
    let (on, seen) = found.names.into_inner().unwrap();
    let sorted = |s: HashSet<u32>| {
        let mut v: Vec<u32> = s.into_iter().collect();
        v.sort_unstable();
        v
    };
    let mut unseen: Vec<(u32, usize, usize)> = on.into_iter().filter(|(t, _)| !seen.contains(t)).map(|(t, n)| (t, n, sought.get(&t).copied().unwrap_or(0))).collect();
    unseen.sort_unstable();
    (sorted(seen), unseen)
}

pub fn surface_names_over(
    shape: &Arc<Tape>,
    cells: f64,
    span: (f64, f64),
    names: &[u32],
    first: (Vec<u32>, Vec<(u32, usize, usize)>),
    mut at: impl FnMut(f64) -> Option<(Ctx, V3, V3)>,
    over: Option<(&Ctx, V3, V3)>,
) -> (Vec<u32>, Vec<(u32, usize, usize)>, usize) {
    let (mut formed, unseen) = first;
    let mut found: HashMap<u32, (usize, usize)> = unseen.into_iter().map(|(t, n, f)| (t, (n, f))).collect();
    let asked: Vec<u32> = names.iter().filter(|t| !formed.contains(t)).copied().collect();
    let mut can: HashSet<u32> = match over {
        Some((ctx, lo, hi)) => memo_names("names-over", shape, ctx, (lo, hi), cells, &asked, |c| names_over(shape, c, lo, hi, cells, &asked)),
        None => names_on_paths(shape).into_iter().collect(),
    };
    can.extend(found.keys());
    can.retain(|t| asked.contains(t));
    let mut looked = 1;
    let len = span.1 - span.0;
    let halvings = (1..MOMENTS.ilog2() + 1).flat_map(|d| (1..1u32 << d).step_by(2).map(move |k| k as f64 / (1u32 << d) as f64));
    for t in halvings.map(|f| span.0 + f * len) {
        if can.iter().all(|t| formed.contains(t)) {
            break;
        }
        let Some((ctx, lo, hi)) = at(t) else { continue };
        looked += 1;
        let (seen, unseen) = memo_names("surface-names", shape, &ctx, (lo, hi), cells, &[], |c| surface_names(shape, c, lo, hi, cells));
        formed.extend(seen.into_iter().filter(|t| !formed.contains(t)).collect::<Vec<_>>());
        for (t, n, f) in unseen {
            let e = found.entry(t).or_default();
            *e = (e.0.max(n), e.1.max(f));
        }
    }
    formed.sort_unstable();
    let mut unseen: Vec<(u32, usize, usize)> =
        can.into_iter().filter(|t| !formed.contains(t)).map(|t| (t, found.get(&t).map_or(0, |e| e.0), found.get(&t).map_or(0, |e| e.1))).collect();
    unseen.sort_unstable();
    (formed, unseen, looked)
}

const MOMENTS: u32 = 16;

fn memo_names<T: serde::Serialize + serde::de::DeserializeOwned + std::fmt::Debug>(
    query: &str,
    shape: &Arc<Tape>,
    ctx: &Ctx,
    region: (V3, V3),
    cells: f64,
    asked: &[u32],
    compute: impl FnOnce(&Ctx) -> T,
) -> T {
    let inputs = |fp: &mut ink_core::graph::Fingerprint| {
        asked.iter().for_each(|&t| _ = fp.word(t as u64));
        survey_inputs(shape, ctx, cells, true, fp)
    };
    crate::cache::memo_region(crate::code(), query, &[shape], ctx, region, inputs, compute)
}

fn names_over(shape: &Arc<Tape>, ctx: &Ctx, lo: V3, hi: V3, cells: f64, asked: &[u32]) -> HashSet<u32> {
    let h = crate::query::max_extent(lo, hi) / cells;
    let (grid, top) = root_for(sub(lo, [h; 3]), add(hi, [h; 3]), h, 1);
    let found = Mutex::new(HashSet::new());
    fn below(tape: &Arc<Tape>, ctx: &Ctx, grid: &Grid, cell: Cell, asked: &[u32], found: &Mutex<HashSet<u32>>) {
        let mut ch = vec![BOTH; tape.len()];
        let r = eval_interval(tape, ctx, grid.cell_box(cell), Some(&mut ch));
        if r.none_inside() || r.all_inside() {
            return;
        }
        let sub = tape.narrowed(&ch);
        let names: Vec<u32> = names_on_paths(&sub).into_iter().filter(|t| asked.contains(t)).collect();
        {
            let mut f = found.lock().unwrap();
            if names.iter().all(|t| f.contains(t)) {
                return;
            }
            if cell.size <= 1 {
                f.extend(names);
                return;
            }
        }
        cell.children().par_iter().for_each(|k| below(&sub, ctx, grid, *k, asked, found));
    }
    below(shape, ctx, &grid, top, asked, &found);
    found.into_inner().unwrap()
}

const FINER: i64 = 8;
const SOUGHT: usize = 64;

struct Found {
    tol: f64,
    names: Mutex<(HashMap<u32, usize>, HashSet<u32>)>,
    later: Mutex<Vec<(Cell, Arc<Tape>)>>,
}

fn names_below(tape: &Arc<Tape>, ctx: &Ctx, grid: &Grid, cell: Cell, found: &Found) {
    let mut ch = vec![BOTH; tape.len()];
    let r = eval_interval(tape, ctx, grid.cell_box(cell), Some(&mut ch));
    if r.none_inside() || r.all_inside() {
        return;
    }
    // Children's tapes are simplified from this one, so their paths are a subset of its own.
    let sub = tape.narrowed(&ch);
    let names = names_on_paths(&sub);
    {
        let mut f = found.names.lock().unwrap();
        if names.iter().all(|t| f.1.contains(t)) {
            return;
        }
        if cell.size == FINER {
            names.iter().for_each(|&t| *f.0.entry(t).or_default() += 1);
        }
    }
    if cell.size > FINER {
        cell.children().par_iter().for_each(|k| names_below(&sub, ctx, grid, *k, found));
    } else if !seen_in(&sub, ctx, grid, cell, &names, found) {
        if cell.size == FINER {
            found.later.lock().unwrap().push((cell, sub));
        } else if cell.size > 1 {
            cell.children().par_iter().for_each(|k| names_below(&sub, ctx, grid, *k, found));
        }
    }
}

fn seen_in(sub: &Tape, ctx: &Ctx, grid: &Grid, cell: Cell, names: &[u32], found: &Found) -> bool {
    let tol = found.tol;
    let (lo, hi) = grid.cell_bounds(cell);
    let h = hi[0] - lo[0];
    let starts: Vec<V3> = (0..27).map(|i| std::array::from_fn(|k| lo[k] + h * ((i / [1, 3, 9][k]) % 3) as f64 / 3.0 + h / 6.0)).collect();
    let e = 1e-3 * h;
    for (p, n) in onto(sub, ctx, starts, tol).into_iter().flatten() {
        if (0..3).any(|k| p[k] < lo[k] - 0.5 * h || p[k] > hi[k] + 0.5 * h) {
            continue;
        }
        // Surface only where the sign changes across it: a zero the field keeps one sign around is none.
        let Some(p) = ink_core::sign::crossing(sub, ctx, p, n, e, tol) else {
            continue;
        };
        let mut here = decided_names(sub, ctx, p, tol);
        here.retain(|t| !found.names.lock().unwrap().1.contains(t));
        if here.is_empty() {
            continue;
        }
        let u = unit(cross(n, if n[0].abs() < 0.6 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] }));
        let v = cross(n, u);
        let around: Vec<V3> = [u, v, scale(u, -1.0), scale(v, -1.0)].iter().map(|d| add(p, scale(*d, e))).collect();
        for q in onto(sub, ctx, around, tol) {
            match q {
                Some((q, _)) => {
                    let there = decided_names(sub, ctx, q, tol);
                    here.retain(|t| there.contains(t));
                }
                None => here.clear(),
            }
        }
        let mut f = found.names.lock().unwrap();
        f.1.extend(here);
        if names.iter().all(|t| f.1.contains(t)) {
            return true;
        }
    }
    false
}

fn onto(t: &Tape, ctx: &Ctx, mut pts: Vec<V3>, tol: f64) -> Vec<Option<(V3, V3)>> {
    let g = newton(t, ctx, &mut pts, tol, |_| {});
    pts.into_iter()
        .zip(g)
        .map(|(p, g)| {
            let n = direction([g[1], g[2], g[3]])?;
            ((g[0] / norm([g[1], g[2], g[3]])).abs() < tol).then_some((p, n))
        })
        .collect()
}

fn loose(tape: &Arc<Tape>, ctx: &Ctx, pts: &[V3], h: f64) -> Option<Loose> {
    let step = (pts.len() / 2000).max(1);
    let sample: Vec<V3> = pts.iter().step_by(step).copied().collect();
    if sample.is_empty() {
        return None;
    }
    let batch = |n: usize| ink_core::eval::L * n;
    let grads: Vec<_> = sample.par_chunks(batch(2)).flat_map_iter(|chunk| eval_grads(tape, ctx, chunk)).collect();
    // Small boxes: a coarse box straddling a chain's pieces is loose for a reason refinement removes.
    let r = 0.25 * h;
    // Corner range bounds variation where the gradient says nothing (0 on a crease |x - c|).
    let corners: Vec<V3> = sample.iter().flat_map(|p| (0..8).map(move |k| std::array::from_fn(|a| p[a] + if (k >> a) & 1 == 1 { r } else { -r }))).collect();
    let at: Vec<_> = corners
        .par_chunks(batch(8))
        .flat_map_iter(|chunk| {
            let mut values = Vec::new();
            eval_points(tape, ctx, chunk, &mut values);
            values
        })
        .collect();
    let boxes: Vec<[I; 3]> = sample.iter().map(|p| p.map(|v| I::new(v - r, v + r))).collect();
    let variation: Vec<_> = grads
        .iter()
        .zip(at.chunks(8))
        .map(|(gr, at)| {
            let slope = (gr[1] * gr[1] + gr[2] * gr[2] + gr[3] * gr[3]).sqrt().max(1e-12);
            let (lo, hi) = at.iter().fold((gr[0], gr[0]), |(lo, hi), &v| (lo.min(v), hi.max(v)));
            (2.0 * 3f64.sqrt() * r * slope).max(hi - lo)
        })
        .collect();
    use std::sync::atomic::{AtomicU64, AtomicUsize, Ordering::Relaxed};
    let ratios: Vec<_> = (0..sample.len()).map(|_| AtomicU64::new(0)).collect();
    let rank = (sample.len() - 1) * 9 / 10;
    let below = AtomicUsize::new(0);
    // Past this many ratios <= 5 the rest cannot change the verdict, nor put a negative NaN at p90.
    let need = (rank + 1).max(sample.len() - rank);
    let done = || below.load(Relaxed) >= need;
    interval_visit(tape, ctx, &boxes, &done, &|i, w| {
        let ratio = (w.hi - w.lo) / variation[i];
        ratios[i].store(ratio.to_bits(), Relaxed);
        if ratio <= 5.0 {
            below.fetch_add(1, Relaxed);
        }
    });
    if done() {
        return None;
    }
    let ratios: Vec<_> = ratios.into_iter().map(|r| f64::from_bits(r.into_inner())).collect();
    let mut sorted = ratios.clone();
    sorted.sort_by(f64::total_cmp);
    let p90 = sorted[rank];
    if p90 <= 5.0 {
        return None;
    }
    let share = ratios.iter().filter(|&&x| x > 5.0).count() as f64 / ratios.len() as f64;
    let (k, _) = ratios.iter().enumerate().fold((0, 0.0), |b, (k, &x)| if x > b.1 { (k, x) } else { b });
    Some(Loose { p90, share, max: sorted[sorted.len() - 1], at: sample[k] })
}

/// Each box's bounds read on the tape simplified over an octree cell holding it: the same bounds,
/// but a long tape is read whole only near the root.
pub fn intervals_over(tape: &Arc<Tape>, ctx: &Ctx, boxes: &[[I; 3]]) -> Vec<I> {
    let out: Vec<_> = boxes.iter().map(|_| std::sync::OnceLock::new()).collect();
    interval_visit(tape, ctx, boxes, &|| false, &|i, v| {
        out[i].set(v).unwrap();
    });
    out.into_iter().map(|v| v.into_inner().unwrap()).collect()
}

fn interval_visit(tape: &Arc<Tape>, ctx: &Ctx, boxes: &[[I; 3]], done: &(impl Fn() -> bool + Sync), visit: &(impl Fn(usize, I) + Sync)) {
    fn split(tape: &Arc<Tape>, ctx: &Ctx, boxes: &[[I; 3]], cell: [I; 3], idx: Vec<usize>, done: &(impl Fn() -> bool + Sync), visit: &(impl Fn(usize, I) + Sync)) {
        if done() {
            return;
        }
        let mut ch = vec![BOTH; tape.len()];
        counted(tape);
        eval_interval(tape, ctx, cell, Some(&mut ch));
        let sub = tape.narrowed(&ch);
        let mid = cell.map(|x| x.mid());
        let cut: [bool; 3] = std::array::from_fn(|a| {
            let widest = idx.iter().map(|&i| boxes[i][a].hi - boxes[i][a].lo).fold(0.0, f64::max);
            cell[a].hi - cell[a].lo > 2.0 * widest && cell[a].lo < mid[a] && mid[a] < cell[a].hi
        });
        let octant = |b: &[I; 3]| -> Option<usize> {
            if !cut.iter().any(|&c| c) {
                return None;
            }
            (0..3).filter(|&a| cut[a]).try_fold(0, |o, a| {
                if b[a].hi <= mid[a] {
                    Some(o)
                } else if b[a].lo >= mid[a] {
                    Some(o | 1 << a)
                } else {
                    None
                }
            })
        };
        let mut parts: Vec<Vec<usize>> = vec![Vec::new(); 8];
        let mut here = Vec::new();
        for i in idx {
            match octant(&boxes[i]) {
                Some(o) => parts[o].push(i),
                None => here.push(i),
            }
        }
        for p in parts.iter_mut().filter(|p| p.len() == 1) {
            here.append(p);
        }
        parts.into_par_iter().enumerate().filter(|(_, p)| !p.is_empty()).for_each(|(o, p)| {
            let c: [I; 3] = std::array::from_fn(|a| match (cut[a], o >> a & 1) {
                (false, _) => cell[a],
                (true, 0) => I::new(cell[a].lo, mid[a]),
                _ => I::new(mid[a], cell[a].hi),
            });
            split(&sub, ctx, boxes, c, p, done, visit);
        });
        let read = |&i: &usize| {
            if !done() {
                counted(&sub);
                visit(i, eval_interval(&sub, ctx, boxes[i], None));
            }
        };
        if sub.len() >= 4096 {
            here.par_iter().for_each(read);
        } else {
            here.iter().for_each(read);
        }
    }
    if !boxes.is_empty() {
        let cell: [I; 3] = std::array::from_fn(|a| boxes.iter().map(|b| b[a]).reduce(|x, y| I::new(x.lo.min(y.lo), x.hi.max(y.hi))).unwrap());
        split(tape, ctx, boxes, cell, (0..boxes.len()).collect(), done, visit);
    }
}

#[cfg(test)]
thread_local!(static READ: std::cell::Cell<usize> = const { std::cell::Cell::new(0) });

fn counted(_tape: &Tape) {
    #[cfg(test)]
    READ.with(|r| r.set(r.get() + _tape.len()));
}

pub fn undefined(tape: &Tape, ctx: &Ctx, surface: &[V3], lo: V3, hi: V3) -> (Vec<Case>, usize) {
    const N: usize = 16;
    let grid = (0..N * N * N).map(|i| -> V3 {
        let k = ink_core::grid::ijk(i, [N; 3]);
        std::array::from_fn(|a| lo[a] + (hi[a] - lo[a]) * (k[a] as f64 + 0.5) / N as f64)
    });
    let pts: Vec<V3> = surface.iter().step_by((surface.len() / 4000).max(1)).copied().chain(grid).collect();
    let mut cases = ink_core::eval::undefined_cases(tape, ctx, &pts);
    let mut seen = HashSet::new();
    cases.retain(|u| seen.insert((u.what, u.name)));
    (cases.into_iter().map(|u| Case { what: u.what.to_string(), name: u.name, count: u.count, at: u.at }).collect(), pts.len())
}

/// A plane on the cube's boundary, or outside it by rounding within CELL_TOL, counts as just inside.
pub fn plane_area_in_cell(c: V3, h: f64, q: V3, n: V3) -> f64 {
    let corner = |k: usize| -> V3 { std::array::from_fn(|a| c[a] + if (k >> a) & 1 == 1 { 0.5 * h } else { -0.5 * h }) };
    let reach = 0.5 * h * (n[0].abs() + n[1].abs() + n[2].abs());
    let s = dot(sub(c, q), n);
    if s.abs() > reach * (1.0 + CELL_TOL) {
        return 0.0;
    }
    let s = s.clamp(-reach * (1.0 - CELL_TOL), reach * (1.0 - CELL_TOL));
    let sd: Vec<f64> = (0..8).map(|k| dot(sub(corner(k), c), n) + s).collect();
    let mut pts: Vec<V3> = Vec::with_capacity(6);
    for k in 0..8 {
        for a in 0..3 {
            let m = k | (1 << a);
            if m == k {
                continue;
            }
            let (s0, s1) = (sd[k], sd[m]);
            if (s0 < 0.0) != (s1 < 0.0) {
                let t = s0 / (s0 - s1);
                pts.push(add(corner(k), scale(sub(corner(m), corner(k)), t)));
            }
        }
    }
    if pts.len() < 3 {
        return 0.0;
    }
    let ctr = scale(pts.iter().fold([0.0; 3], |acc, p| add(acc, *p)), 1.0 / pts.len() as f64);
    let e1 = unit(sub(pts[0], ctr));
    let e2 = cross(n, e1);
    pts.sort_by(|x, y| {
        let (dx, dy) = (sub(*x, ctr), sub(*y, ctr));
        libm::atan2(dot(dx, e2), dot(dx, e1)).total_cmp(&libm::atan2(dot(dy, e2), dot(dy, e1)))
    });
    let mut area = 0.0;
    for i in 0..pts.len() {
        let (p0, p1) = (sub(pts[i], ctr), sub(pts[(i + 1) % pts.len()], ctr));
        area += 0.5 * norm(cross(p0, p1));
    }
    area
}

/// Thinnest wall by inward rays from surface samples: (where, upper end of its distance interval).
/// Features thinner than a quarter grid step (`max_extent / cells / 4`) may be missed.
/// A ray stops past the thinnest found so far, so the answer equals tracing every ray in full.
pub fn thickness(shape: &Arc<Tape>, ctx: &Ctx, lo: V3, hi: V3, cells: f64) -> Result<Option<(V3, f64)>, Stopped> {
    if crate::stop::reached() {
        return Err(Stopped);
    }
    let (pts, h) = thickness_samples(shape, ctx, lo, hi, cells);
    let local = Local::new(shape, ctx, sub(lo, [h; 3]), 4.0 * h);
    thinnest(&local, &pts, h, norm(sub(hi, lo)) + 4.0 * h)
}

fn thickness_samples(shape: &Arc<Tape>, ctx: &Ctx, lo: V3, hi: V3, cells: f64) -> (Vec<(V3, V3, f64)>, f64) {
    let ext = crate::query::max_extent(lo, hi);
    let h = ext / cells;
    let diag = norm(sub(hi, lo)) + 4.0 * h;
    if let Some(pts) = extrusion_samples(shape, ctx, lo, hi, ext, h, diag) {
        return (pts, h);
    }
    surface(shape, ctx, lo, hi, cells)
}

fn extrusion_samples(shape: &Arc<Tape>, ctx: &Ctx, lo: V3, hi: V3, ext: f64, h: f64, diag: f64) -> Option<Vec<(V3, V3, f64)>> {
    if !(h > 0.0 && h.is_finite() && diag.is_finite() && lo.iter().chain(hi.iter()).all(|x| x.is_finite())) {
        return None;
    }
    let pad = [lo[0] - h, lo[1] - h, lo[2] - h];
    let padhi = [hi[0] + h, hi[1] + h, hi[2] + h];
    let read = shape.space_read();
    if let Some(axis) = (0..3).find(|&k| !read[k])
        && read.iter().any(|&r| r)
    {
        let first_slice = 0.5 * (pad[axis] + (pad[axis] + h).min(padhi[axis]));
        return Some(surface_profile(shape, ctx, lo, hi, ext, h, axis, first_slice));
    }
    let tol = surface_tolerance(ext);
    let (entry_reach, eps) = (1e-3 * h, 0.05 * h);
    let mut best: Option<(usize, Arc<Tape>, f64, f64)> = None;
    for k in 0..3 {
        let reach_box: [I; 3] = std::array::from_fn(|j| if j == k { I::new(pad[k], padhi[k]) } else { I::new((lo[j] - diag).next_down(), (hi[j] + diag).next_up()) });
        let ta = crate::query::signed(shape, ctx, reach_box);
        let cs = ta.conjuncts();
        if !cs.iter().all(|c| c.2 & (1 << k) == 0 || c.2 == (1 << k)) {
            continue;
        }
        let mut profile_terms = Vec::new();
        let mut span_terms = Vec::new();
        let mut profile_axes = 0u8;
        for &(i, below, axes) in &cs {
            if axes == (1 << k) {
                span_terms.push((i, below));
            } else {
                profile_terms.push((i, below));
                profile_axes |= axes;
            }
        }
        if profile_terms.is_empty() || span_terms.is_empty() || profile_axes == 0 {
            continue;
        }
        let span = ta.cone_terms(&span_terms);
        if !crate::scope::read_params(&span, ctx).is_empty() || crate::scope::spans_t(&span, ctx) {
            continue;
        }
        let Some((z0, z1)) = certify_span(&span, ctx, k, pad[k], padhi[k], h, tol, entry_reach, eps) else {
            continue;
        };
        if best.as_ref().is_none_or(|b| z1 - z0 > b.3 - b.2) {
            best = Some((k, Arc::new(ta.cone_terms(&profile_terms)), z0, z1));
        }
    }
    let (axis, profile, z0, z1) = best?;
    let z_mid = I::new(z0, z1).mid();
    let mut pts = surface_profile(&profile, ctx, lo, hi, ext, h, axis, z_mid);
    let p_in = cap_point(&profile, ctx, lo, hi, pad, padhi, h, axis, &pts)?;
    for (z, side) in [(z0, -1.0), (z1, 1.0)] {
        let (mut p, mut n) = (p_in, [0.0; 3]);
        (p[axis], n[axis]) = (z, side);
        pts.push((p, n, 0.0));
    }
    Some(pts)
}

fn certify_span(span: &Tape, ctx: &Ctx, k: usize, lo_k: f64, hi_k: f64, h: f64, tol: f64, entry_reach: f64, eps: f64) -> Option<(f64, f64)> {
    let at_k = |x: I| {
        let mut b = [I::point(0.0); 3];
        b[k] = x;
        b
    };
    let whole = eval_interval(span, ctx, at_k(I::new(lo_k, hi_k)), None);
    if whole.lo > 0.0 || whole.hi < 0.0 {
        return None;
    }
    let widen = |up: bool| {
        let b = find_span_end(span, ctx, k, I::new(lo_k, hi_k), up, 0.25 * tol)?;
        let w = (0.25 * tol).max(b.hi - b.lo);
        Some(I::new((b.lo - w).next_down(), (b.hi + w).next_up()))
    };
    let (b0, b1) = (widen(true)?, widen(false)?);
    if !b0.is_finite() || !b1.is_finite() {
        return None;
    }
    if !(lo_k < b0.lo && b0.hi < b1.lo && b1.hi < hi_k) {
        return None;
    }
    if !(b0.lo - entry_reach >= lo_k && b1.hi + eps <= hi_k) {
        return None;
    }
    if !(eval_interval(span, ctx, at_k(I::new(lo_k, b0.lo)), None).lo > 0.0) {
        return None;
    }
    if !(eval_interval(span, ctx, at_k(I::new(b1.hi, hi_k)), None).lo > 0.0) {
        return None;
    }
    if !(eval_interval(span, ctx, at_k(I::new(b0.hi, b1.lo)), None).hi < 0.0) {
        return None;
    }
    if !(eval_interval_grad(span, ctx, at_k(b0)).d[k].hi < 0.0) {
        return None;
    }
    if !(eval_interval_grad(span, ctx, at_k(b1)).d[k].lo > 0.0) {
        return None;
    }
    let z0 = bisect_span_root(span, ctx, k, b0.lo, b0.hi, false);
    let z1 = bisect_span_root(span, ctx, k, b1.lo, b1.hi, true);
    if !(z1 - z0 >= h) {
        return None;
    }
    let z_mid = I::new(z0, z1).mid();
    let cap_lo = I::new((z0 - 0.5 * h).max(lo_k), (z0 + 0.5 * h).min(z_mid - 1e-6 * h));
    let cap_hi = I::new((z1 - 0.5 * h).max(z_mid + 1e-6 * h), (z1 + 0.5 * h).min(hi_k));
    if !(cap_lo.lo < cap_lo.hi && eval_interval_grad(span, ctx, at_k(cap_lo)).d[k].hi < 0.0) {
        return None;
    }
    if !(cap_hi.lo < cap_hi.hi && eval_interval_grad(span, ctx, at_k(cap_hi)).d[k].lo > 0.0) {
        return None;
    }
    let iz = ((z_mid - lo_k) / h - 0.5).round() as i64;
    let z_cell = lo_k + (iz as f64 + 0.5) * h;
    if !(b0.hi < z_cell && z_cell < b1.lo) {
        return None;
    }
    Some((z0, z1))
}

fn find_span_end(span: &Tape, ctx: &Ctx, k: usize, x: I, up: bool, tol: f64) -> Option<I> {
    let mut b = [I::point(0.0); 3];
    b[k] = x;
    if eval_interval(span, ctx, b, None).lo > 0.0 {
        return None;
    }
    let m = x.mid();
    if x.hi - x.lo <= tol || !(x.lo < m && m < x.hi) {
        return Some(x);
    }
    let (l, h) = (I::new(x.lo, m), I::new(m, x.hi));
    let (first, then) = if up { (l, h) } else { (h, l) };
    find_span_end(span, ctx, k, first, up, tol).or_else(|| find_span_end(span, ctx, k, then, up, tol))
}

fn bisect_span_root(span: &Tape, ctx: &Ctx, k: usize, mut lo: f64, mut hi: f64, rising: bool) -> f64 {
    for _ in 0..64 {
        let mid = I::new(lo, hi).mid();
        if !(lo < mid && mid < hi) {
            break;
        }
        let mut p = [0.0; 3];
        p[k] = mid;
        let v = eval_point(span, ctx, p);
        if !v.is_finite() {
            break;
        }
        if (v < 0.0) == rising {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    I::new(lo, hi).mid()
}

fn surface_profile(profile: &Arc<Tape>, ctx: &Ctx, lo: V3, hi: V3, ext: f64, h: f64, axis: usize, slice: f64) -> Vec<(V3, V3, f64)> {
    const B: i64 = 4;
    let [u, v] = across(axis);
    let (pad, padhi) = ([lo[u] - h, lo[v] - h], [hi[u] + h, hi[v] + h]);
    let ext_uv = (padhi[0] - pad[0]).max(padhi[1] - pad[1]).max(h);
    let n = ((ext_uv / h).ceil() as i64).max(1);
    let mut size = B;
    while size < n || pad[0] + h * (size as f64) < padhi[0] || pad[1] + h * (size as f64) < padhi[1] {
        match size.checked_mul(2) {
            Some(s) if s <= 1 << 62 => size = s,
            _ => break,
        }
    }
    let tol = surface_tolerance(ext);
    let make_v3 = |a: f64, b: f64| -> V3 {
        let mut p = [0.0; 3];
        p[u] = a;
        p[v] = b;
        p[axis] = slice;
        p
    };
    #[allow(clippy::too_many_arguments)]
    fn descend_2d(
        tape: &Arc<Tape>,
        ctx: &Ctx,
        pad: [f64; 2],
        padhi: [f64; 2],
        h: f64,
        tol: f64,
        u: usize,
        v: usize,
        axis: usize,
        slice: f64,
        bi: [i64; 2],
        size: i64,
        make_v3: &(impl Fn(f64, f64) -> V3 + Sync),
    ) -> Vec<(V3, V3, f64)> {
        let blo = [(pad[0] + h * bi[0] as f64).max(pad[0]), (pad[1] + h * bi[1] as f64).max(pad[1])];
        let bhi = [(pad[0] + h * (bi[0] + size) as f64).min(padhi[0]), (pad[1] + h * (bi[1] + size) as f64).min(padhi[1])];
        if blo[0] > bhi[0] || blo[1] > bhi[1] {
            return Vec::new();
        }
        let mut ch = vec![BOTH; tape.len()];
        let mut b = [I::point(slice); 3];
        b[u] = I::new(blo[0] - h, bhi[0] + h);
        b[v] = I::new(blo[1] - h, bhi[1] + h);
        let r = eval_interval(tape, ctx, b, Some(&mut ch));
        if r.clear_of_surface() || r.all_inside() {
            return Vec::new();
        }
        let sub_tape = tape.narrowed(&ch);
        if size > B {
            let half = size / 2;
            let children = [[bi[0], bi[1]], [bi[0] + half, bi[1]], [bi[0], bi[1] + half], [bi[0] + half, bi[1] + half]];
            return children.par_iter().flat_map(|&c| descend_2d(&sub_tape, ctx, pad, padhi, h, tol, u, v, axis, slice, c, half, make_v3)).collect();
        }
        let mut boxes = Vec::with_capacity((B * B) as usize);
        let mut coords = Vec::with_capacity((B * B) as usize);
        for iy in 0..B {
            for ix in 0..B {
                let a = [(pad[0] + h * (bi[0] + ix) as f64).max(pad[0]), (pad[1] + h * (bi[1] + iy) as f64).max(pad[1])];
                let c = [(pad[0] + h * (bi[0] + ix + 1) as f64).min(padhi[0]), (pad[1] + h * (bi[1] + iy + 1) as f64).min(padhi[1])];
                if a[0] <= c[0] && a[1] <= c[1] {
                    boxes.push((a, c));
                    coords.push((ix as usize, iy as usize));
                }
            }
        }
        if boxes.is_empty() {
            return Vec::new();
        }
        let mut p: Vec<V3> = boxes.iter().map(|(a, c)| make_v3(0.5 * (a[0] + c[0]), 0.5 * (a[1] + c[1]))).collect();
        let g = newton(&sub_tape, ctx, &mut p, tol, |q| q[axis] = slice);
        let n1 = (B + 1) as usize;
        let corners: Vec<V3> = (0..n1 * n1).map(|i| make_v3(pad[0] + h * (bi[0] + (i % n1) as i64) as f64, pad[1] + h * (bi[1] + (i / n1) as i64) as f64)).collect();
        let mut fc = Vec::new();
        eval_points(&sub_tape, ctx, &corners, &mut fc);
        let mut out = Vec::new();
        for (((q, gr), (a, c)), (cx, cy)) in p.iter().zip(&g).zip(&boxes).zip(&coords) {
            let outside = (0..4).all(|k| !inside(fc[(cy + (k >> 1)) * n1 + cx + (k & 1)]));
            let strictly_in = q[u] > a[0] + 1e-9 * h && q[u] < c[0] - 1e-9 * h && q[v] > a[1] + 1e-9 * h && q[v] < c[1] - 1e-9 * h;
            if outside && !strictly_in {
                continue;
            }
            if q[u] < blo[0] - h || q[u] > bhi[0] + h || q[v] < blo[1] - h || q[v] > bhi[1] + h {
                continue;
            }
            if let Some(n) = crossing_cell(make_v3(0.5 * (a[0] + c[0]), 0.5 * (a[1] + c[1])), h, *q, *gr, tol) {
                out.push((*q, n, 0.0));
            }
        }
        air_beside(&sub_tape, ctx, &mut out, tol);
        out
    }
    descend_2d(profile, ctx, pad, padhi, h, tol, u, v, axis, slice, [0, 0], size, &make_v3)
}

#[allow(clippy::too_many_arguments)]
fn cap_point(profile: &Tape, ctx: &Ctx, lo: V3, hi: V3, pad: V3, padhi: V3, h: f64, axis: usize, pts: &[(V3, V3, f64)]) -> Option<V3> {
    let [u, v] = across(axis);
    let mut tried = HashSet::new();
    let mut check_cell = |iu: i64, iv: i64| -> Option<V3> {
        if !tried.insert((iu, iv)) {
            return None;
        }
        let cu = pad[u] + (iu as f64 + 0.5) * h;
        let cv = pad[v] + (iv as f64 + 0.5) * h;
        if cu < pad[u] || cu > padhi[u] || cv < pad[v] || cv > padhi[v] {
            return None;
        }
        let mut p = [0.0; 3];
        p[u] = cu;
        p[v] = cv;
        p[axis] = 0.0;
        (p.iter().all(|x| x.is_finite()) && eval_interval(profile, ctx, p.map(I::point), None).hi < 0.0).then_some(p)
    };
    let cell_of = |p: V3| (((p[u] - pad[u]) / h).floor() as i64, ((p[v] - pad[v]) / h).floor() as i64);
    for &(q, n, _) in pts {
        for step in [0.5 * h, 0.0, h] {
            let (iu, iv) = cell_of(sub(q, scale(n, step)));
            if let Some(p) = check_cell(iu, iv) {
                return Some(p);
            }
        }
    }
    let (iu, iv) = cell_of(scale(add(lo, hi), 0.5));
    check_cell(iu, iv)
}

const SPREAD: [usize; 4] = [1024, 64, 4, 1];

fn across(axis: usize) -> [usize; 2] {
    match axis {
        0 => [1, 2],
        1 => [0, 2],
        _ => [0, 1],
    }
}

fn ray_length(dir: V3) -> I {
    un(UnOp::Sqrt, dir.into_iter().fold(I::point(0.0), |s, x| add_o(s, un(UnOp::Square, I::point(x)))))
}

fn crossing_distance(entry: I, exit: I, length: I) -> I {
    mul_o(sub_o(exit, entry), length)
}

fn thinnest(local: &Local, pts: &[(V3, V3, f64)], h: f64, diag: f64) -> Result<Option<(V3, f64)>, Stopped> {
    use std::sync::atomic::{AtomicBool, AtomicU64, Ordering::Relaxed};
    let ctx = local.ctx();
    // Positive floats order as their bits.
    let best = AtomicU64::new(f64::INFINITY.to_bits());
    let stopped = AtomicBool::new(false);
    let eps = 0.05 * h;
    let entry_reach = 1e-3 * h;
    let ray = |i: usize| -> (Option<f64>, f64) {
        if stopped.load(Relaxed) || crate::stop::reached() {
            stopped.store(true, Relaxed);
            return (None, 0.0);
        }
        let (p, n, _) = pts[i];
        let dir = scale(n, -1.0);
        let length = ray_length(dir);
        let best_so_far = f64::from_bits(best.load(Relaxed));
        let stop = if best_so_far.is_finite() { add_o(I::point(entry_reach), div_o(I::point(best_so_far), I::point(length.lo))).hi.min(diag) } else { diag };
        let Some(t) = ray_candidate_within(local, p, dir, (entry_reach, diag), Side::Outside, eps, stop) else {
            return (None, stop);
        };
        let reach = (t + eps).min(diag);
        if t > stop {
            return (None, reach);
        }
        // A wall's far side faces back at the ray (within 60 degrees); an exit through a neighbouring
        // face measures a corner, not a wall.
        let q = sub(p, scale(n, t));
        let g = eval_grads(&local.tape_over(&q.map(I::point)), ctx, &[q])[0];
        let gl = (g[1] * g[1] + g[2] * g[2] + g[3] * g[3]).sqrt();
        if (gl > 0.0 && (g[1] * n[0] + g[2] * n[1] + g[3] * n[2]) / gl > -0.5) || t < 0.25 * h {
            return (None, reach);
        }
        let Some(entry) = crossing_bracket(local, p, dir, 0.0, I::new(-entry_reach, entry_reach), Side::Inside) else {
            return (None, reach);
        };
        let Some(exit) = crossing_bracket(local, p, dir, t, I::new((t - eps).max(entry_reach), reach), Side::Outside) else {
            return (None, reach);
        };
        let upper = crossing_distance(entry, exit, length).hi;
        if !upper.is_finite() {
            return (None, reach);
        }
        best.fetch_min(upper.to_bits(), Relaxed);
        (Some(upper), reach)
    };
    let (order, groups) = alike(pts);
    let group = |g: usize| &order[groups[g].clone()];
    let mut first = vec![(None, 0.0); groups.len()];
    for (k, &every) in SPREAD.iter().enumerate() {
        let these: Vec<usize> = (0..groups.len()).step_by(every).filter(|&i| SPREAD[..k].iter().all(|&s| i % s != 0)).collect();
        let got: Vec<(Option<f64>, f64)> = these.par_iter().map(|&g| ray(group(g)[0])).collect();
        these.into_iter().zip(got).for_each(|(g, r)| first[g] = r);
    }
    let mut each: Vec<Option<f64>> = vec![None; pts.len()];
    (0..groups.len()).for_each(|g| each[group(g)[0]] = first[g].0);
    let many: Vec<usize> = (0..groups.len()).filter(|&g| groups[g].len() > 1).collect();
    let got: Vec<Vec<(usize, Option<f64>)>> = many.par_iter().map(|&g| share(local, pts, group(g), first[g], &ray, entry_reach, 4.0 * h)).collect();
    got.into_iter().flatten().for_each(|(i, t)| each[i] = t);
    if stopped.into_inner() {
        return Err(Stopped);
    }
    Ok(pts.iter().zip(each).filter_map(|(s, t)| Some((s.0, t?))).min_by(|a, b| a.1.total_cmp(&b.1)))
}

fn alike(pts: &[(V3, V3, f64)]) -> (Vec<usize>, Vec<std::ops::Range<usize>>) {
    // `+ 0.0` keys -0 and 0 alike.
    let key = |i: usize| {
        let (p, n, _) = pts[i];
        (n.map(|x| (x + 0.0).to_bits()), std::array::from_fn::<_, 3, _>(|k| (n[k] != 0.0).then(|| p[k].to_bits())))
    };
    let mut order: Vec<usize> = (0..pts.len()).collect();
    order.par_sort_unstable_by(|&i, &j| key(i).cmp(&key(j)).then(i.cmp(&j)));
    let mut groups: Vec<std::ops::Range<usize>> = Vec::new();
    for (k, &i) in order.iter().enumerate() {
        match groups.last_mut() {
            Some(g) if key(order[g.start]) == key(i) => g.end = k + 1,
            _ => groups.push(k..k + 1),
        }
    }
    groups.sort_unstable_by_key(|g| order[g.start]);
    (order, groups)
}

/// The first ray's answer is shared where the field's sign over the box the rays span reads none of
/// the axes they lie apart along: each then meets the surface where the first does.
fn share(
    local: &Local,
    pts: &[(V3, V3, f64)],
    members: &[usize],
    first: (Option<f64>, f64),
    ray: &(dyn Fn(usize) -> (Option<f64>, f64) + Sync),
    entry_reach: f64,
    block: f64,
) -> Vec<(usize, Option<f64>)> {
    let n = pts[members[0]].1;
    let dir = scale(n, -1.0);
    let apart: Vec<usize> = (0..3).filter(|&k| n[k] == 0.0).collect();
    let same = |these: &[usize], reach: f64| {
        if these.len() == 1 {
            return true;
        }
        let mut b = [I::new(f64::INFINITY, f64::NEG_INFINITY); 3];
        for &i in these {
            let r = segment_box(pts[i].0, dir, -entry_reach, reach);
            for k in 0..3 {
                b[k] = I::new(b[k].lo.min(r[k].lo), b[k].hi.max(r[k].hi));
            }
        }
        local.count_ray_evals(1);
        b.iter().all(|x| x.lo.is_finite() && x.hi.is_finite()) && {
            let read = crate::query::signed(&local.tape_over(&b), local.ctx(), b).space_read();
            !apart.iter().any(|&k| read[k])
        }
    };
    if same(members, first.1) {
        return members.iter().map(|&i| (i, first.0)).collect();
    }
    let mut blocks: std::collections::BTreeMap<Vec<i64>, Vec<usize>> = Default::default();
    for &i in members {
        blocks.entry(apart.iter().map(|&k| (pts[i].0[k] / block).floor() as i64).collect()).or_default().push(i);
    }
    let blocks: Vec<Vec<usize>> = blocks.into_values().collect();
    blocks
        .par_iter()
        .flat_map_iter(|these| {
            let r = if these[0] == members[0] { first } else { ray(these[0]) };
            let shared = same(these, r.1);
            let rest = these[1..].iter().map(move |&i| (i, if shared { r.0 } else { ray(i).0 }));
            std::iter::once((these[0], r.0)).chain(rest).collect::<Vec<_>>()
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bounds_over_many_boxes_read_the_field_simplified_near_each() {
        use ink_core::graph::{BinOp, UnOp, Var};
        let mut b = crate::test_fields::B::new();
        let (x, y, z) = (b.v(Var::X), b.v(Var::Y), b.v(Var::Z));
        let mut balls = Vec::new();
        for i in 0..200 {
            let c = b.c(3.0 * i as f64);
            let dx = b.bin(BinOp::Sub, x, c);
            let (dx, dy, dz) = (b.un(UnOp::Square, dx), b.un(UnOp::Square, y), b.un(UnOp::Square, z));
            let r = b.bin(BinOp::Add, dx, dy);
            let r = b.bin(BinOp::Add, r, dz);
            let r = b.un(UnOp::Sqrt, r);
            let one = b.c(1.0);
            balls.push(b.bin(BinOp::Sub, r, one));
        }
        let f = balls.into_iter().reduce(|p, q| b.bin(BinOp::Min, p, q)).unwrap();
        let tape = Arc::new(b.tape(f));
        let ctx = Ctx::new(0.0, vec![]);
        let boxes: Vec<[I; 3]> = (0..2000).map(|k| [0.3 * k as f64, 0.9, -0.2].map(|c| I::new(c - 0.01, c + 0.01))).collect();
        let pool = rayon::ThreadPoolBuilder::new().num_threads(1).build().unwrap();
        let (got, read) = pool.install(|| {
            READ.with(|r| r.set(0));
            (intervals_over(&tape, &ctx, &boxes), READ.with(|r| r.get()))
        });
        for (bx, v) in boxes.iter().zip(&got) {
            let w = eval_interval(&tape, &ctx, *bx, None);
            assert_eq!((v.lo.to_bits(), v.hi.to_bits()), (w.lo.to_bits(), w.hi.to_bits()), "over {bx:?}");
        }
        assert!(read < 400 * tape.len(), "{read} instructions read, the field {} long, over {} boxes", tape.len(), boxes.len());
    }

    #[test]
    fn instances_of_one_part_are_surveyed_once_each_in_its_own_names() {
        use ink_core::graph::{BinOp, Var};
        let mut b = crate::test_fields::B::new();
        let zero = b.c(0.0);
        b.0.tag("first", zero);
        let (x, y, z) = (b.v(Var::X), b.v(Var::Y), b.v(Var::Z));
        let mut two_tag_box = |tx: &str, tz: &str, cx: f64, hz: f64| {
            let sx_raw = b.slab(x, cx, 0.5);
            let sx = b.0.tag(tx, sx_raw);
            let sy = b.slab(y, 0.0, 0.5);
            let sz_raw = b.slab(z, 0.0, hz);
            let sz = b.0.tag(tz, sz_raw);
            let bx = b.max3(sx, sy, sz);
            Arc::new(b.tape(bx))
        };
        let one = two_tag_box("one.x", "one.z", 0.0, 0.5);
        let two = two_tag_box("two.x", "two.z", 0.0, 0.5);
        let swapped = two_tag_box("one.z", "one.x", 0.0, 0.5);
        let aliased = two_tag_box("alias", "alias", 0.0, 0.5);
        let moved = two_tag_box("moved.x", "moved.z", 0.4, 0.5);
        let other = two_tag_box("other.x", "other.z", 0.0, 0.3);
        let tag = |n: &str| b.0.tag_names.iter().position(|t| t == n).unwrap() as u32;
        let ctx = Ctx::new(0.0, vec![]);
        let (lo, hi) = ([-1.5; 3], [1.5; 3]);
        let (lo2, hi2) = ([-2.0; 3], [2.0; 3]);
        // `one`, `two`, and `swapped` share the same part key (same geometry & bounds, distinct
        // two-tag topology); `aliased`, `moved`, `other`, and different bounds each get their own.
        let asks = [
            (&one, lo, hi, true),
            (&two, lo, hi, true),
            (&swapped, lo, hi, true),
            (&aliased, lo, hi, true),
            (&moved, lo, hi, true),
            (&other, lo, hi, true),
            (&one, lo2, hi2, true),
        ];
        crate::cache::COMPUTED.with(|p| p.set(0));
        let got = surveys(&asks, &ctx, 16.0);
        assert_eq!(crate::cache::COMPUTED.with(|p| p.get()), 5, "one/two/swapped share one key; aliased/moved/other/bounds each compute separately");
        let mut want_one = vec![tag("one.x"), tag("one.z")];
        want_one.sort_unstable();
        let mut want_two = vec![tag("two.x"), tag("two.z")];
        want_two.sort_unstable();
        assert_eq!((got[0].formed.clone(), got[1].formed.clone(), got[2].formed.clone()), (want_one.clone(), want_two, want_one));
        assert_eq!(got[3].formed, vec![tag("alias")]);
        for (i, &(t, blo, bhi, names)) in asks.iter().enumerate() {
            let direct = Part::of(t, &ctx, blo, bhi, 16.0, names).compute(16.0);
            assert_eq!(format!("{:?}", got[i]), format!("{:?}", direct), "ask {i} must match direct uncached compute");
        }
        // Different parameter values must not share a survey key.
        let p = b.v(Var::Param(0));
        let (sx, sy) = (b.slab(x, 0.0, 1.0), b.slab(y, 0.0, 1.0));
        let sub_zp = b.bin(BinOp::Sub, z, p);
        let top_p = b.0.tag("param.top", sub_zp);
        let bot_p = b.bin(BinOp::Sub, zero, z);
        let top_bot = b.bin(BinOp::Max, bot_p, top_p);
        let p_root = b.max3(sx, sy, top_bot);
        let p_box = Arc::new(b.tape(p_root));
        let ctx_a = Ctx::new(0.0, vec![1.0]);
        let ctx_b = Ctx::new(0.0, vec![0.4]);
        let sa = survey(&p_box, &ctx_a, lo, hi, 16.0, true);
        let sb = survey(&p_box, &ctx_b, lo, hi, 16.0, true);
        assert_eq!(format!("{sa:?}"), format!("{:?}", Part::of(&p_box, &ctx_a, lo, hi, 16.0, true).compute(16.0)));
        assert_eq!(format!("{sb:?}"), format!("{:?}", Part::of(&p_box, &ctx_b, lo, hi, 16.0, true).compute(16.0)));
        assert_ne!(sa.points, 0);
        assert_ne!(format!("{sa:?}"), format!("{sb:?}"), "different param values must yield distinct surveys");

        // Zero-volume check: include real zero-volume regions (identical copies with distinct tags,
        // a moved copy at a disjoint world position, and a normal non-zero box) and verify exact
        // world-space witness coordinates and result order against direct `zero_volume`.
        let mut zv_box = |name: &str, cx: f64, hx: f64| {
            let sx_raw = b.slab(x, cx, hx);
            let sx = b.0.tag(name, sx_raw);
            let sy = b.slab(y, 0.0, 0.5);
            let sz = b.slab(z, 0.0, 0.5);
            let bx = b.max3(sx, sy, sz);
            let clamped = b.bin(BinOp::Max, zero, bx);
            Arc::new(b.tape(clamped))
        };
        let zv_a = zv_box("zv.a", 0.0, 0.5);
        let zv_b = zv_box("zv.b", 0.0, 0.5);
        let zv_moved = zv_box("zv.moved", 0.9, 0.3);
        let zv_shapes = [zv_a.clone(), one.clone(), zv_moved.clone(), zv_b.clone()];
        crate::cache::COMPUTED.with(|p| p.set(0));
        let got_zv = zero_volumes(&zv_shapes, &ctx, lo, hi, 100_000);
        assert_eq!(crate::cache::COMPUTED.with(|p| p.get()), 3, "zv_a and zv_b share one key; one and zv_moved compute separately");
        let want_zv: Vec<_> = zv_shapes.iter().map(|t| zero_volume(t, &ctx, lo, hi, 100_000)).collect();
        assert_eq!(got_zv, want_zv, "batch zero_volumes must match direct zero_volume in exact order and coordinates");
        let wa = got_zv[0].expect("zv_a has a zero-volume region in [-0.5, 0.5]^3");
        let wm = got_zv[2].expect("zv_moved has a zero-volume region in [0.6, 1.2] x [-0.5, 0.5]^2");
        assert_eq!(got_zv[1], None, "ordinary box has no zero-volume region");
        assert_eq!(got_zv[3], Some(wa), "identical copy shares witness coordinates");
        assert!((-0.5..=0.5).contains(&wa[0]) && (-0.5..=0.5).contains(&wa[1]) && (-0.5..=0.5).contains(&wa[2]), "wa={wa:?}");
        assert!((0.6..=1.2).contains(&wm[0]) && (-0.5..=0.5).contains(&wm[1]) && (-0.5..=0.5).contains(&wm[2]), "wm={wm:?}");
        assert_ne!(wa, wm, "moved copy must report world-space coordinates in its own zero region");
    }

    #[test]
    fn a_surface_sample_has_a_normal() {
        use ink_core::graph::{BinOp, Graph, Var};
        let mut g = Graph::new();
        let x = g.var(Var::X);
        let (quarter, third) = (g.constant(0.25), g.constant(1.0 / 3.0));
        // cbrt(x - 1/4): an infinite gradient on its zero set through cell centres gives a NaN normal.
        let d = g.sub(x, quarter);
        let nd = g.neg(d);
        let below = g.bin(BinOp::Pow, nd, third);
        let below = g.neg(below);
        let above = g.bin(BinOp::Pow, d, third);
        let f = g.select(d, below, above);
        let (pts, _) = surface(&Arc::new(Tape::new(&g, f)), &Ctx::new(0.0, vec![]), [-1.0; 3], [1.0; 3], 4.0);
        assert!(pts.iter().all(|(_, n, w)| (norm(*n) - 1.0).abs() < 1e-12 && w.is_finite()));
    }

    #[test]
    fn grazing_ray_brackets_enclose_tilted_wall_crossings() {
        use crate::test_fields::B;
        use ink_core::graph::{BinOp, Var};

        let ctx = Ctx::new(0.0, vec![]);
        let mut seed = 197u64;
        for i in 0..1024 {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
            let x_dir = ((seed >> 54) as f64 - 512.0) / 512.0;
            let speed = 2.0f64.powi(-((seed >> 48) as i32 & 15));
            let tilt = speed - x_dir;
            let half = 2.0f64.powi(-1 - ((seed >> 44) as i32 & 7));
            let centre = [0.0, 5.0 / 524288.0, 1e5][i % 3];
            let k = 2.0f64.powi(((seed >> 36) as i32 & 255) - 128);
            let mut b = B::new();
            let (x, y) = (b.v(Var::X), b.v(Var::Y));
            let (c, m) = (b.c(centre), b.c(tilt));
            let u = b.bin(BinOp::Sub, x, c);
            let v = b.bin(BinOp::Mul, y, m);
            let across = b.bin(BinOp::Add, u, v);
            let wall = b.slab(across, 0.0, half);
            let wall = if i % 2 == 0 {
                let sq = b.un(UnOp::Square, wall);
                b.bin(BinOp::Mul, sq, wall)
            } else {
                wall
            };
            let k = b.c(k);
            let wall = b.bin(BinOp::Mul, k, wall);
            let tape = Arc::new(b.tape(wall));
            let local = Local::whole(&tape, &ctx);

            // Dyadic coefficients make the field rise by exactly `speed` per ray parameter, even at a graze.
            let offset = if seed & 1 == 0 { -half / 4096.0 } else { half / 4096.0 };
            let origin = [centre - half + offset, 0.0, 0.0];
            let dir = [x_dir, 1.0, 0.0];
            let a = (-half - (origin[0] - centre)) / speed;
            let b = (half - (origin[0] - centre)) / speed;
            let step = half / speed;
            let t = ray_candidate_within(&local, origin, dir, (step / 2.0, b + step), Side::Outside, step / 10.0, f64::INFINITY).unwrap();
            let entry = crossing_bracket(&local, origin, dir, 0.0, I::new(-step / 2.0, step / 2.0), Side::Inside).unwrap();
            let exit = crossing_bracket(&local, origin, dir, t, I::new(t - step / 10.0, t + step / 10.0), Side::Outside).unwrap();
            assert!(entry.contains(a) && exit.contains(b), "case {i}: {entry:?} {a}, {exit:?} {b}");
            let params = crossing_distance(entry, exit, I::point(1.0));
            let span = crossing_distance(entry, exit, ray_length(dir));
            let expected = (2.0 * half / speed) * (1.0 + x_dir * x_dir).sqrt();
            assert!(span.contains(expected), "case {i}: {span:?} misses {expected}");
            for a in [entry.lo, entry.hi] {
                for b in [exit.lo, exit.hi] {
                    let d = sub_o(I::point(b), I::point(a));
                    assert!(params.lo <= d.lo && d.hi <= params.hi, "case {i}: {params:?} misses {d:?}");
                }
            }
        }
    }

    #[test]
    fn sharing_a_thickness_ray_checks_behind_the_sample() {
        use ink_core::graph::{Graph, Var};

        let extra = 1.0 / (1u64 << 35) as f64;
        let mut g = Graph::new();
        let (x, y) = (g.var(Var::X), g.var(Var::Y));
        let (start, one, negative) = (g.constant(-extra), g.constant(1.0), g.constant(-1.0));
        let extended = g.sub(start, x);
        let extended = g.max(extended, y);
        let entry = g.select(x, extended, negative);
        let exit = g.sub(x, one);
        let wall = g.max(entry, exit);
        let tape = Arc::new(Tape::new(&g, wall));
        let ctx = Ctx::new(0.0, vec![]);
        let local = Local::whole(&tape, &ctx);
        let start = extra / 16.0;
        let long = ([start, -1.0, 0.0], [-1.0, 0.0, 0.0], 0.0);
        let short = ([start, 1.0, 0.0], [-1.0, 0.0, 0.0], 0.0);
        let read = |pts: &[(V3, V3, f64)]| thinnest(&local, pts, 0.5, 3.0).unwrap().unwrap();
        let measured = read(&[short]);
        assert!(1.0 <= measured.1 && measured.1 < 1.0 + extra);
        assert!(read(&[long]).1 >= 1.0 + extra);
        assert_eq!(read(&[long, short]), measured);
    }

    #[test]
    fn a_ray_is_traced_only_as_far_as_the_thinnest_wall_so_far() {
        use crate::test_fields::B;
        let mut b = B::new();
        let block = b.cuboid([0.0; 3], [20.0; 3]);
        let fin = b.cuboid([10.0, 0.0, 25.0], [0.4, 10.0, 5.0]);
        let f = b.bin(ink_core::graph::BinOp::Min, block, fin);
        let (t, ctx) = (Arc::new(b.tape(f)), Ctx::new(0.0, vec![]));
        let (lo, hi) = ([-21.0, -21.0, -21.0], [21.0, 21.0, 31.0]);
        let (pts, h) = surface(&t, &ctx, lo, hi, 64.0);
        let diag = norm(sub(hi, lo)) + 4.0 * h;
        let local = || Local::new(&t, &ctx, sub(lo, [h; 3]), 4.0 * h);
        let one = rayon::ThreadPoolBuilder::new().num_threads(1).build().unwrap();
        let ordered = |by: f64| {
            let mut order = pts.clone();
            order.sort_by(|a, b| (by * a.0[2]).total_cmp(&(by * b.0[2])));
            order
        };
        let counts: Vec<((V3, f64), usize)> = [pts.clone(), ordered(-1.0), ordered(1.0)]
            .iter()
            .map(|order| {
                one.install(|| {
                    let measured = local();
                    (thinnest(&measured, order, h, diag).unwrap().unwrap(), measured.ray_evals())
                })
            })
            .collect();
        for &((at, thinnest), _) in &counts {
            assert!((thinnest - 0.8).abs() < 1e-9 && (at[0] - 10.0).abs() <= 0.4 + 1e-9, "{thinnest} at {at:?}");
        }
        assert_eq!(thickness(&t, &ctx, lo, hi, 64.0), Ok(Some(counts[0].0)));
        let (least, most) = counts.iter().fold((usize::MAX, 0), |(l, m), c| (l.min(c.1), m.max(c.1)));
        assert!(2 * least > most, "{counts:?}: the order decides how soon the fin is found");
        let through = local();
        pts.par_iter().for_each(|&(p, n, _)| _ = crate::query::ray_to(&through, p, scale(n, -1.0), (1e-3 * h, diag), Side::Outside, 0.05 * h));
        let full = through.ray_evals();
        assert!(3 * most < full, "{most} evaluations, {full} tracing every ray through");
    }

    #[test]
    fn an_extrusions_rays_cost_what_its_profiles_do() {
        use crate::test_fields::B;
        use ink_core::graph::{BinOp, Var};
        let build = |solid: bool| {
            let mut b = B::new();
            let (x, y) = (b.v(Var::X), b.v(Var::Y));
            let k = b.c(std::f64::consts::FRAC_1_SQRT_2);
            let (u, v) = (b.bin(BinOp::Add, x, y), b.bin(BinOp::Sub, x, y));
            let (u, v) = (b.bin(BinOp::Mul, u, k), b.bin(BinOp::Mul, v, k));
            let (across, along) = (b.slab(u, 0.0, 0.4), b.slab(v, 0.0, 5.0));
            let mut f = b.bin(BinOp::Max, across, along);
            if solid {
                let z = b.v(Var::Z);
                let span = b.slab(z, 1.0, 1.0);
                f = b.bin(BinOp::Emax, f, span);
            }
            let (t, ctx) = (Arc::new(b.tape(f)), Ctx::new(0.0, vec![]));
            let (lo, hi) = ([-4.0, -4.0, 0.0], [4.0, 4.0, if solid { 2.0 } else { 0.0 }]);
            let cells = crate::query::max_extent(lo, hi) / 0.05;
            (t, ctx, lo, hi, cells)
        };
        let measure = |solid: bool, spatial: bool| {
            let (t, ctx, lo, hi, cells) = build(solid);
            let (pts, h) = if spatial { surface(&t, &ctx, lo, hi, cells) } else { thickness_samples(&t, &ctx, lo, hi, cells) };
            let local = Local::new(&t, &ctx, sub(lo, [h; 3]), 4.0 * h);
            let got = thinnest(&local, &pts, h, norm(sub(hi, lo)) + 4.0 * h).unwrap().unwrap();
            (got.1, pts.len(), local.ray_evals())
        };
        let (solid, solid_pts, rays) = measure(true, false);
        let (plane, plane_pts, plane_rays) = measure(false, false);
        let (spatial, spatial_pts, _) = measure(true, true);
        assert!((solid - 0.8).abs() < 1e-9 && (plane - 0.8).abs() < 1e-9, "{solid} {plane}");
        assert!((solid - spatial).abs() < 1e-12, "extrusion {solid} != spatial {spatial}");
        assert!(rays <= 2 * plane_rays, "extruded: {rays} evaluations, the profile {plane_rays}");
        assert!(solid_pts <= plane_pts + 4, "extruded: {solid_pts} samples, the profile {plane_pts}");
        assert!(solid_pts * 20 < spatial_pts, "extruded: {solid_pts} samples, spatial {spatial_pts}");
    }

    #[test]
    fn extrusion_thickness_matches_full_spatial_path() {
        use crate::test_fields::B;
        use ink_core::graph::{BinOp, NodeId, UnOp, Var};
        let ctx = Ctx::new(0.0, vec![]);
        let spatial_thickness = |t: &Arc<Tape>, lo: V3, hi: V3, cells: f64| {
            let (pts, h) = surface(t, &ctx, lo, hi, cells);
            let local = Local::new(t, &ctx, sub(lo, [h; 3]), 4.0 * h);
            thinnest(&local, &pts, h, norm(sub(hi, lo)) + 4.0 * h).unwrap().map(|(_, d)| d)
        };
        let check = |name: &str, t: Arc<Tape>, lo: V3, hi: V3, cells: f64, expect_fast: bool| {
            let ext = crate::query::max_extent(lo, hi);
            let h = ext / cells;
            let diag = norm(sub(hi, lo)) + 4.0 * h;
            let fast = extrusion_samples(&t, &ctx, lo, hi, ext, h, diag);
            assert_eq!(fast.is_some(), expect_fast, "{name}: fast={}", fast.is_some());
            let got = thickness(&t, &ctx, lo, hi, cells).unwrap().map(|(_, d)| d);
            let full = spatial_thickness(&t, lo, hi, cells);
            match (got, full) {
                (Some(a), Some(b)) => assert!((a - b).abs() < 1e-9, "{name}: fast {a} != spatial {b}"),
                (None, None) => {}
                _ => panic!("{name}: fast {got:?} != spatial {full:?}"),
            }
            if let Some(pts) = fast {
                let (spatial_pts, _) = surface(&t, &ctx, lo, hi, cells);
                assert!(pts.len() < spatial_pts.len(), "{name}: fast {} >= spatial {}", pts.len(), spatial_pts.len());
            }
        };

        let circle = |b: &mut B, u: NodeId, v: NodeId, cx: f64, cy: f64, r: f64| {
            let (cx, cy, r) = (b.c(cx), b.c(cy), b.c(r));
            let (du, dv) = (b.bin(BinOp::Sub, u, cx), b.bin(BinOp::Sub, v, cy));
            let (uu, vv) = (b.un(UnOp::Square, du), b.un(UnOp::Square, dv));
            let s = b.bin(BinOp::Add, uu, vv);
            let d = b.un(UnOp::Sqrt, s);
            b.bin(BinOp::Sub, d, r)
        };

        for (axis, lo, hi, span_half) in [
            (0, [0.0, -3.0, -3.0], [4.0, 3.0, 3.0], 2.0),
            (1, [-3.0, 0.0, -3.0], [3.0, 4.0, 3.0], 2.0),
            (2, [-3.0, -3.0, 0.0], [3.0, 3.0, 4.0], 2.0),
            (2, [-3.0, -3.0, 0.0], [3.0, 3.0, 0.6], 0.3),
        ] {
            let mut b = B::new();
            let [x, y, z] = [Var::X, Var::Y, Var::Z].map(|v| b.v(v));
            let (u, v, w) = match axis {
                0 => (y, z, x),
                1 => (x, z, y),
                _ => (x, y, z),
            };
            let outer = circle(&mut b, u, v, 0.0, 0.0, 2.5);
            let inner = circle(&mut b, u, v, 0.0, 0.0, 1.5);
            let neg_inner = b.un(UnOp::Neg, inner);
            let ring = b.bin(BinOp::Max, outer, neg_inner);
            let span = b.slab(w, span_half, span_half);
            let f = b.bin(BinOp::Emax, ring, span);
            check(&format!("ring-axis-{axis}-h-{}", 2.0 * span_half), Arc::new(b.tape(f)), lo, hi, 48.0, true);
        }

        {
            let mut b = B::new();
            let [x, y, z] = [Var::X, Var::Y, Var::Z].map(|v| b.v(v));
            let outer = circle(&mut b, x, y, 100.0, -50.0, 3.0);
            let inner = circle(&mut b, x, y, 100.5, -50.0, 1.7);
            let neg_inner = b.un(UnOp::Neg, inner);
            let prof = b.bin(BinOp::Max, outer, neg_inner);
            let span = b.slab(z, 27.0, 2.0);
            let f = b.bin(BinOp::Emax, prof, span);
            check("offset-eccentric-ring", Arc::new(b.tape(f)), [97.0, -53.0, 25.0], [103.0, -47.0, 29.0], 48.0, true);
        }

        {
            let mut b = B::new();
            let [x, y, z] = [Var::X, Var::Y, Var::Z].map(|v| b.v(v));
            let (sx1, sy1) = (b.slab(x, 0.0, 4.0), b.slab(y, -3.0, 1.0));
            let leg_a = b.bin(BinOp::Max, sx1, sy1);
            let (sx2, sy2) = (b.slab(x, -3.0, 1.0), b.slab(y, 0.0, 4.0));
            let leg_b = b.bin(BinOp::Max, sx2, sy2);
            let l_prof = b.bin(BinOp::Min, leg_a, leg_b);
            let sz_body = b.slab(z, 2.0, 2.0);
            let body = b.bin(BinOp::Emax, l_prof, sz_body);
            let hole_prof = circle(&mut b, x, y, -3.0, 2.0, 0.45);
            let sz_hole = b.slab(z, 2.0, 3.0);
            let hole = b.bin(BinOp::Emax, hole_prof, sz_hole);
            let neg_hole = b.un(UnOp::Neg, hole);
            let f = b.bin(BinOp::Max, body, neg_hole);
            check("l-bracket-through-hole", Arc::new(b.tape(f)), [-4.0, -4.0, 0.0], [4.0, 4.0, 4.0], 48.0, true);
        }

        {
            let mut b = B::new();
            let [x, y, z] = [Var::X, Var::Y, Var::Z].map(|v| b.v(v));
            let (c, s) = (b.c(0.5_f64.cos()), b.c(0.5_f64.sin()));
            let cy = b.bin(BinOp::Mul, c, y);
            let sz = b.bin(BinOp::Mul, s, z);
            let yp = b.bin(BinOp::Add, cy, sz);
            let cz = b.bin(BinOp::Mul, c, z);
            let sy = b.bin(BinOp::Mul, s, y);
            let zp = b.bin(BinOp::Sub, cz, sy);
            let (sx, syp, szp) = (b.slab(x, 0.0, 2.0), b.slab(yp, 0.0, 1.5), b.slab(zp, 0.0, 0.5));
            let f = b.max3(sx, syp, szp);
            check("box-tilted-about-x", Arc::new(b.tape(f)), [-2.0, -2.5, -2.5], [2.0, 2.5, 2.5], 40.0, true);
        }

        {
            let mut b = B::new();
            let [x, y, z] = [Var::X, Var::Y, Var::Z].map(|v| b.v(v));
            let (c1, s1) = (b.c(0.4_f64.cos()), b.c(0.4_f64.sin()));
            let (c2, s2) = (b.c(0.6_f64.cos()), b.c(0.6_f64.sin()));
            let (c1y, s1z) = (b.bin(BinOp::Mul, c1, y), b.bin(BinOp::Mul, s1, z));
            let y1 = b.bin(BinOp::Add, c1y, s1z);
            let (c1z, s1y) = (b.bin(BinOp::Mul, c1, z), b.bin(BinOp::Mul, s1, y));
            let z1 = b.bin(BinOp::Sub, c1z, s1y);
            let (c2x, s2z1) = (b.bin(BinOp::Mul, c2, x), b.bin(BinOp::Mul, s2, z1));
            let x2 = b.bin(BinOp::Add, c2x, s2z1);
            let (c2z1, s2x) = (b.bin(BinOp::Mul, c2, z1), b.bin(BinOp::Mul, s2, x));
            let z2 = b.bin(BinOp::Sub, c2z1, s2x);
            let prof = circle(&mut b, x2, y1, 0.0, 0.0, 1.5);
            let span = b.slab(z2, 0.0, 2.0);
            let f = b.bin(BinOp::Emax, prof, span);
            check("cylinder-tilted-xy", Arc::new(b.tape(f)), [-3.0; 3], [3.0; 3], 32.0, false);
        }

        {
            let mut b = B::new();
            let f = b.cuboid([0.0; 3], [10.0, 10.0, 0.01]);
            check("subcell-wafer", Arc::new(b.tape(f)), [-10.0, -10.0, -0.01], [10.0, 10.0, 0.01], 128.0, false);
        }
    }

    #[test]
    fn non_constant_extrusions_fall_back_to_spatial_sampling() {
        use crate::test_fields::B;
        use ink_core::eval::ParamSpans;
        use ink_core::graph::{BinOp, NodeId, UnOp, Var};
        let circle = |b: &mut B, u: NodeId, v: NodeId, r: f64| {
            let (uu, vv) = (b.un(UnOp::Square, u), b.un(UnOp::Square, v));
            let s = b.bin(BinOp::Add, uu, vv);
            let d = b.un(UnOp::Sqrt, s);
            let rc = b.c(r);
            b.bin(BinOp::Sub, d, rc)
        };
        let check_fallback = |name: &str, t: Arc<Tape>, ctx: &Ctx, lo: V3, hi: V3, cells: f64| {
            let ext = crate::query::max_extent(lo, hi);
            let h = ext / cells;
            let diag = norm(sub(hi, lo)) + 4.0 * h;
            assert!(extrusion_samples(&t, ctx, lo, hi, ext, h, diag).is_none(), "{name} should fall back");
            let got = thickness(&t, ctx, lo, hi, cells).unwrap().map(|(_, d)| d);
            let (pts, sh) = surface(&t, ctx, lo, hi, cells);
            let local = Local::new(&t, ctx, sub(lo, [sh; 3]), 4.0 * sh);
            let full = thinnest(&local, &pts, sh, norm(sub(hi, lo)) + 4.0 * sh).unwrap().map(|(_, d)| d);
            assert_eq!(got, full, "{name}: {got:?} != {full:?}");
        };
        let ctx = Ctx::new(0.0, vec![]);

        {
            let mut b = B::new();
            let [x, y, z] = [Var::X, Var::Y, Var::Z].map(|v| b.v(v));
            let (sx, sy) = (b.slab(x, 0.0, 2.0), b.slab(y, 0.0, 2.0));
            let prof = b.bin(BinOp::Max, sx, sy);
            let sz = b.slab(z, 1.5, 1.5);
            let ext = b.bin(BinOp::Emax, prof, sz);
            let z_off = b.c(2.2);
            let dz = b.bin(BinOp::Sub, z, z_off);
            let sum = b.bin(BinOp::Add, prof, dz);
            let s = b.c(std::f64::consts::FRAC_1_SQRT_2);
            let bevel = b.bin(BinOp::Mul, s, sum);
            let f = b.bin(BinOp::Max, ext, bevel);
            check_fallback("chamfered-end", Arc::new(b.tape(f)), &ctx, [-2.0, -2.0, 0.0], [2.0, 2.0, 3.0], 24.0);
        }

        {
            let mut b = B::new();
            let [x, y, z] = [Var::X, Var::Y, Var::Z].map(|v| b.v(v));
            let (sx, sy) = (b.slab(x, 0.0, 2.0), b.slab(y, 0.0, 2.0));
            let prof = b.bin(BinOp::Max, sx, sy);
            let (r, zero, z_top) = (b.c(0.5), b.c(0.0), b.c(2.5));
            let a = b.bin(BinOp::Add, prof, r);
            let zb = b.bin(BinOp::Sub, z, z_top);
            let (pa, pb) = (b.bin(BinOp::Max, a, zero), b.bin(BinOp::Max, zb, zero));
            let (pa2, pb2) = (b.un(UnOp::Square, pa), b.un(UnOp::Square, pb));
            let len_sq = b.bin(BinOp::Add, pa2, pb2);
            let len = b.un(UnOp::Sqrt, len_sq);
            let max_ab = b.bin(BinOp::Max, a, zb);
            let inner = b.bin(BinOp::Min, max_ab, zero);
            let li = b.bin(BinOp::Add, len, inner);
            let round = b.bin(BinOp::Sub, li, r);
            let bot = b.bin(BinOp::Sub, zero, z);
            let f = b.bin(BinOp::Max, bot, round);
            check_fallback("rounded-end", Arc::new(b.tape(f)), &ctx, [-2.0, -2.0, 0.0], [2.0, 2.0, 3.0], 24.0);
        }

        {
            let mut b = B::new();
            let [x, y, z] = [Var::X, Var::Y, Var::Z].map(|v| b.v(v));
            let k = b.c(0.2);
            let taper = b.bin(BinOp::Mul, k, z);
            let (sx, sy) = (b.slab(x, 0.0, 2.0), b.slab(y, 0.0, 2.0));
            let base = b.bin(BinOp::Max, sx, sy);
            let prof = b.bin(BinOp::Add, base, taper);
            let sz = b.slab(z, 1.5, 1.5);
            let f = b.bin(BinOp::Emax, prof, sz);
            check_fallback("tapered", Arc::new(b.tape(f)), &ctx, [-2.0, -2.0, 0.0], [2.0, 2.0, 3.0], 24.0);
        }

        {
            let mut b = B::new();
            let [x, y, z] = [Var::X, Var::Y, Var::Z].map(|v| b.v(v));
            let rate = b.c(0.3);
            let a = b.bin(BinOp::Mul, rate, z);
            let (ca, sa) = (b.un(UnOp::Cos, a), b.un(UnOp::Sin, a));
            let (cx, sy) = (b.bin(BinOp::Mul, ca, x), b.bin(BinOp::Mul, sa, y));
            let xr = b.bin(BinOp::Add, cx, sy);
            let (cy, sx) = (b.bin(BinOp::Mul, ca, y), b.bin(BinOp::Mul, sa, x));
            let yr = b.bin(BinOp::Sub, cy, sx);
            let (sxr, syr) = (b.slab(xr, 0.0, 2.0), b.slab(yr, 0.0, 0.8));
            let prof = b.bin(BinOp::Max, sxr, syr);
            let sz = b.slab(z, 1.5, 1.5);
            let f = b.bin(BinOp::Emax, prof, sz);
            check_fallback("twisted", Arc::new(b.tape(f)), &ctx, [-2.5, -2.5, 0.0], [2.5, 2.5, 3.0], 24.0);
        }

        {
            let mut b = B::new();
            let e1 = b.cuboid([0.0, 0.0, 1.5], [2.0, 2.0, 1.5]);
            let e2 = b.cuboid([1.5, 0.0, 3.0], [0.4, 1.5, 1.0]);
            let f = b.bin(BinOp::Min, e1, e2);
            check_fallback("csg-union", Arc::new(b.tape(f)), &ctx, [-2.0, -2.0, 0.0], [2.0, 2.0, 4.0], 24.0);
        }

        {
            let mut b = B::new();
            let body = b.cuboid([0.0, 0.0, 2.0], [2.0, 2.0, 2.0]);
            let pocket = b.cuboid([0.0, 0.0, 2.0], [1.0, 1.0, 1.0]);
            let neg_pocket = b.un(UnOp::Neg, pocket);
            let f = b.bin(BinOp::Max, body, neg_pocket);
            check_fallback("csg-blind-difference", Arc::new(b.tape(f)), &ctx, [-2.0, -2.0, 0.0], [2.0, 2.0, 4.0], 24.0);
        }

        {
            let mut b = B::new();
            let [x, y, z] = [Var::X, Var::Y, Var::Z].map(|v| b.v(v));
            let prof = circle(&mut b, x, y, 2.0);
            let s1 = b.slab(z, -2.0, 0.5);
            let s2 = b.slab(z, 0.0, 0.25);
            let s3 = b.slab(z, 2.0, 0.5);
            let s23 = b.bin(BinOp::Min, s2, s3);
            let span = b.bin(BinOp::Min, s1, s23);
            let f = b.bin(BinOp::Emax, prof, span);
            let t = Arc::new(b.tape(f));
            check_fallback("multi-slab-span", t.clone(), &ctx, [-2.0, -2.0, -3.0], [2.0, 2.0, 3.0], 32.0);
            let measured = thickness(&t, &ctx, [-2.0, -2.0, -3.0], [2.0, 2.0, 3.0], 32.0).unwrap().unwrap().1;
            assert!((measured - 0.5).abs() < 1e-9, "multi-slab-span measured {measured}");
        }

        {
            let mut b = B::new();
            let [x, y, z] = [Var::X, Var::Y, Var::Z].map(|v| b.v(v));
            let p0 = b.v(Var::Param(0));
            let prof = circle(&mut b, x, y, 2.0);
            let az = b.un(UnOp::Abs, z);
            let span = b.bin(BinOp::Sub, az, p0);
            let f = b.bin(BinOp::Emax, prof, span);
            let rctx = Ctx { p_spans: ParamSpans::new([(0, (0.8, 1.2))]), ..Ctx::new(0.0, vec![1.0]) };
            check_fallback("ranged-span", Arc::new(b.tape(f)), &rctx, [-2.0, -2.0, -1.5], [2.0, 2.0, 1.5], 24.0);
        }

        {
            let mut b = B::new();
            let [x, y, z, tv] = [Var::X, Var::Y, Var::Z, Var::T].map(|v| b.v(v));
            let prof = circle(&mut b, x, y, 2.0);
            let az = b.un(UnOp::Abs, z);
            let span = b.bin(BinOp::Sub, az, tv);
            let f = b.bin(BinOp::Emax, prof, span);
            let tctx = Ctx { t_span: Some((0.8, 1.2)), ..Ctx::new(1.0, vec![]) };
            check_fallback("ranged-time-span", Arc::new(b.tape(f)), &tctx, [-2.0, -2.0, -1.5], [2.0, 2.0, 1.5], 24.0);
        }

        {
            let mut b = B::new();
            let [x, y, z] = [Var::X, Var::Y, Var::Z].map(|v| b.v(v));
            let prof = circle(&mut b, x, y, 2.0);
            let one = b.c(1.0);
            let zm = b.bin(BinOp::Sub, z, one);
            let azm = b.un(UnOp::Abs, zm);
            let s = b.bin(BinOp::Sub, azm, one);
            let s2 = b.bin(BinOp::Mul, s, s);
            let c48 = b.c(48.0);
            let c20 = b.c(20.0);
            let c320 = b.c(320.0);
            let t48 = b.bin(BinOp::Mul, c48, s2);
            let inner = b.bin(BinOp::Sub, t48, c20);
            let sq = b.bin(BinOp::Mul, inner, inner);
            let mult = b.bin(BinOp::Add, sq, c320);
            let span = b.bin(BinOp::Mul, s, mult);
            let f = b.bin(BinOp::Emax, prof, span);
            check_fallback("stationary-derivative-span", Arc::new(b.tape(f)), &ctx, [-2.0, -2.0, 0.0], [2.0, 2.0, 2.0], 4.0);
        }
    }

    #[test]
    fn a_profile_is_sampled_in_the_box_asked() {
        use ink_core::graph::{Graph, UnOp, Var};
        let mut g = Graph::new();
        let (x, y) = (g.var(Var::X), g.var(Var::Y));
        let (xx, yy) = (g.mul(x, x), g.mul(y, y));
        let s = g.add(xx, yy);
        let d = g.un(UnOp::Sqrt, s);
        let r = g.constant(10.0);
        let f = g.sub(d, r);
        let (pts, h) = surface(&Arc::new(Tape::new(&g, f)), &Ctx::new(0.0, vec![]), [-10.0, -10.0, 0.0], [10.0, 10.0, 0.0], 64.0);
        let per_layer = 2.0 * std::f64::consts::PI * 10.0 / h;
        assert!((pts.len() as f64) < 4.0 * 1.5 * per_layer, "{} samples, {per_layer} a layer", pts.len());
    }

    #[test]
    fn a_crease_is_as_loose_as_its_variation() {
        use ink_core::graph::{Graph, Var};
        let mut g = Graph::new();
        let x = g.var(Var::X);
        let nx = g.neg(x);
        let f = g.max(x, nx);
        let pts: Vec<V3> = (0..100).map(|k| [0.0, 0.1 * k as f64, 0.0]).collect();
        assert!(loose(&Arc::new(Tape::new(&g, f)), &Ctx::new(0.0, vec![]), &pts, 0.1).is_none());
    }

    #[test]
    fn a_survey_samples_what_it_reads() {
        let mut b = crate::test_fields::B::new();
        let f = b.cuboid([0.0; 3], [50.0; 3]);
        let ctx = Ctx::new(0.0, vec![]);
        let n: usize = samples(&Arc::new(b.tape(f)), &ctx, [-50.0; 3], [50.0; 3], 128.0).0.iter().map(|b| b.0.len()).sum();
        assert!((SURVEYED / 2..2 * SURVEYED).contains(&n), "{n}");
        let f = b.ball(0.5);
        let n: usize = samples(&Arc::new(b.tape(f)), &ctx, [-50.0; 3], [50.0; 3], 128.0).0.iter().map(|b| b.0.len()).sum();
        assert!(n > 4, "{n}");
    }
}
