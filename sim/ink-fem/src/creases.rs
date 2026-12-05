//! Sharp inside corners of a solve's surface, surveyed when a stress read asks,
//! and the mask that reads stress apart within a margin of those load passes.

use crate::cells::place;
use crate::eval::{Ctx, eval_grads, eval_points};
use crate::occupancy::at_xi;
use crate::solution::{NO_FIX, Solution};
use crate::tape::Tape;
use ink_core::{V3, interval, v3};
use ink_kernel::{cache, octree};
use rayon::prelude::*;
use std::collections::HashMap;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, Mutex, OnceLock, RwLock, Weak};

/// Share of the part's most strain below which a cell carries no load: rounding noise
/// past a rigid hold reads ~1e-14, a lightly loaded clip ~1e-5.
pub(crate) const LOAD_FLOOR: f64 = 1e-9;

pub(crate) const BATCH: usize = 64;
const MAX_SHAPES: usize = 8;
const MAX_CREASED_PER_SHAPE: usize = 16_384;

type CreasedKey = ([u64; 3], u64);
type CreasedCache = RwLock<HashMap<CreasedKey, bool>>;
type SurfaceKey = (u128, [u64; 3], [u64; 3], u64);

fn shared_creased(shape_fp: u128) -> Arc<CreasedCache> {
    static SHAPES: OnceLock<Mutex<Vec<(u128, Arc<CreasedCache>)>>> = OnceLock::new();
    let mut list = SHAPES.get_or_init(|| Mutex::new(Vec::new())).lock().expect("creased shapes");
    if let Some(pos) = list.iter().position(|(k, _)| *k == shape_fp) {
        let entry = list.remove(pos);
        let arc = entry.1.clone();
        list.push(entry);
        return arc;
    }
    if list.len() >= MAX_SHAPES {
        list.remove(0);
    }
    let arc = Arc::new(RwLock::new(HashMap::new()));
    list.push((shape_fp, arc.clone()));
    arc
}

fn shared_surface(key: SurfaceKey, build: impl FnOnce() -> Arc<Surface>) -> Arc<Surface> {
    static SURFACES: OnceLock<Mutex<HashMap<SurfaceKey, Weak<Surface>>>> = OnceLock::new();
    let map = SURFACES.get_or_init(|| Mutex::new(HashMap::new()));
    if let Some(s) = map.lock().expect("surfaces").get(&key).and_then(Weak::upgrade) {
        return s;
    }
    let built = build();
    let mut guard = map.lock().expect("surfaces");
    guard.retain(|_, w| w.strong_count() > 0);
    if let Some(existing) = guard.get(&key).and_then(Weak::upgrade) {
        return existing;
    }
    guard.insert(key, Arc::downgrade(&built));
    built
}

pub(crate) struct Blocks {
    size: f64,
    map: HashMap<[i64; 3], Vec<u32>>,
}

impl Blocks {
    fn new(size: f64, pts: impl Iterator<Item = V3>) -> Blocks {
        let mut map: HashMap<[i64; 3], Vec<u32>> = HashMap::new();
        for (i, p) in pts.enumerate() {
            map.entry(Self::key(size, p)).or_default().push(i as u32);
        }
        Blocks { size, map }
    }

    fn key(size: f64, p: V3) -> [i64; 3] {
        p.map(|v| (v / size).floor() as i64)
    }

    pub(crate) fn near(&self, p: V3) -> impl Iterator<Item = usize> + '_ {
        let k = Self::key(self.size, p);
        (0..27).flat_map(move |o| self.map.get(&[k[0] + o % 3 - 1, k[1] + o / 3 % 3 - 1, k[2] + o / 9 - 1]).into_iter().flatten().map(|&i| i as usize))
    }
}

#[derive(Clone, serde::Serialize, serde::Deserialize)]
pub(crate) struct Corner {
    pub(crate) crease: Crease,
    pub(crate) near: Arc<[u32]>,
    pub(crate) close: Arc<[u32]>,
}

type Found = Option<Corner>;

impl Corner {
    pub(crate) fn loaded(&self, loads: &Loads) -> bool {
        self.close.iter().any(|&i| loads.loaded[i as usize])
    }
}

#[derive(Clone, Copy, Debug, serde::Serialize, serde::Deserialize)]
pub(crate) struct Crease {
    pub(crate) at: V3,
    along: V3,
    lo: f64,
    hi: f64,
}

impl Crease {
    pub(crate) fn within(at: V3, along: Option<V3>, ctr: V3, own: f64) -> Crease {
        let point = Crease { at, along: [0.0; 3], lo: 0.0, hi: 0.0 };
        let Some(along) = along else { return point };
        let (mut lo, mut hi) = (f64::NEG_INFINITY, f64::INFINITY);
        for k in 0..3 {
            let (b0, b1) = (ctr[k] - 0.5 * own - at[k], ctr[k] + 0.5 * own - at[k]);
            if along[k] == 0.0 {
                if !(b0 <= 0.0 && 0.0 <= b1) {
                    return point;
                }
                continue;
            }
            let (t0, t1) = (b0 / along[k], b1 / along[k]);
            (lo, hi) = (lo.max(t0.min(t1)), hi.min(t0.max(t1)));
        }
        if lo <= hi { Crease { at, along, lo, hi } } else { point }
    }

    fn middle(&self) -> V3 {
        v3::add(self.at, v3::scale(self.along, 0.5 * (self.lo + self.hi)))
    }

    fn distance(&self, p: V3) -> f64 {
        let d = v3::sub(p, self.at);
        let t = v3::dot(d, self.along).clamp(self.lo, self.hi);
        v3::norm(v3::sub(d, v3::scale(self.along, t)))
    }

    /// Exact: the squared gap is one quadratic along the line between its crossings of
    /// the box's face planes, least at its vertex or an end.
    fn box_gap(&self, ctr: V3, half: f64) -> f64 {
        let gap = |t: f64| {
            let p = v3::add(self.at, v3::scale(self.along, t));
            (0..3).map(|a| ((p[a] - ctr[a]).abs() - half).max(0.0).powi(2)).sum::<f64>().sqrt()
        };
        let mut ts = vec![self.lo, self.hi];
        for k in 0..3 {
            if self.along[k] != 0.0 {
                for b in [ctr[k] - half, ctr[k] + half] {
                    let t = (b - self.at[k]) / self.along[k];
                    if self.lo < t && t < self.hi {
                        ts.push(t);
                    }
                }
            }
        }
        ts.sort_by(f64::total_cmp);
        let mut least = gap(self.lo).min(gap(self.hi));
        for w in ts.windows(2) {
            let mid = 0.5 * (w[0] + w[1]);
            let (mut qa, mut qb) = (0.0, 0.0);
            for k in 0..3 {
                let p = self.at[k] + self.along[k] * mid;
                let b = if p < ctr[k] - half {
                    ctr[k] - half
                } else if p > ctr[k] + half {
                    ctr[k] + half
                } else {
                    continue;
                };
                qa += self.along[k] * self.along[k];
                qb += 2.0 * self.along[k] * (self.at[k] - b);
            }
            if qa > 0.0 {
                least = least.min(gap((-qb / (2.0 * qa)).clamp(w[0], w[1])));
            }
        }
        least
    }
}

pub struct Corners {
    pub(crate) shape: Arc<Tape>,
    pub(crate) ctx: Ctx,
    strength: Option<Arc<Tape>>,
    judge: f64,
    pub(crate) margin: f64,
    geometry: OnceLock<Geometry>,
    pub(crate) climbed: OnceLock<(Vec<(u32, V3)>, Vec<u32>)>,
    #[cfg(test)]
    unshared: bool,
}

impl Corners {
    pub fn new(shape: Arc<Tape>, ctx: Ctx, strength: Option<Arc<Tape>>, judge: f64, margin: f64) -> Corners {
        Corners {
            shape,
            ctx,
            strength,
            judge,
            margin,
            geometry: OnceLock::new(),
            climbed: OnceLock::new(),
            #[cfg(test)]
            unshared: false,
        }
    }

    #[cfg(test)]
    fn new_unshared(shape: Arc<Tape>, ctx: Ctx, strength: Option<Arc<Tape>>, judge: f64, margin: f64) -> Corners {
        Corners { unshared: true, ..Corners::new(shape, ctx, strength, judge, margin) }
    }

    pub(crate) fn geometry(&self, sol: &Solution) -> &Geometry {
        ink_kernel::once::get_or_compute(&self.geometry, || Geometry::new(self, sol))
    }

    fn kept(&self, sol: &Solution, shape_fp: Option<u128>) -> Option<u128> {
        if std::env::var_os("INK_NO_CACHE").is_some() {
            return None;
        }
        let mut fp = ink_core::graph::Fingerprint::default();
        fp.key(sol.key?).f64(self.judge).f64(self.margin).key(shape_fp?);
        Some(cache::key(crate::code(), fp.value()))
    }

    pub(crate) fn keep(&self) {
        let Some(geo) = self.geometry.get() else { return };
        let Some(k) = geo.kept_at else { return };
        let mut kept = geo.kept.lock().expect("kept");
        let surveyed = geo.surveyed.load(Ordering::SeqCst);
        if *kept >= surveyed {
            return;
        }
        static WRITE: Mutex<()> = Mutex::new(());
        let _write = WRITE.lock().expect("corners write");
        let n = geo.surface.cands.len();
        let mut all = cache::load("corners", k).and_then(|e| read_back(e, n, geo.n_cells)).unwrap_or_else(|| vec![None; n]);
        for (slot, f) in all.iter_mut().zip(&geo.read_back) {
            if slot.is_none() {
                slot.clone_from(f);
            }
        }
        {
            let found = geo.found.lock().expect("corners");
            for (slot, f) in all.iter_mut().zip(found.iter()) {
                if f.is_some() {
                    slot.clone_from(f);
                }
            }
        }
        let entries: Vec<(u32, Found)> = all.into_iter().enumerate().filter_map(|(c, f)| f.map(|f| (c as u32, f))).collect();
        cache::store("corners", k, &entries);
        *kept = surveyed;
    }

    pub(crate) fn survey(&self, sol: &Solution, which: &[usize]) {
        let geo = self.geometry(sol);
        let mut todo: Vec<usize> = {
            let found = geo.found.lock().expect("corners");
            which.iter().copied().filter(|&c| found[c].is_none()).collect()
        };
        todo.sort_unstable();
        todo.dedup();
        if todo.is_empty() {
            return;
        }
        let (back, todo): (Vec<usize>, Vec<usize>) = todo.into_iter().partition(|&c| geo.read_back[c].is_some());
        let (mut creases, mut compute) = (Vec::new(), Vec::new());
        {
            let shared = geo.surface.creases.lock().expect("surface creases");
            for c in todo {
                match shared[c] {
                    Some(cr) => creases.push((c, cr)),
                    None => compute.push(c),
                }
            }
        }
        if !compute.is_empty() {
            let computed: Vec<(usize, Option<Crease>)> = compute.par_iter().map(|&c| (c, geo.find_crease(&self.shape, self.judge, c))).collect();
            let mut shared = geo.surface.creases.lock().expect("surface creases");
            for &(c, cr) in &computed {
                shared[c].get_or_insert(cr);
            }
            creases.extend(computed);
        }
        let g = sol.grid();
        let out: Vec<(usize, Found)> = creases
            .into_iter()
            .map(|(c, cr)| {
                let f = cr.map(|crease| about(crease, self.margin, geo.cells.near(crease.middle()).map(|ci| (ci as u32, place(&g, &sol.cells[ci])))));
                (c, f)
            })
            .collect();
        let new = out.len();
        if new > 0 {
            cache::computed();
        }
        let mut found = geo.found.lock().expect("corners");
        for c in back {
            found[c].get_or_insert_with(|| geo.read_back[c].clone().expect("read back"));
        }
        for (c, f) in out {
            found[c].get_or_insert(f);
        }
        if new > 0 {
            geo.surveyed.fetch_add(new, Ordering::SeqCst);
        }
        geo.generation.fetch_add(1, Ordering::SeqCst);
    }
}

fn about(crease: Crease, margin: f64, cells: impl Iterator<Item = (u32, (V3, f64))>) -> Corner {
    let within = margin + crease.hi.max(-crease.lo);
    let (mut near, mut close) = (Vec::new(), Vec::new());
    for (ci, (ctr, size)) in cells {
        if (0..3).map(|a| ((crease.at[a] - ctr[a]).abs() - size).max(0.0).powi(2)).sum::<f64>() > within * within {
            continue;
        }
        near.push(ci);
        if crease.box_gap(ctr, 0.5 * size) <= margin {
            close.push(ci);
        }
    }
    Corner { crease, near: near.into(), close: close.into() }
}

pub(crate) struct Surface {
    pts: Vec<(V3, V3, f64)>,
    pairs: Blocks,
    pub(crate) cands: Vec<(std::ops::Range<usize>, V3, f64)>,
    largest: f64,
    /// Read only when a solve asks for that candidate, so one grid never alters another's mask.
    creases: Mutex<Vec<Option<Option<Crease>>>>,
}

pub(crate) struct Geometry {
    pub(crate) surface: Arc<Surface>,
    creased: Option<Arc<CreasedCache>>,
    ctx: Ctx,
    cells: Blocks,
    pub(crate) reach: f64,
    pub(crate) near_read: Blocks,
    /// Only what this run surveyed, so a read is the same whatever ran before it.
    pub(crate) found: Mutex<Vec<Option<Found>>>,
    pub(crate) generation: AtomicUsize,
    read_back: Vec<Option<Found>>,
    kept_at: Option<u128>,
    n_cells: usize,
    surveyed: AtomicUsize,
    kept: Mutex<usize>,
    #[cfg(test)]
    creased_calls: AtomicUsize,
}

fn read_back(kept: Vec<(u32, Found)>, cands: usize, cells: usize) -> Option<Vec<Option<Found>>> {
    let bad = |f: &Corner| {
        let c = &f.crease;
        !(c.at.iter().chain(c.along.iter()).all(|x| x.is_finite()) && c.lo.is_finite() && c.hi.is_finite() && c.lo <= c.hi)
            || f.near.iter().chain(f.close.iter()).any(|&i| i as usize >= cells)
    };
    let mut out = vec![None; cands];
    for (c, f) in kept {
        let slot = out.get_mut(c as usize)?;
        if slot.is_some() || f.as_ref().is_some_and(bad) {
            return None;
        }
        *slot = Some(f);
    }
    Some(out)
}

impl Geometry {
    fn new(c: &Corners, sol: &Solution) -> Geometry {
        let projected = c.ctx.project(&[&c.shape]);
        let shape_fp = {
            let mut fp = ink_core::graph::Fingerprint::default();
            cache::question(&mut fp, &[&c.shape], &projected).map(|_| fp.value())
        };
        let g = sol.grid();
        let coarser = c.judge < sol.h * (1.0 - 1e-9);
        let own_pts: Vec<(V3, V3, f64)> = sol
            .surface_own
            .iter()
            .zip(&sol.surface_normals)
            .filter_map(|(&(ci, xi), &n)| {
                let (ctr, size) = place(&g, &sol.cells[ci as usize]);
                (!coarser || size <= c.judge * (1.0 + 1e-9)).then(|| (at_xi(ctr, size, xi), n, size))
            })
            .collect();
        let build_surface = |mut pts: Vec<(V3, V3, f64)>| -> Arc<Surface> {
            if coarser {
                pts.extend(crate::surface::surface_facets(&c.shape, &projected, sol.bounds.0, sol.bounds.1, c.judge).into_iter().map(|f| (f.at, f.normal, 2.0 * f.step)));
            }
            // A facet with material just beyond it is where two bodies meet, not surface.
            let beyond: Vec<V3> = pts.iter().map(|&(p, n, own)| v3::add(p, v3::scale(n, own.min(c.judge) / 16.0))).collect();
            let mut air = Vec::new();
            eval_points(&c.shape, &projected, &beyond, &mut air);
            let mut kept = air.iter().map(|v| !(*v <= 0.0));
            pts.retain(|_| kept.next().expect("one each"));
            let cell_of = |p: &(V3, V3, f64)| p.0.map(|v| (v / p.2).floor() as i64);
            pts.sort_by_key(|a| (cell_of(a), a.2.to_bits()));
            let mut cands: Vec<(std::ops::Range<usize>, V3, f64)> = Vec::new();
            for i in 0..pts.len() {
                match cands.last_mut() {
                    Some(r) if cell_of(&pts[r.0.start]) == cell_of(&pts[i]) && pts[r.0.start].2 == pts[i].2 => r.0.end = i + 1,
                    _ => {
                        let own = pts[i].2;
                        cands.push((i..i + 1, cell_of(&pts[i]).map(|k| (k as f64 + 0.5) * own), own));
                    }
                }
            }
            let largest = pts.iter().map(|p| p.2).fold(0.0, f64::max);
            let pairs = Blocks::new((2.0 * largest).max(f64::MIN_POSITIVE), pts.iter().map(|p| p.0));
            let n = cands.len();
            Arc::new(Surface { pts, pairs, cands, largest, creases: Mutex::new(vec![None; n]) })
        };
        #[cfg(test)]
        let allow_share = !c.unshared;
        #[cfg(not(test))]
        let allow_share = true;
        let surface = match (allow_share && coarser && own_pts.is_empty()).then_some(shape_fp).flatten() {
            Some(fp) => shared_surface((fp, sol.bounds.0.map(f64::to_bits), sol.bounds.1.map(f64::to_bits), c.judge.to_bits()), || build_surface(Vec::new())),
            None => build_surface(own_pts),
        };
        let creased = allow_share.then_some(shape_fp).flatten().map(shared_creased);
        let largest = surface.largest;
        // A cell reads up to half a cell past its box; a corner lies within four of its
        // candidate's cells of its centre (`Crease::within`).
        let diagonal = 3f64.sqrt() * sol.h;
        let cells = Blocks::new(c.margin + 3f64.sqrt() * largest + diagonal, (0..sol.cells.len()).map(|i| sol.cell_center(i)));
        let reach = c.margin + 5.0 * largest + diagonal;
        let near_read = Blocks::new(reach.max(f64::MIN_POSITIVE), surface.cands.iter().map(|c| c.1));
        let (n, n_cells, kept_at) = (surface.cands.len(), sol.cells.len(), allow_share.then(|| c.kept(sol, shape_fp)).flatten());
        let read_back = kept_at.and_then(|k| cache::load("corners", k)).and_then(|e| read_back(e, n, n_cells));
        if read_back.is_some() {
            cache::served();
        }
        Geometry {
            surface,
            creased,
            ctx: projected,
            cells,
            reach,
            near_read,
            found: Mutex::new(vec![None; n]),
            generation: AtomicUsize::new(0),
            read_back: read_back.unwrap_or_else(|| vec![None; n]),
            kept_at,
            n_cells,
            surveyed: AtomicUsize::new(0),
            kept: Mutex::new(0),
            #[cfg(test)]
            creased_calls: AtomicUsize::new(0),
        }
    }

    fn find_crease(&self, shape: &Arc<Tape>, judge: f64, c: usize) -> Option<Crease> {
        let (i, _, x, along) = self.surface.sharpest(c)?;
        let seen = self.surface.pts[i].2.min(judge);
        if !self.creased_about(shape, x, seen) {
            return None;
        }
        Some(Crease::within(x, along, self.surface.cands[c].1, self.surface.cands[c].2))
    }

    fn creased_about(&self, shape: &Arc<Tape>, x: V3, seen: f64) -> bool {
        let key = (x.map(f64::to_bits), seen.to_bits());
        if let Some(c) = &self.creased
            && let Some(&hit) = c.read().expect("creased").get(&key)
        {
            return hit;
        }
        #[cfg(test)]
        self.creased_calls.fetch_add(1, Ordering::Relaxed);
        let hit = creased_about(shape, &self.ctx, x, 1.5 * seen, seen / 8.0);
        if let Some(c) = &self.creased {
            let mut map = c.write().expect("creased");
            if map.len() < MAX_CREASED_PER_SHAPE {
                map.insert(key, hit);
            }
        }
        hit
    }
}

/// A block's neighbourhood of facets, coordinate by coordinate so its tests run together.
#[derive(Default)]
struct Near {
    q: [Vec<f64>; 3],
    m: [Vec<f64>; 3],
}

impl Near {
    fn fill(&mut self, facets: impl Iterator<Item = (V3, V3)>) {
        self.q.iter_mut().chain(&mut self.m).for_each(Vec::clear);
        for (q, m) in facets {
            for a in 0..3 {
                self.q[a].push(q[a]);
                self.m[a].push(m[a]);
            }
        }
    }
}

impl Surface {
    /// The candidate's point turning most to a neighbour as a corner's do, the last of
    /// equals. Consecutive points in one block share their neighbours, read once into one place.
    fn sharpest(&self, c: usize) -> Option<(usize, f64, V3, Option<V3>)> {
        let (mut near, mut block, mut facing) = (Near::default(), None, Vec::new());
        let mut best: Option<(usize, f64, V3, Option<V3>)> = None;
        for i in self.cands[c].0.clone() {
            let p = self.pts[i].0;
            let k = Blocks::key(self.pairs.size, p);
            if block != Some(k) {
                near.fill(self.pairs.near(p).map(|j| (self.pts[j].0, self.pts[j].1)));
                block = Some(k);
            }
            if let Some((turn, x, along)) = self.corner(i, &near, &mut facing)
                && best.as_ref().is_none_or(|b| turn.total_cmp(&b.1).is_ge())
            {
                best = Some((i, turn, x, along));
            }
        }
        best
    }

    /// `near`: the facets of point `i`'s block's neighbourhood, in its order.
    fn corner(&self, i: usize, near: &Near, facing: &mut Vec<bool>) -> Option<(f64, V3, Option<V3>)> {
        let (p, n, own) = self.pts[i];
        let far = 4.0 * own * own * (1.0 + 1e-9);
        let len = near.q[0].len();
        let ([qx, qy, qz], [mx, my, mz]) = (near.q.each_ref().map(|v| &v[..len]), near.m.each_ref().map(|v| &v[..len]));
        // Near enough, and each facet above the other's plane: tested for all at once.
        facing.clear();
        facing.extend((0..len).map(|k| {
            let d = [qx[k] - p[0], qy[k] - p[1], qz[k] - p[2]];
            let (up, down) = (v3::dot(d, n), -v3::dot(d, [mx[k], my[k], mz[k]]));
            !(v3::dot(d, d) > far) & (up > 0.0) & (down > 0.0)
        }));
        (0..len)
            .filter(|&k| facing[k])
            .filter_map(|k| {
                let (q, m) = ([qx[k], qy[k], qz[k]], [mx[k], my[k], mz[k]]);
                let d = v3::sub(q, p);
                let (up, down) = (v3::dot(d, n), -v3::dot(d, m));
                let cos = v3::dot(n, m).clamp(-1.0, 1.0);
                // Facing walls (a slot, drafted up to ~4 degrees each) never meet nearby.
                if cos <= -0.99 {
                    return None;
                }
                let s = v3::norm(d);
                let turn = cos.acos();
                if !(up + down >= 0.5 * turn.min(std::f64::consts::FRAC_PI_2).sin() * s && turn > 2.0 * (0.5 * s / (crate::RESOLVED_RADIUS_CELLS * own)).min(1.0).asin()) {
                    return None;
                }
                let mid = v3::scale(v3::add(p, q), 0.5);
                let (rp, rq, det) = (-0.5 * v3::dot(n, d), 0.5 * v3::dot(m, d), 1.0 - cos * cos);
                let x = v3::add(mid, v3::add(v3::scale(n, (rp - cos * rq) / det), v3::scale(m, (rq - cos * rp) / det)));
                Some((turn, if v3::norm(v3::sub(x, mid)) <= s { x } else { mid }, v3::direction(v3::cross(n, m))))
            })
            .max_by(|a, b| a.0.total_cmp(&b.0))
    }
}

#[derive(Clone)]
pub(crate) struct Loads {
    pub(crate) loaded: Vec<bool>,
    pub(crate) order: Vec<u32>,
    pub(crate) relevant: Vec<bool>,
}

impl Loads {
    pub(crate) fn new(sol: &Solution, corners: &Corners, geo: &Geometry) -> Loads {
        // Each read over its own material's stiffness and strength: a laminate's stiff layer
        // over its soft one's stiffness hid every steel corner beside it.
        let cells: Vec<usize> = (0..sol.cells.len()).collect();
        let reads: Vec<[f64; 2]> = cells
            .par_chunks(4096)
            .flat_map_iter(|chunk| {
                let rs: Vec<Vec<MaterialRead>> = chunk.iter().map(|&i| if sol.cells[i].frac > 0.0 { sol.material_reads(i) } else { Vec::new() }).collect();
                let ys = corners.strength.as_ref().map(|t| {
                    let mut at = Vec::new();
                    eval_points(t, &corners.ctx, &rs.iter().flatten().map(|r| r.at).collect::<Vec<_>>(), &mut at);
                    at
                });
                let mut k = 0;
                chunk
                    .iter()
                    .zip(rs)
                    .map(|(&i, r)| {
                        let mult = sol.cells[i].mult;
                        let strain = most(r.iter().map(|r| r.value / (r.coef * mult)));
                        let used = ys.as_ref().map_or(0.0, |ys| most(r.iter().zip(&ys[k..]).map(|(r, &y)| used(r.value, y, r.yield_))));
                        k += r.len();
                        [strain, used]
                    })
                    .collect::<Vec<_>>()
            })
            .collect();
        let strain: Vec<f64> = reads.iter().map(|r| r[0]).collect();
        let utilization: Option<Vec<f64>> = corners.strength.as_ref().map(|_| reads.iter().map(|r| r[1]).collect());
        let reads: Vec<&[f64]> = std::iter::once(&strain[..]).chain(utilization.as_deref()).collect();
        let mosts: Vec<f64> = reads.iter().map(|r| sol.cells.iter().zip(r.iter()).filter(|(c, s)| c.frac > 0.0 && s.is_finite()).map(|(_, s)| *s).fold(0.0, f64::max)).collect();
        let share: Vec<f64> = (0..sol.cells.len())
            .map(|i| if sol.cells[i].frac <= 0.0 || sol.near_support[i] != NO_FIX { 0.0 } else { most_share(reads.iter().zip(&mosts).map(|(r, &most)| (r[i], most))) })
            .collect();
        let loaded: Vec<bool> = share.iter().map(|&s| s > 0.0).collect();
        let mut blocks: HashMap<[i64; 3], f64> = HashMap::new();
        for (i, &s) in share.iter().enumerate().filter(|(_, s)| **s > 0.0) {
            let k = Blocks::key(geo.reach, sol.cell_center(i));
            let b = blocks.entry(k).or_insert(0.0);
            *b = b.max(s);
        }
        let priority: Vec<f64> = geo
            .surface
            .cands
            .iter()
            .map(|c| {
                let k = Blocks::key(geo.reach, c.1);
                (0..27).filter_map(|o| blocks.get(&[k[0] + o % 3 - 1, k[1] + o / 3 % 3 - 1, k[2] + o / 9 - 1])).fold(0.0, |m: f64, &v| m.max(v))
            })
            .collect();
        let relevant: Vec<bool> = priority.iter().map(|&p| p > 0.0).collect();
        let mut order: Vec<u32> = (0..geo.surface.cands.len() as u32).filter(|&c| relevant[c as usize]).collect();
        order.sort_by(|&a, &b| priority[b as usize].total_cmp(&priority[a as usize]).then(a.cmp(&b)));
        Loads { loaded, order, relevant }
    }
}

pub(crate) struct MaterialRead {
    pub(crate) at: V3,
    pub(crate) value: f64,
    pub(crate) coef: f64,
    pub(crate) yield_: Option<f64>,
}

/// NaN reads as unbounded (`f64::max` would drop it).
fn most(vs: impl Iterator<Item = f64>) -> f64 {
    vs.fold(0.0, |m, v| if v.is_nan() { f64::INFINITY } else { m.max(v) })
}

fn over(v: f64, strength: f64) -> f64 {
    if strength > 0.0 { v / strength } else { f64::INFINITY }
}

fn used(v: f64, field: f64, own: Option<f64>) -> f64 {
    most(std::iter::once(over(v, field)).chain(own.map(|own| over(v, own))))
}

fn most_share(reads: impl Iterator<Item = (f64, f64)>) -> f64 {
    reads.map(|(v, most)| load_share(v, most)).fold(0.0, f64::max)
}

fn load_share(strain: f64, most: f64) -> f64 {
    if !strain.is_finite() {
        f64::INFINITY
    } else if strain > LOAD_FLOOR * most {
        strain / most
    } else {
        0.0
    }
}

#[derive(Clone, Default)]
pub(crate) struct Mask {
    margin: f64,
    near: HashMap<u32, Vec<Crease>>,
}

impl Mask {
    pub(crate) fn any(&self) -> bool {
        !self.near.is_empty()
    }

    pub(crate) fn count(&self, i: usize) -> usize {
        self.near.get(&(i as u32)).map_or(0, Vec::len)
    }

    pub(crate) fn reads(&self, i: usize, p: V3) -> bool {
        self.near.get(&(i as u32)).is_none_or(|xs| xs.iter().all(|x| x.distance(p) >= self.margin))
    }
}

#[derive(Clone, Default)]
pub(crate) struct LeftOut {
    seen: Vec<bool>,
    generation: usize,
    pub(crate) mask: Arc<Mask>,
}

#[derive(Default)]
pub(crate) struct Left(pub(crate) Mutex<LeftOut>, pub(crate) OnceLock<Option<V3>>);

impl Clone for Left {
    fn clone(&self) -> Left {
        Left(Mutex::new(self.0.lock().expect("left out").clone()), self.1.clone())
    }
}

impl LeftOut {
    pub(crate) fn take_in(&mut self, geo: &Geometry, loads: &Loads, margin: f64) -> bool {
        let generation = geo.generation.load(Ordering::SeqCst);
        if generation == self.generation && self.seen.len() == geo.surface.cands.len() {
            return false;
        }
        self.seen.resize(geo.surface.cands.len(), false);
        let found = geo.found.lock().expect("corners");
        let mut grew = false;
        for (c, f) in found.iter().enumerate() {
            let Some(f) = f else { continue };
            if std::mem::replace(&mut self.seen[c], true) {
                continue;
            }
            if let Some(corner) = f
                && corner.loaded(loads)
            {
                let mask = Arc::make_mut(&mut self.mask);
                mask.margin = margin;
                for &i in corner.near.iter() {
                    mask.near.entry(i).or_default().push(corner.crease);
                }
                grew = true;
            }
        }
        self.generation = generation;
        grew
    }
}

/// Location and tightest concave radius within `reach`: 0 for a crease or an unresolved
/// round, infinity for flat or convex, None for an empty survey.
pub fn surface_radius(shape: &Arc<Tape>, ctx: &Ctx, p: V3, reach: f64, step: f64) -> Option<(V3, f64)> {
    let s = Survey::about(shape, ctx, p, reach, step);
    let most = s.bending_most(p, reach, false);
    let read = s.read_in_full(&most);
    let creased = s.creased(&read, false);
    let curved: Vec<(V3, V3)> = read.iter().zip(&creased).filter(|(_, c)| !**c).map(|(&(q, n, _), _)| (q, n)).collect();
    // A bend under a millionth of a step's is the bisection's rounding on a flat.
    let mut radii = s.concave(&curved, step, 16).into_iter().map(|(b, _)| if b <= 1e-6 / step { f64::INFINITY } else { 1.0 / b });
    let mut creased = creased.into_iter();
    let radius = |m: &Bent| match m.normal {
        None => 0.0,
        Some(_) if m.flat(s.d) => f64::INFINITY,
        Some(_) if creased.next().expect("read in full") => 0.0,
        Some(_) => radii.next().expect("curved"),
    };
    most.iter().map(radius).zip(&most).map(|(r, m)| (m.at, r)).min_by(|a, b| a.1.total_cmp(&b.1))
}

fn creased_about(shape: &Arc<Tape>, ctx: &Ctx, p: V3, reach: f64, step: f64) -> bool {
    let s = Survey::about(shape, ctx, p, reach, step);
    let most = s.bending_most(p, reach, true);
    s.creased(&s.read_in_full(&most), true).contains(&true)
}

struct Bent {
    at: V3,
    normal: Option<V3>,
    bend: f64,
    along: V3,
}

impl Bent {
    fn flat(&self, d: f64) -> bool {
        self.bend <= 1e-6 / d
    }
}

/// A normal turning by less than this (0.06 degrees) is no crease.
const KINK: f64 = 1e-3;

struct Survey<'a> {
    shape: Arc<Tape>,
    ctx: &'a Ctx,
    step: f64,
    d: f64,
}

impl<'a> Survey<'a> {
    fn about(shape: &Arc<Tape>, ctx: &'a Ctx, p: V3, reach: f64, step: f64) -> Survey<'a> {
        let half = 5.0 * reach + 9.0 * step;
        let b: [interval::I; 3] = std::array::from_fn(|a| interval::I::new(p[a] - half, p[a] + half));
        let local = octree::Local::new(shape, ctx, p.map(|v| v - half), 2.0 * half);
        Survey { shape: local.tape_over(&b), ctx, step, d: reach / LATTICE as f64 }
    }

    /// Within 1e-6 step of zero with nonzero slope counts as material, so bodies that
    /// meet read as no slit.
    fn inside(&self, q: &[V3]) -> Vec<bool> {
        eval_grads(&self.shape, self.ctx, q)
            .into_iter()
            .map(|g| {
                let n = v3::norm([g[1], g[2], g[3]]);
                g[0] < 0.0 || (n > 0.0 && g[0] <= 1e-6 * self.step * n)
            })
            .collect()
    }

    /// The surface's crossings of `ends`' brackets within `reach` of `p`, in order. A
    /// bracket stops once all of it is surely farther (each rounding step of the
    /// distance is monotone in each coordinate's gap, and the last midpoint lies in it).
    fn cross_within(&self, mut ends: Vec<(V3, V3, bool)>, p: V3, reach: f64) -> Vec<V3> {
        let beyond = |&(a, b, _): &(V3, V3, bool)| {
            let gap: V3 = std::array::from_fn(|k| {
                let (lo, hi) = (a[k].min(b[k]) - p[k], a[k].max(b[k]) - p[k]);
                if lo > 0.0 {
                    lo
                } else if hi < 0.0 {
                    -hi
                } else {
                    0.0
                }
            });
            (0..3).all(|k| (a[k] + b[k]).is_finite()) && v3::norm(gap) > reach
        };
        let mut live: Vec<usize> = (0..ends.len()).collect();
        for round in 0..=BISECTIONS {
            live.retain(|&j| !beyond(&ends[j]));
            if round == BISECTIONS {
                break;
            }
            self.halve(&mut ends, &live);
        }
        live.iter().map(|&j| midpoint(&ends[j])).filter(|&q| v3::norm(v3::sub(q, p)) <= reach).collect()
    }

    /// One bisection of each of `which`'s brackets: each point is read alone, so which
    /// others are read with it changes nothing.
    fn halve(&self, ends: &mut [(V3, V3, bool)], which: &[usize]) {
        let mid: Vec<V3> = which.iter().map(|&j| midpoint(&ends[j])).collect();
        for (&j, (m, im)) in which.iter().zip(mid.iter().zip(self.inside(&mid))) {
            let (a, b, ia) = &mut ends[j];
            if im == *ia { *a = *m } else { *b = *m }
        }
    }

    fn normals(&self, q: &[V3]) -> Vec<Option<V3>> {
        let slope = |g: &[f64; 4]| v3::direction([g[1], g[2], g[3]]);
        let off = |q: V3| -> Option<V3> {
            let o: Vec<V3> = (0..3).flat_map(|a| [1.0, -1.0].map(|sg| std::array::from_fn(|b| q[b] + if a == b { sg * 1e-6 * self.step } else { 0.0 }))).collect();
            let gs = eval_grads(&self.shape, self.ctx, &o);
            v3::direction(gs.iter().fold([0.0; 3], |s, g| v3::add(s, slope(g).unwrap_or([0.0; 3]))))
        };
        eval_grads(&self.shape, self.ctx, q).iter().zip(q).map(|(g, &q)| slope(g).or_else(|| off(q))).collect()
    }

    /// Searches up when inside, down otherwise: searching both ways can hit a thin
    /// wall's far side and hide its crease.
    fn heights(&self, lines: &[(V3, V3, V3, f64)]) -> Vec<f64> {
        self.heights_while(lines, |_, _| {})
    }

    /// `heights`, but before each bisection `still` is shown every line's bounds (exact:
    /// the last midpoint lies in its bracket, and each rounding step of its height is
    /// monotone) and may stop lines: a stopped line's height is only within its bounds.
    fn heights_while(&self, lines: &[(V3, V3, V3, f64)], mut still: impl FnMut(&[(f64, f64)], &mut [bool])) -> Vec<f64> {
        const MID: usize = 16;
        let at = |&(q, nrm, u, s): &(V3, V3, V3, f64), k: usize| v3::add(v3::add(q, v3::scale(u, s)), v3::scale(nrm, 8.0 * s * (k as f64 - MID as f64) / MID as f64));
        let crossed = |inside: &[bool], from: usize, reach: usize| {
            let up = inside[MID - from];
            (0..reach).map(|k| if up { MID + k } else { MID - k - 1 }).find(|&k| inside[k - from] != inside[k + 1 - from]).map(|k| (k, inside[k - from]))
        };
        let middle = self.inside(&lines.iter().flat_map(|l| [MID - 1, MID, MID + 1].map(|k| at(l, k))).collect::<Vec<_>>());
        let mut gap: Vec<Option<(usize, bool)>> = middle.chunks(3).map(|m| crossed(m, MID - 1, 1)).collect();
        let rest: Vec<usize> = (0..lines.len()).filter(|&i| gap[i].is_none()).collect();
        let whole = self.inside(&rest.iter().flat_map(|&i| (0..=2 * MID).map(move |k| at(&lines[i], k))).collect::<Vec<_>>());
        for (&i, line) in rest.iter().zip(whole.chunks(2 * MID + 1)) {
            gap[i] = crossed(line, 0, MID);
        }
        let on: Vec<(usize, usize, bool)> = gap.iter().enumerate().filter_map(|(i, g)| g.map(|(k, under)| (i, k, under))).collect();
        let mut ends: Vec<(V3, V3, bool)> = on.iter().map(|&(i, k, under)| (at(&lines[i], k), at(&lines[i], k + 1), under)).collect();
        let mut heights: Vec<f64> = lines.iter().zip(middle.chunks(3)).map(|(l, m)| if m[1] { 8.0 * l.3 } else { -8.0 * l.3 }).collect();
        let height = |x: V3, (q, nrm, ..): &(V3, V3, V3, f64)| v3::dot(v3::sub(x, *q), *nrm);
        let mut bounds: Vec<(f64, f64)> = heights.iter().map(|&h| (h, h)).collect();
        let mut live = vec![true; lines.len()];
        for round in 0..=BISECTIONS {
            for (&(i, ..), &(a, b, _)) in on.iter().zip(&ends) {
                // Only finite sums keep `(a + b) * 0.5` inside the bracket; overflowing sums fall back to NaN bounds so the line stays live.
                bounds[i] = if (0..3).all(|k| (a[k] + b[k]).is_finite()) {
                    let corner = |up: bool| std::array::from_fn(|k| if (lines[i].1[k] >= 0.0) == up { a[k].max(b[k]) } else { a[k].min(b[k]) });
                    (height(corner(false), &lines[i]), height(corner(true), &lines[i]))
                } else {
                    (f64::NAN, f64::NAN)
                };
            }
            still(&bounds, &mut live);
            let which: Vec<usize> = (0..on.len()).filter(|&j| live[on[j].0]).collect();
            if round == BISECTIONS || which.is_empty() {
                break;
            }
            self.halve(&mut ends, &which);
        }
        for (&(i, ..), e) in on.iter().zip(&ends) {
            heights[i] = height(midpoint(e), &lines[i]);
        }
        heights
    }

    fn concave(&self, at: &[(V3, V3)], s: f64, dirs: usize) -> Vec<(f64, V3)> {
        self.concave_most(at, s, dirs, usize::MAX, 0).into_iter().map(|b| b.expect("all kept")).collect()
    }

    /// `concave`'s bend at each of `at` that may be among the `keep` most bent, beside
    /// `certain` bent infinitely; None where `keep` others are surely bent more. A line
    /// stops bisecting once its point, or its direction at its point, surely cannot be
    /// the most bent, so every bend returned is the one `concave` reads.
    fn concave_most(&self, at: &[(V3, V3)], s: f64, dirs: usize, keep: usize, certain: usize) -> Vec<Option<(f64, V3)>> {
        let across = |nrm: V3| -> (Vec<V3>, V3) {
            let a = if nrm[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
            let t1 = v3::unit(v3::cross(nrm, a));
            let t2 = v3::cross(nrm, t1);
            ((0..dirs).map(|k| std::f64::consts::PI * k as f64 / dirs as f64).map(|th| v3::add(v3::scale(t1, th.cos()), v3::scale(t2, th.sin()))).collect(), t1)
        };
        let across: Vec<(Vec<V3>, V3)> = at.iter().map(|&(_, nrm)| across(nrm)).collect();
        let lines: Vec<(V3, V3, V3, f64)> =
            at.iter().zip(&across).flat_map(|(&(q, nrm), (us, _))| us.iter().flat_map(move |&u| [(q, nrm, u, s), (q, nrm, v3::scale(u, -1.0), s)])).collect();
        // Each step of a bend rounds monotonically in its heights, so bounds carry over.
        let bend = |h0: f64, h1: f64| (h0 + h1) / (s * s);
        fn greatest(bs: impl Iterator<Item = f64>) -> f64 {
            bs.fold(0.0, |m, b| if b > m { b } else { m })
        }
        let (mut gone, mut dropped) = (vec![false; at.len()], vec![false; at.len() * dirs]);
        let h = self.heights_while(&lines, |b, live| {
            if keep >= at.len() + certain {
                return;
            }
            let dir = |k: usize| (bend(b[2 * k].0, b[2 * k + 1].0), bend(b[2 * k].1, b[2 * k + 1].1));
            // Each point's bend is at least its directions' greatest least and at most their
            // greatest most; a bound not a number keeps the point.
            let span = |p: usize| {
                let ds: Vec<(f64, f64)> = (p * dirs..(p + 1) * dirs).map(dir).collect();
                if ds.iter().any(|(lo, hi)| lo.is_nan() || hi.is_nan()) {
                    return (0.0, f64::INFINITY);
                }
                (greatest(ds.iter().map(|d| d.0)), greatest(ds.iter().map(|d| d.1)))
            };
            let spans: Vec<(f64, f64)> = (0..at.len()).map(|p| if gone[p] { (0.0, 0.0) } else { span(p) }).collect();
            let mut least: Vec<f64> = (0..at.len()).filter(|&p| !gone[p]).map(|p| spans[p].0).chain((0..certain).map(|_| f64::INFINITY)).collect();
            let floor = if least.len() < keep {
                f64::NEG_INFINITY
            } else {
                least.select_nth_unstable_by(keep - 1, |x, y| y.total_cmp(x));
                least[keep - 1]
            };
            for p in 0..at.len() {
                if gone[p] {
                    continue;
                }
                let (lo, hi) = spans[p];
                gone[p] = hi < floor;
                for k in p * dirs..(p + 1) * dirs {
                    dropped[k] |= gone[p] || dir(k).1 < lo;
                    if dropped[k] {
                        live[2 * k] = false;
                        live[2 * k + 1] = false;
                    }
                }
            }
        });
        (0..at.len())
            .map(|p| {
                let (us, first) = &across[p];
                let kept = us.iter().enumerate().filter(|&(k, _)| !dropped[p * dirs + k]);
                (!gone[p]).then(|| kept.map(|(k, &u)| (bend(h[2 * (p * dirs + k)], h[2 * (p * dirs + k) + 1]), u)).fold((0.0, *first), |m, b| if b.0 > m.0 { b } else { m }))
            })
            .collect()
    }

    fn turns(&self, at: &[(V3, V3, V3)], r: f64) -> Vec<Option<Option<f64>>> {
        if at.is_empty() {
            return Vec::new();
        }
        let sides: Vec<(V3, V3, V3, f64)> = at.iter().flat_map(|&(q, nrm, u)| [1.0, -1.0].map(|sg| (q, nrm, u, sg))).collect();
        let h = self.heights(&sides.iter().map(|&(q, nrm, u, sg)| (q, nrm, v3::scale(u, sg), r)).collect::<Vec<_>>());
        let on: Vec<usize> = (0..sides.len()).filter(|&i| h[i].abs() != 8.0 * r).collect();
        let normals =
            self.normals(&on.iter().map(|&i| (sides[i], h[i])).map(|((q, nrm, u, sg), h)| v3::add(v3::add(q, v3::scale(u, sg * r)), v3::scale(nrm, h))).collect::<Vec<_>>());
        let mut normal: Vec<Option<V3>> = vec![None; sides.len()];
        on.iter().zip(normals).for_each(|(&i, n)| normal[i] = n);
        (0..at.len())
            .map(|i| (h[2 * i] != 8.0 * r && h[2 * i + 1] != 8.0 * r).then(|| normal[2 * i].zip(normal[2 * i + 1]).map(|(a, b)| v3::dot(a, b).clamp(-1.0, 1.0).acos())))
            .collect()
    }

    fn creased(&self, at: &[(V3, V3, V3)], measured: bool) -> Vec<bool> {
        let held = |far: Option<Option<f64>>, near: Option<Option<f64>>| -> Option<bool> {
            match (far, near) {
                (Some(far), Some(near)) if measured => far.zip(near).map(|(far, near)| near > KINK && near > 0.75 * far),
                (Some(far), Some(near)) => Some(near.unwrap_or(0.0) > KINK && near.unwrap_or(0.0) > 0.75 * far.unwrap_or(0.0)),
                _ => Some(true),
            }
        };
        let (far, near) = (self.turns(at, 1.5 * self.d), self.turns(at, 0.75 * self.d));
        let first: Vec<Option<bool>> = far.into_iter().zip(&near).map(|(far, &near)| held(far, near)).collect();
        let open: Vec<usize> = (0..at.len()).filter(|&i| first[i].is_none()).collect();
        let mut nearer = self.turns(&open.iter().map(|&i| at[i]).collect::<Vec<_>>(), 0.375 * self.d).into_iter();
        first.into_iter().zip(near).map(|(first, near)| first.or_else(|| held(near, nearer.next().expect("open"))).unwrap_or(false)).collect()
    }

    fn bending_most(&self, p: V3, reach: f64, sloped_only: bool) -> Vec<Bent> {
        self.bending(p, reach, sloped_only, MOST)
    }

    /// The `MOST` most bent points, every bend read where it may be among the `ranked` most.
    fn bending(&self, p: V3, reach: f64, sloped_only: bool, ranked: usize) -> Vec<Bent> {
        let (found, normals) = self.surface_near(p, reach);
        let sloped: Vec<(V3, V3)> = found.iter().zip(&normals).filter_map(|(&q, n)| n.map(|n| (q, n))).collect();
        let certain = if sloped_only { 0 } else { found.len() - sloped.len() };
        let mut bends = self.concave_most(&sloped, self.d, 8, ranked, certain).into_iter();
        let mut most: Vec<Bent> = found
            .into_iter()
            .zip(normals)
            .filter_map(|(at, normal)| {
                let (bend, along) = match normal {
                    Some(_) => bends.next().expect("sloped")?,
                    None if sloped_only => return None,
                    None => (f64::INFINITY, [1.0, 0.0, 0.0]),
                };
                Some(Bent { at, normal, bend, along })
            })
            .collect();
        most.sort_by(|a, b| b.bend.total_cmp(&a.bend));
        most.truncate(MOST);
        most
    }

    /// The lattice's crossings of the surface within `reach` of `p`, each with its normal.
    fn surface_near(&self, p: V3, reach: f64) -> (Vec<V3>, Vec<Option<V3>>) {
        let (n, d) = (LATTICE, self.d);
        let ix = |i: i64, j: i64, k: i64| (((i + n) * (2 * n + 1) + (j + n)) * (2 * n + 1) + (k + n)) as usize;
        let lattice: Vec<V3> = (-n..=n).flat_map(|i| (-n..=n).flat_map(move |j| (-n..=n).map(move |k| [p[0] + d * i as f64, p[1] + d * j as f64, p[2] + d * k as f64]))).collect();
        let sign = self.inside(&lattice);
        let mut crossed: Vec<(V3, V3, bool)> = Vec::new();
        for i in -n..=n {
            for j in -n..=n {
                for k in -n..=n {
                    for o in [[1, 0, 0], [0, 1, 0], [0, 0, 1]] {
                        let (a, b) = (ix(i, j, k), [i + o[0], j + o[1], k + o[2]]);
                        if b.iter().any(|&v| v > n) {
                            continue;
                        }
                        let b = ix(b[0], b[1], b[2]);
                        if sign[a] != sign[b] {
                            crossed.push((lattice[a], lattice[b], sign[a]));
                        }
                    }
                }
            }
        }
        let mut found: Vec<V3> = Vec::new();
        for q in self.cross_within(crossed, p, reach) {
            if found.iter().all(|f| v3::norm(v3::sub(*f, q)) > 0.75 * d) {
                found.push(q);
            }
        }
        let normals = self.normals(&found);
        (found, normals)
    }

    fn read_in_full(&self, most: &[Bent]) -> Vec<(V3, V3, V3)> {
        most.iter().filter(|m| !m.flat(self.d)).filter_map(|m| m.normal.map(|n| (m.at, n, m.along))).collect()
    }
}

const LATTICE: i64 = 4;
const BISECTIONS: usize = 24;
/// How many of a survey's most bent points it reads in full.
const MOST: usize = 4;

fn midpoint(&(a, b, _): &(V3, V3, bool)) -> V3 {
    v3::scale(v3::add(a, b), 0.5)
}

#[cfg(test)]
mod tests {
    use super::*;
    use ink_core::graph;

    fn facets(pts: Vec<(V3, V3, f64)>) -> Surface {
        let largest = pts.iter().map(|p| p.2).fold(0.0, f64::max);
        let pairs = Blocks::new(2.0 * largest, pts.iter().map(|p| p.0));
        let cands = vec![(0..1, [0.0; 3], largest)];
        Surface { pts, pairs, cands, largest, creases: Mutex::new(Vec::new()) }
    }

    #[test]
    fn a_kept_survey_out_of_place_is_a_miss() {
        let corner = |near: &[u32], close: &[u32]| Some(Corner { crease: Crease::within([0.0; 3], None, [0.0; 3], 1.0), near: near.into(), close: close.into() });
        let back = read_back(vec![(2, corner(&[0, 9], &[9])), (0, None)], 3, 10).expect("in place");
        assert!(back[0].as_ref().is_some_and(Option::is_none) && back[1].is_none() && back[2].as_ref().is_some_and(Option::is_some));
        assert!(read_back(vec![(3, None)], 3, 10).is_none());
        assert!(read_back(vec![(1, None), (1, None)], 3, 10).is_none());
        assert!(read_back(vec![(1, corner(&[10], &[]))], 3, 10).is_none());
        assert!(read_back(vec![(1, corner(&[0], &[10]))], 3, 10).is_none());
        let bad_bounds = Some(Corner { crease: Crease { at: [0.0; 3], along: [1.0, 0.0, 0.0], lo: 1.0, hi: -1.0 }, near: [0][..].into(), close: [0][..].into() });
        assert!(read_back(vec![(1, bad_bounds)], 3, 10).is_none());
        let bad_nan = Some(Corner { crease: Crease { at: [0.0; 3], along: [1.0, 0.0, 0.0], lo: f64::NAN, hi: 0.0 }, near: [0][..].into(), close: [0][..].into() });
        assert!(read_back(vec![(1, bad_nan)], 3, 10).is_none());
    }

    #[test]
    fn a_slot_s_walls_facing_each_other_are_no_corner_and_hide_none_beside_them() {
        let up = [0.0, 1.0, 0.0];
        let mut pts = vec![([0.0, 0.25, 0.0], [1.0, 0.0, 0.0], 1.0)];
        for k in 0..4 {
            let along = 0.25 + 0.5 * k as f64;
            pts.push(([1.0, along, 0.0], [-1.0, 0.0, 0.0], 1.0));
            pts.push(([0.0, along + 0.5, 0.0], [1.0, 0.0, 0.0], 1.0));
        }
        pts.extend([([0.25, 0.0, 0.0], up, 1.0), ([0.75, 0.0, 0.0], up, 1.0)]);
        let (_, turn, x, _) = facets(pts).sharpest(0).expect("the wall's foot is a corner");
        assert!((turn - std::f64::consts::FRAC_PI_2).abs() < 1e-9, "turn {turn}");
        assert!(v3::norm(x) < 1e-9, "the corner at the wall's foot, not {x:?}");
    }

    #[test]
    fn a_drafted_slot_s_walls_are_no_corner_and_hide_none_beside_them() {
        let d = 2f64.to_radians();
        let (left, right) = ([-d.sin(), d.cos(), 0.0], [d.sin(), d.cos(), 0.0]);
        let (nl, nr) = ([d.cos(), d.sin(), 0.0], [-d.cos(), d.sin(), 0.0]);
        let mut pts = vec![(v3::scale(left, 0.25), nl, 1.0)];
        for k in 0..4 {
            let along = 0.25 + 0.5 * k as f64;
            pts.push((v3::add([1.0, 0.0, 0.0], v3::scale(right, along)), nr, 1.0));
            pts.push((v3::scale(left, along + 0.5), nl, 1.0));
        }
        pts.extend([([0.25, 0.0, 0.0], [0.0, 1.0, 0.0], 1.0), ([0.75, 0.0, 0.0], [0.0, 1.0, 0.0], 1.0)]);
        let (_, turn, x, _) = facets(pts).sharpest(0).expect("the wall's foot is a corner");
        assert!((turn - (std::f64::consts::FRAC_PI_2 - d)).abs() < 1e-9, "turn {turn}");
        assert!(v3::norm(x) < 1e-9, "the corner at the wall's foot, not {x:?}");
    }

    #[test]
    fn a_candidate_s_points_paired_from_their_block_s_neighbours_pair_as_each_alone() {
        let mut seed = 7u64;
        let mut r = || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (seed >> 11) as f64 / (1u64 << 53) as f64
        };
        let tilt = v3::unit([0.2, 1.0, 0.1]);
        let mut pts: Vec<(V3, V3, f64)> = Vec::new();
        for _ in 0..3000 {
            let (a, b) = (6.0 * r() - 3.0, 6.0 * r() - 3.0);
            // A floor and a wall meeting in a crease, both sampled on a coarse grid so turns tie.
            let (p, n) = if r() < 0.5 { ([a, 0.0, b], tilt) } else { ([0.0, a.abs(), b], [1.0, 0.0, 0.0]) };
            pts.push((p.map(|v| (v * 8.0).round() / 8.0), n, 0.5));
        }
        let cell_of = |p: &(V3, V3, f64)| p.0.map(|v| (v / p.2).floor() as i64);
        pts.sort_by_key(cell_of);
        let mut cands: Vec<(std::ops::Range<usize>, V3, f64)> = Vec::new();
        for i in 0..pts.len() {
            match cands.last_mut() {
                Some(c) if cell_of(&pts[c.0.start]) == cell_of(&pts[i]) => c.0.end = i + 1,
                _ => cands.push((i..i + 1, [0.0; 3], 0.5)),
            }
        }
        let pairs = Blocks::new(1.0, pts.iter().map(|p| p.0));
        let n = cands.len();
        let surface = Surface { pts, pairs, cands, largest: 0.5, creases: Mutex::new(Vec::new()) };
        let scalar_corner = |i: usize| -> Option<(f64, V3, Option<V3>)> {
            let (p, n, own) = surface.pts[i];
            let far = 4.0 * own * own * (1.0 + 1e-9);
            surface
                .pairs
                .near(p)
                .filter_map(|j| {
                    let (q, m, _) = surface.pts[j];
                    let d = v3::sub(q, p);
                    if v3::dot(d, d) > far {
                        return None;
                    }
                    let (up, down) = (v3::dot(d, n), -v3::dot(d, m));
                    if !(up > 0.0 && down > 0.0) {
                        return None;
                    }
                    let cos = v3::dot(n, m).clamp(-1.0, 1.0);
                    if cos <= -0.99 {
                        return None;
                    }
                    let s = v3::norm(d);
                    let turn = cos.acos();
                    if !(up + down >= 0.5 * turn.min(std::f64::consts::FRAC_PI_2).sin() * s && turn > 2.0 * (0.5 * s / (crate::RESOLVED_RADIUS_CELLS * own)).min(1.0).asin()) {
                        return None;
                    }
                    let mid = v3::scale(v3::add(p, q), 0.5);
                    let (rp, rq, det) = (-0.5 * v3::dot(n, d), 0.5 * v3::dot(m, d), 1.0 - cos * cos);
                    let x = v3::add(mid, v3::add(v3::scale(n, (rp - cos * rq) / det), v3::scale(m, (rq - cos * rp) / det)));
                    Some((turn, if v3::norm(v3::sub(x, mid)) <= s { x } else { mid }, v3::direction(v3::cross(n, m))))
                })
                .max_by(|a, b| a.0.total_cmp(&b.0))
        };
        let (mut cornered, mut tied) = (0, 0);
        for c in 0..n {
            let alone: Vec<(usize, f64, V3, Option<V3>)> = surface.cands[c].0.clone().filter_map(|i| scalar_corner(i).map(|(turn, x, along)| (i, turn, x, along))).collect();
            tied += alone.iter().filter(|a| alone.iter().filter(|b| b.1 == a.1).count() > 1).count();
            let bits = |t: Option<(usize, f64, V3, Option<V3>)>| t.map(|(i, turn, x, along)| (i, turn.to_bits(), x.map(f64::to_bits), along.map(|a| a.map(f64::to_bits))));
            let shared = surface.sharpest(c);
            cornered += usize::from(shared.is_some());
            assert_eq!(bits(shared), bits(alone.into_iter().max_by(|a, b| a.1.total_cmp(&b.1))), "candidate {c}");
        }
        assert!(cornered > 20 && tied > 20, "{cornered} candidates cornered, {tied} tied");

        // Adjacent floats right at the distance (`far`) and facing (`up > 0`, `down > 0`) cutoffs;
        // compare every neighbor's prefilter bit (not just the winning corner) against scalar math.
        let own = 0.5_f64;
        let far = 4.0 * own * own * (1.0 + 1e-9);
        let far_d = far.sqrt();
        let tiny = 0.0_f64.next_up();
        let edge_pts = vec![
            ([0.0, 0.0, 0.0], [0.0, 1.0, 0.0], own),
            ([far_d.next_down() * 0.6, far_d.next_down() * 0.8, 0.0], [-1.0, 0.0, 0.0], own),
            ([far_d.next_up() * 0.6, far_d.next_up() * 0.8, 0.0], [-1.0, 0.0, 0.0], own),
            ([0.2, 0.0, 0.0], [-1.0, 0.0, 0.0], own),
            ([0.2, tiny, 0.0], [-1.0, 0.0, 0.0], own),
            ([0.0, 0.2, 0.0], [-1.0, 0.0, 0.0], own),
            ([tiny, 0.2, 0.0], [-1.0, 0.0, 0.0], own),
        ];
        let pairs = Blocks::new(1.0, edge_pts.iter().map(|p| p.0));
        let edge_surface = Surface { pts: edge_pts, pairs, cands: vec![(0..1, [0.0; 3], own)], largest: own, creases: Mutex::new(Vec::new()) };
        let mut near = Near::default();
        near.fill(edge_surface.pairs.near(edge_surface.pts[0].0).map(|j| (edge_surface.pts[j].0, edge_surface.pts[j].1)));
        let mut facing = Vec::new();
        let got = edge_surface.corner(0, &near, &mut facing);
        let (p0, n0, _) = edge_surface.pts[0];
        let scalar_facing: Vec<bool> = edge_surface
            .pairs
            .near(p0)
            .map(|j| {
                let (q, m, _) = edge_surface.pts[j];
                let d = v3::sub(q, p0);
                v3::dot(d, d) <= far && v3::dot(d, n0) > 0.0 && -v3::dot(d, m) > 0.0
            })
            .collect();
        assert_eq!(facing, scalar_facing, "per-neighbor prefilter bits at cutoff");
        assert!(facing.iter().any(|&b| b) && facing.iter().any(|&b| !b), "cutoff test must exercise both sides");
        let want = {
            let (p, n, own) = edge_surface.pts[0];
            edge_surface
                .pairs
                .near(p)
                .filter_map(|j| {
                    let (q, m, _) = edge_surface.pts[j];
                    let d = v3::sub(q, p);
                    if v3::dot(d, d) > far {
                        return None;
                    }
                    let (up, down) = (v3::dot(d, n), -v3::dot(d, m));
                    if !(up > 0.0 && down > 0.0) {
                        return None;
                    }
                    let cos = v3::dot(n, m).clamp(-1.0, 1.0);
                    if cos <= -0.99 {
                        return None;
                    }
                    let s = v3::norm(d);
                    let turn = cos.acos();
                    if !(up + down >= 0.5 * turn.min(std::f64::consts::FRAC_PI_2).sin() * s && turn > 2.0 * (0.5 * s / (crate::RESOLVED_RADIUS_CELLS * own)).min(1.0).asin()) {
                        return None;
                    }
                    let mid = v3::scale(v3::add(p, q), 0.5);
                    let (rp, rq, det) = (-0.5 * v3::dot(n, d), 0.5 * v3::dot(m, d), 1.0 - cos * cos);
                    let x = v3::add(mid, v3::add(v3::scale(n, (rp - cos * rq) / det), v3::scale(m, (rq - cos * rp) / det)));
                    Some((turn, if v3::norm(v3::sub(x, mid)) <= s { x } else { mid }, v3::direction(v3::cross(n, m))))
                })
                .max_by(|a, b| a.0.total_cmp(&b.0))
        };
        let bits3 = |t: Option<(f64, V3, Option<V3>)>| t.map(|(turn, x, along)| (turn.to_bits(), x.map(f64::to_bits), along.map(|a| a.map(f64::to_bits))));
        assert_eq!(bits3(got), bits3(want));
    }

    #[test]
    fn heights_while_keeps_overflowing_midpoint_brackets_live() {
        use ink_core::graph::{Graph, Var};
        // At x = 1e308, `a[0] + b[0]` overflows to +inf so midpoint(e)[0] is +inf and height
        // evaluates `0.0 * inf = NaN`; bounds must fall back to NaN and match exhaustive heights.
        let mut g = Graph::new();
        let z = g.var(Var::Z);
        let tape = Arc::new(Tape::new(&g, z));
        let ctx = Ctx::new(0.0, Vec::new());
        let survey = Survey { shape: tape, ctx: &ctx, step: 0.1, d: 0.1 };
        let at = [([1e308, 0.0, 0.0], [0.0, 0.0, 1.0]), ([0.0, 0.0, 0.0], [0.0, 0.0, 1.0])];
        let full = survey.concave(&at, 0.1, 4);
        let pruned = survey.concave_most(&at, 0.1, 4, 1, 0);
        for (i, (f, p)) in full.iter().zip(&pruned).enumerate() {
            if let Some(p) = p {
                assert_eq!(p.0.to_bits(), f.0.to_bits(), "point {i}");
            }
        }
        // Exhaustive heights_while with a pruning callback must never drop an overflowing line.
        let lines = [([1e308, 0.0, 0.0], [0.0, 0.0, 1.0], [0.0, 1.0, 0.0], 0.1)];
        let h_full = survey.heights(&lines);
        let mut saw_nan_bound = false;
        let h_while = survey.heights_while(&lines, |b, _| {
            if b[0].0.is_nan() && b[0].1.is_nan() {
                saw_nan_bound = true;
            }
        });
        assert!(saw_nan_bound, "overflowing bracket must emit NaN bounds");
        assert_eq!(h_while[0].to_bits(), h_full[0].to_bits());
    }

    #[test]
    fn a_point_between_a_crease_s_points_is_as_far_from_it_as_from_the_crease() {
        let cell = |p: V3| p.map(|v| (v / 2.0).floor() as i64);
        for along in [[1.0, 0.0, 0.0], [0.6, 0.8, 0.0], [0.48, 0.6, 0.64]] {
            let mut cells: Vec<([i64; 3], Vec<f64>)> = Vec::new();
            for j in 0..20000 {
                let t = 24.0 * j as f64 / 20000.0;
                let k = cell(v3::add(v3::scale(along, t), [0.1; 3]));
                match cells.last_mut() {
                    Some(c) if c.0 == k => c.1.push(t),
                    _ => cells.push((k, vec![t])),
                }
            }
            let creases: Vec<Crease> = cells
                .iter()
                .enumerate()
                .map(|(n, (k, ts))| {
                    let at = v3::add(v3::scale(along, ts[(n * 7919) % ts.len()]), [0.1; 3]);
                    Crease::within(at, Some(along), k.map(|v| (v as f64 + 0.5) * 2.0), 2.0)
                })
                .collect();
            for j in 0..400 {
                let t = 4.0 + 12.0 * j as f64 / 400.0;
                let off = v3::scale(v3::direction(v3::cross(along, [0.0, 0.0, 1.0])).unwrap_or([0.0, 1.0, 0.0]), 3.9);
                let p = v3::add(v3::add(v3::scale(along, t), [0.1; 3]), off);
                let d = creases.iter().map(|c| c.distance(p)).fold(f64::INFINITY, f64::min);
                assert!((d - 3.9).abs() < 1e-9, "{along:?} at {t}: {d}");
            }
        }
    }

    #[test]
    fn a_crease_s_piece_ends_with_the_cell_that_found_it() {
        let c = Crease::within([0.3, 1.0, 1.0], Some([1.0, 0.0, 0.0]), [1.0, 1.0, 1.0], 2.0);
        assert!((c.distance([6.0, 1.0, 1.0]) - 4.0).abs() < 1e-12 && (c.distance([-3.0, 1.0, 1.0]) - 3.0).abs() < 1e-12);
        let c = Crease::within([-0.5, 1.0, 1.0], Some([1.0, 0.0, 0.0]), [1.0, 1.0, 1.0], 2.0);
        assert!((c.lo, c.hi) == (0.5, 2.5), "{c:?}");
        let c = Crease::within([3.0, 1.0, 1.0], Some([1.0, 0.0, 0.0]), [1.0, 1.0, 1.0], 2.0);
        assert!((c.lo, c.hi) == (-3.0, -1.0) && (c.distance([3.0, 1.0, 1.0]) - 1.0).abs() < 1e-12, "{c:?}");
        let c = Crease::within([0.3, 5.0, 1.0], Some([1.0, 0.0, 0.0]), [1.0, 1.0, 1.0], 2.0);
        assert!((c.lo, c.hi) == (0.0, 0.0), "{c:?}");
        let r = 6.0;
        let mut most = 0.0f64;
        for i in -4..4 {
            for j in -4..4 {
                let ctr = [2.0 * i as f64 + 1.0, 2.0 * j as f64 + 1.0, 0.0];
                let th = ctr[1].atan2(ctr[0]);
                let at = [r * th.cos(), r * th.sin(), 0.0];
                if (0..2).any(|a| (at[a] - ctr[a]).abs() > 1.0) {
                    continue;
                }
                let c = Crease::within(at, Some([-th.sin(), th.cos(), 0.0]), ctr, 2.0);
                for t in [c.lo, c.hi] {
                    most = most.max(v3::norm(v3::add(c.at, v3::scale(c.along, t))) - r);
                }
            }
        }
        assert!(most > 0.0 && most < 0.5 * 0.325, "{most}");
    }

    #[test]
    fn load_passes_a_corner_only_within_its_margin_of_its_piece() {
        let crease = Crease::within([0.5, 0.0, 0.0], Some([1.0, 0.0, 0.0]), [0.5, 0.0, 0.0], 1.0);
        assert!((crease.box_gap([0.5, 0.0, 3.0], 0.5) - 2.5).abs() < 1e-9);
        let off = (1.5f64 / 2f64.sqrt()) + 0.5;
        assert!((crease.box_gap([1.0 + off, 0.0, off], 0.5) - 1.5).abs() < 1e-9);
        let corner = about(crease, 2.0, [(0, ([0.5, 0.0, 3.0], 1.0)), (1, ([1.0 + off, 0.0, off], 1.0)), (2, ([0.5, 0.0, 9.0], 1.0))].into_iter());
        assert_eq!((&corner.near[..], &corner.close[..]), (&[0, 1][..], &[1][..]));
        let loads = |loaded: Vec<bool>| Loads { loaded, order: Vec::new(), relevant: Vec::new() };
        assert!(!corner.loaded(&loads(vec![true, false, true])) && corner.loaded(&loads(vec![false, true, false])));
    }

    #[test]
    fn a_box_s_gap_from_a_crease_s_piece_is_exact() {
        let mut seed = 12345u64;
        let mut r = || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (seed >> 11) as f64 / (1u64 << 53) as f64 * 2.0 - 1.0
        };
        for _ in 0..300 {
            let at = [3.0 * r(), 3.0 * r(), 3.0 * r()];
            let along = v3::direction([r(), r(), if r() > 0.5 { 0.0 } else { r() }]).unwrap_or([1.0, 0.0, 0.0]);
            let (a, b) = (2.0 * r(), 2.0 * r());
            let c = Crease { at, along, lo: a.min(b), hi: a.max(b) };
            let (ctr, half) = ([r(), r(), r()], 0.1 + r().abs());
            let at_t = |t: f64| {
                let p = v3::add(c.at, v3::scale(c.along, t));
                (0..3).map(|k| ((p[k] - ctr[k]).abs() - half).max(0.0).powi(2)).sum::<f64>().sqrt()
            };
            let sampled = (0..=20000).map(|j| at_t(c.lo + (c.hi - c.lo) * j as f64 / 20000.0)).fold(f64::INFINITY, f64::min);
            let gap = c.box_gap(ctr, half);
            assert!(gap <= sampled + 1e-12 && sampled - gap <= (c.hi - c.lo) / 20000.0 + 1e-12, "{c:?} {ctr:?} {half}: {gap} {sampled}");
        }
        let p = Crease::within([0.0, 0.0, 3.0], None, [0.0; 3], 1.0);
        assert!((p.box_gap([0.0; 3], 0.5) - 2.5).abs() < 1e-12);
        let c = Crease { at: [-5.0, 0.2, 0.3], along: [1.0, 0.0, 0.0], lo: 0.0, hi: 10.0 };
        assert_eq!(c.box_gap([0.0; 3], 0.5), 0.0);
    }

    #[test]
    fn a_strength_not_above_0_or_not_a_number_takes_load_to_pass_and_a_read_not_a_number_is_unbounded() {
        assert!(over(1.0, f64::NAN).is_infinite() && over(1.0, 0.0).is_infinite() && over(0.0, -1.0).is_infinite());
        assert_eq!(over(2.0, 4.0), 0.5);
        assert!(most([1.0, f64::NAN, 2.0].into_iter()).is_infinite());
        assert_eq!(most([1.0, 3.0, 2.0].into_iter()), 3.0);
        assert_eq!(most(std::iter::empty()), 0.0);
        assert!(used(1.0, 0.0, Some(250.0)).is_infinite() && used(1.0, f64::NAN, Some(250.0)).is_infinite() && used(1.0, 250.0, Some(0.0)).is_infinite());
        assert!(used(f64::NAN, 250.0, Some(250.0)).is_infinite());
        assert_eq!(used(2.0, 4.0, Some(1.0)), 2.0);
        assert_eq!(used(2.0, 1.0, Some(4.0)), 2.0);
        assert_eq!(used(2.0, 4.0, None), 0.5);
        assert_eq!(most_share([(1e-12, 1.0), (0.5, 1.0)].into_iter()), 0.5);
        assert_eq!(most_share([(1e-12, 1.0), (1e-12, 1.0)].into_iter()), 0.0);
    }

    #[test]
    fn a_cell_whose_strain_is_not_a_number_carries_load_and_noise_none() {
        assert!(load_share(f64::NAN, 1.0).is_infinite() && load_share(f64::INFINITY, 1.0).is_infinite());
        assert_eq!(load_share(1.6e-14, 1.0), 0.0);
        assert!(load_share(1.2e-5, 1.0) > 0.0);
        assert_eq!(load_share(0.0, 0.0), 0.0);
    }

    fn l_bracket_solve(shape: Arc<Tape>, arm_len: f64, h: f64, judge: f64) -> Solution {
        use crate::{Boundary, Fix, Held, Load, Physics, RegionSel, Setup, solve};
        use ink_core::graph::{BinOp, Graph, Var};
        let mut g = Graph::new();
        let (x, z) = (g.var(Var::X), g.var(Var::Z));
        let (c15, c_tip) = (g.constant(15.0), g.constant(arm_len - 3.0));
        let fix_reg = g.bin(BinOp::Sub, c15, z);
        let load_reg = g.bin(BinOp::Sub, c_tip, x);
        let e_c = g.constant(200_000.0);
        let setup = Setup {
            physics: Physics::Elastic { nu: 0.3 },
            shape: shape.clone(),
            coef: Arc::new(Tape::new(&g, e_c)),
            coef_const: Some(200_000.0),
            nu: None,
            strength: None,
            body: None,
            fixes: vec![Fix {
                boundary: Boundary::Support,
                name: "top".into(),
                region: RegionSel::Field(Arc::new(Tape::new(&g, fix_reg))),
                dofs: [true, true, true],
                value: [Held::Number(0.0), Held::Number(0.0), Held::Number(0.0)],
                film: None,
                normal: false,
                free: vec![],
                rigid: false,
            }],
            loads: vec![Load {
                name: "tip".into(),
                region: RegionSel::Field(Arc::new(Tape::new(&g, load_reg))),
                total: [0.0, 0.0, -50.0],
                total_t: None,
                pressure: None,
                torque: None,
            }],
            lo: [0.0, -4.0, -4.0],
            hi: [arm_len, 4.0, 18.0],
            h,
            pressure_grid: judge,
            tol: 1e-8,
            support_margin: crate::SUPPORT_MARGIN_MM,
            modes: 0,
            density: None,
            transient: None,
            split_as: (h > judge).then_some(judge),
            both_ways: false,
        };
        let ctx = Ctx::new(0.0, Vec::new());
        let mut sol = solve(&setup, &ctx).expect("l-bracket solves");
        let margin = crate::crease_margin(crate::SUPPORT_MARGIN_MM, judge);
        sol.attach(Arc::new(Corners::new(shape, ctx, None, judge, margin)));
        sol
    }

    fn l_bracket(g: &mut graph::Graph, arm_len: f64) -> graph::NodeId {
        use ink_core::graph::{BinOp, Graph, UnOp, Var};
        let (x, y, z) = (g.var(Var::X), g.var(Var::Y), g.var(Var::Z));
        let box_at = |g: &mut Graph, cx: f64, cy: f64, cz: f64, hx: f64, hy: f64, hz: f64| {
            let (cx, cy, cz) = (g.constant(cx), g.constant(cy), g.constant(cz));
            let (hx, hy, hz) = (g.constant(hx), g.constant(hy), g.constant(hz));
            let ox = g.bin(BinOp::Sub, x, cx);
            let oy = g.bin(BinOp::Sub, y, cy);
            let oz = g.bin(BinOp::Sub, z, cz);
            let ax = g.un(UnOp::Abs, ox);
            let ay = g.un(UnOp::Abs, oy);
            let az = g.un(UnOp::Abs, oz);
            let dx = g.bin(BinOp::Sub, ax, hx);
            let dy = g.bin(BinOp::Sub, ay, hy);
            let dz = g.bin(BinOp::Sub, az, hz);
            let dxy = g.bin(BinOp::Max, dx, dy);
            g.bin(BinOp::Max, dxy, dz)
        };
        let arm = box_at(g, 0.5 * arm_len, 0.0, 0.0, 0.5 * arm_len, 4.0, 4.0);
        let upright = box_at(g, 4.0, 0.0, 7.0, 4.0, 4.0, 11.0);
        g.bin(BinOp::Min, arm, upright)
    }

    fn l_bracket_shape(arm_len: f64) -> Arc<Tape> {
        let mut g = graph::Graph::new();
        let root = l_bracket(&mut g, arm_len);
        Arc::new(Tape::new(&g, root))
    }

    fn round_joint_shape(k: f64) -> Arc<Tape> {
        use ink_core::graph::{BinOp, Graph, UnOp, Var};
        let mut g = Graph::new();
        let (x, y, z) = (g.var(Var::X), g.var(Var::Y), g.var(Var::Z));
        let r = g.constant(3.5);
        let y2 = g.bin(BinOp::Mul, y, y);
        let z2 = g.bin(BinOp::Mul, z, z);
        let yz2 = g.bin(BinOp::Add, y2, z2);
        let ryz = g.un(UnOp::Sqrt, yz2);
        let cyl_x_r = g.bin(BinOp::Sub, ryz, r);
        let c10 = g.constant(10.0);
        let ox = g.bin(BinOp::Sub, x, c10);
        let ax = g.un(UnOp::Abs, ox);
        let cyl_x_l = g.bin(BinOp::Sub, ax, c10);
        let cyl_x = g.bin(BinOp::Max, cyl_x_r, cyl_x_l);
        let c8 = g.constant(8.0);
        let dx = g.bin(BinOp::Sub, x, c8);
        let dx2 = g.bin(BinOp::Mul, dx, dx);
        let dxy2 = g.bin(BinOp::Add, dx2, y2);
        let rxy = g.un(UnOp::Sqrt, dxy2);
        let cyl_z_r = g.bin(BinOp::Sub, rxy, r);
        let c9 = g.constant(9.0);
        let oz = g.bin(BinOp::Sub, z, c9);
        let az = g.un(UnOp::Abs, oz);
        let cyl_z_l = g.bin(BinOp::Sub, az, c9);
        let cyl_z = g.bin(BinOp::Max, cyl_z_r, cyl_z_l);
        // Polynomial smooth min: min(a, b) - max(k - |a - b|, 0)^2 / 4k.
        let kc = g.constant(k);
        let zero = g.constant(0.0);
        let inv4k = g.constant(1.0 / (4.0 * k));
        let delta = g.bin(BinOp::Sub, cyl_x, cyl_z);
        let diff = g.un(UnOp::Abs, delta);
        let rem = g.bin(BinOp::Sub, kc, diff);
        let h = g.bin(BinOp::Max, rem, zero);
        let h2 = g.bin(BinOp::Mul, h, h);
        let blend = g.bin(BinOp::Mul, h2, inv4k);
        let joined = g.bin(BinOp::Min, cyl_x, cyl_z);
        let root = g.bin(BinOp::Sub, joined, blend);
        Arc::new(Tape::new(&g, root))
    }

    #[test]
    fn cross_grid_sharing_skips_redundant_surveys_and_agrees_on_sharp_and_round_corners() {
        let judge = 1.0;
        let margin = crate::crease_margin(crate::SUPPORT_MARGIN_MM, judge);
        let cases = [("sharp", l_bracket_shape(20.0), 20.0, true), ("near-miss round", round_joint_shape(1.5), 20.0, false)];
        for (label, shape, arm_len, expect_corner) in cases {
            let s1 = l_bracket_solve(shape.clone(), arm_len, 1.0, judge);
            let s2 = l_bracket_solve(shape.clone(), arm_len, 2.0, judge);
            let s4 = l_bracket_solve(shape.clone(), arm_len, 4.0, judge);

            let mut u1 = s1.clone();
            let mut u2 = s2.clone();
            let mut u4 = s4.clone();
            for u in [&mut u1, &mut u2, &mut u4] {
                u.attach(Arc::new(Corners::new_unshared(shape.clone(), Ctx::new(0.0, Vec::new()), None, judge, margin)));
            }

            let (c1, p1) = (s1.loaded_corner(), s1.max_cell_scalar().expect("s1 stress"));
            let (c2, p2) = (s2.loaded_corner(), s2.max_cell_scalar().expect("s2 stress"));
            let (c4, p4) = (s4.loaded_corner(), s4.max_cell_scalar().expect("s4 stress"));

            assert_eq!(c1.is_some(), expect_corner, "{label} h=1 corner: {c1:?}");
            assert_eq!(c2.is_some(), expect_corner, "{label} h=2 corner: {c2:?}");
            assert_eq!(c4.is_some(), expect_corner, "{label} h=4 corner: {c4:?}");

            let g1 = s1.corners.as_ref().unwrap().geometry(&s1);
            let g2 = s2.corners.as_ref().unwrap().geometry(&s2);
            let g4 = s4.corners.as_ref().unwrap().geometry(&s4);

            assert!(Arc::ptr_eq(&g2.surface, &g4.surface), "{label}: 2 mm and 4 mm grids did not share Surface");
            let calls1 = g1.creased_calls.load(Ordering::Relaxed);
            let calls2 = g2.creased_calls.load(Ordering::Relaxed);
            let calls4 = g4.creased_calls.load(Ordering::Relaxed);
            assert!(calls1 > 0, "{label}: expected h=1 to survey candidates");
            assert_eq!(calls4, 0, "{label}: h=4 should make 0 creased_about calls via shared Surface, made {calls4}");
            if !expect_corner {
                assert!(calls2 < calls1, "{label}: expected h=2 ({calls2}) to reuse h=1 ({calls1}) creased_about results");
            }

            for (h_label, shared_corner, shared_peak, shared_geo, unshared_sol) in [("h=1", c1, p1, g1, &u1), ("h=2", c2, p2, g2, &u2), ("h=4", c4, p4, g4, &u4)] {
                let unshared_corner = unshared_sol.loaded_corner();
                let unshared_peak = unshared_sol.max_cell_scalar().expect("unshared stress");
                let unshared_geo = unshared_sol.corners.as_ref().unwrap().geometry(unshared_sol);

                assert!(!Arc::ptr_eq(&shared_geo.surface, &unshared_geo.surface), "{label} {h_label}: unshared reused shared Surface");
                assert!(unshared_geo.creased.is_none(), "{label} {h_label}: unshared used CreasedCache");
                assert!(unshared_geo.creased_calls.load(Ordering::Relaxed) > 0, "{label} {h_label}: expected unshared to call creased_about directly");

                assert_eq!(
                    shared_corner.map(|p| p.map(f64::to_bits)),
                    unshared_corner.map(|p| p.map(f64::to_bits)),
                    "{label} {h_label} loaded_corner mismatch: {shared_corner:?} vs {unshared_corner:?}"
                );
                assert!(shared_peak.value.is_finite() && shared_peak.value > 0.0, "{label} {h_label} expected finite positive peak, got {}", shared_peak.value);
                assert_eq!(shared_peak.value.to_bits(), unshared_peak.value.to_bits(), "{label} {h_label} peak value mismatch: {} vs {}", shared_peak.value, unshared_peak.value);
                assert_eq!(
                    shared_peak.at.map(f64::to_bits),
                    unshared_peak.at.map(f64::to_bits),
                    "{label} {h_label} peak location mismatch: {:?} vs {:?}",
                    shared_peak.at,
                    unshared_peak.at
                );

                let sf_all = shared_geo.found.lock().expect("shared corners");
                let uf_all = unshared_geo.found.lock().expect("unshared corners");
                assert_eq!(sf_all.len(), uf_all.len(), "{label} {h_label} candidate count mismatch");
                for (c, (s_slot, u_slot)) in sf_all.iter().zip(uf_all.iter()).enumerate() {
                    match (s_slot, u_slot) {
                        (None, None) => {}
                        (Some(None), Some(None)) => {}
                        (Some(Some(sf)), Some(Some(uf))) => {
                            assert_eq!(sf.crease.at.map(f64::to_bits), uf.crease.at.map(f64::to_bits), "{label} {h_label} cand {c} at");
                            assert_eq!(sf.crease.along.map(f64::to_bits), uf.crease.along.map(f64::to_bits), "{label} {h_label} cand {c} along");
                            assert_eq!((sf.crease.lo.to_bits(), sf.crease.hi.to_bits()), (uf.crease.lo.to_bits(), uf.crease.hi.to_bits()), "{label} {h_label} cand {c} bounds");
                            assert_eq!(&sf.near[..], &uf.near[..], "{label} {h_label} cand {c} near");
                            assert_eq!(&sf.close[..], &uf.close[..], "{label} {h_label} cand {c} close");
                        }
                        (a, b) => panic!("{label} {h_label} cand {c} mismatch: shared={} unshared={}", a.is_some(), b.is_some()),
                    }
                }
            }
        }
    }

    #[test]
    fn shared_surface_does_not_leak_surveyed_corners_into_another_solve_s_mask() {
        let judge = 1.0;
        let arm_len = 22.0;
        let shape = l_bracket_shape(arm_len);
        let s2 = l_bracket_solve(shape.clone(), arm_len, 2.0, judge);
        let s4 = l_bracket_solve(shape.clone(), arm_len, 4.0, judge);

        assert!(s2.loaded_corner().is_some(), "2 mm grid finds sharp corner");
        let g2 = s2.corners.as_ref().unwrap().geometry(&s2);
        let g4 = s4.corners.as_ref().unwrap().geometry(&s4);
        assert!(Arc::ptr_eq(&g2.surface, &g4.surface), "2 mm and 4 mm grids share Surface");

        assert!(g4.found.lock().expect("corners").iter().all(Option::is_none));
        assert!(!s4.left.0.lock().expect("left out").mask.any());

        let peak_shared = s4.max_cell_scalar().expect("s4 peak");
        let mut s4_fresh = s4.clone();
        let margin = crate::crease_margin(crate::SUPPORT_MARGIN_MM, judge);
        s4_fresh.attach(Arc::new(Corners::new_unshared(shape, Ctx::new(0.0, Vec::new()), None, judge, margin)));
        let peak_fresh = s4_fresh.max_cell_scalar().expect("s4 fresh peak");
        let g4_fresh = s4_fresh.corners.as_ref().unwrap().geometry(&s4_fresh);
        assert!(!Arc::ptr_eq(&g4.surface, &g4_fresh.surface));
        assert!(g4_fresh.creased.is_none());
        assert!(g4_fresh.creased_calls.load(Ordering::Relaxed) > 0);
        assert_eq!(peak_shared.value.to_bits(), peak_fresh.value.to_bits());
        assert_eq!(peak_shared.at.map(f64::to_bits), peak_fresh.at.map(f64::to_bits));
    }

    #[test]
    fn nonnegative_exterior_zero_step_does_not_hide_sharp_corner() {
        use ink_core::graph::{BinOp, Graph, Var};
        let mut g = Graph::new();
        let bracket = l_bracket(&mut g, 20.0);
        let (x, z) = (g.var(Var::X), g.var(Var::Z));
        let c82 = g.constant(8.2);
        let c42 = g.constant(4.2);
        let c0 = g.constant(0.0);
        let c01 = g.constant(0.1);
        let sx = g.bin(BinOp::Sub, c82, x);
        let sz = g.bin(BinOp::Sub, c42, z);
        let cond = g.bin(BinOp::Max, sx, sz);
        let ghost = g.select(cond, c0, c01);
        let root = g.bin(BinOp::Min, bracket, ghost);
        let shape = Arc::new(Tape::new(&g, root));
        let ctx = Ctx::new(0.0, Vec::new());
        assert!(creased_about(&shape, &ctx, [8.0, 0.0, 4.0], 1.5, 0.125), "zero-only exterior step hid the sharp corner at (8, 0, 4)");
    }

    fn radius_of(f: impl Fn(&mut graph::Graph, graph::NodeId, graph::NodeId) -> graph::NodeId, p: V3) -> Option<f64> {
        let mut g = graph::Graph::new();
        let (x, y) = (g.var(graph::Var::X), g.var(graph::Var::Y));
        let root = f(&mut g, x, y);
        let ctx = Ctx::new(0.0, Vec::new());
        surface_radius(&Arc::new(Tape::new(&g, root)), &ctx, p, 1.5, 0.125).map(|r| r.1)
    }

    fn bore(g: &mut graph::Graph, x: graph::NodeId, y: graph::NodeId, c: [f64; 2], r: f64) -> graph::NodeId {
        let (cx, cy) = (g.constant(c[0]), g.constant(c[1]));
        let (dx, dy) = (g.sub(x, cx), g.sub(y, cy));
        let (dx2, dy2) = (g.un(graph::UnOp::Square, dx), g.un(graph::UnOp::Square, dy));
        let d2 = g.add(dx2, dy2);
        let d = g.un(graph::UnOp::Sqrt, d2);
        let rr = g.constant(r);
        g.sub(rr, d)
    }

    #[test]
    fn a_surface_reads_its_zero_set_s_radius_whatever_its_field() {
        let plain = radius_of(|g, x, y| bore(g, x, y, [0.0, 0.0], 1.0), [0.0, 1.0, 0.0]);
        let damped = radius_of(
            |g, x, y| {
                let f = bore(g, x, y, [0.0, 0.0], 1.0);
                let (one, k) = (g.constant(1.0), g.constant(1e6));
                let f2 = g.un(graph::UnOp::Square, f);
                let kf2 = g.mul(k, f2);
                let den = g.add(one, kf2);
                g.bin(graph::BinOp::Div, f, den)
            },
            [0.0, 1.0, 0.0],
        );
        let cubed = radius_of(
            |g, x, y| {
                let f = bore(g, x, y, [0.0, 0.0], 1.0);
                let f2 = g.mul(f, f);
                g.mul(f2, f)
            },
            [0.0, 1.0, 0.0],
        );
        for r in [plain, damped, cubed] {
            assert!(r.is_some_and(|r| (r - 1.0).abs() < 0.03), "{plain:?} {damped:?} {cubed:?}");
        }
    }

    #[test]
    fn a_crease_turning_its_normal_over_a_thousandth_of_a_radian_reads_no_radius() {
        let read = |a: f64| {
            radius_of(
                |g, x, y| {
                    let k = g.constant(a);
                    let ax = g.mul(k, x);
                    let tilted = g.sub(y, ax);
                    g.min(y, tilted)
                },
                [0.0, 0.0, 0.0],
            )
        };
        for a in [1.0, 0.1, 0.01, 0.002] {
            assert!(read(a).is_some_and(|r| r == 0.0), "{a}: {:?}", read(a));
        }
        assert!(read(0.0005).is_some_and(|r| r > 1.45), "{:?}", read(0.0005));
    }

    fn plane(g: &mut graph::Graph, n: V3, o: f64) -> graph::NodeId {
        let v = [graph::Var::X, graph::Var::Y, graph::Var::Z].map(|v| g.var(v));
        let mut s = g.constant(-o);
        for a in 0..3 {
            let k = g.constant(n[a]);
            let t = g.mul(k, v[a]);
            s = g.add(s, t);
        }
        s
    }

    fn rounded_corner(up: V3, along: V3, round: f64, step: Option<f64>, field: usize) -> Arc<Tape> {
        let mut g = graph::Graph::new();
        let (floor, wall) = (plane(&mut g, up, 0.0), plane(&mut g, v3::scale(along, -1.0), 0.0));
        let mut f = g.min(floor, wall);
        if round > 0.0 {
            let k = round / 0.85;
            let (d, kk, zero, q) = (g.sub(floor, wall), g.constant(k), g.constant(0.0), g.constant(0.25 / k));
            let ad = g.un(graph::UnOp::Abs, d);
            let t = g.sub(kk, ad);
            let h = g.max(t, zero);
            let h2 = g.un(graph::UnOp::Square, h);
            let e = g.mul(h2, q);
            f = g.sub(f, e);
        }
        if let Some(back) = step {
            let second = plane(&mut g, along, -back);
            f = g.min(f, second);
        }
        let root = written_as(&mut g, f, field);
        Arc::new(Tape::new(&g, root))
    }

    /// `f` itself, 1000 times it, or its cube: one zero set.
    fn written_as(g: &mut graph::Graph, f: graph::NodeId, field: usize) -> graph::NodeId {
        match field {
            0 => f,
            1 => {
                let k = g.constant(1000.0);
                g.mul(k, f)
            }
            _ => {
                let f2 = g.mul(f, f);
                g.mul(f2, f)
            }
        }
    }

    fn round_over_floor(round: f64, b: f64) -> f64 {
        let k = round / 0.85;
        if b < k { k + b - 2.0 * (k * b).sqrt() } else { 0.0 }
    }

    #[test]
    fn a_sharp_corner_beside_a_round_is_found_from_the_round_and_the_round_alone_is_none() {
        let ctx = Ctx::new(0.0, Vec::new());
        let tilted = v3::unit([0.3, 1.0, 0.2]);
        for (up, along) in [([0.0, 1.0, 0.0], [1.0, 0.0, 0.0]), (tilted, v3::unit(v3::cross(tilted, [0.1, 0.2, 1.0])))] {
            let across = v3::cross(up, along);
            for (cell, round, gap, field) in
                [1.0, 0.37].into_iter().flat_map(|c| [1.0, 1.5, 2.5].into_iter().flat_map(move |r| [0.5, 1.0].into_iter().flat_map(move |g| (0..3).map(move |f| (c, r, g, f)))))
            {
                let back = round * cell / 0.85 + gap * cell;
                let (beside, alone) = (rounded_corner(up, along, round * cell, Some(back), field), rounded_corner(up, along, round * cell, None, field));
                for (from, off) in [0.2, 0.6, 1.0].into_iter().flat_map(|t| [[0.0, 0.0, 0.0], [0.033, 0.021, -0.19], [-0.069, 0.039, 0.31]].map(|o| (t, o))) {
                    let b = back - from * cell;
                    let on = v3::add(v3::scale(along, -b), v3::scale(up, round_over_floor(round * cell, b)));
                    let p = (0..3).fold(on, |p, a| v3::add(p, v3::scale([along, up, across][a], off[a] * cell)));
                    let said = format!("a round of {round} cells, the corner {gap} past it, on {cell} mm cells, field {field}, from {from} cells off by {off:?}");
                    assert!(creased_about(&beside, &ctx, p, 1.5 * cell, cell / 8.0), "not found: {said}");
                    assert!(!creased_about(&alone, &ctx, p, 1.5 * cell, cell / 8.0), "the round alone: {said}");
                }
            }
        }
    }

    #[test]
    fn a_crease_where_walls_two_cells_thick_meet_is_found() {
        let ctx = Ctx::new(0.0, Vec::new());
        let tilted = v3::unit([0.3, 1.0, 0.2]);
        for (up, along) in [([0.0, 1.0, 0.0], [1.0, 0.0, 0.0]), (tilted, v3::unit(v3::cross(tilted, [0.1, 0.2, 1.0])))] {
            for (cell, thick) in [(1.0, 2.0), (1.0, 3.0), (0.37, 2.0)] {
                let mut g = graph::Graph::new();
                let t = thick * cell;
                let (top, under) = (plane(&mut g, up, 0.0), plane(&mut g, v3::scale(up, -1.0), t));
                let (face, back) = (plane(&mut g, v3::scale(along, -1.0), 0.0), plane(&mut g, along, t));
                let (floor, wall) = (g.max(top, under), g.max(face, back));
                let wall = g.max(wall, under);
                let root = g.min(floor, wall);
                let shape = Arc::new(Tape::new(&g, root));
                for from in [0.2, 0.6, 1.0] {
                    for (on, side) in [(v3::scale(along, -from * cell), "floor"), (v3::scale(up, from * cell), "wall")] {
                        assert!(creased_about(&shape, &ctx, on, 1.5 * cell, cell / 8.0), "{thick} cells thick on {cell} mm cells, from the {side} {from} cells off");
                    }
                }
            }
        }
    }

    #[test]
    fn heights_asked_together_from_their_lines_middles_are_each_line_s_own_read_whole() {
        let alone = |s: &Survey, (q, nrm, u, r): (V3, V3, V3, f64)| -> f64 {
            let pts: Vec<V3> = (-16..=16).map(|k| v3::add(v3::add(q, v3::scale(u, r)), v3::scale(nrm, 8.0 * r * k as f64 / 16.0))).collect();
            let sg = s.inside(&pts);
            let Some(k) = (0..16).map(|k| if sg[16] { 16 + k } else { 15 - k }).find(|&k| sg[k] != sg[k + 1]) else { return if sg[16] { 8.0 * r } else { -8.0 * r } };
            let (mut a, mut b) = (pts[k], pts[k + 1]);
            for _ in 0..24 {
                let m = v3::scale(v3::add(a, b), 0.5);
                if s.inside(&[m])[0] == sg[k] { a = m } else { b = m }
            }
            v3::dot(v3::sub(v3::scale(v3::add(a, b), 0.5), q), nrm)
        };
        let ctx = Ctx::new(0.0, Vec::new());
        let (mut middle, mut off, mut rising, mut falling) = (0, 0, 0, 0);
        for (depth, field) in [(0.7, 0), (0.7, 2), (9.0, 0), (0.2, 1)] {
            let mut g = graph::Graph::new();
            let (floor, left, right, bottom) =
                (plane(&mut g, [0.0, 1.0, 0.0], 0.0), plane(&mut g, [1.0, 0.0, 0.0], 0.5), plane(&mut g, [-1.0, 0.0, 0.0], 0.5), plane(&mut g, [0.0, -1.0, 0.0], depth));
            let sides = g.max(left, right);
            let groove = g.max(sides, bottom);
            let cut = g.un(graph::UnOp::Neg, groove);
            let f = g.max(floor, cut);
            let root = written_as(&mut g, f, field);
            let s = Survey::about(&Arc::new(Tape::new(&g, root)), &ctx, [0.0; 3], 1.5, 0.125);
            let up = [0.0, 1.0, 0.0];
            let lines: Vec<(V3, V3, V3, f64)> = [[-0.8, 0.0, 0.1], [-0.56, 0.0, 0.0], [-0.3, -depth, 0.2], [0.1, -depth, 0.0]]
                .into_iter()
                .flat_map(|q| {
                    (0..8).map(move |k| std::f64::consts::PI * k as f64 / 4.0).flat_map(move |th| [0.09, 0.28, 0.5625].map(move |r| (q, up, [th.cos(), 0.0, th.sin()], r)))
                })
                .collect();
            let together = s.heights(&lines);
            for (&l, h) in lines.iter().zip(together) {
                assert_eq!(h.to_bits(), alone(&s, l).to_bits(), "depth {depth}, field {field}, {l:?}: {h} for {}", alone(&s, l));
                match h {
                    h if h == 8.0 * l.3 => rising += 1,
                    h if h == -8.0 * l.3 => falling += 1,
                    h if h.abs() < l.3 / 2.0 => middle += 1,
                    _ => off += 1,
                }
            }
        }
        assert!(middle > 20 && off > 20 && rising > 2 && falling > 2, "{middle} {off} {rising} {falling}");
    }

    #[test]
    fn a_survey_reading_only_its_most_bent_points_in_full_finds_what_reading_all_does() {
        let ctx = Ctx::new(0.0, Vec::new());
        let tilted = v3::unit([0.3, 1.0, 0.2]);
        let mut shapes: Vec<(Arc<Tape>, V3, f64)> = vec![(l_bracket_shape(20.0), [8.0, 0.0, 4.0], 1.0), (round_joint_shape(1.5), [8.0, 0.0, 4.0], 1.0)];
        for (up, along) in [([0.0, 1.0, 0.0], [1.0, 0.0, 0.0]), (tilted, v3::unit(v3::cross(tilted, [0.1, 0.2, 1.0])))] {
            for (round, step, field) in [(0.0, None, 0), (1.5, None, 1), (1.0, Some(1.7), 2), (0.5, Some(1.2), 0)] {
                shapes.push((rounded_corner(up, along, round, step, field), v3::scale(v3::add(up, v3::scale(along, -1.0)), 0.2), 1.0));
            }
        }
        let (mut points, mut cut, mut far, mut within_reach) = (0, 0, 0, 0);
        for (shape, near, cell) in shapes {
            for off in [[0.0, 0.0, 0.0], [0.4, -0.3, 0.2], [-0.7, 0.5, -0.1], [0.1, 0.9, 0.6]] {
                let p = v3::add(near, v3::scale(off, cell));
                let (reach, step) = (1.5 * cell, cell / 8.0);
                let s = Survey::about(&shape, &ctx, p, reach, step);
                for sloped_only in [true, false] {
                    let (most, whole) = (s.bending_most(p, reach, sloped_only), s.bending(p, reach, sloped_only, usize::MAX));
                    let bits = |b: &Bent| (b.at.map(f64::to_bits), b.normal.map(|n| n.map(f64::to_bits)), b.bend.to_bits(), b.along.map(f64::to_bits));
                    assert_eq!(most.iter().map(bits).collect::<Vec<_>>(), whole.iter().map(bits).collect::<Vec<_>>(), "{p:?}, sloped only {sloped_only}");
                    let sloped: Vec<(V3, V3)> = most.iter().filter_map(|b| b.normal.map(|n| (b.at, n))).collect();
                    points += sloped.len();
                }
                let (found, normals) = s.surface_near(p, reach);
                let ends: Vec<(V3, V3, bool)> = (0..64)
                    .map(|j| {
                        let a = v3::add(p, v3::scale([(j % 4) as f64 - 1.5, (j / 4 % 4) as f64 - 1.5, (j / 16) as f64 - 1.5], 0.8 * reach));
                        let b = v3::add(a, [0.0, -0.3 * reach, 0.1 * reach]);
                        (a, b, s.inside(&[a])[0])
                    })
                    .collect();
                let mut whole = ends.clone();
                let all: Vec<usize> = (0..whole.len()).collect();
                for _ in 0..BISECTIONS {
                    s.halve(&mut whole, &all);
                }
                let whole: Vec<V3> = whole.iter().map(midpoint).filter(|&q| v3::norm(v3::sub(q, p)) <= reach).collect();
                (far, within_reach) = (far + ends.len() - whole.len(), within_reach + whole.len());
                let within = s.cross_within(ends, p, reach);
                assert_eq!(within.iter().map(|q| q.map(f64::to_bits)).collect::<Vec<_>>(), whole.iter().map(|q| q.map(f64::to_bits)).collect::<Vec<_>>(), "{p:?}");
                let sloped: Vec<(V3, V3)> = found.iter().zip(&normals).filter_map(|(&q, n)| n.map(|n| (q, n))).collect();
                cut += s.concave_most(&sloped, s.d, 8, MOST, 0).iter().filter(|b| b.is_none()).count();
            }
        }
        assert!(points > 100 && cut > 100 && far > 100 && within_reach > 100, "{points} read, {cut} cut short, {far} crossings out of reach, {within_reach} in");
    }

    #[test]
    fn the_tightest_concave_surface_within_reach_is_found() {
        let r = radius_of(
            |g, x, y| {
                let b = bore(g, x, y, [1.0, -0.9], 0.6);
                g.max(y, b)
            },
            [0.0, 0.0, 0.0],
        );
        assert!(r.is_some_and(|r| (r - 0.6).abs() < 0.03), "{r:?}");
    }
}
