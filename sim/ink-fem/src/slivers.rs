//! Material thinner than a cell's sample spacing that the samples miss, and what it joins.

use crate::cells::{K, cell_box};
use crate::eval::{Ctx, eval_interval, eval_points};
use crate::occupancy::{Cov, WHOLE, occupied_spread, read_offset, region_faces_from_tangent, tangent_near, unit_normal, unit_plane};
use crate::tape::{BOTH, FIRST, Op, SECOND, Tape};
use ink_core::graph::{BinOp, UnOp};
use ink_core::{V3, eval, interval, v3};
use std::cell::{Cell, OnceCell, RefCell};
use std::collections::{BTreeMap, HashMap, HashSet};
use std::rc::Rc;
use std::sync::{Arc, Mutex};

/// A hard-union branch bounded by two levels of the same field less than a sample apart.
/// The reconstruction can miss both faces of such a branch, even inside a seen sample.
pub(crate) struct ThinBranch {
    shape: Arc<Tape>,
    path: Arc<BranchPath>,
    affine: bool,
    min_thickness: f64,
    terms: Vec<(usize, f64, f64)>,
    reads: Vec<usize>,
}

// Branches share the selections above them, including surrounding clips.
struct BranchPath {
    at: usize,
    take: u8,
    parent: Option<Arc<Self>>,
}

impl ThinBranch {
    pub(crate) fn in_union(shape: &Arc<Tape>, ctx: &Ctx, bounds: [interval::I; 3], step: f64) -> Vec<Self> {
        let mut pending = vec![(shape.len() - 1, None::<Arc<BranchPath>>)];
        let mut branches = Vec::new();
        let mut explored = HashSet::new();
        let mut uses = Vec::new();
        while let Some((i, path)) = pending.pop() {
            let last_union = path.as_ref().filter(|p| p.take != BOTH).map(|p| (p.at, p.take));
            if !explored.insert((i, last_union)) {
                continue;
            }
            let ins = shape.ssa[i];
            let (a, b) = (ins.a as usize, ins.b as usize);
            let select = |take| Some(Arc::new(BranchPath { at: i, take, parent: path.clone() }));
            match ins.op {
                Op::Tag(_) | Op::Lipschitz | Op::Real => pending.push((a, path)),
                Op::Bin(BinOp::Min) => {
                    // Narrowing an SSA instruction changes all its uses. Only remove
                    // alternatives where that changes the union along this one path.
                    if uses.is_empty() {
                        uses.resize(shape.len(), 0u8);
                        uses[shape.len() - 1] = 1;
                        for (j, ins) in shape.ssa.iter().enumerate().rev() {
                            let (args, n) = ins.args();
                            for &k in &args[..n] {
                                uses[k as usize] = (uses[k as usize] + uses[j]).min(2);
                            }
                        }
                    }
                    if uses[i] != 1 {
                        continue;
                    }
                    pending.extend([(a, select(FIRST)), (b, select(SECOND))]);
                }
                // Study bounds clip the shape with a surrounding intersection.
                Op::Bin(BinOp::Max | BinOp::Emax) if last_union.is_none() => {
                    let clip = select(BOTH);
                    pending.extend([(a, clip.clone()), (b, clip)]);
                }
                _ if last_union.is_some() => branches.extend(path.map(|p| (i, p))),
                _ => {}
            }
        }
        branches
            .into_iter()
            .filter_map(|(i, path)| {
                let branch = shape.kept_cone(i);
                let terms = Self::terms(&branch);
                if !terms.windows(2).any(|t| t[0].0 == t[1].0) {
                    return None;
                }
                let bounds = eval::eval_interval_grad_every(&branch, ctx, bounds);
                let min_thickness = terms
                    .windows(2)
                    .filter_map(|t| {
                        let [(i, a, upper), (j, b, lower)] = t else { unreachable!() };
                        let width = -upper - lower;
                        if i != j || a == b || !(width > 0.0) {
                            return None;
                        }
                        // The field can change fastest along a diagonal, or have a
                        // derivative interval containing zero despite a steep face.
                        let rate = interval::norm(bounds[*i].d.map(|d| if d.lo.is_finite() && d.hi.is_finite() { d.lo.abs().max(d.hi.abs()) } else { f64::INFINITY }));
                        Some(if rate.is_finite() { (width.next_down() / rate).next_down().max(0.0) } else { 0.0 })
                    })
                    .fold(f64::INFINITY, f64::min);
                if min_thickness > step {
                    return None;
                }
                let mut reads: Vec<_> = terms.iter().map(|t| t.0).collect();
                reads.dedup();
                let affine = reads.iter().all(|&i| bounds[i].l.is_finite() && bounds[i].d.iter().all(|d| d.lo == d.hi && d.lo.is_finite()));
                Some(Self { shape: branch, path, affine, min_thickness, terms, reads })
            })
            .collect()
    }

    /// Each term is `sign * field + offset < 0`. Inside a box primitive, emax is
    /// negative exactly when all its arguments are negative.
    fn terms(tape: &Tape) -> Vec<(usize, f64, f64)> {
        let constant = |i: usize| match tape.ssa[i].op {
            Op::Const(c) => Some(c),
            _ => None,
        };
        let mut pending = vec![[f64::NEG_INFINITY; 2]; tape.len()];
        pending[tape.len() - 1][1] = 0.0;
        let mut terms = Vec::new();
        for i in (0..tape.len()).rev() {
            let ins = tape.ssa[i];
            let (a, b) = (ins.a as usize, ins.b as usize);
            for up in [0, 1] {
                let offset = pending[i][up];
                if offset == f64::NEG_INFINITY {
                    continue;
                }
                let sign = if up == 1 { 1.0 } else { -1.0 };
                // When several constraints read a shared term, keep the strongest.
                let mut add = |j: usize, dir: usize, v: f64| pending[j][dir] = pending[j][dir].max(v);
                match ins.op {
                    Op::Tag(_) | Op::Lipschitz | Op::Real => add(a, up, offset),
                    Op::Bin(BinOp::Mul) if offset == 0.0 && constant(a).is_some_and(|c| c > 0.0) => add(b, up, offset),
                    Op::Bin(BinOp::Mul) if offset == 0.0 && constant(b).is_some_and(|c| c > 0.0) => add(a, up, offset),
                    Op::Bin(BinOp::Max | BinOp::Emax) if up == 1 && (matches!(ins.op, Op::Bin(BinOp::Max)) || offset >= 0.0) => {
                        add(a, up, offset);
                        add(b, up, offset);
                    }
                    Op::Un(UnOp::Abs) if up == 1 => {
                        add(a, 0, offset);
                        add(a, 1, offset);
                    }
                    Op::Un(UnOp::Neg) => add(a, 1 - up, offset),
                    Op::Bin(BinOp::Sub) if constant(b).is_some() => add(a, up, offset - sign * constant(b).unwrap()),
                    Op::Bin(BinOp::Sub) if constant(a).is_some() => add(b, 1 - up, offset + sign * constant(a).unwrap()),
                    Op::Bin(BinOp::Add) if constant(b).is_some() => add(a, up, offset + sign * constant(b).unwrap()),
                    Op::Bin(BinOp::Add) if constant(a).is_some() => add(b, up, offset + sign * constant(a).unwrap()),
                    _ => terms.push((i, sign, offset)),
                }
            }
        }
        terms.reverse();
        terms
    }

    pub(crate) fn missed_in(branches: &[Self], source: &Arc<Tape>, shape: &Tape, ctx: &Ctx, ctr: V3, size: f64, pts: &[V3], xis: &[V3], occ: &[(f64, V3, Cov)]) -> Option<V3> {
        if branches.is_empty() || occ.iter().all(|o| o.0 == 1.0) {
            return None;
        }
        let cell = cell_box(ctr, size);
        let choices = OnceCell::new();
        branches.iter().find_map(|branch| branch.missed(source, shape, ctx, cell, &choices, size, pts, xis, occ))
    }

    fn missed(
        &self,
        source: &Arc<Tape>,
        shape: &Tape,
        ctx: &Ctx,
        cell: [interval::I; 3],
        choices: &OnceCell<Vec<u8>>,
        size: f64,
        pts: &[V3],
        xis: &[V3],
        occ: &[(f64, V3, Cov)],
    ) -> Option<V3> {
        use crate::{hold::within, surface::half_spaces};

        let step = size / K as f64;
        if self.min_thickness > step || eval_interval(&self.shape, ctx, cell, None).lo >= 0.0 {
            return None;
        }
        let sibling = if self.path.take == FIRST { SECOND } else { FIRST };
        let path = || std::iter::successors(Some(self.path.as_ref()), |p| p.parent.as_deref());
        let clipped = path().any(|p| p.take == BOTH);
        let local = |only| {
            let mut picks = choices
                .get_or_init(|| {
                    let mut picks = vec![BOTH; source.len()];
                    eval_interval(source, ctx, cell, Some(&mut picks));
                    picks
                })
                .clone();
            // Allow affected ancestors to choose again after removing the branch.
            // Picks in unaffected subexpressions still hold throughout the cell.
            for p in path() {
                picks[p.at] = if only { p.take } else { BOTH };
            }
            if !only {
                picks[self.path.at] = sibling;
            }
            let tape = source.narrowed(&picks);
            picks.resize(tape.len(), BOTH);
            picks.fill(BOTH);
            let range = eval_interval(&tape, ctx, cell, Some(&mut picks));
            (range, tape.narrowed(&picks))
        };
        let (rest, without) = local(false);
        if rest.hi <= 0.0 {
            return None;
        }
        let candidates: Vec<_> = pts
            .iter()
            .enumerate()
            .filter_map(|(i, &mid)| {
                if occ[i].0 == 1.0 {
                    return None;
                }
                let sample = cell_box(mid, step);
                if eval_interval(&self.shape, ctx, sample, None).lo >= 0.0 {
                    return None;
                }
                let range = if rest.lo > 0.0 { rest } else { eval_interval(&without, ctx, sample, None) };
                let air = range.lo > 0.0;
                (range.hi > 0.0 && (!air || self.affine || occ[i].0 == 0.0)).then_some((i, sample, air))
            })
            .collect();
        if candidates.is_empty() {
            return None;
        }
        let centres: Vec<_> = candidates.iter().map(|&(i, ..)| pts[i]).collect();
        let grads = eval::eval_grads_at(&self.shape, ctx, &centres, &self.reads);
        let only = OnceCell::new();
        let full_rest = OnceCell::new();
        let cube = step.powi(3);
        for (k, (i, sample, air)) in candidates.into_iter().enumerate() {
            let mid = pts[i];
            let planes: Vec<_> = self
                .terms
                .iter()
                .map(|&(j, sign, offset)| {
                    let mut g = grads[self.reads.binary_search(&j).unwrap()][k].map(|v| sign * v);
                    g[0] += offset;
                    g
                })
                .collect();
            let across = || {
                planes.windows(2).zip(self.terms.windows(2)).filter(|(_, terms)| terms[0].0 == terms[1].0).filter_map(|(faces, _)| {
                    let (n, a) = unit_plane(&faces[0])?;
                    let (_, b) = unit_plane(&faces[1])?;
                    let width = a + b;
                    (width > 0.0 && width <= step * (1.0 + 1e-12)).then_some((width, n, a, b))
                })
            };
            let exact = OnceCell::new();
            let exact = || exact.get_or_init(|| half_spaces(&only.get_or_init(|| local(true)).1, ctx, mid, sample));
            let witness_planes = if clipped && self.affine { exact().as_deref().unwrap_or(&planes) } else { &planes };
            let (volume, first, _) = within(witness_planes, step);
            if volume <= 0.0 {
                continue;
            }
            if air && occ[i].0 > 0.0 && occ[i].0 + WHOLE >= volume / cube {
                continue;
            }
            let centroid = |v: f64, first: V3| v3::add(mid, first.map(|x| x / v));
            let exclusive =
                |p: V3| sample.iter().zip(p).all(|(b, x)| b.lo < x && x < b.hi) && eval::eval_point(shape, ctx, p) < 0.0 && (air || eval::eval_point(&without, ctx, p) > 0.0);
            let mut p = centroid(volume, first);
            let faces = OnceCell::new();
            let other = || faces.get_or_init(|| half_spaces(&without, ctx, mid, sample)).as_deref();
            if !exclusive(p) {
                if air {
                    continue;
                }
                // The exterior of a convex body is the union of the exteriors of
                // its faces. Try each clipped portion, then verify the real field.
                let tangent;
                let faces = if let Some(other) = other() {
                    other
                } else {
                    let mut g = eval::eval_grads(&without, ctx, &[p])[0];
                    g[0] += v3::dot([g[1], g[2], g[3]], v3::sub(mid, p));
                    tangent = [g];
                    &tangent
                };
                let mut outside = witness_planes.to_vec();
                let Some(on) = faces.iter().find_map(|g| {
                    outside.push(g.map(|v| -v));
                    let (volume, first, _) = within(&outside, step);
                    outside.pop();
                    (volume > 0.0).then(|| centroid(volume, first)).filter(|&p| exclusive(p))
                }) else {
                    continue;
                };
                p = on;
            }
            // A skin can change a section even when it joins only one face.
            // A sheet attached along its edge is instead judged by what the
            // sliver walk finds it joins. Look through the thickness for the
            // rest of the part, which can start in the next sample.
            let crosses_into_rest = |q: V3| {
                let rest = if cell.iter().zip(q).all(|(b, x)| b.lo <= x && x <= b.hi) {
                    &without
                } else {
                    full_rest.get_or_init(|| {
                        let mut picks = vec![BOTH; source.len()];
                        picks[self.path.at] = sibling;
                        source.narrowed(&picks)
                    })
                };
                eval::eval_point(rest, ctx, q) < 0.0
            };
            let across_rest = || {
                let thickness = across().map(|(width, ..)| width).fold(f64::INFINITY, f64::min);
                if !thickness.is_finite() {
                    return false;
                }
                let eps = (1e-3 * thickness).max(1e-9 * step);
                let shift = |planes: &[[f64; 4]], v: V3| -> Vec<[f64; 4]> { planes.iter().map(|g| [g[0] - v3::dot([g[1], g[2], g[3]], v), g[1], g[2], g[3]]).collect() };
                // A narrow strip can have two through-thickness directions. Step just past
                // each thin face from p so flush seams are crossed without overshooting thin
                // walls, bevels, or clips; if p sits in an overhanging part, also shift the
                // exposed branch polyhedron by ±eps across any face of `other` facing `normal`.
                across().filter(|&(width, ..)| 0.5 * width <= thickness * (1.0 + 1e-9)).any(|(_, normal, a, b)| {
                    let s = v3::dot(normal, v3::sub(p, mid));
                    if [a - s + eps, -(b + s + eps)].into_iter().any(|d| crosses_into_rest(v3::add(p, v3::scale(normal, d)))) {
                        return true;
                    }
                    let Some(other) = other() else { return false };
                    other.iter().any(|g| {
                        if unit_normal(g).is_none_or(|ng| v3::dot(ng, normal).abs() <= 0.5) {
                            return false;
                        }
                        let mut exposed = witness_planes.to_vec();
                        exposed.push(g.map(|v| -v));
                        if within(&exposed, step).0 <= 0.0 {
                            return false;
                        }
                        [eps, -eps].into_iter().any(|d| {
                            let mut probe = shift(&exposed, v3::scale(normal, d));
                            probe.extend_from_slice(other);
                            let (v, first, _) = within(&probe, step + 4.0 * eps);
                            v > 0.0 && crosses_into_rest(centroid(v, first))
                        })
                    })
                })
            };
            // An occupied sample proved to have only branch material also
            // admits a direct volume comparison. For curved branches the local
            // tangent is only a witness search, not an attachment classifier.
            if self.affine && !(air && occ[i].0 > 0.0 || across_rest()) {
                continue;
            }
            // Reread only samples with an exclusive point of real material.
            // Equal moments mean the branch contributed nothing to reconstruction.
            let bare = if air { (0.0, xis[i], [0.0; 6]) } else { occupied_spread(&without, ctx, &[mid], &[xis[i]], size)[0] };
            if occ[i] == bare {
                return Some(p);
            }
            if !self.affine || occ[i].0 + WHOLE >= bare.0 + volume / cube {
                continue;
            }
            // For planar geometry measure partial loss, too. Clip away overlap
            // and credit at most what the reconstruction already reads without it.
            let Some(planes) = exact() else { continue };
            let volume = within(planes, step).0;
            let (remainder, gain) = if air {
                (0.0, volume / cube)
            } else {
                let Some(other) = other() else { continue };
                let remainder = within(other, step).0 / cube;
                let overlap: Vec<_> = planes.iter().chain(other).copied().collect();
                (remainder.min(bare.0), (volume - within(&overlap, step).0) / cube)
            };
            if occ[i].0 + WHOLE < remainder + gain {
                return Some(p);
            }
        }
        None
    }
}

pub(crate) struct Lattice<'a> {
    pub o: V3,
    pub s: f64,
    pub cell: &'a (dyn Fn([i64; 3]) -> u64 + Sync),
    pub shape: &'a Arc<Tape>,
    pub planes: Planes,
}

impl Lattice<'_> {
    fn centre(&self, k: [i64; 3]) -> V3 {
        std::array::from_fn(|a| self.o[a] + (k[a] as f64 + 0.5) * self.s)
    }
}

#[derive(Clone, Copy)]
struct SampleTangent {
    plane: [f64; 4],
    share: (f64, V3),
    g: [f64; 4],
    near: bool,
}

pub(crate) struct Planes {
    planes: Shards<Option<SampleTangent>>,
    regions: Shards<Option<Arc<Region>>>,
}

impl Planes {
    pub(crate) fn new() -> Planes {
        Planes { planes: Shards::new(), regions: Shards::new() }
    }
}

struct Shards<T>(Vec<Mutex<HashMap<[i64; 3], T>>>);

impl<T: Clone> Shards<T> {
    fn new() -> Shards<T> {
        Shards((0..64).map(|_| Mutex::new(HashMap::new())).collect())
    }
    fn get(&self, k: [i64; 3], read: impl FnOnce() -> T) -> T {
        let h = (k[0].wrapping_mul(73_856_093) ^ k[1].wrapping_mul(19_349_663) ^ k[2].wrapping_mul(83_492_791)) as u64;
        let shard = &self.0[(h % 64) as usize];
        if let Some(v) = shard.lock().unwrap().get(&k) {
            return v.clone();
        }
        let v = read();
        shard.lock().unwrap().insert(k, v.clone());
        v
    }
}

#[derive(Debug)]
struct Region {
    planes: Vec<[f64; 4]>,
    any: bool,
    tangent: Option<[f64; 4]>,
    trusted: bool,
    band: f64,
    whole: bool,
}

fn meets_box(n: V3, v: V3, h: f64) -> bool {
    let (mut lo, mut hi) = (f64::NEG_INFINITY, f64::INFINITY);
    for a in 0..3 {
        if n[a] == 0.0 {
            if v[a].abs() > h {
                return false;
            }
        } else {
            let (t0, t1) = ((-h - v[a]) / n[a], (h - v[a]) / n[a]);
            lo = lo.max(t0.min(t1));
            hi = hi.min(t0.max(t1));
        }
    }
    lo <= hi
}

fn beyond_planes(planes: &[[f64; 4]], any: bool, x: V3) -> f64 {
    let d = planes.iter().map(|p| p[0] * x[0] + p[1] * x[1] + p[2] * x[2] - p[3]);
    if any { d.fold(f64::INFINITY, f64::min) } else { d.fold(f64::NEG_INFINITY, f64::max) }
}

impl Region {
    fn at(&self, x: V3) -> f64 {
        beyond_planes(&self.planes, self.any, x)
    }
    fn placed(&self) -> Vec<[f64; 4]> {
        self.planes.iter().copied().chain(self.tangent).collect()
    }
    /// Counts against the cells' own tangent plane, not the one turned to the gradient at its zero,
    /// which a body set flush on the face turns over.
    fn nearest(&self, x: V3) -> Option<(usize, &[f64; 4])> {
        let value = |p: &[f64; 4]| p[0] * x[0] + p[1] * x[1] + p[2] * x[2] - p[3];
        let counted = self.tangent.iter().chain(&self.planes[usize::from(self.tangent.is_some())..]).enumerate();
        if self.any { counted.min_by(|a, b| value(a.1).total_cmp(&value(b.1))) } else { counted.max_by(|a, b| value(a.1).total_cmp(&value(b.1))) }
    }
    /// Uses the box's footprint along the normal, not its section through the centre: on a
    /// face turned from the axes that section is narrower than the box.
    fn places(&self, c: V3, x: V3, s: f64) -> bool {
        self.nearest(x).is_some_and(|(_, p)| v3::dot([p[0], p[1], p[2]], x) <= p[3] && meets_box([p[0], p[1], p[2]], v3::sub(x, c), 0.5 * s * (1.0 + 1e-9)))
    }
    fn feet(&self, c: V3, inset: f64, s: f64) -> Vec<V3> {
        let onto = |x: V3, p: &[f64; 4], inset: f64| v3::sub(x, v3::scale([p[0], p[1], p[2]], p[0] * x[0] + p[1] * x[1] + p[2] * x[2] - p[3] + inset));
        if self.any {
            return self.planes.iter().map(|p| onto(c, p, inset)).filter(|f| v3::norm(v3::sub(*f, c)) <= s).collect();
        }
        let planes = self.placed();
        let mut x = c;
        for _ in 0..8 {
            for (j, p) in planes.iter().enumerate() {
                // Each plane a quarter deeper, so the point reads one face's gradient, not a tie's.
                let inset = inset * (1.0 + 0.25 * j as f64);
                if p[0] * x[0] + p[1] * x[1] + p[2] * x[2] - p[3] > -inset {
                    x = onto(x, p, inset);
                }
            }
        }
        let within = beyond_planes(&planes, false, x) <= -0.5 * inset && v3::norm(v3::sub(x, c)) <= s * (planes.len().min(3) as f64).sqrt();
        if within { vec![x] } else { Vec::new() }
    }
}

#[derive(Clone)]
struct Own {
    planes: Vec<[f64; 4]>,
    any: bool,
    band: f64,
    beside: Vec<(Vec<[f64; 4]>, bool, f64)>,
    plane: [f64; 4],
    depth: f64,
}

impl Own {
    fn past(&self, x: &V3) -> bool {
        let p = self.plane;
        beyond_planes(&self.planes, self.any, *x) > self.band
            || self.beside.iter().any(|(q, any, band)| beyond_planes(q, *any, *x) > *band)
            || p[0] * x[0] + p[1] * x[1] + p[2] * x[2] - p[3] < -self.depth
    }
    fn empty(&self, tape: &Tape, ctx: &Ctx, b: &[interval::I; 3]) -> bool {
        let clear = |q: Option<[interval::I; 3]>| q.is_none_or(|q| eval_interval(tape, ctx, q, None).lo > 0.0);
        let past = |planes: &[[f64; 4]], any: bool, tol: f64| {
            if any {
                clear(planes.iter().try_fold(*b, |q, p| beyond(&q, *p, tol)))
            } else {
                planes.iter().all(|p| beyond(b, *p, tol).is_none_or(|q| eval_interval(tape, ctx, q, None).lo > 0.0 || clear_past(tape, ctx, &q, *p, tol)))
            }
        };
        let p = self.plane;
        past(&self.planes, self.any, self.band)
            && self.beside.iter().all(|(q, any, band)| past(q, *any, *band))
            && (self.depth.is_infinite() || clear(beyond(b, [-p[0], -p[1], -p[2], -p[3]], self.depth)))
    }
}

const OWN: f64 = 0.125;

const GENTLE: f64 = 1.0 / 32.0;

const FLAT: f64 = 1.0 / 512.0;

const CURVE_ON: f64 = 9.0;

const CURVE_FROM: f64 = 4.0;

const CURVE_TURN: f64 = 0.5;

const UNPLACED_POINTS: usize = 1 << 14;

const UNPLACED_LEAST: f64 = 1.0 / 16.0;

/// Halton points (bases 2, 3, 5), sorted by 6^3 box: box `b`'s run is `starts[b]..starts[b + 1]`.
fn spread() -> &'static (Vec<V3>, [usize; 217]) {
    static POINTS: std::sync::OnceLock<(Vec<V3>, [usize; 217])> = std::sync::OnceLock::new();
    POINTS.get_or_init(|| {
        let inverse = |mut i: usize, base: usize| {
            let (mut f, mut r) = (1.0, 0.0);
            while i > 0 {
                f /= base as f64;
                r += f * (i % base) as f64;
                i /= base;
            }
            r
        };
        let of = |u: &V3| (0..3).rev().fold(0, |b, a| 6 * b + (6.0 * u[a]) as usize);
        let mut at: Vec<V3> = (1..=UNPLACED_POINTS).map(|i| [inverse(i, 2), inverse(i, 3), inverse(i, 5)]).collect();
        at.sort_by_key(of);
        let starts = std::array::from_fn(|b| at.partition_point(|u| of(u) < b));
        (at, starts)
    })
}

enum Placing {
    All(bool),
    By(Vec<(V3, Arc<Region>)>),
    Seam(Vec<Arc<Region>>),
}

impl Placing {
    fn places(&self, x: V3, s: f64) -> bool {
        match self {
            Placing::All(all) => *all,
            Placing::By(by) => by.iter().any(|(c, r)| r.places(*c, x, s)),
            Placing::Seam(by) => by.iter().any(|r| r.nearest(x).is_some_and(|(_, p)| p[0] * x[0] + p[1] * x[1] + p[2] * x[2] <= p[3])),
        }
    }
}

struct Near {
    base: [i64; 3],
    cell: [interval::I; 3],
    bits: Vec<bool>,
    planes: RefCell<HashMap<usize, Option<SampleTangent>>>,
    regions: RefCell<HashMap<usize, Option<Arc<Region>>>>,
    whole: RefCell<HashMap<usize, Option<bool>>>,
    past: RefCell<HashMap<usize, Option<Rc<Own>>>>,
    anchors: RefCell<HashMap<usize, Rc<Vec<V3>>>>,
    regions_beside: RefCell<HashMap<usize, Option<Rc<Vec<Arc<Region>>>>>>,
    anchors_beside: RefCell<HashMap<usize, Rc<Vec<V3>>>>,
    placing: RefCell<HashMap<usize, Rc<Placing>>>,
    unplaced: Cell<Option<bool>>,
    joined: RefCell<Vec<V3>>,
    found: RefCell<Vec<V3>>,
    on: bool,
}

impl Near {
    fn of(lat: &Lattice, i: [i64; 3], cell: [interval::I; 3], on: bool) -> Near {
        let mut bits = vec![false; 12 * 12 * 12];
        for n in 0..27 {
            let d = [n % 3 - 1, n / 3 % 3 - 1, n / 9 - 1];
            let m = (lat.cell)([i[0] + d[0], i[1] + d[1], i[2] + d[2]]);
            if m == 0 {
                continue;
            }
            for k in 0..64 {
                if m >> k & 1 == 1 {
                    let g = [(d[0] + 1) * 4 + (k % 4) as i64, (d[1] + 1) * 4 + (k / 4 % 4) as i64, (d[2] + 1) * 4 + (k / 16) as i64];
                    bits[(g[0] + 12 * (g[1] + 12 * g[2])) as usize] = true;
                }
            }
        }
        Near {
            base: i.map(|v| 4 * v - 4),
            cell,
            bits,
            planes: RefCell::new(HashMap::new()),
            regions: RefCell::new(HashMap::new()),
            whole: RefCell::new(HashMap::new()),
            past: RefCell::new(HashMap::new()),
            anchors: RefCell::new(HashMap::new()),
            regions_beside: RefCell::new(HashMap::new()),
            anchors_beside: RefCell::new(HashMap::new()),
            placing: RefCell::new(HashMap::new()),
            unplaced: Cell::new(None),
            joined: RefCell::new(Vec::new()),
            found: RefCell::new(Vec::new()),
            on,
        }
    }
    fn lose(&self, x: V3) -> bool {
        self.found.borrow_mut().push(x);
        !self.on
    }
    fn index(&self, g: [i64; 3]) -> Option<usize> {
        let l: [i64; 3] = std::array::from_fn(|a| g[a] - self.base[a]);
        l.iter().all(|&v| (0..12).contains(&v)).then(|| (l[0] + 12 * (l[1] + 12 * l[2])) as usize)
    }
    fn seen(&self, g: [i64; 3]) -> bool {
        self.index(g).is_some_and(|i| self.bits[i])
    }
    fn beside(&self, g: [i64; 3]) -> impl Iterator<Item = [i64; 3]> + '_ {
        (0..27).map(move |n| [g[0] + n % 3 - 1, g[1] + n / 3 % 3 - 1, g[2] + n / 9 - 1]).filter(move |&k| k != g && self.seen(k))
    }
    fn edges(&self, lat: &Lattice, a: usize) -> [f64; 5] {
        let raw = |k: i64| lat.o[a] + (self.base[a] + 4 + k) as f64 * lat.s;
        let lo = if self.cell[a].lo.is_finite() { self.cell[a].lo } else { raw(0) };
        let hi = if self.cell[a].hi.is_finite() { self.cell[a].hi } else { raw(4) };
        let (lo, hi) = (lo.min(hi), lo.max(hi));
        let mut e = [lo, raw(1).clamp(lo, hi), raw(2).clamp(lo, hi), raw(3).clamp(lo, hi), hi];
        for k in 1..4 {
            e[k] = e[k].max(e[k - 1]);
        }
        e
    }
    /// Anchored to the octree cell's exact faces so 1-ULP reconstruction cannot leave the
    /// box the cell-local tape was simplified over.
    fn sample_box(&self, lat: &Lattice, g: [i64; 3]) -> [interval::I; 3] {
        std::array::from_fn(|a| {
            let k = g[a] - (self.base[a] + 4);
            if (0..4).contains(&k) {
                let e = self.edges(lat, a);
                interval::I::new(e[k as usize], e[k as usize + 1])
            } else {
                interval::I::new(lat.o[a] + g[a] as f64 * lat.s, lat.o[a] + (g[a] as f64 + 1.0) * lat.s)
            }
        })
    }
    fn whole(&self, lat: &Lattice, tape: &Tape, ctx: &Ctx, g: [i64; 3]) -> Option<bool> {
        let i = self.index(g).expect("a walked cell's box");
        if let Some(&a) = self.whole.borrow().get(&i) {
            return a;
        }
        let bx = self.sample_box(lat, g);
        let t = tape_for(tape, lat.shape, &self.cell, &bx);
        let r = eval_interval(t, ctx, bx, None);
        let a = if r.lo > 0.0 || touched(t, lat.shape, &self.cell, ctx, &bx, r) { Some(false) } else { (r.hi <= 0.0).then_some(true) };
        self.whole.borrow_mut().insert(i, a);
        a
    }
    fn past(&self, lat: &Lattice, tape: &Tape, ctx: &Ctx, g: [i64; 3]) -> Option<Rc<Own>> {
        let i = self.index(g).expect("a walked cell's box");
        if let Some(p) = self.past.borrow().get(&i) {
            return p.clone();
        }
        let bx = self.sample_box(lat, g);
        let t = tape_for(tape, lat.shape, &self.cell, &bx);
        let mut d = None;
        let mut rising = |n: V3| {
            let d = *d.get_or_insert_with(|| eval::eval_interval_grad(t, ctx, bx).d);
            (0..3).map(|a| (n[a] * d[a].lo).min(n[a] * d[a].hi)).sum::<f64>() >= 0.0
        };
        let at = lat.centre(g);
        let p = if self.whole(lat, tape, ctx, g).is_some() {
            None
        } else {
            let gc = eval::eval_grads(lat.shape, ctx, &[at])[0];
            if unit_normal(&gc).is_some_and(&mut rising) { None } else { self.plane(lat, ctx, g).filter(|p| !rising([p[0], p[1], p[2]])) }
        };
        let region = p.and_then(|_| self.region(lat, ctx, g));
        let p = p.zip(region).map(|(p, region)| {
            let beside: Vec<(Vec<[f64; 4]>, bool, f64)> = if region.trusted {
                Vec::new()
            } else {
                self.beside(g).map(|k| self.region(lat, ctx, k).map_or((Vec::new(), true, 0.0), |r| (r.planes.clone(), r.any, r.band))).collect()
            };
            if region.tangent.is_none() {
                return Own { planes: region.planes.clone(), any: region.any, band: region.band, beside, plane: p, depth: f64::INFINITY };
            }
            let planes = region.placed();
            let own = |depth: f64| Own { planes: planes.clone(), any: false, band: region.band, beside: beside.clone(), plane: p, depth };
            let n = [p[0], p[1], p[2]];
            let foot = v3::sub(at, v3::scale(n, v3::dot(n, at) - p[3]));
            let ts: Vec<f64> = (1..=64).map(|j| j as f64 * lat.s / 32.0).collect();
            let pts: Vec<V3> = ts.iter().map(|&t| v3::sub(foot, v3::scale(n, t))).collect();
            let mut f = Vec::new();
            eval_points(lat.shape, ctx, &pts, &mut f);
            let start = f.iter().position(|&v| v <= 0.0);
            let Some(j) = start.and_then(|i| f[i..].iter().position(|&v| v > 0.0).map(|j| i + j)) else {
                return own(f64::INFINITY);
            };
            let (mut a, mut b) = (ts[j - 1], ts[j]);
            for _ in 0..6 {
                let m = 0.5 * (a + b);
                let mut v = Vec::new();
                eval_points(lat.shape, ctx, &[v3::sub(foot, v3::scale(n, m))], &mut v);
                if v[0] > 0.0 { b = m } else { a = m }
            }
            own(b + OWN * lat.s)
        });
        let p = p.map(Rc::new);
        self.past.borrow_mut().insert(i, p.clone());
        p
    }
    fn tangent(&self, lat: &Lattice, ctx: &Ctx, k: [i64; 3]) -> Option<SampleTangent> {
        let i = self.index(k).expect("a sample beside a walked cell's box");
        if let Some(&p) = self.planes.borrow().get(&i) {
            return p;
        }
        let p = lat.planes.planes.get(k, || plane_at(lat, ctx, k));
        self.planes.borrow_mut().insert(i, p);
        p
    }
    fn plane(&self, lat: &Lattice, ctx: &Ctx, k: [i64; 3]) -> Option<[f64; 4]> {
        self.tangent(lat, ctx, k).map(|t| t.plane)
    }
    fn region(&self, lat: &Lattice, ctx: &Ctx, k: [i64; 3]) -> Option<Arc<Region>> {
        let i = self.index(k).expect("a sample beside a walked cell's box");
        if let Some(r) = self.regions.borrow().get(&i) {
            return r.clone();
        }
        let r = lat.planes.regions.get(k, || self.tangent(lat, ctx, k).map(|t| Arc::new(region_at(lat, ctx, k, t))));
        self.regions.borrow_mut().insert(i, r.clone());
        r
    }
    fn regions_beside(&self, lat: &Lattice, ctx: &Ctx, g: [i64; 3]) -> Option<Rc<Vec<Arc<Region>>>> {
        let i = self.index(g).expect("a walked cell's box");
        if let Some(r) = self.regions_beside.borrow().get(&i) {
            return r.clone();
        }
        let regions: Option<Vec<Arc<Region>>> = self.beside(g).map(|k| self.region(lat, ctx, k)).collect();
        let r = regions.filter(|r| !r.is_empty()).map(Rc::new);
        self.regions_beside.borrow_mut().insert(i, r.clone());
        r
    }
    fn anchors_beside(&self, lat: &Lattice, ctx: &Ctx, g: [i64; 3]) -> Rc<Vec<V3>> {
        let i = self.index(g).expect("a walked cell's box");
        if let Some(a) = self.anchors_beside.borrow().get(&i) {
            return a.clone();
        }
        let a: Rc<Vec<V3>> = Rc::new(self.beside(g).chain(self.seen(g).then_some(g)).flat_map(|k| self.anchors(lat, ctx, k).to_vec()).collect());
        self.anchors_beside.borrow_mut().insert(i, a.clone());
        a
    }
    fn own(&self, lat: &Lattice, ctx: &Ctx, g: [i64; 3], xs: &[V3]) -> bool {
        let Some(regions) = self.regions_beside(lat, ctx, g) else { return false };
        xs.iter().all(|x| {
            let mut near_one = false;
            for r in regions.iter() {
                let d = r.at(*x);
                if d > r.band {
                    return false;
                }
                if d >= -r.band {
                    near_one = true;
                }
            }
            near_one
        })
    }
    fn anchors(&self, lat: &Lattice, ctx: &Ctx, k: [i64; 3]) -> Rc<Vec<V3>> {
        let i = self.index(k).expect("a sample beside a walked cell's box");
        if let Some(a) = self.anchors.borrow().get(&i) {
            return a.clone();
        }
        let a = Rc::new(anchors(lat, ctx, lat.centre(k), self.region(lat, ctx, k).as_deref()));
        self.anchors.borrow_mut().insert(i, a.clone());
        a
    }
    fn placing(&self, lat: &Lattice, ctx: &Ctx, g: [i64; 3]) -> Rc<Placing> {
        let i = self.index(g).expect("a box of a walked cell, or beside it");
        if let Some(p) = self.placing.borrow().get(&i) {
            return p.clone();
        }
        let flat = self.plane(lat, ctx, g).is_none();
        let p = if flat && self.seen(g) {
            Placing::All(true)
        } else if flat && !on_seam(lat, ctx, lat.centre(g)) {
            Placing::All(false)
        } else if flat {
            Placing::Seam(self.beside(g).filter_map(|k| self.region(lat, ctx, k)).collect())
        } else {
            Placing::By(self.seen(g).then_some(g).into_iter().chain(self.beside(g)).filter_map(|k| self.region(lat, ctx, k).map(|r| (lat.centre(k), r))).collect())
        };
        let p = Rc::new(p);
        self.placing.borrow_mut().insert(i, p.clone());
        p
    }
    fn unplaced(&self, lat: &Lattice, ctx: &Ctx) -> bool {
        if let Some(u) = self.unplaced.get() {
            return u;
        }
        let (at, starts) = spread();
        let cube: [interval::I; 3] = std::array::from_fn(|a| interval::I::new(lat.o[a] + (self.base[a] + 3) as f64 * lat.s, lat.o[a] + (self.base[a] + 9) as f64 * lat.s));
        let mut choices = vec![ink_core::tape::BOTH; lat.shape.len()];
        eval_interval(lat.shape, ctx, cube, Some(&mut choices));
        let shape = lat.shape.narrowed(&choices);
        let pts: Vec<V3> = at.iter().map(|u| std::array::from_fn(|a| lat.o[a] + (self.base[a] as f64 + 3.0 + 6.0 * u[a]) * lat.s)).collect();
        let mut f = Vec::new();
        eval_points(&shape, ctx, &pts, &mut f);
        let (mut count, mut against, mut other) = (0usize, BTreeMap::new(), false);
        for b in (0..216).filter(|&b| f[starts[b]..starts[b + 1]].iter().any(|&v| v <= 0.0)) {
            let g = [self.base[0] + 3 + (b % 6) as i64, self.base[1] + 3 + (b / 6 % 6) as i64, self.base[2] + 3 + (b / 36) as i64];
            let placing = self.placing(lat, ctx, g);
            if matches!(*placing, Placing::All(true)) {
                continue;
            }
            let unplaced: Vec<V3> = (starts[b]..starts[b + 1]).filter(|&i| f[i] <= 0.0).map(|i| pts[i]).filter(|&x| !placing.places(x, lat.s)).collect();
            if unplaced.is_empty() && other {
                continue;
            }
            let samples = self.seen(g).then_some(g).into_iter().chain(self.beside(g).filter(|_| !self.seen(g)));
            if unplaced.is_empty() {
                other = samples.into_iter().any(|k| self.region(lat, ctx, k).is_some_and(|r| !r.whole));
                continue;
            }
            let beside: Vec<([i64; 3], V3, Option<Arc<Region>>)> = samples.map(|k| (k, lat.centre(k), self.region(lat, ctx, k))).collect();
            other |= beside.iter().any(|(_, _, r)| r.as_ref().is_some_and(|r| !r.whole));
            for x in unplaced {
                count += 1;
                if let Some((k, _, r)) = beside.iter().min_by(|j, k| v3::norm(v3::sub(j.1, x)).total_cmp(&v3::norm(v3::sub(k.1, x)))) {
                    let face = r.as_ref().and_then(|r| r.nearest(x));
                    let deep = r.as_ref().map_or(OWN, |r| r.band / lat.s);
                    against.insert((*k, face.map(|f| f.0)), (deep, face.map_or(1.0, |(_, p)| 1.0 / (p[0].abs() + p[1].abs() + p[2].abs()))));
                }
            }
        }
        let over = count as f64
            > UNPLACED_POINTS as f64 / 216.0 * against.values().map(|&(deep, share)| if other { OWN } else { deep } * share).sum::<f64>()
                + UNPLACED_LEAST * UNPLACED_POINTS as f64 / 216.0;
        self.unplaced.set(Some(over));
        over
    }
}

/// Offsets differ per axis so no probe lies in the seam itself.
fn on_seam(lat: &Lattice, ctx: &Ctx, c: V3) -> bool {
    let at: Vec<V3> = (0..8).map(|q| std::array::from_fn(|a| c[a] + (if q >> a & 1 == 1 { SEAM } else { -SEAM } + [1e-6, 1.618e-6, 2.718e-6][a]) * lat.s)).collect();
    let mut f = Vec::new();
    eval_points(lat.shape, ctx, &at, &mut f);
    f.iter().all(|&v| v < 0.0)
}

fn world_plane(g: &[f64; 4], at: V3) -> Option<[f64; 4]> {
    unit_plane(g).map(|(n, d)| [n[0], n[1], n[2], v3::dot(n, at) + d])
}

fn plane_at(lat: &Lattice, ctx: &Ctx, k: [i64; 3]) -> Option<SampleTangent> {
    let p = lat.centre(k);
    let (share, g, near) = tangent_near(lat.shape, ctx, &[p], 4.0 * lat.s);
    let (mut n, d) = unit_plane(&g[0])?;
    let z = v3::add(p, v3::scale(n, d));
    if d.abs() < lat.s
        && let Some(nz) = unit_normal(&eval::eval_grads(lat.shape, ctx, &[z])[0])
    {
        n = nz;
    }
    Some(SampleTangent { plane: [n[0], n[1], n[2], v3::dot(n, z)], share: share[0], g: g[0], near: !near.is_empty() })
}

fn region_at(lat: &Lattice, ctx: &Ctx, k: [i64; 3], t: SampleTangent) -> Region {
    let p = lat.centre(k);
    let near: &[usize] = if t.near { &[0] } else { &[] };
    let (share, faces, read) = region_faces_from_tangent(lat.shape, ctx, &[p], 4.0 * lat.s / K as f64, vec![t.share], &[t.g], near, true, true);
    let (o, off) = share[0];
    let several: Option<Vec<[f64; 4]>> = if faces[0].planes.len() > 1 { faces[0].planes.iter().map(|g| world_plane(g, p)).collect() } else { None };
    let mut r = if let Some(planes) = several {
        Region { planes, any: faces[0].any, tangent: None, trusted: true, band: OWN * lat.s, whole: false }
    } else {
        let mut planes = vec![t.plane];
        if o > 0.0 && o < 1.0 {
            let q = v3::add(p, off);
            let g = eval::eval_grads(lat.shape, ctx, &[q])[0];
            planes.extend((g[0] > 0.0).then(|| world_plane(&g, q)).flatten());
        }
        let own = (faces[0].planes.len() == 1).then(|| world_plane(&faces[0].planes[0], p)).flatten();
        Region { planes, any: false, tangent: Some(own.unwrap_or(t.plane)), trusted: true, band: OWN * lat.s, whole: false }
    };
    let tol = OWN * lat.s;
    let (placed, any) = (r.placed(), r.any);
    let at: Vec<V3> = (0..16).map(|q| v3::add(p, read_offset(q, lat.s))).collect();
    let within: Vec<bool> = at.iter().map(|&x| beyond_planes(&placed, any, x) < -tol).collect();
    let read = if read.len() == 16 { read } else { eval::eval_grads(lat.shape, ctx, &at) };
    let reads = (0..16).filter(|&q| within[q]).all(|q| read[q][0] <= 0.0 || unit_plane(&read[q]).is_some_and(|(_, d)| -d <= tol));
    let face = |q: usize, g: &[f64; 4]| -> Option<(V3, Option<V3>)> {
        match unit_plane(g) {
            Some((out, d)) => Some((v3::add(at[q], v3::scale(out, d)), Some(out))),
            None => (g[0] == 0.0).then_some((at[q], None)),
        }
    };
    let deep = |x: V3| (0..3).all(|a| (x[a] - p[a]).abs() <= 0.5 * lat.s) && beyond_planes(&placed, any, x) < -tol;
    let faces = || {
        let found: Vec<usize> = (0..16).filter(|&q| face(q, &read[q]).is_some_and(|f| deep(f.0))).collect();
        if found.is_empty() {
            return true;
        }
        let g = tangent_near(lat.shape, ctx, &found.iter().map(|&q| at[q]).collect::<Vec<V3>>(), 4.0 * lat.s).1;
        let still: Vec<(V3, Option<V3>)> = found.iter().zip(&g).filter_map(|(&q, g)| face(q, g)).filter(|f| deep(f.0)).collect();
        let past: Vec<V3> = still.iter().filter_map(|(x, out)| out.map(|out| v3::add(*x, v3::scale(out, SEAM * lat.s)))).collect();
        let mut f = Vec::new();
        eval_points(lat.shape, ctx, &past, &mut f);
        past.len() == still.len() && f.iter().all(|&v| v <= 0.0)
    };
    r.trusted = reads && faces();
    // A face of radius R read a across from where it meets a plane lies a^2 / 2R past it,
    // turned a / R: off = a sin(turn) / 2.
    let near = |x: V3| (0..3).all(|a| (x[a] - p[a]).abs() <= lat.s);
    let mut curve = 0.0f64;
    r.whole = r.trusted && (r.planes.len() == 1 || r.any);
    for (x, out) in (0..16).filter_map(|q| face(q, &read[q])).filter(|f| near(f.0)) {
        let (Some(out), Some((_, pl))) = (out, r.nearest(x)) else { continue };
        let n = [pl[0], pl[1], pl[2]];
        let sin = v3::norm(v3::cross(n, out));
        let off = beyond_planes(&placed, any, x);
        if sin <= CURVE_TURN && v3::dot(n, out) >= 0.0 {
            if off <= CURVE_FROM * lat.s * sin {
                curve = curve.max(off);
            }
        } else if off < -1e-6 * lat.s {
            r.whole = false;
        }
    }
    r.band = (CURVE_ON * curve).clamp(FLAT * lat.s, OWN * lat.s);
    r.whole &= r.band <= GENTLE * lat.s * (1.0 + 1e-9);
    r
}

/// `eps` is a length, not a field value: a field need not be a distance. Fails closed.
fn segment_in_material(shape: &Tape, ctx: &Ctx, a: V3, b: V3, eps: f64) -> bool {
    let mut stack = vec![(a, b)];
    let mut evals = 0usize;
    while let Some((p, q)) = stack.pop() {
        evals += 1;
        if evals > 256 {
            return false;
        }
        let bx: [interval::I; 3] = std::array::from_fn(|k| interval::I::new(p[k].min(q[k]), p[k].max(q[k])));
        let r = eval_interval(shape, ctx, bx, None);
        if r.hi <= 0.0 {
            continue;
        }
        if r.lo > 0.0 {
            return false;
        }
        if v3::norm(v3::sub(q, p)) <= eps {
            continue;
        }
        let mid: V3 = std::array::from_fn(|k| 0.5 * (p[k] + q[k]));
        let mut v = Vec::new();
        eval_points(shape, ctx, &[mid], &mut v);
        if v[0] > 0.0 {
            return false;
        }
        stack.push((p, mid));
        stack.push((mid, q));
    }
    true
}

fn anchors(lat: &Lattice, ctx: &Ctx, c: V3, region: Option<&Region>) -> Vec<V3> {
    let feet = region.map_or(Vec::new(), |r| r.feet(c, JOIN_IN * lat.s, lat.s));
    let normals: Vec<V3> = region.map_or(Vec::new(), |r| r.placed().iter().map(|p| [p[0], p[1], p[2]]).collect());
    let mut at = vec![c];
    at.extend(&feet);
    let read = eval::eval_grads(lat.shape, ctx, &at);
    let stands = |g: &[f64; 4]| unit_normal(g).is_some_and(|u| normals.iter().any(|n| v3::dot(*n, u) >= ALONG));
    at.iter().zip(&read).enumerate().filter(|(i, (_, g))| g[0] <= 0.0 && (*i == 0 || stands(g))).map(|(_, (&x, _))| x).collect()
}

const SEAM: f64 = 1.0 / 64.0;

const ALONG: f64 = 0.95;

fn joined(lat: &Lattice, ctx: &Ctx, near: &Near, g: [i64; 3], x: V3) -> bool {
    let inside = near.anchors_beside(lat, ctx, g);
    let eps = 1e-9 * lat.s;
    let straight = |x: V3| {
        let mut by: Vec<(f64, V3)> = inside.iter().map(|&c| (v3::norm(v3::sub(c, x)), c)).collect();
        by.sort_by(|a, b| a.0.total_cmp(&b.0));
        by.iter().take(4).any(|&(_, t)| segment_in_material(lat.shape, ctx, x, t, eps))
    };
    if straight(x) {
        return true;
    }
    let steps: Vec<V3> = [0.125, 0.25, 0.5]
        .iter()
        .flat_map(|&r| {
            (0..27).filter(|&n| n != 13).map(move |n: i32| {
                let d = [(n % 3 - 1) as f64, (n / 3 % 3 - 1) as f64, (n / 9 - 1) as f64];
                v3::add(x, v3::scale(d, r * lat.s / v3::norm(d)))
            })
        })
        .collect();
    let mut f = Vec::new();
    eval_points(lat.shape, ctx, &steps, &mut f);
    steps.iter().zip(&f).filter(|(_, f)| **f <= 0.0).any(|(&y, _)| segment_in_material(lat.shape, ctx, x, y, eps) && straight(y))
}

const JOIN_IN: f64 = 1.0 / 32.0;

fn box_of(lat: &Lattice, near: &Near, b: &[interval::I; 3]) -> Result<[i64; 3], [Option<f64>; 3]> {
    let mut g = [0i64; 3];
    let mut cuts = [None; 3];
    let mut all_in = true;
    for a in 0..3 {
        let e = near.edges(lat, a);
        if let Some(k) = (0..4).find(|&k| b[a].lo >= e[k] && b[a].hi <= e[k + 1]) {
            g[a] = near.base[a] + 4 + k as i64;
        } else {
            all_in = false;
            cuts[a] = (1..4).map(|k| e[k]).find(|&m| b[a].lo < m && m < b[a].hi).or_else(|| {
                let mid = b[a].mid();
                (b[a].lo < mid && mid < b[a].hi).then_some(mid)
            });
        }
    }
    if all_in { Ok(g) } else { Err(cuts) }
}

fn walk(tape: &Tape, ctx: &Ctx, b: [interval::I; 3], floor: f64, lat: &Lattice, near: &Near, known: Option<[i64; 3]>) -> Option<V3> {
    let w: V3 = std::array::from_fn(|a| b[a].hi - b[a].lo);
    let c: V3 = std::array::from_fn(|a| b[a].mid());
    let can_split = |a: usize, fl: f64| w[a] > fl * (1.0 + 1e-9) && b[a].lo < c[a] && c[a] < b[a].hi;
    let split = |fl: f64| -> Option<V3> {
        let halves = |a: usize| -> Vec<interval::I> { if !can_split(a, fl) { vec![b[a]] } else { vec![interval::I::new(b[a].lo, c[a]), interval::I::new(c[a], b[a].hi)] } };
        let (h0, h1, h2) = (halves(0), halves(1), halves(2));
        h0.iter().find_map(|x| h1.iter().find_map(|y| h2.iter().find_map(|z| walk(tape, ctx, [*x, *y, *z], floor, lat, near, known))))
    };
    let t = tape_for(tape, lat.shape, &near.cell, &b);
    let g = match known {
        Some(g) => g,
        None => match box_of(lat, near, &b) {
            Ok(g) => g,
            Err(cuts) if cuts.iter().any(Option::is_some) => {
                let edges: [[f64; 5]; 3] = std::array::from_fn(|a| near.edges(lat, a));
                let ks = |a: usize| (0..4).filter(move |&k| edges[a][k + 1] >= b[a].lo && edges[a][k] <= b[a].hi);
                let seen = ks(0).any(|k0| ks(1).any(|k1| ks(2).any(|k2| near.seen([near.base[0] + 4 + k0 as i64, near.base[1] + 4 + k1 as i64, near.base[2] + 4 + k2 as i64]))));
                if !seen && eval_interval(t, ctx, b, None).lo > 0.0 {
                    return None;
                }
                let pieces = |a: usize| -> Vec<interval::I> {
                    match cuts[a] {
                        Some(m) => vec![interval::I::new(b[a].lo, m), interval::I::new(m, b[a].hi)],
                        None => vec![b[a]],
                    }
                };
                let (h0, h1, h2) = (pieces(0), pieces(1), pieces(2));
                return h0.iter().find_map(|x| h1.iter().find_map(|y| h2.iter().find_map(|z| walk(tape, ctx, [*x, *y, *z], floor, lat, near, None))));
            }
            Err(_) => {
                let r = eval_interval(t, ctx, b, None);
                if r.lo > 0.0 || touched(t, lat.shape, &near.cell, ctx, &b, r) {
                    return None;
                }
                return near.lose(c).then_some(c);
            }
        },
    };
    let mine = if near.seen(g) {
        Some(near.past(lat, tape, ctx, g)?)
    } else if near.whole(lat, tape, ctx, g) == Some(false) {
        return None;
    } else {
        None
    };
    let r = eval_interval(t, ctx, b, None);
    if r.lo > 0.0 || touched(t, lat.shape, &near.cell, ctx, &b, r) {
        return None;
    }
    let tol = OWN * lat.s;
    let past = |x: &V3| mine.as_ref().is_none_or(|m| m.past(x));
    let beside = mine.is_some() || near.beside(g).next().is_some();
    let empty = |q: &[interval::I; 3]| mine.as_ref().is_some_and(|m| m.empty(tape_for(tape, lat.shape, &near.cell, q), ctx, q));
    if beside {
        let corners: Vec<V3> = (0..8).map(|n| std::array::from_fn(|a| if n >> a & 1 == 1 { b[a].hi } else { b[a].lo })).collect();
        if !corners.iter().any(past) || empty(&b) || near.own(lat, ctx, g, &corners) {
            return None;
        }
    }
    let band = |x: &V3| !past(x) || beside && near.own(lat, ctx, g, &[*x]);
    let counted = |x: V3| near.placing(lat, ctx, g).places(x, lat.s) || !near.unplaced(lat, ctx);
    let thin = |xs: &[V3]| {
        let thick = thick((t, near.cell), lat.shape, ctx, xs, THICK * lat.s);
        near.joined.borrow_mut().extend(xs.iter().zip(thick).filter(|x| !x.1).map(|x| *x.0));
    };
    let lost = |x: V3| {
        if band(&x) {
            return false;
        }
        let own = beside && counted(x) && joined(lat, ctx, near, g, x);
        if own {
            thin(&[x]);
        }
        !own && near.lose(x)
    };
    let fl = if beside { floor } else { floor / 4.0 };
    if !(0..3).any(|a| can_split(a, fl)) {
        let pts = points(&b, 4);
        let mut v = Vec::new();
        eval_points(t, ctx, &pts, &mut v);
        if !beside {
            let x = pts.iter().zip(&v).find(|&(_, &v)| v <= 0.0).map_or(c, |(x, _)| *x);
            return near.lose(x).then_some(x);
        }
        let read: Vec<V3> = pts.iter().zip(&v).filter(|&(x, &v)| v <= 0.0 && !band(x)).map(|(x, _)| *x).collect();
        let lose = |x: V3| near.lose(x);
        let deep =
            Deep { tape, full: lat.shape, cell: near.cell, ctx, floor: floor / DEEP, tol, empty: &empty, band: &band, counted: &counted, lost: &lost, lose: &lose, thin: &thin };
        return match deep.sort(&read) {
            Err(x) => Some(x),
            Ok(true) => deep.split(&b),
            Ok(false) => deep.walk(b),
        };
    }
    let mut v = Vec::new();
    eval_points(t, ctx, &[c], &mut v);
    if v[0] <= 0.0 && lost(c) {
        return Some(c);
    }
    if v[0] > 0.0 && v[0] >= interval::lipschitz(&eval::eval_interval_grad(t, ctx, b)) * 0.5 * interval::norm(w) {
        return None;
    }
    split(fl)
}

fn tape_for<'a>(tape: &'a Tape, full: &'a Tape, within: &[interval::I; 3], b: &[interval::I; 3]) -> &'a Tape {
    if (0..3).all(|a| b[a].lo >= within[a].lo && b[a].hi <= within[a].hi) { tape } else { full }
}

/// Bounds may dip below 0 by rounding alone (root-of-squares fields read -1e-17 at a face).
/// The grown box must be read on `full` once it leaves `within`, else a leap to air is missed.
fn touched(tape: &Tape, full: &Tape, within: &[interval::I; 3], ctx: &Ctx, b: &[interval::I; 3], r: interval::I) -> bool {
    use interval::I;
    let span = r.hi - r.lo;
    if !(r.lo <= 0.0 && span.is_finite() && r.lo >= -1e-9 * span) {
        return false;
    }
    (0..3).any(|a| {
        let e = 1e-9 * (b[a].hi - b[a].lo);
        if !(e > 0.0 && e.is_finite()) {
            return false;
        }
        [true, false].into_iter().any(|low| {
            let (mut grown, mut q) = (*b, *b);
            if low {
                grown[a] = I::new(b[a].lo - e, b[a].hi);
                q[a] = I::new(b[a].lo + e, b[a].hi);
            } else {
                grown[a] = I::new(b[a].lo, b[a].hi + e);
                q[a] = I::new(b[a].lo, b[a].hi - e);
            }
            let moved = grown[a].is_finite() && (grown[a].lo < b[a].lo || grown[a].hi > b[a].hi);
            if !(moved && (q[a].lo > b[a].lo || q[a].hi < b[a].hi)) || eval_interval(tape, ctx, q, None).lo <= 0.0 {
                return false;
            }
            let g = eval::eval_interval_grad(tape_for(tape, full, within, &grown), ctx, grown);
            let slope = if low { g.d[a].lo >= 0.0 } else { g.d[a].hi <= 0.0 };
            g.d.iter().all(|d| d.is_finite()) && slope
        })
    })
}

/// Each bound rounded outward, so every real point of the part past the plane is kept.
fn beyond(b: &[interval::I; 3], p: [f64; 4], tol: f64) -> Option<[interval::I; 3]> {
    use interval::{I, add_o, div_o, mul_o, sub_o};
    let n = [p[0], p[1], p[2]];
    let t = add_o(I::point(p[3]), I::point(tol));
    if !(t.is_finite() && n.iter().all(|v| v.is_finite()) && b.iter().all(|v| v.is_finite())) {
        return Some(*b);
    }
    let (mut lo, mut hi): (V3, V3) = (std::array::from_fn(|a| b[a].lo), std::array::from_fn(|a| b[a].hi));
    let dot = |lo: &V3, hi: &V3, skip: usize| (0..3).filter(|&k| k != skip).fold(I::point(0.0), |s, k| add_o(s, mul_o(I::point(n[k]), I::new(lo[k], hi[k]))));
    for _ in 0..2 {
        for a in 0..3 {
            if n[a] == 0.0 {
                continue;
            }
            let at = div_o(I::point(sub_o(t, dot(&lo, &hi, a)).lo), I::point(n[a]));
            if n[a] > 0.0 && at.lo.is_finite() {
                lo[a] = lo[a].max(at.lo);
            } else if n[a] < 0.0 && at.hi.is_finite() {
                hi[a] = hi[a].min(at.hi);
            }
        }
    }
    let none = (0..3).any(|a| lo[a] > hi[a]) || dot(&lo, &hi, 3).hi < t.lo;
    (!none).then(|| std::array::from_fn(|a| I::new(lo[a], hi[a])))
}

/// First-order form f(x) >= f(c) + g.(x - c), g bounded by the interval gradient over `q`;
/// f(c) by its interval, not the rounded point value, whose slope the gradient does not read.
fn clear_past(tape: &Tape, ctx: &Ctx, q: &[interval::I; 3], p: [f64; 4], tol: f64) -> bool {
    use interval::{I, add_o, mag, mul_o, mul_up, sub_o, sum_up};
    let n = [p[0], p[1], p[2]];
    let c: V3 = std::array::from_fn(|a| q[a].mid());
    let g = eval::eval_interval_grad(tape, ctx, *q);
    let along: f64 = (0..3).map(|a| g.d[a].mid() * n[a]).sum();
    if !(along > 0.0 && along.is_finite() && g.d.iter().all(|d| d.is_finite())) {
        return false;
    }
    let f = eval_interval(tape, ctx, c.map(I::point), None).lo;
    let hw: V3 = std::array::from_fn(|a| (c[a] - q[a].lo).max(q[a].hi - c[a]).next_up());
    let spread = sum_up((0..3).map(|a| mul_up(mag(sub_o(g.d[a], mul_o(I::point(along), I::point(n[a])))), hw[a])));
    let nc = (0..3).fold(I::point(0.0), |s, a| add_o(s, mul_o(I::point(n[a]), I::point(c[a]))));
    let delta = sub_o(add_o(I::point(p[3]), I::point(tol)), nc);
    add_o(I::point(f), add_o(mul_o(I::point(along), delta), I::point(-spread))).lo > 0.0
}

const DEEP: f64 = 64.0;

fn points(b: &[interval::I; 3], n: usize) -> Vec<V3> {
    let w: V3 = std::array::from_fn(|a| b[a].hi - b[a].lo);
    let k: [usize; 3] = std::array::from_fn(|a| if w[a] > 0.0 { n } else { 1 });
    (0..k[0] * k[1] * k[2])
        .map(|i| {
            let j = [i % k[0], i / k[0] % k[1], i / (k[0] * k[1])];
            std::array::from_fn(|a| b[a].lo + (j[a] as f64 + 0.5) / k[a] as f64 * w[a])
        })
        .collect()
}

struct Deep<'a> {
    tape: &'a Tape,
    full: &'a Tape,
    cell: [interval::I; 3],
    ctx: &'a Ctx,
    floor: f64,
    tol: f64,
    empty: &'a dyn Fn(&[interval::I; 3]) -> bool,
    band: &'a dyn Fn(&V3) -> bool,
    counted: &'a dyn Fn(V3) -> bool,
    lost: &'a dyn Fn(V3) -> bool,
    lose: &'a dyn Fn(V3) -> bool,
    thin: &'a dyn Fn(&[V3]),
}

impl Deep<'_> {
    fn walk(&self, b: [interval::I; 3]) -> Option<V3> {
        let (tape, ctx) = (tape_for(self.tape, self.full, &self.cell, &b), self.ctx);
        let w: V3 = std::array::from_fn(|a| b[a].hi - b[a].lo);
        let c: V3 = std::array::from_fn(|a| b[a].mid());
        let corners: Vec<V3> = (0..8).map(|n| std::array::from_fn(|a| if n >> a & 1 == 1 { b[a].hi } else { b[a].lo })).collect();
        let r = eval_interval(tape, ctx, b, None);
        if corners.iter().all(self.band) || (self.empty)(&b) || r.lo > 0.0 || touched(tape, self.full, &self.cell, ctx, &b, r) {
            return None;
        }
        let mut pts = points(&b, 4);
        pts.push(c);
        let mut v = Vec::new();
        eval_points(tape, ctx, &pts, &mut v);
        let read: Vec<V3> = pts.iter().zip(&v).filter(|&(x, &v)| v <= 0.0 && !(self.band)(x)).map(|(x, _)| *x).collect();
        let face = match self.sort(&read) {
            Err(x) => return Some(x),
            Ok(face) => face,
        };
        let bottom = !(0..3).any(|a| w[a] > self.floor * (1.0 + 1e-9) && b[a].lo < c[a] && c[a] < b[a].hi);
        let vc = v[pts.len() - 1];
        if face && w.iter().all(|&w| w <= self.tol * (1.0 + 1e-9))
            || bottom
            || vc > 0.0 && vc >= interval::lipschitz(&eval::eval_interval_grad(tape, ctx, b)) * 0.5 * interval::norm(w)
        {
            return None;
        }
        self.split(&b)
    }
    fn split(&self, b: &[interval::I; 3]) -> Option<V3> {
        let can = |a: usize| {
            let m = b[a].mid();
            b[a].hi - b[a].lo > self.floor * (1.0 + 1e-9) && b[a].lo < m && m < b[a].hi
        };
        if !(0..3).any(can) {
            return None;
        }
        let halves = |a: usize| -> Vec<interval::I> { if !can(a) { vec![b[a]] } else { vec![interval::I::new(b[a].lo, b[a].mid()), interval::I::new(b[a].mid(), b[a].hi)] } };
        let (h0, h1, h2) = (halves(0), halves(1), halves(2));
        h0.iter().find_map(|x| h1.iter().find_map(|y| h2.iter().find_map(|z| self.walk([*x, *y, *z]))))
    }
    fn sort(&self, xs: &[V3]) -> Result<bool, V3> {
        let mut joined: Vec<V3> = Vec::new();
        let mut by: Vec<V3> = Vec::new();
        for &x in xs {
            let nearest = joined.iter().min_by(|a, b| v3::norm(v3::sub(**a, x)).total_cmp(&v3::norm(v3::sub(**b, x))));
            let by_line = nearest.is_some_and(|&y| {
                let seg: [interval::I; 3] = std::array::from_fn(|a| interval::I::new(x[a].min(y[a]), x[a].max(y[a])));
                segment_in_material(tape_for(self.tape, self.full, &self.cell, &seg), self.ctx, x, y, 1e-9 * self.tol / OWN)
            });
            if if by_line { !(self.counted)(x) && (self.lose)(x) } else { (self.lost)(x) } {
                return Err(x);
            }
            if by_line {
                by.push(x);
            }
            joined.push(x);
        }
        if !by.is_empty() {
            (self.thin)(&by);
        }
        Ok(!joined.is_empty())
    }
}

pub(crate) fn missed_in_cell(tape: &Tape, ctx: &Ctx, i: [i64; 3], ctr: V3, cell: [interval::I; 3], h: f64, lat: &Lattice, on: bool) -> Missed {
    let nb = Near::of(lat, i, cell, on);
    walk_cell(tape, ctx, i, ctr, h, lat, &nb);
    Missed { found: nb.found.into_inner(), joined: nb.joined.into_inner() }
}

pub(crate) struct Missed {
    pub(crate) found: Vec<V3>,
    pub(crate) joined: Vec<V3>,
}

fn walk_cell(tape: &Tape, ctx: &Ctx, i: [i64; 3], ctr: V3, h: f64, lat: &Lattice, nb: &Near) -> Option<V3> {
    let xs = [-1.0, -0.75, -0.25, 0.25, 0.75, 1.0];
    let at = |a: usize, j: usize| match j {
        0 if nb.cell[a].lo.is_finite() => nb.cell[a].lo,
        5 if nb.cell[a].hi.is_finite() => nb.cell[a].hi,
        _ => (ctr[a] + 0.5 * h * xs[j]).clamp(nb.cell[a].lo, nb.cell[a].hi),
    };
    let floor = h / 8.0;
    let cb: [interval::I; 3] = std::array::from_fn(|a| interval::I::new(at(a, 0), at(a, 5)));
    let r = eval_interval(tape_for(tape, lat.shape, &nb.cell, &cb), ctx, cb, None);
    if r.lo > 0.0 || r.hi <= 0.0 {
        return None;
    }
    let edges: [[f64; 5]; 3] = std::array::from_fn(|a| nb.edges(lat, a));
    for ax in 0..3 {
        let (u, w) = ((ax + 1) % 3, (ax + 2) % 3);
        for n in 1..5 {
            let rect = |k: [usize; 2], l: [usize; 2]| -> [interval::I; 3] {
                let mut b = [interval::I::new(at(ax, n), at(ax, n)); 3];
                b[u] = interval::I::new(at(u, k[0]), at(u, k[1]));
                b[w] = interval::I::new(at(w, l[0]), at(w, l[1]));
                b
            };
            let plane = rect([0, 5], [0, 5]);
            if eval_interval(tape_for(tape, lat.shape, &nb.cell, &plane), ctx, plane, None).lo > 0.0 {
                continue;
            }
            for k in 0..5 {
                for l in 0..5 {
                    let b = rect([k, k + 1], [l, l + 1]);
                    let ks = |a: usize| (0..4).filter(move |&m| edges[a][m + 1] >= b[a].lo && edges[a][m] <= b[a].hi);
                    let settled = (0..3).all(|a| b[a].lo >= edges[a][0] && b[a].hi <= edges[a][4])
                        && ks(0).all(|k0| {
                            ks(1).all(|k1| {
                                ks(2).all(|k2| {
                                    let g = [nb.base[0] + 4 + k0 as i64, nb.base[1] + 4 + k1 as i64, nb.base[2] + 4 + k2 as i64];
                                    if nb.seen(g) { nb.past(lat, tape, ctx, g).is_none() } else { nb.whole(lat, tape, ctx, g) == Some(false) }
                                })
                            })
                        });
                    if settled {
                        continue;
                    }
                    if let Some(x) = walk(tape, ctx, b, floor, lat, nb, None) {
                        return Some(x);
                    }
                }
            }
        }
        // A rod between two seen samples along the axis can cross no plane outside their
        // bands, so the face their boxes share is walked too, just inside the upper box.
        for n in 1..5 {
            for (ju, jw) in (1..5).flat_map(|ju| (1..5).map(move |jw| (ju, jw))) {
                let mut j = [0usize; 3];
                (j[ax], j[u], j[w]) = (n, ju, jw);
                let up: [i64; 3] = std::array::from_fn(|a| 4 * i[a] + j[a] as i64 - 1);
                let down: [i64; 3] = std::array::from_fn(|a| up[a] - i64::from(a == ax));
                if !(nb.seen(up) && nb.seen(down)) {
                    continue;
                }
                let Some(own) = nb.past(lat, tape, ctx, up) else { continue };
                let (Some(lower), Some(upper)) = (nb.region(lat, ctx, down), nb.region(lat, ctx, up)) else { continue };
                if !(lower.planes.iter().any(|p| p[ax] > 1e-9) && upper.planes.iter().any(|p| p[ax] < -1e-9)) {
                    continue;
                }
                let sb = nb.sample_box(lat, up);
                let apart = (0..5).any(|q| {
                    let x: V3 = std::array::from_fn(|a| {
                        if a == ax {
                            sb[a].lo
                        } else if q == 4 {
                            sb[a].mid()
                        } else if q >> usize::from(a == w) & 1 == 1 {
                            sb[a].hi
                        } else {
                            sb[a].lo
                        }
                    });
                    own.past(&x) && lower.at(x) > lower.band
                });
                if !apart || sb[ax].lo >= sb[ax].hi {
                    continue;
                }
                let mut b = sb;
                let p = (sb[ax].lo + 1e-6 * lat.s).max(sb[ax].lo.next_up()).min(sb[ax].hi);
                b[ax] = interval::I::new(p, p);
                if let Some(x) = walk(tape, ctx, b, floor, lat, nb, Some(up)) {
                    return Some(x);
                }
            }
        }
    }
    None
}

const STRIDE: f64 = 0.25;

const SHORTER: u32 = 5;

const BETWEEN: usize = 7;

const BESIDE: f64 = 0.75;

const LED: f64 = 0.9;

const MOST: usize = 1 << 18;

const BLOCK: f64 = 16.0;

const THICK: f64 = 0.125;

const DEPTH: usize = 16;

fn thick((tape, within): (&Tape, [interval::I; 3]), whole: &Tape, ctx: &Ctx, pts: &[V3], t: f64) -> Vec<bool> {
    let g = eval::eval_grads(tape, ctx, pts);
    let (mut at, mut of): (Vec<V3>, Vec<usize>) = (Vec::new(), Vec::new());
    let run = |e: V3, d: f64, n: usize| (1..=n).map(move |k| v3::scale(e, d * k as f64 / n as f64));
    for (i, (&p, g)) in pts.iter().zip(&g).enumerate() {
        match unit_normal(g) {
            Some(n) => at.extend(run(n, -t, DEPTH).map(|d| v3::add(p, d))),
            None => at.extend((0..6).flat_map(|q| run(std::array::from_fn(|a| f64::from(u8::from(q / 2 == a))), [0.5 * t, -0.5 * t][q % 2], DEPTH / 2)).map(|d| v3::add(p, d))),
        }
        of.resize(at.len(), i);
    }
    let mut thick: Vec<bool> = g.iter().map(|g| g[0] <= 0.0).collect();
    let inside = |x: &V3| (0..3).all(|a| within[a].lo <= x[a] && x[a] <= within[a].hi);
    for (tape, here) in [(tape, true), (whole, false)] {
        let (xs, is): (Vec<V3>, Vec<usize>) = at.iter().zip(&of).filter(|x| inside(x.0) == here).map(|(x, i)| (*x, *i)).unzip();
        let mut f = Vec::new();
        eval_points(tape, ctx, &xs, &mut f);
        is.iter().zip(&f).filter(|(_, f)| **f > 0.0).for_each(|(&i, _)| thick[i] = false);
    }
    thick
}

const EVERYWHERE: [interval::I; 3] = [interval::I::ENTIRE; 3];

pub(crate) struct Followed {
    pub(crate) at: Vec<V3>,
    pub(crate) held: Vec<bool>,
    pub(crate) steps: Vec<[u32; 2]>,
    pub(crate) short: Option<V3>,
}

pub(crate) struct Follow<'a> {
    shape: &'a Arc<Tape>,
    ctx: &'a Ctx,
    s: f64,
    out: Followed,
    reached: HashMap<[i64; 3], Vec<u32>>,
    over: HashMap<[i64; 3], Arc<Tape>>,
    left: usize,
}

impl<'a> Follow<'a> {
    pub(crate) fn new(shape: &'a Arc<Tape>, ctx: &'a Ctx, s: f64) -> Follow<'a> {
        let out = Followed { at: Vec::new(), held: Vec::new(), steps: Vec::new(), short: None };
        Follow { shape, ctx, s, out, reached: HashMap::new(), over: HashMap::new(), left: MOST }
    }

    #[cfg(test)]
    fn at_most(mut self, most: usize) -> Follow<'a> {
        self.left = most;
        self
    }

    pub(crate) fn followed(self) -> Followed {
        self.out
    }

    fn near(&self, p: V3, r: f64) -> Vec<u32> {
        let k = p.map(|v| (v / (STRIDE * self.s)).floor() as i64);
        let far = |q: u32| v3::norm(v3::sub(self.out.at[q as usize], p));
        let mut all: Vec<u32> =
            (0..27i64).filter_map(|n| self.reached.get(&[k[0] + n % 3 - 1, k[1] + n / 3 % 3 - 1, k[2] + n / 9 - 1])).flatten().copied().filter(|&q| far(q) < r).collect();
        all.sort_by(|&a, &b| far(a).total_cmp(&far(b)).then(a.cmp(&b)));
        all
    }

    fn met(&self, tape: &Tape, from: V3, p: V3, r: f64, step: f64) -> Option<u32> {
        self.near(p, r).into_iter().find(|&q| self.joined(tape, from, self.out.at[q as usize], step))
    }

    fn reach(&mut self, p: V3, held: bool) -> u32 {
        let i = self.out.at.len() as u32;
        self.out.at.push(p);
        self.out.held.push(held);
        self.reached.entry(p.map(|v| (v / (STRIDE * self.s)).floor() as i64)).or_default().push(i);
        i
    }

    fn over(&mut self, p: V3) -> Arc<Tape> {
        let (side, more) = (BLOCK * self.s, 4.0 * STRIDE * self.s);
        let k = p.map(|v| (v / side).floor() as i64);
        let (shape, ctx) = (self.shape, self.ctx);
        self.over
            .entry(k)
            .or_insert_with(|| {
                let b: [interval::I; 3] = std::array::from_fn(|a| interval::I::new(k[a] as f64 * side - more, (k[a] + 1) as f64 * side + more));
                let mut ch = vec![ink_core::tape::BOTH; shape.len()];
                eval_interval(shape, ctx, b, Some(&mut ch));
                shape.narrowed(&ch)
            })
            .clone()
    }

    fn joined(&self, tape: &Tape, p: V3, q: V3, step: f64) -> bool {
        let n = ((v3::norm(v3::sub(q, p)) / step * (BETWEEN + 1) as f64).ceil() as usize).max(BETWEEN + 1);
        let at: Vec<V3> = (1..n).map(|k| v3::add(p, v3::scale(v3::sub(q, p), k as f64 / n as f64))).collect();
        let mut f = Vec::new();
        eval_points(tape, self.ctx, &at, &mut f);
        f.iter().all(|&v| v <= 0.0)
    }

    fn middle(&self, tape: &Tape, q: V3, most: f64) -> V3 {
        let g = eval::eval_grads(tape, self.ctx, &[q])[0];
        let Some((n, d)) = unit_plane(&g) else { return q };
        let at = |t: f64| v3::sub(q, v3::scale(n, t));
        let first = d.clamp(most / 4096.0, most);
        let ts: Vec<f64> = std::iter::successors(Some(first), |t| (*t < most).then_some((2.0 * t).min(most))).collect();
        let mut f = Vec::new();
        eval_points(tape, self.ctx, &ts.iter().map(|&t| at(t)).collect::<Vec<V3>>(), &mut f);
        let air = f.iter().position(|&v| v > 0.0).unwrap_or(f.len());
        let Some(least) = (0..air).min_by(|&a, &b| f[a].total_cmp(&f[b])) else { return q };
        if f[least] >= g[0] || least + 1 == f.len() {
            return q;
        }
        let (mut lo, mut hi) = (if least == 0 { 0.0 } else { ts[least - 1] }, ts[least + 1]);
        for _ in 0..6 {
            let (a, b) = (lo + (hi - lo) / 3.0, hi - (hi - lo) / 3.0);
            eval_points(tape, self.ctx, &[at(a), at(b)], &mut f);
            if f[0] <= f[1] { hi = b } else { lo = a }
        }
        let mid = at(0.5 * (lo + hi));
        eval_points(tape, self.ctx, &[mid], &mut f);
        if f[0] <= 0.0 { mid } else { q }
    }

    fn across(&self, tape: &Tape, mut q: V3, along: &[V3], most: f64) -> V3 {
        let ts: Vec<f64> = (0..=5).rev().map(|k| most / f64::from(1u32 << k)).collect();
        let mut f = Vec::new();
        for &e in along {
            let at = |t: f64| v3::add(q, v3::scale(e, t));
            eval_points(tape, self.ctx, &[1.0, -1.0].iter().flat_map(|sg| ts.iter().map(move |t| sg * t)).map(at).collect::<Vec<V3>>(), &mut f);
            let first = |f: &[f64]| f.iter().position(|&v| v > 0.0).map(|k| (if k == 0 { 0.0 } else { ts[k - 1] }, ts[k]));
            let (Some(mut up), Some(mut down)) = (first(&f[..ts.len()]), first(&f[ts.len()..])) else { continue };
            for _ in 0..3 {
                let (a, b) = (0.5 * (up.0 + up.1), 0.5 * (down.0 + down.1));
                eval_points(tape, self.ctx, &[at(a), at(-b)], &mut f);
                up = if f[0] > 0.0 { (up.0, a) } else { (a, up.1) };
                down = if f[1] > 0.0 { (down.0, b) } else { (b, down.1) };
            }
            let mid = at(0.25 * (up.0 + up.1 - down.0 - down.1));
            eval_points(tape, self.ctx, &[mid], &mut f);
            if f[0] <= 0.0 {
                q = mid;
            }
        }
        q
    }

    fn land(&self, tape: &Tape, p: V3, raw: V3, way: V3, step: f64) -> Option<V3> {
        let mid = self.middle(tape, raw, step);
        let g = eval::eval_grads(tape, self.ctx, &[mid])[0];
        let unit = |e: V3| (v3::norm(e) > 0.1).then(|| v3::unit(e));
        let along: Vec<V3> = match unit_normal(&g) {
            Some(n) => unit(v3::cross(n, way)).into_iter().collect(),
            None => {
                let least = (0..3).min_by(|&a, &b| way[a].abs().total_cmp(&way[b].abs())).expect("an axis");
                let u = v3::unit(v3::cross(way, std::array::from_fn(|a| f64::from(a == least))));
                vec![u, v3::cross(way, u)]
            }
        };
        [self.across(tape, mid, &along, step), mid, raw].into_iter().find(|&q| self.joined(tape, p, q, step))
    }

    fn ways(g: &[f64; 4]) -> Vec<V3> {
        let Some(n) = unit_normal(g) else {
            return (0..27i32)
                .map(|k| [k % 3 - 1, k / 3 % 3 - 1, k / 9 - 1])
                .filter(|d| matches!(d.iter().filter(|v| **v != 0).count(), 1 | 2))
                .map(|d| v3::unit(d.map(f64::from)))
                .collect();
        };
        let least = (0..3).min_by(|&a, &b| n[a].abs().total_cmp(&n[b].abs())).expect("an axis");
        let u = v3::unit(v3::cross(n, std::array::from_fn(|a| f64::from(a == least))));
        let w = v3::cross(n, u);
        (0..8).map(|k| f64::from(k) * std::f64::consts::FRAC_PI_4).map(|a| v3::add(v3::scale(u, a.cos()), v3::scale(w, a.sin()))).chain([v3::scale(n, -1.0)]).collect()
    }

    pub(crate) fn from(&mut self, start: V3, seen: &dyn Fn(V3) -> bool) {
        let stride = STRIDE * self.s;
        let mut f = Vec::new();
        eval_points(self.shape, self.ctx, &[start], &mut f);
        if f[0] > 0.0 || seen(start) && thick((self.shape, EVERYWHERE), self.shape, self.ctx, &[start], THICK * self.s)[0] {
            return;
        }
        let tape = self.over(start);
        let met: Vec<u32> = self.near(start, stride).into_iter().filter(|&q| self.joined(&tape, start, self.out.at[q as usize], stride)).collect();
        if met.iter().any(|&q| !self.out.held[q as usize]) {
            return;
        }
        if self.left == 0 {
            self.out.short.get_or_insert(start);
            return;
        }
        let start = self.middle(&tape, start, stride);
        let first = self.reach(start, false);
        self.out.steps.extend(met.into_iter().map(|q| [first, q]));
        let mut queue = std::collections::VecDeque::from([first]);
        while let Some(i) = queue.pop_front() {
            let p = self.out.at[i as usize];
            if self.left == 0 {
                self.out.short.get_or_insert(p);
                return;
            }
            self.left -= 1;
            let tape = self.over(p);
            let ways = Self::ways(&eval::eval_grads(&tape, self.ctx, &[p])[0]);
            let whole: Vec<V3> = ways.iter().map(|w| v3::add(p, v3::scale(*w, stride))).collect();
            eval_points(&tape, self.ctx, &whole, &mut f);
            let steps: Vec<f64> = (1..=SHORTER).map(|j| stride / f64::from(1u32 << j)).collect();
            let (mut leads, mut to, mut rest): (Vec<V3>, Vec<V3>, Vec<V3>) = (Vec::new(), Vec::new(), Vec::new());
            for ((&way, &raw), &lands) in ways.iter().zip(&whole).zip(&f) {
                if let Some(q) = self.met(&tape, p, raw, BESIDE * stride, stride) {
                    leads.push(v3::sub(raw, p));
                    self.out.steps.push([i, q]);
                } else if let Some(q) = (lands <= 0.0).then(|| self.land(&tape, p, raw, way, stride)).flatten() {
                    leads.push(v3::sub(q, p));
                    to.push(q);
                } else {
                    rest.push(way);
                }
            }
            rest.retain(|way| !leads.iter().any(|l| v3::dot(*l, *way) > 0.5 * v3::norm(*l)));
            let mut short: Vec<V3> = Vec::new();
            for way in rest {
                let tries: Vec<V3> = steps.iter().map(|t| v3::add(p, v3::scale(way, *t))).collect();
                let mut lands = Vec::new();
                eval_points(&tape, self.ctx, &tries, &mut lands);
                let landed = (0..tries.len()).filter(|&j| lands[j] <= 0.0).find_map(|j| self.land(&tape, p, tries[j], way, steps[j]).map(|q| (q, steps[j])));
                short.extend(landed.filter(|(q, step)| v3::norm(v3::sub(*q, p)) >= 0.5 * step).map(|l| l.0));
            }
            let far = |q: &V3| v3::norm(v3::sub(*q, p));
            short.sort_by(|a, b| far(b).total_cmp(&far(a)));
            for q in short {
                let v = v3::sub(q, p);
                if !leads.iter().any(|l| v3::norm(*l) >= v3::norm(v) && v3::dot(*l, v) > LED * v3::norm(*l) * v3::norm(v)) {
                    leads.push(v);
                    to.push(q);
                }
            }
            for q in to {
                let step = far(&q).min(stride);
                if let Some(r) = self.met(&tape, q, q, BESIDE * step, step) {
                    self.out.steps.push([i, r]);
                    continue;
                }
                let held = seen(q) && thick((&tape, EVERYWHERE), &tape, self.ctx, &[q], THICK * self.s)[0];
                let j = self.reach(q, held);
                self.out.steps.push([i, j]);
                if !held {
                    queue.push_back(j);
                }
            }
        }
    }
}

const TIP: i64 = 4;

pub(crate) fn changes_connection(found: Vec<([i64; 3], V3)>, seen: &dyn Fn([i64; 3]) -> bool) -> Option<([i64; 3], V3, String)> {
    joins(found, seen, &|_| false)
}

pub(crate) fn joins(found: Vec<([i64; 3], V3)>, seen: &dyn Fn([i64; 3]) -> bool, skin: &dyn Fn([i64; 3]) -> bool) -> Option<([i64; 3], V3, String)> {
    let at: HashMap<[i64; 3], V3> = found.into_iter().collect();
    let nb = |i: [i64; 3]| (0..27).filter(|&n| n != 13).map(move |n| [i[0] + (n % 3 - 1), i[1] + (n / 3 % 3 - 1), i[2] + (n / 9 - 1)]);
    let mut done: HashSet<[i64; 3]> = HashSet::new();
    let mut keys: Vec<[i64; 3]> = at.keys().copied().collect();
    keys.sort();
    for f in keys {
        if !done.insert(f) {
            continue;
        }
        let (mut cluster, mut stack) = (vec![f], vec![f]);
        while let Some(c) = stack.pop() {
            for n in nb(c) {
                if at.contains_key(&n) && done.insert(n) {
                    cluster.push(n);
                    stack.push(n);
                }
            }
        }
        let touch: HashSet<[i64; 3]> = cluster.iter().flat_map(|&c| nb(c).filter(|n| !at.contains_key(n)).chain([c])).filter(|&n| seen(n)).collect();
        let mut grouped: HashSet<[i64; 3]> = HashSet::new();
        let mut groups = 0;
        for &t in &touch {
            if !grouped.insert(t) {
                continue;
            }
            groups += 1;
            let mut st = vec![t];
            while let Some(c) = st.pop() {
                for n in nb(c) {
                    if touch.contains(&n) && grouped.insert(n) {
                        st.push(n);
                    }
                }
            }
        }
        let span = (0..3).map(|a| touch.iter().map(|t| t[a]).max().unwrap_or(0) - touch.iter().map(|t| t[a]).min().unwrap_or(0) + 1).max().unwrap_or(0);
        if groups == 1 && (span <= TIP || cluster.iter().all(|&c| skin(c))) {
            continue;
        }
        let what = match groups {
            0 => "joins no material the cells hold".to_string(),
            1 => format!("runs beside the material the cells hold over {span} cells, more than a tip's"),
            _ => format!("joins the material the cells hold in {groups} places apart"),
        };
        return Some((f, at[&f], what));
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn removing_a_branch_must_change_only_one_use_of_the_union() {
        use ink_core::graph::{Graph, Var};

        let mut g = Graph::new();
        let (x, z) = (g.var(Var::X), g.var(Var::Z));
        let h = g.constant(0.01);
        let abs = g.un(UnOp::Abs, z);
        let strip = g.bin(BinOp::Sub, abs, h);
        let union = g.bin(BinOp::Min, x, strip);
        let inside = g.constant(-0.01);
        let inner = g.bin(BinOp::Sub, inside, union);
        let shell = g.bin(BinOp::Max, union, inner);
        let ctx = Ctx::new(0.0, Vec::new());
        let bounds = [interval::I::new(-1.0, 1.0); 3];
        let branches = |root| ThinBranch::in_union(&Arc::new(Tape::new(&g, root)), &ctx, bounds, 0.0625);
        assert_eq!(branches(union).len(), 1);
        assert!(branches(shell).is_empty());
    }

    #[test]
    fn thin_union_bands_use_an_upper_bound_on_the_full_gradient() {
        use ink_core::graph::{Graph, Var};

        let mut g = Graph::new();
        let [x, y, z] = [Var::X, Var::Y, Var::Z].map(|v| g.var(v));
        let xx = g.un(UnOp::Square, x);
        let yy = g.un(UnOp::Square, y);
        let rr = g.add(xx, yy);
        let radius = g.un(UnOp::Sqrt, rr);
        let outer = g.constant(0.492);
        let inner = g.constant(0.491);
        let up = g.sub(radius, outer);
        let down = g.sub(inner, radius);
        let shell = g.max(up, down);
        let steep = g.constant(1000.0);
        let shell = g.mul(steep, shell);
        let radial = g.min(shell, z);

        let xy = g.add(x, y);
        let xyz = g.add(xy, z);
        let scale = g.constant(1.0 / 3.0f64.sqrt());
        let diag = g.mul(xyz, scale);
        let abs = g.un(UnOp::Abs, diag);
        let half = g.constant(0.025);
        let slab = g.sub(abs, half);
        let turned = g.min(slab, z);

        let ctx = Ctx::new(0.0, Vec::new());
        let global = [interval::I::new(-1.0, 1.0); 3];
        let tape = Arc::new(Tape::new(&g, radial));
        let branches = ThinBranch::in_union(&tape, &ctx, global, 0.0625);
        assert_eq!(branches.len(), 1);
        let mid = [0.5, 0.0, 0.014];
        let xis = [[0.0; 3]];
        let occ = occupied_spread(&tape, &ctx, &[mid], &xis, 0.25);
        let p = ThinBranch::missed_in(&branches, &tape, &tape, &ctx, mid, 0.25, &[mid], &xis, &occ).expect("the radial shell was missed");
        assert!((0.491..0.492).contains(&p[0].hypot(p[1])) && p[2] > 0.0, "{p:?}");

        let tape = Arc::new(Tape::new(&g, turned));
        let branches = ThinBranch::in_union(&tape, &ctx, global, 0.0625);
        assert_eq!(branches.len(), 1);
        assert!(branches[0].min_thickness > 0.03125);
        assert!(ThinBranch::in_union(&tape, &ctx, global, 0.03125).is_empty());
        let fine_mid = [0.025; 3];
        let empty = [(0.0, xis[0], [0.0; 6])];
        assert!(ThinBranch::missed_in(&branches, &tape, &tape, &ctx, fine_mid, 0.125, &[fine_mid], &xis, &empty).is_none());
    }

    #[test]
    fn an_overlapping_skin_has_a_witness_past_the_bars_face() {
        use ink_core::graph::{Graph, Var};

        // Interior sample of an 8 x 0.25 x 0.5 bar with a 0.0145 mm skin.
        // Only 0.0035 mm of the skin extends beyond the bar.
        let mut g = Graph::new();
        let z = g.var(Var::Z);
        let bottom = g.constant(0.02);
        let lower = g.constant(0.0165);
        let upper = g.constant(0.031);
        let plate = g.sub(bottom, z);
        let below = g.sub(lower, z);
        let above = g.sub(z, upper);
        let skin = g.max(below, above);
        let steep = g.constant(1000.0);
        let skin = g.mul(steep, skin);
        let root = g.min(plate, skin);
        let tape = Arc::new(Tape::new(&g, root));
        let ctx = Ctx::new(0.0, Vec::new());
        let mid = [4.0, 0.25, 0.03125];
        let size = 0.25;
        let points = [mid];
        let xis = [[0.0; 3]];
        let branches = ThinBranch::in_union(&tape, &ctx, cell_box(mid, size), size / K as f64);
        let occ = occupied_spread(&tape, &ctx, &points, &xis, size);
        let p = ThinBranch::missed_in(&branches, &tape, &tape, &ctx, mid, size, &points, &xis, &occ).expect("the skin outside the bar was missed");
        assert!((0.0165..0.02).contains(&p[2]), "{p:?}");
    }

    #[test]
    fn a_planar_branch_is_reported_only_when_its_volume_is_underrepresented() {
        use ink_core::graph::{Graph, Var};

        let mut g = Graph::new();
        let z = g.var(Var::Z);
        let lower = g.constant(-0.012);
        let upper = g.constant(0.004);
        let below = g.sub(lower, z);
        let above = g.sub(z, upper);
        let skin = g.max(below, above);
        let far = g.constant(1.0);
        let distant = g.sub(far, z);
        let ctx = Ctx::new(0.0, Vec::new());
        let mid = [0.0, 0.0, 0.014];
        let size = 0.25;
        let step = size / K as f64;
        let points = [mid];
        let xis = [[0.0; 3]];
        for plate in [z, distant] {
            let rest = g.min(plate, distant);
            let root = g.min(rest, skin);
            let tape = Arc::new(Tape::new(&g, root));
            let branches = ThinBranch::in_union(&tape, &ctx, cell_box(mid, size), step);
            let missed = |top: f64| {
                let bottom = if plate == z { mid[2] - 0.5 * step } else { -0.012 };
                let share = (top - bottom) / step;
                // A reconstruction that counts the planar region up to `top`.
                let centre = [0.0, 0.0, (top + bottom - 2.0 * mid[2]) / size];
                let spread = [(step / size).powi(2) / 3.0, (step / size).powi(2) / 3.0, (share * step / size).powi(2) / 3.0, 0.0, 0.0, 0.0];
                ThinBranch::missed_in(&branches, &tape, &tape, &ctx, mid, size, &points, &xis, &[(share, centre, spread)])
            };
            assert!(missed(0.004 - 0.25 * WHOLE * step).is_none(), "roundoff at a resolved face");
            assert!(missed(0.003).is_some(), "real deficit in the sample, separate from the plate: {}", plate != z);
        }
    }

    #[test]
    fn a_study_clip_can_leave_a_skin_away_from_its_unclipped_centroid() {
        use ink_core::graph::{Graph, Var};

        let mut g = Graph::new();
        let (x, z) = (g.var(Var::X), g.var(Var::Z));
        let lower = g.constant(0.0);
        let upper = g.constant(0.004);
        let below = g.sub(lower, z);
        let above = g.sub(z, upper);
        let skin = g.max(below, above);
        let part = g.min(skin, z);
        let edge = g.constant(0.01);
        let clip = g.sub(edge, x);
        let ctx = Ctx::new(0.0, Vec::new());
        let mid = [0.0, 0.0, 0.0315];
        let size = 0.25;
        for op in [BinOp::Max, BinOp::Emax] {
            let root = g.bin(op, part, clip);
            let tape = Arc::new(Tape::new(&g, root));
            let branches = ThinBranch::in_union(&tape, &ctx, cell_box(mid, size), size / K as f64);
            let xis = [[0.0; 3]];
            let empty = [(0.0, xis[0], [0.0; 6])];
            let p = ThinBranch::missed_in(&branches, &tape, &tape, &ctx, mid, size, &[mid], &xis, &empty).expect("the clip leaves part of the missed skin");
            assert!(p[0] > 0.01 && 0.0 < p[2] && p[2] < 0.004, "{p:?}");
        }
    }

    #[test]
    fn through_thickness_probe_handles_exact_ratio_thin_wall_and_overhang() {
        use ink_core::graph::{Graph, Var};

        let ctx = Ctx::new(0.0, Vec::new());
        let size = 0.25;
        let step = size / K as f64;
        let mid = [0.0, 0.0, 0.5 * step];
        let xis = [[0.0; 3]];
        let empty = [(0.0, xis[0], [0.0; 6])];

        let band = |g: &mut Graph, v, lo, hi| {
            let (a, b) = (g.constant(lo), g.constant(hi));
            let (l, u) = (g.sub(a, v), g.sub(v, b));
            g.max(l, u)
        };

        // 1. Strip with width == 2 * thickness flush on z <= 0 (centroid lies at z = thickness).
        let mut g = Graph::new();
        let (y, z) = (g.var(Var::Y), g.var(Var::Z));
        let strip_y = band(&mut g, y, -0.0025, 0.0025);
        let strip_z = band(&mut g, z, 0.0, 0.010);
        let strip = g.max(strip_y, strip_z);
        let root = g.min(z, strip);
        let tape = Arc::new(Tape::new(&g, root));
        let branches = ThinBranch::in_union(&tape, &ctx, cell_box(mid, size), step);
        assert!(ThinBranch::missed_in(&branches, &tape, &tape, &ctx, mid, size, &[mid], &xis, &empty).is_some(), "2x-width strip on flush face must be reported");

        // 2. 0.015 mm skin on a 0.006 mm thin wall: stepping just past the face must not overshoot it.
        let mut g = Graph::new();
        let z = g.var(Var::Z);
        let wall = band(&mut g, z, -0.006, 0.0);
        let skin = band(&mut g, z, 0.0, 0.015);
        let root = g.min(wall, skin);
        let tape = Arc::new(Tape::new(&g, root));
        let branches = ThinBranch::in_union(&tape, &ctx, cell_box(mid, size), step);
        assert!(ThinBranch::missed_in(&branches, &tape, &tape, &ctx, mid, size, &[mid], &xis, &empty).is_some(), "skin on thinner wall must not be overshot");

        // 3. Overhanging skin (y in [-0.02, 0.03], z in [0, 0.015]) on bar (y <= 0, z <= 0).
        let mut g = Graph::new();
        let (y, z) = (g.var(Var::Y), g.var(Var::Z));
        let bar = g.max(y, z);
        let skin_y = band(&mut g, y, -0.02, 0.03);
        let skin_z = band(&mut g, z, 0.0, 0.015);
        let skin = g.max(skin_y, skin_z);
        let root = g.min(bar, skin);
        let tape = Arc::new(Tape::new(&g, root));
        let branches = ThinBranch::in_union(&tape, &ctx, cell_box(mid, size), step);
        assert!(ThinBranch::missed_in(&branches, &tape, &tape, &ctx, mid, size, &[mid], &xis, &empty).is_some(), "overhanging skin on bar edge must be reported");
    }

    #[test]
    fn clear_past_bounds_the_field_at_its_centre_not_its_rounded_value() {
        // f = ((2^52 + (u - k)) - 2^52) - h: floats round u's offset, so f's value and its
        // slopes disagree; clear_past must bound f(c) by the real-number interval.
        use ink_core::graph::{Graph, Var};
        let ctx = Ctx::new(0.0, Vec::new());
        let unit = [interval::I::new(0.0, 1.0); 3];
        let (p, tol) = ([0.6, 0.8, 0.0, 0.7], 1.0 / 512.0);
        let q = beyond(&unit, p, tol).expect("a part past the plane");
        for rounded in [true, false] {
            let mut g = Graph::new();
            let [x, y] = [Var::X, Var::Y].map(|v| g.var(v));
            let (a, b) = (g.constant(0.6), g.constant(0.8));
            let (ax, by) = (g.mul(a, x), g.mul(b, y));
            let u = g.add(ax, by);
            let f = if rounded {
                let (m, k, h) = (g.constant(2f64.powi(52)), g.constant(0.234375), g.constant(0.515625));
                let v = g.sub(u, k);
                let s = g.add(m, v);
                let s = g.sub(s, m);
                g.sub(s, h)
            } else {
                let k = g.constant(0.7);
                g.sub(u, k)
            };
            let tape = Tape::new(&g, f);
            let mut at = Vec::new();
            eval_points(&tape, &ctx, &[[0.0, 0.8875, 0.5]], &mut at);
            assert_eq!(at[0] < 0.0, rounded, "{at:?}");
            assert_eq!(clear_past(&tape, &ctx, &q, p, tol), !rounded, "rounded {rounded}");
        }
    }

    #[test]
    fn a_box_grazed_on_its_edge_is_settled_only_where_its_material_cannot_lie_apart() {
        use ink_core::graph::{Graph, UnOp, Var};
        let ctx = Ctx::new(0.0, Vec::new());
        let unit = [interval::I::new(0.0, 1.0); 3];
        let mut g = Graph::new();
        let x = g.var(Var::X);
        let (a, b) = (g.constant(2f64.powi(-32)), g.constant(2f64.powi(-33)));
        let (l, r) = (g.sub(x, a), g.sub(b, x));
        let slab = g.max(l, r);
        let k = g.constant(0.3);
        let s = g.add(x, k);
        let s = g.un(UnOp::Square, s);
        let s = g.un(UnOp::Sqrt, s);
        let face = g.sub(s, k);
        for (f, settled) in [(slab, false), (face, true)] {
            let tape = Tape::new(&g, f);
            let r = eval_interval(&tape, &ctx, unit, None);
            assert!(r.lo < 0.0 && r.lo >= -1e-9 * (r.hi - r.lo), "{r:?}");
            assert_eq!(touched(&tape, &tape, &EVERYWHERE, &ctx, &unit, r), settled, "settled {settled}");
        }
        let tape = Tape::new(&g, face);
        assert!(touched(&tape, &tape, &EVERYWHERE, &ctx, &unit, interval::I::new(-1e-12, 1.0)));
        assert!(!touched(&tape, &tape, &EVERYWHERE, &ctx, &unit, interval::I::new(-1.0, f64::INFINITY)));
    }

    #[test]
    fn a_box_is_not_settled_by_a_slope_that_stops_at_its_face() {
        use ink_core::graph::{Graph, Var};
        let ctx = Ctx::new(0.0, Vec::new());
        let unit = [interval::I::new(0.0, 1.0); 3];
        let mut g = Graph::new();
        let x = g.var(Var::X);
        let (a, b, one, zero) = (g.constant(2f64.powi(-32)), g.constant(2f64.powi(-33)), g.constant(1.0), g.constant(0.0));
        let (l, r) = (g.sub(x, a), g.sub(b, x));
        let slab = g.max(l, r);
        let leap = g.select(x, one, l);
        let held = g.max(zero, slab);
        for (f, settled) in [(leap, false), (held, false), (l, true)] {
            let tape = Tape::new(&g, f);
            let r = eval_interval(&tape, &ctx, unit, None);
            assert!(r.lo <= 0.0 && r.lo >= -1e-9 * (r.hi - r.lo), "{r:?}");
            assert_eq!(touched(&tape, &tape, &EVERYWHERE, &ctx, &unit, r), settled, "settled {settled}");
        }
        let full = std::sync::Arc::new(Tape::new(&g, leap));
        let cell_box = [interval::I::new(0.0, 4.0); 3];
        let mut ch = vec![ink_core::tape::BOTH; full.len()];
        eval_interval(&full, &ctx, cell_box, Some(&mut ch));
        let local = full.simplify(&ch);
        let r = eval_interval(&local, &ctx, unit, None);
        assert!(touched(&local, &local, &EVERYWHERE, &ctx, &unit, r));
        assert!(!touched(&local, &full, &cell_box, &ctx, &unit, r));
        let none = |_: [i64; 3]| 0u64;
        let lat = Lattice { o: [0.0; 3], s: 1.0, cell: &none, shape: &full, planes: Planes::new() };
        let missed = missed_in_cell(&local, &ctx, [0, 0, 0], [2.0, 2.0, 2.0], cell_box, 4.0, &lat, false);
        assert!(!missed.found.is_empty(), "cell-simplified tape must not drop the detached slab at x = 0");

        let grid = crate::octree::Grid::new([0.3; 3], 0.3);
        let cell5 = grid.cell_box(crate::octree::Cell { i: [5, 5, 5], size: 1 });
        let ctr5 = crate::occupancy::center(&grid, [5, 5, 5]);
        let lat5_o = crate::occupancy::center(&grid, [0; 3]).map(|v| v - 0.5 * 0.3);
        let lat5_s = 0.3 / 4.0;
        assert!(ctr5[0] - 0.5 * 0.3 < cell5[0].lo && lat5_o[0] + 20.0 * lat5_s < cell5[0].lo);
        let mut g2 = Graph::new();
        let x2 = g2.var(Var::X);
        let (x0, eps, one2) = (g2.constant(1.8), g2.constant(2f64.powi(-53)), g2.constant(1.0));
        let t = g2.sub(x2, x0);
        let shifted = g2.add(t, eps);
        let air_leap = g2.select(t, one2, shifted);
        let full2 = std::sync::Arc::new(Tape::new(&g2, air_leap));
        let mut ch2 = vec![ink_core::tape::BOTH; full2.len()];
        eval_interval(&full2, &ctx, cell5, Some(&mut ch2));
        let local2 = full2.simplify(&ch2);
        let bx20: [interval::I; 3] = std::array::from_fn(|a| interval::I::new(lat5_o[a] + 20.0 * lat5_s, lat5_o[a] + 21.0 * lat5_s));
        assert!(eval_interval(&local2, &ctx, bx20, None).lo < 0.0, "local tape invents material in 1-ULP overshoot");
        let lat5 = Lattice { o: lat5_o, s: lat5_s, cell: &none, shape: &full2, planes: Planes::new() };
        let nb5 = Near::of(&lat5, [5, 5, 5], cell5, false);
        assert_eq!(nb5.whole(&lat5, &local2, &ctx, [20, 20, 20]), Some(false));
        assert!(missed_in_cell(&local2, &ctx, [5, 5, 5], ctr5, cell5, 0.3, &lat5, false).found.is_empty());

        let far_grid = crate::octree::Grid::new([29_999_991.3, 0.0, 0.0], 0.3);
        let far_cell = far_grid.cell_box(crate::octree::Cell { i: [3, 0, 0], size: 1 });
        let far_ctr = crate::occupancy::center(&far_grid, [3, 0, 0]);
        let far_o = crate::occupancy::center(&far_grid, [0; 3]).map(|v| v - 0.5 * 0.3);
        let far_s = 0.3 / 4.0;
        assert!((far_o[0] + 12.0 * far_s - far_cell[0].lo).abs() > 1e-9 * far_s);
        let mut g3 = Graph::new();
        let x3 = g3.var(Var::X);
        let cut3 = g3.constant(far_cell[0].lo + 0.01);
        let slab3 = g3.sub(x3, cut3);
        let full3 = std::sync::Arc::new(Tape::new(&g3, slab3));
        let lat3 = Lattice { o: far_o, s: far_s, cell: &none, shape: &full3, planes: Planes::new() };
        assert!(!missed_in_cell(&full3, &ctx, [3, 0, 0], far_ctr, far_cell, 0.3, &lat3, false).found.is_empty());

        let tiny_grid = crate::octree::Grid::new([29_999_991.3; 3], 1e-7);
        let tiny_cell = tiny_grid.cell_box(crate::octree::Cell { i: [0, 0, 0], size: 1 });
        let tiny_ctr = crate::occupancy::center(&tiny_grid, [0, 0, 0]);
        let tiny_o = tiny_ctr.map(|v| v - 0.5 * 1e-7);
        let tiny_s = 1e-7 / 4.0;
        let ulp_x = |n: usize| (0..n).fold(tiny_cell[0].lo, |v, _| v.next_up());
        let (xa, xb) = (ulp_x(4), ulp_x(5));
        assert!(xb == xa.next_up() && ((xa + xb) * 0.5 == xa || (xa + xb) * 0.5 == xb));
        let mut g4 = Graph::new();
        let x4 = g4.var(Var::X);
        let (ca, cb, scale, one4) = (g4.constant(xa), g4.constant(xb), g4.constant(8.0 / ((xb - xa) * (xb - xa))), g4.constant(1.0));
        let (dx1, dx2) = (g4.sub(x4, ca), g4.sub(x4, cb));
        let prod = g4.mul(dx1, dx2);
        let scaled = g4.mul(scale, prod);
        let dip = g4.add(one4, scaled);
        let full4 = std::sync::Arc::new(Tape::new(&g4, dip));
        let lat4 = Lattice { o: tiny_o, s: tiny_s, cell: &none, shape: &full4, planes: Planes::new() };
        assert!(!missed_in_cell(&full4, &ctx, [0, 0, 0], tiny_ctr, tiny_cell, 1e-7, &lat4, false).found.is_empty());

        let probe_grid = crate::octree::Grid::new([29_999_991.3, 0.0, 0.0], 0.003);
        let probe_cell = probe_grid.cell_box(crate::octree::Cell { i: [0, 0, 0], size: 1 });
        let probe_o = crate::occupancy::center(&probe_grid, [0, 0, 0]).map(|v| v - 0.5 * 0.003);
        let probe_s = 0.003 / 4.0;
        let lat_p = Lattice { o: probe_o, s: probe_s, cell: &none, shape: &full4, planes: Planes::new() };
        let nb_p = Near::of(&lat_p, [0, 0, 0], probe_cell, false);
        let up = [2, 1, 1];
        let sb = nb_p.sample_box(&lat_p, up);
        let p = (sb[0].lo + 1e-6 * probe_s).max(sb[0].lo.next_up()).min(sb[0].hi);
        assert!(p > sb[0].lo && p <= sb[0].hi);
        let mut probe_b = sb;
        probe_b[0] = interval::I::new(p, p);
        assert_eq!(box_of(&lat_p, &nb_p, &probe_b), Ok(up));

        let u28 = 2f64.powi(-28);
        let h5 = 5.0 * u28;
        let g5_grid = crate::octree::Grid::new([29_999_991.3, 0.0, 0.0], h5);
        let cell5u = g5_grid.cell_box(crate::octree::Cell { i: [1, 0, 0], size: 1 });
        let ctr5u = crate::occupancy::center(&g5_grid, [1, 0, 0]);
        let lat5u_o = crate::occupancy::center(&g5_grid, [0; 3]).map(|v| v - 0.5 * h5);
        let lat5u_s = h5 / 4.0;
        let x_plane = (ctr5u[0] + 0.5 * h5 * 0.25).clamp(cell5u[0].lo, cell5u[0].hi);
        let mut g5 = Graph::new();
        let [gx, gy, gz] = [Var::X, Var::Y, Var::Z].map(|v| g5.var(v));
        let (cx, cy, cz, hw) = (g5.constant(x_plane), g5.constant(ctr5u[1]), g5.constant(ctr5u[2]), g5.constant(0.25 * u28));
        let (sx, sy, sz) = (g5.sub(gx, cx), g5.sub(gy, cy), g5.sub(gz, cz));
        let dx = g5.un(ink_core::graph::UnOp::Abs, sx);
        let dy = g5.un(ink_core::graph::UnOp::Abs, sy);
        let dz = g5.un(ink_core::graph::UnOp::Abs, sz);
        let dxy = g5.max(dx, dy);
        let dxyz = g5.max(dxy, dz);
        let box5 = g5.sub(dxyz, hw);
        let full5 = std::sync::Arc::new(Tape::new(&g5, box5));
        let lat5u = Lattice { o: lat5u_o, s: lat5u_s, cell: &none, shape: &full5, planes: Planes::new() };
        assert!(!missed_in_cell(&full5, &ctx, [1, 0, 0], ctr5u, cell5u, h5, &lat5u, false).found.is_empty());
    }

    #[test]
    fn the_part_past_a_plane_keeps_every_point_rounding_would_lose() {
        use ink_core::graph::{Graph, Var};
        let ctx = Ctx::new(0.0, Vec::new());
        let big = 2f64.powi(52) + 26.0;
        let u = (7.0f64 / 32.0).sqrt();
        let b = [interval::I::new(0.0, 1.0), interval::I::point(big), interval::I::new(0.0, 1.0)];
        let (p, tol) = ([0.625, u, 0.625, 8425463406411645.0 / 4.0], 1.0 / 512.0);
        let x0: V3 = [0.36, big, 1.0];
        let q = beyond(&b, p, tol).expect("a part past the plane");
        assert!((0..3).all(|a| q[a].contains(x0[a])), "{q:?}");
        let mut g = Graph::new();
        let [x, y, z] = [Var::X, Var::Y, Var::Z].map(|v| g.var(v));
        let (k, c, yy, h, m) = (g.constant(0.625), g.constant(u), g.constant(big), g.constant(0.5625), g.constant(-1.0));
        let (kx, kz) = (g.mul(k, x), g.mul(k, z));
        let dy = g.sub(y, yy);
        let cy = g.mul(c, dy);
        let s = g.add(kx, cy);
        let s = g.add(s, kz);
        let face = g.sub(s, h);
        let cut = g.constant(0.375);
        let at = g.sub(x, cut);
        let field = g.select(at, m, face);
        let tape = Tape::new(&g, field);
        let mut v = Vec::new();
        eval_points(&tape, &ctx, &[x0], &mut v);
        assert!(v[0] <= 0.0, "{v:?}");
        assert!(!clear_past(&tape, &ctx, &q, p, tol));
        let near = [b[0], interval::I::point(0.0), b[2]];
        let p = [p[0], p[1], p[2], p[3] - u * big];
        let q = beyond(&near, p, tol).expect("a part past the plane");
        let mut g = Graph::new();
        let [x, y, z] = [Var::X, Var::Y, Var::Z].map(|v| g.var(v));
        let (k, c, h) = (g.constant(0.625), g.constant(u), g.constant(0.5625));
        let (kx, cy, kz) = (g.mul(k, x), g.mul(c, y), g.mul(k, z));
        let s = g.add(kx, cy);
        let s = g.add(s, kz);
        let face = g.sub(s, h);
        let tape = Tape::new(&g, face);
        assert!(eval_interval(&tape, &ctx, q, None).lo <= 0.0 && clear_past(&tape, &ctx, &q, p, tol), "{q:?}");
        let inf = [interval::I::new(0.0, f64::INFINITY), interval::I::new(0.0, 1.0), interval::I::new(0.0, 1.0)];
        assert_eq!(beyond(&inf, [1.0, 0.0, 0.0, 1.0], 0.0), Some(inf));
    }

    #[test]
    fn a_turned_plane_places_its_whole_box_and_nothing_beside_it() {
        let c = (22.5f64).to_radians();
        let k = 1.0 / 3f64.sqrt();
        let region = |n: V3| Region { planes: vec![[n[0], n[1], n[2], 2.0]], any: false, tangent: None, trusted: true, band: GENTLE, whole: true };
        let cases: [(V3, &[(V3, bool)]); 2] = [
            (
                [c.cos(), c.sin(), 0.0],
                &[
                    ([-0.49, 0.49, 0.0], true),
                    ([0.499, -0.499, 0.499], true),
                    ([-1.5 * c.cos(), -1.5 * c.sin(), 0.3], true),
                    ([0.0, 0.9, 0.0], false),
                    ([0.0, 0.0, 0.6], false),
                    ([2.5 * c.cos(), 2.5 * c.sin(), 0.0], false),
                ],
            ),
            (
                [k, k, k],
                &[
                    ([-0.499, -0.499, 0.499], true),
                    ([0.499, -0.499, -0.499], true),
                    ([-2.0 * k, -2.0 * k, -2.0 * k], true),
                    ([0.6, -0.6, 0.0], false),
                    ([3.0 * k, 3.0 * k, 3.0 * k], false),
                ],
            ),
        ];
        for (n, xs) in cases {
            for &(x, placed) in xs {
                assert_eq!(region(n).places([0.0; 3], x, 1.0), placed, "normal {n:?}, point {x:?}");
            }
        }
        let across = |n: V3, v: V3| v3::sub(v, v3::scale(n, v3::dot(v, n))).iter().all(|a| a.abs() <= 0.5);
        assert!(!across([c.cos(), c.sin(), 0.0], [-0.49, 0.49, 0.0]) && !across([k, k, k], [-0.499, -0.499, 0.499]));
    }

    #[test]
    fn a_line_across_a_flush_seam_is_in_material_and_one_across_a_slit_is_not() {
        use ink_core::graph::{Graph, UnOp, Var};
        let s = 0.0625;
        for (param, at) in [(true, 40.0), (false, 0.0)] {
            for gap in [0.0, 0.01 * s] {
                let mut g = Graph::new();
                let [x, y, z] = [Var::X, Var::Y, Var::Z].map(|v| g.var(v));
                let l = if param { g.var(Var::Param(0)) } else { g.constant(at) };
                let slab = |g: &mut Graph, lo: f64, hi: f64| {
                    let (lo, hi) = (g.constant(lo), g.constant(hi));
                    let (lo, hi) = (g.add(l, lo), g.add(l, hi));
                    let (a, b) = (g.sub(x, hi), g.sub(lo, x));
                    let one = g.constant(1.0);
                    let (ay, az) = (g.un(UnOp::Abs, y), g.un(UnOp::Abs, z));
                    let (cy, cz) = (g.sub(ay, one), g.sub(az, one));
                    let m = g.max(a, b);
                    let m = g.max(m, cy);
                    g.max(m, cz)
                };
                let (left, right) = (slab(&mut g, -1.0, 0.0), slab(&mut g, gap, 1.0));
                let part = g.min(left, right);
                let tape = Tape::new(&g, part);
                let ctx = Ctx::new(0.0, if param { vec![at] } else { Vec::new() });
                let (a, b) = ([at - 0.43 * s, 0.17 * s, 0.0], [at + 0.61 * s, -0.29 * s, 0.13 * s]);
                assert_eq!(segment_in_material(&tape, &ctx, a, b, 1e-9 * s), gap == 0.0, "param {param}, gap {gap}");
                let k = g.constant(1e-12);
                let scaled = g.mul(k, part);
                let tape = Tape::new(&g, scaled);
                assert_eq!(segment_in_material(&tape, &ctx, a, b, 1e-9 * s), gap == 0.0, "scaled: param {param}, gap {gap}");
            }
        }
    }

    #[test]
    fn a_sheet_tilted_or_bent_is_followed_to_the_bodies_it_joins() {
        use ink_core::graph::{Graph, NodeId, Var};
        let mut g = Graph::new();
        let at = [Var::X, Var::Y, Var::Z].map(|v| g.var(v));
        let slab = |g: &mut Graph, f: NodeId, lo: f64, hi: f64| {
            let (l, h) = (g.constant(lo), g.constant(hi));
            let (under, over) = (g.sub(l, f), g.sub(f, h));
            g.max(under, over)
        };
        let all = |g: &mut Graph, of: &[NodeId], least: bool| of[1..].iter().fold(of[0], |a, &b| if least { g.min(a, b) } else { g.max(a, b) });
        let boxed = |g: &mut Graph, lo: V3, hi: V3| {
            let sides: Vec<_> = (0..3).map(|a| slab(g, at[a], lo[a], hi[a])).collect();
            all(g, &sides, false)
        };
        let blocks = [boxed(&mut g, [-2.0, -2.0, -2.0], [0.0, 2.0, 2.0]), boxed(&mut g, [1.0, -2.0, -2.0], [3.0, 2.0, 2.0])];
        let seen = |p: V3| p[0] <= 0.0 || p[0] >= 1.0;
        let ctx = Ctx::new(0.0, Vec::new());
        let sides = |g: &mut Graph, sheet: NodeId, from: V3| -> (bool, bool) {
            let part = all(g, &[blocks[0], blocks[1], sheet], true);
            let tape = Arc::new(Tape::new(g, part));
            let mut follow = Follow::new(&tape, &ctx, 0.25);
            follow.from(from, &seen);
            let led = follow.followed();
            let held = || led.at.iter().zip(&led.held).filter(|h| *h.1).map(|h| h.0);
            (held().any(|p| p[0] <= 0.0), held().any(|p| p[0] >= 1.0))
        };
        for to in [1.2, 0.95] {
            let level = boxed(&mut g, [-0.2, -0.5, 0.3], [to, 0.5, 0.302]);
            assert_eq!(sides(&mut g, level, [0.5, 0.1, 0.301]), (true, to > 1.0), "level, to {to}");
            let tilted = {
                let k = g.constant(0.3);
                let kx = g.mul(k, at[0]);
                let across = g.sub(at[2], kx);
                let of = [slab(&mut g, across, 0.3, 0.302), slab(&mut g, at[0], -0.2, to), slab(&mut g, at[1], -0.5, 0.5)];
                all(&mut g, &of, false)
            };
            assert_eq!(sides(&mut g, tilted, [0.5, 0.1, 0.451]), (true, to > 1.0), "tilted, to {to}");
            let bent = {
                let runs =
                    [boxed(&mut g, [-0.2, -0.5, 0.3], [0.5, 0.5, 0.302]), boxed(&mut g, [0.498, -0.5, 0.3], [0.5, 0.5, 0.9]), boxed(&mut g, [0.498, -0.5, 0.898], [to, 0.5, 0.9])];
                all(&mut g, &runs, true)
            };
            assert_eq!(sides(&mut g, bent, [0.2, 0.1, 0.301]), (true, to > 1.0), "bent, to {to}");
        }
        let level = boxed(&mut g, [-0.2, -0.5, 0.3], [1.2, 0.5, 0.302]);
        let part = all(&mut g, &[blocks[0], blocks[1], level], true);
        let tape = Arc::new(Tape::new(&g, part));
        for (most, short) in [(10, true), (MOST, false)] {
            let mut follow = Follow::new(&tape, &ctx, 0.25).at_most(most);
            follow.from([0.5, 0.1, 0.301], &seen);
            assert_eq!(follow.followed().short.is_some(), short, "{most} points");
        }
    }

    #[test]
    fn changes_connection_span_and_empty_touch() {
        let run5: Vec<([i64; 3], V3)> = (0..5).map(|x| ([x, 1, 0], [x as f64, 1.0, 0.0])).collect();
        let res = changes_connection(run5, &|c| c[1] == 0 && (-1..=5).contains(&c[0]) && c[2] == 0);
        assert!(res.as_ref().is_some_and(|(_, _, w)| w.contains("more than a tip's")), "{res:?}");

        let run2: Vec<([i64; 3], V3)> = (0..2).map(|x| ([x, 1, 0], [x as f64, 1.0, 0.0])).collect();
        let res = changes_connection(run2, &|c| c[1] == 0 && (0..=1).contains(&c[0]) && c[2] == 0);
        assert!(res.is_none(), "{res:?}");

        let isolated = vec![([0, 0, 0], [0.0, 0.0, 0.0])];
        let res = changes_connection(isolated, &|_| false);
        assert!(res.as_ref().is_some_and(|(_, _, w)| w.contains("joins no material")), "{res:?}");

        let bridge = vec![([0, 1, 0], [0.0, 1.0, 0.0]), ([0, 2, 0], [0.0, 2.0, 0.0])];
        let res = joins(bridge, &|c| c == [0, 0, 0] || c == [0, 3, 0], &|_| true);
        assert!(res.as_ref().is_some_and(|(_, _, w)| w.contains("2 places apart")), "{res:?}");
    }

    #[test]
    fn a_skin_along_held_material_joins_nothing_and_a_foil_beside_it_does() {
        let sheet: Vec<([i64; 3], V3)> = (0..20).map(|x| ([x, 1, 0], [x as f64, 1.0, 0.0])).collect();
        let seen = |c: [i64; 3]| c[1] == 0 && (0..20).contains(&c[0]) && c[2] == 0;
        assert!(joins(sheet.clone(), &seen, &|_| false).is_some());
        assert!(joins(sheet.clone(), &seen, &|_| true).is_none());
        let res = joins(sheet, &seen, &|c| c[0] != 10);
        assert!(res.as_ref().is_some_and(|(_, _, w)| w.contains("more than a tip's")), "{res:?}");
    }

    #[test]
    fn extreme_field_scaling_matches_unit_scale_planes_and_sliver_walk() {
        use crate::occupancy::occupied_parts;
        use ink_core::graph::{Graph, NodeId, UnOp, Var};

        let ctx = Ctx::new(0.0, Vec::new());
        let h = 0.5;
        let s = h / 4.0;

        let build_tilted_box = |scale: f64| -> Arc<Tape> {
            let mut g = Graph::new();
            let xyz = [Var::X, Var::Y, Var::Z].map(|v| g.var(v));
            let a = 23f64.to_radians();
            let (c, sn) = (a.cos(), a.sin());
            let along = |g: &mut Graph, n: V3, ctr: V3| -> NodeId {
                let mut sum = g.constant(-v3::dot(n, ctr));
                for k in (0..3).filter(|&k| n[k] != 0.0) {
                    let w = g.constant(n[k]);
                    let t = g.mul(w, xyz[k]);
                    sum = g.add(sum, t);
                }
                sum
            };
            let ctr = [0.63, 0.41, 0.52];
            let axes = [[c, sn, 0.0], [-sn, c, 0.0], [0.0, 0.0, 1.0]];
            let half = [0.85, 0.72, 0.68];
            let faces: Vec<NodeId> = (0..3)
                .map(|k| {
                    let d = along(&mut g, axes[k], ctr);
                    let ad = g.un(UnOp::Abs, d);
                    let hk = g.constant(half[k]);
                    g.sub(ad, hk)
                })
                .collect();
            let m01 = g.max(faces[0], faces[1]);
            let raw = g.max(m01, faces[2]);
            let ks = g.constant(scale);
            let root = g.mul(ks, raw);
            Arc::new(Tape::new(&g, root))
        };

        let run = |scale: f64| -> (Vec<Option<[f64; 4]>>, Vec<Option<(Vec<[f64; 4]>, bool, f64, bool)>>, Vec<V3>) {
            let shape = build_tilted_box(scale);
            let mut masks = HashMap::<[i64; 3], u64>::new();
            for iz in -1..=3 {
                for iy in -1..=3 {
                    for ix in -1..=3 {
                        let pts: Vec<V3> = (0..64)
                            .map(|k| {
                                let lo = [ix as f64 * h, iy as f64 * h, iz as f64 * h];
                                [lo[0] + ((k % 4) as f64 + 0.5) * s, lo[1] + (((k / 4) % 4) as f64 + 0.5) * s, lo[2] + ((k / 16) as f64 + 0.5) * s]
                            })
                            .collect();
                        let occ = occupied_parts(&shape, &ctx, &pts, h);
                        let m = occ.iter().enumerate().filter(|(_, o)| o.0 > 0.0).fold(0u64, |m, (k, _)| m | 1u64 << k);
                        if m != 0 {
                            masks.insert([ix, iy, iz], m);
                        }
                    }
                }
            }
            let cell_fn = |i: [i64; 3]| masks.get(&i).copied().unwrap_or(0);
            let lat = Lattice { o: [0.0; 3], s, cell: &cell_fn, shape: &shape, planes: Planes::new() };

            let sample_keys: Vec<[i64; 3]> = (-2..12).step_by(2).flat_map(|z| (-2..12).step_by(2).flat_map(move |y| (-2..12).step_by(2).map(move |x| [x, y, z]))).collect();
            let mut planes = Vec::new();
            let mut regions = Vec::new();
            let mut near_count = 0usize;
            for &k in &sample_keys {
                let t = plane_at(&lat, &ctx, k);
                if let Some(t) = t {
                    if t.near {
                        near_count += 1;
                    }
                    let r = region_at(&lat, &ctx, k, t);
                    let p = lat.centre(k);
                    let (fresh_share, fresh_faces) = crate::occupancy::region_faces(lat.shape, &ctx, &[p], 4.0 * lat.s, true, true);
                    let near_slice: &[usize] = if t.near { &[0] } else { &[] };
                    let (cached_share, cached_faces, _) = region_faces_from_tangent(lat.shape, &ctx, &[p], 4.0 * lat.s / K as f64, vec![t.share], &[t.g], near_slice, true, true);
                    assert!((cached_share[0].0 - fresh_share[0].0).abs() < 1e-12, "scale {scale:e} sample {k:?}: cached vs fresh share");
                    assert_eq!(cached_faces[0].planes.len(), fresh_faces[0].planes.len(), "scale {scale:e} sample {k:?}: cached vs fresh plane count");
                    assert_eq!(cached_faces[0].any, fresh_faces[0].any, "scale {scale:e} sample {k:?}: cached vs fresh any");
                    planes.push(Some(t.plane));
                    regions.push(Some((r.planes, r.trusted, r.band, r.whole)));
                } else {
                    planes.push(None);
                    regions.push(None);
                }
            }
            assert!(near_count > 0, "scale {scale:e}: expected at least one near==true sample");

            let mut found = Vec::new();
            for iz in 0..=2 {
                for iy in 0..=2 {
                    for ix in 0..=2 {
                        let ctr = [(ix as f64 + 0.5) * h, (iy as f64 + 0.5) * h, (iz as f64 + 0.5) * h];
                        let missed = missed_in_cell(&shape, &ctx, [ix, iy, iz], ctr, EVERYWHERE, h, &lat, false);
                        found.extend(missed.found);
                    }
                }
            }
            (planes, regions, found)
        };

        let (base_planes, base_regions, base_found) = run(1.0);
        assert!(base_found.is_empty(), "unit-scale tilted box should have no missed material: {base_found:?}");
        assert!(base_planes.iter().any(Option::is_some));

        for scale in [1e90, 1e-90, 1e160, 1e-160] {
            let (planes, regions, found) = run(scale);
            assert!(found.is_empty(), "scale {scale:e}: false missed-material warnings {found:?}");
            for (i, (got, want)) in planes.iter().zip(&base_planes).enumerate() {
                match (got, want) {
                    (Some(g), Some(w)) => {
                        assert!(g.iter().all(|v| v.is_finite()), "scale {scale:e} sample {i}: non-finite plane {g:?}");
                        assert!((0..4).all(|a| (g[a] - w[a]).abs() < 1e-11), "scale {scale:e} sample {i}: plane {g:?} vs {w:?}");
                    }
                    (None, None) => {}
                    _ => panic!("scale {scale:e} sample {i}: plane presence {got:?} vs {want:?}"),
                }
            }
            for (i, (got, want)) in regions.iter().zip(&base_regions).enumerate() {
                match (got, want) {
                    (Some((gp, gt, gb, gw)), Some((wp, wt, wb, ww))) => {
                        assert_eq!(gp.len(), wp.len(), "scale {scale:e} sample {i}: plane count");
                        assert_eq!((gt, gw), (wt, ww), "scale {scale:e} sample {i}: trusted/whole");
                        assert!((gb - wb).abs() < 1e-11, "scale {scale:e} sample {i}: band {gb} vs {wb}");
                        for (a, b) in gp.iter().zip(wp) {
                            assert!(a.iter().all(|v| v.is_finite()) && (0..4).all(|k| (a[k] - b[k]).abs() < 1e-11), "scale {scale:e} sample {i}: {a:?} vs {b:?}");
                        }
                    }
                    (None, None) => {}
                    _ => panic!("scale {scale:e} sample {i}: region presence mismatch"),
                }
            }
        }
    }

    #[test]
    fn plane_at_survives_overflowing_and_subnormal_tangent_scales() {
        use ink_core::graph::{Graph, Var};

        let ctx = Ctx::new(0.0, Vec::new());
        let s = 0.25;
        let cell_fn = |_: [i64; 3]| u64::MAX;

        let mut g = Graph::new();
        let (x, y) = (g.var(Var::X), g.var(Var::Y));
        let xpy = g.add(x, y);
        let k_huge = g.constant(1.3e308);
        let root_huge = g.mul(k_huge, xpy);
        let shape_huge = Arc::new(Tape::new(&g, root_huge));
        let lat_huge = Lattice { o: [-0.5 * s; 3], s, cell: &cell_fn, shape: &shape_huge, planes: Planes::new() };
        let t_huge = plane_at(&lat_huge, &ctx, [0, 0, 0]).expect("1.3e308 * (x + y) must not be dropped");
        assert!(t_huge.near, "origin lies on the zero plane");
        let inv_r2 = std::f64::consts::FRAC_1_SQRT_2;
        assert!(
            (t_huge.plane[0] - inv_r2).abs() < 1e-14 && (t_huge.plane[1] - inv_r2).abs() < 1e-14 && t_huge.plane[2].abs() < 1e-14 && t_huge.plane[3].abs() < 1e-14,
            "{:?}",
            t_huge.plane
        );
        let r_huge = region_at(&lat_huge, &ctx, [0, 0, 0], t_huge);
        assert!(r_huge.trusted && r_huge.planes.len() == 1 && r_huge.planes[0].iter().all(|v| v.is_finite()));

        let mut g2 = Graph::new();
        let x = g2.var(Var::X);
        let c = g2.constant(0.1);
        let xm = g2.sub(x, c);
        let k_sub = g2.constant(1e-315);
        let root_sub = g2.mul(k_sub, xm);
        let shape_sub = Arc::new(Tape::new(&g2, root_sub));
        let lat_sub = Lattice { o: [-0.5 * s; 3], s, cell: &cell_fn, shape: &shape_sub, planes: Planes::new() };
        let t_sub = plane_at(&lat_sub, &ctx, [0, 0, 0]).expect("subnormal plane must not be dropped");
        assert!(t_sub.near, "x = 0.1 is within s = 0.25 of origin");
        assert!((t_sub.plane[0] - 1.0).abs() < 1e-14 && t_sub.plane[1].abs() < 1e-14 && t_sub.plane[2].abs() < 1e-14, "{:?}", t_sub.plane);
        assert!((t_sub.plane[3] - 0.1).abs() < 1e-6, "plane offset {:?}", t_sub.plane);
        let r_sub = region_at(&lat_sub, &ctx, [0, 0, 0], t_sub);
        assert!(r_sub.trusted && r_sub.planes.len() == 1 && r_sub.planes[0].iter().all(|v| v.is_finite()));
    }
}
