//! What a solve fixes before its cells: the grid, a cell's samples, and the material fields' reads over a box.

use crate::cells::{
    AIR, K, MATERIAL, MAX_DEPTH, PROPERTY, PROPERTY_ROUNDING, PROPERTY_SHRINK, PROPERTY_STEEP, PROPERTY_UNSEEN, THIN, pieces, sample_chords, thin_and_resolved, variation_resolved,
};
use crate::element::sample_xi;
use crate::eval::{Ctx, eval_interval, eval_points};
use crate::occupancy::{Classified, Cov, at_xi, occupied_spread, spread_moments};
use crate::octree::{Cell, Grid, root_for};
use crate::report::{NamedMessage, Subject};
use crate::surface::{Facet, part_surface, surface_samples};
use crate::tape::Tape;
use crate::{Boundary, Fix, Held, Physics, RegionSel, Setup};
use ink_core::graph::{BinOp, UnOp, Var};
use ink_core::tape::{self, Names, Op};
use ink_core::{V3, eval, grid, interval, v3};
use std::collections::HashMap;
use std::sync::Arc;
use std::sync::atomic::{AtomicU64, Ordering};

use super::SolveError;

pub(super) struct Study<'a> {
    pub(super) s: &'a Setup,
    pub(super) ctx: &'a Ctx,
    pub(super) ndof: usize,
    pub(super) ne: usize,
    pub(super) h: f64,
    pub(super) mirrors: Vec<(usize, f64)>,
    pub(super) dims: [i64; 3],
    pub(super) lo: V3,
    pub(super) total_cells: i64,
    pub(super) grid: Grid,
    pub(super) root: Cell,
    pub(super) xis: Vec<V3>,
    pub(super) w_q: f64,
    pub(super) full_xi: Vec<V3>,
    pub(super) default_nu: f64,
    pub(super) props: Vec<&'a Tape>,
    /// Per tape in `props`: SSA pairs `(shape_idx, prop_idx)` computing the same sub-expression
    /// as `s.shape`, so `shape <= 0` bounds clamp them (`solid_fields`).
    shared: Vec<Vec<(usize, usize)>>,
    pub(super) series: bool,
    pub(super) judge: f64,
    pub(super) tiles: usize,
    pub(super) thin_branches: Vec<crate::slivers::ThinBranch>,
    /// A fix with free motions holds its region's mean motion (RBE3) unless rigid: held rigidly,
    /// a pinned column's end could not spread and read Euler's factor 0.6% low at nu 0.3.
    pub(super) distributing: Vec<bool>,
    pub(super) timed: Vec<bool>,
    held_t: AtomicU64,
}

impl<'a> Study<'a> {
    pub(super) fn new(s: &'a Setup, ctx: &'a Ctx) -> Result<Self, SolveError> {
        let ndof = s.physics.ndof();
        let ne = 8 * ndof;
        let h = s.h;

        let mirrors: Vec<_> = s
            .fixes
            .iter()
            .filter_map(|f| match f.boundary {
                Boundary::Mirror { axis, at } => Some((axis, at)),
                _ => None,
            })
            .collect();
        let mut seen_axes = [false; 3];
        for &(axis, at) in &mirrors {
            if axis >= 3 || !at.is_finite() || std::mem::replace(&mut seen_axes[axis], true) || ndof != 3 {
                return Err(SolveError::InvalidMirror("declare at most one finite mirror coordinate per axis in an elastic study".into()));
            }
            if s.body.as_ref().is_some_and(|(_, g)| g[axis] != 0.0) {
                return Err(SolveError::InvalidMirror("gravity acts across a declared mirror. Model the whole part with the same gravity vector on both sides".into()));
            }
            let mut plane = std::array::from_fn(|a| interval::I::new(s.lo[a], s.hi[a]));
            plane[axis] = interval::I::point(at);
            for (fi, f) in s.fixes.iter().enumerate() {
                let u = match &f.value[axis] {
                    Held::Number(v) => interval::I::point(*v),
                    Held::Field(t) => eval_interval(t, ctx, plane, None),
                };
                if f.dofs[axis] && (u.lo != 0.0 || u.hi != 0.0) && f.region.may_touch(ctx, plane) {
                    return Err(SolveError::named(
                        s,
                        NamedMessage::with_subject(
                            "cannot establish zero normal displacement at the mirror under fix '",
                            Subject::Fix(fi),
                            "'. Move the support off the cut or model the whole part",
                        ),
                    ));
                }
            }
        }

        // Grid lines at multiples of h from the origin, not from the (slack) bounds: a face at a
        // round coordinate then lies on cell boundaries, and the 2h grid nests in this one.
        let first: [i64; 3] = std::array::from_fn(|a| (s.lo[a] / h).floor() as i64 - 1);
        let dims: [i64; 3] = std::array::from_fn(|a| (s.hi[a] / h).ceil() as i64 + 1 - first[a]);
        let lo: V3 = std::array::from_fn(|a| first[a] as f64 * h);
        let total_cells = dims.iter().product::<i64>();
        if total_cells > 400_000_000 {
            return Err(format!("grid of {dims:?} cells is too fine; increase res").into());
        }
        let (grid, root) = root_for(lo, [lo[0] + dims[0] as f64 * h, lo[1] + dims[1] as f64 * h, lo[2] + dims[2] as f64 * h], h, 1);
        let xis = sample_xi(K);
        let w_q = 8.0 / xis.len() as f64;

        let default_nu = match s.physics {
            Physics::Elastic { nu } => nu,
            Physics::Heat => 0.0,
        };
        let mass_read = s.modes > 0 || s.transient.is_some();
        let props: Vec<&Tape> =
            [s.coef_const.is_none().then_some(&*s.coef), s.nu.as_deref(), s.strength.as_deref(), s.body.as_ref().map(|b| &*b.0), s.density.as_deref().filter(|_| mass_read)]
                .into_iter()
                .flatten()
                .collect();
        let shared = shared_with_shape(&s.shape, &props);
        let series = s.coef_const.is_none();
        let judge = s.split_as.unwrap_or(h);
        // Material is judged over the `split_as` grid's cells tiling a cell, so a coarser grid
        // stops splitting where the claim's grid does.
        let tiles = (h / judge).round().max(1.0) as usize;
        let distributing: Vec<bool> =
            s.fixes.iter().map(|f| !f.free.is_empty() && !f.rigid && f.film.is_none() && !matches!(f.boundary, Boundary::Mirror { .. }) && ndof == 3).collect();
        let full_xi = sample_xi(2);
        let timed: Vec<bool> = s.fixes.iter().map(|f| f.value.iter().any(|v| matches!(v, Held::Field(t) if Names::of(&[&**t], ctx).reads_t))).collect();
        if let Some(fi) = timed.iter().position(|&t| t)
            && s.transient.is_none()
        {
            return Err(SolveError::named(
                s,
                NamedMessage::with_subject("fix '", Subject::Fix(fi), "' holds a value that varies in time (t): only a transient study steps through time"),
            ));
        }
        let held_t = AtomicU64::new(s.transient.filter(|_| timed.contains(&true)).map_or(ctx.t, |tr| tr.duration).to_bits());
        let thin_branches = crate::slivers::ThinBranch::in_union(&s.shape, ctx, std::array::from_fn(|a| interval::I::new(s.lo[a], s.hi[a])), h / K as f64);
        Ok(Study {
            s,
            ctx,
            ndof,
            ne,
            h,
            mirrors,
            dims,
            lo,
            total_cells,
            grid,
            root,
            xis,
            w_q,
            full_xi,
            default_nu,
            props,
            shared,
            series,
            judge,
            tiles,
            thin_branches,
            distributing,
            timed,
            held_t,
        })
    }

    pub(super) fn in_grid(&self, i: [i64; 3]) -> bool {
        (0..3).all(|a| i[a] >= 0 && i[a] < self.dims[a])
    }

    pub(super) fn lin(&self, i: [i64; 3]) -> usize {
        grid::index(i.map(|v| v as usize), self.dims.map(|v| v as usize))
    }

    /// By grid cell, then a child's place on the finest lattice (a grid cell's children may differ in size).
    pub(super) fn order(&self, c: &Classified) -> (usize, u32, u32, u32) {
        let at = |a: usize| u32::from(c.sub[a]) << (MAX_DEPTH - c.level);
        (self.lin(c.idx), at(2), at(1), at(0))
    }

    pub(super) fn coef_at(&self, pts: &[V3]) -> Vec<f64> {
        match self.s.coef_const {
            Some(c) => vec![c; pts.len()],
            None => eval_at(&self.s.coef, self.ctx, pts),
        }
    }

    pub(super) fn nu_at(&self, pts: &[V3]) -> Vec<f64> {
        match &self.s.nu {
            None => vec![self.default_nu; pts.len()],
            Some(t) => eval_at(t, self.ctx, pts),
        }
    }

    pub(super) fn hulls(&self, ctr: V3, size: f64) -> Vec<interval::I> {
        eval_fields(&self.props, self.series, self.ctx, shrunk(ctr, size))
    }

    /// The fields' ranges over the material (`shape <= 0`) in `b`, `None` where proven all air:
    /// HC4 contraction, then a shallow octree where solid samples do not witness the range.
    pub(super) fn solid_fields(&self, b: [interval::I; 3]) -> Option<Vec<interval::I>> {
        let whole = eval_fields(&self.props, self.series, self.ctx, b);
        if flat(&whole) {
            return Some(whole);
        }
        let (sr, tight) = self.solid_fields_hc4(b, &whole)?;
        if sr.hi <= 0.0 || flat(&tight) || self.solid_range_witnessed(b, &tight) {
            return Some(tight);
        }
        let mut acc = None;
        self.solid_fields_in(b, 0, &mut acc);
        let mut acc = acc?.into_iter().zip(&tight).map(|(a, t)| meet(a, *t)).collect::<Option<Vec<_>>>()?;
        if self.series {
            let n = self.props.len();
            acc[n] = meet(acc[n], inv_range(acc[0]))?;
        }
        Some(acc)
    }

    fn solid_fields_hc4(&self, b: [interval::I; 3], whole: &[interval::I]) -> Option<(interval::I, Vec<interval::I>)> {
        let Study { s, ctx, ref props, ref shared, series, .. } = *self;
        let mut s_vals = Vec::new();
        let sr = eval::eval_interval_clamped(&s.shape, ctx, b, &[], &mut s_vals)?;
        if sr.clear_of_surface() {
            return None;
        }
        if sr.hi <= 0.0 {
            return Some((sr, whole.to_vec()));
        }
        let orig = s_vals.clone();
        if !contract_solid(&s.shape.ssa, &mut s_vals) {
            return None;
        }
        let mut out = whole.to_vec();
        let (mut p_vals, mut clamps) = (Vec::new(), Vec::new());
        for (k, prop) in props.iter().enumerate() {
            if width(&out[k]) == 0.0 {
                continue;
            }
            clamps.clear();
            for &(si, pi) in &shared[k] {
                let (o, cur) = (orig[si], s_vals[si]);
                if (cur.lo > o.lo || cur.hi < o.hi) && !cur.lo.is_nan() && !cur.hi.is_nan() {
                    clamps.push((pi, cur));
                }
            }
            if clamps.is_empty() {
                continue;
            }
            out[k] = meet(eval::eval_interval_clamped(prop, ctx, b, &clamps, &mut p_vals)?, out[k])?;
        }
        if series {
            let n = props.len();
            out[n] = meet(inv_range(out[0]), out[n])?;
        }
        Some((sr, out))
    }

    /// Whether solid samples in `b` (corners, centre) already reach both ends of each varying
    /// range in `r`: then subdividing cannot narrow it.
    fn solid_range_witnessed(&self, b: [interval::I; 3], r: &[interval::I]) -> bool {
        let mut pts = Vec::with_capacity(9);
        pts.push([b[0].mid(), b[1].mid(), b[2].mid()]);
        for o in 0..8usize {
            pts.push(std::array::from_fn(|a| if o >> a & 1 == 1 { b[a].hi } else { b[a].lo }));
        }
        let sv = eval_at(&self.s.shape, self.ctx, &pts);
        let solid: Vec<V3> = pts.into_iter().zip(sv).filter_map(|(p, v)| (v <= 0.0).then_some(p)).collect();
        if solid.len() < 2 {
            return false;
        }
        let mut pv = Vec::new();
        for (k, prop) in self.props.iter().enumerate() {
            if width(&r[k]) == 0.0 {
                continue;
            }
            eval_points(prop, self.ctx, &solid, &mut pv);
            let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
            for &v in &pv {
                if v.is_finite() {
                    lo = lo.min(v);
                    hi = hi.max(v);
                }
            }
            if !lo.is_finite() || !same(lo, r[k].lo) || !same(hi, r[k].hi) {
                return false;
            }
        }
        true
    }

    fn solid_fields_in(&self, b: [interval::I; 3], depth: u8, acc: &mut Option<Vec<interval::I>>) {
        let covered = |acc: &Option<Vec<interval::I>>, f: &[interval::I]| acc.as_deref().is_some_and(|a| a.iter().zip(f).all(|(x, y)| x.lo <= y.lo && y.hi <= x.hi));
        let mid: V3 = std::array::from_fn(|a| b[a].mid());
        let mut cut: Vec<([interval::I; 3], Vec<interval::I>)> = Vec::new();
        for o in 0..8usize {
            let sub: [interval::I; 3] = std::array::from_fn(|a| if o >> a & 1 == 1 { interval::I::new(mid[a], b[a].hi) } else { interval::I::new(b[a].lo, mid[a]) });
            let whole = eval_fields(&self.props, self.series, self.ctx, sub);
            let (sr, f) = if flat(&whole) {
                let sr = eval_interval(&self.s.shape, self.ctx, sub, None);
                if sr.clear_of_surface() {
                    continue;
                }
                (sr, whole)
            } else if let Some(res) = self.solid_fields_hc4(sub, &whole) {
                res
            } else {
                continue;
            };
            if covered(acc, &f) {
                continue;
            }
            if sr.hi <= 0.0 || flat(&f) || depth + 1 >= SOLID_FIELDS_DEPTH {
                match acc {
                    None => *acc = Some(f),
                    Some(a) => {
                        for (x, y) in a.iter_mut().zip(&f) {
                            x.lo = x.lo.min(y.lo);
                            x.hi = x.hi.max(y.hi);
                        }
                    }
                }
            } else {
                cut.push((sub, f));
            }
        }
        for (sub, f) in cut {
            if !covered(acc, &f) {
                self.solid_fields_in(sub, depth + 1, acc);
            }
        }
    }

    pub(super) fn solid_hulls(&self, ctr: V3, size: f64) -> Option<Vec<interval::I>> {
        self.solid_fields(shrunk(ctr, size))
    }

    /// Whether the material's ranges `r` over a box are resolved at its size. An all-air inner
    /// box falls back to unconditioned `hulls`, so `r = 0` cannot relax the half-to-full ceiling.
    pub(super) fn resolved_box(&self, ctr: V3, size: f64, r: &[interval::I]) -> bool {
        if flat(r) {
            return true;
        }
        let (Some(quarter), Some(half)) = (self.solid_hulls(ctr, 0.25 * size), self.solid_hulls(ctr, 0.5 * size)) else {
            let (q, h, f) = (self.hulls(ctr, 0.25 * size), self.hulls(ctr, 0.5 * size), self.hulls(ctr, size));
            return (0..r.len()).all(|k| width(&r[k]) == 0.0 || variation_resolved(width(&q[k]), width(&h[k]), width(&f[k])));
        };
        (0..r.len()).all(|k| variation_resolved(width(&quarter[k]), width(&half[k]), width(&r[k])))
    }

    /// Bounded over the full box: a sound outer bound on slopes over `shape <= 0`.
    pub(super) fn slopes(&self, ctr: V3, size: f64, r: &[interval::I]) -> Vec<Option<interval::G>> {
        let b = shrunk(ctr, size);
        let inv = self.series && width(&r[self.props.len()]) != 0.0;
        self.props.iter().enumerate().map(|(k, t)| (width(&r[k]) != 0.0 || k == 0 && inv).then(|| eval::eval_interval_grad(t, self.ctx, b))).collect()
    }

    /// No steeper than `PROPERTY_STEEP` allows: rejects jumps, and judges 1/k too, as a soft film
    /// in series is steep in 1/k while small in k's range.
    pub(super) fn gentle(&self, size: f64, r: &[interval::I], g: &[Option<interval::G>]) -> bool {
        let steep = |g: &Option<interval::G>, over: f64, w: f64| g.as_ref().is_some_and(|g| interval::lipschitz(g) / over * size <= PROPERTY_STEEP * w);
        let n = self.props.len();
        (0..n).all(|k| width(&r[k]) == 0.0 || steep(&g[k], 1.0, width(&r[k])))
            && (!self.series || width(&r[n]) == 0.0 || r[0].lo > 0.0 && r[0].hi.is_finite() && steep(&g[0], r[0].lo * r[0].lo, width(&r[n])))
    }

    /// A range reaching `PROPERTY_UNSEEN` past what the centres round take (`at`) may hide a film
    /// every grid misses. Interval bounds overreach on polynomials, so retry slope-bounded
    /// (`within`), then by eighths: a slope bound's overreach is first order in size.
    pub(super) fn seen(&self, ctr: V3, size: f64, r: &[interval::I], at: impl Fn(usize) -> (f64, f64, f64)) -> bool {
        let Study { ctx, ref props, .. } = *self;
        let half = 0.5 * size * (1.0 - PROPERTY_SHRINK);
        let whole = shrunk(ctr, size);
        let halves: Vec<V3> = (0..8).map(|i| std::array::from_fn(|a| ctr[a] + 0.25 * size * if i >> a & 1 == 1 { 1.0 } else { -1.0 })).collect();
        let half_box =
            |c: V3| -> [interval::I; 3] { std::array::from_fn(|a| if c[a] < ctr[a] { interval::I::new(ctr[a] - half, ctr[a]) } else { interval::I::new(ctr[a], ctr[a] + half) }) };
        let mut v = Vec::new();
        props.iter().zip(r).enumerate().all(|(k, (t, r))| {
            if width(r) == 0.0 {
                return true;
            }
            let (centre, lo, hi) = at(k);
            if !centre.is_finite() || !lo.is_finite() || !hi.is_finite() {
                return false;
            }
            let inside = |b: interval::I| b.hi <= hi + (PROPERTY_UNSEEN + PROPERTY_ROUNDING) * hi.abs() && b.lo >= lo - (PROPERTY_UNSEEN + PROPERTY_ROUNDING) * lo.abs();
            inside(*r) || inside(within(*r, centre, &eval::eval_interval_grad(t, ctx, whole), half)) || {
                eval_points(t, ctx, &halves, &mut v);
                halves.iter().zip(&v).all(|(&c, &at)| {
                    let b = half_box(c);
                    inside(within(eval_interval(t, ctx, b, None), at, &eval::eval_interval_grad(t, ctx, b), 0.25 * size))
                })
            }
        })
    }

    pub(super) fn seen_round(&self, ctr: V3, size: f64, r: &[interval::I]) -> bool {
        let pts: Vec<V3> = (0..27).map(|i| std::array::from_fn(|a| ctr[a] + ((i / 3usize.pow(a as u32) % 3) as f64 - 1.0) * size)).collect();
        let sv = eval_at(&self.s.shape, self.ctx, &pts);
        let in_part: [bool; 27] = std::array::from_fn(|j| sv[j] <= 0.0);
        let values: Vec<Vec<f64>> = self.props.iter().map(|t| eval_at(t, self.ctx, &pts)).collect();
        self.seen(ctr, size, r, |k| seen_bounds(&std::array::from_fn(|j| values[k][j]), &in_part))
    }

    /// A cell's (thin, resolved) PROPERTY bits. Resolved where its judged tiles are resolved and
    /// `gentle`, and every floor box is resolved and `seen`: a film hides only within one floor box.
    pub(super) fn property(&self, ctr: V3, size: f64, level: u8) -> (u8, u8) {
        let Study { ref props, tiles, .. } = *self;
        if props.is_empty() || self.solid_hulls(ctr, size).is_none_or(|r| flat(&r)) {
            return (0, PROPERTY);
        }
        let side = size / tiles as f64;
        let judged = tiling(ctr, size, tiles).all(|c| {
            let Some(r) = self.solid_hulls(c, side) else { return true };
            self.resolved_box(c, side, &r) && self.gentle(side, &r, &self.slopes(c, side, &r))
        });
        let n = tiles << (MAX_DEPTH - level);
        let floor = size / n as f64;
        let floors = || {
            let m = n + 2;
            let lattice: Vec<V3> = (0..m * m * m).map(|i| std::array::from_fn(|a| ctr[a] - 0.5 * size + floor * ((i / m.pow(a as u32) % m) as f64 - 0.5))).collect();
            let shape_v = eval_at(&self.s.shape, self.ctx, &lattice);
            let values: Vec<Vec<f64>> = props.iter().map(|t| eval_at(t, self.ctx, &lattice)).collect();
            tiling(ctr, size, n).enumerate().all(|(i, c)| {
                let at = |a: usize| i / n.pow(a as u32) % n + 1;
                let idx = |j: usize| {
                    let o: [usize; 3] = std::array::from_fn(|a| at(a) + j / 3usize.pow(a as u32) % 3 - 1);
                    o[0] + m * (o[1] + m * o[2])
                };
                let in_part: [bool; 27] = std::array::from_fn(|j| shape_v[idx(j)] <= 0.0);
                let Some(r) = self.solid_hulls(c, floor) else { return true };
                self.resolved_box(c, floor, &r) && self.seen(c, floor, &r, |k| seen_bounds(&std::array::from_fn(|j| values[k][idx(j)]), &in_part))
            })
        };
        if judged && floors() { (0, PROPERTY) } else { (PROPERTY, 0) }
    }

    pub(super) fn sampled(&self, t: &Tape, ctr: V3, size: f64) -> (Vec<V3>, Vec<(f64, V3, Cov)>, u64) {
        let Study { ctx, ref xis, .. } = *self;
        let pts: Vec<V3> = xis.iter().map(|&xi| at_xi(ctr, size, xi)).collect();
        let occ = occupied_spread(t, ctx, &pts, xis, size);
        let material = occ.iter().enumerate().fold(0u64, |m, (i, &(o, _, _))| if o > 0.0 { m | 1 << i } else { m });
        (pts, occ, material)
    }

    pub(super) fn full_cells(&self, ctrs: &[V3], size: f64) -> Vec<(u8, u8, Option<f64>)> {
        let Study { s, ctx, h, judge, .. } = *self;
        sample_chords(&s.shape, ctx, ctrs, size, THIN * size * (judge / h).max(1.0))
            .into_iter()
            .map(|c| match c[0] {
                Some(v) if v < THIN * size => (MATERIAL, 0, Some(v)),
                Some(v) => (0, MATERIAL, Some(v)),
                None => (0, 0, None),
            })
            .collect()
    }

    /// Samples `mask` holding exactly two materials: Some(the axis they layer along, which layers
    /// hold the larger), or Some(None) where not layered. None for one material or a gradient.
    pub(super) fn layered(&self, co: &[f64], mask: u64) -> Option<Option<(usize, u8)>> {
        let xis = &self.xis;
        let of = || (0..co.len()).filter(|i| mask >> i & 1 == 1);
        let (lo, hi) = of().fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), i| (l.min(co[i]), h.max(co[i])));
        if same(lo, hi) || !of().all(|i| same(co[i], lo) || same(co[i], hi)) {
            return None;
        }
        let along = |i: usize, a: usize| (((xis[i][a] + 1.0) * 0.5 * K as f64) as usize).min(K - 1);
        Some((0..3).find_map(|a| {
            let mut at = [None; K];
            of().all(|i| *at[along(i, a)].get_or_insert(same(co[i], hi)) == same(co[i], hi)).then(|| (a, (0..K).fold(0u8, |b, k| b | u8::from(at[k] == Some(true)) << k)))
        }))
    }

    /// A confirmed solid point in each occupied sample: its material centroid, else a local
    /// search, as curved or thin geometry can put the centroid in air.
    pub(super) fn solid_sample_pts(&self, t: &Tape, size: f64, pts: &[V3], occ: &[(f64, V3, Cov)]) -> Vec<Option<V3>> {
        self.solid_pts_of(t, size, pts, &self.xis, occ)
    }

    /// Where each sample of a piece reads its properties: its confirmed solid point, else the
    /// nearest in the piece. A sliver's centre is air, where a density step read 8x the part's.
    pub(super) fn material_pts(&self, t: &Tape, size: f64, pts: &[V3], xs: &[V3], occ: &[(f64, V3, Cov)], mask: Option<u64>) -> Vec<Option<V3>> {
        let mut out = self.solid_pts_of(t, size, pts, xs, occ);
        let of = |i: usize| mask.is_none_or(|m| m >> i & 1 == 1);
        let confirmed: Vec<V3> = out.iter().enumerate().filter(|&(i, _)| of(i)).filter_map(|x| *x.1).collect();
        for (i, q) in out.iter_mut().enumerate().filter(|(i, q)| q.is_none() && of(*i) && occ[*i].0 > 0.0) {
            *q = confirmed.iter().copied().min_by(|a, b| v3::norm(v3::sub(*a, pts[i])).total_cmp(&v3::norm(v3::sub(*b, pts[i]))));
        }
        out
    }

    fn solid_pts_of(&self, t: &Tape, size: f64, pts: &[V3], xs: &[V3], occ: &[(f64, V3, Cov)]) -> Vec<Option<V3>> {
        let mut out: Vec<Option<V3>> = vec![None; pts.len()];
        let mut check_idx = Vec::with_capacity(pts.len());
        let mut check_pts = Vec::with_capacity(pts.len());
        for (i, (&p, &(o, xi, _))) in pts.iter().zip(occ).enumerate() {
            if o <= 0.0 {
                continue;
            }
            check_idx.push(i);
            check_pts.push(if o < 1.0 { std::array::from_fn(|a| p[a] + (xi[a] - xs[i][a]) * 0.5 * size) } else { p });
        }
        if check_pts.is_empty() {
            return out;
        }
        let mut sv = Vec::new();
        eval_points(t, self.ctx, &check_pts, &mut sv);
        let mut bad = Vec::new();
        for ((&i, &c), &v) in check_idx.iter().zip(&check_pts).zip(&sv) {
            if v <= 0.0 {
                out[i] = Some(c);
            } else {
                bad.push((i, c));
            }
        }
        if bad.is_empty() {
            return out;
        }
        let s = size / K as f64;
        let half = 0.5 * s;
        let grads = crate::eval::eval_grads(t, self.ctx, &bad.iter().map(|&(_, c)| c).collect::<Vec<V3>>());
        const PER_BAD: usize = 27 + 8 + 2;
        let mut probes = Vec::with_capacity(bad.len() * PER_BAD);
        for (&(i, c), g) in bad.iter().zip(&grads) {
            let p = pts[i];
            let (d, q) = ([-half, 0.0, half], [-0.25 * s, 0.25 * s]);
            probes.extend((0..27).map(|o| [p[0] + d[o % 3], p[1] + d[o / 3 % 3], p[2] + d[o / 9]]));
            probes.extend((0..8).map(|o| [p[0] + q[o & 1], p[1] + q[o >> 1 & 1], p[2] + q[o >> 2]]));
            let n2 = g[1] * g[1] + g[2] * g[2] + g[3] * g[3];
            for scale in [1.0, 1.05] {
                let step = if n2 > 0.0 && g[0].is_finite() { scale * g[0] / n2 } else { 0.0 };
                probes.push(std::array::from_fn(|a| (c[a] - step * g[a + 1]).clamp(p[a] - half, p[a] + half)));
            }
        }
        eval_points(t, self.ctx, &probes, &mut sv);
        let mut still_bad = Vec::new();
        for (k, &(i, _)) in bad.iter().enumerate() {
            let base = k * PER_BAD;
            if let Some((best_p, _)) = probes[base..base + PER_BAD].iter().zip(&sv[base..base + PER_BAD]).filter(|&(_, &v)| v <= 0.0).min_by(|a, b| a.1.total_cmp(b.1)) {
                out[i] = Some(*best_p);
            } else {
                still_bad.push(i);
            }
        }
        if still_bad.is_empty() {
            return out;
        }
        // Rare: a narrow ring missed by the coarse probes, its centroid in air at zero gradient.
        const GRID5: usize = 125;
        let step = 0.25 * s;
        let lattice: Vec<V3> = still_bad
            .iter()
            .flat_map(|&i| (0..GRID5).map(move |o| [o % 5, o / 5 % 5, o / 25].map(|v| v as f64 - 2.0)).map(move |d| [0, 1, 2].map(|a| pts[i][a] + d[a] * step)))
            .collect();
        let lgrads = crate::eval::eval_grads(t, self.ctx, &lattice);
        let mut take = |i: usize, found: Result<V3, Option<(V3, [f64; 4])>>, active: &mut Vec<(usize, V3, [f64; 4])>| match found {
            Ok(p) => out[i] = Some(p),
            Err(from) => active.extend(from.map(|(p, g)| (i, p, g))),
        };
        let mut active = Vec::new();
        for (k, &i) in still_bad.iter().enumerate() {
            let at = k * GRID5..(k + 1) * GRID5;
            take(i, lowest(&lattice[at.clone()], &lgrads[at]), &mut active);
        }
        for _ in 0..4 {
            if active.is_empty() {
                break;
            }
            let mut cands = Vec::with_capacity(active.len() * 2);
            for &(i, q, g) in &active {
                let p = pts[i];
                let n2 = g[1] * g[1] + g[2] * g[2] + g[3] * g[3];
                let base = g[0] / n2;
                let over = (1.05 * base).max(base + 1e-12 * s * n2.sqrt().recip());
                for step in [base, over] {
                    let step = if step.is_finite() { step } else { 0.0 };
                    cands.push(std::array::from_fn(|a| (q[a] - step * g[a + 1]).clamp(p[a] - half, p[a] + half)));
                }
            }
            let cgrads = crate::eval::eval_grads(t, self.ctx, &cands);
            let mut next = Vec::new();
            for (k, &(i, _, _)) in active.iter().enumerate() {
                take(i, lowest(&cands[2 * k..2 * k + 2], &cgrads[2 * k..2 * k + 2]), &mut next);
            }
            active = next;
        }
        out
    }

    /// A cut cell's pieces, each a cell of its own (a gap the samples resolve splits the cell).
    #[allow(clippy::too_many_arguments)]
    pub(super) fn pieces_of(&self, t: &Arc<Tape>, idx: [i64; 3], level: u8, sub: [u16; 3], size: f64, pts: &[V3], occ: &[(f64, V3, Cov)], material: u64) -> Vec<Classified> {
        let Study { s, ctx, h, judge, w_q, .. } = *self;
        // Properties are read at a confirmed solid point, not the sample's centre, which can lie
        // in air where `by-body` switches to a neighbouring body.
        let varying_stiffness = s.coef_const.is_none() || s.nu.is_some();
        let solid_pts = if varying_stiffness { self.solid_sample_pts(t, size, pts, occ) } else { Vec::new() };
        let solid: Vec<(usize, V3)> = solid_pts.iter().enumerate().filter_map(|(i, p)| p.map(|q| (i, q))).collect();
        let mut co = vec![s.coef_const.unwrap_or(1.0); pts.len()];
        let mut nus = vec![self.default_nu; pts.len()];
        if !solid.is_empty() {
            let at: Vec<V3> = solid.iter().map(|x| x.1).collect();
            for ((&(i, _), c), n) in solid.iter().zip(self.coef_at(&at)).zip(self.nu_at(&at)) {
                co[i] = c;
                nus[i] = n;
            }
        }
        let reach = THIN * size * (judge / h).max(1.0);
        let mut chords = sample_chords(&s.shape, ctx, pts, size, reach);
        // A phase off a sample's centre line (a part's corner past two faces, a hollow corner's
        // air) is read through its own centroid: else a plate's cells round a hole split to the floor.
        let off_line: Vec<(usize, usize, V3)> = (0..pts.len())
            .flat_map(|i| [(i, 0, occ[i].0 > 0.0), (i, 1, occ[i].0 < 1.0)])
            .filter(|&(i, phase, held)| held && chords[i][phase].is_none())
            .map(|(i, phase, _)| {
                let of_material: V3 = std::array::from_fn(|a| (occ[i].1[a] - self.xis[i][a]) * 0.5 * size);
                let share = if phase == 0 { 1.0 } else { -occ[i].0 / (1.0 - occ[i].0) };
                (i, phase, std::array::from_fn(|a| pts[i][a] + share * of_material[a]))
            })
            .collect();
        if !off_line.is_empty() {
            let through = sample_chords(&s.shape, ctx, &off_line.iter().map(|x| x.2).collect::<Vec<V3>>(), size, reach);
            for (&(i, phase, _), c) in off_line.iter().zip(&through) {
                chords[i][phase] = c[phase];
            }
        }
        // A phase no chord point fell in is thinner than their spacing (a foil): thin, unmeasured.
        for (c, &(o, _, _)) in chords.iter_mut().zip(occ) {
            if o > 0.0 && c[0].is_none() {
                c[0] = Some(0.0);
            }
            if o < 1.0 && c[1].is_none() {
                c[1] = Some(0.0);
            }
        }
        let [(thin_m, resolved_m), (thin_a, resolved_a)] = thin_and_resolved(occ, &chords, size);
        let air_narrowest = chords.iter().filter_map(|c| c[1]).min_by(f64::total_cmp);
        let mut kept = Vec::new();
        for mask in pieces(material) {
            let in_piece = |i: usize| mask >> i & 1 == 1;
            // A piece with no confirmed solid point is never read at air: it stays unresolved
            // (`PROPERTY`), so refinement splits it and `material_held` cannot clear it.
            let any_unconfirmed = varying_stiffness && (0..pts.len()).any(|i| in_piece(i) && solid_pts[i].is_none());
            let piece_confirmed: Vec<(usize, V3)> = if any_unconfirmed { solid.iter().copied().filter(|&(j, _)| in_piece(j)).collect() } else { Vec::new() };
            let unconfirmed_material = any_unconfirmed && piece_confirmed.is_empty();
            let mut m = [0.0; 27];
            let (mut vol, mut csum, mut nusum) = (0.0, 0.0, 0.0);
            let mut piece_nu: Option<Option<f64>> = None;
            for (i, &(o, xi, cov)) in occ.iter().enumerate() {
                if !in_piece(i) {
                    continue;
                }
                let src = if !varying_stiffness || solid_pts[i].is_some() {
                    i
                } else {
                    let p = pts[i];
                    let d2 = |a: &V3| (a[0] - p[0]).powi(2) + (a[1] - p[1]).powi(2) + (a[2] - p[2]).powi(2);
                    let pool = if piece_confirmed.is_empty() { &solid } else { &piece_confirmed };
                    pool.iter().min_by(|(_, a), (_, b)| d2(a).total_cmp(&d2(b))).map_or(i, |&(j, _)| j)
                };
                let (c, nu) = (co[src], nus[src]);
                // A uniform nu is kept exactly (its mean could round off it).
                piece_nu = match piece_nu {
                    None => Some(Some(nu)),
                    Some(Some(first)) if first == nu => Some(Some(first)),
                    _ => Some(None),
                };
                let w_q = w_q * o;
                vol += w_q;
                csum += w_q * c;
                nusum += w_q * nu;
                for (m, v) in m.iter_mut().zip(spread_moments(xi, &cov)) {
                    *m += w_q * c * v;
                }
            }
            kept.push(Classified {
                idx,
                frac: vol / 8.0,
                coef: csum / vol,
                nu: piece_nu.flatten().unwrap_or(nusum / vol),
                moments: Some(m),
                tape: Some(t.clone()),
                mask,
                thin: if thin_m & mask != 0 { MATERIAL } else { 0 } | if thin_a != 0 { AIR } else { 0 } | if unconfirmed_material { PROPERTY } else { 0 },
                resolved: if resolved_m & mask != 0 { MATERIAL } else { 0 } | if resolved_a != 0 { AIR } else { 0 },
                unconfirmed_material,
                level,
                sub,
                thinnest: (0..64).filter(|&i| in_piece(i)).filter_map(|i| chords[i][0]).chain(air_narrowest).min_by(f64::total_cmp),
                lam: None,
            });
        }
        kept
    }

    pub(super) fn one_material(&self, lo: V3, hi: V3) -> Option<Vec<f64>> {
        let r = self.solid_fields(std::array::from_fn(|a| interval::I::new(lo[a], hi[a])))?;
        flat(&r).then(|| r.iter().map(|i| 0.5 * (i.lo + i.hi)).collect())
    }

    pub(super) fn stiffness_varies(&self, ctr: V3, size: f64) -> bool {
        let n = usize::from(self.s.coef_const.is_none()) + usize::from(self.s.nu.is_some());
        n > 0 && self.solid_hulls(ctr, size).is_some_and(|r| r[..n].iter().any(|i| width(i) > 0.0))
    }

    pub(super) fn hold_at(&self, t: f64) {
        self.held_t.store(t.to_bits(), Ordering::Relaxed);
    }

    pub(super) fn values_at(&self, fx: &Fix, pts: &[V3]) -> Vec<[f64; 3]> {
        let t = f64::from_bits(self.held_t.load(Ordering::Relaxed));
        let at = (t.to_bits() != self.ctx.t.to_bits()).then(|| Ctx { t, ..self.ctx.clone() });
        let ctx = at.as_ref().unwrap_or(self.ctx);
        let mut out = vec![[0.0; 3]; pts.len()];
        let mut vals = Vec::new();
        for (d, v) in fx.value.iter().enumerate() {
            match v {
                Held::Number(x) => out.iter_mut().for_each(|o| o[d] = *x),
                Held::Field(t) => {
                    eval_points(t, ctx, pts, &mut vals);
                    out.iter_mut().zip(&vals).for_each(|(o, &x)| o[d] = x);
                }
            }
        }
        out
    }

    pub(super) fn region_overlaps(&self, r: &RegionSel, idx: [i64; 3]) -> bool {
        r.may_touch(self.ctx, self.grid.cell_box(Cell { i: idx, size: 1 }))
    }

    pub(super) fn whole_surface(&self, split: &[([i64; 3], u8)]) -> Vec<Facet> {
        let Study { s, ctx, ref grid, .. } = *self;
        part_surface(&s.shape, ctx, grid, s.lo, s.hi, split)
    }

    pub(super) fn cut_face(&self, fc: &Facet) -> Option<(usize, f64)> {
        let Study { h, ref mirrors, .. } = *self;
        mirrors.iter().copied().find(|&(axis, at)| fc.normal[axis].abs() > 1.0 - 1e-8 && fc.corners.iter().all(|p| (p[axis] - at).abs() <= 1e-8 * h))
    }

    pub(super) fn sample_faces(&self, facets: &[Facet]) -> Vec<V3> {
        let mut points = surface_samples(&self.s.shape, self.ctx, facets);
        // Surface projection stops at a finite distance: snap mirror samples onto the exact cut,
        // or one nudged into the solid can put bore pressure on an internal face.
        for (fc, samples) in facets.iter().zip(points.as_chunks_mut::<4>().0) {
            if let Some((axis, at)) = self.cut_face(fc) {
                for p in samples {
                    p[axis] = at;
                }
            }
        }
        points
    }

    /// One interface between materials each THIN cells thick: above the floor, a one-material
    /// column from each side reaches within a floor cell of the other; at the floor, each range
    /// end is held by a resolved, gentle, seen box touching the cell.
    pub(super) fn material_held(&self, ctr: V3, size: f64, level: u8) -> bool {
        let Study { s, ctx, .. } = *self;
        let Some(r) = self.solid_hulls(ctr, size) else {
            return true;
        };
        let varies: Vec<usize> = (0..r.len()).filter(|&k| width(&r[k]) > 0.0).collect();
        if varies.is_empty() {
            return true;
        }
        let half = 0.5 * size * (1.0 - PROPERTY_SHRINK);
        if level < MAX_DEPTH {
            let n = 1usize << (MAX_DEPTH - level);
            let floor = size / n as f64;
            (0..3).any(|a| {
                let column = |sg: f64, k: usize| -> Option<Vec<f64>> {
                    let (mut lo, mut hi): (V3, V3) = (ctr.map(|c| c - half), ctr.map(|c| c + half));
                    let face = ctr[a] + sg * 0.5 * size;
                    let (near, far) = (face - sg * k as f64 * floor, face + sg * THIN * size);
                    (lo[a], hi[a]) = (near.min(far), near.max(far));
                    self.one_material(lo, hi)
                };
                // Material all along the column (each quarter of its depth holds some), so air
                // beyond a face holds none of it.
                let reach = |sg: f64| -> Option<(usize, Vec<f64>)> {
                    let deep = (0..4).all(|j| {
                        let (n, f) = (ctr[a] + sg * (0.5 + 0.5 * j as f64) * size, ctr[a] + sg * (0.5 + 0.5 * (j + 1) as f64) * size);
                        let b: [interval::I; 3] =
                            std::array::from_fn(|b| if b == a { interval::I::new(n.min(f), n.max(f)) } else { interval::I::new(ctr[b] - half, ctr[b] + half) });
                        eval_interval(&s.shape, ctx, b, None).lo < 0.0
                    });
                    let values = column(sg, 0).filter(|_| deep)?;
                    let (mut k, mut out) = (0, n);
                    while out - k > 1 {
                        let mid = (k + out) / 2;
                        if column(sg, mid).is_some() { k = mid } else { out = mid }
                    }
                    Some((k, values))
                };
                let (Some((kp, up)), Some((km, um))) = (reach(1.0), reach(-1.0)) else { return false };
                kp + km + 1 >= n
                    && varies.iter().all(|&k| {
                        let (lo, hi) = (r[k].lo, r[k].hi);
                        (same(up[k], lo) && same(um[k], hi)) || (same(up[k], hi) && same(um[k], lo))
                    })
            })
        } else {
            let mut ends: Vec<(usize, f64)> = varies.iter().flat_map(|&k| [(k, r[k].lo), (k, r[k].hi)]).collect();
            let side = THIN * size;
            // Boxes touching the cell: 1.5 cells off (a hair less, to share the cell's face), their
            // middle quarter all material.
            for o in (0..27).map(|i| [i % 3, i / 3 % 3, i / 9].map(|v| v as f64 - 1.0)).filter(|o| *o != [0.0; 3]) {
                let p: V3 = std::array::from_fn(|a| ctr[a] + o[a] * (1.5 - 1e-5) * size);
                let core: [interval::I; 3] = std::array::from_fn(|a| interval::I::new(p[a] - 0.125 * side, p[a] + 0.125 * side));
                let solid_core = eval_interval(&s.shape, ctx, core, None).hi < 0.0;
                if !solid_core {
                    continue;
                }
                let Some(r) = self.solid_hulls(p, side) else { continue };
                let holds = |&(k, v): &(usize, f64)| r[k].lo <= v && v <= r[k].hi;
                if !ends.iter().any(holds) || !self.resolved_box(p, side, &r) || !self.gentle(side, &r, &self.slopes(p, side, &r)) || !self.seen_round(p, side, &r) {
                    continue;
                }
                ends.retain(|e| !holds(e));
                if ends.is_empty() {
                    return true;
                }
            }
            false
        }
    }
}

fn eval_at(t: &Tape, ctx: &Ctx, pts: &[V3]) -> Vec<f64> {
    let mut v = Vec::new();
    eval_points(t, ctx, pts, &mut v);
    v
}

fn shrunk(ctr: V3, size: f64) -> [interval::I; 3] {
    let half = 0.5 * size * (1.0 - PROPERTY_SHRINK);
    std::array::from_fn(|a| interval::I::new(ctr[a] - half, ctr[a] + half))
}

fn flat(r: &[interval::I]) -> bool {
    r.iter().all(|i| width(i) == 0.0)
}

fn meet(a: interval::I, b: interval::I) -> Option<interval::I> {
    let (lo, hi) = (a.lo.max(b.lo), a.hi.min(b.hi));
    (lo <= hi).then_some(interval::I { lo, hi })
}

/// The lowest solid probe, else the lowest with a usable gradient to step from.
fn lowest(ps: &[V3], gs: &[[f64; 4]]) -> Result<V3, Option<(V3, [f64; 4])>> {
    let low = |keep: fn(&[f64; 4]) -> bool| ps.iter().zip(gs).filter(|(_, g)| keep(g)).min_by(|a, b| a.1[0].total_cmp(&b.1[0])).map(|(p, g)| (*p, *g));
    low(|g| g[0] <= 0.0).map(|(p, _)| p).ok_or_else(|| {
        low(|g| {
            let n2 = g[1] * g[1] + g[2] * g[2] + g[3] * g[3];
            g[0].is_finite() && n2.is_finite() && n2 > 0.0
        })
    })
}

/// Air neighbours and non-finite values are ignored, so neither a skin clamped into air nor an
/// inward dip can widen the allowed range past values taken inside the part.
fn seen_bounds(round: &[f64; 27], in_part: &[bool; 27]) -> (f64, f64, f64) {
    let mut lo = f64::INFINITY;
    let mut hi = f64::NEG_INFINITY;
    for j in 0..27 {
        if in_part[j] && round[j].is_finite() {
            lo = lo.min(round[j]);
            hi = hi.max(round[j]);
        }
    }
    (round[13], lo, hi)
}

/// `r` no wider than the slopes `g` allow from the centre's value `at` (mean value theorem).
fn within(r: interval::I, at: f64, g: &interval::G, h: f64) -> interval::I {
    let reach = h * g.d.iter().map(|d| interval::mag(*d)).sum::<f64>().min(3f64.sqrt() * g.l);
    let (lo, hi) = (r.lo.max(at - reach), r.hi.min(at + reach));
    if lo <= hi { interval::I { lo, hi } } else { r }
}

/// Bounds round outward at each tape step (200 x 1e-3 is not a point): a range within rounding is none.
pub(super) fn width(i: &interval::I) -> f64 {
    match i.hi - i.lo {
        w if !w.is_finite() => f64::INFINITY,
        w if w <= PROPERTY_ROUNDING * i.lo.abs().max(i.hi.abs()) => 0.0,
        w => w,
    }
}

pub(super) fn same(a: f64, b: f64) -> bool {
    (a - b).abs() <= PROPERTY_ROUNDING * a.abs().max(b.abs())
}

pub(super) fn alike(a: f64, b: f64) -> bool {
    (a - b).abs() <= PROPERTY_UNSEEN * a.abs().max(b.abs())
}

const SOLID_FIELDS_DEPTH: u8 = 2;

fn inv_range(k: interval::I) -> interval::I {
    if k.lo > 0.0 && k.hi.is_finite() { interval::I::new(1.0 / k.hi, 1.0 / k.lo) } else { interval::I::new(f64::NEG_INFINITY, f64::INFINITY) }
}

/// In series (E, k) a cell's one value stands for a stack whose 1/k sums, so 1/k is a property
/// too: a dip toward k = 0 is smooth while 1/k is near singular there.
fn eval_fields(props: &[&Tape], series: bool, ctx: &Ctx, b: [interval::I; 3]) -> Vec<interval::I> {
    let mut r: Vec<interval::I> = props.iter().map(|t| eval_interval(t, ctx, b, None)).collect();
    if series {
        r.push(inv_range(r[0]));
    }
    r
}

#[derive(Clone, Copy, PartialEq, Eq, Hash)]
enum ExprKey {
    Const(u64),
    Var(Var),
    Un(UnOp, u32),
    Bin(BinOp, u32, u32),
    Select(u32, u32, u32),
}

fn expr_id(ins: &tape::Ins, ids: &[Option<u32>], table: &mut HashMap<ExprKey, u32>, next: &mut u32) -> Option<u32> {
    let key = match ins.op {
        Op::Const(v) if !v.is_nan() => ExprKey::Const(if v == 0.0 { 0 } else { v.to_bits() }),
        Op::Var(v) => ExprKey::Var(v),
        Op::Tag(_) | Op::Real | Op::Lipschitz | Op::Deriv(_) | Op::Read => return ids[ins.a as usize],
        Op::Un(op) => ExprKey::Un(op, ids[ins.a as usize]?),
        Op::Bin(op) => {
            let (mut a, mut b) = (ids[ins.a as usize]?, ids[ins.b as usize]?);
            if matches!(op, BinOp::Add | BinOp::Mul | BinOp::Min | BinOp::Max | BinOp::Emax) && a > b {
                std::mem::swap(&mut a, &mut b);
            }
            ExprKey::Bin(op, a, b)
        }
        Op::Select => ExprKey::Select(ids[ins.a as usize]?, ids[ins.b as usize]?, ids[ins.c as usize]?),
        _ => return None,
    };
    Some(*table.entry(key).or_insert_with(|| {
        let id = *next;
        *next += 1;
        id
    }))
}

fn shared_with_shape(shape: &Tape, props: &[&Tape]) -> Vec<Vec<(usize, usize)>> {
    if props.is_empty() {
        return Vec::new();
    }
    let mut table: HashMap<ExprKey, u32> = HashMap::new();
    let mut next = 0u32;
    let mut s_ids: Vec<Option<u32>> = Vec::with_capacity(shape.ssa.len());
    let mut shape_of: HashMap<u32, usize> = HashMap::new();
    for (i, ins) in shape.ssa.iter().enumerate() {
        let id = expr_id(ins, &s_ids, &mut table, &mut next);
        s_ids.push(id);
        if let Some(id) = id
            && !matches!(ins.op, Op::Const(_))
        {
            shape_of.entry(id).or_insert(i);
        }
    }
    props
        .iter()
        .map(|prop| {
            let mut p_ids: Vec<Option<u32>> = Vec::with_capacity(prop.ssa.len());
            let mut match_of: Vec<Option<usize>> = Vec::with_capacity(prop.ssa.len());
            for ins in &prop.ssa {
                let id = expr_id(ins, &p_ids, &mut table, &mut next);
                p_ids.push(id);
                match_of.push(id.filter(|_| !matches!(ins.op, Op::Const(_))).and_then(|id| shape_of.get(&id).copied()));
            }
            // Only the shared frontier (read by an unshared op or the output) is clamped,
            // avoiding O(|tape| * |clamps|) work.
            let mut needed = vec![false; prop.ssa.len()];
            if let Some(last) = needed.last_mut() {
                *last = true;
            }
            for (i, ins) in prop.ssa.iter().enumerate() {
                if match_of[i].is_none() {
                    let (args, n) = ins.args();
                    for &a in &args[..n] {
                        needed[a as usize] = true;
                    }
                }
            }
            match_of.into_iter().enumerate().filter_map(|(pi, si)| needed[pi].then_some(si).flatten().map(|si| (si, pi))).collect()
        })
        .collect()
}

#[inline]
fn tighten(slot: &mut interval::I, bound: interval::I) -> bool {
    if slot.lo.is_nan() || slot.hi.is_nan() || bound.lo.is_nan() || bound.hi.is_nan() {
        return true;
    }
    let lo = slot.lo.max(bound.lo);
    let hi = slot.hi.min(bound.hi);
    if lo > hi {
        return false;
    }
    *slot = interval::I { lo, hi };
    true
}

/// 1 ulp each side covers every real whose round-to-nearest lands in `r`, including underflow to
/// 0 and overflow to infinity.
#[inline]
fn widen_ulp(r: interval::I) -> interval::I {
    interval::I::new(r.lo.next_down(), r.hi.next_up())
}

/// HC4 backward propagation of `shape <= 0` over `vals` (indexed by `ssa`): sound under IEEE-754,
/// never excludes a solid point; `false` only when proven all air.
fn contract_solid(ssa: &[tape::Ins], vals: &mut [interval::I]) -> bool {
    let Some(last) = vals.last_mut() else { return true };
    if !tighten(last, interval::I::new(f64::NEG_INFINITY, 0.0)) {
        return false;
    }
    let root = |r: interval::I| {
        let m = interval::un(UnOp::Sqrt, interval::I::point(r.hi.next_up())).hi;
        interval::I::new(-m, m)
    };
    let off_zero = |v: interval::I| v.lo > 0.0 || v.hi < 0.0;
    for i in (0..ssa.len()).rev() {
        let r = vals[i];
        if r.lo.is_nan() || r.hi.is_nan() {
            continue;
        }
        let ins = &ssa[i];
        let (a, b) = (ins.a as usize, ins.b as usize);
        let ok = match ins.op {
            Op::Tag(_) | Op::Real | Op::Lipschitz | Op::Deriv(_) | Op::Read => tighten(&mut vals[a], r),
            Op::Un(UnOp::Neg) => tighten(&mut vals[a], interval::I::new(-r.hi, -r.lo)),
            Op::Un(UnOp::Abs) => r.hi >= 0.0 && tighten(&mut vals[a], interval::I::new(-r.hi, r.hi)),
            Op::Un(UnOp::Square) => r.hi >= 0.0 && tighten(&mut vals[a], root(r)),
            Op::Bin(BinOp::Mul) if a == b => r.hi >= 0.0 && tighten(&mut vals[a], root(r)),
            Op::Un(UnOp::Sqrt) => {
                // Ink's sqrt(x) is sqrt(max(x, 0)): every x <= 0 maps to 0.
                let lo = if r.lo > 0.0 {
                    let d = r.lo.next_down();
                    interval::mul_o(interval::I::point(d), interval::I::point(d)).lo
                } else {
                    f64::NEG_INFINITY
                };
                let hi = if r.hi == 0.0 {
                    0.0
                } else {
                    let u = r.hi.next_up();
                    interval::mul_o(interval::I::point(u), interval::I::point(u)).hi
                };
                r.hi >= 0.0 && tighten(&mut vals[a], interval::I::new(lo, hi))
            }
            Op::Bin(BinOp::Min) => {
                let (va, vb) = (vals[a], vals[b]);
                let mut ok = tighten(&mut vals[a], interval::I::new(r.lo, f64::INFINITY)) && tighten(&mut vals[b], interval::I::new(r.lo, f64::INFINITY));
                if ok && va.lo > r.hi {
                    ok = tighten(&mut vals[b], r);
                }
                if ok && vb.lo > r.hi {
                    ok = tighten(&mut vals[a], r);
                }
                ok
            }
            Op::Bin(BinOp::Max) => {
                let (va, vb) = (vals[a], vals[b]);
                let mut ok = tighten(&mut vals[a], interval::I::new(f64::NEG_INFINITY, r.hi)) && tighten(&mut vals[b], interval::I::new(f64::NEG_INFINITY, r.hi));
                if ok && va.hi < r.lo {
                    ok = tighten(&mut vals[b], r);
                }
                if ok && vb.hi < r.lo {
                    ok = tighten(&mut vals[a], r);
                }
                ok
            }
            Op::Bin(BinOp::Emax) => {
                // At r.hi <= 0, emax(x, y) <= r.hi implies x, y <= r.hi exactly; above 0 allow
                // libm::hypot's 4-ulp error.
                let hi = if r.hi <= 0.0 { r.hi } else { (0..4).fold(r.hi, |x, _| x.next_up()) };
                tighten(&mut vals[a], interval::I::new(f64::NEG_INFINITY, hi)) && tighten(&mut vals[b], interval::I::new(f64::NEG_INFINITY, hi))
            }
            Op::Bin(op @ (BinOp::Add | BinOp::Sub | BinOp::Mul)) => {
                let (va, vb) = (vals[a], vals[b]);
                let rw = widen_ulp(r);
                !(va.is_finite() && vb.is_finite())
                    || match op {
                        BinOp::Add => tighten(&mut vals[a], interval::sub_o(rw, vb)) && tighten(&mut vals[b], interval::sub_o(rw, va)),
                        BinOp::Sub => tighten(&mut vals[a], interval::add_o(rw, vb)) && tighten(&mut vals[b], interval::sub_o(va, rw)),
                        _ => (!off_zero(vb) || tighten(&mut vals[a], interval::div_o(rw, vb))) && (!off_zero(va) || tighten(&mut vals[b], interval::div_o(rw, va))),
                    }
            }
            _ => true,
        };
        if !ok {
            return false;
        }
    }
    true
}

pub(super) fn tiling(ctr: V3, size: f64, n: usize) -> impl Iterator<Item = V3> {
    let w = size / n as f64;
    (0..n * n * n).map(move |i| -> V3 { std::array::from_fn(|a| ctr[a] - 0.5 * size + w * ((i / n.pow(a as u32) % n) as f64 + 0.5)) })
}

#[cfg(test)]
mod tests {
    use super::*;
    use ink_core::graph::Graph;

    fn heat_setup(shape: Arc<Tape>, coef: Arc<Tape>, coef_const: Option<f64>) -> Setup {
        Setup {
            shape,
            coef,
            coef_const,
            nu: None,
            strength: None,
            density: None,
            body: None,
            physics: Physics::Heat,
            lo: [-1.0; 3],
            hi: [1.0; 3],
            h: 1.0,
            pressure_grid: 1.0,
            tol: 1e-9,
            support_margin: 0.0,
            split_as: None,
            fixes: vec![],
            loads: vec![],
            modes: 0,
            transient: None,
            both_ways: false,
        }
    }

    /// Solid where x >= 0.5; coefficient 999 in air, 10 in solid.
    fn half_space() -> (Arc<Tape>, Setup) {
        let mut g = Graph::new();
        let x = g.var(Var::X);
        let c_half = g.constant(0.5);
        let shape_node = g.bin(BinOp::Sub, c_half, x);
        let cond = g.bin(BinOp::Sub, x, c_half);
        let c_air = g.constant(999.0);
        let c_solid = g.constant(10.0);
        let coef_node = g.select(cond, c_air, c_solid);
        let shape = Arc::new(Tape::new(&g, shape_node));
        let coef = Arc::new(Tape::new(&g, coef_node));
        (shape.clone(), heat_setup(shape, coef, None))
    }

    /// `contract_solid` keeps a solid point `pt` in `b`: it does not reject the box, and every SSA
    /// instruction's contracted interval holds its value at `pt`.
    fn assert_contract_keeps_solid(tape: &Tape, b: [interval::I; 3], pt: V3) {
        let ctx = Ctx::new(0.0, vec![]);
        let mut sv = Vec::new();
        eval_points(tape, &ctx, &[pt], &mut sv);
        assert!(sv[0] <= 0.0, "test point {pt:?} must be solid, got {}", sv[0]);
        let mut vals = Vec::new();
        let sr = eval::eval_interval_clamped(tape, &ctx, b, &[], &mut vals).expect("forward interval");
        assert!(sr.lo <= 0.0, "forward interval must allow solid: {sr:?}");
        assert!(contract_solid(&tape.ssa, &mut vals), "contract_solid falsely rejected solid point {pt:?}");
        let mut pt_vals = Vec::with_capacity(tape.ssa.len());
        for ins in &tape.ssa {
            let v = match ins.op {
                Op::Const(c) => c,
                Op::Var(Var::X) => pt[0],
                Op::Var(Var::Y) => pt[1],
                Op::Var(Var::Z) => pt[2],
                Op::Var(Var::T) => ctx.t,
                Op::Var(Var::Param(p)) => ctx.params[p as usize],
                Op::Un(op) => ink_core::graph::un_f64(op, pt_vals[ins.a as usize]),
                Op::Bin(op) => ink_core::graph::bin_f64(op, pt_vals[ins.a as usize], pt_vals[ins.b as usize]),
                Op::Select => {
                    if pt_vals[ins.a as usize] < 0.0 {
                        pt_vals[ins.b as usize]
                    } else {
                        pt_vals[ins.c as usize]
                    }
                }
                Op::Tag(_) | Op::Lipschitz | Op::Read | Op::Deriv(_) | Op::Real => pt_vals[ins.a as usize],
                Op::Within(_) => pt_vals[ins.c as usize],
                Op::Frame => 0.0,
                other => panic!("unsupported op in assert_contract_keeps_solid: {other:?}"),
            };
            pt_vals.push(v);
        }
        assert_eq!(pt_vals.last().copied().unwrap().to_bits(), sv[0].to_bits(), "SSA point eval mismatch");
        for (i, (&v, &iv)) in pt_vals.iter().zip(&vals).enumerate() {
            assert!(!v.is_nan(), "ssa[{i}] ({:?}) evaluated to NaN", tape.ssa[i].op);
            if !iv.lo.is_nan() && !iv.hi.is_nan() {
                assert!(iv.contains(v), "ssa[{i}] ({:?}) contracted past {v}: {iv:?}", tape.ssa[i].op);
            }
        }
    }

    #[test]
    fn contract_solid_keeps_negative_sqrt_preimages() {
        let mut g = Graph::new();
        let (x, z) = (g.var(Var::X), g.var(Var::Z));
        // max(z - sqrt(4 - x^2), -z - 1) at (2.7, 0.5, -0.25): 4 - x^2 < 0, so sqrt is 0 and shape -0.25.
        let c4 = g.constant(4.0);
        let x2 = g.un(UnOp::Square, x);
        let under = g.bin(BinOp::Sub, c4, x2);
        let root = g.un(UnOp::Sqrt, under);
        let a = g.bin(BinOp::Sub, z, root);
        let neg_z = g.un(UnOp::Neg, z);
        let c1 = g.constant(1.0);
        let b_expr = g.bin(BinOp::Sub, neg_z, c1);
        let shape = g.bin(BinOp::Max, a, b_expr);
        let tape = Tape::new(&g, shape);
        let bx = [interval::I::new(2.0, 3.0), interval::I::new(0.0, 1.0), interval::I::new(-0.5, 0.5)];
        assert_contract_keeps_solid(&tape, bx, [2.7, 0.5, -0.25]);

        // max(bar on x in [-5, -1], sqrt(x) - 2): sqrt of negative x is 0, so the whole bar is solid.
        let mut g2 = Graph::new();
        let x = g2.var(Var::X);
        let c3 = g2.constant(-3.0);
        let c2 = g2.constant(2.0);
        let dx = g2.bin(BinOp::Sub, x, c3);
        let adx = g2.un(UnOp::Abs, dx);
        let bar = g2.bin(BinOp::Sub, adx, c2);
        let sx = g2.un(UnOp::Sqrt, x);
        let clip = g2.bin(BinOp::Sub, sx, c2);
        let shape2 = g2.bin(BinOp::Max, bar, clip);
        let tape2 = Tape::new(&g2, shape2);
        let bx2 = [interval::I::new(-5.5, -0.5), interval::I::new(-1.0, 1.0), interval::I::new(-1.0, 1.0)];
        assert_contract_keeps_solid(&tape2, bx2, [-3.0, 0.0, 0.0]);
    }

    #[test]
    fn contract_solid_is_sound_under_ieee754_rounding_and_underflow() {
        // fl(0.1 + 0.2) - (x + y) == 0.0 at (0.1, 0.2, 0.0).
        let mut g = Graph::new();
        let (x, y) = (g.var(Var::X), g.var(Var::Y));
        let sum = g.bin(BinOp::Add, x, y);
        let fl_sum = g.constant(0.1_f64 + 0.2_f64);
        let diff = g.bin(BinOp::Sub, fl_sum, sum);
        let tape = Tape::new(&g, diff);
        let bx = [interval::I::point(0.1), interval::I::point(0.2), interval::I::point(0.0)];
        assert_contract_keeps_solid(&tape, bx, [0.1, 0.2, 0.0]);

        // fl(1e-200 * 1e-200) underflows to 0.
        let mut g2 = Graph::new();
        let (x, y) = (g2.var(Var::X), g2.var(Var::Y));
        let prod = g2.bin(BinOp::Mul, x, y);
        let tape2 = Tape::new(&g2, prod);
        let bx2 = [interval::I::new(1e-200, 1e-199), interval::I::new(1e-200, 1e-199), interval::I::point(0.0)];
        assert_contract_keeps_solid(&tape2, bx2, [1e-200, 1e-200, 0.0]);

        // fl(1e-170^2) underflows to 0.
        let mut g3 = Graph::new();
        let x = g3.var(Var::X);
        let sq = g3.un(UnOp::Square, x);
        let tape3 = Tape::new(&g3, sq);
        let bx3 = [interval::I::new(1e-170, 1e-160), interval::I::point(0.0), interval::I::point(0.0)];
        assert_contract_keeps_solid(&tape3, bx3, [1e-170, 0.0, 0.0]);
    }

    #[test]
    fn solid_sample_pts_falls_back_into_solid_when_centroid_lies_in_air() {
        // Rings about the origin, whose centroid lies in the bore at zero gradient; the narrow one
        // falls between every coarse probe (stage 2).
        for (r_mid_v, half_t_v) in [(0.075, 0.015), (0.080, 0.005), (0.021, 0.001)] {
            let mut g = Graph::new();
            let (x, y) = (g.var(Var::X), g.var(Var::Y));
            let x2 = g.un(UnOp::Square, x);
            let y2 = g.un(UnOp::Square, y);
            let r2 = g.bin(BinOp::Add, x2, y2);
            let r = g.un(UnOp::Sqrt, r2);
            let r_mid = g.constant(r_mid_v);
            let half_t = g.constant(half_t_v);
            let dr = g.bin(BinOp::Sub, r, r_mid);
            let adr = g.un(UnOp::Abs, dr);
            let ring = g.bin(BinOp::Sub, adr, half_t);
            let tape = Arc::new(Tape::new(&g, ring));
            let c1 = g.constant(1.0);
            let setup = heat_setup(tape.clone(), Arc::new(Tape::new(&g, c1)), Some(1.0));
            let ctx = Ctx::new(0.0, vec![]);
            let st = Study::new(&setup, &ctx).expect("study");
            let pts = vec![[0.0, 0.0, 0.0]];
            let occ = vec![(0.3, st.xis[0], [0.0; 6])];
            let mut sv = Vec::new();
            eval_points(&tape, &ctx, &pts, &mut sv);
            assert!(sv[0] > 0.0, "centroid at origin must be in air for ring ({r_mid_v}, {half_t_v})");
            let got = st.solid_sample_pts(&tape, 1.0, &pts, &occ);
            let p = got[0].unwrap_or_else(|| panic!("must find a solid fallback point for ring ({r_mid_v}, {half_t_v})"));
            eval_points(&tape, &ctx, &[p], &mut sv);
            assert!(sv[0] <= 0.0, "fallback point {p:?} must be solid, got {}", sv[0]);
            assert!(p.iter().all(|c| c.abs() <= 0.125 + 1e-12), "fallback point {p:?} left the sample box");
        }
    }

    #[test]
    fn pieces_of_borrows_confirmed_solid_material_when_a_sample_has_no_solid_point() {
        let (shape, setup) = half_space();
        let ctx = Ctx::new(0.0, vec![]);
        let st = Study::new(&setup, &ctx).expect("study");
        // Sample 0 (x = 0, all air) and sample 1 (x = 0.75, solid) in one piece.
        let mut pts = vec![[0.75, 0.0, 0.0]; 64];
        pts[0] = [0.0, 0.0, 0.0];
        let mut occ = vec![(0.0, [0.0; 3], [0.0; 6]); 64];
        occ[0] = (0.2, st.xis[0], [0.0; 6]);
        occ[1] = (1.0, st.xis[1], [0.0; 6]);
        let kept = st.pieces_of(&shape, [0, 0, 0], 0, [0, 0, 0], 1.0, &pts, &occ, 0b11);
        assert_eq!(kept.len(), 1);
        assert!(!kept[0].unconfirmed_material);
        assert_eq!(kept[0].thin & PROPERTY, 0);
        assert!((kept[0].coef - 10.0).abs() < 1e-12, "pieces_of read air material: got {}", kept[0].coef);
    }

    #[test]
    fn pieces_of_marks_unconfirmed_piece_unresolved_instead_of_reading_air() {
        let (shape, setup) = half_space();
        let ctx = Ctx::new(0.0, vec![]);
        let st = Study::new(&setup, &ctx).expect("study");
        // Sample 0 (x = 0, all air) and sample 3 (x = 0.75, solid) in separate pieces.
        let mut pts = vec![[0.75, 0.0, 0.0]; 64];
        pts[0] = [0.0, 0.0, 0.0];
        let mut occ = vec![(0.0, [0.0; 3], [0.0; 6]); 64];
        occ[0] = (0.2, st.xis[0], [0.0; 6]);
        occ[3] = (1.0, st.xis[3], [0.0; 6]);
        let kept = st.pieces_of(&shape, [2, 2, 2], MAX_DEPTH, [0, 0, 0], 1.0, &pts, &occ, 0b1001);
        assert_eq!(kept.len(), 2);
        let unconf = kept.iter().find(|c| c.mask == 0b0001).expect("unconfirmed piece");
        let conf = kept.iter().find(|c| c.mask == 0b1000).expect("confirmed piece");

        assert!(!conf.unconfirmed_material);
        assert_eq!(conf.thin & PROPERTY, 0);
        assert!((conf.coef - 10.0).abs() < 1e-12, "confirmed piece coef mismatch: {}", conf.coef);

        assert!(unconf.unconfirmed_material, "unconfirmed piece must set unconfirmed_material");
        assert_ne!(unconf.thin & PROPERTY, 0, "unconfirmed piece must set thin & PROPERTY");
        assert_eq!(unconf.resolved & PROPERTY, 0, "unconfirmed piece must not set resolved & PROPERTY");
        assert!((unconf.coef - 999.0).abs() > 1.0, "unconfirmed piece read air coefficient: {}", unconf.coef);

        // Though the solid half-space's `material_held` holds, `refine` must keep PROPERTY, and
        // `left_at_floor` and `settle` (even below `MIN_FRACTION`) must report it unresolved.
        let (refined, _, _, _) = super::super::classify::refine(&st, vec![unconf.clone()], &[], Default::default()).expect("refine");
        assert_eq!(refined.len(), 1);
        assert_ne!(refined[0].thin & PROPERTY, 0, "refine/material_held must not clear PROPERTY on unconfirmed piece");
        let left = super::super::classify::left_at_floor(&st, &refined);
        assert!(left.iter().any(|&(_, bits)| bits & PROPERTY != 0), "left_at_floor must report PROPERTY for unconfirmed piece");
        let mut solid_cell = conf.clone();
        solid_cell.idx = [1, 1, 1];
        solid_cell.level = 0;
        solid_cell.sub = [0; 3];
        solid_cell.frac = 1.0;
        solid_cell.mask = crate::cells::ALL;
        solid_cell.moments = None;
        let settled = super::super::settle::settle(&st, vec![solid_cell, refined[0].clone()], false, false, &[]).expect("settle");
        assert!(settled.unresolved.material_left.is_some(), "settle must report unconfirmed sliver in material_left");

        // No sample in the whole cell confirmed solid.
        let mut occ_alone = vec![(0.0, [0.0; 3], [0.0; 6]); 64];
        occ_alone[0] = (0.2, st.xis[0], [0.0; 6]);
        let alone = st.pieces_of(&shape, [2, 2, 2], 0, [0, 0, 0], 1.0, &pts, &occ_alone, 0b0001);
        assert_eq!(alone.len(), 1);
        assert!(alone[0].unconfirmed_material);
        assert_ne!(alone[0].thin & PROPERTY, 0);
        assert_eq!(alone[0].resolved & PROPERTY, 0);
        assert!((alone[0].coef - 999.0).abs() > 1.0, "all-unconfirmed cell read air coefficient: {}", alone[0].coef);
    }
}
