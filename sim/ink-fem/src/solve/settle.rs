//! Settles the split cells: slivers taken by a neighbour, kept on their own field, or left
//! (their claims unknown), laminates, the nodes, and what the cells leave unresolved.

use crate::cells::{
    AIR, ALL, K, MATERIAL, MAX_DEPTH, MIN_FRACTION, Numbering, PROPERTY, PROPERTY_SHRINK, Placed, cell_box, face_neighbours, in_cell, lattice, number, place, rounded, touch,
    touching,
};
use crate::element::moved_moments;
use crate::eval::{Ctx, eval_interval, eval_points};
use crate::laminate::Laminate;
use crate::occupancy::{Classified, at_xi, glued_gap, spread_moments};
use crate::octree::Grid;
use crate::tape::Tape;
use crate::{Boundary, RegionSel};
use crate::{laminate, memory, slivers};
use ink_core::{V3, eval, v3};
use ink_kernel::mesh::find;
use rayon::prelude::*;

use super::SolveError;
use super::classify::{LOST_FLOOR, key, left_at_floor, material_in};
use super::study::{Study, alike, same, width};

pub(super) struct Cells {
    pub(super) classified: Vec<Classified>,
    pub(super) depth: u8,
    pub(super) cell_nodes: Vec<[u32; 8]>,
    pub(super) node_idx: Vec<[i64; 3]>,
    pub(super) hang: Vec<(u32, Vec<(u32, f64)>)>,
    pub(super) counted: memory::Cells,
    pub(super) slivers: Slivers,
    pub(super) missed: Option<(V3, String)>,
    pub(super) unresolved: Unresolved,
}

impl Cells {
    pub(super) fn classified_at(&self, st: &Study, idx: [i64; 3]) -> std::ops::Range<usize> {
        in_cell(&self.classified, st.dims, idx)
    }
}

#[allow(clippy::type_complexity)]
#[derive(Default)]
pub(super) struct Slivers {
    pub(super) taken: std::collections::HashMap<([i64; 3], u8, [u16; 3]), (([i64; 3], u8, [u16; 3]), [i64; 3])>,
    pub(super) gained: std::collections::HashMap<([i64; 3], u8, [u16; 3]), ([f64; 27], f64)>,
    pub(super) taken_by: std::collections::HashMap<([i64; 3], u8, [u16; 3]), Vec<(Classified, [i64; 3])>>,
    pub(super) left: Vec<Classified>,
    pub(super) volume: f64,
    pub(super) unalike: Vec<V3>,
    pub(super) apart: Option<(V3, String)>,
}

impl Slivers {
    /// Cell taking surface point `p`, inward side first: exact index lookup steps inward only on a
    /// face, so a 1-ULP sliver at 1e8 or a non-binary plane (3.5 / 0.7) resolves inward.
    #[allow(clippy::too_many_arguments)]
    pub(super) fn surface_cell<T: Placed>(
        &self,
        cells: &[T],
        at: &dyn Fn([i64; 3]) -> std::ops::Range<usize>,
        grid: &Grid,
        finest: u8,
        p: V3,
        normal: V3,
        fallback_normal: Option<V3>,
    ) -> Option<(usize, V3)> {
        let finest_size = grid.h / (1u64 << finest) as f64;
        let xi_of = |c: &T| -> V3 {
            let lo = grid.pos(c.idx());
            let csize = grid.h / (1u64 << c.level()) as f64;
            std::array::from_fn(|a| ((p[a] - lo[a]) - csize * (c.sub()[a] as f64 + 0.5)) * 2.0 / csize)
        };
        let exact_at = |q: V3, n: V3, include_taken: bool| -> Option<(usize, V3)> {
            let cell_at = |level: u8, m: i64, gk: [i64; 3]| -> Option<(usize, V3)> {
                let idx = gk.map(|v| v.div_euclid(m));
                let sub = gk.map(|v| v.rem_euclid(m) as u16);
                let hits: Vec<usize> = at(idx).filter(|&i| cells[i].level() == level && cells[i].sub() == sub).collect();
                if !hits.is_empty() {
                    let xi = xi_of(&cells[hits[0]]);
                    let pick = if hits.len() == 1 {
                        0
                    } else {
                        let lo = grid.pos(idx);
                        let csize = grid.h / m as f64;
                        let k = K as i64;
                        let step = csize / k as f64;
                        let xi_bin: V3 = std::array::from_fn(|a| {
                            let plane = |j: i64| lo[a] + step * (sub[a] as i64 * k + j) as f64;
                            let mut j = (((q[a] - plane(0)) / step).floor() as i64).clamp(0, k - 1);
                            while j > 0 && q[a] < plane(j) {
                                j -= 1;
                            }
                            while j + 1 < k && q[a] >= plane(j + 1) {
                                j += 1;
                            }
                            if q[a] == plane(j) && n[a] > 0.0 && j > 0 {
                                j -= 1;
                            }
                            (j as f64 + 0.5) * 2.0 / k as f64 - 1.0
                        });
                        crate::cells::nearest_piece(hits.iter().map(|&i| cells[i].mask()), xi_bin)
                    };
                    return Some((hits[pick], xi));
                }
                if !include_taken {
                    return None;
                }
                let (to, _) = self.taken.get(&(idx, level, sub))?;
                let ci = at(to.0).find(|&i| cells[i].level() == to.1 && cells[i].sub() == to.2)?;
                Some((ci, xi_of(&cells[ci])))
            };
            let mut per_level: Vec<(u8, i64, [i64; 3], [bool; 3])> = Vec::with_capacity(finest as usize + 1);
            for level in (0..=finest).rev() {
                let m = 1i64 << level;
                let size = grid.h / m as f64;
                let mut g = [0i64; 3];
                let mut below = [false; 3];
                for a in 0..3 {
                    let u = (q[a] - grid.origin[a]) / size;
                    if !u.is_finite() {
                        return None;
                    }
                    let face = |k: i64| grid.origin[a] + grid.h * k.div_euclid(m) as f64 + size * k.rem_euclid(m) as f64;
                    let mut k = u.floor() as i64;
                    for _ in 0..8 {
                        if q[a] < face(k) {
                            k -= 1;
                        } else if q[a] >= face(k + 1) {
                            k += 1;
                        } else {
                            break;
                        }
                    }
                    if q[a] == face(k) {
                        if n[a] > 0.0 {
                            k -= 1;
                        } else if n[a] == 0.0 && k.rem_euclid(m) > 0 {
                            below[a] = true;
                        }
                    }
                    g[a] = k;
                }
                if let Some(hit) = cell_at(level, m, g) {
                    return Some(hit);
                }
                if below.iter().any(|&b| b) {
                    per_level.push((level, m, g, below));
                }
            }
            per_level.into_iter().find_map(|(level, m, g, below)| {
                (1..8)
                    .filter(|&b| (0..3).all(|a| b >> a & 1 == 0 || below[a]))
                    .find_map(|b| cell_at(level, m, [g[0] - (b & 1) as i64, g[1] - (b >> 1 & 1) as i64, g[2] - (b >> 2 & 1) as i64]))
            })
        };
        let tied = |q: V3, n: V3| -> V3 { std::array::from_fn(|a| if q[a] == p[a] { n[a] } else { 0.0 }) };
        let rounding = |a: usize| (64.0 * f64::EPSILON * p[a].abs().max(1.0)).min(0.25 * finest_size);
        let inward_cell = |n: V3| {
            exact_at(p, n, true).or_else(|| {
                let eps = 1e-6 * finest_size;
                let pin: V3 = std::array::from_fn(|a| p[a] - rounding(a).max(eps) * n[a]);
                exact_at(pin, tied(pin, n), true)
            })
        };
        if let Some(hit) = inward_cell(normal).or_else(|| fallback_normal.and_then(inward_cell)) {
            return Some(hit);
        }
        let step_inward = |n: V3| -> Option<(usize, V3)> {
            (0..=finest).rev().find_map(|level| {
                let size = grid.h / (1u64 << level) as f64;
                let q: V3 = std::array::from_fn(|a| p[a] - 0.5 * size * n[a]);
                exact_at(q, tied(q, n), false)
            })
        };
        if let Some(hit) = step_inward(normal).or_else(|| fallback_normal.and_then(step_inward)) {
            return Some(hit);
        }
        let (ci, xi) = exact_at(p, [0.0; 3], false)?;
        let c = &cells[ci];
        let m = 1i64 << c.level();
        let csize = grid.h / m as f64;
        let on_outward_wall = (0..3).any(|a| {
            let face = |k: i64| grid.origin[a] + grid.h * k.div_euclid(m) as f64 + csize * k.rem_euclid(m) as f64;
            let k0 = c.idx()[a] * m + c.sub()[a] as i64;
            ((p[a] <= face(k0) || xi[a] <= -1.0 + 1e-9) && normal[a] > 1e-6) || ((p[a] >= face(k0 + 1) || xi[a] >= 1.0 - 1e-9) && normal[a] < -1e-6)
        });
        (!on_outward_wall).then_some((ci, xi))
    }

    #[allow(clippy::too_many_arguments)]
    pub(super) fn surface_cell_or_centre<T: Placed>(
        &self,
        cells: &[T],
        at: &dyn Fn([i64; 3]) -> std::ops::Range<usize>,
        grid: &Grid,
        finest: u8,
        p: V3,
        normal: V3,
        facet_normal: V3,
        q: V3,
        allow_centre: bool,
        centre: &mut Option<Option<(usize, V3, f64)>>,
    ) -> Option<(usize, V3)> {
        self.surface_cell(cells, at, grid, finest, p, normal, Some(facet_normal)).or_else(|| {
            let (ci, xi, size) = allow_centre
                .then(|| *centre.get_or_insert_with(|| self.surface_cell(cells, at, grid, finest, q, facet_normal, None).map(|(ci, xi)| (ci, xi, place(grid, &cells[ci]).1))))
                .flatten()?;
            Some((ci, std::array::from_fn(|a| xi[a] + (p[a] - q[a]) * 2.0 / size)))
        })
    }
}

pub(super) struct Unresolved {
    pub(super) stepped: Option<(usize, V3)>,
    pub(super) glued: Option<(usize, V3, f64)>,
    pub(super) thin_left: Option<(usize, V3)>,
    pub(super) material_left: Option<(usize, V3)>,
    pub(super) interface_shared: Option<(usize, V3, f64)>,
}

pub(super) fn settle(st: &Study, cur: Vec<Classified>, short: bool, said: bool, taken: &[V3]) -> Result<Cells, SolveError> {
    let Study { s, ctx, h, dims, ref grid, .. } = *st;
    // An almost empty cell has too little stiffness to carry its own nodes.
    let (mut classified, slivers): (Vec<Classified>, Vec<Classified>) = cur.into_iter().partition(|c| c.frac >= MIN_FRACTION);
    laminates(st, &mut classified);
    let stepped = stepped(st, &classified);
    let mut slivers = absorb_slivers(st, &mut classified, slivers);
    if classified.is_empty() {
        return Err("the study shape has no material inside its bounds".into());
    }
    let depth = classified.iter().map(|c| c.level).max().unwrap_or(0);
    // Stopped short of the floor by the budget: every thin feature is left.
    let mut left: Vec<(V3, u8)> = if short { classified.iter().filter(|c| c.thin != 0).map(|c| (place(grid, c).0, c.thin)).collect() } else { left_at_floor(st, &classified) };
    // Unconfirmed or mixed-material slivers are left unresolved: taken, a copper skin over
    // plastic was carried as plastic.
    left.extend(slivers.left.iter().filter(|c| c.unconfirmed_material || c.thin & PROPERTY != 0).map(|c| (place(grid, c).0, PROPERTY)));
    left.extend(slivers.unalike.iter().map(|&at| (at, PROPERTY)));
    let counted = memory::Cells::of(&classified, dims);
    memory::warn(s, h, counted, said);
    let glued = glued(st, &classified);
    let Numbering { cell_nodes, node_idx, hang, .. } = number(&classified, dims, depth);
    let unsure;
    (slivers.apart, unsure) = dropped_apart(st, &classified, &slivers, &cell_nodes, &hang);
    let missed = if slivers.apart.is_some() { None } else { tied(&classified, dims, (grid.pos([0; 3]), h), (&s.shape, ctx), &cell_nodes, &hang, &[taken, &unsure].concat()) };
    // A claim's other grid (`split_as`) may leave thin features: that only widens the grids' difference.
    let left_of = |kind: u8| -> Option<(usize, V3)> {
        let of: Vec<V3> = left.iter().filter(|l| l.1 & kind != 0).map(|l| l.0).collect();
        of.first().filter(|_| s.split_as.is_none()).map(|&at| (of.len(), rounded(at)))
    };
    let (thin_left, material_left) = (left_of(MATERIAL | AIR), left_of(PROPERTY));
    let interface_shared = interface_shared(st, &classified);
    Ok(Cells { classified, depth, cell_nodes, node_idx, hang, counted, slivers, missed, unresolved: Unresolved { stepped, glued, thin_left, material_left, interface_shared } })
}

/// Pieces are separated by an empty sample, so a boundary point belongs to at most one.
fn in_piece(xi: V3, mask: u64) -> bool {
    let range = |v: f64| {
        let u = (v + 1.0) * 0.5 * K as f64;
        let lo = ((u - 1e-12).floor() as isize).clamp(0, (K - 1) as isize) as usize;
        let hi = ((u + 1e-12).floor() as isize).clamp(0, (K - 1) as isize) as usize;
        lo..=hi
    };
    for iz in range(xi[2]) {
        for iy in range(xi[1]) {
            for ix in range(xi[0]) {
                if mask >> (ix + K * iy + K * K * iz) & 1 == 1 {
                    return true;
                }
            }
        }
    }
    false
}

fn laminates(st: &Study, classified: &mut [Classified]) {
    let Study { s, ctx, w_q, ref grid, ref xis, .. } = *st;
    let laminates: Vec<Option<(Box<Laminate>, Option<[f64; 27]>)>> = classified
        .par_iter()
        .map(|c| {
            let (ctr, size) = place(grid, c);
            if c.unconfirmed_material || !st.stiffness_varies(ctr, size) {
                return None;
            }
            let (weight, moments, sample_pts) = match (&c.tape, &c.moments) {
                (Some(t), Some(_)) => {
                    let (pts, occ, _) = st.sampled(t, ctr, size);
                    let mut m = [0.0; 27];
                    let mut w = vec![0.0; 64];
                    for (i, &(o, xi, cov)) in occ.iter().enumerate() {
                        if c.mask >> i & 1 == 1 {
                            w[i] = o;
                            for (m, v) in m.iter_mut().zip(spread_moments(xi, &cov)) {
                                *m += w_q * o * v;
                            }
                        }
                    }
                    let spts = st.solid_sample_pts(t, size, &pts, &occ);
                    (w, Some(m), Some(spts))
                }
                _ => (vec![1.0; 64], None, None),
            };
            let key = |at: &[V3]| -> Vec<Option<(f64, f64)>> {
                let pts: Vec<V3> = at.iter().map(|&xi| at_xi(ctr, size, xi)).collect();
                let mats = st.coef_at(&pts).into_iter().zip(st.nu_at(&pts));
                match &c.tape {
                    Some(t) => {
                        let mut sv = Vec::new();
                        eval_points(t, ctx, &pts, &mut sv);
                        at.iter().zip(sv).zip(mats).map(|((&xi, s), m)| (in_piece(xi, c.mask) && s <= 0.0).then_some(m)).collect()
                    }
                    None => mats.map(Some).collect(),
                }
            };
            let sample_keys: Option<Vec<Option<(f64, f64)>>> = sample_pts.as_ref().map(|spts| {
                let mut out = vec![None; spts.len()];
                let (idx, pts): (Vec<usize>, Vec<V3>) = spts.iter().enumerate().filter_map(|(i, p)| (c.mask >> i & 1 == 1).then_some(*p).flatten().map(|q| (i, q))).unzip();
                if !pts.is_empty() {
                    let cs = st.coef_at(&pts);
                    let ns = st.nu_at(&pts);
                    for ((i, c), n) in idx.into_iter().zip(cs).zip(ns) {
                        out[i] = Some((c, n));
                    }
                }
                out
            });
            let mut lam = laminate::measure(&key, &same, &weight, sample_keys.as_deref())?;
            if let Some(y) = &s.strength {
                let pts: Vec<V3> = match &sample_pts {
                    Some(spts) => spts.iter().zip(&weight).filter_map(|(p, &w)| (w > 0.0).then_some(*p).flatten()).collect(),
                    None => xis.iter().map(|&xi| at_xi(ctr, size, xi)).collect(),
                };
                if !pts.is_empty() {
                    let mut ys = Vec::new();
                    eval_points(y, ctx, &pts, &mut ys);
                    let keys: Vec<(f64, f64)> = st.coef_at(&pts).into_iter().zip(st.nu_at(&pts)).collect();
                    let one = |a: bool| -> Option<f64> {
                        let of: Vec<f64> = keys.iter().zip(&ys).filter(|(k, _)| lam.is_a(**k, &same) == a).map(|(_, &y)| y).collect();
                        let first = *of.first()?;
                        of.iter().all(|&y| same(y, first)).then_some(first)
                    };
                    lam.yields = one(true).zip(one(false)).map(|(a, b)| [a, b]);
                }
            }
            Some((Box::new(lam), moments))
        })
        .collect();
    for (c, l) in classified.iter_mut().zip(laminates) {
        if let Some((lam, m)) = l {
            (c.coef, c.nu) = lam.mean();
            if let Some(m) = m {
                c.moments = Some(m.map(|v| v * c.coef));
            }
            c.lam = Some(lam);
        }
    }
}

/// A laminate normal this far off an axis is still flat along the cells: the fit's rounding.
const FLAT_NORMAL: f64 = 1e-9;

/// An interface the cells step across rather than lie along is a stair on every grid, outside the
/// grid error: a soft band turned 1 degree in a pulled bar read 36 times its stress.
fn stepped(st: &Study, classified: &[Classified]) -> Option<(usize, V3)> {
    let Study { s, ref grid, ref xis, .. } = *st;
    if s.coef_const.is_some() {
        return None;
    }
    let held: Vec<(usize, Option<(usize, u8)>)> = classified
        .par_iter()
        .enumerate()
        .filter(|(_, c)| c.moments.is_none())
        .filter_map(|(i, c)| {
            let (ctr, size) = place(grid, c);
            if width(&st.hulls(ctr, size)[0]) == 0.0 || !st.material_held(ctr, size, c.level) {
                return None;
            }
            let pts: Vec<V3> = xis.iter().map(|&xi| at_xi(ctr, size, xi)).collect();
            Some((i, st.layered(&st.coef_at(&pts), ALL)?))
        })
        .collect();
    let slab = |i: usize, a: usize| (a, classified[i].level, classified[i].idx[a], classified[i].sub[a]);
    let mut slabs: std::collections::HashMap<(usize, u8, i64, u16), Option<u8>> = std::collections::HashMap::new();
    for (i, l) in &held {
        if let Some((a, bits)) = l {
            slabs.entry(slab(*i, *a)).and_modify(|b| *b = b.filter(|b| b == bits)).or_insert(Some(*bits));
        }
    }
    let mut off: Vec<usize> = held.iter().filter(|(i, l)| l.is_none_or(|(a, _)| slabs[&slab(*i, a)].is_none())).map(|h| h.0).collect();
    // A face fitted off the axes steps across the cells even where every slab reads alike:
    // turned 1 degree, it moves less than a sample across one.
    off.extend(
        classified
            .iter()
            .enumerate()
            .filter(|(_, c)| {
                c.lam.as_deref().is_some_and(|l| {
                    let mut n = l.n.map(f64::abs);
                    n.sort_by(f64::total_cmp);
                    n[0].hypot(n[1]) > FLAT_NORMAL
                })
            })
            .map(|(i, _)| i),
    );
    off.sort_unstable();
    off.dedup();
    off.first().map(|&i| (off.len(), rounded(place(grid, &classified[i]).0)))
}

fn absorb_slivers(st: &Study, classified: &mut Vec<Classified>, slivers: Vec<Classified>) -> Slivers {
    let Study { s, ctx, dims, ref grid, ref xis, .. } = *st;
    let mut taken = std::collections::HashMap::new();
    let mut taken_by = std::collections::HashMap::<_, Vec<_>>::new();
    let mut gained = std::collections::HashMap::new();
    if slivers.is_empty() {
        return Slivers::default();
    }
    let mut pieces = std::collections::HashMap::<_, u32>::new();
    for c in classified.iter().chain(&slivers) {
        *pieces.entry(key(c)).or_default() += 1;
    }
    let whole: std::collections::HashMap<_, _> =
        classified.iter().enumerate().filter(|(_, c)| pieces[&key(c)] == 1 && c.lam.is_none() && !c.unconfirmed_material).map(|(i, c)| (key(c), i)).collect();
    let reached = |c: &Classified| -> bool {
        let (ctr, size) = place(grid, c);
        let b = cell_box(ctr, size);
        let pts = std::cell::OnceCell::new();
        // Films don't prescribe the material's field.
        s.fixes.iter().filter(|f| f.film.is_none()).any(|f| match f.boundary {
            Boundary::Mirror { axis, at } => b[axis].lo <= at && at <= b[axis].hi,
            _ if matches!(f.region, RegionSel::Face { .. }) => {
                f.region.touches_plane(ctx, b)
                    && f.region.occupied(ctx, pts.get_or_init(|| xis.iter().map(|&xi| at_xi(ctr, size, xi)).collect::<Vec<_>>()), size).iter().any(|o| o.0 > 0.0)
            }
            _ => f.region.touches_plane(ctx, b),
        })
    };
    let beyond_hold = |c: &Classified, at: V3| {
        let (ctr, size) = place(grid, c);
        let b = cell_box(ctr, size * (1.0 - 1e-9));
        s.fixes.iter().any(|f| {
            f.film.is_none()
                && !f.normal
                && f.free.is_empty()
                && f.dofs[..st.ndof].iter().all(|&d| d)
                && !matches!(f.boundary, Boundary::Mirror { .. })
                && matches!(&f.region, RegionSel::Field(rt) if eval::eval_point(rt, ctx, at) > 0.0 && eval_interval(rt, ctx, b, None).hi <= 0.0)
        })
    };
    let materials_held = |sl: &Classified, ctr, size| -> Option<Vec<(f64, f64)>> {
        if !st.stiffness_varies(ctr, size) {
            return None;
        }
        let t = sl.tape.as_deref().unwrap_or(&s.shape);
        let (pts, occ, _) = st.sampled(t, ctr, size);
        let held: Vec<V3> = st.solid_sample_pts(t, size, &pts, &occ).into_iter().enumerate().filter(|&(i, _)| sl.mask >> i & 1 == 1).filter_map(|x| x.1).collect();
        Some(st.coef_at(&held).into_iter().zip(st.nu_at(&held)).collect())
    };
    enum Route {
        Take(usize, [i64; 3]),
        Keep { on_face: bool },
        Leave,
    }
    let routes: Vec<_> = slivers
        .par_iter()
        .map(|sl| {
            // A cell beyond a face on its plane can hold a rounding's worth.
            let Some(m) = sl.moments.as_ref().filter(|m| m[0] > 1e-12 * 8.0 * sl.coef) else { return (Route::Leave, false) };
            if sl.unconfirmed_material || sl.thin & PROPERTY != 0 {
                return (Route::Leave, false);
            }
            let centre = [m[1] / m[0], m[3] / m[0], m[9] / m[0]];
            let (ctr, size) = place(grid, sl);
            let at = at_xi(ctr, size, centre);
            let faces = std::cell::OnceCell::new();
            let faces = || faces.get_or_init(|| face_neighbours(classified, sl, |g| in_cell(classified, dims, g)).filter(|&i| touching(sl, &classified[i])).collect::<Vec<_>>());
            let material = std::cell::OnceCell::new();
            let material = || {
                material.get_or_init(|| {
                    let held = materials_held(sl, ctr, size);
                    let one = held.as_ref().is_none_or(|m| m.iter().all(|&(k, nu)| alike(k, sl.coef) && alike(nu, sl.nu)));
                    (held, one)
                })
            };
            let can_keep = sl.thin & MATERIAL == 0;
            let host = if pieces[&key(sl)] == 1 {
                let reached_sliver = reached(sl);
                let n = 1i64 << sl.level;
                let g: [i64; 3] = std::array::from_fn(|a| sl.idx[a] * n + i64::from(sl.sub[a]));
                (0..27i64)
                    .filter(|&k| k != 13)
                    .filter_map(|k| {
                        let o = [k % 3 - 1, k / 3 % 3 - 1, k / 9 - 1];
                        if (0..3).any(|a| o[a] != 0 && o[a] as f64 * centre[a] <= 0.0) {
                            return None;
                        }
                        let p: [i64; 3] = std::array::from_fn(|a| g[a] + o[a]);
                        let i = *whole.get(&(p.map(|v| v.div_euclid(n)), sl.level, p.map(|v| v.rem_euclid(n) as u16)))?;
                        let c = &classified[i];
                        if !same(c.coef, sl.coef) || !same(c.nu, sl.nu) || !material().1 {
                            return None;
                        }
                        let keep = reached_sliver || reached(c);
                        let axes = o.iter().filter(|&&v| v != 0).count();
                        let supported = || if axes == 1 { faces().contains(&i) } else { touch(sl.mask, c.mask, o) };
                        (!keep || can_keep && supported() && !beyond_hold(c, at)).then_some((i, o, keep, axes))
                    })
                    // Prefer absorption, then more material, then a shared face or edge.
                    .max_by(|a, b| b.2.cmp(&a.2).then(classified[a.0].frac.total_cmp(&classified[b.0].frac)).then(b.3.cmp(&a.3)))
            } else {
                None
            };
            let host_on_face = host.is_some_and(|(i, o, keep, axes)| axes == 1 && (keep || touch(sl.mask, classified[i].mask, o)));
            let route = match host {
                Some((i, o, false, _)) => Route::Take(i, o),
                Some(_) => Route::Keep { on_face: host_on_face || !faces().is_empty() },
                None if can_keep && faces().iter().any(|&i| !beyond_hold(&classified[i], at)) => Route::Keep { on_face: true },
                None => Route::Leave,
            };
            // A mixed sliver's mean may match a neighbour without sharing either material.
            let unalike = !host_on_face && !faces().is_empty() && {
                let unmatched = |k, nu| !faces().iter().any(|&i| of_material(&classified[i], k, nu));
                let (held, one) = material();
                if *one { unmatched(sl.coef, sl.nu) } else { held.as_ref().is_none_or(|m| m.is_empty() || m.iter().any(|&(k, nu)| unmatched(k, nu))) }
            };
            (route, unalike)
        })
        .collect();

    let mut left = Vec::new();
    let mut kept = Vec::new();
    let mut unalike = Vec::new();
    for (sl, (route, lacks_material)) in slivers.into_iter().zip(routes) {
        if lacks_material {
            unalike.push(place(grid, &sl).0);
        }
        match route {
            Route::Leave => left.push(sl),
            Route::Keep { on_face } => kept.push((sl, on_face)),
            Route::Take(i, o) => {
                let host = key(&classified[i]);
                taken.insert(key(&sl), (host, o));
                let moved = moved_moments(sl.moments.as_ref().expect("a sliver's moments"), o.map(|v| -2.0 * v as f64));
                let gain = gained.entry(host).or_insert(([0.0; 27], 0.0));
                gain.0.iter_mut().zip(moved).for_each(|(g, m)| *g += m);
                gain.1 += sl.frac;
                taken_by.entry(host).or_default().push((sl, o.map(|v| -v)));
            }
        }
    }

    // A sliver held by an edge alone is a hinge; leaving a bridge can unhold a run beyond it.
    leave_unheld(&mut kept, &mut left);
    // The partition in settle preserves the cell order used by bridges.
    let mut drop = bridges(classified, kept.iter().map(|(c, _)| c), dims);
    if !drop.is_empty() {
        drop.sort_unstable();
        leave_slivers(&mut kept, &mut left, |i| drop.binary_search(&i).is_ok());
        leave_unheld(&mut kept, &mut left);
    }
    if !kept.is_empty() {
        classified.extend(kept.into_iter().map(|(c, _)| c));
        classified.sort_by_key(|c| st.order(c));
    }
    let volume = left.iter().map(|c| c.frac * place(grid, c).1.powi(3)).sum();
    Slivers { taken, gained, taken_by, left, volume, unalike, apart: None }
}

fn leave_slivers(kept: &mut Vec<(Classified, bool)>, left: &mut Vec<Classified>, drop: impl Fn(usize) -> bool) {
    let mut i = 0;
    left.extend(
        kept.extract_if(.., |_| {
            let remove = drop(i);
            i += 1;
            remove
        })
        .map(|(c, _)| c),
    );
}

fn leave_unheld(kept: &mut Vec<(Classified, bool)>, left: &mut Vec<Classified>) {
    let mut held: Vec<bool> = kept.iter().map(|(_, on_face)| *on_face).collect();
    if held.iter().all(|&h| h) {
        return;
    }
    let by_cell = slivers_by_cell(kept.iter().map(|(c, _)| c));
    let mut visit: Vec<_> = (0..kept.len()).filter(|&i| held[i]).collect();
    while let Some(i) = visit.pop() {
        let c = &kept[i].0;
        for &j in beside(c).flat_map(|g| by_cell.get(&g).into_iter().flatten()) {
            if !held[j] && face_to_face(c, &kept[j].0) && touching(c, &kept[j].0) {
                held[j] = true;
                visit.push(j);
            }
        }
    }
    leave_slivers(kept, left, |i| !held[i]);
}

/// Slivers that would join cells the mesh holds apart; leaving one can clear a later one.
fn bridges<'a>(cells: &[Classified], alone: impl IntoIterator<Item = &'a Classified>, dims: [i64; 3]) -> Vec<usize> {
    let mut on: Vec<_> = alone.into_iter().collect();
    if on.is_empty() {
        return Vec::new();
    }
    let Numbering { cell_nodes, hang, .. } = number(cells, dims, cells.iter().map(|c| c.level).max().unwrap_or(0));
    let mut indices: Vec<_> = (0..on.len()).collect();
    let mut out = Vec::new();
    while let Err((i, _)) = apart(cells, &[], &on, dims, &cell_nodes, &hang) {
        on.remove(i);
        out.push(indices.remove(i));
    }
    out
}

fn face_to_face(a: &impl Placed, b: &impl Placed) -> bool {
    let ((la, sa), (lb, sb)) = (lattice(a, MAX_DEPTH), lattice(b, MAX_DEPTH));
    let overlap: [i64; 3] = std::array::from_fn(|d| (la[d] + sa).min(lb[d] + sb) - la[d].max(lb[d]));
    overlap.iter().all(|&o| o >= 0) && overlap.iter().filter(|&&o| o == 0).count() == 1
}

fn materials(c: &Classified) -> impl Iterator<Item = (f64, f64)> {
    let (a, b) = c.lam.as_deref().map_or(((c.coef, c.nu), None), |l| (l.a, Some(l.b)));
    std::iter::once(a).chain(b)
}

fn of_material(c: &Classified, coef: f64, nu: f64) -> bool {
    materials(c).any(|(k, v)| alike(k, coef) && alike(v, nu))
}

pub(super) fn shares_material(a: &Classified, b: &Classified) -> bool {
    materials(a).any(|(k, nu)| of_material(b, k, nu))
}

fn dropped_apart(st: &Study, classified: &[Classified], slivers: &Slivers, cell_nodes: &[[u32; 8]], hang: &[(u32, Vec<(u32, f64)>)]) -> (Option<(V3, String)>, Vec<V3>) {
    let Study { s, ctx, dims, ref grid, .. } = *st;
    let left: Vec<&Classified> = slivers.left.iter().filter(|sl| sl.moments.as_ref().is_some_and(|m| m[0] > 1e-12 * 8.0 * sl.coef)).collect();
    let mut taken: Vec<&Classified> = slivers.taken_by.values().flatten().map(|t| &t.0).collect();
    taken.sort_unstable_by_key(|sl| st.order(sl));
    let of = |i: usize| left.get(i).copied().unwrap_or_else(|| taken[i - left.len()]);
    match apart(classified, &left, &taken, dims, cell_nodes, hang) {
        Err((i, what)) => (Some((rounded(place(grid, of(i)).0), what)), Vec::new()),
        Ok(unsure) => {
            let points = unsure
                .into_iter()
                .filter_map(|i| {
                    let (ctr, size) = place(grid, of(i));
                    material_in(of(i).tape.as_deref().unwrap_or(&s.shape), ctx, cell_box(ctr, size), size / K as f64 / LOST_FLOOR)
                })
                .collect();
            (None, points)
        }
    }
}

fn beside(c: &Classified) -> impl Iterator<Item = [i64; 3]> {
    let n = 1i64 << MAX_DEPTH;
    let (lo, side) = lattice(c, MAX_DEPTH);
    let [(x0, x1), (y0, y1), (z0, z1)] = lo.map(|v| ((v - 1).div_euclid(n), (v + side).div_euclid(n)));
    (z0..=z1).flat_map(move |z| (y0..=y1).flat_map(move |y| (x0..=x1).map(move |x| [x, y, z])))
}

fn slivers_by_cell<'a>(slivers: impl Iterator<Item = &'a Classified>) -> std::collections::HashMap<[i64; 3], Vec<usize>> {
    let mut by_cell = std::collections::HashMap::<_, Vec<_>>::new();
    for (i, sl) in slivers.enumerate() {
        by_cell.entry(sl.idx).or_default().push(i);
    }
    by_cell
}

/// The first left or taken sliver joining pieces the mesh holds apart, by sample contact alone;
/// else those whose boxes suggest a join their samples cannot confirm (for the material walk).
fn apart(
    cells: &[Classified],
    left: &[&Classified],
    taken: &[&Classified],
    dims: [i64; 3],
    cell_nodes: &[[u32; 8]],
    hang: &[(u32, Vec<(u32, f64)>)],
) -> Result<Vec<usize>, (usize, String)> {
    let at = |idx: [i64; 3]| in_cell(cells, dims, idx);
    let all: Vec<&Classified> = left.iter().chain(taken).copied().collect();
    let by_cell = slivers_by_cell(all.iter().copied());
    let places = |held: &[&[u32]]| held_groups_apart(held, &[], cell_nodes, hang);
    let disjoint = |a: &[u32], b: &[u32]| !a.iter().any(|c| b.binary_search(c).is_ok());
    let (held, (own, after)): (Vec<Vec<u32>>, (Vec<usize>, Vec<Vec<usize>>)) = all
        .par_iter()
        .enumerate()
        .map(|(i, sl)| {
            let (mut held, mut after) = (Vec::new(), Vec::new());
            for g in beside(sl) {
                held.extend(at(g).filter(|&j| touching(*sl, &cells[j])).map(|j| j as u32));
                after.extend(by_cell.get(&g).into_iter().flatten().copied().filter(|&j| j > i && touching(*sl, all[j])));
            }
            let own = places(&[&held]);
            (held, (own, after))
        })
        .unzip();
    let mut first: Option<(usize, usize)> = None;
    let mut joins = |i: usize, places: usize| {
        if places > 1 && first.is_none_or(|f| i < f.0) {
            first = Some((i, places));
        }
    };
    let touches = || after.iter().enumerate().flat_map(|(i, js)| js.iter().map(move |&j| (i, j)));
    let mut run: Vec<u32> = (0..all.len() as u32).collect();
    for (i, j) in touches().filter(|&(i, j)| held[i].is_empty() && held[j].is_empty()) {
        let (a, b) = (find(&mut run, i as u32), find(&mut run, j as u32));
        run[a.max(b) as usize] = a.min(b);
    }
    let mut ends: std::collections::BTreeMap<u32, Vec<u32>> = std::collections::BTreeMap::new();
    for (i, j) in touches() {
        match (held[i].is_empty(), held[j].is_empty()) {
            (false, false) if disjoint(&held[i], &held[j]) => joins(i, places(&[&held[i], &held[j]])),
            (true, false) => ends.entry(find(&mut run, i as u32)).or_default().extend(&held[j]),
            (false, true) => ends.entry(find(&mut run, j as u32)).or_default().extend(&held[i]),
            _ => {}
        }
    }
    // A run with no held end (a foil stopping a sample short of both tines) is sorted by the boxes it touches.
    let boxes_touch = |a: &Classified, b: &Classified| -> bool {
        let ((la, sa), (lb, sb)) = (lattice(a, MAX_DEPTH), lattice(b, MAX_DEPTH));
        (0..3).all(|d| la[d] <= lb[d] + sb && lb[d] <= la[d] + sa)
    };
    let reach: Vec<Vec<u32>> = all
        .iter()
        .zip(&held)
        .map(|(sl, held)| {
            if !held.is_empty() {
                return Vec::new();
            }
            beside(sl).flat_map(|g| at(g).filter(|&j| boxes_touch(sl, &cells[j])).map(|j| j as u32)).collect()
        })
        .collect();
    let mut loose: std::collections::BTreeMap<u32, Vec<u32>> = std::collections::BTreeMap::new();
    for i in 0..all.len() {
        if held[i].is_empty() {
            let root = find(&mut run, i as u32);
            if !ends.contains_key(&root) {
                loose.entry(root).or_default().extend(&reach[i]);
            }
        }
    }
    own.iter().enumerate().for_each(|(i, &p)| joins(i, p));
    for (&i, held) in ends.iter_mut().chain(&mut loose) {
        held.sort_unstable();
        held.dedup();
        joins(i as usize, places(&[held]));
    }
    if let Some((i, places)) = first {
        return Err((i, format!("joins the material the cells hold in {places} places apart")));
    }
    let mut unsure = Vec::new();
    let sides: Vec<[&[u32]; 2]> = (0..all.len())
        .map(|i| -> [&[u32]; 2] {
            if !held[i].is_empty() {
                return [&held[i], &[]];
            }
            let root = find(&mut run, i as u32);
            if let Some(end) = ends.get(&root) {
                if !reach[i].is_empty() && places(&[end, &reach[i]]) > 1 {
                    unsure.push(i);
                }
                [end, &reach[i]]
            } else {
                [&loose[&root], &[]]
            }
        })
        .collect();
    for (i, sl) in all.iter().enumerate().filter(|(i, _)| sides[*i].iter().any(|s| !s.is_empty())) {
        let [a, b] = sides[i];
        for j in beside(sl).flat_map(|g| by_cell.get(&g).into_iter().flatten().copied()).filter(|&j| j > i) {
            let [c, d] = sides[j];
            if !(c.is_empty() && d.is_empty())
                && boxes_touch(sl, all[j])
                && !after[i].contains(&j)
                && sides[i].iter().all(|left| sides[j].iter().all(|right| disjoint(left, right)))
                && places(&[a, b, c, d]) > 1
            {
                unsure.extend([i, j]);
            }
        }
    }
    unsure.sort_unstable();
    unsure.dedup();
    // A grid cell is skin only when every left sliver in it is held.
    if left.is_empty() {
        return Ok(unsure);
    }
    let mut grid_skin: std::collections::HashMap<[i64; 3], bool> = std::collections::HashMap::new();
    let mut found: Vec<([i64; 3], V3)> = Vec::new();
    for (i, sl) in left.iter().enumerate() {
        let entry = grid_skin.entry(sl.idx).or_insert_with(|| {
            found.push((sl.idx, [0.0; 3]));
            true
        });
        *entry &= !held[i].is_empty();
    }
    let seen = |i: [i64; 3]| !at(i).is_empty();
    match slivers::joins(found, &seen, &|idx| grid_skin.get(&idx).copied().unwrap_or(true)) {
        Some((cell, _, what)) => Err((left.iter().position(|sl| sl.idx == cell).expect("a sliver of the cell"), what)),
        None => Ok(unsure),
    }
}

/// How far past half their distance through the material the mesh may join two cells, in the
/// smaller one's sides: a cell into a lens's body from its rim.
const REACH: f64 = 2.0;

const REACH_MOST: f64 = 4.0;

/// The first material the walk took that leads into kept cells the mesh holds apart near it: a foil
/// across a slot joins its faces, which the mesh joins only round the slot's root.
fn tied(
    cells: &[Classified],
    dims: [i64; 3],
    (o, h): (V3, f64),
    (shape, ctx): (&std::sync::Arc<Tape>, &Ctx),
    cell_nodes: &[[u32; 8]],
    hang: &[(u32, Vec<(u32, f64)>)],
    taken: &[V3],
) -> Option<(V3, String)> {
    if taken.is_empty() {
        return None;
    }
    let k = K as i64;
    let n = k << MAX_DEPTH;
    let unit = h / n as f64;
    let finest = h / f64::from(1u32 << MAX_DEPTH);
    let samples = |p: V3| -> Vec<[i64; 3]> {
        let at = |e: f64| -> [i64; 3] { std::array::from_fn(|a| ((p[a] - o[a]) / unit + e).floor() as i64) };
        let (lo, hi) = (at(-1e-6), at(1e-6));
        (0..8usize).filter(|m| (0..3).all(|a| m >> a & 1 == 0 || hi[a] != lo[a])).map(|m| std::array::from_fn(|a| if m >> a & 1 == 1 { hi[a] } else { lo[a] })).collect()
    };
    let cells_at = |q: [i64; 3]| -> Vec<(u32, bool)> {
        in_cell(cells, dims, q.map(|v| v.div_euclid(n)))
            .filter_map(|i| {
                let c = &cells[i];
                let (lo, side) = lattice(c, MAX_DEPTH);
                let rel: [i64; 3] = std::array::from_fn(|a| q[a] - k * lo[a]);
                rel.iter().all(|v| (0..k * side).contains(v)).then(|| {
                    let j = rel.map(|v| v / side);
                    (i as u32, c.mask >> (j[0] + k * j[1] + k * k * j[2]) & 1 == 1)
                })
            })
            .collect()
    };
    let seen = |p: V3| samples(p).into_iter().any(|q| cells_at(q).iter().any(|c| c.1));
    let held_by = |p: V3| -> Vec<u32> {
        let mut all: Vec<u32> = samples(p).into_iter().flat_map(&cells_at).filter(|c| c.1).map(|c| c.0).collect();
        all.sort_unstable();
        all.dedup();
        all
    };
    let mut follow = slivers::Follow::new(shape, ctx, h / K as f64);
    for &x in taken {
        follow.from(x, &seen);
    }
    let led = follow.followed();
    if let Some(at) = led.short {
        return Some((rounded(at), "is more than can be followed to all it joins".into()));
    }
    let len = |s: &[u32; 2]| v3::norm(v3::sub(led.at[s[0] as usize], led.at[s[1] as usize]));
    let mut next: Vec<Vec<(u32, f64)>> = vec![Vec::new(); led.at.len()];
    for s in &led.steps {
        next[s[0] as usize].push((s[1], len(s)));
        next[s[1] as usize].push((s[0], len(s)));
    }
    let (mut far, mut nearest) = (vec![f64::INFINITY; led.at.len()], vec![u32::MAX; led.at.len()]);
    let mut queue = std::collections::BinaryHeap::new();
    for (i, _) in led.held.iter().enumerate().filter(|h| *h.1) {
        (far[i], nearest[i]) = (0.0, i as u32);
        queue.push(std::cmp::Reverse((0u64, i as u32)));
    }
    // Non-negative f64s order as their bits.
    while let Some(std::cmp::Reverse((d, i))) = queue.pop() {
        if f64::from_bits(d) > far[i as usize] {
            continue;
        }
        for &(j, l) in &next[i as usize] {
            let to = far[i as usize] + l;
            if to < far[j as usize] {
                (far[j as usize], nearest[j as usize]) = (to, nearest[i as usize]);
                queue.push(std::cmp::Reverse((to.to_bits(), j)));
            }
        }
    }
    let mut meets: Vec<(f64, u32, u32, u32)> = led
        .steps
        .iter()
        .filter(|s| nearest[s[0] as usize] != u32::MAX && nearest[s[1] as usize] != u32::MAX && nearest[s[0] as usize] != nearest[s[1] as usize])
        .map(|s| {
            let (a, b) = (nearest[s[0] as usize], nearest[s[1] as usize]);
            let at = if led.held[s[0] as usize] { s[1] } else { s[0] };
            (far[s[0] as usize] + len(s) + far[s[1] as usize], a.min(b), a.max(b), at)
        })
        .collect();
    meets.sort_by(|x, y| x.0.total_cmp(&y.0).then((x.1, x.2, x.3).cmp(&(y.1, y.2, y.3))));
    let mut asked: std::collections::HashSet<(Vec<u32>, Vec<u32>)> = std::collections::HashSet::new();
    let mut apart: std::collections::HashMap<Vec<u32>, bool> = std::collections::HashMap::new();
    for (l, a, b, at) in meets {
        let (pa, pb) = (led.at[a as usize], led.at[b as usize]);
        let (ha, hb) = (held_by(pa), held_by(pb));
        let mut both: Vec<_> = ha.iter().chain(&hb).copied().collect();
        both.sort_unstable();
        both.dedup();
        if !*apart.entry(both.clone()).or_insert_with(|| held_apart(&both, cell_nodes, hang) > 1) {
            continue;
        }
        let largest = |of: &[u32]| of.iter().map(|&c| lattice(&cells[c as usize], MAX_DEPTH).1 as f64 * finest).fold(0.0, f64::max);
        let side = largest(&ha).min(largest(&hb));
        let mid = v3::scale(v3::add(pa, pb), 0.5);
        let r = (0.5 * l + REACH * side).min(REACH_MOST * h);
        let grid_at = |p: f64, a: usize| ((p - o[a]) / h).floor() as i64;
        let (lo, hi): ([i64; 3], [i64; 3]) = (std::array::from_fn(|a| grid_at(mid[a] - r, a)), std::array::from_fn(|a| grid_at(mid[a] + r, a)));
        let within = |i: &usize| {
            let (c, side) = lattice(&cells[*i], MAX_DEPTH);
            let gap: f64 = (0..3)
                .map(|a| {
                    let (l, u) = (o[a] + c[a] as f64 * finest, o[a] + (c[a] + side) as f64 * finest);
                    (l - mid[a]).max(mid[a] - u).max(0.0).powi(2)
                })
                .sum();
            gap <= r * r
        };
        let round: Vec<u32> = (lo[2]..=hi[2])
            .flat_map(|z| (lo[1]..=hi[1]).flat_map(move |y| (lo[0]..=hi[0]).map(move |x| [x, y, z])))
            .flat_map(|g| in_cell(cells, dims, g).filter(within).map(|i| i as u32))
            .collect();
        if !asked.insert((both.clone(), round.clone())) {
            continue;
        }
        let places = held_apart_through(&both, &round, cell_nodes, hang);
        if places > 1 {
            return Some((rounded(led.at[at as usize]), format!("joins the material the cells hold in {places} places apart")));
        }
    }
    None
}

fn held_apart(cells: &[u32], cell_nodes: &[[u32; 8]], hang: &[(u32, Vec<(u32, f64)>)]) -> usize {
    held_apart_through(cells, &[], cell_nodes, hang)
}

fn held_apart_through(held: &[u32], through: &[u32], cell_nodes: &[[u32; 8]], hang: &[(u32, Vec<(u32, f64)>)]) -> usize {
    held_groups_apart(&[held], through, cell_nodes, hang)
}

fn held_groups_apart(held: &[&[u32]], through: &[u32], cell_nodes: &[[u32; 8]], hang: &[(u32, Vec<(u32, f64)>)]) -> usize {
    let count: usize = held.iter().map(|group| group.len()).sum();
    if count < 2 {
        return count;
    }
    let held_cells = || held.iter().flat_map(|group| group.iter().copied());
    let cells = || held_cells().chain(through.iter().copied());
    let hung = |n: u32| hang.binary_search_by_key(&n, |h| h.0).ok().map(|i| hang[i].1.iter().map(|m| m.0));
    let mut nodes: Vec<u32> = cells().flat_map(|c| cell_nodes[c as usize]).flat_map(|n| std::iter::once(n).chain(hung(n).into_iter().flatten())).collect();
    nodes.sort_unstable();
    nodes.dedup();
    let slot = |n: u32| nodes.binary_search(&n).expect("a node of the cells") as u32;
    let mut parent: Vec<u32> = (0..nodes.len() as u32).collect();
    let mut join = |a: u32, b: u32| {
        let (ra, rb) = (find(&mut parent, slot(a)), find(&mut parent, slot(b)));
        parent[ra as usize] = rb;
    };
    for c in cells() {
        let of = cell_nodes[c as usize];
        of[1..].iter().for_each(|&m| join(of[0], m));
    }
    for &n in &nodes {
        hung(n).into_iter().flatten().for_each(|m| join(n, m));
    }
    let pieces: std::collections::HashSet<u32> = held_cells().map(|c| find(&mut parent, slot(cell_nodes[c as usize][0]))).collect();
    pieces.len()
}

fn glued(st: &Study, classified: &[Classified]) -> Option<(usize, V3, f64)> {
    let Study { s, ctx, ref grid, .. } = *st;
    let mut cut: Vec<&Classified> = classified.iter().filter(|c| c.moments.is_some()).collect();
    cut.dedup_by_key(|c| (c.idx, c.level, c.sub));
    let glued_cells: Vec<(f64, V3)> = cut
        .par_iter()
        .filter_map(|c| {
            let t = c.tape.as_ref().expect("a cut cell's tape");
            let (ctr, size) = place(grid, *c);
            let (pts, occ, _) = st.sampled(t, ctr, size);
            glued_gap(t, &s.shape, ctx, &pts, &occ, size, ctr)
        })
        .collect();
    glued_cells.iter().min_by(|a, b| a.0.total_cmp(&b.0)).map(|&(w, at)| (glued_cells.len(), rounded(at), (w * 1000.0).round() / 1000.0))
}

/// A whole-cell interface parallel to a wall, on a plane a claim's grid shares with the next
/// coarser one, is placed alike on both, so the grids' difference misses its error.
fn interface_shared(st: &Study, classified: &[Classified]) -> Option<(usize, V3, f64)> {
    let Study { s, h, ref grid, ref props, .. } = *st;
    if props.is_empty() || s.split_as.is_some_and(|j| j < h * (1.0 - 1e-9)) {
        return None;
    }
    let at: Vec<(V3, f64)> = classified
        .par_iter()
        .filter(|c| c.moments.is_none() && c.lam.is_none())
        .filter_map(|c| {
            let (ctr, size) = place(grid, c);
            let cut = PROPERTY_SHRINK * size;
            // One material across the cell of the grid twice as coarse: a face both grids place alike.
            let block: V3 = ctr.map(|v| (v / (2.0 * size)).floor() * 2.0 * size);
            let values = |a: usize, sg: f64, t0: f64, t1: f64| -> Option<Vec<f64>> {
                let (mut lo, mut hi): (V3, V3) = (block.map(|v| v + cut), block.map(|v| v + 2.0 * size - cut));
                let (p, q) = (ctr[a] + sg * t0 * size, ctr[a] + sg * t1 * size);
                (lo[a], hi[a]) = (p.min(q), p.max(q));
                st.one_material(lo, hi)
            };
            let one = |a: usize, sg: f64, t0: f64, t1: f64| values(a, sg, t0, t1).is_some();
            const SLABS: usize = 32;
            (0..3)
                .any(|a| {
                    [1.0f64, -1.0].into_iter().any(|sg| {
                        let wall = ctr[a] + sg * 0.5 * size;
                        let q = wall / (2.0 * size);
                        if (q - q.round()).abs() > 1e-6 || !one(a, -sg, 0.0, 0.5 - cut / size) || one(a, sg, 0.0, 0.5 - cut / size) {
                            return false;
                        }
                        // Parallel to the wall: at most two adjacent slabs vary, and those beyond are one other material.
                        let slab = |k: usize| (0.5 * k as f64 / SLABS as f64, (0.5 * (k + 1) as f64 / SLABS as f64).min(0.5 - cut / size));
                        let varied: Vec<usize> = (0..SLABS).filter(|&k| !one(a, sg, slab(k).0, slab(k).1)).collect();
                        let (Some(&k0), Some(&k1)) = (varied.first(), varied.last()) else { return false };
                        varied.len() <= 2
                            && k1 - k0 < 2
                            && k1 + 1 < SLABS
                            && values(a, sg, slab(k1 + 1).0, 0.5 - cut / size).zip(values(a, -sg, 0.0, 0.5 - cut / size)).is_some_and(|(beyond, inner)| beyond != inner)
                    })
                })
                .then_some((ctr, 2.0 * size))
        })
        .collect();
    at.first().map(|&(p, plane)| (at.len(), rounded(p), plane))
}

#[cfg(test)]
mod tests {
    use super::*;
    use ink_core::grid;

    const DIMS: [i64; 3] = [8, 4, 2];

    fn bits(keep: impl Fn([usize; 3]) -> bool) -> u64 {
        (0..64).filter(|&i| keep([i % K, (i / K) % K, i / (K * K)])).fold(0, |m, i| m | 1 << i)
    }

    fn cell(g: [i64; 3], side: i64, mask: u64) -> Classified {
        let n = 1i64 << MAX_DEPTH;
        Classified {
            idx: g.map(|v| v.div_euclid(n)),
            frac: if mask == ALL { 1.0 } else { 0.01 },
            coef: 1.0,
            nu: 0.3,
            moments: (mask != ALL).then_some([0.01; 27]),
            tape: None,
            mask,
            thin: 0,
            resolved: 0,
            unconfirmed_material: false,
            level: MAX_DEPTH - side.trailing_zeros() as u8,
            sub: g.map(|v| (v.rem_euclid(n) / side) as u16),
            thinnest: None,
            lam: None,
        }
    }

    fn sorted(mut cells: Vec<Classified>) -> Vec<Classified> {
        cells.sort_by_key(|c| {
            let at = |a: usize| u32::from(c.sub[a]) << (MAX_DEPTH - c.level);
            (grid::index(c.idx.map(|v| v as usize), DIMS.map(|v| v as usize)), at(2), at(1), at(0))
        });
        cells
    }

    fn sort(kept: &[Classified], left: &[Classified], taken: &[Classified]) -> Option<String> {
        let (kept, left) = (sorted(kept.to_vec()), sorted(left.to_vec()));
        let Numbering { cell_nodes, hang, .. } = number(&kept, DIMS, kept.iter().map(|c| c.level).max().unwrap_or(0));
        let left: Vec<&Classified> = left.iter().collect();
        let taken: Vec<&Classified> = taken.iter().collect();
        apart(&kept, &left, &taken, DIMS, &cell_nodes, &hang).err().map(|a| a.1)
    }

    fn on_the_grid(kept: &[Classified], left: &[Classified]) -> Option<String> {
        let found = left.iter().map(|c| (c.idx, [0.0; 3])).collect();
        slivers::joins(found, &|i| kept.iter().any(|c| c.idx == i), &|_| true).map(|j| j.2)
    }

    /// A fork one finest cell thick: tine a at y `a`, tine b at y 15, joined by a root at x 7.
    fn fork(a: i64) -> Vec<Classified> {
        let tines = (8..16).flat_map(|x| [cell([x, a, 8], 1, ALL), cell([x, 15, 8], 1, ALL)]);
        tines.chain((15..=a).map(|y| cell([7, y, 8], 1, ALL))).collect()
    }

    fn foil() -> u64 {
        bits(|p| p[2] == 0)
    }

    #[test]
    fn a_tie_of_slivers_across_a_slot_within_a_grid_cell_joins_its_sides() {
        for long in 1..=4 {
            let tie: Vec<Classified> = (11..11 + long).flat_map(|x| [cell([x, 16, 8], 1, foil()), cell([x, 17, 8], 1, foil())]).collect();
            assert!(on_the_grid(&fork(18), &tie).is_none());
            let said = sort(&fork(18), &tie, &[]);
            assert!(said.as_ref().is_some_and(|w| w.contains("2 places apart")), "{long} long: {said:?}");
        }
        let tie = [cell([12, 16, 8], 1, foil())];
        assert!(on_the_grid(&fork(17), &tie).is_none());
        assert!(sort(&fork(17), &tie, &[]).is_some_and(|w| w.contains("2 places apart")));
        let tie: Vec<Classified> = (16..19).map(|y| cell([12, y, 8], 1, foil())).collect();
        assert!(sort(&fork(19), &tie, &[]).is_some_and(|w| w.contains("2 places apart")));
        let tie = [cell([8, 16, 8], 1, foil()), cell([8, 17, 8], 1, foil())];
        assert_eq!(sort(&fork(18), &tie, &[]), None);
    }

    #[test]
    fn a_tie_across_a_slot_joins_tines_of_cells_of_other_sizes() {
        let tines: Vec<Classified> = (0..4).map(|i| cell([8 + 2 * i, 18, 8], 2, ALL)).chain([cell([8, 8, 8], 8, ALL)]).collect();
        let tie = [cell([12, 16, 8], 1, foil()), cell([12, 17, 8], 1, foil())];
        assert!(on_the_grid(&tines, &tie).is_none());
        assert!(sort(&tines, &tie, &[]).is_some_and(|w| w.contains("2 places apart")));
        assert_eq!(sort(&tines, &tie[..1], &[]), None);
        assert_eq!(sort(&tines, &tie[1..], &[]), None);
        let joined: Vec<Classified> = tines.iter().cloned().chain([cell([0, 16, 8], 8, ALL)]).collect();
        let tie = [cell([8, 16, 8], 1, foil()), cell([8, 17, 8], 1, foil())];
        assert_eq!(sort(&joined, &tie, &[]), None);
    }

    #[test]
    fn a_sliver_on_one_side_of_a_slot_is_that_sides_skin() {
        let near_a = bits(|p| p[1] >= 2 && p[2] == 0);
        assert_eq!(sort(&fork(17), &[cell([12, 16, 8], 1, near_a)], &[]), None);
        assert_eq!(sort(&fork(18), &[cell([12, 17, 8], 1, foil()), cell([12, 16, 8], 1, near_a)], &[]), None);
        let (on_a, on_b) = (bits(|p| p[1] == 3), bits(|p| p[1] == 0));
        let skins = |a: i64| -> Vec<Classified> { (8..16).flat_map(|x| [cell([x, a - 1, 8], 1, on_a), cell([x, 16, 8], 1, on_b)]).collect() };
        assert_eq!(sort(&fork(17), &skins(17), &[]), None);
        assert_eq!(sort(&fork(18), &skins(18), &[]), None);
        let face: Vec<Classified> = (0..8).map(|x| cell([8 * x, 0, 0], 8, ALL)).collect();
        let sheet: Vec<Classified> = (0..8).map(|x| cell([8 * x, 8, 0], 8, on_b)).collect();
        assert_eq!(sort(&face, &sheet, &[]), None);
    }

    #[test]
    fn a_tie_is_sorted_apart_from_the_skin_round_its_slot() {
        let (on_a, on_b, on_root) = (bits(|p| p[1] == 3), bits(|p| p[1] == 0), bits(|p| p[0] == 0));
        let skin = |tie: Option<i64>| -> Vec<Classified> {
            (8..16)
                .flat_map(|x| {
                    let more = if x == 8 {
                        on_root
                    } else if tie == Some(x) {
                        foil()
                    } else {
                        0
                    };
                    [cell([x, 17, 8], 1, on_a | more), cell([x, 16, 8], 1, on_b | more)]
                })
                .collect()
        };
        assert_eq!(sort(&fork(18), &skin(None), &[]), None);
        assert!(sort(&fork(18), &skin(Some(14)), &[]).is_some_and(|w| w.contains("2 places apart")));
    }

    fn part(boxes: &[(V3, V3)]) -> std::sync::Arc<Tape> {
        use ink_core::graph::{Graph, Var};
        let mut g = Graph::new();
        let at = [Var::X, Var::Y, Var::Z].map(|v| g.var(v));
        let mut all = None;
        for (lo, hi) in boxes {
            let mut b = None;
            for a in 0..3 {
                let (l, h) = (g.constant(lo[a]), g.constant(hi[a]));
                let (under, over) = (g.sub(l, at[a]), g.sub(at[a], h));
                let m = g.max(under, over);
                b = Some(b.map_or(m, |b| g.max(b, m)));
            }
            let b = b.expect("three axes");
            all = Some(all.map_or(b, |a| g.min(a, b)));
        }
        std::sync::Arc::new(Tape::new(&g, all.expect("a box")))
    }

    fn follow(a: i64, more: &[(V3, V3)], taken: &[V3]) -> Option<String> {
        let kept = sorted(fork(a));
        let Numbering { cell_nodes, hang, .. } = number(&kept, DIMS, MAX_DEPTH);
        let top = (a + 1) as f64;
        let boxes: Vec<(V3, V3)> = [([8.0, a as f64, 8.0], [16.0, top, 9.0]), ([8.0, 15.0, 8.0], [16.0, 16.0, 9.0]), ([7.0, 15.0, 8.0], [8.0, top, 9.0])]
            .into_iter()
            .chain(more.iter().copied())
            .collect();
        tied(&kept, DIMS, ([0.0; 3], 8.0), (&part(&boxes), &Ctx::new(0.0, Vec::new())), &cell_nodes, &hang, taken).map(|t| t.1)
    }

    #[test]
    fn a_foil_no_cell_sees_across_a_slot_joins_its_sides() {
        let foil = |x: [f64; 2], y: [f64; 2]| ([x[0], y[0], 8.4], [x[1], y[1], 8.41]);
        let across = [foil([11.0, 13.0], [15.5, 18.5])];
        for at in [[12.0, 17.0, 8.405], [11.2, 16.1, 8.401], [12.9, 17.9, 8.409]] {
            let said = follow(18, &across, &[at]);
            assert!(said.as_ref().is_some_and(|w| w.contains("2 places apart")), "from {at:?}: {said:?}");
        }
        assert!(follow(20, &[foil([11.0, 13.0], [15.5, 20.5])], &[[12.0, 18.0, 8.405]]).is_some());
        assert!(follow(18, &[foil([12.0, 12.05], [15.5, 18.5])], &[[12.02, 17.0, 8.405]]).is_some());
        for from in [16.1, 17.0] {
            assert_eq!(follow(18, &[foil([11.0, 13.0], [from, 18.5])], &[[12.0, 17.5, 8.405]]), None, "from {from}");
        }
        assert_eq!(follow(18, &[foil([7.5, 8.5], [15.5, 18.5])], &[[8.3, 17.0, 8.405]]), None);
        assert_eq!(follow(18, &[foil([8.1, 8.6], [15.5, 18.5])], &[[8.3, 17.0, 8.405]]), None);
        for to in [13.0, 16.0] {
            for at in [[8.3, 17.0, 8.405], [12.5, 17.2, 8.405]] {
                let said = follow(18, &[foil([7.5, to], [15.5, 18.5])], &[at]);
                assert!(said.as_ref().is_some_and(|w| w.contains("2 places apart")), "to {to}, from {at:?}: {said:?}");
            }
        }
        assert_eq!(follow(18, &across, &[[12.0, 17.0, 8.7], [12.0, 18.5, 8.5]]), None);
    }

    #[test]
    fn material_followed_from_many_points_is_sorted_as_one_whatever_their_order() {
        let runs = [([11.0, 15.5, 8.2], [13.0, 17.01, 8.21]), ([11.0, 17.0, 8.2], [13.0, 17.01, 8.81]), ([11.0, 17.0, 8.8], [13.0, 18.5, 8.81])];
        let starts = [[12.0, 16.5, 8.205], [12.0, 17.005, 8.5], [12.0, 17.6, 8.805]];
        for order in [[0, 1, 2], [2, 1, 0], [1, 0, 2], [1, 2, 0]] {
            let taken: Vec<V3> = order.iter().map(|&i| starts[i]).collect();
            let said = follow(18, &runs, &taken);
            assert!(said.as_ref().is_some_and(|w| w.contains("2 places apart")), "from {order:?}: {said:?}");
        }
        let short = ([11.0, 15.5, 8.4], [13.0, 17.9, 8.41]);
        let across = ([11.0, 15.5, 8.433], [13.0, 18.5, 8.443]);
        assert_eq!(follow(18, &[short], &[[12.0, 17.0, 8.405]]), None);
        for taken in [[[12.0, 17.0, 8.405], [12.0, 17.0, 8.438]], [[12.0, 17.0, 8.438], [12.0, 17.0, 8.405]]] {
            let said = follow(18, &[short, across], &taken);
            assert!(said.as_ref().is_some_and(|w| w.contains("2 places apart")), "from {taken:?}: {said:?}");
        }
    }

    #[test]
    fn cells_apart_are_one_piece_through_a_cell_that_shares_nodes_with_both() {
        let row: Vec<Classified> = sorted((8..11).map(|x| cell([x, 8, 8], 1, ALL)).collect());
        let Numbering { cell_nodes, hang, .. } = number(&row, DIMS, MAX_DEPTH);
        assert_eq!(held_apart(&[0, 2], &cell_nodes, &hang), 2);
        assert_eq!(held_apart_through(&[0, 2], &[1], &cell_nodes, &hang), 1);
        assert_eq!(held_apart_through(&[0, 2], &[], &cell_nodes, &hang), 2);
        assert_eq!(held_apart_through(&[0], &[1, 2], &cell_nodes, &hang), 1);
    }

    #[test]
    fn a_sliver_a_cell_took_is_sorted_by_what_it_touches() {
        let kept = fork(18);
        let tie = [cell([12, 17, 8], 1, foil()), cell([12, 16, 8], 1, foil())];
        assert!(sort(&kept, &tie[1..], &tie[..1]).is_some_and(|w| w.contains("2 places apart")));
        assert!(sort(&kept, &[], &tie).is_some_and(|w| w.contains("2 places apart")));
        assert_eq!(sort(&kept, &[], &tie[..1]), None);
        let skin: Vec<Classified> = (8..16).map(|x| cell([x, 19, 8], 1, bits(|p| p[1] == 0))).collect();
        assert_eq!(sort(&kept, &[], &skin), None);
    }

    #[test]
    fn slivers_no_kept_cell_holds_are_sorted_on_the_grid() {
        let face: Vec<Classified> = (0..8).map(|x| cell([8 * x, 0, 0], 8, ALL)).collect();
        let off = bits(|p| p[1] == 2);
        let run = |n: i64, y: i64| -> Vec<Classified> { (1..=n).map(|x| cell([8 * x, y, 0], 8, off)).collect() };
        assert!(sort(&face, &run(6, 8), &[]).is_some_and(|w| w.contains("more than a tip's")));
        assert_eq!(sort(&face, &run(2, 8), &[]), None);
        assert!(sort(&face, &run(1, 24), &[]).is_some_and(|w| w.contains("joins no material")));
        let broken: Vec<Classified> = (0..48i64).filter(|&i| i % 8 != 4).map(|i| cell([8 + i, 8, 0], 1, off)).collect();
        assert!(sort(&face, &broken, &[]).is_some_and(|w| w.contains("more than a tip's")));
        let mid = bits(|p| (p[1] == 1 || p[1] == 2) && p[2] == 0);
        assert!(sort(&fork(17), &[cell([12, 16, 8], 1, mid)], &[]).is_some_and(|w| w.contains("2 places apart")));
        let mid_run = [cell([12, 16, 8], 1, bits(|p| p[1] >= 1 && p[2] == 0)), cell([12, 17, 8], 1, bits(|p| p[1] <= 2 && p[2] == 0))];
        assert!(sort(&fork(18), &mid_run, &[]).is_some_and(|w| w.contains("2 places apart")));
    }

    #[test]
    fn laminate_in_one_piece_is_not_vetoed_by_third_material_in_sibling_piece() {
        use ink_core::graph::{BinOp, Graph, Var};
        use std::sync::Arc;
        let shape = part(&[([0.0, 0.0, 0.0], [1.0, 0.2, 1.0]), ([0.0, 0.8, 0.0], [1.0, 1.0, 1.0])]);
        let mut g = Graph::new();
        let (x, y) = (g.var(Var::X), g.var(Var::Y));
        let c05 = g.constant(0.5);
        let c055 = g.constant(0.55);
        let k1 = g.constant(1.0);
        let k100 = g.constant(100.0);
        let k20 = g.constant(20.0);
        let cond_x = g.bin(BinOp::Sub, x, c055);
        let piece1_k = g.select(cond_x, k1, k100);
        let cond_y = g.bin(BinOp::Sub, y, c05);
        let k_root = g.select(cond_y, piece1_k, k20);
        let coef = Arc::new(Tape::new(&g, k_root));
        let setup = heat(shape.clone(), coef, None, [1.0; 3], vec![]);
        let ctx = Ctx::new(0.0, vec![]);
        let st = Study::new(&setup, &ctx).expect("study");
        let idx = std::array::from_fn(|a| ((0.5 - st.lo[a]) / st.h).floor() as i64);
        let ctr = [0.5, 0.5, 0.5];
        let (pts, occ, material) = st.sampled(&shape, ctr, 1.0);
        let mut pieces = st.pieces_of(&shape, idx, 0, [0; 3], 1.0, &pts, &occ, material);
        assert_eq!(pieces.len(), 2, "expected 2 disconnected pieces in the same cut cell");
        laminates(&st, &mut pieces);
        let p1 = pieces.iter().find(|c| c.mask & 1 == 1).expect("piece 1");
        let p2 = pieces.iter().find(|c| c.mask & 1 == 0).expect("piece 2");
        let lam = p1.lam.as_ref().expect("piece 1 laminate vetoed by sibling piece's 3rd material");
        assert!((lam.n[0].abs() - 1.0).abs() < 1e-9, "normal: {:?}", lam.n);
        assert!(p2.lam.is_none(), "single-material sibling piece should not form a laminate");
    }

    #[test]
    fn a_sliver_on_one_cell_touching_another_only_at_an_edge_is_not_kept() {
        let n = 1i64 << MAX_DEPTH;
        let sliver = cell([n, n, 0], n, bits(|p| p[2] == K - 1));
        let above = cell([n, n, n], n, ALL);
        let diagonal = cell([0, 0, 0], n, bits(|p| p[2] < K - 1));
        assert!(face_to_face(&sliver, &above) && !face_to_face(&sliver, &diagonal));
        assert!(touching(&sliver, &above) && touching(&sliver, &diagonal) && !touching(&above, &diagonal));
        let kept = sorted(vec![above.clone(), diagonal]);
        assert_eq!(bridges(&kept, std::slice::from_ref(&sliver), DIMS), vec![0]);
        assert!(bridges(&[above], &[sliver], DIMS).is_empty());
    }

    #[test]
    fn a_sliver_near_a_fix_touching_its_material_only_at_an_edge_is_not_kept() {
        let (setup, ctx) = on_cells(true);
        let st = Study::new(&setup, &ctx).expect("study");
        let (n, at) = (1i64 << MAX_DEPTH, lattice_of(&st));
        let mut sliver = cell(at([1.5, 1.5, 0.5]), n, bits(|p| p[2] == K - 1 && p[0] == 0 && p[1] == 0));
        sliver.moments = Some(std::array::from_fn(|i| match i {
            0 => 1e-3,
            1 | 3 => -0.75e-3,
            9 => 0.75e-3,
            _ => 0.0,
        }));
        let above = Classified { coef: 2.0, ..cell(at([1.5, 1.5, 1.5]), n, ALL) };
        let diagonal = Classified { frac: 0.9, ..cell(at([0.5, 0.5, 0.5]), n, bits(|p| p[2] < K - 1)) };
        assert!(face_to_face(&sliver, &above) && !face_to_face(&sliver, &diagonal) && touch(sliver.mask, diagonal.mask, [-1, -1, 0]));
        assert!(touching(&sliver, &above) && touching(&sliver, &diagonal) && !touching(&above, &diagonal));
        let mut classified = vec![above, diagonal];
        classified.sort_by_key(|c| st.order(c));
        let slivers = absorb_slivers(&st, &mut classified, vec![sliver.clone()]);
        assert!(slivers.left.iter().any(|c| key(c) == key(&sliver)), "kept: {:?}", classified.iter().map(|c| c.idx).collect::<Vec<_>>());
        assert_eq!(classified.len(), 2);
    }

    fn heat(shape: std::sync::Arc<Tape>, coef: std::sync::Arc<Tape>, coef_const: Option<f64>, hi: V3, fixes: Vec<crate::Fix>) -> crate::Setup {
        crate::Setup {
            physics: crate::Physics::Heat,
            shape,
            coef,
            coef_const,
            nu: None,
            strength: None,
            density: None,
            body: None,
            fixes,
            loads: vec![],
            lo: [0.0; 3],
            hi,
            h: 1.0,
            pressure_grid: 1.0,
            tol: 1e-9,
            support_margin: 0.0,
            modes: 0,
            transient: None,
            split_as: None,
            both_ways: false,
        }
    }

    fn on_cells(fixed: bool) -> (crate::Setup, Ctx) {
        use crate::{Fix, Held};
        use ink_core::graph::{Graph, Var};
        let mut g = Graph::new();
        let x = g.var(Var::X);
        let wall = g.constant(1.5);
        let fix = g.sub(x, wall);
        let fixes = if fixed {
            vec![Fix {
                boundary: Boundary::Support,
                name: "wall".into(),
                region: RegionSel::Field(std::sync::Arc::new(Tape::new(&g, fix))),
                dofs: [true, false, false],
                value: [Held::Number(0.0), Held::Number(0.0), Held::Number(0.0)],
                film: None,
                normal: false,
                free: vec![],
                rigid: false,
            }]
        } else {
            vec![]
        };
        let setup = heat(part(&[([0.0; 3], [8.0, 4.0, 2.0])]), std::sync::Arc::new(Tape::new(&g, wall)), Some(1.0), [8.0, 4.0, 2.0], fixes);
        (setup, Ctx::new(0.0, vec![]))
    }

    fn lattice_of<'a>(st: &'a Study<'a>) -> impl Fn(V3) -> [i64; 3] + 'a {
        move |c| std::array::from_fn(|a| ((c[a] - st.grid.origin[a]) / st.h).floor() as i64 * (1i64 << MAX_DEPTH))
    }

    fn at_centroid(c: V3) -> [f64; 27] {
        std::array::from_fn(|i| match i {
            0 => 1e-3,
            1 => 1e-3 * c[0],
            3 => 1e-3 * c[1],
            9 => 1e-3 * c[2],
            _ => 0.0,
        })
    }

    #[test]
    fn a_coat_beside_its_material_across_an_edge_alone_leaves_it_unresolved() {
        for fixed in [false, true] {
            let (setup, ctx) = on_cells(fixed);
            let st = Study::new(&setup, &ctx).expect("study");
            let (n, at) = (1i64 << MAX_DEPTH, lattice_of(&st));
            let mut coat = cell(at([1.5, 1.5, 0.5]), n, bits(|p| p[0] == 0 && p[1] == 0));
            coat.moments = Some(at_centroid([-0.875, -0.875, 0.0]));
            let bulk = Classified { coef: 100.0, ..cell(at([1.5, 0.5, 0.5]), n, ALL) };
            let own = cell(at([0.5, 0.5, 0.5]), n, ALL);
            assert!(face_to_face(&coat, &bulk) && touching(&coat, &bulk) && !face_to_face(&coat, &own) && touch(coat.mask, own.mask, [-1, -1, 0]));
            let mut classified = vec![bulk, own];
            classified.sort_by_key(|c| st.order(c));
            let slivers = absorb_slivers(&st, &mut classified, vec![coat.clone()]);
            assert_eq!(slivers.taken.contains_key(&key(&coat)), !fixed, "fixed {fixed}");
            assert_eq!(slivers.unalike.len(), 1, "fixed {fixed}: its material said held");
        }
    }

    #[test]
    fn a_sliver_held_through_one_left_as_a_bridge_is_left() {
        let (setup, ctx) = on_cells(true);
        let st = Study::new(&setup, &ctx).expect("study");
        let (n, at) = (1i64 << MAX_DEPTH, lattice_of(&st));
        let (r0, r1) = (cell(at([1.5, 2.5, 0.5]), n, ALL), cell(at([1.5, 0.5, 0.5]), n, ALL));
        let mut s1 = Classified { coef: 2.0, ..cell(at([1.5, 1.5, 0.5]), n, bits(|p| p[0] == K - 1)) };
        s1.moments = Some(at_centroid([0.875, 0.0, 0.0]));
        let mut s2 = cell(at([2.5, 1.5, 0.5]), n, bits(|p| p[0] == 0 && p[1] == 0));
        s2.moments = Some(at_centroid([-0.875, -0.875, 0.0]));
        assert!(face_to_face(&s1, &s2) && touching(&s1, &s2) && !face_to_face(&s2, &r1) && touch(s2.mask, r1.mask, [-1, -1, 0]));
        let mut classified = vec![r0, r1];
        classified.sort_by_key(|c| st.order(c));
        let slivers = absorb_slivers(&st, &mut classified, vec![s1.clone(), s2.clone()]);
        assert_eq!(classified.len(), 2, "kept: {:?}", classified.iter().map(|c| c.idx).collect::<Vec<_>>());
        assert!([&s1, &s2].iter().all(|s| slivers.left.iter().any(|c| key(c) == key(s))), "left: {:?}", slivers.left.iter().map(|c| c.idx).collect::<Vec<_>>());
    }

    #[test]
    fn a_sliver_kept_holding_two_materials_leaves_them_unresolved() {
        for mean_is_the_bars in [false, true] {
            assert_eq!(flank_left(mean_is_the_bars), Some(3), "{mean_is_the_bars}");
        }
    }

    fn flank_left(mean_is_the_bars: bool) -> Option<usize> {
        use ink_core::graph::{Graph, Var};
        let shape = part(&[([0.0, 0.0, 0.0], [2.0, 2.02, 3.0])]);
        let mut g = Graph::new();
        let (x, y) = (g.var(Var::X), g.var(Var::Y));
        let (one, c055, half) = (g.constant(1.0), g.constant(0.55), g.constant(0.5));
        let (k1, k100, k199) = (g.constant(1.0), g.constant(100.0), g.constant(199.0));
        let flank = if mean_is_the_bars {
            let (first, second) = (g.sub(x, half), g.sub(x, one));
            let beyond = g.select(second, k199, k100);
            g.select(first, k1, beyond)
        } else {
            let across = g.sub(x, c055);
            g.select(across, k1, k100)
        };
        let two = g.add(one, one);
        let up = g.sub(y, two);
        let k = g.select(up, k100, flank);
        let setup = heat(shape.clone(), std::sync::Arc::new(Tape::new(&g, k)), None, [2.0, 3.0, 3.0], vec![]);
        let ctx = Ctx::new(0.0, vec![]);
        let st = Study::new(&setup, &ctx).expect("study");
        let idx = |c: V3| -> [i64; 3] { std::array::from_fn(|a| ((c[a] - st.lo[a]) / st.h).floor() as i64) };
        let mut cur = Vec::new();
        for (gx, gz) in [0.5, 1.5].into_iter().flat_map(|x| [0.5, 1.5, 2.5].map(|z| (x, z))) {
            for gy in [0.5, 1.5] {
                cur.push(Classified { idx: idx([gx, gy, gz]), coef: 100.0, nu: 0.0, ..cell([0; 3], 1i64 << MAX_DEPTH, ALL) });
            }
            let (pts, occ, material) = st.sampled(&shape, [gx, 2.5, gz], 1.0);
            cur.extend(st.pieces_of(&shape, idx([gx, 2.5, gz]), 0, [0; 3], 1.0, &pts, &occ, material));
        }
        cur.sort_by_key(|c| st.order(c));
        let cells = settle(&st, cur, false, true, &[]).expect("settled");
        let first = cells.classified.iter().find(|c| c.idx == idx([0.5, 2.5, 1.5])).expect("the flank's first cell kept");
        assert!(first.frac < MIN_FRACTION && first.lam.is_none(), "{}", first.frac);
        cells.unresolved.material_left.map(|(n, _)| n)
    }

    #[test]
    fn surface_cell_prefers_inward_cell_and_sliver_on_grid_plane() {
        struct Stub {
            idx: [i64; 3],
            level: u8,
            sub: [u16; 3],
            mask: u64,
        }
        impl Placed for Stub {
            fn idx(&self) -> [i64; 3] {
                self.idx
            }
            fn level(&self) -> u8 {
                self.level
            }
            fn sub(&self) -> [u16; 3] {
                self.sub
            }
            fn mask(&self) -> u64 {
                self.mask
            }
        }
        let (grid, _) = crate::octree::root_for([0.0, 0.0, 0.0], [2.0, 2.0, 2.0], 1.0, 1);
        let cells_a = vec![Stub { idx: [0, 0, 0], level: 1, sub: [1, 0, 0], mask: ALL }, Stub { idx: [1, 0, 0], level: 0, sub: [0, 0, 0], mask: ALL }];
        let at_a = |i: [i64; 3]| match i {
            [0, 0, 0] => 0..1,
            [1, 0, 0] => 1..2,
            _ => 0..0,
        };
        let (ci, xi) = Slivers::default().surface_cell(&cells_a, &at_a, &grid, 1, [1.0, 0.25, 0.25], [1.0, 0.0, 0.0], None).expect("must hit inward refined cell");
        assert_eq!(ci, 0, "must prefer inward refined cell over unrelated outward coarse cell");
        assert!((xi[0] - 1.0).abs() < 1e-12, "expected xi[0] == +1.0 on inward cell's +x wall, got {xi:?}");

        let cells_b = vec![Stub { idx: [-1, 0, 0], level: 0, sub: [0, 0, 0], mask: ALL }, Stub { idx: [1, 0, 0], level: 0, sub: [0, 0, 0], mask: ALL }];
        let at_b = |i: [i64; 3]| match i {
            [-1, 0, 0] => 0..1,
            [1, 0, 0] => 1..2,
            _ => 0..0,
        };
        let mut slivers_b = Slivers::default();
        slivers_b.taken.insert(([0, 0, 0], 0, [0, 0, 0]), (([-1, 0, 0], 0, [0, 0, 0]), [1, 0, 0]));
        let (ci, xi) = slivers_b.surface_cell(&cells_b, &at_b, &grid, 0, [1.0, 0.5, 0.5], [1.0, 0.0, 0.0], None).expect("must hit inward sliver's host");
        assert_eq!(ci, 0, "must route to inward absorbed sliver's host rather than unrelated outward cell");
        assert!((xi[0] - 3.0).abs() < 1e-12, "expected carried xi[0] == 3.0 in host [-1,0,0], got {xi:?}");

        // At x = 1e8, h = 2^-12, a naive `p - 1e-6 * h * n` rounds back to `p`.
        let h_fine = 2.0f64.powi(-12);
        let x0 = 1e8;
        let grid_far = Grid::new([x0 - 2.0 * h_fine, 0.0, 0.0], h_fine);
        let cells_c = vec![Stub { idx: [0, 0, 0], level: 0, sub: [0, 0, 0], mask: ALL }, Stub { idx: [2, 0, 0], level: 0, sub: [0, 0, 0], mask: ALL }];
        let at_c = |i: [i64; 3]| match i {
            [0, 0, 0] => 0..1,
            [2, 0, 0] => 1..2,
            _ => 0..0,
        };
        let mut slivers_c = Slivers::default();
        slivers_c.taken.insert(([1, 0, 0], 0, [0, 0, 0]), (([0, 0, 0], 0, [0, 0, 0]), [-1, 0, 0]));
        let (ci, xi) = slivers_c
            .surface_cell(&cells_c, &at_c, &grid_far, 0, [x0, 0.5 * h_fine, 0.5 * h_fine], [1.0, 0.0, 0.0], None)
            .expect("must hit inward absorbed sliver at large coordinate");
        assert_eq!(ci, 0, "at x=1e8, h=2^-12 must route to inward absorbed sliver's host rather than outward cell");
        assert!((xi[0] - 3.0).abs() < 1e-6, "expected carried xi[0] == 3.0 in host [0,0,0], got {xi:?}");

        let cells_d = vec![Stub { idx: [0, 0, 0], level: 0, sub: [0, 0, 0], mask: ALL }, Stub { idx: [0, 1, 0], level: 0, sub: [0, 0, 0], mask: ALL }];
        let at_d = |i: [i64; 3]| match i {
            [0, 0, 0] => 0..1,
            [0, 1, 0] => 1..2,
            _ => 0..0,
        };
        for t in [1e-8, 4e-7] {
            let (ci, xi) = Slivers::default().surface_cell(&cells_d, &at_d, &grid, 0, [0.5, 1.0 + t, 0.5], [0.0, 1.0, 0.0], None).expect("the sliver's face");
            assert_eq!(ci, 1, "a face {t} mm above the plane must be its kept sliver's");
            assert!((xi[1] + 1.0 - 2.0 * t).abs() < 1e-12, "{xi:?}");
            for x0 in [1e6, 1e8] {
                let far = Grid::new([x0, 0.0, 0.0], 1.0);
                let (ci, xi) = Slivers::default().surface_cell(&cells_d, &at_d, &far, 0, [x0 + 0.5, 1.0 + t, 0.5], [0.0, 1.0, 0.0], None).expect("the sliver's face");
                assert_eq!(ci, 1, "a face {t} mm above the plane at x {x0} must be its kept sliver's");
                assert!((xi[1] + 1.0 - 2.0 * t).abs() < 1e-12, "{xi:?}");
            }
        }
        let (ci, xi) = Slivers::default().surface_cell(&cells_d, &at_d, &grid, 0, [0.5, 1.0, 0.5], [0.0, 1.0, 0.0], None).expect("the bulk's face");
        assert_eq!(ci, 0, "a face on the plane must be the cell's beneath it");
        assert!((xi[1] - 1.0).abs() < 1e-12, "{xi:?}");
        let far_oblique = Grid::new([1e8, -1e8, 0.0], 1.0);
        let n_oblique = [std::f64::consts::FRAC_1_SQRT_2, std::f64::consts::FRAC_1_SQRT_2, 0.0];
        let y_plane: f64 = -1e8 + 1.0;
        for y in [y_plane + 4e-7, y_plane.next_up().next_up(), y_plane.next_up()] {
            let (ci, _) = Slivers::default().surface_cell(&cells_d, &at_d, &far_oblique, 0, [1e8 + 0.5, y, 0.5], n_oblique, None).expect("oblique sliver face at (1e8, -1e8)");
            assert_eq!(ci, 1, "oblique face at y = {y} above plane at (1e8, -1e8) must stay in kept sliver");
        }
        let (ci, _) = Slivers::default().surface_cell(&cells_d, &at_d, &far_oblique, 0, [1e8 + 0.5, y_plane, 0.5], n_oblique, None).expect("oblique bulk face at (1e8, -1e8)");
        assert_eq!(ci, 0, "oblique face on plane at (1e8, -1e8) must route to bulk cell");
        let grid_07 = Grid::new([0.0; 3], 0.7);
        let cells_07 = vec![Stub { idx: [4, 0, 0], level: 0, sub: [0, 0, 0], mask: ALL }, Stub { idx: [5, 0, 0], level: 0, sub: [0, 0, 0], mask: ALL }];
        let at_07 = |i: [i64; 3]| match i {
            [4, 0, 0] => 0..1,
            [5, 0, 0] => 1..2,
            _ => 0..0,
        };
        let (ci, _) = Slivers::default().surface_cell(&cells_07, &at_07, &grid_07, 0, [3.5, 0.35, 0.35], [1.0, 0.0, 0.0], None).expect("inward cell on h = 0.7 plane");
        assert_eq!(ci, 0, "face at x = 3.5 on h = 0.7 grid must route to inward cell 4, not outward cell 5");

        let cells_tan = vec![Stub { idx: [0, 0, 0], level: 0, sub: [0, 0, 0], mask: ALL }, Stub { idx: [0, 1, 0], level: 1, sub: [0, 0, 0], mask: ALL }];
        let at_tan = |i: [i64; 3]| match i {
            [0, 0, 0] => 0..1,
            [0, 1, 0] => 1..2,
            _ => 0..0,
        };
        let (ci, _) = Slivers::default()
            .surface_cell(&cells_tan, &at_tan, &far_oblique, 1, [1e8 + 0.25, y_plane + 4e-7, 0.5], [0.0, 1.0, 0.0], None)
            .expect("tangential sub-cell boundary sliver");
        assert_eq!(ci, 1, "tangential sub-cell boundary must find lower-z kept sliver");

        let cells_cross_grid = vec![Stub { idx: [0, 0, 0], level: 1, sub: [1, 1, 0], mask: ALL }, Stub { idx: [1, 0, 0], level: 0, sub: [0, 0, 0], mask: ALL }];
        let at_cross_grid = |i: [i64; 3]| match i {
            [0, 0, 0] => 0..1,
            [1, 0, 0] => 1..2,
            _ => 0..0,
        };
        let (ci, _) = Slivers::default()
            .surface_cell(&cells_cross_grid, &at_cross_grid, &grid, 1, [1.0, 0.75, 0.25], [0.0, 1.0, 0.0], None)
            .expect("valid coarse cell on grid-cell boundary");
        assert_eq!(ci, 1, "tangential fallback must not cross grid-cell boundary to displace valid coarse cell");

        let cells_empty_primary = vec![Stub { idx: [2, 0, 0], level: 1, sub: [1, 0, 0], mask: ALL }];
        let at_empty_primary = |i: [i64; 3]| if i == [2, 0, 0] { 0..1 } else { 0..0 };
        assert!(
            Slivers::default().surface_cell(&cells_empty_primary, &at_empty_primary, &grid_07, 1, [3.0 * 0.7, 0.2, 0.2], [0.0, 1.0, 0.0], None).is_none(),
            "tangential boundary on empty grid cell 3 must not cross into grid cell 2"
        );

        let grid_far_07 = Grid::new([1e8, 0.0, 0.0], 0.7);
        let cells_outward_far = vec![Stub { idx: [1, 0, 0], level: 0, sub: [0, 0, 0], mask: ALL }];
        let at_outward_far = |i: [i64; 3]| if i == [1, 0, 0] { 0..1 } else { 0..0 };
        assert!(
            Slivers::default().surface_cell(&cells_outward_far, &at_outward_far, &grid_far_07, 0, [1e8 + 0.7, 0.35, 0.35], [1.0, 0.0, 0.0], None).is_none(),
            "raw-p fallback must reject outward cell on lower x face at 1e8, h=0.7"
        );

        let cells_only_child = vec![Stub { idx: [0, 0, 0], level: 1, sub: [1, 0, 0], mask: ALL }];
        let at_only_child = |i: [i64; 3]| if i == [0, 0, 0] { 0..1 } else { 0..0 };
        let (ci, _) = Slivers::default()
            .surface_cell(&cells_only_child, &at_only_child, &grid, 1, [0.65, 0.6, 0.25], [0.6, 0.8, 0.0], None)
            .expect("step_inward probe landing on x = 0.5 must hit kept child [1, 0, 0]");
        assert_eq!(ci, 0);
        let (ci, _) = Slivers::default()
            .surface_cell(&cells_only_child, &at_only_child, &grid, 1, [0.5000004, 0.50000015, 0.25], [0.8, 0.6, 0.0], None)
            .expect("eps probe landing on x = 0.5 must hit kept child [1, 0, 0]");
        assert_eq!(ci, 0);

        let grid_far_fine = Grid::new([1e8, 0.0, 0.0], h_fine);
        let n_steep = [1e-5, (1.0 - 1e-10f64).sqrt(), 0.0];
        for y in [0.75 * h_fine, 1.25 * h_fine] {
            assert!(
                Slivers::default().surface_cell(&cells_outward_far, &at_outward_far, &grid_far_fine, 0, [1e8 + h_fine, y, 0.5 * h_fine], n_steep, None).is_none(),
                "probe rounding back to wall at y = {y} must not select outward cell [1, 0, 0]"
            );
        }

        let cells_mixed_level = vec![Stub { idx: [0, 0, 0], level: 2, sub: [1, 0, 0], mask: ALL }, Stub { idx: [0, 0, 0], level: 1, sub: [1, 0, 0], mask: ALL }];
        let at_mixed_level = |i: [i64; 3]| if i == [0, 0, 0] { 0..2 } else { 0..0 };
        let (ci, _) = Slivers::default()
            .surface_cell(&cells_mixed_level, &at_mixed_level, &grid, 2, [0.5, 0.125, 0.125], [0.0, 1.0, 0.0], None)
            .expect("valid coarser child on internal sub-cell plane");
        assert_eq!(ci, 1, "tangential fallback must not displace valid coarser child on primary side");

        let bit = |ix: usize, iy: usize, iz: usize| 1u64 << (ix + 4 * (iy + 4 * iz));
        let mut mask_in = 0u64;
        for iz in 1..4 {
            for iy in 1..4 {
                mask_in |= bit(0, iy, iz) | bit(1, iy, iz);
            }
        }
        let mut mask_far = 0u64;
        for iz in 0..4 {
            for iy in 0..4 {
                mask_far |= bit(3, iy, iz);
            }
        }
        let cells_mp = vec![Stub { idx: [0; 3], level: 0, sub: [0; 3], mask: mask_far }, Stub { idx: [0; 3], level: 0, sub: [0; 3], mask: mask_in }];
        let at_mp = |i: [i64; 3]| if i == [0; 3] { 0..2 } else { 0..0 };
        let (ci, _) = Slivers::default().surface_cell(&cells_mp, &at_mp, &grid, 0, [0.5, 0.375, 0.375], [1.0, 0.0, 0.0], None).expect("inward piece");
        assert_eq!(ci, 1, "multi-piece tie at sample midline must route to inward piece along -n");

        let cells_mp_far = vec![Stub { idx: [0; 3], level: 1, sub: [1, 0, 0], mask: mask_far }, Stub { idx: [0; 3], level: 1, sub: [1, 0, 0], mask: mask_in }];
        let mid = place(&grid_far_07, &cells_mp_far[0]).0;
        let (ci, _) = Slivers::default().surface_cell(&cells_mp_far, &at_mp, &grid_far_07, 1, mid, [1.0, 0.0, 0.0], None).expect("inward piece at 1e8 child midpoint");
        assert_eq!(ci, 1, "multi-piece tie at 1e8 h=0.7 child midpoint must route to inward piece");

        let mut mask_col0 = 0u64;
        let mut mask_col2 = 0u64;
        for iz in 0..4 {
            for iy in 0..4 {
                mask_col0 |= bit(0, iy, iz);
                mask_col2 |= bit(2, iy, iz);
            }
        }
        let cells_mp2 = vec![Stub { idx: [0; 3], level: 0, sub: [0; 3], mask: mask_col0 }, Stub { idx: [0; 3], level: 0, sub: [0; 3], mask: mask_col2 }];
        for x in [0.50000025, 0.5f64.next_up()] {
            let (ci, _) = Slivers::default().surface_cell(&cells_mp2, &at_mp, &grid, 0, [x, 0.375, 0.375], [1.0, 0.0, 0.0], None).expect("unambiguous column-2 piece");
            assert_eq!(ci, 1, "strictly interior x = {x} must stay in column 2 rather than tying with column 0");
        }
    }
}
