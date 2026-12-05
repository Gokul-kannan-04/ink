//! Load vector: body force, pressures and region loads, less what material a fix holds still carries.

use crate::cells::{K, SimCell, cell_box, masked, place, touching};
use crate::element::shape_n;
use crate::eval::{eval_interval, eval_points};
use crate::occupancy::{at_xi, occupied, occupied_spread};
use crate::report::{Actor, Footprint, Gather, HeldIssue, Incomplete, NamedMessage, PRESSURE_COVERAGE_LIMIT, Subject};
use crate::surface::{
    CUT_DEPTH, Facet, ON_SURFACE, RIM, SHARE_READ, Strip, carrier, clip_facets, face_strips, facet_cut_tape, half_spaces, integrate_pressure, rim_pieces, six_points, split_by_hold,
};
use crate::system::{System, cells_at};
use crate::tape::Tape;
use crate::{Boundary, Fix, Load, RegionSel};
use ink_core::{V3, eval, interval, v3};
use rayon::prelude::*;
use std::sync::Arc;

use super::assemble::{Mesh, Model};
use super::holds::{FixMask, Landing, Surfaces};
use super::study::Study;
use super::{SolveError, torque_turn};

#[derive(Clone)]
pub(super) struct Loads {
    pub(super) applied: Vec<(String, [f64; 3])>,
    pub(super) applied_moments: Vec<[f64; 3]>,
    pub(super) held_load: Vec<[f64; 3]>,
    pub(super) held_moment: Vec<[f64; 3]>,
    /// Time-varying loads: (load index, node spread per unit total, each fix's share).
    pub(super) timed: Vec<(usize, Vec<f64>, Vec<f64>)>,
    /// Per load, (cell, share of it) wherever it lands.
    pub(super) landed: Vec<Vec<(usize, f64)>>,
    /// Pressure force no cell took: (load index, lost, all).
    pub(super) pressure_lost: Vec<(usize, f64, f64)>,
    pub(super) pressure_error: Vec<Option<f64>>,
    pub(super) footprints: Vec<Option<Footprint>>,
}

impl Model<'_> {
    pub(super) fn cells_at(&self, cells: &[SimCell], idx: [i64; 3]) -> std::ops::Range<usize> {
        cells_at(cells, &self.mesh.cell_at, self.st.dims, idx)
    }

    /// Load on material a fully fixed fix holds is that fix's reaction, not the nodes' (left on them it pushed the free
    /// field into the held, on every grid alike). Returns (fix, xi, weight) of each held piece of cell `c` on axis `d`.
    pub(super) fn held_still(&self, c: &SimCell, i: usize, d: usize, region: Option<&RegionSel>, weight: Option<&Tape>) -> Vec<(usize, V3, f64)> {
        let Study { s, ctx, ref grid, .. } = *self.st;
        let (tables, classified_of) = (&self.holds.tables, &self.mesh.classified_of);
        let Some(t) = tables.get(&classified_of[i]) else { return Vec::new() };
        let still = |mask: FixMask| (0..t.fixes.len()).find(|&b| mask >> b & 1 == 1 && s.fixes[t.fixes[b]].dofs[d] && s.fixes[t.fixes[b]].free.is_empty()).map(|b| t.fixes[b]);
        let on: Vec<(usize, &(FixMask, V3, f64, V3))> = t.held.iter().filter_map(|x| still(x.0).map(|fi| (fi, x))).collect();
        if on.is_empty() {
            return Vec::new();
        }
        // Region and weight are read per sample as `sample_cell` reads them, so the held share cancels exactly.
        let (ctr, size) = place(grid, c);
        let sample_of = |v: f64| ((v + 1.0) * 0.5 * K as f64).floor().clamp(0.0, K as f64 - 1.0);
        let sample = |xi: V3| -> V3 { xi.map(|v| -1.0 + (2.0 * sample_of(v) + 1.0) / K as f64) };
        let mut xi: Vec<V3> = on.iter().map(|x| x.1.1).collect();
        let centres: Vec<V3> = xi.iter().map(|&x| sample(x)).collect();
        let pts: Vec<V3> = centres.iter().map(|&x| at_xi(ctr, size, x)).collect();
        let mut w: Vec<f64> = on.iter().map(|x| x.1.2).collect();
        if let Some(r) = region {
            let material: Vec<(f64, V3)> =
                if c.frac < 1.0 { occupied(c.tape.as_deref().unwrap_or(&s.shape), ctx, &pts, &centres, size) } else { centres.iter().map(|&x| (1.0, x)).collect() };
            let whole = (size / K as f64).powi(3);
            for (k, (o, off)) in r.occupied(ctx, &pts, size).into_iter().enumerate() {
                let ((m, base), held) = (material[k], w[k] / (material[k].0 * whole));
                if o <= 0.0 || o >= 1.0 || held >= 1.0 - 1e-9 || m <= 0.0 {
                    w[k] *= o;
                    xi[k] = std::array::from_fn(|a| xi[k][a] + off[a]);
                    continue;
                }
                // Region and fix as slabs of the sample: same side, the lesser; facing, their overlap past the whole;
                // crossing, the product (the product everywhere gave a held band heat it never reached).
                let mine: V3 = std::array::from_fn(|a| xi[k][a] - base[a]);
                let (lo, s_held) = (v3::dot(off, off).sqrt(), (1.0 - held) / K as f64);
                let align = if lo > 0.0 && s_held > 0.0 { v3::dot(mine, off) / (lo * s_held) } else { 0.0 };
                let (share, to) = if align > 0.5 {
                    if held <= o { (held, mine) } else { (o, off) }
                } else if align < -0.5 {
                    ((held + o - 1.0).max(0.0), v3::add(mine, off))
                } else {
                    (held * o, v3::add(mine, off))
                };
                w[k] *= share / held;
                xi[k] = v3::add(base, to);
            }
        }
        if let Some(g) = weight {
            // Borrow across the whole piece as `sample_cell` does, so add and subtract read the same density.
            let at = if c.frac < 1.0 {
                let t = c.tape.as_deref().unwrap_or(&s.shape);
                let xis = &self.st.xis;
                let all_pts: Vec<V3> = xis.iter().map(|&x| at_xi(ctr, size, x)).collect();
                let all = self.st.material_pts(t, size, &all_pts, xis, &occupied_spread(t, ctx, &all_pts, xis, size), Some(c.mask));
                let index = |x: V3| {
                    let j = x.map(|v| sample_of(v) as usize);
                    j[0] + K * (j[1] + K * j[2])
                };
                centres.iter().zip(&pts).map(|(&x, &p)| all[index(x)].unwrap_or(p)).collect()
            } else {
                pts.clone()
            };
            let mut v = Vec::new();
            eval_points(g, ctx, &at, &mut v);
            w.iter_mut().zip(v).for_each(|(w, g)| *w *= g);
        }
        on.iter().zip(xi).zip(w).filter(|x| x.1 != 0.0).map(|(((fi, _), xi), w)| (*fi, xi, w)).collect()
    }

    /// int N_i over the cell's material (and slivers it took) in `region`, weighed by `weight`, and its measure.
    pub(super) fn sample_cell(&self, c: &SimCell, region: Option<&RegionSel>, weight: Option<&Tape>) -> ([f64; 8], f64) {
        let Study { s, ctx, ref grid, ref xis, ref full_xi, .. } = *self.st;
        let taken_by = &self.cells.slivers.taken_by;
        let (mut nodal, mut total) = ([0.0; 8], 0.0);
        let mut sample = |ctr, size, xs: &[V3], tape: Option<&Tape>, mask, from: Option<[i64; 3]>| {
            let pts: Vec<V3> = xs.iter().map(|&xi| at_xi(ctr, size, xi)).collect();
            let (wt, mut at, wpts): (Vec<f64>, Vec<V3>, Vec<V3>) = match tape {
                Some(t) => {
                    let occ = occupied_spread(t, ctx, &pts, xs, size);
                    let wpts = if weight.is_some() {
                        self.st.material_pts(t, size, &pts, xs, &occ, Some(mask)).into_iter().zip(&pts).map(|(q, &p)| q.unwrap_or(p)).collect()
                    } else {
                        Vec::new()
                    };
                    (occ.iter().map(|o| o.0).collect(), occ.iter().map(|o| o.1).collect(), wpts)
                }
                None => (vec![1.0; pts.len()], xs.to_vec(), pts.clone()),
            };
            let mut wt = masked(wt, mask);
            if let Some(r) = region {
                for ((w, a), (o, off)) in wt.iter_mut().zip(&mut at).zip(r.occupied(ctx, &pts, size)) {
                    *w *= o;
                    *a = std::array::from_fn(|k| a[k] + off[k]);
                }
            }
            if let Some(g) = weight {
                let mut v = Vec::new();
                eval_points(g, ctx, &wpts, &mut v);
                wt.iter_mut().zip(v).for_each(|(w, g)| *w *= g);
            }
            let dv = size * size * size / pts.len() as f64;
            for (xi, w) in at.into_iter().zip(wt).filter(|(_, w)| *w != 0.0) {
                total += w * dv;
                let xi = from.map_or(xi, |from| std::array::from_fn(|a| xi[a] + 2.0 * from[a] as f64));
                for (k, n) in nodal.iter_mut().enumerate() {
                    *n += w * dv * shape_n(k, xi);
                }
            }
        };
        let xs = if c.frac < 1.0 || region.is_some() { xis } else { full_xi };
        let (ctr, size) = place(grid, c);
        sample(ctr, size, xs, (c.frac < 1.0).then(|| c.tape.as_deref().unwrap_or(&s.shape)), c.mask, None);
        for (sl, from) in taken_by.get(&(c.idx, c.level, c.sub)).into_iter().flatten() {
            let (ctr, size) = place(grid, sl);
            sample(ctr, size, xis, Some(sl.tape.as_deref().unwrap_or(&s.shape)), sl.mask, Some(*from));
        }
        (nodal, total)
    }
}

pub(super) fn add_axis_moment(ndof: usize, m: &mut [f64; 3], p: V3, d: usize, val: f64) {
    if ndof == 3 {
        let mut fv = [0.0; 3];
        fv[d] = val;
        let c = v3::cross(p, fv);
        for k in 0..3 {
            m[k] += c[k];
        }
    }
}

pub(super) fn holds_still(fx: &Fix) -> bool {
    fx.free.is_empty() && fx.film.is_none() && !fx.normal && !matches!(fx.boundary, Boundary::Mirror { .. })
}

pub(super) fn loads(model: &Model, sys: &mut System, f: &mut [f64], surf: &mut Surfaces, incomplete: &mut Vec<Incomplete>, dropped: (usize, f64)) -> Result<Loads, SolveError> {
    let s = model.st.s;
    let mut out = Loads {
        applied: Vec::new(),
        applied_moments: Vec::new(),
        held_load: vec![[0.0; 3]; s.fixes.len()],
        held_moment: vec![[0.0; 3]; s.fixes.len()],
        timed: Vec::new(),
        landed: vec![Vec::new(); s.loads.len()],
        pressure_lost: Vec::new(),
        pressure_error: Vec::new(),
        footprints: Vec::new(),
    };
    if let Some((rho, g)) = &s.body {
        body_load(model, sys, f, &mut out, rho, g);
    }
    out.pressure_error = vec![None; out.applied.len() + s.loads.len()];
    for (li, l) in s.loads.iter().enumerate() {
        match &l.pressure {
            Some(pt) => pressure_load(model, sys, f, surf, incomplete, &mut out, li, l, pt)?,
            None => region_load(model, sys, f, &mut out, li, l, dropped)?,
        }
    }
    if !out.timed.is_empty() && s.transient.is_none() {
        return Err("loads that depend on t need a (transient ...) study".into());
    }
    Ok(out)
}

fn body_load(model: &Model, sys: &System, f: &mut [f64], out: &mut Loads, rho: &Arc<Tape>, g: &[f64; 3]) {
    let Model { st, cells, mesh, .. } = *model;
    let final_pos = &mesh.final_pos;
    let Study { s, ctx, ndof, ref grid, ref xis, .. } = *st;
    let slivers_left = &cells.slivers.left;
    let Loads { ref mut applied, ref mut applied_moments, ref mut held_load, ref mut held_moment, ref mut footprints, .. } = *out;
    let parts: Vec<([f64; 8], f64)> = sys.cells.par_iter().map(|c| model.sample_cell(c, None, Some(rho))).collect();
    let mut total = [0.0; 3];
    let mut total_m = [0.0; 3];
    let mut footprint = Gather::new();
    footprint.volume = mesh.volume;
    for (c, (nodal, _)) in sys.cells.iter().zip(&parts) {
        let (ctr, size) = place(grid, c);
        footprint.cell(ctr, size);
        for k in 0..8 {
            let p = final_pos[c.nodes[k] as usize];
            footprint.weigh(p, nodal[k]);
            for d in 0..ndof {
                let v = nodal[k] * g[d];
                f[c.nodes[k] as usize * ndof + d] += v;
                total[d] += v;
                add_axis_moment(ndof, &mut total_m, p, d, v);
            }
        }
    }
    applied.push(("body".to_string(), total));
    applied_moments.push(total_m);
    footprints.push(footprint.footprint((s.lo, s.hi)));
    for (i, c) in sys.cells.iter().enumerate() {
        let (ctr, size) = place(grid, c);
        for d in (0..ndof).filter(|&d| g[d] != 0.0) {
            for (fi, xi, w) in model.held_still(c, i, d, None, Some(rho)) {
                for k in 0..8 {
                    f[c.nodes[k] as usize * ndof + d] -= g[d] * w * shape_n(k, xi);
                }
                held_load[fi][d] += g[d] * w;
                add_axis_moment(ndof, &mut held_moment[fi], at_xi(ctr, size, xi), d, g[d] * w);
            }
        }
    }
    // A still-dropped sliver has no cell: what a fix holds of it is that fix's reaction and counts in the body's weight.
    let mut dropped_weight = [0.0; 3];
    let mut dropped_moment = [0.0; 3];
    for sl in slivers_left {
        let (ctr, size) = place(grid, sl);
        let pts: Vec<V3> = xis.iter().map(|&xi| at_xi(ctr, size, xi)).collect();
        let tape = sl.tape.as_deref().unwrap_or(&s.shape);
        let occ = occupied_spread(tape, ctx, &pts, xis, size);
        // Weight at each sample's material centroid, not its centre (a thin lip's moment read 1.5e-5 over).
        let at: Vec<V3> = occ.iter().map(|o| at_xi(ctr, size, o.1)).collect();
        let mut left: Vec<[f64; 3]> = masked(occ.iter().map(|o| o.0).collect(), sl.mask).into_iter().map(|o| [o; 3]).collect();
        let mut density = Vec::new();
        let solid: Vec<V3> = st.material_pts(tape, size, &pts, xis, &occ, Some(sl.mask)).into_iter().zip(&pts).map(|(q, &p)| q.unwrap_or(p)).collect();
        eval_points(rho, ctx, &solid, &mut density);
        let dv = size * size * size / pts.len() as f64;
        let mut hang = |fi: usize, k: usize, d: usize, share: f64, held_load: &mut Vec<[f64; 3]>, held_moment: &mut Vec<[f64; 3]>| {
            let w = g[d] * share * density[k] * dv;
            held_load[fi][d] += w;
            dropped_weight[d] += w;
            add_axis_moment(ndof, &mut held_moment[fi], at[k], d, w);
            add_axis_moment(ndof, &mut dropped_moment, at[k], d, w);
        };
        let of: Vec<usize> = (0..pts.len()).filter(|&k| left[k][0] > 0.0).collect();
        let (solid_probes, spans) = lip_solid_probes(st, tape, size, &pts, &occ, &at, &of);
        for (fi, fx) in s.fixes.iter().enumerate().filter(|(_, fx)| !solid_probes.is_empty() && holds_still(fx)) {
            let hit = fx.region.contains_points(ctx, &solid_probes);
            for &(k, start, count) in &spans {
                if count == 0 {
                    continue;
                }
                let share = hit[start..start + count].iter().filter(|&&b| b).count() as f64 / count as f64;
                if share <= 0.0 {
                    continue;
                }
                for d in (0..ndof).filter(|&d| fx.dofs[d]) {
                    let held = left[k][d] * share.min(1.0);
                    if held <= 0.0 {
                        continue;
                    }
                    left[k][d] -= held;
                    if g[d] != 0.0 {
                        hang(fi, k, d, held, held_load, held_moment);
                    }
                }
            }
        }
        // The free rest of a lip past holds that wholly hold every cell it touches (`absorb_slivers`) hangs on the nearest.
        if !(0..pts.len()).any(|k| (0..ndof).any(|d| g[d] != 0.0 && left[k][d] > 0.0)) {
            continue;
        }
        let holder = |i: usize| {
            let (ctr, size) = place(grid, &cells.classified[i]);
            let b = cell_box(ctr, size * (1.0 - 1e-9));
            s.fixes
                .iter()
                .position(|fx| holds_still(fx) && (0..ndof).all(|d| fx.dofs[d]) && matches!(&fx.region, RegionSel::Field(rt) if eval_interval(rt, ctx, b, None).hi <= 0.0))
        };
        let held_by: Option<Vec<(V3, usize)>> = (-1..=1i64)
            .flat_map(|z| (-1..=1i64).flat_map(move |y| (-1..=1i64).map(move |x| [x, y, z])))
            .flat_map(|o| cells.classified_at(st, std::array::from_fn(|a| sl.idx[a] + o[a])))
            .filter(|&i| touching(sl, &cells.classified[i]))
            .map(|i| holder(i).map(|fi| (place(grid, &cells.classified[i]).0, fi)))
            .collect();
        let Some(held_by) = held_by.filter(|h| !h.is_empty()) else {
            continue;
        };
        for k in 0..pts.len() {
            let near = |c: &&(V3, usize)| v3::norm(v3::sub(c.0, at[k]));
            let fi = held_by.iter().min_by(|a, b| near(a).total_cmp(&near(b))).expect("a hold").1;
            for d in (0..ndof).filter(|&d| g[d] != 0.0 && left[k][d] > 0.0) {
                hang(fi, k, d, left[k][d], held_load, held_moment);
            }
        }
    }
    if let Some(body) = applied.last_mut() {
        body.1.iter_mut().zip(dropped_weight).for_each(|(t, w)| *t += w);
    }
    if let Some(body_m) = applied_moments.last_mut() {
        body_m.iter_mut().zip(dropped_moment).for_each(|(t, w)| *t += w);
    }
}

#[allow(clippy::too_many_arguments)]
fn pressure_load(
    model: &Model,
    sys: &System,
    f: &mut [f64],
    surf: &mut Surfaces,
    incomplete: &mut Vec<Incomplete>,
    out: &mut Loads,
    li: usize,
    l: &Load,
    pt: &Arc<Tape>,
) -> Result<(), SolveError> {
    let Model { st, cells, holds, mesh, .. } = *model;
    let Study { s, ctx, ndof, h, ref grid, .. } = *st;
    let Mesh { ref final_pos, ref held_geometry, ref classified_of, .. } = *mesh;
    let slivers = &cells.slivers;
    let Loads {
        ref mut applied,
        ref mut applied_moments,
        ref mut held_load,
        ref mut held_moment,
        ref mut landed,
        ref mut pressure_lost,
        ref mut pressure_error,
        ref mut footprints,
        ..
    } = *out;
    // Every sample's load must land: load missing unevenly bends thin shells.
    let exact_surface = surf.pressure.is_some();
    let (pts, samples) = surf.sampled(st, exact_surface);
    let domain = std::array::from_fn(|a| interval::I::new(s.lo[a], s.hi[a]));
    let clipped = match &l.region {
        RegionSel::Field(t) if exact_surface => {
            let mid = std::array::from_fn(|a| domain[a].lo + 0.5 * (domain[a].hi - domain[a].lo));
            let bounds = domain.map(|r| interval::I::new(r.lo - h, r.hi + h));
            half_spaces(t, ctx, mid, bounds).map(|planes| clip_facets(pts, mid, &planes, 1e-9 * h))
        }
        _ => None,
    };
    let (pts, mut inside) = match clipped.as_deref() {
        Some(facets) => (facets, facets.iter().map(|f| (1.0, f.at)).collect()),
        None => (pts, l.region.on_surface(ctx, pts, samples, h)),
    };
    // A facet across a rim (samples' normals turned past RIM) is no surface plane: press its pieces projected onto
    // the surface (`rim_pieces`); its own share and normal put the pressure half across the rim and short.
    let (rims, strips) = if exact_surface {
        (vec![None; pts.len()], vec![Vec::new(); pts.len()])
    } else {
        let normals: Vec<Option<V3>> = crate::eval::eval_grads(&s.shape, ctx, samples).iter().map(|g| v3::direction([g[1], g[2], g[3]])).collect();
        let rims: Vec<_> = (0..pts.len())
            .into_par_iter()
            .map(|i| {
                let n = &normals[4 * i..4 * i + 4];
                let turned = n.iter().flatten().any(|a| n.iter().flatten().any(|b| v3::dot(*a, *b) < RIM));
                turned.then(|| rim_pieces(&pts[i], &s.shape, ctx, &l.region, h))
            })
            .collect();
        for (k, pieces) in rims.iter().enumerate() {
            if let Some(pieces) = pieces {
                let held: f64 = pieces.iter().map(|p| p.1).sum();
                inside[k] = if held > 0.0 { (held / pts[k].area, std::array::from_fn(|a| pieces.iter().map(|p| p.0[a] * p.1).sum::<f64>() / held)) } else { (0.0, pts[k].at) };
            }
        }
        let whole: Vec<bool> = inside.iter().zip(&rims).map(|(x, r)| x.0 >= 1.0 && r.is_none()).collect();
        let mut strips = face_strips(pts, &whole, &s.shape, ctx, Some(&l.region), h);
        let part: Vec<bool> = inside.iter().zip(&rims).map(|(x, r)| x.0 > 0.0 && x.0 < 1.0 && r.is_none()).collect();
        if matches!(l.region, RegionSel::Field(_)) && part.contains(&true) {
            for (k, more) in face_strips(pts, &part, &s.shape, ctx, None, h).into_iter().enumerate().filter(|(k, _)| part[*k]) {
                strips[k] = more;
            }
        }
        (rims, strips)
    };
    if inside.iter().all(|x| x.0 <= 0.0) {
        return Err(SolveError::named(
            s,
            NamedMessage::with_subject(
                "load '",
                Subject::Load(li),
                "' (a pressure) touches none of the part's surface (its region and the shape's surface do not meet): give it a region \
                 that holds the faces it presses",
            ),
        ));
    }
    let pos: Vec<V3> = inside.iter().map(|x| x.1).collect();
    let pv = crate::eval::eval_points_par(pt, ctx, &pos);
    let mut total = [0.0; 3];
    let mut total_m = [0.0; 3];
    let finest = sys.cells.iter().map(|c| c.level).max().unwrap_or(0);
    let cells_at = |i: [i64; 3]| model.cells_at(&sys.cells, i);
    let land = Landing { slivers, cells: &sys.cells, at: &cells_at, grid, finest };
    let range = eval_interval(pt, ctx, domain, None);
    let mut worst = 0.0;
    let mut unresolved = None;
    let mut dropped_lip_load: Option<(usize, V3, f64)> = None;
    // Area excess is only possible from sampling the mask where some loaded facet isn't proved inside the region.
    let exact_mask = match &l.region {
        RegionSel::Field(t) if exact_surface => Some(t),
        _ => None,
    };
    let mut sampled_mask = exact_mask.is_none();
    let holder = |p: V3| -> [Option<usize>; 3] {
        let mut by = [None; 3];
        for (fi, fx) in s.fixes.iter().enumerate().filter(|(_, fx)| holds_still(fx)) {
            if (0..ndof.min(3)).all(|d| by[d].is_some() || !fx.dofs[d]) {
                continue;
            }
            let RegionSel::Field(rt) = &fx.region else { continue };
            if eval::eval_point(rt, ctx, p) <= 0.0 {
                for d in 0..ndof.min(3) {
                    if by[d].is_none() && fx.dofs[d] {
                        by[d] = Some(fi);
                    }
                }
            }
        }
        by
    };
    let mut force_samples = Vec::new();
    let (mut meant, mut lost, mut covered) = (0.0, 0.0, Vec::new());
    let mut footprint = Gather::new();
    for (i, (fc, (&(reg, q), pr))) in pts.iter().zip(inside.iter().zip(&pv)).enumerate() {
        let (nrm, w) = (fc.normal, fc.area);
        if reg <= 0.0 {
            continue;
        }
        // Bound the pressure over the facet's box, so a narrow ridge between samples still counts.
        let bounds = || {
            std::array::from_fn(|a| {
                let xs = fc.corners.map(|p| p[a]);
                interval::I::new(xs.into_iter().fold(q[a], f64::min), xs.into_iter().fold(q[a], f64::max))
            })
        };
        if !sampled_mask {
            sampled_mask = exact_mask.is_some_and(|mask| eval_interval(mask, ctx, bounds(), None).hi > 0.0);
        }
        let variation = if range.lo != range.hi {
            let p = eval_interval(pt, ctx, bounds(), None);
            (p.hi - pr).abs().max((p.lo - pr).abs()) * w * reg
        } else {
            0.0
        };
        if *pr != 0.0 && st.cut_face(fc).is_some() {
            return Err(SolveError::invalid_mirror_named(
                s,
                NamedMessage::with_subject(
                    "pressure '",
                    Subject::Load(li),
                    "' loads a symmetry cut that is internal to the reflected part. Select only the exposed faces or model the whole part",
                ),
            ));
        }
        if *pr == 0.0 && variation > 0.0 && st.cut_face(fc).is_some() {
            return Err(SolveError::named(
                s,
                NamedMessage::with_subject("cannot establish zero pressure '", Subject::Load(li), "' on an internal mirror face. Select only the exposed faces or refine (res r)"),
            ));
        }
        // Facets are split at cell planes, where shape functions kink. Regions are asked at points carried onto
        // the surface: a facet beside an edge lies a little inside, out of a region drawn a hair from the face.
        let carry = carrier(fc, &s.shape, ctx, h);
        let carried = |x: V3| if exact_surface { x } else { carry(x) };
        // A facet the region ends within is cut along the region's zero; where cut and share disagree past
        // SHARE_READ (a region narrower than the cut resolves), the share is kept.
        let (pieces, edge): (Option<Vec<Facet>>, Vec<Strip>) = match &l.region {
            _ if rims[i].is_some() => (None, Vec::new()),
            _ if reg >= 1.0 => (Some(land.in_cells(fc, fc.normal)), strips[i].clone()),
            RegionSel::Field(rt) => {
                let on = |x: V3| eval::eval_point(rt, ctx, carried(x));
                let (mut within, mut without) = (Vec::new(), Vec::new());
                facet_cut_tape(fc, rt, ctx, &carried, CUT_DEPTH, &mut within, &mut without);
                let cut: f64 = within.iter().map(|p| p.area).sum();
                if (cut - w * reg).abs() <= SHARE_READ * w {
                    let (mut edge, mut off) = (Vec::new(), Vec::new());
                    strips[i].iter().for_each(|st| st.cut(&on, &mut edge, &mut off));
                    (Some(within.iter().flat_map(|p| land.in_cells(p, fc.normal)).collect()), edge)
                } else {
                    (None, Vec::new())
                }
            }
            RegionSel::Face { .. } => (None, Vec::new()),
        };
        // Pressure on material a fix holds still is that fix's reaction, tracked per axis so a clamp split over
        // several fixes holds every axis it names.
        let mut edge_by: Vec<(Strip, [Option<usize>; 3])> = edge.into_iter().map(|p| (p, [None; 3])).collect();
        let pieces: Option<Vec<(Facet, [Option<usize>; 3])>> = pieces.map(|pieces| {
            let mut cur: Vec<(Facet, [Option<usize>; 3])> = pieces.into_iter().map(|p| (p, [None; 3])).collect();
            for (fi, fx) in s.fixes.iter().enumerate().filter(|(_, fx)| holds_still(fx)) {
                let RegionSel::Field(rt) = &fx.region else { continue };
                let needs = |h: &[Option<usize>; 3]| (0..ndof.min(3)).any(|d| h[d].is_none() && fx.dofs[d]);
                if !cur.iter().any(|(_, h)| needs(h)) && !edge_by.iter().any(|(_, h)| needs(h)) {
                    continue;
                }
                if eval_interval(rt, ctx, fc.reach(), None).lo > 0.0 {
                    continue;
                }
                let on = |x: V3| eval::eval_point(rt, ctx, carried(x));
                let add = |h: [Option<usize>; 3]| std::array::from_fn(|d| h[d].or_else(|| (d < ndof && fx.dofs[d]).then_some(fi)));
                cur = split_by_hold(cur, needs, |_, h| add(h), |piece, within, without| facet_cut_tape(piece, rt, ctx, &carried, CUT_DEPTH, within, without));
                edge_by = split_by_hold(std::mem::take(&mut edge_by), needs, |_, h| add(h), |strip, within, without| strip.cut(&on, within, without));
            }
            cur
        });
        let area = w * reg;
        let sampled = pr.abs() * area;
        let tol = s.tol.min(1e-8);
        let mut error = variation;
        force_samples.clear();
        let mut held_by: Vec<[Option<usize>; 3]> = Vec::new();
        // A coverage cutoff is no response bound (a tiny ripple can flip a close claim): integrate a covered facet's
        // pressure to the solve tolerance, or leave its response unknown.
        if let Some(pieces) = &rims[i] {
            let at: Vec<V3> = pieces.iter().map(|p| p.0).collect();
            let pv = crate::eval::eval_points_par(pt, ctx, &at);
            force_samples.extend(pieces.iter().zip(pv).map(|(p, v)| (p.0, v, p.1)));
        } else if let Some(pieces) = &pieces {
            // The six-point rule is exact for a cell's shape function on a planar piece within it.
            let from = |piece: &(Facet, [Option<usize>; 3]), samples: &mut Vec<(V3, f64, f64)>, held_by: &mut Vec<[Option<usize>; 3]>, varying: bool| -> bool {
                let ok = if varying {
                    integrate_pressure(pt, ctx, &piece.0, tol * pr.abs(), error <= PRESSURE_COVERAGE_LIMIT * sampled, samples)
                } else {
                    samples.extend(six_points(&piece.0).map(|(at, weight)| (at, *pr, weight)));
                    true
                };
                held_by.resize(samples.len(), piece.1);
                ok
            };
            if error <= tol * sampled {
                for piece in pieces {
                    from(piece, &mut force_samples, &mut held_by, false);
                }
            } else if pieces.iter().all(|piece| from(piece, &mut force_samples, &mut held_by, true)) {
                error = tol * sampled;
            } else {
                force_samples.clear();
                held_by.clear();
                force_samples.push((q, *pr, area));
            }
        } else {
            force_samples.push((q, *pr, area));
        }
        let placed = held_by.len();
        held_by.extend(force_samples[placed..].iter().map(|x| holder(x.0)));
        // The facet's own samples fall back to the facet centre's cell; a rim's or strip's no cell takes is missed.
        let own = if rims[i].is_none() { force_samples.len() } else { 0 };
        if !edge_by.is_empty() {
            let at: Vec<V3> = edge_by.iter().map(|p| p.0.at()).collect();
            force_samples.extend(edge_by.iter().zip(&at).zip(crate::eval::eval_points_par(pt, ctx, &at)).map(|((p, at), v)| (*at, v, p.0.area())));
            held_by.extend(edge_by.iter().map(|p| p.1));
        }
        let mut missed = 0.0;
        // Press along the surface's normal on its own area, dA / (n_s . n_f); a facet chamfering a rim otherwise
        // loaded short and sideways (LE1 ~2%). Where the surface turns too far, the facet's normal is kept.
        let mut grads = if exact_surface { Vec::new() } else { crate::eval::eval_grads(&s.shape, ctx, &force_samples.iter().map(|x| x.0).collect::<Vec<_>>()) };
        // Beside a sharp edge the field's normal is the other face's: re-read it a little out along the facet's.
        let turned = |g: &[f64; 4]| !v3::direction([g[1], g[2], g[3]]).is_some_and(|n| v3::dot(n, fc.normal) > ON_SURFACE);
        for out in [0.005, 0.02, 0.08] {
            let again: Vec<usize> = (0..grads.len()).filter(|&k| turned(&grads[k])).collect();
            if again.is_empty() {
                break;
            }
            let read = crate::eval::eval_grads(&s.shape, ctx, &again.iter().map(|&k| v3::add(force_samples[k].0, v3::scale(fc.normal, out * fc.step))).collect::<Vec<_>>());
            for (&k, g) in again.iter().zip(&read) {
                if !turned(g) {
                    grads[k] = *g;
                }
            }
        }
        let mut on_cells = land.facet(fc, q);
        for (k, &(p, pressure, patch)) in force_samples.iter().enumerate() {
            let (nrm, patch) = match grads.get(k).and_then(|g| v3::direction([g[1], g[2], g[3]])) {
                Some(n) if v3::dot(n, nrm) > ON_SURFACE => (n, patch / v3::dot(n, nrm)),
                _ => (nrm, patch),
            };
            let force = pressure.abs() * patch;
            meant += force;
            if force == 0.0 {
                on_cells.area += patch;
                footprint.press(p, pressure, patch, force);
                continue;
            }
            let still = held_by.get(k).copied().unwrap_or([None; 3]);
            for d in 0..ndof.min(3) {
                if let Some(fi) = still[d] {
                    let component = -pressure * nrm[d] * patch;
                    held_load[fi][d] += component;
                    total[d] += component;
                    add_axis_moment(ndof, &mut held_moment[fi], p, d, component);
                    add_axis_moment(ndof, &mut total_m, p, d, component);
                }
            }
            if (0..ndof.min(3)).all(|d| still[d].is_some()) {
                on_cells.area += patch;
                footprint.press(p, pressure, patch, force);
                continue;
            }
            // At a corner the cells round, a point may land in none along the surface normal: `land` retries along the facet's.
            let Some((ci, xi)) = on_cells.land(p, nrm, patch, k < own) else {
                missed += force;
                continue;
            };
            footprint.press(p, pressure, patch, force);
            landed[li].push((ci, force));
            if dropped_lip_load.is_none()
                && s.modes == 0
                && let Some(g) = held_geometry[ci].as_deref()
            {
                let at = if k < own && pieces.is_some() { carried(p) } else { p };
                for d in (0..ndof.min(3)).filter(|&d| still[d].is_none() && nrm[d].abs() > 1e-6 && g.2[d] && g.1[d][0] == 0.0) {
                    if let Some(fi) = holds.held_free_at(st, classified_of[ci], d, at) {
                        dropped_lip_load = Some((fi, at, place(grid, &sys.cells[ci]).1));
                        break;
                    }
                }
            }
            let c = &sys.cells[ci];
            for d in (0..ndof.min(3)).filter(|&d| still[d].is_none()) {
                let component = -pressure * nrm[d] * patch;
                for k in 0..8 {
                    let v = shape_n(k, xi) * component;
                    f[c.nodes[k] as usize * ndof + d] += v;
                    add_axis_moment(ndof, &mut total_m, final_pos[c.nodes[k] as usize], d, v);
                }
                total[d] += component;
            }
        }
        lost += missed;
        covered.extend(on_cells.covered());
        let fraction = if error + missed == 0.0 {
            0.0
        } else if sampled > 0.0 {
            (error + missed) / sampled
        } else {
            f64::INFINITY
        };
        worst = f64::max(worst, fraction);
        if (missed > 0.0 || error > tol * sampled) && s.modes == 0 && unresolved.as_ref().is_none_or(|(old, _)| fraction > *old) {
            unresolved = Some((fraction, Incomplete::Pressure { applied: applied.len(), at: q, lost: missed, variation: error, meant: sampled }));
        }
    }
    pressure_error[applied.len()] = Some(worst);
    incomplete.extend(unresolved.map(|(_, why)| why));
    if let Some((fi, at, size)) = dropped_lip_load
        && !incomplete.iter().any(|e| matches!(e, Incomplete::Held(_)))
    {
        incomplete.push(Incomplete::Held(HeldIssue::AbsorbedActed {
            fix: fi,
            at: at.map(|v| (v * 1000.0).round() / 1000.0),
            by: Actor::Load { index: li, heat: false },
            refine: 0.5 * size,
        }));
    }
    if lost > 1e-3 * meant {
        pressure_lost.push((li, lost, meant));
    }
    let measure = surf.measure(st, &sys.cells, &l.name, "load", Subject::Load(li), &covered, &l.region);
    if !sampled_mask {
        measure.excess = 0.0;
    }
    measure.unused_pressure = s.modes > 0 || (range.lo == 0.0 && range.hi == 0.0);
    applied.push((l.name.clone(), total));
    applied_moments.push(total_m);
    footprints.push(footprint.footprint((s.lo, s.hi)));
    Ok(())
}

fn region_load(model: &Model, sys: &System, f: &mut [f64], out: &mut Loads, li: usize, l: &Load, (dropped_cells, dropped_volume): (usize, f64)) -> Result<(), SolveError> {
    let Model { st, cells, mesh, .. } = *model;
    let Mesh { ref final_pos, nn, .. } = *mesh;
    let taken_by = &cells.slivers.taken_by;
    let Study { s, ndof, h, ref grid, .. } = *st;
    let Loads { ref mut applied, ref mut applied_moments, ref mut held_load, ref mut held_moment, ref mut timed, ref mut landed, ref mut footprints, .. } = *out;
    let parts: Vec<Option<([f64; 8], f64)>> = sys
        .cells
        .par_iter()
        .map(|c| {
            let reached =
                st.region_overlaps(&l.region, c.idx) || taken_by.get(&(c.idx, c.level, c.sub)).is_some_and(|v| v.iter().any(|(sl, _)| st.region_overlaps(&l.region, sl.idx)));
            reached.then(|| model.sample_cell(c, Some(&l.region), None))
        })
        .collect();
    let vol: f64 = parts.iter().flatten().map(|p| p.1).sum();
    if vol <= 0.0 {
        if dropped_cells > 0 {
            return Err(SolveError::named(
                s,
                NamedMessage::with_subject(
                    "load '",
                    Subject::Load(li),
                    format!(
                        "' region holds no material joined to a support: {dropped_cells} cells ({dropped_volume:.4} mm3) joined to no fix were dropped as \
                         floating, and the load lies on none of the rest (a part parted from the one held: a pin in a clearance hole, a gap the \
                         cells part). Join it to the held part with material, or hold it"
                    ),
                ),
            ));
        }
        let near = parts.iter().flatten().count();
        if near > 0 {
            return Err(SolveError::named(
                s,
                NamedMessage::with_subject(
                    "load '",
                    Subject::Load(li),
                    format!(
                        "' region lies in {near} cells but on none of their samples ({K} a side, {} mm apart on cells of {h} mm): it is smaller \
                         than the cells can see where they fall. Refine (res r) until a sample lies in it, or give the region the size of what presses there",
                        h / K as f64
                    ),
                ),
            ));
        }
        return Err(SolveError::named(s, NamedMessage::with_subject("load '", Subject::Load(li), "' region contains no material")));
    }
    landed[li] = parts.iter().enumerate().filter_map(|(ci, p)| p.as_ref().map(|p| (ci, p.1))).filter(|p| p.1 > 0.0).collect();
    let mut footprint = Gather::new();
    for (c, p) in sys.cells.iter().zip(&parts) {
        let Some((nodal, v)) = p.as_ref().filter(|p| p.1 > 0.0) else { continue };
        let (ctr, size) = place(grid, c);
        footprint.cell(ctr, size);
        footprint.volume += v;
        for k in 0..8 {
            footprint.weigh(final_pos[c.nodes[k] as usize], nodal[k]);
        }
    }
    footprints.push(footprint.footprint((s.lo, s.hi)));
    if let Some(tq) = l.torque {
        let mut wn = vec![0.0; nn];
        for (c, p) in sys.cells.iter().zip(&parts) {
            let Some((nodal, _)) = p else { continue };
            for k in 0..8 {
                wn[c.nodes[k] as usize] += nodal[k];
            }
        }
        let nodes: Vec<(u32, f64)> = (0..nn as u32).map(|n| (n, wn[n as usize])).filter(|n| n.1 != 0.0).collect();
        let (centre, omega) = torque_turn(&nodes, |n| final_pos[n as usize], tq);
        let turn = |n: usize| v3::cross(omega, v3::sub(final_pos[n], centre));
        let mut total_m = [0.0; 3];
        for &(n, w) in &nodes {
            let (pos, fv) = (final_pos[n as usize], v3::scale(turn(n as usize), w));
            for d in 0..3 {
                f[n as usize * ndof + d] += fv[d];
                add_axis_moment(ndof, &mut total_m, pos, d, fv[d]);
            }
        }
        for (i, (c, p)) in sys.cells.iter().zip(&parts).enumerate() {
            if p.is_none() {
                continue;
            }
            for d in 0..3 {
                for (fi, xi, w) in model.held_still(c, i, d, Some(&l.region), None) {
                    for k in 0..8 {
                        let n = c.nodes[k] as usize;
                        let v = turn(n)[d] * w * shape_n(k, xi);
                        f[n * ndof + d] -= v;
                        held_load[fi][d] += v;
                        add_axis_moment(ndof, &mut held_moment[fi], final_pos[n], d, v);
                    }
                }
            }
        }
        applied.push((l.name.clone(), [0.0; 3]));
        applied_moments.push(total_m);
        return Ok(());
    }
    if l.total_t.is_some() {
        let mut unit = vec![0.0; nn];
        let mut held = vec![0.0; s.fixes.len()];
        for (i, (c, p)) in sys.cells.iter().zip(&parts).enumerate() {
            let Some((nodal, _)) = p else { continue };
            for k in 0..8 {
                unit[c.nodes[k] as usize] += nodal[k] / vol;
            }
            for (fi, xi, w) in model.held_still(c, i, 0, Some(&l.region), None) {
                for k in 0..8 {
                    unit[c.nodes[k] as usize] -= w / vol * shape_n(k, xi);
                }
                held[fi] += w / vol;
            }
        }
        sys.fold(&mut unit, 1);
        timed.push((li, unit, held));
        applied.push((l.name.clone(), [0.0; 3]));
        applied_moments.push([0.0; 3]);
        return Ok(());
    }
    let mut total_m = [0.0; 3];
    for (i, (c, p)) in sys.cells.iter().zip(&parts).enumerate() {
        let Some((nodal, _)) = p else { continue };
        let (ctr, size) = place(grid, c);
        for k in 0..8 {
            let pos = final_pos[c.nodes[k] as usize];
            for d in 0..ndof {
                let v = l.total[d] * nodal[k] / vol;
                f[c.nodes[k] as usize * ndof + d] += v;
                add_axis_moment(ndof, &mut total_m, pos, d, v);
            }
        }
        for d in (0..ndof).filter(|&d| l.total[d] != 0.0) {
            for (fi, xi, w) in model.held_still(c, i, d, Some(&l.region), None) {
                for k in 0..8 {
                    f[c.nodes[k] as usize * ndof + d] -= l.total[d] * w / vol * shape_n(k, xi);
                }
                held_load[fi][d] += l.total[d] * w / vol;
                add_axis_moment(ndof, &mut held_moment[fi], at_xi(ctr, size, xi), d, l.total[d] * w / vol);
            }
        }
    }
    applied.push((l.name.clone(), l.total));
    applied_moments.push(total_m);
    Ok(())
}

/// Probes strictly in solid (`tape <= 0`) over each sample's spread box, else its own solid point, so a hold
/// wholly in air takes none of a dropped lip's weight. Returns the probes and (sample, start, count) spans.
fn lip_solid_probes(st: &Study, tape: &Tape, size: f64, pts: &[V3], occ: &[(f64, V3, crate::occupancy::Cov)], at: &[V3], of: &[usize]) -> (Vec<V3>, Vec<(usize, usize, usize)>) {
    let reach: Vec<V3> = of.iter().map(|&k| std::array::from_fn(|a| (3.0 * occ[k].2[a].max(0.0)).sqrt() * 0.5 * size)).collect();
    let thirds: Vec<V3> = of
        .iter()
        .zip(&reach)
        .flat_map(|(&k, e)| {
            let c = at[k];
            (0..27).map(move |j| std::array::from_fn(|a| c[a] + ([j % 3, j / 3 % 3, j / 9][a] as f64 - 1.0) * 2.0 / 3.0 * e[a]))
        })
        .collect();
    let mut sv = Vec::new();
    eval_points(tape, st.ctx, &thirds, &mut sv);
    let own_solid = st.solid_sample_pts(tape, size, pts, occ);
    let mut solid_probes = Vec::with_capacity(thirds.len());
    let mut spans: Vec<(usize, usize, usize)> = Vec::with_capacity(of.len());
    for (m, &k) in of.iter().enumerate() {
        let start = solid_probes.len();
        for j in m * 27..(m + 1) * 27 {
            if sv[j] <= 0.0 {
                solid_probes.push(thirds[j]);
            }
        }
        if solid_probes.len() == start
            && let Some(p) = own_solid[k]
        {
            solid_probes.push(p);
        }
        spans.push((k, start, solid_probes.len() - start));
    }
    (solid_probes, spans)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::eval::Ctx;
    use crate::solve::study::Study;
    use crate::{Physics, Setup};
    use ink_core::graph::{Graph, Var};

    #[test]
    fn oblique_guide_in_air_takes_no_dropped_lip_weight() {
        // Solid x + y <= 0.12; the spread box reaches x + y ~ 0.145, so a guide over x + y >= 0.135 must hit no probe.
        let ctx = Ctx::new(0.0, Vec::new());
        let mut g = Graph::new();
        let [x, y] = [Var::X, Var::Y].map(|v| g.var(v));
        let sum = g.add(x, y);
        let c12 = g.constant(0.12);
        let solid = g.sub(sum, c12);
        let shape = Arc::new(Tape::new(&g, solid));
        let one_n = g.constant(1.0);
        let one = Arc::new(Tape::new(&g, one_n));

        let mut gg = Graph::new();
        let [gx, gy] = [Var::X, Var::Y].map(|v| gg.var(v));
        let gsum = gg.add(gx, gy);
        let c135 = gg.constant(0.135);
        let gdiff = gg.sub(c135, gsum);
        let guide = RegionSel::Field(Arc::new(Tape::new(&gg, gdiff)));

        let setup = Setup {
            physics: Physics::Heat,
            shape: shape.clone(),
            coef: one,
            coef_const: Some(1.0),
            nu: None,
            strength: None,
            body: None,
            fixes: Vec::new(),
            loads: Vec::new(),
            lo: [0.0; 3],
            hi: [4.0; 3],
            h: 4.0,
            pressure_grid: 4.0,
            tol: 1e-9,
            support_margin: 0.0,
            modes: 0,
            density: None,
            transient: None,
            split_as: None,
            both_ways: false,
        };
        let st = Study::new(&setup, &ctx).expect("study");
        let (ctr, size) = ([2.0; 3], 4.0);
        let pts: Vec<V3> = st.xis.iter().map(|&xi| at_xi(ctr, size, xi)).collect();
        let occ = occupied_spread(&shape, &ctx, &pts, &st.xis, size);
        let at: Vec<V3> = occ.iter().map(|o| at_xi(ctr, size, o.1)).collect();
        let of: Vec<usize> = (0..pts.len()).filter(|&k| occ[k].0 > 0.0).collect();
        assert!(!of.is_empty());
        let (probes, spans) = lip_solid_probes(&st, &shape, size, &pts, &occ, &at, &of);
        assert!(!probes.is_empty());
        let hit = guide.contains_points(&ctx, &probes);
        for &(_, start, count) in &spans {
            assert!(hit[start..start + count].iter().all(|&b| !b), "oblique air guide must not hit any solid lip probe");
        }
    }

    #[test]
    fn held_still_borrows_density_from_whole_piece_matching_sample_cell() {
        // Sample 0 (x = 0.5, air) must borrow solid sample 1's point across the piece: density 10 (solid), not 999 (air).
        let ctx = Ctx::new(0.0, Vec::new());
        let mut g = Graph::new();
        let x = g.var(Var::X);
        let c11 = g.constant(1.1);
        let shape_n = g.sub(c11, x);
        let shape = Arc::new(Tape::new(&g, shape_n));
        let past = g.sub(x, c11);
        let (air, solid) = (g.constant(999.0), g.constant(10.0));
        let rho_n = g.select(past, air, solid);
        let rho = Arc::new(Tape::new(&g, rho_n));
        let one_n = g.constant(1.0);
        let one = Arc::new(Tape::new(&g, one_n));

        let setup = Setup {
            physics: Physics::Heat,
            shape: shape.clone(),
            coef: one,
            coef_const: Some(1.0),
            nu: None,
            strength: None,
            body: None,
            fixes: Vec::new(),
            loads: Vec::new(),
            lo: [0.0; 3],
            hi: [4.0; 3],
            h: 4.0,
            pressure_grid: 4.0,
            tol: 1e-9,
            support_margin: 0.0,
            modes: 0,
            density: Some(rho.clone()),
            transient: None,
            split_as: None,
            both_ways: false,
        };
        let st = Study::new(&setup, &ctx).expect("study");
        let (ctr, size) = ([2.0; 3], 4.0);
        let all_pts: Vec<V3> = st.xis.iter().map(|&xi| at_xi(ctr, size, xi)).collect();
        let mut occ = occupied_spread(&shape, &ctx, &all_pts, &st.xis, size);
        occ[0] = (0.2, st.xis[0], [0.0; 6]);
        let whole = st.material_pts(&shape, size, &all_pts, &st.xis, &occ, Some(0b11));
        let held_only = st.material_pts(&shape, size, &[all_pts[0]], &[st.xis[0]], &[occ[0]], None);
        assert!(held_only[0].is_none(), "held-only search has no solid donor");
        assert!(whole[0].is_some(), "whole-piece search borrows free sample 1's solid point");
        let mut v_whole = Vec::new();
        eval_points(&rho, &ctx, &[whole[0].unwrap()], &mut v_whole);
        assert!((v_whole[0] - 10.0).abs() < 1e-12, "expected solid density 10, got {}", v_whole[0]);
    }
}
