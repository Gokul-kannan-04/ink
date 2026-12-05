//! Step 4: what each fix holds, cell by cell: a mirror's plane, a film's or face's
//! surface, a contact's normal, a field's region.

use crate::cells::{K, Placed, cell_box, lattice, place};
use crate::element::{full_moments, shape_n};
use crate::eval::{Ctx, eval_interval, eval_points};
use crate::hold;
use crate::occupancy::{
    Classified, Cov, Faces, at_xi, clipped_cov, occupied_centroid, occupied_parts_with_tangents, occupied_spread, planes_part, region_faces, sets_part, spread_moments,
    surface_normals, unit_normal, unit_plane,
};
use crate::octree::{Cell, Grid};
use crate::report::{NamedMessage, Subject, SurfaceMeasure, Warning};
use crate::surface::{
    CUT_DEPTH, Facet, ON_SURFACE, RIM, SHARE_READ, carrier, facet_cut_tape, facet_in_cells, facet_samples, lattice_surface, polyhedral_surface, region_facets, six_points,
    split_by_hold, split_cells, surface_measure,
};
use crate::tape::Tape;
use crate::{Boundary, Fix, RegionSel};
use ink_core::{V3, eval, interval, v3};
use rayon::prelude::*;

use super::settle::{Cells, Slivers};
use super::study::Study;
use super::{PENALTY, SolveError};

/// A fix's hold in one cell. Field regions hold by Nitsche on the held/free boundary (a
/// penalty over held samples read a cantilever 3.1% stiff); a mirror keeps a surface penalty.
pub(super) struct Clamp {
    pub(super) cell: usize,
    pub(super) fix: usize,
    pub(super) t: hold::Terms,
    /// Held volume (mm^3) and int N_i over it per held axis (first fix only): no mass there.
    pub(super) vol: f64,
    pub(super) hn: [[f64; 8]; 3],
    /// A fix holding this one's free motions on shared material.
    pub(super) other: Option<usize>,
    pub(super) whole: bool,
    /// The spring keeping held nodes from floating; it is no hold of the part (`mechanisms`).
    pub(super) spring: Option<(f64, [f64; 64])>,
}

pub(super) fn clamp(cell: usize, fix: usize, t: hold::Terms) -> Clamp {
    Clamp { cell, fix, t: t.tie(), vol: 0.0, hn: [[0.0; 8]; 3], other: None, whole: false, spring: None }
}

/// A fix's held material in one cell and the free material's boundary with it.
pub(super) struct HeldPart {
    pub(super) cell: usize,
    pub(super) fix: usize,
    pub(super) m: [f64; 64],
    pub(super) g: Vec<f64>,
    pub(super) vol: f64,
    pub(super) hn: [[f64; 8]; 3],
    pub(super) traces: Vec<hold::Trace>,
    /// Each trace's lender (usize::MAX: none).
    pub(super) lenders: Vec<usize>,
    /// Every material sample wholly held, decided by samples: moments less held parts left
    /// 0.07% of a cell at a bore, its unheld nodes thrown 0.4 mm.
    pub(super) whole: bool,
}

fn held_part(ne: usize, cell: usize, fix: usize, traces: Vec<hold::Trace>) -> HeldPart {
    HeldPart { cell, fix, m: [0.0; 64], g: vec![0.0; ne], vol: 0.0, hn: [[0.0; 8]; 3], traces, lenders: Vec::new(), whole: false }
}

/// Bit k: `CellHolds::fixes[k]`.
pub(super) type FixMask = u64;

const MAX_CELL_FIXES: usize = (FixMask::BITS - 1) as usize;

/// `field_holds` enumerates all `2^m` inside/outside subsets of a sample's crossings.
const MAX_SAMPLE_CROSSING: usize = 12;

/// A cell's material split once by every region reaching it, so material two fixes hold
/// counts once (per-fix splits read a re-held clamp 1.5% stiff).
pub(super) struct CellHolds {
    pub(super) fixes: Vec<usize>,
    /// Coefficient-weighted moments per region combination (0: free).
    pub(super) pieces: Vec<(FixMask, [f64; 27])>,
    /// Held samples: combination, xi, volume, point.
    pub(super) held: Vec<(FixMask, V3, f64, V3)>,
    /// A laminate's: each combination's volume and its material a's.
    pub(super) shares: Vec<(FixMask, f64, f64)>,
}

/// The part's surface, meshed once on demand, for surface integrals and stress reads.
pub(super) struct Surfaces {
    pub(super) split: Vec<([i64; 3], u8)>,
    /// The pressure loads' exact surface (lattice or polyhedral) and its points.
    pub(super) pressure: Option<(Vec<Facet>, Vec<V3>)>,
    pub(super) facets: Option<Vec<Facet>>,
    pub(super) samples: Option<Vec<V3>>,
    pub(super) measures: Vec<SurfaceMeasure>,
}

impl Surfaces {
    pub(super) fn new(st: &Study, cells: &Cells) -> Self {
        let Study { s, ctx, dims, .. } = *st;
        let pressure = s.loads.iter().any(|l| l.pressure.is_some()).then(|| lattice_surface(s, ctx).or_else(|| polyhedral_surface(s, ctx))).flatten().map(|facets| {
            let points = facet_samples(&facets);
            (facets, points)
        });
        Surfaces { split: split_cells(&cells.classified, dims), pressure, facets: None, samples: None, measures: Vec::new() }
    }

    pub(super) fn sampled(&mut self, st: &Study, exact_pressure: bool) -> (&[Facet], &[V3]) {
        if exact_pressure && let Some((facets, samples)) = &self.pressure {
            return (facets, samples);
        }
        let facets = self.facets.get_or_insert_with(|| st.whole_surface(&self.split));
        (facets, self.samples.get_or_insert_with(|| st.sample_faces(facets)))
    }

    pub(super) fn measure<T: Placed>(
        &mut self,
        st: &Study,
        cells: &[T],
        name: &str,
        kind: &str,
        subject: Subject,
        covered: &[(Facet, f64)],
        region: &RegionSel,
    ) -> &mut SurfaceMeasure {
        let Study { s, ctx, dims, ref grid, .. } = *st;
        let m = SurfaceMeasure::of(name, kind, Some(subject), covered, surface_measure(&s.shape, ctx, grid, dims, cells, &self.split, region, s.lo), grid);
        self.measures.push(m);
        self.measures.last_mut().expect("just pushed")
    }
}

#[derive(Default)]
pub(super) struct Holds {
    pub(super) clamps: Vec<Clamp>,
    /// (fix, cell, point)
    pub(super) film_points: Vec<(usize, usize, V3)>,
    /// Sorted by cell, then fix.
    pub(super) held_parts: Vec<HeldPart>,
    pub(super) field: Vec<usize>,
    /// Per fix, the axes whose free motions are shared across a mirror (bit per axis).
    pub(super) shared_free: Vec<u8>,
    pub(super) tables: std::collections::HashMap<usize, CellHolds>,
    pub(super) notes: Vec<Warning>,
}

fn contradiction(s: &crate::Setup, a: usize, b: Option<usize>, at: V3, x: f64, y: f64) -> SolveError {
    let tail = format!(
        "' hold the same material near {:?} mm on one axis at different values ({x} and {y}): they contradict each other; hold it by one, or give them the same value",
        at.map(|v| (v * 1000.0).round() / 1000.0)
    );
    let msg = match b {
        Some(b) => NamedMessage::with_two("fixes '", Subject::Fix(a), "' and '", Subject::Fix(b), tail),
        None => NamedMessage::with_subject("fixes '", Subject::Fix(a), format!("' and ''{tail}")),
    };
    SolveError::named(s, msg)
}

/// `fc`'s own face normal at `p`: `n_pt` only if it connects smoothly to the centroid's `n_q`
/// (keeps a coarse bore's radial normal, rejects a 60° wedge's adjacent face); else stepped off it.
fn contact_normal_at(shape: &Tape, ctx: &Ctx, p: V3, q: V3, n_pt: Option<V3>, n_q: Option<V3>, fc: &Facet, face_normal: Option<V3>) -> V3 {
    let face_ok = |n: V3| face_normal.is_none_or(|fnm| v3::dot(n, fnm) >= RIM);
    let nq_valid = n_q.filter(|&nq| face_ok(nq) && v3::dot(nq, fc.normal) > ON_SURFACE);
    let smooth_with = |p_at: V3, n: V3, nq: V3| -> bool {
        if v3::dot(n, nq) >= RIM {
            return true;
        }
        // Each 1/3 step turns < ~24.5°: a probe on a 60° crease's bisector cannot bridge faces,
        // while a curved bore (up to ~73° across a facet) passes.
        const SMOOTH_STEP: f64 = 0.91;
        let p1: V3 = std::array::from_fn(|k| (2.0 * p_at[k] + q[k]) / 3.0);
        let p2: V3 = std::array::from_fn(|k| (p_at[k] + 2.0 * q[k]) / 3.0);
        let gs = surface_normals(shape, ctx, &[p1, p2]);
        matches!(gs.as_slice(), [Some(n1), Some(n2)] if v3::dot(n, *n1) >= SMOOTH_STEP && v3::dot(*n1, *n2) >= SMOOTH_STEP && v3::dot(*n2, nq) >= SMOOTH_STEP)
    };
    let tight_ok = |p_at: V3, n: V3| {
        face_ok(n)
            && v3::dot(n, fc.normal) > ON_SURFACE
            && match nq_valid {
                Some(nq) => smooth_with(p_at, n, nq),
                None => v3::dot(n, fc.normal) >= RIM,
            }
    };
    if let Some(n) = n_pt
        && tight_ok(p, n)
    {
        return n;
    }
    let mut loose_hit: Option<V3> = None;
    if let Some(mut cur_n) = n_pt {
        let mut cur_p = p;
        let step = 0.25 * fc.step.max(1e-6);
        for _ in 0..2 {
            let candidates = [
                v3::sub(cur_p, v3::scale(cur_n, step)),
                v3::add(cur_p, v3::scale(cur_n, step)),
                v3::sub(cur_p, v3::scale(cur_n, 4.0 * step)),
                v3::add(cur_p, v3::scale(cur_n, 4.0 * step)),
            ];
            let gs = surface_normals(shape, ctx, &candidates);
            if let Some((_, Some(good))) = candidates.iter().zip(&gs).find(|&(&cp, g)| g.is_some_and(|g| tight_ok(cp, g))) {
                return *good;
            }
            if loose_hit.is_none() {
                loose_hit = gs.iter().flatten().copied().find(|&g| face_ok(g) && v3::dot(g, fc.normal) > ON_SURFACE);
            }
            if let Some((&cand_p, Some(g))) = candidates.iter().zip(&gs).find(|(_, g)| g.is_some_and(|g| v3::dot(g, cur_n).abs() < 0.9)) {
                cur_p = cand_p;
                cur_n = *g;
            } else {
                break;
            }
        }
    }
    if let Some(nq) = nq_valid {
        return nq;
    }
    if let Some(n) = n_pt
        && face_ok(n)
        && v3::dot(n, fc.normal) > ON_SURFACE
    {
        return n;
    }
    if let Some(g) = loose_hit {
        return g;
    }
    n_q.filter(|n| face_ok(*n) && (face_normal.is_some() || v3::dot(*n, fc.normal) > ON_SURFACE)).unwrap_or(fc.normal)
}

/// Where a surface integral's points land: the cell taking each along its normal, or over
/// an absorbed sliver, its facet centre's.
pub(super) struct Landing<'a, T> {
    pub(super) slivers: &'a Slivers,
    pub(super) cells: &'a [T],
    pub(super) at: &'a (dyn Fn([i64; 3]) -> std::ops::Range<usize> + Sync),
    pub(super) grid: &'a Grid,
    pub(super) finest: u8,
}

impl<T: Placed> Landing<'_, T> {
    pub(super) fn in_cells(&self, piece: &Facet, normal: V3) -> Vec<Facet> {
        let leaf = |p: V3| self.slivers.surface_cell(self.cells, self.at, self.grid, self.finest, p, normal, None).map(|(ci, _)| place(self.grid, &self.cells[ci]).1);
        facet_in_cells(piece, self.grid.origin, self.grid.h, &leaf)
    }

    pub(super) fn facet<'f>(&'f self, fc: &'f Facet, q: V3) -> Landed<'f, T> {
        Landed { on: self, fc, q, centre: None, area: 0.0 }
    }
}

/// A facet's points landing, and the area landed or otherwise taken.
pub(super) struct Landed<'f, T> {
    on: &'f Landing<'f, T>,
    fc: &'f Facet,
    q: V3,
    centre: Option<Option<(usize, V3, f64)>>,
    pub(super) area: f64,
}

impl<T: Placed> Landed<'_, T> {
    pub(super) fn cell(&mut self, p: V3, n: V3, centre: bool) -> Option<(usize, V3)> {
        let Landing { slivers, cells, at, grid, finest } = *self.on;
        slivers.surface_cell_or_centre(cells, at, grid, finest, p, n, self.fc.normal, self.q, centre, &mut self.centre)
    }

    pub(super) fn land(&mut self, p: V3, n: V3, weight: f64, centre: bool) -> Option<(usize, V3)> {
        let found = self.cell(p, n, centre);
        if found.is_some() {
            self.area += weight;
        }
        found
    }

    pub(super) fn covered(&self) -> Option<(Facet, f64)> {
        (self.area > 0.0).then_some((*self.fc, self.area / self.fc.area))
    }
}

/// Facet `fc` within its cells, cut along a field region's zero when partly in it (refined by
/// `region_facets` where the coarse cut misses a strip). `None` if the cut disagrees with `reg`.
fn region_pieces(st: &Study, land: &Landing<Classified>, fc: &Facet, reg: f64, region: &RegionSel, carried: &dyn Fn(V3) -> V3) -> Option<Vec<Facet>> {
    if reg >= 1.0 {
        return Some(land.in_cells(fc, fc.normal));
    }
    let RegionSel::Field(rt) = region else { return None };
    let agrees = |ps: &[Facet]| !ps.is_empty() && (ps.iter().map(|p| p.area).sum::<f64>() - fc.area * reg).abs() <= SHARE_READ * fc.area;
    let (mut within, mut without) = (Vec::new(), Vec::new());
    facet_cut_tape(fc, rt, st.ctx, carried, CUT_DEPTH, &mut within, &mut without);
    if !agrees(&within) {
        within = region_facets(rt, st.ctx, fc, carried, 1e-9 * st.h);
        if !agrees(&within) {
            return None;
        }
    }
    Some(within.iter().flat_map(|p| land.in_cells(p, fc.normal)).collect())
}

fn quadrature(pieces: Option<&[Facet]>, fc: &Facet, reg: f64, q: V3) -> Vec<(V3, f64)> {
    match pieces {
        Some(ps) => ps.iter().flat_map(six_points).collect(),
        None => vec![(q, fc.area * reg)],
    }
}

pub(super) fn hold_fixes(st: &Study, cells: &Cells, surf: &mut Surfaces) -> Result<Holds, SolveError> {
    let s = st.s;
    let mut out = Holds { shared_free: vec![0u8; s.fixes.len()], ..Default::default() };
    let classified_at = |idx: [i64; 3]| cells.classified_at(st, idx);
    let finest = cells.classified.iter().map(|c| c.level).max().unwrap_or(0);
    let land = Landing { slivers: &cells.slivers, cells: &cells.classified, at: &classified_at, grid: &st.grid, finest };
    for (fi, fx) in s.fixes.iter().enumerate() {
        match fx.boundary {
            Boundary::Mirror { axis, at } => mirror_fix(st, cells, fi, axis, at, &mut out)?,
            _ if fx.film.is_some() => film_fix(st, &land, surf, fi, &mut out)?,
            _ if (fx.normal && st.ndof == 3) || matches!(fx.region, RegionSel::Face { .. }) => surface_fix(st, &land, surf, fi, &mut out)?,
            _ => out.field.push(fi),
        }
    }
    out.tables = field_holds(st, cells, &out.field, &mut out.held_parts)?;
    out.held_parts.sort_by_key(|p| (p.cell, p.fix));
    Ok(out)
}

fn mirror_fix(st: &Study, cells: &Cells, fi: usize, axis: usize, at: f64, out: &mut Holds) -> Result<(), SolveError> {
    let Study { s, ctx, ndof, ne, ref grid, ref xis, .. } = *st;
    let classified = &cells.classified;
    let fx = &s.fixes[fi];
    // The other half is declared the reflection, loads included: material on one side only.
    let domain = std::array::from_fn(|a| interval::I::new(s.lo[a], s.hi[a]));
    let empty_side = |lower: bool| {
        let mut b = domain;
        if lower {
            b[axis].hi = at.min(b[axis].hi)
        } else {
            b[axis].lo = at.max(b[axis].lo)
        };
        b[axis].lo >= b[axis].hi || eval_interval(&s.shape, ctx, b, None).lo >= 0.0
    };
    let inward = match (empty_side(true), empty_side(false)) {
        (true, false) => 1.0,
        (false, true) => -1.0,
        _ => {
            return Err(SolveError::named(
                s,
                NamedMessage::with_subject(
                    "mirror '",
                    Subject::Fix(fi),
                    format!("' needs the entire part on one side of its cut at {at} mm. Cut the shape at the mirror or use a physical fix"),
                ),
            ));
        }
    };
    let found: Vec<Clamp> = classified
        .par_iter()
        .enumerate()
        .filter_map(|(ci, c)| {
            let (ctr, size) = place(grid, c);
            let t = 2.0 * (at - ctr[axis]) / size;
            if !(-1.0..=1.0).contains(&t) || t * inward >= 1.0 {
                return None;
            }
            let mut m = [0.0; 64];
            // A cut sample centred in air is held where its material is: read at centres, a
            // sliver on its own field was held nowhere.
            let solid = std::cell::OnceCell::new();
            let solid = |k: usize| {
                solid
                    .get_or_init(|| {
                        (c.frac < 1.0).then(|| {
                            let tape = c.tape.as_deref().unwrap_or(&s.shape);
                            let pts: Vec<V3> = xis.iter().map(|&xi| at_xi(ctr, size, xi)).collect();
                            st.solid_sample_pts(tape, size, &pts, &occupied_spread(tape, ctx, &pts, xis, size))
                        })
                    })
                    .as_ref()
                    .and_then(|q| q[k])
            };
            for (k, &xi) in xis.iter().enumerate() {
                let layer = (k / K.pow(axis as u32)) % K;
                let nearest = (((t + 1.0) * 0.5 * K as f64) as usize).min(K - 1);
                if layer != nearest || c.mask & (1 << k) == 0 {
                    continue;
                }
                let on_plane = |xi: V3| {
                    let mut trace = xi;
                    trace[axis] = t;
                    let mut inside = at_xi(ctr, size, trace);
                    inside[axis] = at + inward * 1e-8 * size;
                    (eval::eval_point(&s.shape, ctx, inside) < 0.0).then_some(trace)
                };
                let Some(trace) = on_plane(xi).or_else(|| solid(k).and_then(|q| on_plane(std::array::from_fn(|a| (q[a] - ctr[a]) * 2.0 / size)))) else {
                    continue;
                };
                let n: [f64; 8] = std::array::from_fn(|i| shape_n(i, trace));
                for i in 0..8 {
                    for j in 0..8 {
                        m[i * 8 + j] += size.powi(3) * n[i] * n[j] / (K * K) as f64;
                    }
                }
            }
            m.iter().any(|v| *v > 0.0).then(|| {
                // Scaled per held volume, so as stiff however little it holds: per volume, a
                // quarter Lame tube's mirror slid and grew 3% too far.
                let vol: f64 = m.iter().sum();
                Clamp { vol, ..clamp(ci, fi, hold::penalty(ndof, &fx.dofs, &m, &[0.0; 24][..ne], PENALTY * c.coef * size / vol)) }
            })
        })
        .collect();
    if found.is_empty() {
        return Err(SolveError::named(
            s,
            NamedMessage::with_subject("mirror '", Subject::Fix(fi), format!("' meets no material on its plane at {at} mm. Place it on the cut face or refine (res r)")),
        ));
    }
    // A support touching its reflection shares one amplitude; prove contact on the cut, since an
    // interval overlap alone admits a disjoint support with an independent copy.
    for (i, support) in s.fixes.iter().enumerate().filter(|(_, f)| !f.free.is_empty()) {
        let mut possible = false;
        let contact = found.iter().any(|cl| {
            let (ctr, size) = place(grid, &classified[cl.cell]);
            let mut trace = std::array::from_fn(|a| interval::I::new(ctr[a] - 0.5 * size, ctr[a] + 0.5 * size));
            trace[axis] = interval::I::point(at);
            if !support.region.touches_plane(ctx, trace) {
                return false;
            }
            possible = true;
            // Edges included: end plates and pins can be far thinner than a quadrature spacing.
            let (u, v) = ((axis + 1) % 3, (axis + 2) % 3);
            let offsets = [-0.5 + 1e-8, -0.25, 0.0, 0.25, 0.5 - 1e-8];
            let points: Vec<_> = offsets
                .iter()
                .flat_map(|du| {
                    offsets.iter().map(move |dv| {
                        let mut p = ctr;
                        p[axis] = at;
                        p[u] += du * size;
                        p[v] += dv * size;
                        p
                    })
                })
                .collect();
            support.region.holds_on_surface(ctx, &points, 0.0).into_iter().zip(points).any(|(inside, mut p)| {
                if !inside || eval::eval_point(&s.shape, ctx, p) > 0.0 {
                    return false;
                }
                p[axis] += inward * 1e-8 * size;
                eval::eval_point(&s.shape, ctx, p) < 0.0
            })
        });
        if !contact && possible {
            return Err(SolveError::named(
                s,
                NamedMessage::with_subject(
                    "cannot establish whether the free support '",
                    Subject::Fix(i),
                    "' meets the mirror. Refine (res r), model the whole part, or mark a physical roller (support)",
                ),
            ));
        }
        if contact {
            // Reflection preserves only in-plane slides and turns about the plane normal.
            if support.free.iter().any(|m| m.v[axis] != 0.0 || (0..3).any(|d| d != axis && m.omega[d] != 0.0)) {
                return Err(SolveError::invalid_mirror_named(
                    s,
                    NamedMessage::with_subject(
                        "fix '",
                        Subject::Fix(i),
                        "' has a free motion on a support that may touch the mirror plane and changes under reflection. Model the whole part, or mark a physical roller (support)",
                    ),
                ));
            }
            out.shared_free[i] |= 1 << axis;
        }
    }
    out.clamps.extend(found);
    Ok(())
}

/// Convection, facets clipped to cells and integrated piece by piece: a whole facet at its
/// centre misweighted nodes across cell planes and dropped facets over absorbed slivers.
fn film_fix(st: &Study, land: &Landing<Classified>, surf: &mut Surfaces, fi: usize, out: &mut Holds) -> Result<(), SolveError> {
    let Study { s, ctx, ndof, ne, h, .. } = *st;
    let fx = &s.fixes[fi];
    let (facets, samples) = surf.sampled(st, false);
    let w = fx.region.on_surface(ctx, facets, samples, h);
    #[allow(clippy::type_complexity)]
    let per_facet: Vec<(Vec<(usize, V3, f64, f64, V3)>, Option<(Facet, f64)>)> = facets
        .par_iter()
        .zip(&w)
        .filter(|(_, w)| w.0 > 0.0)
        .map(|(fc, &(reg, q))| {
            let carried = carrier(fc, &s.shape, ctx, h);
            let pieces = region_pieces(st, land, fc, reg, &fx.region, &carried);
            let quad = quadrature(pieces.as_deref(), fc, reg, q);
            let vals = st.values_at(fx, &quad.iter().map(|x| x.0).collect::<Vec<V3>>());
            let mut on = land.facet(fc, q);
            let at = quad.iter().zip(vals).filter_map(|(&(p, weight), v)| on.land(p, fc.normal, weight, pieces.is_some()).map(|(ci, xi)| (ci, xi, weight, v[0], p))).collect();
            (at, on.covered())
        })
        .collect();
    let (mut at, mut covered) = (Vec::new(), Vec::new());
    for (landed, cov) in per_facet {
        out.film_points.extend(landed.iter().map(|&(ci, .., p)| (fi, ci, p)));
        at.extend(landed);
        covered.extend(cov);
    }
    surf.measure(st, land.cells, &fx.name, "convection", Subject::Fix(fi), &covered, &fx.region);
    if at.is_empty() {
        return Err(SolveError::named(
            s,
            NamedMessage::with_subject(
                "convection '",
                Subject::Fix(fi),
                "' touches none of the part's surface (its region and the shape's surface do not meet): give it a region that \
                 holds the faces it cools",
            ),
        ));
    }
    at.sort_by_key(|a| a.0);
    out.clamps.extend(at.chunk_by(|a, b| a.0 == b.0).map(|on| {
        let (mut m, mut g) = ([0.0; 64], vec![0.0; ne]);
        for &(_, xi, w, v, _) in on {
            let n: [f64; 8] = std::array::from_fn(|k| shape_n(k, xi));
            for i in 0..8 {
                g[i * ndof] += w * n[i] * v;
                for j in 0..8 {
                    m[i * 8 + j] += w * n[i] * n[j];
                }
            }
        }
        Clamp { vol: m.iter().sum(), ..clamp(on[0].0, fi, hold::penalty(ndof, &fx.dofs, &m, &g, fx.film.unwrap_or(0.0))) }
    }));
    Ok(())
}

struct OnSurface<'a> {
    st: &'a Study<'a>,
    land: &'a Landing<'a, Classified>,
    fi: usize,
    fx: &'a Fix,
    facets: &'a [Facet],
    w: Vec<(f64, V3)>,
    active: Vec<usize>,
    others: Vec<(usize, &'a Fix, &'a Tape)>,
    face_normal: Option<V3>,
}

/// Traces by cell, facets covered with shares, and whether another fix already holds some.
type Traced = (Vec<(usize, hold::Trace)>, Vec<(Facet, f64)>, bool);

/// A named face, or a frictionless contact along the part's own normal (a bore's radial, so
/// a turn about its axis stays free; never the region's, so it holds however it is written).
fn surface_fix(st: &Study, land: &Landing<Classified>, surf: &mut Surfaces, fi: usize, out: &mut Holds) -> Result<(), SolveError> {
    let Study { s, ctx, ndof, ne, h, ref distributing, .. } = *st;
    let fx = &s.fixes[fi];
    let normal = fx.normal && ndof == 3;
    let (facets, samples) = surf.sampled(st, false);
    let w = fx.region.on_surface(ctx, facets, samples, h);
    let others = s
        .fixes
        .iter()
        .enumerate()
        .filter(|(j, f)| *j != fi && f.film.is_none() && !f.normal && !distributing[*j] && !matches!(f.boundary, Boundary::Mirror { .. }))
        .filter_map(|(j, f)| match &f.region {
            RegionSel::Field(rt) => Some((j, f, &**rt)),
            RegionSel::Face { .. } => None,
        })
        .collect();
    let face_normal = match &fx.region {
        RegionSel::Face { normal: Some(n), .. } => v3::direction(*n),
        _ => None,
    };
    let active = (0..facets.len()).filter(|&k| w[k].0 > 0.0).collect();
    let fix = OnSurface { st, land, fi, fx, facets, w, active, others, face_normal };
    let (mut on, covered, subsumed) = if normal { fix.contact(&mut out.notes)? } else { fix.face()? };
    surf.measure(st, land.cells, &fx.name, "fix", Subject::Fix(fi), &covered, &fx.region);
    if on.is_empty() && !subsumed {
        return Err(SolveError::named(
            s,
            NamedMessage::with_subject(
                "fix '",
                Subject::Fix(fi),
                if normal {
                    "' holds along the surface's normal, and its region meets none of the part's surface: give it a region that takes in the faces it holds"
                } else {
                    "' touches no material (its region and the shape do not overlap)"
                },
            ),
        ));
    }
    on.sort_by_key(|a| a.0);
    out.held_parts.extend(on.chunk_by(|a, b| a.0 == b.0).map(|on| held_part(ne, on[0].0, fi, on.iter().map(|x| x.1).collect())));
    Ok(())
}

impl OnSurface<'_> {
    fn contact(&self, notes: &mut Vec<Warning>) -> Result<Traced, SolveError> {
        let OnSurface { st, land, fi, fx, facets, ref w, ref active, ref others, face_normal } = *self;
        let Study { s, ctx, h, .. } = *st;
        let own_field = match &fx.region {
            RegionSel::Field(rt) => Some(&**rt),
            RegionSel::Face { .. } => None,
        };
        // Holds u . n per quadrature point; where others hold some of n's axes, it holds u . m
        // (m: the rest of n) at what their values leave. Where they hold all of n, a differing
        // value contradicts, unless at a corner (on another region's face that this region
        // crosses) and the contact has a face of its own: then the piece is left to the other.
        struct PendingCorner {
            p: V3,
            weight: f64,
            all: bool,
            mine: f64,
            theirs: f64,
            differs: bool,
            holder: Option<usize>,
            face_of: Option<usize>,
            trace: Option<(usize, hold::Trace)>,
        }
        struct ContactFacet {
            fc: Facet,
            traces: Vec<(usize, hold::Trace)>,
            pending_corner: Vec<PendingCorner>,
            landed_area: f64,
            any_subsumed: bool,
            has_own_face: bool,
        }
        // A region with no gradient (a constant, a kink's crest) neither lies on a face nor crosses it.
        let leaning = |g: &[f64; 4], n: V3, on: bool| {
            let grad = [g[1], g[2], g[3]];
            let len = v3::norm(grad);
            len > 0.0 && (v3::dot(grad, n).abs() >= std::f64::consts::FRAC_1_SQRT_2 * len) == on
        };

        let normals_at = surface_normals(&s.shape, ctx, &active.iter().map(|&k| w[k].1).collect::<Vec<V3>>());
        let mut on: Vec<(usize, hold::Trace)> = Vec::new();
        let mut covered: Vec<(Facet, f64)> = Vec::new();
        let mut any_subsumed = false;
        let per_facet: Result<Vec<ContactFacet>, SolveError> = active
            .par_iter()
            .enumerate()
            .map(|(ai, &k)| {
                let fc = &facets[k];
                let (reg, q) = w[k];
                let n_q = normals_at[ai];
                let carried = carrier(fc, &s.shape, ctx, h);
                let reach = fc.reach();
                let relevant: Vec<(usize, &crate::Fix, &Tape, interval::I)> = others
                    .iter()
                    .filter_map(|&(j, f, rt)| {
                        let iv = eval_interval(rt, ctx, reach, None);
                        (iv.lo < 0.0).then_some((j, f, rt, iv))
                    })
                    .collect();
                // Cut at each nearby region's edge so a partly held piece keeps its free part.
                let pieces = region_pieces(st, land, fc, reg, &fx.region, &carried).map(|mut ps| {
                    for &(.., rt, iv) in &relevant {
                        if iv.hi < 0.0 {
                            continue;
                        }
                        ps = ps
                            .iter()
                            .flat_map(|piece| {
                                let (mut within, mut without) = (Vec::new(), Vec::new());
                                facet_cut_tape(piece, rt, ctx, &carried, CUT_DEPTH, &mut within, &mut without);
                                within.into_iter().chain(without)
                            })
                            .collect();
                    }
                    ps
                });
                let allow_centre = pieces.is_some();
                let quad = quadrature(pieces.as_deref(), fc, reg, q);
                let pts: Vec<V3> = quad.iter().map(|x| x.0).collect();
                let carried_pts: Vec<V3> = if allow_centre { pts.iter().map(|&p| carried(p)).collect() } else { pts.clone() };
                let normals_q = surface_normals(&s.shape, ctx, &pts);
                let n_pts: Vec<V3> = quad.iter().zip(normals_q).map(|(&(p, _), n_pt)| contact_normal_at(&s.shape, ctx, p, q, n_pt, n_q, fc, face_normal)).collect();
                let vals_q = st.values_at(fx, &pts);
                let mut taken_pt = vec![[false; 3]; pts.len()];
                let mut held_pt = vec![[0.0; 3]; pts.len()];
                let mut holder_pt: Vec<Option<usize>> = vec![None; pts.len()];
                let mut face_of_pt: Vec<Option<usize>> = vec![None; pts.len()];
                for &(j, f, rt, _) in &relevant {
                    let mut v_rt = Vec::new();
                    eval_points(rt, ctx, &carried_pts, &mut v_rt);
                    if !v_rt.iter().any(|&x| x < 0.0) {
                        continue;
                    }
                    let theirs = st.values_at(f, &pts);
                    let grads = own_field.map(|_| crate::eval::eval_grads(rt, ctx, &carried_pts));
                    for i in (0..v_rt.len()).filter(|&i| v_rt[i] < 0.0) {
                        for a in 0..3 {
                            if f.dofs[a] && !taken_pt[i][a] {
                                taken_pt[i][a] = true;
                                held_pt[i][a] = theirs[i][a];
                            }
                        }
                        let n = n_pts[i];
                        if (0..3).any(|a| f.dofs[a] && n[a].abs() > 1e-9) {
                            holder_pt[i].get_or_insert(j);
                            if face_of_pt[i].is_none()
                                && let Some(gs) = &grads
                            {
                                if leaning(&gs[i], n, true) {
                                    face_of_pt[i] = Some(j);
                                } else if let Some(gh) = v3::direction([gs[i][1], gs[i][2], gs[i][3]])
                                    && let Some(t) = v3::direction(v3::sub(v3::scale(gh, -1.0), v3::scale(n, -v3::dot(gh, n))))
                                {
                                    // Just inside a thin patch's cut edge, `rt`'s active branch can be
                                    // its side wall: step tangentially inward to read its face gradient.
                                    let step = fc.step.max(1e-6);
                                    let probes = [0.05 * step, 0.25 * step, step].map(|d| v3::add(carried_pts[i], v3::scale(t, d)));
                                    if crate::eval::eval_grads(rt, ctx, &probes).iter().any(|g| g[0] < 0.0 && leaning(g, n, true)) {
                                        face_of_pt[i] = Some(j);
                                    }
                                }
                            }
                        }
                    }
                }
                let own_grads = own_field.filter(|_| face_of_pt.iter().any(Option::is_some)).map(|rt| crate::eval::eval_grads(rt, ctx, &carried_pts));
                let mut traces = Vec::with_capacity(quad.len());
                let mut pending_corner = Vec::new();
                let mut landed = land.facet(fc, q);
                let mut facet_subsumed = false;
                let mut has_own_face = false;
                for (i, (&(p, weight), (&n, &v_pt))) in quad.iter().zip(n_pts.iter().zip(&vals_q)).enumerate() {
                    let t_pt = taken_pt[i];
                    let na: V3 = std::array::from_fn(|a| if t_pt[a] { n[a] } else { 0.0 });
                    if v3::dot(na, na) <= 1e-18 {
                        has_own_face = true;
                        let p_mat: [[f64; 3]; 3] = std::array::from_fn(|a| std::array::from_fn(|b| n[a] * n[b]));
                        let Some((ci, xi)) = landed.land(p, n, weight, allow_centre) else {
                            continue;
                        };
                        traces.push((ci, hold::Trace { hold: 0, xi, w: weight, wt: weight, n, v: v_pt, p: p_mat }));
                        continue;
                    }
                    let rest: V3 = std::array::from_fn(|a| if t_pt[a] { 0.0 } else { n[a] });
                    let left = v3::norm(rest);
                    let (mine, theirs) = (v3::dot(n, v_pt), v3::dot(na, held_pt[i]));
                    let wanted = mine - theirs;
                    let differs = fx.free.is_empty() && holder_pt[i].is_some_and(|j| s.fixes[j].free.is_empty()) && wanted.abs() > 1e-9 * mine.abs().max(theirs.abs()).max(1e-12);
                    let crosses_other = face_of_pt[i].is_some() && own_grads.as_ref().is_some_and(|g| leaning(&g[i], n, false));
                    let all = left * left <= 1e-18;
                    if all && !crosses_other {
                        if differs {
                            return Err(contradiction(s, fi, holder_pt[i], p, mine, theirs));
                        }
                        facet_subsumed = true;
                        landed.area += weight;
                        continue;
                    }
                    let trace = if all {
                        None
                    } else {
                        let m = rest.map(|c| c / left);
                        let along = wanted / left - v3::dot(m, v_pt);
                        let v = std::array::from_fn(|a| v_pt[a] + m[a] * along);
                        let p_mat = std::array::from_fn(|a| std::array::from_fn(|b| m[a] * m[b]));
                        landed.cell(p, n, allow_centre).map(|(ci, xi)| (ci, hold::Trace { hold: 0, xi, w: weight, wt: weight, n, v, p: p_mat }))
                    };
                    if crosses_other {
                        pending_corner.push(PendingCorner { p, weight, all, mine, theirs, differs, holder: holder_pt[i], face_of: face_of_pt[i], trace });
                    } else if let Some(t) = trace {
                        landed.area += weight;
                        traces.push(t);
                    }
                }
                Ok(ContactFacet { fc: *fc, traces, pending_corner, landed_area: landed.area, any_subsumed: facet_subsumed, has_own_face })
            })
            .collect();
        let results = per_facet?;
        let own_face = results.iter().any(|r| r.has_own_face);
        let mut corner_area = 0.0;
        let mut corner_fixes: Vec<usize> = Vec::new();
        for r in results {
            on.extend(r.traces);
            let mut landed_area = r.landed_area;
            any_subsumed |= r.any_subsumed;
            for pc in r.pending_corner {
                if own_face {
                    any_subsumed = true;
                    landed_area += pc.weight;
                    if pc.differs {
                        corner_area += pc.weight;
                        corner_fixes.extend(pc.face_of);
                    }
                } else if pc.all {
                    if pc.differs {
                        return Err(contradiction(s, fi, pc.holder, pc.p, pc.mine, pc.theirs));
                    }
                    any_subsumed = true;
                    landed_area += pc.weight;
                } else if let Some(t) = pc.trace {
                    landed_area += pc.weight;
                    on.push(t);
                }
            }
            if landed_area > 0.0 {
                covered.push((r.fc, landed_area / r.fc.area));
            }
        }
        if corner_area > 0.0 {
            corner_fixes.sort_unstable();
            corner_fixes.dedup();
            notes.push(Warning::ContactCorner { fix: fi, area: corner_area, owners: corner_fixes });
        }
        Ok((on, covered, any_subsumed))
    }

    /// A named face on the fix's axes, less pieces another field fix holds on shared axes.
    fn face(&self) -> Result<Traced, SolveError> {
        let OnSurface { st, land, fi, fx, facets, ref w, ref active, ref others, face_normal } = *self;
        let Study { s, ctx, ndof, h, .. } = *st;
        let proj: [[f64; 3]; 3] = std::array::from_fn(|a| std::array::from_fn(|b| if a == b && a < ndof && fx.dofs[a] { 1.0 } else { 0.0 }));
        let per_facet: Result<Vec<Traced>, SolveError> = active
            .par_iter()
            .map(|&k| {
                let fc = &facets[k];
                let (_, q) = w[k];
                let carried = carrier(fc, &s.shape, ctx, h);
                let reach = fc.reach();
                let mut cur: Vec<(Facet, [bool; 3])> = land.in_cells(fc, fc.normal).into_iter().map(|p| (p, [false; 3])).collect();
                let mut subsumed = false;
                for &(j, other, rt) in others {
                    let needs = |h: &[bool; 3]| (0..ndof).any(|a| fx.dofs[a] && other.dofs[a] && !h[a]);
                    if !cur.iter().any(|(_, h)| needs(h)) || eval_interval(rt, ctx, reach, None).lo >= 0.0 {
                        continue;
                    }
                    let mut clash = None;
                    let inside = |piece: &Facet, held: [bool; 3]| {
                        let within = piece.area > 1e-9 * fc.area && eval::eval_point(rt, ctx, carried(piece.at)) < 0.0;
                        if !within {
                            return held;
                        }
                        subsumed = true;
                        if clash.is_none() && fx.free.is_empty() && other.free.is_empty() {
                            let (mine, theirs) = (st.values_at(fx, &[piece.at])[0], st.values_at(other, &[piece.at])[0]);
                            clash = (0..ndof)
                                .filter(|&a| fx.dofs[a] && other.dofs[a] && !held[a])
                                .map(|a| (mine[a], theirs[a]))
                                .find(|(x, y)| (x - y).abs() > 1e-9 * x.abs().max(y.abs()).max(1e-12))
                                .map(|(x, y)| contradiction(s, fi, Some(j), piece.at, x, y));
                        }
                        std::array::from_fn(|a| held[a] || other.dofs[a])
                    };
                    cur = split_by_hold(cur, needs, inside, |piece, within, without| facet_cut_tape(piece, rt, ctx, &carried, CUT_DEPTH, within, without));
                    if let Some(e) = clash {
                        return Err(e);
                    }
                }
                let mut quad: Vec<(V3, f64, [[f64; 3]; 3])> = Vec::new();
                for (piece, held) in cur {
                    let mut p_mat = proj;
                    (0..3).filter(|&a| held[a]).for_each(|a| (0..3).for_each(|b| (p_mat[a][b], p_mat[b][a]) = (0.0, 0.0)));
                    if p_mat.iter().flatten().all(|v| *v == 0.0) {
                        continue;
                    }
                    quad.extend(six_points(&piece).map(|(pt, weight)| (pt, weight, p_mat)));
                }
                if quad.is_empty() {
                    return Ok((Vec::new(), Vec::new(), subsumed));
                }
                let pts: Vec<V3> = quad.iter().map(|x| x.0).collect();
                let normals_q = surface_normals(&s.shape, ctx, &pts);
                let vals_q = st.values_at(fx, &pts);
                let n_q = std::cell::OnceCell::new();
                let mut traces = Vec::with_capacity(quad.len());
                let mut landed = land.facet(fc, q);
                for (&(p, weight, p_mat), (n_pt, v_pt)) in quad.iter().zip(normals_q.into_iter().zip(vals_q)) {
                    let n_q = *n_q.get_or_init(|| surface_normals(&s.shape, ctx, &[q])[0]);
                    let n = contact_normal_at(&s.shape, ctx, p, q, n_pt, n_q, fc, face_normal);
                    let Some((ci, xi)) = landed.land(p, n, weight, true) else {
                        continue;
                    };
                    traces.push((ci, hold::Trace { hold: 0, xi, w: weight, wt: weight, n, v: v_pt, p: p_mat }));
                }
                Ok((traces, landed.covered().into_iter().collect(), subsumed))
            })
            .collect();
        let (mut on, mut covered, mut any_subsumed) = (Vec::new(), Vec::new(), false);
        for (traces, cov, sub) in per_facet? {
            on.extend(traces);
            covered.extend(cov);
            any_subsumed |= sub;
        }
        Ok((on, covered, any_subsumed))
    }
}

impl Holds {
    /// A rigid field fix holding cell `ci_cls` on axis `d` when `at` lies strictly outside all
    /// of them (scale-invariant by the region's gradient); `None` if any holds `at`.
    pub(super) fn held_free_at(&self, st: &Study, ci_cls: usize, d: usize, at: V3) -> Option<usize> {
        let Study { s, ctx, h, ref distributing, .. } = *st;
        let held_parts = &self.held_parts;
        let on = &held_parts[held_parts.partition_point(|p| p.cell < ci_cls)..held_parts.partition_point(|p| p.cell <= ci_cls)];
        let mut holding: Option<usize> = None;
        for p in on {
            let fi = p.fix;
            let fx = &s.fixes[fi];
            if !fx.dofs[d] || distributing[fi] || fx.normal || fx.film.is_some() || matches!(fx.boundary, Boundary::Mirror { .. }) {
                continue;
            }
            let RegionSel::Field(rt) = &fx.region else { continue };
            let g = crate::eval::eval_grads(rt, ctx, &[at])[0];
            let held = match unit_plane(&g) {
                Some((_, d)) => -d <= 1e-9 * h,
                None => g[0].is_finite() && g[0] <= 0.0,
            };
            if held {
                return None;
            }
            holding.get_or_insert(fi);
        }
        holding
    }
}

/// Whether region face point `q` (plane `g`) is on or past the part's face `m`, facing within
/// 60°, by signed distances to float rounding only: any thicker free lip must be traced.
fn on_face(q: V3, g: &[f64; 4], r: &[f64; 4], m: &[f64; 4], sub: f64) -> bool {
    let (Some(ng), Some((nm, dm))) = (unit_normal(g), unit_plane(m)) else {
        return false;
    };
    let dr = match unit_plane(r) {
        Some((_, d)) => d,
        None if r[0] == 0.0 => 0.0,
        None => return false,
    };
    let rounding = 64.0 * f64::EPSILON * (v3::norm(q) + sub);
    dm - dr <= rounding && v3::dot(ng, nm) > 0.5
}

pub(super) fn material_of(c: &Classified) -> [f64; 27] {
    c.moments.unwrap_or(full_moments().map(|v| v * c.coef))
}

/// A cut cell's coefficient at each sample's material point, in cell coordinates (in mm, a
/// sliver read another bar's across a gap); with no solid point, the cell's own, never air's.
fn sample_coefs(st: &Study, c: &Classified, at: &[Option<V3>]) -> Vec<f64> {
    let (idx, pts): (Vec<usize>, Vec<V3>) = at.iter().enumerate().filter_map(|(i, q)| q.map(|q| (i, q))).unzip();
    let mut co = vec![c.coef; at.len()];
    for (i, k) in idx.into_iter().zip(st.coef_at(&pts)) {
        co[i] = k;
    }
    co
}

pub(super) fn add(to: &mut Vec<(FixMask, [f64; 27])>, mask: FixMask, m: [f64; 27], w: f64) {
    match to.iter_mut().find(|p| p.0 == mask) {
        Some(p) => p.1.iter_mut().zip(m).for_each(|(a, b)| *a += w * b),
        None => to.push((mask, m.map(|v| w * v))),
    }
}

fn field_holds(st: &Study, cells: &Cells, field: &[usize], held_parts: &mut Vec<HeldPart>) -> Result<std::collections::HashMap<usize, CellHolds>, SolveError> {
    let Study { s, ctx, ndof, ne, ref grid, ref xis, ref distributing, .. } = *st;
    let Cells { ref classified, depth, .. } = *cells;
    let padded_box = |b: [interval::I; 3]| -> [interval::I; 3] {
        let pad = 1e-9 * grid.h;
        b.map(|i| interval::I::new(i.lo - pad, i.hi + pad))
    };
    #[allow(clippy::type_complexity)]
    let found: Vec<(usize, CellHolds, Vec<HeldPart>, Vec<usize>, Option<(usize, usize, V3, f64, f64)>)> = classified
        .par_iter()
        .enumerate()
        .filter_map(|(ci, c)| {
            let (ctr, size) = place(grid, c);
            let cell_box = cell_box(ctr, size);
            // Padded a rounding past the box: a region face on the cell plane, a rounding short,
            // is this cell's to trace. Coordinate-space, so downscaled far fields never slip in.
            let reach: Vec<usize> =
                field.iter().copied().filter(|&fi| matches!(&s.fixes[fi].region, RegionSel::Field(rt) if eval_interval(rt, ctx, padded_box(cell_box), None).lo <= 0.0)).collect();
            if reach.is_empty() {
                return None;
            }
            if reach.len() > MAX_CELL_FIXES {
                return Some(Err(format!(
                    "cell near {:?} mm is reached by {} field fixes (at most {} supported in one cell)",
                    ctr.map(|v| (v * 1000.0).round() / 1000.0),
                    reach.len(),
                    MAX_CELL_FIXES,
                )
                .into()));
            }
            let rts: Vec<&Tape> = reach
                .iter()
                .map(|&fi| match &s.fixes[fi].region {
                    RegionSel::Field(rt) => &**rt,
                    RegionSel::Face { .. } => unreachable!("a field's region"),
                })
                .collect();
            let (sub, to_xi) = (size / K as f64, 2.0 / size);
            let pts: Vec<V3> = xis.iter().map(|&xi| at_xi(ctr, size, xi)).collect();
            let tape = c.tape.as_deref().unwrap_or(&s.shape);
            let whole = sub * sub / 12.0;
            let (mat, mg): (Vec<(f64, V3, Cov)>, Vec<[f64; 4]>) = if c.frac < 1.0 {
                occupied_parts_with_tangents(tape, ctx, &pts, size)
            } else {
                (vec![(1.0, [0.0; 3], [whole, whole, whole, 0.0, 0.0, 0.0]); pts.len()], vec![[-1.0, 0.0, 0.0, 0.0]; pts.len()])
            };
            // A laminate's moments are its mean's; its stiffness is its own.
            let co = if c.moments.is_some() && c.lam.is_none() && c.frac < 1.0 {
                let occ: Vec<(f64, V3, Cov)> = mat.iter().zip(xis).map(|(&(o, off, cov), xi)| (o, std::array::from_fn(|a| xi[a] + off[a] * to_xi), cov)).collect();
                sample_coefs(st, c, &st.material_pts(tape, size, &pts, xis, &occ, Some(c.mask)))
            } else if c.moments.is_some() && c.lam.is_none() {
                st.coef_at(&pts)
            } else {
                vec![c.coef; pts.len()]
            };
            // No share is rounded to all or none: a sample 3% free counted all held left seams.
            let regs: Vec<(Vec<f64>, Vec<V3>, Vec<Faces>)> = rts
                .iter()
                .map(|&rt| {
                    let (share, faces) = region_faces(rt, ctx, &pts, size, c.lam.is_none(), false);
                    let shares = share.iter().map(|x| x.0.clamp(0.0, 1.0)).collect();
                    (shares, share.iter().map(|x| x.1).collect(), faces)
                })
                .collect();
            // The free part is summed over samples too: as the cell's less the held samples, a
            // 0.5% free part had indefinite moments.
            let mut pieces = vec![(0 as FixMask, [0.0; 27])];
            let (mut held, mut bound, mut shares) = (Vec::new(), vec![Vec::new(); reach.len()], Vec::<(FixMask, f64, f64)>::new());
            let mut free_any = false;
            // A laminate's material shares per combination: the free part's are not the cell's
            // (held 0.05 mm off a k 0.2/200 face, a bar read 4.4 K hot).
            let face = c.lam.as_deref().and_then(|l| Some((l.n, l.d?)));
            let mut share = |k: usize, mask: FixMask, v: f64, planes: &[[f64; 4]], whole_sample: bool| {
                let Some((n, d)) = face else { return };
                let g = [v3::dot(n, xis[k]) - d, n[0] * to_xi, n[1] * to_xi, n[2] * to_xi];
                let first = (!whole_sample).then_some(&mg[k]);
                let all = planes_part(first, planes, sub).0;
                let a = if g[0].abs() > 0.5 * sub * 3f64.sqrt() * v3::norm([g[1], g[2], g[3]]) || all <= 0.0 {
                    (g[0] < 0.0) as u8 as f64
                } else if first.is_none() && planes.is_empty() {
                    crate::query::occupancy(&g, [sub; 3])
                } else {
                    planes_part(first, &[planes, &[g][..]].concat(), sub).0 / all
                };
                match shares.iter_mut().find(|x| x.0 == mask) {
                    Some(x) => (x.1, x.2) = (x.1 + v, x.2 + v * a),
                    None => shares.push((mask, v, v * a)),
                }
            };
            for k in (0..pts.len()).filter(|&k| c.mask >> k & 1 == 1 && mat[k].0 > 0.0) {
                let (sv, so, scov) = mat[k];
                // Within 1e-9 of whole is whole: a face on the cell plane left samples 1 - 1e-15.
                let whole_sample = sv > 1.0 - 1e-9;
                let inside = (0..reach.len()).filter(|&j| regs[j].0[k] >= 1.0).fold(0 as FixMask, |m, j| m | (1 as FixMask) << j);
                let crossing: Vec<usize> = (0..reach.len()).filter(|&j| regs[j].0[k] > 0.0 && regs[j].0[k] < 1.0).collect();
                let xi_of = |d: V3| -> V3 { std::array::from_fn(|a| xis[k][a] + d[a] * to_xi) };
                let moments = |d: V3, cov: &Cov| spread_moments(xi_of(d), &cov.map(|v| v * to_xi * to_xi));
                if inside == 0 && crossing.is_empty() {
                    free_any = true;
                    share(k, 0, sv, &[], whole_sample);
                    add(&mut pieces, 0, moments(so, &scov), 8.0 / pts.len() as f64 * co[k] * sv);
                } else {
                    // Split exactly across one plane, by points across more; coincident planes split
                    // as one (by points, a clamp written as three one-axis fixes read 0.045% soft).
                    let mut across: Vec<(FixMask, usize)> = Vec::new();
                    for &j in &crossing {
                        let one = |i: usize| (regs[i].2[k].planes.len() == 1).then(|| unit_plane(&regs[i].2[k].planes[0])).flatten().map(|(n, d)| [-d, n[0], n[1], n[2]]);
                        let gj = one(j);
                        match across.iter_mut().find(|(_, i)| gj.zip(one(*i)).is_some_and(|(gj, gi)| gi.iter().zip(&gj).all(|(a, b)| (a - b).abs() <= 1e-12 * (1.0 + sub)))) {
                            Some(a) => a.0 |= (1 as FixMask) << j,
                            None => across.push(((1 as FixMask) << j, j)),
                        }
                    }
                    if across.len() > MAX_SAMPLE_CROSSING {
                        return Some(Err(format!(
                            "sample near {:?} mm is crossed by {} distinct field-fix boundaries (at most {} supported in one sample)",
                            pts[k].map(|v| (v * 1000.0).round() / 1000.0),
                            across.len(),
                            MAX_SAMPLE_CROSSING,
                        )
                        .into()));
                    }
                    let parts: Vec<(FixMask, f64, V3, Cov, Vec<[f64; 4]>)> = match across[..] {
                        [] => vec![(inside, sv, so, scov, Vec::new())],
                        [(m, j)] if whole_sample && regs[j].2[k].planes.len() == 1 => {
                            let (r, g) = (regs[j].0[k], regs[j].2[k].planes[0]);
                            let away = g.map(|v| -v);
                            vec![
                                (inside | m, r, regs[j].1[k], clipped_cov(&g, sub), vec![g]),
                                (inside, 1.0 - r, occupied_centroid(&away, sub), clipped_cov(&away, sub), vec![away]),
                            ]
                        }
                        _ => {
                            let mut out: Vec<(FixMask, f64, V3, Cov, Vec<[f64; 4]>)> = (0..(1 as FixMask) << across.len())
                                .map(|t| {
                                    let first = (!whole_sample).then_some(&mg[k]);
                                    let single = across.iter().all(|&(_, j)| regs[j].2[k].planes.len() == 1);
                                    let planes: Vec<[f64; 4]> = if single {
                                        across.iter().enumerate().map(|(q, &(_, j))| regs[j].2[k].planes[0].map(|v| if t >> q & 1 == 1 { v } else { -v })).collect()
                                    } else {
                                        Vec::new()
                                    };
                                    let (v, d, cov) = sets_part(first, &across.iter().enumerate().map(|(q, &(_, j))| regs[j].2[k].set(t >> q & 1 == 1)).collect::<Vec<_>>(), sub);
                                    (across.iter().enumerate().filter(|(q, _)| t >> q & 1 == 1).fold(inside, |m, (_, &(a, _))| m | a), v, d, cov, planes)
                                })
                                .collect();
                            let total: f64 = out.iter().map(|p| p.1).sum();
                            if total > 0.0 {
                                out.iter_mut().for_each(|p| p.1 *= sv / total);
                            }
                            out
                        }
                    };
                    for (mask, v, d, cov, planes) in parts.into_iter().filter(|p| p.1 > 0.0) {
                        add(&mut pieces, mask, moments(d, &cov), 8.0 / pts.len() as f64 * co[k] * v);
                        share(k, mask, v, &planes, whole_sample);
                        if mask == 0 {
                            free_any = true;
                        } else {
                            held.push((mask, xi_of(d), v * sub.powi(3), v3::add(pts[k], d)));
                        }
                    }
                }
                // Each region boundary through the sample, on axes no other region holds there; of a
                // shared boundary, the first's (else that axis was held twice).
                for (j, pi) in (0..reach.len()).flat_map(|j| (0..regs[j].2[k].planes.len()).map(move |pi| (j, pi))) {
                    let fj = &regs[j].2[k];
                    let g = fj.planes[pi];
                    let Some(n) = unit_normal(&g).map(|n| n.map(|v| -v)) else { continue };
                    let mut clips: Vec<[f64; 4]> = if whole_sample { Vec::new() } else { vec![mg[k]] };
                    clips.extend(fj.planes.iter().enumerate().filter(|(q, _)| *q != pi).map(|(_, o)| if fj.any { o.map(|v| -v) } else { *o }));
                    // A plane on a sample face is traced by exactly one of the two samples, decided
                    // from the face centre's lattice place so both compute one number; if that
                    // sample lacks the plane (a region corner), the other traces it.
                    let owns = |axis: usize, side: f64| {
                        let (cl, cs) = lattice(c, depth);
                        let at = [k % K, (k / K) % K, k / (K * K)];
                        let unit = grid.h / ((2 * K as i64) << depth) as f64;
                        let face: V3 = std::array::from_fn(|a| {
                            let l = cl[a] * 2 * K as i64 + cs * (2 * at[a] as i64 + 1) + if a == axis { side as i64 * cs } else { 0 };
                            grid.origin[a] + unit * l as f64
                        });
                        let rt = rts[j];
                        let at_face = crate::eval::eval_grads(rt, ctx, &[face])[0];
                        if (at_face[0] > 0.0) == (g[0] < 0.0) {
                            return true;
                        }
                        let on_edge = match unit_plane(&at_face) {
                            Some((_, d)) => d.abs() <= 1e-6 * sub,
                            None => at_face[0] == 0.0,
                        };
                        if !on_edge {
                            return false;
                        }
                        // The other sample's plane as it reads it, placed as its own cell places it.
                        let mut o = at.map(|v| v as i64);
                        o[axis] += side as i64;
                        let other: Faces = if (0..K as i64).contains(&o[axis]) {
                            regs[j].2[(o[0] + K as i64 * (o[1] + K as i64 * o[2])) as usize].clone()
                        } else {
                            let mut low = cl;
                            low[axis] += side as i64 * cs;
                            o[axis] = o[axis].rem_euclid(K as i64);
                            let idx: [i64; 3] = std::array::from_fn(|a| low[a] >> depth);
                            if eval_interval(rt, ctx, padded_box(grid.cell_box(Cell { i: idx, size: 1 })), None).lo > 0.0 {
                                return true;
                            }
                            let lo = grid.pos(idx);
                            let ctr: V3 = std::array::from_fn(|a| lo[a] + size * (((low[a] - (idx[a] << depth)) / cs) as f64 + 0.5));
                            region_faces(rt, ctx, &[at_xi(ctr, size, xis[(o[0] + K as i64 * (o[1] + K as i64 * o[2])) as usize])], size, c.lam.is_none(), false).1.remove(0)
                        };
                        let Some((mn, md)) = unit_plane(&g) else { return true };
                        let same = |o: &[f64; 4]| {
                            unit_plane(o).is_some_and(|(on, od)| (0..3).all(|a| (mn[a] - on[a]).abs() <= 1e-6) && (md - od - mn[axis] * side * sub).abs() <= 1e-6 * sub)
                        };
                        !other.planes.iter().any(same)
                    };
                    let piece = hold::polygon_points(&hold::plane_piece(&g, sub, &clips, &owns));
                    // A region face on the part's own face has air beyond: no held/free edge (traced,
                    // a rod held under its round face read 0.7% stiff). Per point, so curved works.
                    let on_part: Vec<bool> = if whole_sample || piece.is_empty() {
                        vec![false; piece.len()]
                    } else {
                        let rt = rts[j];
                        let at: Vec<V3> = piece.iter().map(|p| v3::add(pts[k], p.0)).collect();
                        let (region, part) = (crate::eval::eval_grads(rt, ctx, &at), crate::eval::eval_grads(tape, ctx, &at));
                        region.iter().zip(&part).zip(&at).map(|((r, m), &q)| on_face(q, &g, r, m, sub)).collect()
                    };
                    for ((d, w), _) in piece.into_iter().zip(on_part).filter(|x| !x.1) {
                        let mut axes = s.fixes[reach[j]].dofs;
                        for i in (0..reach.len()).filter(|&i| i != j && !distributing[reach[i]]) {
                            let at = regs[i].2[k].at(d);
                            if regs[i].0[k] >= 1.0 || at < -1e-9 * sub || (at.abs() <= 1e-9 * sub && i < j) {
                                (0..3).for_each(|a| axes[a] &= !s.fixes[reach[i]].dofs[a]);
                            }
                        }
                        if (0..ndof).any(|a| axes[a]) {
                            bound[j].push((xi_of(d), w, n, v3::add(pts[k], d), axes));
                        }
                    }
                }
            }
            if held.is_empty() && bound.iter().all(|b| b.is_empty()) {
                return None;
            }
            // A distributing hold's material is free material.
            let rigid = (0..reach.len()).filter(|&j| !distributing[reach[j]]).fold(0 as FixMask, |m, j| m | (1 as FixMask) << j);
            if pieces.iter().any(|p| p.0 & !rigid != 0) {
                free_any |= pieces.iter().any(|p| p.0 != 0 && p.0 & rigid == 0 && p.1[0] > 0.0);
                let mut merged = vec![(0 as FixMask, [0.0; 27])];
                for (mask, m) in pieces {
                    add(&mut merged, mask & rigid, m, 1.0);
                }
                pieces = merged;
                let mut kept: Vec<(FixMask, f64, f64)> = Vec::new();
                for (mask, v, a) in shares {
                    match kept.iter_mut().find(|x| x.0 == mask & rigid) {
                        Some(x) => (x.1, x.2) = (x.1 + v, x.2 + a),
                        None => kept.push((mask & rigid, v, a)),
                    }
                }
                shares = kept;
            }
            if !free_any {
                pieces[0].1 = [0.0; 27];
            }
            let mut parts = Vec::new();
            for (j, &fi) in reach.iter().enumerate() {
                let fx = &s.fixes[fi];
                let mine: Vec<&(FixMask, V3, f64, V3)> = held.iter().filter(|x| x.0 >> j & 1 == 1).collect();
                if mine.is_empty() && bound[j].is_empty() {
                    continue;
                }
                let values = st.values_at(fx, &mine.iter().map(|x| x.3).chain(bound[j].iter().map(|x| x.3)).collect::<Vec<V3>>());
                let mut p = held_part(ne, ci, fi, Vec::new());
                // A distributing hold keeps only int N_i N_j, for its weights (`freeing`).
                for (&&(mask, xi, dv, _), v) in mine.iter().zip(&values) {
                    let n: [f64; 8] = std::array::from_fn(|i| shape_n(i, xi));
                    if !distributing[fi] {
                        p.vol += dv;
                    }
                    for i in 0..8 {
                        for d in (0..ndof).filter(|&d| fx.dofs[d] && !distributing[fi]) {
                            p.g[i * ndof + d] += dv * n[i] * v[d];
                            if (0..j).all(|b| mask >> b & 1 == 0 || !s.fixes[reach[b]].dofs[d]) {
                                p.hn[d][i] += dv * n[i];
                            }
                        }
                        for jj in 0..8 {
                            p.m[i * 8 + jj] += dv * n[i] * n[jj];
                        }
                    }
                }
                p.whole = !distributing[fi] && (0..pts.len()).filter(|&k| c.mask >> k & 1 == 1 && mat[k].0 > 0.0).all(|k| regs[j].0[k] >= 1.0);
                p.traces = bound[j]
                    .iter()
                    .zip(&values[mine.len()..])
                    .map(|(b, v)| hold::Trace {
                        hold: 0,
                        xi: b.0,
                        w: b.1,
                        wt: b.1,
                        n: b.2,
                        v: *v,
                        p: std::array::from_fn(|a| std::array::from_fn(|q| if a == q && a < ndof && b.4[a] { 1.0 } else { 0.0 })),
                    })
                    .collect();
                parts.push(p);
            }
            // Region and material overlap, certified by intervals on boxes halved down to
            // sqrt(eps) of a sample: point probes missed a 1e-6 mm hold at an end face.
            fn overlap(rt: &Tape, shape: &Tape, ctx: &Ctx, lo: V3, hi: V3, finest: f64) -> bool {
                let b: [interval::I; 3] = std::array::from_fn(|a| interval::I::new(lo[a], hi[a]));
                let (r, m) = (eval_interval(rt, ctx, b, None), eval_interval(shape, ctx, b, None));
                if r.lo > 0.0 || m.lo > 0.0 {
                    return false;
                }
                if (r.hi <= 0.0 && m.hi <= 0.0) || hi[0] - lo[0] <= finest {
                    return true;
                }
                let mid: V3 = std::array::from_fn(|a| 0.5 * (lo[a] + hi[a]));
                (0..8).any(|q| {
                    let (l, h): (V3, V3) =
                        (std::array::from_fn(|a| if q >> a & 1 == 0 { lo[a] } else { mid[a] }), std::array::from_fn(|a| if q >> a & 1 == 0 { mid[a] } else { hi[a] }));
                    overlap(rt, shape, ctx, l, h, finest)
                })
            }
            let (box_lo, box_hi): (V3, V3) = (std::array::from_fn(|a| ctr[a] - 0.5 * size), std::array::from_fn(|a| ctr[a] + 0.5 * size));
            let touching: Vec<usize> = reach.iter().zip(&rts).filter(|(_, rt)| overlap(rt, tape, ctx, box_lo, box_hi, sub * f64::EPSILON.sqrt())).map(|(&fi, _)| fi).collect();
            let clash = held.iter().filter(|h| h.2 > 0.0 && h.0.count_ones() > 1).find_map(|h| {
                let on: Vec<usize> = (0..reach.len()).filter(|&j| h.0 >> j & 1 == 1).map(|j| reach[j]).collect();
                let vals: Vec<[f64; 3]> = on.iter().map(|&f| st.values_at(&s.fixes[f], &[h.3])[0]).collect();
                (0..on.len()).flat_map(|a| (a + 1..on.len()).map(move |b| (a, b))).find_map(|(a, b)| {
                    let (fa, fb) = (&s.fixes[on[a]], &s.fixes[on[b]]);
                    if !(fa.free.is_empty() && fb.free.is_empty()) {
                        return None;
                    }
                    (0..ndof).filter(|&d| fa.dofs[d] && fb.dofs[d]).find_map(|d| {
                        let (x, y) = (vals[a][d], vals[b][d]);
                        ((x - y).abs() > 1e-9 * x.abs().max(y.abs()).max(1e-12)).then_some((on[a], on[b], h.3, x, y))
                    })
                })
            });
            Some(Ok((ci, CellHolds { fixes: reach, pieces, held, shares }, parts, touching, clash)))
        })
        .collect::<Result<Vec<_>, SolveError>>()?;
    let mut tables: std::collections::HashMap<usize, CellHolds> = std::collections::HashMap::new();
    let mut touched = std::collections::HashSet::new();
    for (ci, table, parts, touching, clash) in found {
        if let Some((a, b, at, x, y)) = clash {
            return Err(contradiction(s, a, Some(b), at, x, y));
        }
        held_parts.extend(parts);
        tables.insert(ci, table);
        touched.extend(touching);
    }
    if let Some(&fi) = field.iter().find(|&&fi| !touched.contains(&fi)) {
        return Err(SolveError::named(s, NamedMessage::with_subject("fix '", Subject::Fix(fi), "' touches no material (its region and the shape do not overlap)")));
    }
    Ok(tables)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Fix, Held, Load, Physics, Setup};
    use ink_core::graph::{BinOp, Graph, UnOp, Var};
    use ink_core::tape::Tape;
    use std::sync::Arc;

    fn make_box_setup(fixes: Vec<Fix>, heat: Arc<Tape>) -> Setup {
        let mut g = Graph::new();
        let (x, y, z) = (g.var(Var::X), g.var(Var::Y), g.var(Var::Z));
        let (ax, ay, az) = (g.un(UnOp::Abs, x), g.un(UnOp::Abs, y), g.un(UnOp::Abs, z));
        let (c2, c1) = (g.constant(2.0), g.constant(1.0));
        let (dx, dy, dz) = (g.bin(BinOp::Sub, ax, c2), g.bin(BinOp::Sub, ay, c1), g.bin(BinOp::Sub, az, c1));
        let dxy = g.bin(BinOp::Max, dx, dy);
        let root = g.bin(BinOp::Max, dxy, dz);
        let shape = Arc::new(Tape::new(&g, root));
        let one = Arc::new(Tape::new(&g, c1));
        Setup {
            physics: Physics::Heat,
            shape,
            coef: one,
            coef_const: Some(1.0),
            nu: None,
            strength: None,
            body: None,
            fixes,
            loads: vec![Load { name: "hot".into(), region: RegionSel::Field(heat), total: [1.0, 0.0, 0.0], total_t: None, pressure: None, torque: None }],
            lo: [-2.0, -1.0, -1.0],
            hi: [2.0, 1.0, 1.0],
            h: 1.0,
            pressure_grid: 1.0,
            tol: 1e-9,
            support_margin: 0.0,
            modes: 0,
            density: None,
            transient: None,
            split_as: None,
            both_ways: false,
        }
    }

    #[test]
    fn a_hold_reads_each_samples_material_where_it_is() {
        // Held over x > 1.5, the cut cell's held samples read k at their material centroid
        // x 1.55 (taken in mm, the cell centre read 5.6% short).
        let mut g = Graph::new();
        let (x, y, z) = (g.var(Var::X), g.var(Var::Y), g.var(Var::Z));
        let (zero, one, end, half) = (g.constant(0.0), g.constant(1.0), g.constant(1.6), g.constant(1.5));
        let faces =
            [g.bin(BinOp::Sub, x, end), g.bin(BinOp::Sub, zero, x), g.bin(BinOp::Sub, y, one), g.bin(BinOp::Sub, zero, y), g.bin(BinOp::Sub, z, one), g.bin(BinOp::Sub, zero, z)];
        let shape = faces[1..].iter().fold(faces[0], |m, &f| g.bin(BinOp::Max, m, f));
        let slope = g.constant(99.0);
        let rise = g.bin(BinOp::Mul, slope, x);
        let k = g.bin(BinOp::Add, one, rise);
        let held = g.bin(BinOp::Sub, half, x);
        let setup = Setup {
            physics: Physics::Heat,
            shape: Arc::new(Tape::new(&g, shape)),
            coef: Arc::new(Tape::new(&g, k)),
            coef_const: None,
            nu: None,
            strength: None,
            body: None,
            fixes: vec![field_fix("held", Arc::new(Tape::new(&g, held)))],
            loads: vec![],
            lo: [0.0; 3],
            hi: [2.0, 1.0, 1.0],
            h: 1.0,
            pressure_grid: 1.0,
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
        let (cur, _, _, _) = super::super::classify::classify(&st);
        let cells = super::super::settle::settle(&st, cur, false, false, &[]).unwrap();
        let mut held_parts = Vec::new();
        let tables = field_holds(&st, &cells, &[0], &mut held_parts).expect("field_holds must succeed");
        let ci = cells.classified.iter().position(|c| v3::norm(v3::sub(place(&st.grid, c).0, [1.5, 0.5, 0.5])) < 1e-9).expect("the cut cell");
        assert!((cells.classified[ci].frac - 0.6).abs() < 1e-9);
        let held = tables[&ci].pieces.iter().find(|p| p.0 == 1).expect("its held piece").1[0];
        let want = 0.8 * (1.0 + 99.0 * 1.55);
        assert!((held / want - 1.0).abs() < 1e-9, "held {held} for {want}");
    }

    #[test]
    fn a_holds_stiffness_is_never_read_in_air() {
        // A sample whose solid-point search finds none reads its piece's coefficient (k 10),
        // not air's 999 at its centre; a piece with none reads its cell's own.
        let mut g = Graph::new();
        let x = g.var(Var::X);
        let half = g.constant(0.5);
        let shape = g.bin(BinOp::Sub, half, x);
        let past = g.bin(BinOp::Sub, x, half);
        let (air, solid) = (g.constant(999.0), g.constant(10.0));
        let k = g.select(past, air, solid);
        let shape = Arc::new(Tape::new(&g, shape));
        let setup =
            Setup { shape: shape.clone(), coef: Arc::new(Tape::new(&g, k)), coef_const: None, loads: vec![], lo: [-1.0; 3], hi: [1.0; 3], ..make_box_setup(vec![], shape.clone()) };
        let ctx = Ctx::new(0.0, vec![]);
        let st = Study::new(&setup, &ctx).expect("study");
        let mut pts = vec![[0.75, 0.0, 0.0]; 64];
        pts[0] = [0.0; 3];
        let mut occ = vec![(0.0, [0.0; 3], [0.0; 6]); 64];
        occ[0] = (0.2, st.xis[0], [0.0; 6]);
        occ[1] = (1.0, st.xis[1], [0.0; 6]);
        let c = Classified {
            idx: [0; 3],
            frac: 0.3,
            coef: 10.0,
            nu: 0.0,
            moments: Some([0.0; 27]),
            tape: None,
            mask: 0b11,
            thin: 0,
            resolved: 0,
            unconfirmed_material: false,
            level: 0,
            sub: [0; 3],
            thinnest: None,
            lam: None,
        };
        let at = st.material_pts(&shape, 1.0, &pts, &st.xis, &occ, Some(c.mask));
        assert!(at[0].is_some(), "{:?}", at[0]);
        let co = sample_coefs(&st, &c, &at);
        assert!(co[..2].iter().all(|&k| k == 10.0), "{:?}", &co[..2]);
        let alone = Classified { mask: 0b1, coef: 7.0, ..c };
        let co = sample_coefs(&st, &alone, &st.material_pts(&shape, 1.0, &pts, &st.xis, &occ, Some(alone.mask)));
        assert_eq!(co[0], 7.0);
    }

    fn field_fix(name: &str, tape: Arc<Tape>) -> Fix {
        Fix {
            boundary: Boundary::Support,
            name: name.into(),
            region: RegionSel::Field(tape),
            dofs: [true, false, false],
            value: [Held::Number(0.0), Held::Number(0.0), Held::Number(0.0)],
            film: None,
            normal: false,
            free: vec![],
            rigid: false,
        }
    }

    fn plane_x_le(x0: f64, scale: f64) -> Arc<Tape> {
        let mut g = Graph::new();
        let x = g.var(Var::X);
        let c = g.constant(x0);
        let d = g.bin(BinOp::Sub, x, c);
        let k = g.constant(scale);
        let root = g.bin(BinOp::Mul, k, d);
        Arc::new(Tape::new(&g, root))
    }

    fn plane_x_ge(x0: f64, scale: f64) -> Arc<Tape> {
        let mut g = Graph::new();
        let x = g.var(Var::X);
        let c = g.constant(x0);
        let d = g.bin(BinOp::Sub, c, x);
        let k = g.constant(scale);
        let root = g.bin(BinOp::Mul, k, d);
        Arc::new(Tape::new(&g, root))
    }

    #[test]
    fn held_free_at_uses_exact_sign_for_flat_scaled_plateaus() {
        // 1e-90 * min(x, 0.1): zero gradient, strictly positive past 0.1, so free.
        let mut g = Graph::new();
        let x = g.var(Var::X);
        let cap = g.constant(0.1);
        let plateau = g.bin(BinOp::Min, x, cap);
        let k = g.constant(1e-90);
        let root = g.bin(BinOp::Mul, k, plateau);
        let fix_pos_plateau = Arc::new(Tape::new(&g, root));

        // 1e-90 * max(x, -0.1): zero gradient, strictly negative below -0.1, so held.
        let mut g2 = Graph::new();
        let x2 = g2.var(Var::X);
        let floor = g2.constant(-0.1);
        let neg_plateau = g2.bin(BinOp::Max, x2, floor);
        let k2 = g2.constant(1e-90);
        let root2 = g2.bin(BinOp::Mul, k2, neg_plateau);
        let fix_neg_plateau = Arc::new(Tape::new(&g2, root2));

        let setup = make_box_setup(vec![field_fix("pos_plateau", fix_pos_plateau), field_fix("neg_plateau", fix_neg_plateau)], plane_x_ge(1.0, 1.0));
        let ctx = Ctx::new(0.0, vec![]);
        let st = Study::new(&setup, &ctx).unwrap();
        let holds = Holds {
            clamps: vec![],
            film_points: vec![],
            held_parts: vec![held_part(st.ne, 0, 0, vec![]), held_part(st.ne, 1, 1, vec![])],
            field: vec![0, 1],
            shared_free: vec![0, 0],
            tables: std::collections::HashMap::new(),
            notes: vec![],
        };
        assert_eq!(holds.held_free_at(&st, 0, 0, [0.5, 0.0, 0.0]), Some(0), "positive flat plateau 1e-91 must be free");
        assert_eq!(holds.held_free_at(&st, 0, 0, [0.0, 0.0, 0.0]), None, "zero is held");
        assert_eq!(holds.held_free_at(&st, 0, 0, [-0.5, 0.0, 0.0]), None, "negative is held");
        assert_eq!(holds.held_free_at(&st, 1, 0, [-0.5, 0.0, 0.0]), None, "negative flat plateau -1e-91 must be held");
        assert_eq!(holds.held_free_at(&st, 1, 0, [0.5, 0.0, 0.0]), Some(1), "positive side of neg_plateau is free");
    }

    #[test]
    fn field_holds_rejects_distant_downscaled_fixes_and_guards_mask_capacity() {
        // 33 downscaled fixes at x >= 1.6 must not reach left cells, and on right cells must
        // not overflow the mask.
        let mut fixes = vec![field_fix("local", plane_x_le(-1.0, 1.0))];
        for k in 0..33 {
            fixes.push(field_fix(&format!("far_{k}"), plane_x_ge(1.6, 1e-90)));
        }
        let setup = make_box_setup(fixes, plane_x_ge(-0.5, 1.0));
        let ctx = Ctx::new(0.0, vec![]);
        let st = Study::new(&setup, &ctx).unwrap();
        let (cur, _, _, _) = super::super::classify::classify(&st);
        let cells = super::super::settle::settle(&st, cur, false, false, &[]).unwrap();
        let field: Vec<usize> = (0..setup.fixes.len()).collect();
        let mut held_parts = Vec::new();
        let tables = field_holds(&st, &cells, &field, &mut held_parts).expect("33 downscaled distant + 1 local fix must succeed");

        let mut saw_left = false;
        let mut saw_right = false;
        for (ci, table) in &tables {
            let (ctr, _) = place(&st.grid, &cells.classified[*ci]);
            if ctr[0] < -1.0 {
                saw_left = true;
                assert_eq!(table.fixes, vec![0], "distant downscaled fixes leaked into left cell at {ctr:?}: {:?}", table.fixes);
            } else if ctr[0] > 1.0 {
                saw_right = true;
                assert_eq!(table.fixes.len(), 33, "all 33 local right fixes must be tracked cleanly in cell {ctr:?}");
            }
        }
        assert!(saw_left && saw_right, "expected both left and right held cells");

        let too_many: Vec<Fix> = (0..=MAX_CELL_FIXES).map(|k| field_fix(&format!("f_{k}"), plane_x_le(-1.0, 1.0))).collect();
        let setup_over = make_box_setup(too_many, plane_x_ge(1.0, 1.0));
        let st_over = Study::new(&setup_over, &ctx).unwrap();
        let (cur_over, _, _, _) = super::super::classify::classify(&st_over);
        let cells_over = super::super::settle::settle(&st_over, cur_over, false, false, &[]).unwrap();
        let field_over: Vec<usize> = (0..setup_over.fixes.len()).collect();
        let mut parts_over = Vec::new();
        let err = field_holds(&st_over, &cells_over, &field_over, &mut parts_over).err().expect("exceeding MAX_CELL_FIXES must return an error");
        assert!(err.to_string().contains("supported in one cell"), "unexpected error: {err}");
    }

    #[test]
    fn field_holds_guards_many_distinct_crossing_planes_in_one_sample() {
        // 33 distinct crossing planes in one sample must error, not enumerate 2^33 subsets.
        let mut fixes = vec![field_fix("local", plane_x_le(-1.0, 1.0))];
        for k in 0..33 {
            fixes.push(field_fix(&format!("step_{k}"), plane_x_ge(1.5 + 0.001 * k as f64, 1.0)));
        }
        let setup = make_box_setup(fixes, plane_x_ge(-0.5, 1.0));
        let ctx = Ctx::new(0.0, vec![]);
        let st = Study::new(&setup, &ctx).unwrap();
        let (cur, _, _, _) = super::super::classify::classify(&st);
        let cells = super::super::settle::settle(&st, cur, false, false, &[]).unwrap();
        let field: Vec<usize> = (0..setup.fixes.len()).collect();
        let mut held_parts = Vec::new();
        let err = field_holds(&st, &cells, &field, &mut held_parts).err().expect("33 distinct crossing planes in one sample must return a clean error");
        assert!(err.to_string().contains("distinct field-fix boundaries"), "unexpected error: {err}");
    }

    #[test]
    fn owns_and_on_face_are_scale_invariant_on_sample_faces() {
        let g = [0.0, 1.0, 0.0, 0.0];
        let sub = 0.25;
        let q = [1.0 + 1e-15, 0.0, 0.0];
        let m_same = [1e-15, 1.0, 0.0, 0.0];
        let m_zero = [0.0, 1.0, 0.0, 0.0];
        for scale in [1e-90, 1.0, 1e90] {
            let r_same = [1e-15 * scale, scale, 0.0, 0.0];
            assert!(on_face(q, &g, &r_same, &m_same, sub), "scale {scale:e}: coincident face with float rounding must be on_face");
            let r_lip = [0.01 * scale, scale, 0.0, 0.0];
            assert!(!on_face(q, &g, &r_lip, &m_zero, sub), "scale {scale:e}: 0.01 mm free lip must not be dropped as on_face");
        }

        // Region faces x = -0.5 + 1e-13 and y = 1e-13 lie on sample faces (h 1, sub 0.25).
        let region_box = |scale: f64| -> Arc<Tape> {
            let mut gr = Graph::new();
            let (x, y) = (gr.var(Var::X), gr.var(Var::Y));
            let (cx, cy) = (gr.constant(-0.5 + 1e-13), gr.constant(1e-13));
            let (dx, dy) = (gr.bin(BinOp::Sub, x, cx), gr.bin(BinOp::Sub, y, cy));
            let m = gr.bin(BinOp::Max, dx, dy);
            let k = gr.constant(scale);
            let root = gr.bin(BinOp::Mul, k, m);
            Arc::new(Tape::new(&gr, root))
        };
        let measure = |scale: f64| -> (f64, f64) {
            let setup = make_box_setup(vec![field_fix("box", region_box(scale))], plane_x_ge(1.0, 1.0));
            let ctx = Ctx::new(0.0, vec![]);
            let st = Study::new(&setup, &ctx).unwrap();
            let (cur, _, _, _) = super::super::classify::classify(&st);
            let cells = super::super::settle::settle(&st, cur, false, false, &[]).unwrap();
            let mut held_parts = Vec::new();
            field_holds(&st, &cells, &[0], &mut held_parts).expect("field_holds must succeed");
            let area: f64 = held_parts.iter().flat_map(|p| &p.traces).map(|t| t.w).sum();
            let vol: f64 = held_parts.iter().map(|p| p.vol).sum();
            (area, vol)
        };
        let (base_area, base_vol) = measure(1.0);
        // x = -0.5 face (2.0) + y = 0 face (3.0).
        assert!((base_area - 5.0).abs() < 1e-6, "unit-scale traced area {base_area} vs 5.0");
        assert!((base_vol - 3.0).abs() < 1e-6, "unit-scale held volume {base_vol} vs 3.0");
        for scale in [1e-90, 1e90] {
            let (area, vol) = measure(scale);
            assert!((area - base_area).abs() < 1e-9, "scale {scale:e}: traced area {area} vs {base_area}");
            assert!((vol - base_vol).abs() < 1e-9, "scale {scale:e}: held volume {vol} vs {base_vol}");
        }
    }

    /// Tagged box rotated by `angle_z` about z.
    fn tagged_box(lo: V3, hi: V3, angle_z: f64) -> Arc<Tape> {
        let mut g = Graph::new();
        let (x, y, z) = (g.var(Var::X), g.var(Var::Y), g.var(Var::Z));
        let (rx, ry) = if angle_z == 0.0 {
            (x, y)
        } else {
            let (c, s) = (g.constant(angle_z.cos()), g.constant(angle_z.sin()));
            let cx = g.bin(BinOp::Mul, c, x);
            let sy = g.bin(BinOp::Mul, s, y);
            let rx = g.bin(BinOp::Add, cx, sy);
            let sx = g.bin(BinOp::Mul, s, x);
            let cy = g.bin(BinOp::Mul, c, y);
            let ry = g.bin(BinOp::Sub, cy, sx);
            (rx, ry)
        };
        let mut axis_sdf = |v, a: f64, b: f64| {
            let mid = g.constant(0.5 * (a + b));
            let half = g.constant(0.5 * (b - a));
            let d = g.bin(BinOp::Sub, v, mid);
            let ad = g.un(UnOp::Abs, d);
            g.bin(BinOp::Sub, ad, half)
        };
        let dx = axis_sdf(rx, lo[0], hi[0]);
        let dy = axis_sdf(ry, lo[1], hi[1]);
        let dz = axis_sdf(z, lo[2], hi[2]);
        let m = g.bin(BinOp::Max, dx, dy);
        let root = g.bin(BinOp::Max, m, dz);
        let tagged = g.tag("bar", root);
        Arc::new(Tape::new(&g, tagged))
    }

    fn make_setup(physics: Physics, shape: Arc<Tape>, coef_val: f64, lo: V3, hi: V3, h: f64, fixes: Vec<Fix>, loads: Vec<Load>) -> Setup {
        let mut gc = Graph::new();
        let coef = gc.constant(coef_val);
        Setup {
            physics,
            shape,
            coef: Arc::new(Tape::new(&gc, coef)),
            coef_const: Some(coef_val),
            nu: None,
            strength: None,
            body: None,
            fixes,
            loads,
            lo,
            hi,
            h,
            pressure_grid: h,
            tol: 1e-10,
            support_margin: 0.0,
            modes: 0,
            density: None,
            transient: None,
            split_as: None,
            both_ways: false,
        }
    }

    #[test]
    fn film_facets_clip_to_cells_and_land_over_absorbed_slivers_with_exact_area() {
        // x in [4.0, 4.014] is a sliver absorbed into its neighbour; y, z = +-1.2 lie off the cell planes.
        let shape = tagged_box([0.0, -1.2, -1.2], [4.014, 1.2, 1.2], 0.0);
        let ctx = Ctx::new(0.0, vec![]);
        let h_film = 0.001; // 1000 W/(m^2 K) in W/(mm^2 K)
        let ambient = 120.0;
        let cold = Fix {
            boundary: Boundary::Support,
            name: "cold".into(),
            region: RegionSel::Field(plane_x_le(0.1, 1.0)),
            dofs: [true, false, false],
            value: [Held::Number(20.0), Held::Number(0.0), Held::Number(0.0)],
            film: None,
            normal: false,
            free: vec![],
            rigid: false,
        };
        let side_film = Fix {
            boundary: Boundary::Unspecified,
            name: "side".into(),
            region: RegionSel::Face { shape: shape.clone(), tag: 0, normal: Some([0.0, 1.0, 0.0]), depth: 0.05 },
            dofs: [true, false, false],
            value: [Held::Number(ambient), Held::Number(0.0), Held::Number(0.0)],
            film: Some(h_film),
            normal: false,
            free: vec![],
            rigid: false,
        };
        let setup = make_setup(Physics::Heat, shape.clone(), 0.1, [-0.5, -1.5, -1.5], [4.5, 1.5, 1.5], 0.5, vec![cold, side_film], vec![]);
        let st = Study::new(&setup, &ctx).unwrap();
        let (cur, _, _, _) = super::super::classify::classify(&st);
        let cells = super::super::settle::settle(&st, cur, false, false, &[]).unwrap();
        assert!(!cells.slivers.taken.is_empty(), "expected x in [4.0, 4.014] slivers to be absorbed");
        assert!(cells.slivers.left.is_empty(), "expected no dropped slivers");

        let mut surf = Surfaces::new(&st, &cells);
        let holds = hold_fixes(&st, &cells, &mut surf).unwrap();
        let (facets, samples) = surf.sampled(&st, false);
        let active_area: f64 = facets.iter().zip(setup.fixes[1].region.on_surface(&ctx, facets, samples, st.h)).filter(|(_, w)| w.0 > 0.0).map(|(f, w)| f.area * w.0).sum();
        let film_clamps: Vec<&Clamp> = holds.clamps.iter().filter(|cl| cl.fix == 1).collect();
        let clamped_area: f64 = film_clamps.iter().map(|cl| cl.vol).sum();
        let total_kh: f64 = film_clamps.iter().flat_map(|cl| cl.t.kh.iter()).sum();
        let total_gu: f64 = film_clamps.iter().flat_map(|cl| cl.t.gu.iter()).sum();
        assert!((clamped_area - active_area).abs() < 1e-11 * active_area, "film area conservation: {clamped_area} vs {active_area}");
        assert!((total_kh - h_film * active_area).abs() < 1e-11 * h_film * active_area, "conductance conservation: {total_kh} vs {}", h_film * active_area);
        assert!(
            (total_gu - h_film * ambient * active_area).abs() < 1e-11 * h_film * ambient * active_area,
            "ambient flux conservation: {total_gu} vs {}",
            h_film * ambient * active_area
        );
        // Exact 1st and 2nd moments for a linear T across cell planes and absorbed slivers.
        let lin_t = |p: V3| 1.0 + 2.0 * p[0] - 3.0 * p[1] + 4.0 * p[2];
        let mut want_m1 = [0.0; 3];
        let mut want_t2 = 0.0;
        for (f, w) in facets.iter().zip(setup.fixes[1].region.on_surface(&ctx, facets, samples, st.h)).filter(|(_, w)| w.0 > 0.0) {
            for (pt, wt) in six_points(f) {
                let wt = wt * w.0;
                for a in 0..3 {
                    want_m1[a] += wt * pt[a];
                }
                let tv = lin_t(pt);
                want_t2 += wt * tv * tv;
            }
        }
        let mut got_m1 = [0.0; 3];
        let mut got_t2 = 0.0;
        for cl in &film_clamps {
            let (ctr, size) = place(&st.grid, &cells.classified[cl.cell]);
            let corners: [V3; 8] = std::array::from_fn(|k| at_xi(ctr, size, crate::element::signs(k)));
            let tv: [f64; 8] = corners.map(lin_t);
            for i in 0..8 {
                for a in 0..3 {
                    got_m1[a] += cl.t.gu[i] * corners[i][a] / (h_film * ambient);
                }
                for j in 0..8 {
                    got_t2 += tv[i] * cl.t.kh[i * 8 + j] * tv[j] / h_film;
                }
            }
        }
        for a in 0..3 {
            assert!((got_m1[a] - want_m1[a]).abs() < 1e-10 * active_area.max(1.0), "axis {a} flux centroid mismatch: {} vs {}", got_m1[a], want_m1[a]);
        }
        assert!((got_t2 - want_t2).abs() < 1e-10 * want_t2, "linear-field film quadratic energy mismatch: {got_t2} vs {want_t2}");
        // The geometry must exercise both: sliver points plain `surface_cell` misses, and a
        // 1-point facet rule's 2nd-moment error.
        let classified_at = |idx: [i64; 3]| cells.classified_at(&st, idx);
        let finest = cells.classified.iter().map(|c| c.level).max().unwrap_or(0);
        let mut sliver_pts = 0usize;
        for &(_, ci, p) in holds.film_points.iter().filter(|&&(fi, _, p)| fi == 1 && p[0] > 4.0) {
            sliver_pts += 1;
            assert!(
                crate::occupancy::surface_cell(&cells.classified, &classified_at, &st.grid, finest, p, [0.0, 1.0, 0.0], &|_| true).is_none(),
                "plain surface_cell without taken must miss side-face point {p:?} over absorbed sliver"
            );
            let (ctr, size) = place(&st.grid, &cells.classified[ci]);
            assert!((p[0] - ctr[0]) * 2.0 / size > 1.0, "sliver point {p:?} must map to host cell with xi[0] > 1");
        }
        assert!(sliver_pts > 0, "expected film quadrature points over absorbed sliver x > 4.0");
        let mut old_t2 = 0.0;
        for (f, w) in facets.iter().zip(setup.fixes[1].region.on_surface(&ctx, facets, samples, st.h)).filter(|(_, w)| w.0 > 0.0) {
            if let Some((ci, xi)) = crate::occupancy::surface_cell(&cells.classified, &classified_at, &st.grid, finest, w.1, f.normal, &|_| true) {
                let area = f.area * w.0;
                let (ctr, size) = place(&st.grid, &cells.classified[ci]);
                let t_at: f64 = (0..8).map(|k| shape_n(k, xi) * lin_t(at_xi(ctr, size, crate::element::signs(k)))).sum();
                old_t2 += area * t_at * t_at;
            }
        }
        assert!((old_t2 - want_t2).abs() > 1e-4 * want_t2, "test case must show quadratic-energy error under 1-point rule: old={old_t2}, want={want_t2}");

        let measure_partial = |scale: f64| -> f64 {
            let f = Fix {
                boundary: Boundary::Unspecified,
                name: "partial".into(),
                region: RegionSel::Field(plane_x_ge(1.37, scale)),
                dofs: [true, false, false],
                value: [Held::Number(ambient), Held::Number(0.0), Held::Number(0.0)],
                film: Some(h_film),
                normal: false,
                free: vec![],
                rigid: false,
            };
            let s = make_setup(Physics::Heat, shape.clone(), 0.1, [-0.5, -1.5, -1.5], [4.5, 1.5, 1.5], 0.5, vec![f], vec![]);
            let st = Study::new(&s, &ctx).unwrap();
            let (cur, _, _, _) = super::super::classify::classify(&st);
            let cells = super::super::settle::settle(&st, cur, false, false, &[]).unwrap();
            let mut surf = Surfaces::new(&st, &cells);
            let holds = hold_fixes(&st, &cells, &mut surf).unwrap();
            holds.clamps.iter().filter(|cl| cl.fix == 0).map(|cl| cl.vol).sum()
        };
        // Scales stay above `RegionSel::on_surface`'s tie, 1e-9 * h.
        let base = measure_partial(1.0);
        for scale in [1e-4, 1e4, 1e90] {
            let got = measure_partial(scale);
            assert!((got - base).abs() < 1e-9 * base, "scale {scale:e}: partial film area {got} vs {base}");
        }

        let end_film = Fix {
            boundary: Boundary::Unspecified,
            name: "end".into(),
            region: RegionSel::Face { shape: shape.clone(), tag: 0, normal: Some([1.0, 0.0, 0.0]), depth: 0.05 },
            dofs: [true, false, false],
            value: [Held::Number(ambient), Held::Number(0.0), Held::Number(0.0)],
            film: Some(h_film),
            normal: false,
            free: vec![],
            rigid: false,
        };
        let cold2 = Fix {
            boundary: Boundary::Support,
            name: "cold".into(),
            region: RegionSel::Field(plane_x_le(0.1, 1.0)),
            dofs: [true, false, false],
            value: [Held::Number(20.0), Held::Number(0.0), Held::Number(0.0)],
            film: None,
            normal: false,
            free: vec![],
            rigid: false,
        };
        let end_setup = make_setup(Physics::Heat, shape, 0.1, [-0.5, -1.5, -1.5], [4.5, 1.5, 1.5], 0.5, vec![cold2, end_film], vec![]);
        let sol = crate::solve(&end_setup, &ctx).unwrap();
        let r0 = sol.report.reactions[0].1[0];
        let r1 = sol.report.reactions[1].1[0];
        assert!((r0 + r1).abs() < 1e-7 * r1.abs(), "heat imbalance: {r0} + {r1}");
        let area = sol.report.fix_footprints[1].as_ref().unwrap().area;
        let want_q = 100.0 / ((4.014 - 0.1) / (0.1 * 2.4 * 2.4) + 1.0 / (h_film * area));
        assert!((r1 / want_q - 1.0).abs() < 1e-3, "1D heat flux {r1} vs {want_q}");
        let t_mid = sol.value_at([3.99, 0.0, 0.0]).unwrap()[0];
        let t_edge = sol.value_at([3.99, 1.18, 1.18]).unwrap()[0];
        assert!((t_edge - t_mid).abs() < 2e-2 * (t_mid - 20.0), "off-grid end face temperature drift: mid={t_mid}, edge={t_edge}");
    }

    #[test]
    fn face_fix_clips_to_cells_and_lands_over_absorbed_slivers_with_exact_reaction() {
        // x in [4.0, 4.014] is absorbed; the y = -1.2 face fix spans cell planes and the sliver.
        let shape = tagged_box([0.0, -1.2, -1.2], [4.014, 1.2, 1.2], 0.0);
        let ctx = Ctx::new(0.0, vec![]);
        let face_fix = Fix {
            boundary: Boundary::Support,
            name: "bottom".into(),
            region: RegionSel::Face { shape: shape.clone(), tag: 0, normal: Some([0.0, -1.0, 0.0]), depth: 0.05 },
            dofs: [true, true, true],
            value: [Held::Number(0.0), Held::Number(0.0), Held::Number(0.0)],
            film: None,
            normal: false,
            free: vec![],
            rigid: false,
        };
        let mut gt = Graph::new();
        let top_p = gt.constant(-10.0);
        let load = Load {
            name: "pull".into(),
            region: RegionSel::Face { shape: shape.clone(), tag: 0, normal: Some([0.0, 1.0, 0.0]), depth: 0.05 },
            total: [0.0; 3],
            total_t: None,
            pressure: Some(Arc::new(Tape::new(&gt, top_p))),
            torque: None,
        };
        let setup = make_setup(Physics::Elastic { nu: 0.0 }, shape.clone(), 1000.0, [-0.5, -1.5, -1.5], [4.5, 1.5, 1.5], 0.5, vec![face_fix], vec![load]);
        let st = Study::new(&setup, &ctx).unwrap();
        let (cur, _, _, _) = super::super::classify::classify(&st);
        let cells = super::super::settle::settle(&st, cur, false, false, &[]).unwrap();
        assert!(!cells.slivers.taken.is_empty(), "expected x in [4.0, 4.014] slivers to be absorbed");
        assert!(cells.slivers.left.is_empty(), "expected no dropped slivers");

        let mut surf = Surfaces::new(&st, &cells);
        let holds = hold_fixes(&st, &cells, &mut surf).unwrap();
        let (facets, samples) = surf.sampled(&st, false);
        let active_area: f64 = facets.iter().zip(setup.fixes[0].region.on_surface(&ctx, facets, samples, st.h)).filter(|(_, w)| w.0 > 0.0).map(|(f, w)| f.area * w.0).sum();
        let traced_area: f64 = holds.held_parts.iter().filter(|p| p.fix == 0).flat_map(|p| &p.traces).map(|t| t.w).sum();
        assert!((traced_area - active_area).abs() < 1e-11 * active_area, "face fix area conservation: {traced_area} vs {active_area}");
        let classified_at = |idx: [i64; 3]| cells.classified_at(&st, idx);
        let finest = cells.classified.iter().map(|c| c.level).max().unwrap_or(0);
        let mut sliver_traces = 0usize;
        for part in holds.held_parts.iter().filter(|p| p.fix == 0) {
            let (ctr, size) = place(&st.grid, &cells.classified[part.cell]);
            for t in part.traces.iter().filter(|t| t.xi[0] > 1.0) {
                sliver_traces += 1;
                let p = at_xi(ctr, size, t.xi);
                assert!(
                    crate::occupancy::surface_cell(&cells.classified, &classified_at, &st.grid, finest, p, [0.0, -1.0, 0.0], &|_| true).is_none(),
                    "plain surface_cell without taken must miss side-face point {p:?} over absorbed sliver"
                );
            }
        }
        assert!(sliver_traces > 0, "expected face fix traces over absorbed sliver to map into host cell with xi[0] > 1.0");

        let sol = crate::solve(&setup, &ctx).unwrap();
        let applied = sol.report.applied[0].1;
        let react = sol.report.reactions[0].1;
        let err = v3::norm(v3::add(applied, react)) / v3::norm(applied);
        assert!(err < 1e-7, "face fix reaction imbalance {err:e}: applied={applied:?}, react={react:?}");
        let uy_mid = sol.value_at([2.0, 1.2, 0.0]).unwrap()[1];
        let uy_sliver = sol.value_at([3.99, 1.2, 0.0]).unwrap()[1];
        assert!((uy_mid - 0.024).abs() < 1e-4, "mid uy {uy_mid} vs 0.024");
        assert!((uy_sliver - 0.024).abs() < 2e-4, "sliver-edge uy {uy_sliver} vs 0.024");

        let cold = Fix {
            boundary: Boundary::Support,
            name: "cold".into(),
            region: RegionSel::Field(plane_x_le(0.1, 1.0)),
            dofs: [true, false, false],
            value: [Held::Number(20.0), Held::Number(0.0), Held::Number(0.0)],
            film: None,
            normal: false,
            free: vec![],
            rigid: false,
        };
        let hot_face = Fix {
            boundary: Boundary::Support,
            name: "hot".into(),
            region: RegionSel::Face { shape: shape.clone(), tag: 0, normal: Some([1.0, 0.0, 0.0]), depth: 0.05 },
            dofs: [true, false, false],
            value: [Held::Number(120.0), Held::Number(0.0), Held::Number(0.0)],
            film: None,
            normal: false,
            free: vec![],
            rigid: false,
        };
        let heat_setup = make_setup(Physics::Heat, shape, 0.1, [-0.5, -1.5, -1.5], [4.5, 1.5, 1.5], 0.5, vec![cold, hot_face], vec![]);
        let hsol = crate::solve(&heat_setup, &ctx).unwrap();
        let hr0 = hsol.report.reactions[0].1[0];
        let hr1 = hsol.report.reactions[1].1[0];
        assert!((hr0 + hr1).abs() < 1e-7 * hr1.abs(), "thermal face fix imbalance: {hr0} + {hr1}");
        let want_cond = 0.1 * (2.4 * 2.4) * 100.0 / (4.014 - 0.1);
        assert!((hr1 / want_cond - 1.0).abs() < 1e-2, "1D conduction {hr1} vs {want_cond}");
        let want_t = 20.0 + 100.0 * (3.99 - 0.1) / (4.014 - 0.1);
        let ht_mid = hsol.value_at([3.99, 0.0, 0.0]).unwrap()[0];
        let ht_off = hsol.value_at([3.99, 0.9, 0.0]).unwrap()[0];
        assert!((ht_mid - want_t).abs() < 0.5, "held face mid temp {ht_mid} vs {want_t}");
        assert!((ht_off - ht_mid).abs() < 1e-2 * (ht_mid - 20.0), "held face off-grid drift: mid={ht_mid}, off={ht_off}");

        let tilted = tagged_box([-1.7, -0.9, -0.9], [1.7, 0.9, 0.9], 15f64.to_radians());
        let n_tilted = [15f64.to_radians().cos(), 15f64.to_radians().sin(), 0.0];
        let tilted_fix = Fix {
            boundary: Boundary::Support,
            name: "end_fix".into(),
            region: RegionSel::Face { shape: tilted.clone(), tag: 0, normal: Some(n_tilted), depth: 0.05 },
            dofs: [true, false, false],
            value: [Held::Number(100.0), Held::Number(0.0), Held::Number(0.0)],
            film: None,
            normal: false,
            free: vec![],
            rigid: false,
        };
        let tilted_film = Fix {
            boundary: Boundary::Unspecified,
            name: "other_film".into(),
            region: RegionSel::Face { shape: tilted.clone(), tag: 0, normal: Some(n_tilted.map(|v| -v)), depth: 0.05 },
            dofs: [true, false, false],
            value: [Held::Number(20.0), Held::Number(0.0), Held::Number(0.0)],
            film: Some(0.001),
            normal: false,
            free: vec![],
            rigid: false,
        };
        let t_setup = make_setup(Physics::Heat, tilted, 0.1, [-2.5, -2.5, -1.5], [2.5, 2.5, 1.5], 0.5, vec![tilted_fix, tilted_film], vec![]);
        let t_st = Study::new(&t_setup, &ctx).unwrap();
        let (cur, _, _, _) = super::super::classify::classify(&t_st);
        let t_cells = super::super::settle::settle(&t_st, cur, false, false, &[]).unwrap();
        let mut t_surf = Surfaces::new(&t_st, &t_cells);
        let t_holds = hold_fixes(&t_st, &t_cells, &mut t_surf).unwrap();
        let (t_facets, t_samples) = t_surf.sampled(&t_st, false);
        let want_fix: f64 = t_facets.iter().zip(t_setup.fixes[0].region.on_surface(&ctx, t_facets, t_samples, t_st.h)).filter(|(_, w)| w.0 > 0.0).map(|(f, w)| f.area * w.0).sum();
        let got_fix: f64 = t_holds.held_parts.iter().filter(|p| p.fix == 0).flat_map(|p| &p.traces).map(|t| t.w).sum();
        assert!((got_fix - want_fix).abs() < 1e-11 * want_fix, "tilted face fix area: {got_fix} vs {want_fix}");
        let want_film: f64 = t_facets.iter().zip(t_setup.fixes[1].region.on_surface(&ctx, t_facets, t_samples, t_st.h)).filter(|(_, w)| w.0 > 0.0).map(|(f, w)| f.area * w.0).sum();
        let got_film: f64 = t_holds.clamps.iter().filter(|cl| cl.fix == 1).map(|cl| cl.vol).sum();
        assert!((got_film - want_film).abs() < 1e-11 * want_film, "tilted film area: {got_film} vs {want_film}");
    }

    #[test]
    fn contact_per_point_volume_projection_and_sharp_edge_normal() {
        // 45° box; with u_x = 0.01 x held, contact u . n = 0 forces u_y = -0.01 x at every
        // quadrature point, not the facet centroid's.
        let ctx = Ctx::new(0.0, vec![]);
        let angle = std::f64::consts::FRAC_PI_4;
        let shape = tagged_box([-1.0, -1.0, -0.5], [1.0, 1.0, 0.5], angle);
        let inv_s2 = std::f64::consts::FRAC_1_SQRT_2;
        let n_plus = [inv_s2, inv_s2, 0.0];

        let ux_tape = {
            let mut g = Graph::new();
            let x = g.var(Var::X);
            let k = g.constant(0.01);
            let root = g.bin(BinOp::Mul, k, x);
            Arc::new(Tape::new(&g, root))
        };
        let all_x = {
            let mut g = Graph::new();
            let c = g.constant(-1.0);
            Arc::new(Tape::new(&g, c))
        };
        let make_z_hold = || Fix {
            boundary: Boundary::Support,
            name: "z_hold".into(),
            region: RegionSel::Field(all_x.clone()),
            dofs: [false, false, true],
            value: [Held::Number(0.0), Held::Number(0.0), Held::Number(0.0)],
            film: None,
            normal: false,
            free: vec![],
            rigid: false,
        };
        let x_vol = Fix {
            boundary: Boundary::Support,
            name: "x_vol".into(),
            region: RegionSel::Field(all_x.clone()),
            dofs: [true, false, false],
            value: [Held::Field(ux_tape.clone()), Held::Number(0.0), Held::Number(0.0)],
            film: None,
            normal: false,
            free: vec![],
            rigid: false,
        };
        let make_contact = || Fix {
            boundary: Boundary::Support,
            name: "contact".into(),
            region: RegionSel::Face { shape: shape.clone(), tag: 0, normal: Some(n_plus), depth: 0.05 },
            dofs: [true, true, true],
            value: [Held::Number(0.0), Held::Number(0.0), Held::Number(0.0)],
            film: None,
            normal: true,
            free: vec![],
            rigid: false,
        };
        let setup = make_setup(Physics::Elastic { nu: 0.0 }, shape.clone(), 1000.0, [-2.0, -2.0, -1.0], [2.0, 2.0, 1.0], 0.5, vec![make_z_hold(), x_vol, make_contact()], vec![]);
        let st = Study::new(&setup, &ctx).unwrap();
        let (cur, _, _, _) = super::super::classify::classify(&st);
        let cells = super::super::settle::settle(&st, cur, false, false, &[]).unwrap();
        let mut surf = Surfaces::new(&st, &cells);
        let holds = hold_fixes(&st, &cells, &mut surf).unwrap();
        let (facets, samples) = surf.sampled(&st, false);
        let active_area: f64 = facets.iter().zip(setup.fixes[2].region.on_surface(&ctx, facets, samples, st.h)).filter(|(_, w)| w.0 > 0.0).map(|(f, w)| f.area * w.0).sum();
        let traced_area: f64 = holds.held_parts.iter().filter(|p| p.fix == 2).flat_map(|p| &p.traces).map(|t| t.w).sum();
        assert!((traced_area - active_area).abs() < 1e-4 * active_area, "contact area mismatch: {traced_area} vs {active_area}");
        let mut checked = 0usize;
        for part in holds.held_parts.iter().filter(|p| p.fix == 2) {
            let (ctr, size) = place(&st.grid, &cells.classified[part.cell]);
            for t in &part.traces {
                checked += 1;
                let p = at_xi(ctr, size, t.xi);
                assert!(v3::dot(t.n, n_plus) > ON_SURFACE, "contact trace normal flipped near edge: {:?}", t.n);
                assert!(t.p[0][0].abs() < 1e-12 && (t.p[1][1] - 1.0).abs() < 1e-12 && t.p[2][2].abs() < 1e-12, "expected y-only projector, got {:?}", t.p);
                let want_uy = -0.01 * p[0];
                assert!((t.v[1] - want_uy).abs() < 1e-10, "at p={p:?}: expected v[1]={want_uy}, got {}", t.v[1]);
            }
        }
        assert!(checked > 0);
        let sol = crate::solve(&setup, &ctx).unwrap();
        for x in [0.3, 0.7, 1.1] {
            let y = std::f64::consts::SQRT_2 - x - 0.02;
            let u = sol.value_at([x, y, 0.0]).unwrap();
            assert!((u[0] - 0.01 * x).abs() < 1e-4, "u_x at ({x},{y}): {} vs {}", u[0], 0.01 * x);
            assert!((u[1] - (-0.01 * x)).abs() < 2e-4, "u_y at ({x},{y}): {} vs {}", u[1], -0.01 * x);
        }

        // Near sharp edges, points keep the facet's own normal and lose no area.
        let box_shape = tagged_box([0.0, -1.0, -1.0], [2.0, 1.0, 1.0], 0.0);
        let box_contact = Fix {
            boundary: Boundary::Support,
            name: "top_contact".into(),
            region: RegionSel::Face { shape: box_shape.clone(), tag: 0, normal: Some([0.0, 1.0, 0.0]), depth: 0.05 },
            dofs: [true, true, true],
            value: [Held::Number(0.0), Held::Number(0.0), Held::Number(0.0)],
            film: None,
            normal: true,
            free: vec![],
            rigid: false,
        };
        let box_setup = make_setup(Physics::Elastic { nu: 0.0 }, box_shape, 1000.0, [-0.5, -1.5, -1.5], [2.5, 1.5, 1.5], 0.5, vec![box_contact], vec![]);
        let bst = Study::new(&box_setup, &ctx).unwrap();
        let (bcur, _, _, _) = super::super::classify::classify(&bst);
        let bcells = super::super::settle::settle(&bst, bcur, false, false, &[]).unwrap();
        let mut bsurf = Surfaces::new(&bst, &bcells);
        let bholds = hold_fixes(&bst, &bcells, &mut bsurf).unwrap();
        let (bfacets, bsamples) = bsurf.sampled(&bst, false);
        let b_active: f64 = bfacets.iter().zip(box_setup.fixes[0].region.on_surface(&ctx, bfacets, bsamples, bst.h)).filter(|(_, w)| w.0 > 0.0).map(|(f, w)| f.area * w.0).sum();
        let b_traced: f64 = bholds.held_parts.iter().filter(|p| p.fix == 0).flat_map(|p| &p.traces).map(|t| t.w).sum();
        assert!((b_traced - b_active).abs() < 1e-11 * b_active, "sharp-edge contact must conserve area: {b_traced} vs {b_active}");
        for t in bholds.held_parts.iter().filter(|p| p.fix == 0).flat_map(|p| &p.traces) {
            assert!(t.n[1] > ON_SURFACE, "sharp-edge contact trace normal flipped: {:?}", t.n);
        }

        // x <= 0.7 splits contact facets: y-only projector inside, full normal outside.
        let x_half = Fix {
            boundary: Boundary::Support,
            name: "x_half".into(),
            region: RegionSel::Field(plane_x_le(0.7, 1.0)),
            dofs: [true, false, false],
            value: [Held::Field(ux_tape), Held::Number(0.0), Held::Number(0.0)],
            film: None,
            normal: false,
            free: vec![],
            rigid: false,
        };
        let setup_straddle =
            make_setup(Physics::Elastic { nu: 0.0 }, shape.clone(), 1000.0, [-2.0, -2.0, -1.0], [2.0, 2.0, 1.0], 0.5, vec![make_z_hold(), x_half, make_contact()], vec![]);
        let st2 = Study::new(&setup_straddle, &ctx).unwrap();
        let (cur2, _, _, _) = super::super::classify::classify(&st2);
        let cells2 = super::super::settle::settle(&st2, cur2, false, false, &[]).unwrap();
        let mut surf2 = Surfaces::new(&st2, &cells2);
        let holds2 = hold_fixes(&st2, &cells2, &mut surf2).unwrap();
        let (mut inside_ct, mut outside_ct) = (0usize, 0usize);
        for part in holds2.held_parts.iter().filter(|p| p.fix == 2) {
            let (ctr, size) = place(&st2.grid, &cells2.classified[part.cell]);
            for t in &part.traces {
                let p = at_xi(ctr, size, t.xi);
                if p[0] < 0.69 {
                    inside_ct += 1;
                    assert!(t.p[0][0].abs() < 1e-12 && (t.p[1][1] - 1.0).abs() < 1e-12, "inside straddle at {p:?}: {:?}", t.p);
                    assert!((t.v[1] - (-0.01 * p[0])).abs() < 1e-10, "inside straddle v[1] at {p:?}: {}", t.v[1]);
                } else if p[0] > 0.71 {
                    outside_ct += 1;
                    assert!((t.p[0][0] - 0.5).abs() < 1e-6 && (t.p[1][1] - 0.5).abs() < 1e-6, "outside straddle at {p:?}: {:?}", t.p);
                }
            }
        }
        assert!(inside_ct > 0 && outside_ct > 0, "expected straddling traces on both sides: inside={inside_ct}, outside={outside_ct}");
    }

    #[test]
    fn mixed_axis_mask_traces_preserve_per_trace_traction_and_solve() {
        // x held over 99.5% of cell 0, whose y = 0 face gets both (x, y, z) and (y, z)-only
        // traces: unioning their masks would drop the y-only trace (own < MIN_FRACTION).
        let ctx = Ctx::new(0.0, vec![]);
        let shape = tagged_box([0.0, 0.0, 0.0], [2.0, 1.0, 1.0], 0.0);
        let x_vol = Fix {
            boundary: Boundary::Support,
            name: "x_vol".into(),
            region: RegionSel::Field(plane_x_le(0.995, 1.0)),
            dofs: [true, false, false],
            value: [Held::Number(0.0), Held::Number(0.0), Held::Number(0.0)],
            film: None,
            normal: false,
            free: vec![],
            rigid: false,
        };
        let xy_face = Fix {
            boundary: Boundary::Support,
            name: "xy_face".into(),
            region: RegionSel::Face { shape: shape.clone(), tag: 0, normal: Some([0.0, -1.0, 0.0]), depth: 0.05 },
            dofs: [true, true, true],
            value: [Held::Number(0.0), Held::Number(0.0), Held::Number(0.0)],
            film: None,
            normal: false,
            free: vec![],
            rigid: false,
        };
        let pull_tape = {
            let mut gt = Graph::new();
            let p = gt.constant(-10.0);
            Arc::new(Tape::new(&gt, p))
        };
        let pull = Load {
            name: "pull".into(),
            region: RegionSel::Face { shape: shape.clone(), tag: 0, normal: Some([0.0, 1.0, 0.0]), depth: 0.05 },
            total: [0.0; 3],
            total_t: None,
            pressure: Some(pull_tape),
            torque: None,
        };
        let setup = make_setup(Physics::Elastic { nu: 0.0 }, shape, 1000.0, [-0.5, -0.5, -0.5], [2.5, 1.5, 1.5], 1.0, vec![x_vol, xy_face], vec![pull]);
        let st = Study::new(&setup, &ctx).unwrap();
        let (cur, _, _, _) = super::super::classify::classify(&st);
        let cells = super::super::settle::settle(&st, cur, false, false, &[]).unwrap();
        let mut surf = Surfaces::new(&st, &cells);
        let mut holds = hold_fixes(&st, &cells, &mut surf).unwrap();
        let mixed_cell = holds
            .held_parts
            .iter()
            .find(|p| p.fix == 1 && p.traces.iter().any(|t| t.p[0][0] != 0.0 && t.p[1][1] != 0.0) && p.traces.iter().any(|t| t.p[0][0] == 0.0 && t.p[1][1] != 0.0))
            .expect("expected a cell with both (x,y,z) and (y,z)-only traces")
            .cell;
        let face_part = holds.held_parts.iter().find(|p| p.fix == 1 && p.cell == mixed_cell).unwrap();
        let yz_area_before: f64 = face_part.traces.iter().filter(|t| t.p[0][0] == 0.0 && t.p[1][1] != 0.0).map(|t| t.w).sum();
        assert!(yz_area_before > 0.9, "expected yz-only area > 0.9 in mixed cell, got {yz_area_before}");

        let _hc = super::super::held::held_cells(&st, &cells, &mut holds).unwrap();
        let face_part_after = holds.held_parts.iter().find(|p| p.fix == 1 && p.cell == mixed_cell).expect("face fix part after held_cells");
        let yz_wt_after: f64 = face_part_after.traces.iter().filter(|t| t.p[0][0] == 0.0 && t.p[1][1] != 0.0).map(|t| t.wt).sum();
        assert!((yz_wt_after - yz_area_before).abs() < 1e-9, "y-only traces must not be dropped or lose weight: {yz_wt_after} vs {yz_area_before}");

        let sol = crate::solve(&setup, &ctx).unwrap();
        let uy_top = sol.value_at([0.5, 0.99, 0.5]).unwrap()[1];
        let uy_bot = sol.value_at([0.5, 0.01, 0.5]).unwrap()[1];
        assert!((uy_top - 0.01).abs() < 5e-4, "top uy {uy_top} vs 0.01");
        assert!(uy_bot.abs() < 5e-4, "bottom uy {uy_bot} vs 0.0");
    }

    #[test]
    fn nitsche_slivers_gained_consistent_on_refined_and_laminate_hosts() {
        // `held_cells` includes `slivers.gained` unless laminate (as `assemble.rs`), also
        // through a zero-held-volume table entry.
        let ctx = Ctx::new(0.0, vec![]);
        let shape = tagged_box([0.0, 0.0, 0.0], [1.0, 1.0, 1.0], 0.0);
        let hot_face = Fix {
            boundary: Boundary::Support,
            name: "hot".into(),
            region: RegionSel::Face { shape: shape.clone(), tag: 0, normal: Some([1.0, 0.0, 0.0]), depth: 0.05 },
            dofs: [true, false, false],
            value: [Held::Number(100.0), Held::Number(0.0), Held::Number(0.0)],
            film: None,
            normal: false,
            free: vec![],
            rigid: false,
        };
        let setup = make_setup(Physics::Heat, shape, 1.0, [0.0, 0.0, 0.0], [1.0, 1.0, 1.0], 1.0, vec![hot_face], vec![]);
        let st = Study::new(&setup, &ctx).unwrap();
        let (cur, _, _, _) = super::super::classify::classify(&st);
        let mut cells = super::super::settle::settle(&st, cur, false, false, &[]).unwrap();
        assert_eq!(cells.classified.len(), 1);

        let build_clamp_diag = |cells: &Cells, with_table: bool| -> f64 {
            let mut surf = Surfaces::new(&st, cells);
            let mut holds = hold_fixes(&st, cells, &mut surf).unwrap();
            if with_table {
                holds.tables.insert(0, CellHolds { fixes: vec![], pieces: vec![(0, material_of(&cells.classified[0]))], held: vec![], shares: vec![] });
            }
            super::super::held::held_cells(&st, cells, &mut holds).unwrap();
            holds.clamps.iter().find(|cl| cl.cell == 0 && cl.fix == 0).unwrap().t.kh[0]
        };

        let k_no_gain = build_clamp_diag(&cells, false);
        let extra = full_moments().map(|v| 0.5 * v);
        let c0_key = super::super::classify::key(&cells.classified[0]);
        cells.slivers.gained.insert(c0_key, (extra, 0.5));
        let k_gain_no_table = build_clamp_diag(&cells, false);
        let k_gain_with_table = build_clamp_diag(&cells, true);
        assert!((k_gain_no_table - k_no_gain).abs() > 1e-3 * k_no_gain.abs(), "expected gained moments to change isotropic Nitsche terms");
        assert!(
            (k_gain_with_table - k_gain_no_table).abs() < 1e-12 * k_gain_no_table.abs(),
            "zero-held-volume table entry must not drop slivers.gained: {k_gain_with_table} vs {k_gain_no_table}"
        );

        cells.classified[0].lam = Some(Box::new(crate::laminate::Laminate { n: [1.0, 0.0, 0.0], d: Some(0.0), fa: 0.5, a: (1.0, 0.0), b: (10.0, 0.0), yields: None }));
        let k_lam_with_gain = build_clamp_diag(&cells, false);
        cells.slivers.gained.clear();
        let k_lam_no_gain = build_clamp_diag(&cells, false);
        assert!(
            (k_lam_with_gain - k_lam_no_gain).abs() < 1e-12 * k_lam_no_gain.abs(),
            "laminate host must ignore slivers.gained in held_cells: {k_lam_with_gain} vs {k_lam_no_gain}"
        );
    }

    #[test]
    fn film_overlapping_held_temperature_face_preserves_held_temp_and_balance() {
        // A film over the whole surface overlapping a held face: interior T unchanged, reactions
        // balance, and the O(h) weak-BC shift shrinks on refinement.
        let ctx = Ctx::new(0.0, vec![]);
        let shape = tagged_box([0.0, -1.0, -1.0], [4.0, 1.0, 1.0], 0.0);
        let run = |h: f64, overlap: bool| {
            let held_face = Fix {
                boundary: Boundary::Support,
                name: "hot_face".into(),
                region: RegionSel::Face { shape: shape.clone(), tag: 0, normal: Some([-1.0, 0.0, 0.0]), depth: 0.05 },
                dofs: [true, false, false],
                value: [Held::Number(100.0), Held::Number(0.0), Held::Number(0.0)],
                film: None,
                normal: false,
                free: vec![],
                rigid: false,
            };
            let film = Fix {
                boundary: Boundary::Unspecified,
                name: "film".into(),
                region: RegionSel::Field(if overlap { plane_x_le(10.0, 1.0) } else { plane_x_ge(0.05, 1.0) }),
                dofs: [true, false, false],
                value: [Held::Number(20.0), Held::Number(0.0), Held::Number(0.0)],
                film: Some(0.005),
                normal: false,
                free: vec![],
                rigid: false,
            };
            let setup = make_setup(Physics::Heat, shape.clone(), 0.1, [-0.5, -1.5, -1.5], [4.5, 1.5, 1.5], h, vec![held_face, film], vec![]);
            crate::solve(&setup, &ctx).unwrap()
        };
        let sol_coarse = run(0.5, true);
        let sol_no_overlap = run(0.5, false);
        let sol_fine = run(0.25, true);

        for x in [0.5, 2.0, 3.95] {
            let t_ov = sol_coarse.value_at([x, 0.0, 0.0]).unwrap()[0];
            let t_no = sol_no_overlap.value_at([x, 0.0, 0.0]).unwrap()[0];
            assert!((t_ov - t_no).abs() < 0.1, "at x={x}: overlap T={t_ov} drifted from non-overlap T={t_no}");
        }
        let err_coarse = (100.0 - sol_coarse.value_at([0.0, 0.0, 0.0]).unwrap()[0]).abs();
        let err_fine = (100.0 - sol_fine.value_at([0.0, 0.0, 0.0]).unwrap()[0]).abs();
        assert!(err_fine < 0.6 * err_coarse, "expected held-face overlap error to shrink on refinement: coarse={err_coarse}, fine={err_fine}");
        assert!(err_fine < 1.2, "fine held face temperature error too large: {err_fine}");

        for sol in [&sol_coarse, &sol_fine] {
            let r_face = sol.report.reactions[0].1[0];
            let r_film = sol.report.reactions[1].1[0];
            assert!((r_face + r_film).abs() < 1e-7 * r_face.abs(), "thermal reaction imbalance: {r_face} + {r_film}");
        }
    }

    #[test]
    fn contact_partial_corner_and_curved_subsumed_facets_keep_free_pieces() {
        let ctx = Ctx::new(0.0, vec![]);

        // A z = 2 facet with centroid inside `top_part` (x <= 1.60) extends past it: cutting
        // before corner classification must keep the free x > 1.60 contact area.
        let box_shape = tagged_box([0.0, 0.0, 0.0], [2.0, 2.0, 2.0], 0.0);
        let top_part_tape = {
            let mut g = Graph::new();
            let (x, z) = (g.var(Var::X), g.var(Var::Z));
            let c199 = g.constant(1.99);
            let c160 = g.constant(1.60);
            let dz = g.bin(BinOp::Sub, c199, z);
            let dx = g.bin(BinOp::Sub, x, c160);
            let root = g.bin(BinOp::Max, dz, dx);
            Arc::new(Tape::new(&g, root))
        };
        let floor_tape = {
            let mut g = Graph::new();
            let y = g.var(Var::Y);
            let c = g.constant(0.5);
            let root = g.bin(BinOp::Sub, y, c);
            Arc::new(Tape::new(&g, root))
        };
        for (label, uz) in [("corner_differs", -0.01), ("leave_corner_same", 0.0)] {
            let top_part = Fix {
                boundary: Boundary::Support,
                name: "top_part".into(),
                region: RegionSel::Field(top_part_tape.clone()),
                dofs: [false, false, true],
                value: [Held::Number(0.0), Held::Number(0.0), Held::Number(uz)],
                film: None,
                normal: false,
                free: vec![],
                rigid: false,
            };
            let floor = Fix {
                boundary: Boundary::Support,
                name: "floor".into(),
                region: RegionSel::Field(floor_tape.clone()),
                dofs: [true, true, true],
                value: [Held::Number(0.0), Held::Number(0.0), Held::Number(0.0)],
                film: None,
                normal: true,
                free: vec![],
                rigid: false,
            };
            let setup = make_setup(Physics::Elastic { nu: 0.0 }, box_shape.clone(), 1000.0, [-0.5, -0.5, -0.5], [2.5, 2.5, 2.5], 1.0, vec![top_part, floor], vec![]);
            let st = Study::new(&setup, &ctx).unwrap();
            let (cur, _, _, _) = super::super::classify::classify(&st);
            let cells = super::super::settle::settle(&st, cur, false, false, &[]).unwrap();
            let mut surf = Surfaces::new(&st, &cells);
            let holds = hold_fixes(&st, &cells, &mut surf).unwrap();
            let (facets, samples) = surf.sampled(&st, false);
            let w = setup.fixes[1].region.on_surface(&ctx, facets, samples, st.h);
            let has_straddling_centroid_corner = facets
                .iter()
                .zip(&w)
                .any(|(fc, &(reg, q))| reg > 0.0 && fc.normal[2] > 0.9 && eval::eval_point(&top_part_tape, &ctx, q) < 0.0 && fc.corners.iter().any(|c| c[0] > 1.61));
            assert!(has_straddling_centroid_corner, "{label}: test must include a facet whose centroid is inside top_part while extending past x = 1.60");

            let mut top_free_area = 0.0;
            let mut straddle_free_pts = 0usize;
            for part in holds.held_parts.iter().filter(|p| p.fix == 1) {
                let (ctr, size) = place(&st.grid, &cells.classified[part.cell]);
                for t in part.traces.iter().filter(|t| t.n[2] > 0.9) {
                    let p = at_xi(ctr, size, t.xi);
                    assert!(p[0] >= 1.59, "{label}: corner region inside top_part emitted a trace at {p:?}");
                    top_free_area += t.w;
                    if p[0] > 1.60 && p[0] < 1.75 {
                        straddle_free_pts += 1;
                    }
                }
            }
            assert!(straddle_free_pts > 0, "{label}: expected uncovered traces from the straddling facet in x in (1.60, 1.75)");
            assert!((top_free_area - 0.20).abs() < 2e-2, "{label}: uncovered z=2 contact area {top_free_area} vs 0.20");
            if uz != 0.0 {
                let fixes: Vec<&str> = st.s.fixes.iter().map(|f| f.name.as_str()).collect();
                assert!(
                    holds.notes.iter().any(|n| {
                        let text = n.render(&[], &fixes, &[], None);
                        text.contains("contact 'floor' leaves") && text.contains("'top_part'")
                    }),
                    "{label}: expected corner note: {:?}",
                    holds.notes
                );
            } else {
                assert!(holds.notes.is_empty(), "{label}: LeaveCorner must not emit a differing-value note: {:?}", holds.notes);
            }
        }

        // A curved facet whose centroid normal is subsumed by an x-only fix: off-centroid points
        // still keep y-projected traces.
        let cyl_shape = {
            let mut g = Graph::new();
            let (x, y, z) = (g.var(Var::X), g.var(Var::Y), g.var(Var::Z));
            let x2 = g.bin(BinOp::Mul, x, x);
            let y2 = g.bin(BinOp::Mul, y, y);
            let r2 = g.bin(BinOp::Add, x2, y2);
            let r = g.un(UnOp::Sqrt, r2);
            let c1 = g.constant(1.0);
            let dr = g.bin(BinOp::Sub, r, c1);
            let az = g.un(UnOp::Abs, z);
            let c05 = g.constant(0.5);
            let dz = g.bin(BinOp::Sub, az, c05);
            let root = g.bin(BinOp::Max, dr, dz);
            Arc::new(Tape::new(&g, root))
        };
        let all_vol = {
            let mut g = Graph::new();
            let c = g.constant(-1.0);
            Arc::new(Tape::new(&g, c))
        };
        let side_contact_tape = {
            let mut g = Graph::new();
            let (x, z) = (g.var(Var::X), g.var(Var::Z));
            let c05 = g.constant(0.5);
            let dx = g.bin(BinOp::Sub, c05, x);
            let az = g.un(UnOp::Abs, z);
            let c03 = g.constant(0.3);
            let dz = g.bin(BinOp::Sub, az, c03);
            let root = g.bin(BinOp::Max, dx, dz);
            Arc::new(Tape::new(&g, root))
        };
        let x_vol = Fix {
            boundary: Boundary::Support,
            name: "x_vol".into(),
            region: RegionSel::Field(all_vol),
            dofs: [true, false, false],
            value: [Held::Number(0.0), Held::Number(0.0), Held::Number(0.0)],
            film: None,
            normal: false,
            free: vec![],
            rigid: false,
        };
        let cyl_contact = Fix {
            boundary: Boundary::Support,
            name: "cyl_contact".into(),
            region: RegionSel::Field(side_contact_tape),
            dofs: [true, true, true],
            value: [Held::Number(0.0), Held::Number(0.0), Held::Number(0.0)],
            film: None,
            normal: true,
            free: vec![],
            rigid: false,
        };
        let cyl_setup = make_setup(Physics::Elastic { nu: 0.0 }, cyl_shape.clone(), 1000.0, [-1.25, -1.25, -0.75], [1.75, 1.75, 0.75], 1.0, vec![x_vol, cyl_contact], vec![]);
        let cst = Study::new(&cyl_setup, &ctx).unwrap();
        let (ccur, _, _, _) = super::super::classify::classify(&cst);
        let ccells = super::super::settle::settle(&cst, ccur, false, false, &[]).unwrap();
        let mut csurf = Surfaces::new(&cst, &ccells);
        // Centroid on y = 0 (normal exactly +x), 4 of 6 quadrature points off it.
        let a = 0.25f64;
        let corners = [[a.cos(), -a.sin(), -0.2], [a.cos(), a.sin(), -0.2], [1.0, 0.0, 0.2]];
        let n_tri = v3::cross(v3::sub(corners[1], corners[0]), v3::sub(corners[2], corners[0]));
        let n_len = v3::norm(n_tri);
        let sym_facet =
            Facet { at: std::array::from_fn(|k| (corners[0][k] + corners[1][k] + corners[2][k]) / 3.0), normal: n_tri.map(|v| v / n_len), area: 0.5 * n_len, corners, step: 0.5 };
        assert!(sym_facet.at[1].abs() < 1e-15, "symmetric facet centroid must lie on y = 0");
        csurf.facets = Some(vec![sym_facet]);
        let cholds = hold_fixes(&cst, &ccells, &mut csurf).unwrap();
        let (cfacets, csamples) = csurf.sampled(&cst, false);
        let cw = cyl_setup.fixes[1].region.on_surface(&ctx, cfacets, csamples, cst.h);
        assert_eq!(cw.len(), 1);
        assert!((cw[0].0 - 1.0).abs() < 1e-12, "symmetric curved facet must be fully inside contact region");
        let nq = surface_normals(&cyl_shape, &ctx, &[cw[0].1])[0].expect("centroid normal");
        assert!(nq[1].abs() < 1e-12 && nq[2].abs() < 1e-12, "centroid normal must be axis-aligned +x (subsumed): {nq:?}");
        let mut traced_area = 0.0;
        let mut off_axis_traces = 0usize;
        for part in cholds.held_parts.iter().filter(|p| p.fix == 1) {
            let (ctr, size) = place(&cst.grid, &ccells.classified[part.cell]);
            for t in &part.traces {
                traced_area += t.w;
                off_axis_traces += 1;
                assert!(t.p[0][0].abs() < 1e-12 && (t.p[1][1] - 1.0).abs() < 1e-12, "x-held curved contact must project onto y alone: {:?}", t.p);
                let p = at_xi(ctr, size, t.xi);
                assert!(p[1].abs() > 1e-3, "only off-y=0 quadrature points should emit y-projected traces, got {p:?}");
            }
        }
        assert!(off_axis_traces > 0, "curved facet with axis-aligned centroid must emit y-projected traces at off-centroid quadrature points");
        assert!(traced_area > 0.5 * sym_facet.area, "curved contact area dropped: {traced_area} vs {}", sym_facet.area);
    }

    #[test]
    fn contact_60_deg_wedge_keeps_selected_face_normal_across_quadrature_points() {
        let ctx = Ctx::new(0.0, vec![]);
        // 60° wedge: face A y <= 1 and face B (sqrt(3)/2, 1/2) . p <= 1.
        let s3_2 = 0.5 * 3.0f64.sqrt();
        let n_a = [0.0, 1.0, 0.0];
        let n_b = [s3_2, 0.5, 0.0];
        let wedge_shape = {
            let mut g = Graph::new();
            let (x, y, z) = (g.var(Var::X), g.var(Var::Y), g.var(Var::Z));
            let c1 = g.constant(1.0);
            let cm2 = g.constant(-2.0);
            let c05 = g.constant(0.5);
            let fa = g.bin(BinOp::Sub, y, c1);
            let k1 = g.constant(n_b[0]);
            let k2 = g.constant(n_b[1]);
            let kx = g.bin(BinOp::Mul, k1, x);
            let ky = g.bin(BinOp::Mul, k2, y);
            let s = g.bin(BinOp::Add, kx, ky);
            let fb = g.bin(BinOp::Sub, s, c1);
            let fl = g.bin(BinOp::Sub, cm2, x);
            let fbot = g.bin(BinOp::Sub, cm2, y);
            let az = g.un(UnOp::Abs, z);
            let fz = g.bin(BinOp::Sub, az, c05);
            let m1 = g.bin(BinOp::Max, fa, fb);
            let m2 = g.bin(BinOp::Max, m1, fl);
            let m3 = g.bin(BinOp::Max, m2, fbot);
            let root = g.bin(BinOp::Max, m3, fz);
            let tagged = g.tag("wedge", root);
            Arc::new(Tape::new(&g, tagged))
        };

        // A point in face B's region near the edge, facet tilted with dot(n_B, fc.normal) > ON_SURFACE,
        // must recover n_A.
        let edge_x = 1.0 / 3.0f64.sqrt();
        let tilt = 14.4f64.to_radians();
        let tilted_n = [tilt.sin(), tilt.cos(), 0.0];
        assert!(v3::dot(n_b, tilted_n) > 0.69 && v3::dot(n_b, tilted_n) < 0.71, "expected dot ≈ 0.699, got {}", v3::dot(n_b, tilted_n));
        let fc_tilted = Facet {
            at: [edge_x - 0.1, 1.0, 0.0],
            normal: tilted_n,
            area: 0.05,
            corners: [[edge_x - 0.25, 1.0, -0.1], [edge_x + 0.02, 0.99, 0.0], [edge_x - 0.25, 1.0, 0.1]],
            step: 0.25,
        };
        let p_in_b = [edge_x + 0.01, 0.999, 0.0];
        let n_pt = surface_normals(&wedge_shape, &ctx, &[p_in_b])[0];
        assert!(n_pt.is_some_and(|n| v3::dot(n, n_b) > 0.999), "probe point must lie in face B's Voronoi region: {n_pt:?}");
        for face_normal in [Some(n_a), None] {
            let got = contact_normal_at(&wedge_shape, &ctx, p_in_b, fc_tilted.at, n_pt, Some(n_a), &fc_tilted, face_normal);
            assert!(v3::dot(got, n_a) > 0.999, "face_normal={face_normal:?}: expected n_A={n_a:?}, got {got:?}");
        }

        // Tilted past RIM toward B, with no face normal, and a 1/3 step on the crease: still A.
        let tilt_b = 36.6f64.to_radians();
        let fc_near_b = Facet { normal: [tilt_b.sin(), tilt_b.cos(), 0.0], ..fc_tilted };
        assert!(v3::dot(n_a, fc_near_b.normal) < RIM && v3::dot(n_b, fc_near_b.normal) > RIM);
        let got = contact_normal_at(&wedge_shape, &ctx, p_in_b, fc_near_b.at, n_pt, Some(n_a), &fc_near_b, None);
        assert!(v3::dot(got, n_a) > 0.999, "60 deg wedge tag-only tilt must keep n_A={n_a:?}, got {got:?}");
        let p_bis = [edge_x + 0.02, 1.0 - 0.02 * 3.0f64.sqrt(), 0.0];
        let q_bis = [edge_x - 0.04, 1.0 + 0.04 * 3.0f64.sqrt(), 0.0];
        let n_pt_bis = surface_normals(&wedge_shape, &ctx, &[p_bis])[0];
        let fc_on_a = Facet { at: q_bis, normal: n_a, ..fc_tilted };
        let got_bis = contact_normal_at(&wedge_shape, &ctx, p_bis, q_bis, n_pt_bis, Some(n_a), &fc_on_a, None);
        assert!(v3::dot(got_bis, n_a) > 0.999, "60 deg wedge edge-bisector probe must keep n_A={n_a:?}, got {got_bis:?}");

        // Coarse bore facet: n_pt is within RIM of fc.normal but not n_q; the exact radial n_pt stays.
        let bore_shape = {
            let mut g = Graph::new();
            let (x, y) = (g.var(Var::X), g.var(Var::Y));
            let xx = g.bin(BinOp::Mul, x, x);
            let yy = g.bin(BinOp::Mul, y, y);
            let r2 = g.bin(BinOp::Add, xx, yy);
            let r = g.un(UnOp::Sqrt, r2);
            let one = g.constant(1.0);
            let f = g.bin(BinOp::Sub, one, r);
            Arc::new(Tape::new(&g, f))
        };
        let fc_bore = Facet { at: [0.8, -0.2, 1.0 / 3.0], normal: [-1.0, 0.0, 0.0], area: 0.6, corners: [[0.8, -0.6, 0.0], [0.8, 0.6, 0.0], [0.8, -0.6, 1.0]], step: 0.5 };
        let n_q_bore = surface_normals(&bore_shape, &ctx, &[fc_bore.at])[0].unwrap();
        let p_bore = six_points(&fc_bore).map(|(p, _)| p).max_by(|a, b| a[1].total_cmp(&b[1])).unwrap();
        let n_pt_bore = surface_normals(&bore_shape, &ctx, &[p_bore])[0].unwrap();
        assert!(v3::dot(n_pt_bore, fc_bore.normal) > RIM && v3::dot(n_pt_bore, n_q_bore) < RIM);
        let got_bore = contact_normal_at(&bore_shape, &ctx, p_bore, fc_bore.at, Some(n_pt_bore), Some(n_q_bore), &fc_bore, None);
        assert!(v3::dot(got_bore, n_pt_bore) > 0.999999, "coarse bore must preserve exact radial n_pt={n_pt_bore:?}, got {got_bore:?}");

        // A strip CUT_DEPTH misses, cut by x < 0.20: refined `region_facets` keeps the free area.
        let (strip_tape, fix_tape) = {
            let mut g = Graph::new();
            let x = g.var(Var::X);
            let c15 = g.constant(0.15);
            let c22 = g.constant(0.22);
            let lo = g.bin(BinOp::Sub, c15, x);
            let hi = g.bin(BinOp::Sub, x, c22);
            let strip = g.bin(BinOp::Max, lo, hi);
            let t_strip = Tape::new(&g, strip);
            let mut g2 = Graph::new();
            let x2 = g2.var(Var::X);
            let c20 = g2.constant(0.20);
            let hold = g2.bin(BinOp::Sub, x2, c20);
            let t_fix = Tape::new(&g2, hold);
            (t_strip, t_fix)
        };
        let tri = Facet { at: [1.0 / 3.0, 1.0 / 3.0, 0.0], normal: [0.0, 0.0, 1.0], area: 0.5, corners: [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]], step: 0.5 };
        let (mut coarse_in, mut coarse_out) = (Vec::new(), Vec::new());
        facet_cut_tape(&tri, &strip_tape, &ctx, &|p| p, CUT_DEPTH, &mut coarse_in, &mut coarse_out);
        assert!(coarse_in.is_empty(), "premise: CUT_DEPTH=3 misses 0.15..0.22 strip");
        let refined = region_facets(&strip_tape, &ctx, &tri, &|p| p, 1e-9);
        let mut free_area = 0.0;
        for piece in &refined {
            let (mut within, mut without) = (Vec::new(), Vec::new());
            facet_cut_tape(piece, &fix_tape, &ctx, &|p| p, CUT_DEPTH, &mut within, &mut without);
            free_area += without.iter().map(|p| p.area).sum::<f64>();
        }
        let expected_free = 0.02 * (1.0 - 0.21); // integral_{0.20}^{0.22} (1 - x) dx = 0.0158
        assert!((free_area - expected_free).abs() < 1e-6, "narrow strip free area lost: got {free_area}, expected {expected_free}");
        let fix_219 = {
            let mut g = Graph::new();
            let x = g.var(Var::X);
            let c219 = g.constant(0.219);
            let hold = g.bin(BinOp::Sub, x, c219);
            Tape::new(&g, hold)
        };
        let mut sliver_area = 0.0;
        for piece in &refined {
            let (mut within, mut without) = (Vec::new(), Vec::new());
            facet_cut_tape(piece, &fix_219, &ctx, &|p| p, CUT_DEPTH, &mut within, &mut without);
            sliver_area += without.iter().map(|p| p.area).sum::<f64>();
        }
        let expected_sliver = 0.001 * (1.0 - 0.2195);
        assert!((sliver_area - expected_sliver).abs() < 1e-6, "0.219..0.220 free sliver lost: got {sliver_area}, expected {expected_sliver}");

        let contact = Fix {
            boundary: Boundary::Support,
            name: "face_a".into(),
            region: RegionSel::Face { shape: wedge_shape.clone(), tag: 0, normal: Some(n_a), depth: 0.05 },
            dofs: [true, true, true],
            value: [Held::Number(0.0), Held::Number(0.0), Held::Number(0.0)],
            film: None,
            normal: true,
            free: vec![],
            rigid: false,
        };
        let setup = make_setup(Physics::Elastic { nu: 0.0 }, wedge_shape.clone(), 1000.0, [-2.5, -2.5, -1.0], [2.5, 1.5, 1.0], 0.5, vec![contact], vec![]);
        let st = Study::new(&setup, &ctx).unwrap();
        let (cur, _, _, _) = super::super::classify::classify(&st);
        let cells = super::super::settle::settle(&st, cur, false, false, &[]).unwrap();
        let mut surf = Surfaces::new(&st, &cells);
        let holds = hold_fixes(&st, &cells, &mut surf).unwrap();
        let mut count = 0usize;
        for t in holds.held_parts.iter().filter(|p| p.fix == 0).flat_map(|p| &p.traces) {
            count += 1;
            assert!(v3::dot(t.n, n_a) > 0.999, "60 deg wedge face A trace picked up adjacent normal: {:?}", t.n);
            assert!(t.p[0][0].abs() < 1e-10 && (t.p[1][1] - 1.0).abs() < 1e-10, "expected y-only contact projector on face A, got {:?}", t.p);
        }
        assert!(count > 0, "expected contact traces on face A of 60 deg wedge");
    }

    #[test]
    fn borrowed_elastic_traction_uses_lender_gained_sliver_moments() {
        // Cell 0 held over x <= 0.99 borrows its traction from cell 1: `Lent::pf` includes
        // cell 1's `slivers.gained` unless laminate (as `assemble.rs`).
        let ctx = Ctx::new(0.0, vec![]);
        let shape = tagged_box([0.0, 0.0, 0.0], [2.0, 1.0, 1.0], 0.0);
        let hold_x = Fix {
            boundary: Boundary::Support,
            name: "hold".into(),
            region: RegionSel::Field(plane_x_le(0.99, 1.0)),
            dofs: [true, true, true],
            value: [Held::Number(0.0), Held::Number(0.0), Held::Number(0.0)],
            film: None,
            normal: false,
            free: vec![],
            rigid: false,
        };
        let setup = make_setup(Physics::Elastic { nu: 0.3 }, shape, 1000.0, [0.0, 0.0, 0.0], [2.0, 1.0, 1.0], 1.0, vec![hold_x], vec![]);
        let st = Study::new(&setup, &ctx).unwrap();
        let (cur, _, _, _) = super::super::classify::classify(&st);
        let mut cells = super::super::settle::settle(&st, cur, false, false, &[]).unwrap();
        assert_eq!(cells.classified.len(), 2);
        let lender_ci = cells.classified.iter().position(|c| place(&st.grid, c).0[0] > 1.0).expect("lender cell");
        let lender_key = super::super::classify::key(&cells.classified[lender_ci]);

        let run_lent_pf = |cells: &Cells| -> (Vec<f64>, hold::Trace) {
            let mut surf = Surfaces::new(&st, cells);
            let mut holds = hold_fixes(&st, cells, &mut surf).unwrap();
            let hc = super::super::held::held_cells(&st, cells, &mut holds).unwrap();
            let l = hc.lent.iter().find(|l| l.to == lender_ci).expect("expected trace lent to cell 1");
            (l.pf.clone(), l.t)
        };

        let (pf_no_gain, _) = run_lent_pf(&cells);
        let extra = crate::element::moved_moments(&full_moments().map(|v| 0.25 * 1000.0 * v), [2.0, 0.0, 0.0]);
        cells.slivers.gained.insert(lender_key, (extra, 0.25));
        let (pf_with_gain, trace) = run_lent_pf(&cells);

        let diff: f64 = pf_with_gain.iter().zip(&pf_no_gain).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
        let scale: f64 = pf_no_gain.iter().map(|v| v.abs()).fold(0.0, f64::max);
        assert!(diff > 1e-3 * scale, "borrowed elastic traction must reflect lender's gained sliver moments: diff={diff:e}, scale={scale:e}");

        let b = &cells.classified[lender_ci];
        let (kc, sk) = place(&st.grid, b);
        let from_ci = 1 - lender_ci;
        let (fc_ctr, fc_size) = place(&st.grid, &cells.classified[from_ci]);
        let q = at_xi(fc_ctr, fc_size, trace.xi);
        let mat_plus: [f64; 27] = std::array::from_fn(|k| material_of(b)[k] + extra[k]);
        let basis = crate::element::element_basis(setup.physics);
        let want_f = crate::element::traction(basis, Physics::Elastic { nu: b.nu }, &mat_plus, b.coef, sk, None)(std::array::from_fn(|a| (q[a] - kc[a]) * 2.0 / sk), trace.n);
        let err: f64 = pf_with_gain.iter().zip(&want_f).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
        assert!(err < 1e-10 * scale, "borrowed elastic traction mismatch against gained-moment traction: err={err:e}");

        cells.classified[lender_ci].lam = Some(Box::new(crate::laminate::Laminate { n: [1.0, 0.0, 0.0], d: Some(0.0), fa: 0.5, a: (1000.0, 0.3), b: (2000.0, 0.3), yields: None }));
        let (pf_lam_with_gain, _) = run_lent_pf(&cells);
        cells.slivers.gained.clear();
        let (pf_lam_no_gain, _) = run_lent_pf(&cells);
        let lam_diff: f64 = pf_lam_with_gain.iter().zip(&pf_lam_no_gain).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
        assert!(lam_diff < 1e-12 * scale, "laminate lender must ignore slivers.gained in borrowed traction: diff={lam_diff:e}");
    }
}
