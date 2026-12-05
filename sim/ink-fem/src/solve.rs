use crate::cells::place;
use crate::element::{M3, m3_det};
use crate::eval::Ctx;
use crate::memory;
use crate::multigrid::Multigrid;
use crate::numerics::dot;
use crate::report::{Footprint, Incomplete, NamedMessage, Report, SurfaceMeasure, Warning, cells_of, glued_warning_with, material_left_warning, spread_of, thin_left_warning};
use crate::solution::{Landing, NO_FIX, Solution};
use crate::surface::Facet;
use crate::system::System;
use crate::{Fix, Held, Physics, RegionSel, Setup, SetupRef};
use ink_core::{V3, v3};
use rayon::prelude::*;
use std::time::Instant;

mod assemble;
mod classify;
mod connect;
mod freeing;
mod held;
mod holds;
mod loads;
mod over_time;
mod readout;
mod redesign;
mod rigid;
mod run;
mod settle;
mod study;

use assemble::{Mesh, Model, assemble};
use classify::{classify, key, refine};
use connect::{Pieces, connect};
use freeing::free_supports;
use held::held_cells;
use holds::{Surfaces, hold_fixes};
use loads::{Loads, loads};
use over_time::{set_up_transient, transient};
use readout::{Buckled, Reactions, Supports, buckling, field_of, fix_footprints, fully_held, held_reads, near_support_at, reactions, supports, surface_reads};
use redesign::run_redesign;
use rigid::{node_reliable, rigid};
use run::{Modes, Rhs, Run, lift, modal, solve_static};
use settle::{Cells, Unresolved, settle};
use study::Study;

/// Clamp penalty, relative to the material coefficient / h^2.
const PENALTY: f64 = 1e3;

/// Centroid c and omega with J omega = t, so forces w_n (omega x r_n) sum to no force and exactly t.
/// Regularised: a region along a line has no inertia about it and takes no torque about it.
fn torque_turn(nodes: &[(u32, f64)], pos: impl Fn(u32) -> V3, t: V3) -> (V3, V3) {
    let wsum: f64 = nodes.iter().map(|n| n.1).sum();
    let c: V3 = std::array::from_fn(|k| nodes.iter().map(|&(n, w)| w * pos(n)[k]).sum::<f64>() / wsum);
    let mut j = [[0.0f64; 3]; 3];
    for &(n, w) in nodes {
        let r = v3::sub(pos(n), c);
        let r2 = v3::dot(r, r);
        for a in 0..3 {
            for b in 0..3 {
                j[a][b] += w * (if a == b { r2 } else { 0.0 } - r[a] * r[b]);
            }
        }
    }
    let tr = (j[0][0] + j[1][1] + j[2][2]).max(1e-300);
    for (a, row) in j.iter_mut().enumerate() {
        row[a] += 1e-12 * tr;
    }
    (c, solve3(&j, t))
}

fn solve3(j: &M3, b: V3) -> V3 {
    let dj = m3_det(j);
    std::array::from_fn(|k| {
        let mut m = *j;
        for (a, row) in m.iter_mut().enumerate() {
            row[k] = b[a];
        }
        m3_det(&m) / dj
    })
}

#[derive(Debug)]
pub enum SolveError {
    InvalidMirror(String),
    Failed(String),
    Named { message: String, template: NamedMessage, invalid_mirror: bool },
}

impl SolveError {
    pub(crate) fn named(s: &Setup, template: NamedMessage) -> Self {
        Self::named_as(s, template, false)
    }

    pub(crate) fn invalid_mirror_named(s: &Setup, template: NamedMessage) -> Self {
        Self::named_as(s, template, true)
    }

    fn named_as(s: &Setup, template: NamedMessage, invalid_mirror: bool) -> Self {
        Self::Named { message: template.render(&names(&s.loads, |l| &l.name), &names(&s.fixes, |f| &f.name)), template, invalid_mirror }
    }

    pub fn is_invalid_mirror(&self) -> bool {
        matches!(self, Self::InvalidMirror(_) | Self::Named { invalid_mirror: true, .. })
    }

    pub fn into_named(self) -> Option<NamedMessage> {
        match self {
            Self::Named { template, .. } => Some(template),
            _ => None,
        }
    }
}

impl From<String> for SolveError {
    fn from(message: String) -> Self {
        Self::Failed(message)
    }
}

impl From<&str> for SolveError {
    fn from(message: &str) -> Self {
        Self::Failed(message.into())
    }
}

impl std::fmt::Display for SolveError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::InvalidMirror(s) | Self::Failed(s) | Self::Named { message: s, .. } => f.write_str(s),
        }
    }
}

pub fn solve<'a>(s: impl Into<SetupRef<'a>>, ctx: &Ctx) -> Result<Solution, String> {
    solve_checked(s, ctx).map_err(|e| e.to_string())
}

pub fn solve_checked<'a>(s: impl Into<SetupRef<'a>>, ctx: &Ctx) -> Result<Solution, SolveError> {
    let s = s.into();
    sized(s.setup, || solve_with(s, ctx, None, Land::No)).map(Done::solved)
}

/// `solve_checked`, handing `keep` what `set_up` would give (timings apart), so a cached solve keeps its setup's entry too.
pub(crate) fn solve_keeping(s: SetupRef<'_>, ctx: &Ctx, keep: &mut (dyn FnMut(Landing) + Send)) -> Result<Solution, SolveError> {
    sized(s.setup, || solve_with(s, ctx, None, Land::Keep(keep))).map(Done::solved)
}

/// A study set up and stopped where its solve would start; its report's loads are the solve's, to the bit.
pub fn set_up<'a>(s: impl Into<SetupRef<'a>>, ctx: &Ctx) -> Result<Landing, SolveError> {
    let s = s.into();
    sized(s.setup, || solve_with(s, ctx, None, Land::Only)).map(|done| match done {
        Done::Landed(l) => *l,
        Done::Solved(_) => unreachable!("a setup asked alone is not solved"),
    })
}

enum Land<'a> {
    No,
    Only,
    Keep(&'a mut (dyn FnMut(Landing) + Send)),
}

enum Done {
    Solved(Box<Solution>),
    Landed(Box<Landing>),
}

impl Done {
    fn solved(self) -> Solution {
        match self {
            Done::Solved(s) => *s,
            Done::Landed(_) => unreachable!("a solve asked for is solved"),
        }
    }
}

/// Caps threads at sqrt(grid cells) / 16: past that a solve's short parallel loops only wait (measured:
/// an 82,700-cell bar 34 -> 28.5 CPU s). Results are thread-count independent (`ordered_sum`).
fn sized<R: Send>(s: &Setup, f: impl FnOnce() -> R + Send) -> R {
    let cells: f64 = (0..3).map(|i| ((s.hi[i] - s.lo[i]) / s.h).ceil().max(1.0)).product();
    let threads = (cells.sqrt() / 16.0).ceil().max(1.0) as usize;
    if threads >= rayon::current_num_threads() {
        return f();
    }
    match rayon::ThreadPoolBuilder::new().num_threads(threads).stack_size(256 << 20).build() {
        Ok(pool) => pool.install(f),
        Err(_) => f(),
    }
}

/// The assembled static elastic study a redesign drives; a cut cell's pieces are separate cells.
pub trait Assembly {
    fn cells(&self) -> usize;
    fn h(&self) -> f64;
    /// Grid index, centre and material volume (mm^3).
    fn cell(&self, i: usize) -> ([i64; 3], V3, f64);
    fn cells_at(&self, idx: [i64; 3]) -> std::ops::Range<usize>;
    /// Whether a fix holds all of a cell's material (its hold then lives in its neighbours' matrices).
    fn held(&self) -> Vec<bool>;
    /// Scales each cell's stiffness (and supports' penalties) by `mult`, solves warm to relative
    /// residual `tol`, and returns the compliance (N mm).
    fn solve(&mut self, mult: &[f64], tol: f64) -> Result<f64, String>;
    /// d(u^T K u)/d(mult_i) at the last u, support terms included; for stationary supports, the
    /// multiplier-weighted sum equals compliance and negated energies are the compliance slopes.
    fn energies(&self) -> Vec<f64>;
}

/// A static elastic solve whose cells' stiffness `redesign` sets; the solution is its last solve's.
pub fn solve_redesigned<'a>(s: impl Into<SetupRef<'a>>, ctx: &Ctx, redesign: &mut (dyn FnMut(&mut dyn Assembly) -> Result<(), String> + Send)) -> Result<Solution, String> {
    let s = s.into();
    sized(s.setup, || solve_with(s, ctx, Some(redesign), Land::No)).map(Done::solved).map_err(|e| e.to_string())
}

#[cfg(test)]
static LAST_SOLVE_THREADS: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);

fn solve_with(
    SetupRef { setup: s, refinements }: SetupRef<'_>,
    ctx: &Ctx,
    redesign: Option<&mut dyn FnMut(&mut dyn Assembly) -> Result<(), String>>,
    land: Land<'_>,
) -> Result<Done, SolveError> {
    #[cfg(test)]
    LAST_SOLVE_THREADS.store(rayon::current_num_threads(), std::sync::atomic::Ordering::Relaxed);
    let t0 = Instant::now();
    let redesigned = redesign.is_some();
    let st = Study::new(s, ctx)?;
    let (ndof, h) = (st.ndof, st.h);

    let (classified, said, missed_at, mut missed) = classify(&st);
    let (split, short, lost, uncounted) = refine(&st, classified, refinements, missed.branches)?;
    if missed_at.is_none() {
        missed.taken.extend(lost);
    }
    let cells = settle(&st, split, short, said, &missed.taken)?;
    let missed_at = missed_at.or_else(|| cells.missed.clone()).or(uncounted);

    let mut surf = Surfaces::new(&st, &cells);
    let mut holds = hold_fixes(&st, &cells, &mut surf)?;
    let mut held = held_cells(&st, &cells, &mut holds)?;
    let mut joined = connect(&st, &cells, &holds, &held, missed_at);
    let (mut sys, mut f, mesh) = assemble(&st, &cells, &holds, &mut held, &joined.keep);
    let model = Model { st: &st, cells: &cells, holds: &holds, lent: &held.lent, mesh: &mesh };
    let mut freed = free_supports(&model, &mut sys, &mut f)?;

    // The fixes' penalty RHS, kept apart so compliance is the loads' work alone (a rigidly moved part read 1.9e8 N mm).
    let mut f_held = f.clone();
    let mut loads = loads(&model, &mut sys, &mut f, &mut surf, &mut joined.incomplete, (joined.dropped_cells, joined.dropped_volume))?;
    // Held material's samples served the loads alone; free them (often the study's largest allocation).
    holds.tables.values_mut().for_each(|t| t.held = Vec::new());
    let model = Model { st: &st, cells: &cells, holds: &holds, lent: &held.lent, mesh: &mesh };
    sys.fold(&mut f, ndof);
    sys.fold(&mut f_held, ndof);
    let f_loads: Vec<f64> = f.iter().zip(&f_held).map(|(a, b)| a - b).collect();
    let mut rhs = Rhs { f, f_held, f_loads };
    let (rigid, rigid_warnings) = rigid(&model, &mut sys, &rhs.f, &mut joined.parent)?;
    let mut warnings: Vec<Warning> = rigid_warnings.into_iter().map(Warning::Plain).collect();
    warnings.extend(holds.notes.iter().cloned());
    let setup_ms = t0.elapsed().as_secs_f64() * 1e3;
    let fix_footprints = fix_footprints(&model, &sys, &mut surf);
    let landing = |report, cells, cell_at| Landing { physics: s.physics, h, bounds: (s.lo, s.hi), report, origin: st.grid.origin, dims: st.dims, cells, cell_at };
    match land {
        Land::Only => {
            let report = landed(&model, &sys, held.held_edge, joined, loads, &mut surf, warnings, fix_footprints, t0)?;
            return Ok(Done::Landed(Box::new(landing(report, sys.cells, mesh.cell_at))));
        }
        Land::Keep(keep) => {
            if let Ok(report) = landed(&model, &sys, held.held_edge, joined.clone(), loads.clone(), &mut surf, warnings.clone(), fix_footprints.clone(), t0) {
                keep(landing(report, sys.cells.clone(), mesh.cell_at.clone()));
            }
        }
        Land::No => {}
    }
    let node_reliable = node_reliable(&model, &sys);

    let t1 = Instant::now();
    let mg = Multigrid::build(&sys, &mesh.final_idx);
    let Modes { modes_out, rigid_modes, mass_kg, modal_u, mut mode_shapes, modal_iters, modal_ok } = modal(&model, &sys, &mg, &rigid)?;
    let lift = lift(&model, &sys);
    let mut run = Run::new(sys.ndofs);
    if s.modes == 0 && s.transient.is_none() && redesign.is_none() {
        solve_static(&sys, &mg, &rhs.f, &lift, s.tol, &mut run);
    }
    if let Some(redesign) = redesign {
        run_redesign(&model, &mut sys, &mut run, &rhs, &rigid.holds, &mut freed, redesign)?;
    }
    let reads = surface_reads(&model, &sys, &mut surf);
    if let (Some(tr), 0) = (s.transient, s.modes) {
        transient(&model, tr, &mut sys, &mut rhs, &mut loads, &mut joined, &mut warnings, &node_reliable, &lift, &reads, &surf, &mut run)?;
    }
    let levels = mg.levels.len() + 1;
    let mut u = modal_u.unwrap_or(std::mem::take(&mut run.x));
    sys.expand(&mut u, ndof);
    let solve_ms = t1.elapsed().as_secs_f64() * 1e3;

    let Reactions { reactions, reaction_moments, free_motions, free_motion_fixes, amplitudes } = reactions(&model, &sys, &u, &freed, &loads);
    let energy = dot(&u, &rhs.f_loads);

    let mut cell_field: Vec<[f64; 6]> = sys.cells.par_iter().map(|c| field_of(&st, &sys, c, &u)).collect();

    let Supports { near_support, possible_cuts, unstated_holds, cuts, planes } = supports(&model, &sys, &mut surf);
    let near: Vec<bool> = near_support.iter().map(|&f| f != NO_FIX).collect();
    warnings.extend(setup_warnings(&model, &sys, &mut joined, &loads, &surf, &near, true));
    let Run { iters, res, history, peak_time, peak, time_levels, .. } = run;
    let Buckled { buckle_out, buckle_reversed, modeled_buckle, parity_sectors } =
        buckling(&model, &mut sys, mg, &u, res, redesigned, &cell_field, &rigid, &freed, &cuts, &joined.incomplete, &surf.measures, &mut mode_shapes)?;
    if let Some(b) = &buckle_out {
        match b.answer() {
            Some((low, f)) if low <= 1.0 => warnings.push(Warning::Plain(buckled_warning(low, f, b.at, h))),
            Some(_) => {}
            None => warnings.push(Warning::BucklingUnresolved),
        }
    }
    let modal = s.modes > 0;
    let tol = if s.transient.is_some() { s.tol.max(1e-6) } else { s.tol };
    let converged = if modal { modal_ok } else { res <= tol };
    let finite = |v: &[f64]| v.iter().all(|x| x.is_finite());
    let failure = if !(finite(&u) && energy.is_finite() && (modal || res.is_finite()) && modes_out.iter().all(|m| m.0.is_finite())) {
        Some(format!(
            "the solve broke down: its residual or solution is not finite (relative residual {res:e} after {} iterations): a material \
             or load coefficient not finite, or a singular stiffness",
            if modal { modal_iters } else { iters }
        ))
    } else if !converged && modal {
        Some(format!("the eigensolver did not converge to the {} lowest modes in {modal_iters} iterations", s.modes))
    } else if !converged {
        Some(format!("the solver did not reach its tolerance {tol:e}: relative residual {res:e} after {iters} iterations"))
    } else {
        None
    };
    let mut report = Report {
        modes: modes_out,
        rigid_modes,
        mass_kg,
        iterations: if modal { modal_iters } else { iters },
        levels,
        residual: if modal { 0.0 } else { res },
        converged,
        failure,
        history,
        peak_time,
        peak,
        time_levels,
        solve_ms,
        reactions,
        reaction_moments: if ndof == 3 { reaction_moments } else { Vec::new() },
        energy,
        free_motions,
        free_motion_fixes,
        buckle: buckle_out,
        buckle_reversed,
        modeled_buckle,
        parity_sectors,
        possible_cuts,
        unstated_holds,
        ..setup_report(&model, &sys, held.held_edge, joined, loads, surf.measures, warnings, fix_footprints, setup_ms)
    };
    report.render_warnings(&names(&s.loads, |l| &l.name), &names(&s.fixes, |f| &f.name));
    let held = held_reads(&model, &sys, &u, &amplitudes, &mut cell_field);
    let mut sol = Solution {
        key: None,
        physics: s.physics,
        h,
        bounds: (s.lo, s.hi),
        origin: st.grid.origin,
        dims: st.dims,
        cells: sys.cells,
        cell_at: mesh.cell_at,
        node_idx: mesh.final_idx,
        depth: cells.depth,
        node_reliable,
        u,
        held,
        cell_field,
        near_support,
        plane_holds: planes,
        surface_points: reads.points,
        surface_own: reads.own,
        surface_normals: reads.normals,
        surface_held: reads.held,
        corners: None,
        loads: std::sync::OnceLock::new(),
        left: Default::default(),
        fields_set: false,
        climbed: std::sync::OnceLock::new(),
        peaks: std::sync::OnceLock::new(),
        reads: std::sync::OnceLock::new(),
        report,
        mode_shapes,
    };
    own_corners(&mut sol, s, ctx);
    Ok(Done::Solved(Box::new(sol)))
}

pub(crate) fn own_corners(sol: &mut Solution, s: &Setup, ctx: &Ctx) {
    if s.modes == 0 && matches!(s.physics, Physics::Elastic { .. }) && sol.valid().is_ok() {
        let judge = s.split_as.unwrap_or(sol.h);
        sol.attach(std::sync::Arc::new(crate::Corners::new(s.shape.clone(), ctx.clone(), s.strength.clone(), judge, crease_margin(s.support_margin, judge))));
    }
}

/// Stress within this of a sharp inside corner is read apart. Sized by the claim's `judge` cells, not each
/// grid's own, so every grid of a ladder reads the same points (per-grid margins gave a grid error of 22).
pub fn crease_margin(margin: f64, judge: f64) -> f64 {
    margin.max(2.0 * judge)
}

/// A uniformly held thin layer has no interior support edge when it covers every sample of each facet
/// (nearly) facing the held direction.
fn thin_normal_restraint(fx: &Fix, held: f64, facets: &[Facet], samples: &[V3], ctx: &Ctx, h: f64) -> bool {
    let RegionSel::Field(t) = &fx.region else { return false };
    if fx.film.is_some() || !fx.free.is_empty() || fx.value.iter().any(|v| matches!(v, Held::Field(_))) {
        return false;
    }
    let normals = if fx.normal {
        let at: Vec<_> = facets.iter().map(|f| f.at).collect();
        Some(crate::eval::eval_grads(t, ctx, &at).into_iter().map(|g| v3::direction([g[1], g[2], g[3]]).unwrap_or([0.0; 3])).collect::<Vec<_>>())
    } else {
        if fx.dofs.iter().filter(|d| **d).count() != 1 {
            return false;
        }
        None
    };
    let axis = fx.dofs.map(|d| if d { 1.0 } else { 0.0 });
    let selected = fx.region.holds_on_surface(ctx, samples, h);
    let mut area = 0.0;
    for (i, (f, inside)) in facets.iter().zip(selected.as_chunks::<4>().0).enumerate() {
        if v3::dot(f.normal, normals.as_ref().map_or(axis, |v| v[i])).abs() > 0.9 {
            match inside.iter().filter(|d| **d).count() {
                4 => area += f.area,
                0 => {}
                _ => return false,
            }
        }
    }
    area > 0.0 && held <= 0.1 * h * area
}

fn flat_normal_hold(fx: &Fix, facets: &[Facet], samples: &[V3], ctx: &Ctx, h: f64) -> Option<(usize, f64)> {
    if fx.normal || fx.film.is_some() || !fx.free.is_empty() || fx.dofs.iter().filter(|d| **d).count() != 1 || fx.value.iter().any(|v| matches!(v, Held::Field(_))) {
        return None;
    }
    let axis = fx.dofs.iter().position(|d| *d)?;
    let selected = fx.region.holds_on_surface(ctx, samples, h);
    let mut plane = None;
    for (f, inside) in facets.iter().zip(selected.as_chunks::<4>().0) {
        if f.normal[axis].abs() < 1.0 - 1e-8 || !inside.iter().any(|v| *v) {
            continue;
        }
        if !inside.iter().all(|v| *v) {
            return None;
        }
        let coord = f.corners[0][axis];
        let at = plane.get_or_insert(coord);
        if (coord - *at).abs() > 1e-8 * h {
            return None;
        }
    }
    let at = plane?;
    let mut sides = [false; 2];
    for (f, inside) in facets.iter().zip(selected.as_chunks::<4>().0) {
        for p in f.corners {
            if p[axis] < at - 1e-8 * h {
                sides[0] = true;
            }
            if p[axis] > at + 1e-8 * h {
                sides[1] = true;
            }
        }
        if f.normal[axis].abs() > 1.0 - 1e-8 && (f.corners[0][axis] - at).abs() < 1e-8 * h && !inside.iter().all(|v| *v) {
            return None;
        }
    }
    (sides[0] != sides[1]).then_some((axis, at))
}

fn landed(
    model: &Model,
    sys: &System,
    held_edge: f64,
    mut joined: Pieces,
    mut loads: Loads,
    surf: &mut Surfaces,
    mut warnings: Vec<Warning>,
    fix_footprints: Vec<Option<Footprint>>,
    t0: Instant,
) -> Result<Report, SolveError> {
    let (s, st) = (model.st.s, model.st);
    if let (Some(tr), 0) = (s.transient, s.modes) {
        set_up_transient(model, tr, sys, &mut loads, &mut joined, &mut warnings)?;
    }
    let mut loaded: Vec<usize> = loads.landed.iter().flatten().map(|&(c, _)| c).collect();
    loaded.sort_unstable();
    loaded.dedup();
    let at: Vec<V3> = loaded.iter().map(|&c| place(&st.grid, &sys.cells[c]).0).collect();
    let mut near = vec![false; sys.cells.len()];
    for (&c, by) in loaded.iter().zip(near_support_at(model, &at, surf)) {
        near[c] = by;
    }
    warnings.extend(setup_warnings(model, sys, &mut joined, &loads, surf, &near, false));
    let mut report = setup_report(model, sys, held_edge, joined, loads, surf.measures.clone(), warnings, fix_footprints, t0.elapsed().as_secs_f64() * 1e3);
    report.render_warnings(&names(&s.loads, |l| &l.name), &names(&s.fixes, |f| &f.name));
    Ok(report)
}

fn setup_warnings(model: &Model, sys: &System, joined: &mut Pieces, loads: &Loads, surf: &Surfaces, near: &[bool], solved: bool) -> Vec<Warning> {
    let (s, unresolved) = (model.st.s, &model.cells.unresolved);
    let of = &cells_of(model.st.h, model.cells.depth);
    joined.incomplete.extend(joined.duplicate_cut.iter().enumerate().filter(|(_, duplicate)| **duplicate).map(|(fix, _)| Incomplete::DuplicateCut { fix }));
    let taken = if solved { "was solved" } else { "is set up" };
    let mut warnings: Vec<Warning> = std::mem::take(&mut joined.insulated_notes)
        .into_iter()
        .map(|(volume, at)| Warning::Plain(format!("{volume:.4} mm^3 in cells near {at:?} mm has no temperature fix or convection surface and {taken} as insulated")))
        .collect();
    warnings.append(&mut joined.idle);
    warnings.extend(load_warnings(s, &loads.landed, &fully_held(model, sys), near));
    warnings.extend(unresolved.glued.map(|(n, at, w)| Warning::Plain(glued_warning_with(n, at, w, of, solved))));
    warnings.extend(unresolved.thin_left.map(|(n, at)| Warning::Plain(thin_left_warning(n, at, of))));
    warnings.extend(unresolved.material_left.map(|(n, at)| Warning::Plain(material_left_warning(n, at, of))));
    warnings.extend(surf.measures.iter().enumerate().filter(|(_, m)| m.unseen().is_some()).map(|(measure, _)| Warning::UnseenMeasure { measure }));
    warnings.extend(loads.pressure_lost.iter().map(|&(load, lost, all)| Warning::PressureLost { load, lost, all, solved }));
    warnings
}

fn setup_report(
    model: &Model,
    sys: &System,
    held_edge: f64,
    joined: Pieces,
    loads: Loads,
    surface_measures: Vec<SurfaceMeasure>,
    warnings_raw: Vec<Warning>,
    fix_footprints: Vec<Option<Footprint>>,
    setup_ms: f64,
) -> Report {
    let Model { st, cells, holds, mesh, .. } = *model;
    let s = st.s;
    let Unresolved { stepped, glued, thin_left, material_left, interface_shared } = cells.unresolved;
    let load_spread = s.loads.iter().zip(&loads.landed).map(|(l, cells)| (l.name.clone(), spread_of(cells.iter().map(|&(c, w)| (place(&st.grid, &sys.cells[c]).0, w))))).collect();
    let Loads { applied, applied_moments, pressure_error, footprints: load_footprints, .. } = loads;
    Report {
        memory_estimate: memory::needed(s, cells.counted),
        cells_full: mesh.n_full,
        cells_cut: mesh.n_cut,
        cells_refined: sys.cells.iter().filter(|c| c.level > 0).count(),
        refine_depth: cells.depth,
        nodes: mesh.nn,
        dofs: sys.ndofs,
        clamped_volume: mesh.clamp_cells.iter().map(|&(_, k)| holds.clamps[k].vol).sum(),
        held_edge,
        dropped_cells: joined.dropped_cells,
        dropped_volume: joined.dropped_volume,
        dropped_at: joined.dropped_at,
        incomplete: joined.incomplete,
        pressure_error,
        sliver_volume: cells.slivers.volume,
        volume: mesh.volume,
        unresolved_volume: unresolved_volume(st, sys, cells, mesh),
        setup_ms,
        applied,
        applied_moments: if st.ndof == 3 { applied_moments } else { Vec::new() },
        warnings_raw,
        glued,
        thin_left,
        material_left,
        interface_shared,
        interface_stepped: stepped,
        surface_measures,
        load_spread,
        load_footprints,
        fix_footprints,
        centroid: centroid(st, sys),
        ..Report::default()
    }
}

fn unresolved_volume(st: &Study, sys: &System, cells: &Cells, mesh: &Mesh) -> f64 {
    sys.cells
        .iter()
        .enumerate()
        .filter(|(_, c)| c.frac < 0.5)
        .map(|(i, c)| {
            let k = key(&cells.classified[mesh.classified_of[i]]);
            (c.frac + cells.slivers.gained.get(&k).map_or(0.0, |g| g.1)) * place(&st.grid, c).1.powi(3)
        })
        .sum()
}

fn centroid(st: &Study, sys: &System) -> V3 {
    let (mut w, mut m) = (0.0, [0.0; 3]);
    for c in &sys.cells {
        let (ctr, size) = place(&st.grid, c);
        let v = c.frac * size.powi(3);
        w += v;
        (0..3).for_each(|a| m[a] += v * ctr[a]);
    }
    m.map(|v| v / w.max(1e-300))
}

/// Over half a load inside held material goes straight to its reaction; over half within the
/// support margin causes stress the headline peak leaves out.
fn load_warnings(s: &Setup, landed: &[Vec<(usize, f64)>], held: &[f64], near_support: &[bool]) -> Vec<Warning> {
    let mut out = Vec::new();
    let heat = s.physics.ndof() != 3;
    for (li, cells) in landed.iter().enumerate() {
        let total: f64 = cells.iter().map(|c| c.1).sum();
        if total <= 0.0 {
            continue;
        }
        let share = |f: &dyn Fn(usize) -> f64| cells.iter().map(|&(c, w)| w * f(c)).sum::<f64>() / total;
        let inside = share(&|c| held[c].min(1.0));
        let near = share(&|c| if near_support[c] { 1.0 - held[c].min(1.0) } else { 0.0 });
        if inside > 0.5 {
            out.push(Warning::LoadInsideFix { load: li, heat, share: inside });
        } else if near > 0.5 {
            out.push(Warning::LoadNearSupport { load: li, share: near, margin: s.support_margin.max(2.0 * s.h) });
        }
    }
    out
}

pub fn buckled_warning(low: f64, factor: f64, at: V3, h: f64) -> String {
    let at = at.map(|v| (v * 100.0).round() / 100.0);
    let n = |v: f64| format!("{}", (v * 1e4).round() / 1e4);
    format!(
        "buckles: the loads may reach its linear buckling load (its factor {} to {}, by linear buckling analysis on cells of {h} mm; the \
         first mode moves most at {at:?}). A linear static study does not model the buckle: its stresses, displacements and safety \
         factors say nothing past it. Lower the load or stiffen the part where its buckling mode, (study-field s displacement (mode 1)), moves",
        n(low),
        n(factor)
    )
}

fn names<T>(items: &[T], name: impl Fn(&T) -> &String) -> Vec<&str> {
    items.iter().map(|i| name(i).as_str()).collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Boundary, Load};
    use ink_core::graph::{BinOp, Graph, NodeId, UnOp, Var};
    use ink_core::tape::Tape;
    use std::sync::Arc;

    /// Heat in a 4 x 2 x 2 box, held at 0 in region `fix` and heated by 1 in region `heat`.
    fn box_study(h: f64, fix: impl FnOnce(&mut Graph, [NodeId; 3]) -> NodeId, load: &str, heat: impl FnOnce(&mut Graph, [NodeId; 3]) -> NodeId) -> Setup {
        let mut g = Graph::new();
        let (x, y, z) = (g.var(Var::X), g.var(Var::Y), g.var(Var::Z));
        let (ax, ay, az) = (g.un(UnOp::Abs, x), g.un(UnOp::Abs, y), g.un(UnOp::Abs, z));
        let (c2, c1) = (g.constant(2.0), g.constant(1.0));
        let (dx, dy, dz) = (g.bin(BinOp::Sub, ax, c2), g.bin(BinOp::Sub, ay, c1), g.bin(BinOp::Sub, az, c1));
        let dxy = g.bin(BinOp::Max, dx, dy);
        let root = g.bin(BinOp::Max, dxy, dz);
        let shape = Arc::new(Tape::new(&g, root));
        let one = Arc::new(Tape::new(&g, c1));
        let fix = fix(&mut g, [x, y, z]);
        let heat = heat(&mut g, [x, y, z]);
        Setup {
            physics: Physics::Heat,
            shape,
            coef: one,
            coef_const: Some(1.0),
            nu: None,
            strength: None,
            body: None,
            fixes: vec![Fix {
                boundary: Boundary::Support,
                name: "cold".into(),
                region: RegionSel::Field(Arc::new(Tape::new(&g, fix))),
                dofs: [true, false, false],
                value: [Held::Number(0.0), Held::Number(0.0), Held::Number(0.0)],
                film: None,
                normal: false,
                free: vec![],
                rigid: false,
            }],
            loads: vec![Load { name: load.into(), region: RegionSel::Field(Arc::new(Tape::new(&g, heat))), total: [1.0, 0.0, 0.0], total_t: None, pressure: None, torque: None }],
            lo: [-2.0, -1.0, -1.0],
            hi: [2.0, 1.0, 1.0],
            h,
            pressure_grid: h,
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
    fn solve_checked_caps_threads_on_a_small_grid() {
        let plus_one = |g: &mut Graph, [x, ..]: [NodeId; 3]| {
            let c1 = g.constant(1.0);
            g.bin(BinOp::Add, x, c1)
        };
        let one_less = |g: &mut Graph, [x, ..]: [NodeId; 3]| {
            let c1 = g.constant(1.0);
            g.bin(BinOp::Sub, c1, x)
        };
        let setup = box_study(1.0, plus_one, "hot", one_less);
        let ctx = Ctx::new(0.0, vec![]);
        let pool = rayon::ThreadPoolBuilder::new().num_threads(4).build().unwrap();
        let sol = pool.install(|| solve_checked(&setup, &ctx)).unwrap();
        assert!(sol.report.converged, "{:?}", sol.report);
        assert_eq!(LAST_SOLVE_THREADS.load(std::sync::atomic::Ordering::Relaxed), 1);
    }

    #[test]
    fn perpendicular_clamp_and_load_edges_share_by_product() {
        let past = |a: usize, at: f64| {
            move |g: &mut Graph, v: [NodeId; 3]| {
                let c = g.constant(at);
                g.bin(BinOp::Sub, v[a], c)
            }
        };
        let setup = box_study(0.5, past(2, -0.6), "q", past(0, -1.43));
        let ctx = Ctx::new(0.0, vec![]);
        let st = Study::new(&setup, &ctx).unwrap();
        let (classified, said, missed_at, missed) = classify(&st);
        let (split, short, _, _) = refine(&st, classified, &[], missed.branches).unwrap();
        let cells = settle(&st, split, short, said, &missed.taken).unwrap();
        let mut surf = Surfaces::new(&st, &cells);
        let mut holds = hold_fixes(&st, &cells, &mut surf).unwrap();
        let mut held = held_cells(&st, &cells, &mut holds).unwrap();
        let mut joined = connect(&st, &cells, &holds, &held, missed_at);
        let (mut sys, mut f, mesh) = assemble(&st, &cells, &holds, &mut held, &joined.keep);
        let model = Model { st: &st, cells: &cells, holds: &holds, lent: &held.lent, mesh: &mesh };
        let l = loads(&model, &mut sys, &mut f, &mut surf, &mut joined.incomplete, (joined.dropped_cells, joined.dropped_volume)).unwrap();
        // z < -0.6 is exactly 0.4 / 2.0 = 0.2 of the bar's cross-section.
        assert!((l.held_load[0][0] - 0.2).abs() < 1e-12, "held_load = {}", l.held_load[0][0]);
        let free_sum: f64 = f.iter().sum();
        assert!((free_sum - 0.8).abs() < 1e-12, "free_sum = {free_sum}");
    }
}
