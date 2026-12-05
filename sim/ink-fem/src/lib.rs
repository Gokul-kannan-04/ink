//! Field-based FEM: the finite cell method on a regular grid, no mesh.
//! Every integrand is degree <= 2 per local coordinate, so a cell's matrix is exactly 27
//! constant matrices weighted by the moments of (coef * inside) xi^a eta^b zeta^c.

mod buckle;
mod cells;
mod creases;
mod eigen;
mod element;
mod hold;
mod laminate;
mod mechanisms;
mod memory;
mod multigrid;
mod numerics;
mod occupancy;
mod report;
mod slivers;
mod solution;
mod solve;
mod surface;
mod system;
mod transient;

use ink_core::{V3, eval, graph, interval, tape, v3};
use ink_kernel::{cache, mesh, octree, query};

pub use crate::cells::{VOID_SHARE, variation_resolved};
pub use crate::creases::{Corners, surface_radius};
use crate::eval::{Ctx, eval_interval};
use crate::occupancy::tangent_offsets;
pub use crate::report::{
    Actor, Buckle, Footprint, HeldIssue, Incomplete, NamedMessage, Report, Subject, SurfaceMeasure, cells_of, glued_warning, interface_shared_what, interface_stepped_what,
    material_left_warning, material_left_what, spread_of, thin_left_warning,
};
pub use crate::solution::{Extreme, GridFields, Landing, Mixed, MixedCell, NearestSupport, RESOLVED_RADIUS_CELLS, SUPPORT_MARGIN_MM, Solution, buckle_of_sum, von_mises};
pub use crate::solve::{Assembly, SolveError, buckled_warning, crease_margin, set_up, solve, solve_checked, solve_redesigned};
use crate::surface::{Facet, facet_samples, region_share};
use crate::tape::Tape;
use rayon::prelude::*;
use std::sync::Arc;

// Least work per parallel task; split finer, coarse levels' tasks wait on each other more than they compute.
const GRAIN: usize = 4096;
const MAX_ITER: usize = 200_000;
const MODAL_ITER: usize = 300;
const CELL_GRAIN: usize = 64;
const NODE_GRAIN: usize = 1024;

#[derive(Clone, Copy, Debug, PartialEq, serde::Serialize, serde::Deserialize)]
pub enum Physics {
    /// Linear elasticity. Units: mm, N, MPa. Coefficient field: Young's modulus E.
    Elastic { nu: f64 },
    /// Steady heat conduction. Units: mm, W, K. Coefficient field: conductivity in W/(mm K).
    Heat,
}

impl Physics {
    pub fn ndof(&self) -> usize {
        match self {
            Physics::Elastic { .. } => 3,
            Physics::Heat => 1,
        }
    }
}

pub enum RegionSel {
    /// Material where this field is negative.
    Field(Arc<Tape>),
    /// Material within `depth` under the surface where provenance names `tag`
    /// (and, if given, the outward normal is within 30 degrees of `normal`).
    Face { shape: Arc<Tape>, tag: u32, normal: Option<V3>, depth: f64 },
}

impl RegionSel {
    /// Conservative.
    fn may_touch(&self, ctx: &Ctx, b: [crate::interval::I; 3]) -> bool {
        match self {
            RegionSel::Field(t) => eval_interval(t, ctx, b, None).lo < 0.0,
            RegionSel::Face { shape, depth, .. } => {
                let r = eval_interval(shape, ctx, b, None);
                r.lo < 0.0 && r.hi > -depth
            }
        }
    }

    /// Boundary-inclusive: a face selector can touch a mirror at exactly zero field value.
    fn touches_plane(&self, ctx: &Ctx, plane: [interval::I; 3]) -> bool {
        match self {
            Self::Field(t) => eval_interval(t, ctx, plane, None).lo <= 0.0,
            Self::Face { shape, depth, .. } => {
                let r = eval_interval(shape, ctx, plane, None);
                r.lo <= 0.0 && r.hi >= -depth
            }
        }
    }

    fn face_members(shape: &Tape, tag: u32, normal: Option<V3>, ctx: &Ctx, pts: &[V3], band: f64, slack: f64) -> Vec<bool> {
        let g = crate::eval::eval_grads(shape, ctx, pts);
        pts.iter()
            .zip(&g)
            .map(|(p, g)| {
                if !(g[0] >= -band && g[0] <= slack) {
                    return false;
                }
                if let Some(n) = normal {
                    let l = (g[1] * g[1] + g[2] * g[2] + g[3] * g[3]).sqrt();
                    if !(l > 0.0 && (g[1] * n[0] + g[2] * n[1] + g[3] * n[2]) / l > libm::cos(30f64.to_radians())) {
                        return false;
                    }
                }
                crate::eval::provenance(shape, ctx, *p).contains(&tag)
            })
            .collect()
    }

    /// Each sample's weight and its region part's xi offset: a thin region must act where it is,
    /// not at the sub-cell centre (a symmetry slab there misplaced 1/8 of the reaction).
    fn occupied(&self, ctx: &Ctx, pts: &[V3], h: f64) -> Vec<(f64, V3)> {
        match self {
            RegionSel::Field(t) => tangent_offsets(t, ctx, pts, h).0.into_iter().map(|(o, off)| (o, off.map(|v| v * 2.0 / h))).collect(),
            RegionSel::Face { shape, tag, normal, depth } => {
                Self::face_members(shape, *tag, *normal, ctx, pts, *depth, 0.0).into_iter().map(|b| (f64::from(b), [0.0; 3])).collect()
            }
        }
    }

    pub(crate) fn contains_points(&self, ctx: &Ctx, pts: &[V3]) -> Vec<bool> {
        match self {
            RegionSel::Field(t) => {
                let mut v = Vec::new();
                crate::eval::eval_points(t, ctx, pts, &mut v);
                v.into_iter().map(|v| v <= 0.0).collect()
            }
            RegionSel::Face { shape, tag, normal, depth } => Self::face_members(shape, *tag, *normal, ctx, pts, *depth, 0.0),
        }
    }

    /// Each facet's share of the region and its centroid. The facet's share, not a box's round
    /// its centroid: that box is half outside the part, so a thin slab caught half the face.
    fn on_surface(&self, ctx: &Ctx, facets: &[Facet], samples: &[V3], h: f64) -> Vec<(f64, V3)> {
        match self {
            RegionSel::Face { .. } => {
                let pts: Vec<V3> = facets.iter().map(|f| f.at).collect();
                self.holds_on_surface(ctx, &pts, h).into_iter().zip(pts).map(|(b, p)| (f64::from(b), p)).collect()
            }
            RegionSel::Field(t) => {
                let tie = 1e-9 * h;
                let flat = facet_samples(facets);
                facets
                    .par_iter()
                    .enumerate()
                    .map(|(i, f)| {
                        // Corners moved by the affine fit through the three outer samples (inverse barycentric
                        // weights 2 I - J / 3); the centre sample's misfit is the slack.
                        let off: [f64; 4] = std::array::from_fn(|k| v3::dot(v3::sub(samples[4 * i + k], flat[4 * i + k]), f.normal));
                        let mean = (off[0] + off[1] + off[2]) / 3.0;
                        let corner: [V3; 3] = std::array::from_fn(|k| v3::add(f.corners[k], v3::scale(f.normal, 2.0 * off[k] - mean)));
                        let slack = (off[3] - mean).abs() + tie;
                        region_share(t, ctx, corner, slack, tie)
                    })
                    .collect()
            }
        }
    }

    fn holds_on_surface(&self, ctx: &Ctx, pts: &[V3], h: f64) -> Vec<bool> {
        match self {
            RegionSel::Face { shape, tag, normal, depth } => Self::face_members(shape, *tag, *normal, ctx, pts, *depth, *depth),
            RegionSel::Field(t) => crate::eval::eval_points_par(t, ctx, pts).into_iter().map(|v| v <= 1e-9 * h).collect(),
        }
    }

    fn near(&self, ctx: &Ctx, pts: &[V3], margin: f64) -> Vec<bool> {
        match self {
            RegionSel::Field(t) => crate::eval::eval_points_par(t, ctx, pts).into_iter().map(|v| v < margin).collect(),
            RegionSel::Face { shape, tag, normal, depth } => {
                pts.par_chunks(1024).flat_map_iter(|c| Self::face_members(shape, *tag, *normal, ctx, c, depth + margin, margin)).collect()
            }
        }
    }
}

#[derive(Clone)]
pub enum Held {
    Number(f64),
    Field(Arc<Tape>),
}

/// Only a declared mirror asserts that geometry, supports and loads reflect; a plain hold may merely sit on a cut.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Boundary {
    Unspecified,
    Support,
    Mirror { axis: usize, at: f64 },
}

/// A Dirichlet condition: material in `region` is held at `value`.
pub struct Fix {
    pub boundary: Boundary,
    pub name: String,
    pub region: RegionSel,
    pub dofs: [bool; 3],
    /// Per axis displacement (elastic, mm), or temperature (heat: the first; with `film`, the ambient).
    pub value: [Held; 3],
    /// Heat: film coefficient in W/(mm^2 K), making the fix a Robin condition h (value - T).
    pub film: Option<f64>,
    /// Hold only the displacement along the surface normal (frictionless).
    pub normal: bool,
    /// Rigid motions left free: the value is held relative to their best fit, whose amplitudes are unknowns.
    pub free: Vec<Motion>,
    /// With free motions: hold the region rigidly but for them, pointwise, not its mean motion.
    pub rigid: bool,
}

/// Displacement per unit amplitude: omega x (p - at) + v (per radian for a turn, per mm for a slide).
#[derive(Clone, Copy, Debug, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct Motion {
    pub omega: V3,
    pub at: V3,
    pub v: V3,
}

impl Motion {
    /// Rotation about unit `axis` through `at` (per radian; stored as supplied, not normalised).
    pub fn turn(at: V3, axis: V3) -> Motion {
        Motion { omega: axis, at, v: [0.0; 3] }
    }

    /// Translation along unit `dir` (per mm; stored as supplied, not normalised).
    pub fn slide(dir: V3) -> Motion {
        Motion { omega: [0.0; 3], at: [0.0; 3], v: dir }
    }

    pub fn at(&self, p: V3) -> V3 {
        let r: V3 = std::array::from_fn(|k| p[k] - self.at[k]);
        let w = self.omega;
        [w[1] * r[2] - w[2] * r[1] + self.v[0], w[2] * r[0] - w[0] * r[2] + self.v[1], w[0] * r[1] - w[1] * r[0] + self.v[2]]
    }

    pub fn describe(&self) -> String {
        let f = |v: V3| format!("({})", v.map(|c| format!("{}", (c * 1e6).round() / 1e6 + 0.0)).join(", "));
        if self.omega == [0.0; 3] { format!("slide along {} (mm)", f(self.v)) } else { format!("turn about {} through {} (rad)", f(self.omega), f(self.at)) }
    }
}

/// A load of total size `total` spread over the material inside `region`,
/// proportional to volume (force in N, or heat power in W).
pub struct Load {
    pub name: String,
    pub region: RegionSel,
    pub total: [f64; 3],
    /// Totals over time (transient); `total` is then unused.
    pub total_t: Option<[Arc<Tape>; 3]>,
    /// Surface pressure (MPa): traction -p n on the surface inside `region`; `total` is then unused.
    pub pressure: Option<Arc<Tape>>,
    /// Torque (N mm) about the region's centroid, as a rigid rotation's forces; `total` is then unused.
    pub torque: Option<[f64; 3]>,
}

/// Heat from t = 0 to `duration` in `steps` equal backward Euler steps.
#[derive(Clone, Copy, Debug)]
pub struct Transient {
    pub duration: f64,
    pub steps: usize,
    pub initial: f64,
    /// Specific heat capacity, J/(kg K) (with the density field).
    pub capacity: f64,
}

pub struct Setup {
    pub physics: Physics,
    /// Shape field, already clipped to a bounded region.
    pub shape: Arc<Tape>,
    /// E (MPa) or conductivity (W/(mm K)); `coef_const` short-circuits sampling.
    pub coef: Arc<Tape>,
    pub coef_const: Option<f64>,
    /// Elastic: Poisson's ratio as a field (None: the physics' constant nu).
    pub nu: Option<Arc<Tape>>,
    /// Yield strength field (MPa): unread by the solve, but cells it varies across are split for claims.
    pub strength: Option<Arc<Tape>>,
    /// Body force density in N/mm^3 per unit of the `body` field (e.g. rho * g).
    pub body: Option<(Arc<Tape>, [f64; 3])>,
    pub fixes: Vec<Fix>,
    pub loads: Vec<Load>,
    pub lo: V3,
    pub hi: V3,
    pub h: f64,
    /// Nominal grid for proving planar pressure faces, shared by every comparison grid.
    pub pressure_grid: f64,
    pub tol: f64,
    /// Stresses closer than this to a fix region are reported separately (mm).
    pub support_margin: f64,
    /// Vibration modes to find (0 = static solve).
    pub modes: usize,
    /// Density (kg/m^3) for modal mass and heat capacity.
    pub density: Option<Arc<Tape>>,
    /// Needs `density`.
    pub transient: Option<Transient>,
    /// Split cells as a grid of this size (mm) would, no thin feature refused: a claim's
    /// comparison grids then differ from its own only as their sizes do.
    pub split_as: Option<f64>,
    /// Also run buckling for reversed loads: a summed solve's weight may be negative.
    pub both_ways: bool,
}

/// A local cell size in the material intersecting the negative side of `region`.
pub struct Refinement {
    pub region: Arc<Tape>,
    pub res: f64,
}

pub struct RefinedSetup {
    pub setup: Setup,
    pub refinements: Vec<Refinement>,
}

impl std::ops::Deref for RefinedSetup {
    type Target = Setup;

    fn deref(&self) -> &Setup {
        &self.setup
    }
}

impl std::ops::DerefMut for RefinedSetup {
    fn deref_mut(&mut self) -> &mut Setup {
        &mut self.setup
    }
}

#[derive(Clone, Copy)]
pub struct SetupRef<'a> {
    setup: &'a Setup,
    refinements: &'a [Refinement],
}

impl<'a> From<&'a Setup> for SetupRef<'a> {
    fn from(setup: &'a Setup) -> Self {
        Self { setup, refinements: &[] }
    }
}

impl<'a> From<&'a RefinedSetup> for SetupRef<'a> {
    fn from(s: &'a RefinedSetup) -> Self {
        Self { setup: &s.setup, refinements: &s.refinements }
    }
}

impl Setup {
    pub fn with_refinements(self, refinements: Vec<Refinement>) -> RefinedSetup {
        RefinedSetup { setup: self, refinements }
    }

    /// Cache key: this crate's code, every tape and setting, and the context projected to what the
    /// tapes read (solve in it); not tol (a tighter solve serves a looser one) nor names. None: unhashable.
    pub fn key(&self, ctx: &Ctx) -> Option<(u128, Ctx)> {
        self.key_with(ctx, "", &[])
    }

    /// `key` as a redesign asks it: its settings as `words`, and the fields it reads.
    pub fn key_with(&self, ctx: &Ctx, words: &str, tapes: &[&Tape]) -> Option<(u128, Ctx)> {
        SetupRef::from(self).key_as(ctx, words, tapes, self.both_ways)
    }

    pub fn key_both_ways(&self, ctx: &Ctx) -> Option<(u128, Ctx)> {
        SetupRef::from(self).key_as(ctx, "", &[], true)
    }
}

impl RefinedSetup {
    pub fn key(&self, ctx: &Ctx) -> Option<(u128, Ctx)> {
        self.key_with(ctx, "", &[])
    }

    pub fn key_with(&self, ctx: &Ctx, words: &str, tapes: &[&Tape]) -> Option<(u128, Ctx)> {
        SetupRef::from(self).key_as(ctx, words, tapes, self.both_ways)
    }

    pub fn key_both_ways(&self, ctx: &Ctx) -> Option<(u128, Ctx)> {
        SetupRef::from(self).key_as(ctx, "", &[], true)
    }
}

impl SetupRef<'_> {
    pub fn tol(self) -> f64 {
        self.setup.tol
    }

    pub fn key(self, ctx: &Ctx) -> Option<(u128, Ctx)> {
        self.key_as(ctx, "", &[], self.setup.both_ways)
    }

    pub fn key_both_ways(self, ctx: &Ctx) -> Option<(u128, Ctx)> {
        self.key_as(ctx, "", &[], true)
    }

    fn key_as(&self, ctx: &Ctx, words: &str, tapes: &[&Tape], both_ways: bool) -> Option<(u128, Ctx)> {
        // Every field named, so one added must be keyed too.
        let Setup {
            physics,
            shape,
            coef,
            coef_const,
            nu,
            strength,
            body,
            fixes,
            loads,
            lo,
            hi,
            h,
            pressure_grid,
            tol: _,
            support_margin,
            modes,
            density,
            transient,
            split_as,
            both_ways: _,
        } = self.setup;
        let mut fp = graph::Fingerprint::default();
        fp.str(words);
        if both_ways {
            fp.str("both ways");
        }
        let gravity = body.as_ref().map(|b| b.1);
        fp.str(&format!("{physics:?} {coef_const:?} {gravity:?} {lo:?} {hi:?} {h:?} {pressure_grid:?} {support_margin:?} {modes} {transient:?} {split_as:?}"));
        let mut slots: Vec<Option<&Tape>> = vec![Some(shape), Some(coef), nu.as_deref(), strength.as_deref(), density.as_deref(), body.as_ref().map(|b| &*b.0)];
        fp.word(fixes.len() as u64).word(loads.len() as u64);
        for Fix { name: _, region: _, boundary, dofs, value, film, normal, free, rigid } in fixes {
            fp.str(&format!("{boundary:?} {dofs:?} {film:?} {normal} {free:?} {rigid}"));
            for v in value {
                match v {
                    Held::Number(x) => _ = fp.word(0).f64(*x),
                    Held::Field(t) => {
                        fp.word(1);
                        slots.push(Some(t));
                    }
                }
            }
        }
        for Load { name: _, region: _, total, total_t, pressure, torque } in loads {
            fp.str(&format!("{total:?} {torque:?}"));
            slots.extend((0..3).map(|k| total_t.as_ref().map(|t| &*t[k])).chain([pressure.as_deref()]));
        }
        // Face tags are renumbered by the hashed question.
        let mut faces = Vec::new();
        for r in fixes.iter().map(|f| &f.region).chain(loads.iter().map(|l| &l.region)) {
            slots.push(Some(match r {
                RegionSel::Field(t) => {
                    fp.word(0);
                    t
                }
                RegionSel::Face { shape, tag, normal, depth } => {
                    fp.word(1).str(&format!("{normal:?} {depth:?}"));
                    faces.push(*tag);
                    shape
                }
            }));
        }
        fp.word(self.refinements.len() as u64);
        for Refinement { region, res } in self.refinements {
            fp.f64(*res);
            slots.push(Some(region));
        }
        slots.extend(tapes.iter().map(|t| Some(*t)));
        fp.word(slots.len() as u64);
        slots.iter().for_each(|s| _ = fp.word(s.is_some() as u64));
        let tapes: Vec<&Tape> = slots.into_iter().flatten().collect();
        let ctx = ctx.project(&tapes);
        let names = cache::question(&mut fp, &tapes, &ctx)?;
        faces.iter().for_each(|&t| _ = fp.word(names.tag(t) as u64));
        Some((cache::key(crate::code(), fp.value()), ctx))
    }
}

#[derive(serde::Serialize, serde::Deserialize)]
struct Cached {
    tol: f64,
    solution: Solution,
}

/// None on a looser tol or out-of-range ordinals: a clean cache miss.
fn cached_solution(cached: Cached, setup: &Setup, key: u128) -> Option<Solution> {
    let Cached { tol, mut solution } = cached;
    if tol > setup.tol || !solution.report.valid_for(setup) || solution.report.reactions.len() != setup.fixes.len() {
        return None;
    }
    (solution.report.cached, solution.key) = (true, Some(key));
    solution.report.name_from(setup);
    Some(solution)
}

fn cached_landing(mut landing: Landing, setup: &Setup) -> Option<Landing> {
    if !landing.report.valid_for(setup) || !landing.report.reactions.is_empty() {
        return None;
    }
    landing.report.cached = true;
    landing.report.name_from(setup);
    Some(landing)
}

/// Solve, cached on disk by `Setup::key`. A failed solve is not stored (a looser tol might reach it);
/// its setup is stored as `set_up_cached` would, failed or not, where none is yet.
pub fn solve_cached_checked<'a>(s: impl Into<SetupRef<'a>>, ctx: &Ctx) -> Result<Solution, SolveError> {
    solve_cached_at(s, ctx).map(|(sol, _)| sol)
}

/// `solve_cached_checked` with the tolerance the solve was made to: the setup's, or a tighter stored
/// solve's that served it.
pub fn solve_cached_at<'a>(s: impl Into<SetupRef<'a>>, ctx: &Ctx) -> Result<(Solution, f64), SolveError> {
    let s = s.into();
    let setup = s.setup;
    let key = s.key(ctx);
    let at = key.as_ref().map_or(ctx, |(_, at)| at);
    if let Some((k, _)) = key
        && let Some(cached) = cache::load::<Cached>("studies", k)
    {
        let tol = cached.tol;
        if let Some(mut sol) = cached_solution(cached, setup, k) {
            // Its report pruned from the cache apart from it, or unreadable, or another solve's: store it
            // again (reading it keeps it fresh).
            if sol.report.settled() && cache::load::<SolvedReport>(REPORTS, k).is_none_or(|r| r.tol != tol) {
                cache::store(REPORTS, k, &SolvedReport { tol, report: sol.report.clone() });
            }
            // Corners are not stored: attach them as the solve did.
            crate::solve::own_corners(&mut sol, setup, at);
            cache::served();
            return Ok((sol, tol));
        }
    }
    let mut sol = match set_up_key(s, ctx).filter(|&(k, _)| cache::enabled() && cache::load::<serde::de::IgnoredAny>("setups", k).is_none()) {
        Some((k, _)) => crate::solve::solve_keeping(s, at, &mut |landing| cache::store_if_absent("setups", k, &landing))?,
        None => solve_checked(s, at)?,
    };
    sol.key = key.as_ref().map(|(k, _)| *k);
    cache::computed();
    if let Some((k, _)) = key
        && sol.report.failure.is_none()
    {
        cache::store("studies", k, &Cached { tol: setup.tol, solution: sol.clone() });
        if sol.report.settled() {
            cache::store(REPORTS, k, &SolvedReport { tol: setup.tol, report: sol.report.clone() });
        }
    }
    Ok((sol, setup.tol))
}

/// Each stored solve's report (its reactions with it) apart from its fields, by the same key: a
/// whole solve can be hundreds of MB to read back, its report a few KB.
const REPORTS: &str = "solved-reports";

#[derive(serde::Serialize, serde::Deserialize)]
struct SolvedReport {
    tol: f64,
    report: Report,
}

/// The report of a settled solve stored for this setup at exactly its tolerance, without reading the
/// solve: the answer to "is this solved, and what holds it?" in the time a setup is read back. Only
/// the same tolerance: it sets how pressure is integrated, so a tighter solve's reactions balance
/// loads other than the ones this setup lands.
pub fn solved_report<'a>(s: impl Into<SetupRef<'a>>, ctx: &Ctx) -> Option<Report> {
    let s = s.into();
    let (k, _) = s.key(ctx)?;
    let SolvedReport { tol, mut report } = cache::load(REPORTS, k)?;
    if tol != s.setup.tol || !report.settled() || !report.valid_for(s.setup) || report.reactions.len() != s.setup.fixes.len() {
        return None;
    }
    report.cached = true;
    report.name_from(s.setup);
    Some(report)
}

/// `set_up`, cached on disk apart from solves; its key holds tol, to which pressure is integrated.
pub fn set_up_cached<'a>(s: impl Into<SetupRef<'a>>, ctx: &Ctx) -> Result<Landing, SolveError> {
    let s = s.into();
    let key = set_up_key(s, ctx);
    if let Some((k, _)) = key
        && let Some(landing) = cache::load::<Landing>("setups", k)
        && let Some(landing) = cached_landing(landing, s.setup)
    {
        cache::served();
        return Ok(landing);
    }
    let landing = set_up(s, key.as_ref().map_or(ctx, |(_, at)| at))?;
    cache::computed();
    if let Some((k, _)) = key {
        cache::store("setups", k, &landing);
    }
    Ok(landing)
}

fn set_up_key(s: SetupRef<'_>, ctx: &Ctx) -> Option<(u128, Ctx)> {
    s.key_as(ctx, &format!("set up to {:?}", s.setup.tol), &[], s.setup.both_ways)
}

/// `run` on each job, at most `n` at a time; results in job order.
pub fn at_once<J: Sync, T: Send>(n: usize, jobs: &[J], run: impl Fn(&J) -> T + Sync) -> Vec<T> {
    jobs.chunks(n.max(1)).flat_map(|some| some.par_iter().map(&run).collect::<Vec<T>>()).collect()
}

/// Solves of `need` bytes each that fit in available memory, at least one. `memory_estimate` is
/// 0.43 to 1.35x the true need, so they may fill 0.4 of it.
pub fn solves_at_once(need: f64) -> usize {
    memory::available().map_or(1, |have| (0.4 * have / need.max(1.0)) as usize).max(1)
}

#[cfg(test)]
mod cache_validation_tests {
    use super::*;
    use crate::report::{HeldIssue, Subject};

    fn tiny_setup(load_name: &str, fix_name: &str) -> (Setup, Ctx) {
        use ink_core::graph::{Graph, NodeId, UnOp, Var};
        let mut g = Graph::new();
        let (x, y, z) = (g.var(Var::X), g.var(Var::Y), g.var(Var::Z));
        let less = |g: &mut Graph, a: NodeId, k: f64| {
            let a = g.un(UnOp::Abs, a);
            let k = g.constant(k);
            g.sub(a, k)
        };
        let (bx, by, bz) = (less(&mut g, x, 2.0), less(&mut g, y, 1.0), less(&mut g, z, 1.0));
        let m = g.max(bx, by);
        let shape = g.max(m, bz);
        let one = g.constant(1.0);
        let left = g.add(x, one);
        let right = g.sub(one, x);
        let e = g.constant(1000.0);
        let t = |n: NodeId| Arc::new(Tape::new(&g, n));
        let setup = Setup {
            physics: Physics::Elastic { nu: 0.0 },
            shape: t(shape),
            coef: t(e),
            coef_const: Some(1000.0),
            nu: None,
            strength: None,
            body: None,
            fixes: vec![Fix {
                boundary: Boundary::Unspecified,
                name: fix_name.into(),
                region: RegionSel::Field(t(left)),
                dofs: [true; 3],
                value: [Held::Number(0.0), Held::Number(0.0), Held::Number(0.0)],
                film: None,
                normal: false,
                free: vec![],
                rigid: false,
            }],
            loads: vec![Load { name: load_name.into(), region: RegionSel::Field(t(right)), total: [0.0, 0.0, -1.0], total_t: None, pressure: None, torque: None }],
            lo: [-2.0, -1.0, -1.0],
            hi: [2.0, 1.0, 1.0],
            h: 1.0,
            pressure_grid: 1.0,
            tol: 1e-8,
            support_margin: 1.0,
            modes: 0,
            density: None,
            transient: None,
            split_as: None,
            both_ways: false,
        };
        (setup, Ctx::new(0.0, vec![]))
    }

    #[test]
    fn malformed_cached_ordinals_miss_cleanly() {
        let (orig, ctx) = tiny_setup("old_load", "old_fix");
        let (renamed, _) = tiny_setup("new_load", "new_fix");
        let sol = solve_checked(&orig, &ctx).unwrap();
        let landing = set_up(&orig, &ctx).unwrap();

        let cached: Cached = serde_json::from_slice(&serde_json::to_vec(&Cached { tol: orig.tol, solution: sol.clone() }).unwrap()).unwrap();
        let served = cached_solution(cached, &renamed, 42).expect("valid cached solution hits");
        assert!(served.report.cached);
        assert_eq!(served.report.applied[0].0, "new_load");
        assert_eq!(served.report.reactions[0].0, "new_fix");

        let back_landing: Landing = serde_json::from_slice(&serde_json::to_vec(&landing).unwrap()).unwrap();
        let served_landing = cached_landing(back_landing, &renamed).expect("valid cached landing hits");
        assert!(served_landing.report.cached);
        assert_eq!(served_landing.report.applied[0].0, "new_load");

        let mut bad_sol = sol;
        bad_sol.report.incomplete.push(Incomplete::Held(HeldIssue::AbsorbedSlivers { fix: 9, volume: 0.1, cells: 1, at: [0.0; 3] }));
        let bad_cached: Cached = serde_json::from_slice(&serde_json::to_vec(&Cached { tol: orig.tol, solution: bad_sol }).unwrap()).unwrap();
        assert!(cached_solution(bad_cached, &renamed, 42).is_none());

        let mut bad_landing = landing;
        bad_landing.report.surface_measures.push(SurfaceMeasure { name: "x".into(), kind: "load".into(), subject: Some(Subject::Load(9)), ..Default::default() });
        let bad_landing: Landing = serde_json::from_slice(&serde_json::to_vec(&bad_landing).unwrap()).unwrap();
        assert!(cached_landing(bad_landing, &renamed).is_none());
    }

    fn as_set_up(mut l: Landing) -> String {
        (l.report.cached, l.report.setup_ms) = (false, 0.0);
        serde_json::to_string(&l).unwrap()
    }

    #[test]
    fn a_solve_keeps_its_setup_as_set_up_gives_it() {
        let (mut setup, ctx) = tiny_setup("load", "wall");
        let RegionSel::Field(held) = &setup.fixes[0].region else { unreachable!() };
        setup.loads[0].region = RegionSel::Field(held.clone());
        let mut kept = None;
        crate::solve::solve_keeping((&setup).into(), &ctx, &mut |l| kept = Some(l)).unwrap();
        let cold = set_up(&setup, &ctx).unwrap();
        assert!(!cold.report.warnings.is_empty());
        assert_eq!(as_set_up(kept.expect("a solve keeps its setup")), as_set_up(cold));
    }

    #[test]
    fn a_cached_solve_leaves_its_setup() {
        for off in [false, true] {
            let dir = std::env::temp_dir().join(format!("ink-fem-setup-{}-{off}", std::process::id()));
            let mut child = std::process::Command::new(std::env::current_exe().unwrap());
            child.args(["--exact", "cache_validation_tests::setup_served_after_solve", "--ignored"]).env("XDG_CACHE_HOME", &dir);
            if off {
                child.env("INK_NO_CACHE", "1");
            } else {
                child.env_remove("INK_NO_CACHE");
            }
            let out = child.output().unwrap();
            let said = String::from_utf8_lossy(&out.stdout);
            assert!(out.status.success() && said.contains("1 passed"), "{said}{}", String::from_utf8_lossy(&out.stderr));
            assert_eq!(dir.join("ink/setups").exists(), !off);
            _ = std::fs::remove_dir_all(&dir);
        }
    }

    #[test]
    #[ignore = "run by a_cached_solve_leaves_its_setup, in a cache of its own"]
    fn setup_served_after_solve() {
        use std::sync::atomic::Ordering::Relaxed;
        let (setup, ctx) = tiny_setup("load", "wall");
        let cold = set_up(&setup, &ctx).unwrap();
        solve_cached_checked(&setup, &ctx).unwrap();
        let (hits, misses) = (cache::HITS.load(Relaxed), cache::MISSES.load(Relaxed));
        let after = set_up_cached(&setup, &ctx).unwrap();
        let kept = std::env::var_os("INK_NO_CACHE").is_none();
        assert_eq!(after.report.cached, kept);
        assert_eq!((cache::HITS.load(Relaxed) - hits, cache::MISSES.load(Relaxed) - misses), if kept { (1, 0) } else { (0, 1) });
        assert_eq!(as_set_up(after), as_set_up(cold));
        let solved = solve_cached_checked(&setup, &ctx).unwrap();
        let report = solved_report(&setup, &ctx);
        assert_eq!(report.is_some(), kept);
        if let Some(r) = report {
            assert!(r.cached && !r.reactions.is_empty());
            assert_eq!((r.reactions, r.reaction_moments, r.fix_footprints), (solved.report.reactions, solved.report.reaction_moments, solved.report.fix_footprints));
        }
        // A solve whose report the cache pruned leaves one again when it is served.
        if kept {
            let dir = std::path::PathBuf::from(std::env::var_os("XDG_CACHE_HOME").unwrap()).join("ink").join(REPORTS);
            std::fs::remove_dir_all(&dir).unwrap();
            assert!(solved_report(&setup, &ctx).is_none());
            assert!(solve_cached_checked(&setup, &ctx).unwrap().report.cached);
            assert!(solved_report(&setup, &ctx).is_some());
            // Valid JSON of another shape is rebuilt when the solve is served, not left to block the fast path.
            let (k, _) = SetupRef::from(&setup).key(&ctx).unwrap();
            cache::store(REPORTS, k, &serde_json::json!({"tol": "wrong"}));
            assert!(solved_report(&setup, &ctx).is_none());
            assert!(solve_cached_checked(&setup, &ctx).unwrap().report.cached);
            assert!(solved_report(&setup, &ctx).is_some());
        }
        // Only the stored solve's own tolerance: another integrates pressure otherwise.
        let mut setup = setup;
        for scale in [0.1, 100.0] {
            setup.tol *= scale;
            assert!(solved_report(&setup, &ctx).is_none(), "another tol (x{scale}) is not served the stored solve's reactions");
        }
    }

    #[test]
    fn local_refinement_intersects_cells_and_preserves_comparison_depth() {
        let (setup, ctx) = tiny_setup("load", "wall");
        let mut g = ink_core::graph::Graph::new();
        let x = g.var(ink_core::graph::Var::X);
        let x0 = g.constant(0.3);
        let width = g.constant(0.02);
        let dx = g.sub(x, x0);
        let d = g.un(ink_core::graph::UnOp::Abs, dx);
        let slab = g.sub(d, width);
        let region = Arc::new(Tape::new(&g, slab));
        let mut setup = setup.with_refinements(vec![Refinement { region: region.clone(), res: 0.4 }, Refinement { region, res: 0.01 }]);
        let sol = solve_checked(&setup, &ctx).unwrap();
        assert!(sol.report.converged, "{:?}", sol.report.failure);
        assert_eq!(sol.cell_size_at([0.3, 0.1, 0.1]), Some(0.125));
        assert_eq!(sol.cell_size_at([1.75, 0.1, 0.1]), Some(1.0));
        setup.refinements.pop();
        assert_eq!(solve_checked(&setup, &ctx).unwrap().cell_size_at([0.3, 0.1, 0.1]), Some(0.25));
        setup.h = 2.0;
        setup.split_as = Some(1.0);
        let landing = set_up(&setup, &ctx).unwrap();
        assert_eq!(landing.report.refine_depth, 2);
    }
}

// `code()`, the cache-key identity of this crate's code (build.rs); last, so it hashes the rest.
include!(concat!(env!("OUT_DIR"), "/code.rs"));
