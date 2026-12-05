//! A solved study, its error in time, and the solve.
use super::*;

#[derive(Clone)]
pub(super) enum Stiffness {
    Field(std::sync::Arc<crate::tape::Tape>, Ctx),
    Value(f64),
}

pub struct SolvedStudy {
    pub sol: crate::Solution,
    pub physics: StudyPhysics,
    /// MPa, where it is one number.
    pub yield_strength: Option<f64>,
    pub(super) yield_field: Option<(std::sync::Arc<crate::tape::Tape>, Ctx)>,
    /// E (or k) and nu (heat's 0), which tell a cell of one material (`mixed`).
    pub(super) stiffness: [Stiffness; 2],
    /// Fixes on a symmetry plane: a modal study's modes are only those symmetric about it.
    pub(super) symmetry: Vec<String>,
    pub(super) alternate_low: Option<f64>,
    pub(super) mode_field: bool,
    pub(super) shape: NodeId,
    pub(crate) shape_field: (std::sync::Arc<crate::tape::Tape>, Ctx),
    pub(super) reads: std::sync::Arc<Readings>,
    /// The claim's own cell size (`split_as`), else its own.
    pub(super) judge: f64,
    pub(super) inputs: Vec<NodeId>,
    /// A fix moves its region: no compliance (MOVED_COMPLIANCE), and its
    /// shape derivative is not the boundary formula (`adjoint`).
    pub moved: bool,
    /// In the solution's fix order.
    pub fix_names: Vec<String>,
    /// The support margin solved with, mm (at least 2 cells).
    pub margin: f64,
}

/// What studies have read of one solve, kept beside it (`crate::solve_kept`):
/// every claim and ladder grid reruns the study and would read it all again.
pub(crate) struct Readings {
    /// Keyed by (judge, margin) bits: the cells and shape alone decide them.
    corners: std::sync::Mutex<Vec<((u64, u64), std::sync::Arc<crate::Corners>)>>,
    surfaces: std::sync::Mutex<Vec<((V3, f64), Option<(f64, f64)>)>>,
    /// None for a `SolvedStudy::copy`, whose fields are set again.
    measured: Option<std::sync::Mutex<Vec<(Asked, Option<Measured>)>>>,
}

/// A metric and all a study adds to its solve that measuring it reads: alike asked, alike measured.
#[derive(PartialEq)]
pub(super) struct Asked {
    metric: String,
    /// yield_strength, alternate_low, judge, margin.
    numbers: [Option<u64>; 4],
    mode_field: bool,
    moved: bool,
    cuts: usize,
    /// A solve kept by content does not carry names.
    names: [Vec<String>; 5],
}

impl Readings {
    pub(crate) fn new() -> Readings {
        Readings { corners: Default::default(), surfaces: Default::default(), measured: Some(Default::default()) }
    }

    /// `find` once per `key`. Found outside the lock: a survey runs on the
    /// thread pool, where a thread blocked on the lock could be handed work
    /// that needs it. Racing finders both run; the first is kept.
    fn once<K: PartialEq, T: Clone>(kept: &std::sync::Mutex<Vec<(K, T)>>, key: K, find: impl FnOnce() -> T) -> T {
        let held = |key: &K| kept.lock().expect("reads").iter().find(|(k, _)| k == key).map(|(_, v)| v.clone());
        if let Some(v) = held(&key) {
            return v;
        }
        let v = find();
        let mut kept = kept.lock().expect("reads");
        match kept.iter().find(|(k, _)| *k == key) {
            Some((_, first)) => first.clone(),
            None => {
                kept.push((key, v.clone()));
                v
            }
        }
    }
}

/// A transient's error in time: its peak against runs on steps twice and four times as long,
/// compared as claims compare grids (`claims::grid_error`). Backward Euler is first order, so each
/// difference is scaled to an exact doubling (25 steps halve to 13). An estimate, not a bound;
/// unbounded where the three do not converge (a pulse shorter than every step reads low alike).
pub struct TimeError {
    pub error: f64,
    pub how: String,
    pub steps: usize,
    pub basis: String,
}

/// None for no transient; one step alone is unbounded.
pub fn time_error(levels: &[(usize, f64, f64)], residual: f64) -> Option<TimeError> {
    let sig = crate::lang::claims::sig;
    let &(n, x, _) = levels.last()?;
    // Each run's longest step: a peak at a jump is read by it.
    let h = |k: usize| levels[k].2;
    let m = levels.len();
    let (error, how) = match m {
        1 => (f64::INFINITY, "one step, nothing to compare it with"),
        _ => {
            let x2 = x + (levels[m - 2].1 - x) * h(m - 1) / (h(m - 2) - h(m - 1));
            let x4 = (m > 2).then(|| x2 + (levels[0].1 - levels[1].1) * 2.0 * h(m - 1) / (h(0) - h(1)));
            // Peaks within the solves' residual are not apart.
            crate::lang::claims::grid_error(x, x2, x4, residual.max(f64::EPSILON) * x.abs())
        }
    };
    let how = how.replace("grids", "step counts");
    let others: Vec<String> = levels[..m - 1].iter().rev().map(|(k, v, _)| format!("{} on {k} steps", sig(*v))).collect();
    let error_is = match error.is_finite() {
        true => format!("its error in time about {} ({how}), an estimate of what its steps miss, not a bound", sig(error)),
        false => format!("no error in time can be read from them ({how}): its steps may all miss what they are too long to follow"),
    };
    let basis = format!("its peak over time, {} on {n} steps, against {}: {error_is}", sig(x), if others.is_empty() { "no other".to_string() } else { others.join(" and ") });
    Some(TimeError { error, how, steps: n, basis })
}

/// Why a study a fix moves has no compliance.
pub const MOVED_COMPLIANCE: &str = "a fix moves its region: compliance, the loads' work, leaves out the move's (a part pressed by a move reads 0 however stiff it is); read the fix's reaction for the force the move takes";

/// Past 5 degrees, linear kinematics' dropped motion (a bent beam shortens about theta / 3 of
/// its deflection) and stiffening outweigh the usual discretisation error.
pub(super) const LINEAR_ROTATION_LIMIT: f64 = 5.0 * std::f64::consts::PI / 180.0;

pub(crate) fn dropped_material(r: &crate::Report, physics: StudyPhysics) -> Option<String> {
    (r.dropped_cells > 0).then(|| {
        let at = r.dropped_at.map_or(String::new(), |p| format!(", including a cell near {p:?} mm"));
        let action = if matches!(physics, StudyPhysics::Heat { .. }) {
            "join it to the cooled part or give it a temperature fix or convection surface"
        } else {
            "hold it or join it to the supported part"
        };
        format!("{} mm^3 of material is not connected to any fix and was dropped{at}; {action}", ink_lang::command::measured(r.dropped_volume))
    })
}

impl SolvedStudy {
    /// A metric linear in the loads (`Study::linear_in_worst`), else None.
    pub(super) fn linear_value(&self, metric: &str) -> Option<Result<(f64, Option<V3>), String>> {
        let peak = |e: Result<crate::Extreme, String>| e.map(|e| (e.value, Some(e.at)));
        Some(match metric {
            "max-displacement" => peak(self.sol.max_nodal()),
            "max-stress" => peak(self.sol.max_cell_scalar()),
            // No single-material cell away from supports: the bound alone (`bound_band`).
            "min-safety-factor" => peak(self.min_safety_factor()).or_else(|why| self.safety_factor_between_reads(false).map(|b| (b.value, Some(b.at))).ok_or(why)),
            _ => return None,
        })
    }

    pub(super) fn with_solution(&self, sol: crate::Solution, mode_field: bool, reads: std::sync::Arc<Readings>) -> SolvedStudy {
        SolvedStudy {
            sol,
            physics: self.physics,
            yield_strength: self.yield_strength,
            yield_field: self.yield_field.clone(),
            stiffness: self.stiffness.clone(),
            symmetry: self.symmetry.clone(),
            alternate_low: self.alternate_low,
            mode_field,
            shape: self.shape,
            shape_field: self.shape_field.clone(),
            reads,
            judge: self.judge,
            inputs: self.inputs.clone(),
            moved: self.moved,
            fix_names: self.fix_names.clone(),
            margin: self.margin,
        }
    }

    /// For `Study::of_sums`: keeps the cell and shape readings, no metric.
    pub(super) fn copy(&self) -> SolvedStudy {
        let reads = std::sync::Arc::new(Readings {
            corners: std::sync::Mutex::new(self.reads.corners.lock().expect("reads").clone()),
            surfaces: std::sync::Mutex::new(self.reads.surfaces.lock().expect("reads").clone()),
            measured: None,
        });
        self.with_solution(self.sol.clone(), self.mode_field, reads)
    }

    /// Destructured in full so a new field must be classed as asked or the solve's own.
    fn asked(&self, metric: &str) -> Asked {
        let SolvedStudy {
            sol,
            // In `Setup::key`.
            physics: _,
            yield_field: _,
            stiffness: _,
            shape_field: _,
            // Read by no metric.
            shape: _,
            inputs: _,
            reads: _,
            yield_strength,
            symmetry,
            alternate_low,
            mode_field,
            judge,
            moved,
            fix_names,
            margin,
        } = self;
        let r = &sol.report;
        Asked {
            metric: metric.to_string(),
            numbers: [*yield_strength, *alternate_low, Some(*judge), Some(*margin)].map(|x| x.map(f64::to_bits)),
            mode_field: *mode_field,
            moved: *moved,
            cuts: r.possible_cuts.len(),
            names: [
                fix_names.clone(),
                symmetry.clone(),
                r.applied.iter().map(|e| e.0.clone()).collect(),
                r.reactions.iter().map(|e| e.0.clone()).collect(),
                r.free_motions.iter().map(|e| e.0.clone()).collect(),
            ],
        }
    }

    pub(super) fn measured(&self, metric: &str) -> Option<Measured> {
        let Some(kept) = &self.reads.measured else { return self.measure(metric) };
        Readings::once(kept, self.asked(metric), || self.measure(metric))
    }

    pub(crate) fn dropped_material(&self) -> Option<String> {
        dropped_material(&self.sol.report, self.physics)
    }

    pub(super) fn mode_hint(&self) -> &'static str {
        if self.sol.report.possible_cuts.is_empty() && self.sol.report.unstated_holds.is_empty() {
            "solve the whole part to include its antisymmetric vibration modes"
        } else {
            "for a symmetry cut declare (mirror name x coordinate) with its axis and position; for a physical restraint add (support) to the fix"
        }
    }

    pub(crate) fn hidden_modes_warning(&self) -> Option<String> {
        let r = &self.sol.report;
        if !r.possible_cuts.is_empty() {
            let names = r.possible_cuts.iter().map(|i| self.fix_names[i.0].as_str()).collect::<Vec<_>>().join(", ");
            Some(format!("a possible lower mode if the held face ({names}) is a symmetry cut. {}", self.mode_hint()))
        } else if !r.unstated_holds.is_empty() {
            let names = r.unstated_holds.iter().map(|&i| self.fix_names[i].as_str()).collect::<Vec<_>>().join(", ");
            Some(format!(
                "a possible lower mode if the hold ({names}), which holds one direction only and does not say what it is, is a cut of symmetry and no physical support. {}",
                self.mode_hint()
            ))
        } else if !self.symmetry.is_empty() && !r.modes.is_empty() {
            Some(format!("the vibration modes antisymmetric about the plane of symmetry '{}'. {}", self.symmetry.join(", "), self.mode_hint()))
        } else {
            None
        }
    }

    /// `(radius, cell)`: the tightest concave radius within 1.5 cells of a peak at `at` (0 at a
    /// crease) and the leaf cell size there; None deeper inside. Searched at the claim's `judge`
    /// cells: a coarser grid searching further once found a corner the claim's did not, and sent
    /// the claim to grids 64x finer.
    pub fn peak_surface(&self, at: V3) -> Option<(f64, f64)> {
        Readings::once(&self.reads.surfaces, (at, self.judge), || {
            let h = self.sol.cell_size_at(at).unwrap_or(self.sol.h);
            let seen = h * (self.judge / self.sol.h).min(1.0);
            let (t, ctx) = &self.shape_field;
            crate::surface_radius(t, ctx, at, 1.5 * seen, seen / 8.0).map(|(_, r)| (r, h))
        })
    }

    pub fn run(doc: &mut Doc, ctx: &Ctx, name: &str, opts: &RunOpts) -> R<SolvedStudy> {
        let (mut setup, physics, ys) = crate::study_setup(doc, ctx, name, opts.res, opts.tol)?;
        (setup.split_as, setup.both_ways) = (opts.split_as, opts.both_ways);
        let (mut sol, reads) = crate::solve_kept(doc, ctx, name, (&setup).into())?;
        // No geometric test tells a roller on a flat cut from a symmetry cut: buckle every
        // admissible reading, each with its own prestress.
        let candidates = &sol.report.possible_cuts;
        let mut alternate_low: Option<f64> = None;
        if !candidates.is_empty() && candidates.len() <= 3 && sol.report.buckle.is_some() {
            let mut axes = [false; 3];
            for f in &setup.fixes {
                if let crate::Boundary::Mirror { axis, .. } = f.boundary {
                    axes[axis] = true;
                }
            }
            let mut low = f64::INFINITY;
            let mut admissible = false;
            for mask in 1..(1 << candidates.len()) {
                let mut selected_axes = axes;
                let mut parallel = false;
                for (bit, &(i, axis, at)) in candidates.iter().enumerate() {
                    setup.fixes[i].boundary = if mask & (1 << bit) != 0 {
                        parallel |= std::mem::replace(&mut selected_axes[axis], true);
                        crate::Boundary::Mirror { axis, at }
                    } else {
                        crate::Boundary::Support
                    };
                }
                // Two parallel cuts bound no finite part; each alone still can.
                if parallel {
                    continue;
                }
                let factor = match crate::solve_cached_checked(&setup, ctx) {
                    Err(e) if e.is_invalid_mirror() => continue,
                    Ok(s) if s.valid().is_ok() && s.report.incomplete.is_empty() && s.report.dropped_cells == 0 => s.report.buckle.and_then(|b| b.answer()),
                    _ => None,
                };
                admissible = true;
                let Some((sector_low, _)) = factor else {
                    low = 0.0;
                    break;
                };
                low = low.min(sector_low);
            }
            if admissible {
                alternate_low = Some(low);
            } else {
                sol.report.possible_cuts.clear();
            }
        }
        let yield_strength = ys.and_then(|f| doc.g.as_const(f));
        let yield_field = ys.map(|f| {
            let f = doc.g.untagged(f);
            (std::sync::Arc::new(crate::tape::Tape::new(&doc.g, f)), ctx.clone())
        });
        let st = doc.form::<Study>(name).expect("a solved study exists");
        let shape = st.shape;
        let support_margin = st.support_margin.unwrap_or(crate::SUPPORT_MARGIN_MM);
        let moved = st.moved;
        let fix_names: Vec<String> = st.fixes.iter().map(|f| f.name.clone()).collect();
        let margin = support_margin.max(2.0 * sol.h);
        let symmetry = st.fixes.iter().filter(|f| matches!(f.boundary, crate::Boundary::Mirror { .. })).map(|f| f.name.clone()).collect();
        let inputs: Vec<NodeId> = crate::study_inputs(doc, name).into_iter().filter(|&f| f != shape).collect();
        let stiffness = [
            setup.coef_const.map_or_else(|| Stiffness::Field(setup.coef.clone(), ctx.clone()), Stiffness::Value),
            match (&setup.nu, setup.physics) {
                (Some(t), _) => Stiffness::Field(t.clone(), ctx.clone()),
                (None, crate::Physics::Elastic { nu }) => Stiffness::Value(nu),
                (None, crate::Physics::Heat) => Stiffness::Value(0.0),
            },
        ];
        let shape_field = (setup.shape.clone(), ctx.clone());
        let judge = opts.split_as.unwrap_or(sol.h);
        if matches!(physics, StudyPhysics::Elastic { .. }) && sol.report.modes.is_empty() && sol.valid().is_ok() {
            let within = crate::crease_margin(support_margin, judge);
            let key = (judge.to_bits(), within.to_bits());
            let corners = Readings::once(&reads.corners, key, || {
                // Unclipped: `study_setup`'s 2h pad differs across ladder grids (no sharing)
                // and is narrower than `Survey::inside`'s 4.5 judge probes.
                let f = doc.g.untagged(shape);
                let corner_shape = std::sync::Arc::new(crate::tape::Tape::new(&doc.g, f));
                std::sync::Arc::new(crate::Corners::new(corner_shape, ctx.clone(), setup.strength.clone(), judge, within))
            });
            sol.attach(corners);
        }
        Ok(SolvedStudy {
            sol,
            physics,
            yield_strength,
            yield_field,
            stiffness,
            symmetry,
            alternate_low,
            mode_field: false,
            shape,
            shape_field,
            reads,
            judge,
            inputs,
            moved,
            fix_names,
            margin,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// One solve asked three ways: `named` renames, `weak` yields at 100 MPa.
    const TWINS: &str = "(import \"std\")
(def part (min (move (box 24 8 8) 12 0 0) (move (box 8 8 24) 4 0 8)))
(study a (shape part) (elastic (E 200000MPa) (nu 0.3) (yield 250MPa)) (fix root (- 19 z)) (load tip (force 0 0 -50N) (region (- 23 x))) (res 2))
(study named (shape part) (elastic (E 200000MPa) (nu 0.3) (yield 250MPa)) (fix clamp (- 19 z)) (load push (force 0 0 -50N) (region (- 23 x))) (res 2))
(study weak (shape part) (elastic (E 200000MPa) (nu 0.3) (yield 100MPa)) (fix root (- 19 z)) (load tip (force 0 0 -50N) (region (- 23 x))) (res 2))";
    const STUDIES: [&str; 3] = ["a", "named", "weak"];

    const METRICS: [&str; 5] = ["max-stress", "min-safety-factor", "max-displacement", "compliance", "min-buckling-factor"];

    fn load() -> (Doc, Ctx) {
        static REGISTRY: ink_lang::Registry = ink_lang::Registry::new(&[&crate::Sim]);
        let doc = ink_lang::Doc::load_str_in(&REGISTRY, TWINS, "twins", std::path::Path::new("."), &[]).unwrap();
        let ctx = doc.ctx(&[], 0.0).unwrap();
        (doc, ctx)
    }

    fn said(m: Option<Measured>) -> String {
        format!("{m:?}")
    }

    #[test]
    fn what_is_read_of_a_solve_is_read_once_and_each_study_s_own_stays_its_own() {
        let alone = |study: &str, metric: &str, opts: &RunOpts| {
            let (mut doc, ctx) = load();
            said(SolvedStudy::run(&mut doc, &ctx, study, opts).unwrap().metric(metric))
        };
        for opts in [RunOpts::default(), RunOpts { res: Some(4.0), split_as: Some(2.0), ..RunOpts::default() }] {
            let (mut doc, ctx) = load();
            let mut readings = Vec::new();
            for round in 0..2 {
                for study in STUDIES {
                    for metric in METRICS {
                        let run = SolvedStudy::run(&mut doc, &ctx, study, &opts).unwrap();
                        assert_eq!(said(run.metric(metric)), alone(study, metric, &opts), "{study} {metric}, round {round}");
                        readings.push(run.reads.clone());
                    }
                }
            }
            assert!(readings.iter().all(|r| std::sync::Arc::ptr_eq(r, &readings[0])));
            let kept = &readings[0];
            assert_eq!(kept.measured.as_ref().unwrap().lock().unwrap().len(), STUDIES.len() * METRICS.len());
            assert!(kept.surfaces.lock().unwrap().len() <= 2);
        }
        let d = RunOpts::default();
        let of = |study: &str, metric: &str| {
            let (mut doc, ctx) = load();
            SolvedStudy::run(&mut doc, &ctx, study, &d).unwrap().metric(metric).unwrap()
        };
        let (a, named, weak) = (of("a", "min-safety-factor"), of("named", "min-safety-factor"), of("weak", "min-safety-factor"));
        assert!((a.value.clone().unwrap() / weak.value.clone().unwrap() - 2.5).abs() < 1e-9, "{a:?} {weak:?}");
        let margin = |m: &Measured| m.excluded.iter().find(|e| e.key == "support-margin").unwrap().what.clone();
        assert!(margin(&a).contains("'root'") && margin(&named).contains("'clamp'"), "{} | {}", margin(&a), margin(&named));
        let (mut doc, ctx) = load();
        let run = SolvedStudy::run(&mut doc, &ctx, "a", &d).unwrap();
        assert!(run.metric("max-temperature-of-nothing").is_none() && run.metric("max-temperature-of-nothing").is_none());
    }

    #[test]
    fn a_sum_leaves_out_the_corners_each_of_its_loads_passes_and_reads_what_all_surveyed_would() {
        // Regression: a sum's lazy corner survey once stopped at the first load's corners.
        const BAR: &str = "(import \"std\")
(def part (min (box 20 6 6) (box 80 4 4)))
(study left (shape part) (elastic (E 200000MPa) (nu 0.3) (yield 250MPa)) (fix hold (- (abs x) 1)) (load tip (force 0 0 -100N) (region (+ 39 x))) (res 1))
(study right (shape part) (elastic (E 200000MPa) (nu 0.3) (yield 250MPa)) (fix hold (- (abs x) 1)) (load tip (force 0 0 -100N) (region (- 39 x))) (res 1))";
        static REGISTRY: ink_lang::Registry = ink_lang::Registry::new(&[&crate::Sim]);
        let mut doc = ink_lang::Doc::load_str_in(&REGISTRY, BAR, "bar", std::path::Path::new("."), &[]).unwrap();
        let ctx = doc.ctx(&[], 0.0).unwrap();
        let opts = RunOpts::default();
        let (left, right) = (SolvedStudy::run(&mut doc, &ctx, "left", &opts).unwrap(), SolvedStudy::run(&mut doc, &ctx, "right", &opts).unwrap());
        let corner = |s: &SolvedStudy| s.metric("max-stress").unwrap().excluded.iter().find(|e| e.key == "sharp-corners").and_then(|e| e.at);
        assert!(corner(&left).is_some_and(|p| p[0] < 0.0) && corner(&right).is_some_and(|p| p[0] > 0.0), "{:?} {:?}", corner(&left), corner(&right));
        let mut sum = left.copy();
        assert!(sum.sol.set_sum(&[(1.0, &left.sol), (1.0, &right.sol)]));
        let settled = |s: &SolvedStudy| (s.sol.max_cell_scalar().unwrap(), s.min_safety_factor().unwrap());
        let read = [settled(&left), settled(&right), settled(&sum)];
        assert!(corner(&sum).is_some());
        for (s, (stress, factor)) in [&left, &right, &sum].into_iter().zip(read) {
            s.sol.survey_every_corner();
            let (all, all_factor) = settled(s);
            assert!(
                stress.value == all.value && stress.at == all.at && factor.value == all_factor.value,
                "{} at {:?} against {} at {:?}",
                stress.value,
                stress.at,
                all.value,
                all.at
            );
        }
        let mm = sum.sol.crease_margin().unwrap();
        let peak = sum.sol.max_cell_scalar().unwrap();
        assert!((peak.at[0].abs() - 10.0).abs() >= mm - sum.sol.h, "{peak:?} within {mm} mm of a step");
    }

    #[test]
    fn a_run_whose_fields_are_set_again_keeps_no_metric() {
        let (mut doc, ctx) = load();
        let run = SolvedStudy::run(&mut doc, &ctx, "a", &RunOpts::default()).unwrap();
        let once = run.metric("max-stress").unwrap().value.unwrap();
        let mut sum = run.copy();
        assert!(sum.reads.measured.is_none());
        for k in [1.0, 2.0, 3.0] {
            assert!(sum.sol.set_sum(&[(k, &run.sol)]));
            let x = sum.metric("max-stress").unwrap().value.unwrap();
            assert!((x / once - k).abs() < 1e-12, "{k}: {x} for {once}");
        }
    }
}
