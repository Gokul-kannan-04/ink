//! The `(study ...)` form and the sim package.
use super::*;

/// Where a support or load acts: material where a field is negative, or
/// just under a named face (by provenance, optionally by normal).
#[derive(Clone, Debug)]
pub enum Region {
    Field(NodeId),
    Face { tag: String, normal: Option<V3>, depth: Option<f64> },
}

impl Region {
    pub(super) fn read(r: &mut Reader, e: &Sexp) -> R<Region> {
        let Some(parts) = e.list().filter(|l| l.first().and_then(|h| h.sym()) == Some("face")) else {
            return Ok(Region::Field(r.field(e)?));
        };
        let usage = "usage: (face name [(normal nx ny nz)] [(depth mm)]); names come from defs and (tag ...)";
        let Some(n) = parts.get(1) else { return Err(r.err_hint(e, "face needs a name", Some(usage.into()))) };
        let tag = match &n.k {
            SK::Sym(s) | SK::Str(s) => s.clone(),
            _ => return Err(r.err_hint(n, "face name must be a name", Some(usage.into()))),
        };
        let Some(tag) = r.tag(&tag) else {
            let hint = closest(&tag, r.graph().tag_names.iter().map(|s| s.as_str())).unwrap_or_else(|| usage.into());
            return Err(r.err_hint(n, format!("no piece built as (tag {tag} ...)"), Some(hint)));
        };
        let (mut normal, mut depth) = (None, None);
        for opt in &parts[2..] {
            match opt.list() {
                Some([h, a, b, c]) if h.sym() == Some("normal") => {
                    let v = [r.number(a)?, r.number(b)?, r.number(c)?];
                    normal = Some(ink_core::v3::direction(v).ok_or_else(|| r.err(opt, "normal must be non-zero (and finite)"))?);
                }
                Some([h, d]) if h.sym() == Some("depth") => depth = Some(r.number(d)?),
                _ => return Err(r.err_hint(opt, "bad face option", Some(usage.into()))),
            }
        }
        Ok(Region::Face { tag, normal, depth })
    }
}

#[derive(Clone, Copy, Debug)]
pub enum StudyPhysics {
    /// E and yield MPa; density kg/m^3 (the language's g/mm^3 times 1e6).
    Elastic { e: NodeId, nu: NodeId, density: Option<NodeId>, yield_strength: Option<NodeId> },
    /// k W/(m K); density kg/m^3 and capacity J/(kg K), for transient heat.
    Heat { k: NodeId, density: Option<NodeId>, capacity: Option<f64> },
}

/// Dirichlet condition: `dofs` of material points where `region < 0` held at `value`.
#[derive(Clone)]
pub struct StudyFix {
    pub boundary: crate::Boundary,
    pub name: String,
    pub region: Region,
    pub dofs: [bool; 3],
    /// Elastic: the region's prescribed displacement, mm. Heat: `value[0]` is
    /// the temperature (convection: the ambient's).
    pub value: [NodeId; 3],
    /// Convection: film coefficient W/(m^2 K) to an ambient temperature `value`.
    pub film: Option<f64>,
    /// Elastic: hold only the normal displacement (frictionless).
    pub normal: bool,
    /// Elastic: rigid motions of the region left free.
    pub free: Vec<crate::Motion>,
    /// With free motions: hold the region rigidly but for them, not its mean motion.
    pub rigid: bool,
}

/// Total `vector` (force in N, or [power W, 0, 0]) spread over material in `region`.
#[derive(Clone)]
pub struct StudyLoad {
    pub name: String,
    pub region: Region,
    pub vector: [f64; 3],
    /// Components as expressions of t (transient).
    pub vector_t: Option<[NodeId; 3]>,
    /// Instead of a total: traction -p n (MPa) on the surface inside the region.
    pub pressure: Option<NodeId>,
    /// Instead of a force: N mm about the region's centroid.
    pub torque: Option<[f64; 3]>,
    /// Components read from the model, numbers only at the motion's worst moment (`worst_reads`).
    pub from_model: Option<[NodeId; 3]>,
}

pub struct Study {
    pub name: String,
    pub shape: NodeId,
    pub physics: StudyPhysics,
    pub fixes: Vec<StudyFix>,
    pub loads: Vec<StudyLoad>,
    /// m/s^2, applied through the density field.
    pub gravity: Option<[f64; 3]>,
    pub res: Option<f64>,
    pub refinements: Vec<(NodeId, f64)>,
    /// Stresses within this distance (mm) of fix regions are reported apart.
    pub support_margin: Option<f64>,
    pub modes: Option<usize>,
    pub transient: Option<crate::Transient>,
    /// A fix moves its region, so no compliance (MOVED_COMPLIANCE).
    pub moved: bool,
    /// Each material property and its source: as written, or its `(material name)`.
    pub material_from: Vec<(String, String)>,
}

pub struct Sim;

impl Package for Sim {
    fn name(&self) -> &'static str {
        "sim"
    }

    fn forms(&self) -> &'static [&'static str] {
        &["study"]
    }

    fn code(&self) -> Option<u128> {
        Some(crate::code())
    }

    fn commands(&self) -> &'static [ink_lang::command::Command] {
        &crate::command::COMMANDS
    }

    fn check_command(&self, cmd: &str, a: &ink_lang::command::Args) -> R<()> {
        if cmd != "solve" {
            return Ok(());
        }
        let setup = a.flag("setup")?;
        if let Some(k) = ["points", "render", "size", "keys"].into_iter().find(|k| setup && a.get(k).is_some()) {
            return Err(InkError::msg(format!("--setup does not combine with --{k}: it reads the solved field, and --setup solves nothing")));
        }
        if a.get("plain").is_some() && a.get("points").or(a.get("render")).is_some() {
            return Err(InkError::msg("--plain does not combine with --points or --render"));
        }
        Ok(())
    }

    fn metrics(&self) -> &'static [(&'static str, &'static str)] {
        &[
            ("max-stress", "the peak von Mises stress (MPa) of an elastic study"),
            ("max-displacement", "the peak displacement (mm) of an elastic study"),
            ("compliance", "the compliance (N mm, the loads' work: lower is stiffer) of an elastic study"),
            (
                "min-safety-factor",
                "the least of the yield strength over the stress, point by point (each material's own yield where it is), of an elastic study whose material has (yield ...)",
            ),
            ("min-frequency", "the lowest natural frequency (Hz) of an elastic study with (modes n)"),
            (
                "min-buckling-factor",
                "the least factor on a static elastic study's loads that buckles it, by linear buckling analysis (an estimate: imperfections lower it, a thin shell's most)",
            ),
            ("max-temperature", "the peak temperature of a heat study (over time, if transient)"),
        ]
    }

    fn exclusions(&self) -> &'static [(&'static str, &'static str)] {
        &[
            ("support-margin", "the stress within the support margin of a fix that holds rigidly, where a clamp's or a pad's edge makes it singular (a symmetry plane has none)"),
            (
                "yield-between-reads",
                "a yield strength that falls between the points the stress is read at (a strip of weaker material narrower than the cells), counted at its least over each such cell",
            ),
            (
                "sharp-corners",
                "the stress within the support margin (at least two of the claim's cells) of a sharp inside corner (or a round under about 0.4 of a cell) on the part's surface that load passes, unbounded whatever the cells read: left out, the claim is on the stress beyond it, which converges as the cells shrink",
            ),
            (
                "rigid-motions",
                "the rigid motions a supported modal study's supports leave free, each a mode at 0 Hz: left out, the claim is on its elastic modes alone (a study with no fix is of a free part, and leaves them out without saying so)",
            ),
            (
                "buckling",
                "a buckle, which a linear static study does not model: where its loads may buckle it (a linear buckling factor whose band reaches 1; for a safety factor, reaches below it), or its linear buckling analysis gave no factor",
            ),
        ]
    }

    fn metric_order(&self, metric: &str) -> f64 {
        // Stress is the displacement's derivative: trilinear cells converge it at order 1.
        match metric {
            "max-stress" | "min-safety-factor" => 1.0,
            _ => 2.0,
        }
    }

    fn metric_quantity(&self, metric: &str) -> Option<Quantity> {
        match metric {
            "max-stress" => Some(Quantity::Pressure),
            "max-displacement" => Some(Quantity::Length),
            "compliance" => Some(Quantity::Torque),
            "min-frequency" => Some(Quantity::Frequency),
            "max-temperature" => Some(Quantity::Temperature),
            _ => None,
        }
    }

    fn read(&self, r: &mut Reader, form: &Sexp, _head: &str, args: &[Sexp]) -> R<std::sync::Arc<dyn Form>> {
        Ok(std::sync::Arc::new(read_study(r, form, args)?))
    }
}

impl Form for Study {
    fn name(&self) -> &str {
        &self.name
    }

    fn clock(&self) -> Option<(f64, f64)> {
        self.transient.map(|tr| (0.0, tr.duration))
    }

    fn results(&self) -> Vec<ResultSpec> {
        match self.physics {
            StudyPhysics::Heat { .. } => vec![ResultSpec::scalar("temperature", "°C"), ResultSpec::scalar("heat-flux", "W/mm²")],
            StudyPhysics::Elastic { .. } => vec![
                ResultSpec::scalar("von-mises", "MPa"),
                ResultSpec { vector: Some(["displacement-x", "displacement-y", "displacement-z"]), ..ResultSpec::scalar("displacement", "mm") },
                ResultSpec::scalar("displacement-x", "mm"),
                ResultSpec::scalar("displacement-y", "mm"),
                ResultSpec::scalar("displacement-z", "mm"),
            ],
        }
    }

    fn metrics(&self) -> Vec<&'static str> {
        match self.physics {
            StudyPhysics::Heat { .. } => vec!["max-temperature"],
            StudyPhysics::Elastic { yield_strength, .. } => {
                let mut m = vec!["max-stress", "max-displacement", "compliance"];
                m.extend(yield_strength.map(|_| "min-safety-factor"));
                m.extend(self.modes.map(|_| "min-frequency"));
                m.extend(self.modes.is_none().then_some("min-buckling-factor"));
                m
            }
        }
    }

    fn run(&self, doc: &mut Doc, ctx: &Ctx, opts: &RunOpts) -> R<Box<dyn Outcome>> {
        Ok(Box::new(SolvedStudy::run(doc, ctx, &self.name, opts)?))
    }

    fn linear_in_worst(&self, metric: &str) -> Option<bool> {
        // Static elastic peaks are seminorms of fields linear in the loads.
        let stat = matches!(self.physics, StudyPhysics::Elastic { .. }) && self.modes.is_none() && self.transient.is_none();
        match metric {
            "max-displacement" | "max-stress" if stat => Some(false),
            "min-safety-factor" if stat => Some(true),
            _ => None,
        }
    }

    fn besides_worst(&self) -> bool {
        self.gravity.is_some() || self.moved || self.loads.iter().any(|l| l.from_model.is_none())
    }

    fn run_each(&self, doc: &mut Doc, at: &[(Ctx, RunOpts)]) -> R<Vec<Box<dyn Outcome>>> {
        crate::solve_each(doc, at, &self.name)?;
        at.iter().map(|(ctx, opts)| self.run(doc, ctx, opts)).collect()
    }

    fn of_sums(&self, outcomes: &[&dyn Outcome], weights: &[Vec<f64>], metric: &str) -> Option<Vec<Measured>> {
        let solved: Vec<&SolvedStudy> = outcomes.iter().map(|o| o.as_any()?.downcast_ref()).collect::<Option<_>>()?;
        let mut sum = solved.first()?.copy();
        sum.sol.report.drop_buckling_warnings();
        (sum.sol.report.modeled_buckle, sum.alternate_low) = (None, None);
        weights
            .iter()
            .map(|row| {
                if let Some(i) = own_run(row) {
                    return solved[i].metric(metric);
                }
                let terms: Vec<(f64, &crate::Solution)> = row.iter().copied().zip(solved.iter().map(|s| &s.sol)).collect();
                if !sum.sol.set_sum(&terms) {
                    return None;
                }
                sum.sol.report.buckle = Some(match crate::buckle_of_sum(&terms) {
                    Ok(low) => crate::Buckle::bound(low),
                    Err(why) => crate::Buckle::failed(format!("not bounded at this moment of the motion: {why}")),
                });
                sum.metric(metric)
            })
            .collect()
    }

    fn steady_besides(&self, doc: &mut Doc, at: &[Ctx], opts: &RunOpts) -> Result<(), String> {
        let modelled: Vec<bool> = self.loads.iter().map(|l| l.from_model.is_some()).collect();
        let mut first: Option<(u128, f64)> = None;
        for ctx in at {
            let (mut setup, _, _) = crate::study_setup(doc, ctx, &self.name, opts.res, opts.tol).map_err(|e| e.message)?;
            for (load, _) in setup.loads.iter_mut().zip(&modelled).filter(|(_, m)| **m) {
                (load.total, load.torque) = ([0.0; 3], load.torque.map(|_| [0.0; 3]));
            }
            let Some((key, _)) = setup.key(ctx) else { return Err(format!("study '{}' is not one the solver can tell from another by what it reads", self.name)) };
            match first {
                None => first = Some((key, ctx.t)),
                Some((k, _)) if k == key => {}
                Some((_, t)) => {
                    return Err(format!(
                        "study '{}' is another study at t = {} than at t = {t}: something in it besides the loads it reads of the model follows t or the motion (a pressure, a \
                         material, a support's move, a region or its shape)",
                        self.name, ctx.t
                    ));
                }
            }
        }
        Ok(())
    }

    fn worst_reads(&self) -> Vec<(String, Vec<NodeId>)> {
        self.loads.iter().filter_map(|l| Some((format!("load '{}' ({})", l.name, if l.torque.is_some() { "N*mm" } else { "N" }), l.from_model?.to_vec()))).collect()
    }

    fn unavailable_in(&self, doc: &Doc, ctx: &Ctx, metric: &str) -> Option<String> {
        self.unavailable(metric).or_else(|| self.check_load_clock(doc, ctx).err().map(|e| e.message))
    }

    fn unavailable(&self, metric: &str) -> Option<String> {
        match metric {
            "compliance" if self.moved => Some(MOVED_COMPLIANCE.to_string()),
            _ => None,
        }
    }
}

impl Study {
    pub(crate) fn check_load_clock(&self, doc: &Doc, ctx: &Ctx) -> R<()> {
        if let Some(tr) = self.transient {
            for &f in self.loads.iter().filter_map(|l| l.vector_t.as_ref()).flatten() {
                crate::lang::motion::check_local_clock(doc, ctx, f, (0.0, tr.duration))?;
            }
        }
        Ok(())
    }
}

/// The run a sum's weights select, to rounding; any larger weight is kept (2^-41 of a 2^40 N load is 1 N).
fn own_run(row: &[f64]) -> Option<usize> {
    (0..row.len()).find(|&i| row.iter().enumerate().all(|(k, w)| (w - f64::from(k == i)).abs() <= 16.0 * f64::EPSILON))
}

#[cfg(test)]
mod own_run_tests {
    #[test]
    fn a_small_weight_is_a_sum_and_rounding_is_its_own_run() {
        let w = 2f64.powi(-41);
        assert_eq!(super::own_run(&[1.0 - w, w]), None);
        assert_eq!(super::own_run(&[1.0, 1e-17]), Some(0));
        assert_eq!(super::own_run(&[-2e-16, 1.0]), Some(1));
    }
}
