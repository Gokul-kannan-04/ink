use crate::mechanism::states_model;
use crate::providers::unmeasured;
#[cfg(test)]
use crate::tests::BUILDING;
use crate::{gravity, no_gravity, simulate};
use ink_core::graph::{NodeId, Var};
use ink_lang::sexp::Sexp;
use ink_lang::{Doc, Form, InkError, ParamProvider, Reader, Refused, Reload, Steps};
use std::sync::{Arc, OnceLock};

pub struct Springs {
    pub run: bool,
    pub(super) sim: Arc<Run>,
}

impl Form for Springs {
    fn name(&self) -> &str {
        "springs"
    }
}

pub(super) const SPRINGS_USAGE: &str = "(springs): in the file run, simulate the joints its (stiffness ...) hold as springs over its (t-span A B): \
    each one's effort, reactions and (following-error PATH) are then its spring's. Without it a stiffness is no spring, and a joint \
    follows its written motion";

pub(super) fn springs_said(r: &mut Reader) -> bool {
    r.forms::<Springs>().iter().any(|s| s.run)
}

pub(super) const SIMULATE_USAGE: &str = "(simulate X0 [V0]): a coordinate's motion simulated forward from position X0 and speed V0 (default 0) at the start of \
    the file's (t-span A B), as the argument of an instance the root places, itself: (instance arm (arm (simulate 60))); the mechanism moves under \
    gravity, its loads and its actuators' (command PATH EFFORT), the other coordinates as written";

pub(super) const COMMAND_USAGE: &str = "(command PATH EFFORT): the effort the actuator PATH (a joint with effort-limits, by its instance path) supplies in a \
    simulation, N mm a turn or N a slide, a field of params, t and the simulated coordinates (a def of (simulate ...) and its (diff ... t)), clamped \
    to its effort limits there: a command past them is full effort, (command root/m/rotor 1e9) a DC motor at full voltage";

pub(super) const FOLLOWING_USAGE: &str = "(following-error PATH): in a simulation of the file's mechanism over its (t-span A B), how far joint PATH (one a \
    stiff coupling line's end rests on, or stating (stiffness K): a belt-driven carriage, a stepper's rotor) is past what the coordinates command \
    it to, its springs' deviation: mm a slide, deg a turn; a file reading one is simulated, its coordinates' written motion the command";

pub(super) fn run_of(r: &mut Reader) -> Arc<Run> {
    if let Some(f) = r.forms::<Simulated>().first() {
        return f.run.clone();
    }
    if let Some(f) = r.forms::<Springs>().first() {
        return f.sim.clone();
    }
    if let Some(f) = r.forms::<Following>().first() {
        return f.run.clone();
    }
    Arc::new(Run { reload: r.reloader(), names: OnceLock::new(), inputs: OnceLock::new(), sim: OnceLock::new() })
}

pub(super) fn taylor(r: &mut Reader, what: &str) -> ([usize; 6], NodeId) {
    let owns: [usize; 6] = ["position", "rate", "acceleration", "jerk", "snap", "moment"].map(|w| r.derived(&format!("{what} {w}")));
    owns.iter().for_each(|&k| r.solved(k));
    let g = r.graph();
    let [x, v, a, j, s, t0] = owns.map(|k| g.var(Var::Param(k as u32)));
    let t = g.var(Var::T);
    let dt = g.sub(t, t0);
    let mut field = g.constant(0.0);
    for (c, w) in [(s, 1.0 / 24.0), (j, 1.0 / 6.0), (a, 0.5), (v, 1.0), (x, 1.0)] {
        let cw = g.constant(w);
        let term = g.mul(cw, c);
        let carried = g.mul(field, dt);
        field = g.add(carried, term);
    }
    (owns, field)
}

pub struct Following {
    pub path: String,
    pub owns: [usize; 6],
    pub(super) run: Arc<Run>,
}

impl Form for Following {
    fn name(&self) -> &str {
        "following-error"
    }

    fn integration_inputs(&self) -> &[NodeId] {
        self.run.inputs.get().map_or(&[], Vec::as_slice)
    }

    fn provider(&self, doc: &Doc) -> Option<Arc<dyn ParamProvider>> {
        (!doc.states()).then(|| Arc::new(Simulating { run: self.run.clone(), of: Of::Joint(self.path.clone()), owns: self.owns }) as Arc<dyn ParamProvider>)
    }
}

pub struct Command {
    pub path: String,
    pub effort: NodeId,
    pub run: bool,
    pub(super) form: Sexp,
}

impl Form for Command {
    fn name(&self) -> &str {
        &self.path
    }
}

pub struct Simulated {
    pub field: NodeId,
    pub(super) speed: NodeId,
    pub owns: [usize; 6],
    pub line: u32,
    pub(super) x0: NodeId,
    pub(super) v0: NodeId,
    pub(super) run: Arc<Run>,
    pub(super) index: usize,
}

impl Form for Simulated {
    fn name(&self) -> &str {
        "simulate"
    }

    fn integrated_on(&self, field: NodeId, span: (f64, f64)) -> Option<Result<(), String>> {
        if field != self.field && field != self.speed {
            return None;
        }
        Some(self.run.sim().and_then(|sim| {
            sim.at(self.index, span.0)?;
            sim.at(self.index, span.1)?;
            Ok(())
        }))
    }

    fn integration_inputs(&self) -> &[NodeId] {
        self.run.inputs.get().map_or(&[], Vec::as_slice)
    }

    fn integrated_coordinate(&self) -> Option<NodeId> {
        Some(self.field)
    }

    fn provider(&self, doc: &Doc) -> Option<Arc<dyn ParamProvider>> {
        (!doc.states()).then(|| Arc::new(Simulating { run: self.run.clone(), of: Of::Coordinate(self.index), owns: self.owns }) as Arc<dyn ParamProvider>)
    }
}

pub fn simulation(doc: &Doc) -> Option<Result<Arc<simulate::Simulation>, String>> {
    let run = doc
        .forms::<Simulated>()
        .next()
        .map(|s| s.run.clone())
        .or_else(|| doc.forms::<Springs>().find(|s| s.run).map(|s| s.sim.clone()))
        .or_else(|| doc.forms::<Following>().next().map(|f| f.run.clone()))?;
    Some(run.sim())
}

pub(super) struct Run {
    reload: Option<Reload>,
    pub(super) names: OnceLock<Vec<String>>,
    pub(super) inputs: OnceLock<Vec<NodeId>>,
    sim: OnceLock<Result<Arc<simulate::Simulation>, String>>,
}

static SIMULATIONS: std::sync::Mutex<Vec<(u128, Arc<simulate::Simulation>)>> = std::sync::Mutex::new(Vec::new());

impl Run {
    pub(super) fn sim(&self) -> Result<Arc<simulate::Simulation>, String> {
        ink_kernel::once::get_or_compute(&self.sim, || self.made()).clone()
    }

    fn made(&self) -> Result<Arc<simulate::Simulation>, String> {
        let reload = self.reload.as_ref().ok_or("a simulation needs the file's source, to load it again")?;
        let said = |e: InkError| e.hint.as_ref().map_or(e.message.clone(), |h| format!("{}: {h}", e.message));
        let doc = reload.with_states("root").map_err(said)?;
        let mut fp = ink_core::graph::Fingerprint::default();
        fp.key(doc.sources());
        for (name, v) in &reload.overrides {
            fp.str(name).word(v.value.to_bits()).str(v.unit.map_or("", |u| u.name));
        }
        let key = fp.value();
        let made = || SIMULATIONS.lock().unwrap_or_else(std::sync::PoisonError::into_inner);
        let found = |made: &[(u128, Arc<simulate::Simulation>)]| made.iter().find(|(k, _)| *k == key).map(|(_, sim)| sim.clone());
        if let Some(sim) = found(&made()) {
            return Ok(sim);
        }
        #[cfg(test)]
        BUILDING.take().into_iter().for_each(|f| f());
        let g = gravity(&doc).ok_or_else(|| said(no_gravity()))?;
        let span = doc.t_span.ok_or_else(|| format!("a simulation runs over the file's span: it declares no (t-span A B) ({SIMULATE_USAGE})"))?;
        let (ctx, _) = doc.ctx_at(&reload.overrides, span.0)?;
        let starts: Vec<(f64, f64)> = doc.forms::<Simulated>().map(|s| (doc.scalar(s.x0, &ctx), doc.scalar(s.v0, &ctx))).collect();
        let springs = doc.forms::<Springs>().any(|s| s.run);
        let model = states_model(doc, reload, "root", g, springs).map_err(said)?;
        let sim = Arc::new(simulate::Simulation::start(model, span, &starts)?);
        let mut made = made();
        if let Some(sim) = found(&made) {
            return Ok(sim);
        }
        let mut k = 0;
        while made.len() >= 16 && k < made.len() {
            if Arc::strong_count(&made[k].1) == 1 {
                made.remove(k);
            } else {
                k += 1;
            }
        }
        made.push((key, sim.clone()));
        Ok(sim)
    }
}

enum Of {
    Coordinate(usize),
    Joint(String),
}

struct Simulating {
    run: Arc<Run>,
    of: Of,
    owns: [usize; 6],
}

impl Simulating {
    fn component(&self, sim: &simulate::Simulation) -> Result<(usize, f64), String> {
        match &self.of {
            Of::Coordinate(i) => Ok((*i, 1.0)),
            Of::Joint(path) => sim.released(path).map(|(i, turn)| (i, if turn { 180.0 / std::f64::consts::PI } else { 1.0 })),
        }
    }
}

impl ParamProvider for Simulating {
    fn name(&self) -> &str {
        "a coordinate's motion simulated forward from its forces ((simulate X0 V0))"
    }

    fn owns(&self) -> &[usize] {
        &self.owns
    }

    fn uses_t(&self) -> bool {
        true
    }

    fn warm_starts(&self) -> bool {
        false
    }

    fn provide(&self, params: &mut [f64], t: f64) -> Result<Option<String>, Refused> {
        let sim = self.run.sim()?;
        let (i, unit) = self.component(&sim)?;
        let x = sim.at(i, t)?;
        for (&k, v) in self.owns.iter().zip(x.into_iter().map(|x| unit * x).chain([t])) {
            params[k] = v;
        }
        let model = sim.model();
        Ok(unmeasured(&model.unsettled))
    }

    fn steps(&self, _params: &[f64], span: (f64, f64)) -> Option<Result<Steps, Refused>> {
        Some(self.run.sim().and_then(|sim| {
            let (i, _) = self.component(&sim)?;
            let mut ends: Vec<f64> = (0..=EVEN).map(|k| span.0 + (span.1 - span.0) * k as f64 / EVEN as f64).collect();
            sim.reach(span.1, |traj| {
                for t in traj.moments(i, span).into_iter().chain(traj.extremes(i, span, 2)).chain(traj.derivative_peaks(i, span)) {
                    if span.0 < t && t < span.1 {
                        ends.extend([t.next_down(), t.next_up()]);
                    }
                }
            });
            ends.sort_by(f64::total_cmp);
            ends.dedup();
            Ok(Steps {
                ends,
                unchecked: Vec::new(),
                loose: Vec::new(),
                basis: format!(
                    "measured at the middles of {EVEN} even steps and at the turning points of each simulated coordinate or following error and the extrema of its speed, with the minimum and maximum of its acceleration, jerk and snap, each the middle of a step of its own: an estimate between them"
                ),
            })
        })
        .map_err(Refused::from))
    }

    fn error(&self, params: &[f64], _t: f64) -> Option<Vec<f64>> {
        let sim = self.run.sim().ok()?;
        let (i, unit) = self.component(&sim).ok()?;
        let at = params[self.owns[5]];
        let mut w: Vec<f64> = sim.mass_band(i, at).iter().zip(sim.switch_band(i, at)).map(|(x, s)| unit * (x + s)).collect();
        if let Of::Joint(_) = &self.of {
            let (b, f) = (unit * sim.settled(i, at), sim.own(i));
            w.iter_mut().enumerate().for_each(|(d, x)| *x += b * f.powi(d as i32));
        } else if w.iter().all(|x| *x == 0.0) {
            return None;
        }
        w.push(0.0);
        Some(w)
    }

    fn reads(&self) -> Option<Vec<usize>> {
        let sim = self.run.sim().ok()?;
        let names = self.run.names.get()?;
        let model = sim.model();
        Some(model.reads.iter().filter_map(|n| names.iter().position(|m| m == n)).collect())
    }

    fn note(&self) -> Option<String> {
        Some(match self.run.sim.get() {
            Some(Ok(sim)) => sim.note(),
            _ => format!("the motion of each (simulate ...) coordinate is an estimate, {}; {}", simulate::EQUATIONS, simulate::INTEGRATOR),
        })
    }
}

pub(super) const EVEN: usize = 32;
