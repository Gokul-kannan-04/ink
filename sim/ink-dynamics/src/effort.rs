use crate::providers::{Shared, Sprung, spring_effort, spring_steps, unmeasured};
use crate::{model, simulate};
use ink_lang::{Doc, Form, ParamProvider, Refused, Steps};
use std::sync::Arc;

pub(super) const RMS_USAGE: &str = "(effort-rms PATH): the RMS over the file's (t-span A B) of the effort the actuator PATH supplies (a joint with effort-limits, by \
    its instance path, root/arm/s/output), a torque a turn or a force a slide, as ink effort's rms: compare it with a record's continuous rating, \
    its unit said, e.g. (value (effort-rms root/arm/s/output) < (* 1N*m (get (get m.spec \"gearing\") \"rated-torque-Nm\")))";

#[derive(Clone)]
pub(super) struct Effort {
    pub(super) shared: Arc<Shared>,
    pub(super) actuator: usize,
    pub(super) owns: [usize; 1],
    pub(super) tol: f64,
}

impl Form for Effort {
    fn name(&self) -> &str {
        "effort"
    }

    fn provider(&self, _: &Doc) -> Option<Arc<dyn ParamProvider>> {
        Some(Arc::new(self.clone()))
    }
}

impl ParamProvider for Effort {
    fn name(&self) -> &str {
        "the actuator's effort along the motion (ink effort; its effort-limits claim)"
    }

    fn owns(&self) -> &[usize] {
        &self.owns
    }

    fn uses_t(&self) -> bool {
        true
    }

    fn on_demand(&self) -> bool {
        true
    }

    fn warm_starts(&self) -> bool {
        false
    }

    fn refusal(&self, params: &[f64], t: f64) -> Option<Refused> {
        match self.shared.sprung(self.actuator) {
            Err(why) => Some(why),
            Ok(Sprung::Spring { .. }) => self.provide(&mut params.to_vec(), t).err(),
            Ok(Sprung::No) => match self.shared.model() {
                Err(why) => Some(why),
                Ok((model, index)) => model.missing_mass(index[self.actuator]).or_else(|| model.left_out(index[self.actuator])),
            },
        }
    }

    fn provide(&self, params: &mut [f64], t: f64) -> Result<Option<String>, Refused> {
        if let Sprung::Spring { i, k } = self.shared.sprung(self.actuator)? {
            let sim = self.shared.springs().expect("a simulation of springs")?;
            params[self.owns[0]] = spring_effort(&sim, i, k, t)?;
            return Ok(None);
        }
        let (model, index) = self.shared.model()?;
        params[self.owns[0]] = model.point_effort(index[self.actuator], t, self.tol)?.effort;
        Ok(unmeasured(&model.unsettled))
    }

    fn error(&self, _params: &[f64], t: f64) -> Option<Vec<f64>> {
        let Ok(Sprung::Spring { i, k }) = self.shared.sprung(self.actuator) else {
            let (model, index) = self.shared.model().ok()?;
            let read = model.point_effort(index[self.actuator], t, self.tol).ok()?;
            return read.measured.then(|| vec![read.band]);
        };
        let sim = self.shared.springs()?.ok()?;
        Some(vec![k * sim.point_band(i, t)])
    }

    fn reads(&self) -> Option<Vec<usize>> {
        let (model, _) = self.shared.model().ok()?;
        let mut names: Vec<&String> = model.reads.iter().collect();
        let sim = self.shared.springs().and_then(Result::ok);
        if let Some(sim) = &sim {
            names.extend(&sim.model().reads);
        }
        let mut out: Vec<usize> = names.into_iter().filter_map(|n| self.shared.names.iter().position(|m| m == n)).collect();
        out.sort_unstable();
        out.dedup();
        Some(out)
    }

    fn note(&self) -> Option<String> {
        if let Ok(Sprung::Spring { .. }) = self.shared.sprung(self.actuator) {
            return Some(
                "its joint is released for the springs of the file's simulation: what it supplies is its spring's force, its stiffness times its \
                 following error (a stepper's holding torque against its load angle), an estimate known either way to within its stiffness times \
                 the following error's band at the span's end (measured, no bound: the simulation's note says how) and what the masses move it \
                 by, its limits read at the commanded speed"
                    .into(),
            );
        }
        let (model, index) = self.shared.model.get()?.as_ref().ok()?;
        let loss = model.loss_leaves_out(index[self.actuator]).then(|| {
            format!(
                "the loss its couplings charge to this effort rests on tensions that leave out what {} exert (moving with the joints whose balances \
                 give them, carried by no actuated or balancing joint): it can be off by up to its worst efficiency's share of what they need along \
                 its coordinates, and the claim is unknown where its margin is within that",
                model.unseparated.join(", ")
            )
        });
        let notes: Vec<String> = loss.into_iter().chain(model.moved_by_t_note()).collect();
        (!notes.is_empty()).then(|| notes.join("; "))
    }

    fn steps(&self, _params: &[f64], span: (f64, f64)) -> Option<Result<Steps, Refused>> {
        if let Ok(Sprung::Spring { i, k }) = self.shared.sprung(self.actuator) {
            let read = |sim: Arc<simulate::Simulation>| self.shared.model().map(|(m, index)| spring_steps(m, index[self.actuator], &sim, i, k, span, self.tol));
            return Some(self.shared.springs().expect("a simulation of springs").map_err(Refused::from).and_then(read));
        }
        Some(self.shared.model().and_then(|(m, index)| {
            let a = index[self.actuator];
            if let Some(why) = m.missing_mass(a) {
                return Err(why);
            }
            let mut s = match m.bounded(a) {
                Ok(plan) => bounded(m, a, self.tol, span, &plan, &m.steps_eased(span, a, self.tol)),
                Err(why) => {
                    let mut s = m.steps_eased(span, a, self.tol);
                    s.basis = format!("{}; this effort is not bounded between its moments ({why}): an estimate there", s.basis);
                    estimated(m, a, self.tol, span, &mut s, None);
                    s
                }
            };
            let middles = s.ends.windows(2).map(|w| ink_core::eval::span_mid((w[0], w[1])));
            let most = [span.0, span.1].into_iter().chain(middles).map(|t| m.read(t).bound[a]).fold(0.0, f64::max);
            if most > 0.0 {
                s.basis = format!(
                    "{}; this effort is read with them round, within {most:.6} of the real one at any angle of their spins (at most, over the steps), \
                     a part of its band with the rounding of its load, what its bodies' measures are known to and its couplings' loss where that \
                     rests on bodies they leave out: its claim holds at a moment where the effort, its band either way, lies within its limits \
                     (eased by its accuracy), fails where it lies past one, and is undecided between",
                    s.basis
                );
            }
            Ok(s)
        }))
    }
}

fn bounded(m: &model::Model, a: usize, tol: f64, span: (f64, f64), plan: &model::Plan, steps: &Steps) -> Steps {
    let b = m.bound_steps(a, tol, plan, steps);
    let mut s = b.steps;
    let how = "this effort is bounded over each step, not only read at its moments: interval arithmetic rounded outward over every moment of the \
               step at once (each moving body's acceleration and partial velocities, its mass, centre and inertia anywhere in their proven bounds, \
               a body spinning with a link read with its spin at rest too, what of it is not round about the spin taken at every angle, the loads, \
               the couplings' losses each way power may pass them, the drives' split over the step, its limits over the step's speeds), a step whose bound crosses a limit halved while that may settle it";
    let refused = !b.failed && b.unsettled.is_empty() && {
        let middles = s.ends.windows(2).map(|w| (w[0], w[1])).filter(|w| !s.unchecked.contains(w)).map(ink_core::eval::span_mid);
        [span.0, span.1].into_iter().chain(middles).any(|t| m.point_effort(a, t, tol).is_err())
    };
    let tail = match (b.failed, b.unsettled.len(), s.unchecked.is_empty(), refused) {
        (true, 0, _, _) => format!(" ({} halvings): it crosses a limit at a moment read, past its band there", b.halved),
        (true, n, _, _) => {
            format!(" ({} halvings): a moment read crossed a limit past its band there; {n} unsettled steps read at their moments alone: an estimate there", b.halved)
        }
        (false, 0, true, false) => format!(" ({} halvings, {} steps): within its limits at every moment of the span, not only at those read", b.halved, b.proven),
        (false, 0, false, false) => {
            format!(" ({} halvings): within its limits at every moment of its {} steps, not only at those read, the unchecked ones aside", b.halved, b.proven)
        }
        (false, 0, _, true) => format!(" ({} halvings, {} steps): a moment read was refused or left undecided, so not proven over the span", b.halved, b.proven),
        (false, n, _, _) => format!(
            " ({} halvings): within its limits throughout {} steps; {n} it did not settle (its bound still crossing a limit at the budget, as a \
             turn too fast for a step's bound leaves a body that is not round about it or not shown to spin with a link, or at the step's middle \
             within what the masses or the rounding are known to of one), read at their moments alone: an estimate there",
            b.halved, b.proven
        ),
    };
    s.basis = format!("{}; {how}{tail}", s.basis);
    if !b.unsettled.is_empty() {
        estimated(m, a, tol, span, &mut s, Some(&b.unsettled));
    }
    s
}

fn estimated(m: &model::Model, a: usize, tol: f64, span: (f64, f64), s: &mut Steps, only: Option<&[(f64, f64)]>) {
    let mine = |step: &(f64, f64)| only.is_none_or(|o| o.contains(step));
    let gaps: Vec<(f64, f64)> = m.rating_gaps(a, span, s, tol).into_iter().filter(mine).collect();
    s.loose.extend(gaps);
    let reads: Vec<((f64, f64), Vec<f64>)> = s
        .ends
        .windows(2)
        .enumerate()
        .map(|(i, w)| {
            let at = [ink_core::eval::span_mid((w[0], w[1]))].into_iter().chain((i == 0).then_some(span.0)).chain((i + 2 == s.ends.len()).then_some(span.1));
            ((w[0], w[1]), at.map(|t| m.read(t)).flat_map(|r| [r.effort[a].abs(), r.eased_margin(a, tol)]).collect())
        })
        .collect();
    let between = model::OFF_LINE * reads.iter().flat_map(|r| r.1.iter().step_by(2)).fold(0.0f64, |p, &x| p.max(x));
    let tight: Vec<(f64, f64)> = reads
        .iter()
        .filter(|(step, r)| mine(step) && r.iter().skip(1).step_by(2).any(|&x| x >= 0.0 && x < between) && !s.unchecked.contains(step) && !s.loose.contains(step))
        .map(|r| r.0)
        .collect();
    if !tight.is_empty() {
        s.basis = format!(
            "{}; this effort lies inside its limits{} by less than {between:.6}, the {}% of its peak a peak between the moments read may lie over \
             them, in {} of its steps read at their moments alone: those decide nothing",
            s.basis,
            if tol > 0.0 { format!(" (eased by its accuracy, {tol:.6})") } else { String::new() },
            100.0 * model::OFF_LINE,
            tight.len()
        );
        s.loose.extend(tight);
    }
}

#[derive(Clone)]
pub(super) struct Rmsing {
    pub(super) shared: Arc<Shared>,
    pub(super) actuator: usize,
    pub(super) owns: [usize; 1],
}

impl Form for Rmsing {
    fn name(&self) -> &str {
        "effort-rms"
    }

    fn provider(&self, _: &Doc) -> Option<Arc<dyn ParamProvider>> {
        Some(Arc::new(self.clone()))
    }
}

impl ParamProvider for Rmsing {
    fn name(&self) -> &str {
        "the RMS of an actuator's effort over the file's span (ink effort's rms; (effort-rms PATH))"
    }

    fn owns(&self) -> &[usize] {
        &self.owns
    }

    fn uses_t(&self) -> bool {
        false
    }

    fn on_demand(&self) -> bool {
        true
    }

    fn warm_starts(&self) -> bool {
        false
    }

    fn refusal(&self, params: &[f64], t: f64) -> Option<Refused> {
        let (model, index) = match self.shared.model() {
            Ok(m) => m,
            Err(why) => return Some(why),
        };
        match (model.span, self.shared.sprung(self.actuator)) {
            (None, _) | (_, Ok(Sprung::Spring { .. })) => self.provide(&mut params.to_vec(), t).err(),
            (_, Err(why)) => Some(why),
            (Some(_), Ok(Sprung::No)) => model.missing_mass(index[self.actuator]).or_else(|| model.left_out(index[self.actuator])),
        }
    }

    fn provide(&self, params: &mut [f64], _t: f64) -> Result<Option<String>, Refused> {
        let (model, index) = self.shared.model()?;
        let a = index[self.actuator];
        if let Some(why) = model.missing_mass(a) {
            return Err(why);
        }
        let span = model.span.ok_or_else(|| format!("an RMS effort is over the file's span: it declares no (t-span A B) ({RMS_USAGE})"))?;
        if let Sprung::Spring { i, k } = self.shared.sprung(self.actuator)? {
            let sim = self.shared.springs().expect("a simulation of springs")?;
            params[self.owns[0]] = k * sim.rms(i, span)?;
            return Ok(None);
        }
        params[self.owns[0]] = model.rms(a, span)?.0;
        Ok(unmeasured(&model.unsettled))
    }

    fn reads(&self) -> Option<Vec<usize>> {
        let (model, _) = self.shared.model().ok()?;
        Some(model.reads.iter().filter_map(|n| self.shared.names.iter().position(|m| m == n)).collect())
    }

    fn error(&self, _: &[f64], _t: f64) -> Option<Vec<f64>> {
        if let Ok(Sprung::Spring { i, k }) = self.shared.sprung(self.actuator) {
            let sim = self.shared.springs()?.ok()?;
            return Some(vec![k * sim.rms_band(i, self.shared.model().ok()?.0.span?)]);
        }
        let (model, index) = self.shared.model().ok()?;
        let band = model.rms(index[self.actuator], model.span?).ok()?.1;
        (band > 0.0).then(|| vec![band])
    }

    fn note(&self) -> Option<String> {
        if let Ok(Sprung::Spring { .. }) = self.shared.sprung(self.actuator) {
            return Some(
                "its joint is released for the springs of the file's simulation: its RMS effort is its spring's force's, its stiffness times its \
                 following error's RMS (Gauss-Legendre over each step of the simulation), an estimate known either way to within its stiffness \
                 times the following error's band at the span's end, the most the masses move it over the span, and each step across a \
                 switch's band there weighed by its share of the span (measured, no bound: the simulation's note says how)"
                    .into(),
            );
        }
        Some(
            "an RMS effort is an estimate: the effort at the middles of the efforts' steps over the file's span (the midpoint rule), each step \
              keeping it within 4% of its peak of the line through its neighbours"
                .into(),
        )
    }
}
