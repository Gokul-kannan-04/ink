use super::{Coordinate, Model, Moment, Num, ROUNDING, V3};
use crate::steps::{MAX_STEPS, START_STEPS};
use ink_core::eval::{Ctx, span_mid};
use ink_core::graph::{NodeId, Var};
use ink_core::interval::I;
use ink_core::tape::Tape;
use ink_core::v3::norm;
use ink_lang::{Doc, Steps};
use rayon::prelude::*;
use std::collections::{HashMap, HashSet};
use std::sync::Arc;

pub(super) struct Tracked {
    curvature: Vec<Tape>,
    values: Vec<Num>,
    rates: Vec<Num>,
    unit: Option<f64>,
    group: Option<usize>,
    serves: Vec<usize>,
}

impl Tracked {
    /// Taylor bound on f'' about the step's centre. Every order's rate must be finite:
    /// differentiating either side of a jump can give zero.
    fn curvature_fits(&self, step: (f64, f64), params: &[f64], fits: impl Fn(f64) -> bool) -> bool {
        use ink_core::interval::{add_up, mag, mul_up};
        if self.curvature.is_empty() {
            return false;
        }
        let t = span_mid(step);
        let centre = Ctx { t_span: Some((t, t)), ..Ctx::new(t, params.to_vec()) };
        let radius = (t - step.0).max(step.1 - t).next_up();
        let origin = [I::point(0.0); 3];
        let (mut sum, mut factor) = (0.0, 1.0); // factor = radius^k / k!
        for (k, derivative) in self.curvature.iter().enumerate() {
            let coefficient = mag(ink_core::eval::eval_interval(derivative, &centre, origin, None));
            sum = add_up(sum, mul_up(factor, coefficient));
            if !fits(sum) {
                return false;
            }
            let Some(next) = crate::steps::rate(derivative, &centre, origin, step) else { return false };
            factor = mul_up(factor, (radius / (k + 1) as f64).next_up());
            if fits(add_up(sum, mul_up(factor, next))) {
                return true;
            }
        }
        false
    }
}

pub struct Serve<'a> {
    pub reaction: usize,
    pub claim: usize,
    pub frame: Option<&'a (dyn Fn(f64) -> [f64; 12] + Sync)>,
}

impl Serve<'_> {
    fn wrench(&self, m: &Moment) -> (V3, V3) {
        let w = &m.reactions[self.reaction];
        match self.frame {
            Some(frame) => w.in_frame(&frame(m.t)),
            None => w.local(),
        }
    }
}

pub(super) struct Chosen {
    steps: Steps,
    rest: Vec<bool>,
    bounds: Vec<Vec<f64>>,
}

impl Chosen {
    fn step_at(&self, t: f64) -> (usize, (f64, f64)) {
        let ends = &self.steps.ends;
        let j = ends.partition_point(|&e| e <= t).clamp(1, ends.len() - 1) - 1;
        (j, (ends[j], ends[j + 1]))
    }
}

pub const STEPS: &str = "measured at the span's two ends and at the middle of each step, each moment an actuator's limit may jump (a select \
    or floor on t) isolated by bisection to the resolution of t in a step of its own, so jumps apart in t are found apart; a step a limit may \
    jump in whose range over it, by intervals, can cross the effort is loose; steps split until, inside each, no coordinate's speed or \
    acceleration, no moving body's rotation, translation's acceleration or partial velocity, no carried body's shift's speed or acceleration, and no \
    load's force or torque, can stray from its value at the middle by more than 1% (of its peak; of a turn, of a radian's sine): max|f''| h^2 / 8 from \
    bounds of their rates over the step, the bodies spinning with one link read with the spin at rest where they are round about its axis, or where \
    their departure from round (their mass off the axis, their inertia not round about it), bounded over each step with the spin's and its frame's \
    rates, can move no effort by more than 1% of its peak, or, their spin past the steps' budget, no actuator's effort past its claim's margin: read \
    round, each effort then within that bound of the real one at any angle; then until each effort lies within 4% of its peak of the line through \
    its neighbours; and a step of its own where an actuator's effort, or its margin to a limit, turns back near its extreme between the moments \
    measured (by bisection on the sign of its rate); a directly ranged rating that can still cross the measured effort inside its step leaves it loose: an estimate between steps";

pub const REACTION_STEPS: &str = "for this claim on a reaction, besides: what only the reaction carries (a part t moves) tracked so too, and each of its \
    components in the claim's frame within 4% of its peak of the line through its neighbours, and what is not known of a spinning body it \
    carries moving it by no more than that over a step, with a step at each located component extreme";

const SHARE: f64 = 0.01;

pub const OFF_LINE: f64 = 4.0 * SHARE;

#[derive(Default)]
pub(super) struct Tracker {
    seen: HashMap<(Vec<NodeId>, Option<usize>, Vec<usize>), usize>,
    out: Vec<Tracked>,
    partials: Vec<Vec<(NodeId, Option<usize>)>>,
}

impl Tracker {
    pub(super) fn add(&mut self, d: &mut Doc, values: &[NodeId], unit: Option<f64>, group: Option<usize>, serves: &[usize]) {
        if unit.is_none() && values.len() > 1 {
            for n in values {
                self.track(d, std::slice::from_ref(n), None, group, serves);
            }
        } else {
            self.track(d, values, unit, group, serves);
        }
    }

    fn track(&mut self, d: &mut Doc, values: &[NodeId], unit: Option<f64>, group: Option<usize>, serves: &[usize]) -> Option<usize> {
        if !values.iter().any(|&n| d.g.depends_on(n, |x| x == Var::T) || d.solves_read(&[n]).iter().any(|&i| d.solves[i].on_t)) {
            return None;
        }
        let index = self.seen.entry((values.to_vec(), group, serves.to_vec())).or_insert_with(|| {
            let rates: Vec<NodeId> = values.iter().map(|&n| d.derivative(n, Var::T)).collect();
            let values = values.iter().map(|&n| Num::of(&d.g, n)).collect();
            let rates = rates.iter().map(|&n| Num::timed(d, n)).collect();
            self.out.push(Tracked { curvature: Vec::new(), values, rates, unit, group, serves: serves.to_vec() });
            self.out.len() - 1
        });
        Some(*index)
    }

    pub(super) fn partial(&mut self, d: &mut Doc, values: &[NodeId], group: Option<usize>, serves: &[usize]) {
        let parts: Vec<_> = values
            .iter()
            .map(|&n| {
                let index = self.track(d, &[n], None, group, serves).filter(|_| !d.solves_read(&[n]).iter().any(|&i| d.solves[i].on_t));
                (n, index)
            })
            .collect();
        if parts.iter().any(|(_, i)| i.is_some()) {
            self.partials.push(parts);
        }
    }

    pub(super) fn finish(mut self, d: &mut Doc, model: &Model, t: f64) -> Vec<Tracked> {
        debug_assert_eq!(model.params.len(), d.params.len(), "tracking requires the compiled document's full parameter table");
        if self.partials.is_empty() {
            return self.out;
        }
        let Ok(ctx) = model.ctx(t) else { return self.out };
        for parts in self.partials {
            let samples: Vec<_> = parts.iter().map(|&(n, _)| d.scalar(n, &ctx).abs()).collect();
            let peak = samples.iter().copied().fold(0.0, f64::max);
            for ((n, index), sample) in parts.into_iter().zip(samples) {
                let Some(i) = index else { continue };
                let q = &mut self.out[i];
                if sample > ROUNDING * peak || !q.curvature.is_empty() {
                    continue;
                }
                let mut derivative = d.g.derivative(n, Var::T);
                for _ in 0..5 {
                    if d.g.reachable(&[derivative]).len() > 8192 {
                        break;
                    }
                    derivative = d.g.derivative(derivative, Var::T);
                    q.curvature.push(Tape::new(&d.g, derivative));
                }
            }
        }
        self.out
    }
}

/// NaN (an infinite bound times a zero weight) is no bound and must stay one, never 0.
fn worst(a: f64, b: f64) -> f64 {
    if a.is_nan() || b.is_nan() { f64::NAN } else { a.max(b) }
}

#[cfg(test)]
thread_local! {
    pub(crate) static CHOSEN: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

impl Model {
    pub fn over(&self, span: (f64, f64), t: f64) -> Arc<Moment> {
        let c = self.chosen(span, None, None);
        let m = self.moment(t, &c.rest);
        let (j, step) = c.step_at(t);
        let reach = self.through(&m, &c.rest, step);
        let m = m.passing_within(&reach);
        let coupled = reach.f;
        if c.bounds[j].iter().chain(&coupled).all(|b| *b == 0.0) {
            return m;
        }
        let mut m = (*m).clone();
        m.set_coordinate_band(c.bounds[j].iter().zip(&coupled).map(|(x, y)| x + y).collect());
        Arc::new(m)
    }

    pub fn rms(&self, a: usize, span: (f64, f64)) -> Result<(f64, f64), String> {
        let steps = self.steps(span);
        if let Some(&(x, y)) = steps.unchecked.first() {
            return Err(format!("its effort over [{x}, {y}] is not measured (a coordinate's position or speed may jump there: an impulse), so its RMS over the span is not found"));
        }
        let (mut sum, mut time, mut band) = (0.0, 0.0, 0.0f64);
        for w in steps.ends.windows(2) {
            let m = self.over(span, span_mid((w[0], w[1])));
            if let Some(why) = self.refusal(a, &m) {
                return Err(why);
            }
            sum += (w[1] - w[0]) * m.effort[a] * m.effort[a];
            time += w[1] - w[0];
            band = band.max(self.effort_band(a, &m));
        }
        Ok(((sum / time).sqrt(), band))
    }

    pub fn read(&self, t: f64) -> Arc<Moment> {
        match self.span {
            Some(s) if s.0 <= t && t <= s.1 => self.over(s, t),
            _ => self.at(t),
        }
    }

    pub fn steps(&self, span: (f64, f64)) -> Steps {
        self.chosen(span, None, None).steps.clone()
    }

    pub fn steps_eased(&self, span: (f64, f64), a: usize, tol: f64) -> Steps {
        self.chosen(span, None, (tol > 0.0).then_some((a, tol))).steps.clone()
    }

    pub fn steps_for(&self, span: (f64, f64), serve: &Serve) -> Steps {
        self.chosen(span, Some(serve), None).steps.clone()
    }

    pub fn shaken(&self, span: (f64, f64), serve: Option<&Serve>, r: usize, t: f64) -> (Arc<Moment>, Vec<(f64, f64, V3)>) {
        let c = self.chosen(span, serve, None);
        let m = self.moment(t, &c.rest);
        let (_, step) = c.step_at(t);
        let mut shakes = self.spin_shakes(r, &c.rest, &self.step_ctx(step), &Ctx::new(t, self.params.clone()));
        let reach = self.through(&m, &c.rest, step);
        let m = m.passing_within(&reach);
        let (f, mo) = reach.r[r];
        if (f, mo) != (0.0, 0.0) {
            shakes.push((f, mo, std::array::from_fn(|k| m.reactions[r].frame[9 + k])));
        }
        (m, shakes)
    }

    fn spin_shakes(&self, r: usize, rest: &[bool], over: &Ctx, at: &Ctx) -> Vec<(f64, f64, V3)> {
        self.groups
            .iter()
            .enumerate()
            .filter(|&(g, _)| rest[g] && self.carries(r, g))
            .map(|(_, gr)| {
                let (f, mo, _) = gr.shakes(self.departure(gr), over, self.gravity);
                (f, mo, std::array::from_fn(|k| gr.turn.frame[9 + k].at(at)))
            })
            .chain(self.unknown_shakes(r, over, at))
            .collect()
    }

    pub fn tension_band(&self, c: usize, t: f64, span: Option<(f64, f64)>) -> Option<(Vec<f64>, Vec<f64>)> {
        if self.balances.is_empty() {
            return None;
        }
        let (m, reach) = match span {
            Some(span) if span.0 <= t && t <= span.1 => {
                let c = self.chosen(span, None, None);
                let m = self.moment(t, &c.rest);
                let (_, step) = c.step_at(t);
                let reach = self.through(&m, &c.rest, step);
                (m, reach)
            }
            _ => {
                let (m, ctx) = (self.at(t), Ctx::new(t, self.params.clone()));
                let reach = self.spread(&m, &self.departures(&[], &ctx, &ctx));
                (m, reach)
            }
        };
        let lines = self.couplings[c].line_range();
        if self.tension_loss_unknown(&m, c).is_some() {
            let centre: Vec<f64> = lines.map(|l| m.tensions[l]).collect();
            return Some((vec![f64::INFINITY; centre.len()], centre));
        }
        let (centre, widths): (Vec<f64>, Vec<f64>) = lines
            .map(|l| {
                let (x, w) = (*m.tensions.get(l)?, *reach.t.get(l)?);
                Some((x, if m.fixed.get(l) == Some(&true) && x - w < 0.0 { f64::INFINITY } else { w }))
            })
            .collect::<Option<Vec<_>>>()?
            .into_iter()
            .unzip();
        widths.iter().any(|w| *w != 0.0).then_some((widths, centre))
    }

    #[cfg(test)]
    pub(crate) fn round_read(&self, t: f64, step: (f64, f64)) -> (Arc<Moment>, Vec<f64>, Vec<f64>, Vec<Vec<(f64, f64, V3)>>) {
        let rest = vec![true; self.groups.len()];
        let m = self.moment(t, &rest);
        let (at, over) = (Ctx::new(t, self.params.clone()), self.step_ctx(step));
        let reach = self.through(&m, &rest, step);
        let m = m.passing_within(&reach);
        let own = self.bounds(&[step], &rest).remove(0);
        let unknown = self.unknown_moves(&over);
        let bound_f: Vec<f64> = (0..self.coords.len()).map(|k| own.iter().map(|d| d[k]).sum::<f64>() + unknown[k] + reach.f[k]).collect();
        let shakes = (0..self.reactions.len())
            .map(|r| {
                let mut out = self.spin_shakes(r, &rest, &over, &at);
                out.push((reach.r[r].0, reach.r[r].1, std::array::from_fn(|k| m.reactions[r].frame[9 + k])));
                out
            })
            .collect();
        let bound = m.pm.iter().map(|p| p.iter().zip(&bound_f).map(|(p, b)| super::times(p.abs(), *b)).sum()).collect();
        (m, bound, reach.t, shakes)
    }

    fn step_ctx(&self, s: (f64, f64)) -> Ctx {
        Ctx { t: span_mid(s), t_span: Some(s), ..Ctx::new(0.0, self.params.clone()) }
    }

    pub(super) fn through(&self, m: &Moment, rest: &[bool], step: (f64, f64)) -> super::Reach {
        let deps = match self.balances.is_empty() {
            true => Vec::new(),
            false => self.departures(rest, &self.step_ctx(step), &Ctx::new(m.t, self.params.clone())),
        };
        self.spread(m, &deps)
    }

    fn chosen(&self, span: (f64, f64), serve: Option<&Serve>, eased: Option<(usize, f64)>) -> Arc<Chosen> {
        let key = (span.0.to_bits(), span.1.to_bits(), serve.map(|s| s.claim), eased.map(|(a, tol)| (a, tol.to_bits())));
        if let Some(c) = self.chosen.lock().unwrap().get(&key) {
            return c.clone();
        }
        let c = Arc::new(self.choose(span, serve, eased));
        self.chosen.lock().unwrap().insert(key, c.clone());
        c
    }

    fn choose(&self, (a, b): (f64, f64), serving: Option<&Serve>, eased: Option<(usize, f64)>) -> Chosen {
        #[cfg(test)]
        CHOSEN.set(CHOSEN.get() + 1);
        let serve = serving.map(|s| s.reaction);
        let tol = |k: usize| eased.filter(|e| e.0 == k).map_or(0.0, |e| e.1);
        let mut ends: Vec<f64> = (0..=START_STEPS).map(|k| if k == START_STEPS { b } else { a + (b - a) * (k as f64 / START_STEPS as f64) }).collect();
        let limits: Vec<&Num> = self.actuators.iter().flat_map(|x| [&x.lo, &x.hi]).collect();
        ends.extend(self.jumps(&limits, (a, b)).into_iter().flat_map(|s| [s.0, s.1]));
        ends.sort_by(f64::total_cmp);
        ends.dedup();
        let mut steps: Vec<(f64, f64)> = ends.windows(2).map(|w| (w[0], w[1])).collect();
        let shortest = (b - a) / MAX_STEPS as f64;
        let (mut unchecked, mut loose) = (Vec::new(), Vec::new());
        // Midpoint error bound: max|f''| h^2 / 8.
        let miss = |f2: f64, s: (f64, f64)| f2 * (s.1 - s.0) * (s.1 - s.0) / 8.0;
        let finest = |s: (f64, f64)| s.1 - s.0 <= shortest;
        let (mut resolved, mut decided, mut at_rest) = (vec![false; self.groups.len()], self.groups.is_empty(), Vec::new());
        let mut rest = vec![false; self.groups.len()];
        loop {
            let tracked: Vec<&Tracked> =
                self.tracked.iter().filter(|q| q.group.is_none_or(|g| resolved[g]) && (q.serves.is_empty() || serve.is_some_and(|r| q.serves.contains(&r)))).collect();
            let middles: Vec<Option<Ctx>> = steps.par_iter().map(|&s| self.ctx(span_mid(s)).ok()).collect();
            let at = |c: &Coordinate, x: &Ctx| (c.dq.at(x).abs(), c.ddq.at(x).abs());
            let peaks: Vec<(f64, f64)> =
                self.coords.iter().map(|c| middles.iter().flatten().map(|x| at(c, x)).fold((0.0f64, 0.0f64), |p, v| (p.0.max(v.0), p.1.max(v.1)))).collect();
            let moments: Vec<Ctx> = [a, b].into_iter().filter_map(|t| self.ctx(t).ok()).chain(middles.iter().flatten().cloned()).collect();
            let scales: Vec<f64> =
                tracked.par_iter().map(|q| q.unit.unwrap_or_else(|| moments.iter().flat_map(|m| q.values.iter().map(move |n| n.at(m).abs())).fold(0.0, f64::max))).collect();
            let state = |(s, middle): ((f64, f64), &Option<Ctx>)| -> (bool, bool, bool) {
                // Halve toward where the solves solve, unless neither end does (then unchecked whole).
                if middle.is_none() {
                    return (false, self.ctx(s.0).is_ok() || self.ctx(s.1).is_ok(), false);
                }
                let (mut jump, mut want, mut unbounded) = (false, false, false);
                let short = |bound: Option<f64>, scale: f64| bound.map(|b| miss(b, s) > SHARE * scale);
                let mut over = |r: Option<bool>| match r {
                    None => unbounded = true,
                    Some(w) => want |= w,
                };
                for (c, &(v, acc)) in self.coords.iter().zip(&peaks) {
                    jump |= self.rate(&c.q, s).is_none() || self.rate(&c.dq, s).is_none();
                    over(short(self.rate(&c.ddq, s), v));
                    over(short(self.rate(&c.dddq, s), acc));
                }
                for (q, &scale) in tracked.iter().zip(&scales) {
                    let bound = q.rates.iter().try_fold(0.0f64, |m, n| Some(m.max(self.rate(n, s)?)));
                    match short(bound, scale) {
                        None => unbounded = true,
                        Some(true) => {
                            use ink_core::interval::mul_up;
                            let width = (s.1 - s.0).next_up();
                            let factor = mul_up(mul_up(width, 0.125), width);
                            let fits = |piece| q.curvature_fits(piece, &self.params, |bound| mul_up(bound, factor) <= SHARE * scale);
                            let half = span_mid(s);
                            if !(fits(s) || finest(s) && fits((s.0, half)) && fits((half, s.1))) {
                                return (jump, true, unbounded);
                            }
                        }
                        Some(false) => {}
                    }
                }
                (jump, want, unbounded)
            };
            let states: Vec<(bool, bool, bool)> = steps.par_iter().copied().zip(&middles).map(state).collect();
            let (next, split) = self.split(&steps, shortest, |i| {
                let (jump, want, unbounded) = states[i];
                jump || want || unbounded
            });
            if !split {
                if !decided {
                    decided = true;
                    (resolved, at_rest) = self.round_enough(&steps, (a, b), serve);
                    rest = resolved.iter().map(|r| !r).collect();
                    if resolved.contains(&true) {
                        continue;
                    }
                }
                for (&s, &(jump, want, _)) in steps.iter().zip(&states) {
                    if jump && self.coords.iter().any(|c| self.may_jump(&c.q, s) || self.may_jump(&c.dq, s)) {
                        unchecked.push(s);
                    } else if s.0.next_up() < s.1 && (want || jump && !finest(s)) {
                        loose.push(s);
                    }
                }
                break;
            }
            steps = next;
        }
        loop {
            let live: Vec<usize> = (0..steps.len()).filter(|&j| !unchecked.contains(&steps[j])).collect();
            let moments: Vec<(f64, usize)> = std::iter::once((a, 0)).chain(live.iter().map(|&j| (span_mid(steps[j]), j))).chain([(b, steps.len() - 1)]).collect();
            let at: Vec<Arc<Moment>> = moments.par_iter().map(|&(t, _)| self.moment(t, &rest)).collect();
            let (moments, at): (Vec<(f64, usize)>, Vec<Arc<Moment>>) = moments.into_iter().zip(at).filter(|(_, m)| m.unsolved.is_none()).unzip();
            let found: Vec<usize> = (0..self.actuators.len()).filter(|&k| !self.actuators[k].coupled.is_empty()).collect();
            let mut series: Vec<(Vec<f64>, Vec<f64>)> = match found.is_empty() {
                false => found.iter().map(|&k| at.iter().map(|m| (m.effort[k], m.noise[k])).unzip()).collect(),
                true => (0..self.coords.len()).map(|k| at.iter().map(|m| (m.f[k], m.noise_f[k])).unzip()).collect(),
            };
            if let Some(s) = serving {
                let read: Vec<(V3, V3, (f64, f64))> = at
                    .iter()
                    .map(|m| {
                        let (f, mo) = s.wrench(m);
                        (f, mo, m.reactions[s.reaction].noise)
                    })
                    .collect();
                for c in 0..6 {
                    series.push(read.iter().map(|x| if c < 3 { (x.0[c], x.2.0) } else { (x.1[c - 3], x.2.1) }).unzip());
                }
            }
            let mut bent: HashSet<usize> = HashSet::new();
            for (v, noise) in &series {
                let peak = v.iter().fold(0.0f64, |p, x| p.max(x.abs()));
                for i in 1..v.len().saturating_sub(1) {
                    let (t0, t1, t2) = (moments[i - 1].0, moments[i].0, moments[i + 1].0);
                    let line = v[i - 1] + (v[i + 1] - v[i - 1]) * (t1 - t0) / (t2 - t0);
                    let floor = (OFF_LINE * peak).max(noise[i - 1]).max(noise[i]).max(noise[i + 1]);
                    if !((v[i] - line).abs() <= floor) {
                        bent.extend([moments[i - 1].1, moments[i].1, moments[i + 1].1]);
                    }
                }
            }
            for (&(t, j), m) in moments.iter().zip(&at) {
                let s = steps[j];
                if t == span_mid(s) && found.iter().any(|&k| m.eased_margin(k, tol(k)) >= 0.0 && self.rating_dip(k, s, m.effort[k], tol(k))) {
                    bent.insert(j);
                }
            }
            if let Some(serve) = serving {
                let peak = at.iter().map(|m| norm(serve.wrench(m).0)).fold(0.0f64, f64::max);
                let floor = at.iter().map(|m| m.reactions[serve.reaction].noise.0).fold(OFF_LINE * peak, f64::max);
                let wide: Vec<usize> = live
                    .par_iter()
                    .copied()
                    .filter(|&j| {
                        let s = steps[j];
                        let band: f64 = self.unknown_shakes(serve.reaction, &self.step_ctx(s), &Ctx::new(span_mid(s), self.params.clone())).iter().map(|x| x.0).sum();
                        !(band <= floor)
                    })
                    .collect();
                bent.extend(wide);
            }
            let (next, split) = self.split(&steps, shortest, |i| bent.contains(&i));
            if !split {
                for (_, &s) in steps.iter().enumerate().filter(|(i, s)| bent.contains(i) && !finest(**s)) {
                    if !loose.contains(&s) {
                        loose.push(s);
                    }
                }
                break;
            }
            steps = next;
        }
        for &s in &steps {
            if loose.contains(&s) || unchecked.contains(&s) || s.0.next_up() >= s.1 {
                continue;
            }
            let m = self.moment(span_mid(s), &rest);
            if m.unsolved.is_none() && (0..self.actuators.len()).any(|k| self.limit_undecided(k, s, m.effort[k], tol(k))) {
                loose.push(s);
            }
        }
        steps = self.turns(steps, (a, b), &rest, &mut loose, &unchecked, serving);
        for s in steps.iter().map(|&s| (s, span_mid(s))).chain([((a, a), a), ((b, b), b)]) {
            if !unchecked.contains(&s.0) && self.ctx(s.1).is_err() {
                loose.retain(|&l| l != s.0);
                unchecked.push(s.0);
            }
        }
        // ink reads no time under 1e-100 but 0: such an end is merged with the next step.
        let unread = |t: f64| t != 0.0 && t.abs() < 1e-100;
        let mut merged: Vec<(f64, f64)> = Vec::with_capacity(steps.len());
        for &s in &steps {
            match merged.last_mut() {
                Some(last) if unread(last.1) => {
                    let whole = (last.0, s.1);
                    for list in [&mut unchecked, &mut loose] {
                        if list.contains(last) || list.contains(&s) {
                            list.retain(|x| *x != *last && *x != s);
                            list.push(whole);
                        }
                    }
                    *last = whole;
                }
                _ => merged.push(s),
            }
        }
        let steps = merged;
        let mut ends = vec![a];
        ends.extend(steps.iter().map(|s| s.1));
        let mut basis = match at_rest.is_empty() {
            true => STEPS.to_string(),
            false => format!("{STEPS}; {}", at_rest.join("; ")),
        };
        if serving.is_some() {
            basis = format!("{basis}; {REACTION_STEPS}");
        }
        if !self.made_round.is_empty() {
            let each: Vec<String> = self.made_round.iter().map(|m| format!("{} ({:.3e} g mm, {:.3e} g mm2)", m.body, m.first, m.second)).collect();
            basis = format!(
                "{basis}; spinning bodies whose departure from round lies within what their measure is known to (twice what its last refinement moved \
                 its first moments, its second): read round there, the measure's error being no imbalance, and an imbalance under that is unknown, so a \
                 reaction that carries one is known only to what such an imbalance would add at its spin: {}",
                each.join(", ")
            );
        }
        let nq = self.coords.len();
        let bounds: Vec<Vec<f64>> = match rest.contains(&true) {
            false => vec![vec![0.0; nq]; steps.len()],
            true => self.bounds(&steps, &rest).into_iter().map(|per| per.iter().fold(vec![0.0; nq], |s, d| s.iter().zip(d).map(|(x, y)| x + y).collect())).collect(),
        };
        let bounds = bounds.into_iter().zip(&steps).map(|(b, &st)| b.iter().zip(self.unknown_moves(&self.step_ctx(st))).map(|(x, y)| x + y).collect()).collect();
        Chosen { steps: Steps { ends, unchecked, loose, basis }, rest, bounds }
    }

    fn turns(
        &self,
        mut steps: Vec<(f64, f64)>,
        (a, b): (f64, f64),
        rest: &[bool],
        loose: &mut Vec<(f64, f64)>,
        unchecked: &[(f64, f64)],
        serving: Option<&Serve>,
    ) -> Vec<(f64, f64)> {
        let ts: Vec<f64> = std::iter::once(a).chain(steps.iter().filter(|s| !unchecked.contains(s)).map(|&s| span_mid(s))).chain([b]).collect();
        let at: Vec<Arc<Moment>> = ts.par_iter().map(|&t| self.moment(t, rest)).collect();
        if at.iter().any(|m| m.unsolved.is_some()) {
            return steps;
        }
        #[derive(Clone, Copy)]
        enum Series {
            Effort(usize),
            Lower(usize),
            Upper(usize),
            Reaction(usize),
        }
        let series: Vec<_> = match serving {
            Some(_) => (0..6).map(Series::Reaction).collect(),
            None => (0..self.actuators.len())
                .filter(|&k| !self.actuators[k].coupled.is_empty() && !self.commanded(k))
                .flat_map(|k| [Series::Effort(k), Series::Lower(k), Series::Upper(k)])
                .collect(),
        };
        let read = |series, m: &Moment| match series {
            Series::Effort(k) => m.effort[k],
            Series::Lower(k) => m.effort[k] - m.lo[k],
            Series::Upper(k) => m.hi[k] - m.effort[k],
            Series::Reaction(k) => {
                let (f, mo) = serving.unwrap().wrench(m);
                if k < 3 { f[k] } else { mo[k - 3] }
            }
        };
        let mut brackets = Vec::new();
        for field in series {
            let v: Vec<f64> = at.iter().map(|m| read(field, m)).collect();
            if v.iter().any(|x| !x.is_finite()) {
                continue;
            }
            let (hi, lo) = (v.iter().copied().fold(f64::NEG_INFINITY, f64::max), v.iter().copied().fold(f64::INFINITY, f64::min));
            let margin = matches!(field, Series::Lower(_) | Series::Upper(_));
            let peak = match field {
                Series::Lower(k) | Series::Upper(k) => at.iter().map(|m| m.effort[k].abs()).fold(0.0, f64::max),
                _ => hi.abs().max(lo.abs()),
            };
            let near = 8.0 * SHARE * peak;
            for i in 1..v.len() - 1 {
                let up = !margin && v[i] > v[i - 1] && v[i] >= v[i + 1] && v[i] >= hi - near;
                let down = v[i] < v[i - 1] && v[i] <= v[i + 1] && v[i] <= lo + near;
                if up || down {
                    brackets.push((field, ts[i - 1], ts[i + 1], down));
                }
            }
        }
        let found: Vec<f64> = brackets
            .par_iter()
            .filter_map(|&(field, t0, t2, falling)| {
                let h = 1e-6 * (t2 - t0);
                let value = |t: f64| {
                    let m = self.moment(t, rest);
                    m.unsolved.is_none().then(|| read(field, &m))
                };
                let rate = |t: f64| match (value((t + h).max(t.next_up()).min(b)), value((t - h).min(t.next_down()).max(a))) {
                    (Some(p), Some(q)) => p - q,
                    _ => f64::NAN,
                };
                let t = crate::steps::turn_back(t0, t2, falling, rate);
                (t > t0 && t < t2 && value(t).is_some()).then_some(t)
            })
            .collect();
        for t in found {
            let (lo, hi) = (t.next_down().max(a), t.next_up().min(b));
            let first = steps.partition_point(|s| s.1 <= lo);
            let last = steps.partition_point(|s| s.0 < hi);
            let across = &steps[first..last];
            if across.is_empty() || across.iter().any(|s| span_mid(*s) == t || loose.contains(s) || unchecked.contains(s)) {
                continue;
            }
            // A reaction's refinement may already fill the grid; its isolated extremes never split further.
            if serving.is_none() && steps.len() + 3 - across.len() > MAX_STEPS {
                loose.extend_from_slice(across);
                continue;
            }
            let (left, right) = (across[0].0, across[across.len() - 1].1);
            steps.splice(first..last, [(left, lo), (lo, hi), (hi, right)].into_iter().filter(|s| s.0 < s.1));
        }
        steps
    }

    fn jumps(&self, fields: &[&Num], span: (f64, f64)) -> Vec<(f64, f64)> {
        let most = MAX_STEPS / 8;
        let mut out = Vec::new();
        for n in fields {
            let mut open = vec![span];
            while let Some(s) = open.pop() {
                if out.len() >= most {
                    return out;
                }
                if self.rate(n, s).is_some() {
                    continue;
                }
                let m = span_mid(s);
                if !(s.0 < m && m < s.1) {
                    out.push(s);
                    continue;
                }
                open.extend([(m, s.1), (s.0, m)]);
            }
        }
        out
    }

    pub(crate) fn rating_gaps(&self, a: usize, span: (f64, f64), steps: &Steps, tol: f64) -> Vec<(f64, f64)> {
        if !(matches!(self.actuators[a].lo, Num::T(_)) || matches!(self.actuators[a].hi, Num::T(_))) {
            return Vec::new();
        }
        steps
            .ends
            .windows(2)
            .map(|w| (w[0], w[1]))
            .filter(|s| !steps.unchecked.contains(s) && !steps.loose.contains(s) && s.0.next_up() < s.1)
            .filter(|&s| {
                let m = self.over(span, span_mid(s));
                m.eased_margin(a, tol) >= 0.0 && self.rating_dip(a, s, m.effort[a], tol)
            })
            .collect()
    }

    pub(crate) fn rating_dip(&self, k: usize, step: (f64, f64), effort: f64, tol: f64) -> bool {
        let act = &self.actuators[k];
        if !(matches!(act.lo, Num::T(_)) || matches!(act.hi, Num::T(_))) || !effort.is_finite() {
            return false;
        }
        let ctx = self.step_ctx(step);
        (matches!(act.lo, Num::T(_)) && super::eased(act.lo.over(&ctx), tol).0 > effort) || (matches!(act.hi, Num::T(_)) && super::eased(act.hi.over(&ctx), tol).1 < effort)
    }

    pub(crate) fn limit_undecided(&self, k: usize, s: (f64, f64), effort: f64, tol: f64) -> bool {
        let act = &self.actuators[k];
        let over = self.step_ctx(s);
        let crosses = |n: &Num, below: bool| {
            self.rate(n, s).is_none() && {
                let r = n.over(&over);
                if below { !(super::eased(r, tol).0 <= effort) } else { !(super::eased(r, tol).1 >= effort) }
            }
        };
        crosses(&act.lo, true) || crosses(&act.hi, false)
    }

    fn round_enough(&self, steps: &[(f64, f64)], (a, b): (f64, f64), serve: Option<usize>) -> (Vec<bool>, Vec<String>) {
        let n = self.groups.len();
        let per = self.bounds(steps, &vec![true; n]);
        let moments: Vec<(f64, usize)> = [(a, 0), (b, steps.len() - 1)].into_iter().chain(steps.iter().enumerate().map(|(j, &s)| (span_mid(s), j))).collect();
        let at: Vec<Arc<Moment>> = moments.par_iter().map(|&(t, _)| self.moment(t, &vec![true; n])).collect();
        let coupled: Vec<Vec<super::Reach>> = at
            .par_iter()
            .zip(&moments)
            .map(|(m, &(_, j))| {
                let over = self.step_ctx(steps[j]);
                (0..n)
                    .map(|g| {
                        let dep = self.departure(&self.groups[g]);
                        let carried = dep != (0.0, 0.0, 0.0) && self.balances.iter().any(|b| self.carries(b.reaction, g));
                        self.spread(m, &if carried { vec![(g, self.groups[g].shakes(dep, &over, self.gravity))] } else { Vec::new() })
                    })
                    .collect()
            })
            .collect();
        let per: Vec<Vec<Vec<f64>>> =
            moments.iter().zip(&coupled).map(|(&(_, j), c)| per[j].iter().zip(c).map(|(d, c)| d.iter().zip(&c.f).map(|(x, y)| x + y).collect()).collect()).collect();
        let found: Vec<usize> = (0..self.actuators.len()).filter(|&k| !self.actuators[k].coupled.is_empty()).collect();
        type At = (f64, f64, f64, Vec<f64>);
        let series: Vec<(String, bool, Vec<At>)> = match found.is_empty() {
            true => (0..self.coords.len())
                .map(|k| (self.coords[k].name.clone(), false, at.iter().zip(&per).map(|(m, per)| (m.f[k], m.noise_f[k], 0.0, per.iter().map(|d| d[k]).collect())).collect()))
                .collect(),
            false => found
                .iter()
                .map(|&a| {
                    let on = |m: &Moment, d: &[f64]| m.pm[a].iter().zip(d).map(|(p, d)| p.abs() * d).sum();
                    (
                        self.actuators[a].path.clone(),
                        true,
                        at.iter().zip(&per).map(|(m, per)| (m.effort[a], m.noise[a], m.margin(a), per.iter().map(|d| on(m, d)).collect())).collect(),
                    )
                })
                .collect(),
        };
        let lines = at.iter().map(|m| m.tensions.len()).max().unwrap_or(0);
        let tension = |l: usize| at.iter().fold(0.0f64, |p, m| p.max(SHARE * m.tensions.get(l).map_or(0.0, |x| x.abs())).max(m.tension_noise.get(l).copied().unwrap_or(0.0)));
        let allowed_t: Vec<f64> = (0..lines).map(tension).collect();
        let most_t = |g: usize, l: usize| coupled.iter().map(|c| c[g].t.get(l).copied().unwrap_or(0.0)).fold(0.0, worst);
        let mut used_t = vec![0.0; lines];
        let allowed: Vec<f64> = series.iter().map(|(_, _, v)| v.iter().fold(0.0f64, |p, x| p.max(SHARE * x.0.abs()).max(x.1))).collect();
        let most = |g: usize, s: usize| series[s].2.iter().map(|x| x.3[g]).fold(0.0, worst);
        let share = |g: usize| (0..series.len()).map(|s| most(g, s) / allowed[s]).fold(0.0, worst);
        // Steps keeping a rotation within 1% (|R''| <= w^2 + |alpha|) are at most
        // sqrt(8 * 1% / (w^2 + |alpha|)) long; halving lands each between that and half of it.
        let past = |g: usize| {
            let need: f64 = steps
                .iter()
                .map(|&s| {
                    let over = self.step_ctx(s);
                    let (w, al) = (ink_core::interval::mag(self.groups[g].turn.rate.over(&over)), ink_core::interval::mag(self.groups[g].turn.acc.over(&over)));
                    2.0 * (s.1 - s.0) * ((w * w + al) / (8.0 * SHARE)).sqrt()
                })
                .sum();
            !(need <= MAX_STEPS as f64)
        };
        let mut order: Vec<usize> = (0..n).collect();
        order.sort_by(|&x, &y| share(x).total_cmp(&share(y)));
        let mut used: Vec<f64> = vec![0.0; series.len()];
        let mut sum: Vec<Vec<f64>> = series.iter().map(|(_, _, v)| vec![0.0; v.len()]).collect();
        let mut resolved: Vec<bool> = self.groups.iter().map(|g| g.effort).collect();
        let mut said = Vec::new();
        for g in order.into_iter().filter(|&g| self.groups[g].effort && !self.groups[g].turn.solved()) {
            let small = (0..series.len()).all(|s| used[s] + most(g, s) <= allowed[s]) && (0..lines).all(|l| used_t[l] + most_t(g, l) <= allowed_t[l]);
            let decides = || series.iter().zip(&sum).all(|((_, claimed, v), sum)| *claimed && v.iter().zip(sum).all(|(x, u)| u + x.3[g] < x.2.abs()));
            if !(small || past(g) && decides()) {
                continue;
            }
            resolved[g] = false;
            (0..lines).for_each(|l| used_t[l] += most_t(g, l));
            for s in 0..series.len() {
                used[s] += most(g, s);
                for (u, x) in sum[s].iter_mut().zip(&series[s].2) {
                    *u += x.3[g];
                }
            }
            let gr = &self.groups[g];
            let (h, d2, d1) = self.departure(gr);
            let others: Vec<&str> = gr.members.iter().map(|m| m.0.as_str()).filter(|m| *m != gr.turn.link).collect();
            let with = if others.is_empty() { String::new() } else { format!(" with {}", others.join(", ")) };
            let by: Vec<String> = (0..series.len()).map(|s| most(g, s)).map(|m| if m == 0.0 { "0".into() } else { format!("{m:.2e}") }).collect();
            said.push(format!("{}{with} ({h:.3}, {:.3}): {}", gr.turn.link, d2.hypot(d1), by.join(", ")));
        }
        if !said.is_empty() {
            let names: Vec<&str> = series.iter().map(|(n, _, _)| n.as_str()).collect();
            said[0] = format!(
                "read with the spin at rest and their mass round about its axis, the bodies spinning with each link, by their departure from round (g mm \
                 of mass off its axis, g mm2 of inertia not round about it) and the most it moves each effort ({}, in its units) over the span: {}",
                names.join(", "),
                said[0]
            );
        }
        if let Some(r) = serve {
            let allowed = at.iter().fold((0.0f64, 0.0f64), |p, m| {
                let w = &m.reactions[r];
                let (f, mo) = w.local();
                (p.0.max(SHARE * norm(f)).max(w.noise.0), p.1.max(SHARE * norm(mo)).max(w.noise.1))
            });
            let most = |g: usize| {
                let gr = &self.groups[g];
                let dep = self.departure(gr);
                let own = match self.carries(r, g) {
                    false => (0.0, 0.0),
                    true => steps.iter().fold((0.0f64, 0.0f64), |p, &s| {
                        let (f, mo, _) = gr.shakes(dep, &self.step_ctx(s), self.gravity);
                        let at = Ctx::new(span_mid(s), self.params.clone());
                        let arm = norm(std::array::from_fn(|k| gr.turn.frame[9 + k].at(&at) - self.reactions[r].frame[9 + k].at(&at)));
                        (worst(p.0, f), worst(p.1, mo + arm * f))
                    }),
                };
                let through = coupled.iter().fold((0.0f64, 0.0f64), |p, c| (worst(p.0, c[g].r[r].0), worst(p.1, c[g].r[r].1)));
                (own.0 + through.0, own.1 + through.1)
            };
            let reaches = |g: usize| self.carries(r, g) || coupled.iter().any(|c| c[g].r[r] != (0.0, 0.0));
            let mut carried: Vec<(usize, (f64, f64))> = (0..n).filter(|&g| reaches(g) && !self.groups[g].turn.solved()).map(|g| (g, most(g))).collect();
            carried.sort_by(|x, y| (x.1.0 / allowed.0).max(x.1.1 / allowed.1).total_cmp(&(y.1.0 / allowed.0).max(y.1.1 / allowed.1)));
            let mut used = (0.0, 0.0);
            let mut held = Vec::new();
            for (g, (f, mo)) in carried {
                let small = used.0 + f <= allowed.0 && used.1 + mo <= allowed.1;
                resolved[g] = !(small || past(g));
                if !resolved[g] {
                    used = (used.0 + f, used.1 + mo);
                    held.push(format!("{} ({f:.4} N, {mo:.4} N mm)", self.groups[g].turn.link));
                }
            }
            if !held.is_empty() {
                said.push(format!(
                    "for this reaction, the groups it carries read at rest, round, each with the most its departure from round moves the reaction's force and its \
                     moment about the reaction's frame's origin over the span: {}; its claims hold where they hold for every value within that band and fail \
                     at a moment's real value",
                    held.join(", ")
                ));
            }
        }
        (resolved, said)
    }

    fn split(&self, steps: &[(f64, f64)], shortest: f64, wants: impl Fn(usize) -> bool) -> (Vec<(f64, f64)>, bool) {
        let mut out = Vec::with_capacity(steps.len());
        let mut room = MAX_STEPS.saturating_sub(steps.len());
        let mut split = false;
        for (i, &s) in steps.iter().enumerate() {
            let m = span_mid(s);
            if room > 0 && s.1 - s.0 > shortest && s.0 < m && m < s.1 && wants(i) {
                out.extend([(s.0, m), (m, s.1)]);
                room -= 1;
                split = true;
            } else {
                out.push(s);
            }
        }
        (out, split)
    }
}
