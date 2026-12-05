use super::couplings::times_up;
use super::drives::UNCERTAIN_DRIVES;
use super::{Model, Moment, NO_MASS, Num};
use ink_core::eval::Ctx;
use ink_core::interval::{add_up, sum_up};
use ink_lang::Refused;

/// Scale-invariant (1e-200 mm does not square to 0), and exactly 0 at one point so an unbounded force there moves no moment.
pub(crate) fn arm(p: [f64; 3], o: [f64; 3]) -> f64 {
    let d = (p[0] - o[0]).abs().hypot(p[1] - o[1]).hypot(p[2] - o[2]);
    if d == 0.0 { 0.0 } else { (d * (1.0 + 1e-12)).next_up() }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PointEffort {
    pub effort: f64,
    pub band: f64,
    pub measured: bool,
    pub holds: bool,
}

/// Rounded outward: to nearest, a margin of 1 - 1e-17 reads as 1 and meets a band of 1.
pub(crate) fn within(effort: f64, band: f64, lo: f64, hi: f64, tol: f64) -> Option<bool> {
    use ink_core::interval::{I, add_o, sub_o};
    let numbers = effort.is_finite() && (0.0..f64::INFINITY).contains(&band) && (0.0..f64::INFINITY).contains(&tol) && !lo.is_nan() && !hi.is_nan();
    if !numbers {
        return None;
    }
    let x = add_o(I::point(effort), I::new(-band, band));
    // An unbounded side bounds nothing (and Inf less Inf is no margin).
    let open = I::point(f64::INFINITY);
    let above = if lo == f64::NEG_INFINITY { open } else { sub_o(x, I::point(lo)) };
    let below = if hi == f64::INFINITY { open } else { sub_o(I::point(hi), x) };
    let eased = add_o(I::new(above.lo.min(below.lo), above.hi.min(below.hi)), I::point(tol));
    if eased.lo >= 0.0 {
        Some(true)
    } else if eased.hi < 0.0 {
        Some(false)
    } else {
        None
    }
}

/// Rounded to ease no more: to nearest, an upper limit of 1 + 2^-52 eased by 2^-53 reads 1 + 2^-51.
pub(crate) fn eased(r: ink_core::interval::I, tol: f64) -> (f64, f64) {
    use ink_core::interval::{I, add_o, sub_o};
    let keep = |x: f64, e: f64| if x.is_infinite() && tol.is_finite() && tol >= 0.0 { x } else { e };
    (keep(r.hi, sub_o(r, I::point(tol)).hi), keep(r.lo, add_o(r, I::point(tol)).lo))
}

/// Rounded down: to nearest, 28.95 N under -9_999_999_999_999_970 N eased by 1e16 N reads 2 N inside, not 1.05 N.
pub(crate) fn eased_margin(effort: f64, lo: f64, hi: f64, tol: f64) -> f64 {
    use ink_core::interval::{I, add_o, sub_o};
    if !tol.is_finite() || tol < 0.0 {
        return f64::NAN;
    }
    let side = |x: f64, y: f64| match x.is_finite() && y.is_finite() {
        false => x - y,
        true => add_o(sub_o(I::point(x), I::point(y)), I::point(tol)).lo,
    };
    let (above, below) = (side(effort, lo), side(hi, effort));
    if above.is_nan() || below.is_nan() { f64::NAN } else { above.min(below) }
}

impl Model {
    pub fn blocked(&self, a: usize) -> Vec<&str> {
        let coupled = &self.actuators[a].coupled;
        // A compiled actuator's coupled coordinates already include their entire sets.
        self.massless.iter().filter(|(_, _, along)| along.iter().any(|k| coupled.contains(k))).map(|(label, ..)| label.as_str()).collect()
    }

    pub fn blocks_reaction(&self, r: usize) -> Vec<&str> {
        self.massless_in(&self.reactions[r].coords)
    }

    pub fn blocks_coupling(&self, c: usize) -> Vec<&str> {
        let ends = self.couplings[c].ends.iter();
        let coords: Vec<usize> = ends.flat_map(|e| e.dq.iter().map(|(k, _)| *k).chain(e.input.iter().flat_map(|i| i.along.iter().map(|(k, _)| *k)))).collect();
        self.massless_in(&coords)
    }

    pub fn blocks_coord(&self, k: usize) -> Vec<&str> {
        self.massless_in(&[k])
    }

    fn massless_in(&self, coords: &[usize]) -> Vec<&str> {
        let sets: Vec<usize> = coords.iter().map(|&k| self.sets[k]).collect();
        self.massless.iter().filter(|(_, _, along)| along.iter().any(|k| sets.contains(&self.sets[*k]))).map(|(label, ..)| label.as_str()).collect()
    }

    pub(super) fn needs_drive(&self, k: usize) -> bool {
        !self.simulated.iter().any(|s| s.0 == k) && (self.coords[k].moves || self.actuators.iter().any(|a| !matches!(a.along[k], Num::C(0.0))))
    }

    pub fn leaves_out(&self, a: usize) -> Option<String> {
        self.left_out(a).map(String::from)
    }

    pub fn left_out(&self, a: usize) -> Option<Refused> {
        let out = &self.actuators[a].leaves_out;
        (!out.is_empty()).then(|| Refused::outside(format!("its effort leaves out bodies whose shape moves with what moves it, whose inertia is not counted: {}", out.join(", "))))
    }

    pub fn refusal(&self, a: usize, m: &Moment) -> Option<String> {
        self.refusal_words(a, m, false)
    }

    pub fn refusal_lossless(&self, a: usize, m: &Moment) -> Option<String> {
        self.refusal_words(a, m, true)
    }

    pub fn missing_mass(&self, a: usize) -> Option<Refused> {
        let without = self.blocked(a);
        (!without.is_empty()).then(|| Refused::lacks(format!("these moving bodies have no mass: {}: {NO_MASS}", self.massless_said(&without))))
    }

    pub fn refused(&self, a: usize, m: &Moment) -> Option<Refused> {
        if let Some(why) = &m.unsolved {
            return Some(Refused::from(why.clone()));
        }
        if let Some(why) = self.missing_mass(a) {
            return Some(why);
        }
        self.refusal_words(a, m, false).map(|why| match self.left_out(a) {
            Some(left) if left.why == why => left,
            _ => Refused::from(why),
        })
    }

    pub fn effort_band(&self, a: usize, m: &Moment) -> f64 {
        if self.commanded(a) {
            return 0.0;
        }
        let b = ink_core::interval::sum_up([m.noise[a], m.bound[a], m.mass[a], m.loss_bound[a]].into_iter());
        if b.is_nan() { f64::INFINITY } else { b }
    }

    pub fn effort_within(&self, a: usize, m: &Moment, tol: f64) -> Option<bool> {
        within(m.effort[a], self.effort_band(a, m), m.lo[a], m.hi[a], tol)
    }

    pub fn point_effort(&self, a: usize, t: f64, tol: f64) -> Result<PointEffort, Refused> {
        let m = self.read(t);
        if let Some(why) = self.refused(a, &m) {
            return Err(why);
        }
        let reading = |m: &Moment, holds: bool| PointEffort { effort: m.effort[a], band: self.effort_band(a, m), measured: m.mass[a] > 0.0, holds };
        if let Some(holds) = self.effort_within(a, &m, tol) {
            return Ok(reading(&m, holds));
        }
        if m.bound[a] > 0.0 {
            let real = self.at(t);
            if self.refused(a, &real).is_none() && self.effort_within(a, &real, tol) == Some(false) {
                return Ok(reading(&real, false));
            }
        }
        Err(Refused::from(self.undecided(a, &m, tol)))
    }

    pub(crate) fn undecided(&self, a: usize, m: &Moment, tol: f64) -> String {
        let (e, lo, hi) = (m.effort[a], m.lo[a], m.hi[a]);
        if !e.is_finite() {
            return format!("its effort here is not a finite number ({e}): it has no margin to its limits");
        }
        if lo.is_nan() || hi.is_nan() {
            return format!("its limits here are not numbers ([{lo}, {hi}]): its effort, {e:.6}, has no margin to them");
        }
        let met = "a friction is charged in a joint where a routed belt meets another stage, and the stages driving it do not carry it";
        let loss = if self.unseparated.is_empty() {
            format!("its couplings' loss, bounded, not found: {met}")
        } else {
            let stages = !(super::unfed_need(&m.pm[a], &vec![0.0; m.apart.len()], &m.sites, None) <= 0.0);
            format!(
                "its couplings' loss, which rests on tensions that leave out what {} exert, moving with its coordinates through nothing a joint or \
                 coupling declares{} (place them on the joint they ride, or relate them)",
                self.unseparated.join(", "),
                if stages { format!(", and {met}") } else { String::new() }
            )
        };
        let parts = [
            (m.noise[a], "the rounding of its load (a margin only within rounding decides nothing)".to_string()),
            (m.bound[a], "the departure from round of the bodies read with their spin at rest read round, at any angle of their spins (motion.basis)".into()),
            (m.mass[a], "what its bodies' measures are known to (none bounds it where they, or a balance's rounding, may take a one-way line past 0, to push)".into()),
            (m.loss_bound[a], loss),
        ];
        let by = |b: f64| if b.is_nan() { "no bound (not a number)".to_string() } else { format!("{b:.6e}") };
        let parts: Vec<String> = parts.iter().filter(|p| p.0 != 0.0).map(|(b, what)| format!("{}, {what}", by(*b))).collect();
        let parts = if parts.is_empty() { "the rounding of its margin".to_string() } else { parts.join("; ") };
        let eased = if tol > 0.0 { format!(" (eased by its accuracy, {tol:.6})") } else { String::new() };
        format!(
            "its effort, {e:.6}, has a margin of {:.6} to its limits [{lo:.6}, {hi:.6}]{eased}, which what it is read to can move by {} ({parts}): \
             undecided here; a margin beyond that decides",
            m.margin(a),
            by(self.effort_band(a, m)),
        )
    }

    fn refusal_words(&self, a: usize, m: &Moment, lossless: bool) -> Option<String> {
        if let Some(why) = &m.unsolved {
            return Some(why.clone());
        }
        let act = &self.actuators[a];
        if let Some(why) = self.missing_mass(a) {
            return Some(why.why);
        }
        if m.pm[a].iter().any(|p| !p.is_finite()) {
            return Some(UNCERTAIN_DRIVES.into());
        }
        if let Some(why) = self.coupling_refusal(&act.coupled, m, lossless) {
            return Some(why);
        }
        if let Some(why) = self.leaves_out(a) {
            return Some(why);
        }
        // A valid bound cannot refuse another actuator, regardless of their shared coordinates.
        let reads = |n: &Num| !matches!(n, Num::C(x) if *x == 0.0);
        for (b, other) in self.actuators.iter().enumerate() {
            if !(m.lo[b] <= m.hi[b]) && (b == a || act.along.iter().zip(&other.along).any(|(x, y)| reads(x) && reads(y))) {
                return self.crossed_at(b, m);
            }
        }
        act.coupled.iter().find_map(|&k| {
            let (r, b) = (m.unpowered[k].unwrap_or(0.0), m.bound_u[k]);
            if m.unpowered[k].is_some() && (!r.is_finite() || r.abs() > b) {
                return Some(self.unsupplied(m, k, r));
            }
            (self.needs_drive(k) && b > m.noise_f[k]).then(|| {
                format!(
                    "the motion as written may need up to {:.6} N mm per unit of {} that no actuator supplies, at some angle of the bodies read with their spin at rest (motion.basis): undecided",
                    r.abs() + b,
                    self.coords[k].name
                )
            })
        })
    }

    fn coupling_refusal(&self, coords: &[usize], m: &Moment, lossless: bool) -> Option<String> {
        if m.lossless.is_empty() && m.coupling.is_none() {
            return None;
        }
        for (ci, c) in self.couplings.iter().enumerate() {
            if !c.moves(coords) {
                continue;
            }
            if m.lossless.contains(&ci) {
                if lossless {
                    continue;
                }
                if c.efficiency.is_some() {
                    return Some(format!("{}, so its loss is unknown", self.loss_on_a_carrier(ci)));
                }
                return Some(format!(
                    "{} passes power along its coordinates and gives no efficiency, so its loss is unknown (belt-drive, chain-drive, belt-span, \
                     the gear meshes and lead-screw take a published one last)",
                    c.name
                ));
            }
            if let Some(why) = &m.coupling
                && c.efficiency.as_ref().is_none_or(|(e, b)| {
                    let ctx = Ctx::new(m.t, self.params.clone());
                    e.at(&ctx) != 1.0 || b.at(&ctx) != 1.0
                })
            {
                return Some(format!("{} passes power along its coordinates, and its loss rests on its tensions, which are not found: {why}", c.name));
            }
        }
        None
    }

    pub(crate) fn forward_refusal(&self, m: &Moment) -> Option<String> {
        let sims: Vec<usize> = self.simulated.iter().map(|s| s.0).collect();
        if let Some(why) = self.coupling_refusal(&sims, m, false) {
            return Some(why);
        }
        let ctx = Ctx::new(m.t, self.params.clone());
        if !self.unseparated.is_empty() && self.couplings.iter().any(|c| c.moves(&sims) && c.efficiency.as_ref().is_some_and(|(e, b)| e.at(&ctx) != 1.0 || b.at(&ctx) != 1.0)) {
            return Some(format!(
                "a coupling's loss along the simulated coordinates rests on tensions that leave out what {} exert (moving with the joints whose balances \
                 give them, carried by no actuated or balancing joint): its forces are not found",
                self.unseparated.join(", ")
            ));
        }
        let left: Vec<&str> = self.leaves.iter().filter(|(_, reads)| reads.iter().any(|k| sims.contains(k))).map(|(l, _)| l.as_str()).collect();
        (!left.is_empty()).then(|| format!("bodies whose shape moves move with the simulated coordinates, their inertia not counted: {}", left.join(", ")))
    }

    pub fn reaction_refusal(&self, r: usize, m: &Moment) -> Option<String> {
        self.reaction_refused(r, m).map(String::from)
    }

    pub fn reaction_refused(&self, r: usize, m: &Moment) -> Option<Refused> {
        self.reaction_refused_as(r, m, false)
    }

    pub fn reaction_refused_lossless(&self, r: usize, m: &Moment) -> Option<Refused> {
        self.reaction_refused_as(r, m, true)
    }

    fn reaction_refused_as(&self, r: usize, m: &Moment, lossless: bool) -> Option<Refused> {
        if let Some(why) = &m.unsolved {
            return Some(Refused::from(why.clone()));
        }
        if let Some(why) = self.static_refusal(r) {
            return Some(why);
        }
        let (re, why) = (&self.reactions[r], self.reaction_words(r, m, lossless)?);
        Some(if re.moved_by_t.is_empty() && !re.moves_with.is_empty() { Refused::outside(why) } else { Refused::from(why) })
    }

    fn reaction_words(&self, r: usize, m: &Moment, lossless: bool) -> Option<String> {
        let re = &self.reactions[r];
        if !re.moved_by_t.is_empty() {
            return Some(format!(
                "it carries bodies placed by a formula of t, through no coordinate or joint, which nothing the model declares moves or holds \
                 (driven_by_nothing): {}. What holds them, and so the load where {} meets the rest, is not determined: place them through a \
                 coordinate (an argument of their assembly), or on a joint that moves them",
                re.moved_by_t.join(", "),
                re.path
            ));
        }
        if !re.moves_with.is_empty() {
            return Some(format!(
                "it is not the load where {} meets the rest: {} moves with it and is not on it, and nothing says what joins them, so the push between them \
                 is not known (moves_with). Put what it moves on its frame, (instance NAME CHILD (frame-of ITS-PART FRAME)): a drum on a motor's shaft is \
                 (frame-of motor shaft), not a joint of its own. Or relate the two by a coupling, one line: (relate A B KIND), KIND std's (cord R) for \
                 what hangs from a drum, (belt-span ...), (lead-screw LEAD), a gear mesh",
                re.path,
                re.moves_with.join(", ")
            ));
        }
        let trains = self.trains_reaching(r);
        if !trains.is_empty()
            && let Some(why) = self.tension_refusal_in(m, &trains)
        {
            return Some(format!("its couplings' tensions are not found: {why}"));
        }
        if !lossless && let Some(why) = self.loss_unknown(m, &trains) {
            return Some(why);
        }
        self.unpowered(&self.reactions[r].coords, m)
    }

    pub fn spin_centre_note(&self, r: usize) -> Option<String> {
        let each: Vec<String> =
            self.spin_centres.iter().filter(|m| m.within > 0.0 && m.of.contains(&r)).map(|m| format!("{} (within {} mm)", m.body, ink_lang::claims::sig(m.within))).collect();
        (!each.is_empty()).then(|| {
            format!(
                "spinning bodies whose centre is known only as far as its measure goes: {}. What so far off it would add at their spin is in this \
                 reaction's band. To narrow it: slow the spin, or centre the body on its spin (a shape centred on its axis, or repeating about \
                 it, has its centre there exactly)",
                each.join(", ")
            )
        })
    }

    pub fn moved_by_t_note(&self) -> Option<String> {
        (!self.held_by_nothing.is_empty()).then(|| {
            format!(
                "bodies placed by a formula of t, through no coordinate or joint, move by nothing the model declares (driven_by_nothing): {}. No \
                 actuator is charged for their motion, and where they touch what this claim reads (a link of a linkage placed by t), their push \
                 is not in it: place them through a coordinate to have them counted",
                self.held_by_nothing.join(", ")
            )
        })
    }

    pub fn tension_refusal(&self, m: &Moment, c: usize) -> Option<String> {
        self.tension_refusal_in(m, &[self.trains[c]])
    }

    pub fn tension_refusal_strict(&self, m: &Moment, c: usize) -> Option<String> {
        self.tension_refusal(m, c).or_else(|| self.loss_unknown(m, &[self.trains[c]]))
    }

    pub fn tension_loss_unknown(&self, m: &Moment, c: usize) -> Option<String> {
        self.loss_unknown(m, &[self.trains[c]])
    }

    pub fn reaction_loss_unknown(&self, r: usize, m: &Moment) -> Option<String> {
        let trains = self.trains_reaching(r);
        self.loss_unknown(m, &trains)
    }

    fn loss_unknown(&self, m: &Moment, trains: &[usize]) -> Option<String> {
        let c = m.lossless.iter().find(|&&c| trains.contains(&self.trains[c]))?;
        if self.couplings[*c].efficiency.is_some() {
            return Some(format!("{}, so its loss, whose friction the reactions and tensions of its train carry, is unknown", self.loss_on_a_carrier(*c)));
        }
        Some(format!(
            "{} passes power here and gives no efficiency, so its loss, whose friction the reactions and tensions of its train carry, is unknown \
             (belt-drive, chain-drive, belt-span, the gear meshes and lead-screw take a published one last)",
            self.couplings[*c].name
        ))
    }

    fn tension_refusal_in(&self, m: &Moment, trains: &[usize]) -> Option<String> {
        if let Some(why) = m.unsolved.as_ref().or(m.coupling.as_ref()) {
            return Some(why.clone());
        }
        let mut without: Vec<&str> = Vec::new();
        for b in self.train_balances(trains) {
            for label in &self.reactions[b.reaction].without_mass {
                if !without.contains(&label.as_str()) {
                    without.push(label.as_str());
                }
            }
        }
        if !without.is_empty() {
            return Some(format!("bodies carried by its balances have no mass: {} ({NO_MASS})", without.join(", ")));
        }
        let mut blocked: Vec<&str> = Vec::new();
        for c in (0..self.couplings.len()).filter(|&c| trains.contains(&self.trains[c])) {
            for label in self.blocks_coupling(c) {
                if !blocked.contains(&label) {
                    blocked.push(label);
                }
            }
        }
        if !blocked.is_empty() {
            return Some(format!("these moving bodies have no mass: {}: {NO_MASS}", self.massless_said(&blocked)));
        }
        let coords: Vec<usize> = self.train_balances(trains).flat_map(|b| self.reactions[b.reaction].coords.iter().copied()).collect();
        self.unpowered(&coords, m)
    }

    pub fn shortfall(&self, r: usize, m: &Moment) -> f64 {
        let trains = self.trains_reaching(r);
        self.shortfall_in(m, &self.reactions[r].coords, &trains)
    }

    fn trains_reaching(&self, r: usize) -> Vec<usize> {
        (0..self.couplings.len()).filter(|&c| self.reaches(c, r)).map(|c| self.trains[c]).collect()
    }

    fn train_balances<'a>(&'a self, trains: &'a [usize]) -> impl Iterator<Item = &'a super::Balancing> {
        self.balances.iter().filter(|b| (0..self.couplings.len()).any(|c| self.couplings[c].side[b.reaction] != 0 && trains.contains(&self.trains[c])))
    }

    fn shortfall_in(&self, m: &Moment, coords: &[usize], trains: &[usize]) -> f64 {
        let mut coords = coords.to_vec();
        coords.extend(self.train_balances(trains).flat_map(|b| self.reactions[b.reaction].coords.iter().copied()));
        (0..self.actuators.len())
            .filter(|&a| m.fixed_margin_unresolved(a) && self.actuators[a].coupled.iter().any(|k| coords.contains(k)))
            .map(|a| if m.noise[a].is_finite() { -(m.margin(a) / m.noise[a]) } else { f64::INFINITY })
            .fold(0.0, add_up)
    }

    pub fn reaction_rounding(&self, r: usize, m: &Moment, o: [f64; 3]) -> (f64, f64) {
        let w = &m.reactions[r];
        let (nf, nm) = w.rounding();
        let reached = (0..self.couplings.len()).any(|c| self.couplings[c].side[r] != 0 || self.reaches(c, r)) || m.frictions.iter().any(|fr| self.bears(fr, r));
        let (cf, cm) = match m.rounding_reach.r.get(r) {
            Some(x) => *x,
            None if !reached => (0.0, 0.0),
            None => (f64::INFINITY, f64::INFINITY),
        };
        let arm = |from: [f64; 3]| arm(from, o);
        let own_m = add_up(nm, times_up(nf, arm([0.0; 3])));
        let share = self.shortfall(r, m).max(0.0);
        let force = sum_up([nf, cf, times_up(share, nf)].into_iter());
        let moment = sum_up([own_m, cm, times_up(cf, arm([w.frame[9], w.frame[10], w.frame[11]])), times_up(share, own_m)].into_iter());
        (force, moment)
    }

    pub fn line_bands(&self, m: &Moment, k: usize) -> Vec<f64> {
        let lines = self.couplings[k].line_range();
        let shortfall = self.tension_shortfall(m, k).unwrap_or_else(|| vec![0.0; lines.len()]);
        lines.zip(shortfall).map(|(l, s)| add_up(m.tension_rounding(l), s)).collect()
    }

    pub fn tension_shortfall(&self, m: &Moment, k: usize) -> Option<Vec<f64>> {
        let share = self.shortfall_in(m, &[], &[self.trains[k]]).max(0.0);
        let mass = |l: usize| m.mass_t.get(l).copied().unwrap_or(0.0);
        let noise = |l: usize| m.tension_noise.get(l).copied().unwrap_or(f64::INFINITY);
        let band: Vec<f64> = self.couplings[k].line_range().map(|l| add_up(times_up(share, add_up(m.tension_solve_rounding(l), noise(l))), mass(l))).collect();
        band.iter().any(|x| *x != 0.0).then_some(band)
    }

    pub fn fixed_reaches(&self, r: usize) -> bool {
        let coords = &self.reactions[r].coords;
        let fixed = |a: &&super::Actuator| matches!((&a.lo, &a.hi), (Num::C(lo), Num::C(hi)) if lo == hi);
        self.actuators.iter().filter(fixed).any(|a| a.coupled.iter().any(|k| coords.contains(k)))
            || (0..self.couplings.len()).any(|c| self.reaches(c, r)) && self.actuators.iter().any(|a| fixed(&a))
    }

    fn crossed_at(&self, b: usize, m: &Moment) -> Option<String> {
        let a = &self.actuators[b];
        if m.lo[b].is_nan() || m.hi[b].is_nan() {
            return Some(format!("the effort limits of {} here are not numbers ([{}, {}]), from {}: no effort is found within them", a.path, m.lo[b], m.hi[b], a.source));
        }
        if !(m.lo[b] > m.hi[b]) {
            return None;
        }
        let speed = |rate: f64| if a.turn { format!("{:.1} rpm ({rate:.6} deg/s)", rate.abs() / 6.0) } else { format!("{rate:.6} mm/s") };
        let ends = match self.crossing(b, m) {
            Some(r) => format!("ends at {}", speed(r)),
            None => "ends below that speed".into(),
        };
        Some(format!(
            "the joint of {} moves at {} here, where its effort limits (at {}) cross, no effort lying within them: its published \
             torque-speed curve {ends} (a drive past its curve's last speed, tools/drive.ink), so the motion as written is faster than its \
             data goes",
            a.path,
            speed(m.rate[b]),
            a.source
        ))
    }

    fn crossing(&self, b: usize, m: &Moment) -> Option<f64> {
        let twin = match &self.states {
            Some(_) => self,
            None => {
                let (reload, target, built) = self.twin.as_ref()?;
                ink_kernel::once::get_or_compute(built, || crate::build_states(reload, target, self.gravity).ok()).as_ref()?
            }
        };
        let tb = twin.actuators.iter().position(|x| x.path == self.actuators[b].path)?;
        let names = |m: &Model| m.coords.iter().map(|c| c.name.clone()).collect::<Vec<_>>();
        if names(twin) != names(self) {
            return None;
        }
        let crosses = |f: f64| -> Option<bool> {
            let state: Vec<[f64; 3]> = m.q.iter().map(|c| [c[0], f * c[1], c[2]]).collect();
            let (limits, _) = twin.limits_at(m.t, &state).ok()?;
            Some(limits[tb].0 > limits[tb].1)
        };
        if crosses(0.0)? || !crosses(1.0)? {
            return None;
        }
        let (mut lo, mut hi) = (0.0, 1.0);
        for _ in 0..60 {
            let mid = 0.5 * (lo + hi);
            if crosses(mid)? { hi = mid } else { lo = mid }
        }
        Some(lo * m.rate[b])
    }

    fn unpowered(&self, coords: &[usize], m: &Moment) -> Option<String> {
        if let Some(why) =
            (0..self.actuators.len()).find(|&b| m.lo[b] > m.hi[b] && self.actuators[b].coupled.iter().any(|k| coords.contains(k))).and_then(|b| self.crossed_at(b, m))
        {
            return Some(why);
        }
        // The inverse solve finds what a fixed drive would have to supply, even where it cannot.
        if let Some((a, act)) = self.actuators.iter().enumerate().find(|(a, act)| {
            m.lo[*a] == m.hi[*a] && m.effort[*a].is_finite() && m.margin(*a) < 0.0 && !m.fixed_margin_unresolved(*a) && act.coupled.iter().any(|k| coords.contains(k))
        }) {
            return Some(format!("the required effort of {} is {}, different from its fixed rating of {}: the motion's balance is undetermined", act.path, m.effort[a], m.lo[a]));
        }
        coords.iter().find_map(|&k| m.unpowered[k].map(|u| self.unsupplied(m, k, u)))
    }

    pub fn unsupplied(&self, m: &Moment, k: usize, residual: f64) -> String {
        if residual.is_finite() {
            format!("the prescribed pose or motion needs {residual:.6} N mm per unit of {} that no actuator supplies", self.coords[k].name)
        } else if m.pm.iter().any(|row| !row[k].is_finite()) {
            UNCERTAIN_DRIVES.into()
        } else {
            format!("the force balance along {} is not finite", self.coords[k].name)
        }
    }

    pub fn massless_said(&self, labels: &[&str]) -> String {
        let mut by: Vec<(&str, Vec<&str>)> = Vec::new();
        for (label, def, _) in self.massless.iter().filter(|(label, ..)| labels.contains(&label.as_str())) {
            match by.iter_mut().find(|(d, _)| *d == def.as_str()) {
                Some((_, at)) => at.push(label),
                None => by.push((def, vec![label])),
            }
        }
        by.iter().map(|(def, at)| format!("{def} ({})", at.join(", "))).collect::<Vec<_>>().join("; ")
    }

    pub(super) fn static_refusal(&self, r: usize) -> Option<Refused> {
        let re = &self.reactions[r];
        if !re.without_mass.is_empty() {
            return Some(Refused::lacks(format!("bodies it carries have no mass: {} ({NO_MASS})", re.without_mass.join(", "))));
        }
        let blocked = self.blocks_reaction(r);
        if !blocked.is_empty() {
            return Some(Refused::lacks(format!("these moving bodies have no mass: {}: {NO_MASS}", self.massless_said(&blocked))));
        }
        if !re.unbounded.is_empty() {
            return Some(Refused::lacks(format!(
                "bodies it carries are not proven bounded, so their mass would be the window's: {} (bound each, e.g. intersect it with a box, or place it outside what the path carries)",
                re.unbounded.join(", ")
            )));
        }
        if !re.leaves_out.is_empty() {
            return Some(Refused::outside(format!("it leaves out bodies it carries whose shape moves, whose inertia is not counted: {}", re.leaves_out.join(", "))));
        }
        None
    }
}
