//! The effort plug: what an actuator (a joint with `effort-limits`) needs
//! through the written motion, as facts for the claims core, read off one
//! ink-dynamics run (`ink_dynamics::read_kinematic`) started the first time
//! an effort or load is asked and kept.
//!
//! On an actuator at path P: `peak-torque on P` (N*mm) and
//! `speed-at-peak-torque on P` (deg/s) where it turns, `peak-force on P` (N)
//! and `speed-at-peak-force on P` (mm/s) where it slides; each a size, in
//! the solver's units, which are the language's. Each moment read is a tool
//! of its own (`Effort::at`): signed `torque`/`force` and `speed` on P and on
//! a frame of its part (`P shaft`), and on loaded parts `radial-load`,
//! `axial-load`, `moment-x|y|z` (about the instance's own axes), a
//! support's share, and `tension` on a coupling's part.
//!
//! A peak's band is the solver's own (`Model::effort_band`) plus, upward
//! over a motion, `ink_dynamics::OFF_LINE` (4%) of the peak: the solver
//! picks moments so an effort lies within that of the line through its
//! neighbours, so a rating within 4% above the peak read is not settled
//! where `ink require`, reading moments alone, says it holds. A moment's
//! speed band reaches its neighbours' speeds.
//!
//! A speed needs no mass and no gravity: before any effort is asked it is
//! read off the drives at moments of the motion's own (`Kin`). An effort or
//! load needs a gravity and the masses it rests on; a massless moving body
//! opens only the facts it would change, naming the body. A ranged param the
//! model reads opens every fact: one value says nothing of the range.

use ink_claims::{About, Claims, Covers, Fact, Strength, Tool, Unavailable, Unsettled, Verdict};
use ink_dynamics::{Moment, OFF_LINE, Read, add_up, sum_up};
use ink_lang::view::ModelView;
use std::cell::{Cell, OnceCell, RefCell};
use std::collections::HashMap;

pub struct Effort<'a> {
    view: &'a RefCell<ModelView>,
    target: String,
    /// Path, whether it turns, and the frames of the part it moves.
    actuators: Vec<(String, bool, Vec<String>)>,
    /// Path, frames of the part it moves, axis.
    joints: Vec<(String, Vec<String>, usize)>,
    /// An actuator part's frame in its joint's frame (R row major, then T), by (actuator, frame); constant placements only.
    placed: HashMap<(String, String), [f64; 12]>,
    /// Coupling ends: where a `tension` is offered.
    ends: Vec<String>,
    /// Per joint: its drive's rate as a field of t, and whether it turns.
    moved: Vec<(Option<ink_dynamics::Rate>, bool)>,
    /// Reactions divided among supports, less `(by PATH)` self-divisions, which are the joint's own.
    divided: Vec<ink_dynamics::Divided>,
    reactions: RefCell<HashMap<(String, usize), Result<([f64; 3], [f64; 3]), String>>>,
    shares: RefCell<HashMap<(usize, usize), Result<(Vec<[f64; 6]>, Option<f64>), String>>>,
    run: OnceCell<Result<Read, String>>,
    runs: Cell<usize>,
    /// Joint-moments `books` balanced apart from the solve, forces then moments.
    balanced: Cell<usize>,
    balanced_moments: Cell<usize>,
    left: RefCell<HashMap<usize, Vec<String>>>,
    rates: Vec<Option<ink_dynamics::Rate>>,
    kin: OnceCell<Option<Kin>>,
    lacking: RefCell<HashMap<usize, Option<String>>>,
    massless: RefCell<HashMap<usize, Option<String>>>,
    peaks: OnceCell<Vec<f64>>,
}

/// The written motion at moments of its own, read off the drives alone: no mass or gravity needed.
struct Kin {
    t: Vec<f64>,
    rate: Vec<Vec<f64>>,
    span: Option<(f64, f64)>,
}

const KIN_STEPS: usize = 64;

/// One moment of an effort's run, as a tool (`Effort::at`).
pub struct AtMoment<'a> {
    effort: &'a Effort<'a>,
    moment: usize,
    /// Made before the run: its moment is `Kin`'s, not the run's.
    early: bool,
}

impl<'a> Effort<'a> {
    /// The plug for assembly or instance path `target`. Solves nothing.
    pub fn new(view: &'a RefCell<ModelView>, target: &str) -> Result<Effort<'a>, String> {
        let mut actuators: Vec<(String, bool, Vec<String>)> = vec![];
        let mut rates = vec![];
        let mut joints: Vec<(String, Vec<String>, usize)> = vec![];
        let mut placed = HashMap::new();
        let mut moved = vec![];
        let ctx = view.borrow().ctx.clone();
        let doc = &mut view.borrow_mut().doc;
        let items = doc.items(target)?;
        for link in items.iter().flat_map(|item| &item.links) {
            let Some(joint) = link.joint.as_ref().filter(|_| !joints.iter().any(|(path, ..)| *path == link.path)) else { continue };
            let body = items.iter().find(|item| item.label == link.path).and_then(|item| item.instance.as_ref()).and_then(|(name, _)| doc.body(name));
            let frames: Vec<String> = body.map_or(vec![], |b| b.frames.iter().map(|f| f.0.clone()).collect());
            let is_actuator = ink_dynamics::joint::effort(joint).is_some();
            if is_actuator {
                let num = |x: &ink_lang::Xf| -> Option<[f64; 12]> { Some(ink_dynamics::placement_at(doc, x, &ctx)).filter(|v| v.iter().all(|e| e.is_finite())) };
                if let (Some(b), Some(below)) = (body, num(&joint.below)) {
                    for (name, x) in &b.frames {
                        if let Some(f) = num(x) {
                            let at = |e: &[f64; 12], i: usize, j: usize| e[3 * i + j];
                            let mut out = [0.0; 12];
                            for i in 0..3 {
                                for j in 0..3 {
                                    out[3 * i + j] = (0..3).map(|k| at(&below, i, k) * at(&f, k, j)).sum();
                                }
                                out[9 + i] = (0..3).map(|k| at(&below, i, k) * f[9 + k]).sum::<f64>() + below[9 + i];
                            }
                            placed.insert((link.path.clone(), name.clone()), out);
                        }
                    }
                }
            }
            let rate = ink_dynamics::drive_rate(doc, joint);
            if is_actuator {
                actuators.push((link.path.clone(), joint.turn, frames.clone()));
                rates.push(rate);
            }
            joints.push((link.path.clone(), frames, joint.axis));
            moved.push((rate, joint.turn));
        }
        let divided = ink_dynamics::divided(doc).into_iter().filter(|d| d.supports != [d.path.clone()]).collect();
        let ends = ink_dynamics::coupling::related(doc, target).iter().filter(|r| r.couple.is_some()).flat_map(|r| [r.a.clone(), r.b.clone()]).collect();
        Ok(Effort {
            view,
            target: target.into(),
            actuators,
            joints,
            placed,
            moved,
            ends,
            divided,
            reactions: RefCell::default(),
            shares: RefCell::default(),
            run: OnceCell::new(),
            runs: Cell::new(0),
            balanced: Cell::new(0),
            balanced_moments: Cell::new(0),
            left: RefCell::default(),
            rates,
            kin: OnceCell::new(),
            lacking: RefCell::default(),
            massless: RefCell::default(),
            peaks: OnceCell::new(),
        })
    }

    /// Each run moment's weight in a midpoint-rule mean over the motion (0 at the span's ends); empty with
    /// no span or no run. Starts the run.
    pub fn steps(&self) -> Vec<f64> {
        match self.run() {
            Ok(run) if run.span.is_some() => run.at.iter().map(|(step, _)| *step).collect(),
            _ => vec![],
        }
    }

    /// The parts the model puts a rateable demand on, each with why: actuators, coupling ends, and named
    /// supports. Solves nothing.
    pub fn loaded(&self) -> Vec<(String, String)> {
        let mut out: Vec<(String, String)> = self.actuators.iter().map(|(path, ..)| (path.clone(), "it drives the motion".to_string())).collect();
        let doc = &mut self.view.borrow_mut().doc;
        for related in ink_dynamics::coupling::related(doc, &self.target).iter().filter(|r| r.couple.is_some()) {
            for (part, other) in [(&related.a, &related.b), (&related.b, &related.a)] {
                out.push((part.clone(), format!("a coupling passes force between it and {other}")));
            }
        }
        for division in &self.divided {
            out.extend(division.supports.iter().map(|s| (s.clone(), format!("it holds what {} carries", division.path))));
        }
        let mut seen: Vec<(String, String)> = vec![];
        for (path, why) in out {
            if !seen.iter().any(|(p, _)| *p == path) {
                seen.push((path, why));
            }
        }
        seen
    }

    /// The joints that hold a coupling's pull or bend an actuator's output, each with why; joints whose
    /// load is divided among supports are left to those.
    pub fn holds(&self) -> Vec<(String, String)> {
        let mut out: Vec<(String, String)> = vec![];
        {
            let doc = &mut self.view.borrow_mut().doc;
            for related in ink_dynamics::coupling::related(doc, &self.target).iter().filter(|r| r.couple.is_some()) {
                for end in [&related.a, &related.b] {
                    let Some(joint) = ink_dynamics::riding(doc, &self.target, end) else { continue };
                    if self.divided.iter().any(|d| d.path == joint) || out.iter().any(|(j, _)| *j == joint) {
                        continue;
                    }
                    let on = if joint == *end { "it".to_string() } else { format!("{end}, which it carries") };
                    out.push((joint, format!("a coupling pulls on {on}, across or along its joint")));
                }
            }
        }
        // A hobby servo's spline is not a bearing: said where bending tops a quarter of its most torque.
        if let Some(Ok(run)) = self.run.get() {
            for (a, act) in run.model.actuators.iter().enumerate() {
                if self.divided.iter().any(|d| d.path == act.path) || out.iter().any(|(j, _)| *j == act.path) {
                    continue;
                }
                let (Some(r), Some((_, _, axis))) = (run.model.reactions.iter().position(|r| r.path == act.path), self.joints.iter().find(|(p, ..)| *p == act.path)) else {
                    continue;
                };
                let mut most: Option<(f64, f64, f64)> = None;
                for (_, m) in run.at.iter().filter(|(_, m)| m.unsolved.is_none()) {
                    if self.massless_under(run, r).is_some() || run.model.reaction_refused_lossless(r, m).is_some() {
                        most = None;
                        break;
                    }
                    let (force, moment) = m.reactions[r].local();
                    let bending = across(moment, *axis);
                    if most.is_none_or(|b| bending > b.1) {
                        most = Some((across(force, *axis), bending, m.t));
                    }
                }
                let turned = run.at.iter().map(|(_, m)| m.effort[a].abs()).fold(0.0, f64::max);
                if let Some((force, bending, t)) = most.filter(|b| b.1 > 0.25 * turned && b.1 > 1.0) {
                    out.push((
                        act.path.clone(),
                        format!(
                            "what it carries bends its output with {} N*mm across its axis and pushes {} N across it at t = {}, beside the {} N*mm at most it turns with",
                            round3(bending),
                            round3(force),
                            round3(t),
                            round3(turned)
                        ),
                    ));
                }
            }
        }
        out
    }

    /// What the motion needs that nothing in the design supplies or holds, each said: unpowered coordinates,
    /// still joints nothing holds, actuators that drive nothing, bodies moved through no joint, unlinked
    /// couplings, loads to ground and floating supports. Starts the run where a gravity is declared.
    pub fn unheld(&self) -> Vec<String> {
        let mut out = vec![];
        if ink_dynamics::gravity(&self.view.borrow().doc).is_some()
            && let Ok(run) = self.run()
        {
            for (k, coord) in run.model.coords.iter().enumerate() {
                let most = run.at.iter().filter_map(|(_, m)| Some((m.unpowered[k]?, m.t))).max_by(|a, b| a.0.abs().total_cmp(&b.0.abs()));
                if let Some((effort, t)) = most {
                    out.push(format!(
                        "the motion as written needs {} (N on a slide, N*mm per degree turned) along {} at t = {} that no actuator supplies: nothing drives what moves \
                         along it, and nothing joins it to what does, so the efforts found leave it out. Join it: place it on the frame of the part that moves it, write \
                         its motion as a formula of that part's ((slide y (* r (/ angle 1rad))) for what a drum of radius r winds) and relate the two by what is \
                         between them ((cord 10mm)), or give its joint an (actuator)",
                        round3(effort).abs(),
                        coord.name,
                        round3(t)
                    ));
                }
            }
            let doc = &self.view.borrow().doc;
            for (j, (path, _, axis)) in self.joints.iter().enumerate() {
                let (rate, turn) = self.moved[j];
                let still = rate.is_some_and(|rate| doc.g.as_const(rate) == Some(0.0));
                if !still || self.actuators.iter().any(|(p, ..)| p == path) {
                    continue;
                }
                let Some(r) = run.model.reactions.iter().position(|r| r.path == *path) else { continue };
                let Some((_, m)) = run.at.first() else { continue };
                if run.model.reaction_refused_lossless(r, m).is_some() || !run.model.blocks_reaction(r).is_empty() {
                    continue;
                }
                let (force, moment) = m.reactions[r].local();
                let (along, all) = if turn { (moment[*axis], norm3(moment)) } else { (force[*axis], norm3(force)) };
                // A mass measured to a part in a thousand may leave this much: a balanced roller is not unheld.
                if along.abs() > 1e-3 * all + 0.01 {
                    out.push(format!(
                        "{path} is free to {} and does not move, and what it carries needs {} {} there that nothing supplies: nothing holds it, and it would not stay. Say \
                         what holds it: an (actuator) or (effort-limits LO HI) on its joint (a motor, a brake), a coupling to what does, or place it without the joint",
                        if turn { "turn" } else { "slide" },
                        round3(along).abs(),
                        if turn { "N*mm about its axis" } else { "N along it" }
                    ));
                }
            }
            // "No effort": under 1e-5 of the largest force any joint holds, at a millimetre.
            let held = run.at.iter().flat_map(|(_, m)| m.reactions.iter()).map(|w| norm3(w.force)).fold(0.0, f64::max);
            let massive = held > 1e-9;
            for (a, act) in run.model.actuators.iter().enumerate() {
                let (effort, rate) = run.at.iter().fold((0.0f64, 0.0f64), |(e, r), (_, m)| (e.max(m.effort[a].abs()), r.max(m.rate[a].abs())));
                if massive && rate > 0.0 && effort <= 1e-5 * held && run.at.iter().all(|(_, m)| run.model.refusal_lossless(a, m).is_none()) {
                    out.push(format!(
                        "{} moves through the whole motion with no effort to speak of ({effort:.1e} at most): this motor drives nothing. What it was meant to move is not on the part it turns or \
                         slides: place that on the motor's moving frame ((frame-of MOTOR output), (frame-of MOTOR shaft)), not on its case",
                        act.path
                    ));
                }
            }
            if !run.model.driven_by_nothing.is_empty() {
                out.push(format!(
                    "these bodies are moved by a formula of t through no joint, so no actuator is charged for moving them: {}. Put each on a joint ((turn ...), (slide ...))",
                    run.model.driven_by_nothing.join(", ")
                ));
            }
        }
        if let Some(Ok(run)) = self.run.get() {
            for (joint, by) in &run.model.unlinked {
                out.push(format!(
                    "{joint} moves by {}'s coordinate, and no part between them is in the model: nothing relates them (a belt, a cord, a mesh) and it does not ride \
                     {}'s moving frame. What such a part adds (its mass, its tension, its stiffness, its losses and its own rating) is not checked. Relate \
                     {joint} to what moves it by what is between them: (relate DRUM {joint} (cord 10mm)), (belt-span ...), (gear-mesh ...), (rack-mesh ...); \
                     or, if it is fixed to the motor's output, place it there ((frame-of MOTOR shaft)) with no joint of its own",
                    by.join(" and "),
                    by.join(" or ")
                ));
            }
        }
        out.extend(ink_dynamics::loads_to_ground(&mut self.view.borrow_mut().doc, &self.target));
        let held: Vec<(String, Vec<String>)> = self.divided.iter().map(|d| (d.path.clone(), d.supports.clone())).collect();
        for (support, joint) in ink_dynamics::supports_floating(&mut self.view.borrow_mut(), &self.target, &held) {
            out.push(format!(
                "{support} is named as holding {joint} and touches nothing else: its box is clear of every other part by more than 1 mm, so nothing passes its load on. \
                 Place it in what holds it (a bearing in its housing), or model that part"
            ));
        }
        out
    }

    /// The answer's books, re-added independently of the split and the solve they check, each imbalance
    /// said (where, how much, which direction): divided reactions against their shares, each support's
    /// offered load against every share it was given, actuator power against the motion's rate of work,
    /// and (by finite differences of the carried bodies) each joint's reaction against weight, loads,
    /// coupling pulls and m a, forces and moments. Tolerance: 1e-3 of the sums plus the masses' bounds.
    /// Empty before the run.
    pub fn books(&self) -> Vec<String> {
        let Some(Ok(run)) = self.run.get() else { return vec![] };
        if run.weightless {
            return vec![];
        }
        let params = self.view.borrow().ctx.params.clone();
        let dir = |v: [f64; 3]| {
            let n = norm3(v).max(1e-300);
            format!("({}, {}, {})", round3(v[0] / n), round3(v[1] / n), round3(v[2] / n))
        };
        let mut worst: Vec<(String, f64, String)> = vec![];
        let mut note = |key: String, much: f64, said: String| match worst.iter_mut().find(|w| w.0 == key) {
            Some(w) if w.1 >= much => {}
            Some(w) => (w.1, w.2) = (much, said),
            None => worst.push((key, much, said)),
        };
        let design = ink_claims::Design::default();
        for (moment, (_, m)) in run.at.iter().enumerate() {
            if m.unsolved.is_some() {
                continue;
            }
            for division in &self.divided {
                let Some(Ok(([given, needed, given_m, needed_m], axis))) = division.books(run, m.t, &params) else { continue };
                // The joint's own drive carries its axis component.
                let across = |v: [f64; 3], turns: bool| match axis {
                    Some((turn, u)) if turn == turns => {
                        let along = (0..3).map(|i| v[i] * u[i]).sum::<f64>();
                        std::array::from_fn(|i| v[i] - along * u[i])
                    }
                    _ => v,
                };
                let thrust = division.shares(run, m.t, &params).and_then(Result::ok).and_then(|(_, thrust)| thrust).unwrap_or(0.0);
                let moved: f64 = division.share_moves(run, m.t, &params).iter().map(|(_, t)| t.abs()).sum();
                let (left, scale) = (across(sub3(needed, given), false), norm3(needed).max(norm3(given)));
                if (norm3(left) - thrust).abs() > 1e-3 * scale + moved + 1e-6 {
                    note(
                        format!("f {}", division.path),
                        norm3(left),
                        format!(
                            "what {} needs held and what its supports ({}) were given differ by {} N along {} at t = {} (needed {} N, given {} N)",
                            division.path,
                            division.supports.join(", "),
                            round3(norm3(left)),
                            dir(left),
                            round3(m.t),
                            round3(norm3(needed)),
                            round3(norm3(given))
                        ),
                    );
                }
                // With thrust left to the locating bearings, its line (and so the moment) is not the split's to say.
                let (left, scale) = (across(sub3(needed_m, given_m), true), norm3(needed_m).max(norm3(given_m)));
                if thrust == 0.0 && norm3(left) > 1e-3 * scale + 1e-3 * norm3(needed) + 1e-6 {
                    note(
                        format!("m {}", division.path),
                        norm3(left),
                        format!(
                            "the moment {} needs held and the moment its supports ({}) were given differ by {} N*mm about {} at t = {}",
                            division.path,
                            division.supports.join(", "),
                            round3(norm3(left)),
                            dir(left),
                            round3(m.t)
                        ),
                    );
                }
            }
            let mut seen: Vec<&String> = vec![];
            for (division, k) in self.divided.iter().flat_map(|d| (0..d.supports.len()).map(move |k| (d, k))) {
                let support = &division.supports[k];
                if seen.contains(&support) {
                    continue;
                }
                seen.push(support);
                let mut given = [0.0; 6];
                let mut whole = true;
                for (d2, k2) in self.divided.iter().filter_map(|d2| Some((d2, d2.supports.iter().position(|s| s == support)?))) {
                    match d2.given(run, m.t, &params, k2) {
                        Some(share) => (0..6).for_each(|i| given[i] += share[i]),
                        None => whole = false,
                    }
                }
                if !whole {
                    continue;
                }
                let assigned = if division.guides[k] { given[1].hypot(given[2]) } else { given[0].hypot(given[1]) };
                let claims = ink_claims::Claims::new(&design, &[]);
                let Some(offered) = self.load(&ink_claims::about("radial-load", support), moment, false, &claims).and_then(|f| f.value) else { continue };
                if (offered - assigned).abs() > 1e-3 * assigned.max(offered) + 1e-6 {
                    note(
                        format!("s {support}"),
                        (offered - assigned).abs(),
                        format!(
                            "{support} is offered {} N across it and was given {} N in all by the joints it is named as holding: {} N {} at t = {}",
                            round3(offered),
                            round3(assigned),
                            round3((offered - assigned).abs()),
                            if offered < assigned { "is not counted" } else { "is counted twice" },
                            round3(m.t)
                        ),
                    );
                }
            }
            let supplied: f64 = (0..run.model.actuators.len())
                .map(|a| {
                    m.effort[a] * m.rate[a] * if self.actuators.iter().any(|(p, turn, _)| *p == run.model.actuators[a].path && *turn) { std::f64::consts::PI / 180.0 } else { 1.0 }
                })
                .sum();
            let taken: f64 = (0..m.f.len()).map(|k| m.f[k] * m.q[k][1]).sum();
            let scale: f64 = (0..m.f.len()).map(|k| (m.f[k] * m.q[k][1]).abs()).sum::<f64>().max(supplied.abs());
            let slack = 1e-3 * scale + (0..run.model.actuators.len()).map(|a| ink_dynamics::times(m.bound[a] + m.loss_bound[a], m.rate[a]).abs()).sum::<f64>() + 1e-6;
            let powered = m.unpowered.iter().all(Option::is_none)
                && supplied.is_finite()
                && taken.is_finite()
                // A massless actuator is refused at every moment: said once elsewhere.
                && (0..run.model.actuators.len()).all(|a| self.lacks(run, a).is_none() && run.model.refusal_lossless(a, m).is_none());
            let off = if run.model.lossy() { (taken - supplied).max(0.0) } else { (taken - supplied).abs() };
            if powered && off > slack {
                note(
                    "p".into(),
                    off,
                    format!(
                        "the actuators supply {} N*mm/s and the motion takes {} N*mm/s along its coordinates at t = {}: {} N*mm/s {}",
                        round3(supplied),
                        round3(taken),
                        round3(m.t),
                        round3(off),
                        if supplied < taken { "comes from nowhere" } else { "goes nowhere, with no coupling stating a loss" }
                    ),
                );
            }
        }
        // Each joint's reaction against weight + loads + coupling pulls - m a, at most 33 moments. Skipped: a
        // carried belt, a moving shape, an acceleration jump.
        let gravity = ink_dynamics::gravity(&self.view.borrow().doc).unwrap_or([0.0; 3]);
        let loads = ink_dynamics::loads_written(&mut self.view.borrow_mut().doc, &self.target);
        let view = &*self.view.borrow();
        let every = (run.at.len() / 33).max(1);
        let h = run.span.map_or(1e-4, |(a, b)| 1e-4 * (b - a));
        for (_, m) in run.at.iter().step_by(every).filter(|(_, m)| m.unsolved.is_none()) {
            for (r, reaction) in run.model.reactions.iter().enumerate() {
                if self.massless_under(run, r).is_some() || run.model.reaction_refused_lossless(r, m).is_some() || reaction.path == self.target {
                    continue;
                }
                let Some((bodies, other)) = run.model.carried_masses(r, m.t) else { continue };
                if !other.is_empty() || bodies.is_empty() {
                    continue;
                }
                let Some(pull) = run.model.coupling_pull(r, m) else { continue };
                let at = |t: f64| run.model.carried_masses(r, t).map(|(bodies, _)| bodies);
                let (Some(b2), Some(b1), Some(a1), Some(a2)) = (at(m.t - 2.0 * h), at(m.t - h), at(m.t + h), at(m.t + 2.0 * h)) else { continue };
                // Centred, one-sided before, one-sided after: they disagree where acceleration jumps.
                let second = |x: &[(f64, [f64; 3])], y: &[(f64, [f64; 3])], z: &[(f64, [f64; 3])]| -> [f64; 3] {
                    std::array::from_fn(|i| (0..bodies.len()).map(|k| bodies[k].0 * 1e-6 * (x[k].1[i] - 2.0 * y[k].1[i] + z[k].1[i]) / (h * h)).sum())
                };
                let (ma, before, after) = (second(&b1, &bodies, &a1), second(&b2, &b1, &bodies), second(&bodies, &a1, &a2));
                let weight: [f64; 3] = std::array::from_fn(|i| bodies.iter().map(|(mass, _)| mass * 1e-3 * gravity[i]).sum());
                let on = |path: &str| reaction.carries.iter().any(|c| c == path || c.strip_prefix(path).is_some_and(|rest| rest.starts_with('/')));
                let ctx = ink_dynamics::Ctx { t: m.t, ..view.ctx.clone() };
                let applied = loads.iter().filter(|(path, _)| on(path)).fold([0.0; 3], |sum, (_, force)| add3(sum, force.map(|n| view.doc.scalar(n, &ctx))));
                let held = m.reactions[r].force;
                let scale = norm3(held) + norm3(weight) + norm3(applied) + norm3(pull) + norm3(ma);
                let jump = 2e-2 * norm3(ma).max(norm3(before)).max(norm3(after)) + 1e-6 * scale + 1e-9;
                if !applied.iter().all(|x| x.is_finite()) || norm3(sub3(ma, before)) > jump || norm3(sub3(ma, after)) > jump {
                    continue;
                }
                self.balanced.set(self.balanced.get() + 1);
                let left = sub3(add3(add3(add3(held, weight), applied), pull), ma);
                let shaken = ink_dynamics::reaction_bound(run, &reaction.path, m.t).0;
                if norm3(left) > 1e-3 * scale + shaken + 1e-6 {
                    note(
                        format!("b {}", reaction.path),
                        norm3(left),
                        format!(
                            "what {} carries weighs {} N, is loaded with {} N, is pulled by couplings with {} N and takes {} N to speed up, and its joint's reaction is {} N: {} N \
                             along {} is unaccounted at t = {}",
                            reaction.path,
                            round3(norm3(weight)),
                            round3(norm3(applied)),
                            round3(norm3(pull)),
                            round3(norm3(ma)),
                            round3(norm3(held)),
                            round3(norm3(left)),
                            dir(left),
                            round3(m.t)
                        ),
                    );
                }
                // Moments about the world origin against dL/dt of the carried bodies (gyroscopic terms included).
                let at = |t: f64| run.model.carried_momentum(r, t, h);
                let (Some(l0), Some(l1), Some(l2), Some(acting)) = (at(m.t - 2.0 * h), at(m.t), at(m.t + 2.0 * h), run.model.carried_moment(r, m, gravity)) else { continue };
                let diff = |x: [f64; 3], y: [f64; 3], over: f64| -> [f64; 3] { std::array::from_fn(|i| (y[i] - x[i]) / over) };
                let (dl, before, after) = (diff(l0, l2, 4.0 * h), diff(l0, l1, 2.0 * h), diff(l1, l2, 2.0 * h));
                let held_m = m.reactions[r].moment;
                let scale_m = norm3(held_m) + norm3(acting) + norm3(dl);
                let jump = 2e-2 * norm3(dl).max(norm3(before)).max(norm3(after)) + 1e-6 * scale_m + 1e-9;
                if norm3(sub3(dl, before)) > jump || norm3(sub3(dl, after)) > jump {
                    continue;
                }
                self.balanced_moments.set(self.balanced_moments.get() + 1);
                let left = sub3(add3(held_m, acting), dl);
                let shaken_m = ink_dynamics::reaction_bound(run, &reaction.path, m.t).1;
                if norm3(left) > 2e-3 * scale_m + shaken_m + 1e-6 {
                    note(
                        format!("bm {}", reaction.path),
                        norm3(left),
                        format!(
                            "about the world's origin, what acts on what {} carries (weights, loads, couplings) turns it with {} N*mm, its motion takes {} N*mm, and its \
                             joint's reaction gives {} N*mm: {} N*mm about {} is unaccounted at t = {}",
                            reaction.path,
                            round3(norm3(acting)),
                            round3(norm3(dl)),
                            round3(norm3(held_m)),
                            round3(norm3(left)),
                            dir(left),
                            round3(m.t)
                        ),
                    );
                }
            }
        }
        worst.into_iter().map(|(_, _, said)| said).collect()
    }

    /// Joint-moments `books` balanced: (forces, moments).
    pub fn balanced(&self) -> (usize, usize) {
        (self.balanced.get(), self.balanced_moments.get())
    }

    /// What the answers assume because the design does not say: couplings with no stated efficiency (or
    /// none findable) taken as lossless, so efforts through them are the least the motion can need.
    pub fn assumed(&self) -> Vec<String> {
        let Some(Ok(run)) = self.run.get() else { return vec![] };
        let mut names: Vec<&str> = vec![];
        for (_, m) in &run.at {
            for k in 0..run.model.actuators.len() {
                for name in run.model.unknown_losses(k, m) {
                    if !names.contains(&name) {
                        names.push(name);
                    }
                }
            }
        }
        let (carried, names): (Vec<&str>, Vec<&str>) =
            names.into_iter().partition(|name| run.model.gives_efficiency(name.rsplit_once(" (").map_or(name, |(n, _)| n)) || run.model.gives_efficiency(name));
        let on_carrier = (!carried.is_empty()).then(|| {
            format!(
                "no loss in {}: its parts move apart in no one carrier's frame (a part on each of two carriers, or on two its partner does not ride, or a fixed pulley belted to one on a carriage), and its loss, on their motion in such a frame, is \
                 not found, so the efforts through it are the least the motion can need",
                carried.join(", ")
            )
        });
        if names.is_empty() {
            return on_carrier.into_iter().collect();
        }
        let mut kinds: Vec<&str> = names.iter().filter_map(|name| name.rsplit_once(" (").map(|(_, kind)| kind.trim_end_matches(')'))).collect();
        kinds.dedup();
        let forms: Vec<String> = kinds.iter().map(|kind| format!("({kind} ... 0.95)")).collect();
        let unstated = format!(
            "no loss in {}: {} no efficiency, so the efforts through {} are the least the motion can need. To count its loss, write the share of power it passes last \
             in its kind, after what is there: {}, with the maker's number in place of 0.95",
            names.join(", "),
            if names.len() == 1 { "it states" } else { "they state" },
            if names.len() == 1 { "it" } else { "them" },
            forms.join(", ")
        );
        std::iter::once(unstated).chain(on_carrier).collect()
    }

    /// The imported files' loads this design does not carry though it places what they are on, each said.
    pub fn loads_left(&self) -> Vec<String> {
        ink_dynamics::loads_not_applied(&mut self.view.borrow_mut().doc, &self.target).iter().map(|l| l.said()).collect()
    }

    /// The span read, and why the written motion is not over at its end, if it is not: still moving, or
    /// moving again within one span's length after, and not repeating the span (a steady cycle repeats).
    pub fn span(&self) -> (Option<(f64, f64)>, Option<String>) {
        let Some(Ok(run)) = self.run.get() else {
            let Some((kin, span)) = self.kin.get().and_then(|k| k.as_ref()).and_then(|k| Some((k, k.span?))) else { return (None, None) };
            let view = &*self.view.borrow();
            let rates = |t: f64| -> Option<Vec<f64>> {
                let ctx = ink_dynamics::Ctx { t, ..view.ctx.clone() };
                Some(self.rates.iter().flatten().map(|&rate| view.doc.scalar(rate, &ctx)).collect())
            };
            let most = |k: usize, end: f64| kin.rate[k].iter().fold(end, |m, r| m.max(r.abs()));
            return (Some(span), self.span_goes_on(span, rates, most, |k| &self.actuators[k].0));
        };
        let Some(span) = run.span else { return (None, None) };
        let rates = |t: f64| {
            let m = run.model.at(t);
            m.unsolved.is_none().then(|| m.q.iter().map(|q| q[1]).collect::<Vec<f64>>())
        };
        let most = |k: usize, end: f64| run.at.iter().map(|(_, m)| m.q[k][1].abs()).fold(end, f64::max);
        (Some(span), self.span_goes_on(span, rates, most, |k| &run.model.coords[k].name))
    }

    fn span_goes_on<'s>(&self, (a, b): (f64, f64), rates: impl Fn(f64) -> Option<Vec<f64>>, most: impl Fn(usize, f64) -> f64, name: impl Fn(usize) -> &'s str) -> Option<String> {
        let end = rates(b)?;
        let near = |k: usize, x: f64, y: f64| (x - y).abs() <= 1e-6 * most(k, end[k].abs()) + 1e-9;
        let moving = (0..end.len()).find(|&k| !near(k, end[k], 0.0));
        let (mut holds, mut repeats, mut first) = (moving.is_none(), true, None);
        for i in 1..=8 {
            let s = (b - a) * i as f64 / 8.0;
            let after = rates(b + s)?;
            let again = rates(a + s);
            for k in 0..end.len() {
                if !near(k, after[k], end[k]) {
                    holds = false;
                    first = first.or(Some((k, b + s, after[k])));
                }
                if moving == Some(k) && i == 8 {
                    first = first.or(Some((k, b + s, after[k])));
                }
                repeats &= again.as_ref().is_some_and(|again| near(k, after[k], again[k]));
            }
        }
        let why = first.filter(|_| !holds && !repeats).map(|(k, t, rate)| {
            format!(
                "the written motion goes on after the span's end: {} moves at {} a second at t = {b} and at {} at t = {}, neither at rest nor repeating the span. \
                 The answer is of t {a} to {b} alone: give a span that covers the motion ((t-span A B), or --t-span A:B)",
                name(k),
                round3(end[k]),
                round3(rate),
                round3(t)
            )
        });
        why.or_else(|| if holds { self.beyond(&self.view.borrow(), a, b) } else { None })
    }

    /// For a motion at rest through one span past its end: None where interval bounds prove every drive at
    /// rest for good after b; else where it moves again (by bisection), or that it is not known.
    fn beyond(&self, view: &ModelView, a: f64, b: f64) -> Option<String> {
        if !view.ctx.p_spans.is_empty() {
            return None;
        }
        let ctx = &view.ctx;
        let rest = |k: usize, from: f64, to: f64| match self.moved[k].0 {
            Some(rate) => {
                let (low, high) = ink_dynamics::rate_bounds(&view.doc, rate, ctx, (from, to));
                low.abs() <= 1e-9 && high.abs() <= 1e-9
            }
            None => false,
        };
        // From just past b: a profile ending exactly at b reads there as either piece.
        let (b0, far) = (b + 1e-6 * (b - a), b + 1e9);
        let open: Vec<usize> = (0..self.moved.len()).filter(|&k| !rest(k, b0, far)).collect();
        let k = *open.first()?;
        let alone = format!("The answer is of t {a} to {b} alone: give a span that covers the motion ((t-span A B), or --t-span A:B)");
        let Some(rate) = self.moved[k].0 else {
            return Some(format!(
                "it is not known whether the written motion goes on after the span's end: {} is moved by a value solved or simulated, which is not read past t = {b}. {alone}",
                self.joints[k].0
            ));
        };
        let (mut from, mut to) = (b0, far);
        while to - from > 1e-3 * (b - a) {
            let mid = 0.5 * (from + to);
            if rest(k, from, mid) {
                from = mid;
            } else {
                to = mid;
            }
        }
        let read = |t: f64| view.doc.scalar(rate, &ink_dynamics::Ctx { t, ..ctx.clone() });
        let found = (0..=64).map(|i| from + (to - from + 0.25 * (b - a)) * i as f64 / 64.0).map(|t| (t, read(t))).find(|(_, r)| r.abs() > 1e-9);
        Some(match found {
            Some((t, r)) => format!(
                "the written motion goes on after the span's end: {} is at rest at t = {b} and moves again, at {} a second at t = {}. {alone}",
                self.joints[k].0,
                round3(r),
                round3(t)
            ),
            None => format!(
                "it is not known whether the written motion goes on after the span's end: nothing proves {} at rest for good after t = {b} (its drive's formula is not \
                 one whose end the kernel can read: a profile with a duration, a clamp or a select on t is), and it was not found moving. {alone}",
                self.joints[k].0
            ),
        })
    }

    pub fn runs(&self) -> usize {
        self.runs.get()
    }

    /// The tool for moment `moment`, None past the last. Starts nothing: before the run the moments are
    /// `Kin`'s; an effort asked at one starts the run, whose moments then count (both start at the span's start).
    pub fn at(&'a self, moment: usize) -> Option<AtMoment<'a>> {
        let (known, early) = match self.run.get() {
            Some(Ok(run)) => (run.at.len(), false),
            _ => (self.kin().map_or(1, |kin| kin.t.len()), true),
        };
        (moment < known).then_some(AtMoment { effort: self, moment, early })
    }

    /// None where a rate reads a solve or simulation, a param is ranged, or a rate is not finite.
    fn kin(&self) -> Option<&Kin> {
        self.kin
            .get_or_init(|| {
                let view = &*self.view.borrow();
                let rates: Vec<ink_dynamics::Rate> = self.rates.iter().copied().collect::<Option<_>>()?;
                if !view.ctx.p_spans.is_empty() {
                    return None;
                }
                let span = view.motion.or(view.doc.t_span);
                let t: Vec<f64> = match span {
                    Some((a, b)) => {
                        let h = (b - a) / KIN_STEPS as f64;
                        std::iter::once(a).chain((0..KIN_STEPS).map(|i| a + h * (i as f64 + 0.5))).chain([b]).collect()
                    }
                    None => vec![view.ctx.t],
                };
                let at = |t: f64| -> Vec<f64> {
                    let ctx = ink_dynamics::Ctx { t, ..view.ctx.clone() };
                    rates.iter().map(|&rate| view.doc.scalar(rate, &ctx)).collect()
                };
                let by_moment: Vec<Vec<f64>> = t.iter().map(|&t| at(t)).collect();
                let rate: Vec<Vec<f64>> = (0..rates.len()).map(|k| by_moment.iter().map(|m| m[k]).collect()).collect();
                rate.iter().flatten().all(|x| x.is_finite()).then_some(Kin { t, rate, span })
            })
            .as_ref()
    }

    /// Why an early tool's `Kin` moment has no run fact of the same index (they coincide only at the
    /// span's start), so no speed of one moment is read beside an effort of another.
    fn other_moment(&self, run: &Read, moment: usize) -> Option<String> {
        let kin = self.kin.get()?.as_ref()?;
        let same = moment == 0 && run.at.first().is_some_and(|(_, m)| m.t == kin.t[0]);
        (!same).then(|| {
            format!(
                "this moment (t = {}) was read from the written motion alone, before any effort was asked; the efforts' run reads moments of its own. \
                 Ask the motion's moments in order from the first",
                kin.t.get(moment).copied().unwrap_or(f64::NAN)
            )
        })
    }

    /// Actuator `k`'s speed at `Kin` moment `moment`, where no run has started.
    fn kin_speed(&self, about: &About, k: usize, moment: usize, unit: &str) -> Option<Fact> {
        if matches!(self.run.get(), Some(Ok(_))) {
            return None;
        }
        let kin = self.kin()?;
        let (rate, t) = (*kin.rate[k].get(moment)?, kin.t[moment]);
        let mut fact = Fact { about: about.clone(), unit: unit.into(), from: format!("the written motion of {}", self.target), ..Fact::default() };
        (fact.value, fact.strength, fact.covers) = (Some(rate), Some(Strength::Estimated), vec![("t".into(), Covers::One)]);
        fact.notes.push(format!("at t = {t}"));
        fact.notes.push(match kin.span {
            Some(_) => format!("the rate of its drive as written, read at the span's ends and the middles of {KIN_STEPS} even steps: an estimate between them"),
            None => "the rate of its drive as written, at that moment".into(),
        });
        let near = [moment.checked_sub(1), Some(moment + 1)].into_iter().flatten().filter_map(|i| kin.rate[k].get(i).copied());
        speed_band(&mut fact, rate, near);
        Some(fact)
    }

    fn run(&self) -> &Result<Read, String> {
        self.run.get_or_init(|| {
            self.runs.set(self.runs.get() + 1);
            let view = &mut *self.view.borrow_mut();
            let span = view.motion.or(view.doc.t_span);
            ink_dynamics::read_kinematic(view, &self.target, span).map_err(|e| e.message)
        })
    }

    /// The actuator at `on` (its path, or with `frames` a frame of its part): (path, effort name, effort unit, rate unit).
    fn asked(&self, on: &str, frames: bool) -> Option<(&str, &'static str, &'static str, &'static str)> {
        let (path, turn, _) = self.actuators.iter().find(|(path, _, has)| path == on || (frames && on_frame(on, path, has)))?;
        Some(if *turn { (path, "torque", "N*mm", "deg/s") } else { (path, "force", "N", "mm/s") })
    }

    /// Why the run has no effort of actuator `k`: no gravity, or massless moving bodies it rests on, named.
    fn lacks(&self, run: &Read, k: usize) -> Option<String> {
        if run.weightless {
            return Some(ink_dynamics::no_gravity().message);
        }
        let mut lacking = self.lacking.borrow_mut();
        lacking
            .entry(k)
            .or_insert_with(|| {
                let without = run.model.blocked(k);
                (!without.is_empty()).then(|| format!("these moving bodies its effort rests on have no mass: {}", run.model.massless_said(&without)))
            })
            .clone()
    }

    /// The massless moving bodies reaction `r` rests on, said.
    fn massless_under(&self, run: &Read, r: usize) -> Option<String> {
        let mut massless = self.massless.borrow_mut();
        massless
            .entry(r)
            .or_insert_with(|| {
                let without = run.model.blocks_reaction(r);
                (!without.is_empty()).then(|| run.model.massless_said(&without))
            })
            .clone()
    }

    fn peak(&self, run: &Read, k: usize) -> f64 {
        self.peaks.get_or_init(|| (0..run.model.actuators.len()).map(|a| run.at.iter().map(|(_, m)| m.effort[a].abs()).fold(0.0, f64::max)).collect())[k]
    }

    /// The run, actuator `path`'s index in it and the fact's common notes; or the fact opened with why.
    /// `effort`: an effort is asked, not a speed.
    fn begun(&self, about: &About, path: &str, unit: &str, effort: bool) -> Result<(&Read, usize, Fact), Fact> {
        let mut fact = Fact { about: about.clone(), unit: unit.into(), from: format!("ink effort on {}", self.target), ..Fact::default() };
        let (outside, undecided) = (Verdict::NotAvailable(Unavailable::Outside), Verdict::NotSettled(Unsettled::Undecided));
        if effort && ink_dynamics::gravity(&self.view.borrow().doc).is_none() {
            return Err(open_fact(fact, Verdict::NotSettled(Unsettled::Lacks), ink_dynamics::no_gravity().message));
        }
        let run = match self.run() {
            Ok(run) => run,
            Err(why) if ink_dynamics::gravity(&self.view.borrow().doc).is_none() => return Err(open_fact(fact, Verdict::NotSettled(Unsettled::Lacks), why.clone())),
            Err(why) => return Err(open_fact(fact, undecided, why.clone())),
        };
        let Some(k) = run.model.actuators.iter().position(|a| a.path == path) else {
            return Err(open_fact(fact, outside, "the run names no such actuator".into()));
        };
        if let Some(why) = self.ranged(run) {
            return Err(open_fact(fact, outside, why));
        }
        if let Some(why) = self.lacks(run, k).filter(|_| effort) {
            return Err(open_fact(fact, Verdict::NotSettled(Unsettled::Lacks), why));
        }
        match &run.sprung[k] {
            Err(why) => return Err(open_fact(fact, undecided, format!("refused: {why}"))),
            Ok(true) => return Err(open_fact(fact, outside, "its effort is its spring's in a simulation, whose moments this plug does not read".into())),
            Ok(false) => {}
        }
        fact.strength = Some(Strength::Estimated);
        let mut left = self.left.borrow_mut();
        let left = left.entry(k).or_insert_with(|| {
            let mut left = vec![];
            if let Some(steps) = &run.steps {
                let mut gaps: Vec<(f64, f64)> = steps.unchecked.iter().chain(&steps.loose).chain(&run.gaps[k]).copied().collect();
                gaps.sort_by(|a, b| a.0.total_cmp(&b.0));
                left.extend(ink_lang::motion::not_followed(ink_lang::motion::MODEL_GAP, &gaps));
            }
            left.extend(unsettled_masses(run));
            left
        });
        fact.left_out.extend(left.iter().cloned());
        fact.notes.push(run.method.into());
        Ok((run, k, fact))
    }

    /// The run for a load or tension, or `fact` opened: no gravity, run failed, or a ranged param read.
    fn run_weighted(&self, fact: Fact) -> Result<(&Read, Fact), Fact> {
        let lacks = Verdict::NotSettled(Unsettled::Lacks);
        let no_gravity = || format!("nothing states it, and the model does not work it out: {}", ink_dynamics::no_gravity().message);
        if ink_dynamics::gravity(&self.view.borrow().doc).is_none() {
            return Err(open_fact(fact, lacks, no_gravity()));
        }
        let run = match self.run() {
            Ok(run) => run,
            Err(why) => return Err(open_fact(fact, Verdict::NotSettled(Unsettled::Undecided), why.clone())),
        };
        if let Some(why) = self.ranged(run) {
            return Err(open_fact(fact, Verdict::NotAvailable(Unavailable::Outside), why));
        }
        if run.weightless {
            return Err(open_fact(fact, lacks, no_gravity()));
        }
        Ok((run, fact))
    }

    /// Moment `moment` of `run`, or `fact` opened (early mismatch, unsolved); None past the last.
    fn moment_of<'r>(&self, run: &'r Read, fact: Fact, moment: usize, early: bool) -> Option<Result<(&'r Moment, Fact), Fact>> {
        if let Some(why) = self.other_moment(run, moment).filter(|_| early) {
            return Some(Err(open_fact(fact, Verdict::NotSettled(Unsettled::Undecided), why)));
        }
        let m = &run.at.get(moment)?.1;
        if let Some(why) = &m.unsolved {
            return Some(Err(open_fact(fact, Verdict::NotSettled(Unsettled::Undecided), format!("refused at t {}: {why}", m.t))));
        }
        Some(Ok((m, fact)))
    }

    fn division_shares(&self, run: &Read, d: usize, moment: usize, t: f64) -> Result<(Vec<[f64; 6]>, Option<f64>), String> {
        let division = &self.divided[d];
        self.shares
            .borrow_mut()
            .entry((d, moment))
            .or_insert_with(|| division.shares(run, t, &self.view.borrow().ctx.params).unwrap_or_else(|| Err(format!("the run reads no reaction of {}", division.path))))
            .clone()
    }

    /// Why the run, at one value of each param, says nothing of a ranged param its model reads.
    fn ranged(&self, run: &Read) -> Option<String> {
        let view = self.view.borrow();
        if view.ctx.p_spans.is_empty() {
            return None;
        }
        let ranged: Vec<String> = (run.model.reads.iter().chain(&run.model.reads_carried))
            .filter_map(|name| Some((name, view.ctx.p_spans.get(view.doc.param_index(name)? as u32)?)))
            .map(|(name, (low, high))| format!("'{name}' ({low} to {high})"))
            .collect();
        (!ranged.is_empty()).then(|| {
            format!(
                "it is found at one value of each param, and its model reads ranged {}: that value says nothing of the rest of the range. Ask at one value (--param NAME=V)",
                ranged.join(", ")
            )
        })
    }

    /// A load at moment `moment`, as a size: on a support, `radial-load`/`axial-load` (N, its share across
    /// and along its load frame's z; a guide's across x) and `speed`; on a joint's part (path or frame),
    /// `radial-load`/`axial-load` across and along the joint axis (0 where divided among supports), and
    /// `moment-x|y|z` (N*mm) about the instance's own axes.
    fn load(&self, about: &About, moment: usize, early: bool, claims: &Claims) -> Option<Fact> {
        let what = ["radial-load", "axial-load", "speed", "moment-x", "moment-y", "moment-z"].iter().position(|w| *w == about.what)?;
        let support = self.divided.iter().enumerate().find_map(|(d, division)| Some((d, division.supports.iter().position(|s| within(&about.on, s))?)));
        let joint = self.joints.iter().find(|(path, frames, _)| about.on == *path || on_frame(&about.on, path, frames));
        // An actuator's own speed is `AtMoment::ask`'s.
        if what == 2 {
            let path = match (support, joint) {
                (Some((d, _)), _) => &self.divided[d].path,
                (None, Some((path, ..))) if !self.actuators.iter().any(|(p, ..)| p == path) => path,
                _ => return None,
            };
            let j = self.joints.iter().position(|(p, ..)| p == path)?;
            let said = support.map(|(d, _)| format!("the speed of {path}, which it carries: (supports {path} {})", self.divided[d].supports.join(" ")));
            return self.joint_speed(about, j, moment, early, said);
        }
        match (support, joint, what) {
            (Some((d, k)), _, 3..) if !self.divided[d].guides[k] => return None,
            (None, None, 3..) => return None,
            (None, None, _) if about.on.starts_with(&format!("{}/", self.target)) => {
                let place = about.on.split(' ').next().unwrap_or(&about.on);
                let line = ink_dynamics::sits_on(&mut self.view.borrow_mut(), &self.target, place).map(|(joint, others)| {
                    let all: Vec<&str> = std::iter::once(place).chain(others.iter().map(String::as_str)).collect();
                    format!(
                        " It sits on the axis of {joint}: if it holds what turns there, the line is (supports {joint} {}), at the top level, or inside their assembly with its \
                         own instance names",
                        all.join(" ")
                    )
                });
                return Some(Fact {
                    about: about.clone(),
                    held: Some(Verdict::NotAvailable(Unavailable::NoSource)),
                    notes: vec![format!(
                        "nothing states it, and the model works out no load on {place}: it is on no joint (a part on a joint is held by that joint, and its load is the \
                         joint's reaction, with nothing more to write), and nothing says it holds what is on one. If it holds a body that turns or slides on another \
                         instance's joint (a bearing a shaft turns in), say so beside that joint: (supports JOINT {place} ...), JOINT the instance that turns or slides, \
                         never {place} itself; or state the load.{}",
                        line.unwrap_or_default()
                    )],
                    ..Fact::default()
                });
            }
            (None, None, _) => return None,
            _ => {}
        }
        let unit = if what >= 3 { "N*mm" } else { "N" };
        let fact = Fact { about: about.clone(), unit: unit.into(), from: format!("ink effort on {}", self.target), ..Fact::default() };
        let undecided = Verdict::NotSettled(Unsettled::Undecided);
        let (run, fact) = match self.run_weighted(fact) {
            Ok(ok) => ok,
            Err(open) => return Some(open),
        };
        let held = support.map(|(d, _)| &self.divided[d].path).or(joint.map(|(path, ..)| path));
        if let Some(said) = held.and_then(|p| run.model.reactions.iter().position(|r| r.path == *p)).and_then(|r| self.massless_under(run, r)) {
            return Some(open_fact(fact, Verdict::NotSettled(Unsettled::Lacks), format!("these moving bodies its reaction rests on have no mass: {said}")));
        }
        let (m, mut fact) = match self.moment_of(run, fact, moment, early)? {
            Ok(ok) => ok,
            Err(open) => return Some(open),
        };
        fact.notes.push(format!("at t = {}", m.t));
        fact.left_out.extend(unsettled_masses(run));
        if run.span.is_some() {
            fact.left_out.push("a reaction's peak between the moments read: they are chosen for the efforts".into());
        }
        (fact.strength, fact.covers) = (Some(Strength::Estimated), vec![("t".into(), Covers::One)]);
        // A guide carries nothing along its travel (x).
        let guide = support.is_some_and(|(d, k)| self.divided[d].guides[k]);
        let size = |share: &[f64]| match (guide, what) {
            (_, 3..) => share[what].abs(),
            (true, 0) => share[1].hypot(share[2]),
            (true, _) => 0.0,
            (false, 0) => share[0].hypot(share[1]),
            (false, _) => share[2].abs(),
        };
        // Band: the masses' proven bounds, spinning bodies read round (`shaken`), and rounding through the
        // couplings (two opposed 1e18 N loads on a gear erase its mesh's reaction).
        let within_band = |mut fact: Fact, load: f64, masses: f64, shaken: f64, rounding: f64| {
            fact.value = Some(load);
            let off = sum_up([masses, shaken, rounding].into_iter());
            // A NaN band is kept: Fact::range refuses it.
            if off != 0.0 {
                fact.band = Some(((-add_up(-load, off)).max(0.0), add_up(load, off)));
            }
            if masses > 0.0 {
                fact.notes.push(format!("within {} {unit} either way: what the masses it rests on can move it, each within its proven bounds", ceil3(masses)));
            }
            if shaken > 0.0 {
                fact.notes.push(format!(
                    "and within {} {unit} more either way: over the motion what spins is read round, at rest, and that is the most its departure from round moves this at any angle of its spin",
                    ceil3(shaken)
                ));
            }
            fact.notes.extend(rounding_note(rounding, unit));
            fact
        };
        if let Some((d, k)) = support {
            let division = &self.divided[d];
            let mut said = format!("(supports {} {})", division.path, division.supports.join(" "));
            // A support named in several divisions (two shafts in one pair of bearings) sums its shares.
            let extras: Vec<(usize, usize)> = self
                .divided
                .iter()
                .enumerate()
                .filter(|(d2, _)| *d2 != d)
                .filter_map(|(d2, division2)| Some((d2, division2.supports.iter().position(|s| within(&about.on, s))?)))
                .collect();
            let mut div_thrusts: Vec<(&ink_dynamics::Divided, usize, f64)> = Vec::new();
            let mut shares = self.division_shares(run, d, moment, m.t).map(|(shares, thrust)| {
                let kept = thrust.filter(|_| extras.is_empty() || division.locates[k]);
                if division.locates[k]
                    && let Some(t) = kept
                {
                    div_thrusts.push((division, k, t));
                }
                (shares, kept)
            });
            for &(d2, k2) in &extras {
                let division2 = &self.divided[d2];
                let also = self.division_shares(run, d2, moment, m.t);
                shares = match (shares, also) {
                    (Ok((mut shares, thrust)), Ok((also, thrust2))) => {
                        (0..6).for_each(|i| shares[k][i] += also[k2][i]);
                        let kept2 = thrust2.filter(|_| division2.locates[k2]);
                        if let Some(t) = kept2 {
                            div_thrusts.push((division2, k2, t));
                        }
                        let thrust = match (thrust, kept2) {
                            (a, None) => a,
                            (a, Some(b)) => Some(a.unwrap_or(0.0) + b),
                        };
                        Ok((shares, thrust))
                    }
                    (Err(why), _) | (_, Err(why)) => Err(why),
                };
                said = format!("{said} and (supports {} {})", division2.path, division2.supports.join(" "));
            }
            let params = self.view.borrow().ctx.params.clone();
            let unbounded = |n: usize| [(vec![[f64::INFINITY; 6]; n], f64::INFINITY), (vec![[f64::INFINITY; 6]; n], f64::INFINITY)];
            let [(mut rounded, mut thrust_rounding), (mut spun, mut thrust_spun)] = division.share_bounds(run, m.t, &params).unwrap_or_else(|| unbounded(k + 1));
            if !division.locates[k] {
                (thrust_rounding, thrust_spun) = (0.0, 0.0);
            }
            for &(d2, k2) in &extras {
                let division2 = &self.divided[d2];
                let [(also, t2), (spun2, ts2)] = division2.share_bounds(run, m.t, &params).unwrap_or_else(|| unbounded(k2 + 1));
                rounded[k] = std::array::from_fn(|i| add_up(rounded[k][i], also[k2][i]));
                spun[k] = std::array::from_fn(|i| add_up(spun[k][i], spun2[k2][i]));
                if division2.locates[k2] {
                    thrust_rounding = add_up(thrust_rounding, t2);
                    thrust_spun = add_up(thrust_spun, ts2);
                }
            }
            let sized = |b: [f64; 6]| match (guide, what) {
                (_, 3..) => b[what],
                (true, 0) => up(b[1].hypot(b[2])),
                (true, _) => 0.0,
                (false, 0) => up(b[0].hypot(b[1])),
                (false, _) => b[2],
            };
            let (share_rounding, share_spun) = (sized(rounded[k]), sized(spun[k]));
            let locates = division.locates[k] || extras.iter().any(|&(d2, k2)| self.divided[d2].locates[k2]);
            let mut moves: Vec<(Vec<[f64; 6]>, f64)> = division.share_moves(run, m.t, &params).into_iter().map(|(d, t)| (d, if division.locates[k] { t } else { 0.0 })).collect();
            for &(d2, k2) in &extras {
                let division2 = &self.divided[d2];
                moves.extend(division2.share_moves(run, m.t, &params).into_iter().map(|(d, t)| {
                    let mut only = vec![[0.0; 6]; d.len().max(k + 1)];
                    only[k] = d[k2];
                    (only, if division2.locates[k2] { t } else { 0.0 })
                }));
            }
            return match shares {
                Ok((shares, thrust)) => {
                    let masses: f64 =
                        moves.iter().filter_map(|(d, _)| d.get(k)).map(|d| (size(&std::array::from_fn::<f64, 6, _>(|i| shares[k][i] + d[i])) - size(&shares[k])).abs()).sum();
                    let thrust_masses = sum_up(moves.iter().map(|(_, t)| t.abs()));
                    fact.notes.push(match !extras.is_empty() {
                        true => format!("the sum of its shares of what it is named as holding, by statics: {said}"),
                        false => format!("its share of what {} carries, by statics: {said}", division.path),
                    });
                    // A thrust too small to tell from rounding may all be this locating bearing's.
                    let unread = what == 1 && thrust.is_some() && locates;
                    let (unread, unspun, unmassed, tiny) = if unread { (thrust_rounding, thrust_spun, thrust_masses, thrust.map_or(0.0, f64::abs)) } else { (0.0, 0.0, 0.0, 0.0) };
                    match thrust.filter(|total| what == 1 && *total > 1e-9 * (1.0 + size(&shares[k]))) {
                        None => {
                            let mut fact =
                                within_band(fact, size(&shares[k]), add_up(masses, unmassed), add_up(share_spun, unspun), sum_up([share_rounding, unread, tiny].into_iter()));
                            if tiny != 0.0 {
                                fact.notes.push(format!(
                                    "and up to {} {unit} more: the thrust the bearings that can locate the shaft carry between them, too small to tell from rounding, all of which this one may carry",
                                    ceil3(tiny)
                                ));
                            }
                            Some(fact)
                        }
                        Some(_) if !locates => Some(within_band(fact, 0.0, 0.0, 0.0, 0.0)),
                        Some(total) => {
                            // Statics splits thrust among locating bearings arbitrarily: this one carries the total
                            // less what the others are stated to carry.
                            let mut locating: Vec<&str> = Vec::new();
                            for &(dv, _, _) in &div_thrusts {
                                for (s, _) in dv.supports.iter().zip(&dv.locates).filter(|(_, l)| **l) {
                                    if !locating.contains(&s.as_str()) {
                                        locating.push(s);
                                    }
                                }
                            }
                            // A stated thrust covers every shaft its support holds, so another bearing's statement lowers
                            // the upper bound only if it locates no other shaft; a sole locating support carries it all.
                            let must_carry: f64 =
                                div_thrusts.iter().filter(|&&(dv, _, _)| dv.supports.iter().zip(&dv.locates).all(|(s, l)| !*l || within(&about.on, s))).map(|&(_, _, t)| t).sum();
                            let (mut least, mut most) = (total, total);
                            match div_thrusts.as_slice() {
                                &[(dv, k_dv, _)] => {
                                    for (other, _) in dv.supports.iter().zip(&dv.locates).filter(|(s, l)| **l && !within(&about.on, s)) {
                                        let on = about.on.replacen(dv.supports[k_dv].as_str(), other, 1);
                                        let other_elsewhere = self
                                            .divided
                                            .iter()
                                            .any(|d2| !std::ptr::eq(d2, dv) && d2.supports.iter().zip(&d2.locates).any(|(s, l)| *l && (within(other, s) || within(s, other))));
                                        let said: Vec<f64> =
                                            claims.stated(&About { what: about.what.clone(), on }).iter().filter(|f| f.unit == "N").filter_map(|f| f.value).map(f64::abs).collect();
                                        match said.as_slice() {
                                            [] => least = must_carry,
                                            said => {
                                                least -= said.iter().copied().fold(0.0, f64::max);
                                                if !other_elsewhere {
                                                    most -= said.iter().copied().fold(f64::INFINITY, f64::min);
                                                }
                                            }
                                        }
                                    }
                                }
                                _ => {
                                    if locating.iter().any(|s| !within(&about.on, s)) {
                                        least = must_carry;
                                    }
                                }
                            }
                            let (least, most) = (least.max(must_carry).max(0.0), most.max(must_carry).max(0.0));
                            // Weighed against a statement of this one's own, only the least it must carry is the model's.
                            let most = if claims.weighing() { least } else { most };
                            fact.value = Some(most);
                            let off = sum_up([thrust_masses, thrust_spun, thrust_rounding].into_iter());
                            fact.band = (least < most || off != 0.0).then_some(((-add_up(-least, off)).max(0.0), add_up(most, off)));
                            fact.notes.extend(rounding_note(thrust_rounding, unit));
                            fact.notes.push(format!(
                                "the bearings that can locate the shaft ({}) carry {} N along it between them, and statics does not say which: the design does, by \
                                 stating each one's ((fact axial-load ...): the whole of it on the one that locates the shaft, 0N on one free to float)",
                                locating.join(", "),
                                round3(total)
                            ));
                            Some(fact)
                        }
                    }
                }
                Err(why) => Some(open_fact(Fact { covers: vec![], left_out: vec![], ..fact }, undecided, format!("refused at t {}: {why}", m.t))),
            };
        }
        let (path, _, axis) = joint?;
        let axis = *axis;
        if let Some(division) = self.divided.iter().find(|d| d.path == *path) {
            fact.value = Some(0.0);
            fact.notes.push(format!("what {path} carries is held by its supports, which the design names: (supports {path} {})", division.supports.join(" ")));
            return Some(fact);
        }
        let index = run.model.reactions.iter().position(|r| r.path == *path)?;
        if run.model.coupled(index) {
            fact.notes.push(format!("with what the couplings on what {path} carries pull with (a belt, a mesh, a screw): the joint holds that too"));
        }
        let reaction =
            self.reactions.borrow_mut().entry((path.clone(), moment)).or_insert_with(|| ink_dynamics::reaction(run, path, m.t).expect("its reaction is in the run")).clone();
        let moves = ink_dynamics::reaction_moves(run, path, m.t, None);
        let (rounding_f, rounding_m) = ink_dynamics::reaction_rounding(run, path, m.t, None);
        let (shaken_f, shaken_m) = ink_dynamics::reaction_bound(run, path, m.t);
        match reaction {
            Ok((_, moment)) if what >= 3 => {
                let axis = ["x", "y", "z"][what - 3];
                fact.notes.push(format!("the model's reaction at {path}, its moment about {path}'s own {axis}: (reaction {path})"));
                let masses = moves.iter().map(|(_, dm)| dm[what - 3].abs()).sum();
                Some(within_band(fact, moment[what - 3].abs(), masses, shaken_m, rounding_m))
            }
            Ok((force, moment)) => {
                let (along, across_f) = (force[axis].abs(), across(force, axis));
                fact.notes.push(format!("the model's reaction at {path}, {} its axis: (reaction {path})", if what == 0 { "across" } else { "along" }));
                let masses: f64 = moves
                    .iter()
                    .map(|(df, _)| match what {
                        0 => (across(std::array::from_fn(|k| force[k] + df[k]), axis) - across_f).abs(),
                        _ => df[axis].abs(),
                    })
                    .sum();
                let mut fact = within_band(fact, if what == 0 { across_f } else { along }, masses, shaken_f, rounding_f);
                let tilt = across(moment, axis);
                if what == 0 && tilt > 1e-6 * (1.0 + across_f) {
                    fact.left_out.push("the moment across its axis: where along the shaft the load acts is not held against the rating's point".into());
                    fact.notes.push(format!("the moment across its axis there is {} N*mm about the joint's frame", round3(tilt)));
                }
                Some(fact)
            }
            Err(why) => Some(open_fact(Fact { covers: vec![], left_out: vec![], ..fact }, undecided, format!("refused at t {}: {why}", m.t))),
        }
    }

    /// `tension` (N) on a coupling's part at moment `moment`: the tightest of its couplings' lines.
    fn tension(&self, about: &About, moment: usize, early: bool) -> Option<Fact> {
        if about.what != "tension" || !self.ends.iter().any(|end| within(&about.on, end)) {
            return None;
        }
        let fact = Fact { about: about.clone(), unit: "N".into(), from: format!("ink effort on {}", self.target), ..Fact::default() };
        let (run, fact) = match self.run_weighted(fact) {
            Ok(ok) => ok,
            Err(open) => return Some(open),
        };
        let (m, mut fact) = match self.moment_of(run, fact, moment, early)? {
            Ok(ok) => ok,
            Err(open) => return Some(open),
        };
        match run.model.pull(&about.on, m)? {
            Err(why) if why.contains("have no mass") => Some(open_fact(fact, Verdict::NotSettled(Unsettled::Lacks), why)),
            Err(why) => Some(open_fact(fact, Verdict::NotSettled(Unsettled::Undecided), format!("refused at t {}: {why}", m.t))),
            Ok((tension, coupling)) => {
                (fact.value, fact.strength, fact.covers) = (Some(tension), Some(Strength::Estimated), vec![("t".into(), Covers::One)]);
                fact.notes.push(format!("at t = {}", m.t));
                fact.notes.push(format!("the tightest line of {coupling}, as the model's balances give it: (tension ...)"));
                // A line read slack may be the tightest within its band.
                let (least, most) = run.model.pull_band(&about.on, m, run.span);
                if least < tension || most > tension {
                    fact.band = Some((least.min(tension), most.max(tension)));
                    fact.notes.push(format!(
                        "between {} and {} N: the largest any of its lines' may be, each within what the masses it rests on can move it, each within its \
                         proven bounds, within its rounding (the solve's, and what each balance's rounding moves it by), and within what a spinning part read \
                         round may move it at any angle of its spin",
                        floor3(least.min(tension)),
                        ceil3(most.max(tension))
                    ));
                }
                fact.left_out.extend(unsettled_masses(run));
                if !run.model.unseparated.is_empty() {
                    fact.left_out.push(format!("what these exert, moving with its joints through nothing declared: {}", run.model.unseparated.join(", ")));
                }
                if run.span.is_some() {
                    fact.left_out.push("a tension's peak between the moments read: they are chosen for the efforts".into());
                }
                Some(fact)
            }
        }
    }

    /// `speed` of non-actuator joint `j` at moment `moment`, from its drive as written. `said`: whose speed,
    /// where asked of a support.
    fn joint_speed(&self, about: &About, j: usize, moment: usize, early: bool, said: Option<String>) -> Option<Fact> {
        let (rate, turn) = self.moved[j];
        let path = &self.joints[j].0;
        let mut fact = Fact { about: about.clone(), unit: if turn { "deg/s" } else { "mm/s" }.into(), from: format!("the written motion of {}", self.target), ..Fact::default() };
        let undecided = Verdict::NotSettled(Unsettled::Undecided);
        let Some(rate) = rate else {
            return Some(open_fact(fact, undecided, format!("the speed of {path} is not a formula of t alone: its drive reads a value solved or simulated at a run")));
        };
        let times: Vec<f64> = match self.run.get() {
            Some(Ok(run)) => {
                if let Some(why) = self.other_moment(run, moment).filter(|_| early) {
                    return Some(open_fact(fact, undecided, why));
                }
                run.at.iter().map(|(_, m)| m.t).collect()
            }
            _ => match self.kin() {
                Some(kin) => kin.t.clone(),
                None => self.run().as_ref().ok()?.at.iter().map(|(_, m)| m.t).collect(),
            },
        };
        let view = &*self.view.borrow();
        if !view.ctx.p_spans.is_empty() {
            return None;
        }
        let at = |i: usize| times.get(i).map(|&t| view.doc.scalar(rate, &ink_dynamics::Ctx { t, ..view.ctx.clone() }));
        let speed = at(moment).filter(|x| x.is_finite())?;
        (fact.value, fact.strength, fact.covers) = (Some(speed), Some(Strength::Estimated), vec![("t".into(), Covers::One)]);
        fact.notes.push(format!("at t = {}", times[moment]));
        fact.notes.push(said.unwrap_or_else(|| format!("the rate of {path}'s drive as written")));
        let near = [moment.checked_sub(1), Some(moment + 1)].into_iter().flatten().filter_map(at);
        speed_band(&mut fact, speed, near);
        Some(fact)
    }
}

impl Tool for Effort<'_> {
    fn measures(&self) -> Option<ink_claims::Worse> {
        Some(ink_claims::Worse::More)
    }

    fn ask(&self, about: &About, _: &mut Claims) -> Option<Fact> {
        let (path, effort, unit, rate_unit) = self.asked(&about.on, false)?;
        let speed = about.what == format!("speed-at-peak-{effort}");
        if !speed && about.what != format!("peak-{effort}") {
            return None;
        }
        let (run, k, mut fact) = match self.begun(about, path, if speed { rate_unit } else { unit }, true) {
            Ok(begun) => begun,
            Err(open) => return Some(open),
        };
        if let Some((t, why)) = run.at.iter().find_map(|(_, m)| Some((m.t, run.model.refusal_lossless(k, m)?))) {
            return Some(open_fact(fact, Verdict::NotSettled(Unsettled::Undecided), format!("refused at t {t}: {why}")));
        }
        let m = &run.at.iter().max_by(|x, y| x.1.effort[k].abs().total_cmp(&y.1.effort[k].abs())).expect("a run reads a moment").1;
        let (peak, rate) = (m.effort[k], m.rate[k]);
        fact.covers = vec![("t".into(), if run.span.is_some() { Covers::These(run.at.len()) } else { Covers::One })];
        fact.notes.push(format!("the peak is {peak} at t {}, moving at {rate}, in the solver's units", m.t));
        if speed {
            fact.value = Some(rate.abs());
        } else {
            fact.value = Some(peak.abs());
            let off = run.at.iter().map(|(_, m)| run.model.effort_band(k, m)).fold(0.0, f64::max);
            let between = if run.span.is_some() { OFF_LINE * peak.abs() } else { 0.0 };
            fact.band = (off > 0.0 || between > 0.0).then(|| ((peak.abs() - off).max(0.0), peak.abs() + off + between));
            fact.notes.extend((between > 0.0).then(between_note));
        }
        Some(fact)
    }
}

fn between_note() -> String {
    format!("between the moments read nothing is bounded: they are chosen so that a peak is read at most {}% low, which its band's upper end allows", 100.0 * OFF_LINE)
}

impl Tool for AtMoment<'_> {
    fn measures(&self) -> Option<ink_claims::Worse> {
        Some(ink_claims::Worse::More)
    }

    fn ask(&self, about: &About, claims: &mut Claims) -> Option<Fact> {
        if let Some(load) = self.effort.load(about, self.moment, self.early, claims) {
            return Some(load);
        }
        if let Some(tension) = self.effort.tension(about, self.moment, self.early) {
            return Some(tension);
        }
        let (path, effort, unit, rate_unit) = self.effort.asked(&about.on, true)?;
        let speed = about.what == "speed";
        if !speed && about.what != effort {
            return None;
        }
        if speed
            && let Some(k) = self.effort.actuators.iter().position(|(p, ..)| p == path)
            && let Some(fact) = self.effort.kin_speed(about, k, self.moment, rate_unit)
        {
            return Some(fact);
        }
        // On a frame off the joint's axis the effort is the reaction's component about (along) that frame's z.
        let across = (!speed).then(|| about.on.strip_prefix(path).and_then(|rest| rest.strip_prefix(' '))).flatten().and_then(|name| {
            let axis = self.effort.joints.iter().find(|(p, ..)| p == path)?.2;
            let local = self.effort.placed.get(&(path.to_string(), name.to_string()));
            let along = local.is_some_and(|l| l[3 * axis + 2] >= 1.0 - 1e-12 && (0..3).all(|k| k == axis || l[9 + k].abs() <= 1e-12 * (1.0 + l[9 + axis].abs())));
            (!along).then(|| (name.to_string(), local.copied()))
        });
        let (run, k, mut fact) = match self.effort.begun(about, path, if speed { rate_unit } else { unit }, !speed) {
            Ok(begun) => begun,
            Err(open) => return Some(open),
        };
        let undecided = Verdict::NotSettled(Unsettled::Undecided);
        if let Some((name, None)) = &across {
            return Some(open_fact(
                fact,
                Verdict::NotAvailable(Unavailable::Outside),
                format!("its frame {name} is not placed on its part by numbers alone, so the moment about it is not read"),
            ));
        }
        if let Some(why) = self.effort.other_moment(run, self.moment).filter(|_| self.early) {
            return Some(open_fact(fact, undecided, why));
        }
        let m = &run.at.get(self.moment)?.1;
        if let Some((name, Some(local))) = across {
            let turn = effort == "torque";
            match ink_dynamics::reaction_in(run, path, m.t, &local)? {
                Err(why) => return Some(open_fact(fact, undecided, format!("refused at t {}: {why}", m.t))),
                Ok((force, moment)) => {
                    let x = if turn { moment[2] } else { force[2] };
                    let masses: f64 = ink_dynamics::reaction_moves(run, path, m.t, Some(&local)).iter().map(|(df, dm)| if turn { dm[2] } else { df[2] }.abs()).sum();
                    let (bf, bm) = ink_dynamics::reaction_band(run, path, m.t, Some(&local));
                    let off = add_up(masses, if turn { bm } else { bf });
                    fact.value = Some(x);
                    fact.band = Some((-add_up(-x, off), add_up(x, off)));
                    fact.covers = vec![("t".into(), Covers::One)];
                    fact.notes.insert(0, format!("at t = {}", m.t));
                    fact.notes.push(format!(
                        "the {} about its frame {name}'s z of the model's reaction at {path}, there: (reaction {path} (frame-of {path} {name})), within {} {} either way, what the masses it rests on can move it, each within its proven bounds",
                        if turn { "moment" } else { "force along" },
                        ceil3(masses),
                        if turn { "N*mm" } else { "N" }
                    ));
                    let (rf, rm) = ink_dynamics::reaction_rounding(run, path, m.t, Some(&local));
                    fact.notes.extend(rounding_note(if turn { rm } else { rf }, if turn { "N*mm" } else { "N" }));
                    let spun = if turn { bm - rm } else { bf - rf };
                    if round3(spun) > 0.0 {
                        fact.notes.push(format!(
                            "and within {} {} more either way: over the motion what spins is read round, at rest, and that is the most its departure from round moves this at any angle of its spin",
                            ceil3(spun),
                            if turn { "N*mm" } else { "N" }
                        ));
                    }
                    if run.span.is_some() {
                        fact.left_out.push("a reaction's peak between the moments read: they are chosen for the efforts".into());
                    }
                }
            }
            return Some(fact);
        }
        fact.notes.insert(0, format!("at t = {}", m.t));
        if let Some(why) = if speed { m.unsolved.clone() } else { run.model.refusal_lossless(k, m) } {
            return Some(open_fact(fact, undecided, format!("refused at t {}: {why}", m.t)));
        }
        fact.covers = vec![("t".into(), Covers::One)];
        if speed {
            fact.value = Some(m.rate[k]);
            let near = [self.moment.checked_sub(1), Some(self.moment + 1)]
                .into_iter()
                .flatten()
                .filter_map(|i| run.at.get(i))
                .filter(|(_, m)| m.unsolved.is_none())
                .map(|(_, m)| m.rate[k]);
            speed_band(&mut fact, m.rate[k], near);
            return Some(fact);
        }
        let x = m.effort[k];
        fact.value = Some(x);
        let off = run.model.effort_band(k, m);
        let peak = self.effort.peak(run, k);
        let between = if run.span.is_some() { OFF_LINE * peak } else { 0.0 };
        if off > 0.0 || between > 0.0 {
            fact.band = Some((x - off - if x < 0.0 { between } else { 0.0 }, x + off + if x >= 0.0 { between } else { 0.0 }));
            fact.notes.extend((between > 0.0).then(between_note));
        }
        Some(fact)
    }
}

fn round3(x: f64) -> f64 {
    (x * 1e3).round() / 1e3
}

fn ceil3(x: f64) -> f64 {
    (x * 1e3).ceil() / 1e3
}

/// Next float up; 0 stays 0.
fn up(x: f64) -> f64 {
    if x == 0.0 { 0.0 } else { x.next_up() }
}

fn floor3(x: f64) -> f64 {
    (x * 1e3).floor() / 1e3
}

fn rounding_note(rounding: f64, unit: &str) -> Option<String> {
    (round3(rounding) > 0.0).then(|| {
        format!(
            "and within {} {unit} more either way: its rounding, of the sums it is read from and of what each balance's rounding moves it by through the couplings",
            ceil3(rounding)
        )
    })
}

fn norm3(v: [f64; 3]) -> f64 {
    v.iter().map(|x| x * x).sum::<f64>().sqrt()
}

fn add3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    std::array::from_fn(|i| a[i] + b[i])
}

fn sub3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    std::array::from_fn(|i| a[i] - b[i])
}

fn across(v: [f64; 3], axis: usize) -> f64 {
    (0..3).filter(|&k| k != axis).map(|k| v[k]).fold(0.0, f64::hypot)
}

fn within(on: &str, path: &str) -> bool {
    on == path || on.strip_prefix(path).is_some_and(|rest| rest.starts_with(['/', ' ']))
}

fn on_frame(on: &str, path: &str, frames: &[String]) -> bool {
    on.strip_prefix(path).and_then(|rest| rest.strip_prefix(' ')).is_some_and(|frame| frames.iter().any(|f| f == frame))
}

fn open_fact(mut fact: Fact, why: Verdict, note: String) -> Fact {
    (fact.held, fact.strength, fact.notes) = (Some(why), None, vec![note]);
    fact
}

fn speed_band(fact: &mut Fact, speed: f64, near: impl Iterator<Item = f64>) {
    let (low, high) = near.fold((speed, speed), |(low, high), r| (low.min(r), high.max(r)));
    if low < high {
        fact.band = Some((low, high));
        fact.notes.push("its band reaches to its speed at the moments before and after".into());
    }
}

fn unsettled_masses(run: &Read) -> impl Iterator<Item = String> + '_ {
    run.model.unsettled.iter().chain(&run.model.unsettled_carried).map(|m| format!("a mass that did not settle: {m}"))
}
