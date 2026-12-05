use crate::{self as dynamics, Model, Moment};
use ink_lang::InkError;
use ink_lang::command::{Args, Command, Opt, bounds, n, t_span};
use ink_lang::view::ModelView;
use serde_json::{Value as J, json};

pub(crate) static COMMANDS: [Command; 1] = [Command {
    name: "effort",
    options: &[Opt::reads("target"), Opt::reads("t-span"), Opt::reads("least-time"), Opt::reads("modes")],
    help: "The effort each actuator (a joint with effort-limits) supplies along the written motion, by inverse
                dynamics, at --t or over --t-span (default the file's): effort, rate, limits, margin and reflected
                inertia (over a span: peak, RMS, least margin); the effort along each coordinate (an argument the
                target's instances pass that a joint's drive reads); what no actuator supplies (unpowered).
                Needs (gravity gx gy gz). An estimate. [--target ASSEMBLY] (default root)
                [--modes] (natural frequencies at the pose at --t, from stated stiffness; needs no gravity)
                example: ink effort examples/arm.ink",
    tool: r#"The effort each actuator (a joint with effort-limits) supplies along the written motion, by inverse dynamics, at t or over a span: effort, rate, limits, margin, reflected inertia (over a span: peak, RMS, least margin), effort along each coordinate, what no actuator supplies (unpowered). A rate needs nothing more; an effort needs (gravity gx gy gz) and its bodies' masses, else `lacks` says why. modes: the natural frequencies at t's pose, lowest first, each with the joints moving in it, from stated stiffness (a belt's EA, a stepper's holding stiffness). An estimate. {"target": "root", "t-span": "0:2"} or {"modes": true, "t": 0}"#,
    run: ink_lang::command::Run::Model(cmd_effort),
}];

fn cmd_effort(s: &mut ModelView, a: &Args) -> Result<J, InkError> {
    if a.get("least-time").is_some() {
        return Err(InkError::msg(
            "--least-time is not in this release of ink: the least time to run a path within its actuators' limits is held back until it is ready to rely on",
        ));
    }
    let target = a.get("target").unwrap_or("root");
    let reload = s.doc.reloader().ok_or_else(|| InkError::msg("ink effort needs the file's source"))?;
    if a.flag("modes")? {
        return modes(s, &reload, target);
    }
    let gravity = dynamics::gravity(&s.doc);
    let span = t_span(a)?.or(s.doc.t_span.filter(|_| a.get("t").is_none()));
    let Read { model, steps, at, gaps, method, weightless, .. } = read_kinematic(s, target, span)?;
    let mut out = json!({"target": target, "gravity": gravity.map(|g| g.map(n))});
    let moments = at.clone();
    let (mut actuators, mut coordinates, mut unpowered, mut reactions, mut couplings) = match (span, steps) {
        (Some(span), Some(mut steps)) => {
            steps.loose.extend(gaps.into_iter().flatten());
            steps.loose.sort_by(|a, b| a.0.total_cmp(&b.0));
            let spans = |v: &[(f64, f64)]| J::Array(joined(v).into_iter().map(|(a, b)| bounds(a, b)).collect());
            let middles = at.iter().filter(|(width, _)| *width > 0.0).count();
            out["motion"] = json!({"span": bounds(span.0, span.1), "steps": middles, "basis": steps.basis, "unchecked": spans(&steps.unchecked),
                "loose": spans(&steps.loose), "partial": !(steps.unchecked.is_empty() && steps.loose.is_empty())});
            over_span(&model, span, &at)
        }
        _ => {
            let m = &at[0].1;
            out["t"] = n(m.t);
            at_moment(&model, m)
        }
    };
    withhold(&model, weightless, &moments, [&mut actuators, &mut coordinates, &mut unpowered, &mut reactions, &mut couplings]);
    if !model.massless.is_empty() {
        out["without_mass"] = json!(model.massless.iter().map(|(label, ..)| label).collect::<Vec<_>>());
    }
    out["actuators"] = J::Array(actuators);
    out["coordinates"] = J::Array(coordinates);
    out["reactions"] = J::Array(reactions);
    if !couplings.is_empty() {
        out["couplings"] = J::Array(couplings);
    }
    if !unpowered.is_empty() {
        out["unpowered"] = J::Array(unpowered);
    }
    out["driven_by_nothing"] = json!(model.driven_by_nothing);
    out["carried"] = J::Array(model.carried.iter().map(|(t, m)| json!({"target": t, "mass": n(*m)})).collect());
    out["deforming"] = J::Array(model.deforming.iter().map(|(t, m)| json!({"target": t, "mass": m.map(n)})).collect());
    out["method"] = json!(method);
    out["accuracy"] = J::Null;
    let simulation = dynamics::simulation(&s.doc);
    let sprung = dynamics::with_springs(simulation.clone()).and_then(Result::ok);
    supplied(&mut out["actuators"], &model, sprung.as_deref(), span.ok_or(s.ctx.t));
    if !model.simulated.is_empty() || simulation.is_some() {
        let names: Vec<&str> = model.simulated.iter().map(|&(k, _)| model.coords[k].name.as_str()).collect();
        out["simulated"] = json!({"coordinates": names});
        match simulation {
            Some(Ok(sim)) => {
                let r = sim.stepped();
                let stopped = r.stopped.as_ref().map_or(J::Null, |(t, why)| json!({"t": n(*t), "why": why}));
                for (key, v) in [("end", n(r.end)), ("stopped", stopped), ("steps", json!(r.steps)), ("rejected", json!(r.rejected)), ("evaluations", json!(r.evaluations))] {
                    out["simulated"][key] = v;
                }
                out["simulated"]["method"] = json!(sim.note());
                out["simulated"]["accuracy"] = J::Null;
                let r = sim.springs();
                if !r.joints.is_empty() || !r.held.is_empty() {
                    out["simulated"]["springs"] = springs(&r);
                }
            }
            Some(Err(why)) => out["simulated"]["refused"] = json!(why),
            None => {}
        }
    }
    let res = if model.measured > 0 { json!([n(model.res.0), n(model.res.1)]) } else { J::Null };
    out["masses"] = json!({"bodies": model.measured, "published": model.published, "spin_inertia": model.spin_inertia, "res": res, "unsettled": model.unsettled.iter().chain(&model.unsettled_carried).collect::<Vec<_>>()});
    Ok(out)
}

fn withhold(model: &Model, weightless: bool, at: &[(f64, std::sync::Arc<Moment>)], rows: [&mut Vec<J>; 5]) {
    let why = |without: Vec<&str>| match (weightless, without.is_empty()) {
        (true, _) => Some(dynamics::no_gravity().message),
        (false, false) => Some(format!("these moving bodies it rests on have no mass: {}", model.massless_said(&without))),
        (false, true) => None,
    };
    let [actuators, coordinates, unpowered, reactions, couplings] = rows;
    let strip = |j: &mut J, keep: &[&str], why: String| {
        let kept: serde_json::Map<String, J> = j.as_object().into_iter().flatten().filter(|(k, _)| keep.contains(&k.as_str())).map(|(k, v)| (k.clone(), v.clone())).collect();
        *j = J::Object(kept);
        j["lacks"] = json!(why);
    };
    for (k, j) in actuators.iter_mut().enumerate() {
        let Some(why) = why(model.blocked(k)) else { continue };
        strip(j, &["path", "rate"], why);
        if at.len() > 1
            && let Some((_, m)) = peak(at.iter(), |x| x.1.rate[k].abs())
        {
            j["peak"] = json!({"rate": n(m.rate[k]), "t": n(m.t)});
        }
    }
    let blocked: Vec<Option<String>> = (0..model.coords.len()).map(|k| why(model.blocks_coord(k))).collect();
    for (k, j) in coordinates.iter_mut().enumerate() {
        let Some(why) = blocked[k].clone() else { continue };
        strip(j, &["name", "value", "rate", "acceleration"], why);
    }
    unpowered.retain(|j| !model.coords.iter().zip(&blocked).any(|(c, why)| why.is_some() && j["coordinate"] == json!(c.name)));
    for (r, j) in reactions.iter_mut().enumerate() {
        let Some(why) = why(model.blocks_reaction(r)) else { continue };
        strip(j, &["path"], why);
    }
    for (c, j) in couplings.iter_mut().enumerate() {
        let Some(why) = why(model.blocks_coupling(c)) else { continue };
        strip(j, &["relation"], why);
    }
}

pub struct Read {
    pub model: Model,
    pub span: Option<(f64, f64)>,
    pub steps: Option<ink_lang::Steps>,
    pub at: Vec<(f64, std::sync::Arc<Moment>)>,
    pub gaps: Vec<Vec<(f64, f64)>>,
    pub sprung: Vec<Result<bool, String>>,
    pub weightless: bool,
    pub method: &'static str,
}

pub fn read(s: &mut ModelView, target: &str, span: Option<(f64, f64)>) -> Result<Read, InkError> {
    read_as(s, target, span, false)
}

pub fn read_kinematic(s: &mut ModelView, target: &str, span: Option<(f64, f64)>) -> Result<Read, InkError> {
    read_as(s, target, span, true)
}

fn read_as(s: &mut ModelView, target: &str, span: Option<(f64, f64)>, kinematic: bool) -> Result<Read, InkError> {
    let reload = s.doc.reloader().ok_or_else(|| InkError::msg("ink effort needs the file's source"))?;
    let declared = dynamics::gravity(&s.doc);
    let gravity = match (declared, kinematic) {
        (Some(g), _) => g,
        (None, true) => [0.0; 3],
        (None, false) => return Err(dynamics::no_gravity()),
    };
    let held: Vec<(String, Vec<String>)> = dynamics::divided(&s.doc).into_iter().map(|d| (d.path, d.supports)).collect();
    dynamics::supports_near(s, target, &held)?;
    let paths = dynamics::joints(&mut s.doc, target)?;
    let model = if kinematic {
        dynamics::build_kinematic(&reload, target, gravity, span.map_or(s.ctx.t, |s| s.0), &paths)?
    } else {
        dynamics::build(&reload, target, gravity, span.map_or(s.ctx.t, |s| s.0), &paths, false)?
    };
    let (steps, at, gaps) = match span {
        None => {
            let m = model.at(s.ctx.t);
            if let Some(why) = &m.unsolved {
                return Err(InkError::msg(why.clone()));
            }
            (None, vec![(0.0, m)], Vec::new())
        }
        Some(span) => {
            let steps = model.steps(span);
            let gaps: Vec<Vec<(f64, f64)>> = (0..model.actuators.len()).map(|a| model.rating_gaps(a, span, &steps, 0.0)).collect();
            let skipped = |w: &[f64]| steps.unchecked.contains(&(w[0], w[1]));
            let middles = steps.ends.windows(2).filter(|w| !skipped(w)).map(|w| (w[1] - w[0], ink_core::eval::span_mid((w[0], w[1]))));
            let ends = |t: f64| (!steps.unchecked.contains(&(t, t))).then_some((0.0, t));
            let at = ends(span.0).into_iter().chain(middles).chain(ends(span.1)).map(|(w, t)| (w, model.over(span, t))).collect();
            (Some(steps), at, gaps)
        }
    };
    let sprung = dynamics::with_springs(dynamics::simulation(&s.doc)).and_then(Result::ok);
    let sprung = (0..model.actuators.len())
        .map(|a| match &sprung {
            None => Ok(false),
            Some(sim) => dynamics::Sprung::of(sim, model.commanded(a), &model.actuators[a].path).map(|s| matches!(s, dynamics::Sprung::Spring { .. })),
        })
        .collect();
    Ok(Read { model, span, steps, at, gaps, sprung, weightless: declared.is_none(), method: if span.is_some() { EFFORT_SPAN } else { EFFORT_MOMENT } })
}

const EFFORT_MOMENT: &str = "inverse dynamics of the rigid mechanism at moment t, from the written motion's position, speed and acceleration there \
    and the masses measured (masses): an estimate";
const EFFORT_SPAN: &str = "inverse dynamics of the rigid mechanism at the span's ends and the middle of each step (motion.basis): each peak, margin \
    and RMS is of those moments, an estimate between them; a `bound` is how far bodies read round may move it, at any angle of their spins";
const MODES: &str = "the mechanism linearised about its pose at t: its generalized inertia there on the stiffnesses stated (springs), each \
    joint they hold given a coordinate of its own (released), the rest rigid; gravity's and tensions' stiffness, damping and belts' mass are \
    left out; the bodies' masses, centres and inertias read as measured, exactly (no band for what their measures are known to): an \
    estimate";

const SPRING: &str = "its spring's force against its following error in the file's simulation (simulated.method), as its claims read it, its \
    limits at the commanded speed; over a span at the efforts' steps and where the spring's force turns back (`loose` where a limit may jump \
    across it inside a step), the RMS by Gauss-Legendre over the simulation's steps; `band` its stiffness times the following error's band at \
    the span's end and the masses' band: at a moment, the masses' there and, inside a step across a switch, that step's band too; over a span, \
    the masses' largest and the widest switch the span meets (a pulse shorter than 1e-9 of the span can still fall between stages); measured \
    (band_kind), not a bound: an estimate";

fn springs(r: &dynamics::simulate::Springs) -> J {
    let joints: Vec<J> = r
        .joints
        .iter()
        .map(|f| {
            let ringing = f.ringing.as_ref().map_or(J::Null, |g| json!({"from": n(g.from), "amplitude": n(g.amplitude), "frequency": g.frequency.map(n), "share": g.share.map(n)}));
            json!({"joint": f.path, "peak": n(f.peak), "at": n(f.at), "end": n(f.end), "ringing": ringing, "effort": f.effort.map(n)})
        })
        .collect();
    let spans: Vec<J> = r
        .spans
        .iter()
        .map(|sp| json!({"line": sp.name, "site": sp.site, "least": n(sp.least.1), "least_at": n(sp.least.0), "most": n(sp.most.1), "most_at": n(sp.most.0)}))
        .collect();
    json!({"joints": joints, "held": r.held, "spans": spans, "still": r.still.map(n)})
}

fn supplied(actuators: &mut J, model: &Model, sim: Option<&dynamics::simulate::Simulation>, at: Result<(f64, f64), f64>) {
    let Some(list) = actuators.as_array_mut() else { return };
    for (a, entry) in list.iter_mut().enumerate() {
        let commanded = model.commanded(a);
        let Some(sim) = sim else {
            entry["basis"] = json!(if commanded { "command" } else { "rigid" });
            continue;
        };
        let (i, k) = match dynamics::Sprung::of(sim, commanded, &model.actuators[a].path) {
            Err(why) => {
                entry["basis"] = json!("rigid");
                entry["refused"] = json!(why);
                continue;
            }
            Ok(dynamics::Sprung::No) => {
                entry["basis"] = json!(if commanded { "command" } else { "rigid" });
                continue;
            }
            Ok(dynamics::Sprung::Spring { i, k }) => (i, k),
        };
        let mut rigid = entry.take();
        rigid.as_object_mut().map(|o| o.remove("path"));
        let mut j = json!({"path": model.actuators[a].path, "basis": "spring"});
        let read = |t: f64| -> Result<(f64, std::sync::Arc<Moment>), String> {
            let m = model.at(t);
            if let Some(why) = &m.unsolved {
                return Err(why.clone());
            }
            Ok((dynamics::spring_effort(sim, i, k, t)?, m))
        };
        let margin = |e: f64, m: &Moment| (e - m.lo[a]).min(m.hi[a] - e);
        let row = |e: f64, m: &Moment| json!({"effort": n(e), "t": n(m.t), "rate": n(m.rate[a]), "lo": n(m.lo[a]), "hi": n(m.hi[a]), "margin": n(margin(e, m))});
        match at {
            Err(t) => match read(t) {
                Ok((e, m)) => {
                    for (key, v) in row(e, &m).as_object().unwrap() {
                        j[key] = v.clone();
                    }
                    j["band"] = n(k * sim.point_band(i, t));
                    j["band_kind"] = json!("measured");
                }
                Err(why) => j["refused"] = json!(why),
            },
            Ok(span) => {
                let steps = dynamics::spring_steps(model, a, sim, i, k, span, 0.0);
                let mids = steps.ends.windows(2).map(|w| ink_core::eval::span_mid((w[0], w[1])));
                let moments: Result<Vec<(f64, std::sync::Arc<Moment>)>, (f64, String)> =
                    [span.0].into_iter().chain(mids).chain([span.1]).map(|t| read(t).map_err(|why| (t, why))).collect();
                match moments {
                    Err((t, why)) => j["refused"] = json!({"t": n(t), "why": why}),
                    Ok(v) => {
                        if let Some((e, m)) = peak(v.iter(), |x| x.0.abs()) {
                            j["peak"] = row(*e, m);
                        }
                        if let Some((e, m)) = v
                            .iter()
                            .filter(|(_, m)| m.lo[a] <= m.hi[a] && (m.lo[a].is_finite() || m.hi[a].is_finite()))
                            .min_by(|x, y| margin(x.0, &x.1).total_cmp(&margin(y.0, &y.1)))
                        {
                            j["margin"] = row(*e, m);
                        }
                        j["rms"] = sim.rms(i, span).map_or(J::Null, |r| n(k * r));
                        j["band"] = n(k * sim.widest(i, span));
                        j["band_kind"] = json!("measured");
                        j["loose"] = J::Array(joined(&steps.loose).into_iter().map(|(a, b)| bounds(a, b)).collect());
                        j["partial"] = json!(!steps.loose.is_empty());
                    }
                }
            }
        }
        j["method"] = json!(SPRING);
        j["rigid"] = rigid;
        *entry = j;
    }
}

fn joined(v: &[(f64, f64)]) -> Vec<(f64, f64)> {
    let mut v = v.to_vec();
    v.sort_by(|x, y| x.0.total_cmp(&y.0));
    let mut out: Vec<(f64, f64)> = Vec::with_capacity(v.len());
    for (a, b) in v {
        match out.last_mut() {
            Some(last) if a <= last.1 => last.1 = last.1.max(b),
            _ => out.push((a, b)),
        }
    }
    out
}

fn modes(s: &ModelView, reload: &ink_lang::Reload, target: &str) -> Result<J, InkError> {
    let m = dynamics::modes::modes(reload, target, s.ctx.t)?;
    let modes: Vec<J> = m
        .modes
        .iter()
        .map(|x| {
            let moves: Vec<J> = x
                .moves
                .iter()
                .map(|v| match v.motion {
                    Some(mo) => json!({"joint": v.joint, "motion": n(mo), "energy": n(v.energy)}),
                    None => json!({"body": v.joint, "energy": n(v.energy)}),
                })
                .collect();
            json!({"frequency": n(x.frequency), "moves": moves})
        })
        .collect();
    let springs: Vec<J> = m
        .springs
        .iter()
        .map(|sp| {
            let per = if sp.turn { json!("radian") } else { J::Null };
            json!({"what": sp.what, "stiffness": n(sp.stiffness), "per": per, "site": sp.site})
        })
        .collect();
    let model = &m.model;
    let res = if model.measured > 0 { json!([n(model.res.0), n(model.res.1)]) } else { J::Null };
    Ok(json!({
        "target": target,
        "t": n(m.t),
        "pose": m.pose.iter().map(|(name, v)| json!({"name": name, "value": n(*v)})).collect::<Vec<_>>(),
        "modes": modes,
        "springs": springs,
        "released": m.released,
        "rigid": m.rigid,
        "carried": model.carried.iter().map(|(t, mass)| json!({"target": t, "mass": n(*mass)})).collect::<Vec<_>>(),
        "deforming": model.deforming.iter().map(|(t, mass)| json!({"target": t, "mass": mass.map(n)})).collect::<Vec<_>>(),
        "method": MODES,
        "accuracy": J::Null,
        "masses": {"bodies": model.measured, "published": model.published, "spin_inertia": model.spin_inertia, "res": res, "unsettled": model.unsettled},
    }))
}

fn bound(j: &mut J, over: impl Iterator<Item = f64>) {
    let b = over.fold(0.0, f64::max);
    if b > 0.0 {
        j["bound"] = n(b);
    }
}

fn leaves_out(j: &mut J, a: &dynamics::Actuator) {
    if !a.leaves_out.is_empty() {
        j["leaves_out"] = json!(a.leaves_out);
    }
}

fn loss_unknown(j: &mut J, couplings: Vec<&str>) {
    if !couplings.is_empty() {
        j["loss_unknown"] = json!(couplings);
    }
}

fn reaction(model: &Model, r: usize) -> J {
    let re = &model.reactions[r];
    let mut j = json!({"path": re.path});
    for (key, list) in [("without_mass", &re.without_mass), ("unbounded", &re.unbounded), ("leaves_out", &re.leaves_out), ("moves_with", &re.moves_with)] {
        if !list.is_empty() {
            j[key] = json!(list);
        }
    }
    j
}

fn coupling(model: &Model, m: &Moment, k: usize, name: &str, lines: &std::ops::Range<usize>) -> J {
    let mut j = match model.tension_refusal(m, k) {
        Some(why) => json!({"refused": why}),
        None => json!({"tensions": m.tensions[lines.clone()].iter().copied().map(n).collect::<Vec<_>>()}),
    };
    if m.lossless.contains(&k) {
        j["loss"] = json!(coupling_loss(model, name));
    }
    j
}

fn coupling_loss(model: &Model, name: &str) -> &'static str {
    if model.gives_efficiency(name) { "unknown: its parts move apart in no one carrier's frame, where its loss would be found" } else { "unknown: no efficiency given" }
}

fn unseparated(j: &mut J, model: &Model) {
    if !model.unseparated.is_empty() {
        j["unseparated"] = json!(model.unseparated);
    }
}

fn at_moment(model: &Model, m: &Moment) -> (Vec<J>, Vec<J>, Vec<J>, Vec<J>, Vec<J>) {
    let acts = model
        .actuators
        .iter()
        .enumerate()
        .map(|(k, a)| {
            let mut j = json!({"path": a.path, "effort": n(m.effort[k]), "rate": n(m.rate[k]), "lo": n(m.lo[k]), "hi": n(m.hi[k]), "margin": n(m.margin(k)),
                   "reflected_inertia": n(m.reflected[k])});
            leaves_out(&mut j, a);
            loss_unknown(&mut j, model.unknown_losses(k, m));
            if m.loss_bound[k] > 0.0 {
                j["loss_bound"] = n(m.loss_bound[k]);
            }
            if let Some(why) = model.refusal(k, m) {
                j["margin"] = J::Null;
                j["refused"] = json!(why);
            }
            j
        })
        .collect();
    let coords = model
        .coords
        .iter()
        .enumerate()
        .map(|(k, c)| json!({"name": c.name, "value": n(m.q[k][0]), "rate": n(m.q[k][1]), "acceleration": n(m.q[k][2]), "effort": n(m.f[k])}))
        .collect();
    let unpowered = model.coords.iter().zip(&m.unpowered).filter_map(|(c, u)| Some(json!({"coordinate": c.name, "effort": n((*u)?)}))).collect();
    let reactions = (0..model.reactions.len())
        .map(|r| {
            let mut j = reaction(model, r);
            match model.reaction_refusal(r, m) {
                Some(why) => (j["force"], j["moment"], j["refused"]) = (J::Null, J::Null, json!(why)),
                None => {
                    let (f, mo) = m.reactions[r].local();
                    (j["force"], j["moment"]) = (json!(f.map(n)), json!(mo.map(n)));
                }
            }
            j
        })
        .collect();
    let couplings = model
        .couplings()
        .into_iter()
        .enumerate()
        .map(|(k, (name, lines))| {
            let mut j = coupling(model, m, k, name, &lines);
            j["relation"] = json!(name);
            unseparated(&mut j, model);
            j
        })
        .collect();
    (acts, coords, unpowered, reactions, couplings)
}

fn peak<T>(moments: impl Iterator<Item = T>, size: impl Fn(&T) -> f64) -> Option<T> {
    moments
        .fold(None, |best: Option<(f64, T)>, x| {
            let s = size(&x);
            match best {
                Some((b, y)) if !(s > b + crate::model::ROUNDING * b.abs()) => Some((b, y)),
                _ => Some((s, x)),
            }
        })
        .map(|(_, x)| x)
}

fn over_span(model: &Model, span: (f64, f64), at: &[(f64, std::sync::Arc<Moment>)]) -> (Vec<J>, Vec<J>, Vec<J>, Vec<J>, Vec<J>) {
    let peak_of = |v: &dyn Fn(&Moment) -> Option<f64>| peak(at.iter().filter_map(|(_, m)| Some((v(m)?, m.clone()))), |x| x.0.abs());
    let acts = model
        .actuators
        .iter()
        .enumerate()
        .map(|(k, a)| {
            let mut j = json!({"path": a.path});
            leaves_out(&mut j, a);
            let mut unknown: Vec<&str> = Vec::new();
            for (_, m) in at {
                unknown.extend(model.unknown_losses(k, m).into_iter().filter(|c| !unknown.contains(c)).collect::<Vec<_>>());
            }
            loss_unknown(&mut j, unknown);
            let most = at.iter().map(|(_, m)| m.loss_bound[k]).fold(0.0, f64::max);
            if most > 0.0 {
                j["loss_bound"] = n(most);
            }
            let refusal = at.iter().find_map(|(_, m)| Some((m.t, model.refusal(k, m)?)));
            let refused = refusal.is_some();
            if let Some((t, why)) = refusal {
                j["refused"] = json!({"t": n(t), "why": why});
            }
            if let Some((e, m)) = peak_of(&|m: &Moment| Some(m.effort[k])) {
                j["peak"] = json!({"effort": n(e), "t": n(m.t), "rate": n(m.rate[k]), "reflected_inertia": n(m.reflected[k])});
            }
            let (sum, time) = at.iter().fold((0.0, 0.0), |(s, w), (dt, m)| (s + dt * m.effort[k] * m.effort[k], w + dt));
            let whole = time >= (span.1 - span.0) * (1.0 - 1e-12);
            j["rms"] = if refused || !whole { J::Null } else { n((sum / time).sqrt()) };
            if !refused
                && let Some((_, m)) =
                    at.iter().filter(|(_, m)| m.lo[k] <= m.hi[k] && (m.lo[k].is_finite() || m.hi[k].is_finite())).map(|(_, m)| (m.margin(k), m)).min_by(|x, y| x.0.total_cmp(&y.0))
            {
                j["margin"] = json!({"margin": n(m.margin(k)), "t": n(m.t), "effort": n(m.effort[k]), "rate": n(m.rate[k]), "lo": n(m.lo[k]), "hi": n(m.hi[k])});
            }
            bound(&mut j, at.iter().map(|(_, m)| m.bound[k]));
            j
        })
        .collect();
    let coords = model
        .coords
        .iter()
        .enumerate()
        .map(|(k, c)| {
            let mut j = json!({"name": c.name});
            if let Some((e, m)) = peak_of(&|m: &Moment| Some(m.f[k])) {
                j["peak"] = json!({"effort": n(e), "t": n(m.t), "value": n(m.q[k][0]), "rate": n(m.q[k][1]), "acceleration": n(m.q[k][2])});
            }
            bound(&mut j, at.iter().map(|(_, m)| m.bound_f[k]));
            j
        })
        .collect();
    let unpowered = model
        .coords
        .iter()
        .enumerate()
        .filter_map(|(k, c)| {
            let (e, m) = peak_of(&|m: &Moment| m.unpowered[k])?;
            let mut j = json!({"coordinate": c.name, "peak": {"effort": n(e), "t": n(m.t)}});
            bound(&mut j, at.iter().map(|(_, m)| m.bound_u[k]));
            Some(j)
        })
        .collect();
    let reactions = (0..model.reactions.len())
        .map(|r| {
            let mut j = reaction(model, r);
            let refused = |t: f64| model.reaction_refusal(r, &model.at(t)).or_else(|| model.reaction_loss_unknown(r, &model.shaken(span, None, r, t).0));
            if let Some((t, why)) = at.iter().find_map(|(_, m)| Some((m.t, refused(m.t)?))) {
                j["refused"] = json!({"t": n(t), "why": why});
                return j;
            }
            let read: Vec<(f64, [f64; 3], [f64; 3], f64, f64)> = at
                .iter()
                .map(|(_, m)| {
                    let (w, shakes) = model.shaken(span, None, r, m.t);
                    let w = &w.reactions[r];
                    let (f, mo) = w.local();
                    let o = [w.frame[9], w.frame[10], w.frame[11]];
                    let (bf, bm) = crate::reactions::shaken_band(&shakes, o);
                    (m.t, f, mo, bf, bm)
                })
                .collect();
            for (key, part) in [("peak_force", 0), ("peak_moment", 1)] {
                let size = |x: &(f64, [f64; 3], [f64; 3], f64, f64)| ink_core::v3::norm([x.1, x.2][part]);
                if let Some(x) = peak(read.iter(), |x| size(x)) {
                    j[key] = json!({"t": n(x.0), "force": x.1.map(n), "moment": x.2.map(n)});
                }
            }
            let (bf, bm) = read.iter().fold((0.0f64, 0.0f64), |b, x| (b.0.max(x.3), b.1.max(x.4)));
            if bf > 0.0 || bm > 0.0 {
                j["bound"] = json!({"force": n(bf), "moment": n(bm)});
            }
            j
        })
        .collect();
    let couplings = model
        .couplings()
        .into_iter()
        .enumerate()
        .map(|(k, (name, lines))| {
            let mut j = json!({"relation": name});
            if let Some((t, why)) = at.iter().find_map(|(_, m)| Some((m.t, model.tension_refusal(m, k)?))) {
                j["refused"] = json!({"t": n(t), "why": why});
                return j;
            }
            let tightest = |m: &Moment| m.tensions[lines.clone()].iter().fold(0.0f64, |p, x| p.max(*x));
            if let Some((_, m)) = peak(at.iter(), |x| tightest(&x.1)) {
                j["peak"] = json!({"t": n(m.t), "tensions": m.tensions[lines.clone()].iter().copied().map(n).collect::<Vec<_>>()});
            }
            bound(&mut j, at.iter().flat_map(|(_, m)| model.tension_band(k, m.t, Some(span)).map_or(Vec::new(), |b| b.0)));
            if at.iter().any(|(_, m)| m.lossless.contains(&k)) {
                j["loss"] = json!(coupling_loss(model, name));
            }
            unseparated(&mut j, model);
            j
        })
        .collect();
    (acts, coords, unpowered, reactions, couplings)
}
