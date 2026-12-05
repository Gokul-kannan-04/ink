use crate::claims::{Check, Evidence, Status};
use crate::command::{bounds, inexact_fields, measured, n, v3};
use ink_core::V3;
use ink_kernel::query::{Ended, Verdict};
use ink_kernel::ranged::Proof;
use ink_kernel::search::{Hunt, HuntEnd};
use serde_json::{Value as J, json};

pub const ASK_FINER: &str = "A smaller (accuracy x) looks finer";

pub struct Names<'a> {
    pub all: &'a [String],
    pub read: &'a [u32],
}

fn params_json(names: &Names, ps: &[(u32, f64)]) -> J {
    J::Object(ps.iter().filter(|(k, _)| names.read.contains(k)).map(|(k, v)| (names.all[*k as usize].clone(), n(*v))).collect())
}

fn accuracy_fields(r: &mut J, status: Status, asked: Option<f64>) {
    let o = r.as_object_mut().expect("an answer is an object");
    o.remove("accuracy_asked");
    match (status, asked) {
        (Status::Unknown, Some(t)) => {
            o.insert("accuracy".into(), J::Null);
            o.insert("accuracy_asked".into(), n(t));
        }
        (_, t) => {
            o.insert("accuracy".into(), t.map_or(J::Null, n));
        }
    }
}

fn proof_fields(r: &mut J, p: &Proof, names: &Names, attained: Option<(f64, bool)>) {
    accuracy_fields(r, Status::of(p.status()), Some(p.tol));
    match &p.verdict {
        Verdict::Proven => {}
        Verdict::Disproven { witness, value, params, .. } => {
            witness_fields(r, *witness, *value, params, names);
        }
        Verdict::Unknown { cells, volume, ended, cell, hunt, .. } => {
            undecided_fields(r, *cells, *volume, *cell);
            let holds = attained_fields(r, attained, "no point of what violates the claim is deeper than that") + &hunt_fields(r, *hunt);
            r["hint"] = json!(undecided_hint(p.tol, *ended, &holds, !names.read.is_empty()));
        }
    }
    r["res"] = n(p.res);
}

fn witness_fields(r: &mut J, witness: V3, value: f64, params: &[(u32, f64)], names: &Names) {
    r["witness"] = v3(witness);
    r["value"] = n(value);
    if !params.is_empty() {
        r["params"] = params_json(names, params);
    }
}

fn attained_fields(r: &mut J, attained: Option<(f64, bool)>, means: &str) -> String {
    match attained {
        Some((a, false)) => {
            r["accuracy_attained"] = n(a);
            format!(". It holds to {} mm: {means}", up(a))
        }
        Some((a, true)) => {
            r["accuracy_attained_in_window"] = n(a);
            format!(". In the 1 m cube at the origin it holds to {} mm ({means} there), not past it", up(a))
        }
        None => String::new(),
    }
}

fn hunt_fields(r: &mut J, hunt: Option<Hunt>) -> String {
    let Some(Hunt { cells, stopped }) = hunt else { return String::new() };
    let (by, why) = match stopped {
        HuntEnd::Cap => ("cap", "at its cap (as many cells as the proof tested)".to_string()),
        HuntEnd::Budget => ("budget", format!("at the search's budget of {} cells", ink_kernel::query::BOXES)),
        HuntEnd::Time => ("time limit", "by the call's time limit (a larger timeout_s hunts further)".to_string()),
        HuntEnd::Stuck => ("refinement limit", "with every cell left at the refinement limit".to_string()),
    };
    r["hunt"] = json!({"cells": cells, "stopped_by": by});
    format!(". It then tested {cells} more cells without finding a certified violation, stopped {why}")
}

fn up(x: f64) -> String {
    if !(x.is_finite() && x > 0.0) {
        return format!("{x}");
    }
    let e = x.log10().floor() as i32 - 1;
    let digits = (-e).max(0) as usize;
    let mut k = (x / 10f64.powi(e)).ceil();
    loop {
        let s = format!("{:.*}", digits, k * 10f64.powi(e));
        if s.parse::<f64>().is_ok_and(|v| v >= x) {
            return s;
        }
        k += 1.0;
    }
}

fn undecided_fields(r: &mut J, cells: usize, volume: f64, cell: Option<[V3; 2]>) {
    r["undecided_cells"] = json!(cells);
    r["undecided_volume"] = n(volume);
    if let Some([lo, hi]) = cell {
        r["undecided_cell"] = json!({"centre": v3(std::array::from_fn(|k| 0.5 * lo[k] + 0.5 * hi[k])), "size": v3(std::array::from_fn(|k| hi[k] - lo[k]))});
    }
}

fn undecided_hint(tol: f64, ended: Ended, holds: &str, ranged: bool) -> String {
    let params = narrower(ranged);
    let first = "undecided_cell, the first cell the search refined to its finest size, stays undecided";
    match (tol > 0.0, ended) {
        (true, Ended::Finest) => format!(
            "{first} at half the claim's accuracy. What violates it there is about as deep as the accuracy, or too thin to hold a cube twice that size. The proof ends there{holds}. {ASK_FINER}{params}"
        ),
        (false, Ended::Finest) => format!(
            "{first} at the finest cells (res), asked exactly. Its bounds there neither settle the claim nor show a point failing it, so the proof ends there{holds}. \
             A finer (res r) decides boxes whose bounds narrow with their size. No res decides a claim whose value reaches its bound (surfaces that touch), or one reading a slope (diff) \
             where its formula switches branch (min, max, abs, clamp): there the bounds span every rate between the branches', at any size{params}"
        ),
        (_, Ended::Limit) => format!(
            "the proof stopped at the search's limit of {} boxes, or would have passed four times that at its rate, or twice it an eighth of the way there (surfaces within the accuracy of each other over a large area){holds}. A larger (accuracy x) decides it sooner{params}",
            ink_kernel::query::BOXES
        ),
        (_, Ended::Stopped) => STOPPED.into(),
    }
}

fn narrower(ranged: bool) -> String {
    match ranged {
        true => format!(". Narrower ranged params (each halved at most {} times in a box) decide it sooner", ink_kernel::scope::PARAM_SPLITS),
        false => String::new(),
    }
}

const STOPPED: &str = "the call's time limit (timeout_s) stopped the search. undecided_cells are the boxes it left (for a sweep or an integral, its last full pass). A larger timeout_s checks it again, and fewer ranged params, narrower ranges or a smaller region cost less";

fn sampled_fields(r: &mut J, sampled: Option<&crate::claims::Sampled>, names: &Names) {
    let Some(s) = sampled else { return };
    r["sampled_values"] = json!(s.values);
    if let Some(at) = &s.failing {
        r["params"] = params_json(names, at);
    }
}

pub fn proof_json(p: &Proof, names: &Names, attained: Option<(f64, bool)>) -> J {
    let mut r = json!({"status": Status::of(p.status()).as_str()});
    proof_fields(&mut r, p, names, attained);
    r
}

fn estimate_values(r: &mut J, values: &[(f64, Status)], singular: &str, plural: &str) {
    let one = |(x, s): &(f64, Status)| json!({"estimate": n(*x), "status": s.as_str()});
    match values {
        [value] => {
            r["value"] = n(value.0);
            r[singular] = one(value);
        }
        all => r[plural] = J::Array(all.iter().map(one).collect()),
    }
}

pub fn check_json(c: &Check, all: &[String]) -> J {
    let read: Vec<u32> = c.ranged.iter().map(|r| r.0).collect();
    let names = &Names { all, read: &read };
    let mut r = json!({"status": c.status.as_str()});
    match &c.evidence {
        Evidence::Empty(p) => {
            proof_fields(&mut r, p, names, c.attained());
            if let Verdict::Disproven { value, .. } = &p.verdict {
                r["depth"] = n(-p.deepest.unwrap_or(*value));
            }
        }
        Evidence::Print(p) => {
            r["res"] = n(p.res);
            match &p.verdict {
                Verdict::Proven => {}
                Verdict::Disproven { witness, value, params, .. } => witness_fields(&mut r, *witness, *value, params, names),
                Verdict::Unknown { cells, volume, ended, cell, hunt, .. } => {
                    undecided_fields(&mut r, *cells, *volume, *cell);
                    let holds = hunt_fields(&mut r, *hunt);
                    r["hint"] = json!(undecided_hint(p.tol, *ended, &holds, !names.read.is_empty()));
                }
            }
        }
        Evidence::Vacuous(note) => r["note"] = json!(note),
        Evidence::Unexamined => {}
        Evidence::ClearanceSearch { verdict, pair, res } => {
            match verdict {
                Verdict::Proven => {}
                Verdict::Disproven { witness, value, params, .. } => {
                    witness_fields(&mut r, *witness, *value, params, names);
                }
                Verdict::Unknown { cells, volume, ended, cell, hunt, .. } => {
                    undecided_fields(&mut r, *cells, *volume, *cell);
                    let holds = attained_fields(&mut r, c.attained(), "no pair of points is closer than the clearance less that") + &hunt_fields(&mut r, *hunt);
                    let near = "the gap is too close to the clearance to decide, or the shapes' bounds cannot separate them";
                    let smaller = "If the fit allows, claim a slightly smaller clearance: coarser cells decide it";
                    let finest = up((*cell).map_or(*res, |[lo, hi]| (0..3).map(|k| hi[k] - lo[k]).fold(f64::INFINITY, f64::min)));
                    r["hint"] = json!(match ended {
                        Ended::Limit => format!(
                            "The proof stopped at the search's limit of {} boxes, or would have passed four times that at its rate, or twice it an eighth of the way there. On the cells it reached, {near}{holds}. {smaller}{}",
                            ink_kernel::query::BOXES,
                            narrower(!names.read.is_empty())
                        ),
                        Ended::Stopped => STOPPED.into(),
                        _ => format!("At the search's finest cells, about {finest} mm across, {near}{holds}. {ASK_FINER}. {smaller}"),
                    });
                }
            }
            if let Some((q, p)) = pair {
                r["witness_pair"] = json!({"in_second": v3(*q), "in_first": v3(*p)});
                if let Verdict::Disproven { value, .. } = verdict {
                    r["value"] = n(*value);
                    r["gap"] = n((0..3).map(|k| (p[k] - q[k]).powi(2)).sum::<f64>().sqrt());
                }
            }
            r["res"] = n(*res);
        }
        Evidence::Integral { integrals, res, sampled } => {
            estimate_values(&mut r, integrals, "integral", "integrals");
            sampled_fields(&mut r, sampled.as_ref(), names);
            r["res"] = n(*res);
        }
        Evidence::Mean { weight, means, res, sampled } => {
            estimate_values(&mut r, means, "mean", "means");
            r["weight"] = json!({"estimate": n(*weight)});
            sampled_fields(&mut r, sampled.as_ref(), names);
            r["res"] = n(*res);
        }
        Evidence::Metric { measured: v, head, form, of, undecided, estimate, grid_error, .. } => {
            match &v.value {
                Ok(x) if *x == f64::INFINITY => {
                    r["value"] = json!(v.band.as_ref().filter(|b| b.low.is_finite()).map_or("none".to_string(), |b| format!("at least {}", crate::claims::sig(b.low))))
                }
                Ok(x) => r["value"] = n(*x),
                Err(why) => {
                    r["value"] = J::Null;
                    r["unavailable"] = json!(why);
                }
            }
            if let Some(at) = v.at {
                r["at"] = v3(at);
            }
            if let Some(b) = &v.band {
                let e = grid_error.map(|g| g.0).filter(|_| !v.proven);
                let mut parts = b.parts.clone();
                if let Some(e) = e {
                    match parts.iter_mut().find(|p| p.0 == "grid") {
                        Some(p) => p.1 += e,
                        None => parts.push(("grid".to_string(), e)),
                    }
                }
                let widened = crate::Band { low: b.low - e.unwrap_or(0.0), high: b.high + e.unwrap_or(0.0), parts, basis: b.basis.clone(), narrows: b.narrows.clone() };
                let basis = match e {
                    Some(_) => format!("{} This claim's low and high, as it was decided: widened on each side by its grid error (grid_error, its grid part).", widened.basis),
                    None => widened.basis.clone(),
                };
                r["band"] = json!({"low": n(widened.low), "high": n(widened.high), "dominant": widened.dominant(),
                    "half_widths": widened.parts.iter().map(|(k, w)| (k.clone(), n(*w))).collect::<serde_json::Map<_, _>>(), "basis": basis});
            }
            if !form.is_empty() {
                r[*head] = json!(form);
            }
            if let Some(of) = of {
                r["of"] = json!(of);
            }
            if let Some(h) = v.res {
                r["res"] = n(h);
            }
            if let Some(e) = estimate {
                r["estimate"] = json!(e);
            }
            if let Some((e, _)) = grid_error {
                r["grid_error"] = n(*e);
            }
            let excludes: Vec<J> = v
                .excluded
                .iter()
                .map(|ex| {
                    let mut e = json!({"key": ex.key, "value_if_counted": if !ex.possible && ex.value.is_finite() { n(ex.value) } else { J::Null }, "what": ex.what});
                    if let Some(at) = ex.at {
                        e["at"] = v3(at);
                    }
                    e
                })
                .collect();
            if !excludes.is_empty() {
                r["excludes"] = J::Array(excludes);
            }
            if let Some((why, how)) = undecided {
                r["undecided"] = json!(why);
                r["hint"] = json!(how);
            }
            if !v.warnings.is_empty() {
                r["warnings"] = json!(v.warnings);
            }
        }
        Evidence::Value(v) => r["value"] = n(*v),
        Evidence::ValueSpan(result) => {
            r["bounds_over_scope"] = bounds(result.range.0, result.range.1);
            r["pieces"] = json!(result.pieces);
            if let Some(ended) = result.ended {
                let proof = match ended {
                    Ended::Finest => format!(
                        "a piece of the ranged params stays undecided at the refinement limit ({} halvings of each ranged param): narrower ranges halve finer",
                        result.halvings
                    ),
                    Ended::Limit => format!("the proof stopped at the search's limit of {} pieces", ink_kernel::query::BOXES),
                    Ended::Stopped => STOPPED.into(),
                };
                let hint = proof + &hunt_fields(&mut r, result.hunt);
                r.as_object_mut().expect("an answer").entry("hint").or_insert(json!(hint));
            }
            if let Some((at, v)) = &result.witness {
                if !at.params.is_empty() {
                    r["params"] = params_json(names, &at.params);
                }
                r["value"] = n(*v);
            }
            if let Some(b) = result.witness_bounds.filter(|b| b.lo < b.hi) {
                r["value_bounds"] = bounds(b.lo, b.hi);
            }
        }
        Evidence::NotChecked(why) => r["not_checked"] = json!(why),
        Evidence::NotCovered(why) | Evidence::Unproven(why) => r["note"] = json!(why),
        Evidence::Stepped => {}
        Evidence::Outside(why) => r["unavailable"] = json!(why),
        Evidence::Stopped => r["hint"] = json!("not checked: the call's time limit (timeout_s) had passed. A call of its own (name) checks it"),
        Evidence::Unsolved(e) => {
            r["unavailable"] = json!(e.message);
            if let Some(h) = &e.hint {
                r["hint"] = json!(h);
            }
        }
        Evidence::Overlaps(p, thin) => {
            proof_fields(&mut r, p, names, None);
            if let Some(side) = thin {
                r["hint"] = json!(format!(
                    "what both shapes hold lies in a proven box {} thick, under twice the accuracy ({}): no point of it is deeper than the accuracy, so the overlap cannot be shown at it. \
                     Ask an (accuracy x) under {}, or test a point with (probe x y z), decided exactly",
                    measured(*side),
                    measured(p.tol),
                    measured(side / 2.0)
                ));
            }
        }
        Evidence::Touches { overlap, gap } => {
            match overlap.as_ref() {
                Evidence::Empty(p) => proof_fields(&mut r, p, names, None),
                Evidence::Vacuous(note) => r["note"] = json!(note),
                _ => {}
            }
            if let Evidence::ClearanceSearch { pair: Some((q, p)), verdict: Verdict::Disproven { value, .. }, .. } = gap.as_ref() {
                r["contact"] = json!({"in_second": v3(*q), "in_first": v3(*p), "distance": n(*value)});
            }
        }
        Evidence::Point { at, bounds } => {
            r["point"] = v3(*at);
            r["value"] = crate::command::bounds(bounds.0, bounds.1);
        }
    }
    accuracy_fields(&mut r, c.status, c.asked);
    match c.held.as_ref().filter(|_| c.holds_guaranteed()) {
        Some(crate::claims::Held::Outright) => r["held"] = json!("outright"),
        Some(crate::claims::Held::ToAccuracy { near }) => {
            r["held"] = json!("to the accuracy");
            if let Some((depth, at)) = near {
                r["near"] = json!({"depth": depth});
                if let Some((p, at)) = at {
                    r["near"]["at"] = v3(*p);
                    let mut params = params_json(names, &at.params);
                    if c.motion.as_ref().is_some_and(|m| m.ranged)
                        && let Some((_, t)) = at.params.iter().find(|(k, _)| all[*k as usize] == "t")
                    {
                        params["t"] = n(*t);
                    }
                    if params.as_object().is_some_and(|p| !p.is_empty()) {
                        r["near"]["params"] = params;
                    }
                }
            }
        }
        Some(crate::claims::Held::SetAside { cells, at }) => {
            r["held"] = json!("to the accuracy");
            r["set_aside"] = json!({"what": "cells holding no deep point of an uncounted void (within the accuracy of material, outside, or counted groups)", "cells": cells});
            if let Some(p) = at {
                r["set_aside"]["at"] = v3(*p);
            }
        }
        None => {}
    }
    if let Some(m) = &c.motion {
        motion_fields(&mut r, m);
        left_fields(&mut r, m, all);
    }
    if let Some(w) = c.in_window {
        r["in_window"] = json!(w.as_str());
    }
    if c.unbounded {
        r["unbounded"] = json!(true);
    }
    let spans: serde_json::Map<String, J> = c
        .ranged
        .iter()
        .filter(|(k, _)| names.read.contains(k) && !crate::unnamed_range(&names.all[*k as usize]))
        .map(|(k, (a, b))| (names.all[*k as usize].clone(), bounds(*a, *b)))
        .collect();
    if !spans.is_empty() {
        r["param_spans"] = J::Object(spans);
    }
    if let Some(note) = c.note {
        r["note"] = json!(note);
    }
    if let Some(t) = c.one_moment {
        r["one_moment"] = n(t);
    }
    inexact_fields(&mut r, &c.inexact, all);
    r
}

fn left_fields(r: &mut J, s: &crate::motion::Stepped, all: &[String]) {
    let (Some(why), false) = (&s.left, s.bound) else { return };
    let mut hint = format!("an estimate: checked only at the moments in motion.steps, since {why}");
    if let Some(a) = &s.left_answer {
        let inner = check_json(a, all);
        let mut o = serde_json::Map::new();
        for k in ["hint", "note", "undecided_cell", "undecided_cells", "accuracy_attained", "param_spans", "res"] {
            if let Some(x) = inner.get(k).filter(|x| !x.is_null()) {
                o.insert(k.into(), x.clone());
            }
        }
        if s.between.is_some() {
        } else if a.note == Some(crate::claims::AT_ONE_VALUE) {
            let others = o.get("param_spans").and_then(J::as_object).is_some_and(|p| p.keys().any(|k| k != "t"));
            let at = if others { "one moment and value of the ranged params" } else { "one moment" };
            hint = format!(
                "measured only at the moments in motion.steps. A contact or overlap found at {at} says nothing of the others, so ranging t cannot prove it. \
                 To prove it, claim what can hold at every moment (a clearance, disjoint, a value), or ask it at rest with why the motion can't change it"
            );
        } else if let Some(h) = inner.get("hint").or(inner.get("note")).and_then(J::as_str) {
            hint += &format!(" (motion.t_ranged): {h}");
        }
        r["motion"]["t_ranged"] = J::Object(o);
    }
    if r.get("hint").is_none_or(J::is_null) && s.between.is_none() {
        r["hint"] = json!(hint);
    }
}

pub fn motion_fields(r: &mut J, s: &crate::motion::Stepped) {
    let own = r.get("hint").and_then(J::as_str).map(str::to_string);
    let m = &s.motion;
    let spans = |v: &[(f64, f64)]| J::Array(v.iter().take(8).map(|&(a, b)| bounds(a, b)).collect());
    let mut o = json!({"span": bounds(m.span.0, m.span.1)});
    if s.rigid {
        o["how"] = json!("rigid");
    } else if s.ranged {
        o["how"] = json!("t ranged");
    } else {
        o["how"] = json!("measured");
        o["steps"] = json!(m.steps);
        match &s.basis {
            Some(basis) => o["basis"] = json!(basis),
            None => o["step"] = n(s.step.unwrap_or((m.span.1 - m.span.0) / m.steps.max(1) as f64)),
        }
    }
    if let Some(why) = &s.left {
        o["not_ranged"] = json!(why);
    }
    if !m.undecided.is_empty() {
        o["undecided"] = spans(&m.undecided);
    }
    if let Some(t) = m.t {
        r["t"] = n(t);
    }
    if !m.loose.is_empty() {
        o["loose"] = spans(&m.loose);
    }
    if let Some(unsettled) = s.unsettled() {
        r["hint"] = json!(unsettled);
    } else if !m.loose.is_empty() && m.status != ink_kernel::ranged::Status::Disproven {
        r["hint"] =
            json!("the pieces were halved until their parts moved within the precision asked. A smaller (accuracy x) halves them further, a larger one accepts a deeper overlap");
    }
    if !m.unchecked.is_empty() {
        o["unchecked"] = spans(&m.unchecked);
    }
    if m.stopped > 0 && m.status == ink_kernel::ranged::Status::Unknown && !m.undecided.is_empty() {
        let shown = if m.undecided.len() > 8 { " (the first 8 listed)" } else { "" };
        let mut h = match m.stopped < m.undecided.len() {
            false => format!("the call's time limit (timeout_s) stopped it: those in motion.undecided{shown} were not decided"),
            true => format!(
                "the call's time limit (timeout_s) stopped {} of the {} in motion.undecided{shown} before they were decided. The others are undecided for their own reason",
                m.stopped,
                m.undecided.len()
            ),
        };
        h += ". A larger timeout_s checks those it stopped again, and a shorter --t-span costs less";
        if let Some(own) = own.filter(|_| m.stopped < m.undecided.len()) {
            h += &format!(". The rest: {own}");
        }
        r["hint"] = json!(h);
    }
    r["motion"] = o;
}

#[cfg(test)]
mod tests {
    #[test]
    fn a_bound_rounds_up_in_prose() {
        for base in [0.011, 0.012, 0.1, 1.0, 2.5, 47.0, 0.023, 9.9, 100.0] {
            let mut x = base;
            for _ in 0..50 {
                assert!(super::up(x).parse::<f64>().unwrap() >= x, "{x} printed as {}", super::up(x));
                x = x.next_up();
            }
        }
    }

    #[test]
    fn a_hunt_says_what_stopped_it() {
        use super::{Hunt, HuntEnd, hunt_fields};
        use serde_json::json;
        for (stopped, by, says) in [
            (HuntEnd::Cap, "cap", "stopped at its cap (as many cells as the proof tested)"),
            (HuntEnd::Budget, "budget", "stopped at the search's budget"),
            (HuntEnd::Time, "time limit", "stopped by the call's time limit"),
            (HuntEnd::Stuck, "refinement limit", "stopped with every cell left at the refinement limit"),
        ] {
            let mut r = json!({});
            let hint = hunt_fields(&mut r, Some(Hunt { cells: 7, stopped }));
            assert!(hint.contains("tested 7 more cells without finding a certified violation") && hint.contains(says), "{hint}");
            assert_eq!(r["hunt"], json!({"cells": 7, "stopped_by": by}));
        }
        let mut r = json!({});
        assert_eq!((hunt_fields(&mut r, None), r), (String::new(), json!({})));
    }
}
