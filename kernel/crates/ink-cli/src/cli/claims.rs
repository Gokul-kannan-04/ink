use crate::*;
use ink::claims::{AccuracyBy, AssertResult, ClaimOptions, ResBy};
pub(crate) use ink::lang::answer::{ASK_FINER, Names, check_json, proof_json};

use ink::lang::interfere::{self, Answer, Pair};

pub(crate) fn param_names(s: &Session) -> Vec<String> {
    s.doc.params.iter().map(|p| p.name.clone()).collect()
}

pub(crate) fn assert_json(a: &AssertResult, names: &[String]) -> J {
    let mut r = check_json(&a.check, names);
    r["name"] = json!(a.name);
    r["claim"] = json!(a.claim);
    r["source"] = json!(a.source);
    if let Some(site) = &a.declared_at {
        r["declared_at"] = json!(site);
    }
    if !a.at_witness.is_empty() {
        r["at_witness"] = json!(a.at_witness);
    }
    r["ms"] = n(a.ms);
    r["cached"] = json!(a.cached);
    if !a.terms.is_empty() {
        r["terms"] = J::Object(a.terms.iter().map(|(k, x)| (k.clone(), n(*x))).collect());
    }
    if let Some((h, by)) = a.res {
        r["res_given"] = n(h);
        r["res_given_by"] = json!(match by {
            ResBy::Claim => "require",
            ResBy::Run => "--res",
        });
    }
    if let Some(by) = &a.accuracy_by {
        accuracy_by_json(&mut r, by);
    }
    r
}

fn accuracy_by_json(r: &mut J, by: &AccuracyBy) {
    r["accuracy_given_by"] = json!(match by {
        AccuracyBy::Claim => "require",
        AccuracyBy::Run => "--accuracy",
        AccuracyBy::Tolerance(_) => "tolerance",
    });
    if let AccuracyBy::Tolerance(parts) = by {
        r["tolerances"] = J::Object(parts.iter().map(|(k, x)| (k.clone(), n(*x))).collect());
    }
}

pub(crate) fn unchecked_fields<'a>(out: &mut J, claims: impl Iterator<Item = (&'a str, &'a str)>) {
    let mut names = Vec::new();
    let mut notes = Vec::new();
    for (name, reason) in claims {
        if !names.contains(&name) {
            names.push(name);
        }
        if !notes.contains(&reason) {
            notes.push(reason);
        }
    }
    if !names.is_empty() {
        out["not_checked"] = json!(names);
        out["not_checked_note"] = json!(notes.join(" "));
    }
}

pub(crate) struct ClaimsAnswer {
    pub out: J,
    pub at_values: (Vec<AssertResult>, Vec<String>),
    pub at_cases: Vec<(serde_json::Map<String, J>, Vec<AssertResult>, Vec<String>)>,
    pub cases: Option<CasesAsked>,
}

pub(crate) fn claims(s: &mut Session, a: &Args, only: &[String], own: bool, row: &dyn Fn(&AssertResult, &[String]) -> J) -> Result<ClaimsAnswer, InkError> {
    let res = a.cell("res")?;
    let mut context = json!({});
    scope_fields(&mut context, s);
    ink::claims::progress(json!({"answer": context}));
    let names = param_names(s);
    let rep = ink::claims::run_asserts_with(s, only, own, ClaimOptions { res, ..Default::default() }, None, |a| Some(row(a, &names)))?;
    let asserts: Vec<J> = rep.asserts.iter().map(|a| assert_json(a, &names)).collect();
    let mut out = json!({"requirements": asserts});
    if let Some(note) = rep.note() {
        out["note"] = json!(note);
    }
    if let Some(k) = rep.imported_not_run {
        out["scope"] = json!("own");
        out["imported_not_run"] = json!(k);
    }
    extend(&mut out, context);
    let mut at_each = vec![];
    let cases = at_cases(s, a, only, own, res, &mut out, &mut at_each)?;
    Ok(ClaimsAnswer { out, at_values: (rep.asserts, names), at_cases: at_each, cases })
}

#[allow(clippy::type_complexity)]
fn at_cases(
    s: &Session,
    a: &Args,
    only: &[String],
    own: bool,
    res: Option<f64>,
    out: &mut J,
    at_each: &mut Vec<(serde_json::Map<String, J>, Vec<AssertResult>, Vec<String>)>,
) -> Result<Option<CasesAsked>, InkError> {
    let rows = out["requirements"].as_array().map_or(0, Vec::len);
    let done = std::cell::Cell::new(rows);
    let progress_total = |waiting: usize| ink::claims::progress(json!({"total": done.get() + waiting * rows, "of": "requirements", "kept": true}));
    let out = std::cell::RefCell::new(out);
    let begin = |combos: usize| {
        progress_total(combos);
        for row in out.borrow_mut()["requirements"].as_array_mut().expect("rows") {
            row["at_values_result"] = json!({"status": row["status"], "accuracy": row["accuracy"]});
        }
    };
    let asked = each_case(s, a, begin, progress_total, |at, mut v, waiting| {
        let names = param_names(&v);
        let rep = ink::claims::run_asserts_with(&mut v, only, own, ClaimOptions { res, ..Default::default() }, Some(&J::Object(at.clone())), |_| None)?;
        done.set(done.get() + rep.asserts.len());
        progress_total(waiting);
        let mut out = out.borrow_mut();
        let rows = out["requirements"].as_array_mut().expect("rows");
        for r in &rep.asserts {
            let mut c = assert_json(r, &names);
            if !rows.iter().any(|x| x["name"] == r.name.as_str()) {
                let mut row = c.clone();
                for k in ["ms", "cached", "held", "near"] {
                    row.as_object_mut().expect("a row").remove(k);
                }
                row["at_values"] = json!(false);
                rows.push(row);
            }
            let row = rows.iter_mut().find(|x| x["name"] == r.name.as_str()).expect("its row");
            if c["source"] == row["source"] {
                c.as_object_mut().expect("a row").remove("source");
            }
            for k in ["name", "claim", "ms", "cached"] {
                c.as_object_mut().expect("a row").remove(k);
            }
            c["case"] = J::Object(at.clone());
            let rank = |st: &J| match st.as_str() {
                Some("fails") => 2,
                Some("unknown") => 1,
                _ => 0,
            };
            if rank(&c["status"]) > rank(&row["status"]) {
                row["status"] = c["status"].clone();
                for k in ["held", "near"] {
                    row.as_object_mut().expect("a row").remove(k);
                }
            }
            if c["accuracy"].is_null() || row["accuracy"].as_f64().zip(c["accuracy"].as_f64()).is_some_and(|(x, y)| y > x) {
                row["accuracy"] = c["accuracy"].clone();
            }
            row.as_object_mut().expect("a row").entry("cases").or_insert(json!([])).as_array_mut().expect("cases").push(c);
        }
        drop(out);
        at_each.push((at.clone(), rep.asserts, names));
        Ok(())
    })?;
    let Some(cases) = asked else { return Ok(None) };
    let out = out.into_inner();
    if !cases.not_loaded.is_empty() {
        for row in out["requirements"].as_array_mut().expect("rows") {
            if row["status"] == "holds" {
                row["status"] = json!("unknown");
                for k in ["held", "near"] {
                    row.as_object_mut().expect("a row").remove(k);
                }
            }
            row["accuracy"] = J::Null;
            let at = row.as_object_mut().expect("a row").entry("cases").or_insert(json!([])).as_array_mut().expect("cases");
            at.extend(cases.not_loaded.iter().map(|c| json!({"case": c, "status": "unknown", "accuracy": null, "hint": NOT_LOADED})));
        }
        out["cases_not_loaded"] = json!(cases.not_loaded);
    }
    out["cases"] = json!(cases.asked);
    if !cases.not_allowed.is_empty() {
        out["cases_not_allowed"] = json!(cases.not_allowed);
    }
    Ok(Some(cases))
}

pub(crate) struct CasesAsked {
    pub asked: Vec<J>,
    pub not_allowed: Vec<J>,
    pub not_loaded: Vec<J>,
}

pub(crate) fn each_case(
    s: &Session,
    a: &Args,
    begin: impl FnOnce(usize),
    skipped: impl Fn(usize),
    mut at_case: impl FnMut(&serde_json::Map<String, J>, Session, usize) -> Result<(), InkError>,
) -> Result<Option<CasesAsked>, InkError> {
    type Combo = std::collections::BTreeMap<String, usize>;
    let given = ink::lang::command::param_args(a)?;
    let set = |n: &str| given.values.iter().any(|(k, _)| k == n);
    let root: Vec<(&str, usize)> = s.doc.cases.iter().filter(|(n, _)| !set(n)).map(|(n, c)| (n.as_str(), c.len())).collect();
    if root.is_empty() {
        return Ok(None);
    }
    if root.iter().try_fold(1usize, |k, (_, c)| k.checked_mul(c + 1)).is_none_or(|k| k - 1 > ink::claims::MOST_CASES) {
        return Err(InkError::msg(format!("the params' cases make more than the {} combinations one run asks: declare fewer, or set one with --param", ink::claims::MOST_CASES)));
    }
    let mut combos = vec![Combo::new()];
    for (p, k) in &root {
        combos = combos
            .iter()
            .flat_map(|c| {
                std::iter::once(c.clone()).chain((0..*k).map(|i| {
                    let mut c = c.clone();
                    c.insert(p.to_string(), i);
                    c
                }))
            })
            .collect();
    }
    combos.remove(0);
    combos.sort_by_key(Combo::len);
    let shown = |g: &ink::lang::Given| g.text.as_deref().map_or_else(|| n(g.value), |t| json!(t));
    begin(combos.len());
    let (mut asked, mut not_allowed): (Vec<J>, Vec<J>) = (Vec::new(), Vec::new());
    let mut not_loaded: Vec<J> = Vec::new();
    let by_place = |c: &Combo| J::Object(c.iter().map(|(k, c)| (k.clone(), json!({"case": c + 1}))).collect());
    let moment = a.moment()?;
    for (i, combo) in combos.iter().enumerate() {
        if ink::stop::reached() {
            not_loaded.push(by_place(combo));
            continue;
        }
        let waiting = combos.len() - i - 1;
        let changes: Vec<(String, ink::lang::Given)> = combo.iter().map(|(k, c)| (k.clone(), ink::lang::Given::case(*c))).collect();
        let load = json!({"load": J::Object(combo.iter().map(|(k, c)| (k.clone(), json!({"case": c + 1}))).collect())});
        ink::claims::progress(json!({"running": load}));
        let start = std::time::Instant::now();
        let here = |m: &str| format!("at the cases {}: {m}", load["load"]);
        let mut v = match s.reload_at(&changes, moment) {
            Err(_) if ink::stop::reached() => {
                not_loaded.push(by_place(combo));
                continue;
            }
            r => r.map_err(|e| InkError { message: here(&e.message), ..e })?,
        };
        let refused = !v.doc.refused.is_empty();
        let declares = |p: &str| v.doc.cases.iter().any(|(c, _)| c == p);
        if let Some((p, _)) = v.doc.cases.iter().find(|(p, _)| !set(p) && !root.iter().any(|(r, _)| r == p)) {
            return Err(InkError::msg(here(&ink::claims::cases_not_everywhere(p, "is declared at this combination but not at the params' values"))));
        }
        if let Some((p, first, at_load)) = v.doc.cases.iter().find_map(|(p, c)| root.iter().find(|(r, k)| r == p && *k != c.len()).map(|(_, k)| (p, *k, c.len()))) {
            return Err(InkError::msg(here(&ink::claims::cases_count_changes(p, first, at_load))));
        }
        if let Some((p, _)) = root.iter().find(|(p, _)| !refused && !declares(p)) {
            return Err(InkError::msg(here(&ink::claims::cases_not_everywhere(p, "is declared at the params' values but not at this combination"))));
        }
        let took: std::collections::BTreeMap<&String, ink::lang::Given> =
            v.overrides.iter().filter(|(_, g)| g.case.is_some() && (g.text.is_some() || g.value.is_finite())).map(|(k, g)| (k, g.clone())).collect();
        let at: serde_json::Map<String, J> = combo.iter().map(|(k, c)| (k.clone(), took.get(k).map_or_else(|| json!({"case": c + 1}), shown))).collect();
        ink::claims::progress(json!({"loaded": load, "values": J::Object(at.clone()), "ms": start.elapsed().as_secs_f64() * 1e3}));
        if refused {
            let why: Vec<String> = v.doc.refused.iter().map(|(p, t, r)| r.said(p, t)).collect();
            not_allowed.push(json!({"case": J::Object(at), "why": why.join("; ")}));
            skipped(waiting);
            continue;
        }
        asked.push(J::Object(at.clone()));
        let scoped = ink::lang::command::claim_scope(&v, a).and_then(|scope| v.set_claim_scope(&scope));
        scoped.map_err(|e| InkError { message: here(&e.message), ..e })?;
        at_case(&at, v, waiting)?;
    }
    Ok(Some(CasesAsked { asked, not_allowed, not_loaded }))
}

const NOT_LOADED: &str = "not checked at this case: the call's time limit (timeout_s) passed before it was loaded. A call with --param set to it checks it";

const NOT_BEGUN: &str = "not checked: the call's time limit (timeout_s) had passed. A call on just the assembly holding it (target) checks it";

struct Rows<'a> {
    names: &'a [String],
    zones: Vec<J>,
    kinds: Vec<Option<J>>,
    ranged: bool,
}

fn pair_json(p: &Pair, rows: &Rows) -> J {
    let names = rows.names;
    let mut r = match &p.answer {
        Answer::Still { check, volume } => {
            let mut r = check_json(check, names);
            if let Some(h) = r["hint"].as_str().filter(|_| r.get("undecided_cell").is_some()) {
                r["hint"] = json!(format!(
                    "{h}. If the pair touches there by design, declare it: (contact A B ZONE), or (relate A B KIND) with a zone: a simple shape about undecided_cell, clipped to the contact"
                ));
            }
            if let Some(v) = volume {
                r["overlap_volume"] = json!({"estimate": if p.whole && !rows.ranged { n(v.estimate) } else { J::Null }});
            }
            r
        }
        Answer::Moving { check } => check_json(check, names),
        Answer::NotBegun => json!({"status": "unknown", "accuracy": null, "hint": NOT_BEGUN}),
        Answer::Unsolved(why) => json!({"status": "unknown", "accuracy": null, "unavailable": why}),
    };
    if let Some(ms) = p.ms {
        r["ms"] = n(ms);
    }
    if let Some(c) = p.cached {
        r["cached"] = json!(c);
    }
    if let Some(t) = p.one_moment {
        r["one_moment"] = n(t);
    }
    if let Some(by) = &p.accuracy_by {
        accuracy_by_json(&mut r, by);
    }
    if !p.whole && matches!(p.answer, Answer::Unsolved(_)) {
        r["unbounded"] = json!(true);
    }
    let mut f = json!({});
    inexact_fields(&mut f, if let Answer::Moving { check } = &p.answer { &check.inexact } else { &p.inexact }, names);
    f["pair"] = json!(p.items);
    if !p.zones.is_empty() {
        f["contact_zones"] = J::Array(p.zones.iter().map(|&z| rows.zones[z].clone()).collect());
    }
    let kinds: Vec<J> = p.relations.iter().filter_map(|&z| rows.kinds[z].clone()).collect();
    if !kinds.is_empty() {
        f["relations"] = J::Array(kinds);
    }
    extend(&mut r, f);
    if let Some(h) = r["hint"].as_str().filter(|h| h.contains(ASK_FINER)) {
        r["hint"] = json!(h.replace(ASK_FINER, PAIR_FINER));
    }
    r
}

const PAIR_FINER: &str = "A smaller --accuracy looks finer";

pub(crate) fn cmd_interfere(s: &mut Session, a: &Args) -> Result<J, InkError> {
    let target = s.doc.target(a.get("target").unwrap_or("root"));
    s.motion_over(s.doc.spans_hull())?;
    let all = match a.get("target") {
        Some(t) => s.doc.items(t)?,
        None => interfere::default_items(s)?,
    };
    let res = a.cell("res")?;
    let accuracy = match a.f64("accuracy")? {
        Some(x) if !(x > 0.0 && x.is_finite()) => return Err(InkError::msg(format!("--accuracy expects a depth above 0, got '{}'", a.get("accuracy").unwrap_or_default()))),
        Some(x) if ink::graph::wild(x) => return Err(InkError::msg(format!("--accuracy {x:e} is outside ink's range (0, or 1e-100 to 1e100 in size)"))),
        x => x,
    };
    let plan = interfere::plan(s, all, target.as_ref(), res, accuracy)?;
    if plan.planning_incomplete {
        let mut out = json!({"accuracy": n(plan.accuracy), "planning_incomplete": true, "pairs": []});
        scope_fields(&mut out, s);
        return Ok(out);
    }
    let names = param_names(s);
    let rows = Rows {
        names: &names,
        zones: plan.relations.iter().map(|r| json!([r.a, r.b])).collect(),
        kinds: plan.relations.iter().map(|r| r.kind.as_ref().map(|k| s.kind_json(k))).collect(),
        ranged: !s.ctx.p_spans.is_empty(),
    };
    let mut out = json!({"accuracy": n(plan.accuracy), "pairs_apart_by_bounding_boxes": plan.apart});
    if !plan.unsolved_items.is_empty() {
        out["unsolved_items"] = J::Array(plan.unsolved_items.iter().map(|(it, e)| json!({"item": it, "unavailable": e.message})).collect());
    }
    if !plan.unbounded_items.is_empty() {
        out["unbounded_items"] = json!(plan.unbounded_items);
    }
    if plan.boxed_apart > plan.apart {
        out["pairs_apart_by_estimated_boxes"] = json!(plan.boxed_apart - plan.apart);
    }
    scope_fields(&mut out, s);
    if let Some(note) = ink::claims::one_moment_note(&plan.one_moment) {
        out["note"] = json!(note);
    }
    ink::claims::progress(json!({"answer": out.clone()}));
    let row = |p: &Pair| pair_json(p, &rows);
    let checked = plan.run(s, res, &|p| Some(row(p)))?;
    finish_pairs(&mut out, checked.iter().map(row).collect());
    Ok(out)
}

fn finish_pairs(out: &mut J, mut pairs: Vec<J>) {
    let (mut overlaps, mut estimated_overlaps, mut estimated_holds, mut undecided, mut near) = (0, 0, 0, 0, 0);
    for r in &pairs {
        match r["status"].as_str() {
            Some("fails") => {
                overlaps += 1;
                estimated_overlaps += usize::from(r["accuracy"].is_null());
            }
            Some("holds") => {
                estimated_holds += usize::from(r["accuracy"].is_null());
                near += usize::from(r["near"]["depth"].as_f64().is_some_and(|d| d > 0.0));
            }
            Some("unknown") => undecided += 1,
            _ => unreachable!("every pair row has a status"),
        }
    }
    out["overlapping_pairs"] = json!(overlaps);
    out["undecided_pairs"] = json!(undecided);
    out["near_pairs"] = json!(near);
    if estimated_overlaps > 0 {
        out["overlapping_pairs_estimated"] = json!(estimated_overlaps);
    }
    if estimated_holds > 0 {
        out["holding_pairs_estimated"] = json!(estimated_holds);
    }
    pairs.sort_by_key(|r| match r["status"].as_str() {
        Some("fails") => 0,
        Some("unknown") => 1,
        _ => 2,
    });
    out["pairs"] = J::Array(pairs);
}

#[cfg(test)]
mod tests {
    use super::*;
    use ink::claims::Status;
    use ink::lang::answer::motion_fields;

    #[test]
    fn an_interfere_stopped_during_moving_pairs_keeps_the_pair_counts() {
        // Re-runs itself alone: the deadline is process-wide.
        const CHILD: &str = "INK_TEST_STOP_MOVING_PAIRS";
        if std::env::var_os(CHILD).is_none() {
            let result = std::process::Command::new(std::env::current_exe().unwrap())
                .args(["--exact", "cli::claims::tests::an_interfere_stopped_during_moving_pairs_keeps_the_pair_counts"])
                .env(CHILD, "1")
                .env("INK_NO_CACHE", "1")
                .output()
                .unwrap();
            let stdout = String::from_utf8_lossy(&result.stdout);
            assert!(result.status.success() && stdout.contains("1 passed"), "{stdout}{}", String::from_utf8_lossy(&result.stderr));
            return;
        }

        let src = r#"(import "std")
(t-span 0 1s)
(body block (shape (box 2 2 2)))
(body sampled (shape (grid-bake (box 2 2 2) (res 0.25))))
(assembly root
  (instance m block (at (move (* 28 (/ t 1s)) 0 1.5)))
  (instance s0 block)
  (instance s1 block (at (move 4 0 0)))
  (instance s2 block (at (move 8 0 0)))
  (instance s3 block (at (move 12 0 0)))
  (instance s4 block (at (move 16 0 0)))
  (instance s5 sampled (at (move 21 0 0)))
  (instance s6 block (at (move 24 0 0)))
  (instance s7 block (at (move 28 0 0))))"#;
        let doc = ink::lang::Doc::load_str_in(ink::registry(), src, "slide.ink", std::path::Path::new("."), &[]).unwrap();
        let (ctx, _) = doc.ctx_at(&[], 0.0).unwrap();
        let mut view = ink::lang::view::ModelView::new(doc, ctx);
        view.set_motion(view.doc.spans_hull()).unwrap();
        let (items, target) = (view.doc.items("root").unwrap(), view.doc.target("root"));
        let plan = interfere::plan(&mut view, items, target.as_ref(), None, None).unwrap();
        assert!(!plan.planning_incomplete);
        assert_eq!((plan.apart, plan.boxed_apart), (21, 28));

        let rows = Rows { names: &[], zones: vec![], kinds: vec![], ranged: false };
        let checked = plan
            .run(&mut view, None, &|p| {
                if p.items == ["root/m", "root/s5"] {
                    ink::stop::at(1.0);
                }
                None
            })
            .unwrap();
        assert!(ink::stop::reached());
        let mut answer = json!({});
        finish_pairs(&mut answer, checked.iter().map(|p| pair_json(p, &rows)).collect());
        let pairs = answer["pairs"].as_array().unwrap();
        assert_eq!(pairs.len(), 8);
        let count = |status| pairs.iter().filter(|r| r["status"] == status).count();
        assert_eq!(answer["overlapping_pairs"], count("fails"));
        assert_eq!(answer["undecided_pairs"], count("unknown"));
        assert_eq!(answer["overlapping_pairs"], 6);
        assert_eq!(answer["overlapping_pairs_estimated"], 1);
        assert_eq!(answer["undecided_pairs"], 2);
        assert_eq!(answer["near_pairs"], 0);
        assert!(pairs[6..].iter().all(|p| p["hint"] == NOT_BEGUN), "{answer}");
    }

    #[test]
    fn a_stopped_claim_says_what_the_limit_left_and_keeps_the_other_hints() {
        const DEAD: &str = "a dead point: the solve has no rate at t = 0";
        let hint = |stopped: usize, undecided: usize, own: Option<&str>| {
            let motion = ink::motion::Motion {
                steps: 2,
                undecided: (0..undecided).map(|k| (k as f64, k as f64)).collect(),
                stopped,
                ..ink::motion::Motion::none(ink::ranged::Status::Unknown, (0.0, 1.0))
            };
            let mut r = own.map_or(json!({}), |h| json!({"hint": h}));
            motion_fields(
                &mut r,
                &ink::motion::Stepped {
                    motion,
                    bound: false,
                    ranged: false,
                    rigid: false,
                    step: None,
                    basis: Some("a provider's".into()),
                    left: None,
                    left_answer: None,
                    between: None,
                },
            );
            r["hint"].as_str().unwrap_or_default().to_string()
        };
        let some = hint(2, 3, Some(DEAD));
        assert!(some.contains("stopped 2 of the 3 in motion.undecided before") && some.ends_with(&format!("The rest: {DEAD}")), "{some}");
        let bare = hint(1, 2, None);
        assert!(bare.contains("stopped 1 of the 2") && bare.contains("The others are undecided for their own reason"), "{bare}");
        let all = hint(3, 3, Some(DEAD));
        assert!(all.contains("stopped it: those in motion.undecided were not decided") && !all.contains("dead point"), "{all}");
        let many = hint(9, 10, None);
        assert!(many.contains("9 of the 10 in motion.undecided (the first 8 listed)"), "{many}");
        assert_eq!(hint(0, 3, Some(DEAD)), DEAD);
    }

    #[test]
    fn an_attained_accuracy_is_printed_with_its_scope() {
        for unbounded in [false, true] {
            let tail = if unbounded { "(- 2000 x)" } else { "1000000" };
            let src = format!(
                "(param u 1)
(fn tiny (cx cy) (max (- (abs (* (+ (- x cx) (- y cy)) .7071067811865476)) .005) (- (abs (* (- (- x cx) (- y cy)) .7071067811865476)) .005) (- (abs (- z .345)) .005)))
(fn ball (cx) (- (sqrt (+ (square (- x cx)) (square y) (square z))) 1))
(def a (min (tiny .123 .234) (ball 50) {tail}))
(def b (min (tiny 3.657 .234) (ball (+ 59 (* 1e-6 u))) {tail}))"
            );
            let doc = ink::load_str(&src, "attained", Path::new(".")).unwrap();
            let field = |name: &str| match doc.def(name).unwrap() {
                Value::Field(f, _) => *f,
                _ => panic!("{name}"),
            };
            let (a, b) = (field("a"), field("b"));
            let ctx = doc.ctx(&[], 0.0).unwrap();
            let mut v = ModelView::new(doc, ctx);
            let c = ink::claims::check(&mut v, ink::lang::Claim::Clearance(a, b, 3.5), None, ClaimOptions::default()).unwrap();
            assert_eq!(c.status, Status::Unknown, "{c:?}");
            let row = check_json(&c, &["u".into()]);
            let (key, other) = if unbounded { ("accuracy_attained_in_window", "accuracy_attained") } else { ("accuracy_attained", "accuracy_attained_in_window") };
            assert!(row[key].as_f64().is_some_and(|a| a > 0.0) && row.get(other).is_none(), "{row}");
        }
    }
}
