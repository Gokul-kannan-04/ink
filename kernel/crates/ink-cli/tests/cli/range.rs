use crate::common::*;
use crate::mcp::Server;
use serde_json::{Value, json};

const SQUARE: &str = "(def f (polygon (vec (vec 0 0) (vec s 0) (vec s s) (vec 0 s))))
(def p (/ s 2))
(require reported-outside (disjoint (probe p p 0) f))
(require drawn-inside (subset (probe p p 0) (max (- 0 x) (- x s) (- 0 y) (- y s))))
";

fn outside(d: &Value, what: &str) {
    let all = d["requirements"].as_array().unwrap();
    assert!(
        !all.is_empty() && all.iter().all(|a| a["status"] == "unknown" && a["unavailable"].as_str().is_some_and(|u| u.contains(what) && u.contains("outside ink's range"))),
        "{what}: {}",
        pretty(d)
    );
}

#[test]
fn a_number_outside_the_range_is_seen_however_it_is_made() {
    let s = Scratch::new("range-numbers");
    s.model("numbers.json", r#"{"s": 1e-170, "one": 1}"#);
    let square = |name: &str, def: &str| s.model(name, &format!("(import \"std\")\n{def}\n{SQUARE}"));
    for (name, def) in [
        ("literal.ink", "(def s 1e-170)"),
        ("product.ink", "(def s (* 1e-85 1e-85))"),
        ("exp.ink", "(def s (exp -391.4394658089878))"),
        ("json.ink", "(def s (get (read-json \"numbers.json\") \"s\"))"),
    ] {
        outside(&s.ink(["require", &square(name, def)]).any(), "e-17");
    }
    let d = s.ink(["require", &square("one.ink", "(def s (get (read-json \"numbers.json\") \"one\"))")]).any();
    assert!(verdict(&d["requirements"][0]) == "fails" && verdict(&d["requirements"][1]) == "holds", "{}", pretty(&d));
    let param = s.model("param.ink", &format!("(import \"std\")\n(param s 1)\n{SQUARE}"));
    for v in ["s=1e-170", "s=1e-170:1e-170"] {
        outside(&s.ink(["require", &param, "--param", v]).any(), "e-170");
    }
    let scaled = s.model(
        "scaled.ink",
        "(import \"std\")
(def s (* 1e-85 1e-85))
(def tiny (polygon (vec (vec 0 0) (vec s 0) (vec s s) (vec 0 s))))
(def f (max (scale tiny (/ 1 s)) (slab-z -1 1)))
(require outside (disjoint (probe 0.5 0.5 0) f))
(require inside (subset (probe 0.5 0.5 0) f))
(require empty (empty f))",
    );
    outside(&s.ink(["require", &scaled]).any(), "1e-170");
    let band = s.model("band.ink", "(param s 0 (tol (* 1e60 1e60) (* 2 1e60 1e60)))\n(require positive (value s > 0))");
    outside(&s.ink(["require", &band]).any(), "e119");
    let plain = s.model("plain.ink", "(param s 1)\n(require positive (value s > 0))");
    outside(&s.ink(["require", &plain, "--param", "s=1e-170"]).any(), "param 's' is 1e-170");
    outside(&s.ink(["require", &plain, "--param", "s=1e-170:1"]).any(), "param 's' ranges to 1e-170");
    assert!(verdict(&s.ink(["require", &plain, "--param", "s=1e-90:2e-90"]).any()["requirements"][0]) == "holds");
    let norm = s.model("norm.ink", "(import \"std\")\n(require five (value (norm2-up 3 4) >= 5))");
    assert!(verdict(&s.ink(["require", &norm]).any()["requirements"][0]) == "holds");
    let mut srv = Server::start(ROOT, &s, &[]);
    let (err, c) = srv.answer(2, json!({"command": "require", "file": param, "options": {"param": ["s=1e-170"]}}));
    assert!(!err, "{}", pretty(&c));
    outside(&c, "e-170");
}

#[test]
fn a_tiny_or_huge_value_claim_is_decided_in_range_and_says_why_outside() {
    let s = Scratch::new("range-value-claims");
    let ask = |claim: &str| s.ink(["require", &s.model("claim.ink", &format!("(require x (value {claim}))"))]).any();
    for claim in ["1e-100N > -1e9N", "-1e-100N < 1e100N", "1e100N > 1e-100N", "(* 1e-99N 1e-99 1e-99) > 0N", "(* 1e99N 1e99 1e99) > -1e-100N"] {
        let d = ask(claim);
        assert!(verdict(&d["requirements"][0]) == "holds", "{claim}: {}", pretty(&d));
    }
    for (claim, what) in [
        ("1e-200N > -1e9N", "the number 1e-200"),
        ("1e-300N > -1e9N", "the number 1e-300"),
        ("5e-324N > -1e9N", "the number 5e-324"),
        ("1e300N > -1e-9N", "the number 1e300"),
        ("(* 1e-99N 1e-99 1e-99 1e-99) > -1e9N", "an underflow"),
        ("(* 1e99N 1e99 1e99 1e99) > 0N", "an overflow"),
    ] {
        outside(&ask(claim), what);
    }
}

#[test]
fn every_command_that_proves_refuses_outside_the_range() {
    let s = Scratch::new("range-commands");
    let far = |name: &str, at: &str| s.model(name, &format!("(import \"std\")\n(body a (shape (sphere 1)))\n(body b (shape (move (sphere 1) {at} 0 0)))"));
    let (f, near) = (far("far.ink", "1e12"), far("near.ink", "100"));
    for cmd in [vec!["distance", f.as_str(), "--a", "a", "--b", "b"], vec!["bounds", f.as_str()]] {
        let d = s.ink(&cmd).err();
        assert!(d["error"]["message"].as_str().is_some_and(|m| m.contains("a coordinate 1")), "{cmd:?}: {}", pretty(&d));
    }
    let d = s.ink(["distance", &near, "--a", "a", "--b", "b"]).ok();
    let (lo, hi) = (d["distance"]["lower_proven"].as_f64().unwrap(), d["distance"]["upper_witness"].as_f64().unwrap());
    assert!(lo <= 98.0 && 98.0 <= hi, "{}", pretty(&d));
    let b = s.ink(["bounds", &near]).ok();
    let t = b["targets"].as_array().unwrap().iter().find(|t| t["target"] == "b").unwrap();
    assert!(t["min"][0].as_f64().unwrap() <= 99.0 && t["max"][0].as_f64().unwrap() >= 101.0, "{}", pretty(&b));
    let pair = |name: &str, head: &str, at: &str| {
        s.model(
            name,
            &format!(
                "(import \"std\")\n{head}\n(body ball (shape (sphere 1)))\n(assembly root (instance a ball (at (move {at} 0 0))) (instance b ball (at (move (+ {at} 5) 0 0))))"
            ),
        )
    };
    for (m, what) in [(pair("tiny.ink", "(def metadata 1e-200)", "0"), "1e-200"), (pair("far-pair.ink", "", "1e12"), "a coordinate 1")] {
        let d = s.ink(["interfere", &m]).err();
        assert!(d["error"]["message"].as_str().is_some_and(|e| e.contains(what)), "{what}: {}", pretty(&d));
    }
    let apart = pair("apart.ink", "", "0");
    let d = s.ink(["interfere", &apart, "--res", "0.001"]).ok();
    assert!(d["pairs_apart_by_bounding_boxes"] == 1, "{}", pretty(&d));
    let d = s.ink(["interfere", &apart, "--res", "1e-7"]).err();
    assert!(d["error"]["message"].as_str().is_some_and(|e| e.contains("a length of 1e-7")), "{}", pretty(&d));
    let r = s.model("range.ink", "(import \"std\")\n(require r (range x -2 2 (box 2 2 2)))");
    outside(&s.ink(["require", &r, "--res", "1e-7"]).any(), "a length of 1e-7");
}

#[test]
fn a_value_computed_from_params_or_t_is_judged_where_floats_lose_it() {
    let s = Scratch::new("range-computed");
    let ask = |name: &str, src: &str, extra: &[&str]| {
        let m = s.model(name, src);
        s.ink(["require", m.as_str()].into_iter().chain(extra.iter().copied())).any()
    };
    let holds = |d: &Value| d["requirements"].as_array().is_some_and(|a| !a.is_empty() && a.iter().all(|c| verdict(c) == "holds"));
    for head in ["(def p 1e-85)", "(param p 1e-85)", "(param p 1e85)", "(param p 1e-85 (tol 0 1e-86))"] {
        let d = ask("square.ink", &format!("{head}\n(require positive (value (* p p) > 0))"), &[]);
        assert!(holds(&d), "{head}: {}", pretty(&d));
    }
    for head in ["(def p 1e-85)", "(param p 1e-85)"] {
        outside(&ask("fourth.ink", &format!("{head}\n(require positive (value (* p p p p) > 0))"), &[]), "outside ink's range");
    }
    for span in ["1e-85s 2e-85s", "1e85s 2e85s"] {
        let d = ask("t-square.ink", &format!("(t-span {span})\n(require positive (value (* (/ t 1s) (/ t 1s)) > 0))"), &[]);
        assert!(holds(&d), "{span}: {}", pretty(&d));
    }
    outside(&ask("t-tiny.ink", "(t-span 1e-170s 2e-170s)\n(require positive (value t > 0s))", &[]), "1e-170");
    outside(&ask("moment.ink", "(require positive (value t > 0s))", &["--t", "1e-170"]), "the moment 1e-170");
    for p in ["1e85", "p"] {
        let d = ask("std.ink", &format!("(import \"std\")\n(param p 1e85)\n(require positive (value (distance (vec {p} 0) (vec 0 0)) > 0))"), &[]);
        assert!(holds(&d), "{p}: {}", pretty(&d));
    }
    let axis = "(import \"std\")\n(param axis 1e-81)\n(t-span 0 1s)\n(body a (shape (move (sphere 1) 100 0 0)))\n(body b (shape (move (sphere 1) 123.5 0 0)))
(assembly root (instance a a (at (axes (origin 0 0 0) (x (* 1.8 axis axis) 0 0) (z 0 0 1)) (move (* 0.1 (/ t 1s)) 0 0))) (instance b b))
(require apart (disjoint (shape-of root/a) (shape-of root/b)))";
    assert!(holds(&ask("axis.ink", axis, &[])));
}

#[test]
fn a_witness_shows_its_value_within_what_is_proven_there() {
    let s = Scratch::new("range-witness");
    let ask = |name: &str, claim: &str| {
        let m = s.model(name, &format!("(import \"std\")\n(param p 1.7 (tol -0.125 0.125))\n(require c (value (mod p 0.1) {claim}))\n"));
        s.ink(["require", m.as_str()]).any()
    };
    let d = ask("big.ink", "> 0.2");
    let r = &d["requirements"][0];
    let (v, b) = (r["value"].as_f64().unwrap(), r["value_bounds"].as_array().unwrap());
    let (lo, hi) = (b[0].as_f64().unwrap(), b[1].as_f64().unwrap());
    assert!(
        r["status"] == "fails" && r["params"]["p"] == 1.7 && v == -2.220446049250313e-16 && lo > -1e-15 && hi > 0.0999 && hi <= 0.2 && (lo..=hi).contains(&v),
        "{}",
        pretty(&d)
    );
    let d = ask("neg.ink", "< 0");
    let r = &d["requirements"][0];
    let v = r["value"].as_f64().unwrap();
    assert!(r["status"] == "fails" && r["params"]["p"] != 1.7 && v > 0.0, "{}", pretty(&d));
}

#[test]
fn stds_own_numbers_lend_no_exemption() {
    let s = Scratch::new("range-owned");
    let m = s.model(
        "owned.ink",
        "(import \"std\")
(def s (* (* (norm2-up 0 0) 1e100) 1e54))
(require positive (value s > 0))
(def f (scale (box s s s) (/ 1 s)))
(require inside (subset (probe 0 0 0) f))
(require outside (disjoint (probe 1 0 0) f))
(require empty (empty f))",
    );
    outside(&s.ink(["require", &m]).any(), "outside ink's range");
}

#[test]
fn a_moving_probe_reads_its_fixed_coordinates_as_space() {
    let s = Scratch::new("range-probe");
    let ask = |name: &str, src: &str| statuses(&s.ink(["require", &s.model(name, src)]).any());
    let claims = "(require inside (subset (probe t p 0) f))\n(require outside (disjoint (probe t p 0) f))";
    for (name, outside, src) in [
        ("cancel.ink", true, "(param p 0.5)\n(def f (- (- (+ 1e16 y) 1e16) 0.25))"),
        ("tiny.ink", true, "(param p 2)\n(def s (* 1e-100 1e-100))\n(def f (- (/ (sqrt (square (* s y))) s) 1))"),
        ("cancel-bounded.ink", true, "(t-span 0 1s)\n(param p 0.5)\n(def f (max (- (- (+ 1e16 y) 1e16) 0.25) (box 10 10 10)))"),
        ("tiny-bounded.ink", true, "(t-span 0 1s)\n(param p 2)\n(def s (* 1e-100 1e-100))\n(def f (max (- (/ (sqrt (square (* s y))) s) 1) (box 10 10 10)))"),
        ("huge-bounded.ink", false, "(t-span 0 1s)\n(param p 0.5)\n(def s (* 1e100 1e100))\n(def f (max (- (/ (sqrt (square (* s y))) s) 1) (box 10 10 10)))"),
        ("computed-cancel.ink", true, "(t-span 0 1s)\n(param p 0.5)\n(def s (* 1e100 1e100))\n(def f (max (- (- (+ s y) s) 0.25) (box 10 10 10)))"),
    ] {
        let v = ask(name, &format!("(import \"std\")\n{src}\n{claims}"));
        let (wrong_in, wrong_out) = if outside { ("holds", "fails") } else { ("fails", "holds") };
        assert!(v["inside"] != wrong_in && v["outside"] != wrong_out, "{name}: {v:?}");
    }
    let v = ask("literal-cancel.ink", &format!("(import \"std\")\n(t-span 0 1s)\n(param p 0.5)\n(def f (max (- (- (+ 1e200 y) 1e200) 0.25) (box 10 10 10)))\n{claims}"));
    assert!(v["inside"] == "unknown" && v["outside"] == "unknown", "{v:?}");
    let v = ask("ordinary.ink", &format!("(import \"std\")\n(t-span 0 1s)\n(param p 0.5)\n(def f (max (- y 0.25) (box 10 10 10)))\n{claims}"));
    assert!(v["inside"] == "fails" && v["outside"] == "holds", "{v:?}");
    outside(&s.ink(["require", &s.model("overflow.ink", "(param p 1e100)\n(require positive (value (/ (* p p p p) (* p p p p)) > 0))")]).any(), "outside ink's range");
}

#[test]
fn a_value_floats_cannot_carry_says_why_however_it_is_reached() {
    let s = Scratch::new("range-nonfinite");
    let ask = |name: &str, src: &str, extra: &[&str]| {
        let m = s.model(name, src);
        s.ink(["require", m.as_str()].into_iter().chain(extra.iter().copied())).any()
    };
    let gap = "(value (- (exp (+ 1000 (/ t 1s))) (exp (+ 1001 (/ t 1s)))) > 0)";
    for (name, src, extra, what) in [
        ("moment.ink", format!("(require x {gap})"), vec!["--t", "1"], "an overflow"),
        ("before.ink", format!("(require x {gap})"), vec!["--t", "-2000"], "an underflow"),
        ("span.ink", format!("(t-span 0s 1s)\n(require x {gap})"), vec![], "an overflow"),
        ("band.ink", "(param p 1e-99 (tol -1e-100 1e-100))\n(require x (value (* p p p p) > 0))".into(), vec![], "a step of this value reaches"),
        ("cancel.ink", "(require x (value (- (* 1e99 1e99 1e99) (* 1e99 1e99 1e99)) > -1))".into(), vec![], "floats carry this value only to"),
    ] {
        outside(&ask(name, &src, &extra), what);
    }
    for (name, src, t) in [
        ("fine.ink", "(require x (value (- (exp (* 2 (/ t 1s))) (exp (* 3 (/ t 1s)))) < 0))", "1"),
        // At t = 0 the select takes the second branch: its untaken overflowing branch is no reason to refuse,
        // even when the chosen branch reads a ranged parameter.
        ("dead.ink", "(require x (value (select (/ t 1s) (exp (+ 1000 (/ t 1s))) 1) > 0))", "0"),
        ("dead-ranged.ink", "(param p 1 (tol -0.1 0.1))\n(require x (value (select (/ t 1s) (exp (+ 1000 (/ t 1s))) p) > 0))", "0"),
    ] {
        let d = ask(name, src, &["--t", t]);
        assert!(verdict(&d["requirements"][0]) == "holds", "{name}: {}", pretty(&d));
    }
}

#[test]
fn guaranteed_numbers_are_written_exactly() {
    let s = Scratch::new("range-exact");
    let m = s.model("accuracy.ink", "(require tolerant (value 1.00000000002 <= 0) (accuracy 1.00000000004))");
    let d = s.ink(["require", &m]).any();
    assert!(d["requirements"][0]["accuracy"].as_f64() == Some(1.00000000004), "{}", pretty(&d));
    let m = s.model("sampled.ink", "(import \"std\")\n(def sampled (grid-bake (sphere 1) (res 0.2)))\n(body sample (shape sampled))\n(require a (subset (probe 0 0 0) sampled))");
    let c = s.ink(["check", &m]).ok();
    let found = |v: &Value| -> Vec<f64> {
        let mut out = Vec::new();
        let mut stack = vec![v];
        while let Some(v) = stack.pop() {
            match v {
                Value::Object(o) => o.iter().for_each(|(k, x)| if k == "error_bound" { out.extend(x.as_f64()) } else { stack.push(x) }),
                Value::Array(a) => stack.extend(a),
                _ => {}
            }
        }
        out
    };
    let bounds = found(&c);
    assert!(!bounds.is_empty() && bounds.iter().all(|&b| b > 0.1732051429), "{bounds:?}: {}", pretty(&c));
}

#[test]
fn interfere_judges_the_span_asked_and_its_contact_zones() {
    let s = Scratch::new("range-interfere-guard");
    let slow = s.model(
        "time-range-guard.ink",
        "(import \"std\")\n(body ball (shape (sphere 1)))\n(assembly root (instance a ball) (instance b ball (at (move (+ 5 (* 1e-100mm/s t)) 0 0))))\n",
    );
    let zone = "(import \"std\")\n(param u 1e-100)\n(body block (shape (box 10 10 10)))\n(assembly root (instance a block)";
    let underflow_zone = s.model("underflow-zone.ink", &format!("{zone} (instance b block (at (move 7 0 0))) (contact a b (move (box 40 40 40) (* u u u u) 0 0)))\n"));
    let underflow_body = s.model("underflow-body.ink", &format!("{zone} (instance b block (at (move (+ 7 (* u u u u)) 0 0))) (contact a b (box 40 40 40)))\n"));
    let in_range = s.model("in-range-zone.ink", &format!("{zone} (instance b block (at (move 7 0 0))) (contact a b (move (box 40 40 40) (* u 1e50) 0 0)))\n"));
    let refused: [(&str, Vec<&str>, &str); 5] = [
        ("an end of --t-span above 1e100", vec!["--t-span", "0:1e101"], "the moment 1e101 s is outside ink's range"),
        ("an end of --t-span below 1e-100", vec!["--t-span", "0:1e-170"], "the moment 1e-170 s is outside ink's range"),
        ("--t above 1e100", vec!["--t", "1e101"], "the moment 1e101 s is outside ink's range"),
        ("a zone's underflow", vec![], "an underflow"),
        ("a placement's underflow", vec![], "an underflow"),
    ];
    let files = [&slow, &slow, &slow, &underflow_zone, &underflow_body];
    let mut srv = Server::start(ROOT, &s, &[]);
    for (id, ((what, args, why), file)) in refused.iter().zip(files).enumerate() {
        let mut cli = vec!["interfere", file.as_str()];
        cli.extend(args);
        let e = s.ink(&cli).err();
        assert!(e["error"]["message"].as_str().is_some_and(|m| m.contains(why)), "{what}: {}", pretty(&e));
        let options: serde_json::Map<String, Value> = args.chunks(2).map(|kv| (kv[0].trim_start_matches("--").to_string(), json!(kv[1]))).collect();
        let (err, c) = srv.call(id as u64 + 1, json!({"command": "interfere", "file": file, "options": options}));
        let t = c[0]["text"].as_str().unwrap_or_default();
        assert!(err && t.contains(why), "{what}, over MCP: {t}");
    }
    let d = s.ink(["interfere", &slow, "--t-span", "0:1"]).ok();
    assert!(d["pairs_apart_by_bounding_boxes"] == 1, "{}", pretty(&d));
    let d = s.ink(["interfere", &in_range]).ok();
    assert!(d["overlapping_pairs"] == 0 && d["pairs"][0]["status"] == "holds" && d["pairs"][0]["accuracy"] == 0.05, "{}", pretty(&d));
}
