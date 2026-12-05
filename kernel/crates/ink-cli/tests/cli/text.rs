use crate::common::*;
use crate::mcp::Server;
use serde_json::{Value, json};

const SIGN: &str = "(import \"std\")\n\
(param name \"Ada\" (chars \"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz ,'\") (len 1 16))\n\
(param w 60)\n\
(def L (lettering name (font \"sans\" (wght 700)) 8))\n\
(def B (lettering-box L))\n\
(body sign (shape (extrude-z (lettering-2d L) 0 2)))\n\
(require fits (value (- (nth B 2) (nth B 0)) < w))\n";

fn claim<'a>(d: &'a Value, name: &str) -> &'a Value {
    d["requirements"].as_array().and_then(|a| a.iter().find(|c| c["name"] == name)).unwrap_or_else(|| panic!("no claim {name}: {}", pretty(d)))
}

#[test]
fn check_lists_a_text_param_with_what_it_allows() {
    let s = Scratch::new("text-check");
    let f = s.model("sign.ink", SIGN);
    let d = s.ink(["check", &f, "--param", "name=Grace"]).ok();
    let p = d["params"].as_array().unwrap();
    let name = p.iter().find(|p| p["name"] == "name").unwrap_or_else(|| panic!("{}", pretty(&d)));
    assert!(
        name["default"] == "Ada" && name["value"] == "Grace" && name["len"] == json!([1, 16]) && name["chars"].as_str().is_some_and(|c| c.contains("xyz ,'")),
        "{}",
        pretty(&d)
    );
    assert!(d["defs"].as_array().is_some_and(|ds| !ds.iter().any(|x| x["name"] == "name")), "a text param is a param, not a def: {}", pretty(&d));
}

#[test]
fn a_text_param_takes_any_text_it_allows() {
    let s = Scratch::new("text-assert");
    let f = s.model("sign.ink", SIGN);
    let d = s.ink(["require", &f, "--param", "name=Grace"]).any();
    assert!(d["all_yes"] == true && d["texts"] == json!({"name": "Grace"}), "{}", pretty(&d));
    let d = s.ink(["require", &f, "--param", "name=\"Lovelace, Ada\",w=200"]).any();
    assert!(d["all_yes"] == true && d["texts"]["name"] == "Lovelace, Ada", "{}", pretty(&d));
    let d = s.ink(["require", &f, "--param", "name=Augusta Ada King"]).any();
    let fits = claim(&d, "fits");
    assert!(fits["status"] == "fails" && fits["value"].as_f64().unwrap_or(0.0) > 60.0 && d["texts"]["name"] == "Augusta Ada King", "{}", pretty(&d));
}

#[test]
fn a_text_not_allowed_is_refused_saying_what_is() {
    let s = Scratch::new("text-refused");
    let f = s.model("sign.ink", SIGN);
    let m = |d: Value| d["error"]["message"].as_str().unwrap_or_default().to_string();
    let e = m(s.ink(["require", &f, "--param", "name=Grace!"]).err());
    assert!(e.contains("\"Grace!\" holds \"!\" (character 6), which name does not allow"), "{e}");
    let e = m(s.ink(["check", &f, "--param", "name=ABCDEFGHIJKLMNOPQ"]).err());
    assert!(e.contains("holds 17 characters; name holds 1 to 16"), "{e}");
    let d = s.ink(["check", &f, "--param", "w=Grace"]).err();
    assert!(m(d.clone()).contains("unknown unit 'Grace'") && d["error"]["hint"].as_str().is_some_and(|h| h.contains("w is a number param")), "{}", pretty(&d));
}

#[test]
fn an_import_gives_a_text_param_its_value() {
    let s = Scratch::new("text-import");
    s.model("sign.ink", SIGN);
    let two = s.model(
        "two.ink",
        "(import \"std\")\n(import \"sign.ink\" as s (name \"Grace\"))\n(require five (value (len (char-codes s.name)) >= 5))\n(require wide (value (- (nth s.B 2) (nth s.B 0)) > 20))\n",
    );
    let d = s.ink(["require", &two]).any();
    assert!(d["all_yes"] == true, "{}", pretty(&d));
    let d = s.ink(["require", &two, "--param", "s.name=Ann"]).any();
    assert!(claim(&d, "five")["status"] == "fails", "{}", pretty(&d));
    let bad = s.model("bad.ink", "(import \"std\")\n(import \"sign.ink\" as s (w \"wide\"))\n");
    let e = s.ink(["check", &bad]).err();
    assert!(e["error"]["message"].as_str().is_some_and(|m| m.contains("w is a number param, but this import gives it text")), "{}", pretty(&e));
}

#[test]
fn mcp_takes_a_text_param() {
    let s = Scratch::new("text-mcp");
    let f = s.model("sign.ink", SIGN);
    let mut srv = Server::start(ROOT, &s, &[]);
    let (err, d) = srv.answer(1, json!({"command": "require", "file": f, "options": {"param": ["name=\"Lovelace, Ada\"", "w=200"]}}));
    assert!(!err && d["all_yes"] == true && d["texts"]["name"] == "Lovelace, Ada", "{}", pretty(&d));
    let (err, d) = srv.answer(2, json!({"command": "check", "file": f, "options": {"param": ["name=Grace!"]}}));
    assert!(err && d.to_string().contains("does not allow"), "{}", pretty(&d));
}

#[test]
fn a_claim_is_asked_at_every_declared_case() {
    let s = Scratch::new("text-cases");
    let f = s.model(
        "cases.ink",
        "(import \"std\")\n(param n 1 (cases 2))\n\
         (def part (apply min (map (lambda (i) (move (box 2 2 2) (* i 10) 0 0)) (range n))))\n\
         (require envelope (within part (-2 -2 -2) (2 2 2)))\n",
    );
    let d = s.ink(["require", &f]).any();
    let e = claim(&d, "envelope");
    assert!(
        d["all_yes"] == false && e["status"] == "fails" && e["cases"][0]["case"] == json!({"n": 2.0}) && e["cases"][0]["status"] == "fails" && d["cases"] == json!([{"n": 2.0}]),
        "{}",
        pretty(&d)
    );
    let d = s.ink(["require", &f, "--param", "n=1"]).any();
    assert!(d["all_yes"] == true && d.get("cases").is_none(), "{}", pretty(&d));
    let t = s.model("sign.ink", &SIGN.replace("(len 1 16))", "(len 1 16) (cases \"Augusta Ada King\" \"I\"))"));
    let d = s.ink(["require", &t]).any();
    let fits = claim(&d, "fits");
    assert!(
        fits["status"] == "fails" && fits["cases"].as_array().map(Vec::len) == Some(2) && fits["cases"][0]["status"] == "fails" && fits["cases"][1]["status"] == "holds",
        "{}",
        pretty(&d)
    );
    let c = s.ink(["check", &t]).ok();
    assert!(c["params"].as_array().unwrap().iter().any(|p| p["cases"] == json!(["Augusta Ada King", "I"])), "{}", pretty(&c));
}

#[test]
fn a_text_case_is_asked_where_its_combination_allows_it() {
    let s = Scratch::new("text-case-allowed");
    let f = s.model("cap.ink", "(param maxlen 1 (cases 2))\n(param name \"A\" (len 1 maxlen) (cases \"AA\"))\n(require fits (value (len (char-codes name)) < 2))\n");
    let d = s.ink(["check", &f, "--param", "name=B"]).ok();
    assert!(d["warnings"].as_array().is_some_and(|w| w.is_empty()), "{}", pretty(&d));
    let d = s.ink(["require", &f]).any();
    let fits = claim(&d, "fits");
    assert!(fits["status"] == "fails" && d["all_proven"] == false && d["cases"] == json!([{"maxlen": 2.0}, {"maxlen": 2.0, "name": "AA"}]), "{}", pretty(&d));
    assert!(d["cases_not_allowed"] == json!([{"case": {"name": "AA"}, "why": d["cases_not_allowed"][0]["why"]}]), "{}", pretty(&d));
    assert!(d["cases_not_allowed"][0]["why"].as_str().is_some_and(|w| w.contains("holds 2 characters; name holds 1 to 1")), "{}", pretty(&d));
}

#[test]
fn a_run_at_cases_reports_each_case_and_its_load() {
    let s = Scratch::new("text-cases-progress");
    let f = s.model("sign.ink", &SIGN.replace("(len 1 16))", "(len 1 16) (cases \"Augusta Ada King\" \"I\"))"));
    let log = s.path("cases.progress");
    s.ink(["require", &f]).env("INK_PROGRESS", &log).any();
    let lines: Vec<Value> = std::fs::read_to_string(&log).unwrap().lines().map(|l| serde_json::from_str::<Value>(l).unwrap()).collect();
    let total = lines.iter().rev().find_map(|l| l["total"].as_u64());
    let done: Vec<&Value> = lines.iter().filter(|l| !l["done"].is_null()).collect();
    let loaded: Vec<&Value> = lines.iter().filter(|l| !l["loaded"].is_null()).collect();
    assert!(total == Some(3) && done.len() == 3, "one claim at its value and two cases: {lines:?}");
    assert!(done[1]["case"] == json!({"name": "Augusta Ada King"}) && done[2]["case"] == json!({"name": "I"}), "{lines:?}");
    assert!(
        loaded.len() == 2
            && loaded.iter().all(|l| l["ms"].as_f64().is_some_and(|ms| ms > 0.0))
            && loaded[0]["loaded"] == json!({"load": {"name": {"case": 1}}})
            && loaded[0]["values"] == json!({"name": "Augusta Ada King"}),
        "{lines:?}"
    );
}

#[test]
fn too_many_combinations_are_refused_however_many() {
    let s = Scratch::new("text-cases-many");
    let src: String = (0..64).map(|i| format!("(param p{i} 0 (cases 1 2))\n")).collect::<String>() + "(require ok (value p0 < 3))\n";
    let f = s.model("many.ink", &src);
    let e = s.ink(["require", &f]).err();
    assert!(e["error"]["message"].as_str().is_some_and(|m| m.contains("more than the 256 combinations")), "{}", pretty(&e));
}

#[test]
fn a_case_reading_another_param_is_its_value_at_each_combination() {
    let s = Scratch::new("text-case-reads");
    let f = s.model(
        "reads.ink",
        "(param maxlen 1 (cases 2))\n(param name \"A\" (len 1 maxlen) (cases (if (== maxlen 1) \"A\" \"AA\")))\n(require fits (value (len (char-codes name)) < 2))\n",
    );
    let d = s.ink(["require", &f]).any();
    assert!(claim(&d, "fits")["status"] == "fails" && d["cases"].as_array().is_some_and(|c| c.contains(&json!({"maxlen": 2.0, "name": "AA"}))), "{}", pretty(&d));
}

#[test]
fn a_default_a_combination_does_not_allow_is_that_combinations_refusal() {
    let s = Scratch::new("text-default-refused");
    let f = s.model("dflt.ink", "(param maxlen 2 (cases 1))\n(param name \"AA\" (len 1 maxlen) (cases \"A\"))\n(require fits (value (len (char-codes name)) <= maxlen))\n");
    let d = s.ink(["require", &f]).any();
    assert!(d["all_yes"] == true && d["cases_not_allowed"].as_array().is_some_and(|c| c.len() == 1 && c[0]["case"] == json!({"maxlen": 1.0})), "{}", pretty(&d));
    assert!(d["cases"] == json!([{"name": "A"}, {"maxlen": 1.0, "name": "A"}]), "{}", pretty(&d));
}

#[test]
fn a_combination_not_asked_leaves_the_progress_count() {
    let s = Scratch::new("text-cases-count");
    let f = s.model("cap.ink", "(param maxlen 1 (cases 2))\n(param name \"A\" (len 1 maxlen) (cases \"AA\"))\n(require fits (value (len (char-codes name)) < 3))\n");
    let log = s.path("cap.progress");
    s.ink(["require", &f]).env("INK_PROGRESS", &log).any();
    let lines: Vec<Value> = std::fs::read_to_string(&log).unwrap().lines().map(|l| serde_json::from_str::<Value>(l).unwrap()).collect();
    let total = lines.iter().rev().find_map(|l| l["total"].as_u64());
    let done = lines.iter().filter(|l| !l["done"].is_null()).count();
    assert!(total == Some(3) && done == 3, "{lines:?}");
}

#[test]
fn a_combination_is_one_load_at_its_cases_own_values() {
    let s = Scratch::new("text-case-one-load");
    let f = s.model(
        "stable.ink",
        "(param cap 1 (cases 2))\n(param name (if (== cap 1) \"A\" \"AA\") (len 1 2) (cases (if (== cap 1) \"A\" \"AA\")))\n\
         (def last (nth (char-codes name) (- cap 1)))\n(require ok (value last > 0))\n",
    );
    let log = s.path("stable.progress");
    let d = s.ink(["require", &f]).env("INK_PROGRESS", &log).any();
    assert!(d["all_yes"] == true && d["cases"].as_array().is_some_and(|c| c.contains(&json!({"cap": 2.0, "name": "AA"}))), "{}", pretty(&d));
    let lines: Vec<Value> = std::fs::read_to_string(&log).unwrap().lines().map(|l| serde_json::from_str::<Value>(l).unwrap()).collect();
    let loaded: Vec<&Value> = lines.iter().filter_map(|l| l.get("values").filter(|_| !l["loaded"].is_null())).collect();
    assert!(loaded.len() == 3 && !loaded.contains(&&json!({"cap": 2.0, "name": "A"})), "{lines:?}");
}

#[test]
fn a_refused_text_is_read_by_nothing() {
    let s = Scratch::new("text-case-refused-read");
    let f = s.model("nth.ink", "(param name \"A\" (len 1 1) (cases \"\"))\n(def first (nth (char-codes name) 0))\n(require ok (value first > 0))\n");
    let d = s.ink(["require", &f]).any();
    assert!(d["all_yes"] == true && d["cases_not_allowed"][0]["case"] == json!({"name": ""}) && d["cases"] == json!([]), "{}", pretty(&d));
}

#[test]
fn cases_on_a_param_some_combinations_declare_are_refused() {
    let s = Scratch::new("text-cases-made");
    let refused = |name: &str, src: &str, param: &str, at: &str| {
        let e = s.ink(["require", &s.model(name, src)]).err();
        let m = e["error"]["message"].as_str().unwrap_or_default();
        assert!(m.contains(&format!("{param}'s (cases ...) are refused: {param} {at}")) && m.contains("as its own file"), "{}", pretty(&e));
    };
    let here = "is declared at this combination but not at the params' values";
    refused("made.ink", "(param cap 1 (cases 2))\n(for i (range cap) (param name-$i \"A\" (cases \"AA\")))\n(require ok (value 1 > 0))\n", "name-1", here);
    let gone = "(param cap 1 (cases 0))\n(for i (range cap) (param name-$i \"A\" (cases \"AA\")))\n(require ok (value 1 > 0))\n";
    refused("gone.ink", gone, "name-0", "is declared at the params' values but not at this combination");
    let e = s.ink(["require", &s.model("gone.ink", gone)]).err();
    assert!(e["error"]["message"].as_str().is_some_and(|m| m.starts_with("at the cases {\"cap\":{\"case\":1}}: ")), "{}", pretty(&e));
    refused(
        "past.ink",
        "(param a 0 (cases 1))\n(for i (range a) (param b-$i 0 (cases 1)))\n(param name \"A\" (len 0 (if (== a 0) 1 b-0)))\n(require fits (value (if (== a 0) 0 b-0) < 1))\n",
        "b-0",
        here,
    );
    refused(
        "both.ink",
        "(param a 0 (cases 1))\n(param b 0 (cases 1))\n(for i (range (if (== (+ a b) 2) 1 0)) (param c-$i 0 (cases 1)))\n\
         (param name \"A\" (len 0 (if (== (+ a b) 2) c-0 1)))\n(require fits (value (if (== (+ a b) 2) c-0 0) < 1))\n",
        "c-0",
        here,
    );
    let f = s.model("plain.ink", "(param cap 1 (cases 2))\n(for i (range cap) (param w-$i 1))\n(require ok (value (if (== cap 1) 0 w-1) < 1))\n");
    let d = s.ink(["require", &f]).any();
    assert!(claim(&d, "ok")["status"] == "fails" && d["cases"] == json!([{"cap": 2.0}]), "{}", pretty(&d));
}

#[test]
fn a_param_with_more_cases_at_a_combination_is_refused() {
    let s = Scratch::new("text-cases-count");
    for (name, src) in [
        (
            "count.ink",
            "(param a 0 (cases 1))\n(for i (range (if (== a 0) 1 0)) (param b-$i 0 (cases 1)))\n(for i (range (if (== a 1) 1 0)) (param b-$i 0 (cases 1 2)))\n(require ok (value b-0 < 2))\n",
        ),
        (
            "text.ink",
            "(param a 0 (cases 1))\n(for i (range (if (== a 0) 1 0)) (param b-$i \"A\" (cases \"BB\")))\n(for i (range (if (== a 1) 1 0)) (param b-$i \"A\" (cases \"BB\" \"CCC\")))\n\
             (require ok (value (len (char-codes b-0)) < 3))\n",
        ),
    ] {
        let e = s.ink(["require", &s.model(name, src)]).err();
        let m = e["error"]["message"].as_str().unwrap_or_default();
        assert!(m.starts_with("at the cases {\"a\":{\"case\":1}}: b-0 declares 2 cases at this combination but 1 at the params' values"), "{}", pretty(&e));
    }
    let fewer = "(param a 0 (cases 1))\n(for i (range (if (== a 0) 1 0)) (param b-$i 0 (cases 1 2)))\n(for i (range (if (== a 1) 1 0)) (param b-$i 0 (cases 1)))\n(require ok (value b-0 < 3))\n";
    let e = s.ink(["require", &s.model("fewer.ink", fewer)]).err();
    assert!(e["error"]["message"].as_str().is_some_and(|m| m.contains("b-0 declares 1 case at this combination but 2 at the params' values")), "{}", pretty(&e));
}

#[test]
fn the_combinations_are_the_product_of_the_cases() {
    let s = Scratch::new("text-cases-product");
    let f = s.model("prod.ink", "(param a 0 (cases 1 2))\n(param b 0 (cases 1))\n(param c \"A\" (cases \"BB\"))\n(require ok (value (* a b (len (char-codes c))) < 4))\n");
    let d = s.ink(["require", &f]).any();
    let cases = d["cases"].as_array().unwrap();
    let mut seen: Vec<String> = cases.iter().map(Value::to_string).collect();
    seen.sort();
    seen.dedup();
    assert!(cases.len() == 11 && seen.len() == 11 && cases[0..4].iter().all(|c| c.as_object().unwrap().len() == 1), "{}", pretty(&d));
    let ok = claim(&d, "ok");
    let failing: Vec<&Value> = ok["cases"].as_array().unwrap().iter().filter(|c| c["status"] == "fails").map(|c| &c["case"]).collect();
    assert!(ok["status"] == "fails" && failing == [&json!({"a": 2.0, "b": 1.0, "c": "BB"})], "{}", pretty(&d));
    let many = format!("(param a 0 (cases {}))\n(require ok (value a > -1))\n", (1..=257).map(|i| i.to_string()).collect::<Vec<_>>().join(" "));
    let e = s.ink(["require", &s.model("many.ink", &many)]).err();
    assert!(e["error"]["message"].as_str().is_some_and(|m| m.contains("more than the 256 combinations")), "{}", pretty(&e));
}

#[test]
fn a_claim_made_only_at_a_case_is_reported() {
    let s = Scratch::new("text-claims-made");
    let f = s.model("made.ink", "(param cap 1 (cases 2))\n(for i (range cap) (require fits-$i (value i < 1)))\n");
    let log = s.path("made.progress");
    let d = s.ink(["require", &f]).env("INK_PROGRESS", &log).any();
    let one = claim(&d, "fits-1");
    assert!(d["all_yes"] == false && one["status"] == "fails" && one["at_values"] == false && one["cases"][0]["case"] == json!({"cap": 2.0}), "{}", pretty(&d));
    let lines: Vec<Value> = std::fs::read_to_string(&log).unwrap().lines().map(|l| serde_json::from_str::<Value>(l).unwrap()).collect();
    let total = lines.iter().rev().find_map(|l| l["total"].as_u64());
    let done = lines.iter().filter(|l| !l["done"].is_null()).count();
    assert!(total == Some(3) && done == 3, "{lines:?}");
}

#[test]
fn a_refusal_in_an_import_is_its_combinations() {
    let s = Scratch::new("text-cases-import");
    s.model("child.ink", "(param cap 2 (cases 1))\n(param name \"A\" (len 1 cap) (cases \"A\"))\n(require ok (value (len (char-codes name)) <= cap))\n");
    let parent = s.model("parent.ink", "(import \"child.ink\" as c (name \"AA\"))\n");
    let d = s.ink(["require", &parent, "--imports"]).any();
    assert!(d["all_yes"] == true && d["cases_not_allowed"].as_array().is_some_and(|c| c.iter().any(|x| x["case"] == json!({"c.cap": 1.0}))), "{}", pretty(&d));
}

#[test]
fn a_claim_made_at_a_case_is_a_claim_checked() {
    let s = Scratch::new("text-cases-only-claim");
    let f = s.model("only.ink", "(param a 0 (cases 1))\n(for i (range a) (require extra-$i (value 1 < 0)))\n");
    let d = s.ink(["require", &f]).any();
    assert!(d["all_yes"] == false && d.get("no_claims").is_none() && claim(&d, "extra-0")["status"] == "fails", "{}", pretty(&d));
}

const SLOW_CASES: &str = "(import \"std\")\n(param fine 1 (cases 0.15 0.14 0.13 0.12))\n\
(def L (lettering \"INK\" (font \"sans\") 20))\n\
(def g (fold min inf (map (lambda (k) (redistance (extrude-z (- (lettering-2d L) (* k 0.01)) 0 2) (res fine))) (range 4))))\n\
(body sign (shape g))\n(require tall (value 20 > 1))\n";

#[test]
fn a_slow_load_stops_at_the_time_limit() {
    let s = Scratch::new("text-load-limit");
    let f = s.model("slow.ink", SLOW_CASES);
    let (at, (e, cpu)) = once_the_work_runs(0.5, |at| {
        let (limit, stop) = stop_at(at);
        let (e, cpu) = s.ink(["require", &f, "--param", "fine=0.12"]).env("INK_NO_CACHE", "1").env("INK_DEADLINE", limit).cpu_past(stop);
        (e["error"]["at"]["line"].as_u64().is_some_and(|l| l >= 4), (e, cpu))
    });
    assert!(
        cpu < PAST_CPU_S && e["ok"] == false && e["stopped"] == true && e["error"]["message"].as_str().is_some_and(|m| m.contains("time limit")) && e["error"]["at"]["line"] == 4,
        "{cpu:.2} CPU s past the stop at {at} s: {}",
        pretty(&e)
    );
}

#[test]
#[ignore = "slow: owed for a change to time limits in a load (grid-bake, INK_DEADLINE)"]
fn a_grid_baked_past_the_time_limit_stops_the_load() {
    let s = Scratch::new("bake-limit");
    let f = s.model("bake.ink", "(import \"std\")\n(def g (grid-bake (sphere 5) (res 0.05)))\n(body b (shape g))\n");
    let load = |stop: Option<f64>| {
        let mut c = s.ink(["check", &f, "--load"]).env("INK_NO_CACHE", "1");
        if let Some(at) = stop {
            c = c.env("INK_DEADLINE", stop_in(at));
        }
        let t0 = std::time::Instant::now();
        let d = c.any();
        (d, t0.elapsed().as_secs_f64())
    };
    let quickest = || {
        (0..3)
            .map(|_| {
                let (d, t) = load(None);
                assert!(d["ok"] == true, "{}", pretty(&d));
                t
            })
            .fold(f64::INFINITY, f64::min)
    };
    for share in STOP_SHARES {
        let mut timed = 0;
        let (best, d) = loop {
            let best = quickest();
            let (d, _) = load(Some(share * best));
            timed += 1;
            let before = d["error"]["at"]["line"].as_u64().is_some_and(|l| l < 2);
            let after = d["ok"] == true && d["stopped"] != true;
            if !(before || after) || timed == 3 {
                break (best, d);
            }
        };
        assert!(d["ok"] == false && d["stopped"] == true && d["error"]["at"]["line"] == 2, "stopped at {share} of {best:.2} s: {}", pretty(&d));
    }
}

const STOP_SHARES: [f64; 2] = [0.15, 0.25];

#[test]
#[ignore = "slow: owed for a change to time limits in a load (cases)"]
fn cases_past_the_time_limit_are_not_loaded_and_said() {
    let s = Scratch::new("text-cases-limit");
    let f = s.model("slow.ink", SLOW_CASES);
    let (at, (d, cpu)) = once_the_work_runs(2.0, |at| {
        let (limit, stop) = stop_at(at);
        let (d, cpu) = s.ink(["require", &f]).env("INK_NO_CACHE", "1").env("INK_DEADLINE", limit).cpu_past(stop);
        (d["ok"] == true, (d, cpu))
    });
    let tall = claim(&d, "tall");
    let cases = tall["cases"].as_array().map_or(&[][..], Vec::as_slice);
    assert!(
        cpu < PAST_CPU_S
            && d["stopped"] == true
            && d["cases_not_loaded"].as_array().is_some_and(|c| !c.is_empty() && c.len() == cases.len() - d["cases"].as_array().map_or(0, Vec::len))
            && tall["status"] == "unknown"
            && d["all_yes"] == false
            && cases.iter().any(|c| c["hint"].as_str().is_some_and(|h| h.contains("time limit"))),
        "{cpu:.2} CPU s past the stop at {at} s: {}",
        pretty(&d)
    );
}
