use crate::commands::num as f;
use crate::common::*;
use serde_json::Value;
use std::collections::BTreeMap;

fn sc(tag: &str) -> Scratch {
    Scratch::new(&format!("asm-{tag}"))
}

fn run(s: &Scratch, args: &[&str]) -> Value {
    s.ink(args).ok()
}

fn refused(s: &Scratch, args: &[&str]) -> Value {
    s.ink(args).err()
}

fn msg(d: &Value) -> &str {
    d["error"]["message"].as_str().unwrap_or("")
}

fn nums(v: &Value) -> Vec<f64> {
    v.as_array().map_or(vec![], |a| a.iter().map(f).collect())
}

fn strs(v: &Value) -> Vec<String> {
    v.as_array().map_or(vec![], |a| a.iter().map(|x| x.as_str().unwrap_or("?").to_string()).collect())
}

fn warnings(d: &Value, needle: &str) -> Vec<String> {
    strs(&d["warnings"]).into_iter().filter(|w| w.contains(needle)).collect()
}

fn short(s: &Scratch, args: &[&str]) -> BTreeMap<String, String> {
    let mut a = vec!["require"];
    a.extend_from_slice(args);
    statuses(&run(s, &a)).into_iter().map(|(k, v)| (k.rsplit('/').next().unwrap().to_string(), v)).collect()
}

fn failed(s: &Scratch, args: &[&str]) -> Vec<String> {
    short(s, args).into_iter().filter(|(_, v)| v != "holds").map(|(k, _)| k).collect()
}

fn map<const N: usize>(kv: [(&str, &str); N]) -> BTreeMap<String, String> {
    kv.into_iter().map(|(k, v)| (k.to_string(), v.to_string())).collect()
}

fn pairs(d: &Value) -> BTreeMap<String, String> {
    d["pairs"].as_array().unwrap().iter().map(|p| (strs(&p["pair"]).iter().map(|q| q.rsplit('/').next().unwrap().to_string()).collect::<Vec<_>>().join("~"), verdict(p))).collect()
}

fn full_pairs(d: &Value) -> BTreeMap<String, String> {
    d["pairs"].as_array().unwrap().iter().map(|p| (strs(&p["pair"]).join("~"), verdict(p))).collect()
}

#[test]
fn check_flags_a_construction_hidden_inside_another_not_a_narrow_groove() {
    let s = sc("hidden");
    let hid = s.model(
        "hidden.ink",
        "(import \"std\")\n(def block (box 20 20 20))\n(def boss (move (sphere 3) 2 0 0))\n\
        (def hole (move (cylinder-z 2 40) 5 0 0))\n(body b (shape (subtract (min block boss) hole)))\n",
    );
    let w = warnings(&run(&s, &["check", &hid]), "forms none");
    assert!(w.len() == 1 && w[0].contains("'boss'"), "{w:?}");
    let groove = s.model(
        "groove.ink",
        "(import \"std\")\n(body bar (shape (subtract (move (box 400 12 8) 200 0 4)\n\
        \x20 (tag groove (move (cylinder-x 1.1 402) 200 6.45 5.75)))))\n",
    );
    let w = warnings(&run(&s, &["check", &groove]), "forms none");
    assert!(w.is_empty(), "{w:?}");
}

#[test]
#[ignore = "slow: owed for a change to check's unseen-name search"]
fn check_says_where_it_sought_a_name_it_did_not_see_and_bounds_nothing() {
    let s = sc("unseen");
    let f = s.model("cubed.ink", "(import \"std\")\n(body b (shape (tag cube (pow (box 10 10 10) 3))))\n");
    let w = warnings(&run(&s, &["check", &f]), "was not seen forming");
    assert!(w.len() == 1 && w[0].contains("'cube'") && w[0].contains("where it was sought") && w[0].contains("cells") && !w[0].contains("narrower"), "{w:?}");
}

#[test]
fn check_judges_a_moving_bodys_names_over_its_motion() {
    let s = sc("swung");
    let f = s.model(
        "swung.ink",
        "(import \"std\")\n(t-span 0 1s)\n(def u (* 2 (sin (* 0.2 y))))\n(def k (sin (* 360deg/s t)))\n\
        (def buried (move (sphere 2) 0 0 (* 2 k)))\n\
        (body b (shape (min (warp (box 40 20 10) (- x (* k u)) y z) buried)))\n",
    );
    let out = run(&s, &["check", &f]);
    let w = warnings(&out, "'u'");
    assert!(w.is_empty(), "{w:?}");
    let w = warnings(&out, "forms none");
    assert!(w.len() == 1 && w[0].contains("'buried'"), "{w:?}");
}

#[test]
fn check_says_how_a_density_it_measured_settled() {
    let s = sc("unsettled");
    let f = s.model(
        "plate.ink",
        "(import \"std\")\n(body plate (shape (max (box 60 60 1) (* (sin (* 20 x)) (sin (* 20 y))))))\n(body block (shape (move (box 10 10 10) 0 0 20)))\n\
        (assembly inner (attr mass 27g) (instance p plate))\n(assembly root (attr mass 100g) (instance i inner) (instance b block))\n",
    );
    let d = run(&s, &["check", &f]);
    let asm = |name: &str| d["assemblies"].as_array().unwrap().iter().find(|a| a["name"] == name).unwrap()["mass"].clone();
    let (inner, root) = (asm("inner"), asm("root"));
    assert!(inner["met"] == true && inner["unsettled"]["inner.mass-density"].as_str().is_some_and(|w| w.contains("not measured to")), "{}", pretty(&inner));
    assert_eq!(root["met"], true, "{}", pretty(&root));
}

#[test]
fn a_void_count_stops_at_the_calls_time_limit() {
    let s = sc("voids-deadline");
    let f = s.model(
        "sealed.ink",
        "(import \"std\")\n(body sealed (shape (min (subtract (move (box 100 100 100) 0 0 50) (move (box 94 94 94) 0 0 50) (extrude-z (circle-2d 5) 96 101))\n\
        \x20 (extrude-z (circle-2d 6) 98.5 98.8))))\n",
    );
    let passed = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).unwrap().as_secs_f64();
    let d = s.ink(["components", &f]).env("INK_DEADLINE", passed.to_string()).ok();
    let t = &d["targets"][0];
    assert!(t["cavities"].is_null() && t["proven"]["cavities"]["ended"] == "Stopped", "{}", pretty(t));
    assert!(d["warnings"].as_array().unwrap().iter().any(|w| w.as_str().unwrap().contains("time limit passed")), "{}", pretty(&d));
}

#[test]
#[ignore = "slow: owed for a change to the void count, its budget or its warnings"]
fn a_void_count_its_budget_stops_says_so() {
    let s = sc("voids-budget");
    let f =
        s.model("flush.ink", "(import \"std\")\n(body flush (shape (subtract (move (box 100 100 100) 0 0 50) (move (box 94 94 94) 0 0 50) (warp (extrude-z (circle-2d 5) 97 101) x y (- (+ z (* 3 y)) (* 3 y))))))\n");
    let d = run(&s, &["components", &f]);
    let c = &d["targets"][0]["proven"]["cavities"];
    assert!(c["ended"] == "Limit" && c["undecided"][0].as_f64().is_some_and(|a| a >= c["finest"].as_f64().unwrap()), "{}", pretty(c));
    let w: Vec<&str> = d["warnings"].as_array().unwrap().iter().filter_map(|w| w.as_str()).filter(|w| w.contains("cavities")).collect();
    assert!(w.len() == 1 && w[0].contains("budget") && w[0].contains("a finer res will not help"), "{w:?}");
}

#[test]
fn undefined_cases_are_reported_by_check_and_by_eval_by_row() {
    let s = sc("undefined");
    let m = s.model("undefined.ink", "(import \"std\")\n(body b (shape (max (box 12 12 12) (+ (box 10 10 10) (tag ratio (/ y (max x 0)))))))\n");
    let w = warnings(&run(&s, &["check", &m]), "division by zero");
    assert!(w.len() == 1 && w[0].contains("'ratio'"), "{w:?}");
    let pts = "[[0,1,0],[1,1,0]]";
    let t = &run(&s, &["eval", &m, "--points", pts, "--keys", "value"])["targets"][0]["results"];
    let und = t["undefined"].as_array().cloned().unwrap_or_default();
    assert!(
        strs(&t["columns"]) == ["value"]
            && t["rows"].as_array().unwrap().len() == 2
            && und.len() == 1
            && und[0][0] == 0
            && und[0][1][0].as_str().unwrap_or("").contains("division by zero"),
        "{}",
        pretty(t)
    );
}

#[test]
fn a_rotation_axis_zero_within_a_tolerance_band_is_refused_and_warned_of() {
    let s = sc("zero-axis");
    let m = s.model(
        "zero-axis.ink",
        "(import \"std\")\n(param a 1 (tol -2 2))\n(body ball (shape (sphere 1)))\n\
        (assembly root (instance b ball (at (rot a 0 0 60))))\n(require x (value 1 > 0))\n",
    );
    let w = warnings(&run(&s, &["check", &m]), "has zero length at a = 0 (squared length 0), within a in [-1, 3]");
    let e = refused(&s, &["require", &m]);
    assert!(w.len() == 1 && msg(&e).contains("(assembly root ...)"), "{w:?}\n{}", pretty(&e));
}

#[test]
fn check_lists_a_joint_and_a_limits_witness_gives_the_drive_and_limits() {
    let s = sc("joint");
    let m = s.model(
        "joint.ink",
        "(import \"std\")\n(param s 100)\n(body rail (shape (move (box 270 12 8) 135 0 4)) (frame top (at (move 0 0 8))))\n\
        (body car (shape (move (box 45 27 10) 0 0 5)) (frame base (at (rot-x 180))))\n\
        (assembly root (instance r rail) (instance c car (frame-of r top) base (slide x s) (limits 25 245)))\n",
    );
    let j = &run(&s, &["check", &m])["assemblies"][0]["instances"][1]["joint"];
    assert!(
        j["kind"] == "slide"
            && j["axis"] == "x"
            && j["drive"] == "s"
            && strs(&j["params"]) == ["s"]
            && j["reads_t"] == false
            && nums(&j["limits"]) == [25.0, 245.0]
            && j["claim"] == "limits:root/c",
        "{}",
        pretty(j)
    );
    let w = s.model("joint-t.ink", "(import \"std\")\n(body car (shape (box 2 4 6)))\n(assembly root (instance c car (at (move 0 0 0)) (turn z (* 40deg/s t)) (limits -10 30)))\n");
    let a = &run(&s, &["require", &w, "--t-span", "0:1"])["requirements"][0];
    let tm = &a["terms"];
    assert!(
        verdict(a) == "fails" && (f(&tm["drive"]) - 40.0 * f(&a["t"])).abs() < 1e-9 && f(&tm["drive"]) > 30.0 && f(&tm["lo"]) == -10.0 && f(&tm["hi"]) == 30.0,
        "{}",
        pretty(a)
    );
}

#[test]
fn an_imported_assemblys_params_are_listed_and_its_limits_are_the_driving_files_claims() {
    let s = sc("driven");
    s.model(
        "motor.ink",
        "(import \"std\")\n(body housing (shape (box 4 4 4)))\n(body rotor (shape (box 1 2 1)))\n\
        (assembly (motor (angle 0)) (instance h housing) (instance r rotor (at) (turn z angle) (speed-limits 0 6000rpm)))\n",
    );
    let w = s.model("driven.ink", "(import \"std\")\n(import \"motor.ink\" as m)\n(t-span 0 1s)\n(assembly root (instance a (m.motor (* 9000rpm t))))\n");
    let d = run(&s, &["check", &w, "--imports"]);
    let asm: BTreeMap<&str, &Value> = d["assemblies"].as_array().unwrap().iter().map(|a| (a["name"].as_str().unwrap(), a)).collect();
    assert!(
        asm["m.motor"]["params"] == serde_json::json!([{"name": "angle", "value": "0"}])
            && asm["root/a"]["of"] == "m.motor"
            && asm["root/a"]["params"] == serde_json::json!([{"name": "angle", "value": "(* 9000rpm t)"}])
            && nums(&asm["root/a"]["instances"][1]["joint"]["speed_limits"]) == [0.0, 36000.0],
        "{}",
        pretty(&d["assemblies"])
    );
    let d = run(&s, &["require", &w]);
    let a = d["requirements"].as_array().unwrap().iter().find(|a| a["name"] == "speed-limits:root/a/r").unwrap_or_else(|| panic!("{}", pretty(&d)));
    assert!(verdict(a) == "fails" && f(&a["terms"]["rate"]) == 54000.0 && a["from"].as_str().unwrap().ends_with("driven.ink:4"), "{}", pretty(a));
}

#[test]
fn a_contact_zone_excuses_the_thread_not_the_head() {
    let s = sc("contact");
    let parts = "(import \"std\")\n(body screw (shape (min (tag thread (move (cylinder-z 5 30) 0 0 15)) (move (cylinder-z 8 5) 0 0 -2.5))))\n\
        (body nut (shape (subtract (box 16 16 8) (cylinder-z 4.2 20))))\n(body plate (shape (subtract (box 40 40 10) (cylinder-z 5.5 20))))\n\
        (assembly root (instance s screw) (instance n nut (at (move 0 0 20))) (instance p plate)";
    let d = run(&s, &["interfere", &s.model("contact-none.ink", &format!("{parts})\n"))]);
    assert_eq!(pairs(&d), map([("s~n", "fails"), ("s~p", "fails")]));
    let d = run(&s, &["interfere", &s.model("contact.ink", &format!("{parts} (contact s n (shape-of screw thread)))\n"))]);
    let st = pairs(&d);
    assert!(st["s~n"] != "fails" && st["s~p"] == "fails" && d["overlapping_pairs"] == 1, "{st:?}");
}

pub const ANCESTOR_CONTACT: &str = "(import \"std\")\n(body block (shape (box 10 10 10)))\n\
    (assembly pair (instance a block) (instance b block (at (move 7 0 0))))\n\
    (assembly mid (instance p pair (at (rot-x 10))) (instance q pair (at (move 0 50 0))) (contact p/a p/b (box 20 20 20)))\n\
    (assembly root (instance carried pair (at (rot-z 23) (move 100 200 0))) (instance m mid (at (rot-y 15) (move -300 0 0)))\n\
    \x20 (contact carried/a carried/b (move (box 8 20 20) 3.5 0 0)) (contact m/q/a m/q/b (move (box 8 20 20) 3.5 0 0)))\n";

#[test]
fn a_contact_declared_above_a_target_holds_for_it() {
    let s = sc("ancestor-contact");
    let w = s.model("ancestor-contact.ink", ANCESTOR_CONTACT);
    let whole = run(&s, &["interfere", &w]);
    let zoned = |d: &Value| d["pairs"].as_array().unwrap().iter().all(|p| verdict(p) == "holds" && p["contact_zones"].as_array().is_some_and(|z| z.len() == 1));
    assert!(whole["overlapping_pairs"] == 0 && whole["pairs"].as_array().unwrap().len() == 3 && zoned(&whole), "{}", pretty(&whole));
    for (target, n) in [("root/carried", 1), ("root/m", 2), ("root/m/p", 1), ("root/m/q", 1)] {
        let d = run(&s, &["interfere", &w, "--target", target]);
        assert!(d["overlapping_pairs"] == 0 && d["pairs"].as_array().unwrap().len() == n && zoned(&d), "{target}: {}", pretty(&d));
        for (k, v) in full_pairs(&d) {
            assert_eq!(full_pairs(&whole).get(&k), Some(&v), "{target}: {k}");
        }
    }
    let d = run(&s, &["interfere", &w, "--target", "pair"]);
    assert!(d["overlapping_pairs"] == 1, "{}", pretty(&d));
}

#[test]
fn interfere_without_a_root_is_refused_once_an_assembly_places_a_body() {
    let s = sc("no-root");
    let bodies = "(import \"std\")\n(body a (shape (box 1 1 1)))\n(body b (shape (move (box 1 1 1) 5 0 0)))\n";
    let pair = s.model("pair.ink", &format!("{bodies}(assembly pair (instance a a) (instance b b))\n"));
    for m in [pair, s.model("uses.ink", "(import \"pair.ink\" as p)\n")] {
        assert!(msg(&refused(&s, &["interfere", &m])).contains("--target NAME"), "{m}");
    }
    s.model("lib.ink", "(import \"std\")\n(assembly datum (frame top (at (move 0 0 10))))\n");
    for m in [s.model("bodies.ink", bodies), s.model("frames.ink", &format!("{bodies}(import \"lib.ink\" as lib)\n"))] {
        let d = run(&s, &["interfere", &m]);
        assert!(d["overlapping_pairs"] == 0 && d["pairs_apart_by_bounding_boxes"] == 1, "{m}: {}", pretty(&d));
    }
}

#[test]
fn checks_survey_plans_only_what_interfere_would_check() {
    let s = sc("no-root-survey");
    let bodies = "(import \"std\")\n(body a (shape (box 1 1 1)))\n(body b (shape (move (box 1 1 1) (/ t 1s) 0 0)))\n";
    for (asm, said) in [
        ("(assembly pair (instance a a) (instance b b (at (move 5 0 0))))", "(instance pair/b)"),
        ("(assembly (unit (d 0)) (instance a a) (instance b b (at (move d 0 0))))\n(assembly fit (instance u (unit 5)))", "(instance fit/u/b)"),
    ] {
        let d = run(&s, &["check", &s.model("survey.ink", &format!("{bodies}{asm}\n"))]);
        assert!(d["warnings"].as_array().unwrap().iter().any(|w| w.as_str().unwrap().contains(&format!("t = 0 {said}"))), "{asm}: {}", pretty(&d));
    }
}

#[test]
fn a_contact_zone_not_proven_bounded_is_an_error() {
    let s = sc("contact-open");
    let parts = "(import \"std\")\n(body b (shape (box 1 1 1)))\n(assembly root (instance a b) (instance b b) (contact a b ";
    for (i, zone) in ["-1", "(- z 2)"].into_iter().enumerate() {
        let e = refused(&s, &["interfere", &s.model(&format!("open-{i}.ink"), &format!("{parts}{zone}))\n"))]);
        assert!(msg(&e).contains("not proven bounded"), "{zone}: {}", pretty(&e));
    }
    let two = "(import \"std\")\n(param p 1 (tol -1 0))\n(body b (shape (box 1 1 1)))\n(assembly root (instance a b) (instance b b) (contact a b ";
    let cases: [(&str, &str, &[&str]); 4] = [
        ("param", "(select (- p .5) -1 (box 2 2 2))", &[][..]),
        ("param-warp", "(warp (box 2 2 2) (* p x) y z)", &[]),
        ("time", "(select (- .5 (/ t 1s)) -1 (box 2 2 2))", &["--t-span", "0:1"]),
        ("time-warp", "(warp (box 2 2 2) (* (- 1 (/ t 1s)) x) y z)", &["--t-span", "0:1"]),
    ];
    for (name, zone, scope) in cases {
        let m = s.model(&format!("contact-{name}.ink"), &format!("{two}{zone}))\n"));
        let mut a = vec!["interfere", m.as_str()];
        a.extend_from_slice(scope);
        let e = refused(&s, &a);
        assert!(msg(&e).contains("not proven bounded over the motion and param ranges"), "{name}: {}", pretty(&e));
    }
}

const GEARS: &str = "(import \"std\")\n(param gap 0)\n(param lift 0)\n(param tilt 0)\n(param hub 4)\n(param turn 0)\n(param phase 0)\n\
    (fn gear (n mo h) (subtract (extrude-z (involute-gear-2d n mo 20 0.1) 0 h) (cylinder-z 2 20)))\n\
    (body pinion (shape (min (gear 15 1 8) (cylinder-z hub 30))))\n(body wheel (shape (gear 45 1 8)))\n\
    (assembly root (instance p pinion (at (rot-z turn)))\n\
    \x20 (instance w wheel (at (rot-z (+ phase (mesh-turn 15 45 0 turn))) (rot-y tilt) (move (+ gap (mesh-distance 15 45 1)) 0 lift)))";

fn related() -> String {
    format!("{GEARS}\n  (relate p w (gear-mesh 15 45 1 20 0.2)))\n")
}

#[test]
fn a_related_gear_pairs_teeth_are_checked_not_zoned() {
    let s = sc("mesh");
    let m = s.model("mesh.ink", &related());
    let d = run(&s, &["interfere", &m, "--param", "turn=7"]);
    let p = &d["pairs"][0];
    let rel = &p["relations"][0];
    assert!(
        d["overlapping_pairs"] == 0
            && rel["kind"] == "gear-mesh"
            && rel.get("skipped").is_none()
            && nums(&rel["data"]["teeth"]) == [15.0, 45.0]
            && p.get("contact_zones").is_none(),
        "{}",
        pretty(&d["pairs"])
    );
    for extra in [&["--param", "phase=4"][..], &["--param", "hub=9"]] {
        let mut a = vec!["interfere", m.as_str(), "--param", "turn=7"];
        a.extend_from_slice(extra);
        let d = run(&s, &a);
        assert!(d["overlapping_pairs"] == 1 && verdict(&d["pairs"][0]) == "fails", "{extra:?}: {}", pretty(&d["pairs"]));
    }
    let free = s.model("mesh-free.ink", &format!("{GEARS})\n"));
    let d: Vec<Value> = [&[][..], &["--param", "phase=4"]]
        .iter()
        .map(|p| {
            let mut a = vec!["interfere", free.as_str(), "--param", "turn=7"];
            a.extend_from_slice(p);
            run(&s, &a)["overlapping_pairs"].clone()
        })
        .collect();
    assert_eq!(d, [0, 1]);
}

#[test]
fn gear_mesh_claims_fail_too_close_tilted_or_past_tip_clearance() {
    let s = sc("mesh-claims");
    let m = s.model("mesh-claims.ink", &related());
    let r = short(&s, &[&m]);
    assert!(r.len() == 3 && r.values().all(|v| v == "holds"), "{r:?}");
    assert_eq!(failed(&s, &[&m, "--param", "gap=-0.6"]), ["centre-distance"], "0.6 mm too close");
    assert_eq!(failed(&s, &[&m, "--param", "tilt=1"]), ["parallel-axes"], "tilted 1 degree, past what the backlash allows");
    let plain = s.model("mesh-plain.ink", &format!("{GEARS}\n  (relate p w (gear-mesh 15 45 1)))\n"));
    let r: Vec<String> = ["0", "0.2", "-0.2", "0.3"].iter().map(|g| short(&s, &[&plain, "--param", &format!("gap={g}")])["centre-distance"].clone()).collect();
    assert_eq!(r, ["holds", "holds", "holds", "fails"]);
}

#[test]
fn a_planetary_stage_is_related_by_gear_mesh_over_the_motion_ring_included() {
    let s = sc("planetary");
    let m = s.model(
        "planetary.ink",
        "(import \"std\")\n(param fall 0)\n(t-span 0 1s)\n\
         (fn gear (n) (subtract (extrude-z (involute-gear-2d n 1 20 0.1) 0 8) (cylinder-z 2 20)))\n\
         (body sun (shape (gear 12)))\n(body planet (shape (gear 12)))\n(body carrier (shape (extrude-z (circle-2d 16) -4 -1)))\n\
         (body ring (shape (max (extrude-z (involute-gear-2d -36 1 20 0.1) 0 8) (cylinder-z 22 20))))\n\
         (def c (* 360 (/ t 1s)))\n(def s (* 4 c))\n(def rp (* (mesh-distance 12 12 1) (- 1 (* fall (/ t 1s)))))\n\
         (assembly root (instance carrier carrier (at (rot-z c))) (instance sun sun (at (rot-z s))) (instance ring ring)\n\
         \x20 (for i (range 3)\n\
         \x20   (instance p$i planet (at (rot-z (- (mesh-turn 12 12 (+ c (* 120 i)) s) (+ c (* 120 i)))) (move rp 0 0) (rot-z (+ c (* 120 i)))))\n\
         \x20   (relate sun p$i (gear-mesh 12 12 1 20 0.1))\n\
         \x20   (relate p$i ring (gear-mesh 12 -36 1 20 0.1))))\n",
    );
    let d = run(&s, &["require", &m]);
    let held = d["requirements"].as_array().unwrap().iter().filter(|a| a["status"] == "holds" && a["name"].as_str().unwrap().starts_with("relate:root/")).count();
    assert!(d["all_proven"] == true && held == 18, "{}", pretty(&d));
    let e = refused(&s, &["require", &m, "--param", "fall=2"]);
    assert!(msg(&e).contains("(unit across)") && msg(&e).contains("zero length at t = 0.5"), "{}", pretty(&e));
    let pr = s.model(
        "planet-ring.ink",
        "(import \"std\")\n(param a 0)\n(param off 0)\n\
         (body ring (shape (max (extrude-z (involute-gear-2d -36 1 20 0.1) 0 8) (cylinder-z 22 20))))\n\
         (body planet (shape (extrude-z (involute-gear-2d 12 1 20 0.1) 0 8)))\n\
         (assembly root (instance p planet (at (rot-z a)))\n\
         \x20 (instance r ring (at (rot-z (+ off (mesh-turn 12 -36 30 a))) (move (mesh-distance 12 -36 1) 0 0) (rot-z 30))))\n",
    );
    let o: Vec<Value> = [["a=0", "off=0"], ["a=7", "off=0"], ["a=7", "off=5"]]
        .iter()
        .map(|p| run(&s, &["interfere", &pr, "--param", p[0], "--param", p[1]])["overlapping_pairs"].clone())
        .collect();
    assert_eq!(o, [0, 0, 1]);
}

#[test]
fn assemblies_built_with_different_relations_are_built_apart() {
    let s = sc("relation-cache");
    let m = s.model(
        "relation-cache.ink",
        "(import \"std\")\n(body block (shape (box 1 1 1)))\n(fn rule (v) (relation check (claim c v 0 0)))\n\
         (assembly (pair (r (rule 0))) (instance a block) (instance b block) (relate a b (lambda (fa fb sa sb) r)))\n\
         (assembly root (instance good (pair (rule 0))) (instance bad (pair (rule 1))))\n",
    );
    let d = run(&s, &["require", &m]);
    let bad = d["requirements"].as_array().unwrap().iter().find(|a| a["name"].as_str().unwrap().ends_with("bad/a~b/c"));
    assert!(bad.is_some_and(|a| a["status"] == "fails"), "{}", pretty(&d["requirements"]));
}

#[test]
fn a_gear_mesh_holds_each_gear_to_the_numbers_its_body_declares() {
    let s = sc("mesh-declared");
    let m = |attrs: (&str, &str), kind: &str| {
        format!(
            "(import \"std\")\n(param mb 1)\n(fn gear (n) (extrude-z (involute-gear-2d n 1 20 0.1) 0 8))\n\
             (body a (shape (gear 20)){})\n(body b (shape (gear 40)){})\n\
             (assembly root (instance a a) (instance b b (at (rot-z (mesh-turn 20 40 0 0)) (move 30 0 0))) (relate a b {kind}))\n",
            attrs.0, attrs.1
        )
    };
    let claim = |d: &Value, n: &str| d["requirements"].as_array().unwrap().iter().find(|a| a["name"] == format!("relate:root/a~b/{n}")).cloned();
    let declared = (" (attr gear (vec 20 1 20))", " (attr gear (vec 40 mb 20))");
    let wrong = s.model("wrong.ink", &m(declared, "(gear-mesh 10 20 2 20 0.2)"));
    let d = run(&s, &["require", &wrong]);
    assert_eq!(failed(&s, &[&wrong]), ["a-module", "a-teeth", "b-module", "b-teeth"]);
    let at = claim(&d, "a-teeth").unwrap();
    assert!(f(&at["terms"]["a-teeth"]) == 20.0 && f(&at["terms"]["lo"]) == 10.0, "{}", pretty(&at));
    let right = s.model("right.ink", &m(declared, "(gear-mesh 20 40 1 20 0.2)"));
    assert_eq!(failed(&s, &[&right]), Vec::<String>::new());
    assert_eq!(failed(&s, &[&right, "--param", "mb=1.5"]), ["b-module"]);
    for (attr, says) in [
        (" (attr gears (vec (vec 27 1 20) (vec 40 1 20)))", "'gears' is not how this end declares"),
        (" (attr centre-teeth 30)", "'centre-teeth' is not how this end declares"),
        (" (attr gear (vec 40 1 20)) (attr teeth 40)", "'teeth' is not how this end declares"),
        (" (attr gear (vec (vec 40 999 20) 1 20))", "a gear declares (vec teeth module pressure-angle)"),
        (" (attr gear (vec 40 1))", "a gear declares (vec teeth module pressure-angle)"),
        (" (attr gear (vec))", "a gear declares (vec teeth module pressure-angle)"),
        (" (attr gear (vec (vec 40) 1 20))", "expected a field (number expression), got a vec"),
        (" (attr rack (vec 1 20))", "'rack' is not how this end declares"),
    ] {
        let e = refused(&s, &["require", &s.model("odd.ink", &m((" (attr gear (vec 20 1 20))", attr), "(gear-mesh 20 40 1 20 0.2)"))]);
        assert!(msg(&e).contains(says), "{attr}: {}", pretty(&e));
    }
    for (kind, says) in [("(gear-mesh -36 -12 1 20 0.2)", "two rings do not mesh"), ("(gear-mesh 40 -20 1 20 0.2)", "a ring meshes only a pinion of fewer teeth")] {
        let e = refused(&s, &["require", &s.model("rings.ink", &m(("", ""), kind))]);
        assert!(msg(&e).contains(says), "{kind}: {}", pretty(&e));
    }
    let compound = |end: &str| {
        format!(
            "(import \"std\")\n(fn gear (n z0) (extrude-z (involute-gear-2d n 1 20 0.1) z0 (+ z0 8)))\n\
             (body a (shape (gear 40 0)) (attr gear (vec 40 1 20)))\n\
             (body small (shape (gear 20 0)) (attr gear (vec 20 1 20)))\n(body big (shape (gear 40 10)) (attr gear (vec (vec 40 42) 1 20)))\n\
             (assembly compound (instance s small) (instance g big))\n\
             (assembly root (instance a a) (instance b compound (at (rot-z (mesh-turn 40 20 0 0)) (move 30 0 0))) (relate a {end} (gear-mesh 40 20 1 20 0.2)))\n"
        )
    };
    let e = refused(&s, &["require", &s.model("compound.ink", &compound("b"))]);
    assert!(msg(&e).contains("'b' is an assembly, and a relation reading its ends' attributes relates bodies: relate the one meshing by its path"), "{}", pretty(&e));
    assert_eq!(failed(&s, &[&s.model("compound-s.ink", &compound("b/s"))]), Vec::<String>::new());
    let bare = s.model("bare.ink", &m(("", ""), "(gear-mesh 10 20 2 20 0.2)"));
    let r = short(&s, &[&bare]);
    assert!(r.len() == 3 && r.values().all(|v| v == "holds"), "nothing declared, nothing checked of the teeth: {r:?}");
    let ranged = s.model("ranged.ink", &m(declared, "(gear-mesh 20 40 1 20 0.2)").replace("(param mb 1)", "(param mb 1 (tol -0.1 0.1))"));
    let d = run(&s, &["require", &ranged]);
    let bm = claim(&d, "b-module").unwrap();
    assert!(bm["status"] == "unknown" && bm.to_string().contains("ranged mb as one number"), "{}", pretty(&bm));
    let e = refused(&s, &["require", &s.model("field.ink", &m((" (attr module (+ x 1))", ""), "(gear-mesh 20 40 1 20 0.2)"))]);
    assert!(msg(&e).contains("attribute 'module' is no number a relation's kind can read: a field of x y z"), "{}", pretty(&e));
    let painted = s.model("painted.ink", &m((" (attr color (vec (+ 0.5 (* 0.001 x)) 0.5 0.5))", ""), "(gear-mesh 20 40 1 20 0.2)"));
    let r = short(&s, &[&painted]);
    assert!(r.len() == 3 && r.values().all(|v| v == "holds"), "{r:?}");
}

#[test]
fn a_gear_on_a_datum_turned_half_round_has_exactly_parallel_axes() {
    let s = sc("mesh-flipped");
    let m = s.model(
        "mesh-flipped.ink",
        "(import \"std\")\n(fn gear (n h) (subtract (extrude-z (involute-gear-2d n 1 20 0.1) 0 h) (cylinder-z 2 20)))\n\
        (body pinion (shape (gear 15 8)) (frame top (at (move 0 0 8))))\n(body wheel (shape (gear 45 8)))\n\
        (body datum (shape (box 4 4 2)) (frame under (at (rot-x 180) (move 0 0 -1))))\n\
        (assembly root (instance d datum (at (move 0 0 9))) (instance p pinion (frame-of d under) top)\n\
        \x20 (instance w wheel (at (rot-z (mesh-turn 15 45 0 0)) (move (mesh-distance 15 45 1) 0 0)))\n\
        \x20 (relate p w (gear-mesh 15 45 1 20 0)))\n",
    );
    let r = short(&s, &[&m]);
    assert_eq!(r.get("parallel-axes").map(String::as_str), Some("holds"), "{r:?}");
}

#[test]
fn check_lists_a_relation_and_refuses_clauses_and_zones_it_cannot_take() {
    let s = sc("relate");
    let a = &run(&s, &["check", &s.model("mesh-check.ink", &related())])["assemblies"][0]["relations"][0];
    assert!(
        strs(&a["pair"]) == ["p", "w"]
            && a["kind"] == "gear-mesh"
            && f(&a["data"]["module"]) == 1.0
            && strs(&a["claims"]) == ["relate:root/p~w/centre-distance", "relate:root/p~w/parallel-axes", "relate:root/p~w/faces-meet"],
        "{}",
        pretty(a)
    );
    let e = refused(
        &s,
        &[
            "check",
            &s.model(
                "relate-probe.ink",
                "(import \"std\")\n(body cube (shape (box 2 2 2)))\n(assembly root (instance a cube) (instance b cube (at (move 5 0 0)))\n\
        \x20 (relate a b (lambda (fa fb sa sb) (relation probed (material inside a 0 0 0)))))\n",
            ),
        ],
    );
    assert!(msg(&e).contains("bad relation clause") && !e["error"].to_string().contains("(material"), "{}", pretty(&e));
    let e = refused(
        &s,
        &[
            "interfere",
            &s.model(
                "relate-open.ink",
                "(import \"std\")\n(body b (shape (box 1 1 1)))\n(assembly root (instance a b) (instance b b)\n\
        \x20 (relate a b (lambda (fa fb sa sb) (relation open (zone \"all\" -1 -1)))))\n",
            ),
        ],
    );
    assert!(msg(&e).contains("not proven bounded"), "a relation's zone, as a contact's: {}", pretty(&e));
    let d = run(
        &s,
        &[
            "check",
            &s.model(
                "relate-empty.ink",
                "(import \"std\")\n(assembly empty)\n(body cube (shape (box 1 1 1)))\n\
        (assembly root (instance e empty) (instance c cube) (relate e c (lambda (fa fb sa sb) (relation empty))))\n",
            ),
        ],
    );
    assert!(d["assemblies"][1]["relations"][0]["kind"] == "empty", "{}", pretty(&d["assemblies"]));
}

#[test]
fn a_zone_equal_to_another_items_field_leaves_that_items_pair_alone() {
    let s = sc("zone-alias");
    let d = run(
        &s,
        &[
            "interfere",
            &s.model(
                "zone-alias.ink",
                "(import \"std\")\n(t-span 0 1s)\n(body unit (shape (box 2 2 2)))\n(body far (shape (move (sphere 1) 100 0 0)))\n\
        (assembly root (instance a unit (at (move 10 0 0))) (instance b far) (instance c unit (at) (slide x (+ 9 (/ t 1s))))\n\
        \x20 (relate b c (lambda (fa fb sa sb) (relation unrelated (zone \"b/c only\" (place (shape-of unit) (at (move 10 0 0))))))))\n",
            ),
        ],
    );
    assert!(d["overlapping_pairs"] == 1 && verdict(&d["pairs"][0]) == "fails", "{}", pretty(&d["pairs"]));
}

const FAR: &str = "(import \"std\")\n(body a (shape (min (sphere 1) (move (sphere 1) 1000 0 0))))\n\
    (body b (shape (min (move (sphere 1) 10 0 0) (move (sphere 1) 1003 0 0))))\n\
    (body unit (shape (sphere 1)))\n(assembly root (instance far unit (at (move 1000 0 0))))\n\
    (require gone (empty (shape-of root)))\n(require near (empty (sphere 1)))\n";

#[test]
fn distance_finds_pieces_far_outside_the_window_and_a_press_fit_overlaps() {
    let s = sc("distance");
    let far = s.model("beyond.ink", FAR);
    let d = &run(&s, &["distance", &far, "--a", "a", "--b", "b", "--res", "0.1"])["distance"];
    assert!(0.85 < f(&d["lower_proven"]) && f(&d["lower_proven"]) <= 1.0 + 1e-9 && f(&d["upper_witness"]) >= 1.0 - 1e-6, "gap 1: {}", pretty(d));
    let press = s.model(
        "press.ink",
        "(import \"std\")\n(body a (shape (box 2 2 2)))\n(body b (shape (move (box 2 2 2) 1.96 0 0)))\n\
        (body c (shape (move (box 2 2 2) 2 0 0)))\n(assembly root (instance a a) (instance b b) (instance c c))\n",
    );
    let o: Vec<Value> = ["root/b", "root/c"].iter().map(|x| run(&s, &["distance", &press, "--a", "root/a", "--b", x])["overlapping"].clone()).collect();
    assert_eq!(o, [Value::Bool(true), Value::Bool(false)]);
}

const STUCK: &str = r#"(import "std")
(body fork (shape (min (move (extrude-z (rounded-rect-2d 45 10 2) -38 -35.2) 22.5 0 0) (emax (slab-x 33 45) (slab-y -5 5) (slab-z -38 9.2)))))
(body wall (shape (move (box 6 150 52) 0 0 26)))
(def keys-t (vec 0 1.4 2.2 3.4 6.4 7.8 8.6 9.8 12))
(fn track (ks)
  (+ (nth ks 0) (fold + 0 (map (lambda (i) (* (- (nth ks (+ i 1)) (nth ks i))
    (let ((u (clamp (/ (- (/ t 1s) (nth keys-t i)) (- (nth keys-t (+ i 1)) (nth keys-t i))) 0 1))) (* u u (- 3 (* 2 u))))))
    (range 0 8)))))
(def shoulder (track (vec 92 70 70 98 98 74 74 98 92)))
(def elbow (track (vec -88 -80 -80 -92 -92 -82 -82 -92 -88)))
(assembly s6 (instance fork fork (at (rot-z -45) (rot-y 90))))
(assembly s5 (instance s6 s6 (at (move 70 0 6)) (turn x (track (vec 0 0 0 0 90 0 0 0 0)))))
(assembly s4 (instance s5 s5 (at (move 120 0 6)) (turn z (+ 90 shoulder elbow))))
(assembly s3 (instance s4 s4 (at (move 130 0 6)) (turn z (neg elbow))))
(assembly s2 (instance s3 s3 (at (rot-x -90) (move 0 22 45)) (turn z (neg shoulder))))
(assembly s1 (instance s2 s2 (at (move 0 0 41.45)) (turn z (track (vec -40 -40 -40 -40 62 62 62 62 -40)))))
(assembly root (instance s1 s1) (instance wall wall (at (rot-z -80) (move 167.4 29.5 0))))
"#;

#[test]
fn distance_past_a_stuck_box_a_witness_ended_answers_with_it_undecided() {
    let s = sc("stuck");
    let m = s.model("stuck.ink", STUCK);
    let d = &run(&s, &["distance", &m, "--t", "4.3125", "--a", "root/s1/s2/s3/s4/s5/s6/fork", "--b", "root/wall"])["distance"];
    let (lo, at, hi) = (f(&d["lower_proven"]), f(&d["undecided_at"]), f(&d["upper_witness"]));
    assert!(100.0 < lo && lo <= at && at < hi && hi < 110.0, "{}", pretty(d));
}

#[test]
fn shapes_far_outside_the_window_have_bounds_volume_and_claims() {
    let s = sc("far");
    let far = s.model("beyond.ink", FAR);
    let d = &run(&s, &["bounds", &far, "--target", "a"])["targets"][0];
    let (mn, mx, cell) = (nums(&d["min"]), nums(&d["max"]), f(&d["cell"]));
    assert!(d.get("unbounded").is_none() && 1001.0 <= mx[0] && mx[0] <= 1001.0 + 2.0 * cell && mn[0] <= -1.0, "{}", pretty(d));
    let v = &run(&s, &["mass", &far, "--target", "root"])["targets"][0]["volume"];
    let ball = 4.0 * std::f64::consts::PI / 3.0;
    assert!((f(&v["estimate"]) / ball - 1.0).abs() < 0.02, "an instance placed far out: {}", pretty(v));
    assert_eq!(short(&s, &[&far]), map([("gone", "fails"), ("near", "fails")]));
    let clipped = s.model(
        "clipped.ink",
        "(import \"std\")\n(body far (shape (move (sphere 2) 1000 0 0)))\n\
        (require volume-positive (volume (shape-of far) > 32))\n(require self-overlap (overlaps (shape-of far) (shape-of far)))\n",
    );
    assert_eq!(short(&s, &[&clipped]), map([("self-overlap", "holds"), ("volume-positive", "holds")]));
    assert_eq!(short(&s, &[&clipped, "--res", "2"]), map([("self-overlap", "holds"), ("volume-positive", "unknown")]), "at --res 2");
    let d = &run(&s, &["bounds", &clipped])["targets"][0];
    assert!((f(&d["min"][0]) - 998.0).abs() < 0.2 && (f(&d["max"][0]) - 1002.0).abs() < 0.2, "were empty: {}", pretty(d));
    let wit = s.model("witness.ink", "(import \"std\")\n(def f (min (sphere 1) (move (sphere 1) 1000 0 0)))\n(require self (overlaps f f))\n(require lower (volume f > 0.01))\n");
    assert_eq!(short(&s, &[&wit, "--res", "0.5"]), map([("lower", "holds"), ("self", "holds")]));
}

#[test]
fn a_part_moving_out_of_the_window_still_overlaps_itself() {
    let s = sc("moving");
    let m = s.model(
        "time.ink",
        "(import \"std\")\n(body root (shape (move (sphere 1) (* 1000 (/ t 1s)) 0 0)))\n\
        (require missing (empty (shape-of root)))\n(require self (overlaps (shape-of root) (shape-of root)))\n",
    );
    let r = short(&s, &[&m, "--res", "0.5", "--t-span", "0:1"]);
    assert!(r["missing"] == "fails" && r["self"] != "fails", "{r:?}");
}

#[test]
fn interferes_boxes_hold_pieces_far_outside_the_window() {
    let s = sc("broad");
    let m = s.model(
        "broad.ink",
        "(import \"std\")\n(body a (shape (min (sphere 1) (move (sphere 1) 1000 0 0))))\n\
        (body b (shape (min (move (sphere 1) 10 0 0) (move (sphere 1) 1000 0 0))))\n(assembly root (instance a a) (instance b b))\n",
    );
    let d = run(&s, &["interfere", &m, "--res", "2"]);
    assert!(d["overlapping_pairs"] == 1 && d["pairs_apart_by_bounding_boxes"] == 0, "{}", pretty(&d));
}

#[test]
fn an_overlaps_depth_is_its_middles() {
    let s = sc("overlap-depth");
    let d = run(&s, &["interfere", &fixture("overlap-depth.ink")]);
    let pair = d["pairs"].as_array().unwrap().iter().find(|p| p["status"] == "fails").unwrap_or_else(|| panic!("{}", pretty(&d)));
    let depth = f(&pair["depth"]);
    assert!(depth <= 1.25 && depth > 1.249, "{}", pretty(pair));
}

#[test]
fn a_body_modelled_outside_the_window_and_placed_in_it_is_analysed_without_warning() {
    let s = sc("ownframe");
    let m = s.model("ownframe.ink", "(import \"std\")\n(body outside (shape (move (sphere 2) 1000 0 0)))\n(assembly root (instance here outside (at (move -1000 0 0))))\n");
    let d = &run(&s, &["bounds", &m])["targets"][0];
    assert!((f(&d["min"][0]) + 2.0).abs() < 0.2 && (f(&d["max"][0]) - 2.0).abs() < 0.2, "was empty: {}", pretty(d));
    let d = &run(&s, &["mass", &m])["targets"][0];
    let ball = 32.0 * std::f64::consts::PI / 3.0;
    assert!((f(&d["volume"]["estimate"]) / ball - 1.0).abs() < 0.02 && d.get("unbounded").is_none(), "{}", pretty(d));
    let w = &run(&s, &["check", &m])["warnings"];
    assert!(w.as_array().is_some_and(Vec::is_empty), "{w}");
}

#[test]
fn instances_turned_by_t_are_analysed_once_in_the_bodys_frame() {
    let s = sc("turned");
    let inst: String = (0..3).map(|k| format!(" (instance b{k} block (at (rot-z (* {} (/ t 1s))) (move {} 0 0)))", 37 * k + 11, 10 * k)).collect();
    let m = s.model("turned.ink", &format!("(import \"std\")\n(body block (shape (box 2 4 6)) (attr material \"steel\"))\n(assembly root{inst})\n"));
    let c = run(&s, &["mass", &m, "--t", "0.3"]);
    let v: Vec<&Value> = c["targets"].as_array().unwrap().iter().map(|x| &x["volume"]).collect();
    assert!(v.iter().all(|x| (f(&x["estimate"]) / 48.0 - 1.0).abs() < 0.02 && *x == v[0]), "one volume, found in the body's frame, 48: {v:?}");
    for (k, x) in c["targets"].as_array().unwrap().iter().enumerate() {
        let p = nums(&x["center_of_mass"]);
        let d = ((p[0] - 10.0 * k as f64).powi(2) + p[1].powi(2) + p[2].powi(2)).sqrt();
        assert!(d < 1e-3, "centre of mass {k} where placed: {p:?}");
    }
    let b = run(&s, &["bounds", &m, "--t", "0.3"]);
    let b = b["targets"].as_array().unwrap();
    for k in 0..3 {
        let a = ((37 * k + 11) as f64 * 0.3).to_radians();
        let half = [a.cos().abs() + 2.0 * a.sin().abs(), a.sin().abs() + 2.0 * a.cos().abs(), 3.0];
        let c = [10.0 * k as f64, 0.0, 0.0];
        let (mn, mx) = (nums(&b[k]["min"]), nums(&b[k]["max"]));
        assert!((0..3).all(|i| mn[i] <= c[i] - half[i] && c[i] + half[i] <= mx[i]), "box {k} holds it: {mn:?} {mx:?}");
    }
    let d = run(&s, &["mesh", &m, "--t", "0.3", "--res", "0.5", "--out", &s.path("turned.stl")]);
    assert!(d["instances"] == 3 && d["distinct_meshes"] == 1, "one mesh: {} {}", d["instances"], d["distinct_meshes"]);
}

#[test]
fn an_axial_turn_preserves_mass_and_mesh_even_when_its_squared_axis_underflows() {
    let s = sc("tiny-axis");
    for angle in ["90", "(* 90 (/ t 1s))"] {
        let measure = |axis: &str, target: &str| {
            let m = s.model(
                "placed.ink",
                &format!("(import \"std\") (body b (shape (box 2 4 6))) (assembly root (instance b b (at (rot {axis} 0 0 {angle})))) (def world (shape-of root/b))"),
            );
            let at = ["--t", "1", "--target", target];
            let ms = run(&s, &[&["mass", &m][..], &at, &["--density", "7.85g/cm3"]].concat());
            let sh = run(&s, &[&["mesh", &m][..], &at, &["--res", "0.5", "--out", &s.path("placed.stl")]].concat());
            let (ms, sh) = (&ms["targets"][0], &sh["objects"][0]);
            (ms["mass"].clone(), ms["center_of_mass"].clone(), sh["mesh_volume"].clone(), sh["deviation"]["max"].clone())
        };
        for target in ["root/b", "world"] {
            assert_eq!(measure("1.6e-162", target), measure("1", target));
        }
    }
}

#[test]
fn number_claims_are_not_shapes() {
    let s = sc("scalar");
    let m = s.model("scalar.ink", "(require negative (value -1 < 0))\n(require zero (value 0 < 1))\n(require positive (value 1 < 2))\n");
    let r = short(&s, &[&m]);
    assert!(r.len() == 3 && r.values().all(|v| v == "holds"), "{r:?}");
}

#[test]
fn an_unbounded_shape_is_examined_in_the_window_and_what_needs_all_of_it_is_unknown() {
    let s = sc("half");
    let half = s.model(
        "half.ink",
        "(import \"std\")\n(body h (shape x))\n(require self (overlaps x x))\n(require lower (volume x > 1))\n\
        (require upper (volume x < 1e12))\n(require gone (empty x))\n(require cut (empty (max x (move (sphere 1) 2000 0 0))))\n",
    );
    assert_eq!(short(&s, &[&half, "--res", "10"]), map([("cut", "holds"), ("gone", "fails"), ("lower", "unknown"), ("self", "holds"), ("upper", "unknown")]));
    let b = run(&s, &["bounds", &half]);
    assert!(b["targets"][0].get("unbounded").is_some() && b["union"].is_null(), "{}", pretty(&b));
    let w = warnings(&run(&s, &["check", &half]), "'h' is not proven bounded");
    assert!(!w.is_empty(), "check warns about a body not proven bounded");
}

#[test]
fn a_shape_settled_far_out_only_beyond_inks_range_is_not_boxed_beyond_it() {
    let s = sc("bevel-far");
    let m = s.model(
        "bevel.ink",
        "(import \"std\")
(body g (shape (place (min (max (move (rotate-z (straight-bevel-gear 45 1.5 20 0 71.5651 25.578 35.5785) 4) 0 0 11.2487) (- -3.25128 z)) (sphere 5)) (at (rot-x -90)))))
(body pin (shape (move (cylinder-z 5 10) 100.9116 100.9116 -15.4469)))
(assembly w (instance g g (at (rot 0.577350269 0.577350269 0.577350269 120) (move 0 0 24.386200117))))
(assembly s (instance wheel w (at (rot -0.678598344 -0.281084638 -0.678598344 148.60028518) (move 0 0 -44.45))))
(assembly root (instance steer s (at (move 82.55 82.55 0))) (instance pin pin))
(require t (touches (max (shape-of root/pin) (move (box 6 6 6) 100.9116 100.9116 -15.4469)) (shape-of root/steer/wheel/g)))
",
    );
    assert_eq!(short(&s, &[&m]), map([("t", "fails")]));
}

#[test]
fn interfere_checks_an_unbounded_body_against_every_other() {
    let s = sc("half-pair");
    let m = s.model(
        "half-pair.ink",
        "(import \"std\")\n(body floor (shape z))\n(body ball (shape (move (sphere 1) 1000 0 5)))\n(body hit (shape (move (sphere 1) 1000 0 0)))\n\
        (assembly root (instance floor floor) (instance ball ball) (instance hit hit))\n",
    );
    let d = run(&s, &["interfere", &m]);
    let st = full_pairs(&d);
    assert!(
        st.get("root/floor~root/ball").is_some_and(|v| v == "holds")
            && st.get("root/floor~root/hit").is_some_and(|v| v == "fails")
            && strs(&d["unbounded_items"]) == ["root/floor"],
        "{}",
        pretty(&d)
    );
    let halves = s.model("halves.ink", "(body half (shape x))\n(assembly root (instance a half) (instance b half))\n");
    let p = &run(&s, &["interfere", &halves, "--res", "1"])["pairs"][0];
    assert!(verdict(p) == "fails" && p["overlap_volume"]["estimate"].is_null(), "{}", pretty(p));
    let apart = s.model("apart.ink", "(body a (shape (+ x 1)))\n(body b (shape (- 1 x)))\n(assembly root (instance a a) (instance b b))\n");
    let capped = s.model(
        "capped.ink",
        "(body rod (shape (max (- 1000 x) (- (abs y) 1) (- (abs z) 1))))\n\
        (body cap (shape (- x 1002)))\n(assembly root (instance rod rod) (instance cap cap))\n",
    );
    let mut st = full_pairs(&run(&s, &["interfere", &apart, "--res", "0.5"]));
    st.extend(full_pairs(&run(&s, &["interfere", &capped, "--res", "0.5"])));
    assert!(st.get("root/a~root/b").is_some_and(|v| v == "holds") && st.get("root/rod~root/cap").is_some_and(|v| v == "fails"), "{st:?}");
}

#[test]
fn interfere_asks_to_a_claims_accuracy_and_samples_overlap_volume_every_accuracy() {
    let s = sc("interfere-accuracy");
    let d = run(
        &s,
        &[
            "interfere",
            &s.model(
                "interfere-accuracy.ink",
                "(import \"std\")\n(body b (shape (box 1 1 1)))\n\
        (assembly root (instance a b) (instance c b (at (move 0.95 0 0))))\n",
            ),
        ],
    );
    assert!(d["accuracy"] == 0.05 && verdict(&d["pairs"][0]) == "holds", "{}", pretty(&d));
    let p = run(
        &s,
        &[
            "interfere",
            &s.model(
                "overlap-thin.ink",
                "(import \"std\")\n(body plate (shape (box 50 50 5)))\n\
        (assembly root (instance a plate (at (rot-x 30))) (instance b plate (at (move 0 0 4.7) (rot-x 30))))\n",
            ),
        ],
    )["pairs"][0]
        .clone();
    let v = &p["overlap_volume"];
    assert!(verdict(&p) == "fails" && (f(&v["estimate"]) - 750.0).abs() <= 15.0, "{}", pretty(&p));
    let p = run(
        &s,
        &[
            "interfere",
            &s.model(
                "overlap-framed.ink",
                "(import \"std\")\n(body p (shape (box 50 50 5)))\n(body q (shape (box 40 40 5)))\n\
        (assembly root (instance a p (at (rot-x 30))) (instance b q (at (rot-x 30) (move 0 0 4.7))))\n",
            ),
        ],
    )["pairs"][0]
        .clone();
    let v = &p["overlap_volume"];
    let truth = 1600.0 * (5.0 - 4.7 * 30f64.to_radians().cos());
    assert!(verdict(&p) == "fails" && (f(&v["estimate"]) - truth).abs() <= 0.02 * truth, "{}", pretty(&p));
}

#[test]
fn a_field_never_negative_is_empty_even_where_it_is_zero() {
    let s = sc("zero");
    let m = s.model("zero.ink", "(require none (empty 0))\n(require square (empty (square x)))\n(require some (empty (- 0 (square x))))\n");
    assert_eq!(short(&s, &[&m, "--res", "10"]), map([("none", "holds"), ("some", "fails"), ("square", "holds")]));
}

#[test]
fn seated_faces_hold_to_the_accuracy_at_cells_its_size_sets() {
    let s = sc("seat");
    let seat = s.model("seat.ink", "(import \"std\")\n(def f (max (box 2 2 2) (move (box 0.03 0.03 0.03) 1.015 0 0)))\n(require seated (empty f) (accuracy 0.01))\n");
    let a = run(&s, &["require", &seat])["requirements"][0].clone();
    let b = run(&s, &["require", &seat, "--res", "2e-4"])["requirements"][0].clone();
    assert!(a["accuracy"] == 0.01 && b["res_given"] == 2e-4 && verdict(&a) == "holds" && verdict(&b) == "holds", "{}\n{}", pretty(&a), pretty(&b));
    let flush = s.model("flush.ink", "(import \"std\")\n(def f (max (box 20 20 20) (move (box 10 10 10) 15 0 0)))\n(require seated (empty f))\n");
    let a = &run(&s, &["require", &flush])["requirements"][0];
    assert!(verdict(a) == "holds" && a["accuracy"] == 0.05 && f(&a["res"]) >= 0.025, "{}", pretty(a));
}

const APART: &str = "(import \"std\")\n\
    (fn gear (n) (subtract (extrude-z (involute-gear-2d n 1 20 0.0851) 0 8) (cylinder-z 2 20)))\n\
    (body pinion (shape (gear 15)))\n(body wheel (shape (gear 45)))\n\
    (assembly root (instance p pinion)\n  (instance w wheel (at (rot-z (mesh-turn 15 45 0 0)) (move (mesh-distance 15 45 1) 0 0)))";

#[test]
fn a_mesh_holds_its_gears_whatever_their_backlash() {
    let s = sc("mesh-apart");
    let held = s.model("mesh-held.ink", &format!("{APART}\n  (relate p w (gear-mesh 15 45 1 20 0.1702)))\n"));
    let r = short(&s, &[&held]);
    assert!(!r.is_empty() && r.values().all(|v| v == "holds"), "{r:?}");
}

const TURNED: &str = "(import \"std\")\n(fn gear (n) (subtract (extrude-z (involute-gear-2d n 1 20 0.1) 0 8) (cylinder-z 2 20)))\n\
    (body pinion (shape (gear 15)))\n(body wheel (shape (place (gear 45) (at (rot-y 90)))))\n\
    (assembly root (instance p pinion)\n\
    \x20 (instance w wheel (at (rot-y -90) (rot-z (mesh-turn 15 45 0 0)) (move (mesh-distance 15 45 1) 0 0)))\n";

fn all_hold() -> BTreeMap<String, String> {
    map([("centre-distance", "holds"), ("faces-meet", "holds"), ("parallel-axes", "holds")])
}

#[test]
fn a_gear_whose_axis_is_not_its_z_is_related_at_a_frame_on_its_axis() {
    let s = sc("mesh-framed");
    let r = short(&s, &[&s.model("mesh-framed.ink", &format!("{TURNED}  (relate p (w (at (rot-y 90))) (gear-mesh 15 45 1 20 0.2)))\n"))]);
    assert_eq!(r, all_hold(), "at (PATH FRAME)");
    let r = short(&s, &[&s.model("mesh-unframed.ink", &format!("{TURNED}  (relate p w (gear-mesh 15 45 1 20 0.2)))\n"))]);
    assert_eq!(r["parallel-axes"], "fails", "at its own frame its z is not its axis: {r:?}");
    let e = refused(&s, &["check", &s.model("mesh-end.ink", &format!("{TURNED}  (relate p (w (at) 2) (gear-mesh 15 45 1)))\n"))]);
    assert!(msg(&e).contains("(PATH FRAME)"), "an end neither a path nor (PATH FRAME): {}", pretty(&e));
}

#[test]
fn an_ends_frame_is_in_its_parts_own_coordinates() {
    let s = sc("end-frame");
    let d = run(
        &s,
        &[
            "interfere",
            &s.model(
                "zone-framed.ink",
                "(import \"std\")\n(body cube (shape (box 10 10 10)))\n(body block (shape (box 2 2 2)))\n\
        (assembly root (instance a cube) (instance b block (at (move 5 0 0)))\n\
        \x20 (relate (a (at (move 5 0 0))) b (lambda (fa fb sa sb) (relation corner (zone \"the corner\" (sphere 2))))))\n",
            ),
        ],
    );
    assert!(d["overlapping_pairs"] == 0 && verdict(&d["pairs"][0]) == "holds", "{}", pretty(&d["pairs"]));
    let named = "(import \"std\")\n(body cube (shape (box 10 10 10)) (frame hub (at (move 5 0 0))))\n(body block (shape (box 2 2 2)))\n\
        (assembly root (instance a cube (at (move 100 0 0))) (instance b block (at (move 200 0 0)))\n\
        \x20 (relate (a END) b (lambda (fa fb sa sb) (relation at (claim x (nth (get fa \"origin\") 0) 105 105)))))\n";
    assert_eq!(short(&s, &[&s.model("end-named.ink", &named.replace("END", "hub"))]), map([("x", "holds")]));
    let e = refused(&s, &["check", &s.model("end-frame-of.ink", &named.replace("END", "(frame-of a hub)"))]);
    assert!(msg(&e).contains("(PART NAME)"), "{}", pretty(&e));
}

#[test]
fn a_bevel_pairs_claims_fail_pushed_aside_tilted_or_slid_and_its_teeth_are_checked() {
    let s = sc("bevel");
    let bevel = "(import \"std\")\n(param push 0)\n(param side 0)\n(param tilt 0)\n(param slide 0)\n\
        (fn bevel (n d) (max (straight-bevel-gear n 1.5 20 0 (rad->deg d) 25.576 35.576) (- (len3 x y z) 40)))\n\
        (body pinion (shape (bevel 15 (atan2 15 45))))\n(body wheel (shape (bevel 45 (atan2 45 15))))\n\
        (assembly root (instance p pinion (at (move (* slide (sin (atan2 15 45))) 0 (+ push (* slide (cos (atan2 15 45)))))))\n\
        \x20 (instance w wheel (at (rot-y (+ 90 tilt)) (move 0 side 0)))\n\
        \x20 (relate p w (bevel-mesh 15 45 1.5 10 20 0.1)))\n";
    let b = s.model("bevel.ink", bevel);
    let r: Vec<Vec<String>> = [&[][..], &["--param", "push=0.1"], &["--param", "push=1"], &["--param", "side=0.5"], &["--param", "tilt=1"], &["--param", "slide=30"]]
        .iter()
        .map(|p| failed(&s, &[&[b.as_str()][..], *p].concat()))
        .collect();
    let want: [&[&str]; 6] = [&[], &[], &["apexes", "pitch-cones"], &["apexes"], &["pitch-cones", "square-axes"], &["apexes"]];
    assert!(r.iter().zip(want).all(|(x, y)| x == y), "{r:?}");
    let e = refused(&s, &["check", &s.model("bevel-centre.ink", &bevel.replace("(bevel-mesh 15 45", "(bevel-mesh (vec 15 16) 45"))]);
    assert!(msg(&e).contains("plain tooth counts"), "(vec teeth centre-teeth): {}", pretty(&e));
    let d = run(&s, &["interfere", &b]);
    assert!(verdict(&d["pairs"][0]) == "holds" && d["pairs"][0]["relations"][0].get("skipped").is_none(), "teeth checked, no zone: {}", pretty(&d["pairs"]));
    let a = &run(&s, &["check", &b])["assemblies"][0]["relations"][0];
    assert!(a["kind"] == "bevel-mesh" && f(&a["data"]["ratio"]) == 3.0 && (f(&a["data"]["pitch-angles"][0]) - 18.43494882).abs() < 1e-6, "{}", pretty(a));
}

#[test]
fn a_pinion_on_std_s_rack_meshes_and_fails_lifted_past_the_end_or_beside() {
    let s = sc("rack");
    let rk = s.model(
        "rack.ink",
        "(import \"std\")\n(param lift 0)\n(param slide 0)\n(param across 0)\n\
        (body pinion (shape (subtract (extrude-z (involute-gear-2d 20 1 20 0.05) 0 8) (cylinder-z 2 20))))\n\
        (body rack (shape (max (extrude-z (involute-rack-2d 1 20 0.05) 0 8) (slab-x -40 40) (- -4 y))))\n\
        (assembly root (instance p pinion (at (rot-z 9) (move slide (+ 10 lift) across))) (instance r rack)\n\
        \x20 (relate p r (rack-mesh 20 1 20 0.1)))\n",
    );
    let r: Vec<Vec<String>> =
        [&[][..], &["--param", "lift=0.3"], &["--param", "slide=200"], &["--param", "across=10"]].iter().map(|p| failed(&s, &[&[rk.as_str()][..], *p].concat())).collect();
    let want: [&[&str]; 4] = [&[], &["pitch-line"], &["faces-meet"], &["faces-meet"]];
    assert!(r.iter().zip(want).all(|(x, y)| x == y), "{r:?}");
    let d = run(&s, &["interfere", &rk]);
    let a = &run(&s, &["check", &rk])["assemblies"][0]["relations"][0];
    assert!(verdict(&d["pairs"][0]) == "holds" && (f(&a["data"]["lead"]) - std::f64::consts::PI * 20.0).abs() < 1e-6, "{}\n{}", pretty(&d["pairs"]), pretty(a));
    let text = std::fs::read_to_string(&rk).unwrap();
    let declared = |pa: &str| text.replace("(- -4 y))))", &format!("(- -4 y))) (attr rack (vec 1 {pa})))"));
    assert_eq!(failed(&s, &[&s.model("rack-20.ink", &declared("20"))]), Vec::<String>::new());
    assert_eq!(failed(&s, &[&s.model("rack-25.ink", &declared("25"))]), ["b-pressure-angle"]);
    let racks = "(body rack (shape (shape-of rack1)) (attr rack (vec 1 20)))\n(assembly racks (instance a rack) (instance b rack (at (move 0 -20 0))))\n(assembly root";
    let two = text.replace("(body rack ", "(body rack1 ").replace("(instance r rack)", "(instance r racks)").replace("(assembly root", racks);
    let e = refused(&s, &["require", &s.model("rack-two.ink", &two)]);
    assert!(msg(&e).contains("'r' is an assembly"), "{}", pretty(&e));
    let e = refused(&s, &["require", &s.model("rack-gear.ink", &text.replace("(- -4 y))))", "(- -4 y))) (attr gear (vec 20 1 20)))"))]);
    assert!(msg(&e).contains("'gear' is not how this end declares"), "{}", pretty(&e));
}

#[test]
fn a_mesh_whose_pinion_is_built_with_its_assemblys_argument_loads_and_holds() {
    let s = sc("mesh-swapped");
    let m = s.model(
        "mesh-swapped.ink",
        "(import \"std\")\n(fn gear (n) (subtract (extrude-z (involute-gear-2d n 1 20 0.1) 0 8) (cylinder-z 2 20)))\n\
        (body (pinion (n 15)) (shape (gear n)))\n(body wheel (shape (gear 45)))\n\
        (assembly (pair (k 15)) (instance p (pinion k))\n\
        \x20 (instance w wheel (at (rot-z (mesh-turn k 45 0 0)) (move (mesh-distance k 45 1) 0 0)))\n\
        \x20 (relate p w (gear-mesh k 45 1 20 0.2)))\n(assembly root (instance g (pair 16)))\n",
    );
    assert_eq!(short(&s, &[&m]), all_hold());
}

#[test]
fn a_backlash_written_where_the_pressure_angle_goes_is_an_error_naming_the_order() {
    let s = sc("mesh-old");
    let e = refused(&s, &["check", &s.model("mesh-old.ink", &format!("{APART}\n  (relate p w (gear-mesh 15 45 1 0.1702 20)))\n"))]);
    assert!(msg(&e).contains("pa [backlash [efficiency]]"), "{}", pretty(&e));
}

const LIFTED: &str = "(import \"std\")\n(param lift 0)\n(fn gear (n) (subtract (extrude-z (involute-gear-2d n 1 20 0.1) 0 8) (cylinder-z 2 20)))\n\
    (body pinion (shape (gear 15)))\n(body wheel (shape (gear 45)))\n\
    (assembly root (instance p pinion)\n  (instance w wheel (at (rot-z (mesh-turn 15 45 0 0)) (move (mesh-distance 15 45 1) 0 lift)))\n\
    \x20 (relate p w (gear-mesh 15 45 1)))\n";

#[test]
fn faces_meet_is_read_off_both_shapes_where_the_mates_teeth_work() {
    let s = sc("mesh-faces");
    let m = s.model("mesh-lift.ink", LIFTED);
    let d = run(&s, &["require", &m]);
    assert_eq!(statuses(&d).into_iter().map(|(k, v)| (k.rsplit('/').next().unwrap().to_string(), v)).collect::<BTreeMap<_, _>>(), all_hold());
    let fm = d["requirements"].as_array().unwrap().iter().find(|x| x["name"].as_str().unwrap().ends_with("faces-meet")).unwrap();
    let (v, hi) = (f(&fm["terms"]["faces-meet"]), f(&fm["terms"]["hi"]));
    assert!(7.9 < v && v < 8.4 && hi > 2.0 * v - 1e-6, "{}", pretty(fm));
    assert_eq!(short(&s, &[&m, "--param", "lift=100"]), map([("centre-distance", "holds"), ("faces-meet", "fails"), ("parallel-axes", "holds")]));
    let disc = s.model("mesh-disc.ink", &LIFTED.replace("(body pinion (shape (gear 15)))", "(body pinion (shape (extrude-z (circle-2d 5) 0 8)))"));
    let e = refused(&s, &["check", &disc]);
    assert!(msg(&e).contains("where its mate's teeth work"), "{}", pretty(&e));
    let shafted = s.model("mesh-shaft.ink", &LIFTED.replace("(body pinion (shape (gear 15)))", "(body pinion (shape (min (gear 15) (move (cylinder-z 6.2 30) 0 0 23))))"));
    assert_eq!(short(&s, &[&shafted, "--param", "lift=20"])["faces-meet"], "fails");
}

#[test]
fn a_mesh_of_a_param_module_loads_and_one_reading_a_toleranced_face_is_unknown_over_its_range() {
    let s = sc("mesh-params");
    let pmod = LIFTED
        .replace("(import \"std\")", "(import \"std\")\n(param module 1)")
        .replace("(involute-gear-2d n 1 20 0.1)", "(involute-gear-2d n module 20 0.1)")
        .replace("(mesh-distance 15 45 1)", "(mesh-distance 15 45 module)")
        .replace("(gear-mesh 15 45 1)", "(gear-mesh 15 45 module)");
    let pm = s.model("mesh-pmod.ink", &pmod);
    assert_eq!(short(&s, &[&pm]), all_hold());
    assert_eq!(short(&s, &[&pm, "--param", "module=1.5"]), all_hold(), "at module 1.5");
    let tol = LIFTED
        .replace("(param lift 0)", "(param lift 0)\n(param w 8 (tol -0.1 0.1))")
        .replace("(body wheel (shape (gear 45)))", "(fn wide (n h) (subtract (extrude-z (involute-gear-2d n 1 20 0.1) 0 h) (cylinder-z 2 20)))\n(body wheel (shape (wide 45 w)))")
        + "(require wide (value w > 7))\n";
    let t = s.model("mesh-tol.ink", &tol);
    let d = run(&s, &["require", &t]);
    let a: BTreeMap<&str, &Value> = d["requirements"].as_array().unwrap().iter().map(|x| (x["name"].as_str().unwrap().rsplit('/').next().unwrap(), x)).collect();
    assert!(
        a["wide"]["status"] == "holds"
            && ["centre-distance", "faces-meet"].iter().all(|n| a[n]["status"] == "unknown" && a[n]["unavailable"].as_str().unwrap_or("").contains("ranged w")),
        "{}",
        pretty(&d["requirements"])
    );
    let r = short(&s, &[&t, "--nominal"]);
    assert!(r.len() == 4 && r.values().all(|v| v == "holds"), "at its values: {r:?}");
    let moving = LIFTED
        .replace("(param lift 0)", "(param lift 0)\n(t-span 0 1s)")
        .replace("(body wheel (shape (gear 45)))", "(body wheel (shape (subtract (extrude-z (involute-gear-2d 45 1 20 0.1) 0 (+ 8 (/ t 1s))) (cylinder-z 2 20))))");
    let e = refused(&s, &["check", &s.model("mesh-moving.ink", &moving)]);
    assert!(msg(&e).contains("KIND read a box of a part that moves"), "{}", pretty(&e));
}

#[test]
fn a_contact_zone_read_as_0_excuses_no_overlap() {
    let s = sc("zone-0");
    for at in ["", " (slide x (* 1mm/s t))"] {
        let m = s.model(
            "zone.ink",
            &format!(
                "(import \"std\")\n(param zone 0)\n(body b (shape (box 2 2 2)))\n(assembly root (instance a b (at){at}) (instance b b (at){at}) (contact a b zone))\n(t-span 0 1s)\n"
            ),
        );
        let d = run(&s, &["interfere", &m]);
        assert!(d["pairs"][0]["status"] == "fails", "{at}: {}", pretty(&d));
    }
}
