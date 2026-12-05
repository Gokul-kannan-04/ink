use crate::common::*;
use serde_json::{Value, json};
use std::collections::BTreeMap;

const CRATE: &str = "(max (box 60 60 1) (* (sin (* 20 x)) (sin (* 20 y))))";

fn message_has(value: &Value, expected: &[&str]) {
    let message = value.as_str().expect("diagnostic message");
    for text in expected {
        assert!(message.contains(text), "expected {text:?} in {message}");
    }
}

fn same(a: &Value, b: &Value) -> bool {
    match (a, b) {
        (Value::Number(x), Value::Number(y)) => x.as_f64() == y.as_f64(),
        (Value::Array(x), Value::Array(y)) => x.len() == y.len() && x.iter().zip(y).all(|(p, q)| same(p, q)),
        (Value::Object(x), Value::Object(y)) => x.len() == y.len() && x.iter().all(|(k, v)| y.get(k).is_some_and(|w| same(v, w))),
        _ => a == b,
    }
}

fn n(v: &Value) -> f64 {
    v.as_f64().unwrap_or(f64::NAN)
}

fn has(v: &Value, text: &str) -> bool {
    v.as_str().is_some_and(|s| s.contains(text))
}

fn any_has(v: &Value, text: &str) -> bool {
    v.as_array().is_some_and(|a| a.iter().any(|w| has(w, text)))
}

fn by(v: &Value, key: &str) -> BTreeMap<String, Value> {
    v.as_array().unwrap_or_else(|| panic!("not a list: {}", pretty(v))).iter().map(|r| (r[key].as_str().unwrap_or("?").to_string(), r.clone())).collect()
}

fn fresh<S: AsRef<std::ffi::OsStr>>(sc: &Scratch, args: impl IntoIterator<Item = S>) -> Ink {
    sc.ink(args).env("INK_NO_CACHE", "1")
}

fn first(d: &Value) -> Value {
    d["requirements"][0].clone()
}

fn deadline(secs: f64) -> String {
    let now = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).unwrap().as_secs_f64();
    format!("{:.3}", now + secs)
}

#[test]
fn a_timed_query_loads_std_sweeps() {
    let sc = Scratch::new("timed-sweeps");
    for (name, field) in [
        ("sweep", "(sweep (rect-2d 2 2) (vec (vec 0 0 0) (vec 10 0 0)) (vec 0 0 1))"),
        ("path-sweep", "(path-sweep (rect-2d 2 2) (path (vec (path-line (vec 0 0 0) (vec 10 0 0))) (vec 0 0 1)))"),
    ] {
        let file =
            sc.model(&format!("{name}.ink"), &format!("(import \"std\")\n(body swept (shape {field}))\n(assembly root (instance a swept) (instance b swept (at (move 0 3 0))))"));
        for command in ["interfere", "render", "mass"] {
            let d = fresh(&sc, [command, &file, "--timeout", "0.000001"]).ok();
            assert_eq!(d["stopped"], true, "{name} / {command}: {d}");
        }
    }
}

#[test]
fn a_stopped_enclosure_does_not_say_a_shape_is_unbounded() {
    let sc = Scratch::new("timed-enclosures");
    let file = sc.model("far.ink", "(import \"std\")\n(body part (shape (move (box 2 2 2) 2000 0 0)))");
    for command in ["bounds", "mass", "check", "render", "slice", "components"] {
        let d = fresh(&sc, [command, &file, "--timeout", "0.000001"]).ok();
        let text = d.to_string();
        assert_eq!(d["stopped"], true, "{command}: {d}");
        assert!(!text.contains("not proven bounded") && !text.contains("\"unbounded\":true") && !text.contains("\"empty\":true"), "{command}: {d}");
    }

    let published = sc.model("published.ink", "(import \"std\")\n(body part (shape (box 10 10 10)) (attr mass 1g))");
    let d = fresh(&sc, ["mass", &published, "--timeout", "0.000001"]).ok();
    assert_eq!(d["stopped"], true, "{d}");
    message_has(&d["reason"], &["published mass", "stopped by the time limit"]);

    let contact = sc.model("contact.ink", "(import \"std\")\n(body part (shape (box 2 2 2)))\n(assembly root (instance a part) (instance b part) (contact a b (box 3 3 3)))");
    let d = fresh(&sc, ["require", &contact, "--timeout", "0.000001"]).ok();
    assert!(d["stopped"] == true && d["all_yes"] == false, "{d}");
    message_has(&d["reason"], &["contact zone", "stopped by the time limit"]);
}

#[test]
fn an_interfere_stopped_before_planning_has_no_pair_counts() {
    let sc = Scratch::new("st-interfere-cli-timeout");
    let blocks: String = (0..6).map(|i| format!(" (instance s{i} block (at (move {} 0 0)))", 3 * i)).collect();
    let slid = sc.model(
        "timeout-slide.ink",
        &format!(
            "(import \"std\")\n(t-span 0 1s)\n(body block (shape (box 2 2 2)))\n\
             (assembly root (instance m block (at (move (* 15 (/ t 1s)) 0 1.5))){blocks})\n"
        ),
    );
    let stopped = [fresh(&sc, ["interfere", &slid]).env("INK_DEADLINE", deadline(-1.0)).ok(), fresh(&sc, ["interfere", &slid, "--timeout", "0.000001"]).ok()];
    for d in stopped {
        assert!(d["stopped"] == true && d["planning_incomplete"] == true && d["pairs"] == json!([]), "{}", pretty(&d));
        for key in ["pairs_apart_by_bounding_boxes", "overlapping_pairs", "undecided_pairs", "near_pairs"] {
            assert!(d.get(key).is_none(), "{}", pretty(&d));
        }
    }

    let done = fresh(&sc, ["interfere", &slid, "--timeout", "2min"]).ok();
    assert!(done.get("stopped").is_none() && done["overlapping_pairs"].as_u64().unwrap_or(0) >= 1, "{}", pretty(&done));
}

#[test]
fn interfere_counts_an_estimated_overlap_in_its_total() {
    let sc = Scratch::new("interfere-estimated-overlap");
    let model = sc.model(
        "sampled.ink",
        r#"(import "std")
(body block (shape (box 2 2 2)))
(body sampled (shape (grid-bake (box 2 2 2) (res 0.25))))
(assembly root (instance a block) (instance b sampled))"#,
    );
    let threads = std::env::var("RAYON_NUM_THREADS").unwrap_or_else(|_| THREADS.into());
    let d = fresh(&sc, ["interfere", &model]).env("RAYON_NUM_THREADS", threads).ok();
    assert_eq!(d["pairs"].as_array().unwrap().len(), 1);
    assert_eq!(d["pairs"][0]["status"], "fails");
    assert_eq!(d["pairs"][0]["accuracy"], Value::Null);
    assert_eq!(d["overlapping_pairs"], 1);
    assert_eq!(d["overlapping_pairs_estimated"], 1);
}

#[test]
fn a_pair_with_a_moving_field_gives_the_same_rows_on_one_and_four_threads() {
    let sc = Scratch::new("interfere-thread-count");
    let model = sc.model(
        "moving-field.ink",
        "(import \"std\")\n(t-span 0 1s)\n(body base (shape (box 10 10 2)))\n\
         (body moving (shape (move (cylinder-z (+ 1 (/ t 1s)) 2) (* 8 (/ t 1s)) 0 0)))\n\
         (assembly root (instance m moving (at (move 0 0 1.75)))\n\
           (instance a base (at (move 7 0 0))) (instance b base (at (move 16.75 0 0))))\n",
    );
    let rows = |threads: &str| {
        let mut doc = fresh(&sc, ["interfere", &model]).env("RAYON_NUM_THREADS", threads).ok();
        let rows = doc["pairs"].as_array_mut().unwrap();
        for row in rows.iter_mut() {
            let row = row.as_object_mut().unwrap();
            row.remove("ms");
            row.remove("cached");
        }
        rows.clone()
    };
    let one = rows("1");
    assert!(one.len() >= 2 && one.iter().any(|row| verdict(row) == "fails"), "{one:?}");
    assert_eq!(one, rows("4"));
}

#[test]
fn an_interfere_stopped_during_upgrades_keeps_its_decided_pairs() {
    let sc = Scratch::new("st-interfere-upgrade-stop");
    let model = "(import \"std\")\n(t-span 0 3s)\n(def centres (* 0.5 (- 200 (* 2 pi 25))))\n(def moved (* 30 (/ t 1s)))\n\
         (def tread (belt-loop-path (vec (vec (* -0.5 centres) 0 25 1) (vec (* 0.5 centres) 0 25 1))))\n\
         (body slat (shape (move (box 18.5 4 50) 10 -2 0)))\n(body roller (shape (cylinder-z 24.8 56)))\n\
         (assembly root (instance r0 roller (at (move (* -0.5 centres) 0 0)) (turn z (rad->deg (/ (neg moved) 25))))\n\
          (for i (range 6) (instance slat-$i slat (path-link-at tread (- (* i 20) moved) 20))))\n";
    let f = sc.model("belt.ink", model);
    let log = sc.path("progress.jsonl");
    let (at, (d, cpu)) = once_the_work_runs(2.0, |at| {
        _ = std::fs::remove_file(&log);
        let (limit, stop) = stop_at(at);
        let (d, cpu) = fresh(&sc, ["interfere", &f]).env("INK_DEADLINE", limit).env("INK_PROGRESS", &log).cpu_past(stop);
        let all_begun = d["pairs"].as_array().is_some_and(|p| p.iter().all(|p| !has(&p["hint"], "not checked")));
        (d["stopped"] == json!(true) && all_begun, (d, cpu))
    });
    let mut first_decided: BTreeMap<String, String> = BTreeMap::new();
    for l in std::fs::read_to_string(&log).unwrap_or_default().lines().filter_map(|l| serde_json::from_str::<Value>(l).ok()) {
        if let Some(st) = l["status"].as_str()
            && st != "unknown"
        {
            first_decided.entry(l["done"].to_string()).or_insert_with(|| st.to_string());
        }
    }
    let pairs = d["pairs"].as_array().cloned().unwrap_or_default();
    let clobbered: Vec<&Value> =
        pairs.iter().filter(|p| first_decided.get(&p["pair"].to_string()).is_some_and(|was| verdict(p) == "unknown" || (was == "fails" && verdict(p) != "fails"))).collect();
    let every = pairs.len() as f64 + n(&d["pairs_apart_by_bounding_boxes"]) == (7 * 6 / 2) as f64;
    assert!(
        cpu < 2.0 * PAST_CPU_S && every && !first_decided.is_empty() && clobbered.is_empty(),
        "{cpu:.2} CPU s past stop at {at} s, {} clobbered of {} decided: {}",
        clobbered.len(),
        first_decided.len(),
        pretty(&d)
    );
}

#[test]
fn mass_reads_the_materials_density_else_its_density_attr_and_a_density_named_that_a_body_lacks_is_an_error() {
    let sc = Scratch::new("st-material");
    let mat = sc.model(
        "mat.ink",
        "(import \"std\")\n(body a (shape (box 20 20 20)) (attr material \"petg\"))\n(body b (shape (box 20 20 20)) (attr material \"petg\") (attr density 2g/cm3))\n",
    );
    let m: BTreeMap<String, f64> = by(&sc.ink(["mass", &mat]).ok()["targets"], "target").into_iter().map(|(k, v)| (k, n(&v["mass"]))).collect();
    assert!((m["a"] - 10.16).abs() < 0.01 && (m["b"] - 16.0).abs() < 0.01, "{m:?}");
    let e = sc.ink(["mass", &mat, "--density", "densitty"]).err()["error"].clone();
    assert!(e["message"] == "'a' has no attr 'densitty'" && e["hint"] == "its attrs: material", "mass: {}", pretty(&e));
}

#[test]
fn a_distant_body_keeps_its_moments_and_a_negative_density_is_refused() {
    let sc = Scratch::new("mass-far");
    let far = sc.model(
        "far.ink",
        "(import \"std\")\n(body cube (shape (move (box 1 1 1) 100000000 100000000 100000000)) (attr density 0.001g/mm3))\n(assembly root (instance cube cube))\n",
    );
    let d = sc.ink(["mass", &far, "--target", "root", "--keys", "mass,principal_moments"]).ok();
    let p = d["total"]["principal_moments"].as_array().cloned().unwrap_or_default();
    assert!(p.len() == 3 && p.iter().all(|v| (v.as_f64().unwrap() * 6000.0 - 1.0).abs() < 1e-6), "{}", pretty(&d));
    let signed = sc.model("signed.ink", "(import \"std\")\n(body b (shape (box 2 2 2)) (attr mx (- x 2)))\n");
    let e = sc.ink(["mass", &signed, "--density", "mx"]).err()["error"].clone();
    assert!(has(&e["message"], "--density mx on 'b'") && has(&e["message"], "-3.95"), "{}", pretty(&e));
}

const BARE: &str = r#"(import "std")
(body steel (shape (box 10 10 10)) (attr material "steel"))
(body bare (shape (box 10 10 10)))
(def shape (box 10 10 10))
(assembly root (instance a steel) (instance b bare (at (move 20 0 0))) (instance c bare (at (move 40 0 0))))
"#;

#[test]
fn a_body_with_no_density_has_no_mass_and_the_total_names_it_once_by_body() {
    let sc = Scratch::new("st-bare");
    let bare = sc.model("bare.ink", BARE);
    let d = sc.ink(["mass", &bare]).ok();
    let t = by(&d["targets"], "target");
    let b = &t["root/b"];
    let no_mass = &d["total"]["no_mass"];
    assert!(
        (n(&t["root/a"]["mass"]) - 7.85).abs() < 0.01
            && b["mass"].is_null()
            && b["center_of_mass"].is_null()
            && b["density"].is_null()
            && (n(&b["volume"]["estimate"]) / 1000.0 - 1.0).abs() < 0.02
            && t.values().all(|x| x.get("no_mass").is_none())
            && d["total"]["mass"].is_null()
            && d["total"]["without_mass"] == json!({"bare": ["root/b", "root/c"]})
            && has(no_mass, "(attr material NAME)")
            && has(no_mass, "--target T --density"),
        "{}",
        pretty(&d)
    );
    let d = sc.ink(["mass", &bare, "--target", "shape", "--keys", "mass,inertia"]).ok();
    assert!(d["targets"][0]["mass"].is_null() && d["targets"][0]["inertia"].is_null() && d["total"]["without_mass"] == json!({"shape": ["shape"]}), "{}", pretty(&d));
}

#[test]
fn a_claim_over_a_body_with_no_density_names_it_and_its_file() {
    let sc = Scratch::new("st-bare-claim");
    sc.model("bare.ink", BARE);
    let claim = sc.model("bare-claim.ink", "(import \"bare.ink\" as k)\n(assembly root (instance b k.bare))\n(require light (integral root (attr density) < 10))\n");
    let e = sc.ink(["check", &claim]).err()["error"].clone();
    let m = e["message"].as_str().unwrap_or("");
    assert!(
        m.starts_with("'root/b' (body 'k.bare' in ")
            && m.ends_with("bare.ink) has no attr 'density'")
            && has(&e["hint"], "Give its body (attr material NAME) or (attr density 7.85g/cm3) in the file that defines it")
            && has(&e["hint"], "an assembly placing it a published (attr mass M)"),
        "{}",
        pretty(&e)
    );
}

#[test]
fn an_assemblys_published_mass_is_shared_by_its_bodies_measured_at_the_params_defaults() {
    let sc = Scratch::new("st-drive-mass");
    let am = sc.model(
        "drive-mass.ink",
        r#"(import "std")
(param w 10)
(body case (shape (box w 10 10)))
(body out (shape (move (box 2 2 2) 0 0 6)))
(body shaft (shape (move (box 1 1 4) 3 0 0)) (attr material "steel"))
(assembly (drive (angle 0)) (attr mass 20g) (instance case case) (instance o1 out) (instance o2 out (at (move 5 0 0)))
  (instance s shaft (at) (turn z angle)))
"#,
    );
    let d = sc.ink(["mass", &am, "--target", "drive"]).ok();
    let t = by(&d["targets"], "target");
    assert!(
        (n(&d["total"]["mass"]) - 20.0).abs() < 1e-6
            && (n(&t["drive/s"]["mass"]) - 4.0 * 0.00785).abs() < 1e-4
            && t["drive/o1"]["mass"] == t["drive/o2"]["mass"]
            && t["drive/case"]["density"].as_str().is_some_and(|s| s.starts_with("published mass of 'drive', less what its bodies with a density of their own weigh")),
        "{}",
        pretty(&d)
    );
    let d = sc.ink(["mass", &am, "--target", "drive", "--param", "w=20"]).ok();
    assert!((n(&d["total"]["mass"]) - (20.0 + n(&d["targets"][0]["mass"]) / 2.0)).abs() < 1e-3, "{}", pretty(&d));
}

#[test]
fn an_assemblys_mass_that_gives_no_body_a_density_is_a_warning() {
    let sc = Scratch::new("st-inert");
    let inert = sc.model(
        "inert-mass.ink",
        r#"(import "std")
(body plate (shape (box 50 50 5)) (attr material "aluminum-6061"))
(body post (shape (move (cylinder-z 5 40) 0 0 20)) (attr material "steel"))
(assembly root (attr mass 5000g) (instance p plate) (instance q post))
"#,
    );
    let c = sc.ink(["check", &inert, "--load"]).ok();
    let (w, a) = (&c["warnings"], &c["assemblies"][0]["mass"]);
    let d = sc.ink(["mass", &inert]).ok();
    let want = 50.0 * 50.0 * 5.0 * 0.0027 + std::f64::consts::PI * 25.0 * 40.0 * 0.00785;
    assert!(
        w.as_array().is_some_and(|w| w.len() == 1)
            && has(&w[0], "the (attr mass ...) of assembly 'root' gives no body a density")
            && n(&a["published"]) == 5000.0
            && a["met"].is_null()
            && a["why"].as_str().is_some_and(|s| s.starts_with("gives no body a density"))
            && (n(&d["total"]["mass"]) - want).abs() < 1.0,
        "{}\n{}\n{}",
        pretty(w),
        pretty(a),
        pretty(&d["total"])
    );
}

#[test]
fn check_warns_of_a_mass_too_dense_for_its_bodies_boxes_as_mass_refuses_it() {
    let sc = Scratch::new("st-dense");
    let dense = sc.model("dense.ink", "(import \"std\")\n(body payload (shape (box 60 30 20)) (attr mass 1.2kg))\n(assembly root (instance p payload))\n");
    let c = sc.ink(["check", &dense]).ok();
    let m = sc.ink(["mass", &dense]).err();
    assert!(
        any_has(&c["warnings"], "payload.mass-density: 1200 g published mass implies density at least 0.03")
            && any_has(&c["warnings"], "its bodies' boxes hold at most 36")
            && has(&m["error"]["message"], "do not establish the expected 0.00000005..0.023"),
        "{}\n{}",
        pretty(&c["warnings"]),
        pretty(&m)
    );
}

#[test]
fn a_full_check_warns_of_a_published_mass_that_cannot_be_weighed_and_load_measures_none() {
    let sc = Scratch::new("st-heavy");
    let heavy = sc.model(
        "heavy-mass.ink",
        "(import \"std\")\n(body s (shape (box 20 20 20)) (attr material \"steel\"))\n(body c (shape (move (box 5 5 5) 0 0 20)))\n(assembly root (attr mass 20g) (instance s s) (instance c c))\n",
    );
    let (c, cl) = (sc.ink(["check", &heavy]).ok(), sc.ink(["check", &heavy, "--load"]).ok());
    let (a, al) = (&c["assemblies"][0]["mass"], &cl["assemblies"][0]["mass"]);
    assert!(
        any_has(&c["warnings"], "more than its published 20 g")
            && cl["warnings"] == json!([])
            && n(&a["published"]) == 20.0
            && a["met"] == json!(false)
            && has(&a["why"], "more than its published 20 g")
            && same(al, &json!({"published": 20, "met": null, "why": "checked by ink check, not with --load"})),
        "{}\n{}\n{}\n{}",
        pretty(&c["warnings"]),
        pretty(&cl["warnings"]),
        pretty(a),
        pretty(al)
    );
}

#[test]
fn a_published_mass_nothing_weighs_does_not_refuse_a_toleranced_claim() {
    let sc = Scratch::new("st-tol-mass");
    let base = "(import \"std\")\n(param w 20 (tol -0.5 0.5))\n(body b (shape (box w 10 10)) (attr mass 10g))\n(require fits (subset (shape-of b) (box 30 30 30)))\n";
    let a = sc.ink(["require", &sc.model("tol-mass.ink", base)]).ok();
    let r = sc.ink(["require", &sc.model("tol-weighed.ink", &format!("{base}(require light (integral b (attr density) < 200))\n"))]).err();
    assert!(a["counts"] == json!({"yes": 1}) && has(&r["error"]["message"], "depends on ranged 'w'"), "{}\n{}", pretty(&a), pretty(&r));
}

#[test]
fn a_proof_rests_on_no_more_than_the_field_shows() {
    let sc = Scratch::new("field-shows");
    let src = "(import \"std\")\n(require zero (value (- (+ 1e16 (+ (- x x) 0.5)) 1e16) <= 0))\n(require times (value (- (+ 1e16 (+ (* 0 x) 0.5)) 1e16) <= 0))\n\
               (require written (value (- (+ 1e16 0.5) 1e16) <= 0))\n";
    let d = sc.ink(["require", &sc.model("fold.ink", src)]).any();
    let status = |name: &str| d["requirements"].as_array().unwrap().iter().find(|r| r["name"] == name).unwrap()["status"].clone();
    assert!(status("zero") != "holds" && status("times") != "holds" && status("written") == "fails", "{}", pretty(&d));
    let time = "(import \"std\")\n(t-span 0 1s)\n(require of-t (value (- (+ 1e16 (+ (* 0 (/ t 1s)) 0.5)) 1e16) <= 0))\n";
    let d = sc.ink(["require", &sc.model("time.ink", time)]).any();
    assert_ne!(d["requirements"][0]["status"], "holds", "{}", pretty(&d));
    let band = sc.model("band.ink", "(import \"std\")\n(body b (shape (- (- (+ 1e16 (+ (* 0 x) 0.5)) 1e16) 0.3)))\n");
    let e = sc.ink(["eval", &band, "--points", "[[0,0,0]]"]).any();
    let row = &e["targets"][0]["results"]["rows"][0];
    let at = |key: &str| e["targets"][0]["results"]["columns"].as_array().unwrap().iter().position(|c| c == key).map(|i| row[i].clone());
    assert!(at("inside") == Some(Value::Null) && at("band").is_some_and(|b| b[0].as_f64() < Some(0.2) && b[1].as_f64() > Some(0.2)), "{}", pretty(&e));
    let warp = "(import \"std\")\n(def s (select y -1 1))\n(def k (+ 0.001 (* 3 (abs (* (- x s) (+ x s))))))\n(def f (- (* (square x) x) (* 3 x)))\n\
                (def folded (warp (lipschitz k f) s y z))\n(require range-claim (range folded -3 -1 (box 2 2 2)))\n";
    let d = sc.ink(["require", &sc.model("warp.ink", warp)]).any();
    assert_eq!(d["requirements"][0]["status"], "fails", "{}", pretty(&d));
}

#[test]
fn a_typical_strength_makes_a_claim_on_it_an_estimate() {
    let sc = Scratch::new("typical-strength");
    let src = "(import \"std\")\n(def stress 30)\n(require pla (value stress < (get (material \"pla\") \"yield\")))\n\
               (require al (value stress < (* 0.8 (get (material \"aluminum-6061-t6-extrusion\") \"yield\"))))\n(require written (value stress < 51))\n";
    let d = sc.ink(["require", &sc.model("strength.ink", src)]).ok();
    let row = |name: &str| d["requirements"].as_array().unwrap().iter().find(|r| r["name"] == name).unwrap().clone();
    let pla = row("pla");
    assert!(verdict(&pla) == "holds estimate" && pla["typical_strengths"] == json!(["pla-prusament-fff-horizontal yield (datasheet typical)"]), "{}", pretty(&pla));
    for name in ["al", "written"] {
        assert!(verdict(&row(name)) == "holds" && row(name).get("typical_strengths").is_none(), "{}", pretty(&row(name)));
    }
}

#[test]
fn a_published_masss_tolerance_reaches_what_shares_it() {
    let sc = Scratch::new("mass-tolerance");
    let src = |m: &str, bound: &str| {
        format!(
            "(import \"std\")\n(param m {m})\n(body known (shape (sphere 10)) (attr density 0.001g/mm3))\n(body plug (shape (box 1 1 1)))\n\
             (assembly root (attr mass m) (instance b known) (instance p plug (at (move 12 0 0))))\n(require light (integral root/p (attr density) < {bound}))\n"
        )
    };
    let ask = |name: &str, m: &str, bound: &str| {
        let d = sc.ink(["require", &sc.model(name, &src(m, bound))]).any();
        d["requirements"][0].clone()
    };
    let tol = "4.19g (tol -0.5mg 0.5mg)";
    assert_eq!(verdict(&ask("wide.ink", tol, "3mg")), "holds estimate");
    let tight = ask("tight.ink", tol, "1.3mg");
    assert!(verdict(&tight).starts_with("fails") && tight["value"].as_f64().is_some_and(|v| v > 1.3e-3), "{}", pretty(&tight));
    assert_eq!(verdict(&ask("exact.ink", "4.19g", "1.3mg")), "holds estimate");
    let none = ask("none.ink", "4.1888g (tol -2mg 2mg)", "1.3mg");
    assert!(none["status"] == "unknown" && pretty(&none).contains("leaves these bodies nothing"), "{}", pretty(&none));
}

#[test]
fn bodies_sharing_a_published_mass_keep_theirs_as_one_deforms() {
    let sc = Scratch::new("kept-share");
    let m = sc.model(
        "spring.ink",
        "(import \"std\")\n(t-span 0 2s)\n(body base (shape (box 20 20 10)))\n(body spring (shape (move (cylinder-z 5 (- 20 (* 5 (/ t 1s)))) 30 0 0)))\n\
         (assembly root (attr mass 100g) (instance b base) (instance s spring))\n",
    );
    let at = |t: &str| -> Vec<f64> {
        let d = ink(["mass", &m, "--t", t]);
        d["targets"].as_array().unwrap().iter().map(|x| x["mass"].as_f64().unwrap()).collect()
    };
    let (start, later) = (at("0"), at("1.5"));
    assert!((start[0] + start[1] - 100.0).abs() < 0.5 && (start[0] - 71.8).abs() < 0.3, "{start:?}");
    for (a, b) in start.iter().zip(&later) {
        assert!((a - b).abs() < 0.05 * a / 100.0 + 1e-6, "{start:?} then {later:?}");
    }
}

#[test]
fn a_published_mass_whose_volume_does_not_settle_loads_and_says_so() {
    let sc = Scratch::new("st-sheet");
    let sheet = sc.model("sheet.ink", &format!("(import \"std\")\n(body sheet (shape {CRATE}) (attr mass 2.7g))\n"));
    let s = sc.ink(["mass", &sheet]).ok();
    assert!(
        (n(&s["total"]["mass"]) / 2.7 - 1.0).abs() < 0.02
            && has(&s["targets"][0]["unsettled"], "halving")
            && has(&s["unsettled"]["sheet.mass-density"], "halving")
            && s["solved_inputs"] == json!(["sheet.mass-density"]),
        "{}",
        pretty(&s)
    );
    let claims = sc.model("claims.ink", r#"(import "sheet.ink") (require weight (integral sheet (attr density) < 1000g)) (require width (value 8 < 7))"#);
    let report = sc.ink(["require", &claims]).any();
    assert_eq!(report["requirements"][0]["status"], "unknown");
    message_has(&report["requirements"][0]["unavailable"], &["sheet.mass-density", "measurement bounds", "0.00000005..0.023"]);
    assert_eq!(report["requirements"][1]["status"], "fails");
}

#[test]
fn a_published_mass_on_a_thread_is_read() {
    let sc = Scratch::new("st-lead-screw");
    let screw = sc.model(
        "screw.ink",
        "(import \"std\")\n\
         (def k pi)\n\
         (def a (* 4 (atan2 y x)))\n\
         (def w (/ (atan2 (abs (- (* (sin (* k z)) (cos a)) (* (cos (* k z)) (sin a)))) (+ (* (cos (* k z)) (cos a)) (* (sin (* k z)) (sin a)))) k))\n\
         (def r (len2 x y))\n\
         (def flank (+ (* (sin (deg->rad 15)) (- r 3.5)) (* (cos (deg->rad 15)) (- w 0.5))))\n\
         (body screw (shape (max (min (- r 2.75) (max (- r 4) flank)) (slab-z 0 100))) (attr mass 35g))\n\
         (require light (integral screw (attr density) < 1000g))\n",
    );
    let report = sc.ink(["require", &screw]).any();
    assert_eq!(report["requirements"][0]["status"], "holds", "{}", pretty(&report));
}

#[test]
fn check_lists_an_assemblys_published_mass_met_and_unsettled_where_its_density_is() {
    let sc = Scratch::new("st-sheets");
    let nested = sc.model(
        "sheets.ink",
        &format!("(import \"std\")\n(body sheet (shape {CRATE}))\n(body cube (shape (move (box 10 10 10) 0 0 20)))\n(assembly inner (attr mass 2.7g) (instance s sheet))\n(assembly root (attr mass 10g) (instance i inner) (instance c cube))\n"),
    );
    let c = sc.ink(["check", &nested]).ok();
    let a: BTreeMap<String, Value> = by(&c["assemblies"], "name").into_iter().map(|(k, v)| (k, v["mass"].clone())).collect();
    let (root, inner) = (&a["root"], &a["inner"]);
    assert!(
        n(&root["published"]) == 10.0
            && root["met"] == json!(true)
            && root["density"] == "root.mass-density"
            && root.get("unsettled").is_none()
            && inner["met"] == json!(true)
            && has(&inner["unsettled"]["inner.mass-density"], "halving"),
        "{}",
        pretty(&json!(a))
    );
}

#[test]
fn a_published_mass_is_of_the_defaults_and_sums_at_the_placed_centroids() {
    let sc = Scratch::new("st-placed-mass");
    let mat = sc.model(
        "placed.ink",
        "(import \"std\")\n(param w 20)\n(body b (shape (box w 10 10)) (attr mass 19.9g))\n(assembly root (instance a b) (instance b b (at (rot-z 90) (move 40 0 0))))\n",
    );
    for w in [20.0, 40.0] {
        let m = sc.ink(["mass", &mat, "--param", &format!("w={w}")]).ok();
        let c = &m["total"]["center_of_mass"];
        let off = ((n(&c[0]) - 20.0).powi(2) + n(&c[1]).powi(2) + n(&c[2]).powi(2)).sqrt();
        assert!(
            (n(&m["total"]["mass"]) / (39.8 * w / 20.0) - 1.0).abs() < 0.01
                && off < 0.01
                && m["targets"]
                    .as_array()
                    .is_some_and(|t| t.iter().all(|t| t["density"].as_str().is_some_and(|d| d.starts_with("published mass of 'b' over its volume") && d.contains("centroid"))))
                && m.get("solved_inputs").is_some(),
            "w = {w}: {}",
            pretty(&m)
        );
    }
}

#[test]
fn a_field_is_read_for_its_sign_and_only_what_it_shows() {
    let sc = Scratch::new("field-sign");
    let thick = sc.model("thick.ink", "(import \"std\")\n(def part (max (box 10 10 10) (- -1e-10 (abs (- z 3)))))\n(require thick (min-thickness part > 6) (res 0.5))\n");
    let d = sc.ink(["require", &thick]).ok();
    assert_eq!(verdict(&d["requirements"][0]), "holds estimate", "{}", pretty(&d));
    let warns = |name: &str, src: &str| -> Vec<String> {
        let d = sc.ink(["check", &sc.model(name, src)]).ok();
        d["warnings"].as_array().map(|w| w.iter().map(|x| x.as_str().unwrap().to_string()).collect()).unwrap_or_default()
    };
    let arc = "(def arc (map (lambda (k) (let ((a (* pi (/ k 39) (/ 2 3)))) (vec (* 3 (cos a)) (* 3 (sin a)) 0))) (range 40)))";
    assert!(warns("edge.ink", &format!("(import \"std\")\n{arc}\n(body s (shape (sweep (rect-2d 10 1) arc (vec 0 0 1))))\n")).is_empty());
    let flat = warns("flat.ink", &format!("(import \"std\")\n{arc}\n(body s (shape (sweep (rect-2d 1 10) arc (vec 0 0 1))))\n"));
    assert!(flat.len() == 1 && flat[0].contains("turns too sharply"), "{flat:?}");
}

#[test]
fn a_distance_to_an_empty_assembly_and_a_thickness_no_sample_measured_say_so() {
    let sc = Scratch::new("st-empty");
    let mat = sc.model(
        "empty.ink",
        "(assembly root)\n(body b (shape (- (+ (square x) (square y) (square z)) 4)))\n(body thin (shape (max (- (abs x) 10) (- (abs y) 10) (- (abs z) 0.01))))\n(require thick (min-thickness (shape-of thin) > 5))\n",
    );
    let e = sc.ink(["distance", &mat, "--a", "root", "--b", "b"]).err()["error"]["message"].clone();
    let a = first(&sc.ink(["require", &mat]).ok());
    assert!(e == "a target is empty" && has(&a["unavailable"], "no surface sample") && a["status"] == "unknown" && a["value"].is_null(), "{e}\n{}", pretty(&a));
}

#[test]
fn a_clearance_no_cell_size_decides_ends_at_its_first_stuck_box_with_the_accuracy_it_holds_to() {
    let sc = Scratch::new("st-edges");
    let edges = sc.model(
        "edges.ink",
        r#"(fn turned (cx h) (max (- (abs (* (+ (- x cx) y) .7071067811865476)) h) (- (abs (* (- (- x cx) y) .7071067811865476)) h) (- (abs z) h)))
(body a (shape (turned 0 50)))
(body b (shape (turned 172.44135623730952 50)))
(body s (shape (turned 96.12589168102785 1)))
(assembly root (instance a a) (instance b b))
(require c (clearance (shape-of a) (shape-of b) 31))
(require lag (clearance (shape-of a) (shape-of s) 24))
"#,
    );
    let d = fresh(&sc, ["distance", &edges, "--a", "root/a", "--b", "root/b"]).ok()["distance"].clone();
    let a = fresh(&sc, ["require", &edges]).ok()["requirements"].clone();
    let (lo, at, hi) = (n(&d["lower_proven"]), n(&d["undecided_at"]), n(&d["upper_witness"]));
    let rows = a.as_array().cloned().unwrap_or_default();
    let acc = n(&a[0]["accuracy_attained"]);
    let field = 31.02 / 2f64.sqrt();
    let finest = |x: &Value| x["hint"].as_str().and_then(|h| h.split("cells, about ").nth(1)?.split(' ').next()?.parse::<f64>().ok());
    assert!(
        field - 0.1 < lo
            && lo < at
            && at < 31.02
            && (31.02..31.03).contains(&hi)
            && rows.len() == 2
            && rows.iter().all(|x| x["status"] == "unknown" && n(&x["undecided_cells"]) < 100000.0 && has(&x["hint"], "It holds to") && finest(x).is_some_and(|f| f < 5.0))
            && (31.0 - field..31.01 - field).contains(&acc),
        "{}\n{}",
        pretty(&d),
        pretty(&a)
    );
}

#[test]
fn a_cavities_claim_past_20000_cells_across_is_an_error() {
    let sc = Scratch::new("st-voids-fine");
    let fine = sc.model("voids-fine.ink", "(import \"std\")\n(require v (cavities (box 20 20 20) < 1) (res 0.0005))\n");
    let e = sc.ink(["require", &fine]).err();
    assert!(e.to_string().contains("the limit is 20000"), "{}", pretty(&e));
}

#[test]
fn an_overlap_with_a_probe_box_thinner_than_twice_the_accuracy_is_unknown_its_hint_saying_so() {
    let sc = Scratch::new("st-probe-box");
    let pb = sc.model(
        "probe-box.ink",
        "(import \"std\")\n(body f (shape (box 10 10 10)))\n(require reach (overlaps (shape-of f) (box 0.02 0.02 0.05)))\n(require reach-fine (overlaps (shape-of f) (box 0.02 0.02 0.05)) (accuracy 0.005))\n",
    );
    let a = by(&sc.ink(["require", &pb]).ok()["requirements"], "name");
    assert!(
        verdict(&a["reach"]) == "unknown"
            && has(&a["reach"]["hint"], "under twice the accuracy")
            && has(&a["reach"]["hint"], "(probe x y z)")
            && verdict(&a["reach-fine"]) == "holds",
        "{}",
        pretty(&json!(a))
    );
}

#[test]
fn a_failure_names_the_bodies_at_its_witness() {
    let s = Scratch::new("at-witness");
    let f = s.model(
        "w.ink",
        "(import \"std\")\n(body a (shape (box 10 10 10)))\n(body b (shape (sphere 4)))\n(body c (shape (sphere 2)))\n\
         (assembly root (instance left a (at (move -3 0 0))) (instance right b (at (move 4 0 0))) (instance far c (at (move 0 30 0))))\n\
         (require apart (disjoint (shape-of root/left) (shape-of root/right)))\n(require whole (disjoint (shape-of root) (move (sphere 1) 0 30 0)))\n\
         (require gap (clearance (shape-of root/far) (shape-of root/left) 30))\n(require in (subset (probe 0 30 0) (shape-of root/left)))\n",
    );
    let d = s.ink(["require", &f]).any();
    let at = |name: &str| d["requirements"].as_array().unwrap().iter().find(|r| r["name"] == name).unwrap()["at_witness"].clone();
    assert!(
        at("apart") == json!([["root/left"], ["root/right"]])
            && at("whole") == json!([["root/far"], []])
            && at("gap") == json!([["root/far"], ["root/left"]])
            && at("in") == json!([[]]),
        "{}",
        pretty(&d)
    );
}

#[test]
fn a_shape_is_a_regular_solid() {
    let s = Scratch::new("regular-solid");
    let f = s.model(
        "flush.ink",
        "(import \"std\")\n(body two (shape (min (box 10 10 10) (move (box 10 10 10) 10 0 0))))\n\
         (body cut (shape (subtract (box 10 10 10) (box 0.2 20 20))))\n\
         (require join-in (subset (probe 5 0 0) (shape-of two)))\n(require face-out (disjoint (probe 15 0 0) (shape-of two)))\n\
         (require face-in (subset (probe 15 0 0) (shape-of two)))\n(require across (subset (move (box 2 2 2) 5 0 0) (shape-of two)))\n\
         (require gap-out (disjoint (probe 0 0 0) (shape-of cut)))\n",
    );
    let d = s.ink(["require", &f]).any();
    let status = |name: &str| d["requirements"].as_array().unwrap().iter().find(|r| r["name"] == name).unwrap()["status"].clone();
    let solids = |t: &str| s.ink(["components", &f, "--target", t]).ok()["targets"][0]["solids"].clone();
    let at = s.ink(["eval", &f, "--target", "two", "--points", "[[5,0,0],[15,0,0]]"]).ok();
    assert!(
        status("join-in") == "holds"
            && status("face-out") == "holds"
            && status("face-in") == "fails"
            && status("across") == "holds"
            && status("gap-out") == "holds"
            && solids("two") == 1
            && solids("cut") == 2
            && at["targets"][0]["results"]["rows"][0][2] == true
            && at["targets"][0]["results"]["rows"][1][2] == false,
        "{}\n{}",
        pretty(&d),
        pretty(&at)
    );
}

#[test]
fn a_field_of_0_over_a_volume_is_said_not_silently_read() {
    let s = Scratch::new("zero-volume");
    let f = s.model(
        "zero.ink",
        "(import \"std\")\n(body part (shape (min (move (box 4 4 4) -8 0 0) (subtract (box 10 10 10) (min 0 x)))))\n\
         (require point-in (subset (probe 2 0 0) (shape-of part)))\n(require box-in (subset (move (box 1 1 1) 2 0 0) (shape-of part)))\n\
         (require block-in (subset (move (box 1 1 1) -8 0 0) (shape-of part)))\n",
    );
    let check = s.ink(["check", &f]).ok();
    let warned = check["warnings"].as_array().unwrap().iter().any(|w| has(w, "its field is 0 throughout a volume"));
    let d = s.ink(["require", &f]).any();
    let row = |name: &str| d["requirements"].as_array().unwrap().iter().find(|r| r["name"] == name).unwrap().clone();
    assert!(warned && row("point-in")["status"] == "fails" && row("box-in")["status"] == "fails" && row("block-in")["status"] == "holds", "{}\n{}", pretty(&check), pretty(&d));
}

#[test]
fn a_fillet_of_shapes_with_caps_in_one_plane_is_warned_of_and_capped() {
    let s = Scratch::new("fillet-caps");
    let f = s.model(
        "caps.ink",
        "(import \"std\")\n(body ridge (shape (fillet-union (box 80 40 5) (box 200 20 5) 2 90)))\n\
         (body capped (shape (fillet-union (box 80 40 5) (box 200 20 5) 2 90 (- (abs z) 2.5))))\n\
         (require ridge-under (empty (max (shape-of ridge) (- 2.6 z))))\n(require capped-under (empty (max (shape-of capped) (- 2.6 z))))\n\
         (require capped-fillets (subset (probe -40.5 10.5 0) (shape-of capped)))\n",
    );
    let check = s.ink(["check", &f]).ok();
    let warned = |body: &str| check["warnings"].as_array().unwrap().iter().any(|w| has(w, &format!("body '{body}': a fillet-union joins two shapes")));
    let d = s.ink(["require", &f]).any();
    let status = |name: &str| d["requirements"].as_array().unwrap().iter().find(|r| r["name"] == name).unwrap()["status"].clone();
    assert!(
        warned("ridge") && !warned("capped") && status("ridge-under") == "fails" && status("capped-under") == "holds" && status("capped-fillets") == "holds",
        "{}\n{}",
        pretty(&check),
        pretty(&d)
    );
}

#[test]
fn a_value_outside_its_own_band_is_warned_of_and_measured_saying_so() {
    let s = Scratch::new("outside-band");
    let src = |pin: &str| {
        format!(
            "(import \"std\")\n(param bore-d 8.4 (tol 0 0.036))\n{pin}\n(body bracket (shape (subtract (box 6 20 20) (cylinder-x (/ bore-d 2) 30))))\n(body pin (shape (cylinder-x (/ pin-d 2) 10)))\n(assembly root (instance b bracket) (instance p pin))\n"
        )
    };
    let basic = s.model("basic.ink", &src("(param pin-d 8 (tol -0.049 -0.013))"));
    let inside = s.model("inside.ink", &src("(param pin-d 7.969 (tol -0.018 0.018))"));
    let warned = |f: &str| s.ink(["check", f]).ok()["warnings"].as_array().cloned().unwrap_or_default().iter().any(|w| has(w, "param pin-d is 8 with its band 7.951..7.987"));
    let measured = |f: &str, extra: &[&str]| {
        let mut args = vec!["distance", f, "--a", "root/p", "--b", "root/b"];
        args.extend(extra);
        s.ink(args).ok()["outside_band"].clone()
    };
    let at_basic = measured(&basic, &[]);
    let mass = s.ink(["mass", &basic]).ok()["outside_band"].clone();
    assert!(
        warned(&basic)
            && !warned(&inside)
            && at_basic["pin-d"] == json!({"value": 8.0, "band": [7.951, 7.987]})
            && mass["pin-d"]["value"] == 8.0
            && measured(&basic, &["--param", "pin-d=7.969"]).is_null()
            && measured(&inside, &[]).is_null(),
        "{}\n{}",
        pretty(&at_basic),
        pretty(&mass)
    );
}

#[test]
fn an_integral_claim_is_not_decided_by_its_estimate_alone() {
    let sc = Scratch::new("integral-estimate");
    let m = sc.model(
        "ball.ink",
        "(import \"std\")\n(body ball (shape (sphere 10)) (attr density 1g/cm3))\n\
         (require heavier (integral ball (attr density) > 4.189))\n(require bigger (volume (sphere 10) > 4189))\n",
    );
    let d = sc.ink(["require", &m]).any();
    for r in d["requirements"].as_array().unwrap() {
        assert_ne!(r["status"], "holds", "4188.790 is not over its limit: {}", pretty(r));
    }
}

#[test]
fn eval_does_not_say_inside_where_the_bounds_reach_across_zero() {
    let sc = Scratch::new("eval-absorb");
    let m = sc.model("h9.ink", "(import \"std\")\n(body h9 (shape (max (- (- (+ x 1e9) 1e9) 0.3) (box 10 10 10))))\n");
    let e = sc.ink(["eval", &m, "--points", "[[0.30000001,0,0]]", "--keys", "inside"]).any();
    let inside = &e["targets"][0]["results"]["rows"][0][0];
    assert_ne!(*inside, Value::Bool(true), "{}", pretty(&e));
}

#[test]
fn a_value_claim_on_constants_carries_their_rounding() {
    let sc = Scratch::new("val-float");
    let m = sc.model(
        "val.ink",
        "(import \"std\")\n(require ft (value (/ 1ft 12in) > 1))\n(require sin30 (value (sin 30deg) >= 0.5))\n\
         (require cos90 (value (cos 90deg) > 0))\n(require root2 (value (* (sqrt 2) (sqrt 2)) > 2))\n",
    );
    let d = sc.ink(["require", &m]).any();
    let status = |name: &str| d["requirements"].as_array().unwrap().iter().find(|r| r["name"] == name).unwrap()["status"].clone();
    assert!(status("ft") != "holds" && status("sin30") != "fails" && status("cos90") != "holds" && status("root2") != "holds", "{}", pretty(&d));
    let exact = sc.model(
        "exact.ink",
        "(import \"std\")\n(require ft-is-12in (value (- 1ft 12in) >= 0))\n(require ft-not-over (value (- 1ft 12in) > 0))\n\
         (require tenths (value (+ 0.1 0.2) <= 0.3))\n(require tenth (value (* 3 0.1) > 0.3))\n",
    );
    let d = sc.ink(["require", &exact]).any();
    let got: Vec<(String, String)> = d["requirements"].as_array().unwrap().iter().map(|r| (r["name"].as_str().unwrap().into(), r["status"].as_str().unwrap().into())).collect();
    let want = [("ft-is-12in", "holds"), ("ft-not-over", "fails"), ("tenths", "holds"), ("tenth", "fails")].map(|(a, b)| (a.to_string(), b.to_string()));
    assert_eq!(got, want, "{}", pretty(&d));
}

#[test]
fn a_value_claim_reads_a_written_param_as_its_digits() {
    let sc = Scratch::new("param-exact");
    sc.model("chain.json", r#"{"pitch": 16.7}"#);
    let m = sc.model(
        "cancels.ink",
        "(import \"std\")\n(param big 1e16)\n(param far (* 1e16 (sqrt 2)))\n(param length 334)\n(def pitch (get (read-json \"chain.json\") \"pitch\"))\n\
         (def links (neg (floor (neg (/ length pitch)))))\n\
         (require cancels (value (- (+ big 1) big) >= 1))\n(require stock (value (* pitch links) >= length))\n\
         (require over (value (* pitch links) > length))\n(require inexact (value (- (+ far 1) far) >= 1))\n\
         (require not-one (value (* length 1.00000000000000001) <= length))\n",
    );
    let d = sc.ink(["require", &m]).env("INK_NO_CACHE", "1").any();
    let got: Vec<(String, String)> =
        d["requirements"].as_array().unwrap().iter().map(|r| (r["name"].as_str().unwrap().to_string(), r["status"].as_str().unwrap().to_string())).collect();
    let want = [("cancels", "holds"), ("stock", "holds"), ("over", "fails"), ("inexact", "unknown"), ("not-one", "fails")].map(|(a, b)| (a.to_string(), b.to_string()));
    assert_eq!(got, want, "{}", pretty(&d));
}

#[test]
fn a_sampled_mass_states_its_proven_bounds_and_no_spread() {
    let sc = Scratch::new("mass-spread");
    let m = sc.model("step.ink", "(import \"std\")\n(body stepf (shape (select (- (len3 x y z) 10) -1 1)) (attr density 1g/cm3))\n");
    let t = &sc.ink(["mass", &m]).any()["targets"][0];
    let b = &t["mass_bounds"];
    assert!(t.get("spread").is_none() && b[0].as_f64() <= Some(4.188790205) && Some(4.188790205) <= b[1].as_f64(), "{}", pretty(t));
}

#[test]
fn check_reports_the_kernel_sources_fingerprint() {
    let sc = Scratch::new("check-sources");
    sc.model("spec.json", r#"{"w": 10}"#);
    let m = sc.model("part.ink", "(import \"std\")\n(def w (get (read-json \"spec.json\") \"w\"))\n(body p (shape (box w 10 10)))\n");
    let expected = format!("{:032x}", ink::load_file_importing(std::path::Path::new(&m), &[], &[]).unwrap().sources());
    let full = sc.ink(["check", &m]).ok();
    let load = sc.ink(["check", &m, "--load"]).ok();
    assert_eq!(full["sources"].as_str(), Some(expected.as_str()), "{}", pretty(&full));
    assert_eq!(load["sources"].as_str(), Some(expected.as_str()), "{}", pretty(&load));
    assert_ne!(expected, "00000000000000000000000000000000");

    sc.model("spec.json", r#"{"w": 20}"#);
    let changed = sc.ink(["check", &m, "--load"]).ok();
    let changed_fp = changed["sources"].as_str().unwrap();
    assert_eq!(changed_fp.len(), 32);
    assert_ne!(changed_fp, expected);

    sc.model("spec.json", r#"{"w": 10}"#);
    let restored = sc.ink(["check", &m, "--load"]).ok();
    assert_eq!(restored["sources"].as_str(), Some(expected.as_str()));
}

#[test]
fn mass_reports_the_kernel_sources_fingerprint() {
    let sc = Scratch::new("mass-sources");
    sc.model("spec.json", r#"{"w": 10}"#);
    let m = sc.model("part.ink", "(import \"std\")\n(def w (get (read-json \"spec.json\") \"w\"))\n(body p (shape (box w 10 10)) (attr density 1g/cm3))\n");
    let check = sc.ink(["check", &m, "--load"]).ok();
    let mass = sc.ink(["mass", &m, "--res", "1"]).ok();
    assert_eq!(mass["sources"], check["sources"], "{}", pretty(&mass));
    assert_eq!(mass["sources"].as_str().map(str::len), Some(32));
    sc.model("spec.json", r#"{"w": 20}"#);
    assert_ne!(sc.ink(["mass", &m, "--res", "1"]).ok()["sources"], check["sources"]);
}

#[cfg(unix)]
#[test]
fn check_sources_fingerprint_changes_when_symlinked_inputs_swap() {
    use std::os::unix::fs::symlink;
    let sc = Scratch::new("check-sources-symlink-swap");
    let dir = std::path::PathBuf::from(sc.path("swap"));
    std::fs::create_dir_all(&dir).unwrap();
    let ten = dir.join("ten.json");
    let twenty = dir.join("twenty.json");
    std::fs::write(&ten, r#"{"w": 10}"#).unwrap();
    std::fs::write(&twenty, r#"{"w": 20}"#).unwrap();
    let left = dir.join("left.json");
    let right = dir.join("right.json");
    symlink(&ten, &left).unwrap();
    symlink(&twenty, &right).unwrap();
    let model = dir.join("swap.ink");
    std::fs::write(
        &model,
        "(import \"std\")\n(def left (get (read-json \"left.json\") \"w\"))\n(def right (get (read-json \"right.json\") \"w\"))\n\
         (body plate (shape (box left right 10)))\n(body ballast (shape (box left 10 10)) (attr density 1g/cm3))\n\
         (assembly root (instance p plate) (instance b ballast (at (move 0 0 20))) (attr mass 1.5g))\n",
    )
    .unwrap();
    let model_s = model.to_string_lossy().into_owned();
    let ink_path = dir.to_string_lossy().into_owned();

    let a = sc.ink(["check", &model_s, "--load"]).env("INK_PATH", &ink_path).ok();
    let fp_a = a["sources"].as_str().unwrap().to_owned();

    std::fs::remove_file(&left).unwrap();
    std::fs::remove_file(&right).unwrap();
    symlink(&twenty, &left).unwrap();
    symlink(&ten, &right).unwrap();
    let b = sc.ink(["check", &model_s, "--load"]).env("INK_PATH", &ink_path).ok();
    let fp_b = b["sources"].as_str().unwrap().to_owned();
    assert_ne!(fp_a, fp_b, "swapping symlinked inputs must produce distinct sources fingerprints");

    std::fs::remove_file(&left).unwrap();
    symlink(&ten, &left).unwrap();
    let c = sc.ink(["check", &model_s, "--load"]).env("INK_PATH", &ink_path).ok();
    let fp_c = c["sources"].as_str().unwrap().to_owned();
    assert_ne!(fp_c, fp_a);
    assert_ne!(fp_c, fp_b);

    let root_a = dir.join("root_a");
    let root_b = dir.join("root_b");
    let work = dir.join("work");
    std::fs::create_dir_all(&root_a).unwrap();
    std::fs::create_dir_all(&root_b).unwrap();
    std::fs::create_dir_all(&work).unwrap();
    std::fs::write(root_a.join("spec.json"), r#"{"w": 10}"#).unwrap();
    std::fs::write(root_b.join("spec.json"), r#"{"w": 20}"#).unwrap();
    let link_a = work.join("dir_a");
    let link_b = work.join("dir_b");
    symlink(&root_a, &link_a).unwrap();
    symlink(&root_b, &link_b).unwrap();
    let dir_model = work.join("dir_swap.ink");
    std::fs::write(
        &dir_model,
        "(import \"std\")\n(def a (get (read-json \"dir_a/spec.json\") \"w\"))\n(def b (get (read-json \"dir_b/spec.json\") \"w\"))\n(body p (shape (box a b 10)))\n",
    )
    .unwrap();
    let dir_model_s = dir_model.to_string_lossy().into_owned();
    let two_roots = std::env::join_paths([&root_a, &root_b]).unwrap().to_string_lossy().into_owned();
    let d1 = sc.ink(["check", &dir_model_s, "--load"]).env("INK_PATH", &two_roots).ok();
    let fp_d1 = d1["sources"].as_str().unwrap().to_owned();
    std::fs::remove_file(&link_a).unwrap();
    std::fs::remove_file(&link_b).unwrap();
    symlink(&root_b, &link_a).unwrap();
    symlink(&root_a, &link_b).unwrap();
    let d2 = sc.ink(["check", &dir_model_s, "--load"]).env("INK_PATH", &two_roots).ok();
    let fp_d2 = d2["sources"].as_str().unwrap().to_owned();
    assert_ne!(fp_d1, fp_d2, "swapping symlinked directories that are INK_PATH roots must change sources");

    let direct_model = dir.join("ab_swap.ink");
    std::fs::write(
        &direct_model,
        "(import \"std\")\n(def a (get (read-json \"root_a/spec.json\") \"w\"))\n(def b (get (read-json \"root_b/spec.json\") \"w\"))\n(body p (shape (box a b 10)))\n",
    )
    .unwrap();
    let direct_s = direct_model.to_string_lossy().into_owned();
    let e1 = sc.ink(["check", &direct_s, "--load"]).env("INK_PATH", &two_roots).ok();
    let fp_e1 = e1["sources"].as_str().unwrap().to_owned();
    std::fs::write(root_a.join("spec.json"), r#"{"w": 20}"#).unwrap();
    std::fs::write(root_b.join("spec.json"), r#"{"w": 10}"#).unwrap();
    let e2 = sc.ink(["check", &direct_s, "--load"]).env("INK_PATH", &two_roots).ok();
    let fp_e2 = e2["sources"].as_str().unwrap().to_owned();
    assert_ne!(fp_e1, fp_e2, "exchanging contents across two INK_PATH roots with identical relative names must change sources");
}
