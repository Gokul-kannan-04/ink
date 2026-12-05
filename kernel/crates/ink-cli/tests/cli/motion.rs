use crate::common::*;
use serde_json::{Value, json};

fn rows(d: &Value) -> &Vec<Value> {
    d.get("pairs").or(d.get("requirements")).and_then(Value::as_array).unwrap_or_else(|| panic!("no rows:\n{}", pretty(d)))
}

fn row(i: Ink) -> Value {
    let d = i.ok();
    rows(&d).first().cloned().unwrap_or_else(|| panic!("no rows:\n{}", pretty(&d)))
}

fn num(v: &Value) -> f64 {
    v.as_f64().unwrap_or(f64::NAN)
}

fn nums(v: &Value) -> Vec<f64> {
    v.as_array().map_or(vec![], |a| a.iter().map(num).collect())
}

fn has(v: &Value, k: &str) -> bool {
    v.get(k).is_some_and(|x| !x.is_null())
}

fn note(v: &Value) -> &str {
    v["note"].as_str().unwrap_or("")
}

fn verdicts(d: &Value) -> Vec<String> {
    rows(d).iter().map(verdict).collect()
}

fn pair<'a>(d: &'a Value, a: &str, b: &str) -> &'a Value {
    rows(d).iter().find(|p| p["pair"] == json!([a, b])).unwrap_or_else(|| panic!("no pair {a}~{b}:\n{}", pretty(d)))
}

const ARM: &str = r#"(import "std")
(param lift 0)
(body arm (shape (move (box 35 4 4) 17.5 0 (+ 10 lift))))
(body post (shape (move (cylinder-z 3 20) 30 0 0)))
(assembly root (instance arm arm (at (rot-z (* 360 (/ t 1s))))) (instance post post))
(require clear (disjoint (shape-of root/arm) (shape-of root/post)))
"#;

#[test]
fn speed_reads_survive_differentiation_warps_and_cancellation() {
    let s = Scratch::new("speed-reads");
    let model = s.model(
        "reads.ink",
        r#"
        (t-span 0 1s)
        (param p 0.5 (tol -0.5 0.5))
        (def travel (select (- (/ t 1s) 0.53125) 0 x))
        (def speed (diff (select (- (/ t 1s) 0.53125) 0 10) t))
        (require strain (value (warp (diff (diff travel t) x) 10 0 0) < 1))
        (require strain-at-origin (value (warp (diff (diff travel t) x) 0 0 0) < 1))
        (require sensitivity (value (diff (diff (select (- (/ t 1s) 0.53125) 0 p) t) p) < 1))
        (require frozen (value (warp speed x y z 0.53125) < 1))
        (require ranged-clock (value (warp speed x y z p) < 1))
        (require cancelled-coordinate (value (warp (- x x) speed y z) < 1))
        (require cancelled-clock (value (warp (- (/ t 1s) (/ t 1s)) x y z speed) < 1))
        (require same (value (- speed speed) <= 0))
        (require zero (value (* 0 speed) <= 0))
        (require acceleration (value (diff (diff (max 0 (- (/ t 1s) 0.25)) t) t) < 1))
        (require final (value (diff (select (- (/ t 1s) 1) 0 10) t) < 1))
        (require initial (value (diff (select (/ t 1s) 0 10) t) < 1))
        (require nested (value (warp (warp speed x y z (+ (/ t 1s) 2)) x y z (- (/ t 1s) 2)) < 1))
        (require follows-seam (value (warp (diff (select (- (/ t 1s) x) 0 10) t) t 0 0) < 1))
        (require away (value (warp speed x y z 2) < 1))
        (require unused (value (select -1 0 speed) < 1))
        (require independent (value 0 < 1))"#,
    );
    let d = s.ink(["require", &model]).any();
    let rows = d["requirements"].as_array().unwrap();
    assert_eq!(rows.len(), 17);
    for a in rows {
        let status = if matches!(a["name"].as_str(), Some("away" | "unused" | "independent")) { "holds" } else { "unknown" };
        assert_eq!(a["status"], status, "{}", pretty(a));
    }
}

#[test]
fn a_moving_repeat_has_a_speed_where_its_copies_meet() {
    let s = Scratch::new("moving-repeat-speed");
    let ring = |tile: &str| format!("(rotate-z (repeat-polar {tile} 12) (* 90 (/ t 1s)))");
    let a = "(- (mod (+ (atan2 y x) (/ pi 12)) (/ pi 6)) (/ pi 12))";
    let radians = format!("(rotate-z (warp y (* (len2 x y) (cos {a})) (* (len2 x y) (sin {a})) z) (* 90 (/ t 1s)))");
    let cases = [
        ("rack", "(move (repeat-x (box 4 4 4) 10) (* 10 (/ t 1s)) 0 0)".to_string(), "5 0 0", "holds"),
        ("swinging", "(move (repeat-x (box 4 4 4) 10) (* 10 (sin (/ t 1s))) 0 0)".into(), "5 0 0", "holds"),
        ("ring-cut", ring("(move (box 4 2 2) 10 0 0)"), "-10 0 0", "holds"),
        ("ring-edge", ring("(move (box 4 2 2) 10 0 0)"), "9.659 2.588 0", "holds"),
        ("gear", "(rotate-z (extrude-z (involute-gear-2d 15 1.5 20 0) -5 5) (* 90 (/ t 1s)))".into(), "-12 0 0", "holds"),
        ("offset", "(move (repeat-x (move (box 4 4 4) 1 0 0) 10) (* 10 (/ t 1s)) 0 0)".into(), "5 0 0", "unknown"),
        ("saw", "(move (repeat-x x 10) (* 5 (/ t 1s)) 0 0)".into(), "5 0 0", "unknown"),
        ("ring-off", ring("(move (box 4 2 2) 10 0.5 0)"), "9.659 2.588 0", "unknown"),
        ("radians", radians, "-10 0 0", "unknown"),
    ];
    let src: String = cases.iter().map(|(name, f, at, _)| format!("(def {name} {f})\n(require {name} (value (warp (diff {name} t) {at}) < 100))\n")).collect();
    let d = s.ink(["require", &s.model("speeds.ink", &format!("(import \"std\") (t-span 0 1s)\n{src}"))]).any();
    let rows = d["requirements"].as_array().unwrap();
    assert_eq!(rows.len(), cases.len());
    for (a, (name, _, _, want)) in rows.iter().zip(cases) {
        assert!(a["name"] == name && a["status"] == want, "{name}: {}", pretty(a));
    }
}

#[test]
fn named_and_placed_pieces_keep_the_drives_they_read() {
    let s = Scratch::new("speed-in-pieces");
    let model = s.model(
        "pieces.ink",
        r#"(import "std") (t-span 0 1s)
        (def speed (diff (select (- (/ t 1s) 0.53125) 0 (* 10 (/ t 1s))) t))
        (body b (shape (tag hole (sphere (warp speed x y z 0.53125)))))
        (body spacer (shape (box 2 2 2)))
        (assembly root (instance i b) (instance s spacer (at (move 30 0 0)))
          (instance hidden spacer (at (move (* 0 speed) 0 0))))
        (require body-piece (disjoint (shape-of b hole) (shape-of root/s)))
        (require placed-piece (disjoint (shape-of root/i hole) (shape-of root/s)))
        (require identity (disjoint (shape-of root/hidden) (shape-of root/s)))"#,
    );
    let d = s.ink(["require", &model]).any();
    let rows = d["requirements"].as_array().unwrap();
    assert_eq!(rows.len(), 3);
    for a in rows {
        assert_eq!(a["status"], "unknown", "{}", pretty(a));
    }
}

#[test]
fn a_trapezoids_joins_require_exact_equality() {
    let s = Scratch::new("exact-motion-joins");
    let model = s.model(
        "profile.ink",
        r#"(import "std") (t-span 0 0.25s)
        (param top 200) (def u (- (/ t 1s) 0.01))
        (def ta (/ top 5000)) (def v (/ (real top) 5000))
        (def accel (* 2500 u u))
        (def cruise (+ (* 2500 v v) (* top (- u v))))
        (def rounded (select (- u ta) accel (+ (* 2500 ta ta) (* top (- u ta)))))
        (def tiny (select (- u v) accel (+ cruise 1e-25)))
        (def down (select (- u v) accel (- cruise 1e-25)))
        (def large (select (- u v) accel (+ cruise 1e-3)))
        (require profile (value (diff (trapezoid-position u 5000 top 20) t) < 300))
        (require rounded (value (diff rounded t) < 300))
        (require tiny (value (diff tiny t) < 300))
        (require down (value (diff down t) < 300))
        (require large (value (diff large t) < 300))
        (require coincident (value (diff (select (- u v) (select (- u v) 1e-25 0) 0) t) < 300))"#,
    );
    for top in ["top=200", "top=197.3"] {
        let d = s.ink(["require", &model, "--param", top]).any();
        let rows = d["requirements"].as_array().unwrap();
        assert_eq!(rows.len(), 6);
        for a in rows {
            let want = if a["name"] == "profile" { "holds" } else { "unknown" };
            assert_eq!(a["status"], want, "{top}: {}", pretty(a));
        }
    }
}

#[test]
fn a_speed_cannot_be_baked_into_load_time_numbers() {
    let s = Scratch::new("speed-at-load");
    let common = r#"(import "std") (t-span 0 1s) (def z0 (* 0 (diff (select (- (/ t 1s) 0.5) 0 10) t)))"#;
    for (name, expr) in
        [("condition", "(if (== z0 0) 1 2)"), ("grid", "(grid-bake (move (sphere 1) z0 0 0) (res 1))"), ("box", "(nth (nth (bounds (move (box 2 2 2) z0 0 0)) 1) 0)")]
    {
        let model = s.model(&format!("{name}.ink"), &format!("{common} (require result (value {expr} < 3))"));
        let error = s.ink(["require", &model]).err();
        let why = error["error"]["message"].as_str().unwrap();
        assert!(why.contains("load time") || why.contains("materialize"), "{}", pretty(&error));
    }
}

#[test]
fn a_pair_reading_unbounded_speed_is_neither_still_nor_apart_by_boxes() {
    let s = Scratch::new("speed-in-placement");
    let model = s.model(
        "motion.ink",
        r#"(import "std")
        (t-span 0 1s)
        (def speed (diff (select (- (/ t 1s) 0.53125) 0 10) t))
        (body cube (shape (box 2 2 2)))
        (assembly root
          (instance a cube (at (move (max speed 1) 0 0)))
          (instance b cube (at (move 10 0 0)))
          (instance c cube (at (move 1 0 0))))"#,
    );
    let d = s.ink(["interfere", &model]).any();
    assert!(d["pairs_apart_by_bounding_boxes"] == 1 && rows(&d).len() == 2, "{}", pretty(&d));
    let ac = pair(&d, "root/a", "root/c");
    assert!(verdict(ac) == "fails" && num(&ac["depth"]) > 0.0, "{}", pretty(ac));
    let ab = pair(&d, "root/a", "root/b");
    assert_eq!(verdict(ab), "unknown", "{}", pretty(ab));
    assert!(ab["motion"]["undecided"].as_array().unwrap().iter().any(|s| num(&s[0]) <= 0.53125 && 0.53125 <= num(&s[1])), "{}", pretty(ab));
    let at = s.ink(["interfere", &model, "--t", "0.53125"]).any();
    assert_eq!(verdicts(&at), ["unknown", "unknown"], "{}", pretty(&at));
}

#[test]
fn a_speed_read_at_a_second_jump_is_no_failure() {
    let s = Scratch::new("speed-second-jump");
    let spike = "(select (- (/ t 1s) 0.75) 0 (select (- 0.75 (/ t 1s)) 0 (* -2000 (/ t 1s))))";
    for (name, p) in [("both", format!("(+ (* 3000 (/ t 1s)) (select (- (/ t 1s) 0.25) 0 1) {spike})")), ("spike", format!("(+ (* 3000 (/ t 1s)) {spike})"))] {
        let model = s.model(&format!("{name}.ink"), &format!("(import \"std\") (t-span 0 1s)\n(def p {p})\n(require fast (value (abs (diff p t)) > 2000))"));
        let a = row(s.ink(["require", &model]));
        assert_eq!(verdict(&a), "unknown", "{name}: {}", pretty(&a));
    }
    let model = s.model(
        "real.ink",
        "(import \"std\") (t-span 0 1s)\n(def p (+ (* 3000 (/ t 1s)) (* -1000 (/ t 1s) (/ t 1s)) (select (- (/ t 1s) 0.25) 0 1)))\n(require fast (value (abs (diff p t)) > 2000))",
    );
    let a = row(s.ink(["require", &model]));
    assert!(verdict(&a) == "fails" && (num(&a["value"]) - 2000.0).abs() < 1e-9 && (num(&a["t"]) - 0.5).abs() < 1e-9, "{}", pretty(&a));
}

#[test]
fn a_pair_reading_unbounded_speed_through_its_contact_is_unknown_and_riding_one_frame_is_decided_there() {
    let s = Scratch::new("speed-in-pair");
    let start = r#"(import "std")
        (t-span 0 1s)
        (body cube (shape (box 2 2 2)))
        (def speed (diff (select (- (/ t 1s) 0.53125) 0 10) t))"#;
    let cubes = "(instance a cube) (instance b cube (at (move 1 0 0)))";
    for (name, scene, want) in [
        ("zone", format!("(assembly root {cubes} (contact a b (move (sphere 5) (max speed 1) 0 0)))"), "unknown"),
        ("riding", format!("(assembly pair {cubes}) (assembly root (instance p pair (at (move (+ (/ t 1s) (max speed 1)) 0 0))))"), "fails"),
        (
            "riding-apart",
            "(assembly pair (instance a cube) (instance b cube (at (move 10 0 0)))) (assembly root (instance p pair (at (move (+ (/ t 1s) (max speed 1)) 0 0))))".into(),
            "holds",
        ),
    ] {
        let model = s.model(&format!("{name}.ink"), &format!("{start}\n{scene}"));
        let d = s.ink(["interfere", &model]).any();
        assert_eq!(verdicts(&d), [want], "{name}: {}", pretty(&d));
    }
}

#[test]
fn an_arm_turned_into_a_post_fails_at_a_moment_and_lifted_clear_holds_for_all_t() {
    let s = Scratch::new("motion-arm");
    let mo = s.model("motion.ink", ARM);
    let a = row(s.ink(["require", &mo, "--t-span", "0:1"]));
    assert!(verdict(&a) == "fails" && has(&a, "t"), "{}", pretty(&a));
    let a = row(s.ink(["require", &mo, "--t-span", "0:1", "--param", "lift=15"]));
    assert!(verdict(&a) == "holds" && nums(&a["motion"]["span"]) == [0.0, 1.0] && a["motion"]["how"] != "measured", "{}", pretty(&a));
    let d = s.ink(["interfere", &mo, "--t-span", "0:1", "--param", "lift=15"]).ok();
    let n = rows(&d).len();
    assert!(rows(&d).iter().all(|p| has(p, "ms")), "{}", pretty(&d));
    assert!(d["overlapping_pairs"] == 0 && verdicts(&d).iter().all(|v| v == "holds") && n as u64 + d["pairs_apart_by_bounding_boxes"].as_u64().unwrap() == 1, "{}", pretty(&d));
}

#[test]
fn t_span_is_refused_outside_assert_and_interfere_with_a_hint() {
    let s = Scratch::new("motion-tspan-hint");
    let mo = s.model("motion.ink", ARM);
    let d = s.ink(["bounds", &mo, "--t-span", "0:1", "--target", "root/arm"]).err();
    assert!(d["error"]["hint"].as_str().unwrap_or("").contains("--t-span is an option of"), "{}", pretty(&d));
}

#[test]
fn a_motor_riding_a_carriage_on_its_plate_touches_it_in_the_frame_they_rest_in() {
    let s = Scratch::new("motion-seated");
    let seat = s.model(
        "seated.ink",
        r#"(import "std")
(t-span 0 2s)
(body rail (shape (box 200 20 4)))
(body plate (shape (move (box 40 30 4) 0 0 4)))
(body motor (shape (move (box 20 20 20) 0 0 16)))
(assembly carriage (instance p plate) (instance m motor) (instance f motor (at (move 0 0 0.2)))
  (instance l motor (at) (slide z (* 0.5 (abs (- (/ t 1s) 1))))))
(assembly root (instance r rail) (instance c carriage (at) (slide x (* 40mm/s t))))
(require seated (touches (shape-of root/c/m) (shape-of root/c/p)))
(require floating (touches (shape-of root/c/f) (shape-of root/c/p)))
(require lifted (touches (shape-of root/c/l) (shape-of root/c/p)))
"#,
    );
    let d = s.ink(["require", &seat]).ok();
    let (seated, floating, lifted) = (&rows(&d)[0], &rows(&d)[1], &rows(&d)[2]);
    assert!(verdict(seated) == "holds", "{}", pretty(seated));
    assert!(verdict(floating) == "fails" && note(floating).contains("not touching"), "{}", pretty(floating));
    assert!(verdict(lifted) == "fails" && num(&lifted["t"]) != 1.0, "{}", pretty(lifted));
}

#[test]
fn pairs_riding_one_carriage_are_still_questions_and_a_belt_reading_t_is_boxed_over_the_motion() {
    let s = Scratch::new("motion-riding");
    let group = s.model(
        "riding.ink",
        r#"(import "std")
(t-span 0 2s)
(body rail (shape (box 200 20 4)))
(body plate (shape (move (box 40 30 4) 0 0 4)))
(body motor (shape (move (box 20 20 20) 0 0 16)))
(body pad (shape (box 6 6 2)))
(body cube (shape (move (box 4 4 4) 0 0 3)))
(body belt (shape (move (box (+ 100 (* 20 (/ t 1s))) 6 1.4) 0 -100 0)))
(assembly carriage (instance p plate) (instance m motor (at (move 10 0 0))) (instance x motor (at (move -10.5 0 -1)))
  (instance pa pad (at (move -10 40 0))) (instance ca cube (at (move -10 40 0))) (instance pb pad (at (move 10 40 0))) (instance cb cube (at (move 10 40 0))))
(assembly root (instance r rail) (instance b belt) (instance c carriage (at) (slide x (* 40mm/s t))))
"#,
    );
    let d = s.ink(["interfere", &group]).ok();
    let riding = |p: &Value| p["pair"].as_array().unwrap().iter().all(|x| x.as_str().unwrap().starts_with("root/c/"));
    assert!(
        verdict(pair(&d, "root/c/p", "root/c/m")) == "holds"
            && verdict(pair(&d, "root/c/p", "root/c/x")) == "fails"
            && pair(&d, "root/c/pb", "root/c/cb")["cached"] == true
            && rows(&d).iter().all(|p| riding(p) != has(p, "motion")),
        "{}",
        pretty(&d)
    );
    assert!(!has(&d, "unbounded_items") && !rows(&d).iter().any(|p| p["pair"].as_array().unwrap().contains(&json!("root/b"))), "{}", pretty(&d));
}

#[test]
fn a_block_sliding_on_a_grooved_rail_holds_and_a_stop_in_its_travel_is_found() {
    let s = Scratch::new("motion-rail");
    let rail = r#"(import "std")
(t-span 0 2s)
(def section (subtract (move (rect-2d 12 8) 0 4 0) (mirror-union-x (move (circle-2d 1) 6.5 5 0))))
(body rail (shape (min (subtract (extrude-x section 0 200) (pattern-linear (move (cylinder-z 1.5 20) 12.5 0 4) 8 25 0 0)) STOP)))
(body block (shape (min (subtract (move (box 30 20 8) 15 0 6) (extrude-x (- (move (rect-2d 12 8) 0 4 0) 0.2) -1 31)) (extrude-x (mirror-union-x (move (circle-2d RIDGE) 6.5 5 0)) 0 30))))
(assembly root (instance r rail) (instance b block (at) (slide x (* 40mm/s t))))
"#;
    let slide = |name: &str, stop: &str, ridge: &str| row(s.ink(["interfere", &s.model(name, &rail.replace("STOP", stop).replace("RIDGE", ridge))]));
    let nowhere = "(move (box 1 1 1) 0 0 -50)";
    let (clear, fat) = (slide("slide.ink", nowhere, "0.7"), slide("slide-fat.ink", nowhere, "1.3"));
    assert!(verdict(&clear) == "holds" && verdict(&fat) == "fails", "{}\n{}", pretty(&clear), pretty(&fat));
    let (hit, past) = (slide("slide-stop.ink", "(move (box 4 12 14) 60 0 7)", "0.7"), slide("slide-past.ink", "(move (box 4 12 14) 115 0 7)", "0.7"));
    assert!(verdict(&hit) == "fails" && (num(&hit["witness"][0]) - 60.0).abs() < 3.0 && verdict(&past) == "holds", "{}\n{}", pretty(&hit), pretty(&past));
}

#[test]
fn how_a_claim_held_over_a_motion_is_said_with_its_moment() {
    let s = Scratch::new("motion-held");
    let m = s.model(
        "slide.ink",
        "(import \"std\")\n(t-span 0 1s)\n(body wall (shape (move (box 10 10 10) 55 0 0)))\n(body block (shape (box 10 10 10)))\n\
         (assembly root (instance w wall) (instance b block (at) (slide x (* 45.03mm/s t))))\n\
         (require clear (disjoint (shape-of root/w) (shape-of root/b)) (accuracy 0.1))\n",
    );
    let d = s.ink(["require", &m]).ok();
    let a = &d["requirements"][0];
    let (t, x) = (num(&a["near"]["params"]["t"]), num(&a["near"]["at"][0]));
    assert!(verdict(a) == "holds" && a["held"] == "to the accuracy" && num(&a["near"]["depth"]) > 0.0 && 50.0 < x && x < 5.0 + 45.03 * t, "{}", pretty(&d));
}

#[test]
fn a_near_point_says_its_moment_where_the_frame_cancels_time() {
    let s = Scratch::new("motion-held-frame");
    let m = s.model(
        "pair.ink",
        "(import \"std\")\n(t-span 2s 3s)\n(body a (shape (box 10 10 10)))\n(body b (shape (box 10 10 10)))\n\
         (assembly root (instance a a (at) (slide x (* 10mm/s t))) (instance b b (at (move 9.95 0 0)) (slide x (* 10mm/s t))))\n\
         (require clear (disjoint (shape-of root/a) (shape-of root/b)) (accuracy 0.1))\n",
    );
    let d = s.ink(["require", &m]).ok();
    let a = &d["requirements"][0];
    let (t, x) = (num(&a["near"]["params"]["t"]), num(&a["near"]["at"][0]));
    assert!(verdict(a) == "holds" && a["held"] == "to the accuracy" && (2.0..=3.0).contains(&t) && (10.0 * t + 4.95 < x && x < 10.0 * t + 5.0), "{}", pretty(&d));
    assert!(!has(&a["param_spans"], "t"), "{}", pretty(&d));
}

const SHAFT: &str = r#"(import "std")
(t-span 0 1s)
(body shaft (shape (min (max (cylinder-z R 40) (- x 3.5)) (move (cylinder-z 8 4) 0 0 17))))
(body block (shape (subtract (box 20 20 10) (cylinder-z 4.3 12))))
(assembly root (instance blk block) (instance s shaft (at) (turn z (* 360deg/s t))))
"#;

#[test]
fn a_d_shaft_turning_in_its_bore_holds_and_one_too_fat_fails() {
    let s = Scratch::new("motion-dshaft");
    let [fits, fat] = ["4", "4.6"].map(|r| row(s.ink(["interfere", &s.model(&format!("dshaft-{r}.ink"), &SHAFT.replace("R", r))])));
    assert!(verdict(&fits) == "holds" && fits["motion"]["how"] == "t ranged" && verdict(&fat) == "fails", "{}\n{}", pretty(&fits), pretty(&fat));
}

#[test]
#[ignore = "slow: owed for a change to joints, placements or interfere's t-ranged proof"]
fn a_d_shaft_placed_off_its_joints_axis_as_cad_places_one_holds() {
    let s = Scratch::new("motion-dshaft-cad");
    let cad = SHAFT
        .replace("(instance s shaft (at)", "(instance s line (at)")
        .replace("(assembly root", "(assembly line (instance s shaft (at (rot 1 0 0 0.00003) (move OFF 0 0))))\n(assembly root")
        .replace("R", "4");
    let [near, far] = ["0.0025", "0.02"].map(|o| row(s.ink(["interfere", &s.model(&format!("dshaft-cad-{o}.ink"), &cad.replace("OFF", o))])));
    assert!(
        verdict(&near) == "holds" && near["motion"]["how"] == "t ranged" && verdict(&far) == "holds" && far["motion"]["how"] == "t ranged",
        "{}\n{}",
        pretty(&near),
        pretty(&far)
    );
}

#[test]
fn a_cad_rollers_key_spinning_past_a_post_is_never_held_guaranteed() {
    let s = Scratch::new("motion-keyed-roller");
    let keyed = r#"(import "std")
(t-span 0 1s)
(body roller (shape (place (min (subtract (move (cylinder-z 12 30) -50.4 16.1 0) (move (cylinder-z 10 31) -50.4 16.1 0)) (move (box 2 2 10) -50.4 29 0)) (at (rot 0.57735 0.57735 0.57735 120)))))
(body arm (shape (move (box 100 6 4) 50 0 -20)))
(body post (shape (cylinder-z 0.5 40)))
(assembly line (instance tube roller (at (move 0 50.4003 -16.1) (rot 0.57735 0.57735 0.577351 240))))
(assembly swing (instance a arm) (instance l line (at (move 100 0 0))SPIN))
(assembly root (instance s swing (at) (turn z (* 60deg/s t))) (instance p post (at (move 97.860871 56.5 0))))
"#;
    let [spun, still] = [("spun", " (turn z (* 3600deg/s t))"), ("still", "")].map(|(k, spin)| {
        let d = s.ink(["interfere", &s.model(&format!("keyed-{k}.ink"), &keyed.replace("SPIN", spin))]).ok();
        rows(&d).iter().find(|p| p["pair"][1] == "root/p").cloned().unwrap_or_else(|| panic!("{}", pretty(&d)))
    });
    assert!(verdict(&spun) == "fails" && (0.4768..0.4797).contains(&num(&spun["t"])) && verdict(&still) == "holds", "{}\n{}", pretty(&spun), pretty(&still));
}

#[test]
fn a_boss_on_a_still_stator_fails_where_a_turning_rotors_lobes_reach_it() {
    let s = Scratch::new("motion-boss");
    let boss = s.model(
        "boss.ink",
        r#"(import "std")
(t-span 0 1s)
(body stator (shape (min (subtract (cylinder-z 30 6) (cylinder-z 20 8)) (move (box 6 6 6) 0 17.5 0))))
(body rotor (shape (max (repeat-polar (move (box 18 3 6) 7 0 0) 6) (cylinder-z 17 6))))
(assembly root (instance st stator) (instance ro rotor (at) (turn z (+ 100 (* 100 (/ t 1s))))))
"#,
    );
    let p = row(s.ink(["interfere", &boss]));
    assert!(verdict(&p) == "fails" && (13.0..47.0).contains(&((100.0 + 100.0 * num(&p["t"])) % 60.0)), "{}", pretty(&p));
}

#[test]
fn a_field_reading_t_only_times_a_param_at_zero_is_checked_once() {
    let s = Scratch::new("motion-still-belt");
    let belt = s.model(
        "still-belt.ink",
        r#"(import "std")
(param anim 0)
(t-span 0 10s)
(body belt (shape (box (+ 100 (* anim (sin (* 1rad/s t)))) 6 1.4)))
(body plate (shape (move (box 50 50 4) 0 0 -2.7)))
(require on (touches (shape-of belt) (shape-of plate)))
"#,
    );
    let still = row(s.ink(["require", &belt]));
    let moving = row(s.ink(["require", &belt, "--param", "anim=1"]));
    assert!(
        verdict(&still) == "holds" && !has(&still, "motion") && verdict(&moving) == "unknown" && moving["motion"]["how"] == "measured",
        "{}\n{}",
        pretty(&still),
        pretty(&moving)
    );
}

#[test]
fn a_belts_wrap_turning_with_its_pulley_holds_measured_and_a_slipping_one_fails() {
    let s = Scratch::new("motion-wrap");
    let wrap = r#"(import "std")
(t-span 0 1s)
(def n 12)
(def p 4)
(def r (/ (* n p) (* 2 pi)))
(def P (path-loop (vec (path-arc (vec 0 0 0) (vec 0 0 1) r (vec 0 1 0) pi) (path-line (vec 0 (neg r) 0) (vec 40 (neg r) 0))
  (path-arc (vec 40 0 0) (vec 0 0 1) r (vec 0 -1 0) pi) (path-line (vec 40 r 0) (vec 0 r 0))) (vec 0 0 1)))
(def band (move (rect-2d 0.8 4) -0.6 0 0))
(def tooth (move (rect-2d 1.2 1.2) 0 0.4 0))
(body (belt (q 0)) (shape (let ((R (path-features tooth p (* q (/ (* n p) 360)))))
  (path-pieces P (lambda (c i) (min (path-sweep-at band c) (max (path-repeat-at R P i c) (- (abs (nth c 2)) 2)))) 1.5))))
(body pulley (shape (min (subtract (cylinder-z (+ r 0.1) 6) (repeat-polar (move (box 3 1.6 8) r 0 0) n) (cylinder-z 1 10)) FILL)))
(def q (* 90 (/ t 1s)))
(assembly root (instance b (belt q)) (instance pul pulley (at) (turn z (* RATE q))))
"#;
    let nothing = "(move (box 1 1 1) 0 0 -50)";
    let [carried, filled, slips] = [("fits", nothing, "1"), ("filled", "(move (box 3 0.8 6) (neg r) 0 0)", "1"), ("slips", nothing, "2")]
        .map(|(k, f, rate)| row(s.ink(["interfere", &s.model(&format!("wrap-{k}.ink"), &wrap.replace("FILL", f).replace("RATE", rate))])));
    assert!(verdict(&carried) == "holds" && carried["motion"]["how"] == "t ranged", "{}", pretty(&carried));
    assert!(verdict(&filled) == "fails", "{}", pretty(&filled));
    assert!(verdict(&slips) == "fails", "{}", pretty(&slips));
}

#[test]
fn a_part_still_over_its_span_is_checked_at_a_moment_of_it_not_at_t_zero() {
    let s = Scratch::new("motion-phase");
    let phase = r#"(import "std")
HEAD(body block (shape (box 10 10 10)))
(body wall (shape (move (box 10 10 10) 15 0 0)))
(assembly root (instance w wall) (instance b block (at) (slide x (* SLID (min 1 (/ t 1s)))) (limits 0 5)))
(require clear (disjoint (shape-of root/b) (shape-of root/w)))
(require seated (touches (shape-of root/b) (shape-of root/w)))
"#;
    let by_flag = s.model("phase.ink", &phase.replace("HEAD", "").replace("SLID", "10"));
    let by_file = s.model("phase-file.ink", &phase.replace("HEAD", "(t-span 1.5s 2s)\n").replace("SLID", "10"));
    for d in [s.ink(["require", &by_flag, "--t-span", "1.5:2"]).ok(), s.ink(["require", &by_file]).ok()] {
        assert!(verdicts(&d) == ["fails"; 3], "{}", pretty(&d));
    }
    let touch = s.model("phase-touch.ink", &phase.replace("HEAD", "").replace("SLID", "5"));
    let seat = row(s.ink(["require", &touch, "--t-span", "1.5:2", "--name", "seated"]));
    assert!(verdict(&seat) == "holds", "{}", pretty(&seat));
    let d = s.ink(["interfere", &by_flag, "--t-span", "1.5:2"]).ok();
    assert!(d["overlapping_pairs"] == 1 && d["pairs_apart_by_bounding_boxes"] == 0, "{}", pretty(&d));
}

#[test]
#[ignore = "slow: owed for a change to claims over a motion (t ranged or estimated)"]
fn claims_over_a_motion_are_proven_t_ranged_and_those_no_range_decides_are_estimates() {
    let s = Scratch::new("motion-measured");
    let sub = s.model(
        "subset-span.ink",
        r#"(import "std")
(body ball (shape (move (sphere 4) (* 12 (/ t 1s)) 0 0)))
(require inside (subset (shape-of ball) (- (move (sphere 4) (* 12 (/ t 1s)) 0 0) 0.01)))
"#,
    );
    let a = row(s.ink(["require", &sub, "--res", "0.05", "--t-span", "0:1"]));
    assert!(verdict(&a) == "holds", "{}", pretty(&a));
    let thick = s.model(
        "thick-span.ink",
        r#"(import "std")
(t-span 0 1s)
(body ball (shape (move (sphere 4) (* 12 (/ t 1s)) 0 0)))
(require thick (min-thickness (shape-of ball) > 1) (res 0.25))
(body growing (shape (sphere (+ 4 (/ t 1s)))))
(require growing-thick (min-thickness (shape-of growing) > 1) (res 0.25))
"#,
    );
    let d = s.ink(["require", &thick]).ok();
    let moved = rows(&d).iter().find(|a| a["name"] == "thick").unwrap();
    assert!(moved["status"] == "holds" && moved["accuracy"].is_null() && moved["motion"]["how"] == "rigid", "{}", pretty(moved));
    let grown = rows(&d).iter().find(|a| a["name"] == "growing-thick").unwrap();
    assert!(d["all_yes"] == false && d["all_proven"] == false && grown["status"] == "unknown", "{}", pretty(&d));
    assert!(pretty(grown).contains("not settled between the moments read"), "{}", pretty(grown));
    let ov = s.model(
        "overlaps-span.ink",
        r#"(import "std")
(body a (shape (box 10 10 10)))
(body b (shape (move (box 10 10 10) (* 40 (/ t 1s)) 0 0)))
(require meet (overlaps (shape-of a) (shape-of b)))
"#,
    );
    let a = row(s.ink(["require", &ov, "--t-span", "0:0.2"]));
    assert!(verdict(&a) == "holds estimate", "{}", pretty(&a));
    let out = s.model(
        "slide-out.ink",
        r#"(import "std")
(body box (shape (box 10 10 10)))
(body ball (shape (sphere 1)))
(assembly root (instance c box (at (move 0 0 0))) (instance s ball (at (move 0 0 0)) (slide x (* 8mm/s t))))
(require inside (subset (shape-of root/s) (shape-of root/c)))
"#,
    );
    let a = row(s.ink(["require", &out, "--t-span", "0:1"]));
    assert!(a["status"] == "fails" && a["accuracy"] == 0.05 && num(&a["t"]) > 0.5 && num(&a["t"]) <= 1.0, "{}", pretty(&a));
    let a = row(s.ink(["require", &out, "--t-span", "0:0.3"]));
    assert!(a["status"] == "holds" && a["accuracy"] == 0.05, "{}", pretty(&a));
}

#[test]
fn value_claims_speed_limits_and_relation_claims_hold_to_their_accuracy_and_are_unknown_without() {
    let s = Scratch::new("motion-value-accuracy");
    let wave = "(* 10 (sin (* 6.283185307179586 (/ t 1s))))";
    let turn = "(turn z (* 10 (* 0.15915494309189535 (- 1 (cos (* 6.283185307179586 (/ t 1s)))))))";
    let tv = s.model(
        "value-accuracy.ink",
        &format!(
            r#"(import "std")
(t-span 0 1s)
(param p 1 (tol 0 1))
(body ball (shape (sphere 1)))
(assembly exact (instance w ball (at (move 0 0 0)) {turn} (speed-limits -10deg/s 10deg/s)))
(assembly tolerant (instance w ball (at (move 0 0 0)) {turn} (speed-limits -10deg/s 10deg/s (accuracy 0.01deg/s))))
(assembly related (instance a ball (at (move 0 0 0))) (instance b ball (at (move 5 0 0)))
  (relate a b (lambda (fa fb sa sb) (relation demo (claim swing {wave} -10 10) (claim swing-to {wave} -10 10 (accuracy 0.01))))))
(require exact (value {wave} < 10))
(require to-0.01 (value {wave} < 10) (accuracy 0.01))
(require past-0.01 (value {wave} < 9.95) (accuracy 0.01))
(require ranged-exact (value (* p (- 2 p)) <= 1))
(require ranged (value (* p (- 2 p)) <= 1) (accuracy 0.001))
"#
        ),
    );
    let d = s.ink(["require", &tv]).ok();
    let opt = |v: &Value| v.as_f64().map_or("-".to_string(), |x| x.to_string());
    let got: std::collections::BTreeMap<String, String> = rows(&d)
        .iter()
        .map(|a| (a["name"].as_str().unwrap().to_string(), format!("{} {} {}", a["status"].as_str().unwrap(), opt(&a["accuracy"]), opt(&a["accuracy_asked"]))))
        .collect();
    let want: std::collections::BTreeMap<String, String> = [
        ("speed-limits:exact/w", "unknown - -"),
        ("speed-limits:tolerant/w", "holds 0.01 -"),
        ("relate:related/a~b/swing", "unknown - -"),
        ("relate:related/a~b/swing-to", "holds 0.01 -"),
        ("exact", "unknown - -"),
        ("to-0.01", "holds 0.01 -"),
        ("past-0.01", "fails 0.01 -"),
        ("ranged-exact", "unknown - 0"),
        ("ranged", "holds 0.001 -"),
    ]
    .map(|(k, v)| (k.to_string(), v.to_string()))
    .into();
    assert_eq!(got, want, "{}", pretty(&d));
    let past = rows(&d).iter().find(|a| a["name"] == "past-0.01").unwrap();
    assert!(num(&past["value"]) >= 9.96 && num(&past["t"]) > 0.2 && num(&past["t"]) < 0.3, "{}", pretty(past));
    assert!(d["all_yes"] == false && d["all_proven"] == false && d["counts"] == json!({"yes": 4, "no": 1, "not settled": 4}), "{}", pretty(&d["counts"]));
}

#[test]
fn a_values_accuracy_is_the_models_own_and_a_volumes_its_bounds() {
    let s = Scratch::new("motion-accuracy");
    let vu = s.model(
        "volume-accuracy.ink",
        r#"(import "std")
(body b (shape (box 10 10 10)))
(require vol (volume (shape-of b) > 999) (accuracy 1mm3))
(require v (value 2 < 3) (accuracy 0.1))
"#,
    );
    let a: std::collections::BTreeMap<String, Value> = rows(&s.ink(["require", &vu]).ok()).iter().map(|x| (x["name"].as_str().unwrap().to_string(), x.clone())).collect();
    assert!(a["v"]["accuracy"] == 0.1 && a["vol"]["accuracy"] == 1.0 && a["vol"]["status"] == "holds", "{}\n{}", pretty(&a["v"]), pretty(&a["vol"]));
}

const NEAR_PASS: &str = r#"(import "std")
(body arm (shape (move (box 35 4 4) 17.5 0 0)))
(body post (shape (move (cylinder-z 0.5 20) 36.2 0 0)))
(assembly root (instance arm arm (at (rot-z (* 360 (/ t 1s))))) POST)
(require clear (clearance (shape-of root/arm) (shape-of root/post) 0.2))
"#;

#[test]
fn a_near_pass_holds_t_ranged_the_post_still_or_turning() {
    let s = Scratch::new("motion-near-pass");
    let still = s.model("motion2.ink", &NEAR_PASS.replace("POST", "(instance post post)"));
    let turning = s.model("motion2-turning.ink", &NEAR_PASS.replace("POST", "(instance post post (at (rot-z (* 10 (/ t 1s)))))"));
    let a = row(s.ink(["require", &still, "--t-span", "0:1", "--res", "0.1"]));
    assert!(verdict(&a) == "holds" && a["motion"]["how"] == "t ranged", "{}", pretty(&a));
    let a = row(s.ink(["require", &turning, "--t-span", "0:1", "--res", "0.1"]));
    assert!(verdict(&a) == "holds", "{}", pretty(&a));
}

#[test]
fn an_arm_turning_about_its_own_axis_is_apart_by_its_boxes_or_proven_with_t_ranged() {
    let s = Scratch::new("motion-envelope");
    let on_axis = s.model("motion2.ink", &NEAR_PASS.replace("POST", "(instance post post)"));
    let d = s.ink(["interfere", &on_axis, "--t-span", "0:1"]).ok();
    assert!(rows(&d).is_empty() && d["pairs_apart_by_bounding_boxes"] == 1, "{}", pretty(&d));
    let at45 = s.model("motion3.ink", &NEAR_PASS.replace("POST", "(instance post post)").replace("36.2 0 0", "25.5973 25.5973 0"));
    let d = s.ink(["interfere", &at45, "--t-span", "0:1"]).ok();
    let p = &rows(&d)[0];
    assert!(rows(&d).len() == 1 && verdict(p) == "holds" && p["motion"]["how"] == "t ranged", "{}", pretty(&d));
}

#[test]
fn parts_following_each_other_on_a_track_are_apart_by_their_boxes_over_pieces_of_the_motion() {
    let s = Scratch::new("motion-track");
    let track = s.model(
        "track.ink",
        r#"(import "std")
(t-span 0 1s)
(body block (shape (box 2 2 2)))
(assembly root (instance lead block (at (move (* 100 (/ t 1s)) 0 0))) (instance next block (at (move (- (* 100 (/ t 1s)) 10) 0 0))))
"#,
    );
    let bob = s.model(
        "track-bob.ink",
        r#"(import "std")
(t-span 0 1s)
(body block (shape (box 2 2 2)))
(body bob (shape (move (box 2 2 2) 0 0 (* 0.1 (sin (* 360 (/ t 1s)))))))
(assembly root (instance lead block (at (move (* 100 (/ t 1s)) 0 0))) (instance next bob (at (move (- (* 100 (/ t 1s)) 10) 0 0))))
"#,
    );
    for m in [track, bob] {
        let d = s.ink(["interfere", &m]).ok();
        assert!(rows(&d).is_empty() && d["pairs_apart_by_bounding_boxes"] == 1, "{m}:\n{}", pretty(&d));
    }
}

#[test]
fn interfere_counts_the_pairs_holding_as_estimates() {
    let s = Scratch::new("motion-swing-bob");
    let swing = s.model(
        "swing-bob.ink",
        r#"(import "std")
(t-span 0 1s)
(body bob (shape (move (box 4 4 4) (+ 300 (* 0.5 (sin (* 720 (/ t 1s))))) 0 0)))
(body post (shape (move (cylinder-z 1 20) 0 300 0)))
(assembly root (instance arm bob (at (rot-z (* 130 (/ t 1s))))) (instance post post))
"#,
    );
    let d = s.ink(["interfere", &swing]).ok();
    assert!(d["overlapping_pairs"] == 1 && d.get("holding_pairs_estimated").is_none() && verdicts(&d) == ["fails"], "{}", pretty(&d));
    assert!((0.66..0.72).contains(&num(&rows(&d)[0]["t"])), "{}", pretty(&d));
}

#[test]
fn a_ball_whose_field_reads_t_is_checked_against_a_clearance_t_ranged() {
    let s = Scratch::new("motion-sweep");
    for (gap, want) in [(4, "fails"), (6, "holds")] {
        let sw = s.model(
            &format!("sweep-{gap}.ink"),
            &format!(
                r#"(import "std")
(body ball (shape (move (sphere 2) (* 100 (- (/ t 1s) 0.5)) 0 0)))
(body post (shape (move (cylinder-z 1 10) 23 {gap} 0)))
(assembly root (instance ball ball) (instance post post))
(require clear (clearance (shape-of root/ball) (shape-of root/post) 2))
"#
            ),
        );
        let a = row(s.ink(["require", &sw, "--t-span", "0:1", "--res", "0.05"]));
        let at = if want == "fails" { a["t"].as_f64().unwrap_or(0.73) } else { 0.73 };
        assert!(verdict(&a) == want && (at - 0.73).abs() < 0.05, "gap {gap}: {}", pretty(&a));
    }
}

#[test]
fn a_pin_joint_holds_over_the_eyes_motion_on_the_pin_and_an_oversized_pin_fails_there() {
    let s = Scratch::new("motion-pin");
    let pj = s.model(
        "pin.ink",
        r#"(import "std")
(param hole 3.4)
(def th (* 2 pi (/ t 1s))) (def bx (* 10 (cos th))) (def by (* 10 (sin th)))
(body crank (shape (min (extrude-z (move (rect-2d 16 8) 5 0 0) 0 4) (move (cylinder-z 3 6) 10 0 6))))
(body link (shape (max (extrude-z (move (rect-2d 50 10) 20 0 0) 5 8) (- hole (len2 x y)))))
(assembly root (instance crank crank (at (rot-z (* 360 (/ t 1s)))))
  (instance link link (at (rot-z (* (/ 180 pi) (atan2 (neg by) 60))) (move bx by 0))))
"#,
    );
    let d = s.ink(["interfere", &pj, "--t-span", "0:0.25"]).ok();
    assert!(d["overlapping_pairs"] == 0 && rows(&d).iter().all(|p| verdict(p) == "holds"), "{}", pretty(&d));
    let p = row(s.ink(["interfere", &pj, "--t-span", "0:0.25", "--param", "hole=2.7"]));
    let (w, t) = (nums(&p["witness"]), num(&p["t"]));
    let pin = [10.0 * (2.0 * std::f64::consts::PI * t).cos(), 10.0 * (2.0 * std::f64::consts::PI * t).sin()];
    let r = if w.len() == 3 { (w[0] - pin[0]).hypot(w[1] - pin[1]) } else { f64::NAN };
    assert!(verdict(&p) == "fails" && (2.7..=3.0).contains(&r), "{r}: {}", pretty(&p));
}

#[test]
fn a_hole_turning_about_its_axis_round_a_pin_holds_and_off_its_axis_hits_it() {
    let s = Scratch::new("motion-turning-hole");
    for (ecc, want) in [("0", "holds"), ("0.5", "fails")] {
        let rh = s.model(
            &format!("rotating-hole-{ecc}.ink"),
            &format!(
                r#"(import "std")
(body plate (shape (subtract (box 10 10 4) (move (cylinder-z 3.2 100) {ecc} 0 0))))
(body pin (shape (cylinder-z 3 20)))
(assembly root (instance plate plate (at (rot-z (* 360 (/ t 1s))))) (instance pin pin))
(require clear (disjoint (shape-of root/pin) (shape-of root/plate)))
"#
            ),
        );
        let a = row(s.ink(["require", &rh, "--t-span", "0:1"]));
        let ok = verdict(&a) == want && (want == "holds" || (0.0..=1.0).contains(&num(&a["t"])));
        assert!(ok, "{ecc} off: {}", pretty(&a));
    }
}

#[test]
fn a_planet_placed_by_t_in_a_ring_is_asked_over_t_as_its_input() {
    let s = Scratch::new("motion-planet");
    for (orbit, want) in [("12", "holds"), ("13.5", "fails")] {
        let pl = s.model(
            &format!("planet-{orbit}.ink"),
            &format!(
                r#"(import "std")
(t-span 0 1s)
(body ring (shape (subtract (cylinder-z 30 6) (cylinder-z 20 8))))
(body planet (shape (subtract (min (cylinder-z 5 4) (move (box 4 1 4) 5 0 0)) (cylinder-z 1 8))))
(assembly root (instance r ring) (instance p planet (at (rot-z (* -720 (/ t 1s))) (move {orbit} 0 0) (rot-z (* 72 (/ t 1s))))))
(require apart (disjoint (shape-of root/r) (shape-of root/p)))
"#
            ),
        );
        let p = row(s.ink(["interfere", &pl]));
        assert!(verdict(&p) == want && !has(&p, "over"), "{orbit} out: {}", pretty(&p));
        let a = row(s.ink(["require", &pl]));
        let ok = verdict(&a) == want && (want == "holds" || (0.0..=1.0).contains(&num(&a["t"])));
        assert!(ok, "{orbit} out, asserted: {}", pretty(&a));
    }
}

fn lever(pin: &str, post: &str, bore: &str, frame: &str) -> String {
    format!(
        r#"(import "std")
(t-span 0 1s)
(body base (shape (min (move (box 40 40 4) 0 0 -12) (move (cylinder-z {pin} 12) 0 0 -4){post})))
(body lever (shape (subtract (min (move (box 120 12 4) 60 0 0) (move (cylinder-z 6 4) 0 0 4)) (cylinder-z {bore} 4.0001))){frame})
"#
    )
}

const LEVER_JOINT: &str = "(assembly root (instance b base) (instance l lever (at) (turn z (* 120deg/s t))))\n";

fn levers(tag: &str, pin: &str, post: &str, want: &str) {
    let s = Scratch::new(tag);
    let offset =
        ("offset", "\n (frame pivot (at (rot-x 180) (move 0 0 2)))", "(assembly root (instance b base) (instance l lever (at (move 0 0 2)) pivot (turn z (* 120deg/s t))))\n");
    let tilted = ("tilted", "", "(assembly arm (instance b base) (instance l lever (at) (turn z (* 120deg/s t))))\n(assembly root (instance a arm (at (rot-x 30))))\n");
    for (name, frame, asm) in [("joint", "", LEVER_JOINT), offset, tilted] {
        let p = row(s.ink(["interfere", &s.model(&format!("lever-{name}.ink"), &(lever(pin, post, "3.6", frame) + asm))]));
        let ok = match want {
            "holds" => verdict(&p) == "holds",
            "fails" => verdict(&p) == "fails",
            _ => verdict(&p) == "fails" && (82.3..97.7).contains(&(120.0 * num(&p["t"]))),
        };
        assert!(ok, "a lever on a pin {pin}{post}, {name}: want {want}: {}", pretty(&p));
    }
}

#[test]
fn a_long_lever_on_a_pin_0_6_clear_of_its_bore_holds_however_placed() {
    levers("motion-lever-holds", "3", "", "holds");
}

#[test]
fn a_long_lever_on_a_pin_cutting_its_bore_fails_however_placed() {
    levers("motion-lever-fails", "4", "", "fails");
}

#[test]
fn a_long_lever_meets_a_post_where_its_turn_carries_it_however_placed() {
    levers("motion-lever-post", "3", " (move (cylinder-z 2 8) 0 60 -4)", "at the post");
}

#[test]
#[ignore = "slow: owed for a change to interfere over a motion, or to how an unknown says where"]
fn a_bore_cut_short_by_twice_the_accuracy_is_unknown_at_once_saying_where() {
    let s = Scratch::new("motion-press");
    let two = "(body block (shape (box 4 4 4)))\n(assembly arms (instance l lever (at) (turn z (* 120deg/s t))) (instance k block (at (rot-z (* -90 (/ t 1s))) (move 0 -40 0))))\n\
               (assembly root (instance b base) (instance m arms))\n(require apart (disjoint (shape-of root/b) (shape-of root/m)))\n";
    for (name, cmd, bore, text) in [("on its joint", "interfere", "2.9", LEVER_JOINT), ("over t", "require", "2.9", two)] {
        let p = row(s.ink([cmd, &s.model(&format!("press-{cmd}.ink"), &(lever("3", "", bore, "") + text))]));
        assert!(verdict(&p) == "unknown" && has(&p["motion"], "undecided"), "{name}: {}", pretty(&p));
    }
}

#[test]
fn an_answer_over_a_motion_is_the_same_on_any_threads() {
    let s = Scratch::new("motion-discs");
    let discs = s.model(
        "discs.ink",
        r#"(import "std")
(t-span 0.18s 0.25s)
(body off (shape (move (cylinder-z 10 4) 0.2 0 0)))
(body bump (shape (move (box 2 0.2 4) 0 10.15 0)))
(assembly root (instance f off (at (rot-z (* 360 (/ t 1s))))) (instance b bump))
(require off (disjoint (shape-of root/f) (shape-of root/b)))
"#,
    );
    let answer = |threads: &str| {
        let a = row(s.ink(["require", &discs]).env("INK_NO_CACHE", "1").env("RAYON_NUM_THREADS", threads));
        assert!(a["status"] == "fails" && a["motion"]["steps"].as_u64().unwrap() > 1, "{threads} threads: {}", pretty(&a));
        json!([a["status"], a["t"], a["motion"]["steps"], a["witness"], a["value"]])
    };
    let one = answer("1");
    for threads in ["16", "16"] {
        assert_eq!(answer(threads), one, "{threads} threads against 1");
    }
}

#[test]
fn a_pulley_turned_by_t_about_its_axis_on_a_shaft_its_bore_touches_holds() {
    let s = Scratch::new("motion-own-turn");
    let ot = r#"(import "std")
(t-span 0 1s)
(body shaft (shape (min (move (box 40 40 4) 0 0 -12) (move (cylinder-z 2.5 30) 0 0 5))))
(body pulley (shape (subtract (min (move (cylinder-z 8 6) 0 0 3) (move (box 40 4 2) 20 0 3)) (cylinder-z 2.5 30))))
(assembly root (instance s shaft (at (move 10 0 0))) (instance p pulley (at (rot-z (* 720 (/ t 1s))) (move 10 0 0))))
"#;
    for (name, text) in [("own-turn.ink", ot.to_string()), ("own-turn-twice.ink", ot.replace("(rot-z (* 720 (/ t 1s)))", "(rot-z (* 360 (/ t 1s))) (rot-z (* 360 (/ t 1s)))"))] {
        let p = row(s.ink(["interfere", &s.model(name, &text)]));
        assert!(verdict(&p) == "holds", "{name}: {}", pretty(&p));
    }
}

#[test]
fn a_shaft_tilted_by_its_placement_in_a_still_bore_is_one_still_question_about_any_axis() {
    let s = Scratch::new("motion-tilted-shaft");
    let model = |axis: &str, r: &str| {
        let (bore, turn) = match axis {
            "y" => ("(move (cylinder-y 4 12) 0 0 15)", "(rot-x -90)"),
            _ => ("(move (cylinder-z 4 12) 0 0 15)", "(move 0 0 0)"),
        };
        let screw = if axis == "y" { "(move (cylinder-z 1.5 2) 0 0 20.4)" } else { "(move (cylinder-x 1.5 2) 5.4 0 15)" };
        let block = if axis == "y" { "(box 30 10 20)" } else { "(box 30 20 10)" };
        format!(
            "(import \"std\")\n(t-span 0 12s)\n(def tilt (* 35 (cos (* 30 (/ t 1s)))))\n\
             (body block (shape (min (subtract (move {block} 0 0 15) {bore}) {screw})))\n(body shaft (shape (cylinder-z {r} 300)))\n\
             (assembly carrier (instance s shaft (at {turn})))\n\
             (assembly root (instance b block (at (move 0 0 25))) (instance c carrier (at (rot-{axis} tilt) (move 0 0 40))))\n"
        )
    };
    for axis in ["y", "z"] {
        let p = row(s.ink(["interfere", &s.model(&format!("tilted-{axis}.ink"), &model(axis, "4"))]));
        let still = p["motion"]["how"] == "t ranged" && !has(&p["param_spans"], "t");
        assert!(verdict(&p) == "holds" && still, "about {axis}: {}", pretty(&p));
        let p = row(s.ink(["interfere", &s.model(&format!("tilted-{axis}-fat.ink"), &model(axis, "4.2"))]));
        assert!(verdict(&p) == "fails", "oversize, about {axis}: {}", pretty(&p));
    }
}

#[test]
fn a_pin_a_turning_hole_leaves_fails_whichever_way_the_turn_is_shared() {
    let s = Scratch::new("motion-shared-turn");
    let disc = "(body disc (shape (subtract (cylinder-z 30 4) (move (cylinder-z 3 10) 10 0 0))))\n(body pin (shape (cylinder-z 2 20)))\n";
    for (name, asm, pin) in [
        ("own-turn-shared", "(assembly root (instance d disc (at (rot-z (* 90 (/ t 1s))))) (instance p pin (at (rot-z (* 90 (/ t 1s))) (move 10 0 0))))\n", "p"),
        (
            "own-turn-carrier",
            "(assembly carrier (instance p pin (at (rot-z (* 90 (/ t 1s))) (move 10 0 0))))\n(assembly root (instance d disc) (instance c carrier (at (rot-z (* 90 (/ t 1s))))))\n",
            "c/p",
        ),
        ("joints-same-drive", "(assembly root (instance d disc (at) (turn z (* 90deg/s t))) (instance p pin (at (move 10 0 0)) (turn z (* 90deg/s t))))\n", "p"),
    ] {
        let sh = s.model(&format!("{name}.ink"), &format!("(import \"std\")\n(t-span 0 1s)\n{disc}{asm}(require apart (disjoint (shape-of root/d) (shape-of root/{pin})))\n"));
        let (p, a) = (row(s.ink(["interfere", &sh])), row(s.ink(["require", &sh])));
        assert!(verdict(&p) == "fails" && verdict(&a) == "fails" && num(&p["t"]) > 0.0 && num(&p["t"]) <= 1.0, "{name}:\n{}\n{}", pretty(&p), pretty(&a));
    }
}

const CRANK: &str = r#"(import "std")
(body arm (shape (move (box 20 2 2) 10 0 0)))
(body post (shape (move (cylinder-z 1 10) 0 15 0)))
(assembly (crank (a 0)) (instance post post) (instance arm arm (at) (turn z a) (limits -180 180)))
"#;

#[test]
fn a_pair_on_one_joint_clashes_where_the_drive_reaches_the_post() {
    let s = Scratch::new("motion-crank");
    s.model("crank.ink", CRANK);
    for (speed, want) in [(360.0, "fails"), (120.0, "fails"), (60.0, "holds")] {
        let f = s.model(
            &format!("crank-{speed}.ink"),
            &format!("(import \"std\")\n(import \"crank.ink\" as k)\n(t-span 0 1s)\n(assembly root (instance c (k.crank (* {speed} (/ t 1s))) (at (rot-x 20) (move 3 4 5))))\n"),
        );
        let p = row(s.ink(["interfere", &f]));
        let ok = verdict(&p) == want && (want == "holds" || (80.0..100.0).contains(&(speed * num(&p["t"]) % 360.0)));
        assert!(ok, "driven at {speed} deg/s: want {want}: {}", pretty(&p));
    }
}

#[test]
fn a_relation_without_a_zone_leaves_a_jointed_pairs_clash_and_one_with_a_zone_takes_it_off() {
    let s = Scratch::new("motion-crank-relation");
    for (name, rel) in [("crank-rel", "(relation near (data side 1))"), ("crank-zone", r#"(relation hit (zone "the post" (move (cylinder-z 1.5 12) 0 15 0)))"#)] {
        s.model(
            &format!("{name}-k.ink"),
            &format!(
                r#"(import "std")
(body arm (shape (move (box 20 2 2) 10 0 0)))
(body post (shape (move (cylinder-z 1 10) 0 15 0)))
(assembly (crank (a 0)) (instance post post) (instance arm arm (at) (turn z a) (limits -180 180))
  (relate post arm (lambda (fa fb sa sb) {rel})))
"#
            ),
        );
        let m =
            s.model(&format!("{name}.ink"), &format!("(import \"std\")\n(import \"{name}-k.ink\" as k)\n(t-span 0 1s)\n(assembly root (instance c (k.crank (* 360 (/ t 1s)))))\n"));
        let p = row(s.ink(["interfere", &m]));
        let kind = &p["relations"][0]["kind"];
        let ok = if name == "crank-rel" { verdict(&p) == "fails" && kind == "near" } else { verdict(&p) != "fails" && kind == "hit" };
        assert!(ok, "{name}: {}", pretty(&p));
    }
}

#[test]
fn moving_pairs_are_searched_side_by_side_each_row_its_own() {
    let s = Scratch::new("motion-side-by-side");
    let side = s.model(
        "side.ink",
        r#"(import "std")
(t-span 0 1s)
(body arm (shape (min (move (box 50 2 2) 25 0 0) (move (box 2 2 12) 49 0 5))))
(body post (shape (move (cylinder-z 0.5 4) 0 0 6)))
(body pin (shape (cylinder-z 0.5 4)))
(assembly root (instance arm arm (at) (turn z (* 360deg/s t))) (instance in post (at (move 47.3 0 0))) (instance on pin (at (move 40 0 0))))
"#,
    );
    let log = s.path("side.progress");
    let d = s.ink(["interfere", &side]).env("RAYON_NUM_THREADS", "2").env("INK_PROGRESS", &log).env("XDG_CACHE_HOME", s.path("cache")).env_remove("INK_NO_CACHE").ok();
    let lines: Vec<Value> = std::fs::read_to_string(&log).unwrap().lines().map(|l| serde_json::from_str(l).unwrap()).collect();
    let line = |key: &str, p: &str| lines.iter().any(|l| l[key] == json!(["root/arm", p]));
    let (inside, on) = (pair(&d, "root/arm", "root/in"), pair(&d, "root/arm", "root/on"));
    assert!(["root/in", "root/on"].iter().all(|p| line("running", p) && line("done", p)), "{lines:?}");
    assert!(verdict(inside) == "holds" && verdict(on) == "fails" && (0.0..0.01).contains(&num(&on["t"])), "{}", pretty(&d));
}

#[test]
fn copies_of_a_sub_assembly_searched_side_by_side_ask_one_question() {
    let s = Scratch::new("motion-copies");
    let copies = s.model(
        "copies.ink",
        &format!(
            r#"(import "std")
(t-span 0 1s)
(body arm (shape (min (move (box 50 2 2) 25 0 0) (move (box 2 2 12) 49 0 5))))
(body post (shape (move (cylinder-z 0.5 4) 0 0 6)))
(assembly unit (instance arm arm (at) (turn z (* 360deg/s t))) (instance in post (at (move 47.25 0 0))))
(assembly root{})
"#,
            (0..4).map(|k| format!(" (instance u{k} unit (at (move {} 0 0)))", 200 * k)).collect::<String>()
        ),
    );
    let run = || s.ink(["interfere", &copies]).env("RAYON_NUM_THREADS", "2").env("XDG_CACHE_HOME", s.path("cache")).env_remove("INK_NO_CACHE").ok();
    let (first, again) = (run(), run());
    let moving = |d: &Value| -> Vec<Value> { rows(d).iter().filter(|p| has(p, "motion")).cloned().collect() };
    assert!(moving(&first).len() == 4 && moving(&first).iter().all(|p| verdict(p) == "holds" && p["motion"]["how"] == "t ranged"), "{}", pretty(&first));
    assert!(moving(&again).iter().all(|p| p["cached"] == true && verdict(p) == "holds"), "{}", pretty(&again));
}

#[test]
fn a_stepper_rotor_and_a_pulley_on_its_shaft_hold() {
    let s = Scratch::new("motion-stepper");
    for part in ["motor.ink", "pulley.ink"] {
        std::fs::copy(fixture(part), s.join(part)).unwrap();
    }
    let pul = s.model(
        "pulley-rotor.ink",
        r#"(import "std")
(import "motor.ink" as stepper)
(import "pulley.ink" as pulley)
(t-span 0 1s)
(assembly (drv (a 0)) (instance rotor stepper.rotor (at) (turn z a)) (frame shaft (frame-of rotor shaft)))
(assembly root (instance m (drv (* 0.5 600rpm t (/ t 1s)))) (instance p pulley.part (at (move 0 0 -16) (frame-of m shaft)) hub))
"#,
    );
    let p = row(s.ink(["interfere", &pul]));
    assert!(verdict(&p) == "holds" && p["motion"]["how"] == "t ranged", "{}", pretty(&p));
    let st = s.model("rotor-stator.ink", "(import \"std\")\n(import \"motor.ink\" as stepper)\n(t-span 0 1s)\n(assembly root (instance m (stepper.drive (* 360 (/ t 1s)))))\n");
    let d = s.ink(["interfere", &st]).ok();
    let p = pair(&d, "root/m/stator", "root/m/rotor");
    assert!(verdict(p) == "holds", "{}", pretty(p));
}

#[test]
fn parts_fixed_together_riding_a_motion_are_a_still_question() {
    let s = Scratch::new("motion-rigid-group");
    for (sunk, want) in [(0.0, "holds"), (0.5, "fails")] {
        let rg = s.model(
            &format!("rigid-group-{sunk}.ink"),
            &format!(
                r#"(import "std")
(t-span 0 1s)
(body plate (shape (box 20 20 2)))
(body block (shape (move (box 6 6 6) 0 0 {})))
(body post (shape (move (cylinder-z 0.3 20) 14.6 0 0)))
(assembly payload (instance plate plate) (instance block block))
(assembly root (instance post post) (instance p payload (at (rot-x (* 20 (/ t 1s))) (rot-z (* 90 (/ t 1s))))))
"#,
                4.0 - sunk
            ),
        );
        let d = s.ink(["interfere", &rg]).ok();
        let rigid = pair(&d, "root/p/plate", "root/p/block");
        let passing = rows(&d).iter().find(|p| p["pair"] == json!(["root/post", "root/p/plate"]));
        let at = s.ink(["interfere", &rg, "--t", "0.7"]).ok();
        assert!(
            verdict(rigid) == want && !has(rigid, "motion") && passing.is_none_or(|p| verdict(p) == "holds") && verdict(pair(&at, "root/p/plate", "root/p/block")) == want,
            "sunk {sunk}:\n{}\n{}",
            pretty(&d),
            pretty(&at)
        );
    }
}

#[test]
fn a_keyed_shaft_turning_in_its_bore_fails_at_an_angle_of_its_turn_at_the_moment_it_reaches_it() {
    let s = Scratch::new("motion-keyed-shaft");
    let key = s.model(
        "keyed.ink",
        r#"(import "std")
(body bore (shape (subtract (box 30 30 6) (min (cylinder-z 5 20) (move (box 3 2 20) 5 0 0)))))
(body shaft (shape (min (cylinder-z 4.9 10) (move (box 2 1.6 10) 5 0 0))))
(t-span 0 1s)
(assembly root (instance b bore) (instance s shaft (at) (turn z (* 360deg/s t))))
"#,
    );
    let p = row(s.ink(["interfere", &key]));
    let (at, w) = (360.0 * num(&p["t"]), nums(&p["witness"]));
    assert!(verdict(&p) == "fails" && at > 5.0 && at < 355.0 && w.len() == 3 && (4.9..6.1).contains(&w[0].hypot(w[1])), "{}", pretty(&p));
}

fn geared(wheel: Option<&str>, related: bool) -> String {
    let text = std::fs::read_to_string(fixture("geared-drive.ink")).unwrap();
    let text = if related { text } else { text.replace("  (relate p w (gear-mesh zp zw module 20 (* 2 backlash))))", "  )") };
    assert!(text.contains(GEAR_TURN), "geared-drive.ink no longer turns its wheel by {GEAR_TURN}");
    wheel.map_or(text.clone(), |w| text.replace(GEAR_TURN, w))
}

const GEAR_TURN: &str = "(turn z (mesh-turn zp zw 0 (motor-turn output-rpm)))";

#[test]
#[ignore = "slow: owed for a change to gears, drives or measured motion claims"]
fn a_pinion_against_its_wheel_holds_measured_over_the_spin_up() {
    let s = Scratch::new("motion-geared-period");
    let unrelated = s.model("geared-unrelated.ink", &geared(None, false));
    let keyed =
        s.model("geared-keyed.ink", &geared(None, false).replace("(body pinion (shape (gear zp 8))", "(body pinion (shape (subtract (gear zp 8) (move (box 2 3 20) 4 0 0)))"));
    for (m, span) in [(unrelated, "0:1"), (keyed, "0:0.03")] {
        let d = s.ink(["interfere", &m, "--t-span", span, "--target", "root/fast"]).ok();
        let (p, rw) = (pair(&d, "root/fast/p", "root/fast/w"), pair(&d, "root/fast/m/rotor", "root/fast/w"));
        assert!(verdict(p).starts_with("holds") && verdict(rw).starts_with("holds"), "{m}:\n{}\n{}", pretty(p), pretty(rw));
    }
}

#[test]
fn a_wheel_of_the_wrong_ratio_or_phase_fails_against_its_pinion_at_an_angle_the_motor_reaches() {
    let s = Scratch::new("motion-geared");
    let ratio = GEAR_TURN.replace("zp zw", "20 zw");
    let phase = format!("(turn z (+ 4 {}))", &GEAR_TURN[8..GEAR_TURN.len() - 1]);
    for (name, text) in [("geared-ratio", geared(Some(&ratio), false)), ("geared-phase", geared(Some(&phase), false)), ("geared-related-ratio", geared(Some(&ratio), true))] {
        let p = s.model(&format!("{name}.ink"), &text);
        let d = s.ink(["interfere", &p, "--t-span", "0:0.05", "--target", "root/fast"]).ok();
        let (p0, rw) = (pair(&d, "root/fast/p", "root/fast/w"), pair(&d, "root/fast/m/rotor", "root/fast/w"));
        let t = num(&p0["t"]);
        let mut ok = verdict(p0) == "fails" && (0.0..=0.05).contains(&t) && verdict(rw).starts_with("holds");
        if name == "geared-related-ratio" {
            ok &= p0["relations"][0]["kind"] == "gear-mesh" && !has(p0, "contact_zones");
        }
        assert!(ok, "{name}:\n{}\n{}", pretty(p0), pretty(rw));
    }
}

#[test]
fn drives_are_read_in_real_numbers_not_the_steps_their_floats_take() {
    let s = Scratch::new("motion-real-drives");
    let path = s.model(
        "float-shared-small.ink",
        r#"(import "std")
(t-span 0 1s)
(def q (* 4 (/ t 1s)))
(body cube (shape (box 0.4 0.4 0.4)))
(assembly root
 (instance a cube (at) (slide x q))
 (instance b cube (at (move 1 0 0)) (slide x (- (+ 9007199254740992 q) 9007199254740992))))
"#,
    );
    let p = row(s.ink(["interfere", &path]));
    assert!(verdict(&p) == "holds", "{}", pretty(&p));
    let path = s.model(
        "envelope-float.ink",
        r#"(import "std")
(t-span 0 1s)
(def q (* 4 (/ t 1s)))
(def d (- (- (+ 9007199254740992 q) 9007199254740992) q))
(body rotor (shape (cylinder-z 2 2)))
(body cube (shape (box 0.4 0.4 0.4)))
(assembly root
 (instance a rotor (at) (turn z q))
 (instance b cube (at (move 2.8 0 0)) (slide x d)))
"#,
    );
    let d = s.ink(["interfere", &path]).ok();
    assert!(rows(&d).is_empty() && d["pairs_apart_by_bounding_boxes"] == 1 && d["overlapping_pairs"] == 0, "{}", pretty(&d));
    let az = s.model(
        "affine-zero.ink",
        r#"(import "std")
(t-span 0.996s 1.004s)
(def a (* 2 (/ t 1s)))
(def b (* (- (+ (* 0.1 (/ t 1s)) (* 0.2 (/ t 1s))) (* 0.30000000000000004 (/ t 1s))) 3.6e16))
(body cube (shape (box 0.4 0.4 0.4)))
(assembly root
 (instance a cube (at) (slide x a))
 (instance b cube (at (move 3 0 0)) (slide x b)))
"#,
    );
    let d = s.ink(["interfere", &az]).err();
    assert!(d["error"]["message"].as_str().is_some_and(|m| m.contains("outside ink's range")), "{}", pretty(&d));
}

#[test]
fn a_pair_far_out_whose_world_placements_round_together_is_checked_in_the_world() {
    let s = Scratch::new("motion-far");
    let far = s.model(
        "shared-frame-far.ink",
        r#"(import "std")
(t-span 0 0.001s)
(body cube (shape (box 0.4 0.4 0.4)))
(assembly (pair (q 0))
 (instance a cube (at) (turn z q))
 (instance b cube (at (move 1 0 0)) (turn z (* 2 q))))
(assembly root (instance p (pair (* 360 (/ t 1s))) (at (move 9007199254740992 0 0))))
"#,
    );
    let d = s.ink(["interfere", &far]).err();
    assert!(d["error"]["message"].as_str().is_some_and(|m| m.contains("a coordinate 9")), "{}", pretty(&d));
}

#[test]
fn a_folds_seam_is_not_proven_away() {
    let s = Scratch::new("motion-seam");
    for (name, r, off) in [("seam-12", 12.0, "1e-10"), ("seam-100", 100.0, "2.4e-10")] {
        let path = s.model(
            &format!("{name}.ink"),
            &format!(
                r#"(import "std")
(def p (+ (/ pi 2) {off}))
(def a (atan2 y x))
(def f (mod a p))
(def gate (max (- 5e-11 f) (- f 1.5e-10)))
(body rotor (shape (max (cylinder-z {r} 4) (select gate 1 -1))))
(body post (shape (sphere 0.2)))
(t-span 0 1s)
(assembly root (instance r rotor (at) (turn z (* 720deg/s t))) (instance p post (at (move {} 0 0))))
"#,
                -0.7 * r
            ),
        );
        let p = row(s.ink(["interfere", &path]));
        assert!(verdict(&p) == "fails", "{name}: {}", pretty(&p));
    }
    let spokes = s.model(
        "split-spokes.ink",
        r#"(import "std")
(def p (+ (/ pi 2) 1e-10))
(def a (atan2 y x))
(def f (mod a p))
(def gate (max (- 5e-11 f) (- f 1.5e-10)))
(def spoke (- (min f (- p f)) 0.02))
(body rotor (shape (min (cylinder-z 2 4) (max (cylinder-z 12 4) spoke (select gate 1 -1)))))
(body post (shape (box 0.4 0.4 0.4)))
(t-span 0 1s)
(assembly root (instance r rotor (at) (turn z (* 720deg/s t))) (instance p post (at (move 7 0 0))))
"#,
    );
    let p = row(s.ink(["interfere", &spokes]));
    assert!(verdict(&p) != "holds", "{}", pretty(&p));
}

#[test]
#[ignore = "slow: owed for a change to gears, drives or measured motion claims"]
fn geared_drives_rotor_holds_against_its_wheel() {
    let d = Ink::new(["interfere", &fixture("geared-drive.ink")]).ok();
    let rotors: Vec<&Value> = rows(&d)
        .iter()
        .filter(|r| {
            let (a, b) = (r["pair"][0].as_str().unwrap(), r["pair"][1].as_str().unwrap());
            a.ends_with("m/rotor") && b == a.replace("m/rotor", "w")
        })
        .collect();
    assert!(rotors.len() == 1 && rotors.iter().all(|r| verdict(r).starts_with("holds")), "{}", pretty(&d));
}

#[test]
fn a_value_meeting_its_bound_at_every_moment_is_not_failed_and_ends_in_few_steps() {
    let s = Scratch::new("motion-pyth");
    let py = s.model("pyth.ink", "(require one (value (+ (square (cos (* 1rad/s t))) (square (sin (* 1rad/s t)))) <= 1))\n");
    let a = row(s.ink(["require", &py, "--t-span", "0:1"]));
    assert!(matches!(verdict(&a).as_str(), "unknown" | "holds" | "holds estimate") && a["motion"]["steps"].as_u64().unwrap() < 1000, "{}", pretty(&a));
}

#[test]
fn a_lever_turned_by_t_to_short_of_its_stop_holds_over_the_span() {
    let s = Scratch::new("limits-cover");
    let m = s.model(
        "lever.ink",
        "(import \"std\")\n(t-span 0 44s)\n(def arm (subtract (min (move (box 100 8 6) 50 0 0) (cylinder-z 6 6)) (cylinder-z 2.7 10)))\n\
(body arm (shape arm))\n(body stop (shape (rotate-z (move (box 10 10 10) 90 9 0) 45)))\n\
(assembly root (instance stop stop) (instance arm arm (at) (turn z (* 1deg/s t)) (limits 0 45 (accuracy 0.00001))))\n\
(require clear (disjoint (shape-of root/arm) (shape-of root/stop)) (accuracy 0.01))\n",
    );
    let d = s.ink(["require", &m, "--name", "clear"]).ok();
    let o = &d["requirements"][0]["motion"];
    assert!(verdict(&d["requirements"][0]) == "holds" && o["span"] == serde_json::json!([0.0, 44.0]) && o["how"] == "t ranged", "{}", pretty(o));
}

#[test]
fn a_witness_in_a_frame_far_out_is_no_failure_where_the_world_does_not_show_it() {
    let s = Scratch::new("motion-far-frame");
    let mo = s.model(
        "far.ink",
        r#"(import "std")
(t-span 0 1s)
(body a (shape (move (sphere 0.25) 1 0 0)))
(body b (shape (move (sphere 0.25) 1.1 0 0)))
(assembly root
 (instance a a (at (move (+ 1e16 (* 0.001 (/ t 1s))) 0 0)))
 (instance b b (at (move (+ 1e16 (* 0.001 (/ t 1s))) 0 0))))
(require apart (disjoint (shape-of root/a) (shape-of root/b)))
"#,
    );
    let a = row(s.ink(["require", &mo]));
    assert!(verdict(&a) != "fails", "{}", pretty(&a));
    let mo = s.model(
        "far-clearance.ink",
        r#"(import "std")
(t-span 0 1s)
(body a (shape (sphere 0.25)))
(body b (shape (move (sphere 0.25) 0.1 0 0)))
(assembly root
 (instance a a (at (move (+ 1e16 (* 0.001 (/ t 1s)) 1) 0 0)))
 (instance b b (at (move (+ 1e16 (* 0.001 (/ t 1s)) 1) 0 0))))
(require clear (clearance (shape-of root/a) (shape-of root/b) 0.5))
"#,
    );
    let a = row(s.ink(["require", &mo]));
    assert!(verdict(&a) != "fails", "{}", pretty(&a));
}

#[test]
fn a_lever_turning_into_a_post_fails_at_its_moment() {
    let s = Scratch::new("joint-clash");
    let m = s.model(
        "lever.ink",
        "(import \"std\")\n(t-span 0 1s)\n(body lever (shape (move (box 60 12 5) 24 0 0)))\n(body post (shape (move (cylinder-z 3 10) 20 34.641 0)))\n\
         (assembly root (instance p post) (instance l lever (at) (turn z (* 90deg/s t)) (limits 0 95)))\n(require misses (disjoint (shape-of root/l) (shape-of root/p)))\n",
    );
    let d = ink(["require", &m, "--name", "misses"]);
    let a = &d["requirements"][0];
    assert!(verdict(a) == "fails" && (0.4..0.6).contains(&num(&a["t"])), "{}", pretty(a));
}

#[test]
fn a_pin_turning_in_a_toleranced_bore_is_proven_over_the_motion() {
    let s = Scratch::new("motion-toleranced-bore");
    let m = s.model(
        "bore.ink",
        r#"(import "std")
(param bore-d 8.4 (tol 0 0.036))
(param pin-d 7.969 (tol -0.018 0.018))
(t-span 0 1s)
(body bracket (shape (subtract (box 6 20 20) (cylinder-x (/ bore-d 2) 30))))
(body pin (shape (cylinder-z (/ pin-d 2) 10)))
(assembly root (instance b bracket) (instance p pin (at (rot-y 90)) (turn z (* 180deg/s t))))
(require runs-free (clearance (shape-of root/p) (shape-of root/b) 0.15))
"#,
    );
    let a = row(s.ink(["require", &m]));
    assert!(verdict(&a) == "holds" && a["motion"]["how"] == "t ranged" && has(&a["param_spans"], "bore-d"), "{}", pretty(&a));
}

#[test]
fn a_claim_measured_over_a_motion_says_what_would_decide_it() {
    let s = Scratch::new("motion-measured-hint");
    let m = s.model(
        "belt.ink",
        r#"(import "std")
(t-span 0 10s)
(body belt (shape (box (+ 100 (sin (* 1rad/s t))) 6 1.4)))
(body plate (shape (move (box 50 50 4) 0 0 -2.7)))
(require on (touches (shape-of belt) (shape-of plate)))
"#,
    );
    let a = row(s.ink(["require", &m]));
    let hint = a["hint"].as_str().unwrap_or("");
    assert!(
        verdict(&a) == "unknown"
            && a["motion"]["how"] == "measured"
            && has(&a["motion"]["t_ranged"], "param_spans")
            && hint.contains("not settled between the moments read")
            && hint.contains("at one moment says nothing")
            && hint.contains("claim what can hold at every moment")
            && !hint.contains("ranged params"),
        "{}",
        pretty(&a)
    );
}

#[test]
fn parts_riding_a_scaling_link_are_not_asked_once() {
    let s = Scratch::new("motion-riding-scale");
    let model = |a: &str, b: &str, axis: &str, claim: &str| {
        format!(
            "(import \"std\")\n(t-span 0 1s)\n(body a (shape {a}))\n(body b (shape {b}))\n(assembly pair (instance a a) (instance b b))\n\
             (assembly root (instance pair pair (at (rot 0 0 {axis} (* 180 (/ t 1s))))))\n(require gap {claim})\n"
        )
    };
    let models = [
        model("(move (sphere 1) -1.5 0 0)", "(move (sphere 1) 1.5 0 0)", "2.6e-162", "(clearance (shape-of root/pair/a) (shape-of root/pair/b) .95)"),
        model("(move (sphere 1) -.96 0 0)", "(move (sphere 1) .96 0 0)", "1.6e-162", "(disjoint (shape-of root/pair/a) (shape-of root/pair/b))"),
        model("(sphere 1)", "(move (sphere 1) 1000000000004 0 0)", "1.0000150000000001e-156", "(clearance (shape-of root/pair/a) (shape-of root/pair/b) 1000000000001.5)"),
    ];
    for (k, text) in models.iter().enumerate() {
        let a = row(s.ink(["require", &s.model(&format!("riding-{k}.ink"), text)]));
        assert!(verdict(&a) != "holds", "{text}\n{}", pretty(&a));
    }
}

#[test]
fn a_pair_over_its_joint_is_framed_only_by_a_rotation() {
    let s = Scratch::new("motion-joint-scaled");
    let mo = s.model(
        "scaled.ink",
        r#"(import "std")
(t-span 0 1s)
(body a (shape (move (sphere 1) 1.95 0 0)))
(body b (shape (sphere 1)))
(assembly root
 (instance a a (at (axes (origin 0 0 0) (x 2.6e-162 0 0) (z 0 0 1)) (move (* 10 (/ t 1s)) 0 0)))
 (instance b b (at (move (* 10.01 (/ t 1s)) 0 0))))
(require apart (disjoint (shape-of root/a) (shape-of root/b)))
"#,
    );
    let a = row(s.ink(["require", &mo]));
    assert!(verdict(&a) != "holds", "{}", pretty(&a));
}

#[test]
fn a_target_path_does_not_change_an_interference_answer() {
    let s = Scratch::new("motion-target-prefix");
    let mo = s.model(
        "prefix.ink",
        r#"(import "std")
(t-span 0 1s)
(body a (shape (sphere 1)))
(body b (shape (move (sphere 1) 1.82 0 0)))
(assembly pair
 (instance a a (at (move (* 10 (/ t 1s)) 0 0)))
 (instance b b (at (move (* 10.01 (/ t 1s)) 0 0))))
(assembly root
 (instance pair pair (at (axes (origin 0 0 0) (x 1.6e-162 0 0) (z 0 0 1)))))
"#,
    );
    let refused = |target: &str| s.ink(["interfere", &mo, "--target", target]).err()["error"]["message"].clone();
    let (inner, outer) = (refused("root/pair"), refused("root"));
    assert!(inner == outer && inner.as_str().is_some_and(|m| m.contains("1.6e-162")), "{inner} / {outer}");
}

#[test]
#[ignore = "slow: owed for a change to how a turn's unchanged parts are placed (motion frames)"]
fn a_turn_shared_by_part_of_a_shape_moves_only_that_part() {
    let s = Scratch::new("motion-pivot-shared");
    let model = |claim: &str| {
        format!(
            r#"(import "std")
(t-span 0 1s)
(def pulse (* 0.005 (square (sin (deg->rad (* 172800 (/ t 1s)))))))
(body anchor (shape (min (tag ball (sphere 2)) (tag axial (+ z 7)))))
(body pin (shape (sphere 1.5)))
(body axial (shape (+ z 7)))
(assembly root
 (instance a anchor (at (move (* 10 (/ t 1s)) 0 0)))
 (instance b pin (at (rot-z (* 5 (/ t 1s))) (move (* 10 (/ t 1s)) 0 pulse)))
 (instance c axial (at (rot-z (* 5 (/ t 1s))) (move (* 10 (/ t 1s)) 0 pulse))))
(def region (max (shape-of root/a ball) (- 1 (* 1000 (- (shape-of root/a axial) (shape-of root/c))))))
(require hit {claim})
"#
        )
    };
    for (k, claim) in ["(clearance region (shape-of root/b) 0.05)", "(disjoint region (shape-of root/b))", "(subset region (neg (shape-of root/b)))"].iter().enumerate() {
        let a = row(s.ink(["require", &s.model(&format!("shared-{k}.ink"), &model(claim))]));
        assert!(verdict(&a) != "holds", "{claim}: {}", pretty(&a));
    }
}

#[test]
fn a_turn_about_a_round_part_is_dropped_only_where_proven_a_rotation() {
    let s = Scratch::new("motion-pivot-scaled");
    let mo = s.model(
        "scaled.ink",
        r#"(import "std")
(t-span 0 1s)
(def pulse (square (sin (deg->rad (* 172800 (/ t 1s))))))
(body probe (shape (move (sphere 0.1) 1.15 0 0)))
(body pin (shape (cylinder-z 1 2)))
(assembly root
 (instance a probe (at (move (* 10 (/ t 1s)) 0 0)))
 (instance b pin (at (axes (origin 0 0 0) (x 1.8e-162 0 0) (z 0 0 1)) (rot-z (* 5 (/ t 1s))) (move (* 10 (/ t 1s)) 0 0))))
(def active (max (shape-of root/a) (- 0.5 pulse)))
(require hit (clearance active (shape-of root/b) 0.01))
"#,
    );
    let a = row(s.ink(["require", &mo]));
    assert!(verdict(&a) != "holds", "{}", pretty(&a));
}

#[test]
fn a_pair_placed_a_hair_from_a_rotation_is_not_proven_apart_by_its_partners_lever() {
    let s = Scratch::new("motion-partner-lever");
    let model = |a_axes: &str, b_local: &str, b_at: &str| {
        format!(
            "(import \"std\")\n(t-span 0 1s)\n(body a (shape (sphere 1)))\n(body b (shape (move (sphere 1) {b_local})))\n(assembly root\n (instance a a (at (axes (origin 0 0 0) {a_axes}) (move (* 100000 (/ t 1s)) 0 0)))\n (instance b b (at (move {b_at}))))\n(require apart (disjoint (shape-of root/a) (shape-of root/b)))\n"
        )
    };
    let models = [
        model("(x 2.2227587517078364e-162 0 0) (z 0 0 1)", "-999999998.5 0 0", "(+ 1000000000 (* 100000.01 (/ t 1s))) 0 0"),
        model("(x 2.2227609722438268e-162 0 0) (z 0 0 1)", "-999998.5 0 0", "(+ 1000000 (* 100000.01 (/ t 1s))) 0 0"),
        model("(x 2.2227609722438268e-162 0 0) (z 0 0 2.2227598608644524e-162)", "-999998.5 0 0", "(+ 1000000 (* 100000.01 (/ t 1s))) 0 0"),
        model("(x 1 0 1) (z 0 0 2.2227609722438268e-162)", "0 0 -999998.5", "(* 100000.01 (/ t 1s)) 0 1000000"),
    ];
    for (k, text) in models.iter().enumerate() {
        let a = row(s.ink(["require", &s.model(&format!("lever-{k}.ink"), text)]));
        assert!(verdict(&a) != "holds", "{text}\n{}", pretty(&a));
    }
}

#[test]
fn a_value_on_its_bound_at_a_moment_holds_as_an_estimate() {
    let s = Scratch::new("motion-on-bound");
    let m = s.model("on-bound.ink", "(t-span 0.5s 1s)\n(require on-bound (value (- (+ 1e16 (/ t 1s)) (+ 1e16 (max (/ t 1s) 0))) >= 0))\n");
    let a = row(s.ink(["require", &m]));
    assert!(verdict(&a) == "holds estimate", "{}", pretty(&a));
}

#[test]
fn a_placement_no_isometry_is_not_swept_forward() {
    let s = Scratch::new("motion-swept-nonrigid");
    let m = s.model(
        "swept.ink",
        r#"(import "std")
(t-span 0 1s)
(body a (shape (move (sphere 1) 100 0 0)))
(body b (shape (move (sphere 1) 123.5 0 0)))
(assembly root
 (instance a a (at (axes (origin 0 0 0) (x 1.8e-162 0 0) (z 0 0 1)) (move (* 0.1 (/ t 1s)) 0 0)))
 (instance b b))
(require apart (disjoint (shape-of root/a) (shape-of root/b)))
"#,
    );
    let d = s.ink(["interfere", &m, "--target", "root"]).err();
    assert!(d["error"]["message"].as_str().is_some_and(|e| e.contains("1.8e-162")), "{}", pretty(&d));
    assert!(verdict(&row(s.ink(["require", &m]))) == "unknown");
}

#[test]
#[ignore = "slow: owed for a change to which moving parts are asked once (isometries over the span)"]
fn parts_riding_a_translation_infinite_at_a_moment_are_not_asked_once() {
    let s = Scratch::new("motion-nonfinite-riding");
    let pair = |claim: &str, b: &str, at: &str| {
        format!(
            "(import \"std\")\n(t-span 0 1s)\n(body ball (shape (sphere 1)))\n(assembly pair (instance a ball) (instance b ball (at (move {b} 0 0))))\n(assembly root (instance pair pair (at (move {at} 0 0))))\n(require it ({claim} (shape-of root/pair/a) (shape-of root/pair/b)))\n"
        )
    };
    let roots = "(import \"std\")\n(t-span 0 1s)\n(body ball (shape (sphere 1)))\n(assembly root (instance a ball (at (move (ln (square (- (/ t 1s) 0.5))) 0 0))) (instance b ball (at (move (+ 1 (ln (square (- (/ t 1s) 0.5)))) 0 0))))\n(require it (overlaps (shape-of root/a) (shape-of root/b)))\n";
    for (k, text) in [
        pair("overlaps", "1", "(ln (square (- (/ t 1s) 0.5)))"),
        pair("touches", "2", "(ln (square (- (/ t 1s) 0.5)))"),
        pair("touches", "2", "(ln (- 1 (/ t 1s)))"),
        roots.to_string(),
    ]
    .iter()
    .enumerate()
    {
        let a = row(s.ink(["require", &s.model(&format!("nonfinite-{k}.ink"), text)]));
        assert!(verdict(&a) != "holds" && a["motion"]["how"] != "asked once", "{text}\n{}", pretty(&a));
    }
}

#[test]
fn an_imported_claim_is_checked_over_the_span_of_the_file_it_is_written_in() {
    let s = Scratch::new("motion-import-span");
    let ball = "(import \"std\")\n(t-span 0 1s)\n(body ball (shape (sphere 1)))\n(assembly root (instance b ball (at) (slide x (* 10mm/s t))))\n\
        (require inside (subset (shape-of root/b) (box 4 4 4)))\n(require still (subset (sphere 1) (box 4 4 4)))\n\
        (require in-run (subset (shape-of root/b) (move (box 30 4 4) 5 0 0)))\n";
    s.model("ball.ink", ball);
    s.model(
        "cube.ink",
        "(import \"std\")\n(t-span 0 0.1s)\n(body cube (shape (box 1 1 1)))\n(assembly cubes (instance c cube (at) (slide y (* 10mm/s t))))\n\
        (require cube-in (subset (shape-of cubes/c) (box 4 4 4)))\n",
    );
    s.model(
        "loose.ink",
        "(import \"std\")\n(body pin (shape (sphere 1)))\n(assembly pins (instance p pin (at) (slide z (* 10mm/s t))))\n\
        (require pin-in (subset (shape-of pins/p) (box 4 4 4)))\n",
    );
    let row_of = |d: &Value, n: &str| rows(d).iter().find(|r| r["name"] == n).cloned().unwrap_or_else(|| panic!("no {n}:\n{}", pretty(d)));
    let fails_past_0 = |r: &Value, span: [f64; 2]| verdict(r) == "fails" && num(&r["t"]) > 0.1 && nums(&r["motion"]["span"]) == span;
    for (name, text) in [("plain.ink", "(import \"ball.ink\")"), ("ns.ink", "(import \"ball.ink\" as m)")] {
        let w = s.model(name, &format!("(import \"std\")\n{text}\n"));
        let d = s.ink(["require", &w, "--imports"]).ok();
        let p = if name == "ns.ink" { "m." } else { "" };
        let (inside, still) = (row_of(&d, &format!("{p}inside")), row_of(&d, &format!("{p}still")));
        assert!(fails_past_0(&inside, [0.0, 1.0]) && d["all_yes"] == false, "{name}: {}", pretty(&d));
        assert!(verdict(&still) == "holds" && !has(&still, "motion") && !note(&still).contains("t = 0 only"), "{name}: {}", pretty(&still));
        let run = row_of(&d, &format!("{p}in-run"));
        assert!(verdict(&run) == "holds" && nums(&run["motion"]["span"]) == [0.0, 1.0] && run["motion"]["how"] == "t ranged", "{name}: {}", pretty(&run));
        let c = s.ink(["check", &w]).ok();
        let spans: Vec<(&String, Vec<f64>)> = c["import_t_spans"].as_object().into_iter().flatten().map(|(f, s)| (f, nums(s))).collect();
        assert!(c["t_span"].is_null() && spans.len() == 1 && spans[0].0.ends_with("ball.ink") && spans[0].1 == [0.0, 1.0], "{}", pretty(&c));
    }
    let w = s.model(
        "both.ink",
        "(import \"std\")\n(import \"ball.ink\")\n(import \"cube.ink\")\n(import \"loose.ink\")\n(t-span 0 0.05s)\n\
        (require mine (subset (shape-of root/b) (box 4 4 4)))\n",
    );
    let d = s.ink(["require", &w, "--imports"]).ok();
    assert!(fails_past_0(&row_of(&d, "inside"), [0.0, 1.0]), "{}", pretty(&d));
    let cube = row_of(&d, "cube-in");
    assert!(verdict(&cube) == "holds" && nums(&cube["motion"]["span"]) == [0.0, 0.1], "{}", pretty(&cube));
    for n in ["pin-in", "mine"] {
        let r = row_of(&d, n);
        assert!(verdict(&r) == "holds" && nums(&r["motion"]["span"]) == [0.0, 0.05], "{n}: {}", pretty(&r));
    }
    let d = s.ink(["require", &w, "--imports", "--t-span", "0:0.05"]).ok();
    assert!(rows(&d).iter().all(|r| verdict(r) == "holds"), "{}", pretty(&d));
    let w = s.model("still.ink", "(import \"std\")\n(import \"loose.ink\")\n");
    let d = s.ink(["require", &w, "--imports"]).ok();
    let pin = row_of(&d, "pin-in");
    let top = d["note"].as_str().unwrap_or("");
    assert!(verdict(&pin) == "holds" && !has(&pin, "motion") && pin["one_moment"] == 0.0 && top.contains("claim pin-in at t = 0"), "{}", pretty(&d));
    let warned_by = |file: &str, what: &str, load: bool| {
        let c = s.ink(["check", file].into_iter().chain(load.then_some("--load"))).ok();
        c["warnings"].as_array().is_some_and(|w| w.iter().any(|w| w.as_str().is_some_and(|w| w.starts_with("the file reads t but states no t-span") && w.contains(what))))
    };
    let warned = |file: &str, what: &str| warned_by(file, what, false);
    assert!(warned(&w, "claim pin-in") && warned(&s.path("loose.ink"), "claim pin-in"), "an importer asks its import's claim at one moment too");
    let pinned = s.model(
        "pinned.ink",
        "(import \"std\")\n(body pin (shape (sphere 1)))\n(body post (shape (move (sphere 1) 10 0 0)))\n\
        (assembly pins (instance p pin (at) (slide z (* 10mm/s t))) (instance q post))\n",
    );
    let i = s.ink(["interfere", &pinned, "--target", "pins"]).ok();
    assert!(i["note"].as_str().is_some_and(|n| n.contains("instance pins/p at t = 0")), "{}", pretty(&i));
    assert!(warned(&pinned, "instance pins/p"), "an assembly interfere would ask at one moment, as it names it");
    s.model("spanned.ink", "(t-span 2s 3s)\n(require covered (value t >= 0s))\n");
    let mixed = s.model("mixed.ink", "(require first (value t < 1s))\n(import \"spanned.ink\")\n");
    let d = s.ink(["require", &mixed, "--imports"]).ok();
    let top = d["note"].as_str().unwrap_or("");
    assert!(
        row_of(&d, "first")["one_moment"] == 0.0 && !has(&row_of(&d, "covered"), "one_moment") && top.contains("claim first at t = 0") && !top.contains("covered"),
        "{}",
        pretty(&d)
    );
    let bound = s.model("bound.ink", "(def q t)\n(require bound-only (value q >= 0))\n");
    let d = s.ink(["require", &bound, "--imports"]).ok();
    assert!(row_of(&d, "bound-only")["one_moment"] == 0.0 && d["note"].as_str().is_some_and(|n| n.contains("claim bound-only")), "{}", pretty(&d));
    assert!(warned(&bound, "claim bound-only"), "a claim reading t");
    let zone = s.model(
        "zone.ink",
        "(import \"std\")\n(body ball (shape (sphere 1)))\n(assembly root (instance a ball) (instance b ball (at (move 1 0 0)))\n\
        (contact a b (move (sphere 10) (* 100 (/ t 1s)) 0 0)))\n",
    );
    let i = s.ink(["interfere", &zone]).ok();
    assert!(rows(&i)[0]["one_moment"] == 0.0 && i["note"].as_str().is_some_and(|n| n.contains("pair root/a & root/b at t = 0")), "{}", pretty(&i));
    assert!(warned(&zone, "pair root/a & root/b"), "a zone reading t");
    let apart = s.model(
        "unused-zone.ink",
        "(import \"std\")\n(body ball (shape (sphere 1)))\n(assembly root (instance a ball) (instance b ball (at (move 10 0 0)))\n\
        (contact a b (move (sphere 10) (* 100 (/ t 1s)) 0 0)))\n",
    );
    let i = s.ink(["interfere", &apart]).ok();
    assert!(i["pairs_apart_by_bounding_boxes"] == 1 && i.get("note").is_none() && !warned(&apart, ""), "{}", pretty(&i));
    for (name, x, what) in [("bodies.ink", 10, "instance a"), ("bodies-near.ink", 1, "pair a & b")] {
        let f = s.model(name, &format!("(import \"std\")\n(body a (shape (move (sphere 1) (* 10 (/ t 1s)) 0 0)))\n(body b (shape (move (sphere 1) {x} 0 0)))\n"));
        let i = s.ink(["interfere", &f]).ok();
        assert!(i["note"].as_str().is_some_and(|n| n.contains(&format!("{what} at t = 0"))) && warned(&f, what), "{name}: {}", pretty(&i));
    }
    let wrap = s.model("bodies-wrap.ink", "(import \"bodies-near.ink\" as m)\n");
    assert!(warned(&wrap, "pair m.a & m.b"), "an importer's default target");
    let near = s.path("bodies-near.ink");
    assert!(!warned_by(&near, "", true) && warned_by(&bound, "claim bound-only", true), "--load runs no planner");
    let many = s.model("many.ink", &(0..12).map(|k| format!("(require c{k} (value t >= {k}s))\n")).collect::<String>());
    let c = s.ink(["check", &many, "--load"]).ok();
    let w = c["warnings"].to_string();
    assert!(w.contains("claim c0, claim c1, claim c2 and 9 more") && !w.contains("claim c3"), "{w}");
    let sole = s.model("sole.ink", "(import \"std\")\n(body ball (shape (sphere 1)))\n(assembly root (instance b ball (at) (slide x (* 10mm/s t))))\n");
    assert!(!warned(&sole, ""), "one instance: interfere refuses, assert has no claim");
    let d = s.ink(["require", &bound, "--t", "0.5"]).ok();
    assert!(d.get("note").is_none() && !has(&row_of(&d, "bound-only"), "one_moment"), "a moment asked is the question: {}", pretty(&d));
    s.model(
        "wall.ink",
        "(import \"std\")\n(t-span 0 1s)\n(body ball (shape (sphere 1)))\n(body wall (shape (move (box 1 10 10) 5 0 0)))\n\
        (assembly root (instance w wall) (instance b ball (at) (slide x (* 10mm/s t))))\n",
    );
    let d = s.ink(["interfere", &s.model("walled.ink", "(import \"std\")\n(import \"wall.ink\")\n")]).ok();
    assert!(d["overlapping_pairs"] == 1 && num(&rows(&d)[0]["t"]) > 0.0, "{}", pretty(&d));
}

pub const SPANNED_PART: &str = "(import \"std\")\n(t-span 0 1s)\n(body ball (shape (sphere 5)))\n\
    (assembly moving (instance a ball) (instance b ball (at (move (* 8 (- 1 (/ t 1s))) (* 8 (- 1 (/ t 1s))) 0))))\n";
pub const SPANNED_PATH: &str = "(import \"spanned-part.ink\" as m)\n\
    (assembly outer (instance inner m.moving (at (rot-z 30) (move 50 0 0))))\n\
    (assembly root (instance carried m.moving) (instance outer outer (at (rot-x 40) (move 0 100 0))))\n";
const DRIVE: &str = "(import \"std\")\n(t-span 0 1s)\n(body ball (shape (sphere 1)) (frame seat (at)))\n(def offset (* 10 (/ t 1s)))\n\
    (def where (at (move offset 0 0)))\n(assembly driver (instance b ball where))\n";
const DRIVE_ARG: &str = "(import \"std\")\n(t-span 0 1s)\n(body ball (shape (sphere 1)))\n(assembly (driver (d 0)) (instance b ball (at (move d 0 0))))\n";
const STATIC_PAIR: &str = "(import \"std\")\n(body block (shape (box 10 10 10)))\n(assembly pair (instance a block) (instance b block (at (move 7 0 0))))\n";
const CONTACT_PARENT: &str = "(import \"static-pair.ink\" as child)\n(import \"std\")\n(t-span 0 1s)\n\
    (assembly parent (instance carried child.pair (at (rot-z 23) (move 100 200 0)))\n\
    \x20 (contact carried/a carried/b (move (box 40 40 40) (* 100 (/ t 1s)) 0 0)))\n";
const SHORT_DRIVE: &str = "(import \"std\")\n(t-span 0 0.1s)\n(body ball (shape (sphere 1)))\n(assembly moving (instance b ball (at (move (* 10 (/ t 1s)) 0 0))))\n";
const LOOSE_PAIR: &str = "(import \"short-drive.ink\" as d)\n(import \"std\")\n(body wall (shape (move (box 2 4 4) 5 0 0)))\n\
    (assembly pair (instance c d.moving) (instance w wall))\n";

macro_rules! counter_zone {
    () => {
        "(import \"std\")\n(t-span 0 1s)\n(body block (shape (box 10 10 10)))\n(assembly pair (instance a block) (instance b block (at (move 7 0 0))))\n"
    };
}
macro_rules! counter_root {
    () => {
        "(assembly root (instance c pair (at (move (* 100 (/ t 1s)) 0 0))) (contact c/a c/b (move (box 40 40 40) (* -100 (/ t 1s)) 0 0)))\n"
    };
}
const COUNTER_ZONE: &str = counter_zone!();
const COUNTER_ROOT: &str = counter_root!();
const COUNTER: &[(&str, &str)] = &[("counter-zone.ink", concat!(counter_zone!(), counter_root!()))];
const COUNTER_IN_PARENT: &[(&str, &str)] = &[(
    "counter-turned.ink",
    concat!(
        counter_zone!(),
        "(assembly mover (instance c pair (at (move (* 100 (/ t 1s)) 0 0))) (contact c/a c/b (move (box 40 40 40) (* -100 (/ t 1s)) 0 0)))\n",
        "(assembly root (instance outer mover (at (rot-z 90) (rot-x 90) (move 100 200 300))))\n"
    ),
)];

pub struct Repro {
    pub name: &'static str,
    pub files: &'static [(&'static str, &'static str)],
    pub target: Option<&'static str>,
    pub fails: u64,
    pub guaranteed: bool,
}

const fn repro(name: &'static str, files: &'static [(&'static str, &'static str)], target: Option<&'static str>, fails: u64, guaranteed: bool) -> Repro {
    Repro { name, files, target, fails, guaranteed }
}

const HUNT: &[(&str, &str)] = &[("spanned-part.ink", SPANNED_PART), ("spanned-path.ink", "(import \"spanned-part.ink\" as m)\n(assembly root (instance carried m.moving))\n")];
const NESTED: &[(&str, &str)] = &[
    ("spanned-part.ink", SPANNED_PART),
    (
        "spanned-nested.ink",
        "(import \"std\")\n(import \"spanned-part.ink\" as m)\n(assembly holder (instance inner m.moving))\n(assembly root (instance outer holder (at (rot-z 37) (move 100 200 0))))\n",
    ),
];
const BOTH: &[(&str, &str)] = &[("spanned-part.ink", SPANNED_PART), ("both.ink", SPANNED_PATH)];
const WALL: &[(&str, &str)] = &[
    ("spanned-part.ink", SPANNED_PART),
    (
        "wall.ink",
        "(import \"std\")\n(import \"spanned-part.ink\" as m)\n(body wall (shape (move (box 1 1 1) 6 2 0)))\n(assembly root (instance carried m.moving) (instance w wall))\n",
    ),
];
const CONTACT: &[(&str, &str)] = &[
    ("static-pair.ink", STATIC_PAIR),
    ("contact-parent.ink", CONTACT_PARENT),
    ("contact-run.ink", "(import \"contact-parent.ink\" as m)\n(assembly root (instance c m.parent (at (rot-x 15) (move 0 0 50))))\n"),
];
const FALLBACK: &[(&str, &str)] = &[
    ("short-drive.ink", SHORT_DRIVE),
    ("loose-pair.ink", LOOSE_PAIR),
    ("fallback-span.ink", "(import \"loose-pair.ink\" as l)\n(t-span 0.9s 1s)\n(assembly root (instance c l.pair))\n"),
];
const BY_DEF: &[(&str, &str)] = &[
    ("drive.ink", DRIVE),
    (
        "by-def.ink",
        concat!("(import \"drive.ink\" as m)\n(import \"std\")\n(body wall (shape (move (box 2 4 4) 5 0 0)))\n", "(assembly root (instance b m.ball m.where) (instance w wall))\n"),
    ),
];
const BY_FRAME: &[(&str, &str)] = &[
    ("drive.ink", DRIVE),
    (
        "by-frame.ink",
        concat!(
            "(import \"drive.ink\" as m)\n(import \"std\")\n(body wall (shape (move (box 2 4 4) 5 0 0)))\n",
            "(assembly root (instance b m.ball (frame-of m.driver/b)) (instance w wall))\n"
        ),
    ),
];
const BY_BODY: &[(&str, &str)] = &[
    ("drive.ink", DRIVE),
    (
        "by-body.ink",
        concat!(
            "(import \"drive.ink\" as m)\n(import \"std\")\n(body wall (shape (move (box 2 4 4) 5 0 0)))\n",
            "(body copy (shape (shape-of m.driver/b)))\n(assembly root (instance b copy) (instance w wall))\n"
        ),
    ),
];
const BY_ASSEMBLY: &[(&str, &str)] = &[
    ("drive.ink", DRIVE),
    (
        "by-assembly.ink",
        concat!(
            "(import \"drive.ink\" as m)\n(import \"std\")\n(body wall (shape (move (box 2 4 4) 5 0 0)))\n",
            "(body copy (shape (shape-of m.driver)))\n(assembly root (instance b copy) (instance w wall))\n"
        ),
    ),
];
const FOLLOWER: &[(&str, &str)] = &[
    ("drive.ink", DRIVE),
    (
        "follower.ink",
        concat!(
            "(import \"drive.ink\" as m)\n(import \"std\")\n(body wall (shape (move (box 2 4 4) 5 0 0)))\n",
            "(assembly root (instance carried m.driver) (instance follower m.ball (frame-of carried/b)) (instance w wall)\n  (contact carried/b follower (box 10 10 10)))\n"
        ),
    ),
];
const BY_ARG: &[(&str, &str)] = &[
    ("drive-arg.ink", DRIVE_ARG),
    (
        "by-arg.ink",
        "(import \"drive-arg.ink\" as m)\n(import \"std\")\n(body wall (shape (move (box 2 4 4) 5 0 0)))\n(assembly root (instance c (m.driver (* 10 (/ t 1s)))) (instance w wall))\n",
    ),
];

pub const REPROS: &[Repro] = &[
    repro("placed import", HUNT, None, 1, true),
    repro("placed import by path", HUNT, Some("root/carried"), 1, true),
    repro("placed import by name", HUNT, Some("m.moving"), 1, true),
    repro("nested", NESTED, None, 1, true),
    repro("nested by path", NESTED, Some("root/outer/inner"), 1, true),
    repro("placed twice", BOTH, None, 2, true),
    repro("placed in a parent by path", BOTH, Some("root/outer/inner"), 1, true),
    repro("a wall apart at t = 0", WALL, None, 2, true),
    repro("a moving contact zone", CONTACT, None, 1, true),
    repro("a moving contact zone by name", CONTACT, Some("m.parent"), 1, true),
    repro("a moving contact zone by path", CONTACT, Some("root/c"), 1, true),
    repro("a moving contact zone below its parent", CONTACT, Some("root/c/carried"), 1, true),
    repro("a mover's span, in a file of another", FALLBACK, None, 1, true),
    repro("a moving def", BY_DEF, None, 1, true),
    repro("a moving frame", BY_FRAME, None, 1, true),
    repro("a moving body copied", BY_BODY, None, 1, true),
    repro("a moving assembly copied", BY_ASSEMBLY, None, 1, true),
    repro("a follower", FOLLOWER, None, 2, true),
    repro("a template's argument", BY_ARG, None, 1, true),
    repro("a zone still in the world, its pair riding a carriage", COUNTER, None, 1, true),
    repro("the same, by path", COUNTER, Some("root/c"), 1, true),
    repro("the same, in a turned parent", COUNTER_IN_PARENT, None, 1, true),
    repro("the same, the parent by path", COUNTER_IN_PARENT, Some("root/outer"), 1, true),
    repro("the same, the carriage by path", COUNTER_IN_PARENT, Some("root/outer/c"), 1, true),
];

impl Repro {
    pub fn write(&self, s: &Scratch) -> String {
        let mut run = String::new();
        for (n, t) in self.files {
            run = s.model(n, t);
        }
        run
    }
    pub fn args(&self, file: &str) -> Vec<String> {
        let mut a = vec!["interfere".to_string(), file.to_string()];
        if let Some(t) = self.target {
            a.extend(["--target".to_string(), t.to_string()]);
        }
        a
    }
    pub fn check(&self, d: &Value) -> Result<(), String> {
        let failing: Vec<&Value> = d["pairs"].as_array().into_iter().flatten().filter(|p| p["status"] == "fails").collect();
        let ok = d["overlapping_pairs"] == self.fails
            && failing.len() as u64 == self.fails
            && failing.iter().all(|p| num(&p["t"]) > 0.0 && nums(&p["motion"]["span"]) == [0.0, 1.0] && (p["accuracy"] == 0.05) == self.guaranteed);
        if ok { Ok(()) } else { Err(format!("{}: {}", self.name, pretty(d))) }
    }
}

#[test]
fn interfere_asks_a_pair_reading_t_over_every_span_the_model_states() {
    for (k, r) in REPROS.iter().enumerate() {
        let s = Scratch::new(&format!("motion-repro-{k}"));
        let d = s.ink(r.args(&r.write(&s))).ok();
        r.check(&d).unwrap_or_else(|e| panic!("{e}"));
    }
    let s = Scratch::new("motion-repro-asked");
    let wall = REPROS[7].write(&s);
    let d = s.ink(["interfere", &wall, "--t", "0"]).ok();
    assert!(d["overlapping_pairs"] == 0 && d["pairs_apart_by_bounding_boxes"] == 2, "{}", pretty(&d));
    let fallback = REPROS[12].write(&s);
    let d = s.ink(["interfere", &fallback, "--t-span", "0:0.1"]).ok();
    assert!(d["overlapping_pairs"] == 0, "{}", pretty(&d));
    s.model("far.ink", "(import \"std\")\n(t-span 0 1s)\n(body ball (shape (sphere 1)))\n(assembly far (instance b ball (at (move (* 2e9mm/s t) 0 0))))\n");
    let far = s
        .model("far-root.ink", "(import \"far.ink\" as m)\n(import \"std\")\n(body wall (shape (move (box 2 4 4) 5 0 0)))\n(assembly root (instance c m.far) (instance w wall))\n");
    let e = s.ink(["interfere", &far]).err();
    assert!(e["error"]["message"].as_str().unwrap_or("").contains("outside ink's range"), "{}", pretty(&e));
    for (k, target) in [(19, None), (20, Some("root/c")), (23, Some("root/outer/c"))] {
        let file = REPROS[k].write(&s);
        let mut args = vec!["interfere", file.as_str(), "--t-span", "0:1"];
        args.extend(target.map(|t| ["--target", t]).into_iter().flatten());
        REPROS[k].check(&s.ink(&args).ok()).unwrap_or_else(|e| panic!("--t-span 0:1: {e}"));
    }
    let claim =
        s.model("counter-claim.ink", &format!("{COUNTER_ZONE}{COUNTER_ROOT}(require uncovered (empty (max (shape-of root/c/a) (shape-of root/c/b) (neg (box 40 40 40)))))\n"));
    let c = row(s.ink(["require", &claim]));
    assert!(verdict(&c) == "fails" && num(&c["t"]) > 0.0, "{}", pretty(&c));
    REPROS[19].check(&s.ink(["interfere", &claim]).ok()).unwrap_or_else(|e| panic!("beside its claim: {e}"));
    let d = s.ink(["interfere", &s.model("ancestor-contact.ink", crate::assemblies::ANCESTOR_CONTACT)]).ok();
    assert!(d["overlapping_pairs"] == 0 && rows(&d).iter().all(|p| !has(p, "motion")), "{}", pretty(&d));
    s.model("loose-part.ink", &SPANNED_PART.replace("(t-span 0 1s)\n", ""));
    let d = s.ink(["interfere", &s.model("loose-path.ink", "(import \"loose-part.ink\" as m)\n(assembly root (instance carried m.moving))\n")]).ok();
    assert!(
        d["overlapping_pairs"] == 0
            && rows(&d).len() == 1
            && note(&rows(&d)[0]).is_empty()
            && rows(&d)[0]["one_moment"] == 0.0
            && note(&d).starts_with("answered at one moment only")
            && note(&d).contains("pair root/carried/")
            && note(&d).contains("at t = 0"),
        "{}",
        pretty(&d)
    );
    assert!(rows(&s.ink(["interfere", &REPROS[0].write(&s)]).ok()).len() == 1 && note(&s.ink(["interfere", &REPROS[0].write(&s)]).ok()).is_empty());
}

#[test]
fn rounding_a_period_cannot_move_the_witness_outside_the_motion() {
    let s = Scratch::new("rounded-period");
    let f = s.model("window.ink", "(t-span 4503599627370496s 4503599627370497s) (require lower (value (sin (deg->rad (* 480 (- (/ t 1s) 4503599627370496)))) >= -0.5))");
    let d = s.ink(["require", &f]).env("INK_NO_CACHE", "1").any();
    let c = &rows(&d)[0];
    assert_ne!(c["status"].as_str().unwrap(), "holds", "{}", pretty(c));
    assert!(c.get("t").is_none(), "{}", pretty(c));
    assert_eq!(c["motion"]["t_ranged"]["param_spans"]["t"], serde_json::json!([4503599627370496.0, 4503599627370497.0]));
}

#[test]
fn a_motion_repeats_only_over_its_real_period() {
    let s = Scratch::new("false-period");
    let f = s.model(
        "false-period.ink",
        "(param p 0.1)\n(def a (warp (sin (* (+ x 1) (/ t 1s))) p y z))\n(def b (sin (* 1.1 (/ t 1s))))\n(t-span 0 100000000000000000s)\n(require same (value (abs (- a b)) < 0.001))\n",
    );
    let d = s.ink(["require", &f]).env("INK_NO_CACHE", "1").any();
    let c = &rows(&d)[0];
    assert!(d["all_proven"] == false && !(verdict(c) == "holds" && has(c, "accuracy")), "{}", pretty(&d));
}

#[test]
fn a_select_of_a_tolerance_is_real_in_a_period() {
    let s = Scratch::new("select-period");
    let f = s.model(
        "selected.ink",
        "(param c -1)\n(param q 0 (tol -1 1))\n(def a (sin (* (+ 1 (select c 0.1 q)) (/ t 1s))))\n(def b (sin (* 1.1 (/ t 1s))))\n(t-span 0 100000000000000000s)\n(require same (value (abs (- a b)) < 0.001))\n",
    );
    let d = s.ink(["require", &f]).env("INK_NO_CACHE", "1").any();
    let c = &rows(&d)[0];
    assert!(d["all_proven"] == false && !(verdict(c) == "holds" && has(c, "accuracy")), "{}", pretty(&d));
}

#[test]
fn a_time_warp_moves_an_estimates_condition_with_its_value() {
    let s = Scratch::new("empirical-clock");
    let f = s.model(
        "clock.ink",
        r#"(def empirical (estimate-when (+ 1 (/ t 1s)) (< (/ t 1s) 1) "only before t=1"))
           (def nested (estimate-when (+ 4 (/ t 1s)) (> empirical 0) "needs a positive reading"))
           (require here (value nested > 0))
           (require later (value (warp nested x y z 2) > 0))
           (require earlier (value (warp empirical x y z .5) > 1))"#,
    );
    let d = s.ink(["require", &f]).any();
    let rows = d["requirements"].as_array().unwrap();
    let row = |name| rows.iter().find(|r| r["name"] == name).unwrap();
    assert_eq!(verdict(row("here")), "holds estimate");
    assert_eq!(row("later")["status"], "unknown");
    assert!(row("later")["unavailable"].as_str().unwrap().contains("only before t=1"));
    assert_eq!(verdict(row("earlier")), "holds estimate");
    assert_eq!(row("earlier")["value"], 1.5);
}

#[test]
fn an_estimates_condition_on_t_is_shown_over_the_tolerances_too() {
    let s = Scratch::new("estimate-moving-range");
    let f = s.model(
        "ranged.ink",
        r#"(t-span 0 1s)
(param q 1 (tol -.1 .1))
(require both (value (estimate-when 10 (> (+ q (/ t 1s)) 0) "needs positive input") > 0))
(require inner (value (estimate-when 10 (> (+ q (/ t 1s)) 0.895) "needs input above 0.895") > 0))
(require corner (value (estimate-when 10 (> (+ q (/ t 1s)) 0.905) "needs input above 0.905") > 0))"#,
    );
    let d = s.ink(["require", &f]).any();
    let answers = rows(&d);
    for r in &answers[..2] {
        assert!(verdict(r) == "holds estimate" && r["motion"]["how"] == "t ranged", "{}", pretty(r));
    }
    let corner = &answers[2];
    assert!(verdict(corner) == "unknown" && pretty(corner).contains("needs input above 0.905"), "{}", pretty(corner));
    let volume = |w: &str| {
        let f = s.model(
            "volume.ink",
            &format!(
                r#"(import "std") (t-span 0 1s) {w}
(def side (estimate-when 2 (> (+ 0.5 (/ t 1s)) 0) "needs positive"))
(body b (shape (box side side side)))
(assembly root (instance a b))
(require small (volume (shape-of root/a) < 100))"#
            ),
        );
        let d = s.ink(["require", &f]).any();
        let mut r = rows(&d)[0].clone();
        r.as_object_mut().unwrap().retain(|k, _| ["status", "hint", "unavailable", "motion"].contains(&k.as_str()));
        r
    };
    let plain = volume("");
    assert!(!pretty(&plain).contains("not solved again"), "{}", pretty(&plain));
    assert_eq!(volume("(param w 5 (tol -.1 .1))"), plain);
}

#[test]
fn a_marker_elsewhere_leaves_an_independent_derivative_bit_for_bit_unchanged() {
    let w = Scratch::new("unmarked-rate");
    let derivative = r#"(param a 1.23456789)
        (require rate (value (diff (* (sin a) (square a)) a) > 0))"#;
    let read = |name, prefix| {
        let f = w.model(name, &format!("{prefix}\n{derivative}"));
        let d = w.ink(["require", &f]).ok();
        let rate = &d["requirements"][0];
        assert_eq!(verdict(rate), "holds");
        rate["value"].as_f64().expect("numeric derivative").to_bits()
    };
    assert_eq!(read("plain.ink", ""), read("marked.ink", r#"(def unavailable (estimate-when t 0 "out"))"#));
}

#[test]
fn a_motion_over_t_says_its_units() {
    let s = Scratch::new("motion-units");
    let model = |joint: &str, drive: &str| {
        format!(
            "(import \"std\")\n(t-span 0 1s)\n(body bar (shape (move (box 20 100 10) 0 50 0)))\n\
             (assembly (arm (a 0)) (instance bar bar (at) ({joint} z a)))\n(assembly root (instance j (arm {drive})))\n"
        )
    };
    for (joint, drive, says, hint) in [
        ("turn", "(* 360 t)", "a turn's drive takes an angle (deg), and a is a time", "(* 360deg/s t)"),
        ("slide", "(* 5 t)", "a slide's drive takes a length (mm), and a is a time", "(* 360mm/s t)"),
        ("turn", "(* 40 (sin (* pi t)))", "'sin' takes an angle, and (* pi t) is a time", "(sin (* 180deg/s t))"),
        ("turn", "(* 2N t)", "a turn's drive takes an angle (deg), and a is g mm/s", "say each number's unit"),
    ] {
        let d = s.ink(["check", &s.model("bad.ink", &model(joint, drive)), "--load"]).err();
        let (m, h) = (d["error"]["message"].as_str().unwrap(), d["error"]["hint"].as_str().unwrap());
        assert!(m.starts_with(says) && h.contains(hint), "{drive}: {}", pretty(&d));
    }
    for (joint, drive) in [
        ("turn", "(* 360deg/s t)"),
        ("turn", "(* 60rpm t)"),
        ("turn", "(* 40deg (sin (* 180deg/s t)))"),
        ("turn", "(* 40 (sin (* 2rad/s t)))"),
        ("turn", "(* 90deg (/ t 0.5s))"),
        ("turn", "(trapezoid-position t 360deg/s2 180deg/s 90deg)"),
        ("turn", "45"),
        ("slide", "(* 5mm/s t)"),
        ("slide", "(* 10mm (* 2rad/s t))"),
        ("slide", "12"),
    ] {
        s.ink(["check", &s.model("good.ink", &model(joint, drive)), "--load"]).ok();
    }
}

#[test]
fn what_lies_between_the_moments_read_is_asked_too() {
    let s = Scratch::new("motion-between");
    let spike = s.model(
        "spike.ink",
        r#"(import "std")
(t-span 0 1s)
(body b (shape (box 1 1 1)))
(assembly root
  (instance a b (at) (slide x (* 4mm (max 0 (- 1 (* 1024 (abs (- (/ t 1s) 0.3681640625))))))))
  (instance stop b (at (move 4 0 0))))
(require clear (disjoint (shape-of root/a) (shape-of root/stop)))
"#,
    );
    let a = row(s.ink(["require", &spike]));
    assert!(verdict(&a) == "fails" && a["motion"]["how"] == "t ranged", "{}", pretty(&a));
    let p = row(s.ink(["interfere", &spike]));
    assert!(verdict(&p) == "fails" && (num(&p["t"]) - 0.368).abs() < 0.002 && p["motion"]["span"] == json!([0.0, 1.0]), "{}", pretty(&p));
    let guard = s.model(
        "guard.ink",
        r#"(import "std")
(t-span 0 1s)
(require gap (value (estimate-when 10 (> (abs (- (/ t 1s) .1234567)) .000001) "unsupported here") > 0))
(require whole (value (estimate-when (+ 10 (/ t 1s)) (> (+ 0.5 (/ t 1s)) 0) "needs positive") > 0))
"#,
    );
    let d = s.ink(["require", &guard]).ok();
    let (gap, whole) = (&rows(&d)[0], &rows(&d)[1]);
    let hint = gap["hint"].as_str().unwrap_or("");
    assert!(verdict(gap) == "unknown" && hint.contains("not settled between the moments read") && hint.contains("0.12345") && hint.contains("unsupported here"), "{}", pretty(gap));
    assert!(verdict(whole) == "holds estimate" && whole["motion"]["how"] == "t ranged", "{}", pretty(whole));
    assert!(d["all_yes"] == false, "{}", pretty(&d));
}

#[test]
fn an_overlap_over_a_motion_is_shown_by_a_point_that_stays_in_both() {
    let s = Scratch::new("motion-overlap-stays");
    let src = r#"(import "std")
(t-span 0 1s)
(body pin (shape (cylinder-z 2 10)))
(body hole (shape (min (cylinder-z 2.2 4) (move (box 3 1 4) 3 0 0))))
(assembly root (instance p pin) (instance h hole (at) MOTION))
(require engaged (overlaps (shape-of root/p) (shape-of root/h)))
"#;
    let turning = row(s.ink(["require", &s.model("turning.ink", &src.replace("MOTION", "(turn z (* 90deg/s t))"))]));
    assert!(verdict(&turning) == "holds" && turning["motion"]["how"] == "t ranged", "{}", pretty(&turning));
    let leaving = row(s.ink(["require", &s.model("leaving.ink", &src.replace("MOTION", "(slide x (* 20mm/s t))"))]));
    assert!(verdict(&leaving).starts_with("fails") && num(&leaving["t"]) >= 0.2, "{}", pretty(&leaving));
}

#[test]
fn shapes_carried_round_one_axis_repeat_in_the_frame_that_goes_round_with_them() {
    let s = Scratch::new("motion-carried-round");
    let src = r#"(import "std")
(t-span 0 SPAN)
(body wheel (shape WHEEL))
(def c (* 10deg/s t))
(assembly root
  (instance sun wheel (at) (turn z (* 30deg/s t)))
  (instance planet wheel (at (move 20 0 0) (rot-z c)) (turn z (* SPIN t))))
(require clear (disjoint (shape-of root/sun) (shape-of root/planet)))
"#;
    let lobed = "(min (cylinder-z 8 4) (max (repeat-polar (move (box 6 2 4) 8 0 0) 6) (cylinder-z 9.5 4)))";
    let a = row(s.ink(["require", &s.model("six.ink", &src.replace("SPAN", "36s").replace("WHEEL", lobed).replace("SPIN", "-20deg/s"))]));
    assert!(verdict(&a) == "holds" && a["motion"]["how"] == "t ranged" && num(&a["param_spans"]["t"][1]) < 3.01, "{}", pretty(&a));
    let one = "(min (cylinder-z 8 4) (move (box 6 2 4) 8 0 0))";
    let a = row(s.ink(["require", &s.model("one.ink", &src.replace("SPAN", "100s").replace("WHEEL", one).replace("SPIN", "-15deg/s"))]));
    assert!(verdict(&a) == "fails" && (num(&a["t"]) - 36.0).abs() < 1.0, "{}", pretty(&a));
    let window = &a["param_spans"]["t"];
    assert!((num(&window[1]) - num(&window[0]) - 72.0).abs() < 1e-6, "{}", pretty(&a));
    let a = row(s.ink(["require", &s.model("short.ink", &src.replace("SPAN", "30s").replace("WHEEL", one).replace("SPIN", "-15deg/s"))]));
    assert!(verdict(&a) == "holds", "{}", pretty(&a));
}

#[test]
#[ignore = "slow: owed for a change to belts, couplings or claims over a motion"]
fn a_belt_drive_of_real_parts_is_proven_at_both_wheels_and_its_jaw() {
    let s = Scratch::new("motion-belt-drive");
    let src = r#"(import "std")
(def gt2 (read-json "FIXTURE"))
(t-span 0 4s)
(def r (sync-pitch-r 2 20))
(def a (/ (* 88 (cos (* 90deg/s t))) r))
(fn turn (a) (* (/ 180 pi) a))
(def rim (extrude-z (gt-pulley-teeth-2d 20 2 0) -3.5 3.5))
(body wheel (shape (subtract rim (max (cylinder-z 2.5 10) (- x 2)))))
(body (belt (a 0)) (shape (sync-belt gt2 20 20 260 6 (neg (* a r)))))
(def n (- y (+ -40 (- r 0.254))))
(def rack (max n (neg (warp (gt-tooth-2d 2) (- (mod (- RACK x) 2) 1) (neg n) z))))
(def pocket (max (- n 0.63) (neg rack) (slab-z 7 13)))
(body jaw (shape (subtract (move (box 24 18 16) 0 -32.5 15) (- pocket 0.04))))
(assembly root
  (instance near wheel (at (rot-z (- (sync-belt-phase-a 2 20 20 260) (turn a))) (move 22.5 -40 10)))
  (instance far wheel (at (rot-z (- (+ PHASE (sync-belt-phase-b 2 20 20 260)) (* FAR (turn a)))) (move 282.5 -40 10)))
  (instance jaw jaw (at (move (+ 162.5 (* JAW a r)) 0 0)))
  (instance belt (belt a) (at (move 22.5 -40 10))))
(require near-clear (disjoint (shape-of root/belt) (shape-of root/near)))
(require far-clear (disjoint (shape-of root/belt) (shape-of root/far)))
(require jaw-clear (disjoint (shape-of root/belt) (shape-of root/jaw)))
"#
    .replace("FIXTURE", &format!("{ROOT}/tests/fixtures/gt2-belt.json"));
    let made = |phase: &str, far: &str, jaw: &str| src.replace("PHASE", phase).replace("FAR", far).replace("JAW", jaw).replace("RACK", "424");
    let meshed = s.model("meshed.ink", &made("0", "1", "1"));
    let all = |a: Value| -> Vec<String> { a["requirements"].as_array().unwrap().iter().map(|r| format!("{} {}", r["name"].as_str().unwrap(), verdict(r))).collect() };
    assert_eq!(all(s.ink(["require", &meshed]).any()), ["near-clear holds", "far-clear holds", "jaw-clear holds"]);
    assert_eq!(all(s.ink(["require", &s.model("out.ink", &made("9", "1", "1.02"))]).any()), ["near-clear holds", "far-clear fails", "jaw-clear fails"]);
    let p = s.ink(["interfere", &meshed]).ok();
    let pairs: Vec<String> = p["pairs"].as_array().unwrap().iter().filter(|r| r["pair"].to_string().contains("belt")).map(verdict).collect();
    assert_eq!(pairs, ["holds", "holds", "holds"], "{}", pretty(&p));
}

#[test]
fn a_belt_on_its_pulley_repeats_every_tooth_however_far_it_runs() {
    let s = Scratch::new("motion-belt-period");
    let src = r#"(import "std")
(t-span 0 8s)
(def n 12)
(def p 4)
(def r (/ (* n p) (* 2 pi)))
(def P (path-loop (vec (path-arc (vec 0 0 0) (vec 0 0 1) r (vec 0 1 0) pi) (path-line (vec 0 (neg r) 0) (vec 40 (neg r) 0))
  (path-arc (vec 40 0 0) (vec 0 0 1) r (vec 0 -1 0) pi) (path-line (vec 40 r 0) (vec 0 r 0))) (vec 0 0 1)))
(def band (move (rect-2d 0.8 4) -0.6 0 0))
(def tooth (move (rect-2d 1.2 1.2) 0 0.4 0))
(body (belt (q 0)) (shape (let ((R (path-features tooth p (* q (/ (* n p) 360)))))
  (path-pieces P (lambda (c i) (min (path-sweep-at band c) (max (path-repeat-at R P i c) (- (abs (nth c 2)) 2)))) 1.5))))
(body pulley (shape (subtract (cylinder-z r 6) (repeat-polar (move (box 3 1.6 8) r 0 0) n) (cylinder-z 1 10))))
(def q (* 90 (/ t 1s)))
(assembly root (instance b (belt q)) (instance pul pulley (at) (turn z (* RATE q))))
(require clear (disjoint (shape-of root/b) (shape-of root/pul)))
"#;
    let a = row(s.ink(["require", &s.model("runs.ink", &src.replace("RATE", "1"))]));
    assert!(verdict(&a) == "holds" && a["motion"]["how"] == "t ranged" && a["note"].as_str().is_some_and(|n| n.contains("one period of the drive")), "{}", pretty(&a));
    let a = row(s.ink(["require", &s.model("slips.ink", &src.replace("RATE", "2"))]));
    assert!(verdict(&a).starts_with("fails"), "{}", pretty(&a));
    let p = row(s.ink(["interfere", &s.model("runs.ink", &src.replace("RATE", "1"))]));
    assert!(verdict(&p) == "holds" && p["motion"]["how"] == "t ranged", "{}", pretty(&p));
}
