use crate::common::{num as n, *};
use serde_json::Value;

const BAR: &str = r#"(import "std")
(body bar (shape (move (box 40 4 4) 20 0 0)))
(study meant (shape (shape-of bar)) (elastic (E 70000MPa) (nu 0.3))
  (fix base (- x 1)) (load tip (force 0 0 -10N) (region (- 39 x))) (res 1))
(study halfway (shape (shape-of bar)) (elastic (E 70000MPa) (nu 0.3))
  (fix base (- x 1)) (load tip (force 0 0 -10N) (region (- (abs (- x 20)) 0.5))) (res 1))
(study swapped (shape (shape-of bar)) (elastic (E 70000MPa) (nu 0.3))
  (fix base (- 39 x)) (load tip (force 0 0 -10N) (region (- x 1))) (res 1))
(study pressed (shape (shape-of bar)) (elastic (E 70000MPa) (nu 0.3))
  (fix base (- x 1)) (load end (pressure 1MPa) (region (- 39.99 x))) (res 1))
"#;

fn cached(sc: &Scratch, cache: &str, args: &[&str]) -> Ink {
    sc.ink(args).env("XDG_CACHE_HOME", cache).env_remove("INK_NO_CACHE")
}

#[test]
fn a_misplaced_load_or_a_clamp_on_the_wrong_end_reads_so_in_the_receipt() {
    let sc = Scratch::new("receipt-bar");
    let f = sc.model("bar.ink", BAR);
    let solve = |study: &str| sc.ink(["solve", &f, "--study", study]).ok();
    let (meant, halfway, swapped) = (solve("meant"), solve("halfway"), solve("swapped"));
    let fix = |d: &Value| (d["reactions"][0].clone(), d["loads"][0].clone());
    let at = |v: &Value| n(&v["landed"]["at"][0]);
    let (base, tip) = fix(&meant);
    assert!(
        (n(&base["landed"]["area_mm2"]) - 32.0).abs() < 0.5
            && (n(&base["landed"]["volume_mm3"]) - 16.0).abs() < 0.1
            && n(&base["landed"]["lo"][0]).abs() < 1e-6
            && (0.5..=1.0 + 1e-6).contains(&n(&base["landed"]["hi"][0]))
            && (at(&base) - 0.25).abs() < 0.05
            && (n(&base["share"]) - 1.0).abs() < 1e-9
            && base["dofs"] == serde_json::json!(["x", "y", "z"]),
        "{}",
        pretty(&base)
    );
    assert!(
        tip["kind"] == "force"
            && (n(&tip["landed"]["volume_mm3"]) - 16.0).abs() < 0.1
            && (at(&tip) - 39.5).abs() < 1e-6
            && (n(&tip["landed"]["lo"][0]) - 39.0).abs() < 1e-6
            && (n(&tip["moment_nmm"][1]) - 395.0).abs() < 1e-6
            && (n(&tip["moment_about_part_centroid_nmm"][1]) - 195.0).abs() < 1e-6,
        "{}",
        pretty(&tip)
    );
    let (_, mid) = fix(&halfway);
    assert!((at(&mid) - 20.0).abs() < 1e-6 && (n(&mid["moment_nmm"][1]) - 200.0).abs() < 1e-6, "{}", pretty(&mid));
    let (far, near) = fix(&swapped);
    assert!(
        at(&far) > 39.5 && (39.0 - 1e-6..39.5).contains(&n(&far["landed"]["lo"][0])) && at(&near) < 1.0 && (n(&near["moment_nmm"][1]) - 5.0).abs() < 1e-6,
        "{}\n{}",
        pretty(&far),
        pretty(&near)
    );
    let words = sc.ink(["solve", &f, "--study", "swapped", "--plain"]).text();
    for said in ["base: holds x y z", "centred at (39.7", "tip: force (0, 0, -10) N", "acting at (0.5,", "100% of all", "bodies: solved bar"] {
        assert!(words.contains(said), "no {said:?} in:\n{words}");
    }
}

#[test]
fn a_pressures_receipt_gives_its_face_and_its_range() {
    let sc = Scratch::new("receipt-pressure");
    let f = sc.model("bar.ink", BAR);
    let d = sc.ink(["solve", &f, "--study", "pressed"]).ok();
    let end = &d["loads"][0];
    let (l, p) = (&end["landed"], &end["landed"]["pressure_mpa"]);
    assert!(
        end["kind"] == "pressure"
            && (16.0..16.5).contains(&n(&l["area_mm2"]))
            && n(&l["at"][0]) > 39.9
            && [&p["min"], &p["mean"], &p["max"]].iter().all(|v| (n(v) - 1.0).abs() < 1e-9)
            && (n(&end["total"][0]) + 16.0).abs() < 0.1,
        "{}",
        pretty(end)
    );
}

#[test]
fn the_receipt_names_the_bodies_left_out_and_where_the_material_came_from() {
    let sc = Scratch::new("receipt-bodies");
    let f = sc.model(
        "two.ink",
        r#"(import "std")
(body block (shape (move (box 10 4 4) 5 0 0)))
(body jig (shape (move (box 4 4 4) 20 0 0)))
(assembly root (instance block block) (instance jig jig))
(study one (shape (shape-of root/block)) (elastic (material petg) (E 2000MPa))
  (fix base (- x 1)) (load tip (force 0 0 -1N) (region (- 9 x))) (res 1))
(study both (shape (shape-of root)) (elastic (material petg))
  (fix base (- x 1)) (load tip (force 0 0 -1N) (region (- (abs (- x 9.5)) 0.5))) (res 1))
"#,
    );
    let one = sc.ink(["solve", &f, "--study", "one"]).ok();
    let left = &one["bodies"]["left_out"];
    assert!(
        one["bodies"]["solved"].as_array().is_some_and(|s| s.len() == 1 && s[0].as_str().is_some_and(|b| b.contains("block")))
            && left[0]["body"].as_str().is_some_and(|b| b.contains("jig"))
            && left[0]["why"] == "outside the study's shape"
            && one["material"]["from"]["E"] == "(E 2000MPa)"
            && one["material"]["from"]["nu"] == "(material petg)"
            && n(&one["material"]["E_mpa"]) == 2000.0,
        "{}",
        pretty(&serde_json::json!({"bodies": one["bodies"], "material": one["material"]}))
    );
    let both = sc.ink(["solve", &f, "--study", "both"]).ok();
    let left = &both["bodies"]["left_out"];
    assert!(
        left[0]["body"].as_str().is_some_and(|b| b.contains("jig")) && left[0]["why"].as_str().is_some_and(|w| w.contains("dropped as floating")),
        "{}",
        pretty(&both["bodies"])
    );
}

const MANY: &str = r#"(import "std")
(body bar (shape (move (box 40 4 4) 20 0 0)))
(study many (shape (shape-of bar)) (elastic (E 70000MPa) (nu 0.3) (density 2700kg/m3) (yield 200MPa))
  (fix base (- x 1)) (fix prop (- 39 x) (dofs z))
  (load push (force 0 5N -10N) (region (- (abs (- x 20)) 1)))
  (load twist (torque 100N*mm 0 0) (region (- (abs (- x 30)) 1)))
  (load side (pressure 0.5MPa) (region (max (- (abs (- x 10)) 2) (- 1.99 y))))
  (gravity 0 0 -9.81m/s2) (res 1))
(study shake (shape (shape-of bar)) (elastic (E 70000MPa) (nu 0.3) (density 2700kg/m3)) (fix base (- x 1)) (modes 2) (res 1))
(study hot (shape (shape-of bar)) (heat (k 150W/m/K))
  (temperature wall (- x 1) 20degC) (convection air (- 39 x) (coefficient 25W/m2/K) (ambient 25degC))
  (source chip (power 2W) (region (- (abs (- x 20)) 1))) (res 1))
(study warming (shape (shape-of bar)) (heat (k 150W/m/K) (density 2700kg/m3) (capacity 900J/kg/K))
  (temperature wall (- x 1) 20degC) (source chip (power 2W) (region (- (abs (- x 20)) 1)))
  (transient (duration 60s) (steps 6) (initial 20degC)) (res 1))
"#;

const SOLVED: [&str; 9] = ["results", "reactions", "equilibrium_imbalance", "moment_imbalance", "free_motions", "estimate", "accuracy", "probes", "render"];

fn set_up_as_solved(setup: &Value, solved: &Value) {
    let both = || format!("setup:\n{}\nsolved:\n{}", pretty(setup), pretty(solved));
    assert!(setup["setup_only"] == true && solved.get("setup_only").is_none(), "{}", both());
    assert_eq!(setup["loads"], solved["loads"], "{}", both());
    // A study ink already holds solved is set up with that solve's reactions in its fixes' place.
    let held = setup.get("reactions").is_some();
    if held {
        assert!(setup.get("fixes").is_none() && setup["reactions_from"].is_string() && solved["results"].get("modes").is_none(), "{}", both());
        assert_eq!(setup["reactions"], solved["reactions"], "{}", both());
    }
    let fixes = setup[if held { "reactions" } else { "fixes" }].as_array().unwrap();
    let reactions = solved["reactions"].as_array().unwrap();
    assert_eq!(fixes.len(), reactions.len(), "{}", both());
    for (f, r) in fixes.iter().zip(reactions).filter(|_| !held) {
        let keys: Vec<&String> = f.as_object().unwrap().keys().collect();
        assert_eq!(keys, ["name", "dofs", "holds", "landed"], "{}", both());
        assert!(keys.iter().all(|k| f[k.as_str()] == r[k.as_str()]), "{}", both());
    }
    for k in ["study", "res", "sources", "solved_at_t_s", "grid", "part_centroid_mm", "material", "bodies", "surface_measures", "run_with"] {
        assert_eq!(setup.get(k), solved.get(k), "{k}: {}", both());
    }
    let said: Vec<&Value> = solved["warnings"].as_array().unwrap().iter().collect();
    assert!(setup["warnings"].as_array().unwrap().iter().all(|w| said.contains(&w)), "{}", both());
    for k in SOLVED.into_iter().filter(|&k| !(held && k == "reactions")) {
        assert!(setup.get(k).is_none(), "{k}: {}", pretty(setup));
    }
    let solver: Vec<&String> = setup["solver"].as_object().unwrap().keys().collect();
    assert_eq!(solver, ["setup_ms", "cached"], "{}", pretty(setup));
}

#[test]
fn a_setup_alone_lands_the_loads_and_fixes_the_solve_does_and_solves_nothing() {
    let sc = Scratch::new("receipt-setup");
    let f = sc.model("many.ink", MANY);
    // A cache of its own: the first setups are asked before any solve of them is held.
    let cache = sc.path("cache");
    let ink = |args: &[&str]| cached(&sc, &cache, args);
    let check = ink(&["check", &f]).ok();
    // Asked before any solve, as a solve's held reactions join a setup asked after it.
    let many = ink(&["solve", &f, "--study", "many", "--setup"]).ok();
    let hot = ink(&["solve", &f, "--study", "hot", "--setup"]).ok();
    let words = ink(&["solve", &f, "--study", "many", "--setup", "--plain"]).text();
    for study in ["many", "shake", "hot", "warming"] {
        let setup = ink(&["solve", &f, "--study", study, "--setup"]).ok();
        let solved = ink(&["solve", &f, "--study", study]).ok();
        set_up_as_solved(&setup, &solved);
        assert_eq!(setup["sources"], check["sources"], "{study}");
        if study == "shake" {
            let modes = ink(&["solve", &f, "--study", study, "--setup"]).ok();
            assert!(modes.get("reactions").is_none() && modes["fixes"].is_array(), "a mode shape's reactions are no forces: {}", pretty(&modes));
        } else {
            let held = ink(&["solve", &f, "--study", study, "--setup"]).ok();
            assert!(held["setup_only"] == true && held.get("fixes").is_none() && held["reactions_from"].is_string(), "{study}: {}", pretty(&held));
            assert_eq!(held["reactions"], solved["reactions"], "{study}: a held solve's reactions, as it gives them");
            assert_eq!(held["loads"], setup["loads"], "{study}");
            let held_words = ink(&["solve", &f, "--study", study, "--setup", "--plain"]).text();
            assert!(held_words.contains("its reactions are the solve ink holds") && held_words.contains("takes"), "{held_words}");
        }
    }
    let kinds: Vec<&str> = many["loads"].as_array().unwrap().iter().map(|l| l["kind"].as_str().unwrap()).collect();
    assert_eq!(kinds, ["gravity", "force", "torque", "pressure"], "{}", pretty(&many));
    let (gravity, push, twist, side) = (&many["loads"][0], &many["loads"][1], &many["loads"][2], &many["loads"][3]);
    let mass_n = 40.0 * 4.0 * 4.0 * 2.7e-6 * 9.81;
    assert!((n(&gravity["total"][2]) + mass_n).abs() < 1e-6 * mass_n, "{}", pretty(gravity));
    assert!(push["total"] == serde_json::json!([0.0, 5.0, -10.0]) && (n(&push["landed"]["at"][0]) - 20.0).abs() < 1e-6, "{}", pretty(push));
    assert!(twist["total"] == serde_json::json!([0.0, 0.0, 0.0]) && (n(&twist["moment_nmm"][0]) - 100.0).abs() < 1e-9, "{}", pretty(twist));
    assert!((n(&side["total"][1]) + 0.5 * 16.0).abs() < 0.1 && (n(&side["landed"]["area_mm2"]) - 16.0).abs() < 0.5, "{}", pretty(side));
    assert!(many["fixes"][1]["dofs"] == serde_json::json!(["z"]) && n(&many["fixes"][1]["landed"]["at"][0]) > 39.0, "{}", pretty(&many["fixes"]));
    assert!(hot["loads"][0]["total"] == 2.0 && hot["fixes"][1]["dofs"] == serde_json::json!(["convection"]), "{}", pretty(&hot));
    for said in ["not solved", "base: holds x y z", "prop: holds z", "push: force (0, 5, -10) N", "twist: torque", "side: pressure", "bodies: included bar"] {
        assert!(words.contains(said), "no {said:?} in:\n{words}");
    }
    for unsaid in ["takes", "results:", "equilibrium"] {
        assert!(!words.contains(unsaid), "{unsaid:?} in:\n{words}");
    }
    for (k, v) in [("points", "[[20,0,0]]"), ("render", "stress.png"), ("size", "512"), ("keys", "von_mises_mpa")] {
        let e = ink(&["solve", &f, "--study", "many", "--setup", &format!("--{k}"), v]).err();
        assert!(e["error"]["message"].as_str().is_some_and(|m| m.contains(&format!("--setup does not combine with --{k}"))), "{}", pretty(&e));
    }
    assert!(!std::path::Path::new(&sc.path("stress.png")).exists());
}

const KEYED: &str = r#"(import "std")
(param len 40)
(body bar (shape (move (box len 4 4) (/ len 2) 0 0)))
(body jig (shape (move (box 2 2 2) 100 0 0)))
(study s (shape (shape-of bar)) (elastic (E 70000MPa) (nu 0.3))
  (fix base (- x 1)) (load push (force 0 0 -10N) (region (- (abs (- x 20)) 1))) (res 1))
"#;

#[test]
fn a_setup_alone_is_cached_by_what_it_reads_apart_from_the_solve() {
    if no_cache() {
        return;
    }
    let sc = Scratch::new("receipt-setup-cache");
    let f = sc.model("many.ink", MANY);
    let cache = sc.path("cache");
    let ink = |args: &[&str]| cached(&sc, &cache, args).ok();
    let setup = || ink(&["solve", &f, "--study", "many", "--setup"]);
    let receipt = |v: &Value| {
        let mut v = v.clone();
        v["solver"].as_object_mut().unwrap().remove("cached");
        v.as_object_mut().unwrap().remove("ms");
        v
    };
    let first = setup();
    assert!(first["solver"]["cached"] == false, "{}", pretty(&first));
    let solved = ink(&["solve", &f, "--study", "many"]);
    assert!(solved["solver"]["cached"] == false && solved["solver"]["converged"] == true && solved["results"]["max_von_mises_mpa"]["value"].is_number(), "{}", pretty(&solved));
    set_up_as_solved(&first, &solved);
    let again = setup();
    // The solve now held, its reactions take the fixes' place, as `ink solve` gives them.
    let without = |v: &Value, keys: &[&str]| {
        let mut v = receipt(v);
        keys.iter().for_each(|k| _ = v.as_object_mut().unwrap().remove(*k));
        v
    };
    assert!(again["solver"]["cached"] == true && again["reactions"] == solved["reactions"], "again:\n{}", pretty(&again));
    assert!(without(&again, &["reactions", "reactions_from"]) == without(&first, &["fixes"]), "again:\n{}\nfirst:\n{}", pretty(&again), pretty(&first));
    let cached_solve = ink(&["solve", &f, "--study", "many"]);
    assert!(cached_solve["solver"]["cached"] == true && cached_solve["results"]["max_von_mises_mpa"] == solved["results"]["max_von_mises_mpa"], "{}", pretty(&cached_solve));
    let empty = sc.path("empty");
    let off = sc.ink(["solve", &f, "--study", "many", "--setup"]).env("XDG_CACHE_HOME", &empty).env("INK_NO_CACHE", "1").ok();
    assert!(off["solver"]["cached"] == false && off["loads"] == first["loads"], "{}", pretty(&off));
    assert!(!std::path::Path::new(&empty).exists(), "INK_NO_CACHE wrote {empty}");
    for (form, was, now) in [("load", "side", "flank"), ("fix", "prop", "stand")] {
        let renamed = sc.model("renamed.ink", &MANY.replace(&format!("({form} {was} "), &format!("({form} {now} ")));
        let r = ink(&["solve", &renamed, "--study", "many", "--setup"]);
        let said = r.to_string();
        assert!(r["solver"]["cached"] == true && said.contains(&format!("\"{now}\"")) && !said.contains(&format!("\"{was}\"")), "{was} to {now}: {}", pretty(&r));
    }
    let measured = |v: &Value| v["surface_measures"].as_array().unwrap().iter().map(|m| m["name"].clone()).collect::<Vec<_>>();
    let flank = ink(&["solve", &sc.model("renamed.ink", &MANY.replace("(load side ", "(load flank ")), "--study", "many", "--setup"]);
    assert!(flank["solver"]["cached"] == true && measured(&flank) == ["flank"] && measured(&first) == ["side"], "{}", pretty(&flank));
    let keyed = sc.model("keyed.ink", KEYED);
    let base = ink(&["solve", &keyed, "--study", "s", "--setup"]);
    assert!(base["solver"]["cached"] == false, "{}", pretty(&base));
    for (was, now) in [
        ("(param len 40)", "(param len 36)"),
        ("-10N", "-12N"),
        ("(fix base (- x 1))", "(fix base (- x 2))"),
        ("(fix base (- x 1))", "(fix base (- x 1) (dofs z))"),
        ("(- (abs (- x 20)) 1)", "(- (abs (- x 18)) 1)"),
        ("70000MPa", "71000MPa"),
    ] {
        let changed = sc.model("keyed.ink", &KEYED.replace(was, now));
        let other = ink(&["solve", &changed, "--study", "s", "--setup"]);
        assert!(other["solver"]["cached"] == false, "{now}: {}", pretty(&other));
    }
    let keyed = sc.model("keyed.ink", KEYED);
    let finer = ink(&["solve", &keyed, "--study", "s", "--setup", "--res", "0.5"]);
    assert!(finer["solver"]["cached"] == false, "{}", pretty(&finer));
    let moved = sc.model("keyed.ink", &KEYED.replace("100 0 0", "120 0 0"));
    let unchanged = ink(&["solve", &moved, "--study", "s", "--setup"]);
    assert!(unchanged["solver"]["cached"] == true && unchanged["loads"] == base["loads"], "{}", pretty(&unchanged));
}

#[test]
fn a_solve_served_under_other_names_says_only_them() {
    if no_cache() {
        return;
    }
    let sc = Scratch::new("receipt-solve-renamed");
    let cache = sc.path("cache");
    let run = |args: &[&str]| cached(&sc, &cache, args).ok();
    let solve = |file: &str, m: &str, study: &str| run(&["solve", &sc.model(file, m), "--study", study]);
    let setup = |file: &str, m: &str, study: &str| run(&["solve", &sc.model(file, m), "--study", study, "--setup"]);

    let orig = solve("many.ink", MANY, "many");
    assert!(orig["solver"]["cached"] == false, "{}", pretty(&orig["solver"]));
    let many_renamed = MANY
        .replace("(fix base ", "(fix anchor ")
        .replace("(fix prop ", "(fix stand ")
        .replace("(load push ", "(load shove ")
        .replace("(load twist ", "(load turn ")
        .replace("(load side ", "(load flank ");
    let flank = solve("many.ink", &many_renamed, "many");
    let said = flank.to_string();
    assert!(
        flank["solver"]["cached"] == true
            && flank["surface_measures"][0]["name"] == "flank"
            && ["anchor", "stand", "shove", "turn", "flank"].iter().all(|n| said.contains(&format!("\"{n}\"")))
            && ["base", "prop", "push", "twist", "side"].iter().all(|n| !said.contains(&format!("\"{n}\""))),
        "{}",
        pretty(&flank)
    );
    let many_swapped = MANY
        .replace("(fix base ", "(fix __fix0__ ")
        .replace("(fix prop ", "(fix base ")
        .replace("(fix __fix0__ ", "(fix prop ")
        .replace("(load push ", "(load __load0__ ")
        .replace("(load twist ", "(load push ")
        .replace("(load __load0__ ", "(load twist ");
    let swapped = solve("many.ink", &many_swapped, "many");
    assert!(
        swapped["solver"]["cached"] == true
            && swapped["loads"][1]["name"] == "twist"
            && swapped["loads"][1]["kind"] == "force"
            && swapped["loads"][2]["name"] == "push"
            && swapped["loads"][2]["kind"] == "torque"
            && swapped["reactions"][0]["name"] == "prop"
            && swapped["reactions"][0]["dofs"] == serde_json::json!(["x", "y", "z"])
            && swapped["reactions"][1]["name"] == "base"
            && swapped["reactions"][1]["dofs"] == serde_json::json!(["z"]),
        "{}",
        pretty(&swapped)
    );
    let hot_orig = solve("many.ink", MANY, "hot");
    assert!(hot_orig["solver"]["cached"] == false);
    let hot_renamed = solve(
        "many.ink",
        &MANY.replace("(temperature wall ", "(temperature sink ").replace("(convection air ", "(convection breeze ").replace("(source chip ", "(source die "),
        "hot",
    );
    let hot_said = hot_renamed.to_string();
    assert!(
        hot_renamed["solver"]["cached"] == true
            && hot_renamed["surface_measures"][0]["name"] == "breeze"
            && ["sink", "breeze", "die"].iter().all(|n| hot_said.contains(&format!("\"{n}\"")))
            && ["wall", "air", "chip"].iter().all(|n| !hot_said.contains(&format!("\"{n}\""))),
        "{}",
        pretty(&hot_renamed)
    );

    for is_setup in [false, true] {
        let exec = |file: &str, m: &str, study: &str| if is_setup { setup(file, m, study) } else { solve(file, m, study) };
        let first_near = exec("beside.ink", BESIDE, "near");
        // A setup after its solve is served: the solve left its entry.
        assert!(first_near["solver"]["cached"] == is_setup);
        let near_renamed = exec("beside.ink", &BESIDE.replace("(fix wall ", "(fix abutment ").replace("(load close ", "(load adjacent "), "near");
        assert!(
            near_renamed["solver"]["cached"] == true
                && warned(&near_renamed, "load 'adjacent': 100% of it lies within the support margin").len() == 1
                && !near_renamed.to_string().contains("close")
                && !near_renamed.to_string().contains("wall"),
            "setup={is_setup}: {}",
            pretty(&near_renamed)
        );
        let first_lost = exec("beside.ink", BESIDE, "lost");
        assert!(first_lost["solver"]["cached"] == is_setup);
        let lost_renamed = exec("beside.ink", &BESIDE.replace("(fix base ", "(fix root ").replace("(load top ", "(load cap "), "lost");
        assert!(
            lost_renamed["solver"]["cached"] == true
                && warned(&lost_renamed, "load 'cap' (a pressure)").len() == 1
                && lost_renamed["surface_measures"][0]["name"] == "cap"
                && !lost_renamed.to_string().contains("top")
                && !lost_renamed.to_string().contains("\"base\""),
            "setup={is_setup}: {}",
            pretty(&lost_renamed)
        );
    }
    let corner = r#"(import "std")
(def c (move (box 4 4 20) 2 2 10))
(study s (shape c) (elastic (E 2000MPa) (nu 0))
  (fix base (- z 0.5)) (fix top (- 19.99 z) (dofs z) (move 0 0 -0.001))
  (fix floor (- y 0.5) (dofs normal) (support)) (res 1))
"#;
    let first_corner = solve("corner.ink", corner, "s");
    assert!(first_corner["solver"]["cached"] == false && warned(&first_corner, "contact 'floor' leaves").len() == 1, "{}", pretty(&first_corner));
    let renamed_corner = solve("corner.ink", &corner.replace("(fix base ", "(fix foot ").replace("(fix top ", "(fix lid ").replace("(fix floor ", "(fix bed "), "s");
    assert!(
        renamed_corner["solver"]["cached"] == true
            && renamed_corner["surface_measures"][0]["name"] == "bed"
            && warned(&renamed_corner, "contact 'bed' leaves").iter().any(|w| w.contains("('lid')"))
            && ["floor", "top", "\"base\""].iter().all(|n| !renamed_corner.to_string().contains(n)),
        "{}",
        pretty(&renamed_corner)
    );

    let held_load = r#"(import "std")
(def bar (move (box 20.004 4 4) 10.002 0 0))
(study s (shape bar) (elastic (E 1000MPa) (nu 0))
  (fix wall (- x 20.000001))
  (load tip (force 160N 0 0) (region (- 19.9 x))) (res 0.5))
"#;
    for is_setup in [false, true] {
        let exec = |m: &str| if is_setup { setup("held.ink", m, "s") } else { solve("held.ink", m, "s") };
        let orig_held = exec(held_load);
        assert!(orig_held["solver"]["cached"] == is_setup && warned(&orig_held, "fix 'wall'").iter().any(|w| w.contains("load 'tip'")), "{}", pretty(&orig_held));
        let renamed_held = exec(&held_load.replace("(fix wall ", "(fix clamp ").replace("(load tip ", "(load pull "));
        assert!(
            renamed_held["solver"]["cached"] == true
                && warned(&renamed_held, "fix 'clamp'").iter().any(|w| w.contains("load 'pull'"))
                && !renamed_held.to_string().contains("wall")
                && !renamed_held.to_string().contains("tip"),
            "setup={is_setup}: {}",
            pretty(&renamed_held)
        );
    }
    let held_film = r#"(import "std")
(def bar (move (box 20.004 4 4) 10.002 0 0))
(study s (shape bar) (heat (k 1W/m/K))
  (temperature cold (- x 20.000001) 20degC)
  (convection tip (face bar (normal 1 0 0)) (coefficient 100W/m2/K) (ambient 100degC)) (res 0.5))
"#;
    let orig_film = solve("film.ink", held_film, "s");
    assert!(orig_film["solver"]["cached"] == false && warned(&orig_film, "fix 'cold'").iter().any(|w| w.contains("film 'tip'")), "{}", pretty(&orig_film));
    let renamed_film = solve("film.ink", &held_film.replace("(temperature cold ", "(temperature sink ").replace("(convection tip ", "(convection vent "), "s");
    assert!(
        renamed_film["solver"]["cached"] == true
            && renamed_film["surface_measures"][0]["name"] == "vent"
            && warned(&renamed_film, "fix 'sink'").iter().any(|w| w.contains("film 'vent'"))
            && !renamed_film.to_string().contains("cold")
            && !renamed_film.to_string().contains("tip"),
        "{}",
        pretty(&renamed_film)
    );

    let narrow = r#"(import "std")
(def block (move (box 16 16 8) 0 0 4))
(def part (max block (- x) (- y)))
(study s (shape part) (elastic (E 200000MPa) (nu 0.3))
  (fix base (- z 0.5)) (mirror left x 0) (mirror front y 0)
  (load poke (force 0 0 -100N) (region (max (- x 0.1) (- y 0.1) (- 7.9 z))))
  (res 1))
(require stiff (max-displacement s < 0.0022mm))
"#;
    let req = |m: &str| cached(&sc, &cache, &["require", &sc.model("narrow.ink", m)]).any();
    let orig_req = req(narrow);
    assert!(orig_req.to_string().contains("the load 'poke'"), "{}", pretty(&orig_req));
    let narrow_renamed =
        narrow.replace("(fix base ", "(fix anchor ").replace("(mirror left ", "(mirror east ").replace("(mirror front ", "(mirror south ").replace("(load poke ", "(load jab ");
    let cached_narrow = solve("narrow.ink", &narrow_renamed, "s");
    assert!(cached_narrow["solver"]["cached"] == true, "{}", pretty(&cached_narrow["solver"]));
    let renamed_req = req(&narrow_renamed);
    assert!(
        renamed_req.to_string().contains("the load 'jab'") && ["poke", "\"base\"", "left", "front"].iter().all(|n| !renamed_req.to_string().contains(n)),
        "{}",
        pretty(&renamed_req)
    );
}

#[test]
fn duplicate_transient_source_names_keep_distinct_totals_across_cache() {
    if no_cache() {
        return;
    }
    let sc = Scratch::new("receipt-transient-dup-names");
    let cache = sc.path("cache");
    let run = |args: &[&str]| cached(&sc, &cache, args).ok();
    let model = |a: &str, b: &str| {
        format!(
            r#"(import "std")
(body bar (shape (move (box 20 4 4) 10 0 0)))
(study s (shape (shape-of bar)) (heat (k 150W/m/K) (density 2700kg/m3) (capacity 900J/kg/K))
  (temperature wall (- x 1) 20degC)
  (source {a} (power (* 3W (/ t 10s))) (region (- (abs (- x 8)) 1)))
  (source {b} (power (* 7W (/ t 10s))) (region (- (abs (- x 14)) 1)))
  (transient (duration 10s) (steps 2) (initial 20degC)) (res 2))
"#
        )
    };
    let check_totals = |v: &Value, cached: bool, a: &str, b: &str| {
        assert!(
            v["solver"]["cached"] == cached
                && v["loads"][0]["name"] == a
                && (n(&v["loads"][0]["total"]) - 3.0).abs() < 1e-9
                && v["loads"][1]["name"] == b
                && (n(&v["loads"][1]["total"]) - 7.0).abs() < 1e-9,
            "cached={cached}, a={a}, b={b}:\n{}",
            pretty(v)
        );
    };
    for is_setup in [true, false] {
        let exec = |a: &str, b: &str| {
            let f = sc.model("dup.ink", &model(a, b));
            if is_setup { run(&["solve", &f, "--study", "s", "--setup"]) } else { run(&["solve", &f, "--study", "s"]) }
        };
        check_totals(&exec("chip", "chip"), false, "chip", "chip");
        check_totals(&exec("alpha", "beta"), true, "alpha", "beta");
        check_totals(&exec("beta", "alpha"), true, "beta", "alpha");
    }
}

const RIDGE: &str = r#"(import "std")
(def bar (box 16 8 8))
(study s (shape bar) (elastic (E 10000MPa) (nu 0))
 (fix foot (+ x 7))
 (load ridge (pressure (* 1MPa (* -0.003 (max 0 (- 1 (* 64 (abs (- y 0.03125)))))))) (region (face bar (normal 1 0 0)))) (res 1))
"#;

#[test]
fn an_unbounded_pressure_error_is_served_unbounded() {
    if no_cache() {
        return;
    }
    let sc = Scratch::new("receipt-unbounded");
    let f = sc.model("ridge.ink", RIDGE);
    let cache = sc.path("cache");
    for setup in [true, false] {
        let args: &[&str] = if setup { &["solve", &f, "--setup"] } else { &["solve", &f] };
        let ink = || cached(&sc, &cache, args).ok();
        let (first, again) = (ink(), ink());
        assert!(first["loads"][0]["pressure_error_fraction"] == "unbounded" && first["solver"]["cached"] == false, "{}", pretty(&first));
        assert!(again["solver"]["cached"] == true && again["loads"] == first["loads"], "again:\n{}\nfirst:\n{}", pretty(&again), pretty(&first));
    }
}

const OVER_TIME: &str = r#"(import "std")
(body bar (shape (move (box 40 4 4) 20 0 0)))
(study ramp (shape (shape-of bar)) (heat (k 150W/m/K) (density 2700kg/m3) (capacity 900J/kg/K))
  (temperature wall (- x 1) 20degC) (source chip (power (* 8W (/ t 60s))) (region (- (abs (- x 20)) 1)))
  (transient (duration 60s) (steps 6) (initial 20degC)) (res 1))
(study flicker (shape (shape-of bar)) (heat (k 150W/m/K) (density 2700kg/m3) (capacity 900J/kg/K))
  (temperature wall (- x 1) 20degC) (source chip (power (* 1W (select (sin (* 40 (/ t 1s))) 1 0))) (region (- (abs (- x 20)) 1)))
  (transient (duration 1s) (steps 2) (initial 20degC)) (res 1))
(study massless (shape (min (move (box 8 8 8) -8 0 0) (move (box 8 8 8) 8 0 0)))
  (heat (k 10W/m/K) (density (select x 1000kg/m3 0)) (capacity 1000J/kg/K))
  (temperature cold x 0) (source both (power 10.24W) (region -1))
  (transient (duration 1s) (steps 4) (initial 0)) (res 1))
"#;

#[test]
fn a_setup_alone_over_time_gives_the_solves_totals_at_its_end() {
    let sc = Scratch::new("receipt-setup-over-time");
    let f = sc.model("over-time.ink", OVER_TIME);
    let setup = sc.ink(["solve", &f, "--study", "ramp", "--setup"]).ok();
    let solved = sc.ink(["solve", &f, "--study", "ramp"]).ok();
    set_up_as_solved(&setup, &solved);
    assert!((n(&setup["loads"][0]["total"]) - 8.0).abs() < 1e-9, "{}", pretty(&setup["loads"]));
}

#[test]
fn a_setup_alone_over_time_is_refused_where_its_solve_is() {
    let sc = Scratch::new("receipt-setup-over-time-refused");
    let f = sc.model("over-time.ink", OVER_TIME);
    for (study, why) in [("flicker", "may switch more often than its 2 steps"), ("massless", "an insulated piece has no positive heat capacity")] {
        let setup = sc.ink(["solve", &f, "--study", study, "--setup"]).err();
        let solved = sc.ink(["solve", &f, "--study", study]).err();
        let said = |d: &Value| d["error"]["message"].as_str().unwrap_or_default().to_string();
        assert!(said(&setup).contains(why) && said(&setup) == said(&solved), "{study}:\n{}\n{}", pretty(&setup), pretty(&solved));
    }
}

const BESIDE: &str = r#"(import "std")
(body beam (shape (move (box 105 10 10) 47.5 0 0)))
(study near (shape (shape-of beam)) (elastic (E 200000MPa) (nu 0.3))
  (fix wall (- x 0)) (load close (force 0 0 -1000N) (region (max (- 1 x) (- x 2)))) (res 1))
(study lost (shape (min (move (box 40 4 4) 20 0 0) (move (box 4 4 4) 60 0 0))) (elastic (E 70000MPa) (nu 0.3))
  (fix base (- x 1)) (load top (pressure 0.5MPa) (region (- 1.99 z))) (res 1))
(study insulated (shape (min (move (box 8 8 8) -8 0 0) (move (box 8 8 8) 8 0 0)))
  (heat (k 10W/m/K) (density 1000kg/m3) (capacity 1000J/kg/K))
  (temperature cold x 0) (source both (power 10.24W) (region -1))
  (transient (duration 1s) (steps 4) (initial 0)) (res 1))
"#;

fn warned(d: &Value, said: &str) -> Vec<String> {
    d["warnings"].as_array().unwrap().iter().filter_map(|w| w.as_str()).filter(|w| w.contains(said)).map(String::from).collect()
}

#[test]
fn a_setup_alone_says_a_load_lies_by_a_fix_as_its_solve_does() {
    let sc = Scratch::new("receipt-setup-beside");
    let f = sc.model("beside.ink", BESIDE);
    let (setup, solved) = (sc.ink(["solve", &f, "--study", "near", "--setup"]).ok(), sc.ink(["solve", &f, "--study", "near"]).ok());
    set_up_as_solved(&setup, &solved);
    let margin = "load 'close': 100% of it lies within the support margin";
    assert!(warned(&setup, margin).len() == 1 && warned(&setup, margin) == warned(&solved, margin), "{}\n{}", pretty(&setup["warnings"]), pretty(&solved["warnings"]));
}

#[test]
fn a_setup_alone_never_says_it_solved() {
    let sc = Scratch::new("receipt-setup-unsolved");
    let f = sc.model("beside.ink", BESIDE);
    let (setup, solved) = (sc.ink(["solve", &f, "--study", "lost", "--setup"]).ok(), sc.ink(["solve", &f, "--study", "lost"]).ok());
    assert!(warned(&solved, "load 'top' (a pressure)").iter().any(|w| w.contains("the study solved the part under less load than written")), "{}", pretty(&solved["warnings"]));
    let lost = warned(&setup, "load 'top' (a pressure)");
    assert!(lost.len() == 1 && lost[0].contains("the study applies less load than written"), "{}", pretty(&setup["warnings"]));
    assert!(warned(&setup, "solved").is_empty(), "{}", pretty(&setup["warnings"]));
    let (setup, solved) = (sc.ink(["solve", &f, "--study", "insulated", "--setup"]).ok(), sc.ink(["solve", &f, "--study", "insulated"]).ok());
    assert!(warned(&solved, "was solved as insulated").len() == 1, "{}", pretty(&solved["warnings"]));
    assert!(warned(&setup, "is set up as insulated").len() == 1 && warned(&setup, "solved").is_empty(), "{}", pretty(&setup["warnings"]));
    for study in ["near", "lost", "insulated"] {
        let words = sc.ink(["solve", &f, "--study", study, "--setup", "--plain"]).text();
        assert!(words.replace("not solved", "").find("solved").is_none(), "{study}:\n{words}");
        assert!(words.contains("bodies: included"), "{study}:\n{words}");
    }
}

const DOWNSTREAM: &str = r#"(import "std")
(body bar (shape (move (box 40 4 4) 20 0 0)))
(study hot (shape (shape-of bar)) (heat (k 150W/m/K))
  (temperature wall (- x 1) 20degC) (source chip (power 2W) (region (- (abs (- x 20)) 1))) (res 1))
(study downstream (shape (shape-of bar)) (elastic (E 70000MPa) (nu 0.3))
  (fix base (- x 1)) (load push (force 0 0 -10N) (region (- 25 (study-field hot temperature)))) (res 1))
"#;

#[test]
fn a_setup_caches_only_the_studies_its_file_reads_as_it_loads() {
    if no_cache() {
        return;
    }
    let sc = Scratch::new("receipt-setup-refused");
    let f = sc.model("downstream.ink", DOWNSTREAM);
    let cache = sc.path("cache");
    let ink = |args: &[&str]| cached(&sc, &cache, args);
    let studies = || {
        std::fs::read_dir(format!("{cache}/ink/studies")).map_or(Vec::new(), |d| d.map(|e| e.unwrap().file_name()).collect::<std::collections::BTreeSet<_>>().into_iter().collect())
    };
    assert!(studies().is_empty());
    for (k, v) in [("points", "[[0,0,0]]"), ("render", "stress.png"), ("size", "512"), ("keys", "von_mises_mpa")] {
        let e = ink(&["solve", &f, "--study", "downstream", "--setup", &format!("--{k}"), v]).err();
        assert!(e["error"]["message"].as_str().is_some_and(|m| m.contains(&format!("--setup does not combine with --{k}"))), "{}", pretty(&e));
        assert!(studies().is_empty(), "--setup --{k} cached studies: {:?}", studies());
    }
    for (k, v) in [("points", "[[0,0,0]]"), ("render", "stress.png")] {
        let e = ink(&["solve", &f, "--study", "downstream", "--plain", &format!("--{k}"), v]).err();
        assert!(e["error"]["message"].as_str().is_some_and(|m| m.contains("--plain does not combine with --points or --render")), "{}", pretty(&e));
        assert!(studies().is_empty(), "--plain --{k} cached studies: {:?}", studies());
    }
    ink(&["solve", &f, "--study", "hot", "--setup"]).ok();
    let loaded = studies();
    assert_eq!(loaded.len(), 1, "{loaded:?}");
    let hot = ink(&["solve", &f, "--study", "hot"]).ok();
    assert!(hot["solver"]["cached"] == true && studies() == loaded, "{}", pretty(&hot["solver"]));
    std::fs::remove_dir_all(&cache).unwrap();
    ink(&["solve", &f, "--study", "downstream", "--setup"]).ok();
    assert_eq!(studies(), loaded);
    let solved = ink(&["solve", &f, "--study", "downstream"]).ok();
    assert!(solved["solver"]["cached"] == false && studies().len() == 2, "{}", pretty(&solved["solver"]));
}
