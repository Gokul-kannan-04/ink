mod common;

use ink::eval::{Ctx, eval_points};
use ink::lang::{Doc, Value};
use ink::sim;
use ink::tape::Tape;
use ink_ext as ink;
use std::path::Path;

#[path = "cli/roots.rs"]
mod roots;
use roots::ROOT;

fn load(src: &str) -> Result<Doc, ink::InkError> {
    let full = if src.trim_start().starts_with("(import \"std\")") { src.to_string() } else { format!("(import \"std\")\n{src}") };
    ink::load_str(&full, "test", Path::new(ROOT))
}

fn doc(src: &str) -> Doc {
    load(src).unwrap_or_else(|e| panic!("{e:?}"))
}

fn doc_ctx(src: &str) -> (Doc, Ctx) {
    let d = doc(src);
    let ctx = d.ctx(&[], 0.0).unwrap();
    (d, ctx)
}

fn try_solve(src: &str, study: &str, res: Option<f64>) -> Result<sim::Solution, ink::InkError> {
    let (mut d, ctx) = doc_ctx(src);
    sim::run_study(&mut d, &ctx, study, res, 1e-9).map(|(sol, _, _)| sol)
}

fn solve_err(src: &str, res: Option<f64>) -> String {
    try_solve(src, "s", res).err().map(|e| format!("{e:?}")).unwrap_or_default()
}

fn solve(src: &str, study: &str, res: f64) -> sim::Solution {
    let sol = try_solve(src, study, Some(res)).unwrap();
    assert!(sol.report.converged, "solver did not converge: {:?}", sol.report);
    sol
}

fn rel_imbalance(vecs: impl Iterator<Item = [f64; 3]>) -> f64 {
    let (mut sum, mut scale) = ([0.0; 3], 0.0f64);
    for v in vecs {
        for d in 0..3 {
            sum[d] += v[d];
            scale = scale.max(v[d].abs());
        }
    }
    sum.iter().map(|v| v.abs()).fold(0.0, f64::max) / scale
}

fn imbalance(s: &sim::Solution) -> f64 {
    rel_imbalance(s.report.applied.iter().chain(&s.report.reactions).map(|(_, v)| *v))
}

const BAR: &str = "(body bar (shape (box 100 10 10)))
(study pull (shape (shape-of bar)) (elastic (E 1000MPa) (nu 0))
  (fix wall (+ x 49.5)) (load pull (force 1000N 0 0) (region (- 49 x))))";

#[test]
fn bar_in_tension() {
    let s = solve(BAR, "pull", 1.0);
    let (u, (_, vm, _)) = (s.value_at([40.0, 0.0, 0.0]).unwrap(), s.field_at([0.0, 0.0, 0.0]).unwrap());
    assert!((vm - 10.0).abs() < 0.1, "stress {vm}");
    assert!((u[0] - 0.8975).abs() < 0.015, "u(40) = {}", u[0]);
    assert!(u[1].abs() < 0.01 && u[2].abs() < 0.01, "spurious bending {u:?}");
    assert!(imbalance(&s) < 1e-6);
}

fn turned_cantilever(modes: bool) -> String {
    let u = "(+ (* x 0.8660254037844387) (* y 0.5))";
    let rest = if modes { "(modes 2)".to_string() } else { format!("(load tip (force 0 0 -10N) (region (- 19.5 {u})))") };
    format!(
        "(body b (shape (rotate-z (move (box 20 2 2) 10 0 0) 30)))
(study s (shape (shape-of b)) (elastic (E 68900MPa) (nu 0.33) (density 2700kg/m3))
  (fix wall (- {u} 0.5)) {rest})"
    )
}

fn held_bar(wall: &str) -> String {
    format!(
        "(study s (shape (move (box 20 2 2) 10 0 0)) (elastic (E 68900MPa) (nu 0.33))
  (fix wall {wall}) (load tip (force 0 0 -10N) (region (- 19.5 x))))"
    )
}

#[test]
fn the_solvers_precision_is_a_floor_only_for_what_it_is_derived_for() {
    let bar = held_bar("(- x 0.998)").replace("(elastic (E 68900MPa) (nu 0.33))", "(elastic (E 68900MPa) (nu 0.33) (density 2700kg/m3))");
    let precision = |claim: &str| format!("{:?}", checks(&format!("{bar}\n(require c {claim})")).remove(0).1).contains("solver's precision");
    assert!(precision("(max-displacement s < 1mm)"));
    assert!(!precision("(compliance s < 100N*mm)"));
    let modal = bar.replace("(load tip (force 0 0 -10N) (region (- 19.5 x)))", "(modes 1)");
    assert!(!format!("{:?}", checks(&format!("{modal}\n(require f (min-frequency s > 1Hz))")).remove(0).1).contains("solver's precision"));
}

#[test]
fn a_block_hold_reads_alike_either_side_of_a_cell_plane() {
    let tip = |x: f64| {
        let src = format!(
            "(def bar (move (box 20 4 4) 10 0 0))
(study s (shape bar) (elastic (E 1000MPa) (nu 0))
  (fix wall (max (- x {x}) (- y 0.45) (- z 0.45)))
  (load tip (pressure -10MPa) (region (face bar (normal 1 0 0)))))"
        );
        solve(&src, "s", 0.1).max_nodal().unwrap().value
    };
    let (below, above) = (tip(1.2 - 1e-6), tip(1.2 + 1e-6));
    assert!((below / above - 1.0).abs() < 1e-5, "{below} below, {above} above");
}

#[test]
fn a_file_given_import_dirs_loads_with_the_distributions_forms() {
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join("sim-import-dirs");
    let (lib, away) = (dir.join("lib"), dir.join("away"));
    for d in [lib.join("parts"), away.clone()] {
        std::fs::create_dir_all(d).unwrap();
    }
    std::fs::write(lib.join("parts/block.ink"), "(import \"std\")\n(def block (move (box 4 4 4) 2 0 0))\n").unwrap();
    let model = away.join("model.ink");
    std::fs::write(
        &model,
        "(import \"std\")\n(import \"parts/block.ink\" as p)
(study s (shape p.block) (elastic (E 1000MPa) (nu 0))
  (fix wall (- x 0.5))
  (load tip (pressure -10MPa) (region (face p.block (normal 1 0 0)))))\n",
    )
    .unwrap();
    let mut d = ink::load_file_importing(&model, &[], std::slice::from_ref(&lib)).unwrap_or_else(|e| panic!("{e:?}"));
    let ctx = d.ctx(&[], 0.0).unwrap();
    let (sol, _, _) = sim::run_study(&mut d, &ctx, "s", Some(0.5), 1e-9).unwrap();
    assert!(sol.report.converged && sol.max_nodal().unwrap().value > 0.0);
    assert!(ink::load_file(&model).is_err(), "the directory is given to no plain load");
}

#[test]
fn a_holds_curved_piece_reads_alike_whatever_scale_it_is_written_at() {
    let tip = |hold: &str| {
        let src = format!(
            "(def bar (move (box 4 4 4) 2 0 0))
(study s (shape bar) (elastic (E 1000MPa) (nu 0))
  (fix wall {hold})
  (load tip (pressure -10MPa) (region (face bar (normal 1 0 0)))))"
        );
        solve(&src, "s", 0.2).max_nodal().unwrap().value
    };
    let bore = |k: &str| format!("(max (* {k} (- (len2 y z) 1.5)) (- x 1.23))");
    let ball = |k: &str| format!("(min (* {k} (- (len2 (len2 (- x 0.4) y) z) 1.3)) (- x 0.25))");
    for (region, plain) in [(&bore as &dyn Fn(&str) -> String, 0.031148), (&ball, 0.031770)] {
        let at_one = tip(&region("1"));
        assert!((at_one - plain).abs() < 1e-5, "{at_one}");
        for k in ["0.001", "1000"] {
            let scaled = tip(&region(k));
            assert!((scaled / at_one - 1.0).abs() < 1e-6, "{}: {scaled} against {at_one}", region(k));
        }
    }
}

#[test]
fn a_holds_piece_far_from_a_distances_scale_leaves_the_models_numbers_in_range() {
    let claims = |k: &str| {
        checks(&format!(
            "(def bar (move (box 4 4 4) 2 0 0))
(study s (shape bar) (elastic (E 1000MPa) (nu 0))
  (fix wall (max (* {k} (- (len2 y z) 1.5)) (- x 1.23)))
  (load tip (pressure -10MPa) (region (face bar (normal 1 0 0)))) (res 0.5))
(require stiff (max-displacement s < 1 (excluding buckling)))
(require big (volume bar > 10))"
        ))
    };
    let plain = claims("1");
    assert!(plain.iter().all(|c| c.1.status == ink::claims::Status::Holds), "{plain:?}");
    for k in ["(* 1e100 2)", "(* 1e-100 0.2)"] {
        let c = claims(k);
        assert!(c.iter().all(|c| c.1.status == ink::claims::Status::Holds), "{k}: {c:?}");
    }
}

#[test]
fn a_hold_reads_alike_whatever_scale_its_faces_fields_are_written_at() {
    let tip = |hold: &str| {
        let src = format!(
            "(def bar (move (box 4 4 4) 2 0 0))
(study s (shape bar) (elastic (E 1000MPa) (nu 0))
  (fix wall {hold})
  (load tip (pressure -10MPa) (region (face bar (normal 1 0 0)))))"
        );
        solve(&src, "s", 0.2).max_nodal().unwrap().value
    };
    let plain = tip("(max (- x 1.23) (- y 0.37) (- z 0.33))");
    assert!((plain - 0.10327).abs() < 1e-5, "{plain}");
    for hold in ["(max (- x 1.23) (* 1000 (- y 0.37)) (* 1000 (- z 0.33)))", "(max (* 1000 (- x 1.23)) (- y 0.37) (- z 0.33))"] {
        let scaled = tip(hold);
        assert!((scaled / plain - 1.0).abs() < 1e-9, "{hold}: {scaled} against {plain}");
    }
}

#[test]
fn a_thin_lip_beyond_a_holds_face_reads_its_stretch() {
    let bar = |c: f64, lip: f64, res: f64| {
        let l = c + lip;
        format!(
            "(def bar (move (box {l} 4 4) {} 0 0))
(study s (shape bar) (elastic (E 1000MPa) (nu 0))
  (fix wall (- x {c}))
  (load tip (pressure -10MPa) (region (face bar (normal 1 0 0)))) (res {res}))",
            l / 2.0
        )
    };
    let (c, lip, res) = (1.234, 0.01, 0.2);
    let sol = solve(&bar(c, lip, res), "s", res);
    assert!(!sol.report.incomplete.iter().any(|e| matches!(e, ink_sim::Incomplete::Held(_))), "{:?}", sol.report.incomplete);
    let work = sol.report.energy;
    assert!((work / (1.6 * lip) - 1.0).abs() < 0.01, "{work} against {}", 1.6 * lip);
    for (c, lip, res, claim) in [
        (1.2, 0.004, 0.2, "(require work (compliance s < 0.004N*mm))"),
        (1.2, 0.004, 0.1, "(require work (compliance s < 0.004N*mm))"),
        (1.234, 0.004, 0.2, "(require work (compliance s < 0.004N*mm))"),
        (1.194, 0.01, 0.2, "(require work (compliance s > 0.02N*mm))"),
        (20.000001, 0.003999, 0.5, "(require disp (max-displacement s < 0.00003mm))"),
        (20.000001, 0.003999, 0.5, "(require work (compliance s < 0.004N*mm))"),
    ] {
        let src = bar(c, lip, res);
        let sol = solve(&src, "s", res);
        assert!(
            sol.report.incomplete.iter().any(|e| matches!(e, ink_sim::Incomplete::Held(_))),
            "c {c}, lip {lip}, res {res}: expected Incomplete::Held, got {:?}",
            sol.report.incomplete
        );
        let ck = checks(&format!("{src}\n{claim}")).remove(0).1;
        assert_eq!(ck.status, ink::claims::Status::Unknown, "c {c}, lip {lip}, res {res}: {:?} at {:?}", ck.status, measured(&ck));
    }
    let film = "(def bar (move (box 20.004 4 4) 10.002 0 0))
(study s (shape bar) (heat (k 1W/m/K))
  (temperature cold (- x 20.000001) 20degC)
  (convection tip (face bar (normal 1 0 0)) (coefficient 100W/m2/K) (ambient 100degC)) (res 0.5))
(require hot (max-temperature s < 25degC))";
    assert!(solve(film, "s", 0.5).report.incomplete.iter().any(|e| matches!(e, ink_sim::Incomplete::Held(_))));
    assert_eq!(checks(film).remove(0).1.status, ink::claims::Status::Unknown);

    let force = "(def bar (move (box 20.004 4 4) 10.002 0 0))
(study s (shape bar) (elastic (E 1000MPa) (nu 0))
  (fix wall (- x 20.000001))
  (load tip (force 160N 0 0) (region (- 19.9 x))) (res 0.5))
(require disp (max-displacement s < 0.00003mm))";
    assert!(solve(force, "s", 0.5).report.incomplete.iter().any(|e| matches!(e, ink_sim::Incomplete::Held(_))));
    assert_eq!(checks(force).remove(0).1.status, ink::claims::Status::Unknown);
}

#[test]
fn a_thin_lips_face_is_read_through_a_cell_with_free_material() {
    let src = "(def bar (move (box 20.2 4 4) 10.1 0 0))
(study s (shape bar) (elastic (E 1000MPa) (nu 0))
  (fix wall (- x 20))
  (load tip (pressure -10MPa) (region (face bar (normal 1 0 0)))) (res 0.5))
(require d (max-displacement s < 1000mm))";
    let (v, lo, hi) = claim_band(&checks(src).remove(0).1).unwrap();
    assert!(lo <= 0.002 && 0.002 <= hi && hi - lo < 0.001, "{v} in [{lo}, {hi}] against 0.002");
}

#[test]
fn a_volume_load_on_a_thin_lip_is_caught_beside_a_face_fix_or_across_refinement() {
    let side = "(fix side (face bar (normal 0 1 0)) (dofs x y) (support))";
    let corner = "(max (- 3.9 x) (- 1.9 y))";
    for (end, e, fixes, region, dropped) in [
        (4.004, "1000MPa", format!("{side} (fix wall (- x 4.000001) (dofs x z) (support))"), corner, false),
        (4.004, "1000MPa", format!("{side} (fix wall (- x 4.000001) (support))"), corner, true),
        (4.001, "(select (- x 4.0005) 1000MPa 1001MPa)", "(fix wall (- x 4.000001))".to_string(), "(- 3.9 x)", true),
    ] {
        let src = format!(
            "(def bar (move (box {end} 4 4) {} 0 0))
(study s (shape bar) (elastic (E {e}) (nu 0))
  {fixes} (load tip (force 160N 0 0) (region {region})) (res 0.5))
(require disp (max-displacement s < 0.00003mm))",
            end / 2.0
        );
        let sol = solve(&src, "s", 0.5);
        assert_eq!(sol.report.sliver_volume > 1e-9, dropped, "{fixes}: {} mm³ dropped", sol.report.sliver_volume);
        assert!(sol.report.incomplete.iter().any(|e| matches!(e, ink_sim::Incomplete::Held(_))), "{:?}", sol.report.incomplete);
        let ck = checks(&src).remove(0).1;
        assert_eq!(ck.status, ink::claims::Status::Unknown, "{ck:?}");
    }
}

#[test]
fn a_volume_load_on_a_sliver_beyond_an_untraced_hold_is_unsettled() {
    for (end, wall, load, region, claims) in [
        (4.003, 3.999, "0.001N", "(- 4.001 x)", "(require bogus (max-displacement s > 0.01mm))\n(require true-ok (max-displacement s < 0.001mm))"),
        (4.003, 3.999, "0.001N", "(max (- 3.9991 x) (- x 3.9998))", "(require small (max-displacement s < 0.001mm (excluding buckling)))"),
        (4.003, 3.999999, "0.001N", "(max (- 3.9 x) (- 1.9 y))", "(require bogus (max-displacement s > 0.001mm))"),
        (4.004, 3.999999, "160N", "(max (- 3.9 x) (- 1.9 y))", "(require bogus (max-displacement s > 100mm (excluding buckling)))"),
    ] {
        let src = format!(
            "(def bar (move (box {end} 4 4) {} 0 0))
(study s (shape bar) (elastic (E 1000MPa) (nu 0))
  (fix side (face bar (normal 0 1 0)) (dofs x y) (support))
  (fix wall (- x {wall}) (dofs x z) (support))
  (load tip (force {load} 0 0) (region {region})) (res 0.5))
{claims}",
            end / 2.0
        );
        let sol = try_solve(&src, "s", Some(0.5)).unwrap();
        assert!(sol.report.incomplete.iter().any(|e| matches!(e, ink_sim::Incomplete::Held(_))), "{wall}, {load}: {:?}", sol.report.incomplete);
        for (_, c) in checks(&src) {
            assert_eq!(c.status, ink::claims::Status::Unknown, "{wall}, {load}: {c:?}");
        }
    }
}

#[test]
fn a_loaded_lip_beyond_a_partial_hold_is_unsettled() {
    for (side, load, res, upper, lower) in
        [(1, "(gravity 9.81m/s2 0 0)", 0.5, "5e-5", "1e-5"), (-1, "(load top (force 100N 0 0) (region (face bar (normal 0 1 0))))", 0.125, "0.01", "1e-3")]
    {
        let src = format!(
            "(def bar (move (box 4.003 4 4) 2.0015 0 0))
(study s (shape bar) (elastic (E 1000MPa) (nu 0) (density 7850kg/m3))
  (fix side (face bar (normal 0 {side} 0)) (dofs x y) (support))
  (fix wall (- x 3.999) (dofs x z) (support))
  {load} (res {res}))
(require too-far (max-displacement s > {upper}mm (excluding buckling)))
(require small (max-displacement s < {lower}mm (excluding buckling)))"
        );
        for (_, claim) in checks(&src) {
            assert_eq!(claim.status, ink::claims::Status::Unknown, "{load}: {claim:?}");
        }
    }
}

#[test]
fn a_side_face_shear_on_a_lip_in_the_holds_cell_is_unsettled() {
    for (end, wall, axes, force, res) in [
        (4.003, 4.0, "x z", "100N 0 0", 0.5),
        (4.003, 4.000001, "x z", "0 0 100N", 0.25),
        (4.014, 4.0, "x z", "0 0 100N", 0.5),
        (4.014, 4.000001, "x", "100N 0 0", 0.25),
        (4.003, 4.002, "x z", "100N 0 0", 0.5),
        (4.003, 4.002, "x z", "0 0 100N", 0.25),
        (4.014, 4.008, "x z", "100N 0 0", 0.5),
        (4.014, 4.008, "x z", "0 0 100N", 0.25),
        (4.003, 3.98, "x z", "0 0 100N", 0.5),
        (4.0, 3.95, "x z", "100N 0 0", 0.5),
        (4.0, 3.98, "x z", "0 0 100N", 0.5),
        (4.0, 3.99, "x z", "100N 0 0", 0.5),
        (4.0, 3.997, "x z", "100N 0 0", 0.5),
    ] {
        let src = format!(
            "(def bar (move (box {end} 4 4) {} 0 0))
(study s (shape bar) (elastic (E 1000MPa) (nu 0))
  (fix side (face bar (normal 0 -1 0)) (dofs x y) (support))
  (fix wall (- x {wall}) (dofs {axes}) (support))
  (load top (force {force}) (region (face bar (normal 0 1 0)))) (res {res}))
(require moves (max-displacement s > 1e-7mm (excluding buckling)))
(require zero (max-displacement s < 1e-9mm (excluding buckling)))",
            end / 2.0
        );
        let sol = solve(&src, "s", res);
        assert!(
            sol.report.incomplete.iter().any(|e| matches!(e, ink_sim::Incomplete::Held(_)) && e.reason(&sol.report).contains("load 'top'")),
            "{end}, {wall}, {axes}, {force}, {res}: {:?}",
            sol.report.incomplete
        );
        for (_, claim) in checks(&src) {
            assert_eq!(claim.status, ink::claims::Status::Unknown, "{end}, {wall}, {axes}, {force}, {res}: {claim:?}");
        }
    }
}

#[test]
fn a_side_face_film_on_a_thermal_lip_is_unsettled() {
    for (wall, res) in [(4.000001, 0.5), (4.000001, 0.25), (3.98, 0.5)] {
        let src = format!(
            "(def bar (move (box 4.003 4 4) 2.0015 0 0))
(study s (shape bar) (heat (k 0.1W/m/K))
  (temperature wall (- x {wall}) 20degC)
  (convection top (face bar (normal 0 1 0)) (coefficient 10000W/m2/K) (ambient 120degC)) (res {res}))
(require hot (max-temperature s > 25degC))
(require cold (max-temperature s < 20.1degC))"
        );
        let sol = solve(&src, "s", res);
        assert!(
            sol.report.incomplete.iter().any(|e| matches!(e, ink_sim::Incomplete::Held(_)) && e.reason(&sol.report).contains("film 'top'")),
            "{wall}, {res}: {:?}",
            sol.report.incomplete
        );
        for (_, claim) in checks(&src) {
            assert_eq!(claim.status, ink::claims::Status::Unknown, "{wall}, {res}: {claim:?}");
        }
    }
}

#[test]
fn a_side_face_pressure_on_a_lip_is_unsettled_when_its_normal_is_held() {
    for wall in [4.002, 3.98, 4.0] {
        let src = format!(
            "(def bar (move (box 4.003 4 4) 2.0015 0 0))
(study s (shape bar) (elastic (E 1000MPa) (nu 0))
  (fix wall (- x {wall}))
  (load top (pressure -10MPa) (region (face bar (normal 0 1 0)))) (res 0.5))
(require moves (max-displacement s > 1e-5mm (excluding buckling)))"
        );
        let sol = solve(&src, "s", 0.5);
        assert!(
            sol.report.incomplete.iter().any(|e| matches!(e, ink_sim::Incomplete::Held(_)) && e.reason(&sol.report).contains("load 'top'")),
            "{wall}: {:?}",
            sol.report.incomplete
        );
        assert_eq!(checks(&src).remove(0).1.status, ink::claims::Status::Unknown, "{wall}");
    }
}

#[test]
fn a_side_face_load_or_source_on_a_dropped_lip_is_unsettled() {
    for (kind, action) in [("load", "(force 100N 0 0)"), ("load", "(force 0 0 100N)"), ("source", "(power 10W)")] {
        for wall in [4.0, 4.000001] {
            let (physics, fix, claims) = if kind == "source" {
                (
                    "(heat (k 0.1W/m/K))",
                    format!("(temperature wall (- x {wall}) 20degC)"),
                    "(require hot (max-temperature s > 20.1degC))\n(require cold (max-temperature s < 20.01degC))",
                )
            } else {
                (
                    "(elastic (E 1000MPa) (nu 0))",
                    format!("(fix wall (- x {wall}))"),
                    "(require moves (max-displacement s > 1e-7mm (excluding buckling)))\n(require zero (max-displacement s < 1e-9mm (excluding buckling)))",
                )
            };
            for res in [0.5, 0.25] {
                let src = format!(
                    "(def bar (move (box 4.003 4 4) 2.0015 0 0))
(study s (shape bar) {physics}
  {fix}
  ({kind} top {action} (region (face bar (normal 0 1 0)))) (res {res}))
{claims}"
                );
                let sol = solve(&src, "s", res);
                assert!(sol.report.sliver_volume > 1e-9, "{action}, {wall}, {res}: {:?}", sol.report);
                let by = format!("{kind} 'top'");
                assert!(
                    sol.report.incomplete.iter().any(|e| matches!(e, ink_sim::Incomplete::Held(_)) && e.reason(&sol.report).contains(&by)),
                    "{action}, {wall}, {res}: {:?}",
                    sol.report.incomplete
                );
                for (_, claim) in checks(&src) {
                    assert_eq!(claim.status, ink::claims::Status::Unknown, "{action}, {wall}, {res}: {claim:?}");
                }
            }
        }
    }
}

#[test]
fn a_side_face_load_on_a_dropped_lip_beside_a_nearly_wholly_held_cell_is_unsettled() {
    let elastic = "(elastic (E 1000MPa) (nu 0)) (fix wall (- x 3.9999999999))";
    let thermal = "(heat (k 0.1W/m/K)) (temperature wall (- x 3.9999999999) 20degC)";
    let face = "(face bar (normal 0 1 0))";
    let zero = "(require zero (max-displacement s < 1e-9mm (excluding buckling)))";
    let cold = "(require cold (max-temperature s < 20.01degC))";
    for (physics, action, by, claim) in [
        (elastic, format!("(load top (force 0 0 100N) (region {face}))"), "load 'top'", zero),
        (thermal, format!("(source top (power 10W) (region {face}))"), "source 'top'", cold),
        (thermal, format!("(convection top {face} (coefficient 10000W/m2/K) (ambient 120degC))"), "film 'top'", cold),
        (elastic, format!("(load top (torque 0 0 100N*mm) (region {face}))"), "load 'top'", zero),
    ] {
        let src = format!(
            "(def bar (move (box 4.003 4 4) 2.0015 0 0))
(study s (shape bar) {physics} {action} (res 0.5))
{claim}"
        );
        let check = checks(&src).remove(0).1;
        assert_eq!(check.status, ink::claims::Status::Unknown, "{action}: {check:?}");
        let sol = solve(&src, "s", 0.5);
        assert!(sol.report.sliver_volume > 1e-9, "{action}: {:?}", sol.report);
        assert!(sol.report.incomplete.iter().any(|e| matches!(e, ink_sim::Incomplete::Held(_)) && e.reason(&sol.report).contains(by)), "{action}: {:?}", sol.report.incomplete);
    }
}

#[test]
fn a_partial_hold_keeps_its_axes_held_under_transverse_pressure() {
    for wall in [3.999, 4.0, 4.000001] {
        let src = format!(
            "(def bar (move (box 4.003 4 4) 2.0015 0 0))
(study s (shape bar) (elastic (E 1000MPa) (nu 0.3))
  (fix side (face bar (normal 0 -1 0)) (dofs x y) (support))
  (fix wall (- x {wall}) (dofs x z) (support))
  (load top (pressure -10MPa) (region (face bar (normal 0 1 0)))) (res 0.5))"
        );
        let s = solve(&src, "s", 0.5);
        assert!(!s.report.incomplete.iter().any(|e| matches!(e, ink_sim::Incomplete::Held(_))), "{wall}: {:?}", s.report.incomplete);
        let ux = s.value_at([4.0, 2.0, 0.0]).unwrap()[0];
        let max = s.max_nodal().unwrap().value;
        assert!(ux.abs() < 1e-5 && (max - 0.02954).abs() < 0.0003, "{wall}: u_x = {ux} mm on the plane, max displacement {max} mm");
    }
}

#[test]
fn a_face_selected_load_on_a_dropped_lip_is_unsettled() {
    let src = "(def bar (move (box 4.003 4 4) 2.0015 0 0))
(study s (shape bar) (elastic (E 1000MPa) (nu 0))
  (fix wall (- x 4))
  (load tip (force 0 0 0.001N) (region (face bar (normal 1 0 0)))) (res 0.5))
(require stiffness (max-displacement s < 0.001mm))";
    let sol = solve(src, "s", 0.5);
    assert!(sol.report.incomplete.iter().any(|e| matches!(e, ink_sim::Incomplete::Held(_))), "{:?}", sol.report.incomplete);
    assert_eq!(checks(src).remove(0).1.status, ink::claims::Status::Unknown);
}

#[test]
fn a_thin_one_axis_hold_holds_under_a_pressure_across_it() {
    for t in [0.01, 0.02, 0.029, 0.031] {
        let two = format!(
            "(def blk (move (box 6 6 6) 3 3 3))
(study s (shape blk) (elastic (E 1000MPa) (nu 0))
  (mirror mz z 0) (fix fx (- x {t}) (dofs x) (support)) (fix fy (- y {t}) (dofs y) (support))
  (load px (pressure -10MPa) (region (face blk (normal 1 0 0)))) (load py (pressure -7MPa) (region (face blk (normal 0 1 0)))) (res 1))"
        );
        let truth = ((10.0f64 * (6.0 - t)).powi(2) + (7.0f64 * (6.0 - t)).powi(2)).sqrt() / 1000.0;
        let v = solve(&two, "s", 1.0).max_nodal().unwrap().value;
        assert!((v - truth).abs() < 1e-5 * truth, "two layers t={t}: {v} against {truth}");
    }
    let src = "(def blk (move (box 6 6 6) 3 3 3))
(study s (shape blk) (elastic (E 1000MPa) (nu 0))
  (mirror mz z 0) (mirror my y 0) (fix fx (- x 0.02) (dofs x) (support))
  (load px (pressure -10MPa) (region (face blk (normal 1 0 0)))) (load py (pressure -7MPa) (region (face blk (normal 0 1 0)))) (res 0.5))
(require d (max-displacement s < 1000mm))";
    let sol = solve(src, "s", 1.0);
    let ux_far = sol.value_at([5.999, 5.999, 3.0]).unwrap()[0];
    let ux_layer = sol.value_at([0.001, 5.999, 3.0]).unwrap()[0];
    assert!((ux_far - 0.05979).abs() < 1e-5 * 0.05979, "ux_far {ux_far} against 0.05979");
    assert!((ux_layer - -0.00019).abs() < 1e-6, "ux_layer {ux_layer} against -0.00019");
    let truth = ((10.0f64 * 5.98).powi(2) + (7.0f64 * 6.0).powi(2)).sqrt() / 1000.0;
    let (v, lo, hi) = claim_band(&checks(src).remove(0).1).unwrap();
    assert!(lo <= truth && truth <= hi && (v - truth).abs() < 1e-4 * truth, "{v} in [{lo}, {hi}] against {truth}");
}

#[test]
fn a_cubes_far_corner_reads_its_peak_however_its_faces_are_held() {
    let cube = |holds: &str| {
        format!(
            "(def blk (move (box 6 6 6) 3 3 3))
(study s (shape blk) (elastic (E 1000MPa) (nu 0))
  {holds}
  (load px (pressure -10MPa) (region (face blk (normal 1 0 0))))
  (load py (pressure -7MPa) (region (face blk (normal 0 1 0))))
  (load pz (pressure -4MPa) (region (face blk (normal 0 0 1)))) (res 0.5))
(require d (max-displacement s < 1000mm))"
        )
    };
    for (holds, truth) in [
        ("(fix fx (- x 0.02) (dofs x) (support)) (fix fy (- y 0.02) (dofs y) (support)) (fix fz (- z 0.02) (dofs z) (support))", 0.0768145),
        ("(mirror mx x 0) (mirror my y 0) (mirror mz z 0)", 0.0770714),
    ] {
        let (v, lo, hi) = claim_band(&checks(&cube(holds)).remove(0).1).unwrap();
        assert!(lo <= truth && truth <= hi && (v - truth).abs() < 1e-4 * truth, "{holds}: {v} in [{lo}, {hi}] against {truth}");
    }
}

#[test]
fn a_pulled_bars_compliance_holds_wherever_its_sides_fall_in_the_cells() {
    let src = "(def bar (move (box 20 2 2) 10 -0.95 -0.95))
(study s (shape bar) (elastic (E 1000MPa) (nu 0))
  (fix wall (- x 1.4))
  (load tip (pressure -10MPa) (region (face bar (normal 1 0 0)))) (res 0.5))
(require c (compliance s < 1e9N*mm))";
    let (v, lo, hi) = claim_band(&checks(src).remove(0).1).unwrap();
    assert!(lo <= 7.44 && 7.44 <= hi, "{v} in [{lo}, {hi}] against 7.44");
}

#[test]
fn a_bars_edges_hold_their_material_wherever_they_fall_in_the_cells() {
    for (y, z) in [(0.1, 0.1), (0.2, 0.2), (0.25, 0.25), (0.05, 0.0)] {
        let src = format!(
            "(def bar (move (box 20 2 2) 10 {} {}))
(study s (shape bar) (elastic (E 1000MPa) (nu 0))
  (fix wall (- x 1.4))
  (load tip (pressure -10MPa) (region (face bar (normal 1 0 0)))))",
            y - 1.0,
            z - 1.0
        );
        let v = solve(&src, "s", 0.5).report.volume;
        assert!((v / 80.0 - 1.0).abs() < 1e-9, "sides {y}, {z} past: {v} mm^3 for 80");
    }
}

#[test]
fn a_pressed_faces_edge_moves_with_its_middle() {
    let src = "(def bar (move (box 20 4 4) 10 0 0))
(study s (shape bar) (elastic (E 1000MPa) (nu 0))
  (fix wall (- x 1.2))
  (load tip (pressure -10MPa) (region (face bar (normal 1 0 0)))))";
    for res in [0.3, 0.6] {
        let s = solve(src, "s", res);
        let (edge, middle) = (s.max_nodal().unwrap().value, s.value_at([19.99, 0.0, 0.0]).unwrap()[0] * 18.8 / 18.79);
        assert!((edge / middle - 1.0).abs() < 1e-4 && (edge / 0.188 - 1.0).abs() < 5e-5, "cells of {res}: {edge} at the edge, {middle} in the middle, for 0.188");
    }
}

#[test]
fn the_smoothers_estimate_reaches_what_a_few_cells_carry() {
    let src = "(body b (shape (move (box 20 2 2) 10 0 0)))
(study s (shape (shape-of b)) (elastic (E 68900MPa) (nu 0.33))
  (fix wall (- (len2 x z) 1.37)) (load tip (force 0 0 -10N) (region (- 19.5 x))))";
    let n = solve(src, "s", 0.5).report.iterations;
    assert!(n <= 16, "{n} iterations");
    let sliver = "(def bar (move (box 20 2 2) 10 0 0))
(study s (shape bar) (elastic (E 1000MPa) (nu 0.3))
  (fix fx (- x 1.199999) (dofs x) (support))
  (fix fy (- 1.2 x) (dofs y) (support))
  (fix fz (- x 1.2) (dofs z) (support))
  (load tip (pressure -10MPa) (region (face bar (normal 1 0 0)))))";
    let sol = solve(sliver, "s", 0.3);
    assert!(sol.report.converged && sol.report.iterations <= 25, "{} iterations", sol.report.iterations);
}

#[test]
fn a_pressure_lands_whole_on_a_face_whose_edge_cells_are_thin() {
    let src = "(def bar (move (box 20 2 2) 10 -0.95 -0.95))
(study s (shape bar) (elastic (E 1000MPa) (nu 0))
  (fix wall (- x 1.4))
  (load tip (pressure -10MPa) (region (face bar (normal 1 0 0)))))";
    let f = solve(src, "s", 0.25).report.applied[0].1[0].abs();
    assert!((f / 40.0 - 1.0).abs() < 5e-5, "{f} N for 40");
}

#[test]
fn a_face_crossing_a_cells_plane_reads_alike_either_side() {
    for d in [-0.005, 0.0, 0.001, 0.005, 0.01, 0.014, 0.016, 0.02] {
        let src = format!(
            "(def bar (max (- (abs (- x 10)) 10) (- (abs y) 1) (- z {}) (- -1 z)))
(study s (shape bar) (elastic (E 1000MPa) (nu 0))
  (fix wall (- x 1.5))
  (load tip (pressure -10MPa) (region (- 19.999 x))))",
            1.0 + d
        );
        let v = solve(&src, "s", 0.5).max_nodal().unwrap().value;
        assert!((v / 0.185 - 1.0).abs() < 1e-3, "top face {d} past the plane: {v} for 0.185");
    }
}

#[test]
fn a_column_buckles_alike_as_its_side_crosses_a_cells_plane() {
    let factor = |d: f64| {
        let src = format!(
            "(def bar (max (- 0 x) (- x 20) (- -1 y) (- y {}) (- -1 z) (- z 1)))
(study s (shape bar) (elastic (E 1000MPa) (nu 0.3))
  (fix wall (- x 1.4))
  (load tip (force -1N 0 0) (region (- 19.5 x))))",
            1.0 + d
        );
        solve(&src, "s", 0.5).report.buckle.expect("a buckling analysis").factor
    };
    let (on, sliver, kept) = (factor(0.0), factor(0.005), factor(0.016));
    let by_width = on + (kept - on) * 0.005 / 0.016;
    assert!((sliver / by_width - 1.0).abs() < 5e-4, "{sliver} with the side 0.005 past, {by_width} by its width ({on} on the plane, {kept} at 0.016)");
}

#[test]
fn a_pressed_end_takes_no_force_sideways() {
    let src = "(def bar (max (- 0 x) (- x 20) (- -1 y) (- y 1.012) (- -1 z) (- z 1)))
(study s (shape bar) (elastic (E 1000MPa) (nu 0))
  (fix wall (- x 1.4))
  (load tip (pressure -10MPa) (region (face bar (normal 1 0 0)))))";
    let s = solve(src, "s", 0.5);
    let (f, v) = (s.report.applied[0].1, s.max_nodal().unwrap().value);
    assert!(f[1].abs() < 1e-9 * f[0].abs() && f[2].abs() < 1e-9 * f[0].abs(), "{f:?}");
    assert!((v / 0.186 - 1.0).abs() < 2e-4, "{v} for 0.186");
}

#[test]
fn a_bars_weight_is_its_fixs_to_carry_slivers_and_all() {
    let src = "(def bar (max (- (abs (- x 10)) 10) (- (abs y) 1.01) (- z 1.01) (- -1 z)))
(study s (shape bar) (elastic (E 1000MPa) (nu 0) (density 2000kg/m3))
  (fix wall (- x 1.5))
  (gravity 0 0 -9.81m/s2))";
    let s = solve(src, "s", 0.5);
    let (weight, carried) = (2000e-9 * 9.81 * 20.0 * 2.02 * 2.01, s.report.reactions.iter().find(|r| r.0 == "wall").unwrap().1[2]);
    assert!((carried / weight - 1.0).abs() < 1e-8, "{carried} N carried of {weight}");
}

#[test]
fn a_pressure_on_a_wedges_faces_lands_whole() {
    let src = "(def part (max (- 0 y) (- (* 0.984807753012208 y) (* 0.17364817766693033 x)) (- x 8) (- (abs z) 1.5)))
(study s (shape part) (elastic (E 1000MPa) (nu 0.3))
  (fix wall (- 7 x))
  (load slope (pressure 1MPa) (region (face part (normal -0.17364817766693033 0.984807753012208 0))))
  (load base (pressure 1MPa) (region (face part (normal 0 -1 0)))))";
    let sol = solve(src, "s", 0.5);
    let f = sol.report.applied.iter().find(|a| a.0 == "base").unwrap().1[1];
    assert!((f / 24.0 - 1.0).abs() < 1e-3, "{f} N for 24");
    let check = |sol: &sim::Solution, load: &str, want: [f64; 3]| {
        let f = sol.report.applied.iter().find(|a| a.0 == load).unwrap().1;
        for d in 0..3 {
            assert!((f[d] - want[d]).abs() < 1e-3, "{load}: {f:?} N for {want:?}");
        }
    };
    check(&sol, "slope", [24.0 * 10.0f64.to_radians().tan(), -24.0, 0.0]);

    let src = "(def part (max (- 0.03 y) (- (* 0.8660254037844386 (- y 0.03)) (* 0.5 (- x 0.07))) (- x 8.07) (- (abs (- z 1.61)) 1.5)))
(study s (shape part) (elastic (E 1000MPa) (nu 0.3))
  (fix wall (- 7 x))
  (load slope (pressure 1MPa) (region (face part (normal -0.5 0.8660254037844386 0))))
  (load base (pressure 1MPa) (region (face part (normal 0 -1 0)))))";
    let sol = solve(src, "s", 0.5);
    check(&sol, "base", [0.0, 24.0, 0.0]);
    check(&sol, "slope", [24.0 * 30.0f64.to_radians().tan(), -24.0, 0.0]);

    let src = "(def part (max (- 0.03 x) (- 0.07 y) (- 0.11 z) (- (* 0.5773502691896258 (+ x y z)) 3.5853451716676)))
(study s (shape part) (elastic (E 1000MPa) (nu 0.3))
  (fix wall (- (len3 x y z) 1.5))
  (load slope (pressure 1MPa) (region (face part (normal 0.5773502691896258 0.5773502691896258 0.5773502691896258)))))";
    check(&solve(src, "s", 0.5), "slope", [-18.0; 3]);
}

#[test]
fn a_round_bars_material_is_its_own() {
    let src = "(def part (max (- (len2 (- y 0.21) (- z 0.07)) 1.03) (- (abs (- x 5.03)) 5)))
(study s (shape part) (heat (k 0.2W/m/K)) (temperature cold (- x 0.4) 20degC)
  (source q (power 0.01W) (region (- x 1000))))";
    let (v, truth) = (solve(src, "s", 0.5).report.volume, std::f64::consts::PI * 1.03 * 1.03 * 10.0);
    assert!((v / truth - 1.0).abs() < 5e-4, "{v} mm^3 for {truth}");
}

fn warmed(shape: &str, cold: f64) -> String {
    format!(
        "(def part {shape})
(study s (shape part) (heat (k 0.2W/m/K)) (temperature cold (- x {cold}) 20degC)
  (source q (power 0.01W) (region (- x 1000))))"
    )
}

fn material_off(src: &str, res: f64, truth: f64) -> (f64, f64) {
    let r = solve(src, "s", res).report;
    assert_eq!(r.cells_refined, 0, "cells split");
    (r.volume / truth - 1.0, (r.volume + r.sliver_volume) / truth - 1.0)
}

#[test]
fn a_curved_parts_material_is_its_own_wherever_it_lies_in_the_cells() {
    let pi = std::f64::consts::PI;
    for (dx, dy, dz) in [(0.21, 0.07, 0.13), (0.03, 0.26, 0.41), (0.37, 0.44, 0.02)] {
        let parts = [
            ("a ball", format!("(move (sphere 3.07) {} {dy} {dz})", 3.0 + dx), 4.0 / 3.0 * pi * 3.07f64.powi(3)),
            ("a cylinder", format!("(move (cylinder-x 3.07 10) {} {dy} {dz})", 5.0 + dx), pi * 3.07 * 3.07 * 10.0),
            ("a rod", format!("(move (cylinder-x 1.03 10) {} {dy} {dz})", 5.0 + dx), pi * 1.03 * 1.03 * 10.0),
            (
                "a plate with a hole",
                format!("(subtract (move (box 10 6 2) {} {dy} {dz}) (move (cylinder-z 1.53 10) {} 0.3 0))", 5.0 + dx, 5.4 + dx),
                120.0 - pi * 1.53 * 1.53 * 2.0,
            ),
        ];
        for (name, shape, truth) in parts {
            let (held, all) = material_off(&warmed(&shape, 0.4 + dx), 0.5, truth);
            assert!(all.abs() < 5e-5 && held.abs() < 5e-4, "{name} at {dx} {dy} {dz}: {all:e} with what is left out, {held:e} without");
        }
    }
}

#[test]
fn a_flat_parts_material_is_its_own_at_any_tilt() {
    let parts = [
        ("a box off the planes", "(move (box 6 4 3) 3.21 0.07 0.13)", 72.0, 1e-9),
        ("a box turned about z", "(rotate-z (move (box 20 2 2) 10 0 0) 30)", 80.0, 2e-5),
        ("a box turned about z and x", "(rotate-x (rotate-z (move (box 20 2 2) 10.03 0.11 0.07) 30) 20)", 80.0, 2e-5),
    ];
    for (name, shape, truth, bound) in parts {
        for res in [0.5, 0.25] {
            let (held, all) = material_off(&warmed(shape, 0.6), res, truth);
            assert!(all.abs() < bound && held.abs() < 5e-4, "{name} on {res} mm cells: {all:e} with what is left out, {held:e} without");
        }
    }
}

#[test]
fn a_sheets_feather_lying_flush_on_a_plate_is_no_glued_gap() {
    let src = "(def sheets (redistance (max (move (box 7.8 9.6 7.8) -17.1 -8.1 -15.1) (gyroid 12)) (res 0.3)))
(def plates (max (box 36 36 36) (- 16 (abs z))))
(def piece (max (min (lattice-fill (box 36 36 32) sheets 1.5) plates) (move (box 2 3 3.5) -17 -8 -16.25)))
(study s (shape piece) (elastic (E 1700MPa) (nu 0.4) (density 1000kg/m3))
  (fix bottom (- z -17)) (gravity 0 0 -9.81m/s2))";
    let r = solve(src, "s", 0.5).report;
    assert!(r.cells_refined > 0 && !r.warnings.iter().any(|w| w.contains("glued shut")), "{:?}", r.warnings);
}

#[test]
fn a_bars_material_is_all_counted_where_its_edge_cell_is_a_sliver() {
    let src = "(def bar (move (box 20 2 2) 10 -0.9 -0.95))
(study s (shape bar) (elastic (E 1000MPa) (nu 0))
  (fix wall (- x 1.4))
  (load tip (pressure -10MPa) (region (face bar (normal 1 0 0)))))";
    let v = solve(src, "s", 0.5).report.volume;
    assert!((v / 80.0 - 1.0).abs() < 1e-6, "{v} mm^3 for 80");
}

const SLIVER_END: &str = "(def bar (move (box 10.014 2 2) 5.007 0 0))
(study s (shape bar) (elastic (E 1000MPa) (nu 0))
  (fix base (- x 0.1)) (fix top (- 10.004 x) (dofs x) (move 0.001 0 0)))";

#[test]
fn a_prescribed_move_entirely_in_a_sliver_loads_the_bar() {
    let s = solve(SLIVER_END, "s", 0.5);
    let want = 1000.0 * 4.0 * 0.001 / (10.004 - 0.1);
    let r = &s.report.reactions;
    assert!((r[1].1[0] / want - 1.0).abs() < 1e-4 && imbalance(&s) < 1e-7, "{r:?} against {want} N");
    assert!((s.report.volume - 40.056).abs() < 1e-9 && s.report.sliver_volume < 1e-9);

    let conflict = SLIVER_END.strip_suffix(')').unwrap().to_owned() + " (fix other (- 10.008 x) (dofs x) (move 0.002 0 0)))";
    let err = solve_err(&conflict, Some(0.5));
    assert!(err.contains("contradict") && err.contains("'top'") && err.contains("'other'"), "{err}");
}

#[test]
fn a_temperature_in_a_sliver_conducts_from_its_actual_edge() {
    let src = "(def bar (move (box 10.014 2 2) 5.007 0 0))
(study s (shape bar) (heat (k 100W/m/K))
  (temperature cold (- x 0.1) 20degC)
  (temperature hot (- 10.004 x) 120degC))";
    let s = solve(src, "s", 0.5);
    let want = 0.1 * 4.0 * 100.0 / (10.004 - 0.1);
    let r = &s.report.reactions;
    assert!((r[1].1[0] / want - 1.0).abs() < 1e-4 && imbalance(&s) < 1e-7, "{r:?} against {want} W");
    assert!((s.report.volume - 40.056).abs() < 1e-9 && s.report.sliver_volume < 1e-9);

    let film = src.replace("(temperature hot (- 10.004 x) 120degC)", "(convection tip (face bar (normal 1 0 0)) (coefficient 1000W/m2/K) (ambient 120degC))");
    let s = solve(&film, "s", 0.5);
    let area = s.report.fix_footprints[1].as_ref().unwrap().area;
    assert!((area / 4.0 - 1.0).abs() < 0.005, "{area} mm² against 4");
    let want = 100.0 / ((10.014 - 0.1) / (0.1 * 4.0) + 1.0 / (0.001 * area));
    let r = &s.report.reactions;
    assert!((r[1].1[0] / want - 1.0).abs() < 1e-4 && imbalance(&s) < 1e-7, "{r:?} against {want} W");
    assert!((s.report.volume - 40.056).abs() < 1e-9 && s.report.sliver_volume < 1e-9);
}

#[test]
fn a_free_flank_sliver_beside_a_clamp_can_carry_its_own_load() {
    let src = "(def bar (move (box 10 2.014 2) 5 1.007 1))
(study s (shape bar) (elastic (E 1000MPa) (nu 0))
  (fix wall (max (- x 0.4) (- y 2)))
  (load flank (force 0 0.1N 0) (region (max (- x 0.3) (- 2 y)))))";
    let s = solve(src, "s", 0.5);
    assert!((s.report.volume - 40.28).abs() < 1e-9 && (s.report.clamped_volume - 1.6).abs() < 1e-9, "{:?}", s.report);
    assert!(s.value_at([0.25, 2.007, 1.0]).unwrap()[1] > 0.0);
    assert!(imbalance(&s) < 1e-7);
}

#[test]
fn a_guide_leaves_the_sliver_beyond_it_free_to_carry_axial_load() {
    let src = "(def bar (move (box 10 2.014 2) 5 1.007 1))
(study s (shape bar) (elastic (E 1000MPa) (nu 0))
  (fix wall (- x 1.4)) (fix guide (- y 2) (dofs y) (support))
  (load tip (pressure -1MPa) (region (face bar (normal 1 0 0)))))";
    let s = solve(src, "s", 0.5);
    assert!((s.report.volume - 40.28).abs() < 1e-9 && s.report.sliver_volume < 1e-9, "{:?}", s.report);
    assert!(!s.report.incomplete.iter().any(|e| matches!(e, ink_sim::Incomplete::Held(_))), "{:?}", s.report.incomplete);
    let u = s.value_at([9.0, 1.0, 1.0]).unwrap()[0];
    assert!((u / 0.0076 - 1.0).abs() < 0.002, "axial displacement {u}");
}

#[test]
fn a_volume_guide_stays_bounded_as_its_free_flank_thins() {
    let bar = |eps: f64, nu: f64, elastic: &str, wall: f64, rest: &str| {
        format!(
            "(def bar (move (box 10 {} 2) 5 {} 1))
(study s (shape bar) (elastic (E {elastic}) (nu {nu}) (density 7850kg/m3))
  (fix wall (- x {wall})) (fix guide (- y 2) (dofs y) (support))
  {rest} (res 0.5))",
            2.0 + eps,
            1.0 + eps / 2.0
        )
    };
    for nu in [0.0, 0.3] {
        let static_bar = |eps| bar(eps, nu, "1000MPa", 1.4, "(load tip (pressure -1MPa) (region (face bar (normal 1 0 0))))");
        let modes = |eps| bar(eps, nu, "200000MPa", 0.4, "(modes 3)");
        let displacement = |s: &sim::Solution| s.value_at([9.0, 1.0, 1.0]).unwrap()[0];
        let want_u = displacement(&solve(&static_bar(0.0), "s", 0.5));
        let want_hz = hz(&solve(&modes(0.0), "s", 0.5));
        for eps in [0.014, 3e-8, 1e-9, 3e-10, 1e-11] {
            let s = solve(&static_bar(eps), "s", 0.5);
            let got = displacement(&s);
            assert!((got / want_u - 1.0).abs() < 0.002, "nu {nu}, eps {eps}: {got} mm vs {want_u} mm");
            let modal = solve(&modes(eps), "s", 0.5);
            let got = hz(&modal);
            assert_eq!(got.len(), 3);
            assert!(got.iter().zip(&want_hz).all(|(a, b)| (a / b - 1.0).abs() < 0.002), "nu {nu}, eps {eps}: {got:?} Hz vs {want_hz:?} Hz");
            let volume = 40.0 + 20.0 * eps;
            for r in [&s.report, &modal.report] {
                assert!((r.volume - volume).abs() < 1e-10 && r.sliver_volume < 1e-10, "nu {nu}, eps {eps}: {} mm³ vs {volume}, dropped {}", r.volume, r.sliver_volume);
            }
        }
    }
}

#[test]
fn an_angled_volume_guide_converges_as_its_free_flank_thins() {
    for (angle, eps, want) in [(7.0_f64, 1e-3, None), (15.0, 1e-4, Some(0.05278)), (15.0, 1e-8, Some(0.05278)), (15.0, 1e-12, Some(0.05278))] {
        let (sin, cos) = angle.to_radians().sin_cos();
        let src = format!(
            "(def bar (rotate-z (move (box 10 {} 2) 5 {} 1) {angle}))
(study s (shape bar) (elastic (E 1000MPa) (nu 0.3))
  (fix wall (- (+ (* x {cos}) (* y {sin})) 1.4))
  (fix guide (- (- (* y {cos}) (* x {sin})) 2) (dofs x y) (support))
  (load tip (force 0 0 10N) (region (- 9 (+ (* x {cos}) (* y {sin}))))) (res 0.5))",
            2.0 + eps,
            1.0 + eps / 2.0
        );
        let sol = try_solve(&src, "s", Some(0.5)).unwrap_or_else(|e| panic!("{angle}°, eps {eps}: {e:?}"));
        assert!(sol.report.converged, "{angle}°, eps {eps}: {:?}", sol.report);
        let got = sol.max_nodal().unwrap().value;
        assert!(got.is_finite() && got > 0.0, "{angle}°, eps {eps}: {got} mm");
        if let Some(want) = want {
            assert!((got - want).abs() < 0.00015, "{angle}°, eps {eps}: {got} mm against {want} mm");
        }
    }
}

#[test]
fn a_sliver_of_another_material_is_kept_on_its_own_field() {
    let src = "(def bar (move (box 10 2.014 2) 5 1.007 1))
(study s (shape bar) (elastic (E (select (- y 2) 1000MPa 1500MPa)) (nu 0))
  (fix wall (- x 0.4)) (load tip (force 1N 0 0) (region (- 9.5 x))))";
    let s = solve(src, "s", 0.5);
    assert!((s.report.volume - 40.28).abs() < 1e-9 && s.report.sliver_volume < 1e-12, "{:?}", s.report);
    let (inner, flank) = (1000.0 * 4.0, 1500.0 * 0.028);
    let (want, centroid) = (8.6 / (inner + flank), (inner * 1.0 + flank * 2.007) / (inner + flank));
    let u = s.value_at([9.0, centroid, 1.0]).unwrap()[0];
    assert!((u / want - 1.0).abs() < 2e-4 && imbalance(&s) < 1e-7, "{u} mm against {want}; imbalance {}", imbalance(&s));
}

#[test]
fn a_sliver_of_another_material_carries_what_acts_on_its_face() {
    let bar = "(def bar (move (box 10 2.014 2) 5 1.007 1))";
    let pressed = format!(
        "{bar}
(study s (shape bar) (elastic (E (select (- y 2) 1000MPa 1500MPa)) (nu 0))
  (fix wall (- x 0.4)) (load tip (pressure -1MPa) (region (face bar (normal 1 0 0)))))"
    );
    let s = solve(&pressed, "s", 0.5);
    let wall = s.report.reactions[0].1[0];
    assert!((wall / -4.028 - 1.0).abs() < 1e-6 && imbalance(&s) < 1e-7, "{wall} N against -4.028");
    let (inner, flank) = (1000.0 * 4.0, 1500.0 * 0.028);
    let (want, centroid) = (8.6 * 4.028 / (inner + flank), (inner * 1.0 + flank * 2.007) / (inner + flank));
    let u = s.value_at([9.0, centroid, 1.0]).unwrap()[0];
    assert!((u / want - 1.0).abs() < 1e-3, "{u} mm against {want}");
    let heated = format!(
        "{bar}
(study s (shape bar) (heat (k (select (- y 2) 0.1W/m/K 0.2W/m/K)))
  (temperature cold (- x 0.4) 20degC) (source q (power 0.001W) (region (- 9.5 x))))"
    );
    let s = solve(&heated, "s", 0.5);
    assert!((s.report.volume - 40.28).abs() < 1e-9 && s.report.sliver_volume < 1e-12, "{:?}", s.report);
    let want = 8.6 * 0.001 / (1e-4 * 4.0 + 2e-4 * 0.028);
    for y in [1.0, 2.007] {
        let rise = s.value_at([9.0, y, 1.0]).unwrap()[0] - 20.0;
        assert!((rise / want - 1.0).abs() < 1e-3, "y {y}: {rise} K against {want}");
    }
    assert!((s.report.reactions[0].1[0] / -0.001 - 1.0).abs() < 1e-6, "{:?}", s.report.reactions);
}

#[test]
fn a_sliver_beside_another_piece_in_its_cell_keeps_to_its_own_material() {
    let src = "(def a (move (box 10 2.0015 2) 5 1.00075 1))
(def b (move (box 10 2 2) 5 3.04 1))
(study s (shape (min a b)) (elastic (E 1000MPa) (nu 0))
  (fix wa (max (- x 0.4) (- y 2.02))) (fix wb (max (- x 0.4) (- 2.02 y)))
  (load pa (force 1N 0 0) (region (max (- 9.5 x) (- y 2.02))))
  (load pb (force 2N 0 0) (region (max (- 9.5 x) (- 2.02 y)))))";
    let s = solve(src, "s", 0.5);
    assert!((s.report.volume - 80.03).abs() < 1e-9 && s.report.sliver_volume < 1e-12, "{:?}", s.report);
    let r = &s.report.reactions;
    assert!((r[0].1[0] + 1.0).abs() < 1e-6 && (r[1].1[0] + 2.0).abs() < 1e-6 && imbalance(&s) < 1e-7, "{r:?}");
    let (a, b) = (8.6 / 4003.0, 2.0 * 8.6 / 4000.0);
    for (y, want) in [(1.0, a), (2.001, a), (3.0, b), (2.05, b)] {
        let u = s.value_at([9.0, y, 1.0]).unwrap()[0];
        assert!((u / want - 1.0).abs() < 1e-2, "y {y}: {u} mm against {want}");
    }
}

#[test]
fn a_sliver_beside_a_coarser_cell_is_kept() {
    let src = "(def bar (min (move (box 10 2.005 2) 5 1.0025 1) (move (box 0.1 1 2) 5.05 2.5 1)))
(study s (shape bar) (elastic (E 1000MPa) (nu 0))
  (fix wall (- x 0.4)) (load tip (force 1N 0 0) (region (- 9.5 x))))";
    let s = solve(src, "s", 0.5);
    assert!(s.report.refine_depth > 0, "{:?}", s.report);
    assert!((s.report.volume - 40.299).abs() < 1e-5 && s.report.sliver_volume < 1e-12, "{:?}", s.report);
    let u = s.value_at([9.0, 1.0025, 1.0]).unwrap()[0];
    assert!((u / (8.6 / 4010.0) - 1.0).abs() < 1e-3 && imbalance(&s) < 1e-7, "{u} mm against {}", 8.6 / 4010.0);
}

#[test]
fn a_sliver_reads_no_hold_across_a_gap() {
    let bars = |pull: &str| {
        format!(
            "(def a (move (box 10 2.0015 2) 5 1.00075 1))
(def b (move (box 10 2 2) 5 3.04 1))
(study s (shape (min a b)) (elastic (E 1000MPa) (nu 0))
  (fix wa (max (- x 0.435) (- y 2.02))) (fix wb (max (- 9.5 x) (- 2.02 y)))
  (load pa (force 1N 0 0) (region (max (- 9.5 x) (- y 2.02))))
  (load pb (force -{pull}N 0 0) (region (max (- x 0.4) (- 2.02 y)))))"
        )
    };
    let (gently, hard) = (solve(&bars("2"), "s", 0.5), solve(&bars("2000"), "s", 0.5));
    assert!((gently.report.volume - 80.03).abs() < 1e-9 && gently.report.sliver_volume < 1e-12, "{:?}", gently.report);
    for p in [[0.44, 2.001, 1.0], [0.6, 2.001, 1.0], [9.0, 1.0, 1.0], [9.0, 2.001, 1.0]] {
        let (a, b) = (gently.value_at(p).unwrap(), hard.value_at(p).unwrap());
        assert!((0..3).all(|d| (a[d] - b[d]).abs() < 1e-9 * 2.2e-3), "at {p:?}: {a:?} and {b:?}");
    }
    assert!((hard.report.reactions[0].1[0] + 1.0).abs() < 1e-6, "{:?}", hard.report.reactions);
}

#[test]
fn a_sliver_of_another_material_is_held_at_its_own_stiffness() {
    let bar = "(def bar (move (box 10 2.014 2) 5 1.007 1))";
    let pulled = format!(
        "{bar}
(study s (shape bar) (elastic (E (select (- y 2) 1000MPa 200000MPa)) (nu 0))
  (fix wall (- x 0.49)) (fix tip (- 9.5 x) (move 0.001 0 0)))"
    );
    let s = solve(&pulled, "s", 0.5);
    let (want, wall) = (0.001 * (1000.0 * 4.0 + 200000.0 * 0.028) / 9.01, s.report.reactions[0].1[0]);
    assert!((wall / -want - 1.0).abs() < 5e-3, "{wall} N against -{want}");
    let heated = format!(
        "{bar}
(study s (shape bar) (heat (k (select (- y 2) 0.2W/m/K 400W/m/K)))
  (temperature cold (- x 0.49) 20degC) (temperature hot (- 9.5 x) 30degC))"
    );
    let s = solve(&heated, "s", 0.5);
    let (want, cold) = (10.0 * (2e-4 * 4.0 + 0.4 * 0.028) / 9.01, s.report.reactions[0].1[0]);
    assert!((cold / -want - 1.0).abs() < 5e-3, "{cold} W against -{want}");
}

#[test]
fn a_sliver_on_a_mirror_is_held_on_it() {
    let src = "(def bar (move (box 10 2.014 2) 5 1.007 1))
(study s (shape bar) (elastic (E (select (- y 2) 1000MPa 200000MPa)) (nu 0.3))
  (mirror mz z 0) (fix wall (- x 0.4)) (load tip (force 0 0 -1N) (region (- 9.5 x))))";
    let s = solve(src, "s", 0.5);
    let w = s.value_at([9.0, 2.007, 0.0]).unwrap()[2];
    assert!(w.abs() < 1e-9 && imbalance(&s) < 1e-9, "{w} mm off the plane");
}

#[test]
fn a_slivers_weight_and_stiffness_are_its_materials() {
    let bar = "(def bar (move (box 10 2.014 2) 5 1.007 1))";
    let weighed = format!(
        "{bar}
(study s (shape bar) (elastic (E 1000MPa) (nu 0) (density (select (- y 2.03) 1000kg/m3 1000000kg/m3)))
  (fix wall (- x 0.4)) (gravity 9.81m/s2 0 0))"
    );
    let s = solve(&weighed, "s", 0.5);
    let (want, body) = (40.28e-9 * 1000.0 * 9.81, s.report.applied[0].1[0]);
    assert!((body / want - 1.0).abs() < 1e-9 && imbalance(&s) < 1e-9, "{body} N against {want}");
    let pulled = format!(
        "{bar}
(study s (shape bar) (elastic (E (select (- y 2) 1000MPa (select (- y 2.03) 1500MPa 100000MPa))) (nu 0))
  (fix wall (- x 0.4)) (load tip (force 1N 0 0) (region (- 9.5 x))))"
    );
    let s = solve(&pulled, "s", 0.5);
    let (inner, flank) = (1000.0 * 4.0, 1500.0 * 0.028);
    let (want, centroid) = (8.6 / (inner + flank), (inner * 1.0 + flank * 2.007) / (inner + flank));
    let u = s.value_at([9.0, centroid, 1.0]).unwrap()[0];
    assert!((u / want - 1.0).abs() < 2e-4, "{u} mm against {want}");
}

#[test]
fn a_lips_weight_beyond_a_hold_is_that_holds() {
    let bar = |fixes: &str, g: &str| {
        format!(
            "(def bar (move (box 10.014 2 2) 5.007 1 1))
(study s (shape bar) (elastic (E 1000MPa) (nu 0) (density 1000kg/m3))
  {fixes} (gravity {g}))"
        )
    };
    let wall = "(fix wall (max (- 8 x) (- x 10)))";
    let w = 40.056e-9 * 1000.0 * 9.81;
    let s = solve(&bar(wall, "9.81m/s2 0 0"), "s", 0.5);
    let body = s.report.applied[0].1[0];
    assert!((body / w - 1.0).abs() < 1e-9 && imbalance(&s) < 1e-9, "{body} N against {w}; {:?}", s.report.reactions);
    let s = solve(&bar(wall, "0 -9.81m/s2 0"), "s", 0.5);
    let turn = s.report.applied_moments[0][2];
    assert!((turn / (-w * 5.007) - 1.0).abs() < 1e-9 && moment_imbalance(&s) < 1e-9, "{turn} N mm against {}", -w * 5.007);
    let s = solve(&bar("(fix low (max (- 8 x) (- x 10) (- z 1))) (fix high (max (- 8 x) (- x 10) (- 1 z)))", "9.81m/s2 0 0"), "s", 0.5);
    let (body, held) = (s.report.applied[0].1[0], -s.report.reactions.iter().map(|r| r.1[0]).sum::<f64>());
    assert!((body / w - 1.0).abs() < 1e-9 && (held / w - 1.0).abs() < 1e-9 && moment_imbalance(&s) < 1e-9, "{body} N, held {held}, against {w}");
    let s = solve(&bar(&format!("{wall} (fix guide (- 9.9 x) (dofs y))"), "0 -9.81m/s2 0"), "s", 0.5);
    let (body, guide) = (s.report.applied[0].1[1], s.report.reactions[1].1[1]);
    assert!((body / -w - 1.0).abs() < 1e-9 && imbalance(&s) < 1e-9 && moment_imbalance(&s) < 1e-9, "{body} N against -{w}; {:?}", s.report.reactions);
    assert!(guide > 0.0, "{:?}", s.report.reactions);
    let reactions = |guide: &str| solve(&bar(&format!("{wall} (fix guide {guide} (dofs y))"), "0 -9.81m/s2 0"), "s", 0.5).report.reactions;
    let (near, far) = (reactions("(- x 1)"), reactions("(min (- x 1) (- 10.02 x))"));
    for (a, b) in near.iter().zip(&far) {
        assert!((a.1[1] - b.1[1]).abs() < 1e-9 * w, "{near:?} against {far:?}");
    }
}

#[test]
fn a_hold_beside_another_material_keeps_its_edge() {
    let heated = "(def bar (move (box 10 2 2) 5 1 1))
(study s (shape bar) (heat (k (select (- x 2) 0.2W/m/K 400W/m/K)))
  (temperature cold (- x 1.999) 20degC) (source q (power 1W) (region (- 9.5 x))))";
    let s = solve(heated, "s", 0.5);
    let t = s.value_at([9.0, 1.0, 1.0]).unwrap()[0];
    assert!((t - 26.25).abs() < 0.01 && (s.report.reactions[0].1[0] + 1.0).abs() < 1e-9, "{t} C; {:?}", s.report.reactions);
    let pulled = "(def bar (move (box 10 2 2) 5 1 1))
(study s (shape bar) (elastic (E (select (- x 2) 1000MPa 200000MPa)) (nu 0))
  (fix wall (- x 1.999)) (load tip (force 1N 0 0) (region (- 9.5 x))))";
    let s = solve(pulled, "s", 0.5);
    let (u, want) = (s.value_at([9.0, 1.0, 1.0]).unwrap()[0], 2.5e-7 + 8.75e-6 + 1.25e-7);
    assert!((u / want - 1.0).abs() < 1e-3 && imbalance(&s) < 1e-9, "{u} mm against {want}");
}

#[test]
fn a_hold_beside_a_laminate_a_guide_reaches_keeps_its_edge() {
    let pulled = |guide: &str| {
        format!(
            "(def bar (move (box 10 2 2) 5 1 1))
(study s (shape bar) (elastic (E (select (- x 2) 1000MPa (select (- x 2.03) 200000MPa 100000MPa))) (nu 0))
  (fix wall (- x 1.999)) {guide} (load tip (force 1N 0 0) (region (- 9.5 x))))"
        )
    };
    let want = 2.5e-7 + 3.75e-8 + 1.7425e-5 + 1.25e-7;
    for guide in ["", "(fix guide (- 2.01 x) (dofs y))"] {
        let s = solve(&pulled(guide), "s", 0.5);
        let u = s.value_at([9.0, 1.0, 1.0]).unwrap()[0];
        assert!((u / want - 1.0).abs() < 1e-3 && imbalance(&s) < 1e-9, "{guide}: {u} mm against {want}");
    }
}

#[test]
fn a_thin_layer_of_another_material_leaves_its_claims_unknown() {
    let skin = |step: &str| {
        format!(
            "(def bar (move (box 10 2.0015 2) 5 1.00075 1))
(study s (shape bar) (heat (k (select (- y {step}) 0.2W/m/K 400W/m/K)))
  (temperature cold (- x 0.4) 20degC) (source q (power 0.01W) (region (- 9.5 x))) (res 0.5))
(require hot (max-temperature s > 100degC))"
        )
    };
    let coat = "(def slab (move (box 8 2 2) 4 1 1))
(def coat (move (box 0.005 2 2) 8.0025 1 1))
(study s (shape (min slab coat)) (heat (k (select (- x 8) 1W/m/K 0.0001W/m/K)))
  (temperature cold (- x 0.4) 20degC)
  (convection hot (face coat (normal 1 0 0)) (coefficient 100W/m2/K) (ambient 120degC)) (res 0.5))
(require cool (max-temperature s < 100degC))";
    for src in [skin("2.0001"), skin("2.0008"), coat.to_string()] {
        let c = checks(&src).remove(0).1;
        assert_eq!(c.status, ink::claims::Status::Unknown, "{c:?}");
    }
}

#[test]
fn a_guide_over_a_walls_edge_cell_leaves_the_walls_edge_where_it_is() {
    let src = "(def bar (move (box 20 2 2) 10.0 0 0))
(study s (shape bar) (elastic (E 1000MPa) (nu 0))
  (fix wall (- x 1.3))
  (fix g (- (abs (- x 1.3)) 0.3) (dofs y) (support))
  (load tip (pressure -10MPa) (region (face bar (normal 1 0 0)))))";
    let v = solve(src, "s", 0.5).max_nodal().unwrap().value;
    assert!((v / 0.187 - 1.0).abs() < 2e-3, "{v} against 0.187");
}

#[test]
fn a_wall_a_millionth_short_of_a_cell_plane_beside_a_guide_holds_its_bar() {
    for (cut, truth) in [(0.999999, 0.19), (0.996, 0.19004)] {
        let src = format!(
            "(def bar (move (box 20 2 2) 10.0 0 0))
(study s (shape bar) (elastic (E 1000MPa) (nu 0))
  (fix wall (- x {cut}))
  (fix g (- 1 x) (dofs y) (support))
  (load tip (pressure -10MPa) (region (face bar (normal 1 0 0)))))"
        );
        for res in [1.0, 0.5, 0.25] {
            let v = solve(&src, "s", res).max_nodal().unwrap().value;
            assert!((v / truth - 1.0).abs() < 2e-3, "cut {cut}, res {res}: {v} against {truth}");
        }
    }
}

#[test]
fn a_column_on_a_held_floor_band_sinks_as_its_free_height_says() {
    for t in [0.01, 0.05] {
        let study = format!(
            "(body bar (shape (move (box 3.0 3.0 3.0) 1.5 1.5 1.5)))
(study s (shape (shape-of bar)) (elastic (E 1MPa) (nu 0) (density 7850kg/m3))
  (mirror mx x 0) (mirror my y 0) (fix floor (- z {t}) (dofs z) (support)) (gravity 0 0 -9.81m/s2) (res 0.3))"
        );
        let (v, lo, hi) = claim_band(&checks(&format!("{study}\n(require sinks (max-displacement s < 1mm))")).remove(0).1).unwrap();
        let truth = 7850.0 * 9.81e-9 * (3.0f64 - t).powi(2) / 2.0;
        assert!(lo <= truth && truth <= hi && (v / truth - 1.0).abs() < 1e-6, "t {t}: {v} in [{lo}, {hi}] against {truth}");
        let s = solve(&study, "s", 0.3);
        assert!(s.report.buckle.as_ref().is_some_and(|b| b.failure.is_none()), "t {t}: {:?}", s.report.buckle);
        let (weight, floor) = (7850.0 * 9.81e-9 * 27.0, s.report.reactions.iter().find(|r| r.0 == "floor").unwrap().1[2]);
        assert!((floor / weight - 1.0).abs() < 1e-6 && imbalance(&s) < 1e-6, "t {t}: the floor carries {floor} of {weight}; imbalance {}", imbalance(&s));
    }
}

#[test]
fn a_source_over_a_band_held_at_a_temperature_heats_nothing_beyond_it() {
    for t in [0.05, 0.1] {
        let bar = |power: f64, region: &str| {
            let src = format!(
                "(body bar (shape (move (box 3 1 1) 1.5 0 0)))
(study s (shape (shape-of bar)) (heat (k 0.5W/m/K))
  (temperature cold (- x {t}) 20degC) (source q (power {power}W) (region {region})))"
            );
            let s = solve(&src, "s", 0.3);
            (s.max_nodal().unwrap().value, s.report.reactions.iter().find(|r| r.0 == "cold").unwrap().1[0])
        };
        let (all, off) = (bar(0.01, "-1"), bar(0.01 * (3.0 - t) / 3.0, &format!("(- {t} x)")));
        let rise = 0.01 / 3.0 * (3.0 - t).powi(2) / (2.0 * 0.0005);
        assert!(((all.0 - off.0) / rise).abs() < 1e-6, "t {t}: {} heated all through, {} with the band left out", all.0, off.0);
        assert!((all.1 / -0.01 - 1.0).abs() < 1e-9, "t {t}: the fix takes {} W of 0.01", all.1);
    }
}

fn moment_imbalance(s: &sim::Solution) -> f64 {
    rel_imbalance(s.report.applied_moments.iter().chain(&s.report.reaction_moments).copied())
}

fn pressed_by_a_clamp(shape: &str, fix: &str, region: &str) -> sim::Solution {
    let src = format!(
        "(body b (shape {shape}))
(study s (shape (shape-of b)) (elastic (E 1MPa) (nu 0))
  (fix floor {fix}) (load side (pressure 0.001MPa) (region {region})))"
    );
    solve(&src, "s", 0.3)
}

#[test]
fn a_load_on_material_a_clamp_holds_still_moves_nothing() {
    let bar = |fix: &str, load: &str, region: &str| {
        let src = format!(
            "(body b (shape (move (box 10 2 2) 5 0.13 -0.07)))
(study s (shape (shape-of b)) (elastic (E 1MPa) (nu 0))
  (fix wall {fix}) (load push {load} (region {region})))"
        );
        solve(&src, "s", 0.5)
    };
    for load in ["(force 0 0 1N)", "(torque 1N*mm 0 0)"] {
        let moved = bar("(- x 0.8)", load, "(max (- 0.8 x) (- x 1.4))").max_nodal().unwrap().value;
        for (fix, region) in [("(- x 0.8)", "(- x 0.6)"), ("(- x 0.62)", "(- x 0.6)")] {
            let s = bar(fix, load, region);
            let r = &s.report;
            let balance = |a: [f64; 3], b: [f64; 3]| (0..3).all(|d| (a[d] + b[d]).abs() < 1e-9);
            assert!(s.max_nodal().unwrap().value < 1e-12 * moved, "{load} over {region}, held over {fix}: moved {}", s.max_nodal().unwrap().value);
            assert!(
                balance(r.applied[0].1, r.reactions[0].1) && balance(r.applied_moments[0], r.reaction_moments[0]),
                "{load}: {:?} applied, {:?} the clamp's",
                r.applied,
                r.reactions
            );
        }
    }
    let push = |fix: &str, total: f64, region: &str| bar(fix, &format!("(force 0 0 {total}N)"), region).max_nodal().unwrap().value;
    for (fix, from, at, share) in [("(- x 0.8)", 0.3, 0.8, 0.6 / 1.1), ("(- x 0.62)", 0.6, 0.62, 0.78 / 0.8)] {
        let (across, off) = (push(fix, 1.0, &format!("(max (- {from} x) (- x 1.4))")), push(fix, share, &format!("(max (- {at} x) (- x 1.4))")));
        assert!((across / off - 1.0).abs() < 2e-7, "held over {fix}: {across} pushed from x {from}, {off} from {at}");
    }
}

#[test]
fn a_source_varying_in_time_over_a_band_held_at_a_temperature_heats_nothing() {
    let src = "(body bar (shape (move (box 3 1 1) 1.5 0 0)))
(study s (shape (shape-of bar)) (heat (k 0.5W/m/K) (density 2000kg/m3) (capacity 900J/kg/K))
  (temperature cold (- x 0.1) 20degC) (source q (power (* 0.01W (/ t 1s))) (region (- x 0.05)))
  (transient (duration 10s) (steps 10) (initial 20degC)))";
    let s = solve(src, "s", 0.3);
    let (hottest, taken) = (s.max_nodal().unwrap().value, s.report.reactions[0].1[0]);
    assert!((hottest - 20.0).abs() < 1e-9 && (taken / -0.1 - 1.0).abs() < 1e-9, "{hottest} C at most, the hold takes {taken} W");
}

#[test]
fn a_pressure_on_a_clamps_face_moves_nothing() {
    let block = "(move (box 3 3 3) 1.5 0 1.5)";
    let holed = |at: &str| format!("(subtract (move (box 3 3 3) {at}) (move (cylinder-y 0.3 4) 0.75 0 2.25))");
    let cases = [
        (block.to_string(), "(- z 0.05)", "(- 2.999 x)"),
        (block.to_string(), "(- z 0.1)", "(- 2.999 x)"),
        (holed("1.5 0 1.5"), "(- z 0.05)", "(- 2.999 x)"),
        (holed("1.5 0 1.5"), "(- z 0.1)", "(- 2.999 x)"),
        (holed("1.5137 0.0211 1.5"), "(- z 0.1)", "(- 3.012 x)"),
        (holed("1.5 0 1.5"), "(- (+ z (* 0.1 y)) 0.2)", "(- 2.999 x)"),
        (holed("1.5 0 1.5"), "(- (+ z (* 0.1 y y)) 0.2)", "(- 2.999 x)"),
        ("(move (cylinder-z 1.5 3) 0 0 1.5)".to_string(), "(- z 0.1)", "(- 0.5 x)"),
    ];
    for (shape, fix, side) in &cases {
        let (all, off) = (pressed_by_a_clamp(shape, fix, side), pressed_by_a_clamp(shape, fix, &format!("(max {side} (neg {fix}))")));
        let (a, o) = (all.max_nodal().unwrap().value, off.max_nodal().unwrap().value);
        assert!((a / o - 1.0).abs() < 1e-8, "{shape} held over {fix}: {a} pressed over {side}, {o} off the clamp");
        for s in [&all, &off] {
            assert!(imbalance(s) < 1e-9 && moment_imbalance(s) < 1e-9, "{shape} held over {fix}: out of balance {} {}", imbalance(s), moment_imbalance(s));
        }
    }
    for (shape, fix, side) in [&cases[5], &cases[7]] {
        let on = pressed_by_a_clamp(shape, fix, &format!("(max {side} {fix})"));
        let (applied, reaction) = (on.report.applied[0].1, on.report.reactions[0].1);
        let size = |v: [f64; 3]| v.iter().map(|x| x * x).sum::<f64>().sqrt();
        let moved = on.max_nodal().unwrap().value;
        assert!(moved < 1e-15, "{shape} pressed on its clamp {fix} moved {moved}");
        assert!(size(applied) > 0.0 && size(std::array::from_fn(|d| applied[d] + reaction[d])) < 1e-12 * size(applied), "{applied:?} applied, {reaction:?} the clamp's");
        assert!(moment_imbalance(&on) < 1e-9, "{shape} on its clamp: its moments out of balance {}", moment_imbalance(&on));
    }
    let holed_shape = holed("1.5 0 1.5");
    for fixes in
        ["(fix fyz (- z 0.1) (dofs y z) (support)) (fix fx (- z 0.1) (dofs x) (support))", "(fix fx (- z 0.1) (dofs x) (support)) (fix fyz (- z 0.1) (dofs y z) (support))"]
    {
        let run = |region: &str| {
            let src = format!(
                "(body b (shape {holed_shape}))
(study s (shape (shape-of b)) (elastic (E 1MPa) (nu 0))
  {fixes} (load side (pressure 0.001MPa) (region {region})))"
            );
            solve(&src, "s", 0.3)
        };
        let (all, off, on) = (run("(- 2.999 x)"), run("(max (- 2.999 x) (- 0.1 z))"), run("(max (- 2.999 x) (- z 0.1))"));
        let (a, o) = (all.max_nodal().unwrap().value, off.max_nodal().unwrap().value);
        assert!((a / o - 1.0).abs() < 1e-8, "split clamp {fixes}: {a} whole, {o} off");
        assert!(on.max_nodal().unwrap().value < 1e-15, "split clamp {fixes} pressed on clamp moved {}", on.max_nodal().unwrap().value);
        for s in [&all, &off, &on] {
            assert!(imbalance(s) < 1e-9 && moment_imbalance(s) < 1e-9, "split clamp out of balance {} {}", imbalance(s), moment_imbalance(s));
        }
    }
    let bar_split = "(body b (shape (move (box 10 2 2) 5 0 0)))
(study s (shape (shape-of b)) (elastic (E 1MPa) (nu 0))
  (fix fx (- x 0.8) (dofs x) (support))
  (fix fy (- x 0.8) (dofs y) (support))
  (fix fz (- x 0.8) (dofs z) (support))
  (load top (pressure 0.001MPa) (region (max (- x 0.8) (- 0.999 z)))))";
    let bar_sol = solve(bar_split, "s", 0.5);
    assert!(bar_sol.max_nodal().unwrap().value < 1e-15, "split bar clamp moved {}", bar_sol.max_nodal().unwrap().value);
    assert!(imbalance(&bar_sol) < 1e-9 && moment_imbalance(&bar_sol) < 1e-9);
}

#[test]
fn a_hold_slab_within_one_sample_beside_a_sliver_is_split_or_refused_not_slipped() {
    let src = "(def bar (move (box 20 4 4) 10 0 0))
(study s (shape bar) (elastic (E 1000MPa) (nu 0))
  (fix wall (- (abs (- x 0.07)) 0.04))
  (load tip (pressure -10MPa) (region (face bar (normal 1 0 0)))) (res 0.5))
(require d (max-displacement s < 1000mm))";
    let v = match try_solve(src, "s", Some(0.5)) {
        Err(e) => {
            assert!(format!("{e:?}").contains("holds a slab of the part thinner than its cells resolve"), "{e:?}");
            return;
        }
        Ok(sol) => sol.max_nodal().unwrap().value,
    };
    assert!((v / 0.1989 - 1.0).abs() < 1e-3, "{v} against 0.1989");
    let claim = checks(src).remove(0).1;
    assert!(claim.status == ink::claims::Status::Unknown && claim_band(&claim).is_err(), "{:?}: {:?}", claim.status, claim_band(&claim));
    let thin = src.replace("(- (abs (- x 0.07)) 0.04)", "(- (abs (- x 0.0625)) 0.0075)");
    let e = solve_err(&thin, Some(0.5));
    assert!(e.contains("extend the hold to the face"), "{e}");
}

#[test]
fn a_hold_a_millionth_thick_at_an_end_face_holds_and_one_off_the_part_is_refused() {
    let bar = |wall: &str| {
        format!(
            "(import \"std\")
(body b (shape (move (box 20 2 2) 23.37 0.21 -0.13)))
(study s (shape (shape-of b)) (elastic (E 1000MPa) (nu 0))
  (fix wall {wall}) (load tip (pressure -10MPa) (region (face b (normal 1 0 0)))))"
        )
    };
    let tip = |wall: &str| solve(&bar(wall), "s", 0.5).max_nodal().unwrap().value;
    let (thin, thick) = (tip("(- x 13.370001)"), tip("(- x 13.38)"));
    assert!((thin / thick / (19.999999 / 19.99) - 1.0).abs() < 1e-3, "{thin} {thick}");
    let e = try_solve(&bar("(- x 12)"), "s", Some(0.5)).err().expect("refused");
    assert!(format!("{e:?}").contains("touches no material"), "{e:?}");
}

#[test]
fn a_lip_a_hair_thick_beyond_a_holds_face_is_a_lip() {
    for (k, gap) in [(1.0, "1e-10"), (1000.0, "1e-5")] {
        let src = format!(
            "(def plate (move (box {} {} {}) {} 0 {}))
(study s (shape plate) (elastic (E 200000MPa) (nu 0.3))
  (fix base (max (- x {}) (- z (- {} {gap}))))
  (load top (pressure 0.00001MPa) (region (max (- x {}) (- {} z))))
  (load tip (force 0 0 -0.01N) (region (- {} x))))",
            6.0 * k,
            2.0 * k,
            0.2 * k,
            3.0 * k,
            0.1 * k,
            k,
            0.2 * k,
            k,
            0.15 * k,
            5.5 * k
        );
        let sol = try_solve(&src, "s", Some(0.5 * k)).unwrap();
        assert!(!sol.report.incomplete.is_empty(), "gap {gap}: {:?}", sol.report.warnings);
    }
}

/// The free material fixes hold whole, as their note says (mm^3).
fn held_free(warnings: &[String]) -> f64 {
    warnings.iter().find_map(|w| w.split("also hold ").nth(1)?.split(" mm^3").next()?.parse().ok()).unwrap_or(0.0)
}

/// A 0.2 mm plate on 0.5 mm cells, `k` mm wide, held by `fixes` near x = 0, pushed at its tip, and `extra`.
fn hairline_plate(shape: &str, k: f64, fixes: &str, extra: &str) -> sim::Solution {
    let shape = shape.replace("PLATE", &format!("(max (move (box {} {k} 1) {} 0 0.5) (- z 0.2))", 3.0 * k, 1.5 * k));
    let src = format!(
        "(def plate {shape})
(study s (shape plate) (elastic (E 200000MPa) (nu 0.3))
  {fixes} (load tip (force 0 0 -0.01N) (region (- {} x))) {extra})",
        3.0 * k - 0.5
    );
    try_solve(&src, "s", Some(0.5)).unwrap()
}

const HAIRLINE: &str = "(max (- x 1) (- z (- 0.2 1e-5)))";

#[test]
fn a_hold_a_hair_short_of_the_parts_face_reads_as_held_to_it() {
    // The lip's material is under the floor of its cells: held with its fix, it reads as the plate held
    // over x < 1 alone (it read 0.11% stiff in 584 iterations for 52, 0.04% in 909 for 110 at 6 x 2 mm)
    // and is still said.
    for k in [1.0, 2.0] {
        let plate = |wall: &str| {
            let sol = hairline_plate("PLATE", k, &format!("(fix base {wall})"), "");
            assert!(sol.report.converged, "{k}: {:?}", sol.report);
            (sol.max_nodal().unwrap().value, sol.report.iterations, sol.report.warnings)
        };
        let (alone, lip) = (plate("(- x 1)"), plate(HAIRLINE));
        assert!((lip.0 / alone.0 - 1.0).abs() <= 1e-5 && lip.1 <= alone.1 + 5, "{k}: {lip:?} against {alone:?}");
        assert!(lip.2.iter().any(|w| w.contains("1.000e-5 mm thick")), "{k}: {:?}", lip.2);
        assert!((held_free(&lip.2) / (1e-5 * k) - 1.0).abs() < 1e-3, "{k}: {:?}", lip.2);
    }
}

#[test]
fn a_load_or_source_within_a_hairline_lip_held_with_its_fix_is_unsettled() {
    let on = "(region (max (- x 0.9) (- 0.19999 z)))";
    let sol = hairline_plate("PLATE", 1.0, &format!("(fix base {HAIRLINE})"), &format!("(load on (force 0 0 -0.001N) {on})"));
    assert!(sol.report.incomplete.iter().any(|e| matches!(e, ink_sim::Incomplete::Held(_)) && e.reason(&sol.report).contains("load 'on'")), "{:?}", sol.report);
    let src = format!(
        "(def plate (max (move (box 3 1 1) 1.5 0 0.5) (- z 0.2)))
(study s (shape plate) (heat (k 1W/m/K))
  (temperature base {HAIRLINE} 20degC) (source tip (power 0.01W) (region (- 2.5 x))) (source on (power 0.001W) {on}))"
    );
    let sol = solve(&src, "s", 0.5);
    assert!(sol.report.incomplete.iter().any(|e| matches!(e, ink_sim::Incomplete::Held(_)) && e.reason(&sol.report).contains("source 'on'")), "{:?}", sol.report);
}

#[test]
fn a_hairline_lip_is_held_whole_only_by_a_fix_on_every_axis_and_only_where_it_is_all_that_is_free() {
    // Held on z alone, the lip keeps its x and y stiffness where free material beside it carries it: the row
    // of its cells at the hold's edge (6.25e-7 mm^3) stays free.
    let held = |dofs: &str| {
        let sol = hairline_plate("PLATE", 1.0, &format!("(fix base {HAIRLINE}{dofs}) (fix side (- x 0.3) (dofs x y) (support))"), "");
        assert!(sol.report.converged, "{dofs}: {:?}", sol.report);
        held_free(&sol.report.warnings)
    };
    let (whole, roller) = (held(""), held(" (dofs z) (support)"));
    assert!(roller + 5e-7 < whole, "{roller} against {whole}");
    // A fin 1 um thick and 0.01 mm tall on the lip in the edge row is free material no trace's depth
    // accounts for: that row keeps its lip free and the fin is not held (both 6.25e-7 mm^3 and more).
    let fin = hairline_plate("(min PLATE (move (box 0.001 1 0.01) 0.97 0 0.205))", 1.0, &format!("(fix base {HAIRLINE})"), "");
    let held = held_free(&fin.report.warnings);
    assert!(fin.report.converged && held > 0.5e-5 && held + 5e-7 < 1e-5, "{:?}", fin.report.warnings);
}

// The hold's edge row is cut to 0.0625 mm cells whose traces run on a 1/128 mm lattice in x and y: the
// features below sit between its lines, in the cell over (0.9375..1, 0..0.0625).
const BETWEEN_TRACES: &str = "(move (box 0.002 0.004 1) 0.949 0.004 0.5)";

#[test]
fn a_load_or_source_between_a_held_lips_traces_is_unsettled() {
    // A region a few microns across, between the traces, still reaches the lip held with its fix (with a slice
    // of the free plate, for the samples a region needs).
    let on = format!("(region (min (max {BETWEEN_TRACES} (- 0.19999 z)) (move (box 0.1 2 2) 2.4 0 0)))");
    let sol = hairline_plate("PLATE", 1.0, &format!("(fix base {HAIRLINE})"), &format!("(load on (force 0 0 -0.001N) {on})"));
    assert!(sol.report.incomplete.iter().any(|e| matches!(e, ink_sim::Incomplete::Held(_)) && e.reason(&sol.report).contains("load 'on'")), "{:?}", sol.report);
    let src = format!(
        "(def plate (max (move (box 3 1 1) 1.5 0 0.5) (- z 0.2)))
(study s (shape plate) (heat (k 1W/m/K))
  (temperature base {HAIRLINE} 20degC) (source tip (power 0.01W) (region (- 2.5 x))) (source on (power 0.001W) {on}))"
    );
    let sol = solve(&src, "s", 0.5);
    assert!(sol.report.incomplete.iter().any(|e| matches!(e, ink_sim::Incomplete::Held(_)) && e.reason(&sol.report).contains("source 'on'")), "{:?}", sol.report);
    // A pressure there, on the lip's face, as well.
    let sol = hairline_plate("PLATE", 1.0, &format!("(fix base {HAIRLINE})"), &format!("(load on (pressure 1MPa) {on})"));
    assert!(sol.report.incomplete.iter().any(|e| matches!(e, ink_sim::Incomplete::Held(_)) && e.reason(&sol.report).contains("load 'on'")), "{:?}", sol.report);
}

#[test]
fn a_lip_with_part_past_it_anywhere_in_its_cell_is_not_held_whole() {
    // Held whole, the edge row's cell over (0.9375..1, 0..0.0625) holds 0.0625^2 x 1e-5 = 3.9e-8 mm^3. A post
    // between the traces, or a cap on it a hair past the lip's face (within twice its depth, over the traces),
    // is part past the lip in that cell: it keeps its penalty and the free material held drops by its lip.
    let held = |shape: &str| {
        let sol = hairline_plate(shape, 1.0, &format!("(fix base {HAIRLINE})"), "");
        assert!(sol.report.converged, "{shape}: {:?}", sol.report);
        held_free(&sol.report.warnings)
    };
    let whole = held("PLATE");
    let post = |top: &str| format!("(max {BETWEEN_TRACES} (- z {top}))");
    let cap = format!("(min {} (max (move (box 0.05 0.05 1) 0.96875 0.03125 0.5) (- z 0.200006) (- 0.200003 z)))", post("0.200006"));
    for feature in [post("0.21"), cap] {
        let with = held(&format!("(min PLATE {feature})"));
        assert!(with + 3e-8 < whole, "{feature}: {with} against {whole}");
    }
    // A cap 1 um thick over that cell's middle (z 0.1875..0.25), clear of the lip by 0.025 mm and joined to
    // the plate beyond the hold, is no face closing the lip, though bisecting along a trace lands on it: the
    // air under it is. The cell keeps its penalty, holding what the joint alone holds (9.922e-6 if absorbed).
    let joint = "(move (box 0.02 0.1 0.0255) 1.01 0.03 0.21275)";
    let (alone, capped) = (held(&format!("(min PLATE {joint})")), held(&format!("(min PLATE {joint} (move (box 0.1 0.1 0.001) 0.97 0.03 0.225))")));
    assert!(capped < alone + 1e-8, "{capped} against {alone}");
}

#[test]
fn a_holds_face_on_the_parts_own_is_no_edge() {
    for top in ["0.2", "0.2137", "(+ 0.2 (* 0.05 y))"] {
        let plate = |wall: &str| {
            let src = format!(
                "(def plate (max (move (box 3 1 1) 1.5 0 0.5) (- z {top})))
(study s (shape plate) (elastic (E 200000MPa) (nu 0.3))
  (fix base {wall}) (load tip (force 0 0 -0.01N) (region (- 2.5 x))))"
            );
            let sol = solve(&src, "s", 0.5);
            (sol.max_nodal().unwrap().value, sol.report.iterations, sol.report.warnings)
        };
        let (alone, flush) = (plate("(- x 1)"), plate(&format!("(max (- x 1) (- z {top}))")));
        assert!((flush.0 / alone.0 - 1.0).abs() < 1e-4 && flush.1 == alone.1 && flush.2 == alone.2, "top {top}: {flush:?} against {alone:?}");
    }
    let rod = |wall: &str| {
        let src = format!(
            "(def rod (max (move (box 4 2 2) 2 0 0) (- (len2 y z) 0.3)))
(study s (shape rod) (elastic (E 200000MPa) (nu 0.3))
  (fix base {wall}) (load tip (force 0 0 -0.01N) (region (- 3.5 x))))"
        );
        let sol = solve(&src, "s", 0.5);
        (sol.max_nodal().unwrap().value, sol.report.iterations, sol.report.warnings)
    };
    let (alone, flush) = (rod("(- x 1)"), rod("(max (- x 1) (- (len2 y z) 0.3))"));
    assert!((flush.0 / alone.0 - 1.0).abs() < 3e-4 && flush.1 <= alone.1 && flush.2 == alone.2, "{flush:?} against {alone:?}");
}

#[test]
fn a_hold_edge_holds_at_any_tilt_offset_or_curve() {
    let tip = |wall: &str, res: f64| solve(&held_bar(wall), "s", res).max_nodal().unwrap().value;
    let level = tip("(- x 0.998)", 0.5);
    for t in [1e-12, 1e-10, 1e-8, 1e-6, 1e-4] {
        let v = tip(&format!("(- (+ x (* {t} y)) 0.998)"), 0.5);
        assert!((v / level - 1.0).abs() < 1e-3, "tilt {t}: {v} against {level}");
    }
    for (o, fine) in [(0.9, 0.248573), (1.05, 0.242746), (1.1, 0.240809), (1.2, 0.23701), (1.3, 0.233248), (1.4, 0.229526)] {
        let v = tip(&format!("(- x {o})"), 0.5);
        assert!((v / fine - 1.0).abs() < 5e-3, "offset {o}: {v} against {fine}");
    }
    let r: Vec<f64> = [0.5, 0.25].iter().map(|&h| tip("(- (len2 x z) 1.37)", h)).collect();
    assert!((r[0] / 0.239735 - 1.0).abs() < 3e-3 && (r[1] / 0.239735 - 1.0).abs() < 1e-3 && r[0] < r[1], "{r:?}");
}

#[test]
fn a_regions_faces_are_traced_whole_where_they_meet() {
    let area = |wall: &str, res: f64| {
        let src = format!(
            "(def bar (move (box 4 4 4) 2 0 0))\n(study s (shape bar) (elastic (E 1000MPa) (nu 0)) (fix wall {wall}) (load tip (pressure -10MPa) (region (face bar (normal 1 0 0)))))"
        );
        solve(&src, "s", res).report.held_edge
    };
    let mut cases: Vec<(String, f64)> = Vec::new();
    for side in [0.25, 0.35, 0.45, 0.7, 1.1] {
        for end in [1.2 - 1e-6, 1.2 + 1e-6, 1.3] {
            cases.push((format!("(max (- x {end}) (- y {side}) (- z {side}))"), 2.0 * end * (2.0 + side) + (2.0 + side) * (2.0 + side)));
        }
    }
    cases.push(("(max (- (abs (- x 2)) 0.7) (- (abs y) 0.35) (- (abs z) 0.45))".into(), 5.74));
    cases.push(("(max (- (abs (- x 2)) 0.7) (- (abs (- y 0.05)) 0.35) (- (abs z) 0.45))".into(), 5.74));
    cases.push(("(min (- x 0.7) (max (- x 1.3) (- y 0.35)))".into(), 18.4));
    for side in [1.0 / 3.0, 0.46] {
        for end in [1.2 - 1e-6, 1.2 + 1e-6, 1.23] {
            cases.push((format!("(max (- x {end}) (- y {side}) (- z {side}))"), 2.0 * end * (2.0 + side) + (2.0 + side) * (2.0 + side)));
        }
    }
    cases.push(("(max (- (abs (- x 2)) 0.7) (- (abs y) 0.3333333333333333) (- (abs z) 0.45))".into(), 2.0 * (1.4 / 1.5 + 1.4 * 0.9 + 0.9 / 1.5)));
    cases.push(("(min (- x 0.71) (max (- x 1.33) (- y 0.37)))".into(), 4.0 * (1.63 + 0.62 + 2.37)));
    for (wall, exact) in &cases {
        let a = area(wall, 0.2);
        assert!((a / exact - 1.0).abs() < 1e-5, "{wall} on 0.2 mm cells: {a} mm^2 traced of {exact}");
    }
    for k in [8, 10, 15, 16] {
        let (wall, exact) = &cases[k];
        let a = area(wall, 0.1);
        assert!((a / exact - 1.0).abs() < 1e-5, "{wall} on 0.1 mm cells: {a} mm^2 traced of {exact}");
    }
}

#[test]
fn a_face_held_again_inside_a_clamp_holds_nothing_more() {
    let tip = |extra: &str| {
        let src = format!(
            "(def bar (move (box 20 2 2) 10 0 0))\n{}",
            held_bar("(- x 0.3)").replace("(shape (move (box 20 2 2) 10 0 0))", "(shape bar)").replace("(load tip", &format!("{extra} (load tip"))
        );
        solve(&src, "s", 0.5).max_nodal().unwrap().value
    };
    let alone = tip("");
    for extra in ["(fix face (face bar (normal -1 0 0)))", "(fix face (face bar (normal -1 0 0)) (dofs y))"] {
        let v = tip(extra);
        assert!((v / alone - 1.0).abs() < 1e-9, "{extra}: {v} against {alone}");
    }
}

#[test]
fn a_hold_region_reaching_no_material_is_refused_on_every_grid() {
    for res in [1.0, 0.5] {
        let e = solve_err(&held_bar("(- x -0.005)"), Some(res));
        assert!(e.contains("touches no material"), "res {res}: {e}");
    }
    assert!(solve(&held_bar("(- x 0.0001)"), "s", 1.0).max_nodal().unwrap().value < 0.3);
    let src = "(import \"std\")\n(study s (shape (move (box 20 1.9 2) 10 -0.05 0)) (elastic (E 68900MPa) (nu 0.33))
  (fix wall (- x 0.3)) (fix ghost (max (- x 0.3) (- 0.95 y))) (load tip (force 0 0 -10N) (region (- 19.5 x))))";
    let e = solve_err(src, Some(0.5));
    assert!(e.contains("fix 'ghost' touches no material"), "{e}");
    for (extra, other) in [("(fix moved (- x 0.3) (dofs y) (move 0 0.5 0))", "moved"), ("(fix face (face bar (normal -1 0 0)) (move 1 0 0))", "face")] {
        let src = format!(
            "(import \"std\")\n(def bar (move (box 20 2 2) 10 0 0))\n{}",
            held_bar("(- x 0.3)").replace("(shape (move (box 20 2 2) 10 0 0))", "(shape bar)").replace("(load tip", &format!("{extra} (load tip"))
        );
        let e = solve_err(&src, Some(0.5));
        assert!(e.contains("contradict") && e.contains("'wall'") && e.contains(&format!("'{other}'")), "{extra}: {e}");
    }
}

#[test]
fn a_roller_at_a_corner_holds_its_own_face() {
    let column = |floor: &str| {
        format!(
            "(def c (move (box 4 4 20) 2 2 10))
(study s (shape c) (elastic (E 2000MPa) (nu 0) (yield 200MPa))
  (fix base (- z 0.5)) (fix top (- 19.99 z) (dofs z) (move 0 0 -0.001)) {floor} (res 1))"
        )
    };
    for floor in ["(- y 0.01)", "(- y 0.5)", "(- y 2)", "(- (* y y) 0.01)"] {
        for res in [4.0, 2.0, 1.0, 0.5] {
            let s = solve(&column(&format!("(fix floor {floor} (dofs normal) (support))")), "s", res);
            let r = &s.report.reactions;
            assert!((r[0].1[2] / 1.6418 - 1.0).abs() < 0.002 && r[2].1.iter().all(|v| v.abs() < 1e-6), "{floor} at {res}: {r:?}");
            assert!(res > 1.0 || s.report.warnings.iter().any(|w| w.contains("contact 'floor' leaves") && w.contains("('top')")), "{floor} at {res}: {:?}", s.report.warnings);
        }
    }
    let pad = "(fix pad (max (- 19 z) (- (sqrt (+ (* (- x 2) (- x 2)) (* (- y 2) (- y 2)))) 0.8)) (dofs normal) (support))";
    for (floor, a, b) in [
        ("(fix lid (- 19.99 z) (dofs normal) (support))", "lid", "top"),
        ("(fix floor (- y 0.01) (dofs normal) (support)) (fix push (- y 0.01) (dofs y) (move 0 0.001 0))", "floor", "push"),
        (pad, "pad", "top"),
        ("(fix floor (- (* y y) 0.01) (dofs normal) (support)) (fix push (- y 0.01) (dofs y) (move 0 0.001 0))", "floor", "push"),
        ("(fix lid (- (abs (- z 20)) 0.01) (dofs normal) (support))", "lid", "top"),
        ("(fix lid -1 (dofs normal) (support))", "lid", "top"),
    ] {
        for res in [4.0, 1.0, 0.5] {
            let e = solve_err(&column(floor), Some(res));
            assert!(e.contains("contradict") && e.contains(&format!("'{a}'")) && e.contains(&format!("'{b}'")), "{floor} at {res}: {e}");
        }
    }
    let (c, sn) = (1f64.to_radians().cos(), 1f64.to_radians().sin());
    let (yy, zz) = (format!("(+ (* y {c}) (* z {sn}))"), format!("(- (* z {c}) (* y {sn}))"));
    let turned = |floor: &str| {
        format!(
            "(def c (max (- (abs (- x 2)) 2) (- (abs (- {yy} 2)) 2) (- (abs (- {zz} 9.6)) 10)))
(study s (shape c) (elastic (E 2000MPa) (nu 0) (yield 200MPa))
  (fix base (- {zz} 0.1)) (fix top (- 19.59 {zz}) (dofs z) (move 0 0 -0.001)) {floor} (res 1))"
        )
    };
    let corner = solve(&turned(&format!("(fix floor (- {yy} 0.01) (dofs normal) (support))")), "s", 1.0).report.reactions;
    let short = solve(&turned(&format!("(fix floor (max (- {yy} 0.01) (- {zz} 19.1)) (dofs normal) (support))")), "s", 1.0).report.reactions;
    for (a, b) in corner.iter().zip(&short) {
        assert!((0..3).all(|d| (a.1[d] - b.1[d]).abs() < 1e-4 * 1.6418), "{corner:?} against {short:?}");
    }
}

#[test]
fn a_roller_at_a_corner_under_thin_sliver_cells_is_not_dropped() {
    let (c, sn) = (1f64.to_radians().cos(), 1f64.to_radians().sin());
    let (yy, zz) = (format!("(+ (* y {c}) (* z {sn}))"), format!("(- (* z {c}) (* y {sn}))"));
    let column = |base: f64| {
        format!(
            "(def c (max (- (abs (- x 2)) 2) (- (abs (- {yy} 2)) 2) (- (abs (- {zz} 10)) 10)))
(study s (shape c) (elastic (E 2000MPa) (nu 0) (yield 200MPa))
  (fix base (- {zz} {base})) (fix top (- 19.99 {zz}) (dofs z) (move 0 0 -0.001)) (fix floor (- {yy} 0.01) (dofs normal) (support)) (res 1))"
        )
    };
    let base_z = solve(&column(0.5), "s", 1.0).report.reactions.iter().find(|r| r.0 == "base").unwrap().1[2];
    assert!((base_z - 1.6418).abs() < 0.01 * 1.6418, "base z reaction {base_z} vs 1.6418");
    let s = solve(&column(0.1), "s", 1.0);
    let want = 2000.0 * 16.0 * 0.001 / (19.99 - 0.1);
    let r = &s.report.reactions;
    assert!((r[1].1[2] / -want - 1.0).abs() < 0.001 && imbalance(&s) < 1e-7, "{r:?} against {want} N");
    assert!((s.report.volume - 320.0).abs() < 1e-8 && s.report.sliver_volume < 1e-9);
}

#[test]
fn a_contact_on_a_sloped_face_another_holds_in_part_holds_the_rest() {
    let wedge = |seat: &str| {
        format!(
            "(def w (max (box 10 10 10) (* 0.70710678 (- (+ x z) 3))))
(study s (shape w) (elastic (E 2000MPa) (nu 0.3))
  (fix base (+ z 4.5)) (fix zhold (- 2.99 (+ x z)) (dofs z)) {seat}
  (load push (force 0 0 -50N) (region (+ x 4.5))))"
        )
    };
    let contact = solve(&wedge("(fix seat (face w (normal 1 0 1)) (dofs normal) (support))"), "s", 0.5).report;
    let face = solve(&wedge("(fix seat (face w (normal 1 0 1)) (dofs x))"), "s", 0.5).report;
    assert!((contact.energy / face.energy - 1.0).abs() < 1e-9, "{} against {}", contact.energy, face.energy);
    for (a, b) in contact.reactions.iter().zip(&face.reactions) {
        assert!((0..3).all(|d| (a.1[d] - b.1[d]).abs() < 1e-7 * 50.0), "{:?} against {:?}", contact.reactions, face.reactions);
    }
}

#[test]
fn a_hold_through_cells_its_edge_cuts_holds_only_its_material() {
    // CalculiX C3D10 converged tip deflection: 0.26455 mm.
    for (res, within) in [(0.5, 0.006), (0.25, 0.0025)] {
        let s = solve(&turned_cantilever(false), "s", res);
        let tip = s.max_nodal().unwrap().value;
        assert!((tip / 0.26455 - 1.0).abs() < within, "{res}: tip {tip} mm against CalculiX's 0.26455");
        assert!(imbalance(&s) < 1e-6);
    }
    // CalculiX C3D10: 4238.4 / 4259.2 / 4270.2 Hz on 0.5 / 0.25 / 0.125 mm tets → ~4282 Hz extrapolated.
    let f = solve(&turned_cantilever(true), "s", 0.5).report.modes[0].0;
    assert!((f / 4282.0 - 1.0).abs() < 0.003, "{f} Hz");
}

#[test]
#[cfg_attr(not(feature = "slow"), ignore = "slow: ./cpu-test.sh --slow")]
fn a_hold_through_cells_its_edge_cuts_reads_calculix_on_fine_cells() {
    let tip = solve(&turned_cantilever(false), "s", 0.125).max_nodal().unwrap().value;
    assert!((tip / 0.26455 - 1.0).abs() < 0.0005, "tip {tip} mm");
}

#[test]
fn a_hold_whose_edge_grazes_the_grid_holds_as_well_at_any_offset() {
    let bar = |at: f64| {
        format!(
            "(body b (shape (move (box 20 2 2) 10 0 0)))
(study s (shape (shape-of b)) (elastic (E 68900MPa) (nu 0.33))
  (fix wall (- x {at})) (load tip (force 0 0 -10N) (region (- 19.5 x))))"
        )
    };
    let aligned = solve(&bar(1.0), "s", 0.5);
    for d in [0.5, 0.99, 1.0 - 1e-6] {
        let s = solve(&bar(1.0 + d * 0.5), "s", 0.5);
        let want = aligned.max_nodal().unwrap().value * ((19.0 - d * 0.5) / 19.0f64).powi(3);
        let got = s.max_nodal().unwrap().value;
        assert!((got / want - 1.0).abs() < 0.003, "{d} of a cell: {got} against {want}");
        assert!(s.report.iterations <= 2 * aligned.report.iterations + 5, "{d} of a cell: {} iterations, {} aligned", s.report.iterations, aligned.report.iterations);
    }
}

fn claim_band(c: &ink::claims::Check) -> Result<(f64, f64, f64), String> {
    match &c.evidence {
        ink::claims::Evidence::Metric { measured, grid_error, .. } => {
            let v = measured.value.clone()?;
            let g = grid_error.ok_or("no grid error")?.0;
            let (lo, hi) = measured.read_error.as_ref().map_or((v, v), |r| r.span(v));
            Ok((v, lo - g, hi + g))
        }
        e => Err(format!("{e:?}")),
    }
}

#[test]
#[cfg_attr(not(feature = "slow"), ignore = "slow: ./cpu-test.sh --slow")]
fn a_held_claims_band_covers_its_finest_reading_wherever_the_edge_falls() {
    let study = |shape: &str, wall: &str| match shape {
        "plate" => {
            format!("(study s (shape (move (box 20 10 1) 10 0 0)) (elastic (E 68900MPa) (nu 0.33) (yield 240MPa)) (fix wall {wall}) (load tip (force 0 0 -1N) (region (- 19.5 x)))")
        }
        _ => {
            format!("(study s (shape (move (box 20 2 2) 10 0 0)) (elastic (E 68900MPa) (nu 0.33) (yield 240MPa)) (fix wall {wall}) (load tip (force 0 0 -10N) (region (- 19.5 x)))")
        }
    };
    let free = [0.4, 0.2, 0.1, 0.05, 0.025, 2.5e-3, 2.5e-7, 0.0];
    let mut cases: Vec<(&str, String)> = Vec::new();
    for shape in ["bar", "plate"] {
        for tilt in [0.0, 1e-3] {
            cases.extend(free.iter().map(|f| (shape, format!("(- (+ x (* {tilt} y)) {})", 1.0 - f * 0.5))));
        }
    }
    cases.extend(free.iter().map(|f| ("cylinder", format!("(- (len2 x z) {})", 1.5 - f * 0.5))));
    let (mut unknown, mut read) = (0, 0);
    for (shape, wall) in &cases {
        let s = study(shape, wall);
        let claims = if *shape == "bar" { "(require d (max-displacement s < 1000mm))\n(require st (max-stress s < 1000MPa))" } else { "(require d (max-displacement s < 1000mm))" };
        let (coarse, finest) = if *shape == "plate" { ([1.0, 0.5], 0.25) } else { ([2.0, 0.25], 0.125) };
        let fine: Vec<(String, f64)> = checks(&format!("{s} (res {finest}))\n{claims}")).into_iter().map(|(n, c)| (n, claim_band(&c).unwrap().0)).collect();
        for res in coarse {
            for (name, c) in checks(&format!("{s} (res {res}))\n{claims}")) {
                let truth = fine.iter().find(|f| f.0 == name).unwrap().1;
                match claim_band(&c) {
                    Ok((v, lo, hi)) => {
                        read += 1;
                        assert!(lo <= truth && truth <= hi, "{shape} {wall}, (res {res}): {name} {v} in [{lo}, {hi}] against {truth}");
                    }
                    Err(e) => {
                        unknown += 1;
                        assert!(c.status == ink::claims::Status::Unknown, "{shape} {wall}, (res {res}): {name} {:?} ({e}) and not unknown", c.status);
                    }
                }
            }
        }
    }
    eprintln!("{read} claims read, {unknown} unknown");
    let (mut unknown, mut read) = (0, 0);
    let mut exact = |what: &str, src: String, truth: f64| {
        for (_, c) in checks(&src) {
            match claim_band(&c) {
                Ok((v, lo, hi)) => {
                    read += 1;
                    assert!(lo <= truth && truth <= hi, "{what}: {v} in [{lo}, {hi}] against {truth}");
                }
                Err(e) => {
                    unknown += 1;
                    assert!(c.status == ink::claims::Status::Unknown, "{what}: {:?} ({e}) and not unknown", c.status);
                }
            }
        }
    };
    for (long, edges) in [(20.0, &[0.05, 0.1, 0.13, 1.0, 1.25][..]), (6.0, &[0.05, 0.1, 0.13][..])] {
        for res in [0.1, 0.2, 0.4] {
            for &x0 in edges {
                let bar = |physics: &str, hold: &str, load: &str, claim: &str| {
                    format!("(def bar (move (box {long} 2 2) {} 0 0))\n(study s (shape bar) {physics} {hold} {load} (res {res}))\n(require c {claim})", long / 2.0)
                };
                let pull = bar(
                    "(elastic (E 1000MPa) (nu 0))",
                    &format!("(fix wall (- x {x0}))"),
                    "(load tip (pressure -10MPa) (region (face bar (normal 1 0 0))))",
                    "(max-displacement s < 1000mm)",
                );
                exact(&format!("bar {long} pulled, held at {x0}, (res {res})"), pull, 0.01 * (long - x0));
                if long == 20.0 {
                    let heat = bar(
                        "(heat (k 0.2W/m/K))",
                        &format!("(temperature cold (- x {x0}) 20degC)"),
                        &format!("(source end (power 1mW) (region (- {} x)))", long - 0.5),
                        "(max-temperature s < 1000degC)",
                    );
                    exact(&format!("bar heated, held at {x0}, (res {res})"), heat, 20.0 + 1.25 * (long - 0.5 - x0) + 1.25 * 0.25);
                }
            }
        }
    }
    eprintln!("against the exact: {read} claims read, {unknown} unknown");
}

#[test]
#[cfg_attr(not(feature = "slow"), ignore = "slow: ./cpu-test.sh --slow")]
fn a_hold_slab_claims_band_holds_its_truth_or_says_why() {
    let slabs = [
        (5.1619, 0.0174),
        (5.3255, 0.0131),
        (5.2679, 0.0385),
        (5.029, 0.0648),
        (5.0187, 0.0494),
        (5.0349, 0.014),
        (5.2123, 0.2104),
        (5.0619, 0.0228),
        (5.3137, 0.3283),
        (5.2886, 0.0431),
        (5.4881, 0.0119),
        (5.4292, 0.0291),
        (5.0721, 0.0154),
        (5.1542, 0.2022),
        (5.0904, 0.0852),
        (5.3195, 0.0394),
        (5.2739, 0.0126),
        (5.0298, 0.0214),
        (5.3402, 0.0483),
        (5.1571, 0.0865),
        (5.2266, 0.0302),
        (5.3972, 0.1313),
        (5.122, 0.083),
        (5.2626, 0.2513),
        (5.3647, 0.0289),
        (5.4901, 0.0154),
        (5.2091, 0.1627),
        (5.076, 0.0606),
        (5.0196, 0.1173),
        (5.3823, 0.0826),
        (5.4377, 0.0318),
        (5.3476, 0.0893),
        (5.2899, 0.0537),
        (5.42, 0.3247),
        (5.237, 0.1155),
        (5.0303, 0.1326),
        (5.3236, 0.3881),
        (5.411, 0.0285),
        (5.1929, 0.1174),
        (5.0113, 0.0548),
        (5.084, 0.0154),
        (5.0295, 0.1695),
        (5.0647, 0.0249),
        (5.1955, 0.2479),
        (5.0403, 0.0523),
        (5.2747, 0.2591),
        (5.4096, 0.2412),
        (5.1392, 0.0462),
        (5.1794, 0.2598),
        (5.4789, 0.0174),
        (5.0881, 0.0235),
        (5.1167, 0.0597),
        (5.2946, 0.0263),
        (5.002, 0.0468),
        (5.1846, 0.0806),
        (5.4765, 0.1273),
        (5.2577, 0.0973),
        (5.3381, 0.0122),
        (5.4498, 0.177),
        (5.4373, 0.1891),
        (5.1962, 0.0435),
        (5.0518, 0.1035),
        (5.0311, 0.0128),
        (5.1044, 0.0182),
        (5.17, 0.0121),
        (5.0001, 0.0175),
        (5.0507, 0.0382),
        (5.0128, 0.2506),
        (5.307, 0.0173),
        (5.1261, 0.036),
        (5.1821, 0.0157),
        (5.4245, 0.3881),
        (5.233, 0.0594),
        (5.0429, 0.0146),
        (5.1713, 0.0265),
        (5.4144, 0.0181),
        (5.0115, 0.3323),
        (5.2641, 0.0172),
        (5.2716, 0.011),
        (5.2641, 0.3678),
        (5.4317, 0.13),
        (5.1306, 0.0386),
        (5.0835, 0.1718),
        (5.2663, 0.1764),
        (5.1648, 0.0227),
        (5.4058, 0.3766),
        (5.4263, 0.1949),
        (5.4092, 0.1527),
        (5.1134, 0.0673),
        (5.1778, 0.0111),
        (5.014, 0.028),
        (5.1296, 0.1282),
        (5.4783, 0.0519),
        (5.4685, 0.3809),
        (5.4775, 0.0383),
        (5.1102, 0.0231),
        (5.0984, 0.0212),
        (5.312, 0.2757),
        (5.4202, 0.0585),
        (5.3265, 0.1903),
        (5.0424, 0.114),
        (5.4549, 0.1785),
        (5.3751, 0.0582),
        (5.0893, 0.1831),
        (5.1663, 0.1911),
        (5.4858, 0.043),
        (5.2007, 0.3272),
        (5.3624, 0.0187),
        (5.0635, 0.0175),
        (5.4524, 0.1952),
        (5.0731, 0.2101),
        (5.4902, 0.1126),
        (5.1752, 0.0755),
        (5.0655, 0.0105),
        (5.4854, 0.1095),
        (5.2633, 0.3117),
        (5.2169, 0.2482),
        (5.4131, 0.0218),
        (5.1259, 0.0294),
        (5.1203, 0.0868),
        (5.1297, 0.0468),
        (5.0655, 0.2858),
        (5.1769, 0.0541),
        (5.2917, 0.2798),
        (5.2103, 0.294),
        (5.2508, 0.0709),
        (5.2618, 0.0107),
        (5.2201, 0.0196),
        (5.002, 0.19),
        (5.0862, 0.0572),
        (5.3626, 0.0777),
        (5.163, 0.0675),
        (5.2777, 0.1798),
        (5.0531, 0.0788),
        (5.1242, 0.0277),
        (5.3861, 0.0649),
        (5.2809, 0.1644),
        (5.4562, 0.0512),
        (5.3063, 0.0644),
        (5.2561, 0.1283),
    ];
    let (mut read, mut unknown, mut refused) = (0, 0, 0);
    for (c, w) in slabs {
        let src = format!(
            "(def bar (move (box 20 4 4) 10 0 0))\n(study s (shape bar) (elastic (E 1000MPa) (nu 0)) (fix wall (- (abs (- x {c})) {w})) (load tip (pressure -10MPa) (region (face bar (normal 1 0 0)))) (res 0.5))\n(require d (max-displacement s < 1000mm))"
        );
        let truth = 0.01 * (20.0 - c - w);
        let mut v = toleranced(&src, &[]).unwrap();
        match ink::claims::run_asserts(&mut v, None, false, ink::claims::ClaimOptions::default()) {
            Err(e) => {
                refused += 1;
                assert!(e.message.contains("holds a slab of the part thinner than its cells resolve"), "c {c}, w {w}: {}", e.message);
            }
            Ok(r) => match claim_band(&r.asserts[0].check) {
                Ok((x, lo, hi)) => {
                    read += 1;
                    assert!(lo <= truth && truth <= hi, "c {c}, w {w}: {x} in [{lo}, {hi}] against {truth}");
                }
                Err(e) => {
                    unknown += 1;
                    assert!(r.asserts[0].check.status == ink::claims::Status::Unknown, "c {c}, w {w}: {e}");
                }
            },
        }
    }
    eprintln!("{read} read, {unknown} unknown, {refused} refused");
}

#[test]
fn a_cell_two_regions_hold_is_free_outside_both() {
    let src = |plane: &str| {
        format!(
            "(body p (shape (move (box 40 1 10) 20 0.5 0)))
(study plate (shape (shape-of p)) (elastic (E 2000MPa) (nu 0.3))
  (fix wall (- x 0.5)) (fix plane {plane} (dofs y))
  (load tip (force 0 0 -10N) (region (- 39.5 x))))"
        )
    };
    let s = solve(&src("(- y 0.25)"), "plate", 1.0);
    let tip = s.max_nodal().unwrap().value;
    let apart = solve(&src("(max (- y 0.25) (- 0.5 x))"), "plate", 1.0).max_nodal().unwrap().value;
    assert!((1.18..1.29).contains(&tip) && (tip / apart - 1.0).abs() < 1e-8 && imbalance(&s) < 1e-6, "{tip}, {apart} with the plane apart");
}

#[test]
fn a_clamp_holds_the_same_held_again_or_as_three_fixes_of_one_axis() {
    let tip = |fixes: &str| {
        let src = format!("(def bar (box 20 2 2))\n(study s (shape bar) (elastic (E 1000MPa) (nu 0.3)) {fixes} (load tip (force 0 0 -1N) (region (- 9.5 x))))");
        solve(&src, "s", 0.5).max_nodal().unwrap().value
    };
    let alone = tip("(fix clamp (+ x 8.75))");
    for fixes in ["(fix clamp (+ x 8.75)) (fix again (+ x 8.75) (dofs y))", "(fix cx (+ x 8.75) (dofs x)) (fix cy (+ x 8.75) (dofs y)) (fix cz (+ x 8.75) (dofs z))"] {
        let t = tip(fixes);
        assert!((t / alone - 1.0).abs() < 1e-8, "{fixes}: {t}, alone {alone}");
    }
}

#[test]
fn two_fixes_turning_on_one_pivot_leave_their_study_unsettled() {
    let src = |fixes: &str| {
        format!(
            "(def bar (box 20 2 2))\n(study s (shape bar) (elastic (E 1000MPa) (nu 0.3)) {fixes}
  (fix floor (max (+ z 0.75) (- -8.75 x)) (dofs z) (support)) (fix guide (- 9 x) (dofs y) (support)) (load mid (force 0 -1N 0) (region (- (abs x) 0.5))) (res 0.5))
(require stiff (max-displacement s < 1))"
        )
    };
    let (_, one) = &checks(&src("(fix pxy (+ x 8.75) (dofs x y) (pivot (at -10 0 0) (axis 0 0 1)) (rigid))"))[0];
    assert!(one.status == ink::claims::Status::Holds && (measured(one).unwrap() / 0.0585 - 1.0).abs() < 0.01, "{one:?}");
    let (_, two) =
        &checks(&src("(fix px (+ x 8.75) (dofs x) (pivot (at -10 0 0) (axis 0 0 1)) (rigid)) (fix py (+ x 8.75) (dofs y) (pivot (at -10 0 0) (axis 0 0 1)) (rigid))"))[0];
    let said = format!("{two:?}");
    assert!(two.status == ink::claims::Status::Unknown && said.contains("fixes 'px' and 'py' hold different axes of the same material"), "{two:?}");
}

#[test]
fn a_sum_of_runs_reads_their_sum_inside_held_material() {
    let study = |name: &str, force: &str| {
        format!("(study {name} (shape bar) (elastic (E 1000MPa) (nu 0.3)) (fix end (+ x 9.5)) (fix guide (+ x 8.75) (dofs y)) (load tip (force {force}) (region (- 9.5 x))))")
    };
    let src = format!("(def bar (box 20 2 2))\n{}\n{}", study("a", "1N 0 0"), study("b", "0 0 -1N"));
    let (a, b) = (solve(&src, "a", 0.5), solve(&src, "b", 0.5));
    let mut sum = a.clone();
    assert!(sum.set_sum(&[(1.0, &a), (2.0, &b)]));
    for n in 0..a.u.len() / 3 {
        let (s, x, y) = (sum.nodal(n), a.nodal(n), b.nodal(n));
        assert!((0..3).all(|d| (s[d] - x[d] - 2.0 * y[d]).abs() <= 1e-12 * (1.0 + s[d].abs())), "node {n}: {s:?}, the runs {x:?} and {y:?}");
    }
    for (combined, one, two) in [
        (&sum.report.applied_moments, &a.report.applied_moments, &b.report.applied_moments),
        (&sum.report.reaction_moments, &a.report.reaction_moments, &b.report.reaction_moments),
    ] {
        assert!(!combined.is_empty());
        for ((s, x), y) in combined.iter().zip(one).zip(two) {
            assert!((0..3).all(|d| (s[d] - x[d] - 2.0 * y[d]).abs() < 1e-10), "{s:?} against {x:?} + 2 * {y:?}");
        }
    }
}

#[test]
fn a_held_temperature_conducts_its_flux_and_reads_as_held() {
    let src = "(body b (shape (rotate-z (move (box 10 10 10) 0 0 5) 20)))
(study hot (shape (shape-of b)) (heat (k 0.2W/m/K))
  (temperature base (- z 2.1) 100degC) (temperature top (- 7.9 z) 20degC))";
    let s = solve(src, "hot", 0.5);
    let q = s.report.reactions.iter().find(|r| r.0 == "base").unwrap().1[0];
    let want = 2e-4 * 100.0 * 80.0 / 5.8;
    assert!((q / want - 1.0).abs() < 0.005, "{q} W against {want}");
    let peak = s.max_nodal().unwrap().value;
    assert!((peak - 100.0).abs() < 1e-9, "{peak} C");
    for p in [[0.0, 0.0, 0.25], [0.0, 0.0, 1.9], [4.0, -3.0, 1.95]] {
        let t = s.value_at(p).unwrap()[0];
        assert!((t - 100.0).abs() < 1e-9, "{t} C at {p:?}");
    }
}

#[test]
fn a_claim_keeps_its_pressure_faces_on_comparison_grids() {
    let src = r#"(import "std")
(def bar (box 16 6 6))
(study pull (shape bar) (elastic (E 10000MPa) (nu 0)) (fix foot (+ x 7))
  (load end (pressure -1MPa) (region (face bar (normal 1 0 0)))) (res 1))"#;
    let (mut doc, ctx) = doc_ctx(src);
    for h in [1.0, 2.0, 0.5, 0.3] {
        let (setup, _, _) = sim::study_setup(&mut doc, &ctx, "pull", Some(h), 1e-9).unwrap();
        let sol = sim::solve(&setup, &ctx).unwrap();
        assert!((sol.report.applied[0].1[0] - 36.0).abs() < 1e-10, "cells {h}: {:?}", sol.report.applied);
    }
}

#[test]
fn cantilever_converges_to_beam_theory() {
    let src = "(body beam (shape (box 100 10 10)))
      (study tip (shape (shape-of beam)) (elastic (E 1000MPa) (nu 0))
        (fix wall (+ x 48)) (load tip (force 0 0 -10N) (region (- 48 x))))";
    let coarse = solve(src, "tip", 2.0).max_nodal().unwrap().value;
    let fine = solve(src, "tip", 1.0).max_nodal().unwrap().value;
    assert!((fine - 3.73).abs() / 3.73 < 0.01, "fine {fine}");
    assert!((coarse - 3.73).abs() / 3.73 < 0.005 && (coarse - fine).abs() < 2e-3 * fine, "coarse {coarse}, fine {fine}");
}

#[test]
fn every_surface_point_moves_with_its_neighbours() {
    let src = "(body rod (shape (cylinder-x 4.3 100)))
      (study tip (shape (shape-of rod)) (elastic (E 1000MPa) (nu 0.3))
        (fix wall (+ x 48)) (load tip (force 0 0 -10N) (region (- 48 x))))";
    let s = solve(src, "tip", 1.0);
    let (mut d, ctx) = doc_ctx(src);
    let it = d.items("rod").unwrap().remove(0);
    let f = d.placed_field(&it);
    let f = d.clip_reach(f, &ctx).0;
    let m = ink::mesh::mesh(&std::sync::Arc::new(ink::tape::Tape::new(&d.g, f)), &ctx, [-51.0, -5.0, -5.0], [51.0, 5.0, 5.0], 0.5);
    assert!(m.verts.iter().any(|&p| s.value_at(p).is_none()), "some surface points lie in no cell");
    let u: Vec<Vec<f64>> = m.verts.iter().map(|&p| s.value_near(p).expect("every surface point has a displacement")).collect();
    let peak = s.max_nodal().unwrap().value;
    let jump = m
        .tris
        .iter()
        .flat_map(|t| [(t[0], t[1]), (t[1], t[2]), (t[2], t[0])])
        .map(|(a, b)| (0..3).map(|k| (u[a as usize][k] - u[b as usize][k]).abs()).fold(0.0, f64::max))
        .fold(0.0, f64::max);
    assert!(jump < 0.02 * peak, "neighbouring surface points move {jump} apart, against {peak} at most");
}

#[test]
fn a_slot_narrower_than_a_cell_parts_its_sides() {
    let src = "(body beam (shape (max (box 100 10 10) (neg (max (- (abs z) 0.3) (neg x))))))
      (study tip (shape (shape-of beam)) (elastic (E 1000MPa) (nu 0))
        (fix wall (+ x 49.5)) (load tip (force 0 0 -10N) (region (- 49 x))))";
    let s = solve(src, "tip", 1.0);
    let (upper, lower) = (-s.value_at([49.5, 0.0, 2.5]).unwrap()[2], -s.value_at([49.5, 0.0, -2.5]).unwrap()[2]);
    assert!((upper - 5.757).abs() < 0.03 * 5.757 && (lower - 5.757).abs() < 0.03 * 5.757, "tip {upper} {lower} vs 5.757");
    assert!(s.value_at([-10.0, 0.0, 0.0]).is_some());
}

#[test]
#[cfg_attr(not(feature = "slow"), ignore = "slow: ./cpu-test.sh --slow")]
fn a_cut_flush_with_a_face_leaves_no_film_across_its_mouth() {
    let src = "(body beam (shape (max (box 100 10 10) (neg (max (- (abs z) 0.3) (neg x) (- x 50))))))
      (study tip (shape (shape-of beam)) (elastic (E 1000MPa) (nu 0))
        (fix wall (+ x 49.5)) (load tip (force 0 0 -10N) (region (- 49 x))))";
    let s = solve(src, "tip", 0.7);
    let (upper, lower) = (-s.value_at([49.5, 0.0, 2.5]).unwrap()[2], -s.value_at([49.5, 0.0, -2.5]).unwrap()[2]);
    assert!((upper - 5.757).abs() < 0.03 * 5.757 && (lower - 5.757).abs() < 0.03 * 5.757, "tip {upper} {lower} vs 5.757");
}

#[test]
#[cfg_attr(not(feature = "slow"), ignore = "slow: ./cpu-test.sh --slow")]
fn rotated_part_gives_the_same_answer() {
    let src = "(body bar (shape (rotate-z (rotate-y (box 100 10 10) 25) 40)))
      (study pull (shape (shape-of bar)) (elastic (E 1000MPa) (nu 0))
        (fix wall (+ (rotate-z (rotate-y x 25) 40) 49.5))
        (load pull (force 694.2N 582.5N -422.6N) (region (- 49 (rotate-z (rotate-y x 25) 40)))))";
    let s = solve(src, "pull", 1.0);
    let (_, vm, _) = s.field_at([0.0, 0.0, 0.0]).unwrap();
    assert!((vm - 10.0).abs() < 0.25, "stress in rotated bar {vm}");
    assert!(imbalance(&s) < 1e-6);
}

#[test]
#[ignore = "a tilted bar's cut cells read 9.0% under to 7.8% over its 10 MPa, and 20 of 2460 points under its faces lie in no cell"]
fn a_tilted_bar_in_plain_tension_reads_its_stress_in_the_cells_its_faces_cut() {
    let turned = |f: &str| format!("(rotate-z (rotate-y {f} 25) 40)");
    let src = format!(
        "(body bar (shape {}))
      (study pull (shape (shape-of bar)) (elastic (E 200000MPa) (nu 0.3))
        (fix wall {}) (load pull (force 111.09N 93.21N -67.62N) (region {})))",
        turned("(box 24 4 4)"),
        turned("(+ x 11.5)"),
        turned("(- 11.5 x)")
    );
    let s = solve(&src, "pull", 0.5);
    let (sy, cy) = 25f64.to_radians().sin_cos();
    let (sz, cz) = 40f64.to_radians().sin_cos();
    let place = |p: [f64; 3]| {
        let q = [cy * p[0] + sy * p[2], p[1], cy * p[2] - sy * p[0]];
        [cz * q[0] - sz * q[1], sz * q[0] + cz * q[1], q[2]]
    };
    let (mut read, mut cut, mut low, mut high) = (0, 0, 0.0f64, 0.0f64);
    for i in 0..41 {
        for j in 0..15 {
            let (x, t) = (-5.0 + 0.25 * f64::from(i), -1.75 + 0.25 * f64::from(j));
            for p in [[x, 1.95, t], [x, -1.95, t], [x, t, 1.95], [x, t, -1.95]] {
                let Some((_, vm, frac)) = s.field_at_point(place(p)) else { continue };
                read += 1;
                cut += usize::from(frac < 1.0);
                (low, high) = (low.min(vm - 10.0), high.max(vm - 10.0));
            }
        }
    }
    assert!(cut > 1000, "{cut} of {read} points in cut cells");
    assert!(read == 2460 && low > -0.15 && high < 0.15, "{read} of 2460 points under the bar's faces lie in a cell, reading {low} to {high} MPa from its 10");
}

#[test]
fn faces_at_multiples_of_the_cell_size_cut_no_cells() {
    for (dx, full, cut) in [(0.0, 64, 0), (0.25, 56, 16)] {
        let src = format!(
            "(body b (shape (move (box 8 2 4) {dx} 0 0)))
          (study s (shape (shape-of b)) (elastic (E 1000MPa) (nu 0.3))
            (fix wall (+ x 3)) (load tip (force 0 0 -1N) (region (- 3 x))))"
        );
        let r = solve(&src, "s", 1.0).report;
        assert_eq!((r.cells_full, r.cells_cut), (full, cut), "moved {dx}");
    }
}

#[test]
fn thermal_boundaries_do_not_exclude_heat_flux_cells() {
    for boundary in ["(convection air -1 (coefficient 10W/m2/K) (ambient 25degC))", "(temperature cold (+ x 3.5) 25degC)"] {
        let src = format!(
            "(body plate (shape (box 8 8 2)))
          (study hot (shape (shape-of plate)) (heat (k 20W/m/K))
            {boundary} (source chip (power 1W) (region (- 2 x))))"
        );
        let s = solve(&src, "hot", 1.0);
        assert!(s.max_cell_scalar().unwrap().value > 0.0);
        assert!(s.cell_scalar_percentiles(&[0.5, 0.9, 0.99]).is_ok());
        assert!(s.max_near_supports().is_none());
    }
}

#[test]
fn heat_conducts_linearly() {
    let src = "(body rod (shape (box 100 10 10)))
      (study hot (shape (shape-of rod)) (heat (k 0.2W/m/K))
        (temperature cold (+ x 49.5) 0) (temperature warm (- 49.5 x) 100degC))";
    let s = solve(src, "hot", 1.0);
    for x in [-30.0, 0.0, 25.0] {
        let t = s.value_at([x, 1.0, -2.0]).unwrap()[0];
        let want = 100.0 * (x + 49.5) / 99.0;
        assert!((t - want).abs() < 0.3, "T({x}) = {t}, want {want}");
    }
    let flow = 0.2e-3 * 100.0 * 100.0 / 99.0;
    let r = &s.report.reactions;
    assert!((r[0].1[0] + flow).abs() / flow < 0.02, "heat out {:?} vs {flow}", r[0].1);
    assert!((r[1].1[0] - flow).abs() / flow < 0.02, "heat in {:?} vs {flow}", r[1].1);
}

#[test]
fn floating_pieces_are_dropped_not_fatal() {
    let src = "(body two (shape (min (box 20 10 10) (move (sphere 3) 40 0 0))))
      (study s (shape (shape-of two)) (elastic (E 1000MPa) (nu 0.3))
        (fix wall (+ x 9.5)) (load push (force 0 0 -1N) (region (- 9 x))))";
    let s = solve(src, "s", 1.0);
    assert!(s.report.dropped_volume > 100.0, "sphere should be dropped: {:?}", s.report.dropped_volume);
}

#[test]
fn named_face_supports_and_loads() {
    let src = "(body bar (shape (box 100 10 10)))
      (study pull (shape (shape-of bar)) (elastic (E 1000MPa) (nu 0))
        (fix wall (face bar (normal -1 0 0) (depth 0.5)))
        (load pull (force 1000N 0 0) (region (face bar (normal 1 0 0) (depth 1)))))";
    let s = solve(src, "pull", 1.0);
    let (_, vm, _) = s.field_at([0.0, 0.0, 0.0]).unwrap();
    assert!((vm - 10.0).abs() < 0.15, "stress {vm}");
    assert!(imbalance(&s) < 1e-6);
    assert!((s.report.reactions[0].1[0] + 1000.0).abs() < 1e-6);
}

#[test]
fn cantilever_natural_frequency() {
    // Euler-Bernoulli first cantilever mode: 823.6 Hz (L = 99.5 mm).
    let src = "(body beam (shape (box 100 10 10)) (attr density 7.85g/cm3))
      (study vib (shape (shape-of beam)) (elastic (E 200000MPa) (nu 0.3) (density (by-body beam density)))
        (fix wall (+ x 49.5)) (modes 2))";
    let bare = src.replace("(by-body beam density)", "7850");
    let e = format!("{:?}", load(&bare).err().expect("7850 g/mm^3 refused"));
    assert!(words(&e).contains(&"7850"), "{e}");
    let s = solve(src, "vib", 1.5);
    let f: Vec<f64> = s.report.modes.iter().map(|m| m.0).collect();
    assert!((f[0] - 823.6).abs() / 823.6 < 0.04, "first mode {f:?}");
    assert!((f[1] - f[0]).abs() / f[0] < 0.01, "square section: a degenerate pair {f:?}");
    assert!((s.report.mass_kg - 0.0785).abs() < 0.0005, "mass {}", s.report.mass_kg);
    for (_, m) in &s.report.modes {
        assert!(m[1] + m[2] > 0.3 && m[4] + m[5] > 0.2 && m[3] < 0.01, "fractions {m:?}");
    }
    let m2 = s.mode(2).unwrap();
    let tip = m2.value_at([49.0, 0.0, 0.0]).unwrap();
    assert!((tip[1].hypot(tip[2]) - 1.0).abs() < 0.1, "mode 2 tip {tip:?}");
    assert!(s.mode(3).is_none());
}

fn steel_bar(rest: &str, modes: usize) -> String {
    format!(
        "(body bar (shape (box 200 10 10)))
(study s (shape (shape-of bar)) (elastic (E 200000MPa) (nu 0.3) (density 7.85g/cm3)) {rest} (modes {modes}))"
    )
}

fn hz(s: &sim::Solution) -> Vec<f64> {
    s.report.modes.iter().map(|m| m.0).collect()
}

#[test]
fn a_free_part_has_its_elastic_modes() {
    // Timoshenko free-free beam modes (k = 10(1+nu)/(12+11nu)).
    let s = solve(&steel_bar("", 9), "s", 1.0);
    let f = hz(&s);
    for (k, want, within) in [(0, 1285.0, 0.003), (1, 1285.0, 0.003), (2, 3486.0, 0.003), (3, 3486.0, 0.003), (4, 6676.0, 0.003), (5, 6676.0, 0.003), (6, 7188.0, 0.01)] {
        assert!((f[k] / want - 1.0).abs() < within, "mode {}: {f:?} against {want}", k + 1);
    }
    assert!(s.report.modes.iter().all(|m| m.1.iter().all(|v| *v < 1e-6)), "{:?}", s.report.modes);
    assert!(s.report.warnings.iter().any(|w| w.contains("nothing holds the part") && w.contains("6 rigid motions, at 0 Hz, left out of the modes")), "{:?}", s.report.warnings);
    assert!((hz(&solve(&steel_bar("", 2), "s", 2.0))[0] / f[0] - 1.0).abs() < 0.002);
}

#[test]
fn a_partly_held_part_has_its_free_motions_left_out() {
    // Timoshenko simply supported beam modes: 575.6, 2274 Hz (L = 199 mm).
    let rollers = "(fix left (+ x 99) (dofs z) (pivot (at -99.5 0 0) (axis 0 1 0))) (fix right (- 99 x) (dofs z) (pivot (at 99.5 0 0) (axis 0 1 0)))";
    let s = solve(&steel_bar(rollers, 4), "s", 1.0);
    let (f, free) = (hz(&s), hz(&solve(&steel_bar("", 4), "s", 1.0)));
    assert!((f[0] / 575.6 - 1.0).abs() < 0.003 && (f[2] / 2274.0 - 1.0).abs() < 0.003, "{f:?}");
    assert!((f[1] / free[0] - 1.0).abs() < 1e-4 && (f[3] / free[2] - 1.0).abs() < 1e-4, "{f:?} against {free:?}");
    assert!((s.report.modes[0].1[2] - 0.81).abs() < 0.02, "{:?}", s.report.modes[0]);
    assert!(s.report.warnings.iter().any(|w| w.contains("3 rigid motions")), "{:?}", s.report.warnings);
}

#[test]
fn each_free_piece_keeps_its_own_modes() {
    let two = |rest: &str, modes: usize| {
        format!(
            "(body a (shape (box 200 10 10))) (body b (shape (move (box 100 10 10) 0 30 0))) (assembly ab (instance a a) (instance b b))
(study s (shape (shape-of ab)) (elastic (E 200000MPa) (nu 0.3) (density 7.85g/cm3)) {rest} (modes {modes}))"
        )
    };
    let short = hz(&solve("(body b (shape (box 100 10 10))) (study s (shape (shape-of b)) (elastic (E 200000MPa) (nu 0.3) (density 7.85g/cm3)) (modes 2))", "s", 1.0));
    let long = hz(&solve(&steel_bar("", 4), "s", 1.0));
    let s = solve(&two("", 6), "s", 1.0);
    let f = hz(&s);
    let near = |a: f64, b: f64| (a / b - 1.0).abs() < 1e-4;
    assert!(near(f[0], long[0]) && near(f[2], long[2]) && near(f[4], short[0]) && near(f[5], short[1]), "{f:?}: {long:?} and {short:?}");
    assert!(s.report.warnings.iter().any(|w| w.contains("12 rigid motions")), "{:?}", s.report.warnings);
    let s = solve(&two("(fix wall (+ x 99.5))", 4), "s", 1.0);
    let f = hz(&s);
    assert!((f[0] / 204.9 - 1.0).abs() < 0.005, "{f:?}");
    assert!(!f.iter().any(|&v| near(v, short[0])), "{f:?}: the free bar's {short:?}");
    assert!(s.report.dropped_cells > 0 && s.report.rigid_modes == 0, "{:?}", s.report.warnings);
}

#[test]
fn many_modes_of_free_pieces_keep_clear_of_their_rigid_motions() {
    let src = "(body a (shape (box 200 10 10))) (body b (shape (move (box 20 10 10) 0 30 0))) (assembly ab (instance a a) (instance b b))
(study s (shape (shape-of ab)) (elastic (E 200000MPa) (nu 0.3) (density 7.85g/cm3)) (modes 12))";
    let s = solve(src, "s", 2.0);
    let f = hz(&s);
    assert_eq!(f.len(), 12);
    assert!(f.iter().all(|&v| v > 1000.0), "{f:?}");
    assert!(s.report.modes.iter().all(|m| m.1.iter().all(|v| *v < 1e-6)), "{:?}", s.report.modes);
    let alone = hz(&solve(&steel_bar("", 2), "s", 2.0));
    assert!((f[0] / alone[0] - 1.0).abs() < 1e-4, "{f:?} against {alone:?}");
    assert_eq!(s.report.rigid_modes, 12);
}

#[test]
fn a_free_ring_rings_as_a_ring() {
    let src = "(study s (shape (- (max (abs (- (sqrt (+ (* x x) (* y y))) 50)) (abs z)) 2)) (elastic (E 200000MPa) (nu 0.3) (density 7.85g/cm3)) (modes 4))";
    let f = hz(&solve(src, "s", 1.0));
    for (k, want) in [(0, 945.7), (1, 945.7), (2, 995.6), (3, 995.6)] {
        assert!((f[k] / want - 1.0).abs() < 0.02, "mode {}: {f:?} against {want}", k + 1);
    }
}

#[test]
fn studies_read_numbers_in_their_units() {
    let a = solve(BAR, "pull", 2.0).max_nodal().unwrap().value;
    let b = solve(&BAR.replace("(E 1000MPa)", "(E 1GPa)").replace("(force 1000N 0 0)", "(force 1kN 0 0)"), "pull", 2.0).max_nodal().unwrap().value;
    assert_eq!(a, b);
    let hot = |t: &str| solve(&HOT_BAR.replace("120degC", t), "hot", 2.0).max_nodal().unwrap().value;
    let (c, f) = (hot("120degC"), hot("248degF"));
    assert!((c - f).abs() < 1e-9 * c, "{c} {f}");
    let named = BAR.replace("(force 1000N 0 0)", "(force (neg p) 0 0)");
    for (src, from, to, says) in [
        (BAR, "(force 1000N 0 0)", "(force 1000psi 0 0)", "force psi"),
        (named.as_str(), "(body bar", "(param p 50psi)\n(body bar", "psi 50psi"),
        (BAR, "(force 1000N 0 0)", "(force 0 0 (let ((p 50psi)) p))", "force 50psi"),
        (BAR, "(E 1000MPa)", "(E (- 1000N 1N))", "E"),
        (BAR, "(fix wall", "(gravity 0 0 -9.81lbf) (fix wall", "gravity"),
        (HOT_BAR, "120degC)", "120lbf)", "temperature"),
        (BAR, "(body bar (shape (box 100 10 10)))", "(body bar (shape (box 100 10 10)) (attr density 2in))", "density"),
        (BAR, "(force 1000N 0 0) (region (- 49 x))))", "(force 1000N 0 0) (region (- 49 x))))\n(require a (max-stress pull < 10mm))", "max-stress"),
        (HOT_BAR, "120degC))", "120degC))\n(require a (max-temperature hot < 130degC) (accuracy 1degF))", "degF"),
        (HOT_BAR, "(body bar", "(param w 10 (tol -1K 1K))\n(body bar", "K"),
        (HOT_BAR, "120degC))", "120degC))\n(require a (max-temperature hot < 130degC) (accuracy (+ 1degC 1degF)))", "degF"),
        (HOT_BAR, "120degC))", "120degC))\n(require a (max-temperature hot < 130degC) (accuracy (+ 1degF 1degC)))", "degF"),
    ] {
        let bad = src.replace(from, to);
        assert_ne!(bad, src, "{to}");
        let e = format!("{:?}", load(&bad).err().unwrap_or_else(|| panic!("{to} refused")));
        assert!(says.split(' ').all(|w| words(&e).contains(&w)), "{to}: {e}");
    }
}

const HOT_BAR: &str = "(body bar (shape (box 100 10 10)))
  (study hot (shape (shape-of bar)) (heat (k 50W/m/K))
    (temperature left (+ x 49.5) 120degC) (temperature right (- 49.5 x) 120degC))";

#[test]
fn tiny_slivers_preserve_the_cantilevers_lowest_modes() {
    let aluminum = "(E 68900MPa) (nu 0.33) (density 2700kg/m3)";
    let steel = "(E 200000MPa) (nu 0.3) (density 7850kg/m3)";
    let bar = |[x, y, z]: [f64; 3], material: &str, wall: f64, modes: usize| {
        format!(
            "(def bar (move (box {x} {y} {z}) {} {} {}))
(study s (shape bar) (elastic {material}) (fix wall (- x {wall})) (modes {modes}) (res 0.5))",
            x / 2.0,
            y / 2.0,
            z / 2.0
        )
    };
    let mut failures = Vec::new();
    for (kind, aligned, extended, material, wall, modes) in [
        ("edge", [20.0, 2.0, 2.0], [20.0, 2.00005, 2.00005], aluminum, 1.4, 3),
        ("thick edge", [10.0, 4.0, 4.0], [10.0, 4.00005, 4.00005], steel, 1.4, 1),
        ("corner", [10.0, 2.0, 2.0], [10.0005, 2.0005, 2.0005], steel, 0.4, 3),
        ("face", [20.0, 2.0, 2.0], [20.0, 2.0, 2.000000001], aluminum, 1.4, 3),
    ] {
        let expected = hz(&solve(&bar(aligned, material, wall, modes), "s", 0.5));
        let src = bar(extended, material, wall, modes);
        let got = try_solve(&src, "s", Some(0.5)).unwrap();
        let actual = hz(&got);
        if !got.report.converged || actual.len() != modes || actual.iter().zip(&expected).any(|(a, b)| (a / b - 1.0).abs() > 0.002) {
            failures.push(format!("{kind}: {actual:?} Hz vs {expected:?} Hz (converged: {})", got.report.converged));
        }
        if modes == 1 {
            let status = checks(&format!("{src}\n(require f (min-frequency s > 30000Hz))"))[0].1.status;
            if status != ink::claims::Status::Holds {
                failures.push(format!("30 kHz requirement: {status:?}"));
            }
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

#[test]
fn tiny_slivers_preserve_transient_heat() {
    let bar = |height: f64, steps: usize, source: &str| {
        format!(
            "(def bar (move (box 10 2 {height}) 5 1 {}))
(study s (shape bar) (heat (k 100W/m/K) (density 7850kg/m3) (capacity 500J/kg/K))
  (temperature cold (- x 1.4) 20degC) (transient (initial 20degC) (duration 2s) (steps {steps})) {source})",
            height / 2.0
        )
    };
    let mut failures = Vec::new();
    for res in [0.5, 0.25] {
        for (height, steps, source) in [(2.00000008, 1, ""), (2.00000001, 10, "(source heat (power 10W) (region (- 9.5 x)))")] {
            let expected = solve(&bar(2.0, steps, source), "s", res);
            let got = try_solve(&bar(height, steps, source), "s", Some(res)).unwrap();
            let temperatures = |s: &sim::Solution| [2.0, 5.0, 9.75].map(|x| s.value_at([x, 1.0, 1.0]).unwrap()[0]);
            let want = if steps == 1 { [20.0; 3] } else { temperatures(&expected) };
            let actual = temperatures(&got);
            let tolerance = if steps == 1 { 1e-7 } else { 0.01 };
            if !got.report.converged || actual.iter().zip(want).any(|(a, b)| (a - b).abs() > tolerance) {
                failures.push(format!("height {height}, res {res}: {actual:?} °C vs {want:?} °C (residual {})", got.report.residual));
            }
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

#[test]
fn transient_heat_matches_the_series_solution() {
    let src = "(body bar (shape (move (box 100 10 10) 50 0 0)))
(study warm (shape (shape-of bar)) (heat (k 0.2W/m/K) (density 1000kg/m3) (capacity 1000J/kg/K))
  (temperature hot (- x 0.5) 100degC) (transient (duration 10000s) (steps 100) (initial 20degC)))";
    let s = solve(src, "warm", 2.0);
    let (a, l, t) = (0.2, 99.75, 10000.0);
    for x in [50.0, 99.0] {
        let xs = x - 0.25;
        let series: f64 = (0..200)
            .map(|n| {
                let k = (2 * n + 1) as f64 * std::f64::consts::PI / (2.0 * l);
                4.0 / ((2 * n + 1) as f64 * std::f64::consts::PI) * (k * xs).sin() * (-k * k * a * t).exp()
            })
            .sum();
        let want = 100.0 + (20.0 - 100.0) * series;
        let got = s.value_at([x, 0.0, 0.0]).unwrap()[0];
        assert!((got - want).abs() < 0.02 * (want - 20.0), "T({x}) = {got}, series {want}");
    }
}

#[test]
fn convecting_fin_matches_fin_theory() {
    let src = "(body rod (shape (move (box 100 10 10) 50 0 0)))
(study fin (shape (shape-of rod)) (heat (k 20W/m/K))
  (temperature base (- x 0.5) 100degC)
  (convection air (- 0.5 x) (coefficient 10W/m2/K) (ambient 20degC)))";
    let s = solve(src, "fin", 0.5);
    let (k, hc, a, l): (f64, f64, f64, f64) = (20.0, 10.0, 0.01, 0.0995);
    let (p, area) = (4.0 * a, a * a);
    let m = (hc * p / (k * area)).sqrt();
    let r = hc / (m * k);
    let theta = |x: f64| ((m * (l - x)).cosh() + r * (m * (l - x)).sinh()) / ((m * l).cosh() + r * (m * l).sinh());
    let q = (hc * p * k * area).sqrt() * 80.0 * ((m * l).sinh() + r * (m * l).cosh()) / ((m * l).cosh() + r * (m * l).sinh());
    for x in [25.0, 50.0, 99.5] {
        let want = 20.0 + 80.0 * theta((x - 0.5) / 1000.0);
        let got = s.value_at([x, 0.0, 0.0]).unwrap()[0];
        assert!((got - want).abs() < 0.6, "T({x}) = {got}, fin theory {want}");
    }
    let removed = -s.report.reactions.iter().find(|r| r.0 == "air").unwrap().1[0];
    assert!((removed - q).abs() < 0.015 * q, "convected {removed} W, fin theory {q} W");
}

#[test]
fn convection_takes_the_surface_s_area_wherever_the_grid_sits() {
    let (r, l, hc) = (1.5, 20.0, 25e-6);
    let area = 2.0 * std::f64::consts::PI * r * (l + r);
    for (x, y) in [(0.0, 0.0), (0.25, 0.25), (0.1, 0.17)] {
        let src = format!(
            "(body pin (shape (move (cylinder-z {r} {l}) {x} {y} 0)))
(study s (shape (shape-of pin)) (heat (k 167W/m/K))
  (temperature held -1degC 100degC)
  (convection air (face pin) (coefficient 25W/m2/K) (ambient 0)))"
        );
        let s = solve(&src, "s", 0.5);
        let removed = -s.report.reactions.iter().find(|r| r.0 == "air").unwrap().1[0];
        let want = hc * area * 100.0;
        assert!((removed / want - 1.0).abs() < 0.005, "axis at ({x}, {y}): convected {removed} W, h A dT {want} W");
    }
}

#[test]
#[cfg_attr(not(feature = "slow"), ignore = "slow: ./cpu-test.sh --slow")]
fn a_tip_moved_by_a_pin_takes_the_beam_theory_force() {
    let src = "(body beam (shape (box 100 10 10)))
(study s (shape (shape-of beam)) (elastic (E 1000MPa) (nu 0))
  (fix wall (+ x 48))
  (fix tip (- 49 x) (dofs z) (move 0 0 -1) (pivot (at 49.75 0 0) (axis 0 1 0))))";
    for res in [1.0, 0.5] {
        let s = solve(src, "s", res);
        let r = &s.report.reactions;
        assert!((r[1].1[2] / -2.6599 - 1.0).abs() < 0.002 && (r[0].1[2] / -r[1].1[2] - 1.0).abs() < 2e-4, "res {res}: {r:?}");
        let turn = s.report.free_motions[0].1[0].1;
        assert!((turn / (1.5 / 97.75) - 1.0).abs() < 0.01, "res {res}: turn {turn}");
    }
}

#[test]
#[cfg_attr(not(feature = "slow"), ignore = "slow: ./cpu-test.sh --slow")]
fn a_move_may_be_a_field() {
    let patch = "(study s (shape (box 10 4 4)) (elastic (E 1000MPa) (nu 0.3))
  (fix ends (- 4 (abs x)) (dofs x) (move (* 0.001 x) 0 0)))";
    let s = solve(patch, "s", 1.0);
    let (u, (sigma, _, _)) = (s.value_at([2.0, 1.0, 1.0]).unwrap(), s.field_at_point([0.0, 0.0, 0.0]).unwrap());
    assert!((sigma[0] - 1.0).abs() < 2e-3 && (u[0] / 0.002 - 1.0).abs() < 2e-3 && (u[1] / -0.0003 - 1.0).abs() < 2e-3, "{sigma:?} {u:?}");
    let src = "(body beam (shape (box 100 10 10)))
(study coarse (shape (shape-of beam)) (elastic (E 1000MPa) (nu 0.3))
  (fix wall (+ x 48)) (load tip (force 0 0 -10N) (region (- 48 x))) (res 4))
(study fine (shape (shape-of beam)) (elastic (E 1000MPa) (nu 0.3))
  (fix wall (+ x 48)) (load tip (force 0 0 -10N) (region (- 48 x))))
(study s (shape (max (shape-of beam) (+ x 20))) (elastic (E 1000MPa) (nu 0.3))
  (fix wall (+ x 48))
  (fix cut (- -21 x) (move (study-field coarse displacement-x) (study-field coarse displacement-y) (study-field coarse displacement-z))))";
    let stress = |s: &sim::Solution| s.field_at_point([-40.0, 0.0, 4.0]).unwrap().0[0];
    let (fine, sub, coarse) = (stress(&solve(src, "fine", 1.0)), stress(&solve(src, "s", 1.0)), stress(&solve(src, "coarse", 4.0)));
    assert!((sub / fine - 1.0).abs() < 0.01 && (coarse / fine - 1.0).abs() > 0.04, "sub {sub}, fine {fine}, coarse {coarse}");
}

#[test]
fn balanced_loads_square_to_a_free_motion_do_not_hide_one_that_drives_it() {
    let study = |pin: &str, twist: bool| {
        format!(
            "(def plate (subtract (move (box 40 20 5) 5 0 0) (cylinder-z 5 10)))
(study s (shape plate) (elastic (E 70000MPa) (nu 0.3))
  (fix pin (- (len2 x y) 5.5) {pin}) {}
  (load up (force 0 0 1000N) (region (max (- 15 x) (+ z 2)))) (load down (force 0 0 -1000N) (region (max (- 15 x) (- 2 z)))) (res 1))",
            if twist { "(load side (force 0 1.5N 0) (region (- 15 x)))" } else { "" }
        )
    };
    let e = study_error(&study("(dofs normal)", true));
    assert!(e.contains("free to turn about the axis along (0, 0, 1)") && e.contains("(30 N mm"), "{e}");
    let s = solve(&study("(dofs normal)", false), "s", 1.0);
    assert!(s.report.warnings.iter().any(|w| w.contains("held at rest")), "{:?}", s.report.warnings);
}

#[test]
#[cfg_attr(not(feature = "slow"), ignore = "slow: ./cpu-test.sh --slow")]
fn a_frictionless_seat_holds_the_surface_it_selects_however_its_region_is_written() {
    let study = |seat: &str| {
        format!(
            "(def plate (subtract (box 40 20 5) (cylinder-z 5 20)))
(study s (shape plate) (elastic (material steel)) (fix pin {seat} (dofs normal))
  (load axial (force 0 0 100N) (region (- 15 x))) (res 1))"
        )
    };
    let alike: Vec<f64> = ["(- (len2 x y) 5.5)", "(* 100 (- (len2 x y) 5.5))", "(max (- (len2 x y) 5.5) (- (abs z) 2.6))", "(max (* 100 (- (len2 x y) 5.5)) (- (abs z) 2.6))"]
        .iter()
        .map(|seat| {
            let s = solve(&study(seat), "s", 1.0);
            assert!((s.report.reactions[0].1[2] + 100.0).abs() < 1e-6, "{seat}: {:?}", s.report.reactions);
            s.report.energy
        })
        .collect();
    assert!(alike.iter().all(|e| (e / alike[0] - 1.0).abs() < 1e-9), "{alike:?}");
    let e = study_error(&study("(max (- (len2 x y) 5.5) (- (abs z) 2.4))"));
    assert!(e.contains("slide along (0, 0, 1)"), "{e}");
}

#[test]
fn a_moved_study_has_no_compliance() {
    let src = "(param w 10)
(study s (shape (box w 10 10)) (elastic (E 1000MPa) (nu 0))
  (fix base (+ z 4.5) (dofs z)) (fix press (- 4.5 z) (dofs z) (move 0 0 -0.01)) (res 2))
(study mixed (shape (box 10 10 10)) (elastic (E 1000MPa) (nu 0))
  (fix base (+ z 4.5) (dofs z)) (fix press (- 4.5 z) (dofs z) (move 0 0 -0.01)) (load up (force 0 0 10N) (region (- (abs z) 1))) (res 2))
(require stiff (compliance s < 1e-9N*mm))
(require below (compliance mixed < 0))";
    for (name, c) in checks(src) {
        assert_eq!(c.status, ink::claims::Status::Unknown, "{name}: {c:?}");
        let ink::claims::Evidence::Metric { measured, .. } = &c.evidence else { panic!("{name}: {c:?}") };
        assert!(measured.value.as_ref().is_err_and(|m| m.contains("reaction")), "{name}: {c:?}");
    }
}

#[test]
fn a_move_does_no_work_in_compliance() {
    let s = solve("(study s (shape (box 4 4 4)) (elastic (E 1000MPa) (nu 0.3)) (fix all -1 (move 1 1 1)))", "s", 1.0);
    assert!(s.report.energy.abs() < 1e-9, "compliance {}", s.report.energy);
    let s = solve("(study s (shape (box 10 10 10)) (elastic (E 1000MPa) (nu 0)) (fix base (+ z 4.5) (dofs z)) (fix press (- 4.5 z) (dofs z) (move 0 0 -0.01)))", "s", 0.5);
    assert!(s.report.energy.abs() < 1e-9 && (s.report.reactions[1].1[2] / -111.1 - 1.0).abs() < 0.01, "compliance {}, {:?}", s.report.energy, s.report.reactions);
}

#[test]
fn moves_are_refused_where_they_mean_nothing() {
    let bar = |physics: &str, fix: &str, extra: &str| {
        format!("(import \"std\")\n(study s (shape (box 20 4 4)) {physics}\n  (fix wall (+ x 9.5)) {fix}\n  (load tip (force 0 0 -1N) (region (- 9 x))) {extra})")
    };
    let elastic = "(elastic (E 1000MPa) (nu 0.3) (density 1000kg/m3))";
    let heat = "(heat (k 20W/m/K))";
    let moved = "(fix end (- 9.5 x) (dofs z) (move 0 0 -0.1))";
    for (physics, fix, extra, msg) in [
        (elastic, moved, "(modes 2)", "a modal study takes no loads"),
        (elastic, "", "(transient (duration 0.01s) (steps 2))", "applies to heat studies"),
        (heat, moved, "", "apply to elastic studies"),
    ] {
        let src =
            bar(physics, fix, extra).replace(if physics == heat { "(fix wall (+ x 9.5))" } else { "" }, if physics == heat { "(temperature wall (+ x 9.5) 20degC)" } else { "" });
        let src = if physics == heat { src.replace("(load tip (force 0 0 -1N) (region (- 9 x)))", "(source tip (power 1W) (region (- 9 x)))") } else { src };
        let e = ink::load_str(&src, "test", Path::new(ROOT)).err().unwrap_or_else(|| panic!("{fix} {extra} loaded"));
        assert!(e.message.contains(msg), "{fix} {extra}: {e:?}");
    }
}

#[test]
fn a_study_field_reads_any_mode() {
    let field = |d: &ink::lang::Doc, name: &str, p: [f64; 3]| {
        let ink::lang::Value::Field(f, _) = d.def(name).unwrap().clone() else { panic!() };
        let t = ink::tape::Tape::new(&d.g, f);
        let what = t.grids.first().and_then(|g| g.source()).map(|s| s.what.clone()).unwrap_or_default();
        (ink::eval::eval_point(&t, &d.ctx(&[], 0.0).unwrap(), p), what)
    };
    let vib = "(body beam (shape (box 100 10 10)) (attr density 7.85g/cm3))
(study vib (shape (shape-of beam)) (elastic (E 200000MPa) (nu 0.3) (density (by-body beam density)))
  (fix wall (+ x 49.5)) (modes 2) (res 1.5))
(def m1 (study-field vib displacement-y (mode 1)))
(def m2 (study-field vib displacement-y (mode 2)))
(def m2z (study-field vib displacement-z (mode 2)))
(def s2 (study-field vib von-mises (mode 2)))";
    let (mut d, ctx) = doc_ctx(vib);
    let (s, _, _) = sim::run_study(&mut d, &ctx, "vib", None, 1e-8).unwrap();
    let tip = [48.0, 0.0, 0.0];
    for (k, def) in [(1, "m1"), (2, "m2")] {
        let want = s.mode(k).unwrap().value_at(tip).unwrap()[1];
        let (got, what) = field(&d, def, tip);
        let hz = s.report.modes[k - 1].0;
        assert!((got - want).abs() < 1e-3, "mode {k}'s tip, y: {got} read, {want} the solution's");
        assert!(
            what.starts_with(&format!("study vib: displacement-y, mode {k}: "))
                && what.ends_with(" Hz, 1 mm peak")
                && (what.split(' ').nth(5).unwrap().parse::<f64>().unwrap() / hz - 1.0).abs() < 1e-3,
            "{what} ({hz} Hz)"
        );
    }
    let (y, z) = (field(&d, "m2", tip).0, field(&d, "m2z", tip).0);
    assert!((y.hypot(z) - 1.0).abs() < 0.1, "mode 2's tip moves 1 mm: {y}, {z}");
    assert!(field(&d, "s2", [-45.0, 0.0, 4.5]).0 > 0.0, "mode 2's stress at the wall");
    let e = format!("{:?}", load(&format!("{vib}\n(def m3 (study-field vib displacement-y (mode 3)))")).err().expect("no mode 3"));
    assert!(e.contains("has no mode 3") && e.contains("gives 2 vibration modes"), "{e}");
}

#[test]
fn by_body_takes_each_bodys_own_property_or_the_default() {
    let load = |attrs: [&str; 3], default: &str| {
        let bodies: String = attrs.iter().enumerate().map(|(i, a)| format!("(body s{i} (shape (move (sphere 1) {} 0 0)) {a})\n", 3 * i)).collect();
        let src = format!("(import \"std\")\n{bodies}(assembly root (instance a s0) (instance b s1) (instance c s2))\n(def e (by-body root E {default}))");
        ink::load_str(&src, "t", Path::new(ROOT)).map(|d| {
            let ink::lang::Value::Field(f, _) = d.def("e").unwrap().clone() else { panic!() };
            let t = ink::tape::Tape::new(&d.g, f);
            [0.0, 3.0, 6.0].map(|x| ink::eval::eval_point(&t, &ink::eval::Ctx::new(0.0, vec![]), [x, 0.0, 0.0]))
        })
    };
    assert_eq!(load(["(attr E 10)", "(attr E 20)", ""], "99").unwrap(), [10.0, 20.0, 99.0]);
    assert_eq!(load(["", "(attr E 10)", "(attr E 20)"], "99").unwrap(), [99.0, 10.0, 20.0]);
    assert!(load(["(attr E 10)", "", "(attr E 20)"], "").is_err() && load(["", "(attr E 10)", "(attr E 20)"], "").is_err());
}

#[test]
fn study_keys_follow_content_not_names() {
    let a = "(param w 10) (param other 1)
(def blk (box 40 w 10)) (body b (shape blk))
(study s (shape (shape-of b)) (elastic (E 2000MPa) (nu 0.3)) (fix f (- x -19)) (load l (force 0 0 -1N) (region (- 19 x))))";
    let b = "(param w 10) (param other 1)
(body b (shape (box 40 w 10)))
(study renamed (shape (shape-of b)) (elastic (E 2000MPa) (nu 0.3)) (fix f (- x -19)) (load l (force 0 0 -1N) (region (- 19 x))))";
    let key = |src: &str, name: &str, ov: &[(String, ink::lang::Given)]| {
        let mut d = doc(src);
        let ctx = d.ctx(ov, 0.0).unwrap();
        sim::study_setup(&mut d, &ctx, name, None, 1e-9).unwrap().0.key(&ctx).unwrap().0
    };
    let k = key(a, "s", &[]);
    assert_eq!(k, key(b, "renamed", &[]));
    assert_ne!(k, key(a, "s", &[("w".into(), 11.0.into())]));
    assert_eq!(k, key(a, "s", &[("other".into(), 5.0.into())]));
}

#[test]
fn cached_studies_keep_which_load_is_which() {
    let study = |name: &str, upper: &str, lower: &str| {
        format!(
            "(study {name} (shape (shape-of bar)) (elastic (E 2000MPa) (nu 0.3))
  (fix wall (+ x 3)) (load upper {upper} (region (- 0.5 z))) (load lower {lower} (region (+ z 0.5))) (res 0.5))"
        )
    };
    let fixes = |name: &str, a: &str, b: &str| {
        format!(
            "(study {name} (shape (shape-of bar)) (elastic (E 2000MPa) (nu 0.3))
  (fix {a} (+ x 3)) (fix {b} (- 3 x)) (load push (force 0 0 -1N) (region (+ x 2))) (res 0.5))"
        )
    };
    let bar = "(body bar (shape (box 8 2 2)))";
    let lower = study("lower", "(force 0 0 0)", "(pressure 1MPa)");
    let after = fixes("after", "right", "left");
    let both = format!("{bar}\n{}\n{lower}\n{}\n{after}", study("upper", "(pressure 1MPa)", "(force 0 0 0)"), fixes("before", "left", "right"));
    let run = |d: &mut ink::lang::Doc, name: &str| {
        let ctx = d.ctx(&[], 0.0).unwrap();
        sim::run_study(d, &ctx, name, None, 1e-9).unwrap().0
    };
    let check = |d: &mut ink::lang::Doc| {
        let s = run(d, "lower");
        assert!(s.value_at([3.0, 0.0, 0.0]).unwrap()[2] > 0.1 && s.field_at_point([-1.0, 0.0, 0.75]).unwrap().0[0] < -10.0, "the pressure acts on 'upper'");
        let s = run(d, "after");
        let r = |n: &str| s.report.reactions.iter().find(|r| r.0 == n).unwrap().1[2];
        assert!(r("right") > 0.9 && r("left") < 0.1, "{:?}", s.report.reactions);
    };
    let mut d = doc(&both);
    run(&mut d, "upper");
    run(&mut d, "before");
    check(&mut d);
    let mut alone = doc(&format!("{bar}\n{lower}\n{after}"));
    check(&mut alone);
}

#[test]
fn thin_walls_bend_accurately() {
    let src = "(body beam (shape (move (box 100 10 4) 50 0 0)))
(study bend (shape (shape-of beam)) (elastic (E 2000MPa) (nu 0.3))
  (fix wall (- x 0.5)) (load tip (force 0 0 -1N) (region (- 99.5 x))))";
    let s = solve(src, "bend", 2.0);
    let (l, i) = (99.25f64, 10.0 * 64.0 / 12.0);
    let theory = l.powi(3) / (3.0 * 2000.0 * i);
    let got = -s.value_at([99.75, 0.0, 0.0]).unwrap()[2];
    assert!((got - theory).abs() < 0.05 * theory, "{got} vs {theory}");
}

#[test]
#[cfg_attr(not(feature = "slow"), ignore = "slow: ./cpu-test.sh --slow")]
fn internal_pressure_gives_lame_hoop_stress() {
    let src = "(def tube (max (- (abs (- (len2 x y) 20)) 1) (- (abs z) 5)))
(body vessel (shape tube))
(study press (shape (shape-of vessel)) (elastic (E 200000MPa) (nu 0.3))
  (fix ends (- 3 (abs z)) (dofs z))
  (fix nospin (max (- (abs x) 1) (- 18 y) (- (abs z) 1)) (dofs x))
  (fix noslide (max (- (abs y) 1) (- 18 x) (- (abs z) 1)) (dofs y))
  (load p (pressure 1MPa) (region (- (len2 x y) 20))))";
    let s = solve(src, "press", 0.5);
    let (sg, _, _) = s.field_at([0.0, -20.0, 0.0]).unwrap();
    assert!((sg[0] - 9.49).abs() < 0.05 * 9.49, "hoop {}", sg[0]);
    let ur: Vec<f64> = [0.0f64, 15.0, 30.0, 45.0, 60.0, 75.0]
        .map(|a| {
            let (c, sn) = (a.to_radians().cos(), a.to_radians().sin());
            let u = s.value_at([20.0 * c, 20.0 * sn, 0.0]).unwrap();
            u[0] * c + u[1] * sn
        })
        .to_vec();
    let (lo, hi) = ur.iter().fold((f64::INFINITY, 0.0f64), |(a, b), &u| (a.min(u), b.max(u)));
    assert!(hi - lo < 0.02 * hi, "radial growth by angle {ur:?}");
}

#[test]
#[cfg_attr(not(feature = "slow"), ignore = "slow: ./cpu-test.sh --slow")]
fn poissons_ratio_is_a_field() {
    let study = |nu: &str| {
        format!(
            "(def bar (max (- x 5) (neg x) (- y 5) (neg y) (- z 100) (neg z)))
(body b (shape bar))
(study pull (shape (shape-of b)) (elastic (E 1000MPa) (nu {nu}))
  (fix sx (- x 0.25) (dofs x))
  (fix sy (- y 0.25) (dofs y))
  (fix sz (- z 0.25) (dofs z))
  (load end (force 0 0 250N) (region (- 99.5 z))))"
        )
    };
    let contraction = |s: &sim::Solution, z: f64| s.value_at([5.0, 2.5, z]).unwrap()[0] - s.value_at([2.5, 2.5, z]).unwrap()[0];
    let mixed = solve(&study("(select (- z 50) 0.1 0.45)"), "pull", 1.0);
    for (z, nu) in [(25.0, 0.1), (75.0, 0.45)] {
        let alone = solve(&study(&nu.to_string()), "pull", 1.0);
        let (got, want) = (contraction(&mixed, z), contraction(&alone, z));
        assert!((got - want).abs() < 0.005 * want.abs(), "z {z}: {got} vs {want} for nu {nu} alone");
        let hand = -nu * 10.0 / 1000.0 * 2.5;
        assert!((got - hand).abs() < 0.06 * hand.abs(), "z {z}: {got} vs {hand} by hand");
    }
}

#[test]
fn stress_probes_read_the_point_not_the_cell() {
    let src = "(def beam (max (- x 60) (neg x) (- (abs y) 2) (- (abs z) 2)))
(body b (shape beam))
(study bend (shape (shape-of b)) (elastic (E 200000MPa) (nu 0.3))
  (fix wall (- x 0.5))
  (load tip (force 0 0 -10N) (region (- 59.5 x))))";
    let s = solve(src, "bend", 1.0);
    let m = 10.0 * 29.75;
    let i = 256.0 / 12.0;
    for z in [1.8f64, 1.2, -1.2, -1.8] {
        let (sg, _, _) = s.field_at_point([30.0, 0.3, z]).unwrap();
        let want = m * z / i;
        assert!((sg[0] - want).abs() < 0.06 * m * 2.0 / i, "z {z}: {} vs {want}", sg[0]);
    }
    let (a, _, _) = s.field_at([30.0, 0.3, 1.2]).unwrap();
    let (b, _, _) = s.field_at([30.0, 0.3, 1.8]).unwrap();
    assert_eq!(a[0], b[0]);
}

#[test]
fn torque_loads_twist_a_shaft() {
    let src = "(def rod (max (- (len2 x y) 5) (neg z) (- z 60)))
(body b (shape rod))
(study twist (shape (shape-of b)) (elastic (E 200000MPa) (nu 0.3))
  (fix base (- z 1))
  (load drive (torque 0 0 10000N*mm) (region (- 55 z))))";
    let s = solve(src, "twist", 0.5);
    let j = std::f64::consts::PI * 625.0 / 2.0;
    let g = 200000.0 / 2.6;
    let rate = 10000.0 / (g * j);
    let du = s.value_at([5.0, 0.0, 40.0]).unwrap()[1] - s.value_at([5.0, 0.0, 20.0]).unwrap()[1];
    assert!((du - rate * 20.0 * 5.0).abs() < 0.01 * rate * 100.0, "twist {du} vs {}", rate * 100.0);
    let (sg, _, _) = s.field_at_point([3.5, 0.0, 30.0]).unwrap();
    assert!((sg[4] - 10000.0 * 3.5 / j).abs() < 0.02 * 10000.0 * 3.5 / j, "shear {}", sg[4]);
    let r: f64 = s.report.reactions.iter().map(|(_, v)| v[0].abs() + v[1].abs() + v[2].abs()).sum();
    assert!(r < 1e-6 * 10000.0, "net reaction {r}");
}

#[test]
#[cfg_attr(not(feature = "slow"), ignore = "slow: ./cpu-test.sh --slow")]
fn normal_only_supports_slide_freely() {
    let src = "(def blk (move (box 10 10 20) 5 5 10))
(body b (shape (rotate-x blk 30)))
(study press (shape (shape-of b)) (elastic (E 1000MPa) (nu 0.3))
  (fix bottom (rotate-x (max (- z 0.3) (- (abs (- x 5)) 4.99) (- (abs (- y 5)) 4.99)) 30) (dofs normal))
  (fix symx (rotate-x (max (- x 0.3) (- (abs (- y 5)) 4.99) (- (abs (- z 10)) 9.99)) 30) (dofs normal))
  (fix symy (rotate-x (max (- y 0.3) (- (abs (- x 5)) 4.99) (- (abs (- z 10)) 9.99)) 30) (dofs normal))
  (load top (force 0 125N -216.506N) (region (rotate-x (- 19.7 z) 30))))";
    let s = solve(src, "press", 0.5);
    let (c, sn) = (30f64.to_radians().cos(), 30f64.to_radians().sin());
    let w = [0.0, -sn, c];
    for p in [[5.0, -2.5, 12.0], [8.0, -4.0, 15.0], [2.0, 1.0, 6.0]] {
        let (sg, vm, _) = s.field_at_point(p).unwrap();
        let m = [[sg[0], sg[3], sg[5]], [sg[3], sg[1], sg[4]], [sg[5], sg[4], sg[2]]];
        let sww: f64 = (0..3).map(|i| (0..3).map(|j| w[i] * m[i][j] * w[j]).sum::<f64>()).sum();
        assert!((sww + 2.5).abs() < 0.05, "sigma along the axis at {p:?}: {sww}");
        assert!((vm - 2.5).abs() < 0.08, "uniaxial at {p:?}: von Mises {vm}");
    }
}

const SIMPLY_SUPPORTED: &str = "(body b (shape (move (box 210 10 10) 100 0 0)))
(study ss (shape (shape-of b)) (elastic (E 70000MPa) (nu 0.3))
  (fix pin (- (len2 x (+ z 5)) 1) (pivot (at 0 0 -5) (axis 0 1 0)))
  (fix roller (- (len2 (- x 200) (+ z 5)) 1) (dofs z) (pivot (at 200 0 -5) (axis 0 1 0)))
  (load mid (force 0 0 -100N) (region (- (abs (- x 100)) 1))))";

#[test]
fn directions_without_a_length_are_refused_in_supports() {
    let load = |src: String| ink::load_str(&format!("(import \"std\")\n{src}"), "test", Path::new(ROOT)).err().map(|e| e.message);
    let named = "(body bar (shape (box 100 10 10)))\n(study pull (shape (shape-of bar)) (elastic (E 1000MPa) (nu 0))\n  (fix wall (face bar (normal 0 0 0) (depth 0.5))) (load pull (force 1000N 0 0) (region (- x 49))))";
    for (src, msg) in [
        (SIMPLY_SUPPORTED.replacen("(axis 0 1 0)", "(axis 0 0 0)", 1), "a direction must be nonzero"),
        (SIMPLY_SUPPORTED.replacen("(dofs z)", "(dofs z) (slide 0 0 0)", 1), "a direction must be nonzero"),
        (named.to_string(), "normal must be non-zero"),
    ] {
        assert!(load(src.clone()).is_some_and(|m| m.contains(msg)), "{src}: {:?}", load(src.clone()));
    }
}

fn study_error(src: &str) -> String {
    try_solve(src, "s", None).err().expect("the study solved").message
}

#[test]
fn balanced_loads_leave_a_mechanism_at_rest() {
    let src = "(body l (shape (subtract (move (box 110 12 6) 45 0 0) (cylinder-z 3 20))))
(study s (shape (shape-of l)) (elastic (E 70000MPa) (nu 0.3))
  (fix pin (- (len2 x y) 4.5) (pivot (at 0 0 0) (axis 0 0 1)))
  (load pull (force 100N 0 0) (region (- 95 x)))
  (res 1))";
    let s = solve(src, "s", 1.0);
    let w = &s.report.warnings;
    assert!(w.len() == 1 && ["(0, 0, 1)", "(0, 0, -1)"].iter().any(|a| w[0].contains(&format!("turn about the axis along {a} through (0, 0, 0)"))), "{w:?}");
    let (_, vm, _) = s.field_at_point([50.0, 0.0, 0.0]).unwrap();
    assert!((vm - 100.0 / 72.0).abs() < 0.02 * 100.0 / 72.0, "stress {vm}");
    let u = s.value_at([50.0, 0.0, 0.0]).unwrap();
    assert!(u[1].abs() < 0.01 * u[0], "no turn: {u:?}");
}

#[test]
fn claims_on_simulated_fields_are_numerical() {
    let src = "(def bar (move (box 20 4 4) 10 0 0))
(study s (shape bar) (elastic (E 2000MPa) (nu 0.3)) (fix wall (- x 0.5)) (load tip (force 0 0 -10N) (region (- 19.5 x))) (res 1))
(def stress (study-field s von-mises))
(def graded (max bar (- stress 1e9)))
(require inside-box (subset graded (box 100 100 100)))
(require plain (subset bar (box 100 100 100)))";
    let d = doc(src);
    let measured = |n: &str| d.asserts.iter().find(|a| a.name == n).is_some_and(|a| d.inexact(&d.claim_roots(&a.claim), &[]).any());
    assert!(measured("inside-box") && !measured("plain"));
}

#[test]
fn a_result_holds_its_boundary_value_outside_its_grid() {
    let src = "(def bracket (max (box 80 20 6) (neg (move (cylinder-z 4 10) 10 0 0))))
(study bend (shape bracket) (elastic (E 2000MPa) (nu 0.35))
  (fix wall (+ x 39.5)) (load tip (force 0 0 -40N) (region (- 38 x))) (res 1))
(def dz (study-field bend displacement-z))";
    let (d, ctx) = doc_ctx(src);
    let ink::lang::Value::Field(f, _) = d.def("dz").unwrap().clone() else { panic!() };
    let t = ink::tape::Tape::new(&d.g, f);
    let at = |p: [f64; 3]| ink::eval::eval_point(&t, &ctx, p);
    let (_, hi) = t.grids[0].corners();
    let edge = at([hi[0], 0.0, 0.0]);
    assert!(edge < -5.0, "the tip bends down: {edge}");
    for x in [hi[0] + 3.0, hi[0] + 20.0, hi[0] + 200.0] {
        assert_eq!(at([x, 0.0, 0.0]), edge, "at x = {x}, {} past the grid", x - hi[0]);
    }
}

#[test]
fn materials_come_from_the_ir_library() {
    let petg = ink::materials::lookup("petg").unwrap();
    assert_eq!((petg["E"].as_f64(), petg["nu"].as_f64(), petg["name"].as_str()), (Some(1500.0), Some(0.38), Some("petg")));
    assert_eq!(ink::materials::lookup("stainless-304").unwrap()["yield"].as_f64(), Some(210.0));
    for m in ["glass", "cast-iron", "tungsten-carbide", "borosilicate-glass", "polystyrene", "tpu"] {
        assert!(ink::materials::lookup(m).unwrap().get("yield").is_none(), "{m}");
    }
    assert!(ink::materials::lookup("glass").unwrap().get("tensile").is_none());
    assert_eq!(ink::materials::lookup("glass").unwrap()["bending"].as_f64(), Some(45.0));
    for (spelling, name) in [
        ("PETG", "petg"),
        ("al6061", "aluminum-6061"),
        ("stainless_304", "stainless-304"),
        ("aluminium", "aluminum-6061"),
        ("Stainless Steel", "stainless-304"),
        ("acetal", "pom"),
        ("PP", "polypropylene"),
    ] {
        assert!(ink::materials::lookup(spelling).is_none(), "{spelling}");
        assert_eq!(ink::materials::instead(spelling), Some(name), "{spelling}");
    }
    assert_eq!(ink::materials::instead("unobtainium"), None);
    assert_eq!(ink::materials::names().len(), 30);
    assert_eq!(ink::materials::fluids(), ["water-liquid-20c-1bar", "air-unspecified-reference", "oil-unspecified-reference"]);
    assert_eq!(ink::materials::lookup("water").unwrap()["viscosity"].as_f64(), Some(0.00100160));
}

#[test]
fn fix_options_are_checked() {
    let study = |fix: &str| {
        format!(
            "(import \"std\")\n(body bar (shape (move (box 20 1 4) 10 0 0)))\n(study s (shape (shape-of bar)) (elastic (material petg))\n  \
             (fix base (- x 0.5))\n  {fix}\n  (load pull (force 1N 0 0) (region (- 19.5 x))) (res 0.5))"
        )
    };
    for (fix, msg) in [
        ("(fix drive (- 19.5 x) (dofs y) (value 0.5))", "unknown fix option 'value'"),
        ("(fix drive (- 19.5 x) (dofs y) (dofs x))", "dofs given twice"),
        ("(fix drive (- 19.5 x) (dofs normal y))", "stands alone"),
        ("(fix drive (- 19.5 x) (dofs))", "at least one"),
        ("(fix drive (- 19.5 x) y)", "must be a list"),
        ("(fix drive (- 19.5 x) (pivot (axis 0 0 1)))", "pivot needs (at x y z)"),
        ("(fix drive (- 19.5 x) (pivot (at 0 0)))", "at takes three numbers"),
        ("(fix drive (- 19.5 x) (pivot (at 0 0 0) (spin 1)))", "pivot takes (at x y z)"),
        ("(fix drive (- 19.5 x) (slide 0 0 0))", "nonzero"),
        ("(fix drive (- 19.5 x) (move 1 0))", "three displacements"),
        ("(fix drive (- 19.5 x) (move 0 0 1) (move 0 0 1))", "move given twice"),
        ("(fix drive (- 19.5 x) (move 0 0 (* 1mm/s t)))", "not t"),
        ("(fix drive (- 19.5 x) (dofs y) (move 0.1 0 0))", "along x, which the fix's (dofs ...) leave free"),
        ("(fix drive (- 19.5 x) (push-only 0 0 1))", "unknown fix option 'push-only'"),
    ] {
        let e = ink::load_str(&study(fix), "test", Path::new(ROOT)).err().unwrap_or_else(|| panic!("{fix} loaded"));
        assert!(e.message.contains(msg) && e.line == 5 && e.hint.as_deref().is_some_and(|h| h.contains("(dofs x y z)")), "{fix}: {e:?}");
    }
    let s = try_solve(&study("(fix drive (- 19.5 x) (dofs y))"), "s", None).unwrap();
    let ux = s.value_at([19.75, 0.0, 0.0]).unwrap()[0];
    let e_modulus = ink::materials::lookup("petg").unwrap()["E"].as_f64().unwrap();
    assert!((ux / (19.5 / (e_modulus * 4.0)) - 1.0).abs() < 0.1, "ux {ux}");
    let e = try_solve(&study("(fix drive (- 19.5 x) (dofs y) (slide 1 0 0))"), "s", None).err().unwrap();
    assert!(e.message.contains("moves nothing the fix holds"), "{e:?}");
}

fn toleranced(src: &str, overrides: &[(String, ink::lang::Given)]) -> Result<ink::view::ModelView, ink::InkError> {
    let d = doc(src);
    let ctx = d.ctx(overrides, 0.0).unwrap();
    let mut v = ink::view::ModelView::new(d, ctx);
    let spans = v.declared_spans()?;
    v.set_param_spans(&spans)?;
    Ok(v)
}

#[test]
fn material_the_samples_miss_beside_a_part_is_not_settled_and_a_plain_part_is() {
    let part = |extra: &str| {
        format!(
            "(def bar (box 10 4 4))
(def posts (min (move (box 1 1 1.4) -4.5 0 2.6) (move (box 1 1 1.4) 4.5 0 2.6)))
(def body (min bar posts {extra}))
(study s (shape body) (elastic (E 10000MPa) (nu 0) (density 1000kg/m3)) (fix wall (+ x 4.5)) (load pull (force 10N 0 0) (region (- x 4.5))) (res 1))
(require stiff (max-displacement s < 1))"
        )
    };
    for web in ["(move (box 10 1 0.001) 0 0 3.2)", "(move (box 10 4 0.005) 0 0 3.2)", "(sqrt (max 0 (move (box 9 0.02 0.02) 0 0 3.25)))"] {
        let c = checks(&part(web)).remove(0).1;
        assert!(c.status == ink::claims::Status::Unknown && format!("{c:?}").contains("samples missed"), "{web}: {c:?}");
    }
    let c = checks(&part("")).remove(0).1;
    assert_eq!(c.status, ink::claims::Status::Holds, "{c:?}");
}

#[test]
fn material_the_samples_miss_beside_a_face_they_see_is_not_settled_however_near() {
    let beam = |extra: &str| {
        let rods = |zs: &[f64]| {
            let r: Vec<String> = zs.iter().flat_map(|z| (1..8).map(move |k| format!("(sqrt (max 0 (move (box 20.4 0.03 0.03) 9.7 {} {z})))", 0.25 * k as f64))).collect();
            format!("(min {})", r.join(" "))
        };
        let extra = match extra {
            "rows" => rods(&[-0.25, -0.5, -0.75, -1.0]),
            "near" => rods(&[-0.0775]),
            "web" => "(sqrt (max 0 (move (box 19 0.02 0.8) 9.5 1 -0.4)))".to_string(),
            _ => String::new(),
        };
        format!(
            "(def block (move (box 4 2 4.5) -2 1 0.25))
(def beam (move (box 20 2 0.5) 10 1 0.25))
(def tab (move (box 0.5 2 1.6) 19.75 1 -0.3))
(study s (shape (min block beam tab {extra})) (elastic (E 200000MPa) (nu 0.3)) (fix root (- x -3.99)) (load tip (force 0 0 -0.01N) (region (- 19.9 x))) (res 0.25))
(require stiff (max-displacement s < 0.005))"
        )
    };
    for extra in ["rows", "near", "web"] {
        let c = checks(&beam(extra)).remove(0).1;
        assert!(c.status == ink::claims::Status::Unknown && format!("{c:?}").contains("samples missed"), "{extra}: {c:?}");
    }
    let c = checks(&beam("")).remove(0).1;
    assert_eq!(c.status, ink::claims::Status::Fails, "{c:?}");
    let s = 0.0625_f64;
    let rods_above: Vec<String> = (1..8).map(|k| format!("(sqrt (max 0 (move (box 20.4 0.03 0.03) 9.7 {} {})))", 0.25 * k as f64, 0.4 * s)).collect();
    let thin_plate = format!(
        "(def block (move (box 4 2 4.5) -2 1 0.25))
(def plate (move (box 20 2 {}) 10 1 {}))
(def tab (move (box 0.5 2 1.6) 19.75 1 0.25))
(study s (shape (min block plate tab (min {}))) (elastic (E 200000MPa) (nu 0.3)) (fix root (- x -3.99)) (load tip (force 0 0 0.01N) (region (- 19.9 x))) (res 0.25))
(require stiff (max-displacement s < 1))",
        0.8 * s,
        -0.45 * s,
        rods_above.join(" ")
    );
    let c = checks(&thin_plate).remove(0).1;
    assert!(c.status == ink::claims::Status::Unknown && format!("{c:?}").contains("samples missed"), "thin plate: {c:?}");
}

#[test]
fn a_foil_the_cells_drop_as_slivers_is_not_settled_and_a_faces_own_skin_is() {
    let beam = |foil: &str| {
        let foils: Vec<String> = [-0.25, -0.5, -0.75, -1.0].iter().map(|z| format!("(move (box 20.4 1.8 {foil}) 9.7 1 {z})")).collect();
        let extra = if foil.is_empty() { String::new() } else { format!("(min {})", foils.join(" ")) };
        format!(
            "(def block (move (box 4 2 4.5) -2 1 0.25))
(def beam (move (box 20 2 0.5) 10 1 0.25))
(def tab (move (box 0.5 2 1.6) 19.75 1 -0.3))
(study s (shape (min block beam tab {extra})) (elastic (E 200000MPa) (nu 0.3)) (fix root (- x -3.99)) (load tip (force 0 0 0.01N) (region (- 19.9 x))) (res 0.25))
(require stiff (max-displacement s < 0.005))"
        )
    };
    for foil in ["0.002", "0.001"] {
        let c = checks(&beam(foil)).remove(0).1;
        assert!(c.status == ink::claims::Status::Unknown && format!("{c:?}").contains("drops as a sliver"), "{foil}: {c:?}");
    }
    let c = checks(&beam("")).remove(0).1;
    assert_eq!(c.status, ink::claims::Status::Fails, "{c:?}");
    for fix in ["(fix wall (- x 1.5))", "(fix top (- z 0.9))"] {
        let src = format!(
            "(def bar (max (- (abs (- x 10)) 10) (- (abs y) 1) (- z 1.0001) (- -1 z)))
(study s (shape bar) (elastic (E 1000MPa) (nu 0)) {fix} (load tip (pressure -10MPa) (region (- 19.999 x))) (res 0.5))
(require stiff (max-displacement s < 1))"
        );
        let r = solve(&src, "s", 0.5).report;
        let sheet = 20.0 * 2.0 * 1e-4;
        assert!(
            ((r.volume - 80.0) / sheet - 1.0).abs() < 1e-6 && r.sliver_volume < 1e-6 * sheet && r.incomplete.is_empty(),
            "{fix}: {} mm^3 total with {} mm^3 dropped, {:?}",
            r.volume,
            r.sliver_volume,
            r.incomplete.iter().map(|e| e.reason(&r)).collect::<Vec<_>>()
        );
        if fix.contains("wall") {
            let c = checks(&src).remove(0).1;
            assert_eq!(c.status, ink::claims::Status::Holds, "{c:?}");
        }
    }
}

fn fork(long: f64, tie: Option<(f64, f64, f64, Option<f64>)>, dy: f64, tilt: f64) -> String {
    let turned = |f: String| if tilt == 0.0 { f } else { format!("(rotate-z {f} {tilt})") };
    let tie = tie.map(|(over, thick, z, reach)| {
        let (lo, hi) = (reach.map_or(-0.225, |r| 0.125 - r) + dy, 0.225 + dy);
        format!("(move (box {over} {} {thick}) {} {} {z})", hi - lo, long - 0.5 * over, 0.5 * (lo + hi))
    });
    slotted(long, 0.25, tie.as_deref(), dy, &turned)
}

fn slotted(long: f64, slot: f64, tie: Option<&str>, dy: f64, turned: &dyn Fn(String) -> String) -> String {
    let (tied, with) = tie.map_or((String::new(), ""), |t| (format!("(def tie {t})\n"), " tie"));
    format!(
        "(def root (move (box 4 {} 2) -2 {dy} 0))
(def a (move (box {long} 4 2) {mid} {} 0))
(def b (move (box {long} 4 2) {mid} {} 0))
{tied}(study s (shape {}) (elastic (E 200000MPa) (nu 0.3)) (fix wall {}) (load tip (force 0 1N 0) (region {})) (res 1))",
        8.0 + slot,
        2.0 + 0.5 * slot + dy,
        -2.0 - 0.5 * slot + dy,
        turned(format!("(min root a b{with})")),
        turned("(- x -3.5)".into()),
        turned(format!("(max (- {} x) (- {dy} y))", long - 0.5)),
        mid = 0.5 * long,
    )
}

fn said(src: &str) -> (f64, Vec<String>) {
    let sol = solve(src, "s", 1.0);
    (sol.max_nodal().unwrap().value, sol.report.incomplete.iter().map(|e| e.reason(&sol.report)).collect())
}

fn missed_tie(why: &[String]) -> bool {
    why.iter().any(|w| w.contains("samples missed") && w.contains("places apart"))
}

fn tied(slot: f64, tie: &str, dy: f64) -> String {
    slotted(10.0, slot, Some(tie), dy, &|f| f)
}

fn foil(slot: f64, over: f64, z: f64, dy: f64, short: f64) -> String {
    let (lo, hi) = (if short > 0.0 { short - 0.5 * slot } else { -0.5 * slot - 0.1 } + dy, 0.5 * slot + 0.1 + dy);
    format!("(move (box {over} {} 0.002) {} {} {z})", hi - lo, 10.0 - 0.5 * over, 0.5 * (lo + hi))
}

fn fork_reads(tie: Option<(f64, f64, f64, Option<f64>)>, dy: f64, tilt: f64) -> (f64, Vec<String>) {
    let sol = solve(&fork(10.0, tie, dy, tilt), "s", 1.0);
    (sol.max_nodal().unwrap().value, sol.report.incomplete.iter().map(|e| e.reason(&sol.report)).filter(|w| w.contains("sliver")).collect())
}

fn tie_dropped(why: &[String]) -> bool {
    why.iter().any(|w| w.contains("drops as a sliver") && w.contains("2 places apart"))
}

#[test]
fn a_foil_of_slivers_tying_a_slot_narrower_than_a_cell_is_not_settled() {
    let (untied, why) = fork_reads(None, 0.0, 0.0);
    assert!(why.is_empty(), "untied: {why:?}");
    for over in [1.0, 2.0, 3.0, 4.0] {
        let (read, why) = fork_reads(Some((over, 0.002, 0.0, None)), 0.0, 0.0);
        assert!((read / untied - 1.0).abs() < 1e-3 && tie_dropped(&why), "tied over {over} mm: {read}, as untied {untied}, {why:?}");
    }
    let (kept, why) = fork_reads(Some((2.0, 0.008, 0.0, None)), 0.0, 0.0);
    assert!(kept < 0.6 * untied && why.is_empty(), "kept: {kept} for {untied}, {why:?}");
    let (read, why) = fork_reads(Some((4.0, 0.002, 0.0, Some(0.125))), 0.0, 0.0);
    assert!((read / untied - 1.0).abs() < 1e-3 && why.is_empty(), "on one tine: {read} for {untied}, {why:?}");
    let (_, why) = fork_reads(Some((0.02, 0.002, 0.0, None)), 0.0, 0.0);
    assert!(tie_dropped(&why), "0.02 mm ribbon tie: {why:?}");
    let rot_x = "(def root (move (box 4 8.25 2) -2 0 0))
(def a (move (box 10 4 2) 5 2.125 0))
(def b (move (box 10 4 2) 5 -2.125 0))
(def tie (move (box 2 0.45 0.002) 9 0 0))
(study s (shape (rotate-x (min root a b tie) 3)) (elastic (E 200000MPa) (nu 0.3))
  (fix wall (rotate-x (- x -3.5) 3))
  (load tip (force 0 1N 0) (region (rotate-x (max (- 9.5 x) (- 0 y)) 3))) (res 1))";
    let sol = solve(rot_x, "s", 1.0);
    let why: Vec<String> = sol.report.incomplete.iter().map(|e| e.reason(&sol.report)).filter(|w| w.contains("sliver")).collect();
    assert!(tie_dropped(&why), "3-deg rotate-x tie: {why:?}");
}

#[test]
fn a_foil_tying_a_narrow_slot_is_not_settled_off_the_cells_planes() {
    for (dy, over) in [(0.03, 1.0), (0.0625, 4.0)] {
        let (untied, why) = fork_reads(None, dy, 0.0);
        assert!(why.is_empty(), "untied, {dy} off: {why:?}");
        let (read, why) = fork_reads(Some((over, 0.002, 0.0, None)), dy, 0.0);
        assert!((read / untied - 1.0).abs() < 1e-3 && tie_dropped(&why), "tied over {over} mm, {dy} off: {read}, as untied {untied}, {why:?}");
        let (read, why) = fork_reads(Some((over, 0.002, 0.0, Some(0.125))), dy, 0.0);
        assert!((read / untied - 1.0).abs() < 1e-3 && why.is_empty(), "on one tine, {dy} off: {read} for {untied}, {why:?}");
    }
}

#[test]
#[cfg_attr(not(feature = "slow"), ignore = "slow: ./cpu-test.sh --slow")]
fn a_foil_tying_a_narrow_slot_is_not_settled_turned_across_the_cells() {
    let (_, why) = fork_reads(Some((2.0, 0.002, 0.0, None)), 0.0, 3.0);
    assert!(tie_dropped(&why), "tied: {why:?}");
    let (_, why) = fork_reads(Some((2.0, 0.002, 0.0, Some(0.125))), 0.0, 3.0);
    assert!(why.is_empty(), "on one tine: {why:?}");
}

#[test]
fn a_foil_the_samples_miss_tying_a_narrow_slot_is_not_settled() {
    let sol = solve(&fork(40.0, Some((2.0, 0.002, 0.31, None)), 0.0, 0.0), "s", 1.0);
    assert!(sol.report.incomplete.iter().any(|e| e.reason(&sol.report).contains("2 places apart")));
    let (read, why) = said(&fork(40.0, Some((2.0, 0.002, 0.3, None)), 0.0, 0.0));
    assert!((read - 0.011317).abs() < 2e-6 && missed_tie(&why), "read {read}, {why:?}");
    let (bare, why) = said(&slotted(10.0, 0.25, None, 0.0, &|f| f));
    assert!(why.is_empty(), "untied: {why:?}");
    for (dy, z) in [(0.0, 0.075), (0.03, 0.3)] {
        let (read, why) = said(&tied(0.25, &foil(0.25, 2.0, z, dy, 0.0), dy));
        assert!((read / bare - 1.0).abs() < 0.01 && missed_tie(&why), "{dy} off, at z {z}: read {read} for {bare}, {why:?}");
    }
}

#[test]
fn a_foil_the_samples_miss_on_one_face_of_a_slot_is_that_faces_own() {
    for (short, z, dy) in [(0.125, 0.3, 0.0), (0.01, 0.075, 0.0), (0.05, 0.3, 0.1)] {
        let (_, why) = said(&tied(0.25, &foil(0.25, 2.0, z, dy, short), dy));
        assert!(why.is_empty(), "{short} mm short of tine b at z {z}, {dy} off: {why:?}");
    }
}

#[test]
fn a_foil_the_samples_miss_tying_a_wider_slot_or_tilted_is_not_settled() {
    let (_, why) = said(&slotted(10.0, 0.5, None, 0.0, &|f| f));
    assert!(why.is_empty(), "a slot of 0.5, untied: {why:?}");
    let (_, why) = said(&tied(0.5, &foil(0.5, 2.0, 0.075, 0.0, 0.0), 0.0));
    assert!(missed_tie(&why), "a slot of 0.5, tied: {why:?}");
    let (_, why) = said(&tied(0.5, &foil(0.5, 2.0, 0.075, 0.0, 0.1), 0.0));
    assert!(why.is_empty(), "a slot of 0.5, a foil on one face: {why:?}");
    let (_, why) = said(&tied(0.25, "(move (rotate-x (box 2 0.45 0.002) 3) 9 0 0.3)", 0.0));
    assert!(missed_tie(&why), "the foil turned about x: {why:?}");
}

#[test]
fn a_tilted_foil_across_a_shifted_slot_is_not_settled() {
    for dy in [0.125, 0.625] {
        for turn in [2.0, 2.5, -3.0] {
            let (_, why) = said(&tied(0.25, &format!("(move (rotate-x (box 2 0.45 0.002) {turn}) 9 {dy} 0.3)"), dy));
            assert!(missed_tie(&why) || tie_dropped(&why), "{turn} degrees, {dy} off: {why:?}");
        }
    }
    for (wide, z, turn) in [(0.05, 0.3, 2.5), (0.15, 0.3, 2.5), (2.0, 0.55, 2.5), (2.0, 0.26, 3.0), (2.0, 0.36, -3.0)] {
        let (_, why) = said(&tied(0.25, &format!("(move (rotate-x (box {wide} 0.45 0.002) {turn}) {} 0.125 {z})", 10.0 - 0.5 * wide), 0.125));
        assert!(missed_tie(&why) || tie_dropped(&why), "{wide} mm wide at z {z}, {turn} degrees: {why:?}");
    }
    for side in [1.0, -1.0] {
        let (_, why) = said(&tied(0.25, &format!("(move (rotate-x (box 2 0.2125 0.002) 3) 9 {} 0.3)", 0.125 + side * 0.13125), 0.125));
        assert!(why.is_empty(), "from the face on side {side}: {why:?}");
    }
}

#[test]
fn a_ribbon_the_samples_miss_between_the_planes_through_them_is_not_settled() {
    let (_, why) = said(&tied(0.25, "(move (box 0.02 0.45 0.002) 9.99 0 0.3)", 0.0));
    assert!(missed_tie(&why), "the ribbon: {why:?}");
    let (_, why) = said(&tied(0.25, "(move (box 0.02 0.225 0.002) 9.99 0.1125 0.3)", 0.0));
    assert!(why.is_empty(), "the ribbon on one face: {why:?}");
}

#[test]
fn a_ribbon_across_a_slot_a_sample_wide_that_its_split_cells_miss_is_not_settled() {
    for dy in [0.125, 0.375, 0.625, 0.875] {
        for wide in [0.03, 0.05, 0.08] {
            let (_, why) = said(&tied(0.25, &format!("(move (box {wide} 0.45 0.002) {} {dy} 0.3)", 9.0 - 0.5 * wide), dy));
            assert!(missed_tie(&why), "{wide} mm wide, {dy} off: {why:?}");
        }
    }
    let (_, why) = said(&tied(0.25, "(move (box 0.05 0.225 0.002) 8.975 0.2375 0.3)", 0.125));
    assert!(why.is_empty(), "on one face: {why:?}");
}

#[test]
fn a_speck_found_first_in_a_cell_hides_no_tie_in_it() {
    let speck = "(sqrt (max 0 (move (box 0.05 0.05 0.05) 9.125 0.06 0.6)))";
    let (_, why) = said(&tied(0.25, speck, 0.0));
    assert!(why.is_empty(), "the speck: {why:?}");
    let (_, why) = said(&tied(0.25, &format!("(min {speck} (move (box 0.02 0.45 0.002) 9.99 0 0.3))"), 0.0));
    assert!(missed_tie(&why), "the speck and the ribbon: {why:?}");
}

#[test]
fn a_speck_or_a_second_foil_past_a_foil_hides_no_tie() {
    let speck = "(sqrt (max 0 (move (box 0.025 0.025 0.025) 9.99 0 0.28)))";
    let (_, why) = said(&tied(0.25, &format!("(min {speck} (move (box 0.02 0.45 0.002) 9.99 0 0.3))"), 0.0));
    assert!(missed_tie(&why), "the speck and the ribbon: {why:?}");
    let (_, why) = said(&tied(0.25, &format!("(min {} {})", foil(0.25, 2.0, 0.075, 0.0, 0.0), foil(0.25, 2.0, 0.105, 0.0, 0.0)), 0.0));
    assert!(missed_tie(&why), "two foils 0.03 mm apart: {why:?}");
}

#[test]
fn a_foil_the_samples_miss_tying_a_slot_from_its_root_is_not_settled() {
    for over in [6.0, 1.0] {
        let (_, why) = said(&tied(0.25, &format!("(move (box {} 0.45 0.002) {} 0 0.3)", over + 0.2, 0.5 * over - 0.1), 0.0));
        assert!(missed_tie(&why), "from the root over {over} mm: {why:?}");
    }
    let (_, why) = said(&tied(0.25, "(move (box 0.325 0.45 0.002) -0.0375 0 0.3)", 0.0));
    assert!(why.is_empty(), "from the root over 0.125 mm: {why:?}");
}

#[test]
fn a_foil_the_samples_miss_from_the_root_of_a_slot_on_the_cells_planes_is_not_settled() {
    let (_, why) = said(&slotted(10.0, 0.25, None, 0.125, &|f| f));
    assert!(why.is_empty(), "untied: {why:?}");
    for (long, over) in [(10.0, 2.5), (3.0, 2.75)] {
        let tie = format!("(move (box {} 0.45 0.002) {} 0.125 0.3)", over + 0.2, 0.5 * over - 0.1);
        let (_, why) = said(&slotted(long, 0.25, Some(&tie), 0.125, &|f| f));
        assert!(missed_tie(&why), "tines {long} mm long, from the root over {over} mm: {why:?}");
    }
}

#[test]
fn a_foil_the_samples_miss_beside_another_or_bent_is_followed_as_one() {
    let (lo, hi, over) = (0.225, -0.225, "2");
    let bent = format!(
        "(min (move (box {over} {} 0.002) 9 {} 0.3) (move (box {over} 0.002 0.302) 9 0.06 0.45) (move (box {over} {} 0.002) 9 {} 0.6))",
        lo - 0.06,
        0.5 * (lo + 0.06),
        0.06 - hi,
        0.5 * (0.06 + hi)
    );
    let beside = format!("(min {} {})", foil(0.25, 2.0, 0.30078, 0.0, 0.05), foil(0.25, 2.0, 0.3046875, 0.0, 0.0));
    for tie in [bent, beside] {
        let mut told = Vec::new();
        for threads in [1, 2, 4] {
            let pool = rayon::ThreadPoolBuilder::new().num_threads(threads).build().unwrap();
            told.push(pool.install(|| said(&tied(0.25, &tie, 0.0)).1));
        }
        assert!(missed_tie(&told[0]) && told.iter().all(|w| *w == told[0]), "{tie}: {told:?}");
    }
}

#[test]
#[cfg_attr(not(feature = "slow"), ignore = "slow: ./cpu-test.sh --slow")]
fn a_foil_the_samples_miss_tying_a_slot_is_told_at_every_height() {
    for dy in [0.0, 0.0625] {
        let (bare, why) = said(&slotted(10.0, 0.25, None, dy, &|f| f));
        assert!(why.is_empty(), "untied, {dy} off: {why:?}");
        for k in 0..40 {
            let z = -0.975 + 0.05 * k as f64;
            let (read, why) = said(&tied(0.25, &foil(0.25, 2.0, z, dy, 0.0), dy));
            let told = why.iter().any(|w| w.contains("2 places apart"));
            assert!(told || read < 0.7 * bare && why.is_empty(), "{dy} off, at z {z}: read {read} for {bare}, {why:?}");
        }
    }
}

#[test]
#[cfg_attr(not(feature = "slow"), ignore = "slow: ./cpu-test.sh --slow")]
fn a_foil_the_samples_miss_tying_a_slot_is_told_whatever_its_width_length_or_turn() {
    let level = |f: String| f;
    let told =
        |why: &[String]| why.iter().any(|w| (w.contains("samples missed") || w.contains("drops as a sliver")) && (w.contains("places apart") || w.contains("more than a tip's")));
    for slot in [0.25, 0.3, 0.4, 0.5] {
        for dy in [0.0, 0.03, 0.1, 0.2] {
            let (_, why) = said(&slotted(10.0, slot, None, dy, &level));
            assert!(why.is_empty(), "a slot of {slot}, {dy} off, untied: {why:?}");
            for z in [0.075, 0.3] {
                for over in [1.0, 2.0, 4.0] {
                    let (_, why) = said(&tied(slot, &foil(slot, over, z, dy, 0.0), dy));
                    assert!(told(&why), "a slot of {slot}, {dy} off, tied over {over} mm at z {z}: {why:?}");
                }
                for short in [0.1, 0.5 * slot] {
                    let (_, why) = said(&tied(slot, &foil(slot, 2.0, z, dy, short), dy));
                    assert!(!why.iter().any(|w| w.contains("samples missed")), "a slot of {slot}, {dy} off, a foil {short} mm short at z {z}: {why:?}");
                }
            }
        }
    }
    for turn in ["rotate-x (box 2 0.45 0.002) 3", "rotate-x (box 2 0.45 0.002) -3", "rotate-z (box 2 0.45 0.002) 10", "rotate-z (box 0.02 0.5 0.002) 20"] {
        for z in [0.075, 0.3] {
            let (_, why) = said(&tied(0.25, &format!("(move ({turn}) 9 0 {z})"), 0.0));
            assert!(told(&why), "the foil turned ({turn}) at z {z}: {why:?}");
        }
    }
    let about_x = |f: String| format!("(rotate-x {f} 3)");
    let (_, why) = said(&slotted(10.0, 0.25, None, 0.0, &about_x));
    assert!(why.is_empty(), "turned 3 degrees about x, untied: {why:?}");
    let (_, why) = said(&slotted(10.0, 0.25, Some("(move (box 2 0.45 0.002) 9 0 0.3)"), 0.0, &about_x));
    assert!(missed_tie(&why), "turned 3 degrees about x, tied: {why:?}");
    for (back, z) in [(0.0, 0.075), (0.0, 0.3), (0.11, 0.3), (1.0, 0.075)] {
        let ribbon = |wide: f64, y: f64| format!("(move (box 0.02 {wide} 0.002) {} {y} {z})", 9.99 - back);
        let (_, why) = said(&tied(0.25, &ribbon(0.45, 0.0), 0.0));
        assert!(told(&why), "a ribbon {back} mm from the tips at z {z}: {why:?}");
        let (_, why) = said(&tied(0.25, &ribbon(0.225, 0.1125), 0.0));
        assert!(why.is_empty(), "a ribbon on one face, {back} mm from the tips at z {z}: {why:?}");
    }
}

#[test]
fn material_the_samples_miss_within_a_seen_faces_own_sample_box_is_not_settled() {
    let rods: Vec<String> = (1..8).map(|k| format!("(sqrt (max 0 (move (box 20.4 0.03 0.03) 9.7 {} 0.07875)))", 0.25 * k as f64)).collect();
    let src = format!(
        "(def block (move (box 4 2 4.5) -2 1 0.35))
(def beam (move (box 20 2 0.5) 10 1 0.35))
(def tab (move (box 0.5 2 1.6) 19.75 1 -0.2))
(study s (shape (min block beam tab (min {}))) (elastic (E 200000MPa) (nu 0.3)) (fix root (- x -3.99)) (load tip (force 0 0 -0.01N) (region (- 19.9 x))) (res 0.25))
(require stiff (max-displacement s < 0.005))",
        rods.join(" ")
    );
    let c = checks(&src).remove(0).1;
    assert!(c.status == ink::claims::Status::Unknown && format!("{c:?}").contains("samples missed"), "{c:?}");
}

#[test]
fn material_the_samples_miss_beside_an_edge_in_its_sample_box_is_not_settled() {
    let rods = [
        "(sqrt (max 0 (move (box 20.4 0.012 0.012) 9.7 1.055 0.11)))",
        "(sqrt (max 0 (move (box 20.4 0.012 0.012) 9.7 1.055 0.59)))",
        "(sqrt (max 0 (move (box 20.4 0.012 0.012) 9.7 -0.055 0.11)))",
        "(sqrt (max 0 (move (box 20.4 0.012 0.012) 9.7 -0.055 0.59)))",
    ]
    .join(" ");
    let src = format!(
        "(def block (move (box 4 1.49 4.5) -2 0.5 0.35))
(def beam (move (box 20 1.09 0.5) 10 0.5 0.35))
(def tab (move (box 0.5 1.49 0.9) 19.75 0.5 0.35))
(study s (shape (min block beam tab {rods})) (elastic (E 200000MPa) (nu 0.3)) (fix root (- x -3.99)) (load tip (force 0 0 -0.01N) (region (- 19.9 x))) (res 0.25))
(require stiff (max-displacement s < 0.01))"
    );
    let c = checks(&src).remove(0).1;
    assert!(c.status == ink::claims::Status::Unknown && format!("{c:?}").contains("samples missed"), "{c:?}");
}

fn missed_on(res: f64, shape: &str, fix: &str, tip: &str) -> bool {
    let src = format!("(import \"std\")\n(study s (shape {shape}) (elastic (E 200000MPa) (nu 0.3)) (fix root {fix}) (load tip (force 0 0 -0.01N) (region {tip})) (res {res}))");
    let (mut d, ctx) = doc_ctx(&src);
    let r = sim::run_study(&mut d, &ctx, "s", Some(res), 1e-6).unwrap().0.report;
    r.incomplete.iter().any(|e| e.reason(&r).contains("samples missed"))
}

#[test]
fn material_past_a_seen_faces_band_is_found_and_a_plain_parts_faces_are_not() {
    let s = 0.0625;
    let missed = |shape: &str, fix: &str, tip: &str| missed_on(0.25, shape, fix, tip);
    let rods = |z: f64, t: f64, x: f64, l: f64, n: usize| -> String {
        let r: Vec<String> = (1..n).map(|k| format!("(sqrt (max 0 (move (box {l} {t} {t}) {x} {} {z})))", 0.25 * k as f64)).collect();
        format!("(min {})", r.join(" "))
    };
    let beam = |u: f64, extra: &str| format!("(min (move (box 4 2 4.5) -2 1 {c}) (move (box 20 2 0.5) 10 1 {c}) (move (box 0.5 2 1.6) 19.75 1 {}) {extra})", u - 0.3, c = u + 0.25);
    let under = |u: f64, g: f64, t: f64| rods(u - g - t / 2.0, t, 9.7, 20.4, 8);
    let on_beam = |shape: &str| missed(shape, "(- x -3.99)", "(- 19.9 x)");
    for shape in [
        beam(0.0, &rods(-0.5 * s, 0.0003, 9.7, 20.4, 8)),
        beam(0.1, &rods(0.1 - s, 0.002, 9.7, 20.4, 8)),
        beam(0.17, &under(0.17, 0.01, 0.003)),
        format!("(rotate-x {} 7)", beam(0.1, &under(0.1, 0.01, 0.003))),
    ] {
        assert!(on_beam(&shape), "not found: {shape}");
    }
    for shape in [beam(0.1, ""), beam(0.17, ""), format!("(rotate-x {} 7)", beam(0.1, "")), format!("(rotate-y {} 3)", beam(0.1, ""))] {
        assert!(!on_beam(&shape), "found: {shape}");
    }
    let plate = "(min (move (box 1 1 4.5) -0.5 0.5 0.0875) (move (box 2 1 0.012) 1 0.5 0.0935) (move (box 0.5 1 1.6) 1.75 0.5 0.0875))";
    assert!(missed(&format!("(min {plate} {})", rods(0.0875 - 0.0175, 0.015, 0.95, 2.3, 4)), "(- x -0.99)", "(- 1.9 x)"), "past a plate's far face: not found");
    assert!(!missed(plate, "(- x -0.99)", "(- 1.9 x)"), "the plate: found");
    let bar = "(min (move (box 4 2 4.5) -2 0 0.07) (move (cylinder-x 0.5 20) 10 0 0.07) (move (box 0.5 1 1.6) 19.75 0 -0.63))";
    assert!(on_beam(&format!("(min {bar} (sqrt (max 0 (move (box 20.4 0.002 0.002) 9.7 0 -0.441))))")), "under the bar: not found");
    assert!(!on_beam(bar), "the bar: found");
    let bracket = "(min (move (box 10 2 1) 5.1 1 0.6) (move (box 1 2 6) 0.6 1 3.1) (max (move (box 0.1 2 0.1) 1.15 1 1.15) (neg (move (cylinder-y 0.1 4) 1.2 1 1.2))))";
    assert!(!missed(bracket, "(- z 0.3)", "(- z 5.5)"), "the bracket: found");
    let wedge = |extra: &str| {
        format!(
            "(min (move (box 1 1 4.5) -0.5 0.5 0.0875) (move (box 0.5 1 1.6) 1.75 0.5 0.0875) (max (move (box 2 1 1) 1 0.5 0.0875) (- z 0.0995) (/ (- (+ 0.085 (* 0.57735 (- y 0.46875))) z) 1.1547)) {extra})"
        )
    };
    assert!(missed(&wedge("(sqrt (max 0 (move (box 2.5 0.008 0.008) 0.75 0.4888 0.087)))"), "(- x -0.99)", "(- 1.9 x)"), "under the wedge: not found");
    assert!(!missed(&wedge(""), "(- x -0.99)", "(- 1.9 x)"), "the wedge: found");
    let edge = |extra: &str| format!("(min (move (box 4 1.6 4.5) -2 0.5 0.35) (move (box 20 1.2 0.5) 10 0.5 0.35) (move (box 0.5 1.6 0.9) 19.75 0.5 0.35) {extra})");
    assert!(on_beam(&edge("(sqrt (max 0 (move (box 20.4 0.012 0.012) 9.7 1.11 0.11)))")), "beside the edge: not found");
    assert!(!on_beam(&edge("")), "the edge: found");
    let on_bar = |shape: &str| missed(shape, "(- x -1.49)", "(- 5.9 x)");
    let bar = |y: f64, z: f64, extra: &str| {
        format!("(min (move (box 1.5 1.6 4.5) -0.75 {cy} {cz}) (move (box 6 1.2 0.5) 3 {cy} {cz}) (move (box 0.5 1.6 0.9) 5.75 {cy} {cz}) {extra})", cy = y - 0.6, cz = z + 0.25)
    };
    assert!(on_bar(&bar(1.103125, 0.09375, "(sqrt (max 0 (move (box 6.4 0.017875 0.02725) 2.7 1.1160625 0.111375)))")), "a rod's corner on the samples' lines: not found");
    assert!(!on_bar(&bar(1.103125, 0.09375, "")), "that bar: found");
    assert!(on_bar(&bar(1.09375, 0.09375, "(sqrt (max 0 (move (box 6.4 0.012 0.012) 2.7 1.10375 0.11175)))")), "beside an edge through a sample's centre: not found");
    assert!(!on_bar(&bar(1.09375, 0.09375, "")), "that bar: found");
    let d_bar = |extra: &str| format!("(min (move (box 1.5 1.4 4.5) -0.75 0 0.2) (max (move (cylinder-x 0.5 6) 3 0 0) (- -0.279 z)) (move (box 0.5 1.4 1.2) 5.75 0 0.1) {extra})");
    assert!(on_bar(&d_bar("(sqrt (max 0 (move (box 6.4 0.012 0.012) 2.7 0.42908 -0.27380)))")), "beside a curve's edge with a flat: not found");
    assert!(!on_bar(&d_bar("")), "the D bar: found");
    assert!(on_bar(&bar(1.0625, 0.109375, "(sqrt (max 0 (move (box 6.4 0.008 0.008) 2.7 1.0695 0.117375)))")), "beside a side face on the samples' lines: not found");
    assert!(!on_bar(&bar(1.0625, 0.109375, "")), "that bar: found");
    let skins = |w: f64, t: f64, at: f64, rod: bool| {
        let r: Vec<String> = (1..8)
            .map(|k| {
                let y = 0.25 * k as f64;
                let skin = format!("(sqrt (max 0 (move (box 20.4 {w} {t}) 9.7 {} {})))", y + at, -t / 2.0);
                if rod { format!("{skin} (sqrt (max 0 (move (box 20.4 0.002 0.002) 9.7 {} -0.01)))", y + 0.0115) } else { skin }
            })
            .collect();
        format!("(min {})", r.join(" "))
    };
    assert!(on_beam(&beam(0.0, &skins(0.01, 0.02, 0.0, false))), "skins 0.01 x 0.02 mm: not found");
    assert!(on_beam(&beam(0.0, &skins(0.004, 0.0045, 0.003, true))), "beside a skin: not found");
    assert!(!on_beam(&beam(0.0, &skins(0.004, 0.0045, 0.003, false))), "the skins: found");
    let slit = "(move (subtract (move (box 6 4 4) 3 0 0) (move (box 0.4 8 3.9) 2.1 0 0.05)) 0 0 0.09)";
    assert!(!missed_on(0.5, slit, "(- x 1)", "(- 5 x)"), "the slit bar: found");
}

#[test]
fn a_joined_skin_past_the_band_is_not_decided_as_the_bare_beam() {
    let beam = |u: f64, extra: &str| format!("(min (move (box 4 2 4.5) -2 1 {c}) (move (box 20 2 0.5) 10 1 {c}) (move (box 0.5 2 1.6) 19.75 1 {}) {extra})", u - 0.3, c = u + 0.25);
    let skin = |steep: bool, u: f64, t: f64| {
        let b = format!("(move (box 20.4 1.9 {t}) 9.7 1 {})", u - t / 2.0);
        if steep { format!("(* 1000 {b})") } else { format!("(sqrt (max 0 {b}))") }
    };
    for steep in [false, true] {
        let src = format!(
            "(def beam {})
(study s (shape beam) (elastic (E 200000MPa) (nu 0.3))
  (fix root (- x -3.99)) (load tip (force 0 0 -0.01N) (region (- 19.9 x))) (res 0.25))
(require c (max-displacement s > 0.006002mm))",
            beam(0.0, &skin(steep, 0.0, 0.03))
        );
        let c = checks(&src).remove(0).1;
        assert!(c.status == ink::claims::Status::Unknown && format!("{c:?}").contains("samples missed"), "steep {steep}: {c:?}");
    }
    let on_beam = |shape: &str| missed_on(0.25, shape, "(- x -3.99)", "(- 19.9 x)");
    for u in [0.0, 0.005] {
        for (steep, t) in [(false, 0.01), (false, 0.02), (false, 0.03), (false, 0.05), (true, 0.01), (true, 0.02), (true, 0.03)] {
            assert!(on_beam(&beam(u, &skin(steep, u, t))), "a skin of {t} mm, steep {steep}, face at {u}: not found");
        }
    }
    assert!(on_beam(&beam(0.0, &skin(false, 0.0, 0.004))), "a skin within the widest band: not found");
    assert!(on_beam(&beam(0.1, &skin(false, 0.1, 0.007))), "a sample's centre held at 0: not found");
}

#[test]
fn a_skin_under_a_narrow_face_is_not_decided_as_the_bare_bar() {
    let src = "(def bar (min (move (box 20 0.25 0.5) 10 0.25 0.25) (sqrt (max 0 (move (box 19.8 0.25 0.02) 10 0.25 -0.01)))))
(study s (shape bar) (elastic (E 200000MPa) (nu 0))
  (fix root (- x 0.1)) (load tip (force 10N 0 0) (region (- 19.9 x))) (res 0.25))
(require c (max-displacement s < 0.01mm))";
    let c = checks(src).remove(0).1;
    assert!(c.status == ink::claims::Status::Unknown && format!("{c:?}").contains("samples missed"), "{c:?}");
    let on_bar = |shape: &str| missed_on(0.25, shape, "(- x 0.1)", "(- 19.9 x)");
    for (w, y) in [(0.25, 0.25), (0.25, 0.125), (0.25, 0.27), (0.375, 0.1875), (0.375, 0.21), (0.5, 0.25), (0.5, 0.29)] {
        let bar = format!("(move (box 20 {w} 0.5) 10 {y} 0.25)");
        assert!(!on_bar(&bar), "a bar {w} mm wide at {y}: found");
        for (steep, t) in [(false, 0.0115), (false, 0.02), (true, 0.0115), (true, 0.02)] {
            let b = format!("(move (box 19.8 {w} {t}) 10 {y} {})", -t / 2.0);
            let skin = if steep { format!("(* 1000 {b})") } else { format!("(sqrt (max 0 {b}))") };
            assert!(on_bar(&format!("(min {bar} {skin})")), "a skin of {t} mm, steep {steep}, under a bar {w} mm wide at {y}: not found");
        }
    }
    let beam = |extra: &str| format!("(min (move (box 4 2 4.5) -2 1 0.25) (move (box 20 2 0.5) 10 1 0.25) (move (box 0.5 2 1.6) 19.75 1 -0.05) {extra})");
    let on_beam = |shape: &str| missed_on(0.25, shape, "(- x -3.99)", "(- 19.9 x)");
    assert!(on_beam(&beam("(* 1000 (move (box 19 0.0115 0.5) 9.75 -0.00575 0.25))")), "a skin on a beam's side: not found");
    assert!(!on_beam(&beam("")), "the beam: found");
}

#[test]
fn a_flush_seam_through_the_samples_centres_is_not_material_the_samples_missed() {
    let rib = "(move (min (move (box 6 3 0.75) 3 1.5 0.375) (move (box 6 0.5 1.5) 3 1.5 1.5)) 0 0 0.09375)";
    assert!(!missed_on(0.25, rib, "(- x 0.1)", "(- 5.9 x)"), "a rib on a plate: found");
    let boss = "(min (move (box 60 40 12.5) 30 20 6.25) (move (cylinder-z 8 20) 30 20 22.5))";
    assert!(!missed_on(4.0, boss, "(- x 1)", "(- 59 x)"), "a boss on a base: found");
}

#[test]
fn a_turned_narrow_bar_with_a_skin_past_the_band_is_flagged() {
    let shape = "(move (rotate-z (min (move (box 8 0.25 0.5) 4 0.375 0.2631) (sqrt (max 0 (move (box 7.8 0.25 0.02) 4 0.375 0.0031)))) 30) 0.3 1.7 1.3)";
    let fix = "(move (rotate-z (- x 0.1) 30) 0.3 1.7 1.3)";
    let tip = "(move (rotate-z (- 7.9 x) 30) 0.3 1.7 1.3)";
    assert!(missed_on(0.25, shape, fix, tip), "turned narrow bar with 0.02 mm held skin: not found");
    for (w, t, steep) in [(0.25, 0.0115, false), (0.25, 0.0115, true), (0.375, 0.02, true)] {
        let b = format!("(move (box 7.8 {w} {t}) 4 {y} {z})", y = 0.125 + w / 2.0, z = 0.0131 - t / 2.0);
        let skin = if steep { format!("(* 1000 {b})") } else { format!("(sqrt (max 0 {b}))") };
        let shape = format!("(move (rotate-z (min (move (box 8 {w} 0.5) 4 {y} 0.2631) {skin}) 30) 0.3 1.7 1.3)", y = 0.125 + w / 2.0);
        assert!(missed_on(0.25, &shape, fix, tip), "a skin {t} mm under a bar {w} mm wide, steep {steep}: not found");
    }
}

#[test]
fn a_joined_skin_within_the_widest_band_is_not_decided_as_the_bare_bar() {
    let src = "(def bar (min (move (box 20 2 0.5) 10 1 0.25) (* 1000 (move (box 19.8 1.9 0.0075) 10 1 -0.00375))))
(study s (shape bar) (elastic (E 200000MPa) (nu 0))
  (fix root (- x 0.1)) (load tip (force 100N 0 0) (region (- 19.9 x))) (res 0.25))
(require c (max-displacement s < 0.012mm))";
    let c = checks(src).remove(0).1;
    assert!(c.status == ink::claims::Status::Unknown && format!("{c:?}").contains("samples missed"), "{c:?}");
    let on_bar = |shape: &str, fix: &str, tip: &str| missed_on(0.25, shape, fix, tip);
    let turn = |f: &str, rz: f64, rx: f64| format!("(move (rotate-x (rotate-z {f} {rz}) {rx}) 0.3 1.7 1.3)");
    for (t, steep) in [(0.004, false), (0.004, true), (0.0075, false), (0.0075, true)] {
        let bar = |u: f64| {
            let b = format!("(move (box 7.8 1.9 {t}) 4 1 {})", u - t / 2.0);
            let skin = if steep { format!("(* 1000 {b})") } else { format!("(sqrt (max 0 {b}))") };
            format!("(min (move (box 8 2 0.5) 4 1 {}) {skin})", u + 0.25)
        };
        for u in [0.0, 0.005, 0.03] {
            assert!(on_bar(&bar(u), "(- x 0.1)", "(- 7.9 x)"), "a skin {t} mm, steep {steep}, face at {u}: not found");
        }
        for (rz, rx) in [(30.0, 0.0), (0.0, 30.0)] {
            let found = on_bar(&turn(&bar(0.0), rz, rx), &turn("(- x 0.1)", rz, rx), &turn("(- 7.9 x)", rz, rx));
            assert!(found, "a skin {t} mm, steep {steep}, turned {rz} about z and {rx} about x: not found");
        }
    }
}

#[test]
fn a_skin_turned_a_little_or_narrower_than_the_face_is_found() {
    let beam = |extra: &str| format!("(min (move (box 4 2 4.5) -2 1 0.254) (move (box 20 2 0.5) 10 1 0.254) (move (box 0.5 2 1.6) 19.75 1 -0.296) {extra})");
    let on_beam = |shape: &str| missed_on(0.25, shape, "(- x -3.99)", "(- 19.9 x)");
    let turned = "(* 1000 (max (- (abs (- x 10)) 9.9) (max (- (abs (- y 1.0)) 0.5) (max (- z 0.004) (- (+ -0.0035 (* 0.005 (- y 0.5))) z)))))";
    assert!(on_beam(&beam(turned)), "a skin turned a third of a degree: not found");
    for (w, t) in [(0.5, 0.00625), (0.5, 0.004), (0.25, 0.00625)] {
        assert!(on_beam(&beam(&format!("(* 1000 (move (box 19.8 {w} {t}) 10 1 {}))", 0.004 - t / 2.0))), "a skin {w} mm wide, {t} mm thick: not found");
    }
}

#[test]
fn a_skin_thinner_than_a_curved_faces_band_is_not_decided_as_the_bare_bar() {
    let src = "(def bar (min (move (box 20 2 0.5) 10 1 0.25) (* 1000 (move (box 19.8 1.9 0.0019) 10 1 -0.00095))))
(study s (shape bar) (elastic (E 200000MPa) (nu 0))
  (fix root (- x 0.1)) (load tip (force 100N 0 0) (region (- 19.9 x))) (res 0.25))
(require c (max-displacement s < 0.0103mm))";
    let c = checks(src).remove(0).1;
    assert!(c.status == ink::claims::Status::Unknown && format!("{c:?}").contains("samples missed"), "wrong YES on a skin under a curved face's band: {c:?}");
    let on_bar = |shape: &str| missed_on(0.25, shape, "(- x 0.1)", "(- 19.9 x)");
    for u in [0.0, 0.03] {
        let bar = format!("(min (move (box 20 2 0.5) 10 1 {}) (* 1000 (move (box 19.8 1.9 0.0005) 10 1 {})))", u + 0.25, u - 0.00025);
        assert!(on_bar(&bar), "a skin 0.0005 mm, its face at {u}: not found");
    }
    for bar in
        ["(move (box 20 2 0.5) 10 1 0.25)", "(move (box 20 2 0.5) 10 1 0.28)", "(rotate-x (move (box 20 0.125 0.5) 10 0 0.25) 30)", "(move (rounded-box 20 2 0.5 0.05) 10 0 0.25)"]
    {
        assert!(!on_bar(bar), "found: {bar}");
    }
    let turned = |f: &str| format!("(rotate-z {f} 20)");
    assert!(!missed_on(0.25, &turned("(move (box 20 2 0.5) 10 0 0.25)"), &turned("(- x 0.1)"), &turned("(- 19.9 x)")), "the bar turned about z: found");
}

fn sagging_bar(r: f64, t: f64, turn: Option<(f64, f64)>) -> [String; 3] {
    let w = format!("(+ z (/ (* (- y 1) (- y 1)) {}))", 2.0 * r);
    let bar = format!("(max (move (box 20 2 0.6) 10 1 0.2) (neg {w}))");
    let shape = if t > 0.0 { format!("(min {bar} (* 1000 (max (move (box 19.8 1.9 1) 10 1 0) {w} (- (neg {w}) {t}))))") } else { bar };
    [shape.as_str(), "(- x 0.1)", "(- 19.9 x)"].map(|f| match turn {
        Some((rx, rz)) => format!("(move (rotate-x (rotate-z {f} {rz}) {rx}) 0.3 1.7 1.3)"),
        None => f.to_string(),
    })
}

#[test]
fn a_skin_under_a_curved_faces_band_is_not_decided_as_the_bare_bar() {
    let [bar, fix, tip] = sagging_bar(1000.0, 0.0019, None);
    let src = format!(
        "(study s (shape {bar}) (elastic (E 200000MPa) (nu 0))
  (fix root {fix}) (load tip (force 100N 0 0) (region {tip})) (res 0.25))
(require c (max-displacement s < 0.0103mm))"
    );
    let c = checks(&src).remove(0).1;
    assert!(c.status == ink::claims::Status::Unknown && format!("{c:?}").contains("samples missed"), "wrong YES on a skin under a curved face's band: {c:?}");
    for r in [1000.0, 100.0, 20.0] {
        let [bar, fix, tip] = sagging_bar(r, 0.0, None);
        assert!(!missed_on(0.25, &bar, &fix, &tip), "found: a bar sagging at radius {r}");
    }
}

#[test]
#[cfg_attr(not(feature = "slow"), ignore = "slow: ./cpu-test.sh --slow")]
fn a_skin_under_a_curved_face_is_found_at_any_radius_and_turn() {
    for turn in [(0.0, 0.0), (7.0, 0.0), (0.0, 20.0)] {
        for r in [1000.0, 100.0, 20.0] {
            for t in [0.0019, 0.0005, 0.0] {
                if t == 0.0005 && r != 1000.0 {
                    continue;
                }
                let [bar, fix, tip] = sagging_bar(r, t, Some(turn));
                assert_eq!(missed_on(0.25, &bar, &fix, &tip), t > 0.0, "a skin of {t} mm under a bar sagging at radius {r}, turned {turn:?} about x and z");
            }
        }
    }
}

#[test]
fn a_skin_within_the_widest_band_under_a_narrow_face_is_not_decided_as_the_bare_bar() {
    let src = "(def bar (min (move (box 20 0.25 0.5) 10 0.25 0.25) (* 1000 (move (box 19.8 0.25 0.0075) 10 0.25 -0.00375))))
(study s (shape bar) (elastic (E 200000MPa) (nu 0))
  (fix root (- x 0.1)) (load tip (force 10N 0 0) (region (- 19.9 x))) (res 0.25))
(require c (max-displacement s < 0.01mm))";
    let c = checks(src).remove(0).1;
    assert!(c.status == ink::claims::Status::Unknown && format!("{c:?}").contains("samples missed"), "skin within the widest band under a narrow face: {c:?}");
}

#[test]
fn a_skin_overlapping_its_bar_is_not_counted_as_the_bare_bar() {
    let bar = "(move (box 8 0.25 0.5) 4 0.25 0.27)";
    let on_bar = |shape: &str| missed_on(0.25, shape, "(- x 0.1)", "(- 7.9 x)");
    for z in [0.02, 0.0205] {
        let skin = format!("(* 1000 (move (box 7.8 0.25 0.002) 4 0.25 {z}))");
        assert!(on_bar(&format!("(min {bar} {skin})")), "skin centered at z = {z}");
    }
    let buried = "(* 1000 (move (box 7.8 0.25 0.0145) 4 0.25 0.03))";
    assert!(!on_bar(&format!("(min {bar} {buried})")));
}

#[test]
fn a_missed_skin_on_a_four_cell_bar_is_reported() {
    let bar = "(move (box 1 0.25 0.5) 0.5 0.25 0.25)";
    let skin = "(* 1000 (move (box 0.8 0.25 0.0075) 0.5 0.25 -0.00375))";
    let on_bar = |shape: &str| missed_on(0.25, shape, "(- x 0.1)", "(- 0.9 x)");
    assert!(!on_bar(bar));
    assert!(on_bar(&format!("(min {bar} {skin})")));
}

#[test]
fn a_subsample_strip_at_an_edge_is_not_counted_as_the_bare_bar() {
    let bar = "(move (box 8 0.25 0.5) 4 0.25 0.28)";
    let on_bar = |shape: &str| missed_on(0.25, shape, "(- x 0.1)", "(- 7.9 x)");
    assert!(!on_bar(bar));
    for (t, z) in [(0.004, 0.028), (0.0075, 0.02625)] {
        let skin = format!("(* 1000 (move (box 7.8 0.005 {t}) 4 0.1315 {z}))");
        assert!(on_bar(&format!("(min {bar} {skin})")), "strip thickness {t} mm");
    }
    let buried = "(* 1000 (move (box 7.8 0.005 0.004) 4 0.129 0.032))";
    assert!(!on_bar(&format!("(min {bar} {buried})")));
}

#[test]
fn a_skin_under_a_tight_curve_is_not_counted_as_the_bare_bar() {
    for t in [0.0, 0.0005] {
        let [shape, fix, tip] = sagging_bar(5.0, t, None);
        assert_eq!(missed_on(0.25, &shape, &fix, &tip), t > 0.0, "skin thickness {t} mm");
    }
}

#[test]
fn splitting_a_cell_cannot_silently_lose_its_skin() {
    let bar = "(move (box 8 0.25 0.5) 4 0.25 0.295)";
    let skin = "(move (box 7.8 0.25 0.015) 4 0.25 0.0375)";
    let on_bar = |shape: &str| missed_on(0.25, shape, "(- x 0.1)", "(- 7.9 x)");
    assert!(!on_bar(bar));
    assert!(on_bar(&format!("(min {bar} {skin})")));
    let tab = "(move (box 1 0.25 0.5) 0.5 0.25 0.75)";
    assert!(!on_bar(&format!("(min {bar} {tab})")));
    assert!(on_bar(&format!("(min {bar} (min {skin} {tab}))")));
}

#[test]
#[ignore = "a wedge with nonparallel faces can be lost inside a seen sample"]
fn a_wedge_skin_with_nonparallel_faces_is_not_counted_as_the_bare_bar() {
    let bar = "(move (box 8 2 0.5) 4 0.25 0.254)";
    let skin = "(* 1000 (max (move (box 7.8 0.2 1) 4 0.25 0)
                            (- z 0.004)
                            (- (- 0.004 (* 0.025 (+ (- y 0.25) 0.1))) z)))";
    assert!(missed_on(0.25, &format!("(min {bar} {skin})"), "(- x 0.1)", "(- 7.9 x)"));
}

#[test]
fn a_film_hidden_by_slivers_on_a_graded_field_is_not_settled() {
    let study = |e: &str| {
        format!(
            "(def part (move (box 20 10 2) 10 0 0))
(study pull (shape part) (elastic (E (* 1MPa {e})) (nu 0))
 (fix root (- x 0.1)) (load end (force 1000N 0 0) (region (- 19 x))) (res 2))
(require strong (max-stress pull < 110MPa (excluding support-margin buckling)))"
        )
    };
    let smooth = "(max 600 (min 2000 (- 2000 (* 700 y))))";
    let with_film = "(select (max (- 0.070 y) (- y 0.083)) 2680 (select (max (- 0.003 y) (- y 0.029)) 1070 (select (max (- 0.157 y) (- y 0.189)) 1910 (max 600 (min 2000 (- 2000 (* 700 y)))))))";
    let c = checks(&study(with_film)).remove(0).1;
    assert_eq!(c.status, ink::claims::Status::Unknown, "hidden jump film: {c:?}");
    let c = checks(&study(smooth)).remove(0).1;
    assert_eq!(c.status, ink::claims::Status::Holds, "smooth graded bar: {c:?}");
    let finite = "(max (min 2667.4 (- 2667.4 (* 20063.8 (- (abs (- y 0.0396591)) 0.00301139)))) (min (max 1590.86 (+ 1590.86 (* 20063.8 (- (abs (- y 0.219162)) 0.00534251)))) (max 600 (min 2000 (- 2000 (* 700 y))))))";
    let s = solve(&study(finite), "pull", 2.0);
    assert!(s.report.material_left.is_some(), "hidden film on finite slopes: {:?}", s.report.warnings);
}

#[test]
fn a_stiff_skin_against_an_outer_face_is_not_settled() {
    let study = |e: &str| {
        format!(
            "(def part (move (box 20 8 4) 10 0 0))
(study pull (shape part) (elastic (E (* 1MPa {e})) (nu 0))
 (fix root (- x 0.1)) (load end (force 1600N 0 0) (region (- 19 x))) (res 2))
(require strong (max-stress pull < 60MPa (excluding support-margin buckling)))"
        )
    };
    let skin = "(max 2000 (min 2600 (- 2000 (* 4800 (+ y 3.875)))))";
    let c = checks(&study(skin)).remove(0).1;
    assert_eq!(c.status, ink::claims::Status::Unknown, "outer-face stiff skin: {c:?}");
    let s = solve(&study(skin), "pull", 2.0);
    assert!(s.report.material_left.is_some(), "outer-face stiff skin material_left: {:?}", s.report.warnings);
    let skin_with_dip = "(min (max 2000 (min 2600 (- 2000 (* 4800 (+ y 3.875))))) (+ 1400 (* 4800 (abs (+ y 3.625)))))";
    let c = checks(&study(skin_with_dip)).remove(0).1;
    assert_eq!(c.status, ink::claims::Status::Unknown, "outer-face stiff skin with inward dip: {c:?}");
    let s = solve(&study(skin_with_dip), "pull", 2.0);
    assert!(s.report.material_left.is_some(), "outer-face stiff skin + dip material_left: {:?}", s.report.warnings);
    let smooth_face = "(- 2080 (* 20 y))";
    let s = solve(&study(smooth_face), "pull", 2.0);
    assert!(s.report.material_left.is_none(), "smooth graded bar to outer face left material: {:?}", s.report.warnings);
    let c = checks(&study(smooth_face)).remove(0).1;
    assert_eq!(c.status, ink::claims::Status::Holds, "smooth graded bar to outer face: {c:?}");
}

fn checks(src: &str) -> Vec<(String, ink::claims::Check)> {
    use ink::claims::{ClaimOptions, run_asserts};
    let mut v = toleranced(src, &[]).unwrap();
    run_asserts(&mut v, None, false, ClaimOptions::default()).unwrap().asserts.into_iter().map(|a| (a.name, a.check)).collect()
}

fn words(s: &str) -> Vec<&str> {
    s.split(|c: char| !(c.is_alphanumeric() || "-_./".contains(c))).filter(|w| !w.is_empty()).collect()
}

fn grid_error(c: &ink::claims::Check) -> Option<f64> {
    match &c.evidence {
        ink::claims::Evidence::Metric { grid_error, .. } => grid_error.map(|g| g.0),
        e => panic!("not a metric: {e:?}"),
    }
}

fn measured(c: &ink::claims::Check) -> Result<f64, String> {
    metric_evidence(c).0.value.clone()
}

#[test]
#[cfg_attr(not(feature = "slow"), ignore = "slow: ./cpu-test.sh --slow")]
fn a_nearly_incompressible_material_keeps_its_poissons_ratio() {
    for nu in ["0.4999", "0.49"] {
        let src = format!(
            "(study pull (shape (box 10 4 4)) (elastic (E 2000MPa) (nu {nu}) (yield 40MPa))
  (fix left (+ x 4)) (load right (force 100N 0 0) (region (- 4 x))) (res 1))
(require stress-safe (max-stress pull < 1MPa))
(require deflection-safe (max-displacement pull < 0.00001))"
        );
        for (name, c) in checks(&src) {
            assert!(c.status == ink::claims::Status::Fails && c.accuracy.is_none(), "nu {nu}, {name}: {c:?}");
            let v = measured(&c).unwrap();
            if name == "stress-safe" {
                assert!(v > 6.0 && v < 8.0, "nu {nu}: stress {v}");
            }
        }
    }
}

#[test]
fn stress_with_no_cell_beyond_the_support_margin_is_no_measurement() {
    let src = |margin: &str| {
        format!(
            "(study pull (shape (box 2 2 2)) (elastic (E 2000MPa) (nu 0.3) (yield 40MPa))
  (fix left (+ x 0.5)) (load right (force 40N 0 0) (region (- 0.5 x))) (res 0.5) {margin})
(require stress-safe (max-stress pull < 1MPa))
(require yield-safe (min-safety-factor pull > 10))"
        )
    };
    for (name, c) in checks(&src("")) {
        assert_eq!(c.status, ink::claims::Status::Unknown, "{name}: {c:?}");
        assert!(measured(&c).is_err_and(|m| m.contains("support margin")), "{name}: {c:?}");
    }
    for (name, c) in checks(&src("(support-margin 0)")) {
        assert!(c.status != ink::claims::Status::Holds && c.accuracy.is_none(), "{name}: {c:?}");
        let v = measured(&c).unwrap();
        assert!(if name == "stress-safe" { v > 5.0 && v < 12.0 } else { v > 3.3 && v < 8.0 }, "{name}: {v}");
    }
}

fn strip(force: &str, claims: &str) -> String {
    format!(
        "(body strip (shape (move (box 105 10 1) 47.5 0 0.5)))
(study tip (shape (shape-of strip)) (elastic (E 200000MPa) (nu 0.3) (yield 250MPa))
  (fix wall (- x 0)) (load end (force {force}) (region (- 99 x))) (res 1))
{claims}"
    )
}

#[test]
fn the_peak_stress_and_its_claims_are_read_at_the_surface() {
    let src = strip("0 0 -1N", "(require safe (min-safety-factor tip > 10))\n(require low (max-stress tip < 20MPa))");
    let s = solve(&src, "tip", 1.0);
    let p = s.max_cell_scalar().unwrap();
    let beam = 6.0 * (99.5 - p.at[0]) / 10.0;
    assert!((p.value - beam).abs() < 0.03 * beam, "peak {} at {:?}, beam theory {beam}", p.value, p.at);
    let (_, probe, _) = s.field_at_point(p.at).unwrap();
    assert!((probe - p.value).abs() < 1e-9 * p.value, "the probe there reads {probe}, the peak {}", p.value);
    for (name, c) in checks(&src.replace("(res 1)", "(res 0.5)")) {
        assert_eq!(c.status, ink::claims::Status::Fails, "{name}: {:?}", measured(&c));
    }
}

#[test]
#[cfg_attr(not(feature = "slow"), ignore = "slow: ./cpu-test.sh --slow")]
fn a_hole_s_concentration_is_read_at_its_edge() {
    // Kirsch/Heywood Kt = 3.02 at d/W = 0.1 -> 30.2 MPa.
    let src = "(body plate (shape (subtract (move (box 120 60 2) 0 0 1) (cylinder-z 3 10))))
(study pull (shape (shape-of plate)) (elastic (E 200000MPa) (nu 0.3))
  (fix left (+ x 58) (dofs x))
  (fix ly (max (+ x 58) (- (abs y) 1)) (dofs y))
  (fix lz (+ x 58) (dofs z))
  (load right (force 1200N 0 0) (region (- 58 x))))";
    let s = solve(src, "pull", 1.0);
    let p = s.max_cell_scalar().unwrap();
    assert!((p.value - 30.23).abs() < 0.12 * 30.23, "peak {} at {:?}", p.value, p.at);
    assert!((v3_norm2(p.at) - 3.0).abs() < 0.1, "at the hole's edge: {:?}", p.at);
    let (_, probe, _) = s.field_at_point([0.0, 3.0, 1.0]).unwrap();
    assert!((probe - p.value).abs() < 0.05 * probe, "probe at the edge {probe}, peak {}", p.value);
}

fn v3_norm2(p: [f64; 3]) -> f64 {
    p[0].hypot(p[1])
}

fn metric_evidence(c: &ink::claims::Check) -> (&ink::lang::Measured, Option<&(String, String)>) {
    let ink::claims::Evidence::Metric { measured, undecided, .. } = &c.evidence else { panic!("{c:?}") };
    (measured, undecided.as_ref())
}

#[test]
#[cfg_attr(not(feature = "slow"), ignore = "slow: ./cpu-test.sh --slow")]
fn a_claim_that_counting_the_support_margin_would_change_is_unknown() {
    let src = "(body beam (shape (move (box 105 10 10) 47.5 0 0)))
(study near (shape (shape-of beam)) (elastic (E 200000MPa) (nu 0.3))
  (fix wall (- x 0)) (load close (force 0 0 -1000N) (region (max (- 1 x) (- x 2)))) (res 1))
(study inside (shape (shape-of beam)) (elastic (E 200000MPa) (nu 0.3))
  (fix wall (- x 0)) (load lost (force 0 0 -1000N) (region (+ x 1))) (load tip (force 0 0 -1N) (region (- 99 x))) (res 1))
(require near-ok (max-stress near < 15MPa))
(require near-left-out (max-stress near < 15MPa (excluding support-margin)))";
    let c = checks(src);
    let (m, why) = metric_evidence(&c[0].1);
    let ex = m.excluded.iter().find(|e| e.key == "support-margin").expect("the margin's peak");
    assert!(c[0].1.status == ink::claims::Status::Unknown && ex.value > 15.0 && ex.what.contains("within 2 mm of fix 'wall'"), "{:?}", c[0].1);
    let (why, how) = why.expect("why it is undecided");
    assert!(why.contains("the verdict is fails") && how.contains("model the support's contact") && how.contains("(excluding support-margin)"), "{why} / {how}");
    let (m, why) = metric_evidence(&c[1].1);
    assert!(c[1].1.status == ink::claims::Status::Unknown && why.is_some_and(|w| w.0.contains("three grids moving apart")), "{:?}", c[1].1);
    assert!(m.warnings.iter().any(|w| w.contains("leaving out") && w.contains("on purpose")), "{:?}", m.warnings);
    let near = solve(src, "near", 1.0);
    assert!(near.report.warnings.iter().any(|w| w.contains("load 'close': 100% of it lies within the support margin")), "{:?}", near.report.warnings);
    let inside = solve(src, "inside", 1.0);
    let w = &inside.report.warnings;
    assert!(w.len() == 1 && w[0].contains("load 'lost': 100% of it lies inside a fix's region"), "{w:?}");
    let refused = load(&format!("{src}\n(require typo (max-stress near < 15MPa (excluding margin)))")).err().expect("refused");
    assert!(refused.message.contains("leaves out nothing called margin"), "{}", refused.message);
}

#[test]
#[cfg_attr(not(feature = "slow"), ignore = "slow: ./cpu-test.sh --slow")]
fn a_symmetry_plane_has_no_support_margin() {
    // Kirsch/Heywood Kt = 3.02 at d/W = 0.1 -> 30.2 MPa at (0, 3).
    let src = "(body plate (shape (max (subtract (move (box 120 60 4) 0 0 2) (cylinder-z 3 20)) (neg x) (neg y))))
(study pull (shape (shape-of plate)) (elastic (E 200000MPa) (nu 0.3))
  (mirror symx x 0)
  (mirror symy y 0)
  (fix pad (max (- 50 x) (- y 5) (- z 0.01)) (dofs z) (support))
  (load right (force 1200N 0 0) (region (- 58 x)))
  (res 0.5))
(require peak (max-stress pull < 25MPa))";
    let s = solve(src, "pull", 0.5);
    assert_eq!(s.plane_holds, [true, true, false]);
    let p = s.max_cell_scalar().unwrap();
    assert!((p.value - 30.23).abs() < 0.06 * 30.23 && p.at[0] < 0.5 && (v3_norm2(p.at) - 3.0).abs() < 0.3, "peak {} at {:?}", p.value, p.at);
    let c = checks(src);
    assert!(c[0].1.status == ink::claims::Status::Unknown && grid_error(&c[0].1).is_some_and(|e| e > measured(&c[0].1).unwrap() - 25.0), "{:?}", c[0].1);
    for dofs in ["x y", "x z"] {
        let s = solve(&src.replace("(mirror symx x 0)", &format!("(fix symx (- x 0.01) (dofs {dofs}))")), "pull", 1.0);
        assert!(!s.plane_holds[0], "(dofs {dofs})");
    }
}

#[test]
#[cfg_attr(not(feature = "slow"), ignore = "slow: ./cpu-test.sh --slow")]
fn a_claim_on_a_part_its_loads_buckle_is_unknown() {
    let claims = "(require ok (min-safety-factor tip > 1))\n(require checked (min-safety-factor tip > 1 (excluding buckling)))";
    let c = checks(&strip("-1000N 0 0", claims).replace("(res 1)", "(res 0.25)"));
    let (m, why) = metric_evidence(&c[0].1);
    assert!(c[0].1.status == ink::claims::Status::Unknown && m.excluded.iter().any(|e| e.key == "buckling"), "{:?}", c[0].1);
    assert!(why.is_some_and(|w| w.0.contains("estimated linear buckling factor") && w.1.contains("stiffen the part")), "{why:?}");
    assert_eq!(c[1].1.status, ink::claims::Status::Holds, "{:?}", c[1].1);
    let pulled = checks(&strip("1000N 0 0", claims).replace("(res 1)", "(res 0.25)"));
    assert!(pulled.iter().all(|c| c.1.status == ink::claims::Status::Holds), "{pulled:?}");
}

#[test]
#[cfg_attr(not(feature = "slow"), ignore = "slow: ./cpu-test.sh --slow")]
fn a_thin_region_takes_the_whole_face_it_lies_under() {
    let src = |d: f64, r: f64| {
        format!(
            "(body bar (shape (move (box 100 10 10) 50 0 0)))
(study s (shape (shape-of bar)) (elastic (E 200000MPa) (nu 0.3))
  (fix wall (- x 1)) (load p (pressure 1MPa) (region (- (- 100 {d}) x))) (res {r}))"
        )
    };
    for (d, r) in [(0.001, 1.0), (0.01, 1.0), (0.01, 0.3), (0.1, 1.0), (0.5, 1.0)] {
        let s = solve(&src(d, r), "s", r);
        let f = s.report.applied.iter().find(|a| a.0 == "p").unwrap().1;
        assert!((f[0] + 100.0).abs() < 0.2 && f[1].abs() < 1e-3 && f[2].abs() < 1e-3, "d {d}, cells {r}: {f:?}");
    }
    assert!(study_error(&src(-0.001, 1.0)).contains("load 'p' (a pressure) touches none of the part's surface"));
}

#[test]
fn a_thin_convection_region_cools_the_whole_face() {
    let src = |d: f64| {
        format!(
            "(body slab (shape (move (box 10 20 20) 5 0 0)))
(study s (shape (shape-of slab)) (heat (k 0.2W/m/K))
  (convection faces (- (- 5 {d}) (abs (- x 5))) (coefficient 50W/m2/K) (ambient 20degC))
  (source gen (power 1W) (region (- (abs (- x 5)) 10))))"
        )
    };
    for (d, r) in [(0.001, 1.0), (0.01, 1.0), (0.01, 0.5)] {
        let s = solve(&src(d), "s", r);
        let (centre, face) = (s.value_at([5.0, 0.0, 0.0]).unwrap()[0], s.value_at([0.0, 0.0, 0.0]).unwrap()[0]);
        assert!((centre - 60.625).abs() < 0.5 && (face - 45.0).abs() < 0.5, "d {d}, cells {r}: centre {centre}, face {face}");
    }
    assert!(study_error(&src(-0.001)).contains("convection 'faces' touches none of the part's surface"));
}

#[test]
#[cfg_attr(not(feature = "slow"), ignore = "slow: ./cpu-test.sh --slow")]
fn a_thin_wall_off_the_grid_reads_its_surface_stress() {
    let src = "(body strip (shape (move (box 105 10 0.7) 47.5 0 0.5)))
(study tip (shape (shape-of strip)) (elastic (E 200000MPa) (nu 0.3))
  (fix wall (- x 0)) (load end (force 0 0 -1N) (region (- 99 x))))";
    for r in [0.5, 0.25] {
        let p = solve(src, "tip", r).max_cell_scalar().unwrap();
        let beam = 6.0 * (99.5 - p.at[0]) / (10.0 * 0.49);
        assert!((p.value - beam).abs() < 0.05 * beam, "cells {r}: peak {} at {:?}, beam theory {beam}", p.value, p.at);
    }
}

#[test]
fn a_modulus_no_material_has_is_refused_with_its_unit() {
    let src =
        |e: &str| format!("(body b (shape (box 10 10 10)))\n(study s (shape (shape-of b)) (elastic (E {e}) (nu 0.3)) (fix f (+ x 4)) (load l (force 1N 0 0) (region (- x 4))))");
    let refused = |e: &str| load(&src(e)).err().expect("refused").message;
    assert!(refused("200e9").contains("is a bare number"));
    let e = refused("200e9MPa");
    assert!(e.contains("stiffer than any material"), "{e}");
    assert!(refused("0").contains("not positive"));
    assert!(refused("1e-9MPa").contains("softer than any solid"));
    solve(&src("200GPa"), "s", 1.0);
}

#[test]
#[cfg_attr(not(feature = "slow"), ignore = "slow: ./cpu-test.sh --slow")]
fn every_static_solve_finds_its_buckling_load() {
    let found = |force: &str| {
        let s = solve(&strip(force, ""), "tip", 0.5);
        (s.report.buckle.as_ref().and_then(|b| b.answer()), s.report.warnings)
    };
    for (force, euler) in [("-1000N 0 0", 41.5 / 1000.0), ("-30N 0 0", 41.5 / 30.0), ("-15N 0 0", 41.5 / 15.0)] {
        let (factor, warnings) = found(force);
        assert!(factor.is_some_and(|(_, f)| (f / euler - 1.0).abs() < 0.05), "{force}: {factor:?}");
        assert_eq!(warnings.iter().any(|w| w.starts_with("buckles")), euler < 1.0, "{force}: {warnings:?}");
    }
    for force in ["1000N 0 0", "0 0 -1N"] {
        let (factor, warnings) = found(force);
        assert!(factor.is_some_and(|(low, _)| low == 100.0) && !warnings.iter().any(|w| w.contains("buckl")), "{force}: {factor:?} {warnings:?}");
    }
    let c = checks(&strip("-30N 0 0", "(require ok (min-safety-factor tip > 1))").replace("(res 1)", "(res 0.25)"));
    assert_eq!(c[0].1.status, ink::claims::Status::Holds, "{:?}", c[0].1);
    let claims = "(require two (min-safety-factor tip > 2))\n(require five (min-safety-factor tip > 5))\n(require five-strength (min-safety-factor tip > 5 (excluding buckling)))";
    let c = checks(&strip("-15N 0 0", claims).replace("(res 1)", "(res 0.25)"));
    assert_eq!(c[0].1.status, ink::claims::Status::Holds, "{:?}", c[0].1);
    assert!(c[1].1.status == ink::claims::Status::Unknown && undecided(&c[1].1).contains("buckle"), "{:?}", c[1].1);
    assert_eq!(c[2].1.status, ink::claims::Status::Holds, "{:?}", c[2].1);
}

fn undecided(c: &ink::claims::Check) -> String {
    metric_evidence(c).1.map_or(String::new(), |u| u.0.clone())
}

#[test]
#[cfg_attr(not(feature = "slow"), ignore = "slow: ./cpu-test.sh --slow")]
fn a_claim_holds_only_where_coarser_grids_agree() {
    // Peterson finite-width Kt -> 30.1 MPa peak.
    let src = "(body plate (shape (subtract (box 100 50 5) (cylinder-z 2 20))) (attr material \"steel\"))
(study def (shape (shape-of plate)) (elastic (material steel))
  (fix wall (+ x 49)) (load pull (force 2500N 0 0) (region (- 49 x))) (res 1))
(require peak (max-stress def < 25MPa (excluding support-margin)))
(require sf (min-safety-factor def > 9 (excluding support-margin)))";
    for (name, c) in checks(src) {
        assert_eq!(c.status, ink::claims::Status::Unknown, "{name}: {c:?}");
        assert!(undecided(&c).contains("cells of 2 mm cannot see the part") && undecided(&c).contains("refine (res r) to 0.34"), "{name}: {}", undecided(&c));
    }
    let bar = format!("{BAR}\n(require low (max-stress pull < 15MPa))");
    let (_, c) = &checks(&bar)[0];
    assert_eq!(c.status, ink::claims::Status::Holds, "{c:?}");
}

#[test]
fn a_part_too_thin_for_the_coarser_grids_is_checked_on_finer_ones() {
    let src = "(body bar (shape (move (box 100 3 3) 50 0 0)) (attr material \"steel\"))
(study bend (shape (shape-of bar)) (elastic (material steel))
  (fix root (- x 1)) (load tip (force 0 0 -10N) (region (- 99 x))) (res 2))
(require stiff (max-displacement bend < 50))";
    let (_, c) = &checks(src)[0];
    assert_eq!(c.status, ink::claims::Status::Holds, "{c:?}");
    let ink::claims::Evidence::Metric { measured, estimate, .. } = &c.evidence else { panic!("{c:?}") };
    assert!(measured.res == Some(1.0) && measured.finest == Some(0.5), "{c:?}");
    assert!(estimate.as_ref().is_some_and(|e| e.contains("three grids close, not in order")), "{estimate:?}");
    let (v, lo, hi) = claim_band(c).unwrap();
    assert!(lo <= 2.3748 && 2.3748 <= hi, "{v} in [{lo}, {hi}]");
    let (_, c) = &checks(&src.replace("(res 2)", "(res 1)"))[0];
    assert_eq!(c.status, ink::claims::Status::Holds, "{c:?}");
    assert!(estimate.as_ref().is_some_and(|e| ["2", "1", "4"].iter().all(|h| words(e).contains(h))), "{estimate:?}");
}

const SLIT: &str = "(body bar (shape (subtract (move (box 100 10 10) 50 0 0) (move (box 0.4 20 9) 20.2 0 0.5))) (attr material \"steel\"))
(study def (shape (shape-of bar)) (elastic (material steel))
  (fix root (- x 1)) (load tip (force 0 0 -100N) (region (- 99 x))))
(require sf (min-safety-factor def > 2))
(require stiff (max-displacement def < 0.5))
(require loose (max-displacement def < 1))";

#[test]
#[cfg_attr(not(feature = "slow"), ignore = "slow: ./cpu-test.sh --slow")]
fn a_slit_whose_hinge_lies_inside_a_cell_opens() {
    for h in [1.004, 0.502] {
        let s = solve(SLIT, "def", h);
        let tip = -s.value_at([99.5, 0.0, 0.0]).unwrap()[2];
        assert!(s.report.thin_left.is_none() && s.report.cells_refined > 0, "{h} mm: {:?}", s.report.warnings);
        assert!(tip > 0.95 * 4.33 && tip < 1.05 * 5.69, "{h} mm: tip {tip}");
    }
    for (name, c) in checks(SLIT) {
        if name == "sf" {
            let ink::claims::Evidence::Metric { measured, .. } = &c.evidence else { panic!("{c:?}") };
            assert!(
                matches!(c.status, ink::claims::Status::Unknown | ink::claims::Status::Fails)
                    && (c.status != ink::claims::Status::Unknown || undecided(&c).contains("grid"))
                    && measured.excluded.iter().any(|e| e.key == "sharp-corners")
                    && !undecided(&c).contains("sharp inside corner"),
                "{name}: {c:?}"
            );
        } else {
            assert_eq!(c.status, ink::claims::Status::Fails, "{name}: {c:?}");
        }
    }
    let elastic = SLIT.replace("-100", "-1").replace("(require sf (min-safety-factor def > 2))\n", "").replace("< 0.5", "< 0.01");
    let (name, c) = &checks(&elastic)[0];
    assert!(name == "stiff" && c.status == ink::claims::Status::Fails, "{name}: {c:?}");
}

#[test]
fn a_thin_ligament_keeps_its_bending_in_a_cut_cell() {
    let src = "(body bar (shape (subtract (move (box 20 4 4) 10 0 0) (move (box 0.4 8 3.95) 5.2 0 0.025))) (attr material \"steel\"))
(study s (shape (shape-of bar)) (elastic (material steel)) (fix root (- x 1)) (load tip (force 0 0 -0.00001N) (region (- 19 x))))";
    let tip = |s: &sim::Solution| -s.value_at([19.5, 0.0, 0.0]).unwrap()[2];
    let split = solve(src, "s", 0.5);
    assert!(split.report.cells_refined > 0, "{:?}", split.report.warnings);
    assert!(split.report.thin_left.is_some() || tip(&split) > 5e-5 && tip(&split) < 2e-4, "{}", tip(&split));
}

#[test]
#[cfg_attr(not(feature = "slow"), ignore = "slow: ./cpu-test.sh --slow")]
fn a_sheet_across_the_axes_bends_as_one_along_them() {
    let sheet = |turn: f64| {
        let (s, c) = (turn.to_radians().sin(), turn.to_radians().cos());
        format!(
            "(def part (rotate-x (move (box 8 1 0.05) 4 0 0) {turn}))
(study s (shape part) (elastic (E 200000MPa) (nu 0)) (fix root (- x 1)) (load tip (force 0 {}N {}N) (region (- 7 x))))",
            1e-5 * s,
            -1e-5 * c
        )
    };
    let tip = |turn: f64| solve(&sheet(turn), "s", 0.5).max_nodal().unwrap().value;
    let (along, across) = (tip(0.0), tip(45.0));
    assert!(across > 0.5 * along && across < 1.5 * along, "along {along}, turned {across}");
}

#[test]
#[cfg_attr(not(feature = "slow"), ignore = "slow: ./cpu-test.sh --slow")]
fn grids_split_to_the_same_cells_check_no_claim() {
    let src = "(body bar (shape (subtract (move (box 20 4 4) 10 0 0) (move (box 0.4 8 3.95) 5.1 0 0.025))) (attr material \"steel\"))
(study s (shape (shape-of bar)) (elastic (material steel)) (fix root (- x 1)) (load tip (force 0 0 -0.00001N) (region (- 19 x))) (res 0.5))
(require stiff (max-displacement s < 0.00008))";
    let (_, c) = &checks(src)[0];
    assert_ne!(c.status, ink::claims::Status::Holds, "{c:?}");
}

#[test]
#[cfg_attr(not(feature = "slow"), ignore = "slow: ./cpu-test.sh --slow")]
fn a_coarsest_grid_that_misses_a_hinge_checks_no_claim() {
    let disp = "(body bar (shape (move (subtract (move (box 20 4 4) 10 0 0) (move (box 0.4 8 3.9) 4.9 0 0.05)) 0 0 0.09)) (attr material \"steel\"))
(study s (shape (shape-of bar)) (elastic (material steel)) (fix root (- x 1)) (load tip (force 0 0 -0.00001N) (region (- 19 x))) (res 0.5))
(require stiff (max-displacement s < 1.2e-05))";
    let stress = "(body bar (shape (subtract (move (box 20 4 4) 10 0 0) (move (box 0.4 8 3.2) 5.1 0 0.4))) (attr material \"steel\"))
(study s (shape (shape-of bar)) (elastic (material steel)) (fix root (- x 1)) (load tip (force 0 0 -0.00001N) (region (- 19 x))) (res 0.5))
(require strong (max-stress s < 0.00027MPa))";
    for src in [disp, stress] {
        let (name, c) = &checks(src)[0];
        assert_ne!(c.status, ink::claims::Status::Holds, "{name}: {c:?}");
    }
}

#[test]
#[cfg_attr(not(feature = "slow"), ignore = "slow: ./cpu-test.sh --slow")]
fn thin_material_is_found_wherever_the_samples_fall() {
    let bar = |slit: &str, dz: f64| {
        format!(
            "(body bar (shape (move (subtract (move (box 20 4 4) 10 0 0) (move (box 0.4 8 3.95) {slit} 0 0.025)) 0 0 {dz})) (attr material \"steel\"))
(study s (shape (shape-of bar)) (elastic (material steel)) (fix root (- x 1)) (load tip (force 0 0 -0.00001N) (region (- 19 x))))"
        )
    };
    for (slit, dz) in [("5.1", 0.04), ("5.0", 0.0)] {
        let s = solve(&bar(slit, dz), "s", 0.5);
        let tip = s.max_nodal().unwrap().value;
        let said = s.report.thin_left.is_some();
        assert!(said || tip > 4e-5, "slit at {slit}, moved {dz}: {tip} mm, split {}, {:?}", s.report.cells_refined, s.report.warnings);
    }
}

#[test]
#[cfg_attr(not(feature = "slow"), ignore = "slow: ./cpu-test.sh --slow")]
fn material_thinner_than_the_floor_is_decided_only_beside_resolved_material() {
    let part = |shape: &str, load: &str, claim: &str| {
        format!(
            "(body part (shape (min (move (box 4 6 6) 2 0 0) {shape})) (attr material \"steel\"))
(study s (shape (shape-of part)) (elastic (material steel)) (fix root (- x 1)) (load tip (force 0 0 -1e-5N) (region {load})) (res 0.5))
(require a {claim})"
        )
    };
    let status = |src: &str| checks(src).remove(0).1.status;
    for fin in ["(move (box 20 1 0.05) 10 0 0)", "(rotate-x (move (box 21 1 0.05) 13.5 0 0) 45)"] {
        let src = part(fin, "(- 19 x)", "(max-displacement s < 1)");
        assert_eq!(status(&src), ink::claims::Status::Unknown, "{fin}");
    }
    let wedge = "(max (move (box 20 1 1) 10 0 0) (- (abs z) (* 0.03125 (- 20 x))))";
    assert_eq!(status(&part(wedge, "(- 15 x)", "(max-displacement s < 1)")), ink::claims::Status::Unknown);
    let stub = "(move (box 4.1 4 0.05) 2.05 0 3.025)";
    let src = part(stub, "(max (- 3.5 x) (- x 4))", "(max-displacement s < 1e-6)").replace("(res 0.5)", "(res 0.25)");
    assert_eq!(status(&src), ink::claims::Status::Holds);
}

#[test]
#[cfg_attr(not(feature = "slow"), ignore = "slow: ./cpu-test.sh --slow")]
fn split_cells_carry_a_uniform_strain_exactly() {
    let src = "(body bar (shape (subtract (box 100 10 10) (move (box 10 0.4 9) 0 1.124 0.5))))
(study pull (shape (shape-of bar)) (elastic (E 1000MPa) (nu 0.3))
  (fix a (+ x 49.5) (dofs x) (move (* 0.001 x) 0 0)) (fix b (- x 49.5) (dofs x) (move (* 0.001 x) 0 0)))";
    let s = solve(src, "pull", 1.004);
    assert!(s.report.cells_refined > 0 && s.report.thin_left.is_none(), "{:?}", s.report.warnings);
    for p in [[3.0, 1.0, 3.0], [3.0, 1.5, 3.0], [0.3, 0.9, -3.9], [0.3, 1.4, -4.2], [-4.0, 1.3, -4.1]] {
        let (u, (sigma, _, _)) = (s.value_at(p).unwrap(), s.field_at_point(p).unwrap());
        assert!((u[0] - 0.001 * p[0]).abs() < 1e-8 && (sigma[0] - 1.0).abs() < 1e-5, "{p:?}: u {u:?}, stress {sigma:?}");
    }
}

#[test]
#[cfg_attr(not(feature = "slow"), ignore = "slow: ./cpu-test.sh --slow")]
fn a_gap_the_cells_glue_shut_decides_no_claim() {
    for h in [2.0, 4.0] {
        let s = solve(SLIT, "def", h);
        assert!(s.report.glued.is_none() && s.report.cells_refined > 0 && s.report.thin_left.is_some(), "{h} mm: {:?}", s.report.warnings);
    }
    let s = solve(&SLIT.replace("(box 0.4 20 9)", "(box 0.05 20 9)"), "def", 2.0);
    let g = s.report.glued.unwrap_or_else(|| panic!("no gap found glued: {:?}", s.report.warnings));
    assert!(g.0 >= 2 && g.2 < 0.1 && (g.1[0] - 20.2).abs() < 0.5 && g.1[2] > -4.0, "{g:?}");
    assert!(s.report.warnings.iter().any(|w| w.contains("glued shut") && w.contains("split to")), "{:?}", s.report.warnings);
    let slot = "(body beam (shape (max (box 100 10 10) (neg (max (- (abs z) 0.3) (neg x))))))
      (study tip (shape (shape-of beam)) (elastic (E 1000MPa) (nu 0))
        (fix wall (+ x 49.5)) (load tip (force 0 0 -10N) (region (- 49 x))))";
    assert!(solve(slot, "tip", 1.0).report.glued.is_none());
}

#[test]
#[cfg_attr(not(feature = "slow"), ignore = "slow: ./cpu-test.sh --slow")]
fn a_bar_cut_through_by_a_hairline_gap_decides_no_claim() {
    let src = "(body bar (shape (subtract (move (box 20 8 8) 10 0 0) (move (box 0.01 16 16) 5.01 0 0))) (attr material \"steel\"))
(study s (shape (shape-of bar)) (elastic (material steel)) (fix root (- x 1)) (load tip (force 0 0 -1N) (region (- 19 x))) (res 1))
(require stiff (max-displacement s < 0.1))
(require strong (min-safety-factor s > 2))";
    for (name, c) in checks(src) {
        assert_eq!(c.status, ink::claims::Status::Unknown, "{name}: {c:?}");
    }
    let g = solve(src, "s", 1.0).report.glued.expect("the gap is found");
    assert!((g.1[0] - 5.01).abs() < 0.3, "{g:?}");
}

#[test]
#[cfg_attr(not(feature = "slow"), ignore = "slow: ./cpu-test.sh --slow")]
fn a_bar_cut_through_by_a_hair_holds_no_claim_and_flush_pieces_still_decide() {
    let study = |part: &str| {
        format!(
            "(def part {part})
(study s (shape part) (elastic (material steel)) (fix root (- x 1)) (load tip (force 0 0 -1N) (region (- 19 x))) (res 1))
(require stiff (max-displacement s < 0.1))
(require strong (min-safety-factor s > 2))"
        )
    };
    let bar = "(move (box 20 4 4) 10 0 0)";
    let mut parts: Vec<String> = Vec::new();
    for w in ["0.001", "0.0001", "0.000001"] {
        parts.push(format!("(subtract {bar} (move (box {w} 40 40) 5.01 0 0))"));
        parts.push(format!("(smooth-union (subtract {bar} (move (box {w} 40 40) 5.01 0 0)) (move (box 1 1 1) 1 0 0) 0.1)"));
        parts.push(format!("(smooth-union (move (box 10 4 4) 5 0 0) (move (box 10 4 4) (+ 15 {w}) 0 0) {w})"));
    }
    for half in ["0.0005", "0.00005", "5e-07"] {
        parts.push(format!("(subtract {bar} (/ (- (abs (- (+ x (* 0.3 y) (* 0.2 z)) 5.01)) {half}) 1.063014581))"));
    }
    parts.push("(min (move (box 10 4 4) 5 0 0) (move (box 10 4 4) 15.000001 0 0))".into());
    for part in &parts {
        for (name, c) in checks(&study(part)) {
            assert_ne!(c.status, ink::claims::Status::Holds, "{part} {name}: {c:?}");
        }
    }
    for (name, c) in checks(&study("(min (move (box 10 4 4) 5 0 0) (move (box 10 4 4) 15 0 0))")) {
        assert_eq!(c.status, ink::claims::Status::Holds, "flush {name}: {c:?}");
    }
    let posts = "(def posts (min (move (box 2 2 6) -3 -2 3) (move (box 2 2 6) -3 2 3) (move (box 2 2 6) 3 -2 3) (move (box 2 2 6) 3 2 3)))
(study s (shape (min posts (box 12 8 2))) (elastic (material steel)) (fix root (- z -0.5)) (load tip (force 0 0 -1N) (region (- 5 z))) (res 0.25))
(require stiff (max-displacement s < 0.1))";
    assert_eq!(checks(posts)[0].1.status, ink::claims::Status::Holds, "posts");
}

#[test]
fn a_sharp_corner_beside_a_round_its_cells_resolve_leaves_stress_claims_unknown() {
    use ink::claims::Status::{Holds, Unknown};
    let part = |rib: &str| {
        format!(
            "(import \"std\")
(def rounded (smooth-union (move (box 30 100 4) 0 0 -2) (move (box 8 100 24) 15 0 2) 3.5))
(def rib (move (box 2 100 3) 6 0 0.5))
(study s (shape (max {rib} (- (abs y) 5))) (elastic (E 200000MPa) (nu 0.3) (yield 250MPa))
 (fix root (+ x 14)) (load tip (force 1N 0 0) (region (- 12 z))) (res 1))
(require lt (max-stress s < 1000MPa))
(require sf (min-safety-factor s > 0.001))"
        )
    };
    for (name, c) in checks(&part("(min rounded rib)")) {
        assert!(c.status == Unknown && undecided(&c).contains("sharp inside corner"), "square {name}: {c:?}");
    }
    for (name, c) in checks(&part("(smooth-union rounded rib 3.5)")) {
        assert_eq!(c.status, Holds, "rounded {name}: {c:?}");
    }
    for (name, c) in checks(&part("rounded")) {
        assert!(!undecided(&c).contains("sharp inside corner"), "no rib {name}: {c:?}");
    }
}

#[test]
fn a_sharp_corner_no_load_passes_holds_no_claim_back_and_one_load_passes_is_left_out_beyond_its_margin() {
    use ink::claims::Status::{Holds, Unknown};
    let part = |bar: f64, hold: f64, block: f64, at: f64| {
        format!(
            "(import \"std\")
(def block (move (box 8 {block} {block}) {} 0 0))
(study s (shape (min (move (box 60 {bar} {bar}) 10 0 0) block)) (elastic (E 200000MPa) (nu 0.3) (yield 250MPa))
 (fix hold (- (abs x) {hold})) (load tip (force 0 0 -100N) (region (- 39 x))) (res 0.5))
(require lt (max-stress s < 1000MPa))
(require sf (min-safety-factor s > 0.001))
(require lt-x (max-stress s < 1000MPa (excluding sharp-corners)))",
            at + 4.0 * at.signum()
        )
    };
    for (name, c) in checks(&part(8.0, 3.0, 12.0, -12.0)) {
        assert_eq!(c.status, Holds, "behind the hold {name}: {c:?}");
    }
    for (name, c) in checks(&part(4.0, 1.0, 6.0, 12.0)) {
        if name == "lt-x" {
            assert_eq!(c.status, Holds, "left out {name}: {c:?}");
        } else {
            assert!(c.status == Unknown && undecided(&c).contains("sharp inside corner") && undecided(&c).contains("that load passes"), "loaded {name}: {c:?}");
        }
    }
}

#[test]
fn the_stress_just_past_a_loaded_corner_s_margin_is_read_on_coarse_cells() {
    let src = "(study s (shape (min (move (box 20.3 12 12) 10.15 0 0) (move (box 20 4 4) 30.3 0 0))) (elastic (E 200000MPa) (nu 0.3))
 (fix hold (- x 1)) (load tip (force 0 0 -100N) (region (- 39.3 x))) (res 2))";
    let (mut d, ctx) = doc_ctx(src);
    let sol = sim::run_study(&mut d, &ctx, "s", Some(2.0), 1e-9).unwrap().0;
    let margin = sol.crease_margin().expect("its corners attached by its solve");
    assert_eq!(margin, 4.0);
    let peak = sol.max_cell_scalar().unwrap().value;
    let at = |x: f64| sol.field_at_point([x, 0.0, 1.99]).unwrap().1;
    let (past, within) = (at(20.3 + margin + 0.1), at(20.3 + 0.5 * margin));
    assert!(peak > 0.97 * past && peak < within, "peak {peak}: {past} just past the margin, {within} within it");
}

#[test]
fn a_sharp_corner_load_passes_in_a_soft_or_lightly_loaded_part_holds_no_claim_and_one_no_load_strains_none() {
    use ink::claims::Status::{Holds, Unknown};
    let part = |material: &str, light: &str| {
        format!(
            "(import \"std\")
(def beam (move (box 60 4 4) 10 0 0))
(def clip (min (move (box 60 4 4) 10 20 0) (move (box 8 6 6) 16 20 0)))
(study s (shape (min beam clip)) (elastic {material})
 (fix hold (- (abs x) 1)) (load main (force 0 0 -300N) (region (max (- 39 x) (- y 10)))) (load light (force 0 0 {light}) (region (max (- 39 x) (- 10 y)))) (res 0.5))
(require lt (max-stress s < 2000MPa))
(require sf (min-safety-factor s > 0.1))
(require lt-x (max-stress s < 2000MPa (excluding sharp-corners)))"
        )
    };
    let steel = "(E 200000MPa) (nu 0.3) (yield 250MPa)";
    let plastic = "(E (* 1MPa (select (- y 10) 200000 100))) (nu 0.3) (yield (* 1MPa (select (- y 10) 250 0.01)))";
    for material in [steel, plastic] {
        for (name, c) in checks(&part(material, "-0.005N")) {
            if name == "lt-x" {
                assert_eq!(c.status, Holds, "left out {name}: {c:?}");
            } else {
                let at = undecided(&c);
                assert!(c.status == Unknown && at.contains("sharp inside corner") && at.contains("that load passes"), "{material} {name}: {c:?}");
            }
        }
    }
    let mut unloaded = part(steel, "0N").replace("-300N", "0N");
    unloaded = unloaded.replace("(require lt-x (max-stress s < 2000MPa (excluding sharp-corners)))", "");
    for (name, c) in checks(&unloaded) {
        assert!(!undecided(&c).contains("that load passes"), "no load {name}: {c:?}");
    }
}

#[test]
fn a_laminate_s_stiff_layer_hides_no_loaded_steel_corner_beside_it() {
    for (bend, strength) in [("0.05N", ""), ("0.00001N", "(yield (* 1MPa (select (- y 10) 250 (select (+ z 1.13) 1 100000))))")] {
        let src = format!(
            "(import \"std\")
(def beam (min (move (box 60 4 4) 10 0 0) (move (box 8 6 6) 16 0 0)))
(def pad (move (box 60 4 4) 10 20 0))
(study s (shape (min beam pad)) (elastic (E (* 1MPa (select (- y 10) 200000 (select (+ z 1.13) 1 200000)))) (nu 0.3) {strength})
 (fix hold (- (abs x) 1)) (load bend (force 0 0 -{bend}) (region (max (- 39 x) (- y 10)))) (load pull (force 50000N 0 0) (region (max (- 39 x) (- 10 y) (- -0.5 z)))) (res 0.5))"
        );
        let (mut d, ctx) = doc_ctx(&src);
        let sol = sim::run_study(&mut d, &ctx, "s", Some(0.5), 1e-9).unwrap().0;
        let at = sol.loaded_corner();
        assert!(at.is_some_and(|p| p[1].abs() < 4.0 && ((p[0] - 12.0).abs() < 1.0 || (p[0] - 20.0).abs() < 1.0)), "{strength}: {at:?}");
    }
}

#[test]
fn corners_and_shallow_grooves_glue_no_gap() {
    let shapes = [
        "(min (move (box 60 10 10) 30 0 0) (move (box 10 10 40) 5 0 20))",
        "(max (move (box 60 10 20) 30 0 0) (neg (- (* 0.966 (abs (- x 30))) (* 0.259 z))))",
        "(max (move (box 60 10 10) 30 0 0) (neg (max (- (abs (- x 30.2)) 0.2) (- 4 z))))",
    ];
    for shape in shapes {
        let src = format!(
            "(body part (shape {shape}) (attr material \"steel\"))
(study def (shape (shape-of part)) (elastic (material steel)) (fix root (- x 1)) (load tip (force 0 0 -10N) (region (- 59 x))))"
        );
        for h in [2.0, 4.0] {
            assert!(solve(&src, "def", h).report.glued.is_none(), "{shape} at {h} mm: {:?}", solve(&src, "def", h).report.glued);
        }
    }
}

#[test]
#[cfg_attr(not(feature = "slow"), ignore = "slow: ./cpu-test.sh --slow")]
fn a_peak_on_a_curve_its_cells_do_not_resolve_is_unknown_until_they_do() {
    use ink::claims::Status::{Holds, Unknown};
    // CalculiX peak: 2.95 MPa.
    let bore = "(def part (max (box 80 40 4) (pow (- 1 (len2 x y)) 3)))
(study s (shape part) (elastic (E 200000MPa) (nu 0.3) (yield 250MPa))
 (fix wall (+ x 39.9)) (load pull (force 160N 0 0) (region (- 39.9 x))) (res 1))
(require under (max-stress s < 2.9MPa))
(require over (max-stress s > 2.9MPa))";
    for (name, c) in checks(bore) {
        assert!(c.status == Unknown && undecided(&c).contains("curved to a radius of 0.99") && undecided(&c).contains("refine (res r) to 0.17"), "{name}: {c:?}");
    }
    // Peterson peak: 32.4 MPa.
    let small = |res: &str| {
        format!(
            "(def part (max (box 16 8 2) (- 1 (len2 x y))))
(study s (shape part) (elastic (E 200000MPa) (nu 0.3) (yield 250MPa))
 (fix wall (+ x 7.9)) (load pull (force 160N 0 0) (region (- 7.9 x))) (res {res}))
(require under (max-stress s < 60MPa (excluding support-margin)))
(require over (max-stress s > 20MPa (excluding support-margin)))"
        )
    };
    for (res, want) in [("1", Unknown), ("0.0625", Holds)] {
        for (name, c) in checks(&small(res)) {
            assert!(c.status == want && (want == Holds || undecided(&c).contains("refine (res r) to 0.17")), "{res}, {name}: {c:?}");
            let read = measured(&c).unwrap();
            assert!(want == Unknown || (read - 32.4).abs() < 0.02 * 32.4, "{res}, {name}: read {read} MPa");
        }
    }
    let bar = format!("{BAR}\n(require under (max-stress pull < 12MPa (excluding support-margin)))\n(require over (max-stress pull > 7.5MPa (excluding support-margin)))");
    for (name, c) in checks(&bar) {
        assert_eq!(c.status, Holds, "{name}: {c:?}");
    }
    let s = solve(BAR, "pull", 4.0);
    for p in [[-48.0, 0.0, 0.0], [-42.0, 0.0, 0.0], [-36.6, -3.2, 3.2]] {
        let (_, vm, _) = s.field_at(p).unwrap();
        assert!((vm - 10.0).abs() < 1e-4, "{vm} MPa at {p:?}");
    }
}

#[test]
#[cfg_attr(not(feature = "slow"), ignore = "slow: ./cpu-test.sh --slow")]
fn a_bonded_rings_safety_factor_is_not_decided_across_its_curved_interface() {
    // Lame bonded two-material ring: min safety factor 14.443.
    let src = "(def r (len2 x y))\n(def part (max (extrude-z (ring-2d 10 14) 0 4) (neg x) (neg y)))
(study s (shape part) (elastic (E (* 1MPa (select (- r 12) 200000 100000))) (nu 0) (yield (* 1MPa (select (- r 12) 250 50))))
 (fix sx (- x 0.001) (dofs x)) (fix sy (- y 0.001) (dofs y)) (fix sz (- z 0.001) (dofs z))
 (load inside (pressure 2MPa) (region (max (- r 10.05) (- 0.001 x) (- 0.001 y) (- 0.001 z) (- z 3.999)))) (res 0.25))
(require under (min-safety-factor s < 14.1541349454))
(require over (min-safety-factor s > 14.1541349454))";
    for (name, c) in checks(src) {
        let sf = measured(&c).unwrap();
        assert!(c.status == ink::claims::Status::Unknown && undecided(&c).contains("not flat along the cells") && (12.0..14.0).contains(&sf), "{name}: {sf}: {c:?}");
    }
}

#[test]
#[cfg_attr(not(feature = "slow"), ignore = "slow: ./cpu-test.sh --slow")]
fn the_safety_factor_takes_each_materials_own_yield() {
    let study = |e: &str, nu: &str| {
        format!(
            "(body a (shape (move (box 50 10 10) 25 0 0)) (attr E 3500MPa) (attr nu 0.3) (attr yield 250MPa))
(body b (shape (move (box 50 10 10) 75 0 0)) (attr E 3500MPa) (attr nu 0.3) (attr yield 50MPa))
(assembly root (instance sa a) (instance pb b))
(study one (shape (shape-of root)) (elastic (E (* 1MPa {e})) (nu {nu}) (yield (by-body root yield)))
  (fix sx (- x 0.01) (dofs x)) (fix sy (- y -4.99) (dofs y)) (fix sz (- z -4.99) (dofs z))
  (load pull (force 4000N 0 0) (region (- 99 x))) (res 1))
(require sf (min-safety-factor one > 1.5))"
        )
    };
    let (_, c) = &checks(&study("3500", "0.3"))[0];
    let (sf, lo, hi) = claim_band(c).unwrap();
    assert!(c.status == ink::claims::Status::Fails && (sf - 1.25).abs() < 0.02 * 1.25 && lo <= 1.25 && 1.25 <= hi, "{sf} in [{lo}, {hi}]: {c:?}");
    let steel_pla = study("(select (- x 50) 200000 3500)", "(select (- x 50) 0.3 0.36)");
    let (_, c) = &checks(&steel_pla)[0];
    assert!(c.status == ink::claims::Status::Fails && grid_error(c).is_some() && measured(c).unwrap() < 1.25, "{c:?}");
}

#[test]
#[cfg_attr(not(feature = "slow"), ignore = "slow: ./cpu-test.sh --slow")]
fn a_material_layer_thinner_than_the_cells_is_split_to_or_left_undecided() {
    let heat = |lo: f64, hi: f64, lim: f64| {
        format!(
            "(def part (move (box 20 2 2) 10 0 0))
(def pad (max (- {lo} x) (- x {hi})))
(study hot (shape part) (heat (k (* 1W/m/K (select pad 0.2 200))))
 (temperature cold (- x 0.01) 20degC)
 (source chip (power 0.2W) (region (- 19 x))))
(require cool (max-temperature hot < {lim}degC))
(require warm (max-temperature hot > {lim}degC))"
        )
    };
    let truth = |t: f64| 20.0 + t / (0.2e-3 * 20.0) + (18.99 - t) / (0.2 * 20.0) + 0.125;
    use ink::claims::Status::{Fails, Holds, Unknown};
    let c = checks(&heat(9.07, 9.17, 35.0));
    let v = measured(&c[0].1).unwrap();
    assert!((v - truth(0.1)).abs() <= grid_error(&c[0].1).unwrap() && c[0].1.status == Fails && c[1].1.status == Holds, "{v}: {c:?}");
    for (lo, hi, lim) in [(9.07, 9.09, 27.0), (9.013, 9.053, 30.0)] {
        let (c, t) = (checks(&heat(lo, hi, lim)), hi - lo);
        assert!(c[0].1.status != Holds && c[1].1.status != Fails, "{t}: {c:?}");
        assert!(c[0].1.status != Unknown || format!("{c:?}").contains("not of one material"), "{t}: {c:?}");
    }
    let (_, c) = &checks(
        "(def part (box 40 10 10))
(def strip (max (- 0.1 z) (- z 0.3) (- (abs y) 4) (- (abs x) 15)))
(study s (shape part)
 (elastic (E (* 1MPa (select strip 600000 200000))) (nu 0.3) (yield (* 1MPa (select strip 25 250))))
 (fix root (+ x 19)) (load pull (force 1000N 0 0) (region (- 19 x))) (res 1))
(require safe (min-safety-factor s > 1.5))",
    )[0];
    assert!(c.status != Holds, "{c:?}");
    assert!(c.status == Unknown || (measured(c).unwrap() - 0.86).abs() < 0.1, "{c:?}");
}

#[test]
fn a_peak_on_an_edge_oblique_to_the_cells_is_read_on_the_edge() {
    let bar = |deg: f64, a: f64, z0: f64| {
        let (c, s) = (deg.to_radians().cos(), deg.to_radians().sin());
        let ctr = a;
        format!(
            "(def u (+ (* {c} (- y {ctr})) (* {s} (- z {ctr}))))
(def v (- (* {c} (- z {ctr})) (* {s} (- y {ctr}))))
(study s (shape (max (- (abs u) {h}) (- (abs v) {h}) (neg x) (- x 14))) (elastic (E 200000MPa) (nu 0))
 (fix a (- x 0.001) (move (* 1e-4 x (- z {z0})) 0 (* -5e-5 x x)))
 (fix b (- 13.999 x) (move (* 1e-4 x (- z {z0})) 0 (* -5e-5 x x))))",
            h = a / 2.0
        )
    };
    for (deg, a, z0, res) in [(37.0, 1.25, 1.25, 0.25), (37.0, 1.25, 1.25, 0.5), (36.0, 1.2, 1.2 + 0.5 * 1.2 * (36f64.to_radians().cos() + 36f64.to_radians().sin()), 0.5)] {
        let (c, s) = (f64::to_radians(deg).cos(), f64::to_radians(deg).sin());
        let edge = a / 2.0 * (c + s);
        let exact = 20.0 * ((a + edge - z0).abs()).max((a - edge - z0).abs());
        let (mut d, ctx) = doc_ctx(&bar(deg, a, z0));
        let sol = sim::run_study(&mut d, &ctx, "s", Some(res), 1e-9).unwrap().0;
        let (read, peak) = (sol.max_cell_scalar().unwrap(), sol.climbed_scalar().unwrap());
        assert!(
            (peak.value / exact - 1.0).abs() < 0.005 && read.value < 0.99 * exact,
            "{deg} deg, a {a}, z0 {z0}, res {res}: {} for {exact} at {:?}, read {}",
            peak.value,
            peak.at,
            read.value
        );
    }
}

#[test]
fn an_interface_a_cell_off_every_grids_planes_is_held_in_series_by_its_cell() {
    let src = "(def part (move (box 20 2 2) 10 0 0))
(study hot (shape part) (heat (k (* 1W/m/K (select (- x 10.03) 0.2 200))))
 (temperature cold (- x 0.01) 20degC)
 (source chip (power 0.2W) (region (- 19 x))) (res 0.1))
(require cool (max-temperature hot < 2526degC))";
    let (_, c) = &checks(src)[0];
    let v = measured(c).unwrap();
    let e = grid_error(c).unwrap_or(f64::INFINITY);
    assert!(c.status == ink::claims::Status::Fails && (v - 2527.3675).abs() < e && e < 0.1, "{v}: {c:?}");
    for res in [0.1, 0.2] {
        let t = solve(src, "hot", res).max_nodal().unwrap().value;
        assert!((t - 2527.3675).abs() < 1e-3, "cells {res}: {t} C");
    }
}

#[test]
fn a_hold_across_a_laminates_face_reads_its_materials_in_series() {
    for (res, within) in [(0.1, 1e-3), (0.2, 1e-3), (0.4, 0.03)] {
        let src = "(def part (move (box 20 2 2) 10 0 0))
(study hot (shape part) (heat (k (* 1W/m/K (select (- x 10.13) 0.2 200))))
 (temperature cold (- x 10.05) 20degC) (source chip (power 0.2W) (region (- 19 x))))";
        let t = solve(src, "hot", res).max_nodal().unwrap().value;
        assert!((t - 42.3425).abs() < within, "cells {res}: {t} C");
    }
}

fn pulled_bar(e: &str, yield_: &str, res: f64, claims: &str) -> String {
    format!(
        "(def part (max (neg x) (- x 24) (- (abs (- y 5)) 5) (- (abs (- z 5)) 5)))
(study s (shape part) (elastic (E (* 1MPa {e})) (nu 0) (yield (* 1MPa {yield_})))
 (fix a (- x 0.001) (move 0 0 0))
 (fix b (- 23.999 x) (move 0.01 0 0)) (res {res}))
{claims}"
    )
}

#[test]
fn bonded_bars_off_every_grids_planes_read_their_materials_in_series_and_in_parallel() {
    use ink::claims::Status::{Fails, Holds};
    let series = 0.01 / (16.44 / 200000.0 + 7.56 / 2000.0);
    let band = "(select (max (- 8.2 x) (- x 15.76)) 2000 200000)";
    let layer = |v: &str| format!("(select (- z 3.3) {v})");
    let res = 0.25;
    let c = checks(&pulled_bar(
        band,
        "250",
        res,
        "(require over (max-stress s > 2.3MPa (excluding support-margin)))\n(require under (max-stress s < 2.3MPa (excluding support-margin)))",
    ));
    let v = measured(&c[0].1).unwrap();
    assert!(c[0].1.status == Holds && c[1].1.status == Fails && (v / series - 1.0).abs() < 2e-5, "series, {res}: {v} for {series}: {c:?}");
    assert!(grid_error(&c[0].1).is_some_and(|e| e < 1e-4 * series), "series, {res}: {c:?}");
    let res = 0.25;
    let c = checks(&pulled_bar(
        &layer("2000 200000"),
        &layer("2 250"),
        res,
        "(require stress-over (max-stress s > 74MPa (excluding support-margin)))
(require stress-under (max-stress s < 102MPa (excluding support-margin)))
(require sf-over (min-safety-factor s > 2.1 (excluding support-margin)))
(require sf-under (min-safety-factor s < 2.1 (excluding support-margin)))",
    ));
    let (stress, sf) = (measured(&c[0].1).unwrap(), measured(&c[2].1).unwrap());
    assert!((stress / (200000.0 * 0.01 / 24.0) - 1.0).abs() < 1e-3 && (sf / 2.4 - 1.0).abs() < 1e-3, "parallel, {res}: {stress} {sf}: {c:?}");
    let bound = excluded_value(&c[2].1, "yield-between-reads").unwrap();
    assert!((bound / 2.4 - 1.0).abs() < 1e-3, "parallel, {res}: bound {bound}");
    assert!(c.iter().all(|(name, c)| c.status == if name == "sf-under" { Fails } else { Holds }), "parallel, {res}: {c:?}");
}

#[test]
fn a_laminate_cell_is_bounded_by_each_sides_least_yield_not_its_samples() {
    let src = pulled_bar("(select (- z 3.3) 2000 200000)", "(select (- z 3.3) 2 250)", 0.25, "");
    let s = solve(&src, "s", 0.25);
    let mixed = |b: &[([f64; 3], [f64; 3])]| {
        b.iter()
            .map(|(lo, hi)| {
                let (soft, stiff, stripe) = (lo[2] < 3.3, hi[2] > 3.3, lo[2] < 3.34 && hi[2] > 3.31);
                let least = if soft {
                    2.0
                } else if stripe {
                    100.0
                } else {
                    250.0
                };
                (soft && stiff || stripe).then_some(sim::MixedCell { least, stiffest: if stiff { 200000.0 } else { 2000.0 } })
            })
            .collect::<Vec<_>>()
    };
    let factor = 1.0 / s.ratio_between_reads(false, &mixed).unwrap().value;
    assert!(factor <= 1.2 * (1.0 + 1e-3) && factor > 1.1, "{factor}");
}

#[test]
fn a_cell_not_of_one_material_is_bounded_by_its_stiffest() {
    let exact = 250.0 / (22000.0 * 0.01 / 24.0);
    for res in [0.5, 1.0, 2.0] {
        let (_, c) = &checks(&pulled_bar("(* 2000 (+ 1 z))", "250", res, "(require safe (min-safety-factor s > 20 (excluding support-margin)))"))[0];
        let bound = excluded_value(c, "yield-between-reads").unwrap();
        assert!(bound <= exact * (1.0 + 1e-4) && bound > 0.95 * exact, "{res}: {bound} for {exact}: {c:?}");
    }
}

fn bar_heat(k: &str, limit: f64) -> ink::claims::Check {
    let src = format!(
        "(def part (move (box 20 2 2) 10 0 0))
(study hot (shape part) (heat (k (* 1W/m/K {k})))
 (temperature cold (- x 0.01) 20degC)
 (source chip (power 0.2W) (region (- 19 x))) (res 0.2))
(require cool (max-temperature hot < {limit}degC))"
    );
    checks(&src).remove(0).1
}

#[test]
fn a_layer_is_not_taken_as_an_interface_by_another_body_of_its_material() {
    let c = bar_heat("(select (min (max (- 10.52 x) (- x 10.59)) (max (- 8.8 x) (- x 10.4))) 0.2 200)", 435.0);
    assert!(c.status != ink::claims::Status::Holds, "{c:?}");
    assert!(c.status != ink::claims::Status::Fails || (measured(&c).unwrap() - 441.96).abs() < 0.03 * 441.96, "{c:?}");
}

#[test]
fn a_layer_on_a_gentle_slope_is_not_taken_as_the_slope() {
    let c = bar_heat("(select (max (- 10.405 x) (- x 10.435)) 1 (+ 100 (* 6.366197723675814 (atan (/ (- x 10.42) 0.1)))))", 30.5);
    assert!(c.status != ink::claims::Status::Holds, "{c:?}");
}

#[test]
#[cfg_attr(not(feature = "slow"), ignore = "slow: ./cpu-test.sh --slow")]
fn a_smooth_property_with_a_least_value_inside_is_resolved() {
    let c = bar_heat("(+ 100 (/ (* (- x 10.1) (- x 10.1)) 10))", 70.0);
    assert!(c.status == ink::claims::Status::Holds && (measured(&c).unwrap() - 29.4517).abs() < 0.01 * 29.4517, "{c:?}");
}

#[test]
#[cfg_attr(not(feature = "slow"), ignore = "slow: ./cpu-test.sh --slow")]
fn a_film_in_a_cells_outer_part_is_not_hidden_by_what_varies_nearer_its_centre() {
    use ink::claims::Status::{Holds, Unknown};
    let film = "(max (- 10.01 x) (- x 10.03))";
    let v = "(min 200 (+ 2 (* 990 (abs (- x 10.2)))))";
    for (what, k, truth) in [
        ("beside a joint of two metals", format!("(select {film} 0.1 (select (- x 10.06) 200 150))"), 35.654),
        ("beside a thinner film of k 150", format!("(select {film} 0.1 (select (max (- 10.06 x) (- x 10.07)) 150 200))"), 34.868),
        ("on a graded dip", format!("(select {film} 0.1 {v})"), 35.232),
    ] {
        let c = bar_heat(&k, 30.0);
        assert!(c.status != Holds, "{what}: {c:?}");
        assert!(c.status == Unknown || (measured(&c).unwrap() - truth).abs() < 0.05 * truth, "{what}: {c:?}");
    }
    let c = bar_heat(v, 30.0);
    assert!(c.status != ink::claims::Status::Fails && (c.status == Unknown || (measured(&c).unwrap() - 25.238).abs() < 0.03 * 25.238), "{c:?}");
    let c = bar_heat(&format!("(select (max (- 10.005 x) (- x 10.045)) 2 {v})"), 26.0);
    assert!(c.status != Holds, "{c:?}");
}

#[test]
#[cfg_attr(not(feature = "slow"), ignore = "slow: ./cpu-test.sh --slow")]
fn no_placement_of_a_film_and_a_step_beside_it_in_a_cell_hides_the_film() {
    let case = |f: f64, d: f64| bar_heat(&format!("(select (max (- {f} x) (- x {})) 0.1 (select (max (- {d} x) (- x {})) 150 200))", f + 0.02, d + 0.01), 30.0);
    let placements = (0..20).map(|i| (10.0 + 0.01 * i as f64, 10.05 + 0.01 * i as f64)).chain([10.16, 10.17, 10.175, 10.18].into_iter().flat_map(|f| [(f, 10.13), (f, 10.14)]));
    for (f, d) in placements {
        let c = case(f, d);
        assert!(c.status != ink::claims::Status::Holds, "film {f}, step {d}: {c:?}");
    }
}

#[test]
#[cfg_attr(not(feature = "slow"), ignore = "slow: ./cpu-test.sh --slow")]
fn a_property_dipping_toward_zero_is_judged_as_its_cells_average_it() {
    let wrong = |c: &ink::claims::Check, holds: bool| c.status == if holds { ink::claims::Status::Fails } else { ink::claims::Status::Holds };
    for (name, k, limit, holds) in [
        ("dip-10.0125", "(min 200 (+ 0.01 (* 100 (abs (- x 10.0125)))))", 30.0, false),
        ("dip-10.037", "(min 200 (+ 0.01 (* 100 (abs (- x 10.037)))))", 30.0, false),
        ("dip-10.05", "(min 200 (+ 0.01 (* 100 (abs (- x 10.05)))))", 30.0, false),
        ("dip-10.1-lt32", "(min 200 (+ 0.01 (* 100 (abs (- x 10.1)))))", 32.0, false),
        ("dip-10.1-lt36", "(min 200 (+ 0.01 (* 100 (abs (- x 10.1)))))", 36.0, true),
        ("dip-10.1", "(min 200 (+ 0.01 (* 100 (abs (- x 10.1)))))", 30.0, false),
        ("dip-k1-10.3", "(min 200 (+ 1 (* 100 (abs (- x 10.3)))))", 30.05, true),
        ("dipsweep/d-0.01-100-10.1", "(min 200 (+ 0.01 (* 100 (abs (- x 10.1)))))", 34.79, true),
        ("dipsweep/d-0.01-100-10.15", "(min 200 (+ 0.01 (* 100 (abs (- x 10.15)))))", 34.79, true),
        ("dipsweep/d-0.01-100-10.3", "(min 200 (+ 0.01 (* 100 (abs (- x 10.3)))))", 34.79, true),
        ("dipsweep/d-0.1-100-10.1", "(min 200 (+ 0.1 (* 100 (abs (- x 10.1)))))", 32.42, true),
        ("dipsweep/d-0.1-100-10.15", "(min 200 (+ 0.1 (* 100 (abs (- x 10.15)))))", 32.42, true),
        ("dipsweep/d-0.1-100-10.3", "(min 200 (+ 0.1 (* 100 (abs (- x 10.3)))))", 32.42, true),
        ("dipsweep/d-1-100-10.1", "(min 200 (+ 1 (* 100 (abs (- x 10.1)))))", 30.05, true),
        ("dipsweep/d-1-100-10.15", "(min 200 (+ 1 (* 100 (abs (- x 10.15)))))", 30.05, true),
        ("dipsweep/d-1-100-10.3", "(min 200 (+ 1 (* 100 (abs (- x 10.3)))))", 30.05, true),
        ("dipsweep/d-1-1000-10.1", "(min 200 (+ 1 (* 1000 (abs (- x 10.1)))))", 26.06, true),
        ("dipsweep/d-1-1000-10.15", "(min 200 (+ 1 (* 1000 (abs (- x 10.15)))))", 26.06, true),
        ("dipsweep/d-1-1000-10.3", "(min 200 (+ 1 (* 1000 (abs (- x 10.3)))))", 26.06, true),
        ("dipsweep/d-5-100-10.1", "(min 200 (+ 5 (* 100 (abs (- x 10.1)))))", 28.41, true),
        ("dipsweep/d-5-100-10.15", "(min 200 (+ 5 (* 100 (abs (- x 10.15)))))", 28.41, true),
        ("dipsweep/d-5-100-10.3", "(min 200 (+ 5 (* 100 (abs (- x 10.3)))))", 28.41, true),
    ] {
        let c = bar_heat(k, limit);
        assert!(!wrong(&c, holds), "{name}: {c:?}");
    }
    let (_, c) = &checks(
        "(def part (move (box 20 2 2) 10 0 0))
(study pull (shape part) (elastic (E (* 1MPa (min 200000 (+ 200 (* 100000 (abs (- x 10.1))))))) (nu 0))
 (fix root (- x 0.01)) (load end (force 200N 0 0) (region (- 19 x))) (res 0.2))
(require stretch (max-displacement pull < 0.0111))",
    )[0];
    assert!(!wrong(c, true), "{c:?}");
}

#[test]
#[cfg_attr(not(feature = "slow"), ignore = "slow: ./cpu-test.sh --slow")]
fn a_film_is_judged_by_its_resistance_not_only_its_value() {
    let wrong = |c: &ink::claims::Check, holds: bool| c.status == if holds { ink::claims::Status::Fails } else { ink::claims::Status::Holds };
    for (name, k, limit, holds) in [
        (
            "boundary-film",
            "(select (max (- 10.023 x) (- x 10.027)) 0.01 (select (min (max (- 10.016 x) (- x 10.0175)) (max (- 10.032 x) (- x 10.033))) 120 (max 60 (min 200 (- 200 (* 700 (- x 10)))))))",
            35.0,
            false,
        ),
        ("decoy-next-box", "(select (max (- 10.001 x) (- x 10.005)) 0.01 (select (max (- 10.03 x) (- x 10.031)) 120 (max 60 (min 200 (- 200 (* 700 (- x 10)))))))", 35.0, false),
        ("floorbox-decoy", "(select (max (- 10.001 x) (- x 10.005)) 0.01 (select (max (- 10.007 x) (- x 10.008)) 120 (max 60 (min 200 (- 200 (* 700 (- x 10)))))))", 35.0, false),
        ("slope-film-control", "(select (max (- 10.001 x) (- x 10.005)) 0.01 (max 60 (min 200 (- 200 (* 700 (- x 10))))))", 35.0, false),
        ("v-film-10.0125", "(select (max (- 10.0115 x) (- x 10.0135)) 0.01 (min 200 (+ 0.5 (* 1000 (abs (- x 10.0125))))))", 28.0, false),
        ("v-film-10.037-lt38", "(select (max (- 10.036 x) (- x 10.038)) 0.01 (min 200 (+ 0.5 (* 1000 (abs (- x 10.037))))))", 38.0, true),
        ("v-film-10.037", "(select (max (- 10.036 x) (- x 10.038)) 0.01 (min 200 (+ 0.5 (* 1000 (abs (- x 10.037))))))", 28.0, false),
        ("v-film-10.05", "(select (max (- 10.049 x) (- x 10.051)) 0.01 (min 200 (+ 0.5 (* 1000 (abs (- x 10.05))))))", 28.0, false),
        ("v-film-10.1", "(select (max (- 10.099 x) (- x 10.101)) 0.01 (min 200 (+ 0.5 (* 1000 (abs (- x 10.1))))))", 28.0, false),
    ] {
        let c = bar_heat(k, limit);
        assert!(!wrong(&c, holds), "{name}: {c:?}");
    }
}

#[test]
fn a_smooth_property_is_resolved_where_a_step_is_not() {
    use ink::sim::variation_resolved as resolved;
    assert!(resolved(0.0, 0.0, 0.0), "one material");
    assert!(resolved(1.0, 2.0, 4.0), "affine");
    assert!(resolved(1.0, 4.0, 16.0), "least at the centre");
    assert!(resolved(0.14, 0.28, 0.6084), "least off the centre, past the half box");
    assert!(resolved(1.0, 2.05, 4.3) && resolved(1.0, 1.95, 3.7), "curved");
    assert!(!resolved(1.0, 1.0, 1.0), "a step");
    assert!(!resolved(0.76, 0.96, 1.0), "a step narrower than the cell");
    assert!(!resolved(10.0, 10.1, 10.2101), "a step on a slope growing slower than linearly");
    assert!(!resolved(0.25, 0.5, 5.0), "a step in the cell's outer part");
    assert!(!resolved(0.0, 0.0, 1.0), "a step in the cell's outer part, nothing within");
    assert!(!resolved(f64::INFINITY, f64::INFINITY, f64::INFINITY));
}

#[test]
#[cfg_attr(not(feature = "slow"), ignore = "slow: ./cpu-test.sh --slow")]
fn a_modal_study_with_a_symmetry_plane_decides_no_least_frequency() {
    let src = "(body full (shape (move (box 100 10 2) 50 0 0)) (attr material \"steel\"))
(body half (shape (move (box 100 10 1) 50 0 0.5)) (attr material \"steel\"))
(study fullm (shape (shape-of full)) (elastic (material steel)) (fix root (- x 0.5)) (modes 2) (res 0.5))
(study halfm (shape (shape-of half)) (elastic (material steel)) (fix root (- x 0.5)) (mirror sym z 0) (modes 2) (res 0.5))
(require f-full (min-frequency fullm > 300Hz))
(require f-half (min-frequency halfm > 300Hz))";
    let c = checks(src);
    assert!(c[0].1.status == ink::claims::Status::Fails && (measured(&c[0].1).unwrap() / 164.7 - 1.0).abs() < 0.05, "{:?}", c[0]);
    assert_eq!(c[1].1.status, ink::claims::Status::Unknown, "{:?}", c[1]);
    assert!(undecided(&c[1].1).contains("antisymmetric about the plane of symmetry 'sym'"), "{}", undecided(&c[1].1));
}

#[test]
#[cfg_attr(not(feature = "slow"), ignore = "slow: ./cpu-test.sh --slow")]
fn a_buckling_member_decides_no_displacement_claim() {
    let src = "(body s (shape (move (box 100 10 1) 50 0 0)) (attr material \"steel\"))
(study push (shape (shape-of s)) (elastic (material steel))
  (fix root (- x 0.5)) (load end (force -2000N 0 0) (region (- 99 x))) (res 0.25))
(require short (max-displacement push < 0.2))";
    let (_, c) = &checks(src)[0];
    assert_eq!(c.status, ink::claims::Status::Unknown, "{c:?}");
    assert!(undecided(c).contains("buckle"), "{}", undecided(c));
}

#[test]
#[cfg_attr(not(feature = "slow"), ignore = "slow: ./cpu-test.sh --slow")]
fn a_rod_on_a_squeezed_block_has_its_buckle_found() {
    for press in [0.0, 1000.0, 5000.0, 20000.0] {
        let src = format!(
            "(def part (min (move (box 10 10 10) 5 5 0) (move (box 30 1.5 1.5) 25.0 5 0)))
(study s (shape part) (elastic (E 200000MPa) (nu 0.3) (yield 1000MPa)) (fix base (- y 0.5))
  (load press (force 0 -{press}N 0) (region (- 9.5 y))) (load push (force -462.638N 0 0) (region (- 39.5 x))))"
        );
        let s = solve(&src, "s", 0.5);
        let b = s.report.buckle.as_ref().unwrap_or_else(|| panic!("pressed {press}: no buckling analysis: {:?}", s.report.warnings));
        assert!(b.failure.is_none() && b.low < 0.55 && b.factor > 0.45, "pressed {press}: {b:?}");
    }
}

#[test]
#[cfg_attr(not(feature = "slow"), ignore = "slow: ./cpu-test.sh --slow")]
fn a_rod_and_a_post_out_of_one_block_have_the_rods_buckle_found() {
    for press in [0.0, 500.0, 1000.0, 1500.0] {
        let src = format!(
            "(def part (min (move (box 10 10 10) 5 5 0) (min (move (box 30 1.5 1.5) 25.0 5 0) (move (box 4 20 4) 5 20 0))))
(study s (shape part) (elastic (E 200000MPa) (nu 0.3) (yield 1000MPa)) (fix base (- y 0.5))
  (load pb (force 0 -{press}N 0) (region (- 29.5 y))) (load push (force -462.6N 0 0) (region (- 39.5 x))))"
        );
        let s = solve(&src, "s", 0.25);
        let b = s.report.buckle.as_ref().unwrap_or_else(|| panic!("post pressed {press}: no buckling analysis: {:?}", s.report.warnings));
        assert!(b.failure.is_none() && b.low < 0.55 && b.factor > 0.45, "post pressed {press}: {b:?}");
    }
}

#[test]
#[cfg_attr(not(feature = "slow"), ignore = "slow: ./cpu-test.sh --slow")]
fn rods_in_line_through_thick_blocks_buckle_as_one_column() {
    let cases: [(&str, f64, &str); 5] = [
        (
            "chain3_x",
            0.5005,
            r#"(def part (min (min (min (min (move (box 30 1.5 1.5) 15.0 0 0) (move (box 10 10 10) 35.0 0 0)) (move (box 30 1.5 1.5) 55.0 0 0)) (move (box 10 10 10) 75.0 0 0)) (move (box 30 1.5 1.5) 95.0 0 0)))
(study s (shape part) (elastic (E 200000MPa) (nu 0.3) (yield 1000MPa)) (fix base (- x 0.5))
  (load push (force -42.1N 0 0) (region (- 109.5 x))) (res 0.5))"#,
        ),
        (
            "chain3_x15",
            0.6668,
            r#"(def part (min (min (min (min (move (box 30 1.5 1.5) 15.0 0 0) (move (box 10 10 10) 35.0 0 0)) (move (box 30 1.5 1.5) 55.0 0 0)) (move (box 10 10 10) 75.0 0 0)) (move (box 30 1.5 1.5) 95.0 0 0)))
(study s (shape part) (elastic (E 200000MPa) (nu 0.3) (yield 1000MPa)) (fix base (- x 0.5))
  (load push (force -31.6N 0 0) (region (- 109.5 x))) (res 0.5))"#,
        ),
        (
            "ladder_x",
            0.5000,
            r#"(def part (min (min (min (min (min (min (min (min (move (box 25 1.5 1.5) 12.5 -4 0) (move (box 25 1.5 1.5) 12.5 4 0)) (move (box 25 1.5 1.5) 45.5 -4 0)) (move (box 25 1.5 1.5) 45.5 4 0)) (move (box 25 1.5 1.5) 78.5 -4 0)) (move (box 25 1.5 1.5) 78.5 4 0)) (move (box 8 12 10) 29.0 0 0)) (move (box 8 12 10) 62.0 0 0)) (move (box 8 12 10) 95.0 0 0)))
(study s (shape part) (elastic (E 200000MPa) (nu 0.3) (yield 1000MPa)) (fix base (- x 0.5))
  (load push (force -103.8N 0 0) (region (- 98.5 x))) (res 0.5))"#,
        ),
        (
            "boss_x",
            0.4998,
            r#"(def part (min (move (box 70 1.5 1.5) 35.0 0 0) (move (box 6 14 14) 35.0 0 0)))
(study s (shape part) (elastic (E 200000MPa) (nu 0.3) (yield 1000MPa)) (fix base (- x 0.5))
  (load push (force -94.3N 0 0) (region (- 69.5 x))) (res 0.5))"#,
        ),
        (
            "chain2s_x15",
            0.6669,
            r#"(def part (min (min (move (box 30 1.5 1.5) 15.0 0 0) (move (box 10 10 10) 35.0 0 0)) (move (box 30 1.5 1.5) 55.0 0 0)))
(study s (shape part) (elastic (E 200000MPa) (nu 0.3) (yield 1000MPa)) (fix base (- x 0.5))
  (load push (force -75.2N 0 0) (region (- 69.5 x))) (res 0.5))"#,
        ),
    ];
    for (name, factor, src) in cases {
        let res: f64 = src.split("(res ").nth(1).and_then(|r| r.split(')').next()).and_then(|r| r.parse().ok()).expect("a res");
        let s = solve(src, "s", res);
        let b = s.report.buckle.as_ref().unwrap_or_else(|| panic!("{name}: no buckling analysis: {:?}", s.report.warnings));
        assert!(b.failure.is_none() && b.low < 1.0 && (b.factor / factor - 1.0).abs() < 0.1, "{name}: {b:?}");
    }
}

#[test]
#[cfg_attr(not(feature = "slow"), ignore = "slow: ./cpu-test.sh --slow")]
fn a_box_beams_flange_and_a_strip_column_have_their_buckling_loads_found() {
    // Flange plate buckling: 4 pi^2 E / (12 (1 - nu^2)) (t/b)^2 = 32.9 MPa at E = 2100 MPa.
    let beam = |f: f64| {
        format!(
            "(body beam (shape (subtract (move (box 120 20 20) 60 0 0) (move (box 114 17.6 17.6) 60 0 0))) (attr material \"petg\"))
(study bend (shape (shape-of beam)) (elastic (material petg)) (fix root (- x 1)) (load end (force 0 0 {}N) (region (- 117 x))))",
            -f
        )
    };
    let factor = |s: &sim::Solution| s.report.buckle.as_ref().and_then(|b| b.answer()).map(|a| a.1);
    let (heavy, light) = (factor(&solve(&beam(150.0), "bend", 0.6)), factor(&solve(&beam(30.0), "bend", 0.6)));
    let stiffness_ratio = ink::materials::lookup("petg").unwrap()["E"].as_f64().unwrap() / 2100.0;
    assert!(
        heavy.zip(light).is_some_and(|(h, l)| h > 1.0 && h / stiffness_ratio > 1.5 && h / stiffness_ratio < 2.5 && (l / h / 5.0 - 1.0).abs() < 0.02),
        "{heavy:?} {light:?} (E/reference E: {stiffness_ratio})"
    );
    let strip = "(body s (shape (move (box 100 10 1) 50 0 0)) (attr material \"steel\"))
(study push (shape (shape-of s)) (elastic (material steel)) (fix root (- x 0.5)) (load end (force -2000N 0 0) (region (- 99 x))))";
    let s = solve(strip, "push", 0.25);
    assert!(factor(&s).is_some_and(|f| (f / 0.0206 - 1.0).abs() < 0.1) && s.report.warnings.iter().any(|w| w.starts_with("buckles")), "{:?}", s.report.warnings);
}

#[test]
fn every_solve_is_the_same_at_any_thread_count() {
    type Run = Box<dyn Fn() -> String + Send + Sync>;
    let mut cases: Vec<(&str, Vec<usize>, usize, Run)> = Vec::new();
    for (name, src, study, res) in [
        ("a prescribed move in a sliver", SLIVER_END, "s", 0.5),
        (
            "an elastic mechanism",
            "(body l (shape (subtract (move (box 22 4 2) 9 0 0) (cylinder-z 1 6))))
(study s (shape (shape-of l)) (elastic (E 70000MPa) (nu 0.3))
  (fix pin (- (len2 x y) 1.8) (pivot (at 0 0 0) (axis 0 0 1)))
  (load pull (force 10N 0 0) (region (- 18 x))))",
            "s",
            0.5,
        ),
        (
            "a modal solve",
            "(body b (shape (box 20 4 3)))
(study vib (shape (shape-of b)) (elastic (E 200000MPa) (nu 0.3) (density 7850kg/m3))
  (fix wall (+ x 9.5)) (modes 2))",
            "vib",
            0.4,
        ),
        (
            "transient heat",
            "(body b (shape (box 20 4 3)))
(study warm (shape (shape-of b)) (heat (k 20W/m/K) (density 1000kg/m3) (capacity 1000J/kg/K))
  (temperature hot (+ x 9.5) 100degC)
  (transient (duration 10s) (steps 5) (initial 20degC)))",
            "warm",
            0.25,
        ),
    ] {
        cases.push((
            name,
            vec![2, 4],
            1,
            Box::new(move || {
                let (mut d, ctx) = doc_ctx(src);
                let (setup, _, _) = ink::sim::study_setup(&mut d, &ctx, study, Some(res), 1e-9).unwrap();
                let mut s = ink::sim::solve(&setup, &ctx).unwrap();
                assert!(s.report.converged && s.report.failure.is_none(), "{:?}", s.report);
                s.report.setup_ms = 0.0;
                s.report.solve_ms = 0.0;
                if let Some(b) = &mut s.report.buckle {
                    b.ms = 0.0;
                }
                serde_json::to_string(&s).unwrap()
            }),
        ));
    }

    std::thread::scope(|scope| {
        let runs: Vec<_> = cases
            .iter()
            .map(|(name, threads, times, run)| {
                (
                    name,
                    scope.spawn(move || {
                        let at = |n| rayon::ThreadPoolBuilder::new().num_threads(n).build().unwrap().install(run);
                        let one = at(1);
                        for &n in threads {
                            for _ in 0..*times {
                                assert!(at(n) == one, "{name}: the answer differs with {n} threads");
                            }
                        }
                    }),
                )
            })
            .collect();
        let failed: Vec<_> = runs.into_iter().filter_map(|(name, r)| r.join().is_err().then_some(*name)).collect();
        assert!(failed.is_empty(), "differs with the thread count: {failed:?}");
    });
}

#[test]
#[cfg_attr(not(feature = "slow"), ignore = "slow: ./cpu-test.sh --slow")]
fn numerical_claims_cover_only_the_scope_their_methods_evaluate() {
    use ink::claims::{ClaimOptions, Status, run_asserts};
    use ink::view::ModelView;
    let src = "(def h (- 2 (/ t 1s))) (def plate (box 4 4 h))
        (body p (shape plate))
        (study bend (shape plate) (elastic (E 1000MPa) (nu 0))
          (fix wall (+ x 1.5)) (load tip (force 0 0 -1N) (region (- 1.5 x))) (res 1))
        (require metric (max-displacement bend < 1))
        (require thick (min-thickness plate > 1.5))
        (require fixed (min-thickness (box 4 4 2) > 1.5))";
    let d = doc(src);
    let ctx = d.ctx(&[], 0.0).unwrap();
    let mut v = ModelView::new(d, ctx);
    let opts = ClaimOptions { res: Some(0.5), ..Default::default() };
    let r = run_asserts(&mut v, None, false, opts).unwrap();
    assert!(!r.asserts.is_empty() && r.asserts.iter().all(|a| a.check.status == ink::claims::Status::Holds), "{r:?}");
    v.set_motion(Some((0.0, 1.0))).unwrap();
    let r = run_asserts(&mut v, None, false, opts).unwrap();
    let a = &r.asserts;
    assert!(a[0].check.status == Status::Unknown && a[0].check.motion.as_ref().is_some_and(|m| m.between.is_some() || !m.motion.undecided.is_empty()), "{:?}", a[0]);
    assert!(a[1].check.status == Status::Fails && a[1].check.accuracy.is_none(), "{:?}", a[1]);
    assert!(a[2].check.status == Status::Holds && a[2].check.accuracy.is_none(), "{:?}", a[2]);
    assert!(r.asserts.iter().all(|a| a.check.motion.as_ref().is_none_or(|m| !m.bound)));
    v.set_motion(None).unwrap();
    let ctx = v.doc.ctx(&[], 1.0).unwrap();
    let mut v = ModelView::new(v.doc, ctx);
    let r = run_asserts(&mut v, None, false, opts).unwrap();
    assert!(r.asserts[1].check.status == Status::Fails && r.asserts[1].check.accuracy.is_none(), "{:?}", r.asserts[1]);
}

#[test]
#[cfg_attr(not(feature = "slow"), ignore = "slow: ./cpu-test.sh --slow")]
fn an_extension_run_is_kept_by_the_scope_its_inputs_had() {
    use ink::view::ModelView;
    let study = |t: f64| {
        let d = doc("(def plate (box 4 4 (- 2 (/ t 1s))))
            (study bend (shape plate) (elastic (E 1000MPa) (nu 0))
              (fix wall (+ x 1.5)) (load tip (force 0 0 -1N) (region (- 1.5 x))) (res .5))
            (require stiff (max-displacement bend < .02))");
        let ctx = d.ctx(&[], t).unwrap();
        ModelView::new(d, ctx)
    };
    let sag = |v: &mut ModelView| v.outcome(None, "bend", Default::default()).unwrap().metric("max-displacement").unwrap().value.unwrap();
    let (zero, one) = (sag(&mut study(0.0)), sag(&mut study(1.0)));
    let mut v = study(0.0);
    assert_eq!(sag(&mut v), zero);
    v.set_moment(1.0).unwrap();
    assert_eq!(sag(&mut v), one);
    let mut v = study(0.0);
    v.ctx.t_span = Some((0.0, 1.0));
    let at = ink::eval::Ctx { t: 1.0, t_span: None, ..v.ctx.clone() };
    assert_eq!(v.at_point(at, |v| sag(v)), one);
    v.ctx.t_span = None;
    assert_eq!(sag(&mut v), zero);
    let mut v = study(0.0);
    v.set_motion(Some((0.0, 1.0))).unwrap();
    let over = ink::claims::run_asserts(&mut v, None, false, Default::default()).unwrap();
    let last = ink::claims::run_asserts(&mut study(0.875), None, false, Default::default()).unwrap();
    assert!(zero < 0.02 && one > 0.02 && over.asserts[0].check.status == last.asserts[0].check.status, "{zero} {one} {:?}", over.asserts[0].check);
}

#[test]
fn an_empty_clause_is_an_error_at_it() {
    let src = "(study s ())";
    let e = ink::load_str(&format!("(import \"std\")\n{src}"), "t", Path::new(ROOT)).err().unwrap_or_else(|| panic!("{src} loaded"));
    assert_eq!(e.line, 2, "{src}: {e:?}");
}

const CTX: Ctx = Ctx::new(0.0, Vec::new());

fn field(src: &str, name: &str) -> (ink::lang::Doc, ink::tape::Tape) {
    let d = doc(src);
    let ink::lang::Value::Field(f, _) = d.def(name).unwrap_or_else(|| panic!("no def {name}")).clone() else { panic!("{name} is not a field") };
    let t = ink::tape::Tape::new(&d.g, f);
    (d, t)
}

#[test]
fn study_results_are_fields() {
    let src = "(body bar (shape (box 100 10 10)))
(study pull (shape (shape-of bar)) (elastic (E 1000MPa) (nu 0))
  (fix wall (+ x 49.5)) (load pull (force 1000N 0 0) (region (- 49 x))) (res 1))
(def vm (study-field pull von-mises))
(def u (study-field pull displacement))
(def thick (- (+ (abs y) 0) (* 0.1 vm)))";
    let (d, vm) = field(src, "vm");
    let mut v = vec![0.0; 2];
    eval_points(&vm, &CTX, &[[0.0, 0.0, 0.0], [20.0, 2.0, -3.0]], &mut v);
    assert!(v.iter().all(|s| (s - 10.0).abs() < 0.2), "stress {v:?}");
    let Value::Field(u, _) = d.def("u").unwrap().clone() else { panic!() };
    let u = Tape::new(&d.g, u);
    eval_points(&u, &CTX, &[[0.0, 0.0, 0.0], [40.0, 0.0, 0.0]], &mut v);
    assert!((v[0] - 0.4975).abs() < 0.015 && (v[1] - 0.8975).abs() < 0.015, "u {v:?}");
    let Value::Field(t, _) = d.def("thick").unwrap().clone() else { panic!() };
    let t = Tape::new(&d.g, t);
    let r = ink::eval::eval_interval(&t, &CTX, [ink::interval::I::new(-10.0, 10.0), ink::interval::I::new(1.0, 2.0), ink::interval::I::new(-1.0, 1.0)], None);
    let pts: Vec<[f64; 3]> = (0..1000).map(|i| [-10.0 + 0.02 * i as f64, 1.0 + (i % 7) as f64 / 6.0, -1.0 + (i % 11) as f64 / 5.0]).collect();
    let mut s = vec![0.0; pts.len()];
    eval_points(&t, &CTX, &pts, &mut s);
    assert!(s.iter().all(|v| r.lo <= *v && *v <= r.hi), "{r:?} does not enclose samples");
}

#[test]
fn extension_forms_go_to_their_packages() {
    use ink::sim::Study;
    let src = "(param w 10)
(body bar (shape (box 100 w 10)))
(study pull (shape (shape-of bar)) (elastic (E 1000MPa) (nu 0))
  (fix wall (+ x 49.5)) (load pull (force 1000N 0 0) (region (- 49 x))))";
    let d = doc(src);
    let kept: Vec<(&str, &str)> = d.ext.iter().map(|e| (e.package, e.head)).collect();
    assert_eq!(kept, [("sim", "study")]);
    assert_eq!(d.forms::<Study>().count(), 1);
    assert!(d.form::<Study>("pull").is_some() && d.form::<Study>("bar").is_none());
    let e = ink::load_str("(stduy x)", "test", Path::new(ROOT)).err().unwrap();
    assert!(e.hint.as_deref().is_some_and(|h| h.contains("'study'")), "{e:?}");
    let e = ink::load_str(&format!("(import \"std\")\n{src}\n(def temp (study-field pull temperature))"), "test", Path::new(ROOT)).err().unwrap();
    assert!(words(&e.message).contains(&"temperature") && words(&e.message).contains(&"pull") && e.hint.as_deref().is_some_and(|h| h.contains("von-mises")), "{e:?}");
    let bad = "(def b 1) (study s (shape (shape-of bar)) (res -1) (elastic (E 1000MPa) (nu 0)) (fix wall (+ x 49.5)))";
    let e = ink::load_str(&format!("(import \"std\")\n{src}\n{bad}"), "test", Path::new(ROOT)).err().unwrap();
    assert!(["res", "-1"].iter().all(|w| words(&e.message).contains(w)), "{bad}: {e:?}");
    static CORE: ink::lang::Registry = ink::lang::Registry::new(&[]);
    let e = Doc::load_str_in(&CORE, &format!("(import \"std\")\n{src}"), "test", Path::new(ROOT), &[]).err().unwrap();
    assert!(words(&e.message).contains(&"study"), "{e:?}");
}

#[test]
fn a_study_metric_it_does_not_give_or_of_no_study_is_an_error() {
    let bar = "(import \"std\")\n(body bar (shape (box 100 10 10)))
(study pull (shape (shape-of bar)) (elastic (E 1000MPa) (nu 0)) (fix wall (+ x 49.5)) (load pull (force 1000N 0 0) (region (- 49 x))))";
    let e = ink::load_str(&format!("{bar}\n(require f (min-frequency pull > 5Hz))"), "test", Path::new(ROOT)).err().unwrap();
    assert!(e.message.contains("study 'pull' does not give 'min-frequency'"), "{e:?}");
    assert!(e.hint.as_deref().is_some_and(|h| h.contains("(modes n)") && h.contains("max-stress")), "{e:?}");
    let e = ink::load_str(&format!("{bar}\n(require stiff (compliance push < 1))"), "test", Path::new(ROOT)).err().unwrap();
    assert!(words(&e.message).contains(&"push"), "{e:?}");
}

fn buckling_factor(src: &str, study: &str) -> f64 {
    let c = checks(&format!("{src}\n(require b (min-buckling-factor {study} > 1e6))")).remove(0).1;
    measured(&c).unwrap_or_else(|e| panic!("no factor: {e}: {c:?}"))
}

fn column(ends: &str, force: f64) -> String {
    format!(
        "(body c (shape (move (box 100 4 4) 50 0 0)))
(study push (shape (shape-of c)) (elastic (E 200000MPa) (nu 0.3))
  {ends} (load end (force {}N 0 0) (region (- 99 x))) (res 1))",
        -force
    )
}

const EULER: f64 = std::f64::consts::PI * std::f64::consts::PI * 200000.0 * 256.0 / 12.0;

#[test]
fn a_pinned_column_buckles_at_eulers_load() {
    let src = column("(fix base (- x 0.01) (pivot (at 0 0 0) (axis 0 1 0))) (fix top (- 99.99 x) (slide 1 0 0) (pivot (at 100 0 0) (axis 0 1 0)))", 1000.0);
    let f = buckling_factor(&src, "push");
    let want = EULER / 100f64.powi(2) / 1000.0;
    eprintln!("pinned-pinned: {f} against {want}");
    assert!((f / want - 1.0).abs() < 0.05, "{f} against {want}");
    let (_, c) = &checks(&format!("{src}\n(require margin (min-buckling-factor push > 3))"))[0];
    assert_eq!(c.status, ink::claims::Status::Holds, "{c:?}");
    let (d, ctx) = doc_ctx(&format!("{src}\n(def bow (study-field push displacement-z (mode 1)))"));
    let ink::lang::Value::Field(bow, _) = d.def("bow").unwrap().clone() else { panic!() };
    let t = ink::tape::Tape::new(&d.g, bow);
    let what = t.grids.first().and_then(|g| g.source()).map(|s| s.what.clone()).unwrap_or_default();
    let factor: f64 = what.split("factor ").nth(1).and_then(|r| r.split(',').next()).and_then(|v| v.trim().parse().ok()).unwrap_or(f64::NAN);
    assert!(what.contains("buckling mode 1: factor") && (factor / want - 1.0).abs() < 0.02 && what.ends_with("1 mm peak"), "{what}");
    let at = |x: f64| ink::eval::eval_point(&t, &ctx, [x, 0.0, 0.0]);
    let mid = at(50.0);
    assert!((mid.abs() - 1.0).abs() < 0.05 && (at(20.0) / mid - (0.2 * std::f64::consts::PI).sin()).abs() < 0.05, "{mid}, {}", at(20.0));
    let e = format!("{:?}", load(&format!("{src}\n(def m2 (study-field push displacement-z (mode 2)))")).err().expect("no mode 2"));
    assert!(e.contains("first buckling mode only"), "{e}");
}

#[test]
#[cfg_attr(not(feature = "slow"), ignore = "slow: ./cpu-test.sh --slow")]
fn a_column_with_split_cells_buckles_as_its_plain_twin() {
    let plain = column("(fix base (- x 0.01) (pivot (at 0 0 0) (axis 0 1 0))) (fix top (- 99.99 x) (slide 1 0 0) (pivot (at 100 0 0) (axis 0 1 0)))", 1000.0);
    let slit = plain.replace("(shape (move (box 100 4 4) 50 0 0))", "(shape (subtract (move (box 100 4 4) 50 0 0) (move (box 10 0.4 4) 7 0.12 1.016)))");
    assert!(solve(&slit, "push", 1.0).report.cells_refined > 0);
    let (f, f0) = (buckling_factor(&slit, "push"), buckling_factor(&plain, "push"));
    assert!(f <= 1.002 * f0 && f > 0.97 * f0, "slit {f}, plain {f0}");
}

#[test]
fn a_cantilevered_column_buckles_at_eulers_load() {
    let src = column("(fix base (- x 0.01))", 300.0);
    let f = buckling_factor(&src, "push");
    let want = EULER / 200f64.powi(2) / 300.0;
    eprintln!("fixed-free: {f} against {want}");
    assert!((f / want - 1.0).abs() < 0.05, "{f} against {want}");
}

#[test]
fn a_column_built_in_at_both_ends_buckles_at_eulers_load() {
    let src = column("(fix base (- x 0.01)) (fix top (- 99.99 x) (slide 1 0 0))", 3000.0);
    let f = buckling_factor(&src, "push");
    let want = EULER / 50f64.powi(2) / 3000.0;
    eprintln!("fixed-fixed: {f} against {want}");
    assert!((f / want - 1.0).abs() < 0.05, "{f} against {want}");
}

#[test]
#[cfg_attr(not(feature = "slow"), ignore = "slow: ./cpu-test.sh --slow")]
fn a_plate_pressed_in_its_plane_buckles_at_its_critical_stress() {
    let free = "(body p (shape (move (box 40 40 1) 20 20 0.5)))
(study press (shape (shape-of p)) (elastic (E 200000MPa) (nu 0.3))
  (fix left-edge (face p (normal -1 0 0)) (dofs z)) (fix right-edge (face p (normal 1 0 0)) (dofs z))
  (fix near-edge (face p (normal 0 -1 0)) (dofs z)) (fix far-edge (face p (normal 0 1 0)) (dofs z))
  (load left (pressure 200MPa) (region (- x 0.01))) (load right (pressure 200MPa) (region (- 39.99 x))) (res 0.5))";
    let c = checks(&format!("{free}\n(require b (min-buckling-factor press > 1))")).remove(0).1;
    assert_eq!(c.status, ink::claims::Status::Unknown, "{c:?}");
    assert!(measured(&c).unwrap_err().contains("free rigid rotation"), "{c:?}");
    let guided = free.replace("(load left", "(fix guide-x (- (abs (- x 20)) 0.5) (dofs x) (support)) (fix guide-y (- (abs (- y 20)) 0.5) (dofs y) (support)) (load left");
    let f = buckling_factor(&guided, "press");
    let d = 200000.0 / (12.0 * (1.0 - 0.09));
    let want = 4.0 * std::f64::consts::PI.powi(2) * d / 1600.0 / 200.0;
    eprintln!("plate: {f} against {want}");
    assert!((f / want - 1.0).abs() < 0.05, "{f} against {want}");
}

#[test]
#[cfg_attr(not(feature = "slow"), ignore = "slow: ./cpu-test.sh --slow")]
fn a_thin_tube_pressed_along_its_axis_buckles_near_the_classical_stress() {
    let area = 2.0 * std::f64::consts::PI * 20.0;
    let src = format!(
        "(body t (shape (move (subtract (cylinder-z 20.5 60) (cylinder-z 19.5 61)) 0 0 30)))
(study push (shape (shape-of t)) (elastic (E 200000MPa) (nu 0.3))
  (fix base (- z 0.01)) (fix top (- 59.99 z) (slide 0 0 1) (rigid)) (load end (force 0 0 {}N) (region (- 59 z))) (res 0.5))",
        -2000.0 * area
    );
    let f = buckling_factor(&src, "push");
    let want = 200000.0 / (20.0 * (3.0 * (1.0 - 0.09f64)).sqrt()) / 2000.0;
    eprintln!("tube: {f} against {want}");
    assert!((f / want - 1.0).abs() < 0.07, "{f} against {want}");
}

#[test]
#[cfg_attr(not(feature = "slow"), ignore = "slow: ./cpu-test.sh --slow")]
fn a_buckling_margin_holds_only_where_its_factor_is_resolved() {
    let src = column("(fix base (- x 0.01))", 0.03).replace("(res 1)", "(res 0.25)");
    let (_, c) = &checks(&format!("{src}\n(require b (min-buckling-factor push > 36000))"))[0];
    assert_eq!(c.status, ink::claims::Status::Fails, "{c:?}");
    assert!(measured(c).is_ok_and(|f| (f / 35500.0 - 1.0).abs() < 0.02), "{c:?}");
}

#[test]
#[cfg_attr(not(feature = "slow"), ignore = "slow: ./cpu-test.sh --slow")]
fn a_bar_in_tension_has_its_buckling_factor_bounded_by_what_was_checked() {
    let src = "(body bar (shape (box 100 10 10)))
(study pull (shape (shape-of bar)) (elastic (E 200000MPa) (nu 0.3) (yield 250MPa))
  (fix wall (+ x 49.5)) (load pull (force 10000N 0 0) (region (- 49 x))) (res 1))
(require margin (min-buckling-factor pull > 3))
(require huge (min-buckling-factor pull > 1e6))
(require small (min-buckling-factor pull < 10))
(require strong (min-safety-factor pull > 1.5))
(require weak (min-safety-factor pull > 3))";
    use ink::claims::Status::{Fails, Holds, Unknown};
    let c = checks(src);
    for ((name, c), want) in c.iter().zip([Holds, Unknown, Fails, Holds, Fails]) {
        assert_eq!(c.status, want, "{name}: {c:?}");
    }
    assert!(undecided(&c[1].1).contains("eigensolve search"), "{:?}", c[1].1);
    for (name, c) in &c[..3] {
        assert!(measured(c).is_ok_and(|v| v == f64::INFINITY), "{name}: {c:?}");
        let j = ink::lang::answer::check_json(c, &[]);
        assert!(j["value"].as_str().is_some_and(|v| v.starts_with("at least ")), "{name}: {j}");
        assert!(j["band"]["low"].as_f64() == Some(100.0), "{name}: {j}");
        assert!(j.get("at").is_none_or(|a| a.is_null()), "{name}: {j}");
    }
    assert!(measured(&c[3].1).is_ok_and(|v| (2.0..3.0).contains(&v)), "{:?}", c[3].1);
    let (mut d, ctx) = doc_ctx(src);
    let (setup, _, _) = ink::sim::study_setup(&mut d, &ctx, "pull", None, 1e-9).unwrap();
    let r = ink::sim::solve(&setup, &ctx).unwrap().report;
    assert!(r.buckle.as_ref().is_some_and(|b| b.factor == f64::INFINITY && b.low == 100.0), "{:?}", r.buckle);
    assert!(r.warnings.iter().all(|w| !w.contains("buckl")), "{:?}", r.warnings);
}

fn soft_pull(clamp: f64, nu: f64) -> String {
    format!(
        "(def bar (box 12 4 4))
(study pull (shape bar) (elastic (E 1MPa) (nu {nu})) (fix wall (+ x {clamp}))
  (load tip (pressure -0.625MPa) (region (face bar (normal 1 0 0)))) (res 1))
(require short (max-displacement pull < 0.000001))
(require stable (min-buckling-factor pull > 1e6))"
    )
}

#[test]
fn a_part_with_no_compressed_cell_has_no_buckle_and_needs_no_search() {
    let src = soft_pull(5.5, 0.0);
    for res in [0.5, 1.0, 2.0] {
        let b = solve(&src, "pull", res).report.buckle.expect("a buckling analysis");
        assert!(b.failure.is_none() && b.iterations == 0 && b.factor == f64::INFINITY && b.low > 1e6, "{res}: {b:?}");
    }
    let b = solve(&soft_pull(5.0, 0.0), "pull", 0.5).report.buckle.expect("a buckling analysis");
    assert!(b.failure.is_none() && b.iterations == 0 && b.factor == f64::INFINITY && b.low > 1e6, "thick clamp: {b:?}");
    use ink::claims::Status::Holds;
    let c = checks(&src);
    assert_eq!(c[0].1.status, ink::claims::Status::Fails, "{:?}", c[0].1);
    assert!(measured(&c[0].1).is_ok_and(|v| (v - 7.1875).abs() < 0.01), "{:?}", c[0].1);
    assert_eq!(c[1].1.status, Holds, "{:?}", c[1].1);
}

#[test]
fn a_small_compressed_region_leaves_a_short_search_unresolved() {
    let src = soft_pull(5.0, 0.3);
    let b = solve(&src, "pull", 0.5).report.buckle.expect("a buckling analysis");
    assert!(b.iterations > 0 && b.answer().is_none() && b.failure.as_deref().is_some_and(|f| f.contains("did not resolve")), "{b:?}");
    let c = checks(&src);
    for (name, c) in &c {
        assert_eq!(c.status, ink::claims::Status::Unknown, "{name}: {c:?}");
    }
}

#[test]
#[cfg_attr(not(feature = "slow"), ignore = "slow: ./cpu-test.sh --slow")]
fn a_weak_strip_of_yield_is_read_or_left_undecided_wherever_it_lies() {
    let strip = |x: f64, w: f64, claim: &str| {
        format!(
            "(def part (box 40 10 10))\n\
             (study s (shape part) (elastic (E 200000MPa) (nu 0.3) (yield (* 1MPa (select (max (- {x} x) (- x {})) 10 250))))\n\
             (fix root (+ x 19)) (load pull (force 1000N 0 0) (region (- 19 x))) (res 2))\n{claim}",
            x + w
        )
    };
    let bar = |x: f64, claim: &str| strip(x, 0.2, claim);
    for (x, w) in [(1.17, 0.05), (1.1, 0.02)] {
        let (name, c) = &checks(&strip(x, w, "(require safe (min-safety-factor s > 2))"))[0];
        assert!(c.status == ink::claims::Status::Unknown && format!("{c:?}").contains("yield-between-reads"), "strip {w} at {x}: {name}: {c:?}");
    }
    for x in [0.3, 0.7, 1.1, 1.45] {
        let (name, c) = &checks(&bar(x, "(require safe (min-safety-factor s > 2))"))[0];
        assert_ne!(c.status, ink::claims::Status::Holds, "strip at {x}: {name}: {c:?}");
        if c.status == ink::claims::Status::Unknown {
            assert!(format!("{c:?}").contains("yield-between-reads"), "strip at {x}: {c:?}");
        } else {
            assert!(measured(c).is_ok_and(|v| (0.9..1.1).contains(&v)), "strip at {x}: {c:?}");
        }
        let (name, c) = &checks(&bar(x, "(require safe (min-safety-factor s > 0.5))"))[0];
        assert_ne!(c.status, ink::claims::Status::Fails, "strip at {x}: {name}: {c:?}");
    }
    let (name, c) = &checks(&bar(0.3, "(require safe (min-safety-factor s > 2))").replace("(select (max (- 0.3 x) (- x 0.5)) 10 250)", "250"))[0];
    assert_eq!(c.status, ink::claims::Status::Holds, "{name}: {c:?}");
}

fn excluded_value(c: &ink::claims::Check, key: &str) -> Option<f64> {
    metric_evidence(c).0.excluded.iter().find(|e| e.key == key).map(|e| e.value)
}

#[test]
#[cfg_attr(not(feature = "slow"), ignore = "slow: ./cpu-test.sh --slow")]
fn a_weak_strip_in_bending_or_by_a_fix_is_bounded_by_the_stress_over_its_cell() {
    let beam = |weak: f64, x0: &str, z0: f64, loads: &str| {
        format!(
            "(def part (move (box 100 10 10) 0 0 {z0}))\n\
             (study s (shape part) (elastic (E 200000MPa) (nu 0.3) (yield (* 1MPa (select (max (- -39.95 x) {x0} (- (abs y) 3.95) (- 0.9 z) (- z 0.95)) {weak} 1000))))\n\
             (fix root (+ x 49)) {loads} (res 1))\n(require safe (min-safety-factor s > 1.5))\n(require unsafe (min-safety-factor s < 1.5))"
        )
    };
    let couple = beam(4.0, "(- x 39.95)", 0.5, "(load top (force 1000N 0 0) (region (max (- 49 x) (- 4.5 z)))) (load bottom (force -1000N 0 0) (region (max (- 49 x) (+ z 3.5))))");
    let tip = beam(10.0, "-1", 0.0, "(load tip (force 0 0 -100N) (region (- 49 x)))");
    let margin = "(def part (box 40 10 10))\n\
         (study s (shape part) (elastic (E 200000MPa) (nu 0.3) (yield (* 1MPa (select (max (- -17.9 x) (- x -17.88)) 10 250))))\n\
         (fix root (+ x 19)) (load pull (force 1000N 0 0) (region (- 19 x))) (res 1))\n\
         (require safe (min-safety-factor s > 2))\n(require unsafe (min-safety-factor s < 2))"
        .to_string();
    for (case, src, truth, key) in [("couple", couple, 0.82, "yield-between-reads"), ("tip", tip, 0.975, "yield-between-reads"), ("margin", margin, 1.0, "support-margin")] {
        for (name, c) in checks(&src) {
            let want = if name == "safe" { ink::claims::Status::Holds } else { ink::claims::Status::Fails };
            assert_ne!(c.status, want, "{case}: {name}: {c:?}");
            let b = excluded_value(&c, key).unwrap_or_else(|| measured(&c).unwrap());
            assert!(b > 0.0 && b <= truth * 1.02, "{case}: {name}: bound {b} against {truth}: {c:?}");
        }
    }
}

#[test]
#[cfg_attr(not(feature = "slow"), ignore = "slow: ./cpu-test.sh --slow")]
fn a_yield_gradients_bound_closes_on_its_factor_as_the_cells_shrink() {
    let src = "(def part (box 40 10 10))
(study s (shape part) (elastic (E 200000MPa) (nu 0.3) (yield (* 1MPa (- 250 (* 2 x))))) (fix root (+ x 19)) (load pull (force 1000N 0 0) (region (- 19 x))))";
    let yield_at = |p: &[[f64; 3]]| p.iter().map(|p| 250.0 - 2.0 * p[0]).collect::<Vec<_>>();
    let mixed = |b: &[([f64; 3], [f64; 3])]| b.iter().map(|b| Some(sim::MixedCell { least: 250.0 - 2.0 * b.1[0], stiffest: 200000.0 / 1.3 })).collect::<Vec<_>>();
    let bounds: Vec<f64> = [2.0, 1.0, 0.5]
        .into_iter()
        .map(|res| {
            let s = solve(src, "s", res);
            assert!(s.max_cell_ratio(&yield_at, &mixed).is_err(), "res {res}: a value from cells not of one material");
            1.0 / s.ratio_between_reads(false, &mixed).unwrap().value
        })
        .collect();
    assert!(bounds.iter().all(|b| (b / 21.0 - 1.0).abs() < 0.05) && (bounds[2] - bounds[1]).abs() <= (bounds[1] - bounds[0]).abs() + 1e-9, "{bounds:?}");
    let claims = format!(
        "{}\n(require away (min-safety-factor s > 19 (excluding support-margin)))\n(require high (min-safety-factor s > 22 (excluding support-margin)))",
        src.replace("(region (- 19 x))))", "(region (- 19 x))) (res 0.5))")
    );
    for (name, c) in checks(&claims) {
        let want = if name == "away" { ink::claims::Status::Holds } else { ink::claims::Status::Unknown };
        assert_eq!(c.status, want, "{name}: {c:?}");
    }
}

#[test]
fn a_soft_weak_skin_is_not_read_with_its_cells_stiffness() {
    let src = "(def part (box 100 10 10))
(def skin (max (- 4.9 y) (- y 5.5) (- 4 z) (- z 4.8) (- (abs x) 40)))
(study s (shape part) (elastic (E (* 1MPa (select skin 200 200000))) (nu 0.3) (yield (* 1MPa (select skin 25 250)))) (fix root (+ x 49))
 (load top (force 1000N 0 0) (region (max (- 49 x) (- 4 z)))) (load bottom (force -1000N 0 0) (region (max (- 49 x) (+ z 4)))) (res 1))
(require safe (min-safety-factor s > 1))
(require unsafe (min-safety-factor s < 1))";
    for (name, c) in checks(src) {
        let wrong = if name == "safe" { ink::claims::Status::Fails } else { ink::claims::Status::Holds };
        assert_ne!(c.status, wrong, "{name}: {c:?}");
    }
}

#[test]
#[cfg_attr(not(feature = "slow"), ignore = "slow: ./cpu-test.sh --slow")]
fn a_cells_yield_bound_counts_where_it_varies_with_its_grid_error_and_never_unmakes_a_fail() {
    let pull = |yield_: &str, claims: &str| {
        format!(
            "(def part (box 40 10 10))\n(study s (shape part) (elastic (E 200000MPa) (nu 0.3) (yield (* 1MPa {yield_})))\n\
             (fix root (+ x 19)) (load pull (force 1000N 0 0) (region (- 19 x))) (res 1))\n{claims}"
        )
    };
    let block = pull("(select (max (- 5 x) (- x 10)) 10 (- 250 (* 2 x)))", "(require safe (min-safety-factor s > 2))\n(require unsafe (min-safety-factor s < 2))");
    for (name, c) in checks(&block) {
        let want = if name == "safe" { ink::claims::Status::Fails } else { ink::claims::Status::Holds };
        assert_eq!(c.status, want, "{name}: {c:?}");
    }
    let core = "(def part (move (box 100 10 10) 0 0 0.5))
(study s (shape part) (elastic (E 200000MPa) (nu 0.3) (yield (* 1MPa (select (max (- -39.95 x) (- x 39.95) (- (abs y) 3.95) (- 0.05 z) (- z 0.95)) 4 1000))))
 (fix root (+ x 49)) (load top (force 1000N 0 0) (region (max (- 49 x) (- 4.5 z)))) (load bottom (force -1000N 0 0) (region (max (- 49 x) (+ z 3.5)))) (res 1))
(require safe (min-safety-factor s > 1.5))";
    let hole = "(def part (max (box 40 20 4) (- 3 (sqrt (+ (* x x) (* y y))))))
(study s (shape part) (elastic (E 200000MPa) (nu 0.3) (yield (* 1MPa (select (max (- 0.10 x) (- x 0.12)) 60 250)))) (fix root (+ x 19)) (load pull (force 1000N 0 0) (region (- 19 x))) (res 1))
(require safe (min-safety-factor s > 1.5))";
    for (case, src) in [("core", core), ("hole", hole)] {
        let (name, c) = &checks(src)[0];
        assert_ne!(c.status, ink::claims::Status::Holds, "{case}: {name}: {c:?}");
    }
}

#[test]
#[cfg_attr(not(feature = "slow"), ignore = "slow: ./cpu-test.sh --slow")]
fn a_yield_whose_bound_reaches_zero_leaves_its_cells_unknown_not_unread() {
    let bar = |yield_: &str, claims: &str| {
        format!(
            "(def part (box 40 10 10))\n(def sx (max 0 (- 1 (/ (abs (- x 0.5)) 4))))\n(def blend (- (* 3 sx sx) (* 2 sx sx sx)))\n\
             (study s (shape part) (elastic (E 200000MPa) (nu 0.3) (yield (* 1MPa {yield_}))) (fix root (+ x 19)) (load pull (force 1000N 0 0) (region (- 19 x))) (res 1))\n{claims}"
        )
    };
    let dip = "(- 250 (* 240 blend))";
    for (src, safe, unsafe_) in [
        (bar(&format!("(select (- 10 x) 50 {dip})"), "(require safe (min-safety-factor s > 3))"), "safe", "(require unsafe (min-safety-factor s < 3))"),
        (bar(dip, "(require safe (min-safety-factor s > 2))"), "safe", "(require unsafe (min-safety-factor s < 2))"),
    ] {
        let src = format!("{src}\n{unsafe_}");
        for (name, c) in checks(&src) {
            let wrong = if name == safe { ink::claims::Status::Holds } else { ink::claims::Status::Fails };
            assert_ne!(c.status, wrong, "{name}: {c:?}");
        }
    }
}

fn slit_bar(x: f64, t: f64, dz: f64, r: Option<f64>, res: f64, claim: &str) -> String {
    let cut = match r {
        None => format!("(move (box 0.4 8 {}) {x} 0 {})", 4.0 - t, t / 2.0),
        Some(r) => format!("(min (move (box 0.4 8 4) {x} 0 {}) (- (len2 (- x {x}) (- z {})) {r}))", -2.0 + t + r + 2.0, -2.0 + t + r),
    };
    format!(
        "(body bar (shape (move (subtract (move (box 20 4 4) 10 0 0) {cut}) 0 0 {dz})) (attr material \"steel\"))
(study s (shape (shape-of bar)) (elastic (material steel)) (fix root (- x 1)) (load tip (force 0 0 -0.00001N) (region (- 19 x))) (res {res}))
{claim}"
    )
}

#[test]
#[cfg_attr(not(feature = "slow"), ignore = "slow: ./cpu-test.sh --slow")]
fn a_ligament_thinner_than_a_cell_is_split_or_said() {
    let claims = [
        (5.1, 0.125, 0.03, None, "(require stiff (max-displacement s < 7.5e-6))"),
        (5.1, 0.1, 0.09, None, "(require stiff (max-displacement s < 1.43e-5))"),
        (5.1, 0.05, 0.09, Some(0.2), "(require stiff (max-displacement s < 3.7e-5))"),
    ];
    for (x, t, dz, r, claim) in claims {
        let (name, c) = &checks(&slit_bar(x, t, dz, r, 0.5, claim))[0];
        assert_ne!(c.status, ink::claims::Status::Holds, "ligament {t} at {x}, moved {dz}: {name}: {c:?}");
    }
    let solves =
        [(5.1, 0.09, 0.06, 0.5, 2.0e-5), (5.1, 0.1, 0.09, 0.5, 1.544e-5), (4.9, 0.1, 0.09, 0.5, 1.544e-5), (5.1, 0.2, 0.03, 0.5, 2.26e-6), (5.0, 0.05, 0.0, 0.25, 9.88e-5)];
    for (x, t, dz, res, reference) in solves {
        let s = solve(&slit_bar(x, t, dz, None, res, ""), "s", res);
        let tip = s.max_nodal().unwrap().value;
        let said = s.report.thin_left.is_some();
        assert!(said || (tip / reference - 1.0).abs() < 0.33, "ligament {t} at {x}, moved {dz}, {res} mm: {tip} against {reference}, {:?}", s.report.warnings);
    }
}

fn fin_at(t: f64, dz: f64, study: &str) -> String {
    format!("(def part (min (move (box 4 6 6) 2 0 0) (move (box 20 1 {t}) 10 0 {dz})))\n{study}")
}

#[test]
#[cfg_attr(not(feature = "slow"), ignore = "slow: ./cpu-test.sh --slow")]
fn a_thin_fins_displacement_stress_and_temperature_hold_no_claim_short_of_them() {
    let elastic = |t: f64, dz: f64, claim: &str| {
        fin_at(t, dz, &format!("(study s (shape part) (elastic (E 200000MPa) (nu 0)) (fix root (- x 1)) (load tip (force 0 0 -2.5e-06N) (region (- 19 x))) (res 0.5))\n{claim}"))
    };
    for dz in [0.0, 0.1, 0.13] {
        let heat = fin_at(
            0.1,
            dz,
            "(study s (shape part) (heat (k 50W/m/K)) (temperature base (- x 1) 20degC) (source tip (power 0.00025W) (region (- 19 x))) (res 0.5))\n(require cool (max-temperature s < 20.5degC))",
        );
        for src in [elastic(0.1, dz, "(require stiff (max-displacement s < 1.6e-4))"), elastic(0.2, dz, "(require strong (max-stress s < 0.0027187MPa))"), heat] {
            let (name, c) = &checks(&src)[0];
            assert_ne!(c.status, ink::claims::Status::Holds, "dz {dz}: {name}: {c:?}");
        }
    }
}

#[test]
fn a_wall_thinner_than_two_cells_is_split_wherever_it_lies() {
    let src = "(body plate (shape (max (- (abs x) 5) (- (abs y) 5) (- 0.4 z) (- z 1.9))) (attr material \"steel\"))
(study s (shape (shape-of plate)) (elastic (material steel)) (fix root (+ x 4)) (load tip (force 0 0 -1N) (region (- x 4))))";
    let r = solve(src, "s", 1.0).report;
    assert_eq!(r.cells_refined, r.cells_cut + r.cells_full, "{} cut and {} full cells, {} of them split", r.cells_cut, r.cells_full, r.cells_refined);
}

#[test]
fn split_cells_read_as_native_cells_their_size() {
    // Lame bore von Mises: 15.50 MPa.
    let src = "(def r (len2 x y))
(body ring (shape (max (tag bore (- 10 r)) (- r 11.5) (neg z) (- z 1.5))))
(study s (shape (shape-of ring)) (elastic (E 200000MPa) (nu 0))
 (fix sz (- z 0.001) (dofs z)) (fix py (max (- 10.5 x) (- (abs y) 0.5)) (dofs y)) (fix px (max (- 10.5 y) (- (abs x) 0.5)) (dofs x))
 (load inside (pressure 2MPa) (region (face bore))))";
    let (split, native) = (solve(src, "s", 1.0), solve(src, "s", 0.5));
    let (a, b) = (&split.report, &native.report);
    assert_eq!((a.cells_cut, a.cells_full, a.nodes), (b.cells_cut, b.cells_full, b.nodes), "split {a:?}\nnative {b:?}");
    assert!((a.volume - b.volume).abs() < 1e-9 * b.volume, "{} against {}", a.volume, b.volume);
    let (x, y) = (split.max_cell_scalar().unwrap().value, native.max_cell_scalar().unwrap().value);
    assert!((x - y).abs() < 0.01 * y, "split {x}, native {y}");
}

#[test]
#[cfg_attr(not(feature = "slow"), ignore = "slow: ./cpu-test.sh --slow")]
fn a_sliver_beside_split_cells_is_split_as_they_are() {
    // Lame bore von Mises: 7.37 MPa (nu = 0).
    let src = "(def r (len2 x y))
(body ring (shape (max (tag bore (- 10 r)) (- r 14) (neg z) (- z 0.189) (neg x) (neg y))))
(study s (shape (shape-of ring)) (elastic (E 200000MPa) (nu 0))
 (fix sx (- x 0.001) (dofs x)) (fix sy (- y 0.001) (dofs y)) (fix sz (- z 0.001) (dofs z))
 (load inside (pressure 2MPa) (region (face bore))))";
    let peak = solve(src, "s", 0.5).max_cell_scalar().unwrap().value;
    assert!(peak < 1.3 * 7.37, "{peak} against 7.37");
}

#[test]
fn a_bar_whose_length_is_no_whole_number_of_cells_reads_its_end() {
    let src = "(def bar (move (box 20 4 4) 10 0 0))
(study s (shape bar) (elastic (E 1000MPa) (nu 0)) (fix wall (face bar (normal -1 0 0)))
  (load tip (pressure -10MPa) (region (face bar (normal 1 0 0)))) (res 0.3))
(require d (max-displacement s < 1000mm))";
    let c = checks(src).remove(0).1;
    let (v, e) = (measured(&c).unwrap(), grid_error(&c).unwrap_or(0.0));
    assert!((v - 0.2).abs() <= e, "{v} +- {e} against 0.2: {c:?}");
    let src = "(def slab (move (box 10.3 4.1 3.7) 6.28 0.37 -0.41))
(study s (shape slab) (heat (k 2.5W/m/K) (density 2000kg/m3) (capacity 900J/kg/K))
  (convection hot (face slab (normal 1 0 0)) (coefficient 500W/m2/K) (ambient 100degC))
  (convection hot2 (face slab (normal -1 0 0)) (coefficient 500W/m2/K) (ambient 100degC))
  (transient (duration 15s) (steps 60) (initial 20degC)) (res 0.7))
(require q (max-temperature s < 67.5degC))";
    let c = checks(src).remove(0).1;
    let (v, e) = (measured(&c).unwrap(), grid_error(&c).unwrap_or(0.0));
    assert!(c.status != ink::claims::Status::Holds && (v - 68.04).abs() <= e, "the slab's faces reach 68.04 C: {v} +- {e}: {c:?}");
}

#[test]
fn a_peak_temperature_is_read_in_the_cell_its_point_lies_in() {
    let src = "(def bar (move (box 7.3 2.2 1.9) 3.65 0 0))
(study s (shape bar) (heat (k 0.5W/m/K))
  (convection air (- x 0.0001) (coefficient 200W/m2/K) (ambient 20degC))
  (source q (power 0.01W) (region (- 6.3 x))))";
    for res in [0.7, 1.4] {
        let peak = solve(src, "s", res).max_nodal().unwrap();
        assert!((peak.value - 64.4976).abs() < 0.3 && peak.at[0] > 7.0, "on {res} mm cells: {peak:?} against 64.4976 at x = 7.3");
    }
}

#[test]
fn bodies_joined_flush_off_grid_solve_without_hairline_while_a_slit_warns() {
    let flush = "(def joined (min (move (box 10 6 6) 5 0 0) (move (box 10 6 6) 15 0 0)))
(study s (shape joined) (elastic (E 2000MPa) (nu 0.3))
  (fix wall (- x 0.5)) (load tip (force 0 0 -10N) (region (- 19 x))))";
    let sol = solve(flush, "s", 0.73);
    assert!(sol.report.thin_left.is_none(), "flush seam thin_left: {:?}", sol.report.thin_left);
    assert!(sol.report.glued.is_none(), "flush seam glued: {:?}", sol.report.glued);
    assert_eq!(sol.report.cells_refined, 0, "flush seam should not refine");
    assert!((sol.report.volume - 720.0).abs() < 0.05, "volume: {}", sol.report.volume);

    let tilted_flush = "(def joined (rotate-z (min (move (box 10 6 6) 5 0 0) (move (box 10 6 6) 15 0 0)) 25))
(study s (shape joined) (elastic (E 2000MPa) (nu 0.3))
  (fix wall (- (rotate-z x 25) 0.5)) (load tip (force 0 0 -10N) (region (- 19 (rotate-z x 25)))))";
    let sol = solve(tilted_flush, "s", 0.73);
    assert!(sol.report.thin_left.is_none(), "tilted flush thin_left: {:?}", sol.report.thin_left);
    assert!(sol.report.glued.is_none(), "tilted flush glued: {:?}", sol.report.glued);
    assert!((sol.report.volume - 720.0).abs() < 0.05, "tilted volume: {}", sol.report.volume);

    let slit = "(def joined (min (move (box 10 6 6) 5 0 0) (move (box 10 6 6) 15.01 0 0)))
(study s (shape joined) (elastic (E 2000MPa) (nu 0.3))
  (fix wall (- x 0.5)) (load tip (force 0 0 -10N) (region (- 19 x))))";
    let sol = solve(slit, "s", 0.73);
    assert!(sol.report.glued.is_some(), "real 0.01 mm slit must be caught as glued");
}

#[test]
fn multi_material_cut_cells_ignore_air_side_by_body_and_keep_real_skins() {
    let clean = "(body heater (shape (move (box 20 20 2) 0 0 11)) (attr material \"aluminum-6061\"))
(body post (shape (move (box 5 5 10) 0.3 0.3 5)) (attr material \"nylon-pa66\"))
(body base (shape (move (box 20 20 3) 0 0 -1.5)) (attr material \"petg\"))
(assembly root (instance heater heater) (instance post post) (instance base base))
(study thermal
  (shape (shape-of root))
  (heat (k (* 1W/m/K (by-body root k 0.2))))
  (convection air (- 0.5 z) (coefficient 10W/m2/K) (ambient 25degC))
  (source heat-in (power 2W) (region (shape-of root/heater))))";
    let sol = solve(clean, "thermal", 1.0);
    assert!(sol.report.material_left.is_none(), "air-side by-body flagged material_left: {:?}", sol.report.material_left);
    assert!(sol.report.interface_stepped.is_none(), "air-side by-body flagged stepped: {:?}", sol.report.interface_stepped);
    assert_eq!(sol.report.cells_refined, 0, "thick walls should not split: {}", sol.report.cells_refined);
    let flux = sol.max_cell_scalar().unwrap().value;
    assert!(flux < 0.5, "air-side aluminum k leaked into nylon cut cell: max_heat_flux = {flux}");

    let with_skin = "(body skin (shape (move (box 5 5 0.01) 0.3 0.3 0.005)) (attr material \"petg\") (attr k 0.001))
(body post (shape (move (box 5 5 10) 0.3 0.3 5.01)) (attr material \"nylon-pa66\"))
(body base (shape (move (box 20 20 3) 0 0 -1.5)) (attr material \"petg\"))
(assembly root (instance skin skin) (instance post post) (instance base base))
(study thermal
  (shape (shape-of root))
  (heat (k (* 1W/m/K (by-body root k 0.2))))
  (convection air (- 0.5 z) (coefficient 10W/m2/K) (ambient 25degC))
  (source heat-in (power 1W) (region (- 8 z))))";
    let sol = solve(with_skin, "thermal", 1.0);
    assert!(sol.report.material_left.is_some(), "real 0.01 mm insulating skin inside solid must be caught");
}

#[test]
fn hc4_solid_conditioning_never_hides_skins_behind_negative_sqrt_or_float_rounding() {
    let neg_sqrt_skin = "(def bar (move (box 0.8 0.8 10) -5 0 5))
(def part (max bar (- (sqrt x) 2)))
(study thermal
  (shape part)
  (heat (k (* 1W/m/K (select (- (abs (- z 5)) 0.01) 0.001 100))))
  (temperature cold (- z 0.5) 25degC)
  (source heat-in (power 0.5W) (region (- 9.5 z)))
  (res 1.0))
(require cool (max-temperature thermal < 100degC))";
    let sol = solve(neg_sqrt_skin, "thermal", 1.0);
    assert!(sol.report.material_left.is_some(), "0.02 mm skin behind (sqrt x) at x < 0 must be caught as material_left");
    let c = checks(neg_sqrt_skin).remove(0).1;
    assert_ne!(c.status, ink::claims::Status::Holds, "claim must not falsely pass with hidden skin: {c:?}");

    let rounding_skin = "(param p 0.1)
(param q 0.2)
(def bar (move (box 0.8 0.8 10) 3 0 5))
(def part (max bar (- (+ p q) 3)))
(study thermal
  (shape part)
  (heat (k (* 1W/m/K (select (- (abs (- z 5)) 0.01) 0.001 100))))
  (temperature cold (- z 0.5) 25degC)
  (source heat-in (power 0.5W) (region (- 9.5 z)))
  (res 1.0))
(require cool (max-temperature thermal < 100degC))";
    let sol = solve(rounding_skin, "thermal", 1.0);
    assert!(sol.report.material_left.is_some(), "0.02 mm skin behind rounded (+ p q) must be caught as material_left");
    let c = checks(rounding_skin).remove(0).1;
    assert_ne!(c.status, ink::claims::Status::Holds, "claim must not falsely pass with hidden skin: {c:?}");
}

#[test]
fn disconnected_sibling_piece_does_not_veto_cut_cell_laminate() {
    let model = |k2: f64| {
        format!(
            "(def bar1 (move (box 6 0.175 2) 3 -0.0625 1))
(def bar2 (move (box 6 0.175 2) 3 0.1875 1))
(study thermal
  (shape (min bar1 bar2))
  (heat (k (* 1W/m/K (select (- y 0.06) (select (- x 2.3) 1 100) {k2}))))
  (temperature cold (- x 0.2) 25degC)
  (source heat-in (power 0.05W) (region (max (- 5.8 x) (- y 0.06)))))"
        )
    };
    let s_two = solve(&model(100.0), "thermal", 1.0);
    let s_three = solve(&model(20.0), "thermal", 1.0);
    let t_two = s_two.value_at([5.5, -0.05, 1.0]).unwrap()[0];
    let t_three = s_three.value_at([5.5, -0.05, 1.0]).unwrap()[0];
    assert!((t_three - t_two).abs() < 1e-6 * (t_two - 25.0).abs(), "sibling piece with 3rd material altered bar 1's laminate temperature: two_mats={t_two}, three_mats={t_three}");
}
