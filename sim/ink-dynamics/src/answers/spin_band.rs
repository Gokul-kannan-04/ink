use super::{claims_at_moment, every_claim_at, model, reacting};
use ink_lang::claims::Status;

const BEARING: &str = r#"(import "../tests/fixtures/dynamics/bearing.ink" as brg)"#;

fn belt(pulley: &str, eff: &str, motion: &str, drag: f64, span: &str) -> String {
    format!(
        r#"(import "std") (gravity 0 -9.81m/s2 0) (t-span 0 {span}) {BEARING}
        (body rotor (shape (cylinder-z 4 30)) (attr density 7.85g/cm3))
        (body disc (shape (cylinder-z 20 6)) (attr density 2.7g/cm3))
        (body holed (shape (subtract (cylinder-z 20 6) (move (cylinder-z 6 10) 12 0 0))) (attr density 7.85g/cm3))
        (body small (shape (subtract (cylinder-z 20 6) (move (cylinder-z 1 10) 12 0 0))) (attr density 2.7g/cm3))
        (body shaft (shape (move (cylinder-z 4 120) 0 0 60)) (attr density 7.85g/cm3))
        (assembly (motor (a 0))
          (instance rotor rotor (at) (turn z a) (effort-limits -4000N*mm 4000N*mm))
          (instance pulley disc (at (move 0 0 110) (frame-of rotor))))
        (assembly spindle (instance shaft shaft) (instance pulley {pulley} (at (move 0 0 110))))
        (assembly (drive (a 0))
          (instance m (motor a))
          (instance b1 brg.bearing (at (move 100 0 10)))
          (instance b2 brg.bearing (at (move 100 0 70)))
          (instance s spindle (at (move 100 0 0)) (turn z a))
          (relate m/pulley s/pulley (belt-drive 20 20 100N {eff})))
        (assembly root (instance d (drive {motion})))
        (load drag root/d/s (torque 0 0 {drag}N*mm))"#
    )
}

const SPIN_UP: &str = "(* 90000 (/ t 1s) (/ t 1s))";
const STEADY: &str = "(* 36000 (/ t 1s))";

fn oracle(src: &str, paths: &[&str], steps: usize, per: usize) -> (f64, f64) {
    let model = reacting(src, paths, false).unwrap_or_else(|e| panic!("{}", e.message));
    let span = model.span.expect("a span");
    let (mut used, mut used_t) = (0.0f64, 0.0f64);
    let mut within = |what: &str, t: f64, gap: f64, band: f64, tol: f64| {
        assert!(gap <= band + tol, "{what} at t {t}: the real one is {gap} off the one read round, its band {band}\n{src}");
        if band > 0.0 {
            used = used.max(gap / band);
        }
    };
    for j in 0..steps {
        let step = (span.0 + (span.1 - span.0) * j as f64 / steps as f64, span.0 + (span.1 - span.0) * (j + 1) as f64 / steps as f64);
        for i in 0..=per {
            let t = step.0 + (step.1 - step.0) * i as f64 / per as f64;
            let real = model.at(t);
            let (m, bound, tension, shakes) = model.round_read(t, step);
            assert!(real.coupling.is_none() && m.coupling.is_none(), "{:?} {:?}", real.coupling, m.coupling);
            passing(&model, &real, &m, src);
            for a in (0..real.effort.len()).filter(|&a| real.effort[a].is_finite()) {
                within("an effort", t, (real.effort[a] - m.effort[a]).abs(), bound[a], 1e-9 * real.effort[a].abs() + 1e-9);
            }
            for l in 0..real.tensions.len() {
                let gap = (real.tensions[l] - m.tensions[l]).abs();
                within("a tension", t, gap, tension[l], 1e-9 * real.tensions[l].abs() + 1e-9);
                if tension[l] > 0.0 {
                    used_t = used_t.max(gap / tension[l]);
                }
            }
            for (r, shakes) in shakes.iter().enumerate() {
                let (w, v) = (&real.reactions[r], &m.reactions[r]);
                let o = [w.frame[9], w.frame[10], w.frame[11]];
                let df: [f64; 3] = std::array::from_fn(|k| w.force[k] - v.force[k]);
                let about = ink_core::v3::cross(o, df);
                let dm: [f64; 3] = std::array::from_fn(|k| w.moment[k] - v.moment[k] - about[k]);
                let (force, moment) = crate::reactions::shaken_band(shakes, o);
                let size = ink_core::v3::norm(w.force) + ink_core::v3::norm(v.force);
                within("a reaction's force", t, ink_core::v3::norm(df), force, 1e-9 * size + 1e-9);
                within("a reaction's moment", t, ink_core::v3::norm(dm), moment, 1e-9 * (ink_core::v3::norm(w.moment) + size * ink_core::v3::norm(o)) + 1e-9);
            }
        }
    }
    for w in model.steps(span).ends.windows(2) {
        let t = ink_core::eval::span_mid((w[0], w[1]));
        passing(&model, &model.at(t), &model.over(span, t), src);
    }
    (used, used_t)
}

fn passing(model: &crate::Model, real: &crate::Moment, read: &crate::Moment, src: &str) {
    let couplings = model.couplings();
    let rounding = |c: usize| couplings[c].1.clone().all(|l| (real.tensions[l] - read.tensions[l]).abs() <= 1e-9 * real.tensions[l].abs() + 1e-9);
    assert!(real.lossless.iter().all(|&c| read.lossless.contains(&c) || rounding(c)), "at t {}: {:?} pass power, read at rest {:?}\n{src}", real.t, real.lossless, read.lossless);
}

#[test]
fn a_belts_tensions_losses_and_reactions_carry_an_unround_pulleys_band() {
    let paths = ["root/d/s", "root/d/m/rotor"];
    for eff in ["1.0", "0.85", "0.7 0.8"] {
        for (motion, drag) in [(SPIN_UP, -1000.0), (SPIN_UP, 1000.0), (STEADY, 0.0), (STEADY, -0.05)] {
            let src = belt("holed", eff, motion, drag, "0.2s");
            let (used, used_t) = oracle(&src, &paths, 4, 97);
            assert!(used > 0.0, "a band that is used: {eff} {motion} {drag}");
            if motion == STEADY {
                assert!(used_t > 0.3, "{eff} {drag}: the tensions used {used_t} of their band");
            }
        }
    }
}

fn unround_gear(motion: &str, drag: f64, efficiency: Option<f64>) -> String {
    let efficiency = efficiency.map(|e| format!(" {e}")).unwrap_or_default();
    format!(
        r#"(import "std") (gravity 0 -9.81m/s2 0) (t-span 0 0.2s)
            (fn gear (z) (subtract (extrude-z (involute-gear-2d z 2 20 0) -5 5) (cylinder-z 4 20)))
            (body pinion (shape (gear 20)) (attr density 7.85g/cm3))
            (body wheel (shape (subtract (gear 40) (move (cylinder-z 6 20) 25 0 0))) (attr density 7.85g/cm3))
            (body shaft (shape (move (cylinder-z 4 80) 0 0 40)) (attr density 7.85g/cm3))
            (assembly spindle (instance shaft shaft) (instance wheel wheel (at (move 0 0 25))))
            (assembly (pair (a 0))
              (instance p pinion (at (move 0 0 25)) (turn z a) (effort-limits -2000N*mm 2000N*mm))
              (instance s spindle (at (move 60 0 0)) (turn z (mesh-turn 20 40 0 a)))
              (relate p s/wheel (gear-mesh 20 40 2 20 0{efficiency})))
            (assembly root (instance g (pair {motion})))
            (load drag root/g/s (torque 0 0 {drag}N*mm))"#
    )
}

#[test]
fn a_gear_meshs_tooth_forces_and_loss_carry_an_unround_wheels_band() {
    for (motion, drag) in [(SPIN_UP, -2000.0), (SPIN_UP, 2000.0), (STEADY, 0.0)] {
        let (used, used_t) = oracle(&unround_gear(motion, drag, Some(0.85)), &["root/g/s", "root/g/p"], 4, 97);
        assert!(used > 0.0 && used_t > 0.0, "a band that is used: {motion} {drag}");
    }
}

#[test]
fn a_lead_screws_thrust_and_loss_carry_an_unround_screws_band() {
    let src = |motion: &str, push: f64| {
        format!(
            r#"(import "std") (gravity 0 -9.81m/s2 0) (t-span 0 0.2s)
            (body screw (shape (min (move (cylinder-z 4 200) 0 0 100) (subtract (move (cylinder-z 15 8) 0 0 150) (move (cylinder-z 4 10) 9 0 150)))) (attr density 7.85g/cm3))
            (body nut (shape (subtract (cylinder-z 11 15) (cylinder-z 4.2 20))) (attr density 7.85g/cm3))
            (assembly (lift (s 0))
              (instance screw screw (at) (turn z (* 45 s)))
              (instance nut nut (at (move 0 0 60)) (slide z s) (effort-limits -500N 500N))
              (relate screw nut (lead-screw 8 0.85 0.7)))
            (assembly root (instance z (lift {motion})))
            (load push root/z/nut (force 0 0 {push}N))"#
        )
    };
    for (motion, push) in [("(* 400 (/ t 1s) (/ t 1s))", -20.0), ("(* 400 (/ t 1s) (/ t 1s))", 20.0), ("(* 200 (/ t 1s))", 0.0)] {
        let (used, used_t) = oracle(&src(motion, push), &["root/z/screw", "root/z/nut"], 4, 97);
        assert!(used > 0.0 && used_t > 0.0, "a band that is used: {motion} {push}");
    }
}

#[test]
fn two_belts_in_series_carry_each_unround_pulleys_band() {
    let src = |motion: &str, drag: f64| {
        format!(
            r#"(import "std") (gravity 0 -9.81m/s2 0) (t-span 0 0.2s)
            (body rotor (shape (cylinder-z 4 30)) (attr density 7.85g/cm3))
            (body disc (shape (cylinder-z 20 6)) (attr density 2.7g/cm3))
            (body holed (shape (subtract (cylinder-z 20 6) (move (cylinder-z 6 10) 12 0 0))) (attr density 7.85g/cm3))
            (body other (shape (subtract (cylinder-z 20 6) (move (cylinder-z 4 10) 0 13 0))) (attr density 7.85g/cm3))
            (body shaft (shape (move (cylinder-z 4 120) 0 0 60)) (attr density 7.85g/cm3))
            (assembly (motor (a 0))
              (instance rotor rotor (at) (turn z a) (effort-limits -8000N*mm 8000N*mm))
              (instance pulley disc (at (move 0 0 110) (frame-of rotor))))
            (assembly mid (instance shaft shaft) (instance a holed (at (move 0 0 110))) (instance b other (at (move 0 0 90))))
            (assembly out (instance shaft shaft) (instance p holed (at (move 0 0 90))))
            (assembly (drive (a 0))
              (instance m (motor a))
              (instance s mid (at (move 100 0 0)) (turn z a))
              (instance o out (at (move 100 100 0)) (turn z a))
              (relate m/pulley s/a (belt-drive 20 20 100N 0.85))
              (relate s/b o/p (belt-drive 20 20 100N 0.85)))
            (assembly root (instance d (drive {motion})))
            (load drag root/d/o (torque 0 0 {drag}N*mm))"#
        )
    };
    for (motion, drag) in [(SPIN_UP, -1000.0), (SPIN_UP, 1000.0), (STEADY, 0.0)] {
        let (used, used_t) = oracle(&src(motion, drag), &["root/d/s", "root/d/o", "root/d/m/rotor"], 4, 97);
        assert!(used > 0.0 && used_t > 0.0, "a band that is used: {motion} {drag}");
    }
}

#[test]
fn a_rotor_riding_a_belted_spindle_off_its_axis_carries_its_band_through_the_belt() {
    let src = belt("disc", "0.85", SPIN_UP, -500.0, "0.2s")
        .replace("(load drag root/d/s ", "(load drag root/d/s/shaft ")
        .replace("(instance pulley disc (at (move 0 0 110))))", "(instance pulley disc (at (move 0 0 110))) (instance fan small (at (move 30 0 40)) (turn z (* 36000 (/ t 1s)))))");
    let (used, used_t) = oracle(&src, &["root/d/s", "root/d/m/rotor", "root/d/s/fan"], 4, 97);
    assert!(used > 0.0 && used_t > 0.0, "a band that is used");
}

fn at_speed(pulley: &str, eff: &str, drag: f64, gravity: &str, span: f64) -> String {
    format!(
        "{}\n(def spans (tension root/d/m/pulley root/d/s/pulley))
        (require tight (value (max (nth spans 0) (nth spans 1)) < 1000N))
        (require side (value (nth (reaction root/d/s (at)) 0) < 1000N))",
        belt(pulley, eff, STEADY, drag, &format!("{span}s")).replace("(gravity 0 -9.81m/s2 0)", gravity)
    )
}

const ALONG: &str = "(gravity 0 0 -9.81m/s2)";
const ACROSS: &str = "(gravity 0 -9.81m/s2 0)";

#[test]
fn a_belted_pulley_with_a_hole_is_read_at_rest() {
    for (eff, span) in [("0.9", 1.0), ("0.9", 3.0), ("", 1.0), ("", 3.0)] {
        let src = at_speed("small", eff, -1000.0, ALONG, span);
        let steps = model(&src).steps((0.0, span)).ends.len() - 1;
        assert!(steps <= 60, "{eff} {span} s: {steps} steps");
        let c = every_claim_at(&src, &[]);
        match eff {
            "" => assert!(c.len() == 3 && c.iter().all(|x| x.1 == Status::Unknown && x.2.contains("gives no efficiency")), "{span} s: {c:?}"),
            _ => assert!(c.len() == 3 && c.iter().all(|x| x.1 == Status::Holds), "{span} s: {c:?}"),
        }
    }
}

#[test]
fn a_belt_giving_no_efficiency_passes_power_where_an_unround_pulleys_band_may_move_it() {
    let still = at_speed("small", "", 0.0, ALONG, 1.0);
    let steps = model(&still).steps((0.0, 1.0)).ends.len() - 1;
    let c = every_claim_at(&still, &[]);
    assert!(steps <= 60 && c.len() == 3 && c.iter().all(|x| x.1 == Status::Unknown && x.2.contains("gives no efficiency")), "{steps} steps: {c:?}");
    let across = at_speed("holed", "", 0.0, ACROSS, 1.0);
    let steps = model(&across).steps((0.0, 1.0)).ends.len() - 1;
    let c = every_claim_at(&across, &[]);
    assert!(steps <= 60 && c.len() == 3 && c.iter().all(|x| x.1 == Status::Unknown && x.2.contains("gives no efficiency")), "{steps} steps: {c:?}");
}

#[test]
fn a_belt_giving_no_efficiency_beside_an_unround_train_leaves_it_read_at_rest() {
    let side = r#"
        (body srotor (shape (cylinder-z 4 30)) (attr density 7.85g/cm3))
        (body spul (shape (cylinder-z 20 6)) (attr density 2.7g/cm3))
        (assembly (side (b 0))
          (instance m srotor (at (move 0 300 0)) (turn z b) (effort-limits -4000N*mm 4000N*mm))
          (instance mp spul (at (move 0 0 40) (frame-of m)))
          (instance o spul (at (move 100 300 40)) (turn z b))
          (relate mp o (belt-drive 20 20 100N)))"#;
    let claims = "(load sdrag root/e/o (torque 0 0 -500N*mm))
        (def other (tension root/e/mp root/e/o))
        (require loose (value (max (nth other 0) (nth other 1)) < 1000N))";
    let src =
        at_speed("small", "0.9", -1000.0, ALONG, 1.0).replace("(assembly root (instance d", &format!("{side}\n(assembly root (instance e (side {STEADY})) (instance d")) + claims;
    let steps = model(&src).steps((0.0, 1.0)).ends.len() - 1;
    assert!(steps <= 60, "{steps} steps");
    let c = every_claim_at(&src, &[]);
    for x in &c {
        match x.0.as_str() {
            "loose" | "effort-limits:root/e/m" => assert!(x.1 == Status::Unknown && x.2.contains("gives no efficiency"), "{x:?}"),
            _ => assert_eq!(x.1, Status::Holds, "{x:?}"),
        }
    }
    assert_eq!(c.len(), 5, "{c:?}");
}

#[test]
fn couplings_giving_no_efficiency_pass_power_over_the_whole_band_read_at_rest() {
    for pulley in ["holed", "small"] {
        for gravity in [ACROSS, ALONG] {
            for (motion, drag) in [(SPIN_UP, -1000.0), (SPIN_UP, 1000.0), (STEADY, 0.0), (STEADY, -0.05)] {
                oracle(&belt(pulley, "", motion, drag, "0.2s").replace(ACROSS, gravity), &["root/d/s", "root/d/m/rotor"], 4, 31);
            }
        }
    }
    let screw = |motion: &str, push: f64, span: &str, collar: &str| {
        format!(
            r#"(import "std") (gravity 0 -9.81m/s2 0) (t-span 0 {span})
            (body screw (shape (min (move (cylinder-z 4 200) 0 0 100) {collar})) (attr density 7.85g/cm3))
            (body nut (shape (subtract (cylinder-z 11 15) (cylinder-z 4.2 20))) (attr density 7.85g/cm3))
            (assembly (lift (s 0))
              (instance screw screw (at) (turn z (* 45 s)))
              (instance nut nut (at (move 0 0 60)) (slide z s) (effort-limits -500N 500N))
              (relate screw nut (lead-screw 8)))
            (assembly root (instance z (lift {motion})))
            (load push root/z/nut (force 0 0 {push}N))"#
        )
    };
    for (motion, drag) in [(SPIN_UP, -2000.0), (SPIN_UP, 2000.0), (STEADY, 0.0)] {
        oracle(&unround_gear(motion, drag, None), &["root/g/s", "root/g/p"], 4, 31);
    }
    let holed = "(subtract (move (cylinder-z 15 8) 0 0 150) (move (cylinder-z 4 10) 9 0 150))";
    let moved = "(move (cylinder-z 15 8) 3 0 150)";
    for (motion, push, span) in
        [("(* 400 (/ t 1s) (/ t 1s))", -20.0, "0.2s"), ("(* 400 (/ t 1s) (/ t 1s))", 20.0, "0.2s"), ("(* 200 (/ t 1s))", 0.0, "0.2s"), ("(* 2000 (/ t 1s))", 0.0, "1s")]
    {
        for collar in [holed, moved] {
            oracle(&screw(motion, push, span, collar), &["root/z/screw", "root/z/nut"], 4, 31);
        }
    }
    let series = belt("holed", "0.85", SPIN_UP, -500.0, "0.2s")
        .replace(
            "(assembly spindle (instance shaft shaft) (instance pulley holed (at (move 0 0 110))))",
            "(assembly spindle (instance shaft shaft) (instance pulley holed (at (move 0 0 110))) (instance out disc (at (move 0 0 90))))
            (assembly far (instance shaft shaft) (instance p holed (at (move 0 0 90))))",
        )
        .replace(
            "(relate m/pulley s/pulley (belt-drive 20 20 100N 0.85))",
            "(instance f far (at (move 100 100 0)) (turn z a)) (relate m/pulley s/pulley (belt-drive 20 20 100N 0.85)) (relate s/out f/p (belt-drive 20 20 100N))",
        )
        .replace("(load drag root/d/s ", "(load drag root/d/f ");
    assert!(series.contains("(relate s/out f/p"), "{series}");
    for gravity in [ACROSS, ALONG] {
        oracle(&series.replace(ACROSS, gravity), &["root/d/s", "root/d/f", "root/d/m/rotor"], 4, 31);
    }
    for (motion, drag) in [(SLIDE_UP, -20.0), (SLIDE_UP, 20.0), (SLIDE_STEADY, 0.0), (SLIDE_DOWN, 5.0)] {
        oracle(&routed("holed", "fanned", "", motion, drag), &["root/a/idler", "root/a/cart", "root/a/rotor"], 4, 31);
        oracle(&pulley_block("holed", "holed", 3.0, "", motion, drag), &["root/b/il", "root/b/ir", "root/b/cart", "root/b/end", "root/b/rotor"], 4, 31);
    }
}

#[test]
fn a_tension_claim_inside_an_unround_pulleys_band_is_not_settled() {
    let base = belt("holed", "0.85", STEADY, 0.0, "1s");
    let claim = |limit: &str| {
        let src = format!("{base}\n(def spans (tension root/d/m/pulley root/d/s/pulley))\n(require tight (value (max (nth spans 0) (nth spans 1)) < {limit}))");
        every_claim_at(&src, &[]).into_iter().find(|x| x.0 == "tight").unwrap()
    };
    assert_eq!(claim("100.5N").1, Status::Holds);
    let inside = claim("100.027N");
    assert_eq!(inside.1, Status::Unknown, "{inside:?}");
    assert_eq!(claim("100.01N").1, Status::Fails);
}

#[test]
fn a_tension_claim_over_a_callers_span_carries_its_steps_band() {
    let base = belt("holed", "0.85", STEADY, 0.0, "0.5s");
    let src = format!("{base}\n(def spans (tension root/d/m/pulley root/d/s/pulley))\n(require tight (value (max (nth spans 0) (nth spans 1)) < 100.027N))");
    let c = super::asserts_in(&src, &[], Some((0.0, 1.0))).into_iter().find(|x| x.name == "tight").unwrap().check;
    assert_eq!(c.status, Status::Unknown, "{c:?}");
}

fn read_bands(src: &str, names: &[&str]) -> Vec<Vec<(f64, f64, f64, f64)>> {
    let mut v = super::view(src, &[], 0.0);
    let span = v.doc.t_span.expect("a span");
    v.set_motion(Some(span)).unwrap();
    let ks: Vec<usize> = names
        .iter()
        .map(|n| v.doc.params.iter().position(|p| p.name == *n).unwrap_or_else(|| panic!("no param {n}: {:?}", v.doc.params.iter().map(|p| &p.name).collect::<Vec<_>>())))
        .collect();
    let s = v.doc.solves.iter().find(|s| s.owns.contains(&ks[0])).unwrap().clone();
    let p = v.doc.ext[s.ext].form.provider(&v.doc).unwrap();
    let steps = p.steps(&v.ctx.params, span).unwrap().unwrap();
    assert!(steps.unchecked.is_empty() && steps.loose.is_empty(), "{steps:?}");
    let moments = std::iter::once(span.0).chain(steps.ends.windows(2).map(|w| ink_core::eval::span_mid((w[0], w[1])))).chain([span.1]);
    moments
        .map(|t| {
            v.set_moment(t).unwrap();
            let mut params = v.ctx.params.clone();
            p.provide(&mut params, t).unwrap();
            let (band, error) = (p.band(&params, t, Some(span)), p.error(&params, t));
            ks.iter()
                .map(|&k| {
                    let i = s.owns.iter().position(|&o| o == k).unwrap();
                    let (w, c) = band.as_ref().map_or((0.0, params[k]), |(w, c)| (w[i], c[i]));
                    (params[k], c, w, error.as_ref().map_or(0.0, |e| e[i]))
                })
                .collect()
        })
        .collect()
}

fn edges(src: &str, names: &[&str]) -> (f64, f64, f64, f64, f64) {
    let reads = read_bands(src, names);
    let most = |f: &dyn Fn(&(f64, f64, f64, f64)) -> f64| reads.iter().flatten().map(f).fold(f64::NEG_INFINITY, f64::max);
    let fails = most(&|x| x.0 - x.3);
    let holds = most(&|x| x.1 + x.2 + x.3);
    let peak = reads.iter().flatten().max_by(|x, y| x.0.total_cmp(&y.0)).unwrap();
    (fails, holds, peak.0, peak.2, peak.3)
}

#[test]
fn a_tension_claim_inside_its_measured_masses_band_is_not_settled_over_a_spin_band() {
    let base = format!("{}\n(def spans (tension root/d/m/pulley root/d/s/pulley))", belt("small", "0.85", SPIN_UP, -1000.0, "1s"));
    let (fails, holds, peak, band, mass) = edges(&base, &["tension:root/d/m/pulley~root/d/s/pulley.1", "tension:root/d/m/pulley~root/d/s/pulley.2"]);
    assert!(band > 0.0 && mass > band && fails < peak - 0.2 * mass && holds > peak + 0.2 * mass, "{fails} {holds} {peak} {band} {mass}");
    let claim = |limit: f64| {
        let src = format!("{base}\n(require tight (value (max (nth spans 0) (nth spans 1)) < {limit}N))");
        every_claim_at(&src, &[]).into_iter().find(|x| x.0 == "tight").unwrap()
    };
    let margin = 0.05 * mass;
    for limit in [peak - 0.2 * mass, peak + 0.2 * mass, fails + margin, holds - margin] {
        let c = claim(limit);
        assert_eq!(c.1, Status::Unknown, "{limit} ({fails}, {holds}): {c:?}");
    }
    assert_eq!(claim(holds + margin).1, Status::Holds);
    assert_eq!(claim(fails - margin).1, Status::Fails);
}

#[test]
fn a_reaction_claim_inside_its_measured_masses_band_is_not_settled_over_a_spin_band() {
    let base = format!("{}\n(def side (reaction root/d/s (at)))", belt("small", "0.85", SPIN_UP, -1000.0, "1s"));
    let (fails, holds, peak, band, mass) = edges(&base, &["reaction:root/d/s.fx"]);
    assert!(band > 0.0 && mass > 0.0 && fails < peak - 0.2 * mass && holds > peak + 0.2 * mass, "{fails} {holds} {peak} {band} {mass}");
    let claim = |limit: f64| {
        let src = format!("{base}\n(require pull (value (nth side 0) < {limit}N))");
        every_claim_at(&src, &[]).into_iter().find(|x| x.0 == "pull").unwrap()
    };
    let margin = 0.05 * mass;
    for limit in [peak - 0.2 * mass, peak + 0.2 * mass, fails + margin, holds - margin] {
        let c = claim(limit);
        assert_eq!(c.1, Status::Unknown, "{limit} ({fails}, {holds}): {c:?}");
    }
    assert_eq!(claim(holds + margin).1, Status::Holds);
    assert_eq!(claim(fails - margin).1, Status::Fails);
}

#[test]
fn a_routed_belts_motor_is_decided_with_its_carriages_unknown_departure() {
    let src = |limit: &str| {
        format!(
            r#"(import "std") (gravity 0 0 -9.81m/s2) (t-span 0 0.5s)
            (def R (/ 40 pi))
            (body cart (shape (box 40 30 20)) (attr density 1.27g/cm3))
            (body fan (shape (subtract (cylinder-z 20 6) (move (cylinder-z 0.2 10) 1 0 0))) (attr density 2.7g/cm3))
            (body rotor (shape (cylinder-z 6 10)) (attr density 7.85g/cm3))
            (body idler (shape (cylinder-z 6 10)) (attr density 2.7g/cm3))
            (assembly carriage (instance body cart) (instance fan fan (at (move 0 0 20)) (turn z (* 36000 (/ t 1s)))))
            (assembly (axis (s 300))
              (instance cart carriage (at) (slide x s))
              (instance rotor rotor (at) (turn z (rad->deg (/ s R))) (effort-limits -{limit}N*mm {limit}N*mm))
              (instance idler idler (at (move 600 0 0)) (turn z (rad->deg (/ s R))))
              (relate rotor idler (belt-span (vec (vec 0 R 0) (vec 600 R 0)) 50N 0.95))
              (relate idler cart/body (belt-span (vec (vec 600 (neg R) 0) (vec (+ s 5) (neg R) 0)) 50N 0.95))
              (relate cart/body rotor (belt-span (vec (vec (- s 5) (neg R) 0) (vec 0 (neg R) 0)) 50N 0.95)))
            (assembly root (instance a (axis (+ 300 (* 100 (- 1 (cos (* 2 180deg/s t))))))))"#
        )
    };
    let m = model(&src("1e5"));
    let steps = m.steps((0.0, 0.5));
    for w in steps.ends.windows(2) {
        let at = m.over((0.0, 0.5), ink_core::eval::span_mid((w[0], w[1])));
        assert!(at.bound.iter().all(|b| b.is_finite()), "at t {}: {:?}", at.t, at.bound);
    }
    let idler = m.reactions.iter().position(|r| r.path == "root/a/idler").expect("the idler's balance");
    for t in [0.1, 0.25, 0.4] {
        let through: Vec<_> = m.unknown_at(idler, t);
        assert!(through.len() == 1 && through[0].0 > 0.0 && through[0].0.is_finite() && through[0].1.is_finite(), "at t {t}: {through:?}");
    }
    let status = |limit: &str| every_claim_at(&src(limit), &[]).into_iter().find(|x| x.0 == "effort-limits:root/a/rotor").unwrap();
    let wide = status("1e5");
    assert_eq!(wide.1, Status::Holds, "{wide:?}");
    let tight = status("1");
    assert_eq!(tight.1, Status::Fails, "{tight:?}");
}

fn unround_planetary(e: f64, motion: &str, drag: f64) -> String {
    format!(
        r#"(import "std") (gravity 0 -9.81m/s2 0) (t-span 0 0.2s)
        (fn gear (z) (subtract (extrude-z (involute-gear-2d z 2 20 0) -5 5) (cylinder-z 4 20)))
        (body sun (shape (gear 20)) (attr density 7.85g/cm3))
        (body planet (shape (subtract (gear 20) (move (cylinder-z 4 20) 10 0 0))) (attr density 7.85g/cm3))
        (body ring (shape (max (extrude-z (involute-gear-2d -60 2 20 0) -5 5) (cylinder-z 70 10))) (attr density 7.85g/cm3))
        (body arm (shape (move (box 60 8 4) 20 0 -10)) (attr density 2.7g/cm3))
        (assembly (pg (a 0))
          (instance s sun (at) (turn z a) (effort-limits -5000N*mm 5000N*mm))
          (instance r ring (at))
          (instance k arm (at) (turn z (/ a 4)))
          (instance p planet (at (move 40 0 0) (frame-of k)) (turn z (mesh-turn 20 20 0 (* 0.75 a))))
          (relate s p (gear-mesh 20 20 2 20 0 {e}))
          (relate p r (gear-mesh 20 -60 2 20 0 {e})))
        (assembly root (instance g (pg {motion})))
        (load drag root/g/k (torque 0 0 {drag}N*mm))
        (require rs (value (nth (reaction root/g/s (at)) 5) > -1e9N*mm))
        (require rk (value (nth (reaction root/g/k (at)) 5) > -1e9N*mm))
        (require rr (value (nth (reaction root/g/r (at)) 5) > -1e9N*mm))"#
    )
}

#[test]
fn a_planetary_trains_losses_carry_an_unround_planets_band() {
    for (motion, drag) in [(SPIN_UP, -2000.0), (SPIN_UP, 2000.0), (STEADY, 0.0)] {
        let (used, used_t) = oracle(&unround_planetary(0.85, motion, drag), &["root/g/s", "root/g/r", "root/g/k"], 4, 97);
        assert!(used > 0.0 && used_t > 0.0, "a band that is used: {motion} {drag}");
    }
}

#[test]
fn an_unbounded_departure_through_losing_meshes_is_unbounded_not_nan() {
    let paths = ["root/g/s", "root/g/r", "root/g/k"];
    let src = unround_planetary(0.25, SPIN_UP, -2000.0);
    oracle(&src, &paths, 4, 97);
    let mut v = super::view(&src, &[], 0.0);
    let span = v.doc.t_span;
    let run = crate::read(&mut v, "root", span).unwrap_or_else(|e| panic!("{}", e.message));
    let mut unbounded = false;
    for (_, m) in &run.at {
        assert!(m.bound.iter().chain(&m.loss_bound).chain(&m.bound_f).chain(&m.bound_u).all(|b| !b.is_nan()), "an effort's band at t {}", m.t);
        for path in paths {
            let (f, mo) = crate::reaction_bound(&run, path, m.t);
            assert!(!f.is_nan() && !mo.is_nan(), "{path}'s band at t {}: {f} N, {mo} N mm", m.t);
            unbounded |= f.is_infinite() && mo.is_infinite();
        }
    }
    assert!(unbounded, "a reaction's band unbounded: the case this asks about");
    for c in every_claim_at(&src, &[]).into_iter().filter(|c| ["rs", "rk", "rr"].contains(&c.0.as_str())) {
        assert_ne!(c.1, Status::Holds, "{c:?}: its band is unbounded");
        assert!(!c.2.contains("NaN"), "{c:?}");
    }
}

fn routed(idler: &str, fan: &str, eff: &str, motion: &str, drag: f64) -> String {
    format!(
        r#"(import "std") (gravity 0 -9.81m/s2 0) (t-span 0 0.2s)
        (def R (/ 40 pi))
        (body cart (shape (box 40 30 20)) (attr density 1.27g/cm3))
        (body disc (shape (cylinder-z 12 10)) (attr density 2.7g/cm3))
        (body holed (shape (subtract (cylinder-z 12 10) (move (cylinder-z 4 20) 6 0 0))) (attr density 7.85g/cm3))
        (body fanned (shape (subtract (cylinder-z 20 6) (move (cylinder-z 5 10) 12 0 0))) (attr density 7.85g/cm3))
        (body rotor (shape (cylinder-z 6 10)) (attr density 7.85g/cm3))
        (body shaft (shape (move (cylinder-z 4 120) 0 0 60)) (attr density 7.85g/cm3))
        (assembly carriage (instance body cart) (instance fan {fan} (at (move 0 0 20)) (turn z (* 36000 (/ t 1s)))))
        (assembly (axis (s 300))
          (instance cart carriage (at) (slide x s))
          (instance rotor rotor (at) (turn z (rad->deg (/ s R))) (effort-limits -1e5N*mm 1e5N*mm))
          (instance idler {idler} (at (move 600 0 0)) (turn z (rad->deg (/ s R))))
          (relate rotor idler (belt-span (vec (vec 0 R 0) (vec 600 R 0)) 50N {eff}))
          (relate idler cart/body (belt-span (vec (vec 600 (neg R) 0) (vec (+ s 5) (neg R) 0)) 50N {eff}))
          (relate cart/body rotor (belt-span (vec (vec (- s 5) (neg R) 0) (vec 0 (neg R) 0)) 50N {eff})))
        (assembly root (instance a (axis {motion})))
        (load drag root/a/cart/body (force {drag}N 0 0))"#
    )
}

#[test]
fn a_routed_belts_different_efficiencies_are_refused_passing_power_or_not() {
    for (t0, drag) in [("50N", -0.001), ("1e12N", -0.001), ("0N", 0.0)] {
        let mut src = routed("disc", "disc", "EFF", SLIDE_STEADY, drag).replace("50N EFF", &format!("{t0} EFF"));
        for eff in ["0.9", "0.5", "0.9"] {
            src = src.replacen("EFF", eff, 1);
        }
        let c = claims_at_moment(&src, 0.1);
        let e = c.iter().find(|x| x.0.starts_with("effort-limits")).expect("the motor's claim");
        assert!(e.1 == Status::Unknown && e.2.contains("give different efficiencies"), "{t0} {drag}: {e:?}");
    }
}

#[test]
fn a_routed_belt_with_a_span_giving_no_efficiency_says_so() {
    let mut src = routed("disc", "disc", "EFF", SLIDE_STEADY, -0.001);
    for eff in ["0.9", "", "0.9"] {
        src = src.replacen("EFF", eff, 1);
    }
    let c = claims_at_moment(&src, 0.1);
    let e = c.iter().find(|x| x.0.starts_with("effort-limits")).expect("the motor's claim");
    assert!(e.1 == Status::Unknown && e.2.contains("gives no efficiency") && !e.2.contains("carrier"), "{e:?}");
}

fn pulley_block(left: &str, right: &str, k: f64, eff: &str, motion: &str, drag: f64) -> String {
    format!(
        r#"(import "std") (gravity 0 -9.81m/s2 0) (t-span 0 0.2s)
        (def R (/ 40 pi))
        (def K {k})
        (body cart (shape (box 60 30 10)) (attr density 1.27g/cm3))
        (body disc (shape (cylinder-z 12 10)) (attr density 2.7g/cm3))
        (body holed (shape (subtract (cylinder-z 12 10) (move (cylinder-z 4 20) 6 0 0))) (attr density 7.85g/cm3))
        (body rdisc (shape (cylinder-z (* 12 K) 10)) (attr density 2.7g/cm3))
        (body rholed (shape (subtract (cylinder-z (* 12 K) 10) (move (cylinder-z 4 20) (* 6 K) 0 0))) (attr density 7.85g/cm3))
        (body clamp (shape (box 10 10 10)) (attr density 2.7g/cm3))
        (assembly (block (s 200))
          (instance cart cart (at (move 0 (* -2 R) -20)) (slide x s))
          (instance rotor disc (at) (turn z (rad->deg (/ (* 2 s) R))) (effort-limits -1e5N*mm 1e5N*mm))
          (instance end disc (at (move 600 0 0)) (turn z (rad->deg (/ (* 2 s) R))))
          (instance il {left} (at (move -10 0 20) (frame-of cart)) (turn z (rad->deg (/ (neg s) R))))
          (instance ir r{right} (at (move 10 (* (- 1 K) R) 20) (frame-of cart)) (turn z (rad->deg (/ (neg s) (* K R)))))
          (instance lc clamp (at (move -100 (* -3 R) 0)))
          (instance rc clamp (at (move 700 (* (- -1 (* 2 K)) R) 0)))
          (relate rotor end (belt-span (vec (vec 0 R 0) (vec 600 R 0)) 50N {eff}))
          (relate end ir (belt-span (vec (vec 600 (neg R) 0) (vec (+ s 10) (neg R) 0)) 50N {eff}))
          (relate ir rc (belt-span (vec (vec (+ s 10) (* (- -1 (* 2 K)) R) 0) (vec 700 (* (- -1 (* 2 K)) R) 0)) 50N {eff}))
          (relate lc il (belt-span (vec (vec -100 (* -3 R) 0) (vec (- s 10) (* -3 R) 0)) 50N {eff}))
          (relate il rotor (belt-span (vec (vec (- s 10) (neg R) 0) (vec 0 (neg R) 0)) 50N {eff})))
        (assembly root (instance b (block {motion})))
        (load drag root/b/cart (force {drag}N 0 0))"#
    )
}

const SLIDE_UP: &str = "(+ 100 (* 3000 (/ t 1s) (/ t 1s)))";
const SLIDE_STEADY: &str = "(+ 100 (* 300 (/ t 1s)))";
const SLIDE_DOWN: &str = "(+ 100 (* 600 (/ t 1s)) (* -1500 (/ t 1s) (/ t 1s)))";

#[test]
fn a_routed_belts_tensions_losses_and_reactions_carry_an_unround_idlers_and_carriages_band() {
    let paths = ["root/a/idler", "root/a/cart", "root/a/rotor"];
    let (mut used, mut used_t) = (0.0f64, 0.0f64);
    for (idler, fan) in [("holed", "disc"), ("disc", "fanned"), ("holed", "fanned")] {
        for eff in ["0.95", "0.85", "0.7"] {
            for (motion, drag) in [(SLIDE_UP, -20.0), (SLIDE_UP, 20.0), (SLIDE_STEADY, 0.0), (SLIDE_DOWN, 5.0)] {
                let (u, ut) = oracle(&routed(idler, fan, eff, motion, drag), &paths, 4, 31);
                (used, used_t) = (used.max(u), used_t.max(ut));
            }
        }
    }
    assert!(used > 0.0 && used_t > 0.0, "a band that is used: {used} {used_t}");
}

#[test]
fn a_pulley_blocks_shared_loss_carries_its_idlers_band() {
    let paths = ["root/b/il", "root/b/ir", "root/b/cart", "root/b/end", "root/b/rotor"];
    let (mut used, mut used_t) = (0.0f64, 0.0f64);
    for (left, right, k) in [("disc", "holed", 1.0), ("holed", "disc", 1.0), ("holed", "holed", 1.0), ("holed", "holed", 3.0)] {
        for eff in ["0.95", "0.85", "0.7"] {
            for (motion, drag) in [(SLIDE_UP, -20.0), (SLIDE_UP, 20.0), (SLIDE_STEADY, 0.0), (SLIDE_DOWN, 5.0)] {
                let (u, ut) = oracle(&pulley_block(left, right, k, eff, motion, drag), &paths, 4, 31);
                (used, used_t) = (used.max(u), used_t.max(ut));
            }
        }
    }
    assert!(used > 0.0 && used_t > 0.0, "a band that is used: {used} {used_t}");
}

fn beside_routed(alone: bool) -> String {
    let side = r#"
        (body srotor (shape (cylinder-z 4 30)) (attr density 7.85g/cm3))
        (body spul (shape (cylinder-z 20 6)) (attr density 2.7g/cm3))
        (body sholed (shape (subtract (cylinder-z 20 6) (move (cylinder-z 6 10) 12 0 0))) (attr density 7.85g/cm3))
        (assembly (side (b 0))
          (instance m srotor (at (move 0 300 0)) (turn z b) (effort-limits -4000N*mm 4000N*mm))
          (instance mp spul (at (move 0 0 40) (frame-of m)))
          (instance o sholed (at (move 100 300 40)) (turn z b))
          (relate mp o (belt-drive 20 20 100N 0.85)))
        (load sdrag root/d/o (torque 0 0 -500N*mm))"#;
    let spun = format!("(instance d (side {SPIN_UP}))");
    if alone {
        format!(r#"(import "std") (gravity 0 -9.81m/s2 0) (t-span 0 0.2s) {side} (assembly root {spun})"#)
    } else {
        routed("holed", "fanned", "0.85", SLIDE_UP, -20.0).replace("(assembly root (instance a (axis", &format!("{side}\n(assembly root {spun} (instance a (axis"))
    }
}

#[test]
fn a_train_beside_a_routed_belt_keeps_its_own_band() {
    let (both, alone) = (beside_routed(false), beside_routed(true));
    oracle(&both, &["root/d/o", "root/d/m", "root/a/idler", "root/a/cart", "root/a/rotor"], 4, 31);
    let (mb, ma) = (model(&both), model(&alone));
    let lines = |m: &crate::Model| m.couplings().into_iter().find(|c| c.0.starts_with("root/d/mp~root/d/o")).expect("the side belt").1;
    let (lb, la) = (lines(&mb), lines(&ma));
    let mut used = false;
    for j in 0..8 {
        let step = (0.025 * j as f64, 0.025 * (j + 1) as f64);
        let t = 0.5 * (step.0 + step.1);
        let (b, a) = (mb.round_read(t, step).2, ma.round_read(t, step).2);
        for (x, y) in b[lb.clone()].iter().zip(&a[la.clone()]) {
            assert!(x.is_finite() && (x - y).abs() <= 1e-9 * y.abs(), "at t {t}: its band {x} beside the routed belt, {y} alone");
            used |= *y > 0.0;
        }
    }
    assert!(used, "a band to compare");
}

#[test]
fn a_claim_inside_a_routed_belts_unround_idlers_band_is_not_settled() {
    let base = format!("{}\n(def spans (tension root/a/idler root/a/cart/body))\n(def side (reaction root/a/idler (at)))", routed("holed", "disc", "0.85", SLIDE_UP, -20.0));
    for (name, value, unit) in [("tension:root/a/idler~root/a/cart/body.1", "(nth spans 0)", "N"), ("reaction:root/a/idler.fy", "(nth side 1)", "N")] {
        let (fails, holds, peak, band, mass) = edges(&base, &[name]);
        assert!(band > 0.0 && mass > 0.0 && fails < peak - 0.2 * mass && holds > peak + 0.2 * mass, "{name}: {fails} {holds} {peak} {band} {mass}");
        let claim = |limit: f64| {
            let src = format!("{base}\n(require c (value {value} < {limit}{unit}))");
            every_claim_at(&src, &[]).into_iter().find(|x| x.0 == "c").unwrap()
        };
        let margin = 0.05 * mass;
        for limit in [peak - 0.2 * mass, peak + 0.2 * mass, fails + margin, holds - margin] {
            let c = claim(limit);
            assert_eq!(c.1, Status::Unknown, "{name} {limit} ({fails}, {holds}): {c:?}");
        }
        assert_eq!(claim(holds + margin).1, Status::Holds, "{name}");
        assert_eq!(claim(fails - margin).1, Status::Fails, "{name}");
    }
    let m = model(&base);
    let (mut peak, mut band) = (0.0f64, 0.0);
    for w in m.steps((0.0, 0.2)).ends.windows(2) {
        let at = m.over((0.0, 0.2), ink_core::eval::span_mid((w[0], w[1])));
        if at.effort[0].abs() > peak {
            (peak, band) = (at.effort[0].abs(), at.bound[0]);
        }
    }
    assert!(band > 0.0 && band.is_finite() && band < 0.01 * peak, "{peak} {band}");
    let limits = |limit: f64| {
        let src = base.replace("(effort-limits -1e5N*mm 1e5N*mm)", &format!("(effort-limits -{limit}N*mm {limit}N*mm)"));
        every_claim_at(&src, &[]).into_iter().find(|x| x.0 == "effort-limits:root/a/rotor").unwrap()
    };
    let inside = limits(peak + 0.5 * band);
    assert_eq!(inside.1, Status::Unknown, "{peak} {band}: {inside:?}");
    assert_eq!(limits(1.5 * peak).1, Status::Holds);
}
