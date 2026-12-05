use super::bounded::{dense_peak, even, every_moment_inside};
use super::{asserts_at, claims_at_moment, model};
use crate::model::enters;
use ink_lang::claims::Status;

fn gears(eff: &str, motion: &str, load: &str, limit: f64) -> String {
    format!(
        r#"(import "std") (gravity 0 -9.81m/s2 0) (t-span 0 1s)
(fn gear (z) (subtract (extrude-z (involute-gear-2d z 2 20 0) -5 5) (cylinder-z 4 20)))
(body pinion (shape (gear 20)) (attr density 7.85g/cm3))
(body wheel (shape (gear 40)) (attr density 7.85g/cm3))
(body arm (shape (move (box 80 10 6) 40 0 10)) (attr density 2.7g/cm3))
(assembly out (instance w wheel) (instance arm arm))
(assembly (pair (a 0))
  (instance m pinion (at) (turn z a) (effort-limits -{limit:.12}N*mm {limit:.12}N*mm))
  (instance o out (at (move 60 0 0)) (turn z (mesh-turn 20 40 0 a)))
  (relate m o/w (gear-mesh 20 40 2 20 0 {eff})))
(assembly root (instance g (pair {motion})))
(load drag root/g/o (torque 0 0 (* 1N*mm {load})))"#
    )
}

fn train(e1: &str, e2: &str, motion: &str, load: &str, limit: f64) -> String {
    format!(
        r#"(import "std") (gravity 0 -9.81m/s2 0) (t-span 0 1s)
(fn gear (z) (subtract (extrude-z (involute-gear-2d z 2 20 0) -5 5) (cylinder-z 4 20)))
(body pinion (shape (gear 20)) (attr density 7.85g/cm3))
(body wheel (shape (gear 40)) (attr density 7.85g/cm3))
(body arm (shape (move (box 80 10 6) 40 0 10)) (attr density 2.7g/cm3))
(assembly idle (instance w wheel) (instance p pinion (at (move 0 0 20))))
(assembly out (instance w wheel) (instance arm arm (at (move 0 0 10))))
(assembly (two (a 0))
  (instance m pinion (at) (turn z a) (effort-limits -{limit:.12}N*mm {limit:.12}N*mm))
  (instance i idle (at (move 60 0 0)) (turn z (mesh-turn 20 40 0 a)))
  (instance o out (at (move 60 60 20)) (turn z (mesh-turn 20 40 90 (mesh-turn 20 40 0 a))))
  (relate m i/w (gear-mesh 20 40 2 20 0 {e1}))
  (relate i/p o/w (gear-mesh 20 40 2 20 0 {e2})))
(assembly root (instance g (two {motion})))
(load drag root/g/o (torque 0 0 (* 1N*mm {load})))"#
    )
}

fn belt(t0: &str, eff: &str, motion: &str, load: &str, limit: f64) -> String {
    format!(
        r#"(import "std") (gravity 0 -9.81m/s2 0) (t-span 0 1s)
(body rotor (shape (cylinder-z 4 30)) (attr density 7.85g/cm3))
(body small (shape (cylinder-z 10 6)) (attr density 2.7g/cm3))
(body big (shape (cylinder-z 20 6)) (attr density 2.7g/cm3))
(body arm (shape (move (box 80 10 6) 40 0 10)) (attr density 2.7g/cm3))
(assembly motor (instance rotor rotor) (instance pulley small (at (move 0 0 40))))
(assembly spindle (instance pulley big (at (move 0 0 40))) (instance arm arm (at (move 0 0 50))))
(assembly (drive (a 0))
  (instance m motor (at) (turn z a) (effort-limits -{limit:.12}N*mm {limit:.12}N*mm))
  (instance s spindle (at (move 100 0 0)) (turn z (* 0.5 a)))
  (relate m/pulley s/pulley (belt-drive 10 20 {t0} {eff})))
(assembly root (instance d (drive {motion})))
(load drag root/d/s (torque 0 0 (* 1N*mm {load})))"#
    )
}

fn screw(eff: &str, motion: &str, push: &str, limit: f64) -> String {
    format!(
        r#"(import "std") (gravity 0 0 -9.81m/s2) (t-span 0 1s)
(body rotor (shape (cylinder-z 4 30)) (attr density 7.85g/cm3))
(body block (shape (box 40 40 20)) (attr density 2.7g/cm3))
(assembly (lift (a 0))
  (instance rotor rotor (at) (turn z a) (effort-limits -{limit:.12}N*mm {limit:.12}N*mm))
  (instance c block (at (move 0 0 100)) (slide z (* 8 (/ a 360))))
  (relate rotor c (lead-screw 8 {eff})))
(assembly root (instance l (lift {motion})))
(load push root/l/c (force 0 0 (* 1N {push})))"#
    )
}

const MOTIONS: [&str; 4] = ["(* 360 (/ t 1s))", "(* 360 (/ t 1s) (/ t 1s))", "(* 120 (sin (* 540deg/s t)))", "(* 40 (sin (* 1500deg/s t)))"];

const LOADS: [&str; 4] = ["0", "-300", "(* 400 (sin (* 700deg/s t)))", "(+ 100 (* 800 (max 0 (- 1 (* 100 (abs (- (/ t 1s) 0.437)))))))"];

const PAIRS: [(usize, usize); 6] = [(0, 2), (1, 3), (2, 0), (2, 1), (2, 2), (3, 2)];

fn inside(src: &str, crossings: &[f64]) {
    let mut m = model(src);
    m.bounded(0).unwrap_or_else(|why| panic!("not bounded: {why}\n{src}"));
    every_moment_inside(&mut m, 0, (0.0, 1.0), 200);
    let mut times: Vec<f64> = crossings.to_vec();
    for s in even((0.0, 1.0), 24) {
        times.extend(even(s, 32).into_iter().map(|x| x.0));
    }
    for s in even((0.0, 1.0), 24) {
        let (b, _) = m.effort_bound(0, s).unwrap();
        for &t in times.iter().filter(|&&t| s.0 <= t && t <= s.1) {
            let e = m.at_once(t).effort[0];
            assert!(b.contains(e), "t {t} in {s:?}: {e} outside {b:?}\n{src}");
        }
    }
}

fn crossings() -> Vec<f64> {
    let mut out = Vec::new();
    for k in 1..=3 {
        out.push((90.0 + 180.0 * (k - 1) as f64) / 540.0);
        out.push(180.0 * k as f64 / 700.0);
    }
    out.extend((1..=9).map(|k| (90.0 + 180.0 * (k - 1) as f64) / 1500.0));
    out
}

#[test]
fn a_meshs_effort_is_inside_its_bounds_driving_and_driven_back() {
    for eff in ["0.98", "0.85", "0.7"] {
        for (motion, load) in PAIRS {
            inside(&gears(eff, MOTIONS[motion], LOADS[load], 1e6), &crossings());
        }
    }
}

#[test]
fn two_stages_efforts_are_inside_their_bounds() {
    for (e1, e2) in [("0.98", "0.9"), ("0.7", "0.85")] {
        for (motion, load) in PAIRS {
            inside(&train(e1, e2, MOTIONS[motion], LOADS[load], 1e6), &crossings());
        }
    }
}

#[test]
fn a_belts_effort_is_inside_its_bounds_tight_slack_or_held() {
    for t0 in ["100N", "2N", "(held 40N)"] {
        for (eff, pairs) in [("0.98", &PAIRS[..3]), ("0.85 0.7", &PAIRS[3..])] {
            for &(motion, load) in pairs {
                inside(&belt(t0, eff, MOTIONS[motion], LOADS[load], 1e6), &crossings());
            }
        }
    }
}

#[test]
fn a_screws_effort_is_inside_its_bounds_lifting_lowering_and_self_locking() {
    let pushes = ["0", "-10", "(* 10 (sin (* 700deg/s t)))", "(* 10 (max 0 (- 1 (* 100 (abs (- (/ t 1s) 0.437))))))"];
    for eff in ["0.4 0.3", "0.35", "0.9"] {
        for (motion, push) in PAIRS {
            inside(&screw(eff, MOTIONS[motion], pushes[push], 1e6), &crossings());
        }
    }
}

fn claim(src: &str, name: &str) -> (Status, String) {
    let c = asserts_at(src, &[]).into_iter().find(|x| x.name == name).unwrap_or_else(|| panic!("no claim {name}")).check;
    (c.status, c.motion.and_then(|m| m.basis).unwrap_or_default())
}

#[test]
fn a_claim_within_one_percent_of_its_peak_through_couplings_is_proven() {
    let rigs: [(&dyn Fn(f64) -> String, &str); 3] = [
        (&|l| gears("0.85", MOTIONS[2], LOADS[2], l), "effort-limits:root/g/m"),
        (&|l| belt("40N", "0.9 0.8", MOTIONS[2], LOADS[2], l), "effort-limits:root/d/m"),
        (&|l| screw("0.4 0.3", MOTIONS[2], "(* 10 (sin (* 700deg/s t)))", l), "effort-limits:root/l/rotor"),
    ];
    for (src, name) in rigs {
        let peak = dense_peak(&model(&src(1e6)), 0, (0.0, 1.0), 4000);
        let (over, basis) = claim(&src(1.01 * peak), name);
        assert_eq!(over, Status::Holds, "{name} at 1% over its peak {peak}: {basis}");
        assert!(basis.contains("within its limits at every moment of the span"), "{basis}");
        assert_eq!(claim(&src(0.99 * peak), name).0, Status::Fails, "{name} at 1% under its peak {peak}");
    }
}

#[test]
fn a_ripples_crest_through_a_mesh_fails_a_rating_its_moments_clear() {
    let src = |l: f64| gears("0.85", MOTIONS[0], "(+ 1000 (* 0.001 (sin (* 32 180deg/s t))))", l).replace("(gravity 0 -9.81m/s2 0)", "(gravity 0 0 0)");
    let k = model(&src(1e6)).at_once(0.0).effort[0].abs();
    assert!((k - 500.0 / 0.85).abs() < 1e-6, "the drag over the mesh's ratio and efficiency: {k}");
    for (rating, want) in [(1.0000005, Status::Fails), (1.03, Status::Holds), (0.99, Status::Fails)] {
        let (status, basis) = claim(&src(k * rating), "effort-limits:root/g/m");
        assert_eq!(status, want, "{rating}: {basis}");
    }
}

#[test]
fn a_carriers_mesh_and_an_unknown_loss_are_read_at_their_moments() {
    let planet = r#"(import "std") (gravity 0 0 0) (t-span 0 1s)
        (fn gear (z) (subtract (extrude-z (involute-gear-2d z 2 20 0) -5 5) (cylinder-z 4 20)))
        (body sun (shape (gear 20)) (attr density 7.85g/cm3))
        (body planet (shape (gear 20)) (attr density 7.85g/cm3))
        (body ring (shape (max (extrude-z (involute-gear-2d -60 2 20 0) -5 5) (cylinder-z 70 10))) (attr density 7.85g/cm3))
        (body arm (shape (move (box 60 8 4) 20 0 -10)) (attr density 2.7g/cm3))
        (assembly (pg (a 0))
          (instance s sun (at) (turn z a) (effort-limits -5000N*mm 5000N*mm))
          (instance r ring (at))
          (instance k arm (at) (turn z (/ a 4)))
          (instance p planet (at (move 40 0 0) (frame-of k)) (turn z (mesh-turn 20 20 0 (* 0.75 a))))
          (relate s p (gear-mesh 20 20 2 20 0 0.9))
          (relate p r (gear-mesh 20 -60 2 20 0 0.9)))
        (assembly root (instance g (pg (* 360 (/ t 1s)))))
        (load drag root/g/k (torque 0 0 -400N*mm))"#;
    let why = model(planet).bounded(0).err().expect("a planet's mesh is not bounded");
    assert!(why.contains("lines move") || why.contains("rides a joint another carries"), "{why}");
    let (status, basis) = claim(planet, "effort-limits:root/g/s");
    assert_eq!(status, Status::Holds, "{basis}");
    assert!(basis.contains("this effort is not bounded between its moments"), "{basis}");
    let lossless = gears("", MOTIONS[0], LOADS[1], 1e6);
    let why = model(&lossless).bounded(0).err().expect("no efficiency given");
    assert!(why.contains("gives no efficiency"), "{why}");
}

#[test]
fn a_screws_ripple_is_decided_through_its_thread() {
    let src = |rating: f64| screw("0.4 0.3", "(* 360 (/ t 1s))", "(neg (+ 10 (* 0.00001 (sin (* 32 180deg/s t)))))", rating).replace("(gravity 0 0 -9.81m/s2)", "(gravity 0 0 0)");
    let k = model(&src(1e6)).at_once(0.0).effort[0].abs() / 10.0;
    for (rating, want) in [(10.000005, Status::Fails), (10.3, Status::Holds), (9.9, Status::Fails)] {
        let (status, basis) = claim(&src(k * rating), "effort-limits:root/l/rotor");
        assert_eq!(status, want, "{rating}: {basis}");
        if want == Status::Holds {
            assert!(basis.contains("within its limits at every moment of the span"), "{basis}");
        }
    }
}

#[test]
fn a_rack_and_a_tilted_mesh_are_inside_their_bounds() {
    let rack = |eff: &str, motion: &str, load: &str| {
        format!(
            r#"(import "std") (gravity 2m/s2 -9m/s2 3m/s2) (t-span 0 1s)
(body pinion (shape (subtract (extrude-z (involute-gear-2d 20 1 20 0) -4 4) (cylinder-z 2 20))) (attr density 7.85g/cm3))
(body rack (shape (max (extrude-z (involute-rack-2d 1 20 0) -4 4) (slab-x -60 60) (- -4 y))) (attr density 7.85g/cm3))
(body weight (shape (move (box 20 20 20) 0 -20 0)) (attr density 7.85g/cm3))
(assembly slider (instance r rack) (instance w weight))
(assembly (pair (a 0))
  (instance p pinion (at (move 0 10 0)) (turn z a) (effort-limits -1e6N*mm 1e6N*mm))
  (instance r slider (at) (slide x (* (/ (* pi 20) 360) a)))
  (relate p r/r (rack-mesh 20 1 20 0 {eff})))
(assembly root (instance g (pair {motion}) (at (rot-x 30) (rot-y 20))))
(load drag root/g/r (force (* 1N {load}) 0 0))"#
        )
    };
    for eff in ["0.98", "0.8"] {
        for motion in MOTIONS {
            for load in ["0", "(* 40 (sin (* 700deg/s t)))"] {
                inside(&rack(eff, motion, load), &crossings());
            }
        }
    }
    for motion in MOTIONS {
        let tilted = gears("0.85", motion, LOADS[2], 1e6)
            .replace("(gravity 0 -9.81m/s2 0)", "(gravity 1m/s2 -9m/s2 2m/s2)")
            .replace(&format!("(pair {motion})))"), &format!("(pair {motion}) (at (rot-x 35) (rot-z 10))))"));
        inside(&tilted, &crossings());
    }
}

fn counter(eff: &str) -> String {
    format!(
        r#"(import "std") (gravity 0 -9.81m/s2 0) (t-span 0 1s)
(body rotor (shape (cylinder-z 4 30)) (attr density 7.85g/cm3))
(body small (shape (cylinder-z 10 6)) (attr density 2.7g/cm3))
(body big (shape (cylinder-z 20 6)) (attr density 2.7g/cm3))
(body lump (shape (move (box 30 30 30) 60 0 0)) (attr density 20g/cm3))
(assembly motor (instance rotor rotor) (instance pulley small (at (move 0 0 40))))
(assembly (spindle (a 0)) (instance pulley big (at (move 0 0 40))) (instance l lump (at (move 0 0 60)) (turn z (* -0.5 a))))
(assembly (drive (a 0))
  (instance m motor (at) (turn z a) (effort-limits -1e9N*mm 1e9N*mm))
  (instance s (spindle a) (at (move 100 0 0)) (turn z (* 0.5 a)))
  (relate m/pulley s/pulley (belt-drive 10 20 50N {eff})))
(assembly root (instance d (drive (* 360 (/ t 1s)))))"#
    )
}

#[test]
fn what_a_balances_masses_move_the_friction_by_is_in_the_band() {
    for eff in ["0.5 0.4", "0.9 0.7"] {
        inside(&counter(eff), &[]);
    }
}

#[test]
fn a_moments_mass_band_holds_what_a_balances_masses_move_the_friction_by() {
    let mut m = model(&counter("0.5 0.4"));
    let base = m.at_once(0.0);
    assert!(base.mass[0] > 0.02, "expected lump's measure to move friction band: {}", base.mass[0]);
    for j in 0..m.mass_source_count() {
        for by in [1.0, -1.0] {
            m.move_source(j, by);
            let e = m.at_once(0.0).effort[0];
            m.move_source(j, -by);
            assert!((e - base.effort[0]).abs() <= base.mass[0], "source {j} at {by}: {e} against {} +- {}", base.effort[0], base.mass[0]);
        }
    }
    let at_limit = |limit: f64| counter("0.5 0.4").replace("-1e9N*mm 1e9N*mm", &format!("-{limit:.12}N*mm {limit:.12}N*mm"));
    let e0 = base.effort[0].abs();
    let b0 = base.mass[0];
    assert_eq!(claim(&at_limit(e0 + 0.5 * b0), "effort-limits:root/d/m").0, Status::Unknown, "just above effort inside mass band");
    assert_eq!(claim(&at_limit(e0 - 0.5 * b0), "effort-limits:root/d/m").0, Status::Unknown, "just below effort inside mass band");
    assert_eq!(claim(&at_limit(e0 - 2.0 * b0), "effort-limits:root/d/m").0, Status::Fails, "below effort past mass band");
}

const ROUTED_LUMP: &str = r#"(import "std") (gravity 0 -9.81m/s2 0) (t-span 0 0.2s)
(def R (/ 40 pi))
(body cart (shape (box 40 30 20)) (attr density 1.27g/cm3))
(body disc (shape (cylinder-z 12 10)) (attr density 2.7g/cm3))
(body lump (shape (move (box 30 30 30) 60 0 0)) (attr density 20g/cm3))
(assembly (idler (s 300))
  (instance w disc)
  (instance l lump (at (move 0 0 30)) (turn z (neg (rad->deg (/ s R))))))
(assembly (axis (s 300))
  (instance cart cart (at) (slide x s))
  (instance rotor disc (at) (turn z (rad->deg (/ s R))) (effort-limits -1e9N*mm 1e9N*mm))
  (instance idler (idler s) (at (move 600 0 0)) (turn z (rad->deg (/ s R))))
  (relate rotor idler/w (belt-span (vec (vec 0 R 0) (vec 600 R 0)) 50N 0.7))
  (relate idler/w cart (belt-span (vec (vec 600 (neg R) 0) (vec (+ s 5) (neg R) 0)) 50N 0.7))
  (relate cart rotor (belt-span (vec (vec (- s 5) (neg R) 0) (vec 0 (neg R) 0)) 50N 0.7)))
(assembly root (instance a (axis (+ 100 (* 3000 (/ t 1s) (/ t 1s))))))
(load drag root/a/cart (force -20N 0 0))"#;

fn sweep_moment_mass(name: &str, src: &str, times: &[f64], draws: usize) {
    let mut m = model(src);
    let ns = m.mass_source_count();
    let mut seed = 0x517c_c1b7_2722_0a95u64;
    let mut next_f64 = || -> f64 {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        ((seed >> 11) as f64 / (1u64 << 53) as f64) * 2.0 - 1.0
    };
    for &t in times {
        let base = m.at_once(t);
        assert!(base.coupling.is_none(), "t {t}: {:?}", base.coupling);
        let b = base.mass[0];
        assert!(!b.is_nan() && b >= 0.0, "t {t}: invalid mass band {b}");
        let ulp = 16.0 * f64::EPSILON * base.effort[0].abs();
        let mut up_signs = vec![0.0; ns];
        let mut dn_signs = vec![0.0; ns];
        for j in 0..ns {
            let mut best_up = (0.0f64, 0.0f64);
            let mut best_dn = (0.0f64, 0.0f64);
            for by in [1.0, -1.0] {
                m.move_source(j, by);
                let e = m.at_once(t).effort[0];
                m.move_source(j, -by);
                let d = e - base.effort[0];
                assert!(d.abs() <= b + ulp, "{name} t {t} source {j} at {by}: {e} vs {} +- {b} (diff {d})", base.effort[0]);
                if d > best_up.0 {
                    best_up = (d, by);
                }
                if d < best_dn.0 {
                    best_dn = (d, by);
                }
            }
            up_signs[j] = best_up.1;
            dn_signs[j] = best_dn.1;
        }
        for (label, signs) in [("all-up", &up_signs), ("all-down", &dn_signs)] {
            for (j, &s) in signs.iter().enumerate().filter(|&(_, &s)| s != 0.0) {
                m.move_source(j, s);
            }
            let e = m.at_once(t).effort[0];
            for (j, &s) in signs.iter().enumerate().filter(|&(_, &s)| s != 0.0) {
                m.move_source(j, -s);
            }
            let d = (e - base.effort[0]).abs();
            assert!(d <= b + ulp, "{name} t {t} corner {label}: {e} vs {} +- {b} (diff {d}, over {}, noise {})", base.effort[0], d - b, base.rounding(0));
        }
        for draw in 0..draws {
            let signs: Vec<f64> = (0..ns)
                .map(|_| {
                    let r = next_f64();
                    if draw % 2 == 0 { r.signum() } else { r }
                })
                .collect();
            for (j, &s) in signs.iter().enumerate() {
                m.move_source(j, s);
            }
            let e = m.at_once(t).effort[0];
            for (j, &s) in signs.iter().enumerate() {
                m.move_source(j, -s);
            }
            let d = (e - base.effort[0]).abs();
            assert!(d <= b + ulp, "{name} t {t} draw {draw}: {e} vs {} +- {b} (diff {d})", base.effort[0]);
        }
    }
}

#[test]
fn a_moments_mass_band_holds_across_all_coupling_kinds_and_random_draws() {
    let two_stage_lumps = r#"(import "std") (gravity 0 -9.81m/s2 0) (t-span 0 1s)
(fn gear (z) (subtract (extrude-z (involute-gear-2d z 2 20 0) -5 5) (cylinder-z 4 20)))
(body pinion (shape (gear 20)) (attr density 7.85g/cm3))
(body wheel (shape (gear 40)) (attr density 7.85g/cm3))
(body lump (shape (move (box 30 30 30) 60 0 0)) (attr density 20g/cm3))
(assembly (idle (a 0))
  (instance w wheel)
  (instance p pinion (at (move 0 0 20)))
  (instance l lump (at (move 0 0 -30)) (turn z (neg (mesh-turn 20 40 0 a)))))
(assembly (out (a 0))
  (instance w wheel)
  (instance l lump (at (move 0 0 30)) (turn z (neg (mesh-turn 20 40 90 (mesh-turn 20 40 0 a))))))
(assembly (two (a 0))
  (instance m pinion (at) (turn z a) (effort-limits -1e9N*mm 1e9N*mm))
  (instance i (idle a) (at (move 60 0 0)) (turn z (mesh-turn 20 40 0 a)))
  (instance o (out a) (at (move 60 60 20)) (turn z (mesh-turn 20 40 90 (mesh-turn 20 40 0 a))))
  (relate m i/w (gear-mesh 20 40 2 20 0 0.7))
  (relate i/p o/w (gear-mesh 20 40 2 20 0 0.8)))
(assembly root (instance g (two (* 120 (sin (* 540deg/s t))))))
(load drag root/g/o/w (torque 0 0 (* 1N*mm (* 200 (sin (* 700deg/s t))))))"#;
    sweep_moment_mass("two_stage_lumps", two_stage_lumps, &[0.0, 0.2, 0.45, 0.7], 24);

    let planetary = |e: f64| {
        format!(
            r#"(import "std") (gravity 0 -9.81m/s2 0) (t-span 0 1s)
(fn gear (z) (subtract (extrude-z (involute-gear-2d z 2 20 0) -5 5) (cylinder-z 4 20)))
(body sun (shape (gear 20)) (attr density 7.85g/cm3))
(body planet (shape (gear 20)) (attr density 7.85g/cm3))
(body ring (shape (max (extrude-z (involute-gear-2d -60 2 20 0) -5 5) (cylinder-z 70 10))) (attr density 7.85g/cm3))
(body arm (shape (move (box 60 8 4) 20 0 -10)) (attr density 2.7g/cm3))
(body lump (shape (move (box 30 30 30) 60 0 0)) (attr density 20g/cm3))
(assembly (carrier (a 0))
  (instance arm arm)
  (instance l lump (at (move 0 0 -40)) (turn z (/ (neg a) 4))))
(assembly (pg (a 0))
  (instance s sun (at) (turn z a) (effort-limits -1e9N*mm 1e9N*mm))
  (instance r ring (at))
  (instance k (carrier a) (at) (turn z (/ a 4)))
  (instance p planet (at (move 40 0 0) (frame-of k)) (turn z (mesh-turn 20 20 0 (* 0.75 a))))
  (relate s p (gear-mesh 20 20 2 20 0 {e}))
  (relate p r (gear-mesh 20 -60 2 20 0 {e})))
(assembly root (instance g (pg (* 360 (/ t 1s)))))
(load drag root/g/k/arm (torque 0 0 -400N*mm))"#
        )
    };
    sweep_moment_mass("planetary(0.85)", &planetary(0.85), &[0.0, 0.25, 0.6], 24);
    sweep_moment_mass("planetary(0.25)", &planetary(0.25), &[0.1], 24);
    let cancel = -4.0 * model(&planetary(1.0).replace("-400N*mm", "0N*mm")).at_once(0.1).sites[0].held;
    let reversing = model(&planetary(0.25).replace("-400N*mm", &format!("{cancel:.12}N*mm"))).at_once(0.1);
    assert!(reversing.mass[0].is_infinite(), "expected an infinite band where the frictions' loop is not bounded: {}", reversing.mass[0]);

    sweep_moment_mass("routed_lump", ROUTED_LUMP, &[0.0, 0.05, 0.15], 24);

    let pulley_block_lump = r#"(import "std") (gravity 0 -9.81m/s2 0) (t-span 0 0.2s)
(def R (/ 40 pi))
(body cart (shape (box 60 30 10)) (attr density 1.27g/cm3))
(body disc (shape (cylinder-z 12 10)) (attr density 2.7g/cm3))
(body lump (shape (move (box 25 25 25) 50 0 0)) (attr density 20g/cm3))
(body clamp (shape (box 10 10 10)) (attr density 2.7g/cm3))
(assembly (idler (s 200))
  (instance w disc)
  (instance l lump (at (move 0 0 30)) (turn z (rad->deg (/ s R)))))
(assembly (block (s 200))
  (instance cart cart (at (move 0 (* -2 R) -20)) (slide x s))
  (instance rotor disc (at) (turn z (rad->deg (/ (* 2 s) R))) (effort-limits -1e9N*mm 1e9N*mm))
  (instance end disc (at (move 600 0 0)) (turn z (rad->deg (/ (* 2 s) R))))
  (instance il (idler s) (at (move -10 0 20) (frame-of cart)) (turn z (rad->deg (/ (neg s) R))))
  (instance ir disc (at (move 10 0 20) (frame-of cart)) (turn z (rad->deg (/ (neg s) R))))
  (instance lc clamp (at (move -100 (* -3 R) 0)))
  (instance rc clamp (at (move 700 (* -3 R) 0)))
  (relate rotor end (belt-span (vec (vec 0 R 0) (vec 600 R 0)) 50N 0.8))
  (relate end ir (belt-span (vec (vec 600 (neg R) 0) (vec (+ s 10) (neg R) 0)) 50N 0.8))
  (relate ir rc (belt-span (vec (vec (+ s 10) (* -3 R) 0) (vec 700 (* -3 R) 0)) 50N 0.8))
  (relate lc il/w (belt-span (vec (vec -100 (* -3 R) 0) (vec (- s 10) (* -3 R) 0)) 50N 0.8))
  (relate il/w rotor (belt-span (vec (vec (- s 10) (neg R) 0) (vec 0 (neg R) 0)) 50N 0.8)))
(assembly root (instance b (block (+ 100 (* 3000 (/ t 1s) (/ t 1s))))))
(load drag root/b/cart (force -20N 0 0))"#;
    sweep_moment_mass("pulley_block_lump", pulley_block_lump, &[0.0, 0.05, 0.15], 24);

    let screw_lump = r#"(import "std") (gravity 0 0 -9.81m/s2) (t-span 0 1s)
(body rotor (shape (cylinder-z 4 30)) (attr density 7.85g/cm3))
(body block (shape (box 40 40 20)) (attr density 2.7g/cm3))
(body lump (shape (box 30 30 30)) (attr density 20g/cm3))
(assembly (nut (a 0))
  (instance b block)
  (instance l lump (at (move 0 0 40)) (slide z (* -8 (/ a 360)))))
(assembly (lift (a 0))
  (instance rotor rotor (at) (turn z a) (effort-limits -1e9N*mm 1e9N*mm))
  (instance c (nut a) (at (move 0 0 100)) (slide z (* 8 (/ a 360))))
  (relate rotor c/b (lead-screw 8 0.4 -0.5)))
(assembly root (instance l (lift (* 120 (sin (* 540deg/s t))))))
(load push root/l/c/b (force 0 0 (* 1N (* 10 (sin (* 700deg/s t))))))"#;
    sweep_moment_mass("screw_lump", screw_lump, &[0.0, 0.15, 0.3, 0.55], 24);
}

#[test]
fn a_moments_mass_band_holds_across_power_flow_reversal() {
    let base_held = model(&counter("0.5 0.4")).at_once(0.0).sites[1].held;
    for offset in [-0.01, -0.001, 0.0, 0.001, 0.01] {
        let cancel = base_held + offset;
        let src = format!("{}\n(load bal root/d/s/pulley (torque 0 0 {cancel:.12}N*mm))", counter("0.5 0.4"));
        sweep_moment_mass("counter_reversal", &src, &[0.0], 32);
    }
    let mut m = model(&format!("{}\n(load bal root/d/s/pulley (torque 0 0 {:.12}N*mm))", counter("0.5 0.4"), base_held - 0.005));
    let before = m.at_once(0.0);
    let flipped = (0..m.mass_source_count()).any(|j| {
        [1.0, -1.0].into_iter().any(|by| {
            m.move_source(j, by);
            let after = m.at_once(0.0);
            m.move_source(j, -by);
            enters(before.sites[0].total, before.sites[0].rate) != enters(after.sites[0].total, after.sites[0].rate)
        })
    });
    assert!(flipped, "expected mass perturbation to flip power-flow direction across 0");

    let base_screw = r#"(import "std") (gravity 0 0 -9.81m/s2) (t-span 0 1s)
(body rotor (shape (cylinder-z 4 30)) (attr density 7.85g/cm3))
(body block (shape (box 40 40 20)) (attr density 2.7g/cm3))
(body lump (shape (box 30 30 30)) (attr density 20g/cm3))
(assembly (nut (a 0))
  (instance b block)
  (instance l lump (at (move 0 0 40)) (slide z (* -8 (/ a 360)))))
(assembly (lift (a 0))
  (instance rotor rotor (at) (turn z a) (effort-limits -1e9N*mm 1e9N*mm))
  (instance c (nut a) (at (move 0 0 100)) (slide z (* 8 (/ a 360))))
  (relate rotor c/b (lead-screw 8 0.4 -0.5)))
(assembly root (instance l (lift (* 360 (/ t 1s)))))"#;
    let base_thrust = model(base_screw).at_once(0.0).sites[1].held;
    for offset in [-1e-4, 0.0, 1e-4] {
        let src = format!("{base_screw}\n(load bal root/l/c/b (force 0 0 {:.12}N))", base_thrust + offset);
        sweep_moment_mass("screw_reversal", &src, &[0.0], 32);
    }
}

#[test]
fn a_trains_gains_near_a_stage_turning_back_are_exact() {
    let src = r#"(import "std") (gravity 0 0 -9.81m/s2) (t-span 0 1s)
(body pinion (shape (cylinder-z 20 10)) (attr density 7.85g/cm3))
(body wheel (shape (cylinder-z 40 10)) (attr density 7.85g/cm3))
(body pul (shape (cylinder-z 12 6)) (attr density 2.7g/cm3))
(body pul2 (shape (cylinder-z 30 6)) (attr density 2.7g/cm3))
(body arm (shape (move (box 80 10 6) 40 0 10)) (attr density 2.7g/cm3))
(assembly idle (instance w wheel) (instance p pinion (at (move 0 0 20))) (instance arm arm (at (move 0 0 -20))))
(assembly mid (instance w wheel (at (move 0 0 20))) (instance q pul (at (move 0 0 40))))
(assembly out (instance q pul2 (at (move 0 0 40))) (instance arm arm (at (move 0 0 50))))
(assembly (three (a 0))
  (instance m pinion (at) (turn z a) (effort-limits -1e9N*mm 1e9N*mm))
  (instance i idle (at (move 60 0 0)) (turn z (mesh-turn 20 40 0 a)))
  (instance j mid (at (move 60 60 0)) (turn z (mesh-turn 20 40 90 (mesh-turn 20 40 0 a))))
  (instance o out (at (move 60 160 0)) (turn z (* 0.4 (mesh-turn 20 40 90 (mesh-turn 20 40 0 a)))))
  (relate m i/w (gear-mesh 20 40 2 20 0 0.85))
  (relate i/p j/w (gear-mesh 20 40 2 20 0 0.98))
  (relate j/q o/q (belt-drive 12 30 100N 0.98)))
(assembly root (instance g (three (* 7000 (sin (* 900deg/s t)))) (at (rot-x 35) (rot-z 10))))
(load d2 root/g/j (torque 0 0 (* 1N*mm (* 50000 (cos (* 200deg/s t))))))
(load d3 root/g/o (torque 0 0 (* 1N*mm (+ 100 (* 800 (max 0 (- 1 (* 100 (abs (- (/ t 1s) 0.437))))))))))"#;
    let m = model(src);
    for w in [1e-9, 1e-6, 1e-3] {
        let s = (0.5328590322907949, 0.5328590322907949 + w);
        let (b, _) = m.effort_bound(0, s).unwrap();
        for t in even(s, 64).into_iter().map(|x| x.0).chain([s.1]) {
            let e = m.at_once(t).effort[0];
            assert!(b.contains(e), "t {t} in {s:?}: {e} outside {b:?}");
        }
    }
}

#[test]
fn a_one_way_line_without_a_tightening_mode_is_not_bounded() {
    let hoist = r#"(import "std") (gravity 0 -9.81m/s2 0) (t-span 0 1s)
(body drum (shape (cylinder-z 10 10)) (attr density 7.85g/cm3))
(body block (shape (box 20 20 20)) (attr density 7.85g/cm3))
(assembly (hoist (a 0))
  (instance d drum (at) (turn z a) (effort-limits -1e9N*mm 1e9N*mm))
  (instance b block (at (move 10 -50 0)) (slide y (* 10 (/ (* a pi) 180))))
  (relate d b (lambda (fa fb sa sb) (relation hoist (couple (vec (vec (vec 10 -50 0) (vec 0 1 0))) 0 0.9)))))
(assembly root (instance h (hoist (* 1153.46326825 (sin (* 400deg/s t))))))
(load kick root/h/d (torque 0 0 (* 200N*mm (sin (* 130deg/s (+ t 0.3s))))))"#;
    let m = model(hoist);
    assert!(m.at_once(0.0).coupling.is_none(), "taut at t = 0");
    let pushed = m.at_once(0.225).coupling.expect("pushes at the crest");
    assert!(pushed.contains("to push"), "{pushed}");
    let why = m.bounded(0).err().expect("one-way line must not be bounded over a step");
    assert!(why.contains("one-way line") && why.contains("tightening mode"), "{why}");
    let (_status, basis) = claim(hoist, "effort-limits:root/h/d");
    assert!(!basis.contains("within its limits at every moment of the span"), "{basis}");
    assert!(basis.contains("this effort is not bounded between its moments"), "{basis}");

    let span = r#"(import "std") (gravity 0 -9.81m/s2 0) (t-span 0 1s)
(body drum (shape (cylinder-z 10 10)) (attr density 7.85g/cm3))
(body block (shape (box 20 20 20)) (attr density 7.85g/cm3))
(assembly (hoist (a 0))
  (instance d drum (at) (turn z a) (effort-limits -1e9N*mm 1e9N*mm))
  (instance b block (at (move 10 -50 0)) (slide y (* 10 (/ (* a pi) 180))))
  (relate d b (belt-span (vec (vec 10 0 0) (vec 10 -50 0)) 0N 0.9)))
(assembly root (instance h (hoist (* 30 (sin (* 180deg/s t))))))"#;
    let why = model(span).bounded(0).err().expect("standalone belt-span must not be bounded over a step");
    assert!(why.contains("one-way line") && why.contains("tightening mode"), "{why}");
}

#[test]
fn overdetermined_passive_balances_are_not_bounded() {
    let src = r#"(import "std") (gravity 0 -9.81m/s2 0) (t-span 0 1s)
(body rotor (shape (cylinder-z 4 30)) (attr density 7.85g/cm3))
(body small (shape (cylinder-z 10 6)) (attr density 2.7g/cm3))
(body big (shape (cylinder-z 20 6)) (attr density 2.7g/cm3))
(assembly motor (instance rotor rotor) (instance pulley small (at (move 0 0 40))))
(assembly spindle (instance pulley big (at (move 0 0 40))))
(assembly (holder (a 0))
  (instance s spindle (at) (turn z (* 0.5 a))))
(assembly (drive (a 0))
  (instance m motor (at) (turn z a) (effort-limits -1e9N*mm 1e9N*mm))
  (instance h (holder a) (at (move 100 0 0)) (slide z 0))
  (relate m/pulley h/s/pulley (belt-drive 10 20 40N 0.9)))
(assembly root (instance d (drive (* 180 (sin (* 360deg/s t))))))
(load axial root/d/h/s (force 0 0 (* 10N (sin (* 360deg/s t)))))"#;
    let m = model(src);
    assert!(m.at_once(0.0).coupling.is_none(), "balanced at t = 0");
    let unmet = m.at_once(0.25).coupling.expect("unmet axial balance at t = 0.25");
    assert!(unmet.contains("not met"), "{unmet}");
    let why = m.bounded(0).err().expect("overdetermined balances must not be bounded over a step");
    assert!(why.contains("overdetermined"), "{why}");
    let (status, basis) = claim(src, "effort-limits:root/d/m");
    assert_eq!(status, Status::Unknown, "{basis}");
    assert!(!basis.contains("within its limits at every moment of the span"), "{basis}");
}

#[test]
fn a_moments_mass_band_holds_a_high_pretensions_rounding() {
    let tight = model(&counter("0.5 0.4")).at_once(0.0).mass[0];
    assert!((tight - 0.02848036846365167).abs() < 1e-9, "50 N: {tight}");
    for (p, limit, falsely) in [("1e13N", 158.94392768, Status::Holds), ("1e14N", 159.0, Status::Fails)] {
        let src = counter("0.5 0.4").replace("50N", p);
        let mut m = model(&src);
        for t in [0.0, 0.25, 0.5, 0.75] {
            let base = m.at_once(t);
            assert!(base.mass[0].is_finite() && base.mass[0] > tight, "{p} t {t}: {}", base.mass[0]);
            for j in 0..m.mass_source_count() {
                for by in [1.0, -1.0, 0.5, -0.5, 0.1] {
                    m.move_source(j, by);
                    let e = m.at_once(t).effort[0];
                    m.move_source(j, -by);
                    assert!((e - base.effort[0]).abs() <= base.mass[0], "{p} t {t} source {j} at {by}: {e} against {} +- {}", base.effort[0], base.mass[0]);
                }
            }
        }
        let rated = src.replace("-1e9N*mm 1e9N*mm", &format!("-{limit}N*mm {limit}N*mm"));
        let (status, _) = claim(&rated, "effort-limits:root/d/m");
        assert!(status != falsely, "{p} rated {limit}: {status:?}");
        assert_eq!(status, Status::Unknown, "{p} rated {limit}");
    }
}

#[test]
fn a_routed_belts_band_holds_at_a_high_pretension_back_driven() {
    let src = |p: &str, pull: &str| ROUTED_LUMP.replace("50N", p).replace("-20N", pull);
    let back = src("1e13N", "400N");
    let mut m = model(&back);
    let base = m.at_once(0.02);
    let (e, b) = (base.effort[0].abs(), base.mass[0]);
    assert!(b.is_finite() && b > 0.0 && b < 2.0, "{b}");
    for j in 0..m.mass_source_count() {
        for by in [1.0, -1.0, 0.5, -0.5] {
            m.move_source(j, by);
            let moved = m.at_once(0.02).effort[0].abs();
            m.move_source(j, -by);
            assert!((moved - e).abs() <= b, "source {j} at {by}: {moved} against {e} +- {b}");
        }
    }
    let rated = |limit: f64| {
        let src = back.replace("-1e9N*mm 1e9N*mm", &format!("-{limit:.12}N*mm {limit:.12}N*mm"));
        claims_at_moment(&src, 0.02).into_iter().find(|x| x.0 == "effort-limits:root/a/rotor").expect("the rotor's claim").1
    };
    assert!((3561.59182 - e).abs() < b, "{e} +- {b}");
    for (limit, status) in
        [(3561.59182, Status::Unknown), (e - 0.5 * b, Status::Unknown), (e + 0.5 * b, Status::Unknown), (e - 2.0 * b, Status::Fails), (e + 2.0 * b, Status::Holds)]
    {
        assert_eq!(rated(limit), status, "rated {limit} against {e} +- {b}");
    }
    for p in ["50N", "1e6N", "1e10N", "1e13N", "1e14N", "1e15N"] {
        for t0 in [p.to_string(), format!("(held {p})")] {
            for pull in ["-20N", "400N"] {
                sweep_moment_mass(&format!("routed_lump {t0} {pull}"), &src(&t0, pull), &[0.0, 0.02, 0.05, 0.15], 8);
            }
        }
    }
    for p in ["50N", "1e10N", "1e13N"] {
        for pull in ["-20N", "400N"] {
            let off = src(p, pull)
                .replace("(vec 600 R 0)", "(vec 600 (+ R 0.01) 0)")
                .replace("(slide x s))", "(slide x s) (effort-limits -1e9N 1e9N))")
                .replace(" (effort-limits -1e9N*mm 1e9N*mm))", ")")
                .replace(
                    "  (relate rotor idler/w",
                    "  (instance sp disc (at (move 0 200 0)) (turn z (rad->deg (/ s R))))\n  (relate rotor sp (belt-drive R R 50N 0.9))\n  (relate rotor idler/w",
                )
                + "\n(load spl root/a/sp (torque 0 0 300N*mm))";
            sweep_moment_mass(&format!("off-tangent {p} {pull}"), &off, &[0.0, 0.02, 0.05, 0.15], 8);
        }
    }
}

#[test]
fn two_stages_worst_is_at_least_its_exact_compound() {
    let src = r#"(import "std") (gravity 0 -9.81m/s2 0) (t-span 0 1s)
(fn gear (z) (subtract (extrude-z (involute-gear-2d z 2 20 0) -5 5) (cylinder-z 4 20)))
(body pinion (shape (gear 20)) (attr density 7.85g/cm3))
(body wheel (shape (gear 40)) (attr density 7.85g/cm3))
(assembly idle (instance w wheel) (instance p pinion (at (move 0 0 20))))
(assembly (two (a 0))
  (instance m pinion (at) (turn z a) (effort-limits -1e9N*mm 1e9N*mm))
  (instance i idle (at (move 60 0 0)) (turn z (mesh-turn 20 40 0 a)))
  (instance o wheel (at (move 60 60 20)) (turn z (mesh-turn 20 40 90 (mesh-turn 20 40 0 a))))
  (relate m i/w (gear-mesh 20 40 2 20 0 0.7))
  (relate i/p o (gear-mesh 20 40 2 20 0 0.95)))
(assembly root (instance g (two (* 120 (sin (* 540deg/s t))))))
(load drag root/g/o (torque 0 0 200N*mm))"#;
    let worst = model(src).at_once(0.1).worst[0];
    assert!(worst >= 0.5037593984962409, "{worst}");
}

#[test]
fn a_span_the_masses_may_push_leaves_its_effort_unbounded() {
    let src = r#"(import "std") (gravity 0 9.81m/s2 0) (t-span 0 1s)
(body drum (shape (cylinder-z 10 10)) (attr density 7.85g/cm3))
(body block (shape (box 20 20 20)) (attr density 7.85g/cm3))
(assembly (hoist (a 0))
  (instance d drum (at) (turn z a) (effort-limits -1e9N*mm 1e9N*mm))
  (instance b block (at (move -10 50 0)) (slide y (* -10 (/ (* a pi) 180))))
  (relate d b (belt-span (vec (vec -10 0 0) (vec -10 50 0)) 0N 0.9)))
(assembly root (instance h (hoist (* 30 (sin (* 180deg/s t))))))
(require rx (value (nth (reaction root/h/d) 1) < 1e9N))"#;
    let t = 0.02;
    let trim = 1e-5 - model(src).at_once(t).tensions[0];
    let src = format!("{src}\n(load tune root/h/b (force 0 {trim:.17e}N 0))");
    let mut m = model(&src);
    let base = m.at_once(t);
    assert!(base.coupling.is_none() && (base.tensions[0] - 1e-5).abs() < 1e-9, "{:?} {:?}", base.coupling, base.tensions);
    let pushed = (0..m.mass_source_count()).any(|j| {
        [-1.0, 1.0].into_iter().any(|d| {
            m.move_source(j, d);
            let refused = m.at_once(t).coupling.is_some_and(|why| why.contains("to push"));
            m.move_source(j, -d);
            refused
        })
    });
    assert!(pushed, "a measure within its bounds pushes the span");
    assert_eq!(base.mass[0], f64::INFINITY);
    let claims = claims_at_moment(&src, t);
    for name in ["effort-limits:root/h/d", "rx"] {
        let claim = claims.iter().find(|x| x.0 == name).expect("the drum's claims");
        assert_eq!(claim.1, Status::Unknown, "{claim:?}");
    }
}

fn stepped(t0: &str) -> String {
    stepped_with(t0, "0 0 0", 0.0)
}

fn stepped_with(t0: &str, g: &str, itq: f64) -> String {
    format!(
        r#"(import "std") (gravity {g}) (t-span 0 1s)
(body cart (shape (box 40 30 10)) (attr density 2.7g/cm3))
(body pul10 (shape (cylinder-z 10 6)) (attr density 2.7g/cm3))
(body pul20 (shape (cylinder-z 20 6)) (attr density 2.7g/cm3))
(body clamp (shape (box 10 10 6)) (attr density 2.7g/cm3))
(assembly stepped
  (instance a pul10)
  (instance b pul20 (at (move 0 0 10))))
(assembly (sys (s 0))
  (instance clamp clamp (at (move -205 -10 0)))
  (instance p1 pul20 (at (move -200 0 10)) (turn z (rad->deg (/ (* -3 s) 20))) (effort-limits -1e9N*mm 1e9N*mm))
  (instance cart cart (at (move 0 0 -20)) (slide x s) (effort-limits -1e9N 1e9N))
  (instance idler stepped (at (move 0 0 20) (frame-of cart)) (turn z (rad->deg (/ (neg s) 10))))
  (instance out pul10 (at (move 0 80 20) (frame-of cart)) (turn z (rad->deg (/ (neg s) 10))))
  (relate clamp idler/a (belt-span (vec (vec -200 -10 0) (vec s -10 0)) {t0} 0.7))
  (relate idler/b p1 (belt-span (vec (vec s 20 10) (vec -200 20 10)) {t0} 0.7))
  (relate idler/a out (belt-drive 10 10 50N 0.5)))
(assembly root (instance sys (sys (* 100 (/ t 1s)))))
(load drag root/sys/out (torque 0 0 1000N*mm))
(load itq root/sys/idler (torque 0 0 {itq}N*mm))
(require cart_rx (value (nth (reaction root/sys/cart) 0) < 460N))
(require p1_mz (value (nth (reaction root/sys/p1) 5) > -50N*mm))"#
    )
}

#[test]
fn a_stepped_pulleys_gains_follow_the_line_taking_its_lift() {
    let m = model(&stepped("(held 50N)")).at_once(0.25);
    assert!(m.coupling.is_none(), "{:?}", m.coupling);
    assert!((m.tensions[0] - 300.0).abs() < 1e-9 && (m.tensions[1] - 50.0).abs() < 1e-9, "{:?}", m.tensions);
    let cart = &m.sites[1];
    assert!(cart.gain.iter().all(|g| (g.1 + 0.1).abs() < 1e-9) && !cart.gain.is_empty(), "{:?}", cart.gain);
    assert!((cart.total + 350.0).abs() < 1e-9, "{}", cart.total);
    assert!(m.mass.iter().all(|x| *x < 1e-6), "{:?}", m.mass);
    let claim = claims_at_moment(&stepped("(held 50N)"), 0.25).into_iter().find(|x| x.0 == "cart_rx").expect("the cart's claim");
    assert!((claim.3 - 500.0).abs() < 1e-9, "{claim:?}");
    assert_eq!(claim.1, Status::Fails, "{claim:?}");
    let m = model(&stepped("50N"));
    for t in [0.1, 0.2, 0.25, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8] {
        let m = m.at_once(t);
        assert!(m.coupling.is_none(), "{t}: {:?}", m.coupling);
        assert!((m.tensions[0] - 200.0).abs() < 1e-9 && m.tensions[1].abs() < 1e-9, "{t}: {:?}", m.tensions);
        assert!(m.sites[2].total.abs() < 1e-9, "{t}: the drum's site: {:?}", m.sites[2]);
    }
}

/// By hand: the frictions slacken the drum's span, so the carriage's reaction is 2000 / 7 N.
#[test]
fn a_span_the_frictions_slacken_carries_nothing() {
    for t0 in ["50.001N", "60N"] {
        let src = stepped(t0).replace("< 460N", "< 270N");
        let m = model(&src).at_once(0.25);
        assert!(m.coupling.is_none(), "{t0}: {:?}", m.coupling);
        assert!((m.tensions[0] - 200.0).abs() < 1e-9 && m.tensions[1].abs() < 1e-9, "{t0}: {:?}", m.tensions);
        assert!(m.sites[2].total.abs() < 1e-9, "{t0}: the drum's site: {:?}", m.sites[2]);
        assert!(m.mass.iter().all(|x| *x < 1e-9), "{t0}: {:?}", m.mass);
        let claims = claims_at_moment(&src, 0.25);
        let of = |n: &str| claims.iter().find(|x| x.0 == n).cloned().unwrap_or_else(|| panic!("no claim {n}: {claims:?}"));
        let rx = of("cart_rx");
        assert!((rx.3 - 2000.0 / 7.0).abs() < 1e-9 && rx.1 == Status::Fails, "{t0}: {rx:?}");
        let mz = of("p1_mz");
        assert!(mz.3.abs() < 1e-3 && mz.1 == Status::Holds, "{t0}: {mz:?}");
    }
    let src = stepped_with("60N", "-9.81m/s2 0 0", 0.0).replace("< 460N", "< 286N");
    let m = model(&src).at_once(0.25);
    assert!(m.tensions[1].abs() < 1e-9 && m.sites[2].total.abs() < 1e-9, "{:?} {:?}", m.tensions, m.sites[2]);
    let rx = claims_at_moment(&src, 0.25).into_iter().find(|x| x.0 == "cart_rx").expect("the cart's claim");
    assert!(rx.3 > 286.3 && rx.1 == Status::Fails, "{rx:?}");
}

/// By hand: the carriage's reaction is (2000 + 1500 + torque) / 7 N.
#[test]
fn a_tensioner_the_frictions_move_to_another_span_is_read_there() {
    let at = |itq: f64| {
        let src = stepped_with("(held 50N)", "0 0 0", itq).replace("< 460N", "< 250N");
        let m = model(&src).at_once(0.25);
        assert!(m.coupling.is_none(), "{itq}: {:?}", m.coupling);
        let rx = claims_at_moment(&src, 0.25).into_iter().find(|x| x.0 == "cart_rx").expect("the cart's claim");
        (m, rx)
    };
    let (tie, _) = at(-1500.0);
    let (one, _) = at(-1501.0);
    let (more, _) = at(-1600.0);
    let per = one.effort[1] - tie.effort[1];
    assert!((132.0..133.0).contains(&one.effort[1]) && per.abs() < 0.2, "{:?} {:?}", tie.effort, one.effort);
    assert!((more.effort[1] - tie.effort[1] - 100.0 * per).abs() < 1e-9, "{:?} {:?} {:?}", tie.effort, one.effort, more.effort);
    for itq in [-1501.0, -1600.0] {
        let (m, rx) = at(itq);
        assert!((m.tensions[1] - 50.0).abs() < 1e-9 && m.tensions[0] > 50.0, "{itq}: {:?}", m.tensions);
        assert!((rx.3 - (2000.0 + 1500.0 + itq) / 7.0).abs() < 1e-9 && rx.1 == Status::Fails, "{itq}: {rx:?}");
        assert!(m.mass.iter().all(|x| *x < 1e-9), "{itq}: {:?}", m.mass);
    }
}

#[test]
fn a_span_the_masses_may_push_before_its_friction_leaves_its_effort_unbounded() {
    let src = |e: f64, trim: f64| {
        format!(
            r#"(import "std") (gravity 0 -9.81m/s2 0) (t-span 0 1s)
(fn gear (z) (subtract (extrude-z (involute-gear-2d z 2 20 0) -5 5) (cylinder-z 4 20)))
(body drum (shape (cylinder-z 10 10)) (attr density 7.85g/cm3))
(body pulley (shape (cylinder-z 10 6)) (attr density 2.7g/cm3))
(body pinion (shape (gear 20)) (attr density 7.85g/cm3))
(body wheel (shape (gear 40)) (attr density 7.85g/cm3))
(body lump (shape (move (box 30 30 30) 60 0 0)) (attr density 20g/cm3))
(assembly shaft (instance p pulley) (instance g pinion (at (move 0 0 20))) (instance l lump (at (move 0 0 40))))
(assembly (train (a 0))
  (instance d drum (at) (turn z a) (effort-limits -1e9N*mm 1e9N*mm))
  (instance i shaft (at (move 100 0 0)) (turn z a))
  (instance o wheel (at (move 160 0 20)) (turn z (mesh-turn 20 40 0 a)))
  (relate d i/p (belt-span (vec (vec 0 10 0) (vec 100 10 0)) 0N 0.9))
  (relate i/g o (gear-mesh 20 40 2 20 0 {e})))
(assembly root (instance tr (train (* 360 (/ t 1s)))))
(load drag root/tr/o (torque 0 0 1000N*mm))
(load tune root/tr/i (torque 0 0 {trim:.17e}N*mm))"#
        )
    };
    let lossless = |trim: f64| model(&src(1.0, trim)).at_once(0.0).tensions[0];
    let (t0, t1) = (lossless(0.0), lossless(1.0));
    let trim = (1e-5 - t0) / (t1 - t0);
    assert!((lossless(trim) - 1e-5).abs() < 1e-9, "{} at {trim}", lossless(trim));
    let src = src(0.5, trim);
    let mut m = model(&src);
    let base = m.at_once(0.0);
    assert!(base.coupling.is_none() && base.tensions[0] > 10.0, "{:?} {:?}", base.coupling, base.tensions);
    let pushed = (0..m.mass_source_count()).any(|j| {
        [-1.0, 1.0].into_iter().any(|d| {
            m.move_source(j, d);
            let refused = m.at_once(0.0).coupling.is_some_and(|why| why.contains("to push"));
            m.move_source(j, -d);
            refused
        })
    });
    assert!(pushed, "a measure within its bounds pushes the span");
    assert_eq!(base.mass[0], f64::INFINITY);
    let claim = claims_at_moment(&src, 0.0).into_iter().find(|x| x.0 == "effort-limits:root/tr/d").expect("the drum's claim");
    assert_eq!(claim.1, Status::Unknown, "{claim:?}");
}

fn stepped_lump(eff: &str, itq: f64, drag: Option<f64>) -> String {
    let (out, rel, load) = match drag {
        Some(d) => (
            "  (instance out pul10 (at (move 0 80 20) (frame-of cart)) (turn z (rad->deg (/ (neg s) 10))))\n",
            "  (relate idler/a out (belt-drive 10 10 50N 0.5))\n",
            format!("(load drag root/sys/out (torque 0 0 {d}N*mm))\n"),
        ),
        None => ("", "", String::new()),
    };
    format!(
        r#"(import "std") (gravity 0 -9.81m/s2 0) (t-span 0 1s)
(body cart (shape (box 40 30 10)) (attr density 2.7g/cm3))
(body pul10 (shape (cylinder-z 10 6)) (attr density 2.7g/cm3))
(body pul20 (shape (cylinder-z 20 6)) (attr density 2.7g/cm3))
(body clamp (shape (box 10 10 6)) (attr density 2.7g/cm3))
(body lump (shape (move (box 30 30 30) 60 0 0)) (attr density 20g/cm3))
(assembly stepped
  (instance a pul10)
  (instance b pul20 (at (move 0 0 10)))
  (instance l lump (at (move 0 0 30))))
(assembly (sys (s 0))
  (instance clamp clamp (at (move -205 -10 0)))
  (instance p1 pul20 (at (move -200 0 10)) (turn z (rad->deg (/ (* -3 s) 20))) (effort-limits -10N*mm 10N*mm))
  (instance cart cart (at (move 0 0 -20)) (slide x s) (effort-limits -10N 10N))
  (instance idler stepped (at (move 0 0 20) (frame-of cart)) (turn z (rad->deg (/ (neg s) 10))))
{out}  (relate clamp idler/a (belt-span (vec (vec -200 -10 0) (vec s -10 0)) (held 50N) {eff}))
  (relate idler/b p1 (belt-span (vec (vec s 20 10) (vec -200 20 10)) (held 50N) {eff}))
{rel})
(assembly root (instance sys (sys (* 100 (/ t 1s)))))
{load}(load itq root/sys/idler (torque 0 0 {itq}N*mm))
(require cart_rx (value (nth (reaction root/sys/cart) 0) < 145N))"#
    )
}

#[test]
fn a_tensioners_switch_moves_no_friction_by_a_step() {
    let t = 0.25;
    let ident = [1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0];
    for (eff, drag, sw, tie) in [
        ("0.7", None, -968.924404, -754.638691),
        ("0.2", None, -2754.638671, -754.638691),
        ("0.7", Some(0.0), -1129.638689, -754.638691),
        ("0.7", Some(10.0), -1149.638689, -774.638691),
        ("0.7", Some(1000.0), -3129.638687, -2754.638691),
    ] {
        for at in [sw, tie] {
            let read = |itq: f64| model(&stepped_lump(eff, itq, drag)).at_once(t);
            let (below, above) = (read(at - 1e-4), read(at + 1e-4));
            let step = |a: &[f64], b: &[f64]| a.iter().zip(b).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
            let totals = |m: &crate::model::Moment| m.sites.iter().map(|s| s.total).collect::<Vec<_>>();
            assert!(step(&below.effort, &above.effort) < 1e-3, "{eff} {drag:?} {at}: {:?} {:?}", below.effort, above.effort);
            assert!(step(&totals(&below), &totals(&above)) < 1e-3, "{eff} {drag:?} {at}: {:?} {:?}", totals(&below), totals(&above));
            for itq in [at - 1.0, at - 1e-4, at, at + 1e-4, at + 1.0] {
                let mut m = super::reacting(&stepped_lump(eff, itq, drag), &["root/sys/cart"], true).unwrap();
                let base = m.at_once(t);
                assert!(base.coupling.is_none(), "{eff} {drag:?} {itq}: {:?}", base.coupling);
                let r = m.reactions.iter().position(|r| r.path == "root/sys/cart").unwrap();
                let band = base.mass_reach(r, &ident)[0];
                for (j, by) in (0..m.mass_source_count()).flat_map(|j| [(j, 1.0), (j, -1.0)]) {
                    m.move_source(j, by);
                    let moved = m.at_once(t);
                    m.move_source(j, -by);
                    for a in 0..2 {
                        let d = (moved.effort[a] - base.effort[a]).abs();
                        assert!(d <= base.mass[a], "{eff} {drag:?} {itq} source {j} at {by}: effort {a} moved {d} past {}", base.mass[a]);
                    }
                    let d = (moved.reactions[r].force[0] - base.reactions[r].force[0]).abs();
                    assert!(d <= band, "{eff} {drag:?} {itq} source {j} at {by}: the carriage's reaction moved {d} past {band}");
                }
            }
        }
    }
}

#[test]
fn a_tensioners_switch_decides_its_claims_on_the_frictions_read_there() {
    let of = |src: &str, name: &str| claims_at_moment(src, 0.25).into_iter().find(|x| x.0 == name).unwrap_or_else(|| panic!("no claim {name}"));
    let one = stepped_lump("0.2", -2754.6287, None);
    let p1 = of(&one, "effort-limits:root/sys/p1");
    assert_eq!(p1.1, Status::Fails, "{p1:?}");
    let rx = of(&one, "cart_rx");
    assert!(rx.1 == Status::Fails && (rx.3 - 902.6).abs() < 0.1, "{rx:?}");
    let rx = of(&stepped_lump("0.7", -3129.6287, Some(1000.0)), "cart_rx");
    assert!(rx.1 == Status::Fails && (rx.3 - 153.49).abs() < 0.01, "{rx:?}");
}

#[test]
fn a_reactions_band_holds_what_the_masses_move_a_friction_by() {
    let src = r#"(import "std") (gravity 0 0 -9.81m/s2) (t-span 0 1s)
(body rotor (shape (cylinder-z 4 30)) (attr density 7.85g/cm3))
(body small (shape (cylinder-z 10 6)) (attr density 2.7g/cm3))
(body lump (shape (move (box 30 30 30) 60 0 0)) (attr density 20g/cm3))
(assembly motor (instance rotor rotor) (instance pulley small (at (move 0 0 40))))
(assembly (spindle (a 0)) (instance pulley small (at (move 0 0 40))) (instance l lump (at (move 0 0 60)) (turn z (neg a))))
(assembly (drive (a 0))
  (instance m motor (at) (turn z a) (effort-limits -1e9N*mm 1e9N*mm))
  (instance s (spindle a) (at (move 100 0 0)) (turn z a))
  (relate m/pulley s/pulley (belt-drive 10 10 50N 0.5)))
(assembly root (instance d (drive (* 360 (/ t 1s) (/ t 1s)))))"#;
    let mut m = model(src);
    let ident = [1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0];
    for t in [0.1, 0.3, 0.45, 0.7] {
        let base = m.at_once(t);
        assert!(base.coupling.is_none(), "{t}: {:?}", base.coupling);
        for (j, by) in (0..m.mass_source_count()).flat_map(|j| [(j, 1.0), (j, -1.0)]) {
            m.move_source(j, by);
            let moved = m.at_once(t);
            m.move_source(j, -by);
            for (r, (a, b)) in base.reactions.iter().zip(&moved.reactions).enumerate() {
                let band = base.mass_reach(r, &ident);
                let size = a.force.iter().chain(&a.moment).fold(0.0f64, |m, x| m.max(x.abs()));
                let moves = (0..3).flat_map(|k| [b.force[k] - a.force[k], b.moment[k] - a.moment[k]]);
                let bands = (0..3).flat_map(|k| [band[k], band[3 + k]]);
                for (i, (d, band)) in moves.zip(bands).enumerate() {
                    assert!(d.abs() <= band + 1e-12 * size, "{t} source {j} at {by}: reaction {r}'s {} {} moved {d} past {band}", ["force", "moment"][i % 2], i / 2);
                }
            }
            for (l, (a, b)) in base.tensions.iter().zip(&moved.tensions).enumerate() {
                assert!((b - a).abs() <= base.mass_t[l] + 1e-12 * a.abs(), "{t} source {j} at {by}: line {l} moved {} past {}", b - a, base.mass_t[l]);
            }
        }
    }
}

fn equal_lump(t0: &str, drag: f64, itq: f64) -> String {
    stepped_lump("0.7", itq, Some(drag))
        .replace("(instance b pul20 (at (move 0 0 10)))", "(instance b pul10 (at (move 0 0 10)))")
        .replace("(instance p1 pul20 (at (move -200 0 10)) (turn z (rad->deg (/ (* -3 s) 20)))", "(instance p1 pul20 (at (move -200 -10 10)) (turn z (rad->deg (/ (* -2 s) 20)))")
        .replace("(vec (vec s 20 10) (vec -200 20 10))", "(vec (vec s 10 10) (vec -200 10 10))")
        .replace("(held 50N)", &format!("(held {t0})"))
}

#[test]
fn a_held_lift_is_taken_by_its_largest_piece_at_a_high_pretension() {
    let t = 0.25;
    let ident = [1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0];
    for (t0, drag, tie) in [("1e9N", 10.0, -264.638690), ("1e11N", 1000.0, -1254.638539)] {
        let read = |itq: f64| model(&equal_lump(t0, drag, itq)).at_once(t);
        let (below, above) = (read(tie - 1e-3), read(tie + 1e-3));
        let step = |a: &[f64], b: &[f64]| a.iter().zip(b).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
        let totals = |m: &crate::model::Moment| m.sites.iter().map(|s| s.total).collect::<Vec<_>>();
        assert!(step(&below.effort, &above.effort) < 1e-2, "{t0}: {:?} {:?}", below.effort, above.effort);
        assert!(step(&totals(&below), &totals(&above)) < 1e-2, "{t0}: {:?} {:?}", totals(&below), totals(&above));
        let src = equal_lump(t0, drag, tie - 0.01);
        let mut m = super::reacting(&src, &["root/sys/cart"], true).unwrap();
        let base = m.at_once(t);
        assert!(base.coupling.is_none(), "{t0}: {:?}", base.coupling);
        let r = m.reactions.iter().position(|r| r.path == "root/sys/cart").unwrap();
        let band = base.mass_reach(r, &ident)[0];
        let mut rx_up = 0.0f64;
        for (j, by) in (0..m.mass_source_count()).flat_map(|j| [(j, 1.0), (j, -1.0)]) {
            m.move_source(j, by);
            let moved = m.at_once(t);
            m.move_source(j, -by);
            for a in 0..2 {
                let d = (moved.effort[a] - base.effort[a]).abs();
                assert!(d <= base.mass[a], "{t0} source {j} at {by}: effort {a} moved {d} past {}", base.mass[a]);
            }
            let d = moved.reactions[r].force[0] - base.reactions[r].force[0];
            assert!(d.abs() <= band, "{t0} source {j} at {by}: the carriage's reaction moved {d} past {band}");
            rx_up = rx_up.max(d);
        }
        let limit = base.reactions[r].force[0] + 0.5 * rx_up;
        let rx = claims_at_moment(&src.replace("< 145N", &format!("< {limit:.6}N")), t).into_iter().find(|x| x.0 == "cart_rx").unwrap();
        assert_ne!(rx.1, Status::Holds, "{t0}: {rx:?} at {limit} moved up {rx_up}");
    }
}

#[test]
fn a_driven_carriages_shared_friction_on_a_carrier_leaves_its_tensions_unbounded() {
    let src = r#"(import "std") (gravity 0 -9.81m/s2 0) (t-span 0 0.2s)
(def R (/ 40 pi))
(body cart (shape (box 60 30 10)) (attr density 1.27g/cm3))
(body plate (shape (box 40 20 4)) (attr density 2.7g/cm3))
(body disc (shape (cylinder-z 12 10)) (attr density 2.7g/cm3))
(body clamp (shape (box 10 10 10)) (attr density 2.7g/cm3))
(assembly (block (s 200))
  (instance cart cart (at (move 0 (* -2 R) -20)) (slide x s) (effort-limits -1e9N 1e9N))
  (instance carrier plate (at (move 0 0 10) (frame-of cart)) (slide x 0))
  (instance rotor disc (at) (turn z (rad->deg (/ (* 2 s) R))) (effort-limits -1e9N*mm 1e9N*mm))
  (instance end disc (at (move 600 0 0)) (turn z (rad->deg (/ (* 2 s) R))))
  (instance il disc (at (move -10 0 10) (frame-of carrier)) (turn z (rad->deg (/ (neg s) R))))
  (instance ir disc (at (move 10 0 10) (frame-of carrier)) (turn z (rad->deg (/ (neg s) R))))
  (instance lc clamp (at (move -100 (* -3 R) 0)))
  (instance rc clamp (at (move 700 (* -3 R) 0)))
  (relate rotor end (belt-span (vec (vec 0 R 0) (vec 600 R 0)) 50N 0.8))
  (relate end ir (belt-span (vec (vec 600 (neg R) 0) (vec (+ s 10) (neg R) 0)) 50N 0.8))
  (relate ir rc (belt-span (vec (vec (+ s 10) (* -3 R) 0) (vec 700 (* -3 R) 0)) 50N 0.8))
  (relate lc il (belt-span (vec (vec -100 (* -3 R) 0) (vec (- s 10) (* -3 R) 0)) 50N 0.8))
  (relate il rotor (belt-span (vec (vec (- s 10) (neg R) 0) (vec 0 (neg R) 0)) 50N 0.8)))
(assembly root (instance b (block (+ 100 (* 3000 (/ t 1s) (/ t 1s))))))
(load drag root/b/cart (force -20N 0 0))
(require span_t (value (nth (tension root/b/rotor root/b/end) 0) < 200N))"#;
    let t = 0.05;
    let at = model(src).at_once(t);
    assert!(at.coupling.is_none(), "{:?}", at.coupling);
    assert!(at.mass.iter().all(|v| v.is_infinite()), "{:?}", at.mass);
    assert!(!at.mass_t.is_empty() && at.mass_t.iter().all(|v| v.is_infinite()), "{:?}", at.mass_t);
    let span = claims_at_moment(src, t).into_iter().find(|x| x.0 == "span_t").expect("the span's claim");
    assert!(at.tensions[0] < 100.0, "{:?}", at.tensions);
    assert_eq!(span.1, Status::Unknown, "{span:?}");
}
