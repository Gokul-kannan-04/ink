use super::{BAR, asserts_at, claims, draws, model};
use crate::Model;
use ink_core::eval::span_mid;
use ink_core::interval::I;
use ink_lang::Steps;
use ink_lang::claims::Status;

pub(super) fn every_moment_inside(m: &mut Model, a: usize, span: (f64, f64), n: usize) -> f64 {
    let steps = steps_of(m, span);
    let bounds: Vec<(I, f64)> = steps.iter().map(|&s| m.effort_bound(a, s).unwrap_or_else(|why| panic!("not bounded: {why}"))).collect();
    let times: Vec<f64> = (0..=n).map(|i| span.0 + (span.1 - span.0) * i as f64 / n as f64).chain(steps.iter().copied().flat_map(|s| step_moments(s, 16))).collect();
    let holding = |t: f64| steps.iter().zip(&bounds).filter(move |(s, _)| s.0 <= t && t <= s.1);
    let mut peak = 0.0f64;
    for &t in &times {
        let e = m.at_once(t).effort[a];
        peak = peak.max(e.abs());
        assert!(holding(t).count() > 0, "no step holds t {t}");
        for (s, (b, _)) in holding(t) {
            assert!(b.contains(e), "actuator {a} at t {t}, in {s:?}: {e} outside {b:?}");
        }
    }
    for j in 0..m.mass_source_count() {
        for by in [1.0, -1.0] {
            m.move_source(j, by);
            for &t in times.iter().step_by(13) {
                let e = m.at_once(t).effort[a];
                for (s, (b, mass)) in holding(t) {
                    assert!(b.lo - mass <= e && e <= b.hi + mass, "source {j} at {by}: t {t} in {s:?}: {e} outside {b:?} +- {mass}");
                }
            }
            m.move_source(j, -by);
        }
    }
    past_range(m, a, &steps) / peak
}

pub(super) fn past_range(m: &Model, a: usize, steps: &[(f64, f64)]) -> f64 {
    let past = |&s: &(f64, f64)| {
        let b = m.effort_bound(a, s).unwrap().0;
        let e: Vec<f64> = step_moments(s, 16).map(|t| m.at_once(t).effort[a]).collect();
        let (lo, hi) = (e.iter().copied().fold(f64::INFINITY, f64::min), e.iter().copied().fold(f64::NEG_INFINITY, f64::max));
        (lo - b.lo).max(b.hi - hi)
    };
    steps.iter().map(past).fold(0.0, f64::max)
}

#[test]
fn a_tilted_slide_under_a_swinging_load_is_inside_its_bounds() {
    let src = r#"(import "std") (gravity 3m/s2 -4m/s2 -8.1m/s2) (t-span 0 1s)
        (body block (shape (box 40 30 20)) (attr density 2.7g/cm3))
        (assembly (cart (s 0)) (instance b block (at (rot-z 25) (rot-x 40)) (slide x s) (effort-limits -50N 50N)))
        (assembly root (instance c (cart (* 80 (sin (* 270deg/s t))))))
        (load push root/c/b (force (* 1N (+ 2 (cos (* 400deg/s t)))) (* 0.5N (sin (* 100deg/s t))) 1N))"#;
    let mut m = model(src);
    let width = every_moment_inside(&mut m, 0, (0.0, 1.0), 1000);
    assert!(width < 0.05, "its steps' bounds reach {width} of its peak past its range");
}

#[test]
fn a_tilted_pendulum_and_a_spinning_crank_are_inside_their_bounds() {
    let pendulum = r#"(import "std") (gravity 2m/s2 -3m/s2 -9m/s2) (t-span 0 2s)
        (body arm (shape (move (box 200 20 10) 100 0 0)) (attr material "aluminum-6061"))
        (assembly (joint (angle 0)) (instance arm arm (at (rot-x 20) (rot-z 35)) (turn y angle) (effort-limits -150N*mm 150N*mm)))
        (assembly root (instance j (joint (* 60deg (sin (* 180deg/s t))))))"#;
    let mut m = model(pendulum);
    let width = every_moment_inside(&mut m, 0, (0.0, 2.0), 1000);
    assert!(width < 0.05, "pendulum: its steps' bounds reach {width} of its peak past its range");
    let crank = r#"(import "std") (gravity 0 -9.81m/s2 0) (t-span 0 1s)
        (body crank (shape (move (cylinder-z 8 6) 40 0 0)) (attr density 7.85g/cm3))
        (assembly (spin (a 0)) (instance k crank (at (rot-y 70)) (turn z a) (effort-limits -500N*mm 500N*mm)))
        (assembly root (instance s (spin (+ 30 (* 720 (/ t 1s)) (* 300 (/ t 1s) (/ t 1s))))))"#;
    let mut m = model(crank);
    every_moment_inside(&mut m, 0, (0.0, 1.0), 1000);
    let steps = steps_of(&m, (0.0, 1.0));
    let quarters: Vec<_> = steps.iter().flat_map(|&s| even(s, 4)).collect();
    let (whole, quartered) = (past_range(&m, 0, &steps), past_range(&m, 0, &quarters));
    assert!(quartered < whole / 3.0, "quartered, its bounds reach {quartered} past its range, whole {whole}");
}

#[test]
fn a_two_link_arm_on_composed_joints_is_inside_its_bounds() {
    let src = |shoulder: &str, elbow: &str| {
        format!(
            r#"(import "std") (gravity 1.5m/s2 -2m/s2 -9.5m/s2) (t-span 0 1s)
        (body link (shape (move (box 200 20 10) 100 0 0)) (attr density 2.7g/cm3) (frame tip (at (move 200 0 0))))
        (assembly (arm (sh 0) (el 0))
          (instance a link (at (rot-x 30) (rot-z 20)) (turn z sh) (effort-limits -{shoulder}N*mm {shoulder}N*mm))
          (instance b link (frame-of a tip) (turn y el) (effort-limits -{elbow}N*mm {elbow}N*mm)))
        (assembly root (instance r (arm (* 40 (sin (* 180deg/s t))) (+ 20 (* 70 (/ t 1s) (/ t 1s))))))"#
        )
    };
    let mut m = model(&src("5000", "3000"));
    for a in 0..2 {
        let width = every_moment_inside(&mut m, a, (0.0, 1.0), 1000);
        assert!(width < 0.05, "actuator {a}: its steps' bounds reach {width} of its peak past its range");
    }
    let c = claims(&src("5000", "3000"));
    assert!(c.iter().all(|x| x.1 == Status::Holds && x.3.contains("at every moment of the span")), "{c:?}");
}

#[test]
fn a_differential_s_split_is_inside_its_bounds() {
    let src = r#"(import "std") (gravity 0m/s2 -6m/s2 -7.5m/s2) (t-span 0 1s)
        (body bar (shape (move (box 120 15 8) 60 0 0)) (attr density 2.7g/cm3))
        (assembly (diff (a 0) (b 0))
          (instance p bar (at) (turn z (+ a b)) (effort-limits -900N*mm 900N*mm))
          (instance q bar (at (move 0 0 60) (rot-x 90)) (turn z (- a b)) (effort-limits -900N*mm 900N*mm)))
        (assembly root (instance d (diff (* 30 (sin (* 90deg/s t))) (* 20 (/ t 1s) (/ t 1s)))))"#;
    let mut m = model(src);
    for a in 0..2 {
        let width = every_moment_inside(&mut m, a, (0.0, 1.0), 1000);
        assert!(width < 0.05, "actuator {a}: its steps' bounds reach {width} of its peak past its range");
    }
    let c = claims(src);
    assert!(c.iter().all(|x| x.1 == Status::Holds && x.3.contains("at every moment of the span")), "{c:?}");
}

#[test]
fn arms_drawn_at_random_are_inside_their_bounds() {
    let mut draw = draws(0x9e37_79b9_7f4a_7c15);
    for case in 0..8 {
        let mut n = |lo: f64, hi: f64| format!("{:.4}", draw(lo, hi));
        let src = format!(
            r#"(import "std") (gravity {}m/s2 {}m/s2 {}m/s2) (t-span 0 1s)
        (body link (shape (move (box {} 18 8) {} {} 0)) (attr density 2.7g/cm3) (frame tip (at (move {} 0 0) (rot-x {}) (rot-z {}))))
        (assembly (arm (sh 0) (el 0))
          (instance a link (at (rot-x {}) (rot-y {}) (rot-z {})) (turn z sh) (effort-limits -50000N*mm 50000N*mm))
          (instance b link (frame-of a tip) (turn y el) (effort-limits -50000N*mm 50000N*mm)))
        (assembly root (instance r (arm (+ (* {} (sin (* {}deg/s t))) (* {} (/ t 1s))) (+ (* {} (cos (* {}deg/s t))) (* {} (/ t 1s) (/ t 1s))))))
        (load push root/r/b (force (* {}N (sin (* {}deg/s t))) {}N {}N))"#,
            n(-6.0, 6.0),
            n(-6.0, 6.0),
            n(-9.8, -3.0),
            n(80.0, 220.0),
            n(30.0, 110.0),
            n(-10.0, 10.0),
            n(80.0, 220.0),
            n(-40.0, 40.0),
            n(-40.0, 40.0),
            n(-60.0, 60.0),
            n(-60.0, 60.0),
            n(-60.0, 60.0),
            n(10.0, 60.0),
            n(60.0, 400.0),
            n(-90.0, 90.0),
            n(10.0, 60.0),
            n(60.0, 400.0),
            n(-60.0, 60.0),
            n(-3.0, 3.0),
            n(60.0, 600.0),
            n(-2.0, 2.0),
            n(-2.0, 2.0),
        );
        let mut m = model(&src);
        for a in 0..2 {
            let width = every_moment_inside(&mut m, a, (0.0, 1.0), 400);
            assert!(width.is_finite(), "case {case}, actuator {a}: {width}\n{src}");
        }
    }
}

#[test]
fn a_trapezoid_s_corners_are_bounded_and_its_margin_settles() {
    let src = |limit: &str| {
        format!(
            r#"(import "std") (gravity 0 0 0) (t-span 0 1.5s)
        (body cart (shape (box 50 50 50)) (attr mass 400g))
        (assembly (axis (s 0)) (instance c cart (at) (slide x s) (effort-limits -{limit}N {limit}N)))
        (assembly root (instance m (axis (trapezoid-position t 400mm/s2 100mm/s 100mm))))"#
        )
    };
    let mut m = model(&src("1"));
    every_moment_inside(&mut m, 0, (0.0, 1.5), 1500);
    let c = claims(&src("0.1632"));
    assert!(c[0].1 == Status::Holds && c[0].3.contains("at every moment of the span"), "{c:?}");
    assert_eq!(claims(&src("0.159"))[0].1, Status::Fails);
}

#[test]
fn a_bump_between_the_moments_read_is_caught() {
    let src = |limit: &str| {
        format!(
            r#"(import "std") (gravity 0 0 0) (t-span 0 1s)
        (body block (shape (box 50 50 50)) (attr mass 1000g))
        (assembly (axis (s 0)) (instance c block (at) (slide x s) (effort-limits -{limit}N {limit}N)))
        (assembly root (instance m (axis 0)))
        (load push root/m/c (force (* 1N (+ 10 (* 5 (exp (neg (square (/ (- t 0.3141s) 0.0002s))))))) 0 0))"#
        )
    };
    let even = Steps { ends: (0..=16).map(|k| k as f64 / 16.0).collect(), unchecked: Vec::new(), loose: Vec::new(), basis: String::new() };
    let tight = model(&src("14"));
    assert!(even.ends.windows(2).all(|w| tight.at(span_mid((w[0], w[1]))).margin(0) > 3.9), "every even step's middle holds");
    let plan = tight.bounded(0).unwrap();
    let b = tight.bound_steps(0, 0.0, &plan, &even);
    assert!(b.failed, "the bump fails");
    let inside = b.steps.ends.windows(2).map(|w| span_mid((w[0], w[1]))).filter(|t| (t - 0.3141).abs() < 0.0002);
    assert!(inside.clone().any(|t| tight.at(t).margin(0) < 0.0), "a moment read inside the bump: {:?}", inside.collect::<Vec<_>>());
    let wide = model(&src("16"));
    let plan = wide.bounded(0).unwrap();
    let b = wide.bound_steps(0, 0.0, &plan, &even);
    assert!(!b.failed && b.steps.loose.is_empty() && b.unsettled.is_empty(), "all proven: {} halvings", b.halved);
    let c = claims(&src("16"));
    assert!(c[0].1 == Status::Holds && c[0].3.contains("at every moment of the span"), "{c:?}");
    assert_eq!(claims(&src("14"))[0].1, Status::Fails);
}

#[test]
fn a_bump_past_limits_eased_by_their_accuracy_is_caught() {
    let src = |limits: &str| {
        format!(
            r#"(import "std") (gravity 0 0 0) (t-span 0 1s)
        (body block (shape (box 50 50 50)) (attr mass 1000g))
        (assembly (axis (s 0)) (instance c block (at) (slide x s) (effort-limits {limits})))
        (assembly root (instance m (axis 0)))
        (load push root/m/c (force (* 1N (+ 10.999995 (* 0.00001 (exp (neg (square (/ (- t 0.3162s) 0.0002s))))))) 0 0))"#
        )
    };
    for (limits, tol) in [("-11N 11N", 0.0), ("-9N 9N (accuracy 2N)", 2.0)] {
        let m = model(&src(limits));
        let b = m.bound_steps(0, tol, &m.bounded(0).unwrap(), &m.steps((0.0, 1.0)));
        assert!(b.failed, "{limits}: the bump fails ({} halvings, {} unsettled)", b.halved, b.unsettled.len());
        let c = claims(&src(limits));
        assert_eq!(c[0].1, Status::Fails, "{limits}: {c:?}");
    }
}

#[test]
fn an_acceleration_pulse_between_the_moments_read_is_caught() {
    let src = |limit: &str| {
        format!(
            r#"(import "std") (gravity 0 0 0) (t-span 0 1s)
        (body block (shape (box 50 50 50)) (attr mass 1000g))
        (assembly (axis (s 0)) (instance c block (at) (slide x s) (effort-limits -{limit}N {limit}N)))
        (def u (/ (- t 0.3141s) 0.0002s))
        (assembly root (instance m (axis (* 0.0016 (- (* u (atan2 u 1)) (* 0.5 (ln (+ 1 (square u)))))))))"#
        )
    };
    let even = Steps { ends: (0..=16).map(|k| k as f64 / 16.0).collect(), unchecked: Vec::new(), loose: Vec::new(), basis: String::new() };
    let tight = model(&src("35"));
    assert!(even.ends.windows(2).all(|w| tight.at(span_mid((w[0], w[1]))).margin(0) > 30.0), "every even step's middle holds");
    let plan = tight.bounded(0).unwrap();
    let b = tight.bound_steps(0, 0.0, &plan, &even);
    assert!(b.failed, "the pulse fails");
    let inside = b.steps.ends.windows(2).map(|w| span_mid((w[0], w[1]))).filter(|t| (t - 0.3141).abs() < 0.0002);
    assert!(inside.clone().any(|t| tight.at(t).margin(0) < 0.0), "a moment read inside the pulse: {:?}", inside.collect::<Vec<_>>());
    assert_eq!(claims(&src("35"))[0].1, Status::Fails);
    let c = claims(&src("45"));
    assert!(c[0].1 == Status::Holds && c[0].3.contains("at every moment of the span"), "{c:?}");
}

#[test]
fn a_pendulum_s_peak_close_under_its_limit_is_proven() {
    let src = |limit: &str| {
        format!(
            r#"(import "std") (gravity 0 0 -9.81m/s2) (t-span 0 2s)
        (body arm (shape (move (box 200 20 10) 100 0 0)) (attr material "aluminum-6061"))
        (assembly (joint (angle 0)) (instance arm arm (at) (turn y angle) (effort-limits -{limit}N*mm {limit}N*mm)))
        (assembly root (instance j (joint (* 45deg (sin (* 180deg/s t))))))"#
        )
    };
    let c = claims(&src("108"));
    assert!(c[0].1 == Status::Holds && c[0].3.contains("at every moment of the span"), "{c:?}");
    assert_eq!(claims(&src("106"))[0].1, Status::Fails);
}

#[test]
fn a_motor_s_torque_speed_line_is_held_over_each_step_s_speeds() {
    let src = |stall: &str| {
        format!(
            r#"(import "std") (gravity 0 0 -9.81m/s2) (t-span 0 2s)
        (body arm (shape (move (box 200 20 10) 100 0 0)) (attr material "aluminum-6061"))
        (assembly (joint (angle 0))
          (instance arm arm (at) (turn y angle)
            (effort-limits (dc-torque-min {stall}N*mm 60rpm 1.4 1.4 (+ 0deg/s (diff angle t))) (dc-torque-max {stall}N*mm 60rpm 1.4 1.4 (+ 0deg/s (diff angle t))))))
        (assembly root (instance j (joint (* 45deg (sin (* 180deg/s t))))))"#
        )
    };
    let m = model(&src("300"));
    assert!(m.bounded(0).is_ok(), "{:?}", m.bounded(0).err());
    let c = claims(&src("300"));
    assert!(c[0].1 == Status::Holds && c[0].3.contains("at every moment of the span"), "{c:?}");
    assert_eq!(claims(&src("150"))[0].1, Status::Fails);
}

#[test]
fn what_the_bound_does_not_cover_is_read_at_its_moments() {
    let screw = r#"(import "std") (gravity 0 0 -9.81m/s2) (t-span 0 1s)
        (body rotor (shape (cylinder-z 4 30)) (attr density 7.85g/cm3))
        (body block (shape (box 40 40 20)) (attr density 2.7g/cm3))
        (assembly (lift (a 0))
          (instance rotor rotor (at) (turn z a) (effort-limits -2000N*mm 2000N*mm))
          (instance c block (at (move 0 0 100)) (slide z (* 8 (/ a 360))))
          (relate rotor c (lead-screw 8 (+ 0.4 (* 1e-12 (/ t 1s))) 0.3)))
        (assembly root (instance l (lift (* 360 (/ t 1s)))))"#;
    let c = claims(screw);
    assert!(c[0].1 == Status::Holds && c[0].3.contains("not bounded between its moments (") && c[0].3.contains("efficiency moves with t"), "{c:?}");
}

#[test]
fn a_ripple_s_crest_fails_a_rating_its_moments_clear() {
    let src = |rating: &str| {
        format!(
            r#"(import "std") (gravity 0 0 0) (t-span 0 1s)
(body block (shape (box 50 50 50)) (attr mass 1000g))
(assembly (axis (s 0)) (instance c block (at) (slide x s) (effort-limits -{rating}N {rating}N)))
(assembly root (instance m (axis 0)))
(load push root/m/c (force (* 1N (+ 10 (* 0.00001 (sin (* 32 180deg/s t))))) 0 0))"#
        )
    };
    let effort = |rating: &str| asserts_at(&src(rating), &[]).into_iter().find(|x| x.name == "effort-limits:root/m/c").unwrap().check;
    for (rating, want) in [("10.000005", Status::Fails), ("10.3", Status::Holds), ("10.5", Status::Holds), ("9.9", Status::Fails)] {
        assert_eq!(effort(rating).status, want, "{rating}");
    }
    let basis = effort("10.3").motion.unwrap().basis.unwrap();
    assert!(basis.contains("at every moment of the span"), "{basis}");
}

#[test]
fn a_velocity_jump_in_a_placement_is_not_proven() {
    for expr in ["(max 0 s)", "(max 0 (- s 44.999))"] {
        let src = format!(
            r#"(import "std") (gravity 0 0 0) (t-span 0 1s)
(body hub (shape (box 10 10 10)) (attr mass 1g))
(body arm (shape (move (box 100 20 20) 50 0 0)) (attr mass 200g))
(assembly (axis (s 0))
  (instance d hub (at) (turn z s) (effort-limits -50000N*mm 50000N*mm))
  (instance a arm (at (move 0 100 0)) (turn z {expr})))
(assembly root (instance m (axis (- (* 90 (sin (* 180deg/s t))) 45))))"#
        );
        let c = asserts_at(&src, &[]).into_iter().find(|x| x.name == "effort-limits:root/m/d").unwrap().check;
        let basis = c.motion.as_ref().and_then(|m| m.basis.as_deref()).unwrap_or("");
        assert!(
            !basis.contains("within its limits at every moment of the span") && basis.contains("did not settle"),
            "kinked placement {expr} must leave kink step unsettled: {c:?}"
        );
    }
}

#[test]
fn a_crossing_within_claim_accuracy_keeps_safeguards_on_unsettled_steps() {
    for post in ["9.9", "9.0"] {
        let src = format!(
            r#"(import "std") (gravity 0 0 0) (t-span 0 1s)
(body block (shape (box 50 50 50)) (attr mass 1000g))
(assembly (axis (s 0)) (instance c block (at) (slide x s) (effort-limits -10N 10N (accuracy 0.5N))))
(assembly root (instance m (axis 0)))
(load push root/m/c (force (* 1N (+ (select (- t 0.5s) 10.2 {post}) (* 3 (max 0 (- 1 (* 10000 (/ (abs (- t 0.7s)) 1s))))))) 0 0))"#
        );
        let c = asserts_at(&src, &[]).into_iter().find(|x| x.name == "effort-limits:root/m/c").unwrap().check;
        assert_eq!(c.status, Status::Fails, "hidden bump over {post} N baseline must fail under accuracy 0.5 N: {c:?}");
    }
}

#[test]
fn an_unbounded_effort_inside_its_rating_by_less_than_a_peak_between_moments_may_add_is_undecided() {
    let src = |rating: f64| {
        format!(
            r#"(import "std") (gravity 0 0 0) (t-span 0 1s)
(body rotor (shape (cylinder-z 4 30)) (attr density 7.85g/cm3))
(body block (shape (box 40 40 20)) (attr density 2.7g/cm3))
(assembly (lift (a 0))
  (instance rotor rotor (at) (turn z a) (effort-limits -{rating:.12}N*mm {rating:.12}N*mm))
  (instance c block (at (move 0 0 100)) (slide z (* 8 (/ a 360))))
  (relate rotor c (lead-screw 8 (+ 0.4 (* 1e-12 (/ t 1s))) 0.3)))
(assembly root (instance l (lift (* 360 (/ t 1s)))))
(load push root/l/c (force 0 0 (* -1N (+ 10 (* 0.00001 (sin (* 32 180deg/s t)))))))"#
        )
    };
    let m = model(&src(1e6));
    assert!(m.bounded(0).is_err(), "a coupling is not bounded over a step");
    let k = m.at_once(0.0).effort[0].abs() / 10.0;
    let effort = |rating: f64| asserts_at(&src(k * rating), &[]).into_iter().find(|x| x.name == "effort-limits:root/l/rotor").unwrap().check;
    assert_eq!(effort(10.000005).status, Status::Unknown, "10.000005");
    assert_eq!(effort(10.3).status, Status::Unknown, "10.3");
    assert_eq!(effort(10.5).status, Status::Holds, "10.5");
    assert_eq!(effort(9.9).status, Status::Fails, "9.9");
    let basis = effort(10.3).motion.unwrap().basis.unwrap();
    assert!(basis.contains("a peak between the moments read may lie over"), "{basis}");
}

pub(super) fn settled(m: &Model, a: usize, span: (f64, f64)) -> (usize, usize, usize) {
    let plan = m.bounded(a).unwrap_or_else(|why| panic!("not bounded: {why}"));
    let b = m.bound_steps(a, 0.0, &plan, &m.steps(span));
    assert!(!b.failed, "actuator {a} fails at a moment read");
    (b.halved, b.proven, b.unsettled.len())
}

pub(super) fn steps_of(m: &Model, span: (f64, f64)) -> Vec<(f64, f64)> {
    m.steps(span).ends.windows(2).map(|w| (w[0], w[1])).collect()
}

pub(super) fn even(span: (f64, f64), n: usize) -> Vec<(f64, f64)> {
    step_moments(span, n).zip(step_moments(span, n).skip(1)).collect()
}

pub(super) fn step_moments(span: (f64, f64), n: usize) -> impl Iterator<Item = f64> {
    (0..=n).map(move |i| if i == n { span.1 } else { span.0 + (span.1 - span.0) * i as f64 / n as f64 })
}

pub(super) fn moments_inside(m: &Model, a: usize, steps: &[(f64, f64)], each: usize) {
    for &s in steps {
        let b = m.effort_bound(a, s).unwrap_or_else(|why| panic!("not bounded over {s:?}: {why}")).0;
        for t in step_moments(s, each) {
            let e = m.at_once(t).effort[a];
            assert!(b.contains(e), "actuator {a} at t {t}, in {s:?}: {e} outside {b:?}");
        }
    }
}

pub(super) fn dense_peak(m: &Model, a: usize, span: (f64, f64), n: usize) -> f64 {
    (0..=n).map(|i| m.at_once(span.0 + (span.1 - span.0) * i as f64 / n as f64).effort[a].abs()).fold(0.0, f64::max)
}

fn gimbal(yaw: &str, pitch: &str, spin: &str, limit: &str) -> String {
    format!(
        r#"(import "std") (gravity 1m/s2 -2m/s2 -9.5m/s2) (t-span 0 1s)
        (body yoke (shape (box 60 20 10)) (attr density 2.7g/cm3) (frame pivot (at (rot-y 20) (move 0 0 40))))
        (body arm (shape (move (box 80 12 8) 40 0 0)) (attr density 2.7g/cm3) (frame tip (at (rot-y 90) (rot-z 25) (move 80 0 0))))
        (body wheel (shape (move (cylinder-z 25 10) 0 0 12)) (attr density 7.8g/cm3))
        (assembly (gimbal (yaw 0) (pitch 0) (spin 0))
          (instance y yoke (at (rot-x 10)) (turn z yaw) (effort-limits -{limit}N*mm {limit}N*mm))
          (instance a arm (frame-of y pivot) (turn y pitch) (effort-limits -{limit}N*mm {limit}N*mm))
          (instance w wheel (frame-of a tip) (turn z spin) (effort-limits -{limit}N*mm {limit}N*mm)))
        (assembly root (instance g (gimbal {yaw} {pitch} {spin})))"#
    )
}

const YAW: &str = "(* 40 (sin (* 200deg/s t)))";
const PITCH: &str = "(+ 10 (* 30 (sin (* 300deg/s t))))";

/// 4500 degrees a step: a bound following the rotation (2900 N mm) never proves +-100; read round it does.
#[test]
fn a_round_rotor_is_bounded_however_fast_it_spins() {
    let src = |angle: &str, limit: f64| {
        format!(
            r#"(import "std") (gravity 0 0 -9.81m/s2) (t-span 0 2s)
        (body rotor (shape (cylinder-z 10 30)) (attr density 7.8g/cm3))
        (assembly (motor (angle 0)) (instance r rotor (at (rot-x 90)) (turn z angle) (effort-limits -{limit}N*mm {limit}N*mm)))
        (assembly root (instance m (motor {angle})))"#
        )
    };
    for rpm in [6000.0, 60000.0, 600000.0] {
        let mut m = model(&src(&format!("(* {} (/ t 1s))", 6.0 * rpm), 100.0));
        let (halved, proven, unsettled) = settled(&m, 0, (0.0, 2.0));
        assert!(halved == 0 && unsettled == 0 && proven == m.steps((0.0, 2.0)).ends.len() - 1, "{rpm} rpm: {halved} halvings, {proven} proven, {unsettled} left");
        let (b, mass) = m.effort_bound(0, (0.0, 0.125)).unwrap();
        assert!(b.hi.max(-b.lo) + mass < 1e-5 * (rpm / 6000.0) * (rpm / 6000.0), "{rpm} rpm: {b:?} +- {mass}");
        every_moment_inside(&mut m, 0, (0.0, 2.0), 300);
        let c = claims(&src(&format!("(* {} (/ t 1s))", 6.0 * rpm), 100.0));
        assert!(c[0].1 == Status::Holds && c[0].3.contains("(0 halvings") && c[0].3.contains("at every moment of the span"), "{rpm} rpm: {c:?}");
    }
    let up = "(* 9000 (/ t 1s) (/ t 1s))";
    let mut m = model(&src(up, 100.0));
    let need = dense_peak(&m, 0, (0.0, 2.0), 300);
    assert!(need > 1.0, "I alpha {need}");
    assert_eq!(settled(&m, 0, (0.0, 2.0)), (0, m.steps((0.0, 2.0)).ends.len() - 1, 0));
    let width = every_moment_inside(&mut m, 0, (0.0, 2.0), 300);
    assert!(width < 1e-5, "its steps' bounds reach {width} of its peak past its range");
    let c = claims(&src(up, 1.05 * need));
    assert!(c[0].1 == Status::Holds && c[0].3.contains("at every moment of the span"), "{c:?}");
    assert_eq!(claims(&src(up, 0.95 * need))[0].1, Status::Fails);
}

#[test]
fn a_flywheel_s_gyroscopic_torque_on_a_swinging_gimbal_is_bounded() {
    let spin = "(* 36000 (/ t 1s))";
    let mut m = model(&gimbal(YAW, PITCH, spin, "100000"));
    let still = model(&gimbal(YAW, PITCH, "0", "100000"));
    let (spun, rest) = (dense_peak(&m, 1, (0.0, 1.0), 1000), dense_peak(&still, 1, (0.0, 1.0), 1000));
    assert!(spun - rest > 40.0, "the arm's motor: {spun} N mm with the wheel spinning, {rest} with it still");
    for a in 0..3 {
        let (halved, proven, unsettled) = settled(&m, a, (0.0, 1.0));
        assert!(unsettled == 0 && halved == 0, "actuator {a}: {halved} halvings, {proven} proven, {unsettled} left");
        let width = every_moment_inside(&mut m, a, (0.0, 1.0), 400);
        assert!(width < 0.1, "actuator {a}: its steps' bounds reach {width} of its peak past its range");
    }
    for (a, joint) in ["y", "a"].into_iter().enumerate() {
        let (peak, name) = (dense_peak(&m, a, (0.0, 1.0), 2000), format!("effort-limits:root/g/{joint}"));
        let of = |limit: f64| claims(&gimbal(YAW, PITCH, spin, &format!("{limit}"))).into_iter().find(|c| c.0 == name).unwrap();
        let over = of(1.02 * peak);
        assert!(over.1 == Status::Holds && over.3.contains("at every moment of the span"), "{over:?}");
        assert_eq!(of(0.98 * peak).1, Status::Fails, "{name} under {peak}");
    }
}

#[test]
fn a_rotor_spun_up_and_reversed_on_a_swinging_arm_is_bounded() {
    for spin in ["(* 18000 (/ t 1s) (/ t 1s))", "(* 10000 (sin (* 360deg/s t)))", "(trapezoid-position t 90000deg/s2 36000deg/s 22000deg)"] {
        let m = model(&gimbal(YAW, PITCH, spin, "100000"));
        let steps = steps_of(&m, (0.0, 1.0));
        for a in 0..3 {
            let (halved, proven, unsettled) = settled(&m, a, (0.0, 1.0));
            assert!(unsettled == 0 && halved == 0, "{spin}, actuator {a}: {halved} halvings, {proven} proven, {unsettled} left");
            moments_inside(&m, a, &steps, 16);
            let width = past_range(&m, a, &steps) / dense_peak(&m, a, (0.0, 1.0), 400);
            assert!(width < 0.1, "{spin}, actuator {a}: its steps' bounds reach {width} of its peak past its range");
        }
        let c = claims(&gimbal(YAW, PITCH, spin, "100000"));
        assert!(c.iter().all(|x| x.1 == Status::Holds && x.3.contains("at every moment of the span")), "{spin}: {c:?}");
    }
}

#[test]
fn gimbals_drawn_at_random_are_inside_their_bounds() {
    let mut draw = draws(0x2545_f491_4f6c_dd1d);
    for case in 0..6 {
        let mut n = |lo: f64, hi: f64| format!("{:.4}", draw(lo, hi));
        let (axis, offset) = [("z", "0 0 9"), ("x", "9 0 0"), ("y", "0 9 0")][case % 3];
        let src = format!(
            r#"(import "std") (gravity {}m/s2 {}m/s2 {}m/s2) (t-span 0 1s)
        (body yoke (shape (box 60 20 10)) (attr density 2.7g/cm3) (frame pivot (at (rot-x {}) (rot-y {}) (move {} 0 40))))
        (body arm (shape (move (box 80 12 8) 40 0 0)) (attr density 2.7g/cm3) (frame tip (at (rot-x {}) (rot-y {}) (rot-z {}) (move 80 {} 0))))
        (body wheel (shape (move (cylinder-{axis} 22 10) {offset})) (attr density 7.8g/cm3))
        (assembly (gimbal (yaw 0) (pitch 0) (spin 0))
          (instance y yoke (at (rot-x {}) (rot-y {})) (turn z yaw) (effort-limits -1e6N*mm 1e6N*mm))
          (instance a arm (frame-of y pivot) (turn y pitch) (effort-limits -1e6N*mm 1e6N*mm))
          (instance w wheel (frame-of a tip) (turn {axis} spin) (effort-limits -1e6N*mm 1e6N*mm)))
        (assembly root (instance g (gimbal (+ (* {} (sin (* {}deg/s t))) (* {} (/ t 1s))) (+ (* {} (cos (* {}deg/s t))) (* {} (/ t 1s) (/ t 1s))) (+ (* {} (/ t 1s)) (* {} (/ t 1s) (/ t 1s))))))"#,
            n(-6.0, 6.0),
            n(-6.0, 6.0),
            n(-9.8, -3.0),
            n(-60.0, 60.0),
            n(-60.0, 60.0),
            n(-20.0, 20.0),
            n(-90.0, 90.0),
            n(-90.0, 90.0),
            n(-90.0, 90.0),
            n(-20.0, 20.0),
            n(-60.0, 60.0),
            n(-60.0, 60.0),
            n(10.0, 60.0),
            n(60.0, 400.0),
            n(-90.0, 90.0),
            n(10.0, 60.0),
            n(60.0, 400.0),
            n(-60.0, 60.0),
            n(-120000.0, 120000.0),
            n(-60000.0, 60000.0),
        );
        let mut m = model(&src);
        let steps = steps_of(&m, (0.0, 1.0));
        for a in 0..3 {
            let (halved, _, unsettled) = settled(&m, a, (0.0, 1.0));
            assert!(unsettled == 0, "case {case}, actuator {a}: {unsettled} steps left after {halved} halvings\n{src}");
            moments_inside(&m, a, &steps, 16);
        }
        if case < 3 {
            let width = every_moment_inside(&mut m, 1, (0.0, 1.0), 100);
            assert!(width.is_finite(), "case {case}: {width}\n{src}");
        }
    }
}

#[test]
fn a_rotor_not_round_keeps_its_departure_in_its_bound() {
    let src = gimbal(YAW, PITCH, "(* 36000 (/ t 1s))", "100000");
    let round = model(&src);
    let fine: Vec<(f64, f64)> = even((0.0, 1.0), 2048).into_iter().step_by(16).collect();
    // The wheel as measured: 153 g, centre 17 mm along its axis, 47,860 g mm2 about it, 25,206 across.
    let (mass, about, across) = (153.15, 47860.0, 25206.0);
    for (what, centre, inertia) in [
        ("off its axis", [0.4, 0.0, 17.0], [[across, 0.0, 0.0], [0.0, across, 0.0], [0.0, 0.0, about]]),
        ("unequal across", [0.0, 0.0, 17.0], [[1.1 * across, 0.0, 0.0], [0.0, across, 0.0], [0.0, 0.0, about]]),
        ("a product with its axis", [0.0, 0.0, 17.0], [[across, 0.0, 300.0], [0.0, across, 0.0], [300.0, 0.0, about]]),
        ("a product across", [0.0, 0.0, 17.0], [[across, 500.0, 0.0], [500.0, across, 0.0], [0.0, 0.0, about]]),
    ] {
        let mut m = model(&src);
        m.set_mass("root/g/w", mass, centre, inertia);
        let mut outside = 0;
        for a in 0..3 {
            moments_inside(&m, a, &even((0.0, 1.0), 16), 64);
            moments_inside(&m, a, &fine, 2);
            for &s in &fine {
                let as_round = round.effort_bound(a, s).unwrap().0;
                outside += [s.0, span_mid(s), s.1].into_iter().filter(|&t| !as_round.contains(m.at_once(t).effort[a])).count();
            }
        }
        assert!(outside > 100, "{what}: the round wheel's bounds hold all but {outside} of its moments, so this shows nothing");
    }
}

#[test]
fn what_departs_from_round_about_a_spin_is_never_read_as_round() {
    let eccentric = |limit: &str| {
        format!(
            r#"(import "std") (gravity 0 0 -9.81m/s2) (t-span 0 2s)
        (body rotor (shape (move (cylinder-z 10 30) 0.05 0 0)) (attr density 7.8g/cm3))
        (assembly (motor (angle 0)) (instance r rotor (at (rot-x 90)) (turn z angle) (effort-limits -{limit}N*mm {limit}N*mm)))
        (assembly root (instance m (motor (* 36000 (/ t 1s)))))"#
        )
    };
    let m = model(&eccentric("1"));
    let peak = dense_peak(&m, 0, (0.0, 2.0), 2880);
    assert!((peak - 0.0361).abs() < 2e-4, "m g r: {peak}");
    moments_inside(&m, 0, &even((0.0, 2.0), 16), 64);
    assert_ne!(claims(&eccentric("0.03"))[0].1, Status::Holds);
    let c = claims(&eccentric("0.05"));
    assert!(c[0].1 == Status::Holds && c[0].3.contains("at every moment of the span"), "{c:?}");
    let child = |limit: &str| {
        format!(
            r#"(import "std") (gravity 0 0 -9.81m/s2) (t-span 0 2s) {BAR}
        (body rotor (shape (cylinder-z 10 30)) (attr density 7.8g/cm3) (frame shaft (at (move 0 0 30))))
        (assembly (motor (angle 0))
          (instance r rotor (at (rot-x 90)) (turn z angle) (effort-limits -{limit}N*mm {limit}N*mm))
          (instance b bar (frame-of r shaft)))
        (assembly root (instance m (motor (* 36000 (/ t 1s)))))"#
        )
    };
    let m = model(&child("1000"));
    let peak = dense_peak(&m, 0, (0.0, 2.0), 2880);
    assert!(peak > 230.0 && peak < 245.0, "the bar's m g r: {peak}");
    moments_inside(&m, 0, &even((0.0, 2.0), 16), 64);
    assert_ne!(claims(&child("200"))[0].1, Status::Holds);
    assert_eq!(claims(&child("300"))[0].1, Status::Holds);
    let cradle = r#"(import "std") (gravity 0 0 -9.81m/s2) (t-span 0 1s)
        (body cradle (shape (box 60 60 6)) (attr density 2.7g/cm3) (frame seat (at (rot-z 30) (move 0 0 20))))
        (body rotor (shape (cylinder-x 12 40)) (attr density 7.8g/cm3) (attr spin-inertia 40000g*mm2))
        (assembly (rig (tilt 0) (spin 0))
          (instance c cradle (at) (turn y tilt) (effort-limits -1e5N*mm 1e5N*mm))
          (instance r rotor (frame-of c seat) (turn x spin) (effort-limits -1e5N*mm 1e5N*mm)))
        (assembly root (instance g (rig (* 50 (sin (* 400deg/s t))) (* 36000 (/ t 1s)))))"#;
    let m = model(cradle);
    for a in 0..2 {
        moments_inside(&m, a, &even((0.0, 1.0), 16), 64);
        moments_inside(&m, a, &even((0.0, 1.0), 2048).into_iter().step_by(16).collect::<Vec<_>>(), 2);
    }
}

#[test]
fn a_load_on_a_spinning_rotor_is_bounded_where_it_reads_no_angle() {
    let src = |frame: &str, load: &str, limit: f64| {
        format!(
            r#"(import "std") (gravity 0 0 -9.81m/s2) (t-span 0 2s)
        (body rotor (shape (cylinder-z 10 30)) (attr density 7.8g/cm3) (frame nose (at (move 0 0 30))) (frame rim (at (move 8 0 15))))
        (assembly (motor (angle 0)) (instance r rotor (at (rot-x 90)) (turn z angle) (effort-limits -{limit}N*mm {limit}N*mm)))
        (assembly root (instance m (motor (* 9000 (/ t 1s) (/ t 1s)))))
        (load drag root/m/r {load} (at (frame-of root/m/r {frame})))"#
        )
    };
    for (frame, load) in [("nose", "(torque 0 40N*mm 0)"), ("nose", "(force 3N 0 -2N) (torque 0 40N*mm 0)")] {
        let mut m = model(&src(frame, load, 1000.0));
        let need = dense_peak(&m, 0, (0.0, 2.0), 500);
        assert!(need > 40.0 && need < 42.0, "{load}: {need}");
        let (halved, proven, unsettled) = settled(&m, 0, (0.0, 2.0));
        assert!(halved == 0 && unsettled == 0, "{load}: {halved} halvings, {proven} proven, {unsettled} left");
        every_moment_inside(&mut m, 0, (0.0, 2.0), 300);
        let c = claims(&src(frame, load, 1.02 * need));
        assert!(c[0].1 == Status::Holds && c[0].3.contains("at every moment of the span"), "{load}: {c:?}");
        assert_eq!(claims(&src(frame, load, 0.98 * need))[0].1, Status::Fails, "{load}");
    }
    let off = "(force 0.5N 0 0)";
    let m = model(&src("rim", off, 1000.0));
    let peak = dense_peak(&m, 0, (0.0, 2.0), 2880);
    assert!(peak > 5.0 && peak < 5.3, "I alpha and the pull's 4 N mm: {peak}");
    moments_inside(&m, 0, &even((0.0, 2.0), 16), 64);
    assert_ne!(claims(&src("rim", off, 4.0))[0].1, Status::Holds);
    let c = claims(&src("rim", off, 6.0));
    assert!(c[0].1 == Status::Holds && c[0].3.contains("at every moment of the span"), "{c:?}");
}

#[test]
fn a_wheel_turned_by_its_placement_is_bounded_at_speed() {
    for wheel in ["(instance w wheel (at (rot-z (* -2 a))))", "(instance w wheel (at (rot-z (* -2 a)) (move 60 0 0)))", "(instance g (geared a) (at (rot-x 70) (move 60 0 0)))"] {
        let src = |limit: f64| {
            format!(
                r#"(import "std") (gravity 0 0 -9.81m/s2) (t-span 0 2s)
        (body rotor (shape (cylinder-z 4 40)) (attr density 7.85g/cm3))
        (body wheel (shape (cylinder-z 25 10)) (attr density 7.8g/cm3))
        (assembly (geared (a 0)) (instance w wheel (at (rot-z (* -2 a)))))
        (assembly (drive (a 0)) (instance r rotor (at (rot-x 90)) (turn z a) (effort-limits -{limit}N*mm {limit}N*mm)) {wheel})
        (assembly root (instance d (drive (* 9000 (/ t 1s) (/ t 1s)))))"#
            )
        };
        let mut m = model(&src(1000.0));
        let need = dense_peak(&m, 0, (0.0, 2.0), 300);
        assert!(need > 55.0 && need < 65.0, "{wheel}: four times the wheel's I alpha, {need}");
        assert_eq!(settled(&m, 0, (0.0, 2.0)), (0, m.steps((0.0, 2.0)).ends.len() - 1, 0), "{wheel}");
        every_moment_inside(&mut m, 0, (0.0, 2.0), 300);
        let c = claims(&src(1.05 * need));
        assert!(c[0].1 == Status::Holds && c[0].3.contains("at every moment of the span"), "{wheel}: {c:?}");
        assert_eq!(claims(&src(0.95 * need))[0].1, Status::Fails, "{wheel}");
    }
}

#[test]
fn rotors_geared_to_two_coordinates_are_bounded_at_speed() {
    let src = r#"(import "std") (gravity 0m/s2 -6m/s2 -7.5m/s2) (t-span 0 1s)
        (body yoke (shape (box 60 20 10)) (attr density 2.7g/cm3) (frame left (at (rot-x 90) (move 0 30 20))) (frame right (at (rot-y 90) (move 0 -30 20))))
        (body rotor (shape (move (cylinder-z 12 20) 0 0 6)) (attr density 7.8g/cm3))
        (assembly (diff (yaw 0) (a 0) (b 0))
          (instance y yoke (at) (turn z yaw) (effort-limits -1e5N*mm 1e5N*mm))
          (instance p rotor (frame-of y left) (turn z (+ a b)) (effort-limits -1e5N*mm 1e5N*mm))
          (instance q rotor (frame-of y right) (turn z (- a b)) (effort-limits -1e5N*mm 1e5N*mm)))
        (assembly root (instance d (diff (* 50 (sin (* 250deg/s t))) (* 36000 (/ t 1s)) (* 9000 (/ t 1s) (/ t 1s)))))"#;
    let mut m = model(src);
    let steps = steps_of(&m, (0.0, 1.0));
    for a in 0..3 {
        assert_eq!(settled(&m, a, (0.0, 1.0)), (0, steps.len(), 0), "actuator {a}");
        moments_inside(&m, a, &steps, 16);
    }
    every_moment_inside(&mut m, 1, (0.0, 1.0), 100);
    let c = claims(src);
    assert!(c.iter().all(|x| x.1 == Status::Holds && x.3.contains("at every moment of the span")), "{c:?}");
}

fn ridden(rotor: &str, riders: &str) -> String {
    format!(
        r#"(import "std") (gravity 0 0 -9.81m/s2) (t-span 0 2s)
        (body rotor (shape (cylinder-z 4 40)) (attr density 7.85g/cm3) (frame shaft (at (move 0 0 20))))
        (body bar (shape (move (box 30 4 4) 10 0 0)) (attr density 2.7g/cm3) (frame tip (at (move 20 0 0))))
        (body nub (shape (move (box 4 4 4) 3 0 0)) (attr density 7.8g/cm3))
        (assembly (m (a 0))
          (instance r rotor (at {rotor}) (turn z a) (effort-limits -1000N*mm 1000N*mm))
          {riders})
        (assembly root (instance i (m (* 9000 (/ t 1s) (/ t 1s)))))"#
    )
}

#[test]
fn bodies_riding_a_spin_through_floats_are_bounded_at_speed() {
    let mut cases: Vec<(String, String)> = [
        ("(rot-x 30)", "(instance b bar (frame-of r shaft))"),
        ("(rot-x 30) (rot-y 43)", "(instance b bar (at (rot-z 17) (frame-of r shaft)))"),
        ("(rot-y 37) (rot-x -21) (rot-z 64)", "(instance b bar (at (rot-z 31) (move 3 0 0) (frame-of r shaft))) (instance n nub (frame-of b tip))"),
        ("(rot-x 90)", "(instance b bar (at (rot-x 30) (rot-y 43) (frame-of r shaft)))"),
        ("(rot-x 90)", "(instance b bar (at (rot-z (* -2 a)) (rot-x 30) (move 60 0 0))) (instance n nub (frame-of b tip))"),
        ("(rot-x 30)", "(instance b bar (at (rot-z (* 3 a)) (rot-y 37) (rot-x -21) (move 60 0 10))) (instance n nub (at (rot-z 31) (frame-of b tip)))"),
        ("(rot 0.3 -0.5 0.8 37)", "(instance b bar (frame-of r shaft))"),
        ("(rot 0.3 -0.5 0.8 37)", "(instance b bar (at (rot 0.2 0.7 -0.4 23) (move 3 0 0) (frame-of r shaft)))"),
        ("(rot 0.3 -0.5 0.8 37)", "(instance b bar (at (rot-z (* -2 a)) (rot 0.3 -0.5 0.8 37) (move 60 0 0))) (instance n nub (frame-of b tip))"),
    ]
    .map(|(a, b)| (a.to_string(), b.to_string()))
    .into();
    let mut seed = 0x9e3779b97f4a7c15u64;
    let mut draw = |lo: f64, hi: f64| {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        lo + (hi - lo) * (seed >> 11) as f64 / (1u64 << 53) as f64
    };
    for k in 0..4 {
        let rotor = format!("(rot-x {:.2}) (rot-y {:.2}) (rot-z {:.2})", draw(-89.0, 89.0), draw(-89.0, 89.0), draw(0.0, 359.0));
        let turn = draw(1.0, 359.0);
        let rider = match k % 2 {
            0 => format!("(instance b bar (at (rot-z {turn:.2}) (rot-x {:.2}) (move {:.1} 0 0) (frame-of r shaft)))", draw(1.0, 89.0), draw(-5.0, 5.0)),
            _ => format!("(instance b bar (at (rot-z (* -2 a)) (rot-y {:.2}) (move 60 0 0))) (instance n nub (at (rot-z {turn:.2}) (frame-of b tip)))", draw(1.0, 89.0)),
        };
        cases.push((rotor, rider));
    }
    for (rotor, riders) in &cases {
        let src = ridden(rotor, riders);
        let mut m = model(&src);
        let s = m.steps((0.0, 2.0));
        assert!(s.ends.len() < 60 && s.loose.is_empty(), "{rotor} {riders}: {} steps, {} loose", s.ends.len() - 1, s.loose.len());
        assert_eq!(settled(&m, 0, (0.0, 2.0)), (0, s.ends.len() - 1, 0), "{rotor} {riders}");
        every_moment_inside(&mut m, 0, (0.0, 2.0), 300);
        let c = claims(&src);
        assert!(c[0].1 == Status::Holds && c[0].3.contains("at every moment of the span"), "{rotor} {riders}: {c:?}");
    }
}

#[test]
fn what_only_nearly_rides_a_spin_is_not_read_as_riding_it() {
    for riders in [
        "(instance b bar (at (rot-z (* 1e-6 a)) (frame-of r shaft)))",
        "(instance b bar (at (rot-z (* 1e-4 a)) (frame-of r shaft)))",
        "(instance b bar (at (rot-z (* 1e-2 a)) (frame-of r shaft)))",
        "(instance b bar (at (rot-x (* 0.0057 (sin (* 90deg/s t)))) (frame-of r shaft)))",
        "(instance b bar (at (move 0 0 (* 1e-3 a)) (frame-of r shaft)))",
        "(instance b bar (at (rot-z a) (rot-x 90.1)))",
        "(instance b bar (at (rot 0.3 -0.5 0.8 (* 1e-3 a)) (frame-of r shaft)))",
        "(instance b bar (at (rot-z (* -3 a)) (move 15 0 0) (frame-of r shaft)))",
    ] {
        let src = ridden("(rot-x 90)", riders);
        let m = model(&src);
        let basis = m.steps((0.0, 2.0)).basis;
        assert!(!basis.contains("root/i/r with root/i/b"), "{riders}: {basis}");
        moments_inside(&m, 0, &even((0.0, 2.0), 16), 64);
    }
}
