use super::bounded::{dense_peak, even, every_moment_inside, moments_inside, past_range, settled, step_moments, steps_of};
use super::{asserts_at, claims, draws, model};
use crate::Model;
use ink_core::eval::span_mid;
use ink_core::interval::I;
use ink_lang::Steps;
use ink_lang::claims::Status;

fn slide(spans: &[f64], motion: &str, load: &str) -> String {
    let motors: String = spans.iter().enumerate().map(|(i, s)| format!("(instance m{i} motor (at (move 0 {} 0)) (slide x s) (effort-limits -{s}N {s}N))", 60 * (i + 1))).collect();
    format!(
        r#"(import "std") (gravity 2m/s2 -3m/s2 -9.3m/s2) (t-span 0 1s)
        (body cart (shape (box 50 40 30)) (attr density 2.7g/cm3))
        (body motor (shape (cylinder-z 8 12)) (attr density 7.8g/cm3))
        (assembly (axis (s 0)) (instance c cart (at (rot-z 20) (rot-y 15)) (slide x s)) {motors})
        (assembly root (instance a (axis {motion})))
        {load}"#
    )
}

fn shaft(spans: &[f64], stall: Option<f64>, motion: &str) -> String {
    let mut motors: String =
        spans.iter().enumerate().map(|(i, s)| format!("(instance m{i} disc (at (move 0 {} 0)) (turn y angle) (effort-limits -{s}N*mm {s}N*mm))", -12 * (i + 1) as i32)).collect();
    if let Some(stall) = stall {
        motors += &format!(
            "(instance dc disc (at (move 0 30 0)) (turn y angle) (effort-limits (dc-torque-min {stall}N*mm 60rpm 1.4 1.4 (+ 0deg/s (diff angle t))) (dc-torque-max {stall}N*mm 60rpm 1.4 1.4 (+ 0deg/s (diff angle t)))))"
        );
    }
    format!(
        r#"(import "std") (gravity 0 0 -9.81m/s2) (t-span 0 2s)
        (body arm (shape (move (box 200 20 10) 100 0 0)) (attr material "aluminum-6061"))
        (body disc (shape (cylinder-y 15 6)) (attr density 7.8g/cm3))
        (assembly (joint (angle 0)) (instance arm arm (at) (turn y angle)) {motors})
        (assembly root (instance j (joint {motion})))"#
    )
}

fn gantry(spans: [f64; 3], ratio: &str) -> String {
    format!(
        r#"(import "std") (gravity 1m/s2 -2m/s2 -9.5m/s2) (t-span 0 1s)
        (body carriage (shape (box 80 30 20)) (attr density 2.7g/cm3))
        (body head (shape (box 30 30 30)) (attr density 7.8g/cm3))
        (body rotor (shape (cylinder-z 6 10)) (attr density 7.8g/cm3))
        (assembly (stage (x 0) (y 0))
          (instance c carriage (at) (slide x x))
          (instance h head (frame-of c) (slide y y))
          (instance mx rotor (at (move 0 -100 0)) (slide x x) (effort-limits -{}N {}N))
          (instance my rotor (at (move 0 -150 0)) (slide x y) (effort-limits -{}N {}N))
          (instance mxy rotor (at (move 0 -200 0)) (slide x {ratio}) (effort-limits -{}N {}N)))
        (assembly root (instance s (stage (* 60 (sin (* 200deg/s t))) (+ (* 40 (cos (* 300deg/s t))) (* 30 (/ t 1s) (/ t 1s))))))"#,
        spans[0], spans[0], spans[1], spans[1], spans[2], spans[2]
    )
}

#[test]
fn drives_sharing_a_coordinate_are_inside_their_bounds() {
    let motion = "(+ (* 70 (sin (* 270deg/s t))) (* 40 (/ t 1s) (/ t 1s)))";
    let load = "(load push root/a/c (force (* 1N (+ 2 (cos (* 400deg/s t)))) (* 0.5N (sin (* 100deg/s t))) 1N))";
    for spans in [[5.0, 5.0], [10.0, 5.0], [50.0, 5.0]] {
        let mut m = model(&slide(&spans, motion, load));
        for a in 0..2 {
            let width = every_moment_inside(&mut m, a, (0.0, 1.0), 400);
            assert!(width < 0.05, "{spans:?}, motor {a}: its steps' bounds reach {width} of its peak past its range");
        }
        let e = m.at_once(0.3).effort;
        let w = spans[1] * spans[1] / (spans[0] * spans[0]);
        assert!((e[1] / e[0] - w).abs() < 1e-9 * w, "{spans:?}: {e:?}");
    }
    let mut m = model(&shaft(&[100.0, 300.0, 1000.0], Some(400.0), "(* 45deg (sin (* 180deg/s t)))"));
    for a in 0..4 {
        let width = every_moment_inside(&mut m, a, (0.0, 2.0), 400);
        assert!(width < 0.05, "shaft, motor {a}: its steps' bounds reach {width} of its peak past its range");
    }
    for (ratio, most) in [("(+ x y)", 0.1), ("(+ x y (* 8 (sin (* 0.02 x))) (* 0.002 y y))", 1.5)] {
        let mut m = model(&gantry([20.0, 15.0, 30.0], ratio));
        for a in 0..3 {
            let width = every_moment_inside(&mut m, a, (0.0, 1.0), 400);
            assert!(width < most, "gantry {ratio}, motor {a}: its steps' bounds reach {width} of its peak past its range");
        }
        let steps = steps_of(&m, (0.0, 1.0));
        let quarters: Vec<(f64, f64)> = steps.iter().flat_map(|&s| even(s, 4)).collect();
        moments_inside(&m, 2, &quarters, 16);
        let (whole, quartered) = (past_range(&m, 2, &steps), past_range(&m, 2, &quarters));
        assert!(quartered < whole / 3.0, "gantry {ratio}: quartered, its bounds reach {quartered} past its range, whole {whole}");
    }
}

#[test]
fn a_shared_or_moving_drive_s_peak_close_under_its_limit_is_proven() {
    let motion = "(* 45deg (sin (* 180deg/s t)))";
    let shared = |limit: f64| shaft(&[limit, limit / 2.0], None, motion);
    let ram = |limit: f64| rocker(limit, "(+ 10 (* 40 (sin (* 180deg/s t))))");
    let cases: [(&dyn Fn(f64) -> String, &str); 2] = [(&shared, "effort-limits:root/j/m0"), (&ram, "effort-limits:root/r/ram")];
    for (src, name) in cases {
        let m = model(&src(1000.0));
        let a = m.actuators.iter().position(|x| name.ends_with(&x.path)).unwrap();
        let peak = dense_peak(&m, a, (0.0, 2.0), 4000);
        let of = |limit: f64| claims(&src(limit)).into_iter().find(|c| c.0 == name).unwrap();
        let over = of(1.01 * peak);
        assert!(over.1 == Status::Holds && over.3.contains("at every moment of the span"), "{name} at {peak}: {over:?}");
        assert_eq!(of(0.99 * peak).1, Status::Fails, "{name} under {peak}");
    }
}

fn rocker(limit: f64, motion: &str) -> String {
    format!(
        r#"(import "std") (gravity 0 -9.81m/s2 0) (t-span 0 2s)
        (body arm (shape (move (box 120 16 8) 60 0 0)) (attr density 2.7g/cm3))
        (body ram (shape (box 20 12 12)) (attr density 7.8g/cm3))
        (assembly (rock (th 0))
          (instance arm arm (at) (turn z th))
          (instance ram ram (at (move 0 -40 0)) (slide x (* 60 (sin (* 1deg th)))) (effort-limits -{limit}N {limit}N)))
        (assembly root (instance r (rock {motion})))"#
    )
}

#[test]
fn a_bump_between_the_moments_read_on_shared_drives_is_caught() {
    let src = |limit: f64| {
        format!(
            r#"(import "std") (gravity 0 0 0) (t-span 0 1s)
        (body block (shape (box 50 50 50)) (attr mass 1000g))
        (assembly (axis (s 0))
          (instance c block (at) (slide x s) (effort-limits -{limit}N {limit}N))
          (instance d block (at (move 0 100 0)) (slide x s) (effort-limits -{}N {}N)))
        (assembly root (instance m (axis 0)))
        (load push root/m/c (force (* 1N (+ 10 (* 5 (exp (neg (square (/ (- t 0.3141s) 0.0002s))))))) 0 0))"#,
            limit / 2.0,
            limit / 2.0
        )
    };
    let even = Steps { ends: (0..=16).map(|k| k as f64 / 16.0).collect(), unchecked: Vec::new(), loose: Vec::new(), basis: String::new() };
    let tight = model(&src(11.5));
    assert!(even.ends.windows(2).all(|w| tight.at(span_mid((w[0], w[1]))).margin(0) > 3.4), "every even step's middle holds");
    let plan = tight.bounded(0).unwrap();
    let b = tight.bound_steps(0, 0.0, &plan, &even);
    assert!(b.failed, "the bump fails");
    let inside = b.steps.ends.windows(2).map(|w| span_mid((w[0], w[1]))).filter(|t| (t - 0.3141).abs() < 0.0002);
    assert!(inside.clone().any(|t| tight.at(t).margin(0) < 0.0), "a moment read inside the bump: {:?}", inside.collect::<Vec<_>>());
    assert_eq!(claims(&src(11.5)).iter().find(|c| c.0 == "effort-limits:root/m/c").unwrap().1, Status::Fails);
    let wide = model(&src(12.5));
    let b = wide.bound_steps(0, 0.0, &wide.bounded(0).unwrap(), &even);
    assert!(!b.failed && b.unsettled.is_empty(), "all proven: {} halvings", b.halved);
    let c = claims(&src(12.5));
    assert!(c.iter().all(|x| x.1 == Status::Holds && x.3.contains("at every moment of the span")), "{c:?}");
}

#[test]
fn drives_whose_ratio_moves_are_inside_their_bounds() {
    let mut m = model(&rocker(100.0, "(+ 10 (* 40 (sin (* 180deg/s t))))"));
    let width = every_moment_inside(&mut m, 0, (0.0, 2.0), 400);
    assert!(width < 0.05, "rocker: its steps' bounds reach {width} of its peak past its range");
    let growing = r#"(import "std") (gravity 0 0 -9.81m/s2) (t-span 0 1s)
        (body block (shape (box 40 40 40)) (attr density 7.8g/cm3))
        (assembly (lift (s 0)) (instance c block (at) (slide z (+ s (* 0.002 s s))) (effort-limits -20N 20N)))
        (assembly root (instance a (lift (+ (* 80 (sin (* 300deg/s t))) (* 50 (/ t 1s))))))"#;
    let mut m = model(growing);
    let width = every_moment_inside(&mut m, 0, (0.0, 1.0), 400);
    assert!(width < 0.05, "growing: its steps' bounds reach {width} of its peak past its range");
    for third in ["", "(instance m3 rotor (at (move 0 -250 0)) (slide y (+ y (* 0.1 x) (* 6 (cos (* 0.03 y))))) (effort-limits -12N 12N))"] {
        let mut m = model(&stages(third));
        for a in 0..m.actuators.len() {
            let width = every_moment_inside(&mut m, a, (0.0, 1.0), 400);
            assert!(width.is_finite(), "stages {third}, motor {a}: {width}");
        }
    }
}

fn stages(third: &str) -> String {
    format!(
        r#"(import "std") (gravity 1m/s2 -2m/s2 -9.5m/s2) (t-span 0 1s)
        (body carriage (shape (box 80 30 20)) (attr density 2.7g/cm3))
        (body head (shape (box 30 30 30)) (attr density 7.8g/cm3))
        (body rotor (shape (cylinder-z 6 10)) (attr density 7.8g/cm3))
        (assembly (stage (x 0) (y 0))
          (instance c carriage (at) (slide x x))
          (instance h head (frame-of c) (slide y y))
          (instance m1 rotor (at (move 0 -100 0)) (slide x (+ x (* 0.3 y) (* 10 (sin (* 0.02 y))))) (effort-limits -15N 15N))
          (instance m2 rotor (at (move 0 -150 0)) (slide x (+ y (* -0.2 x) (* 0.001 x x)))
            (effort-limits (- (* 0.05N (abs (/ (+ 0mm/s (diff y t)) 1mm/s))) 25N) (- 25N (* 0.05N (abs (/ (+ 0mm/s (diff y t)) 1mm/s))))))
          {third})
        (assembly root (instance s (stage (* 60 (sin (* 200deg/s t))) (+ (* 40 (cos (* 300deg/s t))) (* 30 (/ t 1s) (/ t 1s))))))"#
    )
}

/// The least-squares split by hand: tau2 = (r fx + e fy) / (2 r + e^2), r = 1e-4.
#[test]
fn nearly_parallel_strong_drives_beside_a_weak_one_are_inside_their_bounds() {
    for e in ["1e-6", "1e-9", "1e-12", "1e-15"] {
        let src = format!(
            r#"(import "std") (gravity 1m/s2 -2m/s2 -9.5m/s2) (t-span 0 1s)
            (body carriage (shape (box 80 30 20)) (attr density 2.7g/cm3))
            (body head (shape (box 30 30 30)) (attr density 7.8g/cm3))
            (body rotor (shape (cylinder-z 6 10)) (attr density 7.8g/cm3))
            (assembly (stage (x 0) (y 0))
              (instance c carriage (at) (slide x x))
              (instance h head (frame-of c) (slide y y))
              (instance m1 rotor (at (move 0 -100 0)) (slide x x) (effort-limits -100N 100N))
              (instance m2 rotor (at (move 0 -150 0)) (slide x (+ x (* {e} y))) (effort-limits -100N 100N))
              (instance m3 rotor (at (move 0 -200 0)) (slide y y) (effort-limits -1N 1N)))
            (assembly root (instance s (stage (* 60 (sin (* 200deg/s t))) (+ (* 40 (cos (* 300deg/s t))) (* 30 (/ t 1s) (/ t 1s))))))"#
        );
        let mut m = model(&src);
        let e: f64 = e.parse().unwrap();
        for t in [0.0, 0.25, 0.5, 0.8] {
            let at = m.at_once(t);
            let (fx, fy, r) = (at.f[0], at.f[1], 1e-4);
            let n = 2.0 * r + e * e;
            let want = [(r * fx + e * e * fx - e * fy) / n, (r * fx + e * fy) / n, r * (2.0 * fy - e * fx) / n];
            let size = want.iter().chain(&at.effort).map(|x| x.abs()).fold(0.0, f64::max);
            let worst = at.effort.iter().zip(want).map(|(g, w)| (g - w).abs()).fold(0.0, f64::max);
            assert!(worst <= 1e-12 * size, "e {e}, t {t}: {:?}, not {want:?}", at.effort);
        }
        for a in 0..3 {
            let width = every_moment_inside(&mut m, a, (0.0, 1.0), 400);
            assert!(width.is_finite(), "e {e}, motor {a}: {width}");
        }
    }
}

#[test]
fn strong_and_weak_drives_with_high_weight_ratio_are_inside_their_bounds() {
    let src = r#"(import "std") (gravity 1m/s2 -2m/s2 -9.5m/s2) (t-span 0 1s)
        (body carriage (shape (box 80 30 20)) (attr density 2.7g/cm3))
        (body head (shape (box 30 30 30)) (attr density 7.8g/cm3))
        (body rotor (shape (cylinder-z 6 10)) (attr density 7.8g/cm3))
        (assembly (stage (x 0) (y 0))
          (instance c carriage (at) (slide x x))
          (instance h head (frame-of c) (slide y y))
          (instance m1 rotor (at (move 0 -100 0)) (slide x (* 100 (+ x (* 0.5 y)))) (effort-limits -10000N 10000N))
          (instance m2 rotor (at (move 0 -150 0)) (slide x (* 100 (+ x (* 0.51 y)))) (effort-limits -10000N 10000N))
          (instance m3 rotor (at (move 0 -200 0)) (slide x (+ (* 0.3 x) y)) (effort-limits -0.01N 0.01N)))
        (assembly root (instance s (stage (* 60 (sin (* 200deg/s t))) (+ (* 40 (cos (* 300deg/s t))) (* 30 (/ t 1s) (/ t 1s))))))"#;
    let mut m = model(src);
    for a in 0..3 {
        let width = every_moment_inside(&mut m, a, (0.0, 1.0), 200);
        assert!(width.is_finite(), "motor {a}: {width}");
    }
}

#[test]
fn a_ram_through_its_dead_point_leaves_those_steps_to_their_moments() {
    let src = rocker(1e6, "(* 90 (/ t 1s))");
    let m = model(&src);
    let steps = steps_of(&m, (0.0, 2.0));
    let (mut bounded, mut left) = (0, 0);
    for &s in &steps {
        match m.effort_bound(0, s) {
            Ok(_) => {
                moments_inside(&m, 0, &[s], 16);
                bounded += 1;
            }
            Err(_) => {
                assert!(s.0 < 1.0 + 0.2 && s.1 > 1.0 - 0.2, "{s:?} left far from the dead point");
                left += 1;
            }
        }
    }
    assert!(left > 0 && bounded > left, "{bounded} bounded, {left} left");
    let step = steps.iter().find(|s| s.0 <= 1.0 && 1.0 <= s.1).unwrap();
    assert!(m.effort_bound(0, *step).is_err(), "the dead point's step {step:?} has no bound");
    let c = claims(&src);
    assert!(!c[0].3.contains("at every moment of the span"), "{c:?}");
    let near = model(&rocker(1e6, "(* 89 (/ t 1s) (- 2 (/ t 1s)))"));
    for s in near.steps((0.0, 2.0)).ends.windows(2).map(|w| (w[0], w[1])) {
        moments_inside(&near, 0, &[s], 16);
    }
}

#[test]
fn a_fast_rotor_held_by_shared_motors_is_bounded() {
    let src = r#"(import "std") (gravity 0 0 -9.81m/s2) (t-span 0 2s)
        (body rotor (shape (cylinder-z 20 30)) (attr density 7.8g/cm3))
        (assembly (motor (angle 0))
          (instance r rotor (at (rot-x 90)) (turn z angle) (effort-limits -300N*mm 300N*mm))
          (instance s rotor (at (rot-x 90) (move 0 0 40)) (turn z angle) (effort-limits -100N*mm 100N*mm)))
        (assembly root (instance m (motor (* 36000 (sin (* 90deg/s t))))))"#;
    let mut m = model(src);
    for a in 0..2 {
        let (halved, proven, unsettled) = settled(&m, a, (0.0, 2.0));
        assert!(unsettled == 0 && halved == 0, "motor {a}: {halved} halvings, {proven} proven, {unsettled} left");
        every_moment_inside(&mut m, a, (0.0, 2.0), 300);
    }
    let e = m.at_once(0.7).effort;
    assert!((e[1] / e[0] - 1.0 / 9.0).abs() < 1e-9, "{e:?}");
}

#[test]
fn shared_and_moving_drives_drawn_at_random_are_inside_their_bounds() {
    let mut draw = draws(0xd1b5_4a32_d192_ed03);
    let mut shared = 0;
    for case in 0..30 {
        let nq = 1 + case % 2;
        let nd = nq + (case / 2) % 3;
        shared += usize::from(nd > nq);
        let mut motors = String::new();
        for d in 0..nd {
            let (own, travel) = drawn_travel(d, nq, &mut draw);
            let span = draw(3.0, 60.0);
            let limits = if d % 3 == 2 {
                let k = draw(0.005, 0.03);
                format!("(- (* {k:.4}N (abs (/ (+ 0mm/s (diff {0} t)) 1mm/s))) {span:.3}N) (- {span:.3}N (* {k:.4}N (abs (/ (+ 0mm/s (diff {0} t)) 1mm/s))))", own)
            } else {
                format!("-{span:.3}N {span:.3}N")
            };
            motors += &format!("(instance m{d} rotor (at (move 0 {} 0)) (slide {} {travel}) (effort-limits {limits}))", -60 * (d + 1) as i64, ["x", "y", "z"][d % 3]);
        }
        let src = drawn_stage(nq, &motors, &mut draw);
        let mut m = model(&src);
        for a in 0..nd {
            let width = every_moment_inside(&mut m, a, (0.0, 1.0), 400);
            assert!(width.is_finite(), "case {case}, motor {a}: {width}\n{src}");
        }
    }
    assert!(shared >= 15, "{shared} cases share a coordinate");
}

fn drawn_travel(d: usize, nq: usize, draw: &mut impl FnMut(f64, f64) -> f64) -> (&'static str, String) {
    let names = ["x", "y"];
    let own = d % nq;
    let mut travel = format!("(* {:.4} {})", draw(0.6, 1.5) * if draw(0.0, 1.0) < 0.3 { -1.0 } else { 1.0 }, names[own]);
    if nq == 2 {
        travel = format!("(+ {travel} (* {:.4} {}))", draw(-0.3, 0.3), names[1 - own]);
    }
    let (amp, freq) = (draw(0.0, 6.0), draw(0.005, 0.02));
    (names[own], format!("(+ {travel} (* {amp:.4} (sin (* {freq:.5} {}))))", names[own]))
}

fn drawn_stage(nq: usize, motors: &str, draw: &mut impl FnMut(f64, f64) -> f64) -> String {
    let (params, head, motion) = if nq == 2 {
        (
            "(x 0) (y 0)",
            "(instance h head (frame-of c) (slide y y))",
            format!(
                "{} {}",
                format_args!("(+ (* {:.3} (sin (* {:.2}deg/s t))) (* {:.3} (/ t 1s)))", draw(10.0, 60.0), draw(60.0, 400.0), draw(-40.0, 40.0)),
                format_args!("(+ (* {:.3} (cos (* {:.2}deg/s t))) (* {:.3} (/ t 1s) (/ t 1s)))", draw(10.0, 60.0), draw(60.0, 400.0), draw(-40.0, 40.0))
            ),
        )
    } else {
        ("(x 0)", "(instance h head (frame-of c))", format!("(+ (* {:.3} (sin (* {:.2}deg/s t))) (* {:.3} (/ t 1s)))", draw(10.0, 80.0), draw(60.0, 400.0), draw(-40.0, 40.0)))
    };
    format!(
        r#"(import "std") (gravity {:.3}m/s2 {:.3}m/s2 {:.3}m/s2) (t-span 0 1s)
            (body carriage (shape (box 80 30 20)) (attr density 2.7g/cm3))
            (body head (shape (box 30 30 30)) (attr density 7.8g/cm3))
            (body rotor (shape (cylinder-z 6 10)) (attr density 7.8g/cm3))
            (assembly (stage {params}) (instance c carriage (at (rot-z {:.2})) (slide x x)) {head} {motors})
            (assembly root (instance s (stage {motion})))
            (load push root/s/h (force (* {:.3}N (sin (* {:.1}deg/s t))) {:.3}N {:.3}N))"#,
        draw(-4.0, 4.0),
        draw(-4.0, 4.0),
        draw(-9.8, -3.0),
        draw(-30.0, 30.0),
        draw(-3.0, 3.0),
        draw(60.0, 600.0),
        draw(-2.0, 2.0),
        draw(-2.0, 2.0),
    )
}

fn inside_where_bounded(m: &mut Model, a: usize, steps: &[(f64, f64)], each: usize) -> usize {
    let bounds: Vec<((f64, f64), (I, f64))> = steps.iter().filter_map(|&s| Some((s, m.effort_bound(a, s).ok()?))).collect();
    for &(s, (b, _)) in &bounds {
        for t in step_moments(s, each) {
            let e = m.at_once(t).effort[a];
            assert!(b.contains(e), "actuator {a} at t {t}, in {s:?}: {e} outside {b:?}");
        }
    }
    for j in 0..m.mass_source_count() {
        for by in [1.0, -1.0] {
            m.move_source(j, by);
            for &(s, (b, mass)) in bounds.iter().step_by(4) {
                for t in [s.0, span_mid(s), s.1] {
                    let e = m.at_once(t).effort[a];
                    assert!(b.lo - mass <= e && e <= b.hi + mass, "source {j} at {by}: actuator {a} at t {t} in {s:?}: {e} outside {b:?} +- {mass}");
                }
            }
            m.move_source(j, -by);
        }
    }
    bounds.len()
}

fn block(rating: f64, others: &str, motion: &str, load: &str) -> String {
    format!(
        r#"(import "std") (gravity 0 0 -9.81m/s2) (t-span 0 1s)
        (body block (shape (box 50 50 50)) (attr mass 1000g))
        (body motor (shape (cylinder-z 8 12)) (attr density 7.8g/cm3))
        (assembly (axis (s 0))
          (instance c block (at) (slide x s) (effort-limits -{rating}N {rating}N))
          {others})
        (assembly root (instance m (axis {motion})))
        {load}"#
    )
}

const SWING: &str = "(+ (* 60 (sin (* 270deg/s t))) (* 40 (/ t 1s) (/ t 1s)))";

#[test]
fn a_drive_held_at_a_fixed_effort_takes_it_first_over_each_step() {
    let line = "(- 2N (* 0.01N (/ (+ 0mm/s (diff s t)) 1mm/s)))";
    let cases = [
        "(instance d motor (at (move 0 100 0)) (slide x s) (effort-limits 2N 2N))".to_string(),
        format!("(instance d motor (at (move 0 100 0)) (slide x s) (effort-limits {line} {line}))"),
        "(instance d motor (at (move 0 100 0)) (slide x (+ s (* 0.002 s s))) (effort-limits 2N 2N))".to_string(),
        "(instance d motor (at (move 0 100 0)) (slide x s) (effort-limits 2N 2N)) (instance e motor (at (move 0 200 0)) (slide x s) (effort-limits -3N -3N))".to_string(),
    ];
    for others in &cases {
        let mut m = model(&block(50.0, others, SWING, ""));
        assert!(m.actuators.iter().skip(1).all(|x| x.held()), "{others}: held");
        for t in [0.1, 0.45, 0.8] {
            let at = m.at_once(t);
            let held: f64 = (1..at.effort.len()).map(|d| at.effort[d] * at.bm[d][0]).sum();
            let want = at.f[0] - held;
            assert!((at.effort[0] - want).abs() <= 1e-12 * at.f[0].abs().max(held.abs()), "{others} at {t}: {} not {want}", at.effort[0]);
        }
        let steps = steps_of(&m, (0.0, 1.0));
        assert_eq!(inside_where_bounded(&mut m, 0, &steps, 24), steps.len(), "{others}: every step bounded");
        let peak = dense_peak(&m, 0, (0.0, 1.0), 4000);
        let past = past_range(&m, 0, &steps);
        assert!(past < 0.05 * peak, "{others}: its steps' bounds reach {past} past its range, its peak {peak}");
        let of = |rating: f64| claims(&block(rating, others, SWING, "")).into_iter().find(|c| c.0 == "effort-limits:root/m/c").unwrap();
        let over = of(1.01 * peak);
        assert!(over.1 == Status::Holds && over.3.contains("at every moment of the span"), "{others} at {peak}: {over:?}");
        assert_eq!(of(0.99 * peak).1, Status::Fails, "{others} under {peak}");
    }
}

#[test]
fn a_ripple_s_crest_beside_a_held_drive_fails_a_rating_its_moments_clear() {
    let held = "(instance d block (at (move 0 100 0)) (slide x s) (effort-limits 0N 0N))";
    let load = "(load push root/m/c (force (* 1N (+ 10 (* 0.00001 (sin (* 32 180deg/s t))))) 0 0))";
    let effort = |rating: f64| asserts_at(&block(rating, held, "0", load), &[]).into_iter().find(|x| x.name == "effort-limits:root/m/c").unwrap().check;
    for (rating, want) in [(10.000005, Status::Fails), (10.3, Status::Holds), (9.9, Status::Fails)] {
        assert_eq!(effort(rating).status, want, "{rating}");
    }
    let basis = effort(10.3).motion.unwrap().basis.unwrap();
    assert!(basis.contains("at every moment of the span"), "{basis}");
}

#[test]
fn a_shared_drive_whose_limits_meet_at_a_moment_is_bounded_through_it() {
    let src = |rating: f64| {
        let meet = format!("(* {}N (square (- (/ t 1s) 0.5)))", 0.8 * rating);
        block(rating, &format!("(instance d motor (at (move 0 100 0)) (slide x s) (effort-limits (- 0N {meet}) {meet}))"), SWING, "")
    };
    let mut m = model(&src(50.0));
    let at = m.at_once(0.5);
    assert!(at.lo[1] == at.hi[1] && at.effort[1] == 0.0 && (at.effort[0] - at.f[0]).abs() <= 1e-12 * at.f[0].abs(), "{:?} {:?}", at.effort, at.f);
    for a in 0..2 {
        let steps = steps_of(&m, (0.0, 1.0));
        assert_eq!(inside_where_bounded(&mut m, a, &steps, 24), steps.len(), "motor {a}: every step bounded");
        moments_inside(&m, a, &[(0.49, 0.51), (0.5, 0.5625)], 32);
    }
    let peak = dense_peak(&m, 0, (0.0, 1.0), 4000).max(at.effort[0].abs());
    let of = |rating: f64| claims(&src(rating)).into_iter().find(|c| c.0 == "effort-limits:root/m/c").unwrap();
    let over = of(1.01 * peak);
    assert!(over.1 == Status::Holds && over.3.contains("at every moment of the span"), "at {peak}: {over:?}");
    assert_eq!(of(0.99 * peak).1, Status::Fails, "under {peak}");
}

#[test]
fn a_shared_drive_whose_limits_cross_is_bounded_where_it_takes_nothing() {
    let src = r#"(import "std") (gravity 0 0 -9.81m/s2) (t-span 0 1s)
        (body block (shape (box 50 50 50)) (attr density 2.7g/cm3))
        (assembly (axis (s 0))
          (instance c block (at) (slide z s) (effort-limits -20N 20N))
          (instance d block (at (move 0 100 0)) (slide z s)
            (effort-limits (- (* 0.1N (abs (/ (+ 0mm/s (diff s t)) 1mm/s))) 10N) (- 10N (* 0.1N (abs (/ (+ 0mm/s (diff s t)) 1mm/s)))))))
        (assembly root (instance m (axis (* 50 (sin (* 180deg/s t))))))"#;
    let mut m = model(src);
    let crossed = m.at_once(0.0);
    assert!(crossed.lo[1] > crossed.hi[1] && crossed.effort[1] == 0.0, "{:?}", crossed.effort);
    for a in 0..2 {
        let steps = steps_of(&m, (0.0, 1.0));
        assert_eq!(inside_where_bounded(&mut m, a, &steps, 24), steps.len(), "motor {a}: every step bounded");
    }
    let c = claims(src);
    assert!(c.iter().all(|x| !x.3.contains("at every moment of the span")), "{c:?}");
}

#[test]
fn held_drives_needed_for_balance_leave_the_split_to_its_moments() {
    let src = r#"(import "std") (gravity 1m/s2 -2m/s2 -9.5m/s2) (t-span 0 1s)
        (body carriage (shape (box 80 30 20)) (attr density 2.7g/cm3))
        (body head (shape (box 30 30 30)) (attr density 7.8g/cm3))
        (body rotor (shape (cylinder-z 6 10)) (attr density 7.8g/cm3))
        (assembly (stage (x 0) (y 0))
          (instance c carriage (at) (slide x x))
          (instance h head (frame-of c) (slide y y))
          (instance m1 rotor (at (move 0 -100 0)) (slide x x) (effort-limits -20N 20N))
          (instance m2 rotor (at (move 0 -150 0)) (slide x x) (effort-limits -10N 10N))
          (instance m3 rotor (at (move 0 -200 0)) (slide x (+ x y)) (effort-limits 1N 1N)))
        (assembly root (instance s (stage (* 60 (sin (* 200deg/s t))) (* 40 (cos (* 300deg/s t))))))"#;
    let m = model(src);
    let why = m.bounded(0).err().expect("not bounded");
    assert!(why.contains("do not span"), "{why}");
}

#[test]
fn held_meeting_and_crossing_drives_drawn_at_random_are_inside_their_bounds() {
    let mut draw = draws(0x9e37_79b9_7f4a_7c15);
    let (mut bounded, mut all, mut kinds) = (0, 0, [0; 5]);
    let steps = even((0.0, 1.0), 64);
    for case in 0..24 {
        let nq = 1 + case % 2;
        let nd = nq + 2 + case / 2 % 2;
        let mut motors = String::new();
        for d in 0..nd {
            let (own, travel) = drawn_travel(d, nq, &mut draw);
            let speed = format!("(/ (+ 0mm/s (diff {own} t)) 1mm/s)");
            let kind = if d < nq { 4 } else { (case + d + (draw(0.0, 2.0) as usize)) % 5 };
            kinds[kind] += 1;
            let limits = match kind {
                0 => {
                    let c = draw(-3.0, 3.0);
                    format!("{c:.3}N {c:.3}N")
                }
                1 => {
                    let line = format!("(+ {:.3}N (* {:.4}N {speed}))", draw(-3.0, 3.0), draw(-0.02, 0.02));
                    format!("{line} {line}")
                }
                2 => {
                    let (v, a, t0) = (draw(-3.0, 3.0), draw(5.0, 60.0), [0.25, 0.375, 0.5, 0.6875][case % 4]);
                    let bow = format!("(* {a:.3}N (square (- (/ t 1s) {t0})))");
                    format!("(- {v:.3}N {bow}) (+ {v:.3}N {bow})")
                }
                3 => {
                    let (k, span) = (draw(0.02, 0.08), draw(2.0, 8.0));
                    format!("(- (* {k:.4}N (abs {speed})) {span:.3}N) (- {span:.3}N (* {k:.4}N (abs {speed})))")
                }
                _ => {
                    let span = draw(3.0, 60.0);
                    format!("-{span:.3}N {span:.3}N")
                }
            };
            motors += &format!("(instance m{d} rotor (at (move 0 {} 0)) (slide {} {travel}) (effort-limits {limits}))", -60 * (d + 1) as i64, ["x", "y", "z"][d % 3]);
        }
        let src = drawn_stage(nq, &motors, &mut draw);
        let mut m = model(&src);
        for a in 0..nd {
            if m.actuators[a].held() || m.bounded(a).is_err() {
                continue;
            }
            (bounded, all) = (bounded + inside_where_bounded(&mut m, a, &steps, 24), all + steps.len());
        }
    }
    assert!(kinds[..4].iter().all(|&k| k >= 8), "each kind drawn: {kinds:?}");
    assert!(2 * bounded > all, "{bounded} of {all} steps bounded");
}
