use super::{asserts_at, asserts_in, claims_at_moment, doc, load_error, model, near};
use ink_lang::claims::{Evidence, Status};

#[test]
fn a_sprung_drives_limit_jumps_are_steps_too() {
    let src = r#"(import "std") (gravity 0 0 -9.81m/s2) (t-span 0 1s)
        (body cart (shape (box 100 30 30)) (attr mass 1kg))
        (assembly (axis (s 0)) (instance c cart (at) (slide x s) (effort-limits -1000N (* 1N (select (- (abs (- (/ t 1s) 0.123456)) 0.0001) 0.1 1000))) (stiffness 100N/mm)))
        (assembly root (instance a (axis (* 100 (/ t 1s) (/ t 1s)))))
        (springs) (require lag (value (abs (following-error root/a/c)) < 0.01))"#;
    let a = asserts_at(src, &[]).into_iter().find(|a| a.name == "effort-limits:root/a/c").unwrap();
    assert_eq!(a.check.status, Status::Fails);
}

#[test]
fn a_files_physics_is_what_it_says_not_what_it_reads() {
    let src = |springs: &str, read: &str| {
        format!(
            r#"(import "std") (gravity 0 0 0) (t-span 0 1s) {springs}
            (body block (shape (box 50 50 50)) (attr mass 1000g))
            (assembly (axis (x 0)) (instance b block (at) (slide x x) (stiffness 100N/mm) (effort-limits -100N 100N)))
            (assembly root (instance a (axis (* 100 (/ t 1s) (/ t 1s)))))
            {read}"#
        )
    };
    let effort = |src: String| {
        let e = claims_at_moment(&src, 0.5).into_iter().find(|x| x.0 == "effort-limits:root/a/b").unwrap();
        100.0 - e.3
    };
    let read = "(require lag (value (abs (following-error root/a/b)) < 1))";
    near(effort(src("", "")), 0.2, 1e-9, "rigid: m a");
    let (said, said_and_read) = (effort(src("(springs)", "")), effort(src("(springs)", read)));
    assert!((said - said_and_read).abs() < 1e-9 && (said - 0.2).abs() > 1e-3, "with (springs), its spring's whether read or not: {said} and {said_and_read}");
    let why = load_error(&src("", read));
    assert!(why.contains("says no (springs)"), "{why}");
}

#[test]
fn a_claim_reads_a_following_error() {
    let src = |claim: &str| {
        format!(
            r#"(import "std") (gravity 0 0 -9.81m/s2) (t-span 0 0.1s)
            (body b (shape (box 100 100 100)) (attr density 1g/cm3))
            (assembly (axis (c 0)) (instance b b (at) (slide x c) (stiffness 100N/mm)) (instance f b (at (move 0 300 0))))
            (assembly root (instance a (axis (select (- (/ t 1s) 0.01) 5 0))))
            {claim}"#
        )
    };
    let status = |claim: &str| asserts_at(&src(claim), &[]).into_iter().find(|x| x.name == "lag").map(|x| (x.check.status, x.check.evidence)).unwrap();
    assert_eq!(status("(springs) (require lag (value (abs (following-error root/a/b)) < 5.001))").0, Status::Holds);
    assert_eq!(status("(springs) (require lag (value (* 0 (diff (following-error root/a/b) t)) < 1))").0, Status::Unknown);
    let invalid = src("(springs) (require lag (value (abs (following-error root/a/b)) < 5.001))")
        .replace("(axis (select (- (/ t 1s) 0.01) 5 0))", "(axis (+ (select (- (/ t 1s) 0.01) 5 0) (* 0 (diff (select (- (/ t 1s) 0.02) 0 1) t))))");
    let a = asserts_at(&invalid, &[]);
    assert!(a.iter().any(|r| r.name == "lag" && r.check.status == Status::Unknown));
    assert_eq!(status("(springs) (require lag (value (abs (following-error root/a/b)) < 5.0001))").0, Status::Unknown);
    assert_eq!(status("(springs) (require lag (value (abs (following-error root/a/b)) < 4.9999))").0, Status::Unknown);
    assert_eq!(status("(springs) (require lag (value (abs (following-error root/a/b)) < 4.99))").0, Status::Fails);
    let (st, why) = status("(springs) (require lag (value (abs (following-error root/a/f)) < 1))");
    assert!(st == Status::Unknown && format!("{why:?}").contains("is no joint released for springs (those are: root/a/b)"), "{st:?} {why:?}");
    let fed = src("(springs) (def lag (following-error root/a/b)) (command root/a/b (* -10 lag))").replace("(stiffness 100N/mm)", "(stiffness 100N/mm) (effort-limits -100N 100N)");
    let why = load_error(&fed.replace("(axis (select (- (/ t 1s) 0.01) 5 0))", "(axis (simulate 5))"));
    assert!(why.contains("reads a reaction, a tension, an RMS effort or a following error"), "{why}");
    let plain = src("(springs) (require lag (value (abs (following-error root/a/b)) < 1))").replace(" (stiffness 100N/mm)", "");
    let why = asserts_at(&plain, &[]).into_iter().find(|x| x.name == "lag").map(|x| format!("{:?}", x.check.evidence)).unwrap();
    assert!(why.contains("nothing under root states a stiffness"), "{why}");
}

#[test]
fn a_late_settling_claim_is_undecided_where_the_ringing_is_damped_away() {
    let src = r#"(import "std") (gravity 0 0 -9.81m/s2) (t-span 0 3s)
        (body b (shape (box 100 100 100)) (attr mass 1000g))
        (assembly (axis (c 0)) (instance b b (at) (slide x c) (stiffness 4430N/mm)))
        (assembly root (instance a (axis (select (- (/ t 1s) 0.01) 1.5e-4 0))))
        (springs) (def lag (following-error root/a/b))
        (require late-under (value (select (- (/ t 1s) 2.5) 0 (abs lag)) < 1.02e-4))
        (require late-over (value (select (- (/ t 1s) 2.5) 1 (abs lag)) > 1.2e-4))"#;
    let a = asserts_at(src, &[]);
    for n in ["late-under", "late-over"] {
        let c = &a.iter().find(|x| x.name == n).unwrap().check;
        assert!(c.status == Status::Unknown && format!("{:?}", c.evidence).contains("following-error:root/a/b"), "{n}: {:?} {:?}", c.status, c.evidence);
    }
}

#[test]
fn a_claim_inside_a_commands_jump_is_undecided() {
    let src = r#"(import "std") (gravity 0 0 -9.81m/s2) (t-span 0 1s)
        (body b (shape (box 100 100 100)) (attr mass 1000g))
        (assembly (axis (c 0))
          (instance b b (at) (slide x c) (stiffness 3947841.760435743N/mm)))
        (assembly root (instance a (axis (select (- (/ t 1s) 0.1) 0.00035 0))))
        (springs) (def lag (following-error root/a/b))
        (require bad (value lag < 0.00018))"#;
    let status = |span| asserts_in(src, &[], Some(span)).into_iter().find(|x| x.name == "bad").unwrap().check;
    let inside = status((0.100000000001, 0.1000000000011));
    assert_eq!(inside.status, Status::Unknown, "{:?}", inside.evidence);
    let after = status((0.1001, 0.1002));
    assert_eq!(after.status, Status::Fails, "{:?}", after.evidence);
}

#[test]
fn a_springs_effort_claim_reads_its_spring() {
    let src = r#"(import "std") (gravity 0 0 -9.81m/s2) (t-span 0 0.1s)
        (body b (shape (box 100 100 100)) (attr mass 1000g))
        (assembly (axis (c 0)) (instance b b (at) (slide x c) (stiffness 100N/mm) (effort-limits -15N 15N)))
        (assembly root (instance a (axis (* 0.1 (- 1 (cos (* (sqrt 100000) (/ t 1s))))))))
        (springs) (def lag (following-error root/a/b))"#;
    let a = asserts_at(src, &[]);
    let e = &a.iter().find(|x| x.name == "effort-limits:root/a/b").unwrap().check;
    let v = match e.evidence {
        Evidence::Value(v) => v,
        ref other => panic!("{other:?}"),
    };
    assert!(e.status == Status::Fails && v < 0.0, "{:?} {v}", e.status);
    assert!(e.inexact.notes.iter().any(|n| n.contains("its spring's force")), "{:?}", e.inexact.notes);
    let peak = crate::simulation(&doc(src)).unwrap().unwrap().springs().joints[0].effort.unwrap();
    assert!((peak - 149.31).abs() < 0.05, "{peak} N");
    let status = |limits: f64, rms: &str| {
        let a = asserts_at(
            &format!("{} (require r (value (effort-rms root/a/b) < {rms}N))", src.replace("(effort-limits -15N 15N)", &format!("(effort-limits -{limits}N {limits}N)"))),
            &[],
        );
        let st = |n: &str| a.iter().find(|x| x.name == n).unwrap().check.status;
        (st("effort-limits:root/a/b"), st("r"))
    };
    assert_eq!(status(peak + 0.005, "63.8872"), (Status::Unknown, Status::Unknown));
    assert_eq!(status(peak - 0.005, "63.8874"), (Status::Unknown, Status::Unknown));
    assert_eq!(status(peak + 0.05, "63.92"), (Status::Holds, Status::Holds));
    let measured = |limits: f64| {
        let src = src.replace("(attr mass 1000g)", "(attr density 1g/cm3)").replace("(effort-limits -15N 15N)", &format!("(effort-limits -{limits}N {limits}N)"));
        asserts_at(&src, &[]).into_iter().find(|x| x.name == "effort-limits:root/a/b").unwrap().check.status
    };
    assert_eq!((measured(peak + 0.05), measured(peak + 1.6)), (Status::Unknown, Status::Holds));
    let behind = r#"(import "std") (gravity 0 0 -9.81m/s2) (t-span 0 0.1s)
        (body b (shape (box 100 100 100)) (attr density 1g/cm3))
        (assembly (axis (c 0))
          (instance arm b (at) (slide y c) (effort-limits -1000N 1000N))
          (instance s b (at (move 0 0 200) (frame-of arm)) (slide x 0) (stiffness 100N/mm)))
        (assembly root (instance a (axis (* 10 (/ t 1s) (/ t 1s)))))
        (springs) (def lag (following-error root/a/s))"#;
    let a = asserts_at(behind, &[]);
    let e = &a.iter().find(|x| x.name == "effort-limits:root/a/arm").unwrap().check;
    assert!(
        e.status == Status::Unknown && format!("{:?}", e.evidence).contains("move what the file's simulation releases for its springs (root/a/s)"),
        "{:?} {:?}",
        e.status,
        e.evidence
    );
}

#[test]
fn springs_enter_a_simulation_where_a_following_error_is_read() {
    let src = |extra: &str| {
        format!(
            r#"(import "std") (import "../tests/fixtures/dynamics/stepper.ink" as m) (gravity 0 0 -9.81m/s2) (t-span 0 1s)
            (body bar (shape (move (box 20 300 10) 0 150 0)) (attr density 2.7g/cm3))
            (body cart (shape (box 100 100 100)) (attr mass 2kg))
            (assembly (pendulum (angle 0)) (instance bar bar (at (rot-x -90)) (turn z angle)))
            (assembly (axis (x 0)) (instance c cart (at (move 200 0 0)) (slide x x)) (instance motor (m.drive (* x 9))))
            (def swing (simulate 60))
            (assembly root (instance p (pendulum swing)) (instance a (axis (* 20 (- 1 (cos (* 360deg/s t)))))))
            (require swing-within (value (abs swing) < 60.01))
            {extra}"#
        )
    };
    let a = asserts_at(&src(""), &[]);
    let status = |n: &str| a.iter().find(|x| x.name == n).map(|x| (x.check.status, format!("{:?}", x.check.evidence).contains("through a solve"))).unwrap();
    assert_eq!((status("swing-within"), status("effort-limits:root/a/motor/rotor")), ((Status::Holds, false), (Status::Unknown, true)));
    let sim = crate::simulation(&doc(&src(""))).unwrap().unwrap();
    assert!(sim.model().released().is_empty());
    let plain = r#"(import "std") (gravity 0 0 -9.81m/s2)
        (body b (shape (box 100 100 100)) (attr density 1g/cm3))
        (assembly (axis (c 0)) (instance b b (at) (slide z c) (effort-limits -15N 15N)))
        (assembly root (instance a (axis (* 10 (/ t 1s)))))"#;
    let c = &asserts_at(plain, &[])[0].check;
    assert_eq!(c.status, Status::Holds, "{:?}", c.evidence);
    let read = src("(springs) (def lag (following-error root/a/motor/rotor))");
    let e = crate::simulation(&doc(&read)).unwrap().err().expect("refused");
    assert!(e.contains("root/a/c (with a.x) move with a coordinate that also commands joints released for springs"), "{e}");
}

#[test]
fn an_actuator_stating_no_stiffness_keeps_its_coordinate() {
    let src = |extra: &str| {
        format!(
            r#"(import "std") (gravity 0 0 -9.81m/s2) (t-span 0 0.008s)
            (def R (/ 20 pi))
            (def EA 16903N)
            (body cart (shape (box 40 30 20)) (attr density 1.27g/cm3))
            (body rotor (shape (cylinder-z 6 10)) (attr density 7.85g/cm3) (attr spin-inertia 5478.7g*mm2))
            (body idler (shape (cylinder-z 6 10)) (attr density 2.7g/cm3) (attr spin-inertia 0))
            (assembly (axis (s 300))
              (instance cart cart (at) (slide x s))
              (instance rotor rotor (at) (turn z (rad->deg (/ s R))) (effort-limits -1N*mm 1N*mm))
              (instance idler idler (at (move 600 0 0)) (turn z (rad->deg (/ s R))))
              (relate rotor idler (belt-span (vec (vec 0 R 0) (vec 600 R 0)) 50N 0.95 (tensile-stiffness EA)))
              (relate idler cart (belt-span (vec (vec 600 (neg R) 0) (vec (+ s 5) (neg R) 0)) 50N 0.95 (tensile-stiffness EA)))
              (relate cart rotor (belt-span (vec (vec (- s 5) (neg R) 0) (vec 0 (neg R) 0)) 50N 0.95 (tensile-stiffness EA))))
            (assembly root (instance a (axis (+ 300 (* 10 (- 1 (cos (* 20 180deg/s t))))))))
            {extra}"#
        )
    };
    let rigid = asserts_at(&src(""), &[]);
    let r = &rigid.iter().find(|x| x.name == "effort-limits:root/a/rotor").unwrap().check;
    assert_eq!(r.status, Status::Fails);
    let read = src("(springs) (def lag (following-error root/a/cart)) (require lag-small (value (abs lag) < 1))");
    let sim = crate::simulation(&doc(&read)).unwrap().unwrap();
    assert_eq!(sim.model().released().iter().map(|r| r.0).collect::<Vec<_>>(), ["root/a/idler", "root/a/cart"]);
    let a = asserts_at(&read, &[]);
    let e = &a.iter().find(|x| x.name == "effort-limits:root/a/rotor").unwrap().check;
    assert!(e.status == Status::Unknown && format!("{:?}", e.evidence).contains("its load runs through them"), "{:?} {:?}", e.status, e.evidence);
    assert_eq!(a.iter().find(|x| x.name == "lag-small").unwrap().check.status, Status::Holds);
}

#[test]
fn a_sprung_drives_eased_limit_dipping_is_not_held() {
    let src = |limit: &str| {
        format!(
            r#"(import "std") (gravity 0 0 0) (t-span 0 1s)
        (body b (shape (box 50 50 50)) (attr mass 1000g))
        (assembly (axis (x 0)) (instance b b (at) (slide x x) (stiffness 100N/mm) (effort-limits -100N {limit})))
        (assembly root (instance a (axis (* 100 (/ t 1s) (/ t 1s)))))
        (springs)"#
        )
    };
    let dip = |limit: f64, depth: f64| format!("(* 1N (- {limit} (* {depth} (exp (neg (square (/ (- t 0.123456s) 0.000001s)))))))");
    let status = |limit: &str| asserts_at(&src(limit), &[]).into_iter().find(|a| a.name == "effort-limits:root/a/b").unwrap().check.status;
    assert_eq!(status("-1N (accuracy 2N)"), Status::Holds);
    assert_eq!(status(&dip(1.0, 0.9)), Status::Unknown);
    let limit = format!("{} (accuracy 2N)", dip(-1.0, 0.9));
    assert_eq!(status(&limit), Status::Unknown);
    let eased = src(&limit);
    let (m, sim) = (model(&eased), crate::simulation(&doc(&eased)).unwrap().unwrap());
    let loose = |tol: f64| crate::spring_steps(&m, 0, &sim, 0, 100.0, (0.0, 1.0), tol).loose.iter().any(|s| s.0 <= 0.123456 && 0.123456 <= s.1);
    assert!(loose(2.0) && !loose(0.0));
}

#[test]
fn a_command_leaving_and_coming_back_inside_a_step_is_bounded() {
    for command in ["(select (- (/ t 1s) 0.1) 0 (select (- (/ t 1s) 0.1000000001) -0.00035 0))", "(select (- (/ t 1s) 0.1) 0 (+ -0.00035 (* 600000 (- (/ t 1s) 0.1))))"] {
        let src = format!(
            r#"(import "std") (gravity 0 0 -9.81m/s2) (t-span 0 1s)
            (body b (shape (box 100 100 100)) (attr mass 1000g))
            (assembly (axis (c 0))
              (instance b b (at) (slide x c) (stiffness 3947841.760435743N/mm) (effort-limits -1000N 1000N)))
            (assembly root (instance a (axis {command})))
            (springs) (def lag (following-error root/a/b))
            (require bad (value lag < 0.00018)) (require roomy (value (abs lag) < 0.01))"#
        );
        let status = |span, name: &str| asserts_in(&src, &[], Some(span)).into_iter().find(|x| x.name == name).unwrap().check;
        let inside = (0.100000000001, 0.1000000000011);
        for name in ["bad", "effort-limits:root/a/b"] {
            let c = status(inside, name);
            assert_eq!(c.status, Status::Unknown, "{command}: {name} {:?}", c.evidence);
        }
        assert_eq!(status(inside, "roomy").status, Status::Holds, "{command}");
    }
    let src = |claim: &str| {
        format!(
            r#"(import "std") (gravity 0 0 -9.81m/s2) (t-span 0 1s)
            (body b (shape (box 100 100 100)) (attr mass 1000g))
            (assembly (axis (c 0))
              (instance b b (at) (slide x c) (stiffness 3947841.760435743N/mm) (effort-limits -1000N 1000N)))
            (assembly root (instance a (axis (select (- (/ t 1s) 0.1) 0 (select (- (/ t 1s) 0.1000000001) -0.00035 0)))))
            (springs) (def lag (following-error root/a/b)) {claim}"#
        )
    };
    let over = |claim: &str, name: &str| asserts_in(&src(claim), &[], None).into_iter().find(|x| x.name == name).unwrap().check;
    for (claim, name) in [("(require bad (value lag < 0.00018))", "bad"), ("", "effort-limits:root/a/b")] {
        let c = over(claim, name);
        assert_eq!(c.status, Status::Unknown, "{name} {:?}", c.evidence);
    }
    assert_eq!(over("(require roomy (value (abs lag) < 0.01))", "roomy").status, Status::Holds);
}

#[test]
fn a_rate_inside_a_switch_is_its_bounds_not_the_quintics() {
    for (command, claim) in
        [("(select (- (/ t 1s) 0.1) 0.00035 0)", "(value (diff lag t) > 1000)"), ("(select (- (/ t 1s) 0.1) 0 (* 100 (- (/ t 1s) 0.1)))", "(value (diff lag t) > 10)")]
    {
        let src = format!(
            r#"(import "std") (gravity 0 0 -9.81m/s2) (t-span 0 1s)
            (body b (shape (box 100 100 100)) (attr mass 1000g))
            (assembly (axis (c 0))
              (instance b b (at) (slide x c) (stiffness 3947841.760435743N/mm)))
            (assembly root (instance a (axis {command})))
            (springs) (def lag (following-error root/a/b))
            (require fast {claim})"#
        );
        let c = asserts_in(&src, &[], Some((0.100000000001, 0.1000000000011))).into_iter().find(|x| x.name == "fast").unwrap().check;
        assert_eq!(c.status, Status::Fails, "{command}: {:?}", c.evidence);
    }
}
