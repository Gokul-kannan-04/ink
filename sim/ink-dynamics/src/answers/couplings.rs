use super::{READ, claims_at_moment, every_claim_at, model, near, reacting, turned, values_at};
use ink_lang::claims::Status;

fn frictions_do_their_loss(src: &str, t: f64) {
    let m = model(src);
    let work = m.friction_work(&m.at(t));
    assert!(work.iter().any(|w| w.1 != 0.0), "a loss charged: {work:?}");
    for (k, (done, charged)) in work.into_iter().enumerate() {
        near(done, charged, 1e-9 * (1.0 + charged.abs()), &format!("coordinate {k}: the frictions' work against their charge"));
    }
}

#[test]
fn a_belt_drives_pull_on_its_shafts_by_hand() {
    let src = |t0: &str, drag: f64, eff: &str| {
        format!(
            r#"(import "std") (gravity 0 0 0) (t-span 0 1s)
            (import "../tests/fixtures/dynamics/bearing.ink" as brg)
            (body rotor (shape (cylinder-z 4 30)) (attr density 7.85g/cm3))
            (body disc (shape (cylinder-z 10 6)) (attr density 2.7g/cm3))
            (body shaft (shape (move (cylinder-z 4 120) 0 0 60)) (attr density 7.85g/cm3))
            (assembly (motor (a 0))
              (instance rotor rotor (at) (turn z a) (effort-limits -4000N*mm 4000N*mm))
              (instance pulley disc (at (move 0 0 110) (frame-of rotor))))
            (assembly spindle (instance shaft shaft) (instance pulley disc (at (move 0 0 110))))
            (assembly (drive (a 0))
              (instance m (motor a))
              (instance b1 brg.bearing (at (move 100 0 10)))
              (instance b2 brg.bearing (at (move 100 0 70)))
              (instance s spindle (at (move 100 0 0)) (turn z a))
              (relate m/pulley s/pulley (belt-drive 10 10 {t0} {eff})))
            (assembly root (instance d (drive (* 360 (/ t 1s)))))
            (load drag root/d/s (torque 0 0 {}N*mm))
            (def sh (reaction root/d/s (by root/d/b1 root/d/b2)))
            (def m (reaction root/d/m/rotor (at)))
            (def spans (tension root/d/m/pulley root/d/s/pulley))
            (require b1 (value (nth (nth sh 0) 0) > -1e9N))
            (require b2 (value (nth (nth sh 1) 0) > -1e9N))
            (require across (value (abs (nth (nth sh 1) 1)) > -1e9N))
            (require motor-pull (value (nth m 0) > -1e9N))
            (require motor-torque (value (nth m 5) > -1e9N*mm))
            (require tight (value (max (nth spans 0) (nth spans 1)) > -1e9N))
            (require slack (value (min (nth spans 0) (nth spans 1)) > -1e9N))"#,
            -drag
        )
    };
    let check = |t0: &str, drag: f64, tight: f64, slack: f64| {
        let of = values_at(&src(t0, drag, "0.9"), 0.25);
        let pull = tight + slack;
        near(of("tight"), tight, 1e-9, "the tight span's tension");
        near(of("slack"), slack, 1e-9, "the slack span's");
        near(of("b2"), pull * 100.0 / 60.0, 1e-9, "the far bearing");
        near(of("b1"), pull - pull * 100.0 / 60.0, 1e-9, "the near bearing");
        let couple = drag * (1.0 / 0.9 - 1.0) / 100.0;
        near(of("across"), couple * 100.0 / 60.0, 1e-9, "across the belt's line: the loss's couple");
        near(of("motor-pull"), -pull, 1e-9, "the motor's shaft holds the belt's pull");
        near(of("motor-torque"), drag / 0.9, 1e-9, "the motor's joint passes the drag over the efficiency");
    };
    check("100N", 1000.0, 150.0, 50.0);
    check("(held 100N)", 1000.0, 200.0, 100.0);
    check("100N", 3000.0, 300.0, 0.0);
    frictions_do_their_loss(&src("100N", 1000.0, "0.9"), 0.25);
    let c = claims_at_moment(&src("100N", 1000.0, "0.9"), 0.25);
    let effort = c.iter().find(|x| x.0 == "effort-limits:root/d/m/rotor").unwrap();
    near(4000.0 - effort.3, 1000.0 / 0.9, READ * (1000.0 / 0.9), "the effort, the drag over the belt's efficiency");
    let c = claims_at_moment(&src("100N", 1000.0, ""), 0.25);
    let effort = c.iter().find(|x| x.0 == "effort-limits:root/d/m/rotor").unwrap();
    assert!(effort.1 == Status::Unknown && effort.2.contains("gives no efficiency, so its loss is unknown"), "{effort:?}");
    assert!(c.iter().filter(|x| x.0 != effort.0).all(|x| x.1 == Status::Unknown && x.2.contains("gives no efficiency")), "{c:?}");
}

/// By hand (AGMA, ISO 6336): Ft = 2000 / 40 = 50 N, Fr = Ft tan 20 = 18.1985 N, shared 3 : 1 by the bearings;
/// the frame holds 1000 (1 / 0.98 - 1) = 20.408 N mm as a couple across the shafts 60 mm apart.
#[test]
fn a_spur_gear_pairs_bearings_by_hand() {
    let src_on = |drag: f64, pinion: &str, wheel: &str| {
        format!(
            r#"(import "std") (gravity 0 0 0) (t-span 0 1s)
            (import "../tests/fixtures/dynamics/bearing.ink" as brg)
            (fn gear (z) (subtract (extrude-z (involute-gear-2d z 2 20 0) -5 5) (cylinder-z 4 20)))
            (body pinion (shape {pinion}) (attr density 7.85g/cm3))
            (body wheel (shape {wheel}) (attr density 7.85g/cm3))
            (body shaft (shape (move (cylinder-z 4 80) 0 0 40)) (attr density 7.85g/cm3))
            (assembly spindle (instance shaft shaft) (instance wheel wheel (at (move 0 0 25))))
            (assembly (pair (a 0))
              (instance p pinion (at (move 0 0 25)) (turn z a) (effort-limits -2000N*mm 2000N*mm))
              (instance b1 brg.bearing (at (move 60 0 10)))
              (instance b2 brg.bearing (at (move 60 0 70)))
              (instance s spindle (at (move 60 0 0)) (turn z (mesh-turn 20 40 0 a)))
              (relate p s/wheel (gear-mesh 20 40 2 20 0 0.98)))
            (assembly root (instance g (pair (* -360 (/ t 1s)))))
            (load drag root/g/s (torque 0 0 {drag}N*mm))
            (def sh (reaction root/g/s (by root/g/b1 root/g/b2)))
            (require b1x (value (nth (nth sh 0) 0) > -1e9N))
            (require b1y (value (nth (nth sh 0) 1) > -1e9N))
            (require b2x (value (nth (nth sh 1) 0) > -1e9N))
            (require b2y (value (nth (nth sh 1) 1) > -1e9N))
            (require tooth (value (max (nth (tension root/g/p root/g/s/wheel) 0) (nth (tension root/g/p root/g/s/wheel) 1)) > -1e9N))
            (require idle (value (min (nth (tension root/g/p root/g/s/wheel) 0) (nth (tension root/g/p root/g/s/wheel) 1)) > -1e9N))"#
        )
    };
    let src = |drag: f64| src_on(drag, "(gear 20)", "(gear 40)");
    let (ft, fr) = (50.0, 50.0 * 20f64.to_radians().tan());
    let of = values_at(&src(-2000.0), 0.25);
    let split = 50.0 * 0.25 / 60.0;
    near(of("b1x") + of("b2x"), -fr, 1e-9, "the separating force, carried by the bearings");
    let ft = ft + 1000.0 * (1.0 / 0.98 - 1.0) / 60.0;
    near(of("b1y") + of("b2y"), ft, 1e-9, "the tangential force, and the loss's couple");
    near(of("b1x"), -0.75 * fr, split, "the near bearing's share of the separating force");
    near(of("b2x"), -0.25 * fr, split, "the far bearing's");
    near(of("b1y"), 0.75 * ft, split, "the near bearing's share of the tangential force");
    near(of("b2y"), 0.25 * ft, split, "the far bearing's");
    let stacked = values_at(&src_on(-2000.0, "(min (gear 20) (move (gear 30) 0 0 10))", "(gear 40)"), 0.25);
    near(stacked("b1y"), 0.75 * ft, split, "a compound pinion: the near bearing's share, at its 20-tooth stage's face");
    near(stacked("b2y"), 0.25 * ft, split, "the far bearing's");
    let hub = "(min (gear 20) (move (subtract (cylinder-z 17.2 20) (cylinder-z 4 30)) 0 0 15))";
    let hubbed = values_at(&src_on(-2000.0, hub, "(move (subtract (extrude-z (involute-gear-2d 40 2 20 0) -10 10) (cylinder-z 4 30)) 0 0 5)"), 0.25);
    near(hubbed("b1y"), 0.75 * ft, split, "a hubbed pinion under a wider wheel: the near bearing's share, at its teeth");
    near(hubbed("b2y"), 0.25 * ft, split, "the far bearing's");
    near(of("tooth"), 50.0 / 20f64.to_radians().cos(), 1e-9, "the tooth force along the line of action: what the wheel needs");
    near(of("idle"), 0.0, 1e-9, "the idle flank");
    let effort = |drag: f64| {
        let c = claims_at_moment(&src(drag), 0.25);
        let e = c.into_iter().find(|x| x.0 == "effort-limits:root/g/p").unwrap();
        if e.3 < 2000.0 { 2000.0 - e.3 } else { e.3 - 2000.0 }
    };
    near(effort(-2000.0).abs(), 1000.0 / 0.98, READ * (1000.0 / 0.98), "driving: the ideal 1000 N mm over the efficiency");
    near(effort(2000.0).abs(), 1000.0 * 0.98, READ * (1000.0 * 0.98), "driven back: the ideal times it");
    frictions_do_their_loss(&src(-2000.0), 0.25);
    frictions_do_their_loss(&src(2000.0), 0.25);
}

/// By hand (AGMA 2003): Rm = 1.5 x 45 / (2 sin 71.565) - 5 = 30.5756, Ft = 2000 / (Rm sin 71.565) = 68.9499 N,
/// radial Ft tan 20 cos d and axial Ft tan 20 sin d (d the pitch angle): the pinion's 23.8079 and 7.9360.
#[test]
fn a_bevel_pairs_forces_by_hand() {
    let pair = r#"(import "std") (gravity 0 0 0) (t-span 0 1s)
        (fn bevel (n d) (max (straight-bevel-gear n 1.5 20 0 (rad->deg d) 25.576 35.576) (- (len3 x y z) 40)))
        (body pinion (shape (bevel 15 (atan2 15 45))) (attr density 7.85g/cm3))
        (body wheel (shape (bevel 45 (atan2 45 15))) (attr density 7.85g/cm3))
        (assembly (pair (a 0))
          (instance p pinion (at) (turn z a) (effort-limits -2000N*mm 2000N*mm))
          (instance w wheel (at (rot-y 90)) (turn z (/ (* -15 a) 45)))
          (relate p w (bevel-mesh 15 45 1.5 10 20 0 0.98)))
        (assembly root (instance g (pair (* 360 (/ t 1s)))))
        (load drag root/g/w (torque -2000N*mm 0 0))"#;
    let of = values_at(
        &format!(
            r#"{pair}
            (require tooth (value (max (nth (tension root/g/p root/g/w) 0) (nth (tension root/g/p root/g/w) 1)) > -1e9N))
            (require idle (value (min (nth (tension root/g/p root/g/w) 0) (nth (tension root/g/p root/g/w) 1)) > -1e9N))
            (def rp (reaction root/g/p))
            (def rw (reaction root/g/w))
            (require px (value (nth rp 0) > -1e9N)) (require py (value (nth rp 1) > -1e9N)) (require pz (value (nth rp 2) > -1e9N))
            (require wx (value (nth rw 0) > -1e9N)) (require wz (value (nth rw 2) > -1e9N))"#
        ),
        0.0,
    );
    let (dp, dw) = (15f64.atan2(45.0), 45f64.atan2(15.0));
    let rm = 1.5 * 45.0 / (2.0 * dw.sin()) - 5.0;
    let ft = 2000.0 / (rm * dw.sin());
    let fr = ft * 20f64.to_radians().tan();
    let (ft, fr) = (0.98 * ft, 0.98 * fr);
    near(of("tooth"), ft / 20f64.to_radians().cos(), 1e-9, "the tooth force along the line of action");
    near(of("idle"), 0.0, 1e-9, "the idle flank");
    near(of("py"), ft, 2e-5, "the pinion's tangential force");
    near(of("px"), -fr * dp.cos(), 2e-5, "the pinion's radial force, from the wheel");
    near(of("pz"), fr * dp.sin(), 2e-5, "the pinion's axial force, away from its apex");
    near(of("wx"), fr * dw.cos(), 2e-5, "the wheel's radial force (its frame's x is the world's -z)");
    near(of("wz"), fr * dw.sin(), 2e-5, "the wheel's axial force, away from its apex");
    let e = claims_at_moment(pair, 0.25).into_iter().find(|x| x.0 == "effort-limits:root/g/p").unwrap();
    near(2000.0 - e.3, 2000.0 / 3.0 * 0.98, READ * (2000.0 / 3.0 * 0.98), "driven back: the ideal 666.667 N mm times the efficiency");
    frictions_do_their_loss(pair, 0.25);
}

/// By hand: the motor gives 400 x 10 x 0.98 = 3920 N mm, separating force 392 tan 20 = 142.676 N.
#[test]
fn a_rack_and_pinions_force_by_hand() {
    let src = |dir: &str| {
        format!(
            r#"(import "std") (gravity 0 0 0) (t-span 0 1s)
            (body pinion (shape (subtract (extrude-z (involute-gear-2d 20 1 20 0) -4 4) (cylinder-z 2 20))) (attr density 7.85g/cm3))
            (body rack (shape (max (extrude-z (involute-rack-2d 1 20 0) -4 4) (slab-x -60 60) (- -4 y))) (attr density 7.85g/cm3))
            (assembly (pair (a 0))
              (instance p pinion (at (move 0 10 0)) (turn z a) (effort-limits -9000N*mm 9000N*mm))
              (instance r rack (at) (slide x (* {dir} (/ (* pi 20) 360) a)))
              (relate p r (rack-mesh 20 1 20 0 0.98)))
            (assembly root (instance g (pair (* 90 (/ t 1s)))))
            (load drag root/g/r (force 400N 0 0))
            (require tooth (value (max (nth (tension root/g/p root/g/r) 0) (nth (tension root/g/p root/g/r) 1)) > -1e9N))
            (def rp (reaction root/g/p))
            (require px (value (nth rp 0) > -1e9N)) (require py (value (nth rp 1) > -1e9N))"#
        )
    };
    let of = values_at(&src("1"), 0.0);
    near(of("tooth"), 392.0 / 20f64.to_radians().cos(), 1e-9, "the tooth force along the line of action");
    near(of("px"), -400.0, 1e-9, "the pinion's force along the rack: the tooth's and the friction's");
    near(of("py"), -392.0 * 20f64.to_radians().tan(), 1e-9, "the parting force, the pinion held from the rack");
    let e = claims_at_moment(&src("1"), 0.25).into_iter().find(|x| x.0 == "effort-limits:root/g/p").unwrap();
    near(9000.0 - e.3, 4000.0 * 0.98, READ * (4000.0 * 0.98), "driven back: the ideal 4000 N mm times the efficiency");
    frictions_do_their_loss(&src("1"), 0.25);
    let wrong = claims_at_moment(&src("-1"), 0.0).into_iter().find(|x| x.0 == "tooth").unwrap();
    assert!(wrong.1 == Status::Unknown && wrong.2.contains("does not match the joints' motion"), "{wrong:?}");
}

/// By hand (Rexroth's Mta): raising, 200 x 8 / (2 pi 0.4) = 636.620 N mm; lowering, 0.3 x ideal = 76.394;
/// E 0.35 back-drives at 2 - 1 / 0.35 = -0.857, self-locking: -218.270 N mm.
#[test]
fn a_lead_screws_thrust_by_hand() {
    let src = |lift: &str, screw: &str| {
        format!(
            r#"(import "std") (gravity 0 0 0) (t-span 0 1s)
            (import "../tests/fixtures/dynamics/thrust-bearing.ink" as th)
            (body rotor (shape (cylinder-z 4 30)) (attr density 7.85g/cm3))
            (body screw (shape (move (cylinder-z 4 200) 0 0 100)) (attr density 7.85g/cm3))
            (body block (shape (box 40 40 20)) (attr density 2.7g/cm3))
            (assembly (lift (a 0))
              (instance rotor rotor (at (move 0 0 -40)) (turn z a) (effort-limits -2000N*mm 2000N*mm))
              {screw}
              (instance thrust th.bearing (at (move 0 0 -20)))
              (instance c block (at (move 0 0 100)) (slide z (* 8 (/ a 360))))
              (relate screw c (lead-screw 8 0.4 0.3)))
            (assembly root (instance l (lift {lift})))
            (load weight root/l/c (force 0 0 -200N))
            (require bearing (value (nth (nth (reaction root/l/rotor (by root/l/thrust)) 0) 2) > -1e9N))
            (require shaft (value (nth (reaction root/l/rotor) 2) > -1e9N))
            (require torque (value (nth (reaction root/l/rotor) 5) > -1e9N*mm))
            (require guide (value (nth (reaction root/l/c) 5) > -1e9N*mm))
            (require slide (value (nth (reaction root/l/c) 2) > -1e9N))
            (require thrust (value (nth (tension root/l/screw root/l/c) 0) > -1e9N))
            (require pull (value (nth (tension root/l/screw root/l/c) 1) > -1e9N))"#
        )
    };
    let on_rotor = "(instance screw screw (frame-of rotor))";
    let c = claims_at_moment(&turned(&src("(* 360 (/ t 1s))", on_rotor)), 0.5);
    let of = |n: &str| c.iter().find(|x| x.0 == n).unwrap_or_else(|| panic!("no claim {n}: {c:?}")).3;
    let ideal = 200.0 * 8.0 / (2.0 * std::f64::consts::PI);
    near(of("bearing"), 200.0, 1e-9, "the thrust bearing's share");
    near(of("shaft"), 200.0, 1e-9, "the screw's thrust on the motor's shaft");
    near(of("torque"), ideal / 0.4, 1e-9, "the motor's shaft passes its drive torque");
    near(of("guide"), -ideal / 0.4, 1e-9, "the nut's guide holds the thread's torque, its friction with it");
    near(of("slide"), 0.0, 1e-9, "the slide passes nothing");
    near(of("thrust"), 200.0, 1e-9, "the screw's thrust, its push line's tension");
    near(of("pull"), 0.0, 1e-9, "its pull line slack");
    near(2000.0 - of("effort-limits:root/l/rotor"), ideal / 0.4, READ * (ideal / 0.4).abs(), "raising: Rexroth's drive torque");
    let down = claims_at_moment(&turned(&src("(* -360 (/ t 1s))", on_rotor)), 0.5);
    let at = |c: &[(String, Status, String, f64)], n: &str| c.iter().find(|x| x.0 == n).unwrap_or_else(|| panic!("no claim {n}: {c:?}")).3;
    near(2000.0 - at(&down, "effort-limits:root/l/rotor"), ideal * 0.3, READ * ideal * 0.3, "lowering: its back efficiency times the ideal");
    near(at(&down, "thrust"), 200.0, 1e-9, "lowering: the thrust is still the load");
    near(at(&down, "bearing"), 200.0, 1e-9, "and the thrust bearing carries it");
    near(at(&down, "guide"), -ideal * 0.3, 1e-9, "lowering: the guide holds what the screw passes back");
    let locking = claims_at_moment(&turned(&src("(* -360 (/ t 1s))", on_rotor).replace("(lead-screw 8 0.4 0.3)", "(lead-screw 8 0.35)")), 0.5);
    near(
        at(&locking, "effort-limits:root/l/rotor") - 2000.0,
        ideal * (2.0 - 1.0 / 0.35),
        READ * (ideal * (2.0 - 1.0 / 0.35)).abs(),
        "lowering a self-locking screw: the motor drives it down",
    );
    near(at(&locking, "guide"), -ideal * (2.0 - 1.0 / 0.35), 1e-9, "and the guide holds that the other way");
    for (lift, screw) in [("(* 360 (/ t 1s))", "(lead-screw 8 0.4 0.3)"), ("(* -360 (/ t 1s))", "(lead-screw 8 0.4 0.3)"), ("(* -360 (/ t 1s))", "(lead-screw 8 0.35)")] {
        frictions_do_their_loss(&src(lift, on_rotor).replace("(lead-screw 8 0.4 0.3)", screw), 0.5);
    }
    let signed = claims_at_moment(&src("(* 360 (/ t 1s))", on_rotor).replace("(slide z (* 8 (/ a 360)))", "(slide z (* -8 (/ a 360)))"), 0.5);
    let b = signed.iter().find(|x| x.0 == "guide").unwrap();
    assert!(b.1 == Status::Unknown && b.2.contains("separates its parts") && b.2.contains("does not match the joints' motion"), "{b:?}");
    let own = claims_at_moment(&src("(* 360 (/ t 1s))", "(instance screw screw (at (move 0 0 -40)) (turn z a))"), 0.5);
    let b = own.iter().find(|x| x.0 == "guide").unwrap();
    assert!(b.1 == Status::Unknown && b.2.contains("the balance of root/l/screw along its motion is not met by the couplings"), "{b:?}");
}

const COUPLED_SCREW: &str = r#"(import "std") (gravity 0 0 -9.81m/s2) (t-span 0 1s)
        (import "../tests/fixtures/dynamics/carriage.ink" as car)
        (def spec (get (read-json "../tests/fixtures/dynamics/ratings.json") "nut"))
        (body nut (shape (cylinder-z 14 40)) (attr density 7.85g/cm3) (frame load (at)))
        (body screw (shape (cylinder-z 6 600)) (attr density 7.85g/cm3))
        (body block (shape (box 50 50 50)) (attr mass 2000g))
        (assembly (axis (a 0))
          (instance rail car.rail)
          (instance c car.carriage (frame-of rail) (slide x (* 4 (/ a 360))))
          (instance block block (at (move 0 0 33) (frame-of c)))
          (instance n nut (at (rot-y 90) (move 0 0 20) (frame-of c)))
          (instance sc screw (at (rot-y 90) (move 0 0 20) (frame-of rail)) (turn z a) (effort-limits -1e5N*mm 1e5N*mm))
          (relate sc n (lead-screw 4 0.9)))
        (assembly root (instance x (axis (* 90 (+ 150 (* 50 (sin (* 360deg/s t))))))))"#;

#[test]
fn a_coupled_screws_nut_carries_its_thrust() {
    let src = format!(
        r#"{COUPLED_SCREW}
        (def s (reaction root/x/c (by root/x/c root/x/n)))
        (def r (reaction root/x/c (frame-of root/x/c)))
        (require thrust (value (nth (nth s 1) 2) > -1e9N))
        (require pitch (value (nth (nth s 0) 4) > -1e9N*mm))
        (require pull (value (max (nth (tension root/x/sc root/x/n) 0) (nth (tension root/x/sc root/x/n) 1)) > -1e9N))
        (require fx (value (nth r 0) > -1e9N))
        (require my (value (nth r 4) > -1e9N*mm))"#
    );
    let read = claims_at_moment(&turned(&src), 0.25);
    let of = |n: &str| read.iter().find(|x| x.0 == n).unwrap_or_else(|| panic!("no claim {n}: {read:?}")).3;
    assert!(of("pull") > 4.0, "the thrust {}", of("pull"));
    near(of("thrust").abs(), of("pull"), 1e-9 * of("pull"), "the nut's share: the screw's thrust");
    near(of("fx"), 0.0, 1e-9 * of("pull"), "the slide passes nothing: the screw does");
    near(of("pitch"), of("my"), 1e-9 * of("my").abs(), "the guide's pitch: the reaction left, the thrust's line in it");
}

#[test]
fn couplings_the_motion_does_not_fix_are_refused() {
    let drive = |turn: &str, limits: &str, twin: bool| {
        let second = if twin {
            "(instance pa2 pa (at (move 0 0 20) (frame-of m))) (instance s2 pb (at (move 0 0 20) (frame-of s))) (relate pa2 s2 (belt-drive 10 20 100N 0.95))"
        } else {
            ""
        };
        format!(
            r#"(import "std") (gravity 0 0 0) (t-span 0 1s)
            (body rotor (shape (cylinder-z 4 30)) (attr density 1g/cm3))
            (body pa (shape (cylinder-z 10 6)) (attr density 1g/cm3))
            (body pb (shape (cylinder-z 20 6)) (attr density 1g/cm3))
            (assembly (drive (a 0))
              (instance m rotor (at) (turn z a) (effort-limits {limits}))
              (instance pa pa (at (frame-of m)))
              (instance s pb (at (move 100 0 0)) (turn z (* {turn} a)))
              (relate pa s (belt-drive 10 20 100N 0.95)) {second})
            (assembly root (instance d (drive (* 360 (/ t 1s)))))
            (load drag root/d/s (torque 0 0 -1000N*mm))
            (require t (value (nth (tension root/d/pa root/d/s) 0) > 0))"#
        )
    };
    let t = |src: String| claims_at_moment(&src, 0.25).into_iter().find(|x| x.0 == "t").unwrap();
    let open = t(drive("0.5", "-2000N*mm 2000N*mm", false));
    assert!(open.1 == Status::Holds && (open.3 - 125.0).abs() < READ * 125.0, "the open belt, locked: 100 + 50 / 2: {open:?}");
    let crossed = t(drive("-0.5", "-2000N*mm 2000N*mm", false));
    assert!(crossed.1 == Status::Unknown && crossed.2.contains("separates its parts") && crossed.2.contains("crossed belt"), "{crossed:?}");
    let twin = t(drive("0.5", "-2000N*mm 2000N*mm", true));
    assert!(twin.1 == Status::Unknown && twin.2.contains("couplings in parallel") && twin.2.contains("stiffness"), "{twin:?}");
    let required = model(&drive("0.5", "-2000N*mm 2000N*mm", false)).at(0.25).effort[0];
    assert!((required - 500.0 / 0.95).abs() < 1e-9);
    let fixed = required.next_up();
    let rounded = t(drive("0.5", &format!("{fixed}N*mm {fixed}N*mm"), false));
    assert!(rounded.1 == Status::Holds && (rounded.3 - 125.0).abs() < READ * 125.0, "{rounded:?}");
    let unpowered = t(drive("0.5", "0 0", false));
    assert!(unpowered.1 == Status::Unknown && unpowered.2.contains("different from its fixed rating of 0"), "{unpowered:?}");
}

#[test]
fn a_tension_rests_on_its_own_trains_balances() {
    let src = r#"(import "std") (gravity 0 0 0) (t-span 0 1s)
        (body rotor (shape (cylinder-z 4 30)) (attr density 1g/cm3))
        (body pa (shape (cylinder-z 10 6)) (attr density 1g/cm3))
        (body pb (shape (cylinder-z 20 6)) (attr density 1g/cm3))
        (assembly (drive (a 0))
          (instance m rotor (at) (turn z a) (effort-limits -2000N*mm 2000N*mm))
          (instance pa pa (at (frame-of m)))
          (instance s pb (at (move 100 0 0)) (turn z (* 0.5 a)))
          (relate pa s (belt-drive 10 20 100N 0.95)))
        (assembly (stuck (a 0))
          (instance m rotor (at) (turn z a) (effort-limits 0N*mm 0N*mm))
          (instance pa pa (at (frame-of m)))
          (instance s pb (at (move 100 0 0)) (turn z (* 0.5 a)))
          (relate pa s (belt-drive 10 20 100N 0.95)))
        (assembly root (instance d (drive (* 360 (/ t 1s)))) (instance k (stuck (* 360 (/ t 1s))) (at (move 0 500 0))))
        (load drag root/d/s (torque 0 0 -1000N*mm))
        (load drag2 root/k/s (torque 0 0 -1000N*mm))
        (require free (value (nth (tension root/d/pa root/d/s) 0) > 0))
        (require free-shaft (value (nth (reaction root/d/m (at)) 0) < 0))
        (require stuck (value (nth (tension root/k/pa root/k/s) 0) > 0))
        (require stuck-shaft (value (nth (reaction root/k/m (at)) 0) < 0))"#;
    let c = claims_at_moment(src, 0.25);
    let of = |n: &str| c.iter().find(|x| x.0 == n).unwrap_or_else(|| panic!("no claim {n}: {c:?}"));
    let free = of("free");
    assert!(free.1 == Status::Holds && (free.3 - 125.0).abs() < READ * 125.0, "{free:?}");
    let shaft = of("free-shaft");
    assert!(shaft.1 == Status::Holds && (shaft.3 + 200.0 * (1.0f64 - 0.01).sqrt()).abs() < READ * 200.0, "{shaft:?}");
    for n in ["stuck", "stuck-shaft"] {
        let x = of(n);
        assert!(x.1 == Status::Unknown && x.2.contains("root/k/m") && x.2.contains("fixed rating of 0"), "{x:?}");
    }
}

#[test]
fn a_tension_names_what_its_balances_leave_out() {
    let m = reacting(
        r#"(import "std") (gravity 0 -9.81m/s2 0) (t-span 0 1s)
        (def a 100) (def b 400) (def c 300) (def o4 350)
        (body crank (shape (move (box 100 4 4) 50 0 0)) (attr density 1g/cm3))
        (body coupler (shape (move (box 400 4 4) 200 0 0)) (attr density 1g/cm3))
        (body rocker (shape (move (box 300 4 4) 150 0 0)) (attr density 1g/cm3))
        (body rotor (shape (cylinder-z 4 10)) (attr density 1g/cm3))
        (body pul (shape (cylinder-z 10 4)) (attr density 1g/cm3))
        (fn ax (p) (* a (cos (deg->rad p))))
        (fn ay (p) (* a (sin (deg->rad p))))
        (fn ee (p) (sqrt (+ (square (- o4 (ax p))) (square (ay p)))))
        (fn th3 (p) (+ (atan2 (neg (ay p)) (- o4 (ax p))) (acos (/ (- (+ (* b b) (square (ee p))) (* c c)) (* 2 b (ee p))))))
        (fn bx (p) (+ (ax p) (* b (cos (th3 p)))))
        (fn by (p) (+ (ay p) (* b (sin (th3 p)))))
        (assembly (fourbar (p 0))
          (instance m rotor (at (move -200 0 0)) (turn z p) (effort-limits -1e6N*mm 1e6N*mm))
          (instance mp pul (at (frame-of m)))
          (instance crank crank (at) (turn z p))
          (instance cp pul (at (frame-of crank)))
          (instance coupler coupler (at (rot-z (rad->deg (th3 p))) (move (ax p) (ay p) 0)))
          (instance rocker rocker (at (rot-z (rad->deg (atan2 (by p) (- (bx p) o4)))) (move o4 0 0)))
          (relate mp cp (belt-drive 10 10 50N 0.98)))
        (assembly root (instance f (fourbar (* (rad->deg 10) (/ t 1s)))))"#,
        &["root/f/crank"],
        true,
    )
    .unwrap_or_else(|e| panic!("{}", e.message));
    assert_eq!(m.unseparated, ["root/f/coupler", "root/f/rocker"], "what the crank's balance leaves out");
    assert_eq!(m.reactions[0].moves_with, ["root/f/coupler", "root/f/rocker"], "and the crank's reaction");
}

#[test]
fn couplings_resting_at_an_instant_centre_answer() {
    let planet = |motion: &str, sun: &str, planet: &str| {
        format!(
            r#"(import "std") (gravity 0 0 0) (t-span 0 1s)
            (fn gear (z) (subtract (extrude-z (involute-gear-2d z 2 20 0) -5 5) (cylinder-z 4 20)))
            (body sun (shape (gear 20)) (attr density 7.85g/cm3))
            (body planet (shape (gear 20)) (attr density 7.85g/cm3))
            (body arm (shape (move (box 60 8 4) 20 0 -10)) (attr density 2.7g/cm3))
            (assembly (pg (a 0) (c 0))
              (instance s sun (at) {sun})
              (instance k arm (at) (turn z c) (effort-limits -5000N*mm 5000N*mm))
              (instance p planet (at (move 40 0 0) (frame-of k)) (turn z (mesh-turn 20 20 0 {planet})))
              (relate s p (gear-mesh 20 20 2 20 0 0.98)))
            (assembly root (instance g (pg {motion})))
            (load drag root/g/p (torque 0 0 -500N*mm))
            (require tooth (value (max (nth (tension root/g/s root/g/p) 0) (nth (tension root/g/s root/g/p) 1)) > -1e9N))"#
        )
    };
    let tooth = |src: String| claims_at_moment(&src, 0.25).into_iter().find(|x| x.0 == "tooth").unwrap();
    let fn_ = 25.0 / 20f64.to_radians().cos();
    for (motion, sun, turn, passed) in
        [("(* 360 (/ t 1s)) (* 90 (/ t 1s))", "(turn z a) (effort-limits -5000N*mm 5000N*mm)", "(- a c)", 0.98), ("0 (* 90 (/ t 1s))", "", "(neg c)", 1.0)]
    {
        let t = tooth(planet(motion, sun, turn));
        assert!(t.1 == Status::Holds && (t.3 - passed * fn_).abs() < READ * fn_, "{motion}: {t:?}");
    }
    let roll = |rb: &str| {
        claims_at_moment(
            &format!(
                r#"(import "std") (gravity 0 0 0) (t-span 0 1s)
                (body cart (shape (box 60 40 10)) (attr density 1g/cm3))
                (body pul (shape (cylinder-z 10 6)) (attr density 1g/cm3))
                (body clamp (shape (move (box 10 10 6) -205 -10 0)) (attr density 1g/cm3))
                (assembly (axis (s 0))
                  (instance clamp clamp (at))
                  (instance cart cart (at (move 0 0 -20)) (slide x s) (effort-limits -1e4N 1e4N))
                  (instance idler pul (at (move 0 0 20) (frame-of cart)) (turn z (rad->deg (/ s (neg {rb})))))
                  (relate clamp idler (belt-span (vec (vec -200 -10 0) (vec s -10 0)) 50N 1)))
                (assembly root (instance a (axis (* 100 (/ t 1s)))))
                (load drag root/a/idler (torque 0 0 200N*mm))
                (require span (value (nth (tension root/a/clamp root/a/idler) 0) > -1e9N))"#
            ),
            0.25,
        )
        .into_iter()
        .find(|x| x.0 == "span")
        .unwrap()
    };
    let r = roll("10");
    assert!(r.1 == Status::Holds && (r.3 - 20.0).abs() < READ * 20.0, "{r:?}");
    assert_eq!(roll("10.001").1, Status::Holds, "a radius at a catalog's rounding passes");
    let wrong = roll("-10");
    assert!(wrong.1 == Status::Unknown && wrong.2.contains("separates its parts at -2.000000"), "{wrong:?}");
}

#[test]
fn a_planets_loss_is_charged_in_its_carriers_frame() {
    let src = |sun: &str, motion: &str, planet: &str, drag: f64| {
        format!(
            r#"(import "std") (gravity 0 0 0) (t-span 0 1s)
            (fn gear (z) (subtract (extrude-z (involute-gear-2d z 2 20 0) -5 5) (cylinder-z 4 20)))
            (body sun (shape (gear 20)) (attr density 1e-6g/mm3))
            (body planet (shape (gear 20)) (attr density 1e-6g/mm3))
            (body arm (shape (move (box 60 8 4) 20 0 -10)) (attr density 1e-6g/mm3))
            (assembly (pg (a 0) (c 0))
              (instance s sun (at) {sun})
              (instance k arm (at) (turn z c) (effort-limits -5000N*mm 5000N*mm))
              (instance p planet (at (move 40 0 0) (frame-of k)) (turn z (mesh-turn 20 20 0 {planet})))
              (relate s p (gear-mesh 20 20 2 20 0 0.98)))
            (assembly root (instance g (pg {motion} (* 90 (/ t 1s)))))
            (load drag root/g/p (torque 0 0 {drag}N*mm))
            (require arm (value (nth (reaction root/g/k (at)) 5) > -1e9N*mm))
            (require sun (value (nth (reaction root/g/s (at)) 5) > -1e9N*mm))"#
        )
    };
    let turning = "(turn z a) (effort-limits -5000N*mm 5000N*mm)";
    let (more, less): (f64, f64) = (1000.0 + 500.0 * (1.0 / 0.98 - 1.0), 1000.0 - 500.0 * 0.02);
    for (sun, motion, planet, drag, arm) in [
        ("", "0", "(neg c)", -500.0, more),
        ("", "0", "(neg c)", 500.0, -less),
        (turning, "(* 360 (/ t 1s))", "(- a c)", -500.0, less),
        (turning, "(* 360 (/ t 1s))", "(- a c)", 500.0, -more),
    ] {
        let src = src(sun, motion, planet, drag);
        let of = values_at(&src, 0.25);
        let c = claims_at_moment(&src, 0.25);
        let e = c.iter().find(|x| x.0 == "effort-limits:root/g/k").unwrap();
        assert_eq!(e.1, Status::Holds, "{motion} {drag}: {e:?}");
        near(5000.0 - e.3, arm.abs(), READ * arm.abs(), "the carrier's effort, the mesh's loss in the carrier's frame among it");
        near(of("arm"), arm, 1e-6, "the carrier's reaction about its axis: its effort");
        near(of("sun"), -arm - drag, 1e-6, "the sun's: what the carrier and the drag leave");
        if !sun.is_empty() {
            let s = c.iter().find(|x| x.0 == "effort-limits:root/g/s").unwrap();
            near(5000.0 - s.3, (arm + drag).abs(), 1e-6, "the sun's effort, its reaction");
        }
        frictions_do_their_loss(&src, 0.25);
    }
}

/// By hand (Willis): pushing 2000 / 0.95 / 100 = 21.053 N with 20 N in the span; back, 19 N each.
#[test]
fn a_pulley_on_a_carriage_loses_in_its_frame() {
    let src = |v: &str| {
        format!(
            r#"(import "std") (gravity 0 0 0) (t-span 0 1s)
            (body cart (shape (box 60 40 10)) (attr density 1g/cm3))
            (body pul (shape (cylinder-z 10 6)) (attr density 1g/cm3))
            (body clamp (shape (move (box 10 10 6) -205 -10 0)) (attr density 1g/cm3))
            (assembly (axis (s 0))
              (instance clamp clamp (at))
              (instance cart cart (at (move 0 0 -20)) (slide x s) (effort-limits -100N 1e6N))
              (instance idler pul (at (move 0 0 20) (frame-of cart)) (turn z (rad->deg (/ s -10))))
              (relate clamp idler (belt-span (vec (vec -200 -10 0) (vec s -10 0)) 50N 0.95)))
            (assembly root (instance a (axis (* {v} (/ t 1s)))))
            (load drag root/a/idler (torque 0 0 200N*mm))
            (require span (value (nth (tension root/a/clamp root/a/idler) 0) > -1e9N))"#
        )
    };
    for (v, push, span, lost) in [(100.0, 2000.0 / 0.95 / 100.0, 20.0, 2000.0 * (1.0 / 0.95 - 1.0)), (-100.0, 0.95 * 20.0, 0.95 * 20.0, 2000.0 * 0.05)] {
        let c = claims_at_moment(&src(&v.to_string()), 0.25);
        let at = |n: &str| c.iter().find(|x| x.0 == n).unwrap_or_else(|| panic!("no claim {n}: {c:?}"));
        let (t, e) = (at("span"), at("effort-limits:root/a/cart"));
        assert!(t.1 == Status::Holds && e.1 == Status::Holds, "{v}: {c:?}");
        near(t.3, span, READ * span, "the span's tension: what passes to the pulley, or from it");
        let effort = e.3 - 100.0;
        near(effort, push, READ * push.abs(), "the carriage's effort, the loss in its frame among it");
        near(effort * v + 200.0 * (-v / 10.0), lost, READ * (effort * v).abs(), "what is lost, of what passes");
        frictions_do_their_loss(&src(&v.to_string()), 0.25);
    }
}

/// By hand (Willis): the tooth carries 20 N, friction 20 (1 / 0.98 - 1) = 0.408 N; driven, 19.6 N.
#[test]
fn a_pinion_on_a_carriage_beside_a_moving_rack_loses_in_its_frame() {
    let src = |vs: f64, vq: f64, drag: f64| {
        format!(
            r#"(import "std") (gravity 0 0 0) (t-span 0 1s)
            (body cart (shape (box 60 40 10)) (attr density 1e-6g/mm3))
            (body pinion (shape (subtract (extrude-z (involute-gear-2d 20 1 20 0) -4 4) (cylinder-z 2 20))) (attr density 1e-6g/mm3))
            (body rack (shape (max (extrude-z (involute-rack-2d 1 20 0) -4 4) (slab-x -60 60) (- -4 y))) (attr density 1e-6g/mm3))
            (assembly (pair (s 0) (q 0))
              (instance k cart (at (move 0 10 20)) (slide x s) (effort-limits -100N 1e6N))
              (instance p pinion (at (move 0 0 -20) (frame-of k)) (turn z (rad->deg (/ (- q s) 10))))
              (instance r rack (at) (slide x q) (effort-limits -100N 1e6N))
              (relate p r (rack-mesh 20 1 20 0 0.98)))
            (assembly root (instance g (pair (* {vs} (/ t 1s)) (* {vq} (/ t 1s)))))
            (load drag root/g/p (torque 0 0 {drag}N*mm))
            (require tooth (value (max (nth (tension root/g/p root/g/r) 0) (nth (tension root/g/p root/g/r) 1)) > -1e9N))"#
        )
    };
    let cos = 20f64.to_radians().cos();
    for (vs, vq) in [(100.0, 40.0), (0.0, 70.0)] {
        for drag in [200.0f64, -200.0] {
            let gives = drag * (vq - vs) / 10.0;
            let (tooth, push) = if gives < 0.0 { (20.0, 20.0 / 0.98) } else { (0.98 * 20.0, 0.98 * 20.0) };
            let carriage = push * drag.signum();
            let c = claims_at_moment(&src(vs, vq, drag), 0.25);
            let at = |n: &str| c.iter().find(|x| x.0 == n).unwrap_or_else(|| panic!("no claim {n}: {c:?}"));
            assert!(c.iter().all(|x| x.1 == Status::Holds), "{vs} {vq} {drag}: {c:?}");
            near(at("tooth").3, tooth / cos, 1e-6, "the tooth force: what passes to the pinion, or from it");
            near(at("effort-limits:root/g/k").3 - 100.0, carriage, 1e-6, "the carriage's effort");
            near(at("effort-limits:root/g/r").3 - 100.0, -carriage, 1e-6, "the rack's, the mesh's friction between them");
            let lost = carriage * vs - carriage * vq + gives;
            near(lost, if gives < 0.0 { -gives * (1.0 / 0.98 - 1.0) } else { gives * 0.02 }, 1e-4, "what is lost, of what enters the mesh");
            frictions_do_their_loss(&src(vs, vq, drag), 0.25);
        }
    }
}

#[test]
fn a_bevel_on_a_turning_arm_loses_in_its_frame() {
    for (drag, arm) in [(-200.0, 600.0 / 0.98), (200.0, -0.98 * 600.0)] {
        let src = bevel_on_arm(drag, 0.0);
        let e = claims_at_moment(&src, 0.0).into_iter().find(|x| x.0 == "effort-limits:root/g/k").unwrap();
        assert_eq!(e.1, Status::Holds, "{drag}: {e:?}");
        near(e.3 - 1000.0, arm, 1e-4, "the arm's effort, the mesh's loss in its frame among it");
        frictions_do_their_loss(&src, 0.0);
    }
}

fn bevel_on_arm(drag: f64, d: f64) -> String {
    format!(
        r#"(import "std") (gravity 0 0 0) (t-span 0 1s)
        (fn bevel (n d) (max (straight-bevel-gear n 1.5 20 0 (rad->deg d) 25.576 35.576) (- (len3 x y z) 40)))
        (body pinion (shape (bevel 15 (atan2 15 45))) (attr density 1e-6g/mm3))
        (body wheel (shape (bevel 45 (atan2 45 15))) (attr density 7.85g/cm3))
        (body arm (shape (move (box 4 8 60) 0 0 20)) (attr density 1e-6g/mm3))
        (assembly (diff (c 0))
          (instance w wheel (at (rot-y 90)))
          (instance k arm (at (rot-y 90)) (turn z c) (effort-limits -1000N*mm 1e6N*mm))
          (instance p pinion (at (rot-y -90) (frame-of k)) (turn z (* 3 (+ 1 {d}) c)))
          (relate p w (bevel-mesh 15 45 1.5 10 20 0 0.98)))
        (assembly root (instance g (diff (* 90 (/ t 1s)))))
        (load drag root/g/p (torque 0 0 {drag}N*mm))"#
    )
}

#[test]
fn a_ratio_off_by_a_catalogs_rounding_passes_and_a_wrong_one_is_refused() {
    let fixed = |d: f64| {
        bevel_on_arm(-200.0, d)
            .replace("(instance w wheel (at (rot-y 90)))", "(instance w wheel (at (rot-y 90)) (turn z (neg c)) (effort-limits -1000N*mm 1e6N*mm))")
            .replace("(instance k arm (at (rot-y 90)) (turn z c) (effort-limits -1000N*mm 1e6N*mm))", "")
            .replace("(at (rot-y -90) (frame-of k))", "(at)")
    };
    let screw = |d: f64| {
        format!(
            r#"(import "std") (gravity 0 0 0) (t-span 0 1s)
            (body rotor (shape (cylinder-z 4 30)) (attr density 7.85g/cm3))
            (body screw (shape (move (cylinder-z 4 200) 0 0 100)) (attr density 7.85g/cm3))
            (body block (shape (box 40 40 20)) (attr density 2.7g/cm3))
            (assembly (lift (a 0))
              (instance rotor rotor (at (move 0 0 -40)) (turn z a) (effort-limits -2000N*mm 2000N*mm))
              (instance screw screw (frame-of rotor))
              (instance c block (at (move 0 0 100)) (slide z (* 8 (+ 1 {d}) (/ a 360))))
              (relate screw c (lead-screw 8 0.4 0.3)))
            (assembly root (instance l (lift (* 360 (/ t 1s)))))
            (load weight root/l/c (force 0 0 -200N))"#
        )
    };
    let pairs: [(&str, &dyn Fn(f64) -> String); 3] = [("on an arm", &|d| bevel_on_arm(-200.0, d)), ("fixed", &fixed), ("screw", &screw)];
    for (what, src) in pairs {
        for (d, passes) in [(0.0, true), (1e-8, true), (1e-6, true), (1e-4, true), (1e-3, true), (5e-3, false), (1e-2, false)] {
            let c = claims_at_moment(&src(d), 0.0);
            let e = c.iter().find(|x| x.0.starts_with("effort-limits:")).unwrap_or_else(|| panic!("{what}: {c:?}"));
            if passes {
                assert_eq!(e.1, Status::Holds, "{what} off by {d}: {e:?}")
            } else {
                assert!(e.1 == Status::Unknown && e.2.contains("separates its parts"), "{what} off by {d}: {e:?}")
            }
        }
    }
}

#[test]
fn a_pinion_on_a_carriage_on_a_moving_parent_loses_in_the_parents_frame() {
    let src = |parent: &str, rate: &str, drag: f64| {
        let (unit, along) = if parent.starts_with("(slide") { ("N", 1) } else { ("N*mm", 5) };
        format!(
            r#"(import "std") (gravity 0 0 0) (t-span 0 1s)
            (body plate (shape (box 200 200 4)) (attr density 1e-7g/mm3))
            (body cart (shape (box 60 40 10)) (attr density 1e-7g/mm3))
            (body pinion (shape (subtract (extrude-z (involute-gear-2d 20 1 20 0) -4 4) (cylinder-z 2 20))) (attr density 1e-7g/mm3))
            (body rack (shape (max (extrude-z (involute-rack-2d 1 20 0) -4 4) (slab-x -60 60) (- -4 y))) (attr density 1e-7g/mm3))
            (assembly (pair (u 0) (s 0))
              (instance j plate (at (move 0 0 -40)) {parent} (effort-limits -1000{unit} 1e6{unit}))
              (instance k cart (at (move 0 10 60) (frame-of j)) (slide x s) (effort-limits -1000N 1e6N))
              (instance p pinion (at (move 0 0 -20) (frame-of k)) (turn z (rad->deg (/ (neg s) 10))))
              (instance r rack (at (move 0 0 40) (frame-of j)))
              (relate p r (rack-mesh 20 1 20 0 0.98)))
            (assembly root (instance g (pair (* {rate} (/ t 1s)) (* 100 (/ t 1s)))))
            (load drag root/g/p (torque 0 0 {drag}N*mm))
            (require carriage (value (nth (reaction root/g/k) 0) > -1e9N))
            (require parent (value (nth (reaction root/g/j) {along}) > -1e9{unit}))"#
        )
    };
    for (parent, rate, turns) in [("(slide y u)", "40", 0.0), ("(turn z u)", "90", 90f64.to_radians())] {
        for drag in [200.0f64, -200.0] {
            let carriage = if drag > 0.0 { 20.0 / 0.98 } else { -0.98 * 20.0 };
            let held = if turns != 0.0 { -drag } else { 0.0 };
            let src = src(parent, rate, drag);
            let c = claims_at_moment(&src, 0.0);
            let at = |n: &str| c.iter().find(|x| x.0 == n).unwrap_or_else(|| panic!("no claim {n}: {c:?}"));
            assert!(c.iter().filter(|x| x.0.starts_with("effort-limits:")).all(|x| x.1 == Status::Holds), "{parent} {drag}: {c:?}");
            let (ek, ej) = (at("effort-limits:root/g/k").3 - 1000.0, at("effort-limits:root/g/j").3 - 1000.0);
            near(ek, carriage, 1e-6, "the carriage's effort");
            near(ej, held, 1e-6, "the parent's");
            let of = values_at(&src, 0.0);
            near(of("carriage"), ek, 1e-6, "the carriage's reaction along its slide: its effort");
            near(of("parent"), ej, 1e-6, "the parent's along its motion: its effort");
            let lost = ek * 100.0 + ej * turns + drag * (turns - 10.0);
            near(lost, if drag > 0.0 { 2000.0 * (1.0 / 0.98 - 1.0) } else { 2000.0 * 0.02 }, 1e-4, "what is lost, of what enters the mesh");
            frictions_do_their_loss(&src, 0.0);
        }
    }
    let apart = src("(slide z u)", "40", 200.0).replace("(instance r rack (at (move 0 0 40) (frame-of j)))", "(instance r rack (at))");
    let c = claims_at_moment(&apart, 0.0);
    let e = c.iter().find(|x| x.0 == "effort-limits:root/g/k").unwrap();
    assert!(e.1 == Status::Unknown && e.2.contains("no one carrier's frame") && e.2.contains("on two its partner does not ride"), "{e:?}");
}

#[test]
fn a_coupling_whose_ends_move_apart_in_no_carriers_frame_is_refused() {
    let src = |fixed: &str, turn: &str| {
        format!(
            r#"(import "std") (gravity 0 0 0) (t-span 0 1s)
            (body cart (shape (box 60 40 10)) (attr density 1g/cm3))
            (body pul (shape (cylinder-z 10 6)) (attr density 1g/cm3))
            (assembly (axis (s 0) (a 0))
              {fixed}
              (instance cart cart (at (move 0 0 -20)) (slide x s) (effort-limits -1e4N 1e4N))
              (instance idler pul (at (move 0 0 20) (frame-of cart)) (turn z {turn}))
              (relate m idler (belt-span (vec (vec -200 -10 0) (vec s -10 0)) 50N 0.95)))
            (assembly root (instance g (axis (* 100 (/ t 1s)) (* 360 (/ t 1s)))))
            (load drag root/g/idler (torque 0 0 200N*mm))
            (require span (value (nth (tension root/g/m root/g/idler) 0) > -1e9N))"#
        )
    };
    let motor = "(instance m pul (at (move -200 0 0)) (turn z a) (effort-limits -1e4N*mm 1e4N*mm))";
    let carts = "(instance n cart (at (move -200 0 -20)) (slide x (/ s 2)) (effort-limits -1e4N 1e4N)) (instance m pul (at (move 0 0 20) (frame-of n)) (turn z a) (effort-limits -1e4N*mm 1e4N*mm))";
    for (fixed, turn) in [(motor, "(rad->deg (+ (/ s -10) (* (/ pi 180) a)))"), (carts, "(rad->deg (+ (/ s -20) (* (/ pi 180) a)))")] {
        let c = claims_at_moment(&src(fixed, turn), 0.25);
        let t = c.iter().find(|x| x.0 == "span").unwrap();
        assert!(t.1 == Status::Unknown && t.2.contains("no one carrier's frame"), "{fixed}: {t:?}");
    }
}

/// By hand: the deck's 1000 x 8 / (2 pi) = 1273.24 N mm could pass the screw too, 2364.6 N mm more loss.
#[test]
fn an_effort_whose_loss_leaves_bodies_out_is_decided_past_them() {
    let src = |lim: f64| {
        format!(
            r#"(import "std") (gravity 0 0 0) (t-span 0 1s)
            (body rotor (shape (cylinder-z 4 30)) (attr density 7.85g/cm3))
            (body screw (shape (move (cylinder-z 4 200) 0 0 100)) (attr density 7.85g/cm3))
            (body block (shape (box 40 40 20)) (attr density 2.7g/cm3))
            (body deck (shape (box 100 100 5)) (attr density 2.7g/cm3))
            (assembly (lift (a 0))
              (instance rotor rotor (at (move 0 0 -40)) (turn z a) (effort-limits -{lim}N*mm {lim}N*mm))
              (instance screw screw (frame-of rotor))
              (instance c block (at (move 0 0 100)) (slide z (* 8 (/ a 360))))
              (instance deck deck (at (move 200 0 100)) (slide z (* 8 (/ a 360))))
              (relate screw c (lead-screw 8 0.35)))
            (assembly root (instance l (lift (* 360 (/ t 1s)))))
            (load weight root/l/c (force 0 0 -200N))
            (load payload root/l/deck (force 0 0 -1000N))"#
        )
    };
    let effort = |lim: f64| claims_at_moment(&src(lim), 0.25).into_iter().find(|x| x.0 == "effort-limits:root/l/rotor").unwrap();
    let ideal = |f: f64| f * 8.0 / (2.0 * std::f64::consts::PI);
    let held = effort(5000.0);
    let loss = ideal(1000.0) * (1.0 / 0.35 - 1.0);
    near(held.3, 5000.0 - (ideal(200.0) / 0.35 + ideal(1000.0)) - loss, 1e-3, "the margin, the deck's ideal, less what the deck's loss may add");
    assert_eq!(held.1, Status::Holds);
    let close = effort(4000.0);
    assert!(
        close.1 == Status::Unknown && close.2.contains("root/l/deck") && close.2.contains(&format!("{:.6e}, its couplings' loss", ideal(1000.0) * (1.0 / 0.35 - 1.0))),
        "{close:?}"
    );

    let m = model(&src(5000.0));
    let mut at = (*m.at(0.25)).clone();
    assert_eq!(m.effort_within(0, &at, 0.0), Some(true), "held past its bound");
    at.loss_bound[0] = f64::NAN;
    assert_eq!(m.effort_within(0, &at, 0.0), None);
    let why = m.undecided(0, &at, 0.0);
    assert!(why.contains("no bound (not a number)") && why.contains("undecided"), "{why}");
    let m = model(&src(4000.0));
    let mut at = (*m.at(0.25)).clone();
    let j = at.sites.iter().position(|s| s.weights[0] != 0.0).expect("a site along the rotor's coordinate");
    (at.sites[j].shared, at.sites[j].unfed) = (true, 1.0);
    let why = m.undecided(0, &at, 0.0);
    assert!(why.contains("root/l/deck") && why.contains("routed belt meets another stage"), "{why}");
}

#[test]
fn a_tensions_rounding_is_its_balances_over_its_arm() {
    let src = r#"(import "std") (gravity 0 0 0) (t-span 0 1s)
            (body rotor (shape (cylinder-z 4 30)) (attr density 7.85g/cm3))
            (body screw (shape (move (cylinder-z 4 200) 0 0 100)) (attr density 7.85g/cm3))
            (body block (shape (box 40 40 20)) (attr density 2.7g/cm3))
            (assembly (lift (a 0))
              (instance rotor rotor (at (move 0 0 -40)) (turn z a))
              (instance screw screw (frame-of rotor))
              (instance c block (at (move 0 0 100)) (slide z (* 2 (/ a 360))) (effort-limits 200N 200N))
              (relate screw c (lead-screw 2 1)))
            (assembly root (instance l (lift (* 360 (/ t 1s)))))
            (load weight root/l/c (force 0 0 -200.0000001N))"#;
    let m = model(src);
    let at = m.at(0.5);
    let [(r, true)] = m.balancing()[..] else { panic!("one turn balance: {:?}", m.balancing()) };
    let (force, moment) = at.reactions[r].rounding();
    let o = &at.reactions[r].frame[9..12];
    let arm = 2.0 / (2.0 * std::f64::consts::PI);
    let want = (moment + (o[0] * o[0] + o[1] * o[1] + o[2] * o[2]).sqrt() * force) / arm;
    assert!(want > 0.0 && at.tension_noise.iter().all(|n| (n / want - 1.0).abs() < 1e-12), "{:?} against {want}", at.tension_noise);
    let k = m.coupling_index("root/l/screw", "root/l/c").expect("the screw's coupling");
    let band = m.tension_shortfall(&at, k).expect("a fixed drive short within rounding");
    let share = band[0] / want;
    assert!(share > 0.0 && band.iter().all(|b| (b / (share * want) - 1.0).abs() < 1e-12), "{band:?} against {want}");
}

fn planetary(e: f64, sun: &str, ring: &str, carrier: &str, planet: &str, load: f64) -> String {
    let reactions: String = ["s", "r", "k"]
        .iter()
        .flat_map(|p| (0..6).map(move |i| format!("(require {p}{i} (value (nth (reaction root/g/{p} (at)) {i}) > -1e9{}))\n", if i < 3 { "N" } else { "N*mm" })))
        .collect();
    format!(
        r#"(import "std") (gravity 0 0 0) (t-span 0 1s)
        (fn gear (z) (subtract (extrude-z (involute-gear-2d z 2 20 0) -5 5) (cylinder-z 4 20)))
        (body sun (shape (gear 20)) (attr density 1e-7g/mm3))
        (body planet (shape (gear 20)) (attr density 1e-7g/mm3))
        (body ring (shape (max (extrude-z (involute-gear-2d -60 2 20 0) -5 5) (cylinder-z 70 10))) (attr density 1e-7g/mm3))
        (body arm (shape (move (box 60 8 4) 20 0 -10)) (attr density 1e-7g/mm3))
        (assembly (pg (a 0))
          (instance s sun (at) {sun})
          (instance r ring (at) {ring})
          (instance k arm (at) (turn z {carrier}))
          (instance p planet (at (move 40 0 0) (frame-of k)) (turn z (mesh-turn 20 20 0 {planet})))
          (relate s p (gear-mesh 20 20 2 20 0 {e}))
          (relate p r (gear-mesh 20 -60 2 20 0 {e})))
        (assembly root (instance g (pg (* 360 (/ t 1s)))))
        (load drag root/g/k (torque 0 0 {load}N*mm))
        {reactions}"#
    )
}

fn planetary_balances(src: &str, load: f64) {
    let of = values_at(src, 0.25);
    for i in 0..6 {
        let sum: f64 = ["s", "r", "k"].iter().map(|p| of(&format!("{p}{i}"))).sum::<f64>() + if i == 5 { load } else { 0.0 };
        near(sum, 0.0, 1e-5, &format!("the reactions and the load, number {i}"));
    }
    frictions_do_their_loss(src, 0.25);
}

#[test]
fn a_planetary_trains_meshes_lose_in_series_in_its_carriers_frame() {
    for e in [0.98, 0.85, 0.7] {
        for (load, sun) in [(-1000.0, 1000.0 / (1.0 + 3.0 * e * e)), (1000.0, -1000.0 / (1.0 + 3.0 / (e * e)))] {
            let src = planetary(e, "(turn z a) (effort-limits -5000N*mm 5000N*mm)", "", "(/ a 4)", "(* 0.75 a)", load);
            let c = claims_at_moment(&src, 0.25);
            let eff = c.iter().find(|x| x.0 == "effort-limits:root/g/s").unwrap();
            assert_eq!(eff.1, Status::Holds, "{e} {load}: {eff:?}");
            near(5000.0 - eff.3, sun.abs(), READ * sun.abs(), "the sun's effort: E^2 through the train in the carrier's frame");
            let of = values_at(&src, 0.25);
            near(of("s5"), sun, 1e-9, "the sun's reaction about its axis, its effort");
            near(of("r5"), -load - sun, 1e-9, "the ring's, the rest");
            near(of("k5"), 0.0, 1e-9, "the passive carrier's, nothing");
            let w = std::f64::consts::PI / 180.0;
            let lost = sun * 360.0 * w + load * 90.0 * w;
            let passes = sun.abs() * 270.0 * w;
            near(lost, (1.0 - e * e) * if load < 0.0 { passes } else { passes / (e * e) }, 1e-9, "what is lost in the world, of what passes in the carrier's frame");
            planetary_balances(&src, load);
        }
    }
}

#[test]
fn a_planetary_trains_ring_drives_its_carrier_round_a_held_sun() {
    for e in [0.98, 0.85] {
        for (load, ring) in [(-1000.0, 3000.0 / (3.0 + e * e)), (1000.0, -3000.0 * e * e / (1.0 + 3.0 * e * e))] {
            let src = planetary(e, "", "(turn z a) (effort-limits -5000N*mm 5000N*mm)", "(* 0.75 a)", "(* -0.75 a)", load);
            let c = claims_at_moment(&src, 0.25);
            let eff = c.iter().find(|x| x.0 == "effort-limits:root/g/r").unwrap();
            assert_eq!(eff.1, Status::Holds, "{e} {load}: {eff:?}");
            near(5000.0 - eff.3, ring.abs(), READ * ring.abs(), "the ring's effort: E^2 through the train in the carrier's frame");
            let of = values_at(&src, 0.25);
            near(of("r5"), ring, 1e-9, "the ring's reaction about its axis, its effort");
            near(of("s5"), -load - ring, 1e-9, "the sun's, the rest");
            planetary_balances(&src, load);
        }
    }
}

/// By hand: 1000 / 4 / (0.98 x 0.9) = 283.447 N mm driving, 1000 / 4 x 0.98 x 0.9 = 220.5 driven back.
#[test]
fn two_meshes_in_series_multiply() {
    let src = |load: f64| {
        format!(
            r#"(import "std") (gravity 0 0 0) (t-span 0 1s)
            (fn gear (z) (subtract (extrude-z (involute-gear-2d z 2 20 0) -5 5) (cylinder-z 4 20)))
            (body pinion (shape (gear 20)) (attr density 1e-7g/mm3))
            (body wheel (shape (gear 40)) (attr density 1e-7g/mm3))
            (assembly idle (instance w wheel) (instance p pinion (at (move 0 0 20))))
            (assembly (train (a 0))
              (instance m pinion (at) (turn z a) (effort-limits -5000N*mm 5000N*mm))
              (instance i idle (at (move 60 0 0)) (turn z (mesh-turn 20 40 0 a)))
              (instance o wheel (at (move 60 60 20)) (turn z (mesh-turn 20 40 90 (mesh-turn 20 40 0 a))))
              (relate m i/w (gear-mesh 20 40 2 20 0 0.98))
              (relate i/p o (gear-mesh 20 40 2 20 0 0.9)))
            (assembly root (instance g (train (* 360 (/ t 1s)))))
            (load drag root/g/o (torque 0 0 {load}N*mm))"#
        )
    };
    for (load, motor) in [(-1000.0, 250.0 / (0.98 * 0.9)), (1000.0, 250.0 * 0.98 * 0.9)] {
        let c = claims_at_moment(&src(load), 0.25);
        let eff = c.iter().find(|x| x.0 == "effort-limits:root/g/m").unwrap();
        assert_eq!(eff.1, Status::Holds, "{load}: {eff:?}");
        near(5000.0 - eff.3, motor, READ * motor.abs(), "the motor's effort, the stages' efficiencies multiplied");
        frictions_do_their_loss(&src(load), 0.25);
    }
}

/// By hand (Willis): T_r = 3 E^2 T_s where the sun gives power, 3 T_s / E^2 where the ring does; T_k = -(T_s + T_r).
fn planetary_chain(stages: &[(char, char, char)], e: f64, tail: Option<f64>, limit: &str, load: f64) -> (String, f64) {
    let at = |c: char| "srk".find(c).unwrap();
    let mut speeds: Vec<[f64; 3]> = Vec::new();
    let mut input = 1.0;
    for &(held, inp, out) in stages {
        let mut w = [f64::NAN; 3];
        (w[at(held)], w[at(inp)]) = (0.0, input);
        let rest = 3 - at(held) - at(inp);
        w[rest] = match rest {
            0 => 4.0 * w[2] - 3.0 * w[1],
            1 => (4.0 * w[2] - w[0]) / 3.0,
            _ => (w[0] + 3.0 * w[1]) / 4.0,
        };
        input = w[at(out)];
        speeds.push(w);
    }
    let mut parts = String::new();
    for (i, (&(held, inp, _), w)) in stages.iter().zip(&speeds).enumerate() {
        let n = i + 1;
        for (c, body) in [('s', "sun"), ('r', "ring"), ('k', "arm")] {
            let (place, joint) = match () {
                _ if c == inp && i > 0 => (format!("(at (move 0 0 30) (frame-of {}{i}))", stages[i - 1].2), String::new()),
                _ if c == held => (format!("(at (move 0 0 {}))", 30 * i), String::new()),
                _ if c == inp => (format!("(at (move 0 0 {}))", 30 * i), format!("(turn z a) (effort-limits {limit})")),
                _ => (format!("(at (move 0 0 {}))", 30 * i), format!("(turn z (* {} a))", w[at(c)])),
            };
            parts += &format!("(instance {c}{n} {body} {place} {joint})\n");
        }
        parts += &format!("(instance p{n} planet (at (move 40 0 0) (frame-of k{n})) (turn z (mesh-turn 20 20 0 (* {} a))))\n", w[0] - w[2]);
        parts += &format!("(relate s{n} p{n} (gear-mesh 20 20 2 20 0 {e})) (relate p{n} r{n} (gear-mesh 20 -60 2 20 0 {e}))\n");
    }
    let n = stages.len();
    let (last, out) = (format!("{}{n}", stages[n - 1].2), speeds[n - 1][at(stages[n - 1].2)]);
    let mut on = last.clone();
    if let Some(et) = tail {
        parts += &format!("(instance tp pinion (at (move 0 0 30) (frame-of {last})))\n");
        parts += &format!("(instance tw wheel (at (move 60 0 {})) (turn z (mesh-turn 20 40 0 (* {out} a))))\n", 30 * n);
        parts += &format!("(relate tp tw (gear-mesh 20 40 2 20 0 {et}))\n");
        on = "tw".into();
    }
    let src = format!(
        r#"(import "std") (gravity 0 0 0) (t-span 0 1s)
        (fn gear (z) (subtract (extrude-z (involute-gear-2d z 2 20 0) -5 5) (cylinder-z 4 20)))
        (body sun (shape (gear 20)) (attr density 1e-7g/mm3))
        (body planet (shape (gear 20)) (attr density 1e-7g/mm3))
        (body pinion (shape (gear 20)) (attr density 1e-7g/mm3))
        (body wheel (shape (gear 40)) (attr density 1e-7g/mm3))
        (body ring (shape (max (extrude-z (involute-gear-2d -60 2 20 0) -5 5) (cylinder-z 70 10))) (attr density 1e-7g/mm3))
        (body arm (shape (move (box 60 8 4) 20 0 -10)) (attr density 1e-7g/mm3))
        (assembly (pg (a 0))
        {parts})
        (assembly root (instance g (pg (* 360 (/ t 1s)))))
        (load drag root/g/{on} (torque 0 0 {load}N*mm))"#
    );
    let mut held = match tail {
        Some(et) if load * -out > 0.0 => -et * load / 2.0,
        Some(et) => -load / (2.0 * et),
        None => load,
    };
    let mut effort = 0.0;
    for (&(_, inp, out), w) in stages.iter().zip(&speeds).rev() {
        let torques = |sigma: f64| -> [f64; 3] {
            let q = 3.0 * e.powf(sigma);
            let ts = match out {
                's' => held,
                'r' => held / q,
                _ => -held / (1.0 + q),
            };
            [ts, q * ts, -(1.0 + q) * ts]
        };
        let t = [2.0, -2.0]
            .into_iter()
            .find_map(|sigma| {
                let t = torques(sigma);
                ((sigma > 0.0) == (t[0] * (w[0] - w[2]) > 0.0)).then_some(t)
            })
            .expect("one way power passes");
        effort = t["srk".find(inp).unwrap()];
        held = -effort;
    }
    (src, effort)
}

#[test]
fn two_planetary_trains_in_series_multiply() {
    for e in [0.98f64, 0.85, 0.6, 0.3] {
        for load in [-1000.0, 1000.0] {
            let want = if load < 0.0 { 1000.0 / (1.0 + 3.0 * e * e).powi(2) } else { -1000.0 / (1.0 + 3.0 / (e * e)).powi(2) };
            let src = |limit: &str| planetary_chain(&[('r', 's', 'k'); 2], e, None, limit, load);
            near(src("").1, want, 1e-12 * want.abs(), "Willis's, stage by stage");
            let m = model(&src("-5000N*mm 5000N*mm").0).at(0.25);
            near(m.effort[0], want, 1e-9 * (1000.0 + want.abs()), &format!("{e} {load}: the first sun's effort"));
            assert_eq!(m.loss_bound[0], 0.0, "{e} {load}");
            let limit = if want < 0.0 { format!("{}N*mm 5000N*mm", want / 2.0) } else { format!("-5000N*mm {}N*mm", want / 2.0) };
            let c = claims_at_moment(&src(&limit).0, 0.25);
            let eff = c.iter().find(|x| x.0 == "effort-limits:root/g/s1").unwrap();
            assert_eq!(eff.1, Status::Fails, "{e} {load}, {want} against {limit}: {eff:?}");
        }
    }
}

#[test]
fn a_carrier_driving_two_planetary_trains_multiplies() {
    let chain = [('r', 'k', 's'), ('r', 's', 'k')];
    for e in [0.98f64, 0.85, 0.6, 0.3] {
        for (tail, load) in [(None, -1000.0), (None, 1000.0), (Some(0.95), 1000.0), (Some(0.95), -1000.0)] {
            let src = |limit: &str| planetary_chain(&chain, e, tail, limit, load);
            let want = src("").1;
            if tail.is_none() && load < 0.0 {
                near(want, 1000.0 * (1.0 + 3.0 / (e * e)) / (1.0 + 3.0 * e * e), 1e-9 * want, "Willis's, stage by stage");
            }
            let m = model(&src("-1e7N*mm 1e7N*mm").0).at(0.25);
            near(m.effort[0], want, 1e-9 * (1000.0 + want.abs()), &format!("{e} {tail:?} {load}: the first carrier's effort"));
            assert_eq!(m.loss_bound[0], 0.0, "{e} {tail:?} {load}");
        }
    }
    for (e, tail, load, limit, holds) in [
        (0.6, None, -1000.0, "4902N*mm 1e7N*mm", Status::Fails),
        (0.3, None, -1000.0, "43020N*mm 1e7N*mm", Status::Fails),
        (0.3, Some(0.95), 1000.0, "21879N*mm 1e7N*mm", Status::Fails),
        (0.6, None, -1000.0, "4400N*mm 4600N*mm", Status::Holds),
    ] {
        let c = claims_at_moment(&planetary_chain(&chain, e, tail, limit, load).0, 0.25);
        let eff = c.iter().find(|x| x.0 == "effort-limits:root/g/k1").unwrap();
        assert_eq!(eff.1, holds, "{e} {tail:?} {load} against {limit}: {eff:?}");
    }
    frictions_do_their_loss(&planetary_chain(&chain, 0.6, Some(0.95), "-1e7N*mm 1e7N*mm", 1000.0).0, 0.25);
}

#[test]
fn every_planetary_chain_multiplies_as_willis_s() {
    let ways = [('r', 's', 'k'), ('r', 'k', 's'), ('s', 'r', 'k'), ('s', 'k', 'r'), ('k', 's', 'r'), ('k', 'r', 's')];
    let mut chains: Vec<Vec<(char, char, char)>> = ways.iter().map(|w| vec![*w]).collect();
    chains.extend(ways.iter().flat_map(|a| ways.iter().map(move |b| vec![*a, *b])));
    chains.extend((0..6).map(|i| vec![ways[i], ways[(i + 1) % 6], ways[(i + 3) % 6]]));
    for chain in &chains {
        for tail in [None, Some(0.95)] {
            for e in [0.98, 0.3] {
                for load in [-1000.0, 1000.0] {
                    let (src, want) = planetary_chain(chain, e, tail, "-1e9N*mm 1e9N*mm", load);
                    let m = model(&src).at(0.25);
                    near(m.effort[0], want, 1e-9 * (1000.0 + want.abs()), &format!("{chain:?} {tail:?} {e} {load}"));
                    assert_eq!(m.loss_bound[0], 0.0, "{chain:?} {tail:?} {e} {load}");
                }
            }
        }
    }
}

/// Willis's method by hand for one carrier: each mesh passes E of what its giving body gives.
fn willis(w: &[f64], coax: &[bool], meshes: &[(usize, usize, f64)], given: &[Option<f64>], carrier: f64) -> Vec<f64> {
    let nm = meshes.len();
    let mut found = Vec::new();
    for way in 0..1u32 << nm {
        let c: Vec<f64> = meshes.iter().enumerate().map(|(m, &(x, y, e))| if way >> m & 1 == 1 { -e * w[x] / w[y] } else { -w[x] / (e * w[y]) }).collect();
        let on = |b: usize| -> Vec<f64> {
            (0..nm)
                .map(|m| {
                    if meshes[m].0 == b {
                        1.0
                    } else if meshes[m].1 == b {
                        c[m]
                    } else {
                        0.0
                    }
                })
                .collect()
        };
        let mut rows: Vec<Vec<f64>> = Vec::new();
        let mut rhs = Vec::new();
        for (b, t) in given.iter().enumerate() {
            if let Some(t) = t {
                rows.push(on(b).iter().map(|v| -v).collect());
                rhs.push(*t);
            }
        }
        rows.push((0..nm).map(|m| (0..w.len()).filter(|&b| coax[b]).map(|b| on(b)[m]).sum()).collect());
        rhs.push(carrier);
        let Some(lu) = crate::simulate::linalg::Lu::of(rows) else { continue };
        let tau = lu.solve(&rhs);
        let passes = (0..nm).all(|m| if way >> m & 1 == 1 { tau[m] * w[meshes[m].0] <= 0.0 } else { c[m] * tau[m] * w[meshes[m].1] <= 0.0 });
        if passes {
            found.push((0..w.len()).map(|b| -on(b).iter().zip(&tau).map(|(p, q)| p * q).sum::<f64>()).collect::<Vec<f64>>());
        }
    }
    assert_eq!(found.len(), 1, "one way power passes: {found:?}");
    found.remove(0)
}

#[test]
fn a_wolfrom_train_and_a_stepped_planet_multiply_as_willis_s() {
    let src = |wolfrom: bool, e: f64, load: f64| {
        let (held, output, on) = if wolfrom { ("(instance r1 ring60 (at)) (relate p/a r1 (gear-mesh 20 -60 2 20 0 {e}))", "(turn z (* (/ 1 58) a))", "r2") } else { ("", "", "k") };
        let carrier = if wolfrom { "(* 0.25 a)" } else { "(* (/ 18 76) a)" };
        format!(
            r#"(import "std") (gravity 0 0 0) (t-span 0 1s)
            (fn gear (z) (subtract (extrude-z (involute-gear-2d z 2 20 0) -5 5) (cylinder-z 4 20)))
            (body sun (shape (gear 20)) (attr density 1e-7g/mm3))
            (body big (shape (gear 20)) (attr density 1e-7g/mm3))
            (body small (shape (gear 18)) (attr density 1e-7g/mm3))
            (body ring60 (shape (max (extrude-z (involute-gear-2d -60 2 20 0) -5 5) (cylinder-z 70 10))) (attr density 1e-7g/mm3))
            (body ring58 (shape (max (extrude-z (involute-gear-2d -58 2 20 0) -5 5) (cylinder-z 70 10))) (attr density 1e-7g/mm3))
            (body arm (shape (move (box 60 8 4) 20 0 -10)) (attr density 1e-7g/mm3))
            (assembly stepped (instance a big) (instance b small (at (move 0 0 12))))
            (assembly (pg (a 0))
              (instance s sun (at) (turn z a) (effort-limits -1e9N*mm 1e9N*mm))
              (instance k arm (at) (turn z {carrier}))
              (instance p stepped (at (move 40 0 0) (frame-of k)) (turn z (mesh-turn 20 20 0 (- a {carrier}))))
              (instance r2 ring58 (at (move 0 0 12)) {output})
              (relate s p/a (gear-mesh 20 20 2 20 0 {e}))
              (relate p/b r2 (gear-mesh 18 -58 2 20 0 {e}))
              {held})
            (assembly root (instance g (pg (* 360 (/ t 1s)))))
            (load drag root/g/{on} (torque 0 0 {load}N*mm))"#,
            held = held.replace("{e}", &e.to_string())
        )
    };
    for wolfrom in [true, false] {
        for e in [0.98, 0.95, 0.85, 0.6] {
            for load in [-1000.0, 1000.0] {
                let want = if wolfrom {
                    willis(&[1.0, -1.0, -1.0 / 3.0, -18.0 / 58.0], &[true, false, true, true], &[(0, 1, e), (1, 2, e), (1, 3, e)], &[None, Some(0.0), None, Some(load)], 0.0)[0]
                } else {
                    willis(&[1.0, -1.0, -18.0 / 58.0], &[true, false, true], &[(0, 1, e), (1, 2, e)], &[None, Some(0.0), None], load)[0]
                };
                let m = model(&src(wolfrom, e, load)).at(0.25);
                near(m.effort[0], want, 1e-9 * (1000.0 + want.abs()), &format!("{wolfrom} {e} {load}: the sun's effort"));
                assert_eq!(m.loss_bound[0], 0.0, "{wolfrom} {e} {load}");
            }
        }
    }
}

fn loaded_planet(sun_e: &str, ring_e: &str, planet: f64, carrier: f64) -> String {
    format!(
        r#"(import "std") (gravity 0 0 0) (t-span 0 1s)
        (fn gear (z) (subtract (extrude-z (involute-gear-2d z 2 20 0) -5 5) (cylinder-z 4 20)))
        (body sun (shape (gear 20)) (attr density 1e-7g/mm3))
        (body planet (shape (gear 20)) (attr density 1e-7g/mm3))
        (body ring (shape (max (extrude-z (involute-gear-2d -60 2 20 0) -5 5) (cylinder-z 70 10))) (attr density 1e-7g/mm3))
        (body arm (shape (move (box 60 8 4) 20 0 -10)) (attr density 1e-7g/mm3))
        (assembly (pg (a 0))
          (instance s sun (at) (turn z a) (effort-limits -5000N*mm 5000N*mm))
          (instance r ring (at))
          (instance k arm (at) (turn z (/ a 4)))
          (instance p planet (at (move 40 0 0) (frame-of k)) (turn z (mesh-turn 20 20 0 (* 0.75 a))))
          (relate s p (gear-mesh 20 20 2 20 0 {sun_e}))
          (relate p r (gear-mesh 20 -60 2 20 0 {ring_e})))
        (assembly root (instance g (pg (* 360 (/ t 1s)))))
        (load spin root/g/p (torque 0 0 {planet}N*mm))
        (load drag root/g/k (torque 0 0 {carrier}N*mm))"#
    )
}

fn effort_at(src: &str, t: f64) -> (Status, String, f64) {
    let c = claims_at_moment(src, t);
    let e = c.into_iter().find(|x| x.0.starts_with("effort-limits")).expect("an effort claim");
    (e.1, e.2, e.3)
}

#[test]
fn a_rated_meshs_friction_loading_an_unrated_mesh_leaves_its_effort_unknown() {
    let src = loaded_planet("0.5", "", 1000.0, -2000.0);
    let m = model(&src);
    let ring = m.coupling_index("root/g/p", "root/g/r").expect("the ring's mesh");
    let lines = m.couplings()[ring].1.clone();
    let lossless = model(&loaded_planet("", "", 1000.0, -2000.0)).at(0.25);
    assert!(lossless.tensions[lines.clone()].iter().all(|t| *t == 0.0), "the ring's teeth unloaded, lossless: {:?}", lossless.tensions);
    let at = m.at(0.25);
    assert!(at.tensions[lines].iter().any(|t| *t > 10.0), "the sun's friction loads the ring's teeth: {:?}", at.tensions);
    assert!(m.unknown_losses(0, &at).contains(&"root/g/p~root/g/r (gear-mesh)"), "{:?}", m.unknown_losses(0, &at));
    let (status, why, _) = effort_at(&src, 0.25);
    assert!(status == Status::Unknown && why.contains("root/g/p~root/g/r (gear-mesh)") && why.contains("gives no efficiency"), "{status:?}: {why}");
    let (status, why, _) = effort_at(&loaded_planet("0.5", "0.5", 1000.0, -2000.0), 0.25);
    assert_ne!(status, Status::Unknown, "{why}");
}

fn belt_then_mesh(gear_e: &str, belt_e: &str, out: f64, trim: f64) -> String {
    format!(
        r#"(import "std") (gravity 0 0 0) (t-span 0 1s)
        (fn gear (z) (subtract (extrude-z (involute-gear-2d z 2 20 0) -5 5) (cylinder-z 4 20)))
        (body rotor (shape (cylinder-z 4 30)) (attr density 1e-7g/mm3))
        (body disc (shape (cylinder-z 20 6)) (attr density 1e-7g/mm3))
        (body pinion (shape (gear 20)) (attr density 1e-7g/mm3))
        (assembly motor (instance rotor rotor) (instance pulley disc (at (move 0 0 40))))
        (assembly mid (instance p disc (at (move 0 0 40))) (instance g pinion (at (move 0 0 20))))
        (assembly (train (a 0))
          (instance d motor (at) (turn z a) (effort-limits -600N*mm 600N*mm))
          (instance i mid (at (move 100 0 0)) (turn z a))
          (instance o pinion (at (move 140 0 20)) (turn z (mesh-turn 20 20 0 a)))
          (relate d/pulley i/p (belt-drive 20 20 100N {belt_e}))
          (relate i/g o (gear-mesh 20 20 2 20 0 {gear_e})))
        (assembly root (instance tr (train (* 360 (/ t 1s)))))
        (load drag root/tr/o (torque 0 0 {out}N*mm))
        (load trim root/tr/i (torque 0 0 {trim}N*mm))"#
    )
}

#[test]
fn a_meshs_friction_through_an_unrated_belt_upstream_leaves_its_effort_unknown() {
    let src = belt_then_mesh("0.5", "", 500.0, 500.0);
    let m = model(&src);
    let belt = m.coupling_index("root/tr/d/pulley", "root/tr/i/p").expect("the belt");
    let at = m.at(0.25);
    let lines = m.couplings()[belt].1.clone();
    near((at.tensions[lines.start] - at.tensions[lines.start + 1]).abs() * 20.0, 500.0, 1e-6, "the belt's moment with the mesh's friction");
    let (status, why, _) = effort_at(&src, 0.25);
    assert!(status == Status::Unknown && why.contains("root/tr/d/pulley~root/tr/i/p (belt-drive)") && why.contains("gives no efficiency"), "{status:?}: {why}");
    let (status, why, value) = effort_at(&belt_then_mesh("0.5", "0.5", 500.0, 500.0), 0.25);
    assert!(status == Status::Fails && (value + 400.0).abs() < 1e-6, "{status:?} {value}: {why}");
}

const HOIST: &str = r#"(import "std") (gravity 0 -9.81m/s2 0) (t-span 0 1s)
        (body rotor (shape (cylinder-z 4 30)) (attr density 7.85g/cm3))
        (body disc (shape (cylinder-z 20 6)) (attr density 2.7g/cm3))
        (body drum (shape (cylinder-z 10 6)) (attr density 2.7g/cm3))
        (body cart (shape (subtract (box 20 20 6) (move (cylinder-z 3 10) 4 0 0))) (attr density 7.85g/cm3))
        (assembly motor (instance rotor rotor) (instance pulley disc (at (move 0 0 40))))
        (assembly shaft (instance pulley disc (at (move 0 0 40))) (instance drum drum))
        (assembly (hoist (a 0))
          (instance m motor (at) (turn z a) (effort-limits -1000N*mm 1000N*mm))
          (instance s shaft (at (move 100 0 0)) (turn z a))
          (instance up cart (at (move 110 -100 0)) (slide y (* 10 (/ (* a pi) 180))))
          (instance down cart (at (move 90 -100 0)) (slide y (* -10 (/ (* a pi) 180))))
          (relate m/pulley s/pulley (belt-drive 20 20 100N))
          (relate s/drum up (cord 10 1))
          (relate s/drum down (cord -10 1)))
        (assembly root (instance h (hoist (* 36 (/ t 1s)))))"#;

#[test]
fn an_unrated_belt_its_measures_may_load_leaves_its_effort_unknown() {
    let src = HOIST;
    let m = model(src);
    let at = m.at(0.25);
    let belt = m.coupling_index("root/h/m/pulley", "root/h/s/pulley").expect("the belt");
    let lines = m.couplings()[belt].1.clone();
    assert_eq!(at.tensions[lines.start], at.tensions[lines.start + 1], "the spans read alike: {:?}", at.tensions);
    assert!(at.mass_t[lines].iter().all(|t| *t > 1e-4), "the carts' measures move them: {:?}", at.mass_t);
    let (status, why, _) = effort_at(src, 0.25);
    assert!(status == Status::Unknown && why.contains("gives no efficiency"), "{status:?}: {why}");
    let (status, why, _) = effort_at(&src.replace("(belt-drive 20 20 100N)", "(belt-drive 20 20 100N 0.9)"), 0.25);
    assert_eq!(status, Status::Holds, "{why}");
}

#[test]
fn an_unrated_belt_is_not_idle_by_its_rounding() {
    let src = r#"(import "std") (gravity 0 0 0) (t-span 0 1s)
        (body rotor (shape (cylinder-z 4 30)) (attr density 7.85g/cm3))
        (body disc (shape (cylinder-z 20 6)) (attr density 2.7g/cm3))
        (assembly motor (instance rotor rotor) (instance pulley disc (at (move 0 0 40))))
        (assembly (drive (a 0))
          (instance m motor (at) (turn z a) (effort-limits -1000N*mm 1000N*mm))
          (instance s disc (at (move 100 0 40)) (turn z a))
          (relate m/pulley s (belt-drive 20 20 100N)))
        (assembly root (instance d (drive (* 360 (/ t 1s)))))"#;
    let m = model(src);
    for t in [0.0, 0.0032258, 0.01, 0.25, 0.5] {
        let at = m.at(t);
        assert!(!at.lossless.is_empty(), "{t}: read idle at {:?}", at.tensions);
        let (status, why, _) = effort_at(src, t);
        assert!(status == Status::Unknown && why.contains("gives no efficiency"), "{t}: {status:?}: {why}");
        let (status, why, _) = effort_at(&src.replace("100N)))", "100N 0.9)))"), t);
        assert_eq!(status, Status::Holds, "{t}: {why}");
    }
}

fn rack_train(m_e: &str, o_e: &str, loads: &[f64]) -> String {
    let loads: String = loads.iter().enumerate().map(|(i, x)| format!("(load l{i} root/tr/o (torque 0 0 {x}N*mm))\n")).collect();
    format!(
        r#"(import "std") (gravity 0 0 0) (t-span 0 1s)
        (body pinion (shape (subtract (extrude-z (involute-gear-2d 20 1 20 0) -4 4) (cylinder-z 2 20))) (attr density 7.85g/cm3))
        (body rack (shape (max (extrude-z (involute-rack-2d 1 20 0) -4 4) (slab-x -100 100) (- -4 y))) (attr density 7.85g/cm3))
        (assembly (train (a 0))
          (instance m pinion (at (move 0 10 0)) (turn z a) (effort-limits -1000N*mm 1000N*mm))
          (instance r rack (at) (slide x (* (/ (* pi 20) 360) a)))
          (instance o pinion (at (move 40 10 0)) (turn z a))
          (relate m r (rack-mesh 20 1 20 0 {m_e}))
          (relate o r (rack-mesh 20 1 20 0 {o_e})))
        (assembly root (instance tr (train (* 90 (/ t 1s)))))
        {loads}
        (require tooth (value (max (nth (tension root/tr/m root/tr/r) 0) (nth (tension root/tr/m root/tr/r) 1)) > -1e9N))
        (def rm (reaction root/tr/m))
        (require rx (value (nth rm 0) > -1e9N))"#
    )
}

#[test]
fn an_unrated_mesh_reached_through_another_stage_by_a_rounding_is_not_idle() {
    for loads in [&[1e18, 50.0, -1e18][..], &[100.0, -100.0]] {
        let src = rack_train("", "0.5", loads);
        let m = model(&src);
        let at = m.at(0.25);
        assert!(!at.lossless.is_empty(), "{loads:?}: read idle at {:?}", at.tensions);
        let ours = |src: &str| claims_at_moment(src, 0.25).into_iter().filter(|c| c.0.starts_with("effort-limits") || c.0 == "tooth" || c.0 == "rx").collect::<Vec<_>>();
        let c = ours(&src);
        assert_eq!(c.len(), 3, "{c:?}");
        for c in c {
            assert!(c.1 == Status::Unknown && c.2.contains("gives no efficiency"), "{loads:?}: {c:?}");
        }
        for c in ours(&rack_train("0.5", "0.5", loads)) {
            assert!(!c.2.contains("efficiency"), "{loads:?}: {c:?}");
        }
    }
}

#[test]
fn an_unrated_mesh_an_unseparated_body_may_load_is_not_idle() {
    let src = |e: &str| {
        format!(
            r#"(import "std") (gravity 0 0 0) (t-span 0 1s)
            (body pinion (shape (subtract (extrude-z (involute-gear-2d 20 1 20 0) -4 4) (cylinder-z 2 20))) (attr density 7.85g/cm3))
            (body rack (shape (max (extrude-z (involute-rack-2d 1 20 0) -4 4) (slab-x -100 100) (- -4 y))) (attr density 7.85g/cm3))
            (body arm (shape (move (box 60 8 4) 20 0 -10)) (attr density 1g/cm3))
            (assembly (train (a 0))
              (instance m pinion (at (move 0 10 0)) (turn z a) (effort-limits -1000N*mm 1000N*mm))
              (instance r rack (at) (slide x (* (/ (* pi 20) 360) a)))
              (instance free arm (at (move 0 100 0) (rot-z a)))
              (relate m r (rack-mesh 20 1 20 0 {e})))
            (assembly root (instance tr (train (* 90 (/ t 1s)))))
            (load drag root/tr/free (torque 0 0 -500N*mm))"#
        )
    };
    let (status, why, _) = effort_at(&src("0.5"), 0.25);
    assert_eq!(status, Status::Unknown, "rated: {why}");
    let (status, why, _) = effort_at(&src(""), 0.25);
    assert!(status == Status::Unknown && why.contains("gives no efficiency"), "unrated: {status:?}: {why}");
}

#[test]
fn an_unseparated_load_between_two_large_ones_still_loads_its_mesh() {
    let src = |e: &str| {
        format!(
            r#"(import "std") (gravity 0 0 0) (t-span 0 1s)
            (body pinion (shape (subtract (extrude-z (involute-gear-2d 20 1 20 0) -4 4) (cylinder-z 2 20))) (attr density 7.85g/cm3))
            (body rack (shape (max (extrude-z (involute-rack-2d 1 20 0) -4 4) (slab-x -100 100) (- -4 y))) (attr density 7.85g/cm3))
            (body arm (shape (move (box 60 8 4) 20 0 -10)) (attr density 0g/cm3))
            (assembly (train (a 0))
              (instance m pinion (at (move 0 10 0)) (turn z a) (effort-limits -1e15N*mm 1e15N*mm))
              (instance r rack (at) (slide x (* (/ (* pi 20) 360) a)))
              (instance free arm (at (move 0 100 0) (rot-z a)))
              (relate m r (rack-mesh 20 1 20 0 {e})))
            (assembly root (instance tr (train (* 90 (/ t 1s)))))
            (load l0 root/tr/m (torque 0 0 1e20N*mm))
            (load drag root/tr/free (torque 0 0 -500N*mm))
            (load l2 root/tr/m (torque 0 0 -1e20N*mm))
            (require tooth (value (max (nth (tension root/tr/m root/tr/r) 0) (nth (tension root/tr/m root/tr/r) 1)) > -1e9N))"#
        )
    };
    let unrated = src("");
    let at = model(&unrated).at(0.25);
    assert!(!at.lossless.is_empty(), "read idle at {:?}", at.tensions);
    let ours = claims_at_moment(&unrated, 0.25).into_iter().filter(|c| c.0.starts_with("effort-limits") || c.0 == "tooth").collect::<Vec<_>>();
    assert_eq!(ours.len(), 2, "{ours:?}");
    for c in ours {
        assert!(c.1 == Status::Unknown && c.2.contains("gives no efficiency"), "{c:?}");
    }
    let at = model(&src("0.5")).at(0.25);
    assert!(at.loss_bound.iter().all(|b| *b > 0.0), "{:?}", at.loss_bound);
}

#[test]
fn an_unseparated_load_cancelling_to_its_rounding_still_loads_its_mesh() {
    let src = r#"(import "std") (gravity 0 0 0) (t-span 0 1s)
        (body pinion (shape (subtract (extrude-z (involute-gear-2d 20 1 20 0) -4 4) (cylinder-z 2 20))) (attr density 7.85g/cm3))
        (body rack (shape (max (extrude-z (involute-rack-2d 1 20 0) -4 4) (slab-x -100 100) (- -4 y))) (attr density 7.85g/cm3))
        (body arm (shape (move (box 60 8 4) 20 0 -10)) (attr density 0g/cm3))
        (assembly (train (a 0))
          (instance m pinion (at (move 0 10 0)) (turn z a) (effort-limits -1e15N*mm 1e15N*mm))
          (instance r rack (at) (slide x (* (/ (* pi 20) 360) a)))
          (instance free arm (at (move 0 100 0) (rot-z a)))
          (relate m r (rack-mesh 20 1 20 0)))
        (assembly root (instance tr (train (* 90 (/ t 1s)))))
        (load c root/tr/free (force 0 10N 0) (torque 0 0 -200N*mm) (at (move 20 100 0)))"#;
    let m = model(src);
    for t in [0.0, 0.25] {
        let at = m.at(t);
        assert!(!at.lossless.is_empty(), "{t}: read idle, apart {:?}", at.apart);
    }
}

#[test]
fn a_belt_between_wheels_carried_on_two_turning_arms_passes_their_power() {
    let src = |e: &str| {
        format!(
            r#"(import "std") (gravity 0 0 0) (t-span 0 1s)
            (body arm (shape (move (box 60 8 4) 20 0 -10)) (attr density 1g/cm3))
            (body disc (shape (cylinder-z 10 6)) (attr density 2.7g/cm3))
            (assembly (pair (a 0))
              (instance c1 arm (at) (turn z a) (effort-limits -5000N*mm 5000N*mm))
              (instance c2 arm (at (move 100 0 0)) (turn z a))
              (instance w1 disc (at (move 40 0 0) (frame-of c1)) (turn z (* 0 a)))
              (instance w2 disc (at (move 40 0 0) (frame-of c2)) (turn z (* 0 a)))
              (relate w1 w2 (belt-drive 10 10 100N {e})))
            (assembly root (instance p (pair (* 90 (/ t 1s)))))
            (load drag root/p/c2 (torque 0 0 -1000N*mm))"#
        )
    };
    for (e, says) in [("", "gives no efficiency"), ("0.5", "no one carrier's frame")] {
        let s = src(e);
        let m = model(&s);
        let at = m.at(0.25);
        assert_eq!(at.lossless, [0], "{e}: {:?}", at.tensions);
        let (status, why, _) = effort_at(&s, 0.25);
        assert!(status == Status::Unknown && why.contains(says), "{e}: {status:?}: {why}");
    }
}

#[test]
fn an_effort_within_its_loads_rounding_of_a_limit_is_undecided() {
    let limits = |loads: &[f64], l: &str| rack_train("0.5", "0.5", loads).replace("(effort-limits -1000N*mm 1000N*mm)", l);
    let claim = |src: &str| claims_at_moment(src, 0.25).into_iter().find(|c| c.0 == "effort-limits:root/tr/m").expect("the motor's claim");
    for l in ["(effort-limits -10N*mm 10N*mm)", "(effort-limits 0N*mm 0N*mm)"] {
        let src = limits(&[1e18, 50.0, -1e18], l);
        let c = claim(&src);
        assert!(c.1 == Status::Unknown && c.2.contains("only within rounding"), "{l}: {c:?}");
        let m = model(&src);
        assert_eq!(m.effort_within(0, &m.read(0.25), 0.0), None, "{l}");
        assert!(m.point_effort(0, 0.25, 0.0).is_err(), "{l}");
        assert_eq!(claim(&limits(&[50.0], l)).1, Status::Fails, "{l}");
    }
    assert_eq!(claim(&limits(&[1e18, 50.0, -1e18], "(effort-limits -1e11N*mm 1e11N*mm)")).1, Status::Holds);
}

#[test]
fn a_balances_rounding_reaches_the_effort_through_the_loss_it_moves() {
    let src = |pair: bool, l: &str| {
        let pair = if pair { "(load a root/tr/o (force 0 1e18N 0)) (load b root/tr/o (force 0 -1e18N 0))" } else { "" };
        format!("{} {pair}", rack_train("0.5", "0.5", &[50.0]).replace("(effort-limits -1000N*mm 1000N*mm)", l))
    };
    let claim = |src: &str| claims_at_moment(src, 0.25).into_iter().find(|c| c.0 == "effort-limits:root/tr/m").expect("the motor's claim");
    let m = model(&src(true, "(effort-limits -60N*mm -20N*mm)"));
    let at = m.at(0.25);
    assert!(
        at.tension_noise.iter().any(|n| *n > 1e9) && m.effort_band(0, &at) > 1e9 && at.rounding(0) < 1e-3,
        "{:?} {} {}",
        at.tension_noise,
        m.effort_band(0, &at),
        at.rounding(0)
    );
    for (l, alone) in [("(effort-limits -60N*mm -20N*mm)", Status::Fails), ("(effort-limits -20N*mm 60N*mm)", Status::Holds)] {
        let c = claim(&src(true, l));
        assert!(c.1 == Status::Unknown && c.2.contains("rounding"), "{l}: {c:?}");
        assert_eq!(claim(&src(false, l)).1, alone, "{l}");
    }
}

#[test]
fn an_rms_effort_carries_its_loads_rounding() {
    let src = |loads: &[f64]| format!("{} (require quiet (value (effort-rms root/tr/m) < 1N*mm))", rack_train("0.5", "0.5", loads));
    let (rms, band) = model(&src(&[1e18, 50.0, -1e18])).rms(0, (0.0, 1.0)).unwrap();
    assert!(rms < 1.0 && band > 1e9, "{rms} {band}");
    let quiet = |src: &str| every_claim_at(src, &[]).into_iter().find(|c| c.0 == "quiet").expect("the claim").1;
    assert_eq!(quiet(&src(&[1e18, 50.0, -1e18])), Status::Unknown);
    assert_eq!(quiet(&src(&[50.0])), Status::Fails);
}

#[test]
fn a_balances_rounding_stays_out_of_a_simulations_balance() {
    let src = |pair: bool| {
        let pair = if pair { "(load a root/tr/o (force 0 1e12N 0)) (load b root/tr/o (force 0 -1e12N 0))" } else { "" };
        format!("{} {pair} (command root/tr/m 0)", rack_train("0.5", "0.5", &[-50.0]).replace("(instance tr (train (* 90 (/ t 1s))))", "(instance tr (train (simulate 0 90)))"))
    };
    let (alone, paired) = (model(&src(false)), model(&src(true)));
    for t in [0.1, 0.25, 0.5] {
        let (a, p) = (alone.at(t), paired.at(t));
        assert!(p.unsolved.is_none() && a.unsolved.is_none(), "{t}: {:?} {:?}", a.unsolved, p.unsolved);
        assert!(p.rounding(0) < 1e-6 && p.f[0].abs() <= 16.0 * p.rounding(0), "{t}: {} against {}", p.f[0], p.rounding(0));
        for i in 0..2 {
            near(p.q[0][i], a.q[0][i], 1e-4 * a.q[0][i].abs(), &format!("{t}: the coordinate's {i}"));
        }
    }
}

#[test]
fn a_balances_rounding_reaching_a_one_way_line_past_0_is_a_push() {
    let src = |loads: &[f64]| {
        let loads: String = loads.iter().enumerate().map(|(i, x)| format!("(load l{i} root/h/b (force 0 {x}N 0))\n")).collect();
        format!(
            r#"(import "std") (gravity 0 0 0) (t-span 0 1s)
(body drum (shape (cylinder-z 10 10)) (attr density 7.85g/cm3))
(body block (shape (box 20 20 20)) (attr density 7.85g/cm3))
(assembly (hoist (a 0))
  (instance d drum (at) (turn z a) (effort-limits -1e12N*mm 1e12N*mm))
  (instance b block (at (move 10 -50 0)) (slide y (* 10 (/ (* a pi) 180))))
  (relate d b (belt-span (vec (vec 10 0 0) (vec 10 -50 0)) 0N 0.9)))
(assembly root (instance h (hoist (* 30 (/ t 1s)))))
{loads}"#
        )
    };
    let claim = |src: &str| claims_at_moment(src, 0.5).into_iter().find(|c| c.0 == "effort-limits:root/h/d").expect("the drum's claim");
    let pushes = claim(&src(&[49.0]));
    assert!(pushes.1 == Status::Unknown && pushes.2.contains("to push"), "{pushes:?}");
    let c = claim(&src(&[-1e18, 50.0, 1e18, -1.0]));
    assert!(c.1 == Status::Unknown && c.2.contains("one-way line"), "{c:?}");
    assert_eq!(claim(&src(&[-49.0])).1, Status::Holds);
}

#[test]
fn a_line_that_may_push_leaves_another_trains_drives_alone() {
    let src = r#"(import "std") (gravity 0 0 0) (t-span 0 1s)
(body drum (shape (cylinder-z 10 10)) (attr density 7.85g/cm3))
(body block (shape (box 20 20 20)) (attr density 7.85g/cm3))
(assembly (hoist (a 0))
  (instance d drum (at) (turn z a) (effort-limits -1e12N*mm 1e12N*mm))
  (instance b block (at (move 10 -50 0)) (slide y (* 10 (/ (* a pi) 180))))
  (relate d b (belt-span (vec (vec 10 0 0) (vec 10 -50 0)) 0N 0.9)))
(assembly root (instance h (hoist (* 30 (/ t 1s)))) (instance g (hoist (* 30 (/ t 1s)))))
(load l0 root/h/b (force 0 -1e18N 0)) (load l1 root/h/b (force 0 50N 0))
(load l2 root/h/b (force 0 1e18N 0)) (load l3 root/h/b (force 0 -1N 0))
(load pull root/g/b (force 0 -49N 0))"#;
    let c = claims_at_moment(src, 0.5);
    let claim = |path: &str| c.iter().find(|c| c.0 == format!("effort-limits:{path}")).expect("its claim");
    let (h, g) = (claim("root/h/d"), claim("root/g/d"));
    assert!(h.1 == Status::Unknown && h.2.contains("one-way line"), "{h:?}");
    assert!(g.1 == Status::Holds && (g.3 - (1e12 - 544.444444)).abs() < 1e-2, "{g:?}");
    let m = model(src);
    let at = m.at(0.5);
    let a = m.actuators.iter().position(|x| x.path.ends_with("g/d")).expect("the second drum");
    let band = m.effort_band(a, &at);
    assert!((at.effort[a].abs() - 544.444444).abs() < 1e-5, "{}", at.effort[a]);
    assert!(band.is_finite() && band < 1e-3, "{band}");
    let pushes = m.actuators.iter().position(|x| x.path.ends_with("h/d")).expect("the first drum");
    assert!(m.effort_band(pushes, &at).is_infinite());
}

#[test]
fn an_unbounded_rounding_along_one_coordinate_leaves_another_drives_alone() {
    let src = r#"(import "std") (gravity 0 0 0)
        (body block (shape (box 100 100 100)) (attr mass 1kg))
        (assembly (pair (x 0) (a 0))
          (instance s block (at) (slide x x) (effort-limits -100N 100N))
          (instance w block (at (move 100 0 0)) (turn z a) (effort-limits -100N*mm 100N*mm)))
        (assembly root (instance p (pair 0 0)))
        (load big root/p/s (force 1e308N 0 0)) (load back root/p/s (force -1e308N 0 0))
        (load turn root/p/w (torque 0 0 50N*mm))"#;
    let m = model(src);
    let at = m.at(0.0);
    assert!(at.unpowered.iter().all(Option::is_none), "{:?}", at.unpowered);
    assert_eq!(m.effort_band(0, &at), f64::INFINITY);
    let w = m.point_effort(1, 0.0, 0.0).expect("the turn's effort decided");
    assert!(w.holds && w.effort == -50.0 && w.band < 1e-6, "{w:?}");
}

#[test]
fn a_reaction_carries_what_a_balances_rounding_moves_the_frictions_by() {
    let src = |pair: bool, rx: &str, tooth: &str| {
        let pair = if pair { "(load a root/tr/o (force 0 1e18N 0)) (load b root/tr/o (force 0 -1e18N 0))" } else { "" };
        let rated = rack_train("0.5", "0.5", &[50.0])
            .replace("(value (nth rm 0) > -1e9N)", &format!("(value (nth rm 0) {rx})"))
            .replace("(nth (tension root/tr/m root/tr/r) 1)) > -1e9N)", &format!("(nth (tension root/tr/m root/tr/r) 1)) {tooth})"));
        format!("{rated} {pair}")
    };
    let of = |src: &str| claims_at_moment(src, 0.25).into_iter().filter(|c| c.0 == "rx" || c.0 == "tooth").map(|c| (c.0, c.1)).collect::<Vec<_>>();
    let alone = |rx: &str, tooth: &str| of(&src(false, rx, tooth));
    assert_eq!(alone("> -2N", "< 1N"), [("tooth".to_string(), Status::Fails), ("rx".to_string(), Status::Fails)]);
    assert_eq!(alone("> -3N", "< 2N"), [("tooth".to_string(), Status::Holds), ("rx".to_string(), Status::Holds)]);
    for c in claims_at_moment(&src(true, "> -2N", "< 1N"), 0.25).into_iter().filter(|c| c.0 == "rx" || c.0 == "tooth") {
        assert!(c.1 == Status::Unknown && c.2.contains("band either way"), "{c:?}");
    }
}

#[test]
fn a_held_pose_with_carried_belts_keeps_its_coordinates_and_tensions() {
    let corexy = |args: &str| {
        format!(
            r#"(import "std")
            (import "../tests/fixtures/dynamics/corexy.ink" as c)
            (gravity 0 0 -9.81m/s2)
            (assembly root (instance xy (c.corexy {args})))
            (def ra (reaction root/xy/motorA/rotor))
            (def rb (reaction root/xy/motorB/rotor))
            (def pull (* (sqrt 2) 15lbf))
            (require motor-A-shaft (value (abs (- (len2 (nth ra 0) (nth ra 1)) pull)) < 1e-4N))
            (require motor-B-shaft (value (abs (- (len2 (nth rb 0) (nth rb 1)) pull)) < 1e-4N))
            (require span-tension (value (abs (- (nth (tension root/xy/outA root/xy/pulleyA) 0) 15lbf)) < 1e-4N))"#
        )
    };
    let held_src = corexy("40 -30");
    let m = model(&held_src);
    assert_eq!(m.coords.len(), 2, "x and y recognized as coordinates: {:?}", m.coords.iter().map(|c| &c.name).collect::<Vec<_>>());
    assert!(m.coords.iter().all(|c| !c.moves()), "held pose does not move");
    assert!(m.actuators.iter().all(|a| a.leaves_out.is_empty()), "no belt left out: {:?}", m.actuators.iter().map(|a| &a.leaves_out).collect::<Vec<_>>());
    for c in claims_at_moment(&held_src, 0.0) {
        assert_eq!(c.1, Status::Holds, "held CoreXY claim failed: {c:?}");
    }
    let steady_src = corexy("(+ 40 (* 10 (/ t 1s))) (+ -30 (* 5 (/ t 1s)))");
    let (mut h, s) = (model(&held_src), model(&steady_src));
    let (ha, sa) = (h.at(0.0), s.at(0.0));
    assert_eq!(ha.tensions.len(), sa.tensions.len());
    for (a, b) in ha.tensions.iter().zip(&sa.tensions) {
        near(*a, *b, 1e-6, "held vs steady belt tension");
    }
    assert!(h.carried.iter().any(|(l, mass)| l.ends_with("beltA") && *mass > 0.0), "beltA carried: {:?}", h.carried);
    assert!(h.carried.iter().any(|(l, mass)| l.ends_with("beltB") && *mass > 0.0), "beltB carried: {:?}", h.carried);
    let gm_both = ha.gm.clone();
    near(gm_both[0][0], sa.gm[0][0], 1e-6 * sa.gm[0][0], "held vs steady x generalized inertia");
    near(gm_both[1][1], sa.gm[1][1], 1e-6 * sa.gm[1][1], "held vs steady y generalized inertia");
    let belt_a = h.carried.iter().find(|(l, _)| l.ends_with("beltA")).unwrap().0.clone();
    let belt_b = h.carried.iter().find(|(l, _)| l.ends_with("beltB")).unwrap().0.clone();
    let ma = h.strip(&belt_a).0;
    h.set_strip_mass(&belt_a, 0.0);
    let gm_no_a = h.at_once(0.0).gm;
    assert!(gm_no_a[0][0] < gm_both[0][0] && gm_no_a[1][1] < gm_both[1][1], "beltA must contribute to held generalized inertia: {gm_no_a:?} vs {gm_both:?}");
    h.set_strip_mass(&belt_a, ma);
    h.set_strip_mass(&belt_b, 0.0);
    let gm_no_b = h.at_once(0.0).gm;
    assert!(gm_no_b[0][0] < gm_both[0][0] && gm_no_b[1][1] < gm_both[1][1], "beltB must contribute to held generalized inertia: {gm_no_b:?} vs {gm_both:?}");
    let cancelling_src = r#"(import "std") (gravity 0 0 -9.81m/s2)
        (fn route (e)
          (path (vec (path-line (vec e 0 0) (vec 100 0 0))
                     (path-line (vec 100 0 0) (vec 100 100 0))
                     (path-line (vec -100 0 0) (vec e 0 0)))
                (vec 0 0 1)))
        (body (belt (e 0))
          (shape (path-sweep (max (- (abs x) 0.5) (- (abs y) 3)) (route e)))
          (attr carried (carried (max (- (abs y) 0.5) (- (abs z) 3)) (route e) (path-length (route e)) 0))
          (attr density 1.2g/cm3))
        (body block (shape (box 10 10 10)) (attr density 2.7g/cm3))
        (assembly (rig (e 0))
          (instance b (belt e))
          (instance c block (at) (slide x e) (effort-limits -100N 100N)))
        (assembly root (instance r (rig 10)))"#;
    let mc = model(cancelling_src);
    assert_eq!(mc.coords.len(), 1, "fixed-length carried route reading e keeps its coordinate");
    assert!(mc.actuators[0].leaves_out.is_empty(), "{:?}", mc.actuators[0].leaves_out);
    let negative_case_with = |label: &str, preamble: &str, profile: &str, length: &str, arg: &str| {
        let src = format!(
            r#"(import "std") (gravity 0 0 -9.81m/s2) {preamble}
            (fn seg (e) (path (vec (path-line (vec 0 0 0) (vec (+ 100 e) 0 0))) (vec 0 0 1)))
            (body (belt (e 0))
              (shape (path-sweep (max (- (abs x) 0.5) (- (abs y) 3)) (seg e)))
              (attr carried (carried {profile} (seg e) {length} 0))
              (attr density 1.2g/cm3))
            (body block (shape (box 10 10 10)) (attr density 2.7g/cm3))
            (assembly (rig (e 0))
              (instance b (belt e))
              (instance c block (at) (slide x e) (effort-limits -100N 100N)))
            (assembly root (instance r (rig {arg})))"#
        );
        let m = model(&src);
        assert!(m.coords.is_empty(), "{label}: must stay a size, not a coordinate");
        assert!(m.actuators[0].leaves_out[0].starts_with("root/r/b"), "{label}: {:?}", m.actuators[0].leaves_out);
    };
    let negative_case = |label: &str, profile: &str, length: &str, arg: &str| negative_case_with(label, "", profile, length, arg);
    let fixed_profile = "(max (- (abs y) 0.5) (- (abs z) 3))";
    negative_case("linear length", fixed_profile, "(+ 100 e)", "20");
    negative_case("tiny nonzero slope", fixed_profile, "(+ 100 (* 1e-11 e))", "0");
    negative_case("quadratic stationary point 100 + e^2 at e=0", fixed_profile, "(+ 100 (* e e))", "0");
    negative_case("cubic stationary point 100 + e^3 at e=0", fixed_profile, "(+ 100 (* e e e))", "0");
    negative_case("abs kink 100 + abs(e) at e=0", fixed_profile, "(+ 100 (abs e))", "0");
    negative_case("atan2 branch cut jump 100 + atan2(e, -1) - atan2(-e, 1) at e=0", fixed_profile, "(- (+ 100 (atan2 e -1)) (atan2 (neg e) 1))", "0");
    negative_case("select with flat branch at e=0", fixed_profile, "(select (- e 10) 100 (+ 100 e))", "0");
    negative_case_with("time-dependent slope vanishing at t=0 and t=0.5", "(t-span 0 1s)", fixed_profile, "(+ 100 (* e (/ t 1s) (- (/ t 1s) 0.5)))", "0");
    negative_case_with("ranged-parameter slope 100 + e * p with tol p in [-1, 1]", "(param p 0 (tol -1 1))", fixed_profile, "(+ 100 (* e p))", "0");
    negative_case_with("ranged-parameter slope 100 + e * (p + 1) with (ranged -1 1)", "(def p (ranged -1 1))", fixed_profile, "(+ 100 (* e (+ p 1)))", "0");
    {
        let src = format!(
            r#"(import "std") (gravity 0 0 -9.81m/s2) (param p 0)
            (fn seg (e) (path (vec (path-line (vec 0 0 0) (vec (+ 100 e) 0 0))) (vec 0 0 1)))
            (body (belt (e 0))
              (shape (path-sweep (max (- (abs x) 0.5) (- (abs y) 3)) (seg e)))
              (attr carried (carried {fixed_profile} (seg e) (+ 100 (* e p)) 0))
              (attr density 1.2g/cm3))
            (body block (shape (box 10 10 10)) (attr density 2.7g/cm3))
            (assembly (rig (e 0))
              (instance b (belt e))
              (instance c block (at) (slide x e) (effort-limits -100N 100N)))
            (assembly root (instance r (rig 0)))"#
        );
        let d = super::doc(&src).reloader().unwrap().with_coordinates("root").unwrap();
        let p_idx = d.param_index("p").unwrap() as u32;
        let (ctx, _) = d.ctx_at(&[], 0.0).unwrap();
        let mut view = ink_lang::view::ModelView::new(d, ctx.with_band(p_idx, (-1.0, 1.0)));
        let m = crate::Model::compile(&mut view, "root", [0.0, 0.0, -9.81], &[], false).unwrap();
        assert!(m.coords.is_empty(), "ctx.p_spans ranged-parameter slope 100 + e * p must stay a size");
        assert!(m.actuators[0].leaves_out[0].starts_with("root/r/b"), "{:?}", m.actuators[0].leaves_out);
    }
    {
        let src = format!(
            r#"(import "std") (gravity 0 0 -9.81m/s2) (t-span 0 1s)
            (fn seg (e) (path (vec (path-line (vec 0 0 0) (vec (+ 100 e) 0 0))) (vec 0 0 1)))
            (body (belt (e 0))
              (shape (path-sweep (max (- (abs x) 0.5) (- (abs y) 3)) (seg e)))
              (attr carried (carried {fixed_profile} (seg e) (+ 100 (* e (max 0 (- (/ t 1s) 1.5)))) 0))
              (attr density 1.2g/cm3))
            (body block (shape (box 10 10 10)) (attr density 2.7g/cm3))
            (assembly (rig (e 0))
              (instance b (belt e))
              (instance c block (at) (slide x e) (effort-limits -100N 100N)))
            (assembly root (instance r (rig 0)))"#
        );
        let d = super::doc(&src).reloader().unwrap().with_coordinates("root").unwrap();
        let (ctx, _) = d.ctx_at(&[], 2.0).unwrap();
        let mut view = ink_lang::view::ModelView::new(d, ctx);
        let m = crate::Model::compile(&mut view, "root", [0.0, 0.0, -9.81], &[], false).unwrap();
        assert!(m.coords.is_empty(), "t = 2s outside (t-span 0 1s) with nonzero slope must stay a size");
        assert!(m.actuators[0].leaves_out[0].starts_with("root/r/b"), "{:?}", m.actuators[0].leaves_out);
    }
    negative_case("profile reading e", "(max (- (abs y) (+ 0.5 (* 0.01 e))) (- (abs z) 3))", "100", "0");
    negative_case("transitive solve feeding length", fixed_profile, "(let ((s1 (estimate-when 0 (- e -10) \"s1\"))) (+ 100 (estimate-when 0 (+ s1 1) \"s2\")))", "0");
    negative_case(
        "transitive solve feeding profile",
        "(let ((s1 (estimate-when 0 (- e -10) \"s1\"))) (max (- (abs y) (+ 0.5 (estimate-when 0 (+ s1 1) \"s2\"))) (- (abs z) 3)))",
        "100",
        "0",
    );
}

#[test]
fn a_coupled_nuts_share_carries_its_thrusts_band() {
    let src = |pair: &str| {
        format!(
            r#"{COUPLED_SCREW}
        {pair}
        (def s (reaction root/x/c (by root/x/c root/x/n)))
        (require thrust (value (nth (nth s 1) 2) > -1e9N))"#
        )
    };
    let pair = "(load up root/x/block (force 1e15N 0 0)) (load down root/x/block (force -1e15N 0 0))";
    let d = super::doc(&src(pair));
    let (ctx, _) = d.ctx_at(&[], 0.25).unwrap();
    let s = d.solves.iter().find(|s| s.owns.len() == 12).expect("the split");
    let p = d.ext[s.ext].form.provider(&d).unwrap();
    let error = p.error(&ctx.params, 0.25).expect("a band");
    let model = reacting(&src(pair), &["root/x/c"], true).unwrap();
    let m = model.at(0.25);
    let (rounding, _) = model.coupled_band("root/x/n", &m, model.span);
    assert!(rounding > 1.0 && error[8] >= rounding, "{error:?}, its thrust's {rounding}");
}

#[test]
fn a_tiny_lines_size_is_in_its_reactions_rounding() {
    let src = rack_train("0.5", "0.5", &[1e-200]);
    let model = reacting(&src, &["root/tr/m"], true).unwrap();
    let at = model.at(0.25);
    let r = model.reactions.iter().position(|r| r.path == "root/tr/m").unwrap();
    let pull = model.coupled_on("root/tr/m", &at).expect("its mesh pulls it").0;
    let pull = pull[0].abs().hypot(pull[1]).hypot(pull[2]);
    assert!(pull > 1e-205 && pull < 1e-195, "{pull}");
    assert!(at.reactions[r].rounding().0 > 0.0, "{:?}", at.reactions[r].rounding());
}
