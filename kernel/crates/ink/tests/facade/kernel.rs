use ink::centred::{centred_at_least, centred_lower_max};
use ink::eval::*;
use ink::interval::I;
use ink::lang::Doc;
use ink::mesh;
use ink::query::{self, Verdict};
use ink::tape::Tape;
use ink::view::ModelView;
use std::f64::consts::PI;
use std::path::Path;
use std::sync::Arc;

const ROOT: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../..");

fn doc(src: &str) -> Doc {
    ink::load_str(&format!("(import \"std\")\n{src}"), "test", Path::new(ROOT)).unwrap_or_else(|e| panic!("{e:?}"))
}

fn default_view(d: Doc) -> ModelView {
    let ctx = d.ctx(&[], 0.0).unwrap();
    ModelView::new(d, ctx)
}

fn check_doc(src: &str) -> ink::claims::AssertReport {
    let mut v = default_view(doc(src));
    ink::claims::run_asserts(&mut v, None, false, ink::claims::ClaimOptions::default()).unwrap()
}

fn count_voids(src: &str, accuracy: f64) -> ink::voids::Voids {
    let (mut v, f) = view_of(src);
    v.voids(f, None, accuracy).unwrap().unwrap()
}

#[test]
fn published_mass_derives_density_at_the_defaults_and_the_moment() {
    let mut d = doc("(param w 20) (body b (shape (box w 10 (+ 10 (/ t 1s)))) (attr mass .0199kg))
        (assembly root (instance a b) (instance b b (at (move 40 0 0))))
        (require light (integral root (attr density) < 410))");
    let items = d.items("root").unwrap();
    for (w, time) in [(20.0, 0.0), (20.0, 5.0), (40.0, 5.0)] {
        let ctx = d.ctx(&[("w".into(), w.into())], time).unwrap();
        for it in &items {
            let (rho, why) = ink::materials::mass_density(&mut d, &format!("'{}'", it.label), &it.attrs, None).unwrap().unwrap();
            assert!(why.starts_with("published mass of 'b' over its volume") && why.contains("centroid"), "{why}");
            let density = eval_point(&Tape::new(&d.g, rho), &ctx, [0.0; 3]);
            let mass = density * w * 10.0 * (10.0 + time);
            assert!((mass / (19.9 * w / 20.0) - 1.0).abs() < 0.01, "{mass}");
            assert!(d.inexact(&[rho], &[]).any(), "measured volume must not become an exact density");
        }
    }
    for bad in ["-1", "x", "\"199\"", "2mm"] {
        assert!(ink::load_str(&format!("(import \"std\") (body b (shape (box 10 10 10)) (attr mass {bad}))"), "test", Path::new(ROOT)).is_err(), "{bad}");
    }
    for other in ["(attr density 1g/cm3)", "(attr material \"steel\")"] {
        assert!(ink::load_str(&format!("(import \"std\") (body b (shape (box 10 10 10)) (attr mass 199g) {other})"), "test", Path::new(ROOT)).is_err());
    }
    for (src, why) in [
        ("(body b (shape (box 10 10 10)) (attr mass 1.99g))", ""),
        ("(body b (shape (box 10 10 10)) (attr mass 199g))", "implies density at least"),
        ("(body h (shape (max (box 10 10 10) (abs x) (abs y) (abs z)))) (assembly root (attr mass 199g) (instance h h))", "positive finite volume"),
        (
            "(body s (shape (box 20 20 20)) (attr density 7.85g/cm3)) (body c (shape (move (box 5 5 5) 0 0 20)))
                         (assembly root (attr mass 63g) (instance s s) (instance c c))",
            "",
        ),
        ("(body b (shape x) (attr mass 199g))", "needs bounded bodies"),
        (
            "(body s (shape (box 20 20 20)) (attr density 7.85g/cm3)) (body c (shape (move (box 5 5 5) 0 0 20)))
                         (assembly root (attr mass 20g) (instance s s) (instance c c))",
            "more than its published 20 g",
        ),
    ] {
        let d = doc(src);
        let mut v = default_view(d);
        let failed = v.mass_refusals();
        let density = v.doc.published.last().unwrap().0;
        if why.is_empty() {
            assert!(failed.is_empty() && v.doc.unmeasured_param(density), "{src}: {failed:?}");
        } else {
            assert!(failed.len() == 1 && failed[0].1.message.contains(why), "{failed:?}");
        }
    }
}

#[test]
fn published_mass_volume_refines_to_its_numerical_accuracy() {
    let mut d = doc("(body ball (shape (sphere 10)) (attr mass 19.9g))
        (body ring (shape (subtract (cylinder-z 10 .1) (cylinder-z 9.9 1))) (attr mass 0.001g))");
    for (name, expected) in [("ball", 19.9 / (4.0 / 3.0 * PI * 1000.0)), ("ring", 0.001 / (PI * (100.0 - 9.9f64.powi(2)) * 0.1))] {
        let attrs = d.items(name).unwrap().remove(0).attrs;
        let (rho, why) = ink::materials::mass_density(&mut d, &format!("'{name}'"), &attrs, None).unwrap().unwrap();
        d.want(&[rho]);
        let density = d.scalar(rho, &d.ctx(&[], 0.0).unwrap());
        assert!((density / expected - 1.0).abs() < 0.01, "{name}: {density} vs {expected}");
        assert!(why.contains("measured to 2%"), "{why}");
    }
}

#[test]
fn numerical_claims_cover_only_the_scope_their_methods_evaluate() {
    use ink::claims::{ClaimOptions, Status, run_asserts};
    let src = "(def h (- 2 (/ t 1s))) (def plate (box 4 4 h))
        (body p (shape plate))
        (require thick (min-thickness plate > 1.5))
        (require fixed (min-thickness (box 4 4 2) > 1.5))";
    let d = doc(src);
    let mut v = default_view(d);
    let opts = ClaimOptions { res: Some(0.5), ..Default::default() };
    let r = run_asserts(&mut v, None, false, opts).unwrap();
    assert!(!r.asserts.is_empty() && r.asserts.iter().all(|a| a.check.status == ink::claims::Status::Holds), "{r:?}");
    v.set_motion(Some((0.0, 1.0))).unwrap();
    let r = run_asserts(&mut v, None, false, opts).unwrap();
    let a = &r.asserts;
    assert!(a[0].check.status == Status::Fails && a[0].check.accuracy.is_none(), "{:?}", a[0]);
    assert!(a[1].check.status == Status::Holds && a[1].check.accuracy.is_none(), "{:?}", a[1]);
    assert!(r.asserts.iter().all(|a| a.check.motion.as_ref().is_none_or(|m| !m.bound)));
    v.set_motion(None).unwrap();
    let ctx = v.doc.ctx(&[], 1.0).unwrap();
    let mut v = ModelView::new(v.doc, ctx);
    let r = run_asserts(&mut v, None, false, opts).unwrap();
    assert!(r.asserts[0].check.status == Status::Fails && r.asserts[0].check.accuracy.is_none(), "{:?}", r.asserts[0]);
}

#[test]
fn a_thickness_read_never_thinner_than_the_wall_decides_its_side_alone() {
    use ink::claims::{Evidence, Status};
    let r = check_doc(
        "(def plate (subtract (box 40 40 5) (move (cylinder-z 0.12 5) 1.0 1.3 0.5)))
        (require thin (min-thickness plate > 1))
        (require under (min-thickness plate < 1))
        (require near (min-thickness plate > 0.3))",
    );
    let estimate = |i: usize| match &r.asserts[i].check.evidence {
        Evidence::Metric { estimate, grid_error, measured, .. } => (estimate.clone().unwrap_or_default(), grid_error.is_some(), measured.value.clone().unwrap_or(f64::NAN)),
        e => panic!("{e:?}"),
    };
    for (i, status) in [(0, Status::Fails), (1, Status::Holds)] {
        let (how, gridded, x) = estimate(i);
        assert!(r.asserts[i].check.status == status && how.contains("no grid check") && !gridded && (0.5..1.0).contains(&x), "{:?}", r.asserts[i]);
    }
    let (how, gridded, _) = estimate(2);
    assert!(gridded || r.asserts[2].check.status == Status::Unknown, "{how}: {:?}", r.asserts[2]);
}

#[test]
fn a_translated_wall_does_not_read_thinner_than_it_is() {
    use ink::claims::Status;
    let r = check_doc(
        "(def wall (move (box 0.001 0.02 0.02) 100000 0 0))
        (require at-least (min-thickness wall >= 0.001) (res 0.0005))
        (require under (min-thickness wall < 0.001) (res 0.0005))
        (require wider-limit (min-thickness wall < 0.0011) (res 0.0005))",
    );
    assert_ne!(r.asserts[0].check.status, Status::Fails, "{:?}", r.asserts[0]);
    assert_ne!(r.asserts[1].check.status, Status::Holds, "{:?}", r.asserts[1]);
    assert_eq!(r.asserts[2].check.status, Status::Holds, "{:?}", r.asserts[2]);
}

#[test]
fn interior_seam_between_flush_boxes_does_not_shorten_wall_thickness() {
    use ink::claims::{ClaimOptions, Status, run_asserts};
    let reads = [1.0 / 0.751, 1.0 / 1.551].map(|res| {
        let (mut v, wall) = view_of(&format!(
            "(def f (min (move (box 1 10 10) -0.5 0 0) (move (box 1 10 10) 0.5 0 0)))
             (require at-least (min-thickness f >= 2) (res {res}))
             (require under (min-thickness f < 2) (res {res}))"
        ));
        let r = run_asserts(&mut v, None, false, ClaimOptions::default()).unwrap();
        let read = v.thickness(wall, Some(res)).and_then(Result::ok).map(|(_, thickness, _)| thickness);
        (res, r.asserts[0].check.status, r.asserts[1].check.status, read)
    });
    assert!(reads.iter().all(|&(_, ge, lt, read)| ge != Status::Fails && lt != Status::Holds && read.is_none_or(|t| t >= 2.0)), "{reads:?}");
}

#[test]
#[ignore = "slow: owed for a change to the void count"]
fn cavities_are_counted_by_proof() {
    use ink::claims::{ClaimOptions, Status, run_asserts};
    let d = doc("(param wall 3 (tol 0 0.5))
        (def outer (move (box 100 100 100) 0 0 50))
        (def opened (subtract outer (move (box 94 94 94) 0 0 50) (extrude-z (circle-2d 5) 96 101)))
        (def flush (subtract outer (move (box 94 94 94) 0 0 50) (warp (extrude-z (circle-2d 5) 97 101) x y (- (+ z 0.1) 0.1))))
        (def shared (subtract outer (move (box 94 94 94) 0 0 50) (extrude-z (circle-2d 5) 97 101)))
        (def skinned (min opened (extrude-z (circle-2d 6) 98.5 98.8)))
        (def big (min (subtract (move (box 200 200 200) 0 0 100) (move (box 190 190 190) 0 0 100) (extrude-z (circle-2d 10) 190 201))
                        (extrude-z (circle-2d 12) 196 196.3)))
        (def two (subtract (box 20 20 20) (move (box 6 16 16) -4 0 0) (move (box 6 16 16) 4 0 0)))
        (def slit (subtract (box 20 20 20) (box 12 12 12) (move (box 0.2 4 20) 0.5 0 10)))
        (require sealed-behind-skin (cavities skinned < 1))
        (require steep-empties (cavities (* 30 skinned) < 1))
        (require skin-between-centres (cavities big < 1))
        (require left-open (cavities opened < 1))
        (require two-voids (cavities two < 3))
        (require not-one (cavities two < 2))
        (require slit-at-res-1 (cavities slit < 1) (res 1))
        (require flush-mouth (cavities flush < 1))
        (def races (subtract (extrude-z (ring-2d 7 13) -2 2) (extrude-z (ring-2d 9.5 10.5) -3 3) (torus-z 10 2)))
        (require seated-balls (cavities (min races (pattern-polar (move (sphere 2) 10 0 0) 8)) < 1))
        (require ranged (cavities (subtract (box 20 20 20) (box (* 2 wall) 4 4)) < 1))
        (require unbounded (cavities (subtract (- z) (sphere 2)) < 1))
        (require flush-shared (cavities shared < 1))");
    let mut v = default_view(d);
    let spans = v.declared_spans().unwrap();
    v.set_param_spans(&spans).unwrap();
    let r = run_asserts(&mut v, None, false, ClaimOptions::default()).unwrap();
    let s: Vec<(&str, Status)> = r.asserts.iter().map(|a| (a.name.as_str(), a.check.status)).collect();
    use Status::{Fails, Holds, Unknown};
    let want = [Fails, Fails, Fails, Holds, Holds, Fails, Holds, Unknown, Holds, Unknown, Unknown, Holds];
    assert_eq!(s.iter().map(|x| x.1).collect::<Vec<_>>(), want, "{s:?}");
    assert!(r.asserts[..7].iter().all(|a| a.check.accuracy.is_some()) && r.asserts[4].check.holds_guaranteed(), "{:?}", r.asserts[4].check);
    let ink::claims::Evidence::Metric { measured, .. } = &r.asserts[7].check.evidence else { panic!("{:?}", r.asserts[7]) };
    assert!(measured.value == Ok(0.0) && measured.excluded.iter().any(|e| e.key == "undecided-cells" && e.value >= 1.0), "{measured:?}");
}

#[test]
fn a_void_count_is_to_its_accuracy() {
    use ink::claims::{Held, Status};
    let r = check_doc(
        "(def block (box 20 20 20))
        (def slit (subtract block (box 2 2 0.02)))
        (def void (subtract block (box 2 2 0.2)))
        (def stack (min (extrude-z (circle-2d 4.5) 0 14) (extrude-z (ring-2d 3 10) 0 10) (extrude-z (ring-2d 3 12) 10.0000001 14)))
        (require slit-set-aside (cavities slit < 1))
        (require slit-fine (cavities slit < 1) (accuracy 0.005))
        (require void-counts (cavities void < 1))
        (require apart (cavities stack < 1))
        (require sealed (cavities (min stack (extrude-z (ring-2d 9.5 12) 0 14)) < 1))",
    );
    let s: Vec<(&str, Status)> = r.asserts.iter().map(|a| (a.name.as_str(), a.check.status)).collect();
    use Status::{Fails, Holds};
    assert_eq!(s.iter().map(|x| x.1).collect::<Vec<_>>(), [Holds, Fails, Fails, Holds, Holds], "{s:?}");
    let aside = |k: usize| match r.asserts[k].check.held {
        Some(Held::SetAside { cells, at: Some(p) }) if cells > 0 => p,
        ref h => panic!("{}: {h:?}", r.asserts[k].name),
    };
    let (p, q) = (aside(0), aside(4));
    assert!(p[0].abs() <= 1.1 && p[1].abs() <= 1.1 && p[2].abs() <= 0.1, "{p:?}");
    assert!((q[2] - 10.0).abs() <= 0.1 && q[0].hypot(q[1]) >= 4.4, "{q:?}");
    assert!(matches!(r.asserts[3].check.held, Some(Held::Outright)), "{:?}", r.asserts[3].check);
    assert!(r.asserts[..2].iter().all(|a| a.check.accuracy.is_some()) && r.asserts[0].check.holds_guaranteed(), "{:?}", r.asserts[0].check);
}

#[test]
fn a_void_count_forecast_past_its_budget_stops_early() {
    let (mut v, f) = view_of(
        "(def holes (repeat-linear (repeat-linear (extrude-z (circle-2d 0.5) -1 2) 320 2.5 0 0) 320 0 2.5 0))
         (def f (subtract (move (box 800 800 1) 398.75 398.75 0.5) holes))",
    );
    let c = v.voids(f, None, 0.05).unwrap().unwrap();
    assert!(c.count().is_none() && c.ended == Some(ink::query::Ended::Limit) && c.cells < ink::voids::MAX_CELLS / 8, "{c:?}");
}

#[test]
#[ignore = "slow: owed for a change to the void count, its search or its budget"]
fn a_void_count_reads_its_forecast_past_an_eighth_of_its_budget() {
    let (mut v, f) = view_of(
        "(def inner (subtract (extrude-z (ring-2d 6.35 9.5) -3.97 3.97) (torus-z 10.3 2.1)))
         (def outer (subtract (extrude-z (ring-2d 11.1 14.29) -3.97 3.97) (torus-z 10.3 2.1)))
         (def balls (pattern-polar (move (sphere 2) 10.3 0 0) 9))
         (def f (place (min inner outer balls) (at (rot -0.591451463 0.54806052 0.591451463 122.549184089))))",
    );
    let c = v.voids(f, None, 0.05).unwrap().unwrap();
    assert_eq!(c.count(), Some(0), "{c:?}");
}

#[test]
fn a_void_count_follows_each_terms_air_round_a_face_written_twice() {
    let gear = "(def gap (polygon (vec (vec 9.8 -1.95 0.09) (vec 8.6 -1.3 0.015) (vec 8.6 1.3 0.09) (vec 9.8 1.95) (vec 11 2.2) (vec 11 -2.2))))
        (def pag (polygon (vec (vec 11 -2.2) (vec 11 2.2) (vec 9.8 1.95 -0.09) (vec 8.6 1.3 -0.015) (vec 8.6 -1.3 -0.09) (vec 9.8 -1.95))))
        (fn outline (p) (move (rotate-z (subtract (circle-2d 10) (repeat-polar p 8)) -36.17707) -31.529459 49.040149 0))
        (def ring (place (revolve-z (polygon (vec (vec 5 -1) (vec 10 -1) (vec 10 3) (vec 5 3)))) (at (rot-z 86.559609) (move -31.529459 49.040149 0))))
        (def cut (max (extrude-z (subtract (outline pag) (move (circle-2d 5) -31.529459 49.040149 0)) -1 3) ring))
        (def g (subtract (extrude-z (outline gap) 0 10) cut))";
    let c = count_voids(&format!("{gear} (def f g)"), 0.05);
    assert!(c.count() == Some(0) && c.cells < ink::voids::MAX_CELLS / 20, "{c:?}");
    for (r, z) in [(0.2, 3.26), (0.12, 3.25)] {
        let c = count_voids(&format!("{gear} (def f (subtract g (move (sphere {r}) -22.493171 46.84117 {z})))"), 0.05);
        assert_eq!(c.count(), Some(1), "{r} at {z}: {c:?}");
    }
}

#[test]
fn a_void_count_shows_air_across_a_flush_mouth() {
    let count = |hole: &str| count_voids(&format!("(def f (subtract (box 20 20 20) (box 14 14 14) (warp {hole} x y (- (+ z y) y))))"), 0.05);
    let c = count("(extrude-z (circle-2d 2) 7 11)");
    assert_eq!(c.count(), Some(0), "{c:?}");
    let c = count("(extrude-z (circle-2d 0.05) 7 11)");
    assert_eq!(c.count(), Some(0), "{c:?}");
    let c = count("(extrude-z (circle-2d 2) 7.000000001 11)");
    assert!(c.at_most != Some(0), "{c:?}");
}

#[test]
fn a_void_count_reads_a_bore_flush_with_faces_turned_about_the_cubes_diagonal() {
    let (mut v, f) = view_of(
        "(def turned (at (rot 0.57735 0.57735 0.57735 120)))
         (def f (subtract (place (box 20 20 20) turned) (place (box 14 14 14) turned)
                          (place (extrude-z (circle-2d 2) 7 10) (at (rot -0.57735 -0.57735 -0.57735 120)))))",
    );
    let c = v.voids(f, None, 0.05).unwrap().unwrap();
    assert_eq!(c.count(), Some(0), "{c:?}");
}

#[test]
fn a_void_deeper_than_the_accuracy_is_shown_about_a_point_up_its_field() {
    let count = |r: f64| count_voids(&format!("(def f (subtract (box 20 20 20) (move (sphere {r}) 0.3 -0.2 0.1)))"), 0.05);
    let c = count(0.1);
    assert_eq!(c.count(), Some(1), "{c:?}");
    let c = count(0.05);
    assert!(c.count().is_none() && c.at_most == Some(1), "{c:?}");
    let c = count_voids("(def f (max (* 100000 (box 4 4 4)) (neg (* (move (sphere 0.1) 1.88 0 0) (exp (* 100 (- x 1.88)))))))", 0.05);
    assert!(c.at_least <= 1 && c.at_most.is_none_or(|m| m >= 1), "{c:?}");
}

#[test]
#[ignore = "slow: owed for a change to the void count"]
fn a_void_count_shows_the_air_along_a_converted_gears_faces_written_twice_is_one() {
    let gap = "(vec (vec 13.234471 -2.6325 0.094426) (vec 11.570888 -1.710949 0.015472) (vec 11.654552 -0.992069 0.094426) (vec 13.48531 -0.477196 0.008843) (vec 13.49375 0 0.094426) (vec 11.682346 0.579295 0.015472) (vec 11.624156 1.300683 0.094426) (vec 13.319289 2.162827 0.008843) (vec 13.234471 2.6325) (vec 15.071466 2.997901) (vec 15.071466 -2.997901))";
    let pag = "(vec (vec 13.234471 2.6325 -0.008843) (vec 13.319289 2.162827 -0.094426) (vec 11.624156 1.300683 -0.015472) (vec 11.682346 0.579295 -0.094426) (vec 13.49375 0 -0.008843) (vec 13.48531 -0.477196 -0.094426) (vec 11.654552 -0.992069 -0.015472) (vec 11.570888 -1.710949 -0.094426) (vec 13.234471 -2.6325) (vec 15.071466 -2.997901) (vec 15.071466 2.997901))";
    let (mut v, f) = view_of(&format!(
        "(fn outline (p) (move (rotate-z (subtract (circle-2d 13.49375) (repeat-polar (polygon p) 32)) -36.17707) -31.529459 49.040149 0))
         (def bored (subtract (outline {pag}) (move (circle-2d 6.6675) -31.529459 49.040149 0)))
         (def f (subtract (extrude-z (subtract (outline {gap}) (polygon (vec (vec -31.379231 54.537358) (vec -26.693622 51.658652) (vec -26.84385 46.161443) (vec -31.679687 43.54294) (vec -36.365295 46.421645) (vec -36.215068 51.918854)))) 130.5179 146.3929)
            (max (extrude-z bored 130.5179 137.1854) (place (revolve-z (polygon (vec (vec 13.49375 133.6929) (vec 13.49375 130.5179) (vec 6.6675 130.5179) (vec 6.6675 137.1854) (vec 10.16 137.1854) (vec 10.16 133.6929)))) (at (rot-z 86.559609) (move -31.529459 49.040149 0))))
            (max (extrude-z bored 139.7254 146.3929) (place (revolve-z (polygon (vec (vec 13.49375 146.3929) (vec 6.6675 146.3929) (vec 6.6675 139.7254) (vec 10.16 139.7254) (vec 10.16 143.2179) (vec 13.49375 143.2179)))) (at (rot-z -70.940391) (move -31.529459 49.040149 0))))))"
    ));
    let c = v.voids(f, None, 0.05).unwrap().unwrap();
    assert!(c.count() == Some(0) && c.cells < 350_000, "{c:?}");
}

#[test]
fn a_void_count_decides_a_nm_film_open_on_both_sides_and_keeps_thin_walls_sealed() {
    use ink::claims::{Held, Status};
    let film = "(def rot-frame (at (rot 0.548060435 -0.591451503 -0.591451503 122.549191634) (move -2.3 -30.4 50.7)))
        (def part (place (subtract (box 20 20 20) (move (box 10 10 30) 4.99999 0 0)) rot-frame))
        (def part-with-void (subtract part (place (move (sphere 0.12) -5 0 0) rot-frame)))";
    let c = count_voids(&format!("{film} (def f part)"), 0.05);
    assert!(c.count() == Some(0) && c.thin > 0, "{c:?}");
    let c = count_voids(&format!("{film} (def f part-with-void)"), 0.05);
    assert_eq!(c.count(), Some(1), "{c:?}");

    let c = count_voids("(def f (subtract (box 4 4 4) (move (box 0.3 0.3 0.3) 1.84 0 0)))", 0.05);
    assert_eq!(c.count(), Some(1), "0.01 mm outer wall must still seal 0.3 mm void: {c:?}");
    let c = count_voids("(def f (subtract (box 4 4 4) (move (box 0.3 0.3 0.3) -0.155 0 0) (move (box 0.3 0.3 0.3) 0.155 0 0)))", 0.05);
    assert_eq!(c.count(), Some(2), "0.01 mm interior wall must keep two voids separate: {c:?}");

    let c = count_voids(&format!("{film} (def f (subtract part (place (move (box 0.3 0.3 0.3) 9.84 7 0) rot-frame)))"), 0.05);
    assert_eq!(c.count(), Some(1), "rotated 0.01 mm outer wall must still seal 0.3 mm cavity: {c:?}");
    let c = count_voids(
        &format!("{film} (def f (subtract part (place (move (box 0.3 0.3 0.3) 9.84 7 -0.155) rot-frame) (place (move (box 0.3 0.3 0.3) 9.84 7 0.155) rot-frame)))"),
        0.05,
    );
    assert_eq!(c.count(), Some(2), "rotated 0.01 mm wall must keep two 0.3 mm cavities separate: {c:?}");
    let c = count_voids(&format!("{film} (def f (subtract part (place (move (box 0.3 0.3 0.3) 9.84999 7 0) rot-frame)))"), 0.05);
    assert!(c.count() != Some(0) && c.at_most != Some(0), "cavity behind rotated 10 nm film must never be ruled out as 0: {c:?}");

    let c = count_voids("(def f (subtract (box 0.004 0.004 0.004) (move (box 0.0003 0.0003 0.0003) 0.00184 0 0)))", 5e-5);
    assert_eq!(c.count(), Some(1), "micro-scale 0.01 um wall must still seal 0.3 um void: {c:?}");
    let c = count_voids(
        "(def rf (at (rot 0.548060435 -0.591451503 -0.591451503 122.549191634)))
         (def f (place (subtract (box 0.02 0.02 0.02) (move (box 0.01 0.01 0.03) 0.00499999 0 0)) rf))",
        5e-5,
    );
    assert!(c.count() == Some(0) && c.thin > 0, "micro-scale 10 pm film open on both sides: {c:?}");

    let r = check_doc(&format!(
        "{film}
         (def part-borderline (subtract part (place (move (sphere 0.05) -5 0 0) rot-frame)))
         (require no-voids (cavities part < 1))
         (require bounded-voids (cavities part-borderline < 2))"
    ));
    for a in &r.asserts {
        assert_eq!(a.check.status, Status::Holds, "{}: {:?}", a.name, a.check);
        assert!(matches!(a.check.held, Some(Held::SetAside { cells, .. }) if cells > 0), "{}: {:?}", a.name, a.check);
        if a.name == "bounded-voids" {
            let ink::claims::Evidence::Metric { measured, .. } = &a.check.evidence else {
                panic!("expected Metric evidence for bounded-voids: {:?}", a.check);
            };
            assert!(matches!(measured.value, Ok(0.0)), "{}: {:?}", a.name, measured);
            assert!(measured.excluded.iter().any(|e| e.key == "undecided-cells" && e.value == 1.0), "bounded-voids must have measured interval [0, 1] (lo != hi): {:?}", measured);
        }
        let j = ink::lang::answer::check_json(&a.check, &[]);
        assert_eq!(j["held"], "to the accuracy", "{}: {j}", a.name);
        assert_eq!(j["set_aside"]["what"], "cells holding no deep point of an uncounted void (within the accuracy of material, outside, or counted groups)", "{}: {j}", a.name);
    }
}

#[test]
#[ignore = "slow: owed for a change to the void count"]
fn a_void_count_decides_wheel_mount_a_in_train_frame_has_no_voids() {
    let (mut v, f) = view_of(
        "(def mount (subtract (place (extrude-z (max (subtract (polygon (vec (vec 28.6315 28.575) (vec 41.3315 28.575) (vec 41.3315 -28.575) (vec 28.6315 -28.575) (vec -4.574399 -7.060078 -0.543632) (vec -4.574399 7.060078))) (move (circle-2d 4.7879) 0 0 0) (polygon (vec (vec 37.5215 -10.792178 -0.594584) (vec 30.463414 -14.629177) (vec 13.806882 -3.836999 -0.543632) (vec 13.806882 3.836999) (vec 30.463414 14.629177 -0.594584) (vec 37.5215 10.792178)))) (move (subtract (polygon (vec (vec 41.3315 28.043637) (vec 41.3315 -28.043637) (vec 28.788595 -28.043637) (vec -4.285463 -6.614137 -0.543632) (vec -4.285463 6.614137) (vec 28.788595 28.043637)) (vec 0 45 45 45 45 45) -0.738637 0.531363) (move (circle-2d 4.7879) 0 0 0) (polygon (vec (vec 30.174478 15.075117 -0.144727) (vec 32.9495 15.895541 -0.414214) (vec 38.052863 10.792178) (vec 38.052863 -10.792178 -0.594584) (vec 30.174478 -15.075117) (vec 13.517946 -4.282939 -0.543632) (vec 13.517946 4.282939)) -45 -0.738637 0.531363)) 0 0 -7.198863) (move (subtract (polygon (vec (vec 41.3315 27.94) (vec 41.3315 -27.94) (vec 28.819235 -27.94) (vec -4.229109 -6.527161 -0.543632) (vec -4.229109 6.527161) (vec 28.819235 27.94)) (vec 0 -45 -45 -45 -45 -45) -0.635 0.635) (move (circle-2d 4.7879) 0 0 0) (polygon (vec (vec 32.9495 -15.999178 0.414214) (vec 38.1565 -10.792178) (vec 38.1565 10.792178 0.594584) (vec 30.118124 15.162094) (vec 13.461592 4.369915 0.543632) (vec 13.461592 -4.369915) (vec 30.118124 -15.162094 0.144727)) 45 -0.635 0.635)) 0 0 7.3025)) -9.1567 7.9375) (at (rot 0.57735 0.57735 0.57735 120)))
          (subtract (place (extrude-z (subtract (polygon (vec (vec 41.3315 27.305) (vec 41.3315 -27.305) (vec 29.00697 -27.305) (vec -3.883819 -5.994245 -0.543632) (vec -3.883819 5.994245) (vec 29.00697 27.305))) (move (circle-2d 6.35) 0 0 0) (polygon (vec (vec 13.116303 4.902832 0.543632) (vec 13.116303 -4.902832) (vec 29.772834 -15.69501 0.594584) (vec 38.7915 -10.792178) (vec 38.7915 10.792178 0.594584) (vec 29.772834 15.69501)))) -9.1567 -7.730226) (at (rot 0.57735 0.57735 0.57735 120)))
          (min (subtract (place (revolve-z (polygon (vec (vec 0 -7.730226) (vec 0.4445 -7.9375) (vec 11.533333 -7.9375) (vec 11.533333 -7.730226)))) (at (rot -0.255992 0.932167 -0.255992 94.021324) (move 0 9.237654 -0.763746)))
          (place (extrude-z (polygon (vec (vec 3.347301 -10.679466 -0.019446) (vec 2.594682 -10.191826))) -7.9375 -7.730226) (at (rot 0.57735 0.57735 0.57735 120))) (place (extrude-z (polygon (vec (vec -0.88671 -6.287785 -0.299482) (vec 0.157987 6.348034 -0.987636) (vec 0 -6.35 -0.035039))) -7.9375 -7.730226) (at (rot 0.57735 0.57735 0.57735 120))) (place (extrude-z (polygon (vec (vec 13.116303 -4.902832 -0.543632) (vec 13.116303 4.902832) (vec 17.219498 7.561393 -0.393615) (vec 18.106855 -8.136334))) -7.9375 -7.730226) (at (rot 0.57735 0.57735 0.57735 120))) (place (revolve-z (polygon (vec (vec 0.4445 -7.9375) (vec 0 -7.9375) (vec -1.4445 -7.9375) (vec -1.4445 -7.730226) (vec 0 -7.730226)))) (at (rot 0.57735 0.57735 0.57735 120) (move 0 9.237654 0.763746))))
          (place (extrude-z (polygon (vec (vec 41.3315 27.305) (vec 41.3315 -27.305) (vec 29.00697 -27.305) (vec 3.347301 -10.679466 0.368804) (vec 18.106855 -8.136334) (vec 29.772834 -15.69501 0.594584) (vec 38.7915 -10.792178) (vec 38.7915 10.792178 0.594584) (vec 29.772834 15.69501) (vec 17.219498 7.561393 0.443785) (vec 0.157987 6.348034 0.006221) (vec 0 6.35 0.932295) (vec -0.88671 -6.287785 0.114882) (vec 2.594682 -10.191826) (vec -3.883819 -5.994245 -0.543632) (vec -3.883819 5.994245) (vec 29.00697 27.305))) -7.9375 -7.730226) (at (rot 0.57735 0.57735 0.57735 120))))) (min (place (extrude-z (move (circle-2d 3.2639) 20.32 0 0) 25.4565 41.3315) (at (rot -0.57735 -0.57735 -0.57735 120)))
          (max (slab-x -6.497667 6.497667) (slab-y 5.750122 27.266777) (slab-z 13.742299 27.69804) (half-space 0 1 0 25.4565) (half-space 0 -0.543763 0.839239 8.41248) (half-space -1 0 0 5.3975) (half-space 1 0 0 5.3975) (min (place (circle-2d 5.3975) (at (rot -0.57735 -0.57735 -0.57735 120) (move 0 0 20.32))) (half-space 0 0 -1 -20.32)))) (min (place (extrude-z (move (circle-2d 3.2639) -20.32 0 0) 25.4565 41.3315) (at (rot -0.57735 -0.57735 -0.57735 120)))
          (max (slab-x -6.497655 6.497655) (slab-y 5.750112 27.266767) (slab-z -27.698028 -13.742311) (half-space 0 1 0 25.4565) (half-space 0 -0.543763 -0.839239 8.41248) (half-space 1 0 0 5.3975) (half-space -1 0 0 5.3975) (min (place (circle-2d 5.3975) (at (rot -0.57735 -0.57735 -0.57735 120) (move 0 0 -20.32))) (half-space 0 0 1 -20.32))))))
         (def f (place mount (at (rot 0.548060435 -0.591451503 -0.591451503 122.549191634) (move -2.3177 -30.389 50.7435))))",
    );
    let c = v.voids(f, None, 0.05).unwrap().unwrap();
    assert!(c.count() == Some(0) && c.thin > 0, "{c:?}");
}

#[test]
fn a_void_count_shows_a_thin_slit_leads_out() {
    let stack = "(min (extrude-z (circle-2d 4.5) 0 14) (extrude-z (ring-2d 3 10) 0 10) (extrude-z (ring-2d 3 12) 10.0000001 14))";
    let c = count_voids(&format!("(def f {stack})"), 0.0);
    assert!(c.count() == Some(0) && c.cells < ink::voids::MAX_CELLS / 100, "{c:?}");
    let c = count_voids(&format!("(def f (min {stack} (extrude-z (ring-2d 9.5 12) 0 14)))"), 0.0);
    assert!(c.count().is_none() && c.at_most != Some(0), "{c:?}");
}

#[test]
fn a_void_count_slides_each_terms_air_off_a_flush_face() {
    let (mut v, f) = view_of(
        "(def block (place (box 20 20 20) (at (rot 1 2 3 17))))
         (def cut (place (move (box 30 30 10) 0 0 5) (at (rot 1 2 3 10) (rot 1 2 3 7))))
         (def f (subtract block cut))",
    );
    let c = v.voids(f, None, 0.05).unwrap().unwrap();
    assert_eq!(c.count(), Some(0), "{c:?}");
}

#[test]
#[ignore = "slow: owed for a change to the void count"]
fn a_void_count_halves_one_way_out_through_thin_air() {
    let (mut v, f) = view_of(
        "(def slit (subtract (box 10 10 10) (box 6 6 6) (move (box 0.06 2 10) 0.25 0 5)))
         (def grooved (subtract slit (move (repeat-linear (box 10.2 0.06 0.06) 20 0 0.2 0) 0 -1.9 5)))
         (def f (place grooved (at (rot 1 2 3 17))))",
    );
    let c = v.voids(f, None, 0.05).unwrap().unwrap();
    assert!(c.count() == Some(0) && c.cells < ink::voids::MAX_CELLS / 5, "{c:?}");
}

#[test]
#[ignore = "slow: owed for a change to the void count, its search or its budget"]
fn a_void_count_is_the_same_on_any_threads_and_says_its_budget_stopped_it() {
    let d = doc("(def flush (subtract (move (box 100 100 100) 0 0 50) (move (box 94 94 94) 0 0 50) (warp (extrude-z (circle-2d 5) 97 101) x y (- (+ z 0.1) 0.1))))");
    let ink::lang::Value::Field(f, _) = *d.def("flush").unwrap() else { panic!("a field") };
    let mut v = default_view(d);
    let (lo, hi, _) = v.bounds(f).unwrap();
    let (tape, ctx) = (v.clipped(f), v.ctx.clone());
    let h = ink::query::max_extent(lo, hi) / ink::view::COMPONENT_CELLS;
    let count = |threads: usize| rayon::ThreadPoolBuilder::new().num_threads(threads).build().unwrap().install(|| ink::voids::voids(&tape, &ctx, lo, hi, h, 0.0));
    let (one, all) = (count(1), count(8));
    assert_eq!(format!("{one:?}"), format!("{all:?}"));
    assert!(one.count().is_none() && one.ended == Some(ink::query::Ended::Limit) && one.undecided.is_some_and(|(a, b)| a >= one.finest && b > a), "{one:?}");
    let (what, decide) = one.why_undecided().unwrap();
    assert!(what.contains("budget") && decide.contains("a finer res will not help"), "{what} / {decide}");
}

#[test]
fn a_box_over_a_motion_is_not_a_moments_found_before() {
    let d = doc("(body belt (shape (box (+ 2 (* 20 (/ t 1s))) 2 2)))
        (body post (shape (move (box 2 2 2) 8 0 0)))
        (assembly root (instance belt belt) (instance post post))");
    let mut v = default_view(d);
    v.set_motion(Some((0.0, 1.0))).unwrap();
    let items = v.doc.items("root").unwrap();
    let f = v.doc.placed_field(&items[0]);
    let moment = v.bounds(f).unwrap();
    let [belt, post]: [ink::motion::ItemBox; 2] = ink::motion::item_boxes(&mut v, &items[..2]).try_into().unwrap();
    let (candidates, apart, _) = ink::lang::pairs::candidate_pairs(&[belt.0, post.0], &[belt.1, post.1], &[belt.2.clone(), post.2.clone()], &[]);
    assert!(moment.1[0] < 1.2 && belt.1 && belt.0.is_some_and(|b| b.1[0] >= 11.0) && candidates == vec![(0, 1)] && apart == 0, "{moment:?} {belt:?} {candidates:?}");
    assert_eq!(v.bounds(f), Some(moment));
}

#[test]
fn a_mass_is_settled_only_where_its_bounds_show_it() {
    for (src, mass) in [("(+ .00001 (select (max (- (abs x) .15) (- (abs y) 40) (- (abs z) 40)) .01 0))", 29.2), ("(select (- (abs x) .15) .001 0)", 3.0)] {
        let (mut v, f) = view_of(&format!("(def f (box 100 100 100)) (def rho {src})"));
        let ink::lang::Value::Field(rho, _) = *v.doc.def("rho").unwrap() else { panic!("rho is a field") };
        let m = v.moments(f, Some(rho), None).unwrap();
        assert!(m.lo[0] <= mass && mass <= m.hi[0] && (!m.settled || m.error(0) <= query::ACCURACY * m.sums[0]), "{src}: {m:?}");
        assert!(m.settled || m.unsettled().is_some());
    }
}

#[test]
fn a_toothed_rim_is_proven_with_its_moments() {
    let (d, t) = tape_of("(max (extrude-z (gt-pulley-teeth-2d 20 2 0) -3 3) (- 2.5 (len2 x y)))");
    let (t, ctx) = (Arc::new(t), d.ctx(&[], 0.0).unwrap());
    let (lo, hi, _) = query::bounds(&t, &ctx, [-20.0; 3], [20.0; 3]).unwrap();
    let m = query::integrate(&t, &[None], true, &ctx, lo, hi, query::Until::Moments(query::ACCURACY));
    assert!(m.settled && m.sampled.is_none() && m.error(0) <= query::ACCURACY * m.sums[0], "{m:?}");
    for k in 0..2 {
        let ends = [m.lo[k + 1] / m.lo[0], m.lo[k + 1] / m.hi[0], m.hi[k + 1] / m.lo[0], m.hi[k + 1] / m.hi[0]];
        let (l, h) = ends.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), &e| (l.min(e), h.max(e)));
        assert!(l + m.about[k] <= 0.0 && 0.0 <= h + m.about[k] && h - l < 0.2, "{k}: {l} {h}");
    }
}

fn view_of(src: &str) -> (ModelView, u32) {
    let d = doc(src);
    let f = match d.def("f").unwrap() {
        ink::lang::Value::Field(f, _) => *f,
        _ => panic!("f is a field"),
    };
    (default_view(d), f)
}

#[test]
fn a_views_answers_are_kept_by_the_scope_they_were_found_over() {
    let width = |v: &mut ink::view::ModelView, f: u32| v.bounds(f).unwrap().1[0];
    let (mut v, f) = view_of("(param p 1) (def delta (- (+ p 10000000000000000) 10000000000000000)) (def f (box (+ 2 (* 20 delta)) 2 2))");
    let point = width(&mut v, f);
    let ranged = v.at_point(Ctx { p_spans: ParamSpans::new([(0, (1.0, 1.0))]), ..v.ctx.clone() }, |v| width(v, f));
    assert!(point < 1.2 && ranged >= 11.0 && width(&mut v, f) == point, "{point} {ranged}");
    let (mut v, f) = view_of("(param p 2) (def f (box p 2 2))");
    v.set_param_spans(&[(0, (2.0, 22.0))]).unwrap();
    let mass = |v: &mut ink::view::ModelView| v.moments(f, None, Some(0.5)).unwrap().sums[0];
    let short = mass(&mut v);
    let long = v.at_point(Ctx { params: vec![22.0], ..v.ctx.clone() }, |v| mass(v));
    assert!((short / 8.0 - 1.0).abs() < 0.05 && (long / 88.0 - 1.0).abs() < 0.05 && mass(&mut v) == short, "{short} {long}");
    let (mut v, f) = view_of("(param p 0) (def f (box 2 2 2)) (def rho (+ 1 (* 9 p)))");
    let rho = match v.doc.def("rho").unwrap() {
        ink::lang::Value::Field(f, _) => *f,
        _ => panic!("rho is a field"),
    };
    let weigh = |v: &mut ink::view::ModelView| v.moments(f, Some(rho), Some(0.5)).unwrap().sums[0];
    let light = weigh(&mut v);
    let heavy = v.at_point(Ctx::new(0.0, vec![1.0]), |v| weigh(v));
    assert!((heavy / light - 10.0).abs() < 0.001 && weigh(&mut v) == light, "{light} {heavy}");
}

#[test]
fn a_value_is_taken_in_floats_by_the_params_it_reads_alone() {
    let mut src = "(param p 1) ".to_string();
    for k in 1..=64 {
        src += &format!("(param q{k} 0) ");
    }
    src += "(def delta (- (+ p 10000000000000000) 10000000000000000)) (def f (box (+ 2 (* 20 delta)) 2 2))";
    let width = |ranged: Option<u32>| {
        let (mut v, f) = view_of(&src);
        let spans = ParamSpans::new(ranged.map(|k| (k, (v.ctx.params[k as usize], v.ctx.params[k as usize]))));
        v.at_point(Ctx { p_spans: spans, ..v.ctx.clone() }, |v| v.bounds(f).unwrap().1[0])
    };
    let (none, other, own) = (width(None), width(Some(64)), width(Some(0)));
    assert!(none < 1.2 && other == none && own >= 11.0, "{none} {other} {own}");
}

struct Lcg(u64);
impl Lcg {
    fn next(&mut self) -> f64 {
        self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }
    fn range(&mut self, lo: f64, hi: f64) -> f64 {
        lo + (hi - lo) * self.next()
    }
}

const ZOO: &[&str] = &[
    "(sphere 10)",
    "(rotate-z (rotate-x (box 20 30 10) 30) 20)",
    "(shell (gyroid 7) 1)",
    "(smooth-union (sphere 6) (move (box 8 8 8) 5 0 0) 2)",
    "(twist-z (box 10 4 30) 6)",
    "(repeat-x (cylinder-z 2 10) 7)",
    "(torus-z 10 3)",
    "(select (- z 1) (sphere 8) (box 12 12 12))",
    "(+ (atan2 y x) (pow (abs x) 1.5) (exp (* -0.1 (square z))) (ln (+ 1 (abs y))) (tan (* 0.1 x)) (floor (* 0.3 y)))",
    "(/ (- (sqrt (+ (square x) (square y))) 5) (+ 2 (cos z)))",
    "(pow y 3)",
    "(atan (* x y))",
    "(grid-bake (subtract (box 20 30 10) (cylinder-z 5 20)) (res 0.7))",
    "(move (rotate-z (grid-bake (torus-z 8 2) (res 0.5)) 30) 3 -2 1)",
];

#[test]
fn checks_report_what_fails_where_it_is_built() {
    let failures = |d: ink::lang::Doc| {
        let v = default_view(d);
        v.doc.check_failures(&v.ctx, v.accuracy(), &[])
    };
    let w = failures(doc("(fn plate (h) (check (value h >= 2) (box 10 10 h))) (param th 1) (body p (shape (plate th))) (body q (shape (move (plate th) 20 0 0)))"));
    assert!(w.len() == 1 && w[0].contains("check (value h >= 2) fails: 1 >= 2 is false") && w[0].contains("plate (test:"), "{w:?}");
    let w = failures(doc("(param h 1) (body p (shape (check (value h > 2) (check (value h >= 2) (box 10 10 h)))))"));
    assert!(w.len() == 2 && w.iter().any(|w| w.contains("h > 2")) && w.iter().any(|w| w.contains("h >= 2")), "{w:?}");
    let dir = crate::common::Scratch::new("check");
    std::fs::write(dir.join("lib.ink"), "(import \"std\") (param r 0.5) (def ball (check (value r <= 1) (sphere r))) (body b (shape (move ball 5 0 0)))").unwrap();
    std::fs::write(dir.join("main.ink"), "(import \"lib.ink\" as L) (body mine (shape (move L.ball 3 0 0)))").unwrap();
    let load = |f: &str, r: f64| {
        let params = [(if f == "lib.ink" { "r" } else { "L.r" }.to_string(), r.into())];
        let d = ink::load_str_with(&std::fs::read_to_string(dir.join(f)).unwrap(), f, &dir, &params).unwrap();
        let ctx = d.ctx(&params, 0.0).unwrap();
        let v = ink::view::ModelView::new(d, ctx);
        v.doc.check_failures(&v.ctx, v.accuracy(), &[])
    };
    assert_eq!(load("main.ink", 0.5), Vec::<String>::new());
    let w = load("main.ink", 2.0);
    assert!(w.len() == 1 && w[0].contains("lib.ink:1 (def ball") && w[0].contains("L.r = 2"), "{w:?}");
    assert_eq!(load("lib.ink", 2.0).len(), 1);
}

fn tape_of(src: &str) -> (Doc, Tape) {
    let d = doc(&format!("(def f {src})"));
    let ink::lang::Value::Field(f, _) = d.def("f").unwrap().clone() else { panic!() };
    let t = Tape::new(&d.g, f);
    (d, t)
}

#[test]
fn built_in_functions_are_values() {
    let v = |src: &str, p: [f64; 3]| {
        let (d, t) = tape_of(src);
        eval_point(&t, &Ctx::new(0.0, d.params.iter().map(|p| p.default).collect()), p)
    };
    let squares = "(vec (vec (vec -1 -1) (vec 1 -1) (vec 1 1) (vec -1 1)) (vec (vec 4 -1) (vec 6 -1) (vec 6 1) (vec 4 1)))";
    assert_eq!(v(&format!("(reduce min (map polygon {squares}))"), [5.0, 0.0, 0.0]), -1.0);
    assert_eq!(v(&format!("(apply min (map polygon {squares}))"), [0.0, 0.0, 0.0]), -1.0);
    assert_eq!(v("(apply + (map len (vec (vec 1 2) (vec 3))))", [0.0; 3]), 3.0);
    assert_eq!(v("(fold (lambda (a f) (+ a (f 4))) 0 (vec square (lambda (u) (nth (vec 7 u) 1))))", [0.0; 3]), 20.0);
    let e = ink::load_str("(import \"std\") (def v (map if (vec 1) (vec 2) (vec 3)))", "test", Path::new(ROOT)).err().unwrap();
    assert!(e.message.contains("'if' is a form, not a function") && e.hint.as_deref().unwrap_or("").contains("(lambda"), "{e:?}");
}

#[test]
fn intervals_are_sound_and_simplification_is_exact() {
    let ctx = Ctx::new(0.0, vec![]);
    let mut rng = Lcg(7);
    for src in ZOO {
        let (_d, tape) = tape_of(src);
        for _ in 0..300 {
            let c = [rng.range(-20.0, 20.0), rng.range(-20.0, 20.0), rng.range(-20.0, 20.0)];
            let s = rng.range(0.01, 8.0);
            let b = [I::new(c[0] - s, c[0] + s), I::new(c[1] - s, c[1] + s), I::new(c[2] - s, c[2] + s)];
            let mut ch = vec![0u8; tape.len()];
            let r = eval_interval(&tape, &ctx, b, Some(&mut ch));
            let simple = tape.simplify(&ch);
            let pts: Vec<[f64; 3]> = (0..64).map(|_| [rng.range(b[0].lo, b[0].hi), rng.range(b[1].lo, b[1].hi), rng.range(b[2].lo, b[2].hi)]).collect();
            let (mut full, mut simp) = (Vec::new(), Vec::new());
            eval_points(&tape, &ctx, &pts, &mut full);
            eval_points(&simple, &ctx, &pts, &mut simp);
            for ((p, f), g) in pts.iter().zip(&full).zip(&simp) {
                if f.is_nan() {
                    continue;
                }
                let tol = 1e-9 * (1.0 + f.abs());
                assert!(r.lo - tol <= *f && *f <= r.hi + tol, "{src}: f({p:?}) = {f} outside [{}, {}]", r.lo, r.hi);
                assert!(f == g || (f - g).abs() <= tol, "{src}: simplified tape differs at {p:?}: {f} vs {g}");
            }
        }
    }
}

#[test]
fn a_promised_field_is_bounded_from_its_centre() {
    let m = "(- (+ z 0.5) z)";
    let (_d, tape) = tape_of(&format!("(move (rotate-z (lipschitz 1 (* (- x 3) (/ {m} (sqrt (square {m}))))) 30) 1 2 0)"));
    let ctx = Ctx::new(0.0, vec![]);
    let mut rng = Lcg(11);
    for _ in 0..300 {
        let c = [rng.range(-20.0, 20.0), rng.range(-20.0, 20.0), rng.range(-20.0, 20.0)];
        let s = rng.range(0.01, 8.0);
        let b = c.map(|c| I::new(c - s, c + s));
        let r = eval_interval(&tape, &ctx, b, None);
        assert!(r.hi - r.lo <= 5.0 * s, "[{}, {}] over a box {s} across from {c:?}", r.lo, r.hi);
        for _ in 0..16 {
            let p = [rng.range(b[0].lo, b[0].hi), rng.range(b[1].lo, b[1].hi), rng.range(b[2].lo, b[2].hi)];
            let f = eval_point(&tape, &ctx, p);
            assert!(r.contains(f), "f({p:?}) = {f} outside [{}, {}]", r.lo, r.hi);
        }
    }
}

#[test]
fn a_promise_whose_constants_are_not_real_bounds_nothing() {
    use ink::graph::{BinOp, Graph, Var};
    let fields = |g: &mut Graph| {
        let (x, p) = (g.var(Var::X), g.var(Var::Param(0)));
        let q = g.bin(BinOp::Div, p, p);
        let small = g.constant(0.001);
        let k = g.add(small, q);
        let half = g.constant(0.5);
        let f = g.mul(half, x);
        let in_k = g.lipschitz(f, k);
        let f = g.bin(BinOp::Div, x, k);
        let one = g.constant(1.0);
        let in_f = g.lipschitz(f, one);
        [in_k, in_f]
    };
    let mut g = Graph::default();
    let ctx = Ctx::new(0.0, vec![0.0]);
    let b = [I::new(-1.0, 1.0), I::point(0.0), I::point(0.0)];
    for f in fields(&mut g) {
        let t = Tape::new(&g, f);
        let (v, at) = (eval_interval(&t, &ctx, b, None), eval_point(&t, &ctx, [1.0, 0.0, 0.0]));
        assert!(v.contains(at), "[{}, {}] excludes f(1, 0, 0) = {at}", v.lo, v.hi);
    }
}

#[test]
fn every_undefined_case_voids_a_promise() {
    use ink::graph::{BinOp, Graph, UnOp, Var, undefined_bin, undefined_un};
    assert!(UnOp::ALL.iter().enumerate().all(|(i, op)| op.index() == i));
    assert!(BinOp::ALL.iter().enumerate().all(|(i, op)| op.index() == i));
    let inf = f64::INFINITY;
    let un = |op: UnOp| match op {
        UnOp::Ln => Some(-1.0),
        UnOp::Sin | UnOp::Cos | UnOp::Tan => Some(inf),
        UnOp::Neg | UnOp::Abs | UnOp::Sqrt | UnOp::Square | UnOp::Exp | UnOp::Floor | UnOp::Rad | UnOp::Deg => None,
    };
    let bin = |op: BinOp| match op {
        BinOp::Div => Some([1.0, 0.0]),
        BinOp::Add => Some([inf, -inf]),
        BinOp::Sub => Some([inf, inf]),
        BinOp::Mul => Some([0.0, inf]),
        BinOp::Pow => Some([-1.0, 0.5]),
        BinOp::Min | BinOp::Max | BinOp::Atan2 | BinOp::Emax => None,
    };
    let cases = UnOp::ALL
        .iter()
        .filter_map(|&op| un(op).map(|a| (format!("{op:?}"), [a, 0.0], Some(op), None)))
        .chain(BinOp::ALL.iter().filter_map(|&op| bin(op).map(|ab| (format!("{op:?}"), ab, None, Some(op)))));
    for (name, [a, b], u, o) in cases {
        assert!(u.is_some_and(|op| undefined_un(op, a).is_some()) || o.is_some_and(|op| undefined_bin(op, a, b).is_some()), "{name}");
        let mut g = Graph::default();
        let (x, p, q) = (g.var(Var::X), g.var(Var::Param(0)), g.var(Var::Param(1)));
        let c = match (u, o) {
            (Some(op), _) => g.un(op, p),
            (_, Some(op)) => g.bin(op, p, q),
            _ => unreachable!(),
        };
        let small = g.constant(0.001);
        let k = g.add(small, c);
        let half = g.constant(0.5);
        let f = g.mul(half, x);
        let f = g.lipschitz(f, k);
        let t = Tape::new(&g, f);
        let ctx = Ctx::new(0.0, vec![a, b]);
        let v = eval_interval(&t, &ctx, [I::new(-1.0, 1.0), I::point(0.0), I::point(0.0)], None);
        let at = eval_point(&t, &ctx, [1.0, 0.0, 0.0]);
        assert!(v.contains(at), "{name}: [{}, {}] excludes f(1, 0, 0) = {at}", v.lo, v.hi);
    }
}

#[test]
fn a_promise_reads_the_branch_a_select_takes() {
    use ink::graph::{BinOp, Graph, UnOp, Var};
    let mut g = Graph::default();
    let (x, p) = (g.var(Var::X), g.var(Var::Param(0)));
    let minus = g.constant(-1.0);
    let s = g.select(p, x, minus);
    let q = g.un(UnOp::Ln, s);
    let small = g.constant(0.001);
    let d = g.add(small, q);
    let f = g.bin(BinOp::Div, x, d);
    let one = g.constant(1.0);
    let f = g.lipschitz(f, one);
    let t = Tape::new(&g, f);
    let ctx = Ctx::new(0.0, vec![1.0]);
    let b = [I::new(-1.0, 1.0), I::point(0.0), I::point(0.0)];
    let at = eval_point(&t, &ctx, [1.0, 0.0, 0.0]);
    let mut ranged = ctx.clone();
    ranged.p_spans = ParamSpans::new([(0, (1.0, 2.0))]);
    for (how, v) in
        [("plain", eval_interval(&t, &ctx, b, None)), ("ranged", eval_interval_scope(&t, &ranged, b, None)), ("linear", eval_interval_linear(&t, &ctx, &Region::Box(b), None))]
    {
        assert!(v.contains(at), "{how}: [{}, {}] excludes f(1, 0, 0) = {at}", v.lo, v.hi);
    }
}

#[test]
fn a_frames_value_is_0_wherever_it_is_bounded() {
    use ink::graph::{Graph, UnOp, Var};
    let mut g = Graph::default();
    let x = g.var(Var::X);
    let quarter = g.constant(0.25);
    let sx = g.un(UnOp::Sin, x);
    let f = g.mul(quarter, sx);
    let one = g.constant(1.0);
    let f = g.lipschitz(f, one);
    let d = g.derivative(f, Var::X);
    let t = Tape::new(&g, d);
    let ctx = Ctx::new(0.0, vec![]);
    let b = [I::new(-1.0, 1.0), I::point(0.0), I::point(0.0)];
    let fr = t.ssa.iter().position(|i| matches!(i.op, ink::tape::Op::Frame)).expect("a frame");
    let every = eval_interval_scope_every(&t, &ctx, &Inputs::default(), b, false);
    assert!(every.v[fr] == I::point(0.0), "the frame's slot holds [{}, {}]", every.v[fr].lo, every.v[fr].hi);
}

#[test]
fn a_promised_bound_reads_each_context() {
    use ink::graph::{BinOp, Graph, UnOp, Var};
    let mut g = Graph::default();
    let (x, z, p, time) = (g.var(Var::X), g.var(Var::Z), g.var(Var::Param(0)), g.var(Var::T));
    let half = g.constant(0.5);
    let zh = g.add(z, half);
    let gap = g.sub(zh, z);
    let sq = g.un(UnOp::Square, gap);
    let len = g.un(UnOp::Sqrt, sq);
    let unit = g.bin(BinOp::Div, gap, len);
    let off = g.add(p, time);
    let delta = g.sub(x, off);
    let f = g.mul(delta, unit);
    let one = g.constant(1.0);
    let f = g.lipschitz(f, one);
    let t = Tape::new(&g, f);
    let b = [I::new(-1.0, 1.0); 3];
    for k in 0..20 {
        let ctx = Ctx::new(k as f64, vec![2.0 * k as f64]);
        let v = eval_interval(&t, &ctx, b, None);
        for x in [-1.0, 0.0, 1.0] {
            let at = eval_point(&t, &ctx, [x, 0.0, 0.0]);
            assert!(v.contains(at), "at t = {k}: [{}, {}] excludes {at}", v.lo, v.hi);
        }
    }
    let mut ctx = Ctx::new(0.0, vec![0.0]);
    ctx.t_span = Some((-5.0, 7.0));
    ctx.p_spans = ParamSpans::new([(0, (-9.0, 11.0))]);
    let v = eval_interval(&t, &ctx, b, None);
    assert!(v.contains(-19.0) && v.contains(15.0), "over the spans: [{}, {}]", v.lo, v.hi);
}

#[test]
fn span_bounds_are_sound_and_first_order() {
    let mut fields: Vec<String> =
        ZOO.iter().map(|s| format!("(move (rotate-z (rotate-x {s} (* 50 (/ t 1s))) (* 90 (/ t 1s))) (* 3 (sin (* 4 (/ t 1s)))) 0 (* 2 (/ t 1s)))")).collect();
    fields.extend(
        [
            "(+ (sphere 5) (floor (* 7 (/ t 1s))))",
            "(select (- (/ t 1s) 0.37) (sphere 8) (move (box 6 6 6) 4 0 0))",
            "(/ (sphere 5) (- (/ t 1s) 0.5))",
            "(atan2 (- (/ t 1s) 0.5) (- (* 0.1 x) 1))",
            "(rotate-z (extrude-z (involute-gear-2d 18 1.5 20 0.05) -5 5) (* 20 (/ t 1s)))",
            "(* (sqrt (abs (- (/ t 1s) 0.5))) (sphere 4))",
            "(max (sphere 4) (- (* 3 (/ t 1s)) x) (abs (- y (* 10 (/ t 1s)))))",
            "(pow (- (/ t 1s) 0.3) (+ 2 (* 0.1 z)))",
            "(+ (tan (* 3 (/ t 1s))) (ln (abs (- (/ t 1s) 0.6))) (exp (/ t 1s)) (atan (* (/ t 1s) y)))",
            "(rotate-z (repeat-polar (move (box 4 2 2) 10 0 0) 12) (* 90 (/ t 1s)))",
            "(rotate-z (repeat-polar (move (repeat-polar (move (box 2 1 1) 4 0 0) 6) 9 0 0) 8) (* 45 (/ t 1s)))",
            "(rotate-z (extrude-z (gt-pulley-teeth-2d 20 2 0) -3 3) (* 360 (/ t 1s)))",
            "(move (repeat-x (sphere 2) 10) (* 13 (/ t 1s)) 0 0)",
            "(+ (atan2 (- y (* 3 (/ t 1s))) (- x 2)) (* 0.1 (floor (+ x (* 5 (/ t 1s))))))",
            "(max (move (cylinder-z 3 10) (* 9 (/ t 1s)) 0 0) (neg (move (cylinder-z 3.1 10) (* 9 (/ t 1s)) 0 0)))",
            "(min (rotate-z (move (sphere 2) 4 0 0) (* 200 (/ t 1s))) (neg (rotate-z (move (sphere 2.2) 4 0 0) (* 200 (/ t 1s)))))",
            "(- (* (- x (* 3 (/ t 1s))) (+ y (sin (* 5 (/ t 1s))))) (/ (+ z 1) (+ 3 (cos (* 2 (/ t 1s))))))",
            "(max (sqrt (+ (square (- x (* 4 (cos (* 6 (/ t 1s)))))) (square (- y (* 4 (sin (* 6 (/ t 1s)))))))) (- (abs z) (* (/ t 1s) (/ t 1s))))",
            "(emax (- x (* 2 (/ t 1s))) (- y (/ t 1s)) (- (* 0.5 z) (exp (* 0.3 (/ t 1s)))))",
        ]
        .map(String::from),
    );
    let mut rng = Lcg(23);
    for src in &fields {
        let (_d, tape) = tape_of(src);
        for _ in 0..150 {
            let c = [rng.range(-12.0, 12.0), rng.range(-12.0, 12.0), rng.range(-12.0, 12.0)];
            let s = rng.range(0.01, 4.0);
            let b = c.map(|v| I::new(v - s, v + s));
            let t0 = rng.range(-0.2, 1.0);
            let len = match rng.next() {
                x if x < 0.1 => 0.0,
                x if x < 0.3 => 1.0,
                _ => rng.range(1e-3, 0.3),
            };
            let span = (t0, t0 + len);
            let mid = 0.5 * (span.0 + span.1);
            let ctx = Ctx { t_span: Some(span), ..Ctx::new(if rng.next() < 0.2 { span.1 + 0.4 } else { mid }, vec![]) };
            let mut ch = vec![0u8; tape.len()];
            let r = eval_interval_scope(&tape, &ctx, b, Some(&mut ch));
            let (rt, rate) = eval_interval_rates(&tape, &ctx, b, &Inputs { t: true, params: Vec::new() });
            let lower = [centred_lower_max(&[(&tape, 0.0)], &ctx, b).unwrap_or(f64::NEG_INFINITY)];
            let mut last = [0.0; 3];
            let simple = tape.simplify(&ch);
            for k in 0..96 {
                let p = if k % 24 == 0 { b.map(|x| rng.range(x.lo, x.hi)) } else { [0.0; 3] };
                let p = if k % 24 == 0 {
                    last = p;
                    p
                } else {
                    last
                };
                let t = match k % 24 {
                    0 => span.0,
                    1 => span.1,
                    2 => mid,
                    j => span.0 + (span.1 - span.0) * (j - 2) as f64 / 21.0,
                };
                let at = Ctx::new(t, vec![]);
                let (f, g) = (eval_point(&tape, &at, p), eval_point(&simple, &at, p));
                if f.is_nan() {
                    continue;
                }
                let tol = 1e-9 * (1.0 + f.abs());
                assert!(r.lo - tol <= f && f <= r.hi + tol, "{src}: f({p:?}, t {t}) = {f} outside [{}, {}] over {span:?}", r.lo, r.hi);
                assert!(rt.lo - tol <= f && f <= rt.hi + tol, "{src}: f({p:?}, t {t}) = {f} outside first order [{}, {}] over {span:?}", rt.lo, rt.hi);
                assert!(lower.iter().all(|&lo| lo <= f + tol), "{src}: centred lower bounds {lower:?} above f({p:?}, t {t}) = {f} over {span:?}");
                assert!(f == g || (f - g).abs() <= tol, "{src}: simplified tape differs at {p:?}, t {t}: {f} vs {g}");
                let dt = eval_dual(&tape, &at, p)[4];
                let rtol = 1e-9 * (1.0 + dt.abs());
                assert!(!dt.is_finite() || rate[0].lo - rtol <= dt && dt <= rate[0].hi + rtol, "{src}: d/dt at {p:?}, t {t} = {dt} outside rates {:?} over {span:?}", rate[0]);
            }
        }
    }
    let (_d, tape) = tape_of("(rotate-z (cylinder-z 3.1 100) (* 360 (/ t 1s)))");
    let b = [I::new(3.0, 3.05), I::new(0.0, 0.05), I::new(0.0, 0.05)];
    let ctx = Ctx { t_span: Some((0.3, 0.31)), ..Ctx::new(0.305, vec![]) };
    let (r, plain) = (eval_interval_rates(&tape, &ctx, b, &Inputs { t: true, params: Vec::new() }).0, eval_interval(&tape, &ctx, b, None));
    assert!(plain.hi > 0.0 && r.hi < 0.0 && r.hi - r.lo < 0.1, "[{}, {}], plain [{}, {}]", r.lo, r.hi, plain.lo, plain.hi);
}

#[test]
fn scope_bounds_are_sound_and_first_order_in_params() {
    let mut fields: Vec<String> = ZOO.iter().map(|s| format!("(move (rotate-z (rotate-x {s} (* 50 p)) (* 90 (+ q (/ t 1s)))) (* 3 (sin (* 4 p))) q (* 2 p q))")).collect();
    fields.extend(
        [
            "(+ (sphere 5) (floor (* 7 p)))",
            "(select (- p 0.37) (sphere 8) (move (box 6 6 6) 4 0 0))",
            "(move (box 2 2 2) (select (- p 0.37) 0 3) 0 0)",
            "(/ (sphere 5) (- p 0.5))",
            "(* (- p 0.5) (/ 1 (- p 0.5)))",
            "(atan2 (- p 0.5) (- (* 0.1 x) 1))",
            "(* (sqrt (abs (- p 0.5))) (sphere 4))",
            "(pow (- p 0.3) (+ 2 (* 0.1 z)))",
            "(+ (tan (* 3 p)) (ln (abs (- q 0.6))) (exp p) (atan (* p y)))",
            "(max (lipschitz 1 (- x (* 1000 p))) (move (box 1 1 1) 5.5 0 0))",
            "(max (move (box (+ 10 p) 10 10) (/ (+ 10 p) 2) 0 0) (move (box (+ 10 q) 10 10) (+ 10 p (/ (+ 10 q) 2)) 0 0))",
            "(max (cylinder-z (+ 4 p) 10) (neg (cylinder-z (+ 4.05 p) 12)))",
            "(max (move (sphere 3) (* 10 p) 0 0) (neg (move (sphere 3.5) (+ (* 10 p) (* 0.1 q)) 0 0)))",
            "(move (grid-bake (torus-z 8 2) (res 0.5)) (* 4 p) q 0)",
            "(rotate-z (repeat-polar (move (box 4 2 2) 10 0 0) 12) (* 90 (+ p q)))",
            "(rotate-z (repeat-polar (move (repeat-polar (move (box 2 1 1) 4 0 0) 6) 9 0 0) 8) (* 45 p))",
            "(rotate-z (extrude-z (gt-pulley-teeth-2d 20 2 0) -3 3) (* 360 p))",
            "(move (repeat-x (sphere 2) 10) (* 13 p) q 0)",
            "(repeat-polar (move (rotate-x (box 4 2 2) (* 40 p)) 10 (* 3 q) 0) 12)",
            "(- (sqrt (+ (square (- x (* 3 q) (/ t 1s))) (square y))) (* 2 p))",
            "(* (sqrt (abs (- q 0.5))) (+ (sphere 4) p))",
        ]
        .map(String::from),
    );
    let mut rng = Lcg(29);
    for src in &fields {
        let d = doc(&format!("(param p 0) (param q 0) (def f {src})"));
        let ink::lang::Value::Field(f, _) = d.def("f").unwrap().clone() else { panic!() };
        let tape = Tape::new(&d.g, f);
        let (kp, kq) = (d.param_index("p").unwrap() as u32, d.param_index("q").unwrap() as u32);
        for _ in 0..150 {
            let c = [rng.range(-12.0, 12.0), rng.range(-12.0, 12.0), rng.range(-12.0, 12.0)];
            let s = rng.range(0.01, 4.0);
            let b = c.map(|v| I::new(v - s, v + s));
            let span = |rng: &mut Lcg| {
                let a = rng.range(-0.2, 1.0);
                let len = match rng.next() {
                    x if x < 0.1 => 0.0,
                    x if x < 0.3 => 1.0,
                    _ => rng.range(1e-3, 0.3),
                };
                (a, a + len)
            };
            let (sp, sq) = (span(&mut rng), span(&mut rng));
            let st = (rng.next() < 0.3).then(|| span(&mut rng));
            let mut params = vec![0.0; d.params.len()];
            params[kp as usize] = span_mid(sp);
            params[kq as usize] = span_mid(sq);
            let ctx = Ctx { t_span: st, p_spans: ParamSpans::new([(kp, sp), (kq, sq)]), ..Ctx::new(st.map_or(0.0, span_mid), params) };
            let mut ch = vec![0u8; tape.len()];
            let r = eval_interval_scope(&tape, &ctx, b, Some(&mut ch));
            let inputs = Inputs { t: st.is_some(), ..Inputs::of([&tape], &ctx) };
            let (rt, rates) = eval_interval_rates(&tape, &ctx, b, &inputs);
            let lower = [centred_lower_max(&[(&tape, 0.0)], &ctx, b).unwrap_or(f64::NEG_INFINITY)];
            let simple = tape.simplify(&ch);
            let at_end = |rng: &mut Lcg, s: (f64, f64), k: usize| match k % 4 {
                0 => s.0,
                1 => s.1,
                2 => span_mid(s),
                _ => rng.range(s.0, s.1),
            };
            for k in 0..96 {
                let pt = b.map(|x| rng.range(x.lo, x.hi));
                let t = st.map_or(0.0, |s| at_end(&mut rng, s, k / 4));
                let mut vals = ctx.params.clone();
                vals[kp as usize] = at_end(&mut rng, sp, k);
                vals[kq as usize] = at_end(&mut rng, sq, k / 2);
                let at = Ctx::new(t, vals);
                let (v, g) = (eval_point(&tape, &at, pt), eval_point(&simple, &at, pt));
                if v.is_nan() {
                    continue;
                }
                let tol = 1e-9 * (1.0 + v.abs());
                assert!(r.lo - tol <= v && v <= r.hi + tol, "{src}: f({pt:?}, {:?}, t {t}) = {v} outside [{}, {}] over {sp:?} {sq:?} {st:?}", at.params, r.lo, r.hi);
                assert!(
                    rt.lo - tol <= v && v <= rt.hi + tol,
                    "{src}: f({pt:?}, {:?}, t {t}) = {v} outside first order in t [{}, {}] over {sp:?} {sq:?} {st:?}",
                    at.params,
                    rt.lo,
                    rt.hi
                );
                assert!(lower.iter().all(|&lo| lo <= v + tol), "{src}: centred lower bounds {lower:?} above f({pt:?}, {:?}) = {v} over {sp:?} {sq:?} {st:?}", at.params);
                assert!(v == g || (v - g).abs() <= tol, "{src}: simplified tape differs at {pt:?}, {:?}: {v} vs {g}", at.params);
                let dual = eval_dual(&tape, &at, pt);
                let along = inputs.t.then_some(4).into_iter().chain(inputs.params.iter().map(|&k| 5 + k as usize));
                for (j, x) in along.enumerate() {
                    let (dx, rtol) = (dual[x], 1e-9 * (1.0 + dual[x].abs()));
                    assert!(
                        !dx.is_finite() || rates[j].lo - rtol <= dx && dx <= rates[j].hi + rtol,
                        "{src}: rate {j} at {pt:?}, {:?}, t {t} = {dx} outside {:?}",
                        at.params,
                        rates[j]
                    );
                }
            }
        }
    }
}

#[test]
fn a_rate_along_an_input_nothing_moves_along_is_zero_beside_an_unbounded_one() {
    let d = doc("(param p 8) (param q 0) (def f (- (sqrt (+ (square (- (* (cos q) y) (* (sin q) z))) (square (+ (* (sin q) y) (* (cos q) z))))) (/ p 2)))");
    let ink::lang::Value::Field(f, _) = d.def("f").unwrap().clone() else { panic!() };
    let tape = Tape::new(&d.g, f);
    let (kp, kq) = (d.param_index("p").unwrap() as u32, d.param_index("q").unwrap() as u32);
    let mut params = vec![0.0; d.params.len()];
    params[kp as usize] = 8.018;
    let ctx = Ctx { p_spans: ParamSpans::new([(kp, (8.0, 8.036)), (kq, (0.0, 1.0))]), ..Ctx::new(0.0, params) };
    let b = [I::new(-1.0, 1.0); 3];
    let (_, d) = eval_interval_rates(&tape, &ctx, b, &Inputs { t: false, params: vec![kp, kq] });
    assert!(d[0].contains(-0.5) && d[0].hi - d[0].lo < 1e-12, "along p: {d:?}");
    assert!(!(d[1].lo.is_finite() && d[1].hi.is_finite()), "along q: {d:?}");
}

#[test]
fn inputs_past_the_first_eight_stay_ranged() {
    let names: Vec<String> = (0..10).map(|k| format!("p{k}")).collect();
    let params: String = names.iter().map(|n| format!("(param {n} 0)")).collect();
    let sum = format!("(+ (/ t 1s) {})", names.join(" "));
    for src in [sum.clone(), format!("(max (+ x {sum}) (- 1 x))")] {
        let d = doc(&format!("{params} (def f {src})"));
        let ink::lang::Value::Field(f, _) = d.def("f").unwrap().clone() else { panic!() };
        let tape = Tape::new(&d.g, f);
        let ks: Vec<usize> = names.iter().map(|n| d.param_index(n).unwrap()).collect();
        let ctx = Ctx { t_span: Some((-1.0, 1.0)), p_spans: ParamSpans::new(ks.iter().map(|&k| (k as u32, (-1.0, 1.0)))), ..Ctx::new(0.0, vec![0.0; d.params.len()]) };
        assert_eq!(Inputs::of([&tape], &ctx).len(), MAX_INPUTS);
        let b = [I::new(-1.0, 1.0); 3];
        let r = eval_interval_scope(&tape, &ctx, b, None);
        let lower = centred_lower_max(&[(&tape, 0.0)], &ctx, b).unwrap();
        for bits in 0..1u32 << 11 {
            let end = |j: u32| if bits & (1 << j) == 0 { -1.0 } else { 1.0 };
            let mut vals = ctx.params.clone();
            for (j, &k) in ks.iter().enumerate() {
                vals[k] = end(j as u32 + 1);
            }
            let v = eval_point(&tape, &Ctx::new(end(0), vals.clone()), [0.25; 3]);
            assert!(r.lo <= v && v <= r.hi && lower <= v, "{src}: f at {vals:?}, t {} = {v}, bounds {r:?}, centred {lower}", end(0));
        }
    }
}

#[test]
fn faces_one_param_moves_together_are_bounded_tight() {
    let d = doc("(param a 10) (def blocks (max (move (box a 10 10) (/ a 2) 0 0) (move (box 10 10 10) (+ a 5) 0 0)))");
    let ink::lang::Value::Field(f, _) = d.def("blocks").unwrap().clone() else { panic!() };
    let tape = Tape::new(&d.g, f);
    let k = d.param_index("a").unwrap() as u32;
    let ctx = Ctx { p_spans: ParamSpans::new([(k, (9.9, 10.1))]), ..Ctx::new(0.0, vec![10.0]) };
    for x0 in [9.88, 9.95, 9.99, 10.05] {
        let b = [I::new(x0, x0 + 0.04), I::new(1.0, 1.04), I::new(-2.0, -1.96)];
        let plain = eval_interval(&tape, &ctx, b, None);
        let lo = centred_lower_max(&[(&tape, 0.0)], &ctx, b).unwrap();
        assert!(plain.lo < -0.01 && lo > -1e-12 && lo <= 0.0, "x {x0}: plain {plain:?}, centred {lo}");
    }
    let d = doc("(param a 10) (def block (move (box a 10 10) (/ a 2) 0 0))");
    let ink::lang::Value::Field(f, _) = d.def("block").unwrap().clone() else { panic!() };
    let tape = Tape::new(&d.g, f);
    let b = [I::new(-0.06, -0.02), I::new(1.0, 1.04), I::new(-2.0, -1.96)];
    let (plain, r) = (eval_interval(&tape, &ctx, b, None), eval_interval_scope(&tape, &ctx, b, None));
    assert!(plain.lo < 0.0 && (r.lo - 0.02).abs() < 1e-12 && (r.hi - 0.06).abs() < 1e-12, "plain {plain:?}, first order {r:?}");
}

#[test]
fn a_floor_forks_at_its_integers() {
    use ink::graph::{BinOp, Graph, UnOp, Var};
    let mut g = Graph::new();
    let (t, z) = (g.var(Var::T), g.var(Var::Z));
    let nt = g.un(UnOp::Neg, t);
    let zero = g.add(t, nt);
    let m = g.min(z, zero);
    let n = g.un(UnOp::Neg, m);
    let n2 = g.add(n, n);
    let f = g.un(UnOp::Floor, n2);
    let c = g.constant(-1.0);
    let out = g.bin(BinOp::Atan2, f, c);
    let tape = Tape::new(&g, out);
    let b = [I::new(0.85, 1.14), I::new(-0.76, -0.43), I::new(-0.71, 0.24)];
    let ctx = Ctx { t_span: Some((0.47, 0.63)), ..Ctx::new(0.55, vec![]) };
    let r = eval_interval_scope(&tape, &ctx, b, None);
    assert!(r.lo <= 3.0 * PI / 4.0 && PI <= r.hi, "{r:?}");
}

#[test]
fn a_grid_face_a_hair_inside_a_span_is_a_jump() {
    use ink::graph::{Graph, Node, Var};
    use ink::grid::GridData;
    let layer = [0.0f32, 0.0, 1.0];
    let data = GridData::new([-1.0, 0.0, 0.0], 1.0, [3, 2, 2], layer.repeat(4));
    let mut g = Graph::new();
    let (t, c) = (g.var(Var::T), g.constant(0.5));
    g.grids.push(Arc::new(data));
    g.nodes.push(Node::Grid(0, 1, [t, c, c]));
    let tape = Tape::new(&g, (g.nodes.len() - 1) as u32);
    let span = (-(2f64.powi(-54)), 0.25);
    let ctx = Ctx { t_span: Some(span), ..Ctx::new(0.125, vec![]) };
    let r = eval_interval_rates(&tape, &ctx, [I::point(0.0); 3], &Inputs { t: true, params: Vec::new() }).0;
    assert!(r.contains(0.0) && r.contains(1.0), "[{}, {}]", r.lo, r.hi);
}

#[test]
fn gradient_is_nonzero_on_box_faces() {
    let (_d, tape) = tape_of("(box 10 10 10)");
    let ctx = Ctx::new(0.0, vec![]);
    let g = eval_grads(&tape, &ctx, &[[5.0, 1.0, 2.0], [0.0, -5.0, 0.0]]);
    assert!(g[0][1] > 0.4 && g[1][2] < -0.4, "{g:?}");
}

#[test]
fn centred_lower_bounds_hold_on_tiny_boxes() {
    let ctx = Ctx::new(0.0, vec![]);
    let u = f64::EPSILON;
    let (o, w) = (I::point(0.0), I::new(-1e230, 3e230));
    let cases = [
        ("(lipschitz 1 (- (select (- x 1.0000000000000002) (- 1.0000000000000002 x) (- x 1.0000000000000002)) 5.551115123125783e-17))", [I::new(1.0, 1.0 + u), o, o], 1.0 + u),
        ("(lipschitz 1 (- (select x (neg x) x) 5e-201))", [I::new(-1e-200, 3e-200), o, o], 0.0),
        ("(warp (lipschitz 1e-200 (- (* 1e-200 (select x (neg x) x)) 2.5e-101)) (* 1e-130 x) (* 1e-130 y) (* 1e-130 z))", [w; 3], 0.0),
    ];
    for (src, b, at) in cases {
        let (_d, tape) = tape_of(src);
        let f = eval_point(&tape, &ctx, [at, 0.0, 0.0]);
        assert!(f < 0.0, "{src}: f = {f:e}");
        let lo = centred_lower_max(&[(&tape, 0.0)], &ctx, b).unwrap();
        assert!(lo <= f, "{src}: lower bound {lo:e} above f({at:e}) = {f:e}");
    }
}

#[test]
fn centred_lower_rounds_its_radius_up_below_the_normal_range() {
    use ink::centred::term_lower;
    use ink::interval::{G, NO_GRAM};
    let (k, u) = (2f64.powi(1023), f64::from_bits(1));
    let q = k * u;
    let d = [I::point(-0.625 * k), I::point(-0.625 * k), I::point(0.0)];
    let a = G { v: I::ENTIRE, d, l: k, s2: None, m: NO_GRAM };
    let ac = G { v: I::point(1.125 * q), ..a };
    let lo = term_lower(ac, a, [u, u, 0.0]);
    assert!(lo <= -0.125 * q, "lower bound {lo:e} above F(u, u, 0) = {:e}", -0.125 * q);
}

fn clipped(d: &mut Doc, target: &str) -> (Arc<Tape>, Ctx) {
    let ctx = d.ctx(&[], 0.0).unwrap();
    let it = d.items(target).unwrap().remove(0);
    let f = d.placed_field(&it);
    let f = d.clip_reach(f, &ctx).0;
    (Arc::new(Tape::new(&d.g, f)), ctx)
}

#[test]
fn sharp_features_are_preserved() {
    let mut d = doc("(body b (shape (rotate-z (rotate-x (box 20 30 10) 30) 20)))");
    let (tape, ctx) = clipped(&mut d, "b");
    let h = 0.5;
    let m = mesh::mesh(&tape, &ctx, [-20.0; 3], [20.0; 3], h);
    let mut fv = Vec::new();
    eval_points(&tape, &ctx, &m.verts, &mut fv);
    let max = fv.iter().fold(0.0f64, |a, v| a.max(v.abs()));
    assert!(max < 0.05 * h, "vertices drift {max} off the surface");
    let a = mesh::analyze(&m);
    assert_eq!(a.boundary_edges, 0);
    assert!((a.volume - 6000.0).abs() < 1.0, "volume {}", a.volume);
    assert!((a.area - 2200.0).abs() < 2.2, "area {}", a.area);
}

fn simplified(src: &str, h: f64, tol: f64, field: bool) -> (mesh::Mesh, ink::simplify::Simplified, Arc<Tape>, Ctx) {
    let mut d = doc(&format!("(body b (shape {src}))"));
    let (tape, ctx) = clipped(&mut d, "b");
    let (lo, hi) = d.domain();
    let (blo, bhi, _) = query::bounds(&tape, &ctx, lo, hi).unwrap();
    let fine = mesh::mesh(&tape, &ctx, blo, bhi, h);
    let local = ink::octree::Local::new(&tape, &ctx, blo, 8.0 * h);
    let f = |p: &[[f64; 3]]| local.eval(p);
    let s = ink::simplify::simplify(&fine, tol, if field { Some(&f) } else { None }, None, &[]);
    (fine, s, tape, ctx)
}

fn deviation(m: &mesh::Mesh, tape: &Arc<Tape>, ctx: &Ctx, h: f64, step: f64) -> ink::simplify::Deviation {
    let local = ink::octree::Local::new(tape, ctx, [-1e3; 3], 8.0 * h);
    ink::simplify::deviation(&|p: &[[f64; 3]]| local.eval(p), &|p: &[[f64; 3]]| local.grads(p), m, h, step, 2.0 * h)
}

fn point_triangle(p: [f64; 3], t: [[f64; 3]; 3]) -> f64 {
    let sub = |a: [f64; 3], b: [f64; 3]| [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
    let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    let seg = |a: [f64; 3], b: [f64; 3]| {
        let (ab, ap) = (sub(b, a), sub(p, a));
        let s = (dot(ap, ab) / dot(ab, ab)).clamp(0.0, 1.0);
        let q = sub(ap, ab.map(|c| c * s));
        dot(q, q).sqrt()
    };
    let mut d = seg(t[0], t[1]).min(seg(t[1], t[2])).min(seg(t[2], t[0]));
    let (u, v) = (sub(t[1], t[0]), sub(t[2], t[0]));
    let n = [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]];
    let nn = dot(n, n).sqrt();
    if nn > 0.0 {
        let h = dot(sub(p, t[0]), n) / nn;
        let q = sub(p, n.map(|c| c * h / nn));
        let side = |a: [f64; 3], b: [f64; 3]| {
            let (e, w) = (sub(b, a), sub(q, a));
            dot([e[1] * w[2] - e[2] * w[1], e[2] * w[0] - e[0] * w[2], e[0] * w[1] - e[1] * w[0]], n) >= 0.0
        };
        if side(t[0], t[1]) && side(t[1], t[2]) && side(t[2], t[0]) {
            d = d.min(h.abs());
        }
    }
    d
}

fn farthest_from(m: &mesh::Mesh, pts: &[[f64; 3]]) -> f64 {
    let nearest = |p: [f64; 3]| m.tris.iter().map(|t| point_triangle(p, t.map(|i| m.verts[i as usize]))).fold(f64::INFINITY, f64::min);
    let parts = std::thread::available_parallelism().map_or(4, |n| n.get());
    std::thread::scope(|s| {
        let jobs: Vec<_> = pts.chunks(pts.len().div_ceil(parts).max(1)).map(|c| s.spawn(move || c.iter().map(|&p| nearest(p)).fold(0.0, f64::max))).collect();
        jobs.into_iter().map(|j| j.join().unwrap()).fold(0.0, f64::max)
    })
}

#[test]
fn simplified_mesh_stays_closed_and_within_tolerance() {
    let (h, tol) = (0.25, 0.01);
    let (fine, s, tape, ctx) = simplified("(subtract (box 20 30 10) (cylinder-z 5 20))", h, tol, true);
    let m = &s.mesh;
    let a = mesh::analyze(m);
    assert_eq!((a.boundary_edges, a.nonmanifold_edges, a.shells.len()), (0, 0, 1), "closed 2-manifold, one shell");
    assert!(m.tris.len() * 100 < fine.tris.len(), "{} of {} triangles", m.tris.len(), fine.tris.len());
    assert!(s.moved.iter().all(|&d| d <= tol));
    let far = farthest_from(m, &fine.verts);
    assert!(far <= tol * (1.0 + 1e-9), "a vertex at res lies {far} from the simplified mesh");
    let step = tol / 4.0;
    let (dev, dev0) = (deviation(m, &tape, &ctx, h, step), deviation(&fine, &tape, &ctx, h, step));
    assert_eq!(dev.beyond, 0);
    assert!(dev.max <= dev0.max + tol, "deviation {} (uniform {})", dev.max, dev0.max);
    let nearest =
        |m: &mesh::Mesh, c: [f64; 3]| m.verts.iter().map(|v| ((v[0] - c[0]).powi(2) + (v[1] - c[1]).powi(2) + (v[2] - c[2]).powi(2)).sqrt()).fold(f64::INFINITY, f64::min);
    for k in 0..8 {
        let corner = [10.0, 15.0, 5.0];
        let corner = std::array::from_fn(|a| if k >> a & 1 == 0 { -corner[a] } else { corner[a] });
        let (now, was) = (nearest(m, corner), nearest(&fine, corner));
        assert!(now <= was && was < 2.0 * tol, "corner {corner:?}: nearest vertex {now} away, {was} at res");
    }
    let exact = 6000.0 - PI * 25.0 * 10.0;
    assert!((a.volume - exact).abs() / exact < 2e-3, "volume {} vs {exact}", a.volume);
}

#[test]
#[ignore = "slow: owed for a change to tape simplification or thin walls"]
fn simplified_thin_walls_stay_apart() {
    let (h, tol) = (0.25, 0.01);
    let (fine, s, _, _) = simplified("(shell (sphere 10) 0.4)", h, tol, true);
    let a = mesh::analyze(&s.mesh);
    assert_eq!((a.boundary_edges, a.nonmanifold_edges, a.shells.len()), (0, 0, 2));
    assert!(s.mesh.tris.len() * 3 < fine.tris.len(), "{} of {} triangles", s.mesh.tris.len(), fine.tris.len());
    let exact = 4.0 / 3.0 * PI * (10.2f64.powi(3) - 9.8f64.powi(3));
    assert!((a.volume - exact).abs() / exact < 5e-3, "volume {} vs {exact}", a.volume);
    let sample: Vec<[f64; 3]> = fine.verts.iter().step_by(7).copied().collect();
    assert!(farthest_from(&s.mesh, &sample) <= tol * (1.0 + 1e-9));
}

#[test]
fn a_lattice_mesh_crosses_itself_nowhere() {
    let (h, tol) = (0.45, 0.45 / 30.0);
    let (fine, _, tape, ctx) = simplified("(lattice-fill (box 15 15 15) (gyroid 5) 0.6)", h, 0.0, true);
    let local = ink::octree::Local::new(&tape, &ctx, [-1e3; 3], 8.0 * h);
    let s = ink::simplify::simplify_uncrossed(&fine, tol, Some(&|p: &[[f64; 3]]| local.eval(p)), None, &[]);
    for m in [&fine, &s.mesh] {
        let a = mesh::analyze(m);
        assert_eq!((a.boundary_edges, a.nonmanifold_edges), (0, 0));
        assert_eq!(mesh::crossing(&m.verts, &m.tris, 2.0 * h), Vec::<u32>::new());
    }
}

#[test]
fn the_field_keeps_simplified_triangles_on_the_surface() {
    let (h, tol) = (1.0, 0.04);
    let (fine, with, tape, ctx) = simplified("(sphere 20)", h, tol, true);
    let (_, without, _, _) = simplified("(sphere 20)", h, tol, false);
    let step = tol / 16.0;
    let dev0 = deviation(&fine, &tape, &ctx, h, step).max;
    let (a, b) = (deviation(&with.mesh, &tape, &ctx, h, step).max, deviation(&without.mesh, &tape, &ctx, h, step).max);
    assert!(a <= tol + dev0 + step, "with the field: {a} (uniform {dev0})");
    assert!(b > tol + dev0, "without the field: {b}, with: {a}");
}

#[test]
fn mesh_reports_features_thinner_than_res() {
    let mut d = doc("(body b (shape (move (box 20 20 0.4) 0 0 0.3)))");
    let (tape, ctx) = clipped(&mut d, "b");
    let (lo, hi) = ([-10.0, -10.0, -0.2], [10.0, 10.0, 0.6]);
    let (m, u) = mesh::mesh_checked(&tape, &ctx, lo, hi, 1.0, SEARCHED, 0.0).unwrap();
    assert!(u.cells > 0, "{} triangles, no gap reported", m.tris.len());
    let at = u.at.unwrap();
    assert!(eval_point(&tape, &ctx, at) < 0.0, "{at:?} is not in the plate");
    let (_, u) = mesh::mesh_checked(&tape, &ctx, lo, hi, 0.1, SEARCHED, 0.0).unwrap();
    assert_eq!(u.cells, 0);
}

const SEARCHED: mesh::Limit = mesh::Limit { bricks: usize::MAX, search: 1e7 };

#[test]
fn every_part_a_mesh_leaves_out_is_reported_however_thick_or_near_what_is_drawn() {
    let mesh_of = |model: &str, lo: [f64; 3], hi: [f64; 3]| {
        let mut d = doc(model);
        let (tape, ctx) = clipped(&mut d, "b");
        mesh::mesh_checked(&tape, &ctx, lo, hi, 1.0, SEARCHED, 0.0).unwrap()
    };
    let (m, u) = mesh_of("(body b (shape (move (sphere 0.7) 0.5 0.5 0.5)))", [0.0; 3], [1.0; 3]);
    assert!(m.tris.is_empty() && u.cells > 0 && u.material > 0, "{u:?}");
    let (_, alone) = mesh_of("(body b (shape (box 2 2 2)))", [-2.0; 3], [2.0; 3]);
    let (m, u) = mesh_of("(body b (shape (min (box 2 2 2) (move (sphere 0.02) 1.3 0.3 0.3))))", [-2.0; 3], [2.0; 3]);
    assert!(m.verts.iter().all(|v| v[0] <= 1.001) && u.cells > alone.cells && u.beside > alone.beside, "{alone:?} alone, {u:?} with the ball");
}

fn body_field(src: &str) -> (Arc<Tape>, Ctx) {
    let mut d = ink::load_str(&format!("(import \"std\")\n{src}"), "test", Path::new(".")).unwrap();
    let it = d.items("b").unwrap().remove(0);
    let f = d.placed_field(&it);
    (Arc::new(Tape::new(&d.g, f)), d.ctx(&[], 0.0).unwrap())
}

#[test]
fn a_spike_between_samples_is_reported_though_its_surface_is_one_sheet() {
    let (t, c) = body_field("(body b (shape (max (box 20 20 20) (- -8 z) (min z (+ (- z 3) (* 150 (+ (square (- x 0.5)) (square (- y 0.5)))))))))");
    assert!(eval_point(&t, &c, [0.5, 0.5, 2.0]) < 0.0);
    for search in [0.0, 1e7] {
        let (m, u) = mesh::mesh_checked(&t, &c, [-10.0, -10.0, -8.0], [10.0, 10.0, 3.0], 1.0, mesh::Limit { bricks: 100000, search }, 0.0).unwrap();
        assert!(m.verts.iter().all(|p| p[2] <= 0.001), "the spike is drawn");
        let r = u.regions.iter().find(|r| r.lo[2] <= 2.0 && r.hi[2] >= 2.0 && r.lo[0] <= 0.5 && r.hi[0] >= 0.5);
        assert!(u.cells > 0 && r.is_some(), "search {search}: {u:?}");
    }
}

#[test]
fn unresolved_regions_keep_every_cell_and_a_point_in_each() {
    let (t, c) = body_field("(body b (shape (min (move (sphere 0.02) 0.3 0.3 0.3) (move (sphere 0.02) 30.3 0.3 0.3) (move (box 1 1 1) 15 0 0))))");
    let (_, u) = mesh::mesh_checked(&t, &c, [-1.0; 3], [31.0, 1.0, 1.0], 1.0, mesh::Limit { bricks: 100000, search: 0.0 }, 0.0).unwrap();
    assert_eq!(u.regions.iter().map(|r| r.cells).sum::<usize>(), u.cells, "{u:?}");
    for ball in [[0.3, 0.3, 0.3], [30.3, 0.3, 0.3]] {
        assert!(u.regions.iter().any(|r| (0..3).all(|a| r.lo[a] <= ball[a] && ball[a] <= r.hi[a])), "{ball:?} in no region: {:?}", u.regions);
    }
    assert!(u.regions.iter().all(|r| (0..3).all(|a| r.lo[a] <= r.at[a] && r.at[a] <= r.hi[a])), "{:?}", u.regions);
}

#[test]
fn points_read_alike_in_any_lanes() {
    let (t, c) = body_field("(body b (shape (sweep (rounded-rect-2d 6 3 0.8) (helix-points 25 15 1 6) (vec 0 0 1))))");
    let pts: Vec<[f64; 3]> = (0..100).map(|k| [25.0 * (0.1 * k as f64).cos(), 25.0 * (0.1 * k as f64).sin(), 0.15 * k as f64]).collect();
    let mut all = Vec::new();
    eval_points(&t, &c, &pts, &mut all);
    let grads = eval_grads(&t, &c, &pts);
    for (k, p) in pts.iter().enumerate() {
        let mut few = Vec::new();
        eval_points(&t, &c, &pts[k / 5 * 5..(k / 5 * 5 + 5)], &mut few);
        assert_eq!([all[k].to_bits(), few[k % 5].to_bits()], [eval_point(&t, &c, *p).to_bits(); 2], "{p:?}");
        assert_eq!(eval_grads(&t, &c, &[*p])[0].map(f64::to_bits), grads[k].map(f64::to_bits), "{p:?}");
        assert_eq!(eval_grads(&t, &c, &pts[k / 5 * 5..(k / 5 * 5 + 5)])[k % 5].map(f64::to_bits), grads[k].map(f64::to_bits), "{p:?}");
    }
}

#[test]
#[ignore = "slow: owed for a change to the mesher's proofs (a cost regression, not an answer)"]
fn a_meshs_proofs_make_a_tape_per_block_and_none_per_cell() {
    let (t, c) = body_field("(body b (shape (sweep (rounded-rect-2d 6 3 0.8) (helix-points 25 15 1 60) (vec 0 0 1))))");
    let limit = mesh::Limit { bricks: usize::MAX, search: 1e7 };
    let (m, u) = mesh::mesh_checked(&t, &c, [-30.0, -30.0, -3.0], [30.0, 30.0, 18.0], 0.5, limit, 0.125).unwrap();
    assert!(u.tapes < m.verts.len(), "{} tapes, {} cells drawn", u.tapes, m.verts.len());
    assert!(u.seams > 0 && u.material == 0, "{u:?}");
}

#[test]
fn a_crossed_cell_no_proof_can_change_the_report_of_is_left_untried() {
    let (t, c) = body_field("(body b (shape (max (- (abs (+ (* 0.6 x) (* 0.8 z))) 0.4) (- (abs x) 10) (- (abs y) 10) (- (abs z) 10))))");
    for search in [0.0, 1e7] {
        let (m, u) = mesh::mesh_checked(&t, &c, [-11.0; 3], [11.0; 3], 0.5, mesh::Limit { bricks: usize::MAX, search }, 0.125).unwrap();
        let per = u.read as f64 / m.verts.len() as f64 / t.work(ink::tape::Pass::Box) as f64;
        assert!(u.untried > u.undecided && (search > 0.0 || per < 5.0), "{per} times the field a cell drawn: {u:?}");
        assert!(u.thinner_than == 1.0 && u.material == 0 && u.seams == 0, "{u:?}");
        assert_eq!(u.regions.iter().map(|r| r.cells).sum::<usize>(), u.cells);
        assert_eq!(u.regions.iter().map(|r| r.untried).sum::<usize>(), u.untried);
    }
}

#[test]
fn a_seam_no_proof_can_change_the_report_of_is_left_untried() {
    let (t, c) = body_field("(body b (shape (sweep (rounded-rect-2d 6 3 0.8) (helix-points 25 15 1 60) (vec 0 0 1))))");
    let (m, u) = mesh::mesh_checked(&t, &c, [-30.0, -30.0, -3.0], [30.0, 30.0, 18.0], 0.5, mesh::Limit { bricks: usize::MAX, search: 0.0 }, 0.125).unwrap();
    let per = u.read as f64 / m.verts.len() as f64 / t.work(ink::tape::Pass::Box) as f64;
    assert!(per < 1.3 && u.untried > u.seams, "{per} times the field a cell drawn: {u:?}");
    assert!(u.thinner_than == 1.0 && u.material == 0, "{u:?}");
    assert_eq!(u.regions.iter().map(|r| r.cells).sum::<usize>(), u.cells);
}

#[test]
fn a_cells_proof_reads_only_the_field_that_reaches_it() {
    let (t, c) = body_field("(body b (shape (sweep (rounded-rect-2d 6 3 0.8) (helix-points 25 15 1 60) (vec 0 0 1))))");
    let (m, u) = mesh::mesh_checked(&t, &c, [-30.0, -30.0, -3.0], [30.0, 30.0, 18.0], 0.5, mesh::Limit { bricks: usize::MAX, search: 0.0 }, 0.0).unwrap();
    let per = u.read as f64 / m.verts.len() as f64 / t.work(ink::tape::Pass::Box) as f64;
    assert!(!m.tris.is_empty() && per < 2.0, "{per} times the whole field a cell drawn ({} instructions, {} cells): {u:?}", t.len(), m.verts.len());
}

#[test]
fn a_sweeps_seams_hide_no_material_its_mesh_draws() {
    let (t, c) = body_field("(body b (shape (sweep (rounded-rect-2d 6 3 0.8) (helix-points 25 15 1 60) (vec 0 0 1))))");
    let limit = mesh::Limit { bricks: usize::MAX, search: 1e9 };
    let (m, u) = mesh::mesh_checked(&t, &c, [-30.0, -30.0, -3.0], [30.0, 30.0, 18.0], 0.42, limit, 0.25 * 0.42).unwrap();
    assert!(!m.tris.is_empty() && u.material == 0 && u.undecided > 0, "{} cells of material left out: {:?}", u.material, u.regions);
}

fn strays(t: &Tape, c: &Ctx, m: &mesh::Mesh, pick: impl Fn([[f64; 3]; 3]) -> bool) -> f64 {
    let mid = |a: [f64; 3], b: [f64; 3], s: f64| -> [f64; 3] { std::array::from_fn(|k| a[k] + s * (b[k] - a[k])) };
    let pts: Vec<[f64; 3]> = m
        .tris
        .iter()
        .map(|tr| tr.map(|i| m.verts[i as usize]))
        .filter(|p| pick(*p))
        .flat_map(|[a, b, q]| [a, mid(a, b, 0.5), mid(b, q, 0.5), mid(q, a, 0.5), mid(mid(a, b, 0.5), q, 1.0 / 3.0)])
        .collect();
    let mut v = Vec::new();
    eval_points(t, c, &pts, &mut v);
    v.iter().fold(0.0f64, |m, x| m.max(x.abs()))
}

#[test]
fn a_flat_face_is_sampled_at_its_rim_only() {
    let (t, c) = body_field("(body b (shape (box 60 40 30)))");
    let (lo, hi) = ([-30.0, -20.0, -15.0], [30.0, 20.0, 15.0]);
    let (uniform, v) = mesh::mesh_checked(&t, &c, lo, hi, 0.25, mesh::Limit::GRID, 0.0).unwrap();
    let (m, u) = mesh::mesh_checked(&t, &c, lo, hi, 0.25, mesh::Limit::GRID, 0.25 / 4.0).unwrap();
    let a = mesh::analyze(&m);
    let ran = |u: &mesh::Unresolved| u.read + u.sampled;
    assert!(m.tris.len() * 4 < uniform.tris.len() && ran(&u) < ran(&v), "{} triangles, uniform {}; ran {}, uniform {}", m.tris.len(), uniform.tris.len(), ran(&u), ran(&v));
    let volume = mesh::analyze(&uniform).volume;
    assert!(a.boundary_edges == 0 && a.nonmanifold_edges == 0 && (a.volume - volume).abs() < 1e-9 * volume, "{} {} {} {volume}", a.boundary_edges, a.nonmanifold_edges, a.volume);
    assert!(u.whole > 0 && strays(&t, &c, &m, |_| true) <= strays(&t, &c, &uniform, |_| true) + 1e-12);
}

#[test]
fn a_curved_face_drawn_whole_is_within_its_stated_bound() {
    let (t, c) = body_field("(body b (shape (max (box 60 60 40) (- (sqrt (+ (square x) (square y) (square (+ z 1985)))) 2000))))");
    let (lo, hi) = ([-30.0, -30.0, -20.0], [30.0, 30.0, 15.01]);
    let (m, u) = mesh::mesh_checked(&t, &c, lo, hi, 0.5, mesh::Limit::GRID, 0.5).unwrap();
    let a = mesh::analyze(&m);
    assert!(u.whole > 0 && u.whole_within > 0.0 && u.whole_within <= 0.25, "{} blocks, within {}", u.whole, u.whole_within);
    assert!(a.boundary_edges == 0 && a.nonmanifold_edges == 0);
    let cap = strays(&t, &c, &m, |p| p.iter().all(|q| q[2] > 10.0 && q[0].abs() < 28.0 && q[1].abs() < 28.0));
    assert!(cap > 0.0 && cap <= u.whole_within + 1e-3, "the cap strays {cap}, stated {}", u.whole_within);
}

#[test]
fn a_wall_thinner_than_two_cells_has_both_faces_drawn_whole() {
    let (t, c) = body_field("(body b (shape (box 200 200 2.588)))");
    let (lo, hi) = ([-100.0, -100.0, -1.294], [100.0, 100.0, 1.294]);
    let (uniform, _) = mesh::mesh_checked(&t, &c, lo, hi, 2.0, mesh::Limit::GRID, 0.0).unwrap();
    let (m, u) = mesh::mesh_checked(&t, &c, lo, hi, 2.0, mesh::Limit::GRID, 0.5).unwrap();
    let a = mesh::analyze(&m);
    assert!(u.whole >= 2 && m.tris.len() * 3 < uniform.tris.len(), "{} regions, {} triangles, uniform {}", u.whole, m.tris.len(), uniform.tris.len());
    assert!(a.boundary_edges == 0 && a.nonmanifold_edges == 0 && strays(&t, &c, &m, |_| true) <= strays(&t, &c, &uniform, |_| true) + 1e-12);
}

#[test]
fn a_cell_beside_a_face_drawn_whole_is_reported_beside_it() {
    let (t, c) = body_field("(body b (shape (min (box 40 40 10.6) (move (box 40 40 0.05) 0 0 6.2))))");
    let (lo, hi) = ([-20.0, -20.0, -5.3], [20.0, 20.0, 6.225]);
    let limit = mesh::Limit { bricks: usize::MAX, search: 0.0 };
    let (_, uniform) = mesh::mesh_checked(&t, &c, lo, hi, 1.0, limit, 0.0).unwrap();
    let (_, u) = mesh::mesh_checked(&t, &c, lo, hi, 1.0, limit, 0.25).unwrap();
    assert!(
        u.whole > 0 && u.undecided > 0 && uniform.away == 0 && u.away == 0,
        "{} regions; away {} of {} undecided (uniform: {} of {})",
        u.whole,
        u.away,
        u.undecided,
        uniform.away,
        uniform.undecided
    );
}

#[test]
fn a_face_just_under_a_blocks_plane_is_drawn_once() {
    let bump = "(* 0.06 (max 0 (- 1 (/ (+ (square (- x 1.2734)) (square (- y 1.2734))) 9))))";
    let sag = |r: f64| format!("(/ (+ (square (- x 1.2734)) (square (- y 1.2734))) {})", 2.0 * r);
    let cases = [
        (format!("(max (- (abs x) 32) (- (abs y) 32) (- z (+ 3.1863 {bump})) (- -20 z))"), 3.54, 1.0),
        (
            format!("(min (max (- (abs x) 32) (- (abs y) 32) (- (- 3.2863 {bump}) z) (- z (+ 3.2863 20))) (max (- (abs (+ x 30)) 1) (- (abs (+ y 30)) 1) (- -20 z) (- z 4)))"),
            23.32,
            1.0,
        ),
        (format!("(max (- (abs x) 32) (- (abs y) 32) (- z (- 3.2369 {})) (- -20 z))", sag(1000.0)), 3.54, 0.5 / 4.0),
        (format!("(max (- (abs x) 32) (- (abs y) 32) (- z (- 3.23636 {})) (- -20 z))", sag(10000.0)), 3.54, 0.5 / 30.0),
    ];
    for (shape, top, within) in cases {
        let (t, c) = body_field(&format!("(body b (shape {shape}))"));
        let (lo, hi) = ([-32.22656249999999, -32.22656249999999, -20.263671874999993], [32.23, 32.23, top]);
        let (m, u) = mesh::mesh_checked(&t, &c, lo, hi, 0.5, mesh::Limit::GRID, within).unwrap();
        let a = mesh::analyze(&m);
        assert!(
            u.whole > 0 && a.boundary_edges == 0 && a.nonmanifold_edges == 0 && a.shells.len() == 1,
            "{shape}: {} open edges, {} shells, {} regions",
            a.boundary_edges,
            a.shells.len(),
            u.whole
        );
    }
}

fn may_crease(src: &str, b: [I; 3]) -> bool {
    let (t, c) = body_field(src);
    let ch = ch_of(&t, &c, b);
    t.may_crease(&ch, &eval_interval_grad_every(&t, &c, b))
}

#[test]
fn creases_are_where_branches_part_at_any_scale_and_not_in_a_hypot() {
    assert!(!may_crease("(body b (shape (- (emax x y) 1)))", [I::new(0.69, 0.72), I::new(0.69, 0.72), I::point(0.0)]));
    let b = [I::new(0.99, 1.01), I::new(0.99, 1.01), I::point(0.0)];
    assert!(may_crease("(body b (shape (- (max x y) 1)))", b));
    assert!(may_crease("(body b (shape (- (max (* 1e-100 x) (* 1e-100 y)) 1e-100)))", b));
}

fn one_change(src: &str, b: [I; 3], d: [f64; 3]) -> bool {
    let (t, c) = body_field(src);
    let ch = ch_of(&t, &c, b);
    t.monotone(&ch, &eval_interval_grad_every(&t, &c, b), d)
}

#[test]
fn a_sign_kept_or_scaled_does_not_hide_a_single_sheet() {
    let b = [I::new(-1.0, 1.0), I::new(-1.0, 1.0), I::new(-1.0, 1.0)];
    assert!(one_change("(body b (shape (max x (- -1.2 x))))", b, [1.0, 0.0, 0.0]));
    assert!(one_change("(body b (shape (* 2 (max x (- -1.2 x)))))", b, [1.0, 0.0, 0.0]));
    assert!(!one_change("(body b (shape (max x (- -0.5 x))))", b, [1.0, 0.0, 0.0]));
}

#[test]
fn a_select_switching_between_fields_is_a_seam() {
    let b = [I::new(-1.0, 1.0); 3];
    let seam = |src: &str| {
        let (t, c) = body_field(src);
        let ch = ch_of(&t, &c, b);
        t.switches(&ch)
    };
    assert!(seam("(body b (shape (select x (- y 0.1) (- y 0.2))))"));
    assert!(!seam("(body b (shape (select (- x 5) (- y 0.1) (- y 0.2))))"));
}

#[test]
fn a_select_whose_branches_the_region_makes_one_field_is_no_seam() {
    let b = [I::new(-1.0, 1.0); 3];
    let seam = |src: &str| {
        let (t, c) = body_field(src);
        let ch = ch_of(&t, &c, b);
        (t.switches(&ch), t.simplify(&ch).switches(&ch_of(&t.simplify(&ch), &c, b)))
    };
    let one = "(def a (- y 0.1)) (body b (shape (select x (min a (+ z 100)) (min a (+ z 200)))))";
    assert_eq!(seam(one), (false, false));
    assert!(one_change(one, b, [0.0, 1.0, 0.0]));
    assert_eq!(seam("(def a (- y 0.1)) (body b (shape (select x (min a (+ z 0.5)) (min a (+ z 200)))))"), (true, true));
}

fn ch_of(t: &Tape, c: &Ctx, b: [I; 3]) -> Vec<u8> {
    let mut ch = vec![ink::tape::BOTH; t.len()];
    eval_interval(t, c, b, Some(&mut ch));
    ch
}

#[test]
fn a_select_between_one_expression_of_the_two_it_compares_is_continuous() {
    let src = "(body b (shape (select (- x y) (+ (* 2 x) z) (+ (* 2 y) z))))";
    let b = [I::new(-1.0, 1.0); 3];
    assert!(one_change(src, b, [0.0, 0.0, 1.0]));
    let (t, c) = body_field(src);
    let ch = ch_of(&t, &c, b);
    assert!(!t.switches(&ch));
}

#[test]
fn a_seam_says_how_thin_what_it_may_hide_is() {
    let (t, c) = body_field("(body b (shape (select (- y 0.1) y (+ y 0.02))))");
    let b = [I::new(-0.5, 0.5); 3];
    let ch = ch_of(&t, &c, b);
    let g = eval_interval_grad_every(&t, &c, b);
    let at = eval_interval_grad_every(&t, &c, [I::point(0.0); 3]);
    match t.sheet(&ch, &g, Some((&at, [0.5; 3])), [0.0, 1.0, 0.0]) {
        ink::tape::Sheet::Thin(w) => assert!((0.02..0.021).contains(&w), "{w}"),
        s => panic!("{s:?}"),
    }
}

#[test]
fn a_select_that_may_switch_is_not_monotone() {
    let (t, c) = body_field("(body b (shape (select x (+ x 0.25) (- x 0.25))))");
    let b = [I::new(-1.0, 1.0); 3];
    let ch = ch_of(&t, &c, b);
    assert!(!t.monotone(&ch, &eval_interval_grad_every(&t, &c, b), [1.0, 0.0, 0.0]));
}

#[test]
fn a_mesh_past_its_grid_limit_is_not_made() {
    let mut d = doc("(body b (shape (min (sphere 0.1) (max (box 1 1 1) (+ 0.000001 (- (* 2 x) (+ x x)))))))");
    let (tape, ctx) = clipped(&mut d, "b");
    let limit = mesh::Limit { bricks: 600, search: 0.0 };
    assert!(mesh::mesh_checked(&tape, &ctx, [-0.5; 3], [0.5; 3], 0.01, limit, 0.0).is_none());
    let (m, u) = mesh::mesh_checked(&tape, &ctx, [-0.5; 3], [0.5; 3], 0.02, limit, 0.0).unwrap();
    assert!(!m.tris.is_empty() && u.cost <= 600.0 * mesh::BRICK_TRIANGLES, "{} triangles, {u:?}", m.tris.len());
}

#[test]
fn local_tapes_agree_with_the_whole() {
    let ctx = Ctx::new(0.0, vec![]);
    let mut rng = Lcg(11);
    for src in ZOO {
        let (_d, tape) = tape_of(src);
        let tape = Arc::new(tape);
        let local = ink::octree::Local::new(&tape, &ctx, [-0.3, 0.1, -0.7], 2.5);
        let pts: Vec<[f64; 3]> = (0..4000).map(|_| [rng.range(-15.0, 15.0), rng.range(-15.0, 15.0), rng.range(-15.0, 15.0)]).collect();
        let mut whole = Vec::new();
        eval_points(&tape, &ctx, &pts, &mut whole);
        let near = local.eval(&pts);
        for (k, (a, b)) in whole.iter().zip(&near).enumerate() {
            assert!(a == b || (a.is_nan() && b.is_nan()), "{src} at {:?}: whole {a}, local {b}", pts[k]);
        }
        let (gw, gl) = (eval_grads(&tape, &ctx, &pts), local.grads(&pts));
        assert!(gw.iter().zip(&gl).all(|(a, b)| a.iter().zip(b).all(|(x, y)| x == y || (x - y).abs() <= 1e-12 * x.abs().max(1.0))), "{src}: gradients differ");
        for (p, w) in pts.iter().zip(&whole).take(500) {
            let v = eval_point(&tape, &ctx, *p);
            assert!(v == *w || (v.is_nan() && w.is_nan()), "{src} at {p:?}: point {v}, batch {w}");
        }
    }
}

#[test]
fn a_box_gets_the_tape_of_the_smallest_block_holding_it() {
    let ctx = Ctx::new(0.0, vec![]);
    let mut rng = Lcg(5);
    for src in ZOO {
        let (_d, tape) = tape_of(src);
        let tape = Arc::new(tape);
        let local = ink::octree::Local::new(&tape, &ctx, [-0.3, 0.1, -0.7], 0.5);
        for i in 0..300 {
            let c: [f64; 3] = std::array::from_fn(|_| rng.range(-15.0, 15.0));
            let c = if i % 3 == 0 { [-0.3 + 0.5 * (c[0] / 0.5).round(), c[1], c[2]] } else { c };
            let w = 10f64.powf(rng.range(-6.0, 1.0));
            let b: [I; 3] = std::array::from_fn(|k| I::new(c[k], c[k] + w * rng.next()));
            let t = local.tape_over(&b);
            let r = eval_interval(&t, &ctx, b, None);
            for _ in 0..8 {
                let p: [f64; 3] = std::array::from_fn(|k| b[k].lo + (b[k].hi - b[k].lo) * rng.next());
                let (v, whole) = (eval_point(&t, &ctx, p), eval_point(&tape, &ctx, p));
                assert!(v == whole && r.lo <= v && v <= r.hi, "{src} at {p:?} in {b:?}: {v} (whole {whole}) not in {r:?}");
            }
        }
    }
    let row = (0..400).map(|k| format!("(move (sphere 1) {} 0 0)", 3 * k)).collect::<Vec<_>>().join(" ");
    let (_d, tape) = tape_of(&format!("(min {row})"));
    let tape = Arc::new(tape);
    let local = ink::octree::Local::new(&tape, &ctx, [-2.0; 3], 0.5);
    let one = tape_of("(move (sphere 1) 600 0 0)").1.len();
    let t = local.tape_over(&[I::new(600.1, 600.3), I::new(0.1, 0.3), I::new(0.1, 0.2)]);
    assert!(t.len() <= one, "{} (one sphere {one}, all {})", t.len(), tape.len());
    let t = local.tape_over(&[I::new(599.5, 600.2), I::new(0.1, 0.3), I::new(-0.2, 0.2)]);
    assert!(t.len() <= 3 * one + 4, "{} (one sphere {one}, all {})", t.len(), tape.len());
}

#[test]
fn mesh_deviation_bounds_its_samples() {
    let mut d = doc("(body b (shape (sphere 10)))");
    let (tape, ctx) = clipped(&mut d, "b");
    let h = 1.0;
    let m = mesh::mesh(&tape, &ctx, [-10.0; 3], [10.0; 3], h);
    let step = 1e-3;
    let dev = deviation(&m, &tape, &ctx, h, step);
    let dist = |p: &[f64; 3]| ((p[0] * p[0] + p[1] * p[1] + p[2] * p[2]).sqrt() - 10.0).abs();
    let at_vertices = m.verts.iter().map(dist).fold(0.0, f64::max);
    let mut rng = Lcg(7);
    let over_mesh = m
        .tris
        .iter()
        .flat_map(|t| {
            let p = t.map(|i| m.verts[i as usize]);
            let (a, b) = (rng.next(), rng.next());
            let (a, b) = if a + b > 1.0 { (1.0 - a, 1.0 - b) } else { (a, b) };
            [std::array::from_fn::<f64, 3, _>(|c| p[0][c] + a * (p[1][c] - p[0][c]) + b * (p[2][c] - p[0][c]))]
        })
        .map(|p| dist(&p))
        .fold(at_vertices, f64::max);
    assert!(dev.max >= at_vertices, "{} below the vertices' {at_vertices}", dev.max);
    assert!(dev.max <= 1.2 * over_mesh + step, "{} well above the mesh's {over_mesh}", dev.max);
}

#[test]
fn mass_integrates_graded_density() {
    let mut d = doc("(body b (shape (box 10 10 10)) (attr density (* 0.001g/mm3 (+ 1 (/ z 10)))))");
    let (tape, ctx) = clipped(&mut d, "b");
    let it = d.items("b").unwrap().remove(0);
    let ink::lang::Value::Field(g, _) = d.placed_attrs(&it)[0].1 else { panic!() };
    let gt = Tape::new(&d.g, g);
    let r = query::integrate(&tape, &[Some(&gt)], true, &ctx, [-5.0; 3], [5.0; 3], query::Until::Res(0.1)).sums[0];
    assert!((r - 1.0).abs() < 0.001, "{r}");
}

#[test]
fn bounds_are_proven_and_tight() {
    let mut d = doc("(body b (shape (move (box 10 20 30) 100 -50 7)))");
    let (tape, ctx) = clipped(&mut d, "b");
    let (lo, hi) = d.domain();
    let (blo, bhi, h) = query::bounds(&tape, &ctx, lo, hi).unwrap();
    let want = ([95.0, -60.0, -8.0], [105.0, -40.0, 22.0]);
    for k in 0..3 {
        assert!(blo[k] <= want.0[k] && bhi[k] >= want.1[k], "not an outer bound");
        assert!(want.0[k] - blo[k] <= 2.0 * h && bhi[k] - want.1[k] <= 2.0 * h, "not tight");
    }
}

#[test]
fn a_flat_field_inside_is_not_covered_by_its_slope() {
    let (d, t) = tape_of("(max (box 0.22 0.22 0.22) -0.001)");
    let ctx = Ctx::new(0.0, d.params.iter().map(|p| p.default).collect());
    let s = query::prove_empty(&Arc::new(t), &ctx, [-1.0; 3], [1.0; 3], None, 0.025, 0.05);
    assert!(matches!(s.verdict, Verdict::Disproven { .. }), "{:?}", s.verdict);
}

#[test]
fn emptiness_proofs() {
    let mut d = doc("(body a (shape (sphere 10)))
         (body b (shape (move (sphere 10) 25 0 0)))
         (body c (shape (move (sphere 10) 15 0 0)))
         (def ab (max (shape-of a) (shape-of b)))
         (def ac (max (shape-of a) (shape-of c)))");
    let (lo, hi) = d.domain();
    let (t, ctx) = clipped(&mut d, "ab");
    assert!(matches!(query::prove_empty(&t, &ctx, lo, hi, None, f64::INFINITY, 0.0).verdict, Verdict::Proven));
    let (t, ctx) = clipped(&mut d, "ac");
    let Verdict::Disproven { witness, value, .. } = query::prove_empty(&t, &ctx, lo, hi, None, f64::INFINITY, 0.0).verdict else { panic!("overlap not found") };
    assert!(value < 0.0);
    let r1 = (witness[0].powi(2) + witness[1].powi(2) + witness[2].powi(2)).sqrt();
    let r2 = ((witness[0] - 15.0).powi(2) + witness[1].powi(2) + witness[2].powi(2)).sqrt();
    assert!(r1 < 10.0 && r2 < 10.0, "witness {witness:?} is not in both spheres");
}

#[test]
fn named_constructions_are_placed_with_their_instance() {
    let d = ink::load_str(
        "(import \"std\")
         (def peg (cylinder-z 1 4))
         (body part (shape (min (box 10 10 2) (move peg 3 0 3))))
         (assembly root (instance p part (at (rot-z 90) (move 20 0 0))))
         (def peg-world (shape-of root/p peg))",
        "t",
        Path::new(ROOT),
    )
    .unwrap();
    let ink::lang::Value::Field(f, _) = d.def("peg-world").unwrap().clone() else { panic!() };
    let t = Tape::new(&d.g, f);
    let ctx = Ctx::new(0.0, vec![]);
    assert!((eval_point(&t, &ctx, [20.0, 3.0, 3.0]) + 1.0).abs() < 1e-9);
    assert!(eval_point(&t, &ctx, [20.0, 0.0, 0.0]) > 1.0, "the plate is not part of the peg");
    let e = ink::load_str("(import \"std\") (body b (shape (sphere 1))) (def q (shape-of b nope))", "t", Path::new(ROOT)).err().unwrap();
    assert!(e.message.contains("has no piece built as (tag nope ...)"), "{}", e.message);
}

#[test]
fn shape_of_is_kept_by_what_it_reads() {
    let d = ink::load_str(
        "(import \"std\")
         (def peg (cylinder-z 1 4))
         (body part (shape (min (box 10 10 2) (move peg 3 0 3))))
         (assembly root (instance p part (at (move 20 0 0))))
         (def plate-not-peg (max (shape-of root/p) (- (shape-of root/p peg))))",
        "t",
        Path::new(ROOT),
    )
    .unwrap();
    let ink::lang::Value::Field(f, _) = d.def("plate-not-peg").unwrap().clone() else { panic!() };
    let t = Tape::new(&d.g, f);
    let ctx = Ctx::new(0.0, vec![]);
    assert!(eval_point(&t, &ctx, [16.0, -4.0, 0.0]) < 0.0, "the plate away from the peg");
    assert!(eval_point(&t, &ctx, [23.0, 0.0, 3.0]) > 0.0, "the peg is not the plate's");
}

#[test]
fn namespaced_imports_keep_files_apart() {
    let dir = crate::common::Scratch::new("ns");
    std::fs::write(
        dir.join("lib.ink"),
        "(import \"std\") (param size 10) (fn peg (r) (cylinder-z r size))
         (def shape (subtract (box 40 40 4) (peg 3))) (body bracket (shape shape))
         (assembly root (instance bracket bracket (at (move 5 0 0))))
         (fn scaled (s) (let ((size (* s 2)) (k size)) (box k k k)))",
    )
    .unwrap();
    let d = ink::load_str(
        "(import \"std\") (import \"lib.ink\" as a) (import \"lib.ink\" as b)
         (def both (min (shape-of a.root) (shape-of b.bracket))) (def k (a.scaled 3))",
        "t",
        &dir,
    )
    .unwrap_or_else(|e| panic!("{e:?}"));
    assert!(d.body("a.bracket").is_some() && d.body("b.bracket").is_some() && d.assembly("a.root").is_some());
    let mut d = d;
    assert_eq!(d.items("a.root/bracket").unwrap().len(), 1);
    assert!(d.params.iter().any(|p| p.name == "a.size") && d.params.iter().any(|p| p.name == "b.size"));
    let ink::lang::Value::Field(k, _) = d.def("k").unwrap().clone() else { panic!() };
    let ctx = Ctx::new(0.0, vec![10.0, 10.0]);
    assert!((eval_point(&Tape::new(&d.g, k), &ctx, [2.9, 0.0, 0.0]) + 0.1).abs() < 1e-9, "the let's own size (6) is used");
}

#[test]
fn namespaced_imports_preserve_language_heads() {
    let dir = crate::common::Scratch::new("ns-syntax");
    std::fs::write(
        dir.join("inner.ink"),
        r#"
        (import "std") (def shift 40)
        (fn shifted (f) (move f shift 0 0))
    "#,
    )
    .unwrap();
    std::fs::write(
        dir.join("family.ink"),
        r#"
        (import "std")
        (fn move (f dx dy dz) (warp f (- x dx) (- y dy) (- z dz)))
        (fn rot-x () 101) (fn rot-y () 102) (fn rot-z () 103) (fn rot () 104)
        (fn shape () 105) (fn instance () 107)
        (fn limits () 108) (fn value () 109) (fn accuracy () 110)
        (fn def () 111) (fn body () 112) (fn assembly () 113) (fn assert () 114)
        (fn frame () 118)
        (fn shifted (f) (move f 4 0 0))
    "#,
    )
    .unwrap();
    std::fs::write(
        dir.join("part.ink"),
        r#"
        (import "family.ink")
        (import "inner.ink" as p)
        (param shift 3)
        (def f (shifted (sphere 1)))
        (def g (p.shifted (sphere 1)))
        (body part (shape f) (attr density 0.001g/mm3)
          (frame seat (at (rot-x 90) (rot-y 90) (rot-z 90) (rot 0 0 1 90)
                          (move shift 0 0)))
          (frame datum (axes (origin shift 0 0) (x 1 0 0) (z 0 0 1))))
        (assembly root (instance p part (at (move shift 0 0))
                          (turn z 20) (limits -30 30)))
        (require ok (value shift > 0) (accuracy 0.1))
        (def datum (frame-of part datum))
    "#,
    )
    .unwrap();
    let mut d = ink::load_str(r#"(import "part.ink" as p)"#, "t", &dir).unwrap_or_else(|e| panic!("{e:?}"));
    assert!(d.body("p.part").is_some() && d.assembly("p.root").is_some());
    let ink::lang::Value::Field(f, _) = d.def("p.f").unwrap() else { panic!() };
    let ctx = Ctx::new(0.0, vec![3.0]);
    assert_eq!(eval_point(&Tape::new(&d.g, *f), &ctx, [4.0, 0.0, 0.0]), -1.0);
    let ink::lang::Value::Field(g, _) = d.def("p.g").unwrap() else { panic!() };
    assert_eq!(eval_point(&Tape::new(&d.g, *g), &ctx, [40.0, 0.0, 0.0]), -1.0);
    assert_eq!(d.items("p.root").unwrap().len(), 1);
    let ink::lang::Value::Frame(frame) = d.def("p.datum").unwrap() else { panic!() };
    assert_eq!(frame.t.map(|n| eval_point(&Tape::new(&d.g, n), &ctx, [0.0; 3])), [3.0, 0.0, 0.0]);
    std::fs::write(
        dir.join("missing.ink"),
        r#"
        (import "inner.ink" as p) (fn missing () 99) (def bad (p.missing))
    "#,
    )
    .unwrap();
    let e = ink::load_str(r#"(import "missing.ink" as p)"#, "t", &dir).err().expect("no nested p.missing");
    assert!(e.message.contains("unknown function"), "{e:?}");
}

#[test]
fn a_generated_part_loads_under_a_namespace() {
    let dir = crate::common::Scratch::new("ns-generated");
    std::fs::write(
        dir.join("family.ink"),
        r#"(import "std")
        (fn fam-profile (p) (subtract (polygon (get p "outline")) (if (> (len (get p "islands")) 0) (reduce min (map polygon (get p "islands"))) 1)))
        (fn fam-frame (g)
          (let ((roof (extrude-z (rounded-rect-2d (get g "length") (get g "width") 1) -3 0))
                (pockets (reduce min (map (lambda (p) (extrude-z (fam-profile p) -3.01 (- (get p "depth") 3))) (get g "pockets")))))
            (subtract roof pockets)))"#,
    )
    .unwrap();
    std::fs::write(
        dir.join("part.json"),
        r#"{"geometry": {"length": 30, "width": 20,
        "pockets": [{"outline": [[-5, -5], [5, -5], [5, 5], [-5, 5]], "islands": [[[-1, -1], [1, -1], [1, 1], [-1, 1]]], "depth": 1}]}}"#,
    )
    .unwrap();
    std::fs::write(
        dir.join("part.ink"),
        r#"(import "family.ink")
        (def spec (read-json "part.json"))
        (def g (get spec "geometry"))
        (def f (fam-frame g))
        (body part (shape f)
          (frame mount (at))
          (frame seat (at (rot-x 180) (move 0 0 -3)))
          (for i (range 2) (frame pilot-$i (at (move (* 8 i) 6 0))))
          (frame left (at (rot-x -90) (move 0 -10 -1.5))))
        (assembly root (instance driver part))
        (require roof-material (subset (probe 10 0 -1) (shape-of part)))"#,
    )
    .unwrap();
    let d = ink::load_str(r#"(import "part.ink" as p)"#, "t", &dir).unwrap_or_else(|e| panic!("{e:?}"));
    assert!(d.body("p.part").is_some());
    assert!(d.assembly("p.root").is_some());
}

#[test]
fn namespaced_parts_keep_their_families() {
    let dir = crate::common::Scratch::new("ns-fam");
    std::fs::create_dir_all(dir.join("a")).unwrap();
    std::fs::create_dir_all(dir.join("b")).unwrap();
    std::fs::write(dir.join("a/fam.ink"), "(import \"std\") (fn paint (r) (min (tag ball (sphere r)) (move (sphere 1) 9 0 0)))").unwrap();
    std::fs::write(dir.join("a/part.ink"), "(import \"std\") (import \"fam.ink\") (body p (shape (paint 2))) (def ball (shape-of p ball))").unwrap();
    std::fs::write(dir.join("b/fam.ink"), "(import \"std\") (fn paint (r) (box r r r))").unwrap();
    std::fs::write(dir.join("b/inner.ink"), "(import \"std\") (def size 3) (fn twice (s) (* 2 s))").unwrap();
    std::fs::write(dir.join("b/part.ink"), "(import \"std\") (import \"fam.ink\") (import \"inner.ink\" as in) (body p (shape (paint (in.twice (* 0.5 in.size)))))").unwrap();
    let d = ink::load_str(
        "(import \"std\") (import \"a/part.ink\" as a) (import \"b/part.ink\" as b) (fn paint (x) x)
         (def both (min (shape-of a.p) (move (shape-of b.p) 10 0 0)))",
        "t",
        &dir,
    )
    .unwrap_or_else(|e| panic!("{e:?}"));
    assert!(d.def("b.in.size").is_some(), "nested namespaces nest");
    assert!(d.def("a.ball").is_some(), "a construction tagged in the family resolves from the part");
    let ink::lang::Value::Field(f, _) = d.def("both").unwrap().clone() else { panic!() };
    let ctx = Ctx::new(0.0, vec![]);
    let t = Tape::new(&d.g, f);
    assert!((eval_point(&t, &ctx, [0.0, 0.0, 0.0]) + 2.0).abs() < 1e-9, "a's paint is a sphere");
    assert!((eval_point(&t, &ctx, [10.0, 0.0, 0.0]) + 1.5).abs() < 1e-9, "b's paint is a box of size 3");
}

#[test]
fn a_top_level_for_reads_the_names_before_it() {
    let num = |d: &Doc, name: &str| match d.def(name) {
        Some(ink::lang::Value::Field(f, _)) => d.g.as_const(*f).unwrap_or_else(|| panic!("{name} is no number")),
        _ => panic!("no def {name}"),
    };
    let d = doc("(def n 3) (for i (range n) (def v-$i (* 10 i)))
         (for i (range 2) (def m-$i (+ i 1)) (for j (range m-$i) (def c-$i-$j (+ (* 10 i) j))))
         (body b (shape (sphere 1)) (for i (range n) (attr a-$i i)))
         (assembly root (for i (range n) (instance u-$i b (at (move (* 3 i) 0 0)))))");
    assert_eq!((num(&d, "v-2"), num(&d, "c-1-1")), (20.0, 11.0));
    assert!(d.def("c-0-1").is_none(), "m-0 is 1: one c-0-j");
    assert_eq!((d.body("b").unwrap().attrs.len(), d.assembly("root").unwrap().instances.len()), (3, 3));
    let e = ink::load_str("(for i (range n) (def v-$i i))\n(def n 3)", "t", Path::new(ROOT)).err().unwrap();
    assert!(e.message.contains("unknown name 'n': it is defined at line 2, after this") && e.line == 1, "{e:?}");

    let dir = crate::common::Scratch::new("ns-for");
    std::fs::write(
        dir.join("part.ink"),
        "(import \"std\") (def n 2) (for i (range n) (def w-$i (* 10 i))) (def total (+ w-1 n))
         (body unit (shape (box 1 1 1))) (assembly root (for i (range n) (instance u-$i unit)))",
    )
    .unwrap();
    let d = ink::load_str("(import \"part.ink\" as p) (def n 7) (def w-1 100)", "t", &dir).unwrap_or_else(|e| panic!("{e:?}"));
    assert_eq!((num(&d, "p.total"), num(&d, "p.w-1"), num(&d, "w-1")), (12.0, 10.0, 100.0));
    assert_eq!(d.assembly("p.root").unwrap().instances.len(), 2);
}

#[test]
fn names_resolve_where_they_are_written() {
    let dir = crate::common::Scratch::new("scope");
    std::fs::create_dir_all(dir.join("lib")).unwrap();
    std::fs::write(dir.join("part.ink"), "(import \"std\") (fn bracket () (box 10 10 10))").unwrap();
    std::fs::write(dir.join("lib/part.ink"), "(fn part-radius () (get (read-json \"data.json\") \"radius\")) (def part-reader (lambda () (part-radius)))").unwrap();
    std::fs::write(dir.join("lib/data.json"), r#"{"radius": 1}"#).unwrap();
    std::fs::write(dir.join("data.json"), r#"{"radius": 100}"#).unwrap();
    std::fs::write(dir.join("a.ink"), "(import \"b.ink\")").unwrap();
    std::fs::write(dir.join("b.ink"), "(import \"a.ink\")").unwrap();
    let at = |src: &str, p: [f64; 3]| {
        let d = ink::load_str(src, "t", &dir).unwrap_or_else(|e| panic!("{e:?}"));
        let ink::lang::Value::Field(f, _) = d.def("v").unwrap().clone() else { panic!() };
        eval_point(&Tape::new(&d.g, f), &Ctx::new(0.0, d.params.iter().map(|p| p.default).collect()), p)
    };
    let corner = "(fn box (w d h) (max (- x w) (neg x) (- y d) (neg y) (- z h) (neg z)))";
    for src in [format!("(import \"std\") (import \"part.ink\" as p) {corner} (def v (p.bracket))"), format!("(import \"std\") {corner} (import \"part.ink\") (def v (bracket))")] {
        assert_eq!(at(&src, [0.0; 3]), -5.0, "{src}");
    }
    std::fs::write(dir.join("left.ink"), r#"(import "std") (fn box () 11) (fn left () (box)) (def left-lambda (lambda () (box)))"#).unwrap();
    std::fs::write(dir.join("right.ink"), r#"(import "std") (param box 22) (fn right () box)"#).unwrap();
    assert_eq!(at("(import \"left.ink\") (import \"right.ink\") (def box 33) (def v (+ (left) (right) (apply left-lambda (vec)) box))", [0.0; 3]), 77.0);
    let e = ink::load_str("(import \"left.ink\") (import \"right.ink\") (def box 33) (def box 44)", "t", &dir).err().unwrap();
    assert!(e.message.contains("already defined"), "{e:?}");
    std::fs::write(dir.join("early.ink"), "(def sphere 1)").unwrap();
    assert_eq!(at(r#"(import "early.ink") (param sphere 2) (def v sphere)"#, [0.0; 3]), 2.0);
    let sq = "(def v (polygon (vec (vec -1 -1) (vec 1 -1) (vec 1 1) (vec -1 1))))";
    assert_eq!(at(&format!("(import \"std\") (param here2 5) {sq}"), [0.0; 3]), -1.0);
    assert_eq!(at("(import \"lib/part.ink\") (def v (apply part-reader (vec)))", [0.0; 3]), 1.0);
    let err = |src: &str| ink::load_str(src, "t", &dir).err().unwrap_or_else(|| panic!("{src} loads"));
    for src in ["(import \"std\") (def sphere 1) (def sphere 2)", "(import \"std\") (param box 1) (def box 2)", "(import \"std\") (fn box (a) 1) (fn box (a) 2)"] {
        assert!(err(src).message.contains("is already defined, at t:1"), "{src}");
    }
    assert_eq!(at("(import \"std\") (fn f () (g)) (fn g () 2) (def v (f))", [0.0; 3]), 2.0);
    for src in ["(import \"std\") (fn f () (g))\n(def v (f))\n(fn g () 1)", &format!("(import \"std\")\n(def v (box 1 1 1))\n{corner}")] {
        let e = err(src);
        assert!(e.message.contains("it is defined at line 3, after this"), "{src}: {e:?}");
    }
    std::fs::write(dir.join("reads-up.ink"), "(fn up () size)").unwrap();
    let e = err("(def size 3) (import \"reads-up.ink\") (def v (up))");
    assert!(e.message.contains("unknown name 'size'") && e.hint.as_deref().unwrap_or("").contains("in a file this one does not import"), "{e:?}");
    let e = err("(import \"a.ink\")");
    assert!(e.message.starts_with("import cycle: ") && e.message.contains("a.ink -> ") && e.message.contains("b.ink -> ") && e.message.ends_with("a.ink"), "{e:?}");
}

#[test]
fn rest_arguments_make_combinators_variadic() {
    let ctx = Ctx::new(0.0, vec![]);
    let slab = |a: f64, b: f64| format!("(max (- {a} x) (- x {b}))");
    let (s0, s1, s2) = (slab(0.0, 10.0), slab(2.0, 3.0), slab(6.0, 7.0));
    for (src, inside, outside) in [
        (format!("(subtract {s0} {s1} {s2})"), vec![1.0, 4.0, 9.0], vec![2.5, 6.5, 11.0]),
        (format!("(min {s1} {s2} {})", slab(20.0, 21.0)), vec![2.5, 6.5, 20.5], vec![1.0, 4.0, 9.0]),
        (format!("(max {s0} {} {})", slab(-5.0, 4.0), slab(3.0, 30.0)), vec![3.5], vec![2.5, 4.5]),
        (format!("(subtract {s0} {s1})"), vec![1.0, 4.0, 6.5], vec![2.5, 11.0]),
    ] {
        let (_d, tape) = tape_of(&src);
        for &px in &inside {
            assert!(eval_point(&tape, &ctx, [px, 0.0, 0.0]) < 0.0, "{src}: {px} should be inside");
        }
        for &px in &outside {
            assert!(eval_point(&tape, &ctx, [px, 0.0, 0.0]) > 0.0, "{src}: {px} should be outside");
        }
    }
    let d = doc("(fn count (a rest ...) (+ a (len rest))) (def n (count 1 2 3 4)) (def m (count 1)) (def k ((lambda (xs ...) (len xs))))");
    for (name, v) in [("n", 4.0), ("m", 1.0), ("k", 0.0)] {
        let ink::lang::Value::Field(f, _) = d.def(name).unwrap().clone() else { panic!() };
        assert_eq!(d.g.as_const(f), Some(v), "{name}");
    }
    let err = |src: &str| ink::load_str(&format!("(import \"std\")\n{src}"), "t", Path::new(ROOT)).err().unwrap_or_else(|| panic!("{src} loads")).message;
    assert!(err("(fn two (a b more ...) a) (def a (two (sphere 1)))").contains("'two' takes 2 or more argument(s) (a b more ...), got 1"));
    assert!(err("(fn f (a ... b) a)").contains("'...' goes only at the end"));
    assert!(err("(fn f (...) 1)").contains("'...' follows the argument"));
}

#[test]
fn a_material_that_is_not_in_the_library_is_warned_about() {
    let d = doc(concat!(
        "(body a (shape (sphere 1)) (attr material \"aluminum-6061\") (attr material-note \"6061-T6, anodised\"))\n",
        "(body b (shape (sphere 1)) (attr material (data (E 1MPa) (nu 0.3))))\n",
        "(body c (shape (sphere 1)) (attr material \"ABS nominal; not characterized\"))"
    ));
    assert_eq!(d.load_warnings.len(), 1, "{:?}", d.load_warnings);
    let w = &d.load_warnings[0];
    assert!(w.starts_with("test:4: body 'c': material 'ABS nominal; not characterized' is not in std/materials.ink"), "{w}");
    assert!(w.contains("aluminum-6061") && w.contains("material-note"), "{w}");
    let refused = |src: &str| ink::load_str(&format!("(import \"std\")\n{src}"), "t", Path::new(ROOT)).err().unwrap_or_else(|| panic!("{src} loads"));
    for (src, to) in [
        ("(body a (shape (sphere 1)) (attr material \"Aluminium\"))", "aluminum-6061"),
        ("(body a (shape (sphere 1)) (attr material \"PETG\"))", "petg"),
        ("(def m (material delrin))", "pom"),
    ] {
        let e = refused(src);
        assert!(e.message.contains(&format!("is spelled '{to}'")) && e.hint.as_deref().is_some_and(|h| h.contains(&format!("write {to}"))), "{src}: {e:?}");
    }
}

#[test]
fn extrusion_strength_claim_uses_the_specification_minimum() {
    let a = check_doc(
        r#"
        (body coupon (shape (box 1 1 1)) (attr material "aluminum-6061"))
        (require coupon-safe (value (get (material aluminum-6061) "yield") >= 250))
    "#,
    )
    .asserts;
    assert_eq!(a[0].check.status, ink::claims::Status::Fails, "{:?}", a[0]);
}

#[test]
fn looks_are_read_at_load() {
    use ink::lang::look::Look;
    let d = doc("(body a (shape (sphere 1)) (attr color \"#FF8000\") (attr metallic 1) (attr roughness (select z 0 1)))");
    let look = Look::of(&d.body("a").unwrap().attrs);
    let rgb = look.color.unwrap().map(|c| d.g.as_const(c).unwrap());
    assert!(rgb[0] == 1.0 && (rgb[1] - 128.0 / 255.0).abs() < 1e-12 && rgb[2] == 0.0, "{rgb:?}");
    assert_eq!(look.metallic.and_then(|m| d.g.as_const(m)), Some(1.0));
    assert!(look.roughness.is_some_and(|r| d.g.as_const(r).is_none()) && look.transmission.is_none());
    let err = |attr: &str| {
        let e = ink::load_str(&format!("(import \"std\")\n(body a (shape (sphere 1))\n  {attr})"), "t", Path::new(ROOT)).err().unwrap_or_else(|| panic!("{attr} loads"));
        assert_eq!(e.line, 3, "{e:?}");
        e.message
    };
    assert!(err("(attr color \"#12345\")").contains("attr color: color \"#12345\" is not a colour: give \"#RRGGBB\""));
    assert!(err("(attr color (vec 200 30 30))").contains("color's red 200 is outside 0..1"));
    assert!(err("(attr color (vec 1 0))").contains("is not a colour"));
    assert!(err("(attr metallic \"shiny\")").contains("metallic \"shiny\" is not a number or a scalar field in 0..1"));
}

#[test]
fn inputs_are_never_silently_coerced() {
    let err = |src: &str| ink::load_str(&format!("(import \"std\")\n{src}"), "t", Path::new(ROOT)).err().unwrap_or_else(|| panic!("{src} loads")).message;
    for (src, says) in [
        ("(def a (range 1e308))", "range would produce 1e308 elements (limit 1e6)"),
        ("(def a (range 0 1 1e-9))", "range would produce 1000000000 elements"),
        ("(def a (linspace 0 1 1e308))", "limit 1e6"),
        ("(def a (range 0.9 2.9))", "range counts in whole numbers, got 0.9"),
        ("(def a (nth (vec 10 20) 0.9))", "an nth index must be a whole number"),
        ("(def a (slice (vec 10 20) 0.5))", "a slice index must be a whole number"),
        ("(def a \"C:\\part.stl\")", "unknown escape '\\p'"),
        ("(def a 1e999)", "outside the range of a double"),
        ("(def a 1e-400)", "outside the range of a double"),
        ("(def a ((lambda (a a) a) 1 2))", "duplicate argument 'a'"),
        ("(def a (+ (vec) (vec 1 2)))", "on vecs of lengths 0 and 2"),
        ("(def a (select (vec) 1))", "'select' takes 3 argument(s)"),
        ("(def a (- (vec) 1 2))", "'-' takes 2 argument(s)"),
        ("(def a (range (exp 1000) 0))", "range needs finite arguments"),
        ("(def a (sqrt (vec) 2))", "'sqrt' takes 1 argument(s), got 2"),
        ("(def a (grid-bake (sphere 1) (res -1)))", "(res h) expects a cell size above 0 and finite, got -1"),
        ("(def a (grid-bake (* 1e100 (sphere 1)) (res 1)))", "past the range of the grid's numbers"),
        ("(body b (shape (sphere 1))) (def a (+ b 1))", "'b' is a body, not a value"),
    ] {
        let m = err(src);
        assert!(m.contains(says), "{src}: {m}");
    }
    let ok = ink::load_str("(import \"std\") (def a (let ((r 1) (r (+ r 1))) r)) (def s \"a\\\"b\\\\c\") (def k 1e-300)", "t", Path::new(ROOT));
    assert!(ok.is_ok(), "a sequential let rebinds; known escapes and small numbers read: {:?}", ok.err());
    let e = ink::load_str("(fn f (a) (f a)) (def b (f 1))", "t", Path::new(ROOT)).err().unwrap();
    let frames = e.to_json()["called_from"].as_array().unwrap().clone();
    assert!(frames.len() == 2 && frames[0]["times"] == 255, "{frames:?}");
}

#[test]
fn errors_point_at_source_with_hints() {
    let e = ink::load_str("(import \"std\")\n(def a (sphere 1 2))", "t", Path::new(ROOT)).err().unwrap();
    assert!(e.message.contains("takes 1 argument"), "{}", e.message);
    assert_eq!(e.line, 2);
    let e = ink::load_str("(bodyy b (shape x))", "t", Path::new(ROOT)).err().unwrap();
    assert!(e.hint.unwrap().contains("body"));
    let e = ink::load_str("(def a (sphere 1))", "t", Path::new(ROOT)).err().unwrap();
    assert!(e.hint.unwrap().contains("import"));
    let e = ink::load_str("(fn f (a) (f a)) (def b (f 1))", "t", Path::new(ROOT)).err().unwrap();
    assert!(e.message.contains("recursion"));
    let e = ink::load_str("(import \"std\")\n\n(def b (bezier3-points (vec 0 0 0) (vec 1 0 0) (vec 1 1 0) (vec 2 2 0) \"x\"))", "t", Path::new(ROOT)).err().unwrap();
    assert_eq!(e.file, "std");
    let (f, file, line, _) = e.called_from.last().unwrap();
    assert_eq!((f.as_str(), file.as_str(), *line), ("bezier3-points", "t", 3), "{:?}", e.called_from);
}

#[test]
fn gradient_bounds_are_sound() {
    let ctx = Ctx::new(0.0, vec![]);
    let mut rng = Lcg(23);
    for src in ZOO {
        let (_d, tape) = tape_of(src);
        for _ in 0..200 {
            let c = [rng.range(-20.0, 20.0), rng.range(-20.0, 20.0), rng.range(-20.0, 20.0)];
            let s = rng.range(0.01, 6.0);
            let b = [I::new(c[0] - s, c[0] + s), I::new(c[1] - s, c[1] + s), I::new(c[2] - s, c[2] + s)];
            let g = eval_interval_grad(&tape, &ctx, b);
            let pts: Vec<[f64; 3]> = (0..64).map(|_| [rng.range(b[0].lo, b[0].hi), rng.range(b[1].lo, b[1].hi), rng.range(b[2].lo, b[2].hi)]).collect();
            for (p, gr) in pts.iter().zip(eval_grads(&tape, &ctx, &pts)) {
                if gr.iter().any(|v| !v.is_finite()) {
                    continue;
                }
                let tol = 1e-9 * (1.0 + gr[0].abs());
                assert!(g.v.lo - tol <= gr[0] && gr[0] <= g.v.hi + tol, "{src}: value at {p:?}");
                for k in 0..3 {
                    let d = gr[k + 1];
                    let t = 1e-9 * (1.0 + d.abs());
                    assert!(g.d[k].lo - t <= d && d <= g.d[k].hi + t, "{src}: d/d{k} = {d} at {p:?} outside [{}, {}]", g.d[k].lo, g.d[k].hi);
                }
            }
        }
    }
}

#[test]
fn undefined_cases_are_reported_with_their_construction() {
    let d = doc("(def f (+ (tag ratio (/ y x)) (tag log (ln (- 1 (square z)))) (sqrt (- 1 (square z)))))");
    let ink::lang::Value::Field(f, _) = d.def("f").unwrap().clone() else { panic!() };
    let t = Tape::new(&d.g, f);
    let ctx = Ctx::new(0.0, vec![]);
    assert_eq!(eval_point(&t, &ctx, [0.0, 3.0, 0.0]), 1.0);
    assert_eq!(eval_point(&t, &ctx, [0.0, 3.0, 2.0]), 0.0);
    let u = undefined_cases(&t, &ctx, &[[0.0, 3.0, 0.0], [0.0, 3.0, 2.0], [1.0, 3.0, 0.5]]);
    let name = |u: &Undefined| u.name.map(|k| d.g.tag_names[k as usize].clone());
    let div = u.iter().find(|u| u.what == "division by zero").unwrap();
    assert_eq!((div.count, name(div).as_deref()), (2, Some("ratio")));
    let log = u.iter().find(|u| u.what == "ln of a negative").unwrap();
    assert_eq!((log.count, name(log).as_deref(), log.at), (1, Some("log"), [0.0, 3.0, 2.0]));
    assert_eq!(u.len(), 2);
}

#[test]
fn an_undefined_case_in_constants_is_reported_where_a_value_depends_on_it() {
    let d = doc("(def c (- (segment-distance-at here2 (vec 1 0) (vec 1 0)) 1))");
    assert!(d.load_warnings.is_empty(), "{:?}", d.load_warnings);
    let ink::lang::Value::Field(f, _) = d.def("c").unwrap().clone() else { panic!() };
    let (t, ctx) = (Tape::new(&d.g, f), Ctx::new(0.0, vec![]));
    assert_eq!(eval_point(&t, &ctx, [1.0, 2.0, 0.0]), 1.0);
    assert!(undefined_cases(&t, &ctx, &[[1.0, 2.0, 0.0], [5.0, 0.0, 0.0]]).is_empty());
    let d = doc("(def f (+ (sphere 1) (ln -1)))\n(for i (range (/ 3 0)) (def k i))");
    let ink::lang::Value::Field(f, _) = d.def("f").unwrap().clone() else { panic!() };
    let u = undefined_cases(&Tape::new(&d.g, f), &Ctx::new(0.0, vec![]), &[[0.0; 3]]);
    assert_eq!(u.iter().map(|u| u.what).collect::<Vec<_>>(), ["ln of a negative"]);
    assert!(d.load_warnings.len() == 1 && d.load_warnings[0].starts_with("test:3: division by zero"), "{:?}", d.load_warnings);
}

#[test]
fn distances_are_one_lipschitz_from_the_rules_alone() {
    use ink::interval::{I, lipschitz};
    let ctx = Ctx::new(0.0, vec![]);
    let b = [I::new(1.0, 2.0), I::new(-3.0, -1.0), I::new(0.5, 4.0)];
    for src in
        ["(- (sqrt (+ (square x) (square y) (square z))) 3)", "(let ((u (+ (* 0.6 x) (* 0.8 y))) (v (- (* 0.8 x) (* 0.6 y)))) (- (sqrt (+ (square u) (square v) (square z))) 3))"]
    {
        let (_d, t) = tape_of(src);
        let l = lipschitz(&eval_interval_grad(&t, &ctx, b));
        assert!((1.0..1.0 + 1e-9).contains(&l), "{src}: {l}");
    }
}

#[test]
fn every_path_takes_one_derivative() {
    let fields = [
        "(warp baked (* 1e308 x) 0 0)",
        "(warp baked (+ (* 1.7 x) (* 0.3 y)) (* 1.3 (- y (* 0.2 z))) (+ z (* 0.4 x) (/ t 1s)))",
        "(diff (warp baked (* 2 x) (* 3 y) (+ z (* p x))) x)",
        "(diff (diff (warp baked (* x y) (- y z) (* p z)) y) z)",
        "(warp baked (* 1e200 (sin x)) (* 1e-200 y) (/ z (+ 1 (square p))))",
        "(min (* p x) (+ (* p x) y))",
        "(max (* p x) (- (* p x) y))",
        "(* 1e300 (min (* p x) (* p y)))",
        "(min (* 1e308 x) (+ (* 1.5e308 x) y))",
        "(sqrt (+ 1e-300 (* 1e300 (square x))))",
        "(/ (* 1e300 x) (+ y (* 1e-300 z) 3))",
        "(/ (+ x 1) (* 1e-200 (+ y 2)))",
        "(ln (+ 2 (* 1e-300 x) (* 1e300 (square y))))",
        "(atan2 (* 1e200 x) (+ y (* p z)))",
        "(atan (* 1e160 (+ x y)))",
        "(emax (- (abs x) 1) (- (abs (* p y)) 1))",
        "(pow (+ 2 (abs x)) (+ y p))",
        "(smooth-union (sphere 1) (move (box 1 1 1) 1 0 0) 0.5)",
        "(len2 (- (atan2 y x) pi) z)",
    ];
    let vars = ["x", "y", "z", "t", "p"];
    let mut src = "(param p 0.5) (def baked (grid-bake (rotate-z (box 3 2 1.5) 20) (res 0.25)))\n".to_string();
    for (i, f) in fields.iter().enumerate() {
        src += &format!("(def f{i} {f})\n");
        for v in vars {
            src += &format!("(def f{i}{v} (diff f{i} {v}))\n");
        }
    }
    let d = doc(&src);
    let tape = |d: &Doc, name: &str| {
        let ink::lang::Value::Field(f, _) = d.def(name).unwrap().clone() else { panic!("{name}") };
        Tape::new(&d.g, f)
    };
    let mut rng = Lcg(5);
    let mut pts: Vec<[f64; 3]> = vec![[0.0; 3], [1e-307, 0.0, 0.0], [-1.5e-308, 2e-308, 5e-324], [1.0, 1.0, 1.0], [0.0, 0.25, -0.5], [2.7e-162, 0.0, 0.0]];
    pts.extend((0..60).map(|_| [rng.range(-3.0, 3.0), rng.range(-3.0, 3.0), rng.range(-3.0, 3.0)]));
    for (t, p) in [(0.25, 5e-324), (-0.5, 0.75), (1e-310, 1e300)] {
        let ctx = d.ctx(&[("p".into(), p.into())], t).unwrap();
        for (i, f) in fields.iter().enumerate() {
            let tf = tape(&d, &format!("f{i}"));
            let dv: Vec<Tape> = vars.iter().map(|v| tape(&d, &format!("f{i}{v}"))).collect();
            let grads = eval_grads(&tf, &ctx, &pts);
            for (at, g) in pts.iter().zip(&grads) {
                let dual = eval_dual(&tf, &ctx, *at);
                assert_eq!(g[0], eval_point(&tf, &ctx, *at), "{f} at {at:?}");
                assert_eq!(dual[0], g[0], "{f} at {at:?}");
                for (k, v) in vars.iter().enumerate() {
                    let sym = eval_point(&dv[k], &ctx, *at);
                    assert!(!sym.is_nan());
                    assert_eq!(sym, dual[1 + k], "{f}: d/d{v} at {at:?}, t = {t}, p = {p}: symbolic against dual");
                    if k < 3 {
                        assert_eq!(sym, g[1 + k], "{f}: d/d{v} at {at:?}, t = {t}, p = {p}: symbolic against gradient");
                    }
                }
            }
        }
    }
    let ctx = d.ctx(&[("p".into(), 5e-324.into())], 0.0).unwrap();
    assert_eq!(eval_point(&tape(&d, "f5x"), &ctx, [0.0; 3]), 0.0);
    let slope = eval_grads(&tape(&d, "f0"), &ctx, &[[1e-307, 0.0, 0.0]])[0][1];
    assert!(slope.is_finite() && (0.99e308..1.01e308).contains(&slope), "{slope}");
}

#[test]
fn sampled_slope_ranges_are_finite() {
    let (_d, t) = tape_of("(move (rotate-z (grid-bake (torus-z 8 2) (res 0.5)) 30) 3 -2 1)");
    let ctx = Ctx::new(0.0, vec![]);
    let mut rng = Lcg(11);
    for _ in 0..400 {
        let p = [rng.range(-15.0, 15.0), rng.range(-15.0, 15.0), rng.range(-6.0, 8.0)];
        let gb = eval_interval_grad(&t, &ctx, p.map(|v| I::new(v - 0.2, v + 0.2)));
        assert!(gb.d.iter().all(|d| d.lo.is_finite() && d.hi.is_finite()), "unbounded slope at {p:?}: {:?}", gb.d);
    }
}

#[test]
fn ranges_hold_at_box_corners() {
    use ink::graph::{BinOp as B, UnOp as U};
    use ink::interval::{G, I, bin, g_bin, g_select, g_un, lipschitz};
    assert!(bin(B::Pow, I::point(0.0), I::point(-1.0)).0.contains(f64::INFINITY));
    let r = bin(B::Pow, I::point(-0.5), I::new(47.0, 47.0f64.next_up())).0;
    assert!(r.contains(-(0.5f64.powi(47))), "{r:?}");
    let x = G::coordinate(I::new(-0.01, 0.01), 0);
    assert!(lipschitz(&g_bin(B::Atan2, x, G::constant(-1.0))).is_infinite());
    let (x, y, z) = (G::coordinate(I::new(-1.0, 1.0), 0), G::coordinate(I::new(-1.0, 1.0), 1), G::coordinate(I::new(-1.0, 1.0), 2));
    assert!(lipschitz(&g_select(z, g_bin(B::Min, x, y), g_bin(B::Max, x, y), false)).is_infinite());
    let tiny = g_bin(B::Mul, G::coordinate(I::new(1e200, 2e200), 0), G::constant(1e-200));
    let norm = g_un(U::Sqrt, g_un(U::Square, tiny));
    assert!(lipschitz(&norm) >= 1e-200 && norm.d[0].contains(1e-200), "{norm:?}");
    let q = g_bin(B::Div, G::coordinate(I::new(1e-200, 2e-200), 0), G::constant(1e-200));
    assert!(q.d[0].contains(1e200), "{:?}", q.d[0]);
}

#[test]
fn atan2_ranges_hold_near_the_axes() {
    use ink::graph::{BinOp, atan2_f64};
    use ink::interval::bin;
    let at = |y: I, x: I| bin(BinOp::Atan2, y, x).0;
    for (t, limit) in [(1e-10, 1e-10), (0.002, 0.00199999733333975)] {
        for s in [1.0, -1.0] {
            let r = at(I::point(s * t), I::new(-1.0, 1.0));
            assert!(if s > 0.0 { r.lo < limit } else { r.hi > -limit }, "atan2({}, [-1, 1]): {r:?}", s * t);
        }
    }
    let mags = [1e-300, 1e-20, 1e-10, 2e-3, 0.5, 1.0, 3.0, 1e10, 1e300];
    let mut bad = Vec::new();
    for &y0 in &mags {
        for &y1 in mags.iter().filter(|&&m| m >= y0) {
            for &a in &mags {
                for &b in &mags {
                    for s in [1.0, -1.0] {
                        let (y, x) = (if s > 0.0 { I::new(y0, y1) } else { I::new(-y1, -y0) }, I::new(-a, b));
                        let r = at(y, x);
                        for (yc, xc) in [(y.lo, x.lo), (y.lo, x.hi), (y.hi, x.lo), (y.hi, x.hi)] {
                            let v = atan2_f64(yc, xc);
                            if !(r.lo <= v && v <= r.hi) {
                                bad.push((y, x, (yc, xc), v, r));
                            }
                        }
                    }
                }
            }
        }
    }
    assert!(bad.is_empty(), "{} corners outside their range, e.g. {:?}", bad.len(), &bad[..bad.len().min(3)]);
    for (y, x) in [(I::point(0.0), I::new(-3.0, -1.0)), (I::new(0.0, 2.0), I::new(-3.0, -1.0)), (I::point(-0.0), I::point(-1.0))] {
        let r = at(y, x);
        for (yc, xc) in [(y.lo, x.lo), (y.lo, x.hi), (y.hi, x.lo), (y.hi, x.hi)] {
            let v = atan2_f64(yc, xc);
            assert!(r.lo <= v && v <= r.hi, "atan2({yc}, {xc}) = {v} outside {r:?}");
        }
        assert!(r.lo >= atan2_f64(y.hi, x.hi) - 1e-14 && r.hi <= PI + 1e-14, "{r:?}");
    }
    let r = at(I::point(0.002), I::new(-1.0, 1.0));
    assert!(r.lo > 0.002 - 0.002f64.powi(3) / 3.0 - 1e-15 && r.hi < PI, "{r:?}");
}

#[test]
fn sampled_derivatives_hold_at_extreme_spacings() {
    use ink::graph::{Graph, Var};
    use ink::grid::GridData;
    for (h, c, want) in [(1e-170, f32::from_bits(1), 1.401298464324817e295), (1e170, f32::MAX, 3.402823466385289e-302), (1e-170, 0.0, 0.0)] {
        let data = Arc::new(GridData::new([0.0; 3], h, [2; 3], vec![0.0, 0.0, 0.0, c, 0.0, 0.0, 0.0, c]));
        let p = [0.5 * h; 3];
        let raw = data.component(p, 3);
        let mut g = Graph::new();
        let at = [Var::X, Var::Y, Var::Z].map(|v| g.var(v));
        let f = g.grid(data, at);
        let fx = g.diff(f, Var::X);
        let fxy = g.diff(fx, Var::Y);
        let tape = Tape::new(&g, fxy);
        let ctx = Ctx::new(0.0, vec![]);
        let (v, r) = (eval_point(&tape, &ctx, p), eval_interval(&tape, &ctx, p.map(I::point), None));
        let close = |a: f64| a == want || (a - want).abs() <= 1e-12 * want.abs();
        assert!(close(raw) && close(v) && r.contains(v), "h {h:e}, corner {c:e}: component {raw:e}, point {v:e}, range {r:?}");
    }
}

#[test]
fn grid_slope_ranges_survive_cancellation() {
    use ink::grid::GridData;
    use ink::interval::I;
    let big = 2f64.powi(54) as f32;
    let layer = [0.0f32, 1.0, big, big];
    let g = GridData::new([0.0; 3], 1.0, [2, 2, 2], layer.iter().chain(&layer).copied().collect());
    let v = g.component([0.5, 0.5, 0.0], 3);
    let b = g.component_bound([I::new(0.4, 0.6), I::new(0.4, 0.6), I::new(0.0, 0.0)], 3);
    assert!(b.contains(v) && b.contains(-1.0), "{v} {b:?}");
}

#[test]
fn sampled_ranges_are_exact_within_a_cell() {
    use ink::grid::GridData;
    use ink::interval::I;
    let g = GridData::new([0.0; 3], 1.0, [2, 2, 2], vec![-0.5, -0.5, -0.5, -0.5, 0.5, 0.5, 0.5, 0.5]);
    let r = g.component_bound([I::new(0.2, 0.3), I::new(0.2, 0.3), I::new(0.71, 0.76)], 0);
    assert!(r.lo >= 0.21 - 1e-9 && r.hi <= 0.26 + 1e-9 && r.contains(0.21) && r.contains(0.26), "{r:?}");
}

#[test]
fn sampled_ranges_hold_at_the_points_they_bound() {
    use ink::grid::GridData;
    let g = GridData::new([100.0; 3], 0.1, [2; 3], vec![0.0, 1.0, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0]);
    let p = [101.0; 3];
    assert!(g.component_bound(p.map(I::point), 0).contains(g.component(p, 0)));
    let mut bad = Vec::new();
    for origin in [0.0, 1.0, 10.0, 100.0, 1000.0, 1e6, 1e10] {
        for h in [0.1, 0.3, 1.0, 1e-6, 1e-100, 1e100] {
            for dims in [[2, 2, 2], [3, 3, 3], [1, 2, 3]] {
                let values = (0..dims.iter().product::<usize>()).map(|i| ((i * 37 % 17) as f32 - 8.0) * 1.3).collect();
                let g = GridData::new([origin; 3], h, dims, values);
                for mask in 0..8 {
                    for factor in [-1.0, 0.0, 0.3, 1.0, 1.5, 2.0, 3.0, 10.0] {
                        let p = [origin + factor * h; 3];
                        let (r, v) = (g.component_bound(p.map(I::point), mask), g.component(p, mask));
                        if v.is_finite() && !r.contains(v) {
                            bad.push((origin, h, dims, mask, factor, v, r));
                        }
                    }
                }
            }
        }
    }
    assert!(bad.is_empty(), "{} points outside their range, e.g. {:?}", bad.len(), &bad[..bad.len().min(3)]);
}

#[test]
fn reads_of_samples_are_one_node_only_when_the_same_quantity() {
    use ink::graph::{Fingerprint, Graph, Var};
    use ink::grid::{Band, GridData, Source};
    let h = 0.5;
    let band = Band { err: 0.25, outside: Some(0.5) };
    let source = Source {
        what: "cube.stl".into(),
        at: "test".into(),
        kind: "mesh",
        res: h,
        band: Some(band),
        measured: None,
        note: None,
        unit: "",
        span: None,
        component: None,
        undecided: None,
    };
    let values: Vec<f32> = (0..729).map(|n| ((n % 9) as f32 - 4.0).abs() + 0.1 * (n / 81) as f32).collect();
    let data = Arc::new(GridData::new([-2.0; 3], h, [9; 3], values).with_source(source));
    let mut g = Graph::new();
    let xyz = [Var::X, Var::Y, Var::Z].map(|v| g.var(v));
    let d = g.grid(data.clone(), xyz);
    let dx = g.diff(d, Var::X);
    let dy = g.diff(d, Var::Y);
    let (dxx, dyy, dxy, dyx) = (g.diff(dx, Var::X), g.diff(dy, Var::Y), g.diff(dx, Var::Y), g.diff(dy, Var::X));
    let d3 = g.diff(dxx, Var::X);
    let d4 = g.diff(d3, Var::X);
    let at = |g: &mut Graph, p: [f64; 3]| p.map(|v| g.constant(v));
    let (p1, p2) = (at(&mut g, [-2.5, -2.0, 0.0]), at(&mut g, [-2.0, -2.5, 0.0]));
    let (r1, r2) = (g.grid(data.clone(), p1), g.grid(data.clone(), p2));
    let ctx = Ctx::new(0.0, vec![]);
    let fp = |g: &Graph, f: u32| {
        let mut fp = Fingerprint::default();
        g.fingerprint(&[f], &[], false, &mut fp);
        fp.value()
    };
    let to = at(&mut g, [1.25, 1.3, 0.0]);
    for (a, b) in [(dxx, dyy), (d4, d3), (d4, dxx), (dxy, dyx), (r1, r2)] {
        let fixed = [a, b].map(|f| g.subst(f, &[(Var::X, to[0]), (Var::Y, to[1]), (Var::Z, to[2])]));
        for (a, b) in [(a, b), (fixed[0], fixed[1])] {
            let diff = g.sub(a, b);
            assert!(a != b && g.as_const(diff).is_none() && g.sources(&[diff]).len() == 1, "{a} {b}");
            assert_ne!(fp(&g, a), fp(&g, b));
            let p = [0.1, 0.2, 0.0];
            assert_eq!(eval_point(&Tape::new(&g, a), &ctx, p), eval_point(&Tape::new(&g, b), &ctx, p), "{a} {b}");
        }
    }
    let again = g.diff(dx, Var::X);
    let r1_again = g.grid(data, p1);
    assert!(again == dxx && r1_again == r1);
}

#[test]
fn linear_bounds_are_sound_over_boxes_and_far_sectors() {
    let extra = [
        "(rotate-x (max (- (abs y) (+ 4 (* 0.44 z))) (slab-z -2.5 0)) 180)",
        "(move (rotate-y (box 10 20 30) (* 40 (/ t 1s))) (* 5 (sin (* 1rad/s t))) 0 (* 3 (/ t 1s)))",
        "(min (abs (- x (* 3 y))) (max (+ x z) (- y 2)) (abs (+ (* 2 z) (/ t 1s))))",
        "(repeat-polar (rotate-x (move (box 6 2 1) 20 0 0) 30) 10)",
        "(repeat-polar (move (repeat-polar (move (rotate-y (box 2 1 1) 20) 4 0 0) 6) 18 0 0) 8)",
        "(- (/ (* x y) (+ 1 (len3 x y z))) (atan2 (* x z) (+ 1 (square y))))",
        "(emax (- (sqrt (+ (abs x) 1)) 3) (min (- y z) (* z (- z 4))))",
        "(- (/ (+ 2 z) (+ 3 (square x))) (* (len2 x y) (sin (* 1rad/s t))))",
    ];
    let span = Ctx { t_span: Some((0.0, 1.0)), ..Ctx::new(0.5, vec![]) };
    let mut rng = Lcg(19);
    for src in ZOO.iter().chain(&extra) {
        let (_d, tape) = tape_of(src);
        for k in 0..200 {
            let mut pts = Vec::new();
            let region = if k % 2 == 0 {
                let c = [rng.range(-20.0, 20.0), rng.range(-20.0, 20.0), rng.range(-20.0, 20.0)];
                let s = rng.range(0.01, 8.0);
                for _ in 0..32 {
                    pts.push(c.map(|v| rng.range(v - s, v + s)));
                }
                Region::Box(c.map(|v| I::new(v - s, v + s)))
            } else {
                let c = [rng.range(-20.0, 20.0), rng.range(-20.0, 20.0), rng.range(-20.0, 20.0)];
                let r = [rng.range(1.0, 30.0), rng.range(1.0, 30.0), rng.range(1.0, 30.0)];
                let (axis, side) = ((k / 2) % 3, if rng.next() < 0.5 { -1.0 } else { 1.0 });
                let q: [I; 3] = std::array::from_fn(|a| {
                    if a == axis {
                        I::point(side)
                    } else {
                        let (u, w) = (rng.range(-1.0, 1.0), rng.range(0.0, 0.5));
                        I::new(u, (u + w).min(1.0))
                    }
                });
                let s0 = rng.range(1.0, 100.0);
                let s1 = if rng.next() < 0.3 { f64::INFINITY } else { s0 * rng.range(1.0, 5.0) };
                for _ in 0..32 {
                    let s = rng.range(s0, s1.min(1e3 * s0));
                    pts.push(std::array::from_fn(|a| c[a] + r[a] * s * rng.range(q[a].lo, q[a].hi)));
                }
                Region::Sector { c, r, q, s: I::new(s0, s1) }
            };
            let b = eval_interval_linear(&tape, &span, &region, None);
            for p in pts {
                let t = rng.next();
                let f = eval_point(&tape, &Ctx::new(t, vec![]), p);
                if f.is_nan() {
                    continue;
                }
                let tol = 1e-9 * (1.0 + f.abs());
                assert!(b.lo - tol <= f && f <= b.hi + tol, "{src}: f({p:?}, t {t}) = {f} outside [{}, {}] over {region:?}", b.lo, b.hi);
            }
        }
    }
}

#[test]
fn twist_extents_cover_the_whole_field_and_scope() {
    let extent = |src: &str, span| {
        let d = doc(&format!("(body part (shape {src}))"));
        let mut ctx = d.ctx(&[], 0.0).unwrap();
        ctx.t_span = span;
        query::extent(&Arc::new(Tape::new(&d.g, d.body("part").unwrap().shape)), &ctx, ink::lang::DEFAULT_DOMAIN)
    };
    use query::Extent::{Bounded, Unbounded};
    for src in [
        "(twist-z (move (box 10 6 20) 400 0 0) -720)",
        "(min (move (twist-z (box 20 20 40) 2) 100 0 0) (move (twist-z (box 20 20 40) -3) -100 0 0))",
        "(move (twist-z (sphere 300) 1) 100 0 0)",
        "(move (twist-z (sphere 300) 1) 199.999 0 0)",
        "(move (twist-z (sphere 300) 1e-6) 100 0 0)",
        "(move (twist-z (sphere 300) 1e6) 100 0 0)",
        "(move (twist-z (cylinder-z 300 40) 1) 199.999 0 0)",
        "(move (twist-z (torus-z 250 50) 1) 199.999 0 0)",
        "(move (twist-z (cone-z 100 300 -20 20) 1) 100 0 0)",
        "(move (rotate-x (twist-z (sphere 300) 1) 30) 100 0 0)",
        "(move (twist-z (move (box 20 20 40) 300 0 0) 2) 100 0 0)",
        "(move (twist-z (move (sphere 100) 200 0 0) 1) 199 0 0)",
        "(move (twist-z (min (sphere 300) (box 100 100 100)) 1) 100 0 0)",
        "(move (twist-z (sphere 300) -1e-6) 100 0 0)",
        "(move (twist-z (sphere 300) -1e6) 100 0 0)",
        "(move (twist-z (sphere 300) 0.37) 100 0 0)",
        "(move (twist-z (sphere 300) -45) 100 0 0)",
        "(move (twist-z (sphere 300) 1e305) 100 0 0)",
        "(move (rotate-x (twist-z (sphere 300) 1e305) 30) 100 0 0)",
    ] {
        assert!(matches!(extent(src, None), Bounded(..)), "{src}");
    }
    let warp = |angle: &str| format!("(let ((a (deg->rad {angle}))) (warp (box 20 20 40) (+ (* (cos a) x) (* (sin a) y)) (- (* (cos a) y) (* (sin a) x)) z))");
    for (src, z) in [
        ("(twist-z (box 20 20 40) 1e308)".to_string(), 10.0),
        ("(twist-z (sphere 300) 1e306)".into(), -191.0),
        ("(move (twist-z (sphere 300) 1e308) 100 0 0)".into(), 10.0),
        ("(move (twist-z (sphere 300) -1e308) 100 0 0)".into(), 10.0),
        ("(move (twist-z (sphere 300) 1e306) 100 0 0)".into(), 191.0),
        (warp("(+ (* 1e307 z) (* 1e307 z))"), 10.0),
        (warp("(- (* 1e307 z) (* -1e307 z))"), 10.0),
        (warp("(square (* 1e154 z))"), 10.0),
    ] {
        let d = doc(&format!("(body part (shape {src}))"));
        let solid = eval_point(&Tape::new(&d.g, d.body("part").unwrap().shape), &d.ctx(&[], 0.0).unwrap(), [1000.0, 0.0, z]);
        assert!(solid < 0.0, "{src}: {solid}");
        assert_eq!(extent(&src, None), Unbounded, "{src}");
    }
    for src in [
        "(twist-z (min (box 20 20 40) (move (sphere 3) 900 0 0)) 2)",
        "(move (twist-z (min (sphere 300) (move (sphere 5) 450 0 0)) 1) 100 0 0)",
        "(move (twist-z (sphere 300) 1) 200.001 0 0)",
        "(move (twist-z (sphere 300) 1) 201 0 0)",
        "(move (twist-z (cylinder-z 300 40) 1) 200.001 0 0)",
        "(move (twist-z (move (box 20 20 40) 300 0 0) 2) 190 0 0)",
        "(move (twist-z (move (sphere 100) 200 0 0) 1) 200.001 0 0)",
        "(move (twist-z (box 20 20 40) 2) 495 0 0)",
        "(twist-z (rect-2d 20 20) 2)",
        "(twist-z (slab-z -10 10) 1)",
        "(twist-z (cylinder-z 10 1e9) 1)",
        "(let ((a (deg->rad (* 2 z)))) (warp (box 20 20 50) (+ (* (cos a) x) (* (sin a) y)) (+ (* (cos a) y) (* (sin a) x)) z))",
        "(twist-z (box 20 20 40) (select z (ln 0) 2))",
        "(move (twist-z (sphere 300) (/ 1 z)) 100 0 0)",
    ] {
        assert_eq!(extent(src, None), Unbounded, "{src}");
    }
    let moving = "(twist-z (move (box 20 20 40) (* 900 (/ t 1s)) 0 0) 2)";
    assert!(matches!(extent(moving, None), Bounded(..)));
    assert_eq!(extent(moving, Some((0.0, 1.0))), Unbounded);
    let moving_in = "(move (twist-z (sphere 300) (+ 1 (* 2 (/ t 1s)))) (* 150 (/ t 1s)) 0 0)";
    assert!(matches!(extent(moving_in, Some((0.0, 1.0))), Bounded(..)));
    let moving_out = "(move (twist-z (sphere 300) 1) (* 250 (/ t 1s)) 0 0)";
    assert_eq!(extent(moving_out, Some((0.0, 1.0))), Unbounded);
}

#[test]
fn extents_find_material_anywhere_and_say_when_they_cannot() {
    let window = ink::lang::DEFAULT_DOMAIN;
    let extent = |src: &str| {
        let mut d = doc(&format!("(body b (shape {src}))\n(assembly q (instance i b (at (rot-z 17) (rot-y (* 30 (+ 1 (/ t 1s)))))))"));
        let ctx = d.ctx(&[], 0.0).unwrap();
        let i = d.items("q").unwrap().remove(0);
        let f = d.placed_field(&i);
        query::extent(&Arc::new(Tape::new(&d.g, f)), &ctx, window)
    };
    let bounded = |src: &str| matches!(extent(src), query::Extent::Bounded(..));
    match extent("(move (sphere 1) 20000000 0 0)") {
        query::Extent::Bounded(lo, hi) => assert!(lo[0] < 2e7 && hi[0] > 2e7, "{lo:?} {hi:?}"),
        e => panic!("{e:?}"),
    }
    for src in [
        "(rotate-z (rotate-y (rotate-x (box 10 20 30) 30) 40) 50)",
        "(rotate-x (cylinder-z 30 20) -90)",
        "(- (segment-distance-at here (vec 0 0 7.5) (vec 0 10 7.5)) 2.3)",
        "(blend (sphere 5) (box 8 8 8) 0.3)",
        "(smooth-union (sphere 5) (move (box 8 8 8) 6 0 0) 2)",
        "(max (twist-z (box 8 8 24) 3) (cylinder-z 7 26))",
        "(twist-z (box 8 8 24) 3)",
        "(max x (sphere 1e5))",
        "(max (rotate-x (max (- (abs y) (+ 4 (* 0.44 z))) (slab-z -2.5 0)) 180) (- (abs (- x 3)) 7.5))",
        "(repeat-polar (rotate-x (move (box 6 2 1) 20 0 0) 30) 10)",
        "(repeat-polar (move (rotate-y (repeat-polar (move (rotate-x (box 2 1 1) 20) 4 0 0) 6) 15) 18 0 0) 8)",
    ] {
        assert!(bounded(src), "{src}: {:?}", extent(src));
    }
    for src in ["x", "(gyroid 10)"] {
        assert_eq!(extent(src), query::Extent::Unbounded, "{src}");
    }
    let d = doc("(def u (min (max (slab-z 1 2) (- 1 y) (- y 2) (- (abs (* z x)) 5)) (move (rotate-z (rotate-y (rotate-x (box 10 20 30) 30) 40) 50) 40 0 0)))");
    let Some(ink::lang::Value::Field(u, _)) = d.def("u") else { panic!() };
    let ctx = d.ctx(&[], 0.0).unwrap();
    match query::extent(&Arc::new(Tape::new(&d.g, *u)), &ctx, window) {
        query::Extent::Bounded(lo, hi) => assert!(lo[0] <= -5.0 && hi[0] >= 5.0, "{lo:?} {hi:?}"),
        e => panic!("{e:?}"),
    }
    let d = doc("(fn dup (f i) (min f (tag alias f)))\n(def u (fold dup (sphere 1) (range 40)))");
    let Some(ink::lang::Value::Field(u, _)) = d.def("u") else { panic!() };
    let ctx = d.ctx(&[], 0.0).unwrap();
    assert!(matches!(query::extent(&Arc::new(Tape::new(&d.g, *u)), &ctx, window), query::Extent::Bounded(..)));
    let d = doc("(def ball (move (sphere 1e-8) 5e-7 0 0))");
    let Some(ink::lang::Value::Field(ball, _)) = d.def("ball") else { panic!() };
    let ctx = d.ctx(&[], 0.0).unwrap();
    for window in [([-1e-9; 3], [1e-9; 3]), ([-1e-9, -1.0, -1.0], [1e-9, 1.0, 1.0])] {
        match query::extent(&Arc::new(Tape::new(&d.g, *ball)), &ctx, window) {
            query::Extent::Bounded(lo, hi) => assert!(lo[0] <= 4.9e-7 && hi[0] >= 5.1e-7, "{lo:?} {hi:?}"),
            e => panic!("{window:?}: {e:?}"),
        }
    }
}

#[test]
fn an_intersections_extent_is_its_cheapest_decided_members() {
    let window = ink::lang::DEFAULT_DOMAIN;
    let row: Vec<String> = (0..24).map(|k| format!("(move (sphere 1) {} 0 0)", 10 * k)).collect();
    for r in 1..=8 {
        let d = doc(&format!("(def f (max (min {}) (+ (sphere 1) {r}) x))", row.join(" ")));
        let Some(ink::lang::Value::Field(f, _)) = d.def("f") else { panic!() };
        let ctx = d.ctx(&[], 0.0).unwrap();
        assert_eq!(query::extent(&Arc::new(Tape::new(&d.g, *f)), &ctx, window), query::Extent::Empty, "ball grown {r}");
    }
}

fn rounding_trap(g: &mut ink::graph::Graph, p: ink::graph::NodeId) -> ink::graph::NodeId {
    let pp = g.mul(p, p);
    let two = g.constant(2.0);
    let one = g.constant(1.0);
    let tp = g.mul(two, p);
    let lin = g.sub(tp, one);
    g.sub(pp, lin)
}

#[test]
fn ranged_params_bound_over_their_spans() {
    use ink::graph::{Graph, Var};
    let mut g = Graph::new();
    let p = g.var(Var::Param(0));
    let pp = g.mul(p, p);
    let tape = Tape::new(&g, pp);
    let b = [I::point(0.0); 3];
    assert_eq!(eval_interval(&tape, &Ctx::new(0.0, vec![1.0]), b, None), I::point(1.0));
    let r = Ctx { p_spans: ParamSpans::new([(0, (1.0, 3.0))]), ..Ctx::new(0.0, vec![1.0]) };
    let v = eval_interval(&tape, &r, b, None);
    assert!(v.lo <= 1.0 && v.hi >= 9.0, "{v:?}");
    let gv = eval_interval_grad(&tape, &r, b);
    assert!(gv.v.lo <= 1.0 && gv.v.hi >= 9.0 && gv.d.iter().all(|d| *d == I::point(0.0)), "{gv:?}");
}

#[test]
fn a_ranged_param_narrowed_to_a_value_keeps_its_real_meaning() {
    use ink::graph::{Graph, Var};
    let (q, tiny) = (1.0 + 2f64.powi(-27), 2f64.powi(-54));
    let mut g = Graph::new();
    let p = g.var(Var::Param(0));
    let f = rounding_trap(&mut g, p);
    let tape = Tape::new(&g, f);
    let b = [I::point(0.0); 3];
    assert_eq!(eval_interval(&tape, &Ctx::new(0.0, vec![q]), b, None), I::point(0.0));
    let one = Ctx { p_spans: ParamSpans::new([(0, (q, q))]), ..Ctx::new(0.0, vec![q]) };
    assert!(eval_interval(&tape, &one, b, None).contains(tiny));
    let wide = Ctx { p_spans: ParamSpans::new([(0, (1.0, 2.0))]), ..Ctx::new(0.0, vec![q]) };
    assert!(eval_interval(&tape, &wide.point(), b, None).contains(tiny));
    assert!(eval_interval_grad(&tape, &wide.point(), b).v.contains(tiny));
}

#[test]
fn a_branch_picked_over_a_span_keeps_reading_its_param() {
    use ink::graph::{Graph, Var};
    use ink::tape::BOTH;
    let (q, tiny) = (1.0 + 2f64.powi(-27), 2f64.powi(-54));
    let mut g = Graph::new();
    let (p, qv, two) = (g.var(Var::Param(0)), g.var(Var::Param(1)), g.constant(2.0));
    let s = g.select(p, qv, two);
    let f = rounding_trap(&mut g, s);
    let tape = Tape::new(&g, f);
    let ctx = Ctx { p_spans: ParamSpans::new([(0, (-2.0, -1.0))]), ..Ctx::new(0.0, vec![-1.5, q]) };
    let b = [I::point(0.0); 3];
    let mut ch = vec![BOTH; tape.len()];
    assert!(eval_interval(&tape, &ctx, b, Some(&mut ch)).contains(tiny));
    let sub = tape.simplify(&ch);
    assert!(sub.len() < tape.len());
    for t in [&sub, &sub.cone(sub.len() - 1)] {
        let v = eval_interval(t, &ctx, b, None);
        assert!(v.contains(tiny), "{v:?}");
    }
}

struct Twice;
impl Derive for Twice {
    fn owns(&self) -> &[u32] {
        &[1]
    }
    fn reads(&self) -> &[u32] {
        &[0]
    }
    fn derive(&self, ctx: &mut Ctx) {
        let (lo, hi) = ctx.p_spans.get(0).unwrap();
        ctx.p_spans.set_span(1, (2.0 * lo, 2.0 * hi));
        ctx.params[1] = 2.0 * ctx.params[0];
    }
    fn rates(&self, _: &Ctx) -> Vec<Vec<f64>> {
        vec![vec![2.0]]
    }
}

#[test]
fn derived_params_follow_the_spans_they_are_derived_from() {
    use ink::graph::{Graph, Var};
    let mut ctx = Ctx::new(0.0, vec![0.5, 1.0]);
    ctx.p_spans = ParamSpans::new([(0, (0.0, 1.0))]).derived(Arc::new(Twice), &[(1, (0.0, 2.0))]);
    let lo = ctx.with_param(0, (0.0, 0.5));
    assert_eq!((lo.p_spans.get(1), lo.params[1]), (Some((0.0, 1.0)), 0.5));
    let mid = ctx.param_mids();
    assert_eq!(mid.p_spans.get(1), Some((1.0, 1.0)));
    let mut w = ctx.clone();
    w.params[0] = 0.8;
    assert_eq!(w.point().p_spans.get(1), Some((1.6, 1.6)));
    assert_eq!(w.into_scope().params[1], 1.6);
    w.params[0] = 3.0;
    assert_eq!(w.point().p_spans.get(1), Some((6.0, 6.0)));
    assert_eq!(ctx.p_spans.values(&ctx.params), vec![(0, 0.5)]);
    assert_eq!(ctx.p_spans.sources(1), vec![0]);
    let mut g = Graph::new();
    let (x, u) = (g.var(Var::X), g.var(Var::Param(1)));
    let f = g.sub(x, u);
    let tape = Tape::new(&g, f);
    assert_eq!(ink::scope::read_params(&tape, &ctx), vec![0]);
    let v = eval_interval(&tape, &ctx, [I::point(0.0); 3], None);
    assert!(v.lo <= -2.0 && v.hi >= 0.0, "{v:?}");
    let (_, d) = eval_interval_rates(&tape, &ctx, [I::new(0.0, 1.0), I::point(0.0), I::point(0.0)], &Inputs { t: false, params: vec![1] });
    assert!(d[0].contains(-1.0) && d[0].hi - d[0].lo < 1e-12, "{d:?}");
    let mut grad = vec![0.0, -1.0];
    ctx.p_spans.chain(&ctx, &mut grad);
    assert_eq!(grad[0], -2.0);
}

#[test]
fn ranged_derivatives_are_eval_duals_own() {
    use ink::graph::{Graph, UnOp, Var};
    let mut g = Graph::new();
    let (x, y) = (g.var(Var::X), g.var(Var::Y));
    let ps: Vec<_> = (0..5).map(|k| g.var(Var::Param(k))).collect();
    let a = g.mul(x, ps[0]);
    let s = g.un(UnOp::Sin, ps[1]);
    let b = g.mul(s, ps[2]);
    let c = g.mul(ps[3], y);
    let d = g.mul(ps[4], ps[4]);
    let (ab, cd) = (g.add(a, b), g.max(c, d));
    let f = g.sub(ab, cd);
    let tape = Tape::new(&g, f);
    let mut ctx = Ctx::new(0.3, vec![0.5, 1.0, 2.0, -1.5, 0.7]);
    ctx.p_spans = ParamSpans::new([(0, (0.0, 1.0)), (3, (-2.0, -1.0))]).derived(Arc::new(Twice), &[(1, (0.0, 2.0))]);
    let p = [1.25, -0.75, 0.5];
    let (all, ranged) = (eval_dual(&tape, &ctx, p), eval_dual_ranged(&tape, &ctx, p));
    assert_eq!(all.len(), ranged.len());
    for (j, (u, v)) in all.iter().zip(&ranged).enumerate() {
        let along = j == 0 || [0, 1, 3].contains(&(j as i64 - 5));
        assert_eq!(v.to_bits(), if along { u.to_bits() } else { 0f64.to_bits() }, "entry {j}: {all:?} {ranged:?}");
    }
    assert!(all[5 + 2] != 0.0 && all[1] != 0.0, "{all:?}");
}

#[test]
fn centred_lower_bounds_hold_through_shifts_negations_and_choices() {
    let ctx = Ctx::new(0.0, vec![]);
    let fields = [
        "(- (max (sphere 6) (- 2 z)) 0.3)",
        "(max (box 10 10 10) (neg (min (cylinder-z 2 20) (move (sphere 3) 4 0 0))))",
        "(max (cylinder-z 8 6) (neg (max (- (len2 x (- z (clamp z -2 2))) 2) (- 1 y))))",
        "(min (max (sphere 5) (- z 1)) (box 3 3 12))",
        "(+ 0.7 (neg (min (max (- x 1) (- y 2)) (max (- 0 x) (- z 3)))))",
        "(max (- 3 (abs y)) (- (+ (* 0.5 x) (* 0.8660254037844386 z)) 4) (- 1 (+ (* 0.5 x) (* 0.8660254037844386 z))))",
        "(max (slab-z 0 1) (- (slab-z 1.5 3) 0.4))",
    ];
    let mut rng = Lcg(31);
    let boxes = |rng: &mut Lcg| -> [I; 3] {
        let c = [rng.range(-12.0, 12.0), rng.range(-12.0, 12.0), rng.range(-12.0, 12.0)];
        let s = rng.range(0.01, 6.0);
        std::array::from_fn(|k| match (rng.next() < 0.15, rng.next() < 0.5) {
            (true, true) => I::new(c[k] - s, f64::INFINITY),
            (true, false) => I::new(f64::NEG_INFINITY, c[k] + s),
            _ => I::new(c[k] - s, c[k] + s),
        })
    };
    let point = |rng: &mut Lcg, b: &[I; 3]| -> [f64; 3] {
        std::array::from_fn(|k| match (b[k].lo.is_finite(), b[k].hi.is_finite()) {
            (true, true) => rng.range(b[k].lo, b[k].hi),
            (true, false) => rng.range(b[k].lo, b[k].lo + 40.0),
            (false, true) => rng.range(b[k].hi - 40.0, b[k].hi),
            _ => rng.range(-40.0, 40.0),
        })
    };
    for src in fields {
        let (_d, tape) = tape_of(src);
        for _ in 0..300 {
            let b = boxes(&mut rng);
            let Some(lo) = centred_lower_max(&[(&tape, 0.0)], &ctx, b) else { continue };
            for _ in 0..48 {
                let p = point(&mut rng, &b);
                let f = eval_point(&tape, &ctx, p);
                assert!(lo <= f + 1e-9 * (1.0 + f.abs()), "{src}: lower bound {lo} above f({p:?}) = {f} over {b:?}");
            }
        }
    }
    for (a, b, s) in
        [("(sphere 5)", "(neg (sphere 5.5))", 0.4), ("(slab-z 0 1)", "(slab-z 1.5 3)", 0.45), ("(box 6 6 6)", "(neg (min (move (box 6 6 6) 0.2 0 0) (cylinder-z 1 9)))", 0.1)]
    {
        let ((_da, ta), (_db, tb)) = (tape_of(a), tape_of(b));
        for _ in 0..300 {
            let bx = boxes(&mut rng);
            let Some(lo) = centred_lower_max(&[(&ta, 0.0), (&tb, s)], &ctx, bx) else { continue };
            for _ in 0..48 {
                let p = point(&mut rng, &bx);
                let f = eval_point(&ta, &ctx, p).max(eval_point(&tb, &ctx, p) - s);
                assert!(lo <= f + 1e-9 * (1.0 + f.abs()), "max({a}, {b} - {s}): lower bound {lo} above {f} at {p:?} over {bx:?}");
            }
        }
    }
}

#[test]
fn intersections_of_unbounded_shapes_are_proven_empty_everywhere() {
    let ctx = Ctx::new(0.0, vec![]);
    let window = ([-500.0; 3], [500.0; 3]);
    let turned = |s: &str| format!("(rotate-x (rotate-z {s} 25) 30)");
    let cases = [
        ("(max (slab-z 43.99 50.01) (- (slab-z 63.99 70.01) 13.9))".to_string(), true),
        (format!("(max {} {})", turned("(slab-z 0 1)"), turned("(slab-z 1.5 3)")), true),
        ("(max (slab-z 0 1) (slab-z 1.5 3) (- 2 x))".to_string(), true),
        ("(max (slab-z 43.99 50.01) (- (slab-z 63.99 70.01) 13.981))".to_string(), false),
        ("(max (slab-z 0 1) (slab-z 0.9 3))".to_string(), false),
        ("(max (slab-z 0 1) (max (neg x) (- x 1)))".to_string(), false),
    ];
    for (src, empty) in cases {
        let (_d, tape) = tape_of(&src);
        let e = query::extent(&Arc::new(tape), &ctx, window);
        assert_eq!(e == query::Extent::Empty, empty, "{src}: {e:?}");
    }
}

#[test]
fn first_order_bounds_refuse_more_choices_than_they_can_count() {
    let ctx = Ctx::new(0.0, vec![]);
    let (_d, tape) = tape_of("(reduce max (map (lambda (i) (reduce min (map (lambda (j) (+ x (+ 1000 (* 16 i) j))) (range 16)))) (range 16)))");
    let yz = I::new(-1.0, 1.0);
    for b in [[I::new(-2010.0, -1990.0), yz, yz], [I::new(-1250.0, -1230.0), yz, yz], [I::new(f64::NEG_INFINITY, 0.0), yz, yz], [I::ENTIRE; 3]] {
        let least = b[0].lo + 1240.0;
        let lo = centred_lower_max(&[(&tape, 0.0)], &ctx, b).unwrap_or(f64::NEG_INFINITY);
        assert!(lo <= least, "{b:?}: {lo} above the field's least, {least}");
        assert!(!centred_at_least(&[(&tape, 0.0)], &ctx, b, (least + 1.0).max(0.0)), "{b:?}");
    }
    assert_ne!(query::extent(&Arc::new(tape), &ctx, ([-500.0; 3], [500.0; 3])), query::Extent::Empty);
    let (tx, rx) = std::sync::mpsc::channel();
    std::thread::spawn(move || {
        let (_d, tape) = tape_of("(- (fold (lambda (a i) (max a (+ a 1))) x (range 40)) 0.5)");
        let b = [I::new(-50.0, -45.0), yz, yz];
        tx.send(centred_lower_max(&[(&tape, 0.0)], &ctx, b).is_none_or(|lo| lo <= -50.0 + 39.5)).ok();
    });
    assert_eq!(rx.recv_timeout(std::time::Duration::from_secs(30)), Ok(true));
}

#[test]
fn clearance_pairs_prove_thin_margins_with_coarse_cells() {
    let d = doc("(def plate (subtract (box 40 40 10) (cylinder-z 5.5 100))) (def pin (cylinder-z 5 30))");
    let t = |n: &str| {
        let ink::lang::Value::Field(f, _) = d.def(n).unwrap().clone() else { panic!() };
        Arc::new(Tape::new(&d.g, f))
    };
    let ctx = Ctx::new(0.0, vec![]);
    let (lo, hi) = ([-6.0, -6.0, -6.0], [6.0, 6.0, 6.0]);
    assert!(matches!(query::clearance(&[query::Way { grown: t("plate"), covered: t("pin"), lo, hi, swapped: false }], &ctx, 0.49, 0.1, query::BOXES).0, Verdict::Proven));
    match query::clearance(&[query::Way { grown: t("plate"), covered: t("pin"), lo, hi, swapped: false }], &ctx, 0.505, 0.1, query::BOXES).0 {
        Verdict::Disproven { value, .. } => assert!((0.5 - 1e-9..0.505).contains(&value), "{value}"),
        v => panic!("0.505 should be disproven: {v:?}"),
    }
}

#[test]
fn jumps_bound_as_choices_hold_the_field() {
    let cases = [
        "(repeat-polar (move (box 6 2 1) 20 0 0) 9)",
        "(repeat-polar (rotate-x (move (box 6 2 1) 20 0 0) 30) 10)",
        "(repeat-polar (move (repeat-polar (move (box 2 1 1) 4 0 0) 6) 18 0 0) 8)",
        "(repeat-x (sphere 4) 10)",
        "(warp (box 9 0.7 12) (- x (* 18 (- (clamp (floor (+ (/ x 18) 1)) 0 1) 0.5))) y z)",
        "(repeat-x (repeat-y (repeat-z (sphere 3) 8) 8) 8)",
        "(subtract (cylinder-z 30 6) (thread-iso 20 3))",
        "(max (involute-gear-2d 15 4 20 0.03) (slab-z -3 3))",
    ];
    let mut rng = 12345u64;
    let mut u = || {
        rng ^= rng << 13;
        rng ^= rng >> 7;
        rng ^= rng << 17;
        (rng >> 11) as f64 / (1u64 << 53) as f64
    };
    for src in cases {
        let (d, tape) = tape_of(src);
        let ctx = d.ctx(&[], 0.0).unwrap();
        for _ in 0..3000 {
            let c = [60.0 * u() - 30.0, 60.0 * u() - 30.0, 6.0 * u() - 3.0];
            let h = 0.01 + 2.0 * u();
            let b = c.map(|v| I::new(v - h, v + h));
            let mut ch = vec![ink::tape::BOTH; tape.len()];
            let bound = eval_interval(&tape, &ctx, b, Some(&mut ch));
            let linear = eval_interval_linear(&tape, &ctx, &Region::Box(b), None);
            let pruned = tape.simplify(&ch);
            for _ in 0..8 {
                let p = c.map(|v| v - h + 2.0 * h * u());
                let (a, s) = (eval_point(&tape, &ctx, p), eval_point(&pruned, &ctx, p));
                assert!(bound.contains(a) && linear.contains(a), "{src}: {a} outside {bound:?} / {linear:?} at {p:?}");
                assert!(a == s, "{src}: pruned {s} against {a} at {p:?}");
            }
        }
    }
}

#[test]
fn thread_iso_is_its_composed_phase_everywhere() {
    let composed = "(fn composed (d p)
          (let ((r (len2 x y)) (r-minor (- (* 0.5 d) (* 0.5412659 p))) (k (/ (* 2 pi) p))
                (cx (/ x r)) (sx (/ y r)) (cz (cos (* k z))) (sz (sin (* k z)))
                (w (/ (abs (atan2 (- (* cz sx) (* sz cx)) (neg (+ (* cz cx) (* sz sx))))) k)))
            (min (- r r-minor) (max (- r (* 0.5 d)) (+ (* 0.5 (- r r-minor)) (* 0.8660254 (- w (* 0.375 p))))))))";
    let mut rng = 97531u64;
    let mut u = || {
        rng ^= rng << 13;
        rng ^= rng >> 7;
        rng ^= rng << 17;
        (rng >> 11) as f64 / (1u64 << 53) as f64
    };
    for (d, p) in [(5.0, 0.8), (1.0, 1.0), (2.0, 0.4), (3.0, 2.0), (20.0, 3.0)] {
        let doc = doc(&format!("{composed}\n(def a (thread-iso {d} {p}))\n(def b (composed {d} {p}))"));
        let ctx = doc.ctx(&[], 0.0).unwrap();
        let tape = |name: &str| {
            let ink::lang::Value::Field(f, _) = doc.def(name).unwrap().clone() else { panic!() };
            Tape::new(&doc.g, f)
        };
        let (a, b) = (tape("a"), tape("b"));
        let pts = (0..400).map(|i| {
            let (z, t, near) = (4.0 * p * u() - 2.0 * p, 2.0 * PI * u() - PI, [0.0, 1e-300, 1e-12, 1e-6 * u(), 1e-3 * u()]);
            match i % 8 {
                k @ 0..5 => [near[k] * t.cos(), near[k] * t.sin(), z],
                5 => [-0.6 * d * u(), 0.0, z],
                6 => [-0.6 * d * u(), 0.0, p * (z / p).round()],
                _ => [0.7 * d * u() * t.cos(), 0.7 * d * u() * t.sin(), z],
            }
        });
        for q in pts {
            let (va, vb) = (eval_point(&a, &ctx, q), eval_point(&b, &ctx, q));
            assert!((va - vb).abs() <= 1e-12 * (1.0 + vb.abs()), "thread-iso {d} {p} at {q:?}: {va} against {vb}");
        }
    }
}

#[test]
fn slope_bounds_take_a_jump_as_a_choice() {
    use ink::interval::lipschitz;
    let on_cut = [I::new(-2.32, -2.28), I::new(-0.02, 0.02), I::new(-3.02, -2.98)];
    let grad = |src: &str, b: [I; 3]| {
        let (d, tape) = tape_of(src);
        eval_interval_grad(&tape, &d.ctx(&[], 0.0).unwrap(), b)
    };
    let thread = grad("(thread-iso 5 0.8)", on_cut);
    assert!(thread.d[0].hi < -0.3 && lipschitz(&thread).is_finite(), "{thread:?}");
    let wrap = [I::new(-2.32, -2.28), I::new(0.1, 0.14), I::new(-2.02, -1.98)];
    let wrapped = grad("(thread-iso 5 0.8)", wrap);
    assert!(wrapped.d[0].hi < -0.3 && lipschitz(&wrapped).is_finite(), "{wrapped:?}");
    let turned = grad("(cos (- (atan2 y x) z))", on_cut);
    assert!(lipschitz(&turned).is_finite(), "{turned:?}");
    for src in ["(atan2 y x)", "(sin (* 0.5 (atan2 y x)))"] {
        let g = grad(src, on_cut);
        assert!(!g.d[1].hi.is_finite() && g.d[2] == I::point(0.0) && lipschitz(&g).is_infinite(), "{src}: {g:?}");
    }
    let across = [I::new(0.32, 0.35), I::new(-0.01, 0.01), I::new(-0.01, 0.01)];
    assert!(lipschitz(&grad("(abs (- (* 3 x) (floor (* 3 x)) 0.5))", across)).is_finite());
    for src in ["(- (* 3 x) (floor (* 3 x)))", "(abs (- (* 3 x) (floor (* 3 x)) 0.4))"] {
        let g = grad(src, across);
        assert!(!g.d[0].hi.is_finite() && g.d[1] == I::point(0.0) && lipschitz(&g).is_infinite(), "{src}: {g:?}");
    }
    let mut rng = 2468u64;
    let mut u = || {
        rng ^= rng << 13;
        rng ^= rng >> 7;
        rng ^= rng << 17;
        (rng >> 11) as f64 / (1u64 << 53) as f64
    };
    let cases = [
        "(thread-iso 5 0.8)",
        "(cos (- (atan2 y x) z))",
        "(atan2 y x)",
        "(sin (* 0.5 (atan2 y x)))",
        "(abs (atan2 y x))",
        "(* x (floor (* 3 z)))",
        "(abs (- (* 3 x) (floor (* 3 x)) 0.5))",
        "(abs (- (* 3 x) (floor (* 3 x)) 0.4))",
        "(let ((q (- (/ (rad->deg (atan2 y x)) 360) z))) (* y (abs (- q (floor q) 0.5))))",
        "(repeat-polar (move (box 1 0.4 1) 2 0 0) 7)",
    ];
    for src in cases {
        let (d, tape) = tape_of(src);
        let ctx = d.ctx(&[], 0.0).unwrap();
        for _ in 0..2000 {
            let c = [-0.5 - 2.5 * u(), 0.2 * u() - 0.1, 6.0 * u() - 3.0];
            let h = 0.005 + 0.3 * u();
            let b = c.map(|v| I::new(v - h, v + h));
            let g = eval_interval_grad(&tape, &ctx, b);
            let (l, pts): (f64, Vec<[f64; 3]>) = (lipschitz(&g), (0..8).map(|_| c.map(|v| v - h + 2.0 * h * u())).collect());
            let at = eval_grads(&tape, &ctx, &pts);
            for (p, a) in pts.iter().zip(&at) {
                assert!(g.v.contains(a[0]) && (0..3).all(|k| g.d[k].lo - 1e-9 <= a[k + 1] && a[k + 1] <= g.d[k].hi + 1e-9), "{src}: {a:?} outside {g:?} at {p:?}");
            }
            for (i, j) in [(0, 1), (2, 3), (4, 5), (6, 7)] {
                let r = (0..3).map(|k| (pts[i][k] - pts[j][k]).powi(2)).sum::<f64>().sqrt();
                assert!((at[i][0] - at[j][0]).abs() <= l * r * (1.0 + 1e-9) + 1e-12, "{src}: {} apart over {r} with slope {l} in {b:?}", (at[i][0] - at[j][0]).abs());
            }
        }
    }
}

#[test]
fn a_repeat_symmetric_about_its_seam_is_continuous_across_it() {
    use ink::interval::lipschitz;
    let grad = |src: &str, b: [I; 3]| {
        let (d, tape) = tape_of(src);
        eval_interval_grad(&tape, &d.ctx(&[], 0.0).unwrap(), b)
    };
    let across = [I::new(0.69, 0.715), I::new(-0.01, 0.01), I::new(-0.01, 0.01)];
    let folded = grad("(abs (- (mod x 0.7) 0.35))", across);
    assert!(lipschitz(&folded).is_finite() && folded.d[1] == I::point(0.0), "{folded:?}");
    let several = [I::new(0.3, 3.2), I::new(-0.01, 0.01), I::new(-0.01, 0.01)];
    let folded = grad("(abs (- (mod x 0.7) 0.35))", several);
    assert!(lipschitz(&folded) < 1.0 + 1e-12 && folded.d[1] == I::point(0.0), "{folded:?}");
    for src in ["(- (mod x 0.7) 0.35)", "(abs (- (mod x 0.7) 0.3))"] {
        for b in [across, several] {
            let g = grad(src, b);
            assert!(!g.d[0].hi.is_finite() && lipschitz(&g).is_infinite(), "{src}: {g:?}");
        }
    }
    let gear = "(involute-gear-2d 15 1.5 20 0)";
    let tip = [I::new(12.7, 12.8), I::new(-0.02, 0.02), I::new(-0.1, 0.1)];
    let g = grad(gear, tip);
    assert!(g.d[0].lo > 0.5 && lipschitz(&g).is_finite(), "{g:?}");
    let wedge = PI / 20.0;
    let on_face = [I::new(2.45, 2.49), I::new(0.38, 0.4), I::new(-0.1, 0.1)];
    let ring = "(repeat-polar (move (box 1 1.2 1) 2 0 0) 20)";
    let off = "(repeat-polar (move (box 1 1.2 1) 2 0.05 0) 20)";
    let g = grad(ring, on_face);
    assert!(on_face[1].lo < 2.47 * wedge.sin() && 2.47 * wedge.sin() < on_face[1].hi);
    assert!(g.d[0].lo > 0.5 && lipschitz(&g).is_finite(), "{g:?}");
    let g = grad(off, on_face);
    assert!(lipschitz(&g).is_infinite(), "{g:?}");
    let mut rng = Lcg(97);
    let pitch = 2.0 * PI / 15.0;
    let at_seam = |r: &mut Lcg| {
        let (a, rad) = (wedge * (2.0 * r.range(-10.0, 10.0).round() + 1.0) + r.range(-0.02, 0.02), r.range(0.5, 3.2));
        [rad * a.cos(), rad * a.sin(), r.range(-0.6, 0.6)]
    };
    // ISO 606 30-tooth roller-chain sprocket profile.
    let sprocket = "(let ((n 30) (dr 7.92) (rp 60.75) (ro 64) (rho (len2 x y)) (step (/ (* 2 pi) n)) (shift (/ step 2))
        (ax (- (* (cos shift) x) (* (sin shift) y))) (ay (+ (* (sin shift) x) (* (cos shift) y)))
        (a (- (mod (+ (atan2 ax ay) shift (/ step 2)) step) (/ step 2)))
        (u (abs (* rho (sin a)))) (v (- (* rho (cos a)) rp))
        (ri (* .505 dr)) (re (* .12 dr (+ n 2))) (ga (deg->rad (/ (- 140 (/ 90 n)) 2)))
        (vv (- v (- ri (/ dr 2)))) (nx (sin ga)) (ny (neg (cos ga)))
        (cx (* (- ri re) nx)) (cy (* (- ri re) ny))
        (gap (select (+ (* (cos ga) u) (* (sin ga) vv)) (- ri (len2 u vv)) (- re (len2 (- u cx) (- vv cy))))))
      (min (circle-2d (- rp (/ dr 2) .01)) (max (circle-2d ro) gap)))";
    let tooth = 2.0 * PI / 30.0;
    let on_tip = |r: &mut Lcg| {
        let (a, rad) = (PI / 2.0 + tooth * (r.range(-15.0, 15.0).round() + 0.5) + r.range(-0.004, 0.004), r.range(55.0, 66.0));
        [rad * a.cos(), rad * a.sin(), r.range(-0.5, 0.5)]
    };
    let centre = PI / 2.0 + tooth / 2.0;
    let tip = [64.0 * centre.cos(), 64.0 * centre.sin(), 0.0].map(|v| I::new(v - 0.02, v + 0.02));
    let g = grad(sprocket, tip);
    assert!(lipschitz(&g).is_finite(), "{g:?}");
    let cases: [(&str, &dyn Fn(&mut Lcg) -> [f64; 3]); 7] = [
        (sprocket, &on_tip),
        (ring, &at_seam),
        (off, &at_seam),
        ("(abs (- (mod x 0.7) 0.35))", &|r: &mut Lcg| [0.7 * (r.range(-4.0, 4.0).round()) + r.range(-0.05, 0.05), r.range(-1.0, 1.0), 0.0]),
        ("(abs (- (mod x 0.7) 0.3))", &|r: &mut Lcg| [0.7 * (r.range(-4.0, 4.0).round()) + r.range(-0.05, 0.05), r.range(-1.0, 1.0), 0.0]),
        ("(- (mod (* 3 y) 1.3) 0.65)", &|r: &mut Lcg| [r.range(-1.0, 1.0), 1.3 / 3.0 * (r.range(-4.0, 4.0).round()) + r.range(-0.05, 0.05), 0.0]),
        (gear, &|r: &mut Lcg| {
            let (a, rad) = (pitch * r.range(-8.0, 8.0).round() + r.range(-0.01, 0.01), r.range(9.0, 13.0));
            [rad * a.cos(), rad * a.sin(), r.range(-1.0, 1.0)]
        }),
    ];
    for (src, centre) in cases {
        let (d, tape) = tape_of(src);
        let ctx = d.ctx(&[], 0.0).unwrap();
        for _ in 0..3000 {
            let c = centre(&mut rng);
            let h = if rng.range(0.0, 1.0) < 0.75 { rng.range(0.001, 0.2) } else { rng.range(0.2, 2.0) };
            let b = c.map(|v| I::new(v - h, v + h));
            let g = eval_interval_grad(&tape, &ctx, b);
            let l = lipschitz(&g);
            let pts: Vec<[f64; 3]> = (0..12).map(|_| c.map(|v| rng.range(v - h, v + h))).collect();
            let at = eval_grads(&tape, &ctx, &pts);
            for (p, a) in pts.iter().zip(&at) {
                let tol = 1e-9 * (1.0 + a[0].abs());
                assert!(g.v.lo - tol <= a[0] && a[0] <= g.v.hi + tol, "{src}: value {} outside {:?} at {p:?}", a[0], g.v);
                for k in 0..3 {
                    let t = 1e-9 * (1.0 + a[k + 1].abs());
                    assert!(g.d[k].lo - t <= a[k + 1] && a[k + 1] <= g.d[k].hi + t, "{src}: d/d{k} {} outside {:?} at {p:?}", a[k + 1], g.d[k]);
                }
            }
            for i in 0..pts.len() {
                for j in i + 1..pts.len() {
                    let r = (0..3).map(|k| (pts[i][k] - pts[j][k]).powi(2)).sum::<f64>().sqrt();
                    let df = (at[i][0] - at[j][0]).abs();
                    assert!(df <= l * r * (1.0 + 1e-9) + 1e-12, "{src}: {df} apart over {r} with slope {l} in {b:?}");
                }
            }
        }
    }
}

#[test]
fn a_remainders_bounds_lie_between_0_and_its_divisor() {
    let mut rng = Lcg(31);
    let near = |lo: f64, hi: f64| I::new(lo - 1e-14, hi + 1e-14);
    for (src, within) in
        [("(mod x 0.7)", near(0.0, 0.7)), ("(mod (+ x (* 0.3 y)) -0.7)", near(-0.7, 0.0)), ("(let ((a (tag u (- x 1)))) (- a (* (floor (/ a 0.5)) 0.5)))", near(0.0, 0.5))]
    {
        let (d, tape) = tape_of(src);
        let ctx = d.ctx(&[], 0.0).unwrap();
        for _ in 0..500 {
            let c = [rng.range(-5.0, 5.0), rng.range(-5.0, 5.0), 0.0];
            let h = rng.range(0.01, 3.0);
            let b = c.map(|v| I::new(v - h, v + h));
            let (v, g) = (eval_interval(&tape, &ctx, b, None), eval_interval_grad(&tape, &ctx, b).v);
            assert!(within.lo <= v.lo && v.hi <= within.hi && within.lo <= g.lo && g.hi <= within.hi, "{src}: {v:?} {g:?} over {b:?}");
            let pts: Vec<[f64; 3]> = (0..12).map(|_| c.map(|x| rng.range(x - h, x + h))).collect();
            for (p, a) in pts.iter().zip(eval_grads(&tape, &ctx, &pts)) {
                assert!(v.contains(a[0]) && g.contains(a[0]), "{src}: {} outside {v:?} {g:?} at {p:?}", a[0]);
            }
        }
    }
    let (d, tape) = tape_of("(mod (max 1.7 (- x 10)) 0.1)");
    let ctx = d.ctx(&[], 0.0).unwrap();
    let b = [I::new(0.0, 20.0), I::point(0.0), I::point(0.0)];
    let (v, g) = (eval_interval(&tape, &ctx, b, None), eval_interval_grad(&tape, &ctx, b).v);
    let r = eval_point(&tape, &ctx, [1.0, 0.0, 0.0]);
    assert!(r < 0.0 && v.contains(r) && g.contains(r) && v.hi < 0.1 + 1e-14 && g.hi < 0.1 + 1e-14, "{r} {v:?} {g:?}");
    let (d, tape) = tape_of("(- x (* 0.7 (floor (/ y 0.7))))");
    let v = eval_interval(&tape, &d.ctx(&[], 0.0).unwrap(), [I::new(0.0, 3.0), I::new(0.0, 3.0), I::new(0.0, 0.0)], None);
    assert!(v.lo < -2.0 && v.hi > 2.0, "{v:?}");
}

#[test]
fn an_overflowing_remainder_is_not_bounded_by_its_divisor() {
    for (src, at) in [
        ("(- 1 (mod x 0.5))", [-1e308, 0.0, 0.0]),
        ("(max (- (+ (square x) (square y) (mod x 0.5)) 10000) (- (abs z) 20))", [1e308, 0.0, 0.0]),
        ("(twist-z (box 20 20 40) (mod (* 1e307 z) 0.5))", [1000.0, 0.0, 10.0]),
    ] {
        let d = doc(&format!("(body part (shape {src}))"));
        let tape = Tape::new(&d.g, d.body("part").unwrap().shape);
        let ctx = d.ctx(&[], 0.0).unwrap();
        let solid = eval_point(&tape, &ctx, at);
        assert!(solid < 0.0, "{src}: {solid}");
        let e = query::extent(&Arc::new(tape), &ctx, ink::lang::DEFAULT_DOMAIN);
        assert_eq!(e, query::Extent::Unbounded, "{src}");
    }
}

#[test]
fn a_select_on_time_alone_keeps_its_branches_slopes() {
    use ink::interval::lipschitz;
    let b = [I::new(-1.0, 1.0), I::new(-1.0, 1.0), I::new(-1.0, 1.0)];
    let (d, tape) = tape_of("(select (- (/ t 1s) 0.5) x (* 2 y))");
    let mut ctx = d.ctx(&[], 0.5).unwrap();
    ctx.t_span = Some((0.0, 1.0));
    let g = eval_interval_grad(&tape, &ctx, b);
    assert!(lipschitz(&g) < 2.0 + 1e-12 && g.d[0] == I::new(0.0, 1.0) && g.d[1] == I::new(0.0, 2.0) && g.d[2] == I::point(0.0), "{g:?}");
    for t in [0.25, 0.75] {
        for a in eval_grads(&tape, &d.ctx(&[], t).unwrap(), &[[0.3, -0.2, 0.1]]) {
            assert!((0..3).all(|k| g.d[k].contains(a[k + 1])), "{a:?} outside {g:?}");
        }
    }
    let (d, tape) = tape_of("(select x y (+ y 1))");
    let g = eval_interval_grad(&tape, &d.ctx(&[], 0.0).unwrap(), b);
    assert!(lipschitz(&g).is_infinite(), "{g:?}");
}

#[test]
fn an_involute_flank_has_bounded_slope_at_its_base_circle() {
    use ink::interval::lipschitz;
    let (d, same) = tape_of("(- (involute-of-tan-squared (square x)) (involute-of-tan x))");
    let ctx = d.ctx(&[], 0.0).unwrap();
    for k in 0..=150 {
        let t = k as f64 / 100.0;
        let e = eval_point(&same, &ctx, [t, 0.0, 0.0]);
        assert!(e.abs() <= 1e-15 * (1.0 + t * t * t), "{t}: {e}");
    }
    let gear = "(involute-gear-2d 50 1.27 14.5 0)";
    let (d, tape) = tape_of(gear);
    let ctx = d.ctx(&[], 0.0).unwrap();
    let rb = 0.5 * 1.27 * 50.0 * (14.5f64).to_radians().cos();
    let a = PI / 100.0 + ((14.5f64).to_radians().tan() - (14.5f64).to_radians());
    let at = [rb * a.cos(), rb * a.sin(), 0.0];
    let b = at.map(|v| I::new(v - 0.01, v + 0.01));
    let g = eval_interval_grad(&tape, &ctx, b);
    assert!(g.v.lo < 0.0 && 0.0 < g.v.hi && lipschitz(&g).is_finite(), "{g:?}");
    let mut rng = Lcg(5);
    for _ in 0..3000 {
        let (t, r) = (2.0 * PI / 50.0 * rng.range(-25.0, 25.0).round() + rng.range(-1.5, 1.5) * a, rb + rng.range(-0.3, 0.3));
        let c = [r * t.cos(), r * t.sin(), 0.0];
        let h = rng.range(0.001, 0.1);
        let b = c.map(|v| I::new(v - h, v + h));
        let g = eval_interval_grad(&tape, &ctx, b);
        let l = lipschitz(&g);
        let pts: Vec<[f64; 3]> = (0..10).map(|_| c.map(|v| rng.range(v - h, v + h))).collect();
        let at = eval_grads(&tape, &ctx, &pts);
        for (p, a) in pts.iter().zip(&at) {
            let tol = 1e-9 * (1.0 + a[0].abs());
            assert!(g.v.lo - tol <= a[0] && a[0] <= g.v.hi + tol, "value {} outside {:?} at {p:?}", a[0], g.v);
            for k in 0..3 {
                let t = 1e-9 * (1.0 + a[k + 1].abs());
                assert!(g.d[k].lo - t <= a[k + 1] && a[k + 1] <= g.d[k].hi + t, "d/d{k} {} outside {:?} at {p:?}", a[k + 1], g.d[k]);
            }
        }
        for i in 0..pts.len() {
            for j in i + 1..pts.len() {
                let r = (0..3).map(|k| (pts[i][k] - pts[j][k]).powi(2)).sum::<f64>().sqrt();
                let df = (at[i][0] - at[j][0]).abs();
                assert!(df <= l * r * (1.0 + 1e-9) + 1e-12, "{df} apart over {r} with slope {l} in {b:?}");
            }
        }
    }
}

#[test]
fn first_order_bounds_take_a_seam_as_a_choice() {
    let arms = "(repeat-polar (move (box 4 2 2) 10 0 0) 12)";
    let a = "(- (mod (+ (atan2 y x) (/ pi 12)) (/ pi 6)) (/ pi 12))";
    let radians = format!("(warp (move (box 4 2 2) 10 0.001 0) (* (len2 x y) (cos {a})) (* (len2 x y) (sin {a})) z)");
    let seam = [I::new(-10.05, -9.95), I::new(-0.05, 0.05), I::new(-0.05, 0.05)];
    let (none, rounding, real) = ((0.0, 0.0), (1e-300, 1e-13), (0.5, 3.0));
    let cases = [
        (format!("(rotate-z {arms} p)"), seam, Some((-1.0, 1.0)), None, I::new(-1.01, -0.7), none),
        (format!("(rotate-z {arms} (* 2 (/ t 1s)))"), seam, None, Some((0.0, 0.5)), I::new(-1.01, -0.7), none),
        (format!("(rotate-z {radians} p)"), seam, Some((-1.0, 1.0)), None, I::new(-1.01, -0.7), rounding),
        ("(move (repeat-x (sphere 2) 10) p 0 0)".into(), [I::new(4.95, 5.05), I::new(-0.05, 0.05), I::new(-0.05, 0.05)], Some((-0.5, 0.5)), None, I::new(2.4, 3.6), none),
        (
            "(repeat-polar (move (rotate-x (box 4 2 2) (* 40 p)) 10 0 0) 12)".into(),
            [I::new(-10.05, -9.95), I::new(-0.05, 0.05), I::new(0.35, 0.45)],
            Some((-0.25, 0.25)),
            None,
            I::new(-0.7, -0.5),
            none,
        ),
        ("(+ (* 0.01 x) (sin (* 0.5 (atan2 (- y (* 0.1 p)) x))))".into(), seam, Some((-1.0, 1.0)), None, I::new(-1.11, 1.11), real),
        ("(sin (mod (- x (* 3 p)) 10))".into(), seam, Some((-0.1, 0.1)), None, I::new(-0.85, 0.4), real),
        ("(max (sin (* 0.5 (atan2 (* 0.1 p) -1))) (- (* 0.01 x) 2))".into(), seam, Some((-1.0, 1.0)), None, I::new(-1.01, 1.01), real),
    ];
    let mut rng = Lcg(31);
    for (src, b, sp, st, within, (jlo, jhi)) in cases {
        let d = doc(&format!("(param p 0) (def f {src})"));
        let ink::lang::Value::Field(f, _) = d.def("f").unwrap().clone() else { panic!() };
        let tape = Tape::new(&d.g, f);
        let kp = d.param_index("p").unwrap() as u32;
        let mut params = vec![0.0; d.params.len()];
        params[kp as usize] = sp.map_or(0.0, span_mid);
        let ctx = Ctx { t_span: st, p_spans: ParamSpans::new(sp.map(|s| (kp, s))), ..Ctx::new(st.map_or(0.0, span_mid), params) };
        let inputs = Inputs { t: st.is_some(), ..Inputs::of([&tape], &ctx) };
        let (r, rates) = eval_interval_rates(&tape, &ctx, b, &inputs);
        let (_, sides, jump) = eval_interval_rates_jump(&tape, &ctx, b, &inputs);
        let lower = centred_lower_max(&[(&tape, 0.0)], &ctx, b).unwrap_or(f64::NEG_INFINITY);
        assert!(within.contains(r.lo) && within.contains(r.hi), "{src}: {r:?}, not within {within:?}");
        assert!(rates.iter().all(|x| !x.lo.is_nan() && !x.hi.is_nan()) && !lower.is_nan(), "{src}: rates {rates:?}, centred {lower}");
        let finite = rates.iter().all(|x| x.lo.is_finite() && x.hi.is_finite());
        let sided = sides.iter().all(|x| x.lo.is_finite() && x.hi.is_finite());
        assert!(sided && jlo <= jump && jump <= jhi, "{src}: the sides' rates {sides:?}, jump {jump:e}, not in [{jlo:e}, {jhi:e}]");
        assert!(finite == (jump == 0.0), "{src}: rates {rates:?} with a jump of {jump:e}");
        let centre = |pt: [f64; 3]| eval_point(&tape, &Ctx::new(st.map_or(0.0, span_mid), ctx.params.clone()), pt);
        for _ in 0..4000 {
            let pt = b.map(|x| rng.range(x.lo, x.hi));
            let t = st.map_or(0.0, |s| rng.range(s.0, s.1));
            let mut vals = ctx.params.clone();
            vals[kp as usize] = sp.map_or(0.0, |s| rng.range(s.0, s.1));
            let at = Ctx::new(t, vals);
            let v = eval_point(&tape, &at, pt);
            assert!(r.contains(v) && lower <= v, "{src}: f({pt:?}, {:?}, t {t}) = {v} outside {r:?} or below {lower}", at.params);
            let dual = eval_dual(&tape, &at, pt);
            let along: Vec<(usize, f64)> = st.map(|s| (4, t - span_mid(s))).into_iter().chain(sp.map(|s| (5 + kp as usize, at.params[kp as usize] - span_mid(s)))).collect();
            let (mut moved, mut slid) = (0.0, 0.0);
            for (j, &(x, du)) in along.iter().enumerate() {
                assert!(rates[j].contains(dual[x]) || rates[j] == I::ENTIRE, "{src}: rate {j} at {pt:?}, {:?}, t {t} = {} outside {:?}", at.params, dual[x], rates[j]);
                assert!(sides[j].contains(dual[x]), "{src}: rate {j} at {pt:?}, {:?}, t {t} = {} outside the sides' {:?}", at.params, dual[x], sides[j]);
                moved += ink::interval::mag(rates[j]) * du.abs();
                slid += ink::interval::mag(sides[j]) * du.abs();
            }
            let change = (v - centre(pt)).abs();
            assert!(!finite || change <= moved * (1.0 + 1e-9) + 1e-12, "{src}: f({pt:?}, {:?}, t {t}) moved {change} from the centre, rates {rates:?} allow {moved}", at.params);
            assert!(
                change <= slid * (1.0 + 1e-9) + jump + 1e-12,
                "{src}: f({pt:?}, {:?}, t {t}) moved {change} from the centre, the sides' rates {sides:?} and jump {jump:e} allow {}",
                at.params,
                slid + jump
            );
        }
    }
}

#[test]
fn a_part_turned_through_a_ranged_whole_turn_has_a_bounded_reach() {
    let d = doc("(param u 0)\n(def f (rotate-z (move (cylinder-z 3 10) 15 0 0) (* 360 u)))");
    let ink::lang::Value::Field(f, _) = d.def("f").unwrap().clone() else { panic!() };
    let k = d.params.iter().position(|p| p.name == "u").unwrap() as u32;
    let ctx = Ctx { p_spans: ParamSpans::new([(k, (0.0, 1.0))]), ..Ctx::new(0.0, vec![0.0]) };
    let r = d.reach(f, &ctx);
    assert!(r.whole, "{r:?}");
    for (k, radius) in [18.0, 18.0, 5.0].into_iter().enumerate() {
        assert!(r.lo[k] <= -radius && r.hi[k] >= radius, "{r:?}");
    }
}

#[test]
fn answers_outside_the_range_of_validity_are_unknown() {
    use ink::claims::{ClaimOptions, Evidence, Status, run_asserts};
    let ask = |src: &str| check_doc(src).asserts;
    let bead = |at: &str| format!("(def bead (max (- (abs (- (- x {at}) 1)) 0.75) (- (abs y) 2) (- (abs z) 2))) (require e (empty bead) (accuracy 0.1))");
    let outside = |src: &str, what: &str| {
        let a = ask(src);
        let c = &a[0].check;
        assert!(c.status == Status::Unknown && c.accuracy.is_none(), "{src}: {c:?}");
        assert!(matches!(&c.evidence, Evidence::Outside(why) if why.contains(what)), "{src}: {:?}", c.evidence);
    };
    outside(&bead("1e16"), "a coordinate 1.7");
    assert_eq!(ask(&bead("100"))[0].check.status, Status::Fails);
    outside("(require e (empty (move (sphere 1) 1e8 0 0)) (accuracy 0.01))", "finer than");
    outside("(require e (empty (sphere 1)) (accuracy 1e-7))", "finer than");
    assert_eq!(ask("(require e (empty (move (sphere 1) 1e6 0 0)) (accuracy 0.01))")[0].check.status, Status::Fails);
    outside("(require p (subset (probe 1e12 0 0) (move (sphere 1) 1e12 0 0)))", "a coordinate 1e12 mm");
    outside("(def tiny (max (- (abs x) 1e-200) (- (abs y) 1e-200) (- (abs z) 1e-200))) (def reach (profile-reach tiny)) (require r (value reach < 1e-200))", "1e-200");
    let strip = |p: &str, a: &str, b: &str, c: &str| {
        format!(
            "(param p {p}) (def a {a}) (def b {b}) (def c {c})
            (def u (* (* x (* (* p a) b)) c)) (def v (* (* (* y (* p b)) a) c))
            (def strip (- (sqrt (+ (square u) (square v))) 0.01))
            (body rotor (shape (max strip (cylinder-z 2 1)))) (body post (shape (sphere 0.006)))
            (t-span 0 1s)
            (assembly root (instance r rotor (at) (turn z (* 360deg/s t))) (instance p post (at (move 0 1.5 0))))
            (require no-collision (disjoint (shape-of root/r) (shape-of root/p)) (accuracy 0.001))"
        )
    };
    let in_motion = |src: &str| {
        let d = doc(src);
        let mut v = default_view(d);
        v.set_motion(Some((0.0, 1.0))).unwrap();
        run_asserts(&mut v, None, false, ClaimOptions::default()).unwrap().asserts.remove(0).check
    };
    let c = in_motion(&strip("1e-200", "1e-200", "1e300", "1e100"));
    assert!(c.status == Status::Unknown && matches!(&c.evidence, Evidence::Outside(why) if why.contains("1e-200")), "{c:?}");
    assert_eq!(in_motion(&strip("1", "0", "1", "1")).status, Status::Fails);
}

#[test]
fn switches_at_one_moment_are_read_by_value() {
    use ink::graph::{BinOp, Graph, Var};
    let span = (0.5, 1.0);
    let ctx = Ctx { t_span: Some(span), ..Ctx::new(span_mid(span), vec![]) };
    let at = [I::point(0.0); 3];
    let mut g = Graph::new();
    let (t, one, zero) = (g.var(Var::T), g.constant(1.0), g.constant(0.0));
    let (k075, k15, k2) = (g.constant(0.75), g.constant(1.5), g.constant(2.0));
    let rising = g.bin(BinOp::Sub, t, k075);
    let two_t = g.bin(BinOp::Mul, k2, t);
    let falling = g.bin(BinOp::Sub, k15, two_t);
    let square = g.bin(BinOp::Mul, t, t);
    let half = g.constant(0.5);
    let curved = g.bin(BinOp::Sub, square, half);
    let before = g.select(rising, one, zero);
    let after = g.select(falling, one, zero);
    let both = g.bin(BinOp::Add, before, after);
    let tape = Tape::new(&g, both);
    let m = |t: &Tape| moment(t, &ctx, t.ssa.len() - 1, at);
    assert_eq!(m(&Tape::new(&g, rising)), Some(Moment { var: Var::T, at: 0.75, rising: true }));
    assert_eq!(m(&Tape::new(&g, falling)), Some(Moment { var: Var::T, at: 0.75, rising: false }));
    assert_eq!(m(&Tape::new(&g, curved)), None);
    let v = eval_interval_cases(&tape, &ctx, at);
    assert!(v.lo >= 0.0 && v.hi == 1.0, "{v:?}");
    let inputs = Inputs { t: true, params: Vec::new() };
    for (lift, joined) in [(0.75, true), (0.8, false)] {
        let k = g.constant(lift);
        let then = g.bin(BinOp::Add, t, k);
        let f = g.select(rising, two_t, then);
        let r = eval_interval_rates(&Tape::new(&g, f), &ctx, at, &inputs).1[0];
        assert_eq!(r.hi.is_finite(), joined, "lift {lift}: {r:?}");
        if joined {
            assert!(r.lo >= 1.0 && r.hi <= 2.0, "{r:?}");
        }
    }
}

#[test]
fn switches_on_a_ranged_param_are_read_by_value() {
    use ink::graph::{BinOp, Graph, Var};
    let ctx = Ctx { p_spans: ParamSpans::new([(0, (0.5, 1.0))]), ..Ctx::new(0.0, vec![0.75]) };
    let at = [I::point(0.0); 3];
    let mut g = Graph::new();
    let (p, one, zero) = (g.var(Var::Param(0)), g.constant(1.0), g.constant(0.0));
    let (k075, k15, k2) = (g.constant(0.75), g.constant(1.5), g.constant(2.0));
    let rising = g.bin(BinOp::Sub, p, k075);
    let two_p = g.bin(BinOp::Mul, k2, p);
    let falling = g.bin(BinOp::Sub, k15, two_p);
    let before = g.select(rising, one, zero);
    let after = g.select(falling, one, zero);
    let both = g.bin(BinOp::Add, before, after);
    let v = eval_interval_cases(&Tape::new(&g, both), &ctx, at);
    assert!(v.lo >= 0.0 && v.hi == 1.0, "{v:?}");
    let then = g.bin(BinOp::Add, p, k075);
    let f = g.select(rising, two_p, then);
    let r = eval_interval_rates(&Tape::new(&g, f), &ctx, at, &Inputs { t: false, params: vec![0] }).1[0];
    assert!(r.lo >= 1.0 && r.hi <= 2.0, "{r:?}");
}

#[test]
fn wraps_at_one_moment_jump_by_their_sides_difference() {
    let wraps = "(def w1 (mod (* 10 (/ t 1s)) (* 2 pi))) (def w2 (* 0.5 (mod (* 20 (/ t 1s)) (* 4 pi)))) \
                 (def w3 (* 2 (mod (* 5 (/ t 1s)) pi))) (def w4 (* 0.25 (mod (* 40 (/ t 1s)) (* 8 pi))))";
    let span = (0.62, 0.64);
    for (f, lo, hi) in [
        ("(* 0.25 (+ (cos w1) (cos w2) (cos w3) (cos w4)))", 1e-300, 1e-12),
        ("(* 0.25 (+ (sin w1) (sin w2) (sin w3) (sin w4)))", 1e-300, 1e-12),
        ("(* 0.25 (+ (cos (* 0.75 w1)) (cos (* 0.75 w2)) (cos (* 0.75 w3)) (cos (* 0.75 w4))))", 1.0, 2.0),
    ] {
        let d = doc(&format!("{wraps} (def f {f})"));
        let ink::lang::Value::Field(g, _) = d.def("f").unwrap().clone() else { panic!() };
        let tape = Tape::new(&d.g, g);
        let ctx = Ctx { t_span: Some(span), ..Ctx::new(span_mid(span), vec![0.0; d.params.len()]) };
        let b = [I::point(0.0); 3];
        let (r, sides, jump) = eval_interval_rates_jump(&tape, &ctx, b, &Inputs { t: true, params: Vec::new() });
        let rate = ink::interval::mag(sides[0]);
        assert!(rate.is_finite() && lo <= jump && jump <= hi, "{f}: the sides' rate {:?}, jump {jump:e}, not in [{lo:e}, {hi:e}]", sides[0]);
        let at = |t: f64| eval_point(&tape, &Ctx::new(t, ctx.params.clone()), [0.0; 3]);
        let c = at(span_mid(span));
        for k in 0..=2000 {
            let t = span.0 + (span.1 - span.0) * k as f64 / 2000.0;
            let v = at(t);
            assert!(r.contains(v), "{f}: at t {t}, {v} outside {r:?}");
            let allow = rate * (t - span_mid(span)).abs() * (1.0 + 1e-9) + jump + 1e-12;
            assert!((v - c).abs() <= allow, "{f}: at t {t} moved {} from the centre, the sides' rate {rate} and jump {jump:e} allow {allow}", (v - c).abs());
        }
    }
}

#[test]
fn a_speed_keeps_its_drives_jump_across_a_fork() {
    let d = doc("(def f (diff (mod (* 360 (/ t 1s)) 360) t))");
    let ink::lang::Value::Field(g, _) = d.def("f").unwrap().clone() else { panic!() };
    let tape = Tape::new(&d.g, g);
    for span in [(0.0, 1.5), (0.75, 1.5), (0.99, 1.01)] {
        let ctx = Ctx { t_span: Some(span), ..Ctx::new(span_mid(span), vec![0.0; d.params.len()]) };
        let (_, rates) = eval_interval_rates(&tape, &ctx, [I::ENTIRE; 3], &Inputs { t: true, params: Vec::new() });
        assert_eq!(rates, [I::ENTIRE], "over t in {span:?}");
    }
}

#[test]
fn a_turn_wrapped_at_a_whole_turn_does_not_jump() {
    use ink::graph::{BinOp, Graph, UnOp, Var};
    let span = (0.9, 1.1);
    for (trig, period, rad, exact) in
        [(UnOp::Sin, 360.0, true, true), (UnOp::Cos, 360.0, true, true), (UnOp::Sin, 720.0, true, true), (UnOp::Sin, 360.0, false, false), (UnOp::Cos, 180.0, true, false)]
    {
        let mut g = Graph::new();
        let (t, k360, p) = (g.var(Var::T), g.constant(360.0), g.constant(period));
        let deg = g.bin(BinOp::Mul, k360, t);
        let q = g.bin(BinOp::Div, deg, p);
        let n = g.un(UnOp::Floor, q);
        let whole = g.bin(BinOp::Mul, p, n);
        let wrapped = g.bin(BinOp::Sub, deg, whole);
        let r = if rad {
            g.un(UnOp::Rad, wrapped)
        } else {
            let k = g.constant(PI / 180.0);
            g.bin(BinOp::Mul, wrapped, k)
        };
        let f = g.un(trig, r);
        let tape = Tape::new(&g, f);
        let what = format!("{trig:?} of {} wrapped at {period}", if rad { "rad" } else { "times pi / 180" });
        let ctx = Ctx { t_span: Some(span), ..Ctx::new(span_mid(span), vec![]) };
        let inputs = Inputs { t: true, params: Vec::new() };
        let (_, rates, jump) = eval_interval_rates_jump(&tape, &ctx, [I::point(0.0); 3], &inputs);
        assert!(rates[0].lo.is_finite() && rates[0].hi.is_finite(), "{what}: {rates:?}");
        assert_eq!(jump == 0.0, exact, "{what}: jump {jump:e}");
        let continuous = eval_interval_rates(&tape, &ctx, [I::point(0.0); 3], &inputs).1[0];
        assert_eq!(continuous.hi.is_finite(), exact, "{what}: {continuous:?}");
    }
}

#[test]
fn whole_turns_are_counted_exactly() {
    use ink::graph::{BinOp, Graph, UnOp, Var};
    let span = (0.9, 1.1);
    let ctx = Ctx { t_span: Some(span), ..Ctx::new(1.0, vec![]) };
    let inputs = Inputs { t: true, params: Vec::new() };
    let jump = |g: &Graph, f| eval_interval_rates_jump(&Tape::new(g, f), &ctx, [I::point(0.0); 3], &inputs).2;
    for (step, jumps) in [(1e20, true), (360.0 * 9007199254740992.0, false), (360.0, false)] {
        let mut g = Graph::new();
        let (t, k) = (g.var(Var::T), g.constant(step));
        let n = g.un(UnOp::Floor, t);
        let deg = g.bin(BinOp::Mul, n, k);
        let rad = g.un(UnOp::Rad, deg);
        let f = g.un(UnOp::Sin, rad);
        let j = jump(&g, f);
        assert!(if jumps { j > 0.9 } else { j == 0.0 }, "{step} degrees a step: jump {j}");
    }
    let mut g = Graph::new();
    let t = g.var(Var::T);
    let n = g.un(UnOp::Floor, t);
    let (big, one) = (g.constant(360.0 * 9007199254740992.0), g.constant(360.0));
    let (a, b) = (g.bin(BinOp::Mul, big, n), g.bin(BinOp::Mul, one, n));
    let (a, b) = (g.un(UnOp::Rad, a), g.un(UnOp::Rad, b));
    let sum = g.add(a, b);
    let back = g.sub(sum, a);
    let half = g.constant(0.5);
    let half = g.mul(back, half);
    let f = g.un(UnOp::Cos, half);
    let j = jump(&g, f);
    assert!(j >= 2.0, "half a turn a step: jump {j}");
}

#[test]
fn a_degree_conversions_derivative_keeps_pi_exact() {
    use ink::graph::{Graph, UnOp, Var};
    let mut g = Graph::new();
    let t = g.var(Var::T);
    let rad = g.un(UnOp::Rad, t);
    let d = g.derivative(rad, Var::T);
    let r = eval_interval(&Tape::new(&g, d), &Ctx::new(0.5, vec![]), [I::point(0.0); 3], None);
    assert!(r.lo <= PI / 180.0 && r.hi > PI / 180.0, "{r:?}");
    let a = check_doc("(t-span 0 1s) (def r (diff (deg->rad (* 1e21 (/ t 1s))) t)) (require false-upper (value r <= 17453292519943294976))").asserts;
    assert!(!a[0].check.holds_guaranteed(), "{:?}", a[0].check);
}

#[test]
fn a_void_count_follows_a_slope_into_smaller_cells() {
    for (src, most) in
        [("(def f (subtract (box 20 20 20) (sphere 4)))", 450), ("(def f (subtract (box 20 20 20) (move (rotate-z (rotate-x (box 6 6 6) 30) 20) 0.3 0.2 0.1)))", 1500)]
    {
        let c = count_voids(src, 0.05);
        assert!(c.count() == Some(1) && c.cells <= most, "{src}: {c:?}");
    }
}

#[test]
fn jumps_are_forked_where_the_output_reads_them() {
    let screw = |i: usize| format!("(move (thread-iso 3 0.5) {} 0 0)", 5 * i);
    let screws: String = (0..10).map(|i| format!(" (max {} (- z 4))", screw(i))).collect();
    let nuts: String = (0..10).map(|i| format!(" (max (neg {}) (move (box 8 8 2) {} 0 -20))", screw(i), 5 * i)).collect();
    let (d, tape) = tape_of(&format!("(min{screws}{nuts})"));
    let ctx = d.ctx(&[], 0.0).unwrap();
    let forks = |b: [I; 3]| {
        let before = forked_count();
        let v = eval_interval(&tape, &ctx, b, None);
        let g = eval_interval_grad(&tape, &ctx, b);
        (forked_count() - before, v, g)
    };
    let far = [I::new(-30.0, -29.9), I::new(-0.01, 0.01), I::new(0.1, 0.12)];
    let (n, v, g) = forks(far);
    assert_eq!(n, 0, "{v:?} {g:?}");
    let near = [I::new(18.66, 18.68), I::new(-0.01, 0.01), I::new(0.1, 0.12)];
    let (n, v, g) = forks(near);
    assert!(n > 0 && n <= 4 && ink::interval::lipschitz(&g).is_finite(), "{n} {v:?} {g:?}");
}

#[test]
fn selects_on_one_condition_fork_once_together() {
    use ink::claims::{ClaimOptions, Status, moves, run_asserts};
    let dir = crate::common::Scratch::new("handed");
    for turns in [2, 4, 8, 16] {
        let v = crate::common::over_motion(&dir, &crate::common::handed(turns));
        let span = v.motion.expect("a motion");
        let claim = v.doc.asserts[0].claim.clone();
        let roots = v.doc.claim_roots(&claim);
        let before = forked_count();
        assert!(moves(&v, &roots, span) && forked_count() == before, "{turns} turns");
        let over = Ctx { t: span_mid(span), t_span: Some(span), ..v.ctx.clone() };
        for &f in &roots {
            let tape = Tape::new(&v.doc.g, f);
            let before = forked_count();
            eval_interval_scope(&tape, &over, [I::ENTIRE; 3], None);
            let n = forked_count() - before;
            assert!(n <= 3, "{turns} turns: {n} forks, {} jumps", tape.jumps.len());
            for (c, s) in [([10.0, 0.0, 0.0], (0.25, 0.35)), ([9.0, 1.0, 1.0], (0.55, 0.65)), ([5.0, 5.0, 0.0], (0.2, 0.7)), ([0.0, 10.0, 0.0], (0.5, 0.9))] {
                let b = c.map(|x: f64| I::new(x - 2.0, x + 2.0));
                let bound = eval_interval_scope(&tape, &Ctx { t: span_mid(s), t_span: Some(s), ..v.ctx.clone() }, b, None);
                for k in 0..5 * 5 * 5 * 11 {
                    let p = [k % 5, k / 5 % 5, k / 25 % 5].map(|j| j as f64 - 2.0);
                    let t = s.0 + (s.1 - s.0) * (k / 125) as f64 / 10.0;
                    let x = eval_point(&tape, &Ctx { t, ..v.ctx.clone() }, [c[0] + p[0], c[1] + p[1], c[2] + p[2]]);
                    assert!(bound.lo <= x && x <= bound.hi, "{turns} turns, t {t}: {x} outside {bound:?}");
                }
            }
        }
        let pool = rayon::ThreadPoolBuilder::new().num_threads(1).build().unwrap();
        let (status, n) = pool.install(|| {
            let mut v = crate::common::over_motion(&dir, &crate::common::handed(turns));
            let before = forked_count();
            let a = run_asserts(&mut v, None, false, ClaimOptions::default()).unwrap();
            (a.asserts[0].check.status, forked_count() - before)
        });
        assert!(status == Status::Holds && n < 2_000, "{turns} turns: {status:?}, {n} forks");
    }
}

#[test]
fn a_select_riding_a_fork_it_reads_jumps_with_it() {
    use ink::graph::{Graph, Var};
    let mut g = Graph::new();
    let (t, y) = (g.var(Var::T), g.var(Var::Y));
    let (half, two) = (g.constant(0.5), g.constant(2.0));
    let c = g.sub(t, half);
    let inner = g.select(c, y, two);
    let s = g.select(c, inner, two);
    let ts = g.sub(t, s);
    let f = g.max(s, ts);
    let tape = Tape::new(&g, f);
    let ctx = Ctx { t_span: Some((0.0, 1.0)), ..Ctx::new(0.5, vec![]) };
    let at = |t: f64| eval_point(&tape, &Ctx::new(t, vec![]), [0.0, -1.0, 0.0]);
    assert_eq!((at(0.25), at(0.5)), (1.25, 2.0));
    let b = [I::point(0.0), I::point(-1.0), I::point(0.0)];
    let (_, rate) = eval_interval_rates(&tape, &ctx, b, &Inputs { t: true, params: Vec::new() });
    assert!(!ink::interval::mag(rate[0]).is_finite(), "{rate:?}");
}

#[test]
fn a_jump_read_again_the_same_way_joins_at_once() {
    let copy = |j: usize| format!("(move (thread-iso 3 0.5) {} 0 0)", 0.05 * j as f64);
    let twice: String = (0..10).map(|j| format!(" (max {c} (- z 4)) (max {c} (- -4 z))", c = copy(j))).collect();
    let once: String = (0..10).map(|j| format!(" (max {} (min (- z 4) (- -4 z)))", copy(j))).collect();
    let near = [I::new(-1.34, -1.32), I::new(-0.01, 0.01), I::new(0.1, 0.12)];
    let bound = |src: &str| {
        let (d, tape) = tape_of(src);
        let ctx = d.ctx(&[], 0.0).unwrap();
        (tape.forked_steps() as f64 / tape.len() as f64, eval_interval(&tape, &ctx, near, None))
    };
    let (runs, twice) = bound(&format!("(min{twice})"));
    let (_, once) = bound(&format!("(min{once})"));
    assert!(runs <= 4.0 && twice == once, "{runs} runs, {twice:?}; read once: {once:?}");
}

#[test]
fn a_jump_read_as_a_select_condition_joins_at_once() {
    let copy = |j: usize| format!("(move (thread-iso 3 0.5) {} 0 0)", 0.05 * j as f64);
    let each: String = (0..10).map(|j| format!(" (select {} 1 -1)", copy(j))).collect();
    let union: String = (0..10).map(|j| format!(" {}", copy(j))).collect();
    let near = [I::new(-1.34, -1.32), I::new(-0.01, 0.01), I::new(0.1, 0.12)];
    let bound = |src: &str| {
        let (d, tape) = tape_of(src);
        let ctx = d.ctx(&[], 0.0).unwrap();
        (tape.forked_steps() as f64 / tape.len() as f64, eval_interval(&tape, &ctx, near, None))
    };
    let (runs, each) = bound(&format!("(min{each})"));
    let (_, once) = bound(&format!("(select (max{union}) 1 -1)"));
    assert!(runs <= 2.0 && each == once, "{runs} runs, {each:?}; through one select: {once:?}");
}

#[test]
fn a_bridge_part_tape_keeps_jumps_bounded() {
    let d = doc("(def bridge (unbridged (subtract (move (box 16 12 8) 0 0 4) (move (box 8 20 5) 0 0 2.5) (move (thread-iso 3 0.5) 5 0 0)) 0 45 1 10 0.8))");
    let ink::lang::Value::Print(p) = d.def("bridge").unwrap() else { panic!() };
    let tape = Tape::new(&d.g, p.shape);
    assert!(!tape.jumps.is_empty() && tape.forked_steps() <= 4 * tape.len() as u64, "{} jumps, {} forked steps of {}", tape.jumps.len(), tape.forked_steps(), tape.len());
}

fn check_bridge(shape: &str, accuracy: f64) -> ink::claims::Status {
    bridge_along(shape, accuracy, 1.0, 0.8, None)
}

fn unbridged_along_x(shape: &str, accuracy: f64, h: f64, step: f64) {
    assert_eq!(bridge_along(shape, accuracy, h, step, None), ink::claims::Status::Unknown, "{shape}");
    assert_eq!(bridge_along(shape, accuracy, h, step, Some((1.0, 0.0))), ink::claims::Status::Fails, "{shape}");
}

fn bridge_along(shape: &str, accuracy: f64, h: f64, step: f64, along: Option<(f64, f64)>) -> ink::claims::Status {
    let check = match along {
        None => format!("(unbridged part 0 45 {h} 10 {step})"),
        Some((dx, dy)) => format!("(unbridged-along part 0 45 {h} 10 {step} {dx} {dy})"),
    };
    bridge_claim(shape, accuracy, &check)
}

fn bridge_check(shape: &str, accuracy: f64, check: &str) -> ink::claims::Check {
    let check = check_doc(&format!("{shape} (require bridge (empty {check}) (accuracy {accuracy}))")).asserts.remove(0).check;
    if check.status == ink::claims::Status::Holds {
        assert!(matches!(check.held, Some(ink::claims::Held::Outright | ink::claims::Held::ToAccuracy { .. })), "{:?}", check.held);
    }
    check
}

fn bridge_claim(shape: &str, accuracy: f64, check: &str) -> ink::claims::Status {
    bridge_check(shape, accuracy, check).status
}

#[test]
fn unbridged_contact() {
    let shape = "(def walls (min (move (box 2 12 4.85) -5 0 2.425) (move (box 2 12 4.85) 5 0 2.425)))
        (def part (min walls (move (box 12 12 0.12) 0 0 5.06)))";
    unbridged_along_x(shape, 0.005, 1.0, 0.8);
}

#[test]
fn unbridged_tilted() {
    for (half, fails) in [(0.25, 0.0125), (0.875, 0.025)] {
        let shape = format!(
            "(def slot (max (slab-x -9 9) (- (abs (- z (+ 12 (* x (tan (deg->rad 40)))))) {half})))
            (def part (subtract (move (box 24 2 24) 0 0 12) slot))"
        );
        for along in [(1.0, 0.0), (0.0, 1.0)] {
            assert_eq!(bridge_along(&shape, fails, 1.0, 0.8, Some(along)), ink::claims::Status::Fails, "{half} {along:?}");
        }
        if half == 0.25 {
            assert_eq!(bridge_along(&shape, 0.025, 1.0, 0.8, Some((1.0, 0.0))), ink::claims::Status::Fails);
        }
    }
}

#[test]
#[ignore = "slow: owed for a change to the bridge check (std's unbridged) or to the bounds it reads"]
fn unbridged_tilted_steep_roof_is_no_failure() {
    for angle in [45, 50, 60] {
        let shape = format!(
            "(def slot (max (slab-x -6 6) (- (abs (- z (+ 12 (* x (tan (deg->rad {angle})))))) 0.25)))
            (def part (subtract (move (box 24 2 24) 0 0 12) slot))"
        );
        assert_ne!(bridge_along(&shape, 0.025, 1.0, 0.8, Some((1.0, 0.0))), ink::claims::Status::Fails, "{angle}");
    }
}

#[test]
fn unbridged_along_reads_every_direction_for_a_failure() {
    let cone = "(def part (max (slab-z 0 6) (- (len2 x y) (+ 4 z))))";
    assert_eq!(bridge_along(cone, 0.005, 1.0, 0.8, Some((1.0, 0.0))), ink::claims::Status::Holds);
    let wall = "(def u (+ (* x (cos (deg->rad 22.5))) (* y (sin (deg->rad 22.5)))))
        (def v (- (* y (cos (deg->rad 22.5))) (* x (sin (deg->rad 22.5)))))
        (def part (max (slab-z 0 3) (- (abs v) 2) (- u z) (- z u 1.5)))";
    assert_eq!(bridge_along(wall, 0.01, 2.0, 0.8, Some((1.0, 0.0))), ink::claims::Status::Holds);
    let hole = "(def part (subtract (move (box 14 12 8) 0 0 4) (min (move (cylinder-y 3 20) 0 0 4) (move (box 6 20 4) 0 0 2))))";
    assert_eq!(bridge_along(hole, 0.05, 1.0, 0.8, Some((1.0, 0.0))), ink::claims::Status::Fails);
}

#[test]
#[ignore = "slow: owed for a change to the bridge check (std's unbridged) or to the bounds it reads"]
fn unbridged_oblique_slot() {
    let shape = "(def slot (max (slab-x -9 9) (- (abs (- z (+ 12 (* x (tan (deg->rad 33)))))) 0.06)))
        (def part (rotate-z (subtract (move (box 24 3 24) 0 0 12) slot) 23))";
    assert_eq!(check_bridge(shape, 0.025), ink::claims::Status::Unknown);
}

#[test]
#[ignore = "slow: owed for a change to the bridge check (std's unbridged) or to the bounds it reads"]
fn unbridged_thin_roof() {
    let shape = "(def walls (min (move (box 2 12 4.98) -5 0 2.49) (move (box 2 12 4.98) 5 0 2.49)))
        (def part (min walls (move (box 12 12 0.04) 0 0 5.02)))";
    assert_eq!(check_bridge(shape, 0.005), ink::claims::Status::Unknown);
}

#[test]
#[ignore = "slow: owed for a change to the bridge check (std's unbridged) or to the bounds it reads"]
fn unbridged_strip_between_walls() {
    let shape = "(def walls (min (move (box 2 22 8) -1.3 0 4) (move (box 2 22 8) 1.3 0 4)))
        (def part (min walls (move (box 0.4 20 0.8) 0 0 5.4) (move (box 3 1 6) 0 -10 3)))";
    assert_eq!(check_bridge(shape, 0.05), ink::claims::Status::Unknown);
    assert_eq!(bridge_along(shape, 0.05, 1.0, 0.8, Some((0.0, 1.0))), ink::claims::Status::Fails);
}

#[test]
fn unbridged_bottom_chamfer() {
    let shape = "(def part (max (move (box 12 12 6) 0 0 3) (- (abs x) (+ 5 z))))";
    assert_eq!(check_bridge(shape, 0.05), ink::claims::Status::Holds);
}

#[test]
fn unbridged_chamfer_past_angle() {
    let tiny = "(def part (max (move (box 12 12 6) 0 0 3) (- (abs x) (+ 5 (* 1.001 z)))))";
    assert_eq!(check_bridge(tiny, 0.05), ink::claims::Status::Holds);
    let steep = "(def part (max (move (box 16 12 6) 0 0 3) (- (abs x) (+ 5 (* (tan (deg->rad 49)) z)))))";
    unbridged_along_x(steep, 0.05, 1.0, 0.8);
    let deg46 = "(def part (max (move (box 16 12 6) 0 0 3) (- (abs x) (+ 5 (* (tan (deg->rad 46)) z)))))";
    unbridged_along_x(deg46, 0.01, 1.0, 0.8);
}

#[test]
fn unbridged_round_hole() {
    let shape = "(def part (subtract (move (box 10 6 10) 0 0 5) (move (cylinder-y 1.5 10) 0 0 5)))";
    assert_eq!(check_bridge(shape, 0.05), ink::claims::Status::Unknown);
}

#[test]
fn unbridged_short_shallow_slot() {
    let shape = "(def part (subtract (move (box 16 12 8) 0 0 4) (move (box 8 20 0.5) 0 0 4)))";
    assert_eq!(check_bridge(shape, 0.05), ink::claims::Status::Holds);
}

#[test]
fn unbridged_overlapping_union() {
    let shape = "(def part (min (move (box 2 12 5.1) -5 0 2.55) (move (box 2 12 5.1) 5 0 2.55) (move (box 12 12 0.8) 0 0 5.4)))";
    assert_eq!(check_bridge(shape, 0.05), ink::claims::Status::Holds);
}

#[test]
fn unbridged_flush_union() {
    let shape = "(def part (min (move (box 2 12 5) -5 0 2.5) (move (box 2 12 5) 5 0 2.5) (move (box 12 12 0.8) 0 0 5.4)))";
    assert_eq!(check_bridge(shape, 0.05), ink::claims::Status::Holds);
    assert_eq!(check_bridge(shape, 1e-5), ink::claims::Status::Holds);
    let touching = "(def part (min (move (box 2 12 5) -5 0 2.5) (move (box 2 12 5) 5 0 2.5) (move (box 12 12 1) 0 0 5.5)))";
    assert_eq!(check_bridge(touching, 0.05), ink::claims::Status::Holds);
    let gapped = "(def part (min (move (box 2 12 5) -5 0 2.5) (move (box 2 12 5) 5 0 2.5) (move (box 12 12 0.8) 0 0 5.55)))";
    unbridged_along_x(gapped, 0.05, 1.0, 0.8);
}

#[test]
fn unbridged_scaled_flush_union() {
    let part = |bottom: &str| {
        format!(
            "(def part (min (move (box 2 12 5) -5 0 2.5) (move (box 2 12 5) 5 0 2.5)
                (max (slab-x -6 6) (slab-y -6 6) (- (* 2 {bottom}) (* 2 z)) (- z 6))))"
        )
    };
    assert_eq!(check_bridge(&part("5"), 0.05), ink::claims::Status::Holds);
    assert_eq!(check_bridge(&part("5.000000000000001"), 0.05), ink::claims::Status::Holds);
    unbridged_along_x(&part("5.15"), 0.05, 1.0, 0.8);
}

#[test]
fn unbridged_hanging_fins() {
    let shape = "(def fin (max (- (* (tan (deg->rad 80)) (abs x)) (- z 2)) (- (abs y) 6) (- z 5.2)))
        (def part (min (move (box 20 12 0.8) 0 0 5.4) (move (box 2 12 6) -10 0 3) (move fin -2 0 0) (move fin 6 0 0) (move fin 9.8 0 0)))";
    assert_eq!(check_bridge(shape, 0.15), ink::claims::Status::Unknown);
}

#[test]
#[ignore = "slow: owed for a change to the bridge check (std's unbridged) or to the bounds it reads"]
fn unbridged_sliced_bearing() {
    let beam = "(def beam (min (move (box 2 12 5.1) -5 0 2.55) (move (box 2 12 5.1) 5 0 2.55) (move (box 12 12 0.8) 0 0 5.4)))";
    let wide_cut = format!("{beam} (def part (subtract beam (move (box 3 14 0.15) 5 0 4.999)))");
    unbridged_along_x(&wide_cut, 0.05, 1.0, 0.8);
    let micron_cut = format!("{beam} (def part (subtract beam (move (box 3 14 0.001) 5 0 4.999)))");
    assert_eq!(check_bridge(&micron_cut, 0.05), ink::claims::Status::Holds);
    assert_eq!(bridge_along(&micron_cut, 0.0003, 1.0, 0.8, Some((1.0, 0.0))), ink::claims::Status::Fails);
}

#[test]
fn unbridged_zero_seam_in_bearings() {
    let beam = "(def beam (min (move (box 2 12 5.1) -5 0 2.55) (move (box 2 12 5.1) 5 0 2.55) (move (box 12 12 0.8) 0 0 5.4)))";
    let zero_seam = format!("{beam} (def part (max beam (neg (abs (- z 4.999)))))");
    assert_eq!(check_bridge(&zero_seam, 0.05), ink::claims::Status::Holds);
    let real_gap = format!("{beam} (def part (max beam (- 0.075 (abs (- z 4.999)))))");
    unbridged_along_x(&real_gap, 0.05, 1.0, 0.8);
}

fn teardrop_hole(angle: u32) -> String {
    format!(
        "(def rc (cos (deg->rad {angle})))
        (def rs (sin (deg->rad {angle})))
        (def hz (- z 10))
        (def drop (min (- (len2 x hz) 1.5) (max (+ (* rs x) (* rc (- hz (/ 1.5 rc)))) (+ (* (neg rs) x) (* rc (- hz (/ 1.5 rc)))) (- (* 1.5 rc) hz))))
        (def part (subtract (move (box 18 6 20) 0 0 10) drop))"
    )
}

#[test]
fn unbridged_teardrop_hole() {
    assert_eq!(check_bridge(&teardrop_hole(50), 0.05), ink::claims::Status::Holds);
}

#[test]
#[ignore = "slow: owed for a change to the bridge check (std's unbridged) or to the bounds it reads"]
fn unbridged_teardrop_past_angle() {
    let part = teardrop_hole(35);
    assert_ne!(check_bridge(&part, 0.05), ink::claims::Status::Holds);
    unbridged_along_x(&part, 0.005, 1.0, 0.8);
}

#[test]
fn unbridged_floating_block() {
    let shape = "(def part (move (box 24 16 3) 0 0 6.5))";
    assert_eq!(check_bridge(shape, 0.5), ink::claims::Status::Unknown);
    unbridged_along_x(shape, 0.05, 1.0, 0.8);
}

#[test]
#[ignore = "slow: owed for a change to the bridge check (std's unbridged) or to the bounds it reads"]
fn unbridged_cone_undersides() {
    let cone = |angle: u32| format!("(def part (max (slab-z 0 12) (- (len2 x y) (+ 8 (* z (tan (deg->rad {angle})))))))");
    assert_eq!(check_bridge(&cone(40), 0.05), ink::claims::Status::Holds);
    unbridged_along_x(&cone(50), 0.005, 1.0, 0.8);
}

#[test]
#[ignore = "slow: owed for a change to the bridge check (std's unbridged) or to the bounds it reads"]
fn unbridged_rounded_undersides() {
    let fillet = "(def part (max (slab-z 0 12) (slab-y -4 4) (- (abs x) (+ 5 (sqrt (- 100 (square (max 0 (- 6 z)))))))))";
    assert_eq!(check_bridge(fillet, 0.05), ink::claims::Status::Holds);
    unbridged_along_x("(def part (move (sphere 15) 0 0 15))", 0.05, 1.0, 0.8);
}

#[test]
#[ignore = "slow: owed for a change to the bridge check (std's unbridged) or to the bounds it reads"]
fn unbridged_round_flank_witnesses() {
    for (radius, accuracy) in [(4, 0.005), (15, 0.05)] {
        let size = 2 * radius + 12;
        let z = size / 2;
        let part = format!("(def part (subtract (move (box {size} 6 {size}) 0 0 {z}) (move (cylinder-y {radius} 12) 0 0 {z})))");
        unbridged_along_x(&part, accuracy, 1.0, 0.8);
    }
}

#[test]
fn unbridged_bed_band() {
    let groove = "(def part (subtract (move (box 28 12 5) 0 0 2.5) (box 1 16 0.4)))";
    assert_eq!(check_bridge(groove, 0.05), ink::claims::Status::Holds);
    assert_eq!(check_bridge("(def part (move (box 24 12 0.125) 0 0 0.1875))", 0.005), ink::claims::Status::Unknown);
}

#[test]
fn unbridged_bed_film() {
    let part = "(def part (move (box 24 16 3) 0 0 1.501))";
    assert_eq!(check_bridge(part, 0.15), ink::claims::Status::Holds);
    unbridged_along_x(part, 0.0003, 1.0, 0.8);
}

#[test]
fn unbridged_low_ledge() {
    let part = "(def part (min (move (box 24 4 1) 0 0 0.502) (move (box 3 4 2) -10.5 0 1)))";
    assert_eq!(check_bridge(part, 0.05), ink::claims::Status::Holds);
    unbridged_along_x(part, 0.0005, 1.0, 0.8);
}

#[test]
fn unbridged_thin_plate_at_short_height() {
    let part = "(def part (move (box 24 12 0.125) 0 0 0.1875))";
    unbridged_along_x(part, 0.005, 0.1, 0.8);
}

#[test]
#[ignore = "slow: owed for a change to the bridge check (std's unbridged) or to the bounds it reads"]
fn unbridged_shelf_joint() {
    for (width, y, expected) in [(5.125, 4.4375, ink::claims::Status::Holds), (5.0, 4.5, ink::claims::Status::Holds), (4.875, 4.5625, ink::claims::Status::Unknown)] {
        let part = format!(
            "(def wall (move (box 40 4 30) 0 0 15))
            (def shelf (max (move (box 16 {width} 9) -10 {y} 25.5) (- (* (sin (deg->rad 50)) (- y 2)) (* (cos (deg->rad 50)) (- z 22)))))
            (def part (min wall shelf))"
        );
        assert_eq!(check_bridge(&part, 0.05), expected);
    }
}

#[test]
#[ignore = "slow: owed for a change to the bridge check (std's unbridged) or to the bounds it reads"]
fn unbridged_rectangular_bearing_edges() {
    use ink::claims::Status::Holds;
    let narrow = "(def part (min (move (box 2 10 5.125) -5 0 2.5625) (move (box 2 10 5.125) 5 0 2.5625) (move (box 12 12 1) 0 0 5.5)))";
    unbridged_along_x(narrow, 0.05, 1.0, 0.8);
    for (width, centre, roof) in [(1.0, 4.5, 10.0), (2.0, 5.015625, 12.03125)] {
        let part = format!("(def part (min (move (box {width} 12 5.125) -{centre} 0 2.5625) (move (box {width} 12 5.125) {centre} 0 2.5625) (move (box {roof} 12 1) 0 0 5.5)))");
        assert_eq!(bridge_along(&part, 0.05, 1.0, 1.0, None), Holds, "{width}");
    }
    let too_thin = "(def part (min (move (box 0.8 12 5.125) -4.4 0 2.5625) (move (box 0.8 12 5.125) 4.4 0 2.5625) (move (box 9.6 12 1) 0 0 5.5)))";
    unbridged_along_x(too_thin, 0.05, 1.0, 1.0);
}

#[test]
fn unbridged_roof_on_bridged_rib() {
    let part = "(def walls (min (move (box 2 12 5.125) -4.5 0 2.5625) (move (box 2 12 5.125) 4.5 0 2.5625)))
        (def rib (move (box 11 12 1.25) 0 0 5.625))
        (def part (min walls rib (move (box 11 12 1) 0 0 6.5)))";
    assert_eq!(check_bridge(part, 0.05), ink::claims::Status::Holds);
}

#[test]
fn unbridged_slanted_channel() {
    let part = format!("(def part {})", slanted_channel(8.0));
    unbridged_along_x(&part, 0.05, 1.0, 0.8);
    assert_eq!(bridge_along(&part, 0.2, 1.0, 0.8, Some((1.0, -1.0))), ink::claims::Status::Holds);
    assert!(bridge_holds(&part, "(unbridged-along part 0 45 1 10 0.8 1 -1)"));
}

fn slanted_channel(width: f64) -> String {
    let half = width / 2.0;
    format!("(subtract (move (box 34 34 8) 0 0 4) (max (- (abs (* 0.7071067811865476 (- y x))) {half}) (- (abs (* 0.7071067811865476 (+ x y))) 10) (- z 4)))")
}

fn closed_channels(width: f64, at: &[f64]) -> String {
    let half = width / 2.0;
    let air: String = at.iter().map(|x| format!(" (max (- (abs (- x {x})) {half}) (- (abs y) 10) (- z 4))")).collect();
    format!("(subtract (move (box 34 34 8) 0 0 4) (min{air}))")
}

fn bridge_holds(part: &str, check: &str) -> bool {
    bridge_claim(part, 0.05, check) == ink::claims::Status::Holds
}

#[test]
fn unbridged_slanted_bearings() {
    use ink::claims::Status::Holds;
    assert_eq!(check_bridge(&format!("(def part {})", slanted_channel(2.0)), 0.05), Holds);
    for angle in [17.0f64, 30.0, 45.0, 63.0] {
        let turned = |shape: String| format!("(def part (rotate-z {shape} {angle}))");
        assert_eq!(check_bridge(&turned(closed_channels(2.0, &[0.0])), 0.05), Holds, "{angle}");
        let (c, s) = (angle.to_radians().cos(), angle.to_radians().sin());
        let across = format!("(unbridged-along part 0 45 1 10 0.8 {c} {s})");
        assert!(bridge_holds(&turned(closed_channels(8.0, &[0.0])), &across), "{angle}");
        assert!(bridge_holds(&turned(closed_channels(2.0, &[0.0, 5.0])), "(unbridged part 0 45 1 10 0.8)"), "{angle}");
    }
}

#[test]
fn unbridged_turned_along_its_turn() {
    let slot = "(subtract (move (box 16 12 8) 0 0 4) (move (box 8 20 5) 0 0 2.5))";
    let boxes = "(min (move (box 2 12 5.125) -5 0 2.5625) (move (box 2 12 5.125) 5 0 2.5625) (move (box 12 12 1) 0 0 5.5))";
    for angle in [0.0f64, 15.0, 30.0, 45.0, 67.3, 90.0, 135.0, 200.0, -30.0] {
        let along = format!("(unbridged-along part 0 45 1 10 0.8 (nth (sin-cos-deg {angle}) 1) (nth (sin-cos-deg {angle}) 0))");
        for shape in [slot, boxes, "(subtract (move (box 16 12 8) 0 0 4) (move (box 8.7 20 5) 0 0 2.5))"] {
            assert!(bridge_holds(&format!("(def part (rotate-z {shape} {angle}))"), &along), "{angle} {shape}");
        }
        assert!(bridge_holds(&format!("(def part (move (rotate-z {slot} {angle}) 3.3 -1.7 0))"), &along), "{angle}");
    }
    for angle in [17.0f64, 30.0, 45.0, 67.3] {
        let (c, s) = (angle.to_radians().cos(), angle.to_radians().sin());
        let along = format!("(unbridged-along part 0 45 1 10 0.8 {c} {s})");
        for shape in [slot, boxes] {
            assert_eq!(bridge_claim(&format!("(def part (rotate-z {shape} {angle}))"), 0.05, &along), ink::claims::Status::Holds, "{angle} {shape}");
        }
    }
    for shape in [
        "(min (max (- (abs (- (* 10 x) y)) 60) (- (abs (- (+ x (* 10 y)) 62)) 18) (slab-z 0 5.125)) (max (- (abs (- (* 10 x) y)) 60) (- (abs (- (+ x (* 10 y)) -62)) 18) (slab-z 0 5.125)) (max (- (- (* 10 x) y) 60) (- (- y (* 10 x)) 60) (- (abs (+ x (* 10 y))) 80) (slab-z 5 6)))",
        "(subtract (max (- (abs (- (* 10 x) y)) 60) (- (abs (+ x (* 10 y))) 80) (slab-z 0 6)) (max (- (abs (+ x (* 10 y))) 44) (slab-z -1 5)))",
    ] {
        assert_eq!(bridge_claim(&format!("(def part {shape})"), 0.05, "(unbridged-along part 0 45 1 10 0.8 1 10)"), ink::claims::Status::Holds, "{shape}");
    }
}

#[test]
fn unbridged_slanted_never_holds_past_tolerance() {
    let along = |dx: f64, dy: f64| format!("(unbridged-along part 0 45 1 10 0.8 {dx} {dy})");
    let every = "(unbridged part 0 45 1 10 0.8)".to_string();
    let slot = "(subtract (move (box 16 12 8) 0 0 4) (move (box 8 20 5) 0 0 2.5))";
    let wall = |w: f64, l: f64, x: f64| format!("(move (box {w} {l} 5.125) {x} 0 2.5625)");
    let roof = "(move (box 12 12 1) 0 0 5.5)";
    let mut cases = vec![
        (slanted_channel(12.0), along(1.0, -1.0)),
        (slanted_channel(10.2), along(1.0, -1.0)),
        (slanted_channel(8.0), along(1.0, 0.0)),
        (slanted_channel(8.0), every.clone()),
        (slanted_channel(4.0), along(1.0, 1.0)),
        (format!("(subtract {} (move (rotate-z (box 0.6 0.6 5) 45) 3 3 6.5))", slanted_channel(2.0)), every.clone()),
        (
            "(min (subtract (move (box 34 34 4) 0 0 2) (max (- (abs (* 0.7071067811865476 (- y x))) 1) (- (abs (* 0.7071067811865476 (+ x y))) 10))) (move (box 34 34 3) 0 0 5.6))"
                .to_string(),
            every.clone(),
        ),
    ];
    for angle in [17.0f64, 30.0, 45.0, 63.0] {
        let (c, s) = (angle.to_radians().cos(), angle.to_radians().sin());
        let turned = |shape: &str| format!("(rotate-z {shape} {angle})");
        cases.extend([
            (turned(&closed_channels(12.0, &[0.0])), along(c, s)),
            (turned(&closed_channels(8.0, &[0.0])), along(-s, c)),
            (turned(slot), every.clone()),
            (turned(slot), along(-s, c)),
            (turned("(min (move (box 2 12 4.85) -5 0 2.425) (move (box 2 12 4.85) 5 0 2.425) (move (box 12 12 0.12) 0 0 5.06))"), along(c, s)),
            (turned(&format!("(min {} {} {roof})", wall(2.0, 10.0, -5.0), wall(2.0, 10.0, 5.0))), along(c, s)),
            (turned(&format!("(subtract (min {} {} {roof}) (move (box 3 14 0.15) 5 0 5.0))", wall(2.0, 12.0, -5.0), wall(2.0, 12.0, 5.0))), along(c, s)),
            (turned(&format!("(min {} (move (box 16 12 1) 2 0 5.5))", wall(2.0, 12.0, -5.0))), along(c, s)),
            (turned("(move (box 24 16 3) 0 0 6.5)"), along(c, s)),
            (turned("(subtract (move (box 24 2 24) 0 0 12) (max (slab-x -9 9) (- (abs (- z (+ 12 (* x (tan (deg->rad 40)))))) 0.25)))"), every.clone()),
        ]);
        let exact = |a: f64, across: bool| match across {
            false => format!("(unbridged-along part 0 45 1 10 0.8 (nth (sin-cos-deg {a}) 1) (nth (sin-cos-deg {a}) 0))"),
            true => format!("(unbridged-along part 0 45 1 10 0.8 (neg (nth (sin-cos-deg {a}) 0)) (nth (sin-cos-deg {a}) 1))"),
        };
        let walls = format!("{} {}", wall(2.0, 12.0, -5.0), wall(2.0, 12.0, 5.0));
        cases.extend([
            (turned("(subtract (move (box 16 12 8) 0 0 4) (move (box 10.2 20 5) 0 0 2.5))"), exact(angle, false)),
            (turned(slot), exact(angle, true)),
            (turned(slot), exact(angle + 1.0, false)),
            (turned(&format!("(min {walls} (move (box 12 12.3 1) 0 0 5.5))")), exact(angle, false)),
            (turned(&format!("(min {} (move {} 0 0.3 0) {roof})", wall(2.0, 12.0, -5.0), wall(2.0, 12.0, 5.0))), exact(angle, false)),
            (format!("(min {} (rotate-z {roof} {}))", turned(&format!("(min {walls})")), angle + 2.0), exact(angle, false)),
            (turned(&format!("(min {} {roof})", wall(2.0, 12.0, -5.0))), exact(angle, false)),
            (turned(&format!("(min {walls} {roof})")), exact(angle, true)),
            (turned(&format!("(subtract {slot} (move (box 0.6 0.6 5) 0 5.8 6.5))")), exact(angle, false)),
        ]);
    }
    for (shape, check) in &cases {
        let part = format!("(def part {shape})");
        assert!(!bridge_holds(&part, check), "{part} {check}");
    }
    for width in [10.2, 12.0] {
        assert_eq!(bridge_along(&format!("(def part {})", slanted_channel(width)), 0.05, 1.0, 0.8, Some((1.0, -1.0))), ink::claims::Status::Fails, "{width}");
    }
}

#[test]
fn unbridged_along_does_not_pass_by_an_unasked_axis() {
    use ink::claims::Status::{Fails, Holds};
    let part = "(def part (min (move (box 2 12 5.125) -5 0 2.5625) (move (box 2 12 5.125) 5 0 2.5625) (move (box 12 12 1) 0 0 5.5)))";
    assert_eq!(bridge_along(part, 0.05, 1.0, 0.8, Some((1.0, 0.0))), Holds);
    assert_eq!(bridge_along(part, 0.05, 1.0, 0.8, Some((0.0, 1.0))), Fails);
    assert_ne!(bridge_along(part, 0.05, 1.0, 0.8, Some((1.0, 1.0))), Holds);
}

#[test]
fn a_polygon_built_within_its_allowance_carries_it() {
    use ink::claims::{ClaimOptions, Status, run_asserts};
    let d = doc("(def slot (max (polygon (vec (vec 0 0 0) (vec 100 0 1) (vec 100 40 0) (vec 0 40 1))) (- (abs z) 1)))
        (require near-edge (subset (probe 50 39.9999999 0) slot))
        (require fits-barely (subset (move (box 40 39.9999999 1) 50 20 0) slot) (accuracy 2e-6))
        (require fits (subset (move (box 40 39.9999999 1) 50 20 0) slot))
        (require clear-out (subset (probe 50 41 0) slot))");
    let width = 100.0 * 1e-9 * (100f64.powi(2) + 40f64.powi(2)).sqrt();
    assert!(d.allowances.len() == 1 && (d.allowances[0].1 - width).abs() < 1e-12 * width, "{:?}", d.allowances);
    let mut v = default_view(d);
    let result = run_asserts(&mut v, None, false, ClaimOptions::default()).unwrap();
    let held: Vec<(Status, bool)> = result.asserts.iter().map(|a| (a.check.status, a.check.accuracy.is_some())).collect();
    assert_eq!(
        held,
        [(Status::Unknown, false), (Status::Unknown, false), (Status::Holds, true), (Status::Fails, true)],
        "{:?}",
        result.asserts.iter().map(|a| &a.check).collect::<Vec<_>>()
    );
    let why = format!("{:?}", result.asserts[0].check.evidence);
    assert!(why.contains("built within an allowance") && !why.contains("from its own measure"), "{why}");
}

#[test]
fn unbridged_bounds_are_only_read_by_empty() {
    for (source, message) in [
        ("(require forged (empty (print-overhang (box 1 1 1) 0 1 1)))", "unknown function 'print-overhang'"),
        ("(require forged (empty (print-bridge (box 1 1 1) 0 1 1 10 0.8 (vec (vec 1 0)) 1)))", "unknown function 'print-bridge'"),
        ("(body false-solid (shape (unbridged (box 10 10 10) 0 45 1 10 0.8)))", "got a region bounded for empty"),
    ] {
        let model = format!("(import \"std\") {source}");
        let error = ink::load_str(&model, "test", Path::new(ROOT)).err().expect("invalid use of bridge region");
        assert!(error.message.contains(message), "{source}: {error:?}");
    }
}

#[test]
fn unbridged_tolerance_stackup_thresholds() {
    use ink::claims::{
        Held,
        Status::{Fails, Holds},
    };
    let on_bed = bridge_check("(def part (move (box 10 10 2) 0 0 1))", 0.05, "(overhangs part 0 45 1)");
    assert_eq!(on_bed.status, Holds);
    assert_eq!(on_bed.held, Some(Held::Outright));
    let extruded = bridge_check("(def part (extrude-z (rect-2d 12 12) 0 2))", 0.05, "(overhangs part 0 45 1)");
    assert_eq!(extruded.status, Holds);
    assert_eq!(extruded.held, Some(Held::Outright));
    let bed_bridge = bridge_check("(def part (move (box 10 10 2) 0 0 1))", 0.05, "(unbridged part 0 45 1 10 0.8)");
    assert_eq!(bed_bridge.status, Holds);
    assert_eq!(bed_bridge.held, Some(Held::Outright));

    let stacked = |gap: f64| format!("(def part (min (move (box 10 10 2) 0 0 1) (move (box 10 10 1) 0 0 {})))", 2.5 + gap);
    let c_gap = bridge_check(&stacked(0.02), 0.05, "(overhangs part 0 45 1)");
    assert_eq!(c_gap.status, Holds);
    assert!(matches!(c_gap.held, Some(Held::ToAccuracy { .. })), "{:?}", c_gap.held);
    assert_eq!(bridge_claim(&stacked(0.15), 0.05, "(overhangs part 0 45 1)"), Fails);
    assert_eq!(bridge_claim(&stacked(0.002), 0.0005, "(overhangs part 0 45 1)"), Fails);

    let span_tunnel = |w: f64| format!("(def part (subtract (move (box {} 12 8) 0 0 4) (move (box {w} 20 5) 0 0 2.5)))", w + 8.0);
    let c_span = bridge_check(&span_tunnel(10.02), 0.05, "(unbridged-along part 0 45 1 10 0.8 1 0)");
    assert_eq!(c_span.status, Holds);
    assert!(matches!(c_span.held, Some(Held::ToAccuracy { .. })), "{:?}", c_span.held);
    assert_eq!(bridge_along(&span_tunnel(10.15), 0.05, 1.0, 0.8, Some((1.0, 0.0))), Fails);
    assert_eq!(bridge_along(&span_tunnel(10.02), 0.005, 1.0, 0.8, Some((1.0, 0.0))), Fails);
}

#[test]
fn printability_bed_subset_ranged_and_height_validation() {
    use ink::claims::{
        Evidence, Held,
        Status::{Fails, Holds, Unknown},
    };
    for expr in [
        "(require bad (empty (overhangs (box 4 4 2) (* 100 x) 45 1)))",
        "(require bad (empty (overhangs (box 4 4 2) (max 0 (- 1.5 (* 30 (max 0 (- (abs x) 0.02))))) 45 1)))",
        "(require bad (empty (unbridged (box 4 4 2) (+ y z) 45 1 10 0.8)))",
        "(require bad (empty (unbridged-along (box 4 4 2) x 45 1 10 0.8 1 0)))",
    ] {
        let model = format!("(import \"std\") {expr}");
        let err = ink::load_str(&model, "test", Path::new(ROOT)).err().expect("spatial z0 must be rejected");
        assert!(err.message.contains("bed height must not depend on position"), "{expr}: {err:?}");
    }
    {
        let r = check_doc(
            "(def z-bed (ranged 0.8 1.2))
             (def blk (move (box 6 6 2) 0 0 2))
             (require bed-ranged-ok (empty (overhangs (move (box 6 6 4) 0 0 2.5) z-bed 45 1)))
             (require bed-ranged-fail (empty (overhangs blk z-bed 45 1)))
             (require bed-t-ok (empty (overhangs (move (box 6 6 4) 0 0 (+ 2 (* 1mm/s t))) (* 1mm/s t) 45 1)))",
        );
        assert_eq!(r.asserts[0].check.status, Holds);
        assert_eq!(r.asserts[1].check.status, Fails);
        assert_eq!(r.asserts[2].check.status, Holds);
    }

    {
        let r = check_doc(
            "(def floater (move (box 4 4 1) 0 0 5))
             (require zero-target (subset (overhangs floater 0 45 1) 0))
             (require all-space (subset (overhangs floater 0 45 1) -1))
             (require self-target (subset (overhangs floater 0 45 1) floater))",
        );
        assert_eq!(r.asserts[0].check.status, Fails, "{:?}", r.asserts[0].check);
        assert_eq!(r.asserts[1].check.status, Holds, "{:?}", r.asserts[1].check);
        assert_eq!(r.asserts[1].check.held, Some(Held::Outright));
        assert_eq!(r.asserts[2].check.status, Holds, "{:?}", r.asserts[2].check);
        assert_eq!(r.asserts[2].check.held, Some(Held::Outright));
    }

    {
        let r = check_doc(
            "(def max-span (ranged 7 10))
             (def tunnel (subtract (move (box 16 12 8) 0 0 4) (move (box 8 20 5) 0 0 2.5)))
             (require span-range-fails (empty (unbridged-along tunnel 0 45 1 max-span 0.8 1 0)))",
        );
        assert_eq!(r.asserts[0].check.status, Fails, "{:?}", r.asserts[0].check);
    }

    for h_expr in ["0.05", "0.02"] {
        let r = check_doc(&format!("(require too-short (empty (overhangs (move (box 6 6 2) 0 0 1) 0 45 {h_expr})) (accuracy 0.05))"));
        assert_eq!(r.asserts[0].check.status, Unknown, "h={h_expr}: {:?}", r.asserts[0].check);
        match &r.asserts[0].check.evidence {
            Evidence::NotCovered(why) => assert!(why.contains("lookdown height h") && why.contains("accuracy"), "{why}"),
            other => panic!("expected Evidence::NotCovered for h={h_expr}, got {other:?}"),
        }
    }
    let r = check_doc("(require spatial-h (empty (overhangs (move (box 6 6 2) 0 0 1) 0 45 (+ 1 z))) (accuracy 0.05))");
    assert_eq!(r.asserts[0].check.status, Holds, "{:?}", r.asserts[0].check);
    let r = check_doc(
        "(def p (ranged -1 1))
             (require ranged-h (empty (overhangs (move (box 6 6 2) 0 0 1) 0 45 (- (+ 1.5 (* p p)) (* 2 p)))) (accuracy 0.05))",
    );
    assert_eq!(r.asserts[0].check.status, Holds, "{:?}", r.asserts[0].check);
    let r = check_doc(
        "(def h (ranged 0.02 1))
             (require below-bed-short-h (empty (overhangs (move (box 6 6 2) 0 0 -2) 0 45 h)) (accuracy 0.05))",
    );
    assert_eq!(r.asserts[0].check.status, Unknown, "{:?}", r.asserts[0].check);
}

#[test]
fn unbridged_micron_scale_invariance() {
    use ink::claims::Status::{Fails, Holds};
    let good = "(def part (subtract (move (box 12um 10um 6um) 0 0 3um) (move (box 8um 16um 4um) 0 0 2um)))";
    assert_eq!(bridge_claim(good, 0.0002, "(unbridged part 0 45 2um 10um 1um)"), Holds);
    let wide = "(def part (subtract (move (box 15um 10um 6um) 0 0 3um) (move (box 11um 16um 4um) 0 0 2um)))";
    assert_eq!(bridge_claim(wide, 0.0002, "(unbridged-along part 0 45 2um 10um 1um 1 0)"), Fails);
    let gapped = "(def part (min (move (box 10um 10um 3um) 0 0 1.5um) (move (box 10um 10um 2um) 0 0 4.6um)))";
    assert_eq!(bridge_claim(gapped, 0.0002, "(overhangs part 0 45 2um)"), Fails);
}

#[test]
fn a_family_draws_each_member_of_its_table() {
    let dir = crate::common::Scratch::new("family");
    let write = |name: &str, text: &str| std::fs::write(dir.join(name), text).unwrap();
    write("cube.ink", "(import \"std\")\n(members spec its-name)\n(def size (get spec \"size\"))\n(body part (shape (box size size size)) (attr spec spec))\n");
    let index = r#"{"cube": {"record": {"family": "cube", "size": 1}, "members": {"cube-S": {}}, "groups": [{"record": {"size": 3}, "members": {"608": {"name": "large"}}}]}}"#;
    write("families.json", index);
    let num = |d: &Doc, n: &str| match d.def(n) {
        Some(ink::lang::Value::Field(f, _)) => d.g.as_const(*f),
        _ => None,
    };
    let load = |name: &str| ink::load_file(&dir.join(name)).unwrap_or_else(|e| panic!("{name}: {e:?}"));
    let (small, large) = (load("cube-S.ink"), load("608.ink"));
    assert_eq!((num(&small, "size"), num(&large, "size"), num(&load("cube.ink"), "size")), (Some(1.0), Some(3.0), Some(1.0)));
    assert_ne!(small.sources(), large.sources());
    let called = |d: &Doc| match d.def("its-name") {
        Some(ink::lang::Value::Str(s)) => s.to_string(),
        _ => String::new(),
    };
    assert_eq!([called(&small), called(&large), called(&load("cube.ink"))], ["cube-S", "608", "cube-S"]);
    write(
        "two.ink",
        "(import \"cube-S.ink\" as s)\n(import \"608.ink\" as l)\n(def l-size (get (read-json \"608.json\") \"size\"))\n\
         (assembly root (instance a s.part) (instance b l.part (at (move 5 0 0))))\n",
    );
    let two = load("two.ink");
    assert_eq!((num(&two, "s.size"), num(&two, "l.size"), num(&two, "l-size")), (Some(1.0), Some(3.0), Some(3.0)));
    let names = two.imported_files();
    assert!(names.iter().any(|f| f.ends_with("cube-S.ink")) && names.iter().any(|f| f.ends_with("608.ink")) && !names.iter().any(|f| f.ends_with("cube.ink")), "{names:?}");
    let err = |name: &str| ink::load_file(&dir.join(name)).err().unwrap_or_else(|| panic!("{name} loads"));
    write("typo.ink", "(import \"cube-M.ink\")\n");
    let e = err("typo.ink");
    assert!(e.message.contains("names no member cube-M") && e.hint.as_deref().is_some_and(|h| h.contains("cube-S.ink")), "{e:?}");
    write("families.json", &index.replace("}}]}}", "}},]}}"));
    assert!(err("cube-S.ink").message.contains("invalid JSON in"), "a broken index says so");
    write("families.json", &index.replace(r#""cube-S": {}"#, r#""cube-S": 3"#));
    assert!(err("608.ink").message.contains("a member's record is an object"), "a broken record says so");
    write("families.json", index);
    write("608.json", "{\"size\": 7}");
    assert!(err("608.ink").message.contains("remove the file or the member"), "a file of a member's name is an error");
    write("reads.ink", "(def l-size (get (read-json \"608.json\") \"size\"))\n");
    assert!(err("reads.ink").message.contains("remove the file or the member"), "read-json of a member's record too");
}

#[test]
fn a_moving_seam_jumps_only_where_its_copies_differ() {
    let cut = [I::new(-10.05, -9.95), I::new(-0.05, 0.05), I::new(-0.05, 0.05)];
    let edge = [I::new(9.61, 9.71), I::new(2.54, 2.64), I::new(-0.05, 0.05)];
    let cell = [I::new(4.9, 5.1), I::new(-0.1, 0.1), I::new(-0.1, 0.1)];
    let polar = |tile: &str| format!("(rotate-z (repeat-polar {tile} 12) (* 90 (/ t 1s)))");
    let folded = |tile: &str, a: &str| format!("(rotate-z (warp {tile} (* (len2 x y) (cos {a})) (* (len2 x y) (sin {a})) z) (* 90 (/ t 1s)))");
    let radians = "(- (mod (+ (atan2 y x) (/ pi 12)) (/ pi 6)) (/ pi 12))";
    let gear = "(rotate-z (extrude-z (involute-gear-2d 15 1.5 20 0) -5 5) (* 90 (/ t 1s)))";
    let near = |x: f64, y: f64| [I::new(x - 0.05, x + 0.05), I::new(y - 0.05, y + 0.05), I::new(-0.05, 0.05)];
    let cases: Vec<(String, [I; 3], Option<f64>)> = vec![
        ("(move (repeat-x (box 4 4 4) 10) (* 10 (/ t 1s)) 0 0)".into(), cell, None),
        ("(move (repeat-x (sphere 2) 10) (* 10 (sin (* 3 (/ t 1s)))) 0 0)".into(), cell, None),
        ("(move (repeat-x (cylinder-z 2 4) 10) (* 50 (/ t 1s) (/ t 1s)) 0 0)".into(), cell, None),
        ("(rotate-z (move (repeat-x (box 4 4 4) 10) (* 10 (/ t 1s)) 0 0) 30)".into(), [I::new(4.2, 4.4), I::new(2.4, 2.6), I::new(-0.1, 0.1)], None),
        ("(move (repeat-x (repeat-y (sphere 2) 8) 10) (* 10 (/ t 1s)) (* 3 (/ t 1s)) 0)".into(), [I::new(4.9, 5.1), I::new(3.9, 4.1), I::new(-0.1, 0.1)], None),
        (polar("(move (box 4 2 2) 10 0 0)"), cut, None),
        (polar("(move (box 4 2 2) 10 0 0)"), edge, None),
        (polar("(move (rotate-y (box 4 2 2) 30) 10 0 0)"), edge, None),
        (polar("y"), cut, None),
        (polar("(move (rotate-z (box 4 2 2) 10) 10 0 0)"), cut, None),
        (folded("(move (box 4 2 2) 10 0 0)", radians), cut, None),
        (gear.into(), near(-12.0, 0.0), None),
        (gear.into(), near(12.0 * (PI / 15.0).cos(), 12.0 * (PI / 15.0).sin()), None),
        (gear.into(), near(12.7, 0.0), None),
        ("(move (repeat-x (move (box 4 4 4) 1 0 0) 10) (* 10 (/ t 1s)) 0 0)".into(), cell, Some(1.0)),
        ("(move (repeat-x (- x 1) 10) (* 10 (/ t 1s)) 0 0)".into(), cell, Some(5.0)),
        ("(move (+ (abs (- (mod x 10) 5)) (mod x 5)) (* 10 (/ t 1s)) 0 0)".into(), cell, Some(3.0)),
        (polar("(move (box 4 2 2) 10 0.5 0)"), edge, Some(0.5)),
        (polar("(move (rotate-z (box 4 2 2) 10) 10 0 0)"), edge, Some(0.05)),
        (polar("y"), edge, Some(1.0)),
        (polar("(move (rotate-x (box 4 2 2) 30) 10 0 0)"), [edge[0], edge[1], I::new(0.95, 1.05)], Some(0.05)),
        (folded("y", "(deg->rad (- (mod (+ (rad->deg (atan2 y x)) 179.95) 359.9) 179.95))"), cut, Some(0.01)),
        (folded("y", radians), cut, Some(0.0)),
    ];
    let span = (0.0, 0.02);
    let mut rng = Lcg(57);
    for (src, b, real) in cases {
        let (_d, tape) = tape_of(&src);
        let ctx = Ctx { t_span: Some(span), ..Ctx::new(span_mid(span), vec![]) };
        let inputs = Inputs { t: true, params: Vec::new() };
        let (_, sides, jump) = eval_interval_rates_jump(&tape, &ctx, b, &inputs);
        let (_, rates) = eval_interval_rates(&tape, &ctx, b, &inputs);
        let rate = ink::interval::mag(rates[0]);
        let side = ink::interval::mag(sides[0]);
        assert!(sides[0].lo.is_finite() || real.is_some(), "{src}: the sides' rates {sides:?}");
        match real {
            None => assert!(jump == 0.0 && rate.is_finite(), "{src}: its copies meet, but jump {jump:e}, rates {rates:?}"),
            Some(_) => assert!(!rate.is_finite(), "{src}: its copies differ, but rates {rates:?} (jump {jump:e})"),
        }
        let mut most = 0.0f64;
        for _ in 0..4000 {
            let p = b.map(|x| rng.range(x.lo, x.hi));
            let t1 = rng.range(span.0, span.1);
            let t2 = if rng.next() < 0.5 { rng.range(span.0, span.1) } else { (t1 + rng.range(0.0, 1e-4)).min(span.1) };
            let (f1, f2) = (eval_point(&tape, &Ctx::new(t1, vec![]), p), eval_point(&tape, &Ctx::new(t2, vec![]), p));
            let dt = (t2 - t1).abs();
            if rate.is_finite() {
                assert!((f2 - f1).abs() <= rate * dt * (1.0 + 1e-9) + 1e-12, "{src}: f({p:?}) moved {} from t {t1} to {t2}, its rate {rate} allows {}", (f2 - f1).abs(), rate * dt);
            }
            if side.is_finite() {
                most = most.max((f2 - f1).abs() - side * dt);
            }
        }
        if let Some(least) = real.filter(|&x| x > 0.0 && side.is_finite()) {
            assert!(most >= least, "{src}: no pair of moments jumps by {least} (most {most}), yet its rate is unbounded");
        }
    }
}

#[test]
fn a_floor_seam_at_two_to_the_53_does_not_hang() {
    let b = [I::new(0.25, 0.75), I::new(-0.1, 0.1), I::new(-0.1, 0.1)];
    let (_, static_tape) = tape_of("(abs (- (- (+ x 9007199254740991) (floor (+ x 9007199254740991))) 0.5))");
    let g = eval_interval_grad(&static_tape, &Ctx::new(0.0, vec![]), b);
    assert!(g.v.contains(0.0) && g.v.contains(0.25));

    let (_, moving_tape) = tape_of("(move (abs (- (- (+ x 9007199254740991) (floor (+ x 9007199254740991))) 0.5)) (* 1 (/ t 1s)) 0 0)");
    let span = (0.0, 0.25);
    let ctx = Ctx { t_span: Some(span), ..Ctx::new(span_mid(span), vec![]) };
    let inputs = Inputs { t: true, params: Vec::new() };
    let (v, _, _) = eval_interval_rates_jump(&moving_tape, &ctx, b, &inputs);
    assert!(v.contains(0.0) && v.contains(0.25));
}
