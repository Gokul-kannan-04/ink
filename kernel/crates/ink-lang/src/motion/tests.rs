use super::*;

fn view(src: &str, span: (f64, f64)) -> ModelView {
    static CORE: crate::Registry = crate::Registry::new(&[]);
    let doc = crate::Doc::load_str_in(&CORE, src, "t", std::path::Path::new("."), &[]).unwrap();
    let (ctx, _) = doc.ctx_at(&[], span.0).unwrap();
    ModelView::new(doc, ctx)
}

fn field(v: &ModelView, name: &str) -> u32 {
    let crate::Value::Field(f, _) = v.doc.def(name).unwrap().clone() else { panic!("{name} is no field") };
    f
}

fn tooth(src: &str) -> Option<f64> {
    let mut v = view(src, (0.0, 1.0));
    let (a, b) = (field(&v, "sa"), field(&v, "sb"));
    let k = v.t_param();
    let d = drive(&mut v, &[a, b], (0.0, 1.0), k)?;
    Some(10.0 * (d.window.1 - d.window.0) / d.travel)
}

#[test]
fn a_drive_repeats_by_the_teeth_it_turns() {
    let head = "(import \"std\")\n(t-span 0 1s)\n(def drive (* 3600 (square (/ t 1s))))\n\
                (fn gear (n) (extrude-z (involute-gear-2d n 1 20 0.05) 0 5))\n\
                (body g12 (shape (gear 12)))\n(body g15 (shape (gear 15)))\n(body g45 (shape (gear 45)))\n(body post (shape (box 2 2 5)))\n";
    let near = |got: Option<f64>, want: f64| matches!(got, Some(w) if (w - want).abs() < 1e-9 * want);
    let post = format!("{head}(assembly root (instance g g12 (at) (turn z drive)) (instance p post (at (move 9 0 2.5))))\n(def sa (shape-of root/g))\n(def sb (shape-of root/p))");
    assert!(near(tooth(&post), 1.0 / 12.0), "{:?}", tooth(&post));
    let pair = format!(
        "{head}(assembly root (instance p g15 (at) (turn z drive)) (instance w g45 (at (move (mesh-distance 15 45 1) 0 0)) (turn z (mesh-turn 15 45 0 drive))))\n\
         (def sa (shape-of root/p))\n(def sb (shape-of root/w))"
    );
    assert!(near(tooth(&pair), 1.0 / 15.0), "{:?}", tooth(&pair));
    let authored = pair.replace("(mesh-turn 15 45 0 drive)", "(* (/ -1 3) drive)");
    assert!(near(tooth(&authored), 1.0 / 15.0), "{:?}", tooth(&authored));
    let arm = format!(
        "{head}(assembly geared (instance g g12) (instance a post (at (move 0 8 2.5))))\n\
         (assembly root (instance g geared (at) (turn z drive)) (instance p post (at (move 9 0 2.5))))\n\
         (def sa (shape-of root/g))\n(def sb (shape-of root/p))"
    );
    assert!(near(tooth(&arm), 1.0), "{:?}", tooth(&arm));
    let tilted = format!(
        "{head}(assembly root (instance g g12 (at (rot-x 10)) (turn z drive)) (instance p post (at (move 9 0 2.5))))\n(def sa (shape-of root/g))\n(def sb (shape-of root/p))"
    );
    assert!(near(tooth(&tilted), 1.0 / 12.0), "{:?}", tooth(&tilted));
    let off = format!("{head}(assembly root (instance g g12 (at) (turn x drive)) (instance p post (at (move 9 0 2.5))))\n(def sa (shape-of root/g))\n(def sb (shape-of root/p))");
    assert!(near(tooth(&off), 1.0), "{:?}", tooth(&off));
    let mut v = view("(t-span 0 1s)\n(def a (* 3600000000 (square (/ t 1s))))\n(def f (+ (sin (deg->rad a)) (cos (deg->rad a))))", (0.0, 1.0));
    let (f, k) = (field(&v, "f"), v.t_param());
    let d = drive(&mut v, &[f], (0.0, 1.0), k).expect("a drive");
    assert!((1e7 * (d.window.1 - d.window.0) / d.travel - 1.0).abs() < 1e-9, "{:?}", d.window);
    let mut v = view(
        "(t-span 0 1s)\n(def a (* 3600000000 (square (/ t 1s))))\n(def b (* 1000000000 (+ (sin a) (cos (deg->rad a)))))\n\
         (def f (sin (deg->rad b)))",
        (0.0, 1.0),
    );
    let (f, k) = (field(&v, "f"), v.t_param());
    let d = drive(&mut v, &[f], (0.0, 1.0), k).expect("a drive");
    assert!(d.window.1 - d.window.0 < 1e-6 * d.travel, "{:?}", d.window);
}

#[test]
fn a_drive_is_found_in_a_few_readings() {
    let n = 4096;
    let src: String = std::iter::once("(t-span 0 1s)\n(def a0 (/ t 1s))\n".to_string()).chain((1..=n).map(|i| format!("(def a{i} (+ a{} 1))\n", i - 1))).collect();
    let mut v = view(&src, (0.0, 1.0));
    let (f, k) = (field(&v, &format!("a{n}")), v.t_param());
    let tries = tries(&v, &[f], k).expect("t is read");
    assert!(tries.len() <= 2, "{} readings", tries.len());
    assert!(drive(&mut v, &[f], (0.0, 1.0), k).is_none());
}

#[test]
fn a_drive_repeats_at_the_authored_gear_ratios() {
    let span = (0.0, 1.0);
    let mut v = view(
        "(t-span 0 1s)\n(def d (* 36000 (square (/ t 1s))))\n\
         (def a (sin (deg->rad (* (/ 1 3) d))))\n(def b (cos (deg->rad (* (/ 1 6) d))))\n(def f (+ a b))",
        span,
    );
    let f = field(&v, "f");
    let k = v.t_param();
    let d = drive(&mut v, &[f], span, k).expect("a common period for the two ratios");
    assert!((2160.0..=2160.0 + 1e-10).contains(&(d.window.1 - d.window.0)), "{:?}", d.window);

    let opts = ClaimOptions { in_pieces: true, ..ClaimOptions::default() };
    let Ranged::Decided(c) = ranged_whole(&mut v, &Claim::Value(f, Cmp::Ge, 0.5), None, span, opts, None).unwrap() else { panic!("no scalar counterexample recovered") };
    let Evidence::ValueSpan(p) = c.evidence else { panic!("{c:?}") };
    assert!(c.status == Status::Fails && p.witness_bounds.is_some_and(|b| b.hi < 0.5), "{p:?}");
    assert!(p.witness.is_some_and(|(at, _)| (0.0..=1.0).contains(&at.t) && at.params.contains(&(k, at.t))));
}

#[test]
fn a_periodic_drive_witness_is_confirmed_at_a_moment() {
    let scene = |drive| {
        format!(
            "(import \"std\")\n(t-span 0 1s)\n(def d {drive})\n\
             (body mover (shape (move (sphere 1) 10 0 0)))\n\
             (body post (shape (sphere 1)))\n\
             (assembly root (instance a mover (at) (turn z d)) (instance b post (at (move 0 10 0))))\n\
             (def sa (shape-of root/a))\n(def sb (shape-of root/b))"
        )
    };
    let span = (0.0, 1.0);
    let opts = ClaimOptions { in_pieces: true, ..ClaimOptions::default() };
    let mut v = view(&scene("(* 36000 (square (/ t 1s)))"), span);
    let (a, b) = (field(&v, "sa"), field(&v, "sb"));
    let claim = Claim::Disjoint(a, b);
    let Ranged::Decided(c) = ranged_whole(&mut v, &claim, None, span, opts, None).unwrap() else { panic!("the drive must recover the overlap") };
    assert!(c.status == Status::Fails && c.accuracy.is_some(), "{c:?}");
    let k = v.t_param();
    let t = witness_t(&c.evidence, k).expect("real witness moment");
    assert!((0.04..0.06).contains(&t), "{t}");

    let mut v = view(&scene("(* 92160 (square (/ t 1s)))"), span);
    let claim = Claim::Disjoint(field(&v, "sa"), field(&v, "sb"));
    let opts_beside = ClaimOptions { beside: true, ..ClaimOptions::default() };
    let sampled = over_span(&mut v, claim, None, span, opts_beside, None).unwrap().wait(&mut v).unwrap();
    assert_ne!(sampled.status, Status::Fails);
    let upgrade = v.upgrades.pop().expect("deferred search beside other claims");
    let Later::Wait(search, then) = (upgrade.start)(&mut v).unwrap() else { panic!("expected a drive search") };
    let c = then(&mut v, search.run()).unwrap().expect("confirmed collision");
    assert!(c.status == Status::Fails && c.accuracy.is_some(), "{c:?}");
    let t = witness_t(&c.evidence, v.t_param()).expect("real witness moment");
    assert!((0.025..0.04).contains(&t), "{t}");

    let mut v = view(&scene("(select (- (/ t 1s) 0.5) 0 3600)"), span);
    let claim = Claim::Disjoint(field(&v, "sa"), field(&v, "sb"));
    let roots = v.doc.claim_roots(&claim);
    let k = v.t_param();
    let d = drive(&mut v, &roots, span, k).expect("one period of the drive");
    assert_ne!(d.node, v.doc.g.var(Var::T));
    assert!(!matches!(ranged_whole(&mut v, &claim, None, span, opts, None).unwrap(), Ranged::Decided(c) if c.status == Status::Fails));
    let claim = Claim::Overlaps(field(&v, "sa"), field(&v, "sb"));
    for opts in [opts, ClaimOptions::default()] {
        assert!(!matches!(ranged_whole(&mut v, &claim, None, span, opts, None).unwrap(), Ranged::Decided(c) if c.status == Status::Holds));
    }
}

#[test]
fn a_drive_overlap_reports_a_world_moment() {
    let span = (0.2, 1.0);
    let mut v = view(
        "(import \"std\")\n(t-span 0.2s 1s)\n(def d (* 36000 (square (/ t 1s))))\n\
         (def a (move (sphere 2) (sin (deg->rad d)) 0 0))\n(def b (sphere 1))",
        span,
    );
    let claim = Claim::Overlaps(field(&v, "a"), field(&v, "b"));
    let k = v.t_param();
    let d = drive(&mut v, &claim.fields(), span, k).expect("a drive window");
    assert!(d.window.0 > span.1, "{:?}", d.window);
    let opts = ClaimOptions { in_pieces: true, ..ClaimOptions::default() };
    let Ranged::Decided(c) = ranged_whole(&mut v, &claim, None, span, opts, None).unwrap() else { panic!("the drive must confirm the overlap") };
    assert_eq!(c.status, Status::Holds, "{c:?}");
    let t = witness_t(&c.evidence, k).expect("real witness moment");
    assert!((span.0..=span.1).contains(&t), "{t}");
}

#[test]
fn a_point_claim_falls_back_to_time_from_a_drive_witness() {
    let span = (0.0, 1.0);
    let mut v = view(
        "(import \"std\")\n(t-span 0 1s)\n(def d (* 36000 (square (/ t 1s))))\n\
         (body mover (shape (move (sphere 1) 10 0 0)))\n\
         (assembly root (instance a mover (at) (turn z d)))\n\
         (def pt (probe 0 10 0))\n(require inside (overlaps (shape-of root/a) pt))",
        span,
    );
    let claim = v.doc.asserts[0].claim.clone();
    assert!(matches!(claim, Claim::Point { inside: true, .. }));
    let k = v.t_param();
    let d = drive(&mut v, &claim.fields(), span, k).expect("a drive window");
    assert_ne!(d.node, v.doc.g.var(Var::T));
    let Ranged::Decided(c) = ranged_whole(&mut v, &claim, None, span, ClaimOptions::default(), None).unwrap() else { panic!("the time search must find the point outside") };
    assert_eq!(c.status, Status::Fails, "{c:?}");
    let Evidence::ValueSpan(p) = c.evidence else { panic!("{c:?}") };
    assert!(p.witness_bounds.is_some_and(|b| b.lo > 0.0), "{p:?}");
    assert!(p.witness.is_some_and(|(at, _)| (span.0..=span.1).contains(&at.t)));
}

fn witnesses(v: &mut ModelView, claim: Claim, span: (f64, f64), y: V3) -> (Option<Evidence>, Option<Evidence>) {
    use ink_kernel::query::Verdict;
    use ink_kernel::ranged::Proof;
    let (_, world, _) = moving_frame(v, &claim, span, None).expect("a moving frame");
    let k = v.t_param();
    let accuracy = claims::claim_accuracy(v, &claim, None);
    let fr = Frame::new(v, &claim, world, k, span, accuracy, 0.0).expect("a frame for the pair");
    let proof = Proof { verdict: Verdict::Disproven { witness: y, t: 0.0, value: -0.1, params: vec![] }, res: 0.05, tol: 0.05, exact: false, loose: Vec::new(), deepest: None };
    let pair = Evidence::ClearanceSearch { verdict: Verdict::Disproven { witness: y, t: 0.0, value: 0.0, params: vec![] }, pair: Some((y, y)), res: 0.05 };
    (fr.confirmed(v, Evidence::Empty(proof)), fr.confirmed(v, pair))
}

#[test]
fn a_charged_frame_does_not_confirm_a_positive_gap_as_zero_clearance_failure() {
    use ink_kernel::query::Verdict;
    let span = (0.0, 1.0);
    let mut v = view(
        "(import \"std\")\n(t-span 0 1s)\n(def a (sphere 1))\n\
         (def b (move (sphere 1) (+ 2.001 (* 0.005 (/ t 1s))) 0 0))",
        span,
    );
    let (a, b) = (field(&v, "a"), field(&v, "b"));
    let k = v.t_param();
    let world = [Var::X, Var::Y, Var::Z].map(|axis| v.doc.g.var(axis));
    let p = [0.9999, 0.0, 0.0];
    let q = [1.0011, 0.0, 0.0];
    let evidence = Evidence::ClearanceSearch {
        verdict: Verdict::Disproven { witness: p, t: 0.0, value: ink_kernel::query::distance_up(p, q), params: vec![(k, 0.0)] },
        pair: Some((p, q)),
        res: 0.001,
    };
    let frame = Frame::new(&mut v, &Claim::Clearance(a, b, 0.0), world, k, span, 0.01, 0.005).unwrap();
    assert!(frame.confirmed(&v, evidence.clone()).is_none());
    let frame = Frame::new(&mut v, &Claim::Clearance(a, b, 0.01), world, k, span, 0.01, 0.005).unwrap();
    assert!(frame.confirmed(&v, evidence).is_some());
}

#[test]
fn a_frame_witness_is_reported_only_where_the_world_shows_it() {
    let far = "(import \"std\")\n(t-span 0 1s)\n(body a (shape (move (sphere 0.25) 1 0 0)))\n(body b (shape (move (sphere 0.25) 1.1 0 0)))\n\
               (assembly root (instance a a (at (move (+ 1e16 (* 0.001 (/ t 1s))) 0 0))) (instance b b (at (move (+ 1e16 (* 0.001 (/ t 1s))) 0 0))))\n\
               (def sa (shape-of root/a))\n(def sb (shape-of root/b))";
    let mut v = view(far, (0.0, 1.0));
    let (a, b) = (field(&v, "sa"), field(&v, "sb"));
    let (e, p) = witnesses(&mut v, Claim::Disjoint(a, b), (0.0, 1.0), [1.05, 0.0, 0.0]);
    assert!(e.is_none() && p.is_none(), "{e:?} {p:?}");
    let (_, p) = witnesses(&mut v, Claim::Clearance(a, b, 0.5), (0.0, 1.0), [1.05, 0.0, 0.0]);
    assert!(p.is_none(), "{p:?}");

    let turned = "(import \"std\")\n(t-span 0.25s 1s)\n(body a (shape (move (sphere 1) 10 0 0)))\n(body b (shape (move (sphere 1) 10.5 0 0)))\n\
                  (assembly root (instance a a (at (rot-z (* 360 (/ t 1s))))) (instance b b (at (rot-z (* 360 (/ t 1s))))))\n\
                  (def sa (shape-of root/a))\n(def sb (shape-of root/b))";
    let mut v = view(turned, (0.25, 1.0));
    let (a, b) = (field(&v, "sa"), field(&v, "sb"));
    let k = v.t_param();
    let (e, p) = witnesses(&mut v, Claim::Disjoint(a, b), (0.25, 1.0), [10.25, 0.0, 0.0]);
    let Some(Evidence::Empty(ink_kernel::ranged::Proof { verdict: ink_kernel::query::Verdict::Disproven { witness, t, params, .. }, .. })) = e else { panic!("{e:?}") };
    assert!(t == 0.25 && params.contains(&(k, 0.25)) && witness[0].abs() < 1e-9 && (witness[1] - 10.25).abs() < 1e-9, "{witness:?} at {t}, {params:?}");
    let Some(Evidence::ClearanceSearch { pair: Some((p, q)), verdict: ink_kernel::query::Verdict::Disproven { t, .. }, .. }) = p else { panic!("{p:?}") };
    assert!(t == 0.25 && p == q && (p[1] - 10.25).abs() < 1e-9, "{p:?} {q:?} at {t}");
}

#[test]
fn a_sampled_failure_is_a_guarantee_only_once_its_own_claim_fails_at_the_moment() {
    let mut v = view("(def far (- (+ 1e16 (/ t 1s)) 1e16))\n(def near t)", (0.01, 0.02));
    v.set_moment(0.015625).unwrap();
    let sampled = |x: f64| Check { accuracy: Some(1e-6), ..checked(Status::Fails, Evidence::Value(x)) };
    let opts = ClaimOptions::default();
    let (far, near) = (field(&v, "far"), field(&v, "near"));
    let c = certified(&mut v, &Claim::Value(far, Cmp::Gt, 0.001), None, sampled(0.0), opts);
    assert!(c.status == Status::Fails && c.accuracy.is_none(), "{c:?}");
    let c = certified(&mut v, &Claim::Value(near, Cmp::Gt, 0.02), None, sampled(0.015625), opts);
    assert!(c.accuracy == Some(1e-6), "{c:?}");
}

#[test]
fn a_loop_closed_joint_is_searched_about_its_pivot() {
    let src = std::fs::read_to_string(concat!(env!("CARGO_MANIFEST_DIR"), "/../../tests/motion/loop-closed-pin.ink")).unwrap();
    let src = format!(
        "{src}\n(def pin (max (shape-of root/rocker rocker-pin) (slab-z 11 15)))\n(def in-eye (shape-of root/coupler eye))\n(def in-far (shape-of root/long far-eye))\n\
         (def coupler-w (shape-of root/coupler))\n(def rocker-w (shape-of root/rocker))\n(def with-wall (min (shape-of root/coupler eye) (move (box 1 1 1) 100 0 0)))"
    );
    let mut v = view(&src, (0.0, 1.0));
    let [pin, in_eye, in_far, coupler, rocker, with_wall] = ["pin", "in-eye", "in-far", "coupler-w", "rocker-w", "with-wall"].map(|n| field(&v, n));
    let charge = |v: &mut ModelView, c: Claim| moving_frame(v, &c, (0.0, 1.0), Some(0.05)).expect("a moving frame").2;
    let seated = charge(&mut v, Claim::Subset(pin, in_eye));
    assert!(seated > 0.0 && seated < 1e-3, "{seated}");
    let clear = charge(&mut v, Claim::Clearance(coupler, rocker, 0.05));
    assert!(clear > 0.0 && clear < 2e-3, "{clear}");
    let far = charge(&mut v, Claim::Subset(pin, in_far));
    assert!(far > 0.0 && far < 1e-3, "{far}");
    assert_eq!(charge(&mut v, Claim::Disjoint(pin, with_wall)), 0.0);
    assert_eq!(charge(&mut v, Claim::Subset(pin, in_eye)), seated);
}

#[test]
fn a_charged_hold_is_never_outright() {
    let src = "(import \"std\")\n(t-span 0 1s)\n(body a (shape (cylinder-z 1 2)))\n(body b (shape (cylinder-z 1 2)))\n\
               (def shift (- 2.01 (* 0.02 (cos (deg->rad (* 360 (/ t 1s)))))))\n\
               (assembly root (instance a a (at (rot-z (* 360 (/ t 1s))))) (instance b b (at (rot-z (* 720 (/ t 1s))) (move shift 0 0) (rot-z (* 360 (/ t 1s))))))\n\
               (require apart (disjoint (shape-of root/a) (shape-of root/b)))";
    let gears = "(import \"std\")\n(t-span 0 1s)\n(def drive (* 3600 (square (/ t 1s))))\n(fn gear (n) (extrude-z (involute-gear-2d n 1 20 0.05) 0 5))\n\
                 (body g15 (shape (gear 15)))\n(body g45 (shape (gear 45)))\n\
                 (assembly root (instance p g15 (at) (turn z drive)) (instance w g45 (at (move (+ 2 (mesh-distance 15 45 1)) 0 0)) (turn z (mesh-turn 15 45 0 drive))))\n\
                 (require apart (disjoint (shape-of root/p) (shape-of root/w)))";
    let held = |src: &str| {
        let mut v = view(src, (0.0, 1.0));
        v.set_motion(v.doc.t_span).unwrap();
        let r = claims::run_asserts(&mut v, None, false, ClaimOptions::default()).unwrap();
        r.asserts[0].check.clone()
    };
    for src in [src, gears] {
        let c = held(src);
        assert!(c.holds_guaranteed() && matches!(c.held, Some(claims::Held::ToAccuracy { .. })), "{c:?}");
    }
    let mut v = view(src, (0.0, 1.0));
    v.set_motion(v.doc.t_span).unwrap();
    let (items, target) = (v.doc.items("root").unwrap(), v.doc.target("root"));
    let plan = crate::interfere::plan(&mut v, items, target.as_ref(), None, None).unwrap();
    let pairs = plan.run(&mut v, None, &|_| None).unwrap();
    let crate::interfere::Answer::Moving { check } = &pairs[0].answer else { panic!("a moving pair") };
    assert!(check.holds_guaranteed() && matches!(check.held, Some(claims::Held::ToAccuracy { .. })), "{check:?}");
}

#[test]
fn an_estimates_guard_on_t_is_shown_at_each_moment_over_the_ranges() {
    let src = "(t-span 0 1s)\n(param q 1 (tol -.1 .1))\n(param w 5 (tol -.1 .1))
               (def time-only (estimate-when 2 (> (+ .5 (/ t 1s)) 0) \"positive\"))
               (def both (estimate-when 2 (> (+ q (/ t 1s)) .905) \"above 0.905\"))";
    let mut v = view(src, (0.0, 1.0));
    let (q, w) = (v.doc.param_index("q").unwrap(), v.doc.param_index("w").unwrap());
    v.set_param_spans(&[(q, (0.9, 1.1)), (w, (4.9, 5.1))]).unwrap();
    let (a, b) = (field(&v, "time-only"), field(&v, "both"));
    v.want(&[a]).unwrap();
    let refused = v.want(&[b]).expect_err("q = 0.9 at t = 0");
    assert!(refused.message.contains("above 0.905"), "{refused:?}");
    for (t, holds) in [(0.25, true), (1.0, true), (0.004, false), (0.006, true), (0.0, false)] {
        v.set_moment(t).unwrap();
        assert!(v.refusal(&[a]).is_none(), "{t}");
        match v.refusal(&[b]) {
            None => assert!(holds, "{t}: q + t > 0.905 fails at q = 0.9"),
            Some(e) => assert!(!holds && e.message.contains("above 0.905"), "{t}: {e:?}"),
        }
    }
}

#[test]
fn a_guard_says_the_same_at_a_moment_however_it_is_reached() {
    let src = "(t-span 0 1s)\n(param w 5 (tol -.1 .1))
               (def e (estimate-when 2 (> (- (+ 1e16 (* 2 (/ t 1s))) 1e16) 1.75) \"rounding\"))";
    let mut v = view(src, (0.75, 1.0));
    let w = v.doc.param_index("w").unwrap();
    v.set_param_spans(&[(w, (4.9, 5.1))]).unwrap();
    let e = field(&v, "e");
    let first = v.want(&[e]).is_ok();
    v.set_moment(1.0).unwrap();
    v.set_moment(0.75).unwrap();
    let stepped = v.refusal(&[e]).is_none();
    let again = v.want(&[e]).is_ok();
    assert!(first == stepped && stepped == again, "want {first}, set_moment {stepped}, want again {again}");
}

#[test]
fn a_wanted_guard_on_t_takes_a_scope_over_its_range_and_a_motion() {
    let src = "(t-span 0 1s)\n(param q 1 (tol -.1 .1))
               (def holds (estimate-when 2 (> (+ q (/ t 1s)) 0) \"positive\"))
               (def corner (estimate-when 2 (> (+ q (/ t 1s)) .905) \"above 0.905\"))";
    let mut v = view(src, (0.0, 1.0));
    let q = v.doc.param_index("q").unwrap();
    let (a, b) = (field(&v, "holds"), field(&v, "corner"));
    v.want(&[a, b]).unwrap();
    let scope = crate::view::ClaimScope { motion: Some((0.0, 1.0)), by_file: false, spans: vec![(q, (0.9, 1.1))] };
    v.set_claim_scope(&scope).unwrap();
    assert!(v.refusal(&[a]).is_none());
    assert!(v.refusal(&[b]).is_some_and(|e| e.message.contains("above 0.905")), "q = 0.9 at t = 0");
    v.want(&[a]).unwrap();
    assert!(v.want(&[b]).is_err_and(|e| e.message.contains("above 0.905")));
    v.set_moment(0.5).unwrap();
    assert!(v.refusal(&[a]).is_none() && v.refusal(&[b]).is_none());
}

#[test]
fn moving_items_are_boxed_alike_side_by_side_and_alone() {
    let src = "(import \"std\")\n(t-span 0 1s)\n(def drive (* 90 (/ t 1s)))\n\
               (body wheel (shape (move (box 4 1 1) 2 0 0)))\n(body post (shape (box 1 1 1)))\n\
               (body belt (shape (box (+ 2 (* 20 (/ t 1s))) 2 2)))\n\
               (assembly root (instance a wheel (at) (turn z drive)) (instance b wheel (at (move 0 0 5)) (turn z drive))\n\
               (instance c wheel (at (rot 0.57735 0.57735 0.57735 120) (move 0 0 10)) (turn z (/ drive 9))) (instance d belt (at (move 0 20 0)))\n\
               (instance e wheel (at (rot 1 (/ t 1s) 0 30) (move 0 0 -10))) (instance p post (at (move 9 9 9))))";
    let planned = || {
        let mut v = view(src, (0.0, 1.0));
        v.set_motion(Some((0.0, 1.0))).unwrap();
        let items = v.doc.items("root").unwrap();
        (v, items)
    };
    let shown = |b: &[ItemBox]| format!("{b:?}");
    let on = |threads: usize| {
        rayon::ThreadPoolBuilder::new().num_threads(threads).build().unwrap().install(|| {
            let (mut v, items) = planned();
            item_boxes(&mut v, &items)
        })
    };
    let (one, four) = (on(1), on(4));
    assert_eq!(shown(&one), shown(&four));
    let (mut v, items) = planned();
    let alone: Vec<ItemBox> = (0..items.len()).flat_map(|k| item_boxes(&mut v, &items[k..=k])).collect();
    assert_eq!(shown(&one), shown(&alone));
    let label = |k: usize| items[k].label.rsplit('/').next().unwrap().to_string();
    let by: std::collections::HashMap<String, &ItemBox> = (0..items.len()).map(|k| (label(k), &one[k])).collect();
    assert!(!by["a"].2.is_empty() && !by["b"].2.is_empty() && !by["c"].2.is_empty(), "{by:?}");
    assert!(by["e"].2.is_empty() && by["e"].0.is_some() && by["d"].0.is_some_and(|b| b.1[0] >= 11.0), "{by:?}");
    assert!(by["p"].2.is_empty() && by["p"].0.is_some(), "{by:?}");
}

#[test]
fn a_turn_about_a_tilted_axis_under_another_is_swept() {
    let src = "(import \"std\")\n(t-span 0 1s)\n(body roller (shape (move (box 6 2 2) 3 0 0)))\n\
               (assembly arm (instance r roller (at (rot 0.57735 0.57735 0.57735 120) (move 20 0 0)) (turn z (* 720 (/ t 1s)))))\n\
               (assembly root (instance a arm (at (rot 1 1 0 30) (move 0 0 5)) (turn z (* 90 (/ t 1s)))))";
    let mut v = view(src, (0.0, 1.0));
    v.set_motion(Some((0.0, 1.0))).unwrap();
    let items = v.doc.items("root").unwrap();
    let (_, at) = items[0].instance.clone().unwrap();
    assert!(Isometry::over(&v.doc.g, &at.r, &at.t, &Ctx { t_span: Some((0.0, 1.0)), ..v.ctx.clone() }).is_none());
    let (b, whole, pieces) = item_boxes(&mut v, &items).remove(0);
    assert!(whole && b.is_some() && !pieces.is_empty());
    let entries: Vec<Tape> = at.r.iter().flatten().chain(&at.t).map(|&n| Tape::new(&v.doc.g, n)).collect();
    let f = v.doc.placed_field(&items[0]);
    let field = Tape::new(&v.doc.g, f);
    for &((t0, t1), (lo, hi)) in &pieces {
        assert!((0..3).all(|k| hi[k] - lo[k] <= 12.0), "{lo:?} {hi:?}");
        for u in [0.0, 0.3, 0.5, 0.7, 1.0] {
            let c = Ctx { t: t0 + u * (t1 - t0), t_span: None, ..v.ctx.clone() };
            let e: Vec<f64> = entries.iter().map(|x| ink_core::eval::eval_point(x, &c, [0.0; 3])).collect();
            let moved = |q: V3| -> V3 { std::array::from_fn(|j| e[9 + j] + (0..3).map(|k| e[3 * j + k] * q[k]).sum::<f64>()) };
            for corner in 0..8 {
                let p = moved(std::array::from_fn(|k| if corner >> k & 1 == 1 { [6.0, 1.0, 1.0][k] } else { [0.0, -1.0, -1.0][k] }));
                assert!((0..3).all(|k| lo[k] <= p[k] && p[k] <= hi[k]), "t {}: {p:?} outside {lo:?} {hi:?}", c.t);
            }
            assert!(ink_core::eval::eval_point(&field, &c, moved([3.0, 0.0, 0.0])) < -0.9, "t {}", c.t);
        }
    }
}

#[test]
fn cad_roller_clear_and_far_are_proven_and_hits_fails() {
    let src = std::fs::read_to_string(concat!(env!("CARGO_MANIFEST_DIR"), "/../../tests/motion/cad-roller.ink")).unwrap();
    let mut v = view(
        &format!("{src}\n(def tube (shape-of root/s/l/tube))\n(def far-tube (shape-of root/f/l/tube))\n(def post-c (shape-of root/clear))\n(def post-f (shape-of root/far-clear))"),
        (0.0, 1.0),
    );
    let [tube, far_tube, post_c, post_f] = ["tube", "far-tube", "post-c", "post-f"].map(|n| field(&v, n));
    let (_, _, c_near) = moving_frame(&mut v, &Claim::Disjoint(tube, post_c), (0.0, 1.0), Some(0.1)).expect("clear frame");
    let (_, _, c_far) = moving_frame(&mut v, &Claim::Disjoint(far_tube, post_f), (0.0, 1.0), Some(0.1)).expect("far frame");
    assert!(c_near > 3e-4 && c_near < 1e-3, "clear charge {c_near}");
    assert!(c_far > 0.02 && c_far < 0.025, "far charge {c_far}");

    let mut v = view(&src, (0.0, 1.0));
    v.set_motion(v.doc.t_span).unwrap();
    let r = claims::run_asserts(&mut v, None, false, ClaimOptions::default()).unwrap();
    assert_eq!(r.asserts.len(), 3);
    let by: std::collections::HashMap<&str, &Check> = r.asserts.iter().map(|a| (a.name.as_str(), &a.check)).collect();
    for name in ["clear", "far"] {
        let c = by[name];
        assert!(c.holds_guaranteed(), "{name}: {c:?}");
        assert!(matches!(c.held, Some(claims::Held::ToAccuracy { .. })), "{name} must not hold outright: {c:?}");
        assert!(c.motion.as_ref().is_some_and(|m| m.ranged), "{name} should be proven with t ranged: {c:?}");
    }
    let hits = by["hits"];
    assert!(hits.status == Status::Fails && hits.accuracy.is_some(), "hits: {hits:?}");
}

#[test]
fn eccentric_or_tilted_collision_never_falsely_holds() {
    let ecc = r#"(import "std")
(t-span 0 1s)
(body roller (shape (cylinder-z 12 30)))
(body post (shape (cylinder-z 0.5 40)))
(assembly line (instance tube roller (at (move 0.15 0 0))))
(assembly root
  (instance l line (at) (turn z (* 3600deg/s t)))
  (instance p post (at (move 12.55 0 0))))
(require strict (disjoint (shape-of root/l/tube) (shape-of root/p)) (accuracy 0.05))
"#;
    let mut v = view(ecc, (0.0, 1.0));
    v.set_motion(v.doc.t_span).unwrap();
    let r = claims::run_asserts(&mut v, None, false, ClaimOptions::default()).unwrap();
    assert_ne!(r.asserts[0].check.status, Status::Holds, "{:?}", r.asserts[0].check);

    let ecc_deep = ecc.replace("12.55", "12.50");
    let mut v = view(&ecc_deep, (0.0, 1.0));
    v.set_motion(v.doc.t_span).unwrap();
    let r = claims::run_asserts(&mut v, None, false, ClaimOptions::default()).unwrap();
    assert_eq!(r.asserts[0].check.status, Status::Fails, "{:?}", r.asserts[0].check);

    let ecc_sub_tol = ecc.replace("0.15", "0.08").replace("12.55", "12.25").replace("(accuracy 0.05)", "(accuracy 0.10)");
    let mut v = view(&ecc_sub_tol, (0.0, 1.0));
    v.set_motion(v.doc.t_span).unwrap();
    let r = claims::run_asserts(&mut v, None, false, ClaimOptions::default()).unwrap();
    assert_eq!(r.asserts[0].check.status, Status::Fails, "{:?}", r.asserts[0].check);

    let tilted = r#"(import "std")
(t-span 0 1s)
(body roller (shape (cylinder-z 10 200)))
(body post (shape (move (cylinder-z 0.5 10) 0 10.55 95)))
(assembly line (instance tube roller (at (rot 1 0 0 0.15))))
(assembly root
  (instance l line (at) (turn z (* 3600deg/s t)))
  (instance p post))
(require hit (disjoint (shape-of root/l/tube) (shape-of root/p)) (accuracy 0.05))
"#;
    let mut v = view(tilted, (0.0, 1.0));
    v.set_motion(v.doc.t_span).unwrap();
    let r = claims::run_asserts(&mut v, None, false, ClaimOptions::default()).unwrap();
    assert_eq!(r.asserts[0].check.status, Status::Fails, "{:?}", r.asserts[0].check);
}

#[test]
fn non_orthogonal_matrix_is_rejected_or_soundly_charged() {
    let mut v = view("(import \"std\")\n(t-span 0 1s)\n(body b (shape (cylinder-z 10 20)))", (0.0, 1.0));
    let f = v.doc.body("b").unwrap().shape;
    let over = Ctx { t_span: Some((0.0, 1.0)), ..v.ctx.clone() };
    let t_var = v.doc.g.var(Var::T);
    let k = v.doc.g.constant(std::f64::consts::TAU);
    let a = v.doc.g.mul(k, t_var);
    let (c, s, z, o) = (v.doc.g.un(UnOp::Cos, a), v.doc.g.un(UnOp::Sin, a), v.doc.g.constant(0.0), v.doc.g.constant(1.0));
    let ns = v.doc.g.neg(s);
    let ideal = Xf { r: [[c, ns, z], [s, c, z], [z, z, o]], t: [z, z, z] };
    let mat_mul_const = |g: &mut ink_core::graph::Graph, r: [[u32; 3]; 3], m: [[f64; 3]; 3]| -> [[u32; 3]; 3] {
        std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                let mut acc = g.constant(0.0);
                for kk in 0..3 {
                    let mc = g.constant(m[kk][j]);
                    let p = g.bin_real(BinOp::Mul, r[i][kk], mc);
                    acc = g.bin_real(BinOp::Add, acc, p);
                }
                acc
            })
        })
    };
    let sheared = Xf { r: mat_mul_const(&mut v.doc.g, ideal.r, [[1.0, 0.05, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]), t: [z, z, z] };
    assert!(placement_error(&mut v, f, None, &sheared, &ideal, &over, 0.1).is_none());
    let scaled_big = Xf { r: mat_mul_const(&mut v.doc.g, ideal.r, [[2.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]), t: [z, z, z] };
    assert!(placement_error(&mut v, f, None, &scaled_big, &ideal, &over, 100.0).is_none());
    let reflected = Xf { r: mat_mul_const(&mut v.doc.g, ideal.r, [[-1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]), t: [z, z, z] };
    assert!(placement_error(&mut v, f, None, &reflected, &ideal, &over, 100.0).is_none());
    let eps_scale = 1.0002f64;
    let scaled_tiny = Xf { r: mat_mul_const(&mut v.doc.g, ideal.r, [[eps_scale, 0.0, 0.0], [0.0, eps_scale, 0.0], [0.0, 0.0, eps_scale]]), t: [z, z, z] };
    let delta = placement_error(&mut v, f, None, &scaled_tiny, &ideal, &over, 0.1).expect("tiny scale certified");
    let true_disp = (10.0f64 * 10.0 + 10.0 * 10.0 + 10.0 * 10.0).sqrt() * (1.0 - 1.0 / eps_scale);
    assert!(delta >= true_disp && delta < 0.05, "delta {delta} vs true {true_disp}");
}

#[test]
fn unbounded_body_never_gets_fabricated_charge() {
    let unbounded = r#"(import "std")
(t-span 0 1s)
(body inf-cyl (shape (- (len2 x y) 12)))
(body fin-cyl (shape (cylinder-z 12 30)))
(body post (shape (cylinder-z 0.5 40)))
(assembly line (instance tube inf-cyl (at (move 0.001 0 0) (rot 1 0 0 0.001))))
(assembly root
  (instance l line (at) (turn z (* 3600deg/s t)))
  (instance p post (at (move 20 0 0))))
(def sa (shape-of root/l/tube))
(def sb (shape-of root/p))
"#;
    let mut v = view(unbounded, (0.0, 1.0));
    let (a, b) = (field(&v, "sa"), field(&v, "sb"));
    let (map, _, c) = moving_frame(&mut v, &Claim::Disjoint(a, b), (0.0, 1.0), Some(0.1)).expect("exact full frame of spinning tube");
    assert_eq!(c, 0.0, "unbounded body must never get a fabricated placement charge");
    let mapped_b = v.doc.g.replace(b, &map);
    assert!(v.doc.g.depends_on(mapped_b, |x| x == Var::T), "unbounded cylinder must not snap to static in world frame");
    let over = Ctx { t_span: Some((0.0, 1.0)), ..v.ctx.clone() };
    let ideal = v.doc.identity();
    let offset = Xf { r: ideal.r, t: [v.doc.g.constant(0.001), v.doc.g.constant(0.0), v.doc.g.constant(0.0)] };
    let inf_f = v.doc.body("inf-cyl").unwrap().shape;
    let fin_f = v.doc.body("fin-cyl").unwrap().shape;
    assert!(placement_error(&mut v, inf_f, None, &offset, &ideal, &over, 0.1).is_none());
    let delta = placement_error(&mut v, fin_f, None, &offset, &ideal, &over, 0.1).expect("bounded cylinder certifies");
    assert!((0.001..0.01).contains(&delta), "delta {delta}");
}

#[test]
fn large_tilt_declines_and_cad_arm_and_arbitrary_phase_roller_hold() {
    let big_tilt = r#"(import "std")
(t-span 0 1s)
(body roller (shape (cylinder-z 12 30)))
(body post (shape (cylinder-z 0.5 40)))
(assembly line (instance tube roller (at (rot 1 0 0 2))))
(assembly root
  (instance l line (at) (turn z (* 3600deg/s t)))
  (instance p post (at (move 20 0 0))))
(def sa (shape-of root/l/tube))
(def sb (shape-of root/p))
"#;
    let mut v = view(big_tilt, (0.0, 1.0));
    let (a, b) = (field(&v, "sa"), field(&v, "sb"));
    let (map_tight, _, c_tight) = moving_frame(&mut v, &Claim::Disjoint(a, b), (0.0, 1.0), Some(0.1)).expect("exact full frame of tilted roller");
    assert_eq!(c_tight, 0.0, "large tilt must not snap when charge >= tol");
    let mapped_b = v.doc.g.replace(b, &map_tight);
    assert!(v.doc.g.depends_on(mapped_b, |x| x == Var::T), "declined tilt must leave post moving in roller frame");
    let (map_loose, _, c_loose) = moving_frame(&mut v, &Claim::Disjoint(a, b), (0.0, 1.0), Some(1.0)).expect("same tilt certifies when tol > error");
    assert!(c_loose > 0.5 && c_loose < 1.0, "charge {c_loose}");
    let mapped_a = v.doc.g.replace(a, &map_loose);
    let mapped_b = v.doc.g.replace(b, &map_loose);
    assert!(!v.doc.g.depends_on(mapped_a, |x| x == Var::T) && !v.doc.g.depends_on(mapped_b, |x| x == Var::T), "certified tilt must eliminate motion");

    let riding = r#"(import "std")
(t-span 0 1s)
(body a (shape (move (box 4 4 4) 100 0 0)))
(body b (shape (move (box 4 4 4) 100 4.02 0)))
(assembly arm (instance a a) (instance b b))
(assembly wrist (instance w arm (at (rot 0.57735 0.57735 0.577351 120) (move 50 0 0)) (turn z (* 36000deg/s t))))
(assembly root (instance s wrist (at) (turn z (* 60deg/s t))))
(def sa (shape-of root/s/w/a))
(def sb (shape-of root/s/w/b))
(require clear (disjoint (shape-of root/s/w/a) (shape-of root/s/w/b)) (accuracy 0.02))
"#;
    let mut v = view(riding, (0.0, 1.0));
    let (ra, rb) = (field(&v, "sa"), field(&v, "sb"));
    assert!(
        matches!(ranged_exact_only(&mut v, &Claim::Disjoint(ra, rb), (0.0, 1.0), ClaimOptions { accuracy: Some(0.02), ..Default::default() }).unwrap(), Ranged::Left(..)),
        "riding case must genuinely defeat exact/world ranged search before exercising charged near-rigid framing"
    );
    let mut v = view(riding, (0.0, 1.0));
    v.set_motion(v.doc.t_span).unwrap();
    let r = claims::run_asserts(&mut v, None, false, ClaimOptions::default()).unwrap();
    let c = &r.asserts[0].check;
    assert!(c.holds_guaranteed() && c.motion.as_ref().is_some_and(|m| m.ranged), "{c:?}");
    assert!(matches!(c.held, Some(claims::Held::ToAccuracy { .. })), "charged CAD arm must not hold outright: {c:?}");

    let arb_phase = r#"(import "std")
(t-span 0 1s)
(body roller (shape (place (subtract (cylinder-z 12 30) (cylinder-z 10 31)) (at (rot 0.57735 0.57735 0.57735 120)))))
(body post (shape (cylinder-z 0.5 40)))
(assembly line (instance tube roller (at (rot 0.684791 -0.249244 0.684791 152.009109))))
(assembly swing (instance l line (at (move 100 0 0)) (turn z (* 3600deg/s t))))
(assembly root
  (instance s swing (at) (turn z (* 60deg/s t)))
  (instance p post (at (move 97.860871 56.5 0))))
(require clear (disjoint (shape-of root/s/l/tube) (shape-of root/p)) (accuracy 0.1))
"#;
    let mut v = view(arb_phase, (0.0, 1.0));
    v.set_motion(v.doc.t_span).unwrap();
    let r = claims::run_asserts(&mut v, None, false, ClaimOptions::default()).unwrap();
    assert!(r.asserts[0].check.holds_guaranteed() && r.asserts[0].check.motion.as_ref().is_some_and(|m| m.ranged), "{:?}", r.asserts[0].check);
}

#[test]
fn cad_roller_tight_accuracy_collision_proves_fails() {
    let src = r#"(import "std")
(t-span 0 1s)
(body roller (shape (place (move (cylinder-z 12.0 30.0) -50.4 16.1 0) (at (rot 0.57735 0.57735 0.57735 120)))))
(body post (shape (cylinder-z 0.5 60)))
(assembly line (instance tube roller (at (move 0 50.44 -16.1) (rot 0.57735 0.57735 0.577351 240))))
(assembly swing (instance l line (at (move 100 0 0)) (turn z (* 3600.0deg/s t))))
(assembly root
  (instance s swing (at) (turn z (* 60.0deg/s t)))
  (instance p post (at (move 107.43097684642163 33.46102314673485 0))))
(def sa (shape-of root/s/l/tube))
(def sb (shape-of root/p))
(require c (disjoint (shape-of root/s/l/tube) (shape-of root/p)) (accuracy 0.001))
"#;
    let mut v = view(src, (0.0, 1.0));
    let (a, b) = (field(&v, "sa"), field(&v, "sb"));
    assert!(moving_frame(&mut v, &Claim::Disjoint(a, b), (0.0, 1.0), Some(0.001)).is_none(), "no synthetic frame beats world motion when eccentricity >= tol");

    let mut v = view(src, (0.0, 1.0));
    v.set_motion(v.doc.t_span).unwrap();
    let r = claims::run_asserts(&mut v, None, false, ClaimOptions::default()).unwrap();
    let c = &r.asserts[0].check;
    assert_eq!(c.status, Status::Fails, "{c:?}");
    assert!(c.accuracy.is_some() && c.motion.as_ref().is_some_and(|m| m.ranged), "expected proven ranged failure: {c:?}");
}

#[test]
fn cad_rotated_arm_riding_boxes_prove_outright_and_near_frame_has_tiny_charge() {
    let src = r#"(import "std")
(t-span 0 1s)
(body a (shape (box 4 4 4)))
(body b (shape (move (box 4 4 4) 4.01 0 0)))
(assembly arm (instance a a) (instance b b))
(assembly root (instance s arm (at (rot 0.57735 0.57735 0.5775 120) (move 50 0 0)) (turn z (* 60deg/s t))))
(def sa (shape-of root/s/a))
(def sb (shape-of root/s/b))
(require c01 (disjoint (shape-of root/s/a) (shape-of root/s/b)) (accuracy 0.1))
(require c001 (disjoint (shape-of root/s/a) (shape-of root/s/b)) (accuracy 0.01))
"#;
    let mut v = view(src, (0.0, 1.0));
    let (a, b) = (field(&v, "sa"), field(&v, "sb"));
    assert!(exact_moving_frame(&mut v, &Claim::Disjoint(a, b), (0.0, 1.0), Some(0.01)).is_none());
    for tol in [0.1, 0.01] {
        let r = ranged_exact_only(&mut v, &Claim::Disjoint(a, b), (0.0, 1.0), ClaimOptions { accuracy: Some(tol), ..Default::default() }).unwrap();
        let Ranged::Decided(c) = r else { panic!("exact/world ranged should settle at tol {tol}") };
        assert!(matches!(c.held, Some(claims::Held::Outright)), "tol {tol}: {c:?}");
    }
    let (_, _, charge) = moving_frame(&mut v, &Claim::Disjoint(a, b), (0.0, 1.0), Some(0.01)).expect("projected CAD arm frame");
    assert!(charge > 0.0 && charge < 1e-6, "expected tiny whole-span charge, got {charge}");

    let mut v = view(src, (0.0, 1.0));
    v.set_motion(v.doc.t_span).unwrap();
    let r = claims::run_asserts(&mut v, None, false, ClaimOptions::default()).unwrap();
    assert_eq!(r.asserts.len(), 2);
    for a in &r.asserts {
        let c = &a.check;
        assert!(c.holds_guaranteed() && c.motion.as_ref().is_some_and(|m| m.ranged), "{}: {c:?}", a.name);
        assert!(matches!(c.held, Some(claims::Held::Outright)), "{} must hold outright: {c:?}", a.name);
    }
}

#[test]
fn nested_cad_arm_proves_outright_and_never_overflows_2mib_stack() {
    let nested_w0 = r#"(import "std")
(t-span 0 1s)
(body a (shape (move (box 4 4 4) 20 0 0)))
(body b (shape (move (box 4 4 4) 27.0 0 0)))
(body p (shape (cylinder-z 1 80)))
(assembly inner (instance a a))
(assembly outer (instance i inner (at (rot 0.57735 0.57735 0.5775 120)) (turn z (* 720deg/s t))) (instance b b))
(assembly root (instance s outer (at (rot 0.57735 0.57735 0.5775 120) (move 50 0 0)) (turn z (* 60deg/s t)))
  (instance p p (at (move 72.61535390454438 7.524443153164712 0))))
(def sa (shape-of root/s/i/a))
(def sp (shape-of root/p))
(require w0 (disjoint (shape-of root/s/i/a) (shape-of root/p)) (accuracy 0.1))
"#;
    let nested_io = r#"(import "std")
(t-span 0 1s)
(body a (shape (move (box 4 4 4) 20 0 0)))
(body b (shape (move (box 4 4 4) 24.01 0 0)))
(assembly inner (instance a a))
(assembly outer (instance i inner (at (rot 0.57735 0.57735 0.5775 120)) (turn z (* 720deg/s t))) (instance b b))
(assembly root (instance s outer (at (rot 0.57735 0.57735 0.5775 120) (move 50 0 0)) (turn z (* 60deg/s t))))
(def sa (shape-of root/s/i/a))
(def sb (shape-of root/s/b))
(require io (disjoint (shape-of root/s/i/a) (shape-of root/s/b)) (accuracy 0.1))
"#;

    let handle = std::thread::Builder::new()
        .name("nested-cad-2mib".into())
        .stack_size(2 * 1024 * 1024)
        .spawn(move || {
            for (label, src) in [("w0", nested_w0), ("io", nested_io)] {
                let mut v = view(src, (0.0, 1.0));
                v.set_motion(v.doc.t_span).unwrap();
                let r = claims::run_asserts(&mut v, None, false, ClaimOptions::default()).unwrap();
                assert_eq!(r.asserts.len(), 1);
                let c = &r.asserts[0].check;
                assert!(c.holds_guaranteed() && c.motion.as_ref().is_some_and(|m| m.ranged), "{label}: {c:?}");
                assert!(matches!(c.held, Some(claims::Held::Outright)), "{label} must hold outright: {c:?}");
            }
            let mut v = view(nested_w0, (0.0, 1.0));
            let (a, p) = (field(&v, "sa"), field(&v, "sp"));
            let _ = moving_frame(&mut v, &Claim::Disjoint(a, p), (0.0, 1.0), Some(0.1));

            let mut v = view(nested_io, (0.0, 1.0));
            let (a, b) = (field(&v, "sa"), field(&v, "sb"));
            let _ = moving_frame(&mut v, &Claim::Disjoint(a, b), (0.0, 1.0), Some(0.1));
        })
        .expect("spawn 2 MiB stack thread");
    handle.join().expect("nested CAD arm must not overflow 2 MiB stack");
}
