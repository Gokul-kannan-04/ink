//! The effort plug on examples/arm.ink (a motor swinging an aluminium arm)
//! and examples/servo-arm-effort.ink: what it offers, when the solver
//! starts, and that its numbers are `ink effort`'s.

use ink_claims::*;
use ink_effort::Effort;
use ink_lang::view::ModelView;
use std::path::Path;

static REGISTRY: ink_lang::Registry = ink_lang::Registry::new(&[&ink_dynamics::Dynamics]);

const ARM: &str = "root/j/arm";
/// What `ink effort examples/arm.ink` printed for root/j/arm, 2026-11-20:
/// its peak's effort (N mm) and rate (deg/s), over 40 steps.
const PRINTED: (f64, f64, usize) = (-106.90387153606505, 139.27907003073264, 40);

fn plug(example: &str) -> Effort<'static> {
    load(&Path::new(env!("CARGO_MANIFEST_DIR")).join("../examples").join(example))
}

/// The plug on a design of its own, kept as long as the test runs.
fn plugged(view: ModelView, target: &str) -> Result<Effort<'static>, String> {
    Effort::new(Box::leak(Box::new(std::cell::RefCell::new(view))), target)
}

fn load(file: &Path) -> Effort<'static> {
    let view = ModelView::load_in(&REGISTRY, file, &[], 0.0).unwrap_or_else(|e| panic!("{}", e.message));
    plugged(view, "root").unwrap()
}

/// A value read off a run on measured masses (each measured to its band, which the order a measure's
/// search takes moves by parts in a million), to the digits the run printed.
fn printed(got: Option<f64>, want: &str) {
    let decimals = want.split('.').nth(1).map_or(0, str::len);
    assert!(got.is_some_and(|got| format!("{got:.decimals$}") == want), "{got:?}, not {want}");
}

fn near(got: Option<f64>, want: f64) {
    assert!(got.is_some_and(|got| (got - want).abs() <= 1e-9 * want.abs()), "{got:?}, not {want}");
}

/// A design whose one rule is `ok`: |`what` on `on`| under `limit` `unit`.
fn at_most(what: &str, on: &str, limit: f64, unit: &str) -> Design {
    let rule = Rule { about: about("ok", ""), says: Says::Ordered(vec![Term::Size(about(what, on)), Term::Number(limit, unit.into())]), from: "test".into() };
    Design { facts: vec![], rules: vec![rule] }
}

/// A deep-groove bearing record, either of which may locate the shaft, written as `name`.
fn deep_groove(dir: &Path, name: &str) {
    let record = r#"{"load-ratings": {"direction": "radial", "thrust": "double-direction", "C-N": 3300, "C0-N": 1370, "life-exponent": 3}}"#;
    std::fs::write(dir.join(name), record).unwrap();
}

/// root/h/ba's axial load at t = 0 of design `src` written to `file`, and `ok` against 1e-10 N.
fn axial_rating(file: &Path, src: &str) -> (Option<Verdict>, Fact) {
    std::fs::write(file, src).unwrap();
    let effort = load(file);
    let moment = effort.at(0).unwrap();
    let design = at_most("axial-load", "root/h/ba", 1e-10, "N");
    let tools: &[&dyn Tool] = &[&moment];
    let mut claims = Claims::new(&design, tools);
    let fact = claims.answer(&about("axial-load", "root/h/ba"));
    (claims.answer(&about("ok", "")).held, fact)
}

#[test]
fn the_motor_gets_its_peak_torque_and_its_story_from_one_run() {
    let (effort, design) = (plug("arm.ink"), Design::default());
    let tools: &[&dyn Tool] = &[&effort];
    let mut claims = Claims::new(&design, tools);

    let none = Some(Verdict::NotAvailable(Unavailable::NoSource));
    assert_eq!(claims.answer(&about("peak-torque", "root/j")).held, none);
    assert_eq!(claims.answer(&about("mass", ARM)).held, none);
    assert_eq!(claims.answer(&about("peak-force", ARM)).held, none, "the joint turns: it has no force");
    assert_eq!(effort.runs(), 0);

    let torque = claims.answer(&about("peak-torque", ARM));
    // Band: the arm's proven mass bounds either way, plus OFF_LINE upward.
    let mass = -PRINTED.0 - torque.band.unwrap().0;
    assert!(mass > 0.0 && mass < 0.01 * -PRINTED.0, "{torque:?}");
    near(torque.value, -PRINTED.0);
    assert_eq!((torque.unit.as_str(), torque.held), ("N*mm", None));
    near(torque.band.map(|b| b.1), -PRINTED.0 * (1.0 + ink_dynamics::OFF_LINE) + mass);
    assert!(torque.notes.last().unwrap().starts_with("between the moments read nothing is bounded"), "{:?}", torque.notes);
    assert_eq!(torque.strength, Some(Strength::Estimated));
    assert_eq!(torque.covers, [("t".to_string(), Covers::These(PRINTED.2 + 2))]);
    assert!(torque.left_out.is_empty(), "{:?}", torque.left_out);
    assert!(torque.from == "ink effort on root" && torque.notes[0].starts_with("inverse dynamics of the rigid mechanism"), "{torque:?}");
    assert_eq!(effort.runs(), 1);

    let speed = claims.answer(&about("speed-at-peak-torque", ARM));
    near(speed.value, PRINTED.1);
    assert_eq!((speed.unit.as_str(), speed.strength, &speed.covers), ("deg/s", torque.strength, &torque.covers));
    near(Claims::new(&design, tools).answer(&about("peak-torque", ARM)).value, -PRINTED.0);
    assert_eq!(effort.runs(), 1);
}

/// The torque as arm.ink's comment works it out by hand, held level:
/// the arm's weight (N) at its lever (mm), in N mm. A cheap tool, asked
/// before the solver.
struct ByHand;

impl Tool for ByHand {
    fn ask(&self, asked: &About, claims: &mut Claims) -> Option<Fact> {
        (*asked == about("peak-torque", ARM)).then(|| {
            let (weight, lever) = (claims.answer(&about("weight", ARM)), claims.answer(&about("lever", ARM)));
            let mut fact = resting(asked, "arm.ink: m g L / 2, held level", [&weight, &lever].into_iter());
            match (weight.value, lever.value) {
                (Some(w), Some(l)) => {
                    (fact.value, fact.unit) = (Some(w * l), "N*mm".into());
                    fact.band = weight.band.map(|(low, high)| (low * l, high * l));
                }
                _ => (fact.held, fact.strength) = (weight.held.or(lever.held), None),
            }
            fact
        })
    }
}

/// The motor's limit as arm.ink writes it (150 N mm), and the arm's weight
/// and lever as its comment states them.
fn sketch(weight: Option<Fact>) -> Design {
    let lever = Fact::stated(about("lever", ARM), 100.0, "mm", "arm.ink: half the arm's 200 mm");
    let limit = Rule {
        about: about("motor-ok", ""),
        says: Says::Ordered(vec![Term::Read(about("peak-torque", ARM)), Term::Number(150.0, "N*mm".into())]),
        from: "arm.ink: (effort-limits -150 150)".into(),
    };
    Design { facts: weight.into_iter().chain([lever]).collect(), rules: vec![limit] }
}

fn weight() -> Fact {
    Fact::stated(about("weight", ARM), 0.108 * 9.81, "N", "arm.ink: 108 g")
}

/// Whether the motor is enough, with the hand formula (where `by_hand`) asked before the plug, and how often the
/// solver started.
fn motor_ok(design: &Design, by_hand: bool) -> (Fact, usize) {
    let effort = plug("arm.ink");
    let tools: &[&dyn Tool] = if by_hand { &[&ByHand, &effort] } else { &[&effort] };
    let fact = Claims::new(design, tools).answer(&about("motor-ok", ""));
    (fact, effort.runs())
}

#[test]
fn the_solver_starts_only_when_the_formula_leaves_the_torque_open() {
    // By hand 105.9 N mm, under 150: settled without the solver, resting on the stated weight and lever.
    let design = sketch(Some(weight()));
    let (ok, runs) = motor_ok(&design, true);
    assert_eq!((ok.held, ok.strength, runs), (Some(Verdict::Yes), None, 0));
    near(Some(ok.terms[0].1), 0.108 * 9.81 * 100.0);

    let (ok, runs) = motor_ok(&design, false);
    assert_eq!((ok.held, ok.strength, runs), (Some(Verdict::Yes), Some(Strength::Estimated), 1));
    assert_eq!(ok.covers, [("t".to_string(), Covers::These(PRINTED.2 + 2))]);
    near(Some(ok.terms[0].1), -PRINTED.0);

    // Nothing states the weight: the formula is open.
    let (ok, runs) = motor_ok(&sketch(None), true);
    assert_eq!((ok.held, ok.strength, runs), (Some(Verdict::Yes), Some(Strength::Estimated), 1));
}

/// A formula's answer too close to the limit to call (a weight known only
/// between 0.9 and 1.6 N: 90 to 160 N mm against 150) goes on to the
/// solver, which decides it: 106.9 N mm, under 150.
#[test]
fn a_band_across_the_limit_goes_on_to_the_solver() {
    let design = sketch(Some(Fact { band: Some((0.9, 1.6)), ..weight() }));
    let (ok, runs) = motor_ok(&design, true);
    assert_eq!((ok.held, ok.strength, runs), (Some(Verdict::Yes), Some(Strength::Estimated), 1));
    near(Some(ok.terms[0].1), -PRINTED.0);
    let design = sketch(Some(Fact { band: Some((0.9, 1.2)), ..weight() }));
    assert_eq!(motor_ok(&design, true).1, 0);
}

#[test]
fn what_the_solver_read_loosely_is_left_out() {
    let (effort, design) = (plug("servo-arm-effort.ink"), Design::default());
    let tools: &[&dyn Tool] = &[&effort];
    let mut claims = Claims::new(&design, tools);
    // `ink effort examples/servo-arm-effort.ink`, 2026-11-22: 799 steps, four stretches loose; the slow
    // shoulder's peak 310.331 N mm (310.318 since 2026-11-28, each inside the other's band: its measured
    // masses moved it by parts in 1e5).
    let slow = claims.answer(&about("peak-torque", "root/slow/s/output"));
    printed(slow.value, "310.3");
    // Over the moments the run read, as many as its efforts ask for (801 on 2026-11-22, 783 since).
    assert!(matches!(&slow.covers[..], [(t, Covers::These(_))] if t == "t"), "{:?}", slow.covers);
    // Its own steps were all read by the rule: the four loose stretches the command lists are other actuators',
    // where their ratings may cross their efforts inside a step. Each is left out of that actuator's facts alone.
    assert!(slow.left_out.is_empty(), "{:?}", slow.left_out);
    let mut left = |on: &str| claims.answer(&about("peak-torque", on)).left_out;
    let fast = left("root/fast/s/output");
    assert!(fast.len() == 1 && fast[0].starts_with("not settled between the moments read, over t 0.409") && fast[0].contains(ink_lang::motion::MODEL_GAP), "{fast:?}");
    let quick = left("root/quick/s/output");
    assert!(quick.len() == 1 && quick[0].contains("over 3 steps from t "), "{quick:?}");
    // No effort limits: no actuator.
    assert_eq!(claims.answer(&about("peak-torque", "root/gate/leaf")).held, Some(Verdict::NotAvailable(Unavailable::NoSource)));
    assert_eq!(effort.runs(), 1);
}

#[test]
fn a_slide_gets_a_force_and_a_turn_beside_it_a_torque_from_the_same_run() {
    let (effort, design) = (plug("slider-loads.ink"), Design::default());
    let tools: &[&dyn Tool] = &[&effort];
    let mut claims = Claims::new(&design, tools);
    // `ink effort examples/slider-loads.ink`, 2026-11-20: 86 steps; the belt's peak 3.424 N, the pan's 97.63 N mm.
    let pull = claims.answer(&about("peak-force", "root/s/c"));
    printed(pull.value, "3.424");
    assert_eq!((pull.unit.as_str(), &pull.covers), ("N", &vec![("t".to_string(), Covers::These(88))]));
    assert_eq!(claims.answer(&about("speed-at-peak-force", "root/s/c")).unit, "mm/s");
    printed(claims.answer(&about("peak-torque", "root/s/pan")).value, "97.63");
    assert_eq!(claims.answer(&about("peak-torque", "root/s/c")).held, Some(Verdict::NotAvailable(Unavailable::NoSource)));
    assert_eq!(effort.runs(), 1);
}

/// arm.ink with one line taken out.
fn arm_without(line: &str) -> Effort<'static> {
    let arm = include_str!("../../examples/arm.ink");
    assert!(arm.contains(line));
    let file = Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("arm-without-{}.ink", &line[1..6]));
    std::fs::write(&file, arm.replace(line, "")).unwrap();
    load(&file)
}

#[test]
fn a_design_with_no_span_is_read_at_one_moment_and_one_with_no_gravity_lacks_it() {
    // At t = 0 the arm is level and at its steadiest: m g L / 2 = 105.9 N mm, by hand in arm.ink.
    let (effort, design) = (arm_without("(t-span 0 2s)"), Design::default());
    let level = Claims::new(&design, &[&effort]).answer(&about("peak-torque", ARM));
    assert!(level.value.is_some_and(|v| (v - 105.9).abs() < 0.1), "{level:?}");
    assert_eq!((&level.covers, level.strength), (&vec![("t".to_string(), Covers::One)], Some(Strength::Estimated)));
    assert!(level.band.is_some_and(|(lo, hi)| lo < 105.948 && 105.948 < hi && hi - lo < 0.02 * 105.948), "{level:?}");

    let effort = arm_without("(gravity 0 0 -9.81m/s2)");
    let lacks = Claims::new(&design, &[&effort]).answer(&about("peak-torque", ARM));
    assert_eq!((lacks.held, lacks.value, lacks.strength), (Some(Verdict::NotSettled(Unsettled::Lacks)), None, None));
    assert!(lacks.notes[0].contains("gravity"), "{lacks:?}");
}

/// A part's rating, as a catalog part carries it, is answered by the solver: tests/data/rated-arm.ink is arm.ink
/// with the arm carrying three ratings in units of their own (0.15 N m, 100 N mm, 30 rpm) and the design asking
/// whether it is within them. Nothing in the design states a torque or a speed.
#[test]
fn a_parts_torque_rating_is_answered_by_the_solver() {
    let file = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/rated-arm.ink");
    let mut view = ModelView::load_in(&REGISTRY, &file, &[], 0.0).unwrap_or_else(|e| panic!("{}", e.message));
    let (design, tables) = ink_ratings::design(&mut view).unwrap();
    let effort = plugged(view, "root").unwrap();
    assert_eq!(effort.runs(), 0, "reading the design starts nothing");
    let tools: &[&dyn Tool] = &[&tables, &effort];
    let mut claims = Claims::new(&design, tools);
    // 106.9 N mm against the 0.15 N m its record states (150 N mm): yes, as the solver knows it.
    let torque = claims.answer(&about("motor-torque", ARM));
    assert_eq!((torque.held, torque.strength), (Some(Verdict::Yes), Some(Strength::Estimated)));
    near(Some(torque.terms[0].1), -PRINTED.0);
    assert_eq!(torque.covers, [("t".to_string(), Covers::These(PRINTED.2 + 2))]);
    // Against a motor of 100 N mm: no. Its speed at that peak, 139.3 deg/s, under 30 rpm (180 deg/s): yes.
    assert_eq!(claims.answer(&about("weak-motor", ARM)).held, Some(Verdict::No));
    assert_eq!(claims.answer(&about("motor-speed", ARM)).held, Some(Verdict::Yes));
    let all = claims.answer(&about("motor-ok", ""));
    assert_eq!((all.held, all.strength, effort.runs()), (Some(Verdict::No), Some(Strength::Estimated), 1));
}

/// rated-arm.ink with its motor's rating at `limit` N mm: the rating's answer.
fn against(limit: f64) -> Fact {
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR"));
    let (ink, json) = (include_str!("data/rated-arm.ink"), include_str!("data/rated-arm.json"));
    assert!(json.contains(r#"{"number": 0.15, "unit": "N*m"}"#) && ink.contains("rated-arm.json"));
    let name = format!("rated-{limit}.json");
    std::fs::write(dir.join(&name), json.replace(r#"{"number": 0.15, "unit": "N*m"}"#, &format!(r#"{{"number": {limit}, "unit": "N*mm"}}"#))).unwrap();
    let file = dir.join(format!("arm-{limit}.ink"));
    std::fs::write(&file, ink.replace("rated-arm.json", &name)).unwrap();
    let mut view = ModelView::load_in(&REGISTRY, &file, &[], 0.0).unwrap_or_else(|e| panic!("{}", e.message));
    let (design, tables) = ink_ratings::design(&mut view).unwrap();
    let effort = plugged(view, "root").unwrap();
    let tools: &[&dyn Tool] = &[&tables, &effort];
    Claims::new(&design, tools).answer(&about("motor-torque", ARM))
}

/// The arm's peak is 106.9 N mm at the 42 moments read, and between them may be up to 4% more, 111.2: a motor
/// rated clear of that is enough, one rated under the peak read is not, and one rated between is too close to
/// call. `ink require` calls the last enough, on the moments alone.
#[test]
fn a_rating_within_what_a_peak_between_moments_may_add_is_not_settled() {
    let straddles = Some(Verdict::NotSettled(Unsettled::Straddles));
    for (limit, held) in [(100.0, Some(Verdict::No)), (106.0, Some(Verdict::No)), (107.0, straddles), (111.0, straddles), (112.0, Some(Verdict::Yes)), (150.0, Some(Verdict::Yes))]
    {
        let rating = against(limit);
        assert_eq!(rating.held, held, "against {limit} N mm");
        assert_eq!(rating.strength, held.filter(|v| !v.open()).map(|_| Strength::Estimated), "against {limit} N mm");
    }
}

/// Each moment the run read is a tool of its own: the arm's torque and speed there, with their sign, on the
/// joint's path and on a frame of it. The largest of them is the peak.
#[test]
fn each_moment_read_gives_its_torque_and_speed() {
    // tests/data/frame-torque.ink: arm.ink, its arm with a frame.
    let (effort, design) = (load(&Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/frame-torque.ink")), Design::default());
    // Before the run the moments are the written motion's own (the span's ends and 64 even middles), and
    // asking for a moment's tool starts nothing.
    assert!(effort.at(65).is_some() && effort.at(66).is_none() && effort.runs() == 0);
    let at = |moment: usize, what: &str, on: &str| {
        let tool = effort.at(moment).unwrap();
        Claims::new(&design, &[&tool]).answer(&about(what, on))
    };
    // t = 0: the arm is level and at rest, turning up at 45 pi deg/s: m g L / 2 = 105.9 N mm, by hand in arm.ink.
    // On a frame of it across the joint's axis (`other-axis`, its z the world's, the joint turning about y),
    // the moment about that z: the arm's weight and inertia act about y alone, so none.
    let across = at(0, "torque", &format!("{ARM} other-axis"));
    assert!(across.value.is_some_and(|v| v.abs() < 1e-6) && across.notes.iter().any(|n| n.contains("about its frame other-axis's z")), "{across:?}");
    let first = at(0, "torque", ARM);
    assert!(first.value.is_some_and(|v| (v + 105.9).abs() < 0.1), "{first:?}");
    assert_eq!((first.unit.as_str(), first.strength, &first.covers), ("N*mm", Some(Strength::Estimated), &vec![("t".to_string(), Covers::One)]));
    assert_eq!((first.notes[0].as_str(), effort.runs()), ("at t = 0", 1));
    // Either way what its proven masses allow, and away from nothing what a peak between moments may add, 4%
    // of the motion's peak.
    let band = first.band.unwrap();
    let mass = band.1 - first.value.unwrap();
    assert!(mass > 0.0 && mass < 0.01 * -PRINTED.0, "{first:?}");
    near(Some(band.0), first.value.unwrap() - mass + ink_dynamics::OFF_LINE * PRINTED.0);
    let speed = at(0, "speed", ARM);
    near(speed.value, 45.0 * std::f64::consts::PI);
    near(speed.band.map(|b| b.1), 45.0 * std::f64::consts::PI);
    assert!(speed.unit == "deg/s" && speed.band.is_some_and(|b| b.0 < b.1 && b.0 == at(1, "speed", ARM).value.unwrap()), "{speed:?}");
    let none = Some(Verdict::NotAvailable(Unavailable::NoSource));
    assert_eq!((at(0, "force", ARM).held, at(0, "torque", "root/j").held, at(0, "peak-torque", ARM).held), (none, none, none));
    assert_eq!((at(0, "torque", &format!("{ARM} missing")).held, at(0, "torque", &format!("{ARM} shaft")).held), (none, none));
    // The run read 42 moments; the largest torque among them is the peak `ink effort` prints, at its moment.
    // The swing is symmetric: as large at its mirror moment, 0.9452; of peaks equal within their rounding the
    // earlier is the one shown.
    assert!(effort.at(PRINTED.2 + 1).is_some() && effort.at(PRINTED.2 + 2).is_none());
    let size = |a: &Fact| a.value.unwrap().abs();
    let most = (0..PRINTED.2 + 2).map(|m| at(m, "torque", ARM)).reduce(|best, a| if size(&a) > size(&best) * (1.0 + 1e-9) { a } else { best }).unwrap();
    near(most.value, PRINTED.0);
    // Its moment, found by bisection on its rate: where -I pi^2 theta - m g L cos theta peaks, by hand
    // 0.0548358 s (sin theta = I pi^2 / m g L).
    let at_t: f64 = most.notes[0].strip_prefix("at t = ").and_then(|t| t.parse().ok()).unwrap_or(f64::NAN);
    assert!((at_t - 0.0548358).abs() < 1e-7 && effort.runs() == 1, "{:?}", most.notes[0]);
}

/// A load rated on a frame of a joint's part is the joint's reaction across and along the joint's own axis,
/// however the frame turns: tests/data/frame-torque.ink's frame `other-axis` has its z across the joint's y, and
/// with gravity along y too (3 m/s^2) the arm, held by no supports, pushes both ways. At t = 0 it is level and at
/// rest in angle, turning at pi^2/4 rad/s: by hand, its 108 g weighs 1.0595 N across and 0.324 N along y, and
/// is pulled 0.0658 N in at its 100 mm centre, 1.0615 N across in all. Read along the frame's z they would be
/// 0.331 N across and 1.0595 N along.
#[test]
fn a_load_on_a_turned_frame_is_the_joints_across_and_along_its_axis() {
    let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
    let src = std::fs::read_to_string(dir.join("frame-torque.ink")).unwrap();
    let tilted = src.replace("(gravity 0 0 -9.81m/s2)", "(gravity 0 -3m/s2 -9.81m/s2)").replace("(attr ratings (read-json \"frame-torque.json\"))", "");
    assert!(!tilted.contains("read-json") && tilted.contains("-3m/s2"), "{tilted}");
    let file = Path::new(env!("CARGO_TARGET_TMPDIR")).join("frame-loads.ink");
    std::fs::write(&file, tilted).unwrap();
    let (effort, design) = (load(&file), Design::default());
    let moment = effort.at(0).unwrap();
    let tools: &[&dyn Tool] = &[&moment];
    let mut claims = Claims::new(&design, tools);
    let mut fact = |what: &str, on: &str| claims.answer(&about(what, on));
    let frame = format!("{ARM} other-axis");
    let (across, along) = (fact("radial-load", &frame), fact("axial-load", &frame));
    assert!(across.value.is_some_and(|v| (v - 1.0615).abs() < 0.01) && across.notes.iter().any(|n| n.contains("across its axis")), "{across:?}");
    assert!(along.value.is_some_and(|v| (v - 0.324).abs() < 0.003) && along.notes.iter().any(|n| n.contains("along its axis")), "{along:?}");
    assert_eq!((across.value, along.value), (fact("radial-load", ARM).value, fact("axial-load", ARM).value));
}

/// A speed is the written motion's: it needs no mass and no gravity, and starts no run. An effort is given
/// where the masses it rests on are there, and refused, naming them, only where one is not
/// (tests/data/massless.ink: arm.ink's motor beside one whose arm has no mass and one carrying such a body).
#[test]
fn a_speed_needs_no_mass_and_a_body_without_one_blocks_only_the_efforts_it_would_change() {
    let design = Design::default();
    let lacks = Some(Verdict::NotSettled(Unsettled::Lacks));
    let effort = load(&Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/massless.ink"));
    let at = |moment: usize, what: &str, on: &str| {
        let tool = effort.at(moment).unwrap();
        Claims::new(&design, &[&tool]).answer(&about(what, on))
    };
    // Every motor's speed at every moment of the motion, by hand (the rate of A sin(pi t) is A pi cos(pi t)),
    // with no run: the middle of the last step is t = 2 - 1/64.
    for (on, turn) in [(ARM, 45.0), ("root/k/arm", 30.0), ("root/c/arm", 20.0)] {
        near(at(0, "speed", on).value, turn * std::f64::consts::PI);
        let last = at(64, "speed", on);
        assert_eq!(last.notes[0], "at t = 1.984375");
        assert!(last.value.is_some_and(|v| (v - turn * std::f64::consts::PI * (std::f64::consts::PI * 1.984375).cos()).abs() < 1e-9), "{last:?}");
        assert_eq!((last.unit.as_str(), last.strength, last.held), ("deg/s", Some(Strength::Estimated), None));
        assert!(last.band.is_some_and(|b| b.0 < b.1 && b.1 == at(65, "speed", on).value.unwrap()), "{last:?}");
    }
    assert!(effort.at(66).is_none() && effort.runs() == 0);
    // A moment of the written motion has no effort of the run's moment of its number, past the first.
    let other = at(3, "torque", ARM);
    assert_eq!((other.held, other.value), (Some(Verdict::NotSettled(Unsettled::Undecided)), None), "{other:?}");
    assert!(other.notes[0].contains("read from the written motion alone"), "{other:?}");
    // The arm with its mass: the torque `ink effort` prints for arm.ink, to the digit. The bodies without
    // one are on other joints and change nothing of it.
    near(Claims::new(&design, &[&effort]).answer(&about("peak-torque", ARM)).value, -PRINTED.0);
    for on in ["root/k/arm", "root/c/arm"] {
        for fact in [at(0, "torque", on), Claims::new(&design, &[&effort]).answer(&about("peak-torque", on))] {
            assert_eq!((fact.held, fact.value, fact.strength), (lacks, None, None), "{fact:?}");
            assert!(fact.notes[0].starts_with("these moving bodies its effort rests on have no mass: bare (") && fact.notes[0].contains(on), "{fact:?}");
        }
        assert!(at(5, "speed", on).value.is_some());
    }

    let effort = arm_without("(gravity 0 0 -9.81m/s2)");
    let moment = effort.at(0).unwrap();
    near(Claims::new(&design, &[&moment]).answer(&about("speed", ARM)).value, 45.0 * std::f64::consts::PI);
    assert_eq!(effort.runs(), 0);
    let torque = Claims::new(&design, &[&moment]).answer(&about("torque", ARM));
    assert!(torque.held == lacks && torque.notes[0].contains("gravity"), "{torque:?}");
    assert_eq!(effort.runs(), 0, "nothing is built to say there is no gravity");
}

/// A design loaded as a command loads it, with these options.
fn asked(file: &str, options: &[&str]) -> ModelView {
    let file = Path::new(env!("CARGO_MANIFEST_DIR")).join(file);
    let words: Vec<String> = ["require", file.to_str().unwrap()].into_iter().chain(options.iter().copied()).map(String::from).collect();
    ink_ratings::load(&REGISTRY, &ink_lang::command::Args::parse(&words)).unwrap_or_else(|e| panic!("{}", e.message))
}

/// A run is over the span the design is asked over, and at one value of each param: asked over a range of one
/// its model reads, the plug gives nothing, and says what would.
#[test]
fn a_run_is_over_the_span_asked_and_refuses_a_ranged_param_it_reads() {
    let design = Design::default();
    // arm.ink's own span is 0 to 2; asked over its first tenth, no moment read is past it.
    let effort = plugged(asked("../examples/arm.ink", &["--t-span", "0:0.1"]), "root").unwrap();
    let torque = Claims::new(&design, &[&effort]).answer(&about("peak-torque", ARM));
    let Covers::These(moments) = torque.covers[0].1 else { panic!("{torque:?}") };
    let last = effort.at(moments - 1).unwrap();
    assert_eq!(Claims::new(&design, &[&last]).answer(&about("speed", ARM)).notes[0], "at t = 0.1");
    assert!(moments != PRINTED.2 + 2 && effort.at(moments).is_none(), "{moments}");

    let arm = include_str!("../../examples/arm.ink");
    let long = arm.replace("(body arm (shape (move (box 200 20 10) 100 0 0))", "(param long 200)\n(body arm (shape (move (box long 20 10) (/ long 2) 0 0))");
    assert_ne!(long, arm);
    let file = Path::new(env!("CARGO_TARGET_TMPDIR")).join("arm-long.ink");
    std::fs::write(&file, long).unwrap();
    for (options, open) in [(vec!["--param", "long=150:250"], true), (vec!["--param", "long=250"], false), (vec![], false)] {
        let effort = plugged(asked(file.to_str().unwrap(), &options), "root").unwrap();
        let moment = effort.at(0).unwrap();
        let tools: &[&dyn Tool] = &[&moment, &effort];
        for what in ["peak-torque", "torque", "speed"] {
            let fact = Claims::new(&design, tools).answer(&about(what, ARM));
            assert_eq!(fact.held, open.then_some(Verdict::NotAvailable(Unavailable::Outside)), "{what} {options:?}: {fact:?}");
            assert!(!open || (fact.value.is_none() && fact.notes[0].contains("reads ranged 'long' (150 to 250)")), "{fact:?}");
        }
    }
}

/// tests/data/speed-crossed.ink: where the solver refuses the effort (its limits cross), the speed there is
/// still the motion's, and a rating on the speed alone is answered by it.
#[test]
fn a_refused_effort_does_not_take_the_speed_with_it() {
    let mut view = asked("tests/data/speed-crossed.ink", &[]);
    let (design, tables) = ink_ratings::design(&mut view).unwrap();
    let effort = plugged(view, "root").unwrap();
    let place = "root/j/arm shaft";
    let at = |moment: usize, what: &str| {
        let tool = effort.at(moment).unwrap();
        Claims::new(&design, &[&tool]).answer(&about(what, place))
    };
    let refused = (0..).map_while(|m| effort.at(m).map(|_| m)).find(|&m| at(m, "torque").open()).expect("a refused moment");
    assert_eq!(at(refused, "torque").held, Some(Verdict::NotSettled(Unsettled::Undecided)));
    assert!(at(refused, "speed").value.is_some_and(|v| v > 1.0), "{:?}", at(refused, "speed"));
    let tools: &[&dyn Tool] = &[&tables, &effort];
    let moments = |m: usize| effort.at(m).map(|tool| Box::new(tool) as Box<dyn Tool + '_>);
    let (free, _) = over(&design, &about("free-speed", "root/j/arm"), "t", tools, 1, &moments);
    assert_eq!((free.held, free.strength), (Some(Verdict::No), Some(Strength::Estimated)), "{free:?}");
}

/// tests/data/speed-notch.ink: the curve dips to nothing at 2 deg/s, a speed the joint passes between two
/// moments read. A moment's speed reaches to its neighbours', so the curve is read over the dip: not settled,
/// where reading it at the moments alone said yes at all 36.
#[test]
fn a_limit_is_read_over_the_speeds_between_moments() {
    let mut view = asked("tests/data/speed-notch.ink", &[]);
    let (design, tables) = ink_ratings::design(&mut view).unwrap();
    let effort = plugged(view, "root").unwrap();
    let tools: &[&dyn Tool] = &[&tables, &effort];
    let moments = |m: usize| effort.at(m).map(|tool| Box::new(tool) as Box<dyn Tool + '_>);
    let (rating, _) = over(&design, &about("pull-out", "root/j/arm"), "t", tools, 1, &moments);
    assert_eq!(rating.held, Some(Verdict::NotSettled(Unsettled::Straddles)), "{rating:?}");
}

/// The loads the model works out, as facts (examples/slider-loads.ink): the pan axis's reaction is divided among
/// two radial bearings and a thrust bearing, `(reaction root/s/pan (by root/s/ba root/s/bb root/s/th))`, and each
/// is offered its share at each moment; the pan's own part then carries none of it.
#[test]
fn a_supports_share_and_a_joints_load_are_offered_at_each_moment() {
    let (effort, design) = (plug("slider-loads.ink"), Design::default());
    let start = effort.at(0).unwrap();
    let tools: &[&dyn Tool] = &[&start];
    let mut claims = Claims::new(&design, tools);
    let mut fact = |what: &str, on: &str| claims.answer(&about(what, on));
    let (low, high, thrust) = (fact("radial-load", "root/s/ba"), fact("radial-load", "root/s/bb"), fact("axial-load", "root/s/th"));
    for share in [&low, &high, &thrust] {
        assert_eq!((share.unit.as_str(), share.held, share.strength, &share.covers), ("N", None, Some(Strength::Estimated), &vec![("t".to_string(), Covers::One)]));
        assert_eq!(share.notes[0], "at t = 0");
        assert_eq!(share.notes[1], "its share of what root/s/pan carries, by statics: (supports root/s/pan root/s/ba root/s/bb root/s/th)");
        // The masses' proven bounds, symmetric, under 1% here.
        let (value, band) = (share.value.unwrap(), share.band.unwrap());
        let reach = value - band.0;
        assert!(reach > 0.0 && reach < 0.01 * value && (band.1 - value - reach).abs() < 1e-9 * value, "{share:?}");
        assert!(share.notes[2].starts_with("within ") && share.notes[2].contains("its proven bounds"), "{share:?}");
        assert_eq!(share.left_out, ["a reaction's peak between the moments read: they are chosen for the efforts"]);
    }
    // `ink effort examples/slider-loads.ink --t 0`, 2026-11-20: the pan's reaction is 1.0959 N across and 15.0174 N
    // along its axis, with 523.64 N mm across it. The thrust bearing takes the 15.0174; the radial two, 20 mm
    // apart, push opposite ways to hold the moment, and differ by the 1.0959 across.
    printed(thrust.value, "15.0174");
    printed(low.value, "24.6478");
    printed(high.value, "25.7436");
    printed(high.value.zip(low.value).map(|(h, l)| h - l), "1.0959");
    assert_eq!((fact("axial-load", "root/s/ba").value, fact("radial-load", "root/s/th").value), (Some(0.0), Some(0.0)));
    // The bearings turn as the pan does: 90 sin(pi t) degrees is 90 pi deg/s at the start.
    near(fact("speed", "root/s/bb").value, 90.0 * std::f64::consts::PI);
    let own = fact("radial-load", "root/s/pan");
    assert_eq!(own.value, Some(0.0));
    assert!(own.notes[1].starts_with("what root/s/pan carries is held by its supports, which the design names"), "{:?}", own.notes);
    assert_eq!(fact("tilt", "root/s/ba").held, Some(Verdict::NotAvailable(Unavailable::NoSource)));
    assert_eq!(fact("radial-load", "root/s/camera").held, Some(Verdict::NotAvailable(Unavailable::NoSource)));
    assert_eq!(start.measures(), Some(Worse::More));
}

/// A motor's pinion driving a rack, which turns an output pinion held by 50 N mm, between radial loads
/// of 1e18 N and -1e18 N through the output's axis (ink-dynamics' `rack_train`). Their sum rounds the
/// 50 N mm away: read alone, the motor's reaction, its mesh's tension and the moment of its reaction
/// about a frame across its axis are some newtons; with the pair each reads 0. A rating under half of
/// what each is alone is a no alone, and with the pair not settled, never a yes: each fact carries its
/// rounding (the reaction's sums' and what each balance's rounding moves it by through the couplings).
#[test]
fn a_load_a_tension_and_a_moment_across_the_axis_carry_their_rounding() {
    let src = |pair: bool| {
        let pair = if pair { "(load a root/tr/o (force 0 1e18N 0)) (load b root/tr/o (force 0 -1e18N 0))" } else { "" };
        format!(
            r#"(import "std") (gravity 0 0 0) (t-span 0 1s)
            (body pinion (shape (subtract (extrude-z (involute-gear-2d 20 1 20 0) -4 4) (cylinder-z 2 20))) (attr density 7.85g/cm3)
              (frame side (axes (origin 0 0 10) (x 1 0 0) (z 0 1 0))))
            (body rack (shape (max (extrude-z (involute-rack-2d 1 20 0) -4 4) (slab-x -100 100) (- -4 y))) (attr density 7.85g/cm3))
            (assembly (train (a 0))
              (instance m pinion (at (move 0 10 0)) (turn z a) (effort-limits -1000N*mm 1000N*mm))
              (instance r rack (at) (slide x (* (/ (* pi 20) 360) a)))
              (instance o pinion (at (move 40 10 0)) (turn z a))
              (relate m r (rack-mesh 20 1 20 0 0.5))
              (relate o r (rack-mesh 20 1 20 0 0.5)))
            (assembly root (instance tr (train (* 90 (/ t 1s)))))
            (load l0 root/tr/o (torque 0 0 50N*mm))
            {pair}"#
        )
    };
    let side = "root/tr/m side";
    let asked = [("radial-load", "root/tr/m", "N"), ("tension", "root/tr/m", "N"), ("torque", side, "N*mm")];
    let facts = |pair: bool| {
        let file = Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("rack-pair-{pair}.ink"));
        std::fs::write(&file, src(pair)).unwrap();
        let effort = load(&file);
        let moment = effort.at(0).unwrap();
        let design = Design::default();
        let tools: &[&dyn Tool] = &[&moment];
        let mut claims = Claims::new(&design, tools);
        asked.map(|(what, on, _)| claims.answer(&about(what, on)))
    };
    let alone = facts(false);
    let paired = facts(true);
    for (((what, on, unit), alone), paired) in asked.iter().zip(&alone).zip(&paired) {
        let size = alone.value.map(f64::abs).unwrap_or_else(|| panic!("{what} on {on}: {alone:?}"));
        assert!(size > 1.0, "{what} on {on} alone: {alone:?}");
        assert!(paired.value.is_some_and(|v| v.abs() < 1e-6 * size), "{what} on {on}: the pair reads it 0: {paired:?}");
        let rating = |pair: bool| {
            let design = at_most(what, on, size / 2.0, unit);
            let file = Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("rack-pair-{pair}.ink"));
            let effort = load(&file);
            let moment = effort.at(0).unwrap();
            let tools: &[&dyn Tool] = &[&moment];
            Claims::new(&design, tools).answer(&about("ok", "")).held
        };
        assert_eq!(rating(false), Some(Verdict::No), "{what} on {on} alone: {alone:?}");
        let held = rating(true);
        assert!(held.is_some_and(|v| v.open()), "{what} on {on} with the pair: {held:?}, {paired:?}");
    }
}

/// A belt's driven pulley with a 12 mm steel hole 12 mm off its axis, turning steadily at 6000 rpm with no
/// load, its weight across its shaft, the belt losing 15% (ink-dynamics' spin_band.rs: `(tension ...)` is
/// unknown under 100.027 N and fails under 100.01 N). Read with the pulley round, its spans pull 100 N; its
/// weight's moment about the axis turns the power through the belt each way and moves them by up to some
/// 0.018 N. The tension fact read the round 100 N within its rounding alone, and a rating under 100.01 N
/// was a yes at a moment; it carries the departure's band, and is not. So too over a span the caller
/// gives (a command's --t-span) where the file has none: the band was read as if at no span.
#[test]
fn a_tension_fact_carries_what_a_pulley_read_round_may_move_it() {
    let src = r#"(import "std") (gravity 0 -9.81m/s2 0) {span}
        (body rotor (shape (cylinder-z 4 30)) (attr density 7.85g/cm3))
        (body disc (shape (cylinder-z 20 6)) (attr density 2.7g/cm3))
        (body holed (shape (subtract (cylinder-z 20 6) (move (cylinder-z 6 10) 12 0 0))) (attr density 7.85g/cm3))
        (body shaft (shape (move (cylinder-z 4 120) 0 0 60)) (attr density 7.85g/cm3))
        (assembly (motor (a 0))
          (instance rotor rotor (at) (turn z a) (effort-limits -4000N*mm 4000N*mm))
          (instance pulley disc (at (move 0 0 110) (frame-of rotor))))
        (assembly spindle (instance shaft shaft) (instance pulley holed (at (move 0 0 110))))
        (assembly (drive (a 0))
          (instance m (motor a))
          (instance s spindle (at (move 100 0 0)) (turn z a))
          (relate m/pulley s/pulley (belt-drive 20 20 100N 0.85)))
        (assembly root (instance d (drive (* 36000 (/ t 1s)))))"#;
    for in_file in [true, false] {
        let file = Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("holed-pulley-{in_file}.ink"));
        std::fs::write(&file, src.replace("{span}", if in_file { "(t-span 0 1s)" } else { "" })).unwrap();
        let effort = match in_file {
            true => load(&file),
            false => {
                let mut view = ModelView::load_in(&REGISTRY, &file, &[], 0.0).unwrap_or_else(|e| panic!("{}", e.message));
                view.set_motion(Some((0.0, 1.0))).unwrap();
                plugged(view, "root").unwrap()
            }
        };
        let on = "root/d/s/pulley";
        let design = at_most("tension", on, 100.01, "N");
        let moments = effort.steps().len();
        assert!(moments > 1, "{moments}");
        for k in 0..moments {
            let moment = effort.at(k).unwrap();
            let tools: &[&dyn Tool] = &[&moment];
            let mut claims = Claims::new(&design, tools);
            let fact = claims.answer(&about("tension", on));
            let (value, band) = (fact.value.unwrap_or_else(|| panic!("{fact:?}")), fact.band.unwrap_or_else(|| panic!("{fact:?}")));
            assert!((value - 100.0).abs() < 0.02 && band.1 > 100.01, "span in the file {in_file}, moment {k}: {fact:?}");
            let held = claims.answer(&about("ok", "")).held;
            assert!(held != Some(Verdict::Yes), "span in the file {in_file}, moment {k}: {held:?}, {fact:?}");
        }
    }
}

/// A shaft on two deep-groove bearings 80 mm apart (their record's thrust double-direction: either may
/// locate the shaft), 1e-6 N across it at their middle (its rounding far under 1e-10 N) and some thrust
/// along it. Statics gives the thrust to
/// the pair, not to either: each one's axial load is between none and all of it. Under 1e-9 N it was read
/// as none (rounding), and with 2e-10 N along the shaft a rating of 1e-10 N held on each; it is not
/// settled, and with no thrust it holds.
#[test]
fn a_locating_bearings_tiny_thrust_is_not_read_as_none() {
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR"));
    deep_groove(dir, "deep-groove-located.json");
    let src = |thrust: &str| {
        format!(
            r#"(import "std") (gravity 0 0 0)
            (body bearing (shape (subtract (cylinder-z 11 7) (cylinder-z 4 8))) (attr mass 12g) (attr spec (read-json "deep-groove-located.json")) (frame load (at)))
            (body shaft (shape (move (cylinder-z 4 100) 0 0 40)) (attr mass 40g))
            (assembly (holder (a 0))
              (instance ba bearing (at))
              (instance bb bearing (at (move 0 0 80)))
              (instance shaft shaft (at) (turn z a))
              (supports shaft ba bb))
            (assembly root (instance h (holder 0)))
            (load side root/h/shaft (force 0 -1e-6N {thrust}) (at (move 0 0 40)))"#
        )
    };
    let rating = |thrust: &str| axial_rating(&dir.join(format!("located-{thrust}.ink")), &src(thrust));
    let (held, fact) = rating("0N");
    assert_eq!(held, Some(Verdict::Yes), "{fact:?}");
    let (held, fact) = rating("2e-10N");
    assert!(held.is_some_and(|v| v.open()), "{held:?}: {fact:?}");
    assert!(fact.band.is_some_and(|b| b.1 >= 2e-10), "{fact:?}");
}

/// The shaft of `a_locating_bearings_tiny_thrust_is_not_read_as_none`, its second bearing tilted 0.05 deg
/// (inside the split's alignment), between moments of 1e18 N mm and -1e18 N mm across it: their sum is
/// read as nothing, within the rounding of sums of 1e18. Through the tilted bearing a moment across the
/// shaft pulls along it (1 N mm: some 1e-5 N), so the locating thrust carries the moment's rounding too,
/// not the force's alone (none here): a rating of 1e-10 N on the locating bearing is not settled.
/// Untilted it holds.
#[test]
fn a_tilted_bearings_locating_thrust_carries_the_moments_rounding() {
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR"));
    deep_groove(dir, "deep-groove-tilted.json");
    let rating = |tilt: f64| {
        let src = format!(
            r#"(import "std") (gravity 0 0 0)
            (body bearing (shape (subtract (cylinder-z 11 7) (cylinder-z 4 8))) (attr mass 12g) (attr spec (read-json "deep-groove-tilted.json")) (frame load (at)))
            (body shaft (shape (move (cylinder-z 4 100) 0 0 40)) (attr mass 40g))
            (assembly (holder (a 0))
              (instance ba bearing (at))
              (instance bb bearing (at (move 0 0 80) (rot-x {tilt})))
              (instance shaft shaft (at) (turn z a))
              (supports shaft ba bb))
            (assembly root (instance h (holder 0)))
            (load a root/h/shaft (torque 1e18N*mm 0 0))
            (load b root/h/shaft (torque -1e18N*mm 0 0))"#
        );
        axial_rating(&dir.join(format!("tilted-{tilt}.ink")), &src)
    };
    let (held, fact) = rating(0.0);
    assert_eq!(held, Some(Verdict::Yes), "{fact:?}");
    let (held, fact) = rating(0.05);
    assert!(held.is_some_and(|v| v.open()), "{held:?}: {fact:?}");
    assert!(fact.value == Some(0.0) && fact.band.is_some_and(|b| b.1 > 1e-6), "{fact:?}");
}

/// A locating bearing whose shaft is pulled along its axis by its own weight and by a load of exactly
/// that weight back: its thrust reads as none, yet the shaft's measured mass is known only to a band,
/// and that band moves the thrust. The axial load carries it, as it does where the thrust is read.
#[test]
fn a_locating_bearing_with_no_thrust_carries_its_masses_band() {
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR"));
    deep_groove(dir, "deep-groove-weighed.json");
    let fact = |back: &str| {
        let src = format!(
            r#"(import "std") (gravity 0 0 -9.81m/s2)
            (body bearing (shape (subtract (cylinder-z 11 7) (cylinder-z 4 8))) (attr mass 12g) (attr spec (read-json "deep-groove-weighed.json")) (frame load (at)))
            (body shaft (shape (move (cylinder-z 4 100) 0 0 40)) (attr density 7.85g/cm3))
            (assembly (holder (a 0))
              (instance ba bearing (at))
              (instance bb bearing (at (move 0 0 80)))
              (instance shaft shaft (at) (turn z a))
              (supports shaft ba bb))
            (assembly root (instance h (holder 0)))
            {back}"#
        );
        let file = dir.join(format!("weighed-{}.ink", back.is_empty()));
        std::fs::write(&file, src).unwrap();
        let effort = load(&file);
        let moment = effort.at(0).unwrap();
        let design = Design::default();
        let tools: &[&dyn Tool] = &[&moment];
        Claims::new(&design, tools).answer(&about("axial-load", "root/h/ba"))
    };
    let read = fact("");
    let (weight, band) = (read.value.unwrap(), read.band.unwrap());
    let masses = band.1 - weight;
    assert!(weight > 0.3 && masses > 1e-5, "{read:?}");
    let back = fact(&format!("(load back root/h/shaft (force 0 0 {weight:e}N) (at (move 0 0 40)))"));
    assert!(back.value.is_some_and(|v| v.abs() <= 1e-9), "{back:?}");
    assert!(back.band.is_some_and(|b| b.1 >= 0.5 * masses), "{back:?}");
}
