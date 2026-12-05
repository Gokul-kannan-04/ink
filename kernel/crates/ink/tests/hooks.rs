use ink::InkError;
use ink::claims::{ClaimOptions, Status, run_asserts};
use ink::graph::Var;
use ink::lang::sexp::Sexp;
use ink::lang::{AssertDef, Claim, Cmp, Doc, Form, Measured, Outcome, Package, ParamProvider, Reader, Registry, RunOpts, Steps, Value};
use ink::view::ModelView;
use std::path::Path;
use std::sync::Arc;

struct Gauge;

const SPAN_WIDTH: f64 = 0.25;

impl Package for Gauge {
    fn name(&self) -> &'static str {
        "gauge"
    }
    fn forms(&self) -> &'static [&'static str] {
        &[]
    }
    fn read(&self, r: &mut Reader, form: &Sexp, head: &str, _: &[Sexp]) -> Result<Arc<dyn Form>, InkError> {
        Err(r.err(form, format!("gauge reads no form '{head}'")))
    }
    fn values(&self) -> &'static [&'static str] {
        &["gauge"]
    }
    fn value(&self, r: &mut Reader, e: &Sexp, _head: &str, args: &[Sexp]) -> Result<Value, InkError> {
        let mode = r.name(args.first().ok_or_else(|| r.err(e, "(gauge MODE [FIELD])"))?)?;
        let mut from = None;
        if let Some(f) = args.get(1) {
            let n = r.field(f)?;
            if let ink::graph::Node::Var(Var::Param(k)) = r.graph().nodes[n as usize] {
                from = Some(k as usize);
            }
        }
        let k = r.derived(&format!("gauge:{mode}"));
        r.solved(k);
        r.keep("gauge", "gauge", e, Arc::new(Reading { mode, owns: [k], from }))?;
        Ok(Value::Field(r.graph().var(Var::Param(k as u32)), None))
    }
    fn clauses(&self) -> &'static [&'static str] {
        &["mark"]
    }
    fn clause(&self, r: &mut Reader, c: &Sexp, _head: &str, args: &[Sexp]) -> Result<Arc<dyn std::any::Any + Send + Sync>, InkError> {
        let [name, path, size] = args else { return Err(r.err(c, "(mark NAME PATH SIZE)")) };
        let name = r.name(name)?;
        if r.kept("mark").iter().filter_map(|k| k.downcast_ref::<Mark>()).any(|m| m.name == name) {
            return Err(r.err(c, format!("two marks named '{name}'")));
        }
        Ok(Arc::new(Mark { name, path: r.instance_path(path)?, size: r.field(size)? }))
    }
    fn finish(&self, r: &mut Reader) -> Result<(), InkError> {
        let read: Vec<usize> = r.forms::<Reading>().iter().filter(|g| g.mode == "finish").map(|g| g.owns[0]).collect();
        for k in read {
            let f = r.graph().var(Var::Param(k as u32));
            let at = ink::lang::sexp::parse("(gauge finish)").unwrap().remove(0);
            let def = AssertDef {
                name: "gauge:under-2".into(),
                claim: Claim::Value(f, Cmp::Lt, 2.0),
                text: "a gauge's reading is under 2".into(),
                bound: None,
                res: None,
                accuracy: None,
                quantity: None,
                file: "gauge".into(),
                scope: r.scope(),
                line: 0,
                terms: Vec::new(),
                fixed: Vec::new(),
            };
            r.assert(&at, def)?;
        }
        Ok(())
    }
    fn metrics(&self) -> &'static [(&'static str, &'static str)] {
        &[("height", "how tall a shape is, top to bottom (mm)")]
    }
    fn shape_metrics(&self) -> &'static [&'static str] {
        &["height"]
    }
    fn shape_metric(&self, v: &mut ModelView, _metric: &str, f: u32, _res: Option<f64>, _accuracy: f64) -> Result<Measured, InkError> {
        let value = v.bounds(f).map_or(Ok(0.0), |(lo, hi, _)| Ok(hi[2] - lo[2]));
        Ok(Measured { value, proven: true, unbounded: None, ..Measured::none(String::new()) })
    }
}

struct Mark {
    name: String,
    path: String,
    size: ink::graph::NodeId,
}

#[derive(Clone)]
struct Reading {
    mode: String,
    owns: [usize; 1],
    from: Option<usize>,
}

impl Form for Reading {
    fn name(&self) -> &str {
        &self.mode
    }
    fn provider(&self, _: &Doc) -> Option<Arc<dyn ParamProvider>> {
        Some(Arc::new(self.clone()))
    }
}

impl ParamProvider for Reading {
    fn name(&self) -> &str {
        &self.mode
    }
    fn owns(&self) -> &[usize] {
        &self.owns
    }
    fn uses_t(&self) -> bool {
        true
    }
    fn on_demand(&self) -> bool {
        self.mode.starts_with("lazy")
    }
    fn provide(&self, params: &mut [f64], t: f64) -> Result<Option<String>, ink::lang::Refused> {
        params[self.owns[0]] = match (self.mode.as_str(), self.from) {
            ("far", _) => 1e9,
            ("huge", _) => 1e18,
            ("twice", Some(k)) => 2.0 * params[k],
            _ => t,
        };
        Ok(None)
    }
    fn reads(&self) -> Option<Vec<usize>> {
        (self.mode == "lazy-reads-nothing").then(Vec::new)
    }
    fn steps(&self, _: &[f64], (a, b): (f64, f64)) -> Option<Result<Steps, ink::lang::Refused>> {
        matches!(self.mode.as_str(), "steps" | "band" | "band-error")
            .then(|| Ok(Steps { ends: vec![a, 0.5 * (a + b), b], unchecked: Vec::new(), loose: Vec::new(), basis: "the gauge's own steps".into() }))
    }
    fn band(&self, _: &[f64], t: f64, _: Option<(f64, f64)>) -> Option<(Vec<f64>, Vec<f64>)> {
        matches!(self.mode.as_str(), "band" | "band-error").then(|| (vec![SPAN_WIDTH], vec![t]))
    }
    fn error(&self, _: &[f64], _: f64) -> Option<Vec<f64>> {
        match self.mode.as_str() {
            "error" => Some(vec![SPAN_WIDTH]),
            "band-error" => Some(vec![0.1]),
            "far" => Some(vec![0.5]),
            "huge" => Some(vec![1e3]),
            _ => None,
        }
    }
    fn note(&self) -> Option<String> {
        Some("read off a gauge".into())
    }
}

struct Cell;
struct CellForm(String, u32);
struct Pull(f64);

impl Package for Cell {
    fn name(&self) -> &'static str {
        "cell"
    }
    fn forms(&self) -> &'static [&'static str] {
        &["cell"]
    }
    fn metrics(&self) -> &'static [(&'static str, &'static str)] {
        &[("pull", "the load a cell reads")]
    }
    fn read(&self, r: &mut Reader, form: &Sexp, _head: &str, args: &[Sexp]) -> Result<Arc<dyn Form>, InkError> {
        let [name, e] = args else { return Err(r.err(form, "(cell NAME LOAD)")) };
        Ok(Arc::new(CellForm(r.name(name)?, r.field(e)?)))
    }
}

impl Form for CellForm {
    fn name(&self) -> &str {
        &self.0
    }
    fn metrics(&self) -> Vec<&'static str> {
        vec!["pull"]
    }
    fn run(&self, doc: &mut Doc, ctx: &ink::eval::Ctx, _: &RunOpts) -> Result<Box<dyn Outcome>, InkError> {
        Ok(Box::new(Pull(doc.scalar(self.1, ctx))))
    }
    fn worst_reads(&self) -> Vec<(String, Vec<u32>)> {
        vec![("load".into(), vec![self.1])]
    }
    fn linear_in_worst(&self, metric: &str) -> Option<bool> {
        (metric == "pull").then_some(false)
    }
    fn of_sums(&self, outcomes: &[&dyn Outcome], weights: &[Vec<f64>], metric: &str) -> Option<Vec<Measured>> {
        let p: Vec<f64> = outcomes.iter().map(|o| o.as_any()?.downcast_ref::<Pull>().map(|d| d.0)).collect::<Option<_>>()?;
        weights.iter().map(|w| Pull(w.iter().zip(&p).map(|(w, p)| w * p).sum()).metric(metric)).collect()
    }
}

impl Outcome for Pull {
    fn as_any(&self) -> Option<&dyn std::any::Any> {
        Some(self)
    }
    fn metric(&self, m: &str) -> Option<Measured> {
        (m == "pull").then(|| Measured { value: Ok(self.0.abs()), unbounded: None, ..Measured::none(String::new()) })
    }
}

static GAUGE: Registry = Registry::new(&[&Gauge, &Cell, &ink::Shape]);

fn view(src: &str) -> ModelView {
    let d = Doc::load_str_in(&GAUGE, &format!("(import \"std\")\n{src}"), "gauge-test", Path::new("."), &[]).unwrap_or_else(|e| panic!("{e:?}"));
    let span = d.t_span;
    let (ctx, unsolved) = d.ctx_at(&[], 0.0).unwrap();
    let mut v = ModelView::new(d, ctx);
    v.unsolved = unsolved;
    v.set_motion(span).unwrap();
    v
}

fn statuses(src: &str) -> Vec<(String, Status)> {
    let mut v = view(src);
    run_asserts(&mut v, None, false, ClaimOptions::default()).unwrap().asserts.into_iter().map(|a| (a.name, a.check.status)).collect()
}

fn status(src: &str, name: &str) -> Status {
    statuses(src).into_iter().find(|(n, _)| n == name).unwrap_or_else(|| panic!("no claim {name}")).1
}

#[test]
fn a_metric_is_asked_in_the_plane_only_where_its_package_says_so() {
    assert_eq!(status("(require tall (height (circle-2d 1) < 300))", "tall"), Status::Unknown);
    assert_eq!(status("(require walls (min-thickness (circle-2d 1) > 1.9))", "walls"), Status::Holds);
}

#[test]
fn a_package_value_is_a_number_claims_read_and_its_claims_join_the_files() {
    let got = statuses("(t-span 0 1s)\n(def g (gauge finish))\n(require late (value g > 0.5))");
    let late = got.iter().find(|(n, _)| n == "late").map(|c| c.1);
    let own = got.iter().find(|(n, _)| n == "gauge:under-2").map(|c| c.1);
    assert_eq!((late, own), (Some(Status::Fails), Some(Status::Unknown)), "{got:?}");
    let d = Doc::load_str_in(&GAUGE, "(def g (gauge finish))", "t", Path::new("."), &[]).unwrap();
    assert!(d.asserts.iter().any(|a| a.name == "gauge:under-2"));
    static CORE: Registry = Registry::new(&[]);
    let e = Doc::load_str_in(&CORE, "(def g (gauge finish))", "t", Path::new("."), &[]).err().expect("unknown");
    assert!(e.message.contains("unknown function 'gauge'"), "{e:?}");
}

#[test]
fn a_claim_over_a_motion_is_measured_at_the_steps_its_provider_chooses() {
    let mut basis = Vec::new();
    for (mode, status) in [("steps", Status::Holds), ("plain", Status::Unknown)] {
        let mut v = view(&format!("(t-span 0 1s)\n(def g (gauge {mode}))\n(require under (value g < 2))"));
        let a = run_asserts(&mut v, Some("under"), false, ClaimOptions::default()).unwrap().asserts.remove(0);
        assert_eq!(a.check.status, status, "{mode}");
        assert_eq!(a.check.motion.as_ref().is_some_and(|m| m.between.is_some()), mode == "plain", "{mode}");
        let m = a.check.motion.expect("over its moments");
        basis.push((m.basis, m.motion.steps));
    }
    assert_eq!(basis[0], (Some("the gauge's own steps".to_string()), 4), "{basis:?}");
    assert!(basis[1].0.is_none() && basis[1].1 > 4, "{basis:?}");
}

#[test]
fn a_band_about_a_round_reading_holds_only_where_all_of_it_holds() {
    let src = |mode: &str, claim: &str| format!("(t-span 0 1s)\n(def g (gauge {mode}))\n(require c (value g {claim}))");
    assert_eq!(status(&src("band", "< 1.1"), "c"), Status::Unknown);
    assert_eq!(status(&src("steps", "< 1.1"), "c"), Status::Holds);
    assert_eq!(status(&src("band", "< 2"), "c"), Status::Holds);
    assert_eq!(status(&src("band", "> 0.5"), "c"), Status::Fails);
}

#[test]
fn a_band_about_a_round_reading_carries_its_estimates_own_band() {
    let src = |claim: &str| format!("(t-span 0 1s)\n(def g (gauge band-error))\n(require c (value g {claim}))");
    assert_eq!(status(&src("< 1.3"), "c"), Status::Unknown);
    assert_eq!(status(&src("< 1.4"), "c"), Status::Holds);
    assert_eq!(status(&src("< 0.95"), "c"), Status::Unknown);
    assert_eq!(status(&src("< 0.85"), "c"), Status::Fails);
    let two = |claim: &str| format!("(t-span 0 1s)\n(def g (gauge band))\n(def e (gauge error))\n(require c (value (+ g e) {claim}))");
    assert_eq!(status(&two("< 1.9"), "c"), Status::Unknown);
    assert_eq!(status(&two("< 1.7"), "c"), Status::Fails);
    assert_eq!(status(&two("< 2.4"), "c"), Status::Unknown);
    assert_eq!(status(&two("< 2.6"), "c"), Status::Holds);
}

#[test]
fn an_estimate_with_an_error_band_is_decided_only_over_all_of_it() {
    let src = |mode: &str, claim: &str| format!("(def g (gauge {mode}))\n(require c (value g {claim}))");
    assert_eq!(status(&src("error", "< 0.1"), "c"), Status::Unknown);
    assert_eq!(status(&src("plain", "< 0.1"), "c"), Status::Holds);
    assert_eq!(status(&src("error", "< 1"), "c"), Status::Holds);
    assert_eq!(status(&src("error", "> 1"), "c"), Status::Fails);
    let through = "(def g (gauge error))\n(def h (gauge twice g))\n(require c (value (+ g h) < 0.5))";
    assert_eq!(status(through, "c"), Status::Unknown);
}

#[test]
fn a_band_through_an_estimates_condition_is_carried_where_the_condition_holds_over_it() {
    let src = |cond: &str, claim: &str| format!("(def g (gauge error))\n(require c (value (estimate-when (+ 1 (* 2 g)) {cond} \"g is small\") {claim}))");
    assert_eq!(status(&src("(< g 1)", "< 1.6"), "c"), Status::Holds);
    assert_eq!(status(&src("(< g 1)", "< 1.4"), "c"), Status::Unknown);
    assert_eq!(status(&src("(< g 1)", "> 1.6"), "c"), Status::Fails);
    assert_eq!(status(&src("(< g 0.1)", "< 1.6"), "c"), Status::Unknown);
    assert_eq!(status(&src("(< g 0.1)", "< 1.1"), "c"), Status::Unknown);
}

#[test]
fn an_estimate_cancelled_out_of_a_value_still_marks_it() {
    let src = |value: &str| format!("(def est (estimate-when 5 0 \"never applies\"))\n(require c (value {value} > 0))");
    for value in ["est", "(+ 1 (- est est))", "(+ 1 (* 0 est))", "(+ 1 (* est 0))", "(- (+ 1 est) est)", "(+ 1 (* 0 (* 2 est)))", "(select est 1 1)"] {
        assert_eq!(status(&src(value), "c"), Status::Unknown, "{value}");
    }
    let applies = |value: &str| format!("(def est (estimate-when 5 1 \"applies\"))\n(require c (value {value} > 0))");
    for value in ["(+ 1 (- est est))", "(+ 1 (* 0 est))", "(- 1 est)"] {
        assert_eq!(status(&applies(value), "c"), if value == "(- 1 est)" { Status::Fails } else { Status::Holds }, "{value}");
    }
}

#[test]
fn a_guarded_ratio_on_a_banded_load_is_decided_over_all_of_the_band() {
    let at = |fr: &str, fa: &str, claim: &str| {
        status(
            &format!(
                "(def g (gauge error))\n(def axial (gauge plain))\n\
                 (fn guarded-ratio (fx fy fz)\n\
                   (let ((fr (+ 0N (len2 fx fy))) (fa (+ 0N (abs fz))))\n\
                     (/ (estimate-when fr (select (neg (== fa 0)) 1 (<= fa (* 1e-12 (max (abs fx) (abs fy))))) \"axial force\") 1000N)))\n\
                 (require c (value (guarded-ratio {fr} 0N {fa}) {claim}))"
            ),
            "c",
        )
    };
    assert_eq!(at("(* (+ 100 g) 1N)", "(* axial 1N)", "< 0.1003"), Status::Holds);
    assert_eq!(at("(* (+ 100 g) 1N)", "(* axial 1N)", "> 0.1003"), Status::Fails);
    assert_eq!(at("(* (+ 100 g) 1N)", "(* axial 1N)", "< 0.1001"), Status::Unknown);
    assert_eq!(at("100N", "(* g 1N)", "< 0.5"), Status::Unknown);
}

#[test]
fn an_answer_reading_a_provided_number_carries_its_note() {
    let mut v = view("(def g (gauge plain))\n(require c (value g < 1))");
    let a = run_asserts(&mut v, None, false, ClaimOptions::default()).unwrap().asserts.remove(0);
    assert!(a.check.inexact.notes.contains(&"read off a gauge".to_string()), "{:?}", a.check.inexact.notes);
}

#[test]
fn what_a_provider_rests_on_is_its_own_account_where_it_gives_one() {
    for (mode, refused) in [("lazy", true), ("lazy-reads-nothing", false)] {
        let mut v = view(&format!("(param w 5 (tol -1 1))\n(def g (gauge {mode} w))"));
        let spans = v.declared_spans().unwrap();
        v.set_param_spans(&spans).unwrap();
        let k = v.doc.params.iter().position(|p| p.name == format!("gauge:{mode}")).unwrap();
        let g = v.doc.g.var(Var::Param(k as u32));
        let e = v.want(&[g]).err();
        assert_eq!(e.is_some(), refused, "{mode}: {e:?}");
        if let Some(e) = e {
            assert!(e.message.contains("reads ranged 'w'"), "{e:?}");
        }
    }
}

#[test]
fn an_assembly_clause_a_package_owns_is_read_in_its_scope_and_placed_with_each_instance() {
    let src = "(import \"std\") (body b (shape (sphere 1)))
(assembly (pair (s 2)) (instance a b) (mark m a (* 3 s)))
(assembly root (instance l (pair 4) (at (move -10 0 0))) (instance r (pair 5) (at (move 10 0 0))))";
    let mut d = Doc::load_str_in(&GAUGE, src, "t", Path::new("."), &[]).unwrap_or_else(|e| panic!("{e:?}"));
    let ctx = d.ctx(&[], 0.0).unwrap();
    let placed = d.clauses_under("root", "gauge");
    let got: Vec<(String, f64, f64)> = placed
        .iter()
        .map(|p| {
            let m = p.clause.kept.downcast_ref::<Mark>().expect("a mark");
            let at = ink::eval::eval_point(&ink::tape::Tape::new(&d.g, p.at.t[0]), &ctx, [0.0; 3]);
            (format!("{}/{}:{}", p.path, m.path, m.name), at, ink::eval::eval_point(&ink::tape::Tape::new(&d.g, m.size), &ctx, [0.0; 3]))
        })
        .collect();
    assert_eq!(got, [("root/l/a:m".to_string(), -10.0, 12.0), ("root/r/a:m".to_string(), 10.0, 15.0)]);
    assert!(d.clauses_under("root", "other").is_empty());
    for (bad, says) in [("(assembly q (mark m nothing 1))", "no instance 'nothing'"), ("(assembly q (instance a b) (mark m a 1) (mark m a 2))", "two marks named 'm'")] {
        let e = Doc::load_str_in(&GAUGE, &format!("(import \"std\") (body b (shape (sphere 1)))\n{bad}"), "t", Path::new("."), &[]).err().expect("refused");
        assert!(e.message.contains(says), "{bad}: {e:?}");
    }
    static CORE: Registry = Registry::new(&[]);
    let e = Doc::load_str_in(&CORE, src, "t", Path::new("."), &[]).err().expect("unknown");
    assert!(e.message.contains("assembly clauses are") && !e.message.contains("(mark"), "{e:?}");
}

#[test]
fn package_clause_takes_the_span_where_the_assembly_arguments_were_passed() {
    let dir = std::env::temp_dir().join(format!("ink-mark-span-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    std::fs::write(dir.join("part.ink"), "(t-span 0 1s) (body pin (shape 1)) (assembly (pair (s 1)) (instance p pin) (mark m p s))").unwrap();
    let src = r#"(import "part.ink" as p)
(t-span 0 10s)
(assembly root (instance d (p.pair 1)))"#;
    let mut d = Doc::load_str_in(&GAUGE, src, "caller", &dir, &[]).unwrap();
    std::fs::remove_dir_all(dir).unwrap();
    let own = d.clauses_under("root", "gauge").remove(0).clause;
    let imported = d.clauses_under("p.pair", "gauge").remove(0).clause;
    assert_eq!(d.span_of(own.scope), Some((0.0, 10.0)));
    assert_eq!((&*own.file, own.line), ("caller", 3));
    assert_eq!(d.span_of(imported.scope), Some((0.0, 1.0)));
}

#[test]
fn what_a_claim_reads_of_t_besides_its_providers_steps_is_shown_over_each() {
    let src = |swing: &str| format!("(t-span 0 1s)\n(def g (gauge steps))\n(require c (value (+ g {swing}) < 3))");
    let mut v = view(&src("(* 5 (sin (* 23040deg/s t)))"));
    let a = run_asserts(&mut v, Some("c"), false, ClaimOptions::default()).unwrap().asserts.remove(0);
    assert_eq!(a.check.status, Status::Unknown);
    let said = a.check.motion.as_ref().and_then(|m| m.unsettled()).unwrap_or_default();
    assert!(said.contains("it reads t itself"), "{said}");
    assert_eq!(status(&src("(* 0.1 (sin (* 360deg/s t)))"), "c"), Status::Holds);
}

#[test]
fn a_band_small_beside_its_value_still_moves_a_claim_about_shapes() {
    let src = |at: &str| format!("(def g (gauge far))\n(require clear (disjoint (move (box 3 1 1) (- g 1e9) 0 0) (move (box 1 1 1) {at} 0 0)))");
    assert_eq!(status(&src("2.2"), "clear"), Status::Unknown);
    assert_eq!(status(&src("4"), "clear"), Status::Holds);
    assert_eq!(status(&src("0.1"), "clear"), Status::Fails);
}

#[test]
fn a_band_whose_step_is_lost_to_rounding_moves_its_answer_by_an_amount_not_found() {
    let ask = |mode: &str, at: &str| {
        let mut v = view(&format!("(def g (gauge {mode}))\n(cell c (+ 10 (- g {at})))\n(require low (pull c < 20))"));
        run_asserts(&mut v, Some("low"), false, ClaimOptions::default()).unwrap().asserts.remove(0).check
    };
    let lost = ask("huge", "1e18");
    let said = format!("{lost:?}");
    assert!(lost.status == Status::Unknown && said.contains("how far that moves the answer is not found"), "{said}");
    let kept = ask("far", "1e9");
    assert!(kept.status == Status::Holds, "{kept:?}");
}

#[test]
fn a_banded_value_times_one_the_motion_changes_is_not_read_at_one_moment() {
    let ask = |load: &str, under: &str| {
        let mut v = view(&format!("(t-span 0 1s)\n(def g (gauge steps))\n(def f (gauge far))\n(cell c {load})\n(require low (pull c < {under}))"));
        run_asserts(&mut v, Some("low"), false, ClaimOptions::default()).unwrap().asserts.remove(0).check
    };
    let product = ask("(* (+ 1 g) f)", "2000000000.75");
    let said = format!("{product:?}");
    assert!(product.status == Status::Unknown && said.contains("how far that moves the answer is not found"), "{said}");
    let sum = ask("(+ g f)", "2e9");
    assert!(sum.status == Status::Holds, "{sum:?}");
}
