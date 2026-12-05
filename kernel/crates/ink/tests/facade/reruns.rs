use ink::claims::Status::{self, *};
use ink::eval::Ctx;
use ink::lang::view::ModelView;
use ink::lang::{Doc, Form, FormMetric, Measured, Outcome, Package, Reader, Registry, RunOpts};
use ink::sexp::Sexp;
use std::cell::RefCell;
use std::path::Path;
use std::sync::Arc;

const ROOT: &str = env!("CARGO_MANIFEST_DIR");

thread_local! {
    static RUNS: RefCell<Vec<RunOpts>> = const { RefCell::new(Vec::new()) };
    static READS: RefCell<Vec<(String, Option<String>)>> = const { RefCell::new(Vec::new()) };
}

fn runs() -> Vec<RunOpts> {
    RUNS.with(|r| r.borrow().clone())
}

fn reads() -> Vec<(String, Option<String>)> {
    READS.with(|r| r.borrow().clone())
}

struct Meter;
struct MeterForm {
    name: String,
    value: u32,
    parts: Vec<String>,
    head: &'static str,
}
struct MeterReading {
    value: f64,
    parts: Vec<String>,
    opts: RunOpts,
    jammed: bool,
}

impl Package for Meter {
    fn name(&self) -> &'static str {
        "meter"
    }
    fn forms(&self) -> &'static [&'static str] {
        &["meter", "ready-meter", "jammed-meter", "broken-meter"]
    }
    fn metrics(&self) -> &'static [(&'static str, &'static str)] {
        &[("level", "the level a meter reads"), ("peak", "the peak a meter reads")]
    }
    fn read(&self, r: &mut Reader, form: &Sexp, head: &str, args: &[Sexp]) -> Result<Arc<dyn Form>, ink::InkError> {
        let [name, e, parts @ ..] = args else { return Err(r.err(form, "usage: (meter name expr part...)")) };
        let head = *self.forms().iter().find(|h| **h == head).expect("one of its heads");
        Ok(Arc::new(MeterForm { name: r.name(name)?, value: r.field(e)?, parts: parts.iter().map(|p| r.name(p)).collect::<Result<_, _>>()?, head }))
    }
}

impl Form for MeterForm {
    fn name(&self) -> &str {
        &self.name
    }
    fn metrics(&self) -> Vec<&'static str> {
        vec!["level", "peak"]
    }
    fn metric_parts(&self, metric: &str) -> Vec<String> {
        if metric == "level" { self.parts.clone() } else { Vec::new() }
    }
    fn measures_all(&self) -> bool {
        self.head == "ready-meter"
    }
    fn run(&self, doc: &mut Doc, ctx: &Ctx, opts: &RunOpts) -> Result<Box<dyn Outcome>, ink::InkError> {
        RUNS.with(|r| r.borrow_mut().push(*opts));
        if self.head == "broken-meter" {
            return Err(ink::InkError::msg("the meter is broken"));
        }
        Ok(Box::new(MeterReading { value: doc.scalar(self.value, ctx), parts: self.parts.clone(), opts: *opts, jammed: self.head == "jammed-meter" }))
    }
}

impl Outcome for MeterReading {
    fn failure(&self) -> Option<String> {
        self.jammed.then(|| "the meter jammed".into())
    }
    fn metric(&self, metric: &str) -> Option<Measured> {
        self.metric_of(metric, None)
    }
    fn metric_of(&self, metric: &str, of: Option<&str>) -> Option<Measured> {
        READS.with(|r| r.borrow_mut().push((metric.to_string(), of.map(str::to_string))));
        let h = self.opts.res.unwrap_or(1.0);
        let part = match of {
            None => 0.0,
            Some(p) => (self.parts.iter().position(|q| q == p)? + 1) as f64,
        };
        let level = self.value + part + (h * h - 1.0) / 32.0;
        let value = match (metric, of) {
            ("level", _) => level,
            ("peak", None) => 10.0 * level,
            _ => return None,
        };
        Some(Measured { value: Ok(value), res: Some(h), warnings: vec![format!("{:?}", self.opts)], unbounded: None, ..Measured::none(String::new()) })
    }
}

static METERS: Registry = Registry::new(&[&Meter]);

fn view(src: &str) -> ModelView {
    let d = Doc::load_str_in(&METERS, src, "test", Path::new(ROOT), &[]).unwrap_or_else(|e| panic!("{e:?}"));
    let ctx = d.ctx(&[], 0.0).unwrap();
    ModelView::new(d, ctx)
}

fn answers(src: &str) -> Vec<(Status, String)> {
    let mut v = view(src);
    let answers = ink::claims::run_asserts(&mut v, None, false, ink::claims::ClaimOptions::default()).unwrap().asserts;
    answers.iter().map(|a| (a.check.status, format!("{:?}", a.check))).collect()
}

fn together(model: &str, claims: &[&str]) -> (Vec<Status>, usize) {
    let alone: Vec<(Status, String)> = claims.iter().flat_map(|c| answers(&format!("{model}\n{c}"))).collect();
    let before = runs().len();
    let all = answers(&format!("{model}\n{}", claims.join("\n")));
    assert_eq!(all, alone, "a claim answers otherwise beside the others than alone");
    (all.into_iter().map(|a| a.0).collect(), runs().len() - before)
}

fn ladder() -> Vec<(Option<f64>, Option<f64>)> {
    vec![(None, None), (Some(2.0), Some(1.0)), (Some(4.0), Some(1.0))]
}

fn asked(runs: &[RunOpts]) -> Vec<(Option<f64>, Option<f64>)> {
    runs.iter().map(|o| (o.res, o.split_as)).collect()
}

#[test]
fn claims_on_one_metric_run_each_grid_once() {
    let claims = ["(require under (level m < 8))", "(require over (level m > 2))", "(require low (level m < 5))"];
    let (statuses, ran) = together("(param p 3)\n(meter m (* 2 p))", &claims);
    assert_eq!(statuses, [Holds, Holds, Fails]);
    assert_eq!(ran, 3, "{:?}", runs());
    let all = runs();
    assert_eq!(asked(&all[all.len() - 3..]), ladder());
    assert_eq!(reads().len(), 4 * 3, "each claim alone, then the three together, read each grid once");
}

#[test]
fn claims_on_other_metrics_and_parts_run_a_form_that_measures_all_once() {
    let claims = ["(require whole (level m < 20))", "(require car (level m < 20 (of car)))", "(require rail (level m > 20 (of rail)))", "(require peak (peak m < 100))"];
    let (statuses, ran) = together("(param p 3)\n(ready-meter m (* 2 p) car rail)", &claims);
    assert_eq!(statuses, [Holds, Holds, Fails, Holds]);
    assert_eq!(ran, 3, "{:?}", runs());
    let all = runs();
    assert_eq!(asked(&all[all.len() - 3..]), ladder());

    let (before, read) = (runs().len(), reads().len());
    let both = format!("(param p 3)\n(meter m (* 2 p) car rail)\n{}", claims.join("\n"));
    assert_eq!(answers(&both).into_iter().map(|a| a.0).collect::<Vec<_>>(), statuses);
    assert_eq!(runs().len() - before, 4 * 3, "{:?}", runs());
    let of = |metric: &str, part: Option<&str>| (metric.to_string(), part.map(str::to_string));
    let each = [of("level", None), of("level", Some("car")), of("level", Some("rail")), of("peak", None)];
    assert_eq!(reads()[read..], each.iter().flat_map(|e| std::iter::repeat_n(e.clone(), 3)).collect::<Vec<_>>());
}

fn level(form: &str, of: Option<&str>) -> FormMetric {
    FormMetric { package: "meter", form: form.into(), metric: "level", shape: None, of: of.map(str::to_string) }
}

#[test]
fn a_reading_is_kept_by_every_option_of_its_run() {
    let mut v = view("(param p 3)\n(meter m (* 2 p))");
    let base = RunOpts::default();
    let each = [
        base,
        RunOpts { res: Some(2.0), ..base },
        RunOpts { res: Some(0.0), ..base },
        RunOpts { res: Some(-0.0), ..base },
        RunOpts { tol: 1e-6, ..base },
        RunOpts { accuracy: Some(0.01), ..base },
        RunOpts { split_as: Some(1.0), ..base },
        RunOpts { res: Some(2.0), split_as: Some(1.0), ..base },
        RunOpts { both_ways: true, ..base },
    ];
    let said = |v: &mut ModelView, opts: RunOpts| v.measure(&level("m", None), opts).unwrap().warnings;
    for (k, opts) in each.iter().enumerate() {
        assert_eq!(said(&mut v, *opts), [format!("{opts:?}")]);
        assert_eq!(runs().len(), k + 1, "{opts:?} was answered by a run asked otherwise");
    }
    for opts in each.iter().rev().chain(&each) {
        assert_eq!(said(&mut v, *opts), [format!("{opts:?}")]);
    }
    assert_eq!(runs().len(), each.len(), "a reading kept was run again");
}

#[test]
fn a_reading_is_of_the_scope_its_run_was_in() {
    let mut v = view("(param p 3)\n(meter still (* 2 p))\n(meter moving (+ p (/ t 1s)))");
    let read = |v: &mut ModelView, form: &str| v.measure(&level(form, None), RunOpts::default()).unwrap().value.unwrap();
    assert_eq!((read(&mut v, "still"), read(&mut v, "still"), runs().len()), (6.0, 6.0, 1));

    let mut at = v.ctx.clone();
    at.params[0] = 5.0;
    assert_eq!(v.at_point(at.clone(), |v| (read(v, "still"), read(v, "still"))), (10.0, 10.0));
    assert_eq!(runs().len(), 2);
    assert_eq!((read(&mut v, "still"), runs().len()), (6.0, 2));
    assert_eq!((v.at_point(at, |v| read(v, "still")), runs().len()), (10.0, 3));

    assert_eq!((read(&mut v, "moving"), runs().len()), (3.0, 4));
    v.set_moment(2.0).unwrap();
    assert_eq!((read(&mut v, "moving"), read(&mut v, "moving"), runs().len()), (5.0, 5.0, 5));
    assert_eq!((read(&mut v, "still"), runs().len()), (6.0, 5));
    v.set_moment(0.0).unwrap();
    assert_eq!((read(&mut v, "moving"), runs().len()), (3.0, 6));

    v.set_param_spans(&[]).unwrap();
    assert_eq!((read(&mut v, "still"), runs().len()), (6.0, 7));
}

#[test]
fn a_failed_run_answers_alike_however_often_it_is_asked() {
    let claims = ["(require under (level m < 8))", "(require over (level m > 2))", "(require low (level m < 5))"];
    let (statuses, ran) = together("(param p 3)\n(jammed-meter m (* 2 p))", &claims);
    assert_eq!((statuses, ran), (vec![Unknown, Unknown, Unknown], 1));
    let mut v = view("(param p 3)\n(jammed-meter m (* 2 p))");
    assert_eq!(v.measure(&level("m", None), RunOpts::default()).unwrap().value, Err("the meter jammed".to_string()));

    let (statuses, ran) = together("(param p 3)\n(broken-meter m (* 2 p))", &claims);
    assert_eq!((statuses, ran), (vec![Unknown, Unknown, Unknown], 3));

    let mut v = view("(param p 3)\n(meter m (* 2 p) car)");
    let before = runs().len();
    for _ in 0..2 {
        let e = v.measure(&level("m", Some("rail")), RunOpts::default()).expect_err("no part rail");
        assert_eq!(e.message, "'m' gave no 'level' of 'rail'");
    }
    assert_eq!(v.measure(&level("m", Some("car")), RunOpts::default()).unwrap().value, Ok(7.0));
    assert_eq!(runs().len() - before, 1);
}
