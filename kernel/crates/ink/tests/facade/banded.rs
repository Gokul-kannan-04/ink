use ink::claims::Status::{self, *};
use ink::claims::{AssertReport, ClaimOptions, Evidence, run_asserts};
use ink::eval::Ctx;
use ink::lang::view::ModelView;
use ink::lang::{Band, Doc, Excluded, Form, Measured, Outcome, Package, Reader, Registry, RunOpts};
use ink::sexp::Sexp;
use std::path::Path;
use std::sync::Arc;

const ROOT: &str = env!("CARGO_MANIFEST_DIR");

struct Gauge {
    grid: bool,
    peak: bool,
}
struct GaugeForm(String, u32, bool, bool);
struct Reading(f64, Option<f64>, bool);

impl Package for Gauge {
    fn name(&self) -> &'static str {
        "gauge"
    }
    fn forms(&self) -> &'static [&'static str] {
        &["gauge"]
    }
    fn metrics(&self) -> &'static [(&'static str, &'static str)] {
        &[("reading", "the value a gauge reads")]
    }
    fn read(&self, r: &mut Reader, form: &Sexp, _head: &str, args: &[Sexp]) -> Result<Arc<dyn Form>, ink::InkError> {
        let [name, e] = args else { return Err(r.err(form, "usage: (gauge name expr)")) };
        Ok(Arc::new(GaugeForm(r.name(name)?, r.field(e)?, self.grid, self.peak)))
    }
}

impl Form for GaugeForm {
    fn name(&self) -> &str {
        &self.0
    }
    fn metrics(&self) -> Vec<&'static str> {
        vec!["reading"]
    }
    fn run(&self, doc: &mut Doc, ctx: &Ctx, opts: &RunOpts) -> Result<Box<dyn Outcome>, ink::InkError> {
        let h = self.2.then(|| opts.res.unwrap_or(1.0));
        Ok(Box::new(Reading(doc.scalar(self.1, ctx) + h.map_or(0.0, |h| (h - 1.0) / 2.0), h, self.3)))
    }
}

impl Outcome for Reading {
    fn metric(&self, m: &str) -> Option<Measured> {
        let excluded = if self.2 {
            vec![Excluded { possible: false, key: "peak", value: 9.0, at: None, what: "a peak it leaves out".into(), decide: "count the peak".into(), singular: false }]
        } else {
            Vec::new()
        };
        (m == "reading").then(|| Measured {
            value: Ok(self.0),
            res: self.1,
            excluded,
            unbounded: None,
            band: Some(Band { low: self.0 - 1.0, high: self.0 + 1.0, parts: vec![("placement".into(), 1.0)], basis: "a test's".into(), narrows: Vec::new() }),
            ..Measured::none(String::new())
        })
    }
}

fn run(src: &str, registry: &'static Registry) -> AssertReport {
    let d = Doc::load_str_in(registry, src, "test", Path::new(ROOT), &[]).unwrap_or_else(|e| panic!("{e:?}"));
    let ctx = d.ctx(&[], 0.0).unwrap();
    let mut v = ModelView::new(d, ctx);
    run_asserts(&mut v, None, false, ClaimOptions::default()).unwrap()
}

fn statuses(src: &str, registry: &'static Registry) -> Vec<Status> {
    run(src, registry).asserts.into_iter().map(|a| a.check.status).collect()
}

#[test]
fn a_band_decides_a_metric_with_no_grid() {
    static GAUGES: Registry = Registry::new(&[&Gauge { grid: false, peak: false }]);
    let src =
        "(param p 3)\n(gauge g (* 2 p))\n(require under (reading g < 8))\n(require near (reading g < 6.5))\n(require over (reading g > 8))\n(require above (reading g > 6.5))";
    assert_eq!(statuses(src, &GAUGES), [Holds, Unknown, Fails, Unknown]);
}

#[test]
fn a_part_left_out_wins_over_a_band() {
    static GAUGES: Registry = Registry::new(&[&Gauge { grid: true, peak: true }]);
    let src =
        "(param p 3)\n(gauge g (* 2 p))\n(require under (reading g < 8))\n(require near (reading g < 7.5))\n(require over (reading g > 8))\n(require above (reading g > 7.5))";
    assert_eq!(statuses(src, &GAUGES), [Unknown, Unknown, Unknown, Unknown]);
}

struct Fin {
    seen: bool,
}
struct FinForm(String, u32, bool);
struct FinReading(f64, Option<f64>);

impl Package for Fin {
    fn name(&self) -> &'static str {
        "fin"
    }
    fn forms(&self) -> &'static [&'static str] {
        &["fin"]
    }
    fn metrics(&self) -> &'static [(&'static str, &'static str)] {
        &[("tip", "a fin's tip displacement")]
    }
    fn read(&self, r: &mut Reader, form: &Sexp, _head: &str, args: &[Sexp]) -> Result<Arc<dyn Form>, ink::InkError> {
        let [name, e] = args else { return Err(r.err(form, "usage: (fin name expr)")) };
        Ok(Arc::new(FinForm(r.name(name)?, r.field(e)?, self.seen)))
    }
}

impl Form for FinForm {
    fn name(&self) -> &str {
        &self.0
    }
    fn metrics(&self) -> Vec<&'static str> {
        vec!["tip"]
    }
    fn run(&self, doc: &mut Doc, ctx: &Ctx, opts: &RunOpts) -> Result<Box<dyn Outcome>, ink::InkError> {
        let h = opts.res.unwrap_or(1.0);
        Ok(Box::new(match self.2 {
            true => FinReading(doc.scalar(self.1, ctx) + h - 1.0, Some(h)),
            false => FinReading(doc.scalar(self.1, ctx), None),
        }))
    }
}

impl Outcome for FinReading {
    fn metric(&self, m: &str) -> Option<Measured> {
        (m == "tip").then(|| Measured {
            value: Ok(self.0),
            res: Some(self.1.unwrap_or(1.0)),
            unseen: self.1.is_none().then(|| "a feature thinner than two of its cells".into()),
            unbounded: None,
            ..Measured::none(String::new())
        })
    }
}

#[test]
fn a_grid_that_cannot_see_the_part_decides_neither_way() {
    static FINS: Registry = Registry::new(&[&Fin { seen: false }]);
    let src = "(param p 3e-10)\n(fin f p)\n(require stiff (tip f < 0.0013))\n(require moves (tip f > 0.0013))";
    for (name, status, why, how) in reasons(src, &FINS) {
        assert_eq!(status, Unknown, "{name}");
        assert!(why.contains("cannot see the part") && how.starts_with("refine"), "{name}: {why}; {how}");
    }
}

fn reasons(src: &str, registry: &'static Registry) -> Vec<(String, Status, String, String)> {
    run(src, registry)
        .asserts
        .into_iter()
        .map(|a| {
            let (why, how) = match &a.check.evidence {
                Evidence::Metric { undecided: Some((why, how)), .. } => (why.clone(), how.clone()),
                _ => Default::default(),
            };
            (a.name, a.check.status, why, how)
        })
        .collect()
}

#[test]
fn a_fail_within_its_grid_error_is_unknown_as_a_hold_is() {
    static FINS: Registry = Registry::new(&[&Fin { seen: true }]);
    let src = "(param p 3)\n(fin f p)\n(require under (tip f < 3.5))\n(require over (tip f > 3.5))\n(require far (tip f > 10))";
    let got: Vec<_> = reasons(src, &FINS).into_iter().map(|(name, status, why, _)| (name, status, why.contains("grid error"))).collect();
    assert_eq!(got, [("under".into(), Unknown, true), ("over".into(), Unknown, true), ("far".into(), Fails, false)]);
}

struct Peak;
struct PeakForm(String);
struct PeakReading;

impl Package for Peak {
    fn name(&self) -> &'static str {
        "peak"
    }
    fn forms(&self) -> &'static [&'static str] {
        &["peak"]
    }
    fn metrics(&self) -> &'static [(&'static str, &'static str)] {
        &[("stress", "a peak stress")]
    }
    fn read(&self, r: &mut Reader, form: &Sexp, _head: &str, args: &[Sexp]) -> Result<Arc<dyn Form>, ink::InkError> {
        let [name] = args else { return Err(r.err(form, "usage: (peak name)")) };
        Ok(Arc::new(PeakForm(r.name(name)?)))
    }
}

impl Form for PeakForm {
    fn name(&self) -> &str {
        &self.0
    }
    fn metrics(&self) -> Vec<&'static str> {
        vec!["stress"]
    }
    fn run(&self, _doc: &mut Doc, _ctx: &Ctx, _opts: &RunOpts) -> Result<Box<dyn Outcome>, ink::InkError> {
        Ok(Box::new(PeakReading))
    }
}

impl Outcome for PeakReading {
    fn metric(&self, m: &str) -> Option<Measured> {
        (m == "stress").then(|| Measured {
            value: Ok(10.0),
            excluded: vec![Excluded {
                possible: false,
                key: "support",
                value: 10.5,
                at: None,
                what: "a support's peak".into(),
                decide: "model the support".into(),
                singular: true,
            }],
            unbounded: None,
            read_error: Some(ink::lang::ReadError { below: Some(0.08), above: Some(0.04), proven: false, how: "a test's" }),
            ..Measured::none(String::new())
        })
    }
}

#[test]
fn a_part_left_out_is_counted_within_the_read_s_error() {
    static PEAKS: Registry = Registry::new(&[&Peak]);
    let src = "(peak p)\n(require near (stress p < 10.6))\n(require far (stress p < 12))";
    let got: Vec<_> = reasons(src, &PEAKS).into_iter().map(|(n, s, why, _)| (n, s, why.contains("leaves out a support's peak"))).collect();
    assert_eq!(got, [("near".into(), Unknown, true), ("far".into(), Holds, false)]);
}

struct Dial {
    own: bool,
    finest: Option<f64>,
}
struct DialForm(String, u32, Option<f64>);
struct DialReading(f64, f64, Option<f64>);

impl Package for Dial {
    fn name(&self) -> &'static str {
        "dial"
    }
    fn forms(&self) -> &'static [&'static str] {
        &["dial"]
    }
    fn metrics(&self) -> &'static [(&'static str, &'static str)] {
        &[("level", "the value a dial reads")]
    }
    fn metric_grid_error(&self, _metric: &str, grids: [&Measured; 3]) -> Option<(f64, &'static str)> {
        assert!(self.finest.is_none(), "metric_grid_error called on incomparable grids");
        let [x, x2, _] = grids.map(|g| g.value.clone().expect("a grid's value"));
        self.own.then(|| (1.25 * (x - x2).abs(), "a dial's own rule"))
    }
    fn read(&self, r: &mut Reader, form: &Sexp, _head: &str, args: &[Sexp]) -> Result<Arc<dyn Form>, ink::InkError> {
        let [name, e] = args else { return Err(r.err(form, "usage: (dial name expr)")) };
        Ok(Arc::new(DialForm(r.name(name)?, r.field(e)?, self.finest)))
    }
}

impl Form for DialForm {
    fn name(&self) -> &str {
        &self.0
    }
    fn metrics(&self) -> Vec<&'static str> {
        vec!["level"]
    }
    fn run(&self, doc: &mut Doc, ctx: &Ctx, opts: &RunOpts) -> Result<Box<dyn Outcome>, ink::InkError> {
        let h = opts.res.unwrap_or(1.0);
        Ok(Box::new(DialReading(doc.scalar(self.1, ctx) + (h.powi(3) - 1.0) / 7.0, h, self.2)))
    }
}

impl Outcome for DialReading {
    fn metric(&self, m: &str) -> Option<Measured> {
        (m == "level").then(|| Measured { value: Ok(self.0), res: Some(self.1), finest: self.2, unbounded: None, ..Measured::none(String::new()) })
    }
}

fn grid_errors(src: &str, registry: &'static Registry) -> Vec<(Status, Option<(f64, &'static str)>)> {
    run(src, registry)
        .asserts
        .into_iter()
        .map(|a| match a.check.evidence {
            Evidence::Metric { grid_error, .. } => (a.check.status, grid_error),
            _ => (a.check.status, None),
        })
        .collect()
}

#[test]
fn a_package_reads_its_grids_by_its_own_rule_only_where_it_says_so() {
    static KERNELS: Registry = Registry::new(&[&Dial { own: false, finest: None }]);
    static OWN: Registry = Registry::new(&[&Dial { own: true, finest: None }]);
    static FLAT: Registry = Registry::new(&[&Dial { own: true, finest: Some(0.5) }]);
    let src = "(param p 3)\n(dial d p)\n(require under (level d < 6))";
    assert_eq!(grid_errors(src, &KERNELS), [(Unknown, Some((27.0, "three grids converging faster than their elements can")))]);
    assert_eq!(grid_errors(src, &OWN), [(Holds, Some((1.25, "a dial's own rule")))]);
    assert_eq!(grid_errors(src, &FLAT), [(Unknown, None)]);
    let got = reasons(src, &FLAT);
    assert!(got[0].2.contains("not each at least twice the last"), "{got:?}");
}
