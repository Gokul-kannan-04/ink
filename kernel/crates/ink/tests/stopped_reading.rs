//! Separate binary because `ink::stop` sets a process-wide deadline.

use ink::eval::Ctx;
use ink::lang::view::ModelView;
use ink::lang::{Doc, Form, FormMetric, Measured, Outcome, Package, Reader, Registry, RunOpts};
use ink::sexp::Sexp;
use std::path::Path;
use std::sync::Arc;
use std::sync::atomic::{AtomicUsize, Ordering};

static RUNS: AtomicUsize = AtomicUsize::new(0);

struct Timer;
struct TimerForm(String, bool);
struct Timed(f64);

impl Package for Timer {
    fn name(&self) -> &'static str {
        "timer"
    }
    fn forms(&self) -> &'static [&'static str] {
        &["timer", "ready-timer"]
    }
    fn metrics(&self) -> &'static [(&'static str, &'static str)] {
        &[("cells", "the cells a timer ran on"), ("twice", "twice those")]
    }
    fn read(&self, r: &mut Reader, form: &Sexp, head: &str, args: &[Sexp]) -> Result<Arc<dyn Form>, ink::InkError> {
        let [name] = args else { return Err(r.err(form, "usage: (timer name)")) };
        Ok(Arc::new(TimerForm(r.name(name)?, head == "ready-timer")))
    }
}

impl Form for TimerForm {
    fn name(&self) -> &str {
        &self.0
    }
    fn metrics(&self) -> Vec<&'static str> {
        vec!["cells", "twice"]
    }
    fn measures_all(&self) -> bool {
        self.1
    }
    fn run(&self, _doc: &mut Doc, _ctx: &Ctx, opts: &RunOpts) -> Result<Box<dyn Outcome>, ink::InkError> {
        RUNS.fetch_add(1, Ordering::Relaxed);
        let h = opts.res.unwrap_or(1.0);
        if h == 2.0 {
            ink::stop::at(1.0);
        }
        Ok(Box::new(Timed(h)))
    }
}

impl Outcome for Timed {
    fn metric(&self, metric: &str) -> Option<Measured> {
        let value = match metric {
            "cells" => self.0,
            "twice" => 2.0 * self.0,
            _ => return None,
        };
        Some(Measured { value: Ok(value), res: Some(self.0), ..Measured::none(String::new()) })
    }
}

#[test]
fn a_reading_past_the_time_limit_is_not_kept() {
    static TIMERS: Registry = Registry::new(&[&Timer]);
    ink::stop::at(4e9);
    let in_flight = ink::stop::Limit::current();
    let (_, stopped) = ink::stop::within(0.0, || assert!(ink::stop::reached()));
    assert!(stopped && !ink::stop::reached());
    assert!(in_flight.reached());
    assert!(!ink::stop::Limit::current().reached());
    let d = Doc::load_str_in(&TIMERS, "(timer own)\n(ready-timer ready)", "test", Path::new(env!("CARGO_MANIFEST_DIR")), &[]).unwrap_or_else(|e| panic!("{e:?}"));
    let ctx = d.ctx(&[], 0.0).unwrap();
    let mut v = ModelView::new(d, ctx);
    let mut read = |form: &str, metric: &'static str, h: f64| {
        let m = FormMetric { package: "timer", form: form.into(), metric, shape: None, of: None };
        let value = v.measure(&m, RunOpts { res: Some(h), ..RunOpts::default() }).unwrap().value;
        (value, RUNS.load(Ordering::Relaxed))
    };
    assert_eq!(read("own", "cells", 1.0), (Ok(1.0), 1));
    assert_eq!(read("own", "cells", 1.0), (Ok(1.0), 1));
    assert_eq!(read("own", "cells", 2.0), (Ok(2.0), 2));
    assert!(ink::stop::reached());
    assert_eq!(read("own", "cells", 4.0), (Ok(4.0), 3));
    assert_eq!(read("own", "cells", 2.0), (Ok(2.0), 4));
    assert_eq!(read("own", "cells", 4.0), (Ok(4.0), 5));
    assert_eq!(read("own", "cells", 1.0), (Ok(1.0), 5));
    assert_eq!(read("ready", "cells", 1.0), (Ok(1.0), 6));
    assert_eq!(read("ready", "cells", 4.0), (Ok(4.0), 7));
    assert_eq!(read("ready", "twice", 1.0), (Ok(2.0), 8));
}
