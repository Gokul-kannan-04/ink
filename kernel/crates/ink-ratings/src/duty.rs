//! Facts of a whole motion, not of one moment (ISO 281): `mean-speed`, the time mean of |speed|; `duty-load`,
//! P = (sum P_i^p n_i dt_i / sum n_i dt_i)^(1/p), p the part's `life-exponent`; `rms-torque`, the time RMS of
//! torque. Each moment weighs its step's time (midpoint rule); a band without end at a moment that weighs
//! nothing still leaves the duty's without end. With no motion, each is the stated value at the one pose.

use ink_claims::{About, Claims, Covers, Design, Fact, Strength, Tool, Unavailable, Verdict, about};
use std::cell::RefCell;
use std::collections::HashMap;

pub const READS: [(&str, &str); 3] = [("mean-speed", "speed"), ("duty-load", "equivalent-load"), ("rms-torque", "torque")];

type At<'a> = Box<dyn Fn(usize) -> Option<Box<dyn Tool + 'a>> + 'a>;

pub struct Duty<'a> {
    design: &'a Design,
    tools: &'a [&'a dyn Tool],
    slot: usize,
    top: Option<String>,
    at: At<'a>,
    steps: Box<dyn Fn() -> Vec<f64> + 'a>,
    kept: RefCell<HashMap<About, Fact>>,
}

impl<'a> Duty<'a> {
    pub fn new(design: &'a Design, tools: &'a [&'a dyn Tool], slot: usize, top: Option<&str>, at: At<'a>, steps: Box<dyn Fn() -> Vec<f64> + 'a>) -> Duty<'a> {
        Duty { design, tools, slot, top: top.map(String::from), at, steps, kept: RefCell::default() }
    }

    fn still(&self, asked: &About, of: &About) -> Fact {
        let pose = (self.at)(0);
        let with: Vec<&dyn Tool> = self.tools[..self.slot].iter().copied().chain(pose.as_deref()).chain(self.tools[self.slot..].iter().copied()).collect();
        let mut read = Claims::new(self.design, if asked.what == "mean-speed" { &self.tools[..self.slot] } else { &with }).answer(of);
        if asked.what == "mean-speed" && read.held == Some(Verdict::NotAvailable(Unavailable::NoSource)) {
            read.held = Some(Verdict::NotAvailable(Unavailable::Outside));
            read.notes = vec![format!(
                "a life is of a duty: it needs a motion (a (t-span) the design turns over) or a stated speed ((fact speed ...) on {}). At one still pose there is none",
                of.on
            )];
        }
        let fact = Fact { about: asked.clone(), used: vec![of.clone()], ..read };
        if !fact.open() && (fact.value.is_none() || fact.unreadable()) { no_range(fact) } else { fact }
    }

    fn moving(&self, asked: &About, of: &About, steps: &[f64]) -> Fact {
        let round = Claims::new(self.design, &[]);
        let speed = about("speed", &asked.on);
        let open = |fact: &Fact, k: usize| Fact {
            about: asked.clone(),
            used: vec![of.clone()],
            notes: [vec![format!("at moment {k} of the motion")], fact.notes.clone()].concat(),
            ..fact.clone()
        };
        let (mut read, mut left_out, mut unit) = (vec![], vec![], String::new());
        for (k, step) in steps.iter().enumerate() {
            let Some(tool) = (self.at)(k) else { break };
            let with: Vec<&dyn Tool> = self.tools[..self.slot].iter().copied().chain([tool.as_ref()]).chain(self.tools[self.slot..].iter().copied()).collect();
            let mut claims = round.sharing(&with);
            // rms-torque reads no speed: its own torque stands in.
            let x = claims.answer(of);
            let n = if asked.what == "rms-torque" { x.clone() } else { claims.answer(&speed) };
            // Both stated, none read off the motion: the duty is what is stated.
            if k == 0 && x.strength.is_none() && n.strength.is_none() {
                return if !n.open() && (n.value.is_none() || n.unreadable()) { no_range(open(&n, k)) } else { self.still(asked, of) };
            }
            for fact in [&x, &n] {
                if fact.open() {
                    return open(fact, k);
                }
                if fact.value.is_none() || fact.unreadable() {
                    return no_range(open(fact, k));
                }
                left_out.extend(fact.left_out.iter().filter(|l| !left_out.contains(*l)).cloned().collect::<Vec<_>>());
            }
            let sizes = |f: &Fact| {
                f.range().map(|(low, high)| (if low <= 0.0 && high >= 0.0 { 0.0 } else { low.abs().min(high.abs()) }, low.abs().max(high.abs()))).expect("it has a value")
            };
            unit = x.unit.clone();
            read.push((x.value.expect("checked").abs(), sizes(&x), n.value.expect("checked").abs(), *step));
        }
        let time: f64 = read.iter().map(|r| r.3).sum();
        let mut fact = Fact {
            about: asked.clone(),
            unit,
            strength: Some(Strength::Estimated),
            covers: vec![("t".into(), Covers::These(read.len()))],
            left_out,
            from: "its duty over the motion".into(),
            ..Fact::default()
        };
        type Read = (f64, (f64, f64), f64, f64);
        let ((value, low, high), note) = if asked.what == "mean-speed" {
            let mean = |of: &dyn Fn(&Read) -> f64| read.iter().map(|r| weighed(of(r), r.3, |x| x)).sum::<f64>() / time;
            ((mean(&|r| r.0), mean(&|r| r.1.0), mean(&|r| r.1.1)), format!("the mean of the size of its speed over the motion's time, read at {} moments", read.len()))
        } else if asked.what == "rms-torque" {
            let rms = |of: &dyn Fn(&Read) -> f64| (read.iter().map(|r| weighed(of(r), r.3, |x| x.powi(2))).sum::<f64>() / time).sqrt();
            ((rms(&|r| r.0), rms(&|r| r.1.0), rms(&|r| r.1.1)), format!("the root of the mean of its torque squared over the motion's time, read at {} moments", read.len()))
        } else {
            let exponent = round.sharing(&self.tools[..self.slot]).answer(&about("life-exponent", &asked.on));
            let Some(p) = exponent.value.filter(|p| !exponent.open() && !exponent.unreadable() && p.is_finite() && *p > 0.0) else {
                let given = !exponent.open();
                let fact = Fact {
                    about: asked.clone(),
                    used: vec![about("life-exponent", &asked.on)],
                    notes: vec!["a duty's load is its loads' mean to its part's life exponent, which the part does not give".into()],
                    ..exponent
                };
                return if given { no_range(fact) } else { fact };
            };
            let turns_at = |r: &Read| if r.3 == 0.0 { 0.0 } else { r.2 * r.3 };
            let turns: f64 = read.iter().map(turns_at).sum();
            if turns <= 0.0 {
                fact.value = Some(read.iter().map(|r| r.1.1).fold(0.0, f64::max));
                fact.notes.push(format!("it does not turn over the motion: the greatest load of {} moments", read.len()));
                return fact;
            }
            let mean = |of: &dyn Fn(&Read) -> f64| (read.iter().map(|r| weighed(of(r), turns_at(r), |x| x.powf(p))).sum::<f64>() / turns).powf(1.0 / p);
            let note = format!("the mean of its load to the power {p} by the turns made at each of {} moments, and its root (ISO 281, a varying duty)", read.len());
            ((mean(&|r| r.0), mean(&|r| r.1.0), mean(&|r| r.1.1)), note)
        };
        if value.is_nan() || low.is_nan() || high.is_nan() || low > high {
            fact.notes.push(format!("{note}: it works out to no number"));
            return no_range(fact);
        }
        (fact.value, fact.band) = (Some(value), ((low, high) != (value, value)).then_some((low, high)));
        fact.notes.push(note);
        fact
    }
}

fn weighed(x: f64, w: f64, f: impl Fn(f64) -> f64) -> f64 {
    if w != 0.0 {
        f(x) * w
    } else if x == f64::INFINITY {
        f64::INFINITY
    } else {
        0.0
    }
}

fn no_range(fact: Fact) -> Fact {
    Fact { held: Some(Verdict::NotAvailable(Unavailable::Outside)), value: None, band: None, strength: None, unit: String::new(), ..fact }
}

impl Tool for Duty<'_> {
    fn ask(&self, asked: &About, _: &mut Claims) -> Option<Fact> {
        let (_, of) = READS.iter().find(|(what, _)| *what == asked.what)?;
        if self.top.as_ref().is_some_and(|top| asked.on != *top && !asked.on.strip_prefix(top.as_str()).is_some_and(|rest| rest.starts_with(['/', ' ']))) {
            return None;
        }
        if let Some(kept) = self.kept.borrow().get(asked) {
            return Some(kept.clone());
        }
        let of = about(of, &asked.on);
        let steps = (self.steps)();
        let fact = if steps.is_empty() { self.still(asked, &of) } else { self.moving(asked, &of, &steps) };
        self.kept.borrow_mut().insert(asked.clone(), fact.clone());
        Some(fact)
    }
}
