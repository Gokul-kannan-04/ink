//! The study plug: `max-stress on P` (von Mises, MPa) and
//! `max-displacement on P` (mm) for each instance under the target whose
//! shape is a static elastic study's, solved by ink-fem as `ink solve` does.
//!
//! A value is the study's own cells checked on cells twice and four times
//! as coarse (`ink_lang::claims::ladder`); its band is that grid error plus
//! the solver's fitted read error. A fact is open, with no number, where
//! the solver says its number is not the part's, or where the study reads
//! a ranged param. `Studies` takes a part's studies as its load cases and
//! gives the worst, open where any case is.

use ink_claims::{About, Claims, Fact, Strength, Tool, Unavailable, Unsettled, Verdict};
use ink_lang::view::ModelView;
use ink_lang::{FormMetric, Outcome, RunOpts, claims, command};
use ink_sim::{SolvedStudy, Study, StudyPhysics};
use std::cell::{Cell, OnceCell, RefCell};
use std::collections::HashMap;

const OFFERS: [(&str, &str); 2] = [("max-stress", "MPa"), ("max-displacement", "mm")];

pub struct Studied<'a> {
    view: &'a RefCell<ModelView>,
    study: String,
    places: Vec<String>,
    left_out: Vec<String>,
    ranged: Vec<String>,
    run: OnceCell<Result<SolvedStudy, String>>,
    runs: Cell<usize>,
    found: RefCell<HashMap<&'static str, Fact>>,
}

impl<'a> Studied<'a> {
    /// The plug for `study` (the file's only one where None) on the parts
    /// under `target`. Solves nothing until a fact is asked for.
    pub fn new(shared: &'a RefCell<ModelView>, study: Option<&str>, target: &str) -> Result<Studied<'a>, String> {
        let view = &mut *shared.borrow_mut();
        let name = view.doc.picked::<Study>("study", study).map_err(|e| e.message)?.name.clone();
        let (shape, left_out) = {
            let st = view.doc.form::<Study>(&name).expect("picked");
            if !matches!(st.physics, StudyPhysics::Elastic { .. }) || st.modes.is_some() || st.transient.is_some() {
                return Err(format!("study '{name}' is not a static elastic study: it has no peak stress or deflection under loads"));
            }
            let others: Vec<String> = view.doc.forms::<Study>().filter(|o| o.shape == st.shape && o.name != st.name).map(|o| format!("'{}'", o.name)).collect();
            (st.shape, if others.is_empty() { vec![] } else { vec![format!("the other studies of this shape: {}", others.join(", "))] })
        };
        let places: Vec<String> = view.doc.items(target)?.into_iter().filter(|item| item.shape == shape).map(|item| item.label).collect();
        if places.is_empty() {
            return Err(format!("study '{name}' is of no part placed under {target}"));
        }
        let ranged = view.doc.params_read(&ink_sim::study_inputs(&view.doc, &name)).into_iter().filter(|&k| view.ctx.p_spans.get(k as u32).is_some());
        let ranged = ranged.map(|k| format!("'{}'", view.doc.params[k].name)).collect();
        Ok(Studied { view: shared, study: name, places, left_out, ranged, run: OnceCell::new(), runs: Cell::new(0), found: RefCell::default() })
    }

    /// Solves started on the study's own cells.
    pub fn runs(&self) -> usize {
        self.runs.get()
    }

    fn run(&self) -> &Result<SolvedStudy, String> {
        self.run.get_or_init(|| {
            self.runs.set(self.runs.get() + 1);
            let view = &mut *self.view.borrow_mut();
            command::solved(view).map_err(|e| e.message)?;
            let inputs = view.doc.form_inputs(view.doc.ext_form(Some("sim"), &self.study).expect("picked"));
            view.want(&inputs).map_err(|e| e.message)?;
            let ctx = match view.at_worst(Some("sim"), &self.study).map_err(|e| e.message)? {
                Some(_) if view.motion.or(view.doc.t_span).is_some() => {
                    return Err(format!(
                        "study '{0}' is loaded from the model over a motion, and this fact would be of one moment of it. Ask the study itself, which answers for every \
                         moment: (require NAME (max-stress {0} < LIMIT)), (require NAME (max-displacement {0} < LIMIT))",
                        self.study
                    ));
                }
                Some((ctx, _)) => ctx,
                None => view.ctx.clone(),
            };
            SolvedStudy::run(&mut view.doc, &ctx, &self.study, &RunOpts::default()).map_err(|e| e.message)
        })
    }

    /// The fact about `what`, less its place.
    fn fact(&self, what: &'static str, unit: &str) -> Fact {
        let mut fact = Fact { unit: unit.into(), from: format!("ink solve --study {}", self.study), ..Fact::default() };
        let open = |mut fact: Fact, why, note: String| {
            (fact.held, fact.notes) = (Some(why), vec![note]);
            fact
        };
        let (outside, undecided) = (Verdict::NotAvailable(Unavailable::Outside), Verdict::NotSettled(Unsettled::Undecided));
        let run = match self.run() {
            Ok(run) => run,
            Err(why) => return open(fact, outside, why.clone()),
        };
        let Some(mut read) = run.metric(what) else { return open(fact, outside, format!("the solve has no {what}")) };
        let mut grid = (0.0, String::new());
        if read.value.is_ok() && read.unseen.is_none() {
            let metric = FormMetric { package: "sim", form: self.study.clone(), metric: what, shape: None, of: None };
            match claims::ladder(&mut self.view.borrow_mut(), &metric, None, &read) {
                Ok(ladder) => {
                    let ((error, how), [_, x2, x4], [_, h2, h4]) = (ladder.error(), ladder.values, &ladder.named);
                    grid =
                        (error, format!("its grid error about {} {unit} ({how}: {} on cells of {h2}, {} on cells of {h4})", claims::sig(error), claims::sig(x2), claims::sig(x4)));
                    read = ladder.finest;
                }
                Err((h, why)) => {
                    return open(
                        fact,
                        undecided,
                        format!("no three grids, each twice as coarse as the last, the coarsest no coarser than four times its {h} mm, all read the part: {why}"),
                    );
                }
            }
        }
        let value = match &read.value {
            Ok(value) => *value,
            Err(why) => return open(fact, undecided, why.clone()),
        };
        if let Some(why) = &read.unseen {
            return open(fact, undecided, format!("its cells could not see the part: {why}"));
        }
        if let Some(e) = read.excluded.iter().find(|e| e.possible) {
            return open(fact, undecided, format!("{}; {}", e.what, e.decide));
        }
        let cells = match (read.res, read.finest) {
            (Some(h), Some(f)) => format!("cells of {h} mm, split to {f} mm where a feature is thin"),
            (h, _) => format!("cells of {} mm", h.unwrap_or(run.sol.h)),
        };
        // A fitted read error widens the grid band; it never replaces it.
        let fitted = read.read_error.filter(|r| !r.proven);
        let (low, high) = claims::widened(value, grid.0);
        let (under, over) = fitted.map_or((value, value), |r| r.span(value));
        (fact.value, fact.band, fact.strength) = (Some(value), Some((low - (value - under), high + (over - value))), Some(Strength::Estimated));
        fact.left_out.clone_from(&self.left_out);
        fact.left_out.extend(read.excluded.iter().map(|e| format!("{}: {} {unit} with it", e.what, claims::sig(e.value))));
        fact.notes.push(format!("a linear static finite-cell solve on {cells}"));
        fact.notes.push(grid.1);
        fact.notes.extend(fitted.map(|r| r.how.to_string()));
        fact.notes.extend(read.warnings);
        fact
    }
}

impl Tool for Studied<'_> {
    /// A stress or a deflection is a demand: a typed one is held beside the study's.
    fn measures(&self) -> Option<ink_claims::Worse> {
        Some(ink_claims::Worse::More)
    }

    fn ask(&self, about: &About, _: &mut Claims) -> Option<Fact> {
        let &(what, unit) = OFFERS.iter().find(|(what, _)| *what == about.what)?;
        if !self.places.contains(&about.on) {
            return None;
        }
        if !self.ranged.is_empty() {
            let why = format!(
                "a study is solved at one value of each param, and this one reads ranged {}: that value says nothing of the rest of the range. Ask at one value (--param NAME=V)",
                self.ranged.join(", ")
            );
            return Some(Fact {
                about: about.clone(),
                held: Some(Verdict::NotAvailable(Unavailable::Outside)),
                notes: vec![why],
                from: format!("ink solve --study {}", self.study),
                ..Fact::default()
            });
        }
        let kept = self.found.borrow().get(what).cloned();
        let fact = kept.unwrap_or_else(|| {
            let fact = self.fact(what, unit);
            self.found.borrow_mut().insert(what, fact.clone());
            fact
        });
        Some(Fact { about: about.clone(), ..fact })
    }
}

/// Every static elastic study of the parts under a target: a part's load cases.
pub struct Studies<'a>(Vec<Studied<'a>>);

impl<'a> Studies<'a> {
    pub fn new(view: &'a RefCell<ModelView>, target: &str) -> Studies<'a> {
        let names: Vec<String> = view.borrow().doc.forms::<Study>().map(|s| s.name.clone()).collect();
        let mut studies: Vec<Studied<'a>> = names.iter().filter_map(|name| Studied::new(view, Some(name), target).ok()).collect();
        studies.iter_mut().for_each(|s| s.left_out.clear());
        Studies(studies)
    }

    pub fn runs(&self) -> usize {
        self.0.iter().map(Studied::runs).sum()
    }
}

impl Tool for Studies<'_> {
    fn measures(&self) -> Option<ink_claims::Worse> {
        Some(ink_claims::Worse::More)
    }

    fn ask(&self, about: &About, claims: &mut Claims) -> Option<Fact> {
        worst(self.0.iter().filter_map(|study| study.ask(about, claims)).collect())
    }
}

/// The fact with the highest band top; but a case not known is a part not
/// known, so first any whose number is no range (it must reach `Claims`
/// beside a stated fact), then any open or numberless one.
fn worst(mut facts: Vec<Fact>) -> Option<Fact> {
    if let Some(open) = facts.iter().position(Fact::unreadable).or_else(|| facts.iter().position(|f| f.open() || f.range().is_none())) {
        return Some(facts.swap_remove(open));
    }
    let high = |f: &Fact| f.range().expect("each is a range").1;
    let worst = (0..facts.len()).max_by(|&a, &b| high(&facts[a]).total_cmp(&high(&facts[b])))?;
    let mut fact = facts.swap_remove(worst);
    if !facts.is_empty() {
        fact.notes.push(format!("the worst of its {} studies; the others: {}", facts.len() + 1, facts.iter().map(|f| f.from.as_str()).collect::<Vec<_>>().join(", ")));
        for other in facts {
            fact.left_out.extend(other.left_out.into_iter().filter(|l| !fact.left_out.contains(l)).collect::<Vec<_>>());
        }
    }
    Some(fact)
}

#[cfg(test)]
mod tests {
    use super::*;
    use ink_claims::{Design, Rule, Says, Term, about};

    struct Cases(Vec<Fact>);

    impl Tool for Cases {
        fn ask(&self, _: &About, _: &mut Claims) -> Option<Fact> {
            worst(self.0.clone())
        }
    }

    #[test]
    fn a_load_case_that_is_no_range_is_a_part_not_known() {
        let case = |value: f64, band| Fact { band, strength: Some(Strength::Estimated), ..Fact::stated(about("max-stress", "p"), value, "MPa", "a study") };
        let rule = Rule { about: about("ok", ""), says: Says::Ordered(vec![Term::Read(about("max-stress", "p")), Term::Number(5.0, "MPa".into())]), from: String::new() };
        let design = Design { facts: vec![], rules: vec![rule] };
        let held = |cases: Vec<Fact>| Claims::new(&design, &[&Cases(cases)]).answer(&about("ok", "")).held;
        let healthy = case(1.0, Some((0.9, 1.1)));
        assert_eq!(held(vec![healthy.clone(), case(8.0, Some((7.0, 9.0)))]), Some(Verdict::No));
        for bad in [case(8.0, Some((f64::NAN, 8.0))), case(8.0, Some((9.0, 8.0))), case(f64::NAN, Some((7.0, 9.0)))] {
            assert_eq!(worst(vec![healthy.clone(), bad.clone()]).map(|f| f.value.map(f64::to_bits)), Some(bad.value.map(f64::to_bits)));
            assert_eq!(held(vec![healthy.clone(), bad]), Some(Verdict::NotAvailable(Unavailable::Outside)));
        }
    }

    #[test]
    fn a_load_case_that_is_no_range_is_not_hidden_by_one_not_available() {
        struct Measured(Vec<Fact>);
        impl Tool for Measured {
            fn measures(&self) -> Option<ink_claims::Worse> {
                Some(ink_claims::Worse::More)
            }
            fn ask(&self, _: &About, _: &mut Claims) -> Option<Fact> {
                worst(self.0.clone())
            }
        }
        let stress = about("max-stress", "p");
        let unavailable = Fact { held: Some(Verdict::NotAvailable(Unavailable::Outside)), ..Fact::default() };
        let malformed = Fact { band: Some((9.0, 8.0)), strength: Some(Strength::Estimated), ..Fact::stated(stress.clone(), 8.0, "MPa", "a study") };
        let none = Fact { strength: Some(Strength::Estimated), value: None, ..Fact::stated(stress.clone(), 0.0, "MPa", "a study") };
        let design = Design { facts: vec![Fact::stated(stress.clone(), 1.0, "MPa", "p.ink:1")], rules: vec![] };
        let held = |cases: Vec<Fact>| Claims::new(&design, &[&Measured(cases)]).answer(&stress).held;
        for cases in [vec![unavailable.clone(), malformed.clone()], vec![malformed.clone(), unavailable.clone()], vec![none.clone(), malformed.clone()]] {
            assert_eq!(held(cases), Some(Verdict::NotSettled(ink_claims::Unsettled::Disagree)));
        }
        let healthy = Fact { value: Some(1.0), band: Some((0.9, 1.1)), ..malformed.clone() };
        assert_eq!(worst(vec![healthy, none.clone()]), Some(none));
    }
}
