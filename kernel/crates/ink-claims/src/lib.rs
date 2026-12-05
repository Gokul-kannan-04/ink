use std::cell::Cell;
use std::collections::HashMap;
use std::fmt;
use std::rc::Rc;

#[derive(Clone, Debug, Default, PartialEq, Eq, Hash)]
pub struct About {
    pub what: String,
    pub on: String,
}

pub fn about(what: &str, on: &str) -> About {
    About { what: what.into(), on: on.into() }
}

impl fmt::Display for About {
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        if self.on.is_empty() { write!(f, "{}", self.what) } else { write!(f, "{} on {}", self.what, self.on) }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Verdict {
    Yes,
    No,
    NotSettled(Unsettled),
    NotAvailable(Unavailable),
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Unsettled {
    Lacks,
    Undecided,
    Straddles,
    Disagree,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Unavailable {
    NoSource,
    Outside,
    Circular,
    Empty,
    Units,
}

impl Verdict {
    pub fn open(self) -> bool {
        matches!(self, Verdict::NotSettled(_) | Verdict::NotAvailable(_))
    }
}

impl fmt::Display for Verdict {
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        f.write_str(match self {
            Verdict::Yes => "yes",
            Verdict::No => "no",
            Verdict::NotSettled(Unsettled::Lacks) => "not settled: the design lacks something",
            Verdict::NotSettled(Unsettled::Undecided) => "not settled: a source could not decide",
            Verdict::NotSettled(Unsettled::Straddles) => "not settled: the band reaches across the limit",
            Verdict::NotSettled(Unsettled::Disagree) => "not settled: sources disagree",
            Verdict::NotAvailable(Unavailable::NoSource) => "not available: nothing states it or offers it",
            Verdict::NotAvailable(Unavailable::Outside) => "not available: outside what its source covers",
            Verdict::NotAvailable(Unavailable::Circular) => "not available: it rests on itself",
            Verdict::NotAvailable(Unavailable::Empty) => "not available: it checks nothing",
            Verdict::NotAvailable(Unavailable::Units) => "not available: it compares different units",
        })
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum Strength {
    Estimated,
    ToAccuracy,
    Proven,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum Covers {
    One,
    These(usize),
    Every,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct Fact {
    pub about: About,
    pub value: Option<f64>,
    pub unit: String,
    pub held: Option<Verdict>,
    pub terms: Vec<(String, f64)>,
    pub band: Option<(f64, f64)>,
    pub strength: Option<Strength>,
    pub covers: Vec<(String, Covers)>,
    pub left_out: Vec<String>,
    pub from: String,
    pub margin: Option<f64>,
    pub used: Vec<About>,
    pub notes: Vec<String>,
}

impl Fact {
    pub fn stated(about: About, value: f64, unit: &str, from: &str) -> Fact {
        Fact { about, value: Some(value), unit: unit.into(), from: from.into(), ..Fact::default() }
    }

    pub fn open(&self) -> bool {
        self.held.is_some_and(Verdict::open)
    }

    pub fn range(&self) -> Option<(f64, f64)> {
        if self.open() || self.value.is_some_and(f64::is_nan) {
            return None;
        }
        let (low, high) = self.band.or(self.value.map(|v| (v, v)))?;
        (low <= high).then_some((low, high))
    }

    pub fn unreadable(&self) -> bool {
        !self.open() && (self.value.is_some() || self.band.is_some()) && self.range().is_none()
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct Rule {
    pub about: About,
    pub says: Says,
    pub from: String,
}

#[derive(Clone, Debug, PartialEq)]
pub enum Says {
    Ordered(Vec<Term>),
    Within(String),
    WithinBut(String, Vec<String>),
}

#[derive(Clone, Debug, PartialEq)]
pub enum Term {
    Number(f64, String),
    Read(About),
    Size(About),
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct Design {
    pub facts: Vec<Fact>,
    pub rules: Vec<Rule>,
}

pub trait Tool {
    fn ask(&self, about: &About, claims: &mut Claims) -> Option<Fact>;
    fn measures(&self) -> Option<Worse> {
        None
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Worse {
    More,
    Less,
}

struct Index<'a> {
    design: &'a Design,
    by: HashMap<&'a About, (Vec<&'a Fact>, Vec<&'a Rule>)>,
}

impl<'a> Index<'a> {
    fn new(design: &'a Design) -> Rc<Self> {
        let mut by: HashMap<&About, (Vec<&Fact>, Vec<&Rule>)> = HashMap::new();
        design.facts.iter().for_each(|f| by.entry(&f.about).or_default().0.push(f));
        design.rules.iter().for_each(|r| by.entry(&r.about).or_default().1.push(r));
        Rc::new(Index { design, by })
    }

    fn facts(&self, about: &About) -> &[&'a Fact] {
        self.by.get(about).map_or(&[], |(facts, _)| facts)
    }

    fn rules(&self, about: &About) -> &[&'a Rule] {
        self.by.get(about).map_or(&[], |(_, rules)| rules)
    }
}

pub struct Claims<'a> {
    index: Rc<Index<'a>>,
    tools: &'a [&'a dyn Tool],
    found: HashMap<About, Vec<Fact>>,
    finding: Vec<About>,
    circle: usize,
    replies: HashMap<(usize, About), (Option<Fact>, usize)>,
    gave: HashMap<About, usize>,
    moved: usize,
    weighing: bool,
    contended: bool,
}

impl<'a> Claims<'a> {
    pub fn new(design: &'a Design, tools: &'a [&'a dyn Tool]) -> Self {
        Self::indexed(Index::new(design), tools)
    }

    pub fn sharing<'b>(&self, tools: &'b [&'b dyn Tool]) -> Claims<'b>
    where
        'a: 'b,
    {
        Claims::indexed(Rc::clone(&self.index), tools)
    }

    fn indexed(index: Rc<Index<'a>>, tools: &'a [&'a dyn Tool]) -> Self {
        Claims {
            index,
            tools,
            found: HashMap::new(),
            finding: vec![],
            circle: usize::MAX,
            replies: HashMap::new(),
            gave: HashMap::new(),
            moved: 0,
            weighing: false,
            contended: false,
        }
    }

    pub fn answer(&mut self, about: &About) -> Fact {
        let sources = self.sources(about);
        if differ(&sources) {
            let mut notes: Vec<String> = sources.iter().map(|s| format!("{}: {}", if s.from.is_empty() { "a source" } else { &s.from }, said(s))).collect();
            notes.extend(sources.iter().flat_map(|s| s.notes.iter().filter(|n| n.starts_with("the model works out ")).cloned()));
            return Fact { about: about.clone(), held: Some(Verdict::NotSettled(Unsettled::Disagree)), notes, ..Fact::default() };
        }
        let mut fact = sources[0].clone();
        sources[1..].iter().for_each(|s| weaken(&mut fact, s));
        fact
    }

    pub fn sources(&mut self, about: &About) -> Vec<Fact> {
        if let Some(found) = self.found.get(about) {
            return found.clone();
        }
        let open = |why| vec![Fact { about: about.clone(), held: Some(Verdict::NotAvailable(why)), ..Fact::default() }];
        if let Some(outer) = self.finding.iter().position(|a| a == about) {
            self.circle = self.circle.min(outer);
            return open(Unavailable::Circular);
        }
        self.finding.push(about.clone());
        let (index, moved) = (Rc::clone(&self.index), self.moved);
        let mut found: Vec<Fact> = index.facts(about).iter().map(|f| (*f).clone()).collect();
        if !found.is_empty() {
            self.beside(about, &mut found);
        }
        if found.is_empty() {
            found = index.rules(about).iter().map(|r| self.work(r)).collect();
        }
        if found.is_empty() {
            for i in self.gave.get(about).copied().unwrap_or(0)..self.tools.len() {
                match self.reply(i, about) {
                    Some(fact) if !fact.open() && !fact.unreadable() => {
                        found = vec![fact];
                        self.gave.insert(about.clone(), i);
                        break;
                    }
                    Some(fact) if found.is_empty() => found.push(fact),
                    _ => {}
                }
            }
        }
        if found.is_empty() {
            found = open(Unavailable::NoSource);
        }
        // A yes or number resting on an open fact is open for its reason. A no stands, and a name nothing
        // states or offers (an old answer's inputs) is no fact here.
        let unknown = Verdict::NotAvailable(Unavailable::NoSource);
        for fact in found.iter_mut().filter(|f| f.held == Some(Verdict::Yes) || (f.held.is_none() && f.value.is_some())) {
            if let Some(why) = fact.used.clone().iter().find_map(|used| self.answer(used).held.filter(|v| v.open() && *v != unknown)) {
                (fact.held, fact.value, fact.band, fact.strength) = (Some(why), None, None, None);
                fact.unit.clear();
            }
        }
        self.finding.pop();
        // Not cached: what may rest on an outer fact's circular stand-in, or on a fact that moved to a later tool.
        match self.circle.cmp(&self.finding.len()) {
            std::cmp::Ordering::Less => return found,
            std::cmp::Ordering::Equal => self.circle = usize::MAX,
            std::cmp::Ordering::Greater => {}
        }
        if self.moved == moved {
            self.found.insert(about.clone(), found.clone());
        }
        found
    }

    /// A typed number never makes an answer better than the model's (`Tool::measures`): stated at or past the
    /// model's worst it stands; short of its best they disagree; inside its band, the band widens toward the worse.
    fn beside(&mut self, about: &About, found: &mut Vec<Fact>) {
        if differ(found) {
            return;
        }
        self.weighing = true;
        let measuring: Vec<(usize, Worse)> = (0..self.tools.len()).filter_map(|i| Some((i, self.tools[i].measures()?))).collect();
        let (mut model, mut unreadable) = (None, None);
        for (i, worse) in measuring {
            match self.reply(i, about).filter(|f| !f.open() && (f.value.is_some() || f.band.is_some()) && f.unit == found[0].unit) {
                Some(fact) if fact.unreadable() => {
                    unreadable.get_or_insert(fact);
                }
                Some(fact) => {
                    model = Some((fact, worse));
                    break;
                }
                None => {}
            }
        }
        self.weighing = false;
        let Some((mut model, worse)) = model else {
            if let Some(mut fact) = unreadable {
                fact.notes.push("the model works out a number that is no range: an end, or the number, is not a number, or its low is above its high".into());
                found.push(fact);
                self.contended = true;
            }
            return;
        };
        let sizes = |f: &Fact| f.range().map(size);
        let (least, most) = sizes(&model).expect("a range");
        let (mut short, mut inside, mut reach, mut wary) = (false, vec![], if worse == Worse::More { most } else { least }, if worse == Worse::More { least } else { most });
        for stated in found.iter() {
            let Some((low, high)) = sizes(stated) else { continue };
            let (room, lacks) = match worse {
                Worse::More => (low >= most * (1.0 - 1e-9), high < least * (1.0 - 1e-9)),
                Worse::Less => (high <= least * (1.0 + 1e-9), low > most * (1.0 + 1e-9)),
            };
            short |= lacks;
            if !room && !lacks {
                (reach, wary) = if worse == Worse::More { (reach.max(high), wary.max(low)) } else { (reach.min(low), wary.min(high)) };
                inside.push(format!("stated as {} ({}): inside what the model works out, which a typed number does not narrow", said(stated), stated.from));
            }
        }
        if short {
            let (more, less) = if worse == Worse::More { ("more", "less") } else { ("less", "more") };
            model.notes.push(format!("the model works out {more} than is stated: state no {less} than it, or leave the fact out to be answered from the model"));
            found.push(model);
            self.contended = true;
        } else if !inside.is_empty() {
            let (low, high) = model.range().expect("it has sizes");
            let (near, far) = if worse == Worse::More { (wary, reach) } else { (reach, wary) };
            let band = if least == 0.0 && near == 0.0 {
                (if low.abs() > high.abs() { -far } else { low }, if low.abs() > high.abs() { high } else { far })
            } else if high.abs() >= low.abs() {
                (high.signum() * near, high.signum() * far)
            } else {
                (low.signum() * far, low.signum() * near)
            };
            if band != (low, high) || model.band.is_some() {
                model.band = Some(band);
                model.value = model.value.map(|v| v.clamp(band.0, band.1));
            }
            model.notes.extend(inside);
            *found = vec![model];
            self.contended = true;
        }
    }

    pub fn stated(&self, about: &About) -> Vec<&Fact> {
        self.index.facts(about).to_vec()
    }

    pub fn weighing(&self) -> bool {
        self.weighing
    }

    fn reply(&mut self, i: usize, about: &About) -> Option<Fact> {
        let key = (i, about.clone());
        if let Some((reply, at)) = self.replies.get(&key)
            && (*at == self.moved || reply.as_ref().is_none_or(|f| f.used.is_empty()))
        {
            return reply.clone();
        }
        let at = self.moved;
        let reply = self.tools[i].ask(about, self);
        // Not cached while it may rest on a circular stand-in.
        if self.circle >= self.finding.len() {
            self.replies.insert(key, (reply.clone(), at));
        }
        reply
    }

    fn work(&mut self, rule: &Rule) -> Fact {
        loop {
            let moved = self.moved;
            let fact = match &rule.says {
                Says::Ordered(terms) => {
                    let read: Vec<Option<Fact>> = terms.iter().map(|t| reads(t).map(|a| self.answer(a))).collect();
                    let fact = ordered(rule, terms, &read);
                    // Too close to call on a tool's fact: the next tool that settles one of them gives it.
                    if moved == self.moved && fact.held == Some(Verdict::NotSettled(Unsettled::Straddles)) {
                        terms.iter().filter_map(reads).any(|a| self.next_tool(a, &mut vec![]));
                    }
                    fact
                }
                Says::Within(path) => self.within(rule, path, &[]),
                Says::WithinBut(path, but) => self.within(rule, path, but),
            };
            if moved == self.moved {
                return fact;
            }
        }
    }

    fn within(&mut self, rule: &Rule, path: &str, but: &[String]) -> Fact {
        let at = |on: &str, path: &str| on == path || on.strip_prefix(path).is_some_and(|rest| rest.starts_with('/'));
        let under = |on: &str| at(on, path) && !but.iter().any(|left| at(on, left));
        let design = self.index.design;
        let answers: Vec<Fact> = design.rules.iter().map(|r| &r.about).filter(|a| under(&a.on) && **a != rule.about).map(|a| self.answer(a)).collect();
        let held: Vec<Verdict> = answers.iter().map(|a| a.held.unwrap_or(Verdict::NotAvailable(Unavailable::Outside))).collect();
        // A no is decided by its strongest failing rating; a yes needs all of them.
        let fails = answers.iter().filter(|a| a.held == Some(Verdict::No)).max_by_key(|a| rank(a.strength));
        let mut fact = resting(&rule.about, &rule.from, fails.map_or(&answers[..], std::slice::from_ref).iter());
        fact.used = answers.iter().map(|a| a.about.clone()).collect();
        let first = |want: fn(&Verdict) -> bool| held.iter().copied().find(want);
        let none = held.is_empty().then_some(Verdict::NotAvailable(Unavailable::Empty));
        settle(&mut fact, none.or(first(|v| *v == Verdict::No)).or(first(|v| v.open())).unwrap_or(Verdict::Yes));
        fact
    }

    fn rests_on(&self, a: &About, on: &About, seen: &mut Vec<About>) -> bool {
        a == on
            || (!seen.contains(a) && {
                seen.push(a.clone());
                self.found.get(a).into_iter().flatten().flat_map(|f| &f.used).any(|u| self.rests_on(u, on, seen))
            })
    }

    fn next_tool(&mut self, about: &About, seen: &mut Vec<About>) -> bool {
        if seen.contains(about) {
            return false;
        }
        seen.push(about.clone());
        let used: Vec<About> = self.found.get(about).into_iter().flatten().flat_map(|f| f.used.clone()).collect();
        for i in self.gave.get(about).map_or(self.tools.len(), |i| i + 1)..self.tools.len() {
            if self.reply(i, about).is_some_and(|f| !f.open() && !f.unreadable() && !f.used.iter().any(|u| self.rests_on(u, about, &mut vec![]))) {
                self.gave.insert(about.clone(), i);
                self.moved += 1;
                self.found.clear();
                if let Some(kept) = self.replies.get_mut(&(i, about.clone())) {
                    kept.1 = self.moved;
                }
                return true;
            }
        }
        used.iter().any(|u| self.next_tool(u, seen))
    }
}

struct Case<'a>(&'a dyn Tool, &'a str, Cell<bool>);

impl Tool for Case<'_> {
    fn measures(&self) -> Option<Worse> {
        self.0.measures()
    }

    fn ask(&self, about: &About, claims: &mut Claims) -> Option<Fact> {
        let mut fact = self.0.ask(about, claims)?;
        if !claims.weighing() && !fact.open() {
            self.2.set(true);
        }
        fact.covers.retain(|(variable, _)| variable != self.1);
        Some(fact)
    }
}

pub fn over<'t>(design: &Design, asked: &About, variable: &str, tools: &[&dyn Tool], slot: usize, at: &dyn Fn(usize) -> Option<Box<dyn Tool + 't>>) -> (Fact, usize) {
    let index = Index::new(design);
    let mut answers: Vec<Fact> = vec![];
    let mut gave = false;
    for case in 0.. {
        let Some(tool) = at(case) else { break };
        let case = Case(tool.as_ref(), variable, Cell::new(false));
        let with: Vec<&dyn Tool> = tools[..slot].iter().copied().chain([&case as &dyn Tool]).chain(tools[slot..].iter().copied()).collect();
        let mut claims = Claims::indexed(Rc::clone(&index), &with);
        answers.push(claims.answer(asked));
        gave |= case.2.get() || claims.contended;
    }
    if !gave {
        return (answers.into_iter().next().unwrap_or_else(|| Claims::indexed(index, tools).answer(asked)), 0);
    }
    // Worst first: a no, then open, then the rest; in each, no margin before the least.
    let badness = |f: &Fact| {
        let rank = match f.held {
            Some(Verdict::No) => 0,
            Some(v) if v.open() => 1,
            _ => 2,
        };
        (rank, f.margin.is_some())
    };
    let room = |f: &Fact| f.margin.unwrap_or(0.0);
    let worst =
        (0..answers.len()).min_by(|&a, &b| badness(&answers[a]).cmp(&badness(&answers[b])).then(room(&answers[a]).total_cmp(&room(&answers[b])))).expect("a case gave a fact");
    let mut fact = answers[worst].clone();
    if let Some(room) = fact.margin.filter(|_| answers.len() > 1 && fact.held == Some(Verdict::Yes)) {
        fact.notes.push(format!(
            "shown at the one of the {} values of {variable} that leaves the least room, {}, from the top of what is asked to the bottom of its limit, their bands counted: \
             a larger demand elsewhere has more room under its limit there",
            answers.len(),
            (room * 1e3).round() / 1e3
        ));
        let first = |f: &Fact| f.terms.first().map(|(name, value)| (name.clone(), value.abs()));
        let most = answers.iter().filter_map(first).max_by(|a, b| a.1.total_cmp(&b.1));
        if let (Some((name, most)), Some((_, here))) = (most, first(&fact))
            && most > here
        {
            fact.notes.push(format!("the largest {name} at any of them is {}, in the unit shown below", (most * 1e3).round() / 1e3));
        }
    }
    answers.iter().for_each(|other| weaken(&mut fact, other));
    if fact.open() {
        fact.strength = None;
    }
    let cases = if answers.len() == 1 { Covers::One } else { Covers::These(answers.len()) };
    let others = fact.covers.iter().find(|(v, _)| v == variable).map(|(_, covers)| *covers);
    fact.covers.retain(|(v, _)| v != variable);
    fact.covers.push((variable.into(), others.map_or(cases, |others| others.min(cases))));
    (fact, worst)
}

fn reads(t: &Term) -> Option<&About> {
    if let Term::Read(a) | Term::Size(a) = t { Some(a) } else { None }
}

/// The least and most a range's number can be, without its sign.
fn size((low, high): (f64, f64)) -> (f64, f64) {
    (if low <= 0.0 && high >= 0.0 { 0.0 } else { low.abs().min(high.abs()) }, low.abs().max(high.abs()))
}

/// Whether sources differ in what they say: yes or no, value, unit or band.
fn differ(facts: &[Fact]) -> bool {
    fn says(f: &Fact) -> (Option<Verdict>, Option<f64>, &str, Option<(f64, f64)>) {
        (f.held, f.value, &f.unit, f.band)
    }
    facts[1..].iter().any(|f| says(f) != says(&facts[0]))
}

/// Weakest first: an estimate, a stated number (none), proven to an accuracy, proven.
fn rank(strength: Option<Strength>) -> u8 {
    strength.map_or(1, |s| [0, 2, 3][s as usize])
}

/// Equal within four ULPs (what unit conversion rounds away); finite same-sign floats order by their bits.
pub fn same(a: f64, b: f64) -> bool {
    a == b || (a.is_finite() && b.is_finite() && (a > 0.0) == (b > 0.0) && a != 0.0 && b != 0.0 && a.to_bits().abs_diff(b.to_bits()) <= 4)
}

pub fn resting<'f>(about: &About, from: &str, facts: impl Iterator<Item = &'f Fact>) -> Fact {
    let mut fact = Fact { about: about.clone(), from: from.into(), strength: Some(Strength::Proven), ..Fact::default() };
    for f in facts {
        fact.used.push(f.about.clone());
        weaken(&mut fact, f);
    }
    fact
}

fn said(fact: &Fact) -> String {
    let unit = if fact.unit.is_empty() { String::new() } else { format!(" {}", fact.unit) };
    let number = |x: f64| ((x * 1e3).round() / 1e3).to_string();
    match (fact.held.filter(|v| v.open()), fact.value, fact.band) {
        (Some(why), ..) => why.to_string(),
        (None, Some(value), Some((low, high))) if number(low) != number(value) || number(high) != number(value) => {
            format!("{}{unit}, between {} and {}{unit}", number(value), number(low), number(high))
        }
        (None, Some(value), _) => format!("{}{unit}", number(value)),
        (None, None, _) => fact.held.map_or("nothing".to_string(), |v| v.to_string()),
    }
}

fn weaken(fact: &mut Fact, other: &Fact) {
    if rank(other.strength) < rank(fact.strength) {
        fact.strength = other.strength;
    }
    for (var, covers) in &other.covers {
        match fact.covers.iter_mut().find(|(v, _)| v == var) {
            Some((_, ours)) => *ours = (*ours).min(*covers),
            None => fact.covers.push((var.clone(), *covers)),
        }
    }
    if other.left_out.is_empty() || other.left_out == fact.left_out {
        return;
    }
    let ours: std::collections::HashSet<&str> = fact.left_out.iter().map(String::as_str).collect();
    let new: Vec<String> = other.left_out.iter().filter(|l| !ours.contains(l.as_str())).cloned().collect();
    fact.left_out.extend(new);
}

fn settle(fact: &mut Fact, held: Verdict) {
    fact.held = Some(held);
    if held.open() {
        fact.strength = None;
    }
}

fn ordered(rule: &Rule, terms: &[Term], read: &[Option<Fact>]) -> Fact {
    let mut fact = resting(&rule.about, &rule.from, read.iter().flatten());
    let (mut ranges, mut units) = (vec![], vec![]);
    for (term, read) in terms.iter().zip(read) {
        let range = match (term, read) {
            (Term::Number(n, unit), _) => {
                units.push(unit);
                Some((*n, *n))
            }
            (Term::Read(a) | Term::Size(a), Some(f)) => {
                fact.terms.extend(f.value.map(|v| (a.to_string(), v)));
                units.push(&f.unit);
                f.range().map(|range| if matches!(term, Term::Size(_)) { size(range) } else { range })
            }
            _ => None,
        };
        let Some(range) = range else {
            settle(&mut fact, read.as_ref().and_then(|f| f.held).filter(|v| v.open()).unwrap_or(Verdict::NotAvailable(Unavailable::Outside)));
            return fact;
        };
        ranges.push(range);
    }
    if ranges.len() >= 2 && units.windows(2).all(|w| w[0] == w[1]) {
        let rooms: Vec<f64> = ranges.windows(2).map(|w| if w[1].0 == w[0].1 { 0.0 } else { w[1].0 - w[0].1 }).collect();
        fact.margin = rooms.iter().copied().min_by(f64::total_cmp).filter(|_| rooms.iter().all(|room| !room.is_nan()));
    }
    let held = if ranges.len() < 2 {
        Verdict::NotAvailable(Unavailable::Empty)
    } else if units.windows(2).any(|w| w[0] != w[1]) {
        Verdict::NotAvailable(Unavailable::Units)
    } else if ranges.windows(2).any(|w| w[0].0 > w[1].1 && !same(w[0].0, w[1].1)) {
        Verdict::No
    } else if ranges.windows(2).all(|w| w[0].1 <= w[1].0 || same(w[0].1, w[1].0)) {
        Verdict::Yes
    } else {
        Verdict::NotSettled(Unsettled::Straddles)
    };
    settle(&mut fact, held);
    fact
}
