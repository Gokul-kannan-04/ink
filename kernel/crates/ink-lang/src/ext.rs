use super::*;
use ink_core::interval::I;
use std::any::Any;
use std::sync::Arc;

pub const CORE_FORMS: &[&str] = &["import", "param", "members", "def", "fn", "body", "assembly", "require", "t-span"];

#[derive(Clone, Debug)]
pub struct UncheckedClaim {
    pub name: String,
    pub file: Rc<str>,
    pub line: u32,
    pub reason: &'static str,
    pub claim: &'static str,
    pub declared_at: Option<String>,
}

impl Doc {
    fn placed_optional_limits(&self, assembly: &Assembly, path: &str, claims: &mut Vec<UncheckedClaim>) {
        if let Some(entries) = self.dropped_limits.get(&assembly.name) {
            for (instance, limit) in entries {
                claims.push(UncheckedClaim { name: format!("{}:{path}/{instance}", limit.name), ..limit.clone() });
            }
        }
        for i in &assembly.instances {
            if let Some(child) = self.assembly(&i.child) {
                self.placed_optional_limits(child, &format!("{path}/{}", i.name), claims);
            }
        }
    }

    pub fn unchecked_claims(&mut self) -> R<Vec<UncheckedClaim>> {
        let mut claims = Vec::new();
        if !self.dropped_limits.is_empty()
            && let Some(root) = self.assembly("root")
        {
            self.placed_optional_limits(root, "root", &mut claims);
        }
        for package in self.registry.packages {
            claims.extend(package.unchecked_claims(self)?);
        }
        if !claims.is_empty() {
            let mut names: HashSet<&str> = self.asserts.iter().map(|a| a.name.as_str()).collect();
            for claim in &claims {
                if !names.insert(&claim.name) {
                    return Err(InkError { file: claim.file.to_string(), line: claim.line, ..InkError::msg(format!("requirement '{}' already exists", claim.name)) });
                }
            }
        }
        Ok(claims)
    }
}

pub trait Package: Sync {
    fn name(&self) -> &'static str;
    fn forms(&self) -> &'static [&'static str];
    /// The code behind this package's forms and hooks, its crate's `code()`
    /// (ink-core's build/code.rs), for a cache of what loading a document
    /// gives (`Registry::code`). None: not known, and that cache keys on the
    /// whole program.
    fn code(&self) -> Option<u128> {
        None
    }
    fn metrics(&self) -> &'static [(&'static str, &'static str)] {
        &[]
    }
    fn metric_quantity(&self, _metric: &str) -> Option<Quantity> {
        None
    }
    fn exclusions(&self) -> &'static [(&'static str, &'static str)] {
        &[]
    }
    fn shape_metrics(&self) -> &'static [&'static str] {
        &[]
    }
    fn shape_accuracy(&self, _metric: &str) -> bool {
        false
    }
    fn plane_metric(&self, _metric: &str) -> bool {
        false
    }
    fn rigid_metric(&self, _metric: &str) -> bool {
        false
    }
    fn shape_metric(&self, _v: &mut crate::view::ModelView, metric: &str, _f: NodeId, _res: Option<f64>, _accuracy: f64) -> Result<Measured, InkError> {
        Err(InkError::msg(format!("'{metric}' is no metric of a shape")))
    }
    fn metric_order(&self, _metric: &str) -> f64 {
        2.0
    }
    fn metric_grid_error(&self, _metric: &str, _grids: [&Measured; 3]) -> Option<(f64, &'static str)> {
        None
    }
    fn read(&self, r: &mut Reader, form: &Sexp, head: &str, args: &[Sexp]) -> R<Arc<dyn Form>>;
    fn finish(&self, _r: &mut Reader) -> R<()> {
        Ok(())
    }
    fn values(&self) -> &'static [&'static str] {
        &[]
    }
    fn value(&self, r: &mut Reader, e: &Sexp, head: &str, _args: &[Sexp]) -> R<Value> {
        Err(r.err(e, format!("'{head}' gives no value")))
    }
    fn clauses(&self) -> &'static [&'static str] {
        &[]
    }
    fn joint_clauses(&self) -> &'static [&'static str] {
        &[]
    }
    fn relation_clauses(&self) -> &'static [&'static str] {
        &[]
    }
    fn clause(&self, r: &mut Reader, c: &Sexp, head: &str, _args: &[Sexp]) -> R<Arc<dyn Any + Send + Sync>> {
        Err(r.err(c, format!("'{head}' is no clause of {}", self.name())))
    }
    fn commands(&self) -> &'static [crate::command::Command] {
        &[]
    }
    fn check_command(&self, _cmd: &str, _a: &crate::command::Args) -> R<()> {
        Ok(())
    }
    fn unchecked_claims(&self, _doc: &mut Doc) -> R<Vec<UncheckedClaim>> {
        Ok(Vec::new())
    }
    fn check(&self, _s: &mut crate::view::ModelView) -> serde_json::Map<String, serde_json::Value> {
        serde_json::Map::new()
    }
}

pub trait Form: Any + Send + Sync {
    fn name(&self) -> &str;
    fn results(&self) -> Vec<ResultSpec> {
        Vec::new()
    }
    fn metrics(&self) -> Vec<&'static str> {
        Vec::new()
    }
    fn metric_parts(&self, _metric: &str) -> Vec<String> {
        Vec::new()
    }
    fn metric_whole(&self, _metric: &str) -> bool {
        true
    }
    fn measures_all(&self) -> bool {
        false
    }
    fn unavailable(&self, _metric: &str) -> Option<String> {
        None
    }
    fn clock(&self) -> Option<(f64, f64)> {
        None
    }
    fn worst_reads(&self) -> Vec<(String, Vec<NodeId>)> {
        Vec::new()
    }
    fn linear_in_worst(&self, _metric: &str) -> Option<bool> {
        None
    }
    fn run_each(&self, doc: &mut Doc, at: &[(Ctx, RunOpts)]) -> R<Vec<Box<dyn Outcome>>> {
        at.iter().map(|(ctx, opts)| self.run(doc, ctx, opts)).collect()
    }
    fn of_sums(&self, _outcomes: &[&dyn Outcome], _weights: &[Vec<f64>], _metric: &str) -> Option<Vec<Measured>> {
        None
    }
    fn steady_besides(&self, _doc: &mut Doc, _at: &[Ctx], _opts: &RunOpts) -> Result<(), String> {
        Ok(())
    }
    fn besides_worst(&self) -> bool {
        true
    }
    fn unavailable_in(&self, _doc: &Doc, _ctx: &Ctx, metric: &str) -> Option<String> {
        self.unavailable(metric)
    }
    fn provider(&self, _doc: &Doc) -> Option<Arc<dyn ParamProvider>> {
        None
    }
    fn integration_inputs(&self) -> &[NodeId] {
        &[]
    }

    fn integrated_on(&self, _field: NodeId, _span: (f64, f64)) -> Option<Result<(), String>> {
        None
    }

    fn integrated_coordinate(&self) -> Option<NodeId> {
        None
    }

    fn run(&self, _doc: &mut Doc, _ctx: &Ctx, _opts: &RunOpts) -> R<Box<dyn Outcome>> {
        Err(InkError::msg(format!("'{}' has nothing to run", self.name())))
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct ProvidedParam {
    pub param: usize,
    pub range: I,
    pub(crate) allocation: Option<Arc<materials::Allocation>>,
}

pub trait ParamProvider: Send + Sync {
    fn name(&self) -> &str;
    fn owns(&self) -> &[usize];
    fn uses_t(&self) -> bool;
    fn provide(&self, params: &mut [f64], t: f64) -> Result<Option<String>, Refused>;
    fn over_ranged(&self, _params: &[f64], _t: f64, _ranged: &[(usize, (f64, f64))]) -> Option<Result<(f64, (f64, f64)), Refused>> {
        None
    }
    fn provide_with_bounds(&self, params: &mut [f64], t: f64, _inputs: &[ProvidedParam], _bounds: &mut Vec<ProvidedParam>) -> Result<Option<String>, Refused> {
        self.provide(params, t)
    }
    fn refusal(&self, params: &[f64], t: f64) -> Option<Refused> {
        self.provide(&mut params.to_vec(), t).err()
    }
    fn feasibility(&self, params: &[f64], t: f64, _inputs: Option<&[ProvidedParam]>) -> Result<Option<String>, Refused> {
        self.refusal(params, t).map_or(Ok(None), Err)
    }
    fn on_demand(&self) -> bool {
        false
    }
    fn warm_starts(&self) -> bool {
        true
    }
    fn reads(&self) -> Option<Vec<usize>> {
        None
    }
    fn steps(&self, _params: &[f64], _span: (f64, f64)) -> Option<Result<Steps, Refused>> {
        None
    }
    fn band(&self, _params: &[f64], _t: f64, _span: Option<(f64, f64)>) -> Option<(Vec<f64>, Vec<f64>)> {
        None
    }
    fn error(&self, _params: &[f64], _t: f64) -> Option<Vec<f64>> {
        None
    }
    fn note(&self) -> Option<String> {
        None
    }
}

#[derive(Clone, Debug)]
pub struct Steps {
    pub ends: Vec<f64>,
    pub unchecked: Vec<(f64, f64)>,
    pub loose: Vec<(f64, f64)>,
    pub basis: String,
}

#[derive(Clone, Default)]
pub struct Providers(pub Vec<Arc<dyn ParamProvider>>);

impl Providers {
    pub fn owned(&self) -> impl Iterator<Item = usize> + '_ {
        self.0.iter().flat_map(|p| p.owns().iter().copied())
    }

    pub fn owner(&self, k: usize) -> Option<&dyn ParamProvider> {
        self.0.iter().find(|p| p.owns().contains(&k)).map(|p| p.as_ref())
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RunOpts {
    pub res: Option<f64>,
    pub tol: f64,
    pub accuracy: Option<f64>,
    pub split_as: Option<f64>,
    pub both_ways: bool,
}

impl Default for RunOpts {
    fn default() -> Self {
        RunOpts { res: None, tol: 1e-8, accuracy: None, split_as: None, both_ways: false }
    }
}

impl RunOpts {
    pub(crate) fn bits(&self) -> RunBits {
        let RunOpts { res, tol, accuracy, split_as, both_ways } = *self;
        (res.map(f64::to_bits), tol.to_bits(), accuracy.map(f64::to_bits), split_as.map(f64::to_bits), both_ways)
    }
}

pub(crate) type RunBits = (Option<u64>, u64, Option<u64>, Option<u64>, bool);

pub trait Outcome {
    fn as_any(&self) -> Option<&dyn Any> {
        None
    }
    fn failure(&self) -> Option<String> {
        None
    }
    fn samples(&self, _result: &str) -> Option<Samples> {
        None
    }
    fn undecided(&self, _result: &str) -> Option<String> {
        None
    }
    fn field(&self, result: &str) -> Option<crate::grid::GridData> {
        let s = self.samples(result)?;
        Some(crate::results::sampled_result(s.values, s.dims, s.origin, s.h, 0.0))
    }
    fn mode(&self, _k: usize) -> Result<(Box<dyn Outcome>, String), String> {
        Err("it has no modes".into())
    }
    fn metric(&self, _metric: &str) -> Option<Measured> {
        None
    }
    fn metric_of(&self, metric: &str, of: Option<&str>) -> Option<Measured> {
        match of {
            None => self.metric(metric),
            Some(_) => None,
        }
    }
    fn adjoint(&self, _metric: &str) -> Option<Adjoint<'_>> {
        None
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ResultSpec {
    pub name: &'static str,
    pub unit: &'static str,
    pub vector: Option<[&'static str; 3]>,
    pub shape: bool,
}

impl ResultSpec {
    pub const fn scalar(name: &'static str, unit: &'static str) -> Self {
        ResultSpec { name, unit, vector: None, shape: false }
    }
}

#[derive(Clone, Debug)]
pub struct Samples {
    pub origin: V3,
    pub h: f64,
    pub dims: [usize; 3],
    pub values: Vec<f32>,
    pub cover: Vec<f32>,
}

#[derive(Clone, Debug)]
pub struct Measured {
    pub value: Result<f64, String>,
    pub at: Option<V3>,
    pub res: Option<f64>,
    pub finest: Option<f64>,
    pub warnings: Vec<String>,
    pub excluded: Vec<Excluded>,
    pub unseen: Option<String>,
    pub unseen_finer: bool,
    pub resolves: f64,
    pub unbounded: Option<String>,
    pub extent: Option<f64>,
    pub read_error: Option<ReadError>,
    pub proven: bool,
    pub held: Option<crate::claims::Held>,
    pub band: Option<Band>,
}

pub const NOT_CLASSIFIED: &str = "nothing has shown that it cannot grow without bound as the cells shrink";

impl Measured {
    pub fn none(why: String) -> Measured {
        Measured {
            value: Err(why),
            at: None,
            res: None,
            finest: None,
            warnings: Vec::new(),
            excluded: Vec::new(),
            unseen: None,
            unseen_finer: true,
            resolves: 0.0,
            unbounded: Some(NOT_CLASSIFIED.to_string()),
            extent: None,
            read_error: None,
            proven: false,
            held: None,
            band: None,
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ReadError {
    pub below: Option<f64>,
    pub above: Option<f64>,
    pub proven: bool,
    pub how: &'static str,
}

impl ReadError {
    pub fn span(&self, x: f64) -> (f64, f64) {
        if !x.is_finite() {
            return (x, x);
        }
        let by = |r: Option<f64>| r.map_or(f64::INFINITY, |r| if r == 0.0 { 0.0 } else { r * x.abs() });
        (x - by(self.below), x + by(self.above))
    }
}

#[derive(Clone, Debug)]
pub struct Band {
    pub low: f64,
    pub high: f64,
    pub parts: Vec<(String, f64)>,
    pub basis: String,
    pub narrows: Vec<(String, String)>,
}

impl Band {
    pub fn dominant(&self) -> Option<&str> {
        self.parts.iter().max_by(|a, b| a.1.total_cmp(&b.1)).map(|p| p.0.as_str())
    }
}

#[derive(Clone, Debug)]
pub struct Excluded {
    pub possible: bool,
    pub key: &'static str,
    pub value: f64,
    pub at: Option<V3>,
    pub what: String,
    pub decide: String,
    pub singular: bool,
}

pub struct Adjoint<'a> {
    pub shape: NodeId,
    pub weight: Box<dyn Fn(V3) -> f64 + Sync + 'a>,
    pub uncovered: Vec<NodeId>,
}

#[derive(Clone, Debug)]
pub struct FormMetric {
    pub package: &'static str,
    pub form: String,
    pub metric: &'static str,
    pub shape: Option<NodeId>,
    pub of: Option<String>,
}

impl FormMetric {
    pub fn of_clause(&self) -> String {
        self.of.as_ref().map_or(String::new(), |p| format!(" (of {p})"))
    }

    pub(crate) fn linear_in_worst(&self, form: &dyn Form) -> Option<bool> {
        if self.of.is_some() { None } else { form.linear_in_worst(self.metric) }
    }

    pub fn said(&self) -> String {
        match &self.of {
            Some(p) => format!("'{}' of '{p}'", self.metric),
            None => format!("'{}'", self.metric),
        }
    }
}

pub struct Registry {
    pub packages: &'static [&'static dyn Package],
}

impl Registry {
    pub const fn new(packages: &'static [&'static dyn Package]) -> Registry {
        Registry { packages }
    }

    pub fn package(&self, head: &str) -> Option<(&'static dyn Package, &'static str)> {
        self.owner(head, |p| p.forms())
    }

    pub fn clause(&self, head: &str) -> Option<(&'static dyn Package, &'static str)> {
        self.owner(head, |p| p.clauses())
    }

    pub fn joint_clause(&self, head: &str) -> Option<(&'static dyn Package, &'static str)> {
        self.owner(head, |p| p.joint_clauses())
    }

    pub fn relation_clause(&self, head: &str) -> Option<(&'static dyn Package, &'static str)> {
        self.owner(head, |p| p.relation_clauses())
    }

    fn owner(&self, head: &str, heads: impl Fn(&dyn Package) -> &'static [&'static str]) -> Option<(&'static dyn Package, &'static str)> {
        self.packages.iter().find_map(|p| heads(*p).iter().find(|h| **h == head).map(|h| (*p, *h)))
    }

    pub fn value(&self, head: &str) -> Option<(&'static dyn Package, &'static str)> {
        self.owner(head, |p| p.values())
    }

    /// What loading a document here runs: the language's code and each
    /// package's, in order. None where a package does not say its own.
    pub fn code(&self) -> Option<u128> {
        let mut fp = ink_core::graph::Fingerprint::default();
        fp.key(crate::code());
        for p in self.packages {
            fp.str(p.name()).key(p.code()?);
        }
        Some(fp.value())
    }

    pub fn heads(&self) -> impl Iterator<Item = &'static str> + '_ {
        self.packages.iter().flat_map(|p| p.forms().iter().copied())
    }

    pub fn metric(&self, head: &str) -> Option<(&'static dyn Package, &'static str)> {
        self.packages.iter().find_map(|p| p.metrics().iter().find(|m| m.0 == head).map(|m| (*p, m.0)))
    }

    pub fn metric_quantity(&self, head: &str) -> Option<Quantity> {
        self.metric(head).and_then(|(p, m)| p.metric_quantity(m))
    }

    pub fn shape_accuracy(&self, head: &str) -> bool {
        self.metric(head).is_some_and(|(p, m)| p.shape_accuracy(m))
    }

    pub fn plane_metric(&self, head: &str) -> bool {
        self.metric(head).is_some_and(|(p, m)| p.plane_metric(m))
    }

    pub fn rigid_metric(&self, head: &str) -> bool {
        self.metric(head).is_some_and(|(p, m)| p.rigid_metric(m))
    }

    pub fn exclusions(&self, head: &str) -> &'static [(&'static str, &'static str)] {
        self.metric(head).map_or(&[], |(p, _)| p.exclusions())
    }

    pub fn metrics(&self) -> String {
        self.packages.iter().flat_map(|p| p.metrics().iter().map(|m| m.0)).collect::<Vec<_>>().join(" ")
    }

    pub fn command(&self, name: &str) -> Option<&'static crate::command::Command> {
        self.commands().find(|c| c.name == name)
    }

    pub fn commands(&self) -> impl Iterator<Item = &'static crate::command::Command> + '_ {
        self.packages.iter().flat_map(|p| p.commands().iter())
    }

    pub fn check_command(&self, a: &crate::command::Args) -> R<()> {
        if let Some(p) = self.packages.iter().find(|p| p.commands().iter().any(|c| c.name == a.cmd)) {
            p.check_command(&a.cmd, a)?;
        }
        Ok(())
    }

    pub fn top_forms(&self) -> String {
        CORE_FORMS.iter().copied().chain(self.heads()).collect::<Vec<_>>().join(", ")
    }
}

#[derive(Clone, Debug)]
pub struct Solve {
    pub ext: usize,
    pub owns: Vec<usize>,
    pub reads: Vec<usize>,
    pub on_t: bool,
    pub on_demand: bool,
    pub warm_starts: bool,
}

impl Solve {
    fn input_key(&self, params: &[f64], t: f64) -> Vec<u64> {
        let moment = self.on_t.then_some(t.to_bits());
        let guesses = if self.warm_starts { &self.owns[..] } else { &[] };
        moment.into_iter().chain(self.reads.iter().chain(guesses).map(|&k| params[k].to_bits())).collect()
    }
}

fn solve_order(solves: &[(&[usize], &[usize])]) -> Result<Vec<usize>, Vec<usize>> {
    let n = solves.len();
    let after: Vec<Vec<usize>> = (0..n).map(|i| (0..n).filter(|&j| j != i && solves[i].1.iter().any(|k| solves[j].0.contains(k))).collect()).collect();
    let mut placed = vec![false; n];
    let mut order = Vec::with_capacity(n);
    while order.len() < n {
        match (0..n).find(|&i| !placed[i] && after[i].iter().all(|&j| placed[j])) {
            Some(i) => {
                placed[i] = true;
                order.push(i);
            }
            None => {
                let mut path = vec![(0..n).find(|&i| !placed[i]).expect("one left")];
                loop {
                    let last = *path.last().expect("not empty");
                    let j = *after[last].iter().find(|&&j| !placed[j]).expect("reads one left");
                    if let Some(at) = path.iter().position(|&p| p == j) {
                        return Err(path.split_off(at));
                    }
                    path.push(j);
                }
            }
        }
    }
    Ok(order)
}

pub struct ExtForm {
    pub package: &'static str,
    pub head: &'static str,
    pub name: String,
    pub form: Arc<dyn Form>,
    pub reads: Reads,
    pub file: Rc<str>,
    pub scope: Scope,
    pub line: u32,
    pub col: u32,
}

impl ExtForm {
    pub(crate) fn downcast<T: Form>(&self) -> Option<&T> {
        (self.form.as_ref() as &dyn Any).downcast_ref::<T>()
    }

    fn said(&self) -> String {
        format!("{} '{}'", self.head, self.form.name())
    }
}

#[derive(Clone, Debug, Default)]
pub struct Reads {
    pub fields: Vec<NodeId>,
    pub own_clock: Vec<NodeId>,
    pub worst: Vec<NodeId>,
    pub forms: Vec<usize>,
}

pub(super) struct Provided {
    inputs: Vec<u64>,
    input_bounds: Option<Vec<ProvidedParam>>,
    values: Vec<f64>,
    bounds: Vec<ProvidedParam>,
    pub(super) unsettled: Option<String>,
}

impl Doc {
    pub fn provide_one(&self, i: usize, params: &mut [f64], t: f64) -> Result<(), Refused> {
        let s = &self.solves[i];
        if let Some(guard) = crate::estimate::Estimate::of(&self.ext[s.ext]).filter(|_| s.on_t)
            && let Some(clock) = self.guard_clock(i)
        {
            let (a, b) = clock?;
            for span in [(t, t), (a, b)] {
                let mut over = Ctx { t_span: Some(span), ..Ctx::new(ink_core::eval::span_mid(span), params.to_vec()) };
                guard.provide_over(&mut over).map_err(|why| match span == (t, t) {
                    true => Refused::from(why),
                    false => Refused::from(crate::estimate::not_over(&why, (a, b))),
                })?;
            }
            params[s.owns[0]] = 0.0;
            return Ok(());
        }
        let inputs = s.input_key(params, t);
        let input_bounds = self.measurement_inputs(i, params, t);
        if let Some(last) = self.provided.borrow().get(&s.ext)
            && last.inputs == inputs
            && last.input_bounds == input_bounds
        {
            for (&k, &v) in s.owns.iter().zip(&last.values) {
                params[k] = v;
            }
            return Ok(());
        }
        let mut bounds = Vec::new();
        let unsettled = self.follow().provide_with_bounds(i, params, t, input_bounds.as_deref().unwrap_or_default(), &mut bounds)?;
        if input_bounds.is_none() {
            bounds.clear();
        }
        let values = s.owns.iter().map(|&k| params[k]).collect();
        self.provided.borrow_mut().insert(s.ext, Provided { inputs, input_bounds, values, bounds, unsettled });
        Ok(())
    }

    pub(crate) fn guard_clock(&self, i: usize) -> Option<Result<(f64, f64), Refused>> {
        let mut clocks: Vec<(f64, f64)> = Vec::new();
        for e in &self.ext {
            if !e.reads.own_clock.is_empty() && self.solves_under(&self.params_read(&e.reads.own_clock)).contains(&i) {
                match e.form.clock() {
                    Some(c) => clocks.push(c),
                    None => return Some(Err(Refused::from(format!("{} '{}' reads it on its own clock and says no times: its condition is not shown there", e.head, e.name)))),
                }
            }
        }
        clocks.into_iter().reduce(|a, b| (a.0.min(b.0), a.1.max(b.1))).map(Ok)
    }

    pub(crate) fn measurement_inputs(&self, i: usize, params: &[f64], t: f64) -> Option<Vec<ProvidedParam>> {
        let s = &self.solves[i];
        if self.ext[s.ext].package != "mass" {
            return None;
        }
        if !self.g.grids.is_empty() && !self.g.sources(&self.form_inputs(&self.ext[s.ext])).is_empty() {
            return None;
        }
        self.bounds_for_reads(&s.reads, params, t, None)
    }

    fn bounds_for_reads(&self, reads: &[usize], params: &[f64], t: f64, scope: Option<&Ctx>) -> Option<Vec<ProvidedParam>> {
        let cache = self.provided.borrow();
        let mut known = HashMap::new();
        for i in self.solves_under(reads) {
            let s = &self.solves[i];
            if scope.is_some_and(|c| (s.on_t && c.t_span.is_some()) || s.reads.iter().chain(&s.owns).any(|&k| c.p_spans.get(k as u32).is_some())) {
                return None;
            }
            let last = cache.get(&s.ext)?;
            if last.inputs != s.input_key(params, t) || last.input_bounds.as_ref()?.iter().ne(s.reads.iter().filter_map(|k| known.get(k).copied())) {
                return None;
            }
            for &k in &s.owns {
                known.insert(k, last.bounds.iter().find(|b| b.param == k)?);
            }
        }
        Some(reads.iter().filter_map(|k| known.get(k).copied().cloned()).collect())
    }

    pub fn provided_bounds(&self, field: NodeId, ctx: &Ctx) -> Option<I> {
        let graph::Node::Var(Var::Param(k)) = self.g.nodes[field as usize] else { return None };
        self.bounds_for_reads(&[k as usize], &ctx.params, ctx.t, Some(ctx))?.first().map(|b| b.range)
    }

    pub(super) fn keep_form(&mut self, package: &'static str, head: &'static str, form: &Sexp, f: Arc<dyn Form>, reads: Reads) -> R<()> {
        let provider = f.provider(self);
        let name = self.public(f.name());
        self.files[self.scope.file as usize].objects.insert(f.name().to_string(), name.clone());
        self.ext.push(ExtForm { package, head, name, form: f, reads, scope: self.scope, file: self.file.clone(), line: form.line, col: form.col });
        if let Some(p) = provider {
            let ext = self.ext.len() - 1;
            let owns = p.owns();
            let mut reads: Vec<usize> = self.params_read(&self.inputs_of(&self.ext[ext].reads, true)).into_iter().filter(|k| !owns.contains(k)).collect();
            reads.sort_unstable();
            reads.dedup();
            let mut solves = self.solves.clone();
            if !p.on_demand() {
                self.want_params(&reads);
            }
            solves.push(Solve { ext, owns: owns.to_vec(), reads, on_t: p.uses_t(), on_demand: p.on_demand(), warm_starts: p.warm_starts() });
            let mut solves = self.order_solves(solves, None).map_err(|m| self.err(form, m))?;
            for i in 0..solves.len() {
                let (before, rest) = solves.split_at_mut(i);
                rest[0].on_t |= before.iter().any(|b| b.on_t && b.owns.iter().any(|k| rest[0].reads.contains(k)));
            }
            self.solves = solves;
            *self.follow.borrow_mut() = None;
            self.varies_held().map_err(|m| {
                let hint = "write the solve before what differentiates through what it sets (a diff)";
                self.err_hint(form, format!("{}: {m}", self.ext[ext].said()), Some(hint.into()))
            })?;
            self.changes_no_use(ext).map_err(|(m, hint)| self.err_hint(form, m, Some(hint)))?;
            self.solve_at_load();
        }
        Ok(())
    }

    pub(super) fn solve_at_load(&mut self) {
        let mut params = self.load_params();
        let _ = self.provide_each(&mut params, 0.0);
        let failed = self.provide_each(&mut params, 0.0);
        let first = failed.iter().find(|(i, _)| !self.solves[*i].on_t);
        self.unsolved = first.map(|(i, m)| self.solve_error(*i, m.clone()));
        if self.unsolved.is_none() {
            for k in self.solves.iter().flat_map(|s| s.owns.clone()).collect::<Vec<_>>() {
                self.params[k].default = params[k];
            }
            *self.follow.borrow_mut() = None;
        }
        self.unsolved_t = failed.into_iter().map(|(i, m)| (i, self.solve_error(i, m))).collect();
    }

    pub fn follow(&self) -> Arc<Follow> {
        if let Some(f) = self.follow.borrow().as_ref() {
            return f.clone();
        }
        let solve = |s: &Solve| (self.ext[s.ext].form.provider(self).expect("a solve provides params"), s.reads.clone(), s.on_t, self.ext[s.ext].said());
        let solves = self.solves.iter().map(solve).collect();
        let f = Arc::new(Follow::new(solves));
        *self.follow.borrow_mut() = Some(f.clone());
        f
    }

    fn provide_each(&self, params: &mut [f64], t: f64) -> Vec<(usize, Refused)> {
        let mut failed = Vec::new();
        for (i, s) in self.solves.iter().enumerate() {
            if !self.provided_always(i) {
                continue;
            }
            let before: Vec<f64> = s.owns.iter().map(|&k| params[k]).collect();
            if let Err(m) = self.provide_one(i, params, t) {
                for (&k, v) in s.owns.iter().zip(before) {
                    params[k] = v;
                }
                failed.push((i, m));
            }
        }
        failed
    }

    pub fn solve_error(&self, i: usize, refused: impl Into<Refused>) -> InkError {
        let e = &self.ext[self.solves[i].ext];
        let Refused { why, open } = refused.into();
        InkError { message: why, file: e.file.to_string(), line: e.line, col: e.col, hint: None, called_from: Vec::new(), open }
    }

    pub fn solves_under(&self, ks: &[usize]) -> Vec<usize> {
        let mut out: Vec<usize> = Vec::new();
        let mut todo = ks.to_vec();
        let mut seen = HashSet::new();
        while let Some(k) = todo.pop() {
            if !seen.insert(k) {
                continue;
            }
            for (i, s) in self.solves.iter().enumerate() {
                if s.owns.contains(&k) && !out.contains(&i) {
                    out.push(i);
                    todo.extend(&s.reads);
                }
            }
        }
        out.sort_unstable();
        out
    }

    pub fn solves_read(&self, roots: &[NodeId]) -> Vec<usize> {
        if self.solves.is_empty() { Vec::new() } else { self.solves_under(&self.params_read(roots)) }
    }

    pub fn want(&mut self, roots: &[NodeId]) {
        let ks = self.params_read(roots);
        self.want_params(&ks);
    }

    pub(super) fn provided_always(&self, i: usize) -> bool {
        let s = &self.solves[i];
        !s.on_demand || s.owns.iter().any(|k| self.wanted.contains(k))
    }

    pub(super) fn want_params(&mut self, ks: &[usize]) {
        for i in self.solves_under(ks) {
            if self.solves[i].on_demand {
                self.wanted.extend(self.solves[i].owns.iter().copied());
            }
        }
    }

    pub fn unmeasured(&self, roots: &[NodeId]) -> Vec<usize> {
        if self.solves.iter().all(|s| !s.on_demand) {
            return Vec::new();
        }
        let mut ks: Vec<usize> = self.params_read(roots).into_iter().filter(|&k| self.unmeasured_param(k)).collect();
        ks.sort_unstable();
        ks
    }

    pub fn unmeasured_param(&self, k: usize) -> bool {
        !self.wanted.contains(&k) && self.solves.iter().any(|s| s.on_demand && s.owns.contains(&k))
    }

    pub fn ctx_at(&self, overrides: &[(String, crate::Given)], t: f64) -> Result<(Ctx, Vec<(usize, InkError)>), String> {
        self.covers_t(t, None).map_err(|e| format!("{} ({})", e.message, e.hint.unwrap_or_default()))?;
        let providers = self.providers();
        let mut params: Vec<f64> = self.params.iter().map(|p| p.default).collect();
        for (k, v) in overrides.iter().map(|(k, g)| (k, &g.value)) {
            if self.texts.iter().any(|p| p.name == *k) {
                continue;
            }
            if v.is_nan() {
                return Err(crate::command::not_a_number(k, overrides.iter().find(|o| o.0 == *k).and_then(|o| o.1.text.as_deref()).unwrap_or("")));
            }
            if self.param_index(k).is_none()
                && let Some((i, (lo, hi))) = self.ranged_named(k)
            {
                if !(lo..=hi).contains(v) {
                    return Err(format!("'{k}' is (ranged {lo} {hi}): a value of it lies in [{lo}, {hi}], not {v}"));
                }
                params[i] = *v;
                continue;
            }
            let i = self.param_index(k).ok_or_else(|| {
                let hint = match self.def(k) {
                    Some(v) if let Some((r, _)) = self.ranged_of(v) => {
                        let n = &self.params[r].name;
                        format!("'{k}' is another name for the (ranged lo hi) '{n}'. eval, check and render take one value, --param {n}=V, and require and interfere range it")
                    }
                    Some(_) => format!("'{k}' is a value its file defines (a def: change it there), not a param"),
                    None => crate::closest(k, self.params.iter().map(|p| p.name.as_str())).unwrap_or_default(),
                };
                format!("unknown param '{k}'. {hint}").trim().to_string()
            })?;
            if let Some(p) = providers.owner(i) {
                return Err(format!("'{k}' is solved by '{}'; override its inputs instead", p.name()));
            }
            params[i] = *v;
        }
        for (k, (lo, hi), site) in &self.covered {
            let v = params[*k];
            if !(*lo <= v && v <= *hi) {
                return Err(format!("'{}' is {v}, beyond {lo}..{hi}, the values a box found at load at {site} holds over", self.params[*k].name));
            }
        }
        let failed = self.provide_each(&mut params, t);
        Ok((Ctx::new(t, params), failed.into_iter().map(|(i, m)| (i, self.solve_error(i, m))).collect()))
    }

    fn changes_no_use(&self, ext: usize) -> Result<(), (String, String)> {
        let Some(at) = self.solves.iter().position(|s| s.ext == ext) else { return Ok(()) };
        let name = |s: &Solve| self.ext[s.ext].said();
        let new = &self.solves[at];
        let mut changed: Vec<(usize, Option<&Solve>)> = new.owns.iter().map(|&k| (k, None)).collect();
        for s in &self.solves[at + 1..] {
            if s.reads.iter().any(|k| changed.iter().any(|(c, _)| c == k)) {
                changed.extend(s.owns.iter().map(|&k| (k, Some(s))));
            }
        }
        for (k, by) in changed {
            let Some(site) = self.materialized(k).or_else(|| self.covered(k).map(|c| c.1.to_string())) else { continue };
            let p = &self.params[k].name;
            let what = match by {
                None => format!("{} sets '{p}'", name(new)),
                Some(s) => format!("{} changes '{p}' ({} solves it from what this one sets)", name(new), name(s)),
            };
            return Err((
                format!("{what}, whose value is used at load time at {site}. A solved value cannot shape the model at load time, whatever the solve order"),
                inexact::USE_IN_FIELDS.into(),
            ));
        }
        Ok(())
    }

    pub fn form_inputs(&self, e: &ExtForm) -> Vec<NodeId> {
        self.inputs_of(&e.reads, true)
    }

    pub fn form_motion_inputs(&self, e: &ExtForm) -> Vec<NodeId> {
        self.inputs_of(&e.reads, false)
    }

    pub(super) fn inputs_of(&self, reads: &Reads, include_own_clock: bool) -> Vec<NodeId> {
        let mut fields = Vec::new();
        let mut add = |r: &Reads| {
            fields.extend(&r.fields);
            if include_own_clock {
                fields.extend(&r.own_clock);
                fields.extend(&r.worst);
            } else if !r.own_clock.is_empty() {
                fields.extend(self.g.reachable(&r.own_clock).into_iter().filter(|&n| matches!(self.g.nodes[n as usize], crate::graph::Node::Var(Var::X | Var::Y | Var::Z))));
                for &f in &r.own_clock {
                    fields.extend(self.g.motion_reads(f).iter().filter_map(|read| match *read {
                        crate::graph::MotionRead::Param(k) => self.g.var_node(Var::Param(k)),
                        _ => None,
                    }));
                }
            }
        };
        add(reads);
        let mut todo = reads.forms.clone();
        let mut seen = HashSet::new();
        while let Some(i) = todo.pop() {
            if seen.insert(i) {
                add(&self.ext[i].reads);
                todo.extend(&self.ext[i].reads.forms);
            }
        }
        fields
    }

    pub(super) fn order_solves(&self, solves: Vec<Solve>, new: Option<&str>) -> Result<Vec<Solve>, String> {
        let pairs: Vec<(&[usize], &[usize])> = solves.iter().map(|s| (&s.owns[..], &s.reads[..])).collect();
        match solve_order(&pairs) {
            Ok(order) => Ok(order.into_iter().map(|i| solves[i].clone()).collect()),
            Err(cycle) => {
                let name = |i: usize| match self.ext.get(solves[i].ext) {
                    Some(e) => e.said(),
                    None => format!("solve '{}'", new.unwrap_or("?")),
                };
                let steps: Vec<String> = (0..cycle.len())
                    .map(|c| {
                        let (i, j) = (cycle[c], cycle[(c + 1) % cycle.len()]);
                        let k = solves[i].reads.iter().find(|k| solves[j].owns.contains(k)).expect("an edge of the cycle");
                        format!("{} reads '{}', which {} sets", name(i), self.params[*k].name, name(j))
                    })
                    .collect();
                Err(format!(
                    "{}: what each sets depends on the other, so they are one system of equations. Write one solve with all their unknowns and equations",
                    steps.join(", and ")
                ))
            }
        }
    }

    pub fn forms<T: Form>(&self) -> impl Iterator<Item = &T> + '_ {
        self.ext.iter().filter_map(ExtForm::downcast)
    }

    pub fn form<T: Form>(&self, name: &str) -> Option<&T> {
        self.ext.iter().filter(|e| e.name == name).find_map(ExtForm::downcast)
    }

    pub fn pick<T: Form>(&self, kind: &str, name: Option<&str>) -> Result<&T, InkError> {
        self.picked::<T>(kind, name).map(|e| e.downcast().expect("a form of its type"))
    }

    pub fn picked<T: Form>(&self, kind: &str, name: Option<&str>) -> Result<&ExtForm, InkError> {
        let all: Vec<&ExtForm> = self.ext.iter().filter(|e| e.downcast::<T>().is_some()).collect();
        let names: Vec<&str> = all.iter().map(|e| e.name.as_str()).collect();
        let there = if names.is_empty() { format!("the document has no {kind}") } else { format!("the document's {kind} names: {}", names.join(", ")) };
        match name {
            Some(n) => match all.iter().filter(|e| e.name == n).collect::<Vec<_>>()[..] {
                [e] => Ok(e),
                [] => Err(InkError::msg(format!("no {kind} named '{n}' ({there})"))),
                [a, b, ..] => Err(InkError {
                    hint: Some(format!("import the file one is in ({} or {}) under a namespace, (import \"FILE\" as NAME), and name it NAME.{n}", a.file, b.file)),
                    ..InkError::msg(format!("more than one {kind} is named '{n}' ({}:{} and {}:{})", a.file, a.line, b.file, b.line))
                }),
            },
            None if all.len() == 1 => Ok(all[0]),
            None if all.is_empty() => Err(InkError::msg(there)),
            None => Err(InkError::msg(format!("the document has more than one {kind} ({}): name one", names.join(", ")))),
        }
    }

    pub fn providers(&self) -> Providers {
        Providers(self.solves.iter().filter_map(|s| self.ext[s.ext].form.provider(self)).collect())
    }

    pub fn ext_form(&self, package: Option<&str>, name: &str) -> Option<&ExtForm> {
        self.ext.iter().find(|e| package.is_none_or(|p| p == e.package) && e.name == name)
    }

    pub(super) fn form_metric(&mut self, head: &str, form: &Sexp, part: Option<&Sexp>, env: &mut Env, user: &str) -> R<FormMetric> {
        let Some((package, metric)) = self.registry.metric(head) else {
            return Err(self.err_hint(form, format!("'{head}' is not a metric"), Some(format!("package metrics: {}", self.registry.metrics()))));
        };
        if package.shape_metrics().contains(&metric) {
            if let Some(p) = part {
                return Err(self.err(p, format!("'{metric}' is a metric of a shape, and takes no (of ...): ask it of that part's shape")));
            }
            return Ok(FormMetric { package: package.name(), form: String::new(), metric, shape: Some(self.field(form, env)?), of: None });
        }
        let name = self.path_of(form)?;
        let Some(e) = self.ext_form(Some(package.name()), &name) else {
            let heads = package.forms().join(" or ");
            return Err(self.err(form, format!("no {heads} named '{name}' (define it before the {user})")));
        };
        let gives = e.form.metrics();
        if !gives.contains(&metric) {
            let about = package.metrics().iter().find(|m| m.0 == metric).map_or("", |m| m.1);
            let list = if gives.is_empty() { "nothing".to_string() } else { gives.join(", ") };
            return Err(self.err_hint(form, format!("{} '{name}' does not give '{metric}'", e.head), Some(format!("{metric} is {about}; {} '{name}' gives {list}", e.head))));
        }
        let of = match part {
            None => {
                if !e.form.metric_whole(metric) {
                    let parts = e.form.metric_parts(metric);
                    let hint = if parts.is_empty() { None } else { Some(format!("ask it with (of NAME): {}", parts.join(", "))) };
                    return Err(self.err_hint(form, format!("'{metric}' of {} '{name}' must name a part with (of NAME)", e.head), hint));
                }
                None
            }
            Some(p) => {
                let parts = e.form.metric_parts(metric);
                let Some(want) = p.sym() else {
                    return Err(self.err_hint(
                        p,
                        format!("expected a name in (of NAME), not {p}"),
                        Some(format!("(of NAME): the part of {} '{name}' its '{metric}' is of", e.head)),
                    ));
                };
                if parts.is_empty() {
                    return Err(self.err(p, format!("'{metric}' of {} '{name}' is of the whole {}, and takes no (of ...)", e.head, e.head)));
                }
                if !parts.iter().any(|q| q == want) {
                    return Err(self.err_hint(p, format!("{} '{name}' has no '{metric}' of '{want}'", e.head), Some(format!("its '{metric}' is of: {}", parts.join(", ")))));
                }
                Some(want.to_string())
            }
        };
        Ok(FormMetric { package: package.name(), form: name, metric, shape: None, of })
    }
}
