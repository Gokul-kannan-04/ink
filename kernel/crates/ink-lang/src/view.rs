use crate::InkError;
use crate::{Doc, FormMetric, Given, Item, Measured, Outcome, Reach, Registry, RunOpts};
use ink_core::V3;
use ink_core::eval::Ctx;
use ink_core::graph::{Node, Var};
use ink_core::tape::Tape;
use ink_kernel::query::{Bounds, Ended, Verdict, max_extent};
use ink_kernel::ranged::{self, Proof, ProofOptions};
use ink_kernel::rigid::Rigid;
use ink_kernel::stop::{Limit, Stopped, reached};
use std::collections::HashMap;
use std::path::{Path, PathBuf};
use std::rc::Rc;
use std::sync::Arc;

mod basis;
use basis::{PROBED, moved_along, probe_step, spanning};

pub const COMPONENT_CELLS: f64 = 20000.0;
pub const COMPONENT_TRIANGLES: f64 = 25e6;

#[derive(Clone, Debug)]
pub struct Components {
    pub analysis: ink_kernel::mesh::Analysis,
    pub unresolved: ink_kernel::mesh::Unresolved,
    pub voids: ink_kernel::voids::Voids,
    pub res: f64,
}

fn zones_bounded(doc: &Doc, ctx: &Ctx) -> Result<(), InkError> {
    let over = if ctx.t_span.is_some() || !ctx.p_spans.is_empty() { " over the motion and param ranges" } else { "" };
    for (asm, r) in doc.assemblies.iter().flat_map(|a| a.relations.iter().map(move |r| (&a.name, r))) {
        let Some(z) = r.zone else { continue };
        let a = doc.reach(z.a, ctx);
        if a.whole {
            continue;
        }
        let b = z.b.map(|f| doc.reach(f, ctx));
        if b.is_some_and(|b| b.whole) {
            continue;
        }
        let zone = format!("assembly '{asm}': the contact zone of '{}' and '{}'", r.a, r.b);
        if a.stopped || b.is_some_and(|b| b.stopped) {
            return Err(InkError::time_limit(format!("{zone} bounds search")));
        }
        return Err(InkError {
            hint: Some("clip the zone to where the parts engage, e.g. (max (shape-of screw thread) (slab-z -10 0))".into()),
            ..InkError::msg(format!("{zone} is not proven bounded{over}"))
        });
    }
    Ok(())
}

fn prove_in(tape: &Arc<Tape>, except: Option<&ink_kernel::query::Except>, ctx: &Ctx, reach: Reach, opts: &ProofOptions) -> Proof {
    let Reach { lo, hi, stopped, .. } = reach;
    if stopped {
        return Proof {
            verdict: Verdict::Unknown { cells: 0, volume: 0.0, ended: Ended::Stopped, cell: None, attained: None, hunt: None },
            res: opts.res.unwrap_or_else(|| max_extent(lo, hi)),
            tol: opts.tol,
            exact: false,
            loose: Vec::new(),
            deepest: None,
        };
    }
    ranged::prove_except(tape, except, ctx, lo, hi, opts)
}

#[derive(Clone, Debug, Default)]
pub struct ClaimScope {
    pub motion: Option<(f64, f64)>,
    pub by_file: bool,
    pub spans: Vec<(usize, (f64, f64))>,
}

pub struct ModelView {
    pub doc: Doc,
    pub ctx: Ctx,
    pub path: Option<PathBuf>,
    pub overrides: Vec<(String, Given)>,
    pub motion: Option<(f64, f64)>,
    pub(crate) by_file: Option<f64>,
    answers: Answers,
    ahead: Option<((u32, Scope), Reach)>,
    finding: Option<Finding>,
    pub(crate) ahead_at: Vec<f64>,
    worst: HashMap<(&'static str, String), Worst>,
    over: HashMap<(&'static str, String, &'static str, Option<String>, Option<u64>, Option<u64>), Rc<Vec<Measured>>>,
    pinned: Option<usize>,
    inputs: HashMap<u32, Vec<u32>>,
    pub unsolved: Vec<(usize, InkError)>,
    timeless: HashMap<u32, bool>,
    ways: HashMap<(u32, Vec<u32>), Vec<Option<i8>>>,
    substs: HashMap<(u32, Vec<(Var, u32)>), u32>,
    t_param: Option<u32>,
    pub upgrades: Vec<crate::motion::Upgrade>,
    pub search_boxes: usize,
    plane: bool,
}

#[derive(Default)]
struct Worst {
    at: Option<(Ctx, Vec<String>)>,
    nodes: Vec<u32>,
    all: Vec<(Ctx, Vec<f64>)>,
    gaps: Vec<(f64, f64)>,
}

#[derive(Clone, Default)]
struct Answers {
    reaches: HashMap<(u32, Scope), Reach>,
    boxes: HashMap<(u32, Scope), Option<Bounds>>,
    tapes: HashMap<(u32, Scope), Arc<Tape>>,
    found: HashMap<(Found, Scope), Rc<dyn std::any::Any>>,
    outcomes: HashMap<RanKey, Ran>,
}

struct OverRanged {
    provider: std::sync::Arc<dyn crate::ParamProvider>,
    owns: [u32; 1],
    reads: Vec<u32>,
}

impl ink_core::eval::Derive for OverRanged {
    fn owns(&self) -> &[u32] {
        &self.owns
    }
    fn reads(&self) -> &[u32] {
        &self.reads
    }
    fn derive(&self, ctx: &mut Ctx) {
        let ranged: Vec<(usize, (f64, f64))> = self.reads.iter().filter_map(|&k| ctx.p_spans.get(k).map(|s| (k as usize, s))).collect();
        if let Some(Ok((value, band))) = self.provider.over_ranged(&ctx.params, ctx.t, &ranged) {
            ctx.p_spans.set_span(self.owns[0], band);
            ctx.params[self.owns[0] as usize] = value;
        }
    }
    fn rates(&self, _: &Ctx) -> Vec<Vec<f64>> {
        vec![vec![0.0; self.reads.len()]]
    }
}

impl ModelView {
    pub fn new(doc: Doc, ctx: Ctx) -> ModelView {
        ModelView {
            doc,
            ctx,
            path: None,
            overrides: Vec::new(),
            motion: None,
            by_file: None,
            answers: Answers::default(),
            ahead: None,
            finding: None,
            ahead_at: Vec::new(),
            worst: HashMap::new(),
            over: HashMap::new(),
            pinned: None,
            inputs: HashMap::new(),
            unsolved: Vec::new(),
            timeless: HashMap::new(),
            ways: HashMap::new(),
            substs: HashMap::new(),
            t_param: None,
            upgrades: Vec::new(),
            search_boxes: ink_kernel::query::BOXES,
            plane: false,
        }
    }

    pub fn load_in(registry: &'static Registry, path: &Path, overrides: &[(String, Given)], t: f64) -> Result<ModelView, InkError> {
        Self::load_for(registry, path, overrides, t, false, &[])
    }

    pub fn load_importing(registry: &'static Registry, path: &Path, overrides: &[(String, Given)], t: f64, dirs: &[PathBuf]) -> Result<ModelView, InkError> {
        Self::load_for(registry, path, overrides, t, false, dirs)
    }

    pub fn load_for_claims(registry: &'static Registry, path: &Path, overrides: &[(String, Given)], t: f64) -> Result<ModelView, InkError> {
        Self::load_for(registry, path, overrides, t, true, &[])
    }

    fn load_for(registry: &'static Registry, path: &Path, overrides: &[(String, Given)], t: f64, claim_materials: bool, dirs: &[PathBuf]) -> Result<ModelView, InkError> {
        let doc = Doc::read_file(registry, path, overrides, claim_materials, dirs).map_err(|(e, _)| e)?;
        let overrides = doc.overrides.clone();
        let (ctx, unsolved) = if doc.refused.is_empty() {
            let (ctx, unsolved) = doc.ctx_at(&overrides, t)?;
            doc.check_conditions(&ctx, None, &unsolved.iter().map(|u| u.0).collect::<Vec<_>>(), false, None)?;
            zones_bounded(&doc, &ctx)?;
            (ctx, unsolved)
        } else {
            (Ctx::new(t, Vec::new()), Vec::new())
        };
        Ok(ModelView { path: Some(path.to_path_buf()), overrides, unsolved, ..ModelView::new(doc, ctx) })
    }

    pub fn reload(&self, changes: &[(String, Given)]) -> Result<ModelView, InkError> {
        let v = self.reload_at(changes, self.ctx.t)?;
        if let Some((_, e)) = v.unsolved.first() {
            return Err(e.clone());
        }
        Ok(v)
    }

    pub fn reload_at(&self, changes: &[(String, Given)], t: f64) -> Result<ModelView, InkError> {
        let path = self.path.as_ref().ok_or_else(|| InkError::msg("only a model loaded from a file can be reloaded with other params"))?;
        let mut overrides = self.overrides.clone();
        for (k, g) in changes {
            let mut next = g.clone();
            if next.unit.is_none() && next.text.is_none() && next.case.is_none() {
                next.unit = self.doc.param_unit(k);
            }
            match overrides.iter_mut().find(|(n, _)| n == k) {
                Some((_, was)) => *was = next,
                None => overrides.push((k.clone(), next)),
            }
        }
        ModelView::load_for(self.doc.registry, path, &overrides, t, self.doc.claim_materials, self.doc.given_import_dirs())
    }

    pub fn want(&mut self, roots: &[u32]) -> Result<(), InkError> {
        if self.doc.solves.iter().all(|s| !s.on_demand) {
            return self.doc.check_magnitudes(&self.ctx, self.motion, &self.unsolved_solves(), false, Some(roots));
        }
        self.doc.want(roots);
        let (mut todo, mut under) = (self.doc.params_read(roots), std::collections::BTreeMap::new());
        while let Some(k) = todo.pop() {
            for (i, s) in self.doc.solves.iter().enumerate() {
                if s.owns.contains(&k) && !under.contains_key(&i) {
                    let reads = self.doc.ext[s.ext].form.provider(&self.doc).and_then(|p| p.reads()).unwrap_or_else(|| s.reads.clone());
                    todo.extend(&reads);
                    under.insert(i, reads);
                }
            }
        }
        for (i, reads) in under {
            let s = &self.doc.solves[i];
            if !s.on_demand {
                continue;
            }
            self.unsolved.retain(|(j, _)| *j != i);
            let ranged = reads.iter().copied().find(|&k| self.ctx.p_spans.get(k as u32).is_some());
            let shown = (!self.ctx.p_spans.is_empty()).then(|| self.doc.show_guard(i, &self.ctx)).flatten();
            let result = if let Some(shown) = shown {
                Self::mark_guard(&mut self.ctx, &s.owns, shown.is_ok());
                shown.map_err(|m| self.doc.solve_error(i, m))
            } else if let Some(k) = ranged.filter(|_| !s.owns.iter().all(|&o| self.ctx.p_spans.is_derived(o as u32))) {
                let what: Vec<String> = s.owns.iter().map(|&o| format!("'{}'", self.doc.params[o].name)).collect();
                Err(InkError {
                    hint: Some(self.doc.at_one_value(&[k], &self.ctx.p_spans)),
                    open: Some(crate::Open::Outside),
                    ..self.doc.solve_error(
                        i,
                        format!(
                            "{} is found at one value of each param, but reads ranged '{}'. That value says nothing of the rest of its range",
                            what.join(", "),
                            self.doc.params[k].name
                        ),
                    )
                })
            } else {
                self.doc.provide_one(i, &mut self.ctx.params, self.ctx.t).map_err(|m| self.doc.solve_error(i, m))
            };
            if let Err(e) = result {
                self.unsolved.push((i, e.clone()));
                return Err(e);
            }
        }
        self.doc.check_magnitudes(&self.ctx, self.motion, &self.unsolved_solves(), false, Some(roots))
    }

    pub fn mass_refusals(&mut self) -> Vec<(Vec<usize>, InkError)> {
        self.mass_checks().into_iter().filter(|(_, impossible, _)| *impossible).map(|(k, _, e)| (k, e)).collect()
    }

    pub fn mass_checks(&mut self) -> Vec<(Vec<usize>, bool, InkError)> {
        let demand: Vec<usize> = (0..self.doc.solves.len()).filter(|&i| self.doc.solves[i].on_demand).collect();
        let reads: Vec<usize> = demand.iter().flat_map(|&i| self.doc.solves[i].reads.clone()).collect();
        self.doc.want_params(&reads);
        let mut failed: Vec<(Vec<usize>, bool, InkError)> = Vec::new();
        let mut unresolved = std::collections::HashSet::new();
        for i in demand {
            let solve = &self.doc.solves[i];
            let dependencies = self.doc.solves_under(&solve.reads);
            for j in dependencies.iter().copied().filter(|&j| self.doc.solves[j].on_demand) {
                let _ = self.doc.provide_one(j, &mut self.ctx.params, self.ctx.t);
            }
            let inner = dependencies.iter().find(|j| unresolved.contains(*j));
            let status = if let Some(&j) = inner.filter(|_| self.doc.ext[solve.ext].package == "mass") {
                let name = self.doc.ext[self.doc.solves[j].ext].form.name();
                Ok(Some(format!("published mass feasibility depends on an unresolved inner mass ({name})")))
            } else {
                let p = self.doc.ext[solve.ext].form.provider(&self.doc).expect("a solve provides params");
                let inputs = self.doc.measurement_inputs(i, &self.ctx.params, self.ctx.t);
                p.feasibility(&self.ctx.params, self.ctx.t, inputs.as_deref())
            };
            let (impossible, why) = match status {
                Err(m) => (m.open != Some(crate::Open::Stopped), m),
                Ok(Some(m)) => (false, crate::Refused::from(m)),
                Ok(None) => continue,
            };
            unresolved.insert(i);
            failed.push((solve.owns.clone(), impossible, self.doc.solve_error(i, why)));
        }
        failed
    }

    pub(crate) fn unsolved_solves(&self) -> Vec<usize> {
        self.unsolved.iter().map(|u| u.0).collect()
    }

    pub fn unsolved_params(&self) -> Vec<usize> {
        let failed = self.unsolved_solves();
        let d = &self.doc;
        (0..d.solves.len()).filter(|&i| d.solves_under(&d.solves[i].owns).iter().any(|j| failed.contains(j))).flat_map(|i| d.solves[i].owns.clone()).collect()
    }

    pub fn refusal(&self, roots: &[u32]) -> Option<InkError> {
        if self.unsolved.is_empty() {
            return None;
        }
        let solves = self.doc.solves_read(roots);
        self.unsolved.iter().find(|(i, _)| solves.contains(i)).map(|(_, e)| e.clone())
    }

    pub fn set_motion(&mut self, span: Option<(f64, f64)>) -> Result<(), InkError> {
        if let Some((a, b)) = span
            && !(a < b && a.is_finite() && b.is_finite())
        {
            return Err(InkError::msg("a time span needs finite a < b"));
        }
        self.doc.covers_t(self.ctx.t, span)?;
        if let Some((a, b)) = span
            && !(a <= self.ctx.t && self.ctx.t <= b)
        {
            self.set_moment(a)?;
        }
        if span.is_some() {
            self.doc.check_conditions(&self.ctx, span, &self.unsolved_solves(), false, None)?;
            zones_bounded(&self.doc, &Ctx { t_span: span, ..self.ctx.clone() })?;
            self.t_param();
        }
        self.motion = span;
        Ok(())
    }

    pub(crate) fn is_t_param(&self, k: u32) -> bool {
        self.t_param == Some(k)
    }

    pub fn t_param(&mut self) -> u32 {
        if let Some(k) = self.t_param {
            return k;
        }
        self.doc.add_param(crate::Param { name: "t".into(), default: self.ctx.t, tol: None });
        let k = self.doc.params.len() - 1;
        if self.ctx.params.len() <= k {
            self.ctx.params.resize(k + 1, f64::NAN);
        }
        self.ctx.params[k] = self.ctx.t;
        self.t_param = Some(k as u32);
        k as u32
    }

    pub fn set_moment(&mut self, t: f64) -> Result<(), InkError> {
        if self.ctx.t == t {
            return Ok(());
        }
        self.doc.covers_t(t, None)?;
        let again: Vec<usize> = (0..self.doc.solves.len()).filter(|&i| self.doc.solves[i].on_t && self.doc.provided_always(i)).collect();
        let guard = |doc: &Doc, i: usize| crate::estimate::Estimate::of(&doc.ext[doc.solves[i].ext]).is_some();
        if !again.is_empty() {
            let (ctx, unsolved) = if self.ctx.p_spans.is_empty() {
                self.doc.ctx_at(&self.overrides, t)?
            } else {
                if !again.iter().all(|&i| guard(&self.doc, i)) {
                    let ks: Vec<usize> = self.ctx.p_spans.iter().filter(|p| !p.derived).map(|p| p.k as usize).collect();
                    return Err(InkError::msg(format!(
                        "a solve that reads t is not solved again over ranged params at each step: {}",
                        self.doc.at_one_value(&ks, &self.ctx.p_spans)
                    )));
                }
                let mut ctx = Ctx { t, ..self.ctx.clone() };
                let mut unsolved: Vec<(usize, InkError)> = self.unsolved.iter().filter(|(j, _)| !again.contains(j)).cloned().collect();
                for &i in &again {
                    let shown = self.doc.show_guard(i, &ctx).expect("a guard");
                    Self::mark_guard(&mut ctx, &self.doc.solves[i].owns, shown.is_ok());
                    if let Err(m) = shown {
                        unsolved.push((i, self.doc.solve_error(i, m)));
                    }
                }
                (ctx, unsolved)
            };
            if !self.doc.claim_materials {
                self.doc.check_magnitudes(&ctx, None, &unsolved.iter().map(|u| u.0).collect::<Vec<_>>(), false, None)?;
            }
            (self.ctx, self.unsolved) = (ctx, unsolved);
            self.answers.outcomes.clear();
        } else {
            let was = std::mem::replace(&mut self.ctx.t, t);
            if !self.doc.claim_materials
                && let Err(e) = self.doc.check_magnitudes(&self.ctx, None, &self.unsolved_solves(), false, None)
            {
                self.ctx.t = was;
                return Err(e);
            }
        }
        let on_t: Vec<u32> = (0..self.doc.solves.len()).filter(|&i| self.doc.solves[i].on_t).flat_map(|i| self.doc.solves[i].owns.iter().map(|&k| k as u32)).collect();
        let g = &self.doc.g;
        let memo = std::cell::RefCell::new(std::mem::take(&mut self.timeless));
        let still = |f: &u32| *memo.borrow_mut().entry(*f).or_insert_with(|| !g.depends_on(*f, |v| v == Var::T || matches!(v, Var::Param(k) if on_t.contains(&k))));
        self.answers.reaches.retain(|k, _| still(&k.0));
        self.answers.boxes.retain(|k, _| still(&k.0));
        self.answers.tapes.retain(|k, _| still(&k.0));
        self.answers.found.retain(|k, _| still(&k.0.1) && k.0.2.iter().all(still));
        let doc = &self.doc;
        self.answers.outcomes.retain(|k, _| doc.ext_form(Some(k.0.0), &k.0.1).is_none_or(|e| doc.form_motion_inputs(e).iter().all(still)));
        self.timeless = memo.into_inner();
        Ok(())
    }

    pub fn accuracy(&self) -> f64 {
        (2.0 * self.finest()).min(0.05)
    }

    pub fn stated(&self, fact: &crate::Stated) -> Result<(f64, Option<(f64, f64)>), String> {
        use ink_core::graph::{undefined_bin_over, undefined_un_over};
        let g = &self.doc.g;
        let range = |n| {
            let over = ink_core::eval::eval_interval_scope(&Tape::new(g, n), &self.ctx, [ink_core::interval::I::point(0.0); 3], None);
            [over.lo, over.hi]
        };
        if let Some(why) = crate::validity::numbers(&self.doc, &self.ctx, &[fact.value]) {
            return Err(why);
        }
        if let Some(k) = self.doc.params_read(&[fact.value]).into_iter().find(|&k| self.doc.solves.iter().any(|s| s.owns.contains(&k))) {
            return Err(format!("it reads '{}', which ink works out at a run (a solve, an estimate): a fact does not read one yet", self.doc.params[k].name));
        }
        if g.may_lack_a_result(fact.value) {
            for n in g.reachable(&[fact.value]) {
                let lacks = match g.nodes[n as usize] {
                    Node::Un(ink_core::graph::UnOp::Sqrt, a) if range(a)[0] < 0.0 => Some("the square root of a negative"),
                    Node::Un(op, a) => undefined_un_over(op, range(a)),
                    Node::Bin(op, a, b) => undefined_bin_over(op, range(a), range(b)),
                    _ => None,
                };
                if let Some(what) = lacks {
                    return Err(format!("{what}, or what may be one, is in it"));
                }
            }
        }
        let ([low, high], value) = (range(fact.value), self.doc.scalar(fact.value, &self.ctx));
        if !(value.is_finite() && low.is_finite() && high.is_finite()) {
            return Err(format!("it is somewhere from {low} to {high}"));
        }
        Ok((value, (!self.ranged_reads(&[fact.value]).is_empty()).then_some((low, high))))
    }

    pub fn declared_spans(&self) -> Result<Vec<(usize, (f64, f64))>, InkError> {
        let mut out = Vec::new();
        for (k, p) in self.doc.params.iter().enumerate().filter(|(_, p)| p.tol.is_some()) {
            let band = p.band(self.ctx.params[k]).ok_or_else(|| InkError::msg(format!("'{}': its tolerance band around {} overflows", p.name, self.ctx.params[k])))?;
            out.push((k, band));
        }
        Ok(out)
    }

    pub fn cannot_range(&self, k: usize) -> Option<InkError> {
        let name = &self.doc.params[k].name;
        if let Some(site) = self.doc.materialized(k) {
            let (what, or) = match self.doc.ranged.iter().any(|r| r.0 == k) {
                true => ("(ranged lo hi)", ""),
                false => ("ranged (a tolerance)", ", remove its (tol lo hi), or check at the values with --nominal"),
            };
            return Some(InkError {
                hint: Some(format!("make that use symbolic (a field of the param, not a number at load time){or}")),
                ..InkError::msg(format!("'{name}' is {what}, but its value is used at load time at {site}, where it becomes one fixed number. No proof there covers its range"))
            });
        }
        let providers = self.doc.providers();
        if let Some(p) = providers.owner(k) {
            return Some(InkError::msg(format!("'{name}' is solved by '{}', so it has no range of its own", p.name())));
        }
        None
    }

    pub fn ranged_reads(&self, nodes: &[u32]) -> Vec<(u32, (f64, f64))> {
        let spans = &self.ctx.p_spans;
        if spans.is_empty() {
            return Vec::new();
        }
        let mut ks: Vec<u32> = self
            .doc
            .g
            .reachable(nodes)
            .into_iter()
            .filter_map(|n| match self.doc.g.nodes[n as usize] {
                Node::Var(Var::Param(k)) if spans.get(k).is_some() => Some(k),
                _ => None,
            })
            .flat_map(|k| spans.sources(k))
            .collect();
        ks.sort_unstable();
        ks.dedup();
        ks.into_iter().filter_map(|k| Some((k, spans.get(k)?))).collect()
    }

    pub fn scope_question(&mut self) -> Result<(), InkError> {
        if self.doc.ranged.iter().all(|&(k, r)| self.ctx.p_spans.get(k as u32) == Some(r)) {
            return Ok(());
        }
        let given: Vec<(usize, (f64, f64))> = self.ctx.p_spans.iter().filter(|p| !p.derived).map(|p| (p.k as usize, p.span)).collect();
        self.set_param_spans(&given)
    }

    pub fn certified(&self) -> Vec<u32> {
        let (spans, mut out) = (&self.ctx.p_spans, Vec::new());
        for s in &self.doc.solves {
            let own: Vec<u32> = out.iter().copied().chain(s.owns.iter().map(|&u| u as u32)).collect();
            if s.owns.iter().all(|&u| spans.is_derived(u as u32))
                && crate::estimate::Estimate::of(&self.doc.ext[s.ext]).is_none()
                && self.doc.inexact(&self.doc.form_inputs(&self.doc.ext[s.ext]), &own).solved.is_empty()
            {
                out.extend(s.owns.iter().map(|&u| u as u32));
            }
        }
        out
    }

    pub fn scope_spans(&self, spans: &[(usize, (f64, f64))]) -> Result<ink_core::eval::ParamSpans, InkError> {
        let spans: Vec<(usize, (f64, f64))> = spans.iter().filter(|s| !self.doc.ranged.iter().any(|r| r.0 == s.0)).chain(&self.doc.ranged).copied().collect();
        let spans = &spans[..];
        for &(k, (lo, hi)) in spans {
            if !(lo <= hi && lo.is_finite() && hi.is_finite()) {
                return Err(InkError::msg(format!("'{}': a range needs finite lo <= hi, got {lo}:{hi}", self.doc.params[k].name)));
            }
            if let Some(e) = self.cannot_range(k) {
                return Err(e);
            }
            if let Some(((a, b), site)) = self.doc.covered(k)
                && !(a <= lo && hi <= b)
            {
                return Err(InkError {
                    hint: Some(format!("range it within {a}..{b}, or widen its band where it is declared")),
                    ..InkError::msg(format!("'{}' is ranged over {lo}..{hi}, beyond {a}..{b}, the band a box found at load at {site} holds over", self.doc.params[k].name))
                });
            }
        }
        let mut ctx = Ctx { p_spans: ink_core::eval::ParamSpans::new(spans.iter().map(|&(k, s)| (k as u32, s))), ..self.ctx.clone() };
        let doc = &self.doc;
        for (i, s) in doc.solves.iter().enumerate().filter(|&(i, _)| doc.provided_always(i)) {
            let e = &doc.ext[s.ext];
            let Some(p) = e.form.provider(doc) else { continue };
            let ranged: Vec<usize> = s.reads.iter().copied().filter(|&k| ctx.p_spans.get(k as u32).is_some()).collect();
            if ranged.is_empty() {
                continue;
            }
            let names = ranged.iter().map(|&k| format!("'{}'", doc.params[k].name)).collect::<Vec<_>>().join(", ");
            let what = format!("{} '{}' depends on ranged {names}", e.head, e.form.name());
            let hint = Some(doc.at_one_value(&ranged, &ctx.p_spans));
            for &u in p.owns() {
                if let Some(site) = doc.materialized(u) {
                    return Err(InkError {
                        hint,
                        ..InkError::msg(format!(
                            "{what}, but what it solves, '{}', is used at load time at {site}, where it is one number. No proof there covers the range",
                            doc.params[u].name
                        ))
                    });
                }
            }
            if crate::estimate::Estimate::of(e).is_some() {
                if !(s.on_t && self.motion.is_some()) {
                    doc.show_guard(i, &ctx).expect("a guard").map_err(|m| InkError { hint, ..InkError::msg(format!("{what}: {m}")) })?;
                }
                continue;
            }
            if let [own] = p.owns()
                && let Some(over) = p.over_ranged(&ctx.params, ctx.t, &ranged.iter().filter_map(|&k| ctx.p_spans.get(k as u32).map(|s| (k, s))).collect::<Vec<_>>())
            {
                let (value, band) = over.map_err(|r| InkError { hint: hint.clone(), open: r.open, ..InkError::msg(format!("{what}: {}", r.why)) })?;
                ctx.params[*own] = value;
                let derive = OverRanged { provider: p.clone(), owns: [*own as u32], reads: ranged.iter().map(|&k| k as u32).collect() };
                ctx.p_spans = ctx.p_spans.derived(std::sync::Arc::new(derive), &[(*own as u32, band)]);
                continue;
            }
            return Err(InkError { hint, ..InkError::msg(format!("{what}, and what it solves has no proven range: it sets its params at single values only")) });
        }
        if !ctx.p_spans.is_empty() {
            doc.check_conditions(&ctx, self.motion, &self.unsolved_solves(), false, None)?;
            zones_bounded(doc, &ctx)?;
        }
        Ok(ctx.p_spans)
    }

    pub fn set_param_spans(&mut self, spans: &[(usize, (f64, f64))]) -> Result<(), InkError> {
        self.ctx.p_spans = self.scope_spans(spans)?;
        self.reshow_guards();
        self.answers = Answers::default();
        Ok(())
    }

    fn reshow_guards(&mut self) {
        for i in 0..self.doc.solves.len() {
            if !self.doc.provided_always(i) || crate::estimate::Estimate::of(&self.doc.ext[self.doc.solves[i].ext]).is_none() {
                continue;
            }
            let shown = match self.ctx.p_spans.is_empty() {
                false => self.doc.show_guard(i, &self.ctx).expect("a guard"),
                true => self.doc.provide_one(i, &mut self.ctx.params, self.ctx.t).map_err(|r| r.why),
            };
            Self::mark_guard(&mut self.ctx, &self.doc.solves[i].owns, shown.is_ok());
            self.unsolved.retain(|(j, _)| *j != i);
            if let Err(m) = shown {
                self.unsolved.push((i, self.doc.solve_error(i, m)));
            }
        }
    }

    fn mark_guard(ctx: &mut Ctx, owns: &[usize], holds: bool) {
        let marker = if holds { 0.0 } else { f64::NAN };
        for &k in owns {
            ctx.params[k] = marker;
        }
    }

    pub fn set_claim_scope(&mut self, scope: &ClaimScope) -> Result<(), InkError> {
        self.by_file = scope.by_file.then_some(self.ctx.t);
        if self.by_file.is_some() && self.doc.spans_hull().is_some() {
            self.t_param();
        }
        self.set_motion(scope.motion)?;
        self.set_param_spans(&scope.spans)?;
        if self.doc.claim_materials && self.ctx.p_spans.is_empty() && scope.motion.is_none() && !(scope.by_file && self.doc.spans_hull().is_some()) {
            self.doc.check_magnitudes(&self.ctx, None, &self.unsolved_solves(), false, None)?;
        }
        Ok(())
    }

    pub fn unspanned_moment(&self) -> Option<f64> {
        self.by_file.filter(|_| self.motion.is_none())
    }

    pub fn motion_of(&mut self, file: crate::Scope) -> Result<(), InkError> {
        self.motion_over(self.doc.span_of(file))
    }

    pub fn motion_over(&mut self, span: Option<(f64, f64)>) -> Result<(), InkError> {
        let Some(t) = self.by_file else { return Ok(()) };
        if span == self.motion {
            return Ok(());
        }
        self.set_moment(t)?;
        self.set_motion(span)
    }

    pub fn outcome(&mut self, package: Option<&str>, form: &str, opts: RunOpts) -> Result<Rc<dyn Outcome>, InkError> {
        let (key, f) = self.ran_key(package, form)?;
        self.ran(key, &f, opts)
    }

    fn ran_key(&mut self, package: Option<&str>, form: &str) -> Result<(RanKey, Arc<dyn crate::ext::Form>), InkError> {
        let e = self.doc.ext_form(package, form).ok_or_else(|| InkError::msg(format!("no package form named '{form}'")))?;
        let (key, f, inputs) = ((e.package, form.to_string()), e.form.clone(), self.doc.form_motion_inputs(e));
        self.want(&inputs)?;
        Ok(((key, self.scope(&inputs)), f))
    }

    fn ran(&mut self, key: RanKey, f: &Arc<dyn crate::ext::Form>, opts: RunOpts) -> Result<Rc<dyn Outcome>, InkError> {
        if let Some(ran) = self.answers.outcomes.get(&key)
            && ran.how.bits() == opts.bits()
        {
            return Ok(ran.last.clone());
        }
        let ctx = match self.at_worst(Some(key.0.0), &key.0.1)? {
            Some((ctx, _)) => ctx,
            None => self.ctx.clone(),
        };
        let out: Rc<dyn Outcome> = f.run(&mut self.doc, &ctx, &opts)?.into();
        if ink_kernel::stop::reached() {
            return Ok(out);
        }
        let mut read = self.answers.outcomes.remove(&key).map_or_else(Default::default, |ran| ran.read);
        if f.measures_all() {
            let read = Rc::make_mut(&mut read);
            for metric in f.metrics() {
                let whole = f.metric_whole(metric).then_some(None);
                for of in whole.into_iter().chain(f.metric_parts(metric).into_iter().map(Some)) {
                    if let Some(measured) = read_of(out.as_ref(), metric, of.as_deref()) {
                        read.insert((opts.bits(), metric, of), measured);
                    }
                }
            }
        }
        self.answers.outcomes.insert(key, Ran { how: opts, last: out.clone(), read });
        Ok(out)
    }

    fn reading(&mut self, m: &FormMetric, opts: RunOpts) -> Result<Measured, InkError> {
        let (key, f) = self.ran_key(Some(m.package), &m.form)?;
        let at = (opts.bits(), m.metric, m.of.clone());
        if let Some(found) = self.answers.outcomes.get(&key).and_then(|ran| ran.read.get(&at)) {
            return Ok(found.clone());
        }
        let out = self.ran(key.clone(), &f, opts)?;
        let measured = read_of(out.as_ref(), m.metric, m.of.as_deref()).ok_or_else(|| InkError::msg(format!("'{}' gave no {}", m.form, m.said())))?;
        if !ink_kernel::stop::reached()
            && let Some(ran) = self.answers.outcomes.get_mut(&key)
        {
            Rc::make_mut(&mut ran.read).insert(at, measured.clone());
        }
        Ok(measured)
    }

    const WORST_STEPS: usize = 64;

    pub fn at_worst(&mut self, package: Option<&str>, form: &str) -> Result<Option<(Ctx, Vec<String>)>, InkError> {
        let e = self.doc.ext_form(package, form).ok_or_else(|| InkError::msg(format!("no package form named '{form}'")))?;
        let key = (e.package, form.to_string());
        if let Some(found) = self.worst.get(&key) {
            return Ok(found.at.clone());
        }
        let groups = e.form.worst_reads();
        if groups.is_empty() {
            self.worst.insert(key, Worst::default());
            return Ok(None);
        }
        let nodes: Vec<u32> = groups.iter().flat_map(|(_, nodes)| nodes.iter().copied()).collect();
        self.want(&nodes)?;
        if let Some((k, (low, high))) = self.ranged_reads(&nodes).first().copied() {
            let name = &self.doc.params[k as usize].name;
            return Err(InkError::msg(format!(
                "'{form}' reads what the model works out, which rests on '{name}', ranged {low} to {high}: it is found at one value of each param (--param {name}=V)"
            )));
        }
        let reads = self.doc.params_read(&nodes);
        let span = self.motion.or(self.doc.t_span);
        let mut gaps: Vec<(f64, f64)> = Vec::new();
        let mut how = format!("the middles of {} even steps", Self::WORST_STEPS);
        let times: Vec<f64> = match span {
            Some((a, b)) => {
                let chosen: Vec<crate::Steps> = (self.doc.solves_read(&nodes).into_iter())
                    .filter_map(|i| self.doc.ext[self.doc.solves[i].ext].form.provider(&self.doc)?.steps(&self.ctx.params, (a, b)))
                    .filter_map(Result::ok)
                    .collect();
                match crate::motion::merged(chosen) {
                    Some(steps) if steps.ends.len() > 2 => {
                        gaps = steps.unchecked.iter().chain(&steps.loose).copied().collect();
                        how = format!("the middles of the {} steps the model's own answers are read at, which follow how fast its motion and loads change", steps.ends.len() - 1);
                        std::iter::once(a).chain(steps.ends.windows(2).map(|w| ink_core::eval::span_mid((w[0], w[1])))).chain([b]).collect()
                    }
                    _ => {
                        let h = (b - a) / Self::WORST_STEPS as f64;
                        std::iter::once(a).chain((0..Self::WORST_STEPS).map(|i| a + h * (i as f64 + 0.5))).chain([b]).collect()
                    }
                }
            }
            None => vec![self.ctx.t],
        };
        gaps.sort_by(|x, y| x.0.total_cmp(&y.0));
        let mut read: Vec<(Ctx, Vec<f64>)> = Vec::new();
        let mut all: Vec<(Ctx, Vec<f64>)> = Vec::new();
        for &t in &times {
            let (ctx, failed) = self.doc.ctx_at(&self.overrides, t).map_err(InkError::msg)?;
            if let Some((_, why)) = failed.into_iter().find(|(i, _)| self.doc.solves[*i].owns.iter().any(|k| reads.contains(k))) {
                return Err(InkError { message: format!("'{form}' reads what the model does not give at t = {t}: {}", why.message), ..why });
            }
            all.push((Ctx { t_span: None, ..ctx.clone() }, nodes.iter().map(|&n| self.doc.scalar(n, &ctx)).collect()));
            let sizes: Vec<f64> = groups.iter().map(|(_, nodes)| nodes.iter().map(|&n| self.doc.scalar(n, &ctx).powi(2)).sum::<f64>().sqrt()).collect();
            if let Some(g) = sizes.iter().position(|x| !x.is_finite()) {
                return Err(InkError::msg(format!("'{form}': {} is no number at t = {t}: the model does not give what it reads there", groups[g].0)));
            }
            read.push((ctx, sizes));
        }
        let most: Vec<f64> = (0..groups.len()).map(|g| read.iter().map(|(_, s)| s[g]).fold(0.0, f64::max)).collect();
        let score = |sizes: &[f64]| sizes.iter().zip(&most).filter(|(_, m)| **m > 0.0).map(|(s, m)| (s / m).powi(2)).sum::<f64>();
        let at = (0..read.len()).max_by(|&a, &b| score(&read[a].1).total_cmp(&score(&read[b].1))).expect("a moment");
        let (ctx, sizes) = read.swap_remove(at);
        let sig = |x: f64| crate::claims::sig(x);
        let each: Vec<String> = groups
            .iter()
            .zip(&sizes)
            .zip(&most)
            .map(|(((name, _), size), most)| match size == most {
                true => format!("{name} {}", sig(*size)),
                false => format!("{name} {} (its largest at any moment: {})", sig(*size), sig(*most)),
            })
            .collect();
        let note = match span {
            Some((a, b)) => format!(
                "run with what the model works out at t = {}, the moment of t {a} to {b} where it is largest{}: {}. Read at the span's ends and {how}: a \
                 larger value between them, and a smaller one in a direction the part bears worse, are not looked at",
                sig(ctx.t),
                if groups.len() > 1 { " (each over its own largest, together)" } else { "" },
                each.join("; "),
            ),
            None => format!("run with what the model works out at t = {}, the one moment asked (the file states no (t-span A B)): {}", sig(ctx.t), each.join("; ")),
        };
        let at = Some((Ctx { t_span: None, ..ctx }, vec![note]));
        self.worst.insert(key, Worst { at: at.clone(), nodes, all, gaps });
        Ok(at)
    }

    pub fn measure(&mut self, m: &FormMetric, opts: RunOpts) -> Result<Measured, InkError> {
        if let Some(f) = m.shape {
            let p = self.doc.registry.packages.iter().find(|p| p.name() == m.package).expect("a metric's package");
            let accuracy = opts.accuracy.unwrap_or_else(|| self.accuracy());
            return p.shape_metric(self, m.metric, f, opts.res, accuracy);
        }
        if let Some(why) = self.doc.ext_form(Some(m.package), &m.form).and_then(|e| e.form.unavailable_in(&self.doc, &self.ctx, m.metric)) {
            return Ok(Measured::none(why));
        }
        if let Some((_, notes)) = self.at_worst(Some(m.package), &m.form)? {
            let form = self.form_of(m);
            let w = self.worst_of(m).expect("found");
            let several = w.all.len() > 1 || w.all.iter().any(|(ctx, _)| !self.bands_at(&w.nodes, ctx).is_empty());
            let between = crate::motion::not_followed(crate::motion::MODEL_GAP, &w.gaps);
            let measured = self.measure_at_worst(m, opts, &form, several, notes)?;
            return Ok(match between {
                Some(why) if measured.value.is_ok() => Measured { value: Err(why), ..measured },
                _ => measured,
            });
        }
        self.reading(m, opts)
    }

    fn form_of(&self, m: &FormMetric) -> Arc<dyn crate::ext::Form> {
        self.doc.ext_form(Some(m.package), &m.form).expect("found").form.clone()
    }

    fn worst_of(&self, m: &FormMetric) -> Option<&Worst> {
        self.worst.get(&(m.package, m.form.clone()))
    }

    fn measure_at_worst(&mut self, m: &FormMetric, opts: RunOpts, form: &Arc<dyn crate::ext::Form>, several: bool, notes: Vec<String>) -> Result<Measured, InkError> {
        match m.linear_in_worst(form.as_ref()) {
            Some(smaller) if several => {
                let all = self.measure_over(m, opts, form.besides_worst())?;
                let worse = |a: &Measured, b: &Measured| match (&a.value, &b.value) {
                    (Ok(a), Ok(b)) if smaller => b.total_cmp(a),
                    (Ok(a), Ok(b)) => a.total_cmp(b),
                    (a, b) => a.is_err().cmp(&b.is_err()),
                };
                let k = self.pinned.unwrap_or_else(|| (0..all.len()).max_by(|&a, &b| worse(&all[a], &all[b])).expect("a moment"));
                Ok(all[k].clone())
            }
            _ => {
                let mut measured = self.reading(m, opts)?;
                measured.warnings.extend(notes);
                if several && measured.value.is_ok() {
                    let why = if m.of.is_some() { "is asked of one part, which is not summed from runs at a few moments" } else { "is not linear in its loads" };
                    measured.unseen = Some(format!(
                        "{} {why}, so its worst over the motion is not bounded from a few runs: this is its value at one moment, and another \
                             moment's load, smaller but in a direction the part bears worse, may give a worse one",
                        m.said()
                    ));
                    measured.unseen_finer = false;
                }
                Ok(measured)
            }
        }
    }

    pub fn moments_over(&mut self, m: &FormMetric) -> Result<usize, InkError> {
        if m.shape.is_some() || self.at_worst(Some(m.package), &m.form)?.is_none() {
            return Ok(0);
        }
        let form = self.form_of(m);
        let all = self.worst_of(m).map_or(0, |w| w.all.len());
        Ok(if all > 1 && m.linear_in_worst(form.as_ref()).is_some() { self.distinct(m).len() } else { 0 })
    }

    pub fn pin(&mut self, k: Option<usize>) {
        self.pinned = k;
    }

    pub fn worse_moment(&mut self, m: &FormMetric, opts: RunOpts, a: usize, b: usize) -> bool {
        let form = self.form_of(m);
        let (Some(smaller), Ok(all)) = (m.linear_in_worst(form.as_ref()), self.measure_over(m, opts, form.besides_worst())) else { return false };
        match (&all[a].value, &all[b].value) {
            (Ok(a), Ok(b)) if smaller => a < b,
            (Ok(a), Ok(b)) => a > b,
            _ => false,
        }
    }

    pub(crate) fn bands_at(&self, nodes: &[u32], ctx: &Ctx) -> Vec<(usize, f64)> {
        let read = self.doc.params_read(nodes);
        let mut out: Vec<(usize, f64)> = Vec::new();
        for i in self.doc.solves_read(nodes) {
            let s = &self.doc.solves[i];
            let Some(p) = self.doc.ext[s.ext].form.provider(&self.doc) else { continue };
            let mut widths = vec![0.0; s.owns.len()];
            if let Some(w) = p.error(&ctx.params, ctx.t) {
                widths.iter_mut().zip(w).for_each(|(x, w)| *x += w);
            }
            if let Some((w, centre)) = p.band(&ctx.params, ctx.t, self.motion.or(self.doc.t_span)) {
                for ((x, w), (c, &k)) in widths.iter_mut().zip(w).zip(centre.iter().zip(&s.owns)) {
                    *x += w + (ctx.params[k] - c).abs();
                }
            }
            out.extend(s.owns.iter().copied().zip(widths).filter(|&(k, w)| read.contains(&k) && w != 0.0));
        }
        out
    }

    fn banded(&self, nodes: &[u32], bands: &[Vec<(usize, f64)>], ctx: &Ctx, all: &[(Ctx, Vec<f64>)]) -> Option<Vec<(usize, Vec<f64>)>> {
        let mut ks: Vec<usize> = bands.iter().flatten().map(|b| b.0).collect();
        ks.sort_unstable();
        ks.dedup();
        let varies: Vec<usize> =
            self.doc.params_read(nodes).into_iter().filter(|&p| !ks.contains(&p) && all.iter().any(|(c, _)| c.params[p].to_bits() != ctx.params[p].to_bits())).collect();
        let at = ks.iter().chain(&varies).fold(ctx.clone(), |at, &k| at.with_band(k as u32, (ctx.params[k], ctx.params[k])));
        ks.into_iter()
            .map(|k| {
                let rate = nodes
                    .iter()
                    .map(|&n| match ink_core::period::form(&Tape::new(&self.doc.g, n), Var::Param(k as u32), &at)? {
                        None => Some(0.0),
                        Some(c) => {
                            let c = c.value();
                            Some(if c.lo.abs() > c.hi.abs() { c.lo } else { c.hi })
                        }
                    })
                    .collect::<Option<Vec<f64>>>()?;
                Some((k, rate))
            })
            .collect()
    }

    fn distinct(&self, m: &FormMetric) -> Vec<usize> {
        let Some(Worst { all, nodes, .. }) = self.worst_of(m) else { return Vec::new() };
        let bands: Vec<Vec<(usize, f64)>> = all.iter().map(|(ctx, _)| self.bands_at(nodes, ctx)).collect();
        let covers = |k: usize, i: usize| bands[i].iter().all(|&(p, w)| bands[k].iter().any(|&(q, v)| q == p && v >= w));
        let mut moments: Vec<usize> = Vec::new();
        for i in 0..all.len() {
            if moments.iter().all(|&k| all[k].1 != all[i].1 || !covers(k, i)) {
                moments.push(i);
            }
        }
        let besides = self.doc.ext_form(Some(m.package), &m.form).is_none_or(|e| e.form.besides_worst());
        if besides || moments.len() < 3 || moments.iter().any(|&i| !bands[i].is_empty()) {
            return moments;
        }
        let loads: Vec<&[f64]> = moments.iter().map(|&i| all[i].1.as_slice()).collect();
        let (picked, weights) = spanning(&loads, false);
        if picked.len() != 1 {
            return moments;
        }
        let by = |pick: fn(f64, f64) -> bool| (1..weights.len()).fold(0, |best, k| if pick(weights[k][0], weights[best][0]) { k } else { best });
        let (most, least) = (by(|a, b| a > b), by(|a, b| a < b));
        let mut kept = vec![moments[most]];
        if weights[least][0] < 0.0 && least != most {
            kept.push(moments[least]);
        }
        kept.sort_unstable();
        kept
    }

    fn measure_over(&mut self, m: &FormMetric, opts: RunOpts, besides: bool) -> Result<Rc<Vec<Measured>>, InkError> {
        debug_assert!(m.of.is_none(), "measure_over sums whole-form metrics only, not (of {:?})", m.of);
        let key = (m.package, m.form.clone(), m.metric, m.of.clone(), opts.res.map(f64::to_bits), opts.split_as.map(f64::to_bits));
        if let Some(found) = self.over.get(&key) {
            return Ok(found.clone());
        }
        let e = self.doc.ext_form(Some(m.package), &m.form).expect("a form");
        let (form, inputs) = (e.form.clone(), self.doc.form_motion_inputs(e));
        self.want(&inputs)?;
        let (all, nodes) = self.worst_of(m).map_or_else(Default::default, |w| (w.all.clone(), w.nodes.clone()));
        let metric = m.metric;
        let moments = self.distinct(m);
        let every = |one: Measured| Rc::new(vec![one; moments.len()]);
        let measured_of = |out: &dyn Outcome| read_of(out, metric, None).ok_or_else(|| InkError::msg(format!("'{}' gave no '{metric}'", form.name())));
        let ctxs: Vec<Ctx> = all.iter().map(|(ctx, _)| ctx.clone()).collect();
        let found = if let Err(why) = form.steady_besides(&mut self.doc, &ctxs, &opts) {
            every(Measured::none(format!(
                "over the motion it reads more than the model's loads change: {why}. Its answer at one moment is no sum of other moments' runs then, and its worst over the \
                 motion is not found; ask it over a span where only the model's loads change, or hold the rest still"
            )))
        } else {
            let bands: Vec<Vec<(usize, f64)>> = moments.iter().map(|&i| self.bands_at(&nodes, &all[i].0)).collect();
            let mut rates = self.banded(&nodes, &bands, &all[moments[0]].0, &all);
            let largest_load = moments.iter().flat_map(|&i| all[i].1.iter().map(|x| x.abs())).fold(0.0, f64::max);
            // Step the param far enough to reach the largest load: a small step is lost to rounding (1e18 + 10 is 1e18).
            let first = &all[moments[0]];
            let moved: Option<Vec<(usize, Ctx, Vec<f64>, f64)>> = rates
                .iter()
                .flatten()
                .filter_map(|(k, rate)| {
                    probe_step(largest_load, rate).map(|by| {
                        let mut ctx = first.0.clone();
                        ctx.params[*k] += by?;
                        let step = ctx.params[*k] - first.0.params[*k];
                        let loads: Vec<f64> = nodes.iter().map(|&n| self.doc.scalar(n, &ctx)).collect();
                        moved_along(&first.1, &loads, rate, step).then_some((*k, ctx, loads, step))
                    })
                })
                .collect();
            let moved = moved.unwrap_or_else(|| {
                rates = None;
                Vec::new()
            });
            let loads: Vec<&[f64]> = moments.iter().map(|&i| all[i].1.as_slice()).chain(moved.iter().map(|m| m.2.as_slice())).collect();
            let (picked, weights) = spanning(&loads, besides);
            let at: Vec<Ctx> = picked.iter().map(|&k| if k < moments.len() { all[moments[k]].0.clone() } else { moved[k - moments.len()].1.clone() }).collect();
            let both_ways = |i: usize| weights.iter().any(|w| w[i] < -1e-12);
            let how: Vec<(Ctx, RunOpts)> = at.iter().enumerate().map(|(i, ctx)| (ctx.clone(), RunOpts { both_ways: both_ways(i), ..opts })).collect();
            let runs = form.run_each(&mut self.doc, &how)?;
            if let Some(failed) = runs.iter().find(|r| r.failure().is_some()) {
                every(measured_of(failed.as_ref())?)
            } else {
                let refs: Vec<&dyn Outcome> = runs.iter().map(|r| r.as_ref()).collect();
                let mut sums =
                    form.of_sums(&refs, &weights[..moments.len()], metric).ok_or_else(|| InkError::msg(format!("'{}' gave no '{metric}' of its runs' sum", form.name())))?;
                if bands.iter().any(|b| !b.is_empty()) {
                    let unit: Option<Vec<Measured>> = rates.as_ref().and_then(|_| {
                        let rows: Vec<Vec<f64>> =
                            (0..moved.len()).map(|j| weights[moments.len() + j].iter().zip(&weights[0]).map(|(a, b)| (a - b) / moved[j].3).collect()).collect();
                        form.of_sums(&refs, &rows, metric)
                    });
                    let smaller = form.linear_in_worst(metric).unwrap_or(false);
                    for (measured, band) in sums.iter_mut().zip(&bands) {
                        if band.is_empty() {
                            continue;
                        }
                        let Ok(value) = measured.value else { continue };
                        let within = band.iter().map(|&(k, w)| format!("{} within {}", self.doc.params[k].name, crate::claims::sig(w))).collect::<Vec<_>>().join(", ");
                        let off = unit.as_ref().and_then(|unit| {
                            band.iter().try_fold(0.0, |sum, &(k, w)| {
                                let one = match moved.iter().position(|m| m.0 == k) {
                                    Some(j) => *unit[j].value.as_ref().ok()?,
                                    None => return Some(sum),
                                };
                                let share = PROBED * if smaller { if one.is_finite() && one != 0.0 { w / one.abs() } else { 0.0 } } else { w * one.abs() };
                                share.is_finite().then_some(sum + share)
                            })
                        });
                        match off {
                            Some(off) => {
                                let (low, high) = match smaller {
                                    false => ((value - off).max(0.0f64.min(value)), value + off),
                                    true => (1.0 / (1.0 / value + off), if 1.0 / value - off > 0.0 { 1.0 / (1.0 / value - off) } else { f64::INFINITY }),
                                };
                                let mut rests: Vec<String> = Vec::new();
                                for s in self.doc.solves.iter().filter(|s| band.iter().any(|&(k, _)| s.owns.contains(&k))) {
                                    if let Some(n) = self.doc.ext[s.ext].form.provider(&self.doc).and_then(|p| p.note()).filter(|n| !rests.contains(n)) {
                                        rests.push(n);
                                    }
                                }
                                let rests = match rests.is_empty() {
                                    true => "what the model says its value rests on: a spinning body slowed or centred on its spin, a mass stated".to_string(),
                                    false => format!("what the model says its value rests on: {}", rests.join("; ")),
                                };
                                let (was_low, was_high) = measured.band.as_ref().map_or((value, value), |b| (b.low, b.high));
                                let mut parts = measured.band.as_ref().map_or(Vec::new(), |b| b.parts.clone());
                                parts.push(("what the model gives".into(), (high - value).max(value - low)));
                                measured.band = Some(crate::ext::Band {
                                    low: was_low - (value - low),
                                    high: was_high + (high - value),
                                    parts,
                                    basis: format!(
                                        "its loads are the model's, which it gives within a band ({within}): the response is linear in them, so the answer moves by each band's share of the response to that value alone"
                                    ),
                                    narrows: measured
                                        .band
                                        .as_ref()
                                        .map_or(Vec::new(), |b| b.narrows.clone())
                                        .into_iter()
                                        .chain([("what the model gives".to_string(), rests)])
                                        .collect(),
                                });
                            }
                            None => {
                                measured.value = Err(format!(
                                    "its loads are the model's, which it gives within a band, and how far that moves the answer is not found (a load that is no plain multiple of what the model gives, or a response with no value): {within}"
                                ));
                            }
                        }
                    }
                }
                let sig = crate::claims::sig;
                let ran: Vec<String> =
                    picked.iter().zip(&at).map(|(&k, ctx)| if k < moments.len() { sig(ctx.t) } else { format!("{} with one value the model gives moved", sig(ctx.t)) }).collect();
                let largest = !besides && picked.len() == 1 && moments.len() <= 2 && all.len() > 2;
                for (k, measured) in sums.iter_mut().enumerate() {
                    let decided = match largest {
                        true => "every moment's loads are those at one moment times a number, and the response is linear in the loads, so it is largest where they are: the claim is decided there".to_string(),
                        false => format!(
                            "every moment's loads are a weighted sum of those at {} of them (t = {}), and the response is linear in the loads, so each moment's is that sum of those {} runs, and the claim is decided at each",
                            picked.len(),
                            ran.join(", "),
                            picked.len()
                        ),
                    };
                    measured.warnings.push(format!(
                        "its answer at t = {}, the least favourable of the {} moments of the motion read: {decided}. The moments follow how fast the model's motion and loads change; between them nothing is bounded",
                        sig(all[moments[k]].0.t),
                        all.len(),
                    ));
                }
                Rc::new(sums)
            }
        };
        self.over.insert(key, found.clone());
        Ok(found)
    }

    pub fn metric_order(&self, m: &FormMetric) -> f64 {
        self.doc.registry.packages.iter().find(|p| p.name() == m.package).map_or(2.0, |p| p.metric_order(m.metric))
    }

    pub fn reach(&mut self, f: u32) -> Reach {
        let key = (f, self.scope(&[f]));
        if let Some(r) = self.answers.reaches.get(&key) {
            return *r;
        }
        let ahead = if self.plane { None } else { self.ahead.take_if(|(k, _)| *k == key) };
        let r = match (ahead, self.slab(f)) {
            (Some((_, r)), _) => r,
            (None, Some(s)) => crate::plane_reach(&self.doc.g, self.doc.domain(), s, &self.ctx),
            (None, None) => self.doc.reach(f, &self.ctx),
        };
        if !r.stopped && !reached() {
            self.answers.reaches.insert(key, r);
        }
        r
    }

    fn flat(&self, f: u32) -> bool {
        self.plane && !self.doc.g.value_depends_on(f, |v| v == Var::Z)
    }

    fn slab(&mut self, f: u32) -> Option<u32> {
        self.flat(f).then(|| crate::services::profile_slab(&mut self.doc.g, f))
    }

    pub fn in_plane<R>(&mut self, run: impl FnOnce(&mut Self) -> R) -> R {
        let kept = std::mem::take(&mut self.answers);
        self.plane = true;
        let out = run(self);
        self.plane = false;
        self.answers = kept;
        out
    }

    pub(crate) fn param_ways(&mut self, f: u32, ks: &[u32]) -> Vec<Option<i8>> {
        let key = (f, ks.to_vec());
        if let Some(w) = self.ways.get(&key) {
            return w.clone();
        }
        let tape = Tape::new(&self.doc.g, f);
        let w: Vec<Option<i8>> = ks.iter().map(|&k| tape.param_way(k)).collect();
        self.ways.insert(key, w.clone());
        w
    }

    pub(crate) fn subst(&mut self, f: u32, map: &[(Var, u32)]) -> u32 {
        let key = (f, map.to_vec());
        if let Some(&n) = self.substs.get(&key) {
            return n;
        }
        let n = self.doc.g.subst(f, map);
        self.substs.insert(key, n);
        n
    }

    fn uncached<T>(doc: &Doc, ctx: &Ctx, inputs: &mut HashMap<u32, Vec<u32>>, fs: &[u32], cache: &HashMap<(u32, Scope), T>) -> Vec<(u32, Scope)> {
        let mut todo: Vec<_> = fs.iter().map(|&f| (f, Scope::of(ctx, Self::inputs_of(doc, inputs, f)))).filter(|k| !cache.contains_key(k)).collect();
        todo.sort_unstable_by_key(|k| k.0);
        todo.dedup_by_key(|k| k.0);
        todo
    }

    pub fn reach_all(&mut self, fs: &[u32]) {
        use rayon::prelude::*;
        if ink_kernel::stop::reached() {
            return;
        }
        let todo = Self::uncached(&self.doc, &self.ctx, &mut self.inputs, fs, &self.answers.reaches);
        let slabs: Vec<Option<u32>> = todo.iter().map(|k| self.slab(k.0)).collect();
        let (g, window, ctx) = (&self.doc.g, self.doc.domain(), &self.ctx);
        let found: Option<Vec<Reach>> = todo
            .par_iter()
            .zip(slabs)
            .map(|(k, slab)| {
                (!ink_kernel::stop::reached()).then(|| match slab {
                    Some(s) => crate::plane_reach(g, window, s, ctx),
                    None => crate::reach_in(g, window, k.0, ctx),
                })
            })
            .collect();
        if let Some(found) = found.filter(|_| !ink_kernel::stop::reached()) {
            self.answers.reaches.extend(todo.into_iter().zip(found).filter(|(_, r)| !r.stopped));
        }
    }

    pub(crate) fn reach_ahead(&mut self, at: &Ctx, f: u32) -> Option<(u32, Scope)> {
        let key = (f, Scope::of(at, Self::inputs_of(&self.doc, &mut self.inputs, f)));
        (!self.answers.reaches.contains_key(&key)).then_some(key)
    }

    pub(crate) fn reach_search(&self, at: &Ctx, f: u32) -> ReachSearch {
        ReachSearch { tape: Arc::new(Tape::new(&self.doc.g, f)), window: self.doc.domain(), at: at.clone() }
    }

    pub(crate) fn found_ahead(&mut self, key: (u32, Scope), r: Reach) {
        if !r.stopped && !reached() {
            self.ahead = Some((key, r));
        }
    }

    pub(crate) fn seed_reach(&mut self, f: u32, r: Reach) {
        if self.plane {
            return;
        }
        let key = (f, self.scope(&[f]));
        if !self.answers.reaches.contains_key(&key) {
            self.found_ahead(key, r);
        }
    }

    pub fn bounds_all(&mut self, fs: &[u32]) {
        use rayon::prelude::*;
        self.reach_all(fs);
        if ink_kernel::stop::reached() {
            return;
        }
        let todo = Self::uncached(&self.doc, &self.ctx, &mut self.inputs, fs, &self.answers.boxes);
        let limit = Limit::current();
        let asked: Vec<(Arc<Tape>, Reach)> = todo
            .iter()
            .take_while(|_| !limit.reached())
            .map(|k| {
                let reach = self.reach(k.0);
                (self.clipped_to(k.0, reach), reach)
            })
            .collect();
        let found: Vec<_> = asked.par_iter().map(|(t, r)| if r.stopped { Err(Stopped) } else { ink_kernel::query::bounds_with_limit(t, &self.ctx, r.lo, r.hi, limit) }).collect();
        if !reached() {
            self.answers.boxes.extend(todo.into_iter().zip(found).filter_map(|(key, b)| b.ok().map(|b| (key, b))));
        }
    }

    pub fn at_point<R>(&mut self, at: Ctx, f: impl FnOnce(&mut Self) -> R) -> R {
        let whole = std::mem::replace(&mut self.ctx, at);
        let kept = self.answers.clone();
        let scope = (self.unsolved.clone(), self.motion);
        let out = f(self);
        (self.ctx, self.answers) = (whole, kept);
        (self.unsolved, self.motion) = scope;
        out
    }

    fn inputs_of<'a>(doc: &Doc, inputs: &'a mut HashMap<u32, Vec<u32>>, f: u32) -> &'a [u32] {
        inputs.entry(f).or_insert_with(|| {
            let mut reads: Vec<u32> = doc
                .g
                .reachable(&[f])
                .into_iter()
                .filter_map(|n| match doc.g.nodes[n as usize] {
                    Node::Var(Var::T) => Some(u32::MAX),
                    Node::Var(Var::Param(k)) => Some(k),
                    _ => None,
                })
                .collect();
            let params: Vec<usize> = reads.iter().filter(|&&k| k != u32::MAX).map(|&k| k as usize).collect();
            for i in doc.solves_under(&params) {
                let s = &doc.solves[i];
                reads.extend(s.reads.iter().map(|&k| k as u32));
                if s.on_t {
                    reads.push(u32::MAX);
                }
            }
            reads.sort_unstable();
            reads.dedup();
            reads
        })
    }

    pub(crate) fn scope(&mut self, fs: &[u32]) -> Scope {
        if let [f] = *fs {
            return Scope::of(&self.ctx, Self::inputs_of(&self.doc, &mut self.inputs, f));
        }
        let mut reads = Vec::new();
        for &f in fs {
            reads.extend_from_slice(Self::inputs_of(&self.doc, &mut self.inputs, f));
        }
        reads.sort_unstable();
        reads.dedup();
        Scope::of(&self.ctx, &reads)
    }

    pub fn whole(&mut self, f: u32) -> bool {
        self.reach(f).whole
    }

    pub fn clipped(&mut self, f: u32) -> Arc<Tape> {
        let r = self.reach(f);
        self.clipped_to(f, r)
    }

    fn clipped_to(&mut self, f: u32, r: Reach) -> Arc<Tape> {
        let key = (f, self.scope(&[f]));
        if let Some(t) = self.answers.tapes.get(&key) {
            return t.clone();
        }
        let c = self.clip_to(f, r);
        let t = Arc::new(Tape::new(&self.doc.g, c));
        if !r.stopped && !reached() {
            self.answers.tapes.insert(key, t.clone());
        }
        t
    }

    fn clip_to(&mut self, f: u32, r: Reach) -> u32 {
        let z = if self.flat(f) { (f64::NEG_INFINITY, f64::INFINITY) } else { (r.lo[2], r.hi[2]) };
        self.doc.clip(f, [r.lo[0], r.lo[1], z.0], [r.hi[0], r.hi[1], z.1])
    }

    pub fn bounds(&mut self, f: u32) -> Option<Bounds> {
        let reach = self.reach(f);
        self.bounds_in(f, reach).unwrap_or_else(|_| Some((reach.lo, reach.hi, max_extent(reach.lo, reach.hi))))
    }

    pub fn bounds_checked(&mut self, f: u32) -> Result<Option<Bounds>, Stopped> {
        let reach = self.reach(f);
        self.bounds_in(f, reach)
    }

    fn bounds_in(&mut self, f: u32, reach: Reach) -> Result<Option<Bounds>, Stopped> {
        if reach.stopped {
            return Err(Stopped);
        }
        let key = (f, self.scope(&[f]));
        if let Some(b) = self.answers.boxes.get(&key) {
            return Ok(*b);
        }
        let limit = Limit::current();
        let t = self.clipped_to(f, reach);
        let b = ink_kernel::query::bounds_with_limit(&t, &self.ctx, reach.lo, reach.hi, limit)?;
        if !reached() {
            self.answers.boxes.insert(key, b);
        }
        Ok(b)
    }

    pub fn proof_options(&self, res: Option<f64>, tol: f64) -> ProofOptions {
        let finest = if tol > 0.0 { 0.5 * tol } else { self.finest() };
        ProofOptions { res, finest, depth: ink_kernel::scope::PARAM_SPLITS, tol, boxes: self.search_boxes }
    }

    pub fn finest(&self) -> f64 {
        self.doc.finest()
    }

    pub fn prove(&mut self, f: u32, res: Option<f64>, tol: f64) -> (Proof, bool) {
        let opts = self.proof_options(res, tol);
        self.prove_with(f, &opts)
    }

    pub fn prove_except(&mut self, f: u32, except: Option<(u32, u32)>, res: Option<f64>, tol: f64) -> (Proof, bool, Arc<Tape>) {
        let opts = self.proof_options(res, tol);
        self.prove_except_with(f, except, &opts)
    }

    pub(crate) fn prove_except_with(&mut self, f: u32, except: Option<(u32, u32)>, opts: &ProofOptions) -> (Proof, bool, Arc<Tape>) {
        let Some(except) = except else {
            let (p, whole) = self.prove_with(f, opts);
            return (p, whole, self.clipped(f));
        };
        let (a, b) = except;
        let r = self.reach(crate::claims::subset_reach(a, b));
        let clip = self.clip_to(f, r);
        let tape = Arc::new(Tape::new(&self.doc.g, clip));
        let e = ink_kernel::query::Except { a: self.clipped(a), b: Arc::new(Tape::new(&self.doc.g, b)) };
        (prove_in(&tape, Some(&e), &self.ctx, r, opts), r.whole, tape)
    }

    pub fn prove_with(&mut self, f: u32, opts: &ProofOptions) -> (Proof, bool) {
        if (self.finding.is_some() || !self.ahead_at.is_empty()) && !self.plane {
            let key = (f, self.scope(&[f]));
            let at = (f, key.1.clone(), self.ctx.t.to_bits());
            if !self.ahead_at.is_empty() && !self.finding.as_ref().is_some_and(|w| w.at.contains_key(&at)) {
                let moments = std::mem::take(&mut self.ahead_at);
                self.prove_ahead(f, opts, &moments);
                self.ahead_at = moments;
            }
            if let Some(i) = self.finding.as_mut().and_then(|w| w.at.remove(&at)) {
                while self.finding.as_ref().is_some_and(|w| w.jobs[i].proof.is_none()) {
                    if !self.receive() {
                        self.forget_ahead();
                    }
                }
                if let Some(w) = &mut self.finding {
                    let j = &mut w.jobs[i];
                    let ((reach, a), (tape, proof, b)) = (j.reach.expect("its reach"), j.proof.take().expect("its proof"));
                    if j.opts == *opts {
                        let stopped = reach.stopped || proof.stopped();
                        if reached() || !stopped {
                            ink_kernel::cache::count_here(a + b);
                            if !stopped && !reached() {
                                self.answers.reaches.insert(key.clone(), reach);
                                self.answers.tapes.insert(key, tape);
                            }
                            return (proof, reach.whole);
                        }
                    }
                }
            }
        }
        let reach = self.reach(f);
        let tape = self.clipped_to(f, reach);
        (prove_in(&tape, None, &self.ctx, reach, opts), reach.whole)
    }

    pub(crate) fn prove_ahead(&mut self, f: u32, opts: &ProofOptions, moments: &[f64]) {
        let (field, window) = (Arc::new(Tape::new(&self.doc.g, f)), self.doc.domain());
        let reads = Self::inputs_of(&self.doc, &mut self.inputs, f);
        for &t in moments.iter().take_while(|_| !ink_kernel::stop::reached()) {
            let ctx = Ctx { t, ..self.ctx.clone() };
            let key = (f, Scope::of(&ctx, reads), t.to_bits());
            let w = self.finding.get_or_insert_with(Finding::new);
            if w.at.contains_key(&key) {
                continue;
            }
            let (i, field, at) = (w.jobs.len(), field.clone(), ctx.clone());
            w.at.insert(key, i);
            w.jobs.push(Job { f, ctx, opts: *opts, reach: None, proof: None });
            w.send(i, move || {
                let (r, n) = missing(|| crate::reach_of(&field, window, &at));
                Sent::Reach(r, n)
            });
        }
    }

    fn receive(&mut self) -> bool {
        let w = self.finding.as_mut().expect("proofs being found");
        let Some((i, sent)) = receive_before_stop(&w.rx) else { return false };
        match sent.unwrap_or_else(|p| std::panic::resume_unwind(p)) {
            Sent::Stopped if !ink_kernel::stop::reached() => return false,
            Sent::Stopped => {}
            Sent::Reach(..) if ink_kernel::stop::reached() => {}
            Sent::Reach(reach, n) => {
                let (f, ctx, opts) = (w.jobs[i].f, w.jobs[i].ctx.clone(), w.jobs[i].opts);
                w.jobs[i].reach = Some((reach, n));
                let c = self.clip_to(f, reach);
                let tape = Arc::new(Tape::new(&self.doc.g, c));
                let w = self.finding.as_mut().expect("proofs being found");
                w.send(i, move || {
                    let (p, n) = missing(|| prove_in(&tape, None, &ctx, reach, &opts));
                    Sent::Proof(tape, p, n)
                });
            }
            Sent::Proof(tape, proof, n) => w.jobs[i].proof = Some((tape, proof, n)),
        }
        true
    }

    pub(crate) fn forget_ahead(&mut self) {
        self.finding = None;
    }

    pub fn rigid(&mut self, it: &Item, moments: &[Ctx]) -> Option<(String, Rigid)> {
        let (body, xf) = it.instance.as_ref()?;
        self.rigid_at(body, xf, moments)
    }

    pub fn numbers(&self, xf: &crate::Xf) -> Option<Rigid> {
        let num = |n: u32| -> Option<f64> {
            if let Some((c, _)) = self.doc.g.enclosed_constant(n) {
                return Some(c);
            }
            if self.ctx.t_span.is_some() && self.doc.g.depends_on(n, |v| matches!(v, Var::T)) {
                return None;
            }
            if self.doc.g.depends_on(n, |v| matches!(v, Var::Param(k) if self.ctx.p_spans.get(k).is_some())) {
                return None;
            }
            Some(self.doc.scalar(n, &self.ctx))
        };
        let v: Vec<f64> = xf.r.iter().flatten().chain(&xf.t).map(|&n| num(n)).collect::<Option<_>>()?;
        Some(Rigid::from_entries(v.try_into().ok()?))
    }

    fn rigid_at(&mut self, body: &str, xf: &crate::Xf, moments: &[Ctx]) -> Option<(String, Rigid)> {
        let entries: Vec<u32> = xf.r.iter().flatten().copied().chain(xf.t).collect();
        let at = self.numbers(xf)?;
        let shape = self.doc.body(body)?.shape;
        let Some((lo, hi, _)) = self.bounds_checked(shape).ok()? else { return Some((body.to_string(), at)) };
        let turn = |at: &Rigid| moved(at, lo, hi) <= RIGID * max_extent(lo, hi);
        if !turn(&at) {
            return None;
        }
        if !moments.is_empty() && crate::claims::reads_t(self, &entries) {
            let tapes: Vec<Tape> = entries.iter().map(|&n| Tape::new(&self.doc.g, n)).collect();
            for c in moments {
                let v: Vec<f64> = tapes.iter().map(|tp| ink_core::eval::eval_point(tp, c, [0.0; 3])).collect();
                if !turn(&Rigid::from_entries(v.try_into().ok()?)) {
                    return None;
                }
            }
        }
        Some((body.to_string(), at))
    }

    pub fn item_bounds(&mut self, it: &Item) -> Option<(V3, V3, f64)> {
        let (local, f) = self.item_field(it);
        self.bounds(f).map(|b| Self::world_bounds(local, b))
    }

    fn world_bounds(local: Option<Local>, (lo, hi, h): Bounds) -> Bounds {
        let (lo, hi) = local.map_or((lo, hi), |l| l.world_box(lo, hi));
        (lo, hi, h)
    }

    fn item_field(&mut self, it: &Item) -> (Option<Local>, u32) {
        let local = self.local(it);
        let f = local.map_or_else(|| self.doc.placed_field(it), |l| l.shape);
        (local, f)
    }

    pub fn item_reach(&mut self, it: &Item) -> (Option<Local>, Reach) {
        let (local, f) = self.item_field(it);
        (local, self.reach(f))
    }

    pub fn item_bounds_checked(&mut self, it: &Item) -> Result<(Option<Bounds>, bool), Stopped> {
        let (local, f) = self.item_field(it);
        let reach = self.reach(f);
        let b = self.bounds_in(f, reach)?.map(|b| Self::world_bounds(local, b));
        Ok((b, reach.whole))
    }

    pub fn local(&mut self, it: &Item) -> Option<Local> {
        let (body, xf) = it.instance.as_ref()?;
        self.local_at(body, xf)
    }

    pub fn local_at(&mut self, body: &str, xf: &crate::Xf) -> Option<Local> {
        use ink_core::interval::{I, mag, sub_o};
        let (body, at) = self.rigid_at(body, xf, &[])?;
        let mut err = 0.0f64;
        for (&n, &x) in xf.r.iter().flatten().chain(&xf.t).zip(at.r.iter().flatten().chain(&at.t)) {
            if !x.is_finite() {
                return None;
            }
            if self.doc.g.as_const(n).is_none() {
                let e =
                    self.doc.g.enclosed_constant(n).map(|(_, b)| b).unwrap_or_else(|| ink_core::eval::eval_interval(&Tape::new(&self.doc.g, n), &self.ctx, [I::ENTIRE; 3], None));
                let d = mag(sub_o(e, I::point(x)));
                if !(e.lo.is_finite() && e.hi.is_finite() && d.is_finite()) {
                    return None;
                }
                err = err.max(d);
            }
        }
        let turn = ink_kernel::rigid::turn_bounds(&self.doc.g, &xf.r, &self.ctx)?;
        let det = ink_core::interval::un(ink_core::graph::UnOp::Abs, turn.det);
        let slack = turn.slack()?;
        let shape = self.doc.body(&body)?.shape;
        (det.lo > 0.0 && self.whole(shape)).then_some(Local { shape, at, det, slack, err })
    }

    pub fn thickness(&mut self, f: u32, res: Option<f64>) -> Option<Result<(V3, f64, f64), (f64, &'static str)>> {
        let (mut lo, mut hi, _) = self.bounds(f)?;
        if self.flat(f) {
            (lo[2], hi[2]) = (0.0, 0.0);
        }
        let cells = res.map_or(128.0, |h| max_extent(lo, hi) / h);
        let tape = self.clipped(f);
        let thinnest: Result<Option<(V3, f64)>, ink_kernel::stop::Stopped> = ink_kernel::cache::memo_region(
            ink_kernel::code(),
            "thickness",
            &[&tape],
            &self.ctx,
            (lo, hi),
            |fp| _ = fp.f64(cells),
            |c| ink_kernel::feature::thickness(&tape, c, lo, hi, cells),
        );
        let h = max_extent(lo, hi) / cells;
        Some(match thinnest {
            Ok(Some((at, t))) => Ok((at, t, h)),
            Ok(None) => Err((h, UNSAMPLED)),
            Err(_) => Err((h, STOPPED)),
        })
    }

    pub fn voids(&mut self, f: u32, res: Option<f64>, accuracy: f64) -> Result<Option<ink_kernel::voids::Voids>, InkError> {
        if self.flat(f) {
            return Ok(None);
        }
        self.reach(f).require_whole("shape")?;
        let Some((lo, hi, _)) = self.bounds_checked(f).map_err(|_| InkError::bounds_stopped("shape"))? else { return Ok(None) };
        let ext = max_extent(lo, hi);
        if let Some(h) = res
            && ext / h > COMPONENT_CELLS
        {
            return Err(InkError::msg(format!("res {h} gives {:.0} cells across the shape; the limit is {COMPONENT_CELLS}", ext / h)));
        }
        let tape = self.clipped(f);
        ink_kernel::cache::computed();
        Ok(Some(ink_kernel::voids::voids(&tape, &self.ctx, lo, hi, res.unwrap_or(ext / COMPONENT_CELLS), accuracy)))
    }

    pub fn components(&mut self, f: u32, res: Option<f64>) -> Result<Option<Components>, InkError> {
        let accuracy = self.accuracy();
        let Some(voids) = self.voids(f, res, accuracy)? else { return Ok(None) };
        let Some((lo, hi, _)) = self.bounds(f) else { return Ok(None) };
        let ext = max_extent(lo, hi);
        let tape = self.clipped(f);
        let mut h = res.unwrap_or(ext / 160.0);
        use ink_kernel::mesh::Limit;
        let limit = Limit { bricks: Limit::bricks_for(COMPONENT_TRIANGLES), search: Limit::samples_for(COMPONENT_TRIANGLES) };
        let checked = |h: f64| {
            let (mut at, mut limit) = (h, limit);
            loop {
                if let Some((m, mut u)) = ink_kernel::mesh::mesh_checked(&tape, &self.ctx, lo, hi, at, limit, 0.0) {
                    if at > h {
                        u.refused = h;
                    }
                    break (m, u, at);
                }
                at *= 2.0;
                limit.search *= 0.25;
            }
        };
        let (mut m, mut unresolved, mut made_at) = checked(h);
        while res.is_none() && unresolved.thinnest > 0.0 && made_at == h {
            let k = ((h / unresolved.thinnest).log2().floor().max(0.0) + 1.0).min(60.0);
            let finer = h / 2f64.powf(k);
            if ext / finer > COMPONENT_CELLS || (m.tris.len().max(1) as f64) * 4f64.powf(k) > COMPONENT_TRIANGLES {
                break;
            }
            h = finer;
            (m, unresolved, made_at) = checked(h);
        }
        Ok(Some(Components { analysis: ink_kernel::mesh::analyze(&m), unresolved, voids, res: made_at }))
    }

    pub fn moments(&mut self, shape: u32, rho: Option<u32>, res: Option<f64>) -> Option<ink_kernel::query::Measured> {
        self.moments_checked(shape, rho, res, false).ok().flatten()
    }

    pub fn moments_checked(&mut self, shape: u32, rho: Option<u32>, res: Option<f64>, inertia: bool) -> Result<Option<ink_kernel::query::Measured>, Stopped> {
        let found = self.per_body(if inertia { "inertia" } else { "mass" }, shape, rho.as_slice(), res, |v| {
            let rho = rho.map(|f| Tape::new(&v.doc.g, f));
            let accuracy = ink_kernel::query::ACCURACY;
            let asked = if inertia { ink_kernel::query::Until::Moments(accuracy) } else { ink_kernel::query::Until::Accuracy(accuracy) };
            let until = res.map_or(asked, ink_kernel::query::Until::Res);
            let r = v.reach(shape);
            if r.stopped {
                return Err(Stopped);
            }
            if r.whole && !v.flat(shape) {
                let t = Arc::new(Tape::new(&v.doc.g, shape));
                let bounds = ink_kernel::query::bounds_with_limit(&t, &v.ctx, r.lo, r.hi, Limit::current())?;
                return Ok(bounds.map(|(lo, hi, _)| crate::materials::weighed(&t, rho.as_ref(), &v.ctx, lo, hi, until)));
            }
            let bounds = v.bounds_in(shape, r)?;
            Ok(bounds.map(|(lo, hi, _)| ink_kernel::query::measured(&v.clipped_to(shape, r), &[rho.as_ref(), None], true, &v.ctx, lo, hi, until)))
        });
        (*found).clone()
    }

    pub fn per_body<T: 'static>(&mut self, what: &'static str, shape: u32, with: &[u32], res: Option<f64>, compute: impl FnOnce(&mut ModelView) -> T) -> Rc<T> {
        let fields: Vec<u32> = std::iter::once(shape).chain(with.iter().copied()).collect();
        let key = ((what, shape, with.to_vec(), res.map(f64::to_bits)), self.scope(&fields));
        if let Some(v) = self.answers.found.get(&key).cloned().and_then(|v| v.downcast::<T>().ok()) {
            return v;
        }
        let limit = Limit::current();
        let v = Rc::new(compute(self));
        if !limit.reached() {
            self.answers.found.insert(key, v.clone());
        }
        v
    }
}

type Found = (&'static str, u32, Vec<u32>, Option<u64>);

type RanKey = ((&'static str, String), Scope);

#[derive(Clone)]
struct Ran {
    how: RunOpts,
    last: Rc<dyn Outcome>,
    read: Rc<HashMap<(crate::ext::RunBits, &'static str, Option<String>), Measured>>,
}

fn read_of(out: &dyn Outcome, metric: &str, of: Option<&str>) -> Option<Measured> {
    let mut measured = out.metric_of(metric, of)?;
    if let Some(why) = out.failure() {
        measured.value = Err(why);
    }
    Some(measured)
}

#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub(crate) struct Scope(Vec<u64>);

impl Scope {
    fn of(ctx: &Ctx, reads: &[u32]) -> Scope {
        let mut key = Vec::with_capacity(4 * reads.len());
        for &r in reads {
            key.push(r as u64);
            if r == u32::MAX {
                key.push(ctx.t.to_bits());
                match ctx.t_span {
                    Some((a, b)) => key.extend([1, a.to_bits(), b.to_bits()]),
                    None => key.push(0),
                }
                continue;
            }
            key.push(ctx.params.get(r as usize).map_or(u64::MAX, |x| x.to_bits()));
            match ctx.p_spans.iter().find(|s| s.k == r) {
                Some(s) => key.extend([1, s.span.0.to_bits(), s.span.1.to_bits(), s.band.0.to_bits(), s.band.1.to_bits(), s.derived as u64]),
                None => key.push(0),
            }
        }
        Scope(key)
    }
}

fn missing<R>(run: impl FnOnce() -> R) -> (R, usize) {
    let before = ink_kernel::cache::here().0;
    let r = run();
    (r, ink_kernel::cache::here().0 - before)
}

pub(crate) fn receive_before_stop<T>(rx: &std::sync::mpsc::Receiver<T>) -> Option<T> {
    use std::sync::mpsc::RecvTimeoutError;
    loop {
        let stopped = ink_kernel::stop::reached();
        match rx.recv_timeout(std::time::Duration::from_millis(if stopped { 0 } else { 5 })) {
            Ok(value) => return Some(value),
            Err(RecvTimeoutError::Timeout) if stopped => return None,
            Err(RecvTimeoutError::Timeout) => {}
            Err(RecvTimeoutError::Disconnected) => panic!("a search sends what it found"),
        }
    }
}

struct Finding {
    tx: std::sync::mpsc::Sender<(usize, std::thread::Result<Sent>)>,
    rx: std::sync::mpsc::Receiver<(usize, std::thread::Result<Sent>)>,
    stop: Arc<std::sync::atomic::AtomicBool>,
    at: HashMap<(u32, Scope, u64), usize>,
    jobs: Vec<Job>,
}

struct Job {
    f: u32,
    ctx: Ctx,
    opts: ProofOptions,
    reach: Option<(Reach, usize)>,
    proof: Option<(Arc<Tape>, Proof, usize)>,
}

enum Sent {
    Reach(Reach, usize),
    Proof(Arc<Tape>, Proof, usize),
    Stopped,
}

impl Finding {
    fn new() -> Finding {
        let (tx, rx) = std::sync::mpsc::channel();
        Finding { tx, rx, stop: Default::default(), at: HashMap::new(), jobs: Vec::new() }
    }

    fn send(&self, i: usize, run: impl FnOnce() -> Sent + Send + 'static) {
        let (tx, stop) = (self.tx.clone(), self.stop.clone());
        ink_kernel::runners::spawn(move || {
            if !stop.load(std::sync::atomic::Ordering::Relaxed) {
                let sent = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| if ink_kernel::stop::reached() { Sent::Stopped } else { run() }));
                _ = tx.send((i, sent));
            }
        });
    }
}

impl Drop for Finding {
    fn drop(&mut self) {
        self.stop.store(true, std::sync::atomic::Ordering::Relaxed);
    }
}

pub(crate) struct ReachSearch {
    tape: Arc<Tape>,
    window: (V3, V3),
    at: Ctx,
}

impl ReachSearch {
    pub(crate) fn run(&self) -> Reach {
        crate::reach_of(&self.tape, self.window, &self.at)
    }
}

pub const RIGID: f64 = 1e-9;

pub const UNSAMPLED: &str =
    "no surface sample fell on it at this spacing. Its walls or pieces are thinner than about the spacing, so nothing was measured. A finer res samples them";

pub const STOPPED: &str = "the call's time limit passed before it was measured";

fn slack_of(at: &Rigid) -> f64 {
    let r = at.r;
    let s = (0..3).map(|i| (0..3).map(|j| ((0..3).map(|k| r[k][i] * r[k][j]).sum::<f64>() - if i == j { 1.0 } else { 0.0 }).abs()).sum::<f64>()).fold(0.0, f64::max);
    if s < 1.0 { s / (1.0 - s) } else { f64::INFINITY }
}

fn moved(at: &Rigid, lo: V3, hi: V3) -> f64 {
    let most = lo.into_iter().chain(hi).map(f64::abs).fold(0.0, f64::max);
    let r = at.r.iter().map(|row| row.iter().map(|x| x.abs()).sum::<f64>()).fold(0.0, f64::max);
    2.0 * r * slack_of(at) * most
}

#[derive(Clone, Copy, Debug)]
pub struct Local {
    pub shape: u32,
    pub at: Rigid,
    pub det: ink_core::interval::I,
    slack: f64,
    err: f64,
}

impl Local {
    pub fn world_box(&self, lo: V3, hi: V3) -> (V3, V3) {
        use ink_core::interval::{I, add_o, add_up, mul_up, sub_o};
        let widen = |(lo, hi): (V3, V3), w: f64| match w == 0.0 {
            true => (lo, hi),
            false => (lo.map(|x| sub_o(I::point(x), I::point(w)).lo), hi.map(|x| add_o(I::point(x), I::point(w)).hi)),
        };
        let most = |lo: V3, hi: V3| lo.into_iter().chain(hi).map(f64::abs).fold(0.0, f64::max);
        let (lo, hi) = widen((lo, hi), mul_up(self.slack, most(lo, hi)));
        let y = most(lo, hi);
        widen(self.at.aabb(lo, hi), mul_up(self.err, add_up(1.0, mul_up(3.0, y))))
    }

    pub fn off(&self, lo: V3, hi: V3, reach: f64) -> f64 {
        let (lo, hi) = (lo.map(|x| x - reach), hi.map(|x| x + reach));
        moved(&self.at, lo, hi) + slack_of(&self.at) * reach
    }

    pub fn integral(&self, x: f64) -> f64 {
        x / self.det.mid()
    }
}

#[cfg(test)]
mod asked_tests {
    use super::*;
    use crate::{Claim, Value};

    fn view(src: &str) -> ModelView {
        static CORE: crate::Registry = crate::Registry::new(&[]);
        let doc = crate::Doc::load_str_in(&CORE, src, "t", std::path::Path::new("."), &[]).unwrap();
        let (ctx, _) = doc.ctx_at(&[], 0.0).unwrap();
        ModelView::new(doc, ctx)
    }

    #[test]
    fn a_stopped_reach_found_ahead_is_not_reused() {
        let mut v = view("(import \"std\")\n(body part (shape (move (box 2 2 2) 2000 0 0)))");
        let shape = v.doc.body("part").unwrap().shape;
        let at = v.ctx.clone();
        let key = v.reach_ahead(&at, shape).unwrap();
        let (lo, hi) = v.doc.domain();
        v.found_ahead(key, Reach { lo, hi, whole: false, stopped: true });
        let found = v.reach(shape);
        assert!(found.whole && !found.stopped && found.lo[0] > hi[0], "{found:?}");
    }

    #[test]
    fn a_subset_searches_no_reach_of_its_own_field() {
        let src = "(import \"std\")\n(t-span 0 1s)\n(body pin (shape (box 1 1 1)))\n(body ring (shape (cylinder-z 10 2)))\n\
                   (assembly root (instance p pin (at (move 5 0 1) (rot-z (* 360 (/ t 1s))))) (instance r ring (at)))\n\
                   (require inside (subset (shape-of root/p) (shape-of root/r)))";
        let mut v = view(src);
        v.set_motion(v.doc.t_span).unwrap();
        let r = crate::claims::run_asserts(&mut v, None, false, crate::claims::ClaimOptions::default()).unwrap();
        assert_eq!(r.asserts.len(), 1);
        let Claim::Subset(a, b) = v.doc.asserts[0].claim else { panic!("a subset") };
        let f = crate::claims::subset_field(&mut v.doc.g, a, b);
        assert!(v.answers.tapes.keys().any(|k| k.0 == a), "a's own field is clipped to its reach");
        assert!(!v.answers.tapes.keys().any(|k| k.0 == f), "the subset's field was clipped to a reach of its own");
    }

    #[test]
    fn a_moments_proof_found_ahead_is_the_one_found_there() {
        let src = "(import \"std\")\n(t-span 0 1s)\n(param w 2 (tol -.05 .05))\n(body cube (shape (box w w w)))\n\
                   (assembly root (instance a cube) (instance b cube (at (move (- 10 (* 9mm/s t)) 0 0))))";
        let at = |t: f64| {
            let mut v = view(src);
            v.set_motion(v.doc.t_span).unwrap();
            v.scope_question().unwrap();
            let items = v.doc.items("root").unwrap();
            let (a, b) = (v.doc.placed_field(&items[0]), v.doc.placed_field(&items[1]));
            let f = v.doc.g.max(a, b);
            v.set_moment(t).unwrap();
            (v, f)
        };
        let moments = crate::claims::samples((0.0, 1.0));
        let (mut v, f) = at(moments[0]);
        let opts = v.proof_options(None, 0.05);
        v.prove_ahead(f, &opts, &moments[1..]);
        let begun = |v: &ModelView| v.finding.as_ref().map_or(0, |w| w.at.len());
        assert_eq!(begun(&v), moments.len() - 1);
        let mut fails = 0;
        for &t in &moments[1..] {
            v.set_moment(t).unwrap();
            let ahead = v.prove_with(f, &opts);
            let (mut w, g) = at(t);
            assert_eq!(format!("{ahead:?}"), format!("{:?}", w.prove_with(g, &opts)), "at t = {t}");
            fails += usize::from(ahead.0.disproven());
        }
        assert!(begun(&v) == 0 && fails == 2, "{fails} moments fail");
        let t = moments[3];
        v.prove_ahead(f, &opts, &[t]);
        v.set_moment(t).unwrap();
        let finer = v.proof_options(None, 0.01);
        let (mut w, g) = at(t);
        assert_eq!(format!("{:?}", v.prove_with(f, &finer)), format!("{:?}", w.prove_with(g, &finer)));
    }

    #[test]
    fn a_proof_found_ahead_that_panics_is_raised_by_the_view() {
        let mut v = view("(def n 1)");
        let w = v.finding.insert(Finding::new());
        w.send(0, || panic!("a search's bug"));
        assert!(std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| v.receive())).is_err());
    }

    #[test]
    fn a_fact_reading_a_solved_param_is_refused() {
        let v = view("(def e (estimate-when 2 (> 1 0) \"why\"))\n(def n (+ 2 3))");
        let of = |name: &str| {
            let Some(Value::Field(value, _)) = v.doc.def(name).cloned() else { panic!("{name} is no field") };
            crate::Stated { what: name.into(), under: vec![], frame: None, value, unit: None, file: "t".into(), line: 1 }
        };
        assert_eq!(v.stated(&of("n")), Ok((5.0, None)));
        let refused = v.stated(&of("e")).expect_err("e reads the estimate's guard");
        assert!(refused.contains("which ink works out at a run"), "{refused}");
    }
}
