use crate::InkError;
use crate::claims::{self, Check, ClaimOptions, Status};
use crate::motion::{self, Asked, Found, Search};
use crate::pairs::{self, Framed};
use crate::view::{ModelView, receive_before_stop};
use crate::{Claim, Inexact, Item, PlacedRelation};
use ink_core::V3;
use ink_core::eval::Ctx;
use ink_core::tape::Tape;
use ink_kernel::query::{self, Verdict, max_extent};
use ink_kernel::ranged::{self, Proof, ProofOptions};
use ink_kernel::stop::reached;
use std::collections::HashMap;
use std::sync::Arc;
use std::time::{Duration, Instant};

#[derive(Default)]
pub struct Plan {
    pub accuracy: f64,
    pub planning_incomplete: bool,
    pub unsolved_items: Vec<(String, InkError)>,
    pub unbounded_items: Vec<String>,
    pub apart: usize,
    pub boxed_apart: usize,
    pub relations: Vec<PlacedRelation>,
    pub one_moment: Vec<(String, f64)>,
    items: Vec<Item>,
    candidates: Vec<(usize, usize)>,
    regions: Vec<(V3, V3)>,
    boxed: Vec<bool>,
    facts: Vec<Facts>,
    zones: Vec<Option<u32>>,
    unsolved: Vec<Option<String>>,
    riding: Vec<bool>,
    questions: Vec<Question>,
    asks: Vec<(usize, usize, Option<Framed>)>,
    tols: Vec<f64>,
    planned_motion: Option<(f64, f64)>,
    planned_ctx: Option<Ctx>,
}

pub struct Pair {
    pub items: [String; 2],
    pub zones: Vec<usize>,
    pub relations: Vec<usize>,
    pub inexact: Inexact,
    pub whole: bool,
    pub accuracy_by: Option<claims::AccuracyBy>,
    pub answer: Answer,
    pub ms: Option<f64>,
    pub cached: Option<bool>,
    pub one_moment: Option<f64>,
}

pub enum Answer {
    Still { check: Check, volume: Option<Volume> },
    Moving { check: Check },
    NotBegun,
    Unsolved(String),
}

pub struct Volume {
    pub estimate: f64,
}

impl Pair {
    pub fn overlaps(&self) -> bool {
        self.status() == Status::Fails
    }

    pub fn status(&self) -> Status {
        match &self.answer {
            Answer::Still { check, .. } | Answer::Moving { check, .. } => check.status,
            Answer::NotBegun | Answer::Unsolved(_) => Status::Unknown,
        }
    }
}

struct Facts {
    items: [String; 2],
    zones: Vec<usize>,
    relations: Vec<usize>,
    inexact: Inexact,
    whole: bool,
    one_moment: Option<f64>,
    accuracy_by: Option<claims::AccuracyBy>,
    world: Option<u32>,
}

impl Facts {
    fn pair(&self, answer: Answer, ms: Option<f64>, cached: Option<bool>) -> Pair {
        Pair {
            items: self.items.clone(),
            zones: self.zones.clone(),
            relations: self.relations.clone(),
            inexact: self.inexact.clone(),
            whole: self.whole,
            accuracy_by: self.accuracy_by.clone(),
            answer,
            ms,
            cached,
            one_moment: self.one_moment,
        }
    }
}

struct Question {
    node: u32,
    region: (V3, V3),
    framed: bool,
    tol: f64,
    except: Option<(u32, u32)>,
}

fn clipped_overlap(v: &mut ModelView, f: u32, zone: Option<u32>, (lo, hi): (V3, V3)) -> (u32, Option<(u32, u32)>) {
    match zone {
        None => (v.doc.clip(f, lo, hi), None),
        Some(z) => {
            let h = claims::subset_field(&mut v.doc.g, f, z);
            (v.doc.clip(h, lo, hi), Some((v.doc.clip(f, lo, hi), z)))
        }
    }
}

fn placed_fields(v: &mut ModelView, items: &[Item], (i, j): (usize, usize)) -> (u32, u32) {
    (v.doc.placed_field(&items[i]), v.doc.placed_field(&items[j]))
}

fn placed_intersection(v: &mut ModelView, items: &[Item], pair: (usize, usize)) -> u32 {
    let (a, b) = placed_fields(v, items, pair);
    v.doc.g.max(a, b)
}

fn reads_inexact(seen: &mut HashMap<u32, bool>, v: &ModelView, certified: &[u32], f: u32) -> bool {
    *seen.entry(f).or_insert_with(|| v.doc.inexact(&[f], certified).any())
}

pub fn default_items(v: &mut ModelView) -> Result<Vec<Item>, InkError> {
    let d = &v.doc;
    if d.body("root").is_none() && d.assembly("root").is_none() && d.assemblies.iter().any(|a| a.instances.iter().any(|i| d.body(&i.child).is_some())) {
        return Err(InkError::msg("the file has no root and its bodies sit unplaced: name an assembly, --target NAME, or write (assembly root ...) placing the parts"));
    }
    Ok(v.doc.default_items()?)
}

pub fn plan(v: &mut ModelView, all: Vec<Item>, target: Option<&crate::Target>, res: Option<f64>, accuracy: Option<f64>) -> Result<Plan, InkError> {
    if all.len() < 2 {
        return Err(InkError::msg("interfere needs a target with at least two instances"));
    }
    if reached() {
        return Ok(Plan { accuracy: accuracy.unwrap_or_else(|| v.accuracy()), planning_incomplete: true, ..Default::default() });
    }
    v.scope_question()?;
    let (planned_motion, planned_ctx) = (v.motion, v.ctx.clone());
    let given = accuracy;
    let accuracy = accuracy.unwrap_or_else(|| v.accuracy());
    let stopped = || Ok(Plan { accuracy, planning_incomplete: true, ..Default::default() });
    let (mut items, mut unsolved_items, mut item_motion) = (Vec::new(), Vec::new(), Vec::new());
    for it in all {
        if reached() {
            return stopped();
        }
        let motion = motion::FieldMotion::of_item(v, &it);
        let reads = v.doc.placed_reads(std::slice::from_ref(&it));
        match v.refusal(&reads).filter(|_| motion == motion::FieldMotion::Still) {
            Some(e) => unsolved_items.push((it.label.clone(), e)),
            None => {
                items.push(it);
                item_motion.push(motion);
            }
        }
    }
    let relations = target.map_or_else(Vec::new, |t| v.doc.relations_of(t));
    let covers = |end: &str, label: &str| label == end || label.starts_with(&format!("{end}/"));
    let relating = |p: &str, q: &str| -> Vec<usize> {
        (0..relations.len())
            .filter(|&k| {
                let (a, b) = (&relations[k].a, &relations[k].b);
                (covers(a, p) && covers(b, q)) || (covers(a, q) && covers(b, p))
            })
            .collect()
    };
    let zone = |k: usize| relations[k].zone;
    let certified = v.certified();
    let mut seen: HashMap<u32, bool> = HashMap::new();
    let measured: Vec<bool> = items.iter().map(|it| v.doc.placed_reads(std::slice::from_ref(it)).into_iter().any(|f| reads_inexact(&mut seen, v, &certified, f))).collect();
    let (mut bounds, mut whole, mut over) = (Vec::with_capacity(items.len()), Vec::with_capacity(items.len()), Vec::with_capacity(items.len()));
    for (b, w, o) in motion::boxes_of(v, &items, &item_motion) {
        bounds.push(b);
        whole.push(w);
        over.push(o);
    }
    if reached() {
        return stopped();
    }
    let mut fields = v.doc.placed_reads(&items);
    fields.extend(relations.iter().filter_map(|r| r.zone));
    let scope = crate::validity::scope(v);
    let mut made_of: HashMap<u32, Vec<Option<(String, f64)>>> = HashMap::new();
    let parts: Vec<Vec<Option<(String, f64)>>> = items.iter().map(|it| made_of.entry(it.shape).or_insert_with(|| v.doc.parts_of(it.shape)).clone()).collect();
    let finest = given.or_else(|| parts.iter().flatten().flatten().map(|t| t.1).reduce(f64::min)).map_or(accuracy, |t| t.min(accuracy));
    crate::validity::refuse(&v.doc, &scope, &fields, bounds.iter().flatten().map(|b| (b.0, b.1)), res.unwrap_or(finest).min(finest))?;
    let exact: Vec<bool> = measured.iter().map(|m| !m).collect();
    let (candidates, boxed_apart, among) = pairs::candidate_pairs(&bounds, &whole, &over, &[&exact]);
    if reached() {
        return stopped();
    }
    drop(over);
    let apart = among[0];
    let open: Vec<u32> = candidates.iter().filter(|&&(i, j)| !whole[i] && !whole[j]).map(|&pair| placed_intersection(v, &items, pair)).collect();
    v.reach_all(&open);
    if reached() {
        return stopped();
    }
    let mut regions = Vec::with_capacity(candidates.len());
    let mut pair_whole = Vec::with_capacity(candidates.len());
    for &c in &candidates {
        if reached() {
            return stopped();
        }
        let (r, w) = pair_region(v, &items, c, &bounds, &whole);
        regions.push(r);
        pair_whole.push(w);
    }
    let boxed: Vec<bool> = candidates.iter().map(|&(i, j)| whole[i] || whole[j]).collect();
    let mut pair_relations = Vec::with_capacity(candidates.len());
    let mut pair_zones = Vec::with_capacity(candidates.len());
    let mut pair_inputs: Vec<Vec<u32>> = Vec::with_capacity(candidates.len());
    let mut zones: Vec<Option<u32>> = Vec::with_capacity(candidates.len());
    let mut unsolved: Vec<Option<String>> = vec![None; candidates.len()];
    let groups: Vec<Option<usize>> = match v.motion {
        Some(span) => items.iter().zip(&item_motion).map(|(it, &m)| if m == motion::FieldMotion::UnboundedSpeed { None } else { motion::rigid_group(v, it, span) }).collect(),
        None => vec![Some(0); items.len()],
    };
    let rides = |i: usize, j: usize| match (groups[i], groups[j]) {
        (Some(m), Some(n)) => m > 0 && m == n && items[i].links[m - 1].path == items[j].links[m - 1].path,
        _ => false,
    };
    let mut moving: Vec<bool> = Vec::with_capacity(candidates.len());
    let mut riding: Vec<bool> = Vec::with_capacity(candidates.len());
    for (k, &(i, j)) in candidates.iter().enumerate() {
        if reached() {
            return stopped();
        }
        let rs = relating(&items[i].label, &items[j].label);
        let zs: Vec<_> = rs.iter().copied().filter(|&k| zone(k).is_some()).collect();
        let mut inputs = v.doc.placed_reads(&items[i..=i]);
        inputs.extend(v.doc.placed_reads(&items[j..=j]));
        moving.push(item_motion[i] != motion::FieldMotion::Still || item_motion[j] != motion::FieldMotion::Still);
        riding.push(moving[k] && rides(i, j));
        let z = zs.iter().filter_map(|&k| zone(k)).reduce(|a, b| v.doc.g.min(a, b));
        if let Some(z) = z {
            let zone_moves = motion::FieldMotion::of(v, z) != motion::FieldMotion::Still;
            moving[k] |= zone_moves;
            riding[k] &= !zone_moves;
            if let Some(e) = v.refusal(&[z]).filter(|_| !zone_moves) {
                let (a, b) = (&relations[zs[0]].a, &relations[zs[0]].b);
                unsolved[k] = Some(format!("contact zone of '{a}' and '{b}': {}", e.message));
            }
            inputs.push(z);
        }
        zones.push(z);
        pair_inputs.push(inputs);
        pair_relations.push(rs);
        pair_zones.push(zs);
    }
    let at = v.unspanned_moment().filter(|_| claims::model_reads_t(v));
    let pair_one_moment: Vec<Option<f64>> = pair_inputs.iter().map(|inputs| at.and_then(|_| claims::one_moment_of(v, inputs))).collect();
    let mut one_moment: Vec<(String, f64)> = Vec::new();
    for (k, &(i, j)) in candidates.iter().enumerate() {
        if let Some(t) = pair_one_moment[k] {
            one_moment.push((format!("pair {} & {}", items[i].label, items[j].label), t));
        }
    }
    if let Some(t) = at {
        for (i, it) in items.iter().enumerate() {
            let named = candidates.iter().enumerate().any(|(k, &(a, b))| (a == i || b == i) && pair_one_moment[k].is_some());
            let reads = v.doc.placed_reads(std::slice::from_ref(it));
            if !named && claims::one_moment_of(v, &reads).is_some() {
                one_moment.push((format!("instance {}", it.label), t));
            }
        }
    }
    let zone_inexact: Vec<bool> = zones.iter().map(|z| z.is_some_and(|z| reads_inexact(&mut seen, v, &certified, z))).collect();
    let (tols, mut pair_by): (Vec<f64>, Vec<_>) = candidates
        .iter()
        .map(|&(i, j)| match given {
            Some(x) => (x, Some(claims::AccuracyBy::Run)),
            None => {
                let (tol, parts) = claims::finest(accuracy, parts[i].iter().chain(&parts[j]).cloned());
                (tol, Some(parts).filter(|p| !p.is_empty()).map(claims::AccuracyBy::Tolerance))
            }
        })
        .unzip();
    let facts: Vec<Facts> = (0..candidates.len())
        .map(|k| {
            let (i, j) = candidates[k];
            let inexact = match measured[i] || measured[j] || zone_inexact[k] {
                true => v.doc.inexact(&pair_inputs[k], &certified),
                false => Inexact::default(),
            };
            Facts {
                items: [items[i].label.clone(), items[j].label.clone()],
                zones: pair_zones[k].clone(),
                relations: pair_relations[k].clone(),
                inexact,
                whole: pair_whole[k],
                one_moment: pair_one_moment[k],
                accuracy_by: pair_by[k].take(),
                world: None,
            }
        })
        .collect();
    let still: Vec<usize> = (0..candidates.len()).filter(|&k| (!moving[k] || riding[k]) && unsolved[k].is_none()).collect();
    let mut plan = Plan {
        accuracy,
        planning_incomplete: false,
        unsolved_items,
        unbounded_items: items.iter().zip(&whole).filter(|(_, w)| !**w).map(|(it, _)| it.label.clone()).collect(),
        apart,
        boxed_apart,
        relations,
        one_moment,
        items,
        candidates,
        regions,
        boxed,
        facts,
        zones,
        unsolved,
        riding,
        questions: Vec::new(),
        asks: Vec::with_capacity(still.len()),
        tols,
        planned_motion,
        planned_ctx: Some(planned_ctx),
    };
    let mut asked: HashMap<(u32, u64), usize> = HashMap::new();
    for &k in &still {
        if reached() {
            break;
        }
        let world = plan.world_question(v, k);
        plan.facts[k].world = Some(world.node);
        let (i, j) = plan.candidates[k];
        let parts: Option<Vec<(u32, &str)>> =
            plan.facts[k].zones.iter().map(|&z| plan.relations[z].local.filter(|l| l.b.is_none()).map(|l| (l.a, plan.relations[z].a.as_str()))).collect();
        let frame = parts.filter(|_| plan.facts[k].whole && !plan.facts[k].inexact.any()).and_then(|p| pairs::framed(v, &plan.items[i], &plan.items[j], &p, plan.tols[k]));
        let Some(fr) = frame else {
            if plan.riding[k] {
                continue;
            }
            plan.questions.push(world);
            plan.asks.push((k, plan.questions.len() - 1, None));
            continue;
        };
        let (fa, fb) = (fr.items[0].0, fr.items[1].0);
        let f = v.doc.g.max(fa, fb);
        let (node, except) = clipped_overlap(v, f, fr.zone, fr.region);
        let question = Question { node, except, region: fr.region, tol: plan.tols[k], framed: true };
        if plan.riding[k] && claims::reads_t(v, &[question.node]) {
            continue;
        }
        let q = *asked.entry((question.node, question.tol.to_bits())).or_insert_with(|| {
            plan.questions.push(question);
            plan.questions.len() - 1
        });
        plan.asks.push((k, q, Some(fr)));
    }
    Ok(plan)
}

fn pair_region(v: &mut ModelView, items: &[Item], (i, j): (usize, usize), bounds: &[Option<(V3, V3, f64)>], whole: &[bool]) -> ((V3, V3), bool) {
    let (mut lo, mut hi) = ([f64::NEG_INFINITY; 3], [f64::INFINITY; 3]);
    for k in [i, j].into_iter().filter(|&k| whole[k]) {
        let (a, b, _) = bounds[k].unwrap();
        lo = std::array::from_fn(|d| lo[d].max(a[d]));
        hi = std::array::from_fn(|d| hi[d].min(b[d]));
    }
    let mut w = whole[i] || whole[j];
    if !w {
        let f = placed_intersection(v, items, (i, j));
        let r = v.reach(f);
        (lo, hi, w) = (r.lo, r.hi, r.whole);
    }
    let pad = 1e-6 * max_extent(lo, hi).max(1e-9);
    ((lo.map(|v| v - pad), hi.map(|v| v + pad)), w)
}

pub type Row<'a> = dyn Fn(&Pair) -> Option<serde_json::Value> + Sync + 'a;

fn report(p: Pair, row: &Row) -> Pair {
    let mut done = serde_json::json!({"done": p.items, "status": p.status().as_str(), "ms": p.ms});
    if let Some(r) = row(&p) {
        done["row"] = r;
    }
    claims::progress(done);
    p
}

const AHEAD: usize = 64;

type Judged = (usize, std::thread::Result<Option<crate::Reach>>, bool);

enum Judgement {
    Region(crate::Reach),
    Search(crate::view::ReachSearch),
}

struct Judging {
    tx: std::sync::mpsc::Sender<Judged>,
    rx: std::sync::mpsc::Receiver<Judged>,
    res: Option<f64>,
    stop: Arc<std::sync::atomic::AtomicBool>,
    sent: usize,
    pending: HashMap<usize, PendingJudgement>,
}

struct PendingJudgement {
    key: (u32, crate::view::Scope),
    answer: Option<(Option<crate::Reach>, bool)>,
}

impl Judging {
    fn new(res: Option<f64>) -> Judging {
        let (tx, rx) = std::sync::mpsc::channel();
        Judging { tx, rx, res, stop: Default::default(), sent: 0, pending: HashMap::new() }
    }

    fn before(&mut self, plan: &Plan, v: &mut ModelView, moving: &[usize], p: usize) -> bool {
        while self.sent < moving.len().min(p + 1 + AHEAD) && !reached() {
            let q = self.sent;
            if let Some((key, judgement)) = plan.judge_ahead(v, moving[q], self.res) {
                let answer = match judgement {
                    Judgement::Region(r) => Some((Some(r), false)),
                    Judgement::Search(search) => {
                        judge(q, move || search.run(), &self.tx, &self.stop);
                        None
                    }
                };
                self.pending.insert(q, PendingJudgement { key, answer });
            }
            self.sent += 1;
        }
        if !self.pending.contains_key(&p) {
            return false;
        }
        while self.pending[&p].answer.is_none() {
            let Some((q, r, computed)) = receive_before_stop(&self.rx) else { return false };
            let r = r.unwrap_or_else(|p| std::panic::resume_unwind(p));
            self.pending.get_mut(&q).expect("judgement begun").answer = Some((r, computed));
        }
        let PendingJudgement { key, answer } = self.pending.remove(&p).expect("judgement begun");
        let (r, computed) = answer.expect("its judgement is back");
        if let Some(r) = r {
            v.found_ahead(key, r);
        }
        computed
    }
}

impl Drop for Judging {
    fn drop(&mut self) {
        self.stop.store(true, std::sync::atomic::Ordering::Relaxed);
    }
}

fn judge(q: usize, search: impl FnOnce() -> crate::Reach + Send + 'static, tx: &std::sync::mpsc::Sender<Judged>, stop: &Arc<std::sync::atomic::AtomicBool>) {
    let (tx, stop) = (tx.clone(), stop.clone());
    ink_kernel::runners::spawn(move || {
        let before = ink_kernel::cache::here().0;
        let begun = || !stop.load(std::sync::atomic::Ordering::Relaxed) && !reached();
        let r = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| begun().then(search)));
        _ = tx.send((q, r, ink_kernel::cache::here().0 > before));
    });
}

type Sent = (usize, std::thread::Result<Found>, Duration, bool);

fn beside(k: usize, search: impl FnOnce() -> Found + Send + 'static, tx: &std::sync::mpsc::Sender<Sent>) {
    let tx = tx.clone();
    ink_kernel::runners::spawn(move || {
        let start = Instant::now();
        let found = std::panic::catch_unwind(std::panic::AssertUnwindSafe(search));
        _ = tx.send((k, found, start.elapsed(), !ink_kernel::cache::here().1));
    });
}

pub fn at_one_moment(v: &mut ModelView) -> Vec<String> {
    let mut out: Vec<String> = Vec::new();
    if !claims::model_reads_t(v) || v.motion_over(v.doc.spans_hull()).is_err() || v.unspanned_moment().is_none() {
        return out;
    }
    let placed: std::collections::HashSet<String> =
        v.doc.assemblies.iter().flat_map(|a| a.instances.iter()).flat_map(|i| [Some(i.child.clone()), v.doc.assembly(&i.child).and_then(|c| c.of.clone())]).flatten().collect();
    let tops: Vec<String> = v.doc.assemblies.iter().filter(|a| a.of.is_none() && !placed.contains(&a.name) && a.name != "root").map(|a| a.name.clone()).collect();
    for name in std::iter::once(None).chain(tops.into_iter().map(Some)) {
        let items = match &name {
            None => default_items(v),
            Some(n) => v.doc.items(n).map_err(InkError::from),
        };
        let target = v.doc.target(name.as_deref().unwrap_or("root"));
        let Ok(items) = items else { continue };
        let mut reads = v.doc.placed_reads(&items);
        reads.extend(target.as_ref().map_or_else(Vec::new, |t| v.doc.relations_of(t)).iter().filter_map(|r| r.zone));
        if claims::one_moment_of(v, &reads).is_none() {
            continue;
        }
        let Ok(p) = plan(v, items, target.as_ref(), None, None) else { continue };
        for (what, _) in p.one_moment {
            if !out.contains(&what) {
                out.push(what);
            }
        }
    }
    out
}

#[derive(Clone, Copy)]
enum ParamScope {
    Point(f64),
    Span(f64, f64),
}

fn param_scope(ctx: &Ctx, k: u32, include_derived_band: bool) -> Option<ParamScope> {
    let finite_span = |(lo, hi): (f64, f64)| (lo.is_finite() && hi.is_finite() && lo <= hi).then_some((lo, hi));
    match ctx.p_spans.iter().find(|s| s.k == k) {
        Some(s) => {
            let (s_lo, s_hi) = finite_span(s.span)?;
            let (lo, hi) = if include_derived_band && s.derived {
                let (b_lo, b_hi) = finite_span(s.band)?;
                (s_lo.min(b_lo), s_hi.max(b_hi))
            } else {
                (s_lo, s_hi)
            };
            Some(ParamScope::Span(lo, hi))
        }
        None => {
            let x = ctx.params.get(k as usize).copied()?;
            x.is_finite().then_some(ParamScope::Point(x))
        }
    }
}

fn params_within(doc: &crate::Doc, roots: &[u32], cur: &Ctx, planned: &Ctx) -> bool {
    let mut ks: Vec<usize> = doc.params_read(roots);
    for s in doc.solves_under(&ks) {
        ks.extend(&doc.solves[s].reads);
        ks.extend(&doc.solves[s].owns);
    }
    ks.sort_unstable();
    ks.dedup();
    ks.into_iter().all(|k| match (param_scope(planned, k as u32, false), param_scope(cur, k as u32, true)) {
        (Some(ParamScope::Point(p)), Some(ParamScope::Point(c))) => p == c,
        (Some(ParamScope::Span(p_lo, p_hi)), Some(ParamScope::Span(c_lo, c_hi))) => p_lo <= c_lo && c_lo <= c_hi && c_hi <= p_hi,
        _ => false,
    })
}

impl Plan {
    pub fn estimates(&self, v: &mut ModelView) -> serde_json::Map<String, serde_json::Value> {
        let mut out = serde_json::Map::new();
        for (k, &pair) in self.candidates.iter().enumerate().take_while(|_| !reached()).filter(|(k, _)| self.unsolved[*k].is_none()) {
            let (fa, fb) = placed_fields(v, &self.items, pair);
            out.insert(self.facts[k].items.join(" ~ "), crate::cost::proof(v, &[fa, fb]).json());
        }
        out
    }

    fn proven_box(&self, v: &mut ModelView, k: usize, res: Option<f64>) -> Option<motion::ProvenBox> {
        let planned_span = self.planned_motion?;
        let planned_ctx = self.planned_ctx.as_ref()?;
        let cur_span = v.motion?;
        if !(planned_span.0 <= cur_span.0 && cur_span.0 <= cur_span.1 && cur_span.1 <= planned_span.1) {
            return None;
        }
        if v.ctx.t_span.is_some() || planned_ctx.t_span.is_some() {
            return None;
        }
        if !self.boxed[k] || self.facts[k].inexact.any() {
            return None;
        }
        let (a, b) = placed_fields(v, &self.items, self.candidates[k]);
        let roots: Vec<u32> = [a, b].into_iter().chain(self.zones[k]).collect();
        if v.doc.solves_read(&roots).iter().any(|&s| v.doc.solves[s].on_t) {
            return None;
        }
        if !params_within(&v.doc, &[a, b], &v.ctx, planned_ctx) {
            return None;
        }
        let region = self.regions[k];
        if !(0..3).all(|d| region.0[d].is_finite() && region.1[d].is_finite() && region.0[d] < region.1[d]) {
            return None;
        }
        let at = crate::validity::scope(v);
        if crate::validity::outside_region(&v.doc, &at, region, None, self.tols[k], res).is_some() {
            return None;
        }
        let field = v.doc.g.max(a, b);
        Some(motion::ProvenBox { field, span: planned_span, region })
    }

    fn judge_ahead(&self, v: &mut ModelView, k: usize, res: Option<f64>) -> Option<((u32, crate::view::Scope), Judgement)> {
        v.motion?;
        let (a, b) = placed_fields(v, &self.items, self.candidates[k]);
        let roots: Vec<u32> = [a, b].into_iter().chain(self.zones[k]).collect();
        if v.doc.solves_read(&roots).iter().any(|&s| v.doc.solves[s].on_t) {
            return None;
        }
        let f = v.doc.g.max(a, b);
        let at = crate::validity::scope(v);
        let key = v.reach_ahead(&at, f)?;
        if let Some(pb) = self.proven_box(v, k, res) {
            return Some((key, Judgement::Region(crate::Reach { lo: pb.region.0, hi: pb.region.1, whole: true, stopped: false })));
        }
        Some((key, Judgement::Search(v.reach_search(&at, f))))
    }

    fn world_question(&self, v: &mut ModelView, k: usize) -> Question {
        let f = placed_intersection(v, &self.items, self.candidates[k]);
        let region = self.regions[k];
        let (node, except) = clipped_overlap(v, f, self.zones[k], region);
        Question { node, except, region, tol: self.tols[k], framed: false }
    }

    pub fn run(self, v: &mut ModelView, res: Option<f64>, row: &Row) -> Result<Vec<Pair>, InkError> {
        claims::progress(serde_json::json!({"total": self.candidates.len(), "of": "pairs", "kept": true}));
        if ink_kernel::progress::reporting() {
            claims::progress(serde_json::json!({"estimates": self.estimates(v)}));
        }
        let n = self.candidates.len();
        let mut rows: Vec<Option<Pair>> = (0..n).map(|_| None).collect();
        let mut again = Vec::new();
        for (k, pair) in prove_pairs(v, &self.questions, &self.asks, &self.facts, res, row) {
            match pair {
                Some(p) => rows[k] = Some(p),
                None => again.push(k),
            }
        }
        again.retain(|&k| !self.riding[k]);
        again.sort_unstable();
        let questions: Vec<Question> = again.iter().take_while(|_| !reached()).map(|&k| self.world_question(v, k)).collect();
        let asks: Vec<(usize, usize, Option<Framed>)> = again.iter().take(questions.len()).enumerate().map(|(q, &k)| (k, q, None)).collect();
        for (k, pair) in prove_pairs(v, &questions, &asks, &self.facts, res, row) {
            rows[k] = pair;
        }
        let opts = ClaimOptions { res, beside: true, ..Default::default() };
        struct Waiting {
            then: Box<dyn FnOnce(&mut ModelView, Found) -> Result<Asked<Answer>, InkError>>,
            key: Option<u128>,
            spent: Duration,
            computed: bool,
        }
        let (tx, rx) = std::sync::mpsc::channel::<Sent>();
        let mut waiting: HashMap<usize, Waiting> = HashMap::new();
        let mut flying: HashMap<u128, Vec<(usize, Search)>> = HashMap::new();
        let cap = 2 * rayon::current_num_threads();
        let moving: Vec<usize> = (0..n).filter(|&k| self.unsolved[k].is_none() && rows[k].is_none()).collect();
        let mut queue = moving.iter().copied().enumerate();
        let mut judging = Judging::new(res);
        let mut deferred: std::collections::VecDeque<(usize, motion::Upgrade, Check, Duration, bool)> = Default::default();
        let misses = || ink_kernel::cache::here().0;
        loop {
            let next = if waiting.len() < cap && !reached() { queue.next() } else { None };
            let (k, asked, spent, computed) = match next {
                Some((p, k)) => {
                    let start = Instant::now();
                    let ahead = judging.before(&self, v, &moving, p);
                    if reached() {
                        continue;
                    }
                    let before = misses();
                    claims::progress(serde_json::json!({"running": self.facts[k].items}));
                    let (a, b) = placed_fields(v, &self.items, self.candidates[k]);
                    let proven = self.proven_box(v, k, res);
                    let asked = over_motion(v, (a, b), self.zones[k], proven, ClaimOptions { accuracy: Some(self.tols[k]), ..opts })?;
                    (k, asked, start.elapsed(), ahead || misses() > before)
                }
                None if waiting.len() < cap && !deferred.is_empty() && !reached() => {
                    let (k, up, check, spent, computed) = deferred.pop_front().expect("an upgrade");
                    let start = Instant::now();
                    match (up.start)(v)? {
                        motion::Later::Now(None) => continue,
                        motion::Later::Now(Some(check)) => {
                            let ms = (spent + start.elapsed()).as_secs_f64() * 1e3;
                            rows[k] = Some(report(self.facts[k].pair(Answer::Moving { check }, Some(ms), Some(false)), row));
                            continue;
                        }
                        motion::Later::Wait(search, then) => {
                            let then: Box<dyn FnOnce(&mut ModelView, Found) -> Result<Asked<Answer>, InkError>> =
                                Box::new(move |v, found| Ok(Asked::Done(Answer::Moving { check: then(v, found)?.unwrap_or(check) })));
                            (k, Asked::Wait(search, then), spent + start.elapsed(), computed)
                        }
                    }
                }
                None if waiting.is_empty() => break,
                None => {
                    let Some((k, found, took, computed)) = receive_before_stop(&rx) else { break };
                    let found = found.unwrap_or_else(|p| std::panic::resume_unwind(p));
                    let w = waiting.remove(&k).expect("a pair waits on its search");
                    for (h, search) in w.key.and_then(|key| flying.remove(&key)).unwrap_or_default() {
                        if !reached() {
                            beside(h, move || search.run(), &tx);
                        }
                    }
                    let (start, before) = (Instant::now(), misses());
                    let asked = (w.then)(v, found)?;
                    (k, asked, w.spent + took + start.elapsed(), w.computed || computed || misses() > before)
                }
            };
            match asked {
                Asked::Done(answer) => {
                    for up in std::mem::take(&mut v.upgrades) {
                        if let Answer::Moving { check } = &answer {
                            deferred.push_back((k, up, check.clone(), spent, computed));
                        }
                    }
                    rows[k] = Some(report(self.facts[k].pair(answer, Some(spent.as_secs_f64() * 1e3), Some(!computed)), row));
                }
                Asked::Wait(search, then) => {
                    let key = search.key();
                    waiting.insert(k, Waiting { then, key, spent, computed });
                    match key.map(|key| flying.entry(key)) {
                        Some(std::collections::hash_map::Entry::Occupied(mut held)) => held.get_mut().push((k, search)),
                        held => {
                            if let Some(std::collections::hash_map::Entry::Vacant(e)) = held {
                                e.insert(Vec::new());
                            }
                            beside(k, move || search.run(), &tx);
                        }
                    }
                }
            }
        }
        drop(judging);
        Ok(rows
            .into_iter()
            .enumerate()
            .map(|(k, p)| match &self.unsolved[k] {
                Some(why) => report(self.facts[k].pair(Answer::Unsolved(why.clone()), None, None), row),
                None => p.unwrap_or_else(|| {
                    debug_assert!(reached(), "every pair is checked unless the time limit passed");
                    report(self.facts[k].pair(Answer::NotBegun, None, None), row)
                }),
            })
            .collect())
    }
}

fn prove_pairs(v: &ModelView, questions: &[Question], asks: &[(usize, usize, Option<Framed>)], facts: &[Facts], res: Option<f64>, row: &Row) -> Vec<(usize, Option<Pair>)> {
    use rayon::prelude::*;
    if reached() {
        return Vec::new();
    }
    let ctx = v.ctx.clone();
    let mut of: Vec<Vec<usize>> = vec![Vec::new(); questions.len()];
    for (n, &(_, q, _)) in asks.iter().enumerate() {
        of[q].push(n);
    }
    let reads: Vec<Vec<(u32, (f64, f64))>> = questions.iter().map(|q| v.ranged_reads(&[q.node])).collect();
    let quantity = Some(crate::units::Quantity::Length);
    let g = &v.doc.g;
    let why: Vec<Option<String>> =
        asks.iter().map(|(_, q, fr)| crate::validity::outside_region(&v.doc, &ctx, questions[*q].region, fr.as_ref().map(|fr| &fr.at), questions[*q].tol, res)).collect();
    let proving: Vec<ProofOptions> = questions.iter().map(|q| v.proof_options(res, q.tol)).collect();
    questions
        .par_iter()
        .enumerate()
        .zip(&of)
        .zip(&reads)
        .flat_map_iter(|(((n, q), of), read)| {
            if reached() {
                return Vec::new();
            }
            let (lo, hi) = q.region;
            let (tol, world) = (q.tol, &proving[n]);
            let shared = ProofOptions { tol: Framed::asked(tol), ..*world };
            let asked = Instant::now();
            let tape = Arc::new(Tape::new(g, q.node));
            let outside = |k: usize, why: &String| {
                let unknown = Check { accuracy: None, ..claims::checked(claims::Status::Unknown, claims::Evidence::Outside(why.clone())) };
                Answer::Still { check: claims::answer(unknown, tol, facts[k].inexact.clone(), quantity, read.clone()), volume: None }
            };
            if let Some(w) = of.iter().map(|&a| why[a].as_ref()).collect::<Option<Vec<_>>>() {
                return of
                    .iter()
                    .zip(w)
                    .map(|(&a, w)| {
                        let k = asks[a].0;
                        (k, Some(report(facts[k].pair(outside(k, w), None, None), row)))
                    })
                    .collect::<Vec<_>>();
            }
            let except = q.except.map(|(a, z)| ink_kernel::query::Except { a: Arc::new(Tape::new(g, a)), b: Arc::new(Tape::new(g, z)) });
            let p = ranged::prove_except(&tape, except.as_ref(), &ctx, lo, hi, if q.framed { &shared } else { world });
            let proof_ms = asked.elapsed();
            let measured = std::cell::OnceCell::new();
            let volume = || *measured.get_or_init(|| p.disproven().then(|| overlap_volume(&tape, &ctx, q.region)).flatten());
            let candidates = std::cell::OnceCell::new();
            let check = |c: Proof, k: usize, fr: Option<&Framed>| {
                let held = Some(match fr {
                    Some(fr) if p.exact && fr.error > 0.0 => claims::Held::ToAccuracy { near: None },
                    _ => {
                        let points: Vec<(V3, ink_kernel::scope::At)> = match p.exact {
                            true => Vec::new(),
                            false => {
                                candidates.get_or_init(|| claims::Held::scoped(&p, &tape, &ctx)).iter().map(|(c, at)| (fr.map_or(*c, |fr| fr.world(*c).0), at.clone())).collect()
                            }
                        };
                        let world = match (fr, facts[k].world) {
                            (Some(_), Some(w)) if !points.is_empty() => Arc::new(Tape::new(g, w)),
                            _ => tape.clone(),
                        };
                        claims::Held::confirmed_at(p.exact, points, &world, &ctx)
                    }
                });
                Check { held, ..claims::answer(claims::emptied(c, facts[k].whole), tol, facts[k].inexact.clone(), quantity, read.clone()) }
            };
            let mut first = true;
            of.iter()
                .map(|&a| {
                    let (k, _, frame) = &asks[a];
                    let start = Instant::now();
                    let answer = match frame {
                        _ if let Some(w) = &why[a] => Some(outside(*k, w)),
                        None => Some(Answer::Still { check: check(p.clone(), *k, None), volume: volume().map(|estimate| Volume { estimate }) }),
                        Some(fr) => framed(&p, fr, &tape, &ctx, tol).map(|proof| {
                            let volume = volume().map(|x| Volume { estimate: x * fr.det.mid() });
                            Answer::Still { check: check(proof, *k, Some(fr)), volume }
                        }),
                    };
                    let pair = answer.map(|answer| {
                        let ms = if first { proof_ms } else { start.elapsed() };
                        let cached = (!std::mem::take(&mut first)).then_some(true);
                        report(facts[*k].pair(answer, Some(ms.as_secs_f64() * 1e3), cached), row)
                    });
                    (*k, pair)
                })
                .collect::<Vec<_>>()
        })
        .collect()
}

fn framed(p: &Proof, fr: &Framed, tape: &Tape, ctx: &Ctx, tol: f64) -> Option<Proof> {
    use ink_core::interval::I;
    let verdict = match &p.verdict {
        Verdict::Proven => Verdict::Proven,
        Verdict::Disproven { witness, t, value, params } => {
            let (w, off) = fr.world(*witness);
            let h = fr.cube(tol, off);
            let mut at = ctx.clone();
            for &(k, x) in params.iter().filter(|(k, _)| ctx.p_spans.get(*k).is_some() && !ctx.p_spans.is_derived(*k)) {
                at = at.with_param(k, (x, x));
            }
            let cube = std::array::from_fn(|d| I::new((witness[d] - h).next_down(), (witness[d] + h).next_up()));
            if !(ink_core::eval::eval_interval(tape, &at, cube, None).all_inside()) {
                return None;
            }
            Verdict::Disproven { witness: w, t: *t, value: *value, params: params.clone() }
        }
        Verdict::Unknown { cells, volume, ended, cell, hunt, .. } => {
            let cell = cell.map(|[lo, hi]| {
                let (a, b) = fr.at.aabb(lo, hi);
                [a, b]
            });
            Verdict::Unknown { cells: *cells, volume: volume * fr.det.mid(), ended: *ended, cell, attained: None, hunt: *hunt }
        }
    };
    Some(Proof { verdict, res: p.res, tol, exact: p.exact, loose: Vec::new(), deepest: p.deepest })
}

fn over_motion(v: &mut ModelView, (a, b): (u32, u32), zone: Option<u32>, proven: Option<motion::ProvenBox>, opts: ClaimOptions) -> Result<Asked<Answer>, InkError> {
    let claim = match zone {
        None => Claim::Disjoint(a, b),
        Some(z) => Claim::Subset(v.doc.g.max(a, b), z),
    };
    claims::ask_with_box(v, claim, None, opts, proven)?.then(v, move |_, check| Ok(Asked::Done(Answer::Moving { check })))
}

fn overlap_volume(tape: &Arc<Tape>, ctx: &Ctx, (lo, hi): (V3, V3)) -> Option<f64> {
    let (blo, bhi, _) = query::bounds_quick(tape, ctx, lo, hi)?;
    Some(query::measured(tape, &[None], false, ctx, blo, bhi, query::Until::Accuracy(query::ACCURACY)).sums[0])
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_search_that_panics_is_sent_back() {
        let (tx, rx) = std::sync::mpsc::channel::<Sent>();
        beside(7, || panic!("a search's bug"), &tx);
        let (k, found, ..) = rx.recv_timeout(Duration::from_secs(60)).expect("sent back");
        assert!(k == 7 && found.is_err());
    }

    fn planned(src: &str, motion: Option<(f64, f64)>) -> (ModelView, Result<Plan, InkError>) {
        static CORE: crate::Registry = crate::Registry::new(&[]);
        let doc = crate::Doc::load_str_in(&CORE, src, "t", std::path::Path::new("."), &[]).unwrap();
        let (ctx, _) = doc.ctx_at(&[], 0.0).unwrap();
        let mut v = ModelView::new(doc, ctx);
        if motion.is_some() {
            v.set_motion(motion).unwrap();
        }
        let (items, target) = (v.doc.items("root").unwrap(), v.doc.target("root"));
        let plan = plan(&mut v, items, target.as_ref(), None, None);
        (v, plan)
    }

    fn moving_cubes(at: f64) -> (ModelView, Result<Plan, InkError>) {
        let src = format!(
            "(import \"std\")\n(t-span 0 1s)\n(body cube (shape (box 2 2 2)))\n\
             (assembly root (instance a cube (at (move {at} 0 0))) (instance b cube (at (move (+ {at} (* 1mm/s t)) 0 0))))"
        );
        planned(&src, Some((0.0, 1.0)))
    }

    fn check_moving(v: &mut ModelView, plan: &Plan) -> Check {
        let (a, b) = placed_fields(v, &plan.items, (0, 1));
        let proven = plan.proven_box(v, 0, None);
        let opts = ClaimOptions { accuracy: Some(plan.tols[0]), beside: true, ..Default::default() };
        match over_motion(v, (a, b), plan.zones[0], proven, opts).unwrap().wait(v).unwrap() {
            Answer::Moving { check } => check,
            _ => unreachable!("a moving pair's answer"),
        }
    }

    #[test]
    fn a_moving_pair_boxed_over_the_motion_is_judged_on_its_region() {
        let (mut v, plan) = moving_cubes(0.0);
        let plan = plan.unwrap();
        assert_eq!(plan.candidates.len(), 1);
        assert_eq!(check_moving(&mut v, &plan).status, Status::Fails);
        let Some((key, Judgement::Region(r))) = plan.judge_ahead(&mut v, 0, None) else { panic!("judged on its region") };
        assert_eq!((r.lo, r.hi), plan.regions[0]);
        v.found_ahead(key, r);
        assert_eq!(check_moving(&mut v, &plan).status, Status::Fails);
        let (key, _) = plan.judge_ahead(&mut v, 0, None).expect("judged ahead");
        v.found_ahead(key, crate::Reach { lo: [-1e12; 3], hi: [1e12; 3], whole: true, stopped: false });
        let c = check_moving(&mut v, &plan);
        assert!(c.status == Status::Unknown && matches!(&c.evidence, claims::Evidence::Outside(why) if why.contains("outside ink's range")), "{:?}", c.evidence);
    }

    #[test]
    fn a_moving_pair_judged_otherwise_searches_the_views_reach() {
        let (mut v, plan) = moving_cubes(0.0);
        let mut plan = plan.unwrap();
        let f = placed_intersection(&mut v, &plan.items, (0, 1));
        let at = crate::validity::scope(&v);
        let reach = v.at_point(at.clone(), |v| v.reach(f));
        for (region, boxed) in [(([6e7; 3], [6e7 + 2.0; 3]), true), (plan.regions[0], false)] {
            (plan.regions[0], plan.boxed[0]) = (region, boxed);
            let Some((_, Judgement::Search(search))) = plan.judge_ahead(&mut v, 0, None) else { panic!("searched") };
            assert_eq!(search.run(), reach);
        }
    }

    #[test]
    fn a_moving_part_60_km_away_is_outside_the_range() {
        let (_, plan) = moving_cubes(6e7);
        let e = plan.err().expect("refused");
        assert!(e.message.contains("outside ink's range"), "{}", e.message);
    }

    #[test]
    fn a_judgement_that_panics_is_sent_back_and_one_stopped_is_not_begun() {
        let (tx, rx) = std::sync::mpsc::channel::<Judged>();
        let stop = Arc::new(std::sync::atomic::AtomicBool::new(false));
        judge(3, || panic!("a judgement's bug"), &tx, &stop);
        let (q, r, _) = rx.recv_timeout(Duration::from_secs(60)).expect("sent back");
        assert!(q == 3 && r.is_err());
        stop.store(true, std::sync::atomic::Ordering::Relaxed);
        judge(4, || panic!("begun"), &tx, &stop);
        let (q, r, _) = rx.recv_timeout(Duration::from_secs(60)).expect("sent back");
        assert!(q == 4 && matches!(r, Ok(None)));
    }

    #[test]
    fn a_pointwise_view_is_planned_over_its_ranges() {
        let src = "(import \"std\")\n(def u (ranged 0 10))\n(body cube (shape (box 2 2 2)))\n\
                   (assembly root (instance a cube) (instance b cube (at (move (- 10 u) 0 0))))";
        let (mut v, plan) = planned(src, None);
        let plan = plan.unwrap();
        assert_eq!((plan.apart, plan.candidates.len()), (0, 1));
        let pairs = plan.run(&mut v, None, &|_| None).unwrap();
        assert!(pairs[0].overlaps());
    }

    #[test]
    fn world_frame_ranged_upgrade_reuses_proven_box_for_unbounded_partner() {
        let disjoint = "(import \"std\")\n(t-span 0 1s)\n\
            (body b (shape (box 2 2 2)))\n\
            (body wall (shape (- (+ 10 (* 1 (/ t 1s))) x)))\n\
            (assembly root (instance a b (at (move (* 2mm/s t) 0 0))) (instance w wall))";
        let (mut v, plan) = planned(disjoint, Some((0.0, 1.0)));
        let plan = plan.unwrap();
        assert_eq!(plan.unbounded_items, vec!["root/w"]);
        assert!(plan.boxed[0]);
        assert_eq!(plan.proven_box(&mut v, 0, None).expect("proven box").region, plan.regions[0]);
        let pairs = plan.run(&mut v, None, &|_| None).unwrap();
        let Answer::Moving { check } = &pairs[0].answer else { panic!("moving") };
        assert_eq!(check.status, Status::Holds);
        assert!(check.motion.as_ref().is_some_and(|m| m.ranged), "settled by t ranged");
        assert!(check.accuracy.is_some());

        let world_wait = "(import \"std\")\n(t-span 0 1s)\n\
            (def blur (/ 1 (+ 0.5 (- (sin (* 6 (/ t 1s))) (sin (+ (* 6 (/ t 1s)) 1e-6))))))\n\
            (body b (shape (box 2 2 2)))\n\
            (body wall (shape (- 10 x)))\n\
            (assembly root (instance a b) (instance w wall (at (move blur 0 0))))";
        let (mut vw, planw) = planned(world_wait, Some((0.0, 1.0)));
        let planw = planw.unwrap();
        assert_eq!(planw.unbounded_items, vec!["root/w"]);
        assert!(planw.boxed[0]);
        let (aw, bw) = placed_fields(&mut vw, &planw.items, (0, 1));
        let pbw = planw.proven_box(&mut vw, 0, None).expect("proven box");
        let optsw = ClaimOptions { accuracy: Some(planw.tols[0]), beside: true, ..Default::default() };
        let _ = over_motion(&mut vw, (aw, bw), None, Some(pbw), optsw).unwrap().wait(&mut vw).unwrap();
        let up = vw.upgrades.pop().expect("deferred upgrade");
        match (up.start)(&mut vw).unwrap() {
            motion::Later::Wait(search, then) => {
                assert_eq!(search.region(), planw.regions[0], "world upgrade must reuse plan's proven box, not [-500, 500]^3");
                let found = search.run();
                let upgraded = then(&mut vw, found).unwrap().expect("upgraded check");
                assert_eq!(upgraded.status, Status::Holds);
                assert!(upgraded.motion.as_ref().is_some_and(|m| m.ranged));
            }
            motion::Later::Now(_) => panic!("expected parallel world-frame upgrade search"),
        }

        let zoned = "(import \"std\")\n(t-span 0 1s)\n\
            (body b (shape (box 2 2 2)))\n\
            (body wall (shape (- (+ 0.5 (* 0.2 (/ t 1s))) x)))\n\
            (assembly root (instance a b) (instance w wall)\n\
              (contact a w (box 4 4 4)))";
        let (mut vz, planz) = planned(zoned, Some((0.0, 1.0)));
        let pairs_z = planz.unwrap().run(&mut vz, None, &|_| None).unwrap();
        let Answer::Moving { check: cz } = &pairs_z[0].answer else { panic!("moving") };
        assert_eq!(cz.status, Status::Holds);
        assert!(cz.motion.as_ref().is_some_and(|m| m.ranged), "zoned pair settled by t ranged");

        let overlapping = "(import \"std\")\n(t-span 0 1s)\n\
            (body b (shape (box 2 2 2)))\n\
            (body wall (shape (- (+ 1.5 (* 0 (/ t 1s))) x)))\n\
            (assembly root (instance a b (at (move (* 2mm/s t) 0 0))) (instance w wall))";
        let (mut vo, plano) = planned(overlapping, Some((0.0, 1.0)));
        let pairs_o = plano.unwrap().run(&mut vo, None, &|_| None).unwrap();
        assert_eq!(pairs_o[0].status(), Status::Fails);
    }

    #[test]
    fn proven_box_is_ignored_when_field_span_or_frame_does_not_match() {
        let tiny_away = ([50.0; 3], [52.0; 3]);

        let world_src = "(import \"std\")\n(t-span 0 1s)\n\
            (def blur (/ 1 (+ 0.5 (- (sin (* 6 (/ t 1s))) (sin (+ (* 6 (/ t 1s)) 1e-6))))))\n\
            (body cube (shape (box 2 2 2)))\n\
            (assembly root (instance a cube) (instance w cube (at (move (+ (- 5 (* 5 (/ t 1s))) (- blur 2)) 0 0))))";
        let (mut vw, planw) = planned(world_src, Some((0.0, 1.0)));
        let planw = planw.unwrap();
        let (aw, bw) = placed_fields(&mut vw, &planw.items, (0, 1));
        let fw = vw.doc.g.max(aw, bw);
        let opts = ClaimOptions { accuracy: Some(planw.tols[0]), beside: true, ..Default::default() };

        let bad_span = motion::ProvenBox { field: fw, span: (0.0, 0.5), region: tiny_away };
        match motion::ranged(&mut vw, &Claim::Disjoint(aw, bw), None, (0.0, 1.0), opts, Some(bad_span)).unwrap() {
            motion::Ranged::Wait(search, ..) => {
                assert_ne!(search.region(), tiny_away, "uncertified span must not use proven box");
                assert!(search.run().disproven(), "collision must still be found");
            }
            _ => panic!("expected world-frame ranged search"),
        }

        let bad_field = motion::ProvenBox { field: aw, span: (0.0, 1.0), region: tiny_away };
        match motion::ranged(&mut vw, &Claim::Disjoint(aw, bw), None, (0.0, 1.0), opts, Some(bad_field)).unwrap() {
            motion::Ranged::Wait(search, ..) => {
                assert_ne!(search.region(), tiny_away, "wrong field must not use proven box");
                assert!(search.run().disproven(), "collision must still be found");
            }
            _ => panic!("expected world-frame ranged search"),
        }

        let rigid_src = "(import \"std\")\n(t-span 0 1s)\n\
            (body cube (shape (box 2 2 2)))\n\
            (assembly root (instance a cube) (instance b cube (at (move (- 10 (* 10 (/ t 1s))) 0 0))))";
        let (mut vr, planr) = planned(rigid_src, Some((0.0, 1.0)));
        let mut planr = planr.unwrap();
        let (ar, br) = placed_fields(&mut vr, &planr.items, (0, 1));
        let fr = vr.doc.g.max(ar, br);
        let world_far = motion::ProvenBox { field: fr, span: (0.0, 1.0), region: tiny_away };
        match motion::ranged(&mut vr, &Claim::Disjoint(ar, br), None, (0.0, 1.0), opts, Some(world_far)).unwrap() {
            motion::Ranged::Wait(search, ..) => {
                assert_ne!(search.region(), tiny_away, "world box must never be used in a moving frame");
                assert!(search.run().disproven(), "collision in moving frame must still be found");
            }
            _ => panic!("expected moving-frame ranged search"),
        }

        let orig_region = planr.regions[0];
        planr.boxed[0] = false;
        assert!(planr.proven_box(&mut vr, 0, None).is_none());
        planr.boxed[0] = true;
        planr.regions[0] = ([6e7; 3], [6e7 + 2.0; 3]);
        assert!(planr.proven_box(&mut vr, 0, None).is_none());
        planr.regions[0] = orig_region;
        assert!(planr.proven_box(&mut vr, 0, None).is_some());
    }

    #[test]
    fn plan_proven_box_rejects_widened_param_or_motion_scope_before_run() {
        let param_src = "(import \"std\")\n(t-span 0 1s)\n(param p 0)\n(def u (/ t 1s))\n\
            (body b (shape (box 2 2 2)))\n\
            (body wall (shape (- (+ 7.5 (* 4000 (* (- u 0.03125) (- u 0.03125)))) x)))\n\
            (assembly root (instance a b (at (move (+ p (* 0.2 u)) 0 0))) (instance w wall))";
        let (mut vp, planp) = planned(param_src, Some((0.0, 1.0)));
        let planp = planp.unwrap();
        assert_eq!(planp.candidates.len(), 1);
        assert!(planp.proven_box(&mut vp, 0, None).is_some());
        vp.set_param_spans(&[(0, (0.0, 8.0))]).unwrap();
        assert!(planp.proven_box(&mut vp, 0, None).is_none(), "widened param scope must invalidate planned box");
        let pairs_p = planp.run(&mut vp, None, &|_| None).unwrap();
        let Answer::Moving { check: cp } = &pairs_p[0].answer else { panic!("moving") };
        assert_eq!(cp.status, Status::Fails, "collision under widened param range must not be hidden");
        assert!(cp.motion.as_ref().is_some_and(|m| m.ranged), "collision between sample moments must be caught by t ranged");

        let motion_src = "(import \"std\")\n(t-span 0 1s)\n(def u (/ t 1s))\n\
            (body b (shape (box 2 2 2)))\n\
            (body wall (shape (- (+ 6.5 (* 4000 (* (- u 0.78125) (- u 0.78125)))) x)))\n\
            (assembly root (instance a b (at (move (* 8 u) 0 0))) (instance w wall))";
        let (mut vm, planm) = planned(motion_src, Some((0.0, 0.5)));
        let planm = planm.unwrap();
        assert_eq!(planm.candidates.len(), 1);
        assert_eq!(planm.proven_box(&mut vm, 0, None).expect("proven box at planned span").span, (0.0, 0.5));
        vm.set_motion(Some((0.0, 1.0))).unwrap();
        assert!(planm.proven_box(&mut vm, 0, None).is_none(), "widened motion span must invalidate planned box");
        let pairs_m = planm.run(&mut vm, None, &|_| None).unwrap();
        let Answer::Moving { check: cm } = &pairs_m[0].answer else { panic!("moving") };
        assert_eq!(cm.status, Status::Fails, "collision under widened motion span must not be hidden");
        assert!(cm.motion.as_ref().is_some_and(|m| m.ranged), "collision between sample moments must be caught by t ranged");

        let (mut vpt, planpt) = planned(param_src, Some((0.0, 1.0)));
        let planpt = planpt.unwrap();
        vpt.ctx.params[0] = 8.0;
        assert!(planpt.proven_box(&mut vpt, 0, None).is_none(), "mutated pointwise param must invalidate planned box");

        let (mut vsw, plansw) = planned(param_src, Some((0.0, 1.0)));
        let plansw = plansw.unwrap();
        vsw.set_param_spans(&[(0, (0.0, 0.0))]).unwrap();
        assert!(plansw.proven_box(&mut vsw, 0, None).is_none(), "pointwise-to-singleton-span mode switch must invalidate planned box");

        let ranged_src = "(import \"std\")\n(t-span 0 1s)\n(param p 0)\n(def u (/ t 1s))\n\
            (body b (shape (box 2 2 2)))\n\
            (body wall (shape (- (+ 7.5 (* 4000 (* (- u 0.03125) (- u 0.03125)))) x)))\n\
            (assembly root (instance a b (at (move (+ p (* 0.2 u)) 0 0))) (instance w wall))";
        static CORE_R: crate::Registry = crate::Registry::new(&[]);
        let doc_r = crate::Doc::load_str_in(&CORE_R, ranged_src, "r", std::path::Path::new("."), &[]).unwrap();
        let (ctx_r, _) = doc_r.ctx_at(&[], 0.0).unwrap();
        let mut vr = ModelView::new(doc_r, ctx_r);
        vr.set_motion(Some((0.0, 1.0))).unwrap();
        vr.set_param_spans(&[(0, (0.0, 0.0))]).unwrap();
        let (items_r, target_r) = (vr.doc.items("root").unwrap(), vr.doc.target("root"));
        let planr = plan(&mut vr, items_r, target_r.as_ref(), None, None).unwrap();
        assert!(planr.proven_box(&mut vr, 0, None).is_some());
        vr.set_param_spans(&[]).unwrap();
        assert!(planr.proven_box(&mut vr, 0, None).is_none(), "singleton-span-to-pointwise mode switch must invalidate planned box");

        let (mut vn, plann) = planned(motion_src, Some((0.0, 1.0)));
        let plann = plann.unwrap();
        vn.set_motion(Some((0.1, 0.4))).unwrap();
        assert_eq!(plann.proven_box(&mut vn, 0, None).expect("narrowed span still covered").span, (0.0, 1.0));

        let (mut vs, plans) = planned(motion_src, None);
        let plans = plans.unwrap();
        vs.set_motion(Some((0.0, 1.0))).unwrap();
        assert!(plans.proven_box(&mut vs, 0, None).is_none(), "static plan must not certify a later motion span");
    }
}
