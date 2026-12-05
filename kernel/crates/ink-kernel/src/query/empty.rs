use super::bounds::{bounds_quick, max_extent};
use super::cover::{Cover, far};
use super::proof::{Confirm, Ended, Verdict, box_samples, confirm_inside, contract, in_span, scope_shares, share, signed, worked};
use crate::scope::{self, At};
use crate::search;
use ink_core::V3;
use ink_core::eval::{Ctx, eval_grads, eval_interval, eval_point, eval_points};
use ink_core::interval::I;
use ink_core::sign::inside;
use ink_core::tape::{BOTH, Tape};
use rayon::prelude::*;
use std::collections::HashMap;
use std::sync::Arc;

#[derive(Clone, Debug, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct Proof {
    pub verdict: Verdict,
    pub res: f64,
    pub tol: f64,
    pub exact: bool,
    pub loose: Vec<Loose>,
    #[serde(default)]
    pub deepest: Option<f64>,
}

#[derive(Clone, Debug, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct Loose {
    pub cell: [V3; 2],
    pub params: Vec<(u32, (f64, f64))>,
    pub t: Option<(f64, f64)>,
}

impl Loose {
    fn of(b: [I; 3], ctx: &Ctx) -> Loose {
        let params = ctx.p_spans.iter().filter(|s| !s.derived).map(|s| (s.k, s.span)).collect();
        Loose { cell: [b.map(|x| x.lo), b.map(|x| x.hi)], params, t: ctx.t_span }
    }

    pub fn scope(&self, ctx: &Ctx) -> Ctx {
        let mut c = self.params.iter().fold(ctx.clone(), |c, &(k, span)| c.with_param(k, span));
        if self.t.is_some() {
            c.t_span = self.t;
        }
        c.into_scope()
    }
}

pub const LOOSE: usize = 64;

pub fn prove_empty(tape: &Arc<Tape>, ctx: &Ctx, lo: V3, hi: V3, res: Option<f64>, floor: f64, tol: f64) -> Proof {
    empty_now(tape, None, ctx, lo, hi, res, floor, tol).0
}

#[allow(clippy::too_many_arguments)]
pub fn prove_empty_within(tape: &Arc<Tape>, except: Option<&Except>, ctx: &Ctx, lo: V3, hi: V3, res: Option<f64>, floor: f64, tol: f64, boxes: usize) -> Proof {
    empty_within(tape, except, ctx, lo, hi, res, floor, tol, boxes).0
}

/// h = max(a, -b); h = 0 is such a point only where a < 0 (b reads 0 there, which is not inside b).
#[derive(Clone)]
pub struct Except {
    pub a: Arc<Tape>,
    pub b: Arc<Tape>,
}

#[allow(clippy::too_many_arguments)]
pub fn prove_empty_except(tape: &Arc<Tape>, except: &Except, ctx: &Ctx, lo: V3, hi: V3, res: Option<f64>, floor: f64, tol: f64) -> Proof {
    empty_now(tape, Some(except), ctx, lo, hi, res, floor, tol).0
}

#[allow(clippy::too_many_arguments)]
pub(super) fn empty_now(tape: &Arc<Tape>, except: Option<&Except>, ctx: &Ctx, lo: V3, hi: V3, res: Option<f64>, floor: f64, tol: f64) -> (Proof, usize) {
    empty_within(tape, except, ctx, lo, hi, res, floor, tol, BOXES)
}

#[allow(clippy::too_many_arguments)]
fn empty_within(tape: &Arc<Tape>, except: Option<&Except>, ctx: &Ctx, lo: V3, hi: V3, res: Option<f64>, floor: f64, tol: f64, boxes: usize) -> (Proof, usize) {
    assert!(floor > 0.0, "an emptiness search needs a positive floor to stop at");
    let ctx = Arc::new(in_span(ctx));
    let proven = Proof { verdict: Verdict::Proven, res: max_extent(lo, hi) / 32.0, tol, exact: true, loose: Vec::new(), deepest: None };
    let held = except.map_or(tape, |e| &e.a);
    let Some((blo, bhi, _)) = bounds_quick(held, &ctx, lo, hi) else { return (proven, 0) };
    let (first, floor) = first_cells(max_extent(blo, bhi), res, floor);
    let Some((blo, bhi, _)) = bounds_quick(held, &ctx, blo, bhi) else { return (proven, 0) };
    let mut finest = first;
    while finest > floor {
        finest *= 0.5;
    }
    let Some(root) = lattice(blo, bhi, finest) else {
        return (
            Proof {
                verdict: Verdict::Unknown { cells: 1, volume: f64::INFINITY, ended: Ended::Limit, cell: None, attained: None, hunt: None },
                res: finest,
                tol,
                exact: false,
                loose: Vec::new(),
                deepest: None,
            },
            0,
        );
    };
    let q = Empty::new(tol, (blo, bhi), (lo, hi), &ctx, tape, finest);
    let state = (Kept::of(tape), Kept::of(tape), except.map(|e| (Kept::of(&e.a), Kept::of(&e.b))));
    let (mut searched, s) = empty_run(&q, vec![search::Node { b: root, ctx: ctx.clone(), state }], finest, boxes);
    if let Verdict::Disproven { witness, t, value, params } = &searched.verdict {
        let (mut at, mut deepest) = (*witness, *value);
        deepen(tape, &ctx, (*t, params), &q, &mut at, &mut deepest);
        searched.deepest = (deepest < *value).then_some(deepest);
    }
    let sections: usize = q.sections.lock().unwrap().values().flatten().map(|x| x.tested).sum();
    (searched, s.tested() + sections)
}

fn deepen(tape: &Tape, ctx: &Ctx, (t, params): (f64, &[(u32, f64)]), q: &Empty, witness: &mut V3, value: &mut f64) {
    let mut at = params.iter().fold(ctx.clone(), |c, &(k, x)| c.with_param(k, (x, x)));
    (at.t, at.t_span) = (t, None);
    let at = at.point();
    let within = |p: V3| (0..3).all(|k| q.region[k].lo <= p[k] && p[k] <= q.region[k].hi && q.asked[k].lo <= p[k] && p[k] <= q.asked[k].hi);
    let scale = (0..3).map(|k| q.region[k].hi - q.region[k].lo).fold(0.0f64, f64::max);
    let mut step = value.abs().max(1e-6 * scale);
    for _ in 0..DEEPEN_STEPS {
        let g = eval_grads(tape, &at, &[*witness])[0];
        let n = (g[1] * g[1] + g[2] * g[2] + g[3] * g[3]).sqrt();
        if !(n > 0.0 && n.is_finite()) {
            return;
        }
        let ways: [V3; 7] = [[-g[1] / n, -g[2] / n, -g[3] / n], [1.0, 0.0, 0.0], [-1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, -1.0, 0.0], [0.0, 0.0, 1.0], [0.0, 0.0, -1.0]];
        let deeper = loop {
            if step < 1e-9 * scale {
                return;
            }
            let found = ways.iter().find_map(|w| {
                let x: V3 = std::array::from_fn(|k| witness[k] + step * w[k]);
                let hi = ink_core::eval::eval_interval(tape, &at, x.map(I::point), None).hi;
                (within(x) && hi < *value).then_some((x, hi))
            });
            if let Some(d) = found {
                break d;
            }
            step *= 0.5;
        };
        (*witness, *value) = deeper;
        step *= 2.0;
    }
}

const DEEPEN_STEPS: usize = 256;

fn empty_run(q: &Empty, roots: Vec<search::Node<Pieces>>, finest: f64, boxes: usize) -> (Proof, search::Search<Pieces, Witness>) {
    // A side up to half as wide again is at the finest cells (its ends rounded).
    let mut s = search::Search::new(q, roots, search::Precision::holds(1.5 * finest));
    let mut outcome = s.finish(q, boxes);
    let mut attained = None;
    if let search::Outcome::Unknown(u) = &outcome
        && !u.stopped()
    {
        let a = q.attained(&s.left().collect::<Vec<_>>());
        attained = Some(a);
        if !(q.tol > 0.0 && a <= q.tol) {
            s.hunt();
            outcome = s.finish(q, boxes);
            attained = None;
        }
    }
    let res = finest * (s.res() / finest).log2().round().exp2();
    let loose: Vec<Loose> = q.loose.lock().unwrap().iter().map(|c| c.1.clone()).collect();
    let verdict = match outcome {
        search::Outcome::Proven => Verdict::Proven,
        search::Outcome::Found((witness, at, value)) => Verdict::Disproven { witness, t: at.t, value, params: at.params },
        search::Outcome::Unknown(u) => {
            let left: Vec<&search::Node<Pieces>> = s.left().collect();
            let attained = attained.or_else(|| (!u.stopped()).then(|| q.attained(&left)));
            if attained.is_some_and(|a| q.tol > 0.0 && a <= q.tol) {
                let loose = left.iter().filter_map(|n| Some(Loose::of(q.clip(n.b)?, &n.ctx))).take(LOOSE).collect();
                return (Proof { verdict: Verdict::Proven, res, tol: q.tol, exact: false, loose, deepest: None }, s);
            }
            let volume = left.iter().filter_map(|n| q.clip(n.b)).map(|b| b.iter().map(|x| x.hi - x.lo).product::<f64>()).sum();
            let cell = u.cell.and_then(|[a, b]| q.clip(std::array::from_fn(|k| I::new(a[k], b[k])))).map(|b| [b.map(|x| x.lo), b.map(|x| x.hi)]);
            Verdict::Unknown { cells: u.cells, volume, ended: u.ended, cell, attained, hunt: u.hunt }
        }
    };
    (Proof { verdict, res, tol: q.tol, exact: loose.is_empty(), loose, deepest: None }, s)
}

fn section_holds(section: &Arc<Tape>, ctx: &Arc<Ctx>, r: I, lead: f64, floor: f64) -> (bool, usize) {
    let (lo, hi) = ([r.lo, 0.0, 0.0], [r.hi, 0.0, lead]);
    let Some((blo, bhi, _)) = bounds_quick(section, ctx, lo, hi) else { return (true, 0) };
    let mut finest = max_extent(blo, bhi) / 32.0;
    while finest > floor {
        finest *= 0.5;
    }
    let Some(root) = lattice(blo, bhi, finest) else { return (false, 0) };
    let q = Empty::new(0.0, (blo, bhi), (lo, hi), ctx, section, finest);
    let state = (Kept::of(section), Kept::of(section), None);
    let mut s = search::Search::new(&q, vec![search::Node { b: root, ctx: ctx.clone(), state }], search::Precision::holds(1.5 * finest));
    let held = matches!(s.finish(&q, SECTION_BOXES), search::Outcome::Proven);
    (held, s.tested())
}

pub(super) fn lattice(lo: V3, hi: V3, h: f64) -> Option<[I; 3]> {
    let mut side = h;
    for _ in 0..=62 {
        let ends: V3 = std::array::from_fn(|k| lo[k] + side);
        if !(0..3).all(|k| lo[k].is_finite() && ends[k].is_finite()) {
            return None;
        }
        if (0..3).all(|k| ends[k] >= hi[k]) {
            return Some(std::array::from_fn(|k| I::new(lo[k], ends[k])));
        }
        side *= 2.0;
    }
    None
}

pub const BOXES: usize = 1 << 22;

#[derive(Clone, Copy, PartialEq, Eq)]
enum Allowed {
    Exact,
    Loose,
    No,
}

const DEEP_TRIES: usize = 4;

pub(super) type Witness = (V3, At, f64);

pub(super) type Pieces = (Kept, Kept, Option<(Kept, Kept)>);

#[derive(Clone)]
pub(super) struct Kept(Arc<std::sync::Mutex<(Arc<Tape>, Vec<Vec<u8>>)>>);

impl Kept {
    pub(super) fn of(t: &Arc<Tape>) -> Kept {
        Kept::after(t, Vec::new())
    }

    pub(super) fn after(from: &Arc<Tape>, steps: Vec<Vec<u8>>) -> Kept {
        let steps = steps.into_iter().filter(|ch| ch.iter().any(|&c| c != BOTH)).collect();
        Kept(Arc::new(std::sync::Mutex::new((from.clone(), steps))))
    }

    pub(super) fn tape(&self) -> Arc<Tape> {
        let mut k = self.0.lock().unwrap();
        for ch in std::mem::take(&mut k.1) {
            k.0 = k.0.narrowed(&ch);
        }
        k.0.clone()
    }

    fn read(&self) -> Arc<Tape> {
        let k = self.0.lock().unwrap();
        k.1.iter().fold(k.0.clone(), |t, ch| t.narrowed(ch))
    }

    #[cfg(test)]
    pub(super) fn held(&self) -> *const Tape {
        Arc::as_ptr(&self.0.lock().unwrap().0)
    }
}

/// Open boxes tie at bound 0 and the smaller goes first: depth first, as interval solvers (IBEX,
/// RealPaver) prove a set empty, its memory as its depth.
pub(super) struct Empty {
    pub(super) tol: f64,
    pub(super) region: [I; 3],
    pub(super) asked: [I; 3],
    pub(super) loose: std::sync::Mutex<Vec<(f64, Loose)>>,
    pub(super) t_band: Option<(f64, f64)>,
    pub(super) read: [bool; 3],
    pub(super) finest: f64,
    pub(super) sections: std::sync::Mutex<HashMap<String, Vec<Section>>>,
}

pub(super) struct Section {
    ctx: Arc<Ctx>,
    r: I,
    held: bool,
    tested: usize,
}

const SECTION_FAILS: usize = 4;

const SECTION_BOXES: usize = 1 << 14;

impl search::Question for Empty {
    type State = Pieces;
    type Witness = Witness;

    fn test(&self, n: &search::Node<Pieces>) -> search::Test<Pieces, Witness> {
        use search::Test::{Found, Open, Settled};
        let Some(b) = self.clip(n.b) else { return Settled };
        let ctx = &*n.ctx;
        let (from, given) = (n.state.0.tape(), n.state.1.tape());
        let mut ch = vec![BOTH; from.len()];
        let r = eval_interval(&from, ctx, b, Some(&mut ch));
        let cell = std::cell::OnceCell::new();
        let narrowed = || {
            cell.get_or_init(|| {
                n.state.2.as_ref().map(|(a, z)| {
                    let (a, z) = (a.tape(), z.tape());
                    let (mut cha, mut chz) = (vec![BOTH; a.len()], vec![BOTH; z.len()]);
                    eval_interval(&a, ctx, self.grown(b), Some(&mut cha));
                    eval_interval(&z, ctx, self.grown(b), Some(&mut chz));
                    (Except { a: a.narrowed(&cha), b: z.narrowed(&chz) }, (a, cha), (z, chz))
                })
            })
            .as_ref()
        };
        let except = || narrowed().map(|n| &n.0);
        let by_h = std::cell::OnceCell::new();
        let by_h = |x: [I; 3]| *by_h.get_or_init(|| Self::by_h(except(), ctx, x));
        let shallow = std::cell::OnceCell::new();
        let shallow = || *shallow.get_or_init(|| if n.state.2.is_none() { Allowed::Exact } else { self.shallow(except(), &by_h, ctx, b) });
        let settled = |a: Allowed, at: [I; 3]| {
            if a == Allowed::Loose {
                self.keep_loose(r.lo, at, ctx);
            }
            Settled
        };
        if r.clear_of_surface() {
            return Settled;
        }
        if r.none_inside() && shallow() != Allowed::No {
            return settled(shallow(), b);
        }
        if r.hi <= 0.0
            && let Some(w) = self.found_except(except(), r, ctx, b)
        {
            return Found(w);
        }
        let sub = from.narrowed(&ch);
        if self.by_section(&sub, &n.ctx, b) && shallow() != Allowed::No {
            return settled(shallow(), b);
        }
        let mut chw = vec![BOTH; given.len()];
        let wide = match self.tol > 0.0 {
            false => sub.clone(),
            true if 2 * sub.len() <= given.len() => {
                eval_interval(&given, ctx, self.grown(b), Some(&mut chw));
                given.narrowed(&chw)
            }
            true => given.clone(),
        };
        let c: V3 = std::array::from_fn(|k| b[k].mid());
        if r.all_inside() && (self.cube_fits(b, c) || self.deep(&sub, &wide, &mut Confirm::new(ctx), c)) {
            return Found((c, At::of(ctx), eval_point(&sub, ctx, c)));
        }
        let Some(narrow) = contract(&sub, ctx, b) else { return Settled };
        let mut signed = signed(&sub, ctx, narrow);
        if narrow != b {
            let rs = eval_interval(&signed, ctx, narrow, None);
            if rs.clear_of_surface() {
                return Settled;
            }
            if rs.none_inside() && shallow() != Allowed::No {
                return settled(shallow(), narrow);
            }
        }
        let b = narrow;
        let (ps, ts) = (scope::splittable(&signed, ctx, scope::PARAM_SPLITS), scope::spans_t(&signed, ctx));
        let held = |signed: &Tape, mid: &Ctx, shares: &[(u32, f64)]| -> Vec<u32> {
            let gs = scope::groups(signed, ctx, &ps);
            if gs.is_empty() {
                return Vec::new();
            }
            let next =
                |g: &[u32]| g.iter().copied().max_by(|&i, &j| share(shares, i).total_cmp(&share(shares, j)).then(scope::halvings(ctx, j).total_cmp(&scope::halvings(ctx, i))));
            let halves = |g: &(Vec<u32>, Tape)| {
                next(&g.0).is_some_and(|k| {
                    let (lo, hi) = scope::halves(ctx, k);
                    eval_interval(&g.1, &lo, b, None).lo >= 0.0 || eval_interval(&g.1, &hi, b, None).lo >= 0.0
                })
            };
            let near = |g: &(Vec<u32>, Tape)| eval_interval(&g.1, mid, b, None).lo - g.0.iter().map(|&k| share(shares, k)).sum::<f64>();
            let nearest = |only: &dyn Fn(&(Vec<u32>, Tape)) -> bool| {
                gs.iter()
                    .enumerate()
                    .filter(|g| only(g.1))
                    .map(|(j, g)| (j, near(g)))
                    .fold(None, |a: Option<(usize, f64)>, (j, x)| if a.is_some_and(|a| !(x > a.1)) { a } else { Some((j, x)) })
            };
            let halvable = |k: usize| n.b[k].hi - n.b[k].lo > 1.5 * self.finest;
            let space_narrows = gs.iter().any(|g| g.1.space_read().iter().enumerate().any(|(k, &r)| r && halvable(k)));
            let best = nearest(&halves).or_else(|| if space_narrows { None } else { nearest(&|_| true) });
            gs.iter().enumerate().filter(|&(j, _)| Some(j) != best.map(|x| x.0)).flat_map(|(_, g)| g.0.iter().copied()).collect()
        };
        let mid = (!ps.is_empty() || ts).then(|| scope::middle(ctx, ts));
        let (mut params, mut t, mut rates, mut centred) = (Vec::new(), 0.0, None, false);
        if let Some(mid) = &mid {
            let m = eval_interval(&signed, mid, b, None);
            if m.all_inside() && self.deep(&sub, &wide, &mut Confirm::new(mid), c) {
                return Found((c, At::of(mid), eval_point(&sub, mid, c)));
            }
            if m.none_inside() {
                let mut chp = vec![BOTH; signed.len()];
                let (r1, blur) = ink_core::eval::eval_interval_scope_blur(&signed, ctx, b, Some(&mut chp));
                if r1.none_inside() && shallow() != Allowed::No {
                    return settled(shallow(), b);
                }
                signed = signed.narrowed(&chp);
                if shallow() != Allowed::No && crate::centred::centred_at_least(&[(&signed, 0.0)], ctx, b, 0.0) {
                    return settled(shallow(), b);
                }
                centred = true;
                let (shares, tb) = scope_shares(ctx, &[(&blur, 1.0)]);
                let held = held(&signed, mid, &shares);
                params = ps.iter().filter(|k| !held.contains(k)).map(|&k| (k, share(&shares, k))).collect();
                t = if ts { tb } else { 0.0 };
                rates = Some(ink_core::eval::eval_interval_grad(&signed, ctx, b));
            }
        }
        let still = signed.space_read().map(|r| !r);
        let pts = box_samples(b, 4);
        let mut v = Vec::new();
        eval_points(&sub, ctx, &pts, &mut v);
        let within = |k: usize| (0..3).all(|a| b[a].contains(pts[k][a]));
        let mut below: Vec<usize> = (0..pts.len()).filter(|&k| inside(v[k]) && within(k)).collect();
        below.sort_by(|&i, &j| v[i].total_cmp(&v[j]));
        let tries = if self.tol == 0.0 { below.len() } else { DEEP_TRIES };
        let mut confirm = (!below.is_empty()).then(|| Confirm::new(ctx));
        if let Some(&k) = below.iter().take(tries).find(|&&k| confirm.as_mut().is_some_and(|c| self.deep(&sub, &wide, c, pts[k]))) {
            return Found((pts[k], At::of(ctx), v[k]));
        }
        // A speed rule: skipping a bound never makes a wrong answer.
        use crate::centred::Settles;
        let bounded = below.is_empty() && !centred;
        if bounded && ink_core::sign::air(&sub, ctx, b) {
            if shallow() != Allowed::No {
                return settled(shallow(), b);
            }
            if let Some(e) = except()
                && Self::by_h(Some(e), ctx, b)
                && let at @ (Allowed::Exact | Allowed::Loose) = self.at_edge(e, ctx, b, I::none_inside)
            {
                return settled(at, b);
            }
            if let Some(at) = self.in_b(except(), ctx, b) {
                return settled(at, b);
            }
        }
        let settles = match self.tol > 0.0 {
            _ if shallow() == Allowed::No => Settles::No,
            true => match crate::centred::centred_settles(&signed, ctx, b, self.tol, bounded) {
                Settles::Covered if !by_h(self.grown(b)) => Settles::No,
                s => s,
            },
            false if bounded && crate::centred::centred_at_least(&[(&signed, 0.0)], ctx, b, 0.0) => Settles::AtLeast,
            false => Settles::No,
        };
        match settles {
            Settles::AtLeast => return settled(shallow(), b),
            Settles::Covered => return settled(self.in_b(except(), ctx, b).unwrap_or(Allowed::Loose), b),
            Settles::No => {}
        }
        if bounded
            && sub.ssa.iter().any(|x| matches!(x.op, ink_core::tape::Op::Select))
            && (ink_core::eval::eval_interval_derivative_cases(&sub, ctx, b).is_some_and(I::none_inside) || ink_core::eval::eval_interval_cases(&sub, ctx, b).none_inside())
            && shallow() != Allowed::No
        {
            return settled(shallow(), b);
        }
        let sides = b.map(|x| x.hi - x.lo);
        let cover = Cover { still, ..self.cover() };
        if cover.covered(&signed, &|| &wide, &|r, x, p| Self::out_at(except(), r, x, p), ctx, b, sides, &pts, &v) {
            return settled(self.in_b(except(), ctx, b).unwrap_or(Allowed::Loose), b);
        }
        if let Some(mid) = mid.as_ref().filter(|_| params.is_empty() && t == 0.0)
            && cover.covered(&signed, &|| &wide, &|r, x, p| Self::out_at(except(), r, x, p), mid, b, sides, &pts, &v)
        {
            let held = held(&signed, mid, &[]);
            let halved = ps.iter().filter(|k| !held.contains(k)).map(|&k| (Some(k), scope::halvings(ctx, k))).chain(ts.then(|| (None, self.t_halvings(ctx))));
            match halved.min_by(|x, y| x.1.total_cmp(&y.1)).map(|x| x.0) {
                Some(Some(k)) => params.push((k, f64::INFINITY)),
                Some(None) => t = f64::INFINITY,
                None => {}
            }
        }
        if !ps.is_empty() || !scope::read_params(&sub, ctx).is_empty() {
            let mut order: Vec<usize> = (0..pts.len()).filter(|&k| within(k)).collect();
            order.sort_by(|&i, &j| v[i].total_cmp(&v[j]));
            for &k in order.iter().take(4) {
                let Some((pushed, x)) = scope::pushed(&[&sub], ctx, pts[k]) else { continue };
                if inside(x[0]) && self.deep(&sub, &wide, &mut Confirm::new(&pushed), pts[k]) {
                    return Found((pts[k], At::of(&pushed), x[0]));
                }
            }
        }
        let hw: V3 = std::array::from_fn(|k| if still[k] { 0.0 } else { 0.5 * (n.b[k].hi - n.b[k].lo) });
        let space = match &rates {
            Some(g) if !(0..3).all(|k| ink_core::interval::mag(g.d[k]).is_finite()) && (t > 0.0 || params.iter().any(|p| !(p.1 <= 0.0))) => [0.0; 3],
            Some(g) => {
                let spread = (0..3).map(|k| ink_core::interval::mag(g.d[k]) * 0.5 * sides[k]).sum::<f64>();
                hw.map(|h| h * spread / hw.iter().sum::<f64>())
            }
            None => hw,
        };
        let wide = if self.tol > 0.0 && 2 * wide.len() <= given.len() { Kept::after(&given, vec![chw]) } else { n.state.1.clone() };
        let except = match cell.into_inner() {
            Some(Some((_, (a, cha), (z, chz)))) => Some((Kept::after(&a, vec![cha]), Kept::after(&z, vec![chz]))),
            _ => n.state.2.clone(),
        };
        Open { bound: 0.0, smear: search::Smear { space, params, t, still }, state: (Kept::after(&from, vec![ch]), wide, except) }
    }

    fn seek(&self, n: &search::Node<Pieces>) -> Option<Witness> {
        let b = self.clip(n.b)?;
        let ctx = &*n.ctx;
        let (sub, wide) = (&n.state.0.tape(), &n.state.1.tape());
        let pts = box_samples(b, 4);
        let mut v = Vec::new();
        eval_points(sub, ctx, &pts, &mut v);
        let mut order: Vec<usize> = (0..pts.len()).collect();
        order.sort_by(|&i, &j| v[i].total_cmp(&v[j]));
        let inside = |p: &V3| (0..3).all(|a| b[a].contains(p[a]));
        let mut confirm = Confirm::new(ctx);
        order.into_iter().take(DEEP_TRIES).find_map(|k| {
            let p = match self.tol {
                0.0 => confirm_inside(sub, ctx, pts[k], max_extent(b.map(|x| x.lo), b.map(|x| x.hi))).filter(inside)?,
                tol => {
                    let [f, gx, gy, gz] = eval_grads(sub, ctx, &[pts[k]])[0];
                    let g2 = gx * gx + gy * gy + gz * gz;
                    let s = (f + 1.01 * 3f64.sqrt() * tol * g2.sqrt()) / g2;
                    let p = [pts[k][0] - s * gx, pts[k][1] - s * gy, pts[k][2] - s * gz];
                    (s.is_finite() && inside(&p) && self.deep(sub, wide, &mut confirm, p)).then_some(p)?
                }
            };
            Some((p, At::of(ctx), eval_point(sub, ctx, p)))
        })
    }
}

impl Empty {
    fn new(tol: f64, (blo, bhi): (V3, V3), (lo, hi): (V3, V3), ctx: &Ctx, tape: &Tape, finest: f64) -> Self {
        Self {
            tol,
            region: std::array::from_fn(|k| I::new(blo[k], bhi[k])),
            asked: std::array::from_fn(|k| I::new(lo[k], hi[k])),
            loose: Default::default(),
            t_band: ctx.t_span,
            read: tape.space_read(),
            finest,
            sections: Default::default(),
        }
    }

    fn cube_fits(&self, b: [I; 3], c: V3) -> bool {
        (0..3).all(|k| c[k] - b[k].lo >= self.tol && b[k].hi - c[k] >= self.tol)
    }

    fn cube_in_region(&self, p: V3) -> Option<[I; 3]> {
        let cube: [I; 3] = std::array::from_fn(|k| I::new((p[k] - self.tol).next_down(), (p[k] + self.tol).next_up()));
        (0..3).all(|k| self.region[k].lo <= cube[k].lo && cube[k].hi <= self.region[k].hi).then_some(cube)
    }

    pub(super) fn by_section(&self, sub: &Tape, ctx: &Arc<Ctx>, b: [I; 3]) -> bool {
        use ink_core::graph::{BinOp, Var};
        use ink_core::tape::Op;
        if !sub.ssa.iter().any(|x| matches!(x.op, Op::Bin(BinOp::Atan2))) {
            return false;
        }
        let radius = |x: f64, y: f64| x.hypot(y);
        let near = |x: I| x.lo.max(-x.hi).max(0.0);
        let far = |x: I| x.lo.abs().max(x.hi.abs());
        let lo = radius(near(b[0]), near(b[1])) * (1.0 - 1e-15);
        let hi = radius(far(b[0]), far(b[1])) * (1.0 + 1e-15);
        if !(lo > 0.0 && hi.is_finite()) {
            return false;
        }
        let Some(s) = ink_core::screw::screw(sub) else { return false };
        let terms: Vec<(usize, bool)> = sub.conjuncts().into_iter().filter(|t| s.invariant(t.0)).map(|t| (t.0, t.1)).collect();
        if terms.is_empty() {
            return false;
        }
        let kept = sub.cone_terms(&terms);
        let ys: Vec<(usize, f64)> = kept.ssa.iter().enumerate().filter(|x| matches!(x.1.op, Op::Var(Var::Y))).map(|x| (x.0, 0.0)).collect();
        let section = Arc::new(kept.with_consts(&ys));
        let key: String = section.ssa.iter().map(|x| format!("{:?} {} {} {};", x.op, x.a, x.b, x.c)).collect();
        let r = I::new(lo, hi);
        let wide = I::new(0.5 * lo, hi.max(radius(far(self.region[0]), far(self.region[1])) * (1.0 + 1e-15)));
        let (known, tried) = {
            let all = self.sections.lock().unwrap();
            let mine: Vec<&Section> = all.get(&key).map_or(&[][..], |v| &v[..]).iter().filter(|x| Arc::ptr_eq(&x.ctx, ctx)).collect();
            let within = |x: &Section, w: I| x.r.lo <= w.lo && w.hi <= x.r.hi;
            let known = if mine.iter().any(|x| x.held && within(x, r)) {
                Some(true)
            } else if mine.iter().filter(|x| !x.held).count() >= SECTION_FAILS || mine.iter().any(|x| !x.held && r.lo <= x.r.lo && x.r.hi <= r.hi) {
                Some(false)
            } else {
                None
            };
            (known, mine.iter().any(|x| within(x, wide)))
        };
        if let Some(k) = known {
            return k;
        }
        let asked = |w: I| -> bool {
            let floor = self.finest.min(s.lead.lo) / 64.0;
            let (held, tested) = section_holds(&section, ctx, w, s.lead.hi, floor);
            self.sections.lock().unwrap().entry(key.clone()).or_default().push(Section { ctx: ctx.clone(), r: w, held, tested });
            held
        };
        (!tried && asked(wide)) || asked(r)
    }

    fn shallow(&self, except: Option<&Except>, by_h: &dyn Fn([I; 3]) -> bool, ctx: &Ctx, x: [I; 3]) -> Allowed {
        let Some(e) = except else { return Allowed::Exact };
        worked(&e.a);
        if eval_interval(&e.a, ctx, x, None).none_inside() {
            return Allowed::Exact;
        }
        let grown = self.grown(x);
        worked(&e.b);
        let sb = signed(&e.b, ctx, grown);
        if !(sb.zeros_rise(&ink_core::eval::eval_interval_grad_every(&sb, ctx, grown)) || by_h(grown)) {
            return Allowed::No;
        }
        self.at_edge(e, ctx, x, I::none_inside)
    }

    fn at_edge(&self, e: &Except, ctx: &Ctx, x: [I; 3], out: fn(I) -> bool) -> Allowed {
        let faces = (0..3).flat_map(|k| [(k, self.asked[k].lo, x[k].lo <= self.asked[k].lo), (k, self.asked[k].hi, x[k].hi >= self.asked[k].hi)]);
        let inside = faces.filter(|f| f.2).all(|(k, at, _)| {
            let mut face = x;
            face[k] = I::point(at);
            worked(&e.a);
            out(eval_interval(&e.a, ctx, face, None))
        });
        if inside {
            Allowed::Exact
        } else if self.tol > 0.0 {
            Allowed::Loose
        } else {
            Allowed::No
        }
    }

    fn in_b(&self, except: Option<&Except>, ctx: &Ctx, x: [I; 3]) -> Option<Allowed> {
        let e = except.filter(|_| self.tol > 0.0)?;
        worked(&e.b);
        ink_core::sign::solid(&e.b, ctx, self.grown(x)).then(|| self.at_edge(e, ctx, x, I::clear_of_surface))
    }

    fn by_h(except: Option<&Except>, ctx: &Ctx, x: [I; 3]) -> bool {
        fn parts(e: &Except, ctx: &Ctx, x: [I; 3], depth: u32) -> bool {
            let e = &Except { a: e.a.clone(), b: signed(&e.b, ctx, x) };
            let rb = eval_interval(&e.b, ctx, x, None);
            if rb.clear_of_surface() || rb.all_inside() {
                return true;
            }
            let g = ink_core::eval::eval_interval_grad(&e.b, ctx, x);
            if (0..3).any(|k| g.d[k].lo > 0.0 || g.d[k].hi < 0.0) {
                return true;
            }
            worked(&e.a);
            let mut ch = vec![BOTH; if depth > 0 { e.a.len() } else { 0 }];
            if eval_interval(&e.a, ctx, x, (depth > 0).then_some(&mut ch)).none_inside() {
                return true;
            }
            if depth == 0 {
                return false;
            }
            let e = Except { a: e.a.narrowed(&ch), b: e.b.clone() };
            (0..8).all(|o: usize| parts(&e, ctx, std::array::from_fn(|k| if o >> k & 1 == 0 { I::new(x[k].lo, x[k].mid()) } else { I::new(x[k].mid(), x[k].hi) }), depth - 1))
        }
        except.is_none_or(|e| parts(e, ctx, x, 3))
    }

    fn out_at(except: Option<&Except>, r: I, ctx: &Ctx, p: [I; 3]) -> bool {
        r.none_inside() && (r.clear_of_surface() || except.is_none_or(|e| eval_interval(&e.a, ctx, p, None).none_inside()))
    }

    fn found_except(&self, except: Option<&Except>, r: I, ctx: &Ctx, x: [I; 3]) -> Option<Witness> {
        let e = except?;
        if !(r.hi <= 0.0 && eval_interval(&e.a, ctx, x, None).all_inside()) {
            return None;
        }
        let c: V3 = std::array::from_fn(|k| x[k].mid());
        let deep = self.cube_fits(x, c)
            || self.cube_in_region(c).is_some_and(|cube| eval_interval(&e.a, ctx, cube, None).all_inside() && eval_interval(&e.b, ctx, cube, None).none_inside());
        deep.then(|| (c, At::of(ctx), eval_point(&e.a, ctx, c).max(-eval_point(&e.b, ctx, c))))
    }

    fn keep_loose(&self, lo: f64, b: [I; 3], ctx: &Ctx) {
        let key = |c: &(f64, Loose)| -> Vec<f64> {
            let [l, h] = c.1.cell;
            let scope = c.1.t.iter().chain(c.1.params.iter().map(|p| &p.1)).flat_map(|s| [s.0, s.1]);
            [c.0, l[0], l[1], l[2], h[0], h[1], h[2]].into_iter().chain(scope).collect()
        };
        let cell = (lo, Loose::of(b, ctx));
        let new = key(&cell);
        let mut kept = self.loose.lock().unwrap();
        let at = kept.partition_point(|c| key(c).iter().zip(&new).map(|(x, y)| x.total_cmp(y)).find(|o| o.is_ne()).is_none_or(|o| o.is_lt()));
        if at < LOOSE {
            kept.insert(at, cell);
            kept.truncate(LOOSE);
        }
    }

    fn t_halvings(&self, ctx: &Ctx) -> f64 {
        let w = |s: Option<(f64, f64)>| s.map_or(1.0, |(a, b)| b - a);
        (w(self.t_band) / w(ctx.t_span)).log2()
    }

    fn clip(&self, b: [I; 3]) -> Option<[I; 3]> {
        super::proof::intersect_boxes(b, self.region)
    }

    fn grown(&self, b: [I; 3]) -> [I; 3] {
        self.cover().grown(b)
    }

    fn deep(&self, sub: &Tape, wide: &Tape, confirm: &mut Confirm, p: V3) -> bool {
        if self.tol == 0.0 {
            return confirm.below(sub, p, 0.0);
        }
        self.cube_in_region(p).is_some_and(|cube| confirm.inside(wide, cube))
    }

    fn cover(&self) -> Cover {
        Cover { tol: self.tol, region: self.region, asked: self.asked, sign: 1.0, read: self.read, still: self.read.map(|r| !r) }
    }

    fn to_faces(&self, b: [I; 3]) -> f64 {
        use ink_core::interval::{add_up, mul_up};
        (0..3)
            .filter(|&k| self.read[k])
            .map(|k| {
                let (r, x) = (self.region[k], b[k]);
                let half = mul_up(add_up(r.hi, -r.lo), 0.5);
                add_up(x.hi, -r.lo).min(add_up(r.hi, -x.lo)).min(half).max(0.0)
            })
            .fold(f64::INFINITY, f64::min)
    }

    fn depth(&self, n: &search::Node<Pieces>) -> f64 {
        let Some(b) = self.clip(n.b) else { return 0.0 };
        let (ctx, read) = (&*n.ctx, n.state.0.read());
        let except = n.state.2.as_ref().map(|(a, z)| Except { a: a.read(), b: z.read() });
        let Some(b) = contract(&read, ctx, b) else { return 0.0 };
        let sub = signed(&read, ctx, b);
        let still = sub.space_read().map(|r| !r);
        let pts = box_samples(b, 4);
        let half: V3 = b.map(|x| 0.125 * (x.hi - x.lo));
        let mut v = Vec::new();
        eval_points(&sub, ctx, &pts, &mut v);
        let mut slots = Vec::new();
        let within = |p: &V3| (0..3).all(|k| b[k].contains(p[k]));
        let column = |p: V3| -> [I; 3] { std::array::from_fn(|k| if still[k] { b[k] } else { I::point(p[k]) }) };
        let out: Vec<V3> = (0..pts.len())
            .filter(|&k| {
                let at = column(pts[k]);
                !inside(v[k]) && within(&pts[k]) && Self::out_at(except.as_ref(), ink_core::eval::eval_interval_in(&sub, ctx, at, None, &mut slots), ctx, at)
            })
            .map(|k| pts[k])
            .collect();
        pts.iter()
            .map(|&c| {
                let around: [I; 3] = std::array::from_fn(|k| I::new((c[k] - half[k]).next_down().max(b[k].lo), (c[k] + half[k]).next_up().min(b[k].hi)));
                out.iter().map(|&q| far(q, c, half, b, still)).fold(self.to_faces(around), f64::min)
            })
            .fold(0.0, f64::max)
    }

    fn attained(&self, left: &[&search::Node<Pieces>]) -> f64 {
        let mut order: Vec<(f64, usize)> = left.iter().enumerate().map(|(i, n)| (self.clip(n.b).map_or(0.0, |b| self.to_faces(b)), i)).collect();
        order.sort_by(|x, y| y.0.total_cmp(&x.0).then(x.1.cmp(&y.1)));
        let mut most = 0.0f64;
        for chunk in order.chunks(search::BATCH) {
            if chunk[0].0 <= most {
                break;
            }
            let ds: Vec<f64> = chunk.par_iter().map(|&(f, i)| if f <= most { f } else { self.depth(left[i]) }).collect();
            most = ds.into_iter().fold(most, f64::max);
        }
        most
    }
}

fn first_cells(extent: f64, res: Option<f64>, floor: f64) -> (f64, f64) {
    let floor = res.map_or(floor, |r| r.min(floor));
    let mut h = extent / 32.0;
    if floor > 0.0 && h > floor {
        h = floor * (h / floor).log2().ceil().exp2();
    }
    if let Some(r) = res {
        while 2.0 * h <= r {
            h *= 2.0;
        }
    }
    (h, floor)
}
