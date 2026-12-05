use super::bounds::{focus, max_extent};
use super::empty::prove_empty;
use super::proof::{Confirm, Ended, Verdict, at_moment, box_samples, confirm_inside, contract_to, grow_box, in_span, scope_shares, share, signed};
use super::ray::{Side, crossing};
use crate::scope::{self, At};
use crate::search;
use ink_core::V3;
use ink_core::eval::{Ctx, eval_grads, eval_interval, eval_interval_scope, eval_point, eval_points};
use ink_core::interval::I;
use ink_core::sign::inside;
use ink_core::tape::{BOTH, Tape};
use std::sync::Arc;

/// A difference of 0 is exact: rounded up, a point's distance to itself would be 1.5e-323.
pub fn distance_up(p: V3, q: V3) -> f64 {
    ink_core::interval::norm(std::array::from_fn(|k| match (p[k] - q[k]).abs() {
        0.0 => 0.0,
        d => d.next_up(),
    }))
}

pub fn to_surface(tape: &Tape, ctx: &Ctx, mut p: V3, tol: f64) -> Option<V3> {
    for _ in 0..30 {
        let g = eval_grads(tape, ctx, &[p])[0];
        let n2 = g[1] * g[1] + g[2] * g[2] + g[3] * g[3];
        if g[0] == 0.0 {
            return Some(p);
        }
        let k = g[0] / n2;
        if !(n2 > 0.0 && k.is_finite()) {
            return None;
        }
        p = [p[0] - k * g[1], p[1] - k * g[2], p[2] - k * g[3]];
        if !(k.abs() * n2.sqrt() > tol) {
            return p.iter().all(|x| x.is_finite()).then_some(p);
        }
    }
    None
}

pub fn inside_pair(ta: &Arc<Tape>, tb: &Arc<Tape>, ctx: &Ctx, ab: (V3, V3), bb: (V3, V3), finest: f64) -> Option<(f64, V3, V3)> {
    let scale = max_extent(ab.0, ab.1).max(max_extent(bb.0, bb.1));
    let point_in = |t: &Arc<Tape>, (lo, hi): (V3, V3)| match prove_empty(t, ctx, lo, hi, None, finest, 0.0).verdict {
        Verdict::Disproven { witness, .. } => confirm_inside(t, ctx, witness, scale),
        _ => None,
    };
    let (p, q) = (point_in(ta, ab)?, point_in(tb, bb)?);
    let enter = |t: &Tape, x: V3, y: V3| {
        let at = |s: f64| std::array::from_fn(|k| x[k] + s * (y[k] - x[k]));
        let f = |s: f64| eval_point(t, ctx, at(s));
        match f(0.0) {
            fx if !inside(fx) => confirm_inside(t, ctx, at(crossing(&f, Side::Inside, (0.0, fx), (1.0, f(1.0)))), scale).unwrap_or(y),
            _ => y,
        }
    };
    let p = enter(ta, q, p);
    let q = enter(tb, p, q);
    let (mut p, mut q) = (p, q);
    let mut dist = distance_up(p, q);
    for _ in 0..64 {
        let p2 = slide(ta, ctx, p, q, scale);
        let q2 = slide(tb, ctx, q, p2, scale);
        let d2 = distance_up(p2, q2);
        if !(d2 < dist) {
            break;
        }
        (dist, p, q) = (d2, p2, q2);
    }
    let (d2, p2, q2) = closer_pair(ta, tb, ctx, p, q, scale);
    Some(if d2 < dist { (d2, p2, q2) } else { (dist, p, q) })
}

fn slide(t: &Tape, ctx: &Ctx, p: V3, x: V3, scale: f64) -> V3 {
    let g = eval_grads(t, ctx, &[p])[0];
    let n2 = g[1] * g[1] + g[2] * g[2] + g[3] * g[3];
    if !(n2 > 0.0 && n2.is_finite()) {
        return p;
    }
    let to: V3 = std::array::from_fn(|k| x[k] - p[k]);
    let along = (to[0] * g[1] + to[1] * g[2] + to[2] * g[3]) / n2;
    let across: V3 = std::array::from_fn(|k| to[k] - along * g[k + 1]);
    let gap = distance_up(p, x);
    let mut h = 1.0;
    for _ in 0..20 {
        let y = std::array::from_fn(|k| p[k] + h * across[k]);
        if let Some(y) = to_surface(t, ctx, y, 1e-12 * scale).and_then(|y| confirm_inside(t, ctx, y, scale))
            && distance_up(y, x) < gap
        {
            return y;
        }
        h *= 0.5;
    }
    p
}

pub fn closer_pair(ta: &Tape, tb: &Tape, ctx: &Ctx, mut p: V3, mut q: V3, scale: f64) -> (f64, V3, V3) {
    let tol = 1e-12 * scale;
    let mut dist = distance_up(p, q);
    for _ in 0..20 {
        let Some(p2) = to_surface(ta, ctx, q, tol).and_then(|x| confirm_inside(ta, ctx, x, scale)) else { break };
        let Some(q2) = to_surface(tb, ctx, p2, tol).and_then(|x| confirm_inside(tb, ctx, x, scale)) else { break };
        let d2 = distance_up(p2, q2);
        if !(d2 < dist) {
            break;
        }
        (dist, p, q) = (d2, p2, q2);
    }
    (dist, p, q)
}

const WITNESS_STARTS: usize = 8;

fn slope_share(g: &ink_core::interval::G, l: f64, k: usize) -> f64 {
    let m = ink_core::interval::mag(g.d[k]);
    if !(m > 0.0) {
        0.0
    } else if !(m.is_finite() && l.is_finite() && l > 0.0) {
        1.0
    } else {
        m / l
    }
}

/// Settled where b >= 0, a > 0 grown by d, a >= d L (L bounding |grad a| grown by d), or
/// max(b, a - L d) >= 0 to first order; each sound for any fields.
struct Clear<'a> {
    a: &'a Arc<Tape>,
    b: &'a Arc<Tape>,
    d: f64,
    region: [I; 3],
    scale: f64,
}

type Near = (V3, V3, At);

type Pair = (Arc<Tape>, Arc<Tape>, Option<Flat>);

const SPAN_DEPTH: u32 = 40;

/// Two points of such sets are at least sqrt(e^2 + g^2) apart: e the rests' distance, g the spans' gap.
#[derive(Clone)]
struct Flat {
    a: Arc<Tape>,
    b: Arc<Tape>,
    still: [bool; 3],
    gap2: f64,
}

impl Flat {
    fn of(sa: &Arc<Tape>, sb: &Arc<Tape>, ctx: &Ctx, bx: [I; 3], grown: [I; 3]) -> Option<Flat> {
        let (ta, tb) = (signed(sa, ctx, grown), signed(sb, ctx, bx));
        let (ca, cb) = (ta.conjuncts(), tb.conjuncts());
        let alone = |cs: &[(usize, bool, u8)], k: usize| cs.iter().all(|c| c.2 & 1 << k == 0 || c.2 == 1 << k);
        let mut still: [bool; 3] = std::array::from_fn(|k| alone(&ca, k) && alone(&cb, k));
        let split = |cs: &[(usize, bool, u8)], still: [bool; 3]| -> (Vec<(usize, bool)>, Vec<(usize, bool)>) {
            let (span, rest): (Vec<&(usize, bool, u8)>, Vec<_>) = cs.iter().partition(|c| c.2.count_ones() == 1 && still[c.2.trailing_zeros() as usize]);
            (rest.iter().map(|c| (c.0, c.1)).collect(), span.iter().map(|c| (c.0, c.1)).collect())
        };
        let ((ra, pa), (rb, pb)) = loop {
            let (a, b) = (split(&ca, still), split(&cb, still));
            if !a.0.is_empty() && !b.0.is_empty() {
                break (a, b);
            }
            still[still.iter().position(|&s| s)?] = false;
        };
        if !still.contains(&true) {
            return None;
        }
        let scoped = |t: &Tape, terms: &[(usize, bool)]| {
            !terms.is_empty() && {
                let t = t.cone_terms(terms);
                !scope::read_params(&t, ctx).is_empty() || scope::spans_t(&t, ctx)
            }
        };
        if scoped(&ta, &pa) || scoped(&tb, &pb) {
            return None;
        }
        let depths = still.map(|s| if s { SPAN_DEPTH } else { 0 });
        let gap2 = match (contract_to(&ta, ctx, grown, depths), contract_to(&tb, ctx, bx, depths)) {
            (Some(na), Some(nb)) => (0..3).filter(|&k| still[k]).fold(0.0, |sum: f64, k| {
                let g = (nb[k].lo - na[k].hi).max(na[k].lo - nb[k].hi).next_down();
                if g > 0.0 { (sum + (g * g).next_down()).next_down() } else { sum }
            }),
            _ => f64::INFINITY,
        };
        Some(Flat { a: Arc::new(ta.cone_terms(&ra)), b: Arc::new(tb.cone_terms(&rb)), still, gap2 })
    }
}

impl search::Question for Clear<'_> {
    type State = Pair;
    type Witness = Near;

    fn test(&self, n: &search::Node<Self::State>) -> search::Test<Self::State, Near> {
        let (bx, ctx) = (n.b, &*n.ctx);
        match &n.state {
            (fa, fb, Some(f)) => self.ask(bx, ctx, (fa, fb), (&f.a, &f.b), Some(f)),
            (fa, fb, None) => match self.near(bx, ctx, self.d, fa, fb) {
                None => search::Test::Settled,
                Some((sa, sb)) => match self.ask(bx, ctx, (&sa, &sb), (&sa, &sb), None) {
                    open @ search::Test::Open { .. } => match Flat::of(&sa, &sb, ctx, bx, grow_box(bx, self.d)) {
                        Some(f) => self.ask(bx, ctx, (&sa, &sb), (&f.a, &f.b), Some(&f)),
                        None => open,
                    },
                    t => t,
                },
            },
        }
    }

    fn seek(&self, n: &search::Node<Self::State>) -> Option<Near> {
        let (bx, ctx) = (n.b, &*n.ctx);
        let (sa, sb, _) = &n.state;
        if !bx.iter().all(|x| x.lo.is_finite() && x.hi.is_finite()) {
            return None;
        }
        let pts = box_samples(bx, 4);
        let (mut vb, mut va) = (Vec::new(), Vec::new());
        eval_points(sb, ctx, &pts, &mut vb);
        eval_points(sa, ctx, &pts, &mut va);
        let mut order: Vec<usize> = (0..pts.len()).filter(|&k| pts[k].iter().all(|x| x.is_finite()) && (0..3).all(|j| bx[j].contains(pts[k][j]))).collect();
        // A sample where a >= L d has no point of A within d.
        let reach = ink_core::interval::mul_up(ink_core::interval::lipschitz(&ink_core::eval::eval_interval_grad(sa, ctx, grow_box(bx, self.d))), self.d);
        order.sort_by(|&i, &j| va[i].total_cmp(&va[j]));
        let walks = order.iter().filter(|&&k| inside(vb[k]) && !(va[k] >= reach)).take(WITNESS_STARTS);
        if let Some(w) = walks.copied().find_map(|k| self.walk(sa, ctx, pts[k])) {
            return Some(w);
        }
        order.sort_by(|&i, &j| va[i].max(vb[i]).total_cmp(&va[j].max(vb[j])));
        if let Some(w) = order.iter().take(WITNESS_STARTS).find_map(|&k| self.pair((sa, sb), ctx, pts[k])) {
            return Some(w);
        }
        if scope::read_params(sa, ctx).is_empty() && scope::read_params(sb, ctx).is_empty() {
            return None;
        }
        order.into_iter().take(4).find_map(|k| {
            let pushed = scope::pushed(&[sa, sb], ctx, pts[k])?.0;
            self.walk(sa, &pushed, pts[k]).or_else(|| self.pair((sa, sb), &pushed, pts[k]))
        })
    }
}

impl Clear<'_> {
    fn near(&self, bx: [I; 3], ctx: &Ctx, d: f64, sa: &Arc<Tape>, sb: &Arc<Tape>) -> Option<(Arc<Tape>, Arc<Tape>)> {
        let mut chb = vec![BOTH; sb.len()];
        if eval_interval(sb, ctx, bx, Some(&mut chb)).none_inside() {
            return None;
        }
        let mut cha = vec![BOTH; sa.len()];
        if eval_interval(sa, ctx, grow_box(bx, d), Some(&mut cha)).none_inside() {
            return None;
        }
        Some((sa.narrowed(&cha), sb.narrowed(&chb)))
    }

    fn ask(&self, bx: [I; 3], ctx: &Ctx, full: (&Arc<Tape>, &Arc<Tape>), asked: (&Arc<Tape>, &Arc<Tape>), flat: Option<&Flat>) -> search::Test<Pair, Near> {
        use ink_core::interval::{add_up, lipschitz, mul_up, norm, sqrt_up};
        use search::Test::{Open, Settled};
        let (still, gap2) = flat.map_or(([false; 3], 0.0), |f| (f.still, f.gap2));
        let d2 = mul_up(self.d, self.d);
        if gap2 >= d2 {
            return Settled;
        }
        let d = if gap2 > 0.0 { sqrt_up(add_up(d2, -gap2)).min(self.d) } else { self.d };
        let (sa, sb) = match flat {
            Some(_) => match self.near(bx, ctx, d, asked.0, asked.1) {
                Some(x) => x,
                None => return Settled,
            },
            None => (asked.0.clone(), asked.1.clone()),
        };
        let grown = grow_box(bx, d);
        let (c, hw) = crate::centred::centre_reach(bx);
        let hw: V3 = std::array::from_fn(|k| if still[k] { 0.0 } else { hw[k] });
        let r = norm(hw);

        let ga = ink_core::eval::eval_interval_grad(&sa, ctx, grown);
        let la = lipschitz(&ga);
        let ac = eval_interval_scope(&sa, ctx, c.map(I::point), None).lo;
        let alo = eval_interval(&sa, ctx, bx, None).lo;
        if la.is_finite() && ac > 0.0 && (d > 0.0 && alo >= mul_up(d, la) || ac >= mul_up(la, add_up(r, d))) {
            return Settled;
        }
        if la.is_finite() && crate::centred::centred_at_least(&[(&sb, 0.0), (&sa, mul_up(la, d))], ctx, bx, 0.0) {
            return Settled;
        }
        let (mut params, mut t) = (Vec::new(), 0.0);
        let mut ps = scope::splittable(&sa, ctx, scope::PARAM_SPLITS);
        ps.extend(scope::splittable(&sb, ctx, scope::PARAM_SPLITS));
        let ts = scope::spans_t(&sa, ctx) || scope::spans_t(&sb, ctx);
        if !ps.is_empty() || ts {
            let (ra, blur_a) = ink_core::eval::eval_interval_scope_blur(&sa, ctx, grown, None);
            let (rb, blur_b) = ink_core::eval::eval_interval_scope_blur(&sb, ctx, bx, None);
            if ra.none_inside() || rb.none_inside() {
                return Settled;
            }
            let lb = lipschitz(&ink_core::eval::eval_interval_grad(&sb, ctx, bx));
            let (shares, tb) = scope_shares(ctx, &[(&blur_a, la), (&blur_b, lb)]);
            ps.sort_unstable();
            ps.dedup();
            params = ps.iter().map(|&k| (k, share(&shares, k))).collect();
            t = if ts { tb } else { 0.0 };
        }
        // Every point of B here is at least a / L from A, where a > 0 there.
        let bound = if la.is_finite() && la > 0.0 { (alo / la).next_down().max(((ac / la).next_down() - r.next_up()).next_down()) } else { 0.0 };
        let space: V3 = std::array::from_fn(|k| match slope_share(&ga, la, k) {
            0.0 => 0.0,
            s => s * hw[k],
        });
        // Flat, the rests' bound and the gap in quadrature.
        let bound = bound.clamp(0.0, d);
        let bound = if gap2 > 0.0 { ((bound * bound).next_down() + gap2).next_down().max(0.0).sqrt().next_down().clamp(0.0, self.d) } else { bound };
        let space = std::array::from_fn(|k: usize| if still[k] { 0.0 } else { space[k] });
        let state = match flat {
            Some(_) => (full.0.clone(), full.1.clone(), Some(Flat { a: sa, b: sb, still, gap2 })),
            None => (sa, sb, None),
        };
        Open { bound, smear: search::Smear { space, params, t, still }, state }
    }

    fn walk(&self, sa: &Arc<Tape>, ctx: &Ctx, q: V3) -> Option<Near> {
        let mut p = q;
        for _ in 0..12 {
            let g = ink_core::eval::eval_grads(sa, ctx, &[p])[0];
            if inside(g[0]) {
                return self.confirmed(ctx, q, p);
            }
            let n2 = g[1] * g[1] + g[2] * g[2] + g[3] * g[3];
            if !(n2 > 0.0) {
                return None;
            }
            let k = (g[0] + 1e-3 * self.d) / n2;
            p = [p[0] - k * g[1], p[1] - k * g[2], p[2] - k * g[3]];
        }
        None
    }

    fn pair(&self, (sa, sb): (&Arc<Tape>, &Arc<Tape>), ctx: &Ctx, x: V3) -> Option<Near> {
        let onto = |t: &Tape, p: V3| match Confirm::new(ctx).below(t, p, 0.0) {
            true => Some(p),
            false => to_surface(t, ctx, p, 1e-12 * self.scale).and_then(|y| confirm_inside(t, ctx, y, self.scale)),
        };
        let q = onto(sb, x)?;
        let p = onto(sa, q)?;
        let (gap, p, q) = closer_pair(sa, sb, ctx, p, q, self.scale);
        if !(gap < self.d) {
            return None;
        }
        let room = 0.25 * (self.d - gap);
        let deeper = |t: &Tape, x: V3| {
            let g = eval_grads(t, ctx, &[x])[0];
            let n = (g[1] * g[1] + g[2] * g[2] + g[3] * g[3]).sqrt();
            [x[0] - room * g[1] / n, x[1] - room * g[2] / n, x[2] - room * g[3] / n]
        };
        self.confirmed(ctx, deeper(sb, q), deeper(sa, p)).or_else(|| self.confirmed(ctx, q, p))
    }

    fn confirmed(&self, ctx: &Ctx, q: V3, p: V3) -> Option<Near> {
        let mut confirm = Confirm::new(ctx);
        let ok = q.iter().chain(&p).all(|v| v.is_finite()) && (0..3).all(|k| self.region[k].contains(q[k])) && distance_up(p, q) < self.d;
        (ok && confirm.below(self.b, q, 0.0) && confirm.below(self.a, p, 0.0)).then(|| (q, p, At::of(ctx)))
    }
}

pub struct Way {
    pub grown: Arc<Tape>,
    pub covered: Arc<Tape>,
    pub lo: V3,
    pub hi: V3,
    pub swapped: bool,
}

pub fn clearance(ways: &[Way], ctx: &Ctx, d: f64, finest: f64, budget: usize) -> (Verdict, Option<(V3, V3)>, f64) {
    let (tapes, region) = ways_meta(ways);
    let inputs = |fp: &mut ink_core::graph::Fingerprint| {
        ways_fingerprint(ways, fp);
        fp.f64(d).f64(finest).word(budget as u64);
    };
    let (v, pair, h) = crate::cache::memo_region(crate::code(), "clearance", &tapes, ctx, region, inputs, |c| {
        let (v, pair, h, _) = clearance_now(ways, c, d, finest, budget);
        (v, pair, h)
    });
    (at_moment(v, ctx, &tapes), pair, h)
}

fn ways_meta(ways: &[Way]) -> (Vec<&Tape>, (V3, V3)) {
    let tapes = ways.iter().flat_map(|w| [&*w.grown, &*w.covered]).collect();
    let region = ways.first().map_or(([0.0; 3], [0.0; 3]), |w| (w.lo, w.hi));
    (tapes, region)
}

fn ways_fingerprint(ways: &[Way], fp: &mut ink_core::graph::Fingerprint) {
    for w in ways {
        w.lo.iter().chain(&w.hi).for_each(|v| _ = fp.f64(*v));
        fp.word(w.swapped as u64);
    }
}

fn clear_for<'a>(w: &'a Way, a: &'a Arc<Tape>, d: f64) -> Clear<'a> {
    Clear { a, b: &w.covered, d, region: std::array::from_fn(|k| I::new(w.lo[k], w.hi[k])), scale: max_extent(w.lo, w.hi).min(f64::MAX) }
}

fn start_searches(ways: &[Way], ctx: &Arc<Ctx>, d: f64, finest: f64) -> (Vec<Arc<Tape>>, Vec<search::Search<Pair, Near>>) {
    let near: Vec<Arc<Tape>> = ways.iter().map(|w| focus(&w.grown, ctx, w.lo.map(|x| (x - d).next_down()), w.hi.map(|x| (x + d).next_up()))).collect();
    let searches = ways
        .iter()
        .zip(&near)
        .map(|(w, a)| {
            let q = clear_for(w, a, d);
            search::Search::new(&q, vec![search::Node { b: q.region, ctx: ctx.clone(), state: (a.clone(), w.covered.clone(), None) }], search::Precision::holds(finest))
        })
        .collect();
    (near, searches)
}

fn decide(
    ways: &[Way],
    near: &[Arc<Tape>],
    searches: &mut [search::Search<Pair, Near>],
    ended: &mut [Option<search::Undecided>],
    d: f64,
    budget: usize,
) -> Option<(usize, Option<Near>)> {
    loop {
        let k = (0..ended.len()).filter(|&k| ended[k].is_none()).min_by(|&i, &j| searches[i].volume().total_cmp(&searches[j].volume()))?;
        let others: usize = searches.iter().enumerate().filter(|x| x.0 != k).map(|x| x.1.tested()).sum();
        match searches[k].round(&clear_for(&ways[k], &near[k], d), budget.saturating_sub(others)) {
            None => {}
            Some(search::Outcome::Unknown(u)) => ended[k] = Some(u),
            Some(search::Outcome::Proven) => return Some((k, None)),
            Some(search::Outcome::Found(w)) => return Some((k, Some(w))),
        }
    }
}

fn total_tested(searches: &[search::Search<Pair, Near>]) -> usize {
    searches.iter().map(search::Search::tested).sum()
}

pub(super) fn best(ended: &[Option<search::Undecided>]) -> Option<(usize, search::Undecided)> {
    let (k, u) = ended.iter().enumerate().filter_map(|(k, u)| Some((k, u.as_ref()?))).max_by(|x, y| x.1.bound.total_cmp(&y.1.bound).then(y.0.cmp(&x.0)))?;
    let stopped = ended.iter().flatten().any(|u| u.ended == Ended::Stopped);
    Some((k, search::Undecided { ended: if stopped { Ended::Stopped } else { u.ended }, ..u.clone() }))
}

pub(super) fn clearance_now(ways: &[Way], ctx: &Ctx, d: f64, finest: f64, budget: usize) -> (Verdict, Option<(V3, V3)>, f64, usize) {
    let ctx = Arc::new(in_span(ctx));
    let (near, mut searches) = start_searches(ways, &ctx, d, finest);
    let mut ended: Vec<Option<search::Undecided>> = vec![None; ways.len()];
    for hunt in [false, true] {
        if hunt {
            if ended.iter().flatten().any(|u| u.stopped()) {
                break;
            }
            searches.iter_mut().for_each(|s| s.hunt());
            ended.fill(None);
        }
        match decide(ways, &near, &mut searches, &mut ended, d, budget) {
            None => {}
            Some((k, None)) => return (Verdict::Proven, None, searches[k].res(), total_tested(&searches)),
            Some((k, Some((q, p, at)))) => {
                let v = Verdict::Disproven { witness: q, t: at.t, value: distance_up(p, q), params: at.params };
                return (v, Some(if ways[k].swapped { (p, q) } else { (q, p) }), searches[k].res(), total_tested(&searches));
            }
        }
    }
    let hunts: Vec<search::Hunt> = ended.iter().flatten().filter_map(|u| u.hunt).collect();
    let hunt = (!hunts.is_empty()).then(|| {
        use search::HuntEnd::{Budget, Cap, Stuck, Time};
        let by = |e| hunts.iter().any(|h| h.stopped == e);
        let stopped = if by(Time) {
            Time
        } else if hunts.iter().all(|h| h.stopped == Stuck) {
            Stuck
        } else if by(Cap) {
            Cap
        } else {
            Budget
        };
        search::Hunt { cells: hunts.iter().map(|h| h.cells).sum(), stopped }
    });
    let Some((k, u)) = best(&ended) else {
        return (Verdict::Unknown { cells: 0, volume: 0.0, ended: Ended::Finest, cell: None, attained: None, hunt: None }, None, finest, total_tested(&searches));
    };
    let attained = (u.bound > 0.0).then(|| (d - u.bound).next_up());
    (Verdict::Unknown { cells: u.cells, volume: u.volume, ended: u.ended, cell: u.cell, attained, hunt }, None, searches[k].res(), total_tested(&searches))
}

#[derive(Clone, Debug, serde::Serialize, serde::Deserialize)]
pub struct MinDistance {
    pub lower: f64,
    pub upper: Option<(f64, V3, V3)>,
    pub ended: Option<Ended>,
    pub res: f64,
    pub tested: usize,
}

pub fn min_distance(ways: &[Way], ctx: &Ctx, far: f64, seed: Option<(f64, V3, V3)>, tol: f64, finest: f64, budget: usize) -> MinDistance {
    let (tapes, region) = ways_meta(ways);
    let inputs = |fp: &mut ink_core::graph::Fingerprint| {
        ways_fingerprint(ways, fp);
        fp.f64(far).f64(tol).f64(finest).word(budget as u64);
        if let Some((g, p, q)) = seed {
            [g].iter().chain(&p).chain(&q).for_each(|v| _ = fp.f64(*v));
        }
    };
    crate::cache::memo_region(crate::code(), "min distance", &tapes, ctx, region, inputs, |c| min_distance_now(ways, c, far, seed, tol, finest, budget))
}

pub(super) fn min_distance_now(ways: &[Way], ctx: &Ctx, far: f64, seed: Option<(f64, V3, V3)>, tol: f64, finest: f64, budget: usize) -> MinDistance {
    let ctx = Arc::new(in_span(ctx));
    let mut upper = seed;
    let mut d = seed.map_or(far, |u| u.0 - tol);
    if !(d > 0.0) {
        return MinDistance { lower: 0.0, upper, ended: None, res: f64::INFINITY, tested: 0 };
    }
    let (near, mut searches) = start_searches(ways, &ctx, d, finest);
    let mut ended: Vec<Option<search::Undecided>> = vec![None; ways.len()];
    let res = |s: &[search::Search<Pair, Near>]| s.iter().map(|s| s.res()).fold(f64::INFINITY, f64::min);
    while let Some((k, found)) = decide(ways, &near, &mut searches, &mut ended, d, budget) {
        let Some((q, p, _)) = found else {
            return MinDistance { lower: d, upper, ended: None, res: res(&searches), tested: total_tested(&searches) };
        };
        let w = &ways[k];
        let (gap, p, q) = closer_pair(&w.grown, &w.covered, &ctx, p, q, max_extent(w.lo, w.hi).min(f64::MAX));
        let pair = if w.swapped { (gap, q, p) } else { (gap, p, q) };
        if upper.is_none_or(|u| gap < u.0) {
            upper = Some(pair);
        }
        // d only shrinks: boxes settled at this d may not hold at more.
        if gap - tol < d {
            d = gap - tol;
            if !(d > 0.0) {
                return MinDistance { lower: 0.0, upper, ended: None, res: res(&searches), tested: total_tested(&searches) };
            }
            searches.iter_mut().for_each(|s| s.settle_from(d));
            ended.fill(None);
        }
    }
    let u = best(&ended).map(|(_, u)| u);
    let lower = u.as_ref().map_or(0.0, |u| u.bound.clamp(0.0, d));
    MinDistance { lower, upper, ended: Some(u.map_or(Ended::Finest, |u| u.ended)), res: res(&searches), tested: total_tested(&searches) }
}
