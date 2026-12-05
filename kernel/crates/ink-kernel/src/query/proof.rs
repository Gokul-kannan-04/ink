use crate::search;
use ink_core::V3;
use ink_core::eval::{Ctx, eval_grads, eval_interval};
use ink_core::interval::I;
use ink_core::tape::{BOTH, Tape};
use std::sync::Arc;

#[cfg(test)]
thread_local!(pub(super) static WORK: std::cell::Cell<(usize, usize)> = const { std::cell::Cell::new((0, 0)) });

pub(super) fn worked(tape: &Tape) {
    worked_len(tape.len());
}

pub(super) fn worked_len(_n: usize) {
    #[cfg(test)]
    WORK.with(|w| w.set((w.get().0 + _n, w.get().1.max(_n))));
}

#[derive(Clone, Debug, PartialEq, serde::Serialize, serde::Deserialize)]
pub enum Verdict {
    Proven,
    Disproven { witness: V3, t: f64, value: f64, params: Vec<(u32, f64)> },
    Unknown { cells: usize, volume: f64, ended: Ended, cell: Option<[V3; 2]>, attained: Option<f64>, hunt: Option<search::Hunt> },
}

#[derive(Clone, Copy, Debug, PartialEq, serde::Serialize, serde::Deserialize)]
pub enum Ended {
    Finest,
    Limit,
    Stopped,
}

/// The f64 evaluator can round below a level the real value is above (x x - (2 x - 1) at x = 1 + 2^-27):
/// a witness counts only once bounds rounded outward confirm it.
pub(super) struct Confirm {
    at: Ctx,
    in_span: bool,
    slots: Vec<I>,
}

impl Confirm {
    pub(super) fn new(ctx: &Ctx) -> Confirm {
        Confirm { at: ctx.point(), in_span: ctx.in_scope(), slots: Vec::new() }
    }
    pub(super) fn below(&mut self, tape: &Tape, p: V3, level: f64) -> bool {
        self.in_span && ink_core::eval::eval_interval_in(tape, &self.at, p.map(I::point), None, &mut self.slots).hi < level
    }
    pub(super) fn inside(&mut self, tape: &Tape, b: [I; 3]) -> bool {
        self.in_span && ink_core::eval::eval_interval_in(tape, &self.at, b, None, &mut self.slots).all_inside()
    }
}

pub(super) fn in_span(ctx: &Ctx) -> Ctx {
    ctx.into_scope()
}

pub(crate) fn signed(t: &Arc<Tape>, ctx: &Ctx, b: [I; 3]) -> Arc<Tape> {
    let mut vals = Vec::new();
    let mut ch = vec![BOTH; t.len()];
    match ink_core::eval::eval_interval_clamped(t, ctx, b, &[], &mut vals) {
        Some(_) if t.sign_choices(&vals, &mut ch) => t.narrowed(&ch),
        _ => t.clone(),
    }
}

pub(super) fn scope_shares(ctx: &Ctx, blurs: &[(&Vec<(ink_core::graph::Var, f64)>, f64)]) -> (Vec<(u32, f64)>, f64) {
    use ink_core::graph::Var;
    let (mut shares, mut t): (Vec<(u32, f64)>, f64) = (Vec::new(), 0.0);
    for &(blur, l) in blurs {
        for &(v, x) in blur.iter() {
            let x = if x == 0.0 {
                0.0
            } else if l.is_finite() && l > 0.0 {
                x / l
            } else {
                f64::INFINITY
            };
            match v {
                // NaN: as large as any.
                Var::T => t = if x.is_nan() || t.is_nan() { f64::NAN } else { t.max(x) },
                Var::Param(j) if ctx.p_spans.is_derived(j) => shares.extend(ctx.p_spans.sources(j).into_iter().map(|k| (k, x))),
                Var::Param(j) => shares.push((j, x)),
                _ => {}
            }
        }
    }
    shares.sort_unstable_by(|p, q| p.0.cmp(&q.0).then(q.1.total_cmp(&p.1)));
    shares.dedup_by_key(|x| x.0);
    (shares, t)
}

pub(super) fn share(shares: &[(u32, f64)], k: u32) -> f64 {
    shares.binary_search_by_key(&k, |x| x.0).map_or(0.0, |i| shares[i].1)
}

pub(super) fn grow_box(b: [I; 3], d: f64) -> [I; 3] {
    b.map(|x| I::new((x.lo - d).next_down(), (x.hi + d).next_up()))
}

pub(super) fn intersect_boxes(a: [I; 3], b: [I; 3]) -> Option<[I; 3]> {
    let c: [I; 3] = std::array::from_fn(|k| I { lo: a[k].lo.max(b[k].lo), hi: a[k].hi.min(b[k].hi) });
    c.iter().all(|x| x.lo <= x.hi).then_some(c)
}

pub(crate) fn box_samples(bx: [I; 3], k: usize) -> Vec<V3> {
    let s: V3 = std::array::from_fn(|j| (bx[j].hi - bx[j].lo) / k as f64);
    let mut out = Vec::with_capacity(k * k * k);
    for a in 0..k {
        for b in 0..k {
            for c in 0..k {
                out.push([bx[0].lo + s[0] * (c as f64 + 0.5), bx[1].lo + s[1] * (b as f64 + 0.5), bx[2].lo + s[2] * (a as f64 + 0.5)]);
            }
        }
    }
    out
}

pub fn asked_moment(ctx: &Ctx, tapes: &[&Tape]) -> Option<f64> {
    (!ink_core::tape::Names::of(tapes, ctx).reads_t).then(|| in_span(ctx).t)
}

pub(crate) fn at_moment(mut v: Verdict, ctx: &Ctx, tapes: &[&Tape]) -> Verdict {
    if let Verdict::Disproven { t, .. } = &mut v
        && let Some(m) = asked_moment(ctx, tapes)
    {
        *t = m;
    }
    v
}

pub fn confirm_inside(tape: &Tape, ctx: &Ctx, p: V3, scale: f64) -> Option<V3> {
    let mut confirm = Confirm::new(ctx);
    let ok = |c: &mut Confirm, x: V3| x.iter().all(|v| v.is_finite()) && c.below(tape, x, 0.0);
    if ok(&mut confirm, p) {
        return Some(p);
    }
    let g = eval_grads(tape, ctx, &[p])[0];
    let n = (g[1] * g[1] + g[2] * g[2] + g[3] * g[3]).sqrt();
    if !(n > 0.0 && n.is_finite()) {
        return None;
    }
    let mut depth = 1e-12 * scale;
    for _ in 0..7 {
        let k = (g[0] / n + depth) / n;
        let x = [p[0] - k * g[1], p[1] - k * g[2], p[2] - k * g[3]];
        if ok(&mut confirm, x) {
            return Some(x);
        }
        depth *= 10.0;
    }
    None
}

/// The tape is above 0 at every point of b past the box returned.
pub(super) fn contract(t: &Tape, ctx: &Ctx, b: [I; 3]) -> Option<[I; 3]> {
    contract_to(t, ctx, b, [8; 3])
}

pub(super) fn contract_to(t: &Tape, ctx: &Ctx, b: [I; 3], depths: [u32; 3]) -> Option<[I; 3]> {
    fn end(may: &dyn Fn(I) -> bool, x: I, depth: u32, up: bool) -> Option<f64> {
        if !may(x) {
            return None;
        }
        if depth == 0 || !(x.lo < x.mid() && x.mid() < x.hi) {
            return Some(if up { x.lo } else { x.hi });
        }
        let (l, h) = (I::new(x.lo, x.mid()), I::new(x.mid(), x.hi));
        let (first, then) = if up { (l, h) } else { (h, l) };
        end(may, first, depth - 1, up).or_else(|| end(may, then, depth - 1, up))
    }
    let mut b = b;
    for (i, below, axes) in t.conjuncts() {
        let Some(k) = (0..3).find(|&k| axes == 1 << k && depths[k] > 0) else { continue };
        let term = t.cone(i);
        let may = |x: I| {
            let mut c = b;
            c[k] = x;
            let v = eval_interval(&term, ctx, c, None);
            if below { !(v.lo > 0.0) } else { !(v.hi < 0.0) }
        };
        let lo = end(&may, b[k], depths[k], true)?;
        let hi = end(&may, b[k], depths[k], false)?;
        b[k] = I::new(lo, hi);
    }
    Some(b)
}
