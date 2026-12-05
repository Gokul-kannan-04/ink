use crate::octree::Local;
use ink_core::V3;
use ink_core::eval::{eval_interval, eval_interval_in, eval_point, span_mid};
use ink_core::interval::{I, add_o, mul_o, sub_o};
use ink_core::sign::inside;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Side {
    Inside,
    Outside,
}

impl Side {
    pub fn holds(self, v: f64) -> bool {
        match self {
            Side::Inside => inside(v),
            Side::Outside => !inside(v),
        }
    }

    fn holds_on(self, v: I) -> bool {
        match self {
            Side::Inside => v.all_inside(),
            Side::Outside => v.none_inside(),
        }
    }

    fn other(self) -> Self {
        match self {
            Side::Inside => Side::Outside,
            Side::Outside => Side::Inside,
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RayHit {
    pub t: f64,
    pub rounding: Option<f64>,
}

/// A stretch of `side` longer than eps is never stepped over, and a touch that does not cross is not a crossing.
pub fn ray_to(local: &Local, o: V3, dir: V3, range: (f64, f64), side: Side, eps: f64) -> Option<RayHit> {
    ray_to_within(local, o, dir, range, side, eps, f64::INFINITY)
}

struct Evals<'l, 'a>(&'l Local<'a>, std::cell::Cell<usize>);

impl Evals<'_, '_> {
    fn add(&self, n: usize) {
        self.1.set(self.1.get() + n);
    }
}

impl Drop for Evals<'_, '_> {
    fn drop(&mut self) {
        self.0.count_ray_evals(self.1.get());
    }
}

/// Segments are searched in order along the ray, so a hit at most `stop` is the one `ray_to` finds.
pub fn ray_to_within(local: &Local, o: V3, dir: V3, range: (f64, f64), side: Side, eps: f64, stop: f64) -> Option<RayHit> {
    search_ray(local, o, dir, range, side, eps, stop, true)
}

pub(crate) fn ray_candidate_within(local: &Local, o: V3, dir: V3, range: (f64, f64), side: Side, eps: f64, stop: f64) -> Option<f64> {
    search_ray(local, o, dir, range, side, eps, stop, false).map(|hit| hit.t)
}

fn search_ray(local: &Local, o: V3, dir: V3, (t0, t1): (f64, f64), side: Side, eps: f64, stop: f64, check_rounding: bool) -> Option<RayHit> {
    let ctx = local.ctx();
    let evals = Evals(local, std::cell::Cell::new(0));
    let at = |t: f64| [o[0] + t * dir[0], o[1] + t * dir[1], o[2] + t * dir[2]];
    let f = |t: f64| {
        evals.add(1);
        let p = at(t);
        eval_point(&local.tape_over(&p.map(I::point)), ctx, p)
    };
    let eps = eps.max(1e-9 * t1.abs());
    let decide = |r| (side.other().holds_on(r), side.holds_on(r));
    let point = |t: f64| {
        evals.add(1);
        let (p, b) = (at(t), segment_box(o, dir, t, t));
        let b = std::array::from_fn(|k| I::new(b[k].lo.min(p[k]), b[k].hi.max(p[k])));
        eval_interval(&local.tape_over(&b), ctx, b, None)
    };
    let hit = |t: f64| {
        if !check_rounding {
            return RayHit { t, rounding: None };
        }
        let r = point(t);
        let sure = decide(r).1 || (0..=20).rev().map(|i| t + eps * 0.5f64.powi(i)).filter(|&s| s <= t1).any(|s| decide(point(s)).1);
        RayHit { t, rounding: (!sure).then(|| r.lo.abs().max(r.hi.abs())) }
    };
    let start = f(t0);
    if side.holds(start) {
        return Some(hit(t0));
    }
    let (mut from, mut len) = (t0, if start.is_finite() { start.abs().max(eps) } else { eps });
    let (mut stack, mut slots) = (Vec::new(), Vec::new());
    loop {
        let (a, b) = match stack.pop() {
            Some(s) => s,
            None if from < t1 => {
                let s = (from, (from + len).min(t1));
                (from, len) = (s.1, 2.0 * len);
                s
            }
            None => return None,
        };
        if a > stop {
            return None;
        }
        evals.add(1);
        let bx = segment_box(o, dir, a, b);
        let tape = local.tape_over(&bx);
        let r = eval_interval_in(&tape, ctx, bx, None, &mut slots);
        let (mut none, mut all) = decide(r);
        if !none && !all {
            evals.add(2);
            let g = ink_core::eval::eval_interval_grad(&tape, ctx, bx);
            let rate = (0..3).fold(I::point(0.0), |s, k| add_o(s, mul_o(g.d[k], I::point(dir[k]))));
            let m = span_mid((a, b));
            let mid = eval_interval_in(&tape, ctx, segment_box(o, dir, m, m), None, &mut slots);
            if rate.lo.is_finite() && rate.hi.is_finite() && mid.lo.is_finite() && mid.hi.is_finite() {
                let e = add_o(mid, mul_o(rate, sub_o(I::new(a, b), I::point(m))));
                (none, all) = decide(e);
                let undecided = !(decide(mid).0 || decide(mid).1);
                if !none && !all && undecided && ink_core::interval::mag(rate) * (b - a) * 0.5 <= mid.hi - mid.lo {
                    let (fa, fb) = (f(a), f(b));
                    let t = match (side.holds(fa), side.holds(fb)) {
                        (false, true) => crossing(&f, side, (a, fa), (b, fb)),
                        _ => a,
                    };
                    return Some(match hit(t) {
                        h @ RayHit { rounding: None, .. } => h,
                        _ => RayHit { t: a, rounding: Some(e.lo.abs().max(e.hi.abs())) },
                    });
                }
            }
        }
        if none {
            continue;
        }
        if b - a <= eps.max(b.abs() * 1e-12) || all {
            let (fa, fb) = (f(a), f(b));
            if side.holds(fa) {
                return Some(hit(a));
            }
            if !side.holds(fb) {
                if b - a > eps {
                    let m = span_mid((a, b));
                    stack.push((m, b));
                    stack.push((a, m));
                }
                continue;
            }
            return Some(hit(crossing(&f, side, (a, fa), (b, fb))));
        }
        let m = span_mid((a, b));
        stack.push((m, b));
        stack.push((a, m));
    }
}

pub(crate) fn crossing_bracket(local: &Local, o: V3, dir: V3, t: f64, range: I, side: Side) -> Option<I> {
    let evals = Evals(local, std::cell::Cell::new(0));
    let mut slots = Vec::new();
    let mut point = |s: f64| {
        evals.add(1);
        let b = segment_box(o, dir, s, s);
        eval_interval_in(&local.tape_over(&b), local.ctx(), b, None, &mut slots)
    };
    let scale = o.into_iter().zip(dir).filter(|&(_, d)| d != 0.0).fold(t.abs().max(range.hi - range.lo), |s, (x, _)| s.max(x.abs()));
    let first = (f64::EPSILON * scale).max(0.0f64.next_up());
    let middle = point(t);
    // A zero can lie inside the regular solid, as at a flush union seam.
    let proven = |side, v: I| match side {
        Side::Inside => v.all_inside(),
        Side::Outside => v.clear_of_surface(),
    };
    let mut witness = |side: Side, end: f64| {
        if proven(side, middle) {
            return Some(t);
        }
        if end == t {
            return None;
        }
        let mut step = first.copysign(end - t);
        loop {
            let s = (t + step).clamp(range.lo, range.hi);
            if proven(side, point(s)) {
                return Some(s);
            }
            if s == end {
                return None;
            }
            step *= 4.0;
        }
    };
    Some(I::new(witness(side.other(), range.lo)?, witness(side, range.hi)?))
}

/// Illinois false position, bisecting after any step that leaves more than half the bracket.
pub(super) fn crossing(f: &dyn Fn(f64) -> f64, side: Side, (mut a, mut fa): (f64, f64), (mut b, mut fb): (f64, f64)) -> f64 {
    let (mut kept, mut halve) = (0i8, false);
    loop {
        let (w, mid) = (b - a, span_mid((a, b)));
        if mid <= a || mid >= b {
            break;
        }
        let m = if halve { mid } else { a + w * (fa / (fa - fb)) };
        let m = if m > a && m < b { m } else { mid };
        let fm = f(m);
        if side.holds(fm) {
            (b, fb) = (m, fm);
            if kept == -1 {
                fa *= 0.5;
            }
            kept = -1;
        } else {
            (a, fa) = (m, fm);
            if kept == 1 {
                fb *= 0.5;
            }
            kept = 1;
        }
        halve = b - a > 0.5 * w;
    }
    b
}

/// Rounded outward: nearest ends can miss a sliver of the segment.
pub(crate) fn segment_box(o: V3, dir: V3, t0: f64, t1: f64) -> [I; 3] {
    std::array::from_fn(|k| add_o(I::point(o[k]), mul_o(I::new(t0, t1), I::point(dir[k]))))
}

#[cfg(test)]
mod tests {
    use super::*;
    use ink_core::eval::Ctx;
    use ink_core::graph::{Graph, UnOp, Var};
    use ink_core::tape::Tape;
    use std::sync::Arc;

    #[test]
    fn interior_seam_at_a_double_root_is_no_exit() {
        let mut g = Graph::new();
        let x = g.var(Var::X);
        let one = g.constant(1.0);
        let d = g.sub(x, one);
        let squared = g.un(UnOp::Square, d);
        let f = g.neg(squared);
        let tape = Arc::new(Tape::new(&g, f));
        let ctx = Ctx::new(0.0, vec![]);
        let local = Local::whole(&tape, &ctx);

        assert_eq!(crossing_bracket(&local, [0.0; 3], [1.0, 0.0, 0.0], 1.0, I::new(0.9, 1.1), Side::Outside), None);
    }
}
