//! First-order outward-rounded affine interval evaluator for tight branch pruning.
//!
//! Plain interval arithmetic treats the two operands of `min(a, b)` and `max(a, b)`
//! independently, so neighbouring smooth edges sharing a tangent direction overlap
//! across a box even when one strictly dominates the other at every point in the box.
//! Tracking each value as `c + g · e + [-r, r]` with `e ∈ [-1, 1]^3` preserves the
//! shared first-order slope across `add`, `sub`, `mul`, `div`, `square`, `sqrt`,
//! `sin`, `cos`, `min`, and `max`, letting strict real-valued dominance
//! (`(b - a).hi < 0`) drop dominated neighbours across the box.

use super::context::{Ctx, fixed, fixed_value};
use super::gradient::Slopes;
use super::promise::Frames;
use super::range::{interval_ins, remainder_within};
use crate::graph::{BinOp, UnOp, Var};
use crate::interval::{self, I, add_up, mul_up, sqrt_up};
use crate::tape::{BOTH, FIRST, Op, SECOND, Tape};

/// Conservative branchless upward-rounding factor for sums of <= 8 non-negative floats:
/// each round-to-nearest op loses at most 0.5 ulp, so 1 + 16 ulp strictly covers the
/// accumulated rounding error while `+ TINY` strictly covers subnormal underflow.
const ROUND_UP: f64 = 1.0 + 32.0 * f64::EPSILON;
const TINY: f64 = 64.0 * f64::MIN_POSITIVE;

#[derive(Clone, Copy, Debug)]
struct A {
    c: f64,
    g: [f64; 3],
    /// Non-negative error radius; non-finite means no affine bound (fall back to plain `I`).
    e: f64,
}

#[inline(always)]
fn sub_up(a: f64, b: f64) -> f64 {
    add_up(a, -b)
}

#[inline(always)]
fn div_up(a: f64, b: f64) -> f64 {
    if a == 0.0 { 0.0 } else { (a / b).next_up() }
}

impl A {
    const ANY: A = A { c: 0.0, g: [0.0; 3], e: f64::INFINITY };

    #[inline(always)]
    fn finite_parts(self) -> bool {
        self.e.is_finite() && self.e >= 0.0 && self.c.is_finite() && self.g[0].is_finite() && self.g[1].is_finite() && self.g[2].is_finite()
    }

    #[inline(always)]
    fn ok(self) -> bool {
        self.bounds().is_finite()
    }

    #[inline(always)]
    fn checked(self) -> A {
        if self.ok() { self } else { A::ANY }
    }

    #[inline(always)]
    fn checked_or(self, vi: I) -> A {
        if self.ok() { self } else { A::from_interval(vi) }
    }

    #[inline(always)]
    fn constant(v: f64) -> A {
        if v.is_finite() { A { c: v, g: [0.0; 3], e: 0.0 } } else { A::ANY }
    }

    #[inline(always)]
    fn from_interval(v: I) -> A {
        if !v.is_finite() || v.lo > v.hi {
            return A::ANY;
        }
        if v.lo == v.hi {
            return A::constant(v.lo);
        }
        let c = v.mid();
        let e = sub_up(c, v.lo).max(sub_up(v.hi, c));
        A { c, g: [0.0; 3], e }.checked()
    }

    #[inline(always)]
    fn coord(v: I, axis: usize) -> A {
        if !v.is_finite() || v.lo > v.hi {
            return A::ANY;
        }
        if v.lo == v.hi {
            return A::constant(v.lo);
        }
        let c = v.mid();
        let r = sub_up(c, v.lo).max(sub_up(v.hi, c));
        let mut g = [0.0; 3];
        g[axis] = r;
        A { c, g, e: 0.0 }.checked()
    }

    #[inline(always)]
    fn rad(self) -> f64 {
        let s = self.g[0].abs() + self.g[1].abs() + self.g[2].abs() + self.e;
        if s == 0.0 { 0.0 } else { s * ROUND_UP + TINY }
    }

    #[inline(always)]
    fn bounds(self) -> I {
        if !self.finite_parts() {
            return I::ENTIRE;
        }
        let r = self.rad();
        if !r.is_finite() {
            return I::ENTIRE;
        }
        I::new(-add_up(-self.c, r), add_up(self.c, r))
    }

    #[inline(always)]
    fn neg(self) -> A {
        if !self.ok() {
            return A::ANY;
        }
        A { c: -self.c, g: [-self.g[0], -self.g[1], -self.g[2]], e: self.e }
    }

    #[inline(always)]
    fn add(self, b: A) -> A {
        if !self.ok() || !b.ok() {
            return A::ANY;
        }
        let c = self.c + b.c;
        let g = [self.g[0] + b.g[0], self.g[1] + b.g[1], self.g[2] + b.g[2]];
        let m = c.abs() + g[0].abs() + g[1].abs() + g[2].abs();
        let e = (self.e + b.e + m * f64::EPSILON) * ROUND_UP + TINY;
        A { c, g, e }.checked()
    }

    #[inline(always)]
    fn sub(self, b: A) -> A {
        self.add(b.neg())
    }

    #[inline(always)]
    fn scale(self, k: f64) -> A {
        if !self.ok() || !k.is_finite() {
            return A::ANY;
        }
        if k == 0.0 {
            return A::constant(0.0);
        }
        let c = self.c * k;
        let g = [self.g[0] * k, self.g[1] * k, self.g[2] * k];
        let m = c.abs() + g[0].abs() + g[1].abs() + g[2].abs();
        let e = (self.e * k.abs() + m * f64::EPSILON) * ROUND_UP + TINY;
        A { c, g, e }.checked()
    }

    #[inline(always)]
    fn is_point(self) -> bool {
        self.e == 0.0 && self.g[0] == 0.0 && self.g[1] == 0.0 && self.g[2] == 0.0 && self.c.is_finite()
    }

    #[inline(always)]
    fn mul(self, b: A, vi: I) -> A {
        if !self.ok() || !b.ok() {
            return A::from_interval(vi);
        }
        if b.is_point() {
            return self.scale(b.c).checked_or(vi);
        }
        if self.is_point() {
            return b.scale(self.c).checked_or(vi);
        }
        let ra = self.rad();
        let rb = b.rad();
        let c = self.c * b.c;
        let p0 = self.c * b.g[0];
        let q0 = b.c * self.g[0];
        let p1 = self.c * b.g[1];
        let q1 = b.c * self.g[1];
        let p2 = self.c * b.g[2];
        let q2 = b.c * self.g[2];
        let g = [p0 + q0, p1 + q1, p2 + q2];
        let m = c.abs() + p0.abs() + q0.abs() + p1.abs() + q1.abs() + p2.abs() + q2.abs() + g[0].abs() + g[1].abs() + g[2].abs();
        let e = (self.c.abs() * b.e + b.c.abs() * self.e + ra * rb + m * f64::EPSILON) * ROUND_UP + TINY;
        A { c, g, e }.checked_or(vi)
    }

    #[inline(always)]
    fn div(self, b: A, vi: I) -> A {
        if !self.ok() || !b.is_point() || b.c == 0.0 {
            return A::from_interval(vi);
        }
        let d = b.c;
        let c = self.c / d;
        let g = [self.g[0] / d, self.g[1] / d, self.g[2] / d];
        let m = c.abs() + g[0].abs() + g[1].abs() + g[2].abs();
        let e = (self.e / d.abs() + m * f64::EPSILON) * ROUND_UP + TINY;
        A { c, g, e }.checked_or(vi)
    }

    #[inline(always)]
    fn square(self, vi: I) -> A {
        if !self.ok() {
            return A::from_interval(vi);
        }
        let r = self.rad();
        let half_r2 = 0.5 * (r * r) * ROUND_UP + TINY;
        let two_c = 2.0 * self.c;
        let c0 = self.c * self.c;
        let c = c0 + half_r2;
        let g = [two_c * self.g[0], two_c * self.g[1], two_c * self.g[2]];
        let m = c0.abs() + c.abs() + g[0].abs() + g[1].abs() + g[2].abs();
        let e = (two_c.abs() * self.e + half_r2 + m * f64::EPSILON) * ROUND_UP + TINY;
        A { c, g, e }.checked_or(vi)
    }

    /// Concave linearization of `sqrt(t)` on `[lo, hi]` with `lo > 0`:
    /// for any `alpha > 0`, `sqrt(t) - alpha*t <= 1 / (4*alpha)` for all `t >= 0`,
    /// and by concavity its minimum on `[lo, hi]` is at `lo` or `hi`.
    #[inline(always)]
    fn sqrt(self, a_i: I, out_i: I) -> A {
        if !self.ok() {
            return A::from_interval(out_i);
        }
        let dom = interval::meet(self.bounds(), a_i);
        if !(dom.lo > 0.0 && dom.hi.is_finite()) {
            return A::from_interval(out_i);
        }
        let s0 = interval::un(UnOp::Sqrt, I::point(dom.lo)).lo;
        let s1 = sqrt_up(dom.hi);
        let alpha = 1.0 / (s0 + s1);
        if !(alpha > 0.0 && alpha.is_finite()) {
            return A::from_interval(out_i);
        }
        let s1_lo = interval::un(UnOp::Sqrt, I::point(dom.hi)).lo;
        let h_lo = -add_up(-s0, mul_up(alpha, dom.lo));
        let h_hi = -add_up(-s1_lo, mul_up(alpha, dom.hi));
        let min_h = h_lo.min(h_hi);
        let max_h = div_up(0.25, alpha);
        if !(min_h.is_finite() && max_h.is_finite() && min_h <= max_h) {
            return A::from_interval(out_i);
        }
        let zeta = 0.5 * min_h + 0.5 * max_h;
        let delta = sub_up(max_h, zeta).max(sub_up(zeta, min_h));
        let scaled = self.scale(alpha);
        if !scaled.ok() {
            return A::from_interval(out_i);
        }
        let c = scaled.c + zeta;
        let e = (scaled.e + delta + (c.abs() + s1) * f64::EPSILON) * ROUND_UP + TINY;
        A { c, g: scaled.g, e }.checked_or(out_i)
    }

    fn un_trig(self, op: UnOp, a_i: I, out_i: I) -> A {
        if !self.ok() {
            return A::from_interval(out_i);
        }
        let dom = interval::meet(self.bounds(), a_i);
        if !dom.is_finite() || !dom.contains(self.c) {
            return A::from_interval(out_i);
        }
        let df = match op {
            UnOp::Sin => interval::un(UnOp::Cos, dom),
            UnOp::Cos => -interval::un(UnOp::Sin, dom),
            _ => return A::from_interval(out_i),
        };
        let alpha = df.mid();
        let dd = sub_up(alpha, df.lo).max(sub_up(df.hi, alpha));
        let f0 = interval::un(op, I::point(self.c));
        let c0 = f0.mid();
        let e0 = sub_up(c0, f0.lo).max(sub_up(f0.hi, c0));
        let rem = dd * self.rad();
        let g = [alpha * self.g[0], alpha * self.g[1], alpha * self.g[2]];
        let m = g[0].abs() + g[1].abs() + g[2].abs();
        let e = (e0 + rem + alpha.abs() * self.e + 5.0 * (c0.abs() + m) * f64::EPSILON) * ROUND_UP + TINY;
        A { c: c0, g, e }.checked_or(out_i)
    }

    #[inline(always)]
    fn blend(self, b: A, vi: I, combine: impl FnOnce(I, I) -> I) -> A {
        if !self.ok() || !b.ok() {
            return A::from_interval(vi);
        }
        let gm = [0.5 * self.g[0] + 0.5 * b.g[0], 0.5 * self.g[1] + 0.5 * b.g[1], 0.5 * self.g[2] + 0.5 * b.g[2]];
        let da = ((self.g[0] - gm[0]).abs() + (self.g[1] - gm[1]).abs() + (self.g[2] - gm[2]).abs() + self.e) * ROUND_UP + TINY;
        let db = ((b.g[0] - gm[0]).abs() + (b.g[1] - gm[1]).abs() + (b.g[2] - gm[2]).abs() + b.e) * ROUND_UP + TINY;
        if !da.is_finite() || !db.is_finite() {
            return A::from_interval(vi);
        }
        let ra = I::new(-add_up(-self.c, da), add_up(self.c, da));
        let rb = I::new(-add_up(-b.c, db), add_up(b.c, db));
        let r = combine(ra, rb);
        if !r.is_finite() {
            return A::from_interval(vi);
        }
        let c = r.mid();
        let e = sub_up(c, r.lo).max(sub_up(r.hi, c));
        A { c, g: gm, e }.checked_or(vi)
    }

    #[inline(always)]
    fn hull(self, b: A, vi: I) -> A {
        self.blend(b, vi, |ra, rb| I::new(ra.lo.min(rb.lo), ra.hi.max(rb.hi)))
    }

    #[inline(always)]
    fn minmax(op: BinOp, a: A, b: A, vi: I, plain_c: u8) -> (A, u8) {
        if plain_c == FIRST {
            return (a.checked_or(vi), FIRST);
        }
        if plain_c == SECOND {
            return (b.checked_or(vi), SECOND);
        }
        if a.ok() && b.ok() {
            let d = b.sub(a).bounds();
            if d.hi < 0.0 {
                return if op == BinOp::Max { (a, FIRST) } else { (b, SECOND) };
            }
            if d.lo > 0.0 {
                return if op == BinOp::Max { (b, SECOND) } else { (a, FIRST) };
            }
            let out = if op == BinOp::Max {
                a.blend(b, vi, |ra, rb| I::new(ra.lo.max(rb.lo), ra.hi.max(rb.hi)))
            } else {
                a.blend(b, vi, |ra, rb| I::new(ra.lo.min(rb.lo), ra.hi.min(rb.hi)))
            };
            return (out, BOTH);
        }
        (A::from_interval(vi), BOTH)
    }
}

thread_local! {
    static AFF_SLOTS: std::cell::Cell<Vec<A>> = const { std::cell::Cell::new(Vec::new()) };
}

/// Evaluate a jump-free tape with outward-rounded first-order affine forms.
pub(super) fn eval_interval_affine(tape: &Tape, ctx: &Ctx, b: [I; 3], choices: &mut [u8], s: &mut [I]) -> I {
    debug_assert!(tape.jumps.is_empty());
    let mut a = AFF_SLOTS.with(std::cell::Cell::take);
    a.clear();
    a.resize(tape.nslots, A::ANY);
    let (mut slopes, mut frames) = (Slopes::of(tape, tape.nslots), Frames::default());
    affine_run(tape, ctx, b, s, &mut a, &mut slopes, &mut frames, choices);
    let out_slot = tape.out_slot();
    let out = interval::meet(s[out_slot], a[out_slot].bounds());
    if a.capacity() * std::mem::size_of::<A>() <= 2 << 20 {
        AFF_SLOTS.with(|scratch| scratch.set(a));
    }
    out
}

#[inline(never)]
#[allow(clippy::too_many_arguments)]
fn affine_run(tape: &Tape, ctx: &Ctx, b: [I; 3], s: &mut [I], a: &mut [A], slopes: &mut Option<Slopes>, frames: &mut Frames, choices: &mut [u8]) {
    for (i, ins) in tape.code.iter().enumerate() {
        let o = ins.out as usize;
        let (mut v, mut af) = if fixed(tape, ctx, i) {
            let fv = fixed_value(ins, |k| s[k as usize].lo, ctx);
            (I::point(fv), A::constant(fv))
        } else {
            match ins.op {
                Op::Const(c) => (I::point(c), A::constant(c)),
                Op::Var(Var::X) => (b[0], A::coord(b[0], 0)),
                Op::Var(Var::Y) => (b[1], A::coord(b[1], 1)),
                Op::Var(Var::Z) => (b[2], A::coord(b[2], 2)),
                Op::Var(Var::T) => {
                    let iv = ctx.t_span.map_or(I::point(ctx.t), |(lo, hi)| I::new(lo, hi));
                    (iv, A::from_interval(iv))
                }
                Op::Var(Var::Param(p)) => {
                    let iv = ctx.param(p);
                    (iv, A::from_interval(iv))
                }
                Op::Tag(_) | Op::Read | Op::Real => (s[ins.a as usize], a[ins.a as usize]),
                Op::Un(op) => {
                    let (ia, aa) = (s[ins.a as usize], a[ins.a as usize]);
                    let iv = interval::un(op, ia);
                    match op {
                        UnOp::Neg => (iv, aa.neg()),
                        UnOp::Square => (iv, aa.square(iv)),
                        UnOp::Sqrt => {
                            let af = aa.sqrt(ia, iv);
                            (interval::meet(iv, af.bounds()), af)
                        }
                        UnOp::Sin | UnOp::Cos => {
                            let af = aa.un_trig(op, ia, iv);
                            (interval::meet(iv, af.bounds()), af)
                        }
                        UnOp::Abs => {
                            let af = if ia.lo >= 0.0 {
                                aa
                            } else if ia.hi <= 0.0 {
                                aa.neg()
                            } else {
                                A::from_interval(iv)
                            };
                            (iv, af)
                        }
                        UnOp::Rad => (iv, aa.mul(A::from_interval(interval::RAD), iv)),
                        UnOp::Deg => (iv, aa.mul(A::from_interval(interval::DEG), iv)),
                        _ => (iv, A::from_interval(iv)),
                    }
                }
                Op::Bin(BinOp::Mul) if ins.a == ins.b => {
                    let (ia, aa) = (s[ins.a as usize], a[ins.a as usize]);
                    let iv = interval::un(UnOp::Square, ia);
                    (iv, aa.square(iv))
                }
                Op::Bin(op) => {
                    let (ia, ib) = (s[ins.a as usize], s[ins.b as usize]);
                    let (aa, ab) = (a[ins.a as usize], a[ins.b as usize]);
                    match op {
                        BinOp::Add => {
                            let iv = interval::add_o(ia, ib);
                            let af = aa.add(ab).checked_or(iv);
                            (interval::meet(iv, af.bounds()), af)
                        }
                        BinOp::Sub => {
                            let mut iv = interval::sub_o(ia, ib);
                            let af = aa.sub(ab).checked_or(iv);
                            iv = interval::meet(iv, af.bounds());
                            iv = remainder_within(tape, i, |k| s[k], iv);
                            (iv, af)
                        }
                        BinOp::Mul => {
                            let iv = interval::mul_o(ia, ib);
                            let af = aa.mul(ab, iv);
                            (interval::meet(iv, af.bounds()), af)
                        }
                        BinOp::Div => {
                            let iv = interval::div_o(ia, ib);
                            let af = aa.div(ab, iv);
                            (interval::meet(iv, af.bounds()), af)
                        }
                        BinOp::Min | BinOp::Max => {
                            let apart = tape.apart(i);
                            let order = apart.map_or(0.0, |(c, neg)| {
                                let c = s[c as usize];
                                let d = if neg { I::new(-c.hi, -c.lo) } else { c };
                                if d.lo > 0.0 {
                                    1.0
                                } else if d.hi < 0.0 {
                                    -1.0
                                } else {
                                    0.0
                                }
                            });
                            let (iv, pc) = match (op, order) {
                                (BinOp::Min, 1.0) | (BinOp::Max, -1.0) => (ia, FIRST),
                                (BinOp::Min, -1.0) | (BinOp::Max, 1.0) => (ib, SECOND),
                                _ => interval::bin(op, ia, ib),
                            };
                            let (af, c) = A::minmax(op, aa, ab, iv, pc);
                            choices[i] = c;
                            let iv = match c {
                                FIRST => interval::meet(iv, ia),
                                SECOND => interval::meet(iv, ib),
                                _ => interval::meet(iv, af.bounds()),
                            };
                            (iv, af)
                        }
                        BinOp::Emax => {
                            let (iv, mut c) = interval::bin(BinOp::Emax, ia, ib);
                            let af = if c == FIRST {
                                aa.checked_or(iv)
                            } else if c == SECOND {
                                ab.checked_or(iv)
                            } else if aa.ok() && ab.ok() {
                                let d = ab.sub(aa).bounds();
                                if ib.hi <= 0.0 && d.hi < 0.0 {
                                    c = FIRST;
                                    aa
                                } else if ia.hi <= 0.0 && d.lo > 0.0 {
                                    c = SECOND;
                                    ab
                                } else {
                                    A::from_interval(iv)
                                }
                            } else {
                                A::from_interval(iv)
                            };
                            choices[i] = c;
                            let iv = match c {
                                FIRST => interval::meet(iv, ia),
                                SECOND => interval::meet(iv, ib),
                                _ => interval::meet(iv, af.bounds()),
                            };
                            (iv, af)
                        }
                        BinOp::Atan2 | BinOp::Pow => {
                            let iv = interval::bin(op, ia, ib).0;
                            (iv, A::from_interval(iv))
                        }
                    }
                }
                Op::Select => {
                    let (iv, c) = interval::select(s[ins.a as usize], s[ins.b as usize], s[ins.c as usize]);
                    choices[i] = c;
                    let af = match c {
                        FIRST => a[ins.b as usize].checked_or(iv),
                        SECOND => a[ins.c as usize].checked_or(iv),
                        _ => a[ins.b as usize].hull(a[ins.c as usize], iv),
                    };
                    (interval::meet(iv, af.bounds()), af)
                }
                Op::Lipschitz => {
                    let iv = interval_ins(tape, ctx, i, &tape.code, s, b, None, Some(frames), true);
                    (iv, a[ins.a as usize])
                }
                _ => {
                    let iv = interval_ins(tape, ctx, i, &tape.code, s, b, Some(&mut *choices), Some(frames), true);
                    (iv, A::from_interval(iv))
                }
            }
        };
        if let Some(sl) = slopes {
            v = sl.tighten(tape, ctx, i, &tape.code, b, v, true);
            if matches!(ins.op, Op::Deriv(_)) || (!af.ok() && v.is_finite()) {
                af = A::from_interval(v);
            }
        }
        s[o] = v;
        a[o] = af;
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::eval::{eval_grads, eval_interval, eval_points};
    use crate::graph::Graph;

    #[test]
    fn affine_prunes_dominated_smooth_arcs_exactly() {
        let mut g = Graph::new();
        let (x, y) = (g.var(Var::X), g.var(Var::Y));
        // Envelope of 16 circles with centres slightly offset around the origin,
        // mimicking neighbouring tangent arcs along a glyph outline.
        let mut terms = Vec::new();
        for k in 0..16 {
            let th = k as f64 * std::f64::consts::TAU / 16.0;
            let (cx, cy, r) = (0.35 * th.cos(), 0.35 * th.sin(), 0.65);
            let cx = g.constant(cx);
            let cy = g.constant(cy);
            let r = g.constant(r);
            let dx = g.sub(x, cx);
            let dy = g.sub(y, cy);
            let dx2 = g.un(UnOp::Square, dx);
            let dy2 = g.un(UnOp::Square, dy);
            let sum = g.add(dx2, dy2);
            let dist = g.un(UnOp::Sqrt, sum);
            terms.push(g.sub(dist, r));
        }
        let root = terms.into_iter().reduce(|a, b| g.max(a, b)).expect("terms");
        let tape = Tape::new(&g, root);
        assert!(tape.affine_eligible());

        let ctx = Ctx::new(0.0, Vec::new());
        let b = [I::new(0.95, 1.05), I::new(-0.05, 0.05), I::new(-1.0, 1.0)];
        let mut ch = vec![BOTH; tape.len()];
        let r = eval_interval(&tape, &ctx, b, Some(&mut ch));
        let sub = tape.simplify(&ch);
        assert!(sub.len() < tape.len() / 2, "expected affine pruning: {} vs {}", sub.len(), tape.len());

        let mut pts = Vec::new();
        for ix in 0..5 {
            for iy in 0..5 {
                let px = b[0].lo + (b[0].hi - b[0].lo) * (ix as f64 / 4.0);
                let py = b[1].lo + (b[1].hi - b[1].lo) * (iy as f64 / 4.0);
                pts.push([px, py, 0.0]);
            }
        }
        let (mut va, mut vb) = (Vec::new(), Vec::new());
        eval_points(&tape, &ctx, &pts, &mut va);
        eval_points(&sub, &ctx, &pts, &mut vb);
        let ga = eval_grads(&tape, &ctx, &pts);
        let gb = eval_grads(&sub, &ctx, &pts);
        for k in 0..pts.len() {
            assert!(r.contains(va[k]), "bound {r:?} missed {}", va[k]);
            assert_eq!(va[k].to_bits(), vb[k].to_bits());
            for j in 0..4 {
                assert!((ga[k][j] - gb[k][j]).abs() <= 1e-12);
            }
        }
    }

    /// Pad a jump-free expression so it satisfies `Tape::affine_eligible()` without changing its value.
    fn pad_for_affine(g: &mut Graph, target: crate::graph::NodeId) -> crate::graph::NodeId {
        let z = g.var(Var::Z);
        let c0 = g.constant(-1e300);
        let mut floor = g.add(z, c0);
        for k in 1..13 {
            let c = g.constant(-1e300 * (1.0 + k as f64 * 0.01));
            let term = g.add(z, c);
            floor = g.max(floor, term);
        }
        g.max(target, floor)
    }

    #[test]
    fn affine_overflow_does_not_drop_infinite_branch() {
        use crate::eval::{ParamSpans, eval_point};

        // 1. Codex Sol counterexample: max(0.25 * (x * y), 6e307) over x in [-1e308, 1e308], y in [0, 2].
        // 2. Same expression over x in [-0.8e308, 0.8e308], y in [-0.3, 2.3], where mul's intermediate
        //    g and e are individually finite while bounds() overflows to [-inf, +inf].
        let mut g = Graph::new();
        let (x, y) = (g.var(Var::X), g.var(Var::Y));
        let prod = g.mul(x, y);
        let q = g.constant(0.25);
        let scaled = g.mul(q, prod);
        let c = g.constant(6e307);
        let m = g.max(scaled, c);
        let root = pad_for_affine(&mut g, m);
        let tape = Tape::new(&g, root);
        assert!(tape.affine_eligible());

        let ctx = Ctx::new(0.0, Vec::new());
        for (b, pt) in
            [([I::new(-1e308, 1e308), I::new(0.0, 2.0), I::point(0.0)], [1e308, 2.0, 0.0]), ([I::new(-0.8e308, 0.8e308), I::new(-0.3, 2.3), I::point(0.0)], [0.8e308, 2.3, 0.0])]
        {
            let mut ch = vec![BOTH; tape.len()];
            let bound = eval_interval(&tape, &ctx, b, Some(&mut ch));
            let mut ch_aff = vec![BOTH; tape.len()];
            let mut scratch = vec![I::point(0.0); tape.nslots];
            let bound_aff = eval_interval_affine(&tape, &ctx, b, &mut ch_aff, &mut scratch);
            assert_eq!((bound.lo.to_bits(), bound.hi.to_bits()), (bound_aff.lo.to_bits(), bound_aff.hi.to_bits()));
            assert_eq!(ch, ch_aff);
            let sub = tape.simplify(&ch);
            let full_v = eval_point(&tape, &ctx, pt);
            let sub_v = eval_point(&sub, &ctx, pt);
            assert_eq!(full_v, f64::INFINITY, "expected pointwise +inf at {pt:?}");
            assert!(bound.contains(full_v), "bound {bound:?} missed +inf for box {b:?}");
            assert_eq!(sub_v, full_v, "pruned tape dropped +inf branch for box {b:?}");
        }

        // 3. Add overflow with finite parts: x + p where x in [-1e308, 1e308], p in [-1e308, 1e308].
        let mut g = Graph::new();
        let (x, p) = (g.var(Var::X), g.var(Var::Param(0)));
        let sum = g.add(x, p);
        let q = g.constant(0.25);
        let scaled = g.mul(q, sum);
        let c = g.constant(6e307);
        let m = g.max(scaled, c);
        let root = pad_for_affine(&mut g, m);
        let tape = Tape::new(&g, root);
        assert!(tape.affine_eligible());

        let mut ctx_span = Ctx::new(0.0, vec![1e308]);
        ctx_span.p_spans = ParamSpans::new([(0, (-1e308, 1e308))]);
        let b = [I::new(-1e308, 1e308), I::point(0.0), I::point(0.0)];
        let mut ch = vec![BOTH; tape.len()];
        let bound = eval_interval(&tape, &ctx_span, b, Some(&mut ch));
        let mut ch_aff = vec![BOTH; tape.len()];
        let mut scratch = vec![I::point(0.0); tape.nslots];
        let bound_aff = eval_interval_affine(&tape, &ctx_span, b, &mut ch_aff, &mut scratch);
        assert_eq!((bound.lo.to_bits(), bound.hi.to_bits()), (bound_aff.lo.to_bits(), bound_aff.hi.to_bits()));
        assert_eq!(ch, ch_aff);
        let sub = tape.simplify(&ch);
        let ctx_pt = Ctx::new(0.0, vec![1e308]);
        let pt = [1e308, 0.0, 0.0];
        let full_v = eval_point(&tape, &ctx_pt, pt);
        let sub_v = eval_point(&sub, &ctx_pt, pt);
        assert_eq!(full_v, f64::INFINITY);
        assert!(bound.contains(full_v), "bound {bound:?} missed +inf on add overflow");
        assert_eq!(sub_v, full_v, "pruned tape dropped +inf branch on add overflow");

        // 4. Coord near f64::MAX: max(0.25 * (x + y), 6e307) over [-f64::MAX, f64::MAX].
        let mut g = Graph::new();
        let (x, y) = (g.var(Var::X), g.var(Var::Y));
        let sum = g.add(x, y);
        let q = g.constant(0.25);
        let scaled = g.mul(q, sum);
        let c = g.constant(6e307);
        let m = g.max(scaled, c);
        let root = pad_for_affine(&mut g, m);
        let tape = Tape::new(&g, root);
        assert!(tape.affine_eligible());

        let b = [I::new(-f64::MAX, f64::MAX), I::new(-f64::MAX, f64::MAX), I::point(0.0)];
        let mut ch = vec![BOTH; tape.len()];
        let bound = eval_interval(&tape, &ctx, b, Some(&mut ch));
        let sub = tape.simplify(&ch);
        let pt = [f64::MAX, f64::MAX, 0.0];
        let full_v = eval_point(&tape, &ctx, pt);
        let sub_v = eval_point(&sub, &ctx, pt);
        assert_eq!(full_v, f64::INFINITY);
        assert!(bound.contains(full_v), "bound {bound:?} missed +inf on f64::MAX coord");
        assert_eq!(sub_v, full_v, "pruned tape dropped +inf branch on f64::MAX coord");
    }

    #[test]
    fn affine_randomized_soundness() {
        use crate::eval::ParamSpans;
        use crate::graph::NodeId;

        struct Rng(u64);
        impl Rng {
            fn next(&mut self) -> u64 {
                self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
                let mut z = self.0;
                z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
                z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
                z ^ (z >> 31)
            }
            fn uf(&mut self, lo: f64, hi: f64) -> f64 {
                let t = ((self.next() >> 11) as f64) / ((1u64 << 53) as f64);
                lo + (hi - lo) * t
            }
        }
        let mut rng = Rng(0x9e37_79b9_7f4a_7c15);

        let mut total_tapes = 0usize;
        let mut total_boxes = 0usize;
        let mut pruned_boxes = 0usize;
        let mut overflow_boxes = 0usize;
        let mut ops_seen = [false; 15];

        for case in 0..80usize {
            let huge = case >= 55;
            let mut g = Graph::new();
            let (x, y, z) = (g.var(Var::X), g.var(Var::Y), g.var(Var::Z));
            let t = g.var(Var::T);
            let p0 = g.var(Var::Param(0));
            let mut spatial: Vec<NodeId> = vec![x, y, z];
            let mut pool: Vec<NodeId> = vec![x, y, z, t, p0];
            // Seed with a few constants covering normal, tiny, and near-overflow magnitudes.
            for k in 0..5 {
                let c = if huge && k < 2 {
                    let mag = match rng.next() % 5 {
                        0 => 1e154,
                        1 => 1e307,
                        2 => 6e307,
                        3 => 0.25,
                        _ => 2.5,
                    };
                    if rng.next() & 1 == 0 { mag } else { -mag }
                } else {
                    match rng.next() % 5 {
                        0 => 0.25,
                        1 => -0.5,
                        2 => 1.5,
                        3 => 3.0,
                        _ => rng.uf(-2.5, 2.5),
                    }
                };
                pool.push(g.constant(c));
            }

            let steps = 45 + (rng.next() % 75) as usize;
            let mut root = x;
            for step in 0..steps {
                // Guarantee every required op appears regularly across the suite.
                let kind = if step < 15 { step } else { (rng.next() % 15) as usize };
                let a = spatial[(rng.next() as usize) % spatial.len()];
                let b = pool[(rng.next() as usize) % pool.len()];
                let b_spatial = spatial[(rng.next() as usize) % spatial.len()];
                let node = match kind {
                    0 => {
                        ops_seen[0] = true;
                        g.add(a, b)
                    }
                    1 => {
                        ops_seen[1] = true;
                        g.sub(a, b)
                    }
                    2 => {
                        ops_seen[2] = true;
                        // Non-point * non-point multiplication.
                        g.mul(a, b_spatial)
                    }
                    3 => {
                        ops_seen[3] = true;
                        let d = if rng.next() & 1 == 0 {
                            let c = if rng.next() & 1 == 0 { 2.0 + rng.uf(0.1, 3.0) } else { -2.0 - rng.uf(0.1, 3.0) };
                            g.constant(c)
                        } else {
                            b
                        };
                        g.bin(BinOp::Div, a, d)
                    }
                    4 => {
                        ops_seen[4] = true;
                        g.un(UnOp::Square, a)
                    }
                    5 => {
                        ops_seen[5] = true;
                        let arg = if rng.next() & 1 == 0 {
                            let sq = g.un(UnOp::Square, a);
                            let off = g.constant(0.25);
                            g.add(sq, off)
                        } else {
                            a
                        };
                        g.un(UnOp::Sqrt, arg)
                    }
                    6 => {
                        ops_seen[6] = true;
                        g.un(UnOp::Sin, a)
                    }
                    7 => {
                        ops_seen[7] = true;
                        g.un(UnOp::Cos, a)
                    }
                    8 => {
                        ops_seen[8] = true;
                        // Mix correlated (a vs a + small offset) and arbitrary pairs.
                        let rhs = if rng.next().is_multiple_of(3) {
                            let off = g.constant(if rng.next() & 1 == 0 { 0.15 } else { -0.15 });
                            g.add(a, off)
                        } else {
                            b
                        };
                        g.min(a, rhs)
                    }
                    9 => {
                        ops_seen[9] = true;
                        let rhs = if rng.next().is_multiple_of(3) {
                            let off = g.constant(if rng.next() & 1 == 0 { 0.15 } else { -0.15 });
                            g.add(a, off)
                        } else {
                            b
                        };
                        g.max(a, rhs)
                    }
                    10 => {
                        ops_seen[10] = true;
                        let rhs = if rng.next().is_multiple_of(2) {
                            let neg_c = g.constant(-0.2);
                            g.min(b, neg_c)
                        } else {
                            b
                        };
                        g.bin(BinOp::Emax, a, rhs)
                    }
                    11 => {
                        ops_seen[11] = true;
                        // Spatial condition keeps tape jump-free so Select runs in affine.rs.
                        let cond = spatial[(rng.next() as usize) % spatial.len()];
                        g.select(cond, a, b)
                    }
                    12 => {
                        ops_seen[12] = true;
                        g.un(UnOp::Abs, a)
                    }
                    13 => {
                        ops_seen[13] = true;
                        g.un(UnOp::Rad, a)
                    }
                    _ => {
                        ops_seen[14] = true;
                        g.un(UnOp::Deg, a)
                    }
                };
                pool.push(node);
                spatial.push(node);
                root = if step == 0 {
                    node
                } else {
                    match rng.next() % 4 {
                        0 => g.add(root, node),
                        1 => g.min(root, node),
                        2 => g.max(root, node),
                        _ => g.bin(BinOp::Emax, root, node),
                    }
                };
            }

            let tape = Tape::new(&g, root);
            if !tape.affine_eligible() {
                continue;
            }
            total_tapes += 1;

            for box_idx in 0..4usize {
                let (b, t_span, p_span) = if huge && box_idx < 3 {
                    let scale = match (case + box_idx) % 5 {
                        0 => 1e154,
                        1 => 1e307,
                        2 => 8e307,
                        3 => 1e308,
                        _ => f64::MAX * 0.5,
                    };
                    let b: [I; 3] = std::array::from_fn(|_| {
                        let lo = rng.uf(-1.0, 0.5) * scale;
                        let hi = lo + rng.uf(0.05, 1.0) * scale;
                        let hi = if hi.is_finite() { hi } else { f64::MAX };
                        I::new(lo.min(hi), lo.max(hi))
                    });
                    let p_lo = -0.5 * scale;
                    let p_hi = 0.5 * scale;
                    (b, None, if box_idx == 1 { Some((p_lo, p_hi)) } else { None })
                } else {
                    let w = 0.02 * 2f64.powi((rng.next() % 6) as i32);
                    let b: [I; 3] = std::array::from_fn(|_| {
                        let c = rng.uf(-2.5, 2.5);
                        I::new(c - w, c + w)
                    });
                    let t_span = if box_idx == 1 { Some((-0.1, 0.2)) } else { None };
                    let p_span = if box_idx == 2 { Some((-0.3, 0.4)) } else { None };
                    (b, t_span, p_span)
                };

                let mut ctx = Ctx::new(0.05, vec![0.1]);
                ctx.t_span = t_span;
                if let Some(ps) = p_span {
                    ctx.p_spans = ParamSpans::new([(0, ps)]);
                }

                let mut ch = vec![BOTH; tape.len()];
                let bound = eval_interval(&tape, &ctx, b, Some(&mut ch));
                if tape.affine_eligible() && b.iter().all(|i| i.is_finite()) && b.iter().any(|i| i.lo < i.hi) {
                    let mut ch_aff = vec![BOTH; tape.len()];
                    let mut scratch = vec![I::point(0.0); tape.nslots];
                    let bound_aff = eval_interval_affine(&tape, &ctx, b, &mut ch_aff, &mut scratch);
                    assert_eq!((bound.lo.to_bits(), bound.hi.to_bits()), (bound_aff.lo.to_bits(), bound_aff.hi.to_bits()));
                    assert_eq!(ch, ch_aff);
                }
                let sub = tape.simplify(&ch);
                total_boxes += 1;
                if sub.len() < tape.len() {
                    pruned_boxes += 1;
                }
                if !bound.is_finite() {
                    overflow_boxes += 1;
                }

                // Build dense sample set: all 8 box corners, midpoint, and 27 interior/random points.
                let mut pts = Vec::with_capacity(36);
                for &x0 in &[b[0].lo, b[0].hi] {
                    for &y0 in &[b[1].lo, b[1].hi] {
                        for &z0 in &[b[2].lo, b[2].hi] {
                            pts.push([x0, y0, z0]);
                        }
                    }
                }
                pts.push([b[0].mid(), b[1].mid(), b[2].mid()]);
                for _ in 0..27 {
                    let tx = rng.uf(0.0, 1.0);
                    let ty = rng.uf(0.0, 1.0);
                    let tz = rng.uf(0.0, 1.0);
                    let px = ((1.0 - tx) * b[0].lo + tx * b[0].hi).clamp(b[0].lo, b[0].hi);
                    let py = ((1.0 - ty) * b[1].lo + ty * b[1].hi).clamp(b[1].lo, b[1].hi);
                    let pz = ((1.0 - tz) * b[2].lo + tz * b[2].hi).clamp(b[2].lo, b[2].hi);
                    if px.is_finite() && py.is_finite() && pz.is_finite() {
                        pts.push([px, py, pz]);
                    }
                }

                let t_samples: &[f64] = match t_span {
                    Some((lo, hi)) => &[lo, 0.5 * lo + 0.5 * hi, hi],
                    None => &[ctx.t],
                };
                let p_samples: &[f64] = match p_span {
                    Some((lo, hi)) => &[lo, 0.5 * lo + 0.5 * hi, hi],
                    None => &[ctx.params[0]],
                };

                let (mut va, mut vb) = (Vec::new(), Vec::new());
                for &ts in t_samples {
                    for &ps in p_samples {
                        let pt_ctx = Ctx::new(ts, vec![ps]);
                        eval_points(&tape, &pt_ctx, &pts, &mut va);
                        eval_points(&sub, &pt_ctx, &pts, &mut vb);
                        for k in 0..pts.len() {
                            assert!(bound.contains(va[k]), "case {case} box {box_idx}: bound {bound:?} missed {} at {:?} (t={ts}, p={ps}, b={b:?})", va[k], pts[k]);
                            assert_eq!(
                                va[k].to_bits(),
                                vb[k].to_bits(),
                                "case {case} box {box_idx}: pruned tape mismatch {} vs {} at {:?} (t={ts}, p={ps}, b={b:?})",
                                va[k],
                                vb[k],
                                pts[k]
                            );
                        }
                    }
                }
            }
        }

        assert!(ops_seen.iter().all(|&seen| seen), "missing ops in randomized test: {ops_seen:?}");
        assert!(total_tapes >= 60, "expected >= 60 jump-free affine-range tapes, got {total_tapes}");
        assert!(pruned_boxes > 20, "expected affine pruning on randomized boxes, got {pruned_boxes}/{total_boxes}");
        assert!(overflow_boxes > 10, "expected huge-scale overflows to be exercised, got {overflow_boxes}/{total_boxes}");
    }

    #[test]
    fn affine_eligibility_targets_spatial_minmax_envelopes() {
        // 1. Low spatial min/max count (e.g., constant clamps and `apart`-ordered mins) stays ineligible.
        let mut g = Graph::new();
        let x = g.var(Var::X);
        let mut acc = x;
        for k in 0..20 {
            let c = g.constant(k as f64 * 0.1);
            let shifted = g.add(acc, c);
            // `apart`-ordered min(acc, acc + c) and constant-operand max(shifted, 0) do not count.
            acc = g.min(acc, shifted);
            let zero = g.constant(0.0);
            acc = g.max(acc, zero);
        }
        let low = Tape::new(&g, acc);
        assert!(low.len() >= 32 && low.jumps.is_empty());
        assert_eq!(low.spatial_minmax, 0);
        assert!(!low.affine_eligible());

        // 2. Sparse spatial min/max (high op-to-branch ratio, like a select-tree sweep) stays ineligible.
        let mut g = Graph::new();
        let (x, y) = (g.var(Var::X), g.var(Var::Y));
        let mut acc = x;
        for k in 0..14 {
            let mut branch = y;
            for j in 0..20 {
                let c = g.constant(0.01 * (k * 20 + j + 1) as f64);
                let s = g.add(branch, c);
                branch = g.un(UnOp::Sin, s);
            }
            acc = g.min(acc, branch);
        }
        let sparse = Tape::new(&g, acc);
        assert!((32..=3000).contains(&sparse.len()) && sparse.jumps.is_empty());
        assert!(sparse.spatial_minmax >= 12);
        assert!(!sparse.affine_eligible(), "expected sparse tape (n={}, minmax={}) to skip affine", sparse.len(), sparse.spatial_minmax);

        // 3. Dense multi-branch spatial min/max envelope is eligible.
        let mut g = Graph::new();
        let (x, y) = (g.var(Var::X), g.var(Var::Y));
        let mut acc = x;
        for k in 0..14 {
            let c = g.constant(k as f64 * 0.1);
            let term = g.add(y, c);
            acc = g.min(acc, term);
        }
        let dense = Tape::new(&g, acc);
        assert!(dense.affine_eligible(), "expected dense envelope (n={}, minmax={}) to be eligible", dense.len(), dense.spatial_minmax);

        // 4. Point boxes bypass affine cleanly and match plain evaluation.
        let ctx = Ctx::new(0.0, Vec::new());
        let pt = [I::point(0.25), I::point(-0.5), I::point(0.0)];
        let mut ch = vec![BOTH; dense.len()];
        let with_ch = eval_interval(&dense, &ctx, pt, Some(&mut ch));
        let plain = eval_interval(&dense, &ctx, pt, None);
        assert_eq!(with_ch.lo.to_bits(), plain.lo.to_bits());
        assert_eq!(with_ch.hi.to_bits(), plain.hi.to_bits());
    }

    #[test]
    fn affine_slopes_updates_fixed_constants_for_deriv() {
        // Mirrors `(range (diff (hexagon-2d (+ 4 (* 10 x))) x) -4.01 -3.99 box)`:
        // fixed constants (`0.5`, `4.0`, `10.0`, ...) inside a `tape.slopes` cone must
        // still populate `Slopes` during `affine_run`, otherwise `Op::Deriv` intersects
        // with a derivative computed from zero/stale constants.
        let mut g = Graph::new();
        let (x, y, z) = (g.var(Var::X), g.var(Var::Y), g.var(Var::Z));
        let four = g.constant(4.0);
        let ten = g.constant(10.0);
        let half = g.constant(0.5);
        let ten_x = g.mul(ten, x);
        let size = g.add(four, ten_x);
        let h = g.mul(half, size);
        let ax = g.un(UnOp::Abs, x);
        let ay = g.un(UnOp::Abs, y);
        // Dominant face near (10, 0, 0.5): |x| - 0.5 * (4 + 10*x) = -4*x - 2, slope -4.
        let mut field = g.sub(ax, h);
        for k in 1..=14 {
            let ck = g.constant(50.0 + k as f64 * 2.0);
            let scale = g.constant(0.1 * k as f64);
            let sx = g.mul(scale, x);
            let shifted = g.sub(ay, sx);
            let face = g.sub(shifted, ck);
            let face = g.sub(face, h);
            field = g.max(field, face);
        }
        let df = g.derivative(field, Var::X);
        let lo = g.constant(-4.01);
        let hi = g.constant(-3.99);
        let below = g.sub(df, lo);
        let above = g.sub(hi, df);
        let violation = g.min(below, above);

        let ten_c = g.constant(10.0);
        let half_z = g.constant(0.5);
        let bx = g.sub(x, ten_c);
        let bx = g.un(UnOp::Abs, bx);
        let rxy = g.constant(0.01);
        let bx = g.sub(bx, rxy);
        let by = g.sub(ay, rxy);
        let bz = g.sub(z, half_z);
        let bz = g.un(UnOp::Abs, bz);
        let rz = g.constant(0.1);
        let bz = g.sub(bz, rz);
        let bxy = g.max(bx, by);
        let region = g.max(bxy, bz);
        let claim = g.max(region, violation);

        let ctx = Ctx::new(0.0, Vec::new());
        let b = [I::new(9.99, 10.01), I::new(-0.01, 0.01), I::new(0.4, 0.6)];

        let df_tape = Tape::new(&g, df);
        assert!(df_tape.affine_eligible(), "expected derivative tape to be affine-eligible");
        assert!(!df_tape.slopes.is_empty(), "expected Op::Deriv to activate tape.slopes");
        let mut ch = vec![BOTH; df_tape.len()];
        let df_bound = eval_interval(&df_tape, &ctx, b, Some(&mut ch));
        let mut ch_aff = vec![BOTH; df_tape.len()];
        let mut scratch = vec![I::point(0.0); df_tape.nslots];
        let df_aff = eval_interval_affine(&df_tape, &ctx, b, &mut ch_aff, &mut scratch);
        assert_eq!((df_bound.lo.to_bits(), df_bound.hi.to_bits()), (df_aff.lo.to_bits(), df_aff.hi.to_bits()));
        assert_eq!(ch, ch_aff);
        assert!(df_bound.contains(-4.0), "derivative bound {df_bound:?} missed true slope -4.0");
        assert!(df_bound.lo >= -4.01 && df_bound.hi <= -3.99, "derivative bound {df_bound:?} left [-4.01, -3.99]");

        let claim_tape = Tape::new(&g, claim);
        assert!(claim_tape.affine_eligible(), "expected range claim tape to be affine-eligible");
        assert!(!claim_tape.slopes.is_empty(), "expected claim tape to activate tape.slopes");
        let mut ch = vec![BOTH; claim_tape.len()];
        let claim_bound = eval_interval(&claim_tape, &ctx, b, Some(&mut ch));
        let claim_plain = eval_interval(&claim_tape, &ctx, b, None);
        assert!(claim_bound.lo > 0.0, "range claim must hold (got {claim_bound:?}, plain {claim_plain:?})");
        assert!(claim_plain.lo > 0.0, "plain range claim must hold (got {claim_plain:?})");

        // Also verify `Op::Deriv` keeps `Slopes`' finite tightening when the symbolic
        // derivative itself is `0/0` (`I::ENTIRE`) across the box.
        let mut g = Graph::new();
        let (x, y) = (g.var(Var::X), g.var(Var::Y));
        let x2 = g.un(UnOp::Square, x);
        let y2 = g.un(UnOp::Square, y);
        let r2 = g.add(x2, y2);
        let dist = g.un(UnOp::Sqrt, r2);
        let dx = g.derivative(dist, Var::X);
        let root = pad_for_affine(&mut g, dx);
        let tape = Tape::new(&g, root);
        assert!(tape.affine_eligible());
        assert!(!tape.slopes.is_empty());
        let origin_box = [I::new(-0.1, 0.1), I::new(-0.1, 0.1), I::new(-0.1, 0.1)];
        let mut ch = vec![BOTH; tape.len()];
        let bound = eval_interval(&tape, &ctx, origin_box, Some(&mut ch));
        let plain = eval_interval(&tape, &ctx, origin_box, None);
        assert!(bound.is_finite(), "expected Slopes to keep 0/0 derivative finite, got {bound:?}");
        assert!(bound.lo >= -1.0 - 1e-12 && bound.hi <= 1.0 + 1e-12, "expected [-1, 1] bound, got {bound:?}");
        assert!(plain.is_finite());
    }
}
