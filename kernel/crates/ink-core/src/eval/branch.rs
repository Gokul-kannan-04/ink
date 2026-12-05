use super::{Ctx, eval_interval_clamped, eval_interval_grad_every, fixed};
use crate::graph::{BinOp, UnOp};
use crate::interval::{G, I, add_o, hull, mul_o};
use crate::tape::{Op, Tape};

pub fn eval_interval_derivative_cases(tape: &Tape, ctx: &Ctx, b: [I; 3]) -> Option<I> {
    if tape.slopes.is_empty() {
        return None;
    }
    // A branch on a face can be approached from either side.
    let around = b.map(|v| I::new(v.lo.next_down(), v.hi.next_up()));
    if !b.into_iter().chain(around).all(finite) {
        return None;
    }
    let values = eval_interval_grad_every(tape, ctx, around);
    let compare = Compare { tape, ctx, values: &values };
    let mut clamps = Vec::new();
    for (i, ins) in tape.ssa.iter().enumerate() {
        if let Op::Deriv(k @ 0..=2) = ins.op {
            let a = ins.b as usize;
            let d = compare.slope(a, k as usize, &mut 64);
            if d != values[a].d[k as usize] && finite(d) {
                clamps.push((i, d));
            }
        }
    }
    if clamps.is_empty() {
        return None;
    }
    eval_interval_clamped(tape, ctx, b, &clamps, &mut Vec::new())
}

fn finite(v: I) -> bool {
    v.is_finite() && v.lo <= v.hi
}

fn signed(v: I, neg: bool) -> I {
    if neg { -v } else { v }
}

#[derive(Clone, Copy)]
struct Term {
    node: usize,
    neg: bool,
    offset: I,
}

struct Compare<'a> {
    tape: &'a Tape,
    ctx: &'a Ctx,
    values: &'a [G],
}

impl Compare<'_> {
    fn slope(&self, i: usize, k: usize, budget: &mut usize) -> I {
        let whole = self.values[i].d[k];
        if *budget == 0 || !finite(self.values[i].v) {
            return whole;
        }
        *budget -= 1;
        let ins = self.tape.ssa[i];
        let (a, b) = (ins.a as usize, ins.b as usize);
        match ins.op {
            Op::Tag(_) | Op::Lipschitz | Op::Real => self.slope(a, k, budget),
            Op::Un(UnOp::Neg) => signed(self.slope(a, k, budget), true),
            Op::Bin(op @ (BinOp::Min | BinOp::Max)) => {
                let term = |node, neg| Term { node, neg, offset: I::point(0.0) };
                for (winner, loser) in [(a, b), (b, a)] {
                    let neg = op == BinOp::Max;
                    let gap = self.lower(term(loser, neg), term(winner, !neg), &mut 64);
                    if gap >= 0.0 {
                        let d = self.slope(winner, k, budget);
                        if gap > 0.0 {
                            return d;
                        }
                        // A weak order can still tie: there diff takes da/2 + db/2, each halving rounded.
                        let half = I::point(0.5);
                        let mean = add_o(mul_o(half, d), mul_o(half, self.slope(loser, k, budget)));
                        return hull(d, mean);
                    }
                }
                whole
            }
            _ => whole,
        }
    }

    fn peel(&self, mut t: Term, budget: &mut usize) -> Term {
        let is_const = |i: usize| {
            let v = self.values[i].v;
            finite(v) && v.lo == v.hi && fixed(self.tape, self.ctx, i)
        };
        // Fixed expressions already took their float value: reassociate only
        // operations evaluated in real arithmetic.
        while *budget > 0 && !fixed(self.tape, self.ctx, t.node) {
            let ins = self.tape.ssa[t.node];
            let (a, b) = (ins.a as usize, ins.b as usize);
            let va = self.values[a].v;
            let (next, flip, shift) = match ins.op {
                Op::Tag(_) | Op::Lipschitz | Op::Real => (a, false, I::point(0.0)),
                Op::Un(UnOp::Neg) => (a, true, I::point(0.0)),
                Op::Un(UnOp::Abs) if va.lo > 0.0 => (a, false, I::point(0.0)),
                Op::Un(UnOp::Abs) if va.hi < 0.0 => (a, true, I::point(0.0)),
                Op::Bin(BinOp::Add) if is_const(b) => (a, false, self.values[b].v),
                Op::Bin(BinOp::Add | BinOp::Sub) if is_const(a) => (b, matches!(ins.op, Op::Bin(BinOp::Sub)), va),
                Op::Bin(BinOp::Sub) if is_const(b) => (a, false, -self.values[b].v),
                _ => break,
            };
            if !finite(self.values[next].v) {
                break;
            }
            *budget -= 1;
            t.offset = add_o(t.offset, signed(shift, t.neg));
            t.node = next;
            t.neg ^= flip;
        }
        t
    }

    /// Independent ranges prove strict order only: a zero gap could be a switch at
    /// the box's edge. A weak order must follow from the expressions themselves.
    fn lower(&self, a: Term, b: Term, budget: &mut usize) -> f64 {
        let value = |t: Term| add_o(t.offset, signed(self.values[t.node].v, t.neg));
        let (va, vb) = (value(a), value(b));
        let plain = add_o(va, vb).lo;
        if finite(va) && finite(vb) && plain > 0.0 {
            return plain;
        }
        if *budget == 0 || !finite(va) || !finite(vb) {
            return f64::NEG_INFINITY;
        }
        *budget -= 1;
        let (a, b) = (self.peel(a, budget), self.peel(b, budget));
        if a.node == b.node && a.neg != b.neg {
            return add_o(a.offset, b.offset).lo;
        }
        for (t, other) in [(a, b), (b, a)] {
            if fixed(self.tape, self.ctx, t.node) {
                continue;
            }
            let ins = self.tape.ssa[t.node];
            let larger = match (ins.op, t.neg) {
                (Op::Bin(BinOp::Max | BinOp::Emax), false) | (Op::Bin(BinOp::Min), true) => true,
                (Op::Bin(BinOp::Min), false) | (Op::Bin(BinOp::Max), true) => false,
                _ => continue,
            };
            let l = self.lower(Term { node: ins.a as usize, ..t }, other, budget);
            if larger && l > 0.0 {
                return l;
            }
            let r = self.lower(Term { node: ins.b as usize, ..t }, other, budget);
            return if larger { l.max(r) } else { l.min(r) };
        }
        let (va, vb) = (value(a), value(b));
        let gap = add_o(va, vb).lo;
        if finite(va) && finite(vb) && gap > 0.0 { gap } else { f64::NEG_INFINITY }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::eval::eval_grads;
    use crate::graph::{Graph, Var};

    #[test]
    fn a_dominated_arm_still_contributes_at_a_tie() {
        let mut g = Graph::new();
        let (y, z) = (g.var(Var::Y), g.var(Var::Z));
        let steep = g.constant(-4.0);
        let cap = g.mul(steep, z);
        let block = g.bin(BinOp::Emax, y, cap);
        let p = g.min(y, block);
        let dp = g.derivative(p, Var::Z);
        let tape = Tape::new(&g, dp);
        let ctx = Ctx::new(0.0, vec![]);
        let b = [I::point(0.0); 3];
        let d = eval_interval_derivative_cases(&tape, &ctx, b).expect("the steep arm can only tie");
        assert!(d.contains(-1.0), "{d:?}");
        for bound in [I::point(f64::NAN), I::new(0.0, f64::INFINITY)] {
            assert!(eval_interval_derivative_cases(&tape, &ctx, [b[0], bound, b[2]]).is_none());
        }
    }

    #[test]
    fn a_switch_on_the_box_face_keeps_both_slopes() {
        let mut g = Graph::new();
        let x = g.var(Var::X);
        let nx = g.neg(x);
        let p = g.min(x, nx);
        let dp = g.derivative(p, Var::X);
        let tape = Tape::new(&g, dp);
        let ctx = Ctx::new(0.0, vec![]);
        let b = [I::new(0.0, 1.0), I::point(0.0), I::point(0.0)];
        assert!(eval_interval_derivative_cases(&tape, &ctx, b).is_none());
    }

    #[test]
    fn ordered_derivative_bounds_cover_point_slopes() {
        let mut seed = 0x22a0b5d2615b1a43u64;
        let mut random = || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
            (seed >> 60) as i32 - 8
        };
        let samples: Vec<_> = (-4..=4).flat_map(|x| (-4..=4).flat_map(move |y| (-4..=4).map(move |z| [x, y, z].map(|a| f64::from(a) * 0.25)))).collect();
        let ctx = Ctx::new(0.0, vec![]);
        let mut tightened = 0;
        for k in 0..384 {
            let mut g = Graph::new();
            let (x, y, z) = (g.var(Var::X), g.var(Var::Y), g.var(Var::Z));
            let mut term = |g: &mut Graph, axis| {
                let k = g.constant(f64::from(random()) / 8.0);
                g.mul(k, axis)
            };
            let (ax, ay, az) = (term(&mut g, x), term(&mut g, y), term(&mut g, z));
            let u = g.add(ax, ay);
            let curved = g.un(UnOp::Square, az);
            let u = g.add(u, curved);
            let (two, four, six) = (g.constant(2.0), g.constant(4.0), g.constant(6.0));
            let u = g.add(u, six);
            let face = g.sub(u, six);
            let alias = g.sub(u, four);
            let alias = g.sub(alias, two);
            let shift = g.constant(if k % 2 == 0 { 0.0 } else { f64::from(random()) / 32.0 });
            let alias = g.sub(alias, shift);
            let offset = g.constant(f64::from(random()) / 8.0);
            let cap = g.sub(offset, z);
            let block = g.bin(BinOp::Emax, alias, cap);
            let union = g.min(face, block);
            let intersection = g.max(union, ax);
            let outside = g.neg(alias);
            let cut = g.bin(BinOp::Emax, outside, cap);
            let complement = g.neg(cut);
            let difference = g.max(face, complement);
            for p in [union, intersection, difference] {
                let tape = Tape::new(&g, p);
                let values = eval_interval_grad_every(&tape, &ctx, [I::new(-1.0, 1.0); 3]);
                let compare = Compare { tape: &tape, ctx: &ctx, values: &values };
                let k = tape.len() - 1;
                let d: [I; 3] = std::array::from_fn(|axis| compare.slope(k, axis, &mut 64));
                tightened += usize::from(d != values[k].d);
                for sample in eval_grads(&tape, &ctx, &samples) {
                    assert!((0..3).all(|axis| d[axis].contains(sample[axis + 1])), "{d:?} misses {sample:?}");
                }
            }
        }
        assert!(tightened > 0, "the generated fields should exercise the ordering rule");
    }
}
