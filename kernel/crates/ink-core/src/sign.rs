//! A shape is a regular solid: the interior of the closure of where its field is
//! below 0. A 0 with the shape on every side (faces meeting flush) is inside; one
//! with air beside it is the surface; a region where the field is 0 is air.

use crate::V3;
use crate::eval::{Ctx, eval_points};
use crate::interval::I;
use crate::tape::{Op, Tape};

#[inline]
pub fn inside(f: f64) -> bool {
    f < 0.0
}

impl I {
    #[inline]
    pub fn all_inside(self) -> bool {
        self.hi < 0.0
    }

    #[inline]
    pub fn none_inside(self) -> bool {
        self.lo >= 0.0
    }

    #[inline]
    pub fn may_be_inside(self) -> bool {
        !self.none_inside()
    }

    /// A surface point, the limit of points inside but not inside itself, reads 0.
    #[inline]
    pub fn clear_of_surface(self) -> bool {
        self.lo > 0.0
    }
}

/// Nearer, the field's rounding may give a 0 either sign.
fn least(p: V3) -> f64 {
    1e-9 * p.iter().fold(1.0f64, |m, x| m.max(x.abs()))
}

pub fn at(tape: &Tape, ctx: &Ctx, p: V3, v: f64) -> Option<bool> {
    if v != 0.0 {
        return Some(inside(v));
    }
    let near = 4.0 * least(p);
    let cube: [I; 3] = std::array::from_fn(|k| I::new(p[k] - near, p[k] + near));
    if solid(tape, ctx, cube) {
        Some(true)
    } else if air_in(tape, ctx, cube, AIR_DEPTH) {
        Some(false)
    } else {
        None
    }
}

const AIR_DEPTH: u32 = 2;

fn air_in(tape: &Tape, ctx: &Ctx, b: [I; 3], depth: u32) -> bool {
    if air(tape, ctx, b) {
        return true;
    }
    if depth == 0 || crate::eval::eval_interval(tape, ctx, b, None).all_inside() {
        return false;
    }
    (0..8).any(|o| air_in(tape, ctx, halves(b, o), depth - 1))
}

fn halves(b: [I; 3], o: usize) -> [I; 3] {
    std::array::from_fn(|k| if o >> k & 1 == 0 { I::new(b[k].lo, b[k].mid()) } else { I::new(b[k].mid(), b[k].hi) })
}

pub const SOLID: f64 = -f64::MIN_POSITIVE;

/// A surface is where the field changes sign, so a 0 with one sign around it is
/// none. Samples neither neighbours nor bounds decide are drawn as air and
/// returned.
pub fn drawn(tape: &Tape, ctx: &Ctx, pts: &[V3], vals: &mut [f64], within: Option<([I; 3], &Tape)>) -> Vec<V3> {
    let zeros: Vec<usize> = (0..vals.len()).filter(|&i| vals[i] == 0.0).collect();
    if zeros.is_empty() {
        return Vec::new();
    }
    let at: Vec<V3> = zeros.iter().map(|&i| pts[i]).collect();
    let grads = crate::eval::eval_grads(tape, ctx, &at);
    let mut sides = Vec::with_capacity(2 * zeros.len());
    for (p, g) in at.iter().zip(&grads) {
        let n = (g[1] * g[1] + g[2] * g[2] + g[3] * g[3]).sqrt();
        let d = 4.0 * least(*p) / if n > 0.0 && n.is_finite() { n } else { f64::INFINITY };
        sides.extend([-d, d].map(|t| -> V3 { std::array::from_fn(|k| p[k] + t * g[k + 1]) }));
    }
    let mut sv = Vec::new();
    eval_points(tape, ctx, &sides, &mut sv);
    if let Some((w, whole)) = within {
        let past: Vec<usize> = (0..sides.len()).filter(|&i| (0..3).any(|k| !w[k].contains(sides[i][k]))).collect();
        if !past.is_empty() {
            let mut pv = Vec::new();
            eval_points(whole, ctx, &past.iter().map(|&i| sides[i]).collect::<Vec<_>>(), &mut pv);
            past.iter().zip(pv).for_each(|(&i, v)| sv[i] = v);
        }
    }
    let mut open = Vec::new();
    for (z, (&i, p)) in zeros.iter().zip(&at).enumerate() {
        if inside(sv[2 * z]) != inside(sv[2 * z + 1]) {
            continue;
        }
        let near = 4.0 * least(*p);
        let mut cube: [I; 3] = std::array::from_fn(|k| I::new(p[k] - near, p[k] + near));
        if let Some((w, _)) = within {
            cube = std::array::from_fn(|k| I::new(cube[k].lo.max(w[k].lo), cube[k].hi.min(w[k].hi)));
        }
        if !cube.iter().all(|x| x.lo <= x.hi) {
            open.push(*p);
        } else if solid(tape, ctx, cube) {
            vals[i] = SOLID;
        } else if !air_in(tape, ctx, cube, AIR_DEPTH) {
            open.push(*p);
        }
    }
    open
}

pub fn solid(tape: &Tape, ctx: &Ctx, b: [I; 3]) -> bool {
    let r = crate::eval::eval_interval(tape, ctx, b, None);
    r.all_inside()
        || r.may_be_inside() && (r.hi <= 0.0 || holds_by_cuts_levels(tape, ctx, b, &|r: I| r.hi <= 0.0)) && tape.zeros_thin(&crate::eval::eval_interval_grad_every(tape, ctx, b))
}

pub fn air(tape: &Tape, ctx: &Ctx, b: [I; 3]) -> bool {
    let r = crate::eval::eval_interval(tape, ctx, b, None);
    r.none_inside() || !r.all_inside() && holds_by_cuts_levels(tape, ctx, b, &|r: I| r.none_inside())
}

/// An instruction is the same in the SSA form and the slot code.
pub fn levels(tape: &Tape) -> &[(u32, f64)] {
    tape.levels.get_or_init(|| found_levels(tape, None))
}

pub fn levels_in(tape: &Tape, choices: &[u8]) -> Vec<(u32, f64)> {
    found_levels(tape, Some(choices))
}

fn found_levels(tape: &Tape, choices: Option<&[u8]>) -> Vec<(u32, f64)> {
    use crate::graph::{BinOp, UnOp, Var};
    let ssa = &tape.ssa;
    let live = choices.map(|c| tape.live(c));
    let kept = |i: usize| live.as_ref().is_none_or(|l| l[i]) && choices.is_none_or(|c| tape.picked(c, i) == i);
    let at = |j: u32| choices.map_or(j, |c| tape.picked(c, j as usize) as u32);
    let mut reads = vec![0usize; ssa.len()];
    let constant = |j: u32| match ssa[at(j) as usize].op {
        Op::Const(c) => Some(c),
        _ => None,
    };
    let mut found: Vec<(u32, f64)> = Vec::new();
    for (i, ins) in ssa.iter().enumerate() {
        if !kept(i) {
            continue;
        }
        let (args, n) = Tape::reads(ssa, i);
        for &x in &args[..n] {
            reads[at(x) as usize] += 1;
        }
        match ins.op {
            Op::Bin(BinOp::Sub) => {
                if let Some(c) = constant(ins.b) {
                    found.push((at(ins.a), c));
                    let abs = &ssa[at(ins.a) as usize];
                    if let Op::Un(UnOp::Abs) = abs.op
                        && let inner = &ssa[at(abs.a) as usize]
                        && let (Op::Bin(BinOp::Sub), Some(c1)) = (inner.op, constant(inner.b))
                    {
                        for v in [c1 - c, c1 + c] {
                            // Exact: the face is that float.
                            if (v - c1).abs() == c.abs() {
                                found.push((at(inner.a), v));
                            }
                        }
                    }
                } else if let Some(c) = constant(ins.a) {
                    found.push((at(ins.b), c));
                }
            }
            Op::Bin(BinOp::Add) => {
                for (v, k) in [(ins.a, ins.b), (ins.b, ins.a)] {
                    if let Some(c) = constant(k) {
                        found.push((at(v), -c));
                    }
                }
            }
            _ => {}
        }
    }
    let shared = |i: usize| match ssa[i].op {
        Op::Var(Var::X | Var::Y | Var::Z) => true,
        Op::Const(_) | Op::Var(_) => false,
        _ => reads[i] >= 2,
    };
    found.extend((0..ssa.len()).filter(|&i| kept(i) && shared(i)).map(|i| (i as u32, 0.0)));
    let mut out: Vec<(u32, f64)> = Vec::new();
    for (i, c) in found {
        if shared(i as usize) && c.is_finite() && !out.contains(&(i, c)) {
            out.push((i, c));
        }
    }
    out
}

pub fn axis(tape: &Tape, i: usize) -> Option<usize> {
    match tape.ssa[i].op {
        Op::Var(v) => v.axis(),
        _ => None,
    }
}

pub const SPLITS: usize = 3;

/// Where pieces meet on a face the field is exactly 0 across it, and the box's
/// bounds alone can never show which side of 0 it keeps; split by the face, each
/// part is within one piece or the other.
pub fn holds_by_cuts(tape: &Tape, ctx: &Ctx, b: [I; 3], test: &dyn Fn(I) -> bool) -> bool {
    let r = crate::eval::eval_interval(tape, ctx, b, None);
    test(r) || holds_by_cuts_levels(tape, ctx, b, test)
}

fn holds_by_cuts_levels(tape: &Tape, ctx: &Ctx, b: [I; 3], test: &dyn Fn(I) -> bool) -> bool {
    #[allow(clippy::too_many_arguments)]
    fn split_cuts(tape: &Tape, ctx: &Ctx, b: [I; 3], ls: &[(u32, f64)], clamps: &mut Vec<(usize, I)>, depth: usize, test: &dyn Fn(I) -> bool, vals: &mut Vec<I>) -> bool {
        if depth == SPLITS {
            return false;
        }
        let Some(&(i, c)) = ls.iter().find(|&&(i, c)| vals[i as usize].lo < c && c < vals[i as usize].hi) else { return false };
        let i = i as usize;
        match axis(tape, i) {
            Some(k) => {
                let (mut lo, mut hi) = (b, b);
                lo[k] = I::new(b[k].lo, c);
                hi[k] = I::new(c, b[k].hi);
                all(tape, ctx, lo, ls, clamps, depth + 1, test, vals) && all(tape, ctx, hi, ls, clamps, depth + 1, test, vals)
            }
            None => {
                let v = vals[i];
                for part in [I { lo: v.lo, hi: c }, I { lo: c, hi: v.hi }] {
                    clamps.push((i, part));
                    let ok = all(tape, ctx, b, ls, clamps, depth + 1, test, vals);
                    clamps.pop();
                    if !ok {
                        return false;
                    }
                }
                true
            }
        }
    }
    #[allow(clippy::too_many_arguments)]
    fn all(tape: &Tape, ctx: &Ctx, b: [I; 3], ls: &[(u32, f64)], clamps: &mut Vec<(usize, I)>, depth: usize, test: &dyn Fn(I) -> bool, vals: &mut Vec<I>) -> bool {
        let Some(r) = crate::eval::eval_interval_clamped(tape, ctx, b, clamps, vals) else { return true };
        test(r) || split_cuts(tape, ctx, b, ls, clamps, depth, test, vals)
    }
    let ls = levels(tape);
    if ls.is_empty() {
        return false;
    }
    let mut vals = Vec::with_capacity(tape.code.len());
    let Some(r) = crate::eval::eval_interval_clamped(tape, ctx, b, &[], &mut vals) else { return true };
    test(r) || split_cuts(tape, ctx, b, ls, &mut Vec::new(), 0, test, &mut vals)
}

pub fn crossing(tape: &Tape, ctx: &Ctx, p: V3, n: V3, d: f64, tol: f64) -> Option<V3> {
    let at = |t: f64| -> V3 { std::array::from_fn(|k| p[k] + t * n[k]) };
    let side = |t: f64| {
        let q = at(t);
        let mut v = Vec::new();
        eval_points(tape, ctx, &[q], &mut v);
        drawn(tape, ctx, &[q], &mut v, None).is_empty().then(|| inside(v[0]))
    };
    let least = least(p);
    let mut s = d;
    loop {
        let (mut a, mut b) = (-s, s);
        if let (Some(ia), Some(ib)) = (side(a), side(b))
            && ia != ib
        {
            let mut shown = true;
            while b - a > tol {
                let m = 0.5 * (a + b);
                if m == a || m == b {
                    break;
                }
                match side(m) {
                    Some(i) if i == ia => a = m,
                    Some(_) => b = m,
                    None => {
                        shown = false;
                        break;
                    }
                }
            }
            if shown && a <= tol && b >= -tol {
                return Some(at(0.5 * (a + b)));
            }
        }
        if s <= least {
            return None;
        }
        s = (0.25 * s).max(least);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::graph::{Graph, UnOp, Var};

    #[test]
    fn a_0_inside_the_material_is_drawn_as_material_and_one_beside_air_as_air() {
        let mut g = Graph::new();
        let x = g.var(Var::X);
        let ax = g.un(UnOp::Abs, x);
        let nax = g.neg(ax);
        let w = g.constant(0.75);
        let cut = g.sub(w, ax);
        let zero = g.constant(0.0);
        let slit = g.min(zero, cut);
        let ctx = Ctx::new(0.0, vec![]);
        for (f, drawn_as) in [(nax, SOLID), (slit, 0.0)] {
            let t = Tape::new(&g, f);
            let mut v = [0.0];
            assert!(drawn(&t, &ctx, &[[0.0; 3]], &mut v, None).is_empty());
            assert_eq!(v[0], drawn_as);
        }
    }

    #[test]
    fn faces_meeting_flush_are_cut_where_they_meet_off_the_axes() {
        let mut g = Graph::new();
        let (x, y) = (g.var(Var::X), g.var(Var::Y));
        let s = g.add(x, y);
        let k = g.constant(std::f64::consts::FRAC_1_SQRT_2);
        let u = g.mul(s, k);
        let (one, two) = (g.constant(1.0), g.constant(2.0));
        let slab = g.sub(u, one);
        let hole = g.sub(one, u);
        let mouth = g.max(slab, hole);
        let (below, above) = (g.sub(u, one), g.sub(u, two));
        let above = g.max(above, hole);
        let joined = g.min(below, above);
        let ctx = Ctx::new(0.0, vec![]);
        let at = std::f64::consts::FRAC_1_SQRT_2;
        let b = [I::new(at - 0.1, at + 0.1), I::new(at - 0.1, at + 0.1), I::new(-1.0, 1.0)];
        let (m, j) = (Tape::new(&g, mouth), Tape::new(&g, joined));
        assert!(!crate::eval::eval_interval(&m, &ctx, b, None).none_inside(), "the box alone leaves it open");
        assert!(air(&m, &ctx, b));
        assert!(!crate::eval::eval_interval(&j, &ctx, b, None).all_inside());
        assert!(solid(&j, &ctx, b));
    }

    #[test]
    fn a_zero_beside_a_surface_is_no_crossing() {
        let mut g = Graph::new();
        let x = g.var(Var::X);
        let ax = g.un(UnOp::Abs, x);
        let half = g.constant(0.5);
        let wall = g.add(x, half);
        let f = g.min(ax, wall);
        let t = Tape::new(&g, f);
        let ctx = Ctx::new(0.0, vec![]);
        assert_eq!(crossing(&t, &ctx, [0.0; 3], [1.0, 0.0, 0.0], 1.0, 1e-8), None);
        let c = crossing(&t, &ctx, [-0.5, 0.0, 0.0], [1.0, 0.0, 0.0], 1.0, 1e-8).expect("the surface");
        assert!((c[0] + 0.5).abs() <= 1e-8, "{c:?}");
    }
}
