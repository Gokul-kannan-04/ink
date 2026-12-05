use super::context::{Ctx, Inputs, eval_fixed, fixed, input_at, span_mid};
use super::fork::same_branches;
use super::point::eval_point;
use super::range::eval_interval;
use super::scope::{eval_interval_rates, eval_interval_scope};
use super::seam::int;
use crate::graph::{BinOp, UnOp, Var};
use crate::interval::{self, I};
use crate::tape::{Op, Tape};
use num_rational::BigRational as Q;
use std::collections::HashMap;

/// Strictly monotone in one input and exactly 0 (bounded [0, 0]) at `at`: two
/// conditions with one Moment switch together, however they are written.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Moment {
    pub var: Var,
    pub at: f64,
    pub rising: bool,
}

pub fn moment(tape: &Tape, ctx: &Ctx, c: usize, b: [I; 3]) -> Option<Moment> {
    let sides = (0..3).filter(|&k| b[k].lo != b[k].hi).fold(0, |m, k| m | 1 << k);
    if fixed(tape, ctx, c) || tape.axes_read(c) & sides != 0 {
        return None;
    }
    let cone = tape.cone(c);
    let mut var = None;
    for ins in &cone.ssa {
        let Op::Var(v) = ins.op else { continue };
        if let Some(k) = v.axis() {
            if b[k].lo != b[k].hi {
                return None;
            }
            continue;
        }
        let input = match v {
            Var::T => ctx.t_span.is_some_and(|(a, b)| a < b),
            Var::Param(k) => ctx.p_spans.get(k).is_some_and(|(a, b)| a < b && !ctx.p_spans.is_derived(k)),
            _ => unreachable!(),
        };
        if input && var.replace(v).is_some_and(|w| w != v) {
            return None;
        }
    }
    let var = var?;
    let (span, inputs) = match var {
        Var::T => (ctx.t_span?, Inputs { t: true, params: Vec::new() }),
        Var::Param(k) => (ctx.p_spans.get(k)?, Inputs { t: false, params: vec![k] }),
        _ => return None,
    };
    let rate = eval_interval_rates(&cone, ctx, b, &inputs).1[0];
    // A slope with one sign either side of a pole does not make it monotone across.
    if !rate.is_finite() {
        return None;
    }
    let rising = if rate.lo > 0.0 {
        true
    } else if rate.hi < 0.0 {
        false
    } else {
        return None;
    };
    let p = [b[0].lo, b[1].lo, b[2].lo];
    let f = |u: f64| eval_point(&cone, &input_at(ctx, var, u), p);
    let (mut lo, mut hi) = span;
    for _ in 0..2100 {
        let m = span_mid((lo, hi));
        if !(lo < m && m < hi) {
            break;
        }
        let v = f(m);
        if v.is_nan() {
            return None;
        }
        if v == 0.0 {
            (lo, hi) = (m, m);
            break;
        }
        if (v < 0.0) == rising {
            lo = m;
        } else {
            hi = m;
        }
    }
    let exact = |u: f64| {
        let v = eval_interval(&cone, &input_at(ctx, var, u), b, None);
        v.lo == 0.0 && v.hi == 0.0
    };
    let near = [lo.next_down(), lo, hi, hi.next_up()];
    let at = near.into_iter().find(|&u| span.0 <= u && u <= span.1 && exact(u))?;
    Some(Moment { var, at, rising })
}

/// Exact rational affine form; fixed subexpressions take their float value.
/// Nonzero rational multiples switch together: 3t - 1 and 2 - 6t at 1/3, no float.
#[derive(Clone, PartialEq)]
struct Affine {
    terms: Vec<(u64, Q)>,
    c: Q,
}

impl Affine {
    fn constant(c: Q) -> Affine {
        Affine { terms: Vec::new(), c }
    }
    fn scale(mut self, k: &Q) -> Affine {
        if *k == int(0) {
            return Affine::constant(k.clone());
        }
        self.terms.iter_mut().for_each(|t| t.1 *= k);
        self.c *= k;
        self
    }
    fn add(self, o: Affine) -> Affine {
        let mut terms: Vec<(u64, Q)> = Vec::with_capacity(self.terms.len() + o.terms.len());
        let (mut x, mut y) = (self.terms.into_iter().peekable(), o.terms.into_iter().peekable());
        loop {
            let take_x = match (x.peek(), y.peek()) {
                (None, None) => break,
                (Some(_), None) => true,
                (None, Some(_)) => false,
                (Some(a), Some(b)) if a.0 == b.0 => {
                    let (k, q) = (a.0, x.next().unwrap().1 + y.next().unwrap().1);
                    if q != int(0) {
                        terms.push((k, q));
                    }
                    continue;
                }
                (Some(a), Some(b)) => a.0 < b.0,
            };
            terms.extend(if take_x { x.next() } else { y.next() });
        }
        Affine { terms, c: self.c + o.c }
    }
    fn small(&self) -> bool {
        self.terms.iter().map(|t| &t.1).chain([&self.c]).all(|q| q.numer().bits().max(q.denom().bits()) <= 1024)
    }
    fn normal(self) -> Option<(Affine, bool)> {
        let lead = self.terms.first()?.1.clone();
        Some((self.scale(&lead.recip()), lead < int(0)))
    }
}

fn affine(tape: &Tape, ctx: &Ctx, c: usize) -> Option<Affine> {
    fn read(tape: &Tape, ctx: &Ctx, i: usize, memo: &mut HashMap<usize, f64>, budget: &mut usize) -> Option<Affine> {
        if fixed(tape, ctx, i) {
            return Some(Affine::constant(Q::from_float(eval_fixed(tape, ctx, i, memo, Some(budget))?)?));
        }
        *budget = budget.checked_sub(1)?;
        let ins = tape.ssa[i];
        let (a, b) = (ins.a as usize, ins.b as usize);
        let f = match ins.op {
            Op::Var(v) => {
                let k = match v {
                    Var::X => 0,
                    Var::Y => 1,
                    Var::Z => 2,
                    Var::T => 3,
                    Var::Param(p) => 4 + u64::from(p),
                };
                Affine { terms: vec![(k, int(1))], c: int(0) }
            }
            Op::Tag(_) | Op::Real => read(tape, ctx, a, memo, budget)?,
            Op::Un(UnOp::Neg) => read(tape, ctx, a, memo, budget)?.scale(&-int(1)),
            Op::Bin(BinOp::Add) => read(tape, ctx, a, memo, budget)?.add(read(tape, ctx, b, memo, budget)?),
            Op::Bin(BinOp::Sub) => read(tape, ctx, a, memo, budget)?.add(read(tape, ctx, b, memo, budget)?.scale(&-int(1))),
            Op::Bin(BinOp::Mul) => {
                let (x, y) = (read(tape, ctx, a, memo, budget)?, read(tape, ctx, b, memo, budget)?);
                match (x.terms.is_empty(), y.terms.is_empty()) {
                    (true, _) => y.scale(&x.c),
                    (_, true) => x.scale(&y.c),
                    _ => return None,
                }
            }
            // x / 0 is 0: only a quotient by a nonzero constant is x / k.
            Op::Bin(BinOp::Div) => {
                let (x, y) = (read(tape, ctx, a, memo, budget)?, read(tape, ctx, b, memo, budget)?);
                if !y.terms.is_empty() || y.c == int(0) {
                    return None;
                }
                x.scale(&y.c.recip())
            }
            _ => return None,
        };
        f.small().then_some(f)
    }
    read(tape, ctx, c, &mut HashMap::new(), &mut 256)
}

#[derive(Clone, PartialEq)]
enum Switch {
    At(Var, u64),
    Form(Affine),
}

const MAX_CASE_CONDITIONS: usize = 3;

/// Sound: at any point the tape is the case its conditions' signs pick, so a
/// switch read several times never pairs a branch of one read with another's.
pub fn eval_interval_cases(tape: &Tape, ctx: &Ctx, b: [I; 3]) -> I {
    use crate::tape::{BOTH, FIRST, SECOND};
    let mut ch = vec![BOTH; tape.code.len()];
    let v = eval_interval_scope(tape, ctx, b, Some(&mut ch));
    // x - y is -(y - x) in floats too.
    let ssa = &tape.ssa;
    let condition = |mut c: usize| {
        let mut neg = false;
        loop {
            match ssa[c].op {
                Op::Tag(_) => c = ssa[c].a as usize,
                Op::Un(UnOp::Neg) => (c, neg) = (ssa[c].a as usize, !neg),
                _ => break,
            }
        }
        let (x, y) = (ssa[c].a as usize, ssa[c].b as usize);
        match ssa[c].op {
            Op::Bin(BinOp::Sub) => ((x.min(y), x.max(y)), neg ^ (x > y)),
            _ => ((c, usize::MAX), neg),
        }
    };
    let mut read = vec![false; ssa.len()];
    read[ssa.len() - 1] = true;
    for i in (0..ssa.len()).rev() {
        if read[i] {
            let (args, k) = if let Op::Deriv(_) = ssa[i].op { ([ssa[i].a, 0, 0], 1) } else { ssa[i].args() };
            args[..k].iter().for_each(|&a| read[a as usize] = true);
        }
    }
    let mut groups: Vec<((usize, usize), Vec<(usize, bool)>)> = Vec::new();
    for (i, ins) in ssa.iter().enumerate() {
        if !read[i] || !matches!(ins.op, Op::Select) || ch[i] != BOTH || fixed(tape, ctx, i) || same_branches(tape, i) {
            continue;
        }
        let (c, neg) = condition(ins.a as usize);
        match groups.iter_mut().find(|g| g.0 == c) {
            Some(g) => g.1.push((i, neg)),
            None => groups.push((c, vec![(i, neg)])),
        }
    }
    if groups.len() > 1 {
        let mut up: Vec<(usize, bool)> = (0..groups.len()).map(|g| (g, false)).collect();
        let root = |up: &[(usize, bool)], mut g: usize| {
            let mut neg = false;
            while up[g].0 != g {
                (g, neg) = (up[g].0, neg ^ up[g].1);
            }
            (g, neg)
        };
        let mut seen: Vec<(Switch, usize, bool)> = Vec::new();
        for (g, (_, sel)) in groups.iter().enumerate() {
            let (c, neg) = (ssa[sel[0].0].a as usize, sel[0].1);
            let at = moment(tape, ctx, c, b).map(|m| (Switch::At(m.var, m.at.to_bits()), neg == m.rising));
            let form = affine(tape, ctx, c).and_then(Affine::normal).map(|(f, flip)| (Switch::Form(f), neg ^ flip));
            for (key, p) in at.into_iter().chain(form) {
                match seen.iter().find(|s| s.0 == key) {
                    Some(&(_, h, q)) => {
                        let ((rg, ng), (rh, nh)) = (root(&up, g), root(&up, h));
                        if rg != rh {
                            up[rg] = (rh, ng ^ nh ^ p ^ q);
                        }
                    }
                    None => seen.push((key, g, p)),
                }
            }
        }
        let mut joined: Vec<((usize, usize), Vec<(usize, bool)>)> = Vec::new();
        let mut at = vec![usize::MAX; groups.len()];
        for (g, (c, sel)) in groups.into_iter().enumerate() {
            let (r, flip) = root(&up, g);
            let sel = sel.into_iter().map(|(i, neg)| (i, neg ^ flip));
            if at[r] == usize::MAX {
                at[r] = joined.len();
                joined.push((c, Vec::new()));
            }
            joined[at[r]].1.extend(sel);
        }
        groups = joined;
    }
    type Case = (Vec<(usize, u8)>, Vec<(usize, f64)>);
    let mut cases: Vec<Vec<Case>> = groups
        .iter()
        .map(|(_, sel)| {
            let mut cs: Vec<Case> = Vec::new();
            for sign in [-1.0, 0.0, 1.0] {
                let c: Vec<(usize, u8)> = sel.iter().map(|&(i, neg)| (i, if (if neg { -sign } else { sign }) < 0.0 { FIRST } else { SECOND })).collect();
                if !cs.iter().any(|x| x.0 == c) {
                    cs.push((c, Vec::new()));
                }
            }
            cs
        })
        .collect();
    let mut floors: Vec<(usize, [f64; 2], Vec<usize>)> = Vec::new();
    for (i, ins) in ssa.iter().enumerate() {
        if !read[i] || !matches!(ins.op, Op::Un(UnOp::Floor)) || fixed(tape, ctx, i) {
            continue;
        }
        if let Some(f) = floors.iter_mut().find(|f| f.0 == ins.a as usize) {
            f.2.push(i);
            continue;
        }
        let a = eval_interval_scope(&tape.cone(ins.a as usize), ctx, b, None);
        let (lo, hi) = (a.lo.floor(), a.hi.floor());
        if hi - lo == 1.0 {
            floors.push((ins.a as usize, [lo, hi], vec![i]));
        }
    }
    for (_, ends, is) in &floors {
        cases.push(ends.map(|k| (Vec::new(), is.iter().map(|&i| (i, k)).collect())).to_vec());
    }
    if cases.is_empty() || cases.len() > MAX_CASE_CONDITIONS {
        return v;
    }
    let mut hull: Option<I> = None;
    let mut pick = vec![0usize; cases.len()];
    loop {
        let (mut forced, mut values) = (vec![BOTH; ssa.len()], Vec::new());
        for (g, &k) in pick.iter().enumerate() {
            for &(i, side) in &cases[g][k].0 {
                forced[i] = side;
            }
            values.extend_from_slice(&cases[g][k].1);
        }
        let w = eval_interval_scope(&tape.with_consts(&values).simplify(&forced), ctx, b, None);
        hull = Some(hull.map_or(w, |h| interval::hull(h, w)));
        let Some(g) = (0..pick.len()).find(|&g| pick[g] + 1 < cases[g].len()) else { break };
        pick[g] += 1;
        pick[..g].iter_mut().for_each(|k| *k = 0);
    }
    hull.map_or(v, |h| interval::meet(v, h))
}
