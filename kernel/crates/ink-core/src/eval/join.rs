use super::context::{Ctx, eval_fixed, fixed};
use super::seam::{int, quarter_turn};
use crate::graph::{BinOp, UnOp, Var};
use crate::tape::{Op, Tape};
use num_rational::BigRational as Q;
use std::collections::HashMap;

const BUDGET: usize = 256;

fn small(q: &Q) -> bool {
    q.numer().bits().max(q.denom().bits()) <= 4096
}

fn fixed_q(tape: &Tape, ctx: &Ctx, i: usize, memo: &mut HashMap<usize, f64>) -> Option<Q> {
    eval_fixed(tape, ctx, i, memo, None).and_then(Q::from_float)
}

#[derive(Clone, PartialEq, Eq)]
struct Line(Q, Q);

struct At<'a> {
    tape: &'a Tape,
    ctx: &'a Ctx,
    time: Line,
    fixed: HashMap<usize, f64>,
    budget: usize,
}

impl At<'_> {
    fn read(&mut self, i: u32) -> Option<Line> {
        let line = self.expression(i)?;
        // Bounds the cost of repeated squaring.
        (small(&line.0) && small(&line.1)).then_some(line)
    }

    fn expression(&mut self, i: u32) -> Option<Line> {
        self.budget = self.budget.checked_sub(1)?;
        let ins = self.tape.ssa[i as usize];
        let constant = |q| Some(Line(int(0), q));
        match ins.op {
            Op::Var(Var::T) => Some(self.time.clone()),
            Op::Tag(_) | Op::Real => self.read(ins.a),
            _ if fixed(self.tape, self.ctx, i as usize) => constant(fixed_q(self.tape, self.ctx, i as usize, &mut self.fixed)?),
            Op::Un(UnOp::Neg) => {
                let Line(m, b) = self.read(ins.a)?;
                Some(Line(-m, -b))
            }
            Op::Un(UnOp::Square) => {
                let Line(m, b) = self.read(ins.a)?;
                if m != int(0) {
                    return None;
                }
                constant(&b * &b)
            }
            Op::Bin(op) => {
                let (Line(m, a), Line(n, b)) = (self.read(ins.a)?, self.read(ins.b)?);
                match op {
                    BinOp::Add => Some(Line(m + n, a + b)),
                    BinOp::Sub => Some(Line(m - n, a - b)),
                    BinOp::Mul if m == int(0) || n == int(0) => Some(Line(m * &b + n * &a, a * b)),
                    BinOp::Div if n == int(0) && b != int(0) => Some(Line(m / &b, a / b)),
                    _ => None,
                }
            }
            Op::Select => {
                let Line(m, b) = self.read(ins.a)?;
                if m != int(0) {
                    return None;
                }
                if b == int(0) {
                    // At a coincident switch a point value need not be either limit: both
                    // continuations must agree.
                    let left = self.read(ins.b)?;
                    return (left == self.read(ins.c)?).then_some(left);
                }
                self.read(if b < int(0) { ins.b } else { ins.c })
            }
            _ => None,
        }
    }
}

pub(super) fn equal(tape: &Tape, ctx: &Ctx, i: usize) -> Option<()> {
    let select = tape.ssa[i];
    if ctx.t_span.is_none() || tape.fixed[select.a as usize] {
        return None;
    }
    let mut at = At { tape, ctx, time: Line(int(1), int(0)), fixed: HashMap::new(), budget: BUDGET };
    let Line(m, c) = at.read(select.a)?;
    if m == int(0) {
        return None;
    }
    at.time = Line(int(0), -c / m);
    let (Line(_, left), Line(_, right)) = (at.read(select.b)?, at.read(select.c)?);
    (left == right).then_some(())
}

/// Degree conversion keeps pi exact; sine and cosine at quarter turns give
/// rationals back.
#[derive(Clone, PartialEq, Eq)]
struct Exact {
    q: Q,
    pi: i16,
}

impl Exact {
    fn new(q: Q, pi: i16) -> Self {
        let pi = if q == int(0) { 0 } else { pi };
        Self { q, pi }
    }

    fn integer(n: i128) -> Self {
        Self::new(int(n), 0)
    }

    fn bin(&self, op: BinOp, b: &Self) -> Option<Self> {
        let (p, q) = (&self.q, &b.q);
        Some(match op {
            BinOp::Add | BinOp::Sub if *q == int(0) => self.clone(),
            BinOp::Add if *p == int(0) => b.clone(),
            BinOp::Sub if *p == int(0) => Self::new(-q, b.pi),
            BinOp::Add if self.pi == b.pi => Self::new(p + q, self.pi),
            BinOp::Sub if self.pi == b.pi => Self::new(p - q, self.pi),
            BinOp::Mul => Self::new(p * q, self.pi.checked_add(b.pi)?),
            BinOp::Div if *q != int(0) => Self::new(p / q, self.pi.checked_sub(b.pi)?),
            _ => return None,
        })
    }

    fn un(&self, op: UnOp) -> Option<Self> {
        let a = &self.q;
        Some(match op {
            UnOp::Neg => Self::new(-a, self.pi),
            UnOp::Abs => Self::new(if *a < int(0) { -a } else { a.clone() }, self.pi),
            UnOp::Square => self.bin(BinOp::Mul, self)?,
            UnOp::Rad => Self::new(a / int(180), self.pi.checked_add(1)?),
            UnOp::Deg => Self::new(a * int(180), self.pi.checked_sub(1)?),
            UnOp::Sin | UnOp::Cos if *a == int(0) || self.pi == 1 => Self::integer(quarter_turn(a, op == UnOp::Cos)?.into()),
            _ => return None,
        })
    }
}

#[derive(Clone)]
struct Limits {
    ends: [Option<Exact>; 2],
    affine: bool,
}

impl Limits {
    fn constant(x: Exact) -> Self {
        Self { ends: [Some(x.clone()), Some(x)], affine: true }
    }

    fn constant_value(&self) -> Option<&Exact> {
        let a = self.ends[0].as_ref()?;
        (self.affine && self.ends[1].as_ref() == Some(a)).then_some(a)
    }

    fn affine_ends(&self) -> Result<[&Exact; 2], Unproved> {
        match &self.ends {
            [Some(a), Some(b)] if self.affine => Ok([a, b]),
            _ => Err(Unsupported),
        }
    }

    fn bin_ends(&self, op: BinOp, b: &Self) -> [Option<Exact>; 2] {
        std::array::from_fn(|k| {
            let (a, b) = (self.ends[k].as_ref(), b.ends[k].as_ref());
            // Even an unknown limit here is finite: the open piece is built only from
            // finite, continuous operations.
            if op == BinOp::Mul && a.into_iter().chain(b).any(|x| x.q == int(0)) {
                return Some(Exact::integer(0));
            }
            a?.bin(op, b?)
        })
    }
}

enum Unproved {
    Split(Q),
    Unsupported,
}

use Unproved::{Split, Unsupported};

/// The open run takes the branch inside the interval even where an end takes
/// another.
struct Piece<'a> {
    tape: &'a Tape,
    ctx: &'a Ctx,
    time: &'a [Q; 2],
    seen: Vec<Option<Limits>>,
    fixed: &'a mut HashMap<usize, f64>,
    budget: &'a mut usize,
    /// Only at a switch can the point value differ from the open limit.
    checks: [bool; 2],
}

impl<'a> Piece<'a> {
    fn new(tape: &'a Tape, ctx: &'a Ctx, time: &'a [Q; 2], fixed: &'a mut HashMap<usize, f64>, budget: &'a mut usize) -> Self {
        Self { tape, ctx, time, seen: vec![None; tape.ssa.len()], fixed, budget, checks: [false; 2] }
    }

    fn read(&mut self, i: u32) -> Result<Limits, Unproved> {
        let i = i as usize;
        if let Some(v) = &self.seen[i] {
            return Ok(v.clone());
        }
        *self.budget = self.budget.checked_sub(1).ok_or(Unsupported)?;
        let mut v = self.expression(i)?;
        // An end too large to compare is dropped, not the piece: a switch or check
        // there then fails as unproved.
        for end in &mut v.ends {
            if end.as_ref().is_some_and(|x| !small(&x.q)) {
                *end = None;
                v.affine = false;
            }
        }
        self.seen[i] = Some(v.clone());
        Ok(v)
    }

    fn negative(&mut self, v: &Limits) -> Result<bool, Unproved> {
        let [left, right] = v.affine_ends()?;
        let (a, b) = (&left.q, &right.q);
        let z = int(0);
        if (a < &z && b > &z) || (a > &z && b < &z) {
            if left.pi != right.pi {
                return Err(Unsupported);
            }
            return Err(Split(&self.time[0] + (&self.time[1] - &self.time[0]) * a / (a - b)));
        }
        self.checks[0] |= a == &z && b != &z;
        self.checks[1] |= b == &z && a != &z;
        Ok(a < &z || b < &z)
    }

    fn expression(&mut self, i: usize) -> Result<Limits, Unproved> {
        let ins = self.tape.ssa[i];
        match ins.op {
            Op::Var(Var::T) => Ok(Limits { ends: self.time.clone().map(|q| Some(Exact::new(q, 0))), affine: true }),
            Op::Tag(_) | Op::Real | Op::Deriv(3) => self.read(ins.a),
            _ if fixed(self.tape, self.ctx, i) => Ok(Limits::constant(Exact::new(fixed_q(self.tape, self.ctx, i, self.fixed).ok_or(Unsupported)?, 0))),
            Op::Un(op) => {
                let v = self.read(ins.a)?;
                if op == UnOp::Floor {
                    let [a, b] = v.affine_ends()?;
                    if a.pi != 0 || b.pi != 0 {
                        return Err(Unsupported);
                    }
                    let floor = (&a.q).min(&b.q).floor();
                    let next = Exact::new(&floor + int(1), 0);
                    let ends = v.ends.map(|x| x?.bin(BinOp::Sub, &next));
                    self.negative(&Limits { ends, affine: true })?;
                    return Ok(Limits::constant(Exact::new(floor, 0)));
                }
                let affine = match op {
                    UnOp::Neg | UnOp::Rad | UnOp::Deg => v.affine,
                    UnOp::Abs | UnOp::Square | UnOp::Sin | UnOp::Cos => v.constant_value().is_some(),
                    _ => return Err(Unsupported),
                };
                Ok(Limits { ends: v.ends.map(|x| x?.un(op)), affine })
            }
            Op::Bin(op) => {
                let (a, b) = (self.read(ins.a)?, self.read(ins.b)?);
                let affine = a.affine && b.affine;
                if matches!(op, BinOp::Min | BinOp::Max) {
                    let ends = a.bin_ends(BinOp::Sub, &b);
                    let below = self.negative(&Limits { ends, affine })?;
                    return Ok(if below == (op == BinOp::Min) { a } else { b });
                }
                let affine = match op {
                    BinOp::Add | BinOp::Sub => affine,
                    BinOp::Mul => a.constant_value().is_some() && b.affine || b.constant_value().is_some() && a.affine,
                    BinOp::Div if b.constant_value().is_some_and(|x| x.q != int(0)) => a.affine,
                    _ => return Err(Unsupported),
                };
                let ends = a.bin_ends(op, &b);
                Ok(Limits { ends, affine })
            }
            Op::Select => {
                let c = self.read(ins.a)?;
                let branch = if self.negative(&c)? { ins.b } else { ins.c };
                self.read(branch)
            }
            _ => Err(Unsupported),
        }
    }
}

/// Compares the exact left limit, point value and right limit of the whole
/// expression wherever its formula switches.
pub(super) fn continuous(tape: &Tape, ctx: &Ctx, span: (f64, f64)) -> Option<()> {
    let mut time = vec![[Q::from_float(span.0)?, Q::from_float(span.1)?]];
    let mut fixed = HashMap::new();
    let mut budget = 4 * BUDGET;
    let roots = || std::iter::once(tape.ssa.len() as u32 - 1).chain(tape.ssa.iter().filter(|ins| matches!(ins.op, Op::Deriv(3))).map(|ins| ins.b));
    while let Some(ends) = time.pop() {
        let mut open = Piece::new(tape, ctx, &ends, &mut fixed, &mut budget);
        match roots().map(|i| open.read(i)).collect::<Result<Vec<_>, _>>() {
            Ok(limits) => {
                let checks = open.checks;
                for (k, t) in ends.iter().enumerate() {
                    if !checks[k] {
                        continue;
                    }
                    let point = [t.clone(), t.clone()];
                    let mut at = Piece::new(tape, ctx, &point, &mut fixed, &mut budget);
                    for (i, limit) in roots().zip(&limits) {
                        if at.read(i).ok()?.ends[0].as_ref()? != limit.ends[k].as_ref()? {
                            return None;
                        }
                    }
                }
            }
            Err(Split(t)) if small(&t) => time.extend([[ends[0].clone(), t.clone()], [t, ends[1].clone()]]),
            Err(_) => return None,
        }
    }
    Some(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::graph::Graph;

    #[test]
    fn a_fractional_clamped_stroke_has_continuous_speed() {
        let mut g = Graph::new();
        let t = g.var(Var::T);
        let zero = g.constant(0.0);
        let one = g.constant(1.0);
        let three = g.constant(3.0);
        let quarter = g.constant(0.25);
        let half = g.constant(0.5);
        let negative_half = g.constant(-0.5);
        let scale = g.constant(450.0);
        let third = g.bin(BinOp::Div, one, three);
        let s1 = g.sub(t, quarter);
        let s2 = g.sub(s1, third);
        let s3 = g.sub(s2, third);
        let [c1, c2, c3] = [s1, s2, s3].map(|s| {
            let lo = g.bin(BinOp::Max, s, zero);
            g.bin(BinOp::Min, lo, third)
        });
        let c1_squared = g.un(UnOp::Square, c1);
        let c3_squared = g.un(UnOp::Square, c3);
        let [a, b, c, d] = [(half, c1_squared), (third, c2), (third, c3), (negative_half, c3_squared)].map(|(x, y)| g.mul(x, y));
        let ab = g.add(a, b);
        let abc = g.add(ab, c);
        let stroke = g.add(abc, d);
        let stroke = g.mul(scale, stroke);
        let speed = g.derivative(stroke, Var::T);
        let tape = Tape::new(&g, speed);
        let ctx = Ctx::new(0.0, vec![]);
        for span in [(0.5828857421875, 0.58349609375), (1.2493896484375, 1.25), (1.2493896484375, 1.2506103515625)] {
            assert!(continuous(&tape, &ctx, span).is_some(), "{span:?}");
        }
    }

    #[test]
    fn a_fractional_select_clamp_is_continuous() {
        let mut g = Graph::new();
        let t = g.var(Var::T);
        let one = g.constant(1.0);
        let three = g.constant(3.0);
        let third = g.bin(BinOp::Div, one, three);
        let cond = g.sub(t, third);
        let clamped = g.select(cond, t, third);
        let tape = Tape::new(&g, clamped);
        let ctx = Ctx::new(0.0, vec![]);
        assert!(continuous(&tape, &ctx, (0.33, 0.34)).is_some());
    }
}
