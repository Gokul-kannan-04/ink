//! Exact values are a + b pi, a and b rational, compared by an enclosure of pi:
//! a + b pi is 0 only where a and b are, so where the enclosure leaves a sign or
//! floor open nothing is shown.

use super::context::{Ctx, eval_fixed, fixed};
use crate::graph::{BinOp, UnOp};
use crate::interval::I;
use crate::tape::{Op, Tape};
use num_rational::BigRational as Q;
use std::cmp::Ordering;
use std::collections::HashMap;
use std::sync::{Arc, Mutex};

pub(super) fn int(n: i128) -> Q {
    Q::from_integer(n.into())
}

pub(super) fn quarter_turn(pi_coeff: &Q, cos: bool) -> Option<i8> {
    let quarters = pi_coeff * int(2);
    if !quarters.is_integer() {
        return None;
    }
    let k = usize::try_from((quarters.to_integer() % 4 + 4) % 4).ok()?;
    Some([0, 1, 0, -1][(k + usize::from(cos)) % 4])
}

/// pi to 37 places, below and above.
fn pi() -> (Q, Q) {
    let ten = int(10).pow(37);
    let digits = 31_415_926_535_897_932_384_626_433_832_795_028_841;
    (int(digits) / ten.clone(), int(digits + 1) / ten)
}

#[derive(Clone, PartialEq)]
struct X {
    a: Q,
    b: Q,
}

impl X {
    fn q(a: Q) -> X {
        X { a, b: int(0) }
    }
    fn rational(&self) -> Option<&Q> {
        (self.b == int(0)).then_some(&self.a)
    }
    fn small(&self) -> bool {
        [&self.a, &self.b].iter().all(|q| q.numer().bits().max(q.denom().bits()) <= 1024)
    }
    fn neg(&self) -> X {
        X { a: -self.a.clone(), b: -self.b.clone() }
    }
    fn add(&self, o: &X) -> X {
        X { a: &self.a + &o.a, b: &self.b + &o.b }
    }
    fn sub(&self, o: &X) -> X {
        self.add(&o.neg())
    }
    fn scale(&self, c: &Q) -> X {
        X { a: &self.a * c, b: &self.b * c }
    }
    fn mul(&self, o: &X) -> Option<X> {
        match (self.rational(), o.rational()) {
            (Some(c), _) => Some(o.scale(c)),
            (_, Some(c)) => Some(self.scale(c)),
            _ => None,
        }
    }
    /// x / 0 is 0.
    fn div(&self, o: &X) -> Option<X> {
        let c = o.rational()?;
        Some(if *c == int(0) { X::q(int(0)) } else { self.scale(&c.recip()) })
    }
    fn bounds(&self) -> (Q, Q) {
        let (lo, hi) = pi();
        let (p, q) = (&self.a + &self.b * &lo, &self.a + &self.b * &hi);
        if p <= q { (p, q) } else { (q, p) }
    }
    /// With b != 0 it is not 0: pi is irrational.
    fn sign(&self) -> Option<Ordering> {
        if let Some(a) = self.rational() {
            return Some(a.cmp(&int(0)));
        }
        let (lo, hi) = self.bounds();
        (lo > int(0) || hi < int(0)).then(|| lo.cmp(&int(0)))
    }
    fn floor(&self) -> Option<Q> {
        if let Some(a) = self.rational() {
            return (!a.is_integer()).then(|| a.floor());
        }
        let (lo, hi) = self.bounds();
        (lo.floor() == hi.floor()).then(|| lo.floor())
    }
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Rel {
    Same,
    Neg,
    Apart,
}

#[derive(Clone)]
struct On {
    rel: Rel,
    exact: Option<[X; 2]>,
}

impl On {
    fn exact(e: [X; 2]) -> On {
        let rel = if e[0] == e[1] {
            Rel::Same
        } else if e[0] == e[1].neg() {
            Rel::Neg
        } else {
            Rel::Apart
        };
        let exact = e.iter().all(X::small).then_some(e);
        On { rel, exact }
    }
    fn rel(rel: Rel) -> On {
        On { rel, exact: None }
    }
}

const RUN: f64 = 64.0;

pub(super) fn same_at(tape: &Tape, ctx: &Ctx, i: usize, r: usize, m: I) -> Arc<[bool]> {
    let mut of = vec![i as u64, r as u64, m.lo.to_bits(), m.hi.to_bits(), ctx.params.len() as u64];
    of.extend(ctx.params.iter().map(|p| p.to_bits()));
    of.extend(ctx.p_spans.iter().map(|p| u64::from(p.k)));
    if let Some(v) = tape.seams.0.lock().expect("seams").get(&of) {
        return v.clone();
    }
    let v: Arc<[bool]> = run(tape, ctx, i, r, m).into();
    let mut seams = tape.seams.0.lock().expect("seams");
    if seams.len() >= KEPT {
        seams.clear();
    }
    seams.insert(of, v.clone());
    v
}

const KEPT: usize = 4096;

#[derive(Default)]
pub(crate) struct Seams(Mutex<HashMap<Vec<u64>, Arc<[bool]>>>);

impl Clone for Seams {
    fn clone(&self) -> Seams {
        Seams::default()
    }
}

impl std::fmt::Debug for Seams {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str("Seams")
    }
}

fn run(tape: &Tape, ctx: &Ctx, i: usize, r: usize, m: I) -> Vec<bool> {
    let ins = tape.ssa[i];
    match ins.op {
        Op::Bin(BinOp::Atan2) => {
            let pi = X { a: int(0), b: int(1) };
            same(tape, ctx, i, r, (ins.a as usize, X::q(int(0))), [pi.neg(), pi])
        }
        Op::Un(UnOp::Floor) => {
            // Past 2^53, n + 1.0 rounds back to n in f64: step in integers and refuse
            // bounds outside the exact whole-number range.
            const EXACT_INT: f64 = (1u64 << 53) as f64;
            if !(m.is_finite() && m.lo.fract() == 0.0 && m.hi.fract() == 0.0 && m.lo.abs() <= EXACT_INT && m.hi.abs() <= EXACT_INT && m.lo <= m.hi && m.hi - m.lo < RUN) {
                return vec![false; r - i + 1];
            }
            let mut all = vec![true; r - i + 1];
            for n in (m.lo as i64)..=(m.hi as i64) {
                if !all.iter().any(|&x| x) {
                    break;
                }
                let q = int(i128::from(n));
                let sides = [X::q(q.clone() - int(1)), X::q(q.clone())];
                all.iter_mut().zip(same(tape, ctx, i, r, (ins.a as usize, X::q(q)), sides)).for_each(|(a, s)| *a &= s);
            }
            all
        }
        _ => vec![false; r - i + 1],
    }
}

fn same(tape: &Tape, ctx: &Ctx, i: usize, r: usize, at: (usize, X), sides: [X; 2]) -> Vec<bool> {
    let mut s = Seam { tape, ctx, fixed: HashMap::new(), pins: HashMap::new() };
    s.pin(at.0, at.1);
    let mut window: Vec<Option<On>> = Vec::with_capacity(r - i + 1);
    window.push(Some(On::exact(sides)));
    for j in i + 1..=r {
        let ins = tape.ssa[j];
        let (args, na) = ins.args();
        let reads = |k: u32| (k as usize) >= i && window[k as usize - i].is_some();
        if !args[..na].iter().any(|&k| reads(k)) {
            window.push(None);
            continue;
        }
        let ons: Vec<On> = args[..na].iter().map(|&k| if reads(k) { window[k as usize - i].clone().expect("read") } else { s.before(k as usize) }).collect();
        window.push(Some(step(&ins.op, &ons)));
    }
    window.into_iter().map(|o| o.is_none_or(|o| o.rel == Rel::Same)).collect()
}

struct Seam<'a> {
    tape: &'a Tape,
    ctx: &'a Ctx,
    fixed: HashMap<usize, f64>,
    pins: HashMap<usize, X>,
}

impl Seam<'_> {
    fn constant(&mut self, k: usize) -> Option<Q> {
        if !fixed(self.tape, self.ctx, k) {
            return None;
        }
        eval_fixed(self.tape, self.ctx, k, &mut self.fixed, None).and_then(Q::from_float)
    }

    fn pin(&mut self, mut k: usize, mut v: X) {
        loop {
            if fixed(self.tape, self.ctx, k) || !v.small() {
                return;
            }
            self.pins.insert(k, v.clone());
            let ins = self.tape.ssa[k];
            let (a, b) = (ins.a as usize, ins.b as usize);
            let (ca, cb) = match ins.op {
                Op::Bin(_) => (self.constant(a), self.constant(b)),
                _ => (None, None),
            };
            (k, v) = match (ins.op, ca, cb) {
                (Op::Tag(_) | Op::Real, ..) => (a, v),
                (Op::Un(UnOp::Neg), ..) => (a, v.neg()),
                (Op::Bin(BinOp::Add), None, Some(c)) => (a, v.sub(&X::q(c))),
                (Op::Bin(BinOp::Add), Some(c), None) => (b, v.sub(&X::q(c))),
                (Op::Bin(BinOp::Sub), None, Some(c)) => (a, v.add(&X::q(c))),
                (Op::Bin(BinOp::Sub), Some(c), None) => (b, X::q(c).sub(&v)),
                (Op::Bin(BinOp::Mul), None, Some(c)) if c != int(0) => (a, v.scale(&c.recip())),
                (Op::Bin(BinOp::Mul), Some(c), None) if c != int(0) => (b, v.scale(&c.recip())),
                // x / 0 is 0, so a quotient by c != 0 is v where x is v c.
                (Op::Bin(BinOp::Div), None, Some(c)) if c != int(0) => (a, v.scale(&c)),
                _ => return,
            };
        }
    }

    fn before(&mut self, k: usize) -> On {
        match self.pins.get(&k).cloned().or_else(|| self.constant(k).map(X::q)) {
            Some(x) => On { rel: Rel::Same, exact: Some([x.clone(), x]) },
            None => On::rel(Rel::Same),
        }
    }
}

fn step(op: &Op, ons: &[On]) -> On {
    if let Some(e) = exact(op, ons) {
        return On::exact(e);
    }
    if ons.iter().all(|o| o.rel == Rel::Same) {
        return On::rel(Rel::Same);
    }
    let r = |k: usize| ons[k].rel;
    use Rel::{Apart, Neg, Same};
    On::rel(match *op {
        Op::Tag(_) | Op::Real | Op::Lipschitz | Op::Deriv(_) => r(0),
        Op::Un(UnOp::Neg | UnOp::Sin | UnOp::Rad | UnOp::Deg) if r(0) == Neg => Neg,
        Op::Un(UnOp::Abs | UnOp::Square | UnOp::Cos) if r(0) == Neg => Same,
        Op::Bin(BinOp::Add | BinOp::Sub) if (r(0), r(1)) == (Neg, Neg) => Neg,
        Op::Bin(BinOp::Mul | BinOp::Div) => match (r(0), r(1)) {
            (Neg, Same) | (Same, Neg) => Neg,
            (Neg, Neg) => Same,
            _ => Apart,
        },
        Op::Select if r(0) == Same && r(1) == r(2) => r(1),
        _ => Apart,
    })
}

fn exact(op: &Op, ons: &[On]) -> Option<[X; 2]> {
    let ex: Vec<&[X; 2]> = ons.iter().map(|o| o.exact.as_ref()).collect::<Option<_>>()?;
    let side = |s: usize| -> Option<X> {
        let a = |k: usize| &ex[k][s];
        let less = |p: &X, q: &X| p.sub(q).sign().map(|o| o == Ordering::Less);
        Some(match *op {
            Op::Tag(_) | Op::Real => a(0).clone(),
            Op::Un(UnOp::Neg) => a(0).neg(),
            Op::Un(UnOp::Abs) => match a(0).sign()? {
                Ordering::Less => a(0).neg(),
                _ => a(0).clone(),
            },
            Op::Un(UnOp::Square) => a(0).mul(a(0))?,
            Op::Un(UnOp::Floor) => X::q(a(0).floor()?),
            Op::Un(UnOp::Rad) => X { a: int(0), b: a(0).rational()? / int(180) },
            Op::Un(UnOp::Deg) if a(0).a == int(0) => X::q(&a(0).b * int(180)),
            Op::Un(op @ (UnOp::Sin | UnOp::Cos)) if a(0).a == int(0) => X::q(int(quarter_turn(&a(0).b, op == UnOp::Cos)?.into())),
            Op::Bin(BinOp::Add) => a(0).add(a(1)),
            Op::Bin(BinOp::Sub) => a(0).sub(a(1)),
            Op::Bin(BinOp::Mul) => a(0).mul(a(1))?,
            Op::Bin(BinOp::Div) => a(0).div(a(1))?,
            Op::Bin(BinOp::Min) => (if less(a(1), a(0))? { a(1) } else { a(0) }).clone(),
            Op::Bin(BinOp::Max) => (if less(a(0), a(1))? { a(1) } else { a(0) }).clone(),
            // At its own switch it is a jump of its own: not compared.
            Op::Select => match a(0).sign()? {
                Ordering::Equal => return None,
                Ordering::Less => a(1).clone(),
                Ordering::Greater => a(2).clone(),
            },
            _ => return None,
        })
    };
    Some([side(0)?, side(1)?])
}
