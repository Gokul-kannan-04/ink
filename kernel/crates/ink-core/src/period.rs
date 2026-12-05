//! `period(tapes, v, ctx)`: an exact rational a > 0 such that each tape, as
//! evaluated in ctx, is unchanged by v -> v + 2 pi m / a for every integer m:
//! fixed instructions are the floats the evaluator computes, others their
//! operations on reals. Coefficients are rationals times a whole power of pi.

use crate::eval::{Ctx, fixed, fixed_value, span_mid};
use crate::graph::{BinOp, UnOp, Var};
use crate::interval::{self, I};
use crate::tape::{Op, Tape};

/// d > 0, in lowest terms.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Q {
    n: i128,
    d: i128,
}

impl Q {
    fn new(n: i128, d: i128) -> Option<Q> {
        if d == 0 {
            return None;
        }
        let g = gcd(n.unsigned_abs(), d.unsigned_abs());
        let (n, d) = (n / g as i128, d / g as i128);
        Some(if d < 0 { Q { n: n.checked_neg()?, d: d.checked_neg()? } } else { Q { n, d } })
    }

    fn of(f: f64) -> Option<Q> {
        if !f.is_finite() {
            return None;
        }
        if f == 0.0 {
            return Some(Q { n: 0, d: 1 });
        }
        let bits = f.to_bits();
        let e = ((bits >> 52) & 0x7ff) as i32;
        let frac = (bits & ((1 << 52) - 1)) as i128;
        let (mut m, mut e) = if e == 0 { (frac, -1074) } else { (frac | 1 << 52, e - 1075) };
        while m & 1 == 0 {
            m >>= 1;
            e += 1;
        }
        let m = if f < 0.0 { -m } else { m };
        match e {
            0.. if e < 64 => Some(Q { n: m.checked_mul(1 << e)?, d: 1 }),
            ..0 if e > -126 => Some(Q { n: m, d: 1 << -e }),
            _ => None,
        }
    }

    fn add(self, o: Q) -> Option<Q> {
        Q::new(self.n.checked_mul(o.d)?.checked_add(o.n.checked_mul(self.d)?)?, self.d.checked_mul(o.d)?)
    }

    fn neg(self) -> Option<Q> {
        Some(Q { n: self.n.checked_neg()?, d: self.d })
    }

    fn mul(self, o: Q) -> Option<Q> {
        let (g1, g2) = (gcd(self.n.unsigned_abs(), o.d.unsigned_abs()) as i128, gcd(o.n.unsigned_abs(), self.d.unsigned_abs()) as i128);
        Q::new((self.n / g1).checked_mul(o.n / g2)?, (self.d / g2).checked_mul(o.d / g1)?)
    }

    fn div(self, o: Q) -> Option<Q> {
        self.mul(Q::new(o.d, o.n)?)
    }

    pub fn value(&self) -> I {
        interval::bin(BinOp::Div, whole(self.n), whole(self.d)).0
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Coef {
    q: Q,
    pi: i8,
}

impl Coef {
    pub fn shift(&self) -> I {
        let pi = I::new(std::f64::consts::PI, std::f64::consts::PI.next_up());
        let e = 1 - self.pi as i32;
        let power = (0..e.unsigned_abs()).fold(I::point(1.0), |a, _| mul_o(a, pi));
        let power = if e < 0 { interval::bin(BinOp::Div, I::point(1.0), power).0 } else { power };
        interval::bin(BinOp::Div, mul_o(I::point(2.0), power), self.q.value()).0
    }

    /// Only where its outward-rounded end shortens the span. Witnesses must stay
    /// inside it.
    pub fn window(&self, (lo, hi): (f64, f64)) -> Option<(f64, f64)> {
        let p = self.shift().hi;
        let end = interval::add_up(lo, p);
        (p.is_finite() && p > 0.0 && end < hi).then_some((lo, end))
    }

    pub fn times(self, n: i128) -> Option<Coef> {
        self.by(Q::new(n, 1)?, false)
    }

    /// Some(None) where it is 0.
    pub fn plus(self, o: Coef) -> Option<Option<Coef>> {
        if self.pi != o.pi {
            return None;
        }
        let q = self.q.add(o.q)?;
        Some((q.n != 0).then_some(Coef { q, pi: self.pi }))
    }

    fn by(self, x: Q, over: bool) -> Option<Coef> {
        Some(Coef { q: if over { self.q.div(x)? } else { self.q.mul(x)? }, ..self })
    }

    pub fn period(self) -> Option<Coef> {
        Some(Coef { q: Q { n: 2, d: 1 }.div(self.q)?, pi: 1i8.checked_sub(self.pi)? })
    }

    pub fn value(&self) -> I {
        let pi = I::new(std::f64::consts::PI, std::f64::consts::PI.next_up());
        let power = (0..self.pi.unsigned_abs()).fold(I::point(1.0), |a, _| mul_o(a, pi));
        let power = if self.pi < 0 { interval::bin(BinOp::Div, I::point(1.0), power).0 } else { power };
        mul_o(power, self.q.value())
    }
}

pub fn common_base(cs: &[Coef]) -> Option<Coef> {
    let pi = cs.first()?.pi;
    if cs.iter().any(|c| c.pi != pi) {
        return None;
    }
    let d = cs.iter().try_fold(1i128, |l, c| l.checked_mul(c.q.d / gcd(l.unsigned_abs(), c.q.d.unsigned_abs()) as i128))?;
    let n = cs.iter().try_fold(0u128, |g, c| Some(gcd(g, c.q.n.checked_mul(d / c.q.d)?.unsigned_abs())))?;
    Some(Coef { q: Q::new(i128::try_from(n).ok()?, d)?, pi })
}

fn mul_o(a: I, b: I) -> I {
    interval::bin(BinOp::Mul, a, b).0
}

fn whole(n: i128) -> I {
    let f = n as f64;
    // f's own value, exactly, where it fits (|f| < 2^127).
    let exact = f.abs() < 1.7e38 && f as i128 == n;
    if exact { I::point(f) } else { I::new(f.next_down(), f.next_up()) }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Shown {
    Every,
    Base(Coef),
}

#[derive(Clone, Copy)]
enum Is {
    Free(Option<Q>),
    Lin(Coef),
    /// c v plus what the shifts allowed keep (a floor of a form); its c v may cancel
    /// against another's in a sum (s - p floor(s / p)).
    LinKept(Coef),
    Kept,
}

pub fn period(tapes: &[&Tape], v: Var, ctx: &Ctx) -> Option<Shown> {
    period_kept(tapes, v, ctx, &[])
}

pub fn period_kept(tapes: &[&Tape], v: Var, ctx: &Ctx, kept: &[(Var, Option<Coef>)]) -> Option<Shown> {
    if let Var::Param(k) = v
        && ctx.p_spans.get(k).is_none()
    {
        return None;
    }
    let mut seen: Vec<Coef> = kept.iter().filter_map(|k| k.1).collect();
    for tape in tapes {
        if matches!(read(tape, v, ctx, kept, &mut seen)?, Is::Lin(_) | Is::LinKept(_)) {
            return None;
        }
    }
    if seen.is_empty() {
        return Some(Shown::Every);
    }
    common_base(&seen).map(Shown::Base)
}

pub fn form(tape: &Tape, v: Var, ctx: &Ctx) -> Option<Option<Coef>> {
    match read(tape, v, ctx, &[], &mut Vec::new())? {
        Is::Lin(c) => Some(Some(c)),
        Is::Free(_) => Some(None),
        Is::Kept | Is::LinKept(_) => None,
    }
}

fn read(tape: &Tape, v: Var, ctx: &Ctx, kept: &[(Var, Option<Coef>)], seen: &mut Vec<Coef>) -> Option<Is> {
    let mut is: Vec<Is> = Vec::with_capacity(tape.ssa.len());
    let mut floats: Vec<f64> = vec![f64::NAN; tape.ssa.len()];
    for (i, ins) in tape.ssa.iter().enumerate() {
        let (args, n) = Tape::reads(&tape.ssa, i);
        let arg = |j: usize| is[args[j] as usize];
        let exact = |j: usize| match arg(j) {
            Is::Free(q) => q,
            _ => None,
        };
        if let Op::Read = ins.op {
            return None;
        }
        if let Op::CornerReach(fa, fb) = ins.op {
            let a = read(&tape.forms[fa as usize], v, ctx, kept, seen)?;
            let b = read(&tape.forms[fb as usize], v, ctx, kept, seen)?;
            if matches!(a, Is::Lin(_) | Is::LinKept(_)) || matches!(b, Is::Lin(_) | Is::LinKept(_)) {
                return None;
            }
            if (0..n).any(|j| matches!(arg(j), Is::Lin(_) | Is::LinKept(_))) {
                return None;
            }
            let any_kept = matches!(a, Is::Kept) || matches!(b, Is::Kept) || (0..n).any(|j| matches!(arg(j), Is::Kept));
            is.push(if any_kept { Is::Kept } else { Is::Free(None) });
            continue;
        }
        let reads = (0..n).any(|j| !matches!(arg(j), Is::Free(..)));
        let out = match ins.op {
            Op::Var(w) if same(w, v) => Is::Lin(Coef { q: Q { n: 1, d: 1 }, pi: 0 }),
            Op::Var(w) if kept.iter().any(|k| same(k.0, w)) => Is::Free(None),
            _ if fixed(tape, ctx, i) => {
                floats[i] = fixed_value(ins, |a| floats[a as usize], ctx);
                Is::Free(Q::of(floats[i]))
            }
            _ if !reads => Is::Free(match ins.op {
                Op::Un(UnOp::Neg) => exact(0).and_then(Q::neg),
                Op::Un(UnOp::Square) => exact(0).and_then(|a| a.mul(a)),
                Op::Bin(BinOp::Add) => exact(0).zip(exact(1)).and_then(|(a, b)| a.add(b)),
                Op::Bin(BinOp::Sub) => exact(0).zip(exact(1).and_then(Q::neg)).and_then(|(a, b)| a.add(b)),
                Op::Bin(BinOp::Mul) => exact(0).zip(exact(1)).and_then(|(a, b)| a.mul(b)),
                // x / 0 is 0, no quotient.
                Op::Bin(BinOp::Div) => exact(0).zip(exact(1)).and_then(|(a, b)| a.div(b)),
                Op::Tag(_) | Op::Real => exact(0),
                _ => None,
            }),
            _ if !(0..n).any(|j| matches!(arg(j), Is::Lin(_) | Is::LinKept(_))) => Is::Kept,
            Op::Un(UnOp::Neg) => again(arg(0), lin(arg(0))?.by(Q { n: -1, d: 1 }, false)?),
            Op::Un(UnOp::Rad) => {
                let c = lin(arg(0))?;
                again(arg(0), Coef { q: c.q.div(Q { n: 180, d: 1 })?, pi: c.pi.checked_add(1)? })
            }
            Op::Un(UnOp::Deg) => {
                let c = lin(arg(0))?;
                again(arg(0), Coef { q: c.q.mul(Q { n: 180, d: 1 })?, pi: c.pi.checked_sub(1)? })
            }
            Op::Tag(_) | Op::Real => arg(0),
            Op::Bin(BinOp::Add | BinOp::Sub) => {
                let b = match arg(1) {
                    b @ (Is::Lin(c) | Is::LinKept(c)) if matches!(ins.op, Op::Bin(BinOp::Sub)) => again(b, c.by(Q { n: -1, d: 1 }, false)?),
                    b => b,
                };
                // What is kept beside a form rides with it: its c v may yet cancel.
                let kept = matches!(arg(0), Is::LinKept(_) | Is::Kept) || matches!(b, Is::LinKept(_) | Is::Kept);
                let of = |c: Coef| if kept { Is::LinKept(c) } else { Is::Lin(c) };
                match (arg(0), b) {
                    (Is::Lin(c) | Is::LinKept(c), Is::Free(..) | Is::Kept) | (Is::Free(..) | Is::Kept, Is::Lin(c) | Is::LinKept(c)) => of(c),
                    (Is::Lin(c) | Is::LinKept(c), Is::Lin(e) | Is::LinKept(e)) => match c.plus(e)? {
                        None if kept => Is::Kept,
                        None => Is::Free(None),
                        Some(c) => of(c),
                    },
                    _ => return None,
                }
            }
            Op::Bin(BinOp::Mul) => match (arg(0), arg(1)) {
                (a @ (Is::Lin(c) | Is::LinKept(c)), Is::Free(Some(x))) | (Is::Free(Some(x)), a @ (Is::Lin(c) | Is::LinKept(c))) if x.n != 0 => again(a, c.by(x, false)?),
                _ => return None,
            },
            Op::Bin(BinOp::Div) => match (arg(0), arg(1)) {
                (a @ (Is::Lin(c) | Is::LinKept(c)), Is::Free(Some(x))) if x.n != 0 => again(a, c.by(x, true)?),
                _ => return None,
            },
            // The base found divides every coefficient seen, so its shifts keep the rest
            // too.
            Op::Un(UnOp::Sin | UnOp::Cos) => {
                seen.push(lin(arg(0))?);
                Is::Kept
            }
            Op::Un(UnOp::Tan) => {
                seen.push(lin(arg(0))?.by(Q { n: 2, d: 1 }, false)?);
                Is::Kept
            }
            // floor(c v + f) is the form less its fraction, which every shift by 1 / c
            // keeps.
            Op::Un(UnOp::Floor) => {
                let c = lin(arg(0))?;
                seen.push(Coef { q: c.q.mul(Q { n: 2, d: 1 })?, pi: c.pi.checked_add(1)? });
                Is::LinKept(c)
            }
            _ => return None,
        };
        is.push(out);
    }
    Some(is.last().copied().unwrap_or(Is::Free(None)))
}

fn lin(a: Is) -> Option<Coef> {
    match a {
        Is::Lin(c) | Is::LinKept(c) => Some(c),
        _ => None,
    }
}

fn again(a: Is, c: Coef) -> Is {
    match a {
        Is::LinKept(_) => Is::LinKept(c),
        _ => Is::Lin(c),
    }
}

fn same(a: Var, b: Var) -> bool {
    matches!((a, b), (Var::X, Var::X) | (Var::Y, Var::Y) | (Var::Z, Var::Z) | (Var::T, Var::T)) || matches!((a, b), (Var::Param(p), Var::Param(q)) if p == q)
}

fn gcd(a: u128, b: u128) -> u128 {
    crate::exact::gcd(a, b).max(1)
}

/// Every value the tapes take over ctx they take over the result.
pub fn quotient(tapes: &[&Tape], ctx: &Ctx) -> Option<Ctx> {
    let read: Vec<u32> = tapes.iter().flat_map(|t| t.ssa.iter()).filter_map(|i| if let Op::Var(Var::Param(k)) = i.op { Some(k) } else { None }).collect();
    let one = |v: Var, (lo, hi): (f64, f64)| -> Option<(f64, f64)> {
        let Some(Shown::Base(b)) = period(tapes, v, ctx) else { return None };
        b.window((lo, hi))
    };
    let mut out = ctx.clone();
    let mut narrowed = false;
    for s in ctx.p_spans.iter().filter(|s| !s.derived) {
        let rests = read.iter().any(|&j| ctx.p_spans.is_derived(j) && ctx.p_spans.sources(j).contains(&s.k));
        if let Some(span) = (!rests).then(|| one(Var::Param(s.k), s.span)).flatten() {
            out.p_spans.narrow(s.k, span);
            out.params[s.k as usize] = span_mid(span);
            narrowed = true;
        }
    }
    if let Some(span) = ctx.t_span.and_then(|t| one(Var::T, t)) {
        (out.t_span, out.t) = (Some(span), span_mid(span));
        narrowed = true;
    }
    narrowed.then_some(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::graph::Graph;

    fn shown_over(values: &[f64], ranged: &[(u32, (f64, f64))], f: impl Fn(&mut Graph, u32) -> u32) -> Option<Option<I>> {
        let mut g = Graph::new();
        let t = g.var(Var::T);
        let root = f(&mut g, t);
        let tape = Tape::new(&g, root);
        let ctx = Ctx { p_spans: crate::eval::ParamSpans::new(ranged.iter().copied()), ..Ctx::new(0.0, values.to_vec()) };
        period(&[&tape], Var::T, &ctx).map(|s| match s {
            Shown::Every => None,
            Shown::Base(b) => Some(b.shift()),
        })
    }

    fn shown(values: &[f64], f: impl Fn(&mut Graph, u32) -> u32) -> Option<Option<I>> {
        shown_over(values, &[], f)
    }

    fn trig(g: &mut Graph, op: UnOp, t: u32, k: f64, over: bool) -> u32 {
        let c = g.constant(k);
        let a = if over { g.bin(BinOp::Div, t, c) } else { g.mul(c, t) };
        g.un(op, a)
    }

    #[test]
    fn periods_are_shown_from_how_a_tape_is_built() {
        let tau = std::f64::consts::TAU;
        let near = |got: Option<Option<I>>, want: f64| matches!(got, Some(Some(p)) if p.lo <= p.hi && (p.mid() - want).abs() < 1e-12 * want);
        let sum = |a: (UnOp, f64, bool), b: (UnOp, f64, bool)| {
            shown(&[], move |g, t| {
                let x = trig(g, a.0, t, a.1, a.2);
                let y = trig(g, b.0, t, b.1, b.2);
                g.add(x, y)
            })
        };
        assert!(near(sum((UnOp::Sin, 10.0, false), (UnOp::Cos, 20.0, false)), tau / 10.0));
        assert!(near(sum((UnOp::Sin, 3.0, true), (UnOp::Cos, 1.5, true)), 3.0 * tau));
        assert!(near(shown(&[], |g, t| trig(g, UnOp::Sin, t, 0.3, false)), tau / 0.3));
        // 0.3 and 0.7 are dyadic fractions with denominators 2^54 and 2^53.
        assert!(matches!(sum((UnOp::Sin, 0.3, false), (UnOp::Sin, 0.7, false)), Some(Some(p)) if p.lo > 1e15));
        assert!(
            shown(&[], |g, t| {
                let a = trig(g, UnOp::Sin, t, 1.0, false);
                g.add(a, t)
            })
            .is_none()
        );
        assert!(
            shown(&[], |g, t| {
                let s = g.mul(t, t);
                g.un(UnOp::Sin, s)
            })
            .is_none()
        );
        assert_eq!(shown(&[], |g, _| g.constant(1.0)), Some(None));
    }

    /// 1 + p read as a real is not 1.1's float: sin((1 + p) t) and sin(1.1 t) differ
    /// by 0.094 at t = 1e16.
    #[test]
    fn a_real_coefficient_is_its_real_number() {
        let pair = |real: bool| {
            shown(&[0.1], move |g, t| {
                let p = g.var(Var::Param(0));
                let p = if real { g.real(p) } else { p };
                let one = g.constant(1.0);
                let c = g.add(p, one);
                let a = g.mul(c, t);
                let a = g.un(UnOp::Sin, a);
                let b = trig(g, UnOp::Sin, t, 1.1, false);
                g.sub(a, b)
            })
        };
        assert!(matches!(pair(true), Some(Some(p)) if p.lo > 1e16), "{:?}", pair(true));
        assert!(matches!(pair(false), Some(Some(p)) if (p.mid() - std::f64::consts::TAU / 1.1).abs() < 1e-12), "{:?}", pair(false));
    }

    #[test]
    fn a_select_of_a_ranged_param_is_real() {
        let pair = |ranged: &[(u32, (f64, f64))]| {
            shown_over(&[-1.0, 0.0], ranged, |g, t| {
                let (c, q) = (g.var(Var::Param(0)), g.var(Var::Param(1)));
                let tenth = g.constant(0.1);
                let s = g.select(c, tenth, q);
                let one = g.constant(1.0);
                let k = g.add(one, s);
                let a = g.mul(k, t);
                let a = g.un(UnOp::Sin, a);
                let b = trig(g, UnOp::Sin, t, 1.1, false);
                g.sub(a, b)
            })
        };
        let tau_11 = std::f64::consts::TAU / 1.1;
        assert!(!matches!(pair(&[(1, (-1.0, 1.0))]), Some(Some(p)) if p.lo < 1e16), "{:?}", pair(&[(1, (-1.0, 1.0))]));
        assert!(matches!(pair(&[]), Some(Some(p)) if (p.mid() - tau_11).abs() < 1e-12), "{:?}", pair(&[]));
    }

    #[test]
    fn a_turn_in_degrees_has_an_exact_period() {
        let got = shown(&[], |g, t| {
            let c = g.constant(360.0);
            let a = g.mul(c, t);
            let a = g.un(UnOp::Rad, a);
            g.un(UnOp::Sin, a)
        });
        assert_eq!(got, Some(Some(I::point(1.0))));
        let back = shown(&[], |g, t| {
            let a = g.un(UnOp::Deg, t);
            let a = g.un(UnOp::Rad, a);
            g.un(UnOp::Cos, a)
        });
        assert!(matches!(back, Some(Some(p)) if p.lo <= std::f64::consts::TAU && std::f64::consts::TAU.next_up() <= p.hi), "{back:?}");
    }

    #[test]
    fn folded_rational_gear_rates_share_a_period() {
        let mut g = Graph::new();
        let t = g.var(Var::T);
        let one = g.constant(1.0);
        let degrees = g.constant(360.0);
        let turn = g.mul(degrees, t);
        let tapes = [3.0, 6.0, 7.0].map(|teeth| {
            let teeth = g.constant(teeth);
            let ratio = g.bin(BinOp::Div, one, teeth);
            assert!(g.as_const(ratio).is_some(), "the ratio folds in a scalar definition");
            let geared = g.mul(turn, ratio);
            let radians = g.un(UnOp::Rad, geared);
            let wave = g.un(UnOp::Cos, radians);
            Tape::new(&g, wave)
        });
        let tapes = tapes.each_ref();
        let ctx = Ctx { t_span: Some((0.0, 100.0)), ..Ctx::new(0.0, vec![]) };
        assert_eq!(period(&tapes, Var::T, &ctx), Some(Shown::Base(Coef { q: Q::new(1, 21).unwrap(), pi: 1 })));
        let (_, hi) = quotient(&tapes, &ctx).unwrap().t_span.unwrap();
        assert!((42.0..=42.0 + 1e-12).contains(&hi), "{hi}");
    }

    #[test]
    fn rounded_gear_rate_literals_do_not_share_short_periods_with_fractions() {
        use crate::exact::{Exact, Ratio};
        for (written, teeth) in [("0.3333333333333333", 3.0), ("0.14285714285714285", 7.0)] {
            let mut g = Graph::new();
            let t = g.var(Var::T);
            let one = g.constant(1.0);
            let teeth = g.constant(teeth);
            let fraction = g.bin(BinOp::Div, one, teeth);
            let rounded = g.constant(written.parse().unwrap());
            let literal = g.real_constant(rounded, Exact::of(Ratio::of_decimal(written).unwrap()));
            let tapes = [fraction, literal].map(|rate| {
                let angle = g.mul(t, rate);
                let wave = g.un(UnOp::Sin, angle);
                Tape::new(&g, wave)
            });
            let ctx = Ctx { t_span: Some((0.0, 1000.0)), ..Ctx::new(0.0, vec![]) };
            assert!(quotient(&tapes.each_ref(), &ctx).is_none(), "{written}");
        }
    }

    #[test]
    fn rational_scales_of_spatial_fields_keep_float_coefficients() {
        use crate::exact::{Exact, Ratio};
        let mut g = Graph::new();
        let x = g.var(Var::X);
        let plain = g.constant(25.4);
        let written = g.real_constant(plain, Exact::of(Ratio::of_decimal("25.4").unwrap()));
        let spatial = g.mul(written, x);
        assert_eq!(spatial, g.mul(plain, x));
    }

    #[test]
    fn decimal_scales_of_motion_keep_float_coefficients() {
        use crate::exact::{Exact, Ratio};
        let mut g = Graph::new();
        let t = g.var(Var::T);
        let three = g.constant(3.0);
        let ten = g.constant(10.0);
        let fraction = g.bin(BinOp::Div, three, ten);
        let plain = g.constant(0.3);
        let written = g.real_constant(plain, Exact::of(Ratio::new(3, 10).unwrap()));
        assert_eq!(g.real_value(fraction), g.real_value(written));
        let float_motion = g.mul(plain, t);
        assert_eq!(g.mul(written, t), float_motion);
        assert_ne!(g.mul(fraction, t), float_motion);

        let two = g.constant(2.0);
        let derived = g.bin(BinOp::Div, written, two);
        let plain = g.constant(0.3 / 2.0);
        assert_eq!(g.mul(derived, t), g.mul(plain, t));
    }

    #[test]
    fn a_period_is_enclosed_outward() {
        let rates = [1128473121.0, 1188816614.0, 1250991818.0, 1734659359.0];
        let got = shown(&rates, |g, t| {
            let mut f = t;
            for k in 0..4 {
                let p = g.var(Var::Param(k));
                f = g.bin(if k < 2 { BinOp::Mul } else { BinOp::Div }, f, p);
            }
            g.un(UnOp::Sin, f)
        });
        let below = 10.163480453275373_f64;
        assert!(matches!(got, Some(Some(p)) if p.lo <= below && below.next_up() <= p.hi), "{got:?}");
    }
}
