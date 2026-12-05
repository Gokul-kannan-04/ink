use super::*;
use ink_core::interval::{self, I};
use std::sync::Arc;

#[derive(Debug)]
pub(crate) enum Ex {
    K(f64),
    Lin(f64, f64),
    Bin(BinOp, X, X),
    Sqrt(X),
}

pub(crate) type X = Arc<Ex>;
pub(crate) type XP = [X; 2];

pub(crate) fn kx(v: f64) -> X {
    Arc::new(Ex::K(v))
}

fn lin(a: f64, s: f64) -> X {
    if s == 0.0 { kx(a) } else { Arc::new(Ex::Lin(a, s)) }
}

// `round`: float folding for curve definitions; false allows only exact folds (derivatives/proofs).
fn make(op: BinOp, a: &X, b: &X, round: bool) -> X {
    let f = |op: BinOp, x: f64, y: f64| {
        if round {
            return Some(f64::bin(op, x, y));
        }
        let r = interval::bin(op, I::point(x), I::point(y)).0;
        (r.lo == r.hi).then_some(r.lo)
    };
    let k = |x: &Ex| if let Ex::K(v) = *x { Some(v) } else { None };
    match (op, k(a), k(b)) {
        (BinOp::Add, Some(0.0), _) => return b.clone(),
        (BinOp::Add | BinOp::Sub, _, Some(0.0)) => return a.clone(),
        (BinOp::Mul, Some(0.0), _) | (BinOp::Mul, _, Some(0.0)) => return kx(0.0),
        (BinOp::Mul, Some(1.0), _) => return b.clone(),
        (BinOp::Mul | BinOp::Div, _, Some(1.0)) => return a.clone(),
        _ => {}
    }
    if let (Some(x), Some(y)) = (k(a), k(b))
        && let Some(v) = f(op, x, y)
    {
        return kx(v);
    }
    let coef = |x: &Ex| match *x {
        Ex::K(v) => Some((v, 0.0)),
        Ex::Lin(a, s) => Some((a, s)),
        _ => None,
    };
    if let (Some((a0, a1)), Some((b0, b1))) = (coef(a), coef(b)) {
        let folded = match op {
            BinOp::Add => f(BinOp::Add, a0, b0).zip(f(BinOp::Add, a1, b1)),
            BinOp::Sub => f(BinOp::Sub, a0, b0).zip(f(BinOp::Sub, a1, b1)),
            BinOp::Mul if a1 == 0.0 => f(BinOp::Mul, a0, b0).zip(f(BinOp::Mul, a0, b1)),
            BinOp::Mul if b1 == 0.0 => f(BinOp::Mul, a0, b0).zip(f(BinOp::Mul, a1, b0)),
            _ => None,
        };
        if let Some((c0, c1)) = folded {
            return lin(c0, c1);
        }
    }
    Arc::new(Ex::Bin(op, a.clone(), b.clone()))
}

pub(crate) fn xadd(a: &X, b: &X) -> X {
    make(BinOp::Add, a, b, true)
}
pub(crate) fn xsub(a: &X, b: &X) -> X {
    make(BinOp::Sub, a, b, true)
}
pub(crate) fn xmul(a: &X, b: &X) -> X {
    make(BinOp::Mul, a, b, true)
}
pub(crate) fn xdiv(a: &X, b: &X) -> X {
    make(BinOp::Div, a, b, true)
}

macro_rules! point_ops {
    () => {
        pub(crate) fn psub(a: &XP, b: &XP) -> XP {
            [xsub(&a[0], &b[0]), xsub(&a[1], &b[1])]
        }
        pub(crate) fn padd(a: &XP, b: &XP) -> XP {
            [xadd(&a[0], &b[0]), xadd(&a[1], &b[1])]
        }
        pub(crate) fn pscale(a: &XP, s: &X) -> XP {
            [xmul(&a[0], s), xmul(&a[1], s)]
        }
        pub(crate) fn pdot(a: &XP, b: &XP) -> X {
            xadd(&xmul(&a[0], &b[0]), &xmul(&a[1], &b[1]))
        }
        pub(crate) fn pcross(a: &XP, b: &XP) -> X {
            xsub(&xmul(&a[0], &b[1]), &xmul(&a[1], &b[0]))
        }
        pub(crate) fn pnorm(a: &XP) -> X {
            xsqrt(&pdot(a, a))
        }
    };
}

pub(crate) mod exact {
    use super::*;
    pub(crate) use super::{kx, pk};
    pub(crate) fn xadd(a: &X, b: &X) -> X {
        make(BinOp::Add, a, b, false)
    }
    pub(crate) fn xsub(a: &X, b: &X) -> X {
        make(BinOp::Sub, a, b, false)
    }
    pub(crate) fn xmul(a: &X, b: &X) -> X {
        make(BinOp::Mul, a, b, false)
    }
    pub(crate) fn xdiv(a: &X, b: &X) -> X {
        make(BinOp::Div, a, b, false)
    }
    pub(crate) fn xsqrt(a: &X) -> X {
        Arc::new(Ex::Sqrt(a.clone()))
    }
    point_ops!();
}

pub(crate) fn xsqrt(a: &X) -> X {
    if let Ex::K(v) = **a {
        return kx(f64::sqrt(v));
    }
    Arc::new(Ex::Sqrt(a.clone()))
}
pub(crate) fn xlin(a: f64, b: f64) -> X {
    lin(a, b - a)
}
pub(crate) fn plin(a: P, b: P) -> XP {
    [xlin(a[0], b[0]), xlin(a[1], b[1])]
}
pub(crate) fn pk(a: P) -> XP {
    [kx(a[0]), kx(a[1])]
}
point_ops!();

pub(crate) trait Val: Copy {
    fn k(v: f64) -> Self;
    fn bin(op: BinOp, a: Self, b: Self) -> Self;
    fn sqrt(a: Self) -> Self;
}

impl Val for f64 {
    fn k(v: f64) -> f64 {
        v
    }
    fn bin(op: BinOp, a: f64, b: f64) -> f64 {
        match op {
            BinOp::Add => a + b,
            BinOp::Sub => a - b,
            BinOp::Mul => a * b,
            BinOp::Div => a / b,
            _ => unreachable!("a curve's expression adds, subtracts, multiplies and divides"),
        }
    }
    fn sqrt(a: f64) -> f64 {
        a.max(0.0).sqrt()
    }
}

impl Val for I {
    fn k(v: f64) -> I {
        I::point(v)
    }
    fn bin(op: BinOp, a: I, b: I) -> I {
        interval::bin(op, a, b).0
    }
    fn sqrt(a: I) -> I {
        interval::un(UnOp::Sqrt, a)
    }
}

fn key(x: &X) -> usize {
    Arc::as_ptr(x) as usize
}

impl Ex {
    pub(crate) fn at<V: Val>(self: &Arc<Self>, t: V) -> V {
        self.at_in(t, &mut HashMap::new())
    }

    fn at_in<V: Val>(self: &Arc<Self>, t: V, memo: &mut HashMap<usize, V>) -> V {
        if let Some(&v) = memo.get(&key(self)) {
            return v;
        }
        let v = match &**self {
            Ex::K(v) => V::k(*v),
            Ex::Lin(a, b) => V::bin(BinOp::Add, V::k(*a), V::bin(BinOp::Mul, V::k(*b), t)),
            Ex::Bin(op, a, b) => {
                let (a, b) = (a.at_in(t, memo), b.at_in(t, memo));
                V::bin(*op, a, b)
            }
            Ex::Sqrt(a) => V::sqrt(a.at_in(t, memo)),
        };
        memo.insert(key(self), v);
        v
    }

    pub(crate) fn d(x: &X) -> X {
        Ex::d_in(x, &mut HashMap::new())
    }

    fn d_in(x: &X, memo: &mut HashMap<usize, X>) -> X {
        if let Some(d) = memo.get(&key(x)) {
            return d.clone();
        }
        let m = |op: BinOp, a: &X, b: &X| make(op, a, b, false);
        let d = match &**x {
            Ex::K(_) => kx(0.0),
            Ex::Lin(_, s) => kx(*s),
            Ex::Bin(op, a, b) => {
                let (da, db) = (Ex::d_in(a, memo), Ex::d_in(b, memo));
                match op {
                    BinOp::Add => m(BinOp::Add, &da, &db),
                    BinOp::Sub => m(BinOp::Sub, &da, &db),
                    BinOp::Mul => m(BinOp::Add, &m(BinOp::Mul, &da, b), &m(BinOp::Mul, a, &db)),
                    BinOp::Div => m(BinOp::Div, &m(BinOp::Sub, &m(BinOp::Mul, &da, b), &m(BinOp::Mul, a, &db)), &m(BinOp::Mul, b, b)),
                    _ => unreachable!(),
                }
            }
            Ex::Sqrt(a) => m(BinOp::Div, &Ex::d_in(a, memo), &m(BinOp::Mul, &kx(2.0), x)),
        };
        memo.insert(key(x), d.clone());
        d
    }

    pub(crate) fn radicands(x: &X, out: &mut Vec<X>) {
        match &**x {
            Ex::K(_) | Ex::Lin(..) => {}
            Ex::Bin(_, a, b) => {
                Ex::radicands(a, out);
                Ex::radicands(b, out);
            }
            Ex::Sqrt(a) => {
                out.push(a.clone());
                Ex::radicands(a, out);
            }
        }
    }
}

pub(crate) fn linear(x: &X) -> bool {
    matches!(**x, Ex::K(_) | Ex::Lin(..))
}

pub(crate) fn at<V: Val>(p: &XP, t: V) -> [V; 2] {
    let mut memo = HashMap::new();
    [p[0].at_in(t, &mut memo), p[1].at_in(t, &mut memo)]
}

pub(crate) fn line_circle(n: P, k: [f64; 2], c: P, r: [f64; 2], s: f64) -> XP {
    let h = xlin(k[0] - dot(n, c), k[1] - dot(n, c));
    let r = xlin(r[0], r[1]);
    let q = xsqrt(&xmul(&xsub(&r, &h), &xadd(&r, &h)));
    let foot = padd(&pk(c), &pscale(&pk(n), &h));
    padd(&foot, &pscale(&pk([-n[1] * s, n[0] * s]), &q))
}

// Factored as 4 linear terms to avoid catastrophic cancellation when circles are nearly tangent.
pub(crate) fn circle_circle(c1: P, r1: [f64; 2], c2: P, r2: [f64; 2], s: f64) -> XP {
    let e = sub(c2, c1);
    let d = norm(e);
    let u = mul(e, 1.0 / d);
    let (r1, r2) = (xlin(r1[0], r1[1]), xlin(r2[0], r2[1]));
    let (sum, dif, kd) = (xadd(&r1, &r2), xsub(&r1, &r2), kx(d));
    let along = xdiv(&xadd(&kx(d * d), &xmul(&dif, &sum)), &kx(2.0 * d));
    let q4 = xmul(&xmul(&xsub(&sum, &kd), &xadd(&sum, &kd)), &xmul(&xsub(&kd, &dif), &xadd(&kd, &dif)));
    let q = xsqrt(&xdiv(&q4, &kx(4.0 * d * d)));
    padd(&padd(&pk(c1), &pscale(&pk(u), &along)), &pscale(&pk([-u[1] * s, u[0] * s]), &q))
}

// Built with exact ops so lowering folds only constants; `rounded` flags any constant fold that rounded.
pub(crate) fn touch(c: &XP, r: &X, c2: &XP, r2: &X, s: f64) -> (XP, bool) {
    use exact::{padd, pdot, pscale, psub, xadd, xdiv, xmul, xsqrt, xsub};
    let pperp = |a: &XP| [xsub(&kx(0.0), &a[1]), a[0].clone()];
    let d = psub(c2, c);
    let dd = pdot(&d, &d);
    let del = xsub(r, r2);
    let len = xsqrt(&dd);
    let w = xsqrt(&xmul(&xsub(&len, &del), &xadd(&len, &del)));
    let n = pscale(&padd(&pscale(&d, &del), &pscale(&pperp(&d), &xmul(&kx(s), &w))), &xdiv(&kx(1.0), &dd));
    let p = padd(c, &pscale(&n, r));
    let (mut memo, mut rounded) = (HashMap::new(), false);
    let p = [lowered(&p[0], &mut memo, &mut rounded), lowered(&p[1], &mut memo, &mut rounded)];
    (p, rounded)
}

fn lowered(x: &X, memo: &mut HashMap<usize, X>, rounded: &mut bool) -> X {
    if let Some(y) = memo.get(&key(x)) {
        return y.clone();
    }
    let k = |x: &X| if let Ex::K(v) = **x { Some(v) } else { None };
    let y = match &**x {
        Ex::K(_) | Ex::Lin(..) => x.clone(),
        Ex::Bin(op, a, b) => {
            let (a, b) = (lowered(a, memo, rounded), lowered(b, memo, rounded));
            match (k(&a), k(&b)) {
                (Some(u), Some(v)) if ink_core::graph::undefined_bin(*op, u, v).is_none() => {
                    *rounded = true;
                    kx(ink_core::graph::bin_f64(*op, u, v))
                }
                _ => Arc::new(Ex::Bin(*op, a, b)),
            }
        }
        Ex::Sqrt(a) => {
            let a = lowered(a, memo, rounded);
            match k(&a) {
                Some(v) => {
                    *rounded = true;
                    kx(ink_core::graph::un_f64(UnOp::Sqrt, v))
                }
                _ => Arc::new(Ex::Sqrt(a)),
            }
        }
    };
    memo.insert(key(x), y.clone());
    y
}

pub(crate) fn nearer(f: impl Fn(f64) -> XP, p: P, t: f64) -> (XP, f64) {
    let (a, b) = (f(1.0), f(-1.0));
    let off = |x: &XP| norm(sub(at(x, t), p));
    if off(&a) <= off(&b) { (a, 1.0) } else { (b, -1.0) }
}

// Second-order slope form: f(t) = v + d*(t - m) + s*(t - m)^2, intersected with plain interval bounds.
#[derive(Clone, Copy)]
pub(crate) struct Sl {
    v: I,
    d: I,
    s: I,
    pub(crate) e: I,
    dt: I,
}

impl Sl {
    pub(crate) fn of(t: I) -> Sl {
        let m = I::point(t.mid());
        Sl { v: m, d: I::point(1.0), s: I::point(0.0), e: t, dt: ib(BinOp::Sub, t, m) }
    }

    fn slope(&self) -> I {
        ib(BinOp::Add, self.d, ib(BinOp::Mul, self.s, self.dt))
    }

    fn with(v: I, d: I, s: I, plain: I, dt: I) -> Sl {
        let sq = I::new(0.0, interval::mag(ib(BinOp::Mul, dt, dt)));
        let form = ib(BinOp::Add, ib(BinOp::Add, v, ib(BinOp::Mul, d, dt)), ib(BinOp::Mul, s, sq));
        Sl { v, d, s, e: interval::meet(plain, form), dt }
    }
}

impl Val for Sl {
    fn k(v: f64) -> Sl {
        let (p, z) = (I::point(v), I::point(0.0));
        Sl { v: p, d: z, s: z, e: p, dt: z }
    }
    fn bin(op: BinOp, a: Sl, b: Sl) -> Sl {
        use BinOp::{Add, Div, Mul, Sub};
        let dt = if a.dt.lo != 0.0 || a.dt.hi != 0.0 { a.dt } else { b.dt };
        let v = ib(op, a.v, b.v);
        let (d, s) = match op {
            Add | Sub => (ib(op, a.d, b.d), ib(op, a.s, b.s)),
            // (gh) second slope: g(m)*sh + h(m)*sg + G*H
            Mul => (ib(Add, ib(Mul, a.d, b.v), ib(Mul, a.v, b.d)), ib(Add, ib(Add, ib(Mul, a.v, b.s), ib(Mul, b.v, a.s)), ib(Mul, a.slope(), b.slope()))),
            // (g/h) second slope: ((sg - f(m)*sh)*h(m) - (g' - f*h')(m)*H) / (h(t)*h(m))
            Div => {
                let am = ib(Sub, a.d, ib(Mul, v, b.d));
                let num = ib(Sub, ib(Mul, ib(Sub, a.s, ib(Mul, v, b.s)), b.v), ib(Mul, am, b.slope()));
                (ib(Div, am, b.v), ib(Div, num, ib(Mul, b.e, b.v)))
            }
            _ => unreachable!("a curve's expression adds, subtracts, multiplies and divides"),
        };
        Sl::with(v, d, s, ib(op, a.e, b.e), dt)
    }
    fn sqrt(a: Sl) -> Sl {
        use BinOp::{Add, Div, Mul, Sub};
        let v = <I as Val>::sqrt(a.v);
        let plain = <I as Val>::sqrt(a.e);
        if !(v.lo > 0.0 && a.e.lo > 0.0) {
            return Sl::with(v, I::ENTIRE, I::ENTIRE, plain, a.dt);
        }
        // sqrt(g) second slope: (2*f(m)*sg - g'(m)*F) / (2*f(m)*(f(t) + f(m)))
        let two_f = ib(Mul, I::point(2.0), v);
        let sum = ib(Add, plain, v);
        let first = ib(Div, a.slope(), sum);
        let s = ib(Div, ib(Sub, ib(Mul, two_f, a.s), ib(Mul, a.d, first)), ib(Mul, two_f, sum));
        Sl::with(v, ib(Div, a.d, two_f), s, plain, a.dt)
    }
}

pub(crate) struct Tape {
    ops: Vec<Op>,
    roots: Vec<usize>,
}

enum Op {
    K(f64),
    Lin(f64, f64),
    Bin(BinOp, usize, usize),
    Sqrt(usize),
}

impl Tape {
    pub(crate) fn new(xs: &[X]) -> Tape {
        fn put(x: &X, ops: &mut Vec<Op>, at: &mut HashMap<usize, usize>) -> usize {
            if let Some(&i) = at.get(&key(x)) {
                return i;
            }
            let op = match &**x {
                Ex::K(v) => Op::K(*v),
                Ex::Lin(a, b) => Op::Lin(*a, *b),
                Ex::Bin(op, a, b) => {
                    let (a, b) = (put(a, ops, at), put(b, ops, at));
                    Op::Bin(*op, a, b)
                }
                Ex::Sqrt(a) => Op::Sqrt(put(a, ops, at)),
            };
            ops.push(op);
            at.insert(key(x), ops.len() - 1);
            ops.len() - 1
        }
        let (mut ops, mut at) = (Vec::new(), HashMap::new());
        let roots = xs.iter().map(|x| put(x, &mut ops, &mut at)).collect();
        Tape { ops, roots }
    }

    pub(crate) fn at<V: Val>(&self, t: V) -> Vec<V> {
        let mut v: Vec<V> = Vec::with_capacity(self.ops.len());
        for op in &self.ops {
            let x = match *op {
                Op::K(c) => V::k(c),
                Op::Lin(a, b) => V::bin(BinOp::Add, V::k(a), V::bin(BinOp::Mul, V::k(b), t)),
                Op::Bin(op, a, b) => V::bin(op, v[a], v[b]),
                Op::Sqrt(a) => V::sqrt(v[a]),
            };
            v.push(x);
        }
        self.roots.iter().map(|&r| v[r]).collect()
    }
}

pub(crate) fn reach(holds: impl Fn(I) -> bool, t0: f64, t1: f64) -> (f64, f64) {
    let part = |a: f64, b: f64| I::new(a.min(b), a.max(b));
    let (mut upto, mut fail) = (t0, t1);
    let mut todo = vec![(t0, t1)];
    while let Some((a, b)) = todo.pop() {
        if holds(part(a, b)) {
            upto = b;
            continue;
        }
        let m = 0.5 * (a + b);
        if m == a || m == b {
            return (upto, b);
        }
        if holds(I::point(m)) {
            todo.push((m, b));
            todo.push((a, m));
        } else {
            todo.clear();
            todo.push((a, m));
            fail = m;
        }
    }
    (upto, fail)
}

pub(crate) fn hull(f: impl Fn(I) -> I, a: f64, b: f64) -> Option<I> {
    let mut out: Option<I> = None;
    let mut todo = vec![(a, b)];
    while let Some((p, q)) = todo.pop() {
        let v = f(I::new(p, q));
        if v.lo.is_finite() && v.hi.is_finite() {
            out = Some(out.map_or(v, |o| I::new(o.lo.min(v.lo), o.hi.max(v.hi))));
            continue;
        }
        let mid = 0.5 * (p + q);
        let m = f(I::point(mid));
        if mid <= p || mid >= q || !(m.lo.is_finite() && m.hi.is_finite()) {
            return None;
        }
        todo.push((mid, q));
        todo.push((p, mid));
    }
    out
}

pub(crate) fn most(f: impl Fn(I) -> I, a: f64, b: f64) -> Option<f64> {
    hull(f, a, b).map(interval::mag)
}

pub(crate) fn bounds(p: &XP, a: f64, b: f64) -> [I; 2] {
    [0, 1].map(|k| hull(|t| p[k].at(Sl::of(t)).e, a, b).unwrap_or(I::ENTIRE))
}

impl Doc {
    pub(super) fn lower_ex(&mut self, x: &X, t: NodeId, memo: &mut HashMap<usize, NodeId>) -> NodeId {
        if let Some(&n) = memo.get(&key(x)) {
            return n;
        }
        let n = match &**x {
            Ex::K(v) => self.g.constant(*v),
            Ex::Lin(a, b) => self.ramp(*a, *b, t),
            Ex::Bin(op, a, b) => {
                let (a, b) = (self.lower_ex(a, t, memo), self.lower_ex(b, t, memo));
                self.g.bin(*op, a, b)
            }
            Ex::Sqrt(a) => {
                let a = self.lower_ex(a, t, memo);
                self.g.un(UnOp::Sqrt, a)
            }
        };
        memo.insert(key(x), n);
        n
    }
}
