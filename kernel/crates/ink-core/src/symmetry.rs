//! `turn_symmetry` gives the largest n such that f, as a function of reals, is
//! unchanged by a turn of 2 pi / n about z, up to `slack`: a fold mod(a, P) has P
//! a float within 1e-9 of 2 pi / m, so m folds miss the circle by |m P - 2 pi|
//! (about 1e-15 rad). A turn crossing atan2's seam costs another slack, so the
//! point moves at most 2 r slack along its circle. Only one fold is allowed: two
//! are each off by their own error, and what combines them may change by any
//! amount. Copies at float angles are not exactly symmetric in reals: order 1.

use crate::V3;
use crate::graph::{BinOp, Graph, Node, NodeId, UnOp, Var};
use crate::interval::{self, I};
use num_rational::BigRational as Q;
use std::collections::HashMap;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Order {
    Of(u64),
    Every,
}

impl Order {
    pub fn gcd(self, o: Order) -> Order {
        match (self, o) {
            (Order::Every, o) | (o, Order::Every) => o,
            (Order::Of(mut a), Order::Of(mut b)) => {
                while b != 0 {
                    (a, b) = (b, a % b);
                }
                Order::Of(a)
            }
        }
    }
}

const NONE: Order = Order::Of(1);

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Symmetry {
    pub order: Order,
    pub slack: f64,
    /// A caller covers the turns of the order by ranging a shift added to it.
    pub fold: Option<NodeId>,
}

pub fn turn_symmetry(g: &Graph, root: NodeId) -> Symmetry {
    let mut a = Analysis::new(g, [0.0; 2], None);
    for id in value_nodes(g, root) {
        let c = a.classify(id);
        a.class.insert(id, c);
    }
    let order = match a.class[&root] {
        // Two folds are each off by their own error after a turn, and what combines
        // them may change by any amount.
        Class::Inv(_) if a.folds.len() > 1 => NONE,
        Class::Inv(o) => o,
        _ => NONE,
    };
    let fold = match a.folds[..] {
        [(angle, _)] if order != NONE => Some(angle),
        _ => None,
    };
    Symmetry { order, slack: if order == NONE { 0.0 } else { a.slack }, fold }
}

#[derive(Clone, Debug)]
pub struct Carried {
    pub invariant: std::collections::HashSet<NodeId>,
    pub coupling: Option<Coupling>,
}

#[derive(Clone, Debug)]
pub struct Coupling {
    pub k: I,
    pub drives: Vec<(NodeId, I)>,
    pub seam: f64,
}

pub fn carried(g: &Graph, root: NodeId, centre: [f64; 2], drive: Option<Var>) -> Carried {
    let mut a = Analysis::new(g, centre, drive);
    let ids = value_nodes(g, root);
    for &id in &ids {
        let c = a.classify(id);
        a.class.insert(id, c);
    }
    let invariant = ids.into_iter().filter(|id| matches!(a.class[id], Class::Inv(Order::Every)) && g.depends_on(*id, |v| matches!(v, Var::X | Var::Y))).collect();
    Carried { invariant, coupling: a.coupling.map(|c| c.1) }
}

pub fn centres(g: &Graph, root: NodeId) -> [Vec<f64>; 2] {
    let mut out = [vec![0.0], vec![0.0]];
    for id in value_nodes(g, root) {
        if let Some((i, c)) = about(g, id) {
            out[i].push(c);
        }
    }
    for c in &mut out {
        c.sort_by(f64::total_cmp);
        c.dedup();
    }
    out
}

fn about(g: &Graph, id: NodeId) -> Option<(usize, f64)> {
    let axis = |v: NodeId| match g.nodes[v as usize] {
        Node::Var(Var::X) => Some(0),
        Node::Var(Var::Y) => Some(1),
        _ => None,
    };
    match g.nodes[id as usize] {
        Node::Bin(BinOp::Sub, v, c) => Some((axis(v)?, g.as_const(c)?)),
        Node::Bin(BinOp::Add, u, v) => match (axis(u), axis(v)) {
            (Some(i), _) => Some((i, -g.as_const(v)?)),
            (_, Some(i)) => Some((i, -g.as_const(u)?)),
            _ => None,
        },
        _ => None,
    }
}

fn value_children(n: Node) -> ([NodeId; 3], usize) {
    match n {
        Node::Tag(_, a) | Node::Lipschitz(a, ..) | Node::Deriv(a, ..) | Node::Read(_, _, a, _) | Node::Real(a) => ([a, 0, 0], 1),
        Node::Frame(_) => ([0; 3], 0),
        n => n.children(),
    }
}

fn value_nodes(g: &Graph, root: NodeId) -> Vec<NodeId> {
    let mut seen = std::collections::HashSet::new();
    let mut stack = vec![root];
    while let Some(n) = stack.pop() {
        if seen.insert(n) {
            let node = g.nodes[n as usize];
            let (ch, k) = value_children(node);
            stack.extend(&ch[..k]);
            if let Node::CornerReach(ci, _, _, at) = node {
                let (a, b) = g.corners[ci as usize];
                stack.extend([a, b]);
                if let Node::Frame(fc) = g.nodes[at as usize] {
                    stack.extend(fc);
                }
            }
        }
    }
    let mut out: Vec<NodeId> = seen.into_iter().collect();
    out.sort_unstable();
    out
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum Factor {
    Num(u64, bool),
    Node(NodeId, bool),
    Pi180(bool),
}

#[derive(Clone, Debug, PartialEq, Eq)]
struct Coef {
    neg: bool,
    factors: Vec<Factor>,
}

impl Coef {
    fn one() -> Coef {
        Coef { neg: false, factors: Vec::new() }
    }
    fn negated(&self) -> Coef {
        Coef { neg: !self.neg, factors: self.factors.clone() }
    }
}

#[derive(Clone, Debug, PartialEq)]
struct Lin {
    a: Option<Coef>,
    b: Option<Coef>,
    order: Order,
}

fn neg_coef(c: &Option<Coef>) -> Option<Coef> {
    c.as_ref().map(Coef::negated)
}

impl Lin {
    fn negated(&self) -> Lin {
        Lin { a: neg_coef(&self.a), b: neg_coef(&self.b), order: self.order }
    }
    fn scale(self, neg: bool, fs: &[Factor], order: Order) -> Lin {
        let s = |c: Option<Coef>| {
            c.map(|mut c| {
                c.neg ^= neg;
                c.factors.extend_from_slice(fs);
                c.factors.sort_unstable();
                c
            })
        };
        Lin { a: s(self.a), b: s(self.b), order: self.order.gcd(order) }
    }
    /// Either way u^2 + v^2 = (A^2 + B^2)(x^2 + y^2), and atan2 v u moves by the
    /// turn's angle.
    fn pairs(&self, v: &Lin) -> bool {
        (self.a.is_some() || self.b.is_some()) && ((v.a == neg_coef(&self.b) && v.b == self.a) || (v.a == self.b && v.b == neg_coef(&self.a)))
    }
}

fn combine_inv<'a>(items: impl IntoIterator<Item = &'a Class>) -> Option<Class> {
    let (mut all, mut drive) = (Order::Every, false);
    for c in items {
        match c {
            Class::Inv(p) => all = all.gcd(*p),
            Class::Drive => drive = true,
            _ => return None,
        }
    }
    Some(match all {
        Order::Every if drive => Class::Drive,
        _ if drive => Class::Inv(NONE),
        o => Class::Inv(o),
    })
}

#[derive(Clone, Debug)]
enum Class {
    Inv(Order),
    Lin(Lin),
    Squares(Order, Vec<(bool, Lin)>),
    Phase(Phase),
    Raw,
    Drive,
}

/// `exact`: k exactly, where it is q (180 / pi)^e: a whole turn of an angle read
/// in degrees moves it by exactly 360 q.
#[derive(Clone, Debug)]
struct Phase {
    k: I,
    drives: Vec<(NodeId, I)>,
    order: Order,
    fixed: bool,
    exact: Option<(Q, i8)>,
}

fn by(q: f64, e: i8) -> Option<(Q, i8)> {
    Q::from_float(q).map(|q| (q, e))
}

impl Phase {
    fn scaled(self, c: I, exact: Option<(Q, i8)>) -> Phase {
        let m = |x: I| interval::mul_o(x, c);
        let exact = match (self.exact, exact) {
            (Some((q, e)), Some((r, f))) => e.checked_add(f).map(|e| (q * r, e)).filter(|(q, _)| q.numer().bits().max(q.denom().bits()) <= 256),
            _ => None,
        };
        Phase { k: m(self.k), drives: self.drives.into_iter().map(|(s, ks)| (s, m(ks))).collect(), exact, ..self }
    }

    fn plus(mut self, s: NodeId, c: I) -> Phase {
        match self.drives.iter_mut().find(|d| d.0 == s) {
            Some(d) => d.1 = interval::add_o(d.1, c),
            None => self.drives.push((s, c)),
        }
        self
    }

    fn angle(&self) -> bool {
        self.drives.is_empty() && self.k.lo == self.k.hi && self.k.lo.abs() == 1.0
    }
}

struct Analysis<'g> {
    g: &'g Graph,
    class: HashMap<NodeId, Class>,
    slack: f64,
    folds: Vec<(NodeId, u64)>,
    centre: [f64; 2],
    drive: Option<Var>,
    coupling: Option<(NodeId, Coupling)>,
}

impl Analysis<'_> {
    fn new(g: &Graph, centre: [f64; 2], drive: Option<Var>) -> Analysis<'_> {
        Analysis { g, class: HashMap::new(), slack: 0.0, folds: Vec::new(), centre, drive, coupling: None }
    }

    fn classify(&mut self, id: NodeId) -> Class {
        let node = self.g.nodes[id as usize];
        let form = |i: usize| Class::Lin(Lin { a: (i == 0).then(Coef::one), b: (i == 1).then(Coef::one), order: Order::Every });
        match node {
            Node::Var(Var::X) => return if self.centre[0] == 0.0 { form(0) } else { Class::Raw },
            Node::Var(Var::Y) => return if self.centre[1] == 0.0 { form(1) } else { Class::Raw },
            Node::Var(v) if Some(v) == self.drive => return Class::Drive,
            Node::Const(_) | Node::Var(_) | Node::Frame(_) | Node::Within(..) => return Class::Inv(Order::Every),
            Node::Tag(..) | Node::Lipschitz(..) | Node::Deriv(..) | Node::Read(..) | Node::Real(..) => {
                return self.class[&value_children(node).0[0]].clone();
            }
            Node::CornerReach(ci, r, guard, at) => {
                // Exact ball-clearance is an isometry invariant: with the frame's coordinates
                // invariant, or (fx, fy) turning as a pair and fz invariant, the corner test
                // keeps the gcd order.
                let Node::Frame([fx, fy, fz]) = self.g.nodes[at as usize] else { return Class::Raw };
                if let (Class::Inv(_), Class::Inv(_), Class::Inv(_)) = (&self.class[&fx], &self.class[&fy], &self.class[&fz]) {
                    return combine_inv([&self.class[&r], &self.class[&guard], &self.class[&fx], &self.class[&fy], &self.class[&fz]]).unwrap_or(Class::Raw);
                }
                if let (Class::Lin(lx), Class::Lin(ly), Class::Inv(oz)) = (&self.class[&fx], &self.class[&fy], &self.class[&fz])
                    && lx.pairs(ly)
                {
                    let (a, b) = self.g.corners[ci as usize];
                    let (ca, cb) = if self.centre == [0.0, 0.0] {
                        (self.class[&a].clone(), self.class[&b].clone())
                    } else {
                        let sa = turn_symmetry(self.g, a);
                        let sb = turn_symmetry(self.g, b);
                        if sa.slack != 0.0 || sb.slack != 0.0 {
                            return Class::Raw;
                        }
                        (Class::Inv(sa.order), Class::Inv(sb.order))
                    };
                    let (olx, oly, ooz) = (Class::Inv(lx.order), Class::Inv(ly.order), Class::Inv(*oz));
                    return combine_inv([&ca, &cb, &self.class[&r], &self.class[&guard], &olx, &oly, &ooz]).unwrap_or(Class::Raw);
                }
                return Class::Raw;
            }
            _ => {}
        }
        if let Some((i, c)) = about(self.g, id)
            && c == self.centre[i]
        {
            return form(i);
        }
        let (ch, k) = value_children(node);
        if let Some(c) = combine_inv(ch[..k].iter().map(|c| &self.class[c])) {
            return c;
        }
        let class = |n: NodeId| self.class[&n].clone();
        match node {
            Node::Un(op, a) => match (op, class(a)) {
                (UnOp::Neg, c @ (Class::Lin(_) | Class::Squares(..) | Class::Phase(_))) => negate(c),
                (UnOp::Square, Class::Lin(l)) => Class::Squares(Order::Every, vec![(false, l)]),
                // A half turn negates a form; its size it keeps.
                (UnOp::Abs, Class::Lin(l)) => Class::Inv(Order::Of(2).gcd(l.order)),
                (UnOp::Cos | UnOp::Sin, Class::Phase(p)) => self.periodic(a, p),
                (UnOp::Rad | UnOp::Deg, Class::Lin(l)) => Class::Lin(l.scale(false, &[Factor::Pi180(op == UnOp::Deg)], Order::Every)),
                (UnOp::Rad, Class::Phase(p)) => Class::Phase(p.scaled(interval::RAD, by(1.0, -1))),
                (UnOp::Deg, Class::Phase(p)) => Class::Phase(p.scaled(interval::DEG, by(1.0, 1))),
                _ => Class::Inv(NONE),
            },
            Node::Bin(op, a, b) => self.bin(op, a, b),
            _ => Class::Inv(NONE),
        }
    }

    fn bin(&mut self, op: BinOp, a: NodeId, b: NodeId) -> Class {
        let (ca, cb) = (self.class[&a].clone(), self.class[&b].clone());
        let constant = |n: NodeId| self.g.as_const(n).map(I::point);
        match op {
            BinOp::Add | BinOp::Sub => {
                if op == BinOp::Sub
                    && let Some(c) = self.fold(a, b)
                {
                    return c;
                }
                let sign = I::point(if op == BinOp::Sub { -1.0 } else { 1.0 });
                match (ca, cb) {
                    (Class::Phase(p), Class::Drive) => Class::Phase(p.plus(b, sign)),
                    (Class::Drive, Class::Phase(q)) => Class::Phase(q.scaled(sign, by(sign.lo, 0)).plus(a, I::point(1.0))),
                    (ca, cb) => add(ca, if op == BinOp::Sub { negate(cb) } else { cb }),
                }
            }
            BinOp::Mul => match (ca, cb) {
                (Class::Lin(l), Class::Lin(_)) if a == b => Class::Squares(Order::Every, vec![(false, l)]),
                // Two forms a half turn negates both of: their product it keeps.
                (Class::Lin(l), Class::Lin(m)) => Class::Inv(Order::Of(2).gcd(l.order).gcd(m.order)),
                (Class::Lin(l), Class::Inv(o)) => self.scaled(l, b, o, false),
                (Class::Inv(o), Class::Lin(l)) => self.scaled(l, a, o, false),
                (Class::Phase(p), Class::Inv(_)) if constant(b).is_some() => Class::Phase(p.scaled(constant(b).unwrap(), by(constant(b).unwrap().lo, 0))),
                (Class::Inv(_), Class::Phase(p)) if constant(a).is_some() => Class::Phase(p.scaled(constant(a).unwrap(), by(constant(a).unwrap().lo, 0))),
                _ => Class::Inv(NONE),
            },
            BinOp::Div => match (ca, cb) {
                (Class::Lin(l), Class::Inv(o)) => self.scaled(l, b, o, true),
                (Class::Phase(p), Class::Inv(_)) => match constant(b) {
                    Some(c) if c.lo != 0.0 => Class::Phase(p.scaled(interval::bin(BinOp::Div, I::point(1.0), c).0, by(c.lo, 0).map(|(q, e)| (q.recip(), e)))),
                    _ => Class::Inv(NONE),
                },
                _ => Class::Inv(NONE),
            },
            BinOp::Atan2 => match (ca, cb) {
                (Class::Lin(v), Class::Lin(u)) if u.pairs(&v) => {
                    let with = v.a == neg_coef(&u.b) && v.b == u.a;
                    let fixed = [&u.a, &u.b]
                        .into_iter()
                        .flatten()
                        .all(|c| c.factors.iter().all(|f| matches!(f, Factor::Num(x, _) if f64::from_bits(*x) != 0.0) || matches!(f, Factor::Pi180(_))));
                    let k = if with { 1.0 } else { -1.0 };
                    Class::Phase(Phase { k: I::point(k), drives: Vec::new(), order: u.order.gcd(v.order), fixed, exact: by(k, 0) })
                }
                _ => Class::Inv(NONE),
            },
            _ => Class::Inv(NONE),
        }
    }

    fn periodic(&mut self, arg: NodeId, p: Phase) -> Class {
        // A turn by 2 pi / |n| moves n angles by a whole turn, which sine and cosine do
        // not see. Exactly n, as written: a float n is that number.
        if p.drives.is_empty() {
            let n = p.k.lo;
            return match p.k.lo == p.k.hi && n != 0.0 && n.fract() == 0.0 && n.abs() < 1e9 {
                true => Class::Inv(Order::Of(n.abs() as u64).gcd(p.order)),
                false => Class::Inv(NONE),
            };
        }
        let n = p.k.mid().round();
        let off = (p.k.lo - n).abs().max((p.k.hi - n).abs());
        if !p.fixed || p.order != Order::Every || n == 0.0 || !(off <= 1e-9) || !p.drives.iter().all(|d| d.1.is_finite()) {
            return Class::Inv(NONE);
        }
        match &self.coupling {
            None => {
                let seam = interval::mul_up(std::f64::consts::TAU.next_up(), off);
                self.coupling = Some((arg, Coupling { k: p.k, drives: p.drives, seam }));
                Class::Inv(Order::Every)
            }
            Some((a, _)) if *a == arg => Class::Inv(Order::Every),
            _ => Class::Inv(NONE),
        }
    }

    fn scaled(&self, l: Lin, k: NodeId, order: Order, recip: bool) -> Class {
        let mut neg = false;
        let mut fs = Vec::new();
        self.factors(k, recip, &mut neg, &mut fs);
        Class::Lin(l.scale(neg, &fs, order))
    }

    /// A product of constants and params alone is its f64 value, which reordering
    /// its factors can change (one order underflows to 0): one factor, equal only to
    /// itself.
    fn factors(&self, k: NodeId, recip: bool, neg: &mut bool, out: &mut Vec<Factor>) {
        match self.g.nodes[k as usize] {
            Node::Const(v) => {
                *neg ^= v < 0.0;
                if v.abs() != 1.0 {
                    out.push(Factor::Num(v.abs().to_bits(), recip));
                }
            }
            Node::Un(UnOp::Neg, a) => {
                *neg ^= true;
                self.factors(a, recip, neg, out);
            }
            Node::Bin(BinOp::Mul, a, b) if !recip && !self.g.fixed_scalar(k) => {
                self.factors(a, false, neg, out);
                self.factors(b, false, neg, out);
            }
            _ => out.push(Factor::Node(k, recip)),
        }
    }

    fn fold(&mut self, a: NodeId, m: NodeId) -> Option<Class> {
        let p = match &self.class[&a] {
            Class::Phase(p) if p.drives.is_empty() => p.clone(),
            _ => return None,
        };
        let o = p.order;
        let n = &self.g.nodes;
        let unit = |d: NodeId| match n[d as usize] {
            _ if d == a => true,
            Node::Bin(BinOp::Add, u, v) => (u == a && self.g.as_const(v).is_some()) || (v == a && self.g.as_const(u).is_some()),
            Node::Bin(BinOp::Sub, u, c) => u == a && self.g.as_const(c).is_some(),
            _ => false,
        };
        let pitch = match n[m as usize] {
            Node::Un(UnOp::Floor, d) if unit(d) => Some(1.0),
            Node::Bin(BinOp::Mul, m1, m2) => [(m1, m2), (m2, m1)].into_iter().find_map(|(p, f)| {
                let Node::Un(UnOp::Floor, d) = n[f as usize] else { return None };
                matches!(n[d as usize], Node::Bin(BinOp::Div, a2, p2) if a2 == a && p2 == p).then_some(())?;
                self.g.as_const(p)
            }),
            _ => None,
        }?;
        if let (Some((q, 1)), Some(pq)) = (&p.exact, Q::from_float(pitch.abs()))
            && pq != Q::from_integer(0.into())
        {
            let turns = q * Q::from_integer(360.into()) / pq;
            let turns = if turns < Q::from_integer(0.into()) { -turns } else { turns };
            let whole = turns.is_integer() && turns >= Q::from_integer(1.into()) && turns.numer().bits() < 52;
            return whole.then(|| Class::Inv(Order::Of(turns.to_integer().try_into().expect("under 2^52")).gcd(o)));
        }
        if !p.angle() {
            return None;
        }
        let p = pitch.abs();
        let turns = (std::f64::consts::TAU / p).round();
        if !(turns >= 1.0 && turns < 2f64.powi(52)) {
            return None;
        }
        // |n P - 2 pi|, rounded up: n P rounds by at most half an ulp of 2 pi, TAU is
        // within half of one, and their difference is exact.
        let off = (turns * p - std::f64::consts::TAU).abs() + 2.0 * f64::EPSILON * std::f64::consts::TAU;
        if off > 1e-9 {
            return None;
        }
        self.slack = self.slack.max(off);
        if !self.folds.contains(&(a, p.to_bits())) {
            self.folds.push((a, p.to_bits()));
        }
        Some(Class::Inv(Order::Of(turns as u64).gcd(o)))
    }
}

fn negate(c: Class) -> Class {
    match c {
        Class::Lin(l) => Class::Lin(l.negated()),
        Class::Squares(o, t) => Class::Squares(o, t.into_iter().map(|(s, l)| (!s, l)).collect()),
        Class::Phase(p) => Class::Phase(p.scaled(I::point(-1.0), by(-1.0, 0))),
        c => c,
    }
}

fn add(a: Class, b: Class) -> Class {
    match (a, b) {
        (Class::Lin(p), Class::Lin(q)) => {
            // Coefficients are not added: one side's, where the other has none.
            let slot = |x: Option<Coef>, y: Option<Coef>| match (x, y) {
                (Some(_), Some(_)) => Err(()),
                (x, y) => Ok(x.or(y)),
            };
            match (slot(p.a, q.a), slot(p.b, q.b)) {
                (Ok(a), Ok(b)) => Class::Lin(Lin { a, b, order: p.order.gcd(q.order) }),
                _ => Class::Inv(NONE),
            }
        }
        (Class::Phase(q), Class::Inv(p)) | (Class::Inv(p), Class::Phase(q)) => Class::Phase(Phase { order: q.order.gcd(p), ..q }),
        (Class::Squares(o, t), Class::Inv(p)) | (Class::Inv(p), Class::Squares(o, t)) => squares(o.gcd(p), t),
        (Class::Squares(o, mut t), Class::Squares(p, u)) => {
            t.extend(u);
            squares(o.gcd(p), t)
        }
        _ => Class::Inv(NONE),
    }
}

fn squares(mut order: Order, terms: Vec<(bool, Lin)>) -> Class {
    let mut left: Vec<(bool, Lin)> = Vec::new();
    for (s, l) in terms {
        match left.iter().position(|(s2, l2)| *s2 == s && l2.pairs(&l)) {
            Some(i) => {
                let (_, l2) = left.swap_remove(i);
                order = order.gcd(l.order).gcd(l2.order);
            }
            None => left.push((s, l)),
        }
    }
    if left.is_empty() { Class::Inv(order) } else { Class::Squares(order, left) }
}

pub fn own_axis(g: &mut Graph, f: NodeId, axis: usize) -> Option<(V3, Symmetry)> {
    let [x, y, z] = [Var::X, Var::Y, Var::Z].map(|k| g.var(k));
    let onto_z = match axis {
        0 => [(Var::X, z), (Var::Y, x), (Var::Z, y)],
        1 => [(Var::X, y), (Var::Y, z), (Var::Z, x)],
        _ => [(Var::X, x), (Var::Y, y), (Var::Z, z)],
    };
    let h = if axis == 2 { f } else { g.subst(f, &onto_z) };
    let moved = |g: &Graph, v: NodeId| -> Option<Option<(NodeId, f64)>> {
        let mut found: Option<(NodeId, f64)> = None;
        let mut bare = false;
        for n in g.reachable(&[h]) {
            let (c, m) = g.nodes[n as usize].children();
            if !c[..m].contains(&v) {
                continue;
            }
            let by = match g.nodes[n as usize] {
                Node::Bin(BinOp::Sub, a, b) if a == v && b != v => g.constant_value(b),
                Node::Bin(BinOp::Add, a, b) if a == v && b != v => g.constant_value(b).map(|c| -c),
                Node::Bin(BinOp::Add, a, b) if b == v && a != v => g.constant_value(a).map(|c| -c),
                _ => None,
            };
            match by {
                Some(c) if found.is_none_or(|f| f.0 == n) => found = Some((n, c)),
                Some(_) => return None,
                None => bare = true,
            }
        }
        match (found, bare) {
            (Some(_), true) => None,
            (found, _) => Some(found),
        }
    };
    let (mx, my) = (moved(g, x)?, moved(g, y)?);
    let map: std::collections::HashMap<NodeId, NodeId> = mx.iter().map(|m| (m.0, x)).chain(my.iter().map(|m| (m.0, y))).collect();
    let about = if map.is_empty() { h } else { g.replace(h, &map) };
    let (a, b) = (mx.map_or(0.0, |m| m.1), my.map_or(0.0, |m| m.1));
    let mut at = [0.0; 3];
    at[(axis + 1) % 3] = a;
    at[(axis + 2) % 3] = b;
    Some((at, turn_symmetry(g, about)))
}

pub struct Nearly {
    pub at: V3,
    pub symmetry: Symmetry,
    pub core: NodeId,
    pub added: Option<NodeId>,
    pub cut: Option<NodeId>,
}

pub fn nearly_about(g: &mut Graph, f: NodeId, axis: usize) -> Option<Nearly> {
    fn peel(g: &Graph, mut n: NodeId) -> NodeId {
        while let Node::Tag(_, a) = g.nodes[n as usize] {
            n = a;
        }
        n
    }
    fn flatten(g: &Graph, op: BinOp, n: NodeId, out: &mut Vec<NodeId>) {
        match g.nodes[peel(g, n) as usize] {
            Node::Bin(o, a, b) if o == op => {
                flatten(g, op, a, out);
                flatten(g, op, b, out);
            }
            _ => out.push(n),
        }
    }
    let shown = |s: &Symmetry| s.order != NONE;
    let mut operands = Vec::new();
    flatten(g, BinOp::Max, f, &mut operands);
    let cut = |n: NodeId| match g.nodes[peel(g, n) as usize] {
        Node::Un(UnOp::Neg, c) => Some(c),
        _ => None,
    };
    let cuts: Vec<NodeId> = operands.iter().filter_map(|&n| cut(n)).collect();
    let kept: Vec<NodeId> = operands.iter().copied().filter(|&n| cut(n).is_none()).collect();
    let base = match kept.as_slice() {
        [] => return None,
        [one] => *one,
        _ if cuts.is_empty() => f,
        [first, rest @ ..] => rest.iter().fold(*first, |m, &n| g.max(m, n)),
    };
    let mut cut_solids = Vec::new();
    cuts.iter().for_each(|&c| flatten(g, BinOp::Min, c, &mut cut_solids));
    let mut solids = Vec::new();
    flatten(g, BinOp::Min, base, &mut solids);
    let seed = (0..solids.len()).find(|&i| own_axis(g, solids[i], axis).is_some_and(|(_, s)| shown(&s)))?;
    let (mut at, mut symmetry) = own_axis(g, solids[seed], axis)?;
    let mut core = solids[seed];
    let mut added: Option<NodeId> = None;
    for (i, &s) in solids.iter().enumerate() {
        if i == seed {
            continue;
        }
        let with = g.min(core, s);
        match own_axis(g, with, axis) {
            Some((a, sym)) if a == at && shown(&sym) => (core, symmetry) = (with, sym),
            _ => added = Some(added.map_or(s, |p| g.min(p, s))),
        }
    }
    let mut cut: Option<NodeId> = None;
    for &c in &cut_solids {
        let out = g.neg(c);
        let with = g.max(core, out);
        match own_axis(g, with, axis) {
            Some((a, sym)) if a == at && shown(&sym) => (core, symmetry) = (with, sym),
            _ => cut = Some(cut.map_or(c, |u| g.min(u, c))),
        }
    }
    at = own_axis(g, core, axis)?.0;
    let added = added.map(|p| {
        let out = g.neg(core);
        g.max(p, out)
    });
    let cut = cut.map(|u| {
        let whole = added.map_or(core, |p| g.min(core, p));
        g.max(whole, u)
    });
    Some(Nearly { at, symmetry, core, added, cut })
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::{PI, TAU};

    fn xy(g: &mut Graph) -> (NodeId, NodeId) {
        (g.var(Var::X), g.var(Var::Y))
    }

    fn len2(g: &mut Graph, u: NodeId, v: NodeId) -> NodeId {
        let (u2, v2) = (g.un(UnOp::Square, u), g.un(UnOp::Square, v));
        let s = g.add(u2, v2);
        g.un(UnOp::Sqrt, s)
    }

    fn modulo(g: &mut Graph, a: NodeId, m: NodeId) -> NodeId {
        let d = g.bin(BinOp::Div, a, m);
        let f = g.un(UnOp::Floor, d);
        let k = g.mul(m, f);
        g.sub(a, k)
    }

    fn polar_subst(g: &mut Graph, f: NodeId, a: NodeId) -> NodeId {
        let (x, y) = xy(g);
        let r = len2(g, x, y);
        let (c, s) = (g.un(UnOp::Cos, a), g.un(UnOp::Sin, a));
        let (rx, ry) = (g.mul(r, c), g.mul(r, s));
        g.subst(f, &[(Var::X, rx), (Var::Y, ry)])
    }

    fn rotate_z(g: &mut Graph, rad: f64) -> (NodeId, NodeId) {
        let (x, y) = xy(g);
        let (c, s) = (g.constant(rad.cos()), g.constant(rad.sin()));
        let (cx, sy, cy, sx) = (g.mul(c, x), g.mul(s, y), g.mul(c, y), g.mul(s, x));
        (g.add(cx, sy), g.sub(cy, sx))
    }

    fn repeat_polar(g: &mut Graph, f: NodeId, n: f64) -> NodeId {
        let (x, y) = xy(g);
        let p = g.constant(2.0 * PI / n);
        let half = g.constant(0.5 * (2.0 * PI / n));
        let at = g.bin(BinOp::Atan2, y, x);
        let shifted = g.add(at, half);
        let m = modulo(g, shifted, p);
        let a = g.sub(m, half);
        polar_subst(g, f, a)
    }

    fn repeat_polar_deg(g: &mut Graph, f: NodeId, n: f64, pitch: Option<f64>) -> NodeId {
        let (x, y) = xy(g);
        let at = g.bin(BinOp::Atan2, y, x);
        let deg = g.un(UnOp::Deg, at);
        let wedge = match pitch {
            None => {
                let (k, full, half) = (g.constant(n), g.constant(360.0), g.constant(0.5));
                let kd = g.mul(k, deg);
                let s = g.bin(BinOp::Div, kd, full);
                let sh = g.add(s, half);
                let near = g.un(UnOp::Floor, sh);
                let u = g.sub(s, near);
                let uf = g.mul(full, u);
                g.bin(BinOp::Div, uf, k)
            }
            Some(p) => {
                let (pc, half) = (g.constant(p), g.constant(0.5 * p));
                let shifted = g.add(deg, half);
                let m = modulo(g, shifted, pc);
                g.sub(m, half)
            }
        };
        let a = g.un(UnOp::Rad, wedge);
        polar_subst(g, f, a)
    }

    #[test]
    fn a_fold_counted_in_copies_through_degrees_is_exact() {
        let mut g = Graph::new();
        let t = tooth(&mut g);
        for n in [1.0, 2.0, 7.0, 12.0, 45.0, 360.0, 1001.0] {
            let f = repeat_polar_deg(&mut g, t, n, None);
            assert_eq!(turn_symmetry(&g, f), Symmetry { order: Order::Of(n as u64), slack: 0.0, fold: None }, "{n}");
        }
        let (twelve, eight) = (repeat_polar_deg(&mut g, t, 12.0, None), repeat_polar_deg(&mut g, t, 8.0, None));
        let both = g.min(twelve, eight);
        assert_eq!(turn_symmetry(&g, both), Symmetry { order: Order::Of(4), slack: 0.0, fold: None });
        let radians = repeat_polar(&mut g, t, 6.0);
        let mixed = g.min(twelve, radians);
        let m = turn_symmetry(&g, mixed);
        assert!(m.order == Order::Of(6) && m.slack > 0.0 && m.slack < 1e-13, "{m:?}");
        let odd = repeat_polar_deg(&mut g, t, 7.5, None);
        assert_eq!(order(&g, odd), Order::Of(1));
        let thirty = repeat_polar_deg(&mut g, t, 12.0, Some(30.0));
        assert_eq!(turn_symmetry(&g, thirty), Symmetry { order: Order::Of(12), slack: 0.0, fold: None });
        for pitch in [360.0 / 7.0, 359.9] {
            let f = repeat_polar_deg(&mut g, t, 1.0, Some(pitch));
            assert_eq!(order(&g, f), Order::Of(1), "{pitch}");
        }
    }

    fn tooth(g: &mut Graph) -> NodeId {
        let (x, y) = xy(g);
        let five = g.constant(5.0);
        let dx = g.sub(x, five);
        let (ax, ay) = (g.un(UnOp::Abs, dx), g.un(UnOp::Abs, y));
        let (one, half) = (g.constant(1.0), g.constant(0.5));
        let (qx, qy) = (g.sub(ax, one), g.sub(ay, half));
        g.max(qx, qy)
    }

    fn order(g: &Graph, f: NodeId) -> Order {
        turn_symmetry(g, f).order
    }

    #[test]
    fn a_centred_box_keeps_a_half_turn() {
        let mut g = Graph::new();
        let (x, y) = xy(&mut g);
        let z = g.var(Var::Z);
        let (ax, ay, az) = (g.un(UnOp::Abs, x), g.un(UnOp::Abs, y), g.un(UnOp::Abs, z));
        let (a, b, c) = (g.constant(200.0), g.constant(150.0), g.constant(100.0));
        let (qx, qy, qz) = (g.sub(ax, a), g.sub(ay, b), g.sub(az, c));
        let m = g.max(qx, qy);
        let bx = g.max(m, qz);
        assert_eq!(order(&g, bx), Order::Of(2));
        let (u, v) = rotate_z(&mut g, 17f64.to_radians());
        let turned = g.subst(bx, &[(Var::X, u), (Var::Y, v)]);
        assert_eq!(order(&g, turned), Order::Of(2));
        let xy_ = g.mul(x, y);
        assert_eq!(order(&g, xy_), Order::Of(2));
        let one = g.constant(1.0);
        let moved = g.sub(x, one);
        let off = g.subst(bx, &[(Var::X, moved)]);
        assert_eq!(order(&g, off), Order::Of(1));
        let lone = tooth(&mut g);
        assert_eq!(order(&g, lone), Order::Of(1));
        let t = tooth(&mut g);
        let three = repeat_polar(&mut g, t, 3.0);
        let both = g.min(bx, three);
        assert_eq!(order(&g, both), Order::Of(1));
    }

    #[test]
    fn round_fields_keep_every_turn() {
        let mut g = Graph::new();
        let (x, y) = xy(&mut g);
        let z = g.var(Var::Z);
        let r = len2(&mut g, x, y);
        let three = g.constant(3.0);
        let dr = g.sub(r, three);
        let dz = g.un(UnOp::Abs, z);
        let cyl = g.bin(BinOp::Emax, dr, dz);
        assert_eq!(order(&g, cyl), Order::Every);
        let (u, v) = rotate_z(&mut g, PI / 6.0);
        let nu = g.neg(u);
        let turned = g.subst(cyl, &[(Var::X, nu), (Var::Y, v)]);
        assert_eq!(order(&g, turned), Order::Every);
        let moved = g.sub(x, three);
        let off = g.subst(cyl, &[(Var::X, moved)]);
        assert_eq!(order(&g, off), Order::Of(1));
        let squashed = g.mul(three, x);
        let oval = g.subst(cyl, &[(Var::X, squashed)]);
        assert_eq!(order(&g, oval), Order::Of(1));
        assert_eq!(order(&g, x), Order::Of(1));
        let two = g.constant(2.0);
        let flat = g.sub(x, two);
        let d = g.max(cyl, flat);
        assert_eq!(order(&g, d), Order::Of(1));
    }

    #[test]
    fn a_ring_written_by_its_tooth_count_keeps_a_tooth_of_turn() {
        let mut g = Graph::new();
        let ring = |g: &mut Graph, n: f64| {
            let (x, y) = xy(g);
            let (at, turn, n) = (g.bin(BinOp::Atan2, y, x), g.constant(0.1), g.constant(n));
            let a = g.sub(at, turn);
            let phase = g.mul(n, a);
            let (c, s) = (g.un(UnOp::Cos, phase), g.un(UnOp::Sin, phase));
            let wave = g.bin(BinOp::Atan2, c, s);
            let (r, five) = (len2(g, x, y), g.constant(5.0));
            let d = g.sub(r, five);
            g.sub(d, wave)
        };
        let (twenty, back, half) = (ring(&mut g, 20.0), ring(&mut g, -6.0), ring(&mut g, 2.5));
        assert_eq!(order(&g, twenty), Order::Of(20));
        assert_eq!(order(&g, back), Order::Of(6));
        assert_eq!(order(&g, half), Order::Of(1));
        let (x, two) = (g.var(Var::X), g.constant(2.0));
        let flat = g.sub(x, two);
        let keyed = g.max(twenty, flat);
        assert_eq!(order(&g, keyed), Order::Of(1));
    }

    #[test]
    fn a_fixed_product_is_its_float_not_its_factors() {
        // (p a) b and p b are floats of params and constants: at p = 1e-200 the first
        // underflows to 0 while the second is 1e100.
        let mut g = Graph::new();
        let (x, y) = xy(&mut g);
        let p = g.var(Var::Param(0));
        let (a, b, c) = (g.constant(1e-200), g.constant(1e300), g.constant(1e100));
        let pa = g.mul(p, a);
        let pab = g.mul(pa, b);
        let xk = g.mul(x, pab);
        let u = g.mul(xk, c);
        let pb = g.mul(p, b);
        let yk = g.mul(y, pb);
        let yka = g.mul(yk, a);
        let v = g.mul(yka, c);
        let r = len2(&mut g, u, v);
        assert_eq!(order(&g, r), Order::Of(1));
        let (xp, yp) = (g.mul(x, p), g.mul(y, p));
        let (xpa, ypb) = (g.mul(xp, a), g.mul(yp, b));
        let (u, v) = (g.mul(xpa, b), g.mul(ypb, a));
        let r = len2(&mut g, u, v);
        assert_eq!(order(&g, r), Order::Every);
        let (u, v) = (g.mul(x, pab), g.mul(pab, y));
        let r = len2(&mut g, u, v);
        assert_eq!(order(&g, r), Order::Every);
    }

    #[test]
    fn folds_give_their_count_and_unions_the_gcd() {
        let mut g = Graph::new();
        let t = tooth(&mut g);
        assert_eq!(order(&g, t), Order::Of(1));
        for n in [1.0, 2.0, 7.0, 12.0, 45.0, 360.0] {
            let f = repeat_polar(&mut g, t, n);
            let s = turn_symmetry(&g, f);
            assert_eq!(s.order, Order::Of(n as u64), "{n}");
            if n > 1.0 {
                let p = 2.0 * PI / n;
                assert!(s.slack >= (n * p - TAU).abs() && s.slack < 1e-13, "{n}: {}", s.slack);
            }
        }
        let (twelve, eight) = (repeat_polar(&mut g, t, 12.0), repeat_polar(&mut g, t, 8.0));
        let both = g.min(twelve, eight);
        assert_eq!(order(&g, both), Order::Of(1));
        let odd = repeat_polar(&mut g, t, 7.5);
        assert_eq!(order(&g, odd), Order::Of(1));
        let (x, y) = xy(&mut g);
        let at = g.bin(BinOp::Atan2, y, x);
        let p = g.constant(2.0 * PI / 12.0);
        let cell = g.bin(BinOp::Div, at, p);
        let cell = g.un(UnOp::Floor, cell);
        let folded = modulo(&mut g, at, p);
        assert_eq!([at, cell, folded].map(|f| order(&g, f)), [Order::Of(1), Order::Of(1), Order::Of(12)]);
    }

    fn ring(g: &mut Graph, n: f64, cx: f64, speed: f64, s: NodeId) -> (NodeId, NodeId) {
        let (x, y) = xy(g);
        let c = g.constant(cx);
        let qx = g.sub(x, c);
        let a = g.bin(BinOp::Atan2, y, qx);
        let r = g.constant(n * 2.0 / TAU);
        let station = g.mul(r, a);
        let k = g.constant(speed);
        let moved = g.mul(k, s);
        let d = g.sub(station, moved);
        let w = g.constant(PI);
        let ph = g.mul(w, d);
        let cos = g.un(UnOp::Cos, ph);
        let rho = len2(g, qx, y);
        let dr = g.sub(rho, r);
        let ar = g.un(UnOp::Abs, dr);
        let half = g.constant(0.5);
        let radial = g.sub(ar, half);
        let nine = g.constant(0.9);
        let ac = g.un(UnOp::Neg, cos);
        let along = g.add(ac, nine);
        let tooth = g.max(radial, along);
        (g.max(tooth, qx), tooth)
    }

    #[test]
    fn a_ring_of_teeth_running_with_its_drive_is_carried() {
        let mut g = Graph::new();
        let drive = Some(Var::Param(0));
        let u = g.var(Var::Param(0));
        let three = g.constant(3.0);
        let s = g.mul(three, u);
        let r = 40.0 / TAU;
        for cx in [0.0, 430.0] {
            let (cut, tooth) = ring(&mut g, 20.0, cx, 1.0, s);
            let c = carried(&g, cut, [cx, 0.0], drive);
            let k = c.coupling.expect("carried");
            let ([(d, cs)], n) = (&k.drives[..], 20.0) else { panic!("{:?}", k.drives) };
            let rate = -k.k.mid() / cs.mid();
            assert!(g.depends_on(*d, |v| v == Var::Param(0)) && k.k.lo <= n && n <= k.k.hi && (rate - r).abs() < 1e-12, "{k:?}");
            assert!(k.seam > 0.0 && k.seam < 1e-12, "{}", k.seam);
            let tape = crate::tape::Tape::new(&g, tooth);
            let at = |u: f64| crate::eval::Ctx { t: 0.0, params: vec![u], t_span: None, p_spans: Default::default() };
            for i in 0..200 {
                let (b, u0) = (0.37 * i as f64 - 30.0, 0.11 * i as f64);
                let p = [cx + r * (0.05 * i as f64).cos(), r * (0.05 * i as f64).sin(), 0.0];
                let q = [cx + (p[0] - cx) * b.cos() - p[1] * b.sin(), (p[0] - cx) * b.sin() + p[1] * b.cos(), 0.0];
                let (f, h) = (crate::eval::eval_point(&tape, &at(u0), p), crate::eval::eval_point(&tape, &at(u0 + rate * b / 3.0), q));
                assert!((f - h).abs() < 1e-9, "{b} {u0}: {f} {h}");
            }
            assert!(carried(&g, cut, [cx + 1.0, 0.0], drive).coupling.is_none());
            assert!(carried(&g, cut, [cx, 0.0], None).invariant.iter().all(|&n| n != tooth));
        }
        let (odd, _) = ring(&mut g, 20.5, 0.0, 1.0, s);
        assert!(carried(&g, odd, [0.0, 0.0], drive).coupling.is_none());
        let zero = g.constant(0.0);
        let (still, _) = ring(&mut g, 20.0, 0.0, 1.0, zero);
        assert!(carried(&g, still, [0.0, 0.0], drive).coupling.is_none());
        let (x, y) = xy(&mut g);
        let teeth = |g: &mut Graph, a: NodeId| {
            let (ax, ay) = (g.mul(a, x), g.mul(a, y));
            let angle = g.bin(BinOp::Atan2, ay, ax);
            let twenty = g.constant(20.0);
            let k = g.mul(twenty, angle);
            let ph = g.sub(k, s);
            g.un(UnOp::Cos, ph)
        };
        let (two, param) = (g.constant(2.0), g.var(Var::Param(1)));
        let (by_two, by_param) = (teeth(&mut g, two), teeth(&mut g, param));
        assert!(carried(&g, by_two, [0.0, 0.0], drive).coupling.is_some() && carried(&g, by_param, [0.0, 0.0], drive).coupling.is_none());
    }
}
