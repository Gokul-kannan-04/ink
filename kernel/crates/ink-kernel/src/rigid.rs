use crate::query::sym_eigen;
use ink_core::V3;
use ink_core::eval::Ctx;
use ink_core::graph::{BinOp, Graph, Node, NodeId, UnOp, Var, bin_f64, un_f64};
use ink_core::interval::{self, I, add_o, mul_o, sub_o};
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Rigid {
    pub r: [[f64; 3]; 3],
    pub t: V3,
}

impl Rigid {
    pub const IDENTITY: Rigid = Rigid { r: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]], t: [0.0; 3] };

    pub fn from_entries(v: [f64; 12]) -> Rigid {
        Rigid { r: [[v[0], v[1], v[2]], [v[3], v[4], v[5]], [v[6], v[7], v[8]]], t: [v[9], v[10], v[11]] }
    }

    pub fn apply(&self, p: V3) -> V3 {
        std::array::from_fn(|i| self.r[i][0] * p[0] + self.r[i][1] * p[1] + self.r[i][2] * p[2] + self.t[i])
    }

    /// Rounded outward. An instance's world field uses R^T as its inverse map: callers must first widen for R^-T - R.
    pub fn aabb(&self, lo: V3, hi: V3) -> (V3, V3) {
        let (mut a, mut b) = (self.t, self.t);
        for i in 0..3 {
            for k in 0..3 {
                let (p, q) = (mul_dir(self.r[i][k], lo[k]), mul_dir(self.r[i][k], hi[k]));
                a[i] = add_dir(a[i], p.0.min(q.0)).0;
                b[i] = add_dir(b[i], p.1.max(q.1)).1;
            }
        }
        (a, b)
    }

    pub fn moments(&self, m: &Moments) -> Moments {
        let r = self.r;
        let turn = |v: V3| -> V3 { std::array::from_fn(|i| (0..3).map(|k| r[i][k] * v[k]).sum()) };
        let s = second(&m.m);
        let sw: [[f64; 3]; 3] = std::array::from_fn(|i| std::array::from_fn(|j| (0..3).map(|k| (0..3).map(|l| r[i][k] * s[k][l] * r[j][l]).sum::<f64>()).sum()));
        let f = turn([m.m[1], m.m[2], m.m[3]]);
        Moments { about: self.apply(m.about), m: [m.m[0], f[0], f[1], f[2], sw[0][0], sw[1][1], sw[2][2], sw[0][1], sw[1][2], sw[2][0]] }
    }
}

/// Kept about a point near the body: about the origin its distance squared would round them away.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Moments {
    pub about: V3,
    pub m: [f64; 10],
}

impl Moments {
    pub fn about(&self, to: V3) -> Moments {
        let (m, d) = (&self.m, std::array::from_fn::<f64, 3, _>(|k| self.about[k] - to[k]));
        let f = [m[1], m[2], m[3]];
        let s = |i: usize, j: usize| d[i] * f[j] + f[i] * d[j] + m[0] * d[i] * d[j];
        Moments {
            about: to,
            m: [m[0], f[0] + m[0] * d[0], f[1] + m[0] * d[1], f[2] + m[0] * d[2], m[4] + s(0, 0), m[5] + s(1, 1), m[6] + s(2, 2), m[7] + s(0, 1), m[8] + s(1, 2), m[9] + s(2, 0)],
        }
    }

    pub fn plus(&self, o: &Moments) -> Moments {
        let o = o.about(self.about);
        Moments { about: self.about, m: std::array::from_fn(|k| self.m[k] + o.m[k]) }
    }
}

fn second(m: &[f64; 10]) -> [[f64; 3]; 3] {
    [[m[4], m[7], m[9]], [m[7], m[5], m[8]], [m[9], m[8], m[6]]]
}

/// Exact by the fma residual away from underflow and overflow; 0 times anything is 0.
fn mul_dir(a: f64, b: f64) -> (f64, f64) {
    if a == 0.0 || b == 0.0 {
        return (0.0, 0.0);
    }
    let p = a * b;
    let e = if p.is_finite() && p.abs() >= f64::MIN_POSITIVE * 2f64.powi(54) { a.mul_add(b, -p) } else { f64::NAN };
    (if e >= 0.0 { p } else { p.next_down() }, if e <= 0.0 { p } else { p.next_up() })
}

/// The two-sum error is exact unless the sum overflows.
fn add_dir(a: f64, b: f64) -> (f64, f64) {
    let s = a + b;
    if s.is_nan() {
        return (f64::NEG_INFINITY, f64::INFINITY);
    }
    if a.is_infinite() || b.is_infinite() {
        return (s, s);
    }
    let bb = s - a;
    let e = if s.is_finite() { (a - (s - bb)) + (b - bb) } else { f64::NAN };
    (if e >= 0.0 { s } else { s.next_down() }, if e <= 0.0 { s } else { s.next_up() })
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct MassProps {
    pub mass: f64,
    pub center: V3,
    pub inertia: [[f64; 3]; 3],
    pub principal_moments: [f64; 3],
    pub principal_axes: [V3; 3],
}

pub fn mass_props(m: &Moments) -> Option<MassProps> {
    let mass = m.m[0];
    if mass == 0.0 {
        return None;
    }
    let off = [m.m[1] / mass, m.m[2] / mass, m.m[3] / mass];
    let c = std::array::from_fn(|k| m.about[k] + off[k]);
    let s = m.about(c).m;
    let (sxx, syy, szz, sxy, syz, szx) = (s[4], s[5], s[6], s[7], s[8], s[9]);
    let inertia = [[syy + szz, -sxy, -szx], [-sxy, sxx + szz, -syz], [-szx, -syz, sxx + syy]];
    let (vals, vecs) = sym_eigen(inertia);
    let mut order = [0, 1, 2];
    order.sort_by(|&i, &j| vals[i].total_cmp(&vals[j]));
    Some(MassProps { mass, center: c, inertia, principal_moments: order.map(|i| vals[i]), principal_axes: order.map(|i| [vecs[0][i], vecs[1][i], vecs[2][i]]) })
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct TurnBounds {
    pub det: I,
    pub skew: f64,
}

impl TurnBounds {
    /// Neumann series bound; exact zero stays zero.
    pub fn slack(&self) -> Option<f64> {
        if !(self.skew < 1.0) {
            return None;
        }
        Some(if self.skew == 0.0 { 0.0 } else { interval::bin(BinOp::Div, I::point(self.skew), sub_o(I::point(1.0), I::point(self.skew))).0.hi })
    }

    /// E_k = r_k^T E_(k-1) r_k + (r_k^T r_k - I), so 1 + |E| <= prod (1 + s_k); a 3x3 infinity norm is at most
    /// sqrt 3 times its 2-norm. Rotations exactly compose to one exactly.
    pub fn composed(links: &[TurnBounds]) -> TurnBounds {
        let (mut det, mut grown) = (I::point(1.0), 1.0);
        for b in links {
            det = mul_o(det, b.det);
            if b.skew != 0.0 {
                grown = interval::mul_up(grown, interval::add_up(1.0, b.skew));
            }
        }
        TurnBounds { det, skew: interval::mul_up(2.0, sub_o(I::point(grown), I::point(1.0)).hi) }
    }
}

/// A rotation alone is not an isometry (a translation may be infinite at a moment). Made only by `over`,
/// so a weaker check cannot stand in for it.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Isometry {
    r: [[NodeId; 3]; 3],
    t: [NodeId; 3],
}

impl Isometry {
    pub fn over(g: &Graph, r: &[[NodeId; 3]; 3], t: &[NodeId; 3], scope: &Ctx) -> Option<Isometry> {
        if !finite_over(g, r.iter().flatten().chain(t), scope) {
            return None;
        }
        let b = turn_bounds(g, r, scope)?;
        (b.skew == 0.0 && b.det.lo == 1.0 && b.det.hi == 1.0).then_some(Isometry { r: *r, t: *t })
    }

    pub fn r(&self) -> &[[NodeId; 3]; 3] {
        &self.r
    }

    pub fn t(&self) -> &[NodeId; 3] {
        &self.t
    }
}

pub fn finite_over<'a>(g: &Graph, nodes: impl IntoIterator<Item = &'a NodeId>, scope: &Ctx) -> bool {
    nodes.into_iter().all(|&n| {
        let x = ink_core::eval::eval_interval_scope(&ink_core::tape::Tape::new(g, n), scope, [I::point(0.0); 3], None);
        x.lo.is_finite() && x.hi.is_finite()
    })
}

/// Constants and fixed params read as their f64 value before any algebra; sin^2 + cos^2 = 1 is used only
/// where an angle's bounds over the scope are finite (sin and cos of an infinite angle are 0).
pub fn turn_bounds(g: &Graph, r: &[[NodeId; 3]; 3], ctx: &Ctx) -> Option<TurnBounds> {
    let mut read = Reading::new(g, ctx);
    let mut e = Vec::with_capacity(9);
    for row in r {
        for &n in row {
            e.push(read.poly(n)?);
        }
    }
    let at = |i: usize, j: usize| &e[3 * i + j];
    let minor = |a: (usize, usize), b: (usize, usize), c: (usize, usize), d: (usize, usize)| at(a.0, a.1).mul(at(b.0, b.1))?.add(&at(c.0, c.1).mul(at(d.0, d.1))?, -1.0);
    let det = at(0, 0)
        .mul(&minor((1, 1), (2, 2), (1, 2), (2, 1))?)?
        .add(&at(0, 1).mul(&minor((1, 0), (2, 2), (1, 2), (2, 0))?)?, -1.0)?
        .add(&at(0, 2).mul(&minor((1, 0), (2, 1), (1, 1), (2, 0))?)?, 1.0)?;
    let mut gram = Vec::with_capacity(6);
    for i in 0..3 {
        for j in i..3 {
            let mut s = Poly::constant(I::point(if i == j { -1.0 } else { 0.0 }));
            for k in 0..3 {
                s = s.add(&at(k, i).mul(at(k, j))?, 1.0)?;
            }
            gram.push(s);
        }
    }
    let finite = read.finite()?;
    let mut atoms = HashMap::new();
    let mut value = |p: Poly| bound(g, ctx, &finite, &mut atoms, p);
    let det = value(det)?;
    let gram: Vec<I> = gram.into_iter().map(&mut value).collect::<Option<_>>()?;
    let index = |i: usize, j: usize| {
        let (i, j) = (i.min(j), i.max(j));
        [0, 3, 5][i] + j - i
    };
    let skew = (0..3).map(|i| (0..3).fold(0.0, |s, j| interval::add_up(s, interval::mag(gram[index(i, j)])))).fold(0.0, f64::max);
    skew.is_finite().then_some(TurnBounds { det, skew })
}

fn bound(g: &Graph, ctx: &Ctx, finite: &HashSet<NodeId>, atoms: &mut HashMap<Atom, I>, p: Poly) -> Option<I> {
    let p = p.reduced(&|n| finite.contains(&n))?;
    let mut of = |a: Atom| -> I { *atoms.entry(a).or_insert_with(|| atom_bounds(a, &ink_core::tape::Tape::new(g, a.node()), ctx)) };
    p.value(&mut of)
}

fn atom_bounds(a: Atom, node: &ink_core::tape::Tape, ctx: &Ctx) -> I {
    let x = ink_core::eval::eval_interval(node, ctx, [I::ENTIRE; 3], None);
    match a {
        Atom::Cos(_) => interval::un(UnOp::Cos, x),
        Atom::Sin(_) => interval::un(UnOp::Sin, x),
        Atom::Other(_) => x,
    }
}

pub fn simplified(g: &mut Graph, nodes: &[NodeId], ctx: &Ctx) -> Option<Vec<NodeId>> {
    const SIMPLIFIED_TERMS: usize = 64;
    let (polys, _) = Reading::read_reduced(g, ctx, nodes)?;
    if polys.iter().any(|p| p.0.len() > SIMPLIFIED_TERMS) {
        return None;
    }
    polys.iter().map(|p| p.emit(g, |g, _, c| (c.lo == c.hi).then(|| g.constant(c.lo)))).collect()
}

pub fn cancelled(g: &mut Graph, roots: &[NodeId], ctx: &Ctx, reads: &dyn Fn(Var) -> bool) -> HashMap<NodeId, NodeId> {
    let nodes = g.reachable(roots);
    let mut moving: HashSet<NodeId> = HashSet::new();
    let mut map: HashMap<NodeId, NodeId> = HashMap::new();
    for &n in &nodes {
        let node = g.nodes[n as usize];
        let (ch, k) = node.children();
        if !(matches!(node, Node::Var(v) if reads(v)) || ch[..k].iter().any(|c| moving.contains(c))) {
            continue;
        }
        moving.insert(n);
        if !matches!(g.construction(n), Node::Bin(BinOp::Add | BinOp::Sub, ..)) {
            continue;
        }
        let (p, met) = {
            let mut read = Reading::new(g, ctx);
            let Some(p) = read.poly(n) else { continue };
            (p, read.atoms)
        };
        if !p.0.iter().all(|(m, c)| (c.lo <= 0.0 && 0.0 <= c.hi) || !m.iter().any(|&(a, _)| moving.contains(&a.node()))) {
            continue;
        }
        let left: BTreeSet<Atom> = p.0.keys().flat_map(|m| m.iter().map(|&(a, _)| a)).collect();
        let finite = |a: &Atom| {
            let b = atom_bounds(*a, &ink_core::tape::Tape::new(g, a.node()), ctx);
            b.lo.is_finite() && b.hi.is_finite()
        };
        if !met.difference(&left).all(finite) {
            continue;
        }
        moving.remove(&n);
        let new = p
            .emit(g, |g, i, c| {
                Some(if c.lo == c.hi {
                    g.constant(c.lo)
                } else {
                    use std::hash::{Hash, Hasher};
                    let mut h = std::collections::hash_map::DefaultHasher::new();
                    ("cancelled", n, i).hash(&mut h);
                    g.within(c.lo, c.hi, c.mid().clamp(c.lo, c.hi), h.finish())
                })
            })
            .expect("cancelled coefficient");
        let new = if map.is_empty() { new } else { g.replace_equal(new, &map) };
        map.insert(n, new);
    }
    map
}

pub fn frame_delta(g: &Graph, ctx: &Ctx, s: &[NodeId; 12], q: &[NodeId; 12], w: &[NodeId; 12]) -> Option<([I; 9], [I; 3])> {
    let mut read = Reading::for_delta(g, ctx);
    let mut polys = |ns: &[NodeId; 12]| -> Option<Vec<Poly>> { ns.iter().map(|&n| read.poly(n)).collect() };
    let (s, q, w) = (polys(s)?, polys(q)?, polys(w)?);
    let r = |p: &[Poly], i: usize, j: usize| p[3 * i + j].clone();
    let t = |p: &[Poly], i: usize| p[9 + i].clone();
    let mut m = Vec::with_capacity(9);
    for i in 0..3 {
        for j in 0..3 {
            let mut x = Poly::default().add(&r(&q, j, i), -1.0)?;
            for k in 0..3 {
                x = x.add(&r(&w, k, i).mul(&r(&s, k, j))?, 1.0)?;
            }
            m.push(x);
        }
    }
    let mut d = Vec::with_capacity(3);
    for i in 0..3 {
        let mut x = Poly::default();
        for k in 0..3 {
            x = x.add(&r(&w, k, i).mul(&t(&s, k).add(&t(&w, k), -1.0)?)?, 1.0)?;
            x = x.add(&r(&q, k, i).mul(&t(&q, k))?, 1.0)?;
        }
        d.push(x);
    }
    let finite = read.finite()?;
    let mut atoms = HashMap::new();
    let mut value = |p: Poly| bound(g, ctx, &finite, &mut atoms, p);
    let m: Vec<I> = m.into_iter().map(&mut value).collect::<Option<_>>()?;
    let d: Vec<I> = d.into_iter().map(&mut value).collect::<Option<_>>()?;
    Some((m.try_into().ok()?, d.try_into().ok()?))
}

pub fn constant_over(g: &Graph, n: NodeId, ctx: &Ctx) -> Option<f64> {
    if let Some((v, b)) = g.enclosed_constant(n)
        && b.lo == b.hi
    {
        return v.is_finite().then_some(v);
    }
    let (mut ps, _) = Reading::read_reduced(g, ctx, &[n])?;
    let p = ps.pop().unwrap();
    match p.0.len() {
        0 => Some(0.0),
        1 => p.0.get(&Vec::new()).filter(|c| c.lo == c.hi).map(|c| c.lo),
        _ => None,
    }
}

pub fn nearly_constant(g: &Graph, n: NodeId, ctx: &Ctx) -> Option<(f64, f64)> {
    let (mut ps, finite) = Reading::read_reduced_in(Reading::for_delta(g, ctx), &[n])?;
    let p = ps.pop().unwrap();
    let moving = |x: NodeId| g.depends_on(x, |v| matches!(v, Var::T) || matches!(v, Var::Param(k) if ctx.p_spans.get(k).is_some()));
    let mut atoms: HashMap<Atom, I> = HashMap::new();
    let (mut value, mut d) = (I::point(0.0), 0.0);
    for (m, &k) in &p.0 {
        let (mut fixed, mut moves) = (k, false);
        for &(a, e) in m {
            match a {
                Atom::Cos(x) | Atom::Sin(x) if finite.contains(&x) && moving(x) => moves = true,
                Atom::Cos(x) | Atom::Sin(x) if finite.contains(&x) => {
                    let b = *atoms.entry(a).or_insert_with(|| atom_bounds(a, &ink_core::tape::Tape::new(g, x), ctx));
                    fixed = mul_o(fixed, ipow(b, e));
                }
                _ => return None,
            }
        }
        if moves {
            d = interval::add_up(d, interval::mag(fixed));
        } else {
            value = add_o(value, fixed);
        }
    }
    let c = value.mid();
    d = interval::add_up(d, interval::mag(sub_o(value, I::point(c))));
    (c.is_finite() && d.is_finite()).then_some((c, d))
}

pub fn winding(g: &Graph, x: NodeId, y: NodeId, ctx: &Ctx) -> Option<Vec<(NodeId, i32)>> {
    winding_near(g, x, y, ctx).filter(|w| w.1 == 0.0).map(|w| w.0)
}

pub fn winding_near(g: &Graph, x: NodeId, y: NodeId, ctx: &Ctx) -> Option<(Vec<(NodeId, i32)>, f64)> {
    winding_over(g, x, y, ctx, &|_| true)
}

pub fn carried(g: &Graph, x: NodeId, y: NodeId, ctx: &Ctx, moving: impl Fn(NodeId) -> bool) -> Option<Vec<(NodeId, i32)>> {
    let (w, error) = winding_over(g, x, y, ctx, &moving)?;
    (error == 0.0).then_some(w)
}

fn winding_over(g: &Graph, x: NodeId, y: NodeId, ctx: &Ctx, moving: &dyn Fn(NodeId) -> bool) -> Option<(Vec<(NodeId, i32)>, f64)> {
    let (ps, finite) = Reading::read_reduced(g, ctx, &[x, y])?;
    let [px, py]: [Poly; 2] = ps.try_into().ok()?;
    let mut degree: BTreeMap<NodeId, u32> = BTreeMap::new();
    for m in px.0.keys().chain(py.0.keys()) {
        let mut d: BTreeMap<NodeId, u32> = BTreeMap::new();
        for &(a, k) in m {
            match a {
                Atom::Cos(n) | Atom::Sin(n) if finite.contains(&n) => {
                    if moving(n) {
                        *d.entry(n).or_default() += k as u32;
                    }
                }
                Atom::Other(n) if !moving(n) => {}
                _ => return None,
            }
        }
        for (n, k) in d {
            let e = degree.entry(n).or_default();
            *e = (*e).max(k);
        }
    }
    let angles: Vec<(NodeId, u32)> = degree.into_iter().collect();
    if angles.len() > 3 || angles.iter().any(|&(_, d)| d == 0 || d > 64) {
        return None;
    }
    let one = Poly::constant(I::point(1.0));
    let cmul = |(a, b): &(Poly, Poly), (c, d): &(Poly, Poly)| -> Option<(Poly, Poly)> { Some((a.mul(c)?.add(&b.mul(d)?, -1.0)?, a.mul(d)?.add(&b.mul(c)?, 1.0)?)) };
    let varies = |m: &Mono| m.iter().any(|(a, _)| moving(a.node()));
    let off = |p: &Poly| {
        p.0.iter().filter(|(m, _)| varies(m)).fold(
            0.0,
            |s, (m, c)| {
                if m.iter().any(|(a, _)| matches!(a, Atom::Other(_))) { f64::INFINITY } else { interval::add_up(s, interval::mag(*c)) }
            },
        )
    };
    let mut found: Option<(Vec<(NodeId, i32)>, f64)> = None;
    let mut tied = false;
    for signs in 0..1u32 << angles.len() {
        let mut w = (one.clone(), Poly::default());
        for (i, &(a, d)) in angles.iter().enumerate() {
            let sin = if signs >> i & 1 == 1 { Poly::default().add(&Poly::atom(Atom::Sin(a)), -1.0)? } else { Poly::atom(Atom::Sin(a)) };
            let base = (Poly::atom(Atom::Cos(a)), sin);
            for _ in 0..d {
                w = cmul(&w, &base)?;
            }
        }
        let (wr, wi) = w;
        let re = px.mul(&wr)?.add(&py.mul(&wi)?, 1.0)?.reduced(&|n| finite.contains(&n))?;
        let im = py.mul(&wr)?.add(&px.mul(&wi)?, -1.0)?.reduced(&|n| finite.contains(&n))?;
        let w = re.0.keys().chain(im.0.keys()).any(|m| !varies(m));
        let e = interval::add_up(off(&re), off(&im));
        if !(w && e.is_finite()) || found.as_ref().is_some_and(|f| f.1 < e) {
            continue;
        }
        tied = found.as_ref().is_some_and(|f| f.1 == e);
        found = Some((angles.iter().enumerate().map(|(i, &(a, d))| (a, if signs >> i & 1 == 1 { -(d as i32) } else { d as i32 })).collect(), e));
    }
    found.filter(|_| !tied)
}

pub fn own_turn(g: &Graph, r: &[[NodeId; 3]; 3], ctx: &Ctx, moving: impl Fn(NodeId) -> bool) -> Option<Vec<(NodeId, i32)>> {
    let mut read = Reading::new(g, ctx);
    let mut wound: Option<Vec<(NodeId, i32)>> = None;
    for row in r {
        let (px, py, pz) = (read.poly(row[0])?, read.poly(row[1])?, read.poly(row[2])?);
        if pz.0.keys().flatten().any(|(a, _)| moving(a.node())) {
            return None;
        }
        if px.0.is_empty() && py.0.is_empty() {
            continue;
        }
        let (w, error) = winding_over(g, row[0], row[1], ctx, &moving)?;
        if error != 0.0 {
            return None;
        }
        if wound.as_ref().is_some_and(|v| *v != w) {
            return None;
        }
        wound = Some(w);
    }
    wound
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
enum Atom {
    Cos(NodeId),
    Sin(NodeId),
    Other(NodeId),
}

impl Atom {
    fn node(self) -> NodeId {
        match self {
            Atom::Cos(n) | Atom::Sin(n) | Atom::Other(n) => n,
        }
    }
}

type Mono = Vec<(Atom, u8)>;

#[derive(Clone, Debug, Default)]
struct Poly(BTreeMap<Mono, I>);

const POLY_TERMS: usize = 4096;

impl Poly {
    fn constant(c: I) -> Poly {
        let mut p = Poly::default();
        p.term(Vec::new(), c);
        p
    }

    fn atom(a: Atom) -> Poly {
        Poly(BTreeMap::from([(vec![(a, 1)], I::point(1.0))]))
    }

    fn term(&mut self, m: Mono, c: I) {
        let s = match self.0.get(&m) {
            Some(&d) => add_i(d, c),
            None => c,
        };
        if s.lo == 0.0 && s.hi == 0.0 {
            self.0.remove(&m);
        } else {
            self.0.insert(m, s);
        }
    }

    fn add(&self, o: &Poly, sign: f64) -> Option<Poly> {
        let mut p = self.clone();
        for (m, &c) in &o.0 {
            p.term(m.clone(), if sign < 0.0 { neg(c) } else { c });
        }
        (p.0.len() <= POLY_TERMS).then_some(p)
    }

    fn mul(&self, o: &Poly) -> Option<Poly> {
        let mut p = Poly::default();
        for (m, &c) in &self.0 {
            for (n, &d) in &o.0 {
                p.term(mono_mul(m, n)?, mul_i(c, d));
                if p.0.len() > POLY_TERMS {
                    return None;
                }
            }
        }
        Some(p)
    }

    fn value(&self, of: &mut dyn FnMut(Atom) -> I) -> Option<I> {
        let v = self.0.iter().fold(I::point(0.0), |s, (m, c)| {
            let term = m.iter().fold(*c, |t, &(a, k)| mul_o(t, ipow(of(a), k)));
            add_o(s, term)
        });
        (v.lo.is_finite() && v.hi.is_finite()).then_some(v)
    }

    fn reduced(self, finite: &dyn Fn(NodeId) -> bool) -> Option<Poly> {
        let mut out = Poly::default();
        let mut work: Vec<(Mono, I)> = self.0.into_iter().collect();
        while let Some((m, c)) = work.pop() {
            match m.iter().position(|&(a, k)| matches!(a, Atom::Sin(n) if k >= 2 && finite(n))) {
                None => out.term(m, c),
                Some(i) => {
                    let Atom::Sin(n) = m[i].0 else { unreachable!() };
                    let mut less = m;
                    less[i].1 -= 2;
                    if less[i].1 == 0 {
                        less.remove(i);
                    }
                    let cos2 = mono_mul(&less, &vec![(Atom::Cos(n), 2)])?;
                    work.push((less, c));
                    work.push((cos2, neg(c)));
                }
            }
            if out.0.len() + work.len() > POLY_TERMS {
                return None;
            }
        }
        Some(out)
    }

    fn emit(&self, g: &mut Graph, mut coeff: impl FnMut(&mut Graph, usize, I) -> Option<NodeId>) -> Option<NodeId> {
        let mut terms: Vec<NodeId> = Vec::with_capacity(self.0.len());
        for (i, (m, &c)) in self.0.iter().enumerate() {
            let mut term = coeff(g, i, c)?;
            for &(a, k) in m {
                let base = match a {
                    Atom::Cos(x) => g.un(UnOp::Cos, x),
                    Atom::Sin(x) => g.un(UnOp::Sin, x),
                    Atom::Other(x) => x,
                };
                for _ in 0..k {
                    term = g.frame_bin(BinOp::Mul, term, base);
                }
            }
            terms.push(term);
        }
        if terms.is_empty() {
            return Some(g.constant(0.0));
        }
        while terms.len() > 1 {
            let mut next = Vec::with_capacity(terms.len().div_ceil(2));
            let mut it = terms.into_iter();
            while let Some(a) = it.next() {
                match it.next() {
                    Some(b) => next.push(g.frame_bin(BinOp::Add, a, b)),
                    None => next.push(a),
                }
            }
            terms = next;
        }
        Some(terms[0])
    }
}

fn neg(c: I) -> I {
    I::new(-c.hi, -c.lo)
}

/// Exact where the floats are: 1 - cos + cos must be 1, not 1 and a cosine times 1e-324.
fn add_i(a: I, b: I) -> I {
    I::new(add_dir(a.lo, b.lo).0, add_dir(a.hi, b.hi).1)
}

fn mul_i(a: I, b: I) -> I {
    let p = [mul_dir(a.lo, b.lo), mul_dir(a.lo, b.hi), mul_dir(a.hi, b.lo), mul_dir(a.hi, b.hi)];
    I::new(p.iter().map(|x| x.0).fold(f64::INFINITY, f64::min), p.iter().map(|x| x.1).fold(f64::NEG_INFINITY, f64::max))
}

/// None where a power passes u8: a wrapped power would be another polynomial.
fn mono_mul(m: &Mono, n: &Mono) -> Option<Mono> {
    let mut out: Mono = Vec::with_capacity(m.len() + n.len());
    let (mut i, mut j) = (0, 0);
    while i < m.len() || j < n.len() {
        match (m.get(i), n.get(j)) {
            (Some(&(a, k)), Some(&(b, l))) if a == b => {
                out.push((a, k.checked_add(l)?));
                (i, j) = (i + 1, j + 1);
            }
            (Some(&x), Some(&(b, _))) if x.0 < b => {
                out.push(x);
                i += 1;
            }
            (Some(_), Some(&y)) | (None, Some(&y)) => {
                out.push(y);
                j += 1;
            }
            (Some(&x), None) => {
                out.push(x);
                i += 1;
            }
            (None, None) => unreachable!(),
        }
    }
    Some(out)
}

/// Squares, so an even power is not negative.
fn ipow(x: I, k: u8) -> I {
    match k {
        0 => I::point(1.0),
        1 => x,
        _ if k.is_multiple_of(2) => ipow(interval::un(UnOp::Square, x), k / 2),
        _ => mul_o(x, ipow(x, k - 1)),
    }
}

struct Reading<'a> {
    g: &'a Graph,
    ctx: &'a Ctx,
    memo: HashMap<NodeId, Poly>,
    fixed: HashMap<NodeId, Option<f64>>,
    constant: HashMap<NodeId, bool>,
    collapse_const: bool,
    atoms: BTreeSet<Atom>,
}

impl<'a> Reading<'a> {
    fn new(g: &'a Graph, ctx: &'a Ctx) -> Self {
        Reading { g, ctx, memo: HashMap::new(), fixed: HashMap::new(), constant: HashMap::new(), collapse_const: false, atoms: BTreeSet::new() }
    }

    fn for_delta(g: &'a Graph, ctx: &'a Ctx) -> Self {
        Reading { collapse_const: true, ..Reading::new(g, ctx) }
    }

    fn constant_node(&mut self, root: NodeId) -> bool {
        if let Some(&c) = self.constant.get(&root) {
            return c;
        }
        let mut stack = vec![(root, false)];
        while let Some((n, done)) = stack.pop() {
            if self.constant.contains_key(&n) {
                continue;
            }
            if !done {
                match self.g.nodes[n as usize] {
                    Node::Const(_) | Node::Within(..) => {
                        self.constant.insert(n, true);
                    }
                    Node::Var(Var::Param(k)) => {
                        self.constant.insert(n, self.ctx.p_spans.get(k).is_none());
                    }
                    Node::Un(_, a) | Node::Tag(_, a) | Node::Real(a) => {
                        stack.push((n, true));
                        if !self.constant.contains_key(&a) {
                            stack.push((a, false));
                        }
                    }
                    Node::Bin(_, a, b) => {
                        stack.push((n, true));
                        if !self.constant.contains_key(&b) {
                            stack.push((b, false));
                        }
                        if !self.constant.contains_key(&a) {
                            stack.push((a, false));
                        }
                    }
                    Node::Select(c, a, b) => {
                        stack.push((n, true));
                        for ch in [b, a, c] {
                            if !self.constant.contains_key(&ch) {
                                stack.push((ch, false));
                            }
                        }
                    }
                    _ => {
                        self.constant.insert(n, false);
                    }
                }
            } else {
                let c = match self.g.nodes[n as usize] {
                    Node::Un(_, a) | Node::Tag(_, a) | Node::Real(a) => self.constant[&a],
                    Node::Bin(_, a, b) => self.constant[&a] && self.constant[&b],
                    Node::Select(c, a, b) => self.constant[&c] && self.constant[&a] && self.constant[&b],
                    _ => unreachable!("only compound nodes are pushed with done=true"),
                };
                self.constant.insert(n, c);
            }
        }
        self.constant[&root]
    }

    fn read_reduced(g: &'a Graph, ctx: &'a Ctx, nodes: &[NodeId]) -> Option<(Vec<Poly>, HashSet<NodeId>)> {
        Self::read_reduced_in(Reading::new(g, ctx), nodes)
    }

    fn read_reduced_in(mut read: Reading<'a>, nodes: &[NodeId]) -> Option<(Vec<Poly>, HashSet<NodeId>)> {
        let ps: Vec<Poly> = nodes.iter().map(|&n| read.poly(n)).collect::<Option<_>>()?;
        let finite = read.finite()?;
        let ps = ps.into_iter().map(|p| p.reduced(&|n| finite.contains(&n))).collect::<Option<_>>()?;
        Some((ps, finite))
    }

    fn const_reciprocal(&mut self, b: NodeId) -> Option<I> {
        let denom = if let Some(c) = self.fixed(b) {
            if !(c.is_finite() && c != 0.0) {
                return None;
            }
            I::point(c)
        } else if self.collapse_const && self.constant_node(b) {
            let iv = ink_core::eval::eval_interval_scope(&ink_core::tape::Tape::new(self.g, b), self.ctx, [I::point(0.0); 3], None);
            if !(iv.lo.is_finite() && iv.hi.is_finite() && (iv.lo > 0.0 || iv.hi < 0.0) && iv.hi - iv.lo <= 1e-11 * (1.0 + interval::mag(iv))) {
                return None;
            }
            iv
        } else {
            return None;
        };
        let inv = interval::bin(BinOp::Div, I::point(1.0), denom).0;
        (inv.lo.is_finite() && inv.hi.is_finite()).then_some(inv)
    }

    fn fixed(&mut self, root: NodeId) -> Option<f64> {
        if let Some(&v) = self.fixed.get(&root) {
            return v;
        }
        let mut stack = vec![(root, false)];
        while let Some((n, done)) = stack.pop() {
            if self.fixed.contains_key(&n) {
                continue;
            }
            if !done {
                match self.g.nodes[n as usize] {
                    Node::Const(c) => {
                        self.fixed.insert(n, Some(c));
                    }
                    Node::Var(Var::Param(k)) if self.ctx.p_spans.get(k).is_none() => {
                        self.fixed.insert(n, self.ctx.params.get(k as usize).copied());
                    }
                    Node::Un(_, a) | Node::Tag(_, a) => {
                        stack.push((n, true));
                        if !self.fixed.contains_key(&a) {
                            stack.push((a, false));
                        }
                    }
                    Node::Bin(_, a, b) => {
                        stack.push((n, true));
                        if !self.fixed.contains_key(&b) {
                            stack.push((b, false));
                        }
                        if !self.fixed.contains_key(&a) {
                            stack.push((a, false));
                        }
                    }
                    Node::Select(c, a, b) => {
                        stack.push((n, true));
                        for ch in [b, a, c] {
                            if !self.fixed.contains_key(&ch) {
                                stack.push((ch, false));
                            }
                        }
                    }
                    _ => {
                        self.fixed.insert(n, None);
                    }
                }
            } else {
                let v = match self.g.nodes[n as usize] {
                    Node::Un(op, a) => self.fixed[&a].map(|a| un_f64(op, a)),
                    Node::Bin(op, a, b) => match (self.fixed[&a], self.fixed[&b]) {
                        (Some(a), Some(b)) => Some(bin_f64(op, a, b)),
                        _ => None,
                    },
                    Node::Select(c, a, b) => match (self.fixed[&c], self.fixed[&a], self.fixed[&b]) {
                        (Some(c), Some(a), Some(b)) => Some(if c < 0.0 { a } else { b }),
                        _ => None,
                    },
                    Node::Tag(_, a) => self.fixed[&a],
                    _ => unreachable!("only compound nodes are pushed with done=true"),
                };
                self.fixed.insert(n, v);
            }
        }
        self.fixed[&root]
    }

    /// Iterative post-order traversal, so deep DAGs never overflow a 2 MiB thread stack.
    fn poly(&mut self, root: NodeId) -> Option<Poly> {
        if let Some(p) = self.memo.get(&root) {
            return Some(p.clone());
        }
        let mut stack = vec![(root, false)];
        while let Some((n, done)) = stack.pop() {
            if self.memo.contains_key(&n) {
                continue;
            }
            if !done {
                if let Some(v) = self.fixed(n) {
                    if !v.is_finite() {
                        return None;
                    }
                    self.memo.insert(n, Poly::constant(I::point(v)));
                    continue;
                }
                if self.collapse_const && self.constant_node(n) {
                    let iv = ink_core::eval::eval_interval_scope(&ink_core::tape::Tape::new(self.g, n), self.ctx, [I::point(0.0); 3], None);
                    if !(iv.lo.is_finite() && iv.hi.is_finite()) {
                        return None;
                    }
                    if iv.hi - iv.lo <= 1e-11 * (1.0 + interval::mag(iv)) {
                        self.memo.insert(n, Poly::constant(iv));
                        continue;
                    }
                }
                match self.g.construction(n) {
                    Node::Un(UnOp::Neg | UnOp::Square, a) | Node::Tag(_, a) => {
                        stack.push((n, true));
                        if !self.memo.contains_key(&a) {
                            stack.push((a, false));
                        }
                    }
                    Node::Bin(BinOp::Add | BinOp::Sub | BinOp::Mul, a, b) => {
                        stack.push((n, true));
                        if !self.memo.contains_key(&b) {
                            stack.push((b, false));
                        }
                        if !self.memo.contains_key(&a) {
                            stack.push((a, false));
                        }
                    }
                    Node::Bin(BinOp::Div, a, b) if self.const_reciprocal(b).is_some() => {
                        stack.push((n, true));
                        if !self.memo.contains_key(&a) {
                            stack.push((a, false));
                        }
                    }
                    Node::Const(c) if c.is_finite() => {
                        self.memo.insert(n, Poly::constant(I::point(c)));
                    }
                    Node::Un(UnOp::Cos, a) => {
                        let atom = Atom::Cos(a);
                        self.atoms.insert(atom);
                        self.memo.insert(n, Poly::atom(atom));
                    }
                    Node::Un(UnOp::Sin, a) => {
                        let atom = Atom::Sin(a);
                        self.atoms.insert(atom);
                        self.memo.insert(n, Poly::atom(atom));
                    }
                    _ => {
                        let atom = Atom::Other(n);
                        self.atoms.insert(atom);
                        self.memo.insert(n, Poly::atom(atom));
                    }
                }
            } else {
                let p = match self.g.construction(n) {
                    Node::Un(UnOp::Neg, a) => Poly::default().add(&self.memo[&a], -1.0)?,
                    Node::Un(UnOp::Square, a) => {
                        let a = &self.memo[&a];
                        a.mul(a)?
                    }
                    Node::Bin(BinOp::Add, a, b) => self.memo[&a].add(&self.memo[&b], 1.0)?,
                    Node::Bin(BinOp::Sub, a, b) => self.memo[&a].add(&self.memo[&b], -1.0)?,
                    Node::Bin(BinOp::Mul, a, b) => self.memo[&a].mul(&self.memo[&b])?,
                    Node::Bin(BinOp::Div, a, b) => {
                        let inv = self.const_reciprocal(b)?;
                        self.memo[&a].mul(&Poly::constant(inv))?
                    }
                    Node::Tag(_, a) => self.memo[&a].clone(),
                    _ => unreachable!("only compound nodes are pushed with done=true"),
                };
                self.memo.insert(n, p);
            }
        }
        Some(self.memo[&root].clone())
    }

    /// The polynomials' algebra is the fields' value only where every atom is finite (inf - inf is 0).
    fn finite(&self) -> Option<HashSet<NodeId>> {
        let bounds = |n: NodeId| ink_core::eval::eval_interval(&ink_core::tape::Tape::new(self.g, n), self.ctx, [I::ENTIRE; 3], None);
        let finite = |b: I| b.lo.is_finite() && b.hi.is_finite();
        let mut angles = HashSet::new();
        for &a in &self.atoms {
            match a {
                Atom::Other(n) if !finite(bounds(n)) => return None,
                Atom::Cos(n) | Atom::Sin(n) if finite(bounds(n)) => {
                    angles.insert(n);
                }
                _ => {}
            }
        }
        Some(angles)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn box_moments(m: f64, c: V3, h: V3) -> Moments {
        let s = |i: usize| m * (h[i] * h[i] / 3.0 + c[i] * c[i]);
        Moments { about: [0.0; 3], m: [m, m * c[0], m * c[1], m * c[2], s(0), s(1), s(2), m * c[0] * c[1], m * c[1] * c[2], m * c[2] * c[0]] }
    }

    fn close(a: &[f64], b: &[f64], tol: f64) -> bool {
        a.iter().zip(b).all(|(x, y)| (x - y).abs() <= tol * (1.0 + x.abs().max(y.abs())))
    }

    #[test]
    fn a_turn_composed_with_its_inverse_is_rewritten_as_what_is_left() {
        let mut g = Graph::new();
        let t = g.var(Var::T);
        let k = g.constant(6.0);
        let a = g.mul(k, t);
        let k2 = g.constant(0.3);
        let s2 = g.un(UnOp::Sin, t);
        let b = g.mul(k2, s2);
        let ab = g.add(a, b);
        let turn = |g: &mut Graph, x: NodeId| -> [[NodeId; 2]; 2] {
            let (c, s) = (g.un(UnOp::Cos, x), g.un(UnOp::Sin, x));
            let ns = g.neg(s);
            [[c, ns], [s, c]]
        };
        let (ra, rab) = (turn(&mut g, a), turn(&mut g, ab));
        let (tx, ty) = (g.constant(15.0), g.constant(-4.0));
        let dot = |g: &mut Graph, u: [NodeId; 2], w: [NodeId; 2]| {
            let (p, q) = (g.mul(u[0], w[0]), g.mul(u[1], w[1]));
            g.add(p, q)
        };
        let col = |m: &[[NodeId; 2]; 2], j: usize| [m[0][j], m[1][j]];
        let mut entries = Vec::new();
        for m in [&ra, &rab] {
            for i in 0..2 {
                for j in 0..2 {
                    entries.push(dot(&mut g, col(&ra, i), col(m, j)));
                }
            }
        }
        let moved = [dot(&mut g, ra[0], [tx, ty]), dot(&mut g, ra[1], [tx, ty])];
        for i in 0..2 {
            entries.push(dot(&mut g, col(&ra, i), moved));
        }
        let ctx = Ctx { t_span: Some((0.0, 1.0)), ..Ctx::new(0.5, vec![]) };
        let out = simplified(&mut g, &entries, &ctx).expect("read as polynomials");
        let konst = |n: NodeId| g.as_const(n);
        assert_eq!([0, 1, 2, 3].map(|i| konst(out[i])), [Some(1.0), Some(0.0), Some(0.0), Some(1.0)]);
        assert_eq!([konst(out[8]), konst(out[9])], [Some(15.0), Some(-4.0)]);
        let (cb, sb) = (g.un(UnOp::Cos, b), g.un(UnOp::Sin, b));
        let nsb = g.neg(sb);
        for (i, want) in [cb, nsb, sb, cb].into_iter().enumerate() {
            let tape = ink_core::tape::Tape::new(&g, out[4 + i]);
            let w = ink_core::tape::Tape::new(&g, want);
            for q in 0..=20 {
                let c = Ctx::new(q as f64 / 20.0, vec![]);
                let (x, y) = (ink_core::eval::eval_point(&tape, &c, [0.0; 3]), ink_core::eval::eval_point(&w, &c, [0.0; 3]));
                assert!((x - y).abs() < 1e-12, "entry {i} at t {}: {x} vs {y}", c.t);
            }
        }
        for (e, o) in entries.iter().zip(&out) {
            let (te, to) = (ink_core::tape::Tape::new(&g, *e), ink_core::tape::Tape::new(&g, *o));
            for q in 0..=20 {
                let c = Ctx::new(q as f64 / 20.0, vec![]);
                let (x, y) = (ink_core::eval::eval_point(&te, &c, [0.0; 3]), ink_core::eval::eval_point(&to, &c, [0.0; 3]));
                assert!((x - y).abs() < 1e-12, "at t {}: {x} vs {y}", c.t);
            }
        }
    }

    #[test]
    fn a_fixed_turn_seen_from_a_spin_is_nearly_constant() {
        let mut g = Graph::new();
        let t = g.var(Var::T);
        let [s30, c30] = {
            let d = g.constant(30.0);
            g.turn_components(d)
        };
        let [s31, c31] = {
            let d = g.constant(31.0);
            g.turn_components(d)
        };
        let (ct, st) = (g.un(UnOp::Cos, t), g.un(UnOp::Sin, t));
        let (zero, p, q) = (g.constant(0.0), g.var(Var::Param(0)), g.var(Var::Param(1)));
        let (zero, read) = (g.with_reads_of(zero, p), g.with_reads_of(s30, q));
        let kept = g.frame_bin(BinOp::Mul, zero, read);
        assert!(matches!(g.nodes[kept as usize], Node::Within(..)) && matches!(g.construction(kept), Node::Const(_)), "{:?}", g.nodes[kept as usize]);
        let (a, b) = (g.mul(c30, ct), g.mul(c30, st));
        let (a2, b2, s2) = (g.un(UnOp::Square, a), g.un(UnOp::Square, b), g.un(UnOp::Square, s30));
        let sum = g.add(a2, b2);
        let sum = g.add(sum, s2);
        let one = g.add(sum, kept);
        let ctx = Ctx { t_span: Some((0.0, 2.0)), ..Ctx::new(1.0, vec![2.0, 3.0]) };
        let (c, d) = nearly_constant(&g, one, &ctx).expect("read");
        assert!((c - 1.0).abs() < 1e-14 && d < 1e-14, "{c} within {d}");
        let (ct2, st2) = (g.un(UnOp::Square, ct), g.un(UnOp::Square, st));
        let spun = g.add(ct2, st2);
        let pinion = g.mul(c31, spun);
        let (c, d) = nearly_constant(&g, pinion, &ctx).expect("read");
        assert!((c - 31f64.to_radians().cos()).abs() < 1e-14 && d < 1e-14, "{c} within {d}");
        assert_eq!(nearly_constant(&g, ct, &ctx), Some((0.0, 1.0)));
        let (x, y) = (g.mul(c31, ct), g.mul(s31, st));
        let off = g.add(x, y);
        let (c, d) = nearly_constant(&g, off, &ctx).expect("read");
        assert!(c.abs() < 1e-14 && d >= 1.0, "{c} within {d}");
    }

    #[test]
    fn skew_axis_constant_subtrees_are_read_soundly() {
        let mut g = Graph::new();
        let (zero, one, t) = (g.constant(0.0), g.constant(1.0), g.var(Var::T));
        let ax = [0.3, -0.5, 0.8].map(|v| g.constant(v));
        let sq: [NodeId; 3] = ax.map(|a| g.un_real(UnOp::Square, a));
        let n2 = g.bin_real(BinOp::Add, sq[0], sq[1]);
        let n2 = g.bin_real(BinOp::Add, n2, sq[2]);
        let len = g.un_real(UnOp::Sqrt, n2);
        let u: [NodeId; 3] = ax.map(|a| g.bin_real(BinOp::Div, a, len));
        let deg37 = g.constant(37.0);
        let [s37, c37] = g.turn_components(deg37);
        let omc = g.frame_bin(BinOp::Sub, one, c37);
        let mut r_skew = [[zero; 3]; 3];
        for i in 0..3 {
            for j in 0..3 {
                let uu = g.frame_bin(BinOp::Mul, u[i], u[j]);
                r_skew[i][j] = if i == j {
                    let rest = g.frame_bin(BinOp::Sub, one, uu);
                    let cr = g.frame_bin(BinOp::Mul, c37, rest);
                    g.frame_bin(BinOp::Add, uu, cr)
                } else {
                    let e = g.frame_bin(BinOp::Mul, omc, uu);
                    let kk = 3 - i - j;
                    let sgn = g.constant(if (i + 1) % 3 == j { -1.0 } else { 1.0 });
                    let su = g.frame_bin(BinOp::Mul, s37, u[kk]);
                    let term = g.frame_bin(BinOp::Mul, sgn, su);
                    g.frame_bin(BinOp::Add, e, term)
                };
            }
        }
        let (ct, st) = (g.un(UnOp::Cos, t), g.un(UnOp::Sin, t));
        let nst = g.neg(st);
        let rz = [[ct, nst, zero], [st, ct, zero], [zero, zero, one]];
        let mul3 = |g: &mut Graph, a: [[NodeId; 3]; 3], b: [[NodeId; 3]; 3]| -> [[NodeId; 3]; 3] {
            std::array::from_fn(|i| {
                std::array::from_fn(|j| {
                    let mut acc = zero;
                    for k in 0..3 {
                        let p = g.frame_bin(BinOp::Mul, a[i][k], b[k][j]);
                        acc = g.frame_bin(BinOp::Add, acc, p);
                    }
                    acc
                })
            })
        };
        let composed = mul3(&mut g, r_skew, rz);
        let ctx = Ctx { t_span: Some((0.0, 2.0)), ..Ctx::new(1.0, vec![0.5]) };
        let wound = own_turn(&g, &composed, &ctx, |n| g.depends_on(n, |v| v == Var::T)).expect("skew own_turn");
        assert_eq!(wound, vec![(t, -1)]);
        let composed_t = std::array::from_fn(|i| std::array::from_fn(|j| composed[j][i]));
        let id = mul3(&mut g, composed_t, composed);
        for i in 0..3 {
            for j in 0..3 {
                let (c, d) = nearly_constant(&g, id[i][j], &ctx).expect("skew nearly_constant");
                let want = if i == j { 1.0 } else { 0.0 };
                assert!((c - want).abs() < 1e-12 && d < 1e-12, "({i},{j}): {c} within {d}");
            }
        }
        let t2 = g.un(UnOp::Square, t);
        let one_t2 = g.add(one, t2);
        let denom_t = g.un(UnOp::Sqrt, one_t2);
        let div_t = g.bin(BinOp::Div, ct, denom_t);
        assert_eq!(nearly_constant(&g, div_t, &ctx), None);
        let p0 = g.var(Var::Param(0));
        let zero_real = g.un_real(UnOp::Sqrt, zero);
        let div_zero = g.bin_real(BinOp::Div, ct, zero_real);
        assert_eq!(nearly_constant(&g, div_zero, &ctx), None);
        let huge = g.constant(1e308);
        let ten = g.constant(10.0);
        let inf_const = g.bin_real(BinOp::Mul, huge, ten);
        let div_inf_const = g.bin_real(BinOp::Div, ct, inf_const);
        assert_eq!(nearly_constant(&g, div_inf_const, &ctx), None);
        let half_huge = g.bin_real(BinOp::Mul, huge, p0);
        let inf_real = g.bin_real(BinOp::Mul, half_huge, ten);
        let iv_inf = ink_core::eval::eval_interval_scope(&ink_core::tape::Tape::new(&g, inf_real), &ctx, [I::point(0.0); 3], None);
        assert!(!iv_inf.lo.is_finite() || !iv_inf.hi.is_finite(), "expected non-finite interval: {iv_inf:?}");
        let div_inf_real = g.bin_real(BinOp::Div, ct, inf_real);
        assert_eq!(nearly_constant(&g, div_inf_real, &ctx), None);
        let three = g.constant(3.0);
        let p0_over_3 = g.bin_real(BinOp::Div, p0, three);
        let p0_back = g.bin_real(BinOp::Mul, p0_over_3, three);
        let round_err = g.bin_real(BinOp::Sub, p0_back, p0);
        let tiny = g.constant(1e-20);
        let straddle = g.bin_real(BinOp::Add, round_err, tiny);
        let iv_straddle = ink_core::eval::eval_interval_scope(&ink_core::tape::Tape::new(&g, straddle), &ctx, [I::point(0.0); 3], None);
        assert!(iv_straddle.lo < 0.0 && iv_straddle.hi > 0.0, "expected straddling-zero interval: {iv_straddle:?}");
        let div_straddle = g.bin_real(BinOp::Div, ct, straddle);
        assert_eq!(nearly_constant(&g, div_straddle, &ctx), None);
        let p_sq = g.un_real(UnOp::Square, p0);
        let one_p_sq = g.bin_real(BinOp::Add, one, p_sq);
        let p_len = g.un_real(UnOp::Sqrt, one_p_sq);
        let p_div = g.bin_real(BinOp::Div, p0, p_len);
        let ranged = ctx.clone().with_band(0, (0.2, 0.8));
        assert_eq!(nearly_constant(&g, p_div, &ranged), None);
        let (c, d) = nearly_constant(&g, p_div, &ctx).expect("fixed param");
        let want = 0.5 / 1.25f64.sqrt();
        assert!((c - want).abs() < 1e-14 && d < 1e-14, "{c} within {d}");
    }

    #[test]
    fn moved_moments_are_the_moved_body_s() {
        let local = box_moments(2.5, [3.0, 1.0, 0.5], [3.0, 2.0, 1.0]);
        let rg = Rigid { r: [[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]], t: [1.0, 2.0, 3.0] };
        let world = box_moments(2.5, [0.0, 5.0, 3.5], [2.0, 3.0, 1.0]);
        let moved = rg.moments(&local);
        assert!(close(&moved.about([0.0; 3]).m, &world.m, 1e-14), "{moved:?} vs {world:?}");
        let p = mass_props(&moved).unwrap();
        let (a, b, c) = (2.0, 3.0, 1.0);
        let want = [2.5 * (b * b + c * c) / 3.0, 2.5 * (a * a + c * c) / 3.0, 2.5 * (a * a + b * b) / 3.0];
        assert!(close(&p.center, &[0.0, 5.0, 3.5], 1e-14));
        assert!(close(&[p.inertia[0][0], p.inertia[1][1], p.inertia[2][2]], &want, 1e-12), "{:?}", p.inertia);
        let mut sorted = want;
        sorted.sort_by(f64::total_cmp);
        assert!(close(&p.principal_moments, &sorted, 1e-12), "{:?}", p.principal_moments);
        assert!(p.principal_axes[0][1].abs() > 1.0 - 1e-12, "{:?}", p.principal_axes);
        assert!(mass_props(&Moments { about: [0.0; 3], m: [0.0; 10] }).is_none());
        let neg = Moments { about: world.about, m: world.m.map(|x| -x) };
        let n = mass_props(&neg).unwrap();
        assert!(n.mass == -2.5 && close(&n.center, &p.center, 1e-14), "{n:?}");
        assert!(close(&n.principal_moments, &sorted.map(|x| -x).into_iter().rev().collect::<Vec<_>>(), 1e-12), "{n:?}");
    }

    #[test]
    fn a_distant_body_keeps_its_moments() {
        let far = 1e8;
        let local = box_moments(0.001, [0.0; 3], [0.5; 3]);
        let rg = Rigid { r: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]], t: [far; 3] };
        let one = rg.moments(&local);
        let two = one.plus(&Rigid { t: [far + 1.0, far, far], ..rg }.moments(&local));
        let p = mass_props(&one).unwrap();
        assert!(close(&p.center, &[far; 3], 1e-15) && close(&p.principal_moments, &[1.0 / 6000.0; 3], 1e-12), "{p:?}");
        let q = mass_props(&two).unwrap();
        let across = 2.0 * (1.0 / 6000.0 + 0.001 * 0.25);
        assert!(close(&q.principal_moments, &[2.0 / 6000.0, across, across], 1e-12), "{q:?}");
    }

    #[test]
    fn moved_box_rounds_outward() {
        let rg = Rigid { t: [0.1, 0.0, 0.0], ..Rigid::IDENTITY };
        let (lo, hi) = rg.aabb([0.7; 3], [0.7; 3]);
        assert!(lo[0] <= 0.1 + 0.7 && hi[0] > 0.1 + 0.7, "{lo:?} {hi:?}");
        let (c, s) = (30f64.to_radians().cos(), 30f64.to_radians().sin());
        let rg = Rigid { r: [[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]], t: [5.0, -2.0, 7.0] };
        let (blo, bhi) = ([-1.0, 0.0, -2.0], [4.0, 3.0, 2.0]);
        let (lo, hi) = rg.aabb(blo, bhi);
        let corners: Vec<V3> = (0..8).map(|k| rg.apply([[blo[0], bhi[0]][k & 1], [blo[1], bhi[1]][(k >> 1) & 1], [blo[2], bhi[2]][(k >> 2) & 1]])).collect();
        for i in 0..3 {
            let (a, b) = corners.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), w| (a.min(w[i]), b.max(w[i])));
            assert!(lo[i] <= a && b <= hi[i] && a - lo[i] < 1e-14 && hi[i] - b < 1e-14, "{i}: {lo:?} {hi:?} vs {a} {b}");
        }
        let b = ([f64::NEG_INFINITY, 0.25, -3.0], [1.0, 1.0, 1.5]);
        assert_eq!(Rigid::IDENTITY.aabb(b.0, b.1), b);
        let quarter = Rigid { r: [[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]], t: [1.0, 2.0, 3.0] };
        assert_eq!(quarter.aabb(b.0, b.1), ([0.0, f64::NEG_INFINITY, 0.0], [0.75, 3.0, 4.5]));
    }

    #[test]
    fn turn_bounds_hold_rotations_and_their_floats() {
        use ink_core::eval::ParamSpans;
        let mut g = Graph::new();
        let (zero, one) = (g.constant(0.0), g.constant(1.0));
        let turn = |g: &mut Graph, axis: usize| {
            let a = g.var(Var::Param(0));
            let k = g.constant(std::f64::consts::PI / 180.0);
            let r = g.mul(a, k);
            let (c, s) = (g.un(UnOp::Cos, r), g.un(UnOp::Sin, r));
            let (omc, ns) = (g.sub(one, c), g.neg(s));
            let on = g.add(omc, c);
            let (i, j) = ((axis + 1) % 3, (axis + 2) % 3);
            let mut m = [[zero; 3]; 3];
            m[axis][axis] = on;
            (m[i][i], m[i][j], m[j][i], m[j][j]) = (c, ns, s, c);
            m
        };
        let product = |g: &mut Graph, a: [[NodeId; 3]; 3], b: [[NodeId; 3]; 3]| -> [[NodeId; 3]; 3] {
            std::array::from_fn(|i| {
                std::array::from_fn(|j| {
                    let mut e = g.constant(0.0);
                    for k in 0..3 {
                        let p = g.mul(a[i][k], b[k][j]);
                        e = g.add(e, p);
                    }
                    e
                })
            })
        };
        let whole = Ctx { p_spans: ParamSpans::new([(0, (0.0, 360.0))]), ..Ctx::new(0.0, vec![0.0]) };
        let rz = turn(&mut g, 2);
        assert_eq!(turn_bounds(&g, &rz, &whole), Some(TurnBounds { det: I::point(1.0), skew: 0.0 }));
        let cs = g.mul(rz[0][0], rz[0][0]);
        let ss = g.mul(rz[1][0], rz[1][0]);
        let plain = g.add(cs, ss);
        let plain = ink_core::eval::eval_interval(&ink_core::tape::Tape::new(&g, plain), &whole, [I::ENTIRE; 3], None);
        assert!(plain.lo <= 0.0 && plain.hi >= 2.0, "{plain:?}");
        let a = f64::from_bits(30f64.to_radians().cos().to_bits() & !((1u64 << 27) - 1));
        let exact = a * a + 0.25;
        assert!(exact != 1.0 && a.mul_add(a, 0.25) == exact, "{exact}");
        let (ca, cb, nb) = (g.constant(a), g.constant(0.5), g.constant(-0.5));
        let floats = [[ca, nb, zero], [cb, ca, zero], [zero, zero, one]];
        let rx = turn(&mut g, 0);
        let r = product(&mut g, floats, rx);
        let b = turn_bounds(&g, &r, &whole).unwrap();
        assert!(b.det.contains(exact) && b.det.hi - b.det.lo < 1e-14, "{b:?}");
        assert!(b.skew >= (exact - 1.0).abs() && b.skew < 1e-7, "{b:?}");
        assert_eq!(constant_over(&g, rz[2][2], &whole), Some(1.0));
        let p = g.var(Var::Param(0));
        let e = g.un(UnOp::Exp, p);
        let e1 = g.add(e, one);
        let cancels = g.sub(e1, e);
        let up_to = |hi: f64| Ctx { p_spans: ParamSpans::new([(0, (0.0, hi))]), ..Ctx::new(0.0, vec![0.0]) };
        assert_eq!((constant_over(&g, cancels, &up_to(1.0)), constant_over(&g, cancels, &up_to(1000.0))), (Some(1.0), None));
        let (two, z) = (g.constant(2.0), zero);
        let stretch = [[two, z, z], [z, one, z], [z, z, one]];
        let r = product(&mut g, stretch, rz);
        let b = turn_bounds(&g, &r, &whole).unwrap();
        assert!(b.det.contains(2.0) && b.det.hi - b.det.lo < 1e-14 && b.skew >= 3.0, "{b:?}");
        {
            use ink_core::eval::eval_interval;
            use ink_core::tape::Tape;
            let mut g = Graph::new();
            let (zero, one) = (g.constant(0.0), g.constant(1.0));
            let p = g.var(Var::Param(0));
            let p1 = g.add(p, one);
            let d = g.sub(p1, p);
            let at = |v: f64, ranged: bool| Ctx { p_spans: ParamSpans::new(ranged.then_some((0, (v, v)))), ..Ctx::new(0.0, vec![v]) };
            let bound = |n: NodeId, ctx: &Ctx| eval_interval(&Tape::new(&g, n), ctx, [I::ENTIRE; 3], None);
            assert_eq!((bound(d, &at(1e16, false)), constant_over(&g, d, &at(1e16, false))), (I::point(0.0), Some(0.0)));
            assert!(bound(d, &at(1e16, true)).contains(1.0) && constant_over(&g, d, &at(1e16, true)) == Some(1.0));
            let (c, s) = (g.un(UnOp::Cos, p), g.un(UnOp::Sin, p));
            let ns = g.neg(s);
            let r = [[c, ns, zero], [s, c, zero], [zero, zero, one]];
            let (cf, sf) = (1f64.cos(), 1f64.sin());
            let (a1, b1) = (cf * cf, sf * sf);
            let (a2, b2) = (cf.mul_add(cf, -a1), sf.mul_add(sf, -b1));
            let s1 = a1 + b1;
            let e1 = (a1 - (s1 - (s1 - a1))) + (b1 - (s1 - a1));
            // `s1` is within 2x of 1.0, so `s1 - 1.0` is exact by Sterbenz's lemma.
            let defect = (s1 - 1.0) + e1 + a2 + b2;
            assert!(defect > 4.8e-17 && defect < 4.9e-17, "{defect}");
            let b = turn_bounds(&g, &r, &at(1.0, false)).unwrap();
            assert!(b.det.lo <= 1.0 && b.det.hi > 1.0 && b.det.hi - b.det.lo < 1e-15 && b.skew >= defect && b.skew < 1e-15, "{b:?}");
            assert_eq!(turn_bounds(&g, &r, &at(1.0, true)), Some(TurnBounds { det: I::point(1.0), skew: 0.0 }));
        }
    }

    #[test]
    fn quotients_by_constants_are_read() {
        use ink_core::eval::ParamSpans;
        let mut g = Graph::new();
        let a = g.var(Var::Param(0));
        let (m5, c24, k) = (g.constant(-5.0), g.constant(24.0), g.constant(5.0 / 24.0));
        let n = g.mul(m5, a);
        let q = g.bin(BinOp::Div, n, c24);
        let p = g.mul(k, a);
        let sum = g.add(q, p);
        let (four, three) = (g.constant(4.0), g.constant(3.0));
        let quarter = g.bin(BinOp::Div, a, four);
        let x = g.mul(three, quarter);
        let c = g.constant(0.75);
        let y = g.mul(c, a);
        let exact = g.sub(x, y);
        let ctx = Ctx { p_spans: ParamSpans::new([(0, (0.0, 1e5))]), ..Ctx::new(0.0, vec![0.0]) };
        let mut read = Reading::new(&g, &ctx);
        let p = read.poly(sum).unwrap();
        let b = bound(&g, &ctx, &read.finite().unwrap(), &mut HashMap::new(), p).unwrap();
        assert!(interval::mag(b) < 1e-9, "{b:?}");
        assert_eq!(constant_over(&g, exact, &ctx), Some(0.0));
    }

    #[test]
    fn frame_delta_cancels_a_motion_the_frame_and_world_share() {
        let mut g = Graph::new();
        let (zero, one) = (g.constant(0.0), g.constant(1.0));
        let t = g.var(Var::T);
        let mut x = zero;
        for (k, n) in [(1000.0, 3), (-1500.0, 4), (600.0, 5)] {
            let mut p = g.constant(k);
            for _ in 0..n {
                p = g.mul(p, t);
            }
            x = g.add(x, p);
        }
        let id = [[one, zero, zero], [zero, one, zero], [zero, zero, one]];
        let (sn, cs) = 30f64.to_radians().sin_cos();
        let (c, sp, sm) = (g.constant(cs), g.constant(sn), g.constant(-sn));
        let r = [[c, sm, zero], [sp, c, zero], [zero, zero, one]];
        let q = [g.constant(3.7), g.constant(0.1), zero];
        let entries = |r: [[NodeId; 3]; 3], t: [NodeId; 3]| -> [NodeId; 12] { std::array::from_fn(|n| if n < 9 { r[n / 3][n % 3] } else { t[n - 9] }) };
        let world = |g: &mut Graph, x: NodeId| -> [NodeId; 12] {
            let w: [NodeId; 3] = std::array::from_fn(|i| if i == 0 { g.add(q[0], x) } else { q[i] });
            entries(r, w)
        };
        let ctx = Ctx { t_span: Some((0.0, 1.0)), ..Ctx::new(0.5, vec![]) };
        let (s, qe) = (entries(id, [x, zero, zero]), entries(r, q));
        let w = world(&mut g, x);
        let (m, d) = frame_delta(&g, &ctx, &s, &qe, &w).unwrap();
        assert!(m.iter().chain(&d).all(|e| interval::mag(*e) < 1e-12), "{m:?} {d:?}");
        let further = g.add(x, one);
        let w = world(&mut g, further);
        let (_, d) = frame_delta(&g, &ctx, &s, &qe, &w).unwrap();
        let length = d.iter().map(|e| e.mid() * e.mid()).sum::<f64>().sqrt();
        assert!((length - 1.0).abs() < 1e-9, "{d:?}");
    }

    #[test]
    fn frame_delta_collapses_constant_real_rotations_under_moving_turn() {
        let mut g = Graph::new();
        let (zero, one) = (g.constant(0.0), g.constant(1.0));
        let t = g.var(Var::T);
        let sixty = g.constant(60f64.to_radians());
        let ang = g.mul(sixty, t);
        let (c, s) = (g.un(UnOp::Cos, ang), g.un(UnOp::Sin, ang));
        let ns = g.neg(s);
        let rz_t = [[c, ns, zero], [s, c, zero], [zero, zero, one]];
        let deg30 = g.constant(30.0);
        let [s1, c1] = g.turn_components(deg30);
        let ns1 = g.neg(s1);
        let r_a = [[c1, ns1, zero], [s1, c1, zero], [zero, zero, one]];
        let three = g.constant(3.0);
        let two = g.constant(2.0);
        let sq3 = g.un_real(UnOp::Sqrt, three);
        let c2 = g.bin_real(BinOp::Div, sq3, two);
        let s2 = g.bin_real(BinOp::Div, one, two);
        let ns2 = g.un_real(UnOp::Neg, s2);
        let r_b = [[c2, ns2, zero], [s2, c2, zero], [zero, zero, one]];
        let mat_mul = |g: &mut Graph, a: [[NodeId; 3]; 3], b: [[NodeId; 3]; 3]| -> [[NodeId; 3]; 3] {
            std::array::from_fn(|i| {
                std::array::from_fn(|j| {
                    let mut acc = g.constant(0.0);
                    for k in 0..3 {
                        let p = g.bin_real(BinOp::Mul, a[i][k], b[k][j]);
                        acc = g.bin_real(BinOp::Add, acc, p);
                    }
                    acc
                })
            })
        };
        let fa = mat_mul(&mut g, r_a, rz_t);
        let xf = mat_mul(&mut g, r_b, rz_t);
        let fa_t = std::array::from_fn(|i| std::array::from_fn(|j| fa[j][i]));
        let rel = mat_mul(&mut g, fa_t, xf);
        let id = [[one, zero, zero], [zero, one, zero], [zero, zero, one]];
        let entries = |r: [[NodeId; 3]; 3]| -> [NodeId; 12] { std::array::from_fn(|n| if n < 9 { r[n / 3][n % 3] } else { zero }) };
        let ctx = Ctx { t_span: Some((0.0, 1.0)), ..Ctx::new(0.5, vec![]) };
        let (m, d) = frame_delta(&g, &ctx, &entries(rel), &entries(id), &entries(id)).unwrap();
        assert!(m.iter().chain(&d).all(|e| interval::mag(*e) < 1e-12), "{m:?} {d:?}");
    }

    #[test]
    fn what_rides_together_is_cancelled_and_nothing_else_is_rewritten() {
        let mut g = Graph::new();
        let (x, y, t) = (g.var(Var::X), g.var(Var::Y), g.var(Var::T));
        let ctx = Ctx { t_span: Some((0.0, 1.0)), ..Ctx::new(0.5, vec![]) };
        let reads = |v: Var| v == Var::T;
        let moves = |g: &Graph, n: NodeId| g.depends_on(n, |v| v == Var::T);
        let (fifty, two) = (g.constant(50.0), g.constant(2.0));
        let sq = g.un(UnOp::Square, t);
        let u = g.mul(fifty, sq);
        let at = g.add(x, u);
        let s = g.sub(at, u);
        let d = g.bin(BinOp::Div, s, two);
        let f = g.un(UnOp::Floor, d);
        let k = g.mul(two, f);
        let tooth = g.sub(s, k);
        let same = cancelled(&mut g, &[tooth], &ctx, &reads);
        let still = g.replace_equal(tooth, &same);
        assert!(moves(&g, tooth) && !moves(&g, still));
        let tape = |g: &Graph, n: NodeId| ink_core::tape::Tape::new(g, n);
        let b = [I::new(3.1, 3.2), I::point(0.0), I::point(0.0)];
        let v = ink_core::eval::eval_interval(&tape(&g, still), &ctx, b, None);
        assert!(v.lo >= 1.1 - 1e-12 && v.hi <= 1.2 + 1e-12, "{v:?}");
        let r = g.constant(6.366197723675814);
        let a = g.bin(BinOp::Div, u, r);
        let back = g.mul(a, r);
        let s = g.sub(at, back);
        let same = cancelled(&mut g, &[s], &ctx, &reads);
        let nearly = g.replace_equal(s, &same);
        let v = ink_core::eval::eval_interval(&tape(&g, nearly), &ctx, b, None);
        assert!(nearly != s && v.lo >= 3.1 - 1e-9 && v.hi <= 3.2 + 1e-9, "{v:?}");
        let ahead = g.constant(1.02);
        let more = g.mul(ahead, u);
        let s = g.sub(at, more);
        assert!(cancelled(&mut g, &[s], &ctx, &reads).is_empty());
        let (c, sn) = (g.un(UnOp::Cos, t), g.un(UnOp::Sin, t));
        let (xc, ys) = (g.mul(x, c), g.mul(y, sn));
        let turned = g.sub(xc, ys);
        assert!(cancelled(&mut g, &[turned], &ctx, &reads).is_empty());
        let far = Ctx { t_span: Some((0.0, 4.0)), ..Ctx::new(0.5, vec![]) };
        let (one, less) = (g.constant(1.0), g.sub(t, two));
        let pole = g.bin(BinOp::Div, one, less);
        let with = g.add(x, pole);
        let s = g.sub(with, pole);
        assert!(cancelled(&mut g, &[s], &far, &reads).is_empty());
    }

    #[test]
    fn turn_bounds_refuse_powers_past_their_type() {
        use ink_core::eval::ParamSpans;
        let mut g = Graph::new();
        let zero = g.constant(0.0);
        let a = g.var(Var::Param(0));
        let c = g.un(UnOp::Cos, a);
        let ctx = Ctx { p_spans: ParamSpans::new([(0, (0.5, 0.6))]), ..Ctx::new(0.0, vec![0.55]) };
        let scaled = |g: &mut Graph, k: usize| {
            let e = (1..k).fold(c, |e, _| g.mul(e, c));
            [[e, zero, zero], [zero, e, zero], [zero, zero, e]]
        };
        let r = scaled(&mut g, 85);
        let b = turn_bounds(&g, &r, &ctx).unwrap();
        assert!(b.det.lo <= 0.6f64.cos().powi(255) && 0.5f64.cos().powi(255) <= b.det.hi && b.det.hi < 1e-14, "{b:?}");
        for k in [86, 128] {
            let r = scaled(&mut g, k);
            assert_eq!(turn_bounds(&g, &r, &ctx), None, "{k}");
        }
    }

    #[test]
    fn turns_composed_are_as_near_rotations_as_their_factors() {
        type M = [[f64; 3]; 3];
        let mul = |a: &M, b: &M| -> M { std::array::from_fn(|i| std::array::from_fn(|j| (0..3).map(|k| a[i][k] * b[k][j]).sum())) };
        let skew = |a: &M| {
            let e = |i: usize, j: usize| (0..3).map(|k| a[k][i] * a[k][j]).sum::<f64>() - if i == j { 1.0 } else { 0.0 };
            (0..3).map(|i| (0..3).map(|j| e(i, j).abs()).sum::<f64>()).fold(0.0, f64::max)
        };
        let det = |a: &M| a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1]) - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0]) + a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0]);
        let id: M = std::array::from_fn(|i| std::array::from_fn(|j| if i == j { 1.0 } else { 0.0 }));
        let mut seed = 0x9e37_79b9_7f4a_7c15u64;
        let mut rand = move || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            (seed >> 11) as f64 / (1u64 << 52) as f64 - 1.0
        };
        let exact = TurnBounds { det: I::point(1.0), skew: 0.0 };
        assert_eq!(TurnBounds::composed(&[exact; 5]), exact);
        for trial in 0..300 {
            let size = [1e-6, 1e-4, 1e-2, 1e-1][trial % 4];
            let scale = trial % 5 == 0;
            let (mut p, mut factors) = (id, Vec::new());
            for _ in 0..1 + trial % 8 {
                let v = [rand(), rand(), rand()];
                let n = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
                let u = v.map(|x| x / n);
                let (s, c) = (3.0 * rand()).sin_cos();
                let turn: M = std::array::from_fn(|i| {
                    std::array::from_fn(|j| {
                        let cross = match (i, j) {
                            (0, 1) => -u[2],
                            (1, 0) => u[2],
                            (0, 2) => u[1],
                            (2, 0) => -u[1],
                            (1, 2) => -u[0],
                            (2, 1) => u[0],
                            _ => 0.0,
                        };
                        (1.0 - c) * u[i] * u[j] + s * cross + if i == j { c } else { 0.0 }
                    })
                });
                let off: M = std::array::from_fn(|i| std::array::from_fn(|j| id[i][j] + size * if scale { id[i][j] } else { rand() }));
                let f = mul(&turn, &off);
                let d = det(&f);
                factors.push(TurnBounds { det: I::new(d - 1e-12, d + 1e-12), skew: skew(&f) * (1.0 + 1e-9) + 1e-15 });
                p = mul(&p, &f);
            }
            let b = TurnBounds::composed(&factors);
            assert!(skew(&p) <= b.skew && b.det.contains(det(&p)), "{trial}: {} {:?} {b:?}", skew(&p), det(&p));
            assert!(!scale || b.skew <= 2.0 * skew(&p) * (1.0 + 1e-6) + 1e-12, "{trial}: {} {b:?}", skew(&p));
        }
    }

    #[test]
    fn an_isometry_is_a_rotation_with_a_finite_translation_over_the_scope() {
        let mut g = Graph::new();
        let t = g.var(Var::T);
        let k = g.constant(std::f64::consts::TAU);
        let a = g.mul(k, t);
        let (c, s, z, o) = (g.un(UnOp::Cos, a), g.un(UnOp::Sin, a), g.constant(0.0), g.constant(1.0));
        let ns = g.neg(s);
        let r = [[c, ns, z], [s, c, z], [z, z, o]];
        let half = g.constant(0.5);
        let d = g.sub(t, half);
        let sq = g.un(UnOp::Square, d);
        let far = g.un(UnOp::Ln, sq);
        let two = g.constant(2.0);
        let scaled = r.map(|row| row.map(|n| if n == z || n == o { n } else { g.mul(two, n) }));
        let scope = Ctx { t_span: Some((0.0, 1.0)), ..Ctx::new(0.5, vec![]) };
        assert!(Isometry::over(&g, &r, &[t, z, z], &scope).is_some());
        assert!(Isometry::over(&g, &r, &[far, z, z], &scope).is_none());
        assert!(Isometry::over(&g, &scaled, &[t, z, z], &scope).is_none());
    }

    #[test]
    fn constant_turns_composed_stay_exactly_rigid() {
        let mut g = Graph::new();
        let (zero, one) = (g.constant(0.0), g.constant(1.0));
        let turn = |g: &mut Graph, deg: f64| {
            let a = g.constant(deg);
            let [s, c] = g.turn_components(a);
            let ns = g.neg(s);
            [[c, ns, zero], [s, c, zero], [zero, zero, one]]
        };
        let then = |g: &mut Graph, a: [[NodeId; 3]; 3], b: [[NodeId; 3]; 3]| -> [[NodeId; 3]; 3] {
            std::array::from_fn(|i| {
                std::array::from_fn(|j| {
                    let mut acc = g.constant(0.0);
                    for k in 0..3 {
                        let p = g.frame_bin(BinOp::Mul, b[i][k], a[k][j]);
                        acc = g.frame_bin(BinOp::Add, acc, p);
                    }
                    acc
                })
            })
        };
        let scope = Ctx::new(0.0, vec![]);
        let rigid = TurnBounds { det: I::point(1.0), skew: 0.0 };
        for (a, b) in [(30.0, 30.0), (30.0, -30.0), (45.0, 45.0), (30.0, 45.0), (17.0, 23.0), (-60.0, 15.0)] {
            let (ra, rb) = (turn(&mut g, a), turn(&mut g, b));
            let r = then(&mut g, ra, rb);
            assert_eq!(turn_bounds(&g, &r, &scope), Some(rigid), "{a} then {b}");
            let r3 = then(&mut g, r, ra);
            assert_eq!(turn_bounds(&g, &r3, &scope), Some(rigid), "{a} then {b} then {a}");
        }
    }
}
