use crate::graph::{BinOp, Graph, Node, NodeId, UnOp, Var};
use rustc_hash::{FxHashMap as HashMap, FxHashSet as HashSet};

/// The residual a - q b is exact only for a >= 2^-900; below, step down once,
/// since a nearest quotient is within half a step.
fn div_down(a: f64, b: f64) -> f64 {
    let q = a / b;
    if b == 0.0 || q.is_infinite() {
        f64::MAX
    } else if q < f64::MIN_POSITIVE {
        0.0
    } else if a < f64::from_bits(((1023 - 900) as u64) << 52) || q.mul_add(b, -a) > 0.0 {
        q.next_down()
    } else {
        q
    }
}

fn exact_add(a: f64, b: f64) -> Option<f64> {
    let s = a + b;
    (s.is_finite() && s - a == b && s - b == a).then_some(s)
}

fn axes(g: &Graph, ids: &[NodeId]) -> HashMap<NodeId, u8> {
    let mut m: HashMap<NodeId, u8> = HashMap::default();
    for &id in ids {
        let node = g.nodes[id as usize];
        let (ch, k) = match node {
            Node::Lipschitz(a, ..) | Node::Deriv(a, ..) | Node::Read(_, _, a, _) => ([a, 0, 0], 1),
            n => n.children(),
        };
        let own = match node {
            Node::Var(Var::X) => 1,
            Node::Var(Var::Y) => 2,
            Node::Var(Var::Z) => 4,
            _ => 0,
        };
        let v = ch[..k].iter().fold(own, |acc, c| acc | m.get(c).copied().unwrap_or(0));
        m.insert(id, v);
    }
    m
}

fn keeps_sign(node: Node, child: NodeId) -> bool {
    match node {
        Node::Bin(BinOp::Min | BinOp::Max | BinOp::Emax, ..) | Node::Un(UnOp::Neg, _) | Node::Tag(..) => true,
        Node::Lipschitz(a, ..) => a == child,
        _ => false,
    }
}

/// An emax of the groups' maxes has the max's sign everywhere and is the exact
/// distance outside where the groups are.
fn square_maxes(g: &Graph, root: NodeId) -> HashMap<NodeId, Vec<Vec<NodeId>>> {
    let ids = g.reachable(&[root]);
    let ax = axes(g, &ids);
    let (mut top, mut other) = (HashSet::default(), HashSet::default());
    top.insert(root);
    for &id in ids.iter().rev() {
        let node = g.nodes[id as usize];
        let (ch, k) = node.children();
        let kept = top.contains(&id) && !other.contains(&id);
        for &c in &ch[..k] {
            if kept && keeps_sign(node, c) {
                top.insert(c);
            } else {
                other.insert(c);
            }
        }
    }
    let mut out = HashMap::default();
    for &id in &ids {
        if !matches!(g.nodes[id as usize], Node::Bin(BinOp::Max, ..)) || !top.contains(&id) || other.contains(&id) {
            continue;
        }
        let (mut ops, mut todo, mut seen) = (Vec::new(), vec![id], HashSet::default());
        while let Some(n) = todo.pop() {
            match g.nodes[n as usize] {
                Node::Bin(BinOp::Max, a, b) => todo.extend([b, a]),
                _ if seen.insert(n) => ops.push(n),
                _ => {}
            }
        }
        let mut groups: Vec<(u8, Vec<NodeId>)> = Vec::new();
        for o in ops {
            let (joined, mut rest): (Vec<_>, Vec<_>) = groups.into_iter().partition(|(a, _)| a & ax[&o] != 0);
            let grp = joined.into_iter().fold((ax[&o], vec![o]), |(a, mut m), (b, n)| {
                m.extend(n);
                (a | b, m)
            });
            rest.push(grp);
            groups = rest;
        }
        if let Some(i) = groups.iter().position(|(a, _)| *a == 0)
            && groups.len() > 1
        {
            let (_, c) = groups.remove(i);
            groups[0].1.extend(c);
        }
        if groups.len() > 1 {
            out.insert(id, groups.into_iter().map(|(_, m)| m).collect());
        }
    }
    out
}

pub fn exact(g: &mut Graph, root: NodeId) -> NodeId {
    let maxes = square_maxes(g, root);
    if maxes.is_empty() { root } else { g.with_emax(root, &maxes) }
}

/// `out`/`inn`: f (-f) is the exact distance outside (inside). `solid_out`: every
/// point with f <= 0 is a limit of points with f < 0 (`solid_in` alike).
#[derive(Clone, Copy, Debug, PartialEq, Default)]
pub struct Reach {
    pub out: bool,
    pub inn: bool,
    pub solid_out: bool,
    pub solid_in: bool,
    flat: Option<f64>,
    plane: bool,
    pub sampled: bool,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Grows {
    Exact,
    Within(f64),
    /// A trilinear interpolant's slope reaches sqrt 3 times its samples': exact to
    /// within their error plus sqrt 3 / 2 of their spacing.
    Sampled,
    Unknown,
}

impl Reach {
    pub fn grows(&self, (lo, hi): (f64, f64), slope: f64) -> Grows {
        let (exact, least) = match () {
            _ if lo > 0.0 => (self.out && self.solid_out, lo),
            _ if hi < 0.0 => (self.inn, -hi),
            _ => return Grows::Unknown,
        };
        if exact && self.sampled {
            Grows::Sampled
        } else if exact {
            Grows::Exact
        } else if slope.is_finite() {
            Grows::Within(div_down(least, slope))
        } else {
            Grows::Unknown
        }
    }

    const PLANE: Reach = Reach { out: true, inn: true, solid_out: true, solid_in: true, flat: None, plane: true, sampled: false };

    const SAMPLED: Reach = Reach { out: true, inn: true, solid_out: true, solid_in: true, flat: None, plane: false, sampled: true };

    fn flat(off: f64) -> Reach {
        Reach { out: off >= 0.0, inn: true, solid_out: off != 0.0, solid_in: true, flat: Some(off), plane: false, sampled: false }
    }

    fn neg(self) -> Reach {
        Reach { out: self.inn, inn: self.out, solid_out: self.solid_in, solid_in: self.solid_out, flat: None, plane: self.plane, sampled: false }
    }

    fn shift(self, k: f64) -> Reach {
        if k == 0.0 || self.plane {
            return self;
        }
        if let Some(off) = self.flat {
            return exact_add(off, -k).map_or(Reach::default(), Reach::flat);
        }
        if k < 0.0 { Reach { inn: false, solid_out: self.out, solid_in: false, ..self } } else { Reach { out: false, solid_in: self.inn, solid_out: false, ..self } }
    }

    fn abs(self) -> Reach {
        if !(self.out && self.inn) {
            Reach::default()
        } else if self.plane {
            Reach::flat(0.0)
        } else {
            Reach { out: true, inn: true, solid_out: false, solid_in: self.solid_out || self.solid_in, flat: None, plane: false, sampled: false }
        }
    }
}

fn max_of(a: Reach, b: Reach, disjoint: bool, euclid: bool) -> Reach {
    if euclid && !disjoint {
        return Reach::default();
    }
    // Over disjoint axes the distance outside an intersection is the root of the
    // operands' squares where both are positive: emax.
    let product = disjoint && euclid;
    Reach { out: product && a.out && b.out, inn: a.inn && b.inn, solid_out: product && a.solid_out && b.solid_out, solid_in: a.solid_in && b.solid_in, ..Reach::default() }
}

/// Of what reads no coordinate only constants are trusted, never a param or
/// moment, whose float may not be its value.
pub fn reach(g: &Graph, root: NodeId) -> Reach {
    let val = |n: NodeId| g.as_const(n);
    let ids = g.reachable(&[root]);
    let ax = axes(g, &ids);
    let mut m: HashMap<NodeId, Reach> = HashMap::default();
    let parts = |n: NodeId| -> (NodeId, f64, f64) {
        let (mut h, mut s, mut k) = (n, 1.0, 0.0);
        let c = |x: NodeId, s: f64, k: f64| if ax[&x] == 0 { val(x).and_then(|v| exact_add(k, s * v)) } else { None };
        loop {
            match g.nodes[h as usize] {
                Node::Un(UnOp::Neg, a) if ax[&a] != 0 => (h, s) = (a, -s),
                Node::Bin(BinOp::Add, a, b) if let Some(k2) = c(a, s, k) => (h, k) = (b, k2),
                Node::Bin(BinOp::Add, a, b) if let Some(k2) = c(b, s, k) => (h, k) = (a, k2),
                Node::Bin(BinOp::Sub, a, b) if let Some(k2) = c(b, -s, k) => (h, k) = (a, k2),
                Node::Bin(BinOp::Sub, a, b) if let Some(k2) = c(a, s, k) => (h, s, k) = (b, -s, k2),
                Node::Tag(_, a) | Node::Real(a) => h = a,
                _ => return (h, s, k),
            }
        }
    };
    for &id in &ids {
        let r = |n: NodeId| m.get(&n).copied().unwrap_or_default();
        let signed = |h: NodeId, s: f64| if s < 0.0 { r(h).neg() } else { r(h) };
        let reach = if ax[&id] == 0 {
            val(id).map_or(Reach::default(), |v| Reach { out: v <= 0.0, inn: v >= 0.0, solid_out: v != 0.0, solid_in: v != 0.0, ..Reach::default() })
        } else {
            match g.nodes[id as usize] {
                Node::Var(_) => Reach::PLANE,
                Node::Read(gi, path, _, at) if sampled_distance(g, gi, path, at, &ax, &r) => Reach::SAMPLED,
                Node::Tag(_, a) | Node::Real(a) | Node::Deriv(a, ..) | Node::Lipschitz(a, ..) => r(a),
                Node::Un(UnOp::Neg, a) => r(a).neg(),
                Node::Un(UnOp::Abs, a) => r(a).abs(),
                Node::Un(UnOp::Sqrt, a) => roots(g, a, &ax, &r),
                Node::Bin(BinOp::Add | BinOp::Sub, ..) => match parts(id) {
                    (h, s, k) if h != id => signed(h, s).shift(k),
                    _ => Reach::default(),
                },
                Node::Bin(op @ (BinOp::Max | BinOp::Min | BinOp::Emax), a, b) => {
                    let sign = if op == BinOp::Min { -1.0 } else { 1.0 };
                    let (pa, pb) = (parts(a), parts(b));
                    let half = |u: f64, v: f64| exact_add(u, v).map(|w| 0.5 * w).filter(|h| 2.0 * h == exact_add(u, v).unwrap_or(f64::NAN));
                    let out = match (half(pa.2, -pb.2), half(pa.2, pb.2)) {
                        // s h + ka and -s h + kb: |s h + (ka - kb) / 2| + (ka + kb) / 2.
                        (Some(m), Some(w)) if op != BinOp::Emax && pa.0 == pb.0 && pa.1 == -pb.1 => signed(pa.0, sign * pa.1).shift(sign * m).abs().shift(sign * w),
                        _ => {
                            let (ra, rb) = if sign < 0.0 { (r(a).neg(), r(b).neg()) } else { (r(a), r(b)) };
                            max_of(ra, rb, ax[&a] & ax[&b] == 0, op == BinOp::Emax)
                        }
                    };
                    if sign < 0.0 { out.neg() } else { out }
                }
                _ => Reach::default(),
            }
        };
        m.insert(id, reach);
    }
    Reach { sampled: m.values().any(|r| r.sampled), ..m[&root] }
}

fn sampled_distance(g: &Graph, gi: u32, path: u32, at: NodeId, ax: &HashMap<NodeId, u8>, r: &dyn Fn(NodeId) -> Reach) -> bool {
    let grid = &g.grids[gi as usize];
    let distance = grid.source().is_some_and(|s| matches!(s.kind, "mesh" | "redistance")) && !grid.holds();
    let Node::Frame(c) = g.nodes[at as usize] else { return false };
    let mut seen = 0u8;
    let isometry = c.iter().all(|&u| {
        let a = ax.get(&u).copied().unwrap_or(0);
        let fresh = a != 0 && seen & a == 0;
        seen |= a;
        fresh && r(u).plane
    });
    distance && g.paths[path as usize].is_empty() && isometry
}

fn roots(g: &Graph, sum: NodeId, ax: &HashMap<NodeId, u8>, r: &dyn Fn(NodeId) -> Reach) -> Reach {
    let (mut terms, mut todo) = (Vec::new(), vec![sum]);
    while let Some(n) = todo.pop() {
        match g.nodes[n as usize] {
            Node::Bin(BinOp::Add, a, b) => todo.extend([a, b]),
            Node::Un(UnOp::Square, a) if ax[&a] != 0 => terms.push(a),
            _ => return Reach::default(),
        }
    }
    let (mut seen, mut flat, mut solid_in) = (0u8, true, true);
    for &t in &terms {
        let rt = r(t);
        if !(rt.out && rt.inn) || seen & ax[&t] != 0 {
            return Reach::default();
        }
        seen |= ax[&t];
        flat &= rt.plane || rt.flat == Some(0.0);
        solid_in &= rt.solid_out || rt.solid_in;
    }
    if flat { Reach::flat(0.0) } else { Reach { out: true, inn: true, solid_out: false, solid_in, flat: None, plane: false, sampled: false } }
}

pub fn slope(g: &Graph, f: NodeId, ctx: &crate::eval::Ctx) -> f64 {
    let tape = crate::tape::Tape::new(g, f);
    let l = crate::interval::lipschitz(&crate::eval::eval_interval_grad(&tape, ctx, [crate::interval::I::ENTIRE; 3]));
    if l.is_nan() { f64::INFINITY } else { l }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn grows(g: &Graph, f: NodeId, d: f64) -> Grows {
        reach(g, f).grows((d, d), slope(g, f, &crate::eval::Ctx::new(0.0, Vec::new())))
    }

    fn below(w: Grows, r: f64) -> bool {
        matches!(w, Grows::Within(s) if s <= r) || w == Grows::Unknown
    }

    fn value_at(g: &Graph, f: NodeId, p: [f64; 3]) -> f64 {
        let mut v = Vec::new();
        crate::eval::eval_points(&crate::tape::Tape::new(g, f), &crate::eval::Ctx::new(0.0, Vec::new()), &[p], &mut v);
        v[0]
    }

    fn c(g: &mut Graph, v: f64) -> NodeId {
        g.constant(v)
    }

    fn slab(g: &mut Graph, q: Var, lo: f64, hi: f64) -> NodeId {
        let q = g.var(q);
        let (lo, hi) = (c(g, lo), c(g, hi));
        let a = g.sub(lo, q);
        let b = g.sub(q, hi);
        g.max(a, b)
    }

    fn len(g: &mut Graph, xs: &[NodeId]) -> NodeId {
        let sq: Vec<NodeId> = xs.iter().map(|&a| g.un(UnOp::Square, a)).collect();
        let s = sq[1..].iter().fold(sq[0], |s, &q| g.add(s, q));
        g.un(UnOp::Sqrt, s)
    }

    fn cube_of_slabs(g: &mut Graph, lo: [f64; 3], hi: [f64; 3]) -> NodeId {
        let s: Vec<NodeId> = [Var::X, Var::Y, Var::Z].iter().enumerate().map(|(k, &v)| slab(g, v, lo[k], hi[k])).collect();
        let m = g.max(s[0], s[1]);
        g.max(m, s[2])
    }

    #[test]
    fn slabs_and_box_grow_alike() {
        let mut g = Graph::new();
        let slabs = cube_of_slabs(&mut g, [-1.0; 3], [1.0; 3]);
        assert!(matches!(grows(&g, slabs, 0.5), Grows::Within(_)));
        assert_eq!(grows(&g, slabs, -0.5), Grows::Exact);
        let e = exact(&mut g, slabs);
        assert_eq!(grows(&g, e, 0.5), Grows::Exact);
        let one = c(&mut g, 1.0);
        let q: Vec<NodeId> = [Var::X, Var::Y, Var::Z]
            .iter()
            .map(|&v| {
                let x = g.var(v);
                let a = g.un(UnOp::Abs, x);
                g.sub(a, one)
            })
            .collect();
        let m = g.bin(BinOp::Emax, q[0], q[1]);
        let bx = g.bin(BinOp::Emax, m, q[2]);
        assert_eq!(grows(&g, bx, 0.5), Grows::Exact);
        for p in [[1.4, 1.4, 0.0], [1.2, -1.3, 1.1], [0.2, 0.3, -0.1], [-3.0, 0.5, 2.0]] {
            assert_eq!(value_at(&g, e, p), value_at(&g, bx, p), "at {p:?}");
        }
    }

    #[test]
    fn primitives_are_distances() {
        let mut g = Graph::new();
        let (x, y, z) = (g.var(Var::X), g.var(Var::Y), g.var(Var::Z));
        let (r, h, big) = (c(&mut g, 2.0), c(&mut g, 3.0), c(&mut g, 5.0));
        let l3 = len(&mut g, &[x, y, z]);
        let sphere = g.sub(l3, r);
        let l2 = len(&mut g, &[x, y]);
        let rod = g.sub(l2, r);
        let az = g.un(UnOp::Abs, z);
        let cap = g.sub(az, h);
        let cyl = g.bin(BinOp::Emax, rod, cap);
        for (name, f) in [("sphere", sphere), ("cylinder", cyl)] {
            assert_eq!((grows(&g, f, 1.0), grows(&g, f, -1.0)), (Grows::Exact, Grows::Exact), "{name}");
        }
        let core = g.sub(l2, big);
        let circle = len(&mut g, &[core, z]);
        let torus = g.sub(circle, r);
        assert_eq!(grows(&g, torus, 1.0), Grows::Exact);
        assert_ne!(grows(&g, torus, -1.0), Grows::Exact);
        let mitred = g.max(rod, cap);
        assert_ne!(grows(&g, mitred, 1.0), Grows::Exact);
        let e = exact(&mut g, mitred);
        assert_eq!(grows(&g, e, 1.0), Grows::Exact);
    }

    /// On |p| - 1 sampled at spacing 1 the interpolant is 0 at (0, 0, 1) but 0.0742
    /// at (0.03, 0.03, 1.05), 0.0656 from there: growing by 0.07 misses it.
    #[test]
    fn samples_of_a_distance_are_never_shown_one() {
        let pts: Vec<f32> = (0..125).map(|l| crate::grid::ijk(l, [5; 3]).iter().map(|&i| (i as f64 - 2.0).powi(2)).sum::<f64>().sqrt() as f32 - 1.0).collect();
        let grid = |kind: &'static str| {
            let source = crate::grid::Source {
                what: "ball".into(),
                at: "test".into(),
                kind,
                res: 1.0,
                band: None,
                measured: None,
                note: None,
                unit: "mm",
                span: None,
                component: None,
                undecided: None,
            };
            std::sync::Arc::new(crate::grid::GridData::new([-2.0; 3], 1.0, [5; 3], pts.clone()).with_source(source))
        };
        let mut g = Graph::new();
        let [x, y, z] = [Var::X, Var::Y, Var::Z].map(|v| g.var(v));
        let f = g.grid(grid("redistance"), [x, y, z]);
        let (on, p) = (value_at(&g, f, [0.0, 0.0, 1.0]), value_at(&g, f, [0.03, 0.03, 1.05]));
        let near = (2.0 * 0.03f64.powi(2) + 0.05f64.powi(2)).sqrt();
        assert!(on == 0.0 && near < 0.07 && p > 0.07, "{on} {p} {near}");
        for kind in ["mesh", "redistance"] {
            let f = g.grid(grid(kind), [x, y, z]);
            let (three, nz) = (c(&mut g, 3.0), g.neg(z));
            let xm = g.sub(x, three);
            let moved = g.grid(grid(kind), [y, xm, nz]);
            let one = c(&mut g, 1.0);
            let grown = g.sub(f, one);
            for (f, d) in [(f, 0.07), (f, -0.5), (moved, 0.07), (grown, 0.5)] {
                assert_eq!(grows(&g, f, d), Grows::Sampled, "{kind} by {d}");
            }
        }
        let two = c(&mut g, 2.0);
        let x2 = g.mul(x, two);
        let scaled = g.grid(grid("mesh"), [x2, y, z]);
        let baked = g.grid(grid("bake"), [x, y, z]);
        let held = g.grid(std::sync::Arc::new(std::sync::Arc::try_unwrap(grid("mesh")).ok().unwrap().holding()), [x, y, z]);
        for f in [scaled, baked, held] {
            assert!(matches!(grows(&g, f, 0.5), Grows::Within(_) | Grows::Unknown));
        }
    }

    #[test]
    fn a_zero_kept_out_is_not_grown() {
        let mut g = Graph::new();
        let (zero, x) = (c(&mut g, 0.0), g.var(Var::X));
        let f = g.min(zero, x);
        let sheet = slab(&mut g, Var::X, 1.0, 1.0);
        assert_ne!(grows(&g, f, 1.0), Grows::Exact);
        assert_ne!(grows(&g, sheet, 1.0), Grows::Exact);
    }

    #[test]
    fn a_subtract_grows_past_its_mouth() {
        let mut g = Graph::new();
        let o = cube_of_slabs(&mut g, [0.0, 0.0, 0.0], [40.0, 40.0, 10.0]);
        let i = cube_of_slabs(&mut g, [10.0, 10.0, 5.0], [30.0, 30.0, 10.0]);
        let ni = g.neg(i);
        let pocket = g.max(o, ni);
        let e = exact(&mut g, pocket);
        assert_ne!(grows(&g, e, 1.0), Grows::Exact);
        assert_eq!(grows(&g, e, -1.0), Grows::Exact);
        let far = cube_of_slabs(&mut g, [50.0, 0.0, 0.0], [60.0, 10.0, 10.0]);
        let near = cube_of_slabs(&mut g, [-20.0, 0.0, 0.0], [-10.0, 10.0, 10.0]);
        let boxes = g.min(near, far);
        let boxes = exact(&mut g, boxes);
        assert_eq!(grows(&g, boxes, 1.0), Grows::Exact);
        let both = g.min(pocket, far);
        let both = exact(&mut g, both);
        assert_ne!(grows(&g, both, 1.0), Grows::Exact);
    }

    #[test]
    fn a_max_under_arithmetic_is_left_as_written() {
        let mut g = Graph::new();
        let a: Vec<NodeId> = [Var::X, Var::Y, Var::Z]
            .iter()
            .map(|&v| {
                let x = g.var(v);
                g.un(UnOp::Abs, x)
            })
            .collect();
        let m = g.max(a[0], a[1]);
        let m = g.max(m, a[2]);
        let one = c(&mut g, 1.0);
        let cube = g.sub(m, one);
        let e = exact(&mut g, cube);
        assert_eq!(value_at(&g, e, [0.9; 3]), value_at(&g, cube, [0.9; 3]));
        assert_ne!(grows(&g, e, 0.1), Grows::Exact);
    }

    #[test]
    fn computed_coefficients_are_not_read() {
        let mut g = Graph::new();
        let (x, y, t) = (g.var(Var::X), g.var(Var::Y), g.var(Var::T));
        let e = c(&mut g, 1e-4);
        let a = g.sub(x, e);
        let nx = g.neg(x);
        let wedge = |g: &mut Graph, k: NodeId| {
            let ky = g.mul(k, y);
            let s = g.add(nx, ky);
            let b = g.sub(s, e);
            g.max(a, b)
        };
        let k = c(&mut g, 5e-10);
        let w = wedge(&mut g, k);
        assert!(below(grows(&g, w, 1.0), 1.0));
        let one = c(&mut g, 1.0);
        let tp = g.add(one, t);
        let k = g.sub(tp, one);
        let w = wedge(&mut g, k);
        assert_ne!(reach(&g, w).grows((1.0, 1.0), 1.0), Grows::Exact);
        for v in [1.0000000000009, 2.0] {
            let k = c(&mut g, v);
            let kx = g.mul(k, x);
            let m = g.max(kx, y);
            assert!(below(grows(&g, kx, 1.0), 1.0 / v) && below(grows(&g, m, 1.0), 1.0 / v), "{v}");
        }
        let (va, vb) = (1.0000000000009, 0.9999999999991);
        let (ka, kb) = (c(&mut g, va), c(&mut g, vb));
        let ay = g.mul(ka, y);
        let m = g.max(x, ay);
        let f = g.bin(BinOp::Div, m, kb);
        assert!(below(grows(&g, f, -1.0), vb / va));
    }

    #[test]
    fn a_slope_is_the_kernels() {
        let mut g = Graph::new();
        let (x, y) = (g.var(Var::X), g.var(Var::Y));
        let (one, two, half) = (c(&mut g, 1.0), c(&mut g, 2.0), c(&mut g, 0.5));
        let m = g.min(x, y);
        let m2 = g.mul(two, m);
        let a = g.un(UnOp::Abs, m2);
        let f = g.sub(a, one);
        assert!(below(grows(&g, f, 0.2), 0.1));
        let hx = g.mul(half, x);
        let f = g.bin(BinOp::Emax, x, hx);
        assert!(below(grows(&g, f, 1.0), 1.0 / 1.25f64.sqrt()));
        let (k, big) = (c(&mut g, 1e-200), c(&mut g, 1e100));
        let kx = g.mul(k, x);
        let ak = g.un(UnOp::Abs, kx);
        let s = g.sub(ak, k);
        let s = g.mul(big, s);
        let s = g.mul(big, s);
        let f = g.mul(two, s);
        assert!(below(grows(&g, f, 0.5), 0.25));
        let sn = g.un(UnOp::Sin, x);
        let p = g.lipschitz(sn, one);
        assert!(below(grows(&g, p, 0.5), 0.5) && matches!(grows(&g, p, 0.5), Grows::Within(r) if r > 0.4999));
        let x2 = g.mul(two, x);
        let w = g.subst(p, &[(Var::X, x2)]);
        assert!(below(grows(&g, w, 0.5), 0.25));
    }

    #[test]
    fn a_radius_is_rounded_down() {
        // Scaled by 2^1000, where the residual cannot underflow.
        let big = 2f64.powi(1000);
        for (d, l) in [(1.0, 10.0), (2.728787161065714, 2.000000000000004), (0.3, 3.0), (1.0, 3.0), (2.3e-308, 2.5e-308), (2.3e-300, 2.5e-300)] {
            let Grows::Within(r) = Reach::default().grows((d, d), l) else { panic!() };
            let (d, l) = if d < 1e-200 { (d * big, l * big) } else { (d, l) };
            assert!(r.mul_add(l, -d) <= 0.0, "{d} / {l}: {r}");
        }
        assert_eq!(Reach::default().grows((-1.0, 1.0), 1.0), Grows::Unknown);
        assert_eq!(Reach::default().grows((0.0, 0.0), 1.0), Grows::Unknown);
    }

    #[test]
    fn a_halving_that_rounds_is_not_read() {
        // a = 2^-1074: halved in floats a/2 is 0, which would read max(x, a - x) as |x|.
        let mut g = Graph::new();
        let (x, y) = (g.var(Var::X), g.var(Var::Y));
        let a = c(&mut g, f64::from_bits(1));
        let ax = g.sub(a, x);
        let f = g.max(x, ax);
        let l = len(&mut g, &[f, y]);
        let lens = g.sub(l, a);
        assert_ne!(grows(&g, lens, f64::from_bits(1)), Grows::Exact);
    }
}
