//! Resolving a spin needs steps of at most sqrt(0.08 / (w^2 + |alpha|)): rotation held within
//! 1% of its unit entries, about 0.28 rad a step.

use super::bodies::weigh;
use super::{Group, M3, Model, Num, ROUNDING, Turn, V3, mul, mv, tr};
use ink_core::eval::Ctx;
use ink_core::graph::{Graph, NodeId, UnOp, Var};
use ink_core::interval::{I, add_o, add_up, mag, mul_o, mul_up, sqrt_up, sub_o};
use ink_core::v3::{cross, dot, norm};
use ink_kernel::rigid::Moments;
use ink_kernel::stop::Stopped;
use ink_lang::view::ModelView;
use ink_lang::{Doc, Value, Xf};
use std::collections::HashSet;

impl Turn {
    pub(super) fn of(d: &mut Doc, s: &Spin, eps: &[u32]) -> Turn {
        let frame = entries(&s.frame);
        let dt: Vec<NodeId> = frame.iter().map(|&e| d.derivative(e, Var::T)).collect();
        let dt2: Vec<NodeId> = dt.iter().map(|&e| d.derivative(e, Var::T)).collect();
        let timed = |d: &mut Doc, ns: &[NodeId]| -> [Num; 12] {
            let v: Vec<Num> = ns.iter().map(|&n| Num::timed(d, n)).collect();
            v.try_into().unwrap_or_else(|_| unreachable!("a placement's 12 numbers"))
        };
        let dq = (0..eps.len())
            .filter_map(|k| {
                let dk: Vec<NodeId> = frame.iter().map(|&e| d.derivative(e, Var::Param(eps[k]))).collect();
                dk.iter().any(|&x| d.g.constant_value(x) != Some(0.0)).then(|| (k, timed(d, &dk)))
            })
            .collect();
        let rad = d.g.constant(s.radians);
        let angle = d.g.mul(rad, s.angle);
        let rate = d.derivative(angle, Var::T);
        let acc = d.derivative(rate, Var::T);
        let along = (0..eps.len())
            .filter_map(|k| {
                let dk = d.derivative(angle, Var::Param(eps[k]));
                (d.g.constant_value(dk) != Some(0.0)).then(|| (k, Num::timed(d, dk)))
            })
            .collect();
        Turn {
            link: s.link.clone(),
            axis: s.turn_axis,
            frame: timed(d, &frame),
            dt: timed(d, &dt),
            dt2: timed(d, &dt2),
            dq,
            angle: Num::timed(d, angle),
            rate: Num::timed(d, rate),
            acc: Num::timed(d, acc),
            along,
        }
    }

    pub(super) fn solved(&self) -> bool {
        self.frame
            .iter()
            .chain(&self.dt)
            .chain(&self.dt2)
            .chain(self.dq.iter().flat_map(|(_, d)| d))
            .chain([&self.rate, &self.acc])
            .chain(self.along.iter().map(|(_, n)| n))
            .any(|n| matches!(n, Num::S(..)))
    }

    // In the frame's axes: w, w' = vee(R^T R'), vee(R^T R''); W = w + theta' e,
    // L = w' + theta'' e + theta' w x e.
    fn swung(&self, ctx: &Ctx, gravity: [f64; 3]) -> Swung {
        let r = m3(&self.frame, ctx);
        let w = ivee(itm(&r, &m3(&self.dt, ctx)));
        let wd = ivee(itm(&r, &m3(&self.dt2, ctx)));
        let lin = isub(itv(&r, &v3(&self.dt2, ctx)), itv(&r, &gravity.map(|x| mul_o(I::point(1000.0), I::point(x)))));
        let e: [I; 3] = std::array::from_fn(|k| I::point(f64::from(u8::from(k == self.axis))));
        let (rate, acc) = (self.rate.over(ctx), self.acc.over(ctx));
        let big = iadd(w, iscale(rate, e));
        let l = iadd(iadd(wd, iscale(acc, e)), iscale(rate, icross(w, e)));
        Swung { r, lin, e, big, l }
    }

    pub(super) fn reach(&self, ctx: &Ctx, gravity: [f64; 3], nq: usize) -> Vec<[f64; 3]> {
        let sw = self.swung(ctx, gravity);
        let zero = [I::point(0.0); 3];
        (0..nq)
            .map(|k| {
                let (ak, vk) = match self.dq.iter().find(|(l, _)| *l == k) {
                    Some((_, d)) => (ivee(itm(&sw.r, &m3(d, ctx))), itv(&sw.r, &v3(d, ctx))),
                    None => (zero, zero),
                };
                let tk = self.along.iter().find(|(l, _)| *l == k).map_or(I::point(0.0), |(_, n)| n.over(ctx));
                self.reach_of(&sw, ak, vk, tk)
            })
            .collect()
    }

    pub(super) fn reach_rigid(&self, ctx: &Ctx, gravity: [f64; 3], motions: &[([I; 3], [I; 3])]) -> Vec<[f64; 3]> {
        let sw = self.swung(ctx, gravity);
        motions.iter().map(|(w, v)| self.reach_of(&sw, itv(&sw.r, w), itv(&sw.r, v), I::point(0.0))).collect()
    }

    // Kane's effort's departure part: dh . c - nu^T dJ L - W^T dJ (nu x W), c = (a0 - g) x nu + v_k x L
    // + W x (W x v_k), nu = a_k + theta_k e; at any angle <= h|c_|_| + d2|x_|_||y_|_| + d1(|x_|_||y_e| + |y_|_||x_e|).
    fn reach_of(&self, sw: &Swung, ak: [I; 3], vk: [I; 3], tk: I) -> [f64; 3] {
        let Swung { lin, e, big, l, .. } = *sw;
        let (i, j, a) = ((self.axis + 1) % 3, (self.axis + 2) % 3, self.axis);
        let across = |x: [I; 3]| hypot_up(mag(x[i]), mag(x[j]));
        let nu = iadd(ak, iscale(tk, e));
        let c = iadd(iadd(icross(lin, nu), icross(vk, l)), icross(big, icross(big, vk)));
        let pairs = [(nu, l), (big, icross(nu, big))];
        let twice = pairs.iter().fold(0.0, |s, &(x, y)| add_up(s, mul_up(across(x), across(y))));
        let once = pairs.iter().fold(0.0, |s, &(x, y)| add_up(s, add_up(mul_up(across(x), mag(y[a])), mul_up(across(y), mag(x[a])))));
        [across(c), twice, once]
    }
}

#[derive(Clone, Copy)]
struct Swung {
    r: [[I; 3]; 3],
    lin: [I; 3],
    e: [I; 3],
    big: [I; 3],
    l: [I; 3],
}

// A part of 0 moves nothing even against an unbounded reach (0 * inf is NaN, not 0); NaN is unbounded.
pub(super) fn departs(dep: (f64, f64, f64), reach: [f64; 3]) -> f64 {
    let times = |d: f64, x: f64| if d == 0.0 { 0.0 } else { mul_up(d, x) };
    let b = add_up(add_up(times(dep.0, reach[0]), times(dep.1, reach[1])), times(dep.2, reach[2]));
    if b.is_nan() { f64::INFINITY } else { b }
}

pub(super) fn hypot_up(x: f64, y: f64) -> f64 {
    sqrt_up(add_up(mul_up(x, x), mul_up(y, y)))
}

fn m3(x: &[Num; 12], ctx: &Ctx) -> [[I; 3]; 3] {
    std::array::from_fn(|p| std::array::from_fn(|q| x[3 * p + q].over(ctx)))
}

fn v3(x: &[Num; 12], ctx: &Ctx) -> [I; 3] {
    std::array::from_fn(|p| x[9 + p].over(ctx))
}

impl Group {
    pub(super) fn moves(&self, dep: (f64, f64, f64), ctx: &Ctx, gravity: [f64; 3], nq: usize) -> Vec<f64> {
        if self.turn.solved() && ctx.t_span.is_some() {
            return vec![f64::INFINITY; nq];
        }
        self.turn.reach(ctx, gravity, nq).into_iter().map(|reach| mul_up(1e-6f64.next_up(), departs(dep, reach))).collect()
    }

    // Force <= h(|L| + |W|^2); moment <= h|a0 - g| + d2(|L_|_| + |W||W_|_|) + d1(|L| + |W|^2);
    // its axial part <= h|(a0 - g)_|_| + d1|L_|_| + |W_|_|(d2|W_|_| + d1|W_e|).
    pub(super) fn shakes(&self, (h, d2, d1): (f64, f64, f64), ctx: &Ctx, gravity: [f64; 3]) -> (f64, f64, f64) {
        if self.turn.solved() && ctx.t_span.is_some() {
            return (f64::INFINITY, f64::INFINITY, f64::INFINITY);
        }
        let Swung { lin, big, l, .. } = self.turn.swung(ctx, gravity);
        let size = |x: [I; 3]| x.iter().map(|c| mag(*c) * mag(*c)).sum::<f64>().sqrt();
        let (i, j) = ((self.turn.axis + 1) % 3, (self.turn.axis + 2) % 3);
        let across = |x: [I; 3]| mag(x[i]).hypot(mag(x[j]));
        let spin = size(l) + size(big) * size(big);
        // 0 * an unbounded motion is 0, not NaN.
        let times = |a: f64, b: f64| if a == 0.0 { 0.0 } else { a * b };
        let moment = times(h, size(lin)) + times(d2, across(l) + size(big) * across(big)) + times(d1, spin);
        let axial = times(h, across(lin)) + times(d1, across(l)) + across(big) * (times(d2, across(big)) + times(d1, mag(big[self.turn.axis])));
        let none = |b: f64| if b.is_nan() { f64::INFINITY } else { b };
        (none(1e-6 * times(h, spin)), none(1e-6 * moment), none(1e-6 * axial))
    }
}

fn iadd(a: [I; 3], b: [I; 3]) -> [I; 3] {
    std::array::from_fn(|k| add_o(a[k], b[k]))
}

fn isub(a: [I; 3], b: [I; 3]) -> [I; 3] {
    std::array::from_fn(|k| sub_o(a[k], b[k]))
}

fn iscale(s: I, a: [I; 3]) -> [I; 3] {
    a.map(|x| mul_o(s, x))
}

fn icross(a: [I; 3], b: [I; 3]) -> [I; 3] {
    std::array::from_fn(|k| {
        let (p, q) = ((k + 1) % 3, (k + 2) % 3);
        sub_o(mul_o(a[p], b[q]), mul_o(a[q], b[p]))
    })
}

fn itm(a: &[[I; 3]; 3], b: &[[I; 3]; 3]) -> [[I; 3]; 3] {
    std::array::from_fn(|i| std::array::from_fn(|j| (0..3).fold(I::point(0.0), |s, k| add_o(s, mul_o(a[k][i], b[k][j])))))
}

fn itv(a: &[[I; 3]; 3], v: &[I; 3]) -> [I; 3] {
    std::array::from_fn(|i| (0..3).fold(I::point(0.0), |s, k| add_o(s, mul_o(a[k][i], v[k]))))
}

fn ivee(w: [[I; 3]; 3]) -> [I; 3] {
    let half = I::point(0.5);
    [mul_o(half, sub_o(w[2][1], w[1][2])), mul_o(half, sub_o(w[0][2], w[2][0])), mul_o(half, sub_o(w[1][0], w[0][1]))]
}

pub(super) struct Spin {
    pub(super) rest: [NodeId; 12],
    pub(super) angle: NodeId,
    pub(super) radians: f64,
    pub(super) axis: (V3, V3),
    pub(super) round: bool,
    pub(super) link: String,
    pub(super) frame: Xf,
    pub(super) turn_axis: usize,
    pub(super) within: (M3, V3),
    pub(super) slack: f64,
}

pub(super) struct Turning {
    path: String,
    axis: usize,
    reads: Vec<NodeId>,
    angle: NodeId,
    radians: f64,
    below: Xf,
    child: Xf,
    frame: Xf,
    slack: f64,
}

fn entries(x: &Xf) -> [NodeId; 12] {
    std::array::from_fn(|k| if k < 9 { x.r[k / 3][k % 3] } else { x.t[k - 9] })
}

// Read as polynomials a solved value is a fixed number, so nothing through a solve is shown to turn.
fn reads_solved(g: &Graph, es: &[NodeId], solved: &[u32]) -> bool {
    es.iter().any(|&e| g.depends_on(e, |x| matches!(x, Var::Param(k) if solved.contains(&k))))
}

fn with_coordinates(v: &ModelView, eps: &[u32]) -> Ctx {
    eps.iter().fold(v.ctx.clone(), |c, &k| if c.p_spans.get(k).is_some() { c } else { c.with_band(k, (v.ctx.params[k as usize], v.ctx.params[k as usize])) })
}

fn chain(v: &mut ModelView, links: &[ink_lang::Link]) -> Xf {
    let mut above = v.doc.identity();
    for l in links {
        above = v.doc.compose(&l.at, &above);
    }
    above
}

// Joints first, so a body on a frame of both a joint and a WHERE's own turn rides the joint.
pub(super) fn turning(v: &mut ModelView, items: &[ink_lang::Item], changes: &dyn Fn(&Graph, NodeId) -> bool, eps: &[u32], solved: &[u32]) -> Vec<Turning> {
    let mut out: Vec<Turning> = Vec::new();
    for own_turns in [false, true] {
        for it in items {
            for (i, l) in it.links.iter().enumerate() {
                if out.iter().any(|t| t.path == l.path) {
                    continue;
                }
                let above = chain(v, &it.links[..i]);
                let child = v.doc.compose(&l.at, &above);
                let t = match (&l.joint, own_turns) {
                    (Some(j), false) if j.turn && changes(&v.doc.g, j.drive) => Turning {
                        path: l.path.clone(),
                        axis: j.axis,
                        reads: vec![j.drive],
                        angle: j.drive,
                        radians: std::f64::consts::PI / 180.0,
                        below: j.below,
                        child,
                        frame: v.doc.compose(&j.anchor, &above),
                        slack: 0.0,
                    },
                    (None, true) => {
                        let Some(o) = own(v, &l.at, changes, eps, solved) else { continue };
                        let frame = v.doc.compose(&o.frame, &above);
                        Turning { path: l.path.clone(), axis: o.axis, reads: o.reads, angle: o.angle, radians: 1.0, below: v.doc.identity(), child, frame, slack: o.slack }
                    }
                    _ => continue,
                };
                out.push(t);
            }
        }
    }
    out
}

struct Spins {
    link: String,
    axis: usize,
    frame: Xf,
    within: Xf,
    angle: NodeId,
    radians: f64,
    slack: f64,
}

pub(super) fn spin(
    v: &mut ModelView,
    it: &ink_lang::Item,
    density: Option<NodeId>,
    balanced: bool,
    changes: &dyn Fn(&Graph, NodeId) -> bool,
    turning: &[Turning],
    eps: &[u32],
    solved: &[u32],
) -> Option<Spin> {
    use ink_core::symmetry::{Order, turn_symmetry};
    let moves = |g: &Graph, x: &Xf| entries(x).iter().any(|&e| changes(g, e));
    let i = (0..it.links.len()).rev().find(|&k| moves(&v.doc.g, &it.links[k].at))?;
    let link = &it.links[i];
    let above = chain(v, &it.links[..i]);
    let mut c = v.doc.identity();
    for l in it.links[i + 1..].iter().rev() {
        c = v.doc.compose(&c, &l.at);
    }
    let Spins { link: path, axis, frame, within: c, angle, radians, slack } = match &link.joint {
        Some(j) if j.turn => Spins {
            link: link.path.clone(),
            axis: j.axis,
            frame: v.doc.compose(&j.anchor, &above),
            within: v.doc.compose(&c, &j.below),
            angle: j.drive,
            radians: std::f64::consts::PI / 180.0,
            slack: 0.0,
        },
        Some(_) => return None,
        None => match ride(v, &it.instance.as_ref()?.1, turning, eps, solved) {
            Some(t) => t,
            None => {
                let o = own(v, &link.at, changes, eps, solved)?;
                let frame = v.doc.compose(&o.frame, &above);
                Spins { link: link.path.clone(), axis: o.axis, frame, within: c, angle: o.angle, radians: 1.0, slack: o.slack }
            }
        },
    };
    if moves(&v.doc.g, &c) || !ink_kernel::rigid::turn_bounds(&v.doc.g, &c.r, &v.ctx).is_some_and(|b| b.skew <= ROUNDING) {
        return None;
    }
    let at = |n: NodeId| v.doc.scalar(n, &v.ctx);
    let (r, t): (M3, V3) = (std::array::from_fn(|i| std::array::from_fn(|j| at(c.r[i][j]))), std::array::from_fn(|i| at(c.t[i])));
    let point = mv(&tr(&r), &t).map(|x| -x);
    let near = ROUNDING * (1.0 + norm(t));
    let balanced_about = balanced && [r[axis][0], r[axis][1], point[0], point[1]].iter().all(|x| x.abs() <= near);
    let [x, y, z] = [Var::X, Var::Y, Var::Z].map(|k| v.doc.g.var(k));
    let onto_z = match axis {
        0 => [(Var::X, z), (Var::Y, x), (Var::Z, y)],
        1 => [(Var::X, y), (Var::Y, z), (Var::Z, x)],
        _ => [(Var::X, x), (Var::Y, y), (Var::Z, z)],
    };
    let mut round = |f: NodeId| {
        let Value::Field(h, _) = v.doc.to_world(&Value::Field(f, None), &c) else { return false };
        let h = v.doc.g.subst(h, &onto_z);
        matches!(turn_symmetry(&v.doc.g, h).order, Order::Every | Order::Of(3..))
    };
    let round = balanced_about || (round(it.shape) && density.is_none_or(round));
    let rest = entries(&v.doc.compose(&c, &frame));
    Some(Spin { rest, angle, radians, axis: (point, r[axis]), round, link: path, frame, turn_axis: axis, within: (r, t), slack })
}

struct Own {
    axis: usize,
    frame: Xf,
    angle: NodeId,
    reads: Vec<NodeId>,
    slack: f64,
}

fn own(v: &mut ModelView, at: &Xf, changes: &dyn Fn(&Graph, NodeId) -> bool, eps: &[u32], solved: &[u32]) -> Option<Own> {
    let r = at.r;
    let g = &v.doc.g;
    if reads_solved(g, r.as_flattened(), solved) {
        return None;
    }
    let angle = |g: &mut Graph, wound: &[(NodeId, i32)]| {
        let mut angle = g.constant(0.0);
        for &(a, m) in wound {
            let m = g.constant(f64::from(m));
            let x = g.mul(m, a);
            angle = g.add(angle, x);
        }
        angle
    };
    let exact = ink_kernel::rigid::turn_bounds(g, &r, &v.ctx).is_some_and(|b| b.skew == 0.0 && b.det.lo == 1.0 && b.det.hi == 1.0);
    let about = (0..3).find(|&k| {
        let (a, b) = ((k + 1) % 3, (k + 2) % 3);
        g.constant_value(r[k][k]) == Some(1.0) && [r[k][a], r[k][b], r[a][k], r[b][k]].iter().all(|&e| g.constant_value(e) == Some(0.0)) && changes(g, r[a][a])
    });
    if let Some(k) = about.filter(|_| exact) {
        let (a, b) = ((k + 1) % 3, (k + 2) % 3);
        let wound = ink_kernel::rigid::winding(g, r[a][a], r[b][a], &v.ctx)?;
        let id = v.doc.identity();
        let reads = wound.iter().map(|w| w.0).collect();
        return Some(Own { axis: k, frame: Xf { r: id.r, t: at.t }, angle: angle(&mut v.doc.g, &wound), reads, slack: 0.0 });
    }
    // r = C R_z(th): each row's first two entries are (C_j0 + i C_j1) e^(-i th), so C's are them
    // turned back by th, and its third column is r's.
    let over = with_coordinates(v, eps);
    let wound = ink_kernel::rigid::own_turn(g, &r, &over, |n| changes(g, n)).filter(|w| !w.is_empty())?;
    let g = &mut v.doc.g;
    let mut c = r;
    for row in &mut c {
        let (mut x, mut y) = (row[0], row[1]);
        for &(a, m) in &wound {
            let (cos, sin) = (g.un(UnOp::Cos, a), g.un(UnOp::Sin, a));
            let sin = if m > 0 { g.neg(sin) } else { sin };
            for _ in 0..m.unsigned_abs() {
                let (xc, ys, xs, yc) = (g.mul(x, cos), g.mul(y, sin), g.mul(x, sin), g.mul(y, cos));
                (x, y) = (g.sub(xc, ys), g.add(xs, yc));
            }
        }
        (row[0], row[1]) = (x, y);
    }
    let fixed: Vec<(f64, f64)> = c.iter().flatten().map(|&e| ink_kernel::rigid::nearly_constant(g, e, &over)).collect::<Option<_>>()?;
    let slack = fixed.iter().map(|f| f.1).fold(0.0, f64::max);
    if !(slack <= ROUNDING) {
        return None;
    }
    let k: Vec<NodeId> = fixed.iter().map(|f| g.constant(f.0)).collect();
    let back: Vec<(NodeId, i32)> = wound.iter().map(|&(a, m)| (a, -m)).collect();
    let reads = wound.iter().map(|w| w.0).collect();
    Some(Own { axis: 2, frame: Xf { r: std::array::from_fn(|i| std::array::from_fn(|j| k[3 * i + j])), t: at.t }, angle: angle(g, &back), reads, slack })
}

fn ride(v: &mut ModelView, x: &Xf, turning: &[Turning], eps: &[u32], solved: &[u32]) -> Option<Spins> {
    if reads_solved(&v.doc.g, &entries(x), solved) {
        return None;
    }
    let reach: HashSet<NodeId> = v.doc.g.reachable(&entries(x)).into_iter().collect();
    let over = with_coordinates(v, eps);
    for t in turning.iter().filter(|t| t.reads.iter().any(|n| reach.contains(n))) {
        let back = v.doc.inverse(&t.child);
        let seen = entries(&v.doc.compose(x, &back));
        if reads_solved(&v.doc.g, &seen, solved) {
            continue;
        }
        let Some(fixed) = seen.iter().map(|&e| ink_kernel::rigid::nearly_constant(&v.doc.g, e, &over)).collect::<Option<Vec<(f64, f64)>>>() else { continue };
        let size = 1.0 + fixed[9..].iter().map(|f| f.0 * f.0).sum::<f64>().sqrt();
        let slack = fixed.iter().enumerate().map(|(k, f)| f.1 / if k < 9 { 1.0 } else { size }).fold(0.0, f64::max);
        if !(slack <= ROUNDING) {
            continue;
        }
        let g = &mut v.doc.g;
        let k: Vec<NodeId> = fixed.iter().map(|f| g.constant(f.0)).collect();
        let seen = Xf { r: std::array::from_fn(|i| std::array::from_fn(|j| k[3 * i + j])), t: [k[9], k[10], k[11]] };
        return Some(Spins {
            link: t.path.clone(),
            axis: t.axis,
            frame: t.frame,
            within: v.doc.compose(&seen, &t.below),
            angle: t.angle,
            radians: t.radians,
            slack: slack + t.slack,
        });
    }
    None
}

type RoundInertia = (V3, M3, f64, f64, bool);

pub(super) fn own_round(v: &mut ModelView, shape: NodeId, rho: Option<NodeId>, m: &ink_kernel::query::Measured, (_, u): (V3, V3)) -> Result<Option<RoundInertia>, Stopped> {
    use ink_core::symmetry::{Order, nearly_about};
    let Some(k) = (0..3).find(|&k| (u[k].abs() - 1.0).abs() <= ROUNDING) else { return Ok(None) };
    if rho.is_some_and(|r| v.doc.g.depends_on(r, |x| matches!(x, Var::X | Var::Y | Var::Z))) {
        return Ok(None);
    }
    let Some(near) = nearly_about(&mut v.doc.g, shape, k) else { return Ok(None) };
    let every = match near.symmetry.order {
        Order::Every | Order::Of(3..) => true,
        Order::Of(2) => false,
        Order::Of(_) => return Ok(None),
    };
    let times = |m: Moments, k: f64| Moments { about: m.about, m: m.m.map(|x| k * x) };
    let mut core = m.moments();
    let mut parts: Vec<(Moments, f64)> = Vec::new();
    let (mut first, mut second) = (0.0, 0.0);
    for (part, sign) in [(near.added, 1.0), (near.cut, -1.0)] {
        let Some(part) = part else { continue };
        let Some(pm) = weigh(v, part, rho, true)? else { continue };
        let of = pm.moments();
        core = core.plus(&times(of, -sign));
        let size = |r: std::ops::Range<usize>| r.map(|j| pm.error(j).powi(2)).sum::<f64>().sqrt();
        let (d, mass) = (norm(std::array::from_fn(|k| of.about[k] - near.at[k])), pm.error(0).abs());
        first += size(1..4) + d * mass;
        second += size(4..10) + 2.0 * d * size(1..4) + d * d * mass;
        parts.push((of, sign));
    }
    let Some(p) = ink_kernel::rigid::mass_props(&core) else { return Ok(None) };
    let mut line = [0.0; 3];
    line[k] = 1.0;
    let along = (0..3).map(|j| (p.center[j] - near.at[j]) * line[j]).sum::<f64>();
    let centre: V3 = std::array::from_fn(|j| near.at[j] + along * line[j]);
    let inertia = match every {
        true => about_axis(p.mass, centre, &p.inertia, (near.at, line)).1,
        false => std::array::from_fn(|a| std::array::from_fn(|b| if (a == k) != (b == k) { 0.0 } else { p.inertia[a][b] })),
    };
    let half = 0.5 * (inertia[0][0] + inertia[1][1] + inertia[2][2]);
    let about = |a: usize, b: usize| (if a == b { half } else { 0.0 }) - inertia[a][b];
    let mut whole = Moments { about: centre, m: [p.mass, 0.0, 0.0, 0.0, about(0, 0), about(1, 1), about(2, 2), about(0, 1), about(1, 2), about(2, 0)] };
    for (of, sign) in parts {
        whole = whole.plus(&times(of, sign));
    }
    Ok(ink_kernel::rigid::mass_props(&whole).map(|p| (p.center, p.inertia, first, second + 2.0 * norm(std::array::from_fn(|k| p.center[k] - near.at[k])) * first, every)))
}

pub(super) fn round_part(inertia: &M3, u: V3) -> M3 {
    let (iu, trace) = (dot(u, mv(inertia, &u)), inertia[0][0] + inertia[1][1] + inertia[2][2]);
    std::array::from_fn(|a| std::array::from_fn(|b| iu * u[a] * u[b] + 0.5 * (trace - iu) * (if a == b { 1.0 } else { 0.0 } - u[a] * u[b])))
}

// The ring the centre's offset r sweeps about the line adds m r^2 (1 + u u^T) / 2.
pub(super) fn about_axis(mass: f64, c: V3, inertia: &M3, (o, u): (V3, V3)) -> (V3, M3) {
    let d: V3 = std::array::from_fn(|k| c[k] - o[k]);
    let along = dot(d, u);
    let r: V3 = std::array::from_fn(|k| d[k] - along * u[k]);
    let (iu, trace) = (dot(u, mv(inertia, &u)), inertia[0][0] + inertia[1][1] + inertia[2][2]);
    let ring = mass * dot(r, r);
    let i = std::array::from_fn(|a| {
        std::array::from_fn(|b| {
            let (uu, id) = (u[a] * u[b], if a == b { 1.0 } else { 0.0 });
            iu * uu + 0.5 * (trace - iu) * (id - uu) + 0.5 * ring * (id + uu)
        })
    });
    (std::array::from_fn(|k| o[k] + along * u[k]), i)
}

// A measure's error is no imbalance: each departure part within what the measure knows (or ROUNDING
// of its reach) is made round, else a wheel measured a hair off its axis reads m |c| w^2.
pub(super) fn known_round(mass: f64, c: V3, inertia: &M3, (o, u): (V3, V3), [known1, known2]: [f64; 2]) -> (V3, M3, [bool; 2]) {
    let d: V3 = std::array::from_fn(|k| c[k] - o[k]);
    let along = dot(d, u);
    let r: V3 = std::array::from_fn(|k| d[k] - along * u[k]);
    let half = 0.5 * (inertia[0][0] + inertia[1][1] + inertia[2][2]);
    let mut s: M3 = std::array::from_fn(|p| std::array::from_fn(|q| if p == q { half } else { 0.0 } - inertia[p][q]));
    let spread = s[0][0] + s[1][1] + s[2][2];
    let k = (0..3).min_by(|&a, &b| u[a].abs().total_cmp(&u[b].abs())).unwrap_or(0);
    let e1 = {
        let x: V3 = std::array::from_fn(|i| f64::from(u8::from(i == k)) - u[k] * u[i]);
        let n = norm(x);
        x.map(|v| v / n)
    };
    let e2 = cross(u, e1);
    let sa = |a: V3, b: V3| dot(a, mv(&s, &b));
    let (twice, once) = ([0.5 * (sa(e1, e1) - sa(e2, e2)), sa(e1, e2)], [sa(e1, u), sa(e2, u)]);
    let (reach1, reach2) = (mass * norm(d) + (mass * spread.max(0.0)).sqrt(), spread.abs() + mass * dot(d, d));
    let within = |v: f64, reach: f64, known: f64| v <= (ROUNDING * reach).max(known);
    let mut made = [false; 2];
    let mut center = c;
    let h = mass * norm(r);
    if within(h, reach1, known1) {
        made[0] |= h > 0.0;
        center = std::array::from_fn(|i| o[i] + along * u[i]);
    }
    let mut take = |x: f64, a: V3, b: V3| {
        (0..3).for_each(|p| (0..3).for_each(|q| s[p][q] -= x * (a[p] * b[q] + b[p] * a[q])));
    };
    if within(twice[0].hypot(twice[1]), reach2, known2) {
        made[1] |= twice != [0.0, 0.0];
        take(0.5 * twice[0], e1, e1);
        take(-0.5 * twice[0], e2, e2);
        take(twice[1], e1, e2);
    }
    if within(once[0].hypot(once[1]), reach2, known2) {
        made[1] |= once != [0.0, 0.0];
        take(once[0], e1, u);
        take(once[1], e2, u);
    }
    let trace = s[0][0] + s[1][1] + s[2][2];
    (center, std::array::from_fn(|p| std::array::from_fn(|q| if p == q { trace } else { 0.0 } - s[p][q])), made)
}

pub(super) fn spun(mass: f64, center: &V3, inertia: &mut M3, j: f64) {
    inertia[2][2] = j - mass * (center[0] * center[0] + center[1] * center[1]);
}

impl Model {
    fn unknown(&self, g: &Group) -> (f64, f64, f64) {
        g.members.iter().fold((0.0, 0.0, 0.0), |(h, d2, d1), &(_, b, _, _)| {
            let u = self.bodies[b].unknown;
            (h + u[0], d2 + u[1], d1 + u[1])
        })
    }

    pub(super) fn unknown_shakes(&self, r: usize, ctx: &Ctx, at: &Ctx) -> Vec<(f64, f64, V3)> {
        (0..self.groups.len())
            .filter(|&g| self.carries(r, g))
            .filter_map(|g| {
                let gr = &self.groups[g];
                let dep = self.unknown(gr);
                (dep != (0.0, 0.0, 0.0)).then(|| {
                    let (f, mo, _) = self.shaken_by(g, dep, ctx, at);
                    (f, mo, std::array::from_fn(|k| gr.turn.frame[9 + k].at(at)))
                })
            })
            .collect()
    }

    pub(super) fn shaken_by(&self, g: usize, dep: (f64, f64, f64), ctx: &Ctx, at: &Ctx) -> (f64, f64, f64) {
        let gr = &self.groups[g];
        Some(gr.shakes(dep, ctx, self.gravity)).filter(|(f, mo, ax)| f.is_finite() && mo.is_finite() && ax.is_finite()).unwrap_or_else(|| gr.shakes(dep, at, self.gravity))
    }

    pub(super) fn departures(&self, rest: &[bool], ctx: &Ctx, at: &Ctx) -> Vec<(usize, (f64, f64, f64))> {
        let mut out = Vec::new();
        for (g, gr) in self.groups.iter().enumerate() {
            let dep = self.departure(gr);
            if rest.get(g) == Some(&true) && dep != (0.0, 0.0, 0.0) {
                out.push((g, gr.shakes(dep, ctx, self.gravity)));
            }
            let unknown = self.unknown(gr);
            if unknown != (0.0, 0.0, 0.0) {
                out.push((g, self.shaken_by(g, unknown, ctx, at)));
            }
        }
        out
    }

    pub fn unknown_at(&self, r: usize, t: f64) -> Vec<(f64, f64, V3)> {
        let ctx = Ctx::new(t, self.params.clone());
        let mut out = self.unknown_shakes(r, &ctx, &ctx);
        if !self.balances.is_empty() {
            let m = self.at(t);
            let (f, mo) = self.spread(&m, &self.departures(&[], &ctx, &ctx)).r[r];
            if (f, mo) != (0.0, 0.0) {
                out.push((f, mo, std::array::from_fn(|k| m.reactions[r].frame[9 + k])));
            }
        }
        out
    }

    pub(super) fn unknown_moves(&self, ctx: &Ctx) -> Vec<f64> {
        let nq = self.coords.len();
        let at = Ctx { t_span: None, ..ctx.clone() };
        self.groups.iter().fold(vec![0.0; nq], |sum, gr| {
            let dep = self.unknown(gr);
            if dep == (0.0, 0.0, 0.0) {
                return sum;
            }
            let over = Some(gr.moves(dep, ctx, self.gravity, nq)).filter(|b| b.iter().all(|x| x.is_finite())).unwrap_or_else(|| gr.moves(dep, &at, self.gravity, nq));
            sum.iter().zip(over).map(|(x, y)| x + y).collect()
        })
    }

    pub(super) fn carries(&self, r: usize, g: usize) -> bool {
        self.groups[g].members.iter().any(|m| self.bodies[m.1].of.contains(&r))
    }

    pub(super) fn bounds(&self, steps: &[(f64, f64)], which: &[bool]) -> Vec<Vec<Vec<f64>>> {
        use rayon::prelude::*;
        let ctx = Ctx::new(0.0, self.params.clone());
        let nq = self.coords.len();
        let dep: Vec<(f64, f64, f64)> = self.groups.iter().map(|g| self.departure(g)).collect();
        steps
            .par_iter()
            .map(|&s| {
                let over = Ctx { t: ink_core::eval::span_mid(s), t_span: Some(s), ..ctx.clone() };
                self.groups.iter().zip(&dep).zip(which).filter(|(_, w)| **w).map(|((g, d), _)| g.moves(*d, &over, self.gravity, nq)).collect()
            })
            .collect()
    }

    // Each member's part within ROUNDING of its reach is dropped, then their sum within ROUNDING of the
    // parts summed, so a light member's real imbalance survives beside a heavy one's rounding.
    pub(super) fn departure(&self, g: &Group) -> (f64, f64, f64) {
        let (i, j, a) = ((g.turn.axis + 1) % 3, (g.turn.axis + 2) % 3, g.turn.axis);
        let (mut sum, mut summed) = ([[0.0f64; 2]; 3], [0.0f64; 3]);
        for &(_, b, r, t) in &g.members {
            let b = &self.bodies[b];
            let c: V3 = std::array::from_fn(|k| mv(&r, &b.center)[k] + t[k]);
            let half = 0.5 * (b.inertia[0][0] + b.inertia[1][1] + b.inertia[2][2]);
            let sc: M3 = std::array::from_fn(|p| std::array::from_fn(|q| if p == q { half } else { 0.0 } - b.inertia[p][q]));
            let sw = mul(&mul(&r, &sc), &tr(&r));
            let so = |p: usize, q: usize| sw[p][q] + b.mass * c[p] * c[q];
            let spread = sc[0][0] + sc[1][1] + sc[2][2];
            let (first, second) = (b.mass * norm(c) + (b.mass * spread.max(0.0)).sqrt(), spread.abs() + b.mass * dot(c, c));
            let parts = [([b.mass * c[i], b.mass * c[j]], first), ([0.5 * (so(i, i) - so(j, j)), so(i, j)], second), ([so(i, a), so(j, a)], second)];
            for (k, (v, reach)) in parts.into_iter().enumerate() {
                let m = v[0].hypot(v[1]);
                if m > ROUNDING * reach {
                    sum[k] = [sum[k][0] + v[0], sum[k][1] + v[1]];
                    summed[k] += m;
                }
            }
        }
        let past = |k: usize| {
            let x = sum[k][0].hypot(sum[k][1]);
            if x > ROUNDING * summed[k] { x } else { 0.0 }
        };
        (past(0), past(1), past(2))
    }
}
