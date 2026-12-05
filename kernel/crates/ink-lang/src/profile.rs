use crate::v2::{P, add, cross, dot, mul, norm, sub};

#[derive(Clone, Debug)]
pub(crate) enum T {
    Lin(f64, f64, f64, Option<Normal>),
    Disc(f64, f64, f64, Option<usize>),
    Max(Vec<T>),
    Neg(Box<T>),
    Min(Vec<T>),
}

fn unit(a: P) -> P {
    mul(a, 1.0 / norm(a))
}

fn rot(v: P, th: f64) -> P {
    [v[0] * th.cos() - v[1] * th.sin(), v[0] * th.sin() + v[1] * th.cos()]
}

fn ib(op: BinOp, a: I, b: I) -> I {
    ink_core::interval::bin(op, a, b).0
}

fn within_sweep(ua: P, uq: P, d: P) -> bool {
    let s = cross(ua, uq).signum();
    s * cross(ua, d) >= 0.0 && s * cross(d, uq) >= 0.0
}

fn right(a: P, b: P) -> P {
    let t = unit(sub(b, a));
    [t[1], -t[0]]
}

fn half(n: P, p: P, line: [usize; 2]) -> T {
    T::Lin(n[0], n[1], -dot(n, p), Some(Normal::Line(line[0], line[1])))
}

#[derive(Clone, Copy, Debug)]
pub(crate) enum Ob {
    Side { a: usize, b: usize, p: usize, on: bool },
    Along { p: usize, q: usize, a: usize, b: usize },
    Reach { e: usize, a: usize, b: usize },
    Turn { n: Normal, m: Normal },
    Sliver,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) enum Normal {
    Line(usize, usize),
    Arc(usize, usize),
    Toward(usize, usize),
}

#[derive(Default)]
pub(crate) struct Trace {
    pub(crate) obs: Vec<Ob>,
    pieces: usize,
}
#[derive(Clone, Copy, Debug)]
struct Arc {
    c: P,
    r: f64,
}

fn arc_of(a: P, q: P, b: f64) -> Arc {
    let e = sub(q, a);
    let l = norm(e);
    let s = b * l / 2.0; // signed sagitta, positive to the right
    let r = l * (1.0 + b * b) / (4.0 * b.abs());
    let rn = [e[1] / l, -e[0] / l];
    let apex = add(mul(add(a, q), 0.5), mul(rn, s));
    Arc { c: sub(apex, mul(rn, s.signum() * r)), r }
}

fn halve(a: P, q: P, b: f64) -> (P, f64) {
    let e = sub(q, a);
    let m = add(mul(add(a, q), 0.5), mul([e[1], -e[0]], b / 2.0));
    (m, b / (1.0 + (1.0 + b * b).sqrt()))
}

const QUARTER: f64 = 0.414_213_562_373_095_1; // tan(pi / 8): a quarter turn's bulge

fn sag_turn(r: f64, d: f64) -> f64 {
    if d >= 2.0 * r { std::f64::consts::PI } else { (1.0 - d / r).acos() }
}

fn sag_over(r: f64, d: f64) -> f64 {
    let q = ib(BinOp::Mul, I::point(0.5 * d), I::point(0.5 * d));
    let rest = ib(BinOp::Sub, ib(BinOp::Mul, I::point(r), I::point(r)), q);
    let root = if rest.lo > 0.0 { ink_core::interval::un(UnOp::Sqrt, rest).lo } else { 0.0 };
    ib(BinOp::Div, q, ib(BinOp::Add, I::point(r), I::point(root))).hi.min(r)
}

fn turn_out(r: [f64; 2], d: f64) -> f64 {
    let mut sum: Option<(I, I)> = None;
    for &r in r.iter().filter(|&&r| r > 0.0) {
        if d >= 2.0 * r {
            return 1.0;
        }
        let q = ib(BinOp::Div, I::point(d), I::point(r));
        let (c, s) = (ib(BinOp::Sub, I::point(1.0), q), ink_core::interval::un(UnOp::Sqrt, ib(BinOp::Mul, q, ib(BinOp::Sub, I::point(2.0), q))));
        sum = Some(match sum {
            None => (c, s),
            Some((c0, s0)) => (ib(BinOp::Sub, ib(BinOp::Mul, c0, c), ib(BinOp::Mul, s0, s)), ib(BinOp::Add, ib(BinOp::Mul, s0, c), ib(BinOp::Mul, c0, s))),
        });
    }
    match sum {
        None => 0.0,
        Some((c, _)) if c.hi <= 0.0 => 1.0,
        Some((_, s)) => s.lo.max(0.0),
    }
}

pub(crate) fn polygon(input: &[[f64; 3]]) -> Result<T, String> {
    let (f, lp, _) = build(input, allowance(input))?;
    Ok(T::Max(vec![f, lp.bounds()]))
}

pub(crate) fn polygon_box(input: &[[f64; 3]]) -> Result<(P, P), String> {
    let (_, lp, _) = build(input, allowance(input))?;
    Ok(lp.extent())
}

const ALLOWED: f64 = 100.0;

fn allowance<const N: usize>(input: &[[f64; N]]) -> f64 {
    let (mut lo, mut hi) = ([f64::MAX; 2], [f64::MIN; 2]);
    for p in input {
        for k in 0..2 {
            lo[k] = lo[k].min(p[k]);
            hi[k] = hi[k].max(p[k]);
        }
    }
    1e-9 * norm(sub(hi, lo)).max(1e-300)
}

fn corners<const N: usize>(input: &[[f64; N]], eps: f64) -> Vec<(usize, usize)> {
    let point = |i: usize| [input[i][0], input[i][1]];
    let mut runs: Vec<(usize, usize)> = Vec::new();
    for i in 0..input.len() {
        if let Some((first, last)) = runs.last_mut()
            && norm(sub(point(i), point(*first))) <= eps
        {
            *last = i;
        } else {
            runs.push((i, i));
        }
    }
    while runs.len() > 1 && norm(sub(point(runs[0].0), point(runs.last().unwrap().0))) <= eps {
        runs.pop();
    }
    runs
}

fn closes(n: usize, bs: &[f64]) -> Result<(), String> {
    if n < 2 || (n < 3 && bs.iter().all(|&b| b == 0.0)) {
        return Err(format!("a polygon needs 3 corners (or arcs to close it); it has {n}"));
    }
    Ok(())
}

fn chord_area(pts: &[P]) -> f64 {
    pts[1..].windows(2).map(|edge| cross(sub(edge[0], pts[0]), sub(edge[1], pts[0]))).sum()
}

fn build(input: &[[f64; 3]], eps: f64) -> Result<(T, Loop, Trace), String> {
    let indices = corners(input, eps);
    let pts: Vec<P> = indices.iter().map(|&(i, _)| [input[i][0], input[i][1]]).collect();
    let mut bs: Vec<f64> = indices.iter().map(|&(_, i)| input[i][2]).collect();
    let defs = indices.into_iter().map(|(i, _)| Def::Given(i)).collect();
    for i in 0..pts.len() {
        let l = norm(sub(pts[(i + 1) % pts.len()], pts[i]));
        if (bs[i] * l / 2.0).abs() <= eps {
            bs[i] = 0.0;
        }
    }
    closes(pts.len(), &bs)?;
    let ids = (0..pts.len() as u32).collect();
    let next = pts.len() as u32;
    let mut lp = Loop { pts, bs, eps, defs, ids, next };
    lp.split(|_, b| b.abs() > QUARTER * (1.0 + 1e-12));
    lp.merge_straight();
    if let Some((i, j, p)) = lp.meets() {
        let (a, b) = (lp.pts[i], lp.pts[j]);
        return Err(format!("the polygon crosses itself at ({}, {}): its edges from ({}, {}) and from ({}, {}) meet there", p[0], p[1], a[0], a[1], b[0], b[1]));
    }
    loop {
        if let Some((i, j)) = lp.crossing() {
            let sag = |e: usize| (lp.bs[e] * norm(sub(lp.pts[(e + 1) % lp.n()], lp.pts[e])) / 2.0).abs();
            let halve = [i, j].map(|e| (sag(e) > eps).then_some(e));
            if halve.iter().any(Option::is_some) {
                lp.split(|e, _| halve.contains(&Some(e)));
                continue;
            }
            let (a, b) = (lp.pts[i], lp.pts[j]);
            return Err(format!("the polygon crosses itself: its edges from ({}, {}) and from ({}, {}) meet", a[0], a[1], b[0], b[1]));
        }
        if lp.area() < 0.0 {
            lp.reverse();
        }
        let mut cuts = Vec::new();
        let mut tr = Trace::default();
        let root: Vec<usize> = (0..lp.pts.len()).collect();
        let f = lp.piece(&root, false, &[], &mut cuts, &mut tr)?;
        if cuts.is_empty() {
            return Ok((f, lp, tr));
        }
        if !lp.split_at(&cuts) {
            return Err("a polygon's arcs reach past the hull of their corners where the hull touches them (is the profile self-touching?)".into());
        }
    }
}

pub(crate) struct Loop {
    pts: Vec<P>,
    bs: Vec<f64>,
    eps: f64,
    pub(crate) defs: Vec<Def>,
    ids: Vec<u32>,
    next: u32,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) enum Def {
    Given(usize),
    Half,
    Touch(u32),
}

#[derive(Clone, Copy, Debug)]
pub(crate) struct Cut {
    e: usize,
    n: P,
    to: To,
}

#[derive(Clone, Copy, Debug)]
pub(crate) enum To {
    Pt(usize),
    Cut(usize),
}

struct Seg {
    a: P,
    n0: P,
    n1: P,
    kind: Kind,
    line: [usize; 2],
    hull: usize,
    edge: Option<usize>,
    src: [Normal; 2],
}

#[derive(Clone, Copy)]
enum Kind {
    Line,
    Lid,
    Out(Arc, P),
    Cut(Arc, P),
}

impl Loop {
    fn n(&self) -> usize {
        self.pts.len()
    }

    fn split(&mut self, which: impl Fn(usize, f64) -> bool) {
        let (mut pts, mut bs, mut defs, mut ids) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
        for i in 0..self.n() {
            let (a, q) = (self.pts[i], self.pts[(i + 1) % self.n()]);
            let mut stack = vec![(a, q, self.bs[i], which(i, self.bs[i]))];
            let mut out = Vec::new();
            while let Some((a, q, b, go)) = stack.pop() {
                if b != 0.0 && go {
                    let (m, h) = halve(a, q, b);
                    let more = h.abs() > QUARTER * (1.0 + 1e-12);
                    stack.push((m, q, h, more));
                    stack.push((a, m, h, more));
                } else {
                    out.push((a, b));
                }
            }
            for (k, (a, b)) in out.into_iter().enumerate() {
                pts.push(a);
                bs.push(b);
                if k == 0 {
                    defs.push(self.defs[i]);
                    ids.push(self.ids[i]);
                } else {
                    defs.push(Def::Half);
                    ids.push(self.next);
                    self.next += 1;
                }
            }
        }
        (self.pts, self.bs, self.defs, self.ids) = (pts, bs, defs, ids);
    }

    fn split_at(&mut self, cuts: &[Cut]) -> bool {
        let n = self.n();
        let ang = |u: P, v: P| cross(u, v).atan2(dot(u, v));
        let mut place: Vec<Option<f64>> = vec![None; cuts.len()];
        let mut id: Vec<u32> = vec![0; cuts.len()];
        for i in 0..n {
            let (a, q, b) = (self.pts[i], self.pts[(i + 1) % n], self.bs[i]);
            let mut here: Vec<(f64, usize)> = cuts.iter().enumerate().filter(|c| c.1.e == i && b != 0.0).map(|(k, c)| (ang(sub(a, arc_of(a, q, b).c), c.n), k)).collect();
            if here.is_empty() {
                continue;
            }
            let (arc, sweep) = (arc_of(a, q, b), 4.0 * b.atan());
            let gap = sag_turn(arc.r, 10.0 * self.eps);
            here.sort_by(|x, y| (x.0 * sweep.signum()).total_cmp(&(y.0 * sweep.signum())));
            let mut last: Option<(f64, u32)> = None;
            for (t, k) in here {
                id[k] = if t * sweep.signum() <= gap {
                    self.ids[i]
                } else if (sweep - t) * sweep.signum() <= gap {
                    self.ids[(i + 1) % n]
                } else if let Some((lt, li)) = last
                    && (t - lt).abs() <= gap
                {
                    li
                } else {
                    place[k] = Some(t);
                    self.next += 1;
                    last = Some((t, self.next - 1));
                    self.next - 1
                };
            }
        }
        if place.iter().all(Option::is_none) {
            return false;
        }
        let (mut pts, mut bs, mut defs, mut ids) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
        for i in 0..n {
            pts.push(self.pts[i]);
            defs.push(self.defs[i]);
            ids.push(self.ids[i]);
            let (a, q, b) = (self.pts[i], self.pts[(i + 1) % n], self.bs[i]);
            let mut at: Vec<(f64, usize)> = (0..cuts.len()).filter(|&k| cuts[k].e == i).filter_map(|k| place[k].map(|t| (t, k))).collect();
            if at.is_empty() {
                bs.push(b);
                continue;
            }
            let (arc, sweep) = (arc_of(a, q, b), 4.0 * b.atan());
            at.sort_by(|x, y| (x.0 * sweep.signum()).total_cmp(&(y.0 * sweep.signum())));
            let u = unit(sub(a, arc.c));
            let mut from = 0.0;
            for (t, k) in at {
                bs.push(((t - from) / 4.0).tan());
                pts.push(add(arc.c, mul(rot(u, t), arc.r)));
                defs.push(Def::Touch(match cuts[k].to {
                    To::Pt(j) => self.ids[j],
                    To::Cut(c) => id[c],
                }));
                ids.push(id[k]);
                from = t;
            }
            bs.push(((sweep - from) / 4.0).tan());
        }
        (self.pts, self.bs, self.defs, self.ids) = (pts, bs, defs, ids);
        true
    }

    fn merge_straight(&mut self) {
        let mut k = 0;
        while k < self.n() && self.n() > 3 {
            let n = self.n();
            let (ip, inx) = ((k + n - 1) % n, (k + 1) % n);
            let (a, b, c) = (self.pts[ip], self.pts[k], self.pts[inx]);
            let d = sub(c, a);
            if self.bs[ip] == 0.0
                && self.bs[k] == 0.0
                && norm(d) > self.eps
                && cross(d, sub(b, a)).abs() / norm(d) <= self.eps
                && dot(sub(b, a), d) > 0.0
                && dot(sub(c, b), d) > 0.0
            {
                self.pts.remove(k);
                self.bs.remove(k);
                self.defs.remove(k);
                self.ids.remove(k);
                k = k.saturating_sub(1);
            } else {
                k += 1;
            }
        }
    }

    fn area(&self) -> f64 {
        chord_area(&self.pts)
    }

    fn reverse(&mut self) {
        let n = self.n();
        let pts: Vec<P> = (0..n).map(|k| self.pts[n - 1 - k]).collect();
        let bs: Vec<f64> = (0..n).map(|k| -self.bs[(2 * n - 2 - k) % n]).collect();
        self.pts = pts;
        self.bs = bs;
        self.defs.reverse();
        self.ids.reverse();
    }

    fn meets(&self) -> Option<(usize, usize, P)> {
        let (n, eps) = (self.n(), self.eps);
        let drawn = |e: usize| {
            let (a, q, b) = (self.pts[e], self.pts[(e + 1) % n], self.bs[e]);
            (a, q, (b != 0.0).then(|| arc_of(a, q, b)), if b == 0.0 { mul(add(a, q), 0.5) } else { halve(a, q, b).0 })
        };
        // By unit directions, so products cannot underflow at any scale.
        let on = |e: usize, p: P| {
            let (a, q, arc, _) = drawn(e);
            match arc {
                None => {
                    let (d, l) = (unit(sub(q, a)), norm(sub(q, a)));
                    let t = dot(sub(p, a), d);
                    cross(d, sub(p, a)).abs() <= eps && t >= -eps && t <= l + eps
                }
                Some(o) => {
                    let (ua, uq, u) = (unit(sub(a, o.c)), unit(sub(q, o.c)), sub(p, o.c));
                    let (sg, w) = (cross(ua, uq).signum(), unit(u));
                    (norm(u) - o.r).abs() <= eps && sg * cross(ua, w) >= -eps / o.r && sg * cross(w, uq) >= -eps / o.r && dot(w, add(ua, uq)) > 0.0
                }
            }
        };
        let reach = |e: usize| {
            let (a, q, _, _) = drawn(e);
            let pad = (self.bs[e] * norm(sub(q, a)) / 2.0).abs() + eps;
            ([a[0].min(q[0]) - pad, a[1].min(q[1]) - pad], [a[0].max(q[0]) + pad, a[1].max(q[1]) + pad])
        };
        for i in 0..n {
            let (lo, hi) = reach(i);
            for j in i + 1..n {
                let (lo2, hi2) = reach(j);
                if lo[0] > hi2[0] || lo2[0] > hi[0] || lo[1] > hi2[1] || lo2[1] > hi[1] {
                    continue;
                }
                let shared: Vec<P> = [(j == i + 1).then(|| self.pts[j]), (i == (j + 1) % n).then(|| self.pts[i])].into_iter().flatten().collect();
                let (ei, ej) = (drawn(i), drawn(j));
                let mut cands = vec![ei.0, ei.1, ei.3, ej.0, ej.1, ej.3];
                match (ei.2, ej.2) {
                    (None, None) => {
                        let (d1, d2) = (sub(ei.1, ei.0), sub(ej.1, ej.0));
                        let den = cross(d1, d2);
                        if shared.is_empty() && den != 0.0 {
                            cands.push(add(ei.0, mul(d1, cross(sub(ej.0, ei.0), d2) / den)));
                        }
                    }
                    (None, Some(o)) | (Some(o), None) => {
                        let (a, q) = if ei.2.is_none() { (ei.0, ei.1) } else { (ej.0, ej.1) };
                        let u = unit(sub(q, a));
                        if let Some(&s) = shared.first() {
                            cands.push(sub(s, mul(u, 2.0 * dot(sub(s, o.c), u))));
                        } else {
                            let foot = add(a, mul(u, dot(sub(o.c, a), u)));
                            let h = norm(sub(foot, o.c));
                            if h <= o.r + eps {
                                let w = (o.r * o.r - h * h).max(0.0).sqrt();
                                cands.extend([add(foot, mul(u, w)), sub(foot, mul(u, w))]);
                            }
                        }
                    }
                    (Some(o1), Some(o2)) => {
                        let dc = sub(o2.c, o1.c);
                        let d = norm(dc);
                        if d <= eps {
                        } else if let Some(&s) = shared.first() {
                            let u = mul(dc, 1.0 / d);
                            let v = sub(s, o1.c);
                            cands.push(add(o1.c, sub(mul(u, 2.0 * dot(v, u)), v)));
                        } else if d <= o1.r + o2.r + eps && d >= (o1.r - o2.r).abs() - eps {
                            let u = mul(dc, 1.0 / d);
                            let a = (d * d + o1.r * o1.r - o2.r * o2.r) / (2.0 * d);
                            let h = (o1.r * o1.r - a * a).max(0.0).sqrt();
                            let m = add(o1.c, mul(u, a));
                            cands.extend([add(m, mul([-u[1], u[0]], h)), sub(m, mul([-u[1], u[0]], h))]);
                        }
                    }
                }
                let arcs: Vec<f64> = [ei.2, ej.2].iter().flatten().map(|o| o.r).collect();
                let apart = |p: P, s: P| {
                    let d = norm(sub(p, s));
                    d > 100.0 * eps && (arcs.is_empty() || arcs.iter().map(|&r| sag_over(r, d)).sum::<f64>() > 100.0 * eps)
                };
                if let Some(p) = cands.into_iter().find(|&p| shared.iter().all(|&s| apart(p, s)) && on(i, p) && on(j, p)) {
                    return Some((i, j, p));
                }
            }
        }
        None
    }

    fn crossing(&self) -> Option<(usize, usize)> {
        let n = self.n();
        if n < 3 {
            return Some((0, 1 % n));
        }
        let eps = self.eps;
        let side = |a: P, b: P, c: P| cross(sub(b, a), sub(c, a));
        for i in 0..n {
            let (a, b) = (self.pts[i], self.pts[(i + 1) % n]);
            for j in i + 1..n {
                let adjacent = j == i + 1 || (i == 0 && j == n - 1);
                let (c, d) = (self.pts[j], self.pts[(j + 1) % n]);
                if a[0].min(b[0]) > c[0].max(d[0]) + eps || c[0].min(d[0]) > a[0].max(b[0]) + eps || a[1].min(b[1]) > c[1].max(d[1]) + eps || c[1].min(d[1]) > a[1].max(b[1]) + eps
                {
                    continue;
                }
                if adjacent {
                    let (p, q, r) = if j == i + 1 { (a, b, d) } else { (c, a, b) };
                    let (u, v) = (sub(p, q), sub(r, q));
                    if cross(u, v).abs() <= eps * norm(u).max(norm(v)) && dot(u, v) > 0.0 {
                        return Some((i, j));
                    }
                    continue;
                }
                let (d1, d2, d3, d4) = (side(a, b, c), side(a, b, d), side(c, d, a), side(c, d, b));
                if d1 * d2 <= 0.0 && d3 * d4 <= 0.0 {
                    return Some((i, j));
                }
            }
        }
        for i in (0..n).filter(|&i| self.bs[i] != 0.0) {
            let (a, q) = (self.pts[i], self.pts[(i + 1) % n]);
            let (arc, out) = (arc_of(a, q, self.bs[i]), mul(right(a, q), self.bs[i].signum()));
            let depth = |p: P| dot(sub(p, a), out).min(arc.r - norm(sub(p, arc.c)));
            for j in 0..n {
                if j != i && j != (i + 1) % n && depth(self.pts[j]) > eps {
                    return Some((i, i));
                }
                if j == i || self.bs[j] == 0.0 {
                    continue;
                }
                let o = arc_of(self.pts[j], self.pts[(j + 1) % n], self.bs[j]);
                let (d, f) = (sub(q, a), sub(a, o.c));
                let (aa, bb, cc) = (dot(d, d), 2.0 * dot(f, d), dot(f, f) - o.r * o.r);
                let disc = bb * bb - 4.0 * aa * cc;
                if disc <= 0.0 {
                    continue;
                }
                let (ua, uq) = (sub(self.pts[j], o.c), sub(self.pts[(j + 1) % n], o.c));
                let sg = cross(ua, uq).signum();
                let on = |t: f64| {
                    let u = sub(add(a, mul(d, t)), o.c);
                    t * norm(d) > eps && (1.0 - t) * norm(d) > eps && sg * cross(ua, u) > 0.0 && sg * cross(u, uq) > 0.0
                };
                let (t1, t2) = ((-bb - disc.sqrt()) / (2.0 * aa), (-bb + disc.sqrt()) / (2.0 * aa));
                if on(t1) && on(t2) {
                    let m = unit(add(sub(add(a, mul(d, t1)), o.c), sub(add(a, mul(d, t2)), o.c)));
                    if depth(add(o.c, mul(m, o.r))) > eps {
                        return Some((i, j));
                    }
                }
            }
        }
        None
    }

    fn reach(&self, e: usize, n: P) -> f64 {
        let (a, q, b) = (self.pts[e], self.pts[(e + 1) % self.n()], self.bs[e]);
        let mut best = dot(n, a).max(dot(n, q));
        if b != 0.0 {
            let arc = arc_of(a, q, b);
            if within_sweep(sub(a, arc.c), sub(q, arc.c), n) {
                best = best.max(dot(n, arc.c) + arc.r);
            }
        }
        best
    }

    fn edge(&self, i: usize, j: usize) -> (usize, bool) {
        if (i + 1) % self.n() == j { (i, true) } else { (j, false) }
    }

    fn piece(&self, vs: &[usize], pocket: bool, within: &[(P, P, [usize; 2])], cuts: &mut Vec<Cut>, tr: &mut Trace) -> Result<T, String> {
        let p = |k: usize| self.pts[vs[k]];
        let m = vs.len();
        tr.pieces += 1;
        let mut chain: Vec<(usize, usize)> = (1..m).map(|k| (k - 1, k)).collect();
        if !pocket {
            chain.push((m - 1, 0));
        }
        let bulge = |a: usize, b: usize| {
            let (e, fwd) = self.edge(vs[a], vs[b]);
            (e, if fwd { self.bs[e] } else { -self.bs[e] })
        };
        for &(a, b) in &chain {
            let (e, bl) = bulge(a, b);
            if bl != 0.0 {
                tr.obs.extend(within.iter().map(|&(_, _, [a, b])| Ob::Reach { e, a, b }));
            }
        }
        let hull = {
            let pts: Vec<P> = (0..m).map(p).collect();
            let mut h = hull(&pts, self.eps);
            h.sort_unstable();
            h
        };
        if hull.len() < 3 {
            tr.obs.push(Ob::Sliver);
            return Ok(T::Lin(0.0, 0.0, 1.0, None));
        }
        let h = hull.len();
        for k in 0..h {
            let (a, b, c) = (vs[hull[k]], vs[hull[(k + 1) % h]], vs[hull[(k + h - 1) % h]]);
            let side = |q: usize| cross(sub(self.pts[b], self.pts[a]), sub(self.pts[q], self.pts[a])).abs() <= self.eps * norm(sub(self.pts[b], self.pts[a]));
            tr.obs.extend(vs.iter().filter(|&&q| q != a && q != b).map(|&q| Ob::Side { a, b, p: q, on: side(q) }));
            if h > 3 {
                tr.obs.push(Ob::Side { a: b, b: c, p: a, on: false });
            }
        }
        let lines: Vec<(P, P, [usize; 2])> = (0..h).map(|k| (right(p(hull[k]), p(hull[(k + 1) % h])), p(hull[k]), [vs[hull[k]], vs[hull[(k + 1) % h]]])).collect();
        let mut segs: Vec<Seg> = Vec::new();
        let mut pockets: Vec<Vec<usize>> = Vec::new();
        for k in 0..h {
            let (s, f) = (hull[k], hull[(k + 1) % h]);
            let wrap = k + 1 == h;
            let run: Vec<usize> = if wrap { (s..m).chain(0..=f).collect() } else { (s..=f).collect() };
            let (a, b) = (p(s), p(f));
            let n = right(a, b);
            let line = [vs[s], vs[f]];
            let flat = [Normal::Line(vs[s], vs[f]); 2];
            if pocket && wrap && s == m - 1 && f == 0 {
                segs.push(Seg { a, n0: n, n1: n, kind: Kind::Lid, line, hull: k, edge: None, src: flat });
                continue;
            }
            let on_line = (run.len() == 2 || run.windows(2).all(|w| bulge(w[0], w[1]).1 <= 0.0))
                && run[1..run.len() - 1].iter().all(|&i| dot(sub(p(i), a), n).abs() <= self.eps)
                && run.windows(2).all(|w| dot(sub(p(w[1]), p(w[0])), sub(b, a)) > 0.0);
            if !on_line {
                pockets.push(run.iter().rev().map(|&i| vs[i]).collect());
                segs.push(Seg { a, n0: n, n1: n, kind: Kind::Line, line, hull: k, edge: None, src: flat });
                continue;
            }
            for w in run.windows(2) {
                let (i, j) = (vs[w[0]], vs[w[1]]);
                tr.obs.push(Ob::Along { p: i, q: j, a: vs[s], b: vs[f] });
                let (pi, pj) = (self.pts[i], self.pts[j]);
                let (e, bl) = bulge(w[0], w[1]);
                let seg = if bl == 0.0 {
                    Seg { a: pi, n0: n, n1: n, kind: Kind::Line, line, hull: k, edge: Some(e), src: flat }
                } else {
                    let arc = arc_of(pi, pj, bl);
                    if bl > 0.0 {
                        let (n0, n1) = (unit(sub(pi, arc.c)), unit(sub(pj, arc.c)));
                        Seg { a: pi, n0, n1, kind: Kind::Out(arc, n), line, hull: k, edge: Some(e), src: [Normal::Arc(e, i), Normal::Arc(e, j)] }
                    } else {
                        let (n0, n1) = (unit(sub(arc.c, pi)), unit(sub(arc.c, pj)));
                        Seg { a: pi, n0, n1, kind: Kind::Cut(arc, n), line, hull: k, edge: Some(e), src: [Normal::Toward(e, i), Normal::Toward(e, j)] }
                    }
                };
                segs.push(seg);
            }
        }
        let ns = segs.len();
        let mut relax: Vec<Vec<(P, P, Normal)>> = vec![Vec::new(); ns];
        let mut free: Vec<[Option<(P, Normal)>; 2]> = vec![[None; 2]; ns];
        let slack = 100.0 * self.eps;
        let place = |v: usize| vs.iter().position(|&x| x == v).expect("a seg's point is the piece's");
        for k in 0..ns {
            let Kind::Out(arc, _) = segs[k].kind else { continue };
            let (ip, inx) = ((k + ns - 1) % ns, (k + 1) % ns);
            let meets = |u: P, v: P, r: f64| cross(u, v) >= -turn_out([r, 0.0], slack) && dot(u, v) > 0.0;
            let past = -sag_turn(arc.r, slack).sin();
            match segs[inx].kind {
                Kind::Cut(b, c) if meets(segs[k].n1, segs[inx].n0, arc.r.max(b.r)) && cross(segs[k].n1, c) < past => {
                    relax[inx].push((segs[k].n1, segs[inx].a, segs[k].src[1]));
                    free[k][1] = Some((segs[inx].n0, segs[inx].src[0]));
                }
                Kind::Line if segs[inx].edge.is_none() && cross(segs[k].n1, segs[inx].n0) < past => {
                    let at = place(segs[inx].line[0]);
                    let (_, bl) = bulge(at, (at + 1) % m);
                    let n = right(p(at), p((at + 1) % m));
                    if bl == 0.0 && meets(segs[k].n1, n, arc.r) {
                        let src = Normal::Line(vs[at], vs[(at + 1) % m]);
                        relax[inx].push((n, p(at), src));
                        free[k][1] = Some((n, src));
                    }
                }
                _ => {}
            }
            match segs[ip].kind {
                Kind::Cut(b, c) if meets(segs[ip].n1, segs[k].n0, arc.r.max(b.r)) && cross(c, segs[k].n0) < past => {
                    relax[ip].push((segs[k].n0, segs[k].a, segs[k].src[0]));
                    free[k][0] = Some((segs[ip].n1, segs[ip].src[1]));
                }
                Kind::Line if segs[ip].edge.is_none() && cross(segs[ip].n0, segs[k].n0) < past => {
                    let at = place(segs[ip].line[1]);
                    let (_, bl) = bulge((at + m - 1) % m, at);
                    let n = right(p((at + m - 1) % m), p(at));
                    if bl == 0.0 && meets(n, segs[k].n0, arc.r) {
                        let src = Normal::Line(vs[(at + m - 1) % m], vs[at]);
                        relax[ip].push((n, p(at), src));
                        free[k][0] = Some((n, src));
                    }
                }
                _ => {}
            }
        }
        let pokes: Vec<usize> = chain
            .iter()
            .filter_map(|&(a, b)| {
                let (e, bl) = bulge(a, b);
                let own = segs.iter().position(|s| s.edge == Some(e));
                (bl > 0.0
                    && lines.iter().enumerate().any(|(k, &(n, q, _))| {
                        let skip = own.is_some_and(|s| {
                            segs[s].hull == k || (free[s][1].is_some() && segs[(s + 1) % ns].hull == k) || (free[s][0].is_some() && segs[(s + ns - 1) % ns].hull == k)
                        });
                        !skip && self.reach(e, n) - dot(n, q) > 100.0 * self.eps
                    }))
                .then_some(e)
            })
            .collect();
        let mut turns: Vec<usize> = Vec::new();
        for k in 0..ns {
            let Kind::Out(arc, _) = segs[k].kind else { continue };
            for end in [0, 1] {
                let o = if end == 1 { (k + 1) % ns } else { (k + ns - 1) % ns };
                let nb = &segs[o];
                let (theirs, r) = match (free[k][end], nb.kind) {
                    (Some((n, _)), _) => (n, 0.0),
                    (None, Kind::Cut(_, c)) => (c, 0.0),
                    (None, Kind::Out(b, _)) => (if end == 1 { nb.n0 } else { nb.n1 }, b.r),
                    (None, _) => (nb.n0, 0.0),
                };
                let mine = if end == 1 { segs[k].n1 } else { segs[k].n0 };
                let sin = if end == 1 { cross(mine, theirs) } else { cross(theirs, mine) };
                // Each normal is within a few ulps of the emitted geometry's, so their cross is within TOL.
                const TOL: f64 = 64.0 * f64::EPSILON;
                let s = turn_out([arc.r, r], slack);
                if !(sin >= TOL || (sin >= TOL - s && dot(mine, theirs) > 0.0)) {
                    turns.extend(segs[k].edge);
                    if let Kind::Out(..) = nb.kind {
                        turns.extend(nb.edge);
                    }
                }
            }
        }
        if !pokes.is_empty() || !turns.is_empty() {
            let pts: Vec<P> = (0..m).map(p).collect();
            let arcs: Vec<(usize, Arc, usize, usize)> = chain
                .iter()
                .filter_map(|&(a, b)| {
                    let (e, bl) = bulge(a, b);
                    (bl > 0.0).then(|| (e, arc_of(p(a), p(b), bl), a, b))
                })
                .collect();
            let touch = hull_contacts(&pts, &arcs, self.eps);
            let mut keep: Vec<bool> = touch.iter().map(|c| pokes.contains(&c.e) || turns.contains(&c.e)).collect();
            if !pokes.is_empty() && !keep.contains(&true) {
                keep.iter_mut().for_each(|k| *k = true);
            }
            for k in 0..touch.len() {
                if keep[k]
                    && let To::Cut(o) = touch[k].to
                {
                    keep[o] = true;
                }
            }
            if keep.contains(&true) {
                let base = cuts.len();
                let renum: Vec<usize> = keep
                    .iter()
                    .scan(0, |n, &k| {
                        let at = *n;
                        *n += k as usize;
                        Some(at)
                    })
                    .collect();
                cuts.extend(touch.iter().zip(&keep).filter(|c| *c.1).map(|(c, _)| Cut {
                    e: c.e,
                    n: c.n,
                    to: match c.to {
                        To::Pt(i) => To::Pt(vs[i]),
                        To::Cut(o) => To::Cut(base + renum[o]),
                    },
                }));
                return Ok(T::Lin(0.0, 0.0, 1.0, None));
            }
            if !pokes.is_empty() {
                return Err("a polygon's arcs reach past the hull of their corners, which touches none of them (is the profile self-touching?)".into());
            }
        }
        let mut children = Vec::with_capacity(pockets.len());
        for c in &pockets {
            children.push(self.piece(c, true, &lines, cuts, tr)?);
        }
        let from = |q: &Seg, end: usize| if let Kind::Cut(..) = q.kind { Normal::Line(q.line[0], q.line[1]) } else { q.src[end] };
        for k in 0..ns {
            if let Kind::Out(..) = segs[k].kind {
                let (pv, nx) = (&segs[(k + ns - 1) % ns], &segs[(k + 1) % ns]);
                tr.obs.push(Ob::Turn { n: free[k][0].map_or(from(pv, 1), |f| f.1), m: segs[k].src[0] });
                tr.obs.push(Ob::Turn { n: segs[k].src[1], m: free[k][1].map_or(from(nx, 0), |f| f.1) });
            }
        }
        let give_way = |h: T, r: &[(P, P, Normal)]| {
            if r.is_empty() {
                return h;
            }
            let mut give = vec![h];
            give.extend(r.iter().map(|&(t, q, src)| T::Lin(t[0], t[1], -dot(t, q), Some(src))));
            T::Min(give)
        };
        let mut terms: Vec<T> = Vec::with_capacity(2 * ns + children.len());
        for (s, r) in segs.iter().zip(&relax) {
            match s.kind {
                Kind::Lid => {}
                Kind::Line => terms.push(give_way(half(s.n0, s.a, s.line), r)),
                Kind::Cut(arc, n) => {
                    terms.push(T::Neg(Box::new(T::Disc(arc.c[0], arc.c[1], arc.r, s.edge))));
                    terms.push(give_way(half(n, s.a, s.line), r));
                }
                Kind::Out(arc, n) => {
                    terms.push(T::Min(vec![half(n, s.a, s.line), T::Disc(arc.c[0], arc.c[1], arc.r, s.edge)]));
                }
            }
        }
        terms.extend(children.into_iter().map(|c| T::Neg(Box::new(c))));
        Ok(T::Max(terms))
    }

    fn bounds(&self) -> T {
        let (lo, hi) = self.extent();
        box_of(lo, hi)
    }

    fn extent(&self) -> (P, P) {
        extent(&self.pts, &self.bs, 100.0 * self.eps)
    }
}

fn box_of(lo: P, hi: P) -> T {
    T::Max(vec![T::Lin(1.0, 0.0, -hi[0], None), T::Lin(-1.0, 0.0, lo[0], None), T::Lin(0.0, 1.0, -hi[1], None), T::Lin(0.0, -1.0, lo[1], None)])
}

// Arc bounds include rounding allowance when an axis lies just outside the sweep.
fn extent(pts: &[P], bs: &[f64], d: f64) -> (P, P) {
    let n = pts.len();
    let (mut lo, mut hi) = ([f64::MAX; 2], [f64::MIN; 2]);
    let mut take = |p: [I; 2]| {
        for k in 0..2 {
            lo[k] = lo[k].min(p[k].lo);
            hi[k] = hi[k].max(p[k].hi);
        }
    };
    let iv = |op: BinOp, a: f64, b: f64| ib(op, I::point(a), I::point(b));
    for i in 0..n {
        let (a, q, b) = (pts[i], pts[(i + 1) % n], bs[i]);
        take([I::point(a[0]), I::point(a[1])]);
        if b != 0.0 {
            let arc = arc_of(a, q, b);
            let (ua, uq) = (sub(a, arc.c), sub(q, arc.c));
            for d in [[1.0, 0.0], [0.0, 1.0], [-1.0, 0.0], [0.0, -1.0]] {
                if within_sweep(ua, uq, d) {
                    take([iv(BinOp::Add, arc.c[0], d[0] * arc.r), iv(BinOp::Add, arc.c[1], d[1] * arc.r)]);
                }
            }
        }
    }
    let grow = |v: f64, op: BinOp| iv(op, v, d);
    ([grow(lo[0], BinOp::Sub).lo, grow(lo[1], BinOp::Sub).lo], [grow(hi[0], BinOp::Add).hi, grow(hi[1], BinOp::Add).hi])
}

fn hull(pts: &[P], eps: f64) -> Vec<usize> {
    let mut order: Vec<usize> = (0..pts.len()).collect();
    order.sort_by(|&a, &b| pts[a][0].total_cmp(&pts[b][0]).then(pts[a][1].total_cmp(&pts[b][1])));
    let drop = |o: usize, a: usize, b: usize| {
        let (u, v) = (sub(pts[a], pts[o]), sub(pts[b], pts[o]));
        let c = cross(u, v) / norm(v).max(1e-300);
        c <= 0.0 || (c <= eps && dot(u, v) > 0.0 && dot(u, v) < dot(v, v))
    };
    let mut lower: Vec<usize> = Vec::new();
    for &i in &order {
        while lower.len() >= 2 && drop(lower[lower.len() - 2], lower[lower.len() - 1], i) {
            lower.pop();
        }
        lower.push(i);
    }
    let mut upper: Vec<usize> = Vec::new();
    for &i in order.iter().rev() {
        while upper.len() >= 2 && drop(upper[upper.len() - 2], upper[upper.len() - 1], i) {
            upper.pop();
        }
        upper.push(i);
    }
    lower.pop();
    upper.pop();
    lower.extend(upper);
    lower
}

fn hull_contacts(pts: &[P], arcs: &[(usize, Arc, usize, usize)], eps: f64) -> Vec<Cut> {
    use std::f64::consts::{PI, TAU};
    let angle = |v: P| v[1].atan2(v[0]);
    let span: Vec<(f64, f64)> = arcs
        .iter()
        .map(|(_, c, a, b)| {
            let (u, v) = (sub(pts[*a], c.c), sub(pts[*b], c.c));
            (angle(u), cross(u, v).atan2(dot(u, v)).rem_euclid(TAU))
        })
        .collect();
    let part = |from: f64, len: f64, t0: f64, sw: f64| {
        let s = (from - t0).rem_euclid(TAU);
        [s, s - TAU].map(|s| (s.max(0.0), (s + len).min(sw))).into_iter().filter(|(lo, hi)| lo < hi)
    };
    let mut out: Vec<(usize, f64, To)> = Vec::new();
    for (k, &(_, c, a, b)) in arcs.iter().enumerate() {
        let (t0, sw) = span[k];
        let mut beat: Vec<(f64, f64, To)> = Vec::new();
        for (j, &q) in pts.iter().enumerate() {
            let v = sub(q, c.c);
            if j != a && j != b && norm(v) - c.r > eps {
                let w = (c.r / norm(v)).acos();
                beat.extend(part(angle(v) - w, 2.0 * w, t0, sw).map(|(lo, hi)| (lo, hi, To::Pt(j))));
            }
        }
        for (k2, &(_, d, ..)) in arcs.iter().enumerate() {
            let e = sub(d.c, c.c);
            if k2 == k || norm(e) + d.r - c.r <= eps {
                continue;
            }
            let w = if d.r - c.r >= norm(e) { PI } else { ((c.r - d.r) / norm(e)).clamp(-1.0, 1.0).acos() };
            for (lo, hi) in part(angle(e) - w, 2.0 * w, t0, sw) {
                for (l2, h2) in part(span[k2].0, span[k2].1, t0, sw) {
                    if lo.max(l2) < hi.min(h2) {
                        beat.push((lo.max(l2), hi.min(h2), To::Cut(k2)));
                    }
                }
            }
        }
        beat.sort_by(|x, y| x.0.total_cmp(&y.0));
        let gap = sag_turn(c.r, 10.0 * eps);
        let mut at = |u: f64, to: To| {
            if u > gap && u < sw - gap {
                out.push((k, t0 + u, to));
            }
        };
        let mut run: Option<(f64, To)> = None;
        for &(lo, hi, to) in &beat {
            match run {
                Some((h, _)) if lo <= h => {
                    if hi > h {
                        run = Some((hi, to));
                    }
                }
                _ => {
                    if let Some((h, t)) = run {
                        at(h, t);
                    }
                    at(lo, to);
                    run = Some((hi, to));
                }
            }
        }
        if let Some((h, t)) = run {
            at(h, t);
        }
    }
    out.iter()
        .map(|&(k, t, to)| Cut {
            e: arcs[k].0,
            n: [t.cos(), t.sin()],
            to: match to {
                To::Pt(i) => To::Pt(i),
                To::Cut(j) => out
                    .iter()
                    .position(|&(o, ot, oto)| o == j && matches!(oto, To::Cut(x) if x == k) && ((ot - t + PI).rem_euclid(TAU) - PI).abs() <= 1e-9)
                    .map_or_else(|| To::Pt(if (t - span[j].0).rem_euclid(TAU) < span[j].1 / 2.0 { arcs[j].2 } else { arcs[j].3 }), To::Cut),
            },
        })
        .collect()
}

use super::*;
use ink_core::interval::I;
use walls::Walls;

const MOVING: &str = "constants and params work here; x, y, z and t do not. A profile whose walls lean with z (a mould's draft) \
                      is its profile at z = 0 drafted: (polygon pts drafts z0 z1), each wall leaning out by its angle (degrees; one \
                      for all, or one an edge) over z0..z1; a corner rounded (vec u v bulge round) keeps its radius as its walls lean";

#[derive(Default)]
pub(crate) struct Solved {
    flat: Memo<Result<T, String>>,
    drafted: Memo<Result<(Walls, walls::Drafted), String>>,
}

type Memo<V> = std::sync::Mutex<HashMap<Vec<u64>, std::sync::Arc<V>>>;

impl Solved {
    fn of<V>(memo: Option<&Memo<V>>, key: Vec<u64>, make: impl FnOnce() -> V) -> std::sync::Arc<V> {
        let Some(memo) = memo else { return std::sync::Arc::new(make()) };
        let lock = || memo.lock().unwrap_or_else(std::sync::PoisonError::into_inner);
        if let Some(v) = lock().get(&key) {
            return v.clone();
        }
        let v = std::sync::Arc::new(make());
        lock().entry(key).or_insert(v).clone()
    }
}

struct Span<'a> {
    z0: f64,
    z1: f64,
    ta: f64,
    tb: f64,
    zc: NodeId,
    xc: NodeId,
    yc: NodeId,
    lo: P,
    hi: P,
    mv: &'a walls::Moving,
}

fn unit_scale(rate: f64, dz: f64) -> f64 {
    ink_core::interval::inv_norm_down(&[1.0, if rate == 0.0 { 0.0 } else { (rate / dz).next_up() }])
}

fn unbounded(sp: &Span) -> String {
    format!(
        "the drafted polygon over z = {}..{}: a curve's rate has no bound over part of the span (its walls meet, or a hull line touches its arc, too nearly tangentially there): give them one draft, or shorten the span",
        sp.z0, sp.z1
    )
}

#[derive(Clone, Copy, PartialEq, Debug)]
enum Side {
    Below,
    Above,
}

impl Side {
    fn flip(self) -> Side {
        if self == Side::Below { Side::Above } else { Side::Below }
    }
}

#[derive(Default)]
struct OffAxis {
    affine: HashMap<NodeId, Option<[I; 4]>>,
    side: HashMap<NodeId, Option<Side>>,
    done: HashMap<NodeId, NodeId>,
}

fn positive(g: &ink_core::graph::Graph, n: NodeId) -> Option<f64> {
    g.as_const(n).filter(|&k| k > 0.0 && k.is_finite())
}

impl OffAxis {
    fn affine(&mut self, g: &ink_core::graph::Graph, node: NodeId) -> Option<[I; 4]> {
        use ink_core::graph::{BinOp as B, Node, UnOp as U};
        use ink_core::interval::{add_o, bin, mul_o, sub_o};
        if let Some(&a) = self.affine.get(&node) {
            return a;
        }
        let (o, l) = (I::point(0.0), I::point(1.0));
        let a = (|| {
            Some(match g.nodes[node as usize] {
                Node::Const(v) => [I::point(v), o, o, o],
                Node::Var(Var::X) => [o, l, o, o],
                Node::Var(Var::Y) => [o, o, l, o],
                Node::Var(Var::Z) => [o, o, o, l],
                Node::Un(U::Neg, a) => self.affine(g, a)?.map(|v| I::new(-v.hi, -v.lo)),
                Node::Tag(_, a) | Node::Real(a) => self.affine(g, a)?,
                Node::Bin(op @ (B::Add | B::Sub), a, b) => {
                    let (a, b) = (self.affine(g, a)?, self.affine(g, b)?);
                    [0, 1, 2, 3].map(|i| if op == B::Add { add_o(a[i], b[i]) } else { sub_o(a[i], b[i]) })
                }
                Node::Bin(B::Mul, a, b) => match (g.as_const(a), g.as_const(b)) {
                    (Some(k), _) => self.affine(g, b)?.map(|v| mul_o(I::point(k), v)),
                    (_, Some(k)) => self.affine(g, a)?.map(|v| mul_o(I::point(k), v)),
                    _ => return None,
                },
                Node::Bin(B::Div, a, b) => {
                    let k = g.as_const(b).filter(|&k| k != 0.0)?;
                    self.affine(g, a)?.map(|v| bin(B::Div, v, I::point(k)).0)
                }
                _ => return None,
            })
        })();
        self.affine.insert(node, a);
        a
    }

    fn side(&mut self, g: &ink_core::graph::Graph, node: NodeId) -> Option<Side> {
        use ink_core::graph::{BinOp as B, Node, UnOp as U};
        if let Some(&s) = self.side.get(&node) {
            return s;
        }
        let zero = |v: I| v.lo == 0.0 && v.hi == 0.0;
        let s = match self.affine(g, node) {
            Some([c, kx, ky, kz]) if zero(ky) && zero(kz) => {
                if kx.hi < 0.0 && c.hi <= 0.0 {
                    Some(Side::Below)
                } else if kx.lo > 0.0 && c.lo >= 0.0 {
                    Some(Side::Above)
                } else {
                    None
                }
            }
            Some(_) => None,
            None => match g.nodes[node as usize] {
                Node::Un(U::Neg, a) => self.side(g, a).map(Side::flip),
                Node::Tag(_, a) | Node::Lipschitz(a, ..) => self.side(g, a),
                Node::Bin(op @ (B::Max | B::Min), a, b) => {
                    let (sa, sb) = (self.side(g, a), self.side(g, b));
                    let (all, any) = if op == B::Max { (Side::Below, Side::Above) } else { (Side::Above, Side::Below) };
                    if sa == Some(any) || sb == Some(any) {
                        Some(any)
                    } else if sa == Some(all) && sb == Some(all) {
                        Some(all)
                    } else {
                        None
                    }
                }
                Node::Bin(B::Mul, a, b) => match (positive(g, a), positive(g, b)) {
                    (Some(_), _) => self.side(g, b),
                    (_, Some(_)) => self.side(g, a),
                    _ => None,
                },
                Node::Bin(B::Div, a, b) if positive(g, b).is_some() => self.side(g, a),
                Node::Select(_, a, b) => Some(self.side(g, a)?).filter(|&s| self.side(g, b) == Some(s)),
                _ => None,
            },
        };
        self.side.insert(node, s);
        s
    }

    fn rewrite(&mut self, g: &mut ink_core::graph::Graph, a: NodeId) -> NodeId {
        use ink_core::graph::{BinOp as B, Node, UnOp as U};
        if let Some(&n) = self.done.get(&a) {
            return n;
        }
        let n = match g.nodes[a as usize] {
            Node::Bin(op @ (B::Max | B::Min), p, q) => {
                let off = Some(if op == B::Max { Side::Below } else { Side::Above });
                match (self.side(g, p) == off, self.side(g, q) == off) {
                    (true, true) => a,
                    (true, false) => self.rewrite(g, q),
                    (false, true) => self.rewrite(g, p),
                    (false, false) => {
                        let (p, q) = (self.rewrite(g, p), self.rewrite(g, q));
                        g.bin(op, p, q)
                    }
                }
            }
            Node::Un(U::Neg, p) => {
                let p = self.rewrite(g, p);
                g.neg(p)
            }
            Node::Tag(t, p) => {
                let p = self.rewrite(g, p);
                let name = g.tag_names[t as usize].clone();
                g.tag(&name, p)
            }
            Node::Lipschitz(p, _, _) => {
                let q = self.rewrite(g, p);
                if q == p { a } else { q }
            }
            Node::Bin(op @ (B::Mul | B::Div), p, q) if positive(g, q).is_some() => {
                let p = self.rewrite(g, p);
                g.bin(op, p, q)
            }
            Node::Bin(B::Mul, p, q) if positive(g, p).is_some() => {
                let q = self.rewrite(g, q);
                g.mul(p, q)
            }
            Node::Select(c, p, q) => {
                let (c, p, q) = (self.rewrite(g, c), self.rewrite(g, p), self.rewrite(g, q));
                g.select(c, p, q)
            }
            Node::Bin(B::Add, p, q) if [p, q].iter().any(|&n| !g.value_depends_on(n, |v| matches!(v, Var::X | Var::Y | Var::Z))) => {
                let flat = |g: &ink_core::graph::Graph, n: NodeId| !g.value_depends_on(n, |v| matches!(v, Var::X | Var::Y | Var::Z));
                let (p, q) = if flat(g, q) { (p, q) } else { (q, p) };
                let p = self.rewrite(g, p);
                g.add(p, q)
            }
            _ => a,
        };
        self.done.insert(a, n);
        n
    }
}

impl Doc {
    pub(super) fn eval_revolve(&mut self, e: &Sexp, args: &[Sexp], env: &mut Env) -> R<Value> {
        let [g] = args else {
            return Err(self.err_hint(
                e,
                "revolve-z takes one profile",
                Some("usage: (revolve-z g): the 2D profile g(x, y) turned about the z axis, x the radius and y the height".into()),
            ));
        };
        let g = self.field(g, env)?;
        let g = OffAxis::default().rewrite(&mut self.g, g);
        let (x, y, z) = (self.g.var(Var::X), self.g.var(Var::Y), self.g.var(Var::Z));
        let r = self.hypot(x, y);
        let zero = self.g.constant(0.0);
        Ok(Value::Field(self.g.subst(g, &[(Var::X, r), (Var::Y, z), (Var::Z, zero)]), None))
    }
}

impl Doc {
    pub(super) fn eval_polygon(&mut self, e: &Sexp, args: &[Sexp], env: &mut Env) -> R<Value> {
        let usage = "usage: (polygon (vec (vec u v) ...) [drafts z0 z1]): a closed profile in the xy plane through those corners; \
                     a point (vec u v b) makes the edge to the next point an arc of bulge b = tan(sweep / 4), \
                     positive turning counter-clockwise, and (vec u v b r) rounds the corner there to radius r. \
                     Drafted, the profile is pts at z = 0 with each edge's wall leaning out by its angle (degrees: one for all \
                     edges, or a vec, one an edge, from each point to the next) as z goes from 0, solved over z0..z1 and \
                     straight beyond; its rounds keep their radius";
        let (l, draft) = match args {
            [l] => (l, None),
            [l, d, z0, z1] => (l, Some((d, z0, z1))),
            _ => return Err(self.err_hint(e, "polygon takes a list of points, and drafts with their span", Some(usage.into()))),
        };
        let items = self.list(l, env)?;
        let mut pts = Vec::with_capacity(items.len());
        for it in &items {
            let Value::Vec(c) = it else {
                return Err(self.err_hint(l, format!("a polygon's point is a vec, not a {}", it.kind()), Some(usage.into())));
            };
            if !(2..=4).contains(&c.len()) {
                return Err(self.err_hint(l, format!("a polygon's point is (vec u v), (vec u v bulge) or (vec u v bulge round), not {} numbers", c.len()), Some(usage.into())));
            }
            let mut p = [0.0; 4];
            for (k, v) in c.iter().enumerate() {
                let Value::Field(f, _) = v else { return Err(self.err_hint(l, "a polygon's point holds numbers", Some(usage.into()))) };
                p[k] = self.load_number(l, *f)?.ok_or_else(|| self.err_hint(l, "a polygon's points must be known at load time", Some(MOVING.into())))?;
            }
            pts.push(p);
        }
        let bad = |d: &mut Doc, m: String| d.err_hint(e, m, Some(usage.into()));
        let flat = |d: &mut Doc| -> R<Value> {
            let drawn = pts.iter().all(|p| p[3] == 0.0);
            let q = if drawn { Ok(pts.iter().map(|p| [p[0], p[1], p[2]]).collect()) } else { Walls::new(&pts, &vec![0.0; pts.len()]).and_then(|w| Ok(w.solve(0.0)?.0)) };
            let f = q.and_then(|q| d.flat_polygon(&q)).map_err(|m| bad(d, m))?;
            Ok(Value::Field(f, None))
        };
        let Some((d, z0, z1)) = draft else {
            return flat(self);
        };
        let known = |doc: &mut Doc, f: NodeId| doc.load_number(d, f)?.ok_or_else(|| doc.err_hint(d, "a polygon's drafts must be known at load time", Some(MOVING.into())));
        let angles: Vec<f64> = match self.eval(d, env)? {
            Value::Vec(v) => {
                if v.len() != pts.len() {
                    return Err(self.err_hint(
                        d,
                        format!("a polygon of {} points has {} edges, so {} drafts, not {}", pts.len(), pts.len(), pts.len(), v.len()),
                        Some(usage.into()),
                    ));
                }
                let mut a = Vec::with_capacity(v.len());
                for x in v.iter() {
                    let Value::Field(f, _) = x else { return Err(self.err_hint(d, "a polygon's drafts are numbers (degrees)", Some(usage.into()))) };
                    a.push(known(self, *f)?);
                }
                a
            }
            Value::Field(f, _) => vec![known(self, f)?; pts.len()],
            other => return Err(self.err_hint(d, format!("a polygon's drafts are a number or a vec of numbers, not a {}", other.kind()), Some(usage.into()))),
        };
        if let Some(a) = angles.iter().find(|a| !(a.abs() < 90.0)) {
            return Err(self.err_hint(d, format!("a draft is an angle in degrees within (-90, 90), not {a}"), Some(usage.into())));
        }
        let (z0, z1) = (self.const_num(z0, env)?, self.const_num(z1, env)?);
        if !(z0 != z1 && z0.is_finite() && z1.is_finite()) {
            return Err(self.err_hint(e, format!("a drafted polygon's span z0..z1 must be two different heights, not {z0}..{z1}"), Some(usage.into())));
        }
        let (z0, z1) = (z0.min(z1), z0.max(z1));
        let slopes: Vec<f64> = angles.iter().map(|a| a.to_radians().tan()).collect();
        if slopes.iter().all(|&s| s == 0.0) {
            return flat(self);
        }
        let key = pts.iter().flatten().chain(&slopes).chain(&[z0, z1]).map(|v| v.to_bits()).collect();
        let solved = Solved::of(self.source.as_ref().map(|o| &o.polygons.drafted), key, || {
            let w = Walls::new(&pts, &slopes)?;
            let d = w.drafted(z0, z1)?;
            Ok((w, d))
        });
        let (w, d) = solved.as_ref().as_ref().map_err(|m| bad(self, m.clone()))?;
        self.walls_drafted(w, d, &pts).map(|f| Value::Field(f, None)).map_err(|m| bad(self, m))
    }

    fn walls_drafted(&mut self, w: &Walls, d: &walls::Drafted, pts: &[[f64; 4]]) -> Result<NodeId, String> {
        let (x, y, z) = (self.g.var(Var::X), self.g.var(Var::Y), self.g.var(Var::Z));
        let clamp = |d: &mut Doc, v: NodeId, lo: f64, hi: f64| {
            let (lo, hi) = (d.g.constant(lo), d.g.constant(hi));
            let m = d.g.min(v, hi);
            d.g.max(m, lo)
        };
        let grow = norm(sub(d.hi, d.lo));
        let (blo, bhi) = ([d.lo[0] - grow, d.lo[1] - grow], [d.hi[0] + grow, d.hi[1] + grow]);
        let (xc, yc) = (clamp(self, x, blo[0], bhi[0]), clamp(self, y, blo[1], bhi[1]));
        let slab = |doc: &mut Doc, mut f: NodeId, lo: Option<f64>, hi: Option<f64>| {
            if let Some(lo) = lo {
                let r0 = doc.g.constant(lo);
                let below = doc.g.sub(r0, z);
                f = doc.g.max(f, below);
            }
            if let Some(hi) = hi {
                let r1 = doc.g.constant(hi);
                let above = doc.g.sub(z, r1);
                f = doc.g.max(f, above);
            }
            f
        };
        let last = d.pieces.len() - 1;
        let mut fs = Vec::with_capacity(d.pieces.len());
        let mut raw = Vec::with_capacity(d.pieces.len());
        for (k, pc) in d.pieces.iter().enumerate() {
            let [w0, w1] = pc.mv.z;
            let t = |z: f64| (z - w0) / (w1 - w0);
            let sp = Span { z0: w0, z1: w1, ta: t(pc.held[0]), tb: t(pc.held[1]), zc: clamp(self, z, pc.held[0], pc.held[1]), xc, yc, lo: blo, hi: bhi, mv: &pc.mv };
            let f = self.lower_profile(&pc.t, Some(&sp))?;
            raw.push(f);
            fs.push(slab(self, f, (k > 0).then_some(pc.range[0]), (k < last).then_some(pc.range[1])));
        }
        for k in 0..last {
            let f = self.g.max(raw[k], raw[k + 1]);
            fs.push(slab(self, f, (k > 0).then_some(d.pieces[k].range[0]), (k + 1 < last).then_some(d.pieces[k + 1].range[1])));
        }
        for (h, past) in [(d.pieces[0].held[0], -1.0), (d.pieces[last].held[1], 1.0)] {
            if let Ok(end) = w.solve(h).and_then(|(q, _)| self.flat_polygon(&q)) {
                let cut = self.ramp(past * h, -past, z);
                fs.push(self.g.max(end, cut));
            }
        }
        let f = self.reduce(BinOp::Min, &fs);
        let b = self.lower_profile(&box_of(d.lo, d.hi), None)?;
        let f = self.g.max(f, b);
        let width = ALLOWED * allowance(pts);
        Ok(self.allowed(f, width, "polygon allowance"))
    }

    fn curved_line(&mut self, line: Normal, sp: &Span) -> Result<NodeId, String> {
        use curve::{Ex, padd, pcross, pdot, pnorm, pscale, psub, xdiv};
        use ink_core::interval::{I, add_up, mul_up};
        let pt = |i: usize| sp.mv.pts[i].clone();
        let centre = |e: usize| sp.mv.circles[e].0.clone();
        let (m, cs) = match line {
            Normal::Line(i, j) => {
                let e = psub(&pt(j), &pt(i));
                let mid = pscale(&padd(&pt(i), &pt(j)), &curve::kx(0.5));
                let chord = [i, j].into_iter().find(|&a| [i, j].contains(&((a + 1) % sp.mv.pts.len())) && sp.mv.arc(a)).and_then(|a| {
                    let r = psub(&mid, &centre(a));
                    let rr = pdot(&r, &r);
                    curve::hull(|t| rr.at(curve::Sl::of(t)).e, sp.ta, sp.tb).filter(|v| v.lo > 0.0)?;
                    let at = |x: &curve::X| x.at(curve::Sl::of(I::point(0.5 * (sp.ta + sp.tb)))).e.mid();
                    let same = at(&r[0]) * at(&e[1]) - at(&r[1]) * at(&e[0]) >= 0.0;
                    Some(if same { r } else { psub(&[curve::kx(0.0), curve::kx(0.0)], &r) })
                });
                (chord.unwrap_or_else(|| [e[1].clone(), psub(&[curve::kx(0.0), curve::kx(0.0)], &e)[0].clone()]), vec![mid, pt(i), pt(j)])
            }
            Normal::Arc(e, i) => (psub(&pt(i), &centre(e)), vec![pt(i)]),
            Normal::Toward(e, i) => (psub(&centre(e), &pt(i)), vec![pt(i)]),
        };
        let c = cs[0].clone();
        let n = pscale(&m, &xdiv(&curve::kx(1.0), &pnorm(&m)));
        let dz = sp.z1 - sp.z0;
        let sl = |x: &curve::X, t: I| x.at(curve::Sl::of(t)).e;
        let parts = |f: &dyn Fn(I) -> I| {
            let cut = |k: usize| sp.ta + (sp.tb - sp.ta) * k as f64 / 4.0;
            (0..4).map(|k| curve::most(f, cut(k), cut(k + 1))).try_fold(0.0f64, |a, b| b.map(|b| a.max(b)))
        };
        let most = |x: &curve::X| parts(&|t| sl(x, t));
        let ok = |l: f64| l.is_finite() && l > 0.0;
        let t = self.t_of(sp);
        let mut memo = HashMap::new();
        let (x, y) = (self.g.var(Var::X), self.g.var(Var::Y));
        let lin = |x: &curve::X| match **x {
            Ex::K(v) => Some((v, 0.0)),
            Ex::Lin(a, b) => Some((a, b)),
            _ => None,
        };
        if let (Some(mx), Some(my), Some(cx), Some(cy)) = (lin(&m[0]), lin(&m[1]), lin(&c[0]), lin(&c[1])) {
            let at = |t: f64| [mx.0 + mx.1 * t, my.0 + my.1 * t];
            let mid = at(0.5 * (sp.ta + sp.tb));
            let n0 = unit(mid);
            let side = cross(n0, at(sp.ta)).abs().max(cross(n0, at(sp.tb)).abs());
            let d1 = [mx.1, my.1];
            let foot = if dot(d1, d1) > 0.0 { (-dot([mx.0, my.0], d1) / dot(d1, d1)).clamp(sp.ta, sp.tb) } else { sp.ta };
            let least = norm(at(foot)).min(norm(at(sp.ta))).min(norm(at(sp.tb)));
            let reach = norm(sub(sp.hi, sp.lo));
            if n0.iter().all(|v| v.is_finite()) && least > 0.0 && side / least * reach * (1.0 + 1e-9) <= 100.0 * sp.mv.eps() {
                let (o0, o1) = (n0[0] * cx.0 + n0[1] * cy.0, n0[0] * cx.1 + n0[1] * cy.1);
                let s = o1 / dz;
                return Ok(self.unit_plane([n0[0], n0[1], -s, -(o0 - s * sp.z0)], [x, y, sp.zc]));
            }
        }
        let dm = [Ex::d(&m[0]), Ex::d(&m[1])];
        let lm = pnorm(&m);
        let turn = most(&xdiv(&pcross(&m, &dm), &pdot(&m, &m)));
        let reach = ink_core::interval::norm([(sp.hi[0] - sp.lo[0]).next_up(), (sp.hi[1] - sp.lo[1]).next_up(), 0.0]);
        let read = |c: &curve::XP| {
            let dc = [Ex::d(&c[0]), Ex::d(&c[1])];
            let (across, speed) = most(&xdiv(&pdot(&m, &dc), &lm)).zip(most(&pnorm(&dc)))?;
            let w = turn?;
            let boxed = unit_scale(add_up(mul_up(w, reach), across), dz);
            let rho = if w > 0.0 { dz / w } else { f64::INFINITY };
            let sat = unit_scale(add_up(mul_up(w, rho), across.max(0.5 * add_up(across, speed))), dz);
            Some((boxed, rho, sat))
        };
        let (c, (boxed, rho, sat)) =
            cs.iter().filter_map(|c| read(c).map(|v| (c.clone(), v))).min_by(|a, b| b.1.0.max(b.1.2).total_cmp(&a.1.0.max(a.1.2))).ok_or_else(|| unbounded(sp))?;
        let boxed = Some(boxed).filter(|&k| ok(k));
        let sat = Some((rho, sat)).filter(|&(r, k)| ok(r) && ok(k));
        let (nx, ny) = (self.lower_ex(&n[0], t, &mut memo), self.lower_ex(&n[1], t, &mut memo));
        let (cx, cy) = (self.lower_ex(&c[0], t, &mut memo), self.lower_ex(&c[1], t, &mut memo));
        let across = |d: &mut Doc, px: NodeId, py: NodeId| {
            let (dx, dy) = (d.g.sub(px, cx), d.g.sub(py, cy));
            let (ax, ay) = (d.g.mul(nx, dx), d.g.mul(ny, dy));
            (d.g.add(ax, ay), dx, dy)
        };
        match (boxed, sat) {
            (Some(k), s) if s.is_none_or(|s| k >= s.1) => {
                let (f, _, _) = across(self, sp.xc, sp.yc);
                let k = self.g.constant(k);
                let f = self.g.mul(f, k);
                Ok(self.lipschitz_1(f))
            }
            (_, Some((rho, k))) => {
                let (f, dx, dy) = across(self, x, y);
                let r = self.hypot(dx, dy);
                let kr = self.g.constant(rho);
                let far = self.g.max(r, kr);
                let w = self.g.bin(BinOp::Div, kr, far);
                let f = self.g.mul(f, w);
                let k = self.g.constant(k);
                let f = self.g.mul(f, k);
                Ok(self.lipschitz_1(f))
            }
            _ => Err(unbounded(sp)),
        }
    }

    fn moving_disc(&mut self, c: &curve::XP, r: &curve::X, sp: &Span) -> Result<NodeId, String> {
        use curve::{Ex, Val};
        use ink_core::interval::{I, mag};
        let (dc, dr) = ([Ex::d(&c[0]), Ex::d(&c[1])], Ex::d(r));
        let dz = sp.z1 - sp.z0;
        let iv = <I as Val>::bin;
        let sl = |x: &curve::X, t: I| x.at(curve::Sl::of(t)).e;
        let rate = curve::most(
            |t| {
                let d = [sl(&dc[0], t), sl(&dc[1], t)];
                let speed = <I as Val>::sqrt(iv(BinOp::Add, iv(BinOp::Mul, d[0], d[0]), iv(BinOp::Mul, d[1], d[1])));
                iv(BinOp::Add, speed, I::point(mag(sl(&dr, t))))
            },
            sp.ta,
            sp.tb,
        )
        .ok_or_else(|| unbounded(sp))?;
        let (x, y) = (self.g.var(Var::X), self.g.var(Var::Y));
        let t = self.t_of(sp);
        let mut memo = HashMap::new();
        let (cx, cy, rr) = (self.lower_ex(&c[0], t, &mut memo), self.lower_ex(&c[1], t, &mut memo), self.lower_ex(r, t, &mut memo));
        let (dx, dy) = (self.g.sub(x, cx), self.g.sub(y, cy));
        let d = self.hypot(dx, dy);
        let mut f = self.g.sub(d, rr);
        if rate != 0.0 {
            let s = self.g.constant(unit_scale(rate, dz));
            f = self.g.mul(f, s);
        }
        Ok(self.lipschitz_1(f))
    }

    fn hypot(&mut self, a: NodeId, b: NodeId) -> NodeId {
        let (sa, sb) = (self.g.un(UnOp::Square, a), self.g.un(UnOp::Square, b));
        let q = self.g.add(sa, sb);
        self.g.un(UnOp::Sqrt, q)
    }

    fn lipschitz_1(&mut self, f: NodeId) -> NodeId {
        let one = self.g.constant(1.0);
        self.g.lipschitz(f, one)
    }

    fn unit_plane(&mut self, v: [f64; 4], at: [NodeId; 3]) -> NodeId {
        let f = self.lin3(v, at);
        let k = ink_core::interval::inv_norm_down(&v[..3]).min(1.0);
        if k == 1.0 {
            return f;
        }
        let k = self.g.constant(k);
        self.g.mul(k, f)
    }

    fn lin3(&mut self, [a, b, c, d]: [f64; 4], [x, y, z]: [NodeId; 3]) -> NodeId {
        let (a, b, d) = (self.g.constant(a), self.g.constant(b), self.g.constant(d));
        let (ax, by) = (self.g.mul(a, x), self.g.mul(b, y));
        let mut s = self.g.add(ax, by);
        if c != 0.0 {
            let c = self.g.constant(c);
            let cz = self.g.mul(c, z);
            s = self.g.add(s, cz);
        }
        self.g.add(s, d)
    }

    fn t_of(&mut self, sp: &Span) -> NodeId {
        let (z0, dz) = (self.g.constant(sp.z0), self.g.constant(sp.z1 - sp.z0));
        let d = self.g.sub(sp.zc, z0);
        self.g.bin(BinOp::Div, d, dz)
    }

    fn ramp(&mut self, v0: f64, k: f64, z: NodeId) -> NodeId {
        let v0 = self.g.constant(v0);
        if k == 0.0 {
            return v0;
        }
        let k = self.g.constant(k);
        let kz = self.g.mul(k, z);
        self.g.add(kz, v0)
    }

    pub(crate) fn flat_polygon(&mut self, input: &[[f64; 3]]) -> Result<NodeId, String> {
        let key = input.iter().flatten().map(|v| v.to_bits()).collect();
        let t = Solved::of(self.source.as_ref().map(|o| &o.polygons.flat), key, || polygon(input));
        let tree = t.as_ref().as_ref().map_err(String::clone)?;
        let mut f = self.lower_profile(tree, None)?;
        if has_disc(tree) {
            f = self.lipschitz_1(f);
        }
        Ok(self.allowed(f, ALLOWED * allowance(input), "polygon allowance"))
    }

    fn lower_profile(&mut self, a: &T, sp: Option<&Span>) -> Result<NodeId, String> {
        let (x, y) = (self.g.var(Var::X), self.g.var(Var::Y));
        match a {
            &T::Lin(a0, b0, c0, line) => {
                let Some(sp) = sp.filter(|_| line.is_some()) else {
                    for (v, (p, q)) in [(x, (a0, b0)), (y, (b0, a0))] {
                        if q == 0.0 && p.abs() == 1.0 {
                            let at = self.g.constant(-c0 * p);
                            let f = self.g.sub(v, at);
                            return Ok(if p > 0.0 { f } else { self.g.neg(f) });
                        }
                    }
                    return Ok(self.unit_plane([a0, b0, 0.0, c0], [x, y, x]));
                };
                let line = line.expect("a drafted line is the loop's");
                if let Normal::Line(i, j) = line
                    && let Some(&w) = sp.mv.on_walls[i].iter().find(|w| sp.mv.on_walls[j].contains(w))
                {
                    let (n, k, s) = sp.mv.planes[w].expect("a line wall");
                    let sg = (a0 * n[0] + b0 * n[1]).signum();
                    return Ok(self.unit_plane([sg * n[0], sg * n[1], -sg * s, -sg * k], [x, y, sp.zc]));
                }
                self.curved_line(line, sp)
            }
            &T::Disc(cx, cy, r, edge) => {
                if let Some(sp) = sp {
                    let (c, r) = &sp.mv.circles[edge.expect("a drafted disc is a loop edge's")];
                    return self.moving_disc(c, r, sp);
                }
                let (cx, cy, r) = (self.g.constant(cx), self.g.constant(cy), self.g.constant(r));
                let (dx, dy) = (self.g.sub(x, cx), self.g.sub(y, cy));
                let d = self.hypot(dx, dy);
                Ok(self.g.sub(d, r))
            }
            T::Neg(a) => {
                let a = self.lower_profile(a, sp)?;
                Ok(self.g.neg(a))
            }
            T::Max(v) | T::Min(v) => {
                let max = matches!(a, T::Max(_));
                fn flat<'a>(a: &'a T, max: bool, out: &mut Vec<&'a T>) {
                    match a {
                        T::Max(v) if max => v.iter().for_each(|a| flat(a, max, out)),
                        T::Min(v) if !max => v.iter().for_each(|a| flat(a, max, out)),
                        _ => out.push(a),
                    }
                }
                let mut leaves = Vec::new();
                v.iter().for_each(|a| flat(a, max, &mut leaves));
                let mut ids: Vec<NodeId> = Vec::with_capacity(leaves.len());
                for a in leaves {
                    let id = self.lower_profile(a, sp)?;
                    if !ids.contains(&id) {
                        ids.push(id);
                    }
                }
                Ok(self.reduce(if max { BinOp::Max } else { BinOp::Min }, &ids))
            }
        }
    }
}

fn has_disc(a: &T) -> bool {
    match a {
        T::Disc(..) => true,
        T::Lin(..) => false,
        T::Neg(a) => has_disc(a),
        T::Max(v) | T::Min(v) => v.iter().any(has_disc),
    }
}

mod curve;
mod walls;

#[cfg(test)]
mod tests;
