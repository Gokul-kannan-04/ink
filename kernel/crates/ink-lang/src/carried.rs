use crate::claims::{self, Check, ClaimOptions, Evidence, Status};
use crate::motion::{Motion, Stepped};
use crate::view::ModelView;
use crate::{Claim, InkError};
use ink_core::eval::{Ctx, eval_interval_scope, span_mid};
use ink_core::graph::{BinOp, Graph, Node, UnOp, Var};
use ink_core::interval::{self, I, add_o};
use ink_core::tape::Tape;
use ink_kernel::query;
use ink_kernel::ranged::{Comparison, Status as S};
use ink_kernel::rigid::Isometry;

type M3 = [[u32; 3]; 3];

struct Rigidly {
    shape: u32,
    r: M3,
    t: [u32; 3],
    still: bool,
}

const DEPTH: usize = 16;

const PIECES: usize = 4096;

fn xyz(x: Var) -> bool {
    matches!(x, Var::X | Var::Y | Var::Z)
}

fn zero(g: &Graph, n: u32) -> bool {
    g.as_const(n) == Some(0.0)
}

// Real arithmetic (Graph::frame_bin): (1e16 + 1) - 1e16 is 1, not its rounded float.
fn mul(g: &mut Graph, a: u32, b: u32) -> u32 {
    g.frame_bin(BinOp::Mul, a, b)
}

fn add(g: &mut Graph, a: u32, b: u32) -> u32 {
    g.frame_bin(BinOp::Add, a, b)
}

fn sub(g: &mut Graph, a: u32, b: u32) -> u32 {
    g.frame_bin(BinOp::Sub, a, b)
}

fn neg(g: &mut Graph, a: u32) -> u32 {
    g.un_real(UnOp::Neg, a)
}

type Affine = [Option<u32>; 4];

fn affine(g: &mut Graph, n: u32, leaves: &mut Vec<u32>, divisors: &mut Vec<u32>) -> Option<Affine> {
    if !g.depends_on(n, xyz) {
        leaves.push(n);
        return Some([None, None, None, Some(n)]);
    }
    let both = |g: &mut Graph, a: Affine, b: Affine, op: fn(&mut Graph, u32, u32) -> u32, lone: fn(&mut Graph, u32) -> u32| -> Affine {
        std::array::from_fn(|i| match (a[i], b[i]) {
            (Some(x), Some(y)) => Some(op(g, x, y)),
            (Some(x), None) => Some(x),
            (None, Some(y)) => Some(lone(g, y)),
            (None, None) => None,
        })
    };
    match g.nodes[n as usize] {
        Node::Var(Var::X) => Some([Some(g.constant(1.0)), None, None, None]),
        Node::Var(Var::Y) => Some([None, Some(g.constant(1.0)), None, None]),
        Node::Var(Var::Z) => Some([None, None, Some(g.constant(1.0)), None]),
        Node::Tag(_, a) => affine(g, a, leaves, divisors),
        Node::Un(UnOp::Neg, a) => Some(affine(g, a, leaves, divisors)?.map(|e| e.map(|e| neg(g, e)))),
        Node::Bin(BinOp::Add, a, b) => {
            let (a, b) = (affine(g, a, leaves, divisors)?, affine(g, b, leaves, divisors)?);
            Some(both(g, a, b, add, |_, y| y))
        }
        Node::Bin(BinOp::Sub, a, b) => {
            let (a, b) = (affine(g, a, leaves, divisors)?, affine(g, b, leaves, divisors)?);
            Some(both(g, a, b, sub, neg))
        }
        Node::Bin(BinOp::Mul, a, b) if !g.depends_on(a, xyz) => {
            leaves.push(a);
            Some(affine(g, b, leaves, divisors)?.map(|e| e.map(|e| mul(g, a, e))))
        }
        Node::Bin(BinOp::Mul, a, b) if !g.depends_on(b, xyz) => {
            leaves.push(b);
            Some(affine(g, a, leaves, divisors)?.map(|e| e.map(|e| mul(g, e, b))))
        }
        Node::Bin(BinOp::Div, a, b) if !g.depends_on(b, xyz) => {
            divisors.push(b);
            Some(affine(g, a, leaves, divisors)?.map(|e| e.map(|e| g.frame_bin(BinOp::Div, e, b))))
        }
        _ => None,
    }
}

fn affine_over(g: &mut Graph, n: u32, over: &Ctx) -> Option<Affine> {
    let (mut leaves, mut divisors) = (Vec::new(), Vec::new());
    let a = affine(g, n, &mut leaves, &mut divisors)?;
    let apart = |d: &u32| {
        let x = eval_interval_scope(&Tape::new(g, *d), over, [I::point(0.0); 3], None);
        x.lo > 0.0 || x.hi < 0.0
    };
    (ink_kernel::rigid::finite_over(g, leaves.iter().chain(&divisors), over) && divisors.iter().all(apart)).then_some(a)
}

fn rigidly(v: &mut ModelView, f: u32, over: &Ctx, depth: usize) -> Option<Rigidly> {
    if !v.doc.g.depends_on(f, |x| x == Var::T) {
        let g = &mut v.doc.g;
        let (z, o) = (g.constant(0.0), g.constant(1.0));
        return Some(Rigidly { shape: f, r: [[o, z, z], [z, o, z], [z, z, o]], t: [z; 3], still: true });
    }
    let depth = depth.checked_sub(1)?;
    let (inner, ra, ta) = if let Some(p) = v.doc.placement_of(f) {
        (p.shape, p.at.r, p.at.t)
    } else if let Some(&(inner, map)) = v.doc.warps.get(&f) {
        let g = &mut v.doc.g;
        let mut rows = [[None; 4]; 3];
        for (row, &n) in rows.iter_mut().zip(&map) {
            *row = affine_over(g, n, over)?;
        }
        let z = g.constant(0.0);
        let r: M3 = std::array::from_fn(|i| std::array::from_fn(|j| rows[j][i].unwrap_or(z)));
        let t: [u32; 3] = std::array::from_fn(|i| {
            let mut s = z;
            for (j, row) in rows.iter().enumerate() {
                if let Some(b) = row[3] {
                    let m = mul(g, r[i][j], b);
                    s = add(g, s, m);
                }
            }
            neg(g, s)
        });
        (inner, r, t)
    } else if let Node::Tag(_, a) = v.doc.g.nodes[f as usize] {
        return rigidly(v, a, over, depth);
    } else {
        return None;
    };
    Isometry::over(&v.doc.g, &ra, &ta, over)?;
    let c = rigidly(v, inner, over, depth)?;
    let g = &mut v.doc.g;
    let dot = |g: &mut Graph, a: [u32; 3], b: [u32; 3]| {
        let mut s = g.constant(0.0);
        for k in 0..3 {
            let m = mul(g, a[k], b[k]);
            s = add(g, s, m);
        }
        s
    };
    let col = |m: &M3, j: usize| [m[0][j], m[1][j], m[2][j]];
    let r: M3 = std::array::from_fn(|i| std::array::from_fn(|j| dot(g, ra[i], col(&c.r, j))));
    let t: [u32; 3] = std::array::from_fn(|i| {
        let d = dot(g, ra[i], c.t);
        add(g, d, ta[i])
    });
    Some(Rigidly { shape: c.shape, r, t, still: false })
}

pub(crate) fn over_span(v: &mut ModelView, claim: &Claim, bound: Option<u32>, span: (f64, f64), opts: ClaimOptions) -> Result<Option<Check>, InkError> {
    if bound.is_some() || !(span.0 < span.1) {
        return Ok(None);
    }
    let roots = v.doc.claim_roots(claim);
    if !v.doc.solves_read(&roots).is_empty() {
        return Ok(None);
    }
    let over = Ctx { t: span_mid(span), t_span: Some(span), ..v.ctx.clone() };
    let moment = if span.0 <= v.ctx.t && v.ctx.t <= span.1 { v.ctx.t } else { span.0 };
    let c = match claim {
        Claim::Metric { metric, .. } if let Some(f) = metric.shape.filter(|_| v.doc.registry.rigid_metric(metric.metric)) => {
            if rigidly(v, f, &over, DEPTH).is_none() {
                return Ok(None);
            }
            v.set_moment(moment)?;
            let c = claims::decide(v, claim.clone(), opts)?;
            let status = match c.status {
                Status::Holds => S::Proven,
                Status::Fails => S::Disproven,
                Status::Unknown => S::Unknown,
            };
            let t = (c.status == Status::Fails).then_some(moment);
            let m = Motion { t, steps: 1, ..Motion::none(status, span) };
            Check { motion: Some(Stepped::rigid(m)), note: c.note.or(Some(ONCE)), ..c }
        }
        Claim::Integral { parts, cmp, bound, .. } => {
            let parts: Vec<(u32, Option<u32>, Vec<u32>)> = parts.iter().map(|(s, gs)| (*s, None, gs.clone())).collect();
            let c = Comparison { cmp: *cmp, bound: *bound, tol: claims::claim_accuracy(v, claim, opts.accuracy) };
            let Some(c) = moments(v, &parts, false, c, span, moment, &over, opts.res) else { return Ok(None) };
            c
        }
        Claim::Mean { parts, cmp, bound, .. } => {
            let parts: Vec<(u32, Option<u32>, Vec<u32>)> = parts.iter().map(|(s, w, hs)| (*s, Some(*w), hs.clone())).collect();
            let c = Comparison { cmp: *cmp, bound: *bound, tol: claims::claim_accuracy(v, claim, opts.accuracy) };
            let Some(c) = moments(v, &parts, true, c, span, moment, &over, opts.res) else { return Ok(None) };
            c
        }
        _ => return Ok(None),
    };
    let k = v.t_param();
    let mut ranged = c.ranged.clone();
    ranged.push((k, span));
    Ok(Some(Check { ranged, ..c }))
}

const ONCE: &str = "the body only moves rigidly over the motion (each placement an isometry at every moment), and what is measured is the same of it moved so: asked once, at a moment of the span";

type Term = (u32, (usize, usize));

// Affine h = c0 + c.p over a rigidly moved part integrates to (c0 + c.t) W + (r^T c).M,
// W and M its own frame's integrals of w and w q: measured once for the whole span.
fn moments(v: &mut ModelView, parts: &[(u32, Option<u32>, Vec<u32>)], mean: bool, c: Comparison, span: (f64, f64), moment: f64, over: &Ctx, res: Option<f64>) -> Option<Check> {
    let mut measured: Vec<(u32, Vec<Option<u32>>)> = Vec::new();
    let mut at = |shape: u32, g: Option<u32>| -> (usize, usize) {
        let si = measured.iter().position(|m| m.0 == shape).unwrap_or_else(|| {
            measured.push((shape, Vec::new()));
            measured.len() - 1
        });
        let gs = &mut measured[si].1;
        let ii = gs.iter().position(|&h| h == g).unwrap_or_else(|| {
            gs.push(g);
            gs.len() - 1
        });
        (si, ii)
    };
    let n = parts.first().map_or(0, |p| p.2.len());
    let mut terms: Vec<Vec<Term>> = vec![Vec::new(); n + usize::from(mean)];
    let mut own: Vec<u32> = Vec::new();
    for (shape, w, hs) in parts {
        let p = rigidly(v, *shape, over, DEPTH)?;
        own.push(p.shape);
        let g = &mut v.doc.g;
        let one = g.constant(1.0);
        if w.is_some_and(|w| g.depends_on(w, |x| x == Var::T) || (!p.still && g.depends_on(w, xyz))) {
            return None;
        }
        let weighted = |g: &mut Graph, h: u32| w.map_or(h, |w| g.mul(w, h));
        if mean {
            terms[0].push((one, at(p.shape, *w)));
        }
        for (i, &h) in hs.iter().enumerate() {
            let list = &mut terms[i + usize::from(mean)];
            if p.still && !g.depends_on(h, |x| x == Var::T) {
                let wh = weighted(g, h);
                list.push((one, at(p.shape, Some(wh))));
                continue;
            }
            let [cx, cy, cz, c0] = affine_over(g, h, over)?;
            let cs = [cx, cy, cz];
            let mut a0 = c0.unwrap_or_else(|| g.constant(0.0));
            for (i, ci) in cs.iter().enumerate() {
                if let Some(ci) = *ci {
                    let m = mul(g, ci, p.t[i]);
                    a0 = add(g, a0, m);
                }
            }
            if !zero(g, a0) {
                list.push((a0, at(p.shape, *w)));
            }
            for k in 0..3 {
                let mut a = g.constant(0.0);
                for (i, ci) in cs.iter().enumerate() {
                    if let Some(ci) = *ci {
                        let m = mul(g, ci, p.r[i][k]);
                        a = add(g, a, m);
                    }
                }
                if !zero(g, a) {
                    let q = g.var([Var::X, Var::Y, Var::Z][k]);
                    let wq = weighted(g, q);
                    list.push((a, at(p.shape, Some(wq))));
                }
            }
        }
    }
    let read: Vec<u32> = measured.iter().flat_map(|(s, gs)| std::iter::once(*s).chain(gs.iter().flatten().copied())).chain(own.iter().copied()).collect();
    if !v.ranged_reads(&read).is_empty() || read.iter().any(|&f| v.doc.g.depends_on(f, |x| x == Var::T)) {
        return None;
    }
    if !own.iter().all(|&s| v.whole(s)) {
        return None;
    }
    let mut regions = Vec::new();
    for (shape, gs) in &measured {
        if !v.whole(*shape) {
            return None;
        }
        let tapes: Vec<Option<Tape>> = gs.iter().map(|g| g.map(|g| Tape::new(&v.doc.g, g))).collect();
        regions.push((v.bounds(*shape).map(|(lo, hi, _)| (v.clipped(*shape), lo, hi)), tapes));
    }
    let alphas: Vec<Vec<(Tape, (usize, usize))>> = terms.iter().map(|ts| ts.iter().map(|&(a, ix)| (Tape::new(&v.doc.g, a), ix)).collect()).collect();
    let nodes: Vec<Vec<u32>> = terms.iter().map(|ts| ts.iter().map(|t| t.0).collect()).collect();
    for until in claims::measure_steps(res) {
        let mut sums: Vec<Vec<(f64, I)>> = Vec::new();
        let mut coarsest: f64 = 0.0;
        for (region, tapes) in &regions {
            match region {
                None => sums.push(vec![(0.0, I::point(0.0)); tapes.len()]),
                Some((tape, lo, hi)) => {
                    let gs: Vec<Option<&Tape>> = tapes.iter().map(Option::as_ref).collect();
                    let m = query::measured(tape, &gs, false, &v.ctx, *lo, *hi, until);
                    coarsest = coarsest.max(m.res);
                    sums.push((0..tapes.len()).map(|k| (m.sums[k], I::new(m.lo[k], m.hi[k]))).collect());
                }
            }
        }
        if let Some((status, t, pieces)) = halved(&alphas, &sums, mean, c, over, span) {
            let at_t = t.unwrap_or(moment);
            let ctx = Ctx { t: at_t, t_span: None, ..v.ctx.clone() };
            let value = |v: &ModelView, k: usize| -> f64 { nodes[k].iter().zip(&terms[k]).map(|(&a, &(_, (si, ii)))| v.doc.scalar(a, &ctx) * sums[si][ii].0).sum() };
            let values: Vec<f64> = (0..terms.len()).map(|k| value(v, k)).collect();
            let at_piece = |x: I| {
                if c.holds_on(x) {
                    Status::Holds
                } else if c.fails_on(x) {
                    Status::Fails
                } else {
                    Status::Unknown
                }
            };
            let each = |k: usize| match t {
                None => Status::Holds,
                Some(t) => at_piece(piece_value(&alphas, &sums, mean, k, &Ctx { t, t_span: Some((t, t)), ..over.clone() })),
            };
            let evidence = match mean {
                false => Evidence::Integral { integrals: values.iter().enumerate().map(|(k, &x)| (x, each(k))).collect(), res: coarsest, sampled: None },
                true => {
                    Evidence::Mean { weight: values[0], means: values[1..].iter().enumerate().map(|(k, &x)| (x / values[0], each(k + 1))).collect(), res: coarsest, sampled: None }
                }
            };
            let m = Motion { t, steps: pieces, ..Motion::none(if status == Status::Holds { S::Proven } else { S::Disproven }, span) };
            return Some(Check { motion: Some(Stepped { ranged: true, ..Stepped::rigid(m) }), ..claims::checked(status, evidence) });
        }
    }
    None
}

fn piece_value(alphas: &[Vec<(Tape, (usize, usize))>], sums: &[Vec<(f64, I)>], mean: bool, k: usize, ctx: &Ctx) -> I {
    let total = |k: usize| {
        alphas[k].iter().fold(I::point(0.0), |s, (a, (si, ii))| {
            let x = eval_interval_scope(a, ctx, [I::point(0.0); 3], None);
            if !(x.lo.is_finite() && x.hi.is_finite()) {
                return I::ENTIRE;
            }
            add_o(s, interval::bin(BinOp::Mul, x, sums[*si][*ii].1).0)
        })
    };
    let x = total(k);
    match mean && k > 0 {
        false => x,
        true => {
            let w = total(0);
            if !(w.lo > 0.0) {
                return I::ENTIRE;
            }
            interval::bin(BinOp::Div, x, w).0
        }
    }
}

fn halved(alphas: &[Vec<(Tape, (usize, usize))>], sums: &[Vec<(f64, I)>], mean: bool, c: Comparison, over: &Ctx, span: (f64, f64)) -> Option<(Status, Option<f64>, usize)> {
    let first = usize::from(mean);
    let mut queue = std::collections::VecDeque::from([span]);
    let mut asked = 0;
    while let Some(p) = queue.pop_front() {
        asked += 1;
        let ctx = Ctx { t: span_mid(p), t_span: Some(p), ..over.clone() };
        let values: Vec<I> = (first..alphas.len()).map(|k| piece_value(alphas, sums, mean, k, &ctx)).collect();
        if values.iter().any(|&x| c.fails_on(x)) {
            return Some((Status::Fails, Some(span_mid(p)), asked));
        }
        if values.iter().all(|&x| c.holds_on(x)) {
            continue;
        }
        let mid = span_mid(p);
        if asked + queue.len() + 2 > PIECES || !(p.0 < mid && mid < p.1) {
            return None;
        }
        queue.extend([(p.0, mid), (mid, p.1)]);
    }
    Some((Status::Holds, None, asked))
}
