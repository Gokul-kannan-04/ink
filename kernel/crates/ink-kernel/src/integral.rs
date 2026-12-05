mod cells;
pub use cells::PASS_CELLS;

use crate::search::{self, Node, Precision, Smear, Test};
use ink_core::V3;
use ink_core::eval::{Ctx, eval_interval, eval_interval_every, eval_interval_grad, eval_interval_grad_every, eval_point, eval_points, throttled_count};
use ink_core::graph::Fingerprint;
use ink_core::graph::{BinOp, UnOp};
use ink_core::interval::{G, I, add_o, div_o, mag, mul_o, sub_o, un};
use ink_core::tape::{BOTH, FIRST, Op, SECOND, Tape};
use rayon::prelude::*;
use std::collections::HashSet;
use std::sync::Arc;

pub const ACCURACY: f64 = 0.02;

pub const BOXES: usize = 1 << 20;

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Until {
    Accuracy(f64),
    Moments(f64),
    Res(f64),
}

#[derive(Clone, Debug, serde::Serialize, serde::Deserialize)]
pub struct Measured {
    pub sums: Vec<f64>,
    pub about: V3,
    pub lo: Vec<f64>,
    pub hi: Vec<f64>,
    pub res: f64,
    pub boxes: usize,
    pub settled: bool,
    pub why: Option<String>,
    pub sampled: Option<f64>,
    pub moved: Vec<f64>,
}

impl Measured {
    pub fn error(&self, k: usize) -> f64 {
        (self.sums[k] - self.lo[k]).max(self.hi[k] - self.sums[k])
    }

    pub fn moments(&self) -> crate::rigid::Moments {
        crate::rigid::Moments { about: self.about, m: std::array::from_fn(|k| self.sums[k]) }
    }

    pub fn volume(&self) -> f64 {
        self.sums[10]
    }

    pub fn unsettled(&self) -> Option<String> {
        (!self.settled).then(|| self.why.clone().unwrap_or_default())
    }
}

pub fn measured(shape: &Arc<Tape>, gs: &[Option<&Tape>], moments: bool, ctx: &Ctx, lo: V3, hi: V3, until: Until) -> Measured {
    if let Some(m) = uniform(shape, gs, moments, ctx, lo, hi, until) {
        return m;
    }
    let tapes: Vec<&Tape> = std::iter::once(&**shape).chain(gs.iter().flatten().copied()).collect();
    let inputs = |fp: &mut Fingerprint, kind: u64, v: f64| {
        fp.word(kind).word(v.to_bits()).word(gs.len() as u64).word(moments as u64);
        gs.iter().for_each(|g| _ = fp.word(g.is_some() as u64));
    };
    let (kind, v) = match until {
        Until::Accuracy(a) => (0, a),
        Until::Res(r) => (1, r),
        Until::Moments(a) => (2, a),
    };
    let kept = match until {
        Until::Accuracy(a) | Until::Moments(a) if moments && !gs.is_empty() => {
            let ctx = ctx.project(&tapes);
            let mut fp = Fingerprint::default();
            fp.str("measured, kept");
            lo.iter().chain(&hi).for_each(|x| _ = fp.f64(*x));
            inputs(&mut fp, 0, a);
            for t in &tapes {
                let ps = t.params_read();
                fp.word(ps.len() as u64);
                ps.iter().for_each(|&k| _ = fp.word(k as u64));
                for inst in &t.ssa {
                    if let Op::Var(ink_core::graph::Var::Param(k)) = inst.op {
                        fp.word(k as u64);
                    }
                }
                fp.word(u64::MAX);
            }
            crate::cache::question(&mut fp, &tapes, &ctx).map(|_| fp.value())
        }
        _ => None,
    };
    crate::cache::memo_region(crate::code(), "measured", &tapes, ctx, (lo, hi), |fp| inputs(fp, kind, v), |ctx| integrate_kept(shape, gs, moments, ctx, lo, hi, until, kept))
}

fn uniform(shape: &Arc<Tape>, gs: &[Option<&Tape>], moments: bool, ctx: &Ctx, lo: V3, hi: V3, until: Until) -> Option<Measured> {
    let b: [I; 3] = std::array::from_fn(|k| I::new(lo[k], hi[k]));
    let c = about(lo, hi);
    let factors: Vec<Option<(f64, I)>> = gs
        .iter()
        .map(|g| {
            let g = (*g)?;
            let plain = g.ssa.iter().all(|x| match x.op {
                Op::Var(v) => !matches!(v, ink_core::graph::Var::X | ink_core::graph::Var::Y | ink_core::graph::Var::Z),
                Op::Const(_) | Op::Un(_) | Op::Bin(_) | Op::Select | Op::Tag(_) => true,
                _ => false,
            });
            let (v, r) = (eval_point(g, ctx, c), eval_interval(g, ctx, b, None));
            (plain && v.is_finite() && r.lo.is_finite() && r.hi.is_finite()).then_some((v, r))
        })
        .collect();
    if factors.iter().all(Option::is_none) {
        return None;
    }
    let ones: Vec<Option<&Tape>> = gs.iter().zip(&factors).map(|(g, f)| if f.is_some() { None } else { *g }).collect();
    let mut m = measured(shape, &ones, moments, ctx, lo, hi, until);
    let mut k = 0;
    for (i, f) in factors.iter().enumerate() {
        let terms = if i == 0 && moments { MOMENTS.len() } else { 1 };
        if let Some((v, r)) = *f {
            for j in k..k + terms {
                let w = mul_o(r, I::new(m.lo[j], m.hi[j]));
                (m.lo[j], m.hi[j]) = (w.lo, w.hi);
                m.sums[j] = (v * m.sums[j]).max(w.lo).min(w.hi);
                m.moved[j] *= v.abs();
            }
        }
        k += terms;
    }
    Some(m)
}

/// The region's centre: about the origin, a far body's second moments round away.
fn about(lo: V3, hi: V3) -> V3 {
    std::array::from_fn(|k| 0.5 * lo[k] + 0.5 * hi[k])
}

#[inline]
fn box_sides(b: [I; 3]) -> [I; 3] {
    b.map(|x| sub_o(I::point(x.hi), I::point(x.lo)))
}

#[inline]
fn box_volume(b: [I; 3]) -> I {
    let side = box_sides(b);
    mul_o(mul_o(side[0], side[1]), side[2])
}

#[inline]
fn intersect(a: I, b: I) -> I {
    I::new(a.lo.max(b.lo), a.hi.min(b.hi))
}

#[inline]
fn narrow(a: I, b: I) -> I {
    let (lo, hi) = (a.lo.max(b.lo), a.hi.min(b.hi));
    if lo <= hi { I::new(lo, hi) } else { a }
}

/// 2x2x2 Gauss points: exact for an integrand of degree 3.
fn gauss_points(b: [I; 3]) -> [V3; 8] {
    let c = b.map(|x| x.mid());
    let g = 0.5 / 3f64.sqrt();
    std::array::from_fn(|k| std::array::from_fn(|a| c[a] + if (k >> a) & 1 == 1 { g } else { -g } * (b[a].hi - b[a].lo)))
}

fn eval_integrand(g: Option<&Tape>, ctx: &Ctx, pts: &[V3], out: &mut Vec<f64>) {
    out.clear();
    match g {
        Some(t) => eval_points(t, ctx, pts, out),
        None => out.resize(pts.len(), 1.0),
    }
}

fn box_shares(t: &Arc<Tape>, ctx: &Ctx, pts: &[V3], sides: V3, wv: f64) -> (Vec<f64>, Vec<V3>, Vec<V3>) {
    let (mut w, mut at, mut var) = (Vec::with_capacity(pts.len()), Vec::with_capacity(pts.len()), Vec::with_capacity(pts.len()));
    for ((f, d, v), p) in shares(t, ctx, pts, sides, 3).into_iter().zip(pts) {
        w.push(f * wv);
        at.push(std::array::from_fn(|k| p[k] + d[k]));
        var.push(v);
    }
    (w, at, var)
}

#[inline]
fn bounded_slope_volume(fc: I, d: [I; 3], b: [I; 3], vol: I) -> I {
    let (lo, hi) = slope_volume(fc, d, b);
    let hi = hi.min(vol.hi);
    I::new(lo.max(0.0).min(hi), hi)
}

pub(crate) const MOMENTS: [fn(V3) -> f64; 10] =
    [|_| 1.0, |p| p[0], |p| p[1], |p| p[2], |p| p[0] * p[0], |p| p[1] * p[1], |p| p[2] * p[2], |p| p[0] * p[1], |p| p[1] * p[2], |p| p[2] * p[0]];

fn moment_integrals(b: [I; 3], about: V3) -> [I; 10] {
    let per: [[I; 3]; 3] = std::array::from_fn(|k| {
        // Each end less `about` as an interval: rounding the box's ends outward would bound a full box's integral too low.
        let (l, h) = (sub_o(I::point(b[k].lo), I::point(about[k])), sub_o(I::point(b[k].hi), I::point(about[k])));
        let side = sub_o(I::point(b[k].hi), I::point(b[k].lo));
        let sq = |v| un(UnOp::Square, v);
        [side, mul_o(mul_o(side, add_o(h, l)), I::point(0.5)), div_o(mul_o(side, add_o(add_o(sq(h), mul_o(h, l)), sq(l))), I::point(3.0))]
    });
    const POW: [[usize; 3]; 10] = [[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [2, 0, 0], [0, 2, 0], [0, 0, 2], [1, 1, 0], [0, 1, 1], [1, 0, 1]];
    POW.map(|p| mul_o(mul_o(per[0][p[0]], per[1][p[1]]), per[2][p[2]]))
}

fn moment_ranges(b: [I; 3]) -> [I; 10] {
    let sq = |x| un(UnOp::Square, x);
    [I::point(1.0), b[0], b[1], b[2], sq(b[0]), sq(b[1]), sq(b[2]), mul_o(b[0], b[1]), mul_o(b[1], b[2]), mul_o(b[2], b[0])]
}

#[derive(Clone)]
struct Held {
    tape: Arc<Tape>,
    share: Arc<[f64]>,
}

struct Integrals<'a> {
    shape: &'a Arc<Tape>,
    gs: &'a [Option<&'a Tape>],
    moments: bool,
    tight_moments: bool,
    about: V3,
    ctx: &'a Ctx,
    n: usize,
}

struct Tested {
    share: Vec<f64>,
    settled: bool,
    smear: [f64; 3],
    tape: Arc<Tape>,
}

impl Integrals<'_> {
    fn terms(&self, i: usize) -> &'static [fn(V3) -> f64] {
        if i == 0 && self.moments { &MOMENTS } else { &MOMENTS[..1] }
    }

    fn at(&self, i: usize, pts: &[V3], v: &[f64], w: &[f64], out: &mut Vec<f64>) {
        self.spread_at(i, pts, v, w, &[], out)
    }

    fn spread_at(&self, i: usize, pts: &[V3], v: &[f64], w: &[f64], var: &[V3], out: &mut Vec<f64>) {
        for (j, term) in self.terms(i).iter().enumerate() {
            let own = |p: usize| if (4..7).contains(&j) && !var.is_empty() { var[p][j - 4] } else { 0.0 };
            out.push(v.iter().zip(pts).zip(w).enumerate().map(|(p, ((a, x), b))| a * (term(std::array::from_fn(|k| x[k] - self.about[k])) + own(p)) * b).sum());
        }
    }

    fn finer(&self, tape: &Arc<Tape>, b: [I; 3], k: [usize; 3]) -> Option<Vec<f64>> {
        if eval_interval(tape, self.ctx, b, None).all_inside() {
            return None;
        }
        let sides: V3 = std::array::from_fn(|a| (b[a].hi - b[a].lo) / k[a] as f64);
        let mut pts = Vec::with_capacity(k[0] * k[1] * k[2]);
        for i in 0..k[2] {
            for j in 0..k[1] {
                for l in 0..k[0] {
                    pts.push([b[0].lo + sides[0] * (l as f64 + 0.5), b[1].lo + sides[1] * (j as f64 + 0.5), b[2].lo + sides[2] * (i as f64 + 0.5)]);
                }
            }
        }
        let wv = sides.iter().product::<f64>();
        let (w, at, var) = box_shares(tape, self.ctx, &pts, sides, wv);
        let mut est = Vec::with_capacity(self.n);
        let mut v = Vec::new();
        for (i, g) in self.gs.iter().enumerate() {
            eval_integrand(*g, self.ctx, &pts, &mut v);
            self.spread_at(i, &at, &v, &w, &var, &mut est);
        }
        Some(est)
    }

    fn share(&self, tape: &Arc<Tape>, b: [I; 3], full: bool, vol: I) -> (Vec<f64>, bool, [f64; 3]) {
        let n = self.n;
        let mut s = vec![0.0; 3 * n];
        let pts = crate::query::box_samples(b, 2);
        let wv = b.iter().map(|x| x.hi - x.lo).product::<f64>() / 8.0;
        let sides = b.map(|x| (x.hi - x.lo) / 2.0);
        let values = |t: Option<&Tape>, at: &[V3]| -> Vec<f64> {
            let mut v = Vec::new();
            eval_integrand(t, self.ctx, at, &mut v);
            v
        };
        let c = b.map(|x| x.mid());
        let gp = gauss_points(b);
        let surface = (!full).then(|| box_shares(tape, self.ctx, &pts, sides, wv));
        let terms = moment_ranges(std::array::from_fn(|k| sub_o(b[k], I::point(self.about[k]))));
        let whole = (full && self.moments).then(|| moment_integrals(b, self.about));
        let complement = (self.tight_moments && !full).then(|| {
            let empty = sub_o(box_volume(b), vol);
            (moment_integrals(b, self.about), I::new(empty.lo.max(0.0), empty.hi))
        });
        let mut tight = true;
        let mut smear = [0.0; 3];
        let mut est = Vec::with_capacity(n);
        let mut k = 0;
        for (i, g) in self.gs.iter().enumerate() {
            let range = g.map_or(I::point(1.0), |t| eval_interval(t, self.ctx, b, None));
            let first = match (g, &surface) {
                (_, Some((w, at, var))) => {
                    self.spread_at(i, at, &values(*g, &pts), w, var, &mut est);
                    mul_o(range, vol)
                }
                (None, None) => {
                    self.at(i, &gp, &[1.0; 8], &[wv; 8], &mut est);
                    vol
                }
                (Some(t), None) => match jump(t, self.ctx, b) {
                    None => {
                        self.at(i, &gp, &values(Some(t), &gp), &[wv; 8], &mut est);
                        let (centred, d) = centred(t, self.ctx, b, vol);
                        let rel = mag(range).max(f64::MIN_POSITIVE);
                        for a in 0..3 {
                            smear[a] += mag(d[a]) * (b[a].hi - b[a].lo) * 0.5 / rel;
                        }
                        intersect(mul_o(range, vol), centred)
                    }
                    Some(j) => {
                        let (va, vb, frac) = (values(Some(&j.a), &pts), values(Some(&j.b), &pts), box_shares(&j.cond, self.ctx, &pts, sides, wv).0);
                        let v: Vec<f64> = (0..8).map(|p| vb[p] + (va[p] - vb[p]) * frac[p] / wv).collect();
                        self.at(i, &pts, &v, &[wv; 8], &mut est);
                        let (rb, (centred, _)) = (eval_interval(&j.b, self.ctx, b, None), centred(&j.b, self.ctx, b, vol));
                        let on_b = intersect(mul_o(rb, vol), centred);
                        let diff = sub_o(eval_interval(&j.a, self.ctx, b, None), eval_interval(&j.b, self.ctx, b, None));
                        let dc = eval_interval_grad(&j.cond, self.ctx, b).d;
                        let fc = eval_interval(&j.cond, self.ctx, c.map(I::point), None);
                        let below = bounded_slope_volume(fc, dc, b, vol);
                        let rel = mag(eval_interval(&j.cond, self.ctx, b, None)).max(f64::MIN_POSITIVE);
                        for a in 0..3 {
                            let m = mag(dc[a]) * (b[a].hi - b[a].lo) * 0.5 / rel;
                            smear[a] += if m.is_finite() { m } else { f64::NAN };
                        }
                        intersect(add_o(on_b, mul_o(diff, below)), mul_o(range, vol))
                    }
                },
            };
            tight &= first.hi - first.lo <= 1e-12 * mag(first);
            for j in 0..self.terms(i).len() {
                let plain = mul_o(mul_o(range, terms[j]), vol);
                let exact = whole.as_ref().filter(|_| range.lo == range.hi || terms[j].lo >= 0.0 || terms[j].hi <= 0.0).map(|w| mul_o(range, w[j]));
                let r = match (j, exact, complement.as_ref()) {
                    (0, _, _) => first,
                    (_, Some(e), _) => intersect(e, plain),
                    (_, None, Some((whole, empty))) if g.is_none() => {
                        // Over the material = over the whole box less over its empty part.
                        narrow(plain, sub_o(whole[j], mul_o(terms[j], *empty)))
                    }
                    _ => plain,
                };
                s[k] = est[k].clamp(r.lo, r.hi);
                (s[n + k], s[2 * n + k]) = (r.lo, r.hi);
                k += 1;
            }
        }
        (s, tight, smear)
    }

    fn test(&self, tape: &Arc<Tape>, b: [I; 3]) -> Option<Tested> {
        let mut ch = vec![BOTH; tape.len()];
        let r = eval_interval(tape, self.ctx, b, Some(&mut ch));
        if r.none_inside() {
            return None;
        }
        let vol = box_volume(b);
        if r.all_inside() {
            let (share, settled, smear) = self.share(tape, b, true, vol);
            return Some(Tested { share, settled, smear, tape: tape.clone() });
        }
        let held = tape.narrowed_much(&ch);
        let signed = (self.tight_moments && has_sign_join(&held)).then(|| crate::query::signed(&held, self.ctx, b));
        let sub = signed.as_ref().unwrap_or(&held);
        let over = joins(sub).then(|| every_value(sub, self.ctx, b));
        let d = over_slopes(sub, self.ctx, b, over.as_ref());
        let c = b.map(|x| x.mid());
        let fc = eval_interval(sub, self.ctx, c.map(I::point), None);
        let v = bounded_slope_volume(fc, d, b, vol);
        let v = over.map_or(v, |(over, _)| narrow(v, branch_volume(sub, self.ctx, b, vol, over)));
        let (share, settled, _) = self.share(sub, b, false, v);
        let smear = std::array::from_fn(|k| {
            let m = mag(d[k]) * (b[k].hi - b[k].lo) * 0.5;
            if m.is_finite() { m } else { f64::NAN }
        });
        Some(Tested { share, settled, smear, tape: held })
    }
}

struct Jump {
    cond: Arc<Tape>,
    a: Tape,
    b: Tape,
}

fn jump(g: &Tape, ctx: &Ctx, b: [I; 3]) -> Option<Jump> {
    let mut ch = vec![BOTH; g.len()];
    eval_interval(g, ctx, b, Some(&mut ch));
    let g = g.simplify(&ch);
    let strip = |mut j: usize| {
        while let Op::Tag(_) = g.ssa[j].op {
            j = g.ssa[j].a as usize;
        }
        j
    };
    let mut selects = (0..g.len()).filter(|&i| matches!(g.ssa[i].op, Op::Select) && strip(g.ssa[i].b as usize) != strip(g.ssa[i].c as usize));
    let (Some(i), None) = (selects.next(), selects.next()) else { return None };
    let mut pick = vec![BOTH; g.len()];
    pick[i] = FIRST;
    let a = g.simplify(&pick);
    pick[i] = SECOND;
    Some(Jump { cond: Arc::new(g.cone(g.ssa[i].a as usize)), a, b: g.simplify(&pick) })
}

fn centred(g: &Tape, ctx: &Ctx, b: [I; 3], vol: I) -> (I, [I; 3]) {
    let side = box_sides(b);
    let gg = eval_interval_grad(g, ctx, b);
    let centre: V3 = b.map(|x| x.mid());
    let mut centred = mul_o(vol, eval_interval(g, ctx, centre.map(I::point), None));
    for k in 0..3 {
        let area = mul_o(side[(k + 1) % 3], side[(k + 2) % 3]);
        let half = |d: I| mul_o(mul_o(area, mul_o(d, d)), I::point(0.5));
        let up = half(sub_o(I::point(b[k].hi), I::point(centre[k])));
        let down = half(sub_o(I::point(centre[k]), I::point(b[k].lo)));
        centred = add_o(centred, sub_o(mul_o(gg.d[k], up), mul_o(gg.d[k], down)));
    }
    (centred, gg.d)
}

/// Exact for a flat face, to rounding.
fn slope_volume(fc: I, d: [I; 3], b: [I; 3]) -> (f64, f64) {
    let c: V3 = b.map(|x| x.mid());
    let (above, below): ([I; 3], [I; 3]) = (std::array::from_fn(|k| sub_o(I::point(b[k].hi), I::point(c[k]))), std::array::from_fn(|k| sub_o(I::point(c[k]), I::point(b[k].lo))));
    let (mut lo, mut hi) = (I::point(0.0), I::point(0.0));
    for o in 0..8 {
        let up: [bool; 3] = std::array::from_fn(|k| (o >> k) & 1 == 1);
        let h: [I; 3] = std::array::from_fn(|k| if up[k] { above[k] } else { below[k] });
        let least: [f64; 3] = std::array::from_fn(|k| if up[k] { d[k].lo } else { -d[k].hi });
        let most: [f64; 3] = std::array::from_fn(|k| if up[k] { d[k].hi } else { -d[k].lo });
        hi = add_o(hi, I::point(cut(fc.lo, least, h, true)));
        lo = add_o(lo, I::point(cut(fc.hi, most, h, false)));
    }
    (lo.lo, hi.hi)
}

/// Max: both below, so at least |A| + |B| - |box| and at most the lesser; min: at least the greater, at most |A| + |B|.
fn branch_volume(t: &Tape, ctx: &Ctx, b: [I; 3], vol: I, over: Vec<G>) -> I {
    let at = eval_interval_every(t, ctx, b.map(|x| I::point(x.mid())));
    let mut joins = vec![false; t.ssa.len()];
    for (j, ins) in t.ssa.iter().enumerate() {
        let (args, n) = ins.args();
        joins[j] = matches!(ins.op, Op::Bin(BinOp::Max | BinOp::Min | BinOp::Emax) | Op::Un(UnOp::Abs) | Op::Select) || args[..n].iter().any(|&a| joins[a as usize]);
    }
    let terms = Terms { t, b, vol, over, at, joins, visits: std::cell::Cell::new(TERM_VISITS) };
    let mut memo = std::collections::HashMap::new();
    terms.below(t.ssa.len() - 1, false, I::point(0.0), 64, &mut memo)
}

fn has_sign_join(t: &Tape) -> bool {
    let above_0 = |k: u32| matches!(t.ssa[k as usize].op, Op::Const(c) if c > 0.0);
    let mut i = t.len() - 1;
    loop {
        let ins = t.ssa[i];
        match ins.op {
            Op::Tag(_) | Op::Un(UnOp::Neg) => i = ins.a as usize,
            Op::Bin(BinOp::Mul) if above_0(ins.a) => i = ins.b as usize,
            Op::Bin(BinOp::Mul) if above_0(ins.b) => i = ins.a as usize,
            Op::Bin(BinOp::Max | BinOp::Min | BinOp::Emax) => return true,
            _ => return false,
        }
    }
}

fn joins(t: &Tape) -> bool {
    t.ssa.iter().any(|x| matches!(x.op, Op::Bin(BinOp::Max | BinOp::Min | BinOp::Emax) | Op::Un(UnOp::Abs) | Op::Select))
}

fn every_value(t: &Tape, ctx: &Ctx, b: [I; 3]) -> (Vec<G>, bool) {
    let throttled = throttled_count();
    let over = eval_interval_grad_every(t, ctx, b);
    let own = t.remainders.is_empty() && throttled_count() == throttled;
    (over, own)
}

fn over_slopes(t: &Tape, ctx: &Ctx, b: [I; 3], over: Option<&(Vec<G>, bool)>) -> [I; 3] {
    match over {
        Some((over, true)) => over[over.len() - 1].d,
        _ => eval_interval_grad(t, ctx, b).d,
    }
}

struct Terms<'a> {
    t: &'a Tape,
    b: [I; 3],
    vol: I,
    over: Vec<G>,
    at: Vec<I>,
    joins: Vec<bool>,
    visits: std::cell::Cell<usize>,
}

const KINK_SEARCH: usize = 64;

const TERM_VISITS: usize = 1024;

type Memo = std::collections::HashMap<(usize, bool, u64, u64), I>;

impl Terms<'_> {
    /// Never NaN (an unbounded slope leaves the whole box): the joins' bounds rely on it.
    fn own(&self, fc: I, d: [I; 3], range: I) -> I {
        if range.hi < 0.0 {
            return self.vol;
        }
        if range.lo >= 0.0 {
            return I::point(0.0);
        }
        bounded_slope_volume(fc, d, self.b, self.vol)
    }

    fn both(&self, a: I, c: I) -> I {
        I::new(sub_o(add_o(I::point(a.lo), I::point(c.lo)), I::point(self.vol.hi)).lo.max(0.0), a.hi.min(c.hi))
    }

    fn either(&self, a: I, c: I) -> I {
        I::new(a.lo.max(c.lo), add_o(I::point(a.hi), I::point(c.hi)).hi.min(self.vol.hi))
    }

    fn point(&self, k: usize) -> Option<I> {
        let v = self.over[k].v;
        (v.lo == v.hi && v.lo.is_finite()).then_some(v)
    }

    fn number(&self, k: usize) -> Option<I> {
        self.point(k).filter(|v| v.lo != 0.0)
    }

    fn below(&self, j: usize, flip: bool, t: I, depth: u32, memo: &mut Memo) -> I {
        let key = (j, flip, t.lo.to_bits(), t.hi.to_bits());
        if let Some(&x) = memo.get(&key) {
            return x;
        }
        let left = self.visits.get();
        let follow = depth > 0 && self.joins[j] && left > 0 && t.lo.is_finite() && t.hi.is_finite();
        if follow && let Some((k, flip, t)) = self.through(j, flip, t) {
            self.visits.set(left - 1);
            let x = self.below(k, flip, t, depth - 1, memo);
            memo.insert(key, x);
            return x;
        }
        let sign = |x: I| if flip { un(UnOp::Neg, x) } else { x };
        let (g, c) = (&self.over[j], self.at[j]);
        let mine = self.own(sub_o(sign(c), t), g.d.map(sign), sub_o(sign(g.v), t));
        let ins = self.t.ssa[j];
        let (a, e) = (ins.a as usize, ins.b as usize);
        let joined = if !follow || mine.lo == mine.hi {
            None
        } else {
            self.visits.set(left - 1);
            match ins.op {
                Op::Lipschitz => Some(self.below(a, flip, t, depth - 1, memo)),
                // An emax is its max only at levels of at most 0.
                Op::Bin(BinOp::Max | BinOp::Min) => {
                    let (x, y) = (self.below(a, flip, t, depth - 1, memo), self.below(e, flip, t, depth - 1, memo));
                    Some(if matches!(ins.op, Op::Bin(BinOp::Min)) == flip { self.both(x, y) } else { self.either(x, y) })
                }
                Op::Bin(BinOp::Emax) if if flip { t.lo >= 0.0 } else { t.hi <= 0.0 } => {
                    let (x, y) = (self.below(a, flip, t, depth - 1, memo), self.below(e, flip, t, depth - 1, memo));
                    Some(if flip { self.either(x, y) } else { self.both(x, y) })
                }
                Op::Select => {
                    let (cond, c) = (self.over[a].v, ins.c as usize);
                    Some(if cond.hi < 0.0 {
                        self.below(e, flip, t, depth - 1, memo)
                    } else if cond.lo >= 0.0 {
                        self.below(c, flip, t, depth - 1, memo)
                    } else {
                        let (x, y) = (self.below(e, flip, t, depth - 1, memo), self.below(c, flip, t, depth - 1, memo));
                        I::new(self.both(x, y).lo, self.either(x, y).hi)
                    })
                }
                _ => self.kink(j, flip, t),
            }
        };
        let x = joined.map_or(mine, |w| narrow(mine, w));
        memo.insert(key, x);
        x
    }

    fn through(&self, j: usize, flip: bool, t: I) -> Option<(usize, bool, I)> {
        let sign = |x: I| if flip { un(UnOp::Neg, x) } else { x };
        let scaled = |x: usize, n: I| match n {
            n if n.lo > 0.0 => Some((x, flip, div_o(t, n))),
            n if n.hi < 0.0 => Some((x, !flip, div_o(t, un(UnOp::Neg, n)))),
            _ => None,
        };
        let ins = self.t.ssa[j];
        let (a, e) = (ins.a as usize, ins.b as usize);
        match ins.op {
            Op::Tag(_) => Some((a, flip, t)),
            Op::Un(UnOp::Neg) => Some((a, !flip, t)),
            Op::Bin(op @ (BinOp::Add | BinOp::Sub)) => match (self.point(a), self.point(e)) {
                (_, Some(n)) => Some((a, flip, sub_o(t, sign(if op == BinOp::Sub { un(UnOp::Neg, n) } else { n })))),
                (Some(n), _) => Some((e, flip != (op == BinOp::Sub), sub_o(t, sign(n)))),
                _ => None,
            },
            Op::Bin(BinOp::Mul) if a != e => match (self.number(a), self.number(e)) {
                (_, Some(n)) => scaled(a, n),
                (Some(n), _) => scaled(e, n),
                _ => None,
            },
            Op::Bin(BinOp::Div) => self.number(e).and_then(|n| scaled(a, div_o(I::point(1.0), n))),
            _ => None,
        }
    }

    fn kink(&self, j: usize, flip: bool, t: I) -> Option<I> {
        let one = I::point(if flip { -1.0 } else { 1.0 });
        let mut rest = Vec::new();
        let mut budget = KINK_SEARCH;
        let (m, g, a) = self.path(j, one, &mut rest, &mut budget)?;
        if rest.iter().any(|&(k, _)| self.reads(k, m)) {
            return None;
        }
        let side = |s: f64| {
            let a = mul_o(a, I::point(s));
            let sum = |f: &dyn Fn(usize) -> I| rest.iter().fold(if s == 0.0 { I::point(0.0) } else { mul_o(a, f(g)) }, |acc, &(k, c)| add_o(acc, mul_o(c, f(k))));
            let d = std::array::from_fn(|k| sum(&|i| self.over[i].d[k]));
            self.own(sub_o(sum(&|i| self.at[i]), t), d, sub_o(sum(&|i| self.over[i].v), t))
        };
        let (x, y, q) = (side(1.0), side(-1.0), side(0.0));
        let up = |u: f64, w: f64| add_o(I::point(u), I::point(w));
        // With a > 0 the sides together hold at least q's and at most |A| + |B| less it; with a < 0 the reverse.
        Some(if a.lo > 0.0 {
            let w = self.both(x, y);
            I::new(w.lo, w.hi.min(sub_o(up(x.hi, y.hi), I::point(q.lo)).hi.max(w.lo)))
        } else {
            let w = self.either(x, y);
            I::new(w.lo.max(sub_o(up(x.lo, y.lo), I::point(q.hi)).lo.min(w.hi)), w.hi)
        })
    }

    fn path(&self, j: usize, coef: I, rest: &mut Vec<(usize, I)>, budget: &mut usize) -> Option<(usize, usize, I)> {
        if *budget == 0 {
            return None;
        }
        *budget -= 1;
        let ins = self.t.ssa[j];
        let (a, b) = (ins.a as usize, ins.b as usize);
        let either = |rest: &mut Vec<(usize, I)>, budget: &mut usize, (p, cp): (usize, I), (o, co): (usize, I)| {
            let n = rest.len();
            rest.push((o, co));
            if let Some(x) = self.path(p, cp, rest, budget) {
                return Some(x);
            }
            rest.truncate(n);
            None
        };
        match ins.op {
            Op::Tag(_) | Op::Lipschitz => self.path(a, coef, rest, budget),
            Op::Un(UnOp::Neg) => self.path(a, un(UnOp::Neg, coef), rest, budget),
            Op::Un(UnOp::Abs) => {
                let r = self.over[a].v;
                (r.lo < 0.0 && r.hi > 0.0 && (coef.lo > 0.0 || coef.hi < 0.0)).then_some((j, a, coef))
            }
            Op::Bin(BinOp::Mul) if ins.a != ins.b => match (self.number(a), self.number(b)) {
                (_, Some(c)) => self.path(a, mul_o(coef, c), rest, budget),
                (Some(c), _) => self.path(b, mul_o(coef, c), rest, budget),
                _ => None,
            },
            Op::Bin(BinOp::Div) => self.number(b).and_then(|c| self.path(a, div_o(coef, c), rest, budget)),
            Op::Bin(op @ (BinOp::Add | BinOp::Sub)) => {
                let other = if op == BinOp::Sub { un(UnOp::Neg, coef) } else { coef };
                either(rest, budget, (a, coef), (b, other)).or_else(|| either(rest, budget, (b, other), (a, coef)))
            }
            _ => None,
        }
    }

    fn reads(&self, k: usize, m: usize) -> bool {
        let mut seen = HashSet::new();
        let mut stack = vec![k];
        while let Some(i) = stack.pop() {
            if i == m {
                return true;
            }
            // A value reads only those before it.
            if i < m || !seen.insert(i) {
                continue;
            }
            let (args, n) = self.t.ssa[i].args();
            stack.extend(args[..n].iter().map(|&x| x as usize));
        }
        false
    }
}

/// The formula's rounding grows as the inverse square of the smallest term's share.
const TAU: f64 = 1e-3;

/// At most 200 eps / TAU^2 of a probability, rounded up.
const ROUNDING: f64 = 1e-7;

fn cut(r: f64, a: [f64; 3], h: [I; 3], upper: bool) -> f64 {
    let h: [f64; 3] = h.map(|x| if upper { x.hi } else { x.lo.max(0.0) });
    let (pick, nudge) = if upper { ((|x: I| x.hi) as fn(I) -> f64, 1.0 + 4.0 * f64::EPSILON) } else { ((|x: I| x.lo) as fn(I) -> f64, 1.0 - 4.0 * f64::EPSILON) };
    let full = h[0] * h[1] * h[2] * nudge;
    if !(full > 0.0) {
        return 0.0;
    }
    if !r.is_finite() || a.iter().any(|x| !x.is_finite()) {
        return if upper { full } else { 0.0 };
    }
    // An upper bound takes r and b_k = a_k h_k low; Y_k -> 1 - Y_k where b_k < 0 makes every term nonnegative.
    let low = |x: I| if upper { x.lo } else { x.hi };
    let b: [f64; 3] = std::array::from_fn(|k| low(mul_o(I::point(a[k]), I::point(h[k]))));
    let mut s = I::point(-r);
    for &bk in b.iter().filter(|&&x| x < 0.0) {
        s = sub_o(s, I::point(bk));
    }
    let p = uniform_sum_below(b.map(f64::abs), pick(s), upper);
    pick(mul_o(I::point(p), I::point(full)))
}

fn uniform_sum_below(c: [f64; 3], s: f64, upper: bool) -> f64 {
    let top = c.iter().copied().fold(0.0, f64::max);
    let mut s = I::point(s);
    let (mut kept, mut m) = ([0.0; 3], 0);
    for &x in &c {
        if x > TAU * top {
            kept[m] = x;
            m += 1;
        } else if !upper {
            s = sub_o(s, I::point(x));
        }
    }
    let s = if upper { s.hi } else { s.lo };
    if !(s > 0.0) {
        return 0.0;
    }
    let kept = &mut kept[..m];
    let total = kept.iter().sum::<f64>();
    if s >= total * (1.0 + 8.0 * f64::EPSILON) {
        return 1.0;
    }
    if m == 0 {
        return 1.0;
    }
    // In units of the largest term so the powers neither underflow nor overflow; each quotient rounded to widen.
    let (up, down): (fn(f64) -> f64, fn(f64) -> f64) = (f64::next_up, f64::next_down);
    let (toward_terms, toward_s) = if upper { (down, up) } else { (up, down) };
    let unit = kept.iter().copied().fold(0.0, f64::max);
    kept.iter_mut().for_each(|x| *x = toward_terms(*x / unit));
    let kept = &*kept;
    let (s, total) = (toward_s(s / unit), kept.iter().sum::<f64>());
    let cdf = |s: f64| {
        let mut acc = 0.0;
        for set in 0..1usize << m {
            let shift: f64 = (0..m).filter(|k| set >> k & 1 == 1).map(|k| kept[k]).sum();
            let x = s - shift;
            if x > 0.0 {
                let t = x.powi(m as i32);
                acc += if set.count_ones() % 2 == 0 { t } else { -t };
            }
        }
        let fact = [1.0, 1.0, 2.0, 6.0][m];
        acc / (fact * kept.iter().product::<f64>())
    };
    let p = if s > 0.5 * total { 1.0 - cdf(total - s) } else { cdf(s) };
    if upper { (p + ROUNDING).min(1.0) } else { (p - ROUNDING).max(0.0) }
}

fn shares(t: &Arc<Tape>, ctx: &Ctx, pts: &[V3], s: V3, depth: u32) -> Vec<(f64, V3, V3)> {
    shares_with(t, pts, s, depth, |roots| ink_core::eval::eval_grads_at(t, ctx, pts, roots))
}

fn shares_with(t: &Tape, pts: &[V3], s: V3, depth: u32, grads: impl FnOnce(&[usize]) -> Vec<Vec<[f64; 4]>>) -> Vec<(f64, V3, V3)> {
    struct Branch {
        gradient: usize,
        children: Option<(usize, usize, bool)>,
    }
    fn visit(t: &Tape, mut i: usize, depth: u32, branches: &mut Vec<Branch>) -> usize {
        let gradient = i;
        while let Op::Tag(_) | Op::Lipschitz = t.ssa[i].op {
            i = t.ssa[i].a as usize;
        }
        let ins = t.ssa[i];
        let children = match ins.op {
            Op::Bin(op @ (BinOp::Min | BinOp::Max | BinOp::Emax)) if depth > 0 => {
                Some((visit(t, ins.a as usize, depth - 1, branches), visit(t, ins.b as usize, depth - 1, branches), op != BinOp::Min))
            }
            _ => None,
        };
        branches.push(Branch { gradient, children });
        branches.len() - 1
    }
    let mut branches = Vec::new();
    let root = visit(t, t.len() - 1, depth, &mut branches);
    let read = if branches[root].children.is_some() { root } else { root + 1 };
    let mut roots: Vec<_> = branches[..read].iter().map(|b| b.gradient).collect();
    roots.sort_unstable();
    roots.dedup();
    let gradients = grads(&roots);
    for b in &mut branches[..read] {
        b.gradient = roots.binary_search(&b.gradient).unwrap();
    }
    let mut values = Vec::with_capacity(branches.len());
    (0..pts.len())
        .map(|p| {
            values.clear();
            for b in &branches {
                values.push(match b.children {
                    Some((a, b, intersection)) => combined(values[a], values[b], &gradients[branches[a].gradient][p], &gradients[branches[b].gradient][p], intersection),
                    None => {
                        let g = &gradients[b.gradient][p];
                        let f = fraction(g, s);
                        let (c, v) = centroid(g, s, f);
                        (f, c, v)
                    }
                });
            }
            values[root]
        })
        .collect()
}

fn centroid(f: &[f64; 4], s: V3, share: f64) -> (V3, V3) {
    let range: f64 = (0..3).map(|k| (f[k + 1] * s[k]).abs()).sum();
    if !(range > 0.0 && range.is_finite()) {
        return ([0.0; 3], s.map(|x| x * x / 12.0));
    }
    let part = |k: usize| (f[k + 1] * s[k]).abs() / range;
    let long = |k: usize| s[k] * (1.0 - (1.0 - share) * part(k));
    (std::array::from_fn(|k| -(1.0 - share) * 0.5 * s[k] * f[k + 1] * s[k] / range), std::array::from_fn(|k| long(k) * long(k) / 12.0))
}

fn combined((fa, ca, va): (f64, V3, V3), (fb, cb, vb): (f64, V3, V3), ga: &[f64; 4], gb: &[f64; 4], intersection: bool) -> (f64, V3, V3) {
    let (na, nb) = ((ga[1] * ga[1] + ga[2] * ga[2] + ga[3] * ga[3]).sqrt(), (gb[1] * gb[1] + gb[2] * gb[2] + gb[3] * gb[3]).sqrt());
    let cos = (ga[1] * gb[1] + ga[2] * gb[2] + ga[3] * gb[3]) / (na * nb);
    let both = |a: f64, b: f64| match cos {
        c if c < -0.5 => (a + b - 1.0).max(0.0),
        c if c > 0.5 => a.min(b),
        _ => a * b,
    };
    let f = if intersection { both(fa, fb) } else { 1.0 - both(1.0 - fa, 1.0 - fb) };
    let f = if f.is_finite() {
        f.clamp(0.0, 1.0)
    } else if intersection {
        fa.min(fb)
    } else {
        fa.max(fb)
    };
    let c: V3 = match intersection {
        true => std::array::from_fn(|k| ca[k] + cb[k]),
        false if fa + fb > 0.0 => std::array::from_fn(|k| (fa * ca[k] + fb * cb[k]) / (fa + fb)),
        false => [0.0; 3],
    };
    let v: V3 = std::array::from_fn(|k| if intersection { va[k].min(vb[k]) } else { va[k].max(vb[k]) });
    (f, c, v)
}

fn fraction(f: &[f64; 4], s: V3) -> f64 {
    if !f.iter().all(|x| x.is_finite()) {
        return if f[0] < 0.0 { 1.0 } else { 0.0 };
    }
    // f + sum_k g_k s_k (Y_k - 1/2) < 0, Y uniform on [0, 1]^3.
    let b: V3 = std::array::from_fn(|k| f[k + 1] * s[k]);
    let start = -f[0] + 0.5 * b.iter().sum::<f64>() - b.iter().filter(|&&x| x < 0.0).sum::<f64>();
    let (up, down) = (uniform_sum_below(b.map(f64::abs), start, true), uniform_sum_below(b.map(f64::abs), start, false));
    0.5 * (up + down)
}

pub fn integrate(shape: &Arc<Tape>, gs: &[Option<&Tape>], moments: bool, ctx: &Ctx, lo: V3, hi: V3, until: Until) -> Measured {
    integrate_within(shape, gs, moments, ctx, lo, hi, until, BOXES, None, false).0
}

#[allow(clippy::too_many_arguments)]
fn integrate_kept(shape: &Arc<Tape>, gs: &[Option<&Tape>], moments: bool, ctx: &Ctx, lo: V3, hi: V3, until: Until, key: Option<u128>) -> Measured {
    let resumed = match (until, key) {
        (Until::Moments(_), Some(k)) => match kept(k) {
            Some(Kept::Done(m)) => return m,
            Some(Kept::Paused(p)) => Some(p),
            None => None,
        },
        _ => None,
    };
    let keeps = key.is_some() && matches!(until, Until::Accuracy(_));
    let (m, k) = integrate_within(shape, gs, moments, ctx, lo, hi, until, BOXES, resumed, keeps);
    if let (Some(key), Some(k)) = (key, k) {
        keep(key, k);
    }
    m
}

enum Kept {
    Paused(Paused),
    Done(Measured),
}

struct Paused {
    s: search::Search<Held, ()>,
    open: Vec<f64>,
    settled: Vec<f64>,
    marks: Vec<(usize, f64, f64)>,
    moment_marks: Vec<(usize, f64, f64)>,
    mark: usize,
}

static KEPT: std::sync::Mutex<Vec<(u128, Kept)>> = std::sync::Mutex::new(Vec::new());
const KEEP: usize = 4;
const KEEP_DONE: usize = 64;

fn keep(key: u128, k: Kept) {
    let mut dropped = Vec::new();
    {
        let mut kept = KEPT.lock().unwrap_or_else(|e| e.into_inner());
        let paused = |k: &Kept| matches!(k, Kept::Paused(_));
        let mut i = 0;
        while i < kept.len() {
            if kept[i].0 == key {
                dropped.push(kept.remove(i));
            } else {
                i += 1;
            }
        }
        let alike = paused(&k);
        if kept.iter().filter(|(_, x)| paused(x) == alike).count() >= if alike { KEEP } else { KEEP_DONE } {
            let oldest = kept.iter().position(|(_, x)| paused(x) == alike).expect("one alike");
            dropped.push(kept.remove(oldest));
        }
        kept.push((key, k));
    }
    drop(dropped);
}

fn kept(key: u128) -> Option<Kept> {
    let mut kept = KEPT.lock().unwrap_or_else(|e| e.into_inner());
    let i = kept.iter().position(|(q, _)| *q == key)?;
    Some(kept.remove(i).1)
}

#[allow(clippy::too_many_arguments)]
fn integrate_within(
    shape: &Arc<Tape>,
    gs: &[Option<&Tape>],
    moments: bool,
    ctx: &Ctx,
    lo: V3,
    hi: V3,
    until: Until,
    boxes: usize,
    resumed: Option<Paused>,
    keeps: bool,
) -> (Measured, Option<Kept>) {
    let keeps = keeps && moments && !gs.is_empty() && matches!(until, Until::Accuracy(_));
    let n = gs.len() + if moments && !gs.is_empty() { 9 } else { 0 };
    let tight_moments = moments && matches!(gs.first(), Some(None)) && matches!(until, Until::Accuracy(a) | Until::Moments(a) if a < ACCURACY) && has_sign_join(shape);
    let q = Integrals { shape, gs, moments, tight_moments, about: about(lo, hi), ctx, n };
    let b: [I; 3] = std::array::from_fn(|k| I::new(lo[k], hi[k]));
    let done = |sums: Vec<f64>, lo: Vec<f64>, hi: Vec<f64>, res: f64, boxes: usize, why: Option<String>, moved: Vec<f64>| Measured {
        about: q.about,
        moved,
        sampled: None,
        sums,
        lo,
        hi,
        res,
        boxes,
        settled: why.is_none(),
        why,
    };
    let side = crate::query::max_extent(lo, hi);
    let Some(root) = q.test(q.shape, b).filter(|_| n > 0) else { return (done(vec![0.0; n], vec![0.0; n], vec![0.0; n], side, 1, None, vec![0.0; n]), None) };
    let firsts: Vec<usize> = (0..gs.len()).map(|i| if moments && i > 0 { i + 9 } else { i }).collect();
    let scale: Vec<f64> = (0..n).map(|k| root.share[n + k].abs().max(root.share[2 * n + k].abs())).collect();
    let ordered: Vec<usize> = firsts.iter().copied().chain(if moments && !gs.is_empty() { 4..7 } else { 0..0 }).collect();
    let width = |s: &[f64]| ordered.iter().filter(|&&k| scale[k] > 0.0).map(|&k| (s[2 * n + k] - s[n + k]) / scale[k]).sum::<f64>();
    let add = |to: &mut [f64], s: &[f64], sign: f64| to.iter_mut().zip(s).for_each(|(t, x)| *t += sign * x);
    // Sum final bounds with outward rounding directly instead of subtracting parent contributions (which can cancel/under-round).
    let add_final = |to: &mut [f64], s: &[f64]| {
        if tight_moments {
            for k in 0..n {
                to[k] += s[k];
                let v = add_o(I::new(to[n + k], to[2 * n + k]), I::new(s[n + k], s[2 * n + k]));
                (to[n + k], to[2 * n + k]) = (v.lo, v.hi);
            }
        } else {
            add(to, s, 1.0);
        }
    };
    let bounds = |s: &[f64], k: usize, terms: f64| {
        let ends = (s[n + k], s[2 * n + k]);
        if tight_moments {
            ends
        } else {
            let slack = terms * f64::EPSILON * (ends.0.abs() + ends.1.abs());
            (ends.0 - slack, ends.1 + slack)
        }
    };
    let ctx_arc = Arc::new(ctx.clone());
    let place = |t: Tested, open: &mut Vec<f64>, settled: &mut Vec<f64>| -> Test<Held, ()> {
        if t.settled {
            add_final(settled, &t.share);
            return Test::Settled;
        }
        add(open, &t.share, 1.0);
        let bound = -width(&t.share);
        Test::Open { bound, smear: Smear { space: t.smear, ..Default::default() }, state: Held { tape: t.tape, share: t.share.into() } }
    };
    let finest = match until {
        Until::Res(r) => r,
        Until::Accuracy(_) | Until::Moments(_) => 0.0,
    };
    let Paused { mut s, mut open, mut settled, mut marks, mut moment_marks, mut mark } = resumed.unwrap_or_else(|| {
        let (mut settled, mut open) = (vec![0.0; 3 * n], vec![0.0; 3 * n]);
        let first = place(root, &mut open, &mut settled);
        let s = search::Search::start(
            vec![(Node { b, ctx: ctx_arc, state: Held { tape: shape.clone(), share: Arc::from(vec![]) } }, first)],
            Precision { finest, splits: 0, maps: true, closing: false },
        );
        Paused { s, open, settled, marks: Vec::new(), moment_marks: Vec::new(), mark: MARK }
    });
    let reached = |open: &[f64], settled: &[f64], a: f64| -> (f64, f64) {
        let at = |k: usize| (open[k] + settled[k], open[n + k] + settled[n + k], open[2 * n + k] + settled[2 * n + k]);
        let share = |k: usize, scale: f64| {
            let (est, l, h) = at(k);
            (est - l).max(h - est) / (a * scale)
        };
        let size = |k: usize| at(k).0.abs();
        let moment = match moments && !gs.is_empty() {
            false => firsts[1.min(firsts.len())..].iter().filter(|&&k| scale[k] > 0.0).map(|&k| share(k, scale[k])).fold(0.0, f64::max),
            true => (4..7)
                .map(|k| share(k, size(k)))
                .chain((1..4).map(|k| share(k, (size(0) * size(k + 3)).sqrt())))
                .chain([(7, 4, 5), (8, 5, 6), (9, 6, 4)].map(|(k, i, j)| share(k, (size(i) * size(j)).sqrt())))
                .fold(0.0, f64::max),
        };
        (share(0, size(0)), moment)
    };
    let mut why = None;
    let mut reached_it = false;
    loop {
        let (first, others) = match until {
            Until::Accuracy(a) | Until::Moments(a) => reached(&open, &settled, a),
            Until::Res(_) => (f64::INFINITY, 0.0),
        };
        let moment = if matches!(until, Until::Accuracy(_)) && moments { 0.0 } else { others };
        if first <= 1.0 && moment <= 1.0 {
            reached_it = true;
            break;
        }
        if let Until::Accuracy(a) | Until::Moments(a) = until
            && s.tested() >= mark
        {
            mark *= 2;
            let (est, l, h) = (open[0] + settled[0], open[n] + settled[n], open[2 * n] + settled[2 * n]);
            marks.push((s.tested(), (est - l).max(h - est), est));
            moment_marks.push((s.tested(), others * a, 1.0));
            if first > 1.0 && out_of_reach(&marks, a) {
                let mut total = settled.clone();
                s.left().for_each(|nd| add_final(&mut total, &nd.state.share));
                let (l, h): (Vec<f64>, Vec<f64>) = (0..n).map(|k| bounds(&total, k, s.tested() as f64 + 1.0)).unzip();
                drop(s);
                let m = cells::estimate(shape, gs, moments, ctx, lo, hi, a, (l, h));
                let k = (keeps && !crate::stop::reached()).then(|| Kept::Done(m.clone()));
                return (m, k);
            }
            if first <= 1.0 && out_of_reach(&moment_marks, a) {
                break;
            }
        }
        if s.tested() >= boxes {
            if first > 1.0 {
                why = Some(format!("after {boxes} boxes"));
            }
            break;
        }
        let most = (s.tested() / 16).clamp(search::BATCH, 1 << 16);
        let outcome = s.round_by(usize::MAX >> 4, most, |nodes| {
            let mut seen = HashSet::new();
            for nd in nodes {
                if seen.insert(Arc::as_ptr(&nd.state.share) as *const f64 as usize) {
                    add(&mut open, &nd.state.share, -1.0);
                }
            }
            let tested: Vec<Option<Tested>> = nodes.par_iter().map(|nd| q.test(&nd.state.tape, nd.b)).collect();
            tested.into_iter().map(|t| t.map_or(Test::Settled, |t| place(t, &mut open, &mut settled))).collect()
        });
        if let Some(o) = outcome {
            if let search::Outcome::Unknown(u) = o
                && u.stopped()
            {
                why = Some("the call's time limit passed".into());
            }
            break;
        }
    }
    let mut total = settled.clone();
    let mut terms = 1.0;
    let left: Vec<&Node<Held>> = s.left().collect();
    let per_axis = |b: [I; 3], step: f64| b.map(|x| (2.0 * (x.hi - x.lo) / step).ceil().max(2.0));
    let ks: Vec<[usize; 3]> = match until {
        Until::Accuracy(_) | Until::Moments(_) => vec![[4; 3]; left.len()],
        Until::Res(r) => {
            let budget = 64.0 * left.len().max(1) as f64;
            let total = |step: f64| left.iter().map(|nd| per_axis(nd.b, step)).filter(|k| *k != [2.0; 3]).map(|k| k[0] * k[1] * k[2]).sum::<f64>();
            let mut step = r;
            while !(total(step) <= budget) {
                step *= 1.25;
            }
            left.iter().map(|nd| per_axis(nd.b, step).map(|k| k as usize)).collect()
        }
    };
    let finer: Vec<Option<Vec<f64>>> = left.par_iter().zip(&ks).map(|(nd, &k)| (k != [2; 3]).then(|| q.finer(&nd.state.tape, nd.b, k)).flatten()).collect();
    let mut moved = vec![0.0; n];
    for (nd, f) in left.iter().zip(finer) {
        add_final(&mut total, &nd.state.share);
        terms += 1.0;
        if let Some(e) = f {
            for k in 0..n {
                let change = e[k].clamp(nd.state.share[n + k], nd.state.share[2 * n + k]) - nd.state.share[k];
                total[k] += change;
                moved[k] += 2.0 * change.abs();
            }
        }
    }
    let (lo, hi): (Vec<f64>, Vec<f64>) = (0..n).map(|k| bounds(&total, k, terms + s.tested() as f64)).unzip();
    let sums: Vec<f64> = (0..n).map(|k| total[k].clamp(lo[k], hi[k])).collect();
    let res = s.res().min(side);
    let boxes = s.tested() + 1;
    let error = (sums[0] - lo[0]).max(hi[0] - sums[0]);
    let why = match until {
        Until::Accuracy(a) | Until::Moments(a) if error > a * sums[0].abs() => {
            Some(format!("it may be {:.2}% from its estimate, {}", 100.0 * error / sums[0].abs(), why.as_deref().unwrap_or("its bounds no tighter")))
        }
        _ => why,
    };
    let m = done(sums, lo, hi, res, boxes, why, moved);
    let k = (keeps && !crate::stop::reached()).then(|| if reached_it { Kept::Paused(Paused { s, open, settled, marks, moment_marks, mark }) } else { Kept::Done(m.clone()) });
    (m, k)
}

const MARK: usize = 1 << 13;

const PROOF: usize = BOXES >> 2;

fn out_of_reach(marks: &[(usize, f64, f64)], a: f64) -> bool {
    let rate = |(t0, e0, _): (usize, f64, f64), (t1, e1, _): (usize, f64, f64)| (e0 / e1).ln() / (t1 as f64 / t0 as f64).ln();
    let needed = |m0, m1: (usize, f64, f64)| {
        let r = rate(m0, m1);
        if r > 0.0 { m1.0 as f64 * (m1.1 / (a * m1.2.abs())).powf(1.0 / r) } else { f64::INFINITY }
    };
    let [.., m0, m1, m2] = *marks else { return false };
    let over = |m0, m1| needed(m0, m1) > PROOF as f64;
    over(m0, m1) && over(m1, m2) && (!(rate(m1, m2) > rate(m0, m1)) || matches!(*marks, [.., m, _, _, _] if over(m, m0)))
}

#[cfg(test)]
mod tests {
    use super::*;
    use ink_core::graph::Var;

    fn xorshift(mut seed: u64) -> impl FnMut() -> f64 {
        move || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            (seed >> 11) as f64 / (1u64 << 53) as f64
        }
    }

    fn grid_count(t: &Tape, ctx: &Ctx, bx: [I; 3], w: V3) -> (f64, f64) {
        let n: usize = 40;
        let mut v = Vec::new();
        let pts: Vec<V3> = (0..n * n * n).map(|i| std::array::from_fn(|k| bx[k].lo + w[k] * (((i / n.pow(k as u32)) % n) as f64 + 0.5) / n as f64)).collect();
        eval_points(t, ctx, &pts, &mut v);
        let vol = w[0] * w[1] * w[2];
        (v.iter().filter(|&&x| x < 0.0).count() as f64 / pts.len() as f64 * vol, 3.0 / n as f64 * vol)
    }

    fn volume_test(t: &Arc<Tape>, ctx: &Ctx, bx: [I; 3]) -> Option<Tested> {
        Integrals { shape: t, gs: &[None], moments: false, tight_moments: false, about: [0.0; 3], ctx, n: 1 }.test(t, bx)
    }

    fn same_slopes(a: [I; 3], c: [I; 3]) -> bool {
        a.iter().zip(&c).all(|(u, v)| u.lo.to_bits() == v.lo.to_bits() && u.hi.to_bits() == v.hi.to_bits())
    }

    #[test]
    fn a_sign_join_is_found_through_a_positive_scale() {
        let mut b = crate::test_fields::B::new();
        let (x, y) = (b.v(Var::X), b.v(Var::Y));
        let join = b.bin(BinOp::Min, x, y);
        let neg = b.un(UnOp::Neg, join);
        for (k, found) in [(2.0, true), (0.5, true), (0.0, false), (-2.0, false)] {
            let k = b.c(k);
            for f in [b.bin(BinOp::Mul, k, join), b.bin(BinOp::Mul, join, k), b.bin(BinOp::Mul, k, neg)] {
                assert_eq!(has_sign_join(&b.tape(f)), found, "{:?}", b.tape(f).ssa);
            }
        }
        let by_x = b.bin(BinOp::Mul, x, join);
        assert!(!has_sign_join(&b.tape(by_x)));
        assert!(has_sign_join(&b.tape(join)));
    }

    #[test]
    fn a_shared_edge_reads_its_gradients_in_one_pass() {
        let mut b = crate::test_fields::B::new();
        let (x, y, z) = (b.v(Var::X), b.v(Var::Y), b.v(Var::Z));
        let xy = b.bin(BinOp::Max, x, y);
        let xz = b.bin(BinOp::Max, x, z);
        let field = b.bin(BinOp::Min, xy, xz);
        let tape = b.tape(field);
        let pts: Vec<_> = (0..73).map(|i| [i as f64 / 32.0 - 1.0, 0.25, -0.25]).collect();
        let ctx = Ctx::new(0.0, vec![]);
        let sides = [1.0; 3];
        let got = shares_with(&tape, &pts, sides, 3, |roots| {
            assert_eq!(roots.len(), 5);
            let g = ink_core::eval::eval_grads_at(&tape, &ctx, &pts, roots);
            for (&i, row) in roots.iter().zip(&g) {
                assert_eq!(*row, ink_core::eval::eval_grads(&tape.cone(i), &ctx, &pts));
            }
            g
        });
        let gradients = |f| ink_core::eval::eval_grads(&b.tape(f), &ctx, &pts);
        let [x, y, z, xy, xz] = [x, y, z, xy, xz].map(gradients);
        let leaf = |g| {
            let f = fraction(g, sides);
            let (c, v) = centroid(g, sides, f);
            (f, c, v)
        };
        for (i, got) in got.iter().enumerate() {
            let a = combined(leaf(&x[i]), leaf(&y[i]), &x[i], &y[i], true);
            let b = combined(leaf(&x[i]), leaf(&z[i]), &x[i], &z[i], true);
            assert_eq!(*got, combined(a, b, &xy[i], &xz[i], false));
        }
    }

    #[test]
    fn a_boxs_bounds_hold_its_material() {
        let mut b = crate::test_fields::B::new();
        let (x, y, z) = (b.v(Var::X), b.v(Var::Y), b.v(Var::Z));
        let sphere = b.ball(3.0);
        let (k, h) = (b.c(0.3), b.c(0.7));
        let (kx, hy) = (b.bin(BinOp::Mul, k, x), b.bin(BinOp::Mul, h, y));
        let plane = b.bin(BinOp::Add, kx, hy);
        let plane = b.bin(BinOp::Sub, plane, z);
        let f = b.c(5.0);
        let (fx, fy) = (b.bin(BinOp::Mul, f, x), b.bin(BinOp::Mul, f, y));
        let (sx, sy) = (b.un(UnOp::Sin, fx), b.un(UnOp::Sin, fy));
        let crate_ = b.bin(BinOp::Mul, sx, sy);
        let ctx = Ctx::new(0.0, vec![]);
        let mut rnd = xorshift(12345);
        for f in [sphere, plane, crate_] {
            let t = Arc::new(b.tape(f));
            for _ in 0..300 {
                let c: V3 = std::array::from_fn(|_| 6.0 * rnd() - 3.0);
                let w: V3 = std::array::from_fn(|_| 0.05 + 1.5 * rnd());
                let bx: [I; 3] = std::array::from_fn(|k| I::new(c[k] - w[k] / 2.0, c[k] + w[k] / 2.0));
                let Some(got) = volume_test(&t, &ctx, bx) else { continue };
                let (counted, slack) = grid_count(&t, &ctx, bx, w);
                let (est, lo, hi) = (got.share[0], got.share[1], got.share[2]);
                assert!(lo - slack <= counted && counted <= hi + slack, "{bx:?}: {lo} {hi}, counted {counted}");
                assert!(lo <= est && est <= hi && (est - counted).abs() <= (hi - lo).max(slack), "{bx:?}: {est} in {lo} {hi}, counted {counted}");
            }
        }
    }

    #[test]
    fn a_boxs_bounds_from_its_terms_hold_its_material() {
        let mut b = crate::test_fields::B::new();
        let (x, y, z) = (b.v(Var::X), b.v(Var::Y), b.v(Var::Z));
        let mut rnd = xorshift(987654321);
        let ctx = Ctx::new(0.0, vec![]);
        fn leaf(b: &mut crate::test_fields::B, [x, y, z]: [ink_core::graph::NodeId; 3], kind: usize, r: &mut dyn FnMut() -> f64) -> ink_core::graph::NodeId {
            let mut c = |b: &mut crate::test_fields::B, lo: f64, hi: f64| b.c(lo + (hi - lo) * r());
            match kind {
                0 => {
                    let (a, e, f, d) = (c(b, -1.0, 1.0), c(b, -1.0, 1.0), c(b, -1.0, 1.0), c(b, -1.0, 1.0));
                    let (ax, ey, fz) = (b.bin(BinOp::Mul, a, x), b.bin(BinOp::Mul, e, y), b.bin(BinOp::Mul, f, z));
                    let s = b.bin(BinOp::Add, ax, ey);
                    let s = b.bin(BinOp::Add, s, fz);
                    b.bin(BinOp::Sub, s, d)
                }
                1 | 2 => {
                    let (cx, cy, cz, rad) = (c(b, -2.0, 2.0), c(b, -2.0, 2.0), c(b, -2.0, 2.0), c(b, 0.5, 2.5));
                    let (dx, dy, dz) = (b.bin(BinOp::Sub, x, cx), b.bin(BinOp::Sub, y, cy), b.bin(BinOp::Sub, z, cz));
                    let (dx, dy, dz) = (b.un(UnOp::Square, dx), b.un(UnOp::Square, dy), b.un(UnOp::Square, dz));
                    let s = b.bin(BinOp::Add, dx, dy);
                    let s = if kind == 1 { b.bin(BinOp::Add, s, dz) } else { s };
                    let s = b.un(UnOp::Sqrt, s);
                    b.bin(BinOp::Sub, s, rad)
                }
                3 => {
                    let (f, k) = (b.c(3.0), c(b, -0.5, 0.5));
                    let (fx, fy) = (b.bin(BinOp::Mul, f, x), b.bin(BinOp::Mul, f, y));
                    let (sx, sy) = (b.un(UnOp::Sin, fx), b.un(UnOp::Sin, fy));
                    let s = b.bin(BinOp::Mul, sx, sy);
                    b.bin(BinOp::Sub, s, k)
                }
                4 => b.thread_iso([x, y, z], 6.0, 1.0),
                _ => b.thread_iso([x, y, z], 4.0, 0.3),
            }
        }
        fn tree(b: &mut crate::test_fields::B, at: [ink_core::graph::NodeId; 3], depth: u32, r: &mut dyn FnMut() -> f64) -> ink_core::graph::NodeId {
            let pick = (r() * 12.0) as usize;
            if depth == 0 || pick >= 10 {
                let kind = (r() * 6.0) as usize;
                return leaf(b, at, kind, r);
            }
            let u = tree(b, at, depth - 1, r);
            match pick {
                0 | 1 => {
                    let v = tree(b, at, depth - 1, r);
                    b.bin(if pick == 0 { BinOp::Max } else { BinOp::Min }, u, v)
                }
                2 => {
                    let v = tree(b, at, depth - 1, r);
                    b.bin(BinOp::Emax, u, v)
                }
                3 => b.un(UnOp::Neg, u),
                8 => {
                    let n = b.c(1.2 * r() - 0.6);
                    match (r() * 3.0) as usize {
                        0 => b.bin(BinOp::Add, n, u),
                        1 => b.bin(BinOp::Sub, u, n),
                        _ => b.bin(BinOp::Sub, n, u),
                    }
                }
                9 => {
                    let n = b.c(if r() < 0.5 { -(0.3 + 2.0 * r()) } else { 0.3 + 2.0 * r() });
                    match (r() * 3.0) as usize {
                        0 => b.bin(BinOp::Mul, n, u),
                        1 => b.bin(BinOp::Mul, u, n),
                        _ => b.bin(BinOp::Div, u, n),
                    }
                }
                7 => {
                    let (v, cond) = (tree(b, at, depth - 1, r), tree(b, at, depth - 1, r));
                    b.0.select(cond, u, v)
                }
                _ => {
                    let a = b.c(if pick == 6 { -(0.2 + r()) } else { 0.2 + r() });
                    let m = b.un(UnOp::Abs, u);
                    let m = b.bin(BinOp::Mul, a, m);
                    let q = if pick == 5 { tree(b, at, depth - 1, r) } else { b.c(-0.3 * r()) };
                    let q2 = b.c(0.5);
                    let q = b.bin(BinOp::Mul, q2, q);
                    if r() < 0.5 { b.bin(BinOp::Add, m, q) } else { b.bin(BinOp::Sub, q, m) }
                }
            }
        }
        let (mut tested, mut tighter) = (0, 0);
        for _ in 0..60 {
            let f = tree(&mut b, [x, y, z], 3, &mut rnd);
            let t = Arc::new(b.tape(f));
            for _ in 0..40 {
                let c: V3 = std::array::from_fn(|_| 5.0 * rnd() - 2.5);
                let w: V3 = std::array::from_fn(|_| 0.05 + 1.2 * rnd());
                let bx: [I; 3] = std::array::from_fn(|k| I::new(c[k] - w[k] / 2.0, c[k] + w[k] / 2.0));
                let Some(got) = volume_test(&t, &ctx, bx) else { continue };
                let (counted, slack) = grid_count(&t, &ctx, bx, w);
                let (lo, hi) = (got.share[1], got.share[2]);
                assert!(lo - slack <= counted && counted <= hi + slack, "{bx:?}: {lo} {hi}, counted {counted}");
                tested += 1;
                let whole = box_volume(bx);
                let mut ch = vec![BOTH; t.len()];
                eval_interval(&t, &ctx, bx, Some(&mut ch));
                let sub = t.narrowed_much(&ch);
                let (l, h) = slope_volume(eval_interval(&sub, &ctx, bx.map(|x| I::point(x.mid())), None), eval_interval_grad(&sub, &ctx, bx).d, bx);
                tighter += (hi - lo < 0.9 * (h.min(whole.hi) - l.max(0.0))) as usize;
            }
        }
        assert!(tested > 500 && tighter > tested / 20, "{tested} boxes, {tighter} tighter");
        let wall = b.slab(x, 0.31, 0.1);
        let got = volume_test(&Arc::new(b.tape(wall)), &ctx, [I::new(0.0, 1.0); 3]).unwrap();
        assert!((got.share[1] - 0.2).abs() < 1e-6 && (got.share[2] - 0.2).abs() < 1e-6, "{:?}", got.share);
        let (cond, ball) = (b.c(2.0), leaf(&mut b, [x, y, z], 1, &mut || 0.5));
        let cond = b.bin(BinOp::Sub, y, cond);
        let picked = b.0.select(cond, wall, ball);
        let got = volume_test(&Arc::new(b.tape(picked)), &ctx, [I::new(0.0, 1.0); 3]).unwrap();
        assert!((got.share[1] - 0.2).abs() < 1e-6 && (got.share[2] - 0.2).abs() < 1e-6, "{:?}", got.share);
        let (lo, hi) = (b.c(0.3), b.c(0.7));
        let (right, left) = (b.bin(BinOp::Sub, x, hi), b.bin(BinOp::Sub, lo, x));
        let faces = b.bin(BinOp::Max, right, left);
        let off = b.c(0.05);
        let moved = b.bin(BinOp::Add, off, faces);
        let two = b.c(2.0);
        let wall = b.bin(BinOp::Mul, two, moved);
        let minus = b.c(-0.25);
        let flipped = b.bin(BinOp::Mul, minus, wall);
        let outside = b.un(UnOp::Neg, flipped);
        let quarter = b.c(-4.0);
        let over = b.bin(BinOp::Div, flipped, quarter);
        let inner = b.c(0.1);
        let shell = b.bin(BinOp::Sub, faces, inner);
        let negated = b.un(UnOp::Neg, faces);
        let thin = b.bin(BinOp::Sub, inner, negated);
        let half = b.c(0.5);
        let halved = b.bin(BinOp::Div, faces, half);
        let halved = b.bin(BinOp::Add, halved, inner);
        for (f, (lo, hi)) in [(wall, (0.3, 0.65)), (outside, (0.3, 0.65)), (over, (0.3, 0.65)), (shell, (0.6, 0.8)), (thin, (0.2, 0.6)), (halved, (0.3, 0.65))] {
            let got = volume_test(&Arc::new(b.tape(f)), &ctx, [I::new(0.0, 1.0); 3]).unwrap();
            assert!((got.share[1] - lo).abs() < 1e-6 && (got.share[2] - hi).abs() < 1e-6, "{lo} {hi}: {:?}", got.share);
        }
        let half = b.c(0.5);
        let (u, v) = (b.bin(BinOp::Sub, x, half), b.bin(BinOp::Sub, y, half));
        let corner = b.bin(BinOp::Emax, u, v);
        let r = b.c(0.2);
        let round = b.bin(BinOp::Sub, corner, r);
        let got = volume_test(&Arc::new(b.tape(round)), &ctx, [I::new(0.5, 0.7), I::new(0.5, 0.7), I::new(0.0, 1.0)]).unwrap();
        let disc = std::f64::consts::PI * 0.04 / 4.0;
        assert!(got.share[1] <= disc && disc <= got.share[2], "{disc}: {:?}", got.share);
    }

    #[test]
    fn measurements_hold_known_volumes_and_moments() {
        use std::f64::consts::PI;
        let ctx = Ctx::new(0.0, vec![]);
        let mut b = crate::test_fields::B::new();
        let (x, y, z) = (b.v(Var::X), b.v(Var::Y), b.v(Var::Z));
        let sq = [x, y, z].map(|a| b.un(UnOp::Square, a));
        let rr = b.bin(BinOp::Add, sq[0], sq[1]);
        let rho = b.un(UnOp::Sqrt, rr);
        let r3 = b.bin(BinOp::Add, rr, sq[2]);
        let len = b.un(UnOp::Sqrt, r3);
        let one = b.c(1.0);
        let ball = b.bin(BinOp::Sub, len, one);
        let (half, az) = (b.c(0.5), b.un(UnOp::Abs, z));
        let (side, ends) = (b.bin(BinOp::Sub, rho, half), b.bin(BinOp::Sub, az, one));
        let cyl = b.bin(BinOp::Max, side, ends);
        let below = b.0.select(z, ball, cyl);
        let nz = b.un(UnOp::Neg, z);
        let above = b.0.select(nz, cyl, ball);
        let (hb, hc) = (2.0 * PI / 15.0, PI / 64.0);
        let jump = [2.0 * PI / 3.0 + PI / 4.0, 0.0, 0.0, -PI / 4.0 + PI / 8.0, hb + hc, hb + hc, hb + PI / 12.0, 0.0, 0.0, 0.0];
        let (lo, hi) = (b.c(0.3), b.c(0.7));
        let (right, left) = (b.bin(BinOp::Sub, x, hi), b.bin(BinOp::Sub, lo, x));
        let faces = b.bin(BinOp::Max, right, left);
        let off = b.c(0.05);
        let moved = b.bin(BinOp::Add, off, faces);
        let k = b.c(-0.5);
        let scaled = b.bin(BinOp::Mul, moved, k);
        let wall = b.un(UnOp::Neg, scaled);
        let wall_want = [0.3, 0.0, 0.0, 0.0, 2.0 * 0.15f64.powi(3) / 3.0, 0.3 / 12.0, 0.3 / 12.0, 0.0, 0.0, 0.0];
        let fl = b.un(UnOp::Floor, x);
        let fr = b.bin(BinOp::Sub, x, fl);
        let u = b.bin(BinOp::Sub, fr, half);
        let au = b.un(UnOp::Abs, u);
        let inner = b.bin(BinOp::Sub, half, au);
        let outer = b.un(UnOp::Abs, inner);
        let fifth = b.c(0.2);
        let teeth = b.bin(BinOp::Sub, outer, fifth);
        let xx: f64 = [(0.0, 0.2), (0.8, 1.2), (1.8, 2.2), (2.8, 3.0)].iter().map(|&(a, c): &(f64, f64)| ((c - 1.5).powi(3) - (a - 1.5).powi(3)) / 3.0).sum();
        let teeth_want = [1.2, 0.0, 0.0, 0.0, xx, 0.1, 0.1, 0.0, 0.0, 0.0];
        let cases = [(below, [-1.1; 3], [1.1; 3], jump), (above, [-1.1; 3], [1.1; 3], jump), (wall, [0.0; 3], [1.0; 3], wall_want), (teeth, [0.0; 3], [3.0, 1.0, 1.0], teeth_want)];
        for (f, lo, hi, want) in cases {
            let t = Arc::new(b.tape(f));
            let m = integrate(&t, &[None], true, &ctx, lo, hi, Until::Moments(ACCURACY));
            for k in 0..10 {
                let slack = 1e-9 * want[0];
                assert!(m.lo[k] - slack <= want[k] && want[k] <= m.hi[k] + slack, "{k}: {} not in [{}, {}]", want[k], m.lo[k], m.hi[k]);
            }
            assert!(m.error(0) <= ACCURACY * want[0], "{m:?}");
        }
        let (d, p) = (4.0, 0.7);
        let thread = b.thread_iso([x, y, z], d, p);
        let t = Arc::new(b.tape(thread));
        let m = integrate(&t, &[None], false, &ctx, [-2.2, -2.2, -0.7], [2.2, 2.2, 0.7], Until::Accuracy(ACCURACY));
        let (major, minor) = (0.5 * d, 0.5 * d - 0.5412659 * p);
        let steps = 200_000;
        let dr = (major - minor) / steps as f64;
        let teeth: f64 = (0..steps)
            .map(|i| {
                let r = minor + (i as f64 + 0.5) * dr;
                let w = 0.375 * p - 0.5 * (r - minor) / 0.8660254;
                2.0 * PI * r * (2.0 * w / p).clamp(0.0, 1.0) * dr
            })
            .sum();
        let v = 1.4 * (PI * minor * minor + teeth);
        assert!(m.lo[0] - 1e-6 * v <= v && v <= m.hi[0] + 1e-6 * v, "{v} not in [{}, {}]", m.lo[0], m.hi[0]);
    }

    #[test]
    fn a_proof_is_given_up_only_where_its_rates_stop_rising() {
        let rim = [(8221, 0.092156, 1.0), (16613, 0.071998, 1.0), (33235, 0.052626, 1.0), (67069, 0.03205, 1.0)];
        assert!(!out_of_reach(&rim[..3], ACCURACY) && !out_of_reach(&rim, ACCURACY));
        let at = |rates: &[f64]| {
            let mut m = vec![(1usize << 13, 0.2, 1.0)];
            for r in rates {
                let &(t, e, _) = m.last().unwrap();
                m.push((2 * t, e * 2f64.powf(-r), 1.0));
            }
            m
        };
        assert!(out_of_reach(&at(&[0.5, 0.48]), ACCURACY));
        assert!(!out_of_reach(&at(&[0.5, 0.55]), ACCURACY) && out_of_reach(&at(&[0.5, 0.48, 0.55]), ACCURACY));
        let past = [(8192, 0.2, 1.0), (16384, 0.2 * 2f64.powf(-0.5), 1.0), (65536, 0.2 * 2f64.powf(-1.45), 1.0)];
        assert!(out_of_reach(&past, ACCURACY));
    }

    #[test]
    fn boxes_left_wider_than_the_res_are_estimated_at_it() {
        let mut b = crate::test_fields::B::new();
        let ball = b.ball(1.0);
        let t = Arc::new(b.tape(ball));
        let ctx = Ctx::new(0.0, vec![]);
        let exact = 4.0 / 3.0 * std::f64::consts::PI;
        let m = integrate_within(&t, &[None], false, &ctx, [-1.5; 3], [1.5; 3], Until::Res(0.01), 4096, None, false).0;
        assert!(!m.settled && m.lo[0] <= exact && exact <= m.hi[0], "{m:?}");
        let off = (m.sums[0] - exact) / exact;
        assert!(off.abs() < 3e-4, "{off}: {m:?}");
    }

    #[test]
    fn a_tiny_res_on_a_capped_search_is_sampled_within_budget() {
        let mut b = crate::test_fields::B::new();
        let ball = b.ball(1000.0);
        let t = Arc::new(b.tape(ball));
        let m = integrate_within(&t, &[None], false, &Ctx::new(0.0, vec![]), [-1500.0; 3], [1500.0; 3], Until::Res(1e-5), 4096, None, false).0;
        let exact = 4.0 / 3.0 * std::f64::consts::PI * 1e9;
        assert!(!m.settled && m.lo[0] <= exact && exact <= m.hi[0], "{m:?}");
    }

    #[test]
    fn walls_and_infill_are_proven() {
        let mut b = crate::test_fields::B::new();
        let ball = b.ball(20.0);
        let wall = b.c(1.6);
        let inner = b.bin(BinOp::Add, ball, wall);
        let (sparse, solid) = (b.c(0.2), b.c(1.0));
        let rho = b.0.select(inner, sparse, solid);
        let (shape, rho) = (Arc::new(b.tape(ball)), b.tape(rho));
        let ctx = Ctx::new(0.0, vec![]);
        let m = integrate(&shape, &[Some(&rho), None], false, &ctx, [-20.0; 3], [20.0; 3], Until::Accuracy(ACCURACY));
        let ball = |r: f64| 4.0 / 3.0 * std::f64::consts::PI * r.powi(3);
        let exact = ball(20.0) - 0.8 * ball(18.4);
        assert!(m.settled && m.sampled.is_none() && m.lo[0] <= exact && exact <= m.hi[0] && m.error(0) <= ACCURACY * m.sums[0], "{m:?}");
        assert!(m.boxes < 60_000, "{} boxes", m.boxes);
    }

    #[test]
    fn moments_are_measured_about_the_body() {
        for c in [[10.0, 20.0, 30.0], [1e8; 3]] {
            let mut b = crate::test_fields::B::new();
            let cube = b.cuboid(c, [1.0; 3]);
            let shape = Arc::new(b.tape(cube));
            let (lo, hi) = (c.map(|v| v - 1.5), c.map(|v| v + 1.5));
            let m = integrate(&shape, &[None], true, &Ctx::new(0.0, vec![]), lo, hi, Until::Accuracy(ACCURACY));
            let want = [8.0, 0.0, 0.0, 0.0, 8.0 / 3.0, 8.0 / 3.0, 8.0 / 3.0, 0.0, 0.0, 0.0];
            assert_eq!(m.about, c);
            for k in 0..10 {
                assert!((m.sums[k] - want[k]).abs() <= 1e-7 && m.lo[k] <= want[k] + 1e-7 && want[k] - 1e-7 <= m.hi[k], "{k}: {m:?}");
            }
        }
    }

    #[test]
    fn a_cylinders_and_a_balls_moments_are_proven_to_the_accuracy() {
        use std::f64::consts::PI;
        let (r, h) = (7.3, 41.9);
        let (cyl, clo, chi) = cylinder();
        let m = PI * r * r * h;
        let cylinder = (cyl, clo, chi, [m, 0.0, 0.0, 0.0, m * r * r / 4.0, m * r * r / 4.0, m * h * h / 12.0, 0.0, 0.0, 0.0]);
        let mut b = crate::test_fields::B::new();
        let ball = b.ball(10.0);
        let ball = Arc::new(b.tape(ball));
        let v = 4.0 / 3.0 * PI * 1000.0;
        let ball = (ball, [-11.0; 3], [11.0; 3], [v, 0.0, 0.0, 0.0, v * 20.0, v * 20.0, v * 20.0, 0.0, 0.0, 0.0]);
        for (shape, lo, hi, want) in [cylinder, ball] {
            let mass = integrate(&shape, &[None], true, &Ctx::new(0.0, vec![]), lo, hi, Until::Accuracy(ACCURACY));
            let m = integrate(&shape, &[None], true, &Ctx::new(0.0, vec![]), lo, hi, Until::Moments(ACCURACY));
            assert!(mass.error(0) <= ACCURACY * want[0] && mass.boxes < m.boxes, "{} boxes for the mass, {} for its moments", mass.boxes, m.boxes);
            let scale = |k: usize| match k {
                0 | 4..=6 => want[k],
                1..=3 => (want[0] * want[k + 3]).sqrt(),
                _ => [(4, 5), (5, 6), (6, 4)].map(|(i, j)| (want[i] * want[j]).sqrt())[k - 7],
            };
            assert!(m.settled, "{m:?}");
            for k in 0..10 {
                assert!(m.lo[k] <= want[k] && want[k] <= m.hi[k], "{k}: {} not in [{}, {}]", want[k], m.lo[k], m.hi[k]);
                assert!(m.error(k) <= 1.01 * ACCURACY * scale(k), "{k}: {} against {}", m.error(k), ACCURACY * scale(k));
            }
        }
    }

    fn cylinder() -> (Arc<Tape>, V3, V3) {
        let mut b = crate::test_fields::B::new();
        let cyl = b.cylinder_z(7.3, 41.9, 5.1);
        (Arc::new(b.tape(cyl)), [-8.0, -8.0, 5.1 - 21.5], [8.0, 8.0, 5.1 + 21.5])
    }

    #[test]
    fn a_finished_search_outlasts_paused_ones() {
        let (shape, lo, hi) = cylinder();
        let (ctx, gs) = (Ctx::new(0.0, vec![]), [None, None]);
        let paused = || match integrate_within(&shape, &gs, true, &ctx, lo, hi, Until::Accuracy(ACCURACY), BOXES, None, true).1 {
            Some(k @ Kept::Paused(_)) => k,
            _ => panic!("its search was not paused"),
        };
        let done = integrate(&shape, &gs, true, &ctx, lo, hi, Until::Moments(ACCURACY));
        let key = 0x6b65_7074_u128 << 96;
        keep(key, Kept::Done(done.clone()));
        keep(key + 1, paused());
        keep(key + 2, paused());
        let first = kept(key);
        let _ = (kept(key + 1), kept(key + 2));
        assert!(matches!(&first, Some(Kept::Done(m)) if format!("{m:?}") == format!("{done:?}")), "the first body's answer was not kept");
    }

    #[test]
    fn moments_go_on_from_the_volumes_search() {
        let (shape, lo, hi) = cylinder();
        let (ctx, gs) = (Ctx::new(0.0, vec![]), [None, None]);
        for a in [ACCURACY, 2e-3, 5e-4, 1e-4] {
            let own = |until| integrate(&shape, &gs, true, &ctx, lo, hi, until);
            let (volume, kept) = integrate_within(&shape, &gs, true, &ctx, lo, hi, Until::Accuracy(a), BOXES, None, true);
            assert_eq!(format!("{volume:?}"), format!("{:?}", own(Until::Accuracy(a))));
            let resumed = match kept {
                Some(Kept::Paused(p)) => Some(p),
                Some(Kept::Done(m)) => {
                    assert_eq!(format!("{m:?}"), format!("{:?}", own(Until::Moments(a))));
                    continue;
                }
                None => panic!("its search was not kept"),
            };
            let (moments, again) = integrate_within(&shape, &gs, true, &ctx, lo, hi, Until::Moments(a), BOXES, resumed, true);
            assert!(again.is_none() && moments.boxes > volume.boxes, "{} boxes, then {}", volume.boxes, moments.boxes);
            assert_eq!(format!("{moments:?}"), format!("{:?}", own(Until::Moments(a))));
        }
    }

    #[test]
    fn kept_search_does_not_collide_across_param_slots() {
        let cyl_param = |p_r: u32, p_h: Option<u32>| -> Arc<Tape> {
            let mut b = crate::test_fields::B::new();
            let (x, y, z) = (b.v(Var::X), b.v(Var::Y), b.v(Var::Z));
            let (xx, yy) = (b.un(UnOp::Square, x), b.un(UnOp::Square, y));
            let rr = b.bin(BinOp::Add, xx, yy);
            let r = b.un(UnOp::Sqrt, rr);
            let rp = b.v(Var::Param(p_r));
            let side = b.bin(BinOp::Sub, r, rp);
            let ends = match p_h {
                Some(k) => {
                    let hp = b.v(Var::Param(k));
                    let az = b.un(UnOp::Abs, z);
                    b.bin(BinOp::Sub, az, hp)
                }
                None => b.slab(z, 5.1, 41.9 / 2.0),
            };
            let cyl = b.bin(BinOp::Max, side, ends);
            Arc::new(b.tape(cyl))
        };
        let (lo, hi) = ([-8.0, -8.0, 5.1 - 21.5], [8.0, 8.0, 5.1 + 21.5]);
        let gs = [None, None];
        let a = 2e-3;
        let (ta, tb) = (cyl_param(0, None), cyl_param(1, None));
        let (ctx_a, ctx_b) = (Ctx::new(0.0, vec![7.3]), Ctx::new(0.0, vec![0.0, 7.3]));
        let _ = measured(&ta, &gs, true, &ctx_a, lo, hi, Until::Accuracy(a));
        let _ = measured(&tb, &gs, true, &ctx_b, lo, hi, Until::Accuracy(a));
        let ma = measured(&ta, &gs, true, &ctx_a, lo, hi, Until::Moments(a));
        assert_eq!(format!("{ma:?}"), format!("{:?}", integrate(&ta, &gs, true, &ctx_a, lo, hi, Until::Moments(a))));
        let _ = measured(&tb, &gs, true, &ctx_b, lo, hi, Until::Accuracy(a));
        let _ = measured(&ta, &gs, true, &ctx_a, lo, hi, Until::Accuracy(a));
        let mb = measured(&tb, &gs, true, &ctx_b, lo, hi, Until::Moments(a));
        assert_eq!(format!("{mb:?}"), format!("{:?}", integrate(&tb, &gs, true, &ctx_b, lo, hi, Until::Moments(a))));
        let (lo2, hi2) = ([-8.0, -8.0, -21.5], [8.0, 8.0, 21.5]);
        let (tc, td) = (cyl_param(0, Some(1)), cyl_param(1, Some(0)));
        let (ctx_c, ctx_d) = (Ctx::new(0.0, vec![7.3, 20.95]), Ctx::new(0.0, vec![20.95, 7.3]));
        let _ = measured(&tc, &gs, true, &ctx_c, lo2, hi2, Until::Accuracy(a));
        let _ = measured(&td, &gs, true, &ctx_d, lo2, hi2, Until::Accuracy(a));
        let mc = measured(&tc, &gs, true, &ctx_c, lo2, hi2, Until::Moments(a));
        assert_eq!(format!("{mc:?}"), format!("{:?}", integrate(&tc, &gs, true, &ctx_c, lo2, hi2, Until::Moments(a))));
    }

    #[test]
    fn a_uniform_density_is_a_factor() {
        use std::f64::consts::PI;
        let (shape, lo, hi) = cylinder();
        let mut b = crate::test_fields::B::new();
        let p = b.v(Var::Param(0));
        let rho = b.tape(p);
        let x = b.v(Var::X);
        let graded = b.bin(BinOp::Add, p, x);
        let graded = b.tape(graded);
        let ctx = Ctx::new(0.0, vec![2.7]);
        let until = Until::Moments(ACCURACY);
        let m = uniform(&shape, &[Some(&rho), None], true, &ctx, lo, hi, until).expect("a param is the same everywhere");
        let own = measured(&shape, &[None, None], true, &ctx, lo, hi, until);
        let (r, h) = (7.3, 41.9);
        let v = PI * r * r * h;
        let mass = 2.7 * v;
        let want = [mass, 0.0, 0.0, 0.0, mass * r * r / 4.0, mass * r * r / 4.0, mass * h * h / 12.0, 0.0, 0.0, 0.0, v];
        for k in 0..11 {
            let w = if k < 10 { mul_o(I::point(2.7), I::new(own.lo[k], own.hi[k])) } else { I::new(own.lo[k], own.hi[k]) };
            assert!(m.lo[k] == w.lo && m.hi[k] == w.hi && m.lo[k] <= want[k] && want[k] <= m.hi[k], "{k}: {} not in [{}, {}]", want[k], m.lo[k], m.hi[k]);
            assert!(m.lo[k] <= m.sums[k] && m.sums[k] <= m.hi[k], "{k}: {m:?}");
        }
        assert!(m.error(0) <= ACCURACY * mass, "{m:?}");
        assert!(uniform(&shape, &[Some(&graded), None], true, &ctx, lo, hi, until).is_none());
    }

    #[test]
    fn a_tiny_field_is_bounded_as_any() {
        let mut b = crate::test_fields::B::new();
        let (x, y, z) = (b.v(Var::X), b.v(Var::Y), b.v(Var::Z));
        let sum = b.bin(BinOp::Add, x, y);
        let sum = b.bin(BinOp::Add, sum, z);
        let shift = b.c(4e-9);
        let plane = b.bin(BinOp::Sub, sum, shift);
        let scale = b.c(1e-100);
        let f = b.bin(BinOp::Mul, scale, plane);
        let shape = Arc::new(b.tape(f));
        let m = integrate(&shape, &[None], false, &Ctx::new(0.0, vec![]), [-2e-8; 3], [2e-8; 3], Until::Accuracy(ACCURACY));
        let (side, d) = (4e-8f64, 4e-9f64);
        let (u, c) = (d + 1.5 * side, side);
        let simplex = |t: f64| if t > 0.0 { t.powi(3) / 6.0 } else { 0.0 };
        let below = simplex(u) - 3.0 * simplex(u - c) + 3.0 * simplex(u - 2.0 * c) - simplex(u - 3.0 * c);
        assert!((below / 3.67786667e-23 - 1.0).abs() < 1e-6, "{below}");
        assert!(m.lo[0] <= below && below <= m.hi[0], "{m:?}");
    }

    #[test]
    fn a_box_weighs_what_it_is() {
        let mut b = crate::test_fields::B::new();
        let (x, y, z) = (b.v(Var::X), b.v(Var::Y), b.v(Var::Z));
        let (sx, sy, sz) = (b.slab(x, 0.3, 50.0), b.slab(y, 0.1, 50.0), b.slab(z, 0.7, 50.0));
        let xy = b.bin(BinOp::Emax, sx, sy);
        let cube = b.bin(BinOp::Emax, xy, sz);
        let shape = Arc::new(b.tape(cube));
        let m = integrate(&shape, &[None], false, &Ctx::new(0.0, vec![]), [-51.0; 3], [52.0; 3], Until::Accuracy(ACCURACY));
        assert!((m.sums[0] / 1e6 - 1.0).abs() < 1e-6, "{m:?}");
    }

    #[test]
    fn a_box_cut_by_a_plane_is_bounded_both_ways() {
        let h = [I::point(1.0), I::point(2.0), I::point(0.5)];
        for (r, a) in [(-0.3, [1.0, 0.5, -2.0]), (0.2, [-1.0, -0.25, 0.0]), (-1.0, [0.0, 0.0, 1.0]), (-0.7, [0.3, 0.2, 1e-6])] {
            let (up, down) = (cut(r, a, h, true), cut(r, a, h, false));
            let k = 200;
            let mut count = 0usize;
            for i in 0..k {
                for j in 0..k {
                    for l in 0..k {
                        let u = [(i as f64 + 0.5) / k as f64, 2.0 * (j as f64 + 0.5) / k as f64, 0.5 * (l as f64 + 0.5) / k as f64];
                        count += (r + a[0] * u[0] + a[1] * u[1] + a[2] * u[2] < 0.0) as usize;
                    }
                }
            }
            let grid = count as f64 / (k * k * k) as f64;
            assert!(down <= up && up - down <= 3e-3 && (down - 1e-2..=up + 1e-2).contains(&grid), "{r} {a:?}: {down} {up} counted {grid}");
        }
    }

    #[test]
    fn slopes_read_from_every_value_are_the_fields_own() {
        let mut b = crate::test_fields::B::new();
        let (x, y, z, t) = (b.v(Var::X), b.v(Var::Y), b.v(Var::Z), b.v(Var::T));
        let k = b.c(0.7);
        let kx = b.bin(BinOp::Mul, x, k);
        let fl = b.un(UnOp::Floor, kx);
        let teeth = b.bin(BinOp::Sub, kx, fl);
        let half = b.c(0.5);
        let teeth = b.bin(BinOp::Sub, teeth, half);
        let teeth = b.un(UnOp::Abs, teeth);
        let slab = b.slab(y, 0.25, 1.5);
        let body = b.bin(BinOp::Max, slab, teeth);
        let (xx, zz) = (b.bin(BinOp::Mul, x, x), b.bin(BinOp::Mul, z, z));
        let r2 = b.bin(BinOp::Add, xx, zz);
        let r = b.un(UnOp::Sqrt, r2);
        let r0 = b.c(2.0);
        let bore = b.bin(BinOp::Sub, r0, r);
        let angle = b.bin(BinOp::Atan2, y, x);
        let s = b.un(UnOp::Sin, angle);
        let tt = b.bin(BinOp::Sub, t, half);
        let picked = b.0.select(tt, s, bore);
        let joined = b.bin(BinOp::Max, body, picked);
        let block = b.cuboid([3.0, -1.0, 0.5], [1.0, 2.0, 0.75]);
        let shape = b.bin(BinOp::Min, joined, block);
        let p = b.c(3.0);
        let q = b.bin(BinOp::Div, x, p);
        let fq = b.un(UnOp::Floor, q);
        let m = b.bin(BinOp::Mul, p, fq);
        let rem = b.bin(BinOp::Sub, x, m);
        let one = b.c(1.0);
        let rem = b.bin(BinOp::Sub, rem, one);
        let notched = b.bin(BinOp::Max, shape, rem);
        let (plain, remainder) = (b.tape(shape), b.tape(notched));
        assert!(joins(&plain) && plain.remainders.is_empty() && !plain.jumps.is_empty());
        assert!(!remainder.remainders.is_empty());
        let mut forked = 0;
        for tape in [&plain, &remainder] {
            for at in [0.0, 1.0] {
                let ctx = Ctx::new(at, vec![]);
                for i in 0..400usize {
                    let w = 0.001 * 1.7f64.powi((i % 17) as i32);
                    let c: V3 = std::array::from_fn(|k| ((i * (7 + 3 * k)) % 23) as f64 * 0.37 - 4.0);
                    let bx: [I; 3] = std::array::from_fn(|k| I::new(c[k] - w * (1.0 + k as f64 * 0.3), c[k] + w));
                    let every = every_value(tape, &ctx, bx);
                    let want = eval_interval_grad(tape, &ctx, bx).d;
                    let got = over_slopes(tape, &ctx, bx, Some(&every));
                    assert!(same_slopes(got, want), "box {bx:?} at t = {at}: {got:?}, not {want:?}");
                    forked += ((bx[0].lo * 0.7).floor() != (bx[0].hi * 0.7).floor()) as usize;
                }
            }
        }
        assert!(forked > 50, "boxes straddling a floor: {forked}");
        let mut b = crate::test_fields::B::new();
        let x = b.v(Var::X);
        let fl = b.un(UnOp::Floor, x);
        let (y, z) = (b.v(Var::Y), b.v(Var::Z));
        let (yy, zz) = (b.bin(BinOp::Mul, y, y), b.bin(BinOp::Mul, z, z));
        let m = b.bin(BinOp::Add, yy, zz);
        let (a1, a2) = (b.bin(BinOp::Sub, x, fl), b.bin(BinOp::Sub, m, fl));
        let a = b.bin(BinOp::Sub, a1, a2);
        let r = b.un(UnOp::Sqrt, m);
        let half = b.c(0.5);
        let r = b.bin(BinOp::Sub, r, half);
        let a = b.bin(BinOp::Sub, a, r);
        let floor = b.c(-10.0);
        let f = b.bin(BinOp::Max, a, floor);
        let tape = b.tape(f);
        let j = tape.jumps[0] as usize;
        assert!(tape.remainders.is_empty() && tape.jumps.len() == 1 && tape.rejoin(j) > j + 1);
        let ctx = Ctx::new(0.0, vec![]);
        let bx = [I::new(0.5, 1.5), I::new(-0.2, 0.2), I::new(-0.2, 0.2)];
        let want = eval_interval_grad(&tape, &ctx, bx).d;
        let got = over_slopes(&tape, &ctx, bx, Some(&every_value(&tape, &ctx, bx)));
        assert!(same_slopes(got, want) && want[1].hi.is_finite(), "{got:?}, not {want:?}");
    }

    #[test]
    fn slopes_of_a_value_one_side_forks_too_deep_are_the_fields_own() {
        let mut b = crate::test_fields::B::new();
        let (x, y, z, t) = (b.v(Var::X), b.v(Var::Y), b.v(Var::Z), b.v(Var::T));
        let k = b.un(UnOp::Floor, t);
        let half = b.c(0.5);
        let hk = b.bin(BinOp::Mul, half, k);
        let yk = b.bin(BinOp::Add, y, hk);
        let j = b.un(UnOp::Floor, yk);
        let fz = b.un(UnOp::Floor, z);
        let wz = b.bin(BinOp::Sub, z, fz);
        let q = b.bin(BinOp::Sub, wz, half);
        let q = b.un(UnOp::Abs, q);
        let tk = b.bin(BinOp::Sub, t, k);
        let tkj = b.bin(BinOp::Sub, tk, j);
        let five = b.c(5.0);
        let m = b.bin(BinOp::Max, q, five);
        let mj = b.bin(BinOp::Add, m, j);
        let mjk = b.bin(BinOp::Add, mj, k);
        let n = b.un(UnOp::Neg, mjk);
        let a = b.bin(BinOp::Sub, tkj, n);
        let nq = b.un(UnOp::Neg, q);
        let f = b.bin(BinOp::Sub, a, nq);
        let f = b.bin(BinOp::Sub, f, x);
        let c = b.c(5.5);
        let f = b.bin(BinOp::Sub, f, c);
        let tape = Arc::new(b.tape(f));
        assert!(joins(&tape) && tape.remainders.is_empty());
        let mut ctx = Ctx::new(1.0, vec![]);
        ctx.t_span = Some((0.5, 1.5));
        let (lo, hi) = ([0.5, -0.125, 0.875], [1.5, 0.125, 1.125]);
        let bx: [I; 3] = std::array::from_fn(|k| I::new(lo[k], hi[k]));
        let want = eval_interval_grad(&tape, &ctx, bx).d;
        let every = every_value(&tape, &ctx, bx);
        assert!(!every.1 && !same_slopes(every.0[every.0.len() - 1].d, want) && want[2].hi.is_finite(), "{:?}, {want:?}", every.0[every.0.len() - 1].d);
        let got = over_slopes(&tape, &ctx, bx, Some(&every));
        assert!(same_slopes(got, want), "{got:?}, not {want:?}");
        let m = integrate(&tape, &[None], false, &ctx, lo, hi, Until::Res(0.125));
        assert!(m.boxes == 60 && m.lo[0] > 0.0029 && m.hi[0] > m.lo[0], "{m:?}");
    }

    #[test]
    fn a_scaled_levels_outward_rounding_holds_a_face_within_an_ulp() {
        let mut b = crate::test_fields::B::new();
        let y = b.v(Var::Y);
        let c0 = b.c(-0.20884869992002497);
        let d = b.bin(BinOp::Sub, c0, y);
        let a = b.un(UnOp::Abs, d);
        let c1 = b.c(0.2);
        let a = b.bin(BinOp::Sub, a, c1);
        let c2 = b.c(-0.3);
        let u = b.bin(BinOp::Sub, c2, a);
        let one = b.c(1.0);
        let u = b.bin(BinOp::Mul, one, u);
        let s = b.c(-0.7);
        let u = b.bin(BinOp::Mul, u, s);
        let o = b.c(0.1);
        let f = b.bin(BinOp::Sub, u, o);
        let t = Arc::new(b.tape(f));
        let ctx = Ctx::new(0.0, vec![]);
        let bx = [I::new(-0.60962223379161, 0.4113131371240162), I::new(-0.25170584277805796, -0.251705842777058), I::new(-0.5379447097820087, -0.196442600827631)];
        let vol = box_volume(bx);
        assert!(joins(&t));
        let got = branch_volume(&t, &ctx, bx, vol, eval_interval_grad_every(&t, &ctx, bx));
        let exact = 3.831035593e-14;
        assert!(got.lo <= exact && exact <= got.hi, "{got:?} misses {exact}");
    }
}
