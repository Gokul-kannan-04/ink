//! Efforts bounded over a step in outward-rounded intervals. Per body along coordinate k:
//!   f_k = 1e-6 Σ_l dR_k[l]·(J R''[l]) + (dR_k[l]·S) a_l + dp_k[l] (R''[l]·S) + m dp_k[l] a_l,  a_l = p''[l] - g[l]
//! (Kane's m(a - g)·J_v + (Iα + ω×Iω)·J_ω). A body spinning with a link is read again spin-at-rest, its disc's share
//!   μ (ν₁ w'₁ + ν₂ w'₂ + 2 ν_e (w'_e + θ'') + (2θ' + w_e) ν·(w×e)),  ν = a_k + θ_k e,
//! plus its departure from round at any angle (Turn::reach).

use super::spin::{departs, hypot_up};
use super::{Model, Num, ROUNDING, Sets, Turn};
use crate::steps::MAX_STEPS;
use ink_core::eval::{Ctx, Inputs, eval_interval, eval_interval_rates, span_mid};
use ink_core::interval::{I, RAD, add_o, add_up, div_o, hull, mag, meet, mul_o, mul_up, sub_o};
use ink_lang::Steps;
use std::collections::HashMap;
use std::sync::Arc;

const ZERO: I = I { lo: 0.0, hi: 0.0 };

/// Bound over the step, bound at its middle, and the rate's bound: meeting the plain and
/// mean-value forms shrinks with the step's square.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Over {
    v: I,
    m: I,
    d: I,
}

impl Over {
    const ZERO: Over = Over { v: ZERO, m: ZERO, d: ZERO };

    fn exact(x: I) -> Over {
        Over { v: x, m: x, d: ZERO }
    }

    fn sub(self, o: Over) -> Over {
        Over { v: sub_o(self.v, o.v), m: sub_o(self.m, o.m), d: sub_o(self.d, o.d) }
    }

    fn neg(self) -> Over {
        Over::ZERO.sub(self)
    }

    fn times(self, k: I) -> Over {
        Over { v: mul_o(self.v, k), m: mul_o(self.m, k), d: mul_o(self.d, k) }
    }

    fn div(self, o: Over) -> Over {
        let q = div_o(self.v, o.v);
        Over { v: q, m: div_o(self.m, o.m), d: div_o(sub_o(self.d, mul_o(q, o.d)), o.v) }
    }

    fn within(self, by: f64) -> Over {
        let band = I::new(-by, by);
        Over { v: add_o(self.v, band), m: add_o(self.m, band), d: self.d }
    }

    fn meet(self, o: Over) -> Over {
        Over { v: meet(self.v, o.v), m: meet(self.m, o.m), d: meet(self.d, o.d) }
    }

    fn bound(self, r: f64) -> I {
        meet(self.v, self.centred(r))
    }

    fn centred(self, r: f64) -> I {
        add_o(self.m, mul_o(self.d, I::new(-r, r)))
    }

    fn narrow(self, r: f64) -> Over {
        Over { v: self.bound(r), ..self }
    }
}

trait Ring: Copy {
    fn add(self, o: Self) -> Self;
    fn mul(self, o: Self) -> Self;
    fn most(self) -> f64;
}

impl Ring for Over {
    fn add(self, o: Over) -> Over {
        Over { v: add_o(self.v, o.v), m: add_o(self.m, o.m), d: add_o(self.d, o.d) }
    }

    fn mul(self, o: Over) -> Over {
        Over { v: mul_o(self.v, o.v), m: mul_o(self.m, o.m), d: add_o(mul_o(self.d, o.v), mul_o(self.v, o.d)) }
    }

    fn most(self) -> f64 {
        mag(self.v)
    }
}

impl Ring for I {
    fn add(self, o: I) -> I {
        add_o(self, o)
    }

    fn mul(self, o: I) -> I {
        mul_o(self, o)
    }

    fn most(self) -> f64 {
        mag(self)
    }
}

fn dot<T: Ring>(a: [T; 3], b: [T; 3]) -> T {
    a[0].mul(b[0]).add(a[1].mul(b[1])).add(a[2].mul(b[2]))
}

/// Also the magnitudes summed before any cancel: a round body spinning steadily sums Jω² to
/// nothing, yet a moment's reading rounds at Jω²'s scale.
fn share<T: Ring>(dr: &[[T; 3]; 3], dp: &[T; 3], rdd: &[[T; 3]; 3], acc: &[T; 3], (m, s, j): &(T, [T; 3], [[T; 3]; 3])) -> (T, f64) {
    let terms: [[T; 4]; 3] = std::array::from_fn(|l| {
        let jr: [T; 3] = std::array::from_fn(|i| dot(rdd[l], j[i]));
        [dot(dr[l], jr), dot(dr[l], *s).mul(acc[l]), dp[l].mul(dot(rdd[l], *s)), dp[l].mul(*m).mul(acc[l])]
    });
    let most = |x: [T; 3]| x.map(Ring::most);
    let sized = |a: [f64; 3], b: [f64; 3]| (0..3).fold(0.0, |x, i| add_up(x, mul_up(a[i], b[i])));
    let size = (0..3).fold(0.0, |size, l| {
        let (dr, rdd, s) = (most(dr[l]), most(rdd[l]), most(*s));
        let jr: [f64; 3] = std::array::from_fn(|i| sized(rdd, most(j[i])));
        let (dp, acc) = (dp[l].most(), acc[l].most());
        [sized(dr, jr), mul_up(sized(dr, s), acc), mul_up(dp, sized(rdd, s)), mul_up(mul_up(dp, m.most()), acc)].into_iter().fold(size, add_up)
    });
    (terms.into_iter().flatten().reduce(Ring::add).expect("twelve terms"), size)
}

fn gap(a: I, b: I) -> f64 {
    (a.lo - b.hi).max(b.lo - a.hi).max(0.0)
}

fn rows(x: &[Over]) -> [[Over; 3]; 3] {
    std::array::from_fn(|p| std::array::from_fn(|q| x[3 * p + q]))
}

fn col(m: &[[Over; 3]; 3], c: usize) -> [Over; 3] {
    [m[0][c], m[1][c], m[2][c]]
}

fn skew(a: [Over; 3]) -> [[Over; 3]; 3] {
    [[Over::ZERO, a[2].neg(), a[1]], [a[2], Over::ZERO, a[0].neg()], [a[1].neg(), a[0], Over::ZERO]]
}

fn vee(w: &[[Over; 3]; 3]) -> [Over; 3] {
    let half = I::point(0.5);
    [w[2][1].sub(w[1][2]).times(half), w[0][2].sub(w[2][0]).times(half), w[1][0].sub(w[0][1]).times(half)]
}

fn read(n: &Num, over: &Ctx, at: &Ctx) -> Option<Over> {
    match n {
        Num::C(c) => Some(Over::exact(I::point(*c))),
        Num::T(t) => {
            let origin = [I::point(0.0); 3];
            let (v, d) = eval_interval_rates(t, over, origin, &Inputs { t: true, params: Vec::new() });
            let m = eval_interval(t, at, origin, None);
            Some(Over { v, m, d: d.first().copied().unwrap_or(I::ENTIRE) })
        }
        Num::S(..) => None,
    }
}

/// Jump 0 alone passes a straddled non-monotone select with unbounded rates, so rates must be finite;
/// a velocity jump inside a placement must fail both, or dt2 drops an impulse.
fn smooth(n: &Num, over: &Ctx, base: &Ctx, step: (f64, f64)) -> bool {
    match n {
        Num::C(_) => true,
        Num::T(t) => {
            let origin = [I::point(0.0); 3];
            let (_, d, jump) = ink_core::eval::eval_interval_rates_jump(t, over, origin, &Inputs { t: true, params: Vec::new() });
            (jump == 0.0 && d.iter().all(|x| x.lo.is_finite() && x.hi.is_finite())) || ink_core::eval::continuous_in_time(t, base, origin, step)
        }
        Num::S(..) => false,
    }
}

fn read_all<const N: usize>(ns: &[Num], over: &Ctx, at: &Ctx) -> Option<[Over; N]> {
    let v: Vec<Over> = ns.iter().map(|n| read(n, over, at)).collect::<Option<_>>()?;
    v.try_into().ok()
}

/// 1e-6 enclosed: g mm/s² to N.
fn micro() -> I {
    I::new(1e-6f64.next_down(), 1e-6f64.next_up())
}

/// (m, S = m c, J = C + m c cᵀ) with C = (tr I / 2) 1 - I.
type Moments = (I, [I; 3], [[I; 3]; 3]);

fn moments(m: I, c: [I; 3], inertia: [[I; 3]; 3]) -> Moments {
    let s = c.map(|x| mul_o(m, x));
    let half = mul_o(I::point(0.5), add_o(add_o(inertia[0][0], inertia[1][1]), inertia[2][2]));
    let j = std::array::from_fn(|i| {
        std::array::from_fn(|k| {
            let own = if i == k { half } else { ZERO };
            add_o(sub_o(own, hull(inertia[i][k], inertia[k][i])), mul_o(m, mul_o(c[i], c[k])))
        })
    });
    (m, s, j)
}

fn point3(v: [f64; 3]) -> [I; 3] {
    v.map(I::point)
}

/// u ↦ r u + t: (m, r S + m t, r J rᵀ + (r S) tᵀ + t (r S)ᵀ + m t tᵀ).
fn carried((m, s, j): &Moments, r: &[[I; 3]; 3], t: &[I; 3]) -> Moments {
    let rs: [I; 3] = std::array::from_fn(|i| dot(r[i], *s));
    let rj: [[I; 3]; 3] = std::array::from_fn(|i| std::array::from_fn(|k| dot(r[i], [j[0][k], j[1][k], j[2][k]])));
    let second = std::array::from_fn(|i| std::array::from_fn(|k| add_o(add_o(dot(rj[i], r[k]), add_o(mul_o(rs[i], t[k]), mul_o(t[i], rs[k]))), mul_o(*m, mul_o(t[i], t[k])))));
    (*m, std::array::from_fn(|i| add_o(rs[i], mul_o(*m, t[i]))), second)
}

/// What a turn about the axis keeps (m, S_e, J_ee, mean J across) and the radii it moves
/// (h: S across; d2: twice a turn; d1: products with the axis).
struct Spun {
    kept: [I; 4],
    departure: (f64, f64, f64),
}

fn spun((m, s, j): &Moments, axis: usize) -> Spun {
    let (a, i, k) = (axis, (axis + 1) % 3, (axis + 2) % 3);
    let half = I::point(0.5);
    let either = |p: usize, q: usize| hull(j[p][q], j[q][p]);
    let twice = hypot_up(mag(mul_o(half, sub_o(j[i][i], j[k][k]))), mag(either(i, k)));
    let once = hypot_up(mag(either(i, a)), mag(either(k, a)));
    Spun { kept: [*m, s[a], j[a][a], mul_o(half, add_o(j[i][i], j[k][k]))], departure: (hypot_up(mag(s[i]), mag(s[k])), twice, once) }
}

struct AtRest {
    origin: [Over; 3],
    along: Vec<Along>,
    reach: Vec<[f64; 3]>,
}

struct Along {
    k: usize,
    kept: [Over; 4],
    turns: [[Over; 3]; 3],
    slides: [Over; 3],
}

impl AtRest {
    fn along(&self, k: usize) -> Option<&Along> {
        self.along.iter().find(|a| a.k == k)
    }
}

struct Rigid {
    a: [Over; 3],
    o: [Over; 3],
    turn: bool,
}

impl Rigid {
    fn partial(&self, r: &[[Over; 3]; 3], p: &[Over; 3]) -> [Over; 12] {
        let a = self.a;
        let mut d = [Over::ZERO; 12];
        if self.turn {
            let w = skew(a);
            for i in 0..3 {
                for j in 0..3 {
                    d[3 * i + j] = dot(w[i], col(r, j));
                }
            }
            let arm: [Over; 3] = std::array::from_fn(|k| p[k].sub(self.o[k]));
            for (k, v) in cross_o(a, arm).into_iter().enumerate() {
                d[9 + k] = v;
            }
        } else {
            d[9..].copy_from_slice(&a);
        }
        d
    }

    fn turns(&self, on: &[Over; 3]) -> ([[Over; 3]; 3], [Over; 3]) {
        let a = self.a;
        if !self.turn {
            return ([[Over::ZERO; 3]; 3], a);
        }
        (skew(a), cross_o(a, std::array::from_fn(|k| on[k].sub(self.o[k]))))
    }
}

fn cross_o(a: [Over; 3], b: [Over; 3]) -> [Over; 3] {
    std::array::from_fn(|k| {
        let (p, q) = ((k + 1) % 3, (k + 2) % 3);
        a[p].mul(b[q]).sub(a[q].mul(b[p]))
    })
}

impl Turn {
    fn at_rest(&self, over: &Ctx, at: &Ctx, gv: [I; 3], gravity: [f64; 3], nq: usize, rigid: &[Rigid]) -> Option<AtRest> {
        let (a, i, j) = (self.axis, (self.axis + 1) % 3, (self.axis + 2) % 3);
        let (f, fd, fdd): ([Over; 12], [Over; 12], [Over; 12]) = (read_all(&self.frame, over, at)?, read_all(&self.dt, over, at)?, read_all(&self.dt2, over, at)?);
        let (rate, acc) = (read(&self.rate, over, at)?, read(&self.acc, over, at)?);
        let (r, rd, rdd) = (rows(&f), rows(&fd), rows(&fdd));
        let seen = |m: &[[Over; 3]; 3]| vee(&std::array::from_fn(|p| std::array::from_fn(|q| dot(col(&r, p), col(m, q)))));
        let (w, wd) = (seen(&rd), seen(&rdd));
        let lin: [Over; 3] = std::array::from_fn(|l| fdd[9 + l].sub(Over::exact(gv[l])));
        let cross = skew(col(&r, a));
        let two = I::point(2.0);
        let mut ks: Vec<usize> = self.dq.iter().map(|d| d.0).chain(self.along.iter().map(|d| d.0)).collect();
        ks.sort_unstable();
        ks.dedup();
        let mut along = Vec::with_capacity(ks.len() + rigid.len());
        let make = |k: usize, d: [Over; 12], th: Over| {
            let (dr, dp) = (rows(&d), [d[9], d[10], d[11]]);
            let line = [dot(dp, lin), dot(col(&dr, a), lin).add(dot(dp, col(&rdd, a))), dot(col(&dr, a), col(&rdd, a))];
            let ak = seen(&dr);
            let gyro = rate.times(two).add(w[a]).mul(ak[i].mul(w[j]).sub(ak[j].mul(w[i])));
            let disc = ak[i].mul(wd[i]).add(ak[j].mul(wd[j])).add(ak[a].add(th).mul(wd[a].add(acc)).times(two)).add(gyro);
            let turns = std::array::from_fn(|p| std::array::from_fn(|q| dot(dr[p], r[q]).add(th.mul(cross[p][q]))));
            Along { k, kept: [line[0], line[1], line[2], disc], turns, slides: dp }
        };
        for k in ks {
            let d: [Over; 12] = match self.dq.iter().find(|d| d.0 == k) {
                Some((_, d)) => read_all(d, over, at)?,
                None => [Over::ZERO; 12],
            };
            let th = match self.along.iter().find(|d| d.0 == k) {
                Some((_, n)) => read(n, over, at)?,
                None => Over::ZERO,
            };
            along.push(make(k, d, th));
        }
        let origin = [f[9], f[10], f[11]];
        for (b, g) in rigid.iter().enumerate() {
            along.push(make(nq + b, g.partial(&r, &origin), Over::ZERO));
        }
        let mut reach = self.reach(over, gravity, nq);
        let motions: Vec<([I; 3], [I; 3])> = rigid
            .iter()
            .map(|g| {
                let d = g.partial(&r, &origin);
                (if g.turn { g.a.map(|x| x.v) } else { [ZERO; 3] }, [d[9].v, d[10].v, d[11].v])
            })
            .collect();
        reach.extend(self.reach_rigid(over, gravity, &motions));
        Some(AtRest { origin, along, reach })
    }
}

pub(crate) struct Swept {
    f: Vec<Over>,
    mid: Vec<I>,
    mass: Vec<f64>,
    noise: Vec<f64>,
}

pub(crate) struct Plan {
    block: Block,
    i: usize,
    others: Vec<Block>,
    limits: Vec<usize>,
    loss: Option<Loss>,
}

/// Each site doubles the ways power may pass over a step.
const SITES: usize = 8;

struct Loss {
    sites: Vec<LossSite>,
    ways: Vec<Option<Vec<Vec<Over>>>>,
    reach: Vec<Vec<f64>>,
}

struct LossSite {
    lin: Arc<super::couplings::Linear>,
    share: I,
    gain: Vec<(usize, I)>,
    unit: I,
}

/// A moment's gains, summed from tensions' slopes, are within this share of a step's.
const GAIN: f64 = 1e-6;

struct Block {
    axes: Vec<usize>,
    drives: Vec<usize>,
}

struct Shares {
    ratios: Vec<Vec<Over>>,
    splits: Vec<Split>,
}

struct Split {
    p: Vec<Vec<Over>>,
    first: Vec<Option<Over>>,
    middle: bool,
}

#[derive(Clone, Copy)]
enum Kind {
    Held(Over),
    Apart(Over),
    Crossed,
    Either(Over, Over),
}

/// Each drive whose limits may meet doubles the ways a split is read.
const MEETING: usize = 3;

impl super::Actuator {
    pub(crate) fn held(&self) -> bool {
        match (&self.lo, &self.hi) {
            (Num::C(lo), Num::C(hi)) => lo == hi,
            (Num::T(lo), Num::T(hi)) => Arc::ptr_eq(lo, hi),
            _ => false,
        }
    }
}

/// max(w, 0) is absolutely continuous: its rate lies in hull(w', 0).
fn positive(w: Over) -> Over {
    let up = |x: I| I { lo: x.lo.max(0.0), hi: x.hi.max(0.0) };
    Over { v: up(w.v), m: up(w.m), d: hull(w.d, ZERO) }
}

/// P = W² B (Bᵀ W² B)⁻¹, computed as W C (Cᵀ C)⁻¹ S⁻¹ with C = W B S⁻¹ and S per-coordinate
/// powers of 2 (any S > 0 gives the same split).
fn weighted(ratios: &[Vec<Over>], weights: &[Over], r: f64) -> Option<Vec<Vec<Over>>> {
    let n = ratios.first().map_or(0, Vec::len);
    let s: Vec<I> = (0..n)
        .map(|k| {
            let most = ratios.iter().zip(weights).map(|(row, w)| mag(mul_o(row[k].v, w.v))).fold(0.0, f64::max);
            I::point(if most > 0.0 && most.is_finite() { (-most.log2().round()).exp2() } else { 1.0 })
        })
        .collect();
    let c: Vec<Vec<Over>> = ratios.iter().zip(weights).map(|(row, w)| (0..n).map(|k| row[k].mul(*w).times(s[k]).narrow(r)).collect()).collect();
    let g = (0..n).map(|j| (0..n).map(|k| c.iter().map(|row| row[j].mul(row[k])).reduce(Ring::add).expect("drives").narrow(r)).collect()).collect();
    let gi = invert(g, r)?;
    let p = c
        .iter()
        .zip(weights)
        .map(|(row, w)| (0..n).map(|k| (0..n).map(|j| row[j].mul(gi[j][k])).reduce(Ring::add).expect("coordinates").narrow(r).mul(*w).times(s[k]).narrow(r)).collect())
        .collect();
    Some(p)
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum Judged {
    Proven,
    Fails,
    /// Even the middle's bound straddles a limit: no halving settles it.
    Short,
    Open,
}

pub(crate) struct Bounded {
    pub steps: Steps,
    pub unsettled: Vec<(f64, f64)>,
    pub proven: usize,
    pub halved: usize,
    pub failed: bool,
}

impl Model {
    pub(crate) fn bounded(&self, a: usize) -> Result<Plan, String> {
        let act = &self.actuators[a];
        if self.springs.is_some() || !self.simulated.is_empty() || self.states.is_some() {
            return Err("its motion is simulated, not written".into());
        }
        if !self.solves.is_empty() || self.reads_moment {
            return Err("its mechanism moves through a solve made again at each moment (a loop's closure), which has no bound over a step here".into());
        }
        if let Some(s) = self.strips.first() {
            return Err(format!("{}'s material moves round its path, not bounded over a step here", s.label));
        }
        if act.coupled.is_empty() || self.commanded(a) || !act.leaves_out.is_empty() {
            return Err("its effort is not the motion's inverse dynamics".into());
        }
        if act.held() {
            return Err("its rating is one number, held only to its rounding".into());
        }
        if let Some(b) = self.bodies.iter().find(|b| b.unknown != [0.0; 2]) {
            return Err(format!("{}'s departure from round about its spin is not known within its measure", b.label));
        }
        if let Some(b) = self.bodies.iter().find(|b| b.measure.iter().any(|(dm, dc, di)| !dm.is_finite() || !dc.iter().chain(di.iter().flatten()).all(|x| x.is_finite()))) {
            return Err(format!("what {}'s mass is known to is not", b.label));
        }
        let nq = self.coords.len();
        let moves = |d: usize, k: usize| !matches!(self.actuators[d].along[k], Num::C(x) if x == 0.0);
        let mut sets = Sets((0..nq).collect());
        for d in 0..self.actuators.len() {
            let axes: Vec<usize> = (0..nq).filter(|&k| moves(d, k)).collect();
            sets.join(&axes);
        }
        let root: Vec<usize> = (0..nq).map(|k| sets.find(k)).collect();
        let constant = |n: &Num| matches!(n, Num::C(_));
        let block = |r: usize| -> Result<(Block, bool), String> {
            let axes: Vec<usize> = (0..nq).filter(|&k| root[k] == r).collect();
            let drives: Vec<usize> = (0..self.actuators.len()).filter(|&d| axes.iter().any(|&k| moves(d, k))).collect();
            if drives.len() < axes.len() {
                return Err(format!("{} drives join {} coordinates, too few to balance each", drives.len(), axes.len()));
            }
            let shared = drives.len() > axes.len();
            let b = Block { axes, drives };
            let moving = b.drives.iter().map(|&d| &self.actuators[d]).any(|d| !b.axes.iter().all(|&k| constant(&d.along[k])) || shared && !(constant(&d.lo) && constant(&d.hi)));
            if !moving {
                let anywhere = Ctx::new(0.0, self.params.clone());
                self.shares_over(&b, &anywhere, &anywhere, 0.0)
                    .ok_or("its drives' directions are too close to separate, or those whose limits lie apart do not span the coordinates they share")?;
            }
            Ok((b, moving))
        };
        let own = |b: usize| (0..nq).filter(|&k| moves(b, k)).collect::<Vec<usize>>();
        let mine = own(a);
        let first = *mine.first().ok_or("its drive moves no coordinate")?;
        let mut others = Vec::new();
        let mut seen = vec![root[first]];
        for &k in act.coupled.iter().filter(|&&k| self.needs_drive(k)) {
            if seen.contains(&root[k]) {
                continue;
            }
            seen.push(root[k]);
            if !(0..self.actuators.len()).any(|d| moves(d, k)) {
                return Err(format!("{} moves and no actuator drives it", self.coords[k].name));
            }
            let (b, moving) = block(root[k])?;
            if moving {
                others.push(b);
            }
        }
        let (block, _) = block(root[first])?;
        let i = block.drives.iter().position(|&d| d == a).expect("its own block");
        let limits = std::iter::once(a).chain((0..self.actuators.len()).filter(|&b| b != a && own(b).iter().any(|k| mine.contains(k)))).collect();
        let loss = self.loss_plan(a)?;
        Ok(Plan { block, i, others, limits, loss })
    }

    fn loss_plan(&self, a: usize) -> Result<Option<Loss>, String> {
        if self.couplings.is_empty() {
            return Ok(None);
        }
        let over = self.span.map(|s| Ctx { t: span_mid(s), params: self.params.clone(), t_span: Some(s), p_spans: Default::default() });
        // A field of t whose rate bound is exactly 0 is still (a frame turned by the joint it rides).
        let constant = |n: &Num| match (n, &over) {
            (Num::C(_), _) => true,
            (Num::T(_), Some(over)) => read(n, over, over).is_some_and(|x| x.d == ZERO),
            _ => false,
        };
        // A slide's origin moves along its own axis, which moves no force along it.
        let still = |frame: &[Num; 12], axis: usize, turn: bool| [axis, 3 + axis, 6 + axis].iter().chain(if turn { &[9, 10, 11][..] } else { &[] }).all(|&k| constant(&frame[k]));
        let t = self.span.map_or(0.0, |s| s.0);
        let at = Ctx::new(t, self.params.clone());
        for c in &self.couplings {
            if !c.lines.iter().all(|(p, u, h, l)| p.iter().chain(u).chain([h, l]).all(constant)) || !constant(&c.pretension) {
                return Err(format!("{}'s lines move, so its tensions are a solve whose coefficients move, not bounded over a step here", c.name));
            }
            let t0 = c.pretension.at(&at);
            if !(t0.is_finite() && t0 >= 0.0) {
                return Err(format!("{}'s pretension is {t0}: not bounded over a step here", c.name));
            }
            if !c.held
                && !c.lines.iter().all(|(_, _, _, l)| {
                    let len = l.at(&at);
                    len.is_finite() && len > 0.0
                })
            {
                return Err(format!("{}'s lines have non-positive length weight: not bounded over a step here", c.name));
            }
            match &c.efficiency {
                Some((e, b)) if constant(e) && constant(b) => {}
                Some(_) => return Err(format!("{}'s efficiency moves with t, not bounded over a step here", c.name)),
                None => return Err(format!("{} gives no efficiency, so the loss it may charge is not known", c.name)),
            }
            if c.ends.iter().any(|e| !e.carriers.is_empty()) {
                return Err(format!(
                    "an end of {} rides a joint another carries (a planet on its carrier, a pulley on a carriage): its loss is charged in a frame that moves, not bounded over a step here",
                    c.name
                ));
            }
            if let Some(i) = c.ends.iter().filter_map(|e| e.input.as_ref()).find(|i| !still(&i.frame, i.axis, i.turn)) {
                return Err(format!("the axis of {}, an end of {}, moves: not bounded over a step here", i.joint, c.name));
            }
        }
        if let Some(b) = self.balances.iter().find(|b| !still(&self.reactions[b.reaction].frame, b.axis, b.turn)) {
            return Err(format!("the axis of {}, which balances couplings, moves: not bounded over a step here", self.reactions[b.reaction].path));
        }
        if self.loss_leaves_out(a) {
            return Err(format!("its couplings' loss rests on tensions that leave out what {} exert", self.unseparated.join(", ")));
        }
        let m = self.at_once(t);
        if let Some(why) = m.unsolved.as_ref().or(m.coupling.as_ref()) {
            return Err(format!("its couplings' tensions are not found at {t}: {why}"));
        }
        if let Some(l) = m.fixed.iter().position(|&f| f) {
            let c = self.couplings.iter().rfind(|c| c.first <= l).expect("a line's coupling");
            return Err(format!(
                "line {} of {} is a one-way line with no tightening mode (its tension can fall below 0 and be refused mid-step): not bounded over a step here",
                l - c.first + 1,
                c.name
            ));
        }
        if m.tension_modes + self.balances.len() != m.tensions.len() {
            return Err(format!(
                "its couplings' {} balances over {} lines ({} modes) are overdetermined (a balance may fail mid-step): not bounded over a step here",
                self.balances.len(),
                m.tensions.len(),
                m.tension_modes
            ));
        }
        if m.sites.len() > SITES {
            return Err(format!("its couplings charge losses at {} places, more than the {SITES} whose ways power may pass are read over a step", m.sites.len()));
        }
        let widen = |g: f64| {
            let by = GAIN * g.abs();
            I::new(g - by, g + by)
        };
        let sites = m
            .sites
            .iter()
            .enumerate()
            .map(|(j, s)| {
                let lin = s.lin.clone().ok_or("a routed belt's loss is shared among its parts by their pulls, not bounded over a step here")?;
                if !lin.cancels {
                    return Err(format!("the pretension of the lines {} passes moves the moment they exert there, not bounded over a step here", lin.input.joint));
                }
                let (e, g) = (I::point(s.eff), s.gain.iter().find(|g| g.0 == j).map_or(ZERO, |g| widen(g.1)));
                let lost = sub_o(I::point(1.0), e);
                let d = sub_o(e, mul_o(lost, g));
                let share = if d.lo > 0.0 {
                    div_o(lost, d)
                } else if d.hi <= 0.0 {
                    lost
                } else {
                    return Err("a coupling's friction is at the edge of locking itself (its efficiency against what it gains of itself): not bounded over a step here".into());
                };
                let gain = s.gain.iter().filter(|g| g.0 != j).map(|&(k, g)| (k, widen(g))).collect();
                Ok(LossSite { unit: if lin.input.turn { RAD } else { I::point(1.0) }, lin, share, gain })
            })
            .collect::<Result<Vec<LossSite>, String>>()?;
        let n = sites.len();
        // x_j = share_j (held_j + Σ g_jk x_k) where power enters at j, else 0.
        let ways = (0..1usize << n)
            .map(|on| {
                let m = (0..n)
                    .map(|j| {
                        (0..n)
                            .map(|k| {
                                let own = if j == k { I::point(1.0) } else { ZERO };
                                let g = sites[j].gain.iter().filter(|g| g.0 == k).fold(ZERO, |x, g| add_o(x, g.1));
                                Over::exact(if on >> j & 1 == 1 { sub_o(own, mul_o(sites[j].share, g)) } else { own })
                            })
                            .collect()
                    })
                    .collect();
                invert(m, 0.0)
            })
            .collect::<Vec<_>>();
        // Friction is 0 where the way power passes changes, so each way's slope bounds its move.
        let nb = self.balances.len();
        let reach = (0..n)
            .map(|j| {
                (0..nb)
                    .map(|b| {
                        ways.iter()
                            .enumerate()
                            .map(|(on, g)| match g {
                                None => f64::INFINITY,
                                Some(g) => (0..n).filter(|&k| on >> k & 1 == 1).fold(0.0, |x, k| {
                                    add_up(x, mul_up(mul_up(mag(g[j][k].v), mag(sites[k].share)), add_up(sites[k].lin.per_need[b].abs(), sites[k].lin.lift1[b])))
                                }),
                            })
                            .fold(0.0, f64::max)
                    })
                    .map(|x| mul_up(x, 1.0 + 1e-9))
                    .collect()
            })
            .collect();
        Ok(Some(Loss { sites, ways, reach }))
    }

    fn rigid_over(&self, over: &Ctx, at: &Ctx) -> Option<Vec<Rigid>> {
        self.balances
            .iter()
            .map(|b| {
                let f: [Over; 12] = read_all(&self.reactions[b.reaction].frame, over, at)?;
                Some(Rigid { a: [f[b.axis], f[3 + b.axis], f[6 + b.axis]], o: [f[9], f[10], f[11]], turn: b.turn })
            })
            .collect()
    }

    fn swept(&self, step: (f64, f64)) -> Option<Arc<Swept>> {
        let key = (step.0.to_bits(), step.1.to_bits());
        if let Some(s) = self.swept.lock().unwrap().get(&key) {
            return s.clone();
        }
        let s = self.sweep(step).map(Arc::new);
        self.swept.lock().unwrap().insert(key, s.clone());
        s
    }

    fn step_frames(&self, step: (f64, f64)) -> (f64, Ctx, Ctx) {
        let mid = span_mid(step);
        let radius = (mid - step.0).max(step.1 - mid).next_up();
        let over = Ctx { t: mid, params: self.params.clone(), t_span: Some(step), p_spans: Default::default() };
        let at = Ctx { t_span: Some((mid, mid)), ..over.clone() };
        (radius, over, at)
    }

    fn sweep(&self, step: (f64, f64)) -> Option<Swept> {
        let (radius, over, at) = self.step_frames(step);
        let nq = self.coords.len();
        let rigid = self.rigid_over(&over, &at)?;
        let n = nq + rigid.len();
        let (mut f, mut middle, mut mass, mut scale) = (vec![Over::ZERO; n], vec![ZERO; n], vec![0.0; n], vec![0.0; n]);
        let micro = micro();
        let base_ctx = Ctx::new(0.0, self.params.clone());
        let gv: [I; 3] = self.gravity.map(|g| mul_o(I::point(1000.0), I::point(g)));
        let smooth = |n: &Num| smooth(n, &over, &base_ctx, step);
        let held = |of: &[usize]| -> Vec<usize> { (0..rigid.len()).filter(|&b| of.contains(&self.balances[b].reaction)).collect() };
        let moves = |dq: bool, of: &[usize]| dq || !held(of).is_empty();
        let spinning = self
            .bodies
            .iter()
            .filter(|b| moves(!b.at.dq.is_empty(), &b.of))
            .filter_map(|b| Some(&b.rest.as_ref()?.0))
            .chain(self.loads.iter().filter(|l| moves(!l.dq.is_empty(), &l.of)).filter_map(|l| l.rest.as_ref()));
        let mut turns: HashMap<*const Turn, Option<AtRest>> = HashMap::new();
        for turn in spinning {
            turns.entry(Arc::as_ptr(turn)).or_insert_with(|| turn.at_rest(&over, &at, gv, self.gravity, nq, &rigid));
        }
        let at_rest = |turn: &Arc<Turn>| -> Option<&AtRest> { turns.get(&Arc::as_ptr(turn))?.as_ref() };
        for b in self.bodies.iter().filter(|b| moves(!b.at.dq.is_empty(), &b.of)) {
            let rest = b.rest.as_ref().and_then(|(turn, r, t)| Some((&**turn, at_rest(turn)?, r.map(point3), point3(*t))));
            // A placement or its rate jumping inside the step is an impulse dt2 drops.
            if !b.at.r.iter().chain(&b.at.p).chain(&b.at.dr).chain(&b.at.dp).all(smooth)
                && !rest.as_ref().is_some_and(|(turn, ..)| turn.frame.iter().chain(&turn.dt).chain([&turn.angle, &turn.rate]).all(smooth))
            {
                return None;
            }
            let dt2: [Over; 12] = read_all(&b.at.dt2, &over, &at)?;
            let rdd = rows(&dt2);
            let acc: [Over; 3] = std::array::from_fn(|l| dt2[9 + l].sub(Over::exact(gv[l])));
            let own = moments(I::point(b.mass), point3(b.center), b.inertia.map(point3));
            let changes: Vec<Moments> = b
                .measure
                .iter()
                .map(|(dm, dc, di)| {
                    let moved = moments(
                        add_o(I::point(b.mass), I::point(*dm)),
                        std::array::from_fn(|k| add_o(I::point(b.center[k]), I::point(dc[k]))),
                        std::array::from_fn(|r| std::array::from_fn(|c| add_o(I::point(b.inertia[r][c]), I::point(di[r][c])))),
                    );
                    (I::point(*dm), std::array::from_fn(|k| sub_o(moved.1[k], own.1[k])), std::array::from_fn(|r| std::array::from_fn(|c| sub_o(moved.2[r][c], own.2[r][c]))))
                })
                .collect();
            let rest = rest.map(|(turn, at_rest, r, t)| {
                let read = |m: &Moments| spun(&carried(m, &r, &t), turn.axis);
                (at_rest, read(&own), changes.iter().map(read).collect::<Vec<Spun>>())
            });
            let whole = (Over::exact(own.0), own.1.map(Over::exact), own.2.map(|row| row.map(Over::exact)));
            let mut partials: Vec<(usize, [Over; 12])> = b.at.dq.iter().map(|(k, d)| Some((*k, read_all(d, &over, &at)?))).collect::<Option<_>>()?;
            let holding = held(&b.of);
            if !holding.is_empty() {
                let (r, p): ([Over; 9], [Over; 3]) = (read_all(&b.at.r, &over, &at)?, read_all(&b.at.p, &over, &at)?);
                let r = rows(&r);
                partials.extend(holding.iter().map(|&h| (nq + h, rigid[h].partial(&r, &p))));
            }
            for (k, d) in &partials {
                let (dr, dp) = (rows(d), [d[9], d[10], d[11]]);
                let (direct, size) = share(&dr, &dp, &rdd, &acc, &whole);
                let rest = rest.as_ref().and_then(|(at_rest, own, changes)| Some((at_rest.along(*k)?, at_rest.reach[*k], own, changes)));
                let (sum, at_middle) = match &rest {
                    None => (direct, direct.m),
                    Some((along, reach, own, _)) => {
                        let kept = (0..4).map(|q| along.kept[q].times(own.kept[q])).reduce(Ring::add).expect("four moments");
                        let spun = kept.within(departs(own.departure, *reach));
                        // Both read the share at the middle: apart by more than rounding, leave to moments.
                        if gap(direct.m, spun.m) > mul_up(ROUNDING, size) {
                            return None;
                        }
                        let at_middle = meet(direct.m, spun.m);
                        let width = |x: I| x.hi - x.lo;
                        let from = if width(spun.centred(radius)) < width(direct.centred(radius)) { spun } else { Over { m: at_middle, ..direct } };
                        (Over { v: meet(direct.v, spun.v), ..from }, at_middle)
                    }
                };
                f[*k] = f[*k].add(sum.times(micro));
                middle[*k] = add_o(middle[*k], mul_o(at_middle, micro));
                scale[*k] = add_up(scale[*k], mul_up(size, micro.hi));
                let (dr, dp, rdd, acc) = (dr.map(|row| row.map(|x| x.v)), dp.map(|x| x.v), rdd.map(|row| row.map(|x| x.v)), acc.map(|x| x.v));
                for (j, change) in changes.iter().enumerate() {
                    let mut by = mag(share(&dr, &dp, &rdd, &acc, change).0);
                    if let Some((along, reach, _, changes)) = &rest {
                        let kept = (0..4).map(|q| mul_o(along.kept[q].v, changes[j].kept[q])).reduce(Ring::add).expect("four moments");
                        by = by.min(add_up(mag(kept), departs(changes[j].departure, *reach)));
                    }
                    mass[*k] = add_up(mass[*k], mul_up(by, micro.hi));
                }
            }
        }
        for l in self.loads.iter().filter(|l| moves(!l.dq.is_empty(), &l.of)) {
            if !l.at.iter().chain(&l.on).all(smooth) {
                return None;
            }
            let (x, force, torque): ([Over; 3], [Over; 3], [Over; 3]) = (read_all(&l.at, &over, &at)?, read_all(&l.force, &over, &at)?, read_all(&l.torque, &over, &at)?);
            let on: [Over; 12] = read_all(&l.on, &over, &at)?;
            let (r, arm): ([[Over; 3]; 3], [Over; 3]) = (rows(&on), std::array::from_fn(|i| x[i].sub(on[9 + i])));
            let rest = l.rest.as_ref().and_then(at_rest);
            let work = |turns: &[[Over; 3]; 3], arm: [Over; 3], slides: [Over; 3]| -> [Over; 6] {
                let (jv, jw) = (std::array::from_fn::<Over, 3, _>(|i| dot(turns[i], arm).add(slides[i])), vee(turns));
                std::array::from_fn(|i| if i < 3 { jv[i].mul(force[i]) } else { jw[i - 3].mul(torque[i - 3]) })
            };
            let sum = |terms: [Over; 6]| terms.into_iter().reduce(Ring::add).expect("six terms");
            let mut partials: Vec<(usize, [[Over; 3]; 3], [Over; 3])> = Vec::new();
            for (k, d) in &l.dq {
                let d: [Over; 12] = read_all(d, &over, &at)?;
                let dr = rows(&d);
                partials.push((*k, std::array::from_fn(|i| std::array::from_fn(|j| dot(dr[i], r[j]))), [d[9], d[10], d[11]]));
            }
            for h in held(&l.of) {
                let (w, slides) = rigid[h].turns(&[on[9], on[10], on[11]]);
                partials.push((nq + h, w, slides));
            }
            for (k, w, slides) in &partials {
                let mut terms = work(w, arm, *slides);
                let size = terms.iter().fold(0.0, |s, x| add_up(s, mag(x.v)));
                if let Some((at_rest, along)) = rest.and_then(|at_rest| Some((at_rest, at_rest.along(*k)?))) {
                    let spun = work(&along.turns, std::array::from_fn(|i| x[i].sub(at_rest.origin[i])), along.slides);
                    if gap(sum(terms).m, sum(spun).m) > mul_up(ROUNDING, size) {
                        return None;
                    }
                    terms = std::array::from_fn(|i| terms[i].meet(spun[i]));
                }
                let share = sum(terms);
                f[*k] = f[*k].sub(share);
                middle[*k] = sub_o(middle[*k], share.m);
                scale[*k] = add_up(scale[*k], size);
            }
        }
        let noise = scale.iter().map(|s| mul_up(ROUNDING, *s)).collect();
        Some(Swept { f, mid: middle, mass, noise })
    }

    pub(crate) fn effort_over(&self, plan: &Plan, step: (f64, f64)) -> Option<(I, I, f64)> {
        let sw = self.swept(step)?;
        let (r, over, at) = self.step_frames(step);
        if !plan.others.iter().all(|b| self.shares_over(b, &over, &at, r).is_some()) {
            return None;
        }
        let shares = self.shares_over(&plan.block, &over, &at, r)?;
        let (ways, by_mass) = match &plan.loss {
            Some(loss) => self.losses_over(loss, &sw, &over, &at, r)?,
            None => (vec![(vec![Over::ZERO; self.coords.len()], vec![0.0; self.coords.len()], true)], vec![0.0; self.coords.len()]),
        };
        let (mut bound, mut middle, mut mass): (Option<I>, Option<I>, f64) = (None, None, 0.0);
        let join = |a: Option<I>, b: I| Some(a.map_or(b, |a| hull(a, b)));
        for (split, (lost, lost_noise, lost_middle)) in shares.splits.iter().flat_map(|s| ways.iter().map(move |w| (s, w))) {
            let left: Vec<(Over, I, f64)> = plan
                .block
                .axes
                .iter()
                .enumerate()
                .map(|(j, &k)| {
                    let held = split.first.iter().zip(&shares.ratios).filter_map(|(e, row)| Some(row[j].mul((*e)?)));
                    let start = (sw.f[k].sub(lost[k]), sub_o(sw.mid[k], lost[k].m), add_up(sw.noise[k], lost_noise[k]));
                    held.fold(start, |(f, mid, noise), x| (f.sub(x), sub_o(mid, x.m), add_up(noise, mul_up(ROUNDING, mag(x.v)))))
                })
                .collect();
            let own = split.first[plan.i].unwrap_or(Over::ZERO);
            let row = &split.p[plan.i];
            let tau = row.iter().zip(&left).fold(own, |x, (p, (f, ..))| x.add(f.mul(*p)));
            let at = row.iter().zip(&left).fold(own.m, |x, (p, (_, mid, _))| add_o(x, mul_o(*mid, p.m)));
            let noise = row.iter().zip(&left).fold(mul_up(ROUNDING, mag(tau.v)), |x, (p, (_, _, n))| add_up(x, mul_up(mag(p.v), *n)));
            let moved = row.iter().zip(&plan.block.axes).fold(0.0, |x, (p, &k)| add_up(x, mul_up(mag(p.v), sw.mass[k])));
            let through = row.iter().zip(&plan.block.axes).fold(0.0, |x, (p, &k)| add_up(x, mul_up(mag(p.v), by_mass[k])));
            let wide = |x: I| add_o(x, I::new(-noise, noise));
            bound = join(bound, wide(tau.bound(r)));
            if split.middle && *lost_middle {
                middle = join(middle, wide(at));
            }
            mass = mass.max(add_up(moved, through));
        }
        let bound = bound?;
        Some((bound, middle.unwrap_or(bound), mass))
    }

    #[allow(clippy::type_complexity)]
    fn losses_over(&self, loss: &Loss, sw: &Swept, over: &Ctx, at: &Ctx, r: f64) -> Option<(Vec<(Vec<Over>, Vec<f64>, bool)>, Vec<f64>)> {
        let nq = self.coords.len();
        let n = loss.sites.len();
        let need = |b: usize| sw.f[nq + b];
        let held: Vec<Over> =
            loss.sites
                .iter()
                .map(|s| {
                    let lin = &s.lin;
                    let sum = lin.per_need.iter().enumerate().fold(Over::ZERO, |x, (b, &c)| x.add(need(b).times(I::point(c))));
                    let band = lin.per_need.iter().zip(&lin.lift1).enumerate().fold(lin.lift0, |x, (b, (&c, &l))| {
                        add_up(add_up(x, mul_up(l, mag(need(b).v))), mul_up(c.abs(), add_up(sw.noise[nq + b], mul_up(ROUNDING, mag(need(b).v)))))
                    });
                    if band.is_finite() { Some(sum.within(band).narrow(r)) } else { None }
                })
                .collect::<Option<_>>()?;
        let rates: Vec<Over> = loss.sites.iter().map(|s| Some(read(&s.lin.input.rate, over, at)?.times(s.unit))).collect::<Option<_>>()?;
        let weights: Vec<Vec<(usize, Over)>> =
            loss.sites.iter().map(|s| s.lin.input.along.iter().map(|(k, d)| Some((*k, read(d, over, at)?.times(s.unit)))).collect::<Option<_>>()).collect::<Option<_>>()?;
        let mut by_mass = vec![0.0; nq];
        for (j, w) in weights.iter().enumerate() {
            let x = loss.reach[j].iter().enumerate().fold(0.0, |x, (b, &y)| add_up(x, mul_up(y, sw.mass[nq + b])));
            for &(k, w) in w {
                by_mass[k] = add_up(by_mass[k], mul_up(x, mag(w.v)));
            }
        }
        let mut out = Vec::new();
        for (on, inverse) in loss.ways.iter().enumerate() {
            let enters = |j: usize| on >> j & 1 == 1;
            let fed: Vec<Over> = (0..n).map(|j| if enters(j) { held[j].times(loss.sites[j].share) } else { Over::ZERO }).collect();
            let Some(inverse) = inverse else {
                return None;
            };
            let x: Vec<Over> = inverse.iter().map(|row| row.iter().zip(&fed).fold(Over::ZERO, |x, (g, b)| x.add(g.mul(*b))).narrow(r)).collect();
            let total = |j: usize| loss.sites[j].gain.iter().fold(held[j], |t, &(k, g)| t.add(x[k].times(g)));
            let may = |j: usize, read: &dyn Fn(Over) -> I| {
                let p = mul_o(read(total(j)), read(rates[j]));
                if enters(j) { p.lo < 0.0 } else { p.hi >= 0.0 }
            };
            if !(0..n).all(|j| may(j, &|v: Over| v.bound(r))) {
                continue;
            }
            let middle = (0..n).all(|j| may(j, &|v: Over| v.m));
            let (mut lost, mut noise) = (vec![Over::ZERO; nq], vec![0.0; nq]);
            for j in 0..n {
                for &(k, w) in &weights[j] {
                    let by = x[j].mul(w);
                    lost[k] = lost[k].add(by);
                    noise[k] = add_up(noise[k], mul_up(ROUNDING * (n + 1) as f64, mag(by.v)));
                }
            }
            out.push((lost.into_iter().map(|x| x.narrow(r)).collect(), noise, middle));
        }
        (!out.is_empty()).then_some((out, by_mass))
    }

    fn shares_over(&self, b: &Block, over: &Ctx, at: &Ctx, r: f64) -> Option<Shares> {
        let ratios: Vec<Vec<Over>> = b
            .drives
            .iter()
            .map(|&d| {
                let x = &self.actuators[d];
                let scale = if x.turn { RAD } else { I::point(1.0) };
                b.axes.iter().map(|&k| Some(read(&x.along[k], over, at)?.times(scale))).collect::<Option<Vec<Over>>>()
            })
            .collect::<Option<_>>()?;
        let n = b.axes.len();
        if b.drives.len() == n {
            let p = invert((0..n).map(|k| ratios.iter().map(|row| row[k]).collect()).collect(), r)?;
            return Some(Shares { splits: vec![Split { p, first: vec![None; n], middle: true }], ratios });
        }
        let kinds: Vec<Kind> = b
            .drives
            .iter()
            .map(|&d| {
                let x = &self.actuators[d];
                let lo = read(&x.lo, over, at)?;
                if x.held() {
                    return Some(Kind::Held(lo));
                }
                let w = read(&x.hi, over, at)?.sub(lo).times(I::point(0.5)).narrow(r);
                Some(if w.v.lo > 0.0 {
                    Kind::Apart(w)
                } else if w.v.hi < 0.0 {
                    Kind::Crossed
                } else {
                    Kind::Either(w, lo)
                })
            })
            .collect::<Option<_>>()?;
        let either: Vec<usize> = (0..kinds.len()).filter(|&i| matches!(kinds[i], Kind::Either(..))).collect();
        if either.len() > MEETING {
            return None;
        }
        let splits = (0..1usize << either.len())
            .map(|met| {
                let (mut first, mut weights, mut middle) = (vec![None; kinds.len()], vec![Over::ZERO; kinds.len()], true);
                for (i, kind) in kinds.iter().enumerate() {
                    match *kind {
                        Kind::Apart(w) => weights[i] = w,
                        Kind::Crossed => {}
                        Kind::Held(lo) => first[i] = Some(lo),
                        Kind::Either(w, lo) if met >> either.iter().position(|&j| j == i).expect("one that may meet") & 1 == 1 => {
                            first[i] = Some(lo);
                            middle &= w.m.lo <= 0.0 && 0.0 <= w.m.hi;
                        }
                        Kind::Either(w, _) => weights[i] = positive(w),
                    }
                }
                Some(Split { p: weighted(&ratios, &weights, r)?, first, middle })
            })
            .collect::<Option<_>>()?;
        Some(Shares { ratios, splits })
    }

    fn inside(&self, a: usize, plan: &Plan, e: I, tol: f64, c: &Ctx) -> bool {
        let apart = plan.limits.iter().all(|&b| self.actuators[b].held() || self.actuators[b].lo.over(c).hi <= self.actuators[b].hi.over(c).lo);
        let act = &self.actuators[a];
        let (lo, hi) = (super::eased(act.lo.over(c), tol).0, super::eased(act.hi.over(c), tol).1);
        apart && e.lo > lo && e.hi < hi
    }

    fn judge(&self, a: usize, tol: f64, plan: &Plan, step: (f64, f64)) -> Judged {
        let mid = span_mid(step);
        let fails = || self.point_effort(a, mid, tol).is_ok_and(|read| !read.holds);
        let Some((over, at, mass)) = self.effort_over(plan, step) else {
            return if fails() { Judged::Fails } else { Judged::Short };
        };
        let band = |x: I| add_o(x, I::new(-mass, mass));
        let (_, over_ctx, at_ctx) = self.step_frames(step);
        if self.inside(a, plan, band(over), tol, &over_ctx) {
            return Judged::Proven;
        }
        if fails() {
            return Judged::Fails;
        }
        if !self.inside(a, plan, band(at), tol, &at_ctx) {
            return Judged::Short;
        }
        Judged::Open
    }

    pub(crate) fn bound_steps(&self, a: usize, tol: f64, plan: &Plan, steps: &Steps) -> Bounded {
        use rayon::prelude::*;
        let roots: Vec<(f64, f64)> = steps.ends.windows(2).map(|w| (w[0], w[1])).filter(|s| !steps.unchecked.contains(s)).collect();
        let mut leaves: Vec<Vec<((f64, f64), Judged)>> = vec![Vec::new(); roots.len()];
        let mut todo: Vec<((f64, f64), usize)> = roots.iter().copied().zip(0..).collect();
        let (mut room, mut failed, mut halved) = (MAX_STEPS, false, 0);
        // Keep halving past a crossing: a claim with accuracy may still hold there (MAX_STEPS caps work).
        while !todo.is_empty() && !ink_kernel::stop::reached() {
            let judged: Vec<Judged> = todo.par_iter().map(|&(s, _)| self.judge(a, tol, plan, s)).collect();
            let mut next = Vec::new();
            for ((s, i), j) in todo.drain(..).zip(judged) {
                let m = span_mid(s);
                if j == Judged::Open && room > 0 && s.0 < m && m < s.1 {
                    next.extend([((s.0, m), i), ((m, s.1), i)]);
                    (room, halved) = (room - 1, halved + 1);
                } else {
                    failed |= j == Judged::Fails;
                    leaves[i].push((s, j));
                }
            }
            todo = next;
        }
        for (s, i) in todo {
            leaves[i].push((s, Judged::Open));
        }
        let mut ends = steps.ends.clone();
        let (mut unsettled, mut proven) = (Vec::new(), 0);
        for (&root, pieces) in roots.iter().zip(&leaves) {
            if pieces.iter().all(|p| p.1 == Judged::Proven) {
                ends.extend(pieces.iter().flat_map(|p| [p.0.0, p.0.1]));
                proven += pieces.len();
            } else if pieces.iter().any(|p| p.1 == Judged::Fails) {
                ends.extend(pieces.iter().flat_map(|p| [p.0.0, p.0.1]));
                for &(s, j) in pieces {
                    if j == Judged::Proven {
                        proven += 1;
                    } else if j != Judged::Fails {
                        unsettled.push(s);
                    }
                }
            } else {
                unsettled.push(root);
            }
        }
        ends.sort_by(f64::total_cmp);
        ends.dedup();
        // Only unsettled pieces inside a loose root, so `loose` matches windows of `ends`.
        let loose = unsettled.iter().copied().filter(|u| steps.loose.iter().any(|s| u.0 >= s.0 && u.1 <= s.1)).collect();
        Bounded { steps: Steps { ends, unchecked: steps.unchecked.clone(), loose, basis: steps.basis.clone() }, unsettled, proven, halved, failed }
    }

    #[cfg(test)]
    pub(crate) fn effort_bound(&self, a: usize, step: (f64, f64)) -> Result<(I, f64), String> {
        let plan = self.bounded(a)?;
        let (over, _, mass) = self.effort_over(&plan, step).ok_or("no bound over the step")?;
        Ok((over, mass))
    }
}

/// None where a pivot is under 1e-9 of the largest entry: drives::effort_split shares those directions.
fn invert(m: Vec<Vec<Over>>, r: f64) -> Option<Vec<Vec<Over>>> {
    let n = m.len();
    let least = |x: Over| {
        if x.v.lo > 0.0 {
            x.v.lo
        } else if x.v.hi < 0.0 {
            -x.v.hi
        } else {
            0.0
        }
    };
    let largest = m.iter().flatten().map(|x| mag(x.v)).fold(0.0, f64::max);
    let one = |i: usize, j: usize| Over::exact(I::point(if i == j { 1.0 } else { 0.0 }));
    let mut a: Vec<Vec<Over>> = m.into_iter().enumerate().map(|(i, row)| row.into_iter().chain((0..n).map(|j| one(i, j))).collect()).collect();
    for col in 0..n {
        let p = (col..n).max_by(|&x, &y| least(a[x][col]).total_cmp(&least(a[y][col])))?;
        if !(least(a[p][col]) > 1e-9 * largest) {
            return None;
        }
        a.swap(col, p);
        let pivot = a[col][col];
        for j in 0..2 * n {
            a[col][j] = if j == col { Over::exact(I::point(1.0)) } else { a[col][j].div(pivot).narrow(r) };
        }
        for row in (0..n).filter(|&x| x != col) {
            let k = a[row][col];
            if k.v == ZERO {
                continue;
            }
            for j in 0..2 * n {
                a[row][j] = if j == col { Over::ZERO } else { a[row][j].sub(k.mul(a[col][j])).narrow(r) };
            }
        }
    }
    Some(a.into_iter().map(|row| row[n..].to_vec()).collect())
}
