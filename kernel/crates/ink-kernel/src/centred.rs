use ink_core::V3;
use ink_core::eval::{Ctx, Inputs, MAX_INPUTS, eval_interval_grad_every, eval_interval_scope_every};
use ink_core::graph::{BinOp, UnOp};
use ink_core::interval::{self, G, I, add_o, add_up, mag, mul_o, mul_up, norm, sub_o, sum_up};
use ink_core::tape::{Op, Tape};

/// Halved first, so it cannot overflow (on an unbounded axis, a finite end, else 0); the reach is rounded
/// up as the centre may round to one end.
pub(crate) fn centre_reach(b: [I; 3]) -> (V3, V3) {
    let c: V3 = b.map(|x| {
        assert!(x.lo <= x.hi, "invalid interval: {}..{}", x.lo, x.hi);
        match (0.5 * x.lo + 0.5 * x.hi).clamp(x.lo, x.hi) {
            m if m.is_finite() => m,
            _ if x.lo.is_finite() => x.lo,
            _ if x.hi.is_finite() => x.hi,
            _ => 0.0,
        }
    });
    (c, std::array::from_fn(|k| (c[k] - b[k].lo).max(b[k].hi - c[k]).next_up()))
}

pub fn centred_lower_max(parts: &[(&Tape, f64)], ctx: &Ctx, b: [I; 3]) -> Option<f64> {
    centred_bound(parts, ctx, b, None, true, 0.0).map(|(lo, _)| lo)
}

pub fn centred_at_least(parts: &[(&Tape, f64)], ctx: &Ctx, b: [I; 3], level: f64) -> bool {
    centred_bound(parts, ctx, b, Some(level), true, 0.0).is_some_and(|(lo, _)| lo >= level)
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Settles {
    No,
    AtLeast,
    Covered,
}

pub fn centred_settles(tape: &Tape, ctx: &Ctx, b: [I; 3], tol: f64, bounded: bool) -> Settles {
    match centred_bound(&[(tape, 0.0)], ctx, b, Some(0.0), bounded, tol) {
        Some((lo, _)) if !ink_core::sign::inside(lo) => Settles::AtLeast,
        Some((_, true)) => Settles::Covered,
        _ => Settles::No,
    }
}

const MAX_TERMS: usize = 16;

const MAX_CHOICES: usize = 4;

/// Counted without wrapping: 16 choices of 16 make 2^64 ways, which would wrap to none.
fn ways(members: impl IntoIterator<Item = usize>) -> Option<usize> {
    members.into_iter().try_fold(1usize, usize::checked_mul).filter(|w| (1..=MAX_CHOICES).contains(w))
}

fn centred_bound(parts: &[(&Tape, f64)], ctx: &Ctx, b: [I; 3], enough: Option<f64>, bound: bool, tol: f64) -> Option<(f64, bool)> {
    if parts.iter().any(|&(tape, _)| tape.ssa.is_empty()) {
        return None;
    }
    let plain = parts.iter().map(|&(tape, _)| max_terms(tape, &[], false, false, false, I::point(0.0)).map(|(t, ..)| t.len())).sum::<Option<usize>>();
    if plain.is_none_or(|n| n > MAX_TERMS) {
        return None;
    }
    let (mid, hw) = centre_reach(b);
    let c = mid.map(I::point);
    let at_cs: Vec<Vec<interval::G>> = parts.iter().map(|&(tape, _)| eval_interval_grad_every(tape, ctx, c)).collect();
    let centre = parts.iter().zip(&at_cs).map(|(&(_, s), g)| (g[g.len() - 1].v.hi - s).next_up()).fold(f64::NEG_INFINITY, f64::max);
    let bound = bound && enough.is_none_or(|level| centre >= level);
    let cover = tol > 0.0
        && enough.is_some_and(|level| {
            let slope = at_cs.iter().map(|g| interval::norm(g[g.len() - 1].d.map(interval::mag))).fold(0.0, f64::max);
            !(level - centre > 2.0 * tol * slope)
        });
    if !bound && !cover {
        return Some((f64::NEG_INFINITY, false));
    }
    let inputs = Inputs::of(parts.iter().map(|&(tape, _)| tape), ctx);
    let hu = inputs.half_widths(ctx);
    let mut evals = Vec::with_capacity(parts.len());
    for (&(tape, s), mut at_c) in parts.iter().zip(at_cs) {
        let over = eval_interval_grad_every(tape, ctx, b);
        let scoped = (!inputs.is_empty()).then(|| eval_interval_scope_every(tape, ctx, &inputs, c, true));
        if let Some(sc) = &scoped {
            for (g, v) in at_c.iter_mut().zip(&sc.v) {
                g.v = *v;
            }
        }
        evals.push((tape, s, at_c, over, scoped));
    }
    let n = inputs.len();
    let as_g = |t: &[Term], k: usize| -> Vec<TermBounds> {
        let (_, s, at_c, over, scoped) = &evals[k];
        t.iter()
            .map(|tm| {
                let signed = |v: I, neg: bool| if neg { I::new(-v.hi, -v.lo) } else { v };
                let term = |g: &interval::G| {
                    let (v, d) = if tm.neg { (signed(g.v, true), g.d.map(|x| signed(x, true))) } else { (g.v, g.d) };
                    interval::G { v: add_o(v, tm.shift), d, l: g.l, s2: None, m: interval::NO_GRAM }
                };
                let inputs = scoped.as_ref().filter(|sc| tm.by.is_some() && !sc.d.is_empty()).map(|sc| {
                    let (mut m, mut r) = (add_o(signed(sc.m[tm.i], tm.neg), I::point(-s)), [I::point(0.0); MAX_INPUTS]);
                    for (j, r) in r.iter_mut().enumerate().take(n) {
                        *r = signed(sc.rate(tm.i, n, j), tm.neg);
                    }
                    for &(k, neg) in tm.by.as_ref().map_or(&[][..], |b| b.as_slice()) {
                        m = add_o(m, signed(sc.m[k as usize], neg));
                        for (j, r) in r.iter_mut().enumerate().take(n) {
                            *r = add_o(*r, signed(sc.rate(k as usize, n, j), neg));
                        }
                    }
                    Box::new((m, r))
                });
                TermBounds { at_c: term(&at_c[tm.i]), over: term(&over[tm.i]), inputs, same: Same::of(k, tm) }
            })
            .collect()
    };
    let collect = |flat: bool, choose: bool| {
        let (mut terms, mut choices, mut split) = (Vec::new(), Vec::new(), Vec::new());
        for (k, (tape, s, _, over, _)) in evals.iter().enumerate() {
            let (t, c, sp) = max_terms(tape, over, flat, choose, !inputs.is_empty(), I::point(-s))?;
            terms.extend(as_g(&t, k));
            choices.extend(c.into_iter().map(|alts| alts.into_iter().map(|a| as_g(&a, k)).collect::<Vec<_>>()));
            split.extend(sp.iter().map(|tm| Same::of(k, tm)));
        }
        let largest = terms.len() + choices.iter().map(|a: &Vec<Vec<_>>| a.iter().map(Vec::len).max().unwrap_or(0)).sum::<usize>();
        (largest <= MAX_TERMS && ways(choices.iter().map(Vec::len)).is_some()).then_some((terms, choices, split))
    };
    let (terms, choices, split) = collect(true, true).or_else(|| collect(true, false)).or_else(|| collect(false, false))?;
    if terms.is_empty() && choices.is_empty() {
        return None;
    }
    let level = enough.unwrap_or(0.0);
    let enough = enough.unwrap_or(f64::INFINITY);
    let pairs = |t: &[TermBounds]| {
        let mut best = f64::NEG_INFINITY;
        for (k, a) in t.iter().enumerate() {
            best = best.max(term_lower(a.at_c, a.over, hw));
            for x in &split {
                best = best.max(a.same.opposed(x));
            }
            for b in &t[k + 1..] {
                if best >= enough {
                    return best;
                }
                best = best.max(a.same.opposed(&b.same));
                best = best.max(max_lower_centred_paired(a.at_c, b.at_c, a.over, b.over, hw));
                // On an unbounded axis, independent rounding of a common slope cannot show opposite faces cancel.
                let (x, y) = (&a.same, &b.same);
                if best < enough
                    && hw.contains(&f64::INFINITY)
                    && x.part != y.part
                    && x.neg != y.neg
                    && x.opposite_shifts(y) > best
                    && parts[x.part].0.axes_read(x.i) != 0
                    && parts[x.part].0.cone(x.i).same(&parts[y.part].0.cone(y.i))
                {
                    best = best.max(x.opposite_shifts(y));
                }
                if let (Some(x), Some(y)) = (&a.inputs, &b.inputs) {
                    best = best.max(max_lower_centred_inputs((x.0, &x.1[..n]), (y.0, &y.1[..n]), &a.over, &b.over, hw, &hu[..n]));
                }
            }
        }
        best
    };
    // max(T, min(u, v)) = min(max(T, u), max(T, v)): the least over every way through the choices.
    let mut worst = if bound { f64::INFINITY } else { f64::NEG_INFINITY };
    for w in (0..ways(choices.iter().map(Vec::len))?).filter(|_| bound) {
        let mut t = terms.clone();
        let mut rest = w;
        for c in &choices {
            t.extend_from_slice(&c[rest % c.len()]);
            rest /= c.len();
        }
        worst = worst.min(pairs(&t));
        if worst < enough && enough.is_finite() {
            break;
        }
    }
    if worst >= enough || !cover {
        return Some((worst, false));
    }
    let plain = match choices.is_empty() {
        true => terms,
        false => collect(true, false).or_else(|| collect(false, false)).map_or_else(Vec::new, |(t, ..)| t),
    };
    let half: [f64; 3] = b.map(|x| (0.5 * (x.hi - x.lo)).next_down());
    let covers = plain.iter().enumerate().any(|(k, a)| plain[k + 1..].iter().any(|c| facing_cover(a, c, hw, half, level, tol)));
    Some((worst, covers))
}

fn facing_cover(a: &TermBounds, c: &TermBounds, hw: [f64; 3], half: [f64; 3], level: f64, tol: f64) -> bool {
    let exact = a.same.opposed(&c.same);
    let (lower, l) = match exact > f64::NEG_INFINITY {
        true => (exact, 0.5),
        false => max_lower_centred_paired_weighted(a.at_c, c.at_c, a.over, c.over, hw),
    };
    let gap = (level - lower).next_up();
    if !(gap > 0.0 && gap.is_finite() && l > 0.0 && l < 1.0) {
        return false;
    }
    // Rounded up; a product that rounds to 0 or below (subnormal) bounds no distance.
    let reach = |w: f64, slope: f64| {
        let d = (w * slope).next_down().next_down();
        if d > 0.0 { (gap / d).next_up() } else { f64::INFINITY }
    };
    (0..3).any(|k| {
        [(a, c, l), (c, a, 1.0 - l)].into_iter().any(|(up, down, w)| {
            let (rise, fall) = (up.over.d[k].lo, -down.over.d[k].hi);
            rise > 0.0 && fall > 0.0 && {
                let most = tol.min(half[k]);
                reach(w, rise) <= most && reach(1.0 - w, fall) <= most
            }
        })
    })
}

#[derive(Clone)]
struct TermBounds {
    at_c: interval::G,
    over: interval::G,
    inputs: Option<Box<(I, [I; MAX_INPUTS])>>,
    same: Same,
}

#[derive(Clone, Copy)]
struct Same {
    part: usize,
    i: usize,
    neg: bool,
    shift: I,
}

impl Same {
    fn of(part: usize, tm: &Term) -> Same {
        Same { part, i: tm.i, neg: tm.neg, shift: tm.shift }
    }

    fn opposed(&self, o: &Same) -> f64 {
        if !(self.part == o.part && self.i == o.i && self.neg != o.neg) {
            return f64::NEG_INFINITY;
        }
        self.opposite_shifts(o)
    }

    fn opposite_shifts(&self, o: &Same) -> f64 {
        // Halving is exact but for a subnormal sum.
        let (sum, half) = (add_o(self.shift, o.shift).lo, 0.5 * add_o(self.shift, o.shift).lo);
        if 2.0 * half == sum { half } else { half.next_down() }
    }
}

const SHIFTS: usize = 4;

#[derive(Clone, Copy)]
struct Term {
    i: usize,
    neg: bool,
    shift: I,
    by: Option<Shifts>,
}

#[derive(Clone, Copy)]
struct Shifts {
    at: [(u32, bool); SHIFTS],
    n: u8,
}

impl Shifts {
    const NONE: Shifts = Shifts { at: [(0, false); SHIFTS], n: 0 };

    fn with(mut self, x: (u32, bool)) -> Option<Shifts> {
        let n = self.n as usize;
        (n < SHIFTS).then(|| {
            self.at[n] = x;
            self.n += 1;
            self
        })
    }

    fn as_slice(&self) -> &[(u32, bool)] {
        &self.at[..self.n as usize]
    }
}

impl Term {
    fn then(&self, i: usize, neg: bool, shift: I, add: Option<(u32, bool)>) -> Term {
        let by = match add {
            None => self.by,
            Some(x) => self.by.and_then(|b| b.with(x)),
        };
        Term { i, neg, shift, by }
    }
}

fn max_terms(tape: &Tape, over: &[interval::G], flat: bool, choose: bool, by: bool, shift: I) -> Option<(Vec<Term>, Vec<Vec<Vec<Term>>>, Vec<Term>)> {
    let Some(root) = tape.ssa.len().checked_sub(1) else { return Some((Vec::new(), Vec::new(), Vec::new())) };
    let (mut choices, mut split) = (Vec::new(), Vec::new());
    let start = Term { i: root, neg: false, shift, by: by.then_some(Shifts::NONE) };
    let terms = terms_from(tape, over, flat, start, choose.then_some(&mut choices), &mut split)?;
    Some((terms, choices, split))
}

fn terms_from(tape: &Tape, over: &[interval::G], flat: bool, start: Term, mut choices: Option<&mut Vec<Vec<Vec<Term>>>>, split: &mut Vec<Term>) -> Option<Vec<Term>> {
    let ssa = &tape.ssa;
    let untag = |mut j: usize| {
        while let Op::Tag(_) = ssa[j].op {
            j = ssa[j].a as usize;
        }
        j
    };
    let level = |j: usize| over[j].l == 0.0 && over[j].d.iter().all(|x| x.lo == 0.0 && x.hi == 0.0);
    let signed = |v: I, neg: bool| if neg { I::new(-v.hi, -v.lo) } else { v };
    let splits = |op: Op, neg: bool| match op {
        Op::Bin(BinOp::Max | BinOp::Emax) => !neg,
        Op::Bin(BinOp::Min) => neg && flat,
        _ => false,
    };
    let chooses = |op: Op, neg: bool| {
        flat && match op {
            Op::Bin(BinOp::Min) => !neg,
            Op::Bin(BinOp::Max) => neg,
            _ => false,
        }
    };
    let mut terms = Vec::new();
    let mut stack = vec![start];
    while let Some(tm) = stack.pop() {
        let (i, neg, s) = (tm.i, tm.neg, tm.shift);
        let ins = &ssa[i];
        let (a, b) = (ins.a as usize, ins.b as usize);
        match ins.op {
            Op::Tag(_) => stack.push(tm.then(a, neg, s, None)),
            op if splits(op, neg) => {
                split.push(tm);
                stack.extend([tm.then(a, neg, s, None), tm.then(b, neg, s, None)]);
            }
            Op::Un(UnOp::Neg) if flat => stack.push(tm.then(a, !neg, s, None)),
            Op::Bin(BinOp::Add) if flat && level(b) => stack.push(tm.then(a, neg, add_o(s, signed(over[b].v, neg)), Some((b as u32, neg)))),
            Op::Bin(BinOp::Add) if flat && level(a) => stack.push(tm.then(b, neg, add_o(s, signed(over[a].v, neg)), Some((a as u32, neg)))),
            Op::Bin(BinOp::Sub) if flat && level(b) => stack.push(tm.then(a, neg, sub_o(s, signed(over[b].v, neg)), Some((b as u32, !neg)))),
            Op::Bin(BinOp::Sub) if flat && level(a) => stack.push(tm.then(b, !neg, add_o(s, signed(over[a].v, neg)), Some((a as u32, neg)))),
            Op::Lipschitz => {
                terms.push(tm);
                let a = untag(a);
                if matches!(ssa[a].op, Op::Lipschitz) || splits(ssa[a].op, neg) {
                    stack.push(tm.then(a, neg, s, None));
                }
            }
            op if chooses(op, neg) && choices.is_some() => {
                let (mut members, mut more) = (Vec::new(), vec![a, b]);
                while let Some(j) = more.pop() {
                    let j = untag(j);
                    if matches!((ssa[j].op, op), (Op::Bin(x), Op::Bin(y)) if x == y) {
                        more.extend([ssa[j].a as usize, ssa[j].b as usize]);
                    } else {
                        members.push(j);
                        if members.len() > MAX_CHOICES {
                            return None;
                        }
                    }
                }
                let alts = members.into_iter().map(|m| terms_from(tape, over, flat, tm.then(m, neg, s, None), None, &mut Vec::new())).collect::<Option<_>>()?;
                let choices = choices.as_deref_mut().expect("checked");
                choices.push(alts);
                ways(choices.iter().map(Vec::len))?;
            }
            _ => terms.push(tm),
        }
        if terms.len() > MAX_TERMS {
            return None;
        }
    }
    Some(terms)
}

/// max(a, b) >= l a + (1 - l) b for any l in [0, 1], bounded to first order by the mean value theorem.
pub fn max_lower_centred_paired(ac: G, bc: G, a: G, b: G, hw: [f64; 3]) -> f64 {
    max_lower_centred_paired_weighted(ac, bc, a, b, hw).0
}

pub fn max_lower_centred_paired_weighted(ac: G, bc: G, a: G, b: G, hw: [f64; 3]) -> (f64, f64) {
    let l = pair_weight(&a, &b);
    let v = pair_lower(ac, bc, a, b, hw, l);
    (if v.is_nan() { f64::NEG_INFINITY } else { v }, 1.0 - (1.0 - l))
}

pub fn max_lower_centred_inputs(am: (I, &[I]), bm: (I, &[I]), a: &G, b: &G, hw: [f64; 3], hu: &[f64]) -> f64 {
    let l = pair_weight(a, b);
    // Weights that sum to exactly 1: 1 - (1 - l) is exact (Sterbenz).
    let m = 1.0 - l;
    let (li, mi) = (I::point(1.0 - m), I::point(m));
    let comb = |x: I, y: I| add_o(mul_o(li, x), mul_o(mi, y));
    let space = sum_up((0..3).map(|k| spread(mag(comb(a.d[k], b.d[k])), hw[k])));
    let inputs = sum_up((0..hu.len()).map(|j| spread(mag(comb(am.1[j], bm.1[j])), hu[j])));
    let v = (comb(am.0, bm.0).lo - add_up(space, inputs)).next_down();
    if v.is_nan() { f64::NEG_INFINITY } else { v }
}

/// Halved before the sum and divided by the largest, so 1e308 slopes give a finite weight.
fn pair_weight(a: &G, b: &G) -> f64 {
    let mid = |g: &G| g.d.map(|x| x.mid());
    let (ga, gb) = (mid(a), mid(b));
    let s = ga.iter().chain(&gb).fold(0.0f64, |m, v| m.max(v.abs()));
    if !(s > 0.0 && s.is_finite()) {
        return 0.5;
    }
    let (ga, gb) = (ga.map(|v| v / s), gb.map(|v| v / s));
    let diff: Vec<f64> = (0..3).map(|k| ga[k] - gb[k]).collect();
    let dd: f64 = diff.iter().map(|x| x * x).sum();
    if dd > 0.0 { (-(0..3).map(|k| diff[k] * gb[k]).sum::<f64>() / dd).clamp(0.0, 1.0) } else { 0.5 }
}

fn pair_lower(ac: G, bc: G, a: G, b: G, hw: [f64; 3], l: f64) -> f64 {
    // Weights that sum to exactly 1: 1 - (1 - l) is exact (Sterbenz).
    let m = 1.0 - l;
    let (li, mi) = (I::point(1.0 - m), I::point(m));
    let comb = |x: I, y: I| add_o(mul_o(li, x), mul_o(mi, y));
    let spread = sum_up((0..3).map(|k| spread(mag(comb(a.d[k], b.d[k])), hw[k])));
    (comb(ac.v, bc.v).lo - spread).next_down()
}

fn spread(slope: f64, half: f64) -> f64 {
    if slope == 0.0 { 0.0 } else { mul_up(slope, half) }
}

pub fn term_lower(ac: G, a: G, hw: [f64; 3]) -> f64 {
    let by_partials = sum_up((0..3).map(|k| spread(mag(a.d[k]), hw[k])));
    let by_scalar = spread(a.l, norm(hw));
    let v = (ac.v.lo - by_partials.min(by_scalar)).next_down();
    if v.is_nan() { f64::NEG_INFINITY } else { v }
}

#[cfg(test)]
mod tests {
    use super::*;
    use ink_core::eval::ParamSpans;
    use ink_core::graph::{Graph, Var, bin_f64, un_f64};
    use ink_core::interval::NO_GRAM;

    #[test]
    fn every_kept_value_of_a_fork_bounds_both_sides() {
        let mut cases = Vec::new();
        for jump in [0, 1] {
            let mut g = Graph::new();
            let (p, m1) = (g.var(Var::Param(0)), g.constant(-1.0));
            let a = if jump == 0 { g.bin(BinOp::Atan2, p, m1) } else { g.un(UnOp::Floor, p) };
            let s = g.un(UnOp::Sin, a);
            let f = g.bin(BinOp::Max, a, s);
            cases.push(Tape::new(&g, f));
        }
        let mut g = Graph::new();
        let (p, m1, half, x) = (g.var(Var::Param(0)), g.constant(-1.0), g.constant(0.5), g.var(Var::X));
        let a = g.bin(BinOp::Atan2, p, m1);
        let h = g.bin(BinOp::Mul, half, a);
        let s = g.un(UnOp::Sin, h);
        let f = g.bin(BinOp::Max, s, x);
        cases.push(Tape::new(&g, f));
        let ctx = Ctx { p_spans: ParamSpans::new([(0, (-0.1, 0.1))]), ..Ctx::new(0.0, vec![0.0]) };
        let inputs = Inputs { t: false, params: vec![0] };
        let b = [I::point(-5.0); 3];
        for tape in &cases {
            let sc = eval_interval_scope_every(tape, &ctx, &inputs, b, false);
            let lower = centred_lower_max(&[(tape, 0.0)], &ctx, b).unwrap_or(f64::NEG_INFINITY);
            for k in 0..=20 {
                let p = -0.1 + 0.01 * k as f64;
                let mut v = vec![0.0f64; tape.ssa.len()];
                for (n, ins) in tape.ssa.iter().enumerate() {
                    v[n] = match ins.op {
                        Op::Const(c) => c,
                        Op::Var(Var::Param(_)) => p,
                        Op::Var(_) => -5.0,
                        Op::Un(op) => un_f64(op, v[ins.a as usize]),
                        Op::Bin(op) => bin_f64(op, v[ins.a as usize], v[ins.b as usize]),
                        _ => unreachable!(),
                    };
                }
                for (n, &x) in v.iter().enumerate() {
                    assert!(sc.v[n].contains(x), "value {n} ({:?}) at p {p} = {x} outside {:?}", tape.ssa[n].op, sc.v[n]);
                }
                assert!(lower <= v[v.len() - 1], "centred lower {lower} above the field {} at p {p}", v[v.len() - 1]);
            }
        }
    }

    #[test]
    fn opposite_flat_faces_bound_their_max_over_unbounded_boxes() {
        let z = |s: f64| G { v: I::ENTIRE, d: [I::point(0.0), I::point(0.0), I::point(s)], l: 1.0, s2: None, m: NO_GRAM };
        let at = |v: f64, g: G| G { v: I::point(v), ..g };
        let hw = [f64::INFINITY; 3];
        let (a, b) = (z(1.0), z(-1.0));
        let lo = max_lower_centred_paired(at(-1.0, a), at(1.04, b), a, b, hw);
        assert!(lo > 0.0199 && lo <= 0.5 * 1.04 - 0.5, "{lo}");
        let b2 = z(-1.0 - f64::EPSILON);
        assert_eq!(max_lower_centred_paired(at(-1.0, a), at(1.04, b2), a, b2, hw), f64::NEG_INFINITY);
        let w = G { d: [I::point(0.0), I::point(0.0), I::new(0.9, 1.0)], ..a };
        assert_eq!(max_lower_centred_paired(at(-1.0, w), at(1.04, b), w, b, hw), f64::NEG_INFINITY);
        assert_eq!(term_lower(at(1.0, a), a, hw), f64::NEG_INFINITY);
        let flat = z(0.0);
        assert_eq!(term_lower(at(1.0, flat), G { l: 0.0, ..flat }, hw), 1.0f64.next_down());
    }

    #[test]
    fn pair_bounds_hold_their_strength_at_the_ends_of_the_range() {
        let z = |s: f64| G { v: I::ENTIRE, d: [I::point(0.0), I::point(0.0), I::point(s)], l: s.abs(), s2: None, m: NO_GRAM };
        let at = |v: f64, g: G| G { v: I::point(v), ..g };
        for (s, t) in [(1e308, -1e308), (1.5e308, -1e308), (5e-324, -5e-324), (1e-300, -3e-300)] {
            let (a, b) = (z(s), z(t));
            assert!((0.0..=1.0).contains(&pair_weight(&a, &b)));
            let lo = max_lower_centred_paired(at(1.0, a), at(1.0, b), a, b, [1.0; 3]);
            let want = if s == -t { 1.0f64.next_down() } else { f64::NEG_INFINITY };
            assert!(lo >= want && lo < 1.0, "{s}, {t}: {lo}");
        }
        assert_eq!(pair_weight(&z(1e308), &z(-1e308)), 0.5);
        assert_eq!(I::new(1e308, 1.5e308).mid(), 1.25e308);
        assert_eq!(I::new(5e-324, 5e-324).mid(), 5e-324);
    }
}
