use super::cases::moment;
use super::context::{Ctx, Inputs, MAX_INPUTS, fixed, input_at, rated};
use super::fork::{Fork, Gap, PAIRED, forked_live, same_branches};
use super::gradient::Slopes;
use super::join;
use super::promise::Frames;
use super::range::{eval_interval, interval_ins};
use crate::graph::{BinOp, UnOp, Var};
use crate::interval::{self, I, sub_o};
use crate::tape::{Op, Tape};

/// Where a param is read twice (a box placed at a / 2), plain bounds blur the
/// value by its whole band; here by its rate, exactly 0 for that face.
pub fn eval_interval_scope(tape: &Tape, ctx: &Ctx, b: [I; 3], choices: Option<&mut [u8]>) -> I {
    let inputs = Inputs::of([tape], ctx);
    if inputs.is_empty() {
        return eval_interval(tape, ctx, b, choices);
    }
    scope_run(tape, false, ctx, &inputs, b, choices, false, true).v[tape.out_slot()]
}

/// Halving an input at least halves its share, so a search halves the largest.
pub fn eval_interval_scope_blur(tape: &Tape, ctx: &Ctx, b: [I; 3], mut choices: Option<&mut [u8]>) -> (I, Vec<(Var, f64)>) {
    let read = Inputs::read([tape], ctx);
    if read.is_empty() {
        return (eval_interval(tape, ctx, b, choices), Vec::new());
    }
    let (mut v, mut blur) = (I::ENTIRE, Vec::with_capacity(read.len()));
    for inputs in read.passes() {
        let sc = scope_run(tape, false, ctx, &inputs, b, choices.take(), true, true);
        let (o, n, hw) = (tape.out_slot(), inputs.len(), inputs.half_widths(ctx));
        v = interval::meet(v, sc.v[o]);
        let axes = inputs.t.then_some(Var::T).into_iter().chain(inputs.params.iter().map(|&k| Var::Param(k)));
        blur.extend(axes.enumerate().map(|(j, x)| {
            let r = interval::mag(sc.d[o * n + j]);
            (x, interval::add_up(if r == 0.0 { 0.0 } else { interval::mul_up(r, hw[j]) }, sc.j[o]))
        }));
    }
    (v, blur)
}

pub fn eval_interval_rates(tape: &Tape, ctx: &Ctx, b: [I; 3], inputs: &Inputs) -> (I, Vec<I>) {
    let (v, d, j) = eval_interval_rates_jump(tape, ctx, b, inputs);
    (v, if j > 0.0 { vec![I::ENTIRE; d.len()] } else { d })
}

/// False includes unproved cases.
pub fn continuous_in_time(tape: &Tape, ctx: &Ctx, _b: [I; 3], span: (f64, f64)) -> bool {
    join::continuous(tape, ctx, span).is_some()
}

pub fn eval_interval_rates_jump(tape: &Tape, ctx: &Ctx, b: [I; 3], inputs: &Inputs) -> (I, Vec<I>, f64) {
    assert!(inputs.len() <= MAX_INPUTS, "at most MAX_INPUTS rates at once");
    if inputs.is_empty() {
        return (eval_interval(tape, ctx, b, None), Vec::new(), 0.0);
    }
    let sc = scope_run(tape, false, ctx, inputs, b, None, true, true);
    let (o, n) = (tape.out_slot(), inputs.len());
    (sc.v[o], sc.d[o * n..(o + 1) * n].to_vec(), sc.j[o])
}

/// One run, every jump bounded across, costs the tape's length, where nested
/// forks double apiece: rates are unbounded where only a fork bounds them.
pub fn eval_interval_rates_across(tape: &Tape, ctx: &Ctx, b: [I; 3], inputs: &Inputs) -> (I, Vec<I>) {
    assert!(inputs.len() <= MAX_INPUTS, "at most MAX_INPUTS rates at once");
    let sc = scope_run(tape, false, ctx, inputs, b, None, true, false);
    let (o, n) = (tape.out_slot(), inputs.len());
    (sc.v[o], if sc.j[o] > 0.0 { vec![I::ENTIRE; n] } else { sc.d[o * n..(o + 1) * n].to_vec() })
}

/// Each value's bound is also the mean value form in the inputs u: its bound at
/// their centre c plus, per input, its rate over the whole scope (a convex box, so
/// it holds on the segment from c) times (u_j - c_j), met with its plain bound.
/// Rates are unbounded wherever the value may jump or its slope is infinite, as
/// the mean value theorem needs. A jump straddled once forks; where the inputs
/// move its seam the value may jump by the sides' difference there, carried like
/// a rate along one more input (Scoped::j).
#[allow(clippy::too_many_arguments)]
fn scope_run(tape: &Tape, every: bool, ctx: &Ctx, inputs: &Inputs, b: [I; 3], choices: Option<&mut [u8]>, rates: bool, fork: bool) -> Scoped {
    match inputs.len() {
        0 | 1 => scope_run_n::<1>(tape, every, ctx, inputs, b, choices, rates, fork),
        2 => scope_run_n::<2>(tape, every, ctx, inputs, b, choices, rates, fork),
        3 | 4 => scope_run_n::<4>(tape, every, ctx, inputs, b, choices, rates, fork),
        _ => scope_run_n::<MAX_INPUTS>(tape, every, ctx, inputs, b, choices, rates, fork),
    }
}

/// The value moves from the centre by at most its rates times how far each input
/// moves, plus its jump `j`.
pub struct Scoped {
    pub v: Vec<I>,
    pub m: Vec<I>,
    pub d: Vec<I>,
    pub j: Vec<f64>,
}

impl Scoped {
    /// ENTIRE where it may jump: rates bound each side's slope, not a jump between.
    pub fn rate(&self, o: usize, n: usize, k: usize) -> I {
        if self.j[o] > 0.0 { I::ENTIRE } else { self.d[o * n + k] }
    }
}

pub fn eval_interval_scope_every(tape: &Tape, ctx: &Ctx, inputs: &Inputs, b: [I; 3], rates: bool) -> Scoped {
    scope_run(tape, true, ctx, inputs, b, None, rates, true)
}

fn chained<const N: usize>(tape: &Tape, ctx: &Ctx, inputs: &Inputs) -> Vec<(u32, I, [I; N])> {
    let mut out = Vec::new();
    let mut done: Vec<*const ()> = Vec::new();
    for ins in &tape.ssa {
        let Op::Var(Var::Param(k)) = ins.op else { continue };
        let Some(d) = ctx.p_spans.chained(k).filter(|d| d.owns().iter().all(|&u| inputs.axis(Var::Param(u)).is_none())) else { continue };
        let id = std::sync::Arc::as_ptr(d) as *const ();
        if done.contains(&id) {
            continue;
        }
        done.push(id);
        let Some(axes) = d.reads().iter().map(|&r| inputs.axis(Var::Param(r))).collect::<Option<Vec<usize>>>() else { continue };
        let Some(bounds) = rated(d.as_ref(), ctx) else { continue };
        for (&u, (m, rates)) in d.owns().iter().zip(bounds) {
            let mut du = [I::point(0.0); N];
            for (&a, r) in axes.iter().zip(rates) {
                du[a] = r;
            }
            out.push((u, m, du));
        }
    }
    out
}

#[allow(clippy::too_many_arguments)]
fn scope_run_n<const N: usize>(tape: &Tape, every: bool, ctx: &Ctx, inputs: &Inputs, b: [I; 3], choices: Option<&mut [u8]>, rates: bool, fork: bool) -> Scoped {
    let (code, n) = if every { (&tape.ssa[..], tape.ssa.len()) } else { (&tape.code[..], tape.nslots) };
    let mut own;
    let ch: &mut [u8] = match choices {
        Some(c) => c,
        None => {
            own = vec![crate::tape::BOTH; code.len()];
            &mut own
        }
    };
    let zero = I::point(0.0);
    let mut run = Scope::<N> {
        tape,
        code,
        ctx,
        mid: inputs.centre(ctx),
        inputs,
        hw: inputs.half_widths(ctx),
        b,
        v: vec![zero; n],
        m: vec![zero; n],
        d: vec![None; n],
        j: vec![0.0; n],
        g: Vec::new(),
        pairs: Vec::new(),
        slopes: Slopes::of(tape, n),
        every,
        fv: Frames::default(),
        next_gap: None,
        fm: Frames::default(),
        chain: chained(tape, ctx, inputs),
    };
    if fork {
        forked_live(tape, &mut run, Some(ch));
    } else {
        (0..code.len()).for_each(|i| _ = run.step(i, Some(ch)));
    }
    let k = inputs.len();
    let mut flat = Vec::with_capacity(if rates { n * k } else { 0 });
    if rates {
        for x in &run.d {
            flat.extend_from_slice(&x.unwrap_or([zero; N])[..k]);
        }
    }
    Scoped { v: run.v, m: run.m, d: flat, j: run.j }
}

struct Pair {
    i: usize,
    r: usize,
    moving: bool,
    second: bool,
    first: Vec<Option<I>>,
    /// Where one jumps at the seam, the derivative has the jump's impulse.
    impulse: Vec<usize>,
    seam: Option<f64>,
    same: Option<std::sync::Arc<[bool]>>,
    gap: Gap,
}

impl Pair {
    fn record_first(&mut self, i: usize, v: I) {
        let f = &mut self.first[i - self.i];
        *f = Some(f.map_or(v, |f| interval::hull(f, v)));
    }
}

struct Scope<'a, const N: usize> {
    tape: &'a Tape,
    code: &'a [crate::tape::Ins],
    ctx: &'a Ctx,
    /// Ranged params that are not inputs stay ranged: the centre's value must hold
    /// for every value of them.
    mid: Ctx,
    inputs: &'a Inputs,
    hw: [f64; MAX_INPUTS],
    b: [I; 3],
    v: Vec<I>,
    m: Vec<I>,
    d: Vec<Option<[I; N]>>,
    j: Vec<f64>,
    g: Vec<[Option<Gap>; PAIRED]>,
    pairs: Vec<Pair>,
    slopes: Option<Slopes>,
    every: bool,
    fv: Frames,
    next_gap: Option<Gap>,
    fm: Frames,
    chain: Vec<(u32, I, [I; N])>,
}

fn reach<const N: usize>(du: &[I; N], hw: &[f64; MAX_INPUTS], k: usize) -> f64 {
    (0..k).fold(0.0, |e, j| {
        let r = interval::mag(du[j]);
        if r == 0.0 { e } else { interval::add_up(e, interval::mul_up(r, hw[j])) }
    })
}

fn around(over: I, m: I, e: f64) -> I {
    interval::meet(over, I::new((m.lo - e).next_down(), (m.hi + e).next_up()))
}

fn off_turns(x: I) -> I {
    use std::f64::consts::TAU;
    let k = (x.mid() / TAU).round();
    if k == 0.0 || !k.is_finite() {
        return x;
    }
    interval::sub_o(x, interval::mul_o(I::point(k), I::new(TAU, TAU.next_up())))
}

type ScopeSlot<const N: usize> = (I, I, Option<[I; N]>, f64, Option<interval::G>, [Option<Gap>; PAIRED]);

impl<const N: usize> Scope<'_, N> {
    fn rule<const M: usize>(&self, i: usize, over: I, choice: u8, d: impl Fn(usize) -> [I; M], t: Option<usize>) -> Option<[I; M]> {
        let (tape, ins, v) = (self.tape, &self.code[i], &self.v);
        let (a, bb, c) = (ins.a as usize, ins.b as usize, ins.c as usize);
        match ins.op {
            Op::Un(op) => interval::d_un(op, v[a], over, d(a)),
            Op::Bin(op) => interval::d_bin(op, v[a], v[bb], over, choice, d(a), d(bb)),
            Op::Select => interval::d_select(choice, same_branches(tape, i), d(bb), d(c)),
            // Where b may jump along t, so may its derivative a, by the jump's impulse,
            // whatever a's formula.
            Op::Deriv(3) => {
                let mut r = d(a);
                if let Some(j) = t
                    && !(d(bb)[j].is_finite() && self.j[bb] == 0.0)
                {
                    r[j] = I::ENTIRE;
                }
                Some(r)
            }
            // A promise bounds slopes in space, not rates in time or params.
            Op::Tag(_) | Op::Lipschitz | Op::Deriv(_) | Op::Read | Op::Real => Some(d(a)),
            Op::Grid(gi, mk) => Some(interval::d_grid(&tape.grids[gi as usize], mk, [v[a], v[bb], v[c]], [d(a), d(bb), d(c)])),
            Op::Frame | Op::Within(_) => Some([I::point(0.0); M]),
            Op::CornerReach(..) => None,
            Op::Const(_) | Op::Var(_) => unreachable!(),
        }
    }

    fn on_seam_same(&mut self, depth: usize, k: usize) -> bool {
        let (tape, ctx) = (self.tape, self.ctx);
        let p = &mut self.pairs[depth];
        let Some(n) = p.seam else { return false };
        if k < p.i || k > p.r {
            return false;
        }
        let (i, r) = (p.i, p.r);
        p.same.get_or_insert_with(|| super::seam::same_at(tape, ctx, i, r, I::point(n)))[k - i]
    }

    fn diff(&self, i: usize, k: usize, v: I, vals: [I; 3]) -> Option<Gap> {
        let ins = &self.code[i];
        let (args, na) = ins.args();
        let g = |s: u32| self.g[s as usize][k];
        if args[..na].iter().all(|&s| g(s).is_none()) {
            return None;
        }
        let zero = I::point(0.0);
        let gs = |s: u32| g(s).map_or(zero, Gap::bound);
        if let Some(x) = Gap::exact(ins, g) {
            return Some(x);
        }
        let (a, b, c) = (ins.a, ins.b, ins.c);
        let way = |w: I, x: I| interval::sub_o(w, interval::hull(zero, x));
        let slope = match ins.op {
            // floor(u + x) - floor(u) lies in [floor(x), ceil(x)].
            Op::Un(UnOp::Floor) => Some([I::new(gs(a).lo.floor(), gs(a).hi.ceil())]),
            // Whole turns move neither (tan's period is half a turn).
            Op::Un(op @ (UnOp::Sin | UnOp::Cos | UnOp::Tan)) => {
                let x = off_turns(g(a).map_or(zero, |x| x.v));
                let w = way(vals[0], x);
                interval::d_un(op, w, interval::un(op, w), [x])
            }
            Op::Un(op) => {
                let w = way(vals[0], gs(a));
                interval::d_un(op, w, interval::un(op, w), [gs(a)])
            }
            Op::Bin(BinOp::Div) if g(b).is_none() => Some([interval::bin(BinOp::Div, gs(a), vals[1]).0]),
            Op::Bin(op) => {
                let (wa, wb) = (way(vals[0], gs(a)), way(vals[1], gs(b)));
                interval::d_bin(op, wa, wb, interval::bin(op, wa, wb).0, crate::tape::BOTH, [gs(a)], [gs(b)])
            }
            Op::Select if g(a).is_none() => Some([interval::hull(gs(b), gs(c))]),
            Op::Tag(_) | Op::Lipschitz | Op::Deriv(_) | Op::Read | Op::Real => Some([gs(a)]),
            Op::Grid(gi, mk) => {
                let w = [way(vals[0], gs(a)), way(vals[1], gs(b)), way(vals[2], gs(c))];
                Some(interval::d_grid(&self.tape.grids[gi as usize], mk, w, [[gs(a)], [gs(b)], [gs(c)]]))
            }
            _ => None,
        };
        let p = &self.pairs[k];
        let sides = p.first[i - p.i].map(|f| interval::sub_o(v, f));
        Some(Gap::of(match (slope, sides) {
            (Some([x]), Some(y)) => interval::meet(x, y),
            (Some([x]), None) => x,
            (None, Some(y)) => y,
            (None, None) => I::ENTIRE,
        }))
    }

    fn pair(&mut self, i: usize, v: I, upto: usize, vals: Option<[I; 3]>) {
        let o = self.code[i].out as usize;
        for k in 0..upto {
            let p = &self.pairs[k];
            if i < p.i || i > p.r {
                continue;
            }
            if !p.second {
                self.pairs[k].record_first(i, v);
            } else if let Some(vals) = vals
                && k < PAIRED
            {
                let ins = &self.code[i];
                if matches!(ins.op, Op::Deriv(3)) && self.g[ins.b as usize][k].is_some_and(|x| x.bound() != I::point(0.0)) {
                    let b = self.tape.ssa[i].b as usize;
                    if !self.pairs[k].impulse.contains(&b) {
                        self.pairs[k].impulse.push(b);
                    }
                }
                self.g[o][k] = self.diff(i, k, v, vals);
            }
        }
    }

    fn first_order(&mut self, i: usize, over: I, choice: u8, axis: Option<usize>) -> I {
        let (tape, ins) = (self.tape, &self.code[i]);
        let o = ins.out as usize;
        let (args, na) = ins.args();
        let args = &args[..na];
        let zero = I::point(0.0);
        let da = |k: usize| self.d[k].unwrap_or([zero; N]);
        let du = if let Some(j) = axis {
            Some(std::array::from_fn(|k| I::point(if k == j { 1.0 } else { 0.0 })))
        } else if args.iter().all(|&k| da(k as usize) == [zero; N]) {
            Some([zero; N])
        } else {
            self.rule(i, over, choice, da, self.inputs.axis(Var::T))
        };
        let jump = if args.iter().all(|&k| self.j[k as usize] == 0.0) {
            0.0
        } else {
            let j = |k: usize| [I::new(-self.j[k], self.j[k])];
            self.rule(i, over, choice, j, None).map_or(f64::INFINITY, |[x]| interval::mag(x))
        };
        // Along an input no argument moves along, neither does the value, whatever the
        // rule gives: a bore's sqrt, unbounded on its axis, has no rate along its
        // diameter.
        let mut du = du.unwrap_or([I::ENTIRE; N]);
        for (j, r) in du.iter_mut().enumerate() {
            if axis.is_none() && args.iter().all(|&k| da(k as usize)[j] == zero) {
                *r = zero;
            }
        }
        let e = interval::add_up(reach(&du, &self.hw, self.inputs.len()), jump);
        if !e.is_finite() {
            (self.v[o], self.m[o], self.d[o], self.j[o]) = (over, over, Some(du), jump);
            return over;
        }
        let at_mid = interval_ins(tape, &self.mid, i, self.code, &self.m, self.b, None, Some(&mut self.fm), false);
        let r = around(over, at_mid, e);
        (self.v[o], self.m[o], self.d[o], self.j[o]) = (r, at_mid, Some(du), jump);
        r
    }
}

impl<const N: usize> Fork for Scope<'_, N> {
    type Out = ScopeSlot<N>;
    type Args = [(I, I, Option<[I; N]>, f64, [Option<Gap>; PAIRED]); 3];

    #[inline(always)]
    fn step(&mut self, i: usize, choices: Option<&mut [u8]>) -> I {
        let (tape, ctx, ins) = (self.tape, self.ctx, &self.code[i]);
        let ch = choices.expect("scope_run passes its choices");
        let o = ins.out as usize;
        let mut over = interval_ins(tape, ctx, i, self.code, &self.v, self.b, Some(&mut *ch), Some(&mut self.fv), false);
        if let Some(sl) = &mut self.slopes {
            over = sl.tighten(tape, ctx, i, self.code, self.b, over, false);
        }
        let (args, na) = ins.args();
        let axis = match ins.op {
            Op::Var(x) => self.inputs.axis(x),
            _ => None,
        };
        // Before the output's slot (maybe one's) is written.
        let vals = (!self.pairs.is_empty()).then(|| [ins.a, ins.b, ins.c].map(|k| self.v[k as usize]));
        let link = match ins.op {
            Op::Var(Var::Param(k)) => self.chain.iter().find(|c| c.0 == k).map(|c| (c.1, c.2)),
            _ => None,
        };
        let (d, j) = (&self.d, &self.j);
        let r = if let Op::CornerReach(fa, fb) = ins.op {
            // Sub-tapes and frame coordinates may move with the inputs though Op::Frame has
            // zero rate: identically 0 where guard >= 0 over the scope, else unbounded.
            if self.v[ins.c as usize].lo >= 0.0 {
                (self.v[o], self.m[o], self.d[o], self.j[o]) = (over, over, None, 0.0);
            } else {
                let zero = I::point(0.0);
                let f = &self.code[tape.ssa[i].b as usize];
                let deps = [ins.a, ins.c, f.a, f.b, f.c];
                let sub = Inputs::read([&*tape.forms[fa as usize], &*tape.forms[fb as usize]], ctx);
                let any_jump = deps.iter().any(|&s| j[s as usize] > 0.0);
                let mut du = [zero; N];
                let mut any_varies = false;
                for (k, slot) in du.iter_mut().enumerate().take(self.inputs.len()) {
                    let sub_reads = if self.inputs.t && k == 0 { sub.t } else { sub.params.contains(&self.inputs.params[k - self.inputs.t as usize]) };
                    let dep_moves = deps.iter().any(|&s| j[s as usize] > 0.0 || d[s as usize].is_some_and(|dr| dr[k] != zero));
                    if sub_reads || dep_moves {
                        *slot = I::ENTIRE;
                        any_varies = true;
                    }
                }
                if any_varies || any_jump {
                    (self.v[o], self.m[o], self.d[o], self.j[o]) = (over, over, Some(du), if any_jump { f64::INFINITY } else { 0.0 });
                } else {
                    (self.v[o], self.m[o], self.d[o], self.j[o]) = (over, over, None, 0.0);
                }
            }
            over
        } else if let Some((m, du)) = link {
            let e = reach(&du, &self.hw, self.inputs.len());
            let v = if e.is_finite() { around(over, m, e) } else { over };
            let m = if e.is_finite() { interval::meet(m, over) } else { over };
            (self.v[o], self.m[o], self.d[o], self.j[o]) = (v, m, Some(du), 0.0);
            v
        } else if fixed(tape, ctx, i) || !(axis.is_some() || args[..na].iter().any(|&k| d[k as usize].is_some() || j[k as usize] > 0.0)) {
            (self.v[o], self.m[o], self.d[o], self.j[o]) = (over, over, None, 0.0);
            over
        } else {
            self.first_order(i, over, ch[i], axis)
        };
        if !self.pairs.is_empty() {
            self.pair(i, r, self.pairs.len(), vals);
        }
        r
    }
    fn args(&self, i: usize) -> Self::Args {
        let ins = &self.code[i];
        [ins.a, ins.b, ins.c].map(|k| {
            let k = k as usize;
            (self.v[k], self.m[k], self.d[k], self.j[k], self.g.get(k).copied().unwrap_or([None; PAIRED]))
        })
    }
    fn select_sides(&mut self, i: usize, args: &Self::Args) -> Option<[I; 2]> {
        let (tape, c) = (self.tape, args[0].0);
        if !(c.lo < 0.0 && 0.0 <= c.hi) || same_branches(tape, i) || fixed(tape, self.ctx, i) {
            return None;
        }
        let ins = &tape.ssa[i];
        let gap = moment(tape, self.ctx, ins.a as usize, self.b).map(|m| {
            let at = input_at(self.ctx, m.var, m.at);
            let branch = |k: u32| eval_interval(&tape.cone(k as usize), &at, self.b, None);
            sub_o(branch(ins.c), branch(ins.b))
        });
        let zero = I::point(0.0);
        self.next_gap = Some(Gap::of(if gap == Some(zero) || join::equal(tape, self.ctx, i).is_some() { zero } else { gap? }));
        Some([args[1].0, args[2].0])
    }
    /// Joining where the forked select does, no value reading this one but the join
    /// is read past the window, so the second side overwrites nothing the run reads.
    fn ride(&mut self, i: usize, args: &Self::Args) -> bool {
        let tape = self.tape;
        if !matches!(tape.ssa[i].op, Op::Select) {
            return false;
        }
        let (c, r) = (tape.ssa[i].a, tape.rejoin(i));
        let Some(q) = self.pairs.iter().rposition(|p| p.r == r && p.i < i && matches!(tape.ssa[p.i].op, Op::Select) && tape.ssa[p.i].a == c) else { return false };
        if self.select_sides(i, args).is_none() {
            return false;
        }
        let gap = self.next_gap.take().expect("select_sides set it");
        let k = self.pairs[q].second as usize;
        let o = self.code[i].out as usize;
        let w = &args[1 + k];
        let v = w.0;
        (self.v[o], self.m[o], self.d[o], self.j[o]) = (w.0, w.1, w.2, w.3);
        if let Some(sl) = &mut self.slopes {
            sl.0[o].v = v;
        }
        let y = &args[0];
        for p in 0..self.pairs.len() {
            let pair = &self.pairs[p];
            let at = i - pair.i;
            if i > pair.r {
                continue;
            }
            if !pair.second {
                self.pairs[p].record_first(i, v);
            } else if p < PAIRED {
                self.g[o][p] = if p == q {
                    Some(args[1].4[q].map_or(gap, |b| Gap::sum(BinOp::Add, gap, b)))
                } else if y.4[p].is_none() {
                    w.4[p]
                } else {
                    Some(Gap::of(pair.first[at].map_or(I::ENTIRE, |f| interval::sub_o(v, f))))
                };
            }
        }
        true
    }
    fn bounds(args: &Self::Args) -> (I, I) {
        (args[0].0, args[1].0)
    }
    fn ctx(&self) -> &Ctx {
        self.ctx
    }
    fn code(&self) -> &[crate::tape::Ins] {
        self.code
    }
    fn value(&self, k: u32) -> I {
        self.v[k as usize]
    }
    fn side(&mut self, i: usize, args: &Self::Args, k: usize, side: I) {
        let (ins, zero) = (&self.code[i], [I::point(0.0); N]);
        let o = ins.out as usize;
        let moves = |&(_, _, d, j, _): &(I, I, Option<[I; N]>, f64, [Option<Gap>; PAIRED])| j > 0.0 || d.is_some_and(|d| d != zero);
        let [y, x, _] = args;
        let (v, m, d, j, moving) = match ins.op {
            Op::Select => {
                let w = &args[1 + k];
                (w.0, w.1, w.2, w.3, moves(y))
            }
            Op::Un(UnOp::Floor) => (side, side, y.2.map(|_| zero), 0.0, moves(y)),
            Op::Bin(BinOp::Atan2) if !moves(y) && !moves(x) && y.2.is_none() && x.2.is_none() => {
                let v = interval::atan2_branch(y.0, x.0, k == 1);
                (v, v, None, 0.0, false)
            }
            Op::Bin(BinOp::Atan2) => {
                let up = k == 1;
                let v = interval::atan2_branch(y.0, x.0, up);
                let (yc, xc) = (interval::meet(y.1, y.0), interval::meet(x.1, x.0));
                let m = if xc.hi < 0.0 { interval::meet(v, interval::atan2_branch(yc, xc, up)) } else { v };
                let du = interval::d_atan2(y.0, x.0, y.2.unwrap_or(zero), x.2.unwrap_or(zero)).unwrap_or([I::ENTIRE; N]);
                let j = if y.3 == 0.0 && x.3 == 0.0 {
                    0.0
                } else {
                    interval::d_atan2(y.0, x.0, [I::new(-y.3, y.3)], [I::new(-x.3, x.3)]).map_or(f64::INFINITY, |[x]| interval::mag(x))
                };
                let e = interval::add_up(reach(&du, &self.hw, self.inputs.len()), j);
                let moving = moves(y) | moves(x);
                if e.is_finite() { (around(v, m, e), m, Some(du), j, moving) } else { (v, v, Some(du), j, moving) }
            }
            _ => unreachable!("jump_sides takes floors and atan2, select_sides selects"),
        };
        (self.v[o], self.m[o], self.d[o], self.j[o]) = (v, m, d, j);
        // This side's range, not a meet: the bound across the cut is not this branch's.
        if let Some(sl) = &mut self.slopes {
            sl.0[o].v = v;
        }
        let outer = if k == 0 { self.pairs.len() } else { self.pairs.len() - 1 };
        for q in 0..outer {
            let p = &self.pairs[q];
            if !p.second {
                self.pairs[q].record_first(i, v);
            } else if q < PAIRED {
                self.g[o][q] = match ins.op {
                    Op::Select if y.4[q].is_none() => args[1 + k].4[q],
                    Op::Un(UnOp::Floor) if y.4[q].is_none() => None,
                    Op::Bin(BinOp::Atan2) if y.4[q].is_none() && x.4[q].is_none() => None,
                    _ => {
                        let sides = p.first[i - p.i].map_or(I::ENTIRE, |f| interval::sub_o(v, f));
                        Some(Gap::of(match (ins.op, y.4[q].map(Gap::bound)) {
                            (Op::Un(UnOp::Floor), Some(x)) => interval::meet(sides, I::new(x.lo.floor(), x.hi.ceil())),
                            _ => sides,
                        }))
                    }
                };
            }
        }
        let depth = outer;
        if k == 0 {
            let r = self.tape.rejoin(i);
            let mut first = vec![None; r - i + 1];
            first[0] = Some(v);
            let gap = match ins.op {
                Op::Un(UnOp::Floor) => Gap::of(I::point(1.0)),
                Op::Select => self.next_gap.take().expect("select_sides set it"),
                _ => Gap { v: I::point(0.0), turns: 1 },
            };
            let seam = match ins.op {
                Op::Un(UnOp::Floor) => (side.lo == side.hi).then_some(side.lo + 1.0),
                Op::Bin(BinOp::Atan2) => Some(0.0),
                _ => None,
            };
            self.pairs.push(Pair { i, r, moving, second: false, first, impulse: Vec::new(), gap, seam, same: None });
        } else {
            self.pairs[depth].second = true;
            if depth < PAIRED {
                if self.g.is_empty() {
                    self.g = vec![[None; PAIRED]; self.v.len()];
                }
                self.g.iter_mut().for_each(|g| g[depth] = None);
                self.g[o][depth] = Some(self.pairs[depth].gap);
            }
        }
    }
    fn out(&self, i: usize) -> Self::Out {
        let o = self.code[i].out as usize;
        let g = self.g.get(o).copied().unwrap_or([None; PAIRED]);
        (self.v[o], self.m[o], self.d[o], self.j[o], self.slopes.as_ref().map(|sl| sl.0[o]), g)
    }
    fn put(&mut self, i: usize, (v, m, d, j, s, g): Self::Out) {
        let o = self.code[i].out as usize;
        (self.v[o], self.m[o], self.d[o], self.j[o]) = (v, m, d, j);
        if let (Some(sl), Some(s)) = (&mut self.slopes, s) {
            sl.0[o] = s;
        }
        if let Some(x) = self.g.get_mut(o) {
            *x = g;
        }
    }
    fn join(&mut self, i: usize, a: Self::Out, b: Self::Out) {
        let o = self.code[i].out as usize;
        let zero = I::point(0.0);
        let depth = self.pairs.len() - 1;
        let p = &self.pairs[depth];
        let gap = match if depth < PAIRED { b.5[depth] } else { Some(Gap::of(I::ENTIRE)) } {
            Some(x) if p.moving => interval::mag(interval::meet(x.bound(), interval::sub_o(b.0, a.0))),
            _ => 0.0,
        };
        // Sides that agree where the seam is do not jump as it crosses.
        let gap = if gap > 0.0 && self.on_seam_same(depth, i) { 0.0 } else { gap };
        let impulse = self.pairs[depth].impulse.clone();
        let impulse = impulse.into_iter().any(|k| !self.on_seam_same(depth, k));
        let p = &self.pairs[depth];
        let j = interval::add_up(a.3.max(b.3), gap);
        let (v, m) = (interval::hull(a.0, b.0), interval::hull(a.1, b.1));
        let mut d = match (a.2, b.2) {
            (None, None) if j == 0.0 => None,
            (da, db) => {
                let (da, db) = (da.unwrap_or([zero; N]), db.unwrap_or([zero; N]));
                Some(std::array::from_fn(|k| interval::hull(da[k], db[k])))
            }
        };
        // A speed of what jumps where t moves the seam: unbounded along t.
        if let (Some(t), true) = (self.inputs.axis(Var::T), p.moving && impulse) {
            d.get_or_insert([zero; N])[t] = I::ENTIRE;
        }
        (self.v[o], self.m[o], self.d[o], self.j[o]) = (v, m, d, j);
        if let (Some(sl), Some(ga), Some(gb)) = (&mut self.slopes, a.4, b.4) {
            sl.0[o] = ga.hull(&gb);
        }
        if let Some(g) = self.g.get_mut(o) {
            *g = std::array::from_fn(|k| match (a.5[k], b.5[k]) {
                _ if k >= depth => None,
                (None, None) => None,
                (Some(x), Some(y)) if x.turns == y.turns => Some(Gap { v: interval::hull(x.v, y.v), turns: x.turns }),
                (x, y) => Some(Gap::of(interval::hull(x.map_or(zero, Gap::bound), y.map_or(zero, Gap::bound)))),
            });
        }
        let r = p.r;
        self.pair(i, v, depth, None);
        if i == r {
            self.pairs.pop();
        }
    }
    fn every_value(&self) -> bool {
        self.every
    }
}
