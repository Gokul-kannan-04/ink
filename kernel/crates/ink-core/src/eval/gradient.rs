use super::context::{Ctx, fixed, fixed_value};
use super::corner::corner_reach_interval;
use super::fork::{Fork, Gap, PAIRED, forked, forked_live, same_branches};
use super::promise::promise_valid_cached;
use super::range::{interval_ins, remainder_within};
use crate::graph::{BinOp, UnOp, Var};
use crate::interval::{self, I};
use crate::tape::{Op, Tape};

/// The gradient bound is a Lipschitz constant there: |f(p) - f(q)| <= L |p - q|.
pub fn eval_interval_grad(tape: &Tape, ctx: &Ctx, b: [I; 3]) -> interval::G {
    grad_run(tape, &tape.code, tape.nslots, false, ctx, b, None)[tape.out_slot()]
}

pub fn eval_interval_grad_every(tape: &Tape, ctx: &Ctx, b: [I; 3]) -> Vec<interval::G> {
    grad_run(tape, &tape.ssa, tape.ssa.len(), true, ctx, b, None)
}

/// Evaluates only instructions marked live under `choices`, substituting picked branches.
/// Entries for live instructions soundly enclose the values and gradients of the tape
/// simplified by `choices`; they need not match bit-for-bit, because `simplify` can alias
/// operands (e.g. rewriting `x * min(x, 2)` into `square`), whereas live evaluation keeps
/// distinct SSA slots and evaluates general `mul`.
pub fn eval_interval_grad_live(tape: &Tape, ctx: &Ctx, b: [I; 3], choices: &[u8], live: &[bool]) -> Vec<interval::G> {
    grad_run(tape, &tape.ssa, tape.ssa.len(), true, ctx, b, Some((choices, live)))
}

/// Bit for bit the gradient run's values. A tape with a derivative, or a promise
/// and a corner test (whose check can keep a corner bound a throttled fork then
/// reads), runs the gradient run itself.
pub fn eval_interval_every(tape: &Tape, ctx: &Ctx, b: [I; 3]) -> Vec<I> {
    eval_every_run(tape, ctx, b, None)
}

/// Live-only counterpart of [`eval_interval_every`]: matches [`eval_interval_grad_live`]'s
/// values bit for bit on live instructions and soundly encloses the simplified tape's
/// values (subject to the same operand-aliasing caveat as [`eval_interval_grad_live`]).
pub fn eval_interval_every_live(tape: &Tape, ctx: &Ctx, b: [I; 3], choices: &[u8], live: &[bool]) -> Vec<I> {
    eval_every_run(tape, ctx, b, Some((choices, live)))
}

fn eval_every_run(tape: &Tape, ctx: &Ctx, b: [I; 3], picked: Option<(&[u8], &[bool])>) -> Vec<I> {
    let promise_and_corner = || {
        let has = |f: fn(&Op) -> bool| tape.ssa.iter().any(|ins| f(&ins.op));
        has(|op| matches!(op, Op::CornerReach(..))) && has(|op| matches!(op, Op::Lipschitz))
    };
    if !tape.slopes.is_empty() || (!tape.forms.is_empty() && promise_and_corner()) {
        return grad_run(tape, &tape.ssa, tape.ssa.len(), true, ctx, b, picked).into_iter().map(|g| g.v).collect();
    }
    let mut run = Values { tape, ctx, b, s: vec![I::point(0.0); tape.ssa.len()], choices: picked };
    match picked {
        Some((_, live)) => forked(tape, &mut run, 0, tape.ssa.len(), None, live),
        None => forked_live(tape, &mut run, None),
    }
    run.s
}

struct Values<'a> {
    tape: &'a Tape,
    ctx: &'a Ctx,
    b: [I; 3],
    s: Vec<I>,
    choices: Option<(&'a [u8], &'a [bool])>,
}

impl Fork for Values<'_> {
    type Out = I;
    type Args = (I, I);

    fn step(&mut self, i: usize, _: Option<&mut [u8]>) -> I {
        if let Some((ch, live)) = self.choices {
            if !live[i] {
                return I::point(0.0);
            }
            if let Some(a) = self.tape.pick(ch, i) {
                let v = self.s[a as usize];
                self.s[self.tape.ssa[i].out as usize] = v;
                return v;
            }
        }
        let ins = &self.tape.ssa[i];
        let v = interval_ins(self.tape, self.ctx, i, &self.tape.ssa, &self.s, self.b, None, None, false);
        self.s[ins.out as usize] = v;
        v
    }
    fn args(&self, i: usize) -> Self::Args {
        let ins = &self.tape.ssa[i];
        (self.s[ins.a as usize], self.s[ins.b as usize])
    }
    fn bounds(args: &Self::Args) -> (I, I) {
        *args
    }
    fn ctx(&self) -> &Ctx {
        self.ctx
    }
    /// The SSA form is this run's code: every value is kept.
    #[allow(clippy::misnamed_getters)]
    fn code(&self) -> &[crate::tape::Ins] {
        &self.tape.ssa
    }
    fn value(&self, k: u32) -> I {
        self.s[k as usize]
    }
    fn side(&mut self, i: usize, _: &Self::Args, _: usize, side: I) {
        self.s[self.tape.ssa[i].out as usize] = side;
    }
    fn out(&self, i: usize) -> I {
        self.s[self.tape.ssa[i].out as usize]
    }
    fn put(&mut self, i: usize, o: I) {
        self.s[self.tape.ssa[i].out as usize] = o;
    }
    fn join(&mut self, i: usize, a: I, b: I) {
        self.s[self.tape.ssa[i].out as usize] = interval::hull(a, b);
    }
    fn every_value(&self) -> bool {
        true
    }
    fn many(&self) -> bool {
        true
    }
}

/// Where the field is continuous across a jump's seam, its slope on any segment
/// is one side's or the other's, so the sides' joined bounds hold. Elsewhere its
/// partials are unbounded, except along axes the jump's arguments do not move.
fn grad_run(tape: &Tape, code: &[crate::tape::Ins], nslots: usize, every: bool, ctx: &Ctx, b: [I; 3], choices: Option<(&[u8], &[bool])>) -> Vec<interval::G> {
    let mut run = Grad { tape, code, ctx, b, s: vec![interval::G::constant(0.0); nslots], every, g: Vec::new(), pairs: Vec::new(), promises_ok: None, choices };
    match choices {
        Some((_, live)) => forked(tape, &mut run, 0, code.len(), None, live),
        None => forked_live(tape, &mut run, None),
    }
    run.s
}

struct GradPair {
    i: usize,
    r: usize,
    second: bool,
    flat: [bool; 3],
    seam: Option<I>,
    same: Option<std::sync::Arc<[bool]>>,
}

struct Grad<'a> {
    tape: &'a Tape,
    code: &'a [crate::tape::Ins],
    ctx: &'a Ctx,
    b: [I; 3],
    s: Vec<interval::G>,
    every: bool,
    g: Vec<[Option<Gap>; PAIRED]>,
    pairs: Vec<GradPair>,
    promises_ok: Option<bool>,
    choices: Option<(&'a [u8], &'a [bool])>,
}

impl Grad<'_> {
    fn gap(&self, ins: &crate::tape::Ins, k: usize) -> Option<Gap> {
        let (args, na) = ins.args();
        let g = |s: u32| self.g[s as usize][k];
        if args[..na].iter().all(|&s| g(s).is_none()) {
            return None;
        }
        let zero = I::point(0.0);
        let gap = |s: u32| g(s).unwrap_or(Gap::of(zero));
        let v = |s: u32| self.s[s as usize].v;
        let unknown = Gap::of(I::ENTIRE);
        let x = Gap::exact(ins, g).unwrap_or(match ins.op {
            Op::Bin(op @ (BinOp::Add | BinOp::Sub)) => Gap::sum(op, gap(ins.a), gap(ins.b)),
            Op::Un(UnOp::Neg) => Gap::sum(BinOp::Sub, Gap::of(zero), gap(ins.a)),
            Op::Bin(BinOp::Mul) if g(ins.b).is_none() && gap(ins.a).turns == 0 => Gap::of(interval::mul_o(gap(ins.a).v, v(ins.b))),
            Op::Bin(BinOp::Mul) if g(ins.a).is_none() && gap(ins.b).turns == 0 => Gap::of(interval::mul_o(v(ins.a), gap(ins.b).v)),
            Op::Bin(BinOp::Div) if g(ins.b).is_none() && gap(ins.a).turns == 0 => Gap::of(interval::bin(BinOp::Div, gap(ins.a).v, v(ins.b)).0),
            // floor(u + n) = floor(u) + n for a whole n.
            Op::Un(UnOp::Floor) => Grad::whole(gap(ins.a)).unwrap_or(unknown),
            // A promise's constants bound slopes, not the value.
            Op::Tag(_) | Op::Read | Op::Real | Op::Lipschitz if args[1..na].iter().all(|&s| g(s).is_none()) => gap(ins.a),
            _ => unknown,
        });
        (x != Gap::of(zero)).then_some(x)
    }

    fn whole(x: Gap) -> Option<Gap> {
        (x.turns == 0 && x.v.lo == x.v.hi && x.v.lo == x.v.lo.trunc()).then_some(x)
    }
}

impl Fork for Grad<'_> {
    type Out = (interval::G, [Option<Gap>; PAIRED]);
    type Args = (interval::G, interval::G);

    fn step(&mut self, i: usize, _: Option<&mut [u8]>) -> I {
        if let Some((ch, live)) = self.choices {
            if !live[i] {
                return I::point(0.0);
            }
            if let Some(a) = self.tape.pick(ch, i) {
                let o = self.code[i].out as usize;
                if !self.g.is_empty() {
                    let mut d = self.g[o];
                    for (k, p) in self.pairs.iter().enumerate().take(PAIRED) {
                        if p.second {
                            d[k] = self.g[a as usize][k];
                        }
                    }
                    self.g[o] = d;
                }
                let x = self.s[a as usize];
                self.s[o] = x;
                return x.v;
            }
        }
        let ins = &self.code[i];
        let o = ins.out as usize;
        let x = grad_ins(self.tape, self.ctx, i, self.code, &self.s, self.b, !self.every, &mut self.promises_ok);
        // From its arguments' differences, before the output's slot (maybe one's) is
        // written.
        if !self.g.is_empty() {
            let mut d = self.g[o];
            for (k, p) in self.pairs.iter().enumerate().take(PAIRED) {
                if p.second {
                    d[k] = self.gap(ins, k);
                }
            }
            self.g[o] = d;
        }
        self.s[o] = x;
        x.v
    }
    fn args(&self, i: usize) -> Self::Args {
        let ins = &self.code[i];
        (self.s[ins.a as usize], self.s[ins.b as usize])
    }
    fn bounds(args: &Self::Args) -> (I, I) {
        (args.0.v, args.1.v)
    }
    fn ctx(&self) -> &Ctx {
        self.ctx
    }
    fn code(&self) -> &[crate::tape::Ins] {
        self.code
    }
    fn value(&self, k: u32) -> I {
        self.s[k as usize].v
    }
    fn side(&mut self, i: usize, (y, x): &Self::Args, k: usize, side: I) {
        use interval::G;
        let ins = &self.code[i];
        let o = ins.out as usize;
        let zero = I::point(0.0);
        let (s, flat) = match ins.op {
            Op::Un(UnOp::Floor) => (G { v: side, d: [zero; 3], l: 0.0, s2: None, m: interval::NO_GRAM }, y.d.map(|d| d == zero)),
            Op::Bin(BinOp::Atan2) => {
                let d = interval::d_atan2(y.v, x.v, y.d, x.d).unwrap_or([I::ENTIRE; 3]);
                (G { d, ..G::unbounded(side) }, std::array::from_fn(|j| y.d[j] == zero && x.d[j] == zero))
            }
            _ => unreachable!("jump_sides takes floors and atan2"),
        };
        self.s[o] = s;
        let outer = if k == 0 { self.pairs.len() } else { self.pairs.len() - 1 };
        if !self.g.is_empty() {
            for q in 0..outer.min(PAIRED) {
                if self.pairs[q].second {
                    let (ga, gb) = (self.g[ins.a as usize][q], self.g[ins.b as usize][q]);
                    self.g[o][q] = match ins.op {
                        Op::Un(UnOp::Floor) => ga.map(|x| Grad::whole(x).unwrap_or(Gap::of(I::ENTIRE))),
                        _ => (ga.is_some() || gb.is_some()).then_some(Gap::of(I::ENTIRE)),
                    };
                }
            }
        }
        if k == 0 {
            let r = self.tape.rejoin(i);
            let seam = match ins.op {
                Op::Un(UnOp::Floor) => Some(I::new(side.lo + 1.0, side.hi + 1.0)),
                _ => Some(I::point(0.0)),
            };
            self.pairs.push(GradPair { i, r, second: false, flat, seam, same: None });
        } else {
            self.pairs[outer].second = true;
            if outer < PAIRED {
                if self.g.is_empty() {
                    self.g = vec![[None; PAIRED]; self.s.len()];
                }
                self.g.iter_mut().for_each(|g| g[outer] = None);
                self.g[o][outer] = Some(match ins.op {
                    Op::Un(UnOp::Floor) if side.lo != side.hi => Gap::of(I::ENTIRE),
                    Op::Un(UnOp::Floor) => Gap::of(I::point(1.0)),
                    _ => Gap { v: zero, turns: 1 },
                });
            }
        }
    }
    fn out(&self, i: usize) -> Self::Out {
        let o = self.code[i].out as usize;
        (self.s[o], self.g.get(o).copied().unwrap_or([None; PAIRED]))
    }
    fn put(&mut self, i: usize, (s, g): Self::Out) {
        let o = self.code[i].out as usize;
        self.s[o] = s;
        if let Some(x) = self.g.get_mut(o) {
            *x = g;
        }
    }
    fn join(&mut self, i: usize, a: Self::Out, b: Self::Out) {
        let o = self.code[i].out as usize;
        let depth = self.pairs.len() - 1;
        let same = (depth < PAIRED && b.1[depth].is_none()) || {
            let (tape, ctx, p) = (self.tape, self.ctx, &mut self.pairs[depth]);
            let (pi, r) = (p.i, p.r);
            p.seam.is_some_and(|m| p.same.get_or_insert_with(|| super::seam::same_at(tape, ctx, pi, r, m))[i - pi])
        };
        let p = &self.pairs[depth];
        self.s[o] = if same && a.0.same_bits(&b.0) {
            // One bound from both sides, its sum of squares kept (the hull drops it).
            a.0
        } else if same {
            a.0.hull(&b.0)
        } else {
            let d = std::array::from_fn(|k| if p.flat[k] { interval::hull(a.0.d[k], b.0.d[k]) } else { I::ENTIRE });
            interval::G { d, ..interval::G::unbounded(interval::hull(a.0.v, b.0.v)) }
        };
        if let Some(g) = self.g.get_mut(o) {
            *g = std::array::from_fn(|k| match (a.1[k], b.1[k]) {
                _ if k >= depth => None,
                (x, y) if x == y => x,
                _ => Some(Gap::of(I::ENTIRE)),
            });
        }
        if i == p.r {
            self.pairs.pop();
        }
    }
    fn every_value(&self) -> bool {
        self.every
    }
    fn many(&self) -> bool {
        true
    }
}

#[allow(clippy::too_many_arguments)]
fn grad_ins(tape: &Tape, ctx: &Ctx, i: usize, code: &[crate::tape::Ins], s: &[interval::G], b: [I; 3], slots: bool, promises_ok: &mut Option<bool>) -> interval::G {
    use interval::G;
    let ins = &code[i];
    if fixed(tape, ctx, i) {
        return G::constant(fixed_value(ins, |k| s[k as usize].v.lo, ctx));
    }
    match ins.op {
        Op::Const(v) => G::constant(v),
        Op::Var(Var::X) => G::coordinate(b[0], 0),
        Op::Var(Var::Y) => G::coordinate(b[1], 1),
        Op::Var(Var::Z) => G::coordinate(b[2], 2),
        Op::Var(Var::T) => G { v: ctx.t_span.map_or(I::point(ctx.t), |(a, b)| I::new(a, b)), d: [I::point(0.0); 3], l: 0.0, s2: None, m: interval::NO_GRAM },
        Op::Var(Var::Param(p)) => G::constant_range(ctx.param(p)),
        Op::Un(op) => interval::g_un(op, s[ins.a as usize]),
        // A value times itself is its square: a sum of products a a is a sum of squares,
        // whose root's slope is bounded (G::s2, G::m).
        Op::Bin(BinOp::Mul) if ins.a == ins.b => interval::g_un(UnOp::Square, s[ins.a as usize]),
        Op::Bin(op) => {
            let g = interval::g_bin(op, s[ins.a as usize], s[ins.b as usize]);
            if slots && op == BinOp::Sub { G { v: remainder_within(tape, i, |k| s[k].v, g.v), ..g } } else { g }
        }
        Op::Select => interval::g_select(s[ins.a as usize], s[ins.b as usize], s[ins.c as usize], same_branches(tape, i)),
        Op::Tag(_) | Op::Read | Op::Real => s[ins.a as usize],
        Op::Within(_) => G::constant_range(I::new(s[ins.a as usize].v.lo, s[ins.b as usize].v.hi)),
        // Trusted only where its field's, k's and frame's constants are real.
        Op::Lipschitz if !promise_valid_cached(tape, ctx, i, b, promises_ok) => s[ins.a as usize],
        Op::Lipschitz => interval::g_lipschitz(s[ins.a as usize], s[ins.b as usize], s[ins.c as usize]),
        Op::Frame => interval::g_frame([s[ins.a as usize], s[ins.b as usize], s[ins.c as usize]]),
        // Value bounds only: no derivative bounds yet.
        Op::Grid(gi, m) => interval::g_grid(&tape.grids[gi as usize], m, [s[ins.a as usize], s[ins.b as usize], s[ins.c as usize]]),
        Op::CornerReach(fa, fb) => {
            let f = &code[tape.ssa[i].b as usize];
            let q = [s[f.a as usize].v, s[f.b as usize].v, s[f.c as usize].v];
            G::unbounded(corner_reach_interval(&tape.forms[fa as usize], &tape.forms[fb as usize], ctx, s[ins.a as usize].v, q, s[ins.c as usize].v))
        }
        Op::Deriv(k) => {
            let a = s[ins.a as usize];
            if k < 3 { G { v: interval::meet(a.v, s[ins.b as usize].d[k as usize]), ..a } } else { a }
        }
    }
}

/// d/dx sqrt(u1^2 + u2^2 + ...) <= sqrt(sum (du_i/dx)^2) (Cauchy-Schwarz): a
/// distance's derivative stays in [-1, 1] where its formula is 0/0-like. These
/// bound the real value, never the f64 one: at (2.7e-162, 0) the squares underflow
/// and floats give 1.21. A tie's da/2 + db/2 rounds below 2^-1021: tie_slack.
pub(super) struct Slopes(pub(super) Vec<interval::G>, Option<bool>);

impl Slopes {
    pub(super) fn of(tape: &Tape, n: usize) -> Option<Slopes> {
        (!tape.slopes.is_empty()).then(|| Slopes(vec![interval::G::constant(0.0); n], None))
    }

    #[allow(clippy::too_many_arguments)]
    pub(super) fn tighten(&mut self, tape: &Tape, ctx: &Ctx, i: usize, code: &[crate::tape::Ins], b: [I; 3], v: I, slots: bool) -> I {
        let ins = &code[i];
        let mut v = v;
        if let Op::Deriv(k) = ins.op
            && k < 3
        {
            v = interval::meet(v, self.0[ins.b as usize].d[k as usize]);
        }
        if tape.slopes[i] {
            let g = grad_ins(tape, ctx, i, code, &self.0, b, slots, &mut self.1);
            v = interval::meet(v, g.v);
            self.0[ins.out as usize] = interval::G { v, ..g };
        }
        v
    }
}
