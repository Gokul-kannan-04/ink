use super::context::{Ctx, fixed};
use crate::graph::{BinOp, UnOp};
use crate::interval::{self, I};
use crate::tape::{Op, Tape};

pub(super) trait Fork {
    type Out: Copy;
    type Args;
    fn step(&mut self, i: usize, choices: Option<&mut [u8]>) -> I;
    fn code(&self) -> &[crate::tape::Ins];
    fn value(&self, k: u32) -> I;
    fn args(&self, i: usize) -> Self::Args;
    fn bounds(args: &Self::Args) -> (I, I);
    fn ctx(&self) -> &Ctx;
    fn side(&mut self, i: usize, args: &Self::Args, k: usize, side: I);
    fn out(&self, i: usize) -> Self::Out;
    fn put(&mut self, i: usize, o: Self::Out);
    fn join(&mut self, i: usize, a: Self::Out, b: Self::Out);
    fn select_sides(&mut self, _i: usize, _args: &Self::Args) -> Option<[I; 2]> {
        None
    }
    /// Every select on one condition takes the fork's side: forking each again would
    /// bound combinations of sides no point takes.
    fn ride(&mut self, _i: usize, _args: &Self::Args) -> bool {
        false
    }
    fn every_value(&self) -> bool {
        false
    }
    fn many(&self) -> bool {
        false
    }
}

/// A jump straddled once is a choice between two continuous sides, as a min is:
/// bounded once per side up to where they rejoin without loss (Tape::rejoin).
pub(super) fn forked<F: Fork>(tape: &Tape, run: &mut F, from: usize, to: usize, mut choices: Option<&mut [u8]>, live: &[bool]) {
    let mut i = from;
    let first = tape.jumps.partition_point(|&j| (j as usize) < from);
    for &j in &tape.jumps[first..] {
        let j = j as usize;
        if j >= to {
            break;
        }
        if j >= i {
            (i..j).for_each(|k| _ = run.step(k, choices.as_deref_mut()));
            i = fork(tape, run, j, to, choices.as_deref_mut(), live);
        }
    }
    (i..to).for_each(|k| _ = run.step(k, choices.as_deref_mut()));
}

/// Out of line, as jumps are rare: the loop over the rest stays tight.
#[inline(never)]
pub(super) fn fork<F: Fork>(tape: &Tape, run: &mut F, i: usize, to: usize, mut choices: Option<&mut [u8]>, live: &[bool]) -> usize {
    // Before the output's slot (which may be an argument's) is written.
    let args = run.args(i);
    let (y, x) = F::bounds(&args);
    let v = run.step(i, choices.as_deref_mut());
    if live.get(i) == Some(&false) || run.ride(i, &args) {
        return i + 1;
    }
    // Nested past FORK_DEPTH, forks would double the work at every level: bounded
    // across instead, a wider bound.
    if FORK_DEPTH_NOW.with(|d| d.get()) >= FORK_DEPTH {
        THROTTLED.with(|c| c.set(c.get() + 1));
        return i + 1;
    }
    let Some((sides, r)) = sides_of(tape, run, i, to, &args, y, x, v) else { return i + 1 };
    FORKED.with(|c| c.set(c.get() + 1));
    FORK_DEPTH_NOW.with(|d| d.set(d.get() + 1));
    // What the window's slots held before it, which the first side may overwrite.
    let keep: Vec<(usize, F::Out)> = SLOT_SEEN.with_borrow_mut(|(seen, epoch)| {
        let need = if run.every_value() { tape.ssa.len() } else { tape.nslots };
        if seen.len() < need {
            seen.resize(need, 0);
        }
        *epoch = epoch.wrapping_add(1);
        if *epoch == 0 {
            seen.fill(0);
            *epoch = 1;
        }
        let g = *epoch;
        let code = run.code();
        let mut out = Vec::new();
        for k in i + 1..=r {
            let s = code[k].out as usize;
            if s >= seen.len() {
                seen.resize(s + 1, 0);
            }
            if seen[s] != g {
                seen[s] = g;
                out.push((k, run.out(k)));
            }
        }
        out
    });
    run.side(i, &args, 0, sides[0]);
    forked(tape, run, i + 1, r + 1, choices.as_deref_mut(), live);
    let first = run.out(r);
    let window: Vec<F::Out> = if run.every_value() { (i..r).map(|k| run.out(k)).collect() } else { Vec::new() };
    let picked = choices.as_deref().map(|ch| ch[i + 1..=r].to_vec());
    keep.iter().for_each(|&(k, o)| run.put(k, o));
    run.side(i, &args, 1, sides[1]);
    forked(tape, run, i + 1, r + 1, choices.as_deref_mut(), live);
    for (k, a) in (i..r).zip(window) {
        let b = run.out(k);
        run.join(k, a, b);
    }
    FORK_DEPTH_NOW.with(|d| d.set(d.get() - 1));
    let second = run.out(r);
    run.join(r, first, second);
    if let (Some(ch), Some(p)) = (choices, picked) {
        ch[i + 1..=r].iter_mut().zip(p).for_each(|(c, p)| *c = if *c == p { p } else { crate::tape::BOTH });
    }
    r + 1
}

thread_local! {
    static FORKED: std::cell::Cell<u64> = const { std::cell::Cell::new(0) };
    static THROTTLED: std::cell::Cell<u64> = const { std::cell::Cell::new(0) };
    static FORK_DEPTH_NOW: std::cell::Cell<u32> = const { std::cell::Cell::new(0) };
    static SLOT_SEEN: std::cell::RefCell<(Vec<u32>, u32)> = const { std::cell::RefCell::new((Vec::new(), 0)) };
}

/// Not tuned: 1, 2, 4 and no limit answer the catalog's 10,621 claims alike,
/// within noise. The worst case, a mecanum wheel's paint, takes 89, 108, 150 and
/// 234 s at 0, 2, 4 and 6 deep; with no limit, hours.
const FORK_DEPTH: u32 = 2;

pub fn forked_count() -> u64 {
    FORKED.with(|c| c.get())
}

pub fn throttled_count() -> u64 {
    THROTTLED.with(|c| c.get())
}

// Grad's pairs are its forks: each keeps its sides' differences.
const _: () = assert!(FORK_DEPTH as usize <= PAIRED);

#[allow(clippy::too_many_arguments)]
pub(super) fn may_fork(tape: &Tape, ctx: &Ctx, i: usize, y: I, x: I, v: I, many: bool) -> bool {
    jump_sides(tape, ctx, i, &tape.code[i], y, x, v, many).is_some()
}

#[allow(clippy::too_many_arguments)]
pub(super) fn forks(tape: &Tape, ctx: &Ctx, i: usize, to: usize, y: I, x: I, v: I, many: bool) -> Option<([I; 2], usize)> {
    let sides = jump_sides(tape, ctx, i, &tape.code[i], y, x, v, many)?;
    let r = tape.rejoin(i);
    (r > i && r < to).then_some((sides, r))
}

#[allow(clippy::too_many_arguments)]
fn sides_of<F: Fork>(tape: &Tape, run: &mut F, i: usize, to: usize, args: &F::Args, y: I, x: I, v: I) -> Option<([I; 2], usize)> {
    if !matches!(tape.code[i].op, Op::Select) {
        return forks(tape, run.ctx(), i, to, y, x, v, run.many());
    }
    let r = tape.rejoin(i);
    if r < i || r >= to {
        return None;
    }
    run.select_sides(i, args).map(|s| (s, r))
}

/// A window reaching the output holds every jump after it, so forking all nests
/// (once per tapped hole). The first pass bounds jumps across; a jump the output
/// reads only through branches decided against it stays across; the rest fork.
pub(super) fn forked_live<F: Fork>(tape: &Tape, run: &mut F, mut choices: Option<&mut [u8]>) {
    use crate::tape::BOTH;
    let n = run.code().len();
    if tape.jumps.is_empty() {
        (0..n).for_each(|k| _ = run.step(k, choices.as_deref_mut()));
        return;
    }
    if tape.forked_steps() <= 2 * n as u64 {
        forked(tape, run, 0, n, choices, &[]);
        return;
    }
    let (mut picks, mut straddled, mut next) = (vec![BOTH; n], Vec::new(), 0);
    for i in 0..n {
        let ins = run.code()[i];
        let v = |k: u32| run.value(k);
        match ins.op {
            Op::Bin(op @ (BinOp::Min | BinOp::Max | BinOp::Emax)) => picks[i] = interval::bin(op, v(ins.a), v(ins.b)).1,
            Op::Select => picks[i] = interval::select(v(ins.a), v(ins.b), v(ins.c)).1,
            _ => {}
        }
        if tape.jumps.get(next) == Some(&(i as u32)) {
            next += 1;
            let args = run.args(i);
            let (y, x) = F::bounds(&args);
            let v = run.step(i, choices.as_deref_mut());
            if sides_of(tape, run, i, n, &args, y, x, v).is_some() {
                straddled.push(i);
            }
        } else {
            run.step(i, choices.as_deref_mut());
        }
    }
    if straddled.is_empty() {
        return;
    }
    let live = tape.live(&picks);
    if straddled.iter().any(|&j| live[j]) {
        forked(tape, run, 0, n, choices, &live);
    }
}

/// A floor's integers are its bound's ends rounded inward: a bound met with an
/// outward-rounded one may end between integers ([-5e-324, 1] for a floor of 0
/// or 1), and a side at -5e-324 would read atan2 near -pi, not pi.
#[inline(never)]
#[allow(clippy::too_many_arguments)]
fn jump_sides(tape: &Tape, ctx: &Ctx, i: usize, ins: &crate::tape::Ins, y: I, x: I, v: I, many: bool) -> Option<[I; 2]> {
    if fixed(tape, ctx, i) {
        return None;
    }
    match ins.op {
        Op::Un(UnOp::Floor) => {
            // + 0.0: one zero (the ceiling of -5e-324 is -0).
            let (lo, hi) = (v.lo.ceil() + 0.0, v.hi.floor() + 0.0);
            if hi - lo == 1.0 {
                return Some([I::point(lo), I::point(hi)]);
            }
            let whole = |k: f64| k.abs() < (1u64 << 52) as f64;
            (many && hi - lo > 1.0 && whole(lo) && whole(hi)).then(|| [I::new(lo, hi - 1.0), I::new(lo + 1.0, hi)])
        }
        Op::Bin(BinOp::Atan2) => {
            if !(x.hi < 0.0 && y.lo < 0.0 && y.hi >= 0.0) {
                return None;
            }
            let atan2 = |y: I| interval::bin(BinOp::Atan2, y, x).0;
            let below = atan2(I::new(0.0, -y.lo));
            Some([-below, atan2(I::new(0.0, y.hi))])
        }
        _ => None,
    }
}

pub(super) const PAIRED: usize = 4;

/// Whole turns counted in integers, so no sum of them rounds: a whole turn of
/// degrees, or atan2's branches, stay exact to the sine and cosine that read them.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) struct Gap {
    pub(super) v: I,
    pub(super) turns: i64,
}

impl Gap {
    pub(super) fn of(v: I) -> Gap {
        Gap { v, turns: 0 }
    }
    pub(super) fn bound(self) -> I {
        use std::f64::consts::TAU;
        if self.turns == 0 {
            return self.v;
        }
        let k = self.turns as f64;
        let k = if k as i128 == self.turns as i128 { I::point(k) } else { I::new(k.next_down(), k.next_up()) };
        interval::add_o(self.v, interval::mul_o(k, I::new(TAU, TAU.next_up())))
    }
    /// Shown in integers, not by a rounded quotient: 1e20 is 280 degrees past a turn.
    fn of_degrees(d: f64) -> Option<i64> {
        if !(d.is_finite() && d == d.trunc() && d.abs() < 1e38) {
            return None;
        }
        let d = d as i128;
        if d % 360 != 0 {
            return None;
        }
        i64::try_from(d / 360).ok()
    }
    fn degrees(turns: i64) -> Option<f64> {
        let d = 360 * turns as i128;
        let f = d as f64;
        (f as i128 == d).then_some(f)
    }
    pub(super) fn sum(op: BinOp, a: Gap, b: Gap) -> Gap {
        let turns = if op == BinOp::Add { a.turns.checked_add(b.turns) } else { a.turns.checked_sub(b.turns) };
        match turns {
            Some(turns) => Gap { v: interval::bin(op, a.v, b.v).0, turns },
            None => Gap::of(interval::bin(op, a.bound(), b.bound()).0),
        }
    }

    pub(super) fn exact(ins: &crate::tape::Ins, g: impl Fn(u32) -> Option<Gap>) -> Option<Gap> {
        let zero = I::point(0.0);
        let turns = |s: u32| g(s).map_or(0, |x| x.turns);
        let gap = |s: u32| g(s).unwrap_or(Gap::of(zero));
        match ins.op {
            Op::Un(UnOp::Rad) => {
                let x = gap(ins.a);
                if x.turns == 0
                    && x.v.lo == x.v.hi
                    && let Some(turns) = Gap::of_degrees(x.v.lo)
                {
                    return Some(Gap { v: zero, turns });
                }
                None
            }
            Op::Un(UnOp::Deg) if gap(ins.a).v == zero && turns(ins.a) != 0 => Gap::degrees(turns(ins.a)).map(|d| Gap::of(I::point(d))),
            Op::Un(UnOp::Sin | UnOp::Cos | UnOp::Tan) if gap(ins.a).v == zero => Some(Gap::of(zero)),
            Op::Bin(op @ (BinOp::Add | BinOp::Sub)) if turns(ins.a) != 0 || turns(ins.b) != 0 => Some(Gap::sum(op, gap(ins.a), gap(ins.b))),
            Op::Un(UnOp::Neg) if turns(ins.a) != 0 => Some(Gap::sum(BinOp::Sub, Gap::of(zero), gap(ins.a))),
            Op::Tag(_) | Op::Lipschitz | Op::Deriv(_) | Op::Read | Op::Real if turns(ins.a) != 0 => g(ins.a),
            _ => None,
        }
    }
}

pub(super) fn same_branches(tape: &Tape, i: usize) -> bool {
    let ins = &tape.ssa[i];
    Tape::strip_tags(&tape.ssa, ins.b) == Tape::strip_tags(&tape.ssa, ins.c)
}
