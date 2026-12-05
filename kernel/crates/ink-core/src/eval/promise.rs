use super::context::Ctx;
use super::range::interval_ins;
use crate::graph::Var;
use crate::interval::{self, I, add_o, sub_o};
use crate::tape::{Op, Tape};

/// Promise values hold throughout forks: a promise reads its own plain bounds
/// for this region and its centre, whatever a fork's side.
#[derive(Default)]
pub(super) struct Frames {
    pub(super) widths: Vec<f64>,
    values: Option<PromiseMemo>,
    promises_ok: Option<bool>,
}

impl Drop for Frames {
    fn drop(&mut self) {
        if let Some(mut values) = self.values.take() {
            let bytes = (values.at.bounds.capacity() + values.over.bounds.capacity()) * std::mem::size_of::<I>();
            if bytes <= 8 << 20 {
                values.at.read.fill(false);
                values.over.read.fill(false);
                values.walk.clear(); // a run a panic cut short leaves its walk
                let _ = PROMISE_MEMO.try_with(|scratch| scratch.set(values));
            }
        }
    }
}

#[derive(Default)]
struct PromiseMemo {
    over: PromiseValues,
    at: PromiseValues,
    walk: Vec<(u32, bool)>,
}

thread_local! {
    static PROMISE_MEMO: std::cell::Cell<PromiseMemo> = Default::default();
}

#[derive(Default)]
struct PromiseValues {
    bounds: Vec<I>,
    read: Vec<bool>,
}

impl PromiseValues {
    fn read(&mut self, tape: &Tape, ctx: &Ctx, b: [I; 3], root: u32, walk: &mut Vec<(u32, bool)>) -> I {
        let n = root as usize + 1;
        if self.bounds.len() < n {
            self.bounds.resize(n, I::point(0.0));
            self.read.resize(n, false);
        }
        if !self.read[root as usize] {
            walk.clear();
            walk.push((root, false));
            while let Some((j, operands_ready)) = walk.pop() {
                if self.read[j as usize] {
                    continue;
                }
                let ins = &tape.ssa[j as usize];
                if operands_ready {
                    self.bounds[j as usize] = cone_ins(tape, ctx, j, ins, &self.bounds, b);
                    self.read[j as usize] = true;
                } else {
                    let (args, k) = ins.args();
                    walk.push((j, true));
                    walk.extend(args[..k].iter().filter(|&&a| !self.read[a as usize]).map(|&a| (a, false)));
                }
            }
        }
        self.bounds[root as usize]
    }
}

/// (lipschitz k f) moves f by at most k times as far as its frame's coordinates,
/// so over the box f lies within k d of its value at the centre. Its formula's
/// bound can stay wide however small the box; this falls with it.
#[cold]
#[inline(never)]
pub(super) fn promised(tape: &Tape, ctx: &Ctx, i: usize, b: [I; 3], frames: &mut Frames) -> Option<I> {
    let centre = b.map(|x| I::point(x.mid()));
    if !centre.iter().all(|c| c.lo.is_finite()) {
        return None;
    }
    let values = frames.values.get_or_insert_with(|| PROMISE_MEMO.with(std::cell::Cell::take));
    let ins = tape.ssa[i];
    debug_assert!(matches!(ins.op, Op::Lipschitz), "a promise");
    let f = tape.ssa[ins.c as usize];
    let coords = [f.a, f.b, f.c];
    let k = values.over.read(tape, ctx, b, ins.b, &mut values.walk);
    if !(k.lo > 0.0 && promise_valid_cached(tape, ctx, i, b, &mut frames.promises_ok)) {
        return None;
    }
    let over = coords.map(|j| values.over.read(tape, ctx, b, j, &mut values.walk));
    let at = coords.map(|j| values.at.read(tape, ctx, centre, j, &mut values.walk));
    let d = interval::norm(std::array::from_fn(|j| interval::mag(sub_o(over[j], at[j]))));
    let r = interval::mul_up(k.hi, d);
    let f = add_o(values.at.read(tape, ctx, centre, ins.a, &mut values.walk), I::new(-r, r));
    f.is_finite().then_some(f)
}

fn cone_ins(tape: &Tape, ctx: &Ctx, j: u32, ins: &crate::tape::Ins, s: &[I], b: [I; 3]) -> I {
    match ins.op {
        Op::Lipschitz => s[ins.a as usize],
        _ => interval_ins(tape, ctx, j as usize, &tape.ssa, s, b, None, None, false),
    }
}

/// Fast check across a pass over one `(tape, ctx)`: when no promise cone contains a
/// dynamic op (`Select`, `Grid`, `Read`, `CornerReach`), every non-spatial value in
/// every non-leaping promise cone is verified once; if all are finite and defined,
/// every non-leaping promise in the tape holds.
pub(super) fn promise_valid_cached(tape: &Tape, ctx: &Ctx, i: usize, b: [I; 3], cache: &mut Option<bool>) -> bool {
    if tape.promise_leaps(i) {
        return false;
    }
    if tape.promise_always_real(i) {
        return true;
    }
    let all_ok = *cache.get_or_insert_with(|| all_non_leaping_real(tape, ctx));
    if all_ok {
        return true;
    }
    promise_valid(tape, ctx, i, b)
}

fn all_non_leaping_real(tape: &Tape, ctx: &Ctx) -> bool {
    let Some(check) = tape.promise_non_spatial_check() else {
        return false;
    };
    if check.is_empty() {
        return true;
    }
    let b = [I::point(0.0); 3];
    let (mut s, mut f) = PROMISE_SLOTS.with(std::cell::Cell::take);
    if s.len() < tape.ssa.len() {
        s.resize(tape.ssa.len(), I::point(0.0));
        f.resize(tape.ssa.len(), 0);
    }
    let mut ok = true;
    for &j in check {
        let j = j as usize;
        let ins = tape.ssa[j];
        let v = cone_ins(tape, ctx, j as u32, &ins, &s, b);
        s[j] = v;
        let fl = real_flags(&ins, |k| s[k as usize], &f, v);
        f[j] = fl;
        if fl & UNREAL != 0 {
            ok = false;
            break;
        }
    }
    PROMISE_SLOTS.with(|c| c.set((s, f)));
    ok
}

/// Every bound that trusts a promise asks this.
pub(super) fn promise_valid(tape: &Tape, ctx: &Ctx, i: usize, b: [I; 3]) -> bool {
    // k read at the frame's image bounds no slope along a way that leaves it.
    if tape.promise_leaps(i) {
        return false;
    }
    if tape.promise_always_real(i) {
        return true;
    }
    let p = tape.promise(i);
    // Taken out of the thread's scratch while in use: a nested call takes an empty
    // one.
    let (mut s, mut f) = PROMISE_SLOTS.with(std::cell::Cell::take);
    if s.len() < tape.ssa.len() {
        s.resize(tape.ssa.len(), I::point(0.0));
        f.resize(tape.ssa.len(), 0);
    }
    for (n, &j) in p.ins.iter().enumerate() {
        let ins = tape.ssa[j as usize];
        let j = j as usize;
        s[j] = I::point(0.0);
        if p.cond[n] || real_flags(&ins, |k| s[k as usize], &f, I::point(0.0)) & SPATIAL == 0 {
            s[j] = cone_ins(tape, ctx, j as u32, &ins, &s, b);
        }
        f[j] = real_flags(&ins, |k| s[k as usize], &f, s[j]);
    }
    let ins = tape.ssa[i];
    let holds = (f[ins.a as usize] | f[ins.b as usize] | f[ins.c as usize]) & UNREAL == 0;
    PROMISE_SLOTS.with(|c| c.set((s, f)));
    holds
}

thread_local! {
    static PROMISE_SLOTS: std::cell::Cell<(Vec<I>, Vec<u8>)> = const { std::cell::Cell::new((Vec::new(), Vec::new())) };
}

// `real_flags`: the value reads x, y or z; or, in space alone, it is not the
// real number it stands for.
const SPATIAL: u8 = 1;
const UNREAL: u8 = 2;

/// A promise holds for its constants as computed in real numbers: one infinite
/// or of an undefined case is not (a param at 1e200 made k = 1 + inf / inf).
fn real_flags(ins: &crate::tape::Ins, s: impl Fn(u32) -> I, f: &[u8], v: I) -> u8 {
    let (args, n) = ins.args();
    let of = |k: usize| f[args[k] as usize];
    let mut out = match ins.op {
        Op::Var(Var::X | Var::Y | Var::Z) => return SPATIAL,
        Op::Select => {
            let c = s(ins.a);
            of(0)
                | if c.hi < 0.0 {
                    of(1)
                } else if c.lo >= 0.0 {
                    of(2)
                } else {
                    of(1) | of(2)
                }
        }
        _ => (0..n).fold(0, |acc, k| acc | of(k)),
    };
    if out & SPATIAL == 0 {
        let arg = |k: usize| {
            let r = s(args[k]);
            [r.lo, r.hi]
        };
        let undefined = match ins.op {
            Op::Un(op) => crate::graph::undefined_un_over(op, arg(0)).is_some(),
            Op::Bin(op) => crate::graph::undefined_bin_over(op, arg(0), arg(1)).is_some(),
            _ => false,
        };
        if undefined || !v.is_finite() {
            out |= UNREAL;
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::graph::{BinOp, Graph, UnOp};

    #[test]
    fn cached_promise_validity_matches_direct_check() {
        let mut g = Graph::new();
        let p = g.var(Var::Param(0));
        let (x, y) = (g.var(Var::X), g.var(Var::Y));
        let sx = g.un(UnOp::Square, x);
        let sy = g.un(UnOp::Square, y);
        let s = g.add(sx, sy);
        let d = g.un(UnOp::Sqrt, s);
        let one = g.constant(1.0);
        let r = g.bin(BinOp::Div, one, p);
        let f = g.sub(d, r);
        let lip = g.lipschitz(f, one);
        let tape = Tape::new(&g, lip);
        let lip_idx = tape.ssa.iter().position(|ins| matches!(ins.op, Op::Lipschitz)).expect("lipschitz");
        let b = [I::new(-1.0, 1.0), I::new(-1.0, 1.0), I::new(-1.0, 1.0)];
        for val in [2.0, 0.0, f64::INFINITY] {
            let ctx = Ctx::new(0.0, vec![val]);
            let mut cache = None;
            let cached_a = promise_valid_cached(&tape, &ctx, lip_idx, b, &mut cache);
            let cached_b = promise_valid_cached(&tape, &ctx, lip_idx, b, &mut cache);
            let direct = promise_valid(&tape, &ctx, lip_idx, b);
            assert_eq!(cached_a, direct, "val={val}");
            assert_eq!(cached_b, direct, "val={val}");
            assert_eq!(direct, val == 2.0, "val={val}");
        }
    }
}
