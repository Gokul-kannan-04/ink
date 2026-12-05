use super::context::Ctx;
use super::corner::corner_reach_point;
use crate::V3;
use crate::graph::{BinOp, UnOp, Var, bin_f64, un_f64};
use crate::tape::{Op, Tape};

pub fn provenance(tape: &Tape, ctx: &Ctx, p: V3) -> Vec<u32> {
    let v = values(tape, ctx, p);
    names_on(tape, |ins| {
        let (a, b, c) = (ins.a as usize, ins.b as usize, ins.c as usize);
        let tie = |first: usize, second: usize| match (holds(tape, &v, first, second), holds(tape, &v, second, first)) {
            (Holds::Computed, _) | (_, Holds::Plain) => second,
            _ => first,
        };
        match ins.op {
            Op::Bin(BinOp::Min | BinOp::Max | BinOp::Emax) if v[a] == v[b] => Follow::One(tie(a, b)),
            Op::Bin(BinOp::Min) => Follow::One(if v[a] <= v[b] || v[b].is_nan() { a } else { b }),
            Op::Bin(BinOp::Max | BinOp::Emax) => Follow::One(if v[a] >= v[b] || v[b].is_nan() { a } else { b }),
            Op::Select => Follow::One(if v[a] < 0.0 { b } else { c }),
            _ => Follow::All,
        }
    })
}

pub fn decided_names(tape: &Tape, ctx: &Ctx, p: V3, reach: f64) -> Vec<u32> {
    let corners: [V3; 4] = [[1.0, 1.0, 1.0], [1.0, -1.0, -1.0], [-1.0, 1.0, -1.0], [-1.0, -1.0, 1.0]];
    let mut pts = [p; 5];
    for (k, d) in corners.iter().enumerate() {
        pts[k + 1] = std::array::from_fn(|j| p[j] + reach * d[j]);
    }
    let mut all = vec![[0.0f64; 5]; tape.ssa.len()];
    values_lanes(tape, ctx, &pts, &mut all);
    let v: Vec<f64> = all.iter().map(|x| x[0]).collect();
    // Each corner is sqrt 3 reach away; a gradient's component along one is at
    // least 1 / sqrt 3 of it.
    let slope = |i: usize| all[i][1..].iter().map(|&w| (w - v[i]).abs()).fold(0.0, f64::max) / reach;
    names_on(tape, |ins| {
        let (a, b, c) = (ins.a as usize, ins.b as usize, ins.c as usize);
        let side = |first: bool| {
            let lost = if first { b } else { a };
            if !((v[a] - v[b]).abs() > reach * slope(lost)) { Follow::All } else { Follow::One(if first { a } else { b }) }
        };
        match ins.op {
            Op::Bin(BinOp::Min | BinOp::Max | BinOp::Emax) if v[a] == v[b] && holds(tape, &v, a, b) == Holds::Computed => Follow::One(b),
            Op::Bin(BinOp::Min | BinOp::Max | BinOp::Emax) if v[a] == v[b] && holds(tape, &v, b, a) == Holds::Computed => Follow::One(a),
            Op::Bin(BinOp::Min) => side(v[a] < v[b]),
            Op::Bin(BinOp::Max | BinOp::Emax) => side(v[a] > v[b]),
            Op::Bin(BinOp::Mul) => match (v[a] != 0.0, v[b] != 0.0) {
                (true, true) => Follow::All,
                (false, false) => Follow::None,
                (a_on, _) => Follow::One(if a_on { b } else { a }),
            },
            Op::Select => Follow::One(if v[a] < 0.0 { b } else { c }),
            _ => Follow::All,
        }
    })
}

#[derive(Clone, Copy, PartialEq)]
enum Holds {
    No,
    Plain,
    Computed,
}

fn holds(tape: &Tape, v: &[f64], from: usize, to: usize) -> Holds {
    holds_in(tape, v, from, to, &mut std::collections::HashMap::new())
}

fn holds_in(tape: &Tape, v: &[f64], from: usize, to: usize, memo: &mut std::collections::HashMap<usize, Holds>) -> Holds {
    if from == to {
        return Holds::Plain;
    }
    if from < to {
        return Holds::No;
    }
    if let Some(&h) = memo.get(&from) {
        return h;
    }
    let ins = &tape.ssa[from];
    let (a, b, c) = (ins.a as usize, ins.b as usize, ins.c as usize);
    let h = match ins.op {
        Op::Tag(_) | Op::Real | Op::Lipschitz | Op::Deriv(_) => holds_in(tape, v, a, to, memo),
        Op::Bin(BinOp::Min | BinOp::Max | BinOp::Emax) if v[a] == v[b] => match (holds_in(tape, v, a, to, memo), holds_in(tape, v, b, to, memo)) {
            (Holds::Plain, _) | (_, Holds::Plain) => Holds::Plain,
            (Holds::Computed, _) | (_, Holds::Computed) => Holds::Computed,
            _ => Holds::No,
        },
        Op::Bin(BinOp::Min) => holds_in(tape, v, if v[a] < v[b] { a } else { b }, to, memo),
        Op::Bin(BinOp::Max | BinOp::Emax) => holds_in(tape, v, if v[a] > v[b] { a } else { b }, to, memo),
        Op::Select => holds_in(tape, v, if v[a] < 0.0 { b } else { c }, to, memo),
        _ if reads(tape, from, to) => Holds::Computed,
        _ => Holds::No,
    };
    memo.insert(from, h);
    h
}

fn reads(tape: &Tape, from: usize, to: usize) -> bool {
    let mut stack = vec![from];
    let mut seen = std::collections::HashSet::new();
    while let Some(i) = stack.pop() {
        let (args, k) = tape.ssa[i].args();
        for &j in &args[..k] {
            let j = j as usize;
            if j == to {
                return true;
            }
            if j > to && seen.insert(j) {
                stack.push(j);
            }
        }
    }
    false
}

pub(super) fn values(tape: &Tape, ctx: &Ctx, p: V3) -> Vec<f64> {
    let mut v = vec![[0.0f64; 1]; tape.ssa.len()];
    values_lanes(tape, ctx, &[p], &mut v);
    v.into_iter().map(|[x]| x).collect()
}

pub fn names_on_paths(tape: &Tape) -> Vec<u32> {
    names_on(tape, |_| Follow::All)
}

enum Follow {
    All,
    One(usize),
    None,
}

fn names_on(tape: &Tape, pick: impl Fn(&crate::tape::Ins) -> Follow) -> Vec<u32> {
    let n = tape.ssa.len();
    let mut out = Vec::new();
    let mut seen = vec![false; n];
    let mut stack = vec![n - 1];
    while let Some(i) = stack.pop() {
        if seen[i] {
            continue;
        }
        seen[i] = true;
        let ins = &tape.ssa[i];
        let (a, b, c) = (ins.a as usize, ins.b as usize, ins.c as usize);
        match pick(ins) {
            Follow::One(k) => {
                stack.push(k);
                continue;
            }
            Follow::None => continue,
            Follow::All => {}
        }
        match ins.op {
            Op::Tag(t) => {
                if !out.contains(&t) {
                    out.push(t);
                }
                if !tape.opaque.contains(&t) {
                    stack.push(a);
                }
            }
            Op::Select => stack.extend([c, b]),
            Op::Un(_) | Op::Lipschitz | Op::Read | Op::Deriv(_) | Op::Real => stack.push(a),
            Op::Grid(..) => stack.extend([c, b, a]),
            Op::Bin(_) => stack.extend([b, a]),
            Op::Const(_) | Op::Var(_) | Op::Frame | Op::Within(_) | Op::CornerReach(..) => {}
        }
    }
    out
}

#[derive(Clone, Debug)]
pub struct Undefined {
    pub what: &'static str,
    pub ins: usize,
    pub name: Option<u32>,
    pub count: usize,
    pub at: V3,
}

pub fn undefined_cases(tape: &Tape, ctx: &Ctx, pts: &[V3]) -> Vec<Undefined> {
    let n = tape.ssa.len();
    let mut owner: Vec<Option<u32>> = vec![None; n];
    for i in (0..n).rev() {
        let ins = &tape.ssa[i];
        let mine = if let Op::Tag(t) = ins.op { Some(t) } else { owner[i] };
        let (args, k) = ins.args();
        for &a in &args[..k] {
            if owner[a as usize].is_none() {
                owner[a as usize] = mine;
            }
        }
    }
    use rayon::prelude::*;
    let mut found = if n >= 1024 && pts.len() >= 128 {
        // Combined in sample order to keep the first witness and the order of ties.
        let chunks: Vec<_> = pts.par_chunks(64).map(|pts| undefined_chunk(tape, ctx, pts, &owner)).collect();
        let mut found: Vec<Undefined> = Vec::new();
        for u in chunks.into_iter().flatten() {
            if let Some(first) = found.iter_mut().find(|v| v.ins == u.ins && v.what == u.what) {
                first.count += u.count;
            } else {
                found.push(u);
            }
        }
        found
    } else {
        undefined_chunk(tape, ctx, pts, &owner)
    };
    found.sort_by_key(|u| std::cmp::Reverse(u.count));
    found
}

const W: usize = 16;
const _: () = assert!(W <= 64);

fn undefined_chunk(tape: &Tape, ctx: &Ctx, pts: &[V3], owner: &[Option<u32>]) -> Vec<Undefined> {
    let n = tape.ssa.len();
    let mut found: Vec<Undefined> = Vec::new();
    let mut v = vec![[0.0f64; W]; n];
    let mut bad: Vec<(usize, usize, &'static str)> = Vec::new();
    let mut active = vec![0u64; n];
    for chunk in pts.chunks(W) {
        let lanes = chunk.len();
        values_lanes(tape, ctx, chunk, &mut v);
        active.iter_mut().for_each(|x| *x = 0);
        active[n - 1] = u64::MAX >> (64 - lanes);
        for i in (0..n).rev() {
            let m = active[i];
            if m == 0 {
                continue;
            }
            let ins = &tape.ssa[i];
            let (a, b, c) = (ins.a as usize, ins.b as usize, ins.c as usize);
            match ins.op {
                Op::Bin(op) => each(m, |k| {
                    if let Some(what) = crate::graph::undefined_bin(op, v[a][k], v[b][k]) {
                        bad.push((k, i, what));
                    }
                }),
                Op::Un(op) => each(m, |k| {
                    if let Some(what) = crate::graph::undefined_un(op, v[a][k]) {
                        bad.push((k, i, what));
                    }
                }),
                _ => {}
            }
            match ins.op {
                Op::Select => {
                    let below = mask(lanes, |k| v[a][k] < 0.0);
                    active[a] |= m;
                    active[b] |= m & below;
                    active[c] |= m & !below;
                }
                Op::Bin(BinOp::Min) => {
                    active[a] |= m & mask(lanes, |k| v[a][k] <= v[b][k]);
                    active[b] |= m & mask(lanes, |k| v[b][k] <= v[a][k]);
                }
                Op::Bin(BinOp::Max) => {
                    active[a] |= m & mask(lanes, |k| v[a][k] >= v[b][k]);
                    active[b] |= m & mask(lanes, |k| v[b][k] >= v[a][k]);
                }
                _ => {
                    let (args, k) = ins.args();
                    args[..k].iter().for_each(|&x| active[x as usize] |= m);
                }
            }
        }
        bad.sort_unstable_by_key(|&(k, i, _)| (k, i));
        for (k, i, what) in bad.drain(..) {
            match found.iter_mut().find(|u| u.ins == i && u.what == what) {
                Some(u) => u.count += 1,
                None => found.push(Undefined { what, ins: i, name: owner[i], count: 1, at: chunk[k] }),
            }
        }
    }
    found
}

#[inline(always)]
fn fill<const N: usize>(r: &mut [f64; N], f: impl Fn(usize) -> f64) {
    (0..N).for_each(|k| r[k] = f(k));
}

#[inline(always)]
fn each(mut m: u64, mut f: impl FnMut(usize)) {
    while m != 0 {
        f(m.trailing_zeros() as usize);
        m &= m - 1;
    }
}

#[inline(always)]
fn mask(lanes: usize, f: impl Fn(usize) -> bool) -> u64 {
    (0..lanes).fold(0, |m, k| m | ((f(k) as u64) << k))
}

fn values_lanes<const N: usize>(tape: &Tape, ctx: &Ctx, pts: &[V3], v: &mut [[f64; N]]) {
    let at = |k: usize| pts[k.min(pts.len() - 1)];
    for (i, ins) in tape.ssa.iter().enumerate() {
        let (a, b, c) = (ins.a as usize, ins.b as usize, ins.c as usize);
        let (before, rest) = v.split_at_mut(i);
        let r = &mut rest[0];
        match ins.op {
            Op::Const(x) => *r = [x; N],
            Op::Var(Var::X) => fill(r, |k| at(k)[0]),
            Op::Var(Var::Y) => fill(r, |k| at(k)[1]),
            Op::Var(Var::Z) => fill(r, |k| at(k)[2]),
            Op::Var(Var::T) => *r = [ctx.t; N],
            Op::Var(Var::Param(k)) => *r = [ctx.params[k as usize]; N],
            Op::Un(op) => {
                let x = &before[a];
                match op {
                    UnOp::Neg => (0..N).for_each(|k| r[k] = un_f64(UnOp::Neg, x[k])),
                    UnOp::Abs => (0..N).for_each(|k| r[k] = un_f64(UnOp::Abs, x[k])),
                    UnOp::Sqrt => (0..N).for_each(|k| r[k] = un_f64(UnOp::Sqrt, x[k])),
                    UnOp::Square => (0..N).for_each(|k| r[k] = un_f64(UnOp::Square, x[k])),
                    _ => (0..N).for_each(|k| r[k] = un_f64(op, x[k])),
                }
            }
            Op::Bin(op) => {
                let (x, y) = (&before[a], &before[b]);
                match op {
                    BinOp::Add => (0..N).for_each(|k| r[k] = bin_f64(BinOp::Add, x[k], y[k])),
                    BinOp::Sub => (0..N).for_each(|k| r[k] = bin_f64(BinOp::Sub, x[k], y[k])),
                    BinOp::Mul => (0..N).for_each(|k| r[k] = bin_f64(BinOp::Mul, x[k], y[k])),
                    BinOp::Div => (0..N).for_each(|k| r[k] = bin_f64(BinOp::Div, x[k], y[k])),
                    BinOp::Min => (0..N).for_each(|k| r[k] = bin_f64(BinOp::Min, x[k], y[k])),
                    BinOp::Max => (0..N).for_each(|k| r[k] = bin_f64(BinOp::Max, x[k], y[k])),
                    _ => (0..N).for_each(|k| r[k] = bin_f64(op, x[k], y[k])),
                }
            }
            Op::Select => {
                let (x, y, z) = (&before[a], &before[b], &before[c]);
                (0..N).for_each(|k| r[k] = if x[k] < 0.0 { y[k] } else { z[k] });
            }
            Op::Tag(_) | Op::Lipschitz | Op::Read | Op::Deriv(_) | Op::Real => *r = before[a],
            Op::Within(_) => *r = before[c],
            Op::Frame => *r = [0.0; N],
            Op::Grid(gi, m) => {
                let g = &tape.grids[gi as usize];
                fill(r, |k| g.component([before[a][k], before[b][k], before[c][k]], m));
            }
            Op::CornerReach(fa, fb) => {
                let f = &tape.ssa[b];
                let (ta, tb) = (&tape.forms[fa as usize], &tape.forms[fb as usize]);
                fill(r, |k| {
                    if before[c][k] < 0.0 {
                        let q = [before[f.a as usize][k], before[f.b as usize][k], before[f.c as usize][k]];
                        corner_reach_point(ta, tb, ctx, before[a][k], q)
                    } else {
                        0.0
                    }
                });
            }
        }
    }
}
