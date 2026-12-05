use super::{Ins, Op, Tape};
use crate::graph::{BinOp, UnOp, Var};
use std::cmp::Reverse;
use std::collections::BinaryHeap;

/// An instruction is monotone where its value reaches the output only through
/// operations reading it once whose bounds are its ends mapped, all one way: a
/// bound from the hull of two bounds is then the hull of each's, so a jump's
/// sides join there without loss. A value read again through a negation is not.
#[derive(Clone, Debug)]
pub(super) struct Joins {
    rejoin: Vec<u32>,
    forked: u64,
}

#[inline(always)]
fn uses_with(ssa: &[Ins], extra: &[u32], i: usize) -> ([u32; 6], usize) {
    let (mut u, k) = Tape::reads(ssa, i);
    if let Some(&c) = extra.get(i)
        && c != u32::MAX
    {
        u[k] = c;
        return (u, k + 1);
    }
    (u, k)
}

fn join_of(
    ssa: &[Ins],
    extra: &[u32],
    last: &[u32],
    monotone: &[bool],
    off: &[u32],
    users: &[u32],
    dep: &mut [bool],
    visited: &mut Vec<u32>,
    heap: &mut BinaryHeap<Reverse<u32>>,
    j: usize,
) -> usize {
    let n = ssa.len();
    if monotone[j] {
        return j;
    }
    dep[j] = true;
    visited.push(j as u32);
    let mut live = 1usize;
    let mut at = n - 1;
    heap.clear();
    for &u in &users[off[j] as usize..off[j + 1] as usize] {
        heap.push(Reverse(u));
    }
    while let Some(Reverse(iu)) = heap.pop() {
        let i = iu as usize;
        if dep[i] {
            continue;
        }
        let (args, k) = uses_with(ssa, extra, i);
        for (m, &a) in args[..k].iter().enumerate() {
            let a = a as usize;
            if dep[a] && !args[..m].contains(&args[m]) && last[a] as usize == i {
                live -= 1;
            }
        }
        dep[i] = true;
        visited.push(iu);
        live += 1;
        if live == 1 && monotone[i] {
            at = i;
            break;
        }
        for &u in &users[off[i] as usize..off[i + 1] as usize] {
            heap.push(Reverse(u));
        }
    }
    for x in visited.drain(..) {
        dep[x as usize] = false;
    }
    at
}

fn join_of_scan(ssa: &[Ins], extra: &[u32], last: &[u32], monotone: &[bool], dep: &mut [bool], j: usize) -> usize {
    let n = ssa.len();
    if monotone[j] {
        return j;
    }
    dep[j] = true;
    let (mut live, mut at) = (1usize, n - 1);
    for i in j + 1..n {
        let (args, k) = uses_with(ssa, extra, i);
        let mut reads = false;
        for (m, &a) in args[..k].iter().enumerate() {
            let a = a as usize;
            if dep[a] {
                reads = true;
                if !args[..m].contains(&args[m]) && last[a] as usize == i {
                    live -= 1;
                }
            }
        }
        if !reads {
            continue;
        }
        dep[i] = true;
        live += 1;
        if live == 1 && monotone[i] {
            at = i;
            break;
        }
    }
    dep[j..=at].fill(false);
    at
}

#[cfg(test)]
pub(super) fn rejoins(ssa: &[Ins], jumps: &[u32], monotone: &[bool]) -> Vec<u32> {
    let mut extra = Vec::new();
    for (i, ins) in ssa.iter().enumerate() {
        let c = match ins.op {
            Op::Bin(BinOp::Min | BinOp::Max) => Tape::apart_of(ssa, i).map(|(c, _)| c),
            Op::Bin(BinOp::Sub) => Tape::remainder_of(ssa, i),
            _ => None,
        };
        if let Some(c) = c {
            if extra.is_empty() {
                extra.resize(ssa.len(), u32::MAX);
            }
            extra[i] = c;
        }
    }
    rejoins_with(ssa, jumps, monotone, &extra)
}

fn rejoins_with(ssa: &[Ins], jumps: &[u32], monotone: &[bool], extra: &[u32]) -> Vec<u32> {
    let n = ssa.len();
    let mut last = vec![0u32; n];
    if jumps.len() < 4 {
        for i in 0..n {
            let (args, k) = uses_with(ssa, extra, i);
            for &a in &args[..k] {
                last[a as usize] = i as u32;
            }
        }
        last[n - 1] = u32::MAX;
        let (mut rejoin, mut dep) = (vec![0u32; n], vec![false; n]);
        for &j in jumps {
            rejoin[j as usize] = join_of_scan(ssa, extra, &last, monotone, &mut dep, j as usize) as u32;
        }
        return rejoin;
    }
    let mut deg = vec![0u32; n];
    let mut total = 0usize;
    for i in 0..n {
        let (args, k) = uses_with(ssa, extra, i);
        for (m, &a) in args[..k].iter().enumerate() {
            if !args[..m].contains(&a) {
                last[a as usize] = i as u32;
                deg[a as usize] += 1;
                total += 1;
            }
        }
    }
    last[n - 1] = u32::MAX;
    let mut off = vec![0u32; n + 1];
    for i in 0..n {
        off[i + 1] = off[i] + deg[i];
    }
    let mut cur = off[..n].to_vec();
    let mut users = vec![0u32; total];
    for i in 0..n {
        let (args, k) = uses_with(ssa, extra, i);
        for (m, &a) in args[..k].iter().enumerate() {
            if !args[..m].contains(&a) {
                let p = cur[a as usize] as usize;
                users[p] = i as u32;
                cur[a as usize] = (p + 1) as u32;
            }
        }
    }
    let (mut rejoin, mut dep) = (vec![0u32; n], vec![false; n]);
    let (mut visited, mut heap) = (Vec::new(), BinaryHeap::new());
    for &j in jumps {
        rejoin[j as usize] = join_of(ssa, extra, &last, monotone, &off, &users, &mut dep, &mut visited, &mut heap, j as usize) as u32;
    }
    rejoin
}

fn forked_steps(jumps: &[u32], rejoin: &[u32], from: usize, to: usize) -> u64 {
    let (mut steps, mut i) = (0u64, from);
    for &j in &jumps[jumps.partition_point(|&j| (j as usize) < from)..] {
        let (j, r) = (j as usize, rejoin[j as usize] as usize);
        if j >= to {
            break;
        }
        if j >= i && r > j && r < to {
            steps = steps.saturating_add((j + 1 - i) as u64).saturating_add(forked_steps(jumps, rejoin, j + 1, r + 1).saturating_mul(2));
            i = r + 1;
        }
    }
    steps.saturating_add((to - i) as u64)
}

fn ends_mapped(ssa: &[Ins], u: usize, a: u32) -> bool {
    let ins = &ssa[u];
    let (args, k) = ins.args();
    if args[..k].iter().filter(|&&x| x == a).count() != 1 {
        return false;
    }
    let constant = |x: u32| matches!(ssa[x as usize].op, Op::Const(c) if !c.is_nan());
    match ins.op {
        Op::Bin(BinOp::Add | BinOp::Sub | BinOp::Min | BinOp::Max | BinOp::Emax) => true,
        Op::Bin(BinOp::Mul) => constant(if ins.a == a { ins.b } else { ins.a }),
        Op::Bin(BinOp::Div) => ins.a == a && constant(ins.b),
        Op::Un(UnOp::Neg | UnOp::Sqrt | UnOp::Exp | UnOp::Floor) | Op::Tag(_) | Op::Real => true,
        Op::Select => ins.a != a || (constant(ins.b) && constant(ins.c)),
        Op::Lipschitz => ins.a == a,
        _ => false,
    }
}

fn way_of(ssa: &[Ins], u: usize, a: u32) -> i8 {
    if !ends_mapped(ssa, u, a) {
        return 0;
    }
    let ins = &ssa[u];
    let value = |x: u32| match ssa[x as usize].op {
        Op::Const(c) => c,
        _ => 0.0,
    };
    let sign = |x: u32| match value(x) {
        c if c > 0.0 => 1,
        c if c < 0.0 => -1,
        _ => 0,
    };
    match ins.op {
        Op::Select if ins.a == a => match value(ins.c) - value(ins.b) {
            d if d > 0.0 => 1,
            d if d < 0.0 => -1,
            _ => 0,
        },
        Op::Bin(BinOp::Sub) if ins.b == a => -1,
        Op::Un(UnOp::Neg) => -1,
        Op::Bin(BinOp::Mul) => sign(if ins.a == a { ins.b } else { ins.a }),
        Op::Bin(BinOp::Div) => sign(ins.b),
        _ => 1,
    }
}

impl Tape {
    fn extra_uses(&self) -> Vec<u32> {
        if self.apart.is_empty() && self.remainders.is_empty() {
            return Vec::new();
        }
        let mut extra = vec![u32::MAX; self.ssa.len()];
        for &(i, _, _) in &self.apart {
            if let Some((c, _)) = Self::apart_of(&self.ssa, i as usize) {
                extra[i as usize] = c;
            }
        }
        for &(i, _) in &self.remainders {
            if let Some(p) = Self::remainder_of(&self.ssa, i as usize) {
                extra[i as usize] = p;
            }
        }
        extra
    }

    fn ways_with(&self, extra: &[u32]) -> Vec<Option<i8>> {
        let (ssa, n) = (&self.ssa, self.ssa.len());
        let mut way = vec![None::<i8>; n];
        if n > 0 {
            way[n - 1] = Some(1);
        }
        for u in (0..n).rev() {
            let w = way[u].unwrap_or(0);
            let (args, k) = uses_with(ssa, extra, u);
            for &a in &args[..k] {
                let by = if w == 0 { 0 } else { w * way_of(ssa, u, a) };
                let a = a as usize;
                way[a] = Some(match way[a] {
                    Some(x) if x != by => 0,
                    _ => by,
                });
            }
        }
        way
    }

    pub fn param_way(&self, k: u32) -> Option<i8> {
        let extra = self.extra_uses();
        let ways = self.ways_with(&extra);
        self.ssa.iter().zip(&ways).filter(|(i, _)| matches!(i.op, Op::Var(Var::Param(p)) if p == k)).fold(None, |acc, (_, &w)| match (acc, w.unwrap_or(0)) {
            (None, w) => Some(w),
            (Some(a), w) if a == w => Some(a),
            _ => Some(0),
        })
    }

    fn joins(&self) -> &Joins {
        self.joins.get_or_init(|| {
            let ssa = &self.ssa;
            if self.jumps.is_empty() {
                return Joins { rejoin: vec![0; ssa.len()], forked: ssa.len() as u64 };
            }
            let extra = self.extra_uses();
            let monotone: Vec<bool> = self.ways_with(&extra).iter().map(|w| w.is_some_and(|w| w != 0)).collect();
            let rejoin = rejoins_with(ssa, &self.jumps, &monotone, &extra);
            let forked = forked_steps(&self.jumps, &rejoin, 0, ssa.len());
            Joins { rejoin, forked }
        })
    }

    pub fn rejoin(&self, j: usize) -> usize {
        self.joins().rejoin[j] as usize
    }

    pub fn forked_steps(&self) -> u64 {
        self.joins().forked
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::graph::Graph;

    #[test]
    fn sparse_rejoins_matches_linear_scan_on_multi_jump_tape() {
        let mut g = Graph::new();
        let (x, y) = (g.var(Var::X), g.var(Var::Y));
        let base = g.bin(BinOp::Atan2, y, x);
        let mut acc = g.constant(f64::INFINITY);
        for k in 0..6 {
            let off = g.constant(k as f64 * 0.5);
            let shifted = g.sub(base, off);
            let s = g.un(UnOp::Sin, shifted);
            let c = g.un(UnOp::Cos, shifted);
            let wrapped = g.bin(BinOp::Atan2, s, c);
            let d = g.sub(wrapped, off);
            let sq = g.un(UnOp::Square, d);
            let f = g.un(UnOp::Floor, sq);
            acc = g.min(acc, f);
        }
        let tape = Tape::new(&g, acc);
        assert!(tape.jumps.len() >= 6);
        let extra = tape.extra_uses();
        let monotone: Vec<bool> = tape.ways_with(&extra).iter().map(|w| w.is_some_and(|w| w != 0)).collect();
        let sparse = rejoins_with(&tape.ssa, &tape.jumps, &monotone, &extra);
        let n = tape.ssa.len();
        let mut last = vec![0u32; n];
        for i in 0..n {
            let (args, k) = uses_with(&tape.ssa, &extra, i);
            for &a in &args[..k] {
                last[a as usize] = i as u32;
            }
        }
        last[n - 1] = u32::MAX;
        let (mut scan, mut dep) = (vec![0u32; n], vec![false; n]);
        for &j in &tape.jumps {
            scan[j as usize] = join_of_scan(&tape.ssa, &extra, &last, &monotone, &mut dep, j as usize) as u32;
        }
        assert_eq!(sparse, scan);
        assert_eq!(rejoins(&tape.ssa, &tape.jumps, &monotone), sparse);
    }
}
