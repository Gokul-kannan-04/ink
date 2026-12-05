use super::{Ins, Op, Tape, kept};
use crate::graph::{BinOp, UnOp};
use crate::interval::I;

/// From one measurement: an AndyMark wheel's mass held 39 GB keeping every box's
/// own tape, and 24.9, 21.8 and 7.5 GB at 3/4, 1/2 and 1/4 (438, 672, 879 s),
/// over 20 minutes always sharing; the catalog's sample took 704, 683 and 701 s
/// at all, 1/2 and 1/4, 1,392 s always sharing. 1/4 kept that mass under 16 GB.
pub const OWN_TAPE_AT_MOST: f64 = 0.25;

pub const BOTH: u8 = 0;
pub const FIRST: u8 = 1;
pub const SECOND: u8 = 2;

impl Tape {
    /// The tape simplified by them has the output's sign (below, at or above 0) at
    /// every point of the region, not its value.
    pub fn sign_choices(&self, vals: &[I], choices: &mut [u8]) -> bool {
        let n = self.ssa.len();
        // 0 not reached yet (dead, if never), 1 its sign reaching the output's, 2 not.
        let mut way = vec![0u8; n];
        way[n - 1] = 1;
        let mut any = false;
        for i in (0..n).rev() {
            let (ins, w) = (&self.ssa[i], way[i]);
            if w == 0 {
                continue;
            }
            let (a, b) = (vals[ins.a as usize], vals[ins.b as usize]);
            let pick = match ins.op {
                _ if w != 1 => None,
                Op::Bin(BinOp::Min) if b.lo > 0.0 && !(a.lo > 0.0) => Some(ins.a),
                Op::Bin(BinOp::Min) if a.lo > 0.0 && !(b.lo > 0.0) => Some(ins.b),
                Op::Bin(BinOp::Max | BinOp::Emax) if b.hi < 0.0 && !(a.hi < 0.0) => Some(ins.a),
                Op::Bin(BinOp::Max | BinOp::Emax) if a.hi < 0.0 && !(b.hi < 0.0) => Some(ins.b),
                _ => None,
            };
            if let Some(k) = pick {
                choices[i] = if k == ins.a { FIRST } else { SECOND };
                any = true;
                way[k as usize] = way[k as usize].max(1);
                continue;
            }
            let (args, k) = Self::reads(&self.ssa, i);
            for &x in &args[..k] {
                let keeps = w == 1
                    && match ins.op {
                        Op::Bin(BinOp::Min | BinOp::Max | BinOp::Emax) | Op::Un(UnOp::Neg) | Op::Tag(_) => true,
                        Op::Bin(BinOp::Mul) => ins.a != ins.b && vals[if x == ins.a { ins.b } else { ins.a } as usize].lo > 0.0,
                        _ => false,
                    };
                way[x as usize] = way[x as usize].max(if keeps { 1 } else { 2 });
            }
        }
        any
    }

    /// Each value is visited once each way, so a shared term is listed once, and the
    /// walk is as long as the tape.
    pub fn conjuncts(&self) -> Vec<(usize, bool, u8)> {
        let n = self.ssa.len();
        let reads = self.axes();
        let mut seen = vec![[false; 2]; n];
        let (mut out, mut stack) = (Vec::new(), vec![(n - 1, true)]);
        while let Some((i, below)) = stack.pop() {
            if std::mem::replace(&mut seen[i][below as usize], true) {
                continue;
            }
            let ins = &self.ssa[i];
            match (ins.op, below) {
                (Op::Bin(BinOp::Max | BinOp::Emax), true) | (Op::Bin(BinOp::Min), false) => stack.extend([(ins.a as usize, below), (ins.b as usize, below)]),
                (Op::Un(UnOp::Neg), _) => stack.push((ins.a as usize, !below)),
                (Op::Tag(_) | Op::Lipschitz | Op::Real, _) => stack.push((ins.a as usize, below)),
                _ => out.push((i, below, reads[i])),
            }
        }
        out
    }

    pub fn through(&self, choices: &[u8], mut j: usize) -> usize {
        loop {
            j = match (self.ssa[j].op, self.pick(choices, j)) {
                (Op::Tag(_), _) => self.ssa[j].a as usize,
                (_, Some(a)) => a as usize,
                _ => return j,
            };
        }
    }

    pub fn picked(&self, choices: &[u8], mut j: usize) -> usize {
        while let Some(a) = self.pick(choices, j) {
            j = a as usize;
        }
        j
    }

    pub(crate) fn pick(&self, choices: &[u8], i: usize) -> Option<u32> {
        let ins = &self.ssa[i];
        match (ins.op, choices[i]) {
            (Op::Bin(BinOp::Min | BinOp::Max | BinOp::Emax), FIRST) => Some(ins.a),
            (Op::Bin(BinOp::Min | BinOp::Max | BinOp::Emax), SECOND) => Some(ins.b),
            (Op::Select, FIRST) => Some(ins.b),
            (Op::Select, SECOND) => Some(ins.c),
            _ => None,
        }
    }

    pub fn live(&self, choices: &[u8]) -> Vec<bool> {
        let n = self.ssa.len();
        let mut live = vec![false; n];
        live[n - 1] = true;
        for i in (0..n).rev() {
            if !live[i] {
                continue;
            }
            if let Some(a) = self.pick(choices, i) {
                live[a as usize] = true;
            } else {
                let (args, k) = self.ssa[i].args();
                for &a in &args[..k] {
                    live[a as usize] = true;
                }
            }
        }
        live
    }

    pub fn narrowed(self: &std::sync::Arc<Self>, choices: &[u8]) -> std::sync::Arc<Tape> {
        if choices.iter().all(|&c| c == BOTH) {
            return self.clone();
        }
        kept::Kept::global().get(self, kept::Ask::Narrowed, choices, || self.simplify(choices))
    }

    /// A search keeps a tape per box: where simplifying takes little away, a near
    /// copy.
    pub fn narrowed_much(self: &std::sync::Arc<Self>, choices: &[u8]) -> std::sync::Arc<Tape> {
        let sub = self.narrowed(choices);
        if std::sync::Arc::ptr_eq(&sub, self) || sub.len() as f64 > OWN_TAPE_AT_MOST * self.len() as f64 { self.clone() } else { sub }
    }

    pub fn kept_cone(self: &std::sync::Arc<Self>, i: usize) -> std::sync::Arc<Tape> {
        kept::Kept::global().get(self, kept::Ask::Cone, &(i as u32).to_le_bytes(), || self.cone(i))
    }

    pub fn simplify(&self, choices: &[u8]) -> Tape {
        let n = self.ssa.len();
        let pick = |i: usize| self.pick(choices, i);
        let live = self.live(choices);

        let mut remap = vec![u32::MAX; n];
        let (mut out, mut ids): (Vec<Ins>, Vec<u32>) = (Vec::with_capacity(n), Vec::with_capacity(n));
        for i in 0..n {
            if !live[i] {
                continue;
            }
            if let Some(a) = pick(i) {
                remap[i] = remap[a as usize];
                continue;
            }
            let mut ins = self.ssa[i].remap_args(|a| remap[a as usize]);
            ins.out = out.len() as u32;
            remap[i] = ins.out;
            out.push(ins);
            ids.push(i as u32);
        }
        // If the root was aliased, everything after its target is dead. Held in its own
        // length, not its parent's: many simplified tapes would hold their parents'.
        out.truncate(remap[n - 1] as usize + 1);
        ids.truncate(out.len());
        out.shrink_to_fit();
        // What is fixed stays as it was: arithmetic on a branch picked for the region
        // still means real arithmetic (select(x, c, 2)^2 for x < 0 is c^2 in reals).
        self.finish_derived(out, &ids)
    }

    pub fn cone(&self, i: usize) -> Tape {
        self.cone_max(&[i])
    }

    pub fn cone_max(&self, roots: &[usize]) -> Tape {
        self.cone_terms(&roots.iter().map(|&r| (r, true)).collect::<Vec<_>>())
    }

    pub fn cone_terms(&self, roots: &[(usize, bool)]) -> Tape {
        let mut seen: std::collections::HashSet<u32> = roots.iter().map(|&(r, _)| r as u32).collect();
        let mut stack: Vec<u32> = seen.iter().copied().collect();
        while let Some(j) = stack.pop() {
            let (args, k) = self.ssa[j as usize].args();
            for &a in &args[..k] {
                if seen.insert(a) {
                    stack.push(a);
                }
            }
        }
        let mut ids: Vec<u32> = seen.into_iter().collect();
        ids.sort_unstable();
        let remap: std::collections::HashMap<u32, u32> = ids.iter().enumerate().map(|(n, &j)| (j, n as u32)).collect();
        let mut ssa: Vec<Ins> = ids
            .iter()
            .enumerate()
            .map(|(n, &j)| {
                let mut ins = self.ssa[j as usize].remap_args(|a| remap[&a]);
                ins.out = n as u32;
                ins
            })
            .collect();
        let term = |ssa: &mut Vec<Ins>, (r, up): (usize, bool)| {
            let r = remap[&(r as u32)];
            if up {
                return r;
            }
            let n = ssa.len() as u32;
            ssa.push(Ins { op: Op::Un(UnOp::Neg), out: n, a: r, b: 0, c: 0 });
            n
        };
        let mut out = term(&mut ssa, roots[0]);
        for &r in &roots[1..] {
            let b = term(&mut ssa, r);
            let n = ssa.len() as u32;
            ssa.push(Ins { op: Op::Bin(BinOp::Max), out: n, a: out, b, c: 0 });
            out = n;
        }
        // As this tape has them: a simplified tape's are not recomputable.
        self.finish_derived(ssa, &ids)
    }

    pub fn with_consts(&self, values: &[(usize, f64)]) -> Tape {
        if values.is_empty() {
            return self.clone();
        }
        let mut ssa = self.ssa.clone();
        for &(i, v) in values {
            ssa[i] = Ins { op: Op::Const(v), out: i as u32, a: 0, b: 0, c: 0 };
        }
        let mut t = Tape::from_ssa(ssa);
        (t.fixed, t.pmask) = (self.fixed.clone(), self.pmask.clone());
        for &(i, _) in values {
            (t.fixed[i], t.pmask[i]) = (true, 0);
        }
        (t.pread, t.plist) = self.reread((0..self.ssa.len()).filter(|i| !values.iter().any(|v| v.0 == *i)).map(|i| (i as u32, i)));
        self.copy_tables(&mut t);
        t
    }

    #[inline(always)]
    fn copy_tables(&self, t: &mut Tape) {
        t.grids = self.grids.clone();
        t.opaque = self.opaque.clone();
        if t.ssa.iter().any(|ins| matches!(ins.op, Op::Read | Op::CornerReach(..))) {
            t.forms = self.forms.clone();
        }
    }

    #[inline(always)]
    fn finish_derived(&self, ssa: Vec<Ins>, ids: &[u32]) -> Tape {
        let len = ssa.len();
        let mut t = Tape::from_ssa(ssa);
        t.fixed = ids.iter().map(|&i| self.fixed[i as usize]).collect();
        t.pmask = ids.iter().map(|&i| self.pmask[i as usize]).collect();
        if len > ids.len() {
            t.fixed.resize(len, false);
            t.pmask.resize(len, 0);
        }
        (t.pread, t.plist) = self.reread(ids.iter().enumerate().map(|(k, &i)| (k as u32, i as usize)));
        self.copy_tables(&mut t);
        t
    }

    fn reread(&self, kept: impl Iterator<Item = (u32, usize)>) -> (Vec<(u32, u32, u32)>, Vec<u32>) {
        let (mut pread, mut plist, mut at) = (Vec::new(), Vec::new(), rustc_hash::FxHashMap::default());
        let (mut j, mut last) = (0, None);
        for (n, old) in kept {
            debug_assert!(last.is_none_or(|l| l < old), "kept out of order");
            last = Some(old);
            while j < self.pread.len() && (self.pread[j].0 as usize) < old {
                j += 1;
            }
            if j < self.pread.len() && self.pread[j].0 as usize == old {
                let (_, start, len) = self.pread[j];
                let to = *at.entry(start).or_insert_with(|| {
                    plist.extend_from_slice(&self.plist[start as usize..(start + len) as usize]);
                    (plist.len() - len as usize) as u32
                });
                pread.push((n, to, len));
            }
        }
        (pread, plist)
    }

    /// 200 an instruction it reads and 600 one it keeps, counted as `Op::work` is.
    pub fn simplify_work(&self, simple: &Tape) -> usize {
        200 * self.len() + 600 * simple.len()
    }
}
