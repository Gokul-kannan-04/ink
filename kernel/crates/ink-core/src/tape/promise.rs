use super::{Ins, Op, Tape};
use crate::graph::{UnOp, Var};

#[derive(Clone, Debug)]
pub(super) struct Promises {
    operands: Box<[(u32, std::sync::OnceLock<Promise>)]>,
    always_real: Vec<bool>,
    leaps: Vec<bool>,
    /// Non-spatial instructions in the union of all non-leaping, non-always_real
    /// promise cones, when none of those cones contains a `Select`, `Grid`, `Read`,
    /// or `CornerReach`. If every one of these is finite and defined at `ctx`,
    /// every non-leaping promise in the tape is valid at `ctx` for every box.
    non_spatial_check: Option<Box<[u32]>>,
}

impl Promises {
    fn of(ssa: &[Ins]) -> Self {
        let n = ssa.len();
        let (mut spatial, mut always_real) = (vec![false; n], vec![false; n]);
        let (mut any_spatial, mut has_jump, mut leaps) = (vec![false; n], vec![false; n], vec![false; n]);
        let mut operands = Vec::new();
        let mut need_check = Vec::new();
        for (i, ins) in ssa.iter().enumerate() {
            let (args, k) = ins.args();
            let space = |a: u32| spatial[a as usize];
            let always_spatial = match ins.op {
                Op::Var(Var::X | Var::Y | Var::Z) => true,
                Op::Select => space(ins.a) || (space(ins.b) && space(ins.c)),
                _ => args[..k].iter().copied().any(space),
            };
            spatial[i] = always_spatial;
            any_spatial[i] = matches!(ins.op, Op::Var(Var::X | Var::Y | Var::Z)) || args[..k].iter().any(|&a| any_spatial[a as usize]);
            has_jump[i] = matches!(ins.op, Op::Select | Op::Un(UnOp::Floor)) || args[..k].iter().any(|&a| has_jump[a as usize]);
            always_real[i] = match ins.op {
                Op::Const(v) => v.is_finite(),
                Op::Var(v) => matches!(v, Var::X | Var::Y | Var::Z),
                _ => {
                    // A spatial operation cannot introduce an unreal constant; these keep finite
                    // values finite even when every argument is spatially constant.
                    let finite =
                        matches!(ins.op, Op::Select | Op::Tag(_) | Op::Lipschitz | Op::Read | Op::Deriv(_) | Op::Real | Op::Frame | Op::Within(_) | Op::Un(UnOp::Neg | UnOp::Abs));
                    (always_spatial || finite) && args[..k].iter().all(|&a| always_real[a as usize])
                }
            };
            if matches!(ins.op, Op::Lipschitz) {
                let fr = ssa[ins.c as usize];
                let leap = any_spatial[ins.b as usize] && [fr.a, fr.b, fr.c].iter().any(|&j| has_jump[j as usize]);
                leaps[i] = leap;
                if !leap && !always_real[i] {
                    need_check.push(i);
                }
                operands.push((i as u32, Default::default()));
            }
        }
        let non_spatial_check = if need_check.is_empty() {
            Some(Box::new([]) as Box<[u32]>)
        } else {
            let mut in_cone = vec![false; n];
            for i in need_check {
                let ins = ssa[i];
                in_cone[ins.a as usize] = true;
                in_cone[ins.b as usize] = true;
                in_cone[ins.c as usize] = true;
            }
            let mut dynamic = false;
            for j in (0..n).rev() {
                if !in_cone[j] {
                    continue;
                }
                let ins = ssa[j];
                if matches!(ins.op, Op::Select | Op::Grid(..) | Op::Read | Op::CornerReach(..)) {
                    dynamic = true;
                    break;
                }
                let (args, k) = ins.args();
                for &a in &args[..k] {
                    in_cone[a as usize] = true;
                }
            }
            if dynamic {
                None
            } else {
                let list: Vec<u32> = (0..n).filter(|&j| in_cone[j] && !any_spatial[j]).map(|j| j as u32).collect();
                Some(list.into_boxed_slice())
            }
        };
        Self { operands: operands.into_boxed_slice(), always_real, leaps, non_spatial_check }
    }
}

/// Indices, not copies: a field of many promises over one shared frame (a
/// wheel's 424, each reading the same 11,000 instructions) would hold each copy
/// once per promise, and every tape simplified over a box its own.
#[derive(Clone, Debug)]
pub struct Promise {
    pub ins: Vec<u32>,
    pub cond: Vec<bool>,
    /// k reads x, y or z and a frame coordinate passes through a jump: the frame's
    /// coordinates over a box need not hold the way between centre and point, so k's
    /// bound read at the image need not bound the slope along it.
    pub leaps: bool,
}

impl Promise {
    fn of(ssa: &[Ins], i: usize) -> Promise {
        PROMISE_SCRATCH.with_borrow_mut(|scratch| scratch.build(ssa, i))
    }
}

#[derive(Default)]
struct PromiseScratch {
    positions: Vec<u32>,
    stack: Vec<u32>,
    order: Vec<u32>,
    uses: Vec<u8>,
    /// A build began and did not end (a panic unwound through it): the next build
    /// clears the buffers first.
    dirty: bool,
}

impl PromiseScratch {
    fn build(&mut self, ssa: &[Ins], i: usize) -> Promise {
        let (l, fr) = (ssa[i], ssa[ssa[i].c as usize]);
        let frame = [fr.a, fr.b, fr.c];
        // The SSA order is topological, so the cone's three uses are marked together in
        // one backwards pass.
        const CONDITION: u8 = 1;
        const OVER: u8 = 2;
        let PromiseScratch { positions, stack, order, uses, dirty } = self;
        if std::mem::replace(dirty, true) {
            positions.fill(u32::MAX);
            stack.clear();
            order.clear();
            uses.clear();
        }
        if positions.len() < ssa.len() {
            positions.resize(ssa.len(), u32::MAX);
        }
        stack.extend([l.a, l.b, l.c]);
        while let Some(j) = stack.pop() {
            if std::mem::replace(&mut positions[j as usize], 0) == u32::MAX {
                order.push(j);
                let (args, k) = ssa[j as usize].args();
                stack.extend_from_slice(&args[..k]);
            }
        }
        order.sort_unstable();
        for (k, &j) in order.iter().enumerate() {
            positions[j as usize] = k as u32;
        }
        let pos = |j: u32| positions[j as usize];
        let ins: Vec<_> = order.iter().map(|&j| (j, ssa[j as usize].remap_args(pos))).collect();
        let promise = l.remap_args(pos);
        let local_frame = frame.map(pos);
        uses.resize(ins.len(), 0);
        uses[promise.b as usize] |= OVER;
        for j in local_frame {
            uses[j as usize] |= OVER;
        }
        for (n, &(_, i)) in ins.iter().enumerate().rev() {
            let read = uses[n];
            let (args, k) = i.args();
            for &arg in &args[..k] {
                uses[arg as usize] |= read;
            }
            if matches!(i.op, Op::Select) {
                uses[i.a as usize] |= CONDITION;
            }
        }
        let cond = uses.iter().map(|&u| u & CONDITION != 0).collect();
        let (mut spatial, mut jumps) = (vec![false; ins.len()], vec![false; ins.len()]);
        for (n, &(_, i)) in ins.iter().enumerate() {
            if uses[n] & OVER == 0 {
                continue;
            }
            let (args, k) = i.args();
            spatial[n] = matches!(i.op, Op::Var(Var::X | Var::Y | Var::Z)) || args[..k].iter().any(|&a| spatial[a as usize]);
            jumps[n] = matches!(i.op, Op::Select | Op::Un(UnOp::Floor)) || args[..k].iter().any(|&a| jumps[a as usize]);
        }
        let leaps = spatial[promise.b as usize] && local_frame.iter().any(|&j| jumps[j as usize]);
        for j in order.drain(..) {
            positions[j as usize] = u32::MAX;
        }
        uses.clear();
        *dirty = false;
        Promise { ins: ins.into_iter().map(|(j, _)| j).collect(), cond, leaps }
    }
}

thread_local! {
    static PROMISE_SCRATCH: std::cell::RefCell<PromiseScratch> = Default::default();
}

impl Tape {
    pub fn promise(&self, i: usize) -> &Promise {
        let all = &self.promises.get_or_init(|| Promises::of(&self.ssa)).operands;
        let k = all.binary_search_by_key(&(i as u32), |p| p.0).expect("a promise");
        all[k].1.get_or_init(|| Promise::of(&self.ssa, i))
    }

    pub(crate) fn promise_always_real(&self, i: usize) -> bool {
        self.promises.get_or_init(|| Promises::of(&self.ssa)).always_real[i]
    }

    pub(crate) fn promise_leaps(&self, i: usize) -> bool {
        self.promises.get_or_init(|| Promises::of(&self.ssa)).leaps[i]
    }

    pub(crate) fn promise_non_spatial_check(&self) -> Option<&[u32]> {
        self.promises.get_or_init(|| Promises::of(&self.ssa)).non_spatial_check.as_deref()
    }
}
