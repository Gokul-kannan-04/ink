use super::{Ins, Op, Tape};
use crate::graph::{BinOp, Fingerprint, Graph, Node, NodeId, UnOp, Var};

static BUILT: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);

/// A commutative operation's operands alike up to names (Graph::tied) by
/// `named_shape`, so the tape and its param numbering do not depend on which the
/// graph made first, nor where the model declared them.
fn ordered(g: &Graph, n: NodeId, memo: &mut std::collections::HashMap<NodeId, u128>) -> [NodeId; 3] {
    let (ch, _) = g.nodes[n as usize].children();
    if g.tied(n) && named_shape(g, ch[1], memo) < named_shape(g, ch[0], memo) { [ch[1], ch[0], 0] } else { ch }
}

fn named_shape(g: &Graph, n: NodeId, memo: &mut std::collections::HashMap<NodeId, u128>) -> u128 {
    let mut stack = vec![(n, false)];
    while let Some((m, operands_done)) = stack.pop() {
        if memo.contains_key(&m) {
            continue;
        }
        let node = g.nodes[m as usize];
        let (cs, k) = node.children();
        if !operands_done {
            stack.push((m, true));
            stack.extend(cs[..k].iter().filter(|c| !memo.contains_key(c)).map(|&c| (c, false)));
            continue;
        }
        let h = |c: NodeId| memo[&c];
        let mut f = Fingerprint::default();
        match node {
            Node::Var(Var::Param(p)) => match g.param_names.get(p as usize).filter(|s| !s.is_empty()) {
                Some(name) => f.word(1).str(name),
                None => f.word(2).word(p as u64),
            },
            Node::Tag(t, a) => f.word(3).str(&g.tag_names[t as usize]).key(h(a)),
            Node::Bin(op @ (BinOp::Add | BinOp::Mul | BinOp::Min | BinOp::Max | BinOp::Emax), a, b) => {
                let (x, y) = (h(a).min(h(b)), h(a).max(h(b)));
                f.word(4).word(op as u64).key(x).key(y)
            }
            _ => {
                f.word(5).key(g.shape(m));
                cs[..k].iter().for_each(|&c| _ = f.key(h(c)));
                &mut f
            }
        };
        memo.insert(m, f.value());
    }
    memo[&n]
}

impl Tape {
    /// So the tape of an expression is the same however the graph holding it was
    /// built, and whatever else it holds.
    pub fn new(g: &Graph, root: NodeId) -> Tape {
        let mut idx: std::collections::HashMap<NodeId, u32> = std::collections::HashMap::new();
        let mut ids: Vec<NodeId> = Vec::new();
        let mut memo: std::collections::HashMap<NodeId, u128> = std::collections::HashMap::new();
        let mut swapped: std::collections::HashSet<NodeId> = std::collections::HashSet::new();
        let mut stack: Vec<(NodeId, [NodeId; 3], usize)> = vec![(root, ordered(g, root, &mut memo), 0)];
        while let Some((n, ch, k)) = stack.last_mut() {
            let count = g.nodes[*n as usize].children().1;
            if *k < count {
                let c = ch[*k];
                *k += 1;
                if !idx.contains_key(&c) {
                    stack.push((c, ordered(g, c, &mut memo), 0));
                }
            } else {
                let (n, ch) = (*n, *ch);
                stack.pop();
                if ch != g.nodes[n as usize].children().0 {
                    swapped.insert(n);
                }
                if let std::collections::hash_map::Entry::Vacant(e) = idx.entry(n) {
                    e.insert(ids.len() as u32);
                    ids.push(n);
                }
            }
        }
        let mut ssa = Vec::with_capacity(ids.len());
        let mut forms: Vec<std::sync::Arc<Tape>> = Vec::new();
        let mut form_index: std::collections::HashMap<NodeId, u32> = std::collections::HashMap::new();
        let mut form_of = |node: NodeId| {
            *form_index.entry(node).or_insert_with(|| {
                forms.push(std::sync::Arc::new(Tape::new(g, node)));
                (forms.len() - 1) as u32
            })
        };
        let mut grids: Vec<u32> = Vec::new();
        let mut grid = |gi: u32| match grids.iter().position(|&x| x == gi) {
            Some(k) => k as u32,
            None => {
                grids.push(gi);
                (grids.len() - 1) as u32
            }
        };
        let mut tags: Vec<u32> = Vec::new();
        for (i, &id) in ids.iter().enumerate() {
            let m = |n: NodeId| idx[&n];
            let out = i as u32;
            let ins = match g.nodes[id as usize] {
                Node::Const(v) => Ins { op: Op::Const(v), out, a: 0, b: 0, c: 0 },
                Node::Var(v) => Ins { op: Op::Var(v), out, a: 0, b: 0, c: 0 },
                Node::Un(o, a) => Ins { op: Op::Un(o), out, a: m(a), b: 0, c: 0 },
                Node::Bin(o, a, b) if swapped.contains(&id) => Ins { op: Op::Bin(o), out, a: m(b), b: m(a), c: 0 },
                Node::Bin(o, a, b) => Ins { op: Op::Bin(o), out, a: m(a), b: m(b), c: 0 },
                Node::Select(c, a, b) => Ins { op: Op::Select, out, a: m(c), b: m(a), c: m(b) },
                Node::Tag(t, a) => {
                    tags.push(t);
                    Ins { op: Op::Tag(t), out, a: m(a), b: 0, c: 0 }
                }
                Node::Grid(gi, mask, c) => Ins { op: Op::Grid(grid(gi), mask), out, a: m(c[0]), b: m(c[1]), c: m(c[2]) },
                Node::Read(gi, path, a, at) => {
                    let f = form_of(g.read_form_of(gi, path));
                    Ins { op: Op::Read, out, a: m(a), b: m(at), c: f }
                }
                Node::Lipschitz(a, k, f) => Ins { op: Op::Lipschitz, out, a: m(a), b: m(k), c: m(f) },
                Node::Frame(c) => Ins { op: Op::Frame, out, a: m(c[0]), b: m(c[1]), c: m(c[2]) },
                Node::Deriv(a, f, k) => Ins { op: Op::Deriv(k), out, a: m(a), b: m(f), c: 0 },
                Node::Real(a) => Ins { op: Op::Real, out, a: m(a), b: 0, c: 0 },
                Node::Within(l, h, v, id) => Ins { op: Op::Within(id), out, a: m(l), b: m(h), c: m(v) },
                Node::CornerReach(ci, r, guard, at) => {
                    let (a, b) = g.corners[ci as usize];
                    let (fa, fb) = (form_of(a), form_of(b));
                    Ins { op: Op::CornerReach(fa, fb), out, a: m(r), b: m(at), c: m(guard) }
                }
            };
            ssa.push(ins);
        }
        let mut t = Self::from_ssa(ssa);
        (t.fixed, t.pmask, t.pread, t.plist) = Self::fixed_of(&t.ssa);
        t.forms = forms;
        t.grids = grids.iter().map(|&gi| g.grids[gi as usize].clone()).collect();
        t.opaque = g.opaque.iter().copied().filter(|o| tags.contains(o)).collect();
        t
    }

    /// Built whole from values: written a slice at a time it was read back wider
    /// than written, which stalled (a tenth of the Falcon swerve check's time).
    #[inline(always)]
    pub fn reads(ssa: &[Ins], i: usize) -> ([u32; 6], usize) {
        // args() leaves 0 past its count, as the array's tail is.
        let ([a, b, c], k) = ssa[i].args();
        match ssa[i].op {
            Op::Read | Op::CornerReach(..) => {
                let ([x, y, z], _) = ssa[ssa[i].b as usize].args();
                if k == 2 { ([a, b, x, y, z, 0], 5) } else { ([a, b, c, x, y, z], 6) }
            }
            _ => ([a, b, c, 0, 0, 0], k),
        }
    }

    #[inline(always)]
    pub(crate) fn strip_tags(ssa: &[Ins], mut j: u32) -> u32 {
        while let Op::Tag(_) = ssa[j as usize].op {
            j = ssa[j as usize].a;
        }
        j
    }

    /// Their order is c's sign, so bounds of c decide it where bounds of the two,
    /// each reading a, cannot (a smooth blend below the min of what it blends).
    pub fn apart_of(ssa: &[Ins], i: usize) -> Option<(u32, bool)> {
        if !matches!(ssa[i].op, Op::Bin(BinOp::Min | BinOp::Max)) {
            return None;
        }
        let strip = |j: u32| Self::strip_tags(ssa, j);
        let (a, b) = (strip(ssa[i].a), strip(ssa[i].b));
        let off = |y: u32, x: u32| {
            let ins = ssa[y as usize];
            match ins.op {
                Op::Bin(BinOp::Sub) if strip(ins.a) == x => Some((ins.b, true)),
                Op::Bin(BinOp::Add) if strip(ins.a) == x => Some((ins.b, false)),
                Op::Bin(BinOp::Add) if strip(ins.b) == x => Some((ins.a, false)),
                _ => None,
            }
        };
        if a == b {
            return None;
        }
        off(b, a).or_else(|| off(a, b).map(|(c, neg)| (c, !neg)))
    }

    /// Its value lies in [0, p], which bounds reading a twice lose where the floor
    /// takes several values.
    pub fn remainder_of(ssa: &[Ins], i: usize) -> Option<u32> {
        let strip = |j: u32| Self::strip_tags(ssa, j);
        let ins = ssa[i];
        let Op::Bin(BinOp::Sub) = ins.op else { return None };
        let m = ssa[strip(ins.b) as usize];
        let Op::Bin(BinOp::Mul) = m.op else { return None };
        [(m.a, m.b), (m.b, m.a)].into_iter().find_map(|(p, f)| {
            let f = ssa[strip(f) as usize];
            let Op::Un(UnOp::Floor) = f.op else { return None };
            let q = ssa[strip(f.a) as usize];
            (matches!(q.op, Op::Bin(BinOp::Div)) && strip(q.a) == strip(ins.a) && strip(q.b) == strip(p)).then_some(p)
        })
    }

    pub fn built() -> usize {
        BUILT.load(std::sync::atomic::Ordering::Relaxed)
    }

    pub(super) fn from_ssa(ssa: Vec<Ins>) -> Tape {
        BUILT.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        let n = ssa.len();
        let (mut last, mut space) = (vec![0u32; n], vec![false; n]);
        let mut order_of = vec![u32::MAX; n];
        let (mut apart, mut remainders, mut jumps) = (Vec::new(), Vec::new(), Vec::new());
        let mut work = [0usize; 3];
        let mut spatial_minmax = 0u32;
        let mut derivs = false;
        for (i, ins) in ssa.iter().enumerate() {
            work[0] += ins.op.work(super::Pass::Point);
            work[1] += ins.op.work(super::Pass::Gradient);
            work[2] += ins.op.work(super::Pass::Box);
            let (mut args, mut k) = Self::reads(&ssa, i);
            space[i] = matches!(ins.op, Op::Var(Var::X | Var::Y | Var::Z)) || args[..k].iter().any(|&a| space[a as usize]);
            match ins.op {
                Op::Un(UnOp::Floor) | Op::Bin(BinOp::Atan2) => jumps.push(i as u32),
                Op::Select if !space[ins.a as usize] => jumps.push(i as u32),
                Op::Deriv(d) => derivs |= d < 3,
                _ => {}
            }
            let order = match ins.op {
                Op::Bin(BinOp::Min | BinOp::Max) => Self::apart_of(&ssa, i).map(|(c, neg)| {
                    apart.push((i as u32, c, neg));
                    c
                }),
                Op::Bin(BinOp::Sub) => Self::remainder_of(&ssa, i).inspect(|&p| remainders.push((i as u32, p))),
                _ => None,
            };
            if matches!(ins.op, Op::Bin(BinOp::Min | BinOp::Max)) && order.is_none() && space[ins.a as usize] && space[ins.b as usize] {
                spatial_minmax += 1;
            }
            if let Some(c) = order {
                args[k] = c;
                k += 1;
                order_of[i] = c;
            }
            for &a in &args[..k] {
                last[a as usize] = i as u32;
            }
        }
        last[n - 1] = u32::MAX;

        let mut slot = vec![0u32; n];
        let mut free: Vec<u32> = Vec::new();
        let mut nslots = 0u32;
        let mut code = Vec::with_capacity(n);
        for (i, ins) in ssa.iter().enumerate() {
            let mut c = ins.remap_args(|a| slot[a as usize]);
            let (mut args, mut k) = Self::reads(&ssa, i);
            if order_of[i] != u32::MAX {
                args[k] = order_of[i];
                k += 1;
            }
            for j in 0..k {
                let a = args[j] as usize;
                if last[a] == i as u32 && !args[..j].contains(&args[j]) {
                    free.push(slot[a]);
                }
            }
            let s = free.pop().unwrap_or_else(|| {
                nslots += 1;
                nslots - 1
            });
            slot[i] = s;
            c.out = s;
            code.push(c);
        }
        for e in &mut apart {
            e.1 = slot[e.1 as usize];
        }
        for e in &mut remainders {
            e.1 = slot[e.1 as usize];
        }
        let mut slopes = Vec::new();
        if derivs {
            slopes = vec![false; n];
            for i in (0..n).rev() {
                if let Op::Deriv(k) = ssa[i].op
                    && k < 3
                {
                    slopes[ssa[i].b as usize] = true;
                }
                if slopes[i] {
                    let (args, k) = ssa[i].args();
                    args[..k].iter().for_each(|&a| slopes[a as usize] = true);
                }
            }
        }
        Tape {
            ssa,
            code,
            nslots: nslots as usize,
            grids: Vec::new(),
            opaque: Vec::new(),
            fixed: Vec::new(),
            pmask: Vec::new(),
            pread: Vec::new(),
            plist: Vec::new(),
            slopes,
            forms: Vec::new(),
            jumps,
            joins: Default::default(),
            promises: Default::default(),
            axes: Default::default(),
            levels: Default::default(),
            seams: Default::default(),
            apart,
            remainders,
            work,
            spatial_minmax,
        }
    }

    fn fixed_of(ssa: &[Ins]) -> (Vec<bool>, Vec<u64>, Vec<(u32, u32, u32)>, Vec<u32>) {
        let n = ssa.len();
        let (mut fixed, mut pmask) = (vec![false; n], vec![0u64; n]);
        for (i, ins) in ssa.iter().enumerate() {
            let (args, k) = ins.args();
            fixed[i] = match ins.op {
                Op::Const(_) | Op::Var(Var::Param(_)) => true,
                Op::Un(_) | Op::Bin(_) | Op::Select | Op::Tag(_) => args[..k].iter().all(|&a| fixed[a as usize]),
                Op::Var(_) | Op::Grid(..) | Op::Read | Op::Lipschitz | Op::Frame | Op::Deriv(_) | Op::Real | Op::Within(_) | Op::CornerReach(..) => false,
            };
            pmask[i] = match ins.op {
                Op::Var(Var::Param(p)) => 1 << (p % 64),
                _ if fixed[i] => args[..k].iter().fold(0, |m, &a| m | pmask[a as usize]),
                _ => 0,
            };
        }
        let (mut range, mut plist) = (vec![(0u32, 0u32); n], Vec::new());
        for (i, ins) in ssa.iter().enumerate().filter(|&(i, _)| fixed[i] && pmask[i] != 0) {
            let (args, k) = ins.args();
            let mut u: Vec<u32> = match ins.op {
                Op::Var(Var::Param(p)) => vec![p],
                _ => args[..k].iter().flat_map(|&a| plist[range[a as usize].0 as usize..(range[a as usize].0 + range[a as usize].1) as usize].to_vec()).collect(),
            };
            u.sort_unstable();
            u.dedup();
            range[i] = match args[..k].iter().map(|&a| range[a as usize]).find(|r| r.1 as usize == u.len()) {
                Some(r) => r,
                None => {
                    let start = plist.len() as u32;
                    plist.extend(&u);
                    (start, u.len() as u32)
                }
            };
        }
        let pread = (0..n).filter(|&i| range[i].1 > 0).map(|i| (i as u32, range[i].0, range[i].1)).collect();
        (fixed, pmask, pread, plist)
    }
}
