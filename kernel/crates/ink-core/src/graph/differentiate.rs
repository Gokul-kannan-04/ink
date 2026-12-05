use super::{BinOp, Graph, Node, NodeId, UnOp, Var};
use rustc_hash::FxHashMap as HashMap;

impl Graph {
    /// Halving each first: the sum of constant sides can overflow where their mean
    /// does not (1e308 and 1.5e308). Below 2^-1021 the halves round (the mean of
    /// 5e-324 and 5e-324 is 0).
    fn d_branch(&mut self, op: BinOp, a: NodeId, b: NodeId, da: NodeId, db: NodeId) -> NodeId {
        if da == db && self.as_const(da).is_some_and(|v| 0.5 * v + 0.5 * v == v) {
            return da;
        }
        let (lo, hi) = if op == BinOp::Min { (da, db) } else { (db, da) };
        let c = self.bin_real(BinOp::Sub, a, b);
        let nc = self.neg(c);
        let half = self.constant(0.5);
        let (ha, hb) = (self.d_mul(half, da), self.d_mul(half, db));
        let mean = self.bin_real(BinOp::Add, ha, hb);
        let tie_or_hi = self.select(nc, hi, mean);
        self.select(c, lo, tie_or_hi)
    }

    /// Where the derivative is the constant 0 the term is that 0, not a dropped value
    /// (`zero_of`): a slope of 0 is exact.
    fn d_mul(&mut self, l: NodeId, r: NodeId) -> NodeId {
        let zero = |g: &Self, n: NodeId, o: NodeId| g.as_const(n) == Some(0.0) && !g.hides(o);
        if zero(self, l, r) {
            return l;
        }
        if zero(self, r, l) {
            return r;
        }
        self.bin_real(BinOp::Mul, l, r)
    }

    /// Each op's derivative is written as the evaluators compute it, summed in order,
    /// so its value is theirs bit for bit.
    pub fn diff(&mut self, root: NodeId, var: Var) -> NodeId {
        let ids = self.reach(&[root], false, false);
        let mut d: HashMap<NodeId, NodeId> = HashMap::with_capacity_and_hasher(ids.len(), Default::default());
        let zero = self.constant(0.0);
        let one = self.constant(1.0);
        for &id in &ids {
            let node = self.nodes[id as usize];
            let dn = match node {
                Node::Const(_) => zero,
                Node::Var(v) => {
                    if v == var {
                        one
                    } else {
                        zero
                    }
                }
                Node::Un(op, a) => {
                    let da = d[&a];
                    if da == zero {
                        zero
                    } else {
                        match op {
                            UnOp::Neg => self.neg(da),
                            UnOp::Abs => {
                                let n = self.neg(da);
                                let na = self.neg(a);
                                let pos = self.select(na, da, zero);
                                self.select(a, n, pos)
                            }
                            UnOp::Sqrt => {
                                let half = self.constant(0.5);
                                let s = self.un_real(UnOp::Sqrt, a);
                                let f = self.bin_real(BinOp::Div, half, s);
                                let q = self.d_mul(f, da);
                                let na = self.neg(a);
                                self.select(na, q, zero)
                            }
                            UnOp::Square => {
                                let two = self.constant(2.0);
                                let t = self.bin_real(BinOp::Mul, two, a);
                                self.d_mul(t, da)
                            }
                            UnOp::Exp => self.d_mul(id, da),
                            UnOp::Ln => {
                                // ln of a non-positive is a constant (-inf, or 0).
                                let f = self.bin_real(BinOp::Div, one, a);
                                let q = self.d_mul(f, da);
                                let na = self.neg(a);
                                self.select(na, q, zero)
                            }
                            UnOp::Sin => {
                                let c = self.un_real(UnOp::Cos, a);
                                self.d_mul(c, da)
                            }
                            UnOp::Cos => {
                                let s = self.un_real(UnOp::Sin, a);
                                let n = self.neg(s);
                                self.d_mul(n, da)
                            }
                            UnOp::Tan => {
                                let t2 = self.un_real(UnOp::Square, id);
                                let f = self.bin_real(BinOp::Add, one, t2);
                                self.d_mul(f, da)
                            }
                            UnOp::Floor => zero,
                            // Linear: an exact scaling, read as a real number, never folded into a rounded
                            // coefficient.
                            UnOp::Rad | UnOp::Deg => {
                                let r = self.real(da);
                                self.un_real(op, r)
                            }
                        }
                    }
                }
                Node::Bin(op, a, b) => {
                    let (da, db) = (d[&a], d[&b]);
                    match op {
                        BinOp::Add => self.bin_real(BinOp::Add, da, db),
                        BinOp::Sub => self.bin_real(BinOp::Sub, da, db),
                        BinOp::Mul => {
                            let x = self.d_mul(da, b);
                            let y = self.d_mul(a, db);
                            self.bin_real(BinOp::Add, x, y)
                        }
                        BinOp::Div => {
                            // (1 / b) da - ((a / b) / b) db: b^2 underflows to 0 for tiny b.
                            let fa = self.bin_real(BinOp::Div, one, b);
                            let x = self.d_mul(fa, da);
                            let q = self.bin_real(BinOp::Div, a, b);
                            let qb = self.bin_real(BinOp::Div, q, b);
                            let y = self.d_mul(qb, db);
                            let r = self.bin_real(BinOp::Sub, x, y);
                            let nb = self.un_real(UnOp::Abs, b);
                            let nb = self.neg(nb);
                            self.select(nb, r, zero)
                        }
                        BinOp::Min | BinOp::Max => self.d_branch(op, a, b, da, db),
                        BinOp::Emax => {
                            // Dividing first, as the evaluators do (a da can overflow): each weight at most
                            // 1, as in real numbers.
                            let e = self.bin_real(BinOp::Emax, a, b);
                            let (ae, be) = (self.bin_real(BinOp::Div, a, e), self.bin_real(BinOp::Div, b, e));
                            let (ae, be) = (self.min(ae, one), self.min(be, one));
                            let x = self.d_mul(ae, da);
                            let y = self.d_mul(be, db);
                            let round = self.bin_real(BinOp::Add, x, y);
                            let sharp = self.d_branch(BinOp::Max, a, b, da, db);
                            let both = self.min(a, b);
                            let nb = self.neg(both);
                            self.select(nb, round, sharp)
                        }
                        BinOp::Atan2 => {
                            let a2 = self.un_real(UnOp::Square, a);
                            let b2 = self.un_real(UnOp::Square, b);
                            let den = self.bin_real(BinOp::Add, a2, b2);
                            let fa = self.bin_real(BinOp::Div, b, den);
                            let na = self.neg(a);
                            let fb = self.bin_real(BinOp::Div, na, den);
                            let x = self.d_mul(fa, da);
                            let y = self.d_mul(fb, db);
                            let q = self.bin_real(BinOp::Add, x, y);
                            let nd = self.neg(den);
                            self.select(nd, q, zero)
                        }
                        BinOp::Pow => {
                            // Where a < 0 and b is not a whole number the value is the constant 0: so is its
                            // derivative.
                            let fl = self.un_real(UnOp::Floor, b);
                            let fr = self.bin_real(BinOp::Sub, b, fl);
                            let fr = self.un_real(UnOp::Abs, fr);
                            let nfr = self.neg(fr);
                            let zero_here = self.max(a, nfr);
                            if db == zero {
                                let bm1 = self.bin_real(BinOp::Sub, b, one);
                                let p = self.bin_real(BinOp::Pow, a, bm1);
                                let t = self.bin_real(BinOp::Mul, b, p);
                                let r = self.d_mul(t, da);
                                self.select(zero_here, zero, r)
                            } else {
                                // The ln term only where a > 0: elsewhere a^b does not vary smoothly with b.
                                let bm1 = self.bin_real(BinOp::Sub, b, one);
                                let p = self.bin_real(BinOp::Pow, a, bm1);
                                let fa = self.bin_real(BinOp::Mul, b, p);
                                let x = self.d_mul(fa, da);
                                let la = self.un_real(UnOp::Ln, a);
                                let vl = self.bin_real(BinOp::Mul, id, la);
                                let na = self.neg(a);
                                let fb = self.select(na, vl, zero);
                                let y = self.d_mul(fb, db);
                                let r = self.bin_real(BinOp::Add, x, y);
                                self.select(zero_here, zero, r)
                            }
                        }
                    }
                }
                Node::Select(c, a, b) => {
                    let (da, db) = (d[&a], d[&b]);
                    self.select(c, da, db)
                }
                Node::Tag(_, a) | Node::Lipschitz(a, _, _) | Node::Deriv(a, _, _) | Node::Real(a) => d[&a],
                // CornerReach is a condition-only predicate whose sign drives a select.
                Node::Frame(_) | Node::Within(..) | Node::CornerReach(..) => zero,
                Node::Grid(g, m, c) => {
                    let mut acc = zero;
                    for k in 0..3 {
                        let dc = d[&c[k]];
                        if dc == zero {
                            continue;
                        }
                        let Some(dm) = self.grids[g as usize].derivative(m, k) else { continue };
                        let slope = self.intern(Node::Grid(g, dm, c));
                        let term = self.bin_real(BinOp::Mul, slope, dc);
                        acc = self.bin_real(BinOp::Add, acc, term);
                    }
                    acc
                }
                Node::Read(g, path, _, at) => {
                    let Node::Frame(c) = self.nodes[at as usize] else { unreachable!("a read's coordinates are a frame") };
                    let mut acc = zero;
                    for k in 0..3 {
                        let dc = d[&c[k]];
                        if dc == zero {
                            continue;
                        }
                        let mut along = self.paths[path as usize].clone();
                        along.push(k as u8);
                        let along = self.path(along);
                        let slope = self.read(g, along, c);
                        let term = self.bin_real(BinOp::Mul, slope, dc);
                        acc = self.bin_real(BinOp::Add, acc, term);
                    }
                    acc
                }
            };
            d.insert(id, dn);
        }
        self.derivative_domain(d[&root], root, var)
    }

    /// Along t, marked even where constant, so a claim on a speed checks the motion
    /// for jumps.
    pub fn derivative(&mut self, root: NodeId, var: Var) -> NodeId {
        let a = self.diff(root, var);
        let axis = match var {
            Var::X => 0,
            Var::Y => 1,
            Var::Z => 2,
            // A speed whose formula is constant still marks its own drive, so an
            // acceleration checks both.
            Var::T if self.depends_on(root, |v| v == Var::T) => 3,
            _ => return a,
        };
        if axis < 3 && self.as_const(a).is_some() {
            return a;
        }
        self.intern(Node::Deriv(a, root, axis))
    }

    pub fn speed_read(&mut self, root: NodeId, read: &[NodeId]) -> NodeId {
        let a = self.diff(root, Var::T);
        if !self.depends_on(root, |v| v == Var::T) {
            // The rate folds to zero, but evaluating the reads can still require another
            // drive to be defined.
            return read.iter().fold(a, |n, &f| self.with_reads_of(n, f));
        }
        self.mark_speed(a, read)
    }

    pub fn mark_speed(&mut self, rate: NodeId, drives: &[NodeId]) -> NodeId {
        drives.iter().fold(rate, |m, &f| self.intern(Node::Deriv(m, f, 3)))
    }
}
