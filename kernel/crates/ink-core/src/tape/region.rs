use super::{BOTH, FIRST, Ins, Op, SECOND, Tape};
use crate::graph::{BinOp, UnOp, Var};

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Sheet {
    One,
    Thin(f64),
    Unknown,
}

impl Tape {
    /// x and y continuous (else the condition may jump past 0, never meeting x = y),
    /// its branches g(x) and g(y): where the condition is 0 they are one value.
    pub fn continuous_select(&self, i: usize, choices: &[u8]) -> bool {
        let ssa = &self.ssa;
        let strip = |j: usize| self.through(choices, j);
        let c = strip(ssa[i].a as usize);
        let (x, y) = match ssa[c].op {
            Op::Bin(BinOp::Sub) => (strip(ssa[c].a as usize), strip(ssa[c].b as usize)),
            _ => return false,
        };
        if !self.continuous(x, choices) || !self.continuous(y, choices) {
            return false;
        }
        fn alike(ssa: &[Ins], strip: &dyn Fn(usize) -> usize, x: usize, y: usize, p: usize, q: usize, seen: &mut std::collections::HashMap<(usize, usize), bool>) -> bool {
            let (p, q) = (strip(p), strip(q));
            if p == q || (p, q) == (x, y) || (p, q) == (y, x) {
                return true;
            }
            if let Some(&r) = seen.get(&(p, q)) {
                return r;
            }
            seen.insert((p, q), false);
            let (a, b) = (&ssa[p], &ssa[q]);
            let r = Tape::op_words(a.op) == Tape::op_words(b.op) && {
                let ((pa, k), (qa, _)) = (a.args(), b.args());
                let mut go = |i: usize, j: usize| alike(ssa, strip, x, y, pa[i] as usize, qa[j] as usize, seen);
                let commutes = matches!(a.op, Op::Bin(BinOp::Add | BinOp::Mul | BinOp::Min | BinOp::Max | BinOp::Emax));
                (0..k).all(|j| go(j, j)) || commutes && go(0, 1) && go(1, 0)
            };
            seen.insert((p, q), r);
            r
        }
        alike(ssa, &strip, x, y, ssa[i].b as usize, ssa[i].c as usize, &mut std::collections::HashMap::new())
    }

    pub fn continuous(&self, j: usize, choices: &[u8]) -> bool {
        let n = self.ssa.len();
        let mut seen = vec![false; n];
        let mut stack = vec![j];
        while let Some(i) = stack.pop() {
            if std::mem::replace(&mut seen[i], true) {
                continue;
            }
            if let Some(a) = self.pick(choices, i) {
                stack.push(a as usize);
                continue;
            }
            let ins = &self.ssa[i];
            let next: &[u32] = match ins.op {
                // A number known within bounds is one constant (its identity's), whatever its
                // bounds' width.
                Op::Var(_) | Op::Const(_) | Op::Frame | Op::Within(_) => &[],
                Op::Tag(_) | Op::Lipschitz | Op::Real => &[ins.a],
                Op::Un(UnOp::Neg | UnOp::Abs | UnOp::Sqrt | UnOp::Square | UnOp::Exp | UnOp::Sin | UnOp::Cos | UnOp::Rad | UnOp::Deg) => &[ins.a],
                Op::Bin(BinOp::Add | BinOp::Sub | BinOp::Mul | BinOp::Min | BinOp::Max | BinOp::Emax) => &[ins.a, ins.b],
                _ => return false,
            };
            stack.extend(next.iter().map(|&a| a as usize));
        }
        true
    }

    pub fn switches(&self, choices: &[u8]) -> bool {
        self.has_seam(choices, &self.live(choices))
    }

    pub fn has_seam(&self, choices: &[u8], live: &[bool]) -> bool {
        let strip = |j: usize| self.through(choices, j);
        (0..self.ssa.len()).any(|i| {
            let ins = &self.ssa[i];
            live[i] && matches!((ins.op, choices[i]), (Op::Select, BOTH)) && strip(ins.b as usize) != strip(ins.c as usize) && !self.continuous_select(i, choices)
        })
    }

    fn seams(&self, choices: &[u8], live: &[bool]) -> Vec<bool> {
        let strip = |j: usize| self.through(choices, j);
        (0..self.ssa.len())
            .map(|i| {
                let ins = &self.ssa[i];
                live[i] && matches!((ins.op, choices[i]), (Op::Select, BOTH)) && strip(ins.b as usize) != strip(ins.c as usize) && !self.continuous_select(i, choices)
            })
            .collect()
    }

    /// Each such field is piecewise continuous: a 0 with no volume has measure 0, and
    /// a union of those holds no ball.
    pub fn zeros_thin(&self, grads: &[crate::interval::G]) -> bool {
        self.thin_zeros(grads)[self.ssa.len() - 1]
    }

    fn thin_zeros(&self, grads: &[crate::interval::G]) -> Vec<bool> {
        let n = self.ssa.len();
        let mut thin: Vec<bool> = Vec::with_capacity(n);
        for (i, ins) in self.ssa.iter().enumerate() {
            let g = &grads[i];
            let t = |j: u32| thin[j as usize];
            let v = |j: u32| grads[j as usize].v;
            let by_bounds = g.v.lo > 0.0 || g.v.hi < 0.0 || g.d.iter().any(|d| d.lo > 0.0 || d.hi < 0.0);
            let by_args = match ins.op {
                Op::Tag(_) | Op::Lipschitz | Op::Real | Op::Un(UnOp::Neg | UnOp::Abs | UnOp::Square) => t(ins.a),
                Op::Bin(BinOp::Mul) => t(ins.a) && t(ins.b),
                Op::Bin(BinOp::Min) => (v(ins.a).lo > v(ins.b).hi || t(ins.a)) && (v(ins.b).lo > v(ins.a).hi || t(ins.b)),
                Op::Bin(BinOp::Max | BinOp::Emax) => (v(ins.a).hi < v(ins.b).lo || t(ins.a)) && (v(ins.b).hi < v(ins.a).lo || t(ins.b)),
                Op::Select => (v(ins.a).none_inside() || t(ins.b)) && (v(ins.a).all_inside() || t(ins.c)),
                _ => false,
            };
            thin.push(by_bounds || by_args);
        }
        thin
    }

    pub fn zeros_rise(&self, grads: &[crate::interval::G]) -> bool {
        let mut beside: Vec<(bool, bool)> = Vec::with_capacity(self.ssa.len());
        for (i, ins) in self.ssa.iter().enumerate() {
            let g = &grads[i];
            let s = |j: u32| beside[j as usize];
            let v = |j: u32| grads[j as usize].v;
            let swap = |(lo, hi): (bool, bool)| (hi, lo);
            let by_bounds = g.v.lo > 0.0 || g.v.hi < 0.0 || g.d.iter().any(|d| d.lo > 0.0 || d.hi < 0.0);
            let by_args = match ins.op {
                Op::Tag(_) | Op::Lipschitz | Op::Real => s(ins.a),
                Op::Un(UnOp::Neg) => swap(s(ins.a)),
                Op::Un(UnOp::Abs | UnOp::Square) => (false, s(ins.a).0 || s(ins.a).1),
                Op::Bin(BinOp::Mul) => match (v(ins.a), v(ins.b)) {
                    (_, w) if w.lo > 0.0 => s(ins.a),
                    (_, w) if w.hi < 0.0 => swap(s(ins.a)),
                    (w, _) if w.lo > 0.0 => s(ins.b),
                    (w, _) if w.hi < 0.0 => swap(s(ins.b)),
                    _ => (false, false),
                },
                Op::Bin(BinOp::Min) => {
                    let (na, nb) = (v(ins.a).lo > v(ins.b).hi, v(ins.b).lo > v(ins.a).hi);
                    ((na || s(ins.a).0) && (nb || s(ins.b).0), (na || s(ins.a).1 && v(ins.b).lo > 0.0) && (nb || s(ins.b).1 && v(ins.a).lo > 0.0))
                }
                Op::Bin(BinOp::Max | BinOp::Emax) => {
                    let (na, nb) = (v(ins.a).hi < v(ins.b).lo, v(ins.b).hi < v(ins.a).lo);
                    ((na || s(ins.a).0 && v(ins.b).hi < 0.0) && (nb || s(ins.b).0 && v(ins.a).hi < 0.0), (na || s(ins.a).1) && (nb || s(ins.b).1))
                }
                _ => (false, false),
            };
            beside.push((by_bounds || by_args.0, by_bounds || by_args.1));
        }
        beside.last().is_some_and(|b| b.1)
    }

    /// Then its zero set there, but for 0s of no volume inside the material, is one
    /// sheet.
    pub fn monotone(&self, choices: &[u8], grads: &[crate::interval::G], d: crate::V3) -> bool {
        matches!(self.sheet(choices, grads, None, d), Sheet::One)
    }

    /// The field lies between its branches' min and max, so along d every sign change
    /// is within sup |b - c| / (their least rate) of the others.
    pub fn sheet(&self, choices: &[u8], grads: &[crate::interval::G], centre: Option<(&[crate::interval::G], crate::V3)>, d: crate::V3) -> Sheet {
        self.sheet_way(choices, grads, centre, d).0
    }

    /// 1: below 0, then not; -1: the reverse; 2: it keeps one sign.
    pub fn sheet_way(&self, choices: &[u8], grads: &[crate::interval::G], centre: Option<(&[crate::interval::G], crate::V3)>, d: crate::V3) -> (Sheet, i8) {
        self.sheets(choices, grads).way(centre, d)
    }

    fn thin_zeros_live(&self, choices: &[u8], live: &[bool], grads: &[crate::interval::G]) -> Vec<bool> {
        let n = self.ssa.len();
        let mut thin: Vec<bool> = Vec::with_capacity(n);
        for (i, ins) in self.ssa.iter().enumerate() {
            if !live[i] {
                thin.push(false);
                continue;
            }
            if let Some(a) = self.pick(choices, i) {
                thin.push(thin[a as usize]);
                continue;
            }
            let g = &grads[i];
            let t = |j: u32| thin[j as usize];
            let v = |j: u32| grads[j as usize].v;
            let by_bounds = g.v.lo > 0.0 || g.v.hi < 0.0 || g.d.iter().any(|d| d.lo > 0.0 || d.hi < 0.0);
            let by_args = match ins.op {
                Op::Tag(_) | Op::Lipschitz | Op::Real | Op::Un(UnOp::Neg | UnOp::Abs | UnOp::Square) => t(ins.a),
                Op::Bin(BinOp::Mul) => t(ins.a) && t(ins.b),
                Op::Bin(BinOp::Min) => (v(ins.a).lo > v(ins.b).hi || t(ins.a)) && (v(ins.b).lo > v(ins.a).hi || t(ins.b)),
                Op::Bin(BinOp::Max | BinOp::Emax) => (v(ins.a).hi < v(ins.b).lo || t(ins.a)) && (v(ins.b).hi < v(ins.a).lo || t(ins.b)),
                Op::Select => (v(ins.a).none_inside() || t(ins.b)) && (v(ins.a).all_inside() || t(ins.c)),
                _ => false,
            };
            thin.push(by_bounds || by_args);
        }
        thin
    }

    pub fn sheets<'a>(&'a self, choices: &'a [u8], grads: &'a [crate::interval::G]) -> Sheets<'a> {
        let live = self.live(choices);
        self.sheets_live(choices, grads, live)
    }

    pub fn sheets_live<'a>(&'a self, choices: &'a [u8], grads: &'a [crate::interval::G], live: Vec<bool>) -> Sheets<'a> {
        let seams = self.seams(choices, &live);
        let thin = self.thin_zeros_live(choices, &live, grads);
        Sheets { tape: self, choices, grads, seams, thin, live }
    }

    /// Two gradients that may point alike (f and 2 f) meet in no crease.
    pub fn may_crease(&self, choices: &[u8], grads: &[crate::interval::G]) -> bool {
        self.turns(choices, grads, &crate::interval::apart)
    }

    pub fn may_turn(&self, choices: &[u8], grads: &[crate::interval::G]) -> bool {
        self.turns(choices, grads, &|_, _| true)
    }

    fn turns(&self, choices: &[u8], grads: &[crate::interval::G], apart: &dyn Fn(&[crate::interval::I; 3], &[crate::interval::I; 3]) -> bool) -> bool {
        let neg = |d: [crate::interval::I; 3]| d.map(|i| -i);
        let n = self.ssa.len();
        let mut live = vec![false; n];
        live[n - 1] = true;
        for i in (0..n).rev() {
            if !live[i] {
                continue;
            }
            let ins = &self.ssa[i];
            let g = |j: u32| grads[j as usize].d;
            let creased = match (ins.op, choices[i]) {
                (Op::Bin(BinOp::Min | BinOp::Max), BOTH) => apart(&g(ins.a), &g(ins.b)),
                // An emax is hypot (smooth) where both sides are above 0, and turns into its max
                // smoothly: it creases only where both may be at most 0.
                (Op::Bin(BinOp::Emax), BOTH) => grads[ins.a as usize].v.lo <= 0.0 && grads[ins.b as usize].v.lo <= 0.0 && apart(&g(ins.a), &g(ins.b)),
                (Op::Select, BOTH) => apart(&g(ins.b), &g(ins.c)),
                (Op::Un(UnOp::Abs), _) => {
                    let v = grads[ins.a as usize].v;
                    v.lo <= 0.0 && v.hi >= 0.0 && apart(&g(ins.a), &neg(g(ins.a)))
                }
                (Op::Un(UnOp::Floor), _) => {
                    let v = grads[ins.a as usize].v;
                    v.lo.floor() != v.hi.floor()
                }
                _ => false,
            };
            if creased {
                return true;
            }
            match self.pick(choices, i) {
                Some(a) => live[a as usize] = true,
                None => {
                    let (args, k) = ins.args();
                    for &a in &args[..k] {
                        live[a as usize] = true;
                    }
                }
            }
        }
        false
    }
}

pub struct Sheets<'a> {
    tape: &'a Tape,
    choices: &'a [u8],
    grads: &'a [crate::interval::G],
    live: Vec<bool>,
    seams: Vec<bool>,
    thin: Vec<bool>,
}

#[derive(Default)]
pub struct SheetScratch {
    r: Vec<crate::interval::I>,
    way: Vec<i8>,
    thick: Vec<f64>,
}

pub struct PointValues<'a> {
    tape: &'a Tape,
    ctx: &'a crate::eval::Ctx,
    centre: crate::V3,
    choices: &'a [u8],
    live: &'a [bool],
    vals: Option<Vec<crate::interval::I>>,
    pub read: usize,
}

impl<'a> PointValues<'a> {
    pub fn new(tape: &'a Tape, ctx: &'a crate::eval::Ctx, centre: crate::V3, choices: &'a [u8], live: &'a [bool]) -> Self {
        Self { tape, ctx, centre, choices, live, vals: None, read: 0 }
    }

    fn get(&mut self) -> &[crate::interval::I] {
        self.vals.get_or_insert_with(|| {
            self.read += self.tape.work(super::Pass::Box);
            crate::eval::eval_interval_every_live(self.tape, self.ctx, self.centre.map(crate::interval::I::point), self.choices, self.live)
        })
    }
}

enum CentreRef<'a, 'b> {
    None,
    Grads(&'a [crate::interval::G], crate::V3),
    Lazy(&'a mut PointValues<'b>, crate::V3, bool),
}

impl Sheets<'_> {
    pub fn switches(&self) -> bool {
        self.seams.contains(&true)
    }

    pub fn reads(&self) -> usize {
        self.live.iter().filter(|&&l| l).count()
    }

    pub fn live(&self) -> &[bool] {
        &self.live
    }

    pub fn sheet(&self, centre: Option<(&[crate::interval::G], crate::V3)>, d: crate::V3) -> Sheet {
        self.way(centre, d).0
    }

    pub fn way(&self, centre: Option<(&[crate::interval::G], crate::V3)>, d: crate::V3) -> (Sheet, i8) {
        let mut scratch = SheetScratch::default();
        let c = match centre {
            Some((at, half)) => CentreRef::Grads(at, half),
            None => CentreRef::None,
        };
        self.way_core(c, d, &mut scratch)
    }

    pub fn way_in(&self, d: crate::V3, scratch: &mut SheetScratch) -> (Sheet, i8) {
        self.way_core(CentreRef::None, d, scratch)
    }

    pub fn sheet_lazy(&self, pv: &mut PointValues<'_>, half: crate::V3, need_thin: bool, d: crate::V3, scratch: &mut SheetScratch) -> Sheet {
        self.way_core(CentreRef::Lazy(pv, half, need_thin), d, scratch).0
    }

    fn way_core(&self, mut centre: CentreRef<'_, '_>, d: crate::V3, scratch: &mut SheetScratch) -> (Sheet, i8) {
        use crate::interval::{I, add_o, div_o, hull, mul_o, sub_o};
        let (tape, choices, grads, thin) = (self.tape, self.choices, self.grads, &self.thin);
        let n = tape.ssa.len();
        scratch.r.clear();
        scratch.way.clear();
        scratch.thick.clear();
        scratch.r.reserve(n);
        scratch.way.reserve(n);
        scratch.thick.reserve(n);
        let (r, way, thick) = (&mut scratch.r, &mut scratch.way, &mut scratch.thick);
        let axis: Option<usize> = match d {
            [1.0, 0.0, 0.0] => Some(0),
            [0.0, 1.0, 0.0] => Some(1),
            [0.0, 0.0, 1.0] => Some(2),
            _ => None,
        };
        let v = |j: u32| grads[j as usize].v;
        let strip = |j: usize| tape.through(choices, j);
        let below = |j: u32| v(j).all_inside() || v(j).hi <= 0.0 && thin[j as usize];
        let not_below = |j: u32| v(j).none_inside();
        for i in 0..n {
            if !self.live[i] {
                r.push(I::point(0.0));
                way.push(0);
                thick.push(0.0);
                continue;
            }
            let ins = &tape.ssa[i];
            let at = |j: u32| r[j as usize];
            let by_gradient = || match axis {
                Some(a) => grads[i].d[a],
                None => {
                    let g = grads[i].d;
                    add_o(add_o(mul_o(g[0], I::point(d[0])), mul_o(g[1], I::point(d[1]))), mul_o(g[2], I::point(d[2])))
                }
            };
            let mut used_gradient = false;
            let rate = match (ins.op, choices[i]) {
                (Op::Var(Var::X), _) => I::point(d[0]),
                (Op::Var(Var::Y), _) => I::point(d[1]),
                (Op::Var(Var::Z), _) => I::point(d[2]),
                (Op::Var(_) | Op::Const(_) | Op::Within(_), _) => I::point(0.0),
                (Op::Tag(_) | Op::Lipschitz | Op::Real, _) => at(ins.a),
                (Op::Bin(BinOp::Add), _) => add_o(at(ins.a), at(ins.b)),
                (Op::Bin(BinOp::Sub), _) => sub_o(at(ins.a), at(ins.b)),
                (Op::Un(UnOp::Neg), _) => -at(ins.a),
                (Op::Bin(BinOp::Mul), _) => add_o(mul_o(v(ins.a), at(ins.b)), mul_o(v(ins.b), at(ins.a))),
                (Op::Un(UnOp::Square), _) => mul_o(mul_o(I::point(2.0), v(ins.a)), at(ins.a)),
                (Op::Un(UnOp::Sqrt), _) if v(ins.a).lo > 0.0 => {
                    let (lo, hi) = (v(ins.a).lo, v(ins.a).hi);
                    let k = I::new(0.5 / hi.sqrt() * (1.0 - 1e-15), 0.5 / lo.sqrt() * (1.0 + 1e-15));
                    mul_o(k, at(ins.a))
                }
                (Op::Un(UnOp::Abs), _) if v(ins.a).lo > 0.0 => at(ins.a),
                (Op::Un(UnOp::Abs), _) if v(ins.a).hi < 0.0 => -at(ins.a),
                (Op::Un(UnOp::Abs), _) => hull(at(ins.a), -at(ins.a)),
                (Op::Bin(BinOp::Div), _) if v(ins.b).lo > 0.0 || v(ins.b).hi < 0.0 => {
                    div_o(sub_o(mul_o(at(ins.a), v(ins.b)), mul_o(v(ins.a), at(ins.b))), mul_o(v(ins.b), v(ins.b)))
                }
                (Op::Bin(BinOp::Min | BinOp::Max | BinOp::Emax), FIRST) => at(ins.a),
                (Op::Bin(BinOp::Min | BinOp::Max | BinOp::Emax), SECOND) => at(ins.b),
                (Op::Bin(BinOp::Min | BinOp::Max), BOTH) => hull(at(ins.a), at(ins.b)),
                // Its sides' rates weighted by a / hypot and b / hypot (squares summing to 1):
                // their hull, up to sqrt 2 times.
                (Op::Bin(BinOp::Emax), BOTH) => {
                    let h = hull(at(ins.a), at(ins.b));
                    let s = std::f64::consts::SQRT_2 * (1.0 + 1e-15);
                    I::new(h.lo.min(s * h.lo), h.hi.max(s * h.hi))
                }
                (Op::Select, FIRST) => at(ins.b),
                (Op::Select, SECOND) => at(ins.c),
                // A select that may switch along d jumps where it does, unless its condition is
                // constant along d or its branches are one field.
                (Op::Select, BOTH) => {
                    let still = at(ins.a) == I::point(0.0);
                    match still || !self.seams[i] {
                        true => hull(at(ins.b), at(ins.c)),
                        false => I::ENTIRE,
                    }
                }
                _ => {
                    used_gradient = true;
                    by_gradient()
                }
            };
            // A singleton (an enclosed constant's zero rate) cannot be tightened. Keep the
            // chain rule if the bounds miss.
            let rate = if used_gradient || rate.lo == rate.hi {
                rate
            } else {
                let grad = by_gradient();
                let (lo, hi) = (rate.lo.max(grad.lo), rate.hi.min(grad.hi));
                if lo <= hi { I::new(lo, hi) } else { rate }
            };
            r.push(rate);
            let w = |j: u32| way[j as usize];
            let by_rate = if rate.lo > 0.0 {
                1
            } else if rate.hi < 0.0 {
                -1
            } else {
                0
            };
            let alike = |a: i8, b: i8| match (a, b) {
                (2, x) | (x, 2) => x,
                (a, b) if a == b => a,
                _ => 0,
            };
            let t = |j: u32| thick[j as usize];
            let both = |a: u32, b: u32| (alike(w(a), w(b)), add_o(I::point(t(a)), I::point(t(b))).hi);
            let by_sign: (i8, f64) = match (ins.op, choices[i]) {
                (Op::Tag(_) | Op::Lipschitz | Op::Real, _) => (w(ins.a), t(ins.a)),
                // A negation swaps inside and not only away from 0 (a 0 is inside neither way),
                // so it changes sign the other way only where its argument's 0 has no volume.
                (Op::Un(UnOp::Neg), _) => match w(ins.a) {
                    x @ (1 | -1) if thin[ins.a as usize] => (-x, t(ins.a)),
                    _ => (0, 0.0),
                },
                (Op::Bin(BinOp::Min | BinOp::Max | BinOp::Emax), FIRST) => (w(ins.a), t(ins.a)),
                (Op::Bin(BinOp::Min | BinOp::Max | BinOp::Emax), SECOND) => (w(ins.b), t(ins.b)),
                (Op::Select, FIRST) => (w(ins.b), t(ins.b)),
                (Op::Select, SECOND) => (w(ins.c), t(ins.c)),
                (Op::Bin(BinOp::Max | BinOp::Emax), BOTH) if below(ins.a) => (w(ins.b), t(ins.b)),
                (Op::Bin(BinOp::Max | BinOp::Emax), BOTH) if below(ins.b) => (w(ins.a), t(ins.a)),
                (Op::Bin(BinOp::Min), BOTH) if not_below(ins.a) => (w(ins.b), t(ins.b)),
                (Op::Bin(BinOp::Min), BOTH) if not_below(ins.b) => (w(ins.a), t(ins.a)),
                (Op::Bin(BinOp::Min | BinOp::Max | BinOp::Emax), BOTH) => both(ins.a, ins.b),
                (Op::Bin(BinOp::Mul), _) if v(ins.b).lo > 0.0 => (w(ins.a), t(ins.a)),
                (Op::Bin(BinOp::Mul), _) if v(ins.a).lo > 0.0 => (w(ins.b), t(ins.b)),
                // |x| - y is below 0 where both x - y and -x - y are: where one of them is below
                // 0 throughout, as the other's rate shows.
                (Op::Bin(BinOp::Sub), _) if matches!(tape.ssa[strip(ins.a as usize)].op, Op::Un(UnOp::Abs)) => {
                    let (x, y) = (tape.ssa[strip(ins.a as usize)].a, ins.b);
                    let rate = if add_o(v(x), v(y)).lo > 0.0 {
                        sub_o(r[x as usize], r[y as usize])
                    } else if sub_o(v(x), v(y)).hi < 0.0 {
                        -add_o(r[x as usize], r[y as usize])
                    } else {
                        I::point(0.0)
                    };
                    (i8::from(rate.lo > 0.0) - i8::from(rate.hi < 0.0), 0.0)
                }
                (Op::Select, BOTH) => {
                    let (rb, rc) = (r[ins.b as usize], r[ins.c as usize]);
                    let least = if rb.lo > 0.0 && rc.lo > 0.0 {
                        rb.lo.min(rc.lo)
                    } else if rb.hi < 0.0 && rc.hi < 0.0 {
                        (-rb.hi).min(-rc.hi)
                    } else {
                        0.0
                    };
                    if least > 0.0 {
                        let (gb, gc) = (grads[ins.b as usize].d, grads[ins.c as usize].d);
                        let slope_gap_of = |half: crate::V3| {
                            (0..3)
                                .fold(I::point(0.0), |acc, k| {
                                    let diff = I::point(crate::interval::mag(sub_o(gb[k], gc[k])));
                                    add_o(acc, mul_o(diff, I::point(half[k])))
                                })
                                .hi
                        };
                        let gap = match &mut centre {
                            CentreRef::None => f64::NAN,
                            CentreRef::Grads(at, half) => {
                                let centre_gap = crate::interval::mag(sub_o(at[ins.b as usize].v, at[ins.c as usize].v));
                                add_o(I::point(centre_gap), I::point(slope_gap_of(*half))).hi
                            }
                            CentreRef::Lazy(pv, half, need_thin) => {
                                let slope_gap = slope_gap_of(*half);
                                if !*need_thin && !(slope_gap == 0.0) {
                                    f64::NAN
                                } else {
                                    let at = pv.get();
                                    let centre_gap = crate::interval::mag(sub_o(at[ins.b as usize], at[ins.c as usize]));
                                    add_o(I::point(centre_gap), I::point(slope_gap)).hi
                                }
                            }
                        };
                        // Round outward so a positive subnormal gap never underflows to 0.0 (Sheet::One).
                        let thickness = if gap == 0.0 {
                            0.0
                        } else if gap.is_finite() {
                            mul_o(div_o(I::point(gap), I::point(least)), I::point(1.0 + 1e-12)).hi
                        } else {
                            f64::NAN
                        };
                        match thickness.is_finite() {
                            true => (if rb.lo > 0.0 { 1 } else { -1 }, thickness),
                            false => (0, 0.0),
                        }
                    } else {
                        (0, 0.0)
                    }
                }
                _ => (0, 0.0),
            };
            let kept = below(i as u32) || not_below(i as u32);
            let (wi, ti) = if kept {
                (2, 0.0)
            } else if by_rate != 0 {
                (by_rate, 0.0)
            } else {
                by_sign
            };
            way.push(wi);
            thick.push(ti);
        }
        let held = match (way[n - 1], thick[n - 1]) {
            (0, _) => Sheet::Unknown,
            (_, 0.0) => Sheet::One,
            (_, t) if t.is_finite() => Sheet::Thin(t),
            _ => Sheet::Unknown,
        };
        (held, way[n - 1])
    }
}
