use crate::graph::{BinOp, UnOp, Var};

#[derive(Clone, Copy, Debug)]
pub enum Op {
    Const(f64),
    Var(Var),
    Un(UnOp),
    Bin(BinOp),
    /// a = condition, b = value where a < 0, c = value otherwise.
    Select,
    Tag(u32),
    Grid(u32, u8),
    /// At the frame b: a. c is no argument: it indexes `Tape::forms`, the read's form
    /// over x, y, z, whose gradient the point derivatives chain.
    Read,
    /// a, promised k-Lipschitz (k = b) in the frame c.
    Lipschitz,
    /// Value 0.
    Frame,
    Deriv(u8),
    Real,
    /// Known only within the constants a..b, c at a point: never fixed.
    Within(u64),
    /// a = radius, b = frame (`Op::Frame`), c = guard (active where < 0, else 0).
    CornerReach(u32, u32),
}

#[derive(Clone, Copy, Debug)]
pub struct Ins {
    pub op: Op,
    pub out: u32,
    pub a: u32,
    pub b: u32,
    pub c: u32,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Pass {
    Point,
    Gradient,
    Box,
}

impl Op {
    /// Retired machine instructions beyond its operands', on a Zen 5 core with
    /// AVX-512 (a point's share of its lanes).
    pub fn work(self, pass: Pass) -> usize {
        let [point, gradient, range] = match self {
            Op::Const(_) | Op::Var(_) => [1, 50, 60],
            Op::Bin(BinOp::Mul) => [1, 117, 300],
            Op::Bin(BinOp::Div) => [2, 130, 255],
            Op::Un(UnOp::Floor) => [1, 65, 275],
            Op::Un(UnOp::Rad | UnOp::Deg) => [15, 65, 350],
            Op::Bin(BinOp::Emax) => [70, 175, 520],
            Op::Un(UnOp::Exp | UnOp::Ln) => [78, 130, 375],
            Op::Un(UnOp::Sin | UnOp::Cos) => [93, 218, 490],
            Op::Un(UnOp::Tan) => [121, 171, 490],
            Op::Bin(BinOp::Atan2) => [120, 235, 690],
            Op::Bin(BinOp::Pow) => [273, 775, 980],
            Op::Grid(..) | Op::Read => [780, 8300, 6300],
            Op::CornerReach(..) => [100, 150, 300],
            _ => [1, 70, 120],
        };
        match pass {
            Pass::Point => point,
            Pass::Gradient => gradient,
            Pass::Box => range,
        }
    }
}

impl Ins {
    #[inline(always)]
    pub fn args(&self) -> ([u32; 3], usize) {
        match self.op {
            Op::Const(_) | Op::Var(_) => ([0; 3], 0),
            Op::Un(_) | Op::Tag(_) | Op::Real => ([self.a, 0, 0], 1),
            Op::Bin(_) | Op::Read | Op::Deriv(_) => ([self.a, self.b, 0], 2),
            Op::Select | Op::Grid(..) | Op::Lipschitz | Op::Frame | Op::Within(_) | Op::CornerReach(..) => ([self.a, self.b, self.c], 3),
        }
    }

    #[inline(always)]
    pub(crate) fn remap_args(mut self, mut f: impl FnMut(u32) -> u32) -> Ins {
        let (_, k) = self.args();
        if k > 0 {
            self.a = f(self.a);
        }
        if k > 1 {
            self.b = f(self.b);
        }
        if k > 2 {
            self.c = f(self.c);
        }
        self
    }
}
