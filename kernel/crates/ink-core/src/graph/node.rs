pub type NodeId = u32;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Var {
    X,
    Y,
    Z,
    T,
    Param(u32),
}

impl Var {
    #[inline]
    pub fn axis(self) -> Option<usize> {
        match self {
            Var::X => Some(0),
            Var::Y => Some(1),
            Var::Z => Some(2),
            _ => None,
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum UnOp {
    Neg,
    Abs,
    Sqrt,
    Square,
    Exp,
    Ln,
    Sin,
    Cos,
    Tan,
    Floor,
    /// pi exact: a whole turn of degrees is exactly 2 pi.
    Rad,
    /// pi exact: atan2's branches, a whole turn apart, are exactly 360 apart.
    Deg,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum BinOp {
    Add,
    Sub,
    Mul,
    Div,
    Min,
    Max,
    Atan2,
    Pow,
    /// Euclidean max: sqrt(a^2 + b^2) where both are positive, else max(a, b). Its
    /// branches never add up, so it stays 1-Lipschitz.
    Emax,
}

impl UnOp {
    /// Each at its `index`: a new one must be listed.
    pub const ALL: [UnOp; 12] = [UnOp::Neg, UnOp::Abs, UnOp::Sqrt, UnOp::Square, UnOp::Exp, UnOp::Ln, UnOp::Sin, UnOp::Cos, UnOp::Tan, UnOp::Floor, UnOp::Rad, UnOp::Deg];

    pub fn index(self) -> usize {
        match self {
            UnOp::Neg => 0,
            UnOp::Abs => 1,
            UnOp::Sqrt => 2,
            UnOp::Square => 3,
            UnOp::Exp => 4,
            UnOp::Ln => 5,
            UnOp::Sin => 6,
            UnOp::Cos => 7,
            UnOp::Tan => 8,
            UnOp::Floor => 9,
            UnOp::Rad => 10,
            UnOp::Deg => 11,
        }
    }
}

impl BinOp {
    /// Each at its `index`: a new one must be listed.
    pub const ALL: [BinOp; 9] = [BinOp::Add, BinOp::Sub, BinOp::Mul, BinOp::Div, BinOp::Min, BinOp::Max, BinOp::Atan2, BinOp::Pow, BinOp::Emax];

    pub fn index(self) -> usize {
        match self {
            BinOp::Add => 0,
            BinOp::Sub => 1,
            BinOp::Mul => 2,
            BinOp::Div => 3,
            BinOp::Min => 4,
            BinOp::Max => 5,
            BinOp::Atan2 => 6,
            BinOp::Pow => 7,
            BinOp::Emax => 8,
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub enum Node {
    Const(f64),
    Var(Var),
    Un(UnOp, NodeId),
    Bin(BinOp, NodeId, NodeId),
    /// `a` where `c < 0`, else `b`.
    Select(NodeId, NodeId, NodeId),
    Tag(u32, NodeId),
    Grid(u32, u8, [NodeId; 3]),
    /// `Read(g, path, a, at)`: grid g at Frame `at` along derivative `path`; in value
    /// it is `a`.
    Read(u32, u32, NodeId, NodeId),
    /// `Lipschitz(a, k, frame)`: `a`, promised k-Lipschitz in the frame's coordinates.
    Lipschitz(NodeId, NodeId, NodeId),
    /// Value 0.
    Frame([NodeId; 3]),
    /// `Deriv(a, f, axis)`: `a`, which is f's derivative along x, y or z; ranges also
    /// hold it within f's gradient bounds. Along t (axis 3) it only marks a as read
    /// from f's derivative, which the formula drops where f jumps.
    Deriv(NodeId, NodeId, u8),
    /// A constants-and-params value read as a real number, bounded outward, not
    /// taken in floats: 1e16 + (x - y) + 0.5 along x = y is not its float.
    Real(NodeId),
    /// Ranges bound what reads it over all of lo..hi; a point reads the float v.
    /// Never fixed. The u64 is its identity (Graph::within).
    Within(NodeId, NodeId, NodeId, u64),
    /// Holds `a` and `b` by reference, so nested fillets do not multiply the tape.
    CornerReach(u32, NodeId, NodeId, NodeId),
}

impl Node {
    pub fn children(&self) -> ([NodeId; 3], usize) {
        match *self {
            Node::Const(_) | Node::Var(_) => ([0; 3], 0),
            Node::Un(_, a) => ([a, 0, 0], 1),
            Node::Bin(_, a, b) => ([a, b, 0], 2),
            Node::Select(c, a, b) | Node::Lipschitz(c, a, b) | Node::Within(c, a, b, _) | Node::CornerReach(_, c, a, b) => ([c, a, b], 3),
            Node::Tag(_, a) | Node::Real(a) => ([a, 0, 0], 1),
            Node::Read(_, _, a, at) => ([a, at, 0], 2),
            Node::Deriv(a, f, _) => ([a, f, 0], 2),
            Node::Grid(_, _, c) | Node::Frame(c) => (c, 3),
        }
    }
}
