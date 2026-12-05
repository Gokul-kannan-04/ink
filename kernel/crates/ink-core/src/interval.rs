//! Directed rounding: every inexact result is widened outward by whole ulps (one
//! for correctly rounded +, -, *, /, sqrt, on the side its exact error lies, so
//! exact results stay exact; more for library transcendentals). Min, max, abs,
//! negation and floor are exact. Bounds hold for the real-number result.

use crate::graph::{BinOp, UnOp, emax_f64};
use crate::tape::{BOTH, FIRST, SECOND};
use std::f64::consts::{FRAC_PI_2, PI, TAU};

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct I {
    pub lo: f64,
    pub hi: f64,
}

impl I {
    pub const ENTIRE: I = I { lo: f64::NEG_INFINITY, hi: f64::INFINITY };

    #[inline]
    pub fn new(lo: f64, hi: f64) -> I {
        if lo.is_nan() || hi.is_nan() { I::ENTIRE } else { I { lo, hi } }
    }

    #[inline]
    pub fn point(v: f64) -> I {
        I::new(v, v)
    }

    #[inline]
    pub fn contains(&self, v: f64) -> bool {
        self.lo <= v && v <= self.hi
    }

    #[inline]
    /// Halved before the sum (0.5 (lo + hi) overflows near 1e308) and clamped into
    /// it (the halvings round below 2^-1021). NaN with both ends infinite.
    pub fn mid(&self) -> f64 {
        (0.5 * self.lo + 0.5 * self.hi).clamp(self.lo, self.hi)
    }

    #[inline]
    pub fn is_finite(self) -> bool {
        self.lo.is_finite() && self.hi.is_finite()
    }

    fn contains_zero(&self) -> bool {
        self.lo <= 0.0 && self.hi >= 0.0
    }
}

impl std::ops::Neg for I {
    type Output = I;

    #[inline]
    fn neg(self) -> I {
        I::new(-self.hi, -self.lo)
    }
}

// e = exact - r, found exactly by an error-free transformation (two-sum, or
// fma's residual), or NaN where it is not (overflow, near underflow). A bound
// moves one ulp out only on the side the exact result lies (3.175 - 3.175 is 0),
// chosen without a branch, as the error's sign is as good as random.

#[inline]
fn down(r: f64, e: f64) -> f64 {
    std::hint::select_unpredictable(e >= 0.0, r, r.next_down())
}

#[inline]
fn up(r: f64, e: f64) -> f64 {
    std::hint::select_unpredictable(e <= 0.0, r, r.next_up())
}

/// Results smaller than this may have lost bits to underflow: their rounding
/// error is not taken as exact.
const TINY: f64 = f64::MIN_POSITIVE * (1u64 << 54) as f64;

#[inline]
/// Fast two-sum, the larger magnitude first: exact in round-to-nearest; past
/// overflow an infinite error of the right sign, or NaN.
fn sum_err(x: f64, y: f64) -> (f64, f64) {
    let s = x + y;
    let (big, small) = if x.abs() >= y.abs() { (x, y) } else { (y, x) };
    (s, small - (s - big))
}

/// 0 times anything is 0: as a limit (real numbers in a range are finite) and as
/// a value.
fn prod_err(x: f64, y: f64) -> (f64, f64) {
    if x == 0.0 || y == 0.0 {
        return (0.0, 0.0);
    }
    let p = x * y;
    (p, if p.abs() >= TINY { x.mul_add(y, -p) } else { f64::NAN })
}

/// x - q y is exact by fma when the quotient is normal and x is far from
/// underflow, and x / y - q = (x - q y) / y.
fn quot_err(x: f64, y: f64) -> (f64, f64) {
    if x == 0.0 {
        return (x / y, 0.0);
    }
    let q = x / y;
    let ok = x.abs() >= TINY && q.abs() >= f64::MIN_POSITIVE && q.is_finite() && y.is_finite();
    (q, if ok { (-q).mul_add(y, x) * y.signum() } else { f64::NAN })
}

/// Every endpoint pair that ties for an end is rounded by its own error: equal
/// rounded products can err either way.
fn mul(a: I, b: I) -> I {
    if a.lo == a.hi || b.lo == b.hi {
        let (c, r) = if a.lo == a.hi { (a.lo, b) } else { (b.lo, a) };
        if c == 0.0 {
            return I::point(0.0);
        }
        let (x, y) = if c > 0.0 { (r.lo, r.hi) } else { (r.hi, r.lo) };
        let ((p, ep), (q, eq)) = (prod_err(c, x), prod_err(c, y));
        return I::new(down(p, ep), up(q, eq));
    }
    // A constant turn coefficient usually has one sign: monotonicity picks the
    // extreme corners before multiplying.
    let extremes = |x, y, z, w| {
        let (p, ep) = prod_err(x, y);
        let (q, eq) = prod_err(z, w);
        I::new(down(p, ep), up(q, eq))
    };
    let (s, r) = if a.lo >= 0.0 || a.hi <= 0.0 { (a, b) } else { (b, a) };
    if s.lo >= 0.0 {
        return extremes(if r.lo < 0.0 { s.hi } else { s.lo }, r.lo, if r.hi < 0.0 { s.lo } else { s.hi }, r.hi);
    }
    if s.hi <= 0.0 {
        return extremes(if r.hi < 0.0 { s.hi } else { s.lo }, r.hi, if r.lo < 0.0 { s.lo } else { s.hi }, r.lo);
    }
    let f = [(a.lo, b.lo), (a.lo, b.hi), (a.hi, b.lo), (a.hi, b.hi)].map(|(x, y)| prod_err(x, y));
    if f.iter().any(|v| v.0.is_nan()) {
        return I::ENTIRE;
    }
    I::new(f.iter().map(|&(p, e)| down(p, e)).fold(f64::INFINITY, f64::min), f.iter().map(|&(p, e)| up(p, e)).fold(f64::NEG_INFINITY, f64::max))
}

/// Not via the reciprocal: 1 / b can overflow where a / b is fine (u / u for the
/// least subnormal u), and two roundings exceed one ulp.
fn div(a: I, b: I) -> I {
    // x / 0 = 0.
    if b.lo == 0.0 && b.hi == 0.0 {
        return I::point(0.0);
    }
    if b.contains_zero() {
        return I::ENTIRE;
    }
    if b.hi < 0.0 {
        return div(-a, -b);
    }
    let (lo, el) = quot_err(a.lo, if a.lo >= 0.0 { b.hi } else { b.lo });
    let (hi, eh) = quot_err(a.hi, if a.hi >= 0.0 { b.lo } else { b.hi });
    I::new(down(lo, el), up(hi, eh))
}

fn abs(a: I) -> I {
    if a.lo >= 0.0 {
        a
    } else if a.hi <= 0.0 {
        -a
    } else {
        I::new(0.0, (-a.lo).max(a.hi))
    }
}

fn sin(a: I) -> I {
    if !a.is_finite() || a.hi - a.lo >= TAU {
        return I::new(-1.0, 1.0);
    }
    let (s0, s1) = (libm::sin(a.lo), libm::sin(a.hi));
    let mut lo = s0.min(s1);
    let mut hi = s0.max(s1);
    // Maxima at pi/2 + 2k pi, minima at -pi/2 + 2k pi, found with slack, so
    // rounding can only add an extremum.
    let slack = 8.0 * (mag(a) + TAU).next_up().max(1.0) * f64::EPSILON;
    let k = ((a.lo - FRAC_PI_2 - slack) / TAU).ceil();
    if FRAC_PI_2 + TAU * k <= a.hi + slack {
        hi = 1.0;
    }
    let k = ((a.lo + FRAC_PI_2 - slack) / TAU).ceil();
    if -FRAC_PI_2 + TAU * k <= a.hi + slack {
        lo = -1.0;
    }
    I::new(lo, hi)
}

fn tan(a: I) -> I {
    if !a.is_finite() || a.hi - a.lo >= PI {
        return I::ENTIRE;
    }
    // Poles at pi/2 + k pi, found with slack, so rounding of the constants and of
    // k pi can only add a pole.
    let slack = 8.0 * (mag(a) + PI).next_up().max(1.0) * f64::EPSILON;
    let k = ((a.lo - FRAC_PI_2 - slack) / PI).ceil();
    if FRAC_PI_2 + PI * k <= a.hi + slack {
        return I::ENTIRE;
    }
    I::new(libm::tan(a.lo), libm::tan(a.hi))
}

/// Exact at 0, else four ulps out (ulps_un).
fn atan(a: I) -> I {
    if a.lo == 0.0 && a.hi == 0.0 {
        return I::point(0.0);
    }
    widen(I::new(libm::atan(a.lo), libm::atan(a.hi)), 4)
}

fn ln(a: I) -> I {
    // ln 0 = -inf; ln of a negative is 0.
    if a.hi < 0.0 {
        return I::point(0.0);
    }
    let f = |v: f64| if v > 0.0 { libm::log(v) } else { f64::NEG_INFINITY };
    let r = I::new(f(a.lo), f(a.hi));
    if a.lo < 0.0 { hull(r, I::point(0.0)) } else { r }
}

fn exp(a: I) -> I {
    I::new(libm::exp(a.lo), libm::exp(a.hi))
}

/// Composed of outward-rounded rules, with pi/2 and pi enclosed by the floats
/// either side. Not ulps added at the end: near the +x axis pi/2 - atan(x / y)
/// cancels to a small angle, whose rounding errors are ulps of pi/2 (2e-16),
/// billions of ulps of an angle of 1e-10.
fn atan2(y: I, x: I) -> I {
    let half_pi = I::new(FRAC_PI_2, FRAC_PI_2.next_up());
    let atan_of = |a: I, b: I| atan(bin(BinOp::Div, a, b).0);
    if x.lo > 0.0 {
        atan_of(y, x)
    } else if y.lo > 0.0 {
        sub_o(half_pi, atan_of(x, y))
    } else if y.hi < 0.0 {
        sub_o(-half_pi, atan_of(x, y))
    } else if y.lo >= 0.0 && x.hi < 0.0 {
        // One zero: the negative x axis is +pi, so y >= 0 left of the y axis stays on
        // the upper side of the cut.
        sub_o(I::new(PI, PI.next_up()), atan_of(y, -x))
    } else {
        I::new(-PI.next_up(), PI.next_up())
    }
}

/// Over x < 0 throughout, the branch taken where y >= 0 (`up`) or y < 0,
/// continued over the whole region.
pub fn atan2_branch(y: I, x: I, up: bool) -> I {
    let (pi, a) = (I::new(PI, PI.next_up()), atan(bin(BinOp::Div, y, x).0));
    if up { add_o(pi, a) } else { sub_o(a, pi) }
}

/// Every product rounded in one direction: a fixed allowance of ulps is no bound,
/// as repeated squaring's errors grow with n (31 ulps at n = 64).
fn powi_dir(m: f64, n: u64, round_up: bool) -> f64 {
    let step = |x: f64, y: f64| {
        let (p, e) = prod_err(x, y);
        if round_up { up(p, e) } else { down(p, e).max(0.0) }
    };
    let (mut r, mut b, mut n) = (None, m, n);
    loop {
        if n & 1 == 1 {
            r = Some(r.map_or(b, |r| step(r, b)));
        }
        n >>= 1;
        if n == 0 {
            return r.unwrap_or(1.0);
        }
        b = step(b, b);
    }
}

fn powi(a: I, n: i64) -> I {
    if n == 0 {
        return I::point(1.0);
    }
    if n < 0 {
        // pow(0, n < 0) is +inf (not 1 / 0, which the value rules make 0).
        let p = powi(a, -n);
        if p.lo == 0.0 && p.hi == 0.0 {
            return I::point(f64::INFINITY);
        }
        if p.contains_zero() {
            return I::ENTIRE;
        }
        return div_o(I::point(1.0), p);
    }
    let n = n as u64;
    let signed = |v: f64, up: bool| if v >= 0.0 { powi_dir(v, n, up) } else { -powi_dir(-v, n, !up) };
    if n.is_multiple_of(2) {
        let m = abs(a);
        I::new(powi_dir(m.lo, n, false), powi_dir(m.hi, n, true))
    } else {
        I::new(signed(a.lo, false), signed(a.hi, true))
    }
}

fn pow(a: I, b: I) -> I {
    if b.lo == b.hi && b.lo.fract() == 0.0 && b.lo.abs() < 1e9 {
        return powi(a, b.lo as i64);
    }
    let of = |m: I| {
        let r = widen(exp(widen(mul(b, widen(ln(m), 4)), 2)), 4);
        if m.lo == 0.0 { I::new(0.0f64.min(r.lo), r.hi) } else { r }
    };
    let pos = (a.hi >= 0.0).then(|| of(I::new(a.lo.max(0.0), a.hi)));
    if a.lo >= 0.0 {
        return pos.unwrap();
    }
    // Negative bases: 0 where the exponent is not a whole number, and +-|a|^n at
    // whole numbers n in b.
    let mut r = pos.map_or(I::point(0.0), |p| hull(p, I::point(0.0)));
    if b.lo.ceil() <= b.hi {
        let m = of(I::new(if a.hi < 0.0 { -a.hi } else { 0.0 }, -a.lo)).hi;
        r = hull(r, I::new(-m, m));
    }
    r
}

pub fn widen(i: I, k: u32) -> I {
    let (mut lo, mut hi) = (i.lo, i.hi);
    for _ in 0..k {
        lo = lo.next_down();
        hi = hi.next_up();
    }
    I::new(lo, hi)
}

/// Four ulps for one call of `libm` (musl's, FreeBSD's routines: under one ulp
/// for exp and ln, "nearly rounded" for sin and tan, no stated bound for atan).
/// An op of several roundings composes these rules instead: an allowance at the
/// end covers the last rounding, not earlier errors carried through it.
fn ulps_un(op: UnOp) -> u32 {
    match op {
        // Sqrt and square are rounded by their errors (un_rounded).
        UnOp::Neg | UnOp::Abs | UnOp::Floor | UnOp::Sqrt | UnOp::Square | UnOp::Rad | UnOp::Deg => 0,
        UnOp::Exp | UnOp::Ln | UnOp::Sin | UnOp::Cos | UnOp::Tan => 4,
    }
}

/// At every other float (an algebraic number) each value is transcendental
/// (Lindemann-Weierstrass), so a point's bound there is never exact.
fn exact_at(op: UnOp, x: f64) -> Option<f64> {
    match op {
        UnOp::Sin | UnOp::Tan if x == 0.0 => Some(0.0),
        UnOp::Cos | UnOp::Exp if x == 0.0 => Some(1.0),
        UnOp::Ln if x == 1.0 => Some(0.0),
        _ => None,
    }
}

pub fn un(op: UnOp, a: I) -> I {
    // Exact results stay exact: a point on the +x axis has angle 0, not a few ulps
    // either side of a wrap at 0.
    if let Some(v) = exact_at(op, a.lo).filter(|_| a.lo == a.hi) {
        return I::point(v);
    }
    let r = widen(un_rounded(op, a), ulps_un(op));
    match op {
        // cos(a) = sin(a + pi/2): the float sum is within half an ulp of m of the real
        // one, FRAC_PI_2 within 6.2e-17 of pi/2 (0.28 ulp), so sin moves under 0.78 ulp
        // of m; subtracting e rounds by half an ulp more: 1.28 ulps, under the 4 allowed.
        UnOp::Cos => {
            let m = mag(a) + FRAC_PI_2;
            let e = 4.0 * (m.next_up() - m);
            I::new((r.lo - e).max(-1.0), (r.hi + e).min(1.0))
        }
        // Never negative: rounding must not take the bound below 0.
        UnOp::Sqrt | UnOp::Square => I::new(r.lo.max(0.0), r.hi),
        _ => r,
    }
}

fn un_rounded(op: UnOp, a: I) -> I {
    match op {
        UnOp::Neg => -a,
        UnOp::Abs => abs(a),
        UnOp::Sqrt => {
            // sqrt(x) - r has the sign of x - r^2, exact by fma for x far from underflow.
            let root = |x: f64| {
                let r = x.max(0.0).sqrt();
                (
                    r,
                    if x == 0.0 {
                        0.0
                    } else if x >= TINY {
                        (-r).mul_add(r, x)
                    } else {
                        f64::NAN
                    },
                )
            };
            let ((lo, el), (hi, eh)) = (root(a.lo), root(a.hi));
            I::new(down(lo, el), up(hi, eh))
        }
        UnOp::Square => {
            let m = abs(a);
            let ((lo, el), (hi, eh)) = (prod_err(m.lo, m.lo), prod_err(m.hi, m.hi));
            I::new(down(lo, el), up(hi, eh))
        }
        UnOp::Exp => exp(a),
        UnOp::Ln => ln(a),
        UnOp::Sin => sin(a),
        UnOp::Cos => sin(I::new(a.lo + FRAC_PI_2, a.hi + FRAC_PI_2)),
        UnOp::Tan => tan(a),
        UnOp::Floor => I::new(a.lo.floor(), a.hi.floor()),
        UnOp::Rad => mul_o(a, RAD),
        UnOp::Deg => mul_o(a, DEG),
    }
}

/// pi / 180 between adjacent floats: the nearest, below it, and the next.
pub const RAD: I = I { lo: 0.017453292519943295, hi: 0.0174532925199433 };
/// 180 / pi likewise: the float before the nearest, and the nearest, above it.
pub const DEG: I = I { lo: 57.295779513082316, hi: 57.29577951308232 };

/// Rounded outward only where inexact: a field exactly 0 on a face bounds to 0
/// there, and opposite faces' slopes cancel exactly. Small enough to inline.
#[inline(always)]
pub fn bin(op: BinOp, a: I, b: I) -> (I, u8) {
    match op {
        BinOp::Add => (add_o(a, b), BOTH),
        BinOp::Sub => (sub_o(a, b), BOTH),
        BinOp::Mul => (mul(a, b), BOTH),
        BinOp::Div => (div(a, b), BOTH),
        // Decided only when strictly apart: where the ranges touch the two may tie, and
        // there the derivative is the average of both sides.
        BinOp::Min => {
            if a.hi < b.lo {
                (a, FIRST)
            } else if b.hi < a.lo {
                (b, SECOND)
            } else {
                (I::new(a.lo.min(b.lo), a.hi.min(b.hi)), BOTH)
            }
        }
        BinOp::Max => {
            if a.lo > b.hi {
                (a, FIRST)
            } else if b.lo > a.hi {
                (b, SECOND)
            } else {
                (I::new(a.lo.max(b.lo), a.hi.max(b.hi)), BOTH)
            }
        }
        BinOp::Atan2 => (atan2(a, b), BOTH),
        BinOp::Pow => (pow(a, b), BOTH),
        BinOp::Emax => emax(a, b),
    }
}

/// Nondecreasing in both arguments; with one side <= 0 it is max, exact, else
/// one hypot call (no overflow or underflow on the way), allowed 4 ulps.
fn emax(a: I, b: I) -> (I, u8) {
    let c = if b.hi <= 0.0 && b.hi < a.lo {
        FIRST
    } else if a.hi <= 0.0 && a.hi < b.lo {
        SECOND
    } else {
        BOTH
    };
    let hypot = |x: f64, y: f64| x > 0.0 && y > 0.0;
    let lo = emax_f64(a.lo, b.lo);
    let hi = emax_f64(a.hi, b.hi);
    let lo = if hypot(a.lo, b.lo) { widen(I::point(lo), 4).lo } else { lo };
    let hi = if hypot(a.hi, b.hi) { widen(I::point(hi), 4).hi } else { hi };
    (I::new(lo, hi), c)
}

pub fn select(c: I, a: I, b: I) -> (I, u8) {
    if c.hi < 0.0 {
        (a, FIRST)
    } else if c.lo >= 0.0 {
        (b, SECOND)
    } else {
        (I::new(a.lo.min(b.lo), a.hi.max(b.hi)), BOTH)
    }
}

/// The partials are tight under rotations, the scalar `l` where min/max switch
/// branches (a rim between a face and a bore: the partials' hull has length
/// sqrt 2, the scalar 1). `lipschitz` takes the smaller.
#[derive(Clone, Copy, Debug)]
pub struct G {
    pub v: I,
    pub d: [I; 3],
    pub l: f64,
    /// For a sum of squares, sqrt of this bounds the gradient of sqrt(value) by
    /// Cauchy-Schwarz even where the value touches 0: exact distance fields' corners
    /// stay 1-Lipschitz.
    pub s2: Option<f64>,
    /// |sum u_i grad u_i| <= sigma_max |u|: exactly 1 for len2 and len3 of
    /// coordinates, rotated or not. Its diagonal bounds each partial alone.
    pub m: [[I; 3]; 3],
}

pub const NO_GRAM: [[I; 3]; 3] = [[I { lo: 0.0, hi: 0.0 }; 3]; 3];

/// For a positive semidefinite matrix: the smaller of Gershgorin and the trace.
fn gram_bound(m: &[[I; 3]; 3]) -> f64 {
    let gersh = (0..3).map(|i| sum_up((0..3).map(|j| if j == i { m[i][i].hi.max(0.0) } else { mag(m[i][j]) }))).fold(0.0, f64::max);
    let trace = sum_up((0..3).map(|i| m[i][i].hi.max(0.0)));
    gersh.min(trace)
}

#[inline]
pub fn mag(a: I) -> f64 {
    a.lo.abs().max(a.hi.abs())
}

#[inline]
pub fn hull(a: I, b: I) -> I {
    I::new(a.lo.min(b.lo), a.hi.max(b.hi))
}

#[inline]
/// Both hold the value, so they overlap; where they do not, a rule is broken and
/// which is unknown, so the hull.
pub fn meet(a: I, b: I) -> I {
    let r = I::new(a.lo.max(b.lo), a.hi.min(b.hi));
    if r.lo <= r.hi { r } else { hull(a, b) }
}

/// A derivative's range meets these bounds (eval::Slopes), and a tie's mean
/// da/2 + db/2 halved in floats below 2^-1021 rounds by up to half the least
/// subnormal: an end that is not 0 moves out by the least subnormal.
fn tie_slack(h: I) -> I {
    let tiny = f64::from_bits(1);
    I::new(if h.lo == 0.0 { 0.0 } else { h.lo - tiny }, if h.hi == 0.0 { 0.0 } else { h.hi + tiny })
}

impl G {
    /// No sum of squares: the two need not be one.
    pub fn hull(&self, o: &G) -> G {
        G { v: hull(self.v, o.v), d: std::array::from_fn(|k| hull(self.d[k], o.d[k])), l: self.l.max(o.l), s2: None, m: NO_GRAM }
    }

    /// -0 is not 0, a NaN only its own bits.
    pub fn same_bits(&self, o: &G) -> bool {
        let i = |a: I, b: I| a.lo.to_bits() == b.lo.to_bits() && a.hi.to_bits() == b.hi.to_bits();
        i(self.v, o.v)
            && (0..3).all(|k| i(self.d[k], o.d[k]) && (0..3).all(|j| i(self.m[k][j], o.m[k][j])))
            && self.l.to_bits() == o.l.to_bits()
            && self.s2.map(f64::to_bits) == o.s2.map(f64::to_bits)
    }

    #[inline]
    pub fn constant(v: f64) -> G {
        G::constant_range(I::point(v))
    }
    #[inline]
    pub fn constant_range(v: I) -> G {
        // A constant c >= 0 is a trivial sum of squares: adding it only lowers the slope
        // of its square root.
        G { v, d: [I::point(0.0); 3], l: 0.0, s2: (v.lo >= 0.0).then_some(0.0), m: NO_GRAM }
    }
    #[inline]
    pub fn coordinate(v: I, axis: usize) -> G {
        G { v, d: std::array::from_fn(|k| I::point(if k == axis { 1.0 } else { 0.0 })), l: 1.0, s2: None, m: NO_GRAM }
    }
    #[inline]
    pub fn unbounded(v: I) -> G {
        G { v, d: [I::ENTIRE; 3], l: f64::INFINITY, s2: None, m: NO_GRAM }
    }
    /// Along an axis none of `args` varies along, a function of them is constant:
    /// its partial is exactly 0 (atan2 across its cut, of operands fixed in z).
    fn entire_d(v: I, args: &[&G]) -> G {
        let flat = |k: usize| args.iter().all(|a| a.d[k].lo == 0.0 && a.d[k].hi == 0.0);
        G { d: std::array::from_fn(|k| if flat(k) { I::point(0.0) } else { I::ENTIRE }), ..G::unbounded(v) }
    }
}

pub fn g_un(op: UnOp, a: G) -> G {
    let v = un(op, a.v);
    let g = d_un(op, a.v, v, a.d).map_or_else(|| G::entire_d(v, &[&a]), |d| G { v, d, l: f64::INFINITY, s2: None, m: NO_GRAM });
    let la = lipschitz(&a);
    if op == UnOp::Sqrt
        && let Some(s2) = a.s2
    {
        // |grad sqrt| <= sqrt(sum of the squared bounds), and <= sqrt(the Gram matrix's
        // largest eigenvalue).
        let l = sqrt_up(s2.min(gram_bound(&a.m)));
        let direct = if a.v.lo > 0.0 { mul_up(div_up(0.5, a.v.lo.sqrt().next_down()), la) } else { f64::INFINITY };
        // |sum u_i du_i/dx_k| / |u| <= sqrt(sum (du_i/dx_k)^2), the Gram diagonal
        // (bounded even where the sum is 0).
        let d = std::array::from_fn(|k| {
            let r = sqrt_up(a.m[k][k].hi.max(0.0));
            let x = g.d[k];
            if s2 == 0.0 { I::point(0.0) } else { I::new(x.lo.max(-r), x.hi.min(r)) }
        });
        return G { v: g.v, d, l: l.min(direct), s2: None, m: NO_GRAM };
    }
    let fac = match op {
        UnOp::Neg | UnOp::Abs => 1.0,
        UnOp::Sqrt => {
            if a.v.lo > 0.0 {
                div_up(0.5, a.v.lo.sqrt().next_down())
            } else {
                f64::INFINITY
            }
        }
        UnOp::Square => 2.0 * mag(a.v),
        UnOp::Exp => mag(g.v),
        UnOp::Ln => {
            if a.v.lo > 0.0 {
                div_up(1.0, a.v.lo)
            } else {
                f64::INFINITY
            }
        }
        UnOp::Sin | UnOp::Cos => 1.0,
        UnOp::Rad => RAD.hi,
        UnOp::Deg => DEG.hi,
        UnOp::Tan => add_up(1.0, mul_up(mag(g.v), mag(g.v))),
        UnOp::Floor => {
            if a.v.lo.floor() == a.v.hi.floor() {
                0.0
            } else {
                f64::INFINITY
            }
        }
    };
    let l = if fac == 0.0 { 0.0 } else { mul_up(fac, la) };
    let s2 = (op == UnOp::Square).then(|| mul_up(la, la));
    let m = if op == UnOp::Square { sym(|i, j| if i == j { un(UnOp::Square, a.d[i]) } else { mul_o(a.d[i], a.d[j]) }) } else { NO_GRAM };
    G { v: g.v, d: g.d, l: if l.is_nan() { f64::INFINITY } else { l }, s2, m }
}

// The derivative rules, shared by gradient bounds and rates over the scope. None
// where unbounded (an infinite slope, or a jump): callers rely on None for
// continuity, as a mean value bound needs. Every step rounds outward.

pub fn d_un<const N: usize>(op: UnOp, a: I, v: I, da: [I; N]) -> Option<[I; N]> {
    let scale = |f: I| da.map(|x| mul_o(f, x));
    Some(match op {
        UnOp::Neg => da.map(|x| -x),
        // At 0 itself the derivative is 0 (the average of both sides).
        UnOp::Abs => {
            if a.lo > 0.0 {
                da
            } else if a.hi < 0.0 {
                da.map(|x| -x)
            } else if a.lo == 0.0 {
                da.map(|x| hull(x, I::point(0.0)))
            } else if a.hi == 0.0 {
                da.map(|x| hull(-x, I::point(0.0)))
            } else {
                da.map(|x| hull(x, -x))
            }
        }
        UnOp::Sqrt => {
            if a.lo <= 0.0 {
                return None;
            }
            scale(div_o(I::point(0.5), v))
        }
        UnOp::Square => scale(mul_o(I::point(2.0), a)),
        UnOp::Exp => scale(v),
        UnOp::Ln => {
            if a.lo <= 0.0 {
                return None;
            }
            scale(div_o(I::point(1.0), a))
        }
        UnOp::Sin => scale(un(UnOp::Cos, a)),
        UnOp::Cos => scale(-un(UnOp::Sin, a)),
        // Across a pole, 1 + tan^2 bounds the local slopes either side but cannot
        // justify a mean value or monotonicity proof.
        UnOp::Tan if !v.is_finite() => return None,
        UnOp::Tan => scale(add_o(I::point(1.0), un(UnOp::Square, v))),
        UnOp::Floor => {
            if a.lo.floor() == a.hi.floor() {
                [I::point(0.0); N]
            } else {
                return None;
            }
        }
        UnOp::Rad => scale(RAD),
        UnOp::Deg => scale(DEG),
    })
}

pub fn d_bin<const N: usize>(op: BinOp, a: I, b: I, v: I, choice: u8, da: [I; N], db: [I; N]) -> Option<[I; N]> {
    Some(match op {
        BinOp::Add => std::array::from_fn(|k| add_o(da[k], db[k])),
        BinOp::Sub => std::array::from_fn(|k| add_o(da[k], -db[k])),
        BinOp::Mul => std::array::from_fn(|k| add_o(mul_o(da[k], b), mul_o(a, db[k]))),
        BinOp::Div => {
            if b.contains_zero() {
                return None;
            }
            // As Graph::diff writes it, each float operation rounded outward. It loses that
            // b is one value in both terms; quotient_slope keeps it.
            let (fa, fb) = (div_o(I::point(1.0), b), div_o(div_o(a, b), b));
            std::array::from_fn(|k| {
                let r = add_o(mul_o(fa, da[k]), -mul_o(fb, db[k]));
                quotient_slope(da[k], mul_o(a, db[k]), fa).map_or(r, |q| meet(q, r))
            })
        }
        // min/max are continuous: an undecided choice has a derivative in the hull
        // (with room for the tie's mean, tie_slack).
        BinOp::Min | BinOp::Max => match choice {
            FIRST => da,
            SECOND => db,
            _ => std::array::from_fn(|k| tie_slack(hull(da[k], db[k]))),
        },
        BinOp::Atan2 => {
            if atan2_cut(a, b) {
                return None;
            }
            return d_atan2(a, b, da, db);
        }
        // w_a da + w_b db with weights in [0, 1]: where both sides are above 0, the
        // weights a / v and b / v; elsewhere either side's, as max.
        BinOp::Emax => match choice {
            FIRST => da,
            SECOND => db,
            _ if a.lo > 0.0 && b.lo > 0.0 && v.lo > 0.0 => {
                let unit = I::new(0.0, 1.0);
                let (wa, wb) = (meet(div_o(a, v), unit), meet(div_o(b, v), unit));
                std::array::from_fn(|k| add_o(mul_o(wa, da[k]), mul_o(wb, db[k])))
            }
            _ => {
                let w = I::new(0.0, 1.0);
                std::array::from_fn(|k| add_o(mul_o(w, da[k]), mul_o(w, db[k])))
            }
        },
        BinOp::Pow => {
            // Constant exponent: d a^n = n a^(n-1) da. Otherwise only for a > 0.
            if b.lo == b.hi && db.iter().all(|x| x.lo == 0.0 && x.hi == 0.0) {
                let n = b.lo;
                if a.lo <= 0.0 && n < 1.0 {
                    return None;
                }
                // n - 1 as a point where it is exact (two-sum error 0: whole exponents), else
                // rounded outward.
                let m = n - 1.0;
                let (bn, bm) = (m - n, m - (m - n));
                let m = if (n - bm) + (-1.0 - bn) == 0.0 { I::point(m) } else { sub_o(I::point(n), I::point(1.0)) };
                let (dv, _) = bin(BinOp::Pow, a, m);
                let f = mul_o(I::point(n), dv);
                da.map(|x| mul_o(f, x))
            } else if a.lo > 0.0 {
                let la = un(UnOp::Ln, a);
                std::array::from_fn(|k| mul_o(v, add_o(mul_o(db[k], la), mul_o(b, div_o(da[k], a)))))
            } else {
                return None;
            }
        }
    })
}

/// None where r2 = x^2 + y^2 may be 0.
pub fn d_atan2<const N: usize>(y: I, x: I, dy: [I; N], dx: [I; N]) -> Option<[I; N]> {
    let r2 = add_o(un(UnOp::Square, y), un(UnOp::Square, x));
    if r2.lo <= 0.0 {
        return None;
    }
    let (fy, fx) = (div_o(x, r2), div_o(-y, r2));
    Some(std::array::from_fn(|k| add_o(mul_o(fy, dy[k]), mul_o(fx, dx[k]))))
}

/// The range of d s - c s^2 (the quotient rule in s = 1 / b, c = a db, b one
/// value in both terms), rounded outward. For fixed s it is affine in (d, c), so
/// its extremes are at the four corners; at each, a quadratic in s with extremes
/// at the ends of `s` or at d^2 / (4 c) where d - 2 c s = 0.
fn quotient_slope(d: I, c: I, s: I) -> Option<I> {
    if !(d.is_finite() && c.is_finite() && s.is_finite()) {
        return None;
    }
    let p = I::point;
    let mut v = Vec::with_capacity(12);
    for d in [d.lo, d.hi] {
        for c in [c.lo, c.hi] {
            // Written so a part overflows only where the value does.
            let cs = |s: f64| mul_o(p(c), p(s));
            v.extend([s.lo, s.hi].map(|s| mul_o(p(s), add_o(p(d), -cs(s)))));
            if c != 0.0 {
                let slope = |s: f64| add_o(p(d), -mul_o(p(2.0), cs(s)));
                let (g0, g1) = (slope(s.lo), slope(s.hi));
                if !(g0.lo > 0.0 && g1.lo > 0.0 || g0.hi < 0.0 && g1.hi < 0.0) {
                    v.push(mul_o(div_o(p(d), mul_o(p(4.0), p(c))), p(d)));
                }
            }
        }
    }
    // An overflow's inf - inf is ENTIRE (I::new): no bound.
    v.into_iter().reduce(hull)
}

pub fn d_select<const N: usize>(choice: u8, same: bool, da: [I; N], db: [I; N]) -> Option<[I; N]> {
    match choice {
        FIRST => Some(da),
        SECOND => Some(db),
        _ if same => Some(da),
        _ => None,
    }
}

/// The highest derivative can jump across cell faces. Where the box may reach a
/// grid end the slope along it is 0, so 0 joins its bounds (else slopes along two
/// axes can cancel where one is really 0).
pub fn d_grid<const N: usize>(g: &crate::grid::GridData, m: u8, c: [I; 3], dc: [[I; N]; 3]) -> [I; N] {
    let slope: [I; 3] = std::array::from_fn(|a| {
        if let Some(m) = g.derivative(m, a) {
            let s = g.component_bound(c, m);
            if g.may_clamp(c[a], a) { hull(s, I::point(0.0)) } else { s }
        } else if g.crosses_face(c[a], a) {
            I::ENTIRE
        } else {
            I::point(0.0)
        }
    });
    std::array::from_fn(|k| (0..3).fold(I::point(0.0), |acc, a| add_o(acc, mul_o(slope[a], dc[a][k]))))
}

pub fn g_bin(op: BinOp, a: G, b: G) -> G {
    let (v, choice) = bin(op, a.v, b.v);
    let g = d_bin(op, a.v, b.v, v, choice, a.d, b.d).map_or_else(|| G::entire_d(v, &[&a, &b]), |d| G { v, d, l: f64::INFINITY, s2: None, m: NO_GRAM });
    let (la, lb) = (lipschitz(&a), lipschitz(&b));
    let d = g.d;
    let cross = || add_up(mul_up(mag(b.v), la), mul_up(mag(a.v), lb));
    let l = match op {
        BinOp::Add | BinOp::Sub => add_up(la, lb),
        BinOp::Mul => cross(),
        BinOp::Div => {
            let bmin = if b.v.lo > 0.0 {
                b.v.lo
            } else if b.v.hi < 0.0 {
                -b.v.hi
            } else {
                0.0
            };
            if bmin > 0.0 { div_up(cross(), (bmin * bmin).next_down().max(0.0)) } else { f64::INFINITY }
        }
        // The point of the scalar: a switch between branches is no steeper than the
        // steeper branch.
        BinOp::Min | BinOp::Max => match choice {
            FIRST => la,
            SECOND => lb,
            _ => la.max(lb),
        },
        BinOp::Atan2 => {
            let r2 = (un(UnOp::Square, a.v).lo + un(UnOp::Square, b.v).lo).next_down();
            if r2 > 0.0 && !atan2_cut(a.v, b.v) { div_up(cross(), r2) } else { f64::INFINITY }
        }
        BinOp::Pow => norm(d.map(mag)),
        // Where both are positive, |w_a grad a + w_b grad b| over unit weights: the Gram
        // matrix's largest eigenvalue (Gershgorin), or Cauchy-Schwarz.
        BinOp::Emax => match choice {
            FIRST => la,
            SECOND => lb,
            _ if a.v.hi <= 0.0 || b.v.hi <= 0.0 => la.max(lb),
            _ => {
                let (gaa, gbb, gab) = (dot_o(&a.d, &a.d).hi.min(mul_up(la, la)), dot_o(&b.d, &b.d).hi.min(mul_up(lb, lb)), mag(dot_o(&a.d, &b.d)));
                let round = sqrt_up(add_up(gaa.max(gbb), gab)).min(sqrt_up(add_up(mul_up(la, la), mul_up(lb, lb))));
                la.max(lb).max(round)
            }
        },
    };
    let s2 = if op == BinOp::Add { a.s2.zip(b.s2).map(|(p, q)| add_up(p, q)) } else { None };
    let m = if s2.is_some() { sym(|i, j| add_o(a.m[i][j], b.m[i][j])) } else { NO_GRAM };
    G { v: g.v, d, l: if l.is_nan() { f64::INFINITY } else { l }, s2, m }
}

pub fn g_grid(g: &crate::grid::GridData, m: u8, c: [G; 3]) -> G {
    let b = [c[0].v, c[1].v, c[2].v];
    let v = g.component_bound(b, m);
    let d = d_grid(g, m, b, [c[0].d, c[1].d, c[2].d]);
    let l = norm(d.map(mag));
    G { v, d, l: if l.is_nan() { f64::INFINITY } else { l }, s2: None, m: NO_GRAM }
}

/// On the negative x axis itself it is +pi, the upper side's.
fn atan2_cut(y: I, x: I) -> bool {
    y.lo < 0.0 && y.hi >= 0.0 && x.lo < 0.0
}

pub fn g_select(c: G, a: G, b: G, same: bool) -> G {
    let (v, choice) = select(c.v, a.v, b.v);
    match choice {
        FIRST => G { v, ..a },
        SECOND => G { v, ..b },
        // Equal bounds do not mean equal values: min and max of the same arguments have
        // the same bounds.
        _ if same => G { v, ..a },
        // A condition with partials exactly 0 takes one branch over the whole box, for
        // each moment and value: either's slope.
        _ if c.d.iter().all(|d| d.lo == 0.0 && d.hi == 0.0) => G { v, ..a.hull(&b) },
        _ => G::entire_d(v, &[&c, &a, &b]),
    }
}

/// The value is 0; `l` bounds the largest singular value of the Jacobian: the
/// smaller of Frobenius and sqrt(gram_bound) (1 for any rigid motion).
pub fn g_frame(c: [G; 3]) -> G {
    let frobenius = norm(std::array::from_fn(|k| lipschitz(&c[k])));
    let jjt = sym(|i, j| dot_o(&c[i].d, &c[j].d));
    let l = frobenius.min(sqrt_up(gram_bound(&jjt)));
    G { v: I::point(0.0), d: [I::point(0.0); 3], l: if l.is_nan() { f64::INFINITY } else { l }, s2: None, m: NO_GRAM }
}

/// A k that is not positive promises nothing.
pub fn g_lipschitz(a: G, k: G, frame: G) -> G {
    let promised = if k.v.lo > 0.0 { mul_up(k.v.hi, frame.l) } else { f64::INFINITY };
    G { l: lipschitz(&a).min(if promised.is_nan() { f64::INFINITY } else { promised }), ..a }
}

// Upper bounds of nonnegative quantities, rounded up at every step: the next
// float up is at least the exact result, so a positive product never rounds to
// 0, which a relative margin x (1 + e) cannot repair. 0 times inf stays NaN.

#[inline]
pub fn mul_up(a: f64, b: f64) -> f64 {
    if a == 0.0 || b == 0.0 { a * b } else { (a * b).next_up() }
}

/// b >= 0, itself rounded down.
fn div_up(a: f64, b: f64) -> f64 {
    if a == 0.0 { 0.0 } else { (a / b).next_up() }
}

#[inline]
pub fn add_up(a: f64, b: f64) -> f64 {
    if a == 0.0 || b == 0.0 { a + b } else { (a + b).next_up() }
}

pub fn sum_up(v: impl Iterator<Item = f64>) -> f64 {
    v.fold(0.0, add_up)
}

#[inline]
pub fn sqrt_up(a: f64) -> f64 {
    if a == 0.0 { 0.0 } else { a.sqrt().next_up() }
}

/// A float s with s |v| <= 1, proven: a field along that direction stays at most
/// 1-Lipschitz in real numbers, where a nearest quotient or norm can leave it an
/// ulp over. Exactly 1 / |v| where that is a float.
pub fn inv_norm_down(v: &[f64]) -> f64 {
    let nz: Vec<f64> = v.iter().map(|x| x.abs()).filter(|&x| x != 0.0).collect();
    let l = match nz.as_slice() {
        [] => return f64::INFINITY,
        [one] => *one,
        _ => {
            let m = nz.iter().fold(0.0f64, |a, &x| a.max(x));
            mul_up(
                m,
                sqrt_up(sum_up(nz.iter().map(|&x| {
                    // x / m rounded up: its square at least the exact one.
                    let q = if x == m { 1.0 } else { (x / m).next_up() };
                    mul_up(q, q)
                }))),
            )
        }
    };
    let s = 1.0 / l;
    // s l - 1, exactly rounded: above 0 only where s l > 1.
    if s.mul_add(l, -1.0) > 0.0 { s.next_down() } else { s }
}

#[inline]
pub fn add_o(a: I, b: I) -> I {
    if b == I::point(0.0) {
        return a;
    }
    if a == I::point(0.0) {
        return b;
    }
    let ((lo, el), (hi, eh)) = (sum_err(a.lo, b.lo), sum_err(a.hi, b.hi));
    I::new(down(lo, el), up(hi, eh))
}
#[inline]
pub fn sub_o(a: I, b: I) -> I {
    add_o(a, -b)
}
#[inline]
pub fn mul_o(a: I, b: I) -> I {
    mul(a, b)
}
#[inline]
pub fn div_o(a: I, b: I) -> I {
    div(a, b)
}
fn dot_o(x: &[I; 3], y: &[I; 3]) -> I {
    (0..3).fold(I::point(0.0), |acc, k| add_o(acc, mul_o(x[k], y[k])))
}

/// Their dot product is below the product of their least lengths throughout.
/// False where either box holds 0.
pub fn apart(x: &[I; 3], y: &[I; 3]) -> bool {
    // Each box scaled by a power of 2 (exact) to its largest bound near 1:
    // directions kept, products neither underflow nor overflow.
    let scaled = |v: &[I; 3]| -> [I; 3] {
        let m = v.iter().map(|&i| mag(i)).fold(0.0, f64::max);
        if !(m > 0.0 && m.is_finite()) {
            return *v;
        }
        // In two steps: 2^e itself may not be a float (e up to 1074).
        let e = -m.log2().round() as i32;
        let (a, b) = (2f64.powi(e / 2), 2f64.powi(e - e / 2));
        v.map(|i| I::new(i.lo * a * b, i.hi * a * b))
    };
    let (x, y) = (&scaled(x), &scaled(y));
    let least = |v: &[I; 3]| {
        v.iter()
            .map(|i| {
                if i.lo > 0.0 {
                    i.lo
                } else if i.hi < 0.0 {
                    -i.hi
                } else {
                    0.0
                }
            })
            .map(|m| m * m)
            .sum::<f64>()
    };
    let (lx, ly, d) = (least(x), least(y), dot_o(x, y).hi);
    lx > 0.0 && ly > 0.0 && (d < 0.0 || d * d < lx * ly * (1.0 - 1e-12))
}

fn sym(f: impl Fn(usize, usize) -> I) -> [[I; 3]; 3] {
    let (a, b, c) = (f(0, 1), f(0, 2), f(1, 2));
    [[f(0, 0), a, b], [a, f(1, 1), c], [b, c, f(2, 2)]]
}

pub fn lipschitz(g: &G) -> f64 {
    norm(g.d.map(mag)).min(g.l)
}

/// Scaled by the largest term so squares neither underflow nor overflow; the
/// scaled sum is at least 1, so 8 ulps cover its relative errors (three terms
/// only); the final rescale rounds up.
pub fn norm(v: [f64; 3]) -> f64 {
    let m = v.iter().fold(0.0f64, |a, x| a.max(x.abs()));
    if m == 0.0 || !m.is_finite() {
        return m;
    }
    mul_up(m, v.iter().map(|x| (x / m).powi(2)).sum::<f64>().sqrt() * (1.0 + 8.0 * f64::EPSILON))
}

#[cfg(test)]
mod tests {
    #[test]
    fn interval_products_enclose_every_corner_in_all_sign_combinations() {
        let ends = [-f64::INFINITY, -4.0, -0.1, 0.0, 0.1, 4.0, f64::INFINITY];
        let intervals = ends.iter().enumerate().flat_map(|(i, &lo)| ends[i..].iter().map(move |&hi| I::new(lo, hi))).collect::<Vec<_>>();
        for &a in &intervals {
            for &b in &intervals {
                let product = mul(a, b);
                for x in [a.lo, a.hi] {
                    for y in [b.lo, b.hi] {
                        let (p, e) = prod_err(x, y);
                        assert!(product.lo <= down(p, e) && product.hi >= up(p, e), "{a:?} * {b:?} at ({x},{y})");
                    }
                }
            }
        }
    }

    #[test]
    fn inv_norm_down_is_at_most_the_reciprocal_length() {
        for (x, y) in (1..60u64).flat_map(|x| (0..60u64).map(move |y| (x, y))) {
            let s = inv_norm_down(&[x as f64, y as f64]);
            let (m, e) = {
                let b = s.to_bits();
                ((b & ((1 << 52) - 1)) | (1 << 52), ((b >> 52) & 0x7ff) as i32 - 1075)
            };
            let n = (x * x + y * y) as u128;
            assert!((m as u128) * (m as u128) * n <= 1u128 << (-2 * e), "({x}, {y}): {s}");
        }
        assert_eq!(inv_norm_down(&[0.0, 4.0]), 0.25);
        assert_eq!(inv_norm_down(&[0.0, 0.0]), f64::INFINITY);
    }

    use super::*;

    #[test]
    fn pi_constants_lie_below_pi() {
        // sin(PI) > 0 says PI < pi (by 1.2e-16, far beyond sin's error there), and
        // FRAC_PI_2 is PI halved, exactly.
        assert!(PI.sin() > 0.0 && FRAC_PI_2 * 2.0 == PI);
    }

    #[test]
    fn upward_helpers_bound_subnormal_results() {
        let u = f64::from_bits(1);
        assert!(mul_up(u, 0.5) >= u, "u/2 rounds to 0");
        assert!(mul_up(1e-200, 1e-130) > 0.0, "1e-330 underflows");
        assert!(mul_up(3.0 * u, 0.5) >= 2.0 * u, "1.5 u rounds to 2 u (even), the next up 3 u");
        assert!(mul_up(u, 1.25) >= 2.0 * u && mul_up(0.0, 1.0) == 0.0);
        assert!(add_up(0.1, 0.2) > 0.1 + 0.2);
        // norm [u, u, 0] = sqrt(2) u: the next float up from u is 2 u.
        assert!(norm([u, u, 0.0]) >= 2.0 * u);
        assert!(norm([3.0 * u, 4.0 * u, 0.0]) >= 5.0 * u);
        assert!(norm([1e-200, 1e-200, 1e-200]) >= 1e-200 * 3f64.sqrt());
        assert_eq!((mul_up(0.0, 5.0), add_up(0.0, 0.0), sum_up([0.0; 3].into_iter()), norm([0.0; 3])), (0.0, 0.0, 0.0, 0.0));
        assert!(mul_up(0.0, f64::INFINITY).is_nan());
    }

    #[test]
    fn product_partials_survive_cancellation() {
        // (ab)' = (1 + e)(1 - e) - 1 = -e^2, which a sum of nearest products cancels to 0.
        let e = 2f64.powi(-27);
        let z = I::point(0.0);
        let a = G { d: [I::point(1.0 + e), z, z], ..G::unbounded(I::point(-1.0)) };
        let b = G { d: [I::point(1.0), z, z], ..G::unbounded(I::point(1.0 - e)) };
        let r = g_bin(BinOp::Mul, a, b);
        let exact = -2f64.powi(-54);
        assert!(r.d[0].contains(exact), "{r:?}");
        assert!(lipschitz(&r) >= exact.abs(), "{r:?}");
        // b = 2^600: b^2 overflows, the partial is 2^-600.
        let a = G::coordinate(I::point(0.0), 0);
        let b = G::constant(2f64.powi(600));
        let r = g_bin(BinOp::Div, a, b);
        assert!(r.d[0].contains(2f64.powi(-600)), "{r:?}");
    }

    fn frexp(x: f64) -> (f64, i32) {
        if x == 0.0 {
            return (0.0, 0);
        }
        let (x, k) = if x.abs() < f64::MIN_POSITIVE { (x * 2f64.powi(64), -64) } else { (x, 0) };
        let bits = x.to_bits();
        (f64::from_bits(bits & !(0x7ff << 52) | 1022 << 52), ((bits >> 52) & 0x7ff) as i32 - 1022 + k)
    }

    /// p and q scaled to [0.5, 1) first, so the fma error of their product cannot
    /// underflow, and the product cannot overflow or underflow.
    fn cmp_product(p: f64, q: f64, n: f64) -> std::cmp::Ordering {
        use std::cmp::Ordering::*;
        let ((mp, ep), (mq, eq), (mn, en)) = (frexp(p), frexp(q), frexp(n));
        let m = mp * mq;
        if m == 0.0 || n == 0.0 {
            return m.partial_cmp(&0.0).unwrap().then(0.0f64.partial_cmp(&n).unwrap());
        }
        if (m < 0.0) != (n < 0.0) {
            return m.partial_cmp(&0.0).unwrap();
        }
        // |m| in (0.25, 1), |mn| in [0.5, 1): a gap of more than 2 in the exponents
        // decides.
        let (e, k, s) = (mp.mul_add(mq, -m), ep + eq - en, if m < 0.0 { Less } else { Greater });
        if k.abs() > 2 {
            return if k > 0 { s } else { s.reverse() };
        }
        // The error is under half an ulp of m, so m against the float t decides unless
        // they are equal.
        let t = mn * 2f64.powi(-k);
        m.partial_cmp(&t).unwrap().then(e.partial_cmp(&0.0).unwrap())
    }

    fn holds_product(x: f64, y: f64, p: f64, q: f64) -> bool {
        use std::cmp::Ordering::*;
        (x == f64::NEG_INFINITY || cmp_product(p, q, x) != Less) && (y == f64::INFINITY || cmp_product(p, q, y) != Greater)
    }

    #[test]
    fn products_compare_exactly_at_any_scale() {
        use std::cmp::Ordering::*;
        assert_eq!(cmp_product(2f64.powi(-300), 2f64.powi(-900), 0.0), Greater);
        assert!(!holds_product(0.0, 0.0, 2f64.powi(-300), 2f64.powi(-900)));
        assert_eq!(cmp_product(2f64.powi(600), 2f64.powi(600), f64::MAX), Greater);
        assert_eq!(cmp_product(3.0 * 2f64.powi(-600), 2f64.powi(-474), 3.0 * 2f64.powi(-1074)), Equal);
        // (1 + 2^-52)^2 = 1 + 2^-51 + 2^-104 rounds to 1 + 2^-51, below it.
        let a = 1.0 + f64::EPSILON;
        assert_eq!(cmp_product(a, a, a * a), Greater);
        assert_eq!(cmp_product(-a, a, -(a * a)), Less);
        assert_eq!(cmp_product(-2.0, 3.0, -6.0), Equal);
        assert_eq!(cmp_product(0.0, 3.0, -1.0), Greater);
    }

    #[test]
    fn quotient_slopes_hold_the_partial() {
        // Integers scaled by powers of two, so at points inside n = da b - a db and
        // d = b^2 are exact floats: the partial n / d lies in the rule's bound, checked
        // exactly at any scale (cmp_product).
        let seed = std::cell::Cell::new(0x9e3779b97f4a7c15u64);
        let next = || {
            seed.set(seed.get().wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407));
            seed.get() >> 11
        };
        let (mut tighter, cases) = (0, 20000);
        for _ in 0..cases {
            let int = |m: u64| (next() % (2 * m + 1)) as f64 - m as f64;
            let range = |m: u64| {
                let (x, y) = (int(m), int(m));
                (x.min(y), x.max(y))
            };
            let m = if next() % 3 == 0 { 3 } else { 1 << 20 };
            let (a, da, db) = (range(m), range(m), range(m));
            let (x, y) = (int(m).abs() + 1.0, int(m).abs() + 1.0);
            let b = if next() % 2 == 0 { (x.min(y), x.max(y)) } else { (-x.max(y), -x.min(y)) };
            let k = || (next() % 601) as i32 - 300;
            let (ka, kb, kdb) = (k(), k(), k());
            let kda = ka + kdb - kb;
            let sc = |v: f64, k: i32| v * 2f64.powi(k);
            let iv = |(lo, hi): (f64, f64), k| I::new(sc(lo, k), sc(hi, k));
            let (ai, bi, dai, dbi) = (iv(a, ka), iv(b, kb), iv(da, kda), iv(db, kdb));
            let r = d_bin(BinOp::Div, ai, bi, I::ENTIRE, BOTH, [dai], [dbi]).unwrap()[0];
            let q = quotient_slope(dai, mul_o(ai, dbi), div_o(I::point(1.0), bi)).unwrap_or(I::ENTIRE);
            let q0 = quotient_slope(dai, I::point(0.0), div_o(I::point(1.0), bi)).unwrap_or(I::ENTIRE);
            for _ in 0..8 {
                let pick = |(lo, hi): (f64, f64)| lo + (next() % ((hi - lo) as u64 + 1)) as f64;
                let (x, y, dx, dy) = (pick(a), pick(b), pick(da), pick(db));
                let (n, d) = (sc(dx * y - x * dy, ka + kdb), sc(y * y, 2 * kb));
                for r in [r, q] {
                    let lo = r.lo == f64::NEG_INFINITY || cmp_product(r.lo, d, n) != std::cmp::Ordering::Greater;
                    let hi = r.hi == f64::INFINITY || cmp_product(r.hi, d, n) != std::cmp::Ordering::Less;
                    assert!(lo && hi, "a {ai:?} b {bi:?} da {dai:?} db {dbi:?}: {r:?} misses {n} / {d}");
                }
            }
            let r0 = d_bin(BinOp::Div, ai, bi, I::ENTIRE, BOTH, [dai], [I::point(0.0)]).unwrap()[0];
            for (y, dx) in [(b.0, da.0), (b.1, da.1), (b.0, da.1)] {
                let (f, dx) = (1.0 / sc(y, kb), sc(dx, kda));
                for r0 in [r0, q0] {
                    assert!(holds_product(r0.lo, r0.hi, f, dx) && r0.lo <= f * dx && f * dx <= r0.hi, "{r0:?} misses {f} {dx}");
                }
            }
            let formula = add_o(mul_o(div_o(I::point(1.0), bi), dai), -mul_o(div_o(div_o(ai, bi), bi), dbi));
            let old = div_o(add_o(mul_o(dai, bi), -mul_o(ai, dbi)), mul_o(bi, bi));
            for o in [formula, old] {
                let slack = 1e-12 * o.lo.abs().max(o.hi.abs());
                assert!(r.lo >= o.lo - slack && r.hi <= o.hi + slack, "a {ai:?} b {bi:?} da {dai:?} db {dbi:?}: {r:?} looser than {o:?}");
            }
            if r.hi - r.lo < 0.9 * (formula.hi - formula.lo).min(old.hi - old.lo) {
                tighter += 1;
            }
        }
        assert!(tighter > cases / 10, "{tighter} of {cases} tighter by 10%");
        // Over the box, da / b - a db / b^2 spans exactly [-1, 1/4].
        let (ab, one) = (I::new(1.0, 2.0), [I::point(1.0)]);
        let r = d_bin(BinOp::Div, ab, ab, I::ENTIRE, BOTH, one, one).unwrap()[0];
        assert!(r.lo <= -1.0 && r.lo > -1.0 - 1e-12 && r.hi >= 0.25 && r.hi < 0.25 + 1e-12, "{r:?}");
        // At b = 3, da = 3, (1 / b) da with 1 / b a float is 1 - 2^-54, below the real 1.
        let r = d_bin(BinOp::Div, I::new(0.0, 1.0), I::point(3.0), I::ENTIRE, BOTH, [I::point(3.0)], [I::point(0.0)]).unwrap()[0];
        assert!(holds_product(r.lo, r.hi, 1.0 / 3.0, 3.0) && r.hi >= 1.0 && r.hi - r.lo < 1e-15, "{r:?}");
    }

    #[test]
    fn division_handles_subnormal_denominators() {
        let u = f64::from_bits(1);
        for a in [u, -u] {
            let r = bin(BinOp::Div, I::point(a), I::point(u)).0;
            assert!(r.contains(if a > 0.0 { 1.0 } else { -1.0 }), "{r:?}");
            let r = bin(BinOp::Div, I::point(1.0), I::point(a)).0;
            assert!(r.lo <= 1.0 / a && 1.0 / a <= r.hi, "{r:?}");
        }
        let r = d_un(UnOp::Ln, I::point(u), un(UnOp::Ln, I::point(u)), [I::point(u)]).unwrap();
        assert!(r[0].contains(1.0), "{r:?}");
        assert!(bin(BinOp::Div, I::point(1.0), I::point(0.0)).0.contains(0.0));
        for b in [I::new(0.0, u), I::new(-u, 0.0), I::new(-u, u)] {
            assert_eq!(bin(BinOp::Div, I::point(1.0), b).0, I::ENTIRE);
        }
        assert!(bin(BinOp::Div, I::point(u), I::point(2.0)).0.hi >= u);
        let r = bin(BinOp::Div, I::new(1.0, f64::INFINITY), I::new(1.0, f64::INFINITY)).0;
        assert!(r.lo <= 0.0 && r.hi == f64::INFINITY && r.lo > -1e-300, "{r:?}");
        let r = bin(BinOp::Div, I::new(-3.0, 2.0), I::new(-4.0, -0.5)).0;
        assert!(r.lo <= -4.0 && r.lo > -4.0001 && r.hi >= 6.0 && r.hi < 6.0001, "{r:?}");
    }

    #[test]
    fn power_slopes_round_the_exponent_outward() {
        // n - 1 rounds to -1, and a^(n - 1) at a = 2^500 is 2^-500 (1 + 1.9e-14), 87
        // ulps above a^-1.
        let n = 2f64.powi(-54);
        let a = I::point(2f64.powi(500));
        let v = bin(BinOp::Pow, a, I::point(n)).0;
        let r = d_bin(BinOp::Pow, a, I::point(n), v, BOTH, [I::point(1.0)], [I::point(0.0)]).unwrap();
        assert!(r[0].hi >= 2f64.powi(-554) * (1.0 + 1.9e-14), "{r:?}");
        let r = d_bin(BinOp::Pow, I::new(-2.0, 1.0), I::point(3.0), I::new(-8.0, 1.0), BOTH, [I::point(1.0)], [I::point(0.0)]).unwrap();
        assert!(r[0].lo > -1e-12 && r[0].hi < 12.0 + 1e-12, "{r:?}");
    }

    #[test]
    fn integer_powers_round_outward_for_any_exponent() {
        // Repeated squaring to nearest is off by 31 ulps at n = 64 and 731 at n = 1000
        // (exact values from rational arithmetic: between the two doubles given).
        for (x, n, lo, hi) in [
            (1.0020677346905054, 64.0, 1.1413347280818533, 1.1413347280818535),
            (1.0036629244665904, 100.0, 1.4414120588965522, 1.4414120588965524),
            (1.000654916230334, 1000.0, 1.9245686530402346, 1.9245686530402348),
        ] {
            let r = bin(BinOp::Pow, I::point(x), I::point(n)).0;
            assert!(r.lo <= lo && hi <= r.hi && r.hi - r.lo < 1e-12, "{x}^{n}: {r:?}");
            let r = bin(BinOp::Pow, I::point(-x), I::point(n + 1.0)).0;
            assert!(r.lo <= -x * hi && -x * lo <= r.hi && r.hi < 0.0, "{r:?}");
            let r = bin(BinOp::Pow, I::point(x), I::point(-n)).0;
            assert!(r.lo <= 1.0 / hi && 1.0 / lo <= r.hi && r.lo > 0.0, "{r:?}");
        }
        assert_eq!(bin(BinOp::Pow, I::new(-3.0, 2.0), I::point(2.0)).0, I::new(0.0, 9.0));
        assert_eq!(bin(BinOp::Pow, I::new(-3.0, 2.0), I::point(3.0)).0, I::new(-27.0, 8.0));
        assert_eq!(bin(BinOp::Pow, I::point(0.0), I::point(-2.0)).0, I::point(f64::INFINITY));
    }

    #[test]
    fn tangent_poles_are_found_through_rounding() {
        // Adjacent doubles around the poles 22.5 pi and 332.5 pi (100 digits of pi): the
        // rounded pole FRAC_PI_2 + k PI falls outside them.
        for (a, b) in [(70.68583470577035, 70.68583470577036), (1044.5795573186062, 1044.5795573186065)] {
            assert_eq!(b, f64::next_up(a));
            assert_eq!(un(UnOp::Tan, I::new(a, b)), I::ENTIRE, "{a} {b}");
        }
        for p in [FRAC_PI_2, 1000.0 * PI + FRAC_PI_2, -FRAC_PI_2] {
            for (a, b) in [(p, p.next_up()), (p.next_down(), p), (p.next_down().next_down(), p.next_up().next_up())] {
                let t = un(UnOp::Tan, I::new(a, b));
                assert_eq!(t, I::ENTIRE, "{a} {b}");
                assert!(d_un(UnOp::Tan, I::new(a, b), t, [I::point(1.0)]).is_none());
            }
        }
        let r = un(UnOp::Tan, I::new(-1.0, 1.0));
        assert!(r.lo < -1.557 && r.hi > 1.557 && r.hi < 1.5575, "{r:?}");
    }

    #[test]
    fn grid_slopes_vanish_where_coordinates_clamp() {
        // value(i, j, k) = i + j at x = p - 1, y = 0.5 - p: x clamps to 0, so the value
        // is 0.5 - p, slope -1.
        let values = (0..8).map(|n| ((n & 1) + (n >> 1 & 1)) as f32).collect();
        let g = crate::grid::GridData::new([0.0; 3], 1.0, [2, 2, 2], values);
        let (z, one) = (I::point(0.0), I::point(1.0));
        let cx = G { v: I::new(-1.1, -0.9), d: [one, z, z], l: 1.0, s2: None, m: NO_GRAM };
        let cy = G { v: I::new(0.4, 0.6), d: [I::point(-1.0), z, z], l: 1.0, s2: None, m: NO_GRAM };
        let r = g_grid(&g, 0, [cx, cy, G::constant(0.5)]);
        assert!(r.v.contains(0.5), "{r:?}");
        assert!(r.d[0].contains(-1.0), "{r:?}");
        assert!(lipschitz(&r) >= 1.0, "{r:?}");
    }

    #[test]
    fn exact_point_results_stay_points() {
        let c = (30f64).to_radians().cos();
        assert_eq!(bin(BinOp::Mul, I::point(c), I::point(1.0)).0, I::point(c));
        assert_eq!(bin(BinOp::Mul, I::point(-1.0), I::new(c, 2.0)).0, I::new(-2.0, -c));
        assert_eq!(bin(BinOp::Sub, I::point(0.0), I::point(c)).0, I::point(-c));
        // The real sum of the floats 0.1 and 0.2, 0.30000000000000001665..., lies
        // strictly between 0.3 and 0.30000000000000004: a bound must hold both.
        let r = bin(BinOp::Add, I::point(0.1), I::point(0.2)).0;
        assert!(r.lo <= 0.3 && 0.1 + 0.2 <= r.hi, "{r:?}");
        let r = bin(BinOp::Mul, I::point(0.1), I::point(3.0)).0;
        assert!(r.lo < r.hi, "{r:?}");
        let u = f64::from_bits(1);
        for (x, y) in [(u, 0.5), (3.0 * u, 0.5), (1e-200, 1e-150), (1e-160, 1e-160)] {
            let r = bin(BinOp::Mul, I::point(x), I::point(y)).0;
            assert!(r.lo < x * y && x * y < r.hi, "{x:e} {y:e}: {r:?}");
        }
        let comb = |x: f64, y: f64| add_o(mul_o(I::point(0.5), I::point(x)), mul_o(I::point(0.5), I::point(y)));
        assert_eq!(comb(c, -c), I::point(0.0));
        assert!(comb(0.1, 0.2).lo < comb(0.1, 0.2).hi);
        assert!(comb(u, 0.0).lo < comb(u, 0.0).hi);
        // 3.175 - 3.175 is 0, not a range around it, so a ray along a face is not inside
        // it by rounding.
        assert_eq!(bin(BinOp::Sub, I::point(3.175), I::point(3.175)).0, I::point(0.0));
        assert_eq!(bin(BinOp::Div, I::point(1.0), I::point(4.0)).0, I::point(0.25));
        assert_eq!(un(UnOp::Sqrt, I::point(2.25)), I::point(1.5));
        assert_eq!(un(UnOp::Square, I::point(-1.5)), I::point(2.25));
        assert_eq!(bin(BinOp::Emax, I::point(-1.0), I::point(0.0)).0, I::point(0.0));
        let third = bin(BinOp::Div, I::point(1.0), I::point(3.0)).0;
        assert!(third.lo < 1.0 / 3.0 || third.hi > 1.0 / 3.0);
        assert!(third.hi == third.lo.next_up(), "{third:?}");
        let r = un(UnOp::Sqrt, I::point(2.0));
        assert!(r.lo * r.lo < 2.0 && r.hi * r.hi > 2.0 && r.hi == r.lo.next_up(), "{r:?}");
        let (m, _) = bin(BinOp::Min, I::point(1.5), I::point(2.5));
        assert_eq!((m.lo, m.hi), (1.5, 1.5));
        let s = un(UnOp::Sin, I::point(1.0));
        assert!(s.lo < 1f64.sin() && 1f64.sin() < s.hi && s.hi - s.lo < 1e-14);
        let at = |op, x| un(op, I::point(x));
        let exact = [at(UnOp::Sin, 0.0), at(UnOp::Tan, -0.0), atan(I::point(0.0)), at(UnOp::Cos, 0.0), at(UnOp::Exp, 0.0), at(UnOp::Ln, 1.0)];
        assert_eq!(exact.map(|i| (i.lo, i.hi)), [(0.0, 0.0), (0.0, 0.0), (0.0, 0.0), (1.0, 1.0), (1.0, 1.0), (0.0, 0.0)]);
    }
}
