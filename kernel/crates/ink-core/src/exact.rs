//! A value claim reads the exact fraction, so a comparison within rounding of
//! its limit is not decided by the float.

use crate::interval::I;

/// n / d, d > 0, in lowest terms.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Ratio {
    pub n: i128,
    pub d: i128,
}

pub(crate) fn gcd(mut a: u128, mut b: u128) -> u128 {
    while b != 0 {
        (a, b) = (b, a % b);
    }
    a
}

impl Ratio {
    pub fn new(n: i128, d: i128) -> Option<Ratio> {
        if d == 0 {
            return None;
        }
        let g = gcd(n.unsigned_abs(), d.unsigned_abs());
        // A gcd of 2^127 requires d = i128::MIN and n = 0 or i128::MIN.
        let Ok(g) = i128::try_from(g) else {
            return Some(Ratio { n: i128::from(n != 0), d: 1 });
        };
        let (n, d) = (n.checked_div(g)?, d.checked_div(g)?);
        Some(if d < 0 { Ratio { n: n.checked_neg()?, d: d.checked_neg()? } } else { Ratio { n, d } })
    }

    pub fn of_decimal(s: &str) -> Option<Ratio> {
        let (m, e) = match s.find(['e', 'E']) {
            Some(i) => (&s[..i], s[i + 1..].parse::<i32>().ok()?),
            None => (s, 0),
        };
        let (neg, m) = match m.strip_prefix('-') {
            Some(r) => (true, r),
            None => (false, m.strip_prefix('+').unwrap_or(m)),
        };
        let (int, frac) = m.split_once('.').unwrap_or((m, ""));
        if int.is_empty() && frac.is_empty() || !int.bytes().chain(frac.bytes()).all(|c| c.is_ascii_digit()) {
            return None;
        }
        let digits: String = format!("{int}{frac}");
        let digits = digits.trim_start_matches('0');
        let n: i128 = if digits.is_empty() {
            0
        } else if neg {
            format!("-{digits}").parse().ok()?
        } else {
            digits.parse().ok()?
        };
        let exp = e.checked_sub(i32::try_from(frac.len()).ok()?)?;
        let pow = |k: i32| 10i128.checked_pow(k.unsigned_abs());
        if exp >= 0 { Ratio::new(n.checked_mul(pow(exp)?)?, 1) } else { Ratio::new(n, pow(exp)?) }
    }

    pub fn of_f64(v: f64) -> Option<Ratio> {
        if !v.is_finite() {
            return None;
        }
        if v == 0.0 {
            return Some(Ratio { n: 0, d: 1 });
        }
        let bits = v.to_bits();
        let (sign, exp, frac) = ((bits >> 63) as i128, ((bits >> 52) & 0x7ff) as i32, (bits & ((1 << 52) - 1)) as i128);
        let (m, e) = if exp == 0 { (frac, -1074) } else { (frac | 1 << 52, exp - 1075) };
        let m = if sign == 1 { m.checked_neg()? } else { m };
        if e >= 0 { Ratio::new(m.checked_mul(1i128.checked_shl(e as u32).filter(|&p| p > 0)?)?, 1) } else { Ratio::new(m, 1i128.checked_shl(e.unsigned_abs()).filter(|&p| p > 0)?) }
    }

    pub fn negate(self) -> Option<Ratio> {
        Some(Ratio { n: self.n.checked_neg()?, d: self.d })
    }

    pub fn plus(self, o: Ratio) -> Option<Ratio> {
        Ratio::new(self.n.checked_mul(o.d)?.checked_add(o.n.checked_mul(self.d)?)?, self.d.checked_mul(o.d)?)
    }

    pub fn minus(self, o: Ratio) -> Option<Ratio> {
        Ratio::new(self.n.checked_mul(o.d)?.checked_sub(o.n.checked_mul(self.d)?)?, self.d.checked_mul(o.d)?)
    }

    pub fn times(self, o: Ratio) -> Option<Ratio> {
        Ratio::new(self.n.checked_mul(o.n)?, self.d.checked_mul(o.d)?)
    }

    pub fn over(self, o: Ratio) -> Option<Ratio> {
        Ratio::new(self.n.checked_mul(o.d)?, self.d.checked_mul(o.n)?)
    }

    pub fn cmp_to(self, o: Ratio) -> Option<i32> {
        let (a, b) = (self.n.checked_mul(o.d)?, o.n.checked_mul(self.d)?);
        Some(a.cmp(&b) as i32)
    }

    /// Its float where exact, else a few steps either side of the nearest (n and d
    /// each rounded, then their quotient).
    pub fn band(self) -> I {
        let v = self.n as f64 / self.d as f64;
        if Ratio::of_f64(v) == Some(self) {
            return I::point(v);
        }
        I::new(v.next_down().next_down().next_down(), v.next_up().next_up().next_up())
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Exact {
    pub ratio: Option<Ratio>,
    pub band: I,
}

impl Exact {
    pub fn of(r: Ratio) -> Exact {
        Exact { ratio: Some(r), band: r.band() }
    }

    pub fn merge(self, o: Exact) -> Exact {
        Exact { ratio: self.ratio.filter(|r| Some(*r) == o.ratio), band: I::new(self.band.lo.min(o.band.lo), self.band.hi.max(o.band.hi)) }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn decimals_and_floats_are_their_exact_values() {
        assert_eq!(Ratio::of_decimal("25.4"), Ratio::new(127, 5));
        assert_eq!(Ratio::of_decimal("-1.5e3"), Ratio::new(-1500, 1));
        assert_eq!(Ratio::of_decimal("0.10"), Ratio::new(1, 10));
        assert_eq!(Ratio::of_decimal("000.00"), Ratio::new(0, 1));
        assert_eq!(Ratio::of_decimal("170141183460469231731687303715884105728"), None);
        assert_eq!(Ratio::of_f64(0.5), Ratio::new(1, 2));
        assert!(Ratio::of_f64(0.1).is_some_and(|r| r != Ratio::new(1, 10).unwrap()));
        let foot = Ratio::of_decimal("304.8").unwrap();
        let inch = Ratio::of_decimal("25.4").unwrap();
        assert_eq!(foot.over(inch.times(Ratio::new(12, 1).unwrap()).unwrap()), Ratio::new(1, 1));
        assert!(Ratio::new(1, 10).unwrap().band().contains(0.1) && Ratio::new(1, 3).unwrap().band().lo < 1.0 / 3.0);
    }

    #[test]
    fn exact_arithmetic_checks_signed_limits() {
        let min = Ratio::new(i128::MIN, 1).unwrap();
        assert_eq!(Ratio::of_f64(-2.0_f64.powi(127)), Some(min));
        assert_eq!(Ratio::of_decimal("-170141183460469231731687303715884105728"), Some(min));
        assert_eq!(min.negate(), None);
        assert_eq!(min.minus(min), Ratio::new(0, 1));
        assert_eq!(Ratio::new(i128::MIN, -1), None);
        assert_eq!(Ratio::new(1, i128::MIN), None);
        assert_eq!(Ratio::new(i128::MIN, i128::MIN), Ratio::new(1, 1));
        assert_eq!(Ratio::of_decimal("1.0e-2147483648"), None);
    }

    #[test]
    fn exact_fold_drops_an_unrepresentable_negation() {
        use crate::graph::{BinOp, Graph};
        let mut g = Graph::new();
        let lo = g.constant(-2.0_f64.powi(63));
        let scale = g.constant(2.0_f64.powi(64));
        let min = g.mul(lo, scale);
        assert_eq!(g.real_value(min).unwrap().ratio, Ratio::new(i128::MIN, 1));
        let positive = g.neg(min);
        let scale = g.constant(2.0_f64.powi(126));
        let two = g.bin(BinOp::Div, positive, scale);
        let five = g.constant(5.0);
        let seven = g.add(two, five);
        let rate = g.bin(BinOp::Div, seven, five);
        assert_eq!(g.real_value(positive).unwrap().ratio, None);
        assert_eq!(g.real_value(rate).unwrap().ratio, Ratio::new(7, 5));
    }
}
