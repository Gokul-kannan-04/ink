//! Rounded to nearest: for sampling, meshing and pictures, not for proofs (those
//! use `interval`).

use crate::V3;

#[inline]
pub fn add(a: V3, b: V3) -> V3 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}
#[inline]
pub fn sub(a: V3, b: V3) -> V3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
#[inline]
pub fn scale(a: V3, s: f64) -> V3 {
    [a[0] * s, a[1] * s, a[2] * s]
}
#[inline]
pub fn dot(a: V3, b: V3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
#[inline]
pub fn cross(a: V3, b: V3) -> V3 {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}
#[inline]
pub fn norm(a: V3) -> f64 {
    dot(a, a).sqrt()
}
#[inline]
/// Counter-clockwise seen from where it points.
pub fn normal(t: [V3; 3]) -> V3 {
    cross(sub(t[1], t[0]), sub(t[2], t[0]))
}
pub const EMPTY_BOX: (V3, V3) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
#[inline]
pub fn box_union(a: (V3, V3), b: (V3, V3)) -> (V3, V3) {
    (std::array::from_fn(|k| a.0[k].min(b.0[k])), std::array::from_fn(|k| a.1[k].max(b.1[k])))
}
#[inline]
pub fn direction(a: V3) -> Option<V3> {
    let l = norm(a);
    (l > 0.0 && l.is_finite()).then(|| a.map(|c| c / l))
}
#[inline]
/// Divided by its largest component first, so the length is between 1 and
/// sqrt 3. Divided, not multiplied by 1 / m: that reciprocal overflows when m is
/// a subnormal under 1 / f64::MAX (about 5.6e-309).
pub fn unit(a: V3) -> V3 {
    let m = a.iter().fold(0.0f64, |m, c| m.max(c.abs()));
    if !(m > 0.0 && a.iter().all(|c| c.is_finite())) {
        return [0.0; 3];
    }
    let b = a.map(|c| c / m);
    let l = norm(b);
    b.map(|c| c / l)
}

#[cfg(test)]
mod tests {
    #[test]
    fn unit_has_length_one_at_any_length() {
        assert_eq!(super::unit([1e-170, 0.0, 0.0]), [1.0, 0.0, 0.0]);
        let u = super::unit([1e200, -1e200, 0.0]);
        assert!((u[0] - 0.5f64.sqrt()).abs() < 1e-15 && (u[1] + 0.5f64.sqrt()).abs() < 1e-15 && u[2] == 0.0, "{u:?}");
        assert_eq!(super::unit([0.0; 3]), [0.0; 3]);
    }

    #[test]
    fn unit_survives_subnormal_and_extreme_lengths() {
        assert_eq!(super::unit([1e-310, 0.0, 0.0]), [1.0, 0.0, 0.0]);
        assert_eq!(super::unit([0.0, -f64::from_bits(1), 0.0]), [0.0, -1.0, 0.0]);
        let h = 0.5f64.sqrt();
        for a in [[1e-310, 1e-310, 0.0], [1e300, 1e300, 0.0], [f64::MAX, f64::MAX, 0.0]] {
            let u = super::unit(a);
            assert!((u[0] - h).abs() < 1e-15 && (u[1] - h).abs() < 1e-15 && u[2] == 0.0, "{a:?} -> {u:?}");
        }
        let u = super::unit([3e-310, -4e-310, 0.0]);
        assert!((u[0] - 0.6).abs() < 1e-12 && (u[1] + 0.8).abs() < 1e-12 && u[2] == 0.0, "{u:?}");
        assert_eq!(super::unit([f64::NAN, 1.0, 0.0]), [0.0; 3]);
        assert_eq!(super::unit([f64::INFINITY, 1.0, 0.0]), [0.0; 3]);
    }
}
