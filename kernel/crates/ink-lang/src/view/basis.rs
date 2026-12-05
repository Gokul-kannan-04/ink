// Residual threshold in ULPs above column-scaled rounding (keeps near-cancelling opposing loads).
const SPANNED_ULPS: f64 = 16.0;
const MOVED_SLACK: f64 = 1e-6;
pub(super) const PROBED: f64 = 1.0 + 2.0 * MOVED_SLACK;

fn max_abs(r: &[f64]) -> f64 {
    r.iter().map(|x| x.abs()).fold(0.0, f64::max)
}

pub(super) fn probe_step(largest_load: f64, rate: &[f64]) -> Option<Option<f64>> {
    let most = max_abs(rate);
    let by = if largest_load > 0.0 { largest_load } else { 1.0 } / most;
    (most > 0.0).then_some(by.is_finite().then_some(by))
}

pub(super) fn moved_along(first: &[f64], loads: &[f64], rate: &[f64], step: f64) -> bool {
    step != 0.0
        && step.is_finite()
        && loads.iter().zip(first).zip(rate).all(|((l, f), r)| {
            let want = step * r;
            want.is_finite() && (*r == 0.0 || want != 0.0) && ((l - f) - want).abs() <= want.abs() * MOVED_SLACK
        })
}

pub(super) fn spanning(rows: &[&[f64]], one: bool) -> (Vec<usize>, Vec<Vec<f64>>) {
    let n = rows.first().map_or(0, |r| r.len());
    let most: Vec<f64> = (0..n).map(|j| rows.iter().map(|r| r[j].abs()).fold(0.0, f64::max)).collect();
    let mut left: Vec<Vec<f64>> = rows.iter().map(|r| (0..n).filter(|&j| most[j] > 0.0).map(|j| r[j] / most[j]).chain(one.then_some(1.0)).collect()).collect();
    let mut along: Vec<Vec<f64>> = vec![Vec::new(); rows.len()];
    let mut picked: Vec<usize> = Vec::new();
    // Scaled L2 norm avoids underflow when squaring subnormal rows.
    let size = |r: &[f64]| {
        let m = max_abs(r);
        if m == 0.0 { 0.0 } else { m * r.iter().map(|x| (x / m) * (x / m)).sum::<f64>().sqrt() }
    };
    let own: Vec<f64> = left.iter().map(|r| size(r)).collect();
    while picked.len() < left.first().map_or(0, |r| r.len()) {
        let (k, far) = left
            .iter()
            .map(|r| size(r))
            .zip(&own)
            .enumerate()
            .filter(|(i, (far, own))| !picked.contains(i) && far.is_finite() && *far > SPANNED_ULPS * f64::EPSILON * **own)
            .fold((0, 0.0), |b, (i, (far, _))| if far > b.1 { (i, far) } else { b });
        if far == 0.0 {
            break;
        }
        let q: Vec<f64> = left[k].iter().map(|x| x / far).collect();
        for (i, (r, a)) in left.iter_mut().zip(&mut along).enumerate() {
            if i == k {
                r.fill(0.0);
                a.push(far);
                continue;
            }
            let r_max = max_abs(r);
            let part = if r_max == 0.0 { 0.0 } else { r_max * r.iter().zip(&q).map(|(x, y)| (x / r_max) * y).sum::<f64>() };
            r.iter_mut().zip(&q).for_each(|(x, y)| *x -= part * y);
            a.push(part);
        }
        picked.push(k);
    }
    if picked.is_empty() {
        return (vec![0], vec![vec![1.0]; rows.len()]);
    }
    let weights = along
        .iter()
        .map(|a| {
            let mut w = vec![0.0; picked.len()];
            for j in (0..picked.len()).rev() {
                let above: f64 = (j + 1..picked.len()).map(|i| w[i] * along[picked[i]][j]).sum();
                w[j] = (a[j] - above) / along[picked[j]][j];
            }
            w
        })
        .collect();
    (picked, weights)
}

#[cfg(test)]
mod tests {
    use super::{moved_along, probe_step, spanning};

    fn check(rows: &[Vec<f64>], one: bool, want: usize) {
        let refs: Vec<&[f64]> = rows.iter().map(|r| r.as_slice()).collect();
        let (picked, weights) = spanning(&refs, one);
        assert_eq!(picked.len(), want, "{picked:?}");
        for (r, w) in rows.iter().zip(&weights) {
            for j in 0..r.len() {
                let sum: f64 = picked.iter().zip(w).map(|(&p, w)| w * rows[p][j]).sum();
                let most = rows.iter().map(|r| r[j].abs()).fold(0.0, f64::max);
                assert!((sum - r[j]).abs() <= 1e-8 * most, "row {r:?} column {j}: {sum}");
            }
            if one {
                assert!((w.iter().sum::<f64>() - 1.0).abs() < 1e-8, "{w:?}");
            }
        }
    }

    #[test]
    fn every_row_is_a_sum_of_the_rows_picked() {
        let hoist = [vec![0.0, -10.0, 0.0, 50.0], vec![0.0, -12.0, 0.0, 60.0], vec![0.0, 8.0, 0.0, -40.0]];
        check(&hoist, false, 1);
        check(&hoist, true, 2);
        let turn: Vec<Vec<f64>> = (0..33).map(|i| (i as f64 * 0.2).sin_cos()).map(|(s, c)| vec![3.0 * c, 0.0, 3.0 * s, 4000.0 * s, 1e-3 * c]).collect();
        check(&turn, false, 2);
        check(&turn, true, 3);
        check(&[vec![0.0; 3], vec![0.0; 3]], false, 1);
        let mut tilted = turn;
        tilted[7][1] = 1e-5;
        check(&tilted, false, 3);
    }

    #[test]
    fn opposing_loads_a_newton_apart_are_kept() {
        let c = 2f64.powi(40);
        let rows = [vec![c - 1.0, c], vec![2.0 * c - 1.0, 2.0 * c - 1.0]];
        let refs: Vec<&[f64]> = rows.iter().map(|r| r.as_slice()).collect();
        let (picked, weights) = spanning(&refs, false);
        assert_eq!(picked.len(), 2, "{picked:?}");
        for (r, w) in rows.iter().zip(&weights) {
            let sum = |j: usize| picked.iter().zip(w).map(|(&p, w)| w * rows[p][j]).sum::<f64>();
            assert!(((sum(0) - sum(1)) - (r[0] - r[1])).abs() < 1e-3, "row {r:?}: net {}", sum(0) - sum(1));
        }
    }

    #[test]
    fn a_row_far_smaller_than_its_columns_is_kept() {
        let rows = [vec![1e200, 1e200], vec![1.0, 0.0]];
        let refs: Vec<&[f64]> = rows.iter().map(|r| r.as_slice()).collect();
        let (picked, weights) = spanning(&refs, false);
        assert_eq!(picked.len(), 2, "{picked:?}");
        let sum = |j: usize| picked.iter().zip(&weights[1]).map(|(&p, w)| w * rows[p][j]).sum::<f64>();
        assert!((sum(0) - 1.0).abs() < 1e-9 && sum(1).abs() < 1e-9, "{:?}", weights[1]);
        let big = 2.0f64.powi(500);
        let tiny = 2.0f64.powi(-574);
        let sub_rows = [vec![big; 8], (0..8).map(|i| if i % 2 == 0 { tiny } else { -tiny }).collect()];
        let sub_refs: Vec<&[f64]> = sub_rows.iter().map(|r| r.as_slice()).collect();
        let (sub_picked, sub_weights) = spanning(&sub_refs, false);
        assert_eq!(sub_picked.len(), 2, "{sub_picked:?}");
        assert!(sub_weights.iter().flatten().all(|w| w.is_finite()), "{sub_weights:?}");
    }

    #[test]
    fn a_step_lost_in_one_load_refuses_the_probe() {
        let (g, rate) = (10.0, [1e7, 1.0]);
        let first = [0.0, 1e18];
        assert!(!moved_along(&first, &[1e7 * g, (1e18 + g) - 1e18 + 1e18], &rate, g));
        let first = [0.0, 1e3];
        assert!(moved_along(&first, &[1e7 * g, 1e3 + g], &rate, g));
        assert!(!moved_along(&[1.0, 2.0], &[1.0 + g, 2.0 + 1e-9], &[1.0, 0.0], g));
        assert!(!moved_along(&[0.0, 2.0], &[1e-200, 2.0], &[1.0, 1e-300], 1e-200));
    }

    #[test]
    fn a_step_that_overflows_is_refused() {
        assert_eq!(probe_step(1e300, &[1e-300, 0.0]), Some(None));
        assert_eq!(probe_step(0.0, &[0.0, 0.0]), None);
        assert_eq!(probe_step(10.0, &[2.0, -5.0]), Some(Some(2.0)));
    }
}
