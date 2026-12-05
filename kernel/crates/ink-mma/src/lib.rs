//! The method of moving asymptotes (Svanberg 1987, defaults of his 2007 notes) on variables scaled to
//! [0, 1]: minimize f(x) s.t. g_j(x) <= 0 via separable convex approximations p / (U - x) + q / (x - L).

pub struct Mma {
    step: f64,
    x1: Vec<f64>,
    x2: Vec<f64>,
    low: Vec<f64>,
    upp: Vec<f64>,
    moves: Vec<f64>,
    k: usize,
}

impl Mma {
    /// Each variable moves at most `step` per iteration.
    pub fn new(step: f64) -> Mma {
        Mma { step, x1: Vec::new(), x2: Vec::new(), low: Vec::new(), upp: Vec::new(), moves: Vec::new(), k: 0 }
    }

    /// Gradients are best scaled to order one per variable, as the regularisation (1e-5) assumes. `meet`, with
    /// one constraint, returns `true` when the candidate violates it (tested in place of its approximation).
    pub fn update(&mut self, x: &[f64], df: &[f64], constraints: &[(f64, Vec<f64>)], meet: Option<&dyn Fn(&[f64]) -> bool>) -> Vec<f64> {
        let n = x.len();
        let (init, incr, decr) = (0.5, 1.2, 0.7);
        if self.k < 2 {
            self.low = x.iter().map(|v| v - init).collect();
            self.upp = x.iter().map(|v| v + init).collect();
            self.moves = vec![self.step; n];
        } else {
            for j in 0..n {
                let osc = (x[j] - self.x1[j]) * (self.x1[j] - self.x2[j]);
                let gamma = if osc < 0.0 {
                    decr
                } else if osc > 0.0 {
                    incr
                } else {
                    1.0
                };
                // Adaptive move limits (Wujek and Renaud 1998): asymptotes close in only to within 0.01, so an
                // oscillating variable behind a steep projection would otherwise cycle for good.
                self.moves[j] = if osc < 0.0 {
                    decr * self.moves[j]
                } else if osc > 0.0 {
                    (incr * self.moves[j]).min(self.step)
                } else {
                    self.moves[j]
                };
                self.low[j] = (x[j] - gamma * (self.x1[j] - self.low[j])).clamp(x[j] - 10.0, x[j] - 0.01);
                self.upp[j] = (x[j] + gamma * (self.upp[j] - self.x1[j])).clamp(x[j] + 0.01, x[j] + 10.0);
            }
        }
        let (low, upp) = (&self.low, &self.upp);
        let albefa = 0.1;
        let mv = |j: usize| self.moves.get(j).copied().unwrap_or(self.step);
        let alfa: Vec<f64> = (0..n).map(|j| (low[j] + albefa * (x[j] - low[j])).max(x[j] - mv(j)).max(0.0)).collect();
        let beta: Vec<f64> = (0..n).map(|j| (upp[j] - albefa * (upp[j] - x[j])).min(x[j] + mv(j)).min(1.0)).collect();
        let pq = |d: &[f64]| -> Vec<(f64, f64)> {
            (0..n)
                .map(|j| {
                    let (p, q) = (d[j].max(0.0), (-d[j]).max(0.0));
                    let r = 0.001 * (p + q) + 1e-5;
                    ((p + r) * (upp[j] - x[j]).powi(2), (q + r) * (x[j] - low[j]).powi(2))
                })
                .collect()
        };
        let obj = pq(df);
        let cons: Vec<Vec<(f64, f64)>> = constraints.iter().map(|(_, d)| pq(d)).collect();
        let at = |lam: &[f64]| -> Vec<f64> {
            (0..n)
                .map(|j| {
                    let (mut p, mut q) = obj[j];
                    for (l, c) in lam.iter().zip(&cons) {
                        (p, q) = (p + l * c[j].0, q + l * c[j].1);
                    }
                    let (sp, sq) = (p.max(1e-300).sqrt(), q.max(1e-300).sqrt());
                    ((sp * low[j] + sq * upp[j]) / (sp + sq)).clamp(alfa[j], beta[j])
                })
                .collect()
        };
        let approx = |i: usize, y: &[f64]| -> f64 {
            let c = &cons[i];
            constraints[i].0 + (0..n).map(|j| c[j].0 * (1.0 / (upp[j] - y[j]) - 1.0 / (upp[j] - x[j])) + c[j].1 * (1.0 / (y[j] - low[j]) - 1.0 / (x[j] - low[j]))).sum::<f64>()
        };
        // Each multiplier is the least at which the minimiser meets its constraint, by bisection (the dual is concave).
        let m = constraints.len();
        let mut lam = vec![0.0; m];
        for _ in 0..if m > 1 { 30 } else { 1 } {
            for i in 0..m {
                let mut broken = |l: f64| {
                    lam[i] = l;
                    let y = at(&lam);
                    match meet {
                        Some(over) if m == 1 => over(&y),
                        _ => approx(i, &y) > 0.0,
                    }
                };
                if !broken(0.0) {
                    continue;
                }
                let (mut lo, mut hi) = (0.0, 1.0);
                while broken(hi) && hi < 1e30 {
                    (lo, hi) = (hi, hi * 10.0);
                }
                for _ in 0..200 {
                    let mid = if lo == 0.0 { 0.5 * hi } else { (lo * hi).sqrt() };
                    if broken(mid) {
                        lo = mid
                    } else {
                        hi = mid
                    }
                    if hi - lo <= 1e-9 * hi {
                        break;
                    }
                }
                lam[i] = hi;
            }
        }
        let next = at(&lam);
        self.x2 = std::mem::replace(&mut self.x1, x.to_vec());
        self.k += 1;
        next
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn solves_a_constrained_problem_with_many_variables() {
        // Minimize sum (x_i - 0.3)^2 over [0, 1]^20 s.t. sum x_i <= 2: optimum x_i = 0.1.
        let mut mma = Mma::new(0.3);
        let mut x = vec![0.5; 20];
        for _ in 0..60 {
            let df: Vec<f64> = x.iter().map(|v| 2.0 * (v - 0.3)).collect();
            let g = (x.iter().sum::<f64>() - 2.0) / 2.0;
            x = mma.update(&x, &df, &[(g, vec![0.5; 20])], None);
        }
        assert!(x.iter().all(|v| (v - 0.1).abs() < 0.01), "{x:?}");
    }

    #[test]
    fn a_variable_behind_a_steep_projection_settles() {
        // A tanh Heaviside projection at beta 16 (slope 8 at 1/2), targets where it is steep.
        let (b, a) = (16.0f64, (8.0f64).tanh());
        let p = |x: f64| (a + (b * (x - 0.5)).tanh()) / (2.0 * a);
        let dp = |x: f64| b * (1.0 - (b * (x - 0.5)).tanh().powi(2)) / (2.0 * a);
        let t: Vec<f64> = (0..10).map(|i| 0.3 + 0.04 * i as f64).collect();
        let mut mma = Mma::new(0.2);
        let mut x = vec![0.5; 10];
        let mut moved = 1.0;
        for _ in 0..80 {
            let df: Vec<f64> = x.iter().zip(&t).map(|(x, t)| 2.0 * (p(*x) - t) * dp(*x)).collect();
            let next = mma.update(&x, &df, &[], None);
            moved = x.iter().zip(&next).map(|(a, b)| (p(*a) - p(*b)).abs()).fold(0.0, f64::max);
            x = next;
        }
        assert!(moved < 0.01, "the projected values still move {moved}");
    }

    #[test]
    fn meets_a_constraint_itself_when_given_it() {
        let mut mma = Mma::new(0.2);
        let mut x = vec![0.3; 10];
        for _ in 0..5 {
            let over = |y: &[f64]| y.iter().sum::<f64>() > 3.0;
            x = mma.update(&x, &[-1.0; 10], &[(x.iter().sum::<f64>() - 3.0, vec![1.0; 10])], Some(&over));
            assert!(x.iter().sum::<f64>() <= 3.0 && x.iter().sum::<f64>() > 3.0 - 1e-6, "{}", x.iter().sum::<f64>());
        }
    }
}

// Last: build.rs hashes the sources after the compiler has read the rest of the crate.
include!(concat!(env!("OUT_DIR"), "/code.rs"));
