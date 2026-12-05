use super::masses::Pieces;
use super::{DEVIATION, EQUATIONS, INTEGRATOR, PER_STEP, RESOLVE, SPRINGS_METHOD, TOLERANCE, UNRESOLVED};

pub struct Trajectory {
    pub t: Vec<f64>,
    pub x: Vec<Vec<[f64; 3]>>,
    pub(super) displacement: Vec<Vec<f64>>,
    pub(super) across: Vec<Option<Vec<[[f64; 2]; 3]>>>,
    pub(super) ns: usize,
    pub(super) own: Vec<f64>,
    pub tensions: Vec<Vec<f64>>,
    pub scale: Vec<f64>,
    pub gyration: Vec<f64>,
    pub(super) mass: Vec<MassPiece>,
    pub(super) lost: Option<(f64, String)>,
    pub springs: bool,
    pub stopped: Option<(f64, String)>,
    pub rejected: usize,
    pub evaluations: usize,
}

pub(super) struct MassPiece {
    groups: Pieces,
    most: Vec<f64>,
}

pub(super) fn quintic(start: [f64; 3], end: [f64; 3], displacement: f64, h: f64) -> [f64; 6] {
    const H: [[f64; 6]; 6] = [
        [1.0, 0.0, 0.0, -10.0, 15.0, -6.0],
        [0.0, 1.0, 0.0, -6.0, 8.0, -3.0],
        [0.0, 0.0, 0.5, -1.5, 1.5, -0.5],
        [0.0, 0.0, 0.0, 0.5, -1.0, 0.5],
        [0.0, 0.0, 0.0, -4.0, 7.0, -3.0],
        [0.0, 0.0, 0.0, 10.0, -15.0, 6.0],
    ];
    let ([p0, v0, a0], [_, v1, a1]) = (start, end);
    let c = [0.0, h * v0, h * h * a0, h * h * a1, h * v1, displacement];
    let mut m = std::array::from_fn(|k| (0..6).map(|n| c[n] * H[n][k]).sum());
    m[0] = p0;
    m
}

fn crossings(c: &[f64]) -> Vec<f64> {
    let Some(degree) = c.iter().rposition(|&v| v != 0.0) else { return Vec::new() };
    if degree == 0 {
        return Vec::new();
    }
    if degree == 1 {
        let root = -c[0] / c[1];
        return (0.0 < root && root < 1.0).then_some(root).into_iter().collect();
    }
    let derivative: Vec<_> = (1..=degree).map(|k| k as f64 * c[k]).collect();
    let cuts = crossings(&derivative);
    let value = |s: f64| c.iter().rev().fold(0.0, |y, a| y * s + a);
    let mut roots = Vec::new();
    let mut lo = 0.0;
    for hi in cuts.into_iter().chain([1.0]) {
        let (a, b) = (value(lo), value(hi));
        if lo > 0.0 && a == 0.0 {
            roots.push(lo);
        }
        if (a < 0.0 && b > 0.0) || (a > 0.0 && b < 0.0) {
            roots.push(crate::steps::turn_back(lo, hi, a < 0.0, value));
        }
        lo = hi;
    }
    roots
}

impl Trajectory {
    fn piece(&self, j: usize, i: usize) -> ([f64; 6], f64) {
        let h = self.t[j + 1] - self.t[j];
        (quintic(self.x[j][i], self.x[j + 1][i], self.displacement[j][i], h), h)
    }

    fn derived(m: &[f64; 6], h: f64, d: usize) -> Vec<f64> {
        (d..6).map(|k| ((k + 1 - d)..=k).map(|f| f as f64).product::<f64>() * m[k] / h.powi(d as i32)).collect()
    }

    fn holding(&self, t: f64) -> (usize, bool) {
        let j = self.t.partition_point(|&x| x <= t).clamp(1, self.t.len().max(2) - 1) - 1;
        (j, self.t.len() > 1 && self.t[j] < t && t < self.t[j + 1])
    }

    fn reading(&self, t: f64) -> (usize, f64, bool, bool) {
        let (j, inside) = self.holding(t);
        if self.across[j].is_some() && !inside && t == self.t[j] && j > 0 && self.across[j - 1].is_none() {
            return (j - 1, 1.0, false, true);
        }
        let s = (t - self.t[j]) / (self.t[j + 1] - self.t[j]);
        (j, s, inside, self.across[j].is_none())
    }

    fn rates(&self, j: usize, i: usize, s: f64) -> [f64; 2] {
        let (m, h) = self.piece(j, i);
        [3, 4].map(|d| Self::derived(&m, h, d).iter().rev().fold(0.0, |y, c| y * s + c))
    }

    fn reach(&self, j: usize, i: usize) -> Option<[[f64; 2]; 3]> {
        self.across[j].as_ref().and_then(|r| i.checked_sub(self.ns).map(|k| r[k]))
    }

    fn spread(&self, j: usize, i: usize) -> f64 {
        self.reach(j, i).map_or(0.0, |[[lo, hi], ..]| 0.5 * hi - 0.5 * lo)
    }

    pub fn switch_band(&self, i: usize, t: f64) -> [f64; 5] {
        if self.t.len() <= 1 {
            return [0.0; 5];
        }
        let (j, s, inside, smooth) = self.reading(t);
        if smooth {
            return [0.0; 5];
        }
        let [jerk, snap] = self.rates(j, i, s).map(f64::abs);
        if !inside {
            return [0.0, 0.0, 0.0, jerk, snap];
        }
        let half = |[lo, hi]: [f64; 2]| 0.5 * hi - 0.5 * lo;
        match self.reach(j, i) {
            Some([x, v, a]) => {
                let (b, f) = (half(x), self.own[i]);
                [b, half(v), half(a), b * f.powi(3) + jerk, b * f.powi(4) + snap]
            }
            None => {
                let (jump, h) = ((self.x[j + 1][i][2] - self.x[j][i][2]).abs(), self.t[j + 1] - self.t[j]);
                [0.0, 0.0, 0.5 * jump, jump / h + jerk, jump / (h * h) + snap]
            }
        }
    }

    pub fn switch_most(&self, i: usize, span: (f64, f64)) -> f64 {
        (self.t.windows(2).enumerate())
            .filter(|(_, w)| w[0] < span.1 && w[1] > span.0)
            .map(|(j, _)| self.spread(j, i))
            .fold(0.0, |m, x| if x.is_nan() { f64::INFINITY } else { m.max(x) })
    }

    pub fn switch_rms(&self, i: usize, span: (f64, f64)) -> f64 {
        let sum: f64 = (self.t.windows(2).enumerate())
            .filter(|(_, w)| w[0] < span.1 && w[1] > span.0)
            .map(|(j, w)| {
                let b = self.spread(j, i);
                if b == 0.0 { 0.0 } else { (w[1].min(span.1) - w[0].max(span.0)) * b * b }
            })
            .sum();
        if sum.is_nan() { f64::INFINITY } else { (sum / (span.1 - span.0)).sqrt() }
    }

    pub fn mass_band(&self, i: usize, t: f64) -> [f64; 5] {
        if self.mass.is_empty() && self.lost.is_none() {
            return [0.0; 5];
        }
        let j = self.t.partition_point(|&x| x <= t).clamp(1, self.t.len().max(2) - 1) - 1;
        let Some(piece) = self.mass.get(j) else { return [f64::INFINITY; 5] };
        let h = self.t[j + 1] - self.t[j];
        let s = (t - self.t[j]) / h;
        let mut band = [0.0; 5];
        for (w, each) in &piece.groups {
            for (d, b) in band.iter_mut().enumerate() {
                *b += w * Self::derived(&each[i], h, d).iter().rev().fold(0.0, |y, c| y * s + c).abs();
            }
        }
        band
    }

    pub fn mass_most(&self, i: usize, until: f64) -> f64 {
        if self.mass.is_empty() && self.lost.is_none() {
            return 0.0;
        }
        let pieces = self.t.partition_point(|&x| x < until).max(1);
        self.mass.get(pieces - 1).map_or(f64::INFINITY, |p| p.most[i])
    }

    pub(super) fn push_mass(&mut self, groups: Pieces) {
        let n = self.gyration.len();
        let most = (0..n)
            .map(|i| {
                let here: f64 = groups.iter().map(|(w, each)| w * each[i].iter().map(|c| c.abs()).sum::<f64>()).sum();
                self.mass.last().map_or(here, |p| p.most[i].max(here))
            })
            .collect();
        self.mass.push(MassPiece { groups, most });
    }

    pub fn at(&self, i: usize, t: f64) -> Result<[f64; 5], String> {
        let (a, b) = (self.t[0], self.t[self.t.len() - 1]);
        if !(t >= a && t <= b) {
            return Err(match &self.stopped {
                Some((at, why)) if t > b => format!("the simulation stopped at t = {at}: {why}"),
                _ => format!("the simulated motion is over the file's span from {a} to {b}: t = {t} is outside it"),
            });
        }
        if self.t.len() == 1 {
            return Err(self
                .stopped
                .as_ref()
                .map_or_else(|| "the simulation has no step from which to read jerk or snap".into(), |(_, why)| format!("the simulation has no first step: {why}")));
        }
        let (j, s, inside, smooth) = self.reading(t);
        let (m, h) = self.piece(j, i);
        let horner = |c: &[f64]| c.iter().rev().fold(0.0, |acc, x| acc * s + x);
        let mut out: [f64; 5] = std::array::from_fn(|d| horner(&Self::derived(&m, h, d)));
        if !smooth {
            (out[3], out[4]) = (0.0, 0.0);
        }
        if inside && !smooth {
            let (a, b) = (self.x[j][i], self.x[j + 1][i]);
            let middle = |d: usize| 0.5 * a[d] + 0.5 * b[d];
            (out[2], out[3], out[4]) = (middle(2), 0.0, 0.0);
            if let Some(bounds) = self.reach(j, i) {
                for (d, [lo, hi]) in bounds.into_iter().enumerate() {
                    out[d] = if lo.is_finite() && hi.is_finite() { 0.5 * lo + 0.5 * hi } else { middle(d) };
                }
            }
        }
        Ok(out)
    }

    pub fn moments(&self, i: usize, span: (f64, f64)) -> Vec<f64> {
        self.extremes(i, span, 1)
    }

    pub(crate) fn extremes(&self, i: usize, span: (f64, f64), rate_order: usize) -> Vec<f64> {
        let mut times = Vec::new();
        for (j, w) in self.t.windows(2).enumerate().filter(|(_, w)| w[0] < span.1 && w[1] > span.0) {
            if self.across[j].is_some() && (i >= self.ns || rate_order > 2) {
                times.extend([w[0], w[1]]);
                if i >= self.ns {
                    times.push(ink_core::eval::span_mid((w[0], w[1])));
                }
                continue;
            }
            let (m, h) = self.piece(j, i);
            let rate = Self::derived(&m, h, rate_order);
            if rate.iter().all(|&a| a == 0.0) {
                continue;
            }
            if self.x[j][i][rate_order] == 0.0 {
                times.push(w[0]);
            }
            times.extend(crossings(&rate).into_iter().map(|s| w[0] + h * s));
            if self.x[j + 1][i][rate_order] == 0.0 {
                times.push(w[1]);
            }
        }
        times.retain(|&t| span.0 < t && t < span.1);
        times.sort_by(f64::total_cmp);
        times.dedup();
        times
    }

    pub(crate) fn derivative_peaks(&self, i: usize, span: (f64, f64)) -> Vec<f64> {
        let mut peaks = [[(f64::INFINITY, span.0), (f64::NEG_INFINITY, span.0)]; 3];
        for (j, w) in self.t.windows(2).enumerate().filter(|(_, w)| w[0] <= span.1 && w[1] >= span.0) {
            let (m, h) = self.piece(j, i);
            let lo = w[0].max(span.0);
            let hi = (if j + 2 == self.t.len() { w[1] } else { w[1].next_down() }).min(span.1);
            if lo > hi {
                continue;
            }
            let keep = |[min, max]: &mut [(f64, f64); 2], x: f64, t: f64| {
                if x < min.0 {
                    *min = (x, t);
                }
                if x > max.0 {
                    *max = (x, t);
                }
            };
            if self.across[j].is_some() {
                for (t, x) in [(w[0], self.x[j][i][2]), (w[1], self.x[j + 1][i][2])] {
                    if span.0 <= t && t <= span.1 {
                        keep(&mut peaks[0], x, t);
                    }
                }
                let in_lo = w[0].next_up().max(span.0);
                let in_hi = w[1].next_down().min(span.1);
                if in_lo <= in_hi {
                    let floor = match self.reach(j, i) {
                        Some([x, _, _]) => {
                            let (b, f) = (0.5 * x[1] - 0.5 * x[0], self.own[i]);
                            [b * f.powi(3), b * f.powi(4)]
                        }
                        None => {
                            let jump = (self.x[j + 1][i][2] - self.x[j][i][2]).abs();
                            [jump / h, jump / (h * h)]
                        }
                    };
                    for ((d, base), extreme) in (3..=4).zip(floor).zip(&mut peaks[1..]) {
                        let coeff = Self::derived(&m, h, d);
                        for t in crossings(&Self::derived(&m, h, d + 1)).into_iter().map(|r| w[0] + h * r).chain([in_lo, in_hi]).filter(|&t| in_lo <= t && t <= in_hi) {
                            let u = (t - w[0]) / h;
                            let x = coeff.iter().rev().fold(0.0, |y, a| y * u + a).abs() + base;
                            keep(extreme, x, t);
                            keep(extreme, -x, t);
                        }
                    }
                }
                continue;
            }
            for (d, extreme) in (2..=4).zip(&mut peaks) {
                let coeff = Self::derived(&m, h, d);
                let roots = crossings(&Self::derived(&m, h, d + 1));
                for t in roots.into_iter().map(|r| w[0] + h * r).chain([lo, hi]).filter(|&t| lo <= t && t <= hi) {
                    let u = (t - w[0]) / h;
                    keep(extreme, coeff.iter().rev().fold(0.0, |y, a| y * u + a), t);
                }
            }
        }
        peaks.into_iter().flatten().map(|(_, t)| t).collect()
    }

    pub fn note(&self) -> String {
        if self.springs {
            format!(
                "the motion of each (simulate ...) coordinate and each spring's joint is an estimate, {EQUATIONS}; {SPRINGS_METHOD}; its relative and \
                 absolute tolerance {TOLERANCE:e} a step (a deviation's absolute {RESOLVE:e} of the largest deviation the springs have made so far \
                 at the parts they move, at least {DEVIATION:e} mm; a speed's by what it moves over the step), read between its steps by the \
                 quintic Hermite through each end's position, speed and acceleration; a following error is known either way to within its band, \
                 {UNRESOLVED} of a deviation's tolerance and {PER_STEP} more each step accepted (Radau IIA damps an \
                 undamped ringing near the tolerance by about 0.04 of them a step), and inside a step across a switch in what drives it \
                 (its command may jump, pulse or ramp there), read at the middle of the deviation's bounds over the step (its command's by \
                 interval evaluation over it, less its joint's own place), half their width more, its rates unknown there; a claim within \
                 it of its bound undecided; the band is \
                 measured against closed forms over up to 1000 periods (a 335 Hz ringing over 3 s, a 50 Hz one over 15 s), no bound: a run of \
                 more may pass it; {MASSES}"
            )
        } else {
            format!(
                "the motion of each (simulate ...) coordinate is an estimate, {EQUATIONS}; {INTEGRATOR}, its relative and absolute tolerance {TOLERANCE:e} a step (a \
                 speed's its position's times its own frequency, or, once stiff, by what it moves over the step), read between its steps by the \
                 quintic Hermite through each end's position, speed and acceleration; {MASSES}"
            )
        }
    }
}

const MASSES: &str = "the bodies' masses, centres and inertias as measured, the motion known to within what their measures' proven bounds \
    move it: each of a body's ten measured moments, alone at the far side of its bounds, moves the motion by its first-order sensitivity, \
    stepped beside it (the variational equations, by the exponential midpoint rule on its steps), and the band sums their sizes, a claim \
    within it of its bound not settled; first order, no bound: the motion is not linear in them";

#[cfg(test)]
mod tests {
    use super::Trajectory;

    fn straddling() -> Trajectory {
        let (a, b) = (-1e-9, 1e-20);
        Trajectory {
            t: vec![a, b],
            x: vec![vec![[0.0, 1.0, 0.0], [0.0; 3]], vec![[b - a, 1.0, 0.0], [1.0, 0.0, 0.0]]],
            displacement: vec![vec![b - a, 1.0]],
            across: vec![Some(vec![[[0.0, 1.0], [0.0, 0.0], [0.0, 0.0]]])],
            ns: 1,
            own: vec![1.0; 2],
            tensions: vec![Vec::new(); 2],
            scale: vec![0.0; 2],
            gyration: vec![1.0; 2],
            mass: Vec::new(),
            lost: None,
            springs: true,
            stopped: None,
            rejected: 0,
            evaluations: 0,
        }
    }

    #[test]
    fn a_moment_inside_a_switch_reads_its_bounds_however_its_share_rounds() {
        let traj = straddling();
        let t = 1e-20f64.next_down();
        assert_eq!((t - traj.t[0]) / (traj.t[1] - traj.t[0]), 1.0);
        assert_eq!(traj.at(1, t).unwrap()[0], 0.5);
        assert_eq!(traj.switch_band(1, t)[0], 0.5);
        let q = traj.at(0, t).unwrap()[0];
        assert!((q - 1e-9).abs() < 1e-15, "{q}");
        assert_eq!(traj.switch_band(0, t), [0.0; 5]);
        for (t, x) in [(1e-20, 1.0), (-1e-9, 0.0)] {
            let (at, band) = (traj.at(1, t).unwrap(), traj.switch_band(1, t));
            assert_eq!((at[0], &band[..3]), (x, &[0.0; 3][..]));
            assert_eq!(&at[3..], &[0.0; 2]);
            assert!(band[3] > 1e27 && band[4] > 1e36, "{band:?}");
        }
    }

    #[test]
    fn a_smooth_coordinates_jerk_across_anothers_switch_is_within_its_band() {
        let x = |t: f64| [t.powi(4), 4.0 * t.powi(3), 12.0 * t * t];
        let traj = Trajectory {
            t: vec![-1.0, 1.0],
            x: vec![vec![x(-1.0), [0.0; 3]], vec![x(1.0), [1.0, 0.0, 0.0]]],
            displacement: vec![vec![0.0, 1.0]],
            across: vec![Some(vec![[[0.0, 1.0], [0.0, 0.0], [0.0, 0.0]]])],
            ..straddling()
        };
        for t in [-0.75, 0.0, 0.5] {
            let (at, band) = (traj.at(0, t).unwrap(), traj.switch_band(0, t));
            assert!((at[0] - t.powi(4)).abs() < 1e-12 && (at[1] - 4.0 * t.powi(3)).abs() < 1e-12, "{at:?}");
            assert_eq!(&at[3..], &[0.0; 2]);
            assert!(band[3] >= (24.0 * t).abs() - 1e-9 && band[4] >= 24.0 - 1e-9, "at {t}: {band:?}");
        }
        assert!(traj.extremes(0, (-1.0, 1.0), 1).iter().any(|t| t.abs() < 1e-6));
    }

    #[test]
    fn a_switch_steps_start_reads_the_smooth_piece_before_it() {
        let h = 1e-9;
        let traj = Trajectory {
            t: vec![-1.0, 0.0, h],
            x: vec![vec![[0.0; 3]; 2], vec![[0.0; 3]; 2], vec![[0.0; 3], [1.0, 0.0, 0.0]]],
            displacement: vec![vec![0.0; 2], vec![0.0, 1.0]],
            across: vec![None, Some(vec![[[0.0, 1.0], [0.0, 0.0], [0.0, 0.0]]])],
            ..straddling()
        };
        assert_eq!(traj.at(1, 0.0).unwrap(), [0.0; 5]);
        assert_eq!(traj.switch_band(1, 0.0), [0.0; 5]);
        assert!(traj.switch_band(1, 0.5 * h)[3] > 1e27);
        let dpeaks = traj.derivative_peaks(1, (-1.0, h));
        assert!(dpeaks.iter().any(|&t| 0.0 < t && t < h && traj.switch_band(1, t)[3] > 1e27), "{dpeaks:?}");
        assert!(dpeaks.iter().any(|&t| 0.0 < t && t < h && traj.switch_band(1, t)[4] > 1e36), "{dpeaks:?}");
        let fresh = Trajectory { t: vec![0.0], x: vec![vec![[0.0; 3]; 2]], displacement: vec![], across: vec![], ..straddling() };
        assert_eq!(fresh.switch_band(0, 0.0), [0.0; 5]);
    }
}
