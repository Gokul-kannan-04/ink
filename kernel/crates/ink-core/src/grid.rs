use crate::V3;
use crate::interval::I;
use std::sync::Arc;

mod spline;

/// Immutable once made: answers on it are cached by the hash of its samples.
///
/// ```compile_fail
/// let mut g = ink_core::grid::GridData::new([0.0; 3], 1.0, [2; 3], vec![1.0; 8]);
/// g.values[0] = -1.0;
/// ```
pub struct GridData {
    origin: V3,
    h: f64,
    dims: [usize; 3],
    /// x-fastest.
    values: Vec<f32>,
    /// pyramid[k]: min/max over blocks of 2^(k+1) cells per axis.
    pyramid: Vec<([usize; 3], Vec<(f32, f32)>)>,
    source: Option<Arc<Source>>,
    samples: u128,
    holds: bool,
    cubic: bool,
}

pub fn index(q: [usize; 3], n: [usize; 3]) -> usize {
    (q[2] * n[1] + q[1]) * n[0] + q[0]
}

pub fn ijk(l: usize, n: [usize; 3]) -> [usize; 3] {
    [l % n[0], (l / n[0]) % n[1], l / (n[0] * n[1])]
}

#[derive(Clone, Debug, PartialEq)]
pub struct Source {
    pub what: String,
    pub at: String,
    pub kind: &'static str,
    pub res: f64,
    pub band: Option<Band>,
    /// An estimate, not a bound.
    pub measured: Option<(f64, usize)>,
    pub note: Option<String>,
    pub unit: &'static str,
    pub span: Option<(f64, f64)>,
    pub component: Option<(String, usize)>,
    pub undecided: Option<String>,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Band {
    /// Inside the grid box, |source - interpolant| <= err.
    pub err: f64,
    /// Beyond the box, if known: the source is 1-Lipschitz and at least `outside`
    /// plus the distance e to the box, so it lies between outside + e and
    /// interpolant(q) + err + e, q the clamped point.
    pub outside: Option<f64>,
}

impl Source {
    /// An L-Lipschitz d sampled exactly differs from its trilinear interpolant by at
    /// most L (sqrt 3 / 2) h: |I(p) - d(p)| <= L sum w_c |c - p|
    /// <= L sqrt(sum w_c |c - p|^2) (Jensen) = L h sqrt(sum_a t_a (1 - t_a)).
    pub fn interpolation_bound(h: f64, lipschitz: f64) -> f64 {
        crate::interval::mul_up(crate::interval::mul_up(h, lipschitz), 0.866_025_403_784_438_7_f64.next_up())
    }
}

impl std::fmt::Debug for GridData {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "GridData({:?} points, h {}, source {:?})", self.dims, self.h, self.source)
    }
}

impl GridData {
    pub fn new(origin: V3, h: f64, dims: [usize; 3], values: Vec<f32>) -> GridData {
        assert_eq!(values.len(), dims[0] * dims[1] * dims[2]);
        let mut fp = crate::graph::Fingerprint::default();
        fp.f64(h);
        origin.iter().for_each(|v| _ = fp.f64(*v));
        dims.iter().for_each(|v| _ = fp.word(*v as u64));
        fp.word(values.len() as u64);
        values.iter().for_each(|v| _ = fp.raw(&v.to_bits().to_le_bytes()));
        let mut g = GridData { origin, h, dims, values, pyramid: Vec::new(), source: None, samples: fp.value(), holds: false, cubic: false };
        g.build_pyramid();
        g
    }

    /// Numbers only: not the words describing the source, which clients add to
    /// answers.
    pub fn fingerprint(&self, fp: &mut crate::graph::Fingerprint) {
        fp.key(self.samples).word(self.holds as u64).word(self.source.is_some() as u64);
        if self.cubic {
            fp.str("cubic B-spline");
        }
        if let Some(s) = &self.source {
            let Source { what: _, at: _, kind, res, band, measured, note: _, unit: _, span: _, component: _, undecided } = &**s;
            fp.str(kind).f64(*res).str(&format!("{band:?} {measured:?} {undecided:?}"));
        }
    }

    pub fn origin(&self) -> V3 {
        self.origin
    }

    pub fn h(&self) -> f64 {
        self.h
    }

    pub fn dims(&self) -> [usize; 3] {
        self.dims
    }

    pub fn values(&self) -> &[f32] {
        &self.values
    }

    pub fn source(&self) -> Option<&Arc<Source>> {
        self.source.as_ref()
    }

    /// A quantity (a stress, a displacement) is no distance: grown by the distance,
    /// a displacement warped empty space into material.
    pub fn holding(mut self) -> GridData {
        self.holds = true;
        self
    }

    pub fn holds(&self) -> bool {
        self.holds
    }

    /// Coefficients outside the grid repeat the nearest end coefficient.
    pub fn cubic_bspline(mut self) -> GridData {
        self.cubic = true;
        self
    }

    pub fn is_cubic_bspline(&self) -> bool {
        self.cubic
    }

    /// The last level has at most 2 blocks per axis; none where the grid has at most
    /// 2 points per axis.
    pub fn pyramid(&self) -> &[([usize; 3], Vec<(f32, f32)>)] {
        &self.pyramid
    }

    pub fn with_source(mut self, source: Source) -> GridData {
        self.source = Some(Arc::new(source));
        self
    }

    fn at(&self, i: usize, j: usize, k: usize) -> f32 {
        self.values[index([i, j, k], self.dims)]
    }

    fn build_pyramid(&mut self) {
        let mut size = 2usize;
        while (0..3).any(|a| self.dims[a] > size) {
            let bd: [usize; 3] = std::array::from_fn(|a| (self.dims[a] - 1).div_ceil(size).max(1));
            let mut blocks = vec![(f32::INFINITY, f32::NEG_INFINITY); bd[0] * bd[1] * bd[2]];
            for bk in 0..bd[2] {
                for bj in 0..bd[1] {
                    for bi in 0..bd[0] {
                        let (mut lo, mut hi) = (f32::INFINITY, f32::NEG_INFINITY);
                        for k in bk * size..=((bk + 1) * size).min(self.dims[2] - 1) {
                            for j in bj * size..=((bj + 1) * size).min(self.dims[1] - 1) {
                                for i in bi * size..=((bi + 1) * size).min(self.dims[0] - 1) {
                                    let v = self.at(i, j, k);
                                    lo = lo.min(v);
                                    hi = hi.max(v);
                                }
                            }
                        }
                        blocks[index([bi, bj, bk], bd)] = (lo, hi);
                    }
                }
            }
            self.pyramid.push((bd, blocks));
            size *= 2;
        }
    }

    fn local(&self, v: f64, axis: usize) -> f64 {
        ((v - self.origin[axis]) / self.h).clamp(0.0, (self.dims[axis] - 1) as f64)
    }

    /// Each step rounded outward (an ulp after each correctly rounded subtraction
    /// and division), so they hold for the real coordinates and for the rounded u
    /// `component` computes.
    fn local_range(&self, x: I, axis: usize) -> (f64, f64) {
        let top = (self.dims[axis] - 1) as f64;
        let o = self.origin[axis];
        (((x.lo - o).next_down() / self.h).next_down().max(0.0), ((x.hi - o).next_up() / self.h).next_up().min(top))
    }

    pub fn may_clamp(&self, x: I, axis: usize) -> bool {
        let (u0, u1) = self.local_range(x, axis);
        u0 <= 0.0 || u1 >= (self.dims[axis] - 1) as f64
    }

    pub fn corners(&self) -> (V3, V3) {
        (self.origin, std::array::from_fn(|a| self.origin[a] + self.h * (self.dims[a] - 1) as f64))
    }

    /// The low three bits of `mask` each add a derivative along x, y, z; cubic grids
    /// use the next three for two more. A point on a cell face belongs to the cell
    /// above it (the last cell is closed).
    pub fn component(&self, p: V3, mask: u8) -> f64 {
        if self.cubic {
            return self.spline_component(std::array::from_fn(|a| self.local(p[a], a)), mask);
        }
        let mut idx = [0usize; 3];
        let mut t = [0.0; 3];
        for a in 0..3 {
            let u = self.local(p[a], a);
            let i = (u.floor() as usize).min(self.dims[a].saturating_sub(2));
            idx[a] = i;
            t[a] = u - i as f64;
        }
        let v = |di: usize, dj: usize, dk: usize| {
            let i = (idx[0] + di).min(self.dims[0] - 1);
            let j = (idx[1] + dj).min(self.dims[1] - 1);
            let k = (idx[2] + dk).min(self.dims[2] - 1);
            self.at(i, j, k) as f64
        };
        // The same forms and order as the GPU.
        let mut c: Vec<f64> = (0..8).map(|n| v(n & 1, (n >> 1) & 1, n >> 2)).collect();
        for a in 0..3 {
            c = c.chunks(2).map(|ab| if mask >> a & 1 == 1 { ab[1] - ab[0] } else { ab[0] + (ab[1] - ab[0]) * t[a] }).collect();
        }
        // Divided by h once per axis, as `per_h` bounds it (and the GPU computes it):
        // h^k itself can underflow or overflow where the quotient does not.
        (0..mask.count_ones()).fold(c[0], |v, _| v / self.h)
    }

    pub fn component_grad(&self, p: V3, mask: u8) -> (f64, V3) {
        if self.cubic {
            return self.spline_grad(std::array::from_fn(|a| self.local(p[a], a)), mask);
        }
        let g = std::array::from_fn(|a| self.derivative(mask, a).map_or(0.0, |m| self.component(p, m)));
        (self.component(p, mask), g)
    }

    pub fn derivative(&self, mask: u8, axis: usize) -> Option<u8> {
        let bit = 1 << axis;
        if mask & bit == 0 {
            Some(mask | bit)
        } else if self.cubic && mask & (bit << 3) == 0 {
            Some(mask ^ (bit | (bit << 3)))
        } else {
            None
        }
    }

    /// In a cell the component interpolates the cell's mixed differences along the
    /// mask's axes, so it lies between their min and max over the cells covered.
    pub fn component_bound(&self, b: [I; 3], mask: u8) -> I {
        if b.iter().any(|x| !x.is_finite()) {
            return I::ENTIRE;
        }
        if self.cubic {
            return self.spline_bound(b, mask);
        }
        // In each cell the component is multilinear in the axes it does not
        // differentiate, so its extremes over the box's part in that cell are at that
        // part's corners.
        if let Some(r) = self.corner_bound(b, mask) {
            return r;
        }
        if mask == 0 {
            return self.value_bound(b);
        }
        let range: [(usize, usize); 3] = std::array::from_fn(|a| {
            let n = self.dims[a];
            let (u0, u1) = self.local_range(b[a], a);
            if mask >> a & 1 == 1 {
                let last = n.saturating_sub(2);
                ((u0.floor().max(0.0) as usize).min(last), (u1.floor().max(0.0) as usize).min(last))
            } else {
                ((u0.floor().max(0.0) as usize).min(n - 1), (u1.ceil() as usize).min(n - 1))
            }
        });
        let count: usize = (0..3).map(|a| range[a].1 - range[a].0 + 1).product();
        if count > 1 << 20 {
            return I::ENTIRE;
        }
        let step: [usize; 3] = std::array::from_fn(|a| (mask >> a & 1) as usize);
        let (mut lo, mut hiv) = (f64::INFINITY, f64::NEG_INFINITY);
        // Cancellation can lose small terms entirely: allow a few ulps of the largest
        // corner.
        let mut big = 0.0f64;
        for k in range[2].0..=range[2].1 {
            for j in range[1].0..=range[1].1 {
                for i in range[0].0..=range[0].1 {
                    let mut d = 0.0;
                    for n in 0..8usize {
                        let o = [n & 1, (n >> 1) & 1, n >> 2];
                        if (0..3).any(|a| o[a] > step[a]) {
                            continue;
                        }
                        let sign = if (o[0] + o[1] + o[2]) % 2 == (step[0] + step[1] + step[2]) % 2 { 1.0 } else { -1.0 };
                        let c = self.at((i + o[0]).min(self.dims[0] - 1), (j + o[1]).min(self.dims[1] - 1), (k + o[2]).min(self.dims[2] - 1)) as f64;
                        big = big.max(c.abs());
                        d += sign * c;
                    }
                    lo = lo.min(d);
                    hiv = hiv.max(d);
                }
            }
        }
        // The samples are exact (f32); the f64 sums of up to 8 round. With B the
        // largest, the i-th partial sum is at most i B and rounds by at most
        // u 2^floor(log2(i B)), u = 2^-53: over i = 2..8 at most 28.5 u B (the worst B
        // is 4/3 of a power of 2), under the 32 u B allowed.
        let e = 16.0 * f64::EPSILON * big + f64::from_bits(1);
        self.per_h(I::new(lo - e, hiv + e), mask.count_ones())
    }

    fn corner_bound(&self, b: [I; 3], mask: u8) -> Option<I> {
        let n = self.dims;
        let mut cells = [(0usize, 0usize); 3];
        let mut u = [(0.0f64, 0.0f64); 3];
        for a in 0..3 {
            let last = n[a].saturating_sub(2);
            let (u0, u1) = self.local_range(b[a], a);
            u[a] = (u0, u1);
            cells[a] = ((u0.floor().max(0.0) as usize).min(last), (u1.floor().max(0.0) as usize).min(last));
        }
        if (0..3).map(|a| cells[a].1 - cells[a].0 + 1).product::<usize>() > 512 {
            return None;
        }
        let (mut lo, mut hiv, mut big) = (f64::INFINITY, f64::NEG_INFINITY, 0.0f64);
        for k in cells[2].0..=cells[2].1 {
            for j in cells[1].0..=cells[1].1 {
                for i in cells[0].0..=cells[0].1 {
                    let c = [i, j, k];
                    let corner = |di: usize, dj: usize, dk: usize| self.at((i + di).min(n[0] - 1), (j + dj).min(n[1] - 1), (k + dk).min(n[2] - 1)) as f64;
                    let vals: Vec<f64> = (0..8).map(|m| corner(m & 1, (m >> 1) & 1, m >> 2)).collect();
                    big = vals.iter().fold(big, |acc, v| acc.max(v.abs()));
                    let t: [(f64, f64); 3] = std::array::from_fn(|a| ((u[a].0 - c[a] as f64).clamp(0.0, 1.0), (u[a].1 - c[a] as f64).clamp(0.0, 1.0)));
                    for m in 0..8usize {
                        let p: [f64; 3] = std::array::from_fn(|a| if m >> a & 1 == 1 { t[a].1 } else { t[a].0 });
                        let mut r = vals.clone();
                        for a in 0..3 {
                            r = r.chunks(2).map(|ab| if mask >> a & 1 == 1 { ab[1] - ab[0] } else { ab[0] + (ab[1] - ab[0]) * p[a] }).collect();
                        }
                        lo = lo.min(r[0]);
                        hiv = hiv.max(r[0]);
                    }
                }
            }
        }
        // With u = 2^-53, a difference of values within E of exact and at most M
        // carries 2 E and rounds by 2 u M; a lerp carries E and rounds by 5 u M. Over
        // three axes from E = 0, M = B: at most 28 u B, under the 64 u B allowed.
        // Subnormal products round by half the least subnormal, far below that.
        let e = 32.0 * f64::EPSILON * big + f64::from_bits(1);
        Some(self.per_h(I::new(lo - e, hiv + e), mask.count_ones()))
    }

    /// h^k itself can underflow to 0 or overflow where the quotient does not, and an
    /// end that overflows stays a finite bound on its side.
    fn per_h(&self, r: I, order: u32) -> I {
        let mut r = crate::interval::widen(r, 2);
        for _ in 0..order {
            r = crate::interval::widen(I::new(r.lo / self.h, r.hi / self.h), 1);
        }
        r
    }

    /// An end whose rounding could reach a face counts as crossing it: a coordinate a
    /// hair below the face can round onto it.
    pub fn crosses_face(&self, b: I, axis: usize) -> bool {
        if !b.is_finite() {
            return true;
        }
        let (u0, u1) = self.local_range(b, axis);
        let cell = |u: f64| (u.floor() as usize).min(self.dims[axis].saturating_sub(2));
        cell(u0) != cell(u1)
    }

    /// No exterior distance: the graph adds that (`Graph::grid`).
    fn value_bound(&self, b: [I; 3]) -> I {
        let range: [(usize, usize); 3] = std::array::from_fn(|a| {
            let (u0, u1) = self.local_range(b[a], a);
            ((u0.floor() as usize).min(self.dims[a] - 1), (u1.ceil() as usize).min(self.dims[a] - 1))
        });
        let (lo, hi) = self.sample_bounds(range);
        // Three lerps of exact f32 samples in f64 round by at most 28 u B
        // (`corner_bound`'s reckoning), within the 64 u B allowed.
        let big = lo.abs().max(hi.abs());
        let e = 32.0 * f64::EPSILON * big + f64::from_bits(1);
        crate::interval::widen(I::new(lo - e, hi + e), 1)
    }

    fn sample_bounds(&self, range: [(usize, usize); 3]) -> (f64, f64) {
        let span = (0..3).map(|a| range[a].1 - range[a].0 + 1).max().unwrap();
        let (mut lo, mut hiv) = (f32::INFINITY, f32::NEG_INFINITY);
        // The finest pyramid level whose blocks cover the range in at most ~8 per axis.
        if span > 4 && !self.pyramid.is_empty() {
            let mut k = 0;
            while k + 1 < self.pyramid.len() && span / (2usize << k) > 8 {
                k += 1;
            }
            let size = 2usize << k;
            let (bd, blocks) = &self.pyramid[k];
            let br: [(usize, usize); 3] = std::array::from_fn(|a| ((range[a].0 / size).min(bd[a] - 1), (range[a].1 / size).min(bd[a] - 1)));
            for bk in br[2].0..=br[2].1 {
                for bj in br[1].0..=br[1].1 {
                    for bi in br[0].0..=br[0].1 {
                        let (a, c) = blocks[index([bi, bj, bk], *bd)];
                        lo = lo.min(a);
                        hiv = hiv.max(c);
                    }
                }
            }
        } else {
            for k in range[2].0..=range[2].1 {
                for j in range[1].0..=range[1].1 {
                    for i in range[0].0..=range[0].1 {
                        let v = self.at(i, j, k);
                        lo = lo.min(v);
                        hiv = hiv.max(v);
                    }
                }
            }
        }
        (lo as f64, hiv as f64)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::eval::{Ctx, eval_dual, eval_grads, eval_interval, eval_interval_grad, eval_point};
    use crate::graph::{Graph, Var};
    use crate::tape::Tape;
    use std::sync::Arc;

    // The specification, written independently of `component`.
    fn spec(g: &GridData, p: V3, mask: u8) -> f64 {
        let mut cell = [0usize; 3];
        let mut t = [0.0; 3];
        for a in 0..3 {
            let top = (g.dims[a] - 1) as f64;
            let u = ((p[a] - g.origin[a]) / g.h).clamp(0.0, top);
            cell[a] = (u.floor() as usize).min(g.dims[a].saturating_sub(2));
            t[a] = u - cell[a] as f64;
        }
        let mut sum = 0.0;
        for n in 0..8usize {
            let o = [n & 1, (n >> 1) & 1, n >> 2];
            let w: f64 = (0..3)
                .map(|a| match (mask >> a & 1 == 1, o[a]) {
                    (true, 0) => -1.0 / g.h,
                    (true, _) => 1.0 / g.h,
                    (false, 0) => 1.0 - t[a],
                    (false, _) => t[a],
                })
                .product();
            let i: [usize; 3] = std::array::from_fn(|a| (cell[a] + o[a]).min(g.dims[a] - 1));
            sum += w * g.at(i[0], i[1], i[2]) as f64;
        }
        sum
    }

    // On a grid-box face the gradient is half the interpolant's slope (the clamp's
    // min/max tie) and none of the distance's.
    fn spec_field(g: &GridData, p: V3) -> (f64, V3) {
        let (lo, hi) = g.corners();
        let q: V3 = std::array::from_fn(|a| p[a].clamp(lo[a], hi[a]));
        let dist = (0..3).map(|a| (p[a] - q[a]).powi(2)).sum::<f64>().sqrt();
        let grad = std::array::from_fn(|a| {
            if p[a] < lo[a] || p[a] > hi[a] {
                (p[a] - q[a]) / dist
            } else if p[a] == lo[a] || p[a] == hi[a] {
                0.5 * spec(g, q, 1 << a)
            } else {
                spec(g, q, 1 << a)
            }
        });
        (spec(g, q, 0) + dist, grad)
    }

    fn grid() -> GridData {
        let dims = [4, 3, 3];
        let values = (0..36)
            .map(|n| {
                let (i, j, k) = (n % 4, (n / 4) % 3, n / 12);
                ((i * 7 + j * 13 + k * 5) % 11) as f32 * 0.375 - 2.0 + (i * j * k) as f32 * 0.25
            })
            .collect();
        GridData::new([-1.0, 0.5, 2.0], 0.5, dims, values)
    }

    fn coords(n: usize) -> Vec<f64> {
        let top = (n - 1) as f64;
        let hair = 2f64.powi(-20);
        let mut u = vec![-1.25, 0.0, 0.3, top - 0.4, top, top + 0.75];
        for k in 1..n - 1 {
            u.extend([k as f64 - hair, k as f64, k as f64 + hair]);
        }
        u
    }

    fn points(g: &GridData) -> Vec<V3> {
        let u: [Vec<f64>; 3] = std::array::from_fn(|a| coords(g.dims[a]));
        let mut pts = Vec::new();
        for &uz in &u[2] {
            for &uy in &u[1] {
                for &ux in &u[0] {
                    let uu = [ux, uy, uz];
                    pts.push(std::array::from_fn(|a| g.origin[a] + uu[a] * g.h));
                }
            }
        }
        pts
    }

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= 1e-12 * (1.0 + b.abs())
    }

    fn field_tape(data: &Arc<GridData>) -> (Graph, u32) {
        let mut g = Graph::new();
        let xyz = [Var::X, Var::Y, Var::Z].map(|v| g.var(v));
        let f = g.grid(data.clone(), xyz);
        (g, f)
    }

    const CTX: Ctx = Ctx::new(0.0, Vec::new());

    #[test]
    fn components_match_the_specification_everywhere() {
        let g = grid();
        for p in points(&g) {
            for mask in 0..8u8 {
                let (v, d) = g.component_grad(p, mask);
                assert!(close(v, spec(&g, p, mask)), "mask {mask} at {p:?}: {v} vs {}", spec(&g, p, mask));
                for a in 0..3 {
                    let want = if mask >> a & 1 == 1 { 0.0 } else { spec(&g, p, mask | 1 << a) };
                    assert!(close(d[a], want), "mask {mask} d{a} at {p:?}: {} vs {want}", d[a]);
                }
            }
        }
    }

    #[test]
    fn the_graph_continues_the_field_as_specified() {
        let data = Arc::new(grid());
        let (mut g, f) = field_tape(&data);
        let d = [Var::X, Var::Y, Var::Z].map(|v| g.diff(f, v));
        let dxy = g.diff(d[0], Var::Y);
        let tape = Tape::new(&g, f);
        let dt = d.map(|n| Tape::new(&g, n));
        let dxy = Tape::new(&g, dxy);
        let pts = points(&data);
        let grads = eval_grads(&tape, &CTX, &pts);
        for (p, gr) in pts.iter().zip(&grads) {
            let (v, want) = spec_field(&data, *p);
            let dual = eval_dual(&tape, &CTX, *p);
            assert!(close(eval_point(&tape, &CTX, *p), v) && close(gr[0], v) && close(dual[0], v), "value at {p:?}");
            for a in 0..3 {
                let sym = eval_point(&dt[a], &CTX, *p);
                assert!(close(gr[1 + a], want[a]), "grads d{a} at {p:?}: {} vs {}", gr[1 + a], want[a]);
                assert!(close(dual[1 + a], want[a]), "dual d{a} at {p:?}: {} vs {}", dual[1 + a], want[a]);
                assert!(close(sym, want[a]), "symbolic d{a} at {p:?}: {sym} vs {}", want[a]);
            }
            let (lo, hi) = data.corners();
            if (0..3).all(|a| lo[a] < p[a] && p[a] < hi[a]) {
                assert!(close(eval_point(&dxy, &CTX, *p), spec(&data, *p, 3)), "d2/dxdy at {p:?}");
            }
        }
    }

    #[test]
    fn tiny_boxes_across_faces_bound_both_sides() {
        let data = Arc::new(grid());
        let (g, f) = field_tape(&data);
        let tape = Tape::new(&g, f);
        let delta = data.h * 2f64.powi(-30);
        for p in points(&data) {
            let b = p.map(|v| I::new(v - delta, v + delta));
            let corners: Vec<V3> = (0..8).map(|n| std::array::from_fn(|a| if n >> a & 1 == 1 { b[a].hi } else { b[a].lo })).collect();
            for mask in 0..8u8 {
                let r = data.component_bound(b, mask);
                for c in &corners {
                    assert!(r.contains(spec(&data, *c, mask)), "mask {mask} over {b:?}: {r:?} misses {}", spec(&data, *c, mask));
                }
            }
            let v = eval_interval(&tape, &CTX, b, None);
            let gb = eval_interval_grad(&tape, &CTX, b);
            for c in corners.iter().chain([&p]) {
                let (val, grad) = spec_field(&data, *c);
                assert!(v.contains(val) && gb.v.contains(val), "value over {b:?}: {v:?} {:?} miss {val}", gb.v);
                for a in 0..3 {
                    assert!(gb.d[a].contains(grad[a]), "d{a} over {b:?}: {:?} misses {}", gb.d[a], grad[a]);
                }
            }
        }
    }

    #[test]
    fn raw_bounds_count_no_exterior_distance() {
        let n = 24;
        let values = (0..n * n * n).map(|i| ((i * 37 % 101) as f32 - 50.0) * 0.1).collect();
        let data = Arc::new(GridData::new([0.0; 3], 1.0, [n; 3], values));
        let (lo_s, hi_s) = data.values.iter().fold((f64::MAX, f64::MIN), |(l, h), v| (l.min(*v as f64), h.max(*v as f64)));
        let top = (n - 1) as f64;
        let b = [I::new(top + 5.0, top + 10.0), I::new(0.0, top), I::new(0.0, top)];
        assert!(data.corner_bound(b, 0).is_none(), "the box must take the pyramid path");
        let r = data.component_bound(b, 0);
        assert!(r.lo <= lo_s && r.hi >= hi_s && r.lo > lo_s - 1e-3 && r.hi < hi_s + 1e-3, "{r:?} vs [{lo_s}, {hi_s}]");
        let (g, f) = field_tape(&data);
        let v = eval_interval(&Tape::new(&g, f), &CTX, b, None);
        assert!(v.lo <= lo_s + 5.0 && v.lo > lo_s + 5.0 - 1e-3 && v.hi >= hi_s + 10.0, "{v:?}");
    }
}
