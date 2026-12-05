//! A cell holding two materials across a face, as their laminate: strain along the face and traction
//! across it are shared, so it is stiff in series across the face and in parallel along it.

use ink_core::V3;

#[derive(Clone, Debug, serde::Serialize, serde::Deserialize)]
pub struct Laminate {
    /// Unit normal out of material `a`, in cell coordinates.
    pub n: V3,
    /// The face's plane `n . xi = d`, `a` below; None where the cell holds a layer.
    pub d: Option<f64>,
    pub fa: f64,
    pub a: (f64, f64),
    pub b: (f64, f64),
    #[serde(default)]
    pub yields: Option<[f64; 2]>,
}

type Mat = Vec<f64>;

fn mul(a: &[f64], b: &[f64], n: usize, k: usize, m: usize) -> Mat {
    let mut out = vec![0.0; n * m];
    for i in 0..n {
        for q in 0..k {
            let v = a[i * k + q];
            if v != 0.0 {
                for j in 0..m {
                    out[i * m + j] += v * b[q * m + j];
                }
            }
        }
    }
    out
}

fn transpose(a: &[f64], n: usize, m: usize) -> Mat {
    let mut out = vec![0.0; n * m];
    for i in 0..n {
        for j in 0..m {
            out[j * n + i] = a[i * m + j];
        }
    }
    out
}

fn solve(a: &[f64], b: &[f64], n: usize, m: usize) -> Mat {
    let mut a = a.to_vec();
    let mut b = b.to_vec();
    for c in 0..n {
        let p = (c..n).max_by(|&x, &y| a[x * n + c].abs().total_cmp(&a[y * n + c].abs())).unwrap_or(c);
        for j in 0..n {
            a.swap(c * n + j, p * n + j);
        }
        for j in 0..m {
            b.swap(c * m + j, p * m + j);
        }
        let piv = a[c * n + c];
        if piv == 0.0 {
            continue;
        }
        for r in 0..n {
            if r != c {
                let f = a[r * n + c] / piv;
                if f != 0.0 {
                    for j in 0..n {
                        a[r * n + j] -= f * a[c * n + j];
                    }
                    for j in 0..m {
                        b[r * m + j] -= f * b[c * m + j];
                    }
                }
            }
        }
    }
    for r in 0..n {
        let piv = a[r * n + r];
        for j in 0..m {
            b[r * m + j] = if piv != 0.0 { b[r * m + j] / piv } else { 0.0 };
        }
    }
    b
}

impl Laminate {
    fn nv(elastic: bool) -> usize {
        if elastic { 6 } else { 3 }
    }

    fn stiffness(elastic: bool, (c, nu): (f64, f64)) -> Mat {
        if elastic { crate::element::d_matrix(nu).iter().flatten().map(|v| c * v).collect() } else { (0..9usize).map(|i| if i.is_multiple_of(4) { c } else { 0.0 }).collect() }
    }

    fn jump(&self, elastic: bool) -> (Mat, usize) {
        let n = self.n;
        if elastic {
            #[rustfmt::skip]
            let s = vec![
                n[0], 0.0, 0.0,
                0.0, n[1], 0.0,
                0.0, 0.0, n[2],
                n[1], n[0], 0.0,
                0.0, n[2], n[1],
                n[2], 0.0, n[0],
            ];
            (s, 3)
        } else {
            (n.to_vec(), 1)
        }
    }

    /// D_a A_a and D_b A_b: eps_a = eps + fb S c, eps_b = eps - fa S c, the jump c making the traction
    /// across the face one: S^T (fb D_a + fa D_b) S c = S^T (D_b - D_a) eps.
    fn localized_stiffness(&self, elastic: bool) -> [Mat; 2] {
        let nv = Self::nv(elastic);
        let (s, nc) = self.jump(elastic);
        let (da, db) = (Self::stiffness(elastic, self.a), Self::stiffness(elastic, self.b));
        let (fa, fb) = (self.fa, 1.0 - self.fa);
        let st = transpose(&s, nv, nc);
        let mix: Mat = da.iter().zip(&db).map(|(a, b)| fb * a + fa * b).collect();
        let m = mul(&mul(&st, &mix, nc, nv, nv), &s, nc, nv, nc);
        let diff: Mat = db.iter().zip(&da).map(|(b, a)| b - a).collect();
        let c = solve(&m, &mul(&st, &diff, nc, nv, nv), nc, nv);
        let sc = mul(&s, &c, nv, nc, nv);
        let eye = |i: usize| if i.is_multiple_of(nv + 1) { 1.0 } else { 0.0 };
        let aa: Mat = (0..nv * nv).map(|i| eye(i) + fb * sc[i]).collect();
        let ab: Mat = (0..nv * nv).map(|i| eye(i) - fa * sc[i]).collect();
        [mul(&da, &aa, nv, nv, nv), mul(&db, &ab, nv, nv, nv)]
    }

    pub fn effective(&self, elastic: bool) -> Mat {
        let nv = Self::nv(elastic);
        let [ka, kb] = self.localized_stiffness(elastic);
        let k: Mat = ka.iter().zip(&kb).map(|(a, b)| self.fa * a + (1.0 - self.fa) * b).collect();
        (0..nv * nv).map(|i| 0.5 * (k[i] + k[(i % nv) * nv + i / nv])).collect()
    }

    pub fn effective6(&self) -> [[f64; 6]; 6] {
        let k = self.effective(true);
        std::array::from_fn(|i| std::array::from_fn(|j| k[i * 6 + j]))
    }

    pub fn stresses(&self, elastic: bool, e: &[f64]) -> [[f64; 6]; 2] {
        let nv = Self::nv(elastic);
        let sign = if elastic { 1.0 } else { -1.0 };
        self.localized_stiffness(elastic).map(|k| std::array::from_fn(|r| if r < nv { sign * (0..nv).map(|q| k[r * nv + q] * e[q]).sum::<f64>() } else { 0.0 }))
    }

    pub fn at(&self, xi: V3) -> (bool, bool) {
        match self.d {
            Some(d) => {
                let below = self.n[0] * xi[0] + self.n[1] * xi[1] + self.n[2] * xi[2] < d;
                (below, !below)
            }
            None => (true, true),
        }
    }

    pub fn is_a(&self, k: (f64, f64), same: &dyn Fn(f64, f64) -> bool) -> bool {
        same(k.0, self.a.0) && same(k.1, self.a.1)
    }

    pub fn mean(&self) -> (f64, f64) {
        (self.fa * self.a.0 + (1.0 - self.fa) * self.b.0, self.fa * self.a.1 + (1.0 - self.fa) * self.b.1)
    }
}

pub const ALONG: [f64; 17] = {
    let mut t = [0.0; 17];
    let mut i = 0;
    while i < 17 {
        t[i] = -1.0 + i as f64 / 8.0;
        i += 1;
    }
    t[0] += 1e-6;
    t[16] -= 1e-6;
    t
};

const BISECT: usize = 40;

/// A cell's two materials as a laminate (`key` None in air, which never forms an interface); None where it
/// holds one material or more than two. The normal is the plane fitted through single-face line crossings.
pub fn measure(key: &dyn Fn(&[V3]) -> Vec<Option<(f64, f64)>>, same: &dyn Fn(f64, f64) -> bool, weight: &[f64], sample_key: Option<&[Option<(f64, f64)>]>) -> Option<Laminate> {
    #[derive(Clone, Copy, PartialEq, Eq)]
    enum Phase {
        Air,
        A,
        B,
    }
    #[derive(Clone, Copy)]
    struct Bracket {
        j: usize,
        si: usize,
        lo: f64,
        hi: f64,
        p_lo: Phase,
        p_hi: Phase,
        splits: u8,
    }

    let lateral = |j: usize| -0.75 + 0.5 * j as f64;
    let point = |a: usize, j: usize, t: f64| -> V3 {
        let (u, v) = ((a + 1) % 3, (a + 2) % 3);
        let mut p = [0.0; 3];
        p[a] = t;
        p[u] = lateral(j % 4);
        p[v] = lateral(j / 4);
        p
    };
    let pts: Vec<V3> = (0..3).flat_map(|a| (0..16).flat_map(move |j| ALONG.iter().map(move |&t| point(a, j, t)))).collect();
    let keys = key(&pts);
    let eq = |p: (f64, f64), q: (f64, f64)| same(p.0, q.0) && same(p.1, q.1);
    let mut materials: Vec<(f64, f64)> = Vec::new();
    let mut push_mat = |k: (f64, f64)| -> bool {
        if !materials.iter().any(|&m| eq(m, k)) {
            materials.push(k);
        }
        materials.len() <= 2
    };
    for k in keys.iter().flatten() {
        if !push_mat(*k) {
            return None;
        }
    }
    if let Some(sk) = sample_key {
        for (&k, &w) in sk.iter().zip(weight) {
            if w > 0.0
                && let Some(k) = k
                && !push_mat(k)
            {
                return None;
            }
        }
    }
    let [ma, mb] = materials[..] else { return None };
    let classify = |k: Option<(f64, f64)>| -> Option<Phase> {
        match k {
            None => Some(Phase::Air),
            Some(v) if eq(v, ma) => Some(Phase::A),
            Some(v) if eq(v, mb) => Some(Phase::B),
            Some(_) => None,
        }
    };
    let phase_at = |a: usize, j: usize, i: usize| classify(keys[(a * 16 + j) * ALONG.len() + i]).expect("initial keys classified");
    let crosses = |a: usize, j: usize, i: usize| matches!((phase_at(a, j, i - 1), phase_at(a, j, i)), (Phase::A, Phase::B) | (Phase::B, Phase::A));
    let crossings = |a: usize| (0..16).filter(|&j| (1..ALONG.len()).any(|i| crosses(a, j, i))).count();
    let mut axes = [0usize, 1, 2];
    axes.sort_by_key(|&a| (std::cmp::Reverse(crossings(a)), a));

    let add_seg = |si: usize, len: f64, p: Phase, solid_len: &mut [f64; 64], a_len: &mut [f64; 64]| {
        if p != Phase::Air {
            solid_len[si] += len;
        }
        if p == Phase::A {
            a_len[si] += len;
        }
    };
    for axis in axes {
        if crossings(axis) == 0 {
            break;
        }
        let sample_idx = |j: usize, k: usize| -> usize {
            let mut idx = [0usize; 3];
            idx[axis] = k;
            idx[(axis + 1) % 3] = j % 4;
            idx[(axis + 2) % 3] = j / 4;
            idx[0] + 4 * idx[1] + 16 * idx[2]
        };
        let mut solid_len = [0.0f64; 64];
        let mut a_len = [0.0f64; 64];
        let mut brackets: Vec<Bracket> = Vec::new();
        for j in 0..16 {
            for seg in 0..16 {
                let si = sample_idx(j, seg / 4);
                let t0 = -1.0 + 0.125 * seg as f64;
                let t1 = -1.0 + 0.125 * (seg + 1) as f64;
                let (p0, p1) = (phase_at(axis, j, seg), phase_at(axis, j, seg + 1));
                if p0 == p1 {
                    add_seg(si, t1 - t0, p0, &mut solid_len, &mut a_len);
                } else {
                    if seg == 0 {
                        add_seg(si, ALONG[0] - t0, p0, &mut solid_len, &mut a_len);
                    }
                    if seg == 15 {
                        add_seg(si, t1 - ALONG[16], p1, &mut solid_len, &mut a_len);
                    }
                    brackets.push(Bracket { j, si, lo: ALONG[seg], hi: ALONG[seg + 1], p_lo: p0, p_hi: p1, splits: 0 });
                }
            }
        }
        for _ in 0..BISECT {
            if brackets.is_empty() {
                break;
            }
            let mids: Vec<V3> = brackets.iter().map(|b| point(axis, b.j, 0.5 * (b.lo + b.hi))).collect();
            let ks = key(&mids);
            let mut next = Vec::with_capacity(brackets.len());
            for (b, k) in brackets.into_iter().zip(ks) {
                let pm = classify(k)?;
                let mid = 0.5 * (b.lo + b.hi);
                if pm == b.p_lo {
                    add_seg(b.si, mid - b.lo, b.p_lo, &mut solid_len, &mut a_len);
                    next.push(Bracket { lo: mid, ..b });
                } else if pm == b.p_hi {
                    add_seg(b.si, b.hi - mid, b.p_hi, &mut solid_len, &mut a_len);
                    next.push(Bracket { hi: mid, ..b });
                } else if b.splits < 2 {
                    next.push(Bracket { hi: mid, p_hi: pm, splits: b.splits + 1, ..b });
                    next.push(Bracket { lo: mid, p_lo: pm, splits: b.splits + 1, ..b });
                } else {
                    return None;
                }
            }
            brackets = next;
        }
        let mut line_cuts: [Vec<(f64, bool)>; 16] = std::array::from_fn(|_| Vec::new());
        for b in &brackets {
            let half = 0.5 * (b.hi - b.lo);
            add_seg(b.si, half, b.p_lo, &mut solid_len, &mut a_len);
            add_seg(b.si, half, b.p_hi, &mut solid_len, &mut a_len);
            match (b.p_lo, b.p_hi) {
                (Phase::A, Phase::B) => line_cuts[b.j].push((0.5 * (b.lo + b.hi), true)),
                (Phase::B, Phase::A) => line_cuts[b.j].push((0.5 * (b.lo + b.hi), false)),
                _ => {}
            }
        }
        let mut faces: Vec<(f64, f64, f64)> = Vec::new();
        let mut layered = false;
        let mut votes_ab: usize = 0;
        let mut votes_ba: usize = 0;
        let mut first_low_is_a: Option<bool> = None;
        for (j, cuts) in line_cuts.iter().enumerate() {
            if let Some(cut) = cuts.first() {
                first_low_is_a.get_or_insert(cut.1);
            }
            if cuts.len() > 1 {
                layered = true;
            } else if cuts.len() == 1 {
                faces.push((lateral(j % 4), lateral(j / 4), cuts[0].0));
                if cuts[0].1 {
                    votes_ab += 1;
                } else {
                    votes_ba += 1;
                }
            }
        }
        let Some(first_low_is_a) = first_low_is_a else { continue };
        if votes_ab > 0 && votes_ba > 0 {
            return None;
        }
        let (mut num, mut total) = (0.0, 0.0);
        for si in 0..64 {
            let w = weight[si];
            if w <= 0.0 {
                continue;
            }
            if solid_len[si] > 0.0 {
                num += w * (a_len[si] / solid_len[si]);
                total += w;
            } else if let Some(Some(k)) = sample_key.map(|sk| sk[si]) {
                if eq(k, ma) {
                    num += w;
                }
                total += w;
            } else {
                return None;
            }
        }
        if total <= 0.0 {
            return None;
        }
        let fa = (num / total).clamp(0.0, 1.0);
        if fa <= 0.0 || fa >= 1.0 {
            return None;
        }
        // n[axis] > 0 by construction: increasing t moves along +n.
        let mut n = [0.0; 3];
        n[axis] = 1.0;
        let mut d = faces.iter().map(|f| f.2).sum::<f64>() / faces.len().max(1) as f64;
        if faces.len() >= 3 {
            let (mut ata, mut atb) = ([0.0; 9], [0.0; 3]);
            for &(u, v, t) in &faces {
                let r = [1.0, u, v];
                for p in 0..3 {
                    for q in 0..3 {
                        ata[p * 3 + q] += r[p] * r[q];
                    }
                    atb[p] += r[p] * t;
                }
            }
            let det = crate::element::m3_det(&[[ata[0], ata[1], ata[2]], [ata[3], ata[4], ata[5]], [ata[6], ata[7], ata[8]]]);
            if det.abs() > 1e-9 {
                let c = solve(&ata, &atb, 3, 1);
                let mut m = [0.0; 3];
                m[axis] = 1.0;
                m[(axis + 1) % 3] = -c[1];
                m[(axis + 2) % 3] = -c[2];
                let len = (m[0] * m[0] + m[1] * m[1] + m[2] * m[2]).sqrt();
                n = m.map(|v| v / len);
                d = c[0] / len;
            }
        }
        let below_is_a = if votes_ab + votes_ba > 0 { votes_ab > 0 } else { first_low_is_a };
        if !below_is_a {
            n = n.map(|v| -v);
            d = -d;
        }
        return Some(Laminate { n, d: (!layered && !faces.is_empty()).then_some(d), fa, a: ma, b: mb, yields: None });
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;

    fn lam(n: V3, fa: f64, a: (f64, f64), b: (f64, f64)) -> Laminate {
        Laminate { n, d: Some(0.0), fa, a, b, yields: None }
    }

    #[test]
    fn a_laminate_is_its_layers_in_series_across_and_in_parallel_along() {
        let l = lam([1.0, 0.0, 0.0], 0.3, (2000.0, 0.0), (200000.0, 0.0));
        let k = l.effective(true);
        // nu 0: across the face 1 / (fa / Ea + fb / Eb); along it fa Ea + fb Eb.
        let series = 1.0 / (0.3 / 2000.0 + 0.7 / 200000.0);
        let parallel = 0.3 * 2000.0 + 0.7 * 200000.0;
        assert!((k[0] / series - 1.0).abs() < 1e-12, "{}", k[0]);
        assert!((k[7] / parallel - 1.0).abs() < 1e-12, "{}", k[7]);
        assert!((k[3 * 6 + 3] / (0.5 * series) - 1.0).abs() < 1e-12 && (k[4 * 6 + 4] / (0.5 * parallel) - 1.0).abs() < 1e-12);
        let s = l.stresses(true, &[1e-3, 1e-3, 0.0, 0.0, 0.0, 0.0]);
        assert!((s[0][0] - s[1][0]).abs() < 1e-9 * s[0][0].abs() && (s[0][1] - 2.0).abs() < 1e-9 && (s[1][1] - 200.0).abs() < 1e-9, "{s:?}");
        let h = l.effective(false);
        assert!((h[0] / series - 1.0).abs() < 1e-12 && (h[4] / parallel - 1.0).abs() < 1e-12);
        let r = 0.5f64.sqrt();
        let t = lam([r, r, 0.0], 0.3, (2000.0, 0.25), (200000.0, 0.35)).effective(false);
        let nn = (0..3).map(|i| (0..3).map(|j| [r, r, 0.0][i] * t[i * 3 + j] * [r, r, 0.0][j]).sum::<f64>()).sum::<f64>();
        assert!((nn / series - 1.0).abs() < 1e-12, "{nn}");
    }

    #[test]
    fn with_poisson_s_ratio_the_layers_share_the_traction_and_the_strain_along_the_face() {
        let (fa, a, b) = (0.3, (2000.0, 0.25), (200000.0, 0.35));
        let l = lam([1.0, 0.0, 0.0], fa, a, b);
        let e = [1e-3, -2e-4, 3e-4, 5e-4, -1e-4, 2e-4];
        let [sa, sb] = l.stresses(true, &e);
        let strain = |m: (f64, f64), s: &[f64; 6]| solve(&Laminate::stiffness(true, m), s, 6, 1);
        let (ea, eb) = (strain(a, &sa), strain(b, &sb));
        let scale = sa.iter().chain(&sb).fold(0.0f64, |m, v| m.max(v.abs()));
        for i in [0, 3, 5] {
            assert!((sa[i] - sb[i]).abs() < 1e-12 * scale, "traction {i}: {sa:?} {sb:?}");
        }
        for i in [1, 2, 4] {
            assert!((ea[i] - e[i]).abs() < 1e-12 && (eb[i] - e[i]).abs() < 1e-12, "along {i}: {ea:?} {eb:?}");
        }
        let k = l.effective(true);
        for i in 0..6 {
            assert!((fa * ea[i] + (1.0 - fa) * eb[i] - e[i]).abs() < 1e-12, "mean strain {i}");
            let ke: f64 = (0..6).map(|j| k[i * 6 + j] * e[j]).sum();
            assert!((fa * sa[i] + (1.0 - fa) * sb[i] - ke).abs() < 1e-9 * scale, "mean stress {i}: {ke}");
        }
        assert!(k[1].abs() > 1.0 && sa[1] != sb[1]);
    }

    #[test]
    fn a_face_s_share_and_normal_are_measured_off_the_samples() {
        let same = |a: f64, b: f64| (a - b).abs() <= 1e-9 * a.abs().max(b.abs());
        let (n, d) = ([0.2f64, -0.1, 1.0], 0.13);
        let len = (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt();
        let key = |p: &[V3]| p.iter().map(|p| Some(if n[0] * p[0] + n[1] * p[1] + n[2] * p[2] < d { (5.0, 0.3) } else { (7.0, 0.3) })).collect();
        let l = measure(&key, &same, &[1.0; 64], None).unwrap();
        let want = (1.0 + d / n[2]) / 2.0;
        assert!((l.fa - want).abs() < 1e-9, "{} {want}", l.fa);
        assert!(l.a.0 == 5.0 && (0..3).all(|i| (l.n[i] - n[i] / len).abs() < 1e-9), "{l:?}");
        assert!(l.at([0.0, 0.0, -0.5]) == (true, false) && l.at([0.0, 0.0, 0.5]) == (false, true));
        let key = |p: &[V3]| p.iter().map(|p| Some(if p[0].abs() < 0.3 { (5.0, 0.3) } else { (7.0, 0.3) })).collect();
        let l = measure(&key, &same, &[1.0; 64], None).unwrap();
        let fa = if l.a.0 == 5.0 { l.fa } else { 1.0 - l.fa };
        assert!((fa - 0.3).abs() < 1e-9 && l.d.is_none() && l.n[0].abs() == 1.0, "{l:?}");
        let key = |p: &[V3]| p.iter().map(|p| Some(((p[0] * 2.0).round(), 0.3))).collect();
        assert!(measure(&key, &same, &[1.0; 64], None).is_none());
    }

    #[test]
    fn cut_cell_laminate_ignores_material_changes_in_air() {
        let same = |a: f64, b: f64| (a - b).abs() <= 1e-9 * a.abs().max(b.abs());
        let key = |p: &[V3]| p.iter().map(|p| (p[0] <= 0.1).then_some((5.0, 0.3))).collect();
        assert!(measure(&key, &same, &[1.0; 64], None).is_none());
        let key = |p: &[V3]| p.iter().map(|p| (p[0] <= 0.1).then_some(if p[2] < 0.2 { (5.0, 0.3) } else { (100.0, 0.3) })).collect();
        let mut w = [0.0; 64];
        let mut sk = [None; 64];
        for iz in 0..4 {
            let zc = -0.75 + 0.5 * iz as f64;
            let mat = if zc < 0.2 { (5.0, 0.3) } else { (100.0, 0.3) };
            for iy in 0..4 {
                w[4 * iy + 16 * iz] = 1.0;
                w[1 + 4 * iy + 16 * iz] = 1.0;
                w[2 + 4 * iy + 16 * iz] = 0.2;
                sk[2 + 4 * iy + 16 * iz] = Some(mat);
            }
        }
        let l = measure(&key, &same, &w, Some(&sk)).unwrap();
        assert!(l.n[0].abs() < 1e-9 && l.n[1].abs() < 1e-9 && (l.n[2].abs() - 1.0).abs() < 1e-9, "normal corrupted: {l:?}");
        let d = l.d.unwrap() * l.n[2].signum();
        assert!((d - 0.2).abs() < 1e-9, "plane shifted: {l:?}");

        assert!(measure(&key, &same, &w, None).is_none());
        sk[2] = None;
        assert!(measure(&key, &same, &w, Some(&sk)).is_none());
    }

    #[test]
    fn cut_cell_laminate_rejects_saddle_and_split_cap_air_midpoint() {
        let same = |a: f64, b: f64| (a - b).abs() <= 1e-9 * a.abs().max(b.abs());
        let saddle = |p: &[V3]| p.iter().map(|p| Some(if p[0] * p[1] < 0.0 { (5.0, 0.3) } else { (100.0, 0.3) })).collect();
        assert!(measure(&saddle, &same, &[1.0; 64], None).is_none(), "saddle must not form a laminate");
        let tilted_saddle = |p: &[V3]| p.iter().map(|p| Some(if p[0] * p[1] + 0.1 * p[2] < 0.0 { (5.0, 0.3) } else { (100.0, 0.3) })).collect();
        assert!(measure(&tilted_saddle, &same, &[1.0; 64], None).is_none(), "tilted saddle must not form a laminate");

        let split_cap_air = |p: &[V3]| {
            p.iter()
                .map(|p| {
                    if p[1] <= 0.0 {
                        Some(if p[0] < 0.05 { (5.0, 0.3) } else { (100.0, 0.3) })
                    } else if p[0] <= 0.01 {
                        Some((5.0, 0.3))
                    } else if p[0] < 0.02 {
                        None
                    } else if p[0] <= 0.04 {
                        Some((100.0, 0.3))
                    } else if p[0] < 0.08 {
                        None
                    } else {
                        Some((100.0, 0.3))
                    }
                })
                .collect()
        };
        assert!(measure(&split_cap_air, &same, &[1.0; 64], None).is_none(), "air midpoint past split cap must reject laminate");
    }

    #[test]
    fn cut_cell_laminate_rejects_air_midpoints_and_measures_solid_air_spans_exactly() {
        let same = |a: f64, b: f64| (a - b).abs() <= 1e-9 * a.abs().max(b.abs());
        let gap_key = |p: &[V3]| {
            p.iter()
                .map(|p| {
                    if p[0] <= 0.04 {
                        Some((5.0, 0.3))
                    } else if p[0] >= 0.08 {
                        Some((100.0, 0.3))
                    } else {
                        None
                    }
                })
                .collect()
        };
        assert!(measure(&gap_key, &same, &[1.0; 64], None).is_none(), "air gap between materials must not form a laminate");

        let cut_key = |p: &[V3]| p.iter().map(|p| (p[0] >= 0.1).then_some(if p[0] < 0.15 { (5.0, 0.3) } else { (100.0, 0.3) })).collect();
        let mut w = [0.0; 64];
        for iz in 0..4 {
            for iy in 0..4 {
                w[2 + 4 * iy + 16 * iz] = 0.8;
                w[3 + 4 * iy + 16 * iz] = 1.0;
            }
        }
        let l = measure(&cut_key, &same, &w, None).unwrap();
        let fa = if l.a.0 == 5.0 { l.fa } else { 1.0 - l.fa };
        let want = 0.05 / 0.90;
        assert!((fa - want).abs() < 1e-9, "solid-air span fraction biased: got {fa}, want {want}");
        assert!((l.n[0].abs() - 1.0).abs() < 1e-9 && l.n[1].abs() < 1e-9 && l.n[2].abs() < 1e-9, "normal: {l:?}");
        let d = l.d.unwrap() * l.n[0].signum();
        assert!((d - 0.15).abs() < 1e-9, "plane: {d}");

        let curved_key = |p: &[V3]| p.iter().map(|p| Some(if p[2] < 0.45 * (p[0] * p[0] + p[1] * p[1]) - 0.25 { (5.0, 0.3) } else { (100.0, 0.3) })).collect();
        let l = measure(&curved_key, &same, &[1.0; 64], None).unwrap();
        let (a_below, _) = l.at([0.0, 0.0, -0.9]);
        let (a_above, _) = l.at([0.0, 0.0, 0.9]);
        if l.a.0 == 5.0 {
            assert!(a_below && !a_above, "curved interface normal flipped: {l:?}");
        } else {
            assert!(!a_below && a_above, "curved interface normal flipped: {l:?}");
        }
    }
}
