use crate::GRAIN;
use crate::numerics::dot;
use rayon::prelude::*;

/// Cyclic Jacobi: eigenvalues ascending, eigenvectors as columns (row-major n x n).
pub(crate) fn dense_sym_eigen(a: &[f64], n: usize) -> (Vec<f64>, Vec<f64>) {
    let mut a = a.to_vec();
    let mut v = vec![0.0; n * n];
    for i in 0..n {
        v[i * n + i] = 1.0;
    }
    for _sweep in 0..100 {
        let off: f64 = (0..n).flat_map(|i| (0..n).filter(move |&j| j != i).map(move |j| (i, j))).map(|(i, j)| a[i * n + j].powi(2)).sum();
        let diag: f64 = (0..n).map(|i| a[i * n + i].powi(2)).sum();
        if off <= 1e-30 * diag.max(1e-300) {
            break;
        }
        for p in 0..n {
            for q in p + 1..n {
                if a[p * n + q].abs() < 1e-300 {
                    continue;
                }
                let theta = 0.5 * libm::atan2(2.0 * a[p * n + q], a[q * n + q] - a[p * n + p]);
                let turn = (libm::cos(theta), libm::sin(theta));
                rotate(&mut a, n, (p, q), turn, (n, 1));
                rotate(&mut a, n, (p, q), turn, (1, n));
                rotate(&mut v, n, (p, q), turn, (n, 1));
            }
        }
    }
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|&i, &j| a[i * n + i].total_cmp(&a[j * n + j]));
    let vals = order.iter().map(|&i| a[i * n + i]).collect();
    let mut vecs = vec![0.0; n * n];
    for (c, &i) in order.iter().enumerate() {
        for r in 0..n {
            vecs[r * n + c] = v[r * n + i];
        }
    }
    (vals, vecs)
}

pub(crate) fn uniform(mut seed: u64, n: usize) -> Vec<f64> {
    (0..n)
        .map(|_| {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (seed >> 11) as f64 / (1u64 << 53) as f64 - 0.5
        })
        .collect()
}

pub(crate) fn unit_peak(x: Vec<f64>, nodes: usize) -> Vec<f64> {
    let peak = (0..nodes).map(|n| (0..3).map(|d| x[n * 3 + d].powi(2)).sum::<f64>().sqrt()).fold(0.0, f64::max).max(1e-300);
    x.iter().map(|v| v / peak).collect()
}

fn rotate(m: &mut [f64], n: usize, (p, q): (usize, usize), (c, s): (f64, f64), (a, b): (usize, usize)) {
    for k in 0..n {
        let (x, y) = (m[k * a + p * b], m[k * a + q * b]);
        m[k * a + p * b] = c * x - s * y;
        m[k * a + q * b] = s * x + c * y;
    }
}

/// LOBPCG for the lowest `block` pairs of A x = nu B x (B SPD). Vectors are kept B-orthogonal to `away`,
/// projected out twice after every combination so rounding cannot bring it back.
pub(crate) fn lobpcg(
    n: usize,
    a: &dyn Fn(&[f64]) -> Vec<f64>,
    b: &dyn Fn(&[f64]) -> Vec<f64>,
    t: &dyn Fn(&[Vec<f64>]) -> Vec<Vec<f64>>,
    (block, want): (usize, usize),
    error: &dyn Fn(f64, &[f64], &[f64], &[f64]) -> f64,
    max_iter: usize,
    away: &[Vec<f64>],
    start_weights: Option<&[f64]>,
) -> (Vec<f64>, Vec<Vec<f64>>, usize, bool) {
    let (away_a, away_b): (Vec<Vec<f64>>, Vec<Vec<f64>>) = (away.iter().map(|y| a(y)).collect(), away.iter().map(|y| b(y)).collect());
    let clear = |v: &mut [f64], av: Option<&mut [f64]>, bv: Option<&mut [f64]>| {
        let mut taken = vec![0.0; away.len()];
        for _ in 0..2 {
            for (k, (y, by)) in away.iter().zip(&away_b).enumerate() {
                let c = dot(by, v);
                taken[k] += c;
                v.par_iter_mut().zip(y.par_iter()).for_each(|(v, y)| *v -= c * y);
            }
        }
        for (prod, ys) in [(av, &away_a), (bv, &away_b)] {
            if let Some(p) = prod {
                for (y, c) in ys.iter().zip(&taken) {
                    p.par_iter_mut().zip(y.par_iter()).for_each(|(p, y)| *p -= c * y);
                }
            }
        }
    };
    let t = |r: &[Vec<f64>]| -> Vec<Vec<f64>> {
        let mut z = t(r);
        z.iter_mut().for_each(|z| clear(z, None, None));
        z
    };
    let stream = uniform(0x2545_F491_4F6C_DD1D, block * n);
    let random: Vec<Vec<f64>> = (0..block).map(|b| stream[b * n..(b + 1) * n].iter().enumerate().map(|(i, v)| v * start_weights.map_or(1.0, |w| w[i])).collect()).collect();
    let start = t(&random);
    let products = |v: &[Vec<f64>]| -> (Vec<Vec<f64>>, Vec<Vec<f64>>) { (v.iter().map(|x| a(x)).collect(), v.iter().map(|x| b(x)).collect()) };
    let (sa, sb) = products(&start);
    let ritz = |s: &[&Vec<f64>], sa: &[&Vec<f64>], sb: &[&Vec<f64>]| -> (Vec<f64>, Vec<Vec<f64>>) {
        let m = s.len();
        let gram = |l: &[&Vec<f64>]| -> Vec<f64> {
            let mut g = vec![0.0; m * m];
            for i in 0..m {
                for j in i..m {
                    let v = 0.5 * (dot(s[i], l[j]) + dot(s[j], l[i]));
                    g[i * m + j] = v;
                    g[j * m + i] = v;
                }
            }
            g
        };
        let (ga, gb) = (gram(sa), gram(sb));
        // Scale the Gram matrix to unit diagonal and drop directions below 1e-10 of top eigenvalue for B-orthonormal conditioning.
        let d: Vec<f64> = (0..m).map(|i| 1.0 / gb[i * m + i].max(1e-300).sqrt()).collect();
        let scaled: Vec<f64> = (0..m * m).map(|ij| gb[ij] * d[ij / m] * d[ij % m]).collect();
        let (ev, evec) = dense_sym_eigen(&scaled, m);
        let top = ev.iter().copied().fold(0.0, f64::max);
        let keep: Vec<usize> = (0..m).filter(|&k| ev[k] > 1e-10 * top).collect();
        let r = keep.len();
        let z: Vec<f64> = (0..m * r).map(|ik| d[ik / r] * evec[(ik / r) * m + keep[ik % r]] / ev[keep[ik % r]].sqrt()).collect();
        let az: Vec<f64> = (0..m * r).map(|ik| (0..m).map(|j| ga[(ik / r) * m + j] * z[j * r + ik % r]).sum()).collect();
        let h: Vec<f64> = (0..r * r).map(|kl| (0..m).map(|i| z[i * r + kl / r] * az[i * r + kl % r]).sum()).collect();
        let (vals, y) = dense_sym_eigen(&h, r);
        let k = block.min(r);
        let coefs = (0..k).map(|c| (0..m).map(|i| (0..r).map(|l| z[i * r + l] * y[l * r + c]).sum()).collect()).collect();
        (vals[..k].to_vec(), coefs)
    };
    let combine = |cols: &[&Vec<f64>], coef: &[f64]| -> Vec<f64> {
        let mut out = vec![0.0; n];
        for (c, &w) in cols.iter().zip(coef) {
            if w != 0.0 {
                out.par_iter_mut().with_min_len(GRAIN).zip(c.par_iter()).for_each(|(o, v)| *o += w * v);
            }
        }
        out
    };
    let (s0, sa0, sb0): (Vec<&Vec<f64>>, Vec<&Vec<f64>>, Vec<&Vec<f64>>) = (start.iter().collect(), sa.iter().collect(), sb.iter().collect());
    let (mut lam, coefs) = ritz(&s0, &sa0, &sb0);
    let mut x: Vec<Vec<f64>> = coefs.iter().map(|c| combine(&s0, c)).collect();
    let mut ax: Vec<Vec<f64>> = coefs.iter().map(|c| combine(&sa0, c)).collect();
    let mut bx: Vec<Vec<f64>> = coefs.iter().map(|c| combine(&sb0, c)).collect();
    let (mut p, mut ap, mut bp): (Vec<Vec<f64>>, Vec<Vec<f64>>, Vec<Vec<f64>>) = (Vec::new(), Vec::new(), Vec::new());
    let mut it = 0;
    let mut converged = false;
    let (mut checkpoint, mut checkpoint_err) = (0, f64::INFINITY);
    while it < max_iter {
        it += 1;
        if x.len() < want {
            break;
        }
        let r: Vec<Vec<f64>> = (0..x.len()).map(|j| ax[j].par_iter().zip(&bx[j]).map(|(a, b)| a - lam[j] * b).collect()).collect();
        let w = t(&r);
        let err = (0..want).map(|j| error(lam[j], &r[j], &w[j], &ax[j])).fold(0.0_f64, |a, b| if a.is_nan() || b.is_nan() { f64::NAN } else { a.max(b) });
        if err.is_nan() {
            break;
        }
        converged = err <= 1.0;
        if converged {
            break;
        }
        if it - checkpoint >= 50 {
            if !(err <= 0.5 * checkpoint_err) {
                break;
            }
            (checkpoint, checkpoint_err) = (it, err);
        }
        let (aw, bw) = products(&w);
        let s: Vec<&Vec<f64>> = x.iter().chain(&w).chain(&p).collect();
        let sa: Vec<&Vec<f64>> = ax.iter().chain(&aw).chain(&ap).collect();
        let sb: Vec<&Vec<f64>> = bx.iter().chain(&bw).chain(&bp).collect();
        let (vals, coefs) = ritz(&s, &sa, &sb);
        let nx = x.len();
        let step = |c: &[f64]| -> Vec<f64> { c.iter().enumerate().map(|(i, &v)| if i < nx { 0.0 } else { v }).collect() };
        let cleared = |c: &[f64]| {
            let (mut x, mut ax, mut bx) = (combine(&s, c), combine(&sa, c), combine(&sb, c));
            clear(&mut x, Some(&mut ax), Some(&mut bx));
            (x, ax, bx)
        };
        let (mut x2, mut ax2, mut bx2, mut p2, mut ap2, mut bp2) = (Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new());
        for c in &coefs {
            let ((xc, axc, bxc), (pc, apc, bpc)) = (cleared(c), cleared(&step(c)));
            x2.push(xc);
            ax2.push(axc);
            bx2.push(bxc);
            p2.push(pc);
            ap2.push(apc);
            bp2.push(bpc);
        }
        (x, ax, bx, p, ap, bp, lam) = (x2, ax2, bx2, p2, ap2, bp2, vals);
    }
    (lam, x, it, converged)
}
