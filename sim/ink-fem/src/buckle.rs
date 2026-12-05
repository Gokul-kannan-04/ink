//! Linear buckling: the lowest lambda of K phi = -lambda K_G phi by LOBPCG on the solver's multigrid,
//! its low end verified by a preconditioner-independent CG positive-definiteness check.

use crate::eigen::{dense_sym_eigen, lobpcg, uniform, unit_peak};
use crate::element::{combine, d_matrix, element_basis, full_moments, laminate_mean, laminate_strains, poly_basis, shape_dn, signs};
use crate::multigrid::Multigrid;
use crate::numerics::dot;
use crate::report::Buckle;
use crate::system::{Ptr, System};
use crate::{CELL_GRAIN, GRAIN, MAX_ITER, Physics};
use ink_core::V3;
use rayon::prelude::*;
use std::time::Instant;

fn probe(n: usize) -> Vec<f64> {
    uniform(0x9E37_79B9_7F4A_7C15, n)
}

/// Positive definiteness of `a` by preconditioned CG on a x = probe: non-positive curvature proves a buckle whatever `t`;
/// converging below tolerance detects unstable directions with non-negligible projection onto `probe` (finite-tolerance caveat).
fn stable_at(n: usize, a: &dyn Fn(&[f64]) -> Vec<f64>, t: &dyn Fn(&[f64]) -> Vec<f64>, own: &dyn Fn(&mut Vec<f64>)) -> Option<Result<(), ()>> {
    let mut b = probe(n);
    own(&mut b);
    let mut r = b;
    let mut now = dot(&r, &r).sqrt();
    let mut z = t(&r);
    let mut p = z.clone();
    let mut rz = dot(&r, &z);
    if !(rz > 0.0 && rz.is_finite()) {
        return None;
    }
    let (mut since, mut then) = (0usize, f64::INFINITY);
    for _ in 0..MAX_ITER {
        if since >= STABLE_ITER {
            if now > 0.5 * then {
                return None;
            }
            (since, then) = (0, now);
        }
        since += 1;
        let ap = a(&p);
        let pap = dot(&p, &ap);
        if !pap.is_finite() {
            return None;
        }
        if pap <= 0.0 {
            return Some(Err(()));
        }
        let alpha = rz / pap;
        r.par_iter_mut().with_min_len(GRAIN).zip(&ap).for_each(|(r, a)| *r -= alpha * a);
        now = dot(&r, &r).sqrt();
        if now <= STABLE_SHARE * PROBE_DEVIATION {
            return Some(Ok(()));
        }
        z = t(&r);
        let rz_new = dot(&r, &z);
        if !(rz_new > 0.0 && rz_new.is_finite()) {
            return None;
        }
        let beta = rz_new / rz;
        rz = rz_new;
        p.par_iter_mut().with_min_len(GRAIN).zip(&z).for_each(|(p, z)| *p = z + beta * *p);
    }
    None
}

/// `t` plus (1 / (1 + x nu) - 1) v v^T per softened mode: still symmetric positive definite, so it changes
/// `stable_at`'s steps, never its answer. Err where `a` curves negatively along a mode (a proven buckle).
fn lifted<'a>(a: &dyn Fn(&[f64]) -> Vec<f64>, t: &'a dyn Fn(&[f64]) -> Vec<f64>, pairs: &'a [(f64, Vec<f64>)], x: f64) -> Result<impl Fn(&[f64]) -> Vec<f64> + 'a, ()> {
    let mut lift: Vec<(f64, &[f64])> = Vec::new();
    for (nu, v) in pairs {
        let curvature = dot(v, &a(v));
        if !curvature.is_finite() {
            continue;
        }
        if curvature < 0.0 {
            return Err(());
        }
        // NaN is not above 0; infinity (1 + x nu at 0+) is, and is capped.
        let c = 1.0 / (1.0 + x * nu) - 1.0;
        if c > 0.0 {
            lift.push((c.min(LIFT_MOST), v.as_slice()));
        }
    }
    Ok(move |r: &[f64]| {
        let mut z = t(r);
        for &(c, v) in &lift {
            let k = c * dot(v, r);
            z.par_iter_mut().with_min_len(GRAIN).zip(v).for_each(|(z, v)| *z += k * v);
        }
        z
    })
}

/// Caps a lift so t's own part of a step stays above rounding (at 1e16 the steps see only the mode).
const LIFT_MOST: f64 = 1e6;
const STABLE_TO: f64 = 100.0;
/// 1 / sqrt(12): the deviation of U(-1/2, 1/2), and of `probe`'s part along any unit direction.
const PROBE_DEVIATION: f64 = 0.288_675_134_594_812_9;
/// `probe` holds under this share of its deviation along a fixed direction with probability <= 0.82 x share.
const STABLE_SHARE: f64 = 1e-6;
const STABLE_ITER: usize = 500;

fn finish_search(nu0: f64, delta: f64, failure: Option<String>, stable: impl Fn(f64) -> Option<Result<(), ()>>) -> (f64, f64, usize, Option<String>) {
    // The Rayleigh quotient bounds the lowest nu from above; the residual bounds it below.
    // Floor a finite residual at BUCKLING_TOL * (-nu0) when a buckle is found so `low` reflects
    // the O(tol^2) Rayleigh quotient across grids instead of linear O(tol) stopping-step jitter.
    let bound = if nu0 < 0.0 && delta.is_finite() { delta.max(BUCKLING_TOL * -nu0) } else { delta };
    let mut low = if bound > nu0 { 1.0 / (bound - nu0) } else { f64::INFINITY };
    let mut factor = if nu0 >= 0.0 { f64::INFINITY } else { -1.0 / nu0 };
    let (mut checks, mut unchecked) = (0, false);
    if failure.is_none() {
        let (checked, met, made) = checked_low(low, stable);
        (factor, checks, unchecked) = (factor.min(met), made, checked.is_none());
        low = checked.unwrap_or(low);
    }
    let failure = failure.or_else(|| unchecked.then(|| "the check of the buckling factor's low end did not converge".to_string()));
    (low, factor, checks, failure)
}

fn checked_low(low: f64, stable: impl Fn(f64) -> Option<Result<(), ()>>) -> (Option<f64>, f64, usize) {
    let (mut x, mut met) = (low.min(STABLE_TO), f64::INFINITY);
    for checks in 1..=10 {
        match stable(x) {
            Some(Ok(())) => return (Some(x), met, checks),
            Some(Err(())) => met = x,
            None => return (None, met, checks),
        }
        x *= 0.5;
    }
    (Some(0.0), met, 10)
}

const BUCKLING_BLOCK: usize = 2;
/// The residual's K^-1 norm bounds nu's distance from an eigenvalue, so the factor is resolved to this share.
const BUCKLING_TOL: f64 = 1e-2;
const BUCKLING_NU_FLOOR: f64 = 1e-3;
const BUCKLING_SEARCH: usize = 20;
const BUCKLING_ITER: usize = 300;
/// A free turn's geometric force under this share of an arbitrary motion's is none (solve noise reads <= 1.7e-6).
const NO_PRESTRESS: f64 = 1e-5;

/// Coefficients of dN_i/dxi_a dN_j/dxi_b over the 27 monomials (`poly_basis`), per axis pair and node pair.
fn gradient_basis() -> &'static Vec<Vec<f64>> {
    static B: std::sync::OnceLock<Vec<Vec<f64>>> = std::sync::OnceLock::new();
    B.get_or_init(|| {
        poly_basis(|xi| {
            let g: Vec<V3> = (0..8).map(|i| shape_dn(i, xi)).collect();
            (0..9 * 64).map(|k| g[(k % 64) / 8][k / 192] * g[k % 8][(k / 64) % 3]).collect()
        })
    })
}

/// Integral of sigma_ab dN_i/dx_a dN_j/dx_b per displacement component, column-major as `System::new`'s.
fn geometric(g: &[f64], sigma: &[f64; 6], h: f64) -> [f64; 64] {
    let s = [[sigma[0], sigma[3], sigma[5]], [sigma[3], sigma[1], sigma[4]], [sigma[5], sigma[4], sigma[2]]];
    std::array::from_fn(|ji| {
        let ij = (ji % 8) * 8 + ji / 8;
        0.5 * h * (0..9).map(|ab| s[ab / 3][ab % 3] * g[ab * 64 + ij]).sum::<f64>()
    })
}

/// A non-negative nu never ends the search before `BUCKLING_SEARCH` steps: early on it is the start, not the loads.
fn unresolved(nu: f64, d: f64, steps: usize) -> f64 {
    if !d.is_finite() {
        return f64::NAN;
    }
    let resolved = if nu < 0.0 { d / (BUCKLING_TOL * -nu) } else { f64::INFINITY };
    if steps >= BUCKLING_SEARCH { resolved.min((d - nu) / BUCKLING_NU_FLOOR) } else { resolved }
}

/// Non-finite is NaN, never 0 (which would take the mode as exact).
fn distance(r: &[f64], w: &[f64]) -> f64 {
    let v = dot(r, w);
    if v.is_finite() { v.max(0.0).sqrt() } else { f64::NAN }
}

/// Floor on uncompressed cells' share of the start weights so unloaded coupled parts (e.g. an
/// end plate riding a compressed spring) still participate in the initial force field.
const START_UNCOMPRESSED_FLOOR: f64 = 1e-2;
/// Minimum weight on any active (non-hanging) node so a real lightly-compressed cut-cell mode
/// is never zeroed out, while `1e-6..1e-9` stiffness sliver nodes stay crushed (`w^2 / k <= 1e-3..1e-6`).
const START_WEIGHT_FLOOR: f64 = 1e-6;

/// Lumped nodal material volume integral `integral N_i dV` from a cell's 27 monomial moments.
/// Non-finite inputs or overflowing scales clamp to 0; valid outputs lie in `[0, (size / 2)^3]`.
fn nodal_volume(m: &[f64; 27], size: f64) -> [f64; 8] {
    if !(size > 0.0 && size.is_finite()) {
        return [0.0; 8];
    }
    let full = (size * 0.5).powi(3);
    let scale = full / 8.0;
    if !(scale > 0.0 && scale.is_finite()) {
        return [0.0; 8];
    }
    std::array::from_fn(|i| {
        let s = signs(i);
        let v = m[0] + s[0] * m[1] + s[1] * m[3] + s[2] * m[9] + s[0] * s[1] * m[4] + s[0] * s[2] * m[10] + s[1] * s[2] * m[12] + s[0] * s[1] * s[2] * m[13];
        let nv = v * scale;
        if nv.is_finite() { nv.clamp(0.0, full) } else { 0.0 }
    })
}

/// Nodal material occupancy fraction weighted by compressive elastic strain, folded onto active
/// dofs. Returns `None` on full-cell conforming meshes (no cut cells or hanging nodes, so no
/// nearly-empty sliver nodes exist), or if inputs are non-finite / malformed. On cut-cell meshes,
/// air-side sliver nodes carry O(eps^2) weight (floored at `START_WEIGHT_FLOOR` on active nodes so
/// real lightly-compressed modes are never zeroed out) instead of O(1), preventing them from
/// dominating `K^-1 f`.
fn start_weights(sys: &System, comp_strain: &[f64], h: f64) -> Option<Vec<f64>> {
    if sys.cells.iter().all(|c| c.material.is_none()) && sys.hang_of.is_empty() {
        return None;
    }
    if !h.is_finite() || h <= 0.0 || !sys.ndofs.is_multiple_of(3) || comp_strain.len() != sys.cells.len() {
        return None;
    }
    // Any non-finite strain drops the strain multiplier and falls back to occupancy-only weights.
    let peak = if comp_strain.iter().all(|v| v.is_finite()) { comp_strain.iter().copied().fold(0.0_f64, f64::max) } else { f64::NAN };
    let has_peak = peak > 0.0 && peak.is_finite();
    let nn = sys.ndofs / 3;
    let (mut num, mut den) = (vec![0.0; nn], vec![0.0; nn]);
    for (c, &cs) in sys.cells.iter().zip(comp_strain) {
        // Use h-independent relative cell size `2^-level` so extreme `h` cannot overflow or
        // underflow `(size / 2)^3` (the common `h^3` factor cancels in `num / den`).
        let rel_size = 0.5_f64.powi(i32::from(c.level));
        let full_v = (rel_size * 0.5).powi(3);
        if !(full_v > 0.0 && full_v.is_finite()) {
            return None;
        }
        let nv = match c.material.as_deref() {
            Some(m) => {
                const MOMENTS: [usize; 8] = [0, 1, 3, 4, 9, 10, 12, 13];
                if MOMENTS.iter().any(|&k| !m[k].is_finite()) {
                    return None;
                }
                nodal_volume(m, rel_size)
            }
            None => [full_v; 8],
        };
        let mult = if has_peak { (cs / peak).clamp(0.0, 1.0) + START_UNCOMPRESSED_FLOOR } else { 1.0 };
        for i in 0..8 {
            let n = c.nodes[i] as usize;
            if n >= nn {
                return None;
            }
            num[n] += nv[i] * mult;
            den[n] += full_v;
        }
    }
    sys.fold(&mut num, 1);
    sys.fold(&mut den, 1);
    let max_weight = 1.0 + START_UNCOMPRESSED_FLOOR;
    let mut w = vec![0.0; sys.ndofs];
    for n in 0..nn {
        if !num[n].is_finite() || !den[n].is_finite() {
            return None;
        }
        let v = if den[n] > 0.0 {
            let ratio = num[n] / den[n];
            if !ratio.is_finite() {
                return None;
            }
            ratio.clamp(START_WEIGHT_FLOOR, max_weight)
        } else {
            0.0
        };
        w[n * 3] = v;
        w[n * 3 + 1] = v;
        w[n * 3 + 2] = v;
    }
    w.iter().any(|&v| v > 0.0).then_some(w)
}

#[allow(clippy::type_complexity)]
fn search(
    n: usize,
    kg: &dyn Fn(&[f64]) -> Vec<f64>,
    stiffness: &dyn Fn(&[f64]) -> Vec<f64>,
    cycle: &dyn Fn(&[Vec<f64>]) -> Vec<Vec<f64>>,
    start_weights: Option<&[f64]>,
) -> (Vec<f64>, Vec<Vec<f64>>, usize, bool) {
    let steps = std::cell::Cell::new(0usize);
    let error = |nu: f64, r: &[f64], w: &[f64], _: &[f64]| {
        steps.set(steps.get() + 1);
        unresolved(nu, distance(r, w), steps.get())
    };
    lobpcg(n, kg, stiffness, cycle, (BUCKLING_BLOCK, 1), &error, BUCKLING_ITER, &[], start_weights)
}

pub(crate) type HeldGeometry = ([f64; 27], [[f64; 27]; 3], [bool; 3]);

#[allow(clippy::too_many_arguments)]
pub(crate) fn buckle<'a>(
    sys: &System,
    mg: &Multigrid,
    u: &[f64],
    cell_field: &[[f64; 6]],
    held: &[Option<Box<HeldGeometry>>],
    h: f64,
    pos: &[V3],
    rotations: impl Iterator<Item = &'a Vec<f64>>,
) -> (Buckle, Vec<Vec<f64>>) {
    let rotations: Vec<&Vec<f64>> = rotations.collect();
    // On a pool thread: from outside, every parallel step of a multigrid cycle waits for a thread to wake.
    rayon::scope(|_| {
        let t0 = Instant::now();
        let basis = element_basis(Physics::Elastic { nu: 0.3 });
        let stress: Vec<[f64; 6]> = sys
            .cells
            .par_iter()
            .zip(cell_field)
            .zip(held)
            .map(|((c, &centre), held)| {
                let m = match held.as_deref() {
                    Some((f, _, _)) if f[0] > 0.0 => f,
                    Some((_, _, axes)) if axes.iter().all(|a| *a) => return [0.0; 6],
                    _ => match c.material.as_deref() {
                        Some(m) => m,
                        None => return centre,
                    },
                };
                let size = h / f64::from(1u32 << c.level);
                let xi: V3 = [m[1], m[3], m[9]].map(|v| (v / m[0].max(1e-300)).clamp(-1.0, 1.0));
                let ue: [f64; 24] = std::array::from_fn(|j| u[c.nodes[j / 3] as usize * 3 + j % 3]);
                if let Some(lam) = &c.lam {
                    return laminate_strains(lam, m, &ue, &[xi], size).map_or(centre, |e| laminate_mean(lam, true, &e[0]).map(|v| v * c.mult));
                }
                match basis.strains(c.nu, m, &ue, &[xi], size) {
                    Some(e) => {
                        let d = d_matrix(c.nu);
                        std::array::from_fn(|r| c.coef * c.mult * (0..6).map(|q| d[r][q] * e[0][q]).sum::<f64>())
                    }
                    None => centre,
                }
            })
            .collect();
        let no_mode = |low| (Buckle { factor: f64::INFINITY, low, ms: t0.elapsed().as_secs_f64() * 1e3, ..Default::default() }, Vec::new());
        let has_rotations = !rotations.is_empty();
        let mut comp_strain = Vec::new();
        if !has_rotations {
            match uncompressed(sys, &stress, h, pos) {
                Ok(low) => return no_mode(low),
                Err(cs) => comp_strain = cs,
            }
        }

        let grads = gradient_basis();
        let full = combine(grads, &full_moments(), 1.0);
        let matrices: Vec<[f64; 64]> = sys
            .cells
            .par_iter()
            .zip(&stress)
            .map(|(c, sigma)| {
                let size = h / f64::from(1u32 << c.level);
                match c.material.as_deref() {
                    Some(m) => geometric(&combine(grads, m, 1.0), sigma, size),
                    None => geometric(&full, sigma, size),
                }
            })
            .collect();
        let free: Vec<_> = sys
            .cells
            .par_iter()
            .zip(&stress)
            .zip(held)
            .map(|((c, sigma), held)| {
                held.as_deref().map(|&(_, ref per, axes)| {
                    let size = h / f64::from(1u32 << c.level);
                    let g: [[f64; 64]; 3] = std::array::from_fn(|d| geometric(&combine(grads, &per[d], 1.0), sigma, size));
                    (Box::new(g), axes)
                })
            })
            .collect();
        // Row sums run in order from -0.0, bit-identical to `System::element`'s.
        let cell_kg = |ci: usize, x: &[f64], y: &Ptr| {
            let c = &sys.cells[ci];
            let dofs = sys.hangs(c).then(|| sys.weighted_dofs(c));
            let ue: [f64; 24] = match &dofs {
                None => std::array::from_fn(|j| x[c.nodes[j / 3] as usize * 3 + j % 3]),
                Some(dofs) => std::array::from_fn(|j| dofs[j].iter().map(|&(n, w)| w * x[n as usize]).sum()),
            };
            let mut v = [[-0.0; 8]; 3];
            for (d, v) in v.iter_mut().enumerate() {
                let g = match &free[ci] {
                    Some((g, axes)) if axes[d] => &g[d],
                    _ => &matrices[ci],
                };
                for (column, j) in g.as_chunks::<8>().0.iter().zip(0..8) {
                    let u = ue[j * 3 + d];
                    for (v, g) in v.iter_mut().zip(column) {
                        *v += g * u;
                    }
                }
            }
            for i in 0..8 {
                for (d, v) in v.iter().enumerate() {
                    match &dofs {
                        // SAFETY: cells within a run are processed sequentially, and concurrent runs of the same colour
                        // have disjoint node sets (including hanging-node targets), so no two threads write the same dof.
                        None => unsafe { *y.0.add(c.nodes[i] as usize * 3 + d) += v[i] },
                        Some(dofs) => {
                            for &(n, w) in &dofs[i * 3 + d] {
                                // SAFETY: as above.
                                unsafe { *y.0.add(n as usize) += w * v[i] };
                            }
                        }
                    }
                }
            }
        };
        let geometric_force = |x: &[f64]| -> Vec<f64> {
            let mut y = vec![0.0; x.len()];
            let yp = Ptr(y.as_mut_ptr());
            for color in &sys.colors {
                color.par_iter().with_min_len(CELL_GRAIN).for_each(|&ci| cell_kg(ci as usize, x, &yp));
            }
            for runs in &sys.runs {
                runs.par_iter().for_each(|&(a, b)| (a as usize..b as usize).for_each(|ci| cell_kg(ci, x, &yp)));
            }
            y
        };
        // Free rotations carry prestress energy; minimise it over them (Schur complement): for G-orthonormal
        // turns r, G_eff = G - sum (Gr)(Gr)^T, so K's arbitrary rest pins don't change the factor.
        let mut turns: Vec<(Vec<f64>, Vec<f64>)> = Vec::new();
        let prestress = std::cell::OnceCell::new();
        let arbitrary = || {
            let z = probe(sys.ndofs);
            let g = geometric_force(&z);
            (dot(&g, &g) / dot(&z, &z).max(1e-300)).sqrt()
        };
        for &rigid in &rotations {
            let mut r = rigid.clone();
            for (basis, force) in &turns {
                let coefficient = dot(&r, force);
                for (x, b) in r.iter_mut().zip(basis) {
                    *x -= coefficient * b;
                }
            }
            let mut force = geometric_force(&r);
            if dot(&force, &force).sqrt() <= NO_PRESTRESS * *prestress.get_or_init(arbitrary) * dot(&r, &r).sqrt() {
                continue;
            }
            let energy = dot(&r, &force);
            let scale = dot(&r, &r).sqrt() * dot(&force, &force).sqrt();
            if !(energy > 1e-10 * scale && energy.is_finite()) {
                return (
                    Buckle {
                        failure: Some(
                            "prestress gives a free rigid rotation no resolved positive restoring energy. Model its physical restraint or check the whole part's stability".into(),
                        ),
                        ..Default::default()
                    },
                    Vec::new(),
                );
            }
            let norm = energy.sqrt();
            r.iter_mut().chain(&mut force).for_each(|v| *v /= norm);
            turns.push((r, force));
        }
        // Without compression K_G is semidefinite (hanging weights are a congruence; the turn projection is
        // G^(1/2) P G^(1/2)), so no lambda > 0 exists.
        if has_rotations {
            match uncompressed(sys, &stress, h, pos) {
                Ok(low) => return no_mode(low),
                Err(cs) => comp_strain = cs,
            }
        }
        let kg = |x: &[f64]| {
            let mut y = geometric_force(x);
            for (_, force) in &turns {
                let coefficient = dot(force, x);
                for (y, f) in y.iter_mut().zip(force) {
                    *y -= coefficient * f;
                }
            }
            y
        };
        let stiffness = |v: &[f64]| {
            let mut o = vec![0.0; v.len()];
            sys.apply(v, &mut o);
            o
        };
        let precond = |r: &[f64]| mg.vcycle(0, sys, r);
        let weights = start_weights(sys, &comp_strain, h);
        let (nu, vecs, iterations, converged) = search(sys.ndofs, &kg, &stiffness, &|r| mg.vcycle_each(sys, r), weights.as_deref());
        let failed = |at, iterations, failure: String| {
            (Buckle { factor: f64::NAN, low: f64::NAN, at, iterations, ms: t0.elapsed().as_secs_f64() * 1e3, failure: Some(failure), ..Default::default() }, Vec::new())
        };
        if vecs.is_empty() {
            return failed([0.0; 3], iterations, "the buckling eigensolver broke down: no direction left".into());
        }
        let delta = {
            let (x, kx) = (&vecs[0], stiffness(&vecs[0]));
            let r: Vec<f64> = kg(x).iter().zip(&kx).map(|(a, k)| a - nu[0] * k).collect();
            distance(&r, &precond(&r))
        };
        let shape: Vec<f64> = {
            let mut x = vecs[0].clone();
            for (r, force) in &turns {
                let coefficient = dot(force, &vecs[0]);
                for (v, r) in x.iter_mut().zip(r) {
                    *v -= coefficient * r;
                }
            }
            sys.expand(&mut x, 3);
            let nodes = x.len() / 3;
            unit_peak(x, nodes)
        };
        let failure = if !(nu[0].is_finite() && delta.is_finite() && shape.iter().all(|v| v.is_finite())) {
            Some("the buckling eigensolver broke down: a value not finite".to_string())
        } else if !converged {
            Some(format!(
                "the buckling eigensolver did not resolve the lowest buckling factor to {}% in {iterations} iterations: the loads' \
                 lowest modes too close for it to part",
                BUCKLING_TOL * 100.0
            ))
        } else {
            None
        };
        let none = nu[0] >= 0.0;
        let norm2 = |n: usize| (0..3).map(|d| shape[n * 3 + d].powi(2)).sum::<f64>();
        let at = (0..shape.len() / 3).max_by(|&a, &b| norm2(a).total_cmp(&norm2(b))).map_or([0.0; 3], |n| pos[n]);
        let pairs: Vec<(f64, Vec<f64>)> = nu.into_iter().zip(vecs).collect();
        let (low, factor, checks, failure) = finish_search(pairs[0].0, delta, failure, |x: f64| {
            let a = |v: &[f64]| {
                let mut a = stiffness(v);
                a.par_iter_mut().with_min_len(GRAIN).zip(&kg(v)).for_each(|(a, g)| *a += x * g);
                a
            };
            match lifted(&a, &precond, &pairs, x) {
                Ok(t) => stable_at(sys.ndofs, &a, &t, &|b: &mut Vec<f64>| sys.fold(b, 3)),
                Err(()) => Some(Err(())),
            }
        });
        let iterations = iterations + checks;
        match failure {
            Some(f) => failed(at, iterations, f),
            None => (Buckle { factor, low, at, iterations, ms: t0.elapsed().as_secs_f64() * 1e3, ..Default::default() }, if none { Vec::new() } else { vec![shape] }),
        }
    })
}

/// Where no cell is compressed beyond roundoff, Ok(low) gives a low end of the least factor;
/// otherwise Err returns each cell's compressive elastic strain `max(0, -sigma_min) / E`.
/// Ignored compression stays under 1e-12 of the peak and 1e-3 of 0.05 E (t / D)^2 (t >= finest / 100),
/// a floor under Euler strut, plate (k 0.425) and thin-section torsion buckling stress.
fn uncompressed(sys: &System, stress: &[[f64; 6]], h: f64, pos: &[V3]) -> Result<f64, Vec<f64>> {
    let principal = |s: &[f64; 6]| dense_sym_eigen(&[s[0], s[3], s[5], s[3], s[1], s[4], s[5], s[4], s[2]], 3).0;
    let values: Vec<Vec<f64>> = stress.par_iter().map(principal).collect();
    let comp_strain = || -> Vec<f64> {
        values
            .iter()
            .zip(&sys.cells)
            .map(|(v, c)| {
                let e = c.coef * c.mult;
                if v[0].is_finite() && e > 0.0 && e.is_finite() { (-v[0]).max(0.0) / e } else { 0.0 }
            })
            .collect()
    };
    let peak = values.iter().flatten().fold(0.0, |m: f64, v| m.max(v.abs()));
    if !peak.is_finite() {
        return Err(comp_strain());
    }
    let soft = sys.cells.iter().map(|c| c.coef * c.mult).fold(f64::INFINITY, f64::min);
    let finest = h / f64::from(1u32 << sys.cells.iter().map(|c| c.level).max().unwrap_or(0));
    let (lo, hi) =
        pos.iter().fold(([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]), |(lo, hi), p| (std::array::from_fn(|d| lo[d].min(p[d])), std::array::from_fn(|d| hi[d].max(p[d]))));
    let diagonal = (0..3).map(|d| (hi[d] - lo[d]).powi(2)).sum::<f64>().sqrt();
    let buckles = 0.05 * soft * (0.01 * finest / diagonal).powi(2);
    let allowance = (1e-12 * peak).min(1e-3 * buckles);
    // A NaN sorts last and `max` skips it: every value is asked finite.
    if !(soft > 0.0 && diagonal > 0.0 && allowance.is_finite() && values.iter().flatten().all(|v| v.is_finite())) {
        return Err(comp_strain());
    }
    let ignored = values.iter().map(|v| -v[0]).fold(0.0, f64::max);
    if ignored <= allowance { Ok(if ignored > 0.0 { buckles / ignored } else { f64::INFINITY }) } else { Err(comp_strain()) }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn springs(n: usize, soft: usize, x: f64) -> impl Fn(&[f64]) -> Vec<f64> {
        let k = move |i: usize| 1.0 + 99.0 * (i as f64 / n as f64);
        let g = move |i: usize| if i == soft { -2.0 * k(i) } else { -1e-3 * k(i) };
        move |v: &[f64]| v.iter().enumerate().map(|(i, v)| (k(i) + x * g(i)) * v).collect()
    }

    fn cycle(n: usize) -> impl Fn(&[f64]) -> Vec<f64> {
        move |r: &[f64]| r.iter().enumerate().map(|(i, r)| r / ((1.0 + 99.0 * (i as f64 / n as f64)) * (1.0 + 0.3 * ((i % 7) as f64 - 3.0) / 3.0))).collect()
    }

    #[test]
    fn a_single_buckling_direction_among_many_is_met() {
        let n = 40_000;
        let stable = |x: f64| stable_at(n, &springs(n, 31_337, x), &cycle(n), &|_| ());
        assert_eq!(stable(1.0), Some(Err(())), "the loads buckle one direction");
        assert_eq!(stable(0.6), Some(Err(())), "and at 0.6 of them: its factor is 0.5");
        assert_eq!(stable(0.45), Some(Ok(())), "and not at 0.45");
        assert_eq!(stable_at(16, &springs(16, 16, 0.0), &|r| r.iter().map(|v| -v).collect(), &|_| ()), None);
    }

    #[test]
    fn a_lifted_check_takes_fewer_steps_to_the_same_answer() {
        let (n, soft) = (40_000, 31_337);
        let unit = |i: usize| {
            let mut v = vec![0.0; n];
            v[i] = 1.0 / (1.0 + 99.0 * (i as f64 / n as f64)).sqrt();
            v
        };
        let cycle = cycle(n);
        let t: &dyn Fn(&[f64]) -> Vec<f64> = &cycle;
        let run = |x: f64, pairs: Option<&[(f64, Vec<f64>)]>| {
            let (a, steps) = (springs(n, soft, x), std::cell::Cell::new(0));
            let counted = |v: &[f64]| {
                steps.set(steps.get() + 1);
                a(v)
            };
            let answer = match pairs.map(|p| lifted(&a, t, p, x)) {
                Some(Ok(lift)) => stable_at(n, &counted, &lift, &|_| ()),
                Some(Err(())) => Some(Err(())),
                None => stable_at(n, &counted, t, &|_| ()),
            };
            (answer, steps.get())
        };
        let exact = [(-2.0, unit(soft))];
        for x in [0.45, 0.499] {
            let ((plain, before), (lift, after)) = (run(x, None), run(x, Some(&exact)));
            assert!(plain == Some(Ok(())) && lift == plain && after < before, "{x}: {plain:?} in {before} steps, {lift:?} in {after}");
        }
        for wrong in [[(-1.0, unit(soft))], [(-2.0, unit(7))], [(-1.0, unit(7))]] {
            assert_eq!(run(0.6, Some(&wrong)).0, Some(Err(())), "{}", wrong[0].0);
            assert_eq!(run(0.45, Some(&wrong)).0, Some(Ok(())), "{}", wrong[0].0);
        }
        assert_eq!(run(0.6, Some(&exact)), (Some(Err(())), 0));
    }

    fn dense(n: usize, values: &[f64], seed: u64) -> (impl Fn(&[f64]) -> Vec<f64>, Vec<Vec<f64>>) {
        let mut q: Vec<Vec<f64>> = Vec::new();
        for i in 0..n {
            let mut v = uniform(seed.wrapping_add(i as u64), n);
            for u in &q {
                let c = dot(u, &v);
                v.iter_mut().zip(u).for_each(|(v, u)| *v -= c * u);
            }
            let l = dot(&v, &v).sqrt();
            v.iter_mut().for_each(|v| *v /= l);
            q.push(v);
        }
        let (values, directions) = (values.to_vec(), q.clone());
        let a = move |v: &[f64]| {
            let mut y = vec![0.0; v.len()];
            for (u, l) in directions.iter().zip(&values) {
                let c = l * dot(u, v);
                y.iter_mut().zip(u).for_each(|(y, u)| *y += c * u);
            }
            y
        };
        (a, q)
    }

    #[test]
    fn a_check_lifted_by_any_modes_gives_the_plain_answer() {
        let mut cases = 0;
        for (trial, n) in (0..60).flat_map(|t| [4usize, 6, 12].map(move |n| (t, n))) {
            let seed = 0xD1B5_4A32_D192_ED03u64.wrapping_mul(trial as u64 + 1).wrapping_add(n as u64);
            let draw = uniform(seed ^ 0xFF, 2 * n + 2);
            let mut values: Vec<f64> = (0..n).map(|i| 0.01 * 1000f64.powf(draw[i] + 0.5)).collect();
            let t_diag: Vec<f64> = (0..n).map(|i| 0.3 * 10f64.powf(draw[n + i] + 0.5)).collect();
            let t = move |r: &[f64]| r.iter().zip(&t_diag).map(|(r, d)| r * d).collect::<Vec<f64>>();
            for buckles in [false, true] {
                if buckles {
                    values[(trial * 7) % n] = -(1e-3 * 1000f64.powf(draw[2 * n] + 0.5));
                }
                let (a, q) = dense(n, &values, seed);
                let lowest = (0..n).min_by(|&i, &j| values[i].total_cmp(&values[j])).unwrap();
                let next = (0..n).filter(|&i| i != lowest).min_by(|&i, &j| values[i].total_cmp(&values[j])).unwrap();
                let mode = |i: usize| (values[i] - 1.0, q[i].clone());
                let across = {
                    let v = uniform(seed ^ 0xA5, n);
                    let l = dot(&v, &v).sqrt();
                    v.iter().map(|v| v / l).collect::<Vec<f64>>()
                };
                let broken = |at: usize, value: f64| {
                    let mut v = across.clone();
                    v[at % n] = value;
                    v
                };
                let lifts: Vec<Vec<(f64, Vec<f64>)>> = vec![
                    vec![],
                    vec![mode(lowest)],
                    vec![mode(lowest), mode(next)],
                    vec![(-0.9, across.clone())],
                    vec![(-0.99, across.clone()), (-0.99, across.clone())],
                    vec![(-1.0 + 1e-14, across.clone())],
                    vec![(-1.0, across.clone())],
                    vec![(-1.0 + 1e-14, q[lowest].clone())],
                    vec![(f64::NAN, across.clone()), (f64::INFINITY, across.clone()), (f64::NEG_INFINITY, across.clone())],
                    vec![(-0.9, broken(trial, f64::NAN)), (-0.9, broken(trial + 1, f64::INFINITY)), (-0.9, vec![0.0; n])],
                ];
                for pairs in &lifts {
                    let answer = match lifted(&a, &t, pairs, 1.0) {
                        Ok(lift) => stable_at(n, &a, &lift, &|_| ()),
                        Err(()) => Some(Err(())),
                    };
                    let nus: Vec<f64> = pairs.iter().map(|p| p.0).collect();
                    assert_eq!(answer, Some(if buckles { Err(()) } else { Ok(()) }), "n {n}, trial {trial}, values {values:?}, lifted at {nus:?}");
                    cases += 1;
                }
            }
        }
        assert_eq!(cases, 3600);
    }

    #[test]
    fn a_mode_is_lifted_only_where_it_is_finite_and_softened() {
        let a = |v: &[f64]| vec![v[0], -v[1], 2.0 * v[2]];
        let t = |r: &[f64]| r.to_vec();
        let r = [0.3, -0.2, 0.7];
        let applied = |pairs: &[(f64, Vec<f64>)]| lifted(&a, &t, pairs, 1.0).map(|lift| lift(&r));
        assert_eq!(applied(&[(-0.5, vec![0.0, 1.0, 0.0])]), Err(()), "the operator buckles along it");
        for broken in [
            (f64::NAN, vec![1.0, 0.0, 0.0]),
            (f64::INFINITY, vec![1.0, 0.0, 0.0]),
            (-0.5, vec![f64::NAN, 0.0, 0.0]),
            (-0.5, vec![f64::INFINITY, 0.0, 0.0]),
            (-0.5, vec![0.0; 3]),
            (0.5, vec![1.0, 0.0, 0.0]),
        ] {
            assert_eq!(applied(std::slice::from_ref(&broken)), Ok(r.to_vec()), "{broken:?}");
        }
        assert_eq!(applied(&[(-0.5, vec![1.0, 0.0, 0.0])]), Ok(vec![0.6, -0.2, 0.7]));
        assert_eq!(applied(&[(-0.5, vec![1.0, 0.0, 0.0]), (-0.5, vec![1.0, 0.0, 0.0])]), Ok(vec![0.3 + 0.3 + 0.3, -0.2, 0.7]));
        for nu in [-1.0 + 1e-15, -1.0] {
            assert_eq!(applied(&[(nu, vec![0.0, 0.0, 1.0])]), Ok(vec![0.3, -0.2, 0.7 + LIFT_MOST * 0.7]), "{nu}");
        }
    }

    #[test]
    fn an_operator_built_from_the_probe_passes_either_check() {
        let b = probe(4);
        let length = dot(&b, &b).sqrt();
        let e1: Vec<f64> = b.iter().map(|b| b / length).collect();
        let e2 = {
            let w = [1.0, -1.0, 1.0, -1.0];
            let c = dot(&w, &e1);
            let v: Vec<f64> = w.iter().zip(&e1).map(|(w, e)| w - c * e).collect();
            let l = dot(&v, &v).sqrt();
            v.iter().map(|v| v / l).collect::<Vec<f64>>()
        };
        let op = |m: [[f64; 2]; 2]| {
            let (e1, e2) = (e1.clone(), e2.clone());
            move |v: &[f64]| {
                let c = [dot(&e1, v), dot(&e2, v)];
                let d = [m[0][0] * c[0] + m[0][1] * c[1] - c[0], m[1][0] * c[0] + m[1][1] * c[1] - c[1]];
                v.iter().zip(&e1).zip(&e2).map(|((v, e1), e2)| v + d[0] * e1 + d[1] * e2).collect::<Vec<f64>>()
            }
        };
        let t = |r: &[f64]| r.to_vec();
        let v: Vec<f64> = e1.iter().zip(&e2).map(|(e1, e2)| 0.8 * e1 + 0.6 * e2).collect();
        let (y1, y2) = (1.0 + 127.0 * 0.64, 127.0 * 0.48);
        let m00 = -0.01;
        let m11 = (1.0 / 128.0 - 0.64 * m00) / (0.36 - 0.96 * y2 / y1);
        let m01 = -m11 * y2 / y1;
        let a = op([[m00, m01], [m01, m11]]);
        assert!(m00 * m11 < m01 * m01, "it buckles");
        assert!((dot(&v, &a(&v)) - 1.0 / 128.0).abs() < 1e-15, "the mode curves positively");
        let pairs = [(-127.0 / 128.0, v)];
        let lift = lifted(&a, &t, &pairs, 1.0).expect("not a buckle along the mode");
        assert_eq!(stable_at(4, &a, &lift, &|_| ()), Some(Ok(())), "built from b, it passes lifted");
        assert_eq!(stable_at(4, &a, &t, &|_| ()), Some(Err(())), "and not plain");
        assert_eq!(stable_at(4, &op([[1.0, 0.0], [0.0, -1.0]]), &t, &|_| ()), Some(Ok(())), "built from b, it passes plain");
    }

    #[test]
    fn the_direction_the_right_hand_side_holds_least_of_is_met() {
        let n = 40_000;
        let b = probe(n);
        let least = (0..n).min_by(|&i, &j| b[i].abs().total_cmp(&b[j].abs())).unwrap();
        let (part, length) = (b[least].abs(), dot(&b, &b).sqrt());
        assert!(part < 1e-5 * length / 20.0 && part > 10.0 * STABLE_SHARE * PROBE_DEVIATION, "{part:e} of {length}");
        let stable = |x: f64| stable_at(n, &springs(n, least, x), &cycle(n), &|_| ());
        assert_eq!(stable(1.0), Some(Err(())), "the loads buckle it");
        assert_eq!(stable(0.6), Some(Err(())), "and at 0.6 of them: its factor is 0.5");
        assert_eq!(stable(0.51), Some(Err(())), "and at 0.51, where its part grows slowest");
        assert_eq!(stable(0.45), Some(Ok(())), "and not at 0.45");
        for n in [100usize, 10_000, 1_000_000] {
            let b = probe(n);
            let spread = b.iter().sum::<f64>() / (n as f64).sqrt();
            let each = (dot(&b, &b) / n as f64).sqrt();
            assert!((each / PROBE_DEVIATION - 1.0).abs() < 0.1 && spread.abs() < 4.0 * PROBE_DEVIATION, "{n}: {each} each, {spread} along all alike");
        }
    }

    #[test]
    fn a_search_that_found_no_buckle_has_its_low_end_checked() {
        let n = 40_000;
        let stable = |x: f64| stable_at(n, &springs(n, 31_337, x), &cycle(n), &|_| ());
        assert_eq!(checked_low(f64::INFINITY, stable), (Some(0.390625), 0.78125, 9));
        let none = |x: f64| stable_at(n, &springs(n, n, x), &cycle(n), &|_| ());
        assert_eq!(checked_low(f64::INFINITY, none), (Some(100.0), f64::INFINITY, 1));
        assert_eq!(checked_low(0.45, stable), (Some(0.45), f64::INFINITY, 1));
        assert_eq!(checked_low(f64::INFINITY, |_| Some(Err(()))), (Some(0.0), 100.0 / 512.0, 10));
        assert_eq!(checked_low(f64::INFINITY, |_| None), (None, f64::INFINITY, 1));
        assert_eq!(finish_search(1.0, 0.0, None, stable), (0.390625, 0.78125, 9, None));
        assert_eq!(finish_search(1.0, 0.0, None, none), (100.0, f64::INFINITY, 1, None));
        let (_, _, checks, fail) = finish_search(1.0, 0.0, Some("failed".into()), |_| panic!("must not run check after failure"));
        assert_eq!(checks, 0);
        assert!(fail.is_some());
    }

    #[test]
    fn a_slow_search_still_halving_its_error_is_not_cut_short() {
        let m = 200;
        let stiff = move |i: usize| if i < m { 1.0 } else { 1.03 };
        let stiffness = move |v: &[f64]| -> Vec<f64> {
            (0..2 * m).map(|i| stiff(i) * (2.0 * v[i] - if !i.is_multiple_of(m) { v[i - 1] } else { 0.0 } - if i % m + 1 < m { v[i + 1] } else { 0.0 })).collect()
        };
        let kg = |v: &[f64]| -> Vec<f64> { v.iter().map(|v| -v).collect() };
        let cycle = move |rs: &[Vec<f64>]| -> Vec<Vec<f64>> { rs.iter().map(|r| r.iter().enumerate().map(|(i, r)| r / (2.0 * stiff(i))).collect()).collect() };
        let (nu, _, iterations, converged) = search(2 * m, &kg, &stiffness, &cycle, None);
        assert!(converged, "not resolved in {iterations} steps");
        // Softer strut: least stiffness eigenvalue 2 - 2 cos(pi / (m + 1)).
        let lowest = -1.0 / (2.0 - 2.0 * (std::f64::consts::PI / (m + 1) as f64).cos());
        assert!((nu[0] / lowest - 1.0).abs() <= BUCKLING_TOL, "{} against {lowest}", nu[0]);
    }

    #[test]
    fn a_residual_not_a_number_is_no_distance() {
        assert_eq!(distance(&[2.0, 0.0], &[2.0, 5.0]), 2.0);
        assert_eq!(distance(&[1.0], &[-1.0]), 0.0);
        assert!(distance(&[1.0, 1.0], &[1.0, f64::NAN]).is_nan());
        assert!(distance(&[1.0], &[f64::NEG_INFINITY]).is_nan());
        assert!(distance(&[1.0], &[f64::INFINITY]).is_nan());

        let n = 6;
        let stiffness = |v: &[f64]| v.to_vec();
        let kg = |v: &[f64]| v.iter().map(|x| -x).collect();
        let calls = std::cell::Cell::new(0usize);
        let nan_on_residual = |rs: &[Vec<f64>]| {
            let c = calls.get();
            calls.set(c + 1);
            if c == 0 { rs.to_vec() } else { rs.iter().map(|r| vec![f64::NAN; r.len()]).collect() }
        };
        let (_, _, it, converged) = search(n, &kg, &stiffness, &nan_on_residual, None);
        assert!(!converged, "NaN residual converged in {it} steps");
        assert_eq!(it, 1);

        let all_nan = |rs: &[Vec<f64>]| rs.iter().map(|r| vec![f64::NAN; r.len()]).collect();
        let (_, _, it, converged) = search(n, &kg, &stiffness, &all_nan, None);
        assert!(!converged, "empty Ritz block converged in {it} steps");
        assert_eq!(it, 1);
    }

    #[test]
    fn a_value_that_is_no_buckles_ends_no_search_early() {
        for steps in [1, BUCKLING_SEARCH - 1] {
            assert!(unresolved(-1.0, 1e-3, steps) <= 1.0, "a buckle's, resolved to a thousandth of itself, at step {steps}");
            assert!(unresolved(-1.0, 0.1, steps) > 1.0, "a buckle's, to a tenth, at step {steps}");
            for (nu, d) in [(1.0, 1e-3), (1.0, 0.0), (0.0, 0.0), (1e-4, 1e-4)] {
                assert!(unresolved(nu, d, steps) > 1.0, "{nu} to {d} at step {steps}");
            }
        }
        for (nu, d, stops) in [(1.0, 1e-3, true), (1e-4, 1e-3, true), (1e-4, 2e-3, false), (-1e-4, 5e-4, true), (-1e-3, 5e-4, false), (-1.0, 1e-3, true)] {
            assert_eq!(unresolved(nu, d, BUCKLING_SEARCH) <= 1.0, stops, "{nu} to {d}");
        }
    }

    #[test]
    fn a_weighted_start_skips_nearly_empty_local_modes() {
        // 40 solid dofs with a true buckling mode at nu = -0.025 (factor 40), plus 40 nearly-empty
        // sliver dofs with tiny stiffness 1e-6 and a cluster of local modes near nu = -0.0033 (factor 300).
        let (solid, slivers) = (40usize, 40usize);
        let n = solid + slivers;
        let k_diag: Vec<f64> = (0..n).map(|i| if i < solid { 1.0 } else { 1e-6 }).collect();
        // Smooth lowest mode on solid block: tridiagonal Laplacian + 0.05 shift, minimum lambda_K ~= 0.056.
        let stiffness = |v: &[f64]| -> Vec<f64> {
            (0..n)
                .map(|i| if i < solid { (2.05 * v[i] - if i > 0 { v[i - 1] } else { 0.0 } - if i + 1 < solid { v[i + 1] } else { 0.0 }) * k_diag[i] } else { k_diag[i] * v[i] })
                .collect()
        };
        let lam_min = 0.05 + 2.0 - 2.0 * (std::f64::consts::PI / (solid + 1) as f64).cos();
        let nu_true = -0.025;
        let kg = |v: &[f64]| -> Vec<f64> {
            (0..n)
                .map(|i| {
                    if i < solid {
                        nu_true * lam_min * v[i]
                    } else {
                        let local_nu = -0.0033 - 1e-5 * ((i - solid) as f64 / slivers as f64);
                        local_nu * k_diag[i] * v[i]
                    }
                })
                .collect()
        };
        let cycle = |rs: &[Vec<f64>]| -> Vec<Vec<f64>> { rs.iter().map(|r| r.iter().enumerate().map(|(i, &x)| x / if i < solid { 2.05 } else { k_diag[i] }).collect()).collect() };

        let (nu_plain, _, it_plain, conv_plain) = search(n, &kg, &stiffness, &cycle, None);
        let weights: Vec<f64> = (0..n).map(|i| if i < solid { 1.0 } else { k_diag[i] }).collect();
        let (nu_weighted, _, it_weighted, conv_weighted) = search(n, &kg, &stiffness, &cycle, Some(&weights));

        assert!(conv_weighted, "weighted search did not converge in {it_weighted} steps");
        assert!((nu_weighted[0] / nu_true - 1.0).abs() <= BUCKLING_TOL, "weighted got {}, want {nu_true}", nu_weighted[0]);
        // Unweighted search either locks onto the sliver local mode (|nu| << |nu_true|) or takes more steps.
        let plain_missed = !conv_plain || (nu_plain[0] / nu_true - 1.0).abs() > 0.1;
        assert!(plain_missed || it_weighted < it_plain, "plain: nu={} it={it_plain} conv={conv_plain}, weighted: nu={} it={it_weighted}", nu_plain[0], nu_weighted[0]);
    }

    #[test]
    fn nodal_volume_weights_material_side_and_suppresses_air_side() {
        let full = nodal_volume(&full_moments(), 2.0);
        for v in full {
            assert!((v - 1.0).abs() < 1e-14, "{full:?}");
        }
        // Thin sliver in xi_0 in [1 - eps, 1], full in xi_1, xi_2 in [-1, 1].
        let eps = 1e-2;
        let mut m = [0.0; 27];
        let x0 = 4.0 * eps;
        let x1 = 4.0 * eps * (1.0 - 0.5 * eps);
        m[0] = x0;
        m[1] = x1;
        let nv = nodal_volume(&m, 2.0);
        // Material-side nodes (i & 1 == 1) carry ~eps; air-side nodes (i & 1 == 0) carry O(eps^2).
        for i in 0..8 {
            if i & 1 == 1 {
                assert!(nv[i] > 0.9 * eps && nv[i] < 1.1 * eps, "node {i}: {}", nv[i]);
            } else {
                assert!(nv[i] < 0.01 * eps, "air-side node {i}: {}", nv[i]);
            }
        }
        // Extreme or non-finite scales and moments never produce NaN, Inf, or out-of-range volumes.
        for bad_size in [0.0, -1.0, f64::NAN, f64::INFINITY, 1e200] {
            assert_eq!(nodal_volume(&full_moments(), bad_size), [0.0; 8], "size={bad_size}");
        }
        let mut overflow = [0.0; 27];
        overflow[0] = f64::MAX;
        overflow[1] = f64::MAX;
        let nv_ov = nodal_volume(&overflow, 2.0);
        assert!(nv_ov.iter().all(|v| v.is_finite() && *v >= 0.0 && *v <= 1.0), "{nv_ov:?}");
        let mut nan_m = full_moments();
        nan_m[0] = f64::NAN;
        assert_eq!(nodal_volume(&nan_m, 2.0), [0.0; 8]);
    }

    #[test]
    fn start_weights_folds_hanging_nodes_floors_active_dofs_and_guards_extremes() {
        use crate::cells::{ALL, SimCell};

        let cell = |nodes: [u32; 8], level: u8, material: Option<[f64; 27]>| SimCell {
            idx: [0; 3],
            nodes,
            frac: 1.0,
            coef: 1.0,
            cut: u32::MAX,
            tape: None,
            mult: 1.0,
            nu: 0.3,
            mat: 0,
            material: material.map(Box::new),
            mask: ALL,
            level,
            sub: [0; 3],
            lam: None,
        };

        // 1. Conforming full-cell mesh (no cut cells, no hanging nodes) -> None.
        let conforming = System::new(3, vec![cell([0, 1, 2, 3, 4, 5, 6, 7], 0, None)], vec![], vec![], 8, &[], 0);
        assert!(start_weights(&conforming, &[1.0], 1.0).is_none());

        // 2. Cut-cell mesh: compressed full cell + zero-moment empty cut cell + sliver cut cell.
        // Active nodes with zero material volume are floored at START_WEIGHT_FLOOR (never zeroed).
        let eps = 1e-2;
        let mut sliver = [0.0; 27];
        sliver[0] = 4.0 * eps;
        sliver[1] = 4.0 * eps * (1.0 - 0.5 * eps);
        let cut_sys = System::new(
            3,
            vec![cell([0, 1, 2, 3, 4, 5, 6, 7], 0, None), cell([8, 9, 10, 11, 12, 13, 14, 15], 0, Some([0.0; 27])), cell([16, 17, 18, 19, 20, 21, 22, 23], 0, Some(sliver))],
            vec![],
            vec![],
            24,
            &[],
            0,
        );
        let w = start_weights(&cut_sys, &[2.0, 0.0, 0.0], 1.0).expect("cut-cell weights");
        assert_eq!(w.len(), 24 * 3);
        let solid_w = 1.0 + START_UNCOMPRESSED_FLOOR;
        assert!((w[0] - solid_w).abs() < 1e-14 && w[1] == w[0] && w[2] == w[0], "solid: {:?}", &w[0..3]);
        // Active node with zero material volume gets the positive floor, not 0.
        assert_eq!(w[8 * 3], START_WEIGHT_FLOOR);
        // Sliver material-side node (17, i=1) outweighs air-side node (16, i=0), which is floored/crushed.
        assert!(w[17 * 3] > 0.9 * eps * START_UNCOMPRESSED_FLOOR && w[17 * 3] < 1.1 * eps * START_UNCOMPRESSED_FLOOR);
        assert!(w[16 * 3] >= START_WEIGHT_FLOOR && w[16 * 3] < 1e-4 * solid_w, "air-side: {}", w[16 * 3]);

        // 3. Hanging-node / slave DOF folding across levels:
        // Coarse cell (level 0, nodes 0..8, uncompressed) + fine cell (level 1, nodes 8..16, compressed)
        // where slave node 8 is constrained to 0.5 * node 0 + 0.5 * node 1.
        let refined =
            System::new(3, vec![cell([0, 1, 2, 3, 4, 5, 6, 7], 0, None), cell([8, 9, 10, 11, 12, 13, 14, 15], 1, None)], vec![], vec![], 16, &[(8, vec![(0, 0.5), (1, 0.5)])], 0);
        let wr = start_weights(&refined, &[0.0, 1.0], 1.0).expect("refined weights");
        // Slave node 8 has all 3 DOFs zeroed after folding.
        assert_eq!(&wr[8 * 3..8 * 3 + 3], &[0.0, 0.0, 0.0]);
        // Master nodes 0 and 1 receive 0.5 * fine_vol (1/8 of coarse_vol) at weight (1 + floor):
        let want_master = (START_UNCOMPRESSED_FLOOR + 0.5 * 0.125 * (1.0 + START_UNCOMPRESSED_FLOOR)) / (1.0 + 0.5 * 0.125);
        for m in [0usize, 1] {
            for d in 0..3 {
                assert!((wr[m * 3 + d] - want_master).abs() < 1e-14, "master {m} dof {d}: {} vs {want_master}", wr[m * 3 + d]);
            }
        }
        // Uncoupled coarse node 2 keeps plain uncompressed weight; fine node 9 keeps compressed weight.
        assert!((wr[2 * 3] - START_UNCOMPRESSED_FLOOR).abs() < 1e-14);
        assert!((wr[9 * 3] - (1.0 + START_UNCOMPRESSED_FLOOR)).abs() < 1e-14);

        // 4. Extreme `h` is scale-invariant (no overflow/underflow); invalid `h` or lengths return None.
        for extreme_h in [1e200, 1e-200] {
            let we = start_weights(&refined, &[0.0, 1.0], extreme_h).expect("scale-invariant weights");
            assert_eq!(we, wr, "h={extreme_h}");
        }
        for bad_h in [0.0, -1.0, f64::NAN, f64::INFINITY] {
            assert!(start_weights(&cut_sys, &[2.0, 0.0, 0.0], bad_h).is_none(), "h={bad_h}");
        }
        assert!(start_weights(&cut_sys, &[1.0], 1.0).is_none(), "length mismatch");

        // 5. Non-finite compressive strain falls back cleanly to bounded finite occupancy-only weights.
        for bad_cs in [[1.0, f64::NAN, 0.0], [1.0, f64::INFINITY, 0.0], [1.0, f64::NEG_INFINITY, 0.0]] {
            let wf = start_weights(&cut_sys, &bad_cs, 1.0).expect("occupancy-only fallback");
            assert!(wf.iter().all(|v| v.is_finite() && *v >= 0.0 && *v <= 1.0 + START_UNCOMPRESSED_FLOOR), "{bad_cs:?}: {wf:?}");
            assert!((wf[0] - 1.0).abs() < 1e-14, "full cell gets occupancy 1.0: {}", wf[0]);
            assert_eq!(wf[8 * 3], START_WEIGHT_FLOOR);
        }

        // 6. Non-finite material moments or overflowing hang weights (including finite weights whose
        // folded accumulation overflows num and den to inf/inf) fall back cleanly to None.
        let mut inf_m = full_moments();
        inf_m[0] = f64::INFINITY;
        let bad_mat = System::new(3, vec![cell([0, 1, 2, 3, 4, 5, 6, 7], 0, Some(inf_m))], vec![], vec![], 8, &[], 0);
        assert!(start_weights(&bad_mat, &[1.0], 1.0).is_none());

        for bad_terms in [vec![(0, f64::INFINITY)], vec![(0, f64::MAX); 16]] {
            let bad_hang = System::new(3, vec![cell([0, 1, 2, 3, 4, 5, 6, 7], 0, None), cell([8, 9, 10, 11, 12, 13, 14, 15], 0, None)], vec![], vec![], 16, &[(8, bad_terms)], 0);
            assert!(start_weights(&bad_hang, &[0.0, 1.0], 1.0).is_none());
        }
    }

    #[test]
    fn a_buckles_low_end_is_floored_at_the_stopping_tolerance() {
        let ok = |_: f64| Some(Ok(()));
        // Any residual below BUCKLING_TOL * (-nu0) produces the same tolerance-floored low end,
        // eliminating O(BUCKLING_TOL) iteration-stopping jitter while staying strictly sound.
        let (low_a, fac_a, _, fail_a) = finish_search(-0.5, 1e-4, None, ok);
        let (low_b, fac_b, _, fail_b) = finish_search(-0.5, 4e-3, None, ok);
        let want = 1.0 / ((1.0 + BUCKLING_TOL) * 0.5);
        assert!(fail_a.is_none() && fail_b.is_none());
        assert_eq!(fac_a, 2.0);
        assert_eq!(fac_b, 2.0);
        assert!((low_a - want).abs() < 1e-15 && (low_b - want).abs() < 1e-15, "{low_a} vs {low_b} vs {want}");
        // Larger residual (> BUCKLING_TOL * -nu0) is preserved as-is.
        let (low_wide, _, _, _) = finish_search(-0.5, 0.1, None, ok);
        assert!((low_wide - 1.0 / 0.6).abs() < 1e-15, "{low_wide}");
        // NaN residual is never replaced by the tolerance floor.
        let (low_nan, _, checks_nan, fail_nan) = finish_search(-0.5, f64::NAN, Some("nan".into()), |_| panic!("must not run check"));
        assert!(low_nan.is_infinite() && checks_nan == 0 && fail_nan.is_some());
    }
}
