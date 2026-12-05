use crate::eigen::{lobpcg, unit_peak};
use crate::multigrid::{Multigrid, pcg};
use crate::numerics::dot;
use crate::system::System;
use crate::{MAX_ITER, MODAL_ITER};
use ink_core::{V3, v3};
use rayon::prelude::*;

use super::SolveError;
use super::assemble::{Mesh, Model};
use super::rigid::Rigid;
use super::study::Study;

pub(super) struct Rhs {
    pub(super) f: Vec<f64>,
    pub(super) f_held: Vec<f64>,
    pub(super) f_loads: Vec<f64>,
}

pub(super) struct Modes {
    pub(super) modes_out: Vec<(f64, [f64; 6])>,
    pub(super) rigid_modes: usize,
    pub(super) mass_kg: f64,
    pub(super) modal_u: Option<Vec<f64>>,
    pub(super) mode_shapes: Vec<Vec<f64>>,
    pub(super) modal_iters: usize,
    pub(super) modal_ok: bool,
}

pub(super) struct Run {
    pub(super) x: Vec<f64>,
    pub(super) iters: usize,
    pub(super) res: f64,
    pub(super) history: Vec<(f64, f64)>,
    pub(super) peak_time: Option<f64>,
    pub(super) peak: Option<(f64, f64, V3)>,
    pub(super) time_levels: Vec<(usize, f64, f64)>,
}

impl Run {
    pub(super) fn new(ndofs: usize) -> Self {
        Run { x: vec![0.0; ndofs], iters: 0, res: 0.0, history: Vec::new(), peak_time: None, peak: None, time_levels: Vec::new() }
    }
}

/// The lowest modes of K x = w^2 M x, mass-orthogonal to the free rigid motions.
pub(super) fn modal(model: &Model, sys: &System, mg: &Multigrid, rigid: &Rigid) -> Result<Modes, SolveError> {
    let Study { s, ndof, .. } = *model.st;
    let Mesh { nn, ref final_pos, .. } = *model.mesh;
    if s.modes == 0 {
        return Ok(Modes { modes_out: Vec::new(), rigid_modes: 0, mass_kg: 0.0, modal_u: None, mode_shapes: Vec::new(), modal_iters: 0, modal_ok: true });
    }
    let rho = s.density.as_ref().ok_or("modal analysis needs (density ...) in (elastic ...)")?;
    // Lumped mass in tonnes (consistent with N, mm, s).
    let parts: Vec<([f64; 8], f64)> = sys.cells.par_iter().map(|c| model.sample_cell(c, None, Some(rho))).collect();
    let share = model.held_share(&sys.cells);
    let (mut m, mut mdiag) = (vec![0.0; nn], vec![0.0; sys.ndofs]);
    for (ci, (c, (nodal, _))) in sys.cells.iter().zip(&parts).enumerate() {
        let held = share.get(&ci);
        for k in 0..8 {
            m[c.nodes[k] as usize] += nodal[k] * 1e-12;
            for d in 0..ndof {
                mdiag[c.nodes[k] as usize * ndof + d] += nodal[k] * 1e-12 * (1.0 - held.map_or(0.0, |h| h[k][d]));
            }
        }
    }
    sys.fold(&mut m, 1);
    sys.fold(&mut mdiag, ndof);
    let total_mass: f64 = m.iter().sum();
    let mass_kg = total_mass * 1e3;
    // No mass floor: it makes nearly empty cells ring low as their void stiffness vanishes. Massless
    // directions are excluded by the Ritz mass Gram matrix.
    mdiag.iter_mut().for_each(|m| *m = m.max(0.0));
    if total_mass <= 0.0 || !mdiag.iter().any(|&m| m > 0.0) {
        return Err("modal analysis needs positive mass on degrees of freedom left free by the supports".into());
    }
    let hanging = |i: usize| !sys.hang_of.is_empty() && sys.hang_of[i / ndof] != u32::MAX;
    let mdot = |a: &[f64], b: &[f64]| -> f64 { a.iter().zip(b).zip(&mdiag).map(|((x, y), m)| x * y * m).sum() };
    let mut free: Vec<Vec<f64>> = Vec::new();
    for g in &rigid.holds {
        let mut y: Vec<f64> = g.iter().enumerate().map(|(i, v)| if hanging(i) { 0.0 } else { *v }).collect();
        let own = mdot(&y, &y);
        // Twice, for what rounding leaves of the earlier ones.
        for _ in 0..2 {
            for q in &free {
                let c = mdot(&y, q);
                y.iter_mut().zip(q).for_each(|(y, q)| *y -= c * q);
            }
        }
        let left = mdot(&y, &y);
        if left > 1e-10 * own {
            let k = 1.0 / left.sqrt();
            free.push(y.iter().map(|v| v * k).collect());
        }
    }
    let rigid_modes = free.len();
    // Hanging dofs are no unknowns, though the coarsest grid's factor holds them at 1.
    let precond = |r: &[Vec<f64>]| {
        let mut z = mg.vcycle_each(sys, r);
        if !sys.hang_of.is_empty() {
            z.iter_mut().flatten().enumerate().filter(|(i, _)| hanging(*i % sys.ndofs)).for_each(|(_, v)| *v = 0.0);
        }
        z
    };
    // Without `rigid`'s rest-holding terms (kept in the preconditioner, which they make SPD): they would
    // stiffen every mode not orthogonal to them in their own weighting.
    let holding = &sys.lowrank[rigid.support_terms..];
    let stiffness = |v: &[f64]| {
        let mut o = vec![0.0; v.len()];
        sys.apply(v, &mut o);
        for (w, h) in holding {
            let c = w * dot(h, v);
            o.par_iter_mut().zip(h).for_each(|(o, h)| *o -= c * h);
        }
        o
    };
    let mass = |v: &[f64]| v.par_iter().zip(&mdiag).map(|(x, m)| x * m).collect();
    // Residual in the dual stiffness norm (via the multigrid correction) over the mode's energy, which
    // for a unit-mass Ritz vector is its eigenvalue.
    let error = |lambda: f64, r: &[f64], z: &[f64], _: &[f64]| {
        let relative = dot(r, z) / lambda;
        if lambda > 0.0 && relative.is_finite() && relative >= 0.0 { relative.sqrt() / 1e-4 } else { f64::INFINITY }
    };
    // Start from mass-proportional body forces: equal nodal forces let near-massless slivers dominate.
    let (vals, vecs, iters_used, modal_converged) = lobpcg(sys.ndofs, &stiffness, &mass, &precond, (s.modes, s.modes), &error, MODAL_ITER, &free, Some(&mdiag));
    let modal_ok = modal_converged && vals.len() == s.modes;
    // Effective mass fractions along translations x y z, then rotations about the centre of mass.
    let com: V3 = std::array::from_fn(|k| m.iter().zip(final_pos).map(|(m, p)| m * p[k]).sum::<f64>() / total_mass);
    let rigid: Vec<Vec<f64>> = (0..6)
        .map(|r| {
            let mut v = vec![0.0; sys.ndofs];
            for n in 0..nn {
                let q: V3 = std::array::from_fn(|k| final_pos[n][k] - com[k]);
                let e: V3 = std::array::from_fn(|k| (k == r % 3) as u8 as f64);
                let w = if r < 3 { e } else { v3::cross(e, q) };
                for d in 0..3 {
                    v[n * ndof + d] = w[d];
                }
            }
            v
        })
        .collect();
    let rmr: Vec<f64> = rigid.iter().map(|r| mdot(r, r)).collect();
    let modes_out = vals
        .iter()
        .zip(&vecs)
        .map(|(lam, x)| {
            let xmx = mdot(x, x);
            let frac: [f64; 6] = std::array::from_fn(|r| {
                let g = mdot(x, &rigid[r]);
                g * g / xmx / rmr[r].max(1e-300)
            });
            (lam.max(0.0).sqrt() / (2.0 * std::f64::consts::PI), frac)
        })
        .collect();
    let mode_shapes: Vec<Vec<f64>> = vecs
        .into_iter()
        .map(|mut x| {
            sys.expand(&mut x, ndof);
            unit_peak(x, nn)
        })
        .collect();
    let modal_u = mode_shapes.first().cloned();
    Ok(Modes { modes_out, rigid_modes, mass_kg, modal_u, mode_shapes, modal_iters: iters_used, modal_ok })
}

/// Held values lifted onto held dofs. Solving from them measures the residual against the solution's
/// forces, not the penalty RHS beta A v (~PENALTY times larger).
pub(super) fn lift(model: &Model, sys: &System) -> Vec<Option<f64>> {
    let Study { s, ndof, .. } = *model.st;
    let (clamps, clamp_cells) = (&model.holds.clamps, &model.mesh.clamp_cells);
    let (mut num, mut den) = (vec![0.0; sys.ndofs], vec![0.0; sys.ndofs]);
    for &(cell, k) in clamp_cells.iter().filter(|c| s.fixes[clamps[c.1].fix].film.is_none()) {
        let (cl, nodes) = (&clamps[k], sys.cells[cell].nodes);
        for i in 0..8 {
            let row: f64 = cl.t.mass[i * 8..i * 8 + 8].iter().sum();
            for d in (0..ndof).filter(|&d| s.fixes[cl.fix].dofs[d]) {
                num[nodes[i] as usize * ndof + d] += cl.t.lift[i * ndof + d];
                den[nodes[i] as usize * ndof + d] += row;
            }
        }
    }
    num.iter().zip(&den).map(|(n, d)| (*d > 0.0).then(|| n / d)).collect()
}

pub(super) fn solve_static(sys: &System, mg: &Multigrid, f: &[f64], lift: &[Option<f64>], tol: f64, run: &mut Run) {
    let Run { ref mut x, ref mut iters, ref mut res, .. } = *run;
    let lift: Vec<f64> = lift.iter().map(|v| v.unwrap_or(0.0)).collect();
    let mut ax = vec![0.0; sys.ndofs];
    sys.apply(&lift, &mut ax);
    let b: Vec<f64> = f.iter().zip(&ax).map(|(f, a)| f - a).collect();
    let precond = |r: &[f64]| mg.vcycle(0, sys, r);
    let (it, r) = pcg(sys, &[], &precond, &b, x, tol, MAX_ITER);
    (*iters, *res) = (*iters + it, r);
    x.iter_mut().zip(&lift).for_each(|(x, l)| *x += l);
}
