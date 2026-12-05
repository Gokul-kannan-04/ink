use crate::GRAIN;
use crate::cells::{ALPHA, place};
use crate::eigen::dense_sym_eigen;
use crate::mechanisms::rigid_mode;
use crate::numerics::dot;
use crate::occupancy::at_xi;
use crate::report::{NamedMessage, Subject};
use crate::system::System;
use ink_core::{V3, v3};
use rayon::prelude::*;

use super::assemble::{Mesh, Model};
use super::holds::Clamp;
use super::study::Study;
use super::{PENALTY, SolveError};

// Free motions Phi: penalty (u - Phi q - v)^T A (u - Phi q - v), q = C^+ (B^T u - Phi^T A v), B = A Phi,
// C = Phi^T A Phi, leaving A - B C^+ B^T: a low-rank -g g^T, g = B v / sqrt(l), per eigenpair of C.
// A distributing hold keeps the W-projection P onto S (rigid motions R less the free ones): energy
// (u - v)^T W P (u - v) / 2, a +g g^T per W-orthonormal motion of S.
pub(super) struct MeanHold {
    pub(super) held: Vec<(Vec<f64>, f64)>,
    pub(super) all: Vec<(f64, Vec<f64>)>,
    pub(super) basis: Vec<[f64; 6]>,
    pub(super) center: V3,
    pub(super) size: f64,
    pub(super) spring_total: f64,
    pub(super) even: f64,
}

// A distributing hold's interior weight matches its boundary's, capped by a rigid hold's penalty.
pub(super) fn mean_material(cl: &Clamp, even: f64) -> [f64; 64] {
    cl.spring.map_or([0.0; 64], |(beta, m)| m.map(|v| v * even.min(beta * PENALTY / ALPHA)))
}

pub(super) struct Freed {
    pub(super) fix: usize,
    pub(super) b: Vec<Vec<f64>>,
    pub(super) cpinv: Vec<f64>,
    pub(super) terms: std::ops::Range<usize>,
    /// Phi^T A v.
    pub(super) moved: Vec<f64>,
    pub(super) mean: Option<MeanHold>,
}

fn pseudoinverse(c: &[f64], k: usize, mut retain: impl FnMut(f64, &[f64])) -> Vec<f64> {
    let (vals, vecs) = dense_sym_eigen(c, k);
    let top = vals.iter().fold(0.0f64, |a, &v| a.max(v));
    let mut inverse = vec![0.0; k * k];
    for (col, &l) in vals.iter().enumerate().filter(|(_, l)| **l > 1e-12 * top) {
        let v: Vec<f64> = (0..k).map(|m| vecs[m * k + col]).collect();
        for i in 0..k {
            for j in 0..k {
                inverse[i * k + j] += v[i] * v[j] / l;
            }
        }
        retain(l, &v);
    }
    inverse
}

impl Model<'_> {
    pub(super) fn freeing(&self, sys: &System) -> Result<(Vec<Freed>, Vec<(f64, Vec<f64>)>), SolveError> {
        let Model { st, cells, holds, lent, mesh } = *self;
        let clamps = &holds.clamps;
        let Study { s, ne, h, ref grid, ref distributing, .. } = *st;
        let classified = &cells.classified;
        let Mesh { ref final_of, ref final_pos, ref clamp_cells, .. } = *mesh;
        let (mut freed, mut terms) = (Vec::new(), Vec::new());
        for (fi, fx) in s.fixes.iter().enumerate().filter(|(_, f)| !f.free.is_empty()) {
            let k = fx.free.len();
            let no_motion = |m: usize| {
                SolveError::named(
                    s,
                    NamedMessage::with_subject(
                        "fix '",
                        Subject::Fix(fi),
                        format!("': its free {} moves nothing the fix holds (its (dofs ...) leave that motion free already)", fx.free[m].describe()),
                    ),
                )
            };
            if distributing[fi] {
                let mine: Vec<(usize, usize)> = clamp_cells.iter().filter(|cc| clamps[cc.1].fix == fi).copied().collect();
                // Weight = boundary's + material's (equal in total, capped per volume by PENALTY). Boundary alone
                // can't tell a turn from a slide; unscaled, a thin slab's solve ran 55 vs 16 iterations.
                let total = |f: &dyn Fn(&Clamp) -> f64| mine.iter().map(|&(cell, ki)| sys.cells[cell].mult * f(&clamps[ki])).sum::<f64>();
                let spring_total = total(&|cl| cl.spring.map_or(0.0, |x| x.1.iter().sum()));
                let even = if spring_total > 0.0 { total(&|cl| cl.t.mass.iter().sum()) / spring_total } else { 0.0 };
                let material = |cl: &Clamp| mean_material(cl, even);
                let weight = |cl: &Clamp| -> (Vec<f64>, [f64; 64]) {
                    let (m, mut ww, mut mass) = (material(cl), cl.t.kww().to_vec(), cl.t.mass);
                    for ij in 0..64 {
                        mass[ij] += m[ij];
                        for d in (0..3).filter(|&d| fx.dofs[d]) {
                            ww[((ij / 8) * 3 + d) * ne + (ij % 8) * 3 + d] += m[ij];
                        }
                    }
                    (ww, mass)
                };
                let (mut wsum, mut cen, mut spread) = (0.0, [0.0; 3], 0.0);
                for pass in 0..2 {
                    for &(cell, ki) in &mine {
                        let (nodes, mult) = (sys.cells[cell].nodes, sys.cells[cell].mult);
                        for i in 0..8 {
                            let row = mult * weight(&clamps[ki]).1[i * 8..i * 8 + 8].iter().sum::<f64>();
                            let at = final_pos[nodes[i] as usize];
                            if pass == 0 {
                                wsum += row;
                                (0..3).for_each(|a| cen[a] += row * at[a]);
                            } else {
                                spread += row * (0..3).map(|a| (at[a] - cen[a]).powi(2)).sum::<f64>();
                            }
                        }
                    }
                    if pass == 0 {
                        if !(wsum > 0.0) {
                            return Err(SolveError::named(
                                s,
                                NamedMessage::with_subject("fix '", Subject::Fix(fi), "' holds nothing: its region's boundary with the part's free material is all other fixes'"),
                            ));
                        }
                        cen = cen.map(|v| v / wsum);
                    }
                }
                let size = (spread / wsum).sqrt().max(1e-6 * h);
                let (mut wr, mut g6, mut rv, mut c_all) = (vec![vec![0.0; sys.ndofs]; 6], [0.0; 36], [0.0; 6], vec![0.0; k]);
                for &(cell, ki) in &mine {
                    let t = &clamps[ki].t;
                    let (ww, mass) = weight(&clamps[ki]);
                    let (nodes, mult) = (sys.cells[cell].nodes, sys.cells[cell].mult);
                    let held = st.values_at(fx, &nodes.map(|n| final_pos[n as usize]));
                    let m = material(&clamps[ki]);
                    let mut gw = t.gw.clone();
                    for ij in 0..64 {
                        for d in (0..3).filter(|&d| fx.dofs[d]) {
                            gw[(ij / 8) * 3 + d] += m[ij] * held[ij % 8][d];
                        }
                    }
                    let r: Vec<Vec<f64>> = (0..6).map(|m| (0..ne).map(|i| rigid_mode(final_pos[nodes[i / 3] as usize], cen, size, m)[i % 3]).collect()).collect();
                    for m in 0..6 {
                        let wph: Vec<f64> = (0..ne).map(|i| (0..ne).map(|j| ww[i * ne + j] * r[m][j]).sum()).collect();
                        for (i, v) in wph.iter().enumerate() {
                            wr[m][nodes[i / 3] as usize * 3 + i % 3] += mult * v;
                        }
                        rv[m] += mult * dot(&r[m], &gw);
                        for m2 in 0..6 {
                            g6[m * 6 + m2] += mult * dot(&r[m2], &wph);
                        }
                    }
                    for (q, mo) in fx.free.iter().enumerate() {
                        let ph: Vec<V3> = nodes.iter().map(|&n| mo.at(final_pos[n as usize])).collect();
                        c_all[q] += mult * (0..64).map(|ij| mass[ij] * v3::dot(ph[ij / 8], ph[ij % 8])).sum::<f64>();
                    }
                }
                let a: Vec<[f64; 6]> = fx
                    .free
                    .iter()
                    .map(|mo| {
                        let t = mo.at(cen);
                        [t[0], t[1], t[2], mo.omega[0] * size, mo.omega[1] * size, mo.omega[2] * size]
                    })
                    .collect();
                let gram = |x: &[f64; 6], y: &[f64; 6]| (0..36).map(|ij| x[ij / 6] * g6[ij] * y[ij % 6]).sum::<f64>();
                if let Some(q) = (0..k).find(|&q| !(gram(&a[q], &a[q]) > 1e-9 * c_all[q])) {
                    return Err(no_motion(q));
                }
                let (vals, vecs) = dense_sym_eigen(&g6, 6);
                let top = vals.iter().fold(0.0f64, |a, &v| a.max(v));
                let kept: Vec<usize> = (0..6).filter(|&c| vals[c] > 1e-12 * top).collect();
                let n = kept.len();
                let to_y = |x: &[f64; 6]| -> Vec<f64> { kept.iter().map(|&c| vals[c].sqrt() * (0..6).map(|m| vecs[m * 6 + c] * x[m]).sum::<f64>()).collect() };
                let from_y = |y: &[f64]| -> [f64; 6] { std::array::from_fn(|m| kept.iter().zip(y).map(|(&c, y)| vecs[m * 6 + c] / vals[c].sqrt() * y).sum()) };
                let fy: Vec<Vec<f64>> = a.iter().map(to_y).collect();
                let mut cf = vec![0.0; k * k];
                for i in 0..k {
                    for j in 0..k {
                        cf[i * k + j] = dot(&fy[i], &fy[j]);
                    }
                }
                let mut perp: Vec<f64> = (0..n * n).map(|ij| if ij / n == ij % n { 1.0 } else { 0.0 }).collect();
                let cpinv = pseudoinverse(&cf, k, |l, v| {
                    let e: Vec<f64> = (0..n).map(|d| (0..k).map(|m| v[m] * fy[m][d]).sum::<f64>() / l.sqrt()).collect();
                    for ij in 0..n * n {
                        perp[ij] -= e[ij / n] * e[ij % n];
                    }
                });
                let term = |c: [f64; 6]| -> ((f64, Vec<f64>), f64) {
                    let mut g = vec![0.0; sys.ndofs];
                    for (m, wm) in wr.iter().enumerate().filter(|(m, _)| c[*m] != 0.0) {
                        g.par_iter_mut().with_min_len(GRAIN).zip(wm).for_each(|(g, w)| *g += c[m] * w);
                    }
                    ((1.0, g), (0..6).map(|m| c[m] * rv[m]).sum())
                };
                let (pv, pvecs) = if n > 0 { dense_sym_eigen(&perp, n) } else { (Vec::new(), Vec::new()) };
                let first_term = terms.len();
                let mut held = Vec::new();
                for col in (0..n).filter(|&col| pv[col] > 0.5) {
                    let (t, v) = term(from_y(&(0..n).map(|d| pvecs[d * n + col]).collect::<Vec<f64>>()));
                    held.push((t.1.clone(), v));
                    terms.push(t);
                }
                let basis: Vec<[f64; 6]> = (0..n).map(|d| from_y(&(0..n).map(|e| (e == d) as u8 as f64).collect::<Vec<f64>>())).collect();
                let all = sys.folded(basis.iter().map(|&c| term(c).0).collect());
                let (b, moved) = a
                    .iter()
                    .map(|&am| {
                        let ((_, g), v) = term(am);
                        (g, v)
                    })
                    .unzip();
                let mean = MeanHold { held, all, basis, center: cen, size, spring_total, even };
                freed.push(Freed { fix: fi, b, cpinv, moved, terms: first_term..terms.len(), mean: Some(mean) });
                continue;
            }
            let mut b = vec![vec![0.0; sys.ndofs]; k];
            let (mut c, mut c_all, mut moved) = (vec![0.0; k * k], vec![0.0; k], vec![0.0; k]);
            // B = -uw Phi, C = Phi^T ww Phi.
            for &(cell, ki) in clamp_cells.iter().filter(|cc| clamps[cc.1].fix == fi) {
                let t = &clamps[ki].t;
                let (nodes, mult) = (sys.cells[cell].nodes, sys.cells[cell].mult);
                let (uw, ww, gw, mass) = (&t.kuw(), t.kww(), &t.gw, &t.mass);
                let phi: Vec<Vec<f64>> = fx.free.iter().map(|mo| nodes.iter().flat_map(|&n| mo.at(final_pos[n as usize])).collect()).collect();
                for (m, ph) in phi.iter().enumerate() {
                    moved[m] += mult * ph.iter().zip(gw).map(|(p, g)| p * g).sum::<f64>();
                    let bph: Vec<f64> = (0..ne).map(|r| -(0..ne).map(|q| uw[r * ne + q] * ph[q]).sum::<f64>()).collect();
                    let wph: Vec<f64> = (0..ne).map(|r| (0..ne).map(|q| ww[r * ne + q] * ph[q]).sum()).collect();
                    for (r, v) in bph.iter().enumerate() {
                        b[m][nodes[r / 3] as usize * 3 + r % 3] += mult * v;
                    }
                    for (m2, ph2) in phi.iter().enumerate() {
                        c[m * k + m2] += mult * ph2.iter().zip(&wph).map(|(p, q)| p * q).sum::<f64>();
                    }
                    c_all[m] += mult * (0..64).map(|ij| mass[ij] * (0..3).map(|d| ph[(ij / 8) * 3 + d] * ph[(ij % 8) * 3 + d]).sum::<f64>()).sum::<f64>();
                }
            }
            for l in lent.iter().filter(|l| l.fix == fi) {
                let (ctr, size) = place(grid, &classified[l.from]);
                let nodes = sys.cells[final_of[l.to] as usize].nodes;
                for (m, mo) in fx.free.iter().enumerate() {
                    let ph = mo.at(at_xi(ctr, size, l.t.xi));
                    for col in 0..ne {
                        b[m][nodes[col / 3] as usize * 3 + col % 3] -= self.lent_scale(sys, l) * l.w * (0..3).map(|a| l.pf[a * ne + col] * ph[a]).sum::<f64>();
                    }
                }
            }
            if let Some(m) = (0..k).find(|&m| !(c[m * k + m] > 1e-9 * c_all[m])) {
                return Err(no_motion(m));
            }
            let first_term = terms.len();
            let cpinv = pseudoinverse(&c, k, |l, v| {
                let mut g = vec![0.0; sys.ndofs];
                for (bm, vm) in b.iter().zip(v) {
                    g.par_iter_mut().with_min_len(GRAIN).zip(bm).for_each(|(g, b)| *g += b * vm / l.sqrt());
                }
                terms.push((-1.0, g));
            });
            freed.push(Freed { fix: fi, b, cpinv, moved, terms: first_term..terms.len(), mean: None });
        }
        Ok((freed, terms))
    }
}

pub(super) fn free_supports(model: &Model, sys: &mut System, f: &mut [f64]) -> Result<Vec<Freed>, SolveError> {
    let (freed, terms) = model.freeing(sys)?;
    sys.lowrank = sys.folded(terms);
    for fr in &freed {
        if let Some(mean) = &fr.mean {
            for (g, v) in &mean.held {
                f.par_iter_mut().with_min_len(GRAIN).zip(g).for_each(|(f, g)| *f += v * g);
            }
            continue;
        }
        let k = fr.b.len();
        for (i, bi) in fr.b.iter().enumerate() {
            let w: f64 = (0..k).map(|j| fr.cpinv[i * k + j] * fr.moved[j]).sum();
            if w != 0.0 {
                f.iter_mut().zip(bi).for_each(|(f, b)| *f -= w * b);
            }
        }
    }
    Ok(freed)
}
