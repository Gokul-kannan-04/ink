use crate::Physics;
use crate::cells::{SimCell, rounded};
use crate::mechanisms::{driven_failure, free_rigid_motions, rigid_mode};
use crate::numerics::dot;
use crate::system::System;
use ink_core::{V3, v3};
use ink_kernel::mesh::find;
use rayon::prelude::*;

use super::SolveError;
use super::assemble::{Mesh, Model};
use super::holds::Clamp;
use super::study::Study;

pub(super) struct Rigid {
    /// Each node's piece, and the pieces' centroids and sizes (elastic only).
    pub(super) pieces: Option<(Vec<usize>, Vec<V3>, Vec<f64>)>,
    pub(super) holds: Vec<Vec<f64>>,
    pub(super) rotations: Vec<usize>,
    pub(super) support_terms: usize,
}

/// Loads driving a free rigid motion have no static solution and are refused; balanced loads leave it
/// held at rest by a term in it alone (the stiffness does not see a rigid motion).
pub(super) fn rigid(model: &Model, sys: &mut System, f: &[f64], parent: &mut [u32]) -> Result<(Rigid, Vec<String>), SolveError> {
    anchored(model, sys)?;
    let pieces = rigid_pieces(model, parent);
    let support_terms = sys.lowrank.len();
    let (holds, warnings, rotations) = mechanisms(model, &pieces, sys, &model.holds.clamps, f, &[])?;
    sys.hold(&holds);
    Ok((Rigid { pieces, holds, rotations, support_terms }, warnings))
}

/// Every piece of free material (joined through cells with free material only) needs a hold of its own
/// beyond the held-node springs: a bar hung on those alone read 1,507 mm for 0.19, "converged".
fn anchored(model: &Model, sys: &System) -> Result<(), SolveError> {
    let Model { st, holds, lent, mesh, .. } = *model;
    let Study { s, ndof, ref distributing, .. } = *st;
    let clamps = &holds.clamps;
    let Mesh { ref held_geometry, nn, ref hang, ref clamp_cells, ref final_of, ref final_pos, .. } = *mesh;
    if matches!(s.physics, Physics::Elastic { .. }) || s.transient.is_none() {
        let springy = |i: usize| held_geometry[i].as_deref().is_some_and(|g| g.0[0] == 0.0 && (0..ndof).all(|d| g.2[d] && g.1[d][0] == 0.0));
        let mut up: Vec<u32> = (0..nn as u32).collect();
        for c in sys.cells.iter().enumerate().filter(|(i, _)| !springy(*i)).map(|x| x.1) {
            for &n in &c.nodes[1..] {
                let (a, b) = (find(&mut up, c.nodes[0]), find(&mut up, n));
                up[a as usize] = b;
            }
        }
        for (n, masters) in hang.iter() {
            for (m, _) in masters {
                let (a, b) = (find(&mut up, *n), find(&mut up, *m));
                up[a as usize] = b;
            }
        }
        let mut held = std::collections::HashMap::new();
        for (i, c) in sys.cells.iter().enumerate().filter(|(i, _)| !springy(*i)) {
            held.entry(find(&mut up, c.nodes[0])).or_insert((false, i));
        }
        for &(cell, k) in clamp_cells.iter().filter(|cc| !springy(cc.0)) {
            let cl = &clamps[k];
            let r = find(&mut up, sys.cells[cell].nodes[0]);
            let most = cl.t.kh.iter().fold(0.0f64, |m, v| m.max(v.abs()));
            let mut own = cl.t.kh.clone();
            if let Some(spring) = &cl.spring {
                unsprung(&mut own, spring, &s.fixes[cl.fix].dofs, ndof);
            }
            if own.iter().any(|v| v.abs() > 1e-9 * most) || distributing[cl.fix] && cl.t.mass.iter().any(|v| *v != 0.0) {
                held.entry(r).or_insert((false, cell)).0 = true;
            }
        }
        // A lent traction holds the lender's material (its own cell may hold none free).
        for l in lent.iter() {
            let cell = final_of[l.to] as usize;
            held.entry(find(&mut up, sys.cells[cell].nodes[0])).or_insert((false, cell)).0 = true;
        }
        let free = s.modes > 0 && s.fixes.is_empty();
        if let Some(&(_, cell)) = held.values().filter(|h| !h.0 && !free).min_by_key(|h| h.1) {
            let what = if matches!(s.physics, Physics::Heat) { "temperature" } else { "place" };
            return Err(format!(
                "nothing holds the {what} of the part's material about {:?} mm: no fix's edge lies in it (nor a face fix, a mirror or a film on it): give a fix a region whose edge lies in the part's material; where a hold leaves a sliver of the part free beyond it, extend the hold to the face; or refine (res r)",
                rounded(final_pos[sys.cells[cell].nodes[0] as usize])
            )
            .into());
        }
    }
    Ok(())
}

fn unsprung(a: &mut [f64], (beta, m): &(f64, [f64; 64]), dofs: &[bool; 3], ndof: usize) {
    let ne = 8 * ndof;
    for (ij, v) in m.iter().enumerate() {
        for d in (0..ndof).filter(|&d| dofs[d]) {
            a[((ij / 8) * ndof + d) * ne + (ij % 8) * ndof + d] -= beta * v;
        }
    }
}

fn rigid_pieces(model: &Model, parent: &mut [u32]) -> Option<(Vec<usize>, Vec<V3>, Vec<f64>)> {
    let Study { s, h, .. } = *model.st;
    let Mesh { nn, ref remap, ref final_pos, .. } = *model.mesh;
    matches!(s.physics, Physics::Elastic { .. }).then(|| {
        let mut roots = std::collections::HashMap::new();
        let mut comp_of = vec![0usize; nn];
        for (old, &new) in remap.iter().enumerate().filter(|(_, n)| **n != u32::MAX) {
            let r = find(parent, old as u32);
            let k = roots.len();
            comp_of[new as usize] = *roots.entry(r).or_insert(k);
        }
        let nc = roots.len();
        let mut cent = vec![[0.0; 3]; nc];
        let mut count = vec![0.0; nc];
        for (p, &c) in final_pos.iter().zip(&comp_of) {
            (0..3).for_each(|k| cent[c][k] += p[k]);
            count[c] += 1.0;
        }
        cent.iter_mut().zip(&count).for_each(|(c, n)| *c = c.map(|v| v / n));
        let mut size = vec![h; nc];
        for (p, &c) in final_pos.iter().zip(&comp_of) {
            size[c] = size[c].max(((0..3).map(|k| (p[k] - cent[c][k]).powi(2)).sum::<f64>()).sqrt());
        }
        (comp_of, cent, size)
    })
}

pub(super) fn mechanisms(
    model: &Model,
    pieces: &Option<(Vec<usize>, Vec<V3>, Vec<f64>)>,
    sys: &System,
    clamps: &[Clamp],
    f: &[f64],
    reversed: &[bool],
) -> Result<(Vec<Vec<f64>>, Vec<String>, Vec<usize>), String> {
    let Study { s, ref distributing, .. } = *model.st;
    let Mesh { ref final_pos, ref clamp_cells, .. } = *model.mesh;
    let Some((comp_of, cent, size)) = &pieces else { return Ok(Default::default()) };
    let nc = cent.len();
    // Scatter in input order: a rayon fold/reduce regroups the sums by schedule, and the null-space
    // vectors they give set the mechanism's stabilisation.
    let parts: Vec<(usize, [f64; 36], f64)> = clamp_cells
        .par_iter()
        .map(|&(cell, k)| {
            let cl = &clamps[k];
            let nodes = sys.cells[cell].nodes;
            let c = comp_of[nodes[0] as usize];
            let mut a = if distributing[cl.fix] { vec![0.0; 576] } else { cl.t.kh.clone() };
            // A symmetry plane holds by its penalty alone: its mass, on the axes it leaves free.
            if reversed.get(cl.fix) == Some(&true) {
                for i in 0..8 {
                    for j in 0..8 {
                        for d in 0..3 {
                            a[(i * 3 + d) * 24 + j * 3 + d] = if s.fixes[cl.fix].dofs[d] { 0.0 } else { cl.t.mass[i * 8 + j] };
                        }
                    }
                }
            }
            // Held-node springs don't count: a body only they hold is free (counted, a bar read 8,007 mm
            // long for 0.1995, "converged").
            let mut mass: f64 = cl.t.mass.iter().sum();
            if let Some(spring) = cl.spring.as_ref().filter(|_| !distributing[cl.fix]) {
                unsprung(&mut a, spring, &s.fixes[cl.fix].dofs, 3);
                spring.1.iter().for_each(|v| mass -= spring.0 * v);
            }
            let r: Vec<f64> = (0..144).map(|ip| rigid_mode(final_pos[nodes[ip / 18] as usize], cent[c], size[c], ip % 6)[(ip / 6) % 3]).collect();
            let ar: Vec<f64> = (0..144).map(|ip| (0..24).map(|j| a[(ip / 6) * 24 + j] * r[j * 6 + ip % 6]).sum()).collect();
            let block = std::array::from_fn(|pq| (0..24).map(|i| r[i * 6 + pq / 6] * ar[i * 6 + pq % 6]).sum::<f64>());
            (c, block, mass.max(0.0))
        })
        .collect();
    let (mut blocks, mut scale) = (vec![[0.0; 36]; nc], vec![0.0; nc]);
    for (c, block, s) in parts {
        blocks[c].iter_mut().zip(block).for_each(|(x, y)| *x += y);
        scale[c] += s;
    }
    // A piece only springs hold has zero scale.
    scale.iter_mut().for_each(|s| {
        if !(*s > 0.0) {
            *s = 1.0;
        }
    });
    let (mut holds, mut warnings) = (Vec::new(), Vec::new());
    let (mut rotations, mut free) = (Vec::new(), Vec::new());
    for (what, g, turns) in free_rigid_motions(final_pos, comp_of, cent, size, &blocks, &scale, &sys.lowrank) {
        // Grid sampling leaves balanced loads ~5e-5 of their nodewise work; under 1e-3 is balanced (a pin
        // with friction 0.001). Loads square to the motion count for nothing (floor 1e-6 of |f||g|).
        if turns {
            rotations.push(holds.len());
        }
        let work = dot(f, &g);
        let along: f64 = f.chunks(3).zip(g.chunks(3)).map(|(a, b)| (a[0] * b[0] + a[1] * b[1] + a[2] * b[2]).abs()).sum();
        let most: f64 = f.chunks(3).zip(g.chunks(3)).map(|(a, b)| v3::norm([a[0], a[1], a[2]]) * v3::norm([b[0], b[1], b[2]])).sum();
        let spread = along.max(1e-6 * most);
        let drives = work.abs() > 1e-3 * spread;
        let unit = if what.starts_with("turn") { "N mm about its axis" } else { "N along it" };
        // A modal study's free motion is a 0 Hz mode, projected out of the elastic ones.
        if s.modes > 0 {
            free.push(what);
            holds.push(g);
            continue;
        }
        if drives {
            return Err(driven_failure(&what, work, unit));
        }
        warnings.push(format!(
            "the supports leave the part free to {what}: a mechanism; the loads do not drive it ({:.3e} {unit}, \
                 {:.1e} of their work on it node by node), so it is held at rest: the displacement shown has none of it \
                 (its share, each node weighted by its stiffness, is zero)",
            work,
            work.abs() / spread.max(1e-300)
        ));
        holds.push(g);
    }
    if !free.is_empty() {
        let n = free.len();
        let (s_, it) = if n == 1 { ("", "it") } else { ("s", "them") };
        warnings.push(if s.fixes.is_empty() {
            format!("nothing holds the part, free to {}: {n} rigid motion{s_}, at 0 Hz, left out of the modes, which are its elastic modes alone", free.join("; "))
        } else {
            format!(
                "the supports leave the part free to {}: {n} rigid motion{s_}, at 0 Hz, left out of the modes, which are its elastic modes alone; a (min-frequency ...) claim counts {it} unless it says (excluding rigid-motions)",
                free.join("; ")
            )
        });
    }
    Ok((holds, warnings, rotations))
}

pub(super) fn node_reliable(model: &Model, sys: &System) -> Vec<bool> {
    let Study { s, ctx, .. } = *model.st;
    let Mesh { nn, ref final_pos, .. } = *model.mesh;
    let mut support = vec![0.0f64; nn];
    for c in &sys.cells {
        for &n in &c.nodes {
            support[n as usize] += c.frac;
        }
    }
    let mut node_cell: Vec<Option<u32>> = vec![None; nn];
    let mut on_full = vec![false; nn];
    // A cell whole but for rounding is whole (a face on a cell plane read nodes +8.9e-16 outside).
    for (ci, c) in sys.cells.iter().enumerate() {
        for &n in &c.nodes {
            if c.frac > 1.0 - 1e-9 {
                on_full[n as usize] = true;
            } else {
                node_cell[n as usize].get_or_insert(ci as u32);
            }
        }
    }
    (0..nn)
        .into_par_iter()
        .map(|n| {
            // A full cell's corner reads its own field however few cells meet there.
            if on_full[n] {
                return true;
            }
            if support[n] < 2.0 {
                return false;
            }
            let tape = node_cell[n].and_then(|ci| sys.cells[ci as usize].tape.as_deref()).unwrap_or(&s.shape);
            crate::eval::eval_point(tape, ctx, final_pos[n]) <= 0.0
        })
        .collect()
}

impl Model<'_> {
    /// Held material's share of each cell's nodes: its mass and heat capacity move with the hold, so
    /// neither counts in a mode or time step (else nodes held by ALPHA's spring alone ring).
    pub(super) fn held_share(&self, cells: &[SimCell]) -> std::collections::HashMap<usize, [[f64; 3]; 8]> {
        let ndof = self.st.ndof;
        let (clamps, clamp_cells) = (&self.holds.clamps, &self.mesh.clamp_cells);
        let mut out = std::collections::HashMap::new();
        for &(cell, k) in clamp_cells.iter() {
            let cl = &clamps[k];
            if cl.hn.iter().flatten().all(|v| *v == 0.0) {
                continue;
            }
            let e = out.entry(cell).or_insert([[0.0; 3]; 8]);
            for i in 0..8 {
                for d in 0..ndof {
                    e[i][d] += cl.hn[d][i];
                }
            }
        }
        for (&cell, held) in &mut out {
            let (vol, _) = self.sample_cell(&cells[cell], None, None);
            for (held, vol) in held.iter_mut().zip(vol) {
                for h in &mut held[..ndof] {
                    // Extrapolated shape functions can make both integrals negative; clamp the ratio to [0, 1]
                    // so subtracting held capacity cannot amplify roundoff.
                    *h = if vol != 0.0 { h.clamp(vol.min(0.0), vol.max(0.0)) / vol } else { 0.0 };
                }
            }
        }
        out
    }
}
