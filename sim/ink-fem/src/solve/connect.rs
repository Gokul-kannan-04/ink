use crate::cells::{K, MIN_FRACTION, cell_box, face_neighbours, place, rounded};
use crate::occupancy::at_xi;
use crate::report::{Actor, HeldIssue, Incomplete, Warning};
use crate::surface::{KeptPiece, enclosed_apart};
use crate::{Boundary, RegionSel};
use ink_core::{V3, interval};
use ink_kernel::mesh::find;

use super::held::{HeldCells, ThinLip};
use super::holds::Holds;
use super::settle::Cells;
use super::study::Study;

#[derive(Clone)]
pub(super) struct Pieces {
    pub(super) parent: Vec<u32>,
    /// Pieces nothing holds, solved as insulated (transient heat).
    pub(super) insulated: std::collections::HashSet<u32>,
    pub(super) keep: Vec<bool>,
    pub(super) dropped_cells: usize,
    pub(super) dropped_volume: f64,
    pub(super) dropped_at: Option<V3>,
    pub(super) incomplete: Vec<Incomplete>,
    pub(super) duplicate_cut: Vec<bool>,
    pub(super) idle: Vec<Warning>,
    pub(super) insulated_notes: Vec<(f64, V3)>,
}

pub(super) fn connect(st: &Study, cells: &Cells, holds: &Holds, held: &HeldCells, missed_at: Option<(V3, String)>) -> Pieces {
    let Study { s, ctx, ndof, ref mirrors, ref grid, .. } = *st;
    let Cells { ref classified, ref cell_nodes, ref node_idx, ref hang, .. } = *cells;
    let slivers_left = &cells.slivers.left;
    let Holds { ref clamps, ref film_points, .. } = *holds;
    let HeldCells { ref free_material, shared_hold, .. } = *held;
    let (thin_lip, absorbed_note) = (held.thin_lip.clone(), held.absorbed_note.clone());
    let classified_at = |idx: [i64; 3]| cells.classified_at(st, idx);

    // A fix duplicates a mirror where it meets the mirror's material trace; a volume hold extruded across
    // the cut stays a physical end restraint, while a normal contact holds the surface itself.
    let mut duplicate_cut = vec![false; s.fixes.len()];
    for &(axis, at) in mirrors {
        let cut_cells: std::collections::HashSet<_> = clamps.iter().filter(|cl| s.fixes[cl.fix].boundary == Boundary::Mirror { axis, at }).map(|cl| cl.cell).collect();
        for cl in clamps.iter().filter(|cl| cut_cells.contains(&cl.cell)) {
            let fx = &s.fixes[cl.fix];
            if duplicate_cut[cl.fix] || fx.boundary != Boundary::Unspecified || !(fx.normal || fx.dofs[axis]) {
                continue;
            }
            let (ctr, size) = place(grid, &classified[cl.cell]);
            let mut face = cell_box(ctr, size);
            face[axis] = interval::I::point(at);
            duplicate_cut[cl.fix] = match &fx.region {
                RegionSel::Field(t) => (fx.normal || t.space_read()[axis]) && fx.region.touches_plane(ctx, face),
                RegionSel::Face { normal, .. } => normal.is_none_or(|n| n[axis].abs() >= libm::cos(30f64.to_radians())) && fx.region.touches_plane(ctx, face),
            };
        }
    }

    // A steady solve needs an anchor on each piece. Transient heat (capacity fixes an insulated piece's
    // temperature) and fix-free modal studies (rigid modes projected out) keep free pieces.
    let keep_free = s.transient.is_some() || s.modes > 0 && s.fixes.is_empty();
    let mut parent: Vec<u32> = (0..node_idx.len() as u32).collect();
    let hung = hang.iter().map(|(n, m)| std::iter::once(*n).chain(m.iter().map(|x| x.0)).collect::<Vec<u32>>());
    for nodes in cell_nodes.iter().map(|n| n.to_vec()).chain(hung) {
        let r0 = find(&mut parent, nodes[0]);
        for &n in &nodes[1..] {
            let r = find(&mut parent, n);
            parent[r as usize] = r0;
        }
    }
    let mut anchored = vec![false; node_idx.len()];
    for cl in clamps {
        let r = find(&mut parent, cell_nodes[cl.cell][0]);
        anchored[r as usize] = true;
    }
    let mut insulated = std::collections::HashSet::new();
    let (mut dropped_cells, mut dropped_volume) = (0, 0.0);
    let mut dropped_at = None;
    let multiple = if keep_free { parent.iter().enumerate().filter(|(i, p)| *i == **p as usize).nth(1).is_some() } else { anchored.iter().filter(|v| **v).nth(1).is_some() };
    let mut kept = std::collections::BTreeMap::<u32, KeptPiece>::new();
    let mut incomplete: Vec<Incomplete> = shared_hold.map(|(fixes, at)| Incomplete::SharedHold { fixes, at }).into_iter().collect();
    // A lip the cells cannot carry reads whatever acts on it wrong, so an acted lip leaves the study
    // incomplete (a bar read 0.00067 N mm for 0.0064 and its claim held); an idle one is only warned.
    let idle: Vec<Warning> = match thin_lip {
        Some(ThinLip::Acted(lip)) => {
            incomplete.extend(std::iter::once(lip).chain(absorbed_note).map(Incomplete::Held));
            Vec::new()
        }
        Some(ThinLip::Idle { fix, thin, at, area, limit, two_cells, held_by }) => {
            std::iter::once(Warning::IdleLip { fix, thin, at, area, limit, two_cells, held_by }).chain(absorbed_note.map(Warning::Held)).collect()
        }
        None => absorbed_note.map(Warning::Held).into_iter().collect(),
    };
    if let Some((film_fi, ci_cls, q, fi)) = film_points.iter().find_map(|&(film_fi, ci_cls, q)| {
        let g = free_material.get(&ci_cls)?;
        (g.2[0] && g.1[0][0] == 0.0).then(|| holds.held_free_at(st, ci_cls, 0, q).map(|fi| (film_fi, ci_cls, q, fi))).flatten()
    }) {
        incomplete.push(Incomplete::Held(HeldIssue::AbsorbedActed { fix: fi, at: rounded(q), by: Actor::Film(film_fi), refine: place(grid, &classified[ci_cls]).1 * 0.5 }));
    }
    // A dropped sliver whose kept face-neighbours are all held has no trace for `thin_lip` to see:
    // a non-pressure load on it along a held axis leaves the study unsettled.
    if !slivers_left.is_empty() && s.loads.iter().any(|l| l.pressure.is_none()) {
        'dropped_lip: for sl in slivers_left {
            if !sl.moments.as_ref().is_some_and(|m| m[0] > 1e-12 * 8.0 * sl.coef) {
                continue;
            }
            let neighbours: Vec<_> = face_neighbours(classified, sl, classified_at).collect();
            if neighbours.is_empty() || neighbours.iter().any(|ni| free_material.get(ni).is_none_or(|g| g.0[0] != 0.0)) {
                continue;
            }
            let (ctr, size) = place(grid, sl);
            let (points, parts, _) = st.sampled(sl.tape.as_deref().unwrap_or(&s.shape), ctr, size);
            let at: Vec<V3> = parts.iter().map(|p| at_xi(ctr, size, p.1)).collect();
            for (li, l) in s.loads.iter().enumerate().filter(|(_, l)| l.pressure.is_none()) {
                // A sample centre can lie in air; a named face must read the sample's material.
                let points = if matches!(l.region, RegionSel::Face { .. }) { &at } else { &points };
                let weights = l.region.occupied(ctx, points, size / K as f64);
                let Some(fi) = (0..ndof).find_map(|d| {
                    let pushes = l.total_t.is_some() || l.torque.is_some() || l.total[d] != 0.0;
                    if !pushes {
                        return None;
                    }
                    points.iter().zip(&weights).enumerate().filter(|(k, (_, w))| sl.mask >> k & 1 == 1 && w.0 > 0.0).find_map(|(_, (&p, _))| {
                        neighbours.iter().find_map(|&ni| {
                            let g = &free_material[&ni];
                            (g.2[d] && g.1[d][0] == 0.0).then(|| holds.held_free_at(st, ni, d, p)).flatten()
                        })
                    })
                }) else {
                    continue;
                };
                incomplete.push(Incomplete::Held(HeldIssue::DroppedActed { fix: fi, at: rounded(ctr), by: Actor::Load { index: li, heat: ndof == 1 } }));
                break 'dropped_lip;
            }
        }
    }
    if let Some((at, what)) = missed_at {
        incomplete.push(Incomplete::Separation(format!(
            "material the cells' samples missed lies between them near {at:?} mm, and {what}: a web, foil or ligament thinner than a quarter of a cell the mesh does not hold. Make it at least two cells thick, or refine (res r) to a quarter of its thickness"
        )));
    }
    if let Some((at, what)) = &cells.slivers.apart {
        incomplete.push(Incomplete::Separation(format!(
            "material in cells under {}% full lies near {at:?} mm, and {what}: a foil, web or ligament the mesh drops as a sliver, so what it carries is lost. Make it thicker, or refine (res r) until it fills {}% of its cells",
            100.0 * MIN_FRACTION,
            100.0 * MIN_FRACTION
        )));
    }
    let mut insulated_notes = Vec::new();
    let keep: Vec<bool> = classified
        .iter()
        .enumerate()
        .map(|(ci, c)| {
            let r = find(&mut parent, cell_nodes[ci][0]);
            let (ctr, side) = place(grid, c);
            if anchored[r as usize] || keep_free {
                let piece = kept.entry(r).or_default();
                if piece.cells.is_empty() || multiple && piece.cells.last() != Some(&c.idx) {
                    piece.cells.push(c.idx);
                }
                piece.volume += c.frac * side.powi(3);
                if !anchored[r as usize] && s.transient.is_some() {
                    insulated.insert(r);
                }
                return true;
            }
            dropped_at.get_or_insert(ctr);
            dropped_cells += 1;
            dropped_volume += c.frac * side.powi(3);
            false
        })
        .collect();

    for (&root, piece) in &kept {
        let at = grid.pos(piece.cells[0]);
        if insulated.contains(&root) {
            insulated_notes.push((piece.volume, at));
        }
        if incomplete.is_empty() {
            for (_, other) in kept.range(..root) {
                if !enclosed_apart(&s.shape, ctx, grid, piece, other) {
                    incomplete.push(Incomplete::Separation(format!("the mesh separated material near {at:?} mm from material near {:?} mm, but the shape may join them through a web the cells missed. Refine (res r) across the possible connection", grid.pos(other.cells[0]))));
                    break;
                }
            }
        }
    }
    Pieces { parent, insulated, keep, dropped_cells, dropped_volume, dropped_at, incomplete, duplicate_cut, idle, insulated_notes }
}
