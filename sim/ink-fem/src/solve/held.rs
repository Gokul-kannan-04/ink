//! The held cells' terms: traction lent across cells (`Lent`), free slivers behind a hold, the lips it
//! leaves, and each cell's free stiffness with its holds' terms.

use crate::buckle::HeldGeometry;
use crate::cells::{ALPHA, K, LEND, MIN_FRACTION, face_neighbours, locate, place, rounded, touching, void_stiffness};
use crate::element::{element_basis, full_moments, laminate_extended, laminate_matrix, shape_n, signs, traction, uncondensed};
use crate::eval::{eval_interval, eval_points};
use crate::hold;
use crate::laminate::Laminate;
use crate::occupancy::{Classified, at_xi};
use crate::report::{Actor, HeldIssue, NamedMessage, Subject};
use crate::{Load, Physics, RegionSel};
use ink_core::{V3, eval, interval, v3};
use rayon::prelude::*;
use std::collections::{BTreeMap, HashMap, HashSet};
use std::sync::OnceLock;

use super::classify::key;
use super::holds::{CellHolds, Clamp, FixMask, HeldPart, Holds, clamp, material_of};
use super::settle::{Cells, shares_material};
use super::study::Study;
use super::{PENALTY, SolveError};

// A held region keeps its free axes' stiffness and, on held ones, ALPHA's spring to the held value,
// as void keeps ALPHA of the material: no node is left without stiffness.

struct Reads<'a> {
    st: &'a Study<'a>,
    cells: &'a Cells,
    tables: &'a HashMap<usize, CellHolds>,
    slivers: OnceLock<HashMap<usize, Slivers>>,
}

/// Shares of the cell's free quadrature that stay free or go to an untraced hold.
#[derive(Debug)]
struct Slivers {
    remaining: f64,
    held: Vec<(usize, f64)>,
}

impl Reads<'_> {
    /// Cell ci's material (coefficient-weighted moments) in the region combinations `keep` takes, with its
    /// untraced slivers' shares; all of it where no region reaches.
    fn material_where(&self, ci: usize, keep: &dyn Fn(&[usize], FixMask) -> bool) -> [f64; 27] {
        let Reads { tables, ref slivers, .. } = *self;
        let classified = &self.cells.classified;
        let Some(t) = tables.get(&ci) else { return material_of(&classified[ci]) };
        let mut f = [0.0; 27];
        let slivers = slivers.get().and_then(|s| s.get(&ci));
        for (mask, m) in t.pieces.iter().filter(|p| keep(&t.fixes, p.0)) {
            let weight = if *mask == 0 { slivers.map_or(1.0, |s| s.remaining) } else { 1.0 };
            f.iter_mut().zip(m).for_each(|(f, v)| *f += weight * v);
        }
        for (fi, weight) in slivers.into_iter().flat_map(|s| &s.held) {
            if t.fixes.iter().position(|f| f == fi).is_some_and(|b| keep(&t.fixes, (1 as FixMask) << b)) {
                f.iter_mut().zip(t.pieces[0].1).for_each(|(f, v)| *f += weight * v);
            }
        }
        f
    }

    fn free_of(&self, ci: usize) -> [f64; 27] {
        self.material_where(ci, &|_, mask| mask == 0)
    }

    /// Per axis: a fix moving the material with free motions where one holds it, else the first.
    fn owners(&self, t: &CellHolds, mask: FixMask) -> [Option<usize>; 3] {
        let Study { s, ndof, .. } = *self.st;
        let holding = |d: usize| (0..t.fixes.len()).filter(move |&b| d < ndof && mask >> b & 1 == 1 && s.fixes[t.fixes[b]].dofs[d]).map(|b| t.fixes[b]);
        std::array::from_fn(|d| holding(d).find(|&f| !s.fixes[f].free.is_empty()).or_else(|| holding(d).next()))
    }

    /// Material no region holding one of `axes` holds: a hold's edge sees that of the axes it holds there.
    fn free_on(&self, axes: [bool; 3]) -> impl Fn(&[usize], FixMask) -> bool + '_ {
        let Study { s, ndof, .. } = *self.st;
        move |fixes: &[usize], mask: FixMask| (0..fixes.len()).all(|b| mask >> b & 1 == 0 || !(0..ndof).any(|d| axes[d] && s.fixes[fixes[b]].dofs[d]))
    }

    fn phys_of(&self, c: &Classified) -> Physics {
        let s = self.st.s;
        match s.physics {
            Physics::Elastic { .. } => Physics::Elastic { nu: c.nu },
            p => p,
        }
    }

    fn share(&self, k: usize, axes: [bool; 3]) -> f64 {
        let classified = &self.cells.classified;
        self.material_where(k, &self.free_on(axes))[0] / (8.0 * classified[k].coef)
    }

    /// The cell a piece's free normal exits into (probed from a hair inside the cell).
    fn over(&self, ci: usize, t: &hold::Trace) -> Option<usize> {
        let (st, classified, grid) = (self.st, &self.cells.classified, &self.st.grid);
        let (ctr, size) = place(grid, &classified[ci]);
        let q = at_xi(ctr, size, t.xi);
        let exit = free_exit(t, size);
        let probe: V3 = std::array::from_fn(|a| q[a] + 1e-9 * (ctr[a] - q[a]) - t.n[a] * (exit + 1e-6 * size));
        let idx: [i64; 3] = std::array::from_fn(|a| ((probe[a] - grid.origin[a]) / grid.h).floor() as i64);
        locate(classified, self.cells.classified_at(st, idx), grid, probe).map(|x| x.0)
    }
}

/// `lo` and `hi` (`inside` at `lo` and not at `hi`) after 40 halvings.
fn halved(mut lo: f64, mut hi: f64, inside: impl Fn(f64) -> bool) -> (f64, f64) {
    for _ in 0..40 {
        let mid = 0.5 * (lo + hi);
        if inside(mid) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    (lo, hi)
}

fn parts_in(held_parts: &[HeldPart], ci: usize) -> &[HeldPart] {
    &held_parts[held_parts.partition_point(|p| p.cell < ci)..held_parts.partition_point(|p| p.cell <= ci)]
}

fn axis(d: usize) -> [bool; 3] {
    std::array::from_fn(|a| a == d)
}

fn trace_axes(t: &hold::Trace) -> [bool; 3] {
    std::array::from_fn(|d| t.p[d][d] != 0.0)
}

fn trace_mask(axes: [bool; 3]) -> usize {
    usize::from(axes[0]) | (usize::from(axes[1]) << 1) | (usize::from(axes[2]) << 2)
}

fn free_exit(t: &hold::Trace, size: f64) -> f64 {
    (0..3).filter(|&a| t.n[a] != 0.0).map(|a| 0.5 * size * (1.0 + t.n[a].signum() * t.xi[a]) / t.n[a].abs()).fold(f64::INFINITY, f64::min).max(0.0)
}

/// The free material a lip may hold beyond what its traces' depths account for (two quadratures; a flat lip
/// agrees to 1e-9). A backstop: a fin beside the lip has so far always been caught first (own share, lenders).
const LIP_VOLUME: f64 = 1.25;

/// Depth along -n from `q` where the part's face first closes a lip within `exit`, facing the hold square-on.
/// Bisection may land on a far face past an air gap (a cap over the lip), so intervals prove the part solid
/// along the trace up to a thousandth of the depth short of it. What lies past it is for `clear_past` to
/// prove, across the whole cell.
fn lip_end(st: &Study, q: V3, n: V3, exit: f64) -> Option<f64> {
    let Study { s, ctx, .. } = *st;
    let at = |d: f64| v3::sub(q, v3::scale(n, d));
    let inside = |d: f64| eval::eval_point(&s.shape, ctx, at(d)) <= 0.0;
    if !inside(0.0) || inside(exit) {
        return None;
    }
    let d = halved(0.0, exit, inside).1;
    let g = crate::eval::eval_grads(&s.shape, ctx, &[at(d)])[0];
    let (a, b) = (q, at(d * (1.0 - 1e-3)));
    let segment = std::array::from_fn(|k| interval::I::new(a[k].min(b[k]), a[k].max(b[k])));
    (v3::direction([g[1], g[2], g[3]]).is_some_and(|out| -v3::dot(out, n) > 1.0 - 1e-4) && proven_solid(st, segment, 16)).then_some(d)
}

/// Whether the part is proven to fill `b` by intervals, halving `b` at most `depth` deep.
fn proven_solid(st: &Study, b: [interval::I; 3], depth: u32) -> bool {
    let v = eval_interval(&st.s.shape, st.ctx, b, None);
    v.hi <= 0.0 || (depth > 0 && v.lo <= 0.0 && halves(b).into_iter().all(|h| proven_solid(st, h, depth - 1)))
}

fn cell_box(ctr: V3, size: f64) -> [interval::I; 3] {
    std::array::from_fn(|k| interval::I::new(ctr[k] - 0.5 * size, ctr[k] + 0.5 * size))
}

/// Halves of `b` across its widest axis.
fn halves(b: [interval::I; 3]) -> [[interval::I; 3]; 2] {
    let a = (0..3).max_by(|&i, &j| (b[i].hi - b[i].lo).total_cmp(&(b[j].hi - b[j].lo))).expect("an axis");
    let mid = b[a].mid();
    let (mut lo, mut hi) = (b, b);
    lo[a].hi = mid;
    hi[a].lo = mid;
    [lo, hi]
}

/// Whether the part is proven absent from `b` by intervals, halving `b` at most `depth` deep.
fn proven_empty(st: &Study, b: [interval::I; 3], depth: u32) -> bool {
    let v = eval_interval(&st.s.shape, st.ctx, b, None);
    v.lo > 0.0 || (depth > 0 && v.hi > 0.0 && halves(b).into_iter().all(|h| proven_empty(st, h, depth - 1)))
}

/// Whether the part leaves the whole cell empty past its lip: the lip's traces share one free normal along
/// a grid axis and start on one plane, and intervals prove no part in the slab of the cell from `end` (the
/// thickest trace's depth, and a hair) past that plane to the cell's wall — between traces as on them.
fn clear_past(st: &Study, ctr: V3, size: f64, qs: &[V3], n: V3, end: f64) -> bool {
    let Some(a) = (0..3).find(|&a| n[a].abs() == 1.0) else { return false };
    if qs.iter().any(|q| (q[a] - qs[0][a]).abs() > 1e-9 * size) {
        return false;
    }
    let (from, to) = (qs[0][a] - n[a] * (end + 1e-9 * size), ctr[a] - n[a] * 0.5 * size);
    if n[a] * (from - to) <= 0.0 {
        return false;
    }
    let mut b = cell_box(ctr, size);
    b[a] = interval::I::new(from.min(to), from.max(to));
    proven_empty(st, b, 12)
}

/// Whether region `r` may reach the part's free material of `fix` anywhere in box `b`, by intervals halving
/// `b` at most `depth` deep: where unproven either way, it may.
fn may_reach(st: &Study, r: &RegionSel, fix: usize, b: [interval::I; 3], depth: u32) -> bool {
    let Study { s, ctx, .. } = *st;
    let held = match &s.fixes[fix].region {
        RegionSel::Field(t) => eval_interval(t, ctx, b, None).hi <= 0.0,
        RegionSel::Face { .. } => false,
    };
    if held || !r.touches_plane(ctx, b) || eval_interval(&s.shape, ctx, b, None).lo > 0.0 {
        return false;
    }
    depth == 0 || halves(b).into_iter().any(|h| may_reach(st, r, fix, h, depth - 1))
}

// A traced piece's traction is read partly in a neighbour as its own free share vanishes; its held value and
// test function stay its own cell's (consistent), and each cell's constant is twice what the tractions read
// in it take of its free energy (positive definite, bounded however little is free).
pub(super) struct Lent {
    pub(super) from: usize,
    pub(super) to: usize,
    pub(super) fix: usize,
    pub(super) t: hold::Trace,
    /// The neighbour's share of the piece's boundary.
    pub(super) w: f64,
    /// The neighbour's traction on the held axes, `ndof` x `ne`.
    pub(super) pf: Vec<f64>,
}

#[derive(Clone)]
pub(super) enum ThinLip {
    Acted(HeldIssue),
    Idle { fix: usize, thin: f64, at: V3, area: f64, limit: f64, two_cells: f64, held_by: Option<usize> },
}

pub(super) struct HeldCells {
    pub(super) lent: Vec<Lent>,
    pub(super) free_matrix: HashMap<usize, Vec<f64>>,
    pub(super) free_material: HashMap<usize, HeldGeometry>,
    pub(super) held_edge: f64,
    pub(super) shared_hold: Option<([usize; 2], V3)>,
    pub(super) thin_lip: Option<ThinLip>,
    pub(super) absorbed_note: Option<HeldIssue>,
}

pub(super) fn held_cells(st: &Study, cells: &Cells, holds: &mut Holds) -> Result<HeldCells, SolveError> {
    let Study { s, ref grid, .. } = *st;
    let classified = &cells.classified;
    let Holds { ref mut clamps, ref mut held_parts, ref tables, .. } = *holds;
    let reads = Reads { st, cells, tables, slivers: OnceLock::new() };
    // Material two fixes hold on different axes, one moving it, couples them only at the given values, not
    // under free motion (x and y fixes on one pivot read 0.0302 mm for 0.0585): refused.
    let mut held_cells: Vec<usize> = tables.keys().copied().collect();
    held_cells.sort_unstable();
    let shared_hold: Option<([usize; 2], V3)> = held_cells.iter().find_map(|&ci| {
        let (c, t) = (&classified[ci], &tables[&ci]);
        let scale = if c.frac < MIN_FRACTION { c.frac } else { 1.0 };
        t.pieces.iter().filter(|p| p.0 != 0 && p.1[0] > MIN_FRACTION * scale * 8.0 * c.coef).find_map(|p| {
            let mut held: Vec<usize> = reads.owners(t, p.0).iter().flatten().copied().collect();
            held.sort_unstable();
            held.dedup();
            (held.len() > 1 && held.iter().any(|&f| !s.fixes[f].free.is_empty())).then(|| ([held[0], held[1]], rounded(place(grid, c).0)))
        })
    });
    let held_edge: f64 = held_parts.iter().flat_map(|p| p.traces.iter().map(|t| t.w)).sum();
    let (lent, untraced) = lend(&reads, held_parts);
    // Free material under MIN_FRACTION that no neighbour lends to is held whole with the region (kept, an
    // end's load hung on such a sliver and its nodes ran to 0.18 mm).
    let absorbed: HashMap<usize, f64> = held_parts
        .chunk_by(|a, b| a.cell == b.cell)
        .filter(|on| on.iter().any(|p| p.vol > 0.0) && on.iter().all(|p| p.traces.is_empty()))
        .filter_map(|on| {
            let (ci, c) = (on[0].cell, &classified[on[0].cell]);
            let free = reads.free_of(ci)[0];
            (free > 1e-9 * material_of(c)[0] && free < MIN_FRACTION * 8.0 * c.coef).then(|| (ci, free / (8.0 * c.coef) * place(grid, c).1.powi(3)))
        })
        .collect();
    let (behind, behind_vol) = slivers_behind(&reads, held_parts, &untraced, &absorbed);
    reads.slivers.set(behind).expect("set once");
    // A lip thinner than a sample between a hold's edge and the part's face shares its cell's one field: what
    // acts on its face is read wrong with grids that agree, so the study is unsettled; an idle lip is said.
    let thin_lip = thin_lip(&reads, held_parts, &untraced, &absorbed);
    // Said only above a cell volume's rounding (a rod held under its own face said 1.4e-16 mm^3).
    let held_free: f64 = absorbed.values().chain(behind_vol.values()).sum();
    let absorbed_note = (held_free > 64.0 * f64::EPSILON * grid.h.powi(3)).then(|| {
        let ci = *absorbed.keys().chain(behind_vol.keys()).min().expect("a cell");
        let fix = held_parts.iter().find(|p| p.cell == ci).map_or(0, |p| p.fix);
        HeldIssue::AbsorbedSlivers { fix, volume: held_free, cells: absorbed.len() + behind_vol.len(), at: rounded(place(grid, &classified[ci]).0) }
    });
    let mut lent_to: HashMap<usize, Vec<usize>> = HashMap::new();
    for (i, l) in lent.iter().enumerate() {
        lent_to.entry(l.to).or_default().push(i);
    }
    // Nodes only held material reaches are held hard per axis (PENALTY, lumped) only when every
    // adjoining cell holds that axis: ALPHA alone gave way to other loads, while combining axes
    // across different fixes would pin a free direction.
    let inert = inert(&reads, held_parts, &absorbed);
    let mut with_holds: Vec<usize> = held_parts.iter().map(|p| p.cell).chain(lent.iter().map(|l| l.to)).collect();
    with_holds.sort_unstable();
    with_holds.dedup();
    let cell_terms = CellTerms { reads: &reads, held_parts, lent: &lent, lent_to: &lent_to, absorbed: &absorbed, inert: &inert };
    // Each cell's constant is twice its bound; an unbounded one (singular eigenproblem) is refused by name.
    let first: Vec<Built> = with_holds.par_iter().map(|&ci| cell_terms.build(ci, None)).collect();
    let constants: HashMap<usize, f64> = first.iter().map(|x| (x.0, 2.0 * x.3)).collect();
    if let Some(&ci) = with_holds.iter().find(|ci| !constants[ci].is_finite()) {
        let fix = held_parts.iter().find(|p| p.cell == ci).map(|p| p.fix).or_else(|| lent_to.get(&ci).map(|l| lent[l[0]].fix)).unwrap_or(0);
        return Err(SolveError::named(
            s,
            NamedMessage::with_subject(
                "fix '",
                Subject::Fix(fix),
                format!(
                    "' holds the part to an edge near {:?} mm in a cell whose free material cannot bound its hold's strength: give the hold a region whose edge lies in the part's free material, or refine (res r)",
                    rounded(place(grid, &classified[ci]).0)
                ),
            ),
        ));
    }
    let built: Vec<Built> = first.into_par_iter().map(|x| if x.4 { x } else { cell_terms.build(x.0, Some(&constants)) }).collect();
    let mut free_matrix: HashMap<usize, Vec<f64>> = HashMap::new();
    let mut free_material: HashMap<usize, HeldGeometry> = HashMap::new();
    for (ci, kf, cls, _, _) in built {
        if let Some((kf, geometry)) = kf {
            free_matrix.insert(ci, kf);
            free_material.insert(ci, geometry);
        }
        clamps.extend(cls);
    }
    let thin_lip = match thin_lip {
        Some(ThinLip::Acted(_)) => thin_lip,
        _ => dropped_lip_load(&reads, holds, &absorbed).or(thin_lip),
    };
    Ok(HeldCells { lent, free_matrix, free_material, held_edge, shared_hold, thin_lip, absorbed_note })
}

fn lend(reads: &Reads, held_parts: &mut [HeldPart]) -> (Vec<Lent>, Vec<(usize, usize, hold::Trace)>) {
    let Reads { st, cells, tables, .. } = *reads;
    let Study { s, ndof, ne, ref grid, ref distributing, .. } = *st;
    let classified = &cells.classified;
    let classified_at = |idx: [i64; 3]| cells.classified_at(st, idx);
    let basis = element_basis(s.physics);
    let has_held_vol: HashSet<usize> = held_parts.iter().filter(|p| p.vol > 0.0).map(|p| p.cell).collect();
    let mut lent: Vec<Lent> = Vec::new();
    let mut untraced: Vec<(usize, usize, hold::Trace)> = Vec::new();
    for p in held_parts.iter_mut().filter(|p| !p.traces.is_empty()) {
        p.lenders = vec![usize::MAX; p.traces.len()];
        // A distributing hold carries weight alone: no traction to lend.
        if distributing[p.fix] {
            continue;
        }
        let c = &classified[p.cell];
        let (ctr, size) = place(grid, c);
        let mat0 = material_of(c)[0];
        let mut own_by_mask: [Option<([f64; 27], f64)>; 8] = [None; 8];
        // Lenders must be free of every hold: free of this hold's axes alone, a guide-held cell lent a
        // constant 850,000 times a cell's.
        let home = classified[p.cell].idx;
        let free = |k: usize| reads.share(k, [true; 3]);
        // Only a touching cell sharing its material, not a held laminate: across a gap or into another
        // material, the lent traction moved with the wrong body.
        let beside: Vec<(usize, V3, f64, f64)> = (0..27)
            .flat_map(|o| classified_at(std::array::from_fn(|a| home[a] + [o % 3, (o / 3) % 3, o / 9][a] as i64 - 1)))
            .filter(|&k| k != p.cell && touching(c, &classified[k]))
            .map(|k| {
                let (kc, sk) = place(grid, &classified[k]);
                (k, kc, sk, free(k))
            })
            .collect();
        let lenders: Vec<(usize, V3, f64, f64)> =
            beside.iter().copied().filter(|l| (classified[l.0].lam.is_none() || !tables.contains_key(&l.0)) && shares_material(c, &classified[l.0])).collect();
        let mut none: Vec<bool> = vec![false; p.traces.len()];
        // A fix holding every axis rigidly can hold a lip whole without dropping a free axis's stiffness.
        let fx = &s.fixes[p.fix];
        let whole_hold = fx.dofs[..ndof].iter().all(|&d| d) && !fx.normal && fx.free.is_empty() && fx.film.is_none();
        // Penalty traces whose lip the part's face closes within the cell, with its thickness.
        let mut lip_ends: Vec<(usize, f64)> = Vec::new();
        for (i, ((t, lender), none)) in p.traces.iter_mut().zip(p.lenders.iter_mut()).zip(none.iter_mut()).enumerate() {
            let axes = trace_axes(t);
            let mask = trace_mask(axes);
            let (own_material, own) = *own_by_mask[mask].get_or_insert_with(|| {
                let m = reads.material_where(p.cell, &reads.free_on(axes));
                (m, m[0] / mat0)
            });
            // Own share: (depth along the free normal, at most twice the free share)^2. Any power >= 1 bounds
            // the cell's constant as its free material vanishes; squared, the own share's part vanishes too.
            let reach: f64 = t.n.iter().map(|v| v.abs()).sum();
            let depth = (1.0 + v3::dot(t.n, t.xi) / reach).min(2.0 * own).clamp(0.0, 1.0);
            // A guide can bound a retained sliver's broad face: the cell-wall distance overstates its free material.
            let span = if c.frac < MIN_FRACTION && own_material[0] > 0.0 {
                let centre = [own_material[1], own_material[3], own_material[9]].map(|m| m / own_material[0]);
                2.0 * (v3::dot(t.n, v3::sub(t.xi, centre)) / reach).abs()
            } else {
                f64::INFINITY
            };
            let shallow = span < 2.0 * MIN_FRACTION;
            let depth = if shallow { depth.min(span) } else { depth };
            let keep = depth.powi(2);
            if keep >= 1.0 {
                continue;
            }
            // Lender: a cell at least `LEND` free, preferring the one the free normal exits into, then the
            // nearest, within a cell of its size; else the exit cell where freer (a lip beyond a hold's face).
            let q = at_xi(ctr, size, t.xi);
            let over = reads.over(p.cell, t);
            // Only on the piece's free side; 3 is a whole lender cell beyond its face, in its coordinates.
            let near = |l: &&(usize, V3, f64, f64)| v3::dot(v3::sub(l.1, q), t.n) < 0.0 && (0..3).all(|a| ((q[a] - l.1[a]) * 2.0 / l.2).abs() <= 3.0 + 1e-9);
            let Some(&(k, kc, sk, _)) = lenders
                .iter()
                .filter(|l| l.3 >= LEND)
                .filter(near)
                .min_by(|a, b| (Some(b.0) == over).cmp(&(Some(a.0) == over)).then(v3::norm(v3::sub(a.1, q)).total_cmp(&v3::norm(v3::sub(b.1, q)))))
                .or_else(|| lenders.iter().filter(near).find(|l| Some(l.0) == over && l.3 > free(p.cell) && l.3 >= MIN_FRACTION))
            else {
                if shallow {
                    // Penalty on the held axes: a sliver's traction needs a penalty unbounded as its depth vanishes.
                    t.wt = 0.0;
                    continue;
                }
                // A trace with almost no free material can still hold the field across the cell boundary.
                if depth < 2.0 * MIN_FRACTION {
                    // Free material beyond on the hold's axes, of any material: its field carries past the piece.
                    let free_beyond = (0..ndof).any(|d| t.p[d][d] != 0.0 && beside.iter().filter(near).any(|l| reads.share(l.0, axis(d)) >= MIN_FRACTION));
                    let past = eval::eval_point(&s.shape, st.ctx, v3::sub(q, v3::scale(t.n, free_exit(t, size))));
                    let retained_lip = over.is_some_and(|k| classified[k].frac < MIN_FRACTION && past < 0.0);
                    if let Some(d) = (whole_hold && free_beyond && own < MIN_FRACTION && past > 0.0).then(|| lip_end(st, q, t.n, free_exit(t, size))).flatten() {
                        lip_ends.push((i, d));
                    }
                    if retained_lip || (free_beyond && own < MIN_FRACTION) {
                        // Finite penalty: dropping the hold frees a retained lip's shared nodes, and lending
                        // all its traction to a nearly held cell gives a huge bound.
                        t.wt = 0.0;
                    } else {
                        *none = !free_beyond;
                    }
                }
                continue;
            };
            let b = &classified[k];
            let mut lender_mat = reads.material_where(k, &reads.free_on(axes));
            if !has_held_vol.contains(&k)
                && b.lam.is_none()
                && let Some(g) = cells.slivers.gained.get(&key(b))
            {
                for (m, v) in lender_mat.iter_mut().zip(&g.0) {
                    *m += *v;
                }
            }
            let f = traction(basis, reads.phys_of(b), &lender_mat, b.coef, sk, b.lam.as_deref())(std::array::from_fn(|a| (q[a] - kc[a]) * 2.0 / sk), t.n);
            let pf = (0..ndof * ne).map(|r| (0..ndof).map(|d| t.p[r / ne][d] * f[d * ne + r % ne]).sum()).collect();
            lent.push(Lent { from: p.cell, to: k, fix: p.fix, t: *t, w: t.w * (1.0 - keep), pf });
            t.wt = t.w * keep;
            *lender = k;
        }
        // A lip the part's face closes within the cell, under MIN_FRACTION of it, is held with a fix holding
        // every axis (in error by its thickness): a penalty on its face pinned the nodes it shares with the
        // free material beyond the hold (a 0.2 mm plate held 1e-5 short of its face read 0.11% stiff in 584
        // iterations for 52). Only if every trace of the cell's hold edge closes it, at one thickness, nothing
        // of the part lies past it in the cell, and it is all of the cell's free material.
        if !lip_ends.is_empty() && lip_ends.len() == p.traces.len() {
            let thickest = lip_ends.iter().map(|x| x.1).fold(0.0, f64::max);
            let lip: f64 = lip_ends.iter().map(|&(i, d)| p.traces[i].w * d).sum();
            let free = reads.free_of(p.cell)[0] / (8.0 * c.coef) * size.powi(3);
            let n = p.traces[0].n;
            let qs: Vec<V3> = p.traces.iter().map(|t| at_xi(ctr, size, t.xi)).collect();
            if lip_ends.iter().all(|x| x.1 > 0.9 * thickest) && p.traces.iter().all(|t| t.n == n) && clear_past(st, ctr, size, &qs, n, thickest) && free <= LIP_VOLUME * lip {
                for &(i, _) in &lip_ends {
                    p.traces[i].wt = p.traces[i].w;
                    none[i] = true;
                }
            }
        }
        untraced.extend(p.traces.iter().zip(&none).filter(|x| *x.1).map(|x| (p.cell, p.fix, *x.0)));
        let mut at = none.iter();
        p.traces.retain(|_| !*at.next().expect("a trace's"));
        let mut at = none.iter();
        p.lenders.retain(|_| !*at.next().expect("a trace's"));
    }
    (lent, untraced)
}

fn slivers_behind(
    reads: &Reads,
    held_parts: &[HeldPart],
    untraced: &[(usize, usize, hold::Trace)],
    absorbed: &HashMap<usize, f64>,
) -> (HashMap<usize, Slivers>, HashMap<usize, f64>) {
    let Study { s, ctx, ref grid, .. } = *reads.st;
    let classified = &reads.cells.classified;
    let mut by_fix: HashMap<usize, Vec<(usize, f64)>> = HashMap::new();
    for (ci, fi, t) in untraced.iter().filter(|x| !absorbed.contains_key(&x.0)) {
        let c = &classified[*ci];
        let (ctr, size) = place(grid, c);
        let q = at_xi(ctr, size, t.xi);
        let exit = free_exit(t, size);
        let inside = |d: f64| eval::eval_point(&s.shape, ctx, std::array::from_fn(|a| q[a] - t.n[a] * d)) <= 0.0;
        let hi = if inside(exit) { exit } else { halved(0.0, exit, inside).1 };
        if hi > 0.0 && hi.is_finite() {
            let fixes = by_fix.entry(*ci).or_default();
            if let Some((_, v)) = fixes.iter_mut().find(|(f, _)| f == fi) {
                *v += t.w * hi;
            } else {
                fixes.push((*fi, t.w * hi));
            }
        }
    }
    // Trace volumes use another quadrature than the material: partition the free quadrature with
    // nonnegative weights so its moments stay positive semidefinite.
    by_fix
        .into_iter()
        .filter_map(|(ci, mut held)| {
            let c = &classified[ci];
            let frac = reads.free_of(ci)[0] / (8.0 * c.coef);
            let free = frac * place(grid, c).1.powi(3);
            let all: f64 = held.iter().map(|x| x.1).sum();
            if free <= 0.0 || all <= 0.0 {
                return None;
            }
            // A penalty-only trace cannot carry a sub-floor remainder: the untraced fixes take it.
            let on = parts_in(held_parts, ci);
            let absorb = frac < MIN_FRACTION && on.iter().all(|p| p.traces.iter().zip(&p.lenders).all(|(t, &l)| t.wt == 0.0 && l == usize::MAX));
            let scale = if absorb { all } else { free.max(all) };
            held.iter_mut().for_each(|(_, v)| *v /= scale);
            Some(((ci, Slivers { remaining: 1.0 - all / scale, held }), (ci, free * (all / scale))))
        })
        .unzip()
}

fn thin_lip(reads: &Reads, held_parts: &[HeldPart], untraced: &[(usize, usize, hold::Trace)], absorbed: &HashMap<usize, f64>) -> Option<ThinLip> {
    let st = reads.st;
    let Study { s, ctx, ndof, h, ref grid, ref distributing, .. } = *st;
    let classified = &reads.cells.classified;
    let pieces: Vec<(usize, usize, hold::Trace)> =
        held_parts.iter().filter(|p| !distributing[p.fix]).flat_map(|p| p.traces.iter().map(move |t| (p.cell, p.fix, *t))).chain(untraced.iter().copied()).collect();
    // Pieces from `traced_pieces` on are untraced: their lips are held with their fix.
    let traced_pieces = pieces.len() - untraced.len();
    let sample = |ci: usize| place(grid, &classified[ci]).1 / K as f64;
    let from = |x: &(usize, usize, hold::Trace), d: f64| -> V3 {
        let (ctr, size) = place(grid, &classified[x.0]);
        let q = at_xi(ctr, size, x.2.xi);
        std::array::from_fn(|a| q[a] - x.2.n[a] * d)
    };
    let mut beyond = Vec::new();
    eval_points(&s.shape, ctx, &pieces.iter().map(|x| from(x, K as f64 * sample(x.0))).collect::<Vec<V3>>(), &mut beyond);
    let ends: Vec<(usize, f64)> = (0..pieces.len())
        .filter(|&i| beyond[i] > 0.0)
        .map(|i| (i, halved(0.0, K as f64 * sample(pieces[i].0), |mid| eval::eval_point(&s.shape, ctx, from(&pieces[i], mid)) <= 0.0).0))
        // A piece on the part's face itself bounds no material.
        .filter(|&(i, d)| d > if pieces[i].2.wt == 0.0 { 0.0 } else { 1e-9 * sample(pieces[i].0) })
        .collect();
    let faces = crate::eval::eval_grads(&s.shape, ctx, &ends.iter().map(|&(i, d)| from(&pieces[i], d)).collect::<Vec<V3>>());
    let facing: Vec<(usize, f64)> = ends
        .iter()
        .zip(&faces)
        .filter(|((i, _), g)| v3::direction([g[1], g[2], g[3]]).is_some_and(|out| -v3::dot(out, pieces[*i].2.n) > std::f64::consts::FRAC_1_SQRT_2))
        .map(|(e, _)| *e)
        .collect();
    // A lip is of one thickness: half its edge's area within a tenth of its thickest. A fillet root or
    // shallow wedge tapers from nothing and joins material the cells carry.
    let of_one_thickness = |within: &dyn Fn(usize, f64) -> bool| -> Vec<(usize, f64)> {
        let mut by_fix: BTreeMap<usize, Vec<(usize, f64)>> = BTreeMap::new();
        facing.iter().filter(|x| within(x.0, x.1)).for_each(|&(i, d)| by_fix.entry(pieces[i].1).or_default().push((i, d)));
        by_fix
            .into_values()
            .filter_map(|mut of| {
                of.sort_by(|a, b| a.1.total_cmp(&b.1));
                let (all, thickest) = (of.iter().map(|x| pieces[x.0].2.w).sum::<f64>(), of.last()?.1);
                let mut below = 0.0;
                let middle = of.iter().find(|x| {
                    below += pieces[x.0].2.w;
                    below >= 0.5 * all
                })?;
                (middle.1 > 0.9 * thickest).then_some(of)
            })
            .flatten()
            .collect()
    };
    // Under a sample thick a lip may not carry a pressure or film on its face; under a cell and traced, no
    // node lies in it, so loads spread through its thickness cannot pass (a face pressure can).
    let lips = of_one_thickness(&|i, d| d < sample(pieces[i].0));
    let mut wide = of_one_thickness(&|i, _| i < traced_pieces);
    wide.extend(lips.iter().copied());
    let across: HashMap<usize, (usize, f64)> = facing
        .iter()
        .filter_map(|&(i, d)| {
            let (ci, _, t) = &pieces[i];
            let exit = free_exit(t, place(grid, &classified[*ci]).1);
            (i >= traced_pieces || t.wt == 0.0).then(|| reads.over(*ci, t)).flatten().filter(|&k| d > exit && classified[k].frac < MIN_FRACTION).map(|k| (i, (k, exit)))
        })
        .collect();
    wide.extend(facing.iter().copied().filter(|&(i, _)| across.contains_key(&i)));
    wide.sort_unstable_by_key(|x| x.0);
    wide.dedup_by_key(|x| x.0);
    // A traced, grid-aligned lip between parallel faces in one cell carries a pressure linearly across it,
    // if its free material survives the floor.
    let carries_pressure = |(i, d): (usize, f64)| {
        let (ci, _, trace) = pieces[i];
        let c = &classified[ci];
        if i >= traced_pieces
            || trace.wt != trace.w
            || !trace.n.iter().zip(trace.xi).any(|(n, xi)| n.abs() >= 1.0 - 1e-12 && xi.abs() < 1.0 - 1e-9)
            || absorbed.contains_key(&ci)
            || reads.free_of(ci)[0] < MIN_FRACTION * 8.0 * c.coef
        {
            return false;
        }
        let (ctr, size) = place(grid, c);
        let face = from(&pieces[i], d);
        let g = crate::eval::eval_grads(&s.shape, ctx, &[face])[0];
        d >= MIN_FRACTION * size
            && !st.stiffness_varies(ctr, size)
            && v3::direction([g[1], g[2], g[3]]).is_some_and(|out| -v3::dot(out, trace.n) >= 1.0 - 1e-12)
            && (0..3).all(|a| (face[a] - ctr[a]).abs() <= (0.5 + 1e-9) * size)
    };
    let face_of = |set: &[(usize, f64)]| -> Vec<V3> { set.iter().map(|&(j, d)| from(&pieces[j], d)).collect() };
    let holds = |r: &RegionSel, at: &[V3]| r.occupied(ctx, at, 1e-6 * h).iter().any(|o| o.0 > 0.0);
    // A load passes through the lip only on an axis its fix holds (an in-plane pull over a roller does not).
    let pushes = |t: &hold::Trace, force: V3| (0..ndof).any(|d| force[d] != 0.0 && t.p[d][d] != 0.0);
    let side_face = |r: &RegionSel, j: usize, d: f64, pressure: bool| {
        let (ci, fix, t) = &pieces[j];
        let exit = free_exit(t, place(grid, &classified[*ci]).1);
        let thin = d < sample(*ci);
        let free = |p| match &s.fixes[*fix].region {
            RegionSel::Field(t) => eval::eval_point(t, ctx, p) > 0.0,
            _ => true,
        };
        // On a side, only the pressure component along a held direction passes through the lip.
        let side_pressure = |_, n| v3::dot(n, t.n) >= -std::f64::consts::FRAC_1_SQRT_2 && v3::norm(t.p.map(|row| v3::dot(row, n))) > 1e-12;
        let on = |cell, mid| face_on_sliver(st, &classified[cell], r, from(&pieces[j], mid), free, pressure.then_some(&side_pressure));
        (thin && exit > 1e-9 * h && on(*ci, 0.5 * d.min(exit)))
            || across.get(&j).map(|&(cell, _)| cell).or_else(|| (thin && d > exit).then(|| reads.over(*ci, t)).flatten()).is_some_and(|cell| on(cell, 0.5 * (exit + d)))
    };
    // An untraced lip the part's face closes within its cell is held with its fix: what is spread through
    // it goes into the hold.
    let within = |i: usize, d: f64| i >= traced_pieces && d <= free_exit(&pieces[i].2, place(grid, &classified[pieces[i].0]).1);
    let span = |i: usize, end: f64| {
        let start = if i < traced_pieces { 0.0 } else { across.get(&i).map_or(0.0, |x| x.1) };
        let (a, b) = (from(&pieces[i], start), from(&pieces[i], end));
        std::array::from_fn(|k| interval::I::new(a[k].min(b[k]), a[k].max(b[k])))
    };
    // A lip held with its fix holds the cell's whole free material: what reaches any of it, between the
    // traces as on them, goes into the hold. Once per cell and fix.
    let reaches = |r: &RegionSel, seen: &mut HashSet<(usize, usize)>, (j, _): (usize, f64)| {
        let (ci, fix, _) = pieces[j];
        let (ctr, size) = place(grid, &classified[ci]);
        seen.insert((ci, fix)) && may_reach(st, r, fix, cell_box(ctr, size), 10)
    };
    let reaches_held = |r: &RegionSel| {
        let mut seen: HashSet<(usize, usize)> = HashSet::new();
        wide.iter().copied().find(|&(j, d)| within(j, d) && reaches(r, &mut seen, (j, d)))
    };
    let through = |l: &Load| -> Option<(usize, f64)> {
        let r = &l.region;
        let mut seen: HashSet<(usize, usize)> = HashSet::new();
        wide.iter().copied().filter(|x| l.total_t.is_some() || l.torque.is_some() || pushes(&pieces[x.0].2, l.total)).find(|&(j, d)| {
            if within(j, d) {
                return reaches(r, &mut seen, (j, d));
            }
            let has_span = j < traced_pieces || across.contains_key(&j);
            match r {
                RegionSel::Field(_) => has_span && r.touches_plane(ctx, span(j, d)),
                RegionSel::Face { .. } => (has_span && holds(r, &[from(&pieces[j], d)])) || side_face(r, j, d, false),
            }
        })
    };
    let area_of = |set: &[(usize, f64)]| set.iter().map(|&(j, _)| pieces[j].2.w).sum::<f64>();
    // Another fix holding the lip's face makes it no free face.
    let on_face = face_of(&lips);
    let fixes: HashSet<usize> = lips.iter().map(|&(j, _)| pieces[j].1).collect();
    let other = |film: bool| {
        let fixes = &fixes;
        s.fixes.iter().enumerate().filter(move |(j, f)| !fixes.contains(j) && f.film.is_some() == film)
    };
    let pressure_lips: Vec<_> = lips.iter().copied().filter(|&lip| !carries_pressure(lip)).collect();
    let pressure_faces = face_of(&pressure_lips);
    let thinnest_of = |set: &[(usize, f64)]| set.iter().copied().min_by(|a, b| a.1.total_cmp(&b.1));
    let thinnest = thinnest_of(&pressure_lips);
    let on_side = |r, pressure| lips.iter().copied().find(|&(i, d)| side_face(r, i, d, pressure));
    let pressed = s
        .loads
        .iter()
        .enumerate()
        .filter(|(_, l)| l.pressure.is_some())
        .find_map(|(li, l)| {
            thinnest
                .filter(|_| holds(&l.region, &pressure_faces))
                .map(|at| (&pressure_lips, at))
                .or_else(|| on_side(&l.region, true).map(|at| (&lips, at)))
                .map(|(set, at)| (set, at, Actor::Load { index: li, heat: ndof == 1 }))
        })
        .or_else(|| {
            other(true).find_map(|(fi, f)| {
                let at = if holds(&f.region, &on_face) { thinnest_of(&lips) } else { on_side(&f.region, false) };
                at.map(|at| (&lips, at, Actor::Film(fi)))
            })
        });
    // A pressure reaching a held lip's free material anywhere in its cell goes into the hold, as a load does.
    let spread = s
        .loads
        .iter()
        .enumerate()
        .find_map(|(li, l)| if l.pressure.is_some() { reaches_held(&l.region) } else { through(l) }.map(|at| (Actor::Load { index: li, heat: ndof == 1 }, at)))
        .or_else(|| {
            let (rho, g) = s.body.as_ref()?;
            wide.iter()
                .copied()
                .find(|&(i, d)| {
                    across.contains_key(&i) && pushes(&pieces[i].2, *g) && {
                        let density = eval_interval(rho, ctx, span(i, d), None);
                        density.lo < 0.0 || density.hi > 0.0
                    }
                })
                .map(|at| (Actor::Gravity, at))
        });
    match (thinnest, pressed, spread) {
        (_, Some((set, (i, thin), by)), _) => {
            let ci = pieces[i].0;
            Some(ThinLip::Acted(HeldIssue::LipActed {
                fix: pieces[i].1,
                thin,
                at: rounded(from(&pieces[i], 0.0)),
                area: area_of(set),
                limit: sample(ci),
                two_cells: 2.0 * place(grid, &classified[ci]).1,
                within: false,
                by,
            }))
        }
        (_, _, Some((by, (i, thick)))) => {
            let ci = pieces[i].0;
            Some(ThinLip::Acted(HeldIssue::LipActed {
                fix: pieces[i].1,
                thin: thick,
                at: rounded(from(&pieces[i], 0.0)),
                area: area_of(&wide),
                limit: K as f64 * sample(ci),
                two_cells: 2.0 * place(grid, &classified[ci]).1,
                within: true,
                by,
            }))
        }
        (Some((i, thin)), None, None) => {
            let ci = pieces[i].0;
            let held_by = other(false).find(|(_, f)| holds(&f.region, &on_face)).map(|(j, _)| j);
            Some(ThinLip::Idle {
                fix: pieces[i].1,
                thin,
                at: rounded(from(&pieces[i], 0.0)),
                area: area_of(&pressure_lips),
                limit: sample(ci),
                two_cells: 2.0 * place(grid, &classified[ci]).1,
                held_by,
            })
        }
        (None, _, None) => None,
    }
}

/// Projects from within the lip, which can start past the cell's last material sample.
fn face_on_sliver(st: &Study, c: &Classified, r: &RegionSel, at: V3, free: impl Fn(V3) -> bool, pressure: Option<&dyn Fn(V3, V3) -> bool>) -> bool {
    let RegionSel::Face { shape, tag, normal, depth } = r else { return false };
    let Study { ctx, ref grid, .. } = *st;
    let (ctr, size) = place(grid, c);
    let touches = |n| {
        let on = crate::surface::onto_surface(shape, ctx, &[at], n, size);
        let p = on[0];
        if (0..3).any(|a| (p[a] - ctr[a]).abs() > (0.5 + 1e-9) * size) || !free(p) || !RegionSel::face_members(shape, *tag, *normal, ctx, &on, *depth, 1e-9 * size)[0] {
            return false;
        }
        pressure.is_none_or(|accepts| {
            let g = crate::eval::eval_grads(shape, ctx, &on)[0];
            v3::direction([g[1], g[2], g[3]]).is_some_and(|n| accepts(p, n))
        })
    };
    let axes = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    normal.map_or_else(|| axes.into_iter().any(|a| touches(a) || touches(v3::scale(a, -1.0))), touches)
}

/// A dropped lip beside a hold has no trace, and its side can be missing from the cells or surface mesh.
fn dropped_lip_load(reads: &Reads, holds: &Holds, absorbed: &HashMap<usize, f64>) -> Option<ThinLip> {
    let Study { s, ctx, ndof, ref grid, .. } = *reads.st;
    let faces: Vec<_> = s
        .fixes
        .iter()
        .enumerate()
        .filter(|(_, f)| f.film.is_some())
        .map(|(fi, f)| (&f.region, Actor::Film(fi), None))
        .chain(s.loads.iter().enumerate().map(|(li, l)| (&l.region, Actor::Load { index: li, heat: ndof == 1 }, Some(l))))
        .filter(|(r, ..)| matches!(r, RegionSel::Face { .. }))
        .collect();
    if faces.is_empty() {
        return None;
    }
    let cells = reads.cells;
    for sl in &cells.slivers.left {
        let Some(m) = sl.moments.as_ref().filter(|m| m[0] > 1e-12 * 8.0 * sl.coef) else { continue };
        let neighbours: Vec<_> = face_neighbours(&cells.classified, sl, |idx| cells.classified_at(reads.st, idx)).collect();
        if neighbours.iter().any(|&i| reads.free_of(i)[0] > 1e-9 * material_of(&cells.classified[i])[0] && !absorbed.contains_key(&i)) {
            continue;
        }
        let (ctr, size) = place(grid, sl);
        let centre = at_xi(ctr, size, [m[1] / m[0], m[3] / m[0], m[9] / m[0]]);
        for ci in neighbours {
            let Some(table) = reads.tables.get(&ci) else { continue };
            let free_on = |p, axes: [bool; 3]| (0..ndof).any(|d| axes[d] && holds.held_free_at(reads.st, ci, d, p).is_some());
            for &fi in &table.fixes {
                let RegionSel::Field(region) = &s.fixes[fi].region else { continue };
                let g = crate::eval::eval_grads(region, ctx, &[centre])[0];
                let Some(n) = v3::direction([g[1], g[2], g[3]]) else { continue };
                // Two projections bound the free material, even with the centroid inside the hold.
                let end = crate::surface::onto_surface(&s.shape, ctx, &[centre], n, size)[0];
                if !free_on(end, [true; 3]) {
                    continue;
                }
                let start = if g[0] > 0.0 { centre } else { crate::surface::onto_surface(region, ctx, &[centre], n, size)[0] };
                let mid = v3::scale(v3::add(start, end), 0.5);
                if let Some(&(_, by, _)) = faces.iter().find(|&&(r, _, load)| {
                    let pressure = load.is_some_and(|l| l.pressure.is_some());
                    let axes = std::array::from_fn(|d| load.is_none_or(|l| l.torque.is_some() || l.total_t.is_some() || l.total[d] != 0.0));
                    let free = |p| pressure || free_on(p, axes);
                    let along_normal = |p, n: V3| free_on(p, n.map(|v| v.abs() > 1e-12));
                    face_on_sliver(reads.st, sl, r, mid, free, pressure.then_some(&along_normal))
                }) {
                    return Some(ThinLip::Acted(HeldIssue::SliverActed { fix: fi, at: rounded(mid), by }));
                }
            }
        }
    }
    None
}

fn inert(reads: &Reads, held_parts: &[HeldPart], absorbed: &HashMap<usize, f64>) -> Vec<[bool; 3]> {
    let Study { s, ndof, .. } = *reads.st;
    let Cells { ref classified, ref cell_nodes, ref node_idx, .. } = *reads.cells;
    let mut wholly: HashMap<usize, [bool; 3]> = HashMap::new();
    for on in held_parts.chunk_by(|a, b| a.cell == b.cell) {
        let ci = on[0].cell;
        let whole = material_of(&classified[ci])[0];
        let absorbed = absorbed.contains_key(&ci);
        if absorbed || reads.free_of(ci)[0] <= 1e-9 * whole {
            let mut axes = [false; 3];
            for p in on.iter().filter(|p| p.vol > 0.0) {
                (0..ndof).for_each(|d| axes[d] |= s.fixes[p.fix].dofs[d]);
            }
            if !absorbed {
                for (d, a) in axes.iter_mut().enumerate().take(ndof) {
                    *a &= reads.material_where(ci, &reads.free_on(axis(d)))[0] <= 1e-9 * whole;
                }
            }
            wholly.insert(ci, axes);
        }
    }
    let mut inert = vec![[true; 3]; node_idx.len()];
    for (ci, nodes) in cell_nodes.iter().enumerate() {
        let axes = wholly.get(&ci).copied().unwrap_or([false; 3]);
        for &n in nodes {
            (0..3).for_each(|d| inert[n as usize][d] &= axes[d]);
        }
    }
    inert
}

/// A cell, its free stiffness and geometry, its clamps, its bound, and whether it is final.
type Built = (usize, Option<(Vec<f64>, HeldGeometry)>, Vec<Clamp>, f64, bool);

struct CellTerms<'a> {
    reads: &'a Reads<'a>,
    held_parts: &'a [HeldPart],
    lent: &'a [Lent],
    lent_to: &'a HashMap<usize, Vec<usize>>,
    absorbed: &'a HashMap<usize, f64>,
    inert: &'a [[bool; 3]],
}

impl CellTerms<'_> {
    /// With no `constants`, only the cell's bound.
    fn build(&self, ci: usize, constants: Option<&HashMap<usize, f64>>) -> Built {
        let CellTerms { reads, held_parts, lent, lent_to, absorbed, inert } = *self;
        let Reads { st, cells, tables, ref slivers } = *reads;
        let Study { s, ndof, ne, ref grid, ref distributing, .. } = *st;
        let Cells { ref classified, ref cell_nodes, .. } = *cells;
        let basis = element_basis(s.physics);
        let fm = full_moments();
        let on = parts_in(held_parts, ci);
        let (c, table) = (&classified[ci], tables.get(&ci));
        let (ctr, size) = place(grid, c);
        let half = 0.5 * size;
        let phys = reads.phys_of(c);
        // A sliver under MIN_FRACTION skips incompatible modes: condensed that thin they ran to 1e15.
        let stiff = |m: &[f64; 27], lam: Option<&Laminate>| -> Vec<f64> {
            let sliver = m[0] < MIN_FRACTION * 8.0 * c.coef;
            match (lam, phys) {
                (Some(lam), Physics::Elastic { .. }) if sliver => uncondensed(&laminate_extended(lam, &m.map(|v| v / c.coef)).expect("an elastic basis").0, half),
                (None, Physics::Elastic { nu }) if sliver => uncondensed(&basis.extended(nu, m).expect("an elastic basis").0, half),
                (Some(lam), _) => laminate_matrix(lam, s.physics, &m.map(|v| v / c.coef), half),
                (None, _) => basis.matrix(phys, m, half),
            }
        };
        let lam_where = |keep: &dyn Fn(&[usize], FixMask) -> bool| -> Option<Laminate> {
            let l = c.lam.as_deref()?;
            let (v, a) = table.map_or((0.0, 0.0), |t| t.shares.iter().filter(|x| keep(&t.fixes, x.0)).fold((0.0, 0.0), |(v, a), x| (v + x.1, a + x.2)));
            Some(Laminate { fa: if v > 0.0 { a / v } else { l.fa }, ..l.clone() })
        };
        let full: Vec<f64> = match c.lam.as_deref() {
            Some(lam) => laminate_matrix(lam, s.physics, &fm, half),
            None => basis.matrix(phys, &fm, half).iter().map(|v| v * c.coef).collect(),
        };
        let mat = material_of(c);
        let is_absorbed = absorbed.contains_key(&ci);
        let free_where = |keep: &dyn Fn(&[usize], FixMask) -> bool| if is_absorbed { [0.0; 27] } else { reads.material_where(ci, keep) };
        let (free, lam_free) = (free_where(&|_, mask| mask == 0), lam_where(&|_, mask| mask == 0));
        let holds = on.iter().any(|p| p.vol > 0.0);
        let gain = (!holds && c.lam.is_none()).then(|| cells.slivers.gained.get(&key(c))).flatten();
        let mat_gained: [f64; 27] = match gain {
            Some(g) => std::array::from_fn(|k| mat[k] + g.0[k]),
            None => mat,
        };
        let any_free = free[0] > 1e-9 * mat[0];
        let void = void_stiffness(c.frac);
        let kf: Vec<f64> = match (holds, &c.moments) {
            (false, None) if gain.is_some() => stiff(&mat_gained, c.lam.as_deref()),
            (false, None) => full.clone(),
            (false, Some(_)) if gain.is_some() => stiff(&mat_gained, c.lam.as_deref()).iter().zip(&full).map(|(k, f)| k + void * f).collect(),
            (false, Some(m)) => stiff(m, c.lam.as_deref()).iter().zip(&full).map(|(k, f)| k + void * f).collect(),
            (true, _) if any_free => stiff(&free, lam_free.as_ref()).iter().zip(&full).map(|(k, f)| k + void * f).collect(),
            (true, _) => full.iter().map(|f| void * f).collect(),
        };
        let corners: Vec<V3> = (0..8).map(|i| at_xi(ctr, size, signs(i))).collect();
        let mut terms: Vec<hold::Terms> = on.iter().map(|_| hold::Terms::zero(ndof)).collect();
        // Held material's stiffness counts on free axes only where its holder does not move (a beam on a
        // roller's pivot did not converge counting it whole).
        let mut k_act = kf.clone();
        // Material in several regions is held on each axis by the first that holds it, free on the rest.
        if let Some(tb) = table {
            let index = |fi: usize| on.iter().position(|p| p.fix == fi);
            let mut at: HashMap<usize, Vec<f64>> = HashMap::new();
            let mut held_pieces: Vec<(FixMask, [f64; 27])> = tb.pieces.iter().filter(|p| p.0 != 0).copied().collect();
            if !is_absorbed {
                for &(fi, weight) in slivers.get().and_then(|s| s.get(&ci)).into_iter().flat_map(|s| &s.held) {
                    if let Some(b) = tb.fixes.iter().position(|&f| f == fi) {
                        let mask = (1 as FixMask) << b;
                        super::holds::add(&mut held_pieces, mask, tb.pieces[0].1, weight);
                    }
                }
            }
            for (mask, m) in held_pieces.iter().filter(|p| p.1[0] > 1e-12 * 8.0 * c.coef) {
                let owner = reads.owners(tb, *mask);
                if (0..ndof).all(|d| owner[d].is_some()) {
                    continue;
                }
                for &fi in owner.iter().flatten() {
                    at.entry(fi).or_insert_with(|| st.values_at(&s.fixes[fi], &corners).iter().flat_map(|v| v[..ndof].to_vec()).collect());
                }
                let first = index(tb.fixes[mask.trailing_zeros() as usize]);
                let kb = stiff(m, lam_where(&|_, b| b == *mask).as_ref());
                let still = (0..tb.fixes.len()).all(|b| mask >> b & 1 == 0 || s.fixes[tb.fixes[b]].free.is_empty());
                for i in 0..ne {
                    for j in 0..ne {
                        let v = kb[i * ne + j];
                        match (owner[i % ndof], owner[j % ndof]) {
                            (None, None) => {
                                if let Some(k) = first {
                                    terms[k].kh[i * ne + j] += v;
                                }
                                if still {
                                    k_act[i * ne + j] += v;
                                }
                            }
                            (None, Some(o)) => {
                                if let Some(k) = index(o) {
                                    terms[k].kuw_mut()[i * ne + j] += v;
                                    terms[k].gu[i] -= v * at[&o][j];
                                }
                            }
                            (Some(o), Some(o2)) => {
                                if let Some(k) = index(o) {
                                    if o == o2 {
                                        terms[k].kww_mut()[i * ne + j] += v;
                                    }
                                    terms[k].gw[i] += v * at[&o2][j];
                                }
                            }
                            (Some(_), None) => {}
                        }
                    }
                }
            }
        }
        // A trace's traction reads material free of its own held axes, keyed by axis mask so traces with
        // different axes in one cell never union their masks.
        let mut mask_used = [false; 8];
        for p in on {
            for t in &p.traces {
                mask_used[trace_mask(trace_axes(t))] = true;
            }
        }
        let fluxes: [Option<Box<dyn Fn(V3, V3) -> Vec<f64> + Sync + '_>>; 8] = std::array::from_fn(|mask| {
            if !mask_used[mask] {
                return None;
            }
            let axes = [mask & 1 != 0, mask & 2 != 0, mask & 4 != 0];
            let keep = reads.free_on(axes);
            let only_free = table.is_none_or(|t| t.pieces.iter().all(|q| keep(&t.fixes, q.0) == (q.0 == 0)));
            let (gf, lam) = if only_free { (if gain.is_some() { mat_gained } else { free }, lam_free.clone()) } else { (free_where(&keep), lam_where(&keep)) };
            Some(traction(basis, phys, &gf, c.coef, size, lam.as_ref()))
        });
        let traces: Vec<hold::Trace> = on.iter().enumerate().flat_map(|(k, p)| p.traces.iter().map(move |t| hold::Trace { hold: k, ..*t })).collect();
        // A cell none of whose pieces lends is built once at unit constant and scaled (`Terms::at`); one
        // that lends is rebuilt with its own and its lenders' constants.
        let alone = constants.is_none() && on.iter().all(|p| p.traces.iter().zip(&p.lenders).all(|(t, &l)| l == usize::MAX && t.wt != 0.0));
        let constant = |k: usize| constants.and_then(|g| g.get(&k)).copied().unwrap_or(0.0);
        let gammas: Vec<f64> = on
            .iter()
            .flat_map(|p| {
                p.traces.iter().zip(&p.lenders).map(move |(t, &l)| {
                    if l == usize::MAX && t.wt == 0.0 {
                        PENALTY * c.coef / size
                    } else {
                        let keep = if l == usize::MAX { 1.0 } else { t.wt / t.w };
                        if alone { 1.0 } else { keep * constant(ci) + (1.0 - keep) * constant(l) }
                    }
                })
            })
            .collect();
        let mut gram = vec![0.0; ne * ne];
        let mut held: Vec<Option<hold::Terms>> = Vec::new();
        if !traces.is_empty() {
            let flux = |t: &hold::Trace| fluxes[trace_mask(trace_axes(t))].as_ref().map_or_else(|| vec![0.0; ndof * ne], |f| f(t.xi, t.n));
            (held, gram) = hold::nitsche(ndof, &traces, &flux, on.len(), &gammas);
        }
        for l in lent_to.get(&ci).into_iter().flatten().map(|&i| &lent[i]) {
            for ij in 0..ne * ne {
                gram[ij] += l.w * (0..ndof).map(|a| l.pf[a * ne + ij / ne] * l.pf[a * ne + ij % ne]).sum::<f64>();
            }
        }
        let bound = if constants.is_none() && gram.iter().any(|v| *v != 0.0) { hold::largest(ndof, &k_act, &gram) } else { 0.0 };
        if constants.is_none() && !alone {
            return (ci, None, Vec::new(), bound, false);
        }
        for (t, n) in terms.iter_mut().zip(held) {
            if let Some(n) = n {
                t.add(&if alone { n.at(2.0 * bound) } else { n });
            }
        }
        for (p, t) in on.iter().zip(terms.iter_mut()) {
            let fx = &s.fixes[p.fix];
            t.add(&hold::penalty(ndof, &fx.dofs, if distributing[p.fix] { &[0.0; 64] } else { &p.m }, &p.g, ALPHA * c.coef / (size * size)));
            if !any_free && p.vol > 0.0 {
                let held_at: Vec<usize> = (0..8).filter(|&k| (0..ndof).any(|d| fx.dofs[d] && inert[cell_nodes[ci][k] as usize][d])).collect();
                let values = st.values_at(fx, &held_at.iter().map(|&k| corners[k]).collect::<Vec<V3>>());
                for (&k, v) in held_at.iter().zip(&values) {
                    let (mut m, mut g) = ([0.0; 64], vec![0.0; ne]);
                    m[k * 8 + k] = 1.0;
                    let axes: [bool; 3] = std::array::from_fn(|d| d < ndof && fx.dofs[d] && inert[cell_nodes[ci][k] as usize][d]);
                    (0..ndof).filter(|&d| axes[d]).for_each(|d| g[k * ndof + d] = v[d]);
                    t.add(&hold::penalty(ndof, &axes, &m, &g, PENALTY * c.coef * size / 8.0));
                }
            }
        }
        let spring = ALPHA * c.coef / (size * size);
        let mut clamps: Vec<Clamp> =
            on.iter().zip(terms).map(|(p, t)| Clamp { vol: p.vol, hn: p.hn, whole: p.whole || is_absorbed, spring: Some((spring, p.m)), ..clamp(ci, p.fix, t) }).collect();
        // Shared material: where one fix leaves motions free, the other holds them by a penalty on the held
        // value alone (free material untouched); where both do, each holds it by its penalty.
        if let Some(tb) = table {
            for (a, pa) in on.iter().enumerate() {
                for pb in on[a + 1..].iter().filter(|pb| pb.fix != pa.fix) {
                    let (fa, fb) = (&s.fixes[pa.fix], &s.fixes[pb.fix]);
                    let (Some(ba), Some(bb)) = (tb.fixes.iter().position(|&f| f == pa.fix), tb.fixes.iter().position(|&f| f == pb.fix)) else { continue };
                    if fa.free.is_empty() && fb.free.is_empty() {
                        continue;
                    }
                    let shared: Vec<&(FixMask, V3, f64, V3)> = tb.held.iter().filter(|x| x.0 >> ba & 1 == 1 && x.0 >> bb & 1 == 1).collect();
                    let vol: f64 = shared.iter().map(|x| x.2).sum();
                    if vol <= 0.0 {
                        continue;
                    }
                    let mut m = [0.0; 64];
                    for x in &shared {
                        (0..64).for_each(|ij| m[ij] += x.2 * shape_n(ij / 8, x.1) * shape_n(ij % 8, x.1));
                    }
                    let beta = PENALTY * c.coef * size / vol;
                    let at: Vec<V3> = shared.iter().map(|x| x.3).collect();
                    if !fa.free.is_empty() && !fb.free.is_empty() {
                        for p in [pa, pb] {
                            let fx = &s.fixes[p.fix];
                            let mut g = vec![0.0; ne];
                            for (x, v) in shared.iter().zip(st.values_at(fx, &at)) {
                                for i in 0..8 {
                                    (0..ndof).filter(|&d| fx.dofs[d]).for_each(|d| g[i * ndof + d] += x.2 * shape_n(i, x.1) * v[d]);
                                }
                            }
                            clamps.push(clamp(ci, p.fix, hold::penalty(ndof, &fx.dofs, &m, &g, beta)));
                        }
                        continue;
                    }
                    // `by` holds `moving`'s free motions on both's axes: beta |P (w - g_by)|^2 / 2.
                    let (moving, by) = if fa.free.is_empty() { (pb.fix, pa.fix) } else { (pa.fix, pb.fix) };
                    let (fm, fby) = (&s.fixes[moving], &s.fixes[by]);
                    let axes: [bool; 3] = std::array::from_fn(|d| d < ndof && fm.dofs[d] && fby.dofs[d]);
                    if !axes.iter().any(|a| *a) {
                        continue;
                    }
                    let (vm, vb) = (st.values_at(fm, &at), st.values_at(fby, &at));
                    let mut g = vec![0.0; ne];
                    for ((x, gm), gb) in shared.iter().zip(&vm).zip(&vb) {
                        for i in 0..8 {
                            (0..ndof).filter(|&d| axes[d]).for_each(|d| g[i * ndof + d] += x.2 * shape_n(i, x.1) * (gm[d] - gb[d]));
                        }
                    }
                    let t = hold::penalty(ndof, &axes, &m, &g, beta).held_value_alone();
                    clamps.push(Clamp { other: Some(by), ..clamp(ci, moving, t) });
                }
            }
        }
        // Geometric stiffness per held axis uses material outside the regions holding it (else a y-guide
        // left no free z material and the beam buckled 13% over Euler).
        let mut axes = [false; 3];
        for p in on.iter().filter(|p| p.vol > 0.0) {
            (0..ndof).for_each(|d| axes[d] |= s.fixes[p.fix].dofs[d] || is_absorbed);
        }
        let per_axis: [[f64; 27]; 3] = std::array::from_fn(|d| {
            if !axes[d] {
                return [0.0; 27];
            }
            let f = free_where(&reads.free_on(axis(d)));
            if f[0] > 1e-9 * mat[0] { f.map(|v| v / c.coef) } else { [0.0; 27] }
        });
        (ci, holds.then(|| (kf, (free.map(|v| if any_free { v / c.coef } else { 0.0 }), per_axis, axes))), clamps, bound, true)
    }
}
