use crate::cells::{ALPHA, SimCell, locate, nearest_piece, place};
use crate::creases::{BATCH, Corners, Geometry, Left, Loads, Mask, MaterialRead};
use crate::element::{b_matrix, d_matrix, element_basis, full_moments, laminate_mean, laminate_strains, shape_dn, shape_n, small_turn};
use crate::eval::{Ctx, eval_grads};
use crate::laminate::Laminate;
use crate::occupancy::{at_xi, surface_cell};
use crate::octree::Grid;
use crate::report::{Report, spread_of};
use crate::system::cells_at;
use crate::tape::Tape;
use crate::{GRAIN, Physics};
use ink_core::{V3, grid, v3};
use rayon::prelude::*;
use std::sync::{Arc, OnceLock};

pub const SUPPORT_MARGIN_MM: f64 = 2.0;

#[derive(Clone, serde::Serialize, serde::Deserialize)]
pub struct Solution {
    pub physics: Physics,
    pub h: f64,
    pub bounds: (V3, V3),
    pub(crate) origin: V3,
    pub(crate) dims: [i64; 3],
    pub(crate) cells: Vec<SimCell>,
    pub(crate) cell_at: Vec<u32>,
    pub node_idx: Vec<[i64; 3]>,
    #[serde(default)]
    pub(crate) depth: u8,
    pub(crate) node_reliable: Vec<bool>,
    pub u: Vec<f64>,
    #[serde(default)]
    pub(crate) held: Vec<(u32, [f64; 3])>,
    pub(crate) cell_field: Vec<[f64; 6]>,
    /// Rigid clamps give singular stresses at their edges (Saint-Venant), so
    /// stress within the support margin is reported apart from the peak.
    pub(crate) near_support: Vec<u16>,
    #[serde(default)]
    pub plane_holds: Vec<bool>,
    #[serde(default)]
    pub(crate) surface_points: Vec<(u32, V3)>,
    #[serde(default)]
    pub(crate) surface_own: Vec<(u32, V3)>,
    #[serde(default)]
    pub(crate) surface_normals: Vec<V3>,
    #[serde(default)]
    pub(crate) surface_held: Vec<Option<(u8, [f64; 3])>>,
    #[serde(skip)]
    pub(crate) corners: Option<Arc<Corners>>,
    #[serde(skip)]
    pub(crate) key: Option<u128>,
    #[serde(skip)]
    pub(crate) loads: OnceLock<Loads>,
    #[serde(skip)]
    pub(crate) left: Left,
    #[serde(skip)]
    pub(crate) fields_set: bool,
    #[serde(skip)]
    pub(crate) climbed: OnceLock<(Vec<(u32, V3)>, Vec<u32>)>,
    #[serde(skip)]
    pub(crate) peaks: OnceLock<Vec<(f64, V3)>>,
    #[serde(skip)]
    pub(crate) reads: OnceLock<Vec<(u32, f64, V3)>>,
    pub report: Report,
    pub(crate) mode_shapes: Vec<Vec<f64>>,
}

/// A point on a grid plane lies in the closed cells on both sides; the first holding material wins.
fn cell_of(g: &Grid, dims: [i64; 3], cells: &[SimCell], cell_at: &[u32], p: V3) -> Option<(usize, V3)> {
    let [xs, ys, zs]: [Vec<i64>; 3] = std::array::from_fn(|a| {
        let plane = |i: i64| g.origin[a] + g.h * i as f64;
        let i = ((p[a] - g.origin[a]) / g.h).floor() as i64;
        [i, i - 1, i + 1].into_iter().filter(|&j| (0..dims[a]).contains(&j) && plane(j) <= p[a] && p[a] <= plane(j + 1)).collect()
    });
    let (xs, ys) = (&xs, &ys);
    zs.iter().flat_map(|&z| ys.iter().flat_map(move |&y| xs.iter().map(move |&x| [x, y, z]))).find_map(|i| locate(cells, cells_at(cells, cell_at, dims, i), g, p))
}

#[derive(Clone, serde::Serialize, serde::Deserialize)]
pub struct Landing {
    pub physics: Physics,
    pub h: f64,
    pub bounds: (V3, V3),
    pub report: Report,
    pub(crate) origin: V3,
    pub(crate) dims: [i64; 3],
    pub(crate) cells: Vec<SimCell>,
    pub(crate) cell_at: Vec<u32>,
}

impl Landing {
    pub fn holds(&self, p: V3) -> bool {
        cell_of(&Grid::new(self.origin, self.h), self.dims, &self.cells, &self.cell_at, p).is_some()
    }
}

/// 1/factor is the largest eigenvalue of a matrix linear in the loads, so convex and
/// homogeneous in them: at a weighted sum it is at most the sum of |w| / each term's low.
pub fn buckle_of_sum(terms: &[(f64, &Solution)]) -> Result<f64, String> {
    let mut over = 0.0;
    for &(w, t) in terms.iter().filter(|(w, _)| w.abs() > 16.0 * f64::EPSILON) {
        let b = if w > 0.0 { t.report.buckle.as_ref() } else { t.report.buckle_reversed.as_ref() };
        let Some(b) = b else { return Err("a run it is summed from has no buckling analysis of its loads that way (a part cut at a mirror has none of them reversed)".into()) };
        let Some((low, _)) = b.answer() else { return Err(b.failure.clone().unwrap_or_else(|| "no factor resolved".into())) };
        over += w.abs() / low;
    }
    Ok(1.0 / over)
}

pub fn von_mises(s: &[f64; 6]) -> f64 {
    (0.5 * ((s[0] - s[1]).powi(2) + (s[1] - s[2]).powi(2) + (s[2] - s[0]).powi(2)) + 3.0 * (s[3] * s[3] + s[4] * s[4] + s[5] * s[5])).sqrt()
}

fn cell_scalar(p: Physics, v: &[f64; 6]) -> f64 {
    match p {
        Physics::Elastic { .. } => von_mises(v),
        Physics::Heat => v3::norm([v[0], v[1], v[2]]),
    }
}

pub struct GridFields {
    pub origin: V3,
    pub h: f64,
    pub dims: [usize; 3],
    pub cell_scalar: Vec<f32>,
    pub cell_frac: Vec<f32>,
    pub node_values: Vec<f32>,
}

#[derive(Clone, Copy, Debug)]
pub struct Extreme {
    pub value: f64,
    pub at: V3,
}

pub type Mixed<'a> = &'a dyn Fn(&[(V3, V3)]) -> Vec<Option<MixedCell>>;

#[derive(Clone, Copy)]
enum Readout<'a> {
    Scalar,
    Ratio(&'a dyn Fn(&[V3]) -> Vec<f64>, Mixed<'a>),
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct MixedCell {
    pub least: f64,
    pub stiffest: f64,
}

/// Just under 1.5 so a radius of exactly 1.5 cells passes, as the references did.
pub const RESOLVED_RADIUS_CELLS: f64 = 1.45;

pub(crate) const NO_FIX: u16 = u16::MAX;

#[derive(Clone, Copy, Debug)]
pub struct NearestSupport {
    pub fix: usize,
    pub distance: f64,
    pub beside: bool,
}

impl Solution {
    pub(crate) fn grid(&self) -> Grid {
        Grid::new(self.origin, self.h)
    }

    pub fn node_pos(&self, n: usize) -> V3 {
        let step = self.h / (1i64 << self.depth) as f64;
        std::array::from_fn(|a| self.origin[a] + step * self.node_idx[n][a] as f64)
    }

    pub fn set_sum(&mut self, terms: &[(f64, &Solution)]) -> bool {
        if terms.iter().any(|(_, t)| {
            t.h != self.h || t.u.len() != self.u.len() || t.cell_field.len() != self.cell_field.len() || t.node_idx.len() != self.node_idx.len() || t.depth != self.depth
        }) {
            return false;
        }
        self.u.par_iter_mut().with_min_len(GRAIN).enumerate().for_each(|(i, u)| *u = terms.iter().map(|(w, t)| w * t.u[i]).sum());
        self.cell_field.par_iter_mut().with_min_len(GRAIN).enumerate().for_each(|(i, f)| *f = std::array::from_fn(|k| terms.iter().map(|(w, t)| w * t.cell_field[i][k]).sum()));
        for (i, e) in self.report.applied.iter_mut().enumerate() {
            e.1 = std::array::from_fn(|k| terms.iter().map(|(w, t)| w * t.report.applied.get(i).map_or(0.0, |a| a.1[k])).sum());
        }
        for (i, e) in self.report.reactions.iter_mut().enumerate() {
            e.1 = std::array::from_fn(|k| terms.iter().map(|(w, t)| w * t.report.reactions.get(i).map_or(0.0, |a| a.1[k])).sum());
        }
        for (i, m) in self.report.applied_moments.iter_mut().enumerate() {
            *m = std::array::from_fn(|k| terms.iter().map(|(w, t)| w * t.report.applied_moments.get(i).map_or(0.0, |a| a[k])).sum());
        }
        for (i, m) in self.report.reaction_moments.iter_mut().enumerate() {
            *m = std::array::from_fn(|k| terms.iter().map(|(w, t)| w * t.report.reaction_moments.get(i).map_or(0.0, |a| a[k])).sum());
        }
        if terms.iter().all(|(_, t)| t.held.len() == self.held.len() && t.held.iter().zip(&self.held).all(|(a, b)| a.0 == b.0)) {
            for (i, e) in self.held.iter_mut().enumerate() {
                e.1 = std::array::from_fn(|k| terms.iter().map(|(w, t)| w * t.held[i].1[k]).sum());
            }
        } else {
            self.held.clear();
        }
        self.fields_changed();
        true
    }

    pub fn valid(&self) -> Result<(), String> {
        match &self.report.failure {
            Some(why) => Err(why.clone()),
            None => Ok(()),
        }
    }

    pub fn nodal(&self, n: usize) -> [f64; 3] {
        let nd = self.physics.ndof();
        match self.held.binary_search_by_key(&(n as u32), |h| h.0) {
            Ok(k) => self.held[k].1,
            Err(_) => std::array::from_fn(|d| if d < nd { self.u[n * nd + d] } else { 0.0 }),
        }
    }

    fn cell_values(&self, ci: usize) -> Vec<f64> {
        let (nd, c) = (self.physics.ndof(), &self.cells[ci]);
        let held = !self.held.is_empty() && c.nodes.iter().all(|n| self.held.binary_search_by_key(n, |h| h.0).is_ok());
        (0..8 * nd).map(|j| if held { self.nodal(c.nodes[j / nd] as usize)[j % nd] } else { self.u[c.nodes[j / nd] as usize * nd + j % nd] }).collect()
    }

    /// Void and held material keep ALPHA of the stiffness, stiffening the solve by up to ALPHA of
    /// the cells' share; the error scales with the field's span, not an offset it carries whole.
    pub fn precision_at(&self, x: f64) -> f64 {
        let g = self.grid();
        let cells: f64 = self.cells.iter().map(|c| place(&g, c).1.powi(3)).sum();
        (ALPHA * cells / self.report.volume.max(1e-300) + self.report.residual.max(0.0)) * self.span(x) / x.abs().max(1e-300)
    }

    pub fn span(&self, x: f64) -> f64 {
        let nd = self.physics.ndof();
        let any = self.node_reliable.iter().any(|&b| b);
        let (lo, hi) = (0..self.node_idx.len()).filter(|&n| !any || self.node_reliable[n]).fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), n| {
            let u = self.nodal(n);
            let v = if nd == 3 { v3::norm(u) } else { u[0] };
            (a.min(v), b.max(v))
        });
        if hi >= lo { hi - lo } else { x.abs() }
    }

    pub fn max_nodal(&self) -> Result<Extreme, String> {
        self.valid()?;
        if self.node_idx.is_empty() {
            return Err("the solution has no nodes".into());
        }
        let nd = self.physics.ndof();
        let any = self.node_reliable.iter().any(|&b| b);
        let size = |v: &[f64]| if nd == 3 { v.iter().map(|x| x * x).sum::<f64>().sqrt() } else { v[0] };
        let (n, v) = (0..self.node_idx.len())
            .filter(|&n| !any || self.node_reliable[n])
            .map(|n| {
                let u = self.nodal(n);
                let v = if nd == 3 { v3::norm(u) } else { u[0] };
                (n, v)
            })
            .fold((0, f64::NEG_INFINITY), |b, x| if x.1 > b.1 { x } else { b });
        let at_surface = self
            .surface_own
            .iter()
            .enumerate()
            .map(|(k, &(ci, xi))| {
                let ci = ci as usize;
                let xi = xi.map(|v| v.clamp(-2.0, 2.0));
                let mut v = self.interpolate(ci, xi);
                if let Some(Some((mask, held))) = self.surface_held.get(k) {
                    (0..nd).filter(|&d| mask >> d & 1 == 1).for_each(|d| v[d] = held[d]);
                }
                (size(&v), at_xi(self.cell_center(ci), self.cell_size(ci), xi))
            })
            .filter(|x| x.0.is_finite())
            .fold((f64::NEG_INFINITY, [0.0; 3]), |b, x| if x.0 > b.0 { x } else { b });
        if at_surface.0 > v {
            return Ok(Extreme { value: at_surface.0, at: at_surface.1 });
        }
        Ok(Extreme { value: v, at: self.node_pos(n) })
    }

    fn reliable(&self, mask: &Mask, i: usize) -> bool {
        self.cells[i].frac >= 0.5 && self.away(mask, i)
    }

    fn away(&self, mask: &Mask, i: usize) -> bool {
        self.near_support[i] == NO_FIX && (mask.count(i) == 0 || self.reads_of(i).iter().any(|r| r.1.is_finite() && mask.reads(i, r.2)))
    }

    fn reads_of(&self, i: usize) -> &[(u32, f64, V3)] {
        let reads = self.reads();
        &reads[reads.partition_point(|r| (r.0 as usize) < i)..reads.partition_point(|r| (r.0 as usize) <= i)]
    }

    pub(crate) fn material_reads(&self, i: usize) -> Vec<MaterialRead> {
        let c = &self.cells[i];
        let reads = self.reads_of(i);
        let Some(lam) = c.lam.as_deref() else {
            return reads.iter().map(|r| MaterialRead { at: r.2, value: r.1, coef: c.coef, yield_: None }).collect();
        };
        let (ctr, size) = place(&self.grid(), c);
        let xis: Vec<V3> = reads.iter().map(|r| std::array::from_fn(|a| (r.2[a] - ctr[a]) * 2.0 / size)).collect();
        let Some(fs) = self.laminate_fields(i, &xis, false) else { return vec![MaterialRead { at: ctr, value: f64::NAN, coef: c.coef, yield_: None }] };
        let read = |at: V3, f: Option<[f64; 6]>, (coef, _): (f64, f64), k: usize| {
            f.map(|f| MaterialRead { at, value: cell_scalar(self.physics, &f), coef, yield_: lam.yields.map(|y| y[k]) })
        };
        reads.iter().zip(fs).flat_map(|(r, [a, b])| [read(r.2, a, lam.a, 0), read(r.2, b, lam.b, 1)]).flatten().collect()
    }

    fn peak_beyond(&self, mask: &Mask, i: usize) -> (f64, V3) {
        if mask.count(i) == 0 {
            return self.peaks()[i];
        }
        self.reads_of(i).iter().filter(|r| mask.reads(i, r.2)).fold((f64::NEG_INFINITY, [0.0; 3]), |b, r| if r.1 > b.0 { (r.1, r.2) } else { b })
    }

    pub fn attach(&mut self, corners: Arc<Corners>) {
        self.corners = Some(corners);
        self.forget_reads();
    }

    pub fn crease_margin(&self) -> Option<f64> {
        self.corners.as_ref().map(|c| c.margin)
    }

    fn forget_reads(&mut self) {
        (self.peaks, self.reads, self.loads, self.climbed) = Default::default();
        self.left = Left::default();
    }

    fn fields_changed(&mut self) {
        self.forget_reads();
        self.fields_set = true;
    }

    fn loads(&self) -> Option<(&Corners, &Geometry, &Loads)> {
        let c = self.corners.as_deref()?;
        let geo = c.geometry(self);
        Some((c, geo, ink_kernel::once::get_or_compute(&self.loads, || Loads::new(self, c, geo))))
    }

    fn take_in(&self) -> bool {
        let Some((c, geo, loads)) = self.loads() else { return false };
        self.left.0.lock().expect("left out").take_in(geo, loads, c.margin)
    }

    fn left_mask(&self) -> Arc<Mask> {
        if self.corners.is_none() {
            return Arc::default();
        }
        self.take_in();
        self.left.0.lock().expect("left out").mask.clone()
    }

    fn settle_at(&self, a: usize, before: usize) -> bool {
        let Some((c, geo, loads)) = self.loads() else { return false };
        let moved = || self.left.0.lock().expect("left out").mask.count(a) != before;
        self.take_in();
        if moved() {
            return true;
        }
        let (ctr, size) = place(&self.grid(), &self.cells[a]);
        let gap = |p: V3| (0..3).map(|k| ((p[k] - ctr[k]).abs() - size).max(0.0).powi(2)).sum::<f64>().sqrt();
        let mut todo: Vec<(f64, usize)> = {
            let found = geo.found.lock().expect("corners");
            geo.near_read
                .near(ctr)
                .filter(|&k| loads.relevant[k] && found[k].is_none())
                .map(|k| (gap(geo.surface.cands[k].1), k))
                .filter(|&(d, k)| d <= c.margin + 5.0 * geo.surface.cands[k].2)
                .collect()
        };
        todo.sort_by(|x, y| x.0.total_cmp(&y.0).then(x.1.cmp(&y.1)));
        let batch = (8 * rayon::current_num_threads()).max(BATCH);
        for chunk in todo.chunks(batch) {
            c.survey(self, &chunk.iter().map(|x| x.1).collect::<Vec<_>>());
            self.take_in();
            if moved() {
                return true;
            }
        }
        self.take_in();
        moved()
    }

    fn beyond(&self, read: impl Fn(&Mask) -> Result<Vec<(Extreme, usize)>, String>) -> Result<Option<Extreme>, String> {
        let out = self.settled_beyond(read);
        if let Some(c) = &self.corners {
            c.keep();
        }
        out
    }

    fn settled_beyond(&self, read: impl Fn(&Mask) -> Result<Vec<(Extreme, usize)>, String>) -> Result<Option<Extreme>, String> {
        'read: loop {
            let mask = self.left_mask();
            let top = read(&mask)?;
            if top.is_empty() {
                return Ok(None);
            }
            for (e, a) in top {
                if !self.settle_at(a, mask.count(a)) {
                    return Ok(Some(e));
                }
                if self.away(&self.left_mask(), a) {
                    continue 'read;
                }
            }
        }
    }

    pub fn loaded_corner(&self) -> Option<V3> {
        let (c, geo, loads) = self.loads()?;
        *ink_kernel::once::get_or_compute(&self.left.1, || {
            let first = loads.order.chunks(BATCH).find_map(|chunk| {
                let batch: Vec<usize> = chunk.iter().map(|&k| k as usize).collect();
                c.survey(self, &batch);
                let found = geo.found.lock().expect("corners");
                batch.iter().find_map(|&k| found[k].as_ref().and_then(|f| f.as_ref()).filter(|f| f.loaded(loads)).map(|f| f.crease.at))
            });
            c.keep();
            first
        })
    }

    #[doc(hidden)]
    pub fn survey_every_corner(&self) {
        if let Some((c, _, loads)) = self.loads() {
            c.survey(self, &loads.order.iter().map(|&k| k as usize).collect::<Vec<_>>());
            c.keep();
            self.take_in();
        }
    }

    pub fn max_near_corners(&self) -> Option<(Extreme, f64)> {
        self.loaded_corner()?;
        let mask = &*self.left_mask();
        (0..self.cells.len())
            .filter(|&i| self.cells[i].frac >= 0.5 && self.near_support[i] == NO_FIX && mask.count(i) > 0)
            .flat_map(|i| self.reads_of(i).iter().filter(move |r| !mask.reads(i, r.2)))
            .map(|r| (r.1, r.2))
            .filter(|a| !a.0.is_nan())
            .max_by(|a, b| a.0.total_cmp(&b.0))
            .map(|(value, at)| (Extreme { value, at }, self.crease_margin().unwrap_or(0.0)))
    }

    pub fn max_cell_scalar(&self) -> Result<Extreme, String> {
        self.max_cell(Readout::Scalar)
    }

    pub fn max_cell_ratio(&self, scale: &dyn Fn(&[V3]) -> Vec<f64>, mixed: Mixed) -> Result<Extreme, String> {
        self.max_cell(Readout::Ratio(scale, mixed))
    }

    fn max_cell(&self, readout: Readout<'_>) -> Result<Extreme, String> {
        let peak = self.beyond(|mask| {
            let cells = self.reliable_cells(mask)?;
            let peaks = match readout {
                Readout::Scalar => cells
                    .into_iter()
                    .map(|i| {
                        let (v, at) = self.peak_beyond(mask, i);
                        (v, at, i)
                    })
                    .collect(),
                Readout::Ratio(_, mixed) => {
                    let one = self.of_one_material(&cells, mixed);
                    if one.is_empty() {
                        return Err(format!(
                            "no cell of {} mm at least half material away from the supports is of one material: the factor is only bounded there (yield-between-reads); refine res",
                            self.h
                        ));
                    }
                    let reads = one.into_iter().flat_map(|ci| self.reads_of(ci).iter().copied().filter(move |r| mask.reads(ci, r.2)));
                    peaks_by_cell(readout.values(reads))
                }
            };
            Ok(top(peaks))
        })?;
        Ok(peak.unwrap_or(Extreme { value: f64::NEG_INFINITY, at: [0.0; 3] }))
    }

    fn read_region(&self, ci: usize) -> (V3, V3) {
        let (c, size) = place(&self.grid(), &self.cells[ci]);
        let (mut lo, mut hi): (V3, V3) = (c.map(|v| v - 0.5 * size), c.map(|v| v + 0.5 * size));
        for &(_, _, p) in self.reads_of(ci) {
            for a in 0..3 {
                lo[a] = lo[a].min(p[a]);
                hi[a] = hi[a].max(p[a]);
            }
        }
        (lo, hi)
    }

    fn material_classes<'a>(&self, cells: &'a [usize], mixed: Mixed) -> impl Iterator<Item = (usize, Option<MixedCell>)> + use<'a> {
        let regions: Vec<_> = cells.iter().map(|&ci| self.read_region(ci)).collect();
        cells.iter().copied().zip(mixed(&regions))
    }

    fn of_one_material(&self, cells: &[usize], mixed: Mixed) -> Vec<usize> {
        self.material_classes(cells, mixed).filter_map(|(ci, m)| m.is_none().then_some(ci)).collect()
    }

    pub fn ratio_between_reads(&self, near: bool, mixed: Mixed) -> Option<Extreme> {
        self.valid().ok()?;
        if near {
            return self.ratio_between_reads_in(&|i| self.near_support[i] != NO_FIX, mixed).first().map(|e| e.0);
        }
        self.beyond(|mask| Ok(self.ratio_between_reads_in(&|i| self.away(mask, i), mixed))).ok().flatten()
    }

    fn ratio_between_reads_in(&self, cell: &dyn Fn(usize) -> bool, mixed: Mixed) -> Vec<(Extreme, usize)> {
        let cells: Vec<usize> = (0..self.cells.len()).filter(|&i| self.cells[i].frac >= 0.5 && cell(i)).collect();
        top(self.material_classes(&cells, mixed).filter_map(|(ci, m)| m.map(|m| (self.cell_ratio_upper(ci, m, mixed), self.cell_center(ci), ci))).collect())
    }

    /// Strains are affine along axis-parallel lines, so the convex scalar peaks at a box corner.
    fn cell_ratio_upper(&self, ci: usize, m: MixedCell, mixed: Mixed) -> f64 {
        let (lo, hi) = self.read_region(ci);
        let c = &self.cells[ci];
        let (ctr, size) = place(&self.grid(), c);
        let corners: [V3; 8] = std::array::from_fn(|k| std::array::from_fn(|a| ((if k >> a & 1 == 1 { hi[a] } else { lo[a] }) - ctr[a]) * 2.0 / size));
        let most = |vs: &mut dyn Iterator<Item = f64>| vs.fold(f64::NEG_INFINITY, |m, v| if v.is_nan() { f64::INFINITY } else { m.max(v) });
        let over = |v: f64, scale: f64| if scale > 0.0 { v / scale } else { f64::INFINITY };
        let own = |(e, nu): (f64, f64)| match self.physics {
            Physics::Elastic { .. } => e / (1.0 + nu),
            Physics::Heat => e,
        };
        let limits = |m: MixedCell, material| (m.least, if m.stiffest.is_nan() { f64::INFINITY } else { (m.stiffest / own(material)).max(1.0) });
        if let Some(lam) = &c.lam {
            let Some(fs) = self.laminate_fields(ci, &corners, true) else { return f64::INFINITY };
            let axis = (0..3).find(|&k| (lam.n[k].abs() - 1.0).abs() < 1e-12);
            let materials = [lam.a, lam.b];
            let [(ya, ka), (yb, kb)] = match (axis, lam.d) {
                (Some(k), Some(d)) => {
                    let at = ctr[k] + lam.n[k] * d * 0.5 * size;
                    let gap = 1e-6 * size;
                    let (mut below, mut above) = ((lo, hi), (lo, hi));
                    below.1[k] = below.1[k].min(at - gap);
                    above.0[k] = above.0[k].max(at + gap);
                    let regions = if lam.n[k] > 0.0 { [below, above] } else { [above, below] };
                    let sides = mixed(&regions);
                    let yields = lam.yields.unwrap_or([m.least; 2]);
                    std::array::from_fn(|i| sides[i].map_or((yields[i], 1.0), |m| limits(m, materials[i])))
                }
                _ => materials.map(|material| limits(m, material)),
            };
            let s = |f: &Option<[f64; 6]>| f.map_or(f64::NAN, |f| cell_scalar(self.physics, &f));
            return most(&mut fs.iter().flat_map(|[a, b]| [over(s(a) * ka, ya), over(s(b) * kb, yb)]));
        }
        let at = self.fields_in_cell(ci, &corners).map_or(f64::INFINITY, |fs| most(&mut fs.iter().map(|f| cell_scalar(self.physics, f)))).max(self.peaks()[ci].0);
        let (yield_, stiffer) = limits(m, (c.coef, c.nu));
        over(at * stiffer, yield_)
    }

    fn reliable_cells(&self, mask: &Mask) -> Result<Vec<usize>, String> {
        self.valid()?;
        let v: Vec<usize> = (0..self.cells.len()).filter(|&i| self.reliable(mask, i)).collect();
        if !v.is_empty() {
            Ok(v)
        } else if self.cells.iter().any(|c| c.frac >= 0.5) {
            let (corners, them) = if mask.any() { (" and of the sharp inside corners load passes", "them") } else { ("", "the supports") };
            Err(format!(
                "no cell at least half material lies beyond the support margin of the fixes{corners} (support-margin, default 2 mm and at least 2 \
                 cells): nothing away from {them} to measure; refine res or set a smaller (support-margin mm)"
            ))
        } else {
            Err("no cell is at least half material: walls about 2 cells thick or thinner are not resolved; refine res".into())
        }
    }

    pub fn nearest_support(&self, at: V3) -> Option<NearestSupport> {
        let (i, d2) = self
            .near_support
            .iter()
            .enumerate()
            .filter(|(_, f)| **f != NO_FIX)
            .map(|(i, _)| {
                let c = self.cell_center(i);
                (i, (0..3).map(|a| (c[a] - at[a]).powi(2)).sum::<f64>())
            })
            .min_by(|a, b| a.1.total_cmp(&b.1))?;
        let distance = d2.sqrt();
        Some(NearestSupport { fix: self.near_support[i] as usize, distance, beside: distance <= self.h * 3f64.sqrt() * (1.0 + 1e-9) })
    }

    pub fn max_near_supports(&self) -> Option<Extreme> {
        self.near_support_peak(Readout::Scalar)
    }

    pub fn max_near_supports_ratio(&self, scale: &dyn Fn(&[V3]) -> Vec<f64>, mixed: Mixed) -> Option<Extreme> {
        self.near_support_peak(Readout::Ratio(scale, mixed))
    }

    fn near_support_peak(&self, readout: Readout<'_>) -> Option<Extreme> {
        let near = (0..self.cells.len()).filter(|&i| self.cells[i].frac >= 0.5 && self.near_support[i] != NO_FIX);
        let (value, at) = match readout {
            Readout::Scalar => {
                let peaks = self.peaks();
                near.map(|i| peaks[i]).reduce(|b, x| if x.0 > b.0 { x } else { b })
            }
            Readout::Ratio(_, mixed) => {
                let one = self.of_one_material(&near.collect::<Vec<_>>(), mixed);
                let reads = one.into_iter().flat_map(|ci| self.reads_of(ci).iter().copied());
                readout.values(reads).map(|(_, v, at)| (v, at)).max_by(|a, b| a.0.total_cmp(&b.0))
            }
        }?;
        Some(Extreme { value, at })
    }

    pub fn max_rotation(&self) -> Option<Extreme> {
        if self.physics.ndof() != 3 {
            return None;
        }
        self.cells
            .iter()
            .enumerate()
            .filter(|(_, c)| c.frac >= 0.5)
            .map(|(i, _)| (i, small_turn(&self.element_u(i), self.cell_size(i))))
            .fold(None, |b: Option<(usize, f64)>, x| if b.is_none_or(|b| x.1 > b.1) { Some(x) } else { b })
            .map(|(i, v)| Extreme { value: v, at: self.cell_center(i) })
    }

    pub fn cell_scalar_percentiles(&self, qs: &[f64]) -> Result<Vec<f64>, String> {
        // Each cell weighs as its volume, so splitting cells moves no percentile.
        let mask = self.left_mask();
        let mut v: Vec<(f64, f64)> = self
            .reliable_cells(&mask)?
            .into_iter()
            .filter(|&i| mask.reads(i, self.cell_center(i)))
            .map(|i| (cell_scalar(self.physics, &self.cell_field[i]), 0.125f64.powi(self.cells[i].level as i32)))
            .collect();
        if v.is_empty() {
            return Err(format!("no cell's centre lies beyond {} mm of the sharp inside corners load passes: refine res", self.crease_margin().unwrap_or(0.0)));
        }
        v.sort_by(|a, b| a.0.total_cmp(&b.0));
        let first = v.first().map_or(0.0, |x| x.1);
        let (mut at, mut mid) = (0.0, Vec::with_capacity(v.len()));
        for &(_, w) in &v {
            mid.push(at + 0.5 * (w - first));
            at += w;
        }
        let total = mid.last().copied().unwrap_or(0.0);
        Ok(qs
            .iter()
            .map(|q| {
                let t = q * total;
                let k = mid.partition_point(|&m| m < t);
                let k = if k > 0 && (k == mid.len() || t - mid[k - 1] < mid[k] - t) { k - 1 } else { k };
                v[k].0
            })
            .collect())
    }

    pub fn grid_fields(&self) -> GridFields {
        let d = self.dims.map(|v| v as usize);
        let nc = d[0] * d[1] * d[2];
        let (mut scalar, mut frac) = (vec![f32::NAN; nc], vec![0.0f32; nc]);
        for (lin, &ci) in self.cell_at.iter().enumerate() {
            if ci != u32::MAX {
                let c = ci as usize;
                scalar[lin] = cell_scalar(self.physics, &self.cell_field[c]) as f32;
                frac[lin] = self.cells[c].frac as f32;
            }
        }
        let nd = self.physics.ndof();
        let n = [d[0] + 1, d[1] + 1, d[2] + 1];
        let mut node_values = vec![f32::NAN; n[0] * n[1] * n[2] * nd];
        let sc = 1i64 << self.depth;
        for (k, g) in self.node_idx.iter().enumerate().filter(|(_, g)| g.iter().all(|v| v % sc == 0)) {
            let lin = grid::index(g.map(|v| (v / sc) as usize), n);
            let u = self.nodal(k);
            for j in 0..nd {
                node_values[lin * nd + j] = u[j] as f32;
            }
        }
        GridFields { origin: self.origin, h: self.h, dims: d, cell_scalar: scalar, cell_frac: frac, node_values }
    }

    pub fn cells_on_grid(&self, per_cell: &[f64]) -> Vec<f32> {
        let mut v = vec![f32::NAN; self.cell_at.len()];
        for (lin, &ci) in self.cell_at.iter().enumerate() {
            if ci != u32::MAX {
                v[lin] = per_cell[ci as usize] as f32;
            }
        }
        v
    }

    pub(crate) fn cell_center(&self, i: usize) -> V3 {
        place(&self.grid(), &self.cells[i]).0
    }

    fn cell_size(&self, i: usize) -> f64 {
        place(&self.grid(), &self.cells[i]).1
    }

    pub fn cell_size_at(&self, p: V3) -> Option<f64> {
        self.cell_of(p).map(|(i, _)| self.cell_size(i))
    }

    fn cells_at(&self, i: [i64; 3]) -> std::ops::Range<usize> {
        cells_at(&self.cells, &self.cell_at, self.dims, i)
    }

    fn element_u(&self, ci: usize) -> [f64; 24] {
        let v = self.cell_values(ci);
        std::array::from_fn(|j| v[j])
    }

    fn cell_of(&self, p: V3) -> Option<(usize, V3)> {
        cell_of(&self.grid(), self.dims, &self.cells, &self.cell_at, p)
    }

    fn cell_near(&self, p: V3) -> Option<(usize, V3)> {
        if let Some(c) = self.cell_of(p) {
            return Some(c);
        }
        let g = self.grid();
        let at: [i64; 3] = std::array::from_fn(|a| ((p[a] - g.origin[a]) / g.h).floor() as i64);
        let mut best: Option<(f64, usize)> = None;
        for d in 0..27 {
            let i: [i64; 3] = std::array::from_fn(|a| at[a] + [d % 3, d / 3 % 3, d / 9][a] - 1);
            for ci in self.cells_at(i) {
                let (c, size) = place(&g, &self.cells[ci]);
                let gap: f64 = (0..3).map(|a| ((p[a] - c[a]).abs() - 0.5 * size).max(0.0).powi(2)).sum();
                if best.is_none_or(|b| gap < b.0) {
                    best = Some((gap, ci));
                }
            }
        }
        let ci = best?.1;
        let (c, size) = place(&g, &self.cells[ci]);
        let xi: V3 = std::array::from_fn(|a| (p[a] - c[a]) * 2.0 / size);
        let (idx, level, sub) = (self.cells[ci].idx, self.cells[ci].level, self.cells[ci].sub);
        let same: Vec<usize> = self.cells_at(idx).filter(|&k| self.cells[k].level == level && self.cells[k].sub == sub).collect();
        Some((same[nearest_piece(same.iter().map(|&k| self.cells[k].mask), xi)], xi))
    }

    pub fn value_near(&self, p: V3) -> Option<Vec<f64>> {
        let (ci, xi) = self.cell_near(p)?;
        Some(self.interpolate(ci, xi))
    }

    pub fn value_at(&self, p: V3) -> Option<Vec<f64>> {
        let (ci, xi) = self.cell_of(p)?;
        Some(self.interpolate(ci, xi))
    }

    fn interpolate(&self, ci: usize, xi: V3) -> Vec<f64> {
        let (nd, v) = (self.physics.ndof(), self.cell_values(ci));
        (0..nd).map(|d| (0..8).map(|k| shape_n(k, xi) * v[k * nd + d]).sum()).collect()
    }

    /// σ:ε (twice the strain energy density) from the element's strain at the point, not the centre.
    pub fn energy_density(&self, p: V3) -> Option<f64> {
        let Physics::Elastic { .. } = self.physics else { return None };
        let (ci, xi) = self.cell_of(p)?;
        let c = &self.cells[ci];
        let xi = xi.map(|v| v.clamp(-1.0, 1.0));
        let b = b_matrix(xi);
        let dm = d_matrix(c.nu);
        let ue = self.element_u(ci);
        let eps: [f64; 6] = std::array::from_fn(|k| (0..24).map(|j| b[k][j] * ue[j]).sum::<f64>() * 2.0 / self.cell_size(ci));
        if let Some(lam) = &c.lam {
            let sigma = laminate_mean(lam, true, &eps);
            return Some(c.mult * (0..6).map(|k| eps[k] * sigma[k]).sum::<f64>());
        }
        let e = c.coef * c.mult;
        Some((0..6).map(|k| eps[k] * e * (0..6).map(|j| dm[k][j] * eps[j]).sum::<f64>()).sum())
    }

    pub fn field_at(&self, p: V3) -> Option<([f64; 6], f64, f64)> {
        let (ci, _) = self.cell_of(p)?;
        let v = self.cell_field[ci];
        Some((v, cell_scalar(self.physics, &v), self.cells[ci].frac))
    }

    pub fn mode_extent(&self, k: usize) -> Option<f64> {
        let shape = self.mode_shapes.get(k.checked_sub(1)?)?;
        let nd = self.physics.ndof();
        let s = spread_of((0..self.node_idx.len()).filter(|n| (n + 1) * nd <= shape.len()).map(|n| (self.node_pos(n), (0..nd).map(|d| shape[n * nd + d].powi(2)).sum::<f64>())));
        Some(s.iter().map(|v| v * v).sum::<f64>().sqrt())
    }

    pub fn mode(&self, k: usize) -> Option<Solution> {
        Some(self.shaped(self.mode_shapes.get(k.checked_sub(1)?)?))
    }

    fn shaped(&self, shape: &[f64]) -> Solution {
        let mut s = self.clone();
        s.fields_changed();
        s.u = shape.to_vec();
        s.held = Vec::new();
        let b0 = b_matrix([0.0; 3]);
        let g = s.grid();
        s.cell_field = s
            .cells
            .iter()
            .map(|c| {
                let ue: Vec<f64> = (0..24).map(|j| s.u[c.nodes[j / 3] as usize * 3 + j % 3]).collect();
                let eps: [f64; 6] = std::array::from_fn(|r| (0..24).map(|j| b0[r][j] * ue[j]).sum::<f64>() * 2.0 / place(&g, c).1);
                if let Some(lam) = &c.lam {
                    return laminate_mean(lam, true, &eps).map(|v| v * c.mult);
                }
                let dm = d_matrix(c.nu);
                std::array::from_fn(|r| c.coef * c.mult * (0..6).map(|q| dm[r][q] * eps[q]).sum::<f64>())
            })
            .collect();
        s
    }

    pub fn field_at_point(&self, p: V3) -> Option<([f64; 6], f64, f64)> {
        let (ci, xi) = self.cell_of(p)?;
        let v = self.fields_in_cell(ci, &[xi])?[0];
        Some((v, cell_scalar(self.physics, &v), self.cells[ci].frac))
    }

    fn fields_in_cell(&self, ci: usize, xis: &[V3]) -> Option<Vec<[f64; 6]>> {
        let scalar = |f: &[f64; 6]| cell_scalar(self.physics, f);
        self.cell_fields(ci, xis, false, |[a, b]| a.into_iter().chain(b).max_by(|p, q| scalar(p).total_cmp(&scalar(q))).expect("a material"))
    }

    fn laminate_fields(&self, ci: usize, xis: &[V3], either: bool) -> Option<Vec<[Option<[f64; 6]>; 2]>> {
        self.cells[ci].lam.as_ref()?;
        self.cell_fields(ci, xis, either, |fields| fields)
    }

    fn cell_fields<T>(&self, ci: usize, xis: &[V3], either: bool, read: impl Fn([Option<[f64; 6]>; 2]) -> T) -> Option<Vec<T>> {
        let c = &self.cells[ci];
        let lam = c.lam.as_deref();
        let size = self.cell_size(ci);
        let mut xis: Vec<V3> = xis.iter().map(|xi| xi.map(|v| v.clamp(-2.0, 2.0))).collect();
        let elastic = matches!(self.physics, Physics::Elastic { .. });
        let laminate = |lam: &Laminate, xi, strain: &[f64]| {
            let [a, b] = lam.stresses(elastic, strain).map(|f| f.map(|v| v * c.mult));
            let (ra, rb) = if either { (true, true) } else { lam.at(xi) };
            read([ra.then_some(a), rb.then_some(b)])
        };
        if elastic {
            let moments = c.material.as_deref().copied().unwrap_or_else(full_moments);
            let u = self.element_u(ci);
            if let Some(lam) = lam {
                let strains = laminate_strains(lam, &moments, &u, &xis, size)?;
                return Some(strains.iter().zip(xis).map(|(e, xi)| laminate(lam, xi, e)).collect());
            }
            xis.push([0.0; 3]);
            let mut strains = element_basis(self.physics).strains(c.nu, &moments, &u, &xis, size)?;
            let centre = strains.pop().expect("centre strain");
            let dm = d_matrix(c.nu);
            let v0 = self.cell_field[ci];
            return Some(
                strains
                    .iter()
                    .map(|e| {
                        let field = std::array::from_fn(|k| v0[k] + c.coef * c.mult * (0..6).map(|j| dm[k][j] * (e[j] - centre[j])).sum::<f64>());
                        read([Some(field), None])
                    })
                    .collect(),
            );
        }
        let temperatures = self.cell_values(ci);
        let scale = c.coef * c.mult * 2.0 / size;
        Some(
            xis.into_iter()
                .map(|xi| {
                    let mut field = if lam.is_some() { [0.0; 6] } else { self.cell_field[ci] };
                    for (i, &t) in temperatures.iter().enumerate() {
                        let dn = shape_dn(i, xi);
                        if lam.is_some() {
                            for a in 0..3 {
                                field[a] += dn[a] * 2.0 / size * t;
                            }
                        } else {
                            let centre = shape_dn(i, [0.0; 3]);
                            for a in 0..3 {
                                field[a] -= scale * (dn[a] - centre[a]) * t;
                            }
                        }
                    }
                    match lam {
                        Some(lam) => laminate(lam, xi, &field[..3]),
                        None => read([Some(field), None]),
                    }
                })
                .collect(),
        )
    }

    fn climbed(&self) -> Option<&(Vec<(u32, V3)>, Vec<u32>)> {
        let c = self.corners.as_deref()?;
        let cell = if self.fields_set { &self.climbed } else { &c.climbed };
        Some(ink_kernel::once::get_or_compute::<(Vec<(u32, V3)>, Vec<u32>)>(cell, || {
            let Ok(top) = self.max_cell_scalar().map(|e| e.value) else { return (Vec::new(), Vec::new()) };
            let mask = self.left_mask();
            let counts: Vec<u32> = (0..self.cells.len()).map(|ci| mask.count(ci) as u32).collect();
            (self.climb(&c.shape, &c.ctx, &mask, top, None), counts)
        }))
    }

    fn climb(&self, shape: &Arc<Tape>, ctx: &Ctx, mask: &Mask, top: f64, only: Option<&[bool]>) -> Vec<(u32, V3)> {
        let g = self.grid();
        let finest = self.cells.iter().map(|c| c.level).max().unwrap_or(0);
        let mut start: Vec<Option<(f64, V3)>> = vec![None; self.cells.len()];
        for &(ci, v, at) in self.reads() {
            let ci = ci as usize;
            if only.is_some_and(|o| !o[ci]) || !v.is_finite() {
                continue;
            }
            let surface = at != place(&g, &self.cells[ci]).0;
            if surface && self.cells[ci].frac >= 0.5 && mask.reads(ci, at) && start[ci].is_none_or(|s| v > s.0) {
                start[ci] = Some((v, at));
            }
        }
        let corners: Vec<V3> = (0..8).map(|k| std::array::from_fn(|a| if k >> a & 1 == 1 { 2.0 } else { -2.0 })).collect();
        let starts: Vec<(usize, f64, V3)> = start
            .iter()
            .enumerate()
            .filter_map(|(i, s)| s.map(|s| (i, s.0, s.1)))
            .filter(|&(i, _, _)| self.away(mask, i) && self.fields_in_cell(i, &corners).is_some_and(|fs| fs.iter().any(|f| !(cell_scalar(self.physics, f) < top))))
            .collect();
        let mut found: Vec<(u32, V3)> = starts
            .par_iter()
            .filter_map(|&(ci, v0, p0)| {
                let (ctr, size) = place(&g, &self.cells[ci]);
                let xi = |p: V3| -> V3 { std::array::from_fn(|a| (p[a] - ctr[a]) * 2.0 / size) };
                let inside = |p: V3| xi(p).iter().all(|v| v.abs() <= 2.0);
                let value = |pts: &[V3]| -> Option<Vec<f64>> {
                    let xs: Vec<V3> = pts.iter().map(|&p| xi(p)).collect();
                    self.fields_in_cell(ci, &xs).map(|fs| fs.iter().map(|f| cell_scalar(self.physics, f)).collect())
                };
                let onto = |p: V3| -> Option<(V3, V3)> {
                    let mut q = p;
                    for _ in 0..4 {
                        let gr = eval_grads(shape, ctx, &[q])[0];
                        let n2 = gr[1] * gr[1] + gr[2] * gr[2] + gr[3] * gr[3];
                        if !(n2 > 0.0) {
                            return None;
                        }
                        q = std::array::from_fn(|a| q[a] - gr[0] * gr[1 + a] / n2);
                    }
                    let gr = eval_grads(shape, ctx, &[q])[0];
                    let n = v3::direction([gr[1], gr[2], gr[3]])?;
                    (gr[0].abs() <= 1e-6 * size * v3::norm([gr[1], gr[2], gr[3]])).then_some((q, n))
                };
                let takes = |q: V3, n: V3| surface_cell(&self.cells, &|i| self.cells_at(i), &g, finest, q, n, &|c| self.cells[c].frac >= 0.5).is_none_or(|c| c.0 == ci);
                let (p, n) = onto(p0)?;
                let v = value(&[p])?[0];
                if !(v.is_finite() && v >= v0 - 1e-9 * v0.abs() && takes(p, n) && mask.reads(ci, p)) {
                    return None;
                }
                let (p, v) = ascend((p, n, v), size, &value, &onto, &|q, m| inside(q) && takes(q, m) && mask.reads(ci, q));
                (v > v0).then(|| (ci as u32, xi(p)))
            })
            .collect();
        found.sort_by_key(|p| p.0);
        found
    }

    fn climbed_reads(&self, mask: &Mask) -> Vec<(u32, f64, V3)> {
        let Some((cached, counts)) = self.climbed() else { return Vec::new() };
        let stale: Vec<bool> = counts.iter().enumerate().map(|(ci, &seen)| mask.count(ci) != seen as usize).collect();
        let read = |pts: &[(u32, V3)], skip_stale: bool| -> Vec<_> {
            pts.chunk_by(|a, b| a.0 == b.0)
                .filter(|group| !skip_stale || !stale[group[0].0 as usize])
                .flat_map(|group| self.read_group(group))
                .filter(|r| r.1.is_finite())
                .collect()
        };
        let mut reads = read(cached, true);
        if let Some(c) = self.corners.as_deref()
            && stale.contains(&true)
            && let Ok(top) = self.max_cell_scalar().map(|e| e.value)
        {
            reads.extend(read(&self.climb(&c.shape, &c.ctx, mask, top, Some(&stale)), false));
            reads.sort_by_key(|r| r.0);
        }
        reads
    }

    fn read_group(&self, group: &[(u32, V3)]) -> impl Iterator<Item = (u32, f64, V3)> + '_ {
        let ci = group[0].0;
        let xis: Vec<V3> = group.iter().map(|p| p.1).collect();
        let (ctr, size) = place(&self.grid(), &self.cells[ci as usize]);
        let fs = self.fields_in_cell(ci as usize, &xis);
        xis.into_iter().enumerate().map(move |(k, xi)| {
            let v = fs.as_ref().map_or(f64::NAN, |fs| cell_scalar(self.physics, &fs[k]));
            (ci, if v.is_finite() { v } else { f64::NAN }, at_xi(ctr, size, xi.map(|v| v.clamp(-2.0, 2.0))))
        })
    }

    pub fn climbed_scalar(&self) -> Option<Extreme> {
        self.climbed_peak(Readout::Scalar)
    }

    pub fn climbed_ratio(&self, scale: &dyn Fn(&[V3]) -> Vec<f64>, mixed: Mixed) -> Option<Extreme> {
        self.climbed_peak(Readout::Ratio(scale, mixed))
    }

    fn climbed_peak(&self, readout: Readout<'_>) -> Option<Extreme> {
        let _ = self.max_cell_scalar();
        self.beyond(|mask| {
            let reads = self.climbed_reads(mask);
            let one = match readout {
                Readout::Scalar => None,
                Readout::Ratio(_, mixed) => Some(self.of_one_material(&self.reliable_cells(mask)?, mixed)),
            };
            let reads = reads.into_iter().filter(|&(ci, _, at)| {
                let ci = ci as usize;
                mask.reads(ci, at) && one.as_ref().map_or_else(|| self.reliable(mask, ci), |one| one.binary_search(&ci).is_ok())
            });
            Ok(top(peaks_by_cell(readout.values(reads))))
        })
        .ok()
        .flatten()
    }

    fn reads(&self) -> &[(u32, f64, V3)] {
        ink_kernel::once::get_or_compute::<Vec<_>>(&self.reads, || {
            let g = self.grid();
            let groups: Vec<&[(u32, V3)]> = self.surface_points.chunk_by(|a, b| a.0 == b.0).collect();
            let surface: Vec<_> = groups.par_iter().flat_map_iter(|group| self.read_group(group)).collect();
            let mut out: Vec<(u32, f64, V3)> = self
                .cells
                .iter()
                .zip(&self.cell_field)
                .enumerate()
                .map(|(ci, (c, f))| {
                    let f = if c.lam.is_some() { self.fields_in_cell(ci, &[[0.0; 3]]).map_or([f64::NAN; 6], |f| f[0]) } else { *f };
                    (ci as u32, cell_scalar(self.physics, &f), place(&g, c).0)
                })
                .collect();
            out.extend(surface);
            out.sort_by_key(|r| r.0);
            out
        })
    }

    fn peaks(&self) -> &[(f64, V3)] {
        ink_kernel::once::get_or_compute::<Vec<_>>(&self.peaks, || {
            let mut out = vec![(f64::NEG_INFINITY, [0.0; 3]); self.cells.len()];
            for &(ci, v, at) in self.reads() {
                if v > out[ci as usize].0 {
                    out[ci as usize] = (v, at);
                }
            }
            out
        })
    }

    pub fn scalar_near(&self, p: V3) -> Option<f64> {
        if let Some((_, s, f)) = self.field_at(p)
            && f >= 0.25
        {
            return Some(s);
        }
        let mut best: Option<(f64, f64)> = None;
        for dz in -1..=1 {
            for dy in -1..=1 {
                for dx in -1..=1 {
                    let q = [p[0] + dx as f64 * self.h, p[1] + dy as f64 * self.h, p[2] + dz as f64 * self.h];
                    if let Some((ci, _)) = self.cell_of(q) {
                        let c = &self.cells[ci];
                        if c.frac > best.map_or(0.0, |b| b.1) {
                            best = Some((cell_scalar(self.physics, &self.cell_field[ci]), c.frac));
                        }
                    }
                }
            }
        }
        best.map(|b| b.0)
    }
}

fn ascend(
    (mut p, mut n, mut v): (V3, V3, f64),
    size: f64,
    value: &dyn Fn(&[V3]) -> Option<Vec<f64>>,
    onto: &dyn Fn(V3) -> Option<(V3, V3)>,
    allowed: &dyn Fn(V3, V3) -> bool,
) -> (V3, f64) {
    let d = 1e-3 * size;
    let mut step = 0.25 * size;
    for _ in 0..80 {
        if step < 1e-3 * size {
            break;
        }
        let probe: Vec<V3> = (0..6).map(|k| std::array::from_fn(|a| p[a] + if a == k / 2 { if k % 2 == 0 { d } else { -d } } else { 0.0 })).collect();
        let Some(fd) = value(&probe) else { break };
        let grad: V3 = std::array::from_fn(|a| (fd[2 * a] - fd[2 * a + 1]) / (2.0 * d));
        let gn = v3::dot(grad, n);
        let Some(t) = v3::direction(std::array::from_fn(|a| grad[a] - gn * n[a])) else { break };
        let next = onto(std::array::from_fn(|a| p[a] + step * t[a])).filter(|&(q, m)| allowed(q, m));
        match next.and_then(|(q, m)| value(&[q]).map(|w| (q, m, w[0]))) {
            Some((q, m, w)) if w.is_finite() && w > v => (p, n, v) = (q, m, w),
            _ => step *= 0.5,
        }
    }
    (p, v)
}

const TOP: usize = 4096;

fn top(mut v: Vec<(f64, V3, usize)>) -> Vec<(Extreme, usize)> {
    v.retain(|x| !x.0.is_nan());
    let order = |a: &(f64, V3, usize), b: &(f64, V3, usize)| b.0.total_cmp(&a.0).then(a.2.cmp(&b.2));
    if v.len() > TOP {
        v.select_nth_unstable_by(TOP - 1, order);
        v.truncate(TOP);
    }
    v.sort_by(order);
    v.into_iter().map(|(value, at, ci)| (Extreme { value, at }, ci)).collect()
}

impl Readout<'_> {
    fn values(self, mut reads: impl Iterator<Item = (u32, f64, V3)>) -> impl Iterator<Item = (u32, f64, V3)> {
        let scaled = if let Self::Ratio(scale, _) = self {
            let (values, points): (Vec<_>, Vec<_>) = reads.by_ref().map(|(ci, v, at)| ((ci, v), at)).unzip();
            Some(values.into_iter().zip(scale(&points)).zip(points).map(|(((ci, v), s), at)| (ci, v / s, at)))
        } else {
            None
        };
        scaled.into_iter().flatten().chain(reads).filter(|r| !r.1.is_nan())
    }
}

fn peaks_by_cell(reads: impl Iterator<Item = (u32, f64, V3)>) -> Vec<(f64, V3, usize)> {
    let mut peaks = Vec::<(f64, V3, usize)>::new();
    for (ci, v, at) in reads {
        let ci = ci as usize;
        match peaks.last_mut() {
            Some(p) if p.2 == ci => {
                if v > p.0 {
                    *p = (v, at, ci);
                }
            }
            _ => peaks.push((v, at, ci)),
        }
    }
    peaks
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_climb_from_beyond_a_corner_s_margin_stays_beyond_it() {
        let onto = |p: V3| Some(([p[0], p[1], 0.0], [0.0, 0.0, 1.0]));
        let value = |pts: &[V3]| Some(pts.iter().map(|p| p[0]).collect::<Vec<_>>());
        let (p, v) = ascend(([0.0; 3], [0.0, 0.0, 1.0], 0.0), 1.0, &value, &onto, &|q, _| q[0] <= 1.0);
        assert!(p[0] <= 1.0 && v > 0.99, "{p:?} {v}");
        let (p, _) = ascend(([0.0; 3], [0.0, 0.0, 1.0], 0.0), 1.0, &value, &onto, &|_, _| true);
        assert!(p[0] > 10.0, "{p:?}");
    }
}
