use crate::cells::SimCell;
use crate::multigrid::{Transfer, color_cells};
use crate::numerics::dot;
use crate::{CELL_GRAIN, GRAIN};
use rayon::prelude::*;

pub(crate) fn cells_at(cells: &[SimCell], cell_at: &[u32], dims: [i64; 3], idx: [i64; 3]) -> std::ops::Range<usize> {
    if (0..3).any(|a| !(0..dims[a]).contains(&idx[a])) {
        return 0..0;
    }
    match cell_at[ink_core::grid::index(idx.map(|v| v as usize), dims.map(|v| v as usize))] {
        u32::MAX => 0..0,
        k => k as usize..k as usize + cells[k as usize..].iter().take_while(|c| c.idx == idx).count(),
    }
}

pub(crate) struct Ptr(pub(crate) *mut f64);
unsafe impl Sync for Ptr {}
unsafe impl Send for Ptr {}

pub(crate) struct System {
    pub(crate) ndof: usize,
    pub(crate) ne: usize,
    pub(crate) cells: Vec<SimCell>,
    pub(crate) colors: Vec<Vec<u32>>,
    k_ref: Vec<Vec<f64>>,
    pub(crate) k_cut: Vec<Vec<f64>>,
    pub(crate) ndofs: usize,
    pub(crate) shift: Vec<f64>,
    /// The system gains w g g^T per term; restricted to coarse levels exactly, as P^T g.
    pub(crate) lowrank: Vec<(f64, Vec<f64>)>,
    pub(crate) runs: Vec<Vec<(u32, u32)>>,
    /// A hanging node is no unknown: its dofs stay 0 in the system's vectors (`fold`, `expand`).
    pub(crate) hang_of: Vec<u32>,
    pub(crate) hang: Vec<Vec<(u32, f64)>>,
    pub(crate) scale: i64,
    pub(crate) across: Option<DofMatrix>,
}

pub(crate) struct DofMatrix {
    rows: Vec<u32>,
    cols: Vec<u32>,
    vals: Vec<f64>,
}

impl DofMatrix {
    pub(crate) fn from_entries(n: usize, e: &std::collections::HashMap<(u32, u32), f64>) -> DofMatrix {
        let mut list: Vec<((u32, u32), f64)> = e.iter().map(|(k, v)| (*k, *v)).collect();
        list.sort_unstable_by_key(|x| x.0);
        let mut rows = vec![0u32; n + 1];
        for ((r, _), _) in &list {
            rows[*r as usize + 1] += 1;
        }
        for i in 0..n {
            rows[i + 1] += rows[i];
        }
        DofMatrix { rows, cols: list.iter().map(|x| x.0.1).collect(), vals: list.iter().map(|x| x.1).collect() }
    }

    pub(crate) fn entries(&self) -> impl Iterator<Item = (usize, usize, f64)> + '_ {
        (0..self.rows.len() - 1).flat_map(move |r| (self.rows[r] as usize..self.rows[r + 1] as usize).map(move |e| (r, self.cols[e] as usize, self.vals[e])))
    }

    fn apply_add(&self, x: &[f64], y: &mut [f64]) {
        y.par_iter_mut().with_min_len(GRAIN).enumerate().for_each(|(r, out)| {
            for e in self.rows[r] as usize..self.rows[r + 1] as usize {
                *out += self.vals[e] * x[self.cols[e] as usize];
            }
        });
    }

    pub(crate) fn coarsen(&self, t: &Transfer, ncoarse: usize, nd: usize) -> DofMatrix {
        let mut out = std::collections::HashMap::new();
        for (r, c, v) in self.entries() {
            let (n, m) = (r / nd, c / nd);
            for a in t.rows[n] as usize..t.rows[n + 1] as usize {
                for b in t.rows[m] as usize..t.rows[m + 1] as usize {
                    *out.entry((t.cols[a] * nd as u32 + (r % nd) as u32, t.cols[b] * nd as u32 + (c % nd) as u32)).or_insert(0.0) += t.w[a] * v * t.w[b];
                }
            }
        }
        DofMatrix::from_entries(ncoarse * nd, &out)
    }
}

impl System {
    /// `k_ref` and `k_cut` arrive by rows and are kept by columns. They are not symmetric to the bit,
    /// so an entry's column is its own, not its row's.
    pub(crate) fn new(ndof: usize, cells: Vec<SimCell>, mut k_ref: Vec<Vec<f64>>, mut k_cut: Vec<Vec<f64>>, nodes: usize, hang: &[(u32, Vec<(u32, f64)>)], scale: i64) -> System {
        let ne = 8 * ndof;
        k_ref.par_iter_mut().chain(k_cut.par_iter_mut()).for_each(|k| transpose(k, ne));
        let (colors, runs) = color_cells(&cells);
        let mut hang_of = if hang.is_empty() { Vec::new() } else { vec![u32::MAX; nodes] };
        for (i, (n, _)) in hang.iter().enumerate() {
            hang_of[*n as usize] = i as u32;
        }
        let hang = hang.iter().map(|h| h.1.clone()).collect();
        System { ndof, ne, cells, colors, k_ref, k_cut, ndofs: nodes * ndof, shift: Vec::new(), lowrank: Vec::new(), runs, hang_of, hang, scale, across: None }
    }

    pub(crate) fn hangs(&self, c: &SimCell) -> bool {
        !self.hang_of.is_empty() && c.nodes.iter().any(|&n| self.hang_of[n as usize] != u32::MAX)
    }

    pub(crate) fn weighted_dofs(&self, c: &SimCell) -> Vec<Vec<(u32, f64)>> {
        let nd = self.ndof;
        (0..self.ne)
            .map(|i| {
                let (n, d) = (c.nodes[i / nd], (i % nd) as u32);
                match self.hang_of.get(n as usize) {
                    Some(&h) if h != u32::MAX => self.hang[h as usize].iter().map(|&(m, w)| (m * nd as u32 + d, w)).collect(),
                    _ => vec![(n * nd as u32 + d, 1.0)],
                }
            })
            .collect()
    }

    pub(crate) fn fold(&self, v: &mut [f64], nd: usize) {
        for (n, &h) in self.hang_of.iter().enumerate().filter(|(_, h)| **h != u32::MAX) {
            for d in 0..nd {
                let x = std::mem::take(&mut v[n * nd + d]);
                for &(m, w) in &self.hang[h as usize] {
                    v[m as usize * nd + d] += w * x;
                }
            }
        }
    }

    pub(crate) fn folded(&self, terms: Vec<(f64, Vec<f64>)>) -> Vec<(f64, Vec<f64>)> {
        terms
            .into_iter()
            .map(|(w, mut g)| {
                self.fold(&mut g, self.ndof);
                (w, g)
            })
            .collect()
    }

    pub(crate) fn expand(&self, v: &mut [f64], nd: usize) {
        for (n, &h) in self.hang_of.iter().enumerate().filter(|(_, h)| **h != u32::MAX) {
            for d in 0..nd {
                v[n * nd + d] = self.hang[h as usize].iter().map(|&(m, w)| w * v[m as usize * nd + d]).sum();
            }
        }
    }

    pub(crate) fn element(&self, c: &SimCell, ue: &[f64], ye: &mut [f64]) {
        let mut u = [[0.0; 24]];
        u[0][..ue.len()].copy_from_slice(ue);
        let mut y = [[0.0; 24]];
        self.elements(c, &u, &mut y);
        ye.copy_from_slice(&y[0][..ye.len()]);
    }

    fn elements<const M: usize>(&self, c: &SimCell, ue: &[[f64; 24]; M], ye: &mut [[f64; 24]; M]) {
        let (k, s) = self.matrix(c);
        match self.ne {
            24 => by_columns::<24, M>(k, s, ue, ye),
            8 => by_columns::<8, M>(k, s, ue, ye),
            ne => {
                for (ue, ye) in ue.iter().zip(ye) {
                    for (i, y) in ye[..ne].iter_mut().enumerate() {
                        *y = s * (0..ne).map(|j| k[j * ne + i] * ue[j]).sum::<f64>();
                    }
                }
            }
        }
    }

    pub(crate) fn dofs(&self, c: &SimCell) -> [u32; 24] {
        let mut d = [0u32; 24];
        for (i, &n) in c.nodes.iter().enumerate() {
            for k in 0..self.ndof {
                d[i * self.ndof + k] = n * self.ndof as u32 + k as u32;
            }
        }
        d
    }

    pub(crate) fn apply(&self, x: &[f64], y: &mut [f64]) {
        self.applies([x], [y]);
    }

    pub(crate) fn applies<const M: usize>(&self, x: [&[f64]; M], mut y: [&mut [f64]; M]) {
        let ne = self.ne;
        for y in y.iter_mut() {
            y.par_iter_mut().with_min_len(GRAIN).for_each(|v| *v = 0.0);
        }
        let yp: [Ptr; M] = std::array::from_fn(|v| Ptr(y[v].as_mut_ptr()));
        for color in &self.colors {
            color.par_iter().with_min_len(CELL_GRAIN).for_each(|&ci| {
                let c = &self.cells[ci as usize];
                let d = self.dofs(c);
                let ue: [[f64; 24]; M] = std::array::from_fn(|v| std::array::from_fn(|i| if i < ne { x[v][d[i] as usize] } else { 0.0 }));
                let mut ye = [[0.0; 24]; M];
                self.elements(c, &ue, &mut ye);
                for (p, ye) in yp.iter().zip(&ye) {
                    for i in 0..ne {
                        // SAFETY: cells of one colour share no nodes, so no two threads write the same dof.
                        unsafe { *p.0.add(d[i] as usize) += ye[i] };
                    }
                }
            });
        }
        for runs in &self.runs {
            runs.par_iter().for_each(|&(a, b)| {
                for c in &self.cells[a as usize..b as usize] {
                    let mut ye = [[0.0; 24]; M];
                    if !self.hangs(c) {
                        let d = self.dofs(c);
                        let ue: [[f64; 24]; M] = std::array::from_fn(|v| std::array::from_fn(|i| if i < ne { x[v][d[i] as usize] } else { 0.0 }));
                        self.elements(c, &ue, &mut ye);
                        for (p, ye) in yp.iter().zip(&ye) {
                            for i in 0..ne {
                                // SAFETY: runs of one colour are grid cells sharing no nodes, nor any their children hang on.
                                unsafe { *p.0.add(d[i] as usize) += ye[i] };
                            }
                        }
                        continue;
                    }
                    let dofs = self.weighted_dofs(c);
                    let ue: [[f64; 24]; M] = std::array::from_fn(|v| std::array::from_fn(|i| dofs.get(i).map_or(0.0, |l| l.iter().map(|&(g, w)| w * x[v][g as usize]).sum())));
                    self.elements(c, &ue, &mut ye);
                    for (p, ye) in yp.iter().zip(&ye) {
                        for (l, y) in dofs.iter().zip(ye) {
                            for &(g, w) in l {
                                // SAFETY: as above.
                                unsafe { *p.0.add(g as usize) += w * y };
                            }
                        }
                    }
                }
            });
        }
        for (x, y) in x.into_iter().zip(y) {
            if let Some(e) = &self.across {
                e.apply_add(x, y);
            }
            if !self.shift.is_empty() {
                y.par_iter_mut().with_min_len(GRAIN).zip(x).zip(&self.shift).for_each(|((y, x), s)| *y += s * x);
            }
            for (w, g) in &self.lowrank {
                let c = w * dot(g, x);
                y.par_iter_mut().with_min_len(GRAIN).zip(g).for_each(|(y, g)| *y += c * g);
            }
        }
    }

    fn cell_diagonal(&self) -> Vec<f64> {
        let mut diag = vec![0.0; self.ndofs];
        let ne = self.ne;
        for c in &self.cells {
            let (k, s) = self.matrix(c);
            if !self.hangs(c) {
                let d = self.dofs(c);
                for i in 0..ne {
                    diag[d[i] as usize] += s * k[i * ne + i];
                }
                continue;
            }
            let dofs = self.weighted_dofs(c);
            for (i, a) in dofs.iter().enumerate() {
                for (j, b) in dofs.iter().enumerate() {
                    for &(g, w) in a {
                        for &(g2, w2) in b {
                            if g == g2 {
                                diag[g as usize] += s * w * w2 * k[j * ne + i];
                            }
                        }
                    }
                }
            }
        }
        if let Some(e) = &self.across {
            for (r, _, v) in e.entries().filter(|e| e.0 == e.1) {
                diag[r] += v;
            }
        }
        diag
    }

    /// Holds unloaded free motions g by w h h^T, h = D g, w = 1 / g^T D g: the smoother's diagonal is left
    /// alone however far D ranges (a uniform weight swamped void cells' diagonal and stalled CG).
    pub(crate) fn hold(&mut self, motions: &[Vec<f64>]) {
        let d = self.cell_diagonal();
        for g in motions {
            let h: Vec<f64> = d.iter().zip(g).map(|(d, g)| d * g).collect();
            self.lowrank.push((1.0 / dot(g, &h), h));
        }
    }

    pub(crate) fn diagonal(&self) -> Vec<f64> {
        let mut diag = self.cell_diagonal();
        for (d, s) in diag.iter_mut().zip(&self.shift) {
            *d += s;
        }
        for (w, g) in &self.lowrank {
            for (d, g) in diag.iter_mut().zip(g) {
                *d += w * g * g;
            }
        }
        diag
    }

    pub(crate) fn matrix(&self, c: &SimCell) -> (&[f64], f64) {
        if c.cut == u32::MAX { (&self.k_ref[c.mat as usize], c.coef * c.mult) } else { (&self.k_cut[c.cut as usize], c.mult) }
    }
}

fn transpose(k: &mut [f64], n: usize) {
    for i in 0..n {
        for j in i + 1..n {
            k.swap(i * n + j, j * n + i);
        }
    }
}

/// Each row's sum runs in order from -0.0: the same bits as the row's own `sum`.
fn by_columns<const NE: usize, const M: usize>(k: &[f64], s: f64, ue: &[[f64; 24]; M], ye: &mut [[f64; 24]; M]) {
    let columns: &[[f64; NE]; NE] = k.as_chunks::<NE>().0[..NE].try_into().expect("a cell's matrix");
    let mut sum = [[-0.0; NE]; M];
    for (j, column) in columns.iter().enumerate() {
        for (sum, ue) in sum.iter_mut().zip(ue) {
            let u = ue[j];
            for (a, k) in sum.iter_mut().zip(column) {
                *a += k * u;
            }
        }
    }
    for (ye, sum) in ye.iter_mut().zip(sum) {
        for (y, a) in ye[..NE].iter_mut().zip(sum) {
            *y = s * a;
        }
    }
}
