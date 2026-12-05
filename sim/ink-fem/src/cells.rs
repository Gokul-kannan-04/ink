use crate::eval::{Ctx, eval_grads, eval_interval, eval_points};
use crate::laminate::Laminate;
use crate::occupancy::{Classified, Cov, slope, unit_normal};
use crate::octree::Grid;
use crate::tape::Tape;
use ink_core::{V3, grid, interval, tape, v3};
use ink_kernel::mesh::find;
use std::sync::Arc;

/// Samples per axis in a cut cell: K^3 = 64 is one u64 mask and one SIMD batch.
pub(crate) const K: usize = 4;
/// Void stiffness relative to solid (finite cell method), keeping nearly-empty cells' K nonsingular.
pub(crate) const ALPHA: f64 = 1e-6;
pub(crate) const MIN_FRACTION: f64 = 0.03;
pub(crate) const LEND: f64 = 0.5;
pub const VOID_SHARE: f64 = ALPHA * (1.0 - MIN_FRACTION) / MIN_FRACTION;

pub(crate) fn void_stiffness(frac: f64) -> f64 {
    if frac < MIN_FRACTION { VOID_SHARE * frac } else { ALPHA }
}

const _: () = assert!(K * K * K == 64);
pub(crate) const ALL: u64 = u64::MAX;

pub(crate) fn sample_chords(shape: &Arc<Tape>, ctx: &Ctx, pts: &[V3], size: f64, reach: f64) -> Vec<[Option<f64>; 2]> {
    if pts.is_empty() {
        return Vec::new();
    }
    let s = size / K as f64;
    let far = (reach / s).ceil() as i64 + 1;
    let t = &{
        let span = far as f64 * s;
        let b: [interval::I; 3] = std::array::from_fn(|a| {
            let (lo, hi) = pts.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), p| (lo.min(p[a]), hi.max(p[a])));
            interval::I::new(lo - span, hi + span)
        });
        let mut ch = vec![tape::BOTH; shape.len()];
        eval_interval(shape, ctx, b, Some(&mut ch));
        shape.narrowed(&ch)
    };
    let offsets: Vec<f64> = {
        let fine = (-8..=8).map(|k| k as f64 / 8.0);
        let coarse = (3..=2 * far).map(|k| k as f64 / 2.0);
        let mut v: Vec<f64> = coarse.clone().map(|d| -d).chain(fine).chain(coarse).collect();
        v.sort_by(f64::total_cmp);
        v
    };
    let n = offsets.len();
    let mid = offsets.iter().position(|&d| d == 0.0).expect("the centre");
    let mut out = vec![[None, None]; pts.len()];
    let g = eval_grads(t, ctx, pts);
    let (mut lines, mut along): (Vec<usize>, Vec<V3>) = (Vec::new(), Vec::new());
    for (i, g) in g.iter().enumerate() {
        let slope = slope(g);
        if slope > 0.0 && slope.is_finite() && g[0].abs() / slope >= 0.5 * reach {
            out[i][usize::from(g[0] > 0.0)] = Some(f64::INFINITY);
            continue;
        }
        let dirs: Vec<V3> = match unit_normal(g) {
            Some(d) => vec![d],
            None => vec![[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
        };
        for d in dirs {
            lines.push(i);
            along.extend(offsets.iter().map(|&k| v3::add(pts[i], v3::scale(d, k * s))));
        }
    }
    let mut f = Vec::new();
    eval_points(t, ctx, &along, &mut f);
    // Off its zero a field that is not a distance turns its gradient where it scales; where the
    // surface's normal at the crossing turns from the line by more than TURNED, recast the line along it.
    let mut again: Vec<(usize, V3)> = Vec::new();
    let at: Vec<(usize, V3)> = (0..lines.len())
        .filter_map(|j| {
            let line = &f[j * n..(j + 1) * n];
            let cross = (1..n).filter(|&k| (line[k - 1] > 0.0) != (line[k] > 0.0)).min_by_key(|&k| (k as i64 - mid as i64).abs());
            cross.map(|k| (j, along[j * n + k]))
        })
        .collect();
    let gc = eval_grads(t, ctx, &at.iter().map(|x| x.1).collect::<Vec<V3>>());
    for ((j, _), gc) in at.iter().zip(&gc) {
        let Some(normal) = unit_normal(gc) else { continue };
        let d = v3::direction(v3::sub(along[j * n + mid + 1], along[j * n + mid])).unwrap_or(normal);
        let (here, there) = (slope(&g[lines[*j]]), slope(gc));
        let scaled = !(there <= SCALED * here && here <= SCALED * there);
        if scaled && v3::dot(normal, d).abs() < TURNED {
            again.push((*j, normal));
        }
    }
    if !again.is_empty() {
        let line_of = |j: usize, d: V3| -> Vec<V3> { offsets.iter().map(|&k| v3::add(pts[lines[j]], v3::scale(d, k * s))).collect() };
        let pts2: Vec<V3> = again.iter().flat_map(|&(j, d)| line_of(j, d)).collect();
        let mut f2 = Vec::new();
        eval_points(t, ctx, &pts2, &mut f2);
        for (q, &(j, _)) in again.iter().enumerate() {
            f[j * n..(j + 1) * n].copy_from_slice(&f2[q * n..(q + 1) * n]);
        }
    }
    for (j, &i) in lines.iter().enumerate() {
        let line = &f[j * n..(j + 1) * n];
        for (phase, chord) in out[i].iter_mut().enumerate() {
            let of = |k: usize| (line[k] > 0.0) == (phase == 1);
            let Some(at) = (0..=8).flat_map(|d| [mid - d, mid + d]).find(|&k| of(k)) else { continue };
            let hi = (at..n).take_while(|&k| of(k)).last().expect("at");
            let lo = (0..=at).rev().take_while(|&k| of(k)).last().expect("at");
            let c = if lo == 0 || hi + 1 == n { f64::INFINITY } else { (offsets[hi + 1] - offsets[lo - 1]) * s };
            *chord = Some(chord.map_or(c, |v: f64| v.min(c)));
        }
    }
    out
}

const TURNED: f64 = 0.985;
const SCALED: f64 = 1.5;

/// A trilinear cell cannot hold a feature thinner than THIN cells across: such cells are split.
pub(crate) const THIN: f64 = 2.0;

pub(crate) const MATERIAL: u8 = 1;
pub(crate) const AIR: u8 = 2;
pub(crate) const PROPERTY: u8 = 4;
pub(crate) const PROPERTY_SHRINK: f64 = 1e-6;
pub(crate) const PROPERTY_ROUNDING: f64 = 1e-9;
pub(crate) const PROPERTY_STEEP: f64 = 8.0;
pub(crate) const PROPERTY_UNSEEN: f64 = 0.01;

/// Grid-convergence test on a property's ranges over boxes a quarter, half and whole cell wide:
/// order clamped to [1, 2] so a step cannot read as a resolved smooth variation.
pub fn variation_resolved(r: f64, r2: f64, r4: f64) -> bool {
    if r4 == 0.0 {
        return true;
    }
    let (d1, d2) = (r2 - r, r4 - r2);
    let round = 1.0 + PROPERTY_ROUNDING;
    if !(r.is_finite() && r2.is_finite() && r4.is_finite()) || d1 <= 0.0 || d2 <= d1 || d2 > 4.0 * d1 * round {
        return false;
    }
    let p = (d2 / d1).log2().max(1.0);
    r <= round * d1.max(1.25 * d1 / (2f64.powf(p) - 1.0))
}

pub(crate) fn thin_and_resolved(occ: &[(f64, V3, Cov)], chords: &[[Option<f64>; 2]], size: f64) -> [(u64, u64); 2] {
    let mut out = [(0, 0); 2];
    for (i, c) in chords.iter().enumerate() {
        for (phase, (thin, resolved)) in out.iter_mut().enumerate() {
            let centre = (occ[i].0 >= 0.5) == (phase == 0);
            match c[phase] {
                Some(c) if c < THIN * size => *thin |= 1 << i,
                Some(_) if centre => *resolved |= 1 << i,
                _ => {}
            }
        }
    }
    out
}

pub(crate) const MAX_DEPTH: u8 = 3;

pub(crate) struct Numbering {
    pub(crate) cell_nodes: Vec<[u32; 8]>,
    pub(crate) node_idx: Vec<[i64; 3]>,
    pub(crate) hang: Vec<(u32, Vec<(u32, f64)>)>,
}

pub(crate) fn number(cells: &[Classified], dims: [i64; 3], depth: u8) -> Numbering {
    use std::collections::HashMap;
    let s = 1i64 << depth;
    let k = K as i64;
    let corner = |ci: usize, j: usize| -> [i64; 3] {
        let (lo, side) = lattice(&cells[ci], depth);
        std::array::from_fn(|a| lo[a] + ((j >> a) & 1) as i64 * side)
    };
    let mut child: HashMap<[i64; 3], (usize, usize)> = HashMap::new();
    for (i, c) in cells.iter().enumerate().filter(|(_, c)| c.level > 0) {
        child.entry(lattice(c, depth).0).and_modify(|r| r.1 = i + 1).or_insert((i, i + 1));
    }
    let nd = [dims[0] + 1, dims[1] + 1, dims[2] + 1];
    let nlin = |i: [i64; 3]| grid::index(i.map(|v| (v / s) as usize), nd.map(|v| v as usize));
    let mut nslots = (nd[0] * nd[1] * nd[2]) as usize;
    let mut cut_base = vec![u32::MAX; cells.len()];
    let mut off_grid: HashMap<[i64; 3], usize> = HashMap::new();
    for (ci, c) in cells.iter().enumerate() {
        if c.moments.is_some() {
            cut_base[ci] = nslots as u32;
            nslots += 8;
        } else if c.level > 0 {
            for j in 0..8 {
                let p = corner(ci, j);
                if p.iter().any(|v| v % s != 0) {
                    off_grid.entry(p).or_insert_with(|| {
                        nslots += 1;
                        nslots - 1
                    });
                }
            }
        }
    }
    let slot = |ci: usize, j: usize| -> usize {
        if cut_base[ci] != u32::MAX {
            return cut_base[ci] as usize + j;
        }
        let p = corner(ci, j);
        if p.iter().all(|v| v % s == 0) { nlin(p) } else { off_grid[&p] }
    };
    let mut parent: Vec<u32> = (0..nslots as u32).collect();
    let mut join = |a: usize, b: usize| {
        let (ra, rb) = (find(&mut parent, a as u32), find(&mut parent, b as u32));
        parent[ra as usize] = rb;
    };
    let mut hanging: Vec<(usize, i64, Vec<(usize, f64)>)> = Vec::new();
    let offsets = (0..27).map(|d| [d % 3 - 1, (d / 3) % 3 - 1, d / 9 - 1]).filter(|o: &[i64; 3]| *o != [0, 0, 0]);
    for (ci, c) in cells.iter().enumerate() {
        let cut = c.moments.is_some();
        if c.level == 0 && !cut {
            continue;
        }
        let (lo, side) = lattice(c, depth);
        for off in offsets.clone() {
            let nlo: [i64; 3] = std::array::from_fn(|a| lo[a] + off[a] * side);
            let mut found = None;
            let mut up = side;
            while up < s {
                let at: [i64; 3] = std::array::from_fn(|a| nlo[a].div_euclid(up) * up);
                if let Some(&(a, b)) = child.get(&at) {
                    if lattice(&cells[a], depth).1 >= up {
                        found = Some(a..b);
                    }
                    break;
                }
                up *= 2;
            }
            let grid_cell: [i64; 3] = std::array::from_fn(|a| nlo[a].div_euclid(s));
            let others = match found {
                Some(r) => r,
                None if up < s => continue,
                None => {
                    let r = in_cell(cells, dims, grid_cell);
                    if r.is_empty() || cells[r.start].level > 0 {
                        continue;
                    }
                    r
                }
            };
            for cj in others {
                let o = &cells[cj];
                let (olo, oside) = lattice(o, depth);
                if oside == side {
                    if !cut || o.moments.is_some() && cj < ci || !touch(c.mask, o.mask, off) {
                        continue;
                    }
                    for j in 0..8 {
                        let g = corner(ci, j);
                        let d: [i64; 3] = std::array::from_fn(|a| g[a] - olo[a]);
                        if d.iter().all(|&v| v == 0 || v == side) {
                            let j2 = (0..3).map(|a| ((d[a] / side) as usize) << a).sum();
                            join(slot(ci, j), slot(cj, j2));
                        }
                    }
                    continue;
                }
                if !touch(c.mask, window(o.mask, olo, oside, nlo.map(|v| v * k), side), off) {
                    continue;
                }
                for j in 0..8 {
                    let g = corner(ci, j);
                    if (0..3).any(|a| g[a] != nlo[a] && g[a] != nlo[a] + side) {
                        continue;
                    }
                    let rel: [i64; 3] = std::array::from_fn(|a| g[a] - olo[a]);
                    let free: Vec<usize> = (0..3).filter(|&a| rel[a] != 0 && rel[a] != oside).collect();
                    let at_corner = |b: [i64; 3]| (0..3).map(|a| (b[a] as usize) << a).sum::<usize>();
                    if free.is_empty() {
                        join(slot(ci, j), slot(cj, at_corner(rel.map(|v| v / oside))));
                        continue;
                    }
                    let masters: Vec<(usize, f64)> = (0..1usize << free.len())
                        .map(|m| {
                            let mut b = rel.map(|v| v / oside);
                            let mut w = 1.0;
                            for (q, &a) in free.iter().enumerate() {
                                let t = rel[a] as f64 / oside as f64;
                                b[a] = (m >> q & 1) as i64;
                                w *= if b[a] == 1 { t } else { 1.0 - t };
                            }
                            (slot(cj, at_corner(b)), w)
                        })
                        .collect();
                    hanging.push((slot(ci, j), oside, masters));
                }
            }
        }
    }
    // A node joined from hangs on cells of two sizes hangs on the larger alone: re-find the largest
    // until nothing joins (one pass left a node hanging on itself and overflowed the stack).
    loop {
        for h in hanging.iter_mut() {
            h.0 = find(&mut parent, h.0 as u32) as usize;
        }
        hanging.sort_by_key(|h| (h.0, std::cmp::Reverse(h.1)));
        hanging.dedup_by(|b, a| a.0 == b.0 && a.1 > b.1);
        let mut joined = false;
        for at in hanging.chunk_by(|a, b| a.0 == b.0) {
            for h in &at[1..] {
                for (a, b) in at[0].2.iter().zip(&h.2) {
                    let (ra, rb) = (find(&mut parent, a.0 as u32), find(&mut parent, b.0 as u32));
                    parent[ra as usize] = rb;
                    joined |= ra != rb;
                }
            }
        }
        if !joined {
            break;
        }
    }
    hanging.dedup_by_key(|h| h.0);
    let mut node_of = vec![u32::MAX; nslots];
    let mut node_idx: Vec<[i64; 3]> = Vec::new();
    let mut cell_nodes: Vec<[u32; 8]> = vec![[0; 8]; cells.len()];
    for ci in 0..cells.len() {
        for j in 0..8 {
            let r = find(&mut parent, slot(ci, j) as u32) as usize;
            if node_of[r] == u32::MAX {
                node_of[r] = node_idx.len() as u32;
                node_idx.push(corner(ci, j));
            }
            cell_nodes[ci][j] = node_of[r];
        }
    }
    let direct: HashMap<u32, Vec<(u32, f64)>> = hanging
        .into_iter()
        .map(|(r, _, masters)| {
            let n = node_of[find(&mut parent, r as u32) as usize];
            (n, masters.into_iter().map(|(m, w)| (node_of[find(&mut parent, m as u32) as usize], w)).collect())
        })
        .collect();
    // Terminates: a hanging node's masters lie on a coarser lattice than it.
    fn free(n: u32, w: f64, direct: &HashMap<u32, Vec<(u32, f64)>>, out: &mut Vec<(u32, f64)>) {
        match direct.get(&n) {
            Some(m) => m.iter().for_each(|&(m, v)| free(m, w * v, direct, out)),
            None => out.push((n, w)),
        }
    }
    let mut hang: Vec<(u32, Vec<(u32, f64)>)> = direct
        .keys()
        .map(|&n| {
            let mut out = Vec::new();
            free(n, 1.0, &direct, &mut out);
            out.sort_unstable_by_key(|m| m.0);
            out.dedup_by(|b, a| {
                let same = a.0 == b.0;
                if same {
                    a.1 += b.1;
                }
                same
            });
            (n, out)
        })
        .collect();
    hang.sort_unstable_by_key(|h| h.0);
    Numbering { cell_nodes, node_idx, hang }
}

fn grow(mut m: u64) -> u64 {
    const NOT_HI: [u64; 3] = [0x7777_7777_7777_7777, 0x0FFF_0FFF_0FFF_0FFF, 0x0000_FFFF_FFFF_FFFF];
    const NOT_LO: [u64; 3] = [0xEEEE_EEEE_EEEE_EEEE, 0xFFF0_FFF0_FFF0_FFF0, 0xFFFF_FFFF_FFFF_0000];
    for (a, step) in [1u32, 4, 16].into_iter().enumerate() {
        m |= ((m & NOT_HI[a]) << step) | ((m & NOT_LO[a]) >> step);
    }
    m
}

pub(crate) fn pieces(material: u64) -> Vec<u64> {
    let (mut left, mut out) = (material, Vec::new());
    while left != 0 {
        let mut piece = left & left.wrapping_neg();
        loop {
            let g = grow(piece) & material;
            if g == piece {
                break;
            }
            piece = g;
        }
        out.push(piece);
        left &= !piece;
    }
    out
}

pub(crate) fn touch(a: u64, b: u64, off: [i64; 3]) -> bool {
    let k = K as i64;
    samples(a).filter(|p| !(0..3).any(|x| off[x] == 1 && p[x] != k - 1 || off[x] == -1 && p[x] != 0)).any(|p| {
        holds_in(
            b,
            std::array::from_fn(|x| match off[x] {
                1 => (0, 0),
                -1 => (k - 1, k - 1),
                _ => ((p[x] - 1).max(0), (p[x] + 1).min(k - 1)),
            }),
        )
    })
}

fn samples(mut mask: u64) -> impl Iterator<Item = [i64; 3]> {
    std::iter::from_fn(move || {
        (mask != 0).then(|| {
            let i = mask.trailing_zeros() as i64;
            mask &= mask - 1;
            sample_at(i)
        })
    })
}

fn sample_at(i: i64) -> [i64; 3] {
    let k = K as i64;
    [i % k, (i / k) % k, i / (k * k)]
}

fn holds_in(mask: u64, r: [(i64, i64); 3]) -> bool {
    let k = K as i64;
    (r[2].0..=r[2].1).any(|z| (r[1].0..=r[1].1).any(|y| (r[0].0..=r[0].1).any(|x| mask >> (x + k * y + k * k * z) & 1 == 1)))
}

pub(crate) fn touching(a: &impl Placed, b: &impl Placed) -> bool {
    let k = K as i64;
    let (alo, au) = lattice(a, MAX_DEPTH);
    let (blo, bu) = lattice(b, MAX_DEPTH);
    let (alo, blo) = (alo.map(|v| v * k), blo.map(|v| v * k));
    if (0..3).any(|x| alo[x] > blo[x] + k * bu || blo[x] > alo[x] + k * au) {
        return false;
    }
    samples(a.mask()).any(|p| {
        holds_in(
            b.mask(),
            std::array::from_fn(|x| {
                let s = alo[x] + p[x] * au - blo[x];
                ((s - 1).div_euclid(bu).max(0), (s + au).div_euclid(bu).min(k - 1))
            }),
        )
    })
}

pub(crate) fn nearest_piece(masks: impl Iterator<Item = u64>, xi: V3) -> usize {
    let k = K as i64;
    let q: [i64; 3] = std::array::from_fn(|a| (((xi[a] + 1.0) * 0.5 * K as f64).floor() as i64).clamp(0, k - 1));
    let mut best = (0, i64::MAX);
    for (pi, bits) in masks.enumerate() {
        for p in samples(bits) {
            let d: i64 = (0..3).map(|a| (p[a] - q[a]).pow(2)).sum();
            if d < best.1 {
                best = (pi, d);
            }
        }
    }
    best.0
}

pub(crate) fn masked(mut w: Vec<f64>, mask: u64) -> Vec<f64> {
    if mask != ALL {
        for (i, v) in w.iter_mut().enumerate() {
            if mask >> i & 1 == 0 {
                *v = 0.0;
            }
        }
    }
    w
}

#[derive(Clone, serde::Serialize, serde::Deserialize)]
pub(crate) struct SimCell {
    pub(crate) idx: [i64; 3],
    pub(crate) nodes: [u32; 8],
    pub(crate) frac: f64,
    pub(crate) coef: f64,
    /// Index into the cut-cell matrices, or u32::MAX for a full cell.
    pub(crate) cut: u32,
    #[serde(skip)]
    pub(crate) tape: Option<Arc<Tape>>,
    pub(crate) mult: f64,
    pub(crate) nu: f64,
    #[serde(skip)]
    pub(crate) mat: u32,
    pub(crate) material: Option<Box<[f64; 27]>>,
    #[serde(default = "all_samples")]
    pub(crate) mask: u64,
    #[serde(default)]
    pub(crate) level: u8,
    #[serde(default)]
    pub(crate) sub: [u16; 3],
    #[serde(default)]
    pub(crate) lam: Option<Box<Laminate>>,
}

fn all_samples() -> u64 {
    ALL
}

pub(crate) trait Placed {
    fn idx(&self) -> [i64; 3];
    fn level(&self) -> u8;
    fn sub(&self) -> [u16; 3];
    fn mask(&self) -> u64;
}

macro_rules! placed {
    ($($t:ty),*) => {$(
        impl Placed for $t {
            fn idx(&self) -> [i64; 3] { self.idx }
            fn level(&self) -> u8 { self.level }
            fn sub(&self) -> [u16; 3] { self.sub }
            fn mask(&self) -> u64 { self.mask }
        }
    )*};
}
placed!(SimCell, Classified);

pub(crate) fn place(grid: &Grid, c: &impl Placed) -> (V3, f64) {
    let size = grid.h / (1u64 << c.level()) as f64;
    let lo = grid.pos(c.idx());
    (std::array::from_fn(|a| lo[a] + size * (c.sub()[a] as f64 + 0.5)), size)
}

pub(crate) fn cell_box(ctr: V3, size: f64) -> [interval::I; 3] {
    std::array::from_fn(|a| interval::I::new(ctr[a] - 0.5 * size, ctr[a] + 0.5 * size))
}

pub(crate) fn rounded(p: V3) -> V3 {
    p.map(|v| (v * 1000.0).round() / 1000.0)
}

pub(crate) fn in_cell(cells: &[Classified], dims: [i64; 3], idx: [i64; 3]) -> std::ops::Range<usize> {
    if (0..3).any(|a| idx[a] < 0 || idx[a] >= dims[a]) {
        return 0..0;
    }
    let lin = |i: [i64; 3]| grid::index(i.map(|v| v as usize), dims.map(|v| v as usize));
    let l = lin(idx);
    let a = cells.partition_point(|c| lin(c.idx) < l);
    a..a + cells[a..].iter().take_while(|c| c.idx == idx).count()
}

pub(crate) fn lattice(c: &impl Placed, depth: u8) -> ([i64; 3], i64) {
    let side = 1i64 << (depth - c.level());
    (std::array::from_fn(|a| (c.idx()[a] << depth) + c.sub()[a] as i64 * side), side)
}

pub(crate) fn face_neighbours<'a>(cells: &'a [Classified], cell: &Classified, at: impl Fn([i64; 3]) -> std::ops::Range<usize> + 'a) -> impl Iterator<Item = usize> + 'a {
    let (lo, side) = lattice(cell, MAX_DEPTH);
    let hi = lo.map(|v| v + side);
    let parent_side = 1i64 << MAX_DEPTH;
    (0..6).flat_map(move |face| {
        let (axis, upper) = (face / 2, face % 2 == 1);
        let plane = if upper { hi[axis] } else { lo[axis] };
        let mut parent = lo.map(|v| v.div_euclid(parent_side));
        parent[axis] = (if upper { plane } else { plane - 1 }).div_euclid(parent_side);
        at(parent).filter(move |&i| {
            let (nb, size) = lattice(&cells[i], MAX_DEPTH);
            let on_plane = if upper { nb[axis] == plane } else { nb[axis] + size == plane };
            on_plane && (0..3).all(|a| a == axis || (nb[a] < hi[a] && lo[a] < nb[a] + size))
        })
    })
}

fn window(mask: u64, lo: [i64; 3], side: i64, at: [i64; 3], unit: i64) -> u64 {
    let k = K as i64;
    let mut out = 0u64;
    for i in 0..64i64 {
        let p = sample_at(i);
        let s: [i64; 3] = std::array::from_fn(|a| (at[a] + p[a] * unit - lo[a] * k).div_euclid(side));
        if s.iter().all(|&v| (0..k).contains(&v)) && mask >> (s[0] + k * s[1] + k * k * s[2]) & 1 == 1 {
            out |= 1 << i;
        }
    }
    out
}

pub(crate) fn locate<T: Placed>(cells: &[T], range: std::ops::Range<usize>, grid: &Grid, q: V3) -> Option<(usize, V3)> {
    let lo = grid.pos(cells.get(range.start)?.idx());
    let mut levels: Vec<u8> = range.clone().map(|i| cells[i].level()).collect();
    levels.sort_unstable();
    levels.dedup();
    levels.into_iter().find_map(|level| {
        let size = grid.h / (1u64 << level) as f64;
        let n = 1i64 << level;
        let s0: [i64; 3] = std::array::from_fn(|a| (((q[a] - lo[a]) / size).floor() as i64).clamp(0, n - 1));
        let below: [bool; 3] = std::array::from_fn(|a| s0[a] > 0 && q[a] - lo[a] == size * s0[a] as f64);
        (0..8).filter(|&m: &usize| (0..3).all(|a| m >> a & 1 == 0 || below[a])).find_map(|m| {
            let sub: [u16; 3] = std::array::from_fn(|a| (s0[a] - (m >> a & 1) as i64) as u16);
            let xi: V3 = std::array::from_fn(|a| (q[a] - lo[a] - size * (sub[a] as f64 + 0.5)) * 2.0 / size);
            let at: Vec<usize> = range.clone().filter(|&i| cells[i].level() == level && cells[i].sub() == sub).collect();
            let near = nearest_piece(at.iter().map(|&i| cells[i].mask()), xi.map(|v| v.clamp(-1.0, 1.0)));
            at.get(near).map(|&i| (i, xi))
        })
    })
}

#[cfg(test)]
pub(crate) fn xorshift(mut state: u64) -> impl FnMut() -> u64 {
    move || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        state
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn bits(at: &[[usize; 3]]) -> u64 {
        at.iter().fold(0, |m, p| m | 1 << (p[0] + K * p[1] + K * K * p[2]))
    }

    #[test]
    fn pieces_are_the_touching_samples() {
        let layer = |c: usize| bits(&(0..16).map(|i| [i % 4, i / 4, c]).collect::<Vec<_>>());
        assert_eq!(pieces(layer(0) | layer(2)), vec![layer(0), layer(2)]);
        assert_eq!(pieces(layer(1) | layer(2)).len(), 1);
        assert_eq!(pieces(bits(&[[0, 0, 0], [1, 1, 1], [2, 2, 2], [3, 3, 3]])).len(), 1);
        assert_eq!(pieces(bits(&[[3, 0, 0], [0, 1, 0]])).len(), 2);
        assert_eq!(pieces(bits(&[[0, 3, 0], [0, 0, 1]])).len(), 2);
        assert_eq!(grow(bits(&[[0, 0, 0]])), bits(&[[0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 1, 0], [0, 0, 1], [1, 0, 1], [0, 1, 1], [1, 1, 1]]));
    }

    #[test]
    fn neighbours_touch_where_their_samples_do() {
        let (a, b) = (bits(&[[3, 1, 1]]), bits(&[[0, 2, 2]]));
        assert!(touch(a, b, [1, 0, 0]) && touch(b, a, [-1, 0, 0]));
        assert!(!touch(a, bits(&[[0, 3, 1]]), [1, 0, 0]));
        assert!(!touch(a, bits(&[[1, 1, 1]]), [1, 0, 0]));
        assert!(touch(bits(&[[3, 3, 2]]), bits(&[[0, 0, 1]]), [1, 1, 0]));
        assert!(!touch(bits(&[[3, 2, 2]]), bits(&[[0, 0, 1]]), [1, 1, 0]));
        assert!(touch(bits(&[[3, 3, 3]]), bits(&[[0, 0, 0]]), [1, 1, 1]));
        assert!(touch(ALL, ALL, [-1, 1, 0]));
    }

    struct At([i64; 3], u8, [u16; 3], u64);

    impl Placed for At {
        fn idx(&self) -> [i64; 3] {
            self.0
        }
        fn level(&self) -> u8 {
            self.1
        }
        fn sub(&self) -> [u16; 3] {
            self.2
        }
        fn mask(&self) -> u64 {
            self.3
        }
    }

    fn masks() -> Vec<u64> {
        let mut next = xorshift(0x9E37_79B9_7F4A_7C15);
        let layer = |a: usize, c: usize| bits(&(0..64).map(|i| [i % 4, (i / 4) % 4, i / 16]).filter(|p| p[a] == c).collect::<Vec<_>>());
        let mut out = vec![ALL, 1, 1 << 63, layer(0, 0), layer(0, 3), layer(1, 1), layer(2, 2)];
        out.extend((0..12).map(|i| match i % 3 {
            0 => next() & next() & next(),
            1 => next(),
            _ => next() | next(),
        }));
        out
    }

    #[test]
    fn cells_of_one_size_touch_as_neighbours_do() {
        let masks = masks();
        for level in [0u8, 2, 3] {
            let n = 1i64 << level;
            let at = |g: [i64; 3], m: u64| At(g.map(|v| v.div_euclid(n)), level, g.map(|v| v.rem_euclid(n) as u16), m);
            for d in 0..125i64 {
                let off = [d % 5 - 2, (d / 5) % 5 - 2, d / 25 - 2];
                for (i, &a) in masks.iter().enumerate() {
                    for &b in &masks[i..] {
                        let (ca, cb) = (at([0; 3], a), at(off, b));
                        let want = match off {
                            [0, 0, 0] => pieces(a | b).len() < pieces(a).len() + pieces(b).len() || a & b != 0,
                            o if o.iter().all(|v| v.abs() <= 1) => touch(a, b, o),
                            _ => false,
                        };
                        assert_eq!(touching(&ca, &cb), want, "level {level}, offset {off:?}, {a:#x} against {b:#x}");
                        assert_eq!(touching(&cb, &ca), want, "level {level}, offset {off:?}, {b:#x} against {a:#x}");
                    }
                }
            }
        }
        let (low, high) = (bits(&[[0, 0, 0], [1, 0, 0]]), bits(&[[3, 0, 0]]));
        assert!(!touching(&At([4, 5, 6], 2, [1, 3, 0], low), &At([4, 5, 6], 2, [1, 3, 0], high)));
    }

    #[test]
    fn cells_of_two_sizes_touch_where_the_smaller_ones_samples_meet_the_larger_ones() {
        let masks = masks();
        let k = K as i64;
        for level in [1u8, 2, 3] {
            let (n, side) = (1i64 << level, 1i64 << (MAX_DEPTH - level));
            let whole = 1i64 << MAX_DEPTH;
            let mut seen = [0usize; 2];
            for d in 0..(n + 2).pow(3) {
                let g = [d % (n + 2) - 1, (d / (n + 2)) % (n + 2) - 1, d / (n + 2).pow(2) - 1];
                if g.iter().all(|&v| (0..n).contains(&v)) {
                    continue;
                }
                for (i, &a) in masks.iter().enumerate() {
                    let b = masks[(i * 7 + d as usize) % masks.len()];
                    let child = At(g.map(|v| v.div_euclid(n)), level, g.map(|v| v.rem_euclid(n) as u16), a);
                    let cell = At([0; 3], 0, [0; 3], b);
                    let want = (0..27i64).map(|o| [o % 3 - 1, (o / 3) % 3 - 1, o / 9 - 1]).filter(|o| *o != [0; 3]).any(|o| {
                        let place: [i64; 3] = std::array::from_fn(|x| (g[x] + o[x]) * side);
                        place.iter().all(|&v| (0..whole).contains(&v)) && touch(a, window(b, [0; 3], whole, place.map(|v| v * k), side), o)
                    });
                    assert_eq!(touching(&child, &cell), want, "level {level}, child {g:?}, {a:#x} against {b:#x}");
                    assert_eq!(touching(&cell, &child), want, "level {level}, child {g:?}, {b:#x} against {a:#x}");
                    seen[usize::from(want)] += 1;
                }
            }
            assert!(seen[0] > 100 && seen[1] > 100, "level {level}: {seen:?}");
        }
        let child = |y: u16, m: u64| At([1, 0, 0], 2, [0, y, 0], m);
        let layer = bits(&(0..16).map(|i| [3, i % 4, i / 4]).collect::<Vec<_>>());
        assert!(touching(&child(0, ALL), &At([0; 3], 0, [0; 3], layer)));
        assert!(!touching(&child(0, ALL), &At([0; 3], 0, [0; 3], bits(&[[2, 0, 0]]))));
        let far = bits(&[[3, 2, 0]]);
        assert!(touching(&child(1, ALL), &At([0; 3], 0, [0; 3], far)) && !touching(&child(0, ALL), &At([0; 3], 0, [0; 3], far)));
    }

    fn cell(g: [i64; 3], side: i64, mask: u64) -> Classified {
        let n = 1i64 << MAX_DEPTH;
        Classified {
            idx: g.map(|v| v.div_euclid(n)),
            frac: if mask == ALL { 1.0 } else { 0.5 },
            coef: 1.0,
            nu: 0.3,
            moments: (mask != ALL).then_some([0.0; 27]),
            tape: None,
            mask,
            thin: 0,
            resolved: 0,
            unconfirmed_material: false,
            level: MAX_DEPTH - side.trailing_zeros() as u8,
            sub: g.map(|v| (v.rem_euclid(n) / side) as u16),
            thinnest: None,
            lam: None,
        }
    }

    fn numbered(mut cells: Vec<Classified>, dims: [i64; 3]) -> Numbering {
        cells.sort_by_key(|c| {
            let at = |a: usize| u32::from(c.sub[a]) << (MAX_DEPTH - c.level);
            (grid::index(c.idx.map(|v| v as usize), dims.map(|v| v as usize)), at(2), at(1), at(0))
        });
        let n = number(&cells, dims, MAX_DEPTH);
        for (c, nodes) in cells.iter().zip(&n.cell_nodes) {
            let (lo, side) = lattice(c, MAX_DEPTH);
            for (j, &node) in nodes.iter().enumerate() {
                let at: [i64; 3] = std::array::from_fn(|a| lo[a] + (j >> a & 1) as i64 * side);
                assert_eq!(n.node_idx[node as usize], at, "a node of the cell at {lo:?}, {side} a side");
            }
        }
        let hangs: std::collections::HashSet<u32> = n.hang.iter().map(|h| h.0).collect();
        assert_eq!(hangs.len(), n.hang.len(), "a node hangs once");
        for (node, on) in &n.hang {
            let at = n.node_idx[*node as usize];
            assert!(on.iter().all(|m| m.1 > 0.0 && !hangs.contains(&m.0)), "the node at {at:?} hangs on {on:?}");
            assert!((on.iter().map(|m| m.1).sum::<f64>() - 1.0).abs() < 1e-12, "the node at {at:?} hangs on {on:?}");
            for a in 0..3 {
                let placed: f64 = on.iter().map(|m| m.1 * n.node_idx[m.0 as usize][a] as f64).sum();
                assert!((placed - at[a] as f64).abs() < 1e-9, "the node at {at:?} is placed at {placed} along {a} by {on:?}");
            }
        }
        n
    }

    #[test]
    fn two_pieces_joined_at_a_smaller_cells_corner_hang_on_the_larger_of_their_cells() {
        let cells = vec![
            cell([0, 0, 8], 8, ALL),
            cell([8, 4, 8], 4, ALL),
            cell([8, 5, 12], 1, ALL),
            cell([10, 6, 12], 2, ALL),
            cell([8, 6, 12], 2, 0x0000_0000_0000_cccc),
            cell([8, 6, 12], 2, 0xffff_ffff_0000_0000),
        ];
        let n = numbered(cells, [8, 4, 2]);
        let at = |p: [i64; 3]| n.node_idx.iter().position(|q| *q == p).expect("a node there") as u32;
        let corner: Vec<&(u32, Vec<(u32, f64)>)> = n.hang.iter().filter(|h| n.node_idx[h.0 as usize] == [8, 6, 12]).collect();
        let mut face = vec![(at([8, 0, 8]), 0.125), (at([8, 8, 8]), 0.375), (at([8, 0, 16]), 0.125), (at([8, 8, 16]), 0.375)];
        face.sort_unstable_by_key(|m| m.0);
        assert!(!corner.is_empty() && corner.iter().all(|h| h.1 == face), "{corner:?} for {face:?}");
    }

    #[test]
    fn cells_of_any_sizes_and_pieces_are_numbered() {
        let mut next = xorshift(0x2545_F491_4F6C_DD1D);
        fn fill(lo: [i64; 3], side: i64, next: &mut impl FnMut() -> u64, out: &mut Vec<Classified>) {
            match next() % 16 {
                0..6 if side > 1 => {
                    let half = side / 2;
                    (0..8).for_each(|j| fill(std::array::from_fn(|a| lo[a] + (j >> a & 1) * half), half, next, out));
                }
                0..3 => {}
                3..9 => out.push(cell(lo, side, ALL)),
                r => {
                    let mask = match r % 3 {
                        0 => next() & next() & next(),
                        1 => next(),
                        _ => next() | next(),
                    };
                    out.extend(pieces(mask).into_iter().map(|piece| cell(lo, side, piece)));
                }
            }
        }
        let (dims, whole) = ([3, 2, 2], 1i64 << MAX_DEPTH);
        let (mut hung, mut in_pieces) = (0, 0);
        for _ in 0..300 {
            let mut cells = Vec::new();
            for g in 0..dims[0] * dims[1] * dims[2] {
                fill([g % dims[0], (g / dims[0]) % dims[1], g / (dims[0] * dims[1])].map(|v| v * whole), whole, &mut next, &mut cells);
            }
            in_pieces += cells.windows(2).filter(|w| lattice(&w[0], MAX_DEPTH) == lattice(&w[1], MAX_DEPTH)).count();
            hung += numbered(cells, dims).hang.len();
        }
        assert!(hung > 10_000 && in_pieces > 1000, "{hung} hanging nodes, {in_pieces} cells in pieces");
    }

    #[test]
    fn a_window_sees_a_cell_on_finer_samples() {
        let half = bits(&(0..64).map(|i| [i % 4, (i / 4) % 4, i / 16]).filter(|p| p[0] < 2).collect::<Vec<_>>());
        assert_eq!(window(half, [0; 3], 2, [0; 3], 1), ALL);
        assert_eq!(window(half, [0; 3], 2, [4, 0, 0], 1), 0);
        assert_eq!(window(ALL, [0; 3], 2, [-2, 0, 0], 1), bits(&(0..64).map(|i| [i % 4, (i / 4) % 4, i / 16]).filter(|p| p[0] >= 2).collect::<Vec<_>>()));
    }
}
