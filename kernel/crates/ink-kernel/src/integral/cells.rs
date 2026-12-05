use super::{MOMENTS, Measured, about, box_volume, centred, eval_integrand, gauss_points, intersect};
use crate::octree::{Cell, Grid, descend, root_for};
use crate::query::{box_samples, max_extent, occupancy};
use ink_core::V3;
use ink_core::eval::{Ctx, eval_grads, eval_interval};
use ink_core::interval::{I, mag, mul_o};
use ink_core::tape::Tape;
use rayon::prelude::*;
use std::sync::Arc;

pub const PASS_CELLS: usize = 1 << 21;

struct Sums {
    sums: Vec<f64>,
    cells: [usize; 2],
}

#[allow(clippy::too_many_arguments)]
pub(super) fn estimate(shape: &Arc<Tape>, gs: &[Option<&Tape>], moments: bool, ctx: &Ctx, lo: V3, hi: V3, a: f64, known: (Vec<f64>, Vec<f64>)) -> Measured {
    let mut h = max_extent(lo, hi) / 100.0;
    let mut last = sums(shape, gs, moments, ctx, lo, hi, h);
    let (mut spread, mut settled) = (None, last.sums.is_empty());
    let mut moved = vec![0.0; last.sums.len()];
    while !settled && last.sums[0].is_finite() && !(spread.is_some() && (last.cells[0] + last.cells[1]).saturating_mul(4) > PASS_CELLS) {
        let next = sums(shape, gs, moments, ctx, lo, hi, h / 2.0);
        h /= 2.0;
        let s = 2.0 * (next.sums[0] - last.sums[0]).abs() / next.sums[0].abs();
        settled = next.cells == [0; 2] || (next.cells[0] > 0 && s <= a);
        moved = next.sums.iter().zip(&last.sums).map(|(a, b)| 2.0 * (a - b).abs()).collect();
        (last, spread) = (next, Some(if s.is_finite() { s } else { 0.0 }));
    }
    let region = (lo, hi);
    let (lo, hi) = known;
    for (k, x) in last.sums.iter_mut().enumerate() {
        *x = x.clamp(lo[k], hi[k]);
    }
    let why = (!settled).then(|| match last.cells[0] {
        0 => "no cell is proven full of material (a wall thinner than every cell), and the next halving would take over 2097152 cells".to_string(),
        _ => format!("a halving moved it over {}% of it, and the next would take over 2097152 cells", a * 50.0),
    });
    Measured { sums: last.sums, about: about(region.0, region.1), lo, hi, res: h, boxes: last.cells[0] + last.cells[1], settled, why, sampled: spread, moved }
}

fn full_integral(g: &Tape, ctx: &Ctx, grid: &Grid, c: Cell) -> (I, bool) {
    let b = grid.cell_box(c);
    let vol = box_volume(b);
    let plain = mul_o(vol, eval_interval(g, ctx, b, None));
    let (cent, d) = centred(g, ctx, b, vol);
    let linear = d.iter().all(|x| x.is_finite() && x.hi - x.lo <= 1e-9 * mag(*x));
    (intersect(plain, cent), linear)
}

fn sums(shape: &Arc<Tape>, gs: &[Option<&Tape>], moments: bool, ctx: &Ctx, lo: V3, hi: V3, h: f64) -> Sums {
    let (grid, root) = root_for(lo, hi, h, 1);
    let o = about(lo, hi);
    let n = gs.len() + if moments && !gs.is_empty() { 9 } else { 0 };
    let at = |pts: &[V3], w: &[f64]| -> Vec<f64> {
        let mut out = vec![0.0; n];
        let mut k = 0;
        let mut v = Vec::new();
        for (i, g) in gs.iter().enumerate() {
            eval_integrand(*g, ctx, pts, &mut v);
            let terms: &[fn(V3) -> f64] = if i == 0 && moments { &MOMENTS } else { &MOMENTS[..1] };
            for term in terms {
                out[k] = v.iter().zip(pts).zip(w).map(|((a, p), b)| a * term(std::array::from_fn(|i| p[i] - o[i])) * b).sum();
                k += 1;
            }
        }
        out
    };
    let gauss = |c: Cell| -> Vec<f64> {
        let pts = gauss_points(grid.cell_box(c));
        at(&pts, &[(grid.h * c.size as f64).powi(3) / 8.0; 8])
    };
    fn full(first: Option<&Tape>, ctx: &Ctx, grid: &Grid, c: Cell, gauss: &(dyn Fn(Cell) -> Vec<f64> + Sync)) -> ([usize; 2], Vec<f64>) {
        if let Some(r) = first
            && c.size > 1
        {
            let (b, linear) = full_integral(r, ctx, grid, c);
            if !linear && !(b.hi - b.lo <= super::ACCURACY * mag(b)) {
                let halves: Vec<([usize; 2], Vec<f64>)> = c.children().par_iter().map(|&k| full(first, ctx, grid, k, gauss)).collect();
                return add_sums(halves);
            }
        }
        ([1, 0], gauss(c))
    }
    let first = gs.first().copied().flatten();
    let parts: Vec<([usize; 2], Vec<f64>)> = descend(
        shape,
        ctx,
        &grid,
        root,
        1,
        &|t: &Arc<Tape>, c| {
            let pts = box_samples(grid.cell_box(c), 2);
            let fg = eval_grads(t, ctx, &pts);
            let vol = grid.cell_sides(c).iter().product::<f64>() / pts.len() as f64;
            let s = grid.cell_sides(c).map(|x| x / 2.0);
            let w: Vec<f64> = fg.iter().map(|f| occupancy(f, s) * vol).collect();
            Some(([0, 1], at(&pts, &w)))
        },
        &|_: &Arc<Tape>, c| Some(full(first, ctx, &grid, c, &gauss)),
    );
    let (cells, mut sums) = add_sums(parts);
    sums.resize(n, 0.0);
    Sums { sums, cells }
}

fn add_sums(parts: Vec<([usize; 2], Vec<f64>)>) -> ([usize; 2], Vec<f64>) {
    parts.into_iter().fold(([0; 2], Vec::new()), |(n, s), (m, x)| {
        let s = if s.is_empty() { x } else { s.iter().zip(&x).map(|(a, b)| a + b).collect() };
        ([n[0] + m[0], n[1] + m[1]], s)
    })
}
