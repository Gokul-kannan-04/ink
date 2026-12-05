//! What a cut cell's samples hold: material share, centroid and spread, and the faces crossing them.

use crate::cells::{K, Placed, locate, place};
use crate::eval::{Ctx, eval_interval, eval_points};
use crate::hold::{self, PAIRS};
use crate::laminate::Laminate;
use crate::octree::{Cell, Grid};
use crate::tape::Tape;
use ink_core::{V3, interval, v3};
use std::sync::Arc;

#[derive(Clone)]
pub(crate) struct Classified {
    pub(crate) idx: [i64; 3],
    pub(crate) frac: f64,
    pub(crate) coef: f64,
    pub(crate) nu: f64,
    pub(crate) moments: Option<[f64; 27]>,
    pub(crate) tape: Option<Arc<Tape>>,
    pub(crate) mask: u64,
    pub(crate) thin: u8,
    pub(crate) resolved: u8,
    /// No sample of a varying-property piece confirmed solid; stays unresolved, `material_held` must not clear it.
    pub(crate) unconfirmed_material: bool,
    pub(crate) level: u8,
    pub(crate) sub: [u16; 3],
    pub(crate) thinnest: Option<f64>,
    pub(crate) lam: Option<Box<Laminate>>,
}

pub(crate) fn occupied(tape: &Tape, ctx: &Ctx, pts: &[V3], xis: &[V3], h: f64) -> Vec<(f64, V3)> {
    occupied_spread(tape, ctx, pts, xis, h).into_iter().map(|(o, at, _)| (o, at)).collect()
}

pub(crate) type Cov = [f64; 6];

pub(crate) fn occupied_spread(tape: &Tape, ctx: &Ctx, pts: &[V3], xis: &[V3], h: f64) -> Vec<(f64, V3, Cov)> {
    let to_xi = 2.0 / h;
    occupied_parts(tape, ctx, pts, h).into_iter().zip(xis).map(|((o, off, cov), xi)| (o, std::array::from_fn(|k| xi[k] + off[k] * to_xi), cov.map(|v| v * to_xi * to_xi))).collect()
}

/// Moments `m[a + 3b + 9c]` of x^a y^b z^c (a, b, c <= 2) from centroid and covariance; higher central moments by Isserlis.
pub(crate) fn spread_moments(c: V3, cov: &Cov) -> [f64; 27] {
    let s = |i: usize, j: usize| -> f64 {
        match (i.min(j), i.max(j)) {
            (0, 0) => cov[0],
            (1, 1) => cov[1],
            (2, 2) => cov[2],
            (0, 1) => cov[3],
            (1, 2) => cov[4],
            _ => cov[5],
        }
    };
    if cov[3] == 0.0 && cov[4] == 0.0 && cov[5] == 0.0 {
        let p: [[f64; 3]; 3] = std::array::from_fn(|a| [1.0, c[a], c[a] * c[a] + cov[a]]);
        return std::array::from_fn(|k| p[0][k % 3] * p[1][(k / 3) % 3] * p[2][k / 9]);
    }
    fn central(ax: &mut Vec<usize>, s: &dyn Fn(usize, usize) -> f64) -> f64 {
        if ax.is_empty() {
            return 1.0;
        }
        if ax.len() % 2 == 1 {
            return 0.0;
        }
        let first = ax.remove(0);
        let mut sum = 0.0;
        for j in 0..ax.len() {
            let other = ax.remove(j);
            sum += s(first, other) * central(ax, s);
            ax.insert(j, other);
        }
        ax.insert(0, first);
        sum
    }
    let mut cm = [0.0; 27];
    for (k, v) in cm.iter_mut().enumerate() {
        let mut ax: Vec<usize> = (0..3).flat_map(|a| std::iter::repeat_n(a, [k % 3, (k / 3) % 3, k / 9][a])).collect();
        *v = central(&mut ax, &s);
    }
    let binom = |n: usize, j: usize| if n == 2 && j == 1 { 2.0 } else { 1.0 };
    std::array::from_fn(|k| {
        let e = [k % 3, (k / 3) % 3, k / 9];
        let mut sum = 0.0;
        for j in 0..=e[2] {
            for i in 0..=e[1] {
                for h in 0..=e[0] {
                    let w = binom(e[0], h) * binom(e[1], i) * binom(e[2], j) * c[0].powi((e[0] - h) as i32) * c[1].powi((e[1] - i) as i32) * c[2].powi((e[2] - j) as i32);
                    sum += w * cm[h + 3 * i + 9 * j];
                }
            }
        }
        sum
    })
}

pub(crate) fn occupied_parts(tape: &Tape, ctx: &Ctx, pts: &[V3], h: f64) -> Vec<(f64, V3, Cov)> {
    occupied_parts_with_tangents(tape, ctx, pts, h).0
}

pub(crate) fn occupied_parts_with_tangents(tape: &Tape, ctx: &Ctx, pts: &[V3], h: f64) -> (Vec<(f64, V3, Cov)>, Vec<[f64; 4]>) {
    let s = h / K as f64;
    let (none, all) = (NONE, all(s));
    let (tangent, g, near) = tangent_near(tape, ctx, pts, h);
    let mut out: Vec<(f64, V3, Cov)> = tangent.iter().map(|t| if t.0 >= 1.0 { all } else { none }).collect();
    let mut ask: Vec<usize> = Vec::new();
    for &i in &near {
        let bounds = |shrunk: f64| {
            let half = 0.5 * s * (1.0 - shrunk);
            eval_interval(tape, ctx, std::array::from_fn(|a| interval::I::new(pts[i][a] - half, pts[i][a] + half)), None)
        };
        let r = bounds(0.0);
        if r.lo > 0.0 {
            out[i] = none;
        } else if r.hi <= 0.0 {
            out[i] = all;
        } else if r.lo == 0.0 && bounds(1e-9).lo > 0.0 {
            out[i] = none;
        } else if let Some(skin) = thin_axis_skin(tape, ctx, pts[i], s, &g[i]) {
            out[i] = skin;
        } else {
            ask.push(i);
        }
    }
    let read = read_points(tape, ctx, pts, &ask, s);
    let mut keep_ask = Vec::with_capacity(ask.len());
    let mut keep_read = Vec::with_capacity(read.len());
    for (n, &i) in ask.iter().enumerate() {
        let slice = &read[16 * n..16 * n + 16];
        let bx = || std::array::from_fn(|a| interval::I::new(pts[i][a] - 0.5 * s, pts[i][a] + 0.5 * s));
        if slice.iter().all(|r| r[0] <= 0.0) && ink_core::sign::solid(tape, ctx, bx()) {
            out[i] = all;
        } else if slice.iter().all(|r| r[0] >= 0.0) && ink_core::sign::air(tape, ctx, bx()) {
            out[i] = none;
        } else {
            keep_ask.push(i);
            keep_read.extend_from_slice(slice);
        }
    }
    let (ask, read) = (keep_ask, keep_read);
    let mut share = tangent;
    let faces = sample_faces(tape, ctx, pts, s, true, true, &mut share, &g, &ask, &read);
    let own_bend = |i: usize, read: &[[f64; 4]]| unit_plane(&g[i]).and_then(|(_, d)| bend(&g[i], [0.0; 3], -d, read, u16::MAX, s));
    let (mut rest, mut one_face): (Vec<(usize, usize)>, Vec<usize>) = (Vec::new(), Vec::new());
    for (n, &i) in ask.iter().enumerate() {
        let r = &read[16 * n..16 * n + 16];
        if faces[i].planes.len() > 1 {
            out[i] = sets_part(None, &[faces[i].set(true)], s);
            continue;
        }
        if let Some(f) = rim_faces(&g[i], &faces[i].read, r, s) {
            out[i] = faces_part(&f, r, s);
            continue;
        }
        match own_bend(i, r) {
            Some(b) if b.even() => {
                out[i] = plane_part(&g[i], Some(&b), s);
                one_face.push(i);
            }
            _ => rest.push((n, i)),
        }
    }
    if !rest.is_empty() {
        let at: Vec<usize> = rest.iter().map(|r| r.1).collect();
        let read: Vec<[f64; 4]> = rest.iter().flat_map(|r| read[16 * r.0..16 * r.0 + 16].iter().copied()).collect();
        let faces = sample_faces(tape, ctx, pts, s, true, false, &mut share, &g, &at, &read);
        for (k, &i) in at.iter().enumerate() {
            let (f, read) = (&faces[i], &read[16 * k..16 * k + 16]);
            if f.planes.len() > 1 && !back_to_back(&f.planes) && a_distance(&f.read, read) && faces_fit(f, read, s) {
                out[i] = faces_part(f, read, s);
                continue;
            }
            let b = own_bend(i, read).filter(|b| f.planes.len() == 1 && f.read.len() == 1 && b.fits());
            out[i] = plane_part(&g[i], b.as_ref(), s);
            one_face.push(i);
        }
    }
    one_face.retain(|&i| out[i].0 > 0.0 && out[i].0 < 1.0);
    if !one_face.is_empty() {
        let at: Vec<V3> = one_face.iter().map(|&i| v3::add(pts[i], out[i].1)).collect();
        let g2 = crate::eval::eval_grads(tape, ctx, &at);
        for ((&i, q), g2) in one_face.iter().zip(&at).zip(&g2) {
            if g2[0] > 0.0 {
                out[i] = two_plane_occupancy(&g[i], pts[i], g2, *q, s);
            }
        }
    }
    for &i in &ask {
        if out[i].0 >= 1.0 - WHOLE {
            out[i] = all;
        } else if out[i].0 <= WHOLE {
            out[i] = none;
        }
    }
    (out, g)
}

const NONE: (f64, V3, Cov) = (0.0, [0.0; 3], [0.0; 6]);

fn all(s: f64) -> (f64, V3, Cov) {
    let whole = s * s / 12.0;
    (1.0, [0.0; 3], [whole, whole, whole, 0.0, 0.0, 0.0])
}

pub(crate) fn unit_normal(g: &[f64; 4]) -> Option<V3> {
    let n = unit(g);
    (n != [0.0; 3]).then_some(n)
}

/// Largest gradient component and the unit normal's: their ratio is |grad| without squaring extremes.
fn max_parts(g: &[f64; 4], n: V3) -> (f64, f64) {
    (g[1].abs().max(g[2].abs()).max(g[3].abs()), n[0].abs().max(n[1].abs()).max(n[2].abs()))
}

/// `(n, d)` with material where `n . x <= d`, finite across the whole f64 range of `g`.
pub(crate) fn unit_plane(g: &[f64; 4]) -> Option<(V3, f64)> {
    let n = unit_normal(g)?;
    let (m, n_max) = max_parts(g, n);
    let q = g[0] / m;
    let d = if q.is_finite() { -q * n_max } else { -(g[0] * n_max) / m };
    d.is_finite().then_some((n, d))
}

pub(crate) fn slope(g: &[f64; 4]) -> f64 {
    match unit_normal(g) {
        Some(n) => {
            let (m, n_max) = max_parts(g, n);
            m / n_max
        }
        None => v3::norm([g[1], g[2], g[3]]),
    }
}

fn plane_occupancy(g: &[f64; 4], s: f64) -> f64 {
    crate::query::occupancy(unit_plane(g).map(plane_of).as_ref().unwrap_or(g), [s; 3])
}

fn plane_of((n, d): (V3, f64)) -> [f64; 4] {
    [-d, n[0], n[1], n[2]]
}

fn unit(g: &[f64; 4]) -> V3 {
    v3::unit([g[1], g[2], g[3]])
}

fn back_to_back(planes: &[[f64; 4]]) -> bool {
    planes.iter().enumerate().any(|(j, a)| planes[..j].iter().any(|b| v3::dot(unit(a), unit(b)) < -0.995))
}

fn nearest_zero(read: &[[f64; 4]], qs: impl Iterator<Item = usize>) -> Option<usize> {
    let depth = |q: usize| unit_plane(&read[q]).map_or(f64::INFINITY, |(_, d)| d.abs());
    qs.min_by(|&a, &b| depth(a).total_cmp(&depth(b)))
}

fn centred(c: V3) -> [f64; 6] {
    [c[0] * c[0], c[1] * c[1], c[2] * c[2], c[0] * c[1], c[1] * c[2], c[0] * c[2]]
}

fn share_at(v: f64, c: V3) -> (f64, V3) {
    (v, if v > 0.0 && v < 1.0 { c } else { [0.0; 3] })
}

fn ln_slope(g: &[f64; 4]) -> Option<f64> {
    let (m, n_max) = max_parts(g, unit_normal(g)?);
    let ls = m.ln() - n_max.ln();
    ls.is_finite().then_some(ls)
}

fn matching_ln_slope(g: &[f64; 4], read: &[[f64; 4]]) -> Option<f64> {
    let gn = unit_normal(g)?;
    read.iter().filter_map(|r| unit_normal(r).zip(ln_slope(r)).map(|(rn, ls)| (v3::dot(rn, gn), ls))).max_by(|a, b| a.0.total_cmp(&b.0)).map(|(_, ls)| ls)
}

/// Plane `p` at `d`, rescaled from slope e^ln_scale to e^ln_ref without overflow; rounding residue reads 0.
fn scaled_plane_at(p: &[f64; 4], d: V3, ln_scale: f64, ln_ref: f64) -> f64 {
    let v = plane_at(p, d);
    let mag = p[0].abs() + d[0].abs() + d[1].abs() + d[2].abs();
    if v.abs() <= 64.0 * f64::EPSILON * mag {
        return 0.0;
    }
    let ratio = (ln_scale - ln_ref).exp();
    if ratio.is_infinite() { v.signum() * f64::INFINITY } else { v * ratio }
}

/// Worst mismatch (mm) of `model` against `read`, each point normalized by its own slope so mixed scales never underflow.
fn model_error(read: &[[f64; 4]], s: f64, ln_scales: &[f64], inside_only: bool, model: impl Fn(V3, f64) -> f64) -> f64 {
    let fallback_ln = ln_scales.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    (0..16)
        .filter(|&q| !inside_only || read[q][0] <= 0.0)
        .map(|q| {
            let d = read_offset(q, s);
            match unit_plane(&read[q]).zip(ln_slope(&read[q])) {
                Some(((_, dq), ln_q)) => (model(d, ln_q) - (-dq)).abs(),
                None if read[q][0] == 0.0 => model(d, fallback_ln).abs(),
                None => f64::INFINITY,
            }
        })
        .fold(0.0, f64::max)
}

fn shifted_unit_plane(r: &[f64; 4], d: V3) -> Option<(V3, f64)> {
    let (n, off) = unit_plane(r)?;
    Some((n, off + v3::dot(n, d)))
}

fn plane_at(g: &[f64; 4], d: V3) -> f64 {
    g[0] + g[1] * d[0] + g[2] * d[1] + g[3] * d[2]
}

fn faces_model<'a>(planes: &'a [[f64; 4]], ln_scales: &'a [f64], any: bool) -> impl Fn(V3, f64) -> f64 + 'a {
    move |d, ln_q| {
        let vals = planes.iter().zip(ln_scales).map(|(l, &ls)| scaled_plane_at(l, d, ls, ln_q));
        if any { vals.fold(f64::INFINITY, f64::min) } else { vals.fold(f64::NEG_INFINITY, f64::max) }
    }
}

pub(crate) const WHOLE: f64 = 1e-9;

fn thin_axis_skin(tape: &Tape, ctx: &Ctx, at: V3, s: f64, g: &[f64; 4]) -> Option<(f64, V3, Cov)> {
    let axis = (0..3).find(|&a| g[a + 1] != 0.0)?;
    if (0..3).any(|a| a != axis && g[a + 1] != 0.0) {
        return None;
    }
    let slope = g[axis + 1];
    let half = 0.5 * s;
    let width = half - g[0] / slope.abs();
    let rounding = 16.0 * f64::EPSILON * (at[axis].abs() + s);
    if !(width > rounding && width <= K as f64 * WHOLE * s) {
        return None;
    }
    let inner = -slope.signum();
    let bound = |a: f64, b: f64| {
        let mut region = at.map(|v| interval::I::new(v - half, v + half));
        let point = |d| at[axis] + inner * (half - d);
        let (a, b) = (point(a), point(b));
        region[axis] = interval::I::new(a.min(b), a.max(b));
        eval_interval(tape, ctx, region, None)
    };
    if !(bound(0.0, width - rounding).hi <= 0.0 && bound(width + rounding, s).lo >= 0.0) {
        return None;
    }
    let mut centroid = [0.0; 3];
    centroid[axis] = inner * (half - 0.5 * width);
    let mut cov = all(s).2;
    cov[axis] = width * width / 12.0;
    Some((width / s, centroid, cov))
}

pub(crate) const BEND_SURE: f64 = 0.125;

pub(crate) const BEND_EVEN: f64 = 0.07;

pub(crate) const BEND_UNASKED: f64 = 0.5;

pub(crate) const BEND_MOST: f64 = 1.0;

pub(crate) const BEND_ROUGH: f64 = 0.25;

#[derive(Clone, Copy, Debug)]
pub(crate) struct Bend {
    touch: V3,
    e: [V3; 2],
    k: [f64; 3],
    ks: f64,
    rough: f64,
}

impl Bend {
    fn even(&self) -> bool {
        self.ks <= BEND_SURE && self.rough <= self.ks * self.ks + 1e-9 || self.ks <= BEND_UNASKED && self.rough <= BEND_EVEN * self.ks
    }

    fn fits(&self) -> bool {
        self.ks <= BEND_MOST && self.rough <= self.ks * self.ks.max(BEND_ROUGH)
    }

    fn add(&self, x: V3, w: f64, sums: &mut (f64, V3, [f64; 6])) {
        let u = v3::sub(x, self.touch);
        let (a, b) = (v3::dot(u, self.e[0]), v3::dot(u, self.e[1]));
        let w = -0.5 * w * (self.k[0] * a * a + 2.0 * self.k[2] * a * b + self.k[1] * b * b);
        sums.0 += w;
        (0..3).for_each(|i| sums.1[i] += w * x[i]);
        for (q, (i, j)) in PAIRS.into_iter().enumerate() {
            sums.2[q] += w * x[i] * x[j];
        }
    }
}

/// A face's bend from the normals' least-squares turn over the `members` points; the face's own curvature,
/// a distance t nearer, is k / (1 - t k) (parallel level sets share centres of curvature).
fn bend(plane: &[f64; 4], from: V3, t: f64, read: &[[f64; 4]], members: u16, s: f64) -> Option<Bend> {
    let (n0, d0) = unit_plane(plane)?;
    if !t.is_finite() {
        return None;
    }
    let mut at = [([0.0; 3], [0.0; 3]); 16];
    let mut m = 0;
    let (mut dm, mut nm) = ([0.0; 3], [0.0; 3]);
    for (q, r) in read.iter().enumerate().filter(|(q, _)| members >> q & 1 == 1) {
        at[m] = (read_offset(q, s), unit_normal(r)?);
        dm = v3::add(dm, at[m].0);
        nm = v3::add(nm, at[m].1);
        m += 1;
    }
    let at = &mut at[..m];
    let (dm, nm) = (dm.map(|v| v / m as f64), nm.map(|v| v / m as f64));
    let (mut a, mut b) = ([[0.0; 3]; 3], [[0.0; 3]; 3]);
    for (d, n) in at.iter_mut() {
        (*d, *n) = (v3::sub(*d, dm), v3::sub(*n, nm));
        for i in 0..3 {
            for j in 0..3 {
                a[i][j] += d[i] * d[j];
                b[i][j] += n[i] * d[j];
            }
        }
    }
    let co = |i: usize, j: usize| a[(i + 1) % 3][(j + 1) % 3] * a[(i + 2) % 3][(j + 2) % 3] - a[(i + 1) % 3][(j + 2) % 3] * a[(i + 2) % 3][(j + 1) % 3];
    let det = a[0][0] * co(0, 0) + a[0][1] * co(0, 1) + a[0][2] * co(0, 2);
    let mean = (a[0][0] + a[1][1] + a[2][2]) / 3.0;
    if !(det > 1e-3 * mean * mean * mean) {
        return None;
    }
    let turn: [[f64; 3]; 3] = std::array::from_fn(|i| std::array::from_fn(|j| (0..3).map(|k| b[i][k] * co(j, k)).sum::<f64>() / det));
    let turned = |d: V3| -> V3 { std::array::from_fn(|i| turn[i][0] * d[0] + turn[i][1] * d[1] + turn[i][2] * d[2]) };
    let rough = at.iter().map(|(d, n)| v3::norm(v3::sub(*n, turned(*d)))).fold(0.0, f64::max);
    let least = (0..3).min_by(|&i, &j| n0[i].abs().total_cmp(&n0[j].abs())).unwrap_or(0);
    let mut other = [0.0; 3];
    other[least] = 1.0;
    let e1 = v3::direction(v3::cross(n0, other))?;
    let e2 = v3::cross(n0, e1);
    let (p, r, q) = (v3::dot(e1, turned(e1)), v3::dot(e2, turned(e2)), 0.5 * (v3::dot(e1, turned(e2)) + v3::dot(e2, turned(e1))));
    let at_face = (1.0 - t * p) * (1.0 - t * r) - t * t * q * q;
    if !(at_face > 0.25) {
        return None;
    }
    let k = [(p * (1.0 - t * r) + t * q * q) / at_face, (r * (1.0 - t * p) + t * q * q) / at_face, q / at_face];
    let (mid, half) = (0.5 * (k[0] + k[1]), (0.25 * (k[0] - k[1]).powi(2) + k[2] * k[2]).sqrt());
    let value = v3::dot(n0, from) - d0;
    let touch = v3::sub(from, v3::scale(n0, value));
    Some(Bend { touch, e: [e1, e2], k, ks: s * (mid + half).abs().max((mid - half).abs()), rough })
}

fn part_from(v: f64, m1: V3, m2: [f64; 6], s: f64) -> (f64, V3, Cov) {
    let cube = s * s * s;
    if !(v > 1e-12 * cube) {
        return NONE;
    }
    let c = m1.map(|x| x / v);
    let cc = centred(c);
    (v / cube, c, std::array::from_fn(|k| m2[k] / v - cc[k]))
}

fn bent_from(flat: (f64, V3, [f64; 6]), bent: (f64, V3, [f64; 6]), s: f64) -> (f64, V3, Cov) {
    let (cube, whole) = (s * s * s, s * s / 12.0);
    let v = flat.0 + bent.0;
    if !(v > 1e-12 * cube) {
        return NONE;
    }
    if v >= cube {
        return all(s);
    }
    let part = part_from(v, v3::add(flat.1, bent.1), std::array::from_fn(|k| flat.2[k] + bent.2[k]), s);
    let [xx, yy, zz, xy, yz, xz] = part.2;
    let psd = xx >= 0.0
        && yy >= 0.0
        && zz >= 0.0
        && xx <= 3.0 * whole
        && yy <= 3.0 * whole
        && zz <= 3.0 * whole
        && xy * xy <= xx * yy
        && yz * yz <= yy * zz
        && xz * xz <= xx * zz
        && xx * (yy * zz - yz * yz) - xy * (xy * zz - yz * xz) + xz * (xy * yz - yy * xz) >= -1e-12 * whole * whole * whole;
    if part.1.iter().all(|c| c.abs() <= 0.5 * s) && psd {
        return part;
    }
    let plain = part_from(flat.0, flat.1, flat.2, s);
    (v / cube, plain.1, plain.2)
}

fn plane_part(g: &[f64; 4], bend: Option<&Bend>, s: f64) -> (f64, V3, Cov) {
    let half = 0.5 * s;
    let Some((n, d)) = unit_plane(g) else {
        return if ink_core::sign::inside(g[0]) { all(s) } else { NONE };
    };
    let u = plane_of((n, d));
    let corner = |i: usize| -> V3 { std::array::from_fn(|a| if i >> a & 1 == 1 { half } else { -half }) };
    let f: [f64; 8] = std::array::from_fn(|i| plane_at(&u, corner(i)));
    let tie = 1e-9 * s;
    if f.iter().all(|v| *v >= -tie) {
        return NONE;
    }
    if f.iter().all(|v| *v <= tie) {
        return all(s);
    }
    let mut flat = NONE;
    let mut tetra = |a: V3, b: V3, c: V3, way: f64| hold::add_tetra(&mut flat, a, b, c, way * v3::dot(a, v3::cross(b, c)).abs() / 6.0);
    let (mut sides, mut n_sides) = ([[0.0; 3]; 12], 0);
    for a in 0..3 {
        for high in [0usize, 1] {
            let (u, w) = ((a + 1) % 3, (a + 2) % 3);
            let ring = [(0, 0), (1, 0), (1, 1), (0, 1)].map(|(x, y)| high << a | x << u | y << w);
            let (mut poly, mut n) = ([[0.0; 3]; 6], 0);
            for k in 0..4 {
                let (p, q) = (ring[k], ring[(k + 1) % 4]);
                if f[p] <= 0.0 {
                    poly[n] = corner(p);
                    n += 1;
                }
                if (f[p] <= 0.0) != (f[q] <= 0.0) {
                    let (t, cp, cq) = ((f[p] / (f[p] - f[q])).clamp(0.0, 1.0), corner(p), corner(q));
                    poly[n] = std::array::from_fn(|i| cp[i] + t * (cq[i] - cp[i]));
                    sides[n_sides] = poly[n];
                    n += 1;
                    n_sides += 1;
                }
            }
            for k in 1..n.saturating_sub(1) {
                tetra(poly[0], poly[k], poly[k + 1], 1.0);
            }
        }
    }
    let sides = &sides[..n_sides];
    let mid: V3 = std::array::from_fn(|i| sides.iter().map(|p| p[i]).sum::<f64>() / n_sides.max(1) as f64);
    let way = if d > 0.0 { 1.0 } else { -1.0 };
    let mut bent = NONE;
    for side in sides.as_chunks::<2>().0 {
        tetra(mid, side[0], side[1], way);
        if let Some(bend) = bend {
            // Edge midpoints: exact for the quadratic bend over each triangle.
            let area = 0.5 * v3::norm(v3::cross(v3::sub(side[0], mid), v3::sub(side[1], mid)));
            for (p, q) in [(mid, side[0]), (side[0], side[1]), (side[1], mid)] {
                bend.add(v3::scale(v3::add(p, q), 0.5), area / 3.0, &mut bent);
            }
        }
    }
    if bend.is_none() {
        return part_from(flat.0, flat.1, flat.2, s);
    }
    bent_from(flat, bent, s)
}

fn rim_faces(g: &[f64; 4], flats: &[(usize, u16)], read: &[[f64; 4]], s: f64) -> Option<Faces> {
    if flats.is_empty() {
        return None;
    }
    let plane_and_scale = |q: usize| Some((plane_of(shifted_unit_plane(&read[q], read_offset(q, s))?), ln_slope(&read[q])?));
    let (mut planes, mut ln_scales): (Vec<[f64; 4]>, Vec<f64>) = flats.iter().map(|f| plane_and_scale(f.0)).collect::<Option<Vec<_>>>()?.into_iter().unzip();
    let on_flat = flats.iter().fold(0u16, |m, f| m | f.1);
    let other = (0..16).filter(|&q| on_flat >> q & 1 == 0 && (read[q][0] <= 0.0 || planes.iter().all(|l| plane_at(l, read_offset(q, s)) < 0.0))).fold(0u16, |m, q| m | 1 << q);
    if other.count_ones() < 2 || !a_distance(&[(0, other)], read) {
        return None;
    }
    let at = nearest_zero(read, (0..16).filter(|q| other >> q & 1 == 1))?;
    let (p_at, ls_at) = plane_and_scale(at)?;
    planes.push(p_at);
    ln_scales.push(ls_at);
    let g_unit = plane_of(unit_plane(g)?);
    let g_ln = matching_ln_slope(g, read)?;
    let all = model_error(read, s, &ln_scales, true, faces_model(&planes, &ln_scales, false));
    let one = model_error(read, s, &ln_scales, true, |d, ln_q| scaled_plane_at(&g_unit, d, g_ln, ln_q));
    (all < one).then(|| Faces { planes, any: false, read: flats.iter().copied().chain([(at, other)]).collect() })
}

fn a_distance(faces: &[(usize, u16)], read: &[[f64; 4]]) -> bool {
    faces.iter().all(|&(_, members)| {
        if members.count_ones() < 2 {
            return true;
        }
        let (mut least, mut most) = (f64::INFINITY, f64::NEG_INFINITY);
        for q in (0..16).filter(|q| members >> q & 1 == 1) {
            let Some(ls) = ln_slope(&read[q]) else { return false };
            least = least.min(ls);
            most = most.max(ls);
        }
        1.0 - (least - most).exp() <= 0.01
    })
}

fn faces_fit(f: &Faces, read: &[[f64; 4]], s: f64) -> bool {
    if f.read.len() != f.planes.len() || f.planes.is_empty() {
        return false;
    }
    let Some(ln_scales): Option<Vec<f64>> = f.read.iter().map(|&(q, _)| ln_slope(&read[q])).collect() else {
        return false;
    };
    model_error(read, s, &ln_scales, false, faces_model(&f.planes, &ln_scales, f.any)) <= 0.2 * s
}

fn faces_part(f: &Faces, read: &[[f64; 4]], s: f64) -> (f64, V3, Cov) {
    if f.any || f.read.len() != f.planes.len() {
        return sets_part(None, &[f.set(true)], s);
    }
    let flat = hold::within(&f.planes, s);
    let mut bent = NONE;
    for (j, (plane, &(q, members))) in f.planes.iter().zip(&f.read).enumerate() {
        // Fewer than six points: least squares fits any turn to four.
        if members.count_ones() < 6 {
            continue;
        }
        let t = (0..16).filter(|m| members >> m & 1 == 1).map(|m| unit_plane(&read[m]).map_or(f64::NAN, |(_, d)| -d)).sum::<f64>() / f64::from(members.count_ones());
        let Some(b) = bend(plane, read_offset(q, s), t, read, members, s).filter(Bend::fits) else { continue };
        let others: Vec<[f64; 4]> = f.planes.iter().enumerate().filter(|(o, _)| *o != j).map(|(_, o)| *o).collect();
        for (x, w) in hold::polygon_points(&hold::plane_piece(plane, s, &others, &|_, _| true)) {
            b.add(x, w, &mut bent);
        }
    }
    bent_from(flat, bent, s)
}

pub(crate) fn tangent_offsets(tape: &Tape, ctx: &Ctx, pts: &[V3], h: f64) -> (Vec<(f64, V3)>, Vec<[f64; 4]>) {
    let (out, g, _) = tangent_near(tape, ctx, pts, h);
    (out, g)
}

pub(crate) fn tangent_near(tape: &Tape, ctx: &Ctx, pts: &[V3], h: f64) -> (Vec<(f64, V3)>, Vec<[f64; 4]>, Vec<usize>) {
    let s = h / K as f64;
    let mut g = crate::eval::eval_grads(tape, ctx, pts);
    let (mut near, mut dir, mut t, mut f0): (Vec<usize>, Vec<V3>, Vec<f64>, Vec<f64>) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    for (i, gi) in g.iter_mut().enumerate() {
        if let Some((n, d)) = unit_plane(gi) {
            let raw_v = gi[0];
            *gi = plane_of((n, d));
            if d.abs() < s {
                near.push(i);
                dir.push(n);
                t.push(d);
                f0.push(raw_v);
            }
        }
    }
    if !near.is_empty() {
        let mut t0 = vec![0.0; near.len()];
        let mut steps = vec![[0.0f64; 2]; near.len()];
        for _ in 0..SECANT_STEPS {
            let at: Vec<V3> = near.iter().zip(&dir).zip(&t).map(|((&i, d), t)| v3::add(pts[i], v3::scale(*d, *t))).collect();
            let mut f = Vec::new();
            eval_points(tape, ctx, &at, &mut f);
            let mut moved = false;
            for k in 0..near.len() {
                let (df, dt) = (f[k] - f0[k], t[k] - t0[k]);
                if f[k] == 0.0 || df == 0.0 || !((df > 0.0 && dt > 0.0) || (df < 0.0 && dt < 0.0)) {
                    continue;
                }
                let next = t[k] - (f[k] / df) * dt;
                if !(next.abs() < 2.0 * s) {
                    continue;
                }
                (t0[k], f0[k]) = (t[k], f[k]);
                moved |= (next - t[k]).abs() > 1e-9 * s;
                steps[k] = [steps[k][1], next - t[k]];
                t[k] = next;
            }
            if !moved {
                break;
            }
        }
        // Steps shrinking by a steady share (no slope on the zero) are summed to their limit, kept if the field vanishes there.
        let ahead: Vec<(usize, f64)> = (0..near.len())
            .filter_map(|k| {
                let [before, last] = steps[k];
                let share = last / before;
                (last.abs() > 1e-9 * s && share > 0.2 && share < 0.95).then(|| (k, t[k] + last * share / (1.0 - share))).filter(|x| x.1.abs() < 2.0 * s)
            })
            .collect();
        if !ahead.is_empty() {
            let at: Vec<V3> = ahead.iter().map(|&(k, to)| v3::add(pts[near[k]], v3::scale(dir[k], to))).collect();
            let mut f = Vec::new();
            eval_points(tape, ctx, &at, &mut f);
            for (&(k, to), f) in ahead.iter().zip(&f) {
                if f.abs() <= 1e-3 * f0[k].abs() {
                    t[k] = to;
                }
            }
        }
        for (k, &i) in near.iter().enumerate() {
            g[i][0] = -t[k];
        }
    }
    let out = g
        .iter()
        .map(|g| {
            let o = plane_occupancy(g, s);
            (o, if o > 0.0 && o < 1.0 { occupied_centroid(g, s) } else { [0.0; 3] })
        })
        .collect();
    (out, g, near)
}

#[derive(Clone, Debug)]
pub(crate) struct Faces {
    pub(crate) planes: Vec<[f64; 4]>,
    pub(crate) any: bool,
    pub(crate) read: Vec<(usize, u16)>,
}

impl Faces {
    pub(crate) fn set(&self, inside: bool) -> (Vec<[f64; 4]>, bool) {
        if self.any { (self.planes.iter().map(|g| g.map(|v| -v)).collect(), !inside) } else { (self.planes.clone(), inside) }
    }

    pub(crate) fn at(&self, d: V3) -> f64 {
        let v = self.planes.iter().map(|g| match unit_plane(g) {
            Some((n, off)) => v3::dot(n, d) - off,
            None => plane_at(g, d) / slope(g).max(1e-300),
        });
        if self.any { v.fold(f64::INFINITY, f64::min) } else { v.fold(f64::NEG_INFINITY, f64::max) }
    }
}

/// 1 / phi^2: no face at a round place in a sample crosses the line between two points at this share.
const BETWEEN: f64 = 0.381_966_011_250_105;

pub(crate) fn region_faces(tape: &Tape, ctx: &Ctx, pts: &[V3], h: f64, several: bool, flat: bool) -> (Vec<(f64, V3)>, Vec<Faces>) {
    let (share, g, near) = tangent_near(tape, ctx, pts, h);
    let (share, faces, _) = region_faces_from_tangent(tape, ctx, pts, h / K as f64, share, &g, &near, several, flat);
    (share, faces)
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn region_faces_from_tangent(
    tape: &Tape,
    ctx: &Ctx,
    pts: &[V3],
    s: f64,
    mut share: Vec<(f64, V3)>,
    g: &[[f64; 4]],
    near: &[usize],
    several: bool,
    flat: bool,
) -> (Vec<(f64, V3)>, Vec<Faces>, Vec<[f64; 4]>) {
    let read = read_points(tape, ctx, pts, near, s);
    let faces = sample_faces(tape, ctx, pts, s, several, flat, &mut share, g, near, &read);
    (share, faces, read)
}

/// Point `q` of a sample's sixteen; nudged off-grid because a max-of-faces field has no gradient on a tie.
pub(crate) fn read_offset(q: usize, s: f64) -> V3 {
    let r = if q < 8 { 0.25 * s } else { 0.5 * s };
    std::array::from_fn(|a| if q >> a & 1 == 1 { r } else { -r } + [1e-6, 1.618e-6, 2.718e-6][a] * s)
}

fn read_points(tape: &Tape, ctx: &Ctx, pts: &[V3], at: &[usize], s: f64) -> Vec<[f64; 4]> {
    crate::eval::eval_grads(tape, ctx, &at.iter().flat_map(|&i| (0..16).map(move |q| v3::add(pts[i], read_offset(q, s)))).collect::<Vec<V3>>())
}

#[allow(clippy::too_many_arguments)]
fn sample_faces(tape: &Tape, ctx: &Ctx, pts: &[V3], s: f64, several: bool, flat: bool, share: &mut [(f64, V3)], g: &[[f64; 4]], near: &[usize], read: &[[f64; 4]]) -> Vec<Faces> {
    let mut faces: Vec<Faces> = g.iter().map(|g| Faces { planes: vec![*g], any: false, read: Vec::new() }).collect();
    if near.is_empty() {
        return faces;
    }
    let offset = |q: usize| read_offset(q, s);
    let beside: Vec<(usize, usize)> = (0..8).flat_map(|p| (0..3).filter(move |a| p >> a & 1 == 0).map(move |a| (p, p | 1 << a))).chain((0..8).map(|p| (p, 8 + p))).collect();
    let apart = |n: usize, p: usize, q: usize| v3::norm(v3::sub(unit(&read[16 * n + p]), unit(&read[16 * n + q])));
    let one_plane = |n: usize| {
        let Some((gn, gd)) = unit_plane(&g[near[n]]) else { return false };
        (0..16).all(|q| shifted_unit_plane(&read[16 * n + q], offset(q)).is_some_and(|(ln, ld)| v3::norm(v3::sub(ln, gn)) <= 1e-9 && (ld - gd).abs() <= 1e-9 * s))
    };
    let open: Vec<usize> = (0..near.len()).filter(|&n| !one_plane(n)).collect();
    let asked: Vec<(usize, usize, usize)> =
        open.iter().filter(|_| !flat).flat_map(|&n| beside.iter().map(move |&(p, q)| (n, p, q))).filter(|&(n, p, q)| apart(n, p, q) > 1e-9).collect();
    let between = crate::eval::eval_grads(
        tape,
        ctx,
        &asked
            .iter()
            .map(|&(n, p, q)| {
                let (a, b) = (offset(p), offset(q));
                v3::add(pts[near[n]], std::array::from_fn(|k| a[k] + BETWEEN * (b[k] - a[k])))
            })
            .collect::<Vec<V3>>(),
    );
    let mut turn = asked.iter().zip(&between);
    let mut exact_at: Vec<(usize, Vec<[f64; 4]>, Vec<(usize, u16)>, bool)> = Vec::new();
    for &n in &open {
        let i = near[n];
        fn root(of: &[usize], mut p: usize) -> usize {
            while of[p] != p {
                p = of[p];
            }
            p
        }
        fn join(of: &mut [usize], p: usize, q: usize) {
            let (a, b) = (root(of, p), root(of, q));
            of[a.max(b)] = a.min(b);
        }
        let mut of: Vec<usize> = (0..16).collect();
        for &(p, q) in beside.iter().filter(|_| !flat) {
            let delta = apart(n, p, q);
            let one = if delta <= 1e-9 {
                true
            } else {
                let (_, m) = turn.next().expect("a gradient asked for");
                let to = |e: usize| v3::norm(v3::sub(unit(m), unit(&read[16 * n + e])));
                to(p).min(to(q)) >= 0.5 * BETWEEN * delta
            };
            if one {
                join(&mut of, p, q);
            }
        }
        for p in 0..16 {
            for q in p + 1..16 {
                if let (Some((na, da)), Some((nb, db))) = (shifted_unit_plane(&read[16 * n + p], offset(p)), shifted_unit_plane(&read[16 * n + q], offset(q)))
                    && v3::norm(v3::sub(na, nb)) <= 1e-9
                    && (da - db).abs() <= 1e-9 * s
                {
                    join(&mut of, p, q);
                }
            }
        }
        let sample_read = &read[16 * n..16 * n + 16];
        let mut planes: Vec<[f64; 4]> = Vec::new();
        let mut ln_scales: Vec<f64> = Vec::new();
        let mut read_at: Vec<(usize, u16)> = Vec::new();
        let mut valid_planes = true;
        for r in (0..16).filter(|&r| root(&of, r) == r) {
            let its: Vec<usize> = (0..16).filter(|&q| root(&of, q) == r).collect();
            let q = nearest_zero(sample_read, its.iter().copied()).expect("a face's point");
            let (Some((pn, pd)), Some(ls)) = (shifted_unit_plane(&sample_read[q], offset(q)), ln_slope(&sample_read[q])) else {
                valid_planes = false;
                break;
            };
            planes.push(plane_of((pn, pd)));
            ln_scales.push(ls);
            read_at.push((q, its.iter().fold(0, |m, &p| m | 1 << p)));
        }
        if !valid_planes {
            continue;
        }
        if planes.len() == 1 {
            if !flat {
                faces[i].read = read_at;
            }
            continue;
        }
        let all = model_error(sample_read, s, &ln_scales, false, faces_model(&planes, &ln_scales, false));
        let any = model_error(sample_read, s, &ln_scales, false, faces_model(&planes, &ln_scales, true));
        let one = match unit_plane(&g[i]).zip(matching_ln_slope(&g[i], sample_read)) {
            Some((gp, g_ln)) => {
                let g_unit = plane_of(gp);
                model_error(sample_read, s, &ln_scales, false, |d, ln_q| scaled_plane_at(&g_unit, d, g_ln, ln_q))
            }
            None => f64::INFINITY,
        };
        if flat {
            if several && all.min(any) <= 1e-9 * s && read_at.iter().any(|r| r.1.count_ones() > 1) {
                exact_at.push((n, planes, read_at, any < all));
            }
            continue;
        }
        if several && all.min(any) < one {
            let f = Faces { planes, any: any < all, read: read_at };
            let (v, c, _) = sets_part(None, &[f.set(true)], s);
            share[i] = share_at(v, c);
            faces[i] = f;
        }
    }
    // A plane is a flat face's if the field a ten-millionth of a sample from its point still reads it.
    let step: V3 = [0.618e-7 * s, -0.414e-7 * s, 0.732e-7 * s];
    let asked: Vec<(usize, usize)> = exact_at.iter().enumerate().flat_map(|(k, e)| (0..e.2.len()).map(move |j| (k, j))).collect();
    let again = crate::eval::eval_grads(tape, ctx, &asked.iter().map(|&(k, j)| v3::add(v3::add(pts[near[exact_at[k].0]], offset(exact_at[k].2[j].0)), step)).collect::<Vec<V3>>());
    let mut is_flat: Vec<Vec<bool>> = exact_at.iter().map(|e| vec![false; e.1.len()]).collect();
    for (&(k, j), r) in asked.iter().zip(&again) {
        let (l, d) = (&exact_at[k].1[j], v3::add(offset(exact_at[k].2[j].0), step));
        is_flat[k][j] = shifted_unit_plane(r, d).zip(unit_plane(l)).is_some_and(|((rn, rd), (ln, ld))| v3::norm(v3::sub(rn, ln)) <= 1e-12 && (rd - ld).abs() <= 1e-9 * s);
    }
    for ((n, planes, read_at, any), is_flat) in exact_at.into_iter().zip(is_flat) {
        let f = Faces { planes: planes.iter().zip(&is_flat).filter(|x| *x.1).map(|x| *x.0).collect(), any, read: Vec::new() };
        let back_to_back = back_to_back(&f.planes);
        let flats = || -> Vec<(usize, u16)> { read_at.iter().zip(&is_flat).filter(|x| *x.1).map(|x| *x.0).collect() };
        if f.planes.len() < 2 || back_to_back {
            if !back_to_back && !any {
                faces[near[n]].read = flats();
            }
            continue;
        }
        let (v, c, _) = sets_part(None, &[f.set(true)], s);
        if (sets_part(None, &[Faces { planes, any, read: Vec::new() }.set(true)], s).0 - v).abs() <= 1e-9 {
            share[near[n]] = share_at(v, c);
            faces[near[n]] = f;
        } else if !any {
            faces[near[n]].read = flats();
        }
    }
    faces
}

pub(crate) const SECANT_STEPS: usize = 8;

fn two_plane_occupancy(a: &[f64; 4], p: V3, b: &[f64; 4], q: V3, s: f64) -> (f64, V3, Cov) {
    let b = match unit_plane(b) {
        Some((bn, bd)) => [v3::dot(bn, v3::sub(p, q)) - bd, bn[0], bn[1], bn[2]],
        None => [b[0] + (0..3).map(|k| b[1 + k] * (p[k] - q[k])).sum::<f64>(), b[1], b[2], b[3]],
    };
    points_part(s, |d| ![a, &b].iter().any(|g| plane_at(g, d) > 0.0))
}

fn points_part(s: f64, keep: impl Fn(V3) -> bool) -> (f64, V3, Cov) {
    const N: usize = 8;
    let (mut n, mut sum, mut sq) = (0usize, [0.0; 3], [0.0; 6]);
    for i in 0..N * N * N {
        let d: V3 = std::array::from_fn(|k| ((([i % N, (i / N) % N, i / (N * N)][k]) as f64 + 0.5) / N as f64 - 0.5) * s);
        if !keep(d) {
            continue;
        }
        n += 1;
        sum = v3::add(sum, d);
        sq.iter_mut().zip(centred(d)).for_each(|(a, b)| *a += b);
    }
    if n == 0 {
        return NONE;
    }
    let (c, cell): (V3, f64) = (sum.map(|v| v / n as f64), (s / N as f64).powi(2) / 12.0);
    let cc = centred(c);
    (n as f64 / (N * N * N) as f64, c, std::array::from_fn(|k| sq[k] / n as f64 - cc[k] + if k < 3 { cell } else { 0.0 }))
}

pub(crate) fn planes_part(first: Option<&[f64; 4]>, planes: &[[f64; 4]], s: f64) -> (f64, V3, Cov) {
    sets_part(first, &planes.iter().map(|g| (vec![*g], true)).collect::<Vec<_>>(), s)
}

const MAX_SETS_OUTER: usize = 16;

pub(crate) fn sets_part(first: Option<&[f64; 4]>, sets: &[(Vec<[f64; 4]>, bool)], s: f64) -> (f64, V3, Cov) {
    let mut inner: Vec<[f64; 4]> = first.into_iter().copied().collect();
    let mut outer: Vec<&Vec<[f64; 4]>> = Vec::new();
    for (planes, inside) in sets {
        if *inside {
            inner.extend(planes.iter().copied());
        } else if planes.is_empty() {
            return NONE;
        } else if planes.len() == 1 {
            if unit_plane(&planes[0]).is_some() {
                inner.push(planes[0].map(|v| -v));
            } else if planes[0][0] < 0.0 {
                return NONE;
            }
        } else {
            outer.push(planes);
        }
    }
    if outer.len() > MAX_SETS_OUTER {
        return sets_part_points(&inner, &outer, s);
    }
    let (mut v, mut m1, mut m2) = (0.0, [0.0; 3], [0.0; 6]);
    for t in 0..(1u32 << outer.len()) {
        let planes: Vec<[f64; 4]> = inner.iter().copied().chain(outer.iter().enumerate().filter(|(q, _)| t >> q & 1 == 1).flat_map(|(_, o)| o.iter().copied())).collect();
        let (pv, p1, p2) = hold::within(&planes, s);
        let sign = if t.count_ones() % 2 == 0 { 1.0 } else { -1.0 };
        v += sign * pv;
        (0..3).for_each(|k| m1[k] += sign * p1[k]);
        (0..6).for_each(|k| m2[k] += sign * p2[k]);
    }
    part_from(v, m1, m2, s)
}

fn sets_part_points(inner: &[[f64; 4]], outer: &[&Vec<[f64; 4]>], s: f64) -> (f64, V3, Cov) {
    let mut in_planes: Vec<[f64; 4]> = Vec::with_capacity(inner.len());
    for g in inner {
        match unit_plane(g) {
            Some(p) => in_planes.push(plane_of(p)),
            None if g[0] < 0.0 => {}
            None => return NONE,
        }
    }
    let mut out_sets: Vec<Vec<[f64; 4]>> = Vec::with_capacity(outer.len());
    for o in outer {
        let mut set = Vec::with_capacity(o.len());
        let mut empty = false;
        for g in *o {
            match unit_plane(g) {
                Some(p) => set.push(plane_of(p)),
                None if g[0] < 0.0 => {}
                None => {
                    empty = true;
                    break;
                }
            }
        }
        if empty {
            continue;
        }
        if set.is_empty() {
            return NONE;
        }
        out_sets.push(set);
    }
    points_part(s, |d| !(in_planes.iter().any(|g| plane_at(g, d) > 0.0) || out_sets.iter().any(|o| o.iter().all(|g| plane_at(g, d) <= 0.0))))
}

pub(crate) fn clipped_cov(g: &[f64; 4], s: f64) -> Cov {
    const M: usize = 8;
    let k = (0..3).max_by(|&a, &b| g[1 + a].abs().total_cmp(&g[1 + b].abs())).unwrap_or(2);
    let (i, j) = ((k + 1) % 3, (k + 2) % 3);
    let (gk, half, w) = (g[1 + k], 0.5 * s, s / M as f64);
    let (mut vol, mut m1, mut m2) = (0.0, [0.0; 3], [0.0; 6]);
    for c in 0..M * M {
        let mut d = [0.0; 3];
        d[i] = ((c % M) as f64 + 0.5) * w - half;
        d[j] = ((c / M) as f64 + 0.5) * w - half;
        let a = g[0] + g[1 + i] * d[i] + g[1 + j] * d[j];
        let (lo, hi) = if gk == 0.0 {
            if a <= 0.0 { (-half, half) } else { (0.0, 0.0) }
        } else if gk > 0.0 {
            (-half, (-a / gk).clamp(-half, half))
        } else {
            ((-a / gk).clamp(-half, half), half)
        };
        let len = hi - lo;
        if len <= 0.0 {
            continue;
        }
        let (t1, t2) = ((hi * hi - lo * lo) / 2.0, (hi * hi * hi - lo * lo * lo) / 3.0);
        vol += len;
        m1[i] += len * d[i];
        m1[j] += len * d[j];
        m1[k] += t1;
        let mut sq = [0.0; 3];
        sq[i] = len * (d[i] * d[i] + w * w / 12.0);
        sq[j] = len * (d[j] * d[j] + w * w / 12.0);
        sq[k] = t2;
        let mut cross = [[0.0; 3]; 3];
        cross[i][j] = len * d[i] * d[j];
        cross[i][k] = d[i] * t1;
        cross[j][k] = d[j] * t1;
        let at = |a: usize, b: usize| cross[a.min(b)][a.max(b)] + cross[a.max(b)][a.min(b)];
        let add = [sq[0], sq[1], sq[2], at(0, 1), at(1, 2), at(0, 2)];
        m2.iter_mut().zip(add).for_each(|(m, v)| *m += v);
    }
    if vol <= 0.0 {
        return [0.0; 6];
    }
    let cc = centred(m1.map(|v| v / vol));
    std::array::from_fn(|n| m2[n] / vol - cc[n])
}

pub(crate) fn glued_gap(t: &Tape, whole: &Arc<Tape>, ctx: &Ctx, pts: &[V3], occ: &[(f64, V3, Cov)], h: f64, centre: V3) -> Option<(f64, V3)> {
    let s = h / K as f64;
    let partial: Vec<V3> = pts.iter().zip(occ).filter(|(_, o)| o.0 > 0.0 && o.0 < 1.0).map(|(p, _)| *p).collect();
    if partial.is_empty() {
        return None;
    }
    let cut = |g: &[f64; 4]| {
        let o = plane_occupancy(g, s);
        o > 0.0 && o < 1.0
    };
    let steps: Vec<(V3, V3)> =
        partial.iter().zip(crate::eval::eval_grads(t, ctx, &partial)).filter(|(_, g)| cut(g)).filter_map(|(p, g)| unit_normal(&g).map(|n| (*p, n))).collect();
    let next: Vec<V3> = steps.iter().map(|(p, n)| std::array::from_fn(|a| p[a] + s * n[a])).collect();
    let ahead: Vec<(V3, V3, V3)> = steps
        .iter()
        .zip(&next)
        .zip(crate::eval::eval_grads(whole, ctx, &next))
        .filter(|((pn, _), g)| unit_normal(g).is_some_and(|ng| -v3::dot(ng, pn.1) > 0.5) && plane_occupancy(g, s) > 0.0)
        .map(|((&(p, n), &q), _)| (p, q, n))
        .collect();
    if ahead.is_empty() {
        return None;
    }
    let lo: V3 = std::array::from_fn(|a| centre[a] - 1.5 * h);
    let hi: V3 = std::array::from_fn(|a| centre[a] + 1.5 * h);
    let block = crate::query::focus(whole, ctx, lo, hi);
    let piece = block_pieces(&block, ctx, lo, h);
    let b = 3.0 * h / FINE as f64;
    let label = |q: V3| -> u32 {
        let i: [i64; 3] = std::array::from_fn(|a| ((q[a] - lo[a]) / b).floor() as i64);
        if i.iter().all(|&v| (0..FINE as i64).contains(&v)) { piece[i[0] as usize + FINE * (i[1] as usize + FINE * i[2] as usize)] } else { 0 }
    };
    let seed = |from: V3, d: V3| (0..=(2.0 * s / b).ceil() as usize).map(|k| label(std::array::from_fn(|a| from[a] + 0.5 * b * k as f64 * d[a]))).find(|&l| l != 0);
    let mut out: Option<(f64, V3)> = None;
    for (p, q, n) in ahead {
        if let (Some(a), Some(c)) = (seed(p, n.map(|v| -v)), seed(q, n))
            && a == c
        {
            continue;
        }
        const ALONG: usize = 192;
        let line: Vec<V3> = (0..ALONG).map(|k| std::array::from_fn(|a| p[a] + s * (3.0 * (k as f64 + 0.5) / ALONG as f64 - 1.0) * n[a])).collect();
        let mut f = Vec::new();
        eval_points(whole, ctx, &line, &mut f);
        let (mut best, mut run) = ((0, 0), 0);
        for (k, v) in f.iter().enumerate() {
            run = if *v > 0.0 { run + 1 } else { 0 };
            if run > best.1 {
                best = (k + 1 - run, run);
            }
        }
        if best.1 > 0 && !f[best.0 + best.1..].iter().any(|v| *v <= 0.0) {
            continue;
        }
        // No air found proves nothing (a hairline passes between any points): a gap of width 0.
        let width = 3.0 * s * best.1 as f64 / ALONG as f64;
        let mid = if best.1 == 0 { std::array::from_fn(|a| 0.5 * (p[a] + q[a])) } else { line[best.0 + best.1 / 2] };
        if out.is_none_or(|o| width < o.0) {
            out = Some((width, mid));
        }
    }
    out
}

pub(crate) fn surface_normals(part: &Tape, ctx: &Ctx, pts: &[V3]) -> Vec<Option<V3>> {
    let mut at = pts.to_vec();
    for _ in 0..3 {
        let g = crate::eval::eval_grads(part, ctx, &at);
        for (p, g) in at.iter_mut().zip(&g) {
            if let Some((n, d)) = unit_plane(g) {
                *p = v3::add(*p, v3::scale(n, d));
            }
        }
    }
    crate::eval::eval_grads(part, ctx, &at).iter().map(unit_normal).collect()
}

const FINE: usize = 32;

fn block_pieces(tape: &Tape, ctx: &Ctx, lo: V3, h: f64) -> Vec<u32> {
    let b = 3.0 * h / FINE as f64;
    let mut full = vec![false; FINE * FINE * FINE];
    let mut stack = vec![([0usize; 3], FINE)];
    while let Some((i, n)) = stack.pop() {
        let bx: [interval::I; 3] = std::array::from_fn(|a| interval::I::new(lo[a] + i[a] as f64 * b, lo[a] + (i[a] + n) as f64 * b));
        let r = eval_interval(tape, ctx, bx, None);
        if r.all_inside() || n == 1 && r.may_be_inside() && ink_core::sign::solid(tape, ctx, bx) {
            for z in i[2]..i[2] + n {
                for y in i[1]..i[1] + n {
                    full[i[0] + FINE * (y + FINE * z)..i[0] + n + FINE * (y + FINE * z)].fill(true);
                }
            }
        } else if r.may_be_inside() && n > 1 {
            let m = n / 2;
            for k in 0..8 {
                stack.push(([i[0] + (k & 1) * m, i[1] + (k >> 1 & 1) * m, i[2] + (k >> 2 & 1) * m], m));
            }
        }
    }
    let mut piece = vec![0u32; full.len()];
    let mut next = 0;
    for start in 0..full.len() {
        if !full[start] || piece[start] != 0 {
            continue;
        }
        next += 1;
        piece[start] = next;
        let mut todo = vec![start];
        while let Some(k) = todo.pop() {
            let at = [k % FINE, (k / FINE) % FINE, k / (FINE * FINE)];
            for a in 0..3 {
                for up in [false, true] {
                    if (up && at[a] + 1 == FINE) || (!up && at[a] == 0) {
                        continue;
                    }
                    let step = [1, FINE, FINE * FINE][a];
                    let j = if up { k + step } else { k - step };
                    if full[j] && piece[j] == 0 {
                        piece[j] = next;
                        todo.push(j);
                    }
                }
            }
        }
    }
    piece
}

pub(crate) fn surface_cell<T: Placed>(
    cells: &[T],
    at: &dyn Fn([i64; 3]) -> std::ops::Range<usize>,
    grid: &Grid,
    finest: u8,
    q: V3,
    n: V3,
    takes: &dyn Fn(usize) -> bool,
) -> Option<(usize, V3)> {
    let holding = |p: V3| -> Option<(usize, f64, V3)> {
        let idx: [i64; 3] = std::array::from_fn(|a| ((p[a] - grid.origin[a]) / grid.h).floor() as i64);
        let (ci, xi) = locate(cells, at(idx), grid, p)?;
        let size = place(grid, &cells[ci]).1;
        Some((ci, size, std::array::from_fn(|a| xi[a] + (q[a] - p[a]) * 2.0 / size)))
    };
    let taken = |c: Option<(usize, f64, V3)>| c.filter(|c| takes(c.0)).map(|c| (c.0, c.2));
    let here = holding(q);
    if let Some(c) = taken(here) {
        return Some(c);
    }
    let sizes: Vec<f64> = match here {
        Some(c) => vec![c.1],
        None => (0..=finest).rev().map(|l| grid.h / f64::from(1u32 << l)).collect(),
    };
    sizes.iter().find_map(|&size| taken(holding(std::array::from_fn(|a| q[a] - 0.5 * size * n[a]))))
}

pub(crate) fn center(grid: &Grid, idx: [i64; 3]) -> V3 {
    let (a, b) = grid.cell_bounds(Cell { i: idx, size: 1 });
    [(a[0] + b[0]) / 2.0, (a[1] + b[1]) / 2.0, (a[2] + b[2]) / 2.0]
}

pub(crate) fn at_xi(c: V3, h: f64, xi: V3) -> V3 {
    [c[0] + 0.5 * h * xi[0], c[1] + 0.5 * h * xi[1], c[2] + 0.5 * h * xi[2]]
}

pub(crate) fn occupied_centroid(f: &[f64; 4], s: f64) -> V3 {
    let Some((n, d)) = unit_plane(f) else {
        return [0.0; 3];
    };
    let w = s * (n[0].abs() + n[1].abs() + n[2].abs());
    let top = d.clamp(-0.5 * w, 0.5 * w);
    let c = 0.5 * (top - 0.5 * w);
    n.map(|g| (g * c).clamp(-0.5 * s, 0.5 * s))
}

#[cfg(test)]
mod tests {
    use super::*;
    use ink_core::graph::{Graph, NodeId, UnOp, Var};

    struct Part {
        tape: Tape,
        lo: V3,
        hi: V3,
        volume: f64,
        centroid: V3,
        spread: Option<[f64; 6]>,
    }

    struct Field {
        g: Graph,
        x: [NodeId; 3],
    }

    impl Field {
        fn new() -> Field {
            let mut g = Graph::new();
            let x = [Var::X, Var::Y, Var::Z].map(|v| g.var(v));
            Field { g, x }
        }
        fn along(&mut self, a: V3, c: V3) -> NodeId {
            let mut sum = self.g.constant(-v3::dot(a, c));
            for k in (0..3).filter(|&k| a[k] != 0.0) {
                let w = self.g.constant(a[k]);
                let t = self.g.mul(w, self.x[k]);
                sum = self.g.add(sum, t);
            }
            sum
        }
        fn length(&mut self, v: &[NodeId]) -> NodeId {
            let squares: Vec<NodeId> = v.iter().map(|&n| self.g.un(UnOp::Square, n)).collect();
            let sum = squares[1..].iter().fold(squares[0], |s, &q| self.g.add(s, q));
            self.g.un(UnOp::Sqrt, sum)
        }
        fn less(&mut self, a: NodeId, v: f64) -> NodeId {
            let v = self.g.constant(v);
            self.g.sub(a, v)
        }
        fn within(&mut self, a: NodeId, half: f64) -> NodeId {
            let a = self.g.un(UnOp::Abs, a);
            self.less(a, half)
        }
        fn all(&mut self, v: &[NodeId]) -> NodeId {
            v[1..].iter().fold(v[0], |m, &n| self.g.max(m, n))
        }
        fn part(&self, root: NodeId, lo: V3, hi: V3, volume: f64, centroid: V3, spread: Option<[f64; 6]>) -> Part {
            Part { tape: Tape::new(&self.g, root), lo, hi, volume, centroid, spread }
        }
    }

    fn in_frame(f: [V3; 3], d: V3) -> [f64; 6] {
        PAIRS.map(|(i, j)| (0..3).map(|k| d[k] * f[k][i] * f[k][j]).sum())
    }

    fn frame(axis: V3) -> [V3; 3] {
        let a = v3::direction(axis).expect("an axis");
        let u = v3::direction(v3::cross(a, if a[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] })).expect("a frame");
        [a, u, v3::cross(a, u)]
    }

    #[derive(Clone, Copy)]
    enum Written {
        Distance,
        Squared,
        Cubed,
    }

    fn ball(c: V3, r: f64, written: Written) -> Part {
        let mut f = Field::new();
        let d: Vec<NodeId> = (0..3).map(|k| f.less(f.x[k], c[k])).collect();
        let from = f.length(&d);
        let distance = f.less(from, r);
        let root = match written {
            Written::Distance => distance,
            Written::Squared => {
                let q = f.g.un(UnOp::Square, from);
                f.less(q, r * r)
            }
            Written::Cubed => {
                let q = f.g.un(UnOp::Square, distance);
                f.g.mul(q, distance)
            }
        };
        f.part(root, c.map(|v| v - r), c.map(|v| v + r), 4.0 / 3.0 * std::f64::consts::PI * r.powi(3), c, Some([r * r / 5.0, r * r / 5.0, r * r / 5.0, 0.0, 0.0, 0.0]))
    }

    fn rod(c: V3, axis: V3, r: f64, len: f64, exact: bool) -> Part {
        let mut f = Field::new();
        let at = frame(axis);
        let (a, u, v) = (f.along(at[0], c), f.along(at[1], c), f.along(at[2], c));
        let side = f.length(&[u, v]);
        let (side, ends) = (f.less(side, r), f.within(a, 0.5 * len));
        let root = if exact { f.g.bin(ink_core::graph::BinOp::Emax, side, ends) } else { f.all(&[side, ends]) };
        let reach: V3 = std::array::from_fn(|k| 0.5 * len * at[0][k].abs() + r * (1.0 - at[0][k] * at[0][k]).max(0.0).sqrt());
        f.part(root, v3::sub(c, reach), v3::add(c, reach), std::f64::consts::PI * r * r * len, c, Some(in_frame(at, [len * len / 12.0, r * r / 4.0, r * r / 4.0])))
    }

    fn plate_with_hole(c: V3, half: V3, r: f64, hole: [f64; 2], cubed: bool) -> Part {
        let mut f = Field::new();
        let mut faces: Vec<NodeId> = (0..3)
            .map(|k| {
                let d = f.less(f.x[k], c[k]);
                f.within(d, half[k])
            })
            .collect();
        let (u, v) = (f.less(f.x[0], c[0] + hole[0]), f.less(f.x[1], c[1] + hole[1]));
        let from = f.length(&[u, v]);
        let r_ = f.g.constant(r);
        let mut bore = f.g.sub(r_, from);
        if cubed {
            let q = f.g.un(UnOp::Square, bore);
            bore = f.g.mul(q, bore);
        }
        faces.push(bore);
        let root = f.all(&faces);
        let (plate, bore) = (8.0 * half[0] * half[1] * half[2], std::f64::consts::PI * r * r * 2.0 * half[2]);
        let (volume, at) = (plate - bore, [hole[0], hole[1], 0.0]);
        let centroid: V3 = at.map(|v| -bore * v / volume);
        let (of_plate, of_bore) = (half.map(|h| h * h / 3.0), [r * r / 4.0, r * r / 4.0, half[2] * half[2] / 3.0]);
        let spread = PAIRS.map(|(i, j)| {
            let own = |m: V3| if i == j { m[i] } else { 0.0 };
            (plate * own(of_plate) - bore * (own(of_bore) + at[i] * at[j])) / volume - centroid[i] * centroid[j]
        });
        f.part(root, v3::sub(c, half), v3::add(c, half), volume, v3::add(c, centroid), Some(spread))
    }

    fn torus(c: V3, major: f64, minor: f64) -> Part {
        let mut f = Field::new();
        let d: Vec<NodeId> = (0..3).map(|k| f.less(f.x[k], c[k])).collect();
        let ring = f.length(&[d[0], d[1]]);
        let ring = f.less(ring, major);
        let from = f.length(&[ring, d[2]]);
        let root = f.less(from, minor);
        let reach = [major + minor, major + minor, minor];
        let across = major * major / 2.0 + 3.0 * minor * minor / 8.0;
        f.part(
            root,
            v3::sub(c, reach),
            v3::add(c, reach),
            2.0 * std::f64::consts::PI.powi(2) * major * minor * minor,
            c,
            Some([across, across, minor * minor / 4.0, 0.0, 0.0, 0.0]),
        )
    }

    fn block(c: V3, half: V3, at: [V3; 3]) -> Part {
        let mut f = Field::new();
        let faces: Vec<NodeId> = (0..3)
            .map(|k| {
                let d = f.along(at[k], c);
                f.within(d, half[k])
            })
            .collect();
        let root = f.all(&faces);
        let reach: V3 = std::array::from_fn(|k| (0..3).map(|q| half[q] * at[q][k].abs()).sum());
        f.part(root, v3::sub(c, reach), v3::add(c, reach), 8.0 * half[0] * half[1] * half[2], c, Some(in_frame(at, half.map(|h| h * h / 3.0))))
    }

    fn rounded_block(c: V3, half: V3, r: f64) -> Part {
        let mut f = Field::new();
        let q: Vec<NodeId> = (0..3)
            .map(|k| {
                let d = f.less(f.x[k], c[k]);
                f.within(d, half[k])
            })
            .collect();
        let zero = f.g.constant(0.0);
        let past: Vec<NodeId> = q.iter().map(|&n| f.g.max(n, zero)).collect();
        let (outside, inside) = (f.length(&past), f.all(&q));
        let inside = f.g.min(inside, zero);
        let sum = f.g.add(outside, inside);
        let root = f.less(sum, r);
        let (a, b, d, pi) = (half[0], half[1], half[2], std::f64::consts::PI);
        let volume = 8.0 * a * b * d + 8.0 * r * (a * b + b * d + d * a) + 2.0 * pi * r * r * (a + b + d) + 4.0 / 3.0 * pi * r.powi(3);
        let reach = half.map(|h| h + r);
        f.part(root, v3::sub(c, reach), v3::add(c, reach), volume, c, None)
    }

    fn corner(c: V3, len: f64) -> Part {
        let mut f = Field::new();
        let mut faces: Vec<NodeId> = (0..3)
            .map(|k| {
                let d = f.less(f.x[k], c[k]);
                f.g.neg(d)
            })
            .collect();
        let third = 1.0 / 3f64.sqrt();
        let across = f.along([third; 3], c);
        faces.push(f.less(across, len * third));
        let root = f.all(&faces);
        let spread = [3.0, 3.0, 3.0, -1.0, -1.0, -1.0].map(|v| v * len * len / 80.0);
        f.part(root, c, c.map(|v| v + len), len.powi(3) / 6.0, c.map(|v| v + 0.25 * len), Some(spread))
    }

    fn off(p: &Part, h: f64) -> (f64, f64, f64) {
        let (ctx, s) = (Ctx::new(0.0, Vec::new()), h / K as f64);
        let lo: [i64; 3] = std::array::from_fn(|k| (p.lo[k] / h).floor() as i64 - 1);
        let hi: [i64; 3] = std::array::from_fn(|k| (p.hi[k] / h).ceil() as i64 + 1);
        let (mut volume, mut first, mut second) = (0.0, [0.0; 3], [0.0; 6]);
        let mut add = |v: f64, c: V3, cov: &Cov| {
            volume += v;
            (0..3).for_each(|k| first[k] += v * c[k]);
            for (q, (i, j)) in PAIRS.into_iter().enumerate() {
                second[q] += v * (c[i] * c[j] + cov[q]);
            }
        };
        for i in 0..(hi[0] - lo[0]) * (hi[1] - lo[1]) * (hi[2] - lo[2]) {
            let at = [lo[0] + i % (hi[0] - lo[0]), lo[1] + i / (hi[0] - lo[0]) % (hi[1] - lo[1]), lo[2] + i / ((hi[0] - lo[0]) * (hi[1] - lo[1]))];
            let r = eval_interval(&p.tape, &ctx, std::array::from_fn(|a| interval::I::new(at[a] as f64 * h, (at[a] + 1) as f64 * h)), None);
            if r.lo > 0.0 {
                continue;
            }
            if r.hi < 0.0 {
                add(h * h * h, at.map(|v| (v as f64 + 0.5) * h), &[h * h / 12.0, h * h / 12.0, h * h / 12.0, 0.0, 0.0, 0.0]);
                continue;
            }
            let pts: Vec<V3> = (0..K * K * K).map(|i| std::array::from_fn(|a| at[a] as f64 * h + ([i % K, (i / K) % K, i / (K * K)][a] as f64 + 0.5) * s)).collect();
            for (q, (o, d, cov)) in pts.iter().zip(occupied_parts(&p.tape, &ctx, &pts, h)) {
                assert!(o == 0.0 || o == 1.0 || o > WHOLE && o < 1.0 - WHOLE, "the sample at {q:?} of cells of {h} is {o:e} full");
                add(o * s * s * s, v3::add(*q, d), &cov);
            }
        }
        let c = first.map(|v| v / volume);
        let spread = p.spread.map_or(0.0, |want| {
            let most = want[..3].iter().fold(0.0f64, |m, v| m.max(v.abs()));
            (0..6).map(|q| (second[q] / volume - c[PAIRS[q].0] * c[PAIRS[q].1] - want[q]).abs()).fold(0.0, f64::max) / most
        });
        (volume / p.volume - 1.0, v3::norm(v3::sub(c, p.centroid)) / h, spread)
    }

    fn places(n: usize) -> Vec<V3> {
        let mut state = crate::cells::xorshift(0x9E37_79B9_7F4A_7C15);
        let mut next = move || (state() >> 11) as f64 / (1u64 << 53) as f64;
        (0..n).map(|_| [next(), next(), next()]).collect()
    }

    #[test]
    fn a_curved_parts_samples_hold_its_material_where_it_lies() {
        type Make = Box<dyn Fn(V3) -> Part>;
        let tilted = [0.36, 0.48, 0.8];
        let parts: Vec<(&str, f64, Make)> = vec![
            ("a ball of radius 3.07", 0.01, Box::new(|o| ball(v3::add([5.0; 3], o), 3.07, Written::Distance))),
            ("a ball of radius 1.03", 1.0, Box::new(|o| ball(v3::add([3.0; 3], o), 1.03, Written::Distance))),
            ("a ball of radius 1.03, the square of its distance", 1.0, Box::new(|o| ball(v3::add([3.0; 3], o), 1.03, Written::Squared))),
            ("a ball of radius 3.07, the cube of its distance", 0.01, Box::new(|o| ball(v3::add([5.0; 3], o), 3.07, Written::Cubed))),
            ("a rod of radius 1.03 along x", 1.0, Box::new(|o| rod(v3::add([7.0, 3.0, 3.0], o), [1.0, 0.0, 0.0], 1.03, 10.0, false))),
            ("a rod of radius 1.03 along x, the distance to it", 1.0, Box::new(|o| rod(v3::add([7.0, 3.0, 3.0], o), [1.0, 0.0, 0.0], 1.03, 10.0, true))),
            ("a rod of radius 1.5 across the cells", 1.0, Box::new(move |o| rod(v3::add([6.0; 3], o), tilted, 1.5, 6.0, false))),
            ("a rod of radius 1.5 across the cells, the distance to it", 1.0, Box::new(move |o| rod(v3::add([6.0; 3], o), tilted, 1.5, 6.0, true))),
            ("a torus", 1.0, Box::new(|o| torus(v3::add([6.0, 6.0, 3.0], o), 3.0, 1.0))),
            ("a plate with a hole of radius 1.5", 1.0, Box::new(|o| plate_with_hole(v3::add([6.0, 5.0, 2.0], o), [4.0, 3.0, 1.0], 1.5, [0.7, -0.3], false))),
            ("a plate with a hole of radius 0.6", 1.0, Box::new(|o| plate_with_hole(v3::add([6.0, 5.0, 2.0], o), [4.0, 3.0, 1.0], 0.6, [0.7, -0.3], false))),
            ("a block with edges of radius 0.8", 1.0, Box::new(|o| rounded_block(v3::add([5.0; 3], o), [2.0, 1.5, 1.0], 0.8))),
        ];
        for (name, loose, make) in &parts {
            for (h, at, bound) in [(1.0, 2, 1e-3), (0.5, 3, 1e-4), (0.25, 1, 2.5e-5)] {
                for o in places(at) {
                    let (volume, centroid, spread) = off(&make(o.map(|v| v * h)), h);
                    assert!(
                        volume.abs() < loose * bound && centroid < 2.0 * loose * bound && spread < 2.0 * loose * bound,
                        "{name} on {h} mm cells, at {o:?} of one: volume {volume:e}, centroid {centroid:e}, second moments {spread:e}"
                    );
                }
            }
        }
    }

    #[test]
    fn flat_faces_are_counted_exactly() {
        let half = [2.0, 1.5, 1.0];
        let about_z = |c: f64, s: f64| [[c, s, 0.0], [-s, c, 0.0], [0.0, 0.0, 1.0]];
        type Make = Box<dyn Fn(V3) -> Part>;
        let parts: Vec<(&str, f64, Make)> = vec![
            ("a box on the axes", 1e-11, Box::new(move |o| block(v3::add([5.0; 3], o), half, about_z(1.0, 0.0)))),
            ("a box turned 30 degrees about z", 1e-5, Box::new(move |o| block(v3::add([5.0; 3], o), half, about_z(0.75f64.sqrt(), 0.5)))),
            ("a box turned by a slope of a half about z", 1e-5, Box::new(move |o| block(v3::add([5.0; 3], o), half, about_z(0.8f64.sqrt(), 0.2f64.sqrt())))),
            ("a box turned freely", 1e-5, Box::new(move |o| block(v3::add([5.0; 3], o), half, frame([0.3, -0.5, 0.81])))),
            ("a cube's corner", 1e-5, Box::new(|o| corner(v3::add([2.0; 3], o), 3.3))),
        ];
        for (name, bound, make) in &parts {
            for h in [1.0, 0.5, 0.25] {
                for o in places(3) {
                    let (volume, centroid, spread) = off(&make(o.map(|v| v * h)), h);
                    assert!(
                        volume.abs() < *bound && centroid < 10.0 * bound && spread < 10.0 * bound,
                        "{name} on {h} mm cells, at {o:?} of one: volume {volume:e}, centroid {centroid:e}, second moments {spread:e}"
                    );
                }
            }
        }
    }

    #[test]
    fn one_planes_part_is_the_polytopes() {
        let s = 0.125;
        let mut planes: Vec<[f64; 4]> = places(600)
            .chunks(2)
            .map(|p| {
                let n = v3::direction(p[0].map(|v| v - 0.5)).expect("a normal");
                [(p[1][0] - 0.5) * 2.0 * s, n[0], n[1], n[2]]
            })
            .collect();
        for i in 0..27 {
            let n = [i % 3, (i / 3) % 3, i / 9].map(|v| v as f64 - 1.0);
            if n == [0.0; 3] {
                continue;
            }
            let reach = 0.5 * s * (n[0].abs() + n[1].abs() + n[2].abs());
            planes.extend([-1.0, -0.5, 0.0, 0.5, 1.0, 1.5].map(|k| [k * reach, n[0], n[1], n[2]]));
        }
        for g in &planes {
            let (own, polytope) = (plane_part(g, None, s), planes_part(None, &[*g], s));
            let apart =
                (own.0 - polytope.0).abs().max(v3::norm(v3::sub(own.1, polytope.1)) / s).max((0..6).map(|k| (own.2[k] - polytope.2[k]).abs()).fold(0.0, f64::max) / (s * s));
            assert!(apart < 1e-12, "{g:?}: {own:?} against {polytope:?}");
        }
    }

    #[test]
    fn a_faces_bend_is_its_curvature() {
        let (s, r) = (0.125, 1.03);
        let read_at = |field: &dyn Fn(V3) -> (f64, V3), c: V3| -> Vec<[f64; 4]> {
            (0..16)
                .map(|q| {
                    let (v, n) = field(v3::add(c, read_offset(q, s)));
                    [v, n[0], n[1], n[2]]
                })
                .collect()
        };
        let ball = |x: V3| (v3::norm(x) - r, v3::direction(x).expect("off the centre"));
        let rod = |x: V3| ((x[1] * x[1] + x[2] * x[2]).sqrt() - r, v3::direction([0.0, x[1], x[2]]).expect("off the axis"));
        let out = v3::direction([0.3, -0.5, 0.81]).expect("a way out");
        for t in [0.03, -0.02] {
            let c = v3::scale(out, r + t);
            let own = |read: &[[f64; 4]], n: V3, t: f64| bend(&[t, n[0], n[1], n[2]], [0.0; 3], t, read, u16::MAX, s).expect("a bend");
            let b = own(&read_at(&ball, c), out, t);
            assert!((b.k[0] * r - 1.0).abs() < 0.01 && (b.k[1] * r - 1.0).abs() < 0.01 && b.k[2].abs() * r < 0.01, "a ball's, {t} out: {b:?}");
            assert!((b.ks - s / r).abs() < 0.01 * s / r && b.rough <= b.ks * b.ks && v3::norm(v3::add(b.touch, v3::scale(out, t))) < 1e-12, "a ball's, {t} out: {b:?}");
            let from = (c[1] * c[1] + c[2] * c[2]).sqrt();
            let (n, t) = (v3::direction([0.0, c[1], c[2]]).expect("off the axis"), from - r);
            let b = own(&read_at(&rod, c), n, t);
            let (mean, round) = (0.5 * (b.k[0] + b.k[1]), (0.25 * (b.k[0] - b.k[1]).powi(2) + b.k[2] * b.k[2]).sqrt());
            assert!(((mean + round) * r - 1.0).abs() < 0.01 && (mean - round).abs() * r < 0.01, "a rod's, {t} out: {b:?}");
        }
        let (angles, at) = ([0.5f64, 1.0, 2.0, 4.0, 6.0, 7.0, 8.0, 10.0, 15.0, 20.0, 30.0, 45.0, 60.0, 90.0], places(3 * 14 * 40));
        let mut corners = 0;
        for (k, o) in at.chunks(3).enumerate() {
            let turn = angles[k % angles.len()].to_radians();
            let first = v3::direction(o[0].map(|v| v - 0.5)).expect("a normal");
            let Some(about) = v3::direction(v3::cross(first, o[1].map(|v| v - 0.5))) else { continue };
            let second = v3::add(v3::scale(first, turn.cos()), v3::scale(v3::cross(about, first), turn.sin()));
            let (on, hollow) = (o[2].map(|v| (v - 0.5) * 0.8 * s), k % 2 == 1);
            let corner = |x: V3| {
                let (a, b) = (v3::dot(first, v3::sub(x, on)), v3::dot(second, v3::sub(x, on)));
                if (a >= b) != hollow { (a, first) } else { (b, second) }
            };
            let read = read_at(&corner, [0.0; 3]);
            if read.iter().all(|r| r[1..] == read[0][1..]) {
                continue;
            }
            corners += 1;
            let (value, n) = corner([0.0; 3]);
            let b = bend(&[value, n[0], n[1], n[2]], [0.0; 3], value, &read, u16::MAX, s);
            assert!(!b.is_some_and(|b| b.even()), "a corner of {} degrees, {first:?} and {second:?} through {on:?}: {b:?}", angles[k % angles.len()]);
        }
        assert!(corners > 400, "{corners} corners read");
        assert!(bend(&[0.0, 0.0, 0.0, 1.0], [0.0; 3], 0.0, &read_at(&ball, v3::scale(out, r)), 0b0101_0101, s).is_none());
    }

    #[test]
    fn junction_samples_whose_faces_do_not_fit_fall_back_to_one_plane() {
        let ctx = Ctx::new(0.0, Vec::new());
        let truth = |tape: &Tape, c: V3, s: f64| -> f64 {
            const N: usize = 6;
            let pts: Vec<V3> = (0..N * N * N)
                .map(|k| {
                    let i = [k % N, (k / N) % N, k / (N * N)];
                    std::array::from_fn(|a| c[a] + (((i[a] as f64 + 0.5) / N as f64) - 0.5) * s)
                })
                .collect();
            let mut v = Vec::new();
            eval_points(tape, &ctx, &pts, &mut v);
            v.iter().filter(|x| **x <= 0.0).count() as f64 / (N * N * N) as f64
        };
        let shift = [0.21, 0.07, 0.13];

        let mut f = Field::new();
        let p: [NodeId; 3] = std::array::from_fn(|k| f.less(f.x[k], shift[k]));
        let sp_r = f.length(&p);
        let sp_raw = f.less(sp_r, 1.1);
        let k1000 = f.g.constant(1000.0);
        let sp = f.g.mul(k1000, sp_raw);
        let bc = [1.2, 0.2, 0.1];
        let bx_faces: Vec<NodeId> = (0..3)
            .map(|k| {
                let d = f.less(p[k], bc[k]);
                f.within(d, 0.8)
            })
            .collect();
        let bx_raw = f.all(&bx_faces);
        let k3 = f.g.constant(3.0);
        let bx = f.g.mul(k3, bx_raw);
        let root = f.g.min(sp, bx);
        let tape = Tape::new(&f.g, root);
        let pt = [0.875, -0.625, 0.875];
        let got = occupied_parts(&tape, &ctx, &[pt], 1.0)[0].0;
        let t = truth(&tape, pt, 0.25);
        assert!((got - t).abs() < 0.2, "steep sphere+box junction: got {got}, truth {t}");

        let rot_coords = |f: &mut Field, extra_shift: V3| -> [NodeId; 3] {
            let (a, b) = (27f64.to_radians(), 13f64.to_radians());
            let (ca, sa, cb, sb) = (a.cos(), a.sin(), b.cos(), b.sin());
            let q: [NodeId; 3] = std::array::from_fn(|k| f.less(f.x[k], shift[k] + extra_shift[k]));
            let lin = |f: &mut Field, c0: f64, n0: NodeId, c1: f64, n1: NodeId| {
                let k0 = f.g.constant(c0);
                let k1 = f.g.constant(c1);
                let t0 = f.g.mul(k0, n0);
                let t1 = f.g.mul(k1, n1);
                f.g.add(t0, t1)
            };
            let r1 = [q[0], lin(f, cb, q[1], sb, q[2]), lin(f, -sb, q[1], cb, q[2])];
            [lin(f, ca, r1[0], sa, r1[1]), lin(f, -sa, r1[0], ca, r1[1]), r1[2]]
        };

        let mut f = Field::new();
        let u = rot_coords(&mut f, [0.0; 3]);
        let box_faces: Vec<NodeId> = (0..3).map(|k| f.within(u[k], 1.0)).collect();
        let bx = f.all(&box_faces);
        let u0m1 = f.less(u[0], 1.0);
        let sp_r = f.length(&[u0m1, u[1], u[2]]);
        let sp = f.less(sp_r, 0.6);
        let neg_sp = f.g.neg(sp);
        let pocket = f.g.max(bx, neg_sp);
        let cyl_r = f.length(&[u[1], u[2]]);
        let cyl_r = f.less(cyl_r, 0.25);
        let cyl_len = f.within(u0m1, 1.5);
        let pin = f.g.max(cyl_r, cyl_len);
        let root = f.g.min(pocket, pin);
        let tape = Tape::new(&f.g, root);
        let pts: Vec<V3> = (0..8 * 8 * 8).map(|k| [((k % 8) as f64 + 0.5) * 0.25, (((k / 8) % 8) as f64 - 3.5) * 0.25, ((k / 64) as f64 - 3.5) * 0.25]).collect();
        let got = occupied_parts(&tape, &ctx, &pts, 1.0);
        for (&pt, &(v, ..)) in pts.iter().zip(&got) {
            if v > 0.0 && v < 1.0 {
                let t = truth(&tape, pt, 0.25);
                assert!((v - t).abs() < 0.25, "pin-through-pocket at {pt:?}: got {v}, truth {t}");
            }
        }

        let mut f = Field::new();
        let u = rot_coords(&mut f, [0.0685, 0.1455, 0.2065]);
        let box_faces: Vec<NodeId> = (0..3).map(|k| f.within(u[k], 1.0)).collect();
        let bx = f.all(&box_faces);
        let sp_c = [f.less(u[0], 1.0), f.less(u[1], 1.0), f.less(u[2], 0.3)];
        let sp_r = f.length(&sp_c);
        let sp = f.less(sp_r, 0.7);
        let root = f.g.min(bx, sp);
        let tape = Tape::new(&f.g, root);
        let pts: Vec<V3> =
            (0..8 * 8 * 8).map(|k| [0.5 + ((k % 8) as f64 + 0.5) * 0.125, 0.5 + (((k / 8) % 8) as f64 + 0.5) * 0.125, 0.5 + ((k / 64) as f64 + 0.5) * 0.125]).collect();
        let got = occupied_parts(&tape, &ctx, &pts, 0.5);
        for (&pt, &(v, ..)) in pts.iter().zip(&got) {
            if v > 0.0 && v < 1.0 {
                let t = truth(&tape, pt, 0.125);
                assert!((v - t).abs() < 0.25, "ball-on-box-edge at {pt:?}: got {v}, truth {t}");
            }
        }
    }

    #[test]
    fn bent_from_rejects_impossible_off_diagonal_spread() {
        let s = 0.25;
        let cube = s * s * s;
        let v = 0.25 * cube;
        let flat = (v, [0.0; 3], [0.02 * v * s * s, 0.02 * v * s * s, 0.02 * v * s * s, 0.0, 0.0, 0.0]);
        let bad_bent = (0.01 * cube, [0.0; 3], [0.0, 0.0, 0.0, 0.05 * v * s * s, 0.0, 0.0]);
        let got = bent_from(flat, bad_bent, s);
        let [xx, yy, zz, xy, yz, xz] = got.2;
        assert!((got.0 - 0.26).abs() < 1e-12, "volume kept: {got:?}");
        assert!(xy * xy <= xx * yy && yz * yz <= yy * zz && xz * xz <= xx * zz, "valid correlation: {got:?}");
        assert!(xy.abs() < 1e-12, "fell back to flat spread: {got:?}");
    }

    #[test]
    fn flush_union_off_grid_is_solid_while_a_real_slit_stays_partial() {
        let ctx = Ctx::new(0.0, vec![]);
        for (angle, gap, want_solid) in [(0.0f64, 0.0, true), (25.0, 0.0, true), (0.0, 0.01, false), (25.0, 0.01, false)] {
            let mut f = Field::new();
            let (x, y, z) = (f.g.var(Var::X), f.g.var(Var::Y), f.g.var(Var::Z));
            let (c, s) = (angle.to_radians().cos(), angle.to_radians().sin());
            let (kc, ks) = (f.g.constant(c), f.g.constant(s));
            let (cx, sy) = (f.g.mul(kc, x), f.g.mul(ks, y));
            let (sx, cy) = (f.g.mul(ks, x), f.g.mul(kc, y));
            let u = [f.g.add(cx, sy), f.g.sub(cy, sx), z];
            let neg_u0 = f.g.neg(u[0]);
            let a_x = f.less(u[0], 0.0);
            let a_lo = f.less(neg_u0, 2.0);
            let b_x = f.less(neg_u0, -gap);
            let b_hi = f.less(u[0], 2.0 + gap);
            let yz = [f.within(u[1], 2.0), f.within(u[2], 2.0)];
            let left = f.all(&[a_x, a_lo, yz[0], yz[1]]);
            let right = f.all(&[b_x, b_hi, yz[0], yz[1]]);
            let root = f.g.min(left, right);
            let tape = Tape::new(&f.g, root);
            let got = occupied_parts(&tape, &ctx, &[[0.03, 0.0, 0.0]], 0.73);
            if want_solid {
                assert_eq!(got[0].0, 1.0, "angle={angle} gap={gap}: flush seam must be solid, got {}", got[0].0);
            } else {
                assert!(got[0].0 < 1.0, "angle={angle} gap={gap}: real slit must stay partial, got {}", got[0].0);
            }
        }
    }

    #[test]
    fn unit_plane_handles_extreme_scales_and_degenerate_gradients() {
        let base = [-0.25, 0.3, -0.4, 0.5];
        let (want_n, want_d) = unit_plane(&base).expect("unit scale plane");
        assert!(want_d > 0.0, "negative field value gives positive signed offset along normal");
        let (_, neg_d) = unit_plane(&[0.25, 0.3, -0.4, 0.5]).expect("outside plane");
        assert!((neg_d + want_d).abs() < 1e-15);
        let (_, zero_d) = unit_plane(&[0.0, 0.3, -0.4, 0.5]).expect("zero plane");
        assert_eq!(zero_d, 0.0);

        let want_c = occupied_centroid(&base, 0.25);
        for scale in [1e90, 1e-90, 1e160, 1e-160, 1e300, 1e-300] {
            let scaled = base.map(|v| v * scale);
            let (n, d) = unit_plane(&scaled).unwrap_or_else(|| panic!("scale {scale:e} failed"));
            assert!(n.iter().all(|v| v.is_finite()) && d.is_finite(), "scale {scale:e}: non-finite");
            assert!(v3::norm(v3::sub(n, want_n)) < 1e-14, "scale {scale:e}: {n:?} vs {want_n:?}");
            assert!((d - want_d).abs() < 1e-14, "scale {scale:e}: {d} vs {want_d}");
            let c = occupied_centroid(&scaled, 0.25);
            assert!(c.iter().all(|v| v.is_finite()) && v3::norm(v3::sub(c, want_c)) < 1e-14, "scale {scale:e}: centroid {c:?} vs {want_c:?}");
            if (1e-290..=1e290).contains(&scale) {
                let s = slope(&scaled);
                assert!(s.is_finite() && (s / scale - slope(&base)).abs() < 1e-14, "scale {scale:e}: slope {s:e}");
            }
        }

        for bad in [
            [0.0, 0.0, 0.0, 0.0],
            [-1.0, 0.0, 0.0, 0.0],
            [f64::NAN, 1.0, 0.0, 0.0],
            [f64::INFINITY, 1.0, 0.0, 0.0],
            [0.1, f64::NAN, 1.0, 0.0],
            [0.1, f64::INFINITY, 1.0, 0.0],
            [1e200, 1e-200, 0.0, 0.0],
        ] {
            assert!(unit_plane(&bad).is_none(), "expected None for {bad:?}");
        }

        let (hn, hd) = unit_plane(&[1.5e308, 0.5, 0.5, 0.5]).expect("finite offset without v/m overflow");
        let want_hd = -1.5e308 / 0.75f64.sqrt();
        assert!(hn.iter().all(|v| v.is_finite()) && hd.is_finite());
        assert!(((hd - want_hd) / want_hd).abs() < 1e-14, "got {hd:e} vs {want_hd:e}");
        let (_, pos_hd) = unit_plane(&[-1.5e308, 0.5, 0.5, 0.5]).expect("finite positive offset");
        assert!(((pos_hd + want_hd) / want_hd).abs() < 1e-14, "got {pos_hd:e} vs {:e}", -want_hd);
    }

    #[test]
    fn tangent_near_keeps_geometric_plane_at_overflowing_and_subnormal_slopes() {
        let ctx = Ctx::new(0.0, Vec::new());

        let mut f = Field::new();
        let xpy = f.g.add(f.x[0], f.x[1]);
        let k = f.g.constant(1.3e308);
        let root = f.g.mul(k, xpy);
        let tape = Tape::new(&f.g, root);
        let (share, g, near) = tangent_near(&tape, &ctx, &[[0.0, 0.0, 0.0]], 1.0);
        assert_eq!(near, vec![0]);
        assert!((share[0].0 - 0.5).abs() < 1e-12, "occupancy: {:?}", share[0]);
        assert!(share[0].1.iter().all(|v| v.is_finite()), "centroid: {:?}", share[0]);
        let (n, d) = unit_plane(&g[0]).expect("1.3e308 * (x + y) must keep valid plane");
        let inv_r2 = std::f64::consts::FRAC_1_SQRT_2;
        assert!(v3::norm(v3::sub(n, [inv_r2, inv_r2, 0.0])) < 1e-14, "normal: {n:?}");
        assert!(d.abs() < 1e-14, "offset: {d}");

        let build_plane = |scale: f64| {
            let mut f = Field::new();
            let c = f.g.constant(0.1);
            let xm = f.g.sub(f.x[0], c);
            let k = f.g.constant(scale);
            let root = f.g.mul(k, xm);
            Tape::new(&f.g, root)
        };
        let base = build_plane(1.0);
        let sub = build_plane(1e-315);
        let pts = [[0.0, 0.0, 0.0], [0.09, 0.0, 0.0]];
        let (base_share, base_g, base_near) = tangent_near(&base, &ctx, &pts, 1.0);
        let (sub_share, sub_g, sub_near) = tangent_near(&sub, &ctx, &pts, 1.0);
        assert_eq!(sub_near, base_near);
        assert_eq!(sub_near, vec![0, 1]);
        for i in 0..pts.len() {
            let (bn, bd) = unit_plane(&base_g[i]).unwrap();
            let (sn, sd) = unit_plane(&sub_g[i]).expect("subnormal plane must survive");
            assert!(v3::norm(v3::sub(sn, bn)) < 1e-14, "sample {i}: {sn:?} vs {bn:?}");
            assert!((sd - bd).abs() < 1e-6, "sample {i}: offset {sd} vs {bd}");
            assert!((sub_share[i].0 - base_share[i].0).abs() < 1e-5, "sample {i}: occ {} vs {}", sub_share[i].0, base_share[i].0);
        }
    }

    #[test]
    fn glued_gap_detects_real_gap_at_1e308_scale() {
        let ctx = Ctx::new(0.0, Vec::new());
        let build = |scale: f64| {
            let mut f = Field::new();
            let xpy = f.g.add(f.x[0], f.x[1]);
            let r2 = f.g.constant(std::f64::consts::FRAC_1_SQRT_2);
            let u = f.g.mul(r2, xpy);
            let neg_u = f.g.neg(u);
            let (l1, l2) = (f.less(u, -0.04), f.less(neg_u, 10.0));
            let left = f.g.max(l1, l2);
            let (r1, r2) = (f.less(neg_u, -0.04), f.less(u, 10.0));
            let right = f.g.max(r1, r2);
            let raw = f.g.min(left, right);
            let k = f.g.constant(scale);
            let root = f.g.mul(k, raw);
            Arc::new(Tape::new(&f.g, root))
        };
        let h = 4.0;
        let s = h / K as f64;
        let ctr = [0.0, 0.0, 0.0];
        let pts: Vec<V3> = (0..64).map(|k| [((k % 4) as f64 - 1.5) * s, (((k / 4) % 4) as f64 - 1.5) * s, ((k / 16) as f64 - 1.5) * s]).collect();
        let base = build(1.0);
        let base_occ = occupied_parts(&base, &ctx, &pts, h);
        let base_gap = glued_gap(&base, &base, &ctx, &pts, &base_occ, h, ctr).expect("unit-scale gap must be detected");

        let huge = build(1.5e308);
        let huge_occ = occupied_parts(&huge, &ctx, &pts, h);
        let sample_pt = pts.iter().zip(&huge_occ).find(|(_, o)| o.0 > 0.0 && o.0 < 1.0).map(|(p, _)| *p).expect("expected partial sample");
        let raw_g = crate::eval::eval_grads(&huge, &ctx, &[sample_pt])[0];
        assert!((s * (raw_g[1].abs() + raw_g[2].abs() + raw_g[3].abs())).is_infinite(), "expected raw width overflow for {raw_g:?}");
        let huge_gap = glued_gap(&huge, &huge, &ctx, &pts, &huge_occ, h, ctr).expect("1.5e308-scale gap must not be skipped");
        assert!((huge_gap.0 - base_gap.0).abs() < 1e-6, "gap width {} vs {}", huge_gap.0, base_gap.0);
        assert!(v3::norm(v3::sub(huge_gap.1, base_gap.1)) < 1e-6, "gap mid {:?} vs {:?}", huge_gap.1, base_gap.1);
    }

    #[test]
    fn extreme_field_scaling_matches_unit_scale_occupancy_and_tangents() {
        let ctx = Ctx::new(0.0, Vec::new());
        let h = 0.5;
        let s = h / K as f64;
        let pts: Vec<V3> = (0..64).map(|i| [1.0 + (i % 4) as f64 * s + 0.5 * s, 0.5 + ((i / 4) % 4) as f64 * s + 0.5 * s, 0.25 + (i / 16) as f64 * s + 0.5 * s]).collect();

        let build_box = |scale: f64| {
            let mut f = Field::new();
            let at = frame([0.3, -0.5, 0.81]);
            let faces: Vec<NodeId> = (0..3)
                .map(|k| {
                    let d = f.along(at[k], [0.8, 0.6, 0.4]);
                    f.within(d, [0.9, 0.7, 0.6][k])
                })
                .collect();
            let raw = f.all(&faces);
            let k = f.g.constant(scale);
            let root = f.g.mul(k, raw);
            Tape::new(&f.g, root)
        };
        let build_ball = |scale: f64| {
            let mut f = Field::new();
            let d: Vec<NodeId> = (0..3).map(|k| f.less(f.x[k], [0.7, 0.6, 0.35][k])).collect();
            let r = f.length(&d);
            let raw = f.less(r, 0.85);
            let k = f.g.constant(scale);
            let root = f.g.mul(k, raw);
            Tape::new(&f.g, root)
        };

        for (name, build) in [("turned box", build_box as fn(f64) -> Tape), ("ball", build_ball as fn(f64) -> Tape)] {
            let base_tape = build(1.0);
            let (base_parts, base_g) = occupied_parts_with_tangents(&base_tape, &ctx, &pts, h);
            assert_eq!(base_parts, occupied_parts(&base_tape, &ctx, &pts, h));
            assert_eq!(base_g, tangent_offsets(&base_tape, &ctx, &pts, h).1);
            assert!(base_parts.iter().any(|p| p.0 > 0.0 && p.0 < 1.0), "{name}: expected partial samples");

            for scale in [1e90, 1e-90, 1e160, 1e-160] {
                let tape = build(scale);
                let (parts, gs) = occupied_parts_with_tangents(&tape, &ctx, &pts, h);
                for (i, ((got, want), (g, wg))) in parts.iter().zip(&base_parts).zip(gs.iter().zip(&base_g)).enumerate() {
                    assert!(
                        got.0.is_finite() && got.1.iter().all(|v| v.is_finite()) && got.2.iter().all(|v| v.is_finite()),
                        "{name} scale {scale:e} sample {i}: non-finite {got:?}"
                    );
                    assert!(
                        (got.0 - want.0).abs() < 1e-11 && v3::norm(v3::sub(got.1, want.1)) < 1e-11 && (0..6).all(|k| (got.2[k] - want.2[k]).abs() < 1e-11),
                        "{name} scale {scale:e} sample {i}: {got:?} vs {want:?}"
                    );
                    if let Some((wn, wd)) = unit_plane(wg) {
                        let (gn, gd) = unit_plane(g).unwrap_or_else(|| panic!("{name} scale {scale:e} sample {i}: lost tangent plane"));
                        assert!(v3::norm(v3::sub(gn, wn)) < 1e-11 && (gd - wd).abs() < 1e-11, "{name} scale {scale:e} sample {i}: plane ({gn:?}, {gd}) vs ({wn:?}, {wd})");
                    }
                }
            }
        }
    }

    #[test]
    fn mixed_scale_branches_match_unit_scale_occupancy_and_region_faces() {
        let ctx = Ctx::new(0.0, Vec::new());
        let h = 1.0;
        let pts = [[0.0, 0.0, 0.0], [0.01, -0.01, 0.0], [-0.01, 0.01, 0.0], [-0.01, -0.01, 0.0], [0.01, 0.01, 0.0], [0.06249975, 0.09, 0.0], [-0.06250025, -0.09, 0.0]];

        let build_pair = |sx: f64, sy: f64, is_min: bool| -> Tape {
            let mut f = Field::new();
            let kx = f.g.constant(sx);
            let ky = f.g.constant(sy);
            let bx = f.g.mul(kx, f.x[0]);
            let by = f.g.mul(ky, f.x[1]);
            let root = if is_min { f.g.min(bx, by) } else { f.g.max(bx, by) };
            Tape::new(&f.g, root)
        };

        for (label, is_min) in [("max", false), ("min", true)] {
            let base = build_pair(1.0, 1.0, is_min);
            let mixed = build_pair(1e308, 1e-100, is_min);
            let (base_parts, _) = occupied_parts_with_tangents(&base, &ctx, &pts, h);
            let (mixed_parts, _) = occupied_parts_with_tangents(&mixed, &ctx, &pts, h);
            assert!(base_parts[0].0 > 0.2, "{label}: expected positive occupancy at origin, got {}", base_parts[0].0);
            for (i, (got, want)) in mixed_parts.iter().zip(&base_parts).enumerate() {
                assert!(
                    (got.0 - want.0).abs() < 1e-11 && v3::norm(v3::sub(got.1, want.1)) < 1e-11 && (0..6).all(|k| (got.2[k] - want.2[k]).abs() < 1e-11),
                    "{label} occupied_parts sample {i}: {got:?} vs {want:?}"
                );
            }

            let (base_share, base_faces) = region_faces(&base, &ctx, &pts, h, true, false);
            let (mixed_share, mixed_faces) = region_faces(&mixed, &ctx, &pts, h, true, false);
            for i in 0..pts.len() {
                assert!(
                    (mixed_share[i].0 - base_share[i].0).abs() < 1e-11 && v3::norm(v3::sub(mixed_share[i].1, base_share[i].1)) < 1e-11,
                    "{label} region_faces sample {i}: {:?} vs {:?}",
                    mixed_share[i],
                    base_share[i]
                );
                assert_eq!(mixed_faces[i].planes.len(), base_faces[i].planes.len(), "{label} sample {i}: plane count");
                assert_eq!(mixed_faces[i].any, base_faces[i].any, "{label} sample {i}: any flag");
                assert!(mixed_faces[i].planes.iter().all(|p| unit_plane(p).is_some()), "{label} sample {i}: zeroed plane {:?}", mixed_faces[i].planes);
            }
        }
    }

    #[test]
    fn sets_part_handles_more_than_32_outer_sets_without_shift_overflow() {
        let s = 1.0;
        let mut sets: Vec<(Vec<[f64; 4]>, bool)> = Vec::new();
        for k in 0..33 {
            let cut = 0.2 + 0.002 * k as f64;
            sets.push((vec![[cut, -1.0, 0.0, 0.0], [cut, 0.0, -1.0, 0.0]], false));
        }
        let (v, c, cov) = sets_part(Some(&[0.0, 0.0, 0.0, 1.0]), &sets, s);
        assert!(v.is_finite() && c.iter().all(|x| x.is_finite()) && cov.iter().all(|x| x.is_finite()));
        assert!(v < 0.49 && (v - 0.46875).abs() < 1e-12, "expected 8^3 grid share 0.46875 (< 0.49, not unclipped 0.5), got {v}");

        let single_sets: Vec<(Vec<[f64; 4]>, bool)> = (0..33).map(|k| (vec![[0.1 + 0.001 * k as f64, -1.0, 0.0, 0.0]], false)).collect();
        let (sv, _, _) = sets_part(None, &single_sets, s);
        assert!((sv - 0.6).abs() < 1e-12, "expected exact 0.6 share, got {sv}");
    }
}
