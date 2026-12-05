use crate::cells::Placed;
use crate::eval::{Ctx, eval_interval, eval_points};
use crate::hold;
use crate::octree::{Cell, Grid, root_for};
use crate::tape::Tape;
use crate::{RegionSel, Setup};
use ink_core::{V3, eval, interval, tape, v3};
use rayon::prelude::*;
use std::sync::Arc;

pub(crate) fn surface_facets(shape: &Arc<Tape>, ctx: &Ctx, lo: V3, hi: V3, h: f64) -> Vec<Facet> {
    let m = crate::mesh::mesh(shape, ctx, lo, hi, 0.5 * h);
    m.tris.iter().filter_map(|t| Facet::new(t.map(|i| m.verts[i as usize]), None, 0.5 * h)).collect()
}

#[derive(Default)]
pub(crate) struct KeptPiece {
    pub(crate) cells: Vec<[i64; 3]>,
    pub(crate) volume: f64,
}

pub(crate) fn enclosed_apart(shape: &Tape, ctx: &Ctx, grid: &Grid, a: &KeptPiece, b: &KeptPiece) -> bool {
    use std::collections::HashSet;
    let lo: [i64; 3] = std::array::from_fn(|d| a.cells.iter().chain(&b.cells).map(|i| i[d]).min().unwrap() - 1);
    let hi: [i64; 3] = std::array::from_fn(|d| a.cells.iter().chain(&b.cells).map(|i| i[d]).max().unwrap() + 1);
    let enclosed = |inside: &KeptPiece, outside: &KeptPiece| {
        let target: HashSet<_> = outside.cells.iter().copied().collect();
        let mut seen: HashSet<_> = inside.cells.iter().copied().collect();
        if !seen.is_disjoint(&target) {
            return false;
        }
        let mut todo = inside.cells.clone();
        while let Some(i) = todo.pop() {
            let bounds = grid.cell_box(Cell { i, size: 1 });
            for axis in 0..3 {
                for sign in [-1, 1] {
                    let mut j = i;
                    j[axis] += sign;
                    if seen.contains(&j) {
                        continue;
                    }
                    let mut face = bounds;
                    face[axis] = interval::I::point(if sign < 0 { bounds[axis].lo } else { bounds[axis].hi });
                    if eval_interval(shape, ctx, face, None).lo > 0.0 {
                        continue;
                    }
                    if target.contains(&j) || j[axis] < lo[axis] || j[axis] > hi[axis] {
                        return false;
                    }
                    seen.insert(j);
                    todo.push(j);
                }
            }
        }
        true
    };
    let (small, large) = if a.cells.len() <= b.cells.len() { (a, b) } else { (b, a) };
    enclosed(small, large) || enclosed(large, small)
}

pub(crate) fn lattice_surface(s: &Setup, ctx: &Ctx) -> Option<Vec<Facet>> {
    let step = s.pressure_grid;
    if (0..3).map(|a| ((s.hi[a] - s.lo[a]) / step).ceil() + 2.0).product::<f64>() > 400_000_000.0 {
        return None;
    }
    let lo = s.lo.map(|x| ((x / step).floor() - 1.0) * step);
    let hi = s.hi.map(|x| ((x / step).ceil() + 1.0) * step);
    let (grid, root) = root_for(lo, hi, step, 1);
    // A box touching both a face and an absolute value's kink can have a flat derivative bound:
    // subdivide to separate them; a plateau at zero never counts as proved material.
    fn filled(t: &Tape, ctx: &Ctx, bounds: [interval::I; 3], depth: u8) -> bool {
        if t.zeros_thin(&eval::eval_interval_grad_every(t, ctx, bounds)) {
            return true;
        }
        depth > 0
            && (0..8).all(|corner| {
                let child = std::array::from_fn(|a| {
                    let r = bounds[a];
                    let mid = (r.lo + r.hi) * 0.5;
                    if corner & (1 << a) == 0 { interval::I::new(r.lo, mid) } else { interval::I::new(mid, r.hi) }
                });
                filled(t, ctx, child, depth - 1)
            })
    }
    fn boundary(t: &Tape, ctx: &Ctx, grid: &Grid, cell: Cell, cells: &mut Vec<[i64; 3]>) -> Option<()> {
        let range = eval_interval(t, ctx, grid.cell_box(cell), None);
        if range.lo >= 0.0 || range.hi < 0.0 {
            return Some(());
        }
        if cell.size == 1 {
            if !(range.hi <= 0.0 && filled(t, ctx, grid.cell_box(cell), 2)) {
                return None;
            }
            cells.push(cell.i);
        } else {
            for child in cell.children() {
                boundary(t, ctx, grid, child, cells)?;
            }
        }
        Some(())
    }
    let mut cells = Vec::new();
    boundary(&s.shape, ctx, &grid, root, &mut cells)?;
    let spans = |low: f64, high: f64| {
        let first = (low / s.h).floor() as i64 + 1;
        let end = (high / s.h).ceil() as i64;
        let mut cuts = vec![low];
        cuts.extend((first..end).map(|i| i as f64 * s.h).filter(|x| *x > low && *x < high));
        cuts.push(high);
        cuts
    };
    let mut facets = Vec::new();
    for idx in cells {
        for axis in 0..3 {
            let (u, v) = ((axis + 1) % 3, (axis + 2) % 3);
            for sign in [-1, 1] {
                let mut neighbor = idx;
                neighbor[axis] += sign;
                if eval_interval(&s.shape, ctx, grid.cell_box(Cell { i: neighbor, size: 1 }), None).lo < 0.0 {
                    continue;
                }
                let mut corner = idx;
                corner[axis] += i64::from(sign > 0);
                let origin = grid.pos(corner);
                let mut opposite = corner;
                opposite[u] += 1;
                opposite[v] += 1;
                let end = grid.pos(opposite);
                let rows = spans(origin[u], end[u]);
                let cols = spans(origin[v], end[v]);
                let mut normal = [0.0; 3];
                normal[axis] = sign as f64;
                for row in rows.windows(2) {
                    for col in cols.windows(2) {
                        let corners = [(0, 0), (1, 0), (1, 1), (0, 1)].map(|(a, b)| {
                            let mut p = origin;
                            p[u] = row[a];
                            p[v] = col[b];
                            p
                        });
                        let mid = std::array::from_fn(|k| (corners[0][k] + corners[2][k]) * 0.5);
                        for j in 0..4 {
                            facets.extend(Facet::new([mid, corners[j], corners[(j + 1) % 4]], Some(normal), s.h.min(step)));
                        }
                    }
                }
            }
        }
    }
    Some(facets)
}

pub(crate) fn half_spaces(tape: &Tape, ctx: &Ctx, mid: V3, bounds: [interval::I; 3]) -> Option<Vec<[f64; 4]>> {
    use crate::graph::{BinOp, UnOp};
    use crate::tape::Op;

    let ssa = &tape.ssa;
    let over = eval::eval_interval_grad_every(tape, ctx, bounds);
    let constant = |i: usize| {
        let g = &over[i];
        (g.l == 0.0 && g.v.lo == g.v.hi && g.v.lo.is_finite()).then_some(g.v.lo)
    };
    // Terms are sign * instruction + offset <= 0; only split ops where that equals intersecting the terms.
    let mut pending = vec![(ssa.len() - 1, 1.0, 0.0)];
    let mut seen = Vec::new();
    let mut terms = Vec::new();
    while let Some(term @ (i, sign, offset)) = pending.pop() {
        if seen.contains(&term) {
            continue;
        }
        if seen.len() >= 2 * ssa.len() {
            return None;
        }
        seen.push(term);
        let ins = &ssa[i];
        let (a, b) = (ins.a as usize, ins.b as usize);
        match ins.op {
            Op::Tag(_) | Op::Lipschitz | Op::Real => pending.push((a, sign, offset)),
            // An air branch can lose everywhere in material even when its
            // field overlaps the other branch's interval in air.
            Op::Bin(BinOp::Min) if sign > 0.0 && offset == 0.0 && over[a].v.lo > 0.0 => pending.push((b, sign, offset)),
            Op::Bin(BinOp::Min) if sign > 0.0 && offset == 0.0 && over[b].v.lo > 0.0 => pending.push((a, sign, offset)),
            Op::Bin(BinOp::Mul) if offset == 0.0 && constant(a).is_some_and(|v| v > 0.0) => pending.push((b, sign, offset)),
            Op::Bin(BinOp::Mul) if offset == 0.0 && constant(b).is_some_and(|v| v > 0.0) => pending.push((a, sign, offset)),
            Op::Bin(BinOp::Max) if sign > 0.0 => pending.extend([(a, sign, offset), (b, sign, offset)]),
            Op::Bin(BinOp::Emax) if sign > 0.0 && offset >= 0.0 => pending.extend([(a, sign, offset), (b, sign, offset)]),
            Op::Un(UnOp::Abs) if sign > 0.0 && offset < 0.0 => pending.extend([(a, sign, offset), (a, -sign, offset)]),
            _ if constant(i).is_some_and(|v| sign * v + offset < 0.0) => {}
            _ if over[i].l.is_finite() && over[i].d.iter().all(|d| d.lo == d.hi && d.lo.is_finite()) => terms.push(term),
            Op::Bin(BinOp::Sub) if constant(b).is_some() => pending.push((a, sign, offset - sign * constant(b)?)),
            Op::Bin(BinOp::Add) if constant(b).is_some() => pending.push((a, sign, offset + sign * constant(b)?)),
            Op::Bin(BinOp::Add) if constant(a).is_some() => pending.push((b, sign, offset + sign * constant(a)?)),
            _ => return None,
        }
    }
    terms.sort_unstable_by_key(|t| t.0);
    let mut ids: Vec<usize> = terms.iter().map(|t| t.0).collect();
    ids.dedup();
    let grads = eval::eval_grads_at(tape, ctx, &[mid], &ids);
    let mut planes: Vec<[f64; 4]> = Vec::new();
    for (i, sign, offset) in terms {
        let [v, x, y, z] = grads[ids.binary_search(&i).ok()?][0];
        let len = v3::norm([x, y, z]);
        let plane = [(sign * v + offset) / len, sign * x / len, sign * y / len, sign * z / len];
        if !plane.iter().all(|v| v.is_finite()) {
            return None;
        }
        match planes.iter_mut().find(|p| p[1..] == plane[1..]) {
            Some(p) => p[0] = p[0].max(plane[0]),
            None => planes.push(plane),
        }
    }
    Some(planes)
}

pub(crate) fn polyhedral_surface(s: &Setup, ctx: &Ctx) -> Option<Vec<Facet>> {
    let mid = std::array::from_fn(|a| s.lo[a] + 0.5 * (s.hi[a] - s.lo[a]));
    let side = (0..3).map(|a| s.hi[a] - s.lo[a]).fold(0.0, f64::max) + 2.0 * s.h;
    if !side.is_finite() || (0..3).any(|a| mid[a] + s.h == mid[a]) {
        return None;
    }
    let bounds = mid.map(|x| interval::I::new(x - 0.5 * side, x + 0.5 * side));
    let planes = half_spaces(&s.shape, ctx, mid, bounds)?;
    let mut facets = Vec::new();
    for (i, plane) in planes.iter().enumerate() {
        let normal = [plane[1], plane[2], plane[3]];
        let mut face = hold::plane_piece(plane, side, &[], &|_, _| true);
        for clip in planes[..i].iter().chain(&planes[i + 1..]) {
            face = hold::clip(&face, clip, 0.0);
        }
        let mut todo = vec![face];
        while let Some(poly) = todo.pop() {
            if poly.len() < 3 {
                continue;
            }
            let limits: [(f64, f64); 3] = std::array::from_fn(|a| poly.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), p| (lo.min(p[a]), hi.max(p[a]))));
            let (axis, &(lo, hi)) = limits.iter().enumerate().max_by(|(_, a), (_, b)| (a.1 - a.0).total_cmp(&(b.1 - b.0)))?;
            if hi - lo > 0.5 * s.h {
                let at = lo + 0.5 * (hi - lo);
                todo.extend([-1.0, 1.0].map(|way| clip_poly(&poly, axis, at, way)));
            } else {
                facets.extend(polygon_facets(&poly, normal, 0.5 * s.h, |p| v3::add(mid, p)));
            }
        }
    }
    (!facets.is_empty()).then_some(facets)
}

fn polygon_facets<'a>(poly: &'a [V3], normal: V3, step: f64, point: impl Fn(V3) -> V3 + 'a) -> impl Iterator<Item = Facet> + 'a {
    (2..poly.len()).filter_map(move |k| Facet::new([poly[0], poly[k - 1], poly[k]].map(&point), Some(normal), step))
}

pub(crate) fn clip_facets(facets: &[Facet], mid: V3, planes: &[[f64; 4]], tie: f64) -> Vec<Facet> {
    facets
        .par_iter()
        .flat_map_iter(|f| {
            let corners = f.corners.map(|p| v3::sub(p, mid));
            if planes.iter().all(|p| corners.iter().all(|c| p[0] + v3::dot([p[1], p[2], p[3]], *c) <= tie)) {
                return vec![*f];
            }
            let mut poly = corners.to_vec();
            for p in planes {
                poly = hold::clip(&poly, p, tie);
                if poly.len() < 3 {
                    break;
                }
            }
            polygon_facets(&poly, f.normal, f.step, |p| v3::add(mid, p)).collect()
        })
        .collect()
}

#[derive(Clone, Copy)]
pub(crate) struct Facet {
    pub(crate) at: V3,
    pub(crate) normal: V3,
    pub(crate) area: f64,
    pub(crate) corners: [V3; 3],
    pub(crate) step: f64,
}

impl Facet {
    fn new([a, b, c]: [V3; 3], normal: Option<V3>, step: f64) -> Option<Facet> {
        let n = v3::normal([a, b, c]);
        let len = v3::norm(n);
        (len > 0.0).then(|| Facet { at: centroid(&[a, b, c]), normal: normal.unwrap_or(n.map(|x| x / len)), area: 0.5 * len, corners: [a, b, c], step })
    }

    pub(crate) fn clipped(&self, lo: V3, hi: V3) -> Vec<Facet> {
        let mut poly = self.corners.to_vec();
        for a in 0..3 {
            poly = clip_poly(&poly, a, lo[a], 1.0);
            poly = clip_poly(&poly, a, hi[a], -1.0);
        }
        polygon_facets(&poly, self.normal, self.step, std::convert::identity).collect()
    }

    pub(crate) fn axial(&self) -> f64 {
        self.area * self.normal.iter().map(|n| n.abs()).sum::<f64>()
    }

    pub(crate) fn reach(&self) -> [interval::I; 3] {
        std::array::from_fn(|a| {
            let xs = self.corners.map(|p| p[a]);
            interval::I::new(xs.into_iter().fold(f64::INFINITY, f64::min) - self.step, xs.into_iter().fold(f64::NEG_INFINITY, f64::max) + self.step)
        })
    }
}

/// Barycentric by cross products against the normal: `|u|^2 |v|^2 - (u.v)^2` cancels on skinny triangles.
pub(crate) fn carry_point(fc: &Facet, on: &[V3], x: V3) -> V3 {
    let [a, b, c] = fc.corners;
    let (u, v, w) = (v3::sub(b, a), v3::sub(c, a), v3::sub(x, a));
    let n = v3::cross(u, v);
    let len = v3::norm(n);
    if len == 0.0 || !len.is_finite() {
        return x;
    }
    let n_hat = n.map(|v| v / len);
    let p = v3::dot(v3::cross(w, v), n_hat) / len;
    let q = v3::dot(v3::cross(u, w), n_hat) / len;
    if !p.is_finite() || !q.is_finite() {
        return x;
    }
    std::array::from_fn(|k| on[0][k] + p * (on[1][k] - on[0][k]) + q * (on[2][k] - on[0][k]))
}

pub(crate) fn carrier<'a>(fc: &'a Facet, shape: &'a Tape, ctx: &'a Ctx, h: f64) -> impl Fn(V3) -> V3 + 'a {
    let on = std::cell::OnceCell::new();
    move |x| carry_point(fc, on.get_or_init(|| onto_face(shape, ctx, &fc.corners, fc.normal, fc.step.max(1e-9 * h))), x)
}

pub(crate) fn split_by_hold<T, H: Copy>(
    pieces: Vec<(T, H)>,
    needs: impl Fn(&H) -> bool,
    mut inside: impl FnMut(&T, H) -> H,
    cut: impl Fn(&T, &mut Vec<T>, &mut Vec<T>),
) -> Vec<(T, H)> {
    let mut next = Vec::with_capacity(pieces.len());
    for (piece, held) in pieces {
        if !needs(&held) {
            next.push((piece, held));
            continue;
        }
        let (mut within, mut without) = (Vec::new(), Vec::new());
        cut(&piece, &mut within, &mut without);
        next.extend(within.into_iter().map(|p| {
            let h = inside(&p, held);
            (p, h)
        }));
        next.extend(without.into_iter().map(|p| (p, held)));
    }
    next
}

pub(crate) const RIM: f64 = 0.866;

pub(crate) fn onto_surface(shape: &Tape, ctx: &Ctx, pts: &[V3], n: V3, reach: f64) -> Vec<V3> {
    let f0 = eval::eval_points_par(shape, ctx, pts);
    let (mut lo, mut hi): (Vec<f64>, Vec<f64>) = f0.iter().map(|v| if *v < 0.0 { (0.0, reach) } else { (-reach, 0.0) }).unzip();
    let at = |c: &V3, t: f64| -> V3 { v3::add(*c, v3::scale(n, t)) };
    let far: Vec<V3> = pts.iter().zip(&f0).map(|(c, v)| at(c, if *v < 0.0 { reach } else { -reach })).collect();
    let found: Vec<bool> = eval::eval_points_par(shape, ctx, &far).iter().zip(&f0).map(|(v, v0)| (*v < 0.0) != (*v0 < 0.0)).collect();
    for _ in 0..SURFACE_HALVINGS {
        if lo.iter().zip(&hi).all(|(a, b)| b - a <= 4.0 * f64::EPSILON * (1.0 + reach)) {
            break;
        }
        let mid: Vec<V3> = pts.iter().zip(lo.iter().zip(&hi)).map(|(c, (a, b))| at(c, 0.5 * (a + b))).collect();
        let fm = eval::eval_points_par(shape, ctx, &mid);
        for (k, v) in fm.iter().enumerate() {
            let m = 0.5 * (lo[k] + hi[k]);
            if (*v < 0.0) == (f0[k] < 0.0) {
                if f0[k] < 0.0 { lo[k] = m } else { hi[k] = m }
            } else if f0[k] < 0.0 {
                hi[k] = m
            } else {
                lo[k] = m
            }
        }
    }
    pts.iter().zip(lo.iter().zip(&hi)).zip(found).map(|((c, (a, b)), found)| if found { at(c, 0.5 * (a + b)) } else { *c }).collect()
}

pub(crate) fn onto_face(shape: &Tape, ctx: &Ctx, pts: &[V3], n: V3, reach: f64) -> Vec<V3> {
    let on = onto_surface(shape, ctx, pts, n, reach);
    let grads = eval::eval_grads(shape, ctx, &on);
    on.into_iter().zip(pts).zip(&grads).map(|((q, p), g)| if v3::direction([g[1], g[2], g[3]]).is_some_and(|g| v3::dot(g, n) >= RIM) { q } else { *p }).collect()
}

pub(crate) fn rim_pieces(f: &Facet, shape: &Tape, ctx: &Ctx, r: &RegionSel, h: f64) -> Vec<(V3, f64)> {
    let mut tris = vec![f.corners];
    for _ in 0..RIM_DEPTH {
        tris = tris.into_iter().flat_map(quarter).collect();
    }
    let area = f.area / tris.len() as f64;
    let centres: Vec<V3> = tris.iter().map(centroid).collect();
    let on = onto_surface(shape, ctx, &centres, f.normal, f.step.max(1e-9 * h));
    let held = r.holds_on_surface(ctx, &on, h);
    on.into_iter().zip(held).filter(|(_, held)| *held).map(|(p, _)| (p, area)).collect()
}

const RIM_DEPTH: u32 = 4;

pub(crate) fn face_strips(pts: &[Facet], whole: &[bool], shape: &Tape, ctx: &Ctx, r: Option<&RegionSel>, h: f64) -> Vec<Vec<Strip>> {
    use std::collections::HashMap;
    let step = pts.iter().map(|f| f.step).fold(0.0, f64::max).max(1e-9 * h);
    let key = |p: V3| -> [i64; 3] { p.map(|x| (x / step).floor() as i64) };
    let mut near: HashMap<[i64; 3], Vec<usize>> = HashMap::new();
    for (i, f) in pts.iter().enumerate() {
        let (a, b) = (
            key(std::array::from_fn(|k| f.corners.iter().map(|c| c[k]).fold(f64::INFINITY, f64::min))),
            key(std::array::from_fn(|k| f.corners.iter().map(|c| c[k]).fold(f64::NEG_INFINITY, f64::max))),
        );
        for x in a[0]..=b[0] {
            for y in a[1]..=b[1] {
                for z in a[2]..=b[2] {
                    near.entry([x, y, z]).or_default().push(i);
                }
            }
        }
    }
    let holds = |j: usize, n: V3, q: V3| -> bool {
        let f = &pts[j];
        if v3::dot(f.normal, n) < RIM || v3::dot(v3::sub(q, f.corners[0]), f.normal).abs() > 0.5 * f.step {
            return false;
        }
        let [a, b, c] = f.corners;
        let turn = v3::cross(v3::sub(b, a), v3::sub(c, a));
        let side = |p: V3, s: V3| v3::dot(v3::cross(v3::sub(s, p), v3::sub(q, p)), turn) / (v3::norm(v3::sub(s, p)) * v3::norm(turn)).max(f64::MIN_POSITIVE);
        let e = 1e-9 * f.step;
        side(a, b) >= -e && side(b, c) >= -e && side(c, a) >= -e
    };
    let (near, holds) = (&near, &holds);
    let ends: Vec<(usize, V3, V3, V3)> = (0..pts.len())
        .into_par_iter()
        .filter(|&i| whole[i])
        .flat_map_iter(|i| {
            let f = &pts[i];
            (0..3).filter_map(move |k| {
                let (a, b, c) = (f.corners[k], f.corners[(k + 1) % 3], f.corners[(k + 2) % 3]);
                let mut out = v3::direction(v3::cross(v3::sub(b, a), f.normal))?;
                if v3::dot(out, v3::sub(c, a)) > 0.0 {
                    out = v3::scale(out, -1.0);
                }
                let mid = v3::scale(v3::add(a, b), 0.5);
                let q = v3::add(mid, v3::scale(out, 1e-6 * f.step));
                let held = near.get(&key(q)).is_some_and(|js| js.iter().any(|&j| j != i && holds(j, f.normal, q)));
                (!held).then_some((i, a, b, out))
            })
        })
        .collect();
    let mut strips = vec![Vec::new(); pts.len()];
    if ends.is_empty() {
        return strips;
    }
    let at: Vec<(V3, V3, V3, f64)> = ends.iter().flat_map(|&(i, a, b, out)| [a, v3::scale(v3::add(a, b), 0.5), b].map(|p| (p, out, pts[i].normal, pts[i].step))).collect();
    let reach = face_reach(&at, shape, ctx, r, h);
    for (e, &(i, a, b, out)) in ends.iter().enumerate() {
        let strip = Strip { a, b, out, reach: [reach[3 * e], reach[3 * e + 1], reach[3 * e + 2]] };
        if strip.area() != 0.0 {
            strips[i].push(strip);
        }
    }
    strips
}

#[derive(Clone, Copy)]
pub(crate) struct Strip {
    a: V3,
    b: V3,
    out: V3,
    reach: [f64; 3],
}

impl Strip {
    /// Simpson's rule over the reach at the edge's ends and middle: exact for a parabola.
    pub(crate) fn area(&self) -> f64 {
        let [s0, sm, s1] = self.reach;
        v3::norm(v3::sub(self.b, self.a)) * (s0 + 4.0 * sm + s1) / 6.0
    }

    pub(crate) fn at(&self) -> V3 {
        self.across(0.5)
    }

    fn along(&self, u: f64) -> (V3, f64) {
        let [s0, sm, s1] = self.reach;
        (std::array::from_fn(|k| self.a[k] + u * (self.b[k] - self.a[k])), s0 * (1.0 - u) * (1.0 - 2.0 * u) + 4.0 * sm * u * (1.0 - u) + s1 * u * (2.0 * u - 1.0))
    }

    fn across(&self, u: f64) -> V3 {
        let (p, reach) = self.along(u);
        v3::add(p, v3::scale(self.out, 0.5 * reach))
    }

    fn span(&self, u0: f64, u1: f64) -> Strip {
        let ((a, r0), (b, r1)) = (self.along(u0), self.along(u1));
        Strip { a, b, out: self.out, reach: [r0, self.along(0.5 * (u0 + u1)).1, r1] }
    }

    pub(crate) fn cut(&self, field: &dyn Fn(V3) -> f64, within: &mut Vec<Strip>, without: &mut Vec<Strip>) {
        let v: Vec<f64> = (0..=STRIP_SPANS).map(|k| field(self.across(k as f64 / STRIP_SPANS as f64))).collect();
        let mut cuts = vec![0.0];
        for k in 0..STRIP_SPANS {
            if (v[k] <= 0.0) != (v[k + 1] <= 0.0) {
                let (mut lo, mut hi) = (k as f64 / STRIP_SPANS as f64, (k + 1) as f64 / STRIP_SPANS as f64);
                let inside_lo = v[k] <= 0.0;
                for _ in 0..SURFACE_HALVINGS {
                    let mid = 0.5 * (lo + hi);
                    if !(mid > lo && mid < hi) {
                        break;
                    }
                    if (field(self.across(mid)) <= 0.0) == inside_lo { lo = mid } else { hi = mid }
                }
                cuts.push(0.5 * (lo + hi));
            }
        }
        cuts.push(1.0);
        if cuts.len() == 2 {
            if v[0] <= 0.0 {
                within.push(*self)
            } else {
                without.push(*self)
            }
            return;
        }
        for w in cuts.windows(2).filter(|w| w[1] > w[0]) {
            let part = self.span(w[0], w[1]);
            if field(part.at()) <= 0.0 { within.push(part) } else { without.push(part) }
        }
    }
}

const STRIP_SPANS: usize = 8;

fn face_reach(at: &[(V3, V3, V3, f64)], shape: &Tape, ctx: &Ctx, r: Option<&RegionSel>, h: f64) -> Vec<f64> {
    let on_face = |ts: &[f64]| -> Vec<bool> {
        let q: Vec<V3> = at.iter().zip(ts).map(|((p, out, _, _), t)| v3::add(*p, v3::scale(*out, *t))).collect();
        let (lo, hi): (Vec<V3>, Vec<V3>) = q.iter().zip(at).map(|(q, (_, _, n, s))| (v3::sub(*q, v3::scale(*n, *s)), v3::add(*q, v3::scale(*n, *s)))).unzip();
        let (flo, fhi) = (eval::eval_points_par(shape, ctx, &lo), eval::eval_points_par(shape, ctx, &hi));
        let found: Vec<bool> = flo.iter().zip(&fhi).map(|(a, b)| *a <= 0.0 && *b > 0.0).collect();
        let (mut a, mut b): (Vec<f64>, Vec<f64>) = at.iter().map(|(_, _, _, s)| (-s, *s)).unzip();
        let between =
            |a: &[f64], b: &[f64]| -> Vec<V3> { q.iter().zip(at).zip(a.iter().zip(b)).map(|((q, (_, _, n, _)), (a, b))| v3::add(*q, v3::scale(*n, 0.5 * (a + b)))).collect() };
        for _ in 0..SURFACE_HALVINGS {
            for (k, v) in eval::eval_points_par(shape, ctx, &between(&a, &b)).into_iter().enumerate() {
                let m = 0.5 * (a[k] + b[k]);
                if v <= 0.0 { a[k] = m } else { b[k] = m }
            }
        }
        let on = between(&a, &b);
        let grads = eval::eval_grads(shape, ctx, &on);
        let held = r.map_or_else(|| vec![true; on.len()], |r| r.holds_on_surface(ctx, &on, h));
        (0..at.len()).map(|k| found[k] && held[k] && v3::direction([grads[k][1], grads[k][2], grads[k][3]]).is_some_and(|g| v3::dot(g, at[k].2) >= RIM)).collect()
    };
    let start = on_face(&vec![0.0; at.len()]);
    let far: Vec<f64> = at.iter().zip(&start).map(|((_, _, _, s), on)| if *on { *s } else { -s }).collect();
    let ends = on_face(&far);
    let (mut a, mut b): (Vec<f64>, Vec<f64>) = (vec![0.0; at.len()], far.clone());
    for _ in 0..SURFACE_HALVINGS {
        let mid: Vec<f64> = a.iter().zip(&b).map(|(a, b)| 0.5 * (a + b)).collect();
        for (k, on) in on_face(&mid).into_iter().enumerate() {
            if on == start[k] { a[k] = mid[k] } else { b[k] = mid[k] }
        }
    }
    (0..at.len()).map(|k| if ends[k] == start[k] { 0.0 } else { 0.5 * (a[k] + b[k]) }).collect()
}

pub(crate) const ON_SURFACE: f64 = 1.0 / 3.0;

/// Dunavant's degree-4 triangle rule: exact for a trilinear shape function times an affine pressure.
pub(crate) fn six_points(f: &Facet) -> impl Iterator<Item = (V3, f64)> + '_ {
    [(0.108103018168070, 0.223381589678011), (0.816847572980459, 0.109951743655322)].into_iter().flat_map(move |(corner, weight)| {
        (0..3).map(move |j| (std::array::from_fn(|a| corner * f.corners[j][a] + 0.5 * (1.0 - corner) * (f.corners[(j + 1) % 3][a] + f.corners[(j + 2) % 3][a])), weight * f.area))
    })
}

/// Cuts at exact shared plane coordinates, so a flat face on a cell plane is never lost to 1-ULP rounding.
pub(crate) fn facet_in_cells(f: &Facet, origin: V3, h: f64, leaf: &dyn Fn(V3) -> Option<f64>) -> Vec<Facet> {
    let (mut out, mut todo) = (Vec::new(), vec![(*f, h)]);
    while let Some((piece, size)) = todo.pop() {
        let spans: [Vec<f64>; 3] = std::array::from_fn(|a| {
            let min_a = piece.corners.iter().map(|p| p[a]).fold(f64::INFINITY, f64::min);
            let max_a = piece.corners.iter().map(|p| p[a]).fold(f64::NEG_INFINITY, f64::max);
            let i0 = ((min_a - origin[a]) / size).floor() as i64;
            let i1 = ((max_a - origin[a]) / size).floor() as i64;
            let mut cuts = vec![min_a - size];
            for k in (i0 - 1)..=(i1 + 1) {
                let c = origin[a] + k as f64 * size;
                if c > min_a && c < max_a {
                    cuts.push(c);
                }
            }
            cuts.push(max_a + size);
            cuts
        });
        for x in spans[0].windows(2) {
            for y in spans[1].windows(2) {
                for z in spans[2].windows(2) {
                    for part in piece.clipped([x[0], y[0], z[0]], [x[1], y[1], z[1]]) {
                        match leaf(part.at) {
                            Some(side) if side < 0.75 * size => todo.push((part, side)),
                            _ => out.push(part),
                        }
                    }
                }
            }
        }
    }
    out
}

pub(crate) fn facet_cut(f: &Facet, field: &dyn Fn(V3) -> f64, range: Option<&dyn Fn([V3; 3]) -> interval::I>, depth: u8, within: &mut Vec<Facet>, without: &mut Vec<Facet>) {
    if let Some(range) = range {
        let iv = range(f.corners);
        if iv.lo <= iv.hi {
            if iv.hi <= 0.0 {
                within.push(*f);
                return;
            }
            if iv.lo > 0.0 {
                without.push(*f);
                return;
            }
        }
    }
    let v = f.corners.map(field);
    let vc = field(f.at);
    let parts = quarter(f.corners);
    let vm = parts[3].map(field);
    let finite = v.iter().chain(vm.iter()).chain(std::iter::once(&vc)).all(|x| x.is_finite());
    let max_abs = v.iter().chain(vm.iter()).chain(std::iter::once(&vc)).fold(0.0f64, |m, x| m.max(x.abs()));
    let affine = if !finite {
        false
    } else if max_abs == 0.0 {
        true
    } else {
        let nv = v.map(|x| x / max_abs);
        let nvc = vc / max_abs;
        let nvm = vm.map(|x| x / max_abs);
        (nvc - (nv[0] + nv[1] + nv[2]) / 3.0).abs() <= 1e-9 && (0..3).all(|k| (nvm[k] - 0.5 * (nv[k] + nv[(k + 1) % 3])).abs() <= 1e-9)
    };
    let same_sign = (v[0] <= 0.0) == (v[1] <= 0.0) && (v[1] <= 0.0) == (v[2] <= 0.0);
    if (!affine || (same_sign && range.is_some())) && depth > 0 {
        for corners in parts {
            if let Some(part) = Facet::new(corners, Some(f.normal), f.step) {
                facet_cut(&part, field, range, depth - 1, within, without);
            }
        }
        return;
    }
    let zero = |a: V3, b: V3, va: f64, vb: f64| -> V3 {
        let along = |s: f64| -> V3 { std::array::from_fn(|i| a[i] + s * (b[i] - a[i])) };
        if affine {
            let scale = va.abs().max(vb.abs());
            if scale > 0.0 && scale.is_finite() {
                let (na, nb) = (va / scale, vb / scale);
                return along((na / (na - nb)).clamp(0.0, 1.0));
            }
        }
        let (mut lo, mut hi) = if va <= 0.0 { (0.0, 1.0) } else { (1.0, 0.0) };
        for _ in 0..50 {
            let mid = 0.5 * (lo + hi);
            if field(along(mid)) <= 0.0 { lo = mid } else { hi = mid }
        }
        along(0.5 * (lo + hi))
    };
    let crossings: [Option<V3>; 3] = std::array::from_fn(|k| ((v[k] <= 0.0) != (v[(k + 1) % 3] <= 0.0)).then(|| zero(f.corners[k], f.corners[(k + 1) % 3], v[k], v[(k + 1) % 3])));
    for (keep, out) in [(true, within), (false, without)] {
        let mut poly: Vec<V3> = Vec::new();
        for k in 0..3 {
            if (v[k] <= 0.0) == keep {
                poly.push(f.corners[k]);
            }
            poly.extend(crossings[k]);
        }
        out.extend(polygon_facets(&poly, f.normal, f.step, std::convert::identity));
    }
}

pub(crate) fn facet_cut_tape(f: &Facet, rt: &Tape, ctx: &Ctx, carried: &dyn Fn(V3) -> V3, depth: u8, within: &mut Vec<Facet>, without: &mut Vec<Facet>) {
    let on = |x: V3| eval::eval_point(rt, ctx, carried(x));
    let range = |corners: [V3; 3]| {
        let cs = corners.map(carried);
        let b: [interval::I; 3] = std::array::from_fn(|a| interval::I::new(cs[0][a].min(cs[1][a]).min(cs[2][a]), cs[0][a].max(cs[1][a]).max(cs[2][a])));
        eval_interval(rt, ctx, b, None)
    };
    facet_cut(f, &on, Some(&range), depth, within, without);
}

pub(crate) const CUT_DEPTH: u8 = 3;

pub(crate) fn integrate_pressure(pt: &Tape, ctx: &Ctx, facet: &Facet, tolerance: f64, subdivide: bool, samples: &mut Vec<(V3, f64, f64)>) -> bool {
    // Error bound: each derivative's range times the span. Half the allowance scales with area, half is
    // shared among MAX_VISITS leaves so a vanishing sliver at a kink need not resolve its derivative.
    const MAX_VISITS: usize = 256;
    let mut todo = vec![facet.corners.to_vec()];
    let mut choices = vec![tape::BOTH; pt.len()];
    let mut visits = 0;
    while let Some(poly) = todo.pop() {
        visits += 1;
        if visits > MAX_VISITS {
            return false;
        }
        let triangles: Vec<_> = polygon_facets(&poly, facet.normal, facet.step, std::convert::identity).collect();
        let area: f64 = triangles.iter().map(|p| p.area).sum();
        if area == 0.0 {
            continue;
        }
        let allowed = 0.5 * tolerance * (1.0 + facet.area / (area * MAX_VISITS as f64));
        let bounds = std::array::from_fn(|a| {
            let x = poly.iter().map(|p| p[a]);
            interval::I::new(x.clone().fold(f64::INFINITY, f64::min), x.fold(f64::NEG_INFINITY, f64::max))
        });
        let p = eval_interval(pt, ctx, bounds, Some(&mut choices));
        let mut error = p.hi - p.lo;
        let mut blur = bounds.map(|r| r.hi - r.lo);
        if error > allowed && pt.continuous(pt.len() - 1, &choices) {
            let d = eval::eval_interval_grad(pt, ctx, bounds).d;
            blur = std::array::from_fn(|a| if blur[a] == 0.0 { 0.0 } else { blur[a] * (d[a].hi - d[a].lo) });
            error = error.min(2.0 * blur.iter().sum::<f64>());
        }
        if error <= allowed {
            samples.extend(triangles.iter().flat_map(six_points).map(|(point, area)| (point, eval::eval_point(pt, ctx, point), area)));
        } else {
            if !subdivide {
                return false;
            }
            let a = (0..3).max_by(|&a, &b| blur[a].total_cmp(&blur[b])).unwrap();
            let mid = (bounds[a].lo + bounds[a].hi) * 0.5;
            if !(mid > bounds[a].lo && mid < bounds[a].hi) {
                return false;
            }
            for side in [-1.0, 1.0] {
                let part = clip_poly(&poly, a, mid, side);
                if part.len() >= 3 {
                    todo.push(part);
                }
            }
        }
    }
    true
}

/// Sutherland-Hodgman.
fn clip_poly(poly: &[V3], axis: usize, at: f64, way: f64) -> Vec<V3> {
    let mut out = Vec::with_capacity(poly.len() + 1);
    for (k, p) in poly.iter().enumerate() {
        let q = poly[(k + 1) % poly.len()];
        let (dp, dq) = (way * (p[axis] - at), way * (q[axis] - at));
        if dp >= 0.0 {
            out.push(*p);
        }
        if (dp >= 0.0) != (dq >= 0.0) {
            let t = dp / (dp - dq);
            out.push(std::array::from_fn(|a| p[a] + t * (q[a] - p[a])));
        }
    }
    out
}

pub(crate) fn split_cells<T: Placed>(cells: &[T], dims: [i64; 3]) -> Vec<([i64; 3], u8)> {
    let mut split: Vec<([i64; 3], u8)> = cells
        .iter()
        .filter(|c| c.level() > 0)
        .flat_map(|c| {
            let (i, l) = (c.idx(), c.level());
            (0..27).map(move |d| ([i[0] + d % 3 - 1, i[1] + d / 3 % 3 - 1, i[2] + d / 9 - 1], l))
        })
        .filter(|c| (0..3).all(|a| (0..dims[a]).contains(&c.0[a])))
        .collect();
    finest(&mut split);
    split
}

fn finest(v: &mut Vec<([i64; 3], u8)>) {
    v.sort_unstable();
    v.reverse();
    v.dedup_by_key(|c| c.0);
    v.reverse();
}

pub(crate) fn part_surface(shape: &Arc<Tape>, ctx: &Ctx, grid: &Grid, lo: V3, hi: V3, split: &[([i64; 3], u8)]) -> Vec<Facet> {
    let h = grid.h;
    let index = |p: V3| -> [i64; 3] { std::array::from_fn(|a| ((p[a] - grid.origin[a]) / h).floor() as i64) };
    // A facet belongs to the cell holding the material just under its centroid, so one on a cell face is one cell's.
    let owner = |f: &Facet| index(std::array::from_fn(|a| f.at[a] - 1e-6 * h * f.normal[a]));
    let is_split = |i: [i64; 3]| split.binary_search_by(|c| c.0.cmp(&i)).is_ok();
    let pieces = |f: &Facet, keep: &dyn Fn([i64; 3]) -> bool| -> Vec<Facet> {
        let a = index(std::array::from_fn(|k| f.corners.iter().fold(f64::INFINITY, |m, p| m.min(p[k])) - 1e-6 * h));
        let b = index(std::array::from_fn(|k| f.corners.iter().fold(f64::NEG_INFINITY, |m, p| m.max(p[k])) + 1e-6 * h));
        let cells: Vec<[i64; 3]> = (a[0]..=b[0]).flat_map(|x| (a[1]..=b[1]).flat_map(move |y| (a[2]..=b[2]).map(move |z| [x, y, z]))).collect();
        if cells.iter().all(|&i| keep(i)) {
            return vec![*f];
        }
        cells
            .into_iter()
            .filter(|&i| keep(i))
            .flat_map(|i| {
                let (lo, hi) = grid.cell_bounds(Cell { i, size: 1 });
                f.clipped(lo, hi).into_iter().filter(move |p| owner(p) == i)
            })
            .collect()
    };
    let base = surface_facets(shape, ctx, lo, hi, h);
    let mut out: Vec<Facet> = base.par_iter().flat_map_iter(|f| pieces(f, &|i| !is_split(i))).collect();
    let mut blocks: Vec<([i64; 3], [i64; 3], u8)> = split.iter().map(|&(i, l)| (i.map(|x| x.div_euclid(SPLIT_BLOCK)), i, l)).collect();
    blocks.sort_unstable();
    let blocks: Vec<&[([i64; 3], [i64; 3], u8)]> = blocks.chunk_by(|a, b| a.0 == b.0).collect();
    out.par_extend(blocks.par_iter().flat_map_iter(|cells| {
        let level = cells.iter().map(|c| c.2).max().unwrap_or(0);
        let step = h / f64::from(1u32 << level);
        let lo: V3 = std::array::from_fn(|a| cells.iter().map(|c| grid.pos(c.1)[a]).fold(f64::INFINITY, f64::min) - step);
        let hi: V3 = std::array::from_fn(|a| cells.iter().map(|c| grid.pos(c.1)[a] + h).fold(f64::NEG_INFINITY, f64::max) + step);
        let ours = |i: [i64; 3]| cells.binary_search_by(|c| c.1.cmp(&i)).is_ok();
        surface_facets(shape, ctx, lo, hi, step).iter().flat_map(|f| pieces(f, &ours)).collect::<Vec<Facet>>()
    }));
    out
}

pub(crate) const SPLIT_BLOCK: i64 = 4;

const RIM_LINES: usize = 16;

#[derive(Clone, Copy, Default)]
pub(crate) struct Patch {
    pub(crate) lines: f64,
    pub(crate) var: f64,
    pub(crate) rim: f64,
}

/// Cauchy-Crofton: each line crossing counts as the line's cross-section.
#[allow(clippy::too_many_arguments)]
pub(crate) fn surface_measure<T: Placed>(
    shape: &Tape,
    ctx: &Ctx,
    grid: &Grid,
    dims: [i64; 3],
    cells: &[T],
    split: &[([i64; 3], u8)],
    region: &RegionSel,
    mesh_lo: V3,
) -> Vec<([i64; 3], Patch)> {
    let h = grid.h;
    let boxed = |i: [i64; 3], n: i64| -> [interval::I; 3] {
        let (lo, hi) = (grid.pos(i.map(|x| x - n)), grid.pos(i.map(|x| x + 1 + n)));
        std::array::from_fn(|a| interval::I::new(lo[a], hi[a]))
    };
    let meets = |b: [interval::I; 3]| {
        let f = eval_interval(shape, ctx, b, None);
        f.lo <= 0.0 && f.hi >= 0.0 && region.may_touch(ctx, b)
    };
    let mut block_level: Vec<([i64; 3], u8)> = split.iter().map(|&(i, l)| (i.map(|x| x.div_euclid(SPLIT_BLOCK)), l)).collect();
    finest(&mut block_level);
    let level_of = |i: [i64; 3]| -> u8 {
        if split.binary_search_by(|c| c.0.cmp(&i)).is_err() {
            return 0;
        }
        let b = i.map(|x| x.div_euclid(SPLIT_BLOCK));
        block_level.binary_search_by(|c| c.0.cmp(&b)).map_or(0, |k| block_level[k].1)
    };
    let field = match region {
        RegionSel::Field(t) => Some(t),
        RegionSel::Face { .. } => None,
    };
    let mut held: Vec<[i64; 3]> = cells.iter().map(|c| c.idx()).collect();
    held.sort_unstable();
    held.dedup();
    let mut near: Vec<[i64; 3]> = held
        .into_par_iter()
        .filter(|&i| meets(boxed(i, 1)))
        .flat_map_iter(|i| (0..27).map(move |d| [i[0] + d % 3 - 1, i[1] + d / 3 % 3 - 1, i[2] + d / 9 - 1]))
        .filter(|i| (0..3).all(|a| (0..dims[a]).contains(&i[a])))
        .collect();
    near.par_sort_unstable();
    near.dedup();
    let mut per: Vec<([i64; 3], Patch)> = near
        .into_par_iter()
        .filter(|&i| meets(boxed(i, 0)))
        .map(|i| {
            let level = level_of(i);
            let n = 2usize << level;
            let s = h / n as f64;
            let (lo, hi) = (grid.pos(i), grid.pos(i.map(|x| x + 1)));
            let o = if level == 0 { mesh_lo } else { grid.origin };
            let first: [i64; 3] = std::array::from_fn(|a| ((lo[a] - o[a]) / s - 1.5).floor() as i64);
            let count: [usize; 3] = std::array::from_fn(|a| (((hi[a] - o[a]) / s + 0.5).ceil() as i64 - first[a] + 1) as usize);
            let mut pts: Vec<(V3, usize)> = Vec::new();
            let mut runs: Vec<std::ops::Range<usize>> = Vec::new();
            for axis in 0..3 {
                let (b, d) = ((axis + 1) % 3, (axis + 2) % 3);
                for j in 0..n {
                    for k in 0..n {
                        let start = pts.len();
                        for t in 0..count[axis] {
                            let mut p = lo;
                            p[axis] = o[axis] + (first[axis] as f64 + t as f64 + 0.5) * s;
                            p[b] += (j as f64 + 0.5) * s;
                            p[d] += (k as f64 + 0.5) * s;
                            pts.push((p, axis));
                        }
                        runs.push(start..pts.len());
                    }
                }
            }
            let at: Vec<V3> = pts.iter().map(|p| p.0).collect();
            let mut f = Vec::new();
            eval_points(shape, ctx, &at, &mut f);
            let mut segs: Vec<(V3, f64, V3, f64, usize)> = Vec::new();
            for r in &runs {
                for t in r.start..r.end - 1 {
                    let (fa, fb) = (f[t], f[t + 1]);
                    if fa.is_finite() && fb.is_finite() && (fa < 0.0) != (fb < 0.0) {
                        segs.push(if fa < 0.0 { (at[t], fa, at[t + 1], fb, pts[t].1) } else { (at[t + 1], fb, at[t], fa, pts[t].1) });
                    }
                }
            }
            let inside_box = |p: V3| (0..3).all(|a| p[a] >= lo[a] && p[a] < hi[a]);
            let zeros = crossings(shape, ctx, &segs);
            let under = |k: usize, z: V3| -> V3 {
                let (a, axis) = (segs[k].0, segs[k].4);
                let mut q = z;
                q[axis] += 1e-6 * h * (a[axis] - z[axis]).signum();
                q
            };
            let mut patch = Patch::default();
            let mine: Vec<(usize, V3)> = zeros.iter().enumerate().filter(|(k, z)| inside_box(under(*k, **z))).map(|(k, z)| (k, *z)).collect();
            if mine.is_empty() {
                return (i.map(|x| x.div_euclid(SPLIT_BLOCK)), patch);
            }
            let w = s * s;
            let at: Vec<V3> = mine.iter().map(|m| m.1).collect();
            let inside = region.holds_on_surface(ctx, &at, h);
            let rims: Vec<(usize, usize)> = match field {
                Some(t) => {
                    let g = eval::eval_grads(t, ctx, &at);
                    let sn = eval::eval_grads(shape, ctx, &at);
                    let edges: Vec<V3> = mine
                        .iter()
                        .flat_map(|&(k, z)| {
                            let axis = segs[k].4;
                            [(axis + 1) % 3, (axis + 2) % 3].into_iter().flat_map(move |c| {
                                [-0.5, 0.5].map(|u| {
                                    let mut p = z;
                                    p[c] += u * s;
                                    p
                                })
                            })
                        })
                        .collect();
                    let at_edges = region.holds_on_surface(ctx, &edges, h);
                    mine.iter()
                        .zip(g.iter().zip(&sn))
                        .zip(at_edges.chunks(4).zip(&inside))
                        .filter_map(|((&(k, _), (g, sn)), (e, &centre))| {
                            let axis = segs[k].4;
                            let (b, d) = ((axis + 1) % 3, (axis + 2) % 3);
                            let n = v3::direction([sn[1], sn[2], sn[3]]).unwrap_or([0.0; 3]);
                            let gn = g[1] * n[0] + g[2] * n[1] + g[3] * n[2];
                            let gt: V3 = std::array::from_fn(|a| g[1 + a] - gn * n[a]);
                            let reach = 0.5 * s * (gt[b].abs() + gt[d].abs() + gt[axis].abs()) / n[axis].abs().max(0.2);
                            let differ = [e[0..2].iter().filter(|x| **x != centre).count(), e[2..4].iter().filter(|x| **x != centre).count()];
                            let across = match differ {
                                [x, y] if x > y => b,
                                [x, y] if y > x => d,
                                _ if gt[b].abs() >= gt[d].abs() => b,
                                _ => d,
                            };
                            (g[0].abs() <= reach || differ != [0, 0]).then_some((k, across))
                        })
                        .collect()
                }
                None => Vec::new(),
            };
            let near_rim: std::collections::HashSet<usize> = rims.iter().map(|r| r.0).collect();
            for ((k, _), inn) in mine.iter().zip(&inside) {
                if !near_rim.contains(k) && *inn {
                    patch.lines += w;
                    patch.var += w * w;
                }
            }
            if !rims.is_empty() {
                let sub: Vec<[V3; 4]> = rims
                    .iter()
                    .flat_map(|&(k, across)| {
                        let (a, _, b, _, _) = segs[k];
                        (0..RIM_LINES).map(move |m| {
                            let off = ((m as f64 + 0.5) / RIM_LINES as f64 - 0.5) * s;
                            std::array::from_fn(|t| {
                                let u = t as f64 - 1.0;
                                let mut p: V3 = std::array::from_fn(|c| a[c] + u * (b[c] - a[c]));
                                p[across] += off;
                                p
                            })
                        })
                    })
                    .collect();
                let ends: Vec<V3> = sub.iter().flatten().copied().collect();
                eval_points(shape, ctx, &ends, &mut f);
                let picked: Vec<Option<(V3, f64, V3, f64, usize)>> = sub
                    .iter()
                    .zip(f.chunks(4))
                    .map(|(p, v)| {
                        [1usize, 0, 2].into_iter().find_map(|t| {
                            let (fa, fb) = (v[t], v[t + 1]);
                            (fa.is_finite() && fb.is_finite() && (fa < 0.0) != (fb < 0.0)).then(|| if fa < 0.0 { (p[t], fa, p[t + 1], fb, 0) } else { (p[t + 1], fb, p[t], fa, 0) })
                        })
                    })
                    .collect();
                let crossed: Vec<bool> = picked.iter().map(Option::is_some).collect();
                let sub: Vec<(V3, f64, V3, f64, usize)> = picked.iter().map(|p| p.unwrap_or(([0.0; 3], -1.0, [0.0; 3], 1.0, 0))).collect();
                let z = crossings(shape, ctx, &sub);
                let held = region.holds_on_surface(ctx, &z, h);
                let ws = w / RIM_LINES as f64;
                for line in held.chunks(RIM_LINES).zip(crossed.chunks(RIM_LINES)) {
                    let ins: Vec<bool> = line.0.iter().zip(line.1).map(|(h, c)| *h && *c).collect();
                    let k = ins.iter().filter(|x| **x).count() as f64;
                    patch.lines += k * ws;
                    let rims = ins.windows(2).filter(|p| p[0] != p[1]).count() as f64;
                    patch.rim += rims * 0.5 * ws;
                }
            }
            (i.map(|x| x.div_euclid(SPLIT_BLOCK)), patch)
        })
        .collect();
    per.sort_unstable_by_key(|p| p.0);
    let mut out: Vec<([i64; 3], Patch)> = Vec::new();
    for (k, p) in per {
        match out.last_mut() {
            Some(last) if last.0 == k => {
                last.1.lines += p.lines;
                last.1.var += p.var;
                last.1.rim += p.rim;
            }
            _ => out.push((k, p)),
        }
    }
    out.retain(|p| p.1.lines > 0.0 || p.1.rim > 0.0);
    out
}

/// False position (Illinois).
pub(crate) fn crossings(shape: &Tape, ctx: &Ctx, segs: &[(V3, f64, V3, f64, usize)]) -> Vec<V3> {
    let mut c: Vec<(V3, f64, V3, f64, i8)> = segs.iter().map(|s| (s.0, s.1, s.2, s.3, 0)).collect();
    let guess = |c: &[(V3, f64, V3, f64, i8)]| -> Vec<V3> {
        c.iter()
            .map(|&(a, fa, b, fb, _)| {
                let t = if fa == fb { 0.5 } else { (fa / (fa - fb)).clamp(0.0, 1.0) };
                std::array::from_fn(|k| a[k] + t * (b[k] - a[k]))
            })
            .collect()
    };
    let mut f = Vec::new();
    for _ in 0..6 {
        let m = guess(&c);
        eval_points(shape, ctx, &m, &mut f);
        for ((c, m), &v) in c.iter_mut().zip(m).zip(&f) {
            if !v.is_finite() {
                continue;
            }
            if v < 0.0 {
                (c.0, c.1) = (m, v);
                if c.4 < 0 {
                    c.3 *= 0.5;
                }
                c.4 = -1;
            } else {
                (c.2, c.3) = (m, v);
                if c.4 > 0 {
                    c.1 *= 0.5;
                }
                c.4 = 1;
            }
        }
    }
    guess(&c)
}

pub(crate) fn facet_samples(facets: &[Facet]) -> Vec<V3> {
    const W: [[f64; 3]; 4] = [[4.0 / 6.0, 1.0 / 6.0, 1.0 / 6.0], [1.0 / 6.0, 4.0 / 6.0, 1.0 / 6.0], [1.0 / 6.0, 1.0 / 6.0, 4.0 / 6.0], [1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0]];
    facets.iter().flat_map(|f| W.map(|w| std::array::from_fn(|k| w[0] * f.corners[0][k] + w[1] * f.corners[1][k] + w[2] * f.corners[2][k]))).collect()
}

pub(crate) fn region_share(t: &Tape, ctx: &Ctx, tri: [V3; 3], slack: f64, tie: f64) -> (f64, V3) {
    let area = |c: &[V3; 3]| 0.5 * v3::norm(v3::normal(*c));
    let whole = area(&tri);
    if !(whole > 0.0) {
        return (0.0, centroid(&tri));
    }
    let (mut held, mut moment) = (0.0, [0.0; 3]);
    let mut todo = vec![(tri, 0u32)];
    while let Some((c, depth)) = todo.pop() {
        let r = eval_interval(t, ctx, padded_box(&c, slack), None);
        let inside = if r.hi <= tie {
            Some(true)
        } else if r.lo > tie {
            Some(false)
        } else if depth >= SHARE_DEPTH {
            Some(eval::eval_point(t, ctx, centroid(&c)) <= tie)
        } else {
            None
        };
        match inside {
            Some(true) => {
                let (a, m) = (area(&c), centroid(&c));
                held += a;
                (0..3).for_each(|k| moment[k] += a * m[k]);
            }
            Some(false) => {}
            None => todo.extend(quarter(c).map(|q| (q, depth + 1))),
        }
    }
    if held > 0.0 { ((held / whole).min(1.0), moment.map(|m| m / held)) } else { (0.0, centroid(&tri)) }
}

pub(crate) fn region_facets(t: &Tape, ctx: &Ctx, fc: &Facet, carried: &dyn Fn(V3) -> V3, tie: f64) -> Vec<Facet> {
    let mut out = Vec::new();
    let mut todo = vec![(fc.corners, 0u32)];
    while let Some((c, depth)) = todo.pop() {
        let r = eval_interval(t, ctx, padded_box(&c.map(carried), tie), None);
        if r.hi <= tie {
            if let Some(sub) = Facet::new(c, Some(fc.normal), fc.step) {
                out.push(sub);
            }
        } else if r.lo > tie {
            continue;
        } else if depth >= SHARE_DEPTH {
            if let Some(sub) = Facet::new(c, Some(fc.normal), fc.step) {
                let mut discard = Vec::new();
                facet_cut_tape(&sub, t, ctx, carried, 1, &mut out, &mut discard);
            }
        } else {
            todo.extend(quarter(c).map(|q| (q, depth + 1)));
        }
    }
    out
}

fn centroid(c: &[V3; 3]) -> V3 {
    std::array::from_fn(|k| (c[0][k] + c[1][k] + c[2][k]) / 3.0)
}

/// A triangle's four midpoint children; the last is the one of edge midpoints `[ab, bc, ca]`.
fn quarter(c: [V3; 3]) -> [[V3; 3]; 4] {
    let mid = |p: V3, q: V3| -> V3 { std::array::from_fn(|k| 0.5 * (p[k] + q[k])) };
    let (ab, bc, ca) = (mid(c[0], c[1]), mid(c[1], c[2]), mid(c[2], c[0]));
    [[c[0], ab, ca], [ab, c[1], bc], [ca, bc, c[2]], [ab, bc, ca]]
}

fn padded_box(c: &[V3; 3], pad: f64) -> [interval::I; 3] {
    std::array::from_fn(|k| {
        let (lo, hi) = (c[0][k].min(c[1][k]).min(c[2][k]), c[0][k].max(c[1][k]).max(c[2][k]));
        interval::I::new(lo - pad, hi + pad)
    })
}

const SHARE_DEPTH: u32 = 8;

pub(crate) const SHARE_READ: f64 = 1.0 / 64.0;

const SURFACE_HALVINGS: usize = 64;

pub(crate) fn surface_samples(shape: &Tape, ctx: &Ctx, facets: &[Facet]) -> Vec<V3> {
    let pts = facet_samples(facets);
    let dirs: Vec<V3> = facets.iter().flat_map(|f| [f.normal; 4]).collect();
    let at = |s: &[f64]| -> Vec<V3> { pts.iter().zip(&dirs).zip(s).map(|((p, n), s)| v3::add(*p, v3::scale(*n, *s))).collect() };
    let f0 = eval::eval_points_par(shape, ctx, &pts);
    let cap = facets.iter().flat_map(|f| [0.5 * f.step; 4]);
    let far: Vec<f64> = f0.iter().zip(cap).map(|(f, cap)| if *f < 0.0 { cap } else { -cap }).collect();
    let f1 = eval::eval_points_par(shape, ctx, &at(&far));
    let (mut lo, mut hi): (Vec<f64>, Vec<f64>) = far.iter().map(|&s| if s > 0.0 { (0.0, s) } else { (s, 0.0) }).unzip();
    let crossed: Vec<bool> = f0.iter().zip(&f1).map(|(a, b)| a.is_finite() && b.is_finite() && (*a < 0.0) != (*b < 0.0)).collect();
    // Halve to rounding: a region drawn a micron under a face must hold the face's points.
    for _ in 0..SURFACE_HALVINGS {
        if lo.iter().zip(&hi).zip(&pts).all(|((a, b), p)| b - a <= 4.0 * f64::EPSILON * (1.0 + v3::norm(*p))) {
            break;
        }
        let mid: Vec<f64> = lo.iter().zip(&hi).map(|(a, b)| 0.5 * (a + b)).collect();
        let fm = eval::eval_points_par(shape, ctx, &at(&mid));
        for i in 0..mid.len() {
            if fm[i] < 0.0 {
                lo[i] = mid[i];
            } else {
                hi[i] = mid[i];
            }
        }
    }
    let s: Vec<f64> = (0..pts.len()).map(|i| if crossed[i] { 0.5 * (lo[i] + hi[i]) } else { 0.0 }).collect();
    at(&s)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cells::ALL;
    use crate::report::SurfaceMeasure;
    use ink_core::graph;

    struct Whole([i64; 3], u8);
    impl Placed for Whole {
        fn idx(&self) -> [i64; 3] {
            self.0
        }
        fn level(&self) -> u8 {
            self.1
        }
        fn sub(&self) -> [u16; 3] {
            [0; 3]
        }
        fn mask(&self) -> u64 {
            ALL
        }
    }

    #[test]
    fn a_region_s_surface_is_meshed_at_its_cells_and_checked_by_lines() {
        let mut g = graph::Graph::new();
        let xyz = [graph::Var::X, graph::Var::Y, graph::Var::Z].map(|v| g.var(v));
        let mut cuboid = |c: V3, half: V3| {
            let sides: Vec<graph::NodeId> = (0..3)
                .flat_map(|a| {
                    let (lo, hi) = (g.constant(c[a] - half[a]), g.constant(c[a] + half[a]));
                    [g.sub(xyz[a], hi), g.sub(lo, xyz[a])]
                })
                .collect();
            sides[1..].iter().fold(sides[0], |m, s| g.max(m, *s))
        };
        let (block, sheet) = (cuboid([2.0, 0.0, 0.0], [2.0, 3.0, 3.0]), cuboid([10.0, 0.0, 0.0945], [10.0, 2.0, 0.0945]));
        let part = g.min(block, sheet);
        let shape = Arc::new(Tape::new(&g, part));
        let (z, at) = (g.var(graph::Var::Z), g.constant(0.0945));
        let above = g.sub(at, z);
        let region = RegionSel::Field(Arc::new(Tape::new(&g, above)));
        let ctx = Ctx::new(0.0, Vec::new());
        let h: f64 = 0.5;
        let (lo, hi): (V3, V3) = ([-0.5, -3.5, -3.5], [20.5, 3.5, 3.5]);
        let first: [i64; 3] = std::array::from_fn(|a| (lo[a] / h).floor() as i64 - 1);
        let dims: [i64; 3] = std::array::from_fn(|a| (hi[a] / h).ceil() as i64 + 1 - first[a]);
        let origin: V3 = std::array::from_fn(|a| first[a] as f64 * h);
        let (grid, _) = root_for(origin, std::array::from_fn(|a| origin[a] + dims[a] as f64 * h), h, 1);
        let index = |p: V3| -> [i64; 3] { std::array::from_fn(|a| ((p[a] - grid.origin[a]) / h).floor() as i64) };
        let cells: Vec<Whole> = (0..dims[0] * dims[1] * dims[2])
            .map(|k| [k % dims[0], k / dims[0] % dims[1], k / (dims[0] * dims[1])])
            .filter(|&i| eval_interval(&shape, &ctx, grid.cell_box(Cell { i, size: 1 }), None).lo < 0.0)
            .map(|i| Whole(i, 0))
            .collect();
        let sheet_cells: Vec<Whole> = cells.iter().filter(|c| grid.pos(c.0)[0] >= 4.0 && grid.pos(c.0)[2].abs() < 0.25).map(|c| Whole(c.0, 3)).collect();
        let split = split_cells(&sheet_cells, dims);
        assert!(!split.is_empty() && index([10.0, 0.0, 0.1]) == split[split.binary_search_by(|c| c.0.cmp(&index([10.0, 0.0, 0.1]))).unwrap()].0);
        let measure = |split: &[([i64; 3], u8)]| {
            let facets = part_surface(&shape, &ctx, &grid, lo, hi, split);
            let samples = surface_samples(&shape, &ctx, &facets);
            let took: Vec<(Facet, f64)> = facets.iter().zip(region.on_surface(&ctx, &facets, &samples, h)).filter(|(_, w)| w.0 > 0.0).map(|(f, w)| (*f, w.0)).collect();
            SurfaceMeasure::of("top", "load", None, &took, surface_measure(&shape, &ctx, &grid, dims, &cells, split, &region, lo), &grid)
        };
        let area = 64.0 + 24.0 + 2.0 * (6.0 + 4.0) * (3.0 - 0.0945) - 4.0 * 0.0945 + (2.0 * 16.0 + 4.0) * 0.0945;
        let fine = measure(&split);
        assert!((fine.lines - area).abs() < 0.01 * area && (fine.covered - area).abs() < 0.01 * area && fine.shortfall == 0.0, "the split cells' mesh: {fine:?}, the faces {area}");
        let facets = part_surface(&shape, &ctx, &grid, lo, hi, &[]);
        let samples = surface_samples(&shape, &ctx, &facets);
        let took: Vec<(Facet, f64)> = facets.iter().zip(region.on_surface(&ctx, &facets, &samples, h)).filter(|(_, w)| w.0 > 0.0).map(|(f, w)| (*f, w.0)).collect();
        let coarse = SurfaceMeasure::of("top", "load", None, &took, surface_measure(&shape, &ctx, &grid, dims, &cells, &split, &region, lo), &grid);
        assert!(coarse.covered < 0.6 * area && coarse.shortfall > 0.9 * 64.0 && coarse.shortfall < 1.1 * 64.0, "the grid's mesh: {coarse:?}");
    }

    #[test]
    fn a_feature_s_surface_missed_shows_in_its_patch_however_large_the_region() {
        let grid = Grid::new([0.0; 3], 1.0);
        let side = SPLIT_BLOCK as f64;
        let patch = |k: i64| [k, 0, 0];
        let lines: Vec<([i64; 3], Patch)> = (0..100).map(|k| (patch(k), Patch { lines: 10.0, var: 10.0 * 0.0625, rim: 0.0 })).collect();
        let e = 10f64.sqrt();
        let square = |k: i64| {
            let x = k as f64 * side + 0.4;
            let c = [[x, 0.4, 0.5], [x + e, 0.4, 0.5], [x + e, 0.4 + e, 0.5], [x, 0.4 + e, 0.5]];
            [Facet::new([c[0], c[1], c[2]], None, 0.5).unwrap(), Facet::new([c[0], c[2], c[3]], None, 0.5).unwrap()]
        };
        let took: Vec<(Facet, f64)> = (0..100).filter(|&k| k != 50).flat_map(square).map(|f| (f, 1.0)).collect();
        let m = SurfaceMeasure::of("r", "load", None, &took, lines, &grid);
        assert!((m.covered - 990.0).abs() < 1e-9 && m.lines == 1000.0, "{m:?}");
        assert!(1000.0 - 990.0 < m.uncertainty, "{m:?}");
        assert!((m.shortfall - (10.0 - 3.0 * (3.0 * 0.625f64).sqrt())).abs() < 1e-9, "{m:?}");
        let mut seam: Vec<(Facet, f64)> = (0..100).filter(|&k| k != 50).flat_map(square).map(|f| (f, 1.0)).collect();
        seam.extend(square(51).map(|f| (f, 1.0)));
        let lines: Vec<([i64; 3], Patch)> = (0..100).map(|k| (patch(k), Patch { lines: 10.0, var: 10.0 * 0.0625, rim: 0.0 })).collect();
        let m = SurfaceMeasure::of("r", "load", None, &seam, lines, &grid);
        assert!(m.shortfall == 0.0, "{m:?}");
    }

    #[test]
    fn facet_in_cells_preserves_flat_facets_on_non_binary_grid_planes_and_refined_cells() {
        let origin = [-20.8, -20.8, -0.8];
        let h = 0.8;
        for z in [0.0, 0.8, 1.6, 4.0, 4.8, 28.0] {
            let fc = Facet::new([[0.0, 0.0, z], [1.1, 0.2, z], [0.3, 1.3, z]], Some([0.0, 0.0, 1.0]), 0.4).unwrap();
            let pieces = facet_in_cells(&fc, origin, h, &|_| Some(h));
            let area: f64 = pieces.iter().map(|p| p.area).sum();
            assert!((area - fc.area).abs() < 1e-13 * fc.area, "z={z}: clipped area {area} vs {}", fc.area);
        }
        for x in [0.0, 0.8, 1.6, 4.0, 4.8] {
            let fc = Facet::new([[x, -0.2, 0.1], [x, 1.1, 0.2], [x, 0.3, 1.4]], Some([1.0, 0.0, 0.0]), 0.4).unwrap();
            let pieces = facet_in_cells(&fc, origin, h, &|_| Some(h));
            let area: f64 = pieces.iter().map(|p| p.area).sum();
            assert!((area - fc.area).abs() < 1e-13 * fc.area, "x={x}: clipped area {area} vs {}", fc.area);

            let leaf = |p: V3| -> Option<f64> {
                if p[1] > 0.4 && p[2] > 0.4 {
                    Some(h * 0.25)
                } else if p[1] > 0.4 {
                    Some(h * 0.5)
                } else {
                    Some(h)
                }
            };
            let refined = facet_in_cells(&fc, origin, h, &leaf);
            let ref_area: f64 = refined.iter().map(|p| p.area).sum();
            assert!((ref_area - fc.area).abs() < 1e-13 * fc.area, "x={x} refined area {ref_area} vs {}", fc.area);
            assert!(refined.len() > pieces.len(), "x={x}: expected multilevel refinement to split further ({} vs {})", refined.len(), pieces.len());
            for part in &refined {
                let side = leaf(part.at).unwrap();
                for a in 0..3 {
                    let lo = part.corners.iter().map(|p| p[a]).fold(f64::INFINITY, f64::min);
                    let hi = part.corners.iter().map(|p| p[a]).fold(f64::NEG_INFINITY, f64::max);
                    assert!(hi - lo <= side + 1e-12, "x={x} axis={a}: piece span {} exceeds leaf side {side}", hi - lo);
                }
            }
        }
    }

    #[test]
    fn facet_cut_handles_overflow_non_finite_and_non_affine_interior_strips() {
        let fc = Facet::new([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]], Some([0.0, 0.0, 1.0]), 0.5).unwrap();

        let huge = |p: V3| 1e308 * (1.0 - 2.0 * p[0] - p[1]);
        let (mut within, mut without) = (Vec::new(), Vec::new());
        facet_cut(&fc, &huge, None, CUT_DEPTH, &mut within, &mut without);
        let a_in: f64 = within.iter().map(|p| p.area).sum();
        let a_out: f64 = without.iter().map(|p| p.area).sum();
        assert!((a_in - 0.5 * fc.area).abs() < 1e-12, "huge within area {a_in} vs {}", 0.5 * fc.area);
        assert!((a_out - 0.5 * fc.area).abs() < 1e-12, "huge without area {a_out} vs {}", 0.5 * fc.area);

        let inf_field = |p: V3| {
            if p[0] == 0.0 && p[1] == 0.0 {
                f64::INFINITY
            } else if p[0] == 1.0 {
                f64::NEG_INFINITY
            } else {
                0.5 - p[0]
            }
        };
        let (mut wi, mut wo) = (Vec::new(), Vec::new());
        facet_cut(&fc, &inf_field, None, CUT_DEPTH, &mut wi, &mut wo);
        let wi_area: f64 = wi.iter().map(|p| p.area).sum();
        let wo_area: f64 = wo.iter().map(|p| p.area).sum();
        assert!((wi_area - 0.125).abs() < 1e-6, "non-finite within area {wi_area} vs 0.125");
        assert!((wo_area - 0.375).abs() < 1e-6, "non-finite without area {wo_area} vs 0.375");

        let ctx = Ctx::new(0.0, Vec::new());
        let mut g = graph::Graph::new();
        let x = g.var(graph::Var::X);
        let c15 = g.constant(0.15);
        let c25 = g.constant(0.25);
        let d1 = g.sub(x, c15);
        let d2 = g.sub(x, c25);
        let strip = g.mul(d1, d2);
        let cap = g.constant(0.01);
        let capped = g.min(cap, strip);
        for (label, root) in [("uncapped", strip), ("capped", capped)] {
            let rt = Tape::new(&g, root);
            let (mut w_in, mut w_out) = (Vec::new(), Vec::new());
            facet_cut_tape(&fc, &rt, &ctx, &|p| p, CUT_DEPTH, &mut w_in, &mut w_out);
            let area_in: f64 = w_in.iter().map(|p| p.area).sum();
            let area_out: f64 = w_out.iter().map(|p| p.area).sum();
            assert!((area_in - 0.08).abs() < 1e-6, "{label} strip area {area_in} vs 0.08");
            assert!((area_in + area_out - fc.area).abs() < 1e-12, "{label} total area {} vs {}", area_in + area_out, fc.area);
        }
    }

    #[test]
    fn carry_point_avoids_cancellation_on_skinny_positive_area_triangle() {
        let corners = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1e-9, 0.0]];
        let fc = Facet { at: [2.0 / 3.0, 1e-9 / 3.0, 0.0], normal: [0.0, 0.0, 1.0], area: 0.5e-9, corners, step: 0.5 };
        let on = [[0.0, 0.0, 0.1], [1.0, 0.0, 0.2], [1.0, 1e-9, 0.5]];
        let got_mid = carry_point(&fc, &on, fc.at);
        let want_mid = [2.0 / 3.0, 1e-9 / 3.0, (0.1 + 0.2 + 0.5) / 3.0];
        for a in 0..3 {
            assert!((got_mid[a] - want_mid[a]).abs() < 1e-12, "centroid axis {a}: {} vs {}", got_mid[a], want_mid[a]);
        }
        let x = [0.75, 0.5e-9, 0.0];
        let got = carry_point(&fc, &on, x);
        let want = [0.75, 0.5e-9, 0.25 * 0.1 + 0.25 * 0.2 + 0.5 * 0.5];
        for a in 0..3 {
            assert!((got[a] - want[a]).abs() < 1e-12, "interior axis {a}: {} vs {}", got[a], want[a]);
        }
    }
}
