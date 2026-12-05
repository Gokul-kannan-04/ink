//! Closed-mesh simplification to a distance tolerance by half-edge collapses
//! (vertices are a subset of the input's), tried in quadric-error order
//! (Garland and Heckbert 1997). A collapse is kept only if:
//! - the link condition holds and both far vertices keep >= 3 neighbours
//!   (topology, shells and holes unchanged);
//! - no triangle flips or becomes a sliver;
//! - every removed input vertex stays within `tol` of the output triangle it
//!   is tracked to (an upper bound on its distance to the output);
//! - given a field (negative inside), it changes sign within `tol` along the
//!   normal at each new centroid and edge midpoint, so no triangle strays from
//!   the surface between input vertices (thin triangles, concave corners).
//!
//! Creases survive because moving off one takes its vertices out of `tol`.
//! Open-edge, non-fan and `keep` vertices never move.

use ink_core::V3;
use ink_core::sign::inside;
use ink_core::v3::{cross, direction, dot, norm, normal, sub};
use ink_kernel::mesh::Mesh;
use rayon::prelude::*;
use std::collections::{HashMap, HashSet, VecDeque};
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};

const NONE: u32 = u32::MAX;
const DEAD: [u32; 3] = [NONE; 3];
/// ~0.0025 deg: triangles sharing a flat plane.
const COS_FLAT: f64 = 1.0 - 1e-9;
/// ~25.8 deg: flat-face collar triangles, as opposed to walls, chamfers, and flares.
const COS_COLLAR: f64 = 0.9;

pub struct Simplified {
    pub mesh: Mesh,
    /// Per input vertex, an upper bound (<= tol) on its distance to the output.
    pub moved: Vec<f64>,
}

/// Negative inside, positive outside.
pub type Field<'a> = &'a (dyn Fn(&[V3]) -> Vec<f64> + Sync);

/// `along_x` caps every edge's x extent (a strip bent along x later); `keep`
/// vertices (where a body's colour changes) neither move nor are collapsed onto.
pub fn simplify(m: &Mesh, tol: f64, field: Option<Field>, along_x: Option<f64>, keep: &[bool]) -> Simplified {
    if !(tol > 0.0) {
        return Simplified { mesh: m.clone(), moved: vec![0.0; m.verts.len()] };
    }
    let mut s = State::new(&m.verts, m.verts.clone(), m.tris.clone());
    s.fixed.iter_mut().zip(keep).for_each(|(f, k)| *f |= k);
    s.along_x = along_x.unwrap_or(f64::INFINITY);
    s.snap_planar_rims(tol, field);
    s.init_quadrics();
    let grid = s.grid();
    for shift in [0.0, 0.5] {
        s.by_blocks(tol, field, grid, shift);
    }
    s.grain = GRAIN;
    s.run(tol, field);
    s.finish()
}

/// `simplify`, re-run (up to 3 times) keeping input vertices around any output
/// self-crossings, which volume meshers refuse. The input must not cross itself.
pub fn simplify_uncrossed(m: &Mesh, tol: f64, field: Option<Field>, along_x: Option<f64>, keep: &[bool]) -> Simplified {
    let mut keep: Vec<bool> = (0..m.verts.len()).map(|v| keep.get(v).copied().unwrap_or(false)).collect();
    let mut out = simplify(m, tol, field, along_x, &keep);
    for _ in 0..3 {
        let o = &out.mesh;
        let side = 2.0 * (2.0 * o.area() / o.tris.len().max(1) as f64).sqrt();
        let bad = ink_kernel::mesh::crossing(&o.verts, &o.tris, side.max(tol));
        if bad.is_empty() {
            break;
        }
        let boxes: Vec<(V3, V3)> = bad
            .iter()
            .map(|&t| {
                let p = o.tris[t as usize].map(|i| o.verts[i as usize]);
                (std::array::from_fn(|a| p[0][a].min(p[1][a]).min(p[2][a]) - tol), std::array::from_fn(|a| p[0][a].max(p[1][a]).max(p[2][a]) + tol))
            })
            .collect();
        keep.par_iter_mut().zip(&m.verts).for_each(|(k, v)| *k |= boxes.iter().any(|(lo, hi)| (0..3).all(|a| (lo[a]..=hi[a]).contains(&v[a]))));
        out = simplify(m, tol, field, along_x, &keep);
    }
    out
}

const BLOCK_EDGES: f64 = 48.0;
const GRAIN: usize = 1024;

struct Block {
    verts: Vec<u32>,
    tris: Vec<u32>,
    out: Vec<[u32; 3]>,
    quad: Vec<Quadric>,
    stays: Vec<bool>,
    owner: Vec<u32>,
    moved: Vec<f64>,
    vert_planes: Vec<[u32; 3]>,
}

/// p^T A p + 2 b.p + c, as [a00 a01 a02 a11 a12 a22 b0 b1 b2 c].
#[derive(Clone, Copy, Default)]
struct Quadric([f64; 10]);

impl Quadric {
    fn plane(n: V3, d: f64, w: f64) -> Quadric {
        Quadric([w * n[0] * n[0], w * n[0] * n[1], w * n[0] * n[2], w * n[1] * n[1], w * n[1] * n[2], w * n[2] * n[2], w * d * n[0], w * d * n[1], w * d * n[2], w * d * d])
    }

    fn add(&mut self, o: &Quadric) {
        for k in 0..10 {
            self.0[k] += o.0[k];
        }
    }

    fn eval(&self, p: V3) -> f64 {
        let q = &self.0;
        let [x, y, z] = p;
        q[0] * x * x + q[3] * y * y + q[5] * z * z + 2.0 * (q[1] * x * y + q[2] * x * z + q[4] * y * z) + 2.0 * (q[6] * x + q[7] * y + q[8] * z) + q[9]
    }
}

/// |n| > 1e-8 of the longest edge squared: a sliver's normal means nothing.
pub fn has_area(t: [V3; 3], n: V3) -> bool {
    let l2 = max_edge2(t);
    dot(n, n) > 1e-16 * l2 * l2
}

fn max_edge2(t: [V3; 3]) -> f64 {
    (0..3).map(|k| dot(sub(t[(k + 1) % 3], t[k]), sub(t[(k + 1) % 3], t[k]))).fold(0.0, f64::max)
}

fn centroid(p: [V3; 3]) -> V3 {
    std::array::from_fn(|a| (p[0][a] + p[1][a] + p[2][a]) / 3.0)
}

fn midpoint(a: V3, b: V3) -> V3 {
    std::array::from_fn(|k| 0.5 * (a[k] + b[k]))
}

fn probe(m: V3, n: V3, tol: f64) -> [V3; 2] {
    let s = tol / norm(n);
    [std::array::from_fn(|a| m[a] - s * n[a]), std::array::from_fn(|a| m[a] + s * n[a])]
}

fn ids(slot: &[u32; 3]) -> impl Iterator<Item = u32> + '_ {
    slot.iter().copied().take_while(|&p| p != NONE)
}

struct Near {
    a: V3,
    ab: V3,
    ac: V3,
    bc: V3,
    /// ab.ab, ab.ac, ac.ac, bc.bc, and 1 / (ab.ab ac.ac - (ab.ac)^2).
    d: [f64; 5],
}

impl Near {
    fn new([a, b, c]: [V3; 3]) -> Near {
        let (ab, ac, bc) = (sub(b, a), sub(c, a), sub(c, b));
        let (aa, ax, cc) = (dot(ab, ab), dot(ab, ac), dot(ac, ac));
        Near { a, ab, ac, bc, d: [aa, ax, cc, dot(bc, bc), 1.0 / (aa * cc - ax * ax)] }
    }

    /// A sliver (no inverse) gives NaN, out of tolerance.
    fn dist2(&self, p: V3) -> f64 {
        let ap = sub(p, self.a);
        let (e, f) = (dot(ap, self.ab), dot(ap, self.ac));
        let [aa, ax, cc, bb, inv] = self.d;
        let v = (cc * e - ax * f) * inv;
        let w = (aa * f - ax * e) * inv;
        if v >= 0.0 && w >= 0.0 && v + w <= 1.0 {
            let q = [ap[0] - v * self.ab[0] - w * self.ac[0], ap[1] - v * self.ab[1] - w * self.ac[1], ap[2] - v * self.ab[2] - w * self.ac[2]];
            return dot(q, q);
        }
        let seg = |o: V3, d: V3, dd: f64| {
            let t = (dot(o, d) / dd).clamp(0.0, 1.0);
            let q = [o[0] - t * d[0], o[1] - t * d[1], o[2] - t * d[2]];
            dot(q, q)
        };
        let bp = sub(ap, self.ab);
        seg(ap, self.ab, aa).min(seg(ap, self.ac, cc)).min(seg(bp, self.bc, bb))
    }
}

/// Whether the field passes every probe pair in each list: inside behind, outside in front.
fn passes(field: Field, probes: &[Vec<[V3; 2]>]) -> Vec<bool> {
    let f = field(&probes.iter().flatten().flatten().copied().collect::<Vec<_>>());
    let mut at = 0;
    probes
        .iter()
        .map(|p| {
            let ok = (0..p.len()).all(|k| inside(f[at + 2 * k]) && !inside(f[at + 2 * k + 1]));
            at += 2 * p.len();
            ok
        })
        .collect()
}

/// Collapse u onto v; `checked` once tracked vertices and field have been checked.
#[derive(Clone, Copy)]
struct Candidate {
    cost: f64,
    u: u32,
    v: u32,
    checked: bool,
}

/// The cheapest valid-shape collapse; or, once one was refused, every one that
/// keeps tracked vertices within tol, in cost order, with its field probes.
enum Proposal {
    Shape(Option<Candidate>),
    Checked(Vec<(Candidate, Vec<[V3; 2]>)>),
}

impl Candidate {
    /// Cost, then a vertex hash (a bijection, so keys stay distinct): vertex
    /// numbers follow space, so ties broken by number leave few local minima.
    fn key(&self) -> u64 {
        let mut h = self.u.wrapping_mul(0x9E37_79B1);
        h ^= h >> 15;
        h = h.wrapping_mul(0x85EB_CA77);
        h ^= h >> 13;
        ((self.cost as f32).to_bits() as u64) << 32 | h as u64
    }
}

#[derive(Default)]
struct Plan {
    u: u32,
    v: u32,
    /// Triangles rewritten (or DEAD).
    rewrite: Vec<(u32, [u32; 3])>,
    assign: Vec<(u32, u32, f64)>,
}

struct State<'a> {
    orig: &'a [V3],
    /// `orig`, but with rim vertices snapped onto adjacent flat planes.
    pos: Vec<V3>,
    tris: Vec<[u32; 3]>,
    quad: Vec<Quadric>,
    fixed: Vec<bool>,
    /// Vertices whose every collapse the field refused.
    stays: Vec<bool>,
    vt: Vec<Vec<u32>>,
    /// Removed vertices tracked to each triangle: a list through `next`.
    head: Vec<u32>,
    next: Vec<u32>,
    owner: Vec<u32>,
    moved: Vec<f64>,
    /// Detected flat planes, `n.p + d = 0`.
    planes: Arc<[(V3, f64)]>,
    /// Planes each vertex must stay on (`NONE`-terminated).
    vert_planes: Vec<[u32; 3]>,
    plane_eps: f64,
    tol: f64,
    along_x: f64,
    grain: usize,
}

/// Inserts `pid` unless the slot is full or holds the same plane already.
fn add_plane(slot: &mut [u32; 3], pid: u32, planes: &[(V3, f64)], eps: f64) -> bool {
    let cand = planes[pid as usize];
    for p in slot.iter_mut() {
        if *p == NONE {
            *p = pid;
            return true;
        }
        let q = planes[*p as usize];
        if *p == pid || (dot(q.0, cand.0) >= COS_FLAT && (q.1 - cand.1).abs() <= eps) {
            return false;
        }
    }
    false
}

/// Minimum-norm projection onto the intersection of 1..=3 planes; `None` if
/// they are nearly dependent.
fn project_onto_planes(orig: V3, ps: &[(V3, f64)]) -> Option<V3> {
    match ps {
        [(n0, d0)] => {
            let r0 = dot(*n0, orig) + d0;
            Some(std::array::from_fn(|k| orig[k] - r0 * n0[k]))
        }
        [(n0, d0), (n1, d1)] => {
            let r0 = dot(*n0, orig) + d0;
            let r1 = dot(*n1, orig) + d1;
            let c = dot(*n0, *n1);
            let det = 1.0 - c * c;
            if det <= 1e-4 {
                return None;
            }
            let l0 = (r0 - c * r1) / det;
            let l1 = (r1 - c * r0) / det;
            Some(std::array::from_fn(|k| orig[k] - l0 * n0[k] - l1 * n1[k]))
        }
        [(n0, d0), (n1, d1), (n2, d2)] => {
            let r0 = dot(*n0, orig) + d0;
            let r1 = dot(*n1, orig) + d1;
            let r2 = dot(*n2, orig) + d2;
            let c0 = cross(*n1, *n2);
            let c1 = cross(*n2, *n0);
            let c2 = cross(*n0, *n1);
            let det = dot(*n0, c0);
            if det.abs() <= 1e-4 {
                return None;
            }
            Some(std::array::from_fn(|k| orig[k] - (r0 * c0[k] + r1 * c1[k] + r2 * c2[k]) / det))
        }
        _ => None,
    }
}

impl<'a> State<'a> {
    fn new(orig: &'a [V3], pos: Vec<V3>, tris: Vec<[u32; 3]>) -> State<'a> {
        let nv = pos.len();
        let mut vt = vec![Vec::new(); nv];
        for (ti, t) in tris.iter().enumerate() {
            for &i in t {
                vt[i as usize].push(ti as u32);
            }
        }
        let fixed = (0..nv).into_par_iter().map(|u| !closed_fan(&tris, &vt[u], u as u32)).collect();
        let nt = tris.len();
        State {
            orig,
            pos,
            tris,
            quad: vec![Quadric::default(); nv],
            fixed,
            stays: vec![false; nv],
            vt,
            head: vec![NONE; nt],
            next: vec![NONE; nv],
            owner: vec![NONE; nv],
            moved: vec![0.0; nv],
            planes: Arc::from([]),
            vert_planes: vec![[NONE; 3]; nv],
            plane_eps: 0.0,
            tol: 0.0,
            along_x: f64::INFINITY,
            grain: usize::MAX,
        }
    }

    fn init_quadrics(&mut self) {
        self.quad.fill(Quadric::default());
        for t in &self.tris {
            let p = self.tri(*t);
            let n = normal(p);
            let l = norm(n);
            if l > 0.0 {
                let nn = n.map(|c| c / l);
                let q = Quadric::plane(nn, -dot(nn, p[0]), 0.5 * l);
                for &i in t {
                    self.quad[i as usize].add(&q);
                }
            }
        }
    }

    /// Finds flat faces, snaps rim/crease vertices within `tol` onto them, and
    /// records per-vertex planes so no collapse pulls a flat face off its plane.
    fn snap_planar_rims(&mut self, tol: f64, field: Option<Field>) {
        let nv = self.pos.len();
        let nt = self.tris.len();
        let plane_eps = (1e-4 * tol).clamp(1e-12, 1e-6);
        self.plane_eps = plane_eps;
        self.tol = tol;

        let un: Vec<Option<V3>> = self
            .tris
            .par_iter()
            .map(|&t| {
                let p = self.tri(t);
                let n = normal(p);
                has_area(p, n).then(|| {
                    let l = norm(n);
                    n.map(|c| c / l)
                })
            })
            .collect();

        let strict_plane: Vec<bool> = (0..nv)
            .into_par_iter()
            .map(|u| {
                if self.fixed[u] || self.vt[u].len() < 3 {
                    return false;
                }
                let Some(n0) = un[self.vt[u][0] as usize] else { return false };
                let d0 = -dot(n0, self.pos[u]);
                for &t in &self.vt[u] {
                    let Some(nt) = un[t as usize] else { return false };
                    if dot(nt, n0) < COS_FLAT {
                        return false;
                    }
                    for &w in &self.tris[t as usize] {
                        if (dot(n0, self.pos[w as usize]) + d0).abs() > plane_eps {
                            return false;
                        }
                    }
                }
                true
            })
            .collect();

        let mut is_flat_tri = vec![false; nt];
        for (u, &sp) in strict_plane.iter().enumerate() {
            if sp {
                for &t in &self.vt[u] {
                    is_flat_tri[t as usize] = true;
                }
            }
        }

        let mut planes: Vec<(V3, f64)> = Vec::new();
        let mut tri_plane = vec![NONE; nt];
        let mut queue: Vec<u32> = Vec::new();
        for start in 0..nt {
            if !is_flat_tri[start] || tri_plane[start] != NONE {
                continue;
            }
            let Some(n0) = un[start] else { continue };
            let d0 = -dot(n0, self.pos[self.tris[start][0] as usize]);
            let pid = planes.len() as u32;
            planes.push((n0, d0));
            tri_plane[start] = pid;
            queue.clear();
            queue.push(start as u32);
            let mut head = 0;
            while head < queue.len() {
                let t = queue[head] as usize;
                head += 1;
                for &v in &self.tris[t] {
                    for &nb in &self.vt[v as usize] {
                        let nb_i = nb as usize;
                        if !is_flat_tri[nb_i] || tri_plane[nb_i] != NONE {
                            continue;
                        }
                        let Some(nn) = un[nb_i] else { continue };
                        if dot(nn, n0) >= COS_FLAT && self.tris[nb_i].iter().all(|&w| (dot(n0, self.pos[w as usize]) + d0).abs() <= plane_eps) {
                            tri_plane[nb_i] = pid;
                            queue.push(nb);
                        }
                    }
                }
            }
        }
        if planes.is_empty() {
            return;
        }

        let mut vert_planes = vec![[NONE; 3]; nv];
        let mut frontier: Vec<(u32, u32)> = Vec::new();
        for (ti, &pid) in tri_plane.iter().enumerate() {
            if pid == NONE {
                continue;
            }
            for &v in &self.tris[ti] {
                if add_plane(&mut vert_planes[v as usize], pid, &planes, plane_eps) && self.vt[v as usize].iter().any(|&t| tri_plane[t as usize] != pid) {
                    frontier.push((v, pid));
                }
            }
        }

        // Flood from patch rims through collar triangles (not walls, chamfers,
        // flares) to off-plane rim/crease vertices within tol.
        let mut cand_planes = vert_planes.clone();
        while !frontier.is_empty() {
            let mut next: Vec<(u32, u32)> = Vec::new();
            for &(w, pid) in &frontier {
                let (n, d) = planes[pid as usize];
                for &t in &self.vt[w as usize] {
                    let Some(nt) = un[t as usize] else { continue };
                    if dot(nt, n) <= COS_COLLAR {
                        continue;
                    }
                    for &v in &self.tris[t as usize] {
                        if self.fixed[v as usize] {
                            continue;
                        }
                        if (dot(n, self.orig[v as usize]) + d).abs() > tol {
                            continue;
                        }
                        if add_plane(&mut cand_planes[v as usize], pid, &planes, plane_eps) {
                            next.push((v, pid));
                        }
                    }
                }
            }
            frontier = next;
        }

        // Each vertex's plane stack (satisfied planes, then the rest by distance)
        // lets a bad multi-plane snap step down to fewer planes, not drop it all.
        let mut cand_pos = self.pos.clone();
        let mut snapped = vec![false; nv];
        let mut snap_stack: Vec<[(V3, f64); 3]> = vec![[([0.0; 3], 0.0); 3]; nv];
        let mut snap_base_len = vec![0u8; nv];
        let mut snap_len = vec![0u8; nv];
        for v in 0..nv {
            if self.fixed[v] || cand_planes[v][0] == NONE {
                continue;
            }
            let p0 = self.orig[v];
            let mut already: Vec<(V3, f64)> = Vec::new();
            let mut extra: Vec<(f64, (V3, f64))> = Vec::new();
            for pid in ids(&cand_planes[v]) {
                let pl = planes[pid as usize];
                let r = (dot(pl.0, p0) + pl.1).abs();
                if r <= plane_eps {
                    already.push(pl);
                } else if r <= tol {
                    extra.push((r, pl));
                }
            }
            if extra.is_empty() || already.len() >= 3 {
                continue;
            }
            extra.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
            let base = already.len();
            let mut len = base;
            snap_stack[v][..base].copy_from_slice(&already);
            let mut best: Option<V3> = None;
            for (_, pl) in extra {
                if len >= 3 {
                    break;
                }
                snap_stack[v][len] = pl;
                if let Some(p) = project_onto_planes(p0, &snap_stack[v][..len + 1])
                    && norm(sub(p, p0)) <= tol
                {
                    len += 1;
                    best = Some(p);
                }
            }
            if let Some(p) = best {
                snap_base_len[v] = base as u8;
                snap_len[v] = len as u8;
                cand_pos[v] = p;
                snapped[v] = true;
            }
        }

        if snapped.iter().any(|&s| s) {
            let touched_tris: Vec<usize> = (0..nt).filter(|&t| self.tris[t].iter().any(|&v| snapped[v as usize])).collect();
            let mut neighborhood = vec![[0.0; 3]; nv];
            if touched_tris.iter().any(|&t| un[t].is_none()) {
                for (&tri, &n) in self.tris.iter().zip(&un) {
                    if let Some(n) = n {
                        for v in tri {
                            for (sum, component) in neighborhood[v as usize].iter_mut().zip(n) {
                                *sum += component;
                            }
                        }
                    }
                }
            }
            let tri_ok = |t: usize, pos: &[V3]| -> bool {
                let tri = self.tris[t];
                let pn = tri.map(|i| pos[i as usize]);
                let nn = normal(pn);
                let reference = un[t].unwrap_or_else(|| std::array::from_fn(|k| tri.iter().map(|&v| neighborhood[v as usize][k]).sum()));
                has_area(pn, nn) && dot(reference, nn) > 0.0 && (0..3).all(|k| (pn[k][0] - pn[(k + 1) % 3][0]).abs() <= self.along_x)
            };
            let step_down = |v: usize, snap_len: &mut [u8], cand_pos: &mut [V3], snapped: &mut [bool]| {
                snap_len[v] -= 1;
                while snap_len[v] > snap_base_len[v] {
                    if let Some(p) = project_onto_planes(self.orig[v], &snap_stack[v][..snap_len[v] as usize])
                        && norm(sub(p, self.orig[v])) <= tol
                    {
                        cand_pos[v] = p;
                        return;
                    }
                    snap_len[v] -= 1;
                }
                cand_pos[v] = self.orig[v];
                snapped[v] = false;
            };
            // Step down only the vertex snapped farthest, so a crease sliver
            // keeps its other two on the crease.
            let worst_snapped = |verts: &[u32], snap_len: &[u8], cand_pos: &[V3], snapped: &[bool]| -> Option<usize> {
                verts.iter().map(|&v| v as usize).filter(|&v| snapped[v]).max_by(|&a, &b| {
                    let score = |v: usize| {
                        let pl = snap_stack[v][snap_len[v] as usize - 1];
                        let r = (dot(pl.0, self.orig[v]) + pl.1).abs();
                        let d = norm(sub(cand_pos[v], self.orig[v]));
                        (r, d)
                    };
                    let (ra, da) = score(a);
                    let (rb, db) = score(b);
                    ra.total_cmp(&rb).then_with(|| da.total_cmp(&db)).then(a.cmp(&b))
                })
            };
            // No snap moves a vertex farther off the field's surface than it was
            // (a flare vertex snapped onto the floor leaves the floor's footprint).
            if let Some(f) = field {
                let mut check_vs: Vec<usize> = (0..nv).filter(|&v| snapped[v]).collect();
                let mut orig_f = vec![0.0; nv];
                let orig_pts: Vec<V3> = check_vs.iter().map(|&v| self.orig[v]).collect();
                for (&v, val) in check_vs.iter().zip(f(&orig_pts)) {
                    orig_f[v] = val.abs();
                }
                while !check_vs.is_empty() {
                    let cand_pts: Vec<V3> = check_vs.iter().map(|&v| cand_pos[v]).collect();
                    let cand_vals = f(&cand_pts);
                    let mut next_vs = Vec::new();
                    for (&v, val) in check_vs.iter().zip(cand_vals) {
                        if val.abs() <= orig_f[v] * (1.0 + 1e-6) + 1e-9 {
                            continue;
                        }
                        step_down(v, &mut snap_len, &mut cand_pos, &mut snapped);
                        if snapped[v] {
                            next_vs.push(v);
                        }
                    }
                    check_vs = next_vs;
                }
            }
            let edge_key = |a, b| if a < b { (a, b) } else { (b, a) };
            let mut edge_tris = HashMap::<_, Vec<usize>>::new();
            let mut queued = vec![false; nt];
            let mut dirty_tris = VecDeque::new();
            for t in touched_tris {
                queued[t] = true;
                dirty_tris.push_back(t);
                if field.is_some() {
                    let [a, b, c] = self.tris[t];
                    for edge in [edge_key(a, b), edge_key(b, c), edge_key(c, a)] {
                        edge_tris.entry(edge).or_default().push(t);
                    }
                }
            }
            let mut dirty_verts: Vec<usize> = (0..nv).filter(|&v| snapped[v]).collect();
            let mut changed = snapped.clone();
            let mut probe_tris = vec![false; nt];
            let enqueue = |v: usize, queued: &mut [bool], dirty_tris: &mut VecDeque<usize>| {
                for &t in &self.vt[v] {
                    let t = t as usize;
                    if !queued[t] {
                        queued[t] = true;
                        dirty_tris.push_back(t);
                    }
                }
            };
            loop {
                while let Some(t) = dirty_tris.pop_front() {
                    queued[t] = false;
                    if self.tris[t].iter().any(|&v| snapped[v as usize])
                        && !tri_ok(t, &cand_pos)
                        && let Some(v) = worst_snapped(&self.tris[t], &snap_len, &cand_pos, &snapped)
                    {
                        step_down(v, &mut snap_len, &mut cand_pos, &mut snapped);
                        enqueue(v, &mut queued, &mut dirty_tris);
                        if !changed[v] {
                            changed[v] = true;
                            dirty_verts.push(v);
                        }
                    }
                }

                let Some(f) = field else { break };
                let mut pending_probes = Vec::new();
                for v in dirty_verts.drain(..) {
                    changed[v] = false;
                    for &t in &self.vt[v] {
                        let t = t as usize;
                        if !probe_tris[t] {
                            probe_tris[t] = true;
                            pending_probes.push(t);
                        }
                    }
                }
                let mut items: Vec<(Vec<u32>, [V3; 2], [V3; 2])> = Vec::new();
                let mut edges = Vec::new();
                let mut seen_edges = HashSet::new();
                for t in pending_probes {
                    probe_tris[t] = false;
                    let tri = self.tris[t];
                    if !tri.iter().any(|&v| snapped[v as usize]) {
                        continue;
                    }
                    let pn = tri.map(|i| cand_pos[i as usize]);
                    let po = tri.map(|i| self.orig[i as usize]);
                    let (nn, no) = (normal(pn), normal(po));
                    if norm(nn) > 0.0 && norm(no) > 0.0 {
                        items.push((tri.to_vec(), probe(centroid(pn), nn, tol), probe(centroid(po), no, tol)));
                    }
                    for k in 0..3 {
                        let (a, b) = (tri[k], tri[(k + 1) % 3]);
                        let edge = edge_key(a, b);
                        if (snapped[a as usize] || snapped[b as usize]) && seen_edges.insert(edge) {
                            edges.push(edge);
                        }
                    }
                }
                for (a, b) in edges {
                    let mut nn = [0.0; 3];
                    let mut no = [0.0; 3];
                    for &t in &edge_tris[&(a, b)] {
                        let tri = self.tris[t];
                        let n1 = normal(tri.map(|i| cand_pos[i as usize]));
                        let n0 = normal(tri.map(|i| self.orig[i as usize]));
                        for k in 0..3 {
                            nn[k] += n1[k];
                            no[k] += n0[k];
                        }
                    }
                    if norm(nn) > 0.0 && norm(no) > 0.0 {
                        let (pa, pb) = (a as usize, b as usize);
                        items.push((vec![a, b], probe(midpoint(cand_pos[pa], cand_pos[pb]), nn, tol), probe(midpoint(self.orig[pa], self.orig[pb]), no, tol)));
                    }
                }
                if items.is_empty() {
                    break;
                }
                let pts: Vec<V3> = items.iter().flat_map(|it| it.1).collect();
                let vals = f(&pts);
                let failed: Vec<usize> = (0..items.len()).filter(|&i| !inside(vals[2 * i]) || inside(vals[2 * i + 1])).collect();
                if failed.is_empty() {
                    break;
                }
                let old_pts: Vec<V3> = failed.iter().flat_map(|&i| items[i].2).collect();
                let old_vals = f(&old_pts);
                for (k, &i) in failed.iter().enumerate() {
                    let old_ok = inside(old_vals[2 * k]) && !inside(old_vals[2 * k + 1]);
                    if old_ok
                        && let Some(v) = worst_snapped(&items[i].0, &snap_len, &cand_pos, &snapped)
                        && !changed[v]
                    {
                        changed[v] = true;
                        dirty_verts.push(v);
                    }
                }
                if dirty_verts.is_empty() {
                    break;
                }
                for &v in &dirty_verts {
                    step_down(v, &mut snap_len, &mut cand_pos, &mut snapped);
                    enqueue(v, &mut queued, &mut dirty_tris);
                }
            }

            self.pos = cand_pos;
            for v in 0..nv {
                if snapped[v] {
                    self.moved[v] = norm(sub(self.pos[v], self.orig[v]));
                }
            }
        }

        for v in 0..nv {
            for pid in ids(&cand_planes[v]) {
                let (n, d) = planes[pid as usize];
                if (dot(n, self.pos[v]) + d).abs() <= plane_eps {
                    add_plane(&mut vert_planes[v], pid, &planes, plane_eps);
                }
            }
        }
        self.planes = Arc::from(planes);
        self.vert_planes = vert_planes;
    }

    /// Whether `u` stays on every flat plane it belongs to when moved to `v`.
    fn keeps_planes(&self, u: u32, v: u32) -> bool {
        let pv = self.pos[v as usize];
        ids(&self.vert_planes[u as usize]).all(|pid| {
            let (n, d) = self.planes[pid as usize];
            (dot(n, pv) + d).abs() <= self.plane_eps
        })
    }

    /// Collar invariant for `old -> new`: where `new` faces a plane P of its
    /// vertices (and is flat on no other) or is a sliver within tol of P, `old`
    /// must already have been off P the same way, and the collapse either
    /// slides along `old`'s plane parallel to P (extruded fillets and chamfers
    /// still coarsen) or grows neither area nor longest edge.
    fn keeps_planar_collar(&self, u: u32, v: u32, new_ids: [u32; 3], po: [V3; 3], pn: [V3; 3], no: V3, nn: V3) -> bool {
        let mut pids = [NONE; 12];
        let mut n_pids = 0usize;
        for vid in [u, new_ids[0], new_ids[1], new_ids[2]] {
            for pid in ids(&self.vert_planes[vid as usize]) {
                if !pids[..n_pids].contains(&pid) {
                    pids[n_pids] = pid;
                    n_pids += 1;
                }
            }
        }
        if n_pids == 0 {
            return true;
        }
        let nn2 = dot(nn, nn);
        let eps = self.plane_eps;
        let tol = self.tol;
        let mut flat_on: u32 = NONE;
        for &pid in &pids[..n_pids] {
            let (n, d) = self.planes[pid as usize];
            if pn.iter().all(|&p| (dot(n, p) + d).abs() <= eps) {
                let dn = dot(nn, n);
                if dn > 0.0 && dn * dn >= COS_FLAT * COS_FLAT * nn2 {
                    flat_on = pid;
                    break;
                }
            }
        }
        let no2 = dot(no, no);
        let dv = sub(self.pos[v as usize], self.pos[u as usize]);
        let d_old = dot(no, dv);
        let shrinks = || nn2 <= no2 && max_edge2(pn) <= max_edge2(po);
        let mut mon_ok: Option<bool> = None;
        for &pid in &pids[..n_pids] {
            if pid == flat_on {
                continue;
            }
            let (n, d) = self.planes[pid as usize];
            let dn = dot(nn, n);
            if pn.iter().all(|&p| (dot(n, p) + d).abs() <= eps) {
                // On P but not flat on it (an eps-tall sliver on a crease of P):
                // never create or grow one.
                if (dn <= 0.0 || dn * dn < COS_FLAT * COS_FLAT * nn2) && (!po.iter().all(|&p| (dot(n, p) + d).abs() <= eps) || !*mon_ok.get_or_insert_with(shrinks)) {
                    return false;
                }
                continue;
            }
            let facing = flat_on == NONE && dn * dn > COS_COLLAR * COS_COLLAR * nn2;
            let thin_sliver = pn.iter().all(|&p| (dot(n, p) + d).abs() <= tol);
            if !facing && !thin_sliver {
                continue;
            }
            let do_ = dot(no, n);
            if po.iter().all(|&p| (dot(n, p) + d).abs() <= eps) {
                return false;
            }
            if facing && do_ * do_ <= COS_COLLAR * COS_COLLAR * no2 {
                return false;
            }
            // Sliding along an extruded strip: same height off P, and within eps
            // of `old`'s plane across the line P ∩ plane(old).
            if facing {
                let no_perp2 = (no2 - do_ * do_).max(0.0);
                if (dot(n, dv)).abs() <= eps && no_perp2 > 0.0 && d_old * d_old <= eps * eps * no_perp2 {
                    continue;
                }
            }
            if !*mon_ok.get_or_insert_with(shrinks) {
                return false;
            }
        }
        true
    }

    fn grid(&self) -> (V3, f64) {
        let mut lo = [f64::INFINITY; 3];
        let mut edges = 0.0;
        for t in &self.tris {
            let [a, b] = [t[0], t[1]].map(|i| self.pos[i as usize]);
            (0..3).for_each(|c| lo[c] = lo[c].min(a[c]));
            edges += norm(sub(a, b));
        }
        (lo, BLOCK_EDGES * edges / self.tris.len().max(1) as f64)
    }

    /// Simplifies each block of space (shifted `shift` blocks) alone on one
    /// thread: whole-mesh passes sync all threads every step and scale badly.
    /// Vertices spanning blocks have open fans and stay; the half-shifted
    /// pass and the final `run` take them.
    fn by_blocks(&mut self, tol: f64, field: Option<Field>, (lo, side): (V3, f64), shift: f64) {
        if !(side > 0.0) {
            return;
        }
        let key = |t: u32| -> [i64; 3] {
            let m = centroid(self.tri(self.tris[t as usize]));
            std::array::from_fn(|c| ((m[c] - lo[c]) / side + shift).floor() as i64)
        };
        let mut keyed: Vec<([i64; 3], u32)> = (0..self.tris.len() as u32).into_par_iter().filter(|&t| self.tris[t as usize] != DEAD).map(|t| (key(t), t)).collect();
        keyed.par_sort_unstable();
        let blocks: Vec<&[([i64; 3], u32)]> = keyed.chunk_by(|a, b| a.0 == b.0).collect();
        if blocks.len() < 2 {
            return;
        }
        let done: Vec<Block> = blocks.par_iter().with_min_len(1).map(|b| self.alone(&b.iter().map(|x| x.1).collect::<Vec<_>>(), tol, field)).collect();
        for b in done {
            for (k, &t) in b.tris.iter().enumerate() {
                self.tris[t as usize] = match b.out[k] {
                    DEAD => DEAD,
                    o => o.map(|w| b.verts[w as usize]),
                };
            }
            for (k, &w) in b.verts.iter().enumerate() {
                let w = w as usize;
                (self.quad[w], self.stays[w], self.moved[w], self.vert_planes[w]) = (b.quad[k], b.stays[k], b.moved[k], b.vert_planes[k]);
                if b.owner[k] != NONE {
                    self.owner[w] = b.tris[b.owner[k] as usize];
                }
            }
        }
        self.vt.iter_mut().for_each(Vec::clear);
        for (t, tri) in self.tris.iter().enumerate().filter(|t| *t.1 != DEAD) {
            tri.iter().for_each(|&w| self.vt[w as usize].push(t as u32));
        }
        self.head.fill(NONE);
        for w in 0..self.pos.len() {
            let t = self.owner[w];
            if t != NONE {
                self.next[w] = self.head[t as usize];
                self.head[t as usize] = w as u32;
            }
        }
    }

    fn alone(&self, tris: &[u32], tol: f64, field: Option<Field>) -> Block {
        let tracked = |t: u32| std::iter::successors(Some(self.head[t as usize]).filter(|&w| w != NONE), |&w| Some(self.next[w as usize]).filter(|&w| w != NONE));
        let mut verts: Vec<u32> = tris.iter().flat_map(|&t| self.tris[t as usize].into_iter().chain(tracked(t))).collect();
        verts.sort_unstable();
        verts.dedup();
        let local = |w: u32| verts.binary_search(&w).unwrap() as u32;
        let orig: Vec<V3> = verts.iter().map(|&w| self.orig[w as usize]).collect();
        let pos: Vec<V3> = verts.iter().map(|&w| self.pos[w as usize]).collect();
        let local_tris: Vec<[u32; 3]> = tris.iter().map(|&t| self.tris[t as usize].map(local)).collect();
        let mut s = State::new(&orig, pos, local_tris);
        s.planes = Arc::clone(&self.planes);
        s.plane_eps = self.plane_eps;
        s.tol = self.tol;
        for (k, &w) in verts.iter().enumerate() {
            let w = w as usize;
            s.fixed[k] |= self.fixed[w];
            (s.quad[k], s.stays[k], s.moved[k], s.vert_planes[k]) = (self.quad[w], self.stays[w], self.moved[w], self.vert_planes[w]);
        }
        for (k, &t) in tris.iter().enumerate() {
            for w in tracked(t).map(local) {
                (s.owner[w as usize], s.next[w as usize], s.head[k]) = (k as u32, s.head[k], w);
            }
        }
        s.along_x = self.along_x;
        s.run(tol, field);
        let State { tris: out, quad, stays, owner, moved, vert_planes, .. } = s;
        Block { verts, tris: tris.to_vec(), out, quad, stays, owner, moved, vert_planes }
    }

    fn run(&mut self, tol: f64, field: Option<Field>) {
        let (nv, g) = (self.pos.len(), self.grain);
        let mut cand: Vec<Option<Candidate>> = vec![None; nv];
        let mut dirty: Vec<u32> = (0..nv as u32).filter(|&u| !self.vt[u as usize].is_empty()).collect();
        let mut active: Vec<u32> = Vec::new();
        let mut is_active = vec![false; nv];
        // Refused collapses: the field's verdict stands while u's triangles do,
        // a tracked vertex's until u's neighbourhood changes.
        let mut off_surface: HashMap<u32, Vec<u32>> = HashMap::new();
        let mut off_track: HashMap<u32, Vec<u32>> = HashMap::new();
        let slot: Vec<AtomicU64> = (0..self.tris.len()).map(|_| AtomicU64::new(u64::MAX)).collect();
        let mark: Vec<AtomicBool> = (0..nv).map(|_| AtomicBool::new(false)).collect();
        let touched: Vec<AtomicBool> = (0..nv).map(|_| AtomicBool::new(false)).collect();
        while !dirty.is_empty() {
            let st = &*self;
            let fresh: Vec<Proposal> = dirty
                .par_iter()
                .with_min_len(g)
                .map_init(Plan::default, |scratch, &u| {
                    let refused = [&off_surface, &off_track].map(|m| m.get(&u).map_or(&[][..], |b| &b[..]));
                    st.propose(u, tol, refused, scratch)
                })
                .collect();
            let lists: Vec<Vec<[V3; 2]>> = fresh
                .iter()
                .flat_map(|p| match p {
                    Proposal::Checked(l) => l.iter().map(|c| c.1.clone()).collect(),
                    Proposal::Shape(_) => Vec::new(),
                })
                .collect();
            let mut verdicts = match field {
                Some(f) => passes(f, &lists),
                None => vec![true; lists.len()],
            }
            .into_iter();
            for (&u, p) in dirty.iter().zip(fresh) {
                let c = match p {
                    Proposal::Shape(c) => c,
                    Proposal::Checked(l) => {
                        let mut first = None;
                        let all = !l.is_empty();
                        for (c, _) in l {
                            match verdicts.next().unwrap() {
                                true => first = first.or(Some(c)),
                                false => off_surface.entry(u).or_default().push(c.v),
                            }
                        }
                        // Every collapse refused: the input already strays from the
                        // surface here and coarser only strays further.
                        if all && first.is_none() {
                            self.stays[u as usize] = true;
                        }
                        first
                    }
                };
                cand[u as usize] = c;
                if c.is_some() && !is_active[u as usize] {
                    is_active[u as usize] = true;
                    active.push(u);
                }
            }
            active.retain(|&u| {
                let keep = cand[u as usize].is_some();
                is_active[u as usize] = keep;
                keep
            });

            // Choose collapses least on every triangle of their neighbourhood,
            // a few rounds, so the chosen ones are disjoint.
            let st = &*self;
            let region = |u: u32| {
                let c = cand[u as usize].unwrap();
                st.vt[c.u as usize].iter().chain(&st.vt[c.v as usize]).copied()
            };
            const TAKEN: u64 = 0;
            let mut chosen: Vec<Candidate> = Vec::new();
            let mut open = active.clone();
            for _ in 0..4 {
                open.par_iter().with_min_len(g).for_each(|&u| {
                    let k = cand[u as usize].unwrap().key();
                    region(u).for_each(|t| {
                        slot[t as usize].fetch_min(k, Ordering::Relaxed);
                    });
                });
                let won: Vec<u32> =
                    open.par_iter().with_min_len(g).copied().filter(|&u| region(u).all(|t| slot[t as usize].load(Ordering::Relaxed) == cand[u as usize].unwrap().key())).collect();
                won.par_iter().with_min_len(g).for_each(|&u| region(u).for_each(|t| slot[t as usize].store(TAKEN, Ordering::Relaxed)));
                open.par_iter().with_min_len(g).for_each(|&u| {
                    region(u).for_each(|t| {
                        let _ = slot[t as usize].try_update(Ordering::Relaxed, Ordering::Relaxed, |k| (k != TAKEN).then_some(u64::MAX));
                    });
                });
                chosen.extend(won.iter().map(|&u| cand[u as usize].unwrap()));
                open.retain(|&u| region(u).all(|t| slot[t as usize].load(Ordering::Relaxed) != TAKEN));
                if open.is_empty() {
                    break;
                }
            }
            chosen.par_iter().with_min_len(g).for_each(|c| region(c.u).for_each(|t| slot[t as usize].store(u64::MAX, Ordering::Relaxed)));
            if chosen.is_empty() {
                break;
            }
            let planned: Vec<(Plan, (bool, bool))> = chosen
                .par_iter()
                .with_min_len(g)
                .filter_map(|c| {
                    let mut p = Plan::default();
                    let valid = st.plan(c.u, c.v, &mut p);
                    debug_assert!(valid, "a proposed collapse stays valid while its neighbourhood does");
                    valid.then(|| {
                        let within = st.track(tol, &mut p);
                        (p, (c.checked, within))
                    })
                })
                .collect();
            let tracked: Vec<(u32, u32)> = planned.iter().filter(|p| !p.1.1).map(|p| (p.0.u, p.0.v)).collect();
            let mut plans: Vec<(Plan, bool)> = planned.into_iter().filter(|p| p.1.1).map(|p| (p.0, p.1.0)).collect();
            let surfaced = match field {
                Some(f) => self.refuse(&mut plans, tol, f),
                None => Vec::new(),
            };

            let st = &*self;
            let changed: Vec<u32> = plans
                .par_iter()
                .with_min_len(g)
                .flat_map_iter(|(p, _)| st.vt[p.u as usize].iter().flat_map(|&t| st.tris[t as usize]))
                .filter(|&x| !touched[x as usize].swap(true, Ordering::Relaxed))
                .collect();
            for (p, _) in &plans {
                self.apply(p);
                cand[p.u as usize] = None;
            }
            // A proposal reads its vertex's and neighbours' triangles: redo those
            // next to a change.
            let st = &*self;
            let fresh = |x: u32| !mark[x as usize].swap(true, Ordering::Relaxed);
            let mut next: Vec<u32> =
                changed.par_iter().with_min_len(g).flat_map_iter(|&w| st.vt[w as usize].iter().flat_map(|&t| st.tris[t as usize])).filter(|&x| fresh(x)).collect();
            for &w in &changed {
                off_surface.remove(&w);
            }
            for &w in &next {
                off_track.remove(&w);
            }
            for (map, refused) in [(&mut off_surface, &surfaced), (&mut off_track, &tracked)] {
                for &(u, v) in refused {
                    map.entry(u).or_default().push(v);
                    if fresh(u) {
                        next.push(u);
                    }
                }
            }
            next.par_iter().with_min_len(g).for_each(|&w| mark[w as usize].store(false, Ordering::Relaxed));
            changed.par_iter().with_min_len(g).for_each(|&w| touched[w as usize].store(false, Ordering::Relaxed));
            dirty = next;
        }
    }

    /// Probes at each new triangle's centroid and new edge's midpoint (where
    /// a long thin triangle strays most).
    fn probes(&self, p: &Plan, tol: f64) -> Vec<[V3; 2]> {
        let pv = self.pos[p.v as usize];
        let mut at: Vec<[V3; 2]> = Vec::with_capacity(2 * p.rewrite.len());
        let mut edges: Vec<(u32, V3)> = Vec::new();
        for t in p.rewrite.iter().filter(|r| r.1 != DEAD).map(|r| r.1) {
            let c = self.tri(t);
            let n = normal(c);
            at.push(probe(centroid(c), n, tol));
            for &x in t.iter().filter(|&&x| x != p.v) {
                match edges.iter_mut().find(|e| e.0 == x) {
                    Some(e) => e.1 = std::array::from_fn(|a| e.1[a] + n[a]),
                    None => edges.push((x, n)),
                }
            }
        }
        at.extend(edges.iter().map(|&(x, n)| probe(midpoint(pv, self.pos[x as usize]), n, tol)));
        at
    }

    fn refuse(&self, plans: &mut Vec<(Plan, bool)>, tol: f64, field: Field) -> Vec<(u32, u32)> {
        let g = self.grain;
        let probes: Vec<Vec<[V3; 2]>> = plans.par_iter().with_min_len(g).map(|(p, checked)| if *checked { Vec::new() } else { self.probes(p, tol) }).collect();
        let ok = passes(field, &probes);
        let mut refused = Vec::new();
        let mut keep = ok.into_iter();
        plans.retain(|(p, _)| {
            let k = keep.next().unwrap();
            if !k {
                refused.push((p.u, p.v));
            }
            k
        });
        refused
    }

    fn apply(&mut self, p: &Plan) {
        let (u, v) = (p.u as usize, p.v as usize);
        for &t in &self.vt[u] {
            self.head[t as usize] = NONE;
        }
        for &(t, tri) in &p.rewrite {
            if tri == DEAD {
                for w in self.tris[t as usize] {
                    if w != p.u {
                        self.vt[w as usize].retain(|&x| x != t);
                    }
                }
            } else {
                self.vt[v].push(t);
            }
            self.tris[t as usize] = tri;
        }
        self.vt[u].clear();
        for &(w, t, d) in &p.assign {
            self.owner[w as usize] = t;
            self.moved[w as usize] = d;
            self.next[w as usize] = self.head[t as usize];
            self.head[t as usize] = w;
        }
        let qu = self.quad[u];
        self.quad[v].add(&qu);
        let pu = self.vert_planes[u];
        for pid in ids(&pu) {
            add_plane(&mut self.vert_planes[v], pid, &self.planes, self.plane_eps);
        }
    }

    fn tri(&self, t: [u32; 3]) -> [V3; 3] {
        t.map(|i| self.pos[i as usize])
    }

    fn propose(&self, u: u32, tol: f64, refused: [&[u32]; 2], scratch: &mut Plan) -> Proposal {
        if self.fixed[u as usize] || self.stays[u as usize] {
            return Proposal::Shape(None);
        }
        let q = self.quad[u as usize];
        let mut costs: Vec<(f64, u32)> = self.vt[u as usize]
            .iter()
            .flat_map(|&t| self.tris[t as usize])
            .filter(|&v| v != u && !self.fixed[v as usize] && !refused.iter().any(|r| r.contains(&v)) && self.keeps_planes(u, v))
            .map(|v| {
                let mut qv = q;
                qv.add(&self.quad[v as usize]);
                (qv.eval(self.pos[v as usize]).max(0.0), v)
            })
            .collect();
        costs.sort_unstable_by(|p, q| p.0.total_cmp(&q.0).then(p.1.cmp(&q.1)));
        costs.dedup_by_key(|c| c.1);
        if refused.iter().all(|r| r.is_empty()) {
            let c = costs.into_iter().find(|&(_, v)| self.plan(u, v, scratch));
            return Proposal::Shape(c.map(|(cost, v)| Candidate { cost, u, v, checked: false }));
        }
        let mut list = Vec::new();
        for (cost, v) in costs {
            if self.plan(u, v, scratch) && self.track(tol, scratch) {
                list.push((Candidate { cost, u, v, checked: true }, self.probes(scratch, tol)));
            }
        }
        Proposal::Checked(list)
    }

    fn apexes(&self, u: u32, v: u32) -> Option<(u32, u32)> {
        let mut far = self.vt[u as usize].iter().map(|&t| self.tris[t as usize]).filter(|t| t.contains(&v)).map(|t| t.into_iter().find(|&w| w != u && w != v).unwrap());
        let (a, b) = (far.next()?, far.next()?);
        far.next().is_none().then_some((a, b))
    }

    /// False if collapsing u onto v changes topology or flips a triangle. Far
    /// vertices keep >= 3 neighbours under concurrent collapses: each takes 3
    /// consecutive triangles of the fan, which no other chosen one touches.
    fn plan(&self, u: u32, v: u32, p: &mut Plan) -> bool {
        p.u = u;
        p.v = v;
        p.rewrite.clear();
        p.assign.clear();
        let (tu, tv) = (&self.vt[u as usize], &self.vt[v as usize]);
        let Some((a, b)) = self.apexes(u, v) else { return false };
        // Link condition.
        let shared = tu.iter().flat_map(|&t| self.tris[t as usize]).any(|x| x != u && x != v && x != a && x != b && tv.iter().any(|&t| self.tris[t as usize].contains(&x)));
        if shared || self.vt[a as usize].len() <= 3 || self.vt[b as usize].len() <= 3 {
            return false;
        }
        // An input sliver's orientation is judged against u's whole fan.
        let fan = tu.iter().fold([0.0; 3], |s, &t| {
            let n = normal(self.tri(self.tris[t as usize]));
            [s[0] + n[0], s[1] + n[1], s[2] + n[2]]
        });
        for &t in tu {
            let old = self.tris[t as usize];
            if old.contains(&v) {
                p.rewrite.push((t, DEAD));
                continue;
            }
            let new = old.map(|w| if w == u { v } else { w });
            let (po, pn) = (self.tri(old), self.tri(new));
            let (no, nn) = (normal(po), normal(pn));
            let reference = if has_area(po, no) { no } else { fan };
            if !has_area(pn, nn) || dot(reference, nn) <= 0.0 {
                return false;
            }
            if (0..3).any(|k| (pn[k][0] - pn[(k + 1) % 3][0]).abs() > self.along_x) {
                return false;
            }
            if !self.keeps_planar_collar(u, v, new, po, pn, no, nn) {
                return false;
            }
            p.rewrite.push((t, new));
        }
        true
    }

    /// Retracks u and its triangles' tracked vertices onto v's new fan: false if
    /// one lies beyond tol. Each tries its own rewritten triangle first, or for
    /// a removed triangle (u, v, x), those at x.
    fn track(&self, tol: f64, p: &mut Plan) -> bool {
        let (u, v) = (p.u, p.v);
        let (tu, tv) = (&self.vt[u as usize], &self.vt[v as usize]);
        let after: Vec<(u32, Near)> = tv
            .iter()
            .filter(|&&t| !self.tris[t as usize].contains(&u))
            .map(|&t| (t, Near::new(self.tri(self.tris[t as usize]))))
            .chain(p.rewrite.iter().filter(|r| r.1 != DEAD).map(|&(t, tri)| (t, Near::new(self.tri(tri)))))
            .collect();
        let tol2 = tol * tol;
        let track = |w: u32, first: &[usize], assign: &mut Vec<(u32, u32, f64)>| {
            let q = self.orig[w as usize];
            for k in first.iter().copied().chain(0..after.len()) {
                let d = after[k].1.dist2(q);
                if d <= tol2 {
                    assign.push((w, after[k].0, d.sqrt()));
                    return true;
                }
            }
            false
        };
        if !track(u, &[], &mut p.assign) {
            return false;
        }
        let mut first: Vec<usize> = Vec::with_capacity(4);
        for &t in tu {
            let mut w = self.head[t as usize];
            if w == NONE {
                continue;
            }
            first.clear();
            match after.iter().position(|a| a.0 == t) {
                Some(k) => first.push(k),
                None => {
                    let x = self.tris[t as usize].into_iter().find(|&x| x != u && x != v).unwrap();
                    let has_x = |k: usize| {
                        let t = after[k].0;
                        p.rewrite.iter().find(|r| r.0 == t).map_or(self.tris[t as usize], |r| r.1).contains(&x)
                    };
                    first.extend((0..after.len()).filter(|&k| has_x(k)));
                }
            }
            while w != NONE {
                if !track(w, &first, &mut p.assign) {
                    return false;
                }
                w = self.next[w as usize];
            }
        }
        true
    }

    fn finish(self) -> Simplified {
        let nv = self.pos.len();
        let mut index = vec![NONE; nv];
        let mut verts = Vec::new();
        let tris = self
            .tris
            .iter()
            .filter(|t| **t != DEAD)
            .map(|t| {
                t.map(|w| {
                    if index[w as usize] == NONE {
                        index[w as usize] = verts.len() as u32;
                        verts.push(self.pos[w as usize]);
                    }
                    index[w as usize]
                })
            })
            .collect();
        Simplified { mesh: Mesh { verts, tris }, moved: self.moved }
    }
}

/// Each edge of u's triangles shared by exactly two, opposite ways, in one fan.
fn closed_fan(tris: &[[u32; 3]], tu: &[u32], u: u32) -> bool {
    if tu.len() < 3 {
        return false;
    }
    let step: Vec<(u32, u32)> = tu
        .iter()
        .map(|&t| {
            let tri = tris[t as usize];
            let k = tri.iter().position(|&w| w == u).unwrap();
            (tri[(k + 1) % 3], tri[(k + 2) % 3])
        })
        .collect();
    let mut from: Vec<u32> = step.iter().map(|s| s.0).collect();
    from.sort_unstable();
    if from.windows(2).any(|w| w[0] == w[1]) {
        return false;
    }
    let (start, mut at, mut n) = (step[0].0, step[0].1, 1);
    while at != start {
        match step.iter().find(|s| s.0 == at) {
            Some(s) if n < step.len() => {
                at = s.1;
                n += 1;
            }
            _ => return false,
        }
    }
    n == step.len()
}

#[derive(Clone, Copy, Debug)]
pub struct Deviation {
    pub max: f64,
    pub at: V3,
    /// Samples with no sign change within `reach` (not in `max`).
    pub beyond: usize,
    pub first_beyond: Option<V3>,
}

/// Sampled distance (samples `spacing` apart) from a mesh to `field`'s zero
/// set, each bounded by a sign change along the normal, or the gradient where
/// the normal finds none within a few steps. Not a bound: the mesh can stray
/// between samples, and missed features far from it are not seen.
pub fn deviation(field: Field, grads: &(dyn Fn(&[V3]) -> Vec<[f64; 4]> + Sync), m: &Mesh, spacing: f64, step: f64, reach: f64) -> Deviation {
    let area: Vec<V3> = m.tris.par_iter().map(|t| normal(t.map(|i| m.verts[i as usize]))).collect();
    // Angle-weighted vertex normals lean to neither large nor small triangles.
    let mut vn = vec![[0.0; 3]; m.verts.len()];
    for (t, n) in m.tris.iter().zip(&area) {
        let l = norm(*n);
        if l == 0.0 {
            continue;
        }
        for k in 0..3 {
            let [a, b, c] = [t[k], t[(k + 1) % 3], t[(k + 2) % 3]].map(|i| m.verts[i as usize]);
            let (u, v) = (sub(b, a), sub(c, a));
            let cos = dot(u, v) / (dot(u, u) * dot(v, v)).sqrt();
            let w = libm::acos(cos.clamp(-1.0, 1.0)) / l;
            if w.is_finite() {
                vn[t[k] as usize] = std::array::from_fn(|j| vn[t[k] as usize][j] + w * n[j]);
            }
        }
    }
    let mix = |a: V3, b: V3, t: f64| -> V3 { std::array::from_fn(|c| a[c] + t * (b[c] - a[c])) };
    let len = |a: V3, b: V3| norm(sub(a, b));
    let parts = |l: f64| ((l / spacing).ceil() as usize).clamp(1, 1 << 16);
    // Each edge is sampled once, by the triangle holding it in increasing order.
    let sample = |k: usize, out: &mut Vec<(V3, V3)>| {
        if k < m.verts.len() {
            out.push((m.verts[k], vn[k]));
            return;
        }
        let t = m.tris[k - m.verts.len()];
        let p = t.map(|i| m.verts[i as usize]);
        for e in 0..3 {
            let (i, j) = (t[e] as usize, t[(e + 1) % 3] as usize);
            if i < j {
                let n = 2 * parts(len(m.verts[i], m.verts[j]));
                for s in 1..n {
                    let f = s as f64 / n as f64;
                    out.push((mix(m.verts[i], m.verts[j], f), mix(vn[i], vn[j], f)));
                }
            }
        }
        let e = (0..3).max_by(|&x, &y| len(p[x], p[(x + 1) % 3]).total_cmp(&len(p[y], p[(y + 1) % 3]))).unwrap();
        let (a, b, c) = (p[e], p[(e + 1) % 3], p[(e + 2) % 3]);
        let n = area[k - m.verts.len()];
        let corners = [vn[t[e] as usize], vn[t[(e + 1) % 3] as usize], vn[t[(e + 2) % 3] as usize]];
        let flat = has_area(p, n);
        let foot = {
            let ab = len(a, b);
            let u = ((c[0] - a[0]) * (b[0] - a[0]) + (c[1] - a[1]) * (b[1] - a[1]) + (c[2] - a[2]) * (b[2] - a[2])) / (ab * ab).max(f64::MIN_POSITIVE);
            mix(a, b, u)
        };
        let rows = parts(len(foot, c));
        for r in 0..rows {
            let h = (r as f64 + 0.5) / rows as f64;
            let (l, rr) = (mix(a, c, h), mix(b, c, h));
            let cols = parts(len(l, rr));
            for q in 0..cols {
                let w = (q as f64 + 0.5) / cols as f64;
                let x = mix(l, rr, w);
                let d = if flat { n } else { mix(mix(corners[0], corners[2], h), mix(corners[1], corners[2], h), w) };
                out.push((x, d));
            }
        }
    };
    let mut d = Deviation { max: 0.0, at: [0.0; 3], beyond: 0, first_beyond: None };
    let total = m.verts.len() + m.tris.len();
    for lo in (0..total).step_by(1 << 18) {
        let chunk: Vec<(V3, V3)> = (lo..(lo + (1 << 18)).min(total))
            .into_par_iter()
            .flat_map_iter(|k| {
                let mut v = Vec::new();
                sample(k, &mut v);
                v.into_iter().filter_map(|(p, n)| {
                    let l = norm(n);
                    (l > 0.0).then(|| (p, n.map(|c| c / l)))
                })
            })
            .collect();
        let c = deviation_of(field, grads, &chunk, step, reach);
        d.beyond += c.beyond;
        d.first_beyond = d.first_beyond.or(c.first_beyond);
        if c.max > d.max {
            (d.max, d.at) = (c.max, c.at);
        }
    }
    d
}

fn deviation_of(field: Field, grads: &(dyn Fn(&[V3]) -> Vec<[f64; 4]> + Sync), samples: &[(V3, V3)], step: f64, reach: f64) -> Deviation {
    let f0 = field(&samples.par_iter().map(|s| s.0).collect::<Vec<_>>());
    // A sign change within (lo, hi] along d * dir.
    type Bracket = Option<(f64, f64, f64)>;
    let crossed = |v: f64, v0: f64| v == 0.0 || inside(v) != inside(v0);
    let search = |dir: &[V3], which: &[usize], out: &mut [Bracket]| {
        let point = |i: usize, s: f64| -> V3 { std::array::from_fn(|c| samples[i].0[c] + s * dir[i][c]) };
        let mut open: Vec<usize> = which.to_vec();
        let (mut lo, mut s) = (0.0, step);
        while !open.is_empty() && lo < reach {
            let f = field(&open.par_iter().flat_map_iter(|&i| [point(i, s), point(i, -s)]).collect::<Vec<_>>());
            let found: Vec<Option<f64>> =
                open.par_iter().enumerate().map(|(k, &i)| [(1.0, f[2 * k]), (-1.0, f[2 * k + 1])].into_iter().find(|&(_, v)| crossed(v, f0[i])).map(|x| x.0)).collect();
            for (&i, d) in open.iter().zip(&found) {
                if let Some(d) = d {
                    out[i] = Some((lo, s, *d));
                }
            }
            open = open.iter().zip(&found).filter(|x| x.1.is_none()).map(|x| *x.0).collect();
            (lo, s) = (s, 2.0 * s);
        }
    };
    let normals: Vec<V3> = samples.iter().map(|s| s.1).collect();
    let mut along = vec![None; samples.len()];
    let all: Vec<usize> = (0..samples.len()).filter(|&i| f0[i] != 0.0).collect();
    search(&normals, &all, &mut along);
    // The normal can run along a face the sample lies just off.
    let far: Vec<usize> = all.iter().copied().filter(|&i| along[i].is_none_or(|b| b.1 > 4.0 * step)).collect();
    let g = grads(&far.iter().map(|&i| samples[i].0).collect::<Vec<_>>());
    let mut dir = normals;
    for (&i, g) in far.iter().zip(&g) {
        dir[i] = direction([g[1], g[2], g[3]]).unwrap_or([0.0; 3]);
    }
    let mut across = vec![None; samples.len()];
    search(&dir, &far, &mut across);
    let mut bracket: Vec<Bracket> = vec![None; samples.len()];
    for i in 0..samples.len() {
        bracket[i] = match (along[i], across[i]) {
            (Some(a), Some(b)) if b.1 < a.1 => Some(b),
            (Some(a), _) => Some(a),
            (None, b) => b,
        };
        if across[i].is_none() || bracket[i] != across[i] {
            dir[i] = samples[i].1;
        }
        if f0[i] == 0.0 {
            bracket[i] = Some((0.0, 0.0, 1.0));
        }
    }
    let point = |i: usize, s: f64| -> V3 { std::array::from_fn(|c| samples[i].0[c] + s * dir[i][c]) };
    let top = bracket.iter().flatten().fold(0.0f64, |a, b| a.max(b.1));
    let worst: Vec<usize> = (0..samples.len()).filter(|&i| bracket[i].is_some_and(|b| b.1 == top && b.0 > 0.0)).collect();
    for _ in 0..8 {
        if worst.is_empty() {
            break;
        }
        let f = field(
            &worst
                .iter()
                .map(|&i| {
                    let (lo, hi, d) = bracket[i].unwrap();
                    point(i, d * 0.5 * (lo + hi))
                })
                .collect::<Vec<_>>(),
        );
        for (&i, v) in worst.iter().zip(f) {
            let (lo, hi, d) = bracket[i].unwrap();
            let mid = 0.5 * (lo + hi);
            bracket[i] = Some(if crossed(v, f0[i]) { (lo, mid, d) } else { (mid, hi, d) });
        }
    }
    let open: Vec<usize> = (0..samples.len()).filter(|&i| bracket[i].is_none()).collect();
    let mut d = Deviation { max: 0.0, at: [0.0; 3], beyond: open.len(), first_beyond: open.first().map(|&i| samples[i].0) };
    for (i, b) in bracket.iter().enumerate() {
        if let Some((_, hi, _)) = b
            && *hi > d.max
        {
            (d.max, d.at) = (*hi, samples[i].0);
        }
    }
    d
}

#[cfg(test)]
mod tests {
    use super::*;
    use ink_kernel::mesh::analyze;

    #[test]
    fn collar_checks_plane_inherited_from_removed_vertex() {
        let pos = [[0.0, 0.0, 0.0], [-1.0, 0.0, 0.0], [1.0, 0.0, 0.01], [0.0, 1.0, 0.0]];
        let mut state = State::new(&pos, pos.to_vec(), vec![[0, 2, 3]]);
        state.planes = Arc::from([([0.0, 0.0, 1.0], 0.0)]);
        state.vert_planes[0] = [0, NONE, NONE];
        state.plane_eps = 1e-6;
        state.tol = 0.1;
        let old = [pos[0], pos[2], pos[3]];
        let new = [pos[1], pos[2], pos[3]];
        assert!(!state.keeps_planar_collar(0, 1, [1, 2, 3], old, new, normal(old), normal(new)));
    }

    #[test]
    fn snapping_rejects_inverted_collinear_sliver() {
        let pos = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.01], [2.0, 0.0, 0.02], [0.0, 0.0, 1.0], [0.0, 1.0, 0.0], [-2.0, 0.0, 0.0], [-1.0, -1.0, 0.0], [-1.0, 0.0, 0.0]];
        let tris = vec![[0, 1, 2], [2, 0, 3], [0, 1, 4], [7, 0, 4], [7, 4, 5], [7, 5, 6], [7, 6, 0]];
        let mut state = State::new(&pos, pos.to_vec(), tris);
        state.fixed = vec![true, false, true, true, true, true, true, false];
        let original = state.tri([0, 1, 2]);
        let inverted = [pos[0], [1.0, 0.0, 0.0], pos[2]];
        assert!(!has_area(original, normal(original)));
        assert!(dot(normal(inverted), normal(state.tri([2, 0, 3]))) < 0.0);

        state.snap_planar_rims(0.015, None);

        assert_eq!(state.planes.len(), 1);
        assert_eq!(state.pos[1], pos[1]);

        let mut tris = state.tris;
        tris[0].swap(1, 2);
        let mut state = State::new(&pos, pos.to_vec(), tris);
        state.fixed = vec![true, false, true, true, true, true, true, false];
        state.snap_planar_rims(0.015, None);
        assert_eq!(state.pos[1], inverted[1]);
    }

    fn subdivided_box(wx: f64, wy: f64, h: f64, nx: usize, ny: usize, nz: usize, rim_dz: impl Fn(usize, usize) -> f64) -> Mesh {
        let mut idx: HashMap<(usize, usize, usize), u32> = HashMap::new();
        let mut verts: Vec<V3> = Vec::new();
        let mut vert = |ix: usize, iy: usize, iz: usize| -> u32 {
            *idx.entry((ix, iy, iz)).or_insert_with(|| {
                let x = -0.5 * wx + wx * (ix as f64 / nx as f64);
                let y = -0.5 * wy + wy * (iy as f64 / ny as f64);
                let mut z = h * (iz as f64 / nz as f64);
                if iz == nz && (ix == 0 || ix == nx || iy == 0 || iy == ny) {
                    z += rim_dz(ix, iy);
                }
                let id = verts.len() as u32;
                verts.push([x, y, z]);
                id
            })
        };
        let mut tris: Vec<[u32; 3]> = Vec::new();
        for ix in 0..nx {
            for iy in 0..ny {
                let (a, b, c, d) = (vert(ix, iy, nz), vert(ix + 1, iy, nz), vert(ix + 1, iy + 1, nz), vert(ix, iy + 1, nz));
                tris.extend([[a, b, c], [a, c, d]]);
                let (a, b, c, d) = (vert(ix, iy, 0), vert(ix + 1, iy, 0), vert(ix + 1, iy + 1, 0), vert(ix, iy + 1, 0));
                tris.extend([[a, c, b], [a, d, c]]);
            }
        }
        for ix in 0..nx {
            for iz in 0..nz {
                let (a, b, c, d) = (vert(ix, 0, iz), vert(ix + 1, 0, iz), vert(ix + 1, 0, iz + 1), vert(ix, 0, iz + 1));
                tris.extend([[a, b, c], [a, c, d]]);
                let (a, b, c, d) = (vert(ix, ny, iz), vert(ix + 1, ny, iz), vert(ix + 1, ny, iz + 1), vert(ix, ny, iz + 1));
                tris.extend([[a, c, b], [a, d, c]]);
            }
        }
        for iy in 0..ny {
            for iz in 0..nz {
                let (a, b, c, d) = (vert(nx, iy, iz), vert(nx, iy + 1, iz), vert(nx, iy + 1, iz + 1), vert(nx, iy, iz + 1));
                tris.extend([[a, b, c], [a, c, d]]);
                let (a, b, c, d) = (vert(0, iy, iz), vert(0, iy + 1, iz), vert(0, iy + 1, iz + 1), vert(0, iy, iz + 1));
                tris.extend([[a, c, b], [a, d, c]]);
            }
        }
        Mesh { verts, tris }
    }

    fn subdivided_cylinder(r: f64, h: f64, n_theta: usize, n_r: usize, n_z: usize, rim_dz: impl Fn(usize) -> f64) -> Mesh {
        let mut verts: Vec<V3> = Vec::new();
        let top_c = verts.len() as u32;
        verts.push([0.0, 0.0, h]);
        let bot_c = verts.len() as u32;
        verts.push([0.0, 0.0, 0.0]);

        let mut top_ring = vec![vec![0u32; n_theta]; n_r + 1];
        let mut bot_ring = vec![vec![0u32; n_theta]; n_r + 1];
        for ir in 1..=n_r {
            let rad = r * (ir as f64 / n_r as f64);
            for it in 0..n_theta {
                let ang = std::f64::consts::TAU * (it as f64 / n_theta as f64);
                let (x, y) = (rad * ang.cos(), rad * ang.sin());
                let dz = if ir == n_r { rim_dz(it) } else { 0.0 };
                top_ring[ir][it] = verts.len() as u32;
                verts.push([x, y, h + dz]);
                bot_ring[ir][it] = verts.len() as u32;
                verts.push([x, y, 0.0]);
            }
        }
        let mut wall = vec![vec![0u32; n_theta]; n_z + 1];
        for it in 0..n_theta {
            wall[0][it] = bot_ring[n_r][it];
            wall[n_z][it] = top_ring[n_r][it];
        }
        for iz in 1..n_z {
            let z = h * (iz as f64 / n_z as f64);
            for it in 0..n_theta {
                let ang = std::f64::consts::TAU * (it as f64 / n_theta as f64);
                wall[iz][it] = verts.len() as u32;
                verts.push([r * ang.cos(), r * ang.sin(), z]);
            }
        }
        let mut tris: Vec<[u32; 3]> = Vec::new();
        for it in 0..n_theta {
            let it1 = (it + 1) % n_theta;
            tris.push([top_c, top_ring[1][it], top_ring[1][it1]]);
            tris.push([bot_c, bot_ring[1][it1], bot_ring[1][it]]);
            for ir in 1..n_r {
                let (a, b, c, d) = (top_ring[ir][it], top_ring[ir + 1][it], top_ring[ir + 1][it1], top_ring[ir][it1]);
                tris.extend([[a, b, c], [a, c, d]]);
                let (a, b, c, d) = (bot_ring[ir][it], bot_ring[ir + 1][it], bot_ring[ir + 1][it1], bot_ring[ir][it1]);
                tris.extend([[a, c, b], [a, d, c]]);
            }
            for iz in 0..n_z {
                let (a, b, c, d) = (wall[iz][it], wall[iz][it1], wall[iz + 1][it1], wall[iz + 1][it]);
                tris.extend([[a, b, c], [a, c, d]]);
            }
        }
        Mesh { verts, tris }
    }

    fn rot(p: V3) -> V3 {
        let (a, b, c) = (0.61f64, 0.43f64, 0.87f64);
        let (sa, ca, sb, cb, sc, cc) = (a.sin(), a.cos(), b.sin(), b.cos(), c.sin(), c.cos());
        let p1 = [p[0], ca * p[1] - sa * p[2], sa * p[1] + ca * p[2]];
        let p2 = [cb * p1[0] + sb * p1[2], p1[1], -sb * p1[0] + cb * p1[2]];
        [cc * p2[0] - sc * p2[1], sc * p2[0] + cc * p2[1], p2[2]]
    }

    fn tilted(p: V3) -> V3 {
        let r = rot(p);
        [r[0] + 13.7, r[1] - 4.2, r[2] + 8.1]
    }

    fn brute_max_dist(out: &Mesh, pts: &[V3]) -> f64 {
        let nears: Vec<Near> = out.tris.iter().map(|t| Near::new(t.map(|i| out.verts[i as usize]))).collect();
        pts.iter().map(|&p| nears.iter().map(|n| n.dist2(p)).fold(f64::INFINITY, f64::min).sqrt()).fold(0.0, f64::max)
    }

    #[test]
    fn flat_face_stays_flat_with_perturbed_rim() {
        let m = subdivided_box(20.0, 20.0, 7.0, 16, 16, 6, |ix, iy| if (ix + iy) % 2 == 0 { 0.003 } else { -0.003 });
        let tol = 0.005;
        let s = simplify(&m, tol, None, None, &[]);
        let a = analyze(&s.mesh);
        assert_eq!((a.boundary_edges, a.nonmanifold_edges, a.shells.len()), (0, 0, 1), "closed manifold");
        assert!(s.moved.iter().all(|&d| d <= tol + 1e-12), "moved bound violated");
        assert!(brute_max_dist(&s.mesh, &m.verts) <= tol + 1e-9, "brute-force distance exceeded tol");
        assert!(s.mesh.tris.len() * 20 < m.tris.len(), "weak reduction: {} of {}", s.mesh.tris.len(), m.tris.len());
        let mut top_tris = 0;
        for t in &s.mesh.tris {
            let p = t.map(|i| s.mesh.verts[i as usize]);
            let n = normal(p);
            let l = norm(n);
            if l > 0.0 && n[2] / l > 0.99 {
                top_tris += 1;
                for v in p {
                    assert!((v[2] - 7.0).abs() < 1e-5, "top face vertex off plane: z = {}", v[2]);
                }
            }
        }
        assert!(top_tris > 0);
    }

    #[test]
    fn tilted_flat_face_stays_flat_with_perturbed_rim() {
        let m0 = subdivided_box(20.0, 20.0, 7.0, 14, 14, 6, |ix, iy| 0.003 * ((ix as f64 * 0.7 + iy as f64 * 1.1).sin()));
        let m = Mesh { verts: m0.verts.iter().map(|&p| tilted(p)).collect(), tris: m0.tris };
        let top_n = rot([0.0, 0.0, 1.0]);
        let top_d = -dot(top_n, tilted([0.0, 0.0, 7.0]));
        let tol = 0.005;
        let s = simplify(&m, tol, None, None, &[]);
        let st = analyze(&s.mesh);
        assert_eq!((st.boundary_edges, st.nonmanifold_edges, st.shells.len()), (0, 0, 1));
        assert!(s.moved.iter().all(|&d| d <= tol + 1e-12));
        assert!(brute_max_dist(&s.mesh, &m.verts) <= tol + 1e-9);
        assert!(s.mesh.tris.len() * 20 < m.tris.len(), "weak reduction: {} of {}", s.mesh.tris.len(), m.tris.len());
        let mut top_tris = 0;
        for t in &s.mesh.tris {
            let p = t.map(|i| s.mesh.verts[i as usize]);
            let n = normal(p);
            let l = norm(n);
            if l > 0.0 && dot(n, top_n) / l > 0.99 {
                top_tris += 1;
                for v in p {
                    let err = (dot(top_n, v) + top_d).abs();
                    assert!(err < 1e-5, "tilted top face vertex off plane by {err}");
                }
            }
        }
        assert!(top_tris > 0);
    }

    #[test]
    fn cylinder_top_stays_flat_while_curved_wall_stays_round() {
        let r = 15.0;
        let m = subdivided_cylinder(r, 7.0, 96, 8, 8, |it| 0.003 * ((it as f64 * 0.5).sin()));
        let tol = 0.005;
        let s = simplify(&m, tol, None, None, &[]);
        let st = analyze(&s.mesh);
        assert_eq!((st.boundary_edges, st.nonmanifold_edges, st.shells.len()), (0, 0, 1));
        assert!(s.moved.iter().all(|&d| d <= tol + 1e-12));
        assert!(brute_max_dist(&s.mesh, &m.verts) <= tol + 1e-9);
        assert!(s.mesh.tris.len() * 4 < m.tris.len(), "weak reduction: {} of {}", s.mesh.tris.len(), m.tris.len());
        let mut top_tris = 0;
        let mut wall_tris = 0;
        for t in &s.mesh.tris {
            let p = t.map(|i| s.mesh.verts[i as usize]);
            let n = normal(p);
            let l = norm(n);
            if l == 0.0 {
                continue;
            }
            let nz = n[2] / l;
            if nz > 0.99 {
                top_tris += 1;
                for v in p {
                    assert!((v[2] - 7.0).abs() < 1e-5, "cylinder top vertex off z=7: {}", v[2]);
                }
            } else if nz.abs() < 0.1 {
                wall_tris += 1;
                for v in p {
                    let rad = (v[0] * v[0] + v[1] * v[1]).sqrt();
                    assert!((rad - r).abs() <= tol + 1e-9, "wall vertex radial drift: {rad} vs {r}");
                }
            }
        }
        assert!(top_tris > 0 && wall_tris > 0);
    }

    #[test]
    fn kept_vertices_do_not_move_and_over_tol_rim_stays_within_bound() {
        let m = subdivided_box(20.0, 20.0, 7.0, 12, 12, 4, |ix, iy| if ix == 0 && iy == 6 { 0.008 } else { 0.003 });
        let tol = 0.005;
        let mut keep = vec![false; m.verts.len()];
        let kept_idx = m.verts.iter().position(|v| (v[0] - 10.0).abs() < 1e-9 && v[1].abs() < 1e-9 && v[2] > 6.9).unwrap();
        keep[kept_idx] = true;
        let s = simplify(&m, tol, None, None, &keep);
        let st = analyze(&s.mesh);
        assert_eq!((st.boundary_edges, st.nonmanifold_edges, st.shells.len()), (0, 0, 1));
        assert!(s.moved.iter().all(|&d| d <= tol + 1e-12), "moved exceeded tol");
        assert!(brute_max_dist(&s.mesh, &m.verts) <= tol + 1e-9, "brute-force distance exceeded tol");
        assert_eq!(s.moved[kept_idx], 0.0, "kept vertex moved");
        assert!(s.mesh.verts.contains(&m.verts[kept_idx]), "kept vertex missing from output");
    }

    #[test]
    fn unsnapped_rim_collar_invariant_on_axis_aligned_and_tilted_planes() {
        let tol = 0.005;
        let check = |xform: &dyn Fn(V3) -> V3, rot_n: &dyn Fn(V3) -> V3, label: &str| {
            let m0 = subdivided_box(20.0, 20.0, 7.0, 16, 16, 6, |ix, iy| match (ix, iy) {
                (0, 8) => -0.002,
                (16, 8) => 0.008,
                (8, 0) => -0.006,
                _ => 0.003,
            });
            let mut keep = vec![false; m0.verts.len()];
            let kept_idx = m0.verts.iter().position(|v| (v[0] + 10.0).abs() < 1e-9 && v[1].abs() < 1e-9 && v[2] > 6.9).unwrap();
            keep[kept_idx] = true;
            let m = Mesh { verts: m0.verts.iter().map(|&p| xform(p)).collect(), tris: m0.tris };
            let top_n = rot_n([0.0, 0.0, 1.0]);
            let top_d = -dot(top_n, xform([0.0, 0.0, 7.0]));
            let max_edge = |p: [V3; 3]| (0..3).map(|k| norm(sub(p[(k + 1) % 3], p[k]))).fold(0.0, f64::max);
            let off_stats = |mesh: &Mesh| -> (f64, f64, f64, f64) {
                let (mut max_a, mut max_e, mut flat_area, mut off_area) = (0.0f64, 0.0f64, 0.0f64, 0.0f64);
                for t in &mesh.tris {
                    let p = t.map(|i| mesh.verts[i as usize]);
                    let n = normal(p);
                    let l = norm(n);
                    if l == 0.0 || (dot(n, top_n) / l).abs() <= 0.5 {
                        continue;
                    }
                    let dists = p.map(|v| (dot(top_n, v) + top_d).abs());
                    let min_d = dists.into_iter().fold(f64::INFINITY, f64::min);
                    let max_d = dists.into_iter().fold(0.0, f64::max);
                    if min_d > 1e-4 {
                        continue;
                    }
                    let area = 0.5 * l;
                    if max_d > 1e-5 {
                        off_area += area;
                        max_a = max_a.max(area);
                        max_e = max_e.max(max_edge(p));
                    } else {
                        flat_area += area;
                    }
                }
                (max_a, max_e, flat_area, off_area)
            };
            let (in_max_a, in_max_e, _, _) = off_stats(&m);
            assert!(in_max_a > 0.0 && in_max_e > 0.0);

            let s = simplify(&m, tol, None, None, &keep);
            let st = analyze(&s.mesh);
            assert_eq!((st.boundary_edges, st.nonmanifold_edges, st.shells.len()), (0, 0, 1), "{label}: closed manifold");
            assert!(s.moved.iter().all(|&d| d <= tol + 1e-12), "{label}: moved bound violated");
            assert!(brute_max_dist(&s.mesh, &m.verts) <= tol + 1e-9, "{label}: brute distance violated");
            assert_eq!(s.moved[kept_idx], 0.0, "{label}: kept vertex moved");
            assert!(s.mesh.tris.len() * 8 < m.tris.len(), "{label}: weak reduction {} of {}", s.mesh.tris.len(), m.tris.len());

            let (out_max_a, out_max_e, flat_area, off_area) = off_stats(&s.mesh);
            // At most the 2-cell fan of one unsnapped rim vertex.
            assert!(out_max_a <= 2.05 * in_max_a, "{label}: off-plane triangle stretched in area: {out_max_a} vs input collar {in_max_a}");
            assert!(out_max_e <= 1.5 * in_max_e, "{label}: off-plane triangle stretched in edge length: {out_max_e} vs input collar {in_max_e}");
            assert!(flat_area > 380.0, "{label}: flat face area too small ({flat_area}, off_area={off_area})");
        };

        check(&|p| p, &|n| n, "axis-aligned");
        check(&tilted, &rot, "tilted");
    }

    #[test]
    fn concave_boss_on_flat_plate_stays_dead_flat() {
        // Perturbed concave boss-base crease plus a crease sliver on y = -4: a
        // multi-plane snap must step down, not revert the boss corners off z = 7.
        let (nxy, nz_p, nz_b) = (12usize, 4usize, 4usize);
        let (b0, b1) = (4usize, 8usize);
        let mut idx: HashMap<(usize, usize, usize), u32> = HashMap::new();
        let mut verts: Vec<V3> = Vec::new();
        let mut vert = |ix: usize, iy: usize, iz: usize| -> u32 {
            *idx.entry((ix, iy, iz)).or_insert_with(|| {
                let mut x = -12.0 + 24.0 * (ix as f64 / nxy as f64);
                let mut y = -12.0 + 24.0 * (iy as f64 / nxy as f64);
                let mut z = if iz <= nz_p { 7.0 * (iz as f64 / nz_p as f64) } else { 7.0 + 7.0 * ((iz - nz_p) as f64 / nz_b as f64) };
                let on_boss_ring = iz == nz_p && ((ix == b0 || ix == b1) && (b0..=b1).contains(&iy) || (iy == b0 || iy == b1) && (b0..=b1).contains(&ix));
                if on_boss_ring {
                    if ix == 6 && iy == b0 {
                        y -= 0.0004;
                        z += 0.0016;
                    } else {
                        z += 0.00033;
                        if ix == b0 {
                            x -= 0.0014;
                        } else if ix == b1 {
                            x += 0.0014;
                        }
                        if iy == b0 {
                            y -= 0.0014;
                        } else if iy == b1 {
                            y += 0.0014;
                        }
                    }
                }
                let id = verts.len() as u32;
                verts.push([x, y, z]);
                id
            })
        };
        let mut tris: Vec<[u32; 3]> = Vec::new();
        for ix in 0..nxy {
            for iy in 0..nxy {
                let (a, b, c, d) = (vert(ix, iy, 0), vert(ix + 1, iy, 0), vert(ix + 1, iy + 1, 0), vert(ix, iy + 1, 0));
                tris.extend([[a, c, b], [a, d, c]]);
            }
        }
        for iz in 0..nz_p {
            for ix in 0..nxy {
                let (a, b, c, d) = (vert(ix, 0, iz), vert(ix + 1, 0, iz), vert(ix + 1, 0, iz + 1), vert(ix, 0, iz + 1));
                tris.extend([[a, b, c], [a, c, d]]);
                let (a, b, c, d) = (vert(ix, nxy, iz), vert(ix + 1, nxy, iz), vert(ix + 1, nxy, iz + 1), vert(ix, nxy, iz + 1));
                tris.extend([[a, c, b], [a, d, c]]);
            }
            for iy in 0..nxy {
                let (a, b, c, d) = (vert(nxy, iy, iz), vert(nxy, iy + 1, iz), vert(nxy, iy + 1, iz + 1), vert(nxy, iy, iz + 1));
                tris.extend([[a, b, c], [a, c, d]]);
                let (a, b, c, d) = (vert(0, iy, iz), vert(0, iy + 1, iz), vert(0, iy + 1, iz + 1), vert(0, iy, iz + 1));
                tris.extend([[a, c, b], [a, d, c]]);
            }
        }
        for ix in 0..nxy {
            for iy in 0..nxy {
                if (b0..b1).contains(&ix) && (b0..b1).contains(&iy) {
                    continue;
                }
                if iy == b0 - 1 && (ix == 5 || ix == 6) {
                    continue;
                }
                let (a, b, c, d) = (vert(ix, iy, nz_p), vert(ix + 1, iy, nz_p), vert(ix + 1, iy + 1, nz_p), vert(ix, iy + 1, nz_p));
                tris.extend([[a, b, c], [a, c, d]]);
            }
        }
        {
            let (a, b, c) = (vert(5, b0 - 1, nz_p), vert(6, b0 - 1, nz_p), vert(7, b0 - 1, nz_p));
            let (p, m, q) = (vert(5, b0, nz_p), vert(6, b0, nz_p), vert(7, b0, nz_p));
            tris.extend([[a, b, p], [b, c, q], [b, q, p], [p, q, m]]);
        }
        for iz in nz_p..(nz_p + nz_b) {
            for ix in b0..b1 {
                let (a, b, c, d) = (vert(ix, b0, iz), vert(ix + 1, b0, iz), vert(ix + 1, b0, iz + 1), vert(ix, b0, iz + 1));
                tris.extend([[a, b, c], [a, c, d]]);
                let (a, b, c, d) = (vert(ix, b1, iz), vert(ix + 1, b1, iz), vert(ix + 1, b1, iz + 1), vert(ix, b1, iz + 1));
                tris.extend([[a, c, b], [a, d, c]]);
            }
            for iy in b0..b1 {
                let (a, b, c, d) = (vert(b1, iy, iz), vert(b1, iy + 1, iz), vert(b1, iy + 1, iz + 1), vert(b1, iy, iz + 1));
                tris.extend([[a, b, c], [a, c, d]]);
                let (a, b, c, d) = (vert(b0, iy, iz), vert(b0, iy + 1, iz), vert(b0, iy + 1, iz + 1), vert(b0, iy, iz + 1));
                tris.extend([[a, c, b], [a, d, c]]);
            }
        }
        for ix in b0..b1 {
            for iy in b0..b1 {
                let (a, b, c, d) = (vert(ix, iy, nz_p + nz_b), vert(ix + 1, iy, nz_p + nz_b), vert(ix + 1, iy + 1, nz_p + nz_b), vert(ix, iy + 1, nz_p + nz_b));
                tris.extend([[a, b, c], [a, c, d]]);
            }
        }
        let m = Mesh { verts, tris };
        let init = analyze(&m);
        assert_eq!((init.boundary_edges, init.nonmanifold_edges, init.shells.len()), (0, 0, 1), "input boss mesh closed manifold");

        let sdf = |pts: &[V3]| -> Vec<f64> {
            let box_sdf = |p: V3, hx: f64, hy: f64, z0: f64, z1: f64| -> f64 {
                let qx = p[0].abs() - hx;
                let qy = p[1].abs() - hy;
                let qz = (p[2] - 0.5 * (z0 + z1)).abs() - 0.5 * (z1 - z0);
                let ox = qx.max(0.0);
                let oy = qy.max(0.0);
                let oz = qz.max(0.0);
                (ox * ox + oy * oy + oz * oz).sqrt() + qx.max(qy).max(qz).min(0.0)
            };
            pts.iter().map(|&p| box_sdf(p, 12.0, 12.0, 0.0, 7.0).min(box_sdf(p, 4.0, 4.0, 7.0, 14.0))).collect()
        };
        let tol = 0.005;
        for (label, field) in [("no-field", None), ("with-field", Some(&sdf as Field))] {
            let s = simplify(&m, tol, field, None, &[]);
            let st = analyze(&s.mesh);
            assert_eq!((st.boundary_edges, st.nonmanifold_edges, st.shells.len()), (0, 0, 1), "{label}: closed manifold");
            assert!(s.moved.iter().all(|&d| d <= tol + 1e-12), "{label}: moved exceeded tol");
            assert!(brute_max_dist(&s.mesh, &m.verts) <= tol + 1e-9, "{label}: brute distance exceeded tol");
            assert!(s.mesh.tris.len() * 10 < m.tris.len(), "{label}: weak reduction {} of {}", s.mesh.tris.len(), m.tris.len());
            let mut plate_top_area = 0.0;
            for t in &s.mesh.tris {
                let p = t.map(|i| s.mesh.verts[i as usize]);
                let n = normal(p);
                let l = norm(n);
                if l == 0.0 {
                    continue;
                }
                let nz = n[2] / l;
                if nz > 0.5 && p.iter().any(|v| (v[2] - 7.0).abs() < 0.5) {
                    plate_top_area += 0.5 * l;
                    for v in p {
                        assert!((v[2] - 7.0).abs() < 1e-5, "{label}: concave boss plate face off z=7.0: v={v:?}");
                    }
                }
            }
            assert!((plate_top_area - 512.0).abs() < 1.0, "{label}: unexpected plate top area {plate_top_area}");
        }
    }
}
