//! Viewing and export meshes: a field meshed and simplified, with the field's normals at triangle corners and
//! paint cut where it steps (no triangle spans two paints). Cached on disk by tapes, box, context and options.

use ink_core::V3;
use ink_core::eval::{Ctx, eval_interval};
use ink_core::interval::I;
use ink_core::tape::Tape;
use ink_core::v3::{norm, normal, sub};
use ink_kernel::mesh::{Limit, Mesh, Unresolved, mesh_whole};
use ink_kernel::octree::Local;
use std::sync::Arc;

/// Sampled at `res`, simplified to `tol` (else `tol_per_res` of res), triangles kept short along x for a strip
/// bent round arcs as tight as `bend`; res doubles while `limit` is exceeded (ink_kernel::mesh::mesh_checked).
#[derive(Clone, Copy, Debug)]
pub struct How {
    pub res: f64,
    pub limit: Limit,
    pub tol: Option<f64>,
    pub tol_per_res: f64,
    pub bend: Option<f64>,
    /// No triangle passes through another (`simplify_uncrossed`), for other programs to read as a solid.
    pub export: bool,
}

#[derive(Clone, Debug, serde::Serialize, serde::Deserialize)]
pub struct Viewed {
    pub verts: Vec<V3>,
    pub tris: Vec<[u32; 3]>,
    /// Three unit field normals per triangle.
    pub normals: Vec<[f32; 3]>,
    /// Where each vertex's paint is read (`beneath`).
    pub paint_at: Vec<V3>,
    pub res: f64,
    pub tol: f64,
    /// Triangles at res, before simplification.
    pub uniform_triangles: usize,
    /// Machine instructions spent reading paint, and the field once sampled.
    pub paint_work: usize,
    pub field_work: usize,
    /// The farthest a vertex at res moved from the result (<= tol).
    pub moved: f64,
    pub unresolved: Unresolved,
    #[serde(skip)]
    pub cached: bool,
}

impl Viewed {
    pub fn mesh(&self) -> Mesh {
        Mesh { verts: self.verts.clone(), tris: self.tris.clone() }
    }
}

pub static HITS: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
pub static MADE: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);

/// A visible change in a paint value (0 to 1).
const PAINT_STEP: f64 = 1.0 / 64.0;

/// Paint is read this fraction of res beneath the surface: a paint chosen by a body's own field (zero on the
/// surface) would otherwise flip point to point; small so thin material still reads its own paint.
const BENEATH_PER_RES: f64 = 1e-3;

/// Triangles across which a paint steps stay as sampled and are cut along the step (`cut_paint`).
pub fn mesh(tape: &Arc<Tape>, paint: &[Arc<Tape>], ctx: &Ctx, lo: V3, hi: V3, how: How) -> Viewed {
    let tapes: Vec<&Tape> = std::iter::once(&**tape).chain(paint.iter().map(|t| &**t)).collect();
    let (key, ctx) = ink_kernel::cache::ask_region(crate::code(), "seen mesh", &tapes, ctx, (lo, hi), |fp| {
        fp.f64(how.res).f64(how.limit.bricks as f64).f64(how.limit.search).f64(how.tol.unwrap_or(-1.0)).f64(how.tol_per_res);
        fp.f64(how.bend.unwrap_or(-1.0)).f64(how.export as u8 as f64);
    });
    if let Some(v) = key.and_then(|k| ink_kernel::cache::load::<Viewed>(KIND, k)) {
        HITS.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        ink_kernel::cache::served();
        return Viewed { cached: true, ..v };
    }
    MADE.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
    let v = make(tape, paint, &ctx, lo, hi, how);
    ink_kernel::cache::computed();
    if let Some(k) = key {
        ink_kernel::cache::store(KIND, k, &v);
    }
    v
}

const AREA_SAMPLES: f64 = 1000.0;

const AREA_CELLS: f64 = 2048.0;

/// Surface area in lo..hi (about two triangles per res squared) from one tangent-plane sample per crossed cell,
/// refined from 16 cells across toward AREA_SAMPLES points; a fold within a cell counts once. Cached.
pub fn surface(tape: &Arc<Tape>, ctx: &Ctx, lo: V3, hi: V3) -> f64 {
    ink_kernel::cache::memo_region(
        crate::code(),
        "seen surface",
        &[&**tape],
        ctx,
        (lo, hi),
        |_| {},
        |ctx| {
            let mut cells: f64 = 16.0;
            loop {
                let (found, _) = ink_kernel::feature::surface(tape, ctx, lo, hi, cells);
                let n = found.len() as f64;
                if n >= AREA_SAMPLES / 2.0 || cells >= AREA_CELLS {
                    return found.iter().map(|p| p.2).sum::<f64>();
                }
                cells = (cells * (AREA_SAMPLES / n.max(1.0)).sqrt()).min(AREA_CELLS);
            }
        },
    )
}

const KIND: &str = "meshes";

pub fn make(tape: &Arc<Tape>, paint: &[Arc<Tape>], ctx: &Ctx, lo: V3, hi: V3, how: How) -> Viewed {
    made(tape, paint, ctx, lo, hi, how).0
}

/// `make`, and the paint reads it cost (`Paint::reads`).
fn made(tape: &Arc<Tape>, paint: &[Arc<Tape>], ctx: &Ctx, lo: V3, hi: V3, how: How) -> (Viewed, [usize; 3]) {
    let (mut h, mut limit) = (how.res, how.limit);
    // Paint-uniform blocks may be drawn whole, except for a strip bent round arcs.
    let even = |b| paint_fits(paint, ctx, b);
    let even = how.bend.is_none().then_some(&even as &ink_kernel::mesh::Even<'_>);
    let (fine, mut unresolved) = loop {
        match mesh_whole(tape, ctx, lo, hi, h, limit, how.tol.unwrap_or(how.tol_per_res * h), even) {
            Some(m) => break m,
            None => (h, limit.search) = (2.0 * h, 0.25 * limit.search),
        }
    };
    if h > how.res {
        unresolved.refused = how.res;
    }
    let tol = how.tol.unwrap_or(how.tol_per_res * h);
    let uniform_triangles = fine.tris.len();
    let local = Local::new(tape, ctx, lo, 8.0 * h);
    let field = |p: &[V3]| local.eval(p);
    let under = |p: &[V3]| beneath(&local, p, BENEATH_PER_RES * h);
    let paint = Paint { tapes: paint, ctx, under: &under, origin: lo, size: 8.0 * h, reads: Default::default() };
    let fine = split_paint(fine, &paint, &local, h);
    let (m, moved) = if tol > 0.0 {
        let keep = paint_steps(&fine, &paint);
        let simplify = if how.export { crate::simplify::simplify_uncrossed } else { crate::simplify::simplify };
        let simple = simplify(&fine, tol, Some(&field), how.bend.map(|r| (8.0 * r * tol).sqrt()), &keep);
        (simple.mesh, simple.moved.iter().fold(0.0f64, |a, &d| a.max(d)))
    } else {
        (fine, 0.0)
    };
    let m = cut_paint(m, &paint, h);
    let normals = corner_normals(&m, &field, &|p: &[V3]| local.grads(p), &creased(&local, ctx, &m.verts, tol.max(h * f64::EPSILON)), h);
    let paint_at = under(&m.verts);
    let reads = paint.reads.get();
    let v = Viewed {
        verts: m.verts,
        tris: m.tris,
        normals,
        paint_at,
        res: h,
        tol,
        uniform_triangles,
        paint_work: reads[1] + reads[2],
        field_work: local.work() + local.blocks_work(),
        moved,
        unresolved,
        cached: false,
    };
    (v, reads)
}

fn paint_fits(tapes: &[Arc<Tape>], ctx: &Ctx, b: [I; 3]) -> bool {
    tapes.iter().all(|tape| {
        let r = eval_interval(tape, ctx, b, None);
        r.hi.clamp(0.0, 1.0) - r.lo.clamp(0.0, 1.0) <= PAINT_STEP
    })
}

fn lerp(a: V3, b: V3, s: f64) -> V3 {
    std::array::from_fn(|k| a[k] + s * (b[k] - a[k]))
}

/// Vertices of triangles across which a paint jumps (not a gradient or a pattern finer than sampling, which
/// simplifying blends): the change stays within a quarter of a quarter of an edge and is over half of it there.
fn paint_steps(m: &Mesh, paint: &Paint) -> Vec<bool> {
    if paint.tapes.is_empty() {
        return Vec::new();
    }
    let mut keep = vec![false; m.verts.len()];
    for (f, s) in stepping(m, &paint.at(&m.verts), paint).into_iter().enumerate() {
        if s {
            m.tris[f].iter().for_each(|&i| keep[i as usize] = true);
        }
    }
    keep
}

fn stepping(m: &Mesh, at: &[f64], paint: &Paint) -> Vec<bool> {
    let mut steps = vec![false; m.tris.len()];
    let n = paint.tapes.len();
    for j in 0..n {
        let eval = |pts: &[V3]| paint.read(j..j + 1, pts);
        let v: Vec<f64> = at.iter().skip(j).step_by(n).copied().collect();
        let mut open: Vec<(usize, [V3; 2], [f64; 2], f64)> = Vec::new();
        for (f, t) in m.tris.iter().enumerate() {
            for e in 0..3 {
                let (a, b) = (t[e] as usize, t[(e + 1) % 3] as usize);
                let d = (v[a] - v[b]).abs();
                if d > PAINT_STEP {
                    open.push((f, [m.verts[a], m.verts[b]], [v[a], v[b]], d));
                }
            }
        }
        for _ in 0..2 {
            let pts: Vec<V3> = open.iter().flat_map(|(_, [a, b], _, _)| [0.25, 0.5, 0.75].map(|s| lerp(*a, *b, s))).collect();
            let q = eval(&pts);
            open = open
                .into_iter()
                .enumerate()
                .filter_map(|(k, (f, [a, b], [va, vb], d))| {
                    let vals = [va, q[3 * k], q[3 * k + 1], q[3 * k + 2], vb];
                    let mut jumps = (0..4).filter(|&i| (vals[i + 1] - vals[i]).abs() > PAINT_STEP);
                    let (i, None) = (jumps.next()?, jumps.next()) else { return None };
                    let (s0, s1) = (i as f64 / 4.0, (i + 1) as f64 / 4.0);
                    Some((f, [lerp(a, b, s0), lerp(a, b, s1)], [vals[i], vals[i + 1]], d))
                })
                .collect();
        }
        for (f, _, [va, vb], d) in open {
            if (vb - va).abs() > 0.5 * d {
                steps[f] = true;
            }
        }
    }
    steps
}

/// Halves edges where a paint leaves its ends' range by a step at a quarter point (a stroke finer than res would
/// vanish between vertices), twice; only in blocks where some paint may vary.
fn split_paint(mut m: Mesh, paint: &Paint, local: &Local, h: f64) -> Mesh {
    use std::collections::HashMap;
    let n = paint.tapes.len();
    if n == 0 {
        return m;
    }
    let size = 8.0 * h;
    let block = |p: V3| -> [i64; 3] { std::array::from_fn(|a| (p[a] / size).floor() as i64) };
    let mut varies: HashMap<[i64; 3], bool> = HashMap::new();
    // An edge with no vertex from the last pass was already checked.
    let mut at_vert: Vec<f64> = Vec::new();
    let mut fresh = 0u32;
    for _ in 0..2 {
        at_vert.extend(paint.at(&m.verts[at_vert.len() / n..]));
        let mut edges: Vec<(u32, u32)> =
            m.tris.iter().flat_map(|t| (0..3).map(move |e| (t[e].min(t[(e + 1) % 3]), t[e].max(t[(e + 1) % 3])))).filter(|&(_, b)| b >= fresh).collect();
        edges.sort_unstable();
        edges.dedup();
        let keys: Vec<[i64; 3]> = edges.iter().map(|&(a, b)| block(lerp(m.verts[a as usize], m.verts[b as usize], 0.5))).collect();
        let mut new_keys: Vec<[i64; 3]> = keys.iter().filter(|k| !varies.contains_key(*k)).copied().collect();
        new_keys.sort_unstable();
        new_keys.dedup();
        let found: Vec<bool> = {
            use rayon::prelude::*;
            new_keys
                .par_iter()
                .map(|k| {
                    let b: [I; 3] = std::array::from_fn(|a| I { lo: k[a] as f64 * size - h, hi: (k[a] + 1) as f64 * size + h });
                    !paint_fits(paint.tapes, paint.ctx, b)
                })
                .collect()
        };
        varies.extend(new_keys.into_iter().zip(found));
        let edges: Vec<(u32, u32)> = edges.into_iter().zip(&keys).filter(|(_, k)| varies[*k]).map(|(e, _)| e).collect();
        let pts: Vec<V3> = edges
            .iter()
            .flat_map(|&(a, b)| {
                let (a, b) = (m.verts[a as usize], m.verts[b as usize]);
                [0.25, 0.5, 0.75].map(|s| lerp(a, b, s))
            })
            .collect();
        let vals = paint.at(&pts);
        let crossed = |k: usize| {
            let (a, b) = (edges[k].0 as usize, edges[k].1 as usize);
            (0..n).any(|j| {
                let (va, vb) = (at_vert[a * n + j], at_vert[b * n + j]);
                (0..3).map(|s| vals[(3 * k + s) * n + j]).any(|q| q < va.min(vb) - PAINT_STEP || q > va.max(vb) + PAINT_STEP)
            })
        };
        let split: Vec<(u32, u32)> = (0..edges.len()).filter(|&k| crossed(k)).map(|k| edges[k]).collect();
        if split.is_empty() {
            break;
        }
        // Each middle: a Newton step from the chord's middle onto the surface, within a quarter of the edge.
        let chords: Vec<V3> = split.iter().map(|&(a, b)| lerp(m.verts[a as usize], m.verts[b as usize], 0.5)).collect();
        let g = local.grads(&chords);
        let base = m.verts.len() as u32;
        fresh = base;
        let mut middle: HashMap<(u32, u32), u32> = HashMap::with_capacity(split.len());
        for (k, (&(a, b), (c, g))) in split.iter().zip(chords.iter().zip(&g)).enumerate() {
            let n2 = g[1] * g[1] + g[2] * g[2] + g[3] * g[3];
            let step: V3 = if n2 > 0.0 && n2.is_finite() { [1, 2, 3].map(|i| g[0] * g[i] / n2) } else { [0.0; 3] };
            let reach = 0.25 * norm(sub(m.verts[a as usize], m.verts[b as usize]));
            let p = if norm(step) <= reach { sub(*c, step) } else { *c };
            m.verts.push(p);
            middle.insert((a, b), base + k as u32);
        }
        let half = |a: u32, b: u32| middle.get(&(a.min(b), a.max(b))).copied();
        let mut tris = Vec::with_capacity(m.tris.len() + 3 * split.len());
        for t in &m.tris {
            let mids = [0, 1, 2].map(|e| half(t[e], t[(e + 1) % 3]));
            let r = |i: usize| t[i % 3];
            match mids.iter().filter(|x| x.is_some()).count() {
                0 => tris.push(*t),
                1 => {
                    let e = mids.iter().position(Option::is_some).unwrap();
                    let (p, q, s, pq) = (r(e), r(e + 1), r(e + 2), mids[e].unwrap());
                    tris.extend([[p, pq, s], [pq, q, s]]);
                }
                2 => {
                    let u = mids.iter().position(Option::is_none).unwrap();
                    let (s, p, q) = (r(u), r(u + 1), r(u + 2));
                    let (pq, qs) = (mids[(u + 1) % 3].unwrap(), mids[(u + 2) % 3].unwrap());
                    tris.extend([[pq, q, qs], [p, pq, qs], [p, qs, s]]);
                }
                _ => {
                    let [ab, bc, ca] = mids.map(Option::unwrap);
                    tris.extend([[t[0], ab, ca], [ab, t[1], bc], [ca, bc, t[2]], [ab, bc, ca]]);
                }
            }
        }
        m.tris = tris;
    }
    m
}

/// Points moved `d` beneath the surface by Newton steps (kept once half that deep), so paint is read in the
/// point's own material, not across a gap; points that can't get there (no gradient, thinner than `d`) stay.
fn beneath(local: &Local, pts: &[V3], d: f64) -> Vec<V3> {
    let mut at = pts.to_vec();
    let mut todo: Vec<usize> = (0..pts.len()).collect();
    for step in 0..4 {
        let g = local.grads(&todo.iter().map(|&i| at[i]).collect::<Vec<_>>());
        todo = todo
            .into_iter()
            .zip(g)
            .filter_map(|(i, g)| {
                let n = norm([g[1], g[2], g[3]]);
                if g[0] <= -0.5 * d * n {
                    return None;
                }
                if !(n > 0.0 && n.is_finite()) || step == 3 {
                    at[i] = pts[i];
                    return None;
                }
                let t = (g[0] + d * n) / (n * n);
                at[i] = std::array::from_fn(|k| at[i][k] - t * g[k + 1]);
                Some(i)
            })
            .collect();
    }
    at
}

/// Paint read on tapes simplified per block of 8 cells (as `Local`), in Morton-ordered runs of `RUN_BLOCKS`
/// blocks so only one run's blocks are held at a time.
struct Paint<'a> {
    tapes: &'a [Arc<Tape>],
    ctx: &'a Ctx,
    under: &'a (dyn Fn(&[V3]) -> Vec<V3> + 'a),
    origin: V3,
    size: f64,
    /// Values read, their instructions, and the instructions building the blocks' tapes.
    reads: std::cell::Cell<[usize; 3]>,
}

const RUN_BLOCKS: usize = 2048;

impl Paint<'_> {
    fn at(&self, pts: &[V3]) -> Vec<f64> {
        self.read(0..self.tapes.len(), pts)
    }

    fn read(&self, which: std::ops::Range<usize>, pts: &[V3]) -> Vec<f64> {
        let n = which.len();
        let mut out = vec![0.0; n * pts.len()];
        for run in self.runs(pts) {
            let v = self.run().read(which.clone(), &run.iter().map(|&i| pts[i as usize]).collect::<Vec<_>>());
            for (&i, v) in run.iter().zip(v.chunks(n.max(1))) {
                out[i as usize * n..(i as usize + 1) * n].copy_from_slice(v);
            }
        }
        out
    }

    fn runs(&self, pts: &[V3]) -> Vec<Vec<u32>> {
        use rayon::prelude::*;
        let spread = |v: u64| (0..21).fold(0u64, |m, b| m | ((v >> b) & 1) << (3 * b));
        let (origin, size) = (self.origin, self.size);
        let key = |p: &V3| -> u64 {
            (0..3).fold(0, |m, a| {
                let k = ((p[a] - origin[a]) / size).floor() + 1.0;
                m | spread(k.clamp(0.0, (1u64 << 21) as f64 - 1.0) as u64) << a
            })
        };
        let mut order: Vec<(u64, u32)> = pts.par_iter().enumerate().map(|(i, p)| (key(p), i as u32)).collect();
        order.par_sort_unstable();
        let mut runs: Vec<Vec<u32>> = vec![Vec::new()];
        let (mut blocks, mut last) = (0, None);
        for (k, i) in order {
            if last != Some(k) {
                if blocks == RUN_BLOCKS {
                    runs.push(Vec::new());
                    blocks = 0;
                }
                (blocks, last) = (blocks + 1, Some(k));
            }
            runs.last_mut().unwrap().push(i);
        }
        runs
    }

    fn run(&self) -> Run<'_> {
        Run { paint: self, local: self.tapes.iter().map(|t| Local::new(t, self.ctx, self.origin, self.size)).collect() }
    }
}

struct Run<'a> {
    paint: &'a Paint<'a>,
    local: Vec<Local<'a>>,
}

impl Run<'_> {
    fn read(&self, which: std::ops::Range<usize>, pts: &[V3]) -> Vec<f64> {
        let n = which.len();
        let mut out = vec![0.0; n * pts.len()];
        let at = (self.paint.under)(pts);
        for (j, local) in self.local[which].iter().enumerate() {
            let (work, blocks) = (local.work(), local.blocks_work());
            local.eval(&at).into_iter().enumerate().for_each(|(i, v)| out[i * n + j] = v.clamp(0.0, 1.0));
            let [r, w, b] = self.paint.reads.get();
            self.paint.reads.set([r + pts.len(), w + local.work() - work, b + local.blocks_work() - blocks]);
        }
        out
    }
}

fn apart(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).fold(0.0, |d, (x, y)| d.max((x - y).abs()))
}

/// Cuts each triangle whose corners have two paints (one against two) along the bisected change on its two
/// edges from the lone corner, so each piece has one paint; three-paint and gradual triangles stay whole.
fn cut_paint(mut m: Mesh, paint: &Paint, res: f64) -> Mesh {
    use std::collections::HashMap;
    let n = paint.tapes.len();
    if n == 0 {
        return m;
    }
    let at = paint.at(&m.verts);
    let steps = stepping(&m, &at, paint);
    let at = |i: u32| &at[i as usize * n..(i as usize + 1) * n];
    let lone: Vec<Option<[u32; 3]>> = m
        .tris
        .iter()
        .zip(&steps)
        .map(|(&t, &s)| {
            if !s {
                return None;
            }
            let p = t.map(at);
            let same = |a, b| apart(a, b) <= PAINT_STEP;
            match (same(p[0], p[1]), same(p[1], p[2]), same(p[2], p[0])) {
                (false, true, false) => Some(t),
                (false, false, true) => Some([t[1], t[2], t[0]]),
                (true, false, false) => Some([t[2], t[0], t[1]]),
                _ => None,
            }
        })
        .collect();
    let mut cuts: HashMap<(u32, u32), usize> = HashMap::new();
    let mut ends: Vec<(u32, u32, V3, V3)> = Vec::new();
    for c in lone.iter().flatten() {
        for o in [c[1], c[2]] {
            cuts.entry((c[0].min(o), c[0].max(o))).or_insert_with(|| {
                ends.push((c[0], o, m.verts[c[0] as usize], m.verts[o as usize]));
                ends.len() - 1
            });
        }
    }
    let firsts: Vec<V3> = ends.iter().map(|e| e.2).collect();
    for edges in paint.runs(&firsts) {
        let run = paint.run();
        for _ in 0..20 {
            let mids: Vec<V3> = edges.iter().map(|&k| std::array::from_fn(|a| 0.5 * (ends[k as usize].2[a] + ends[k as usize].3[a]))).collect();
            let pm = run.read(0..n, &mids);
            for (&k, (pm, x)) in edges.iter().zip(pm.chunks(n).zip(mids)) {
                let e = &mut ends[k as usize];
                if apart(pm, at(e.0)) <= apart(pm, at(e.1)) {
                    e.2 = x;
                } else {
                    e.3 = x;
                }
            }
        }
    }
    let base = m.verts.len() as u32;
    for &(_, _, p, q) in &ends {
        m.verts.extend([p, q]);
    }
    let near = |a: u32, b: u32| -> u32 {
        let k = cuts[&(a.min(b), a.max(b))];
        base + 2 * k as u32 + if ends[k].0 == a { 0 } else { 1 }
    };
    let mut tris = Vec::with_capacity(m.tris.len() + 2 * cuts.len());
    for (t, c) in m.tris.iter().zip(&lone) {
        match c {
            None => tris.push(*t),
            Some([l, a, b]) => {
                let (la, lb) = (near(*l, *a), near(*l, *b));
                let (al, bl) = (near(*a, *l), near(*b, *l));
                tris.extend([[*l, la, lb], [al, *a, *b], [al, *b, bl]]);
            }
        }
    }
    // Drop zero-area triangles (a cut through a corner on the paint's edge).
    tris.retain(|t| norm(normal(t.map(|i| m.verts[i as usize]))) > 1e-12 * res * res);
    m.tris = tris;
    m
}

/// Whether the shape may crease within `r` of each point (Tape::may_crease). Branches whose gradient bounds
/// cannot tell them apart are compared by their exact gradients at the point.
fn creased(local: &Local, ctx: &Ctx, pts: &[V3], r: f64) -> Vec<bool> {
    use rayon::prelude::*;
    pts.par_iter()
        .map(|p| {
            let b: [I; 3] = std::array::from_fn(|a| I::new(p[a] - r, p[a] + r));
            let tape = local.tape_over(&b);
            creased_at(&tape, ctx, b, |ch, live| ink_core::eval::eval_interval_grad_live(&tape, ctx, p.map(I::point), ch, live))
        })
        .collect()
}

fn creased_at(tape: &Tape, ctx: &Ctx, b: [I; 3], at: impl FnOnce(&[u8], &[bool]) -> Vec<ink_core::interval::G>) -> bool {
    use ink_core::interval::G;
    let mut ch = vec![ink_core::tape::BOTH; tape.len()];
    ink_core::eval::eval_interval(tape, ctx, b, Some(&mut ch));
    let live = tape.live(&ch);
    let over = ink_core::eval::eval_interval_grad_live(tape, ctx, b, &ch, &live);
    if tape.may_crease(&ch, &over) {
        return true;
    }
    if !tape.may_turn(&ch, &over) {
        return false;
    }
    let mixed: Vec<G> = over.iter().zip(at(&ch, &live)).map(|(o, a)| G { d: a.d, ..*o }).collect();
    tape.may_crease(&ch, &mixed)
}

/// Field unit normals at triangle corners: the vertex's where smooth; on a crease, the surface's a quarter of
/// the way toward the triangle's centre, else at the centre, else the vertex's, else the face's.
fn corner_normals(m: &Mesh, values: &dyn Fn(&[V3]) -> Vec<f64>, grads: &dyn Fn(&[V3]) -> Vec<[f64; 4]>, creased: &[bool], reach: f64) -> Vec<[f32; 3]> {
    let unit = |v: V3| {
        let l = norm(v);
        (l > 0.0 && l.is_finite()).then(|| v.map(|x| x / l))
    };
    let grad = |g: [f64; 4]| unit([g[1], g[2], g[3]]);
    let vertex: Vec<Option<V3>> = grads(&m.verts).into_iter().map(grad).collect();
    let face: Vec<Option<V3>> = m.tris.iter().map(|t| unit(normal(t.map(|i| m.verts[i as usize])))).collect();
    let mut wanted: Vec<(usize, [V3; 2], V3)> = Vec::new();
    for (f, t) in m.tris.iter().enumerate() {
        let (Some(n), true) = (face[f], t.iter().any(|&i| creased[i as usize])) else { continue };
        let p = t.map(|i| m.verts[i as usize]);
        let c: V3 = std::array::from_fn(|k| (p[0][k] + p[1][k] + p[2][k]) / 3.0);
        for (k, v) in p.iter().enumerate() {
            if creased[t[k] as usize] {
                wanted.push((3 * f + k, [std::array::from_fn(|a| v[a] + 0.25 * (c[a] - v[a])), c], n));
            }
        }
    }
    let found = |starts: &[V3], dirs: &[V3]| -> Vec<Option<V3>> {
        let on = onto(values, starts, dirs, reach);
        let at: Vec<V3> = on.iter().flatten().copied().collect();
        let mut g = grads(&at).into_iter().map(grad);
        on.iter().map(|p| p.and_then(|_| g.next().flatten())).collect()
    };
    let mut side: Vec<Option<V3>> = vec![None; 3 * m.tris.len()];
    let quarter = found(&wanted.iter().map(|w| w.1[0]).collect::<Vec<_>>(), &wanted.iter().map(|w| w.2).collect::<Vec<_>>());
    let missed: Vec<&(usize, [V3; 2], V3)> = wanted.iter().zip(&quarter).filter(|(_, q)| q.is_none()).map(|(w, _)| w).collect();
    let centre = found(&missed.iter().map(|w| w.1[1]).collect::<Vec<_>>(), &missed.iter().map(|w| w.2).collect::<Vec<_>>());
    for (w, q) in wanted.iter().zip(quarter) {
        side[w.0] = q;
    }
    for (w, c) in missed.iter().zip(centre) {
        side[w.0] = c;
    }
    m.tris
        .iter()
        .enumerate()
        .flat_map(|(f, t)| {
            let (vertex, side, face) = (&vertex, &side, &face);
            (0..3).map(move |c| {
                let v = vertex[t[c] as usize];
                let n = if creased[t[c] as usize] { side[3 * f + c].or(v).or(face[f]) } else { v.or(face[f]) };
                n.map_or([0.0, 0.0, 1.0], |n| n.map(|x| x as f32))
            })
        })
        .collect()
}

/// Each point moved along its direction to the nearest sign change within `reach` (doubling from reach / 64),
/// then Illinois false position; None where there is no surface.
fn onto(values: &dyn Fn(&[V3]) -> Vec<f64>, pts: &[V3], dirs: &[V3], reach: f64) -> Vec<Option<V3>> {
    let along = |p: V3, d: V3, s: f64| -> V3 { std::array::from_fn(|k| p[k] + s * d[k]) };
    let at0 = values(pts);
    let side = |i: usize, f: f64| f.is_finite() && f != 0.0 && (f > 0.0) == (at0[i] > 0.0);
    let mut bracket: Vec<Option<[f64; 4]>> = at0.iter().map(|&f| (f == 0.0).then_some([0.0, 0.0, 0.0, 0.0])).collect();
    let mut before: Vec<[f64; 2]> = at0.iter().map(|&f| [f, f]).collect();
    let mut s = reach / 64.0;
    while s <= reach * (1.0 + 1e-9) {
        let open: Vec<usize> = (0..pts.len()).filter(|&i| bracket[i].is_none() && at0[i].is_finite()).collect();
        if open.is_empty() {
            break;
        }
        let q: Vec<V3> = open.iter().flat_map(|&i| [along(pts[i], dirs[i], -s), along(pts[i], dirs[i], s)]).collect();
        let f = values(&q);
        for (k, &i) in open.iter().enumerate() {
            let order = if at0[i] > 0.0 { [(0, -s), (1, s)] } else { [(1, s), (0, -s)] };
            if let Some(&(j, end)) = order.iter().find(|&&(j, _)| f[2 * k + j].is_finite() && !side(i, f[2 * k + j])) {
                let inner = if s <= reach / 64.0 * (1.0 + 1e-9) { 0.0 } else { end / 2.0 };
                bracket[i] = Some([inner, before[i][j], end, f[2 * k + j]]);
            }
            before[i] = [f[2 * k], f[2 * k + 1]];
        }
        s *= 2.0;
    }
    let tight = reach * 2f64.powi(-46);
    let (mut kept, mut was) = (vec![0i8; pts.len()], vec![[f64::INFINITY; 2]; pts.len()]);
    for _ in 0..64 {
        let open: Vec<usize> = (0..pts.len()).filter(|&i| bracket[i].is_some_and(|[a, _, b, _]| (b - a).abs() > tight)).collect();
        if open.is_empty() {
            break;
        }
        let mid: Vec<f64> = open
            .iter()
            .map(|&i| {
                let [a, fa, b, fb] = bracket[i].unwrap();
                let m = a + fa / (fa - fb) * (b - a);
                if (m - a) * (m - b) < 0.0 && (b - a).abs() <= 0.5 * was[i][0] { m } else { 0.5 * (a + b) }
            })
            .collect();
        let f = values(&open.iter().zip(&mid).map(|(&i, &m)| along(pts[i], dirs[i], m)).collect::<Vec<_>>());
        for ((&i, &m), &fm) in open.iter().zip(&mid).zip(&f) {
            let [a, fa, b, fb] = bracket[i].unwrap();
            was[i] = [was[i][1], (b - a).abs()];
            bracket[i] = Some(if fm == 0.0 || m == a || m == b {
                [m, fm, m, fm]
            } else if side(i, fm) || !fm.is_finite() {
                kept[i] = if kept[i] < 0 { -2 } else { -1 };
                [m, fm, b, if kept[i] == -2 { 0.5 * fb } else { fb }]
            } else {
                kept[i] = if kept[i] > 0 { 2 } else { 1 };
                [a, if kept[i] == 2 { 0.5 * fa } else { fa }, m, fm]
            });
        }
    }
    bracket.iter().enumerate().map(|(i, b)| b.map(|[_, _, end, _]| along(pts[i], dirs[i], end))).collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use ink_core::graph::{Graph, Var};

    fn cube() -> Arc<Tape> {
        let mut g = Graph::new();
        let [x, y, z] = [Var::X, Var::Y, Var::Z].map(|v| g.var(v));
        let [ax, ay, az] = [x, y, z].map(|v| {
            let n = g.neg(v);
            g.max(v, n)
        });
        let m = g.max(ax, ay);
        let m = g.max(m, az);
        let one = g.constant(1.0);
        let f = g.sub(m, one);
        Arc::new(Tape::new(&g, f))
    }

    #[test]
    fn a_vertex_where_no_branch_can_turn_is_smooth_without_its_gradients() {
        let mut g = Graph::new();
        let [x, y, z] = [Var::X, Var::Y, Var::Z].map(|v| g.var(v));
        let [sx, sy, sz] = [x, y, z].map(|v| g.un(ink_core::graph::UnOp::Sin, v));
        let [cx, cy, cz] = [x, y, z].map(|v| g.un(ink_core::graph::UnOp::Cos, v));
        let (a, b, c) = (g.mul(sx, cy), g.mul(sy, cz), g.mul(sz, cx));
        let ab = g.add(a, b);
        let gy = g.add(ab, c);
        let wall = g.un(ink_core::graph::UnOp::Abs, gy);
        let t = g.constant(0.3);
        let wall = g.sub(wall, t);
        let (nz, one) = (g.neg(z), g.constant(1.0));
        let slab = g.max(z, nz);
        let slab = g.sub(slab, one);
        let f = g.max(wall, slab);
        let tape = Tape::new(&g, f);
        let ctx = Ctx::new(0.0, vec![]);
        let reads = std::cell::Cell::new(0);
        let at = |p: V3| {
            let tape = &tape;
            let ctx = &ctx;
            let reads = &reads;
            move |ch: &[u8], live: &[bool]| {
                reads.set(reads.get() + 1);
                ink_core::eval::eval_interval_grad_live(tape, ctx, p.map(I::point), ch, live)
            }
        };
        let around = |p: V3, r: f64| -> [I; 3] { std::array::from_fn(|a| I::new(p[a] - r, p[a] + r)) };
        let on = [0.3f64.asin(), 0.0, 0.0];
        assert!(!creased_at(&tape, &ctx, around(on, 1e-3), at(on)), "the wall is smooth");
        assert_eq!(reads.get(), 0, "its gradients were read");
        let s1 = 1f64.sin();
        let edge = [(0.3 / (1.0 + s1 * s1).sqrt()).asin() - s1.atan2(1.0), 0.0, 1.0];
        assert!(creased_at(&tape, &ctx, around(edge, 1e-3), at(edge)), "the wall meets the slab's face in a crease");
    }

    #[test]
    fn a_creased_corner_samples_its_triangles_centre_only_where_its_quarter_point_finds_no_surface() {
        let how = How { res: 0.2, limit: Limit::GRID, tol: None, tol_per_res: 0.25, bend: None, export: false };
        let (tape, ctx) = (cube(), Ctx::new(0.0, vec![]));
        let v = make(&tape, &[], &ctx, [-1.2; 3], [1.2; 3], how);
        let m = Mesh { verts: v.verts.clone(), tris: v.tris.clone() };
        let samples = std::cell::Cell::new(0);
        let values = |p: &[V3]| {
            samples.set(samples.get() + p.len());
            ink_core::eval::eval_points_par(&tape, &ctx, p)
        };
        let grads = |p: &[V3]| ink_core::eval::eval_grads(&tape, &ctx, p);
        let normals = corner_normals(&m, &values, &grads, &vec![true; m.verts.len()], v.res);
        assert_eq!(normals, v.normals[..], "the normals as made");
        let starts = 3 * m.tris.len();
        let per = samples.get() as f64 / starts as f64;
        assert!(per <= 7.0, "{per} samples a corner");
    }

    #[test]
    fn a_point_is_moved_onto_the_surface_in_a_few_samples() {
        let samples = std::cell::Cell::new(0);
        let ball = |p: &[V3]| -> Vec<f64> {
            samples.set(samples.get() + p.len());
            p.iter().map(|q| norm(*q) - 1.0).collect()
        };
        let (mut pts, mut dirs) = (Vec::new(), Vec::new());
        for k in 0..200 {
            let a = 0.37 * k as f64;
            let n = [a.cos() * (0.3 * a).cos(), a.sin() * (0.3 * a).cos(), (0.3 * a).sin()];
            let off = 0.2 * ((k % 41) as f64 / 20.0 - 1.0);
            pts.push(n.map(|x| x * (1.0 + off)));
            let t = [-n[1], n[0], 0.0];
            dirs.push(ink_core::v3::unit(std::array::from_fn(|i| n[i] + 0.4 * t[i])));
        }
        let reach = 0.5;
        let on = onto(&ball, &pts, &dirs, reach);
        let per = samples.get() as f64 / pts.len() as f64;
        assert!(per <= 24.0, "{per} samples a point");
        for (k, p) in on.iter().enumerate() {
            let p = p.unwrap_or_else(|| panic!("point {k} found no surface"));
            let (start, end) = (norm(pts[k]) - 1.0, norm(p) - 1.0);
            assert!(end == 0.0 || (end > 0.0) != (start > 0.0), "point {k} stops short of the surface");
            assert!(end.abs() <= reach * 2f64.powi(-46), "point {k} is {end:e} from the surface");
        }
    }

    #[test]
    fn a_cube_is_shaded_flat_to_its_edges() {
        let how = How { res: 0.2, limit: Limit::GRID, tol: None, tol_per_res: 0.25, bend: None, export: false };
        let v = make(&cube(), &[], &Ctx::new(0.0, vec![]), [-1.2; 3], [1.2; 3], how);
        assert_eq!(v.normals.len(), 3 * v.tris.len());
        for (f, t) in v.tris.iter().enumerate() {
            let c: V3 = std::array::from_fn(|k| t.iter().map(|&i| v.verts[i as usize][k]).sum::<f64>() / 3.0);
            let axis = (0..3).max_by(|&a, &b| c[a].abs().total_cmp(&c[b].abs())).unwrap();
            for n in &v.normals[3 * f..3 * f + 3] {
                let want = c[axis].signum() as f32;
                assert!((n[axis] - want).abs() < 1e-5 && n.iter().map(|x| x * x).sum::<f32>() > 0.999, "{n:?} at {c:?}");
            }
        }
    }

    #[test]
    fn shading_turns_at_every_crease_however_shallow_and_nowhere_else() {
        let mut g = Graph::new();
        let [x, y, z] = [Var::X, Var::Y, Var::Z].map(|v| g.var(v));
        let step = std::f64::consts::TAU / 24.0;
        let sides: Vec<_> = (0..24)
            .map(|k| {
                let a = (k as f64 + 0.5) * step;
                let (c, s) = (g.constant(a.cos()), g.constant(a.sin()));
                let (cx, sy) = (g.mul(c, x), g.mul(s, y));
                g.add(cx, sy)
            })
            .collect();
        let r = sides.into_iter().reduce(|a, b| g.max(a, b)).unwrap();
        let nz = g.neg(z);
        let az = g.max(z, nz);
        let (one, half) = (g.constant(1.0), g.constant(0.5));
        let (r, az) = (g.sub(r, one), g.sub(az, half));
        let f = g.max(r, az);
        let how = How { res: 0.05, limit: Limit::GRID, tol: None, tol_per_res: 0.25, bend: None, export: false };
        let v = make(&Arc::new(Tape::new(&g, f)), &[], &Ctx::new(0.0, vec![]), [-1.2; 3], [1.2; 3], how);
        let side = |p: V3| {
            let s = p[1].atan2(p[0]) / step;
            (s.floor() as i64, (s - s.round()).abs() < 1e-6)
        };
        let mut checked = 0;
        for (f, t) in v.tris.iter().enumerate() {
            let p = t.map(|i| v.verts[i as usize]);
            let c: V3 = std::array::from_fn(|k| (p[0][k] + p[1][k] + p[2][k]) / 3.0);
            if c[2].abs() > 0.45 {
                continue;
            }
            for (n, q) in v.normals[3 * f..3 * f + 3].iter().zip(p) {
                let inner = side(std::array::from_fn(|a| q[a] + 0.25 * (c[a] - q[a]))).0;
                let on = |k: i64| {
                    let a = (k as f64 + 0.5) * step;
                    n[0] as f64 * a.cos() + n[1] as f64 * a.sin() > 0.99999
                };
                let ok = match side(q) {
                    (k, false) => on(k) || on(inner),
                    _ => on(inner),
                };
                assert!(ok, "{n:?} at {q:?}, its triangle on side {inner}");
                checked += 1;
            }
        }
        assert!(checked > 100, "{checked}");
        let mut g = Graph::new();
        let [x, y, z] = [Var::X, Var::Y, Var::Z].map(|v| g.var(v));
        let (xx, yy, zz) = (g.mul(x, x), g.mul(y, y), g.mul(z, z));
        let (s, one) = (g.add(xx, yy), g.constant(1.0));
        let s = g.add(s, zz);
        let s = g.un(ink_core::graph::UnOp::Sqrt, s);
        let f = g.sub(s, one);
        let v = make(&Arc::new(Tape::new(&g, f)), &[], &Ctx::new(0.0, vec![]), [-1.2; 3], [1.2; 3], how);
        let mut at: std::collections::HashMap<u32, [f32; 3]> = Default::default();
        for (f, t) in v.tris.iter().enumerate() {
            for (c, &i) in t.iter().enumerate() {
                assert_eq!(*at.entry(i).or_insert(v.normals[3 * f + c]), v.normals[3 * f + c], "vertex {i}");
            }
        }
    }

    #[test]
    fn an_abs_creases_shading_and_a_min_of_one_surface_twice_does_not() {
        let mut g = Graph::new();
        let axes = [Var::X, Var::Y, Var::Z].map(|v| g.var(v));
        let a = axes.map(|a| g.un(ink_core::graph::UnOp::Abs, a));
        let (xy, one) = (g.add(a[0], a[1]), g.constant(1.0));
        let xyz = g.add(xy, a[2]);
        let f = g.sub(xyz, one);
        let how = How { res: 0.1, limit: Limit::GRID, tol: None, tol_per_res: 0.25, bend: None, export: false };
        let v = make(&Arc::new(Tape::new(&g, f)), &[], &Ctx::new(0.0, vec![]), [-1.2; 3], [1.2; 3], how);
        for (fi, t) in v.tris.iter().enumerate() {
            let p = t.map(|i| v.verts[i as usize]);
            let c: V3 = std::array::from_fn(|k| (p[0][k] + p[1][k] + p[2][k]) / 3.0);
            if c.iter().any(|x| x.abs() < 0.04) {
                continue;
            }
            for (n, q) in v.normals[3 * fi..3 * fi + 3].iter().zip(p) {
                let inner: V3 = std::array::from_fn(|k| q[k] + 0.25 * (c[k] - q[k]));
                let dot: f64 = n.iter().zip(inner).map(|(n, x)| *n as f64 * x.signum() / 3f64.sqrt()).sum();
                assert!(dot > 0.99, "{n:?} at {q:?}");
            }
        }
        let mut g = Graph::new();
        let [x, y, z] = [Var::X, Var::Y, Var::Z].map(|v| g.var(v));
        let (xx, yy, zz) = (g.mul(x, x), g.mul(y, y), g.mul(z, z));
        let (s, one, two) = (g.add(xx, yy), g.constant(1.0), g.constant(2.0));
        let s = g.add(s, zz);
        let s = g.un(ink_core::graph::UnOp::Sqrt, s);
        let f = g.sub(s, one);
        let twice = g.mul(f, two);
        let f = g.min(f, twice);
        let v = make(&Arc::new(Tape::new(&g, f)), &[], &Ctx::new(0.0, vec![]), [-1.2; 3], [1.2; 3], how);
        let mut at: std::collections::HashMap<u32, [f32; 3]> = Default::default();
        for (f, t) in v.tris.iter().enumerate() {
            for (c, &i) in t.iter().enumerate() {
                assert_eq!(*at.entry(i).or_insert(v.normals[3 * f + c]), v.normals[3 * f + c], "vertex {i}");
            }
        }
    }

    #[test]
    fn a_pocket_and_its_rim_are_shaded_flat_to_their_edges() {
        let mut g = Graph::new();
        let [x, y, z] = [Var::X, Var::Y, Var::Z].map(|v| g.var(v));
        let abs = |g: &mut Graph, v, half: f64| {
            let n = g.neg(v);
            let a = g.max(v, n);
            let h = g.constant(half);
            g.sub(a, h)
        };
        let top = 0.5137;
        let centre = g.constant((top - 0.5) / 2.0);
        let zc = g.sub(z, centre);
        let (bx, by, bz) = (abs(&mut g, x, 1.0), abs(&mut g, y, 0.31), abs(&mut g, zc, (top + 0.5) / 2.0));
        let block = g.max(bx, by);
        let block = g.max(block, bz);
        let (qx, qy) = (abs(&mut g, x, 0.6), abs(&mut g, y, 0.05));
        let outline = g.bin(ink_core::graph::BinOp::Emax, qx, qy);
        let r = g.constant(0.2);
        let outline = g.sub(outline, r);
        let at = 0.0137;
        let mid = g.constant(1.0 + at);
        let lifted = g.sub(z, mid);
        let slab = abs(&mut g, lifted, 1.0);
        let pocket = g.bin(ink_core::graph::BinOp::Emax, outline, slab);
        let cut = g.neg(pocket);
        let f = g.max(block, cut);
        let how = How { res: 0.05, limit: Limit::GRID, tol: None, tol_per_res: 0.25, bend: None, export: false };
        let v = make(&Arc::new(Tape::new(&g, f)), &[], &Ctx::new(0.0, vec![]), [-1.2; 3], [1.2; 3], how);
        for (face, least) in [(at, 10), (top, 4)] {
            let mut on = 0;
            for (f, t) in v.tris.iter().enumerate() {
                let p = t.map(|i| v.verts[i as usize]);
                if p.iter().any(|q| (q[2] - face).abs() > v.tol + 1e-9) {
                    continue;
                }
                on += 1;
                for (n, q) in v.normals[3 * f..3 * f + 3].iter().zip(p) {
                    assert!(n[2] > 0.99999, "{n:?} at {q:?} on the face at z = {face} ({p:?})");
                }
            }
            assert!(on > least, "{on} triangles at z = {face}");
        }
    }

    #[test]
    fn a_flared_foot_is_shaded_flat_on_its_bottom() {
        let mut g = Graph::new();
        let [x, y, z] = [Var::X, Var::Y, Var::Z].map(|v| g.var(v));
        let abs = |g: &mut Graph, v, half: f64| {
            let n = g.neg(v);
            let a = g.max(v, n);
            let h = g.constant(half);
            g.sub(a, h)
        };
        let at = 0.0137;
        let (qx, qy) = (abs(&mut g, x, 0.6), abs(&mut g, y, 0.4));
        let outline = g.bin(ink_core::graph::BinOp::Emax, qx, qy);
        let r = g.constant(0.2);
        let outline = g.sub(outline, r);
        let (lift, zero, rise) = (g.constant(at), g.constant(0.0), g.constant(0.5));
        let up = g.sub(z, lift);
        let grown = g.max(up, zero);
        let grown = g.min(grown, rise);
        let side = g.sub(outline, grown);
        let slab = {
            let mid = g.constant(0.5);
            let c = g.sub(up, mid);
            abs(&mut g, c, 0.5)
        };
        let f = g.max(side, slab);
        let how = How { res: 0.05, limit: Limit::GRID, tol: None, tol_per_res: 0.25, bend: None, export: false };
        let v = make(&Arc::new(Tape::new(&g, f)), &[], &Ctx::new(0.0, vec![]), [-1.2; 3], [1.2; 3], how);
        let mut bottoms = 0;
        for (f, t) in v.tris.iter().enumerate() {
            let p = t.map(|i| v.verts[i as usize]);
            if p.iter().any(|q| (q[2] - at).abs() > v.tol + 1e-9) {
                continue;
            }
            bottoms += 1;
            for (n, q) in v.normals[3 * f..3 * f + 3].iter().zip(p) {
                assert!(n[2] < -0.99999, "{n:?} at {q:?} on the bottom ({p:?})");
            }
        }
        assert!(bottoms > 4, "{bottoms}");
    }

    #[test]
    fn a_change_of_paint_is_cut_where_it_steps() {
        let tape = cube();
        let mut g = Graph::new();
        let (y, z) = (g.var(Var::Y), g.var(Var::Z));
        let (yy, zz) = (g.mul(y, y), g.mul(z, z));
        let r2 = g.add(yy, zz);
        let (quarter, k, one, zero) = (g.constant(0.25), g.constant(1e12), g.constant(1.0), g.constant(0.0));
        let d = g.sub(quarter, r2);
        let s = g.mul(d, k);
        let s = g.max(s, zero);
        let s = g.min(s, one);
        let paint = vec![Arc::new(Tape::new(&g, s))];
        let how = How { res: 0.1, limit: Limit::GRID, tol: None, tol_per_res: 0.25, bend: None, export: false };
        let ctx = Ctx::new(0.0, vec![]);
        let v = make(&tape, &paint, &ctx, [-1.2; 3], [1.2; 3], how);
        let p = |q: V3| ink_core::eval::eval_point(&paint[0], &ctx, q);
        let mut cut = 0;
        for t in &v.tris {
            let c = t.map(|i| v.verts[i as usize]);
            let centre: V3 = std::array::from_fn(|k| (c[0][k] + c[1][k] + c[2][k]) / 3.0);
            let at = [c[0], c[1], c[2], centre].map(p);
            assert!(at.iter().all(|&q| (q - at[0]).abs() <= PAINT_STEP), "a triangle spans the label's edge: {at:?} at {c:?}");
            cut += c.iter().any(|q| (q[1] * q[1] + q[2] * q[2] - 0.25).abs() < 1e-5) as usize;
        }
        assert!(cut > 100, "{cut} triangles meet at the label's edge");
        let long = |t: &[u32; 3]| (0..3).map(|e| norm(sub(v.verts[t[e] as usize], v.verts[t[(e + 1) % 3] as usize]))).fold(0.0, f64::max);
        assert!(v.tris.iter().any(|t| long(t) > 1.0), "simplified");
        assert!(make(&tape, &[], &ctx, [-1.2; 3], [1.2; 3], how).tris.len() < v.tris.len() / 4);
    }

    #[test]
    fn a_stroke_finer_than_res_is_drawn() {
        let tape = cube();
        let mut g = Graph::new();
        let y = g.var(Var::Y);
        let (c, w, k, one, zero) = (g.constant(0.065), g.constant(0.035), g.constant(1e12), g.constant(1.0), g.constant(0.0));
        let d = g.sub(y, c);
        let n = g.neg(d);
        let d = g.max(d, n);
        let d = g.sub(w, d);
        let s = g.mul(d, k);
        let s = g.max(s, zero);
        let s = g.min(s, one);
        let paint = vec![Arc::new(Tape::new(&g, s))];
        let how = How { res: 0.2, limit: Limit::GRID, tol: None, tol_per_res: 0.25, bend: None, export: false };
        let ctx = Ctx::new(0.0, vec![]);
        let v = make(&tape, &paint, &ctx, [-1.2; 3], [1.2; 3], how);
        let p = |q: V3| ink_core::eval::eval_point(&paint[0], &ctx, q);
        let mut area = 0.0;
        for t in &v.tris {
            let c = t.map(|i| v.verts[i as usize]);
            let centre: V3 = std::array::from_fn(|k| (c[0][k] + c[1][k] + c[2][k]) / 3.0);
            let at = [c[0], c[1], c[2], centre].map(p);
            assert!(at.iter().all(|&q| (q - at[0]).abs() <= PAINT_STEP), "a triangle spans the stripe's edge: {at:?} at {c:?}");
            if centre[0] > 0.99 && at[3] > 0.5 {
                area += 0.5 * norm(normal(c));
            }
        }
        assert!((area - 0.14).abs() < 0.01, "the stripe's area on +x {area}, not 0.14");
    }

    #[test]
    fn a_stroke_across_a_face_drawn_whole_is_drawn() {
        let mut g = Graph::new();
        let [x, y, z] = [Var::X, Var::Y, Var::Z].map(|v| g.var(v));
        let [ax, ay, az] = [x, y, z].map(|v| {
            let n = g.neg(v);
            g.max(v, n)
        });
        let m = g.max(ax, ay);
        let m = g.max(m, az);
        let ten = g.constant(10.0);
        let f = g.sub(m, ten);
        let tape = Arc::new(Tape::new(&g, f));
        let (c, w, k, one, zero) = (g.constant(0.065), g.constant(0.035), g.constant(1e12), g.constant(1.0), g.constant(0.0));
        let d = g.sub(y, c);
        let n = g.neg(d);
        let d = g.max(d, n);
        let d = g.sub(w, d);
        let s = g.mul(d, k);
        let s = g.max(s, zero);
        let s = g.min(s, one);
        let paint = vec![Arc::new(Tape::new(&g, s))];
        let how = How { res: 0.2, limit: Limit::GRID, tol: None, tol_per_res: 0.25, bend: None, export: false };
        let ctx = Ctx::new(0.0, vec![]);
        let v = make(&tape, &paint, &ctx, [-10.2; 3], [10.2; 3], how);
        let p = |q: V3| ink_core::eval::eval_point(&paint[0], &ctx, q);
        let mut area = 0.0;
        for t in &v.tris {
            let c = t.map(|i| v.verts[i as usize]);
            let centre: V3 = std::array::from_fn(|k| (c[0][k] + c[1][k] + c[2][k]) / 3.0);
            let at = [c[0], c[1], c[2], centre].map(p);
            assert!(at.iter().all(|&q| (q - at[0]).abs() <= PAINT_STEP), "a triangle spans the stripe's edge: {at:?} at {c:?}");
            if centre[0] > 9.99 && at[3] > 0.5 {
                area += 0.5 * norm(normal(c));
            }
        }
        assert!(v.unresolved.whole > 0 && (area - 1.4).abs() < 0.01, "{} regions drawn whole; the stripe's area on +x {area}, not 1.4", v.unresolved.whole);
    }

    #[test]
    fn paint_among_many_parts_is_read_near_each_part_only() {
        let mut g = Graph::new();
        let [x, y, z] = [Var::X, Var::Y, Var::Z].map(|v| g.var(v));
        let ball = |g: &mut Graph, k: usize| {
            let a = k as f64 * std::f64::consts::TAU / 16.0;
            let d = [(x, 6.0 * a.cos()), (y, 6.0 * a.sin()), (z, 0.0)].map(|(v, c)| {
                let c = g.constant(c);
                let d = g.sub(v, c);
                g.mul(d, d)
            });
            let r2 = g.add(d[0], d[1]);
            let r2 = g.add(r2, d[2]);
            let r = g.un(ink_core::graph::UnOp::Sqrt, r2);
            let radius = g.constant(0.6);
            g.sub(r, radius)
        };
        let balls: Vec<_> = (0..16).map(|k| ball(&mut g, k)).collect();
        let colour = |k: usize, c: usize| ((k * 7 + c * 3) % 16) as f64 / 15.0;
        let mut channels: Vec<_> = (0..5).map(|c| g.constant(colour(0, c))).collect();
        let mut near = balls[0];
        for (k, &f) in balls.iter().enumerate().skip(1) {
            let d = g.sub(f, near);
            for (c, ch) in channels.iter_mut().enumerate() {
                let v = g.constant(colour(k, c));
                *ch = g.select(d, v, *ch);
            }
            near = g.select(d, f, near);
        }
        let shape = balls.iter().copied().reduce(|a, b| g.min(a, b)).unwrap();
        let tape = Arc::new(Tape::new(&g, shape));
        let paint: Vec<Arc<Tape>> = channels.iter().map(|&c| Arc::new(Tape::new(&g, c))).collect();
        let how = How { res: 0.1, limit: Limit::GRID, tol: None, tol_per_res: 0.25, bend: None, export: false };
        let (v, [read, work, _]) = made(&tape, &paint, &Ctx::new(0.0, vec![]), [-6.8, -6.8, -0.8], [6.8, 6.8, 0.8], how);
        let per_value = work as f64 / read as f64;
        let whole = paint[0].work(ink_core::tape::Pass::Point) as f64;
        assert!(per_value < whole / 4.0, "{per_value} instructions a paint value, of the paint's {whole}");
        let per_triangle = read as f64 / (paint.len() * v.uniform_triangles) as f64;
        assert!(per_triangle < 6.0, "{per_triangle} points read a triangle sampled");
    }

    #[test]
    fn a_surface_has_the_paint_beneath_it() {
        let mut g = Graph::new();
        let [x, y, z] = [Var::X, Var::Y, Var::Z].map(|v| g.var(v));
        let abs = |g: &mut Graph, v| {
            let n = g.neg(v);
            g.max(v, n)
        };
        let (one, half, k, zero) = (g.constant(1.0), g.constant(0.5), g.constant(1e12), g.constant(0.0));
        let [ax, ay, az] = [x, y, z].map(|v| abs(&mut g, v));
        let m = g.max(ax, ay);
        let m = g.max(m, az);
        let cube = g.sub(m, one);
        let bx = g.sub(x, one);
        let bx = abs(&mut g, bx);
        let m = g.max(bx, ay);
        let m = g.max(m, az);
        let block = g.sub(m, half);
        let body = g.min(cube, block);
        let s = g.neg(block);
        let s = g.mul(s, k);
        let s = g.max(s, zero);
        let s = g.min(s, one);
        let (tape, block, paint) = (Arc::new(Tape::new(&g, body)), Tape::new(&g, block), vec![Arc::new(Tape::new(&g, s))]);
        let how = How { res: 0.1, limit: Limit::GRID, tol: None, tol_per_res: 0.0, bend: None, export: false };
        let ctx = Ctx::new(0.0, vec![]);
        let v = make(&tape, &paint, &ctx, [-1.2, -1.2, -1.2], [1.7, 1.2, 1.2], how);
        let on_block = v.verts.iter().zip(&v.paint_at).filter(|(q, _)| ink_core::eval::eval_point(&block, &ctx, **q).abs() < 0.02 && q[0] > 1.05);
        let mut n = 0;
        for (q, at) in on_block {
            assert_eq!(ink_core::eval::eval_point(&paint[0], &ctx, *at), 1.0, "the block's surface at {q:?}");
            n += 1;
        }
        assert!(n > 50, "{n} vertices on the block");
        for (q, at) in v.verts.iter().zip(&v.paint_at) {
            assert!(ink_core::eval::eval_point(&tape, &ctx, *at) < 0.0, "{q:?} read outside, at {at:?}");
        }
        for (q, at) in v.verts.iter().zip(&v.paint_at).filter(|(q, _)| ink_core::eval::eval_point(&block, &ctx, **q) > 0.02) {
            assert_eq!(ink_core::eval::eval_point(&paint[0], &ctx, *at), 0.0, "the cube's surface at {q:?}");
        }
    }

    /// 40 x 40 plates at res 2 as one body, the first painted 1: face vertices by side, each checked to read 1.
    fn a_plate_reads_its_own_paint(plates: &[(f64, f64)]) -> [usize; 2] {
        let mut g = Graph::new();
        let [x, y, z] = [Var::X, Var::Y, Var::Z].map(|v| g.var(v));
        let abs = |g: &mut Graph, v| {
            let n = g.neg(v);
            g.max(v, n)
        };
        let [ax, ay] = [x, y].map(|v| abs(&mut g, v));
        let (twenty, k, zero, one) = (g.constant(20.0), g.constant(1e12), g.constant(0.0), g.constant(1.0));
        let m = g.max(ax, ay);
        let side = g.sub(m, twenty);
        let plates: Vec<_> = plates
            .iter()
            .map(|&(lo, hi)| {
                let (c, r) = (g.constant(0.5 * (lo + hi)), g.constant(0.5 * (hi - lo)));
                let d = g.sub(z, c);
                let d = abs(&mut g, d);
                let d = g.sub(d, r);
                g.max(side, d)
            })
            .collect();
        let body = plates[1..].iter().fold(plates[0], |b, &p| g.min(b, p));
        let s = g.neg(plates[0]);
        let s = g.mul(s, k);
        let s = g.max(s, zero);
        let s = g.min(s, one);
        let (tape, paint) = (Arc::new(Tape::new(&g, body)), vec![Arc::new(Tape::new(&g, s))]);
        let how = How { res: 2.0, limit: Limit::GRID, tol: None, tol_per_res: 0.0, bend: None, export: false };
        let ctx = Ctx::new(0.0, vec![]);
        let v = make(&tape, &paint, &ctx, [-22.0, -22.0, -4.0], [22.0, 22.0, 4.0], how);
        let mut faces = [0, 0];
        for (q, at) in v.verts.iter().zip(&v.paint_at).filter(|(q, _)| q[0].abs().max(q[1].abs()) < 19.0 && q[2].abs() < 0.1) {
            assert_eq!(ink_core::eval::eval_point(&paint[0], &ctx, *at), 1.0, "the plate's surface at {q:?} read at {at:?}");
            faces[(q[2] > 0.0) as usize] += 1;
        }
        faces
    }

    #[test]
    fn a_sheet_thinner_than_the_step_or_beside_another_solid_has_its_own_paint() {
        let faces = a_plate_reads_its_own_paint(&[(-0.05, 0.05)]);
        assert!(faces.iter().all(|&n| n > 100), "{faces:?} vertices on the faces");
        let faces = a_plate_reads_its_own_paint(&[(-0.005, 0.005), (0.16, 2.0)]);
        assert!(faces[0] > 100, "{faces:?} vertices on the faces");
    }
}
