use ink_core::V3;
use ink_core::eval::{Ctx, eval_grads, eval_interval, eval_points};
use ink_core::interval::I;
use ink_core::tape::{BOTH, Pass, Tape};
use rayon::prelude::*;
use std::collections::HashMap;
use std::sync::atomic::{AtomicUsize, Ordering::Relaxed};
use std::sync::{Arc, Mutex, RwLock};

#[derive(Clone, Copy, Debug)]
pub struct Grid {
    pub origin: V3,
    pub h: f64,
    pub clip: (V3, V3),
}

impl Grid {
    pub fn new(origin: V3, h: f64) -> Grid {
        Grid { origin, h, clip: ([f64::NEG_INFINITY; 3], [f64::INFINITY; 3]) }
    }

    pub fn pos(&self, i: [i64; 3]) -> V3 {
        [self.origin[0] + self.h * i[0] as f64, self.origin[1] + self.h * i[1] as f64, self.origin[2] + self.h * i[2] as f64]
    }

    pub fn cell_bounds(&self, c: Cell) -> (V3, V3) {
        let (lo, hi) = (self.pos(c.i), self.pos([c.i[0] + c.size, c.i[1] + c.size, c.i[2] + c.size]));
        (std::array::from_fn(|k| lo[k].max(self.clip.0[k])), std::array::from_fn(|k| hi[k].min(self.clip.1[k])))
    }

    pub fn cell_sides(&self, c: Cell) -> V3 {
        let (lo, hi) = (self.pos(c.i), self.pos([c.i[0] + c.size, c.i[1] + c.size, c.i[2] + c.size]));
        std::array::from_fn(|k| if lo[k] >= self.clip.0[k] && hi[k] <= self.clip.1[k] { self.h * c.size as f64 } else { hi[k].min(self.clip.1[k]) - lo[k].max(self.clip.0[k]) })
    }

    pub fn meets(&self, c: Cell) -> bool {
        let (lo, hi) = self.cell_bounds(c);
        (0..3).all(|k| lo[k] <= hi[k])
    }

    pub fn cell_box(&self, c: Cell) -> [I; 3] {
        let (lo, hi) = self.cell_bounds(c);
        [I::new(lo[0], hi[0]), I::new(lo[1], hi[1]), I::new(lo[2], hi[2])]
    }
}

#[derive(Clone, Copy, Debug)]
pub struct Cell {
    pub i: [i64; 3],
    pub size: i64,
}

impl Cell {
    pub fn children(&self) -> [Cell; 8] {
        let h = self.size / 2;
        std::array::from_fn(|k| Cell { i: [self.i[0] + h * (k as i64 & 1), self.i[1] + h * ((k as i64 >> 1) & 1), self.i[2] + h * ((k as i64 >> 2) & 1)], size: h })
    }
}

pub fn root_for(lo: V3, hi: V3, h: f64, leaf: i64) -> (Grid, Cell) {
    let (grid, size, _) = grow_root(lo, hi, h, leaf);
    (grid, Cell { i: [0; 3], size })
}

/// The root grows until its far corner, as cells compute it, reaches `hi`: a size estimate alone rounds short.
pub fn try_root_for(lo: V3, hi: V3, h: f64, leaf: i64) -> Option<(Grid, Cell)> {
    let (grid, size, covers) = grow_root(lo, hi, h, leaf);
    covers.then_some((Grid { clip: (lo, hi), ..grid }, Cell { i: [0; 3], size }))
}

fn grow_root(lo: V3, hi: V3, h: f64, leaf: i64) -> (Grid, i64, bool) {
    let ext = crate::query::max_extent(lo, hi);
    let n = ((ext / h).ceil() as i64).max(1);
    let grid = Grid::new(lo, h);
    let covers = |s: i64| (0..3).all(|a| lo[a].is_finite() && grid.pos([s; 3])[a].is_finite() && grid.pos([s; 3])[a] >= hi[a]);
    let mut size = leaf;
    while size < n || !covers(size) {
        match size.checked_mul(2) {
            Some(s) if s <= 1 << 62 => size = s,
            _ => return (grid, size, false),
        }
    }
    (grid, size, true)
}

pub fn descend<R, FL, FF>(tape: &Arc<Tape>, ctx: &Ctx, grid: &Grid, cell: Cell, leaf: i64, on_leaf: &FL, on_full: &FF) -> Vec<R>
where
    R: Send,
    FL: Fn(&Arc<Tape>, Cell) -> Option<R> + Sync,
    FF: Fn(&Arc<Tape>, Cell) -> Option<R> + Sync,
{
    descend_go(tape, ctx, grid, cell, leaf, 0.0, &|| true, on_leaf, on_full)
}

pub fn descend_padded<R, FL, FF>(tape: &Arc<Tape>, ctx: &Ctx, grid: &Grid, cell: Cell, leaf: i64, pad: f64, on_leaf: &FL, on_full: &FF) -> Vec<R>
where
    R: Send,
    FL: Fn(&Arc<Tape>, Cell) -> Option<R> + Sync,
    FF: Fn(&Arc<Tape>, Cell) -> Option<R> + Sync,
{
    descend_go(tape, ctx, grid, cell, leaf, pad, &|| true, on_leaf, on_full)
}

#[allow(clippy::too_many_arguments)]
fn descend_go<R, FL, FF>(tape: &Arc<Tape>, ctx: &Ctx, grid: &Grid, cell: Cell, leaf: i64, pad: f64, go: &(dyn Fn() -> bool + Sync), on_leaf: &FL, on_full: &FF) -> Vec<R>
where
    R: Send,
    FL: Fn(&Arc<Tape>, Cell) -> Option<R> + Sync,
    FF: Fn(&Arc<Tape>, Cell) -> Option<R> + Sync,
{
    if !grid.meets(cell) || !go() {
        return Vec::new();
    }
    let mut ch = vec![BOTH; tape.len()];
    let mut b = grid.cell_box(cell);
    if pad > 0.0 {
        let g = pad * grid.h;
        b = b.map(|i| I::new(i.lo - g, i.hi + g));
    }
    let r = eval_interval(tape, ctx, b, Some(&mut ch));
    // A cell whose minimum is exactly 0 may hold surface on a face.
    if r.clear_of_surface() {
        return Vec::new();
    }
    if r.all_inside() {
        return on_full(tape, cell).into_iter().collect();
    }
    let sub = tape.narrowed(&ch);
    if cell.size <= leaf {
        return on_leaf(&sub, cell).into_iter().collect();
    }
    let parts: Vec<Vec<R>> = cell.children().par_iter().map(|k| descend_go(&sub, ctx, grid, *k, leaf, pad, go, on_leaf, on_full)).collect();
    parts.into_iter().flatten().collect()
}

pub struct Local<'a> {
    tape: &'a Arc<Tape>,
    ctx: &'a Ctx,
    origin: V3,
    size: f64,
    blocks: RwLock<HashMap<(u32, [i64; 3]), Arc<Tape>>>,
    near: Vec<Mutex<HashMap<(u32, [i64; 3]), Arc<Tape>>>>,
    work: AtomicUsize,
    made: AtomicUsize,
    rays: AtomicUsize,
}

const LEVELS: u32 = 20;

impl<'a> Local<'a> {
    pub fn new(tape: &'a Arc<Tape>, ctx: &'a Ctx, origin: V3, size: f64) -> Local<'a> {
        let near = (0..rayon::current_num_threads()).map(|_| Mutex::new(HashMap::new())).collect();
        Local { tape, ctx, origin, size, blocks: RwLock::new(HashMap::new()), near, work: Default::default(), made: Default::default(), rays: Default::default() }
    }

    pub fn whole(tape: &'a Arc<Tape>, ctx: &'a Ctx) -> Local<'a> {
        Local {
            tape,
            ctx,
            origin: [0.0; 3],
            size: f64::INFINITY,
            blocks: RwLock::new(HashMap::new()),
            near: Vec::new(),
            work: Default::default(),
            made: Default::default(),
            rays: Default::default(),
        }
    }

    pub fn ctx(&self) -> &'a Ctx {
        self.ctx
    }

    pub fn work(&self) -> usize {
        self.work.load(Relaxed)
    }

    pub fn blocks_work(&self) -> usize {
        self.made.load(Relaxed)
    }

    pub fn ray_evals(&self) -> usize {
        self.rays.load(Relaxed)
    }

    pub(crate) fn count_ray_evals(&self, n: usize) {
        self.rays.fetch_add(n, Relaxed);
    }

    fn blocked(&self) -> bool {
        self.size > 0.0 && self.size.is_finite()
    }

    pub fn tape_over(&self, b: &[I; 3]) -> Arc<Tape> {
        if !self.blocked() || !b.iter().all(|i| i.lo.is_finite() && i.hi.is_finite()) {
            return self.tape.clone();
        }
        let key = |v: f64, a: usize| ((v - self.origin[a]) / self.size).floor() as i64;
        let (klo, khi): ([i64; 3], [i64; 3]) = (std::array::from_fn(|a| key(b[a].lo, a)), std::array::from_fn(|a| key(b[a].hi, a)));
        for level in 0..LEVELS {
            let k = klo.map(|x| x >> level);
            if k != khi.map(|x| x >> level) {
                continue;
            }
            let bb = self.block_box(level, k);
            if (0..3).all(|a| bb[a].lo <= b[a].lo && b[a].hi <= bb[a].hi) {
                return self.block(level, k);
            }
        }
        self.tape.clone()
    }

    pub fn eval(&self, pts: &[V3]) -> Vec<f64> {
        self.each(pts, Pass::Point, |tape, p, out| eval_points(tape, self.ctx, p, out))
    }

    pub fn grads(&self, pts: &[V3]) -> Vec<[f64; 4]> {
        self.each(pts, Pass::Gradient, |tape, p, out| *out = eval_grads(tape, self.ctx, p))
    }

    fn each<R: Copy + Default + Send>(&self, pts: &[V3], pass: Pass, run: impl Fn(&Tape, &[V3], &mut Vec<R>) + Sync) -> Vec<R> {
        let key = |p: &V3| -> [i64; 3] { std::array::from_fn(|a| ((p[a] - self.origin[a]) / self.size).floor() as i64) };
        let mut out = vec![R::default(); pts.len()];
        out.par_chunks_mut(4096).zip(pts.par_chunks(4096)).for_each(|(out, pts)| {
            let mut order: Vec<([i64; 3], u32)> = pts.iter().enumerate().map(|(i, p)| (key(p), i as u32)).collect();
            order.sort_unstable();
            let (mut p, mut v) = (Vec::new(), Vec::new());
            for g in order.chunk_by(|a, b| a.0 == b.0) {
                let tape = self.block(0, g[0].0);
                self.work.fetch_add(tape.work(pass) * g.len(), Relaxed);
                p.clear();
                p.extend(g.iter().map(|&(_, i)| pts[i as usize]));
                v.clear();
                run(&tape, &p, &mut v);
                for (&(_, i), r) in g.iter().zip(&v) {
                    out[i as usize] = *r;
                }
            }
        });
        out
    }

    fn block(&self, level: u32, k: [i64; 3]) -> Arc<Tape> {
        if level >= LEVELS || !self.blocked() {
            return self.tape.clone();
        }
        let near = rayon::current_thread_index().and_then(|i| self.near.get(i));
        if let Some(t) = near.and_then(|n| n.lock().unwrap().get(&(level, k)).cloned()) {
            return t;
        }
        let t = self.shared_block(level, k);
        if let Some(n) = near {
            n.lock().unwrap().insert((level, k), t.clone());
        }
        t
    }

    fn shared_block(&self, level: u32, k: [i64; 3]) -> Arc<Tape> {
        if let Some(t) = self.blocks.read().unwrap().get(&(level, k)) {
            return t.clone();
        }
        let parent = self.block(level + 1, k.map(|x| x.div_euclid(2)));
        let mut ch = vec![BOTH; parent.len()];
        eval_interval(&parent, self.ctx, self.block_box(level, k), Some(&mut ch));
        let t = parent.narrowed(&ch);
        let simplified = if Arc::ptr_eq(&t, &parent) { 0 } else { parent.simplify_work(&t) };
        self.made.fetch_add(parent.work(Pass::Box) + simplified, Relaxed);
        self.blocks.write().unwrap().entry((level, k)).or_insert(t).clone()
    }

    fn block_box(&self, level: u32, k: [i64; 3]) -> [I; 3] {
        let size = self.size * (1u64 << level) as f64;
        let pad = 1e-9 * size;
        std::array::from_fn(|a| {
            let lo = self.origin[a] + size * k[a] as f64;
            I::new(lo - pad - 1e-15 * lo.abs(), lo + size + pad + 1e-15 * lo.abs())
        })
    }
}

pub fn grid_inside(tape: &Arc<Tape>, ctx: &Ctx, origin: V3, h: f64, dims: [usize; 3]) -> Option<(Vec<bool>, usize)> {
    const LEAF: i64 = 8;
    let top: V3 = std::array::from_fn(|a| origin[a] + h * (dims[a].max(1) - 1) as f64);
    let (root, cell) = root_for(origin, top, h, LEAF);
    let grid = Grid { clip: (origin, top), ..root };
    let points = |c: Cell| -> Vec<usize> {
        let r: [std::ops::RangeInclusive<usize>; 3] = std::array::from_fn(|a| c.i[a] as usize..=((c.i[a] + c.size) as usize).min(dims[a] - 1));
        let mut out = Vec::new();
        for k in r[2].clone() {
            for j in r[1].clone() {
                for i in r[0].clone() {
                    out.push(ink_core::grid::index([i, j, k], dims));
                }
            }
        }
        out
    };
    let evaluated = AtomicUsize::new(0);
    let leaf = |t: &Arc<Tape>, c: Cell| -> Option<Vec<usize>> {
        let idx = points(c);
        let pts: Vec<V3> = idx.iter().map(|&n| grid.pos(ink_core::grid::ijk(n, dims).map(|v| v as i64))).collect();
        let mut vals = Vec::new();
        eval_points(t, ctx, &pts, &mut vals);
        evaluated.fetch_add(pts.len(), Relaxed);
        Some(idx.into_iter().zip(vals).filter(|(_, v)| ink_core::sign::inside(*v)).map(|(n, _)| n).collect())
    };
    let full = |_: &Arc<Tape>, c: Cell| Some(points(c));
    let mut inside = vec![false; dims.iter().product()];
    if dims.iter().all(|&d| d > 0) {
        for n in descend_go(tape, ctx, &grid, cell, LEAF, 0.0, &|| !crate::stop::reached(), &leaf, &full).into_iter().flatten() {
            inside[n] = true;
        }
    }
    (!crate::stop::reached()).then(|| (inside, evaluated.into_inner()))
}

#[cfg(test)]
mod tests {
    use super::*;
    use ink_core::graph::{BinOp, Graph, UnOp, Var};

    #[test]
    fn a_grids_signs_are_each_points_evaluating_only_near_the_surface() {
        let mut g = Graph::new();
        let (x, y, z) = (g.var(Var::X), g.var(Var::Y), g.var(Var::Z));
        let mut f = None;
        for i in 0..12 {
            let c = g.constant(-30.0 + 5.5 * i as f64);
            let dx = g.bin(BinOp::Sub, x, c);
            let dz = g.bin(BinOp::Sub, z, c);
            let (a, b, k) = (g.un(UnOp::Square, dx), g.un(UnOp::Square, y), g.un(UnOp::Square, dz));
            let s = g.bin(BinOp::Add, a, b);
            let s = g.bin(BinOp::Add, s, k);
            let r = g.un(UnOp::Sqrt, s);
            let two = g.constant(2.0);
            let ball = g.bin(BinOp::Sub, r, two);
            f = Some(f.map_or(ball, |m| g.bin(BinOp::Min, m, ball)));
        }
        let tape = Arc::new(Tape::new(&g, f.unwrap()));
        let ctx = Ctx::new(0.0, vec![]);
        let (origin, h, dims) = ([-40.0, -10.0, -40.0], 0.5, [161, 41, 161]);
        let (inside, evaluated) = grid_inside(&tape, &ctx, origin, h, dims).expect("no time limit");
        let pts: Vec<V3> = (0..inside.len())
            .map(|n| {
                let q = ink_core::grid::ijk(n, dims);
                std::array::from_fn(|a| origin[a] + h * q[a] as f64)
            })
            .collect();
        let each = ink_core::eval::eval_points_par(&tape, &ctx, &pts);
        assert!(each.iter().zip(&inside).all(|(v, i)| ink_core::sign::inside(*v) == *i), "a sign differs from the point's own");
        assert!(inside.iter().filter(|&&i| i).count() > 1000, "the balls hold points");
        assert!(evaluated * 10 < inside.len(), "{evaluated} of {} points evaluated", inside.len());
    }
}
