use super::proof::worked;
use super::rotation;
use crate::octree::{Cell, Grid, try_root_for};
use crate::search;
use crate::stop::{Limit, Stopped};
use ink_core::V3;
use ink_core::eval::{Ctx, eval_interval, eval_interval_in};
use ink_core::interval::{I, add_o, mul_o};
use ink_core::tape::{BOTH, Tape};
use rayon::prelude::*;
use std::collections::HashMap;
use std::sync::atomic::{AtomicUsize, Ordering::Relaxed};
use std::sync::{Arc, OnceLock};

pub fn max_extent(lo: V3, hi: V3) -> f64 {
    (0..3).map(|a| hi[a] - lo[a]).fold(0.0, f64::max)
}

pub fn focus(tape: &Arc<Tape>, ctx: &Ctx, lo: V3, hi: V3) -> Arc<Tape> {
    let b: [I; 3] = std::array::from_fn(|k| I::new(lo[k], hi[k]));
    let mut ch = vec![BOTH; tape.len()];
    eval_interval(tape, ctx, b, Some(&mut ch));
    tape.narrowed(&ch)
}

pub type Bounds = (V3, V3, f64);

pub fn bounds(tape: &Arc<Tape>, ctx: &Ctx, lo: V3, hi: V3) -> Option<(V3, V3, f64)> {
    bounds_with_limit(tape, ctx, lo, hi, Limit::current()).unwrap_or_else(|_| Some((lo, hi, max_extent(lo, hi))))
}

pub fn bounds_with_limit(tape: &Arc<Tape>, ctx: &Ctx, lo: V3, hi: V3, limit: Limit) -> Result<Option<Bounds>, Stopped> {
    enclosing_bounds(tape, ctx, lo, hi, "bounds", &[64.0, 256.0], limit)
}

#[derive(Clone, Copy, Debug, PartialEq, serde::Serialize, serde::Deserialize)]
pub enum Extent {
    Empty,
    Bounded(V3, V3),
    Unbounded,
    Stopped,
}

const EXTENT_BUDGET: usize = 1 << 13;

const TB: f64 = 1_099_511_627_776.0;

pub const REACH: f64 = 1e9;

pub fn extent(tape: &Arc<Tape>, ctx: &Ctx, window: (V3, V3)) -> Extent {
    extent_with_limit(tape, ctx, window, Limit::current())
}

pub fn extent_with_limit(tape: &Arc<Tape>, ctx: &Ctx, window: (V3, V3), limit: Limit) -> Extent {
    let (key, ctx) = crate::cache::ask_region(crate::code(), "extent", &[tape], ctx, window, |_| {});
    crate::cache::answer_if(key, || extent_now(tape, &ctx, window, limit), |e| *e != Extent::Stopped)
}

pub(super) fn extent_now(tape: &Arc<Tape>, ctx: &Ctx, window: (V3, V3), limit: Limit) -> Extent {
    let mut found = Found { limit, ..Found::default() };
    let mut budget = EXTENT_BUDGET >> 10;
    while !limit.reached() {
        if let Some(e) = extent_within(tape, tape.len() - 1, ctx, window, budget, &mut found) {
            return if limit.reached() { Extent::Stopped } else { e };
        }
        if budget >= EXTENT_BUDGET {
            break;
        }
        budget *= 2;
    }
    if limit.reached() { Extent::Stopped } else { Extent::Unbounded }
}

pub(super) struct Found {
    limit: Limit,
    results: HashMap<Vec<usize>, Result<Extent, usize>>,
    searches: HashMap<Vec<usize>, Covers>,
}

impl Default for Found {
    fn default() -> Self {
        Self { limit: Limit::current(), results: HashMap::new(), searches: HashMap::new() }
    }
}

fn extent_within(tape: &Arc<Tape>, i: usize, ctx: &Ctx, window: (V3, V3), budget: usize, found: &mut Found) -> Option<Extent> {
    use ink_core::graph::BinOp;
    use ink_core::tape::Op;
    if found.limit.reached() {
        return None;
    }
    let i = value_of(tape, i);
    match found.results.get([i].as_slice()) {
        Some(Ok(e)) => return Some(*e),
        Some(Err(b)) if *b >= budget => return None,
        _ => {}
    }
    let is = |i: usize, o: BinOp| matches!(tape.ssa[i].op, Op::Bin(x) if x == o);
    let e = match tape.ssa[i].op {
        Op::Bin(BinOp::Min) => union(members(tape, i, BinOp::Min).into_iter(), |m| extent_within(tape, m, ctx, window, budget, found)),
        Op::Bin(BinOp::Max) => match members(tape, i, BinOp::Max)[..] {
            [m] => extent_within(tape, m, ctx, window, budget, found),
            ref ms => {
                let mut e = None;
                for &m in ms {
                    if found.limit.reached() {
                        return None;
                    }
                    e = extent_within(tape, m, ctx, window, budget, found).filter(|e| *e != Extent::Unbounded);
                    if e.is_some() {
                        break;
                    }
                }
                let bounded = |e: &Option<Extent>| matches!(e, Some(Extent::Bounded(..) | Extent::Empty));
                let split = |u: usize, found: &mut Found| {
                    let rest: Vec<usize> = ms.iter().copied().filter(|&m| m != u).collect();
                    let mut cones = Cones::new(tape);
                    let (all, with, mut read, mut each) = (cones.len(&[i]), cones.len(&rest) + 1, 0, Vec::new());
                    for m in members(tape, u, BinOp::Min) {
                        if found.limit.reached() {
                            return None;
                        }
                        let (s, e): (Vec<usize>, _) = (rest.iter().copied().chain([m]).collect(), extent_within(tape, m, ctx, window, budget, found));
                        if !bounded(&e) {
                            read += with + cones.len(&[m]);
                            if read > all {
                                return None;
                            }
                        }
                        each.push((s, e));
                    }
                    each.iter().any(|(_, e)| bounded(e)).then_some(each)
                };
                match e {
                    Some(e) => Some(e),
                    None => match ms.iter().rev().find(|&&m| is(m, BinOp::Min)).and_then(|&u| split(u, found)) {
                        Some(each) => union(each.into_iter(), |(s, alone)| match alone {
                            Some(e @ (Extent::Bounded(..) | Extent::Empty)) => Some(e),
                            _ => found_whole(tape, &s, ctx, window, budget, found),
                        }),
                        None => found_whole(tape, &[i], ctx, window, budget, found),
                    },
                }
            }
        },
        _ => found.search(tape, &[i], ctx, window, budget),
    };
    found.results.insert(vec![i], e.ok_or(budget));
    e
}

fn found_whole(tape: &Arc<Tape>, set: &[usize], ctx: &Ctx, window: (V3, V3), budget: usize, found: &mut Found) -> Option<Extent> {
    if found.limit.reached() {
        return None;
    }
    let mut key = set.to_vec();
    key.sort_unstable();
    key.push(usize::MAX);
    match found.results.get(&key) {
        Some(Ok(e)) => return Some(*e),
        Some(Err(b)) if *b >= budget => return None,
        _ => {}
    }
    let first = !found.results.contains_key(&key);
    let never = || crate::centred::centred_at_least(&[(&whole(tape, set), 0.0)], ctx, [I::ENTIRE; 3], 0.0);
    let e = found.search(tape, set, ctx, window, budget).or_else(|| (first && !found.limit.reached() && never()).then_some(Extent::Empty));
    found.results.insert(key, e.ok_or(budget));
    e
}

fn union<T>(items: impl Iterator<Item = T>, mut extent: impl FnMut(T) -> Option<Extent>) -> Option<Extent> {
    let mut u = Extent::Empty;
    for s in items {
        u = match (u, extent(s)?) {
            (_, Extent::Unbounded) => return Some(Extent::Unbounded),
            (Extent::Bounded(l0, h0), Extent::Bounded(l1, h1)) => {
                let (lo, hi) = ink_core::v3::box_union((l0, h0), (l1, h1));
                Extent::Bounded(lo, hi)
            }
            (Extent::Empty, e) => e,
            (e, _) => e,
        };
    }
    Some(u)
}

struct Cones<'a> {
    tape: &'a Tape,
    mark: Vec<u32>,
    walks: u32,
}

impl<'a> Cones<'a> {
    fn new(tape: &'a Tape) -> Self {
        Cones { tape, mark: vec![0; tape.len()], walks: 0 }
    }

    fn len(&mut self, set: &[usize]) -> usize {
        self.walks += 1;
        let (mut stack, mut n) = (set.to_vec(), set.len() - 1);
        while let Some(j) = stack.pop() {
            if std::mem::replace(&mut self.mark[j], self.walks) != self.walks {
                n += 1;
                let (args, k) = self.tape.ssa[j].args();
                stack.extend(args[..k].iter().map(|&a| a as usize));
            }
        }
        n
    }
}

fn whole(tape: &Arc<Tape>, set: &[usize]) -> Arc<Tape> {
    if set == [tape.len() - 1] { tape.clone() } else { Arc::new(tape.cone_max(set)) }
}

fn value_of(tape: &Tape, mut i: usize) -> usize {
    use ink_core::tape::Op;
    while let Op::Tag(_) | Op::Lipschitz | Op::Deriv(..) | Op::Real = tape.ssa[i].op {
        i = tape.ssa[i].a as usize;
    }
    i
}

fn members(tape: &Tape, i: usize, op: ink_core::graph::BinOp) -> Vec<usize> {
    use ink_core::tape::Op;
    let (mut out, mut stack, mut seen) = (Vec::new(), vec![i], vec![false; tape.ssa.len()]);
    while let Some(j) = stack.pop() {
        let j = value_of(tape, j);
        if std::mem::replace(&mut seen[j], true) {
            continue;
        }
        match tape.ssa[j].op {
            Op::Bin(o) if o == op => stack.extend([tape.ssa[j].b as usize, tape.ssa[j].a as usize]),
            _ => out.push(j),
        }
    }
    let mut cones = Cones::new(tape);
    out.sort_by_cached_key(|&m| (cones.len(&[m]), m));
    out
}

struct ExtentWalk<C> {
    stack: Vec<Spec<C>>,
    lo: V3,
    hi: V3,
    evals: usize,
}

struct Spec<C> {
    cell: C,
    step: Option<Box<Step<C>>>,
}

enum Step<C> {
    Skip,
    Settled(usize),
    Join(usize, [I; 3]),
    Split(usize, Option<usize>, Vec<Spec<C>>),
}

const AHEAD_DEPTH: u32 = 2;

impl<C: Send> ExtentWalk<C> {
    fn new(stack: Vec<C>) -> Self {
        Self { stack: stack.into_iter().map(|cell| Spec { cell, step: None }).collect(), lo: [f64::INFINITY; 3], hi: [f64::NEG_INFINITY; 3], evals: 0 }
    }

    /// Each step is a function of its cell, so the walk and where a budget stops it match on any thread count.
    fn walk(&mut self, budget: usize, limit: Limit, step: &(dyn Fn(&C) -> Step<C> + Sync)) -> Option<Extent> {
        let threads = rayon::current_num_threads();
        while !limit.reached() {
            let Some(mut x) = self.stack.pop() else { return Some(self.extent()) };
            if x.step.is_none() {
                if threads > 1 {
                    let mut picks: Vec<&mut Spec<C>> =
                        std::iter::once(&mut x).chain(self.stack.iter_mut().rev().take(4 * threads).filter(|s| s.step.is_none()).take(threads - 1)).collect();
                    picks.par_iter_mut().for_each(|s| ahead(s, AHEAD_DEPTH, limit, step));
                } else {
                    x.step = Some(Box::new(step(&x.cell)));
                }
            }
            if limit.reached() || x.step.is_none() {
                self.stack.push(x);
                return None;
            }
            match *x.step.take().expect("a step found") {
                Step::Skip => {}
                Step::Settled(n) => {
                    self.evals += 1;
                    super::proof::worked_len(n);
                }
                Step::Join(n, b) => {
                    self.evals += 1;
                    super::proof::worked_len(n);
                    self.join(b);
                }
                Step::Split(n, far, kids) => {
                    self.evals += 1;
                    super::proof::worked_len(n);
                    if self.evals >= budget {
                        x.step = Some(Box::new(Step::Split(n, far, kids)));
                        self.stack.push(x);
                        self.evals -= 1;
                        return None;
                    }
                    if let Some(m) = far {
                        self.evals += 1;
                        super::proof::worked_len(m);
                    }
                    self.stack.extend(kids);
                }
            }
        }
        None
    }

    fn join(&mut self, b: [I; 3]) {
        for k in 0..3 {
            self.lo[k] = self.lo[k].min(b[k].lo);
            self.hi[k] = self.hi[k].max(b[k].hi);
        }
    }

    fn extent(&self) -> Extent {
        if self.lo[0] > self.hi[0] { Extent::Empty } else { Extent::Bounded(self.lo, self.hi) }
    }
}

fn ahead<C: Send>(x: &mut Spec<C>, depth: u32, limit: Limit, step: &(dyn Fn(&C) -> Step<C> + Sync)) {
    if limit.reached() {
        return;
    }
    if x.step.is_none() {
        x.step = Some(Box::new(step(&x.cell)));
    }
    if depth > 0
        && let Some(Step::Split(_, _, kids)) = x.step.as_deref_mut()
    {
        kids.par_iter_mut().for_each(|k| ahead(k, depth - 1, limit, step));
    }
}

struct Covers {
    sectors: ExtentWalk<Sector>,
    boxes: ExtentWalk<CompactBox>,
}

impl Found {
    pub(super) fn search(&mut self, tape: &Arc<Tape>, set: &[usize], ctx: &Ctx, window: (V3, V3), budget: usize) -> Option<Extent> {
        let limit = self.limit;
        if limit.reached() {
            return None;
        }
        let covers = match self.searches.get_mut(set) {
            Some(covers) => covers,
            None => {
                let t = whole(tape, set);
                if reaches_far(&t, ctx, window, limit) {
                    return Some(Extent::Unbounded);
                }
                if limit.reached() {
                    return None;
                }
                self.searches.entry(set.to_vec()).or_insert_with(|| Covers::new(&t, ctx, window))
            }
        };
        let e = extent_sectors(&mut covers.sectors, ctx, window, budget, limit).or_else(|| extent_boxes(&mut covers.boxes, ctx, window, budget, limit)).or_else(|| {
            (budget == EXTENT_BUDGET && !limit.reached() && rotation::inside_window(&whole(tape, set), ctx, window, limit)).then_some(Extent::Bounded(window.0, window.1))
        });
        if e.is_some() {
            self.searches.remove(set);
        }
        e
    }
}

fn reaches_far(tape: &Tape, ctx: &Ctx, window: (V3, V3), limit: Limit) -> bool {
    let (c, r) = centre_radius(window);
    let mut slots = Vec::new();
    (0..27).filter(|&k| k != 13).take_while(|_| !limit.reached()).any(|k| {
        let d = [k % 3, k / 3 % 3, k / 9].map(|x| x as f64 - 1.0);
        let p: [I; 3] = std::array::from_fn(|a| I::point(c[a] + TB * r[a] * d[a]));
        worked(tape);
        eval_interval_in(tape, ctx, p, None, &mut slots).all_inside()
    })
}

/// r must not be 0 (the sectors would collapse onto c); both halved before the sum, which overflows near 1e308.
fn centre_radius(window: (V3, V3)) -> (V3, V3) {
    (std::array::from_fn(|k| 0.5 * window.0[k] + 0.5 * window.1[k]), std::array::from_fn(|k| (0.5 * window.1[k] - 0.5 * window.0[k]).max(f64::MIN_POSITIVE)))
}

#[derive(Clone)]
struct Sector {
    axis: usize,
    side: f64,
    v: [(f64, f64); 2],
    s: (f64, f64),
    tape: Arc<Tape>,
}

struct CompactBox {
    lo: V3,
    hi: V3,
    tape: Arc<Tape>,
}

impl Covers {
    fn new(tape: &Arc<Tape>, ctx: &Ctx, window: (V3, V3)) -> Self {
        let (c, r) = centre_radius(window);
        let mut sectors = ExtentWalk::new(
            (0..6).map(|f| Sector { axis: f / 2, side: if f % 2 == 0 { -1.0 } else { 1.0 }, v: [(-1.0, 1.0); 2], s: (1.0, f64::INFINITY), tape: tape.clone() }).collect(),
        );
        let wbox = std::array::from_fn(|k| I::new((c[k] - r[k]).next_down(), (c[k] + r[k]).next_up()));
        if ink_core::eval::eval_interval_linear(tape, ctx, &ink_core::eval::Region::Box(wbox), None).may_be_inside() {
            sectors.join(wbox);
        }
        let boxes = ExtentWalk::new(vec![CompactBox { lo: [-1.0; 3], hi: [1.0; 3], tape: tape.clone() }]);
        Self { sectors, boxes }
    }
}

fn extent_sectors(cover: &mut ExtentWalk<Sector>, ctx: &Ctx, window: (V3, V3), budget: usize, limit: Limit) -> Option<Extent> {
    use ink_core::eval::{Region, eval_interval_linear};
    let (c, r) = centre_radius(window);
    let others = |axis: usize| -> [usize; 2] { [(axis + 1) % 3, (axis + 2) % 3] };
    let region = |x: &Sector| {
        let mut q = [I::point(0.0); 3];
        q[x.axis] = I::point(x.side);
        for (j, &k) in others(x.axis).iter().enumerate() {
            q[k] = I::new(x.v[j].0, x.v[j].1);
        }
        Region::Sector { c, r, q, s: I::new(x.s.0, x.s.1) }
    };
    let step = |x: &Sector| -> Step<Sector> {
        // Doubled past the largest float: no real point is that far.
        if x.s.0.is_infinite() {
            return Step::Skip;
        }
        let reg = region(x);
        let mut ch = vec![BOTH; x.tape.len()];
        let v = eval_interval_linear(&x.tape, ctx, &reg, Some(&mut ch));
        let n = x.tape.len();
        if v.none_inside() {
            return Step::Settled(n);
        }
        let far = x.s.1.is_infinite();
        let width = (x.v[0].1 - x.v[0].0).max(x.v[1].1 - x.v[1].0);
        let fine = if x.s.0 >= 2.0 { 0.5 } else { 0.125 };
        if !far && width <= fine && x.s.1 <= 2.0 * x.s.0 {
            return Step::Join(n, reg.bounds());
        }
        let sub = x.tape.narrowed(&ch);
        let kid = |f: &dyn Fn(&mut Sector)| {
            let mut y = Sector { tape: sub.clone(), ..x.clone() };
            f(&mut y);
            Spec { cell: y, step: None }
        };
        let checked = far && width > 1.0 / 64.0;
        let narrower = !far
            || checked && {
                let mut y = region(x);
                if let Region::Sector { s, .. } = &mut y {
                    *s = I::new(x.s.0.max((REACH + c[x.axis].abs()) / r[x.axis]), f64::INFINITY);
                }
                eval_interval_linear(&sub, ctx, &y, None).may_be_inside()
            };
        let kids = if narrower {
            let j = if x.v[0].1 - x.v[0].0 >= x.v[1].1 - x.v[1].0 { 0 } else { 1 };
            let m = 0.5 * (x.v[j].0 + x.v[j].1);
            vec![kid(&|y| y.v[j].1 = m), kid(&|y| y.v[j].0 = m)]
        } else {
            let m = 2.0 * x.s.0;
            vec![kid(&|y| y.s.1 = m), kid(&|y| y.s.0 = m)]
        };
        Step::Split(n, checked.then(|| sub.len()), kids)
    };
    cover.walk(budget, limit, &step)
}

/// x = c + r u / (1 - |u|): u = +-1/2 is the window's faces, u = +-1 infinity.
fn from_u(u: f64, c: f64, r: f64) -> f64 {
    if u >= 1.0 {
        f64::INFINITY
    } else if u <= -1.0 {
        f64::NEG_INFINITY
    } else if u == 0.5 {
        c + r
    } else if u == -0.5 {
        c - r
    } else {
        c + r * u / (1.0 - u.abs())
    }
}

fn extent_boxes(cover: &mut ExtentWalk<CompactBox>, ctx: &Ctx, window: (V3, V3), budget: usize, limit: Limit) -> Option<Extent> {
    use ink_core::eval::{Region, eval_interval_linear};
    let (c, r) = centre_radius(window);
    let step = |cell: &CompactBox| -> Step<CompactBox> {
        let b: [I; 3] = std::array::from_fn(|k| I::new(from_u(cell.lo[k], c[k], r[k]), from_u(cell.hi[k], c[k], r[k])));
        let mut ch = vec![BOTH; cell.tape.len()];
        let v = eval_interval_linear(&cell.tape, ctx, &Region::Box(b), Some(&mut ch));
        let n = cell.tape.len();
        if v.none_inside() || (0..3).any(|k| cell.lo[k] >= 1.0 || cell.hi[k] <= -1.0) {
            return Step::Settled(n);
        }
        let infinite: Vec<usize> = (0..3).filter(|&k| cell.lo[k] <= -1.0 || cell.hi[k] >= 1.0).collect();
        if infinite.is_empty() {
            return Step::Join(n, b);
        }
        let sub = cell.tape.narrowed(&ch);
        let width = |k: usize| (cell.hi[k] - cell.lo[k], infinite.contains(&k));
        let k = (0..3).max_by(|&i, &j| width(i).partial_cmp(&width(j)).unwrap()).unwrap();
        let m = 0.5 * (cell.lo[k] + cell.hi[k]);
        let (mut h1, mut l2) = (cell.hi, cell.lo);
        (h1[k], l2[k]) = (m, m);
        Step::Split(
            n,
            None,
            vec![Spec { cell: CompactBox { lo: cell.lo, hi: h1, tape: sub.clone() }, step: None }, Spec { cell: CompactBox { lo: l2, hi: cell.hi, tape: sub }, step: None }],
        )
    };
    cover.walk(budget, limit, &step)
}

pub fn bounds_quick(tape: &Arc<Tape>, ctx: &Ctx, lo: V3, hi: V3) -> Option<(V3, V3, f64)> {
    bounds_quick_with_limit(tape, ctx, lo, hi, Limit::current()).unwrap_or_else(|_| Some((lo, hi, max_extent(lo, hi))))
}

pub fn bounds_quick_with_limit(tape: &Arc<Tape>, ctx: &Ctx, lo: V3, hi: V3, limit: Limit) -> Result<Option<Bounds>, Stopped> {
    enclosing_bounds(tape, ctx, lo, hi, "bounds-quick", &[32.0, 64.0], limit)
}

fn enclosing_bounds(tape: &Arc<Tape>, ctx: &Ctx, lo: V3, hi: V3, query: &str, passes: &[f64], limit: Limit) -> Result<Option<Bounds>, Stopped> {
    let (key, ctx) = crate::cache::ask_region(crate::code(), query, &[tape], ctx, (lo, hi), |_| {});
    crate::cache::answer_if(
        key,
        || {
            if limit.reached() {
                return Err(Stopped);
            }
            let bounds = bounds_passes(tape, &ctx, lo, hi, passes, limit);
            if limit.reached() { Err(Stopped) } else { Ok(bounds) }
        },
        Result::is_ok,
    )
}

pub fn radial_extent(tape: &Tape, ctx: &Ctx, lo: V3, hi: V3, split_z: bool, tol: f64, budget: usize) -> Option<(f64, f64)> {
    radial_extent_with_limit(tape, ctx, (lo, hi), split_z, tol, budget, Limit::current())
}

pub fn radial_extent_with_limit(tape: &Tape, ctx: &Ctx, (lo, hi): (V3, V3), split_z: bool, tol: f64, budget: usize, limit: Limit) -> Option<(f64, f64)> {
    radial_extent_by(ctx, (lo, hi), split_z, tol, budget, limit, |c, b| Some(eval_interval(tape, c, b, None)))
}

pub(super) fn radial_extent_by(
    ctx: &Ctx,
    (lo, hi): (V3, V3),
    split_z: bool,
    tol: f64,
    budget: usize,
    limit: Limit,
    eval: impl FnMut(&Ctx, [I; 3]) -> Option<I>,
) -> Option<(f64, f64)> {
    use std::cell::{Cell, RefCell};
    let far = |b: &[I; 3]| radius(b[0].lo.abs().max(b[0].hi.abs()), b[1].lo.abs().max(b[1].hi.abs())).hi;
    let corner = |b: &[I; 3]| {
        let pick = |x: I| if x.lo.abs() > x.hi.abs() { x.lo } else { x.hi };
        radius(pick(b[0]), pick(b[1])).lo
    };
    let (lower, kept, seen) = (Cell::new(0.0f64), Cell::new(0.0f64), Cell::new(false));
    let eval = RefCell::new(eval);
    let test = |n: &search::Node<f64>| -> search::Test<f64, ()> {
        let Some(v) = (eval.borrow_mut())(&n.ctx, n.b) else {
            return search::Test::Settled;
        };
        if v.none_inside() {
            return search::Test::Settled;
        }
        seen.set(true);
        let gap = |x: I| x.lo.max(-x.hi).max(0.0);
        if v.all_inside() || far(&n.b) - radius(gap(n.b[0]), gap(n.b[1])).lo.max(lower.get()) <= tol {
            if v.all_inside() {
                lower.set(lower.get().max(corner(&n.b)));
            }
            kept.set(kept.get().max(far(&n.b)));
            return search::Test::Settled;
        }
        let mid = n.b.map(|x| x.mid());
        if (eval.borrow_mut())(&n.ctx, mid.map(I::point)).is_some_and(I::all_inside) {
            lower.set(lower.get().max(radius(mid[0], mid[1]).lo));
        }
        let w = n.b.map(|x| x.hi - x.lo);
        let space = [w[0], w[1], if split_z && w[2] > w[0].max(w[1]) { w[2] } else { 0.0 }];
        search::Test::Open { bound: -far(&n.b), smear: search::Smear { space, ..Default::default() }, state: far(&n.b) }
    };
    let root = search::Node { b: std::array::from_fn(|k| I::new(lo[k], hi[k])), ctx: Arc::new(ctx.clone()), state: 0.0 };
    let first = test(&root);
    let mut s = search::Search::start(vec![(root, first)], search::Precision { finest: 0.0, splits: 0, maps: true, closing: false });
    s.serially_with_limit(budget, 8, limit, test);
    let upper = s.left().map(|n| n.state).fold(kept.get(), f64::max);
    (seen.get() || s.left().next().is_some()).then(|| (lower.get(), upper.max(lower.get())))
}

/// Scaled by a power of two so the squares neither underflow nor overflow; each step rounded outward.
fn radius(x: f64, y: f64) -> I {
    use ink_core::graph::UnOp;
    use ink_core::interval::un;
    let m = x.abs().max(y.abs());
    if m == 0.0 || !m.is_finite() {
        return I::point(m);
    }
    let e = (m.log2().floor() as i32).clamp(-1000, 1000);
    let sq = |v: f64| un(UnOp::Square, mul_o(I::point(v), I::point(2f64.powi(-e))));
    mul_o(un(UnOp::Sqrt, add_o(sq(x), sq(y))), I::point(2f64.powi(e)))
}

fn bounds_passes(tape: &Arc<Tape>, ctx: &Ctx, lo: V3, hi: V3, passes: &[f64], limit: Limit) -> Option<(V3, V3, f64)> {
    let (mut lo, mut hi) = (lo, hi);
    let mut h = 0.0;
    let last = passes[passes.len() - 1];
    let extra = passes.iter().copied().chain(std::iter::repeat(last));
    let mut n = 0;
    let mut before = None;
    let parts = material_parts(tape);
    for divisions in extra {
        if limit.reached() {
            break;
        }
        n += 1;
        if n > passes.len() && (max_extent(lo, hi) >= 3.0 * h || before == Some((lo, hi))) {
            break;
        }
        before = Some((lo, hi));
        h = max_extent(lo, hi) / divisions;
        let Some((grid, root)) = try_root_for(lo, hi, h, 1) else { return Some((lo, hi, h)) };
        let ((nlo, nhi), ..) = bounds_cells(&parts, ctx, &grid, root, limit);
        if nlo[0] > nhi[0] {
            return None;
        }
        for k in 0..3 {
            lo[k] = lo[k].max(nlo[k]);
            hi[k] = hi[k].min(nhi[k]);
        }
    }
    Some((lo, hi, h))
}

pub(super) fn bounds_cells(parts: &[Arc<Tape>], ctx: &Ctx, grid: &Grid, root: Cell, limit: Limit) -> ((V3, V3), usize, usize) {
    let longest = parts.iter().map(|t| t.len()).max().unwrap_or(0);
    let (visited, waiting) = (AtomicUsize::new(0), AtomicUsize::new(0));
    let threads = if longest >= PARALLEL_BOUNDS { rayon::current_num_threads() } else { 1 };
    let found = if threads > 1 {
        rayon::in_place_scope(|scope| bounds_below(parts, ctx, grid, root, limit, &visited, Some((scope, &waiting, 8 * threads))))
    } else {
        bounds_below(parts, ctx, grid, root, limit, &visited, None)
    };
    (found, visited.into_inner(), longest)
}

const PARALLEL_BOUNDS: usize = 4096;
type CellRange = (I, Vec<u8>);

fn bounds_below<'scope>(
    parts: &[Arc<Tape>],
    ctx: &'scope Ctx,
    grid: &Grid,
    root: Cell,
    limit: Limit,
    visited: &'scope AtomicUsize,
    scope: Option<(&rayon::Scope<'scope>, &'scope AtomicUsize, usize)>,
) -> (V3, V3) {
    let (mut lo, mut hi) = ink_core::v3::EMPTY_BOX;
    let mut pending: Vec<_> = parts.iter().map(|t| (t.clone(), root, None::<Arc<OnceLock<CellRange>>>)).collect();
    let parallel = |t: &Tape| t.len() >= PARALLEL_BOUNDS && scope.is_some();
    let full = move |t: &Tape, bx| {
        visited.fetch_add(1, Relaxed);
        let mut choices = vec![BOTH; t.len()];
        (eval_interval(t, ctx, bx, Some(&mut choices)), choices)
    };
    let outside = |bx: [I; 3], lo: V3, hi: V3| (0..3).any(|k| bx[k].lo < lo[k] || bx[k].hi > hi[k]);
    while let Some((t, c, prefetched)) = pending.pop() {
        if limit.reached() {
            return grid.cell_bounds(root);
        }
        let local = OnceLock::new();
        let range = prefetched.as_deref().unwrap_or(&local);
        if !grid.meets(c) {
            continue;
        }
        let bx = grid.cell_box(c);
        if !outside(bx, lo, hi) || range.get().is_some_and(|(v, _)| v.none_inside()) {
            continue;
        }
        if lo[0] <= hi[0] {
            let mut slabs = [bx; 6];
            let mut n = 0;
            let mut whole = false;
            for k in 0..3 {
                for side in
                    [(bx[k].lo < lo[k]).then(|| I::new(bx[k].lo, bx[k].hi.min(lo[k]))), (bx[k].hi > hi[k]).then(|| I::new(bx[k].lo.max(hi[k]), bx[k].hi))].into_iter().flatten()
                {
                    whole |= side.lo.to_bits() == bx[k].lo.to_bits() && side.hi.to_bits() == bx[k].hi.to_bits();
                    slabs[n][k] = side;
                    n += 1;
                }
            }
            let read = |&b: &[I; 3]| {
                visited.fetch_add(1, Relaxed);
                eval_interval(&t, ctx, b, None).may_be_inside()
            };
            let inside = if whole {
                crate::once::get_or_compute(range, || full(&t, bx)).0.may_be_inside()
            } else if n > 1 && parallel(&t) {
                slabs[..n].par_iter().any(read)
            } else {
                slabs[..n].iter().any(read)
            };
            if !inside {
                continue;
            }
        }
        let (r, ch) = crate::once::get_or_compute(range, || full(&t, bx));
        if r.none_inside() {
            continue;
        }
        if r.all_inside() || c.size == 1 {
            (lo, hi) = ink_core::v3::box_union((lo, hi), grid.cell_bounds(c));
        } else {
            let sub = t.narrowed(ch);
            pending.extend(c.children().into_iter().map(|child| {
                let b = grid.cell_box(child);
                let prepared =
                    scope.filter(|(_, waiting, limit)| parallel(&sub) && waiting.load(Relaxed) < *limit && grid.meets(child) && outside(b, lo, hi)).map(|(scope, waiting, _)| {
                        waiting.fetch_add(1, Relaxed);
                        let slot = Arc::new(OnceLock::new());
                        let (out, t) = (slot.clone(), sub.clone());
                        scope.spawn(move |_| {
                            if !limit.reached() {
                                crate::once::get_or_compute(&out, || full(&t, b));
                            }
                            waiting.fetch_sub(1, Relaxed);
                        });
                        slot
                    });
                (sub.clone(), child, prepared)
            }));
        }
    }
    (lo, hi)
}

pub(super) fn material_parts(tape: &Arc<Tape>) -> Vec<Arc<Tape>> {
    use ink_core::graph::BinOp;
    use ink_core::tape::Op;
    let is = |i: usize, o: BinOp| matches!(tape.ssa[i].op, Op::Bin(x) if x == o);
    let i = value_of(tape, tape.len() - 1);
    let sets: Vec<Vec<usize>> = if is(i, BinOp::Min) {
        members(tape, i, BinOp::Min).into_iter().map(|m| vec![m]).collect()
    } else if is(i, BinOp::Max) {
        let ms = members(tape, i, BinOp::Max);
        let Some(&u) = ms.iter().rev().find(|&&m| is(m, BinOp::Min)) else { return vec![tape.clone()] };
        let rest: Vec<usize> = ms.iter().copied().filter(|&m| m != u).collect();
        members(tape, u, BinOp::Min).into_iter().map(|m| rest.iter().copied().chain([m]).collect()).collect()
    } else {
        return vec![tape.clone()];
    };
    let mut cones = Cones::new(tape);
    let read: usize = sets.iter().map(|s| cones.len(s)).sum();
    if sets.len() < 2 || read > 2 * tape.len() {
        return vec![tape.clone()];
    }
    sets.iter().map(|s| whole(tape, s)).collect()
}
