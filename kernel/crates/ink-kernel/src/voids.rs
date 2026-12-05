//! Enclosed voids counted by proof to an accuracy e: a void holding a closed ball of radius e in air is never
//! ruled out (the upper bound keeps it), and counts once a cube of half-side e in it is shown air. Never falsely 0.

use crate::octree::{Cell, Grid};
use crate::query::{Cover, Ended, box_samples};
use crate::search::{BATCH, Node, Outcome, Precision, Search, Smear, Test};
use ink_core::V3;
use ink_core::eval::{Ctx, eval_interval, eval_interval_grad, eval_interval_grad_every, eval_points};
use ink_core::graph::{BinOp, UnOp};
use ink_core::interval::{self, I, norm};
use ink_core::tape::{BOTH, Ins, Op, Tape};
use rayon::prelude::*;
use std::collections::HashMap;
use std::sync::Arc;

pub const MAX_CELLS: usize = 1_000_000;

#[derive(Clone, Copy, Debug, Default, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct Voids {
    pub at_least: usize,
    pub at_most: Option<usize>,
    pub at: Option<V3>,
    pub cells: usize,
    pub finest: f64,
    pub undecided: Option<(f64, f64)>,
    pub ended: Option<Ended>,
    pub accuracy: f64,
    pub thin: usize,
    pub thin_at: Option<V3>,
}

impl Voids {
    pub fn count(&self) -> Option<usize> {
        (self.at_most == Some(self.at_least)).then_some(self.at_least)
    }

    pub fn why_undecided(&self) -> Option<(String, String)> {
        if self.count().is_some() {
            return None;
        }
        let (a, b) = self.undecided.unwrap_or((self.finest, self.finest));
        let sides = if a == b { format!("{a} mm across") } else { format!("{a} to {b} mm across") };
        let stuck = "flush mouths whose pieces read no value in common there and are rounded apart (two formulas for one face, each in its own turned frame) stay undecided at any res: write the face once, or move them apart or overlap them";
        let thin = match self.accuracy > 0.0 {
            true => format!(", air no deeper than the accuracy ({} mm) that may lead out of a void, a void about as deep as it", self.accuracy),
            false => String::new(),
        };
        Some(match self.ended {
            Some(Ended::Limit) => (
                format!(
                    "voids in cells it could not decide ({sides}) when it stopped to stay within its budget of {MAX_CELLS} cells (or was forecast past it), before halving them to {} mm",
                    self.finest
                ),
                format!("a finer res will not help: count a smaller region, (max f (box ...)) round where it is undecided, or simplify the shape there; {stuck}"),
            ),
            Some(Ended::Stopped) => (
                format!("voids in cells it could not decide ({sides}) when the call's time limit passed, before halving them to {} mm", self.finest),
                "give the call more time, or count a smaller region".into(),
            ),
            _ => (
                format!("voids in cells at its finest ({sides}) it could not decide: a wall or gap thinner than them, a face flush with another{thin}"),
                format!("a finer (res r), under the thinnest wall or gap there; {stuck}"),
            ),
        })
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum Kind {
    Airless,
    Air,
    Slope(u8),
    Thin,
    Open,
}

struct Leaf {
    cell: Cell,
    kind: Kind,
    /// Its parent's, shared with its siblings: one per cell would hold gigabytes.
    tape: Arc<Tape>,
    thin: std::sync::OnceLock<bool>,
    faces: [std::sync::OnceLock<Face>; 6],
    terms: std::sync::OnceLock<Option<Vec<Term>>>,
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum Face {
    Airless,
    Air,
    May,
}

impl Leaf {
    fn new(cell: Cell, kind: Kind, tape: Arc<Tape>) -> Leaf {
        Leaf { cell, kind, tape, thin: std::sync::OnceLock::new(), faces: Default::default(), terms: std::sync::OnceLock::new() }
    }

    fn face(&self, k: usize, s: i64, ctx: &Ctx, grid: &Grid) -> Face {
        *self.faces[2 * k + (s > 0) as usize].get_or_init(|| {
            if self.kind == Kind::Air {
                return Face::Air;
            }
            let mut b = grid.cell_box(self.cell);
            b[k] = I::point(if s > 0 { b[k].hi } else { b[k].lo });
            let r = eval_interval(&self.tape, ctx, b, None);
            if r.all_inside() {
                Face::Airless
            } else if r.none_inside() || eval_interval(&self.tape, ctx, b.map(|x| I::point(x.mid())), None).none_inside() {
                Face::Air
            } else {
                Face::May
            }
        })
    }

    fn thin(&self, ask: &Ask, ctx: &Ctx, grid: &Grid) -> bool {
        *self.thin.get_or_init(|| self.kind == Kind::Thin || ask.thin(&self.tape, ctx, grid.cell_box(self.cell)))
    }

    fn terms(&self, ask: &Ask, ctx: &Ctx, grid: &Grid) -> Option<&[Term]> {
        self.terms.get_or_init(|| whole_terms(ask, ctx, grid.cell_box(self.cell))).as_deref()
    }
}

type State = (Arc<Tape>, bool);

#[derive(Clone, Copy, Debug, PartialEq)]
enum Lands {
    Group(usize),
    Groups(usize),
    None,
    Open,
    Thin,
}

impl Lands {
    fn through(self) -> Lands {
        match self {
            Lands::Thin => Lands::Open,
            l => l,
        }
    }

    fn join(self, other: Lands, sets: &mut Vec<Vec<usize>>) -> Lands {
        let cells = |l| match l {
            Lands::Group(a) => Some(vec![a]),
            Lands::Groups(s) => Some(sets[s].clone()),
            _ => None,
        };
        match (self, other) {
            (a, Lands::None) | (Lands::None, a) => a,
            (Lands::Group(a), Lands::Group(b)) if a == b => self,
            _ => {
                let (Some(mut a), Some(b)) = (cells(self), cells(other)) else { return Lands::Open };
                a.extend(b);
                a.sort_unstable();
                a.dedup();
                sets.push(a);
                Lands::Groups(sets.len() - 1)
            }
        }
    }
}

#[derive(Clone, Copy)]
enum Step {
    Lands(Lands),
    Go(usize),
}

/// A cell on the path is provisionally open, so an edge back to it leaves the air's destination unknown.
fn land(landed: &mut [Option<Lands>], sets: &mut Vec<Vec<usize>>, roots: impl IntoIterator<Item = usize>, step: impl Fn(usize, usize) -> Option<Step>) {
    let mut path = Vec::new();
    for root in roots {
        if landed[root].is_some() {
            continue;
        }
        path.push((root, 0, Lands::None));
        landed[root] = Some(Lands::Open);
        while let Some((i, edge, acc)) = path.last_mut() {
            let next = if *acc == Lands::Open { None } else { step(*i, *edge) };
            let to = match next {
                Some(Step::Lands(l)) => l,
                Some(Step::Go(j)) => match landed[j] {
                    Some(l) => l.through(),
                    None => {
                        landed[j] = Some(Lands::Open);
                        path.push((j, 0, Lands::None));
                        continue;
                    }
                },
                None => {
                    landed[*i] = Some(*acc);
                    let landed = *acc;
                    path.pop();
                    if let Some((_, edge, acc)) = path.last_mut() {
                        (*edge, *acc) = (*edge + 1, acc.join(landed, sets));
                    }
                    continue;
                }
            };
            (*edge, *acc) = (*edge + 1, acc.join(to, sets));
        }
    }
}

struct Ask {
    whole: Arc<Tape>,
    cover: Cover,
    simplified: std::sync::Mutex<(HashMap<Box<[u8]>, Simplified>, usize)>,
}

type Simplified = (Arc<Tape>, Option<Arc<[u32]>>);

const SIMPLIFIED_BYTES: usize = 32 << 20;

impl Ask {
    fn new(whole: &Arc<Tape>, e: f64) -> Ask {
        let all = [I::new(f64::NEG_INFINITY, f64::INFINITY); 3];
        let cover = Cover { tol: e, region: all, asked: all, sign: -1.0, read: [true; 3], still: [false; 3] };
        Ask { whole: whole.clone(), cover, simplified: Default::default() }
    }

    fn simplified(&self, choices: &[u8]) -> Simplified {
        if let Some(s) = self.simplified.lock().expect("simplified").0.get(choices) {
            return s.clone();
        }
        let sub = self.whole.simplify(choices);
        let ids: Option<Arc<[u32]>> = values_of(&self.whole, choices, &sub).map(Into::into);
        let s = (Arc::new(sub), ids);
        let mut kept = self.simplified.lock().expect("simplified");
        let bytes = choices.len() + s.0.bytes() + 4 * s.1.as_ref().map_or(0, |i| i.len());
        if kept.1 + bytes > SIMPLIFIED_BYTES {
            *kept = Default::default();
        }
        kept.1 += bytes;
        kept.0.insert(choices.into(), s.clone());
        s
    }

    fn thin(&self, t: &Tape, ctx: &Ctx, b: [I; 3]) -> bool {
        let side = b.map(|x| x.hi - x.lo);
        if !(self.cover.tol > 0.0) || norm(side) > 8.0 * self.cover.tol {
            return false;
        }
        let pts = box_samples(b, 4);
        let mut v = Vec::new();
        eval_points(t, ctx, &pts, &mut v);
        let wide = std::cell::OnceCell::new();
        let grown = || {
            wide.get_or_init(|| {
                let mut ch = vec![BOTH; self.whole.len()];
                eval_interval(&self.whole, ctx, self.cover.grown(b), Some(&mut ch));
                self.whole.simplify(&ch)
            })
        };
        self.cover.covered(t, &grown, &|r: I, _: &Ctx, _: [I; 3]| r.all_inside(), ctx, b, side, &pts, &v)
    }

    fn deep(&self, ctx: &Ctx, b: [I; 3]) -> bool {
        fn air(t: &Tape, ctx: &Ctx, b: [I; 3], depth: u32) -> bool {
            let r = eval_interval(t, ctx, b, None);
            if r.none_inside() {
                return true;
            }
            if depth == 0 || r.all_inside() {
                return false;
            }
            (0..8).all(|o: usize| air(t, ctx, std::array::from_fn(|k| if o >> k & 1 == 0 { I::new(b[k].lo, b[k].mid()) } else { I::new(b[k].mid(), b[k].hi) }), depth - 1))
        }
        let e = self.cover.tol;
        if b[0].hi - b[0].lo >= 2.0 * e {
            return true;
        }
        air(&self.whole, ctx, b.map(|x| I::new((x.mid() - e).next_down(), (x.mid() + e).next_up())), 3)
    }

    /// Capped at 64 accepted steps so climbing into an unbounded outside cannot spin. A guess: `deep_at` shows it.
    fn climb(&self, ctx: &Ctx, mut p: V3, mut step: f64) -> V3 {
        let mut v = ink_core::eval::eval_point(&self.whole, ctx, p);
        let least = step / 1024.0;
        let mut taken = 0usize;
        while step > least && taken < 64 {
            let g = eval_interval_grad(&self.whole, ctx, p.map(I::point)).d.map(|d| d.mid());
            let len = norm(g);
            if !(len > 0.0 && len.is_finite()) {
                break;
            }
            let q: V3 = std::array::from_fn(|k| p[k] + step * g[k] / len);
            let w = ink_core::eval::eval_point(&self.whole, ctx, q);
            if w > v && w.is_finite() {
                (p, v) = (q, w);
                taken += 1;
            } else {
                step *= 0.5;
            }
        }
        p
    }

    fn deep_at(&self, ctx: &Ctx, p: V3) -> bool {
        self.deep(ctx, p.map(I::point))
    }
}

pub fn voids(tape: &Arc<Tape>, ctx: &Ctx, lo: V3, hi: V3, h: f64, e: f64) -> Voids {
    let h = 2f64.powi(h.log2().floor() as i32);
    let ask = Ask::new(tape, e);
    // A cell's pad: the root's faces lie outside lo..hi, in air.
    let origin = lo.map(|x| ((x - h) / h).floor() * h);
    let n = (0..3).map(|k| ((hi[k] + h - origin[k]) / h).ceil() as u64).max().unwrap_or(1).max(1);
    let root = Cell { i: [0; 3], size: n.next_power_of_two() as i64 };
    let grid = Grid::new(origin, h);
    let ctx = Arc::new(ctx.clone());
    let first = Node { b: grid.cell_box(root), ctx: ctx.clone(), state: (tape.clone(), true) };
    let (test, leaf) = sort(&first, &grid, &ask);
    let mut leaves: Vec<Leaf> = leaf.into_iter().collect();
    let (mut pass, mut tested) = (vec![(first, test)], 1);
    loop {
        let (more, used, ended) = search(pass, &grid, &ask, h, MAX_CELLS.saturating_sub(tested));
        leaves.extend(more);
        tested += used;
        let (found, halve, settles) = count(&ask, &ctx, &grid, root, &leaves);
        if halve.is_empty() || ended.is_some() || tested >= MAX_CELLS {
            let ended = ended.or((!halve.is_empty()).then_some(Ended::Limit));
            return Voids { cells: leaves.len(), finest: h, ended: ended.filter(|_| found.count().is_none()), accuracy: e, ..found };
        }
        let mut keep = vec![true; leaves.len()];
        halve.iter().for_each(|&i| keep[i] = false);
        let smear = |c: Cell| Smear { space: [h * c.size as f64; 3], ..Default::default() };
        pass = halve
            .iter()
            .map(|&i| {
                let state = (leaves[i].tape.clone(), settles);
                (Node { b: grid.cell_box(leaves[i].cell), ctx: ctx.clone(), state: state.clone() }, Test::Open { bound: 0.0, smear: smear(leaves[i].cell), state })
            })
            .collect();
        let mut keep = keep.into_iter();
        leaves.retain(|_| keep.next().unwrap());
    }
}

fn search(roots: Vec<(Node<State>, Test<State, ()>)>, grid: &Grid, ask: &Ask, h: f64, limit: usize) -> (Vec<Leaf>, usize, Option<Ended>) {
    let mut s = Search::start(roots, Precision { finest: h, splits: 0, maps: true, closing: false });
    let mut leaves = Vec::new();
    let ended = loop {
        let mut sorted = Vec::new();
        let round = s.round_by(limit, BATCH, |nodes| {
            let tests: Vec<(Test<State, ()>, Option<Leaf>)> = nodes.par_iter().map(|n| sort(n, grid, ask)).collect();
            tests
                .into_iter()
                .map(|(t, l)| {
                    sorted.extend(l);
                    t
                })
                .collect()
        });
        leaves.extend(sorted);
        match round {
            Some(Outcome::Unknown(u)) if u.ended != Ended::Finest => break Some(u.ended),
            Some(_) => break None,
            None if 8 * s.tested() >= limit && s.forecast() > limit as f64 => break Some(Ended::Limit),
            None => {}
        }
    };
    leaves.extend(s.left().map(|n| Leaf::new(cell_of(grid, n.b), Kind::Open, n.state.0.clone())));
    (leaves, s.tested(), ended)
}

fn cell_of(grid: &Grid, b: [I; 3]) -> Cell {
    Cell { i: std::array::from_fn(|k| ((b[k].lo - grid.origin[k]) / grid.h).round() as i64), size: ((b[0].hi - b[0].lo) / grid.h).round() as i64 }
}

fn sort(n: &Node<State>, grid: &Grid, ask: &Ask) -> (Test<State, ()>, Option<Leaf>) {
    let ((tape, settles), b) = (&n.state, n.b);
    let leaf = |kind: Kind| (Test::Settled, Some(Leaf::new(cell_of(grid, b), kind, tape.clone())));
    let mut ch = vec![BOTH; tape.len()];
    let r = eval_interval(tape, &n.ctx, b, Some(&mut ch));
    if r.all_inside() {
        return leaf(Kind::Airless);
    }
    if r.none_inside() {
        return leaf(Kind::Air);
    }
    let sub = tape.narrowed(&ch);
    if let Some(k) = by_signs(&sub, &n.ctx, b) {
        return leaf(k);
    }
    if let Some(k) = slope(&sub, &n.ctx, b) {
        return leaf(k);
    }
    if *settles && ask.thin(&sub, &n.ctx, b) {
        return leaf(Kind::Thin);
    }
    let w = b[0].hi - b[0].lo;
    (Test::Open { bound: 0.0, smear: Smear { space: [w; 3], ..Default::default() }, state: (sub, *settles) }, None)
}

fn by_signs(tape: &Tape, ctx: &ink_core::eval::Ctx, b: [I; 3]) -> Option<Kind> {
    if ink_core::sign::holds_by_cuts(tape, ctx, b, &|r: I| r.all_inside()) {
        return Some(Kind::Airless);
    }
    ink_core::sign::holds_by_cuts(tape, ctx, b, &|r: I| r.none_inside()).then_some(Kind::Air)
}

fn slope(t: &Tape, ctx: &Ctx, b: [I; 3]) -> Option<Kind> {
    let flat = match rising(&eval_interval_grad(t, ctx, b)) {
        Some((d, true)) => return Some(Kind::Slope(d)),
        d => d.map(|d| d.0),
    };
    let every = eval_interval_grad_every(t, ctx, b);
    let (mut ways, mut rises) = (0u8, true);
    for (i, s) in terms_of(t, &every) {
        let Some((r, d)) = way(t, &every, i, s) else {
            return flat.map(Kind::Slope);
        };
        rises &= r.lo > 0.0;
        ways |= faces_of(d);
    }
    match flat {
        Some(d) if !rises || ways == 0 => Some(Kind::Slope(d)),
        _ => (ways != 0).then_some(Kind::Slope(ways)),
    }
}

fn terms_of(t: &Tape, every: &[ink_core::interval::G]) -> Vec<(usize, f64)> {
    let (mut out, mut stack) = (Vec::new(), vec![(t.ssa.len() - 1, 1.0)]);
    while let Some((i, s)) = stack.pop() {
        let ins = t.ssa[i];
        match ins.op {
            Op::Bin(BinOp::Max | BinOp::Emax) if s > 0.0 => stack.extend([(ins.a as usize, s), (ins.b as usize, s)]),
            Op::Bin(BinOp::Min) if s < 0.0 => stack.extend([(ins.a as usize, s), (ins.b as usize, s)]),
            Op::Un(UnOp::Neg) => stack.push((ins.a as usize, -s)),
            Op::Tag(_) => stack.push((ins.a as usize, s)),
            _ if (if s > 0.0 { every[i].v.hi < 0.0 } else { every[i].v.lo > 0.0 }) => {}
            _ => out.push((i, s)),
        }
    }
    out
}

fn way(t: &Tape, every: &[ink_core::interval::G], i: usize, s: f64) -> Option<(I, V3)> {
    let g = &every[i];
    let mid: V3 = std::array::from_fn(|k| s * 0.5 * (g.d[k].lo + g.d[k].hi));
    let len = norm(mid);
    let axes = (0..6).map(|w| std::array::from_fn(|k| if k == w / 2 { if w % 2 == 1 { 1.0 } else { -1.0 } } else { 0.0 }));
    let mut along: Vec<(I, V3)> = axes.chain((len.is_finite() && len > 0.0).then(|| mid.map(|x| x / len))).map(|d: V3| (falls(g, s, d), d)).filter(|x| x.0.lo >= 0.0).collect();
    let axis = |d: &V3| d.iter().filter(|&&x| x != 0.0).count() == 1;
    along.sort_by(|a, b| {
        axis(&b.1).cmp(&axis(&a.1)).then(b.0.lo.total_cmp(&a.0.lo)).then(b.0.hi.total_cmp(&a.0.hi)).then(b.1.iter().sum::<f64>().total_cmp(&a.1.iter().sum::<f64>()))
    });
    along.into_iter().find(|&(_, d)| keeps(t, every, i, s, d))
}

fn faces_of(d: V3) -> u8 {
    (0..3).filter(|&k| d[k] != 0.0).fold(0, |w, k| w | 1 << (2 * k + (d[k] > 0.0) as usize))
}

fn whole_terms(ask: &Ask, ctx: &Ctx, b: [I; 3]) -> Option<Vec<Term>> {
    let whole = &*ask.whole;
    let mut ch = vec![BOTH; whole.len()];
    eval_interval(whole, ctx, b, Some(&mut ch));
    let (sub, ids) = ask.simplified(&ch);
    let ids = ids?;
    let every = eval_interval_grad_every(&sub, ctx, b);
    let (mut out, mut stack) = (Vec::new(), vec![(sub.len() - 1, whole.len() - 1, 1.0)]);
    while let Some((k, w, s)) = stack.pop() {
        let (ins, of) = (sub.ssa[k], whole.ssa[ids[k] as usize]);
        match ins.op {
            Op::Bin(BinOp::Max | BinOp::Emax) if s > 0.0 => stack.extend([(ins.a as usize, of.a as usize, s), (ins.b as usize, of.b as usize, s)]),
            Op::Bin(BinOp::Min) if s < 0.0 => stack.extend([(ins.a as usize, of.a as usize, s), (ins.b as usize, of.b as usize, s)]),
            Op::Un(UnOp::Neg) => stack.push((ins.a as usize, of.a as usize, -s)),
            Op::Tag(_) => stack.push((ins.a as usize, of.a as usize, s)),
            _ if (if s > 0.0 { every[k].v.hi < 0.0 } else { every[k].v.lo > 0.0 }) => {}
            _ => out.push(Term { values: [w as u32, ids[k]], neg: s < 0.0, ways: faces_of(way(&sub, &every, k, s)?.1) }),
        }
    }
    Some(out)
}

fn values_of(whole: &Tape, choices: &[u8], sub: &Tape) -> Option<Vec<u32>> {
    let live = whole.live(choices);
    let ids: Vec<u32> = (0..whole.len()).filter(|&i| live[i] && whole.picked(choices, i) == i).map(|i| i as u32).take(sub.len()).collect();
    let same = |a: Op, b: Op| Tape::op_words(a) == Tape::op_words(b);
    let shown = ids.len() == sub.len()
        && whole.picked(choices, whole.len() - 1) == *ids.last()? as usize
        && sub.ssa.iter().zip(&ids).all(|(s, &w)| {
            let w = whole.ssa[w as usize];
            let ((sa, n), (wa, m)) = (s.args(), w.args());
            let raw = |x: &Ins| [x.a, x.b, x.c];
            same(s.op, w.op) && n == m && (0..n).all(|x| ids[sa[x] as usize] as usize == whole.picked(choices, wa[x] as usize)) && (n..3).all(|x| raw(s)[x] == raw(&w)[x])
        });
    shown.then_some(ids)
}

#[derive(Clone, Copy, Debug)]
struct Term {
    values: [u32; 2],
    neg: bool,
    ways: u8,
}

impl Term {
    fn is(&self, o: &Term) -> bool {
        self.neg == o.neg && self.values.iter().any(|v| o.values.contains(v))
    }
}

fn falls(g: &ink_core::interval::G, s: f64, d: V3) -> I {
    (0..3).fold(I::point(0.0), |acc, k| interval::bin(BinOp::Add, acc, interval::bin(BinOp::Mul, I::point(s * d[k]), g.d[k]).0).0)
}

fn keeps(t: &Tape, every: &[ink_core::interval::G], i: usize, s: f64, d: V3) -> bool {
    let mut stack = vec![(i, s)];
    while let Some((i, s)) = stack.pop() {
        let ins = t.ssa[i];
        match ins.op {
            Op::Bin(BinOp::Max | BinOp::Min | BinOp::Emax) => stack.extend([(ins.a as usize, s), (ins.b as usize, s)]),
            Op::Un(UnOp::Neg) => stack.push((ins.a as usize, -s)),
            Op::Tag(_) => stack.push((ins.a as usize, s)),
            _ => {
                let g = &every[i];
                let kept = if s > 0.0 { g.v.lo >= 0.0 } else { g.v.hi <= 0.0 };
                if kept {
                    continue;
                }
                if !(falls(g, s, d).lo >= 0.0) {
                    return false;
                }
            }
        }
    }
    true
}

/// Steepest first, then the one rising, so two cells flat along an axis do not lead into each other.
fn rising(g: &ink_core::interval::G) -> Option<(u8, bool)> {
    (0..3)
        .flat_map(|k| [(k, -1, -g.d[k].hi, -g.d[k].lo), (k, 1, g.d[k].lo, g.d[k].hi)])
        .filter(|s| s.2 >= 0.0)
        .max_by(|a, b| a.2.partial_cmp(&b.2).expect("not NaN").then(a.3.total_cmp(&b.3)).then(a.1.cmp(&b.1)))
        .map(|(k, s, lo, _)| (1 << (2 * k + (s > 0) as usize), lo > 0.0))
}

fn find(p: &mut [usize], mut x: usize) -> usize {
    while p[x] != x {
        p[x] = p[p[x]];
        x = p[x];
    }
    x
}

fn union(p: &mut [usize], a: usize, b: usize) {
    let (a, b) = (find(p, a), find(p, b));
    p[a] = b;
}

fn ways(n: usize, faces: &[(usize, usize, bool)], owner: &[Option<usize>], passes: &dyn Fn(usize) -> bool, from: &[usize]) -> Vec<usize> {
    let mut adj: Vec<Vec<usize>> = vec![Vec::new(); n];
    for &(i, j, _) in faces {
        adj[i].push(j);
        adj[j].push(i);
    }
    const NONE: usize = usize::MAX;
    let mut by: Vec<usize> = vec![NONE; n];
    let mut prev: Vec<usize> = vec![NONE; n];
    let mut queue = std::collections::VecDeque::new();
    for i in 0..n {
        if let Some(g) = owner[i].filter(|g| from.contains(g)) {
            by[i] = g;
            queue.push_back(i);
        }
    }
    let mut done: Vec<usize> = Vec::new();
    let mut out: Vec<usize> = Vec::new();
    fn back(mut i: usize, prev: &[usize], owner: &[Option<usize>], out: &mut Vec<usize>) {
        while i != usize::MAX && owner[i].is_none() {
            out.push(i);
            i = prev[i];
        }
    }
    while let Some(i) = queue.pop_front() {
        let g = by[i];
        if done.contains(&g) {
            continue;
        }
        for &j in &adj[i] {
            if done.contains(&g) {
                break;
            }
            match owner[j] {
                Some(o) if o != g => {
                    back(i, &prev, owner, &mut out);
                    done.push(g);
                }
                Some(_) => {}
                None if !passes(j) => {}
                None if by[j] == NONE => {
                    by[j] = g;
                    prev[j] = i;
                    queue.push_back(j);
                }
                None if by[j] != g => {
                    back(i, &prev, owner, &mut out);
                    back(j, &prev, owner, &mut out);
                    done.extend([g, by[j]]);
                }
                None => {}
            }
        }
    }
    out.sort_unstable();
    out.dedup();
    out
}

#[allow(clippy::too_many_arguments)]
fn bridges(
    ask: &Ask,
    ctx: &Ctx,
    grid: &Grid,
    leaves: &[Leaf],
    group: &mut [usize],
    sets: &[usize],
    at: &(dyn Fn([i64; 3]) -> Option<usize> + Sync),
    between: &[(usize, &[usize])],
    next: &[Option<Vec<usize>>],
) -> Vec<(usize, usize)> {
    let n = leaves.len();
    let outside = find(group, n);
    let root: Vec<usize> = (0..n).map(|i| if leaves[i].kind == Kind::Air { find(group, i) } else { usize::MAX }).collect();
    let mut of: HashMap<usize, (Vec<usize>, Vec<usize>)> = HashMap::new();
    let mut in_set = HashMap::from([(sets[n], Some(outside))]);
    for i in (0..n).filter(|&i| root[i] != usize::MAX) {
        if root[i] != outside {
            of.entry(root[i]).or_default().0.push(i);
        }
        let g = in_set.entry(sets[i]).or_insert(Some(root[i]));
        if *g != Some(root[i]) {
            *g = None;
        }
    }
    for &(i, landing) in between {
        let mut rs: Vec<usize> = landing.iter().map(|&a| find(group, a)).filter(|&r| r != outside).collect();
        rs.sort_unstable();
        rs.dedup();
        for r in rs {
            if let Some(e) = of.get_mut(&r) {
                e.1.push(i);
            }
        }
    }
    let mut of: Vec<(usize, (Vec<usize>, Vec<usize>))> = of.into_iter().filter(|(_, (cells, _))| in_set[&sets[cells[0]]].is_none()).collect();
    of.sort_unstable_by_key(|g| g.0);
    let around = |i: usize| -> Vec<usize> {
        let c = leaves[i].cell;
        let mut out: Vec<usize> = next[i].iter().flatten().copied().filter(|&j| j < n && root[j] != usize::MAX).collect();
        for m in [1i64, 2, 4, 8] {
            for o in 0..27 {
                let d: [i64; 3] = [o % 3 - 1, o / 3 % 3 - 1, o / 9 - 1];
                let p: [i64; 3] = std::array::from_fn(|k| c.i[k] + d[k] * m * c.size + c.size / 2);
                if let Some(j) = at(p).filter(|&j| root[j] != usize::MAX && !out.contains(&j)) {
                    out.push(j);
                }
            }
        }
        out
    };
    of.par_iter_mut()
        .filter_map(|(r, (cells, seams))| {
            cells.sort_by_key(|&i| (std::cmp::Reverse(leaves[i].cell.size), i));
            [&cells[..], &seams[..]].into_iter().find_map(|seeds| {
                let mut tries = 0;
                for &s in seeds.iter().take(BRIDGE_CELLS) {
                    let near = around(s);
                    let mine: Vec<usize> = if root[s] == *r { vec![s] } else { near.iter().copied().filter(|&j| root[j] == *r).take(4).collect() };
                    for &j in near.iter().filter(|&&j| root[j] != *r) {
                        for &i in mine.iter().filter(|&&i| sets[i] == sets[j]) {
                            if air_between(ask, ctx, centre(grid, leaves[i].cell), centre(grid, leaves[j].cell)) {
                                return Some((i, j));
                            }
                            tries += 1;
                            if tries == BRIDGE_TRIES {
                                return None;
                            }
                        }
                    }
                }
                None
            })
        })
        .collect()
}

const BRIDGE_CELLS: usize = 16;
const BRIDGE_TRIES: usize = 64;
const BRIDGE_PIECES: usize = 512;

/// Split at `simplest` floats, so the pieces each side of a face flush with another are each bounded by their side.
fn air_between(ask: &Ask, ctx: &Ctx, a: V3, b: V3) -> bool {
    let span = |p: V3, q: V3| std::array::from_fn(|k| I::new(p[k].min(q[k]), p[k].max(q[k])));
    let mut ch = vec![BOTH; ask.whole.len()];
    let r = eval_interval(&ask.whole, ctx, span(a, b), Some(&mut ch));
    if r.none_inside() {
        return true;
    }
    if r.all_inside() {
        return false;
    }
    let t = ask.whole.narrowed(&ch);
    let mut budget = BRIDGE_PIECES;
    let mut pieces = vec![(a, b)];
    while let Some((p, q)) = pieces.pop() {
        let bx = span(p, q);
        let r = eval_interval(&t, ctx, bx, None);
        if r.none_inside() {
            continue;
        }
        if r.all_inside() || budget == 0 {
            return false;
        }
        budget -= 1;
        let m: V3 = std::array::from_fn(|k| simplest(bx[k]));
        if m == p || m == q || !eval_interval(&t, ctx, m.map(I::point), None).none_inside() {
            return false;
        }
        pieces.extend([(p, m), (m, q)]);
    }
    true
}

/// Between two floats with others between them, it lies strictly between them.
fn simplest(x: I) -> f64 {
    let w = x.hi - x.lo;
    let (lo, hi) = (x.lo + 0.25 * w, x.hi - 0.25 * w);
    if !(hi > lo) {
        return if x.lo == x.hi { x.lo } else { x.mid() };
    }
    let step = 2f64.powi((hi - lo).log2().floor() as i32);
    let s = (lo / step).ceil() * step;
    if s >= lo && s <= hi { s } else { x.mid() }
}

fn centre(grid: &Grid, c: Cell) -> V3 {
    let (lo, hi) = grid.cell_bounds(c);
    std::array::from_fn(|k| 0.5 * (lo[k] + hi[k]))
}

const OUTSIDE: usize = usize::MAX;

/// Outward-rounded max_{p in c} min_{q in d} ||p - q||, scaled against overflow; below `tol`, a tol ball
/// of air about any p in c reaches d.
fn max_dist_to(c: [I; 3], d: [I; 3]) -> f64 {
    let a = std::array::from_fn(|k| {
        let lo_gap = if d[k].lo > c[k].lo { (d[k].lo - c[k].lo).next_up() } else { 0.0 };
        let hi_gap = if c[k].hi > d[k].hi { (c[k].hi - d[k].hi).next_up() } else { 0.0 };
        lo_gap.max(hi_gap)
    });
    norm(a)
}

#[allow(clippy::too_many_arguments)]
fn settle_by_reach(
    grid: &Grid,
    root: Cell,
    leaves: &[Leaf],
    lands: &[Lands],
    sets: &[Vec<usize>],
    group_root: &[usize],
    outside: usize,
    tol: f64,
    at: &(impl Fn([i64; 3]) -> Option<usize> + Sync),
    beyond: &(impl Fn(Cell, usize, i64) -> Option<Vec<usize>> + Sync),
) -> Vec<(usize, Vec<usize>)> {
    if !(tol > 0.0) {
        return Vec::new();
    }
    let root_hi = grid.pos([root.size; 3]);
    let is_safe = |j: usize| j == OUTSIDE || lands[j] == Lands::None || matches!(lands[j], Lands::Group(g) if group_root[g] == outside);
    let record_near = |l: Lands, near_groups: &mut Vec<usize>, near_set: &mut Option<usize>| match l {
        Lands::Group(g) => {
            let r = group_root[g];
            if !near_groups.contains(&r) {
                near_groups.push(r);
            }
        }
        Lands::Groups(s_idx) if near_groups.is_empty() && near_set.is_none() => *near_set = Some(s_idx),
        _ => {}
    };
    (0..leaves.len())
        .into_par_iter()
        .filter(|&i| lands[i] == Lands::Open && (grid.h * leaves[i].cell.size as f64) < 2.0 * tol)
        .filter_map(|i| {
            let c = leaves[i].cell;
            let bc = grid.cell_box(c);
            let mut near_groups: Vec<usize> = Vec::new();
            let mut near_set: Option<usize> = None;
            for k in 0..3 {
                let mut safe_lo: Option<f64> = None;
                let mut safe_hi: Option<f64> = None;
                for s in [-1i64, 1] {
                    if let Some(v) = beyond(c, k, s) {
                        if v.iter().all(|&j| is_safe(j)) {
                            if (bc[k].hi - bc[k].lo).next_up() < tol {
                                return Some((i, Vec::new()));
                            }
                            if s < 0 {
                                safe_lo = Some(bc[k].lo);
                            } else {
                                safe_hi = Some(bc[k].hi);
                            }
                            continue;
                        }
                        for &j in &v {
                            if j == OUTSIDE {
                                continue;
                            }
                            let bd = grid.cell_box(leaves[j].cell);
                            if max_dist_to(bc, bd) < tol {
                                if is_safe(j) {
                                    return Some((i, Vec::new()));
                                }
                                record_near(lands[j], &mut near_groups, &mut near_set);
                            }
                        }
                    }
                    let mut cur = c;
                    for _ in 0..64 {
                        let mut p = [c.i[0] + c.size / 2, c.i[1] + c.size / 2, c.i[2] + c.size / 2];
                        p[k] = if s > 0 { cur.i[k] + cur.size } else { cur.i[k] - 1 };
                        if p[k] < 0 || p[k] >= root.size {
                            let plane = if s > 0 { root_hi[k] } else { grid.origin[k] };
                            let span = if s > 0 { (plane - bc[k].lo).next_up() } else { (bc[k].hi - plane).next_up() };
                            if span < tol {
                                return Some((i, Vec::new()));
                            }
                            if s < 0 {
                                safe_lo = Some(plane);
                            } else {
                                safe_hi = Some(plane);
                            }
                            break;
                        }
                        let Some(j) = at(p) else { break };
                        let bd = grid.cell_box(leaves[j].cell);
                        let covers = (0..3).all(|a| a == k || (bd[a].lo <= bc[a].lo && bc[a].hi <= bd[a].hi));
                        let axis_dist = if s > 0 { (bd[k].lo - bc[k].lo).next_up() } else { (bc[k].hi - bd[k].hi).next_up() };
                        if is_safe(j) {
                            if covers {
                                if axis_dist < tol {
                                    return Some((i, Vec::new()));
                                }
                                if s < 0 {
                                    safe_lo = Some(bd[k].hi);
                                } else {
                                    safe_hi = Some(bd[k].lo);
                                }
                                break;
                            } else if max_dist_to(bc, bd) < tol {
                                return Some((i, Vec::new()));
                            }
                        } else if max_dist_to(bc, bd) < tol {
                            record_near(lands[j], &mut near_groups, &mut near_set);
                        }
                        if !(axis_dist < 2.0 * tol) {
                            break;
                        }
                        cur = leaves[j].cell;
                    }
                }
                if let (Some(lo), Some(hi)) = (safe_lo, safe_hi)
                    && ((hi - lo).next_up() * 0.5).next_up() < tol
                {
                    return Some((i, Vec::new()));
                }
            }
            if !near_groups.is_empty() {
                Some((i, near_groups))
            } else if let Some(s_idx) = near_set {
                let mut roots: Vec<usize> = sets[s_idx].iter().map(|&a| group_root[a]).filter(|&g| g != outside).collect();
                roots.sort_unstable();
                roots.dedup();
                Some((i, roots))
            } else {
                None
            }
        })
        .collect()
}

#[derive(Clone, Copy, Default)]
struct CellHash;

impl std::hash::BuildHasher for CellHash {
    type Hasher = CellHasher;
    fn build_hasher(&self) -> CellHasher {
        CellHasher(0)
    }
}

struct CellHasher(u64);

impl std::hash::Hasher for CellHasher {
    fn write(&mut self, bytes: &[u8]) {
        for w in bytes.chunks(8) {
            let mut b = [0u8; 8];
            b[..w.len()].copy_from_slice(w);
            self.write_u64(u64::from_le_bytes(b));
        }
    }

    fn write_u64(&mut self, x: u64) {
        self.0 = (self.0.rotate_left(5) ^ x).wrapping_mul(0x51_7c_c1_b7_27_22_0a_95);
    }

    fn write_usize(&mut self, x: usize) {
        self.write_u64(x as u64);
    }

    /// murmur3's finaliser, so the low bits a table slots by are not a cell's (a size's multiples).
    fn finish(&self) -> u64 {
        let mut h = self.0;
        h ^= h >> 33;
        h = h.wrapping_mul(0xff51_afd7_ed55_8ccd);
        h ^= h >> 33;
        h = h.wrapping_mul(0xc4ce_b9fe_1a85_ec53);
        h ^ h >> 33
    }
}

fn count(ask: &Ask, ctx: &Ctx, grid: &Grid, root: Cell, leaves: &[Leaf]) -> (Voids, Vec<usize>, bool) {
    let n = leaves.len();
    let mut index: HashMap<([i64; 3], i64), usize, CellHash> = HashMap::with_capacity_and_hasher(n, CellHash);
    index.extend(leaves.iter().enumerate().map(|(i, l)| ((l.cell.i, l.cell.size), i)));
    let at_least = |p: [i64; 3], from: i64| -> Option<usize> {
        if p.iter().any(|&x| x < 0 || x >= root.size) {
            return None;
        }
        let mut s = from;
        while s <= root.size {
            if let Some(&i) = index.get(&(p.map(|x| x.div_euclid(s) * s), s)) {
                return Some(i);
            }
            s *= 2;
        }
        None
    };
    let at = |p: [i64; 3]| at_least(p, 1);
    let across = |c: Cell, k: usize, s: i64| {
        let mut p = c.i;
        p[k] = if s > 0 { p[k] + c.size } else { p[k] - 1 };
        p
    };
    let beyond = |c: Cell, k: usize, s: i64| -> Option<Vec<usize>> {
        let p = across(c, k, s);
        if p.iter().any(|&x| x < 0 || x >= root.size) {
            return Some(vec![OUTSIDE]);
        }
        if let Some(i) = at_least(p, c.size) {
            return Some(vec![i]);
        }
        let (mut out, mut beside) = (Vec::new(), c);
        beside.i[k] += s * c.size;
        let mut cells = vec![beside];
        while let Some(c) = cells.pop() {
            if let Some(&i) = index.get(&(c.i, c.size)) {
                out.push(i);
                continue;
            }
            if c.size == 1 {
                return None;
            }
            let half = c.size / 2;
            for o in 0..8i64 {
                if (o >> k & 1) != (s < 0) as i64 {
                    continue;
                }
                cells.push(Cell { i: std::array::from_fn(|a| c.i[a] + half * (o >> a & 1)), size: half });
            }
        }
        Some(out)
    };
    let through = |c: Cell, ways: u8| -> Option<Vec<usize>> {
        let mut out = Vec::new();
        for w in (0..6).filter(|w| ways >> w & 1 == 1) {
            out.extend(beyond(c, w / 2, if w % 2 == 1 { 1 } else { -1 })?);
        }
        out.sort_unstable();
        out.dedup();
        Some(out)
    };
    let next: Vec<Option<Vec<usize>>> = leaves.par_iter().map(|l| if let Kind::Slope(ways) = l.kind { through(l.cell, ways) } else { None }).collect();
    let mut lands: Vec<Option<Lands>> = leaves
        .iter()
        .zip(&next)
        .enumerate()
        .map(|(i, (l, next))| match l.kind {
            Kind::Air => Some(Lands::Group(i)),
            Kind::Airless => Some(Lands::None),
            Kind::Thin => Some(Lands::Thin),
            Kind::Open => Some(Lands::Open),
            Kind::Slope(_) => next.is_none().then_some(Lands::Open),
        })
        .collect();
    let mut sets = Vec::new();
    land(&mut lands, &mut sets, 0..n, |i, edge| {
        next[i].as_ref().expect("unresolved slope").get(edge).map(|&j| if j == OUTSIDE { Step::Lands(Lands::Group(n)) } else { Step::Go(j) })
    });
    let again: Vec<usize> = (0..n).filter(|&i| lands[i] == Some(Lands::Open) && next[i].is_some()).collect();
    if !again.is_empty() {
        let terms: Vec<Option<&[Term]>> = again.par_iter().map(|&i| leaves[i].terms(ask, ctx, grid)).collect();
        let mut slot = vec![u32::MAX; n];
        again.iter().enumerate().for_each(|(k, &i)| slot[i] = k as u32);
        let mut base = Vec::with_capacity(again.len() + 1);
        base.push(0);
        terms.iter().for_each(|t| base.push(base.last().unwrap() + 1 + t.map_or(0, |t| t.len())));
        let into = |j: usize, term: Option<&Term>| match j {
            OUTSIDE => Step::Lands(Lands::Group(n)),
            j if slot[j] == u32::MAX => Step::Lands(lands[j].expect("landed").through()),
            j => {
                let k = slot[j] as usize;
                Step::Go(base[k] + term.and_then(|t| terms[k]?.iter().position(|u| u.is(t))).map_or(0, |t| t + 1))
            }
        };
        let steps = |at: usize| -> Vec<Step> {
            let k = base.partition_point(|&b| b <= at) - 1;
            let (i, term) = (again[k], at - base[k]);
            match (term, terms[k]) {
                (0, Some(ts)) => (0..ts.len()).map(|t| Step::Go(base[k] + 1 + t)).collect(),
                (0, None) => next[i].as_ref().unwrap().iter().map(|&j| into(j, None)).collect(),
                (t, Some(ts)) => match through(leaves[i].cell, ts[t - 1].ways) {
                    Some(v) => v.into_iter().map(|j| into(j, Some(&ts[t - 1]))).collect(),
                    None => vec![Step::Lands(Lands::Open)],
                },
                (_, None) => unreachable!(),
            }
        };
        let all: Vec<Vec<Step>> = (0..*base.last().unwrap()).into_par_iter().map(steps).collect();
        let mut landed: Vec<Option<Lands>> = vec![None; all.len()];
        land(&mut landed, &mut sets, base[..again.len()].iter().copied(), |i, edge| all[i].get(edge).copied());
        for (k, &i) in again.iter().enumerate() {
            lands[i] = landed[base[k]];
        }
    }
    let mut lands: Vec<Lands> = lands
        .into_par_iter()
        .enumerate()
        .map(|(i, l)| match l.expect("every leaf resolved") {
            Lands::Open if leaves[i].thin(ask, ctx, grid) => Lands::Thin,
            l => l,
        })
        .collect();
    let carry: Vec<bool> = lands.iter().map(|&l| l != Lands::None).collect();
    let carries = |i: usize| carry[i];
    let faces: Vec<(usize, usize, bool)> = (0..n)
        .into_par_iter()
        .filter(|&i| carries(i))
        .flat_map_iter(|i| {
            let l = &leaves[i];
            (0..6).filter_map(move |w| {
                let (k, s) = (w / 2, if w % 2 == 1 { 1 } else { -1 });
                let j = at_least(across(l.cell, k, s), l.cell.size)?;
                let m = &leaves[j];
                if !carries(j) || (m.cell.size == l.cell.size && s < 0) {
                    return None;
                }
                match l.face(k, s, ctx, grid) {
                    Face::Airless => None,
                    face => Some((i, j, face == Face::Air || m.kind == Kind::Air)),
                }
            })
        })
        .collect();
    let mut group: Vec<usize> = (0..=n).collect();
    let mut joined: Vec<usize> = (0..=n).collect();
    let edge = |c: Cell| (0..3).any(|k| c.i[k] == 0 || c.i[k] + c.size == root.size);
    for (i, l) in leaves.iter().enumerate() {
        if edge(l.cell) && carries(i) {
            union(&mut joined, i, n);
        }
    }
    for &(i, j, _) in &faces {
        union(&mut joined, i, j);
    }
    let mut several: Vec<usize> = (0..n).filter(|&i| matches!(lands[i], Lands::Groups(_))).collect();
    for i in (0..n).filter(|&i| edge(leaves[i].cell)) {
        if let Lands::Group(g) = lands[i] {
            union(&mut group, g, n);
        }
    }
    let mut air: Vec<(usize, usize)> = Vec::new();
    for &(i, j, _) in faces.iter().filter(|f| f.2) {
        match (lands[i], lands[j]) {
            (Lands::Group(a), Lands::Group(b)) => union(&mut group, a, b),
            (Lands::Group(_) | Lands::Groups(_), Lands::Group(_) | Lands::Groups(_)) => air.push((i, j)),
            _ => {}
        }
    }
    let edges: Vec<usize> = several.iter().copied().filter(|&i| edge(leaves[i].cell)).collect();
    let mut bridged = false;
    loop {
        loop {
            for &i in &edges {
                if let Lands::Group(g) = lands[i] {
                    union(&mut group, g, n);
                }
            }
            for &(i, j) in &air {
                if let (Lands::Group(a), Lands::Group(b)) = (lands[i], lands[j]) {
                    union(&mut group, a, b);
                }
            }
            let before = several.len();
            several.retain(|&i| {
                let Lands::Groups(s) = lands[i] else { unreachable!() };
                let r = find(&mut group, sets[s][0]);
                let one = sets[s].iter().all(|&a| find(&mut group, a) == r);
                if one {
                    lands[i] = Lands::Group(r);
                }
                !one
            });
            if several.len() == before {
                break;
            }
        }
        if bridged {
            break;
        }
        bridged = true;
        let set_of: Vec<usize> = (0..=n).map(|i| find(&mut joined, i)).collect();
        let between: Vec<_> = several
            .iter()
            .map(|&i| match lands[i] {
                Lands::Groups(k) => (i, sets[k].as_slice()),
                _ => unreachable!(),
            })
            .collect();
        let joins = bridges(ask, ctx, grid, leaves, &mut group, &set_of, &at, &between, &next);
        if joins.is_empty() {
            break;
        }
        joins.into_iter().for_each(|(a, b)| union(&mut group, a, b));
    }
    let mut apart: Vec<usize> = several.clone();
    for &(i, j, _) in &faces {
        if let (Lands::Group(a), Lands::Group(b)) = (lands[i], lands[j])
            && find(&mut group, a) != find(&mut group, b)
        {
            apart.extend([i, j]);
        }
    }
    let outside = find(&mut group, n);
    let group_root: Vec<usize> = (0..=n).map(|i| find(&mut group, i)).collect();
    let beside = settle_by_reach(grid, root, leaves, &lands, &sets, &group_root, outside, ask.cover.tol, &at, &beyond);
    for (i, _) in &beside {
        lands[*i] = Lands::Thin;
    }
    let root_of: Vec<Option<usize>> = (0..n)
        .map(|i| match lands[i] {
            Lands::Group(a) => Some(group_root[a]).filter(|&g| g != outside),
            _ => None,
        })
        .collect();
    let mut wide = vec![false; n + 1];
    for (_, near) in &beside {
        for &g in near {
            if g != outside {
                wide[g] = true;
            }
        }
    }
    let mut members: HashMap<usize, Vec<usize>> = HashMap::new();
    for i in 0..n {
        if let Some(g) = root_of[i].filter(|&g| !wide[g]) {
            members.entry(g).or_default().push(i);
        }
    }
    for &i in &several {
        let Lands::Groups(s) = lands[i] else { unreachable!() };
        let mut roots: Vec<usize> = sets[s].iter().map(|&a| find(&mut group, a)).filter(|&g| g != outside && !wide[g]).collect();
        roots.sort_unstable();
        roots.dedup();
        roots.into_iter().for_each(|g| members.entry(g).or_default().push(i));
    }
    let mut members: Vec<(usize, Vec<usize>)> = members.into_iter().collect();
    members.par_iter_mut().for_each(|(_, m)| m.sort_by_key(|&i| (std::cmp::Reverse(leaves[i].cell.size), i)));
    let found: Vec<(usize, bool)> = members.par_iter().map(|(g, m)| (*g, m.iter().any(|&i| !leaves[i].thin(ask, ctx, grid)))).collect();
    found.iter().for_each(|&(g, w)| wide[g] |= w);
    let thin_groups: Vec<usize> = members.iter().filter(|(g, _)| !wide[*g]).flat_map(|(_, m)| m.iter().copied()).collect();
    let mut groups: Vec<usize> = root_of.iter().flatten().copied().filter(|&g| wide[g]).collect();
    groups.sort_unstable();
    groups.dedup();
    let sealed = find(&mut joined, n);
    let mut holding: HashMap<usize, Vec<usize>> = HashMap::new();
    for i in (0..n).filter(|&i| leaves[i].kind == Kind::Air) {
        let s = find(&mut joined, i);
        if s != sealed {
            holding.entry(s).or_default().push(i);
        }
    }
    let mut unshown: Vec<usize> = Vec::new();
    let mut at_least = 0;
    let mut sets: Vec<(usize, Vec<usize>)> = holding.into_iter().collect();
    sets.sort_unstable_by_key(|s| s.0);
    for (_, mut air) in sets {
        air.sort_by_key(|&i| (std::cmp::Reverse(leaves[i].cell.size), i));
        let climbed = || {
            let i = air[0];
            let p = ask.climb(ctx, centre(grid, leaves[i].cell), grid.h * leaves[i].cell.size as f64);
            let cube: [I; 3] = p.map(|x| I::new(x - ask.cover.tol, x + ask.cover.tol));
            air.iter().any(|&i| grid.cell_box(leaves[i].cell).iter().zip(cube).all(|(b, c)| b.lo <= c.hi && c.lo <= b.hi)) && ask.deep_at(ctx, p)
        };
        if ask.cover.tol == 0.0 || air.iter().take(8).any(|&i| ask.deep(ctx, grid.cell_box(leaves[i].cell))) || climbed() {
            at_least += 1;
        } else {
            unshown.extend(air);
        }
    }
    let open: Vec<usize> = (0..n).filter(|&i| lands[i] == Lands::Open).collect();
    let mut thin: Vec<usize> = (0..n).filter(|&i| lands[i] == Lands::Thin).chain(thin_groups).collect();
    thin.sort_unstable();
    thin.dedup();
    let at_most = open.is_empty().then_some(groups.len());
    let decided = at_most == Some(at_least);
    let mut halve: Vec<usize> = apart.iter().chain(&open).copied().filter(|&i| leaves[i].cell.size > 1).collect();
    let settles = !halve.is_empty() || decided || !open.is_empty();
    if !settles {
        let owner: Vec<Option<usize>> = (0..n)
            .map(|i| match lands[i] {
                _ if edge(leaves[i].cell) && carries(i) => Some(outside),
                Lands::Group(a) => Some(group_root[a]).filter(|&g| wide[g] || g == outside),
                _ => None,
            })
            .collect();
        let passes = |i: usize| owner[i].is_none() && carries(i);
        halve = ways(n, &faces, &owner, &passes, &groups).into_iter().filter(|&i| leaves[i].cell.size > 1).collect();
        if halve.is_empty() {
            halve = (0..n).filter(|&i| lands[i] == Lands::Thin && leaves[i].cell.size > 1).collect();
        }
    }
    halve.sort_unstable();
    halve.dedup();
    let void_at = (0..n).find(|&i| leaves[i].kind == Kind::Air && root_of[i].is_some_and(|g| wide[g])).map(|i| centre(grid, leaves[i].cell));
    let mut undecided = None;
    let mut stuck: Vec<usize> = Vec::new();
    if !decided {
        stuck = open.iter().chain(&apart).copied().collect();
        if stuck.is_empty() {
            stuck = thin.iter().chain(&unshown).copied().collect();
        }
        let side = |i: usize| grid.h * leaves[i].cell.size as f64;
        undecided = stuck.iter().map(|&i| side(i)).fold(None, |m: Option<(f64, f64)>, s| Some(m.map_or((s, s), |(a, b)| (a.min(s), b.max(s)))));
    }
    let at = stuck.first().map(|&i| centre(grid, leaves[i].cell)).or(void_at);
    let thin_at = thin.first().map(|&i| centre(grid, leaves[i].cell));
    let found = Voids { at_least, at_most, at, cells: n, finest: grid.h, undecided, ended: None, accuracy: ask.cover.tol, thin: thin.len(), thin_at };
    (found, halve, settles)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::test_fields::{B, at};
    use ink_core::graph::Var;

    fn bx(lo: V3, hi: V3) -> [I; 3] {
        std::array::from_fn(|k| I::new(lo[k], hi[k]))
    }

    #[test]
    fn a_simplified_fields_values_are_shown_the_wholes() {
        let mut b = B::new();
        let (x, y, z) = (b.v(Var::X), b.v(Var::Y), b.v(Var::Z));
        let one = b.c(1.0);
        let xy = b.bin(BinOp::Max, x, y);
        let a = b.bin(BinOp::Sub, xy, one);
        let nz = b.un(UnOp::Neg, z);
        let f = b.bin(BinOp::Max, a, nz);
        let whole = b.tape(f);
        let cell = bx([0.0, 2.0, -0.5], [1.0, 3.0, 0.5]);
        let mut ch = vec![BOTH; whole.len()];
        eval_interval(&whole, &at(0.0), cell, Some(&mut ch));
        let sub = whole.simplify(&ch);
        assert!(sub.len() < whole.len());
        let ids = values_of(&whole, &ch, &sub).expect("shown");
        let p = [[0.5, 2.5, 0.25], [0.1, 2.9, -0.4]];
        for (k, &w) in ids.iter().enumerate() {
            let (mut u, mut v) = (Vec::new(), Vec::new());
            eval_points(&sub.cone(k), &at(0.0), &p, &mut u);
            eval_points(&whole.cone(w as usize), &at(0.0), &p, &mut v);
            assert_eq!(u, v, "value {k} as the whole's {w}");
        }
        let mut changed = sub.clone();
        let c = changed.ssa.iter().position(|i| matches!(i.op, Op::Const(_))).unwrap();
        changed.ssa[c].op = Op::Const(2.0);
        assert!(values_of(&whole, &ch, &changed).is_none());
    }

    #[test]
    fn a_term_is_one_value_of_the_whole_in_each_cell() {
        let mut b = B::new();
        let (x, y, z) = (b.v(Var::X), b.v(Var::Y), b.v(Var::Z));
        let xy = b.bin(BinOp::Min, x, y);
        let nz = b.un(UnOp::Neg, z);
        let f = b.bin(BinOp::Max, xy, nz);
        let ask = Ask::new(&Arc::new(b.tape(f)), 0.0);
        let terms = |lo: V3, hi: V3| whole_terms(&ask, &at(0.0), bx(lo, hi)).expect("terms");
        let of = |t: &[Term]| *t.iter().find(|t| t.ways & 0b11 != 0 || t.ways & 0b1100 != 0).expect("the min's term");
        let (xs, ys, both) = (terms([-1.0, 1.0, -1.0], [0.0, 2.0, 1.0]), terms([1.0, -1.0, -1.0], [2.0, 0.0, 1.0]), terms([-1.0, -1.0, -1.0], [1.0, 1.0, 1.0]));
        let [a, c, m] = [&xs, &ys, &both].map(|t| of(t));
        assert!(a.is(&m) && c.is(&m) && a.is(&c));
        assert_ne!(a.values[1], c.values[1]);
        let z = *both.iter().find(|t| t.ways & 0b110000 != 0).expect("the slab's term");
        assert!(!z.is(&m));
    }

    #[test]
    fn max_dist_to_bounds_corner_distance_outward() {
        let up_dist = |a: [f64; 3]| -> f64 {
            let s0 = interval::mul_up(a[0], a[0]);
            let s1 = interval::mul_up(a[1], a[1]);
            let s2 = interval::mul_up(a[2], a[2]);
            interval::sqrt_up(interval::add_up(interval::add_up(s0, s1), s2))
        };
        let s = 0.03125;
        let c = bx([0.0, 0.0, 0.0], [s, s, s]);
        let d = bx([s, 0.0, 0.0], [2.0 * s, s, s]);
        let m = max_dist_to(c, d);
        assert!(m >= s && m < s * (1.0 + 1e-12), "{m}");
        let q = bx([s, 0.0, 0.0], [1.5 * s, 0.5 * s, 0.5 * s]);
        let exact_up = up_dist([s, 0.5 * s, 0.5 * s]);
        let mq = max_dist_to(c, q);
        assert!(mq >= exact_up && mq * mq >= 1.5 * s * s && mq < exact_up * (1.0 + 1e-12), "{mq} vs {exact_up}");
        let gap = 0.01;
        let far = bx([s + gap, 0.0, 0.0], [2.0 * s + gap, s, s]);
        let far_up = interval::sub_o(I::point(far[0].lo), I::point(c[0].lo)).hi;
        let mf = max_dist_to(c, far);
        assert!(mf >= far_up && mf < far_up * (1.0 + 1e-12), "{mf} vs {far_up}");
        let inner = bx([s, 0.1 * s, 0.0], [2.0 * s, 0.3 * s, s]);
        let inner_up = up_dist([interval::sub_o(I::point(inner[0].lo), I::point(c[0].lo)).hi, interval::sub_o(I::point(c[1].hi), I::point(inner[1].hi)).hi, 0.0]);
        let mi = max_dist_to(c, inner);
        assert!(mi >= inner_up && mi < inner_up * (1.0 + 1e-12), "{mi} vs {inner_up}");
        for scale in [2f64.powi(660), 2f64.powi(-660), 1e200, 1e-200] {
            let c_ext = bx([0.0, 0.0, 0.0], [3.0 * scale, 4.0 * scale, 12.0 * scale]);
            let d_ext = bx([3.0 * scale, 0.0, 0.0], [4.0 * scale, 0.0, 0.0]);
            let expected = 13.0 * scale;
            let got = max_dist_to(c_ext, d_ext);
            assert!(got.is_finite() && got >= expected && got < expected * (1.0 + 1e-12), "scale {scale:e}: {got:e} vs {expected:e}");
        }
    }

    #[test]
    fn settle_by_reach_checks_individual_face_neighbors_off_center_line() {
        let mut b = B::new();
        let x = b.v(Var::X);
        let tape = Arc::new(b.tape(x));
        let grid = Grid::new([0.0, 0.0, 0.0], 0.01);
        let root = Cell { i: [0, 0, 0], size: 16 };
        let target = Cell { i: [6, 6, 6], size: 2 };
        let off_center = Cell { i: [8, 6, 6], size: 1 };
        let others = [Cell { i: [8, 7, 6], size: 1 }, Cell { i: [8, 6, 7], size: 1 }, Cell { i: [8, 7, 7], size: 1 }];
        let pad = Cell { i: [0, 0, 0], size: 16 };
        let leaves = vec![
            Leaf::new(target, Kind::Open, tape.clone()),
            Leaf::new(off_center, Kind::Open, tape.clone()),
            Leaf::new(others[0], Kind::Open, tape.clone()),
            Leaf::new(others[1], Kind::Open, tape.clone()),
            Leaf::new(others[2], Kind::Open, tape.clone()),
            Leaf::new(pad, Kind::Open, tape),
        ];
        let at = |p: [i64; 3]| -> Option<usize> {
            for (idx, l) in leaves[..5].iter().enumerate() {
                if (0..3).all(|k| p[k] >= l.cell.i[k] && p[k] < l.cell.i[k] + l.cell.size) {
                    return Some(idx);
                }
            }
            (0..3).all(|k| p[k] >= 0 && p[k] < root.size).then_some(5)
        };
        let beyond =
            |c: Cell, k: usize, s: i64| -> Option<Vec<usize>> { if c.i == target.i && c.size == target.size && k == 0 && s == 1 { Some(vec![1, 2, 3, 4]) } else { Some(vec![5]) } };
        let outside = 6;
        let group_root: Vec<usize> = (0..=outside).collect();
        let tol = 0.05;
        let lands = vec![Lands::Open; leaves.len()];
        let for_target = |res: &[(usize, Vec<usize>)]| res.iter().find(|(i, _)| *i == 0).map(|(_, g)| g.clone());
        assert_eq!(for_target(&settle_by_reach(&grid, root, &leaves, &lands, &[], &group_root, outside, tol, &at, &beyond)), None);
        let mut lands_solid = lands.clone();
        lands_solid[1] = Lands::None;
        assert_eq!(for_target(&settle_by_reach(&grid, root, &leaves, &lands_solid, &[], &group_root, outside, tol, &at, &beyond)), Some(Vec::new()));
        let mut lands_out = lands.clone();
        lands_out[1] = Lands::Group(outside);
        assert_eq!(for_target(&settle_by_reach(&grid, root, &leaves, &lands_out, &[], &group_root, outside, tol, &at, &beyond)), Some(Vec::new()));
        let mut lands_grp = lands;
        lands_grp[1] = Lands::Group(3);
        assert_eq!(for_target(&settle_by_reach(&grid, root, &leaves, &lands_grp, &[], &group_root, outside, tol, &at, &beyond)), Some(vec![3]));
    }
}
