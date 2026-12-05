//! Inverse dynamics by Kane's method: f_k = sum Jv_k . m (a - g) + Jw_k . (I alpha + omega x I omega);
//! actuators supply B^T tau = f, split by least norm weighted by each one's span of limits.

mod bodies;
mod bounded;
mod build;
mod couplings;
mod drives;
mod inverse;
mod kinematics;
mod refusal;
mod sampling;
mod spin;

#[path = "../modes.rs"]
pub mod modes;

#[path = "../springs.rs"]
pub mod springs;

#[cfg(test)]
mod tests;

pub(crate) use self::bounded::Plan;
pub use self::build::riding;
pub(crate) use self::build::{carried, joint_axis};
pub(crate) use self::couplings::times_up;
pub use self::couplings::{Friction, Reach, Site, enters, losses, times, unfed_need};
pub use self::drives::shares;
pub(crate) use self::drives::{eigen, pinv};
pub use self::refusal::PointEffort;
pub(crate) use self::refusal::{arm, eased};
#[cfg(test)]
pub(crate) use self::sampling::CHOSEN;
pub use self::sampling::{OFF_LINE, REACTION_STEPS, STEPS, Serve};

use self::build::{path_frame, rides};
use self::drives::dot_n;
use self::kinematics::nums;
use self::sampling::{Chosen, Tracked};
use ink_core::eval::{Ctx, eval_point};
use ink_core::graph::{Graph, NodeId, Var};
use ink_core::interval::I;
use ink_core::tape::Tape;
use ink_core::v3::{cross, dot, norm};
use ink_lang::view::ModelView;
use ink_lang::{Doc, InkError};
use std::collections::{HashMap, HashSet};
use std::sync::{Arc, Mutex};

#[derive(Clone)]
pub(crate) enum Num {
    C(f64),
    T(Arc<Tape>),
    S(Arc<Tape>, Arc<Tape>),
}

impl Num {
    pub(crate) fn of(g: &Graph, n: NodeId) -> Num {
        match g.constant_value(n) {
            Some(c) => Num::C(c),
            None => Num::T(Arc::new(Tape::new(g, n))),
        }
    }

    fn timed(d: &mut Doc, n: NodeId) -> Num {
        if !d.solves_read(&[n]).iter().any(|&i| d.solves[i].on_t) {
            return Num::of(&d.g, n);
        }
        let r = d.derivative(n, Var::T);
        Num::S(Arc::new(Tape::new(&d.g, n)), Arc::new(Tape::new(&d.g, r)))
    }

    pub(crate) fn at(&self, ctx: &Ctx) -> f64 {
        match self {
            Num::C(c) => *c,
            Num::T(t) | Num::S(t, _) => eval_point(t, ctx, [0.0; 3]),
        }
    }

    fn at_points(&self, ctx: &Ctx, pts: &[[f64; 3]], out: &mut Vec<f64>) {
        match self {
            Num::C(c) => {
                out.clear();
                out.resize(pts.len(), *c);
            }
            Num::T(t) | Num::S(t, _) => ink_core::eval::eval_points(t, ctx, pts, out),
        }
    }

    fn over(&self, ctx: &Ctx) -> I {
        match self {
            Num::C(c) => I::point(*c),
            Num::T(t) => ink_core::eval::eval_interval(t, ctx, [I::point(0.0); 3], None),
            Num::S(..) => I::ENTIRE,
        }
    }
}

type M3 = [[f64; 3]; 3];
type V3 = [f64; 3];

fn mul(a: &M3, b: &M3) -> M3 {
    std::array::from_fn(|i| std::array::from_fn(|j| (0..3).map(|k| a[i][k] * b[k][j]).sum()))
}

fn tr(a: &M3) -> M3 {
    std::array::from_fn(|i| std::array::from_fn(|j| a[j][i]))
}

fn mv(a: &M3, v: &V3) -> V3 {
    std::array::from_fn(|i| (0..3).map(|k| a[i][k] * v[k]).sum())
}

fn vee(w: &M3) -> V3 {
    [0.5 * (w[2][1] - w[1][2]), 0.5 * (w[0][2] - w[2][0]), 0.5 * (w[1][0] - w[0][1])]
}

fn rot(e: &[f64]) -> M3 {
    [[e[0], e[1], e[2]], [e[3], e[4], e[5]], [e[6], e[7], e[8]]]
}

fn split(e: &[f64]) -> (M3, V3) {
    (rot(e), [e[9], e[10], e[11]])
}

fn joint_partial(r: &M3, p: &[f64], axis: V3, origin: V3, turn: bool) -> (M3, V3) {
    if turn {
        let [x, y, z] = axis;
        let w = [[0.0, -z, y], [z, 0.0, -x], [-y, x, 0.0]];
        let arm = std::array::from_fn(|k| p[k] - origin[k]);
        (mul(&w, r), mv(&w, &arm))
    } else {
        ([[0.0; 3]; 3], axis)
    }
}

struct Placement {
    r: [Num; 9],
    dr: [Num; 9],
    p: [Num; 3],
    dp: [Num; 3],
    dt2: [Num; 12],
    dq: Vec<(usize, [Num; 12])>,
}

struct Body {
    label: String,
    mass: f64,
    /// mm, body frame.
    center: V3,
    /// g mm^2 about the centre of mass, body frame.
    inertia: M3,
    at: Placement,
    spin: Option<(usize, (V3, V3))>,
    rest: Option<(Arc<Turn>, M3, V3)>,
    unknown: [f64; 2],
    measure: Vec<(f64, V3, M3)>,
    of: Vec<usize>,
    apart: bool,
    released: Vec<usize>,
}

struct Applied {
    force: [Num; 3],
    torque: [Num; 3],
    at: [Num; 3],
    on: [Num; 12],
    dq: Vec<(usize, [Num; 12])>,
    of: Vec<usize>,
    apart: bool,
    path: String,
    released: Vec<usize>,
    rest: Option<Arc<Turn>>,
}

struct Coupled {
    name: String,
    lines: Vec<([Num; 3], [Num; 3], Num, Num)>,
    first: usize,
    pretension: Num,
    held: bool,
    efficiency: Option<(Num, Num)>,
    side: Vec<i8>,
    carries: Vec<[bool; 2]>,
    ends: [End; 2],
}

impl Coupled {
    fn line_range(&self) -> std::ops::Range<usize> {
        self.first..self.first + self.lines.len()
    }

    fn moves(&self, coords: &[usize]) -> bool {
        self.ends.iter().flat_map(End::chain).any(|i| i.along.iter().any(|(k, _)| coords.contains(k)))
    }

    pub(crate) fn unsound(&self, ctx: &Ctx) -> Option<String> {
        let (t0, eff) = (self.pretension.at(ctx), self.efficiency.as_ref().map(|(e, b)| (e.at(ctx), b.at(ctx))));
        if !(t0 >= 0.0 && t0.is_finite()) {
            return Some(format!("the pretension of {} is {t0}: it is a tension, at least 0 and finite", self.name));
        }
        let (e, b) = eff.filter(|&(e, b)| !(e > 0.0 && e <= 1.0 && b <= 1.0 && b.is_finite()))?;
        Some(format!("the efficiency of {} is {e} forward and {b} back: forward it is in (0, 1], back a finite number at most 1", self.name))
    }
}

struct End {
    path: String,
    on: [Num; 12],
    dq: Vec<(usize, [Num; 12])>,
    input: Option<Input>,
    carriers: Vec<Input>,
}

impl End {
    fn chain(&self) -> impl Iterator<Item = &Input> {
        self.input.iter().chain(&self.carriers)
    }
}

#[derive(Clone)]
struct Input {
    joint: String,
    frame: [Num; 12],
    axis: usize,
    turn: bool,
    rate: Num,
    along: Vec<(usize, Num)>,
}

struct Balancing {
    reaction: usize,
    axis: usize,
    turn: bool,
}

pub struct Reaction {
    pub path: String,
    frame: [Num; 12],
    pub carries: Vec<String>,
    pub without_mass: Vec<String>,
    pub unbounded: Vec<String>,
    pub leaves_out: Vec<String>,
    coords: Vec<usize>,
    pub moves_with: Vec<String>,
    pub moved_by_t: Vec<String>,
    pub belts: Vec<String>,
}

#[derive(Clone)]
pub struct Wrench {
    pub force: V3,
    pub moment: V3,
    pub frame: [f64; 12],
    noise: (f64, f64),
}

impl Wrench {
    pub(crate) fn of(force: V3, moment: V3, frame: [f64; 12]) -> Wrench {
        Wrench { force, moment, frame, noise: (0.0, 0.0) }
    }

    pub fn in_frame(&self, frame: &[f64]) -> (V3, V3) {
        let (r, o) = split(frame);
        let oxf = cross(o, self.force);
        let m: V3 = std::array::from_fn(|k| self.moment[k] - oxf[k]);
        (mv(&tr(&r), &self.force), mv(&tr(&r), &m))
    }

    pub fn local(&self) -> (V3, V3) {
        self.in_frame(&self.frame)
    }

    pub fn in_local(&self, local: &[f64; 12]) -> (V3, V3) {
        let ((rj, tj), (rl, tl)) = (split(&self.frame), split(local));
        let r = mul(&rj, &rl);
        let t = mv(&rj, &tl);
        let mut world = [0.0; 12];
        for i in 0..3 {
            world[3 * i..3 * i + 3].copy_from_slice(&r[i]);
            world[9 + i] = t[i] + tj[i];
        }
        self.in_frame(&world)
    }

    pub(crate) fn rounding(&self) -> (f64, f64) {
        self.noise
    }

    pub(crate) fn float(&self) -> (f64, f64) {
        (self.noise.0 / ROUNDING * FLOAT, self.noise.1 / ROUNDING * FLOAT)
    }
}

pub struct MadeRound {
    pub body: String,
    pub first: f64,
    pub second: f64,
}

#[derive(Clone, Debug)]
pub struct SpinCentre {
    pub body: String,
    pub within: f64,
    pub of: Vec<usize>,
}

struct Strip {
    label: String,
    mass: f64,
    err: f64,
    shift: Num,
    length: Num,
    closed: bool,
    total: Num,
    starts: Vec<Num>,
    lengths: Vec<Num>,
    sweeps: Vec<Option<Num>>,
    pieces: Vec<Point>,
    ends: Vec<[[Num; 3]; 2]>,
    on: Vec<Rides>,
    of: Vec<usize>,
    apart: bool,
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum Rides {
    Span(usize, usize),
    Wrap(usize, usize, usize),
}

struct Point {
    pos: [Num; 3],
    acc: [Num; 3],
    dq: Vec<(usize, [Num; 3])>,
}

pub struct Coordinate {
    pub name: String,
    q: Num,
    dq: Num,
    ddq: Num,
    dddq: Num,
    d4q: Num,
    moves: bool,
}

pub struct Actuator {
    pub path: String,
    pub turn: bool,
    along: Vec<Num>,
    rate: Num,
    lo: Num,
    hi: Num,
    coupled: Vec<usize>,
    pub leaves_out: Vec<String>,
    pub source: String,
    command: Option<Num>,
}

struct States {
    of: Vec<(usize, Option<(usize, usize)>)>,
    t0: usize,
}

pub struct PathStep {
    pub speed: Option<f64>,
    pub accel: Option<f64>,
    pub jerk: Option<f64>,
    pub rate: I,
    pub acc: I,
}

pub struct Speed {
    pub path: String,
    pub(crate) rate: Num,
    pub(crate) lo: Num,
    pub(crate) hi: Num,
}

struct Turn {
    link: String,
    axis: usize,
    frame: [Num; 12],
    dt: [Num; 12],
    dt2: [Num; 12],
    dq: Vec<(usize, [Num; 12])>,
    angle: Num,
    rate: Num,
    acc: Num,
    along: Vec<(usize, Num)>,
}

struct Group {
    turn: Arc<Turn>,
    members: Vec<(String, usize, M3, V3)>,
    effort: bool,
}

pub struct Model {
    /// m/s^2.
    pub gravity: [f64; 3],
    pub coords: Vec<Coordinate>,
    pub actuators: Vec<Actuator>,
    bodies: Vec<Body>,
    strips: Vec<Strip>,
    loads: Vec<Applied>,
    pub reactions: Vec<Reaction>,
    couplings: Vec<Coupled>,
    balances: Vec<Balancing>,
    pub unseparated: Vec<String>,
    trains: Vec<usize>,
    tracked: Vec<Tracked>,
    groups: Vec<Group>,
    pub reads: Vec<String>,
    pub reads_carried: Vec<String>,
    pub span: Option<(f64, f64)>,
    params: Vec<f64>,
    pub driven_by_nothing: Vec<String>,
    pub held_by_nothing: Vec<String>,
    pub unlinked: Vec<(String, Vec<String>)>,
    pub made_round: Vec<MadeRound>,
    pub spin_centres: Vec<SpinCentre>,
    pub deforming: Vec<(String, Option<f64>)>,
    pub carried: Vec<(String, f64)>,
    pub measured: usize,
    pub published: usize,
    pub spin_inertia: Vec<String>,
    pub res: (f64, f64),
    pub unsettled: Vec<String>,
    pub unsettled_carried: Vec<String>,
    pub massless: Vec<(String, String, Vec<usize>)>,
    sets: Vec<usize>,
    solves: Vec<usize>,
    follow: Option<Arc<ink_lang::Follow>>,
    states: Option<States>,
    roots: Mutex<HashMap<usize, Vec<f64>>>,
    pub simulated: Vec<(usize, [usize; 6])>,
    leaves: Vec<(String, Vec<usize>)>,
    pub speeds: Vec<Speed>,
    springs: Option<springs::Springs>,
    moments: Mutex<HashMap<(u64, Vec<bool>), Arc<Moment>>>,
    chosen: Mutex<HashMap<(u64, u64, Option<usize>, Option<(usize, u64)>), Arc<Chosen>>>,
    swept: Mutex<HashMap<(u64, u64), Option<Arc<bounded::Swept>>>>,
    reads_moment: bool,
    pub twin: Option<(ink_lang::Reload, String, Arc<std::sync::OnceLock<Option<Model>>>)>,
}

#[derive(Clone)]
pub struct Moment {
    pub t: f64,
    pub q: Vec<[f64; 3]>,
    pub f: Vec<f64>,
    pub unpowered: Vec<Option<f64>>,
    pub effort: Vec<f64>,
    pub rate: Vec<f64>,
    pub lo: Vec<f64>,
    pub hi: Vec<f64>,
    pub reflected: Vec<f64>,
    noise_f: Vec<f64>,
    noise: Vec<f64>,
    pm: Vec<Vec<f64>>,
    pub bound_f: Vec<f64>,
    pub bound: Vec<f64>,
    pub mass: Vec<f64>,
    pub mass_w: Vec<Vec<(V3, V3)>>,
    pub mass_t: Vec<f64>,
    pub loss_bound: Vec<f64>,
    uncovered: Vec<Vec<f64>>,
    pub bound_u: Vec<f64>,
    pub reactions: Vec<Wrench>,
    pub tensions: Vec<f64>,
    pub tension_noise: Vec<f64>,
    pub tension_scale: Vec<f64>,
    pub reach: Vec<couplings::Reach>,
    pub fixed: Vec<bool>,
    pub(super) tension_modes: usize,
    pub rounding_reach: couplings::Reach,
    pub frictions: Vec<Friction>,
    pub coupling: Option<String>,
    pub lossless: Vec<usize>,
    pub(crate) idle: Vec<(usize, Vec<(usize, f64)>, f64)>,
    pub f_ideal: Vec<f64>,
    pub apart: Vec<f64>,
    pub worst: Vec<f64>,
    pub bm: Vec<Vec<f64>>,
    pub sites: Vec<Site>,
    /// g mm^2 per unit^2: an effort is 1e-6 of it times the accelerations.
    pub gm: Vec<Vec<f64>>,
    /// A row whose inertia is within ROUNDING of its heft carries none (an idler's centre measured a hair off its axis).
    pub heft: Vec<f64>,
    pub command: Vec<Option<f64>>,
    pub fr: Vec<f64>,
    pub noise_r: Vec<f64>,
    pub springs: Option<Arc<springs::At>>,
    pub unsolved: Option<String>,
}

impl Moment {
    fn set_coordinate_band(&mut self, band: Vec<f64>) {
        self.bound = self.pm.iter().map(|p| p.iter().zip(&band).map(|(p, d)| times(p.abs(), *d)).sum()).collect();
        self.bound_u = self.uncovered.iter().map(|q| q.iter().zip(&band).map(|(q, d)| times(*q, *d)).sum()).collect();
        self.bound_f = band;
    }

    pub fn rounding(&self, k: usize) -> f64 {
        self.noise_f[k]
    }

    pub(super) fn fixed_margin_unresolved(&self, a: usize) -> bool {
        self.lo[a] == self.hi[a] && self.margin(a) < 0.0 && -self.margin(a) <= self.noise[a]
    }

    pub fn mass_reach(&self, r: usize, frame: &[f64; 12]) -> [f64; 6] {
        let (rot, o) = split(frame);
        let rt = tr(&rot);
        self.mass_w[r].iter().fold([0.0; 6], |mut out, (df, dm)| {
            // 0 times an unknown change is not 0.
            if !known_change(df, dm) {
                return [f64::INFINITY; 6];
            }
            let odf = cross(o, *df);
            let (f, m) = (mv(&rt, df), mv(&rt, &std::array::from_fn(|k| dm[k] - odf[k])));
            for k in 0..3 {
                out[k] += f[k].abs();
                out[3 + k] += m[k].abs();
            }
            out
        })
    }

    pub fn mass_reach_mapped(&self, r: usize, rows: &[[f64; 6]]) -> Vec<f64> {
        let o = [self.reactions[r].frame[9], self.reactions[r].frame[10], self.reactions[r].frame[11]];
        rows.iter()
            .map(|row| {
                self.mass_w[r]
                    .iter()
                    .map(|(df, dm)| {
                        if !known_change(df, dm) {
                            return f64::INFINITY;
                        }
                        let odf = cross(o, *df);
                        (0..3).map(|k| row[k] * df[k] + row[3 + k] * (dm[k] - odf[k])).sum::<f64>().abs()
                    })
                    .sum()
            })
            .collect()
    }

    pub fn tension_rounding(&self, l: usize) -> f64 {
        let get = |v: &[f64]| v.get(l).copied().unwrap_or(f64::INFINITY);
        ink_core::interval::sum_up([self.tension_solve_rounding(l), get(&self.tension_noise), get(&self.rounding_reach.t)].into_iter())
    }

    pub(crate) fn tension_solve_rounding(&self, l: usize) -> f64 {
        match (self.tensions.get(l), self.tension_scale.get(l)) {
            (Some(t), Some(s)) if t.is_finite() && s.is_finite() => couplings::times_up(ROUNDING, t.abs().max(*s)),
            _ => f64::INFINITY,
        }
    }

    /// NaN where either side is (f64::min would take the other).
    pub fn margin(&self, a: usize) -> f64 {
        let (above, below) = (self.effort[a] - self.lo[a], self.hi[a] - self.effort[a]);
        if above.is_nan() || below.is_nan() { f64::NAN } else { above.min(below) }
    }

    pub fn eased_margin(&self, a: usize, tol: f64) -> f64 {
        refusal::eased_margin(self.effort[a], self.lo[a], self.hi[a], tol)
    }
}

pub(crate) fn known_change(df: &V3, dm: &V3) -> bool {
    df.iter().chain(dm).all(|x| x.is_finite())
}

pub(crate) const ROUNDING: f64 = 1e-9;

/// f64's epsilon over the few thousand operations a reaction and a solve on it pass through.
pub(crate) const FLOAT: f64 = 4096.0 * f64::EPSILON;

pub const NO_MASS: &str = "give each a material or density in the file defining it, or the published mass of an assembly placing it, (attr mass M): \
    an effort rests on every moving body's inertia, so none is guessed";

impl Coordinate {
    pub fn moves(&self) -> bool {
        self.moves
    }
}

struct Sets(Vec<usize>);

impl Sets {
    fn find(&mut self, mut k: usize) -> usize {
        while self.0[k] != k {
            self.0[k] = self.0[self.0[k]];
            k = self.0[k];
        }
        k
    }

    fn join(&mut self, ks: &[usize]) {
        for w in ks.windows(2) {
            let (a, b) = (self.find(w[0]), self.find(w[1]));
            self.0[a] = b;
        }
    }
}
