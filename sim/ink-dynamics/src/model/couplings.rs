use super::inverse::size_of;
use super::{Input, Model, Moment, Num, ROUNDING, Rides, V3, Wrench, mul, mv, rot, split, tr, vee};
use ink_core::eval::Ctx;
use ink_core::interval::{add_up, sum_up};
use ink_core::v3::{add, cross, dot, norm, scale, sub};

#[derive(Clone, Debug)]
pub struct Site {
    pub held: f64,
    /// EPSILON-scaled roundoff of the summed products; `held` is off by at most HELD_ROUNDING of it.
    pub held_roundoff: f64,
    pub rate: f64,
    pub eff: f64,
    pub worst: f64,
    pub weights: Vec<f64>,
    pub gain: Vec<(usize, f64)>,
    pub total: f64,
    pub shared: bool,
    pub unfed: f64,
    pub stage: usize,
    pub(super) lin: Option<std::sync::Arc<Linear>>,
}

pub(super) struct Linear {
    pub(super) input: super::Input,
    pub(super) per_need: Vec<f64>,
    pub(super) lift0: f64,
    pub(super) lift1: Vec<f64>,
    pub(super) cancels: bool,
}

impl std::fmt::Debug for Linear {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Linear")
            .field("joint", &self.input.joint)
            .field("per_need", &self.per_need)
            .field("lift0", &self.lift0)
            .field("lift1", &self.lift1)
            .field("cancels", &self.cancels)
            .finish()
    }
}

/// Per unit change of one balance's need: each line's tension (N), each coordinate's effort, and each
/// reaction's force (N) and moment about its frame's origin (N mm).
#[derive(Clone, Debug, Default)]
pub struct Reach {
    pub t: Vec<f64>,
    pub f: Vec<f64>,
    pub r: Vec<(f64, f64)>,
}

struct Acts {
    joint: (bool, V3, V3),
    parts: Vec<PartActs>,
    all: Vec<(usize, usize)>,
    partner: Option<((usize, usize), Option<(bool, V3, V3)>)>,
}

type PartActs = (Vec<(usize, usize)>, Vec<(usize, f64)>, Option<V3>);

#[derive(Clone, Debug)]
pub struct Friction {
    on: Vec<(usize, usize)>,
    all: Vec<(usize, usize)>,
    pub force: V3,
    pub moment: V3,
    pub paired: bool,
}

/// Newton's third law: the least wrench on Q (its opposite on P) doing unit friction along P's joint and nothing
/// along Q's: a moment alone where one does, else a force through Q's axis. None for coaxial or collinear joints.
fn pair(p: (bool, V3, V3), q: Option<(bool, V3, V3)>, level: Option<V3>) -> Option<(V3, V3)> {
    let (pt, a, op) = p;
    let at = |u: V3, o: V3| -> V3 {
        match level {
            Some(l) => {
                let s = (0..3).map(|k| (l[k] - o[k]) * u[k]).sum::<f64>();
                std::array::from_fn(|k| o[k] + s * u[k])
            }
            None => o,
        }
    };
    // The least m in span(a, b) with m.a = -1, m.b = 0.
    let two = |a: V3, b: V3| -> Option<V3> {
        let c = dot(a, b);
        (1.0 - c * c > 1e-12).then(|| add(scale(a, -1.0 / (1.0 - c * c)), scale(b, c / (1.0 - c * c))))
    };
    match (pt, q) {
        (true, None) | (true, Some((false, _, _))) => Some(([0.0; 3], scale(a, -1.0))),
        (true, Some((true, b, oq))) => match two(a, b) {
            Some(m) => Some(([0.0; 3], m)),
            None => {
                let d = sub(oq, op);
                let across: V3 = add(d, scale(a, -dot(d, a)));
                let n2 = dot(across, across);
                if n2 <= 1e-18 * (1.0 + dot(d, d)) {
                    return None;
                }
                let f = scale(cross(a, across), -1.0 / n2);
                Some((f, cross(at(b, oq), f)))
            }
        },
        (false, None) => {
            let f = scale(a, -1.0);
            Some((f, cross(op, f)))
        }
        (false, Some((true, b, oq))) => {
            let f = scale(a, -1.0);
            Some((f, cross(at(b, oq), f)))
        }
        (false, Some((false, b, _))) => two(a, b).map(|f| (f, cross(op, f))),
    }
}

/// a * b, but 0 where either is 0: a zero factor annuls an infinite bound instead of giving NaN.
pub fn times(a: f64, b: f64) -> f64 {
    if a == 0.0 || b == 0.0 { 0.0 } else { a * b }
}

/// Nonnegative a * b rounded up; 0 where either is 0, NaN where either is NaN.
pub(crate) fn times_up(a: f64, b: f64) -> f64 {
    if a.is_nan() || b.is_nan() {
        return f64::NAN;
    }
    if a == 0.0 || b == 0.0 { 0.0 } else { ink_core::interval::mul_up(a, b) }
}

/// Measured: a belt pretensioned to 1e6..1e15 N (`counter`, every 0.05 s) was off by at most 0.23 of `held_roundoff`.
pub(super) const HELD_ROUNDING: f64 = 16.0;

/// Opposite signs of t and rate, read from the signs: their product can underflow to 0.
pub fn enters(t: f64, rate: f64) -> bool {
    (t < 0.0 && rate > 0.0) || (t > 0.0 && rate < 0.0)
}

pub(super) fn leaves(t: f64, rate: f64) -> bool {
    (t > 0.0 && rate > 0.0) || (t < 0.0 && rate < 0.0)
}

/// 1/E - 1 at the A end, 1 - EB at the B end, rounded up.
pub(super) fn stage_worst(e: f64, at_a: bool) -> f64 {
    use ink_core::interval::{I, div_o, sub_o};
    let one = I::point(1.0);
    if at_a { sub_o(div_o(one, I::point(e)), one).hi } else { sub_o(one, I::point(e)).hi }
}

pub(crate) fn compound(worst: impl IntoIterator<Item = f64>) -> f64 {
    use ink_core::interval::{I, add_o, mul_o};
    worst.into_iter().fold(1.0, |p, w| mul_o(I::point(p), add_o(I::point(1.0), I::point(w))).hi)
}

pub(super) fn compound_sites(sites: &[Site], includes: impl Fn(&Site) -> bool) -> f64 {
    compound(sites.chunk_by(|a, b| a.stage == b.stage).filter_map(|stage| stage.iter().filter(|s| includes(s)).map(|s| s.worst).reduce(f64::max)))
}

pub fn unfed_need(p: &[f64], apart: &[f64], sites: &[Site], friction: Option<&[f64]>) -> f64 {
    let unfed = |j: usize, s: &Site| match friction {
        Some(x) if s.shared => x[j],
        Some(_) => 0.0,
        None => s.unfed,
    };
    let fed: f64 = sites.iter().enumerate().filter(|(_, s)| s.shared).map(|(j, s)| (unfed(j, s) * p.iter().zip(&s.weights).map(|(p, w)| p * w).sum::<f64>()).abs()).sum();
    p.iter().zip(apart).map(|(p, a)| (p * a).abs()).sum::<f64>() + fed
}

/// Friction where power enters a site: F = (1 - e) T / (e - (1 - e) g), so T + g F passes e of what enters.
/// Linear once each site's power direction is fixed: solved again until the directions agree.
pub fn losses(sites: &[Site], held: &[f64]) -> Result<(Vec<f64>, Vec<f64>), String> {
    let n = sites.len();
    let own = |j: usize| sites[j].gain.iter().find(|g| g.0 == j).map_or(0.0, |g| g.1);
    let share = |j: usize| {
        let (e, g) = (sites[j].eff, own(j));
        let d = e - (1.0 - e) * g;
        // Self-locking with its lines set elsewhere: no gain settles it.
        if d <= 0.0 { 1.0 - e } else { (1.0 - e) / d }
    };
    let enters = |j: usize, t: f64| enters(t, sites[j].rate);
    let others = |j: usize, x: &[f64]| held[j] + sites[j].gain.iter().filter(|g| g.0 != j).map(|&(k, g)| g * x[k]).sum::<f64>();
    let mut x = vec![0.0; n];
    let mut tried: Vec<Vec<bool>> = Vec::new();
    loop {
        let total: Vec<f64> = (0..n).map(|j| others(j, &x)).collect();
        let on: Vec<bool> = total.iter().enumerate().map(|(j, &t)| enters(j, t)).collect();
        if tried.last() == Some(&on) {
            return Ok((x, total));
        }
        if tried.contains(&on) || tried.len() > 2 * n + 4 {
            return Err("the couplings' losses do not settle: which way power passes each coupling rests on the others' losses, and no way tried \
                        gives losses that pass it so"
                .into());
        }
        // x_j = share_j (held_j + sum g_jk x_k) where power enters j, else 0.
        let a: Vec<Vec<f64>> = (0..n)
            .map(|j| {
                let mut row = vec![0.0; n];
                row[j] = 1.0;
                if on[j] {
                    for &(k, g) in sites[j].gain.iter().filter(|g| g.0 != j) {
                        row[k] -= share(j) * g;
                    }
                }
                row
            })
            .collect();
        let b: Vec<f64> = (0..n).map(|j| if on[j] { share(j) * held[j] } else { 0.0 }).collect();
        match crate::simulate::linalg::Lu::of(a).map(|lu| lu.solve(&b)).filter(|x| x.iter().all(|v| v.is_finite())) {
            Some(next) => x = next,
            None => {
                return Err("the couplings' losses do not settle: couplings pass power round a loop, each one's loss charged on what the next passes back".into());
            }
        }
        tried.push(on);
    }
}

fn same_point(a: V3, b: V3) -> bool {
    norm(sub(a, b)) <= 1e-6 * (1.0 + norm(a))
}

fn on_span([p, q]: [V3; 2], [a, b]: [V3; 2]) -> bool {
    (same_point(p, a) && same_point(q, b)) || (same_point(p, b) && same_point(q, a))
}

fn on_wrap([p, q]: [V3; 2], at: V3) -> bool {
    same_point(p, at) || same_point(q, at)
}

pub(super) fn belt_pieces(pieces: &[[V3; 2]], arcs: &[bool], spans: &[(usize, usize, [V3; 2])]) -> Option<Vec<Rides>> {
    pieces
        .iter()
        .zip(arcs)
        .map(|(&piece, &arc)| {
            if arc {
                spans.iter().find_map(|&(c, l, e)| (0..2).find(|&k| on_wrap(piece, e[k])).map(|k| Rides::Wrap(c, l, k)))
            } else {
                spans.iter().find(|&&(_, _, ends)| on_span(piece, ends)).map(|&(c, l, _)| Rides::Span(c, l))
            }
        })
        .collect()
}

/// How far the shares |p| / P move where the pulls move by d in all: at most 2 d / P (infinite where P is 0).
pub(crate) fn shares_move(d: f64, total: f64) -> f64 {
    match d {
        0.0 => 0.0,
        _ if total > 0.0 => ink_core::interval::div_o(ink_core::interval::I::point(2.0 * d), ink_core::interval::I::point(total)).hi,
        _ => f64::INFINITY,
    }
}

/// x' W' - x W = (x' - x) W' + x sum (s'_i - s_i) (w_i - W), W = sum s_i w_i: bounded by dx most + |x| shares_move off.
pub(crate) fn shared_move(dx: f64, most: f64, x: f64, pull: f64, total: f64, off: f64) -> f64 {
    add_up(times_up(dx, most), times_up(times_up(x.abs(), shares_move(pull, total)), off))
}

/// The least fixed point of x = slope (held + |g| x), passed up from 0; infinite where not bounded.
pub(crate) fn passes_bound(slope: &[f64], held: &[f64], gain: &[Vec<(usize, f64)>]) -> Vec<f64> {
    let n = slope.len();
    let others = |j: usize| gain[j].iter().filter(move |g| g.0 != j);
    let pass_up = |y: &[f64]| -> Vec<f64> {
        (0..n)
            .map(|j| {
                if slope[j] == 0.0 {
                    return 0.0;
                }
                let s = others(j).fold(held[j].abs(), |s, &(k, g)| add_up(s, times_up(g.abs(), y[k])));
                times_up(slope[j], s)
            })
            .collect()
    };
    let mut x = vec![0.0; n];
    for _ in 0..n + 2 {
        let next = pass_up(&x);
        if next == x {
            return x;
        }
        x = next;
    }
    // No pass settles: solve x = b + M x and pad by e u (u = 1 + M u) past the solve's rounding. M >= 0, so a y
    // that one rounded-up pass keeps below itself bounds every pass from 0.
    let a: Vec<Vec<f64>> = (0..n)
        .map(|j| {
            let mut row = vec![0.0; n];
            row[j] = 1.0;
            others(j).for_each(|&(k, g)| row[k] -= times(slope[j], g.abs()));
            row
        })
        .collect();
    let b: Vec<f64> = (0..n).map(|j| times(slope[j], held[j].abs())).collect();
    if !a.iter().flatten().chain(&b).all(|v| v.is_finite()) {
        return vec![f64::INFINITY; n];
    }
    let Some(lu) = crate::simulate::linalg::Lu::of(a) else { return vec![f64::INFINITY; n] };
    let (x, u) = (lu.solve(&b), lu.solve(&vec![1.0; n]));
    if !x.iter().chain(&u).all(|v| v.is_finite()) {
        return vec![f64::INFINITY; n];
    }
    // The solve can leave an entry just below 0 (-5e-16); clamped, the check below still decides.
    let (x, u): (Vec<f64>, Vec<f64>) = (x.iter().map(|v| v.max(0.0)).collect(), u.iter().map(|v| v.max(0.0)).collect());
    let e = 1e-9 * x.iter().fold(f64::MIN_POSITIVE, |m, v| m.max(*v));
    let y: Vec<f64> = x.iter().zip(&u).map(|(x, u)| x * (1.0 + 1e-9) + e * u).collect();
    match pass_up(&y).iter().zip(&y).all(|(p, y)| p <= y) {
        true => y,
        false => vec![f64::INFINITY; n],
    }
}

impl Moment {
    pub(crate) fn may_pass(&self, reach: &Reach) -> Vec<usize> {
        let mut out: Vec<usize> = Vec::new();
        for (c, coef, room) in &self.idle {
            let moved: f64 = coef.iter().map(|&(l, x)| times(x.abs(), reach.t.get(l).copied().unwrap_or(f64::INFINITY))).sum();
            if !(moved <= *room) && !out.contains(c) && !self.lossless.contains(c) {
                out.push(*c);
            }
        }
        out
    }

    pub(crate) fn passing_within(self: std::sync::Arc<Self>, reach: &Reach) -> std::sync::Arc<Self> {
        let passing = self.may_pass(reach);
        if passing.is_empty() {
            return self;
        }
        let mut m = (*self).clone();
        m.lossless.extend(passing);
        std::sync::Arc::new(m)
    }
}

impl Model {
    pub(super) fn spread(&self, m: &Moment, deps: &[(usize, (f64, f64, f64))]) -> Reach {
        let (nl, nq, nr) = (m.tensions.len(), self.coords.len(), self.reactions.len());
        let mut out = Reach { t: vec![0.0; nl], f: vec![0.0; nq], r: vec![(0.0, 0.0); nr] };
        let ctx = Ctx::new(m.t, self.params.clone());
        for &(g, (force, moment, axial)) in deps {
            let turn = &self.groups[g].turn;
            let spin: V3 = std::array::from_fn(|k| turn.frame[3 * k + turn.axis].at(&ctx));
            let at: V3 = std::array::from_fn(|k| turn.frame[9 + k].at(&ctx));
            for (b, bal) in self.balances.iter().enumerate().filter(|(_, b)| self.carries(b.reaction, g)) {
                let w = &m.reactions[bal.reaction];
                let a: V3 = [w.frame[bal.axis], w.frame[3 + bal.axis], w.frame[6 + bal.axis]];
                let need = match bal.turn {
                    true => {
                        let arm = norm(cross(a, std::array::from_fn(|k| at[k] - w.frame[9 + k])));
                        times(dot(a, spin).abs(), axial) + times(norm(cross(a, spin)), moment) + times(arm, force)
                    }
                    false => force,
                };
                if need == 0.0 {
                    continue;
                }
                let Some(reach) = m.reach.get(b).filter(|_| need.is_finite()) else {
                    out.t.fill(f64::INFINITY);
                    out.f.fill(f64::INFINITY);
                    out.r.fill((f64::INFINITY, f64::INFINITY));
                    return out;
                };
                out.t.iter_mut().zip(&reach.t).for_each(|(x, y)| *x += times(need, *y));
                out.f.iter_mut().zip(&reach.f).for_each(|(x, y)| *x += times(need, *y));
                out.r.iter_mut().zip(&reach.r).for_each(|(x, y)| *x = (x.0 + times(need, y.0), x.1 + times(need, y.1)));
            }
        }
        out
    }

    fn pull_bands(&self, c: usize, m: &Moment, span: Option<(f64, f64)>) -> impl Iterator<Item = (f64, f64, f64)> {
        let spun = self.tension_band(c, m.t, span);
        self.couplings[c].line_range().zip(self.line_bands(m, c)).enumerate().map(move |(i, (l, band))| {
            let t = m.tensions.get(l).copied().unwrap_or(f64::NAN);
            let spin = spun.as_ref().map_or(0.0, |(w, centre)| {
                let x = centre.get(i).copied().unwrap_or(f64::NAN);
                let apart = if t >= x { add_up(t, -x) } else { add_up(x, -t) };
                add_up(w.get(i).copied().unwrap_or(f64::INFINITY), apart)
            });
            (t, band, spin)
        })
    }

    fn couplings_pulling<'a>(&'a self, on: &'a str) -> impl Iterator<Item = usize> + 'a {
        let within = move |end: &str| on == end || on.strip_prefix(end).is_some_and(|rest| rest.starts_with(['/', ' ']));
        self.couplings.iter().enumerate().filter_map(move |(c, cp)| cp.ends.iter().any(|e| within(&e.path)).then_some(c))
    }

    pub fn pull_band(&self, on: &str, m: &Moment, span: Option<(f64, f64)>) -> (f64, f64) {
        let (mut lo, mut hi) = (0.0f64, 0.0f64);
        for c in self.couplings_pulling(on) {
            for (t, band, spin) in self.pull_bands(c, m, span) {
                let b = add_up(band, spin);
                let (down, up) = (-add_up(-t, b), add_up(t, b));
                (lo, hi) = (lo.max(down), if up.is_nan() { f64::INFINITY } else { hi.max(up) });
            }
        }
        (lo, hi)
    }

    pub fn pull(&self, on: &str, m: &Moment) -> Option<Result<(f64, &str), String>> {
        let ours: Vec<usize> = self.couplings_pulling(on).collect();
        if ours.is_empty() {
            return None;
        }
        if let Some(why) = &m.coupling {
            return Some(Err(why.clone()));
        }
        let without: Vec<&str> = ours.iter().flat_map(|&c| self.blocks_coupling(c)).collect();
        if !without.is_empty() {
            return Some(Err(format!("these moving bodies its tension rests on have no mass: {}", self.massless_said(&without))));
        }
        let tightest = |c: usize| m.tensions[self.couplings[c].line_range()].iter().fold(0.0f64, |p, x| p.max(*x));
        let c = ours.into_iter().max_by(|&a, &b| tightest(a).total_cmp(&tightest(b))).expect("a coupling");
        Some(Ok((tightest(c), self.couplings[c].name.as_str())))
    }

    pub fn couplings(&self) -> Vec<(&str, std::ops::Range<usize>)> {
        self.couplings.iter().map(|c| (c.name.as_str(), c.line_range())).collect()
    }

    pub fn coupling_pull(&self, r: usize, m: &Moment) -> Option<V3> {
        let mut pull = [0.0; 3];
        if self.couplings.iter().all(|c| c.side[r] == 0) && !m.frictions.iter().any(|fr| self.bears(fr, r)) {
            return Some(pull);
        }
        if m.coupling.is_some() || m.tensions.is_empty() {
            return None;
        }
        let ctx = self.ctx(m.t).ok()?;
        for c in self.couplings.iter().filter(|c| c.side[r] != 0) {
            for (i, (_, u, _, _)) in c.lines.iter().enumerate() {
                let u = u.each_ref().map(|e| e.at(&ctx));
                let t = m.tensions[c.first + i] / norm(u);
                (0..3).for_each(|k| pull[k] += f64::from(c.side[r]) * t * u[k]);
            }
        }
        for fr in m.frictions.iter().filter(|fr| self.bears(fr, r)) {
            (0..3).for_each(|k| pull[k] += fr.force[k]);
        }
        Some(pull)
    }

    pub(super) fn bears(&self, fr: &Friction, r: usize) -> bool {
        let has = |&(c, e): &(usize, usize)| self.couplings[c].carries[r][e];
        fr.on.iter().all(has) && !fr.all.iter().all(has)
    }

    pub fn bears_unpaired(&self, r: usize) -> bool {
        self.couplings.iter().any(|c| {
            c.efficiency.is_some()
                && (0..2).any(|e| {
                    c.carries[r][e]
                        && self.couplings.iter().any(|d| !std::ptr::eq(c, d) && d.ends.iter().any(|x| x.path == c.ends[e].path))
                        && !self.couplings.iter().filter(|d| d.ends.iter().any(|x| x.path == c.ends[e].path)).all(|d| d.carries[r] == [true, true])
                })
        })
    }

    pub fn lossy(&self) -> bool {
        self.couplings.iter().any(|c| c.efficiency.is_some())
    }

    pub fn unknown_losses(&self, a: usize, m: &Moment) -> Vec<&str> {
        let act = &self.actuators[a];
        m.lossless.iter().map(|&c| &self.couplings[c]).filter(|c| c.moves(&act.coupled)).map(|c| c.name.as_str()).collect()
    }

    pub fn loss_leaves_out(&self, a: usize) -> bool {
        let act = &self.actuators[a];
        !self.unseparated.is_empty() && self.couplings.iter().any(|c| c.efficiency.is_some() && c.moves(&act.coupled))
    }

    pub fn coupled(&self, r: usize) -> bool {
        self.couplings.iter().any(|c| c.side[r] != 0)
    }

    pub fn coupling_of(&self, a: &str, b: &str) -> Option<std::ops::Range<usize>> {
        self.coupling_index(a, b).map(|c| self.couplings[c].line_range())
    }

    pub fn coupling_index(&self, a: &str, b: &str) -> Option<usize> {
        self.couplings.iter().position(|c| (c.ends[0].path == a && c.ends[1].path == b) || (c.ends[0].path == b && c.ends[1].path == a))
    }

    pub(crate) fn coupled_on(&self, path: &str, m: &Moment) -> Option<(V3, V3)> {
        if m.tensions.is_empty() {
            return None;
        }
        let ctx = self.ctx(m.t).ok()?;
        let (mut force, mut moment, mut any) = ([0.0; 3], [0.0; 3], false);
        for c in &self.couplings {
            let s = f64::from(i8::from(c.ends[1].path == path) - i8::from(c.ends[0].path == path));
            if s == 0.0 {
                continue;
            }
            any = true;
            for (i, (p, u, h, _)) in c.lines.iter().enumerate() {
                let (p, u) = (p.each_ref().map(|e| e.at(&ctx)), u.each_ref().map(|e| e.at(&ctx)));
                let t = m.tensions[c.first + i] / norm(u);
                let f = u.map(|x| s * t * x);
                let mo = cross(p, f);
                for k in 0..3 {
                    force[k] += f[k];
                    moment[k] += mo[k] + h.at(&ctx) * f[k];
                }
            }
        }
        for fr in m.frictions.iter().filter(|fr| fr.on.iter().all(|&(c, e)| self.couplings[c].ends[e].path == path)) {
            any = true;
            for k in 0..3 {
                force[k] += fr.force[k];
                moment[k] += fr.moment[k];
            }
        }
        any.then_some((force, moment))
    }

    pub(crate) fn coupled_band(&self, path: &str, m: &Moment, span: Option<(f64, f64)>) -> (f64, f64) {
        let bands = (0..self.couplings.len()).filter(|&c| self.couplings[c].ends.iter().any(|e| e.path == path)).flat_map(|c| self.pull_bands(c, m, span));
        let (rounding, spun) = bands.fold((0.0, 0.0), |(rounding, spun), (_, band, spin)| (add_up(rounding, band), add_up(spun, spin)));
        let pulled = m.frictions.iter().any(|fr| fr.on.iter().all(|&(c, e)| self.couplings[c].ends[e].path == path) && fr.force != [0.0; 3]);
        if pulled && (rounding != 0.0 || spun != 0.0) {
            return (f64::INFINITY, f64::INFINITY);
        }
        let bound = |x: f64| if x.is_nan() { f64::INFINITY } else { x };
        (bound(rounding), bound(spun))
    }

    pub(super) fn belts_off(&self, ctx: &Ctx) -> Option<String> {
        for s in self.strips.iter().filter(|s| !s.on.is_empty()) {
            for (i, rides) in s.on.iter().enumerate() {
                let piece = s.ends[i].each_ref().map(|p| p.each_ref().map(|n| n.at(ctx)));
                let (c, l) = match *rides {
                    Rides::Span(c, l) | Rides::Wrap(c, l, _) => (c, l),
                };
                let cp = &self.couplings[c];
                let (q, u, _, len) = &cp.lines[l];
                let (q, u, len) = (q.each_ref().map(|n| n.at(ctx)), u.each_ref().map(|n| n.at(ctx)), len.at(ctx));
                let n = norm(u);
                let e: [V3; 2] = [std::array::from_fn(|k| q[k] + u[k] / n * len), q];
                let on = match *rides {
                    Rides::Span(..) => on_span(piece, e),
                    Rides::Wrap(_, _, k) => on_wrap(piece, e[k]),
                };
                if !on {
                    return Some(format!(
                        "piece {} of the carried belt {} lies off {} here, which it lies on where the model is built: its material's push on the parts \
                         is not separated",
                        i + 1,
                        s.label,
                        cp.name
                    ));
                }
            }
        }
        None
    }

    pub fn coupling_ends(&self) -> Vec<[&str; 2]> {
        self.couplings.iter().map(|c| [c.ends[0].path.as_str(), c.ends[1].path.as_str()]).collect()
    }

    /// Each line at t: its points nearest A's and B's origins, its unit direction (its tension pulls B), and its
    /// pitch h = lead / 2 pi (mm).
    pub fn lines_at(&self, t: f64) -> Result<Vec<([V3; 2], V3, f64)>, String> {
        let ctx = self.ctx(t)?;
        let mut out = vec![];
        for c in &self.couplings {
            let o: [V3; 2] = std::array::from_fn(|e| std::array::from_fn(|k| c.ends[e].on[9 + k].at(&ctx)));
            for (p, u, h, _) in &c.lines {
                let (p, u) = (p.each_ref().map(|e| e.at(&ctx)), u.each_ref().map(|e| e.at(&ctx)));
                let u = u.map(|x| x / norm(u));
                let nearest = |o: V3| -> V3 {
                    let s: f64 = (0..3).map(|k| (o[k] - p[k]) * u[k]).sum();
                    std::array::from_fn(|k| p[k] + s * u[k])
                };
                out.push(([nearest(o[0]), nearest(o[1])], u, h.at(&ctx)));
            }
        }
        Ok(out)
    }

    #[cfg(test)]
    pub(crate) fn without_losses(&mut self) {
        for c in &mut self.couplings {
            c.efficiency = Some((Num::C(1.0), Num::C(1.0)));
        }
        self.moments.lock().unwrap().clear();
        self.chosen.lock().unwrap().clear();
    }

    #[cfg(test)]
    pub(crate) fn friction_work(&self, m: &Moment) -> Vec<(f64, f64)> {
        let ctx = self.ctx(m.t).expect("a moment that solves");
        let vals = |n: &[Num]| -> Vec<f64> { n.iter().map(|e| e.at(&ctx)).collect() };
        let along = |fr: &Friction, k: usize| -> f64 {
            let end = &self.couplings[fr.on[0].0].ends[fr.on[0].1];
            let Some((_, d)) = end.dq.iter().find(|x| x.0 == k) else { return 0.0 };
            let ((r, o), (dr, dp)) = (split(&vals(&end.on)), split(&vals(d)));
            let w = mul(&dr, &tr(&r));
            let at_origin = mv(&w, &o.map(|x| -x));
            dot(fr.force, std::array::from_fn(|i| at_origin[i] + dp[i])) + dot(fr.moment, vee(&w))
        };
        (0..self.coords.len()).map(|k| (m.frictions.iter().map(|fr| along(fr, k)).sum(), m.f_ideal[k] - m.f[k])).collect()
    }

    #[cfg(test)]
    pub(crate) fn balancing(&self) -> Vec<(usize, bool)> {
        self.balances.iter().map(|b| (b.reaction, b.turn)).collect()
    }

    pub(super) fn loss_on_a_carrier(&self, c: usize) -> String {
        format!(
            "{} passes power between parts no one carrier's frame holds to one joint each (a part on each of two carriers, or on two its partner does not ride, or a fixed pulley belted to one on a \
             carriage, turning across the carriage's slide): its loss, on its parts' motion in their carrier's frame, is not found here",
            self.couplings[c].name
        )
    }

    pub fn gives_efficiency(&self, name: &str) -> bool {
        self.couplings.iter().any(|c| c.name == name && c.efficiency.is_some())
    }

    pub(super) fn idle_apart(&self, idle: &[(usize, Vec<(usize, f64)>, f64)], apart: &[&[f64]]) -> Vec<usize> {
        let loaded = |k: usize| apart.iter().any(|v| v.get(k).is_some_and(|x| !(*x == 0.0)));
        let mut out: Vec<usize> = Vec::new();
        for &(c, ..) in idle {
            let train = (0..self.couplings.len()).filter(|&d| self.trains[d] == self.trains[c]);
            let mut along = train.flat_map(|d| self.couplings[d].ends.iter().flat_map(|e| e.chain())).flat_map(|i| i.along.iter().map(|x| x.0));
            if !out.contains(&c) && along.any(loaded) {
                out.push(c);
            }
        }
        out
    }

    pub(super) fn reaches(&self, c: usize, r: usize) -> bool {
        self.couplings[c].carries[r].iter().any(|&x| x) && self.couplings.iter().zip(&self.trains).any(|(cp, &train)| train == self.trains[c] && cp.carries[r] != [true; 2])
    }

    #[allow(clippy::too_many_arguments)]
    pub(super) fn couple(
        &self,
        ctx: &Ctx,
        reactions: &mut [Wrench],
        f: &mut [f64],
        scale: &mut [f64],
        rounded: &mut [f64],
        mass_f: &mut [f64],
        frictions: &mut Vec<Friction>,
        tension_noise: &mut Vec<f64>,
        tension_scale: &mut Vec<f64>,
        changes: &mut Vec<Vec<(usize, V3, V3)>>,
        mass_t: &mut Vec<f64>,
        reach: &mut Vec<Reach>,
        rounding_reach: &mut Reach,
        fixed: &mut Vec<bool>,
        tension_modes: &mut usize,
        idle: &mut Vec<(usize, Vec<(usize, f64)>, f64)>,
        pushed: &mut Vec<usize>,
    ) -> (Vec<f64>, Option<String>, Vec<usize>, Vec<Site>) {
        if self.couplings.is_empty() {
            return (Vec::new(), None, Vec::new(), Vec::new());
        }
        let v3 = |n: &[Num; 3]| -> V3 { n.each_ref().map(|e| e.at(ctx)) };
        let vals = |n: &[Num]| -> Vec<f64> { n.iter().map(|e| e.at(ctx)).collect() };
        let lines: Vec<(V3, V3, f64, f64)> = self
            .couplings
            .iter()
            .flat_map(|c| &c.lines)
            .map(|(p, u, h, l)| {
                let u = v3(u);
                let n = norm(u);
                (v3(p), u.map(|x| x / n), h.at(ctx), l.at(ctx))
            })
            .collect();
        let along = |(p, u, h, _): &(V3, V3, f64, f64), o: V3, a: V3, turn: bool| {
            if turn { dot(cross(std::array::from_fn(|k| p[k] - o[k]), *u), a) + h * dot(*u, a) } else { dot(*u, a) }
        };
        let unit = |turn| if turn { std::f64::consts::PI / 180.0 } else { 1.0 };
        let frame_axes = |axis| [axis, 3 + axis, 6 + axis];
        let origin = |r: usize| [reactions[r].frame[9], reactions[r].frame[10], reactions[r].frame[11]];
        let joint = |inp: &Input| {
            let a = frame_axes(inp.axis).map(|k| inp.frame[k].at(ctx));
            let o = [9, 10, 11].map(|k| inp.frame[k].at(ctx));
            (inp.turn, a, o)
        };
        let rate = |inp: &Input| inp.rate.at(ctx) * unit(inp.turn);
        let balance_joints: Vec<_> = self.balances.iter().map(|b| (b.turn, frame_axes(b.axis).map(|k| reactions[b.reaction].frame[k]), origin(b.reaction))).collect();
        let along_joint = |(turn, a, o): (bool, V3, V3), force, moment| {
            if turn { dot(sub(moment, cross(o, force)), a) } else { dot(force, a) }
        };
        let line_wrench = |l: usize| {
            let (p, u, h, _) = lines[l];
            (u, add(cross(p, u), u.map(|x| h * x)))
        };
        let name = |l: usize| {
            let c = self.couplings.iter().rfind(|c| c.first <= l).unwrap();
            format!("line {} of {}", l - c.first + 1, c.name)
        };
        let mut why = None;
        for c in &self.couplings {
            if let Some(w) = c.unsound(ctx) {
                why = Some(w);
            }
        }
        // No line may do work along a coordinate: to 1e-3 of the terms each end's motion is made of (a catalog-rounded
        // radius is off by 1e-4, a crossed belt by its whole speed).
        for c in &self.couplings {
            let ends = c.ends.each_ref().map(|e| {
                let (r, o) = split(&vals(&e.on));
                let dq: Vec<_> = e.dq.iter().map(|(k, d)| (*k, split(&vals(d)))).collect();
                (r, o, dq)
            });
            let mut coords: Vec<usize> = ends.iter().flat_map(|e| e.2.iter().map(|x| x.0)).collect();
            coords.sort_unstable();
            coords.dedup();
            for (i, l) in lines[c.line_range()].iter().enumerate() {
                let (p, u, h, _) = *l;
                for &k in &coords {
                    let moving = |e: usize| -> (V3, V3, f64) {
                        let (r, o, dq) = &ends[e];
                        let Some((_, (dr, dp))) = dq.iter().find(|x| x.0 == k) else { return ([0.0; 3], [0.0; 3], 0.0) };
                        let w = mul(dr, &tr(r));
                        let turn = mv(&w, &std::array::from_fn(|j| p[j] - o[j]));
                        let joints: f64 = c.ends[e]
                            .chain()
                            .filter_map(|inp| inp.along.iter().find(|x| x.0 == k).map(|(_, d)| (inp, d.at(ctx))))
                            .map(|(inp, d)| {
                                let (turn, a, o) = joint(inp);
                                match turn {
                                    true => (d * std::f64::consts::PI / 180.0).abs() * (norm(cross(a, sub(p, o))) + h.abs()),
                                    false => d.abs(),
                                }
                            })
                            .sum();
                        let vw = vee(&w);
                        (std::array::from_fn(|j| turn[j] + dp[j]), vw, (norm(turn) + norm(*dp) + h.abs() * norm(vw)).max(joints))
                    };
                    let ((va, wa, sa), (vb, wb, sb)) = (moving(0), moving(1));
                    let work = dot(u, std::array::from_fn(|j| vb[j] - va[j])) + h * dot(u, std::array::from_fn(|j| wb[j] - wa[j]));
                    let size = sa + sb;
                    if work.abs() > 1e-3 * size {
                        let moves = |e: usize| ends[e].2.iter().any(|x| x.0 == k);
                        let cause = if !(moves(0) && moves(1)) {
                            "only one of its two parts moves with that coordinate. A coupling's parts move together by one coordinate: write the driven \
                             part's motion as a function of the driver's (a nut on a screw turned by `angle`: (slide z (* (/ angle 360) lead))), not \
                             as a coordinate of its own passed in step"
                        } else {
                            "the coupling does not match the joints' motion (a crossed belt written as an open one, a ratio's, a turn's or a lead's sign)"
                        };
                        why = Some(format!(
                            "line {} of {} separates its parts at {work:.6} mm per unit of {}: {cause}, so it would do work the motion does not",
                            i + 1,
                            c.name,
                            self.coords[k].name
                        ));
                    }
                }
            }
        }
        let read_wrench = |joint: (bool, V3, V3), w: &Wrench| {
            let (turn, _, o) = joint;
            let need = along_joint(joint, w.force, w.moment);
            let noise = times_up(ROUNDING, if turn { add_up(w.noise.1, times_up(size_of(o), w.noise.0)) } else { w.noise.0 });
            (need, noise)
        };
        let eqs: Vec<_> = self
            .balances
            .iter()
            .zip(&balance_joints)
            .map(|(b, &joint)| {
                let (turn, a, o) = joint;
                let row = self.couplings.iter().flat_map(|c| lines[c.line_range()].iter().map(move |l| f64::from(c.side[b.reaction]) * along(l, o, a, turn))).collect();
                let (need, noise) = read_wrench(joint, &reactions[b.reaction]);
                crate::couple::Balance { joint: self.reactions[b.reaction].path.clone(), row, need, noise }
            })
            .collect();
        let noise_of =
            |eqs: &[crate::couple::Balance]| -> Vec<f64> { (0..lines.len()).map(|l| eqs.iter().filter(|q| q.row[l] != 0.0).map(|q| q.noise / q.row[l].abs()).sum()).collect() };
        *tension_noise = noise_of(&eqs);
        if let Some((b, refusal)) = self.balances.iter().find_map(|b| self.static_refusal(b.reaction).map(|why| (b, why))) {
            why = Some(format!("the balance of {} gives its couplings' tensions, and its reaction is not found: {}", self.reactions[b.reaction].path, refusal));
        }
        let read: Vec<crate::couple::Line> = self
            .couplings
            .iter()
            .flat_map(|c| {
                let t0 = c.pretension.at(ctx);
                lines[c.line_range()].iter().map(move |l| crate::couple::Line { t0, length: l.3, held: c.held })
            })
            .collect();
        if let Some(why) = why {
            return (Vec::new(), Some(why), Vec::new(), Vec::new());
        }
        let basis = crate::couple::Basis::of(&eqs, read.len());
        let (tensions, modes) = match crate::couple::tensions(&basis, &eqs, &read, &name) {
            Ok((t, modes, scale)) => {
                *tension_scale = scale;
                (t, modes)
            }
            Err(why) => return (Vec::new(), Some(why), Vec::new(), Vec::new()),
        };
        // Sources whose change on some balance is not finite are kept apart (inf_balances): 0 * inf would poison
        // tension_move with NaN.
        let mut inf_balances = vec![false; self.balances.len()];
        let (mass_moves, mass_needs) = {
            let dneeds: Vec<Vec<f64>> = changes
                .iter()
                .map(|ch| {
                    self.balances
                        .iter()
                        .zip(&balance_joints)
                        .map(|(b, &joint)| {
                            let mut sum = 0.0;
                            for (_, df, dm) in ch.iter().filter(|c| c.0 == b.reaction) {
                                if !df.iter().chain(dm).all(|x| x.is_finite()) {
                                    return f64::INFINITY;
                                }
                                sum += along_joint(joint, *df, *dm);
                            }
                            sum
                        })
                        .collect()
                })
                .collect();
            let mut finite_idx = Vec::with_capacity(dneeds.len());
            let mut finite_dneeds = Vec::with_capacity(dneeds.len());
            for (i, dn) in dneeds.into_iter().enumerate() {
                if dn.iter().all(|x| x.is_finite()) {
                    finite_idx.push(i);
                    finite_dneeds.push(dn);
                } else {
                    for (b, &v) in dn.iter().enumerate() {
                        if !v.is_finite() {
                            inf_balances[b] = true;
                        }
                    }
                }
            }
            let moves: Vec<_> = finite_dneeds.iter().map(|dn| crate::couple::tension_move(&basis, &read, dn)).collect();
            let needs: Vec<f64> = (0..self.balances.len()).map(|b| sum_up(finite_dneeds.iter().map(|dn| dn[b].abs()))).collect();
            *mass_t = vec![0.0; lines.len()];
            let mut lifted: Vec<Vec<(usize, V3, V3)>> = Vec::new();
            for (&i, (dx, lifts)) in finite_idx.iter().zip(&moves) {
                let ch = &mut changes[i];
                for c in &self.couplings {
                    for l in c.line_range() {
                        mass_t[l] = add_up(mass_t[l], dx[l].abs());
                        let (u, m) = line_wrench(l);
                        for r in (0..reactions.len()).filter(|&r| c.side[r] != 0) {
                            let s = f64::from(c.side[r]) * dx[l];
                            ch.push((r, u.map(|x| -s * x), m.map(|x| -s * x)));
                        }
                    }
                }
                for (lift, ls) in lifts.iter().filter(|x| x.0 > 0.0) {
                    let mut moved = Vec::new();
                    for &(l, c) in ls {
                        mass_t[l] = add_up(mass_t[l], times_up(*lift, c.abs()));
                        let owner = self.couplings.iter().find(|cp| cp.line_range().contains(&l)).expect("a line's coupling");
                        let (u, m) = line_wrench(l);
                        for r in (0..reactions.len()).filter(|&r| owner.side[r] != 0) {
                            let s = f64::from(owner.side[r]) * lift * c;
                            moved.push((r, u.map(|x| -s * x), m.map(|x| -s * x)));
                        }
                    }
                    lifted.push(moved);
                }
            }
            changes.extend(lifted);
            (moves, needs)
        };
        let lossless_mass_t = mass_t.clone();
        let owner: Vec<usize> = self.couplings.iter().enumerate().flat_map(|(i, c)| std::iter::repeat_n(i, c.lines.len())).collect();
        let mut sites: Vec<Site> = Vec::new();
        let mut reads: Vec<(Vec<(usize, f64)>, Option<usize>, usize, bool)> = Vec::new();
        let mut acts: Vec<Acts> = Vec::new();
        let mut written: Vec<Option<Input>> = Vec::new();
        let mut site = |inp: &Input, coef: Vec<(usize, f64)>, eff: f64, worst: f64, stage: usize, solo: bool, act: Acts, own: bool| {
            acts.push(act);
            written.push(own.then(|| inp.clone()));
            let unit = unit(inp.turn);
            let mut weights = vec![0.0; self.coords.len()];
            for (k, dk) in &inp.along {
                weights[*k] = unit * dk.at(ctx);
            }
            let held = coef.iter().map(|&(l, c)| c * tensions[l]).sum();
            let held_roundoff = f64::EPSILON * coef.len() as f64 * coef.iter().map(|&(l, c)| (c * tensions[l]).abs()).sum::<f64>();
            let balance = self.balances.iter().position(|b| self.reactions[b.reaction].path == inp.joint);
            reads.push((coef, balance, stage, solo));
            sites.push(Site { held, held_roundoff, rate: rate(inp), eff, worst, weights, gain: Vec::new(), total: held, shared: false, unfed: 0.0, stage, lin: None });
        };
        let moving = |cs: &[usize]| -> Vec<(&Input, Vec<(usize, usize)>)> {
            let mut out: Vec<(&Input, Vec<(usize, usize)>)> = Vec::new();
            for &c in cs {
                for e in 0..2 {
                    for inp in self.couplings[c].ends[e].chain() {
                        match out.iter_mut().find(|(i, _)| i.joint == inp.joint) {
                            Some((_, es)) => es.push((c, e)),
                            None => out.push((inp, vec![(c, e)])),
                        }
                    }
                }
            }
            out
        };
        let mut groups: Vec<((bool, usize), Vec<usize>)> = Vec::new();
        for l in 0..lines.len() {
            let key = modes[l].map_or((false, owner[l]), |m| (true, m));
            match groups.iter_mut().find(|g| g.0 == key) {
                Some(g) => g.1.push(l),
                None => groups.push((key, vec![l])),
            }
        }
        let mut lossless = Vec::new();
        for (stage, (_, group)) in groups.iter().enumerate() {
            let mut cs: Vec<usize> = group.iter().map(|&l| owner[l]).collect();
            cs.dedup();
            if let [ci] = cs.as_slice() {
                let c = &self.couplings[*ci];
                let eff = c.efficiency.as_ref().map(|(e, b)| (e.at(ctx), b.at(ctx)));
                // Willis's method: where a moving joint carries one end's axle and not the other's (a planet's carrier, a
                // carriage), the loss is charged on the ends' motion in that carrier's frame.
                let own = |e: usize| c.ends[e].input.as_ref().map(|i| i.joint.as_str());
                let shared = |e: usize, inp: &Input| c.ends[1 - e].chain().any(|o| o.joint == inp.joint);
                let moves = |inp: &Input| rate(inp) != 0.0 || inp.along.iter().any(|(_, d)| d.at(ctx) != 0.0);
                let apart = [0, 1].map(|e| c.ends[e].chain().filter(|inp| Some(inp.joint.as_str()) != own(e) && moves(inp) && !shared(e, inp)).collect::<Vec<_>>());
                let relative = match (apart[0].as_slice(), apart[1].as_slice()) {
                    ([], []) => Some([None, None]),
                    (&[cr], []) | ([], &[cr]) => {
                        let other = usize::from(apart[1].is_empty());
                        let (_, ca, co) = joint(cr);
                        let mine = c.ends[other].input.as_ref().filter(|m| !shared(other, m));
                        let along_it = mine.is_none_or(|m| {
                            let (_, ma, mo) = joint(m);
                            let off: V3 = std::array::from_fn(|k| mo[k] - co[k]);
                            let across = norm(std::array::from_fn(|k| off[k] - dot(off, ca) * ca[k]));
                            m.turn == cr.turn && dot(ma, ca).abs() >= 1.0 - 1e-9 && (!cr.turn || across <= 1e-6 * (1.0 + norm(off)))
                        });
                        (c.ends[1 - other].input.is_some() && along_it).then(|| {
                            let sign = mine.map_or(1.0, |m| dot(joint(m).1, ca).signum());
                            let mut along: Vec<(usize, f64)> = cr.along.iter().map(|(k, d)| (*k, -d.at(ctx))).collect();
                            let mut rate = -cr.rate.at(ctx);
                            if let Some(m) = mine {
                                rate += sign * m.rate.at(ctx);
                                for (k, d) in &m.along {
                                    match along.iter_mut().find(|x| x.0 == *k) {
                                        Some(x) => x.1 += sign * d.at(ctx),
                                        None => along.push((*k, sign * d.at(ctx))),
                                    }
                                }
                            }
                            let moved = Input {
                                joint: mine.map_or_else(|| format!("{} (in its carrier)", c.ends[other].path), |m| m.joint.clone()),
                                frame: cr.frame.each_ref().map(|n| Num::C(n.at(ctx))),
                                axis: cr.axis,
                                turn: cr.turn,
                                rate: Num::C(rate),
                                along: along.into_iter().map(|(k, d)| (k, Num::C(d))).collect(),
                            };
                            let mut r = [None, None];
                            r[other] = Some(moved);
                            r
                        })
                    }
                    _ => None,
                };
                let unfound = relative.is_none() && eff.is_none_or(|(e, b)| e != 1.0 || b != 1.0);
                // Ends on one line (two slides along it, two wheels on one axle) pass power with nothing turning: no loss,
                // and no pair (a force along that line on the other does work).
                let [a, b] = c.ends.each_ref().map(|end| end.input.as_ref().map(joint));
                let one_line = matches!((a, b), (Some(p), q @ Some(_)) if pair(p, q, None).is_none());
                let eff = eff.filter(|_| !unfound && !one_line);
                let mut passes = unfound && group.iter().any(|&l| tensions[l] != 0.0);
                let moved_by = |e: usize| relative.as_ref().and_then(|r| r[e].as_ref()).or(c.ends[e].input.as_ref());
                let mut turns_on: Vec<Vec<(usize, f64)>> = if unfound { group.iter().map(|&l| vec![(l, 1.0)]).collect() } else { Vec::new() };
                for (end, sign) in [(0, -1.0), (1, 1.0)] {
                    let Some(inp) = moved_by(end) else { continue };
                    let (turn, a, o) = joint(inp);
                    let coef: Vec<(usize, f64)> = group.iter().map(|&l| (l, sign * along(&lines[l], o, a, turn))).collect();
                    let held: f64 = coef.iter().map(|&(l, c)| c * tensions[l]).sum();
                    if rate(inp) != 0.0 {
                        passes |= held != 0.0;
                        turns_on.push(coef.clone());
                    }
                    if let Some((e, b)) = eff {
                        let (eff, worst) = if end == 0 { (e, stage_worst(e, true)) } else { (b, stage_worst(b, false)) };
                        let act = Acts {
                            joint: (turn, a, o),
                            parts: vec![(vec![(*ci, end)], coef.clone(), None)],
                            all: vec![(*ci, 0), (*ci, 1)],
                            partner: Some(((*ci, 1 - end), moved_by(1 - end).map(joint))),
                        };
                        let own = relative.as_ref().and_then(|r| r[end].as_ref()).is_none();
                        site(inp, coef, eff, worst, stage, true, act, own);
                    }
                }
                if eff.is_none() && !one_line {
                    match passes {
                        true => lossless.push(*ci),
                        false => idle.extend(turns_on.into_iter().map(|coef| (*ci, coef, 0.0))),
                    }
                }
                continue;
            }
            let all: Vec<(usize, usize)> = cs.iter().flat_map(|&c| [(c, 0), (c, 1)]).collect();
            let mut parts: Vec<(&Input, f64, Vec<(usize, f64)>, Vec<PartActs>)> = Vec::new();
            for (inp, ends) in moving(&cs) {
                let (turn, a, o) = joint(inp);
                let paths: Vec<&str> = ends.iter().map(|&(c, e)| self.couplings[c].ends[e].path.as_str()).collect();
                if all.iter().all(|&(c, e)| paths.contains(&self.couplings[c].ends[e].path.as_str())) {
                    continue;
                }
                let mut each: Vec<PartActs> = Vec::new();
                for &(c, e) in &ends {
                    let end = &self.couplings[c].ends[e];
                    let coef: Vec<(usize, f64)> = group.iter().filter(|&&l| owner[l] == c).map(|&l| (l, if e == 0 { -1.0 } else { 1.0 } * along(&lines[l], o, a, turn))).collect();
                    let axle = (end.input.as_ref().is_none_or(|i| i.joint != inp.joint)).then(|| match &end.input {
                        Some(i) => joint(i).2,
                        None => std::array::from_fn(|k| end.on[9 + k].at(ctx)),
                    });
                    match each.iter_mut().find(|p| self.couplings[p.0[0].0].ends[p.0[0].1].path == end.path) {
                        Some(p) => {
                            p.0.push((c, e));
                            p.1.extend(coef);
                        }
                        None => each.push((vec![(c, e)], coef, axle)),
                    }
                }
                let coef: Vec<(usize, f64)> = each.iter().flat_map(|p| p.1.iter().copied()).collect();
                parts.push((inp, coef.iter().map(|&(l, c)| c * tensions[l]).sum(), coef, each));
            }
            let given = parts.iter().any(|p| enters(p.1, rate(p.0)));
            let effs: Vec<Option<(f64, f64)>> = cs.iter().map(|&c| self.couplings[c].efficiency.as_ref().map(|(e, b)| (e.at(ctx), b.at(ctx)))).collect();
            // Refused whether or not it passes power here: at a high pretension a small load rounds to passing none.
            if let Some(&(e, _)) = effs.iter().flatten().next() {
                let named = || cs.iter().map(|&c| self.couplings[c].name.as_str()).collect::<Vec<_>>().join(", ");
                let none: Vec<&str> = cs.iter().zip(&effs).filter(|x| x.1.is_none()).map(|x| self.couplings[*x.0].name.as_str()).collect();
                if !none.is_empty() {
                    let why = format!("{} tighten together as one belt, and {} gives no efficiency where the others give one: give each its drive's one", named(), none.join(", "));
                    return (tensions, Some(why), lossless, sites);
                }
                if effs.iter().flatten().any(|&(x, b)| x != e || b != e) {
                    let why = format!("{} tighten together as one belt and give different efficiencies: give each its drive's one", named());
                    return (tensions, Some(why), lossless, sites);
                }
                for (inp, _, coef, parts) in parts {
                    site(inp, coef, e, stage_worst(e, true), stage, false, Acts { joint: joint(inp), parts, all: all.clone(), partner: None }, false);
                }
            } else if given {
                lossless.extend(&cs);
            } else {
                for (_, held, coef, _) in parts.into_iter().filter(|p| rate(p.0) != 0.0) {
                    idle.extend(cs.iter().map(|&c| (c, coef.clone(), held.abs())));
                }
            }
        }
        let pulls_of = |j: usize| -> Vec<f64> { acts[j].parts.iter().map(|(_, coef, _)| coef.iter().map(|&(l, c)| c * tensions[l]).sum::<f64>().abs()).collect() };
        let part_friction = |j: usize, i: usize, xi: f64| -> Option<Friction> {
            let a = &acts[j];
            let (turn, axis, o) = a.joint;
            let (on, _, axle) = &a.parts[i];
            if xi == 0.0 {
                return None;
            }
            let (force, moment) = match axle {
                // A force at its axle with F . v = xi, v how the joint moves the axle.
                Some(p) => {
                    let v = if turn { cross(axis, std::array::from_fn(|k| p[k] - o[k])) } else { axis };
                    let vv = dot(v, v);
                    if vv <= 0.0 {
                        return None;
                    }
                    let f = v.map(|c| xi * c / vv);
                    (f, cross(*p, f))
                }
                None if turn => ([0.0; 3], axis.map(|v| xi * v)),
                None => {
                    let f = axis.map(|v| xi * v);
                    (f, cross(o, f))
                }
            };
            Some(Friction { on: on.clone(), all: a.all.clone(), force, moment, paired: false })
        };
        let unit_wrenches = |j: usize| -> Vec<Friction> {
            let a = &acts[j];
            let (turn, axis, o) = a.joint;
            // A screw's thread friction is a moment about its axis on both parts whichever end drives (Rexroth's drive
            // torque): M (wB - wA).U = x w along each coordinate.
            if let Some(((c, _), _)) = a.partner {
                let cp = &self.couplings[c];
                if let Some(l) = (0..cp.lines.len()).find(|&i| lines[cp.first + i].2 != 0.0) {
                    let u = lines[cp.first + l].1;
                    let turning = |e: usize| -> Vec<(usize, V3)> {
                        let r = rot(&vals(&cp.ends[e].on)[..9]);
                        cp.ends[e].dq.iter().map(|(k, d)| (*k, vee(&mul(&rot(&vals(d)[..9]), &tr(&r))))).collect()
                    };
                    let (wa, wb) = (turning(0), turning(1));
                    let rel = |k: usize| -> f64 {
                        let w = |ws: &[(usize, V3)]| ws.iter().find(|x| x.0 == k).map_or([0.0; 3], |x| x.1);
                        dot(std::array::from_fn(|i| w(&wb)[i] - w(&wa)[i]), u)
                    };
                    let k = (0..sites[j].weights.len()).max_by(|&p, &q| rel(p).abs().total_cmp(&rel(q).abs()));
                    if let Some(k) = k.filter(|&k| rel(k).abs() > 1e-12) {
                        let m = sites[j].weights[k] / rel(k);
                        let moment = u.map(|v| m * v);
                        return vec![
                            Friction { on: vec![(c, 1)], all: a.all.clone(), force: [0.0; 3], moment, paired: true },
                            Friction { on: vec![(c, 0)], all: a.all.clone(), force: [0.0; 3], moment: moment.map(|v| -v), paired: true },
                        ];
                    }
                }
            }
            let level = a.partner.map(|((c, _), _)| lines[self.couplings[c].first].0);
            if let Some((q, other)) = a.partner
                && let Some((force, moment)) = pair((turn, axis, o), other, level)
            {
                return vec![
                    Friction { on: a.parts[0].0.clone(), all: a.all.clone(), force: force.map(|v| -v), moment: moment.map(|v| -v), paired: true },
                    Friction { on: vec![q], all: a.all.clone(), force, moment, paired: true },
                ];
            }
            // Unpaired: shared by the size of each part's pull. Signed shares (by moments over a small net) swung a gantry's
            // idlers by 3.5 N as its power changed sign.
            let pulls = pulls_of(j);
            let all: f64 = pulls.iter().sum();
            pulls.iter().enumerate().filter_map(|(i, pull)| part_friction(j, i, if all > 0.0 { pull / all } else { 1.0 / a.parts.len() as f64 })).collect()
        };
        let unit: Vec<Vec<Friction>> = (0..acts.len()).map(unit_wrenches).collect();
        let need_of = |fr: &[Friction]| -> Vec<f64> {
            self.balances
                .iter()
                .zip(&balance_joints)
                .map(|(b, &joint)| fr.iter().filter(|x| self.bears(x, b.reaction)).map(|x| along_joint(joint, x.force, x.moment)).sum())
                .collect()
        };
        let unit_needs: Vec<Vec<f64>> = unit.iter().map(|fr| need_of(fr)).collect();
        let split: Vec<bool> = acts.iter().map(|a| a.partner.is_none() && a.parts.len() > 1).collect();
        let parts_unit: Vec<Vec<Option<Friction>>> =
            (0..acts.len()).map(|j| if split[j] { (0..acts[j].parts.len()).map(|i| part_friction(j, i, 1.0)).collect() } else { Vec::new() }).collect();
        let parts_needs: Vec<Vec<Vec<f64>>> = parts_unit.iter().map(|ps| ps.iter().map(|fr| need_of(fr.as_slice())).collect()).collect();
        let dirs: Vec<Vec<f64>> = reads
            .iter()
            .zip(&acts)
            .zip(&unit_needs)
            .map(|(((_, b, _, _), act), dn)| {
                let partner = act.partner.and_then(|((c, e), _)| self.couplings[c].ends[e].input.as_ref());
                let skip = partner.and_then(|i| self.balances.iter().position(|b| self.reactions[b.reaction].path == i.joint));
                let big = dn.iter().fold(0.0f64, |m, x| m.max(x.abs()));
                let pair = |i: usize, d: f64| if Some(i) == skip || d.abs() <= 1e-12 * big { 0.0 } else { d };
                match b {
                    Some(b) if act.partner.is_some() => (0..eqs.len()).map(|i| if i == *b { 1.0 } else { pair(i, dn[i]) }).collect(),
                    Some(b) => (0..eqs.len()).map(|i| f64::from(u8::from(i == *b))).collect(),
                    None => dn.iter().enumerate().map(|(i, &d)| pair(i, d)).collect(),
                }
            })
            .collect();
        let mut stage_of = vec![0; lines.len()];
        for (g, (_, ls)) in groups.iter().enumerate() {
            for &l in ls {
                stage_of[l] = g;
            }
        }
        let reads_other_stage = |b: usize, g: usize| eqs[b].row.iter().zip(&stage_of).any(|(&coef, &stage)| stage != g && coef != 0.0);
        let feeds: Vec<Option<bool>> = reads
            .iter()
            .zip(&dirs)
            .map(|((_, _, g, solo), dir)| {
                let moved: Vec<usize> = (0..dir.len()).filter(|&i| dir[i] != 0.0).collect();
                (!moved.is_empty()).then(|| *solo || !moved.iter().any(|&b| reads_other_stage(b, *g)))
            })
            .collect();
        let units: Vec<Vec<f64>> = (0..self.balances.len()).map(|b| (0..self.balances.len()).map(|c| f64::from(u8::from(b == c))).collect()).collect();
        let unit_moves: Vec<_> = units.iter().map(|u| crate::couple::tension_move(&basis, &read, u)).collect();
        let fed: Vec<usize> = (0..sites.len()).filter(|&k| feeds[k] == Some(true)).collect();
        let fed_here = |j: usize| {
            let (fed, reads) = (&fed, &reads);
            fed.iter().copied().filter(move |&k| !(reads[k].2 == reads[j].2 && k != j))
        };
        let (mut slip, mut lins) = (Vec::new(), Vec::new());
        for (j, (spread, lin)) in linear(&reads, written, &unit_moves, &read).into_iter().enumerate() {
            let by = |k: usize, s: &[f64]| dirs[k].iter().zip(s).fold(0.0, |m, (d, s)| add_up(m, times_up(2.0, times_up(d.abs(), *s))));
            slip.push(spread.iter().map(|s| fed_here(j).map(|k| (k, by(k, s))).filter(|x| x.1 != 0.0).collect::<Vec<_>>()).collect::<Vec<_>>());
            lins.push(lin);
        }
        let gains_at = |j: usize, slopes: &[Vec<f64>]| -> Vec<(usize, f64)> {
            let coef = &reads[j].0;
            let per_need: Vec<f64> = slopes.iter().map(|s| coef.iter().map(|&(l, c)| c * s[l]).sum()).collect();
            fed_here(j).map(|k| (k, -per_need.iter().zip(&dirs[k]).map(|(y, d)| y * d).sum::<f64>())).filter(|x| x.1 != 0.0).collect()
        };
        let slopes = crate::couple::tension_slopes(&basis, &eqs, &read, &units);
        let along: Vec<Vec<(f64, f64)>> = reads
            .iter()
            .map(|(coef, ..)| {
                slopes
                    .lifts
                    .iter()
                    .map(|l| {
                        let terms = l.lines.iter().map(|&(ln, k)| k * coef.iter().filter(|x| x.0 == ln).map(|x| x.1).sum::<f64>());
                        terms.fold((0.0, 0.0), |(a, size), t| (a + t, size + t.abs()))
                    })
                    .collect()
            })
            .collect();
        let lossless_held: Vec<f64> = sites.iter().map(|s| s.held).collect();
        let held_at = |j: usize, taken: &[usize]| -> (f64, f64) {
            slopes.lifts.iter().zip(taken).zip(&along[j]).fold((lossless_held[j], 0.0), |(h, r), ((l, &c), &(a, size))| {
                let by = l.candidates[c].0 - l.candidates[l.active].0;
                if c == l.active || a == 0.0 { (h, r) } else { (h + by * a, r + f64::EPSILON * (l.lines.len() + 2) as f64 * (by.abs() * size + (by * a).abs())) }
            })
        };
        let lift_at = |l: &crate::couple::Lift, c: usize, way: &[f64]| -> (f64, f64) {
            let (v, d) = &l.candidates[c];
            d.iter().zip(way).fold((*v, v.abs()), |(s, size), (d, w)| (s + d * w, size + (d * w).abs()))
        };
        let ahead = |l: &crate::couple::Lift, c: usize, m: usize, way: &[f64], by: &[f64]| {
            use ink_core::interval::{I, add_up, mag, sub_o};
            let ((vc, rc), (vm, rm)) = (lift_at(l, c, way), lift_at(l, m, way));
            let drift = l.candidates[c].1.iter().zip(&l.candidates[m].1).zip(by).fold(0.0, |s, ((a, b), r)| add_up(s, times_up(mag(sub_o(I::point(*a), I::point(*b))), *r)));
            vc - vm > add_up(times_up(drift, 1.0 + 1e-9), times_up(ROUNDING, add_up(rc, rm)))
        };
        let way_of = |j: usize, x: &[f64]| -> Vec<f64> { (0..eqs.len()).map(|b| -fed_here(j).map(|k| x[k] * dirs[k][b]).sum::<f64>()).collect() };
        // Each site's lifts are taken where only its own fed frictions move the needs: read where every friction does,
        // a site's moment stepped by its pieces' difference (300 N at a stepped pulley's tensioner switch).
        let n = sites.len();
        let mut taken: Vec<Vec<usize>> = vec![slopes.lifts.iter().map(|l| l.active).collect(); n];
        let mut tried: Vec<Vec<Vec<usize>>> = Vec::new();
        let (x, start, ways) = loop {
            for (j, s) in sites.iter_mut().enumerate() {
                s.gain = gains_at(j, &slopes.with(&taken[j]));
            }
            let start: Vec<(f64, f64)> = (0..n).map(|j| held_at(j, &taken[j])).collect();
            let (x, total) = match losses(&sites, &start.iter().map(|h| h.0).collect::<Vec<_>>()) {
                Ok(v) => v,
                Err(why) => return (tensions, Some(why), lossless, sites),
            };
            let ways: Vec<Vec<f64>> = (0..n).map(|j| way_of(j, &x)).collect();
            let next: Vec<Vec<usize>> = (0..n)
                .map(|j| slopes.lifts.iter().map(|l| (0..l.candidates.len()).fold(0, |m, c| if lift_at(l, c, &ways[j]).0 > lift_at(l, m, &ways[j]).0 { c } else { m })).collect())
                .collect();
            if next == taken {
                for (((s, x), total), fed) in sites.iter_mut().zip(&x).zip(total).zip(&feeds) {
                    s.total = total;
                    s.shared = *fed == Some(false);
                    s.unfed = if s.shared { *x } else { 0.0 };
                    for (k, w) in s.weights.iter().enumerate() {
                        f[k] -= x * w;
                        scale[k] += (x * w).abs();
                    }
                }
                for (s, h) in sites.iter_mut().zip(&start) {
                    s.held_roundoff = add_up(s.held_roundoff, h.1);
                }
                break (x, start.into_iter().map(|h| h.0).collect::<Vec<_>>(), ways);
            }
            tried.push(std::mem::replace(&mut taken, next));
            if tried.contains(&taken) {
                let why = "the couplings' losses do not settle: which span takes a belt's pretension rests on the losses, and neither gives losses \
                           that leave it so";
                return (tensions, Some(why.into()), lossless, sites);
            }
        };
        for j in (0..acts.len()).filter(|&j| x[j] != 0.0) {
            let scaled = |v: V3| v.map(|c| x[j] * c);
            frictions.extend(unit[j].iter().map(|fr| Friction { force: scaled(fr.force), moment: scaled(fr.moment), ..fr.clone() }));
        }
        for fr in frictions.iter() {
            for (r, w) in reactions.iter_mut().enumerate() {
                if self.bears(fr, r) {
                    for k in 0..3 {
                        w.force[k] -= fr.force[k];
                        w.moment[k] -= fr.moment[k];
                    }
                    w.noise.0 += size_of(fr.force);
                    w.noise.1 += size_of(fr.moment);
                }
            }
        }
        let pulls: Vec<Vec<f64>> = (0..acts.len()).map(pulls_of).collect();
        let (lossless_t, lossless_noise) = (tensions.clone(), tension_noise.clone());
        let mut rounding: Vec<f64> = eqs.iter().map(|q| q.noise).collect();
        let tensions = if frictions.is_empty() {
            tensions
        } else {
            let with_friction: Vec<_> = eqs
                .iter()
                .zip(&self.balances)
                .zip(&balance_joints)
                .map(|((eq, b), &joint)| {
                    let (need, noise) = read_wrench(joint, &reactions[b.reaction]);
                    crate::couple::Balance { need, noise, ..eq.clone() }
                })
                .collect();
            *tension_noise = noise_of(&with_friction);
            rounding.iter_mut().zip(&with_friction).for_each(|(r, q)| *r = r.max(q.noise));
            match crate::couple::tensions(&basis, &with_friction, &read, &name) {
                Ok((t, _, scale)) => {
                    tension_scale.iter_mut().zip(scale).for_each(|(s, x)| *s = s.max(x));
                    t
                }
                Err(why) => return (tensions, Some(format!("with the couplings' losses in the balances: {why}")), lossless, sites),
            }
        };
        for c in &self.couplings {
            for (l, t) in lines[c.line_range()].iter().zip(&tensions[c.line_range()]) {
                let (p, u, h, _) = *l;
                let force = u.map(|x| t * x);
                let moment: V3 = std::array::from_fn(|k| cross(p, force)[k] + h * force[k]);
                for (r, w) in reactions.iter_mut().enumerate() {
                    let s = f64::from(c.side[r]);
                    if s != 0.0 {
                        for k in 0..3 {
                            w.force[k] -= s * force[k];
                            w.moment[k] -= s * moment[k];
                        }
                        w.noise.0 += size_of(force);
                        w.noise.1 += size_of(moment);
                    }
                }
            }
        }
        // A Lipschitz bound however the lines slacken: each friction moves by at most its slope times its held moment's
        // move, its gains' frictions' moves added, whichever way the power then flows.
        *fixed = modes.iter().map(Option::is_none).collect();
        *tension_modes = modes.iter().flatten().copied().max().map_or(0, |k| k + 1);
        let along_move = |coef: &[(usize, f64)], dx: &[f64], lifts: &[(f64, Vec<(usize, f64)>)]| -> f64 {
            let along = |l: usize| coef.iter().filter(|x| x.0 == l).map(|x| x.1).sum::<f64>();
            coef.iter().map(|&(l, c)| c * dx[l]).sum::<f64>().abs() + lifts.iter().map(|(lift, ls)| lift * ls.iter().map(|&(l, c)| c * along(l)).sum::<f64>().abs()).sum::<f64>()
        };
        let line_moves = |dx: &[f64], lifts: &[(f64, Vec<(usize, f64)>)]| {
            let mut t: Vec<f64> = dx.iter().map(|x| x.abs()).collect();
            for (lift, ls) in lifts {
                ls.iter().for_each(|&(l, c)| t[l] += lift * c.abs());
            }
            t
        };
        let site_moves = |dx: &[f64], lifts: &[_]| {
            let held: Vec<_> = reads.iter().map(|(coef, ..)| along_move(coef, dx, lifts)).collect();
            let pull: Vec<_> = (0..n).map(|j| if split[j] { acts[j].parts.iter().map(|(_, coef, _)| along_move(coef, dx, lifts)).sum() } else { 0.0 }).collect();
            (held, pull)
        };
        let sets = slopes.lifts.len();
        let slip_of = |kinks: &[bool]| -> Vec<Vec<(usize, f64)>> {
            slip.iter()
                .enumerate()
                .map(|(j, each): (usize, &Vec<Vec<(usize, f64)>>)| {
                    let mut out: Vec<(usize, f64)> = Vec::new();
                    for (s, _) in each.iter().zip(&kinks[j * sets..(j + 1) * sets]).filter(|x| *x.1) {
                        s.iter().for_each(|&x| add_into(&mut out, x));
                    }
                    out
                })
                .collect()
        };
        let own = |j: usize| sites[j].gain.iter().find(|g| g.0 == j).map_or(0.0, |g| g.1);
        let bounds_of = |slip: &[Vec<(usize, f64)>]| -> (Vec<f64>, Vec<Vec<(usize, f64)>>) {
            let slope = (0..n)
                .map(|j| {
                    use ink_core::interval::{I, add_o, div_o, mag, mul_o, sub_o};
                    if sites[j].rate == 0.0 {
                        return 0.0;
                    }
                    let (e, g, s) = (sites[j].eff, own(j), slip[j].iter().find(|s| s.0 == j).map_or(0.0, |s| s.1));
                    let lost = sub_o(I::point(1.0), I::point(e));
                    let gi = if s == 0.0 { I::point(g) } else { I::new(sub_o(I::point(g), I::point(s)).lo, add_o(I::point(g), I::point(s)).hi) };
                    let den = sub_o(I::point(e), mul_o(lost, gi));
                    if s == 0.0 && e - (1.0 - e) * g <= 0.0 || den.hi <= 0.0 {
                        mag(lost)
                    } else if den.lo > 0.0 {
                        mag(div_o(lost, den))
                    } else {
                        f64::INFINITY
                    }
                })
                .collect();
            let gains = (0..n)
                .map(|j| {
                    let mut out: Vec<(usize, f64)> = sites[j].gain.iter().map(|&(k, g)| (k, g.abs())).collect();
                    slip[j].iter().for_each(|&x| add_into(&mut out, x));
                    out
                })
                .collect();
            (slope, gains)
        };
        let (slope, gains) = bounds_of(&slip_of(&vec![true; n * sets]));
        let friction = |held: &[f64]| passes_bound(&slope, held, &gains);
        let origin = |r: usize| -> V3 { std::array::from_fn(|k| reactions[r].frame[9 + k]) };
        let borne_on = |r, fr: &[Friction], start| fr.iter().filter(|x| self.bears(x, r)).fold(start, |(f, m), x| (add(f, x.force), add(m, x.moment)));
        let zero = ([0.0; 3], [0.0; 3]);
        let on_reactions = |fr: &[Friction]| (0..reactions.len()).map(|r| borne_on(r, fr, zero)).collect::<Vec<_>>();
        // Shift each wrench to the reaction's origin before summing, then take norms: keeps this bound's rounding.
        let borne_by = |fr: &[Friction]| -> Vec<(f64, f64)> {
            (0..reactions.len())
                .map(|r| {
                    let o = origin(r);
                    let (mut force, mut moment) = ([0.0; 3], [0.0; 3]);
                    for x in fr.iter().filter(|x| self.bears(x, r)) {
                        let about = cross(o, x.force);
                        for k in 0..3 {
                            force[k] += x.force[k];
                            moment[k] += x.moment[k] - about[k];
                        }
                    }
                    (norm(force), norm(moment))
                })
                .collect()
        };
        let (nl, nr) = (lines.len(), reactions.len());
        let lines_moved = |needs: &[f64]| {
            let (dx, lifts) = crate::couple::tension_move(&basis, &read, needs);
            line_moves(&dx, &lifts)
        };
        let mut through = Vec::new();
        let mut borne = Vec::new();
        for (j, fr) in unit.iter().enumerate() {
            if !split[j] {
                through.push((lines_moved(&unit_needs[j]), vec![0.0; nl]));
                borne.push((borne_by(fr), vec![(0.0, 0.0); nr]));
                continue;
            }
            let shared_now = on_reactions(fr);
            let (mut whole_t, mut off_t) = (vec![0.0f64; nl], vec![0.0f64; nl]);
            let (mut whole_r, mut off_r) = (vec![(0.0f64, 0.0f64); nr], vec![(0.0f64, 0.0f64); nr]);
            for (part, needs) in parts_unit[j].iter().zip(&parts_needs[j]) {
                let part = part.as_slice();
                let off: Vec<_> = needs.iter().zip(&unit_needs[j]).map(|(a, b)| a - b).collect();
                for (big, by) in whole_t.iter_mut().zip(lines_moved(needs)) {
                    *big = big.max(by);
                }
                for (big, by) in off_t.iter_mut().zip(lines_moved(&off)) {
                    *big = big.max(by);
                }
                for (r, (f, m)) in borne_by(part).into_iter().enumerate() {
                    let (f0, m0) = shared_now[r];
                    let (force, moment) = borne_on(r, part, (f0.map(|v| -v), m0.map(|v| -v)));
                    whole_r[r] = (whole_r[r].0.max(f), whole_r[r].1.max(m));
                    off_r[r] = (off_r[r].0.max(norm(force)), off_r[r].1.max(norm(sub(moment, cross(origin(r), force)))));
                }
            }
            through.push((whole_t, off_t));
            borne.push((whole_r, off_r));
        }
        // A split site at an actuator's joint moves its parts' balances through its shares: bounded only where it is
        // never fed.
        let unbounded: Vec<bool> = (0..n)
            .map(|j| {
                let moves: Vec<usize> = (0..eqs.len()).filter(|&b| parts_needs[j].iter().any(|p| p[b] != 0.0)).collect();
                split[j] && reads[j].1.is_none() && !moves.is_empty() && !(feeds[j] == Some(false) && moves.iter().all(|&b| reads_other_stage(b, reads[j].2)))
            })
            .collect();
        let compounded = compound_sites(&sites, |_| true);
        let charged: Vec<f64> = sites.iter().map(|s| if s.shared { compounded } else { 1.0 }).collect();
        let total: Vec<f64> = pulls.iter().map(|p| p.iter().sum()).collect();
        let unit_moved: Vec<_> = unit_moves
            .iter()
            .map(|(dx, lifts)| {
                let (held, pull) = site_moves(dx, lifts);
                (line_moves(dx, lifts), held, pull)
            })
            .collect();
        *reach = unit_moved
            .iter()
            .cloned()
            .map(|(mut t, held, pull)| {
                let dx = friction(&held);
                if (0..n).any(|j| unbounded[j] && (dx[j] != 0.0 || pull[j] != 0.0)) {
                    return Reach { t: vec![f64::INFINITY; nl], f: vec![f64::INFINITY; self.coords.len()], r: vec![(f64::INFINITY, f64::INFINITY); nr] };
                }
                for (j, (most, off)) in through.iter().enumerate() {
                    t.iter_mut().zip(most).zip(off).for_each(|((t, y), z)| *t += shared_move(dx[j], *y, x[j], pull[j], total[j], *z));
                }
                let f = (0..self.coords.len()).map(|k| (0..n).map(|j| times(dx[j], charged[j] * sites[j].weights[k].abs())).sum()).collect();
                let r = (0..nr)
                    .map(|r| {
                        let o = origin(r);
                        let mut out = (0..n).fold((0.0, 0.0), |p, j| {
                            let ((most, off), (most_m, off_m)) = ((borne[j].0[r].0, borne[j].1[r].0), (borne[j].0[r].1, borne[j].1[r].1));
                            (p.0 + shared_move(dx[j], most, x[j], pull[j], total[j], off), p.1 + shared_move(dx[j], most_m, x[j], pull[j], total[j], off_m))
                        });
                        for c in self.couplings.iter().filter(|c| c.side[r] != 0) {
                            for l in c.line_range() {
                                let (p, u, h, _) = lines[l];
                                let arm = cross(std::array::from_fn(|k| p[k] - o[k]), u);
                                out.0 += t[l];
                                out.1 += times(t[l], size_of(std::array::from_fn(|k| arm[k] + h * u[k])));
                            }
                        }
                        out
                    })
                    .collect();
                Reach { t, f, r }
            })
            .collect();
        // Linear where every site keeps its power's direction throughout. Each held moment also moves by its rounding,
        // at the size of its lines' moments, not of their (cancelling) sum.
        {
            let (mut held, mut pull) = (vec![0.0; n], vec![0.0; n]);
            for (dx, lifts) in mass_moves {
                let (h, p) = site_moves(&dx, &lifts);
                for j in 0..n {
                    held[j] = add_up(held[j], h[j]);
                    pull[j] = add_up(pull[j], p[j]);
                }
            }
            for (j, (coef, ..)) in reads.iter().enumerate() {
                let by = coef.iter().fold(0.0, |m, &(l, c)| add_up(m, times_up(c.abs(), mass_t[l])));
                let there = add_up(sites[j].held_roundoff, times_up(f64::EPSILON * coef.len() as f64, by));
                held[j] = add_up(held[j], times_up(HELD_ROUNDING, add_up(sites[j].held_roundoff, there)));
            }
            // Balance rounding moves the frictions however quiet a coordinate's own sum (opposed 1e18 N radial loads beside
            // a 50 N mm torque zeroed a mesh's tension, and its loss).
            let (mut held_all, mut pull_all) = (held.clone(), pull.clone());
            for ((_, h, p), r) in unit_moved.iter().zip(&rounding) {
                for j in 0..n {
                    held_all[j] = add_up(held_all[j], times_up(*r, h[j]));
                    pull_all[j] = add_up(pull_all[j], times_up(*r, p[j]));
                }
            }
            let unknown: Vec<usize> = (0..self.balances.len()).filter(|&b| inf_balances[b]).collect();
            let off = |v: f64, by: f64| v.abs() > add_up(by, times_up(ROUNDING, add_up(1.0, v.abs())));
            let on = |j: usize| enters(sites[j].total, sites[j].rate);
            let band = |slip: &[Vec<(usize, f64)>], held: &[f64]| -> Vec<f64> {
                let (slope, gains) = bounds_of(slip);
                let keeps = |dx: &[f64], j: usize| off(sites[j].total, gains[j].iter().filter(|g| g.0 != j).fold(held[j], |m, &(k, g)| add_up(m, times_up(g, dx[k]))));
                let mut dx = passes_bound(&slope, held, &gains);
                if unknown.is_empty() {
                    let settled = passes_bound(&(0..n).map(|j| if on(j) { slope[j] } else { 0.0 }).collect::<Vec<_>>(), held, &gains);
                    if (0..n).all(|j| sites[j].rate == 0.0 || slip[j].is_empty() && enters(start[j], sites[j].rate) == on(j) && off(start[j], held[j]) && keeps(&settled, j)) {
                        dx = settled;
                    } else if dx.iter().all(|v| v.is_finite()) {
                        dx = passes_bound(&(0..n).map(|j| if leaves(sites[j].total, sites[j].rate) && keeps(&dx, j) { 0.0 } else { slope[j] }).collect::<Vec<_>>(), held, &gains);
                    }
                }
                dx
            };
            // Gains are exact while each set's lift keeps its candidate; else they slip, which may take another over.
            let kinks_at = |dx: &[f64]| -> Vec<bool> {
                (0..n)
                    .flat_map(|j| {
                        let reach_b: Vec<f64> = (0..eqs.len())
                            .map(|b| {
                                fed_here(j).fold(add_up(mass_needs[b], eqs[b].noise), |m, k| {
                                    let moved = if dx[k].is_nan() { f64::INFINITY } else { dx[k] };
                                    add_up(m, times_up(moved, dirs[k][b].abs()))
                                })
                            })
                            .collect();
                        let (taken, way) = (&taken[j], &ways[j]);
                        slopes
                            .lifts
                            .iter()
                            .zip(taken)
                            .map(|(lift, &t)| !unknown.is_empty() || (0..lift.candidates.len()).any(|c| c != t && !ahead(lift, t, c, way, &reach_b)))
                            .collect::<Vec<_>>()
                    })
                    .collect()
            };
            let moves = |held: &[f64]| -> Vec<f64> {
                settle_kinks(n * sets, |kinks| band(&slip_of(kinks), held), kinks_at).into_iter().map(|v| if v.is_nan() { f64::INFINITY } else { v }).collect()
            };
            let (dx, dx_all) = (moves(&held), moves(&held_all));
            let rounded_unbounded = (0..n).any(|j| unbounded[j] && (dx_all[j] != 0.0 || pull_all[j] != 0.0));
            let effort_move = |k: usize, dx: &[f64]| sum_up((0..n).map(|j| times_up(dx[j], times_up(charged[j], sites[j].weights[k].abs()))));
            for (k, s) in rounded.iter_mut().enumerate() {
                let (all, own) = (effort_move(k, &dx_all), effort_move(k, &dx));
                let more = if rounded_unbounded && (0..n).any(|j| sites[j].weights[k] != 0.0) {
                    f64::INFINITY
                } else if all > own {
                    ink_core::interval::sub_o(ink_core::interval::I::point(all), ink_core::interval::I::point(own)).hi
                } else {
                    0.0
                };
                *s = add_up(*s, ink_core::interval::mul_up(more, 1.0 + 1e-9));
            }
            let unbounded = (0..n).any(|j| unbounded[j] && (dx[j] != 0.0 || pull[j] != 0.0));
            if unbounded {
                mass_f.fill(f64::INFINITY);
                mass_t.fill(f64::INFINITY);
            }
            for (k, mf) in mass_f.iter_mut().enumerate() {
                let by = effort_move(k, &dx);
                *mf = if unknown.iter().any(|&b| reach[b].f[k] != 0.0) { f64::INFINITY } else { add_up(*mf, ink_core::interval::mul_up(by, 1.0 + 1e-9)) };
            }
            let moved_t: Vec<f64> =
                (0..nl).map(|l| through.iter().enumerate().fold(0.0, |m, (j, (most, off))| add_up(m, shared_move(dx[j], most[l], x[j], pull[j], total[j], off[l])))).collect();
            let push = |changes: &mut Vec<Vec<(usize, V3, V3)>>, by: f64, w: &[(V3, V3)]| {
                let ch: Vec<(usize, V3, V3)> = w
                    .iter()
                    .enumerate()
                    .filter(|(_, (f, m))| f.iter().chain(m).any(|v| *v != 0.0))
                    .map(|(r, (f, m))| (r, f.map(|v| times_up(by, v.abs()).copysign(v)), m.map(|v| times_up(by, v.abs()).copysign(v))))
                    .collect();
                if by != 0.0 && !ch.is_empty() {
                    changes.push(ch);
                }
            };
            for j in 0..n {
                if !split[j] {
                    push(changes, dx[j], &on_reactions(&unit[j]));
                    continue;
                }
                let now = on_reactions(&unit[j]);
                for part in &parts_unit[j] {
                    let whole = on_reactions(part.as_slice());
                    push(changes, dx[j], &whole);
                    let off: Vec<_> = whole.iter().zip(&now).map(|(&(f, m), &(f0, m0))| (sub(f, f0), sub(m, m0))).collect();
                    push(changes, times_up(x[j].abs(), shares_move(pull[j], total[j])), &off);
                }
            }
            for c in &self.couplings {
                for l in c.line_range() {
                    let (u, m) = line_wrench(l);
                    let w: Vec<(V3, V3)> = (0..nr).map(|r| (u.map(|v| f64::from(c.side[r]) * v), m.map(|v| f64::from(c.side[r]) * v))).collect();
                    push(changes, moved_t[l], &w);
                }
            }
            let reached_by = |r: usize| (unbounded && (0..self.couplings.len()).any(|c| self.reaches(c, r))) || unknown.iter().any(|&b| reach[b].r[r] != (0.0, 0.0));
            let lost: Vec<(usize, V3, V3)> = (0..nr).filter(|&r| reached_by(r)).map(|r| (r, [f64::INFINITY; 3], [f64::INFINITY; 3])).collect();
            if !lost.is_empty() {
                changes.push(lost);
            }
            for &b in &unknown {
                for (t, r) in mass_t.iter_mut().zip(&reach[b].t) {
                    if *r != 0.0 {
                        *t = f64::INFINITY;
                    }
                }
            }
            // Friction downstream can hold a line taut whose lossless tension the masses take past 0: check both solves.
            for (t, f) in mass_t.iter_mut().zip(&moved_t) {
                *t = add_up(*t, *f);
            }
            let sum = |of: &dyn Fn(&Reach) -> f64| rounding.iter().zip(reach.iter()).fold(0.0, |m, (r, re)| add_up(m, times_up(*r, of(re))));
            *rounding_reach = Reach {
                t: (0..nl).map(|l| sum(&|re| re.t[l])).collect(),
                f: (0..self.coords.len()).map(|k| sum(&|re| re.f[k])).collect(),
                r: (0..nr).map(|r| (sum(&|re| re.r[r].0), sum(&|re| re.r[r].1))).collect(),
            };
            let reached = &rounding_reach.t;
            // A hoist's line under loads of -1e18, 50, 1e18 and -1 N read a pull of 1 N where it needed to push by 49.
            let pushes = |t: f64, by: f64, noise: f64| by != 0.0 && !(t > add_up(by, add_up(noise, times_up(ROUNDING, t.abs()))));
            let may_push = |l: usize| {
                modes[l].is_none()
                    && (pushes(lossless_t[l], add_up(lossless_mass_t[l], reached[l]), lossless_noise[l]) || pushes(tensions[l], add_up(mass_t[l], reached[l]), tension_noise[l]))
            };
            *pushed = (0..self.couplings.len()).filter(|&c| self.couplings[c].line_range().any(may_push)).map(|c| self.trains[c]).collect();
            pushed.sort_unstable();
            pushed.dedup();
            for (c, k) in self.couplings.iter().enumerate() {
                if pushed.contains(&self.trains[c]) {
                    mass_t[k.line_range()].fill(f64::INFINITY);
                }
            }
            // An idle coupling passes none only where its lines carry exactly none in every term: a sum rounding to 0 is no
            // proof (an idle belt's spans at 100 N read alike at one moment and apart at the next).
            for (c, coef, _) in idle.iter() {
                let terms = coef.iter().filter(|x| x.1 != 0.0).fold(0.0, |m, &(l, x)| {
                    let each = [lossless_t[l].abs(), tensions[l].abs(), lossless_noise[l], tension_noise[l], mass_t[l], reached[l]];
                    each.iter().fold(m, |m, v| add_up(m, times_up(x.abs(), *v)))
                });
                if !(terms == 0.0) && !lossless.contains(c) {
                    lossless.push(*c);
                }
            }
        }
        for (s, l) in sites.iter_mut().zip(lins) {
            s.lin = l;
        }
        (tensions, None, lossless, sites)
    }
}

fn add_into(out: &mut Vec<(usize, f64)>, (k, e): (usize, f64)) {
    match out.iter_mut().find(|o| o.0 == k) {
        Some(o) => o.1 = add_up(o.1, e),
        None => out.push((k, e)),
    }
}

/// Grows the kinks until the moves they give reach no new one (monotone: at most sets + 1 passes).
fn settle_kinks(sets: usize, band: impl Fn(&[bool]) -> Vec<f64>, kinks_at: impl Fn(&[f64]) -> Vec<bool>) -> Vec<f64> {
    let mut kinks = vec![false; sets];
    let mut dx = band(&kinks);
    loop {
        let more: Vec<bool> = kinks.iter().zip(kinks_at(&dx)).map(|(a, b)| *a || b).collect();
        if more == kinks {
            return dx;
        }
        kinks = more;
        dx = band(&kinks);
    }
}

/// A set's lift is at most its length-weighted pretension over its length-weighted coefficients, plus its
/// largest over its least coefficient; the least-norm part's alike.
#[allow(clippy::type_complexity)]
fn linear(
    reads: &[(Vec<(usize, f64)>, Option<usize>, usize, bool)],
    written: Vec<Option<Input>>,
    unit_moves: &[crate::couple::TensionMove],
    lines: &[crate::couple::Line],
) -> Vec<(Vec<Vec<f64>>, Option<std::sync::Arc<Linear>>)> {
    use ink_core::interval::{I, add_up, div_o};
    let div_up = |x: f64, y: f64| div_o(I::point(x), I::point(y)).hi;
    let sets: &[(f64, Vec<(usize, f64)>)] = unit_moves.first().map_or(&[], |m| &m.1);
    reads
        .iter()
        .zip(written)
        .map(|((coef, _, _, solo), input)| {
            let lin = |lift0, lift1, cancels| {
                input.filter(|_| *solo).map(|input| {
                    let per_need = unit_moves.iter().map(|(dx, _)| coef.iter().map(|&(l, c)| c * dx[l]).sum()).collect();
                    std::sync::Arc::new(Linear { input, per_need, lift0, lift1, cancels })
                })
            };
            // A sum of line moments rounds at their size, pretension included: 1e-12 of the largest a tension can be.
            let size = 1e-12 * coef.iter().map(|x| x.1.abs()).sum::<f64>();
            let ends = |f: &dyn Fn(usize) -> f64| -> f64 {
                sets.iter()
                    .map(|(_, ls)| {
                        let (least, most) = ls.iter().fold((f64::INFINITY, 0.0f64), |(p, q), x| (p.min(x.1), q.max(x.1)));
                        let den = ls.iter().map(|&(l, c)| lines[l].length * c).sum::<f64>();
                        most * (ls.iter().map(|&(l, _)| lines[l].length * f(l)).sum::<f64>() / den + ls.iter().map(|&(l, _)| f(l)).fold(0.0, f64::max) / least)
                    })
                    .fold(0.0, f64::max)
            };
            let tmax0 = lines.iter().map(|l| l.t0.abs()).fold(0.0, f64::max) + ends(&|l| lines[l].t0.abs());
            let (mut lift0, mut lift1): (f64, Vec<f64>) =
                (size * tmax0, unit_moves.iter().map(|(dx, _)| size * (dx.iter().map(|x| x.abs()).fold(0.0, f64::max) + ends(&|l| dx[l].abs()))).collect());
            if !(lift0.is_finite() && lift1.iter().all(|x| x.is_finite())) {
                (lift0, lift1) = (f64::INFINITY, vec![f64::INFINITY; unit_moves.len()]);
            }
            let mut cancels = true;
            let mut spread = vec![vec![0.0; unit_moves.len()]; sets.len()];
            for (set, (_, ls)) in sets.iter().enumerate() {
                let terms: Vec<f64> = ls.iter().map(|&(l, c)| c * coef.iter().filter(|x| x.0 == l).map(|x| x.1).sum::<f64>()).collect();
                let size_along = terms.iter().map(|x| x.abs()).sum::<f64>();
                if size_along == 0.0 {
                    continue;
                }
                let along = terms.iter().sum::<f64>().abs();
                let along_up = add_up(along, times_up(f64::EPSILON * (terms.len() + coef.len()) as f64, size_along));
                let least = ls.iter().map(|x| x.1).fold(f64::INFINITY, f64::min);
                let den = ls.iter().map(|&(l, c)| lines[l].length * c).sum::<f64>();
                if !(least > 0.0 && den > 0.0) {
                    let spread = vec![vec![f64::INFINITY; unit_moves.len()]; sets.len()];
                    return (spread, lin(f64::INFINITY, lift1, false));
                }
                cancels &= along <= 1e-9 * ls.iter().map(|&(l, c)| c * coef.iter().filter(|x| x.0 == l).map(|x| x.1.abs()).sum::<f64>()).sum::<f64>();
                // Padded by 1e-9 for the plain sums above.
                let up = |x: f64| x * (1.0 + 1e-9);
                let most = |f: &dyn Fn(usize) -> f64| ls.iter().map(|&(l, _)| f(l)).fold(0.0, f64::max);
                let most_lift = |f: &dyn Fn(usize) -> f64| add_up(div_up(up(ls.iter().map(|&(l, _)| lines[l].length * f(l)).sum::<f64>()), den), div_up(most(f), least));
                lift0 = add_up(lift0, times_up(up(along_up), most_lift(&|l| lines[l].t0.abs())));
                for (b, (dx, _)) in unit_moves.iter().enumerate() {
                    let by = times_up(up(along_up), most_lift(&|l| dx[l].abs()));
                    (lift1[b], spread[set][b]) = (add_up(lift1[b], by), by);
                }
            }
            (spread, lin(lift0, lift1, cancels))
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use crate::couple::{Balance, Basis, Line};

    #[test]
    fn a_bands_product_and_size_hold_at_the_extremes() {
        use super::{size_of, times_up};
        assert!(times_up(1e-8, 5e-324) > 0.0 && times_up(super::ROUNDING, 1e-310) > 0.0);
        assert_eq!(times_up(size_of([0.0; 3]), f64::INFINITY), 0.0);
        assert_eq!(times_up(size_of([1e-170, 0.0, 0.0]), f64::INFINITY), f64::INFINITY);
        assert!(times_up(0.0, f64::NAN).is_nan() && times_up(f64::NAN, 0.0).is_nan());
        assert_eq!(size_of([1e-200, 0.0, 0.0]), 1e-200);
        assert_eq!(size_of([-1e-170, 0.0, 0.0]), 1e-170);
        assert_eq!(size_of([1e300, 1e300, 0.0]), 1e300 * 2f64.sqrt());
    }

    /// A pulley of radius 10 between two spans a 50 N tensioner holds: the slope read and the slip hold the
    /// solved tensions' slopes either side.
    fn slopes_within_slip(coef: &[(usize, f64)], need: f64) -> (f64, f64, [f64; 2]) {
        let read = [Line { t0: 50.0, length: 100.0, held: true }; 2];
        let eqs = |need: f64| [Balance { joint: "pulley".into(), row: vec![10.0, -10.0], need, noise: 0.0 }];
        let basis = Basis::of(&eqs(need), read.len());
        let moves = [crate::couple::tension_move(&basis, &read, &[1.0])];
        let reads = [(coef.to_vec(), None, 0, true)];
        let slide = super::Input { joint: "pulley".into(), frame: std::array::from_fn(|_| super::Num::C(0.0)), axis: 0, turn: false, rate: super::Num::C(0.0), along: vec![] };
        let (spread, lin) = super::linear(&reads, vec![Some(slide)], &moves, &read).remove(0);
        let lin = lin.expect("the slide's linear terms");
        let per_need = &lin.per_need;
        let spread: Vec<f64> = vec![spread.iter().map(|s| s[0]).sum()];
        let slopes = crate::couple::tension_slopes(&basis, &eqs(need), &read, &[vec![1.0]]);
        let exact: f64 = coef.iter().map(|&(l, c)| c * slopes.with(&slopes.lifts.iter().map(|l| l.active).collect::<Vec<_>>())[0][l]).sum();
        let held = |need: f64| {
            let t = crate::couple::tensions(&basis, &eqs(need), &read, &|l| format!("span {l}")).expect("taut").0;
            coef.iter().map(|&(l, c)| c * t[l]).sum::<f64>()
        };
        let side = |h: f64| (held(need + h) - held(need)) / h;
        let sides = [side(1.0), side(-1.0)];
        let slip = 2.0 * spread[0];
        for s in sides {
            assert!((s - exact).abs() <= slip + 1e-12, "slope {s} read {exact} within {slip}");
            assert!((s - per_need[0]).abs() <= spread[0] + 1e-12, "slope {s} least-norm {} within {}", per_need[0], spread[0]);
        }
        assert!(sides.iter().any(|s| (s - exact).abs() < 1e-12), "{sides:?} read {exact}");
        (exact, slip, sides)
    }

    /// A single pass stopping at the first kink missed the second's slip.
    #[test]
    fn a_kink_one_set_reaches_takes_another_over_too() {
        let band = |kinks: &[bool]| {
            vec![if kinks[1] {
                100.0
            } else if kinks[0] {
                10.0
            } else {
                1.0
            }]
        };
        let kinks_at = |dx: &[f64]| vec![dx[0] >= 1.0, dx[0] >= 5.0];
        assert_eq!(super::settle_kinks(2, band, kinks_at), [100.0]);
        assert_eq!(super::settle_kinks(2, band, |_: &[f64]| vec![false, false]), [1.0]);
    }

    /// The least-norm part's slope (0.01) was neither side's (0.1, -0.08).
    #[test]
    fn a_tensioners_switch_is_within_the_slip() {
        let (read, slip, sides) = slopes_within_slip(&[(0, 1.0), (1, 0.8)], 0.0);
        assert!((sides[0] - 0.1).abs() < 1e-12 && (sides[1] + 0.08).abs() < 1e-12, "{sides:?}");
        assert!((read + 0.08).abs() < 1e-12 && slip >= 0.18, "{read} {slip}");
        for need in [300.0, -300.0] {
            let (read, _, sides) = slopes_within_slip(&[(0, 1.0), (1, 0.8)], need);
            assert!(sides.iter().all(|s| (s - read).abs() < 1e-12), "{need}: {sides:?} read {read}");
        }
    }

    #[test]
    fn a_pretension_that_nearly_cancels_slips_by_what_it_leaves() {
        let (read, slip, sides) = slopes_within_slip(&[(0, 1.0), (1, -(1.0 - 1e-9))], 0.0);
        assert!((sides[0] - 0.1).abs() < 1e-14 && (sides[1] - (0.1 - 1e-10)).abs() < 1e-14, "{sides:?}");
        assert!((read - (0.1 - 1e-10)).abs() < 1e-15 && slip >= 1e-10, "{read} {slip}");
    }
}
