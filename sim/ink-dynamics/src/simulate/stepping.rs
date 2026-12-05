use super::Simulation;
use super::forces::{Eval, forces, said};
use super::linalg::{radius, solve};
use super::simulation::{Progress, deriv};
use super::types::{Fail, Layout};
use super::{DEVIATION, MAX_STAGES, RESOLVE, TOLERANCE, out_of_time};
use crate::model::Model;

impl Simulation {
    pub(super) fn stop(&self, p: &Progress, t: f64, q: &[f64], v: &[f64], why: String) -> String {
        let slow = v.iter().zip(&p.fastest).all(|(x, peak)| x.abs() <= 1e-2 * peak);
        let rest = vec![0.0; q.len()];
        match forces(&self.model, &self.lay, t, q, &rest, &vec![0.0; q.len()]) {
            Err(f @ Fail::Unbalanced { .. }) if slow => format!("it comes to rest (speeds {v:?}): {}", said(&self.model, t, &rest, f)),
            _ => why,
        }
    }

    pub(super) fn jacobian(&self, p: &mut Progress, t: f64) -> Result<Vec<Vec<f64>>, (f64, Vec<f64>, String)> {
        jacobian_at(&self.model, &self.lay, t, &p.y, &p.last, &mut p.traj.evaluations)
    }

    pub(super) fn step(&self, p: &mut Progress, until: f64) {
        let (model, lay, (a, b)) = (&self.model, &self.lay, self.span);
        let (ns, n) = (lay.ns, lay.n());
        let finest = 1e-9 * (b - a);
        let mut t = *p.traj.t.last().expect("a knot");
        if t < until && std::mem::take(&mut p.limited) {
            p.traj.stopped = None;
        }
        while t < until && p.traj.stopped.is_none() {
            if out_of_time(self.span, p.traj.evaluations) {
                p.traj.stopped = Some((t, format!("the call's time limit passed at t = {t} (--timeout, or ink mcp's limit): a longer limit steps further")));
                p.limited = true;
                break;
            }
            if p.traj.evaluations > MAX_STAGES {
                let cause = if p.switches * 8 > p.traj.t.len() {
                    format!("what drives it switched {} times, each stepped across", p.switches)
                } else {
                    "a mechanism whose motion its steps must follow in fine detail (a fast oscillation they resolve, or a force far past what it moves)".into()
                };
                let why = format!("past {MAX_STAGES} stages evaluated, {} steps accepted and {} rejected, its steps {:.3e} s ({cause})", p.traj.t.len() - 1, p.traj.rejected, p.h);
                let why = self.stop(p, t, &p.y[..n], &p.y[n..], why);
                p.traj.stopped = Some((t, why));
                break;
            }
            let mut h = p.h.min(b - t);
            let sim: Vec<[f64; 3]> = (0..ns).map(|i| [p.y[i], p.y[n + i], p.last.acc[i]]).collect();
            let mut across = false;
            if h > finest && model.switches((t, t + h), &sim) {
                let (mut lo, mut hi) = (t, t + h);
                while hi - lo > finest {
                    let mid = ink_core::eval::span_mid((lo, hi));
                    if mid == lo || mid == hi {
                        break;
                    }
                    if model.switches((lo, mid), &sim) {
                        hi = mid;
                    } else {
                        lo = mid;
                    }
                }
                if lo > t {
                    p.resume.get_or_insert(p.h);
                    h = lo - t;
                } else {
                    h = hi - t;
                    across = true;
                }
            }
            if t + h == t {
                let why = self.stop(p, t, &p.y[..n], &p.y[n..], "its steps shrank to nothing".into());
                p.traj.stopped = Some((t, why));
                break;
            }
            let t1 = if b - (t + h) < 1e-12 * (b - a) { b } else { t + h };
            let attempt = if p.stiff { self.radau(p, t, h, t1, across) } else { self.dopri(p, t, h, t1, across) };
            let (mut delta, mut ev, mut hnew, cont) = match attempt {
                Attempt::Failed(at, ys, why) => {
                    p.traj.rejected += 1;
                    if h < finest || across {
                        let why = self.stop(p, at, &ys[..n], &ys[n..], why);
                        p.traj.stopped = Some((at, why));
                        break;
                    }
                    p.h = h * 0.25;
                    p.reject = true;
                    continue;
                }
                Attempt::Reject(hnew) => {
                    p.traj.rejected += 1;
                    p.reject = true;
                    p.h = hnew;
                    continue;
                }
                Attempt::Accept { delta, knot, hnew, cont } => (delta, knot, hnew, cont),
            };
            let mut y1: Vec<_> = p.y.iter().zip(&delta).map(|(y, dy)| y + dy).collect();
            delta.truncate(n);
            if across && !lay.w.is_empty() {
                for (j, &w) in lay.w.iter().enumerate() {
                    let (d0, d1) = (p.last.drives[w], ev.drives[w]);
                    delta[ns + j] -= d1[0] - d0[0] - d0[1] * h - 0.5 * d0[2] * h * h;
                    y1[ns + j] = p.y[ns + j] + delta[ns + j];
                    y1[n + ns + j] -= d1[1] - d0[1] - d0[2] * h;
                }
                p.traj.evaluations += 1;
                ev = match forces(model, lay, t1, &y1[..n], &y1[n..], &ev.acc) {
                    Ok(ev) => ev,
                    Err(f) => {
                        let why = said(model, t1, &y1[n..], f);
                        let why = self.stop(p, t1, &y1[..n], &y1[n..], why);
                        p.traj.stopped = Some((t1, why));
                        break;
                    }
                };
            }
            let inside = across.then(|| self.inside(p, (t, t1), &y1, &ev));
            p.cont = cont;
            p.hold = h;
            p.f0 = deriv(&y1, &ev.acc);
            for (peak, v) in p.fastest.iter_mut().zip(&y1[n..]) {
                *peak = peak.max(v.abs());
            }
            p.traj.t.push(t1);
            p.traj.displacement.push(delta);
            p.traj.across.push(inside);
            p.traj.x.push((0..n).map(|i| [y1[i], y1[n + i], ev.acc[i]]).collect());
            p.traj.tensions.push(ev.tensions.clone());
            p.scale = (ns..n).map(|i| lay.gyration[i] * y1[i].abs()).fold(p.scale, f64::max);
            p.traj.scale.push(p.scale);
            p.y = y1;
            p.last = ev;
            self.carry(p, t1 - t);
            if p.reject {
                hnew = hnew.min(h);
            }
            p.reject = false;
            p.first = false;
            t = t1;
            if across {
                p.jac = None;
                p.cont = None;
                p.switches += 1;
                p.h = p.resume.take().unwrap_or(hnew);
                continue;
            }
            p.h = hnew;
            // Back to Dormand-Prince once the spectral radius falls to a tenth of Radau's entry and h rho < 1.6
            // (LSODA's switch). Springs stay on Radau: DOPRI's |R(1.55i)| = 1.004 grows undamped ringing.
            if p.stiff && lay.nr == 0 {
                p.calm += 1;
                if p.calm >= 15 {
                    p.calm = 0;
                    p.jac = None;
                    if let Ok(j) = self.jacobian(p, t) {
                        let r = radius(&j);
                        if r < 0.1 * p.rho && h * r < 1.6 {
                            (p.stiff, p.stiffs, p.cont, p.rho) = (false, 0, None, 0.0);
                        }
                        p.jac = Some(j);
                    }
                }
            }
        }
    }

    fn carry(&self, p: &mut Progress, h: f64) {
        let t = *p.traj.t.last().expect("a knot");
        match p.sens.as_mut().map(|s| s.step(&self.model, &self.lay, t, h, &p.y, &p.last)) {
            Some(Ok(groups)) => p.traj.push_mass(groups),
            Some(Err(why)) => (p.sens, p.traj.lost) = (None, Some((t, why))),
            None => {}
        }
    }

    fn inside(&self, p: &Progress, span: (f64, f64), y1: &[f64], ev: &Eval) -> Vec<[[f64; 2]; 3]> {
        let (ns, n, h) = (self.lay.ns, self.lay.n(), span.1 - span.0);
        let start: Vec<[f64; 3]> = (0..ns).map(|i| [p.y[i], p.y[n + i], p.last.acc[i]]).collect();
        let end: Vec<[f64; 3]> = (0..ns).map(|i| [y1[i], y1[n + i], ev.acc[i]]).collect();
        let reach = self.model.drive_reach(span, &start, &end);
        let unbounded = [f64::NEG_INFINITY, f64::INFINITY];
        let bounded = |lo: f64, hi: f64| if lo.is_finite() && hi.is_finite() && lo <= hi { [lo.next_down(), hi.next_up()] } else { unbounded };
        (self.lay.w.iter().enumerate())
            .map(|(j, &w)| {
                let Some(drive) = reach.get(w) else { return [unbounded; 3] };
                let (c0, c1) = (p.last.drives[w], ev.drives[w]);
                let k = ns + j;
                let (d0, d1) = ([p.y[k], p.y[n + k], p.last.acc[k]], [y1[k], y1[n + k], ev.acc[k]]);
                // Relative to the drive's start: a motor's angle after thousands of turns loses precision.
                let c = |o: usize| {
                    let moved = c1[o] - c0[o];
                    ((drive[o][0] - c0[o]).min(0.0).min(moved), (drive[o][1] - c0[o]).max(0.0).max(moved))
                };
                let own = |o: usize| (d0[o], d1[o] + c1[o] - c0[o]);
                let (speed, acc) = ((d0[1] + c0[1]).abs().max((d1[1] + c1[1]).abs()), (d0[2] + c0[2]).abs().max((d1[2] + c1[2]).abs()));
                let deviation = |o: usize, r: f64| {
                    let ((x0, x1), (lo, hi)) = (own(o), c(o));
                    bounded(x0.min(x1) - r - hi, x0.max(x1) + r - lo)
                };
                let x = deviation(0, h * (speed + h * acc));
                let pull = self.lay.own[k] * self.lay.own[k] * (x[1] - x[0]);
                [x, deviation(1, h * (acc + pull)), deviation(2, pull)]
            })
            .collect()
    }

    pub(super) fn scales(&self, p: &Progress, h: f64) -> Vec<f64> {
        let (n, ns, lay) = (self.lay.n(), self.lay.ns, &self.lay);
        let reach = DEVIATION.max(RESOLVE * p.scale);
        (0..2 * n)
            .map(|i| {
                let k = i % n;
                let absolute = if k < ns { TOLERANCE } else { reach / lay.gyration[k] };
                match (i < n, p.stiff) {
                    (true, _) => TOLERANCE * p.y[i].abs() + absolute,
                    (false, true) => (TOLERANCE * p.y[k].abs() + absolute) / h,
                    (false, false) => TOLERANCE * p.y[i].abs() + absolute * lay.own[k],
                }
            })
            .collect()
    }

    pub(super) fn grown(&self, p: &Progress, stages: &[Eval], h: f64, across: bool) -> Option<Attempt> {
        let grows = stages.iter().any(|e| e.inertia.iter().zip(&p.last.inertia).any(|(v, last)| *v > 2.0 * last || *last > 2.0 * v));
        (grows && !across).then_some(Attempt::Reject(h * 0.5))
    }
}

pub(super) fn jacobian_at(model: &Model, lay: &Layout, t: f64, y: &[f64], base: &Eval, evaluations: &mut usize) -> Result<Vec<Vec<f64>>, (f64, Vec<f64>, String)> {
    let n = lay.n();
    let nn = 2 * n;
    let mut jac = vec![vec![0.0; nn]; nn];
    for i in 0..n {
        jac[i][n + i] = 1.0;
    }
    for j in 0..lay.w.len() {
        let mut rhs = vec![0.0; n];
        for l in 0..lay.w.len() {
            rhs[lay.ns + l] = -1e6 * base.keff[l][j];
        }
        let col = solve(&base.mss, &rhs).unwrap_or_else(|| vec![0.0; n]);
        for i in 0..n {
            jac[n + i][lay.ns + j] = col[i];
        }
    }
    for c in (0..lay.ns).chain(n..n + lay.ns) {
        let delta = 1e-7 * y[c].abs().max(1.0);
        let mut y = y.to_vec();
        y[c] += delta;
        *evaluations += 1;
        let ev = forces(model, lay, t, &y[..n], &y[n..], &base.acc).map_err(|f| (t, y.clone(), said(model, t, &y[n..], f)))?;
        for i in 0..n {
            jac[n + i][c] = (ev.acc[i] - base.acc[i]) / delta;
        }
    }
    Ok(jac)
}

pub(super) enum Attempt {
    Accept { delta: Vec<f64>, knot: Eval, hnew: f64, cont: Option<[Vec<f64>; 3]> },
    Reject(f64),
    Failed(f64, Vec<f64>, String),
}

pub(super) fn folded(at: f64, fold: f64) -> String {
    format!(
        "a dead point at t = {at}: the simulated coordinates' generalized inertia has grown {fold:.3e}-fold since the start (a loop folding there: \
         they cannot carry the motion on)"
    )
}
