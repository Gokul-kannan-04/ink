use super::Trajectory;
use super::following::{holds, rest};
use super::forces::{Eval, forces, said};
use super::linalg::modes_of;
use super::masses::Sensitivity;
use super::types::{Layout, Stepped};
use super::{DEVIATION, PER_STEP, RESOLVE, UNRESOLVED};
use crate::model::{Model, ROUNDING};
use std::sync::Mutex;

pub(super) struct Progress {
    pub(super) traj: Trajectory,
    pub(super) y: Vec<f64>,
    pub(super) f0: Vec<f64>,
    pub(super) last: Eval,
    pub(super) h: f64,
    pub(super) hold: f64,
    pub(super) jac: Option<Vec<Vec<f64>>>,
    pub(super) cont: Option<[Vec<f64>; 3]>,
    pub(super) theta: f64,
    pub(super) faccon: f64,
    pub(super) first: bool,
    pub(super) reject: bool,
    pub(super) stiff: bool,
    pub(super) stiffs: usize,
    pub(super) calm: usize,
    pub(super) scale: f64,
    pub(super) rho: f64,
    pub(super) resume: Option<f64>,
    pub(super) switches: usize,
    pub(super) inertia: Vec<f64>,
    pub(super) fastest: Vec<f64>,
    pub(super) limited: bool,
    pub(super) sens: Option<Sensitivity>,
}

pub struct Simulation {
    pub(super) model: Model,
    pub(super) lay: Layout,
    pub(super) span: (f64, f64),
    pub(super) progress: Mutex<Progress>,
}

pub(super) fn deriv(y: &[f64], acc: &[f64]) -> Vec<f64> {
    let n = acc.len();
    y[n..].iter().copied().chain(acc.iter().copied()).collect()
}

impl Simulation {
    pub fn start(model: Model, span: (f64, f64), start: &[(f64, f64)]) -> Result<Simulation, String> {
        let (ns, nr, t0) = (model.simulated.len(), model.released().len(), span.0);
        if ns == 0 && nr == 0 {
            return Err("nothing is simulated: no coordinate is passed as (simulate X0 [V0]), and nothing under root states a stiffness (a belt's \
                 (tensile-stiffness EA), a joint's (stiffness K)) for a following error to read"
                .into());
        }
        let nq = model.coords.len();
        let at_start = |e: String| format!("at the span's start, t = {t0}: {e}");
        let sim: Vec<[f64; 3]> = start.iter().map(|s| [s.0, 0.0, 0.0]).collect();
        let still: Vec<[f64; 3]> = model.beside(t0, &sim).map_err(at_start)?.into_iter().map(|q| [q[0], 0.0, 0.0]).collect();
        let (mut w, mut y, mut d0) = (Vec::new(), Vec::new(), vec![0.0; nr]);
        let mut still_state = None;
        if nr > 0 {
            let cut = model.springs_cut(t0, &still).map_err(at_start)?;
            if !cut.is_empty() {
                let names: Vec<String> = cut.iter().take(3).map(|(b, q)| format!("{b} (with {q})")).collect();
                let more = if cut.len() > 3 { format!(" and {} more", cut.len() - 3) } else { String::new() };
                return Err(format!(
                    "{}{more} move with a coordinate that also commands joints released for springs, but not through them: tied to them only by the drives' \
                     expressions, which the springs' deviations cut (released: {}): relate it to what drives it (gear-mesh, belt-drive, lead-screw), or \
                     place it on its driver's frame",
                    names.join(", "),
                    model.released().iter().map(|r| r.0).collect::<Vec<_>>().join(", ")
                ));
            }
            let m = model.state_near(t0, &still);
            if let Some(why) = &m.unsolved {
                return Err(at_start(why.clone()));
            }
            let st = m.springs.as_ref().expect("the springs at a state of a model with springs");
            for j in 0..nr {
                if m.gm[nq + j][nq + j] > ROUNDING * m.heft[nq + j] {
                    w.push(j);
                } else {
                    y.push(j);
                }
            }
            let held = rest(st, &m.fr, &m.noise_r);
            if let Err(j) = held {
                let (d0, joints) = (rest(st, &m.fr, &vec![f64::INFINITY; nr]).unwrap_or_default(), model.released());
                let fs = st.force(&d0);
                {
                    let unit = if joints[j].1 { "N mm" } else { "N" };
                    return Err(at_start(format!(
                        "the springs do not hold {} at rest: what its parts need along it there (gravity, the loads), {:.6} {unit}, is more than its \
                         springs pull there ({:.6} {unit}: a span gone slack under it, or nothing holding it), so no rest exists to start from; hold it (a stiffness, a pretension, a command) or start it moving as written",
                        joints[j].0, m.fr[j], fs[j]
                    )));
                }
            }
            d0 = held.unwrap_or_default();
            still_state = Some(m);
        }
        let slowest = 1.0 / (span.1 - span.0);
        let (mut gyration, mut own) = (vec![1.0; ns], vec![slowest; ns]);
        if let Some(m) = &still_state {
            let st = m.springs.as_ref().expect("the springs at a state of a model with springs");
            let (joints, k) = (model.released(), st.stiffness(&d0));
            for &j in &w {
                let r = (m.gm[nq + j][nq + j] / st.mass[j]).sqrt();
                gyration.push(if joints[j].1 && r > 0.0 && r.is_finite() { r } else { 1.0 });
                own.push((1e6 * k[j][j] / m.gm[nq + j][nq + j]).sqrt().max(slowest));
            }
        }
        let mut lay = Layout { ns, w, y, nr, gyration, own };
        let n = lay.n();
        let mut y0: Vec<f64> = start.iter().map(|s| s.0).chain(lay.w.iter().map(|&j| d0[j])).collect();
        y0.extend(start.iter().map(|s| s.1).chain(lay.w.iter().map(|_| 0.0)));
        let ev = forces(&model, &lay, t0, &y0[..n], &y0[n..], &vec![0.0; n]).map_err(|f| at_start(said(&model, t0, &y0[n..], f)))?;
        let nw = lay.w.len();
        if nw > 0 {
            let m: Vec<Vec<f64>> = (0..nw).map(|a| (0..nw).map(|b| ev.mss[ns + a][ns + b]).collect()).collect();
            if let Some((_, shapes)) = modes_of(&m, &ev.keff) {
                let st = still_state.as_ref().and_then(|m| m.springs.as_ref()).expect("the springs at the start");
                let unit: Vec<f64> = (0..nw).map(|a| m[a][a].sqrt()).collect();
                if let Some(q) = (0..nw).find(|&q| !holds(st, &d0, &lay, &unit, &shapes[q])) {
                    let size = |w: usize| (shapes[q][w] * lay.gyration[ns + w]).abs();
                    let most = (0..nw).map(size).fold(0.0, f64::max);
                    let joints = model.released();
                    let names: Vec<&str> = (0..nw).filter(|&w| size(w) >= 0.1 * most).map(|w| joints[lay.w[w]].0).collect();
                    return Err(at_start(format!(
                        "nothing holds {} along a motion they make together: no spring, stiffness or actuator resists it, so their following error \
                         would drift with the whole command; give the joint driving them its effort limits (an actuator keeps its coordinate) or \
                         a stiffness",
                        names.join(", ")
                    )));
                }
            }
        }
        let mut evaluations = 1;
        for i in 0..ns {
            let delta = 1e-7 * y0[i].abs().max(1.0);
            let mut q = y0[..n].to_vec();
            q[i] += delta;
            evaluations += 1;
            if let Ok(e) = forces(&model, &lay, t0, &q, &y0[n..], &ev.acc) {
                let own = ((e.acc[i] - ev.acc[i]) / delta).abs().sqrt();
                if own.is_finite() {
                    lay.own[i] = own.max(slowest);
                }
            }
        }
        let (sens, lost) = match Sensitivity::start(&model, &lay, t0, &y0, &ev, &still) {
            Ok(s) => (s, None),
            Err(why) => (None, Some((t0, why))),
        };
        let f0 = deriv(&y0, &ev.acc);
        let fastest = y0[n..].iter().map(|v| v.abs()).collect();
        let scale = (ns..n).map(|i| lay.gyration[i] * y0[i].abs()).fold(0.0, f64::max);
        let traj = Trajectory {
            t: vec![t0],
            displacement: Vec::new(),
            across: Vec::new(),
            ns,
            own: lay.own.clone(),
            x: vec![(0..n).map(|i| [y0[i], y0[n + i], ev.acc[i]]).collect()],
            tensions: vec![ev.tensions.clone()],
            scale: vec![scale],
            gyration: lay.gyration.clone(),
            mass: Vec::new(),
            lost,
            springs: nr > 0,
            stopped: None,
            rejected: 0,
            evaluations,
        };
        let h = (span.1 - span.0) / 1000.0;
        let inertia = ev.inertia.clone();
        let progress = Progress {
            traj,
            y: y0,
            f0,
            last: ev,
            h,
            hold: h,
            jac: None,
            cont: None,
            theta: 0.0,
            faccon: 1.0,
            first: true,
            reject: false,
            // Springs require Radau throughout: Dormand-Prince can amplify undamped ringing near tol.
            stiff: nr > 0,
            stiffs: 0,
            calm: 0,
            scale,
            rho: 0.0,
            resume: None,
            switches: 0,
            inertia,
            fastest,
            limited: false,
            sens,
        };
        Ok(Simulation { model, lay, span, progress: Mutex::new(progress) })
    }

    pub fn model(&self) -> &Model {
        &self.model
    }

    pub fn released(&self, path: &str) -> Result<(usize, bool), String> {
        let joints = self.model.released();
        let Some(j) = joints.iter().position(|r| r.0 == path) else {
            let names: Vec<&str> = joints.iter().map(|r| r.0).collect();
            return Err(if names.is_empty() {
                format!("{path} is no joint released for springs: nothing in the simulated mechanism states a stiffness")
            } else {
                format!("{path} is no joint released for springs (those are: {})", names.join(", "))
            });
        };
        match self.lay.w.iter().position(|&w| w == j) {
            Some(i) => Ok((self.lay.ns + i, joints[j].1)),
            None => Err(format!("{path} carries no inertia along its own motion: it is held where its springs leave it at each state, and its deviation is not stepped")),
        }
    }

    pub fn reach<T>(&self, until: f64, read: impl FnOnce(&Trajectory) -> T) -> T {
        let mut p = self.progress.lock().unwrap_or_else(std::sync::PoisonError::into_inner);
        self.step(&mut p, until.min(self.span.1));
        read(&p.traj)
    }

    pub fn at(&self, i: usize, t: f64) -> Result<[f64; 5], String> {
        self.reach(t.max(self.span.0.next_up()), |traj| traj.at(i, t))
    }

    pub fn moments(&self, i: usize, span: (f64, f64)) -> Vec<f64> {
        self.reach(span.1, |traj| traj.moments(i, span))
    }

    pub fn note(&self) -> String {
        self.progress.lock().unwrap_or_else(std::sync::PoisonError::into_inner).traj.note()
    }

    pub fn rms(&self, i: usize, span: (f64, f64)) -> Result<f64, String> {
        const G5: [(f64, f64); 5] = [
            (-0.906179845938664, 0.236926885056189),
            (-0.538469310105683, 0.478628670499366),
            (0.0, 0.568888888888889),
            (0.538469310105683, 0.478628670499366),
            (0.906179845938664, 0.236926885056189),
        ];
        self.reach(span.1, |traj| {
            let mut ends: Vec<f64> = traj.t.iter().copied().filter(|&t| t > span.0 && t < span.1).collect();
            ends.insert(0, span.0);
            ends.push(span.1);
            let mut sum = 0.0;
            for w in ends.windows(2) {
                let (mid, half) = (0.5 * (w[0] + w[1]), 0.5 * (w[1] - w[0]));
                for (x, wt) in G5 {
                    let v = traj.at(i, mid + half * x)?[0];
                    sum += wt * half * v * v;
                }
            }
            Ok((sum / (span.1 - span.0)).sqrt())
        })
    }

    pub fn stepped(&self) -> Stepped {
        self.reach(self.span.1, |traj| Stepped {
            end: *traj.t.last().expect("a knot"),
            steps: traj.t.len() - 1,
            rejected: traj.rejected,
            evaluations: traj.evaluations,
            stopped: traj.stopped.clone(),
        })
    }

    pub fn band(&self, i: usize, t: f64) -> f64 {
        self.reach(t, |traj| Self::settled_in(traj, i, t) + traj.switch_band(i, t)[0])
    }

    pub fn settled(&self, i: usize, t: f64) -> f64 {
        self.reach(t, |traj| Self::settled_in(traj, i, t))
    }

    fn settled_in(traj: &Trajectory, i: usize, t: f64) -> f64 {
        let k = traj.t.partition_point(|&x| x <= t).clamp(1, traj.t.len()) - 1;
        (UNRESOLVED + PER_STEP * k as f64) * DEVIATION.max(RESOLVE * traj.scale[k]) / traj.gyration[i]
    }

    pub fn switch_band(&self, i: usize, t: f64) -> [f64; 5] {
        self.reach(t, |traj| traj.switch_band(i, t))
    }

    pub fn point_band(&self, i: usize, t: f64) -> f64 {
        self.settled(i, self.span.1) + self.switch_band(i, t)[0] + self.mass_band(i, t)[0]
    }

    pub fn mass_band(&self, i: usize, t: f64) -> [f64; 5] {
        self.reach(t, |traj| traj.mass_band(i, t))
    }

    pub fn widest(&self, i: usize, span: (f64, f64)) -> f64 {
        self.settled(i, span.1) + self.reach(span.1, |traj| traj.switch_most(i, span) + traj.mass_most(i, span.1))
    }

    pub fn rms_band(&self, i: usize, span: (f64, f64)) -> f64 {
        self.settled(i, span.1) + self.reach(span.1, |traj| traj.switch_rms(i, span) + traj.mass_most(i, span.1))
    }

    pub fn own(&self, i: usize) -> f64 {
        self.lay.own[i]
    }
}
