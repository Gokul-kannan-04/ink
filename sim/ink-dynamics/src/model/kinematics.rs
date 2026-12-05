use super::{Model, Moment, Num, PathStep, Placement};
use ink_core::eval::{Ctx, eval_point};
use ink_core::graph::{Graph, NodeId, Var};
use ink_core::interval::I;
use ink_lang::Doc;

pub(super) fn placement(d: &mut Doc, entries: &[NodeId], along: &[usize], eps: &[u32]) -> Placement {
    let dr: Vec<NodeId> = entries[..9].iter().map(|&e| d.derivative(e, Var::T)).collect();
    let dp: Vec<NodeId> = entries[9..].iter().map(|&e| d.derivative(e, Var::T)).collect();
    let p = nums(&d.g, &entries[9..]);
    let dt2: Vec<NodeId> = dr.iter().chain(&dp).map(|&de| d.derivative(de, Var::T)).collect();
    let dq = partials(d, entries, along, eps);
    let g = &d.g;
    Placement { r: nums(g, &entries[..9]), dr: nums(g, &dr), p, dp: nums(g, &dp), dt2: nums(g, &dt2), dq }
}

pub(super) fn nums<const N: usize>(g: &Graph, ns: &[NodeId]) -> [Num; N] {
    std::array::from_fn(|k| Num::of(g, ns[k]))
}

pub(super) fn partials(d: &mut Doc, entries: &[NodeId], along: &[usize], eps: &[u32]) -> Vec<(usize, [Num; 12])> {
    let mut dq = Vec::new();
    for &k in along {
        let dk: Vec<NodeId> = entries.iter().map(|&e| d.derivative(e, Var::Param(eps[k]))).collect();
        if dk.iter().any(|&x| d.g.constant_value(x) != Some(0.0)) {
            dq.push((k, nums(&d.g, &dk)));
        }
    }
    dq
}

pub(super) fn xf_entries(x: &ink_lang::Xf) -> [NodeId; 12] {
    std::array::from_fn(|k| if k < 9 { x.r[k / 3][k % 3] } else { x.t[k - 9] })
}

impl Model {
    pub fn commanded(&self, a: usize) -> bool {
        let mut moved = (0..self.coords.len()).filter(|&k| !matches!(self.actuators[a].along[k], Num::C(x) if x == 0.0)).peekable();
        moved.peek().is_some() && moved.all(|k| self.simulated.iter().any(|s| s.0 == k))
    }

    pub fn state(&self, t: f64, q: &[[f64; 3]]) -> Moment {
        let mut m = self.compute_in(t, self.ctx_with(t, self.state_params(t, q)), &vec![false; self.groups.len()]);
        m.q = q.to_vec();
        m
    }

    /// Coordinate partitioning: each loop is re-solved near its root at the previous
    /// state, not followed along t from 0 (which would retrace this state's own motion).
    pub fn state_near(&self, t: f64, q: &[[f64; 3]]) -> Moment {
        let mut m = self.compute_in(t, self.near_ctx(t, q), &vec![false; self.groups.len()]);
        m.q = q.to_vec();
        m
    }

    pub(super) fn near_ctx(&self, t: f64, q: &[[f64; 3]]) -> Result<Ctx, String> {
        let mut params = self.state_params(t, q);
        let Some(f) = &self.follow else { return Ok(Ctx::new(t, params)) };
        let mut roots = self.roots.lock().unwrap_or_else(|e| e.into_inner());
        for &i in &self.solves {
            let (followed, owns, label) = f.followed(i);
            if !followed {
                f.provide(i, &mut params, t)?;
                continue;
            }
            let near = roots.get(&i);
            if let Some(r) = near {
                for (&k, &v) in owns.iter().zip(r) {
                    params[k] = v;
                }
            }
            // The solver's "check the equations" hint misleads here: the loop folds.
            f.solve_near(i, &mut params, t).map_err(String::from).map_err(|why| match near {
                Some(_) => {
                    format!("a dead point of {label} at t = {t}: its loop does not close near its root at the state before ({})", why.split("; check the").next().unwrap_or(&why))
                }
                None => why,
            })?;
            roots.insert(i, owns.iter().map(|&k| params[k]).collect());
        }
        Ok(Ctx::new(t, params))
    }

    pub fn path_step(&self, s: (f64, f64)) -> Result<Vec<PathStep>, String> {
        let ctx = Ctx { t: ink_core::eval::span_mid(s), params: self.params.clone(), t_span: Some(s), p_spans: Default::default() };
        self.coords
            .iter()
            .map(|c| match (&c.q, &c.dq, &c.ddq) {
                (Num::S(..), _, _) | (_, Num::S(..), _) | (_, _, Num::S(..)) => {
                    Err(format!("{} as passed reads what a solve on t sets, so where its path turns or stops is not found", c.name))
                }
                (q, dq, ddq) => Ok(PathStep { speed: self.rate(q, s), accel: self.rate(dq, s), jerk: self.rate(ddq, s), rate: dq.over(&ctx), acc: ddq.over(&ctx) }),
            })
            .collect()
    }

    pub fn rates_at(&self, t: f64) -> Result<Vec<[I; 4]>, String> {
        let ctx = Ctx { t, params: self.params.clone(), t_span: Some((t, t)), p_spans: Default::default() };
        self.coords
            .iter()
            .map(|c| match [&c.dq, &c.ddq, &c.dddq, &c.d4q] {
                n if n.iter().any(|n| matches!(n, Num::S(..))) => Err(format!("{} as passed reads what a solve on t sets, so where its path turns or stops is not found", c.name)),
                n => Ok(n.map(|n| n.over(&ctx))),
            })
            .collect()
    }

    pub fn written(&self, t: f64) -> Result<Vec<[f64; 3]>, String> {
        let ctx = self.ctx(t)?;
        Ok(self.coords.iter().map(|c| [c.q.at(&ctx), c.dq.at(&ctx), c.ddq.at(&ctx)]).collect())
    }

    pub(crate) fn beside(&self, t: f64, sim: &[[f64; 3]]) -> Result<Vec<[f64; 3]>, String> {
        let mut params = self.params.clone();
        for (&(_, [x, v, a, j, sn, t0]), s) in self.simulated.iter().zip(sim) {
            (params[x], params[v], params[a], params[j], params[sn], params[t0]) = (s[0], s[1], s[2], 0.0, 0.0, t);
        }
        let ctx = Ctx::new(t, params);
        let mut out = Vec::with_capacity(self.coords.len());
        for (k, c) in self.coords.iter().enumerate() {
            if let Some(i) = self.simulated.iter().position(|s| s.0 == k) {
                out.push(sim[i]);
                continue;
            }
            if [&c.q, &c.dq, &c.ddq].iter().any(|n| matches!(n, Num::S(..))) {
                return Err(format!("{} is written through a solve on t, beside a simulated coordinate: write its motion as an expression of t, or simulate it too", c.name));
            }
            out.push([c.q.at(&ctx), c.dq.at(&ctx), c.ddq.at(&ctx)]);
        }
        Ok(out)
    }

    pub(super) fn state_params(&self, t: f64, q: &[[f64; 3]]) -> Vec<f64> {
        let mut params = self.params.clone();
        if let Some(st) = &self.states {
            for (&(k, jet), s) in st.of.iter().zip(q) {
                if let Some((r, a)) = jet {
                    (params[k], params[r], params[a]) = (s[0], s[1], s[2]);
                }
            }
            params[st.t0] = t;
        }
        for &(k, [x, v, a, j, s, t0]) in &self.simulated {
            (params[x], params[v], params[a], params[j], params[s], params[t0]) = (0.0, q[k][1], q[k][2], 0.0, 0.0, t);
        }
        params
    }

    pub fn limits_at(&self, t: f64, q: &[[f64; 3]]) -> Result<(Vec<(f64, f64)>, Vec<(f64, f64, f64)>), String> {
        let ctx = self.ctx_with(t, self.state_params(t, q))?;
        let efforts = self.actuators.iter().map(|a| (a.lo.at(&ctx), a.hi.at(&ctx))).collect();
        let speeds = self.speeds.iter().map(|s| (s.rate.at(&ctx), s.lo.at(&ctx), s.hi.at(&ctx))).collect();
        Ok((efforts, speeds))
    }

    pub fn limits_over(&self, t: f64, q: &[[I; 3]]) -> Result<Vec<(I, I)>, String> {
        let mid: Vec<[f64; 3]> = q.iter().map(|c| c.map(|x| x.mid())).collect();
        let mut ctx = self.ctx_with(t, self.state_params(t, &mid))?;
        let mut spans: Vec<(u32, I)> = Vec::new();
        if let Some(st) = &self.states {
            for (&(k, jet), s) in st.of.iter().zip(q) {
                if let Some((r, a)) = jet {
                    spans.extend([(k, s[0]), (r, s[1]), (a, s[2])].map(|(p, x)| (p as u32, x)));
                }
            }
        }
        for &(k, [_, v, a, ..]) in &self.simulated {
            spans.extend([(v as u32, q[k][1]), (a as u32, q[k][2])]);
        }
        if let Some((_, x)) = spans.iter().find(|(_, x)| !(x.lo <= x.hi && x.lo.is_finite() && x.hi.is_finite())) {
            return Err(format!("a state's bound [{}, {}] is not a finite interval", x.lo, x.hi));
        }
        ctx.p_spans = ink_core::eval::ParamSpans::new(spans.into_iter().filter(|(_, x)| x.lo < x.hi).map(|(p, x)| (p, (x.lo, x.hi))));
        Ok(self.actuators.iter().map(|a| (a.lo.over(&ctx), a.hi.over(&ctx))).collect())
    }

    pub fn limits_read_state(&self) -> Vec<bool> {
        let mut state: Vec<u32> = Vec::new();
        if let Some(st) = &self.states {
            for &(k, jet) in &st.of {
                if let Some((r, a)) = jet {
                    state.extend([k, r, a].map(|p| p as u32));
                }
            }
        }
        for &(_, [_, v, a, ..]) in &self.simulated {
            state.extend([v, a].map(|p| p as u32));
        }
        let reads = |n: &Num| match n {
            Num::C(_) => false,
            Num::T(t) => t.params_read().iter().any(|p| state.contains(p)),
            Num::S(..) => true,
        };
        self.actuators.iter().map(|a| reads(&a.lo) || reads(&a.hi)).collect()
    }

    pub(super) fn ctx(&self, t: f64) -> Result<Ctx, String> {
        self.ctx_with(t, self.params.clone())
    }

    pub(super) fn ctx_with(&self, t: f64, mut params: Vec<f64>) -> Result<Ctx, String> {
        if let Some(f) = &self.follow {
            for &i in &self.solves {
                f.provide(i, &mut params, t)?;
            }
        }
        Ok(Ctx::new(t, params))
    }

    /// Through a solve no bound over the step is known: the largest exact rate at its ends and middle.
    pub(super) fn rate(&self, n: &Num, s: (f64, f64)) -> Option<f64> {
        match n {
            Num::C(_) => Some(0.0),
            Num::T(t) => crate::steps::rate(t, &Ctx::new(0.0, self.params.clone()), [I::point(0.0); 3], s),
            Num::S(_, r) => [s.0, ink_core::eval::span_mid(s), s.1].into_iter().try_fold(0.0f64, |m, t| Some(m.max(eval_point(r, &self.ctx(t).ok()?, [0.0; 3]).abs()))),
        }
    }

    pub(super) fn may_jump(&self, n: &Num, s: (f64, f64)) -> bool {
        self.rate(n, s).is_none()
            && match n {
                Num::T(tape) => !ink_core::eval::continuous_in_time(tape, &Ctx::new(0.0, self.params.clone()), [I::point(0.0); 3], s),
                _ => true,
            }
    }

    /// A jump keeps its height however short the span; an unbounded slope (√t at 0) does not,
    /// so only unbounded rates whose span is wider than 1e-6 + rounding count.
    pub(crate) fn switches(&self, span: (f64, f64), sim: &[[f64; 3]]) -> bool {
        let Ok(q) = self.beside(span.0, sim) else { return false };
        let ctx = Ctx::new(span.0, self.state_params(span.0, &q));
        let over = Ctx { t_span: Some(span), ..ctx.clone() };
        let jumps = |n: &Num| match n {
            Num::T(tape) => {
                crate::steps::rate(tape, &ctx, [I::point(0.0); 3], span).is_none() && {
                    let b = ink_core::eval::eval_interval(tape, &over, [I::point(0.0); 3], None);
                    !(b.hi - b.lo <= 1e-6 + 1e-12 * n.at(&ctx).abs())
                }
            }
            _ => false,
        };
        self.actuators.iter().any(|a| a.command.iter().chain([&a.lo, &a.hi]).any(jumps))
            || self.loads.iter().any(|l| l.force.iter().chain(&l.torque).any(jumps))
            || self.coords.iter().enumerate().any(|(k, c)| c.moves && !self.simulated.iter().any(|s| s.0 == k) && [&c.q, &c.dq, &c.ddq].into_iter().any(jumps))
    }
}
