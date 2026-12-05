//! First-order mass sensitivities S_j' = J S_j + (0, g_j), stepped by the exponential midpoint rule
//! S_j1 = e^X S_j0 + h phi1(X) gbar_j, X = h (J0 + J1) / 2: exact for constant J and g, else second order.

use super::forces::Eval;
use super::linalg::{Lu, exp_phi};
use super::stepping::jacobian_at;
use super::trajectory::quintic;
use super::types::Layout;
use crate::model::Model;

struct Group {
    members: Vec<(usize, f64)>,
    s: Vec<f64>,
    a: Vec<f64>,
    g: Vec<f64>,
}

pub(super) struct Sensitivity {
    groups: Vec<Group>,
    jac: Vec<Vec<f64>>,
}

pub(super) type Pieces = Vec<(f64, Vec<[f64; 6]>)>;

fn forcing(model: &Model, lay: &Layout, t: f64, y: &[f64], ev: &Eval) -> Result<Vec<Vec<f64>>, String> {
    let (ns, n, nq) = (lay.ns, lay.n(), model.coords.len());
    let sim: Vec<[f64; 3]> = (0..ns).map(|i| [y[i], y[n + i], ev.acc[i]]).collect();
    let mut released = vec![0.0; lay.nr];
    for (j, &w) in lay.w.iter().enumerate() {
        released[w] = ev.acc[ns + j];
    }
    let rows: Vec<usize> = model.simulated.iter().map(|s| s.0).chain(lay.w.iter().map(|&w| nq + w)).collect();
    let sources = model.mass_sources(t, &model.beside(t, &sim)?, &released)?;
    let mut lu = None;
    sources
        .iter()
        .map(|d| {
            let r: Vec<f64> = rows.iter().map(|&k| -1e6 * ev.lossy * d[k]).collect();
            if r.iter().any(|x| !x.is_finite()) {
                return Err("a moment of a body the simulation moves is not measured".to_string());
            }
            if r.iter().all(|x| *x == 0.0) {
                return Ok(r);
            }
            if lu.is_none() {
                lu = Some(Lu::of(ev.mss.clone()).ok_or("the stepped components' generalized inertia is singular there")?);
            }
            Ok(lu.as_ref().expect("factored").solve(&r))
        })
        .collect()
}

fn times(m: &[Vec<f64>], x: &[f64]) -> Vec<f64> {
    m.iter().map(|row| row.iter().zip(x).map(|(a, b)| a * b).sum()).collect()
}

fn share(key: &[f64], lead: &[f64], n: usize) -> Option<f64> {
    let (kk, kl) = (key.iter().zip(lead).map(|(a, b)| a * b).sum::<f64>(), lead.iter().map(|b| b * b).sum::<f64>());
    let c = if kl > 0.0 { kk / kl } else { 1.0 };
    key.chunks(n)
        .zip(lead.chunks(n))
        .all(|(ka, la)| {
            let most = ka.iter().zip(la).map(|(a, b)| a.abs().max((c * b).abs())).fold(0.0, f64::max);
            ka.iter().zip(la).all(|(a, b)| (a - c * b).abs() <= 1e-9 * (a.abs() + (c * b).abs()) + 1e-12 * most)
        })
        .then_some(c)
}

fn gather(keys: &[(usize, Vec<f64>)], n: usize) -> Vec<Vec<(usize, f64)>> {
    let mut groups: Vec<(usize, Vec<(usize, f64)>)> = Vec::new();
    for (k, (j, key)) in keys.iter().enumerate() {
        match groups.iter_mut().find_map(|(lead, members)| share(key, &keys[*lead].1, n).map(|c| (members, c))) {
            Some((members, c)) => members.push((*j, c)),
            None => groups.push((k, vec![(*j, 1.0)])),
        }
    }
    groups.into_iter().map(|(_, m)| m).collect()
}

fn merged(groups: Vec<Group>, n: usize) -> Vec<Group> {
    let keys: Vec<(usize, Vec<f64>)> = groups.iter().enumerate().map(|(k, gr)| (k, gr.s.iter().chain(&gr.a).chain(&gr.g).copied().collect())).collect();
    let mut slots: Vec<Option<Group>> = groups.into_iter().map(Some).collect();
    gather(&keys, n)
        .into_iter()
        .map(|same| {
            let mut lead = slots[same[0].0].take().expect("a group");
            for &(k, c) in &same[1..] {
                lead.members.extend(slots[k].take().expect("a group").members.into_iter().map(|(j, x)| (j, c * x)));
            }
            lead
        })
        .collect()
}

impl Sensitivity {
    pub(super) fn start(model: &Model, lay: &Layout, t: f64, y: &[f64], ev: &Eval, still: &[[f64; 3]]) -> Result<Option<Sensitivity>, String> {
        let (ns, n, nq) = (lay.ns, lay.n(), model.coords.len());
        let at_rest = model.mass_sources(t, still, &vec![0.0; lay.nr])?;
        if at_rest.is_empty() {
            return Ok(None);
        }
        let lu = (!lay.w.is_empty()).then(|| Lu::of(ev.keff.clone()).ok_or("the springs' stiffness is singular at the start")).transpose()?;
        let mut s = Vec::with_capacity(at_rest.len());
        for d in &at_rest {
            let mut sj = vec![0.0; 2 * n];
            if let Some(lu) = &lu {
                let moved = lu.solve(&lay.w.iter().map(|&w| -d[nq + w]).collect::<Vec<_>>());
                if moved.iter().any(|x| !x.is_finite()) {
                    return Err("a moment of a body the springs move is not measured".into());
                }
                sj[ns..n].copy_from_slice(&moved);
            }
            s.push(sj);
        }
        let jac = jacobian_at(model, lay, t, y, ev, &mut 0).map_err(|e| e.2)?;
        let g = forcing(model, lay, t, y, ev)?;
        let keys: Vec<(usize, Vec<f64>)> = s.iter().zip(&g).enumerate().map(|(j, (s, g))| (j, s.iter().chain(g).copied().collect())).collect();
        let groups = gather(&keys, n)
            .into_iter()
            .map(|members| {
                let lead = members[0].0;
                let a = times(&jac[n..], &s[lead]).iter().zip(&g[lead]).map(|(x, y)| x + y).collect();
                Group { members, s: s[lead].clone(), a, g: g[lead].clone() }
            })
            .collect();
        Ok(Some(Sensitivity { groups: merged(groups, n), jac }))
    }

    pub(super) fn step(&mut self, model: &Model, lay: &Layout, t: f64, h: f64, y: &[f64], ev: &Eval) -> Result<Pieces, String> {
        let n = lay.n();
        let jac = jacobian_at(model, lay, t, y, ev, &mut 0).map_err(|e| e.2)?;
        let g = forcing(model, lay, t, y, ev)?;
        let mut groups = Vec::with_capacity(self.groups.len());
        for gr in std::mem::take(&mut self.groups) {
            let lead = &g[gr.members[0].0];
            let (stay, part): (Vec<(usize, f64)>, Vec<(usize, f64)>) =
                gr.members.iter().partition(|&&(j, c)| share(&g[j], &lead.iter().map(|x| c * x).collect::<Vec<_>>(), n).is_some_and(|x| (x - 1.0).abs() <= 1e-9));
            let keys: Vec<(usize, Vec<f64>)> = part.iter().map(|&(j, c)| (j, gr.s.iter().map(|x| c * x).chain(g[j].iter().copied()).collect())).collect();
            for members in gather(&keys, n) {
                let c = part.iter().find(|m| m.0 == members[0].0).expect("a member parting").1;
                let at = |v: &[f64]| v.iter().map(|x| c * x).collect::<Vec<f64>>();
                groups.push(Group { members, s: at(&gr.s), a: at(&gr.a), g: at(&gr.g) });
            }
            if !stay.is_empty() {
                groups.push(Group { members: stay, ..gr });
            }
        }
        let x: Vec<Vec<f64>> = jac.iter().zip(&self.jac).map(|(r1, r0)| r1.iter().zip(r0).map(|(a, b)| 0.5 * h * (a + b)).collect()).collect();
        let (e, phi) = exp_phi(&x);
        let push: Vec<Vec<f64>> = phi.iter().map(|row| row[n..].iter().map(|v| h * v).collect()).collect();
        let mut pieces = Pieces::with_capacity(groups.len());
        for gr in &mut groups {
            let g1 = &g[gr.members[0].0];
            let mean: Vec<f64> = g1.iter().zip(&gr.g).map(|(a, b)| 0.5 * (a + b)).collect();
            let s1: Vec<f64> = times(&e, &gr.s).iter().zip(times(&push, &mean)).map(|(a, b)| a + b).collect();
            let a1: Vec<f64> = times(&jac[n..], &s1).iter().zip(g1).map(|(a, b)| a + b).collect();
            if s1.iter().chain(&a1).any(|x| !x.is_finite()) {
                return Err(format!("the motion's sensitivity to the masses is not finite at t = {t}"));
            }
            let each = (0..n).map(|i| quintic([gr.s[i], gr.s[n + i], gr.a[i]], [s1[i], s1[n + i], a1[i]], s1[i] - gr.s[i], h)).collect();
            pieces.push((gr.members.iter().map(|m| m.1.abs()).sum(), each));
            (gr.s, gr.a, gr.g) = (s1, a1, g1.clone());
        }
        (self.groups, self.jac) = (merged(groups, n), jac);
        Ok(pieces)
    }
}
