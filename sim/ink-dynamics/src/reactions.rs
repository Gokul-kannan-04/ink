use crate::model::Num;
use crate::providers::{FIXED_SHORTFALL, Shared, unmeasured, unseparated};
use crate::supports::Support;
use crate::{Ctx, Model, Moment, Serve, V3, command, model, split};
use ink_core::graph::{NodeId, Var};
use ink_lang::{Doc, Form, ParamProvider, Reader, Refused, Steps, Xf};
use std::sync::Arc;

pub(super) fn compiled(r: &mut Reader, x: &Xf, n: usize) -> (Arc<[Num; 12]>, Vec<usize>) {
    let gr = r.graph();
    let entries: [NodeId; 12] = std::array::from_fn(|k| if k < 9 { x.r[k / 3][k % 3] } else { x.t[k - 9] });
    let reads: Vec<usize> = (0..n).filter(|&k| entries.iter().any(|&e| gr.depends_on(e, |v| v == Var::Param(k as u32)))).collect();
    (Arc::new(entries.map(|e| Num::of(gr, e))), reads)
}

#[derive(Clone)]
pub(super) struct Reacting {
    pub(super) shared: Arc<Shared>,
    pub(super) index: usize,
    pub(super) claim: usize,
    pub(super) frame: Option<(Arc<[Num; 12]>, Vec<usize>)>,
    pub(super) owns: Vec<usize>,
    pub(super) supports: Vec<Support>,
    pub(super) drive: Option<split::Drive>,
    pub(super) named: bool,
}

impl Form for Reacting {
    fn name(&self) -> &str {
        "reaction"
    }

    fn provider(&self, _: &Doc) -> Option<Arc<dyn ParamProvider>> {
        Some(Arc::new(self.clone()))
    }
}

impl ParamProvider for Reacting {
    fn name(&self) -> &str {
        "the reaction on what a path carries along the motion (inverse dynamics of its bodies; (reaction PATH))"
    }

    fn owns(&self) -> &[usize] {
        &self.owns
    }

    fn uses_t(&self) -> bool {
        true
    }

    fn on_demand(&self) -> bool {
        true
    }

    fn warm_starts(&self) -> bool {
        false
    }

    fn provide(&self, params: &mut [f64], t: f64) -> Result<Option<String>, Refused> {
        let model = &self.shared.model()?.0;
        if let Some(sim) = self.shared.springs() {
            let moved = model.carried_by(self.index, &sim?.model().sprung_bodies());
            if !moved.is_empty() {
                return Err(Refused::from(format!(
                    "it carries what the file's simulation moves by its springs ({}): its reaction is not the rigid model's along the written motion, \
                     and is not found",
                    moved.join(", ")
                )));
            }
        }
        let m = model.at(t);
        if let Some(why) = model.reaction_refused(self.index, &m) {
            return Err(why);
        }
        if let Some(why) = model.reaction_loss_unknown(self.index, &self.read(model, params, t, model.span).0) {
            return Err(Refused::from(why));
        }
        for (k, v) in self.owns.iter().zip(self.values(&m, params, t)?.0) {
            params[*k] = v;
        }
        Ok(unmeasured(model.unsettled.iter().chain(&model.unsettled_carried)))
    }

    fn reads(&self) -> Option<Vec<usize>> {
        let (model, _) = self.shared.model().ok()?;
        let mut out: Vec<usize> = model.reads.iter().chain(&model.reads_carried).filter_map(|n| self.shared.names.iter().position(|m| m == n)).collect();
        out.extend(self.frame.iter().chain(self.supports.iter().flat_map(|s| std::iter::once(&s.load).chain(&s.given))).flat_map(|f| f.1.iter().copied()));
        Some(out)
    }

    fn steps(&self, params: &[f64], span: (f64, f64)) -> Option<Result<Steps, Refused>> {
        Some(self.shared.model().map(|(m, _)| self.served(params, |s| m.steps_for(span, s))))
    }

    fn band(&self, params: &[f64], t: f64, span: Option<(f64, f64)>) -> Option<(Vec<f64>, Vec<f64>)> {
        let (model, _) = self.shared.model().ok()?;
        let (m, shakes) = self.read(model, params, t, span);
        if model.reaction_loss_unknown(self.index, &m).is_some() {
            let (centre, _) = self.values(&m, params, t).ok()?;
            return Some((vec![f64::INFINITY; centre.len()], centre));
        }
        let coupled = self.coupled(model, &m, params, t, span, |b| b.1);
        if shakes.is_empty() && coupled.iter().flatten().all(|x| *x == 0.0) {
            return None;
        }
        let (centre, map) = self.values(&m, params, t).ok()?;
        let (force, moment) = shaken_band(&shakes, self.origin(&m, params, t, map.is_some()));
        Some((with_coupled(spread(map.as_deref(), force, moment), &coupled), centre))
    }

    fn error(&self, params: &[f64], t: f64) -> Option<Vec<f64>> {
        let (model, _) = self.shared.model().ok()?;
        let m = model.at(t);
        let (_, map) = self.values(&m, params, t).ok()?;
        let (force, moment) = model.reaction_rounding(self.index, &m, self.origin(&m, params, t, map.is_some()));
        let mass = match &map {
            None => m.mass_reach(self.index, &self.frame_at(&m, params, t)).to_vec(),
            Some(map) => m.mass_reach_mapped(self.index, &map.iter().flatten().copied().collect::<Vec<_>>()),
        };
        let widths: Vec<f64> = spread(map.as_deref(), force, moment).iter().zip(mass).map(|(r, x)| ink_core::interval::add_up(*r, x)).collect();
        let widths = with_coupled(widths, &self.coupled(model, &m, params, t, model.span, |b| b.0));
        widths.iter().any(|x| *x != 0.0).then_some(widths)
    }

    fn note(&self) -> Option<String> {
        let parts: Vec<(split::Carries, &str)> = self.supports.iter().map(|s| (s.carries, s.rating.as_str())).collect();
        let guides: Vec<&str> = self.supports.iter().filter(|s| s.carries == split::Carries::Guide).map(|s| s.path.as_str()).collect();
        let table = split::table(&parts).then(|| format!("the shares of {} {}", guides.join(", "), split::TABLE));
        let Some(Ok((model, _))) = self.shared.model.get() else { return table };
        let r = &model.reactions[self.index];
        let with = (!r.moves_with.is_empty()).then(|| {
            format!(
                "the reaction of {} sums, unseparated, what these bodies exert on what it carries: they move with it but are not placed on its frames \
                 (moves_with): {}; it is not the joint's load alone",
                r.path,
                r.moves_with.join(", ")
            )
        });
        let line = (self.drive.is_some_and(|d| !d.turn)
            && self.supports.iter().any(|s| s.carries == split::Carries::Guide)
            && !self.supports.iter().any(|s| s.carries == split::Carries::Axial)
            && !model.coupled(self.index))
        .then(|| {
            "the slide's drive is taken along its axis through its joint frame's origin: a belt or screw pulling h from there moves h times its force \
                 of the carriages' pitch and yaw moments onto them (name the screw's nut on its line to have it counted); a carriage's moments are about \
                 its load frame, on its rail under its centre, not its ball tracks' height"
                .to_string()
        });
        let pulled = unseparated(model).filter(|_| model.coupled(self.index));
        let fixed = model.fixed_reaches(self.index).then(|| FIXED_SHORTFALL.to_string());
        let loose = model.bears_unpaired(self.index).then(|| UNPAIRED.to_string());
        let notes: Vec<String> =
            with.into_iter().chain(line).chain(pulled).chain(table).chain(fixed).chain(loose).chain(model.spin_centre_note(self.index)).chain(model.moved_by_t_note()).collect();
        (!notes.is_empty()).then(|| notes.join("; "))
    }
}

fn spread(map: Option<&[[[f64; 6]; 6]]>, force: f64, moment: f64) -> Vec<f64> {
    match map {
        None => [force; 3].into_iter().chain([moment; 3]).collect(),
        Some(map) => map.iter().flatten().map(|row| spread_row(row, force, moment)).collect(),
    }
}

fn with_coupled(mut widths: Vec<f64>, coupled: &[[f64; 6]]) -> Vec<f64> {
    widths.iter_mut().zip(coupled.iter().flatten()).for_each(|(w, c)| *w = ink_core::interval::add_up(*w, *c));
    widths
}

fn spread_row(row: &[f64; 6], force: f64, moment: f64) -> f64 {
    ink_core::interval::sum_up((0..6).map(|j| model::times_up(row[j].abs(), if j < 3 { force } else { moment })))
}

impl Reacting {
    fn coupled(&self, model: &Model, m: &Moment, params: &[f64], t: f64, span: Option<(f64, f64)>, which: fn((f64, f64)) -> f64) -> Vec<[f64; 6]> {
        if self.supports.is_empty() {
            return Vec::new();
        }
        split::coupled_widths(&self.parts(model, m, params, t, false), |path| which(model.coupled_band(path, m, span)))
    }

    fn frame_at(&self, m: &Moment, params: &[f64], t: f64) -> [f64; 12] {
        match &self.frame {
            Some((frame, _)) => frame.each_ref().map(|n| n.at(&Ctx::new(t, params.to_vec()))),
            None => m.reactions[self.index].frame,
        }
    }

    fn origin(&self, m: &Moment, params: &[f64], t: f64, mapped: bool) -> V3 {
        let frame = if mapped { m.reactions[self.index].frame } else { self.frame_at(m, params, t) };
        [frame[9], frame[10], frame[11]]
    }

    fn read(&self, model: &Model, params: &[f64], t: f64, span: Option<(f64, f64)>) -> (Arc<Moment>, Vec<(f64, f64, V3)>) {
        match span {
            Some(s) if s.0 <= t && t <= s.1 => self.served(params, |serve| model.shaken(s, Some(serve), self.index, t)),
            _ => (model.at(t), model.unknown_at(self.index, t)),
        }
    }

    fn served<T>(&self, params: &[f64], f: impl FnOnce(&Serve) -> T) -> T {
        let followed = self.frame.as_ref().or(self.supports.first().map(|s| s.given.as_ref().unwrap_or(&s.load)));
        let frame = |t: f64| -> [f64; 12] {
            let ctx = Ctx::new(t, params.to_vec());
            followed.map_or([0.0; 12], |(fr, _)| fr.each_ref().map(|n| n.at(&ctx)))
        };
        let serve = Serve { reaction: self.index, claim: self.claim, frame: followed.map(|_| &frame as &(dyn Fn(f64) -> [f64; 12] + Sync)) };
        f(&serve)
    }

    fn values(&self, m: &Moment, params: &[f64], t: f64) -> Result<(Vec<f64>, Option<Vec<[[f64; 6]; 6]>>), String> {
        if self.supports.is_empty() {
            let (f, mo) = self.wrench(m, params, t);
            return Ok((f.into_iter().chain(mo).collect(), None));
        }
        let model = &self.shared.model()?.0;
        let parts = self.parts(model, m, params, t, false);
        let (shares, map, _) = split::split_located(&m.reactions[self.index], &parts, self.drive, self.named).map_err(|why| format!("its split among its supports: {why}"))?;
        Ok((shares.into_iter().flatten().collect(), Some(map)))
    }

    fn parts<'a>(&'a self, model: &Model, m: &Moment, params: &[f64], t: f64, in_load_frame: bool) -> Vec<split::Part<'a>> {
        let ctx = Ctx::new(t, params.to_vec());
        let at = |f: &(Arc<[Num; 12]>, Vec<usize>)| f.0.each_ref().map(|n| n.at(&ctx));
        self.supports
            .iter()
            .map(|s| {
                let load = at(&s.load);
                split::Part {
                    path: &s.path,
                    carries: s.carries,
                    pulls: s.pulls,
                    load,
                    given: if in_load_frame { load } else { s.given.as_ref().map_or(load, at) },
                    coupled: model.coupled_on(&s.path, m),
                    rating: &s.rating,
                }
            })
            .collect()
    }

    fn wrench(&self, m: &Moment, params: &[f64], t: f64) -> (V3, V3) {
        let w = &m.reactions[self.index];
        match &self.frame {
            Some((frame, _)) => {
                let ctx = Ctx::new(t, params.to_vec());
                w.in_frame(&frame.each_ref().map(|n| n.at(&ctx)))
            }
            None => w.local(),
        }
    }
}

pub struct Divided {
    pub path: String,
    pub supports: Vec<String>,
    pub locates: Vec<bool>,
    pub guides: Vec<bool>,
    by: Reacting,
}

pub fn divided(doc: &Doc) -> Vec<Divided> {
    let mut out: Vec<Divided> = Vec::new();
    for by in doc.forms::<Reacting>().filter(|r| !r.supports.is_empty()) {
        let (path, supports) = (by.shared.reactions[by.index].clone(), by.supports.iter().map(|s| s.path.clone()).collect::<Vec<_>>());
        if !out.iter().any(|d| d.path == path && d.supports == supports) {
            let locates = by.supports.iter().map(|s| s.carries == split::Carries::Radial && s.pulls).collect();
            let guides = by.supports.iter().map(|s| s.carries == split::Carries::Guide).collect();
            out.push(Divided { path, supports, locates, guides, by: by.clone() });
        }
    }
    out
}

impl Divided {
    pub fn shares(&self, run: &command::Read, t: f64, params: &[f64]) -> Option<Result<(Vec<[f64; 6]>, Option<f64>), String>> {
        let index = run.model.reactions.iter().position(|r| r.path == self.path)?;
        let m = run.model.at(t);
        if let Some(why) = run.model.reaction_refused_lossless(index, &m) {
            return Some(Err(why.why));
        }
        let parts = self.by.parts(&run.model, &m, params, t, true);
        Some(
            split::split_located(&m.reactions[index], &parts, self.by.drive, true)
                .map(|(shares, _, thrust)| (shares, thrust.map(|t| t.0)))
                .map_err(|why| format!("its split among its supports: {why}")),
        )
    }

    pub fn share_moves(&self, run: &command::Read, t: f64, params: &[f64]) -> Vec<(Vec<[f64; 6]>, f64)> {
        let Some(index) = run.model.reactions.iter().position(|r| r.path == self.path) else { return Vec::new() };
        let m = run.model.at(t);
        let parts = self.by.parts(&run.model, &m, params, t, true);
        let w = &m.reactions[index];
        let Ok((base, _, thrust)) = split::split_located(w, &parts, self.by.drive, true) else { return Vec::new() };
        let o = [w.frame[9], w.frame[10], w.frame[11]];
        m.mass_w[index]
            .iter()
            .filter_map(|(df, dm)| {
                if !model::known_change(df, dm) {
                    return Some((vec![[f64::INFINITY; 6]; base.len()], f64::INFINITY));
                }
                let moved = model::Wrench::of(std::array::from_fn(|k| w.force[k] + df[k]), std::array::from_fn(|k| w.moment[k] + dm[k]), w.frame);
                let (shares, ..) = split::split_located(&moved, &parts, self.by.drive, true).ok()?;
                let d = shares.iter().zip(&base).map(|(a, b)| std::array::from_fn(|i| a[i] - b[i])).collect();
                Some((d, thrust_move(thrust.as_ref().map(|t| &t.1), o, df, dm)))
            })
            .collect()
    }
}

fn thrust_move(row: Option<&[f64; 6]>, o: [f64; 3], df: &[f64; 3], dm: &[f64; 3]) -> f64 {
    row.map_or(0.0, |row| {
        let odf = ink_core::v3::cross(o, *df);
        (0..3).map(|k| row[k] * df[k] + row[3 + k] * (dm[k] - odf[k])).sum::<f64>().abs()
    })
}

impl Divided {
    pub fn share_bounds(&self, run: &command::Read, t: f64, params: &[f64]) -> Option<[(Vec<[f64; 6]>, f64); 2]> {
        let index = run.model.reactions.iter().position(|r| r.path == self.path)?;
        let m = run.model.at(t);
        let parts = self.by.parts(&run.model, &m, params, t, true);
        let w = &m.reactions[index];
        let (_, map, thrust) = split::split_located(w, &parts, self.by.drive, true).ok()?;
        let o = [w.frame[9], w.frame[10], w.frame[11]];
        let spread = |(force, moment): (f64, f64), which: fn((f64, f64)) -> f64| {
            let coupled = split::coupled_widths(&parts, |path| which(run.model.coupled_band(path, &m, run.span)));
            let shares = map.iter().zip(&coupled).map(|(rows, c)| std::array::from_fn(|i| ink_core::interval::add_up(spread_row(&rows[i], force, moment), c[i]))).collect();
            (shares, thrust.map_or(force, |(_, row)| spread_row(&row, force, moment)))
        };
        Some([spread(run.model.reaction_rounding(index, &m, o), |b| b.0), spread(shaken_at(run, index, t, o), |b| b.1)])
    }
}

pub fn reaction_band(run: &command::Read, path: &str, t: f64, local: Option<&[f64; 12]>) -> (f64, f64) {
    use ink_core::interval::add_up;
    let Some((r, o)) = about(run, path, t, local) else { return (0.0, 0.0) };
    let (rf, rm) = reaction_rounding(run, path, t, local);
    let (sf, sm) = shaken_at(run, r, t, o);
    (add_up(rf, sf), add_up(rm, sm))
}

pub fn reaction_rounding(run: &command::Read, path: &str, t: f64, local: Option<&[f64; 12]>) -> (f64, f64) {
    let Some((r, o)) = about(run, path, t, local) else { return (0.0, 0.0) };
    run.model.reaction_rounding(r, &run.model.at(t), o)
}

fn about(run: &command::Read, path: &str, t: f64, local: Option<&[f64; 12]>) -> Option<(usize, V3)> {
    let r = run.model.reactions.iter().position(|r| r.path == path)?;
    let frame = run.model.at(t).reactions[r].frame;
    Some((
        r,
        match local {
            Some(l) => std::array::from_fn(|i| frame[3 * i] * l[9] + frame[3 * i + 1] * l[10] + frame[3 * i + 2] * l[11] + frame[9 + i]),
            None => [frame[9], frame[10], frame[11]],
        },
    ))
}

pub fn reaction_moves(run: &command::Read, path: &str, t: f64, local: Option<&[f64; 12]>) -> Vec<([f64; 3], [f64; 3])> {
    let Some(index) = run.model.reactions.iter().position(|r| r.path == path) else { return Vec::new() };
    let m = run.model.at(t);
    let frame = m.reactions[index].frame;
    m.mass_w[index]
        .iter()
        .map(|(df, dm)| {
            if !model::known_change(df, dm) {
                return ([f64::INFINITY; 3], [f64::INFINITY; 3]);
            }
            let w = model::Wrench::of(*df, *dm, frame);
            match local {
                Some(l) => w.in_local(l),
                None => w.local(),
            }
        })
        .collect()
}

pub fn reaction_bound(run: &command::Read, path: &str, t: f64) -> (f64, f64) {
    let Some(r) = run.model.reactions.iter().position(|r| r.path == path) else { return (0.0, 0.0) };
    let frame = run.model.at(t).reactions[r].frame;
    shaken_at(run, r, t, [frame[9], frame[10], frame[11]])
}

fn shaken_at(run: &command::Read, r: usize, t: f64, o: V3) -> (f64, f64) {
    let shakes = match run.span {
        Some(span) => run.model.shaken(span, None, r, t).1,
        None => run.model.unknown_at(r, t),
    };
    shaken_band(&shakes, o)
}

pub(crate) fn shaken_band(shakes: &[(f64, f64, [f64; 3])], o: [f64; 3]) -> (f64, f64) {
    use ink_core::interval::{add_up, sum_up};
    let far = |p: [f64; 3]| model::arm(p, o);
    (sum_up(shakes.iter().map(|s| s.0)), sum_up(shakes.iter().map(|&(f, mo, p)| add_up(mo, model::times_up(f, far(p))))))
}

impl Divided {
    pub fn books(&self, run: &command::Read, t: f64, params: &[f64]) -> Option<Result<([[f64; 3]; 4], Option<(bool, [f64; 3])>), String>> {
        let index = run.model.reactions.iter().position(|r| r.path == self.path)?;
        let (shares, _) = match self.shares(run, t, params)? {
            Ok(found) => found,
            Err(why) => return Some(Err(why)),
        };
        let m = run.model.at(t);
        let ctx = Ctx::new(t, params.to_vec());
        let (mut force, mut moment) = ([0.0; 3], [0.0; 3]);
        for (s, share) in self.by.supports.iter().zip(&shares) {
            let f = s.load.0.each_ref().map(|n| n.at(&ctx));
            let turn = |v: [f64; 3]| -> [f64; 3] { std::array::from_fn(|i| f[3 * i] * v[0] + f[3 * i + 1] * v[1] + f[3 * i + 2] * v[2]) };
            let (fw, mw, o) = (turn([share[0], share[1], share[2]]), turn([share[3], share[4], share[5]]), [f[9], f[10], f[11]]);
            let lever = [o[1] * fw[2] - o[2] * fw[1], o[2] * fw[0] - o[0] * fw[2], o[0] * fw[1] - o[1] * fw[0]];
            for i in 0..3 {
                force[i] += fw[i];
                moment[i] += mw[i] + lever[i];
            }
        }
        let needed = &m.reactions[index];
        let axis = self.by.drive.map(|d| (d.turn, [needed.frame[d.axis], needed.frame[3 + d.axis], needed.frame[6 + d.axis]]));
        Some(Ok(([force, needed.force, moment, needed.moment], axis)))
    }

    pub fn given(&self, run: &command::Read, t: f64, params: &[f64], k: usize) -> Option<[f64; 6]> {
        self.shares(run, t, params)?.ok().map(|(shares, _)| shares[k])
    }
}

pub fn reaction(run: &command::Read, path: &str, t: f64) -> Option<Result<([f64; 3], [f64; 3]), String>> {
    let index = run.model.reactions.iter().position(|r| r.path == path)?;
    let m = run.model.at(t);
    Some(match run.model.reaction_refused_lossless(index, &m) {
        Some(why) => Err(why.why),
        None => Ok(m.reactions[index].local()),
    })
}

pub fn placement_at(doc: &Doc, x: &Xf, ctx: &Ctx) -> [f64; 12] {
    std::array::from_fn(|k| Num::of(&doc.g, if k < 9 { x.r[k / 3][k % 3] } else { x.t[k - 9] }).at(ctx))
}

pub fn reaction_in(run: &command::Read, path: &str, t: f64, local: &[f64; 12]) -> Option<Result<([f64; 3], [f64; 3]), String>> {
    let index = run.model.reactions.iter().position(|r| r.path == path)?;
    let m = run.model.at(t);
    Some(match run.model.reaction_refused_lossless(index, &m) {
        Some(why) => Err(why.why),
        None => Ok(m.reactions[index].in_local(local)),
    })
}

const UNPAIRED: &str = "a routed belt's loss is friction at the parts power enters it by (DYNAMICS.md, Couplings), in the reactions carrying them; \
     what reacts it through the belt's other parts' supports, shares the belt's bending sets, is not found and not in them";

#[cfg(test)]
mod tests {
    use super::*;
    use crate::split::{Carries, Drive, Part, split_located};

    #[test]
    fn a_thrust_about_nothing_moves_by_the_whole_change() {
        const I: [f64; 12] = [1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0];
        let on_axis = |z: f64| {
            let mut f = I;
            f[11] = z;
            f
        };
        let bearings: Vec<Part<'static>> =
            [0.0, 80.0].iter().map(|&z| Part { path: "b", carries: Carries::Radial, pulls: true, load: on_axis(z), given: on_axis(z), coupled: None, rating: "608" }).collect();
        let turn = Some(Drive { turn: true, axis: 2 });
        let w = model::Wrench::of([0.0, -100.0, 1e-10], [4000.0, 0.0, 0.0], I);
        let (_, _, thrust) = split_located(&w, &bearings, turn, true).unwrap();
        let (df, dm) = ([0.0, 0.0, -2e-10], [0.0; 3]);
        let moved = model::Wrench::of([0.0, -100.0, 1e-10 - 2e-10], [4000.0, 0.0, 0.0], I);
        let (_, _, after) = split_located(&moved, &bearings, turn, true).unwrap();
        assert_eq!(after.unwrap().0 - thrust.unwrap().0, 0.0, "the sizes' difference is none");
        let by = thrust_move(thrust.as_ref().map(|t| &t.1), [0.0; 3], &df, &dm);
        assert!((by - 2e-10).abs() < 1e-20, "{by:e}");
    }
}
