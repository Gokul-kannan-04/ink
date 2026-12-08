use super::budget::{Budget, SAMPLED_PER_CELL, box_area, ladder, view_floor, work};
use super::target::bounded_local;
use crate::{Arc, Args, CliView, HashMap, InkError, Instant, Item, Mesh, Rigid, Session, Tape, V3, json, max_extent, measured, mesh, n, paint, union_bounds};
use ink::lang::look::Look;
use ink::view::Local;

pub struct Meshed {
    pub label: String,
    pub mesh: Arc<Mesh>,
    pub colors: Arc<Vec<[f32; 3]>>,
    pub normals: Arc<Vec<[f32; 3]>>,
    pub paint_at: Arc<Vec<V3>>,
    pub quality: Arc<Quality>,
    pub place: Option<Rigid>,
    pub off: f64,
}

pub struct Quality {
    pub res: f64,
    pub tol: f64,
    pub uniform_triangles: usize,
    pub moved: f64,
    pub deviation: Option<ink::simplify::Deviation>,
    pub unresolved: mesh::Unresolved,
}

impl Meshed {
    pub(super) fn world(&self) -> Mesh {
        match &self.place {
            None => (*self.mesh).clone(),
            Some(rg) => Mesh { verts: self.mesh.verts.iter().map(|&v| rg.apply(v)).collect(), tris: self.mesh.tris.clone() },
        }
    }

    pub(super) fn world_point(&self, p: V3) -> V3 {
        self.place.map_or(p, |r| r.apply(p))
    }
}

pub struct MeshHow {
    pub div: f64,
    pub tol_per_res: f64,
    pub measure: bool,
    pub budget: f64,
    pub by_area: bool,
    pub finest: f64,
    pub seen: bool,
    /// Re-mesh only unresolved region boxes in the refinement loop. Render only:
    /// patch seams would read as false crease edges in a drawing export, and
    /// measured deviations must come from one uniform mesh. Never enable
    /// for export/drawing paths.
    pub local_refine: bool,
}

pub(super) fn mesh_items(s: &mut Session, a: &Args, items: &[Item], how: MeshHow) -> Result<(Vec<Meshed>, Option<Budget>), InkError> {
    let plan = plan_meshes(s, a, items, &how)?;
    make_meshes(s, a, plan, &how)
}

pub struct Plan {
    pub jobs: Vec<(Item, usize)>,
    pub boxes: Vec<(V3, V3, f64, Option<f64>)>,
    pub times: Vec<f64>,
    pub targets: Vec<(String, usize, Option<Rigid>, Option<(Local, V3, V3)>)>,
    pub frames: Option<Box<dyn Fn(&[(usize, usize, usize, f64)]) -> f64>>,
    pub res: Option<f64>,
    pub coarsest: f64,
    div: f64,
    floor: f64,
    seen: bool,
}

impl Plan {
    pub fn own(&self, lo: V3, hi: V3) -> f64 {
        let h = match self.seen {
            true => (box_area(lo, hi) / (6.0 * self.div * self.div)).sqrt(),
            false => (max_extent(lo, hi) / self.div).max(self.floor),
        };
        h.min(self.coarsest)
    }
}

pub fn plan_meshes(s: &mut Session, a: &Args, items: &[Item], how: &MeshHow) -> Result<Plan, InkError> {
    let res = a.cell("res")?;
    let coarsest = a.cell("max-res")?.unwrap_or(f64::INFINITY);
    let tol = a.f64("accuracy")?;
    if tol.is_some_and(|t| !(t >= 0.0 && t.is_finite())) {
        return Err(InkError::msg("--accuracy must be 0 (uniform) or positive and finite"));
    }
    let moves = |s: &Session, it: &Item| it.instance.as_ref().is_some_and(|(_, xf)| ink::claims::reads_t(s, &xf.r.iter().flatten().chain(&xf.t).copied().collect::<Vec<_>>()));
    let moments = match how.seen && items.iter().any(|it| moves(s, it)) {
        true => motion(s)?.1,
        false => vec![],
    };
    let locals: Vec<Option<(u32, Rigid, Option<Local>)>> = items
        .iter()
        .map(|it| {
            let local = bounded_local(s, it)?;
            Ok(match (s.rigid(it, &moments), local) {
                (Some(_), Some(l)) => Some((l.shape, l.at, Some(l))),
                (Some((body, rg)), None) if how.seen => {
                    let shape = s.doc.body(&body).unwrap().shape;
                    s.whole(shape).then_some((shape, rg, None))
                }
                _ => None,
            })
        })
        .collect::<Result<_, InkError>>()?;
    let bounds: Vec<Option<(V3, V3, f64)>> = items
        .iter()
        .zip(&locals)
        .map(|(it, l)| {
            let result = match l {
                Some((shape, rg, _)) if how.seen => s.bounds_checked(*shape).map(|b| {
                    b.map(|(lo, hi, h)| {
                        let (a, b) = rg.aabb(lo, hi);
                        (a, b, h)
                    })
                }),
                _ => s.item_bounds_checked(it).map(|b| b.0),
            };
            result.map_err(|_| InkError::bounds_stopped(&it.label))
        })
        .collect::<Result<_, _>>()?;
    let all: Vec<(V3, V3, f64)> = bounds.iter().flatten().copied().collect();
    let empty = || {
        let names: Vec<&str> = items.iter().map(|it| it.label.as_str()).collect();
        InkError {
            hint: Some("a shape is empty where nothing is inside it: a max (intersection) of shapes that do not overlap, say; a union is their min".into()),
            ..InkError::msg(format!("nothing to mesh: every target is empty ({})", names.join(", ")))
        }
    };
    let Some((ulo, uhi)) = union_bounds(&all) else { return Err(empty()) };
    let floor = if how.seen { 0.0 } else { max_extent(ulo, uhi) / (8.0 * how.div) };
    let mut plan = Plan { jobs: Vec::new(), boxes: Vec::new(), times: Vec::new(), targets: Vec::new(), frames: None, res, coarsest, div: how.div, floor, seen: how.seen };
    let mut shared: HashMap<(String, u64), usize> = HashMap::new();
    for (k, ((it, b), l)) in items.iter().zip(&bounds).zip(&locals).enumerate() {
        let Some((lo, hi, _)) = *b else { continue };
        let h = res.unwrap_or(plan.own(lo, hi));
        let cells = max_extent(lo, hi) / h;
        if cells > 20000.0 {
            return Err(InkError::msg(format!("--res {h} gives {cells:.0} cells across '{}'; the limit is 20000", it.label)));
        }
        if let Some((shape, rg, local)) = *l {
            let body = it.instance.as_ref().unwrap().0.clone();
            let Some((llo, lhi, _)) = s.bounds(shape) else { continue };
            let h = res.unwrap_or(plan.own(llo, lhi));
            let j = *shared.entry((body.clone(), h.to_bits())).or_insert_with(|| {
                plan.jobs.push((Item { label: body.clone(), shape, attrs: it.attrs.clone(), instance: None, links: Vec::new() }, k));
                plan.boxes.push((llo, lhi, h, None));
                plan.jobs.len() - 1
            });
            plan.targets.push((it.label.clone(), j, Some(rg), local.map(|l| (l, llo, lhi))));
            continue;
        }
        plan.jobs.push((Item { label: it.label.clone(), shape: s.doc.placed_field(it), attrs: s.doc.placed_attrs(it), instance: None, links: it.links.clone() }, k));
        plan.boxes.push((lo, hi, h, None));
        plan.targets.push((it.label.clone(), plan.jobs.len() - 1, None, None));
    }
    if plan.targets.is_empty() {
        return Err(empty());
    }
    plan.times = vec![1.0; plan.jobs.len()];
    Ok(plan)
}

pub fn make_meshes(s: &mut Session, a: &Args, plan: Plan, how: &MeshHow) -> Result<(Vec<Meshed>, Option<Budget>), InkError> {
    let (res, coarsest, tol) = (plan.res, plan.coarsest, a.f64("accuracy")?);
    let Plan { jobs, mut boxes, times, targets, frames, div, .. } = plan;
    use rayon::prelude::*;
    let sized = how.seen && res.is_none();
    let areas: Vec<f64> = match sized {
        true => {
            let fields: Vec<Arc<Tape>> = jobs.iter().map(|(it, _)| Arc::new(Tape::new(&s.doc.g, it.shape))).collect();
            fields.par_iter().zip(&boxes).map(|(t, b)| ink::seen::surface(t, &s.ctx, b.0, b.1)).collect()
        }
        false => vec![0.0; jobs.len()],
    };
    if sized && how.by_area {
        for (b, &area) in boxes.iter_mut().zip(&areas).filter(|(_, a)| **a > 0.0) {
            b.2 = b.2.min((area / (6.0 * div * div)).sqrt());
        }
    }
    let at_1: Vec<f64> = areas.iter().zip(&boxes).zip(&times).map(|((&area, b), t)| t * SAMPLED_PER_CELL * if area > 0.0 { area } else { box_area(b.0, b.1) }).collect();
    let parts: Vec<(f64, f64, f64)> = (0..jobs.len()).map(|j| (at_1[j], boxes[j].2, times[j])).collect();
    let floor = if sized { view_floor(&parts) } else { 0.0 };
    if sized {
        for (b, p) in boxes.iter_mut().zip(&parts) {
            b.2 = ladder(p.1.max(floor * p.2.cbrt())).min(coarsest);
        }
    }
    let plan: Vec<(String, usize, Option<Rigid>, f64)> =
        targets.into_iter().map(|(label, j, place, local)| (label, j, place, local.map_or(0.0, |(l, lo, hi)| l.off(lo, hi, 2.0 * boxes[j].2)))).collect();
    let tapes: Vec<Arc<Tape>> = jobs.iter().zip(&boxes).map(|((it, _), &(lo, hi, h, _))| tape_of(s, it, lo, hi, h)).collect();
    let paints: Vec<Vec<Arc<Tape>>> = jobs.iter().map(|(it, _)| paint_tapes(s, &it.attrs)).collect();
    let ctx = &s.ctx;
    let labels: Vec<&str> = jobs.iter().map(|(it, _)| it.label.as_str()).collect();
    let free = |j: usize| sized && tol.is_none() && boxes[j].2 < coarsest;
    let limit = |j: usize, h: f64| {
        let planned = at_1[j] / (h * h);
        match how.seen {
            true => mesh::Limit { bricks: mesh::Limit::bricks_for(how.budget), search: mesh::Limit::samples_for(planned.min(how.budget)) },
            false => mesh::Limit { bricks: usize::MAX, search: mesh::Limit::samples_for(planned) },
        }
    };
    let seen_how = |j: usize, h: f64| ink::seen::How { res: h, limit: limit(j, h), tol, tol_per_res: how.tol_per_res, bend: boxes[j].3, export: !how.seen };
    let mesh = |j: usize, h: f64| {
        let (lo, hi, _, _) = boxes[j];
        let v = drawn(&tapes[j], &paints[j], ctx, lo, hi, seen_how(j, h), labels[j]);
        let cost = work(&v);
        let mut m = viewed(v);
        if how.measure {
            measure(&m.0, &mut m.2, &tapes[j], ctx, lo);
        }
        (m, cost)
    };
    let mut total = REPORTED.load(std::sync::atomic::Ordering::Relaxed) + jobs.len();
    if how.seen {
        ink::claims::progress(json!({"total": total, "of": "meshes", "kept": true}));
    }
    let first: Vec<_> = (0..jobs.len()).into_par_iter().map(|j| mesh(j, boxes[j].2)).collect();
    let mut spent: f64 = first.iter().map(|m| m.1).sum();
    let mut own: Vec<f64> = first.iter().map(|m| m.1).collect();
    let mut made: Vec<(Mesh, Vec<[f32; 3]>, Quality, Vec<V3>)> = first.into_iter().map(|m| m.0).collect();
    if how.seen && res.is_none() && tol.is_none() {
        loop {
            let live: Vec<(usize, usize, usize, f64)> =
                (0..jobs.len()).filter(|&j| times[j] > 1.0).map(|j| (j, made[j].2.uniform_triangles, made[j].0.tris.len(), own[j])).collect();
            let frames = match &frames {
                Some(f) if !live.is_empty() => f(&live),
                _ => 0.0,
            };
            let mut room = how.budget - spent - frames;
            let mut again: Vec<(usize, f64, f64, f64)> = (0..jobs.len())
                .filter_map(|j| {
                    let q = &made[j].2;
                    let u = &q.unresolved;
                    let target = ladder(u.thinnest.min(q.res) / 2f64.powf(0.25)).max(how.finest).max(ladder(max_extent(boxes[j].0, boxes[j].1) / 20000.0));
                    let h = ladder(q.res / 2f64.powf(0.25)).max(target);
                    let drawn = 2.0 * (2.0 * u.material as f64 + u.undecided as f64 + u.seams as f64) * q.res * q.res;
                    let wanted = u.thinnest > 0.0;
                    (free(j) && wanted && u.refused == 0.0 && h < q.res).then(|| (j, h, (times[j] * own[j] * (q.res / h).powi(2)).max(at_1[j] / (h * h)), drawn))
                })
                .collect();
            again.sort_by(|a, b| (a.2 / a.3).total_cmp(&(b.2 / b.3)));
            again.retain(|&(_, _, more, _)| {
                more <= room && {
                    room -= more;
                    true
                }
            });
            if again.is_empty() {
                break;
            }
            total += again.len();
            ink::claims::progress(json!({"total": total, "of": "meshes", "kept": true}));
            let finer: Vec<_> = again
                .par_iter()
                .map(|&(j, h, _, _)| {
                    if how.local_refine && !how.measure {
                        let (lo, hi, _, _) = boxes[j];
                        let (old_mesh, old_normals, old_q, old_paint) = &made[j];
                        let expand = 2.0 * old_q.res;
                        let subs: Vec<(V3, V3)> = old_q
                            .unresolved
                            .regions
                            .iter()
                            .map(|r| (std::array::from_fn(|a| (r.lo[a] - expand).max(lo[a])), std::array::from_fn(|a| (r.hi[a] + expand).min(hi[a]))))
                            .filter(|(slo, shi)| slo.iter().zip(shi).all(|(l, h)| l < h))
                            .collect();
                        if subs.is_empty() {
                            (j, mesh(j, h))
                        } else {
                            let inside = |p: V3| subs.iter().any(|(slo, shi)| (0..3).all(|a| p[a] >= slo[a] && p[a] <= shi[a]));
                            let mut verts = old_mesh.verts.clone();
                            let mut normals = old_normals.clone();
                            let mut paint_at = old_paint.clone();
                            let mut tris: Vec<[u32; 3]> = old_mesh
                                .tris
                                .iter()
                                .copied()
                                .filter(|t| {
                                    let c = std::array::from_fn(|a| (old_mesh.verts[t[0] as usize][a] + old_mesh.verts[t[1] as usize][a] + old_mesh.verts[t[2] as usize][a]) / 3.0);
                                    !inside(c)
                                })
                                .collect();
                            let mut cost = 0.0;
                            let mut unresolved = mesh::Unresolved::default();
                            for (slo, shi) in &subs {
                                let v = drawn(&tapes[j], &paints[j], ctx, *slo, *shi, seen_how(j, h), labels[j]);
                                cost += work(&v);
                                let (m, n, q, p) = viewed(v);
                                unresolved = merge_unresolved(&unresolved, &q.unresolved);
                                let off = verts.len() as u32;
                                verts.extend(m.verts);
                                normals.extend(n);
                                paint_at.extend(p);
                                tris.extend(m.tris.iter().map(|t| t.map(|i| i + off)));
                            }
                            let quality = Quality { res: h, tol: old_q.tol, uniform_triangles: tris.len(), moved: old_q.moved, deviation: None, unresolved };
                            (j, ((Mesh { verts, tris }, normals, quality, paint_at), cost))
                        }
                    } else {
                        (j, mesh(j, h))
                    }
                })
                .collect();
            for (j, (m, c)) in finer {
                spent += c;
                (made[j], own[j]) = (m, c);
            }
        }
    }
    let budget = sized.then(|| Budget {
        jobs: plan.iter().map(|p| (p.0.clone(), p.1)).collect(),
        names: (0..jobs.len()).map(|j| plan.iter().find(|p| p.1 == j).map_or(jobs[j].0.label.clone(), |p| p.0.clone())).collect(),
        made: made.iter().zip(&times).map(|(m, t)| (m.2.res, t * m.2.uniform_triangles as f64)).collect(),
        parts,
        frames: vec![None; jobs.len()],
        floor,
        boxes: boxes.clone(),
        spent,
    });
    let made: Vec<(Arc<Mesh>, Arc<Vec<[f32; 3]>>, Arc<Vec<[f32; 3]>>, Arc<Vec<V3>>, Arc<Quality>)> = made
        .into_iter()
        .zip(&jobs)
        .map(|((m, normals, q, at), (it, k))| {
            let colors = s.colors(it, &at, *k);
            (Arc::new(m), Arc::new(colors), Arc::new(normals), Arc::new(at), Arc::new(q))
        })
        .collect();
    let palette = |k: usize| ink::lang::look::PALETTE[k % ink::lang::look::PALETTE.len()];
    let unpainted: Vec<bool> = jobs.iter().map(|(it, _)| ink::lang::look::Look::of(&it.attrs).color.is_none()).collect();
    Ok((
        plan.into_iter()
            .enumerate()
            .map(|(k, (label, j, place, off))| {
                let (mesh, mut colors, normals, paint_at, quality) = made[j].clone();
                if unpainted[j] {
                    colors = Arc::new(vec![palette(k); colors.len()]);
                }
                Meshed { label, mesh, colors, normals, paint_at, quality, place, off }
            })
            .collect(),
        budget,
    ))
}

pub fn drawn(tape: &Arc<Tape>, paint: &[Arc<Tape>], ctx: &ink::eval::Ctx, lo: V3, hi: V3, how: ink::seen::How, label: &str) -> ink::seen::Viewed {
    let t = Instant::now();
    let v = ink::seen::mesh(tape, paint, ctx, lo, hi, how);
    reported(&format!("{label} at res {}", measured(how.res)), v.cached, t);
    v
}

/// Sum two unresolved reports (local-refine patches): counts add, regions
/// concat (largest first, capped at MAX_REGIONS), thinnest is the smallest
/// positive thickness found.
fn merge_unresolved(a: &mesh::Unresolved, b: &mesh::Unresolved) -> mesh::Unresolved {
    let thinnest = match (a.thinnest, b.thinnest) {
        (0.0, y) => y,
        (x, 0.0) => x,
        (x, y) => x.min(y),
    };
    let whole_within = match (a.whole_within, b.whole_within) {
        (0.0, y) => y,
        (x, 0.0) => x,
        (x, y) => x.min(y),
    };
    let mut regions = a.regions.clone();
    regions.extend(b.regions.iter().cloned());
    regions.sort_by_key(|r| std::cmp::Reverse(r.cells));
    regions.truncate(mesh::MAX_REGIONS);
    mesh::Unresolved {
        cells: a.cells + b.cells,
        material: a.material + b.material,
        thinnest,
        undecided: a.undecided + b.undecided,
        beside: a.beside + b.beside,
        away: a.away + b.away,
        at: a.at.or(b.at),
        searched: a.searched + b.searched,
        cost: a.cost + b.cost,
        refused: a.refused + b.refused,
        read: a.read + b.read,
        sampled: a.sampled + b.sampled,
        regions,
        seams: a.seams + b.seams,
        thinner_than: a.thinner_than.min(b.thinner_than),
        tapes: a.tapes + b.tapes,
        untried: a.untried + b.untried,
        whole: a.whole + b.whole,
        whole_within,
    }
}

fn viewed(v: ink::seen::Viewed) -> (Mesh, Vec<[f32; 3]>, Quality, Vec<V3>) {
    let q = Quality { res: v.res, tol: v.tol, uniform_triangles: v.uniform_triangles, moved: v.moved, deviation: None, unresolved: v.unresolved };
    (Mesh { verts: v.verts, tris: v.tris }, v.normals, q, v.paint_at)
}

pub fn paint_tapes(s: &Session, attrs: &ink::lang::Attrs) -> Vec<Arc<Tape>> {
    let fs = Look::of(attrs).channels().iter().flatten().copied().collect::<Vec<_>>();
    let spatial = |f: u32| s.doc.g.depends_on(f, |v| matches!(v, ink::graph::Var::X | ink::graph::Var::Y | ink::graph::Var::Z));
    fs.into_iter().filter(|&f| spatial(f)).map(|f| Arc::new(Tape::new(&s.doc.g, f))).collect()
}

pub fn looks(s: &Session, attrs: &ink::lang::Attrs, verts: &[V3]) -> Vec<[f32; 3]> {
    use ink::lang::look::{METALLIC, ROUGHNESS, TRANSMISSION};
    let look = Look::of(attrs);
    paint(s, [look.metallic, look.roughness, look.transmission], [METALLIC, ROUGHNESS, TRANSMISSION], verts)
}

pub fn tape_of(s: &mut Session, it: &Item, lo: V3, hi: V3, h: f64) -> Arc<Tape> {
    let f = s.doc.clip(it.shape, [lo[0] - h, lo[1] - h, lo[2] - h], [hi[0] + h, hi[1] + h, hi[2] + h]);
    Arc::new(Tape::new(&s.doc.g, f))
}

fn measure(m: &Mesh, q: &mut Quality, tape: &Arc<Tape>, ctx: &ink::eval::Ctx, lo: V3) {
    let h = q.res;
    let local = ink::octree::Local::new(tape, ctx, lo, 8.0 * h);
    let step = if q.tol > 0.0 { q.tol } else { h / 30.0 } / 4.0;
    q.deviation = Some(ink::simplify::deviation(&|p: &[V3]| local.eval(p), &|p: &[V3]| local.grads(p), m, h, step, 2.0 * h));
}

pub static REPORTED: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);

pub fn reported(what: &str, cached: bool, t: Instant) {
    REPORTED.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
    let status = if cached { "cached" } else { "made" };
    ink::claims::progress(json!({"done": what, "status": status, "ms": n(t.elapsed().as_secs_f64() * 1e3)}));
}

const MOTION_RATE: f64 = 30.0;
const MOTION_SAMPLES: (usize, usize) = (60, 1200);

pub fn span_times(span: (f64, f64), n: usize, (lo, hi): (usize, usize), rate: f64) -> Vec<f64> {
    let len = span.1 - span.0;
    let n = ((rate * len).ceil() as usize).clamp(lo, hi).min(n).max(1);
    (0..=n).map(|i| span.0 + len * i as f64 / n as f64).collect()
}

pub fn motion(s: &Session) -> Result<(Vec<f64>, Vec<ink::eval::Ctx>), InkError> {
    let times = span_times(s.doc.t_span.unwrap_or((0.0, 1.0)), usize::MAX, MOTION_SAMPLES, MOTION_RATE);
    let ctxs = times.iter().map(|&t| s.doc.ctx(&s.overrides, t).map_err(|e| InkError::msg(format!("at t = {t}: {e}")))).collect::<Result<_, _>>()?;
    Ok((times, ctxs))
}
