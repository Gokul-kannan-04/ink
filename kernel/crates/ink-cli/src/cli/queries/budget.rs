use super::mesh::MeshHow;
use crate::{HashMap, V3, max_extent, measured};

pub struct Budget {
    pub jobs: HashMap<String, usize>,
    pub names: Vec<String>,
    pub made: Vec<(f64, f64)>,
    pub parts: Vec<(f64, f64, f64)>,
    pub frames: Vec<Option<usize>>,
    pub floor: f64,
    pub boxes: Vec<(V3, V3, f64, Option<f64>)>,
    pub spent: f64,
}

impl Budget {
    pub fn warnings(&self) -> Vec<String> {
        cost_warnings(&self.parts, &self.frames, self.floor, &self.boxes, &self.made, &self.names.iter().map(String::as_str).collect::<Vec<_>>())
    }
}

pub const SEEN: MeshHow = MeshHow { div: 128.0, tol_per_res: 0.25, measure: false, budget: VIEW_WORK / TRIANGLE_WORK, by_area: true, finest: 0.0, seen: true, local_refine: false };

/// Instructions: 30–70 CPU s of a Zen 5 core, which retires 0.7–1.5e10 a second meshing.
const VIEW_WORK: f64 = 4.4e11;

pub(super) const VIEW_TRIANGLES: f64 = 2.5e6;

pub(super) const TRIANGLE_WORK: f64 = 8.0e4;

pub(super) const READ_WORK: f64 = 1.8;

pub(super) const SAMPLED_PER_CELL: f64 = 2.0;

pub(super) fn box_area(lo: V3, hi: V3) -> f64 {
    let d = ink::v3::sub(hi, lo);
    2.0 * (d[0] * d[1] + d[1] * d[2] + d[2] * d[0])
}

/// Least Σ A·h within VIEW_TRIANGLES (a mesh samples 2A/h² per make) puts each h³ in
/// proportion to its times made: hence f · ∛times.
pub(super) fn view_floor(parts: &[(f64, f64, f64)]) -> f64 {
    let sampled = |f: f64| parts.iter().map(|&(c, h, t)| c / h.max(f * t.cbrt()).powi(2)).sum::<f64>();
    if sampled(0.0) <= VIEW_TRIANGLES {
        return 0.0;
    }
    let mut lo = parts.iter().map(|p| p.1 / p.2.cbrt()).fold(f64::INFINITY, f64::min);
    let mut hi = (parts.iter().map(|p| p.0).sum::<f64>() / VIEW_TRIANGLES).sqrt();
    for _ in 0..60 {
        let mid = (lo * hi).sqrt();
        if sampled(mid) <= VIEW_TRIANGLES { hi = mid } else { lo = mid }
    }
    hi
}

pub(super) fn cost_warnings(
    parts: &[(f64, f64, f64)],
    frames: &[Option<usize>],
    floor: f64,
    boxes: &[(V3, V3, f64, Option<f64>)],
    made: &[(f64, f64)],
    names: &[&str],
) -> Vec<String> {
    let planned: Vec<f64> = parts.iter().zip(boxes).map(|(p, b)| p.0 / (b.2 * b.2)).collect();
    let (planned_all, all) = (planned.iter().sum::<f64>(), made.iter().map(|m| m.1).sum::<f64>());
    let mega = |t: f64| format!("{:.2} M", t / 1e6);
    let at = |k: usize, f: f64| ladder(parts[k].1.max(f * parts[k].2.cbrt()));
    (0..parts.len())
        .filter_map(|j| {
            let most = all > VIEW_TRIANGLES && made[j].1 > 0.5 * all;
            let without = (floor > 0.0 && planned[j] > (1.0 - 0.5f64.sqrt()) * planned_all)
                .then(|| view_floor(&parts.iter().enumerate().filter(|&(k, _)| k != j).map(|(_, p)| *p).collect::<Vec<_>>()))
                .filter(|&w| (0..parts.len()).any(|k| k != j && at(k, w) < at(k, floor)));
            (most || without.is_some()).then(|| {
                let what = match frames.get(j).copied().flatten() {
                    Some(n) => format!("its {n} frames"),
                    None => match parts[j].2 {
                        1.0 => "its mesh".to_string(),
                        t => format!("its {} frames", t - 1.0),
                    },
                };
                let mut w = format!(
                    "'{}': {what} at res {} over {} mm sampled {} of the {} triangles the GLB's meshes sampled ({:.0}%)",
                    names[j],
                    measured(made[j].0),
                    measured(max_extent(boxes[j].0, boxes[j].1)),
                    mega(made[j].1),
                    mega(all),
                    100.0 * made[j].1 / all
                );
                if let Some(w0) = without {
                    let others = if w0 == 0.0 { "each at its own res".to_string() } else { format!("res {}", measured(ladder(w0))) };
                    w += &format!("; it brings the other meshes up to res {} (without it, {others})", measured(ladder(floor)));
                }
                w
            })
        })
        .chain({
            let finer: Vec<f64> = made.iter().zip(boxes).filter(|(m, b)| m.0 < b.2).map(|(m, _)| m.0).collect();
            (all > VIEW_TRIANGLES && !finer.is_empty()).then(|| {
                format!(
                    "the GLB's meshes sampled {} triangles, {:.1} times the {} they are planned within: made finer than planned (to res {} \
                         at the finest), {} of its {} meshes drew what the floor (res {}) brought past their features",
                    mega(all),
                    all / VIEW_TRIANGLES,
                    mega(VIEW_TRIANGLES),
                    measured(finer.iter().fold(f64::INFINITY, |a, &r| a.min(r))),
                    finer.len(),
                    made.len(),
                    measured(ladder(floor))
                )
            })
        })
        .collect()
}

/// Rounded up to 2^(k/4) mm, so a part hits the same cached mesh across models.
pub(super) fn ladder(h: f64) -> f64 {
    const STEP: [f64; 4] = [1.0, 1.189207115002721, std::f64::consts::SQRT_2, 1.681792830507429];
    let k = (4.0 * h.log2() - 1e-9).ceil() as i32;
    2f64.powi(k.div_euclid(4)) * STEP[k.rem_euclid(4) as usize]
}

pub(super) fn work(v: &ink::seen::Viewed) -> f64 {
    let u = &v.unresolved;
    let read = (u.sampled + u.read + v.field_work + v.paint_work) as f64;
    v.uniform_triangles as f64 + READ_WORK * read / TRIANGLE_WORK
}
