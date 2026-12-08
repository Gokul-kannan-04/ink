use super::budget::SEEN;
use super::mesh::{MeshHow, mesh_items};
use super::mesh_output::{left_out_json, mesh_warnings, unresolved_json};
use super::print::print_opts;
use super::spatial::parse_v3;
use super::target::{bounded_local, whole_placed_field};
use crate::{Arc, Args, CliView, InkError, Item, J, Mesh, Session, Tape, V3, export, json, n, paint, render, union_bounds, v3};
use ink::lang::look::Look;
use rayon::prelude::*;
use std::borrow::Cow;

fn boxed_region(r: &ink::mesh::Region) -> bool {
    r.material > 0 || r.gaps > 0 || r.thinnest > 0.0
}

pub(crate) fn cmd_render(s: &mut Session, a: &Args) -> Result<J, InkError> {
    let out = a.get("out").map(str::to_string).unwrap_or(format!("out/{}.png", s.stem()));
    if !out.to_ascii_lowercase().ends_with(".png") {
        return Err(InkError::msg(format!("--out {out}: render writes a PNG; name the file .png")));
    }
    let mut cameras = match a.get("view") {
        None => render::Camera::sheet(),
        Some(v) if v.trim_start().starts_with('[') => {
            let from = parse_v3(a, "view")?;
            vec![render::Camera::looking_from(from).ok_or_else(|| InkError::msg("--view [x,y,z]: the direction the camera looks from, not zero"))?]
        }
        Some(v) => vec![render::Camera::named(v).ok_or_else(|| {
            let names: Vec<&str> = render::NAMED.iter().map(|n| n.0).collect();
            InkError::msg(format!("--view {v}: a view is {} or [x,y,z], the direction the camera looks from", names.join(", ")))
        })?],
    };
    let tops: Vec<String> = match a.get("target").is_none() && s.doc.body("root").is_none() && s.doc.assembly("root").is_none() {
        true => s.doc.top_assemblies().into_iter().map(String::from).collect(),
        false => Vec::new(),
    };
    let mut items = match tops.first() {
        Some(t) => s.doc.items(t)?,
        None => s.items(a)?,
    };
    let drawn = tops.first().map(String::as_str).or(a.get("target")).unwrap_or("root");
    let hidden = hide(&mut items, drawn, a.opts.get("hide").map_or(&[], Vec::as_slice))?;
    let clean = a.flag("clean")?;
    let overhangs = match a.flag("highlight-overhangs")? || a.get("max-overhang").is_some() {
        true => Some(print_opts(a)?),
        false => None,
    };
    if overhangs.is_some() && a.get("view").is_none() {
        cameras[1] = render::Camera::looking_from([1.0, -1.0, -0.8]).unwrap();
    }
    let cut = match a.get("cut") {
        Some(c) => Some(cut_items(s, &mut items, c, cameras[0].eye)?),
        None => None,
    };
    let default_size = if cameras.len() > 1 { 2048.0 } else { 1024.0 };
    let size = (a.f64("size")?.unwrap_or(default_size) as usize).clamp(64, 4096);
    let all: Vec<(V3, V3, f64)> = items.iter().filter_map(|it| s.item_bounds(it)).collect();
    let finest = union_bounds(&all).map_or(0.0, |(lo, hi)| render::mm_per_px(lo, hi, &cameras, size) / 2.0);
    let div = SEEN.div * (size as f64 / 1024.0).max(1.0);
    let (meshed, _) = mesh_items(s, a, &items, MeshHow { finest, by_area: false, div, local_refine: true, ..SEEN })?;
    let worlds: Vec<Mesh> = meshed.iter().map(|m| m.world()).collect();
    let z_min = worlds.iter().flat_map(|m| m.verts.iter().map(|v| v[2])).fold(f64::INFINITY, f64::min);
    let overhang_cos = overhangs.map(|o| (o.max_angle_deg.to_radians().sin(), z_min + 0.5 * o.layer_h));
    let normals: Vec<Vec<[f32; 3]>> = meshed
        .iter()
        .map(|m| match &m.place {
            None => m.normals.to_vec(),
            Some(rg) => m.normals.iter().map(|n| std::array::from_fn(|i| (0..3).map(|j| rg.r[i][j] * n[j] as f64).sum::<f64>() as f32)).collect(),
        })
        .collect();
    let transmission: Vec<Vec<f32>> = meshed
        .iter()
        .map(|m| {
            let it = items.iter().find(|it| it.label == m.label).unwrap();
            let attrs = match m.place {
                Some(_) => it.attrs.clone(),
                None => s.doc.placed_attrs(it),
            };
            Look::of(&attrs).transmission.map_or_else(Vec::new, |f| paint(s, [Some(f)], [0.0], &m.paint_at).concat())
        })
        .collect();
    let fields: Vec<Option<(Arc<Tape>, V3, V3)>> = meshed
        .iter()
        .zip(&transmission)
        .map(|(m, tr)| {
            let it = items.iter().find(|it| it.label == m.label).unwrap();
            let (lo, hi, _) = s.item_bounds(it).filter(|_| tr.is_empty())?;
            let f = s.doc.placed_field(it);
            Some((Arc::new(Tape::new(&s.doc.g, f)), lo, hi))
        })
        .collect();
    let ctx = &s.ctx;
    type Field<'a> = Box<dyn Fn(&[V3]) -> Vec<[f64; 4]> + Sync + 'a>;
    let reads: Vec<Option<Field>> = fields
        .iter()
        .map(|f| {
            let (tape, _, _) = f.as_ref()?;
            let tape = tape.clone();
            let d: Field = Box::new(move |p: &[V3]| p.par_chunks(4096).flat_map_iter(|c| ink::eval::eval_grads(&tape, ctx, c)).collect());
            Some(d)
        })
        .collect();
    let objs: Vec<render::Object> = (0..meshed.len())
        .map(|k| render::Object {
            mesh: &worlds[k],
            colors: &meshed[k].colors,
            normals: &normals[k],
            transmission: &transmission[k],
            solid: fields[k].as_ref().zip(reads[k].as_deref()).map(|((_, lo, hi), field)| render::Solid {
                lo: *lo,
                hi: *hi,
                field,
                reach: 2.0 * meshed[k].quality.res + meshed[k].off,
            }),
        })
        .collect();
    let marks: Vec<(V3, V3)> =
        meshed.iter().flat_map(|m| m.quality.unresolved.regions.iter().filter(|r| boxed_region(r)).map(move |r| m.place.map_or((r.lo, r.hi), |p| p.aabb(r.lo, r.hi)))).collect();
    let unboxed = meshed.iter().map(|m| m.quality.unresolved.regions.len()).sum::<usize>() - marks.len();
    let (img, w, hh, views) =
        render::render_with(&objs, &cameras, size, render::Options { section: cut.as_ref().map(|c| (c.axis, c.at)), left_out: &marks, unboxed, overhang_cos, clean });
    export::write(&out, &export::png(w, hh, &img)).map_err(|e| InkError::msg(format!("cannot write {out}: {e}")))?;
    let vj: Vec<J> = views.iter().map(|v| json!({"view": v.name, "camera_from": v3(v.eye)})).collect();
    let legend: Vec<J> = meshed
        .iter()
        .map(|m| {
            let c = m.colors.first().copied().unwrap_or([0.5; 3]);
            json!({"target": m.label, "color": format!("#{:02X}{:02X}{:02X}", (c[0]*255.0) as u8, (c[1]*255.0) as u8, (c[2]*255.0) as u8),
                   "res": n(m.quality.res), "triangles": m.mesh.tris.len(), "unresolved": unresolved_json(m)})
        })
        .collect();
    let layout = match cameras.len() {
        1 => "one view".to_string(),
        _ => format!("2x2: {} top-left, {} top-right, {} bottom-left, {} bottom-right", cameras[0].name, cameras[1].name, cameras[2].name, cameras[3].name),
    };
    let mut r = json!({"out": out, "width": w, "height": hh, "layout": layout, "views": vj, "legend": legend});
    if let Some(t) = tops.first() {
        r["target"] = json!(t);
        if tops.len() > 1 {
            r["other_assemblies"] = json!(tops[1..]);
            r["hint"] = json!(format!("No root, so this is '{t}', the first of the file's {} assemblies no other places. --target NAME draws another", tops.len()));
        }
    }
    if !hidden.is_empty() {
        r["hidden"] = json!(hidden);
    }
    if let (Some(o), Some((_, above))) = (overhangs, overhang_cos) {
        r["overhangs"] = json!({"max_overhang": n(o.max_angle_deg), "above_z": n(above)});
    }
    if let Some(c) = cut {
        r["cut"] = json!({"axis": AXES[c.axis], "at": n(c.at), "removed": c.removed});
    }
    let left = left_out_json(&meshed);
    if !left.is_empty() {
        r["left_out"] = json!(left);
    }
    let warnings = mesh_warnings(&meshed);
    if !warnings.is_empty() {
        r["warnings"] = json!(warnings);
    }
    Ok(r)
}

const AXES: [&str; 3] = ["x", "y", "z"];

fn hide(items: &mut Vec<Item>, drawn: &str, names: &[String]) -> Result<Vec<String>, InkError> {
    let under = |path: &str, it: &Item| it.label.strip_prefix(path).is_some_and(|rest| rest.is_empty() || rest.starts_with('/'));
    let names_it = |name: &str, it: &Item| match name.contains('/') {
        true => under(name, it),
        false => it.label.split('/').any(|w| w == name) || it.instance.as_ref().is_some_and(|(body, _)| body == name),
    };
    let mut selectors = Vec::with_capacity(names.len());
    for original in names {
        let name = original.trim_matches('/');
        let selector = if name.contains('/') && !items.iter().any(|it| under(name, it)) { Cow::Owned(format!("{drawn}/{name}")) } else { Cow::Borrowed(name) };
        if !items.iter().any(|it| names_it(&selector, it)) {
            let labels = items.iter().map(|it| it.label.as_str());
            return Err(InkError {
                hint: Some(ink::lang::choices(original, "Its targets", labels)),
                ..InkError::msg(format!("--hide {original}: no target drawn is it or under it"))
            });
        }
        selectors.push(selector);
    }
    let hidden = |it: &Item| selectors.iter().any(|n| names_it(n, it));
    let labels: Vec<String> = items.iter().filter(|it| hidden(it)).map(|it| it.label.clone()).collect();
    items.retain(|it| !hidden(it));
    if items.is_empty() {
        return Err(InkError::msg("--hide leaves nothing to draw: it hides every target"));
    }
    Ok(labels)
}

struct Cut {
    axis: usize,
    at: f64,
    removed: String,
}

fn cut_items(s: &mut Session, items: &mut Vec<Item>, spec: &str, eye: V3) -> Result<Cut, InkError> {
    use ink::graph::Var;
    let usage = || InkError::msg(format!("--cut {spec}: give an axis x, y or z and, optionally, where: z=25 (else the middle)"));
    let (name, at) = spec.split_once('=').map_or((spec, None), |(n, v)| (n, Some(v)));
    let axis = AXES.iter().position(|&n| n == name.trim()).ok_or_else(usage)?;
    let mut bounds = Vec::with_capacity(items.len());
    for it in items.iter() {
        bounded_local(s, it)?;
        bounds.push(s.item_bounds(it));
    }
    let at = match at {
        Some(v) => ink::sexp::number_of(v.trim(), ink::units::Quantity::Length, "--cut").map_err(InkError::msg)?,
        None => {
            let (mut lo, mut hi) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
            for (l, h, c) in bounds.iter().flatten() {
                lo = [lo[0].min(l[axis]), lo[1].min(l[axis] + c)];
                hi = [hi[0].max(h[axis] - c), hi[1].max(h[axis])];
            }
            if lo[0] > hi[1] {
                return Err(InkError::msg("nothing to cut: every target is empty"));
            }
            shortest((lo[0] + hi[0]) / 2.0, (lo[1] + hi[1]) / 2.0)
        }
    };
    let side = match eye[axis] {
        e if e.abs() > 1e-9 => e.signum(),
        _ => render::Camera::named("iso").unwrap().eye[axis].signum(),
    };
    let v = s.doc.g.var([Var::X, Var::Y, Var::Z][axis]);
    let c = s.doc.g.constant(at);
    let half = if side > 0.0 { s.doc.g.sub(v, c) } else { s.doc.g.sub(c, v) };
    let mut kept = Vec::new();
    for (mut it, b) in std::mem::take(items).into_iter().zip(bounds) {
        let reach = b.map(|(mut lo, mut hi, _)| {
            let (p, q) = (side * (lo[axis] - at), side * (hi[axis] - at));
            if side > 0.0 {
                hi[axis] = at
            } else {
                lo[axis] = at
            }
            (p.min(q), p.max(q), lo, hi)
        });
        if let Some((near, far, _, _)) = reach
            && (far <= 0.0 || near >= 0.0)
        {
            if far <= 0.0 {
                kept.push(it);
            }
            continue;
        }
        let f = whole_placed_field(s, &it)?;
        if let Some((_, _, lo, hi)) = reach
            && no_material(&Tape::new(&s.doc.g, f), &s.ctx, lo, hi)
        {
            continue;
        }
        (it.shape, it.attrs) = (s.doc.g.max(f, half), s.doc.placed_attrs(&it));
        it.instance = None;
        kept.push(it);
    }
    if kept.is_empty() {
        return Err(InkError::msg(format!("--cut {spec} removes every target")));
    }
    *items = kept;
    Ok(Cut { axis, at, removed: format!("{} {} {at}", AXES[axis], if side > 0.0 { '>' } else { '<' }) })
}

fn shortest(lo: f64, hi: f64) -> f64 {
    let mid = (lo + hi) / 2.0;
    let wide = ((hi - lo).log10().ceil() as i32).clamp(-17, 17);
    (-wide..=17)
        .map(|d| if d >= 0 { (mid * 10f64.powi(d)).round() / 10f64.powi(d) } else { (mid / 10f64.powi(-d)).round() * 10f64.powi(-d) })
        .find(|x| (lo..=hi).contains(x))
        .unwrap_or(mid)
}

fn no_material(tape: &Tape, ctx: &ink::eval::Ctx, lo: V3, hi: V3) -> bool {
    use ink::interval::I;
    let mut boxes = vec![(lo, hi, 0)];
    while let Some((lo, hi, depth)) = boxes.pop() {
        let r = ink::eval::eval_interval(tape, ctx, std::array::from_fn(|a| I::new(lo[a], hi[a])), None);
        if r.none_inside() {
            continue;
        }
        if r.all_inside() || depth == 4 {
            return false;
        }
        let mid: V3 = std::array::from_fn(|a| 0.5 * (lo[a] + hi[a]));
        for k in 0..8 {
            let pick = |a: usize, low: V3, high: V3| if k >> a & 1 == 0 { low[a] } else { high[a] };
            boxes.push((std::array::from_fn(|a| pick(a, lo, mid)), std::array::from_fn(|a| pick(a, mid, hi)), depth + 1));
        }
    }
    true
}

#[cfg(test)]
mod tests {
    use super::boxed_region;
    use ink::mesh::Region;

    #[test]
    fn only_regions_with_thin_material_or_gaps_are_boxed() {
        let mut seam_only = Region::default();
        seam_only.undecided = 290;
        seam_only.seams = 286;
        assert!(!boxed_region(&seam_only));
        let mut thin = Region::default();
        thin.material = 3;
        assert!(boxed_region(&thin));
        let mut gap = Region::default();
        gap.gaps = 1;
        assert!(boxed_region(&gap));
        let mut thinnest = Region::default();
        thinnest.thinnest = 0.01;
        assert!(boxed_region(&thinnest));
    }
}
