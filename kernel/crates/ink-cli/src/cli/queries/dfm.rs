use super::budget::SEEN;
use super::mesh::mesh_items;
use crate::{Args, CliView, InkError, Instant, J, Mesh, Session, V3, json, n, v3};
use ink::v3::{add, cross, dot, norm, scale, sub};
use rayon::prelude::*;

/// Manufacturability measured on the mesh: downward-facing area beyond
/// `--angle` from horizontal (needs support when printing along `--axis`),
/// and wall thickness sampled along inward vertex normals.
pub(crate) fn cmd_dfm(s: &mut Session, a: &Args) -> Result<J, InkError> {
    let t0 = Instant::now();
    let angle = a.f64("angle")?.unwrap_or(45.0);
    if !(angle > 0.0 && angle < 90.0) {
        return Err(InkError::msg(format!("--angle {angle}: give degrees above 0 and below 90 (the steepest underside that prints without support)")));
    }
    let axis = a.get("axis").unwrap_or("z");
    let build: V3 = match axis {
        "x" => [1.0, 0.0, 0.0],
        "y" => [0.0, 1.0, 0.0],
        "z" => [0.0, 0.0, 1.0],
        other => return Err(InkError::msg(format!("--axis {other}: give x, y or z (the build direction)"))),
    };
    let items = s.items(a)?;
    let (meshed, _) = mesh_items(s, a, &items, SEEN)?;
    let cos_limit = -angle.to_radians().sin();
    let targets: Vec<J> = meshed.iter().map(|m| measure(m.label.as_str(), &m.world(), build, cos_limit, angle, m.quality.res)).collect();
    Ok(json!({"ok": true, "build": axis, "angle_deg": n(angle), "targets": targets, "ms": n(t0.elapsed().as_secs_f64() * 1e3)}))
}

fn measure(label: &str, mesh: &Mesh, build: V3, cos_limit: f64, angle: f64, res: f64) -> J {
    let mut area = 0.0;
    let mut bad_area = 0.0;
    let mut worst_dot = f64::INFINITY;
    for t in &mesh.tris {
        let (a, b, c) = (mesh.verts[t[0] as usize], mesh.verts[t[1] as usize], mesh.verts[t[2] as usize]);
        let n = cross(sub(b, a), sub(c, a));
        let len = norm(n);
        if len == 0.0 {
            continue;
        }
        let tri_area = 0.5 * len;
        let d = dot(n, build) / len;
        area += tri_area;
        if d < worst_dot {
            worst_dot = d;
        }
        if d < cos_limit {
            bad_area += tri_area;
        }
    }
    let normals = vertex_normals(mesh);
    let eps = res * 0.05;
    let stride = (mesh.verts.len() / 20000).max(1);
    let sampled: Vec<(f64, V3)> = mesh
        .verts
        .par_iter()
        .zip(&normals)
        .enumerate()
        .filter_map(|(i, (v, n))| {
            if i % stride != 0 || norm(*n) == 0.0 {
                return None;
            }
            let dir = scale(*n, -1.0);
            let origin = add(*v, scale(*n, -eps));
            ray_hit(mesh, origin, dir, eps).map(|t| (t, *v))
        })
        .collect();
    let skipped = mesh.verts.len() / stride - sampled.len();
    let mut values: Vec<f64> = sampled.iter().map(|(t, _)| *t).collect();
    values.sort_by(|a, b| a.total_cmp(b));
    let pct = |p: f64| {
        if values.is_empty() { J::Null } else { n(values[((p * (values.len() - 1) as f64).round() as usize).min(values.len() - 1)]) }
    };
    let at = sampled.iter().min_by(|a, b| a.0.total_cmp(&b.0)).map(|(_, v)| v3(*v));
    json!({
        "target": label,
        "area_mm2": n(area),
        "overhang": {"angle_deg": n(angle), "area_fraction": n(if area > 0.0 { bad_area / area } else { 0.0 }), "worst_dot": n(worst_dot)},
        "thickness": {"min_mm": pct(0.0), "p05_mm": pct(0.05), "median_mm": pct(0.5), "at": at, "sampled": sampled.len(), "skipped": skipped},
    })
}

fn vertex_normals(mesh: &Mesh) -> Vec<V3> {
    let mut normals = vec![[0.0, 0.0, 0.0]; mesh.verts.len()];
    for t in &mesh.tris {
        let (a, b, c) = (mesh.verts[t[0] as usize], mesh.verts[t[1] as usize], mesh.verts[t[2] as usize]);
        let n = cross(sub(b, a), sub(c, a));
        for &i in t {
            let acc = &mut normals[i as usize];
            *acc = add(*acc, n);
        }
    }
    normals
        .iter()
        .map(|n| {
            let len = norm(*n);
            if len > 0.0 { scale(*n, 1.0 / len) } else { *n }
        })
        .collect()
}

/// First hit distance along the ray past `min_t` (Moeller-Trumbore over all
/// triangles; callers cap the sample count, meshes here are view-sized).
fn ray_hit(mesh: &Mesh, origin: V3, dir: V3, min_t: f64) -> Option<f64> {
    let mut best: Option<f64> = None;
    for t in &mesh.tris {
        let (a, b, c) = (mesh.verts[t[0] as usize], mesh.verts[t[1] as usize], mesh.verts[t[2] as usize]);
        let e1 = sub(b, a);
        let e2 = sub(c, a);
        let p = cross(dir, e2);
        let det = dot(e1, p);
        if det.abs() < 1e-12 {
            continue;
        }
        let inv = 1.0 / det;
        let tv = sub(origin, a);
        let u = dot(tv, p) * inv;
        if !(0.0..=1.0).contains(&u) {
            continue;
        }
        let q = cross(tv, e1);
        let v = dot(dir, q) * inv;
        if v < 0.0 || u + v > 1.0 {
            continue;
        }
        let t = dot(e2, q) * inv;
        if t > min_t && best.map_or(true, |b| t < b) {
            best = Some(t);
        }
    }
    best
}

#[cfg(test)]
mod tests {
    use super::{ray_hit, vertex_normals};
    use crate::Mesh;

    fn tri() -> Mesh {
        Mesh { verts: vec![[0.0, 0.0, 0.0], [10.0, 0.0, 0.0], [0.0, 10.0, 0.0]], tris: vec![[0, 1, 2]] }
    }

    #[test]
    fn ray_hit_finds_the_triangle_at_distance() {
        let m = tri();
        let hit = ray_hit(&m, [1.0, 1.0, 5.0], [0.0, 0.0, -1.0], 0.01);
        assert_eq!(hit, Some(5.0));
        assert_eq!(ray_hit(&m, [20.0, 20.0, 5.0], [0.0, 0.0, -1.0], 0.01), None);
        assert_eq!(ray_hit(&m, [1.0, 1.0, 5.0], [0.0, 0.0, -1.0], 6.0), None);
    }

    #[test]
    fn vertex_normals_point_along_the_face() {
        let normals = vertex_normals(&tri());
        assert_eq!(normals[0], [0.0, 0.0, 1.0]);
    }
}
