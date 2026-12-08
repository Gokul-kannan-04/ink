use super::mesh::{MeshHow, mesh_items};
use super::mesh_output::{EXPORT_TOL_PER_RES, mesh_warnings};
use crate::{Args, CliView, InkError, J, Session, extend, json, n};
use ink::mesh::printability::{PrintCheckOpts, check};

pub(crate) fn cmd_print_check(s: &mut Session, a: &Args) -> Result<J, InkError> {
    let opts = print_opts(a)?;
    let items = s.items(a)?;
    let how = MeshHow { div: 256.0, tol_per_res: EXPORT_TOL_PER_RES, measure: false, budget: 0.0, by_area: false, finest: 0.0, seen: false, local_refine: false };
    let (meshed, _) = mesh_items(s, a, &items, how)?;
    let targets: Vec<J> = meshed
        .iter()
        .map(|m| {
            let report = check(&m.world(), &opts);
            let mut j = json!({"target": m.label, "res": n(m.quality.res), "printable": !report.has_issues(), "issues": report.summary_warnings()});
            extend(&mut j, serde_json::to_value(&report).unwrap_or_default());
            j
        })
        .collect();
    let printable = targets.iter().all(|t| t["printable"] == true);
    let mut r = json!({
        "printable": printable,
        "layer_height": n(opts.layer_h),
        "max_overhang": n(opts.max_angle_deg),
        "bead_width": n(opts.nozzle_w),
        "targets": targets,
    });
    let warnings = mesh_warnings(&meshed);
    if !warnings.is_empty() {
        r["warnings"] = json!(warnings);
    }
    Ok(r)
}

pub(super) fn print_opts(a: &Args) -> Result<PrintCheckOpts, InkError> {
    let d = PrintCheckOpts::default();
    let o = PrintCheckOpts {
        layer_h: a.f64("layer-height")?.unwrap_or(d.layer_h),
        max_angle_deg: a.f64("max-overhang")?.unwrap_or(d.max_angle_deg),
        nozzle_w: a.f64("bead-width")?.unwrap_or(d.nozzle_w),
    };
    match o.invalid() {
        Some(why) => Err(InkError::msg(why)),
        None => Ok(o),
    }
}
