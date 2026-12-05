mod access;
mod claims;
mod interfere;
mod mesh;
mod print;
mod queries;
mod require;
mod zip;

use crate::common::*;
use serde_json::Value;

pub fn sphere() -> String {
    fixture("sphere.ink")
}

pub fn shelf() -> String {
    fixture("shelf.ink")
}

pub fn num(v: &Value) -> f64 {
    v.as_f64().unwrap_or_else(|| panic!("not a number: {v}"))
}

pub fn nums(v: &Value) -> Option<Vec<f64>> {
    v.as_array()?.iter().map(Value::as_f64).collect()
}

pub fn value_at(model: &str, target: &str, point: &Value, extra: &[&str]) -> f64 {
    let pts = format!("[{point}]");
    let mut args = vec!["eval", model, "--target", target, "--points", &pts];
    args.extend_from_slice(extra);
    num(&records(&ink(args)["targets"][0]["results"])[0]["value"])
}

pub fn max_value_at(model: &str, target: &str, points: &[Value]) -> f64 {
    let pts = Value::Array(points.to_vec()).to_string();
    let d = ink(["eval", model, "--target", target, "--points", &pts]);
    records(&d["targets"][0]["results"]).iter().map(|r| num(&r["value"])).fold(f64::MIN, f64::max)
}

pub fn files_under(dir: &std::path::Path) -> usize {
    let Ok(entries) = std::fs::read_dir(dir) else { return 0 };
    entries.map(|e| e.unwrap().path()).map(|p| if p.is_dir() { files_under(&p) } else { 1 }).sum()
}
