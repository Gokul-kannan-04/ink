pub const INK: &str = env!("CARGO_BIN_EXE_ink");

mod benchmarks;
mod cache;
mod common;
mod docs;
mod dynamics;
mod help;
mod models;
mod receipt;
mod require;
mod studies;
mod topology;
mod withheld;

pub const DOCS: &[&str] = &["README.md"];
pub const REFERENCES: &[&str] = &["docs/SIM.md", "docs/DYNAMICS.md", "docs/TOPOLOGY.md"];
pub const QUICK_AT_LEAST: usize = 4;

pub const SLOW: &[&str] = &[
    "examples/shelf.ink",
    "examples/field-driven.ink",
    "benchmarks/03-",
    "examples/topology.ink",
    "examples/gyroid-blade-mode.ink",
    "benchmarks/08-",
    "benchmarks/12-",
    "benchmarks/13-",
    "benchmarks/15-",
    "benchmarks/21-",
    "benchmarks/25-",
    "benchmarks/28-",
    "benchmarks/30-",
];

// Exceeds 16 GiB job limit cold (~18 GiB on 5M cells); run alone.
pub const ALONE: &[&str] = &["benchmarks/24-snap-fit.ink"];

pub const SHAPED_BY_A_STUDY: &[&str] = &["examples/topology.ink", "examples/gyroid-blade-mode.ink", "benchmarks/15-"];

pub(crate) fn same(a: &serde_json::Value, b: &serde_json::Value) -> bool {
    match (a, b) {
        (serde_json::Value::Number(x), serde_json::Value::Number(y)) => x.as_f64() == y.as_f64(),
        (serde_json::Value::Array(x), serde_json::Value::Array(y)) => x.len() == y.len() && x.iter().zip(y).all(|(p, q)| same(p, q)),
        (serde_json::Value::Object(x), serde_json::Value::Object(y)) => x.len() == y.len() && x.iter().all(|(k, v)| y.get(k).is_some_and(|w| same(v, w))),
        _ => a == b,
    }
}

pub(crate) fn has(v: &serde_json::Value, text: &str) -> bool {
    v.as_str().is_some_and(|s| s.contains(text))
}

pub(crate) fn any_has(v: &serde_json::Value, text: &str) -> bool {
    v.as_array().is_some_and(|a| a.iter().any(|w| has(w, text)))
}

fn standard_models(dir: &std::path::Path) -> Vec<String> {
    const AT_LEAST: usize = 40;
    let files: Vec<String> = std::fs::read_dir(dir)
        .unwrap_or_else(|e| panic!("cannot read standard models in {}: {e}", dir.display()))
        .map(|e| e.unwrap().path())
        .filter(|p| p.extension().is_some_and(|x| x == "ink"))
        .map(|p| p.to_string_lossy().into_owned())
        .collect();
    assert!(files.len() >= AT_LEAST, "found only {} standard models in {}, expected at least {AT_LEAST}", files.len(), dir.display());
    files
}

#[test]
#[should_panic(expected = "cannot read standard models in")]
fn a_declared_standard_set_requires_its_directory() {
    let scratch = common::Scratch::new("standard-models");
    standard_models(std::path::Path::new(&scratch.path("missing")));
}

#[test]
fn every_standard_model_gives_only_the_warnings_it_declares() {
    let dir = common::root("benchmarks/standard");
    models::check(standard_models(std::path::Path::new(&dir)), 0, 4, false);
}
