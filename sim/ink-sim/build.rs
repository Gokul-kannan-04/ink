// Package metadata for distributions (ink-ext/build.rs); Cargo passes it only to dependents, via `links`.
include!("../../kernel/crates/ink-core/build/code.rs");

fn main() {
    println!("cargo::metadata=package=ink_sim::Sim");
    println!("cargo::metadata=spec={}/../docs/SIM.md", env!("CARGO_MANIFEST_DIR"));
    // Every Cargo.toml dependency must be named here: `code()` keys the cache.
    Code { also: &[], ours: &["ink-core", "ink-kernel", "ink-fem", "ink-lang", "ink-io"], theirs: &[("serde_json", "serde_json::Value"), SERDE] }.write();
}
