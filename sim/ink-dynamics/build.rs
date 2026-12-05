// Package metadata for distributions (ink-ext/build.rs); Cargo passes it only to dependents, via `links`.
include!("../../kernel/crates/ink-core/build/code.rs");

fn main() {
    println!("cargo::metadata=package=ink_dynamics::Dynamics");
    println!("cargo::metadata=spec={}/../docs/DYNAMICS.md", env!("CARGO_MANIFEST_DIR"));
    // Every Cargo.toml dependency is named here: `code()` keys the cache (the package's, `Package::code`).
    Code { also: &[], ours: &["ink-carried", "ink-core", "ink-kernel", "ink-lang"], theirs: &[("rayon", "rayon::iter::Empty<()>"), ("serde_json", "serde_json::Value")] }.write();
}
