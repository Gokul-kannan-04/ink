// Metadata reaches only dependents, via `links` (Cargo.toml): ink-ext/build.rs reads it.
include!("../../kernel/crates/ink-core/build/code.rs");

fn main() {
    println!("cargo::metadata=package=ink_topology::Topology");
    println!("cargo::metadata=spec={}/../docs/TOPOLOGY.md", env!("CARGO_MANIFEST_DIR"));
    // Every Cargo.toml dependency must be named here: it feeds `code()`, the cache key.
    Code {
        also: &[],
        ours: &["ink-core", "ink-kernel", "ink-lang", "ink-sim", "ink-mma"],
        theirs: &[("libm", "libm::Libm<f64>"), ("rayon", "rayon::iter::Empty<()>"), SERDE, ("serde_json", "serde_json::Value")],
    }
    .write();
}
