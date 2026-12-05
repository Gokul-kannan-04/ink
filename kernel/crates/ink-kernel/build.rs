// Name each dependency in Cargo.toml here: its identity is part of `code()`.
include!("../ink-core/build/code.rs");

fn main() {
    Code {
        also: &[],
        ours: &["ink-core"],
        theirs: &[("libm", "libm::Libm<f64>"), ("rayon", "rayon::iter::Empty<()>"), SERDE, ("serde_json", "serde_json::Value"), ("miniz_oxide", "miniz_oxide::MZError")],
    }
    .write();
}
