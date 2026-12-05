include!("../ink-core/build/code.rs");

fn main() {
    Code {
        also: &[],
        ours: &["ink-core", "ink-kernel"],
        theirs: &[
            ("libm", "libm::Libm<f64>"),
            ("rayon", "rayon::iter::Empty<()>"),
            ("rustc-hash", "rustc_hash::FxHasher"),
            ("miniz_oxide", "miniz_oxide::MZError"),
            ("crc32fast", "crc32fast::Hasher"),
            SERDE,
        ],
    }
    .write();
}
