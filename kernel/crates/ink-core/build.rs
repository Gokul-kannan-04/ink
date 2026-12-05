include!("build/code.rs");

fn main() {
    Code {
        also: &[],
        ours: &[],
        theirs: &[("libm", "libm::Libm<f64>"), ("num-rational", "num_rational::Ratio<i64>"), ("rayon", "rayon::iter::Empty<()>"), ("rustc-hash", "rustc_hash::FxHasher")],
    }
    .write();
}
