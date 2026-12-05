// Every Cargo.toml dependency is named here: `code()` keys the cache (Shape's, and its dependents').
include!("../ink-core/build/code.rs");

fn main() {
    Code { also: &[], ours: &["ink-core", "ink-kernel", "ink-io", "ink-lang"], theirs: &[] }.write();
}
