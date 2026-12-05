// Every Cargo.toml dependency is named here: `code()` keys the cache (ink-dynamics', and so its package's).
include!("../../kernel/crates/ink-core/build/code.rs");

fn main() {
    Code { also: &[], ours: &["ink-core", "ink-lang"], theirs: &[] }.write();
}
