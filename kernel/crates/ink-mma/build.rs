include!("../ink-core/build/code.rs");

fn main() {
    Code { also: &[], ours: &[], theirs: &[] }.write();
}
