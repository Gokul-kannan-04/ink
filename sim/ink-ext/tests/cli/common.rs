// Included by path from sibling crates that use subsets of these helpers.
#![allow(dead_code)]

#[path = "../../../../kernel/crates/ink-cli/tests/cli/common.rs"]
mod kernel;
pub use kernel::*;

#[path = "roots.rs"]
mod roots;
pub use crate::INK;
pub use roots::{KERNEL, ROOT};

pub fn kernel_fixture(name: &str) -> String {
    format!("{KERNEL}/tests/fixtures/{name}")
}

pub fn num(v: &serde_json::Value) -> f64 {
    v.as_f64().unwrap_or(f64::NAN)
}
