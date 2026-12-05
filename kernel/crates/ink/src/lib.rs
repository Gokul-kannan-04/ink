//! Implicit geometry kernel facade; see docs/CORE.md.

use std::path::{Path, PathBuf};

mod shape;
pub use shape::Shape;

pub use ink_core::{V3, eval, graph, interval, sign, tape, v3};
pub use ink_io::{export, gltf, render, seen, simplify};
pub use ink_kernel::{cache, centred, feature, mesh, octree, query, ranged, rigid, runners, scope, stop, voids};
pub use ink_lang as lang;
pub use ink_lang::{InkError, claims, cost, materials, motion, sexp, units, validity, view};

pub mod grid {
    pub use ink_core::grid::*;
    pub use ink_io::stl::{MeshDistance, read_stl};
}

pub const PACKAGES: &[&'static dyn lang::Package] = &[&Shape];

pub fn registry() -> &'static lang::Registry {
    static REGISTRY: lang::Registry = lang::Registry::new(PACKAGES);
    &REGISTRY
}

pub fn load_file(path: &Path) -> Result<lang::Doc, InkError> {
    load_file_with(path, &[])
}

pub fn load_file_with(path: &Path, overrides: &[(String, lang::Given)]) -> Result<lang::Doc, InkError> {
    lang::Doc::load_file_in(registry(), path, overrides)
}

/// Searches `dirs` before `$INK_PATH` for imports not beside `path`.
pub fn load_file_importing(path: &Path, overrides: &[(String, lang::Given)], dirs: &[PathBuf]) -> Result<lang::Doc, InkError> {
    lang::Doc::load_file_importing(registry(), path, overrides, dirs)
}

pub fn load_str(src: &str, name: &str, base: &Path) -> Result<lang::Doc, InkError> {
    load_str_with(src, name, base, &[])
}

pub fn load_str_with(src: &str, name: &str, base: &Path, overrides: &[(String, lang::Given)]) -> Result<lang::Doc, InkError> {
    lang::Doc::load_str_in(registry(), src, name, base, overrides)
}

// `code()` (build.rs), last so it hashes the rest of the crate.
include!(concat!(env!("OUT_DIR"), "/code.rs"));
