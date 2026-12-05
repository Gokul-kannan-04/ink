pub use ink::*;
mod solvers;
pub use ink_dynamics as dynamics;
pub use ink_sim as sim;
pub use ink_topology as topology;
pub use solvers::solvers;
pub mod withheld;

pub const PACKAGES: &[&'static dyn lang::Package] = include!(concat!(env!("OUT_DIR"), "/packages.rs"));

pub fn registry() -> &'static lang::Registry {
    static REGISTRY: std::sync::OnceLock<lang::Registry> = std::sync::OnceLock::new();
    REGISTRY.get_or_init(|| registry_with(&[]))
}

pub fn registry_with(added: &'static [&'static dyn lang::Package]) -> lang::Registry {
    let adds = |name: &str| added.iter().any(|p| p.name() == name);
    let withheld = withheld::WITHHELD.iter().filter(|w| !adds(w.name)).map(|w| *w as &'static dyn lang::Package);
    lang::Registry::new(Vec::leak(ink::PACKAGES.iter().chain(PACKAGES).chain(added).copied().chain(withheld).collect()))
}

pub const SPEC: &str = include_str!(concat!(env!("OUT_DIR"), "/SPEC.md"));

pub fn load_file(path: &std::path::Path) -> Result<lang::Doc, InkError> {
    load_file_with(path, &[])
}

pub fn load_file_with(path: &std::path::Path, overrides: &[(String, lang::Given)]) -> Result<lang::Doc, InkError> {
    lang::Doc::load_file_in(registry(), path, overrides)
}

pub fn load_file_importing(path: &std::path::Path, overrides: &[(String, lang::Given)], dirs: &[std::path::PathBuf]) -> Result<lang::Doc, InkError> {
    lang::Doc::load_file_importing(registry(), path, overrides, dirs)
}

pub fn load_str(src: &str, name: &str, base: &std::path::Path) -> Result<lang::Doc, InkError> {
    load_str_with(src, name, base, &[])
}

pub fn load_str_with(src: &str, name: &str, base: &std::path::Path, overrides: &[(String, lang::Given)]) -> Result<lang::Doc, InkError> {
    lang::Doc::load_str_in(registry(), src, name, base, overrides)
}
