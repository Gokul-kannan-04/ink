fn main() {
    ink_cli::main(ink_ext::registry(), ink_ext::SPEC, concat!("ink-ext ", env!("CARGO_PKG_VERSION")), Some(ink_ext::solvers))
}
