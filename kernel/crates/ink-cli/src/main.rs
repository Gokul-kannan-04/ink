fn main() {
    ink_cli::main(ink::registry(), ink_cli::SPEC, concat!("ink ", env!("CARGO_PKG_VERSION")), None)
}
