include!("../ink-core/build/code.rs");

fn main() {
    Code {
        also: &["../../std"],
        ours: &["ink-core", "ink-kernel", "ink-io"],
        theirs: &[
            ("rayon", "rayon::iter::Empty<()>"),
            SERDE,
            ("serde_json", "serde_json::Value"),
            ("read-fonts", "read_fonts::FontRef<'static>"),
            ("skrifa", "skrifa::instance::Size"),
            ("harfrust", "harfrust::ClusterLevel"),
            ("unicode-properties", "unicode_properties::GeneralCategory"),
        ],
    }
    .write();
}
