// The compiler hashes each source too (`include_bytes!` in a constant): Cargo runs
// the build script minutes before it compiles the crate, so lib.rs includes
// `code.rs` last and a file is trusted only where both hashes agree. Each
// dependency is named by one of its types, whose `TypeId` folds in the metadata
// Cargo compiles it with (version, features, profile, its own dependencies).

include!("hash.rs");

/// serde has no public type of its own: this is serde_core's, which serde pins.
pub const SERDE: (&str, &str) = ("serde", "serde::de::IgnoredAny");

pub struct Code<'a> {
    pub also: &'a [&'a str],
    pub ours: &'a [&'a str],
    pub theirs: &'a [(&'a str, &'a str)],
}

impl Code<'_> {
    pub fn write(&self) {
        let var = |k: &str| std::env::var(k).unwrap_or_else(|_| panic!("{k} is not set: a build script runs under Cargo"));
        let dir = std::path::PathBuf::from(var("CARGO_MANIFEST_DIR"));
        let rustc = std::process::Command::new(var("RUSTC")).arg("-vV").output().expect("rustc -vV");
        assert!(rustc.status.success(), "rustc -vV failed");
        let mut facts: Vec<String> = std::env::vars_os()
            .map(|(k, v)| (k.to_string_lossy().into_owned(), v.to_string_lossy().into_owned()))
            .filter(|(k, _)| {
                k.starts_with("CARGO_CFG_") || k.starts_with("CARGO_FEATURE_") || ["TARGET", "OPT_LEVEL", "CARGO_ENCODED_RUSTFLAGS", "CARGO_PKG_VERSION"].contains(&k.as_str())
            })
            .map(|(k, v)| format!("{k}={v}"))
            .collect();
        facts.sort();
        facts.push(String::from_utf8_lossy(&rustc.stdout).into_owned());
        let text = self.generate(&dir, &facts.join("\n")).unwrap_or_else(|e| panic!("{}: {e}", dir.display()));
        // Cargo rescans a folder named here whole: a file added is a change.
        for root in ["src", "Cargo.toml"].iter().chain(self.also) {
            println!("cargo::rerun-if-changed={root}");
        }
        std::fs::write(std::path::Path::new(&var("OUT_DIR")).join("code.rs"), text).unwrap();
    }

    pub fn generate(&self, dir: &std::path::Path, facts: &str) -> Result<String, String> {
        use std::fmt::Write;
        let files = self.files(dir)?;
        Self::includes(dir, &files)?;
        let manifest = std::fs::read_to_string(dir.join("Cargo.toml")).map_err(|e| format!("Cargo.toml: {e}"))?;
        let mut named: Vec<&str> = self.ours.iter().copied().chain(self.theirs.iter().map(|t| t.0)).collect();
        named.sort();
        let listed = dependencies(&manifest)?;
        if named != listed {
            return Err(format!("build.rs names the dependencies {named:?} and Cargo.toml has {listed:?}: code() must hold each (build/code.rs in ink-core says how)"));
        }
        let ident = |name: &str| name.replace('-', "_");
        let mut s = String::from("// Made by the build script (ink-core's build/code.rs says of what).\n\n");
        s += "/// The identity of this crate's code and of all it is built on: its source\n";
        s += "/// as compiled, the compiler and its flags, and each dependency as\n";
        s += "/// resolved (the `code()` of the crates of ink among them). A cached\n";
        s += "/// result this crate computed holds it in its key (ink-kernel's `cache`):\n";
        s += "/// it is the same in every program built from the same code, wherever\n";
        s += "/// the checkout is, and changes with any of it.\n";
        s += "pub fn code() -> u128 {\n";
        s += "    static CODE: std::sync::OnceLock<u128> = std::sync::OnceLock::new();\n";
        s += "    *CODE.get_or_init(|| {\n";
        s += "        let built = [cfg!(debug_assertions), cfg!(panic = \"unwind\"), cfg!(test)];\n";
        s += "        let h = code_own::with(code_own::OWN, built.iter().fold(0, |bits, &b| (bits << 1) | b as u128));\n";
        for name in self.ours {
            writeln!(s, "        let h = code_own::with(h, {}::code());", ident(name)).unwrap();
        }
        for (_, ty) in self.theirs {
            writeln!(s, "        let h = code_own::with(h, code_own::hash(format!(\"{{:?}}\", std::any::TypeId::of::<{ty}>()).as_bytes()));").unwrap();
        }
        s += "        // A source changed while this crate was being built: which of the two\n";
        s += "        // it compiled is not known, so its code is this program's alone.\n";
        s += "        if code_own::SAME { h } else { code_own::with(h, code_own::program()) }\n";
        s += "    })\n}\n\n";
        s += "mod code_own {\n";
        s += HASH;
        s += PROGRAM;
        writeln!(s, "    const FACTS: u128 = hash({facts:?}.as_bytes());").unwrap();
        let mut read = Vec::new();
        for (i, (name, path)) in files.iter().enumerate() {
            read.push(hash(&std::fs::read(path).map_err(|e| format!("{name}: {e}"))?));
            let rel = format!("/{name}");
            writeln!(s, "    #[allow(long_running_const_eval)]\n    const F{i}: u128 = hash(include_bytes!(concat!(env!(\"CARGO_MANIFEST_DIR\"), {rel:?})));").unwrap();
        }
        s += "    /// The crate's own files, each by its name, and how it was compiled.\n";
        s += "    pub const OWN: u128 = {\n        let mut h = FACTS;\n";
        for (i, (name, _)) in files.iter().enumerate() {
            writeln!(s, "        h = with(with(h, hash({name:?}.as_bytes())), F{i});").unwrap();
        }
        s += "        h\n    };\n";
        s += "    /// Whether each file is, as the compiler read it, what the build script\n";
        s += "    /// read before the crate was compiled.\n";
        s += "    pub const SAME: bool = true";
        for (i, h) in read.iter().enumerate() {
            write!(s, "\n        && F{i} == {h:#034x}").unwrap();
        }
        s += ";\n";
        if !self.theirs.is_empty() {
            s += "\n    /// A type re-exported from another crate would name that crate, not\n";
            s += "    /// the dependency.\n";
            s += "    #[test]\n    fn each_dependency_is_named_by_a_type_of_its_own() {\n";
            for (name, ty) in self.theirs {
                let defines = if (*name, *ty) == SERDE { "serde_core::".to_string() } else { ident(name) + "::" };
                writeln!(s, "        assert!(std::any::type_name::<{ty}>().starts_with({defines:?}), \"{{}}\", std::any::type_name::<{ty}>());").unwrap();
            }
            s += "    }\n";
        }
        s += "}\n";
        Ok(s)
    }

    fn files(&self, dir: &std::path::Path) -> Result<Vec<(String, std::path::PathBuf)>, String> {
        fn walk(name: &str, path: &std::path::Path, into: &mut Vec<(String, std::path::PathBuf)>) -> Result<(), String> {
            if !path.is_dir() {
                std::fs::metadata(path).map_err(|e| format!("{name}: {e}"))?;
                into.push((name.to_string(), path.to_path_buf()));
                return Ok(());
            }
            for entry in std::fs::read_dir(path).map_err(|e| format!("{name}: {e}"))? {
                let entry = entry.map_err(|e| format!("{name}: {e}"))?;
                let file = entry.file_name().to_str().ok_or_else(|| format!("{name}: a name that is not UTF-8"))?.to_string();
                if !file.starts_with('.') && !file.ends_with('~') {
                    walk(&format!("{name}/{file}"), &entry.path(), into)?;
                }
            }
            Ok(())
        }
        let mut files = Vec::new();
        for root in ["Cargo.toml", "src"].iter().chain(self.also) {
            walk(root, &dir.join(root), &mut files)?;
        }
        files.sort();
        files.dedup();
        Ok(files)
    }

    fn includes(dir: &std::path::Path, files: &[(String, std::path::PathBuf)]) -> Result<(), String> {
        let lexical = |p: &std::path::Path| {
            let mut out = std::path::PathBuf::new();
            for c in p.components() {
                match c {
                    std::path::Component::ParentDir => _ = out.pop(),
                    std::path::Component::CurDir => {}
                    c => out.push(c),
                }
            }
            out
        };
        let held: Vec<std::path::PathBuf> = files.iter().map(|(_, p)| lexical(p)).collect();
        let lib = std::fs::read_to_string(dir.join("src/lib.rs")).map_err(|e| format!("src/lib.rs: {e}"))?;
        if !lib.trim_end().ends_with(INCLUDED) {
            return Err(format!("src/lib.rs must end with `{INCLUDED}`"));
        }
        let check = |name: &str, path: &std::path::Path, line: &str, rest: &str| -> Result<(), String> {
            let rest = rest.trim_start();
            if line.trim() == INCLUDED {
                return Ok(());
            }
            let literal = rest.strip_prefix('"').and_then(|r| r.split_once('"')).map(|(l, _)| l).filter(|l| !l.contains('\\'));
            let Some(literal) = literal else { return Err(format!("{name}: `{}`: code() cannot tell what this includes", line.trim())) };
            let target = lexical(&path.parent().unwrap_or(dir).join(literal));
            if !held.contains(&target) {
                return Err(format!("{name} includes {literal}, which code() does not hold: name it in build.rs (`also`)"));
            }
            Ok(())
        };
        let word_start = |line: &str, at: usize| !line[..at].bytes().next_back().is_some_and(|b| b.is_ascii_alphanumeric() || b == b'_');
        for (name, path) in files.iter().filter(|(name, _)| name.ends_with(".rs")) {
            let text = std::fs::read_to_string(path).map_err(|e| format!("{name}: {e}"))?;
            for line in text.lines().filter(|l| !l.trim_start().starts_with("//")) {
                for word in ["include_str", "include_bytes", "include"] {
                    for (at, _) in line.match_indices(word) {
                        if !word_start(line, at) {
                            continue;
                        }
                        let Some(after_bang) = line[at + word.len()..].trim_start().strip_prefix('!') else { continue };
                        let after_bang = after_bang.trim_start();
                        let Some(rest) = after_bang.strip_prefix(['(', '[', '{']) else { continue };
                        check(name, path, line, rest)?;
                    }
                }
                if line.contains("#[") || line.contains("#![") {
                    for (at, _) in line.match_indices("path") {
                        if !word_start(line, at) {
                            continue;
                        }
                        let Some(rest) = line[at + 4..].trim_start().strip_prefix('=') else { continue };
                        check(name, path, line, rest)?;
                    }
                }
            }
        }
        Ok(())
    }
}

fn dependencies(manifest: &str) -> Result<Vec<String>, String> {
    let (mut section, mut names) = (String::new(), Vec::new());
    for line in manifest.lines().map(|l| l.split('#').next().unwrap_or("").trim()).filter(|l| !l.is_empty()) {
        if let Some(head) = line.strip_prefix('[') {
            section = head.trim_end_matches(']').trim().to_string();
            if section.starts_with("target.") && (section.ends_with(".dependencies") || section.contains(".dependencies.")) {
                return Err(format!("Cargo.toml: [{section}]: code() does not read one target's dependencies"));
            }
            if let Some(name) = section.strip_prefix("dependencies.") {
                names.push(name.to_string());
            }
        } else if section == "dependencies" {
            names.push(line.split(['=', '.']).next().unwrap_or("").trim().trim_matches('"').to_string());
        }
    }
    names.sort();
    Ok(names)
}

const INCLUDED: &str = "include!(concat!(env!(\"OUT_DIR\"), \"/code.rs\"));";

const HASH: &str = include_str!("hash.rs");

const PROGRAM: &str = r#"
pub fn program() -> u128 {
    use std::hash::{BuildHasher, Hasher};
    let running = if cfg!(target_os = "linux") { std::fs::read("/proc/self/exe") } else { std::env::current_exe().and_then(std::fs::read) };
    running.map_or_else(|_| with(std::hash::RandomState::new().build_hasher().finish() as u128, std::process::id() as u128), |b| hash(&b))
}

"#;
