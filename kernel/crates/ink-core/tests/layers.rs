//! The kernel's layers: each crate builds only on those below it. This table is
//! the layering (docs/CORE.md, Layers); a crate not in it, or a dependency it
//! does not allow, fails here.

use std::collections::BTreeSet;
use std::path::Path;

/// A test's own dependencies are free.
const LAYERS: &[(&str, &[&str])] = &[
    ("ink-core", &[]),
    ("ink-mma", &[]),
    ("ink-kernel", &["ink-core"]),
    ("ink-io", &["ink-core", "ink-kernel"]),
    ("ink-lang", &["ink-core", "ink-kernel", "ink-io"]),
    ("ink", &["ink-core", "ink-kernel", "ink-io", "ink-lang"]),
    ("ink-claims", &[]),
    ("ink-formula", &["ink-claims"]),
    ("ink-ratings", &["ink-claims", "ink-formula", "ink-lang"]),
    ("ink-cli", &["ink", "ink-claims", "ink-ratings"]),
];

fn uncommented(line: &str) -> &str {
    let mut quote = None;
    for (i, c) in line.char_indices() {
        match (quote, c) {
            (Some(q), c) if c == q => quote = None,
            (None, '"' | '\'') => quote = Some(c),
            (None, '#') => return line[..i].trim(),
            _ => {}
        }
    }
    line.trim()
}

fn key_parts(key: &str) -> Vec<String> {
    let (mut parts, mut part, mut quote) = (vec![], String::new(), None);
    for c in key.trim().chars() {
        match (quote, c) {
            (Some(q), c) if c == q => quote = None,
            (Some(_), c) => part.push(c),
            (None, '"' | '\'') => quote = Some(c),
            (None, '.') => parts.push(std::mem::take(&mut part).trim().to_string()),
            (None, c) => part.push(c),
        }
    }
    parts.push(part.trim().to_string());
    parts
}

fn field(table: &str, name: &str) -> Option<String> {
    let inner = table.trim().strip_prefix('{')?.strip_suffix('}')?;
    inner.split(',').find_map(|kv| {
        let (k, v) = kv.split_once('=')?;
        (key_parts(k) == [name]).then(|| v.trim().trim_matches(['"', '\'']).to_string())
    })
}

#[derive(Default)]
struct Dep {
    key: String,
    package: Option<String>,
    path: Option<String>,
    workspace: bool,
}

impl Dep {
    fn crate_name(&self) -> String {
        let dir = self.path.as_deref().and_then(|p| Path::new(p).file_name()).map(|d| d.to_string_lossy().into_owned());
        self.package.clone().or(dir).unwrap_or_else(|| self.key.clone())
    }
}

fn manifest(text: &str) -> (String, Vec<(String, Dep)>) {
    let (mut name, mut deps, mut section): (String, Vec<(String, Dep)>, Vec<String>) = (String::new(), vec![], vec![]);
    let mut open: Option<usize> = None;
    for line in text.lines().map(uncommented) {
        if let Some(h) = line.strip_prefix('[') {
            section = key_parts(h.trim_end_matches(']'));
            open = None;
            if let Some(at) = section.iter().position(|p| p.ends_with("dependencies")).filter(|&at| at + 2 == section.len()) {
                deps.push((section[..=at].join("."), Dep { key: section[at + 1].clone(), ..Dep::default() }));
                open = Some(deps.len() - 1);
            }
            continue;
        }
        let Some((key, value)) = line.split_once('=') else { continue };
        let (key, value) = (key_parts(key), value.trim());
        let text_value = value.trim_matches(['"', '\'']).to_string();
        if let Some(d) = open {
            let dep = &mut deps[d].1;
            match key.as_slice() {
                [k] if k == "package" => dep.package = Some(text_value),
                [k] if k == "path" => dep.path = Some(text_value),
                [k] if k == "workspace" => dep.workspace = value == "true",
                _ => {}
            }
        } else if section == ["package"] && key == ["name"] {
            name = text_value;
        } else if section.last().is_some_and(|s| s.ends_with("dependencies")) {
            let at = section.join(".");
            let found = deps.iter().position(|(s, d)| *s == at && d.key == key[0]);
            let d = found.unwrap_or_else(|| {
                deps.push((at, Dep { key: key[0].clone(), ..Dep::default() }));
                deps.len() - 1
            });
            let dep = &mut deps[d].1;
            match key.get(1).map(String::as_str) {
                None => {
                    dep.package = field(value, "package").or(dep.package.take());
                    dep.path = field(value, "path").or(dep.path.take());
                    dep.workspace |= field(value, "workspace").as_deref() == Some("true");
                }
                Some("package") => dep.package = Some(text_value),
                Some("path") => dep.path = Some(text_value),
                Some("workspace") => dep.workspace = value == "true",
                Some(_) => {}
            }
        }
    }
    (name, deps)
}

fn depends_on(text: &str, workspace: &[(String, Dep)], ours: &BTreeSet<&str>) -> (String, BTreeSet<String>) {
    let (name, deps) = manifest(text);
    let mut out = BTreeSet::new();
    for (section, dep) in deps.iter().filter(|(s, _)| !s.ends_with("dev-dependencies")) {
        let resolved = match dep.workspace {
            true => workspace.iter().find(|(s, w)| s == "workspace.dependencies" && w.key == dep.key).map(|(_, w)| w.crate_name()),
            false => Some(dep.crate_name()),
        };
        let resolved = resolved.unwrap_or_else(|| panic!("{name}: {section} {} is the workspace's, which has no such dependency", dep.key));
        if ours.contains(resolved.as_str()) {
            out.insert(resolved);
        }
    }
    (name, out)
}

#[test]
fn each_crate_builds_only_on_the_layers_below_it() {
    let crates = Path::new(env!("CARGO_MANIFEST_DIR")).parent().unwrap();
    let ours: BTreeSet<&str> = LAYERS.iter().map(|l| l.0).collect();
    let workspace = manifest(&std::fs::read_to_string(crates.parent().unwrap().join("Cargo.toml")).unwrap()).1;
    let mut seen = BTreeSet::new();
    for dir in std::fs::read_dir(crates).unwrap() {
        let path = dir.unwrap().path().join("Cargo.toml");
        let Ok(text) = std::fs::read_to_string(&path) else { continue };
        let (name, deps) = depends_on(&text, &workspace, &ours);
        let Some((_, allowed)) = LAYERS.iter().find(|l| l.0 == name) else { panic!("{name} ({}) is in no layer: give it its place in LAYERS", path.display()) };
        let over: Vec<&String> = deps.iter().filter(|d| !allowed.contains(&d.as_str())).collect();
        assert!(over.is_empty(), "{name} depends on {over:?}, above or beside its layer (it may: {allowed:?})");
        seen.insert(name);
    }
    let gone: Vec<&&str> = ours.iter().filter(|c| !seen.contains(**c)).collect();
    assert!(gone.is_empty(), "in LAYERS, not in crates/: {gone:?}");
}

#[test]
fn a_manifest_is_read_as_cargo_reads_it() {
    let ours: BTreeSet<&str> = ["ink-core", "ink-lang", "ink-io", "ink-kernel", "ink-claims", "ink-ratings", "ink-formula"].into();
    let workspace = manifest("[workspace.dependencies] # ours\nink-core = { path = \"crates/ink-core\", version = \"1\" }\nclaims = { path = \"crates/ink-claims\" }\n").1;
    let text = "[package]\nname = \"x\" # a comment\n\
                [dependencies] # runtime\nink-core.workspace = true\nserde = \"1\" # not ours\nformula = { package = \"ink-formula\", version = \"1\" }\nclaims = { workspace = true }\n\
                [target.'cfg(unix)'.dependencies]\nink-lang = { path = \"../ink-lang\" }\n\
                [dependencies.\"io\"] # quoted\npath = \"../ink-io\"\n\
                [build-dependencies]\nr.package = \"ink-ratings\"\n\
                [dev-dependencies]\nink-kernel.workspace = true\n";
    let (name, deps) = depends_on(text, &workspace, &ours);
    assert_eq!(name, "x");
    assert_eq!(deps, ["ink-claims", "ink-core", "ink-formula", "ink-io", "ink-lang", "ink-ratings"].map(String::from).into());
}
