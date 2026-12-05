#[allow(dead_code)]
mod build {
    include!("../build/code.rs");
}
use build::{Code, SERDE};
use std::path::{Path, PathBuf};

struct Scratch(PathBuf);

impl Scratch {
    fn new(tag: &str) -> Scratch {
        let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("code-{tag}-{}", std::process::id()));
        _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        Scratch(dir)
    }
    fn write(&self, name: &str, text: &str) {
        let path = self.0.join(name);
        std::fs::create_dir_all(path.parent().unwrap()).unwrap();
        std::fs::write(path, text).unwrap();
    }
}

impl Drop for Scratch {
    fn drop(&mut self) {
        _ = std::fs::remove_dir_all(&self.0);
    }
}

const NONE: Code = Code { also: &[], ours: &[], theirs: &[] };

const LAST: &str = "include!(concat!(env!(\"OUT_DIR\"), \"/code.rs\"));";

#[test]
fn code_holds_every_file_of_the_crate_by_its_name() {
    let s = Scratch::new("files");
    s.write("crate/Cargo.toml", "[package]\nname = \"a\"\n");
    s.write("crate/src/lib.rs", &format!("mod deep;\n{LAST}\n"));
    s.write("crate/src/deep/mod.rs", "const DATA: &str = include_str!(\"data.txt\");\n");
    s.write("crate/src/deep/data.txt", "1\n");
    s.write("crate/src/.lib.rs.swp", "");
    s.write("crate/src/lib.rs~", "");
    s.write("crate/tests/t.rs", "");
    let dir = s.0.join("crate");
    let text = NONE.generate(&dir, "facts").unwrap();
    let held =
        |text: &str| -> Vec<String> { text.lines().filter_map(|l| l.trim().strip_prefix("h = with(with(h, hash(\"")).map(|l| l.split('"').next().unwrap().to_string()).collect() };
    assert_eq!(held(&text), ["Cargo.toml", "src/deep/data.txt", "src/deep/mod.rs", "src/lib.rs"]);
    for name in held(&text) {
        let rel = format!("/{name}");
        assert!(text.contains(&format!("hash(include_bytes!(concat!(env!(\"CARGO_MANIFEST_DIR\"), {rel:?})))")), "{name}\n{text}");
    }
    let read = |name: &str| format!("== {:#034x}", build::hash(&std::fs::read(dir.join(name)).unwrap()));
    assert!(text.contains(&read("src/deep/data.txt")) && text.contains(&read("src/lib.rs")), "{text}");
    s.write("crate/src/deep/data.txt", "2\n");
    let changed = NONE.generate(&dir, "facts").unwrap();
    assert!(changed.contains(&read("src/deep/data.txt")) && changed != text, "a file's bytes");
    s.write("crate/src/deep/data.txt", "1\n");
    assert_eq!(NONE.generate(&dir, "facts").unwrap(), text);
    assert_ne!(NONE.generate(&dir, "other facts").unwrap(), text, "how it is compiled");
    s.write("crate/src/new.rs", "");
    assert_eq!(held(&NONE.generate(&dir, "facts").unwrap()), ["Cargo.toml", "src/deep/data.txt", "src/deep/mod.rs", "src/lib.rs", "src/new.rs"], "a file added");
    s.write("std/std.ink", "");
    let also = Code { also: &["../std"], ..NONE };
    assert!(held(&also.generate(&dir, "facts").unwrap()).contains(&"../std/std.ink".to_string()));
    assert!(Code { also: &["../none"], ..NONE }.generate(&dir, "facts").is_err(), "a named file that is not there");
    s.write("crate/src/lib.rs", &format!("{LAST}\nmod deep;\n"));
    assert!(NONE.generate(&dir, "facts").unwrap_err().contains("must end with"));
}

#[test]
fn a_source_that_includes_what_code_does_not_hold_stops_the_build() {
    let s = Scratch::new("includes");
    s.write("crate/Cargo.toml", "[package]\nname = \"a\"\n");
    s.write("std/std.ink", "");
    s.write("crate/src/own.txt", "");
    let dir = s.0.join("crate");
    let with = |lib: &str, code: &Code| {
        s.write("crate/src/lib.rs", &format!("{lib}\n{LAST}\n"));
        code.generate(&dir, "facts")
    };
    let std = Code { also: &["../std"], ..NONE };
    for (source, outside) in [
        ("const S: &str = include_str!(\"../../std/std.ink\");", true),
        ("const S: &str = include_str![\"../../std/std.ink\"];", true),
        ("const S: &str = include_str!{\"../../std/std.ink\"};", true),
        ("const S: &str = include_str ! (\"../../std/std.ink\");", true),
        ("const S: &[u8] = include_bytes! ( \"../../std/std.ink\" );", true),
        ("include!(\"../../std/std.ink\");", true),
        ("#[path = \"../../std/std.ink\"]\nmod std;", true),
        ("#[cfg_attr(all(), path = \"../../std/std.ink\")]\nmod std;", true),
        ("const S: &str = include_str!(\"own.txt\");", false),
        ("// include_str!(\"../../std/std.ink\") was here", false),
        ("const WORDS: [&str; 2] = [\"include_str!\", \"#[path\"];", false),
    ] {
        assert_eq!(with(source, &NONE).is_err(), outside, "{source}");
        assert!(with(source, &std).is_ok(), "{source}, the folder named");
    }
    for source in ["include!(concat!(env!(\"OUT_DIR\"), \"/other.rs\"));", "const S: &str = include_str!(concat!(\"a\", \".txt\"));"] {
        assert!(with(source, &std).is_err(), "{source}");
    }
}

#[test]
fn every_dependency_in_the_manifest_is_named() {
    let s = Scratch::new("deps");
    s.write("crate/src/lib.rs", LAST);
    let dir = s.0.join("crate");
    let with = |manifest: &str, code: &Code| {
        s.write("crate/Cargo.toml", manifest);
        code.generate(&dir, "facts")
    };
    let manifest = "[package]\nname = \"a\"\n\n[dependencies]\n# the core\nink-core.workspace = true\nink-io = { path = \"../ink-io\" } # beside it\nlibm = \"0.2\"\nserde = { version = \"1\", features = [\"derive\"] }\n\n[dev-dependencies]\nsyn = \"3\"\n";
    let all = Code { also: &[], ours: &["ink-core", "ink-io"], theirs: &[("libm", "libm::Libm<f64>"), SERDE] };
    let text = with(manifest, &all).unwrap();
    for line in
        ["code_own::with(h, ink_core::code())", "code_own::with(h, ink_io::code())", "std::any::TypeId::of::<libm::Libm<f64>>()", "std::any::TypeId::of::<serde::de::IgnoredAny>()"]
    {
        assert!(text.contains(line), "{line}\n{text}");
    }
    assert!(
        text.contains("type_name::<libm::Libm<f64>>().starts_with(\"libm::\")") && text.contains("type_name::<serde::de::IgnoredAny>().starts_with(\"serde_core::\")"),
        "{text}"
    );
    assert!(with(manifest, &Code { theirs: &[SERDE], ..all }).unwrap_err().contains("libm"));
    assert!(with(manifest, &Code { ours: &["ink-core"], ..all }).is_err());
    assert!(with(&manifest.replace("libm = \"0.2\"\n", ""), &all).is_err());
    assert!(with(&manifest.replace("libm = \"0.2\"\n", "").replace("[dev-dependencies]", "[dependencies.libm]\nversion = \"0.2\"\n\n[dev-dependencies]"), &all).is_ok());
    assert!(with(&format!("{manifest}\n[target.'cfg(unix)'.dependencies]\nlibc = \"0.2\"\n"), &all).is_err());
    assert!(with(&format!("{manifest}\n[target.'cfg(unix)'.dependencies.libc]\nversion = \"0.2\"\n"), &all).is_err());
    assert!(with(&format!("{manifest}\n[target.'cfg(unix)'.dev-dependencies]\nlibc = \"0.2\"\n"), &all).is_ok());
}

fn workspace(s: &Scratch) {
    let helper = format!("include!({:?});", concat!(env!("CARGO_MANIFEST_DIR"), "/build/code.rs"));
    let package = |name: &str, deps: &str| format!("[package]\nname = \"{name}\"\nversion = \"0.1.0\"\nedition = \"2024\"\n\n[dependencies]\n{deps}");
    s.write("ws/Cargo.toml", "[workspace]\nmembers = [\"base\", \"dep\", \"mid\", \"top\"]\nresolver = \"3\"\n");
    s.write("ws/base/Cargo.toml", &package("base", ""));
    s.write("ws/base/build.rs", &format!("{helper}\nfn main() {{\n    Code {{ also: &[], ours: &[], theirs: &[] }}.write();\n}}\n"));
    s.write("ws/base/src/lib.rs", &format!("pub fn one() -> u32 {{\n    1\n}}\n{LAST}\n"));
    s.write("ws/dep/Cargo.toml", &package("dep", ""));
    s.write("ws/dep/src/lib.rs", "pub struct Theirs;\n");
    s.write("ws/mid/Cargo.toml", &package("mid", "base = { path = \"../base\" }\ndep = { path = \"../dep\" }\n"));
    s.write("ws/mid/build.rs", &format!("{helper}\nfn main() {{\n    Code {{ also: &[], ours: &[\"base\"], theirs: &[(\"dep\", \"dep::Theirs\")] }}.write();\n}}\n"));
    s.write("ws/mid/src/lib.rs", &format!("{LAST}\n"));
    s.write("ws/top/Cargo.toml", &package("top", "base = { path = \"../base\" }\nmid = { path = \"../mid\" }\n"));
    s.write("ws/top/src/main.rs", "fn main() {\n    println!(\"{:032x} {:032x}\", base::code(), mid::code());\n}\n");
}

fn copy_tree(from: &Path, to: &Path) {
    std::fs::create_dir_all(to).unwrap();
    for e in std::fs::read_dir(from).unwrap().flatten() {
        if e.file_name() == "target" || e.file_name() == "Cargo.lock" {
            continue;
        }
        let dst = to.join(e.file_name());
        if e.path().is_dir() {
            copy_tree(&e.path(), &dst);
        } else {
            std::fs::copy(e.path(), dst).unwrap();
        }
    }
}

fn cargo(dir: &Path) -> std::process::Command {
    let mut cmd = std::process::Command::new(std::env::var_os("CARGO").unwrap_or_else(|| "cargo".into()));
    for (k, _) in std::env::vars_os() {
        if k.to_str().is_some_and(|k| (k.starts_with("CARGO_") && k != "CARGO_HOME") || k == "RUSTFLAGS" || k == "OUT_DIR") {
            cmd.env_remove(k);
        }
    }
    cmd.current_dir(dir).env("CARGO_TARGET_DIR", dir.join("target")).args(["--quiet", "--offline"]);
    cmd
}

fn built(dir: &Path) -> (String, String) {
    let out = cargo(dir).args(["run", "-p", "top"]).output().unwrap();
    assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
    let said = String::from_utf8(out.stdout).unwrap();
    let (base, mid) = said.trim().split_once(' ').unwrap();
    assert!(base.len() == 32 && mid.len() == 32 && base != mid, "{said}");
    (base.to_string(), mid.to_string())
}

#[test]
fn code_changes_with_the_crate_and_what_it_is_built_on_and_with_nothing_else() {
    let s = Scratch::new("built");
    workspace(&s);
    let ws = s.0.join("ws");
    let edit = |name: &str, from: &str, to: &str| {
        let text = std::fs::read_to_string(ws.join(name)).unwrap();
        assert!(text.contains(from), "{name}: {from}");
        std::fs::write(ws.join(name), text.replace(from, to)).unwrap();
    };
    let (base, mid) = built(&ws);
    assert_eq!(built(&ws), (base.clone(), mid.clone()), "built again");
    edit("top/src/main.rs", "fn main() {", "fn main() {\n    println!();");
    assert_eq!(built(&ws), (base.clone(), mid.clone()), "a change to the program built on them");
    edit("mid/src/lib.rs", "include!(", "// a note\ninclude!(");
    let (b, mid2) = built(&ws);
    assert!(b == base && mid2 != mid, "a change to mid: base {base} -> {b}, mid {mid} -> {mid2}");
    edit("base/src/lib.rs", "    1\n", "    2\n");
    let (base3, mid3) = built(&ws);
    assert!(base3 != base && mid3 != mid2, "a change to base: base {base} -> {base3}, mid {mid2} -> {mid3}");
    edit("base/src/lib.rs", "    2\n", "    1\n");
    assert_eq!(built(&ws), (base.clone(), mid2), "base as it was");
    std::fs::write(ws.join("base/src/data.txt"), "1").unwrap();
    edit("base/src/lib.rs", "pub fn one", "pub const DATA: &str = include_str!(\"data.txt\");\npub fn one");
    let (base4, _) = built(&ws);
    std::fs::write(ws.join("base/src/data.txt"), "2").unwrap();
    let (base5, mid5) = built(&ws);
    assert!(base4 != base && base5 != base4, "a file base includes: {base} -> {base4} -> {base5}");
    edit("dep/Cargo.toml", "version = \"0.1.0\"", "version = \"0.1.1\"");
    let (b, mid6) = built(&ws);
    assert!(b == base5 && mid6 != mid5, "dep at another version: base {base5} -> {b}, mid {mid5} -> {mid6}");
    edit("dep/Cargo.toml", "[dependencies]\n", "[features]\nextra = []\n\n[dependencies]\n");
    edit("mid/Cargo.toml", "dep = { path = \"../dep\" }\n", "dep = { path = \"../dep\", features = [\"extra\"] }\n");
    let (b, mid6b) = built(&ws);
    assert!(b == base5 && mid6b != mid6, "dep feature change: base {base5} -> {b}, mid {mid6} -> {mid6b}");
    edit("Cargo.toml", "resolver = \"3\"\n", "resolver = \"3\"\n\n[profile.dev]\nopt-level = 1\n");
    let (base7, mid7) = built(&ws);
    assert!(base7 != base5 && mid7 != mid6b, "another optimization level");
    edit("Cargo.toml", "opt-level = 1\n", "opt-level = 1\noverflow-checks = false\n");
    let (base7b, mid7b) = built(&ws);
    // `overflow-checks` reaches crates through their dependencies' TypeIds (`mid`
    // has `dep`, `base` has none).
    assert!(base7b == base7 && mid7b != mid7, "overflow-checks change: {base7} -> {base7b}, {mid7} -> {mid7b}");
    let (base7, mid7) = (base7b, mid7b);
    let copy = s.0.join("elsewhere/deeper/ws");
    copy_tree(&ws, &copy);
    assert_eq!(built(&copy), (base7, mid7), "the same sources in another folder");
}

#[cfg(target_os = "linux")]
fn said_and_padded(path: &Path) -> (String, String) {
    use std::io::Write;
    // A file just written cannot be run while a process another test just forked
    // still holds it open.
    let said = |p: &Path| loop {
        match std::process::Command::new(p).output() {
            Err(e) if e.kind() == std::io::ErrorKind::ExecutableFileBusy => std::thread::sleep(std::time::Duration::from_millis(10)),
            out => break String::from_utf8(out.unwrap().stdout).unwrap(),
        }
    };
    let copy = path.with_extension("padded");
    std::fs::copy(path, &copy).unwrap();
    std::fs::File::options().append(true).open(&copy).unwrap().write_all(b"another program").unwrap();
    (said(path), said(&copy))
}

#[cfg(target_os = "linux")]
#[test]
fn a_source_changed_while_its_crate_was_built_leaves_the_code_the_programs_alone() {
    // Cargo runs a build script when the build starts and compiles its crate after
    // the dependencies: here the build script edits a source after reading it.
    let s = Scratch::new("changed");
    workspace(&s);
    let ws = s.0.join("ws");
    let top = ws.join("target/debug/top");
    built(&ws);
    let (ours, theirs) = said_and_padded(&top);
    assert_eq!(ours, theirs, "a program's bytes are not in the code");
    let script = std::fs::read_to_string(ws.join("base/build.rs")).unwrap();
    let edits = "    let lib = std::fs::read_to_string(\"src/lib.rs\").unwrap();\n    if lib.contains(\"    1\\n\") {\n        std::fs::write(\"src/lib.rs\", lib.replace(\"    1\\n\", \"    2\\n\")).unwrap();\n    }\n}\n";
    std::fs::write(ws.join("base/build.rs"), format!("{}{edits}", script.trim_end().strip_suffix('}').unwrap())).unwrap();
    let (base, mid) = built(&ws);
    assert!(std::fs::read_to_string(ws.join("base/src/lib.rs")).unwrap().contains("    2\n"));
    let (ours, theirs) = said_and_padded(&top);
    assert_eq!(ours.trim(), format!("{base} {mid}"), "the same program run again");
    let (theirs_base, theirs_mid) = theirs.trim().split_once(' ').unwrap();
    assert!(theirs_base != base && theirs_mid != mid, "another program: {ours} {theirs}");
    let (base2, mid2) = built(&ws);
    assert!(base2 != base && mid2 != mid);
    let (ours, theirs) = said_and_padded(&top);
    assert_eq!((ours.trim(), ours.trim()), (theirs.trim(), format!("{base2} {mid2}").as_str()));
}

#[cfg(target_os = "linux")]
#[test]
fn two_checkouts_sharing_a_target_dir_do_not_report_the_others_code() {
    // Two checkouts built into one CARGO_TARGET_DIR: Cargo may reuse ws1's
    // generated code.rs for ws2's mid. Hashing relative to CARGO_MANIFEST_DIR
    // catches the mismatch, falling back to the program-only key.
    let s = Scratch::new("shared-target");
    workspace(&s);
    let ws1 = s.0.join("ws");
    std::fs::write(ws1.join("mid/src/lib.rs"), format!("pub fn val() -> u32 {{\n    1\n}}\n{LAST}\n")).unwrap();
    std::fs::write(ws1.join("top/src/main.rs"), "fn main() {\n    println!(\"{} {:032x} {:032x}\", mid::val(), base::code(), mid::code());\n}\n").unwrap();
    let ws2 = s.0.join("ws2");
    copy_tree(&ws1, &ws2);
    let shared_target = s.0.join("shared-target");
    let run_in = |dir: &Path| -> (u32, String, String) {
        let out = cargo(dir).env("CARGO_TARGET_DIR", &shared_target).args(["run", "-p", "top"]).output().unwrap();
        assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
        let said = String::from_utf8(out.stdout).unwrap();
        let parts: Vec<&str> = said.split_whitespace().collect();
        (parts[0].parse().unwrap(), parts[1].to_string(), parts[2].to_string())
    };
    let (val1, base1, mid1) = run_in(&ws1);
    assert_eq!(val1, 1);
    // Backdate ws2's mid files so Cargo skips its build script, then bump base's
    // mtime (same bytes) so Cargo recompiles mid in ws2 against ws1's code.rs.
    let mid_lib2 = ws2.join("mid/src/lib.rs");
    std::fs::write(&mid_lib2, std::fs::read_to_string(&mid_lib2).unwrap().replace("    1\n", "    424242\n")).unwrap();
    let old = std::time::SystemTime::UNIX_EPOCH + std::time::Duration::from_secs(1_700_000_000);
    for rel in ["mid/Cargo.toml", "mid/build.rs", "mid/src/lib.rs"] {
        std::fs::File::options().write(true).open(ws2.join(rel)).unwrap().set_modified(old).unwrap();
    }
    let future = std::time::SystemTime::now() + std::time::Duration::from_secs(10);
    std::fs::File::options().write(true).open(ws2.join("base/src/lib.rs")).unwrap().set_modified(future).unwrap();
    let (val2, base2, mid2) = run_in(&ws2);
    assert_eq!(val2, 424242, "ws2 did not compile its own mid");
    assert_eq!(base2, base1, "unchanged base kept its key");
    assert_ne!(mid2, mid1, "ws2 compiled mid={val2} but reported ws1's code key {mid1}");
    let (ours, theirs) = said_and_padded(&shared_target.join("debug/top"));
    let theirs_mid = theirs.split_whitespace().nth(2).unwrap();
    assert_ne!(theirs_mid, mid2, "ws2 did not fall back to program-only key: {ours} {theirs}");
}

#[cfg(all(target_os = "linux", any(target_arch = "x86_64", target_arch = "aarch64")))]
fn opened(dirs: &[PathBuf], run: impl FnOnce()) -> Vec<PathBuf> {
    use std::io::Read;
    use std::os::fd::FromRawFd;
    use std::os::unix::ffi::OsStrExt;
    unsafe extern "C" {
        fn inotify_init1(flags: i32) -> i32;
        fn inotify_add_watch(fd: i32, path: *const std::ffi::c_char, mask: u32) -> i32;
    }
    const NONBLOCK: i32 = 0o4000;
    const OPEN: u32 = 0x20;
    // SAFETY: `NONBLOCK` is a valid `inotify_init1` flag with no pointer arguments.
    let fd = unsafe { inotify_init1(NONBLOCK) };
    assert!(fd >= 0);
    // SAFETY: `fd >= 0` is a newly created inotify descriptor owned solely by `events`.
    let mut events = unsafe { std::fs::File::from_raw_fd(fd) };
    let watches: Vec<i32> = dirs
        .iter()
        .map(|d| {
            let path = std::ffi::CString::new(d.as_os_str().as_bytes()).unwrap();
            // SAFETY: `fd` is owned and live in `events`, and `path.as_ptr()` is a valid NUL-terminated string.
            let w = unsafe { inotify_add_watch(fd, path.as_ptr(), OPEN) };
            assert!(w >= 0, "{}", d.display());
            w
        })
        .collect();
    run();
    // Each event: the watch, its mask, a cookie and the name's length, then the name
    // padded with 0s.
    let (mut seen, mut buf) = (Vec::new(), vec![0u8; 1 << 16]);
    while let Ok(n) = events.read(&mut buf) {
        let mut at = 0;
        while at < n {
            let word = |k: usize| i32::from_ne_bytes(buf[at + 4 * k..at + 4 * k + 4].try_into().unwrap());
            let len = word(3) as usize;
            let name: Vec<u8> = buf[at + 16..at + 16 + len].iter().copied().take_while(|&b| b != 0).collect();
            let dir = &dirs[watches.iter().position(|&w| w == word(0)).unwrap()];
            seen.push(dir.join(std::ffi::OsStr::from_bytes(&name)));
            at += 16 + len;
        }
    }
    seen
}

#[cfg(all(target_os = "linux", any(target_arch = "x86_64", target_arch = "aarch64")))]
#[test]
fn the_compiler_reads_the_crate_before_the_constants_read_it_again() {
    // A source is hashed by the build script, read by the compiler, then hashed in
    // code.rs's constants, which lib.rs includes last: read first, a later change
    // would compile under the old hash.
    let s = Scratch::new("order");
    workspace(&s);
    let ws = s.0.join("ws");
    std::fs::write(ws.join("base/src/data.txt"), "1").unwrap();
    std::fs::write(ws.join("base/src/deep.rs"), "pub const DATA: &str = include_str!(\"data.txt\");\n").unwrap();
    let lib = std::fs::read_to_string(ws.join("base/src/lib.rs")).unwrap();
    std::fs::write(ws.join("base/src/lib.rs"), format!("pub mod deep;\n{lib}")).unwrap();
    built(&ws);
    fn find(dir: &Path, into: &mut Vec<PathBuf>) {
        for e in std::fs::read_dir(dir).unwrap().flatten() {
            if e.path().is_dir() {
                find(&e.path(), into);
            } else if e.file_name() == "code.rs" && e.path().to_string_lossy().contains("base") {
                into.push(e.path());
            }
        }
    }
    let mut code = Vec::new();
    find(&ws.join("target/debug/build"), &mut code);
    assert_eq!(code.len(), 1, "{code:?}");
    let src = ws.join("base/src");
    std::fs::write(src.join("data.txt"), "2").unwrap();
    let seen = opened(&[src.clone(), code[0].parent().unwrap().to_path_buf()], || _ = built(&ws));
    let at = |path: &Path| -> Vec<usize> { seen.iter().enumerate().filter(|(_, p)| *p == path).map(|(i, _)| i).collect() };
    let (written, included) = match at(&code[0])[..] {
        [w, c] => (w, c),
        _ => panic!("code.rs opened {:?}:\n{seen:#?}", at(&code[0])),
    };
    for name in ["lib.rs", "deep.rs", "data.txt"] {
        let opens = at(&src.join(name));
        let (script, compiler, constant) =
            (opens.iter().filter(|&&i| i < written).count(), opens.iter().filter(|&&i| i > written && i < included).count(), opens.iter().filter(|&&i| i > included).count());
        assert!(script >= 1 && compiler == 1 && constant == 1, "{name}: opened {script} times by the build script, then {compiler}, then {constant} after code.rs:\n{seen:#?}");
    }
}
