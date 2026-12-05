//! Shared by path with sim's ink-ext tests (and those built on it): the includer defines INK and ROOT.
#![allow(dead_code)]

use serde_json::Value;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};

pub use super::{INK, ROOT};

pub const THREADS: &str = "4";

pub fn stop_in(s: f64) -> String {
    stop_at(s).0
}

pub fn stop_at(s: f64) -> (String, std::time::SystemTime) {
    let stop = std::time::SystemTime::now() + std::time::Duration::from_secs_f64(s);
    ((stop.duration_since(std::time::UNIX_EPOCH).unwrap().as_secs_f64() + 3.0).to_string(), stop)
}

pub const PAST_CPU_S: f64 = 1.0;

pub fn once_the_work_runs<T>(first: f64, mut run: impl FnMut(f64) -> (bool, T)) -> (f64, T) {
    let mut s = first;
    loop {
        let (premise, out) = run(s);
        if premise || s >= 120.0 {
            return (s, out);
        }
        s *= 2.0;
    }
}

fn answered(what: &str, r: Run) -> Value {
    let d = r.json();
    let ok = d["ok"].as_bool() == Some(true);
    let want = if !ok {
        1
    } else if d["all_yes"] == Value::Bool(false) {
        3
    } else {
        0
    };
    assert_eq!(r.code, Some(want), "ink {what} -> ok={ok}, all_yes {}, exited {:?}:\n{}", d["all_yes"], r.code, r.stderr);
    d
}

pub fn root(rel: &str) -> String {
    format!("{ROOT}/{rel}")
}

pub fn fixture(name: &str) -> String {
    root(&format!("tests/fixtures/{name}"))
}

pub fn no_cache() -> bool {
    std::env::var_os("INK_NO_CACHE").is_some()
}

pub fn not_built(text: &str) -> bool {
    text.split("the ").any(|s| s.split_once(" package, not in this build").is_some_and(|(p, _)| !p.is_empty() && !p.contains(' ')))
}

#[derive(Debug)]
pub struct Run {
    pub stdout: String,
    pub stderr: String,
    pub code: Option<i32>,
}

impl Run {
    pub fn json(&self) -> Value {
        serde_json::from_str(&self.stdout).unwrap_or_else(|e| panic!("non-JSON output ({e}):\n{}\n{}", self.stdout, self.stderr))
    }
}

pub struct Ink {
    cmd: Command,
    args: Vec<String>,
}

impl Ink {
    pub fn new<S: AsRef<std::ffi::OsStr>>(args: impl IntoIterator<Item = S>) -> Ink {
        let mut cmd = Command::new(INK);
        let args: Vec<_> = args.into_iter().map(|a| a.as_ref().to_string_lossy().into_owned()).collect();
        cmd.args(&args).current_dir(ROOT).env("RAYON_NUM_THREADS", THREADS);
        Ink { cmd, args }
    }
    pub fn cwd(mut self, dir: impl AsRef<Path>) -> Ink {
        self.cmd.current_dir(dir);
        self
    }
    pub fn env(mut self, k: &str, v: impl AsRef<std::ffi::OsStr>) -> Ink {
        self.cmd.env(k, v);
        self
    }
    pub fn env_remove(mut self, k: &str) -> Ink {
        self.cmd.env_remove(k);
        self
    }
    pub fn stdin(self, text: &str) -> Run {
        self.go(Some(text))
    }
    pub fn run(self) -> Run {
        self.go(None)
    }
    fn go(mut self, input: Option<&str>) -> Run {
        use std::io::Write;
        self.cmd.stdin(if input.is_some() { Stdio::piped() } else { Stdio::null() }).stdout(Stdio::piped()).stderr(Stdio::piped());
        let mut child = self.cmd.spawn().unwrap_or_else(|e| panic!("cannot run {INK}: {e}"));
        if let Some(text) = input {
            child.stdin.take().unwrap().write_all(text.as_bytes()).unwrap();
        }
        let out = child.wait_with_output().unwrap();
        Run { stdout: String::from_utf8_lossy(&out.stdout).into_owned(), stderr: String::from_utf8_lossy(&out.stderr).into_owned(), code: out.status.code() }
    }
    #[cfg(target_os = "linux")]
    pub fn cpu_past(mut self, stop: std::time::SystemTime) -> (Value, f64) {
        let what = self.args.join(" ");
        self.cmd.stdin(Stdio::null()).stdout(Stdio::piped()).stderr(Stdio::piped());
        let mut child = self.cmd.spawn().unwrap_or_else(|e| panic!("cannot run {INK}: {e}"));
        let read = |mut r: Box<dyn std::io::Read + Send>| {
            std::thread::spawn(move || {
                let mut s = String::new();
                _ = r.read_to_string(&mut s);
                s
            })
        };
        let (out, err) = (read(Box::new(child.stdout.take().unwrap())), read(Box::new(child.stderr.take().unwrap())));
        let stat = || {
            let s = std::fs::read_to_string(format!("/proc/{}/stat", child.id())).ok()?;
            let f: Vec<&str> = s.rsplit_once(')')?.1.split_whitespace().collect();
            Some((f[0] == "Z", (f[11].parse::<f64>().ok()? + f[12].parse::<f64>().ok()?) / 100.0))
        };
        if let Ok(d) = stop.duration_since(std::time::SystemTime::now()) {
            std::thread::sleep(d);
        }
        let (_, before) = stat().expect("the call's process");
        let after = loop {
            match stat() {
                Some((true, cpu)) => break cpu,
                Some(_) => std::thread::sleep(std::time::Duration::from_millis(5)),
                None => panic!("the call's process was reaped unread"),
            }
        };
        let code = child.wait().unwrap().code();
        let r = Run { stdout: out.join().unwrap(), stderr: err.join().unwrap(), code };
        (answered(&what, r), after - before)
    }
    #[cfg(not(target_os = "linux"))]
    pub fn cpu_past(self, _stop: std::time::SystemTime) -> (Value, f64) {
        (self.any(), 0.0)
    }
    pub fn any(self) -> Value {
        let what = self.args.join(" ");
        answered(&what, self.run())
    }
    pub fn ok(self) -> Value {
        let what = self.args.join(" ");
        let d = self.any();
        assert!(d["ok"].as_bool() == Some(true), "ink {what} -> not ok:\n{}", pretty(&d));
        d
    }
    pub fn err(self) -> Value {
        let what = self.args.join(" ");
        let d = self.any();
        assert!(d["ok"].as_bool() == Some(false), "ink {what} -> ok, expected an error:\n{}", pretty(&d));
        d
    }
    pub fn text(self) -> String {
        let what = self.args.join(" ");
        let r = self.run();
        assert_eq!(r.code, Some(0), "ink {what} exited {:?}:\n{}\n{}", r.code, r.stdout, r.stderr);
        r.stdout
    }
}

pub fn ink<S: AsRef<std::ffi::OsStr>>(args: impl IntoIterator<Item = S>) -> Value {
    Ink::new(args).ok()
}

pub fn ink_err<S: AsRef<std::ffi::OsStr>>(args: impl IntoIterator<Item = S>) -> Value {
    Ink::new(args).err()
}

pub fn records(t: &Value) -> Vec<Value> {
    let cols: Vec<&str> = t["columns"].as_array().unwrap_or_else(|| panic!("not a table: {t}")).iter().map(|c| c.as_str().unwrap()).collect();
    let rows = t["rows"].as_array().unwrap_or_else(|| panic!("not a table: {t}"));
    rows.iter()
        .map(|row| {
            let mut r = serde_json::Map::new();
            for (c, v) in cols.iter().zip(row.as_array().unwrap()) {
                let mut path: Vec<&str> = c.split('.').collect();
                let last = path.pop().unwrap();
                let mut o = &mut r;
                for u in path {
                    o = o.entry(u).or_insert_with(|| Value::Object(Default::default())).as_object_mut().unwrap();
                }
                o.insert(last.to_string(), v.clone());
            }
            Value::Object(r)
        })
        .collect()
}

pub fn pretty(v: &Value) -> String {
    let s = serde_json::to_string_pretty(v).unwrap();
    if s.len() > 4000 { format!("{}...", &s[..s.floor_char_boundary(4000)]) } else { s }
}

pub fn verdict(row: &Value) -> String {
    let st = match row["status"].as_str() {
        Some(s) => s,
        None => match row["verdict"].as_str() {
            Some("yes") => "holds",
            Some("no") => "fails",
            Some(_) => "unknown",
            None => "?",
        },
    };
    if matches!(st, "holds" | "fails") && row.get("accuracy").is_none_or(Value::is_null) { format!("{st} estimate") } else { st.to_string() }
}

pub fn statuses(d: &Value) -> std::collections::BTreeMap<String, String> {
    d["requirements"].as_array().unwrap().iter().map(|a| (a["name"].as_str().unwrap().to_string(), verdict(a))).collect()
}

pub struct Scratch(PathBuf);

impl Scratch {
    pub fn new(tag: &str) -> Scratch {
        static MADE: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
        let n = MADE.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("cli-{tag}-{}-{n}", std::process::id()));
        _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        Scratch(dir)
    }
    pub fn model(&self, name: &str, text: &str) -> String {
        let p = self.0.join(name);
        if let Some(d) = p.parent() {
            std::fs::create_dir_all(d).unwrap();
        }
        std::fs::write(&p, text).unwrap();
        p.to_string_lossy().into_owned()
    }
    pub fn path(&self, name: &str) -> String {
        self.0.join(name).to_string_lossy().into_owned()
    }
    pub fn ink<S: AsRef<std::ffi::OsStr>>(&self, args: impl IntoIterator<Item = S>) -> Ink {
        Ink::new(args).env("TMPDIR", &self.0)
    }
}

impl std::ops::Deref for Scratch {
    type Target = Path;
    fn deref(&self) -> &Path {
        &self.0
    }
}

impl AsRef<Path> for Scratch {
    fn as_ref(&self) -> &Path {
        &self.0
    }
}

impl Drop for Scratch {
    fn drop(&mut self) {
        _ = std::fs::remove_dir_all(&self.0);
    }
}

pub fn this_binary(name: &str, env: &[(&str, &str)]) -> String {
    let mut cmd = Command::new(std::env::current_exe().unwrap());
    cmd.args(["--exact", name, "--nocapture", "--test-threads=1"]).current_dir(ROOT).env("RAYON_NUM_THREADS", THREADS).env_remove("INK_NO_CACHE").envs(env.iter().copied());
    let out = cmd.output().unwrap();
    let said = format!("{}{}", String::from_utf8_lossy(&out.stdout), String::from_utf8_lossy(&out.stderr));
    assert!(out.status.success() && said.contains("1 passed"), "{name}, in a process of its own:\n{said}");
    said
}

#[cfg(target_os = "linux")]
pub fn padded(s: &Scratch, cache: &str, args: &[&str]) -> Value {
    use std::io::Write;
    let copy = s.path("ink-padded");
    if !Path::new(&copy).exists() {
        std::fs::copy(INK, &copy).unwrap();
        std::fs::File::options().append(true).open(&copy).unwrap().write_all(b"another program").unwrap();
    }
    let mut cmd = Command::new(&copy);
    cmd.args(args).current_dir(ROOT).env("XDG_CACHE_HOME", cache).env_remove("INK_NO_CACHE").env("RAYON_NUM_THREADS", THREADS);
    let out = loop {
        match cmd.output() {
            Err(e) if e.kind() == std::io::ErrorKind::ExecutableFileBusy => std::thread::sleep(std::time::Duration::from_millis(10)),
            out => break out.unwrap(),
        }
    };
    serde_json::from_slice(&out.stdout).unwrap_or_else(|e| panic!("{e}: {}", String::from_utf8_lossy(&out.stderr)))
}

pub fn stl_edges(path: &str) -> (usize, usize, f64) {
    let data = std::fs::read(path).unwrap();
    let n = u32::from_le_bytes(data[80..84].try_into().unwrap()) as usize;
    assert_eq!(data.len(), 84 + 50 * n, "STL size mismatch");
    let f = |o: usize| f32::from_le_bytes(data[o..o + 4].try_into().unwrap());
    let mut index = std::collections::HashMap::new();
    let mut edges = std::collections::HashMap::<(usize, usize), usize>::new();
    let mut vol = 0.0;
    for t in 0..n {
        let base = 84 + 50 * t + 12;
        let v: Vec<[f32; 3]> = (0..3).map(|k| [f(base + 12 * k), f(base + 12 * k + 4), f(base + 12 * k + 8)]).collect();
        let ids: Vec<usize> = v
            .iter()
            .map(|p| {
                let len = index.len();
                *index.entry(p.map(f32::to_bits)).or_insert(len)
            })
            .collect();
        let (a, b, c) = (v[0].map(f64::from), v[1].map(f64::from), v[2].map(f64::from));
        vol += (a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0]) + a[2] * (b[0] * c[1] - b[1] * c[0])) / 6.0;
        for k in 0..3 {
            let (x, y) = (ids[k], ids[(k + 1) % 3]);
            *edges.entry((x.min(y), x.max(y))).or_default() += 1;
        }
    }
    (n, edges.values().filter(|&&c| c != 2).count(), vol)
}

pub struct Glb {
    pub json: Value,
    pub body: Vec<u8>,
}

impl Glb {
    pub fn read(path: &str) -> Glb {
        let data = std::fs::read(path).unwrap();
        let u = |o: usize| u32::from_le_bytes(data[o..o + 4].try_into().unwrap()) as usize;
        let jlen = u(12);
        let json = serde_json::from_slice(&data[20..20 + jlen]).unwrap();
        let blen = u(20 + jlen);
        Glb { json, body: data[28 + jlen..28 + jlen + blen].to_vec() }
    }
    pub fn floats(&self, a: usize) -> Vec<Vec<f32>> {
        let acc = &self.json["accessors"][a];
        let view = &self.json["bufferViews"][acc["bufferView"].as_u64().unwrap() as usize];
        let w = match acc["type"].as_str().unwrap() {
            "SCALAR" => 1,
            "VEC2" => 2,
            "VEC3" => 3,
            "VEC4" => 4,
            t => panic!("accessor type {t}"),
        };
        let off = view["byteOffset"].as_u64().unwrap_or(0) as usize + acc["byteOffset"].as_u64().unwrap_or(0) as usize;
        let n = acc["count"].as_u64().unwrap() as usize;
        (0..n).map(|i| (0..w).map(|k| f32::from_le_bytes(self.body[off + 4 * (i * w + k)..][..4].try_into().unwrap())).collect()).collect()
    }
    pub fn indices(&self, a: usize) -> Vec<u32> {
        let acc = &self.json["accessors"][a];
        let view = &self.json["bufferViews"][acc["bufferView"].as_u64().unwrap() as usize];
        let off = view["byteOffset"].as_u64().unwrap_or(0) as usize + acc["byteOffset"].as_u64().unwrap_or(0) as usize;
        let n = acc["count"].as_u64().unwrap() as usize;
        match acc["componentType"].as_u64() {
            Some(5125) => (0..n).map(|i| u32::from_le_bytes(self.body[off + 4 * i..][..4].try_into().unwrap())).collect(),
            Some(5123) => (0..n).map(|i| u16::from_le_bytes(self.body[off + 2 * i..][..2].try_into().unwrap()) as u32).collect(),
            t => panic!("index component type {t:?}"),
        }
    }
    pub fn shells(&self, prefix: &str) -> Vec<usize> {
        let mut out = vec![];
        for m in self.json["meshes"].as_array().unwrap().iter().filter(|m| m["name"].as_str().is_some_and(|n| n.starts_with(prefix))) {
            let mut parent = std::collections::HashMap::<[i64; 3], [i64; 3]>::new();
            fn find(p: &mut std::collections::HashMap<[i64; 3], [i64; 3]>, x: [i64; 3]) -> [i64; 3] {
                let mut x = x;
                loop {
                    let up = *p.entry(x).or_insert(x);
                    if up == x {
                        return x;
                    }
                    x = up;
                }
            }
            for pr in m["primitives"].as_array().unwrap() {
                let pos: Vec<[i64; 3]> =
                    self.floats(pr["attributes"]["POSITION"].as_u64().unwrap() as usize).iter().map(|v| [0, 1, 2].map(|k| (v[k] as f64 * 1e4).round() as i64)).collect();
                let ix = self.indices(pr["indices"].as_u64().unwrap() as usize);
                for t in ix.chunks(3) {
                    let a = find(&mut parent, pos[t[0] as usize]);
                    let b = find(&mut parent, pos[t[1] as usize]);
                    parent.insert(b, a);
                    let c = find(&mut parent, pos[t[2] as usize]);
                    parent.insert(c, a);
                }
            }
            let keys: Vec<_> = parent.keys().copied().collect();
            let roots: std::collections::HashSet<_> = keys.into_iter().map(|k| find(&mut parent, k)).collect();
            out.push(roots.len());
        }
        out
    }
}

#[derive(Debug)]
pub struct Block {
    pub marker: Option<String>,
    pub lang: String,
    pub body: String,
    pub line: usize,
}

pub fn blocks(text: &str) -> Vec<Block> {
    let mut out = vec![];
    let mut lines = text.lines().enumerate();
    let mut last: Option<&str> = None;
    while let Some((i, l)) = lines.next() {
        if let Some(lang) = l.strip_prefix("```") {
            let mut body = String::new();
            for (_, b) in lines.by_ref() {
                if b.starts_with("```") {
                    break;
                }
                body += b;
                body.push('\n');
            }
            let marker = last.and_then(|m| m.trim().strip_prefix("<!--")).and_then(|m| m.strip_suffix("-->")).map(|m| m.trim().to_string());
            out.push(Block { marker, lang: lang.trim().to_string(), body, line: i + 1 });
            last = None;
        } else if !l.trim().is_empty() {
            last = Some(l);
        }
    }
    out
}

pub fn shown(text: &str) -> Value {
    let (mut s, mut chars, mut in_str) = (String::new(), text.chars().peekable(), false);
    while let Some(c) = chars.next() {
        if in_str {
            s.push(c);
            if c == '\\' {
                s.extend(chars.next());
            } else if c == '"' {
                in_str = false;
            }
        } else if c == '"' {
            in_str = true;
            s.push(c);
        } else if c == '-' || c.is_ascii_digit() {
            let mut lit = String::from(c);
            while let Some(&d) = chars.peek().filter(|d| d.is_ascii_digit() || matches!(d, '.' | 'e' | 'E' | '+' | '-')) {
                lit.push(d);
                chars.next();
            }
            s += &format!("\"\\u0001{lit}\"");
        } else {
            s.push(c);
        }
    }
    serde_json::from_str(&s).unwrap_or_else(|e| panic!("a shown answer is not JSON ({e}):\n{text}"))
}

pub fn same_number(lit: &str, got: f64) -> bool {
    if !lit.contains(['.', 'e', 'E']) {
        return lit.parse::<f64>().is_ok_and(|w| w == got);
    }
    let (mant, exp) = lit.split_once(['e', 'E']).map_or((lit, 0), |(m, e)| (m, e.parse::<i32>().unwrap()));
    let decimals = mant.split_once('.').map_or(0, |(_, d)| d.len() as i32);
    let want: f64 = lit.parse().unwrap();
    (got - want).abs() <= 0.5 * 10f64.powi(exp - decimals) * (1.0 + 1e-9)
}

pub fn differs(want: &Value, got: &Value, at: &str) -> Vec<String> {
    match (want, got) {
        (Value::String(w), _) if w.starts_with('\u{1}') => match got.as_f64() {
            Some(g) if same_number(&w[1..], g) => vec![],
            _ => vec![format!("{at}: shown {}, got {got}", &w[1..])],
        },
        (Value::Object(w), Value::Object(g)) => w
            .iter()
            .flat_map(|(k, v)| match g.get(k) {
                Some(gv) => differs(v, gv, &format!("{at}.{k}")),
                None => vec![format!("{at}.{k}: shown, but not in the answer")],
            })
            .collect(),
        (Value::Array(w), Value::Array(g)) if w.iter().any(Value::is_object) => {
            let mut rest = g.iter();
            let mut out = vec![];
            for (i, wv) in w.iter().enumerate() {
                if !rest.by_ref().any(|gv| differs(wv, gv, "").is_empty()) {
                    out.push(format!("{at}[{i}]: shown, but no later item of the answer is it: {}", wv.to_string().replace("\\u0001", "")));
                    break;
                }
            }
            out
        }
        (Value::Array(w), Value::Array(g)) if w.len() == g.len() => w.iter().zip(g).enumerate().flat_map(|(i, (a, b))| differs(a, b, &format!("{at}[{i}]"))).collect(),
        _ if want == got => vec![],
        _ => vec![format!("{at}: shown {want}, got {got}")],
    }
}
