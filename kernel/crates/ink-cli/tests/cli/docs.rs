//! Runs every model and answer the docs show. A block is marked by an HTML comment on the line before it:
//!   <!-- file NAME -->    ```lisp: a whole model, written to NAME
//!   <!-- add NAME -->     ```lisp: more of NAME, added to its end
//!   <!-- run -->          ```sh: each `ink ...` line runs; a ```json block right after is its answer
//!   <!-- mcp -->          ```json: an `ink` tool call over `ink mcp`; the ```json after, its answer
//!   <!-- not run: WHY --> a block not ```lisp, shown and not run
//! Unmarked ```lisp loads with std; ```lisp fragment is not run. Pictures shown are re-rendered; INK_BLESS=1 rewrites them.

use crate::common::*;
use serde_json::Value;
use std::collections::BTreeMap;

fn words(line: &str) -> Vec<String> {
    let (mut out, mut w, mut quote, mut any) = (vec![], String::new(), None, false);
    for c in line.chars() {
        match (quote, c) {
            (Some(q), c) if c == q => quote = None,
            (Some(_), c) => w.push(c),
            (None, '\'' | '"') => {
                quote = Some(c);
                any = true;
            }
            (None, '#') if w.is_empty() && !any => break,
            (None, c) if c.is_whitespace() => {
                if !w.is_empty() || any {
                    out.push(std::mem::take(&mut w));
                }
                any = false;
            }
            (None, c) => w.push(c),
        }
    }
    if !w.is_empty() || any {
        out.push(w);
    }
    out
}

fn mcp_call(dir: &Scratch, args: &Value) -> Value {
    let init = serde_json::json!({"jsonrpc": "2.0", "id": 1, "method": "initialize", "params": {"protocolVersion": "2025-06-18", "capabilities": {}, "clientInfo": {"name": "docs", "version": "0"}}});
    let done = serde_json::json!({"jsonrpc": "2.0", "method": "notifications/initialized"});
    let call = serde_json::json!({"jsonrpc": "2.0", "id": 2, "method": "tools/call", "params": {"name": "ink", "arguments": args}});
    let run = dir.ink(["mcp"]).cwd(dir).stdin(&format!("{init}\n{done}\n{call}\n"));
    let reply = run
        .stdout
        .lines()
        .filter_map(|l| serde_json::from_str::<Value>(l).ok())
        .find(|r| r["id"] == 2)
        .unwrap_or_else(|| panic!("ink mcp gave no answer to the call:\n{}", run.stderr));
    let text = reply["result"]["content"][0]["text"].as_str().unwrap_or_else(|| panic!("the call's answer has no text: {reply}"));
    serde_json::from_str(text).unwrap()
}

enum Job {
    Model(String, BTreeMap<String, String>),
    Load(String),
    Run(Vec<String>),
    Mcp(Value),
}

struct Step {
    at: String,
    job: Job,
    answer: Option<(usize, String)>,
    files: BTreeMap<String, String>,
    after: Vec<usize>,
}

fn steps(rel: &str, text: &str) -> (Vec<Step>, Vec<String>) {
    let mut files = BTreeMap::<String, String>::new();
    let (mut out, mut problems) = (Vec::<Step>::new(), vec![]);
    let (mut models, mut last_of) = (vec![], BTreeMap::<String, usize>::new());
    let bs = blocks(text);
    let mut i = 0;
    while i < bs.len() {
        let b = &bs[i];
        let at = format!("{rel}:{}", b.line);
        let marker = b.marker.clone().unwrap_or_default();
        let (kind, arg) = marker.split_once(' ').map_or((marker.as_str(), ""), |(k, a)| (k, a.trim()));
        let answer = bs.get(i + 1).filter(|n| n.lang == "json" && n.marker.is_none() && matches!(kind, "run" | "mcp"));
        let shown = answer.map(|a| (a.line, a.body.clone()));
        let job = match (kind, b.lang.as_str()) {
            ("", "lisp fragment") => None,
            ("", "lisp") => Some(Job::Load(if b.body.starts_with("(import \"std\")") { b.body.clone() } else { format!("(import \"std\")\n{}", b.body) })),
            ("", "") => {
                if b.body.starts_with("(import \"std\")") {
                    problems.push(format!("{at}: a model fenced with no language: fence it ```lisp"));
                }
                None
            }
            ("not", lang) if arg.starts_with("run:") && !lang.starts_with("lisp") => None,
            ("file" | "add", "lisp") => {
                let model = if kind == "file" {
                    b.body.clone()
                } else {
                    files.get(arg).cloned().map(|m| m + &b.body).unwrap_or_else(|| panic!("{at}: add to {arg}, which no block before writes"))
                };
                files.insert(arg.to_string(), model);
                let next = bs[i + 1..].iter().position(|n| n.marker.as_deref().is_some_and(|m| m.starts_with("run"))).map(|k| i + 1 + k);
                let mut shown_not = BTreeMap::new();
                if let Some(ans) = next.and_then(|k| bs.get(k + 1)).filter(|a| a.lang == "json" && a.marker.is_none()) {
                    for r in self::shown(&ans.body)["requirements"].as_array().into_iter().flatten() {
                        if let (Some(n), Some(st)) = (r["name"].as_str(), r["status"].as_str())
                            && st != "holds"
                        {
                            shown_not.insert(n.to_string(), st.to_string());
                        }
                    }
                }
                Some(Job::Model(arg.to_string(), shown_not))
            }
            ("run", "sh") if arg.is_empty() => {
                let lines: Vec<String> = b.body.lines().filter(|l| !l.trim().is_empty()).map(String::from).collect();
                for l in lines.iter().filter(|l| words(l).first().map(String::as_str) != Some("ink")) {
                    problems.push(format!("{at}: `{l}` is run, but is not an ink command (mark the block not run)"));
                }
                Some(Job::Run(lines))
            }
            ("mcp", "json") => {
                let args: Value = serde_json::from_str(&b.body).unwrap_or_else(|e| panic!("{at}: the call is not JSON: {e}"));
                if answer.is_none() {
                    problems.push(format!("{at}: an mcp call with no answer shown after it"));
                }
                Some(Job::Mcp(args))
            }
            _ => {
                problems.push(format!("{at}: a ```{} block marked {marker:?}: mark it file, add, run or mcp, or (not ```lisp) not run", b.lang));
                None
            }
        };
        if let Some(job) = job {
            let n = out.len();
            let after = match &job {
                Job::Model(name, _) => last_of.insert(name.clone(), n).into_iter().collect(),
                Job::Load(_) => vec![],
                _ => models.clone(),
            };
            if matches!(job, Job::Model(..)) {
                models.push(n);
            }
            out.push(Step { at, job, answer: shown, files: files.clone(), after });
        }
        i += if answer.is_some() { 2 } else { 1 };
    }
    (out, problems)
}

fn check_step(rel: &str, s: &Step, dir: &Scratch) -> Vec<String> {
    #[cfg(unix)]
    std::os::unix::fs::symlink(root("examples"), dir.join("examples")).unwrap();
    for (name, text) in &s.files {
        dir.model(name, text);
    }
    let at = &s.at;
    let mut problems = vec![];
    let got = match &s.job {
        Job::Model(name, shown_not) => {
            let path = dir.path(name);
            let c = dir.ink(["check", &path]).cwd(dir).run().json();
            if c["ok"] != true {
                problems.push(format!("{at}: {name} does not load: {}", c["error"]));
            } else if c["warnings"].as_array().is_some_and(|w| !w.is_empty()) {
                problems.push(format!("{at}: {name} warns: {}", c["warnings"]));
            }
            let a = dir.ink(["require", &path]).cwd(dir).run().json();
            let bad: Vec<String> = a["requirements"]
                .as_array()
                .into_iter()
                .flatten()
                .filter(|r| r["status"] != "holds" && r["name"].as_str().and_then(|n| shown_not.get(n)).is_none_or(|st| r["status"] != st.as_str()))
                .map(|r| format!("{} {}", r["name"], r["status"]))
                .collect();
            if a["ok"] != true || !bad.is_empty() {
                problems.push(format!("{at}: {name}'s claims do not all hold: {bad:?} {}", a["error"]));
            }
            None
        }
        Job::Load(text) => {
            let c = dir.ink(["check", &dir.model("example.ink", text), "--load"]).cwd(dir).run().json();
            if c["ok"] != true {
                problems.push(format!("{at}: the example does not load (fence it ```lisp fragment if it needs names the text gives): {}", c["error"]));
            }
            None
        }
        Job::Run(lines) => {
            let mut last = None;
            for line in lines {
                let w = words(line);
                if w.first().map(String::as_str) != Some("ink") {
                    continue;
                }
                let r = dir.ink(&w[1..]).cwd(dir).run();
                match serde_json::from_str::<Value>(&r.stdout) {
                    Ok(d) if d["ok"] == true => last = Some(d),
                    _ => problems.push(format!("{at}: `{line}` gave no ok answer:\n{}{}", r.stdout, r.stderr)),
                }
            }
            last
        }
        Job::Mcp(args) => Some(mcp_call(dir, args)),
    };
    if let (Some((line, want)), Some(got)) = (&s.answer, &got) {
        problems.extend(differs(&shown(want), got, "").into_iter().map(|d| format!("{rel}:{line}: {d}")));
    }
    problems
}

fn check_doc(rel: &str) -> Vec<String> {
    use std::sync::{Condvar, Mutex};
    let text = std::fs::read_to_string(root(rel)).unwrap();
    let (steps, mut problems) = steps(rel, &text);
    let done = (Mutex::new(vec![false; steps.len()]), Condvar::new());
    struct Done<'a>(&'a (Mutex<Vec<bool>>, Condvar), usize);
    impl Drop for Done<'_> {
        fn drop(&mut self) {
            let mut d = self.0.0.lock().unwrap_or_else(|e| e.into_inner());
            d[self.1] = true;
            self.0.1.notify_all();
        }
    }
    let results: Vec<(Vec<String>, Scratch)> = std::thread::scope(|scope| {
        let handles: Vec<_> = steps
            .iter()
            .enumerate()
            .map(|(n, s)| {
                let done = &done;
                scope.spawn(move || {
                    let _mark = Done(done, n);
                    let mut d = done.0.lock().unwrap_or_else(|e| e.into_inner());
                    while !s.after.iter().all(|&a| d[a]) {
                        d = done.1.wait(d).unwrap_or_else(|e| e.into_inner());
                    }
                    drop(d);
                    let dir = Scratch::new("docs");
                    (check_step(rel, s, &dir), dir)
                })
            })
            .collect();
        handles.into_iter().map(|h| h.join().unwrap_or_else(|e| std::panic::resume_unwind(e))).collect()
    });
    let dirs: Vec<&std::path::Path> = results.iter().map(|(_, d)| d.as_ref()).collect();
    problems.extend(results.iter().flat_map(|(p, _)| p.clone()));
    problems.extend(reference_links(rel, &text));
    problems.extend(images(rel, &text, &dirs));
    problems
}

/// Builds on Linux x86, arm64 and macOS arm64 differ in 0 pixels; real changes differ in 0.17%+.
const PICTURE_NOISE: f64 = 0.0004;
const PIXEL_LEVELS: u8 = 24;

fn unlike_pixels(a: &str, b: &str) -> Option<(usize, usize)> {
    let ((wa, ha, ra), (wb, hb, rb)) = (crate::imports::png_rows(a), crate::imports::png_rows(b));
    if (wa, ha) != (wb, hb) {
        return None;
    }
    let n = ra.iter().zip(&rb).map(|(x, y)| x[1..].chunks(3).zip(y[1..].chunks(3)).filter(|(p, q)| p.iter().zip(*q).any(|(c, d)| c.abs_diff(*d) > PIXEL_LEVELS)).count()).sum();
    Some((n, wa * ha))
}

fn alike(a: &str, b: &str) -> Result<(), String> {
    match unlike_pixels(a, b) {
        None => Err("its size differs".into()),
        Some((n, all)) if n as f64 > PICTURE_NOISE * all as f64 => Err(format!("{n} of its {all} pixels differ (more than {} allowed)", (PICTURE_NOISE * all as f64) as usize)),
        Some(_) => Ok(()),
    }
}

fn images(rel: &str, text: &str, dirs: &[&std::path::Path]) -> Vec<String> {
    let base = std::path::Path::new(&root(rel)).parent().unwrap().to_path_buf();
    let mut out = vec![];
    for shown in text.split("](").skip(1).filter_map(|s| s.split(')').next()).filter(|s| s.ends_with(".png")) {
        let name = std::path::Path::new(shown).file_name().unwrap();
        let Some(made_at) = dirs.iter().rev().map(|d| d.join(name)).find(|p| p.exists()) else {
            out.push(format!("{rel}: shows {shown}, which none of its commands renders (--out {})", name.to_string_lossy()));
            continue;
        };
        let made = std::fs::read(&made_at).unwrap();
        let path = base.join(shown);
        if std::env::var_os("INK_BLESS").is_some() {
            std::fs::write(&path, &made).unwrap();
        } else if !path.exists() {
            out.push(format!("{rel}: {shown} is not there: rerun with INK_BLESS=1 to write it, and look at it"));
        } else if let Err(why) = alike(path.to_str().unwrap(), made_at.to_str().unwrap()) {
            out.push(format!("{rel}: {shown} is not what its command renders now ({why}): rerun with INK_BLESS=1 to rewrite it, and look at it"));
        }
    }
    out
}

fn slug(heading: &str) -> String {
    heading.trim().to_lowercase().chars().filter(|c| c.is_alphanumeric() || *c == ' ' || *c == '-' || *c == '_').map(|c| if c == ' ' { '-' } else { c }).collect()
}

fn anchors(rel: &str) -> Vec<String> {
    std::fs::read_to_string(root(rel)).unwrap().lines().filter_map(|l| l.strip_prefix('#')).map(|h| slug(h.trim_start_matches('#'))).collect()
}

fn reference_links(rel: &str, text: &str) -> Vec<String> {
    let ir = anchors("docs/IR.md");
    text.split("IR.md#")
        .skip(1)
        .map(|s| s.split(')').next().unwrap_or(""))
        .filter(|a| !ir.iter().any(|h| h == a))
        .map(|a| format!("{rel}: IR.md#{a} names no heading of the reference"))
        .collect()
}

fn docs_show_what_ink_answers(docs: &[&str]) {
    let p: Vec<String> = std::thread::scope(|s| {
        let checks: Vec<_> = docs.iter().map(|&d| s.spawn(move || check_doc(d))).collect();
        checks.into_iter().flat_map(|h| h.join().unwrap()).collect()
    });
    assert!(p.is_empty(), "the docs are stale:\n{}", p.join("\n"));
}

#[test]
fn the_reference_shows_what_ink_answers() {
    docs_show_what_ink_answers(&["README.md", "docs/IR.md"]);
}

#[test]
#[ignore = "slow: owed when a change moves an answer or picture the guide shows"]
fn the_guide_shows_what_ink_answers() {
    docs_show_what_ink_answers(&["docs/GUIDE.md", "docs/guide/walkthrough.md"]);
}

#[test]
fn the_examples_index_lists_every_example() {
    let index = std::fs::read_to_string(root("examples/README.md")).unwrap();
    let guide = anchors("docs/guide/walkthrough.md");
    let mut listed = vec![];
    let mut problems = vec![];
    for l in index.lines().filter(|l| l.starts_with("- ")) {
        let file = l.split("](").nth(1).and_then(|s| s.split(')').next()).unwrap_or("");
        listed.push(file.to_string());
        match l.split("walkthrough.md#").nth(1).and_then(|s| s.split(')').next()) {
            Some(a) if guide.iter().any(|h| h == a) => {}
            Some(a) => problems.push(format!("{file}: walkthrough.md#{a} names no section of the walkthrough")),
            None => problems.push(format!("{file}: no link to the guide's section it goes with")),
        }
    }
    let mut files: Vec<String> = std::fs::read_dir(root("examples")).unwrap().filter_map(|e| e.ok()?.file_name().into_string().ok()).filter(|n| n.ends_with(".ink")).collect();
    files.sort();
    problems.extend(files.iter().filter(|f| !listed.contains(f)).map(|f| format!("{f}: in examples/, not in its README")));
    problems.extend(listed.iter().filter(|f| !files.contains(f)).map(|f| format!("{f}: in examples/README.md, not in examples/")));
    assert!(problems.is_empty(), "examples/README.md:\n{}", problems.join("\n"));
}

#[test]
#[ignore = "slow: owed for a change to the docs' picture check"]
fn a_picture_is_matched_to_its_shape() {
    let text = std::fs::read_to_string(root("docs/guide/walkthrough.md")).unwrap();
    let bracket = blocks(&text).into_iter().find(|b| b.marker.as_deref() == Some("file bracket.ink")).expect("the walkthrough writes bracket.ink").body;
    let dir = Scratch::new("docs-picture");
    let shown = root("docs/guide/bracket.png");
    assert!(bracket.contains("lug 5 90)"), "the walkthrough's bracket has its 5 mm fillet");
    let path = dir.model("fillet-4.ink", &bracket.replace("lug 5 90)", "lug 4 90)"));
    let fillet = dir.path("fillet-4.png");
    dir.ink(["render", &path, "--out", &fillet, "--size", "640", "--res", "0.15"]).ok();
    let (n, all) = unlike_pixels(&shown, &fillet).unwrap();
    assert!(n as f64 > 4.0 * PICTURE_NOISE * all as f64, "a 4 mm fillet differs in {n} of {all} pixels: not well above the noise allowed");
}

#[test]
fn a_shown_answer_is_matched_to_its_digits() {
    let got: Value = serde_json::json!({"a": 7.375, "w": [22.6875, 0.0, 0.42], "rows": [{"n": "x", "v": 1}, {"n": "y", "v": 2}], "s": "holds"});
    assert!(differs(&shown(r#"{"a": 7.38, "w": [22.69, 0, 0.4], "rows": [{"n": "y"}], "s": "holds"}"#), &got, "").is_empty());
    assert!(!differs(&shown(r#"{"a": 7.36}"#), &got, "").is_empty(), "7.375 is not 7.36");
    assert!(!differs(&shown(r#"{"w": [22.69, 0]}"#), &got, "").is_empty(), "a list of numbers is shown whole");
    assert!(!differs(&shown(r#"{"rows": [{"n": "y"}, {"n": "x"}]}"#), &got, "").is_empty(), "in order");
    assert!(!differs(&shown(r#"{"s": "fails"}"#), &got, "").is_empty());
    assert!(!differs(&shown(r#"{"a": 7}"#), &got, "").is_empty(), "a whole number shown is exact");
    assert_eq!(words(r#"ink eval b.ink --points '[[0, 0, 2]]'   # a comment"#), ["ink", "eval", "b.ink", "--points", "[[0, 0, 2]]"]);
}
