use serde_json::{Value as J, json};
use std::collections::HashMap;
use std::io::{BufRead, Read, Write};
use std::path::{Path, PathBuf};
use std::process::{Child, Command, Stdio};
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};
use std::sync::{Arc, Mutex};
use std::time::{Duration, Instant};

use crate::NO_FILE;
use ink::lang::command::{Args, Opt, Writes};

const READ: &str = "ink";
const WRITE: &str = "ink_write";
pub const REFUSED: &str = "tool with these arguments";
pub const STOPPED: &str = "stopped after";

fn commands() -> Vec<&'static str> {
    crate::commands(crate::registry()).into_iter().map(|(c, _)| c).filter(|&c| c != "mcp").collect()
}

const TIMEOUT_S: f64 = 300.0;
const PROGRESS_EVERY: Duration = Duration::from_secs(2);

/// Clients cap a tool result (Claude Code at 25k tokens) and drop an answer over it whole.
pub const MAX_TEXT: usize = 24_000;

/// MCP protocol versions served; the first answers a client asking for another.
const VERSIONS: &[&str] = &["2025-06-18", "2025-03-26", "2024-11-05"];

const DESCRIBE: &str = "ink_describe";
const CANVAS: &str = "ink_canvas";
const MOTION: &str = "ink_motion";
const REPAIR: &str = "ink_repair";
const BUNDLE: &str = "ink_bundle";

type Cache = Arc<Mutex<HashMap<String, (String, Option<J>)>>>;

#[derive(Default, Clone)]
struct SessionMem {
    file: Option<String>,
    source: Option<String>,
    params: Vec<String>,
}

type Session = Arc<Mutex<SessionMem>>;

fn session_record(session: &Session, args: &J, source_file: &Option<String>) {
    let mut mem = session.lock().unwrap();
    if let Some(params) = args["options"]["param"].as_array() {
        mem.params = params.iter().filter_map(J::as_str).map(str::to_string).collect();
    }
    if source_file.is_some() {
        mem.source = args["source"].as_str().map(str::to_string);
        mem.file = None;
    } else if let Some(f) = args["file"].as_str() {
        mem.file = Some(f.to_string());
        mem.source = None;
    }
}

fn edit_distance(a: &str, b: &str) -> usize {
    let a: Vec<char> = a.chars().collect();
    let b: Vec<char> = b.chars().collect();
    let mut row: Vec<usize> = (0..=b.len()).collect();
    for i in 1..=a.len() {
        let mut prev = row[0];
        row[0] = i;
        for j in 1..=b.len() {
            let cur = row[j];
            let cost = if a[i - 1] == b[j - 1] { 0 } else { 1 };
            row[j] = (row[j] + 1).min(row[j - 1] + 1).min(prev + cost);
            prev = cur;
        }
    }
    row[b.len()]
}

fn suggest(name: &str, candidates: &[&str]) -> String {
    let mut best: Option<&str> = None;
    let mut best_d = usize::MAX;
    for c in candidates {
        let d = edit_distance(name, c);
        if d < best_d {
            best_d = d;
            best = Some(c);
        }
    }
    match best {
        Some(c) if best_d <= 3 || c.starts_with(name) || name.starts_with(c) => format!(" (did you mean '{c}'?)"),
        _ => String::new(),
    }
}

fn compact_require(answer: &J) -> J {
    let Some(reqs) = answer["requirements"].as_array() else { return answer.clone() };
    let mut verdicts: serde_json::Map<String, J> = serde_json::Map::new();
    let mut claims: Vec<J> = Vec::new();
    for r in reqs {
        let verdict = r["verdict"].as_str().unwrap_or("unknown").to_string();
        let list = verdicts.entry(verdict).or_insert_with(|| json!([]));
        if let Some(a) = list.as_array_mut() {
            a.push(r["name"].clone());
        }
        claims.push(json!({"name": r["name"], "verdict": r["verdict"], "status": r["status"], "strength": r["strength"]}));
    }
    json!({"ok": answer["ok"], "all_yes": answer["all_yes"], "all_proven": answer["all_proven"], "counts": answer["counts"], "param_spans": answer["param_spans"], "verdicts": verdicts, "requirements": claims})
}

fn maybe_compact(cmd: &str, summary: bool, answer: &J) -> (J, bool) {
    if summary && cmd == "require" && answer["requirements"].is_array() { (compact_require(answer), true) } else { (answer.clone(), false) }
}

fn describe_from_check(check: &J) -> J {
    let claim_names: Vec<String> = check["requirements"].as_array().map(|rs| rs.iter().filter_map(|r| r["name"].as_str().map(str::to_string)).collect()).unwrap_or_default();
    let is_internal = |name: &str| match name.rsplit_once(' ') {
        Some((base, suffix)) => !suffix.is_empty() && suffix.chars().all(|c| c.is_ascii_digit()) && claim_names.iter().any(|n| n == base),
        None => false,
    };
    let params: Vec<J> = check["params"].as_array().map(|ps| ps.iter().filter(|p| !p["name"].as_str().map_or(false, is_internal)).cloned().collect()).unwrap_or_default();
    let bodies: Vec<J> = check["bodies"].as_array().map(|bs| bs.iter().map(|b| json!({"name": b["name"], "material": b["attrs"]["material"]})).collect()).unwrap_or_default();
    let assemblies: Vec<J> =
        check["assemblies"].as_array().map(|xs| xs.iter().map(|x| if x["name"].is_null() { x.clone() } else { json!({"name": x["name"]}) }).collect()).unwrap_or_default();
    let claims: Vec<J> = check["requirements"].as_array().map(|rs| rs.iter().map(|r| json!({"name": r["name"], "source": r["source"]})).collect()).unwrap_or_default();
    json!({"file": check["file"], "params": params, "bodies": bodies, "assemblies": assemblies, "claims": claims, "imports": check["imports"], "t_span": check["t_span"], "default_target": check["default_target"], "warnings": check["warnings"]})
}

fn hash_file(path: &str) -> u64 {
    use std::hash::{Hash, Hasher};
    let mut h = std::collections::hash_map::DefaultHasher::new();
    match std::fs::read(path) {
        Ok(bytes) => bytes.hash(&mut h),
        Err(_) => path.hash(&mut h),
    }
    h.finish()
}

fn cache_key(cmd: &str, file_hash: u64, opts: &serde_json::Map<String, J>, query: &str) -> String {
    let mut keys: Vec<&String> = opts.keys().collect();
    keys.sort();
    let mut key = format!("{cmd}|{file_hash}|{query}");
    for k in keys {
        key.push_str(&format!("|{k}={}", opts[k]));
    }
    key
}

fn resolve_source(args: &J, dir: &Path) -> Result<Option<String>, String> {
    match args["source"].as_str() {
        None => Ok(None),
        Some(src) => {
            if args["file"].as_str().is_some() {
                return Err("give file or source, not both: source is inline .ink text written to a temp file".into());
            }
            let p = file(dir, "ink");
            std::fs::write(&p, src).map_err(|e| format!("cannot write source temp file: {e}"))?;
            Ok(Some(p.to_string_lossy().into_owned()))
        }
    }
}

fn instructions() -> String {
    const TOOL: &str = r#"The `ink` tool runs ink's commands on .ink files you write with your file tools. {"command": "require", "file": "plate.ink", "options": {"param": ["hole=6.2"]}} runs `ink require plate.ink --param hole=6.2`. Options go in options, never beside it. true sets a flag ({"options": {"imports": true}}); a list of strings repeats an option."#;
    let words = if reads_words() { r#" A command that reads words, not a file, takes {"query": "WORDS"}."# } else { "" };
    let tour = crate::cli::tour();
    let headings: Vec<&str> = tour.lines().filter(|l| l.starts_with("## ")).collect();
    format!(
        "{TOOL}{words} {} Spec sections, fetched on demand with {{\"command\": \"spec\", \"query\": \"HEADING\"}} via the `{READ}` tool (the full tour is not loaded into every session):\n{}",
        to_write(),
        headings.join("\n")
    )
}

fn reads_words() -> bool {
    commands().iter().any(|c| crate::words(crate::registry(), c).is_some())
}

const OWN_PICTURE: (&str, &str) = ("render", "out");

fn opts_of(cmd: &str) -> Vec<Opt> {
    let all = crate::commands(crate::registry());
    let opts = all.into_iter().find(|c| c.0 == cmd).map_or(&[][..], |c| c.1);
    opts.iter().map(|o| if (cmd, o.name) == OWN_PICTURE { Opt::writes(o.name) } else { *o }).collect()
}

fn writes_file(a: &Args) -> bool {
    opts_of(&a.cmd).iter().any(|o| match o.writes {
        Writes::No => false,
        Writes::File => a.opts.contains_key(o.name),
        Writes::FileOrOwn => true,
    })
}

fn tool_commands(write: bool) -> Vec<&'static str> {
    let any = |c: &str, w: fn(Writes) -> bool| opts_of(c).iter().any(|o| w(o.writes));
    commands().into_iter().filter(|c| if write { any(c, |w| w != Writes::No) } else { !any(c, |w| w == Writes::FileOrOwn) }).collect()
}

fn to_write() -> String {
    let calls: Vec<String> = tool_commands(true)
        .into_iter()
        .map(|c| {
            let opts = opts_of(c);
            let given: Vec<&str> = opts.iter().filter(|o| o.writes == Writes::File).map(|o| o.name).collect();
            match opts.iter().any(|o| o.writes == Writes::FileOrOwn) {
                true => c.to_string(),
                false => format!("{c} given {}", given.join(" or ")),
            }
        })
        .collect();
    format!("A call that writes a file ({}) is the `{WRITE}` tool's, with the same arguments.", calls.join(", "))
}

fn description(write: bool) -> String {
    let hidden = |cmd: &str, k: &str| k == "compact" || (!write && opts_of(cmd).iter().any(|o| o.name == k && o.writes != Writes::No));
    let mut d = match write {
        false => format!(
            r#"Run an ink command that only reads. Answers are JSON (spec, std: text). Options go in "options"; any command on a file takes {{"param": ["w=40", "h=5"], "t": 1.5}}; require and interfere also {{"nominal": true}}. Units: mm, g, N, MPa, N mm, degC, s, deg; an option may give its own ("0.01in"). {}"#,
            to_write()
        ),
        true => format!("Run an ink command that writes a file, overwriting one there: arguments and options as the `{READ}` tool's, which runs a call that writes none."),
    };
    let mine = tool_commands(write);
    for (name, help, opts) in crate::COMMANDS.iter().filter(|c| mine.contains(&c.0) && c.0 != "help") {
        let ex: Vec<String> = opts.iter().map(|o| o.name).filter(|k| !hidden(name, k)).map(|k| format!("\"{k}\": {}", crate::option(name, k).0)).collect();
        d += &format!("\n{name}: {help}{}", if ex.is_empty() { String::new() } else { format!(" {{{}}}", ex.join(", ")) });
    }
    for c in crate::registry().commands().filter(|c| mine.contains(&c.name)) {
        d += &format!("\n{}: {}", c.name, c.tool);
    }
    if write {
        d
    } else {
        d + "\nhelp: what each option does. ink_describe describes a file in one compact call; source passes inline .ink text instead of file; summary=true compacts require answers by verdict."
    }
}

type Running = Arc<Mutex<HashMap<String, Option<Child>>>>;

fn file(dir: &Path, ext: &str) -> PathBuf {
    static N: AtomicU64 = AtomicU64::new(0);
    dir.join(format!("{}.{ext}", N.fetch_add(1, Ordering::Relaxed)))
}

fn end(running: &Running, dir: &Path, code: i32) -> ! {
    let mut r = running.lock().unwrap();
    for mut c in r.drain().filter_map(|(_, c)| c) {
        let _ = c.kill();
        let _ = c.wait();
    }
    let _ = std::fs::remove_dir_all(dir);
    std::process::exit(code)
}

#[cfg(unix)]
/// Blocks SIGTERM/SIGINT before other threads start and takes them on a sigwait thread:
/// a handler could not clean up. Children inherit the mask, so `unblocked` clears it.
fn end_on_signal(running: Running, dir: PathBuf) {
    // SAFETY: the set is initialized by sigemptyset before use; the calls
    // only read it and write `sig`.
    unsafe {
        let mut set: libc::sigset_t = std::mem::zeroed();
        libc::sigemptyset(&mut set);
        libc::sigaddset(&mut set, libc::SIGTERM);
        libc::sigaddset(&mut set, libc::SIGINT);
        libc::pthread_sigmask(libc::SIG_BLOCK, &set, std::ptr::null_mut());
        std::thread::spawn(move || {
            let mut sig = 0;
            if libc::sigwait(&set, &mut sig) == 0 {
                end(&running, &dir, 128 + sig);
            }
        });
    }
}

#[cfg(not(unix))]
fn end_on_signal(_: Running, _: PathBuf) {}

#[cfg(unix)]
fn unblocked(cmd: &mut Command) -> &mut Command {
    use std::os::unix::process::CommandExt;
    // SAFETY: runs between fork and exec, where sigemptyset and sigprocmask
    // may be called (they are async-signal-safe).
    unsafe {
        cmd.pre_exec(|| {
            let mut set: libc::sigset_t = std::mem::zeroed();
            libc::sigemptyset(&mut set);
            libc::sigprocmask(libc::SIG_SETMASK, &set, std::ptr::null_mut());
            Ok(())
        })
    }
}

#[cfg(not(unix))]
fn unblocked(cmd: &mut Command) -> &mut Command {
    cmd
}

pub fn serve() -> i32 {
    let out = Arc::new(Mutex::new(std::io::stdout()));
    let running: Running = Arc::default();
    let dir = std::env::temp_dir().join(format!("ink-mcp-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    if let Err(e) = std::fs::create_dir_all(&dir) {
        eprintln!("ink mcp: cannot make {}: {e}", dir.display());
        return 1;
    }
    end_on_signal(running.clone(), dir.clone());
    let cache: Cache = Arc::new(Mutex::new(HashMap::new()));
    let session: Session = Arc::new(Mutex::new(SessionMem::default()));
    let send = move |m: J| {
        let mut o = out.lock().unwrap();
        let _ = writeln!(o, "{m}").and_then(|_| o.flush());
    };
    let mut calls = Vec::new();
    for line in std::io::stdin().lock().lines() {
        let Ok(line) = line else { break };
        if line.trim().is_empty() {
            continue;
        }
        let m = match serde_json::from_str::<J>(&line) {
            Ok(m) => m,
            Err(e) => {
                send(error(J::Null, -32700, format!("parse error: {e}")));
                continue;
            }
        };
        let (Some(method), true) = (m["method"].as_str(), m["jsonrpc"] == "2.0") else {
            send(error(m.get("id").cloned().unwrap_or(J::Null), -32600, "not a JSON-RPC 2.0 request".into()));
            continue;
        };
        let p = m.get("params").cloned().unwrap_or(json!({}));
        let Some(id) = m.get("id").cloned() else {
            if method == "notifications/cancelled"
                && let Some(Some(mut c)) = running.lock().unwrap().remove(&p["requestId"].to_string())
            {
                let _ = c.kill();
                let _ = c.wait();
            }
            continue;
        };
        match method {
            "tools/call"
                if p["name"] == READ || p["name"] == WRITE || p["name"] == DESCRIBE || p["name"] == CANVAS || p["name"] == MOTION || p["name"] == REPAIR || p["name"] == BUNDLE =>
            {
                running.lock().unwrap().insert(id.to_string(), None);
                let (send, running, dir, cache, session) = (send.clone(), running.clone(), dir.clone(), cache.clone(), session.clone());
                calls.retain(|c: &std::thread::JoinHandle<()>| !c.is_finished());
                calls.push(std::thread::spawn(move || {
                    let token = p["_meta"]["progressToken"].clone();
                    let progress = |secs: u64, what: &str| {
                        if !token.is_null() {
                            send(json!({"jsonrpc": "2.0", "method": "notifications/progress", "params": {
                                "progressToken": token, "progress": secs, "message": format!("{what}: running for {secs} s"),
                            }}));
                        }
                    };
                    let result = if p["name"] == DESCRIBE {
                        describe(&p["arguments"], &id.to_string(), &running, &progress, &dir, &cache, &session)
                    } else if p["name"] == CANVAS {
                        canvas(&p["arguments"], &id.to_string(), &running, &progress, &dir, &cache, &session)
                    } else if p["name"] == MOTION {
                        motion(&p["arguments"], &id.to_string(), &running, &progress, &dir, &cache, &session)
                    } else if p["name"] == REPAIR {
                        repair(&p["arguments"], &id.to_string(), &running, &progress, &dir, &cache, &session)
                    } else if p["name"] == BUNDLE {
                        bundle(&p["arguments"], &id.to_string(), &running, &progress, &dir, &cache, &session)
                    } else {
                        call(&p["arguments"], p["name"] == WRITE, &id.to_string(), &running, &progress, &dir, &cache, &session)
                    };
                    match result {
                        Some(Ok(r)) => send(json!({"jsonrpc": "2.0", "id": id, "result": r})),
                        Some(Err(e)) => send(error(id, -32603, e)),
                        None => {}
                    }
                }));
            }
            "tools/call" => send(error(
                id,
                -32602,
                format!("unknown tool {}{}", p["name"], suggest(p["name"].as_str().unwrap_or(""), &[READ, WRITE, DESCRIBE, CANVAS, MOTION, REPAIR, BUNDLE])),
            )),
            "initialize" => {
                let asked = p["protocolVersion"].as_str().unwrap_or("");
                let version = VERSIONS.iter().find(|v| **v == asked).unwrap_or(&VERSIONS[0]);
                send(json!({"jsonrpc": "2.0", "id": id, "result": {
                    "protocolVersion": version,
                    "capabilities": {"tools": {}},
                    "serverInfo": {"name": "ink", "version": env!("CARGO_PKG_VERSION")},
                    "instructions": instructions(),
                }}));
            }
            "ping" => send(json!({"jsonrpc": "2.0", "id": id, "result": {}})),
            "tools/list" => send(
                json!({"jsonrpc": "2.0", "id": id, "result": {"tools": [tool(false), tool(true), describe_tool(), canvas_tool(), motion_tool(), repair_tool(), bundle_tool()]}}),
            ),
            other => send(error(id, -32601, format!("unknown method {other}"))),
        }
    }
    for c in calls {
        let _ = c.join();
    }
    end(&running, &dir, 0)
}

fn error(id: J, code: i32, message: String) -> J {
    json!({"jsonrpc": "2.0", "id": id, "error": {"code": code, "message": message}})
}

fn tool(write: bool) -> J {
    let title = if write { "Write files with ink" } else { "Query models with ink" };
    let mut t = json!({
        "name": if write { WRITE } else { READ },
        "title": title,
        "description": description(write),
        "annotations": {"title": title, "readOnlyHint": !write, "destructiveHint": write, "idempotentHint": true, "openWorldHint": false},
        "inputSchema": {
            "type": "object",
            "properties": {
                "command": {"type": "string", "enum": tool_commands(write)},
                "file": {"type": "string", "description": if reads_words() { "The .ink file (none for help, spec, std and commands that read words)." } else { "The .ink file (none for help, spec and std)." }},
                "query": {"type": "string", "description": "The words for a command that reads words, not a file."},
                "options": {"type": "object", "description": "The command's options, as in the examples. true sets a flag; a list of strings repeats an option."},
                "source": {"type": "string", "description": "Inline .ink source text, written to a temp file server-side and used as the file. Give source or file, not both."},
                "summary": {"type": "boolean", "description": "For require: group answers by verdict and keep only name/verdict/status/strength per claim."},
                "timeout_s": {"type": "number", "description": format!("Seconds until the call stops (default {TIMEOUT_S}). It then answers with what finished.")},
            },
            "required": ["command"],
            "additionalProperties": false,
        },
    });
    if !reads_words() {
        t["inputSchema"]["properties"].as_object_mut().unwrap().remove("query");
    }
    if write {
        let by: serde_json::Map<String, J> = tool_commands(true)
            .into_iter()
            .map(|c| {
                let opts = opts_of(c);
                let given: Vec<&str> = opts.iter().filter(|o| o.writes == Writes::File).map(|o| o.name).collect();
                (c.to_string(), json!({"always": opts.iter().any(|o| o.writes == Writes::FileOrOwn), "given": given}))
            })
            .collect();
        t["_meta"] = json!({"ink/writes": by});
    }
    t
}

fn check_args(args: &J, allowed: &[&str]) -> Result<(), String> {
    if let Some(k) = args.as_object().and_then(|a| a.keys().find(|k| !allowed.contains(&k.as_str()))) {
        return Err(format!("unknown argument '{k}': allowed are {}", allowed.join(", ")));
    }
    Ok(())
}

/// Run a command through the normal call path (cache, session, timeouts)
/// and return its parsed JSON answer, or None on error/cancel.
#[allow(clippy::too_many_arguments)]
fn run_sub(
    args: &J,
    cmd: &str,
    extra: J,
    options: J,
    write: bool,
    id: &str,
    running: &Running,
    progress: &dyn Fn(u64, &str),
    dir: &Path,
    cache: &Cache,
    session: &Session,
) -> Option<J> {
    let mut sub = json!({"command": cmd});
    if let Some(s) = args["source"].as_str() {
        sub["source"] = json!(s);
    } else if let Some(f) = args["file"].as_str() {
        sub["file"] = json!(f);
    }
    if let Some(m) = extra.as_object() {
        for (k, v) in m {
            sub[k] = v.clone();
        }
    }
    if !options.is_null() {
        sub["options"] = options;
    }
    let sub_id = format!("{id}-{cmd}");
    running.lock().unwrap().insert(sub_id.clone(), None);
    let r = call(&sub, write, &sub_id, running, progress, dir, cache, session)?;
    match r {
        Ok(res) => {
            let text = res["content"][0]["text"].as_str().unwrap_or("").to_string();
            Some(serde_json::from_str(&text).unwrap_or(J::Null))
        }
        Err(_) => None,
    }
}

/// Depth-shaded text grid from row-major ray depths (row 0 is the top,
/// nearest hit is '@', deepest is '.', no hit is a space).
fn format_canvas(depths: &[Option<f64>], w: usize, h: usize) -> String {
    let hits: Vec<f64> = depths.iter().filter_map(|d| *d).collect();
    if hits.is_empty() {
        return String::new();
    }
    let tmin = hits.iter().copied().fold(f64::INFINITY, f64::min);
    let tmax = hits.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let span = (tmax - tmin).max(1e-9);
    const CHARS: &[u8] = b".:-=+*#@";
    let mut lines: Vec<String> = Vec::new();
    for row in 0..h {
        let mut line = String::new();
        for col in 0..w {
            match depths.get(row * w + col).copied().flatten() {
                None => line.push(' '),
                Some(t) => {
                    let frac = 1.0 - (t - tmin) / span;
                    let idx = (frac * 7.0).round() as usize;
                    line.push(CHARS[idx.min(7)] as char);
                }
            }
        }
        lines.push(line.trim_end().to_string());
    }
    lines.join("\n")
}

fn simple_tool(name: &str, title: &str, description: &str, read_only: bool, props: J) -> J {
    json!({
        "name": name,
        "title": title,
        "description": description,
        "annotations": {"title": title, "readOnlyHint": read_only, "destructiveHint": !read_only, "idempotentHint": true, "openWorldHint": false},
        "inputSchema": {"type": "object", "properties": props, "required": [], "additionalProperties": false},
    })
}

fn canvas_tool() -> J {
    simple_tool(
        CANVAS,
        "See an ink model as text",
        "Text canvas (ray grid from above, depth-shaded) plus semantic scene (describe + mass + bounds) so an agent can see the model without vision. Give file or source; grid_w/grid_h default 24x12.",
        true,
        json!({
            "file": {"type": "string", "description": "The .ink file."},
            "source": {"type": "string", "description": "Inline .ink source text instead of a file."},
            "timeout_s": {"type": "number"},
            "grid_w": {"type": "number", "description": "Canvas columns, 4 to 96 (default 24)."},
            "grid_h": {"type": "number", "description": "Canvas rows, 4 to 48 (default 12)."},
        }),
    )
}

fn motion_tool() -> J {
    simple_tool(
        MOTION,
        "Claim verdicts over motion",
        "Sample require verdicts at moments across the file t-span (or t_span argument), compact per moment. Give file or source; moments defaults to 5.",
        true,
        json!({
            "file": {"type": "string", "description": "The .ink file."},
            "source": {"type": "string", "description": "Inline .ink source text instead of a file."},
            "timeout_s": {"type": "number"},
            "moments": {"type": "number", "description": "Moments to sample, 1 to 16 (default 5)."},
            "t_span": {"type": "array", "description": "[lo, hi] seconds; defaults to the file t-span, else a single moment at 0."},
        }),
    )
}

fn repair_tool() -> J {
    simple_tool(
        REPAIR,
        "Find param values that make failing claims pass",
        "For each failing require claim, try nominal/endpoints/pairwise param combos (max 24 tries) for values that make it pass, and report the nearest passing set. Give file or source.",
        true,
        json!({
            "file": {"type": "string", "description": "The .ink file."},
            "source": {"type": "string", "description": "Inline .ink source text instead of a file."},
            "timeout_s": {"type": "number"},
        }),
    )
}

fn bundle_tool() -> J {
    simple_tool(
        BUNDLE,
        "Export a one-call bundle",
        "Write mesh.glb, render.png, mass.json, require.json and bounds.json into out (a directory) and return a manifest with metrics. Give file or source and out.",
        false,
        json!({
            "file": {"type": "string", "description": "The .ink file."},
            "source": {"type": "string", "description": "Inline .ink source text instead of a file."},
            "timeout_s": {"type": "number"},
            "out": {"type": "string", "description": "Output directory (created if needed)."},
        }),
    )
}

fn describe_tool() -> J {
    json!({
        "name": DESCRIBE,
        "title": "Describe an ink model",
        "description": "One compact call describing a .ink file: its params (internal claim-search params filtered out), bodies with materials, assemblies, claims with sources, imports, t_span and warnings. Give file or inline source. Use this first on an unfamiliar file instead of separate check and require calls.",
        "annotations": {"title": "Describe an ink model", "readOnlyHint": true, "destructiveHint": false, "idempotentHint": true, "openWorldHint": false},
        "inputSchema": {
            "type": "object",
            "properties": {
                "file": {"type": "string", "description": "The .ink file to describe."},
                "source": {"type": "string", "description": "Inline .ink source text instead of a file."},
                "timeout_s": {"type": "number", "description": format!("Seconds until the call stops (default {TIMEOUT_S}).")},
            },
            "required": [],
            "additionalProperties": false,
        },
    })
}

fn describe(args: &J, id: &str, running: &Running, progress: &dyn Fn(u64, &str), dir: &Path, cache: &Cache, session: &Session) -> Option<Result<J, String>> {
    if let Some(k) = args.as_object().and_then(|a| a.keys().find(|k| !["file", "source", "timeout_s"].contains(&k.as_str()))) {
        return Some(Err(format!("unknown argument '{k}': ink_describe takes file, source and timeout_s")));
    }
    let mut owned_args = args.clone();
    if owned_args["file"].is_null() && owned_args["source"].is_null() {
        let mem = session.lock().unwrap().clone();
        if let Some(s) = &mem.source {
            owned_args["source"] = json!(s);
        } else if let Some(f) = &mem.file {
            owned_args["file"] = json!(f);
        }
    }
    let args = &owned_args;
    let source_file = match resolve_source(args, dir) {
        Ok(f) => f,
        Err(e) => return Some(Err(e)),
    };
    let file = source_file.or_else(|| args["file"].as_str().map(str::to_string));
    let Some(file) = file else {
        return Some(Err("ink_describe needs a file (or source)".into()));
    };
    let sub_id = format!("{id}-describe");
    running.lock().unwrap().insert(sub_id.clone(), None);
    let sub_args = if args["timeout_s"].is_null() { json!({"command": "check", "file": file}) } else { json!({"command": "check", "file": file, "timeout_s": args["timeout_s"]}) };
    let result = call(&sub_args, false, &sub_id, running, progress, dir, cache, session)?;
    match result {
        Ok(r) => {
            let text = r["content"][0]["text"].as_str().unwrap_or("").to_string();
            let check: J = serde_json::from_str(&text).unwrap_or(J::Null);
            if check["ok"] == false {
                return Some(Ok(r));
            }
            let described = describe_from_check(&check);
            session_record(session, args, &args["source"].as_str().map(str::to_string));
            let mut result = json!({"content": [{"type": "text", "text": described.to_string()}], "isError": false});
            result["structuredContent"] = described;
            Some(Ok(result))
        }
        Err(e) => Some(Err(e)),
    }
}

fn canvas(args: &J, id: &str, running: &Running, progress: &dyn Fn(u64, &str), dir: &Path, cache: &Cache, session: &Session) -> Option<Result<J, String>> {
    if let Err(e) = check_args(args, &["file", "source", "timeout_s", "grid_w", "grid_h"]) {
        return Some(Err(e));
    }
    let w = args["grid_w"].as_u64().unwrap_or(24).clamp(4, 96) as usize;
    let h = args["grid_h"].as_u64().unwrap_or(12).clamp(4, 48) as usize;
    let bounds = run_sub(args, "bounds", J::Null, J::Null, false, id, running, progress, dir, cache, session)?;
    let mass = run_sub(args, "mass", J::Null, J::Null, false, id, running, progress, dir, cache, session);
    let check = run_sub(args, "check", J::Null, J::Null, false, id, running, progress, dir, cache, session)?;
    let (mut minx, mut miny, mut maxx, mut maxy, mut maxz) = (f64::INFINITY, f64::INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY);
    if let Some(ts) = bounds["targets"].as_array() {
        for t in ts {
            if let (Some(lo), Some(hi)) = (t["min"].as_array(), t["max"].as_array()) {
                minx = minx.min(lo[0].as_f64().unwrap_or(0.0));
                miny = miny.min(lo[1].as_f64().unwrap_or(0.0));
                maxx = maxx.max(hi[0].as_f64().unwrap_or(0.0));
                maxy = maxy.max(hi[1].as_f64().unwrap_or(0.0));
                maxz = maxz.max(hi[2].as_f64().unwrap_or(0.0));
            }
        }
    }
    if !minx.is_finite() {
        return Some(Err("ink_canvas: bounds gave no targets".into()));
    }
    let origin_z = maxz + (maxz - miny).max(1.0);
    let mut rays: Vec<J> = Vec::new();
    for row in 0..h {
        let y = maxy - (row as f64 + 0.5) / h as f64 * (maxy - miny);
        for col in 0..w {
            let x = minx + (col as f64 + 0.5) / w as f64 * (maxx - minx);
            rays.push(json!([[x, y, origin_z], [0.0, 0.0, -1.0]]));
        }
    }
    let ray_out = run_sub(args, "ray", J::Null, json!({"rays": rays, "keys": ["nearest.t"]}), false, id, running, progress, dir, cache, session)?;
    let mut depths: Vec<Option<f64>> = Vec::new();
    if let Some(rows) = ray_out["rays"]["rows"].as_array() {
        for r in rows {
            depths.push(r[0].as_f64());
        }
    }
    while depths.len() < w * h {
        depths.push(None);
    }
    let grid = format_canvas(&depths, w, h);
    let mut out = json!({"scene": describe_from_check(&check), "grid": grid, "width": w, "height": h});
    if let Some(m) = &mass {
        out["mass"] = m["targets"].clone();
    }
    session_record(session, args, &args["source"].as_str().map(str::to_string));
    let mut result = json!({"content": [{"type": "text", "text": out.to_string()}], "isError": false});
    result["structuredContent"] = out;
    Some(Ok(result))
}

fn motion(args: &J, id: &str, running: &Running, progress: &dyn Fn(u64, &str), dir: &Path, cache: &Cache, session: &Session) -> Option<Result<J, String>> {
    if let Err(e) = check_args(args, &["file", "source", "timeout_s", "moments", "t_span"]) {
        return Some(Err(e));
    }
    let check = run_sub(args, "check", J::Null, J::Null, false, id, running, progress, dir, cache, session)?;
    let span: (f64, f64) = if let Some(s) = args["t_span"].as_array().filter(|s| s.len() == 2) {
        (s[0].as_f64().unwrap_or(0.0), s[1].as_f64().unwrap_or(0.0))
    } else if let Some(s) = check["t_span"].as_array().filter(|s| s.len() == 2) {
        (s[0].as_f64().unwrap_or(0.0), s[1].as_f64().unwrap_or(0.0))
    } else {
        (0.0, 0.0)
    };
    let n = args["moments"].as_u64().unwrap_or(5).clamp(1, 16) as usize;
    let mut moments: Vec<J> = Vec::new();
    for i in 0..n {
        let t = if n == 1 { span.0 } else { span.0 + (span.1 - span.0) * i as f64 / (n - 1) as f64 };
        let req = run_sub(args, "require", json!({"summary": true}), json!({"t": t}), false, id, running, progress, dir, cache, session)?;
        moments.push(json!({"t": t, "counts": req["counts"], "verdicts": req["verdicts"]}));
    }
    session_record(session, args, &args["source"].as_str().map(str::to_string));
    let out = json!({"t_span": [span.0, span.1], "moments": moments});
    let mut result = json!({"content": [{"type": "text", "text": out.to_string()}], "isError": false});
    result["structuredContent"] = out.clone();
    Some(Ok(result))
}

/// Candidate param overrides for repair: nominal (empty), per-param
/// endpoints, then pairwise endpoint combos, capped at 24 candidates.
fn repair_candidates(params: &[(String, f64, Option<(f64, f64)>)]) -> Vec<Vec<(String, f64)>> {
    let mut out: Vec<Vec<(String, f64)>> = vec![Vec::new()];
    let ranged: Vec<&(String, f64, Option<(f64, f64)>)> = params.iter().filter(|p| p.2.is_some()).collect();
    for p in &ranged {
        let (lo, hi) = p.2.unwrap();
        out.push(vec![(p.0.clone(), lo)]);
        out.push(vec![(p.0.clone(), hi)]);
    }
    for i in 0..ranged.len() {
        for j in (i + 1)..ranged.len() {
            for vi in [ranged[i].2.unwrap().0, ranged[i].2.unwrap().1] {
                for vj in [ranged[j].2.unwrap().0, ranged[j].2.unwrap().1] {
                    if out.len() >= 24 {
                        return out;
                    }
                    out.push(vec![(ranged[i].0.clone(), vi), (ranged[j].0.clone(), vj)]);
                }
            }
        }
    }
    out
}

fn repair(args: &J, id: &str, running: &Running, progress: &dyn Fn(u64, &str), dir: &Path, cache: &Cache, session: &Session) -> Option<Result<J, String>> {
    if let Err(e) = check_args(args, &["file", "source", "timeout_s"]) {
        return Some(Err(e));
    }
    let check = run_sub(args, "check", J::Null, J::Null, false, id, running, progress, dir, cache, session)?;
    let described = describe_from_check(&check);
    let params: Vec<(String, f64, Option<(f64, f64)>)> = described["params"]
        .as_array()
        .map(|ps| {
            ps.iter()
                .filter_map(|p| {
                    let name = p["name"].as_str()?.to_string();
                    let nominal = p["value"].as_f64().unwrap_or(0.0);
                    let ranged = p["band"].as_array().and_then(|r| Some((r[0].as_f64()?, r[1].as_f64()?))).or_else(|| p["ranged"].as_array().and_then(|r| Some((r[0].as_f64()?, r[1].as_f64()?))));
                    Some((name, nominal, ranged))
                })
                .collect()
        })
        .unwrap_or_default();
    let req = run_sub(args, "require", json!({"summary": true}), J::Null, false, id, running, progress, dir, cache, session)?;
    let failing: Vec<String> = req["verdicts"]["no"].as_array().map(|a| a.iter().filter_map(J::as_str).map(str::to_string).collect()).unwrap_or_default();
    let candidates = repair_candidates(&params);
    let mut repairs: Vec<J> = Vec::new();
    for claim in &failing {
        let mut suggestion = J::Null;
        let mut tried = 0usize;
        for cand in candidates.iter().skip(1) {
            tried += 1;
            let param_opts: Vec<String> = cand.iter().map(|(k, v)| format!("{k}={v}")).collect();
            let mut opts = json!({"name": claim});
            if !param_opts.is_empty() {
                opts["param"] = json!(param_opts);
            }
            let r = run_sub(args, "require", json!({"summary": true}), opts, false, id, running, progress, dir, cache, session)?;
            let verdict = r["requirements"].as_array().and_then(|a| a.first()).and_then(|x| x["verdict"].as_str()).unwrap_or("");
            if verdict == "yes" {
                let mut m = serde_json::Map::new();
                for (k, v) in cand {
                    m.insert(k.clone(), json!(v));
                }
                suggestion = json!({"params": m, "verdict": "yes"});
                break;
            }
        }
        repairs.push(json!({"claim": claim, "suggestion": suggestion, "tried": tried}));
    }
    session_record(session, args, &args["source"].as_str().map(str::to_string));
    let out = json!({"repairs": repairs, "failing": failing.len()});
    let mut result = json!({"content": [{"type": "text", "text": out.to_string()}], "isError": false});
    result["structuredContent"] = out.clone();
    Some(Ok(result))
}

fn bundle(args: &J, id: &str, running: &Running, progress: &dyn Fn(u64, &str), dir: &Path, cache: &Cache, session: &Session) -> Option<Result<J, String>> {
    if let Err(e) = check_args(args, &["file", "source", "timeout_s", "out"]) {
        return Some(Err(e));
    }
    let Some(out_dir) = args["out"].as_str() else {
        return Some(Err("ink_bundle needs out (a directory path)".into()));
    };
    if let Err(e) = std::fs::create_dir_all(out_dir) {
        return Some(Err(format!("ink_bundle: cannot make {out_dir}: {e}")));
    }
    let base = out_dir.trim_end_matches(['/', '\\']);
    let mesh_path = format!("{base}/mesh.glb");
    let render_path = format!("{base}/render.png");
    run_sub(args, "mesh", J::Null, json!({"out": mesh_path}), true, id, running, progress, dir, cache, session)?;
    run_sub(args, "render", J::Null, json!({"out": render_path}), true, id, running, progress, dir, cache, session)?;
    let mass = run_sub(args, "mass", J::Null, J::Null, false, id, running, progress, dir, cache, session)?;
    let req = run_sub(args, "require", json!({"summary": true}), J::Null, false, id, running, progress, dir, cache, session)?;
    let bounds = run_sub(args, "bounds", J::Null, J::Null, false, id, running, progress, dir, cache, session)?;
    let mut files: Vec<J> = Vec::new();
    for (name, data) in [("mass.json", mass.to_string()), ("require.json", req.to_string()), ("bounds.json", bounds.to_string())] {
        let p = format!("{base}/{name}");
        if let Err(e) = std::fs::write(&p, data) {
            return Some(Err(format!("ink_bundle: cannot write {p}: {e}")));
        }
        files.push(json!({"path": p, "bytes": std::fs::metadata(&p).map(|m| m.len()).unwrap_or(0)}));
    }
    for p in [&mesh_path, &render_path] {
        files.push(json!({"path": p, "bytes": std::fs::metadata(p).map(|m| m.len()).unwrap_or(0)}));
    }
    session_record(session, args, &args["source"].as_str().map(str::to_string));
    let out = json!({"out": base, "files": files, "mass": mass["targets"], "claims": req["counts"], "verdicts": req["verdicts"]});
    let mut result = json!({"content": [{"type": "text", "text": out.to_string()}], "isError": false});
    result["structuredContent"] = out.clone();
    Some(Ok(result))
}

fn call(args: &J, write: bool, id: &str, running: &Running, progress: &dyn Fn(u64, &str), dir: &Path, cache: &Cache, session: &Session) -> Option<Result<J, String>> {
    let fail = |text: String| running.lock().unwrap().remove(id).map(|_| Ok(json!({"content": [{"type": "text", "text": text}], "isError": true})));
    let cmd = args["command"].as_str().unwrap_or("");
    if !commands().contains(&cmd) {
        return fail(format!("unknown command '{cmd}'{}; one of: {}", suggest(cmd, &commands()), commands().join(", ")));
    }
    const ARGS: [&str; 7] = ["command", "file", "query", "options", "timeout_s", "source", "summary"];
    if let Some(k) = args.as_object().and_then(|a| a.keys().find(|k| !ARGS.contains(&k.as_str()))) {
        let args: Vec<&str> = ARGS.into_iter().filter(|&a| a != "query" || reads_words()).collect();
        return fail(format!("unknown argument '{k}': the arguments are {}; a command's options go in options ({{\"options\": {{\"{k}\": ...}}}})", args.join(", ")));
    }
    let mut pos = Vec::new();
    let reads_words = crate::words(crate::registry(), cmd).is_some() || cmd == "help";
    let mut owned_args = args.clone();
    if owned_args["file"].is_null() && owned_args["source"].is_null() {
        let mem = session.lock().unwrap().clone();
        if let Some(s) = &mem.source {
            owned_args["source"] = json!(s);
        } else if let Some(f) = &mem.file {
            owned_args["file"] = json!(f);
        }
    }
    let args = &owned_args;
    let source_file = match resolve_source(args, dir) {
        Ok(f) => f,
        Err(e) => return fail(e),
    };
    let file_text = source_file.or_else(|| args["file"].as_str().map(str::to_string));
    match file_text.as_deref() {
        Some(f) => pos.push(f.to_string()),
        None if !crate::no_file(crate::registry(), cmd) => return fail(format!("'{cmd}' needs a file")),
        None => {}
    }
    match args["query"].as_str() {
        Some(q) if reads_words => pos.extend(q.split_whitespace().map(str::to_string)),
        Some(_) => {
            let what = if crate::no_file(crate::registry(), cmd) { "what it is asked goes in options" } else { "it reads a file, and its options go in options" };
            return fail(format!("'{cmd}' takes no query: {what} (help: {{\"command\": \"help\"}})"));
        }
        None => {}
    }
    let limit = match &args["timeout_s"] {
        J::Null => TIMEOUT_S,
        v => match v.as_f64().filter(|t| *t > 0.0) {
            Some(t) => t,
            None => return fail(format!("timeout_s is a number of seconds above 0, got {v}")),
        },
    };
    let mut opts = match &args["options"] {
        J::Object(o) => o.clone(),
        J::Null => Default::default(),
        v => return fail(format!("options must be an object of option names, got {v}")),
    };
    if let Some(k) = opts.keys().find(|k| !k.starts_with(|c: char| c.is_ascii_lowercase()) || !k.chars().all(|c| c.is_ascii_lowercase() || c.is_ascii_digit() || c == '-')) {
        return fail(format!("'{k}' is no option name: options are named as `ink help {cmd}` names them"));
    }
    {
        let mut allowed: Vec<&str> = opts_of(cmd).iter().map(|o| o.name).collect();
        allowed.extend(crate::OPTION_HELP.iter().map(|(n, _, _)| *n));
        if let Some(k) = opts.keys().find(|k| !allowed.contains(&k.as_str())) {
            let mut names: Vec<&str> = allowed.clone();
            names.sort();
            names.dedup();
            return fail(format!("'{k}' is not an option of '{cmd}'{}; options are named as `ink help {cmd}` names them", suggest(k, &names)));
        }
    }
    if !NO_FILE.contains(&cmd) {
        opts.entry("compact").or_insert(json!(true));
    }
    if !opts.contains_key("param") {
        let mem_params = session.lock().unwrap().params.clone();
        if !mem_params.is_empty() {
            opts.insert("param".to_string(), json!(mem_params));
        }
    }
    let mut argv = vec![cmd.to_string()];
    for (k, v) in &opts {
        let repeated = v.as_array().filter(|l| l.iter().all(J::is_string));
        for v in repeated.cloned().unwrap_or_else(|| vec![v.clone()]) {
            match v {
                J::Bool(true) => argv.push(format!("--{k}")),
                J::Bool(false) | J::Null => {}
                J::String(s) => argv.push(format!("--{k}={s}")),
                v => argv.push(format!("--{k}={v}")),
            }
        }
    }
    let a = Args::parse(&[argv.clone(), vec!["--".into()], pos.clone()].concat());
    match (writes_file(&a), write) {
        (true, false) => return fail(format!("ink {cmd} writes a file here: call the `{WRITE}` {REFUSED}")),
        (false, true) => return fail(format!("ink {cmd} writes no file here: call the `{READ}` {REFUSED}")),
        _ => {}
    }
    let cache_key = if write { None } else { Some(cache_key(cmd, file_text.as_deref().map(hash_file).unwrap_or(0), &opts, &pos.join(" "))) };
    if let Some(key) = &cache_key {
        if let Some((hit, structured)) = cache.lock().unwrap().get(key).cloned() {
            running.lock().unwrap().remove(id);
            let mut result = json!({"content": [{"type": "text", "text": hit}], "isError": false});
            if let Some(s) = structured {
                result["structuredContent"] = s;
            }
            return Some(Ok(result));
        }
    }
    let temp = ((cmd, "out") == OWN_PICTURE && !a.opts.contains_key("out")).then(|| file(dir, "png"));
    if let Some(p) = &temp {
        argv.push(format!("--out={}", p.to_string_lossy()));
    }
    argv.push("--".into());
    argv.extend(pos);
    if crate::answered_here(&argv) {
        let stop = Arc::new(AtomicBool::new(false));
        let (tx, rx) = std::sync::mpsc::channel();
        let (flag, line) = (stop.clone(), argv.clone());
        std::thread::spawn(move || tx.send(std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| crate::printed(&line, &|| flag.load(Ordering::Relaxed))))));
        let (start, mut reported) = (Instant::now(), Instant::now());
        let printed = loop {
            if let Ok(p) = rx.recv_timeout(Duration::from_millis(20)) {
                break p;
            }
            if !running.lock().unwrap().contains_key(id) {
                stop.store(true, Ordering::Relaxed);
                return None;
            }
            if start.elapsed().as_secs_f64() > limit {
                stop.store(true, Ordering::Relaxed);
                running.lock().unwrap().remove(id)?;
                let text = format!("ink {cmd}: {STOPPED} {} s, its time limit. {}", start.elapsed().as_secs(), limited(None, start.elapsed().as_secs_f64()));
                return Some(Ok(json!({"content": [{"type": "text", "text": text}], "isError": true})));
            }
            if reported.elapsed() >= PROGRESS_EVERY {
                reported = Instant::now();
                progress(start.elapsed().as_secs(), &format!("ink {cmd}"));
            }
        };
        running.lock().unwrap().remove(id)?;
        return Some(match printed {
            Ok((text, ok)) => {
                let answer = serde_json::from_str(&text).unwrap_or(J::Null);
                let (answer, compacted) = maybe_compact(cmd, args["summary"] == true, &answer);
                let owned = answer.to_string();
                let structured = answer.clone();
                let shown = shorten(if compacted { &owned } else { &text }, answer, MAX_TEXT, dir);
                if ok {
                    session_record(session, args, &args["source"].as_str().map(str::to_string));
                    if let Some(key) = &cache_key {
                        let mut c = cache.lock().unwrap();
                        if c.len() > 64 {
                            c.clear();
                        }
                        let stored = if structured.is_object() { Some(structured.clone()) } else { None };
                        c.insert(key.clone(), (shown.clone(), stored));
                    }
                }
                let mut result = json!({"content": [{"type": "text", "text": shown}], "isError": !ok});
                if structured.is_object() {
                    result["structuredContent"] = structured;
                }
                Ok(result)
            }
            Err(e) => Err(format!("ink {cmd} crashed (panicked): {}", e.downcast_ref::<String>().map_or_else(|| e.downcast_ref::<&str>().copied().unwrap_or(""), String::as_str))),
        });
    }
    let exe = std::env::current_exe().unwrap_or_else(|_| "ink".into());
    let log = file(dir, "progress");
    let cleanup = || {
        let _ = std::fs::remove_file(&log);
        if let Some(p) = &temp {
            let _ = std::fs::remove_file(p);
        }
    };
    // Spawned under the lock cancellation and `end` take, so neither can miss a child.
    let mut r = running.lock().unwrap();
    let slot = r.get_mut(id)?;
    let deadline = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map_or(0.0, |d| d.as_secs_f64()) + limit;
    let mut child = match unblocked(&mut Command::new(exe))
        .args(&argv)
        .env("INK_PROGRESS", &log)
        .env("INK_DEADLINE", format!("{deadline:.3}"))
        .stdin(Stdio::null())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
    {
        Ok(c) => c,
        Err(e) => {
            drop(r);
            return fail(format!("cannot run ink: {e}"));
        }
    };
    let (out, err) = (child.stdout.take().unwrap(), child.stderr.take().unwrap());
    *slot = Some(child);
    drop(r);
    let drain = |mut r: Box<dyn Read + Send>| {
        std::thread::spawn(move || {
            let mut b = Vec::new();
            let _ = r.read_to_end(&mut b);
            String::from_utf8_lossy(&b).into_owned()
        })
    };
    let (stdout, stderr) = (drain(Box::new(out)), drain(Box::new(err)));
    let (start, mut reported) = (Instant::now(), Instant::now());
    let status = loop {
        let mut r = running.lock().unwrap();
        let Some(Some(c)) = r.get_mut(id) else { break None };
        if let Ok(Some(s)) = c.try_wait() {
            r.remove(id);
            break Some(s);
        }
        if start.elapsed().as_secs_f64() > limit {
            let _ = c.kill();
            let _ = c.wait();
            r.remove(id);
            let so_far = Finished::read(&log);
            cleanup();
            let mut text = format!("ink {cmd}: {STOPPED} {} s, its time limit", start.elapsed().as_secs());
            match &so_far {
                Some(f) if f.total.is_none() && f.done.is_empty() => text += &format!(", while {}", f.count()),
                Some(f) => text += &format!(", with {} (the answer so far is below)", f.count()),
                None => {}
            }
            text += &format!(". {}", limited(so_far.as_ref(), start.elapsed().as_secs_f64()));
            let a = crate::Args::parse(&argv);
            if let Some(f) = so_far {
                let answer = crate::publish(f.json(), &a, start.elapsed().as_secs_f64() * 1e3);
                let j = serde_json::from_str(&answer).unwrap_or(J::Null);
                text += &format!("\n{}", shorten(&answer, j, MAX_TEXT - text.len(), dir));
            }
            return Some(Ok(json!({"content": [{"type": "text", "text": text}], "isError": true})));
        }
        drop(r);
        if reported.elapsed() >= PROGRESS_EVERY {
            reported = Instant::now();
            let what = match Finished::read(&log) {
                Some(f) => format!("ink {cmd} ({})", f.count()),
                None => format!("ink {cmd}"),
            };
            progress(start.elapsed().as_secs(), &what);
        }
        std::thread::sleep(Duration::from_millis(20));
    };
    let (mut text, err) = (stdout.join().unwrap_or_default(), stderr.join().unwrap_or_default());
    let Some(status) = status else {
        cleanup();
        return None;
    };
    let ok = status.success() || status.code() == Some(crate::NOT_ALL_YES);
    if let Some(how) = crash_reason(status, &err) {
        cleanup();
        let e = err.trim();
        let tail = &e[e.char_indices().rev().nth(1999).map_or(0, |(i, _)| i)..];
        return Some(Err(format!("ink {cmd} crashed ({how}): {tail}")));
    }
    if !ok && text.trim().is_empty() {
        text = format!("ink {} failed: {err}", argv.join(" "));
    }
    let answer: J = serde_json::from_str(&text).unwrap_or(J::Null);
    let (answer, compacted) = maybe_compact(cmd, args["summary"] == true, &answer);
    let owned = answer.to_string();
    let shown = shorten(if compacted { &owned } else { &text }, answer.clone(), MAX_TEXT, dir);
    if ok {
        session_record(session, args, &args["source"].as_str().map(str::to_string));
        if let Some(key) = &cache_key {
            let mut c = cache.lock().unwrap();
            if c.len() > 64 {
                c.clear();
            }
            let stored = if answer.is_object() { Some(answer.clone()) } else { None };
            c.insert(key.clone(), (shown.clone(), stored));
        }
    }
    let mut content = vec![json!({"type": "text", "text": shown})];
    for p in [&answer["out"], &answer["render"]["out"]].into_iter().filter_map(J::as_str) {
        if p.to_lowercase().ends_with(".png")
            && let Ok(png) = std::fs::read(p)
        {
            content.push(json!({"type": "image", "data": base64(&png), "mimeType": "image/png"}));
        }
    }
    cleanup();
    let mut result = json!({"content": content, "isError": !ok});
    if answer.is_object() {
        result["structuredContent"] = answer.clone();
    }
    Some(Ok(result))
}

fn crash_reason(status: std::process::ExitStatus, _err: &str) -> Option<String> {
    match status.code() {
        Some(101) => Some("panicked".into()),
        #[cfg(windows)]
        // Windows exit codes are 32-bit, including NT exception statuses.
        Some(code) if code < 0 => Some(format!("exit code 0x{:08X}", code as u32)),
        #[cfg(unix)]
        None => {
            use std::os::unix::process::ExitStatusExt;
            // SIGKILL and an aborted allocation are a memory limit, not a crash.
            status.signal().filter(|&s| s != 9 && !(s == 6 && _err.contains("memory allocation of"))).map(|s| format!("killed by signal {s}"))
        }
        _ => None,
    }
}

fn shorten(text: &str, mut answer: J, max: usize, dir: &Path) -> String {
    if text.len() <= max {
        return text.to_string();
    }
    let full = file(dir, "txt");
    let saved = match std::fs::write(&full, text) {
        Ok(()) => format!("the whole answer ({} characters) is in {}: read it with your file tools (jq for JSON)", text.len(), full.display()),
        Err(e) => format!("the whole answer ({} characters) could not be saved ({e}): run the command line for it", text.len()),
    };
    if answer.is_object() {
        let room = max - max / 8;
        while answer.to_string().len() > room {
            let Some((list, _)) = longest_list(&mut answer) else { break };
            let items = std::mem::take(list);
            let k = items.len();
            let mut first = Vec::new();
            let mut used = 0;
            for x in items {
                used += x.to_string().len();
                if first.len() >= 3 || (!first.is_empty() && used > room / 16) {
                    break;
                }
                first.push(x);
            }
            *list = vec![json!({"items": k, "first": first, "rest": "in the whole answer (shortened)"})];
        }
        let note = format!("over {max} characters, so its longest lists are summarized as [{{items, first, rest}}]; {saved}");
        if answer.to_string().len() > room {
            let keys: Vec<&String> = answer.as_object().map(|o| o.keys().collect()).unwrap_or_default();
            return json!({"ok": answer["ok"], "keys": keys, "shortened": note}).to_string();
        }
        answer["shortened"] = json!(note);
        return answer.to_string();
    }
    let mut cut = 0;
    for (i, _) in text.match_indices('\n') {
        if i > max - max / 8 {
            break;
        }
        cut = i;
    }
    format!("{}\n... shortened: over {max} characters; {saved}", &text[..cut])
}

fn longest_list(v: &mut J) -> Option<(&mut Vec<J>, usize)> {
    match v {
        J::Array(l) if l.len() > 1 => {
            let k = v.to_string().len();
            let J::Array(l) = v else { unreachable!() };
            Some((l, k))
        }
        J::Array(l) => l.iter_mut().filter_map(longest_list).max_by_key(|x| x.1),
        J::Object(m) => {
            let summary = m.contains_key("rest") && m.contains_key("items");
            m.iter_mut()
                .filter_map(|(k, x)| match (summary, x) {
                    (false, x) => longest_list(x),
                    (true, J::Array(first)) if k == "first" => first.iter_mut().filter_map(longest_list).max_by_key(|x| x.1),
                    (true, _) => None,
                })
                .max_by_key(|x| x.1)
        }
        _ => None,
    }
}

struct Finished {
    status: Option<String>,
    total: Option<u64>,
    of: String,
    kept: bool,
    done: Vec<J>,
    loaded: Vec<J>,
    running: Option<(J, Option<f64>)>,
    ranged: Vec<String>,
    answer: serde_json::Map<String, J>,
    estimates: serde_json::Map<String, J>,
    left_running: Vec<String>,
}

fn label(r: &J) -> String {
    match r {
        J::Array(p) => p.iter().filter_map(J::as_str).collect::<Vec<_>>().join(" ~ "),
        J::String(n) => n.clone(),
        J::Object(o) if o.contains_key("case") => label(&o["name"]),
        r => r.to_string(),
    }
}

fn limited(f: Option<&Finished>, secs: f64) -> String {
    let Some(f) = f else { return "It reported nothing as it ran: a larger timeout_s runs it again.".into() };
    if f.total.is_none() && f.done.is_empty() {
        return "Where it had got is below: a larger timeout_s runs it again from the start.".into();
    }
    let again = match (f.kept, std::env::var_os("INK_NO_CACHE")) {
        (true, None) => "What finished is cached, so the same call with a larger timeout_s takes it from there and goes on",
        (true, Some(_)) => "Nothing is cached here (INK_NO_CACHE), so a call with a larger timeout_s checks it all again",
        (false, _) => "What finished is not cached (each design is a trial), so a call with a larger timeout_s starts the search again",
    };
    let Some((r, at)) = f.running.as_ref() else {
        return format!("The time went to what finished and what was being checked when it stopped (the slowest under finished.slowest). {again}.");
    };
    let name = match r {
        J::Array(p) => p.iter().filter_map(J::as_str).collect::<Vec<_>>().join(" ~ "),
        J::String(n) => n.clone(),
        r => r.to_string(),
    };
    let now = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map_or(0.0, |d| d.as_secs_f64());
    match at.map(|at| (now - at).max(0.0)) {
        Some(ran) if ran > 0.5 * secs => {
            let holder = |p: &[J]| -> Option<String> {
                let [a, b] = p else { return None };
                let (a, b): (Vec<&str>, Vec<&str>) = (a.as_str()?.split('/').collect(), b.as_str()?.split('/').collect());
                let k = a.iter().zip(&b).take_while(|(x, y)| x == y).count();
                (k > 1 && k < a.len()).then(|| a[..k].join("/"))
            };
            let own = match r {
                J::String(n) => format!(", or give it a call of its own (name {n})"),
                J::Array(p) => holder(p).map_or(String::new(), |h| format!(", or check the assembly holding it alone (target {h})")),
                _ => String::new(),
            };
            let est = match f.estimates.get(&label(r)).and_then(|c| Some((c["class"].as_str(), c["basis"].as_str()?))) {
                Some((Some(class), basis)) => format!(" It was estimated at {class} before it ran ({basis})."),
                Some((None, basis)) => format!(" Its cost before it ran: {basis}."),
                None => String::new(),
            };
            format!("Most of the time went to {name}, still running after {ran:.0} s: it needs more than the call gave.{est} {again}{own}.")
        }
        _ => format!("The time went to what finished (the slowest under finished.slowest), and {name} was running when it stopped. {again}."),
    }
}

impl Finished {
    fn read(path: &std::path::Path) -> Option<Finished> {
        let text = std::fs::read_to_string(path).ok()?;
        let mut f = Finished {
            status: None,
            total: None,
            of: "results".into(),
            kept: false,
            done: Vec::new(),
            loaded: Vec::new(),
            running: None,
            ranged: Vec::new(),
            answer: Default::default(),
            estimates: Default::default(),
            left_running: Vec::new(),
        };
        let mut running: Vec<(J, Option<f64>, Vec<String>)> = Vec::new();
        for l in text.lines().filter_map(|l| serde_json::from_str::<J>(l).ok()) {
            if let Some(s) = l["status"].as_str() {
                f.status = Some(s.to_string());
            }
            if let Some(of) = l["of"].as_str() {
                (f.total, f.of, f.kept) = (l["total"].as_u64(), of.to_string(), l["kept"] == true);
            } else if let J::Object(a) = &l["answer"] {
                f.answer.extend(a.clone());
            } else if let J::Object(e) = &l["estimates"] {
                for (k, c) in e {
                    f.estimates.entry(k.clone()).or_insert_with(|| c.clone());
                }
            } else if !l["running"].is_null() {
                let r = match &l["case"] {
                    J::Null => l["running"].clone(),
                    c => json!({"name": l["running"], "case": c}),
                };
                running.push((r, l["at"].as_f64(), l["ranged"].as_object().map_or(Vec::new(), |o| o.keys().cloned().collect())));
            } else if !l["done"].is_null() || !l["loaded"].is_null() {
                let what = |l: &J, k: &str| match &l["case"] {
                    J::Null => l[k].clone(),
                    c => json!({"name": l[k], "case": c}),
                };
                let (key, list) = if l["done"].is_null() { ("loaded", &mut f.loaded) } else { ("done", &mut f.done) };
                if let Some(k) = running.iter().position(|r| r.0 == what(&l, key)) {
                    running.remove(k);
                }
                list.push(l);
            }
        }
        f.left_running = running.iter().map(|r| label(&r.0)).collect();
        if let Some((r, at, ranged)) = running.into_iter().next() {
            (f.running, f.ranged) = (Some((r, at)), ranged);
        }
        (f.total.is_some() || !f.done.is_empty() || f.status.is_some()).then_some(f)
    }

    fn count(&self) -> String {
        let done = match (self.total, &self.status) {
            (Some(t), _) => format!("{} of {t} {} done", self.done.len(), self.of),
            (None, Some(s)) if self.done.is_empty() => s.clone(),
            (None, _) => format!("{} {} done", self.done.len(), self.of),
        };
        match (&self.running, self.ranged.len()) {
            (Some((J::String(n), _)), k) if k > 0 => format!("{done}; {n} over {k} ranged param{}: {}", if k == 1 { "" } else { "s" }, self.ranged.join(", ")),
            _ => done,
        }
    }

    fn json(&self) -> J {
        let ms = |l: &J| l["ms"].as_f64().unwrap_or(0.0);
        let mut counts = serde_json::Map::new();
        for l in &self.done {
            let s = l["status"].as_str().unwrap_or("unknown").to_string();
            let k = counts.get(&s).and_then(J::as_u64).unwrap_or(0);
            counts.insert(s, json!(k + 1));
        }
        let mut slowest: Vec<&J> = self.done.iter().chain(&self.loaded).collect();
        slowest.sort_by(|a, b| ms(b).total_cmp(&ms(a)));
        let named = |l: &J| match (&l["done"], &l["case"]) {
            (J::Null, _) => l["loaded"].clone(),
            (d, J::Null) => d.clone(),
            (d, c) => json!({"name": d, "case": c}),
        };
        let mut o = J::Object(self.answer.clone());
        o["stopped"] = json!(true);
        if self.total.is_none() && self.done.is_empty() {
            o["status_when_stopped"] = json!(self.status);
            return o;
        }
        let rows: Vec<J> = self.done.iter().filter_map(|l| l.get("row")).cloned().collect();
        if !rows.is_empty() {
            o[&self.of] = J::Array(rows);
        }
        o["finished"] = json!({"done": self.done.len(), "total": self.total, "of": self.of, "counts": counts,
            "slowest": slowest.iter().take(5).map(|l| json!({"name": named(l), "ms": (ms(l) * 10.0).round() / 10.0})).collect::<Vec<_>>()});
        if let Some((r, _)) = &self.running {
            o["finished"]["running_when_stopped"] = r.clone();
        }
        let left_out = |k: &String| self.left_running.contains(k) || !self.done.iter().any(|l| label(&l["done"]) == *k);
        let mut left: Vec<(&String, &J)> = self.estimates.iter().filter(|(k, c)| c.is_object() && left_out(k)).collect();
        let rank = |c: &J| ink::cost::CLASSES.iter().position(|x| c["class"] == x.1).unwrap_or(2);
        left.sort_by_key(|(_, c)| std::cmp::Reverse(rank(c)));
        if !left.is_empty() {
            o["finished"]["left_estimated"] = left.iter().take(5).map(|(k, c)| json!({"name": k, "cost_estimate": c})).collect();
        }
        o
    }
}

fn base64(b: &[u8]) -> String {
    const A: &[u8; 64] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    let mut s = String::with_capacity(b.len().div_ceil(3) * 4);
    for c in b.chunks(3) {
        let n = (c[0] as u32) << 16 | (*c.get(1).unwrap_or(&0) as u32) << 8 | *c.get(2).unwrap_or(&0) as u32;
        for i in 0..4 {
            s.push(if i <= c.len() { A[(n >> (18 - 6 * i) & 63) as usize] as char } else { '=' });
        }
    }
    s
}

#[cfg(test)]
mod tests {
    use super::*;

    #[cfg(windows)]
    #[test]
    fn windows_child_status_preserves_the_exception_code() {
        use std::os::windows::process::ExitStatusExt;
        let reason = |raw| crash_reason(std::process::ExitStatus::from_raw(raw), "");
        assert_eq!(reason(0xC0000005).as_deref(), Some("exit code 0xC0000005"));
        assert_eq!(reason(101).as_deref(), Some("panicked"));
        for code in [0, 1, crate::NOT_ALL_YES as u32] {
            assert_eq!(reason(code), None);
        }
    }

    #[test]
    fn a_claim_running_at_a_later_case_is_left() {
        let log = std::env::temp_dir().join(format!("ink-mcp-left-estimated-{}", std::process::id()));
        let est = |c: &str| format!("{{\"class\":\"{c}\",\"basis\":\"b\"}}");
        let lines = [
            "{\"total\":2,\"of\":\"requirements\",\"kept\":true}".to_string(),
            format!("{{\"estimates\":{{\"walls\":{},\"gap\":{}}}}}", est("seconds"), est("under a second")),
            "{\"running\":\"walls\"}".into(),
            "{\"done\":\"walls\",\"status\":\"holds\",\"ms\":900}".into(),
            "{\"running\":\"gap\"}".into(),
            "{\"done\":\"gap\",\"status\":\"holds\",\"ms\":3}".into(),
            "{\"running\":{\"load\":{\"name\":{\"case\":1}}}}".into(),
            "{\"loaded\":{\"load\":{\"name\":{\"case\":1}}},\"ms\":40}".into(),
            "{\"running\":\"walls\",\"case\":{\"name\":\"Bo\"}}".into(),
        ];
        std::fs::write(&log, lines.join("\n") + "\n").unwrap();
        let f = Finished::read(&log).unwrap();
        let _ = std::fs::remove_file(&log);
        let left = &f.json()["finished"]["left_estimated"];
        assert!(left.as_array().map(Vec::len) == Some(1) && left[0]["name"] == "walls" && left[0]["cost_estimate"]["class"] == "seconds", "{left}");
    }

    #[test]
    fn a_solve_stopped_gives_where_it_had_got() {
        let log = std::env::temp_dir().join(format!("ink-mcp-status-{}", std::process::id()));
        std::fs::write(&log, "{\"status\":\"classifying\"}\n{\"status\":\"stepping: step 20\",\"answer\":{\"study\":\"duct\",\"solver\":{\"steps\":20}}}\n").unwrap();
        let f = Finished::read(&log).unwrap();
        let _ = std::fs::remove_file(&log);
        let j = f.json();
        assert_eq!(f.count(), "stepping: step 20");
        assert!(j["stopped"] == true && j["solver"]["steps"] == 20 && j["status_when_stopped"] == "stepping: step 20" && j.get("finished").is_none(), "{j}");
        assert!(limited(Some(&f), 10.0).starts_with("Where it had got is below"));
    }

    #[test]
    fn a_run_at_cases_counts_each_and_its_loads() {
        let log = std::env::temp_dir().join(format!("ink-mcp-cases-{}", std::process::id()));
        std::fs::write(
            &log,
            "{\"total\":1,\"of\":\"requirements\",\"kept\":true}\n{\"running\":\"fits\"}\n{\"done\":\"fits\",\"status\":\"holds\",\"ms\":5}\n\
             {\"total\":3,\"of\":\"requirements\",\"kept\":true}\n{\"running\":{\"load\":{\"n\":2}}}\n{\"loaded\":{\"load\":{\"n\":2}},\"ms\":900}\n\
             {\"running\":\"fits\",\"case\":{\"n\":2}}\n{\"done\":\"fits\",\"case\":{\"n\":2},\"status\":\"holds\",\"ms\":7}\n\
             {\"running\":{\"load\":{\"n\":3}}}\n{\"loaded\":{\"load\":{\"n\":3}},\"ms\":800}\n{\"running\":\"fits\",\"case\":{\"n\":3}}\n",
        )
        .unwrap();
        let f = Finished::read(&log).unwrap();
        let _ = std::fs::remove_file(&log);
        let j = f.json();
        assert_eq!(f.count(), "2 of 3 requirements done");
        assert_eq!(j["finished"]["slowest"][0], json!({"name": {"load": {"n": 2}}, "ms": 900.0}));
        assert_eq!(j["finished"]["running_when_stopped"], json!({"name": "fits", "case": {"n": 3}}));
    }

    #[test]
    fn a_run_in_progress_names_what_is_running() {
        let log = std::env::temp_dir().join(format!("ink-mcp-sweep-{}", std::process::id()));
        std::fs::write(&log, "{\"total\":1,\"of\":\"requirements\",\"kept\":true}\n{\"running\":\"hand-clear\",\"ranged\":{\"pitch0\":[-100,100],\"roll0\":[-180,180]}}\n")
            .unwrap();
        let f = Finished::read(&log).unwrap();
        let _ = std::fs::remove_file(&log);
        assert_eq!(f.count(), "0 of 1 requirements done; hand-clear over 2 ranged params: pitch0, roll0");
        std::fs::write(&log, "{\"total\":3,\"of\":\"pairs\",\"kept\":true}\n{\"running\":[\"a\",\"b\"],\"at\":10}\n{\"running\":[\"a\",\"c\"],\"at\":11}\n{\"running\":[\"a\",\"d\"],\"at\":12}\n{\"done\":[\"a\",\"d\"],\"status\":\"holds\",\"ms\":5}\n").unwrap();
        let f = Finished::read(&log).unwrap();
        let _ = std::fs::remove_file(&log);
        assert_eq!(f.json()["finished"]["running_when_stopped"], json!(["a", "b"]));
    }

    #[test]
    fn suggest_finds_the_close_command_and_option() {
        assert_eq!(edit_distance("chek", "check"), 1);
        assert_eq!(edit_distance("require", "require"), 0);
        assert_eq!(suggest("chek", &["check", "require"]), " (did you mean 'check'?)");
        assert_eq!(suggest("zzzzzz", &["check", "require"]), "");
    }

    #[test]
    fn compact_require_groups_by_verdict() {
        let answer = json!({"ok": true, "all_yes": false, "all_proven": true, "counts": {"yes": 2, "no": 1}, "param_spans": {}, "requirements": [
            {"name": "a", "verdict": "yes", "status": "holds", "strength": "proven", "covers": {"x": "every value"}},
            {"name": "b", "verdict": "no", "status": "fails", "strength": "proven"},
            {"name": "c", "verdict": "yes", "status": "holds", "strength": "proven"},
        ]});
        let c = compact_require(&answer);
        assert_eq!(c["verdicts"]["yes"], json!(["a", "c"]));
        assert_eq!(c["verdicts"]["no"], json!(["b"]));
        assert_eq!(c["requirements"][0]["covers"], J::Null);
        assert_eq!(c["requirements"][0]["name"], "a");
    }

    #[test]
    fn describe_filters_internal_claim_params() {
        let check = json!({"file": "x.ink", "params": [
            {"name": "w", "default": 40.0, "value": 40.0},
            {"name": "fit 0", "default": 0.0, "value": 0.0},
            {"name": "hole", "default": 6.6, "value": 6.6, "ranged": [6.0, 7.0]},
        ], "bodies": [{"name": "plate", "attrs": {"material": "aluminum-6061"}}], "assemblies": [], "requirements": [{"name": "fit", "source": "x.ink:9"}], "imports": [], "t_span": null, "default_target": "all bodies", "warnings": []});
        let d = describe_from_check(&check);
        assert_eq!(d["params"].as_array().map(Vec::len), Some(2));
        assert_eq!(d["params"][0]["name"], "w");
        assert_eq!(d["bodies"][0]["material"], "aluminum-6061");
        assert_eq!(d["claims"][0]["name"], "fit");
        assert_eq!(d["claims"][0]["source"], "x.ink:9");
    }

    #[test]
    fn cache_key_ignores_option_order() {
        let mut a = serde_json::Map::new();
        a.insert("x".to_string(), json!(1));
        a.insert("y".to_string(), json!(true));
        let mut b = serde_json::Map::new();
        b.insert("y".to_string(), json!(true));
        b.insert("x".to_string(), json!(1));
        assert_eq!(cache_key("check", 7, &a, "q"), cache_key("check", 7, &b, "q"));
        assert_ne!(cache_key("check", 7, &a, "q"), cache_key("check", 8, &a, "q"));
    }

    #[test]
    fn canvas_formats_depths_near_to_far() {
        let depths = vec![Some(0.0), None, Some(10.0), Some(5.0)];
        assert_eq!(format_canvas(&depths, 2, 2), "@\n.+");
        assert_eq!(format_canvas(&[None, None], 2, 1), "");
    }

    #[test]
    fn repair_candidates_start_nominal_then_endpoints() {
        let params = vec![("w".to_string(), 40.0, Some((38.0, 42.0))), ("hole".to_string(), 6.6, None), ("h".to_string(), 5.0, Some((4.0, 6.0)))];
        let c = repair_candidates(&params);
        assert!(c[0].is_empty(), "{c:?}");
        assert_eq!(c[1], vec![("w".to_string(), 38.0)]);
        assert_eq!(c[2], vec![("w".to_string(), 42.0)]);
        assert_eq!(c[3], vec![("h".to_string(), 4.0)]);
        assert!(c.len() <= 24, "{}", c.len());
        assert!(c.iter().any(|v| v.len() == 2), "{c:?}");
    }
}
