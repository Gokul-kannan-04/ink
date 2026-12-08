use ink::eval::{eval_dual, eval_points_par};
use ink::lang::command::{Args, Command, Opt, Records, Run, bounds, extend, inexact_fields, json_arg, json_v3, measured, n, parse_points, sources_json, to_compact, to_pretty, v3};
use ink::lang::{Attrs, Item, Reach, Registry, Value, Xf};
use ink::mesh::{self, Mesh};
use ink::query::{self, max_extent};
use ink::rigid::Rigid;
use ink::tape::Tape;
use ink::view::ModelView;
use ink::{InkError, V3, export, render};
use serde_json::{Value as J, json};
use std::collections::HashMap;
use std::path::Path;
use std::sync::Arc;
use std::time::Instant;

mod cli;
mod mcp;
use cli::*;
pub use mcp::{REFUSED, STOPPED};

pub mod meshes {
    pub use crate::cli::queries::{
        Budget, MeshHow, Meshed, Plan, Quality, REPORTED, SEEN, drawn, glb_attrs, left_out_json, looks, make_meshes, mesh_answer, motion, paint_tapes, plan_meshes, reported,
        span_times, tape_of,
    };
    pub use crate::cli::session::{CliView, Session, union_bounds};
}

pub const COMMANDS: &[(&str, &str, &[Opt])] = &[
    (
        "check",
        "Load the model: its own params, defs, fns, bodies, assemblies with frames, claims and warnings, and each import in brief.",
        &[Opt::reads("load"), Opt::reads("imports"), Opt::reads("name")],
    ),
    (
        "eval",
        "The field's value, inside or not, gradient, and rates of change with t and each param, at points. Attributes where keys names them (attrs.spec).",
        &[Opt::reads("target"), Opt::reads("points"), Opt::reads("keys")],
    ),
    ("bounds", "Each target's proven bounding box.", &[Opt::reads("target")]),
    (
        "mass",
        "Mass, volume and centre of mass, estimated to 2%. Density is the target's, its material's or its published mass's; with none, mass and total mass are null. Inertia and principal axes where keys names them.",
        &[Opt::reads("target"), Opt::reads("density"), Opt::reads("res"), Opt::reads("keys")],
    ),
    (
        "slice",
        "Cross-section loops in a plane: kind, area, perimeter, bounds. Their points where keys names them.",
        &[Opt::reads("target"), Opt::reads("axis"), Opt::reads("at"), Opt::reads("res"), Opt::reads("accuracy"), Opt::reads("keys"), Opt::writes("out")],
    ),
    (
        "mesh",
        "Write STL or 3MF (to print) or GLB (to view). Reports triangles, cells where a feature under res went missing, and (STL, 3MF) sampled deviation from the surface.",
        &[Opt::reads("target"), Opt::writes_or_own("out"), Opt::reads("res"), Opt::reads("max-res"), Opt::reads("accuracy")],
    ),
    ("components", "Count cavities by proof, as (cavities f < n) does, and list a mesh's shells.", &[Opt::reads("target"), Opt::reads("res")]),
    (
        "interfere",
        "Overlaps between an assembly's instances outside contact zones, at rest or over the motion.",
        &[Opt::reads("target"), Opt::reads("res"), Opt::reads("accuracy"), Opt::reads("t-span")],
    ),
    (
        "require",
        "What the file's requirements answer: each (require ...) yes, no, not settled or not available, with why and what it rests on (rests_on), down to the line or tool that gave each number.",
        &[Opt::reads("name"), Opt::reads("imports"), Opt::reads("plain"), Opt::reads("res"), Opt::reads("t-span"), Opt::reads("keys")],
    ),
    ("ray", "Where rays first hit each target: point, normal, name.", &[Opt::reads("target"), Opt::reads("rays"), Opt::reads("from"), Opt::reads("dir"), Opt::reads("keys")]),
    ("distance", "Minimum distance between two targets: a proven lower bound and a witness pair of points.", &[Opt::reads("a"), Opt::reads("b"), Opt::reads("res")]),
    (
        "render",
        "Labelled PNG from iso, top, front and right, or one view, with the res each target was meshed at.",
        &[
            Opt::reads("target"),
            Opt::writes_or_own("out"),
            Opt::reads("view"),
            Opt::reads("cut"),
            Opt::reads("hide"),
            Opt::reads("clean"),
            Opt::reads("highlight-overhangs"),
            Opt::reads("max-overhang"),
            Opt::reads("size"),
            Opt::reads("res"),
        ],
    ),
    (
        "print-check",
        "FDM advice from each target's print mesh as placed, +z up: bed contact, overhangs past max-overhang, floating islands and rings. Fast, not proof.",
        &[Opt::reads("target"), Opt::reads("max-overhang"), Opt::reads("layer-height"), Opt::reads("bead-width"), Opt::reads("res")],
    ),
    (
        "dfm",
        "Manufacturability from the mesh: overhang area fraction vs --angle and wall thickness sampled along inward normals.",
        &[Opt::reads("target"), Opt::reads("axis"), Opt::reads("angle"), Opt::reads("res")],
    ),
    ("spec", "The language reference: its headings, a section, or all of it.", &[Opt::reads("contents"), Opt::reads("section"), Opt::reads("all")]),
    ("std", "The standard library: sections and signatures, a section or named definitions, or all of it.", &[Opt::reads("contents"), Opt::reads("section"), Opt::reads("all")]),
    ("mcp", "Serve these commands over MCP (stdio): claude mcp add ink -- ink mcp", &[]),
    ("help", "This text.", &[]),
];

pub const OPTION_HELP: &[(&str, &str, &str)] = &[
    (
        "param",
        r#"["w=40", "h=5"]"#,
        "Set a param (repeatable). require and interfere also take a range, w=38:42. A text param takes text, name=Grace; one with a comma is a JSON string, name=\"Lovelace, Ada\".",
    ),
    ("t", "1.5", "The moment, s (default 0)."),
    ("nominal", "true", "require, interfere: ignore declared tolerances."),
    ("compact", "true", "No whitespace (the MCP tool's default)."),
    ("timeout", "60", "Seconds until searches stop (or a time, 2min). The command answers with what finished, marked stopped."),
    ("target", r#""root/arm""#, "A body, assembly, def or instance path. Default root, else every body (render: else the first assembly no other places)."),
    ("res", "0.5", "Cell size, mm. Commands that sample use it as given (default from the target's size); require, interfere and distance refine undecided cells down to it."),
    ("keys", r#""value,inside""#, "Keep only these keys of each record (a dot steps into an object: nearest.point), including ones left out by default."),
    ("load", "true", "Only what loading decides: skips body bounds, surface sampling, published-mass checks and solves over tolerance bands."),
    ("imports", "true", "check: the imports in full. require: the claims its imports require too."),
    ("points", "[[0, 0, 0]]", "Points [[x,y,z],...], or @file.json, or - (stdin)."),
    ("density", r#""1.24g/cm3""#, "A density (a number, g/mm3 unless it gives a unit) or the attribute naming one."),
    ("axis", r#""z""#, "The plane's normal: x, y or z."),
    ("angle", "45", "dfm: steepest underside angle from horizontal that prints without support, degrees."),
    ("at", "5", "The plane's position along axis, mm (default the middle)."),
    (
        "accuracy",
        "0.02",
        "How far simplifying may move the outline or mesh from the samples, mm (default: slice res / 2, STL and 3MF res / 30, GLB res / 4; 0 keeps it uniform). interfere: how deep an overlap may pass unseen, mm (default: the model's accuracy, as a claim's).",
    ),
    ("out", r#""part.stl""#, "The file written (-o for short), its format its extension's: mesh .stl/.3mf/.glb, slice .dxf (cut at the model's accuracy), render .png."),
    ("max-res", "1", "mesh: caps the cell size ink picks for a target (not a given --res)."),
    ("t-span", r#""0:2""#, "A:B: check claims that read t at every moment in [A, B] (default: the file's t-span)."),
    ("name", r#""fit""#, "require: only this requirement. check: only this def's value, whole (to see a value, def it). Repeatable: those named, the file loaded once."),
    ("plain", "true", "require: the answer in words, not JSON."),
    ("rays", "[[[0, 0, 50], [0, 0, -1]]]", "Rays [[[ox,oy,oz],[dx,dy,dz]],...], or @file.json, or - (stdin)."),
    ("from", "[0, 0, 50]", "One ray's origin, with dir."),
    ("dir", "[0, 0, -1]", "One ray's direction, with from."),
    ("a", r#""root/arm""#, "The first target."),
    ("b", r#""root/base""#, "The second target."),
    ("view", r#""back""#, "One view: iso top front right back left bottom, or [x,y,z] to look from."),
    ("cut", r#""z=25""#, "AXIS[=AT]: cut away the half toward the camera."),
    (
        "hide",
        r#""lid""#,
        "Leave out an instance and what is under it (repeatable). A whole path (root/top/lid) takes precedence over a path from the target drawn (top/lid). One name matches every instance so named or of that body.",
    ),
    ("clean", "true", "No magenta boxes round where a mesh may leave out features. Captions count the regions where space allows. left_out and warnings still list them."),
    ("highlight-overhangs", "true", "render: faces leaning past --max-overhang, above the first layer, in red: what print-check counts."),
    ("max-overhang", "45", "The steepest overhang printed unsupported, deg from vertical (default 45). render: highlights overhangs."),
    ("layer-height", "0.2", "print-check: the layer height, mm (default 0.2)."),
    ("bead-width", "0.4", "print-check: the bead width, mm (default 0.4)."),
    ("size", "1024", "The image's side, px, 64 to 4096."),
    ("contents", "true", "The headings (default)."),
    ("section", r#""Motion""#, "A section by title or path (spec Tour: a short tour), a form by name (polygon), else those containing these words."),
    ("all", "true", "All of it."),
];

const EXAMPLES: &[(&str, &str, &str)] = &[
    ("interfere", "target", r#""root""#),
    ("check", "name", r#""reach""#),
    ("require", "keys", r#""verdict,strength""#),
    ("ray", "keys", r#""nearest.point""#),
    ("mass", "keys", r#""mass,inertia""#),
    ("slice", "keys", r#""kind,points""#),
    ("slice", "out", r#""part.dxf""#),
    ("render", "out", r#""part.png""#),
    ("render", "target", r#""root""#),
    ("render", "hide", r#""base""#),
    ("std", "section", r#""belts and chains""#),
];

const OPTION_W: usize = {
    let (mut w, mut i) = (0, 0);
    while i < OPTION_HELP.len() {
        if OPTION_HELP[i].0.len() > w {
            w = OPTION_HELP[i].0.len();
        }
        i += 1;
    }
    w
};

pub(crate) fn option(cmd: &str, k: &str) -> (&'static str, &'static str) {
    let (ex, help) = OPTION_HELP.iter().find(|o| o.0 == k).map_or(("", ""), |o| (o.1, o.2));
    (EXAMPLES.iter().find(|e| (e.0, e.1) == (cmd, k)).map_or(ex, |e| e.2), help)
}

const FORMATS: &[(&str, &str)] = &[("mesh", ".stl, .3mf or .glb"), ("slice", ".dxf"), ("render", ".png"), ("share", ".glb")];

fn writes(cmd: &str) -> String {
    match FORMATS.iter().find(|f| f.0 == cmd) {
        Some((_, exts)) => format!("'{cmd}' writes {exts}, by --out's extension"),
        None => format!("'{cmd}' writes the format --out's extension names"),
    }
}

fn usage_of(cmd: &str) -> Result<String, InkError> {
    if let Some(c) = registry().commands().find(|c| c.name == cmd) {
        return Ok(format!("ink {cmd}: {}\n", c.help));
    }
    let Some((_, help, own)) = COMMANDS.iter().find(|c| c.0 == cmd && !c.1.is_empty()) else {
        let names = COMMANDS.iter().filter(|c| !c.1.is_empty()).map(|c| c.0).chain(registry().commands().map(|c| c.name));
        return Err(InkError { hint: ink::lang::closest(cmd, names), ..InkError::msg(format!("no command '{cmd}'")) });
    };
    let no_file = NO_FILE.contains(&cmd);
    let mut s = format!("usage: ink {cmd}{} [options]\n{help}\n", if no_file { "" } else { " <file.ink>" });
    let shared = MODEL_OPTIONS.iter().chain(PROCESS_OPTIONS).filter(|_| !no_file);
    let opts: Vec<&str> = own.iter().map(|o| o.name).chain(shared.copied()).collect();
    if !opts.is_empty() {
        s += "\noptions:\n";
    }
    for k in opts {
        s += &format!("  --{k:<W$} {}\n", option(cmd, k).1, W = OPTION_W);
    }
    Ok(s)
}

fn usage() -> String {
    let mut s = String::from(
        "ink - an implicit geometry kernel for AI agents\n\nusage: ink <command> <file.ink> [options]; ink help <command>: one command and its options; ink --version.\nAnswers are JSON; help, spec and std print text.\n\ncommands:\n",
    );
    let line = |name: &str, help: &str, opts: &[Opt]| {
        let opts: String = opts.iter().map(|o| format!(" --{}", o.name)).collect();
        format!("  {name:<11} {help}\n{}", if opts.is_empty() { String::new() } else { format!("              {}\n", opts.trim_start()) })
    };
    for (name, help, opts) in COMMANDS.iter().filter(|c| !c.1.is_empty()) {
        s += &line(name, help, opts);
    }
    s += "\npackage commands:\n";
    for c in registry().commands() {
        s += &format!("  {:<11} {}\n", c.name, c.help);
    }
    s += "\noptions (every command on a file takes --param and --t, every JSON answer --compact and --timeout; others only where listed):\n";
    for (k, _, help) in OPTION_HELP {
        s += &format!("  --{k:<W$} {help}\n", W = OPTION_W);
    }
    s += "\nUnits in options and answers: mm, g, N, MPa, N mm, degC, s, deg (ink spec --section Units).\nAn option may give its own: --res 0.01in, --param wall=0.25in.\n\nNew to ink: read docs/GUIDE.md.\n";
    s
}

pub const NO_FILE: &[&str] = &["help", "std", "spec", "mcp"];
const PROCESS_OPTIONS: &[&str] = &["compact", "timeout"];
pub const MODEL_OPTIONS: &[&str] = &["param", "t", "nominal"];
const REPEATED: &[&str] = &["param", "keys"];
const REPEATED_BY: &[(&str, &str)] = &[("check", "name"), ("require", "name"), ("render", "hide")];

fn repeats(cmd: &str, k: &str) -> bool {
    REPEATED.contains(&k) || REPEATED_BY.contains(&(cmd, k))
}

pub fn words(reg: &Registry, cmd: &str) -> Option<&'static ink::lang::command::Command> {
    reg.command(cmd).filter(|c| matches!(c.run, Run::Words { .. }))
}

pub fn no_file(reg: &Registry, cmd: &str) -> bool {
    NO_FILE.contains(&cmd) || words(reg, cmd).is_some()
}

pub fn commands(reg: &Registry) -> Vec<(&'static str, &'static [Opt])> {
    COMMANDS.iter().map(|c| (c.0, c.2)).chain(reg.commands().map(|c| (c.name, c.options))).collect()
}

fn check(reg: &Registry, a: &Args) -> Result<(), InkError> {
    let all = commands(reg);
    let Some((_, own)) = all.iter().find(|(c, _)| *c == a.cmd) else {
        if matches!(a.cmd.as_str(), "--help" | "-h") {
            return Ok(());
        }
        let names: Vec<&str> = all.iter().map(|(c, _)| *c).collect();
        let left = match a.cmd.as_str() {
            "assert" => Some("`ink assert` is now `ink require`: the same file, with (assert ...) written (require ...)"),
            "optimize" => Some("`ink optimize` left in 0.2 with (solve ...) and (optimize ...): the constraint solver and optimiser return as a package"),
            _ => None,
        };
        let hint = left.map(str::to_string).or_else(|| ink::lang::closest(&a.cmd, names.iter().copied())).unwrap_or_else(|| format!("commands: {}", names.join(" ")));
        return Err(InkError { hint: Some(hint), ..InkError::msg(format!("unknown command '{}'", a.cmd)) });
    };
    let no_file = no_file(reg, &a.cmd);
    let x = match no_file {
        _ if words(reg, &a.cmd).is_some() => None,
        true if a.cmd == "help" => a.extra.first(),
        true => a.file.as_ref(),
        false => a.extra.first(),
    };
    if let Some(x) = x {
        let hint = match a.cmd.as_str() {
            "spec" => "ink spec describes the language and takes no file; use ink spec (its headings) or ink spec --section NAME; use ink check FILE to inspect a model".into(),
            _ if no_file => format!("usage: ink {} [options]; options start with --", a.cmd),
            _ => format!("usage: ink {} <file.ink> [options]; options start with --", a.cmd),
        };
        return Err(InkError {
            hint: Some(hint),
            ..InkError::msg(format!("unexpected argument '{x}': '{}' takes {}", a.cmd, if no_file { "no positional arguments" } else { "one file" }))
        });
    }
    let shared = PROCESS_OPTIONS.iter().filter(|_| !NO_FILE.contains(&a.cmd.as_str())).chain(MODEL_OPTIONS.iter().filter(|_| !no_file));
    let known: Vec<String> = shared.copied().chain(own.iter().map(|o| o.name)).map(|k| format!("--{k}")).collect();
    let mut keys: Vec<&String> = a.opts.keys().collect();
    keys.sort();
    for k in keys {
        if !known.iter().any(|o| o[2..] == **k) {
            let elsewhere: Vec<&str> = all.iter().filter(|(_, o)| o.iter().any(|o| o.name == k)).map(|(c, _)| *c).collect();
            let hint = match elsewhere.is_empty() {
                true if k == "format" && own.iter().any(|o| o.name == "out") => writes(&a.cmd),
                false => format!("--{k} is an option of {}, not of '{}'", elsewhere.join(", "), a.cmd),
                true if known.is_empty() => format!("'{}' takes no options", a.cmd),
                true => ink::lang::closest(&format!("--{k}"), known.iter().map(String::as_str)).unwrap_or_else(|| format!("'{}' takes {}", a.cmd, known.join(" "))),
            };
            return Err(InkError { hint: Some(hint), ..InkError::msg(format!("unknown option --{k} for '{}'", a.cmd)) });
        }
        let given = &a.opts[k];
        if k == "out" && given.iter().any(String::is_empty) {
            return Err(InkError { hint: Some(format!("-o FILE: {}", writes(&a.cmd))), ..InkError::msg("--out (-o) takes a file, given none") });
        }
        if k == "hide" && given.iter().any(String::is_empty) {
            return Err(InkError::msg("--hide takes a target, given none"));
        }
        if given.len() > 1 && !repeats(&a.cmd, k) {
            let values: Vec<String> = given.iter().map(|v| format!("'{v}'")).collect();
            let theirs: Vec<String> = REPEATED_BY.iter().map(|(c, o)| format!("{c}'s --{o}")).collect();
            return Err(InkError {
                hint: Some(format!("give it once: a call per value (only --{} repeat, and {})", REPEATED.join(" and --"), theirs.join(", "))),
                ..InkError::msg(format!("--{k} takes one value, given {}: {}", given.len(), values.join(", ")))
            });
        }
    }
    Ok(())
}

static DISTRIBUTION: std::sync::OnceLock<(&'static Registry, &'static str, &'static str, Option<Plug>)> = std::sync::OnceLock::new();

pub use cli::require::{Coverage, Plug, Solvers};

pub(crate) fn solvers() -> Option<Plug> {
    DISTRIBUTION.get().and_then(|d| d.3)
}

pub const VERSION: &str = env!("CARGO_PKG_VERSION");

pub fn version() -> String {
    let kernel = format!("ink {VERSION}");
    match DISTRIBUTION.get().map(|d| d.2) {
        Some(own) if own != kernel => format!("{own} (kernel {kernel})"),
        _ => kernel,
    }
}

/// The language's reference: here, not in `ink`, whose `code()` keys cached answers and would change with its text.
pub const SPEC: &str = include_str!("../../../docs/IR.md");

pub fn registry() -> &'static Registry {
    DISTRIBUTION.get().map_or_else(ink::registry, |d| d.0)
}

pub fn reference() -> &'static str {
    DISTRIBUTION.get().map_or(SPEC, |d| d.1)
}

pub fn main(reg: &'static Registry, spec: &'static str, version: &'static str, solvers: Option<Plug>) {
    DISTRIBUTION.set((reg, spec, version, solvers)).ok();
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.first().is_some_and(|c| c == "mcp") {
        std::process::exit(run(args));
    }
    // `ink mcp` runs on this thread so it blocks signals before any other thread starts.
    let worker = std::thread::Builder::new().stack_size(256 << 20).spawn(move || run(args)).expect("spawn");
    std::process::exit(worker.join().unwrap_or(2));
}

pub fn run(raw: Vec<String>) -> i32 {
    let t0 = Instant::now();
    if raw == ["--version"] {
        println!("{}", version());
        return 0;
    }
    let a = Args::parse(&raw);
    if let Err(e) = check(registry(), &a) {
        return fail(e, &a);
    }
    let text = match a.cmd.as_str() {
        "help" | "--help" | "-h" => Some(a.file.as_deref().map_or_else(|| Ok(usage()), usage_of)),
        "std" => Some(std_lib(&a)),
        "spec" => Some(spec(&a)),
        "mcp" => return mcp::serve(),
        _ => None,
    };
    if let Some(res) = text {
        return match res {
            Ok(text) => {
                print!("{text}");
                0
            }
            Err(e) => fail(e, &a),
        };
    }
    let timeout = match a.timeout() {
        Ok(t) => t,
        Err(e) => return fail(e, &a),
    };
    let env_deadline = ink::lang::command::limit();
    let flag_deadline = timeout.map(|s| std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map_or(0.0, |d| d.as_secs_f64()) + s);
    if let Some(at) = flag_deadline {
        ink::lang::command::set_limit(at);
    }
    let stop_at = match (env_deadline.map(|d| d - ANSWER_S), flag_deadline) {
        (Some(a), Some(b)) => Some(a.min(b)),
        (a, b) => a.or(b),
    };
    if let Some(at) = stop_at {
        ink::stop::at(at);
    }
    let (text, code) = answer(&a, t0, &ink::stop::reached);
    print!("{text}");
    code
}

fn status(a: &Args, v: &J) -> i32 {
    if a.cmd == "require" && v["all_yes"] == json!(false) { NOT_ALL_YES } else { 0 }
}

/// `ink require` exit code when a requirement is not yes; 1 stays an error, 0 all yes.
pub const NOT_ALL_YES: i32 = 3;

/// Disk cache for pure-JSON read-only commands: repeat calls skip re-meshing/proving.
/// Keyed by file bytes + args + binary version; files with non-std imports are never cached
/// (their content is not in the key). Disable with INK_NO_CACHE=1.
const CACHEABLE: &[&str] = &["check", "require", "mass", "bounds", "dfm", "distance", "components"];
const CACHE_DIR: &str = "ink-cache-v1";

fn disk_cache_key(a: &Args) -> Option<String> {
    if std::env::var_os("INK_NO_CACHE").is_some() || !CACHEABLE.contains(&a.cmd.as_str()) {
        return None;
    }
    let file = a.file.as_deref()?;
    let bytes = std::fs::read(file).ok()?;
    let text = String::from_utf8_lossy(&bytes);
    let mut rest = text.as_ref();
    while let Some(i) = rest.find("(import") {
        let after = &rest[i + 7..];
        let name = after.split('"').nth(1)?;
        if name != "std" {
            return None;
        }
        rest = after;
    }
    use std::hash::{Hash, Hasher};
    let mut h = std::collections::hash_map::DefaultHasher::new();
    CACHE_DIR.hash(&mut h);
    VERSION.hash(&mut h);
    a.cmd.hash(&mut h);
    bytes.hash(&mut h);
    let mut opts: Vec<(&String, &Vec<String>)> = a.opts.iter().collect();
    opts.sort_by(|x, y| x.0.cmp(y.0));
    for (k, vs) in opts {
        if k == "compact" || k == "timeout" {
            continue;
        }
        k.hash(&mut h);
        vs.hash(&mut h);
    }
    a.extra.hash(&mut h);
    Some(format!("{:016x}", h.finish()))
}

fn disk_cache_get(key: &str) -> Option<J> {
    let path = std::env::temp_dir().join(CACHE_DIR).join(format!("{key}.json"));
    let text = std::fs::read_to_string(path).ok()?;
    serde_json::from_str(&text).ok()
}

fn disk_cache_put(key: &str, v: &J) {
    if v["plain"].is_string() || v["stopped"] == json!(true) {
        return;
    }
    let dir = std::env::temp_dir().join(CACHE_DIR);
    if std::fs::create_dir_all(&dir).is_err() {
        return;
    }
    let tmp = dir.join(format!("{key}.{}.tmp", std::process::id()));
    if std::fs::write(&tmp, serde_json::to_string(v).unwrap_or_default()).is_ok() {
        let _ = std::fs::rename(&tmp, dir.join(format!("{key}.json")));
    }
}

#[cfg(test)]
#[test]
fn disk_cache_key_ignores_compact_and_timeout() {
    let dir = std::env::temp_dir().join(format!("ink-cache-test-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let file = dir.join("t.ink");
    std::fs::write(&file, "(import \"std\")\n(body a (shape (box 1 1 1)))\n").unwrap();
    let f = file.to_string_lossy().to_string();
    let base = disk_cache_key(&Args::parse(&["mass".into(), f.clone()]));
    let decorated = disk_cache_key(&Args::parse(&["mass".into(), f.clone(), "--compact".into(), "--timeout".into(), "5".into()]));
    let other = disk_cache_key(&Args::parse(&["mass".into(), f.clone(), "--param".into(), "x=2".into()]));
    assert!(base.is_some() && base == decorated && base != other);
    let _ = std::fs::remove_dir_all(&dir);
}

fn answer(a: &Args, t0: Instant, stop: &(dyn Fn() -> bool + Sync)) -> (String, i32) {
    let cache_key = disk_cache_key(a);
    if let Some(k) = &cache_key {
        if let Some(v) = disk_cache_get(k) {
            let code = status(a, &v);
            return (format!("{}\n", publish(v, a, t0.elapsed().as_secs_f64() * 1e3)), code);
        }
    }
    let answer = match words(registry(), &a.cmd) {
        Some(Command { run: Run::Words { run, .. }, .. }) => run(registry(), a, stop),
        _ => dispatch(registry(), a),
    };
    match answer {
        Ok(v) if v["plain"].is_string() => (v["plain"].as_str().unwrap_or_default().to_string(), status(a, &v)),
        Ok(v) => {
            if let Some(k) = &cache_key {
                disk_cache_put(k, &v);
            }
            let code = status(a, &v);
            (format!("{}\n", publish(v, a, t0.elapsed().as_secs_f64() * 1e3)), code)
        }
        Err(e) if e.open == Some(ink::lang::Open::Stopped) => {
            let (v, code) = if a.cmd == "require" {
                (json!({"stopped": true, "reason": e.message, "requirements": [], "all_yes": false}), NOT_ALL_YES)
            } else if a.cmd == "interfere" {
                (json!({"stopped": true, "reason": e.message, "pairs": [], "planning_incomplete": true}), 0)
            } else {
                (json!({"stopped": true, "reason": e.message}), 0)
            };
            if a.cmd == "require" && a.get("plain").is_some() {
                return (format!("{}\n", e.message), code);
            }
            (format!("{}\n", publish(v, a, t0.elapsed().as_secs_f64() * 1e3)), code)
        }
        Err(e) if a.cmd == "require" && a.get("plain").is_some() => {
            let caller = e.called_from.iter().find(|(_, file, ..)| file != "std").filter(|_| e.file == "std");
            eprintln!(
                "{}",
                match caller {
                    Some((f, file, line, _)) => format!("{file}:{line}: in ({f} ...): {}", e.message),
                    None if e.line > 0 => format!("{}:{}: {}", e.file, e.line, e.message),
                    None => e.message,
                }
            );
            if let Some(hint) = e.hint {
                eprintln!("  {hint}");
            }
            (String::new(), 1)
        }
        Err(e) => (failed(e, a), 1),
    }
}

pub fn answered_here(argv: &[String]) -> bool {
    let a = Args::parse(argv);
    matches!(words(registry(), &a.cmd), Some(Command { run: Run::Words { here, .. }, .. }) if here(&a))
}

pub fn printed(argv: &[String], stop: &(dyn Fn() -> bool + Sync)) -> (String, bool) {
    let t0 = Instant::now();
    let a = Args::parse(argv);
    match check(registry(), &a) {
        Ok(()) => {
            let (text, code) = answer(&a, t0, stop);
            (text, code != 1)
        }
        Err(e) => (failed(e, &a), false),
    }
}

/// Searches stop this long before the limit: answering took 0.7–0.95 s on a 4-param
/// clearance (6 threads, Ryzen AI MAX+ 395).
const ANSWER_S: f64 = 3.0;

fn format_json(v: &J, a: &Args) -> String {
    match a.get("compact") {
        Some(_) => to_compact(v),
        None => to_pretty(v),
    }
}

fn publish(mut v: J, a: &Args, ms: f64) -> String {
    if let J::Object(m) = &mut v {
        let mut out = serde_json::Map::new();
        out.insert("ok".into(), json!(true));
        out.append(m);
        if ink::stop::reached() {
            out.insert("stopped".into(), json!(true));
        }
        out.insert("ms".into(), n(ms));
        v = J::Object(out);
    }
    format_json(&v, a)
}

fn fail(e: InkError, a: &Args) -> i32 {
    print!("{}", failed(e, a));
    1
}

fn failed(e: InkError, a: &Args) -> String {
    let mut v = json!({"ok": false, "error": e.to_json()});
    if ink::stop::reached() {
        v["stopped"] = json!(true);
    }
    format!("{}\n", format_json(&v, a))
}

fn dispatch(reg: &'static Registry, a: &Args) -> Result<J, InkError> {
    let mut s = session(reg, a)?;
    if a.cmd == "require" {
        return cmd_require(s, a);
    }
    if let Some(Command { run: Run::Model(run), .. }) = reg.command(&a.cmd) {
        return run(&mut s, a);
    }
    if matches!(a.cmd.as_str(), "eval" | "mass") {
        let r = Records::new(a);
        let named = |attrs: &Attrs| -> Vec<u32> {
            match a.cmd.as_str() {
                "eval" => attrs_read(a, attrs)
                    .into_iter()
                    .filter(|_| r.names("attrs"))
                    .filter(|&f| attrs.iter().any(|(k, v)| matches!(v, Value::Field(g, _) if *g == f) && (r.names(&format!("attrs.{k}")) || r.names_exactly("attrs"))))
                    .collect(),
                _ => attrs_read(a, attrs),
            }
        };
        let mut fields: Vec<u32> = Vec::new();
        for it in s.items(a)? {
            fields.extend(named(&it.attrs).into_iter().map(|f| s.doc.place(f, &it)));
        }
        s.want(&fields)?;
    }
    let mut out = run_command(&mut s, a)?;
    let items: Vec<Item> = match a.cmd.as_str() {
        "eval" | "bounds" | "slice" | "mesh" | "components" | "render" | "print-check" | "ray" | "mass" => s.items(a).unwrap_or_default(),
        "distance" => ["a", "b"].iter().filter_map(|k| a.get(k)).filter_map(|t| s.doc.items(t).ok()).flatten().collect(),
        _ => vec![],
    };
    let mut roots = s.doc.placed_reads(&items);
    for it in &items {
        roots.extend(attrs_read(a, &it.attrs).into_iter().map(|f| s.doc.place(f, it)));
    }
    let mut seen = std::collections::HashSet::new();
    roots.retain(|&f| seen.insert(f) && s.doc.unmeasured(&[f]).is_empty());
    ink::lang::command::inexact_reads(&s, &mut out, &roots);
    Ok(out)
}

fn attrs_read(a: &Args, attrs: &Attrs) -> Vec<u32> {
    let names: Vec<&str> = match a.cmd.as_str() {
        "eval" if Records::new(a).wants("attrs") => attrs.iter().map(|(k, _)| k.as_str()).collect(),
        "mass" => match a.get("density") {
            Some(v) if ink::lang::materials::density_option(v).is_some() => vec![],
            v => vec![v.unwrap_or("density")],
        },
        _ => vec![],
    };
    fn fields(v: &Value, out: &mut Vec<u32>) {
        match v {
            Value::Field(f, _) => out.push(*f),
            Value::Vec(items) => items.iter().for_each(|x| fields(x, out)),
            _ => {}
        }
    }
    let mut out = Vec::new();
    attrs.iter().filter(|(k, _)| names.contains(&k.as_str())).for_each(|(_, v)| fields(v, &mut out));
    out
}

fn run_command(s: &mut Session, a: &Args) -> Result<J, InkError> {
    match a.cmd.as_str() {
        "check" => cmd_check(s, a),
        "eval" => cmd_eval(s, a),
        "bounds" => cmd_bounds(s, a),
        "slice" => cmd_slice(s, a),
        "mesh" => cmd_mesh(s, a),
        "components" => cmd_components(s, a),
        "interfere" => cmd_interfere(s, a),
        "render" => cmd_render(s, a),
        "print-check" => cmd_print_check(s, a),
        "dfm" => cmd_dfm(s, a),
        "ray" => cmd_ray(s, a),
        "mass" => cmd_mass(s, a),
        "distance" => cmd_distance(s, a),
        other => Err(InkError {
            hint: Some(format!("commands: {}", commands(s.doc.registry).iter().map(|(c, _)| *c).collect::<Vec<_>>().join(" "))),
            ..InkError::msg(format!("unknown command '{other}'"))
        }),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use ink::lang::{Form, Package, Reader};
    use ink::sexp::Sexp;

    struct Echo;

    fn echo(s: &mut ModelView, a: &Args) -> Result<J, InkError> {
        Ok(json!({"word": a.get("word"), "has_b": s.doc.body("b").is_some(), "t": s.ctx.t}))
    }

    static ECHO: [Command; 1] =
        [Command { name: "echo", options: &[Opt::reads("word"), Opt::reads("quiet")], help: "say --word", tool: r#"says the word. {"word": "hi"}"#, run: Run::Model(echo) }];

    impl Package for Echo {
        fn name(&self) -> &'static str {
            "echo"
        }
        fn forms(&self) -> &'static [&'static str] {
            &[]
        }
        fn read(&self, _: &mut Reader, _: &Sexp, head: &str, _: &[Sexp]) -> Result<Arc<dyn Form>, InkError> {
            Err(InkError::msg(format!("echo reads no form '{head}'")))
        }
        fn commands(&self) -> &'static [Command] {
            &ECHO
        }
        fn check_command(&self, cmd: &str, a: &Args) -> Result<(), InkError> {
            if cmd == "echo" && a.flag("quiet")? && a.get("word").is_some() {
                return Err(InkError::msg("--quiet does not combine with --word"));
            }
            Ok(())
        }
        fn check(&self, _: &mut ModelView) -> serde_json::Map<String, J> {
            serde_json::Map::from_iter([("echo_checked".to_string(), json!(true))])
        }
    }

    static REGISTRY: Registry = Registry::new(&[&Echo]);

    #[test]
    fn a_package_command_is_dispatched_through_the_registry() {
        let dir = std::env::temp_dir().join(format!("ink-echo-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let file = dir.join("m.ink");
        std::fs::write(&file, "(import \"std\")\n(body b (shape (sphere 1)))\n").unwrap();
        let argv = |more: &[&str]| Args::parse(&["echo", &file.to_string_lossy()].iter().chain(more).map(|s| s.to_string()).collect::<Vec<_>>());
        let a = argv(&["--word", "hi", "--t", "0.5"]);
        check(&REGISTRY, &a).unwrap();
        assert_eq!(dispatch(&REGISTRY, &a).unwrap(), json!({"word": "hi", "has_b": true, "t": 0.5}));
        assert!(commands(&REGISTRY).contains(&("echo", &[Opt::reads("word"), Opt::reads("quiet")][..])));
        let typo = check(&REGISTRY, &argv(&["--wrod", "hi"])).unwrap_err();
        assert_eq!(typo.message, "unknown option --wrod for 'echo'");
        let bad = Args::parse(&["echo", &dir.join("missing.ink").to_string_lossy(), "--quiet", "--word", "hi"].map(String::from));
        check(&REGISTRY, &bad).unwrap();
        assert_eq!(dispatch(&REGISTRY, &bad).unwrap_err().message, "--quiet does not combine with --word");
        let checked = dispatch(&REGISTRY, &Args::parse(&["check".to_string(), file.to_string_lossy().to_string()])).unwrap();
        assert_eq!(checked["echo_checked"], json!(true), "{checked}");
        let absent = dispatch(registry(), &a).unwrap_err();
        assert_eq!(absent.message, "unknown command 'echo'");
        let _ = std::fs::remove_dir_all(&dir);
    }
}
