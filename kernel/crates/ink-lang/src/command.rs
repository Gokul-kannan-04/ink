use crate::InkError;
use crate::units::Quantity;
use crate::view::ModelView;
use crate::{Form, Inexact, Item};
use ink_core::V3;
use ink_core::graph::NodeId;
use serde_json::{Value as J, json};
use std::collections::HashMap;

pub use crate::records::{Records, to_compact, to_pretty};

pub struct Command {
    pub name: &'static str,
    pub options: &'static [Opt],
    /// `ink help` text: a line, then its options each indented 16 spaces.
    pub help: &'static str,
    /// The MCP tool description: one line, with its options as JSON (`{"name": "duct"}`).
    pub tool: &'static str,
    pub run: Run,
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub struct Opt {
    pub name: &'static str,
    pub writes: Writes,
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Writes {
    No,
    File,
    FileOrOwn,
}

impl Opt {
    pub const fn reads(name: &'static str) -> Opt {
        Opt { name, writes: Writes::No }
    }
    pub const fn writes(name: &'static str) -> Opt {
        Opt { name, writes: Writes::File }
    }
    pub const fn writes_or_own(name: &'static str) -> Opt {
        Opt { name, writes: Writes::FileOrOwn }
    }
}

pub enum Run {
    Model(fn(&mut ModelView, &Args) -> Result<J, InkError>),
    Words { run: fn(&'static crate::Registry, &Args, &(dyn Fn() -> bool + Sync)) -> Result<J, InkError>, here: fn(&Args) -> bool },
}

pub struct Args {
    pub cmd: String,
    pub file: Option<String>,
    pub opts: HashMap<String, Vec<String>>,
    pub extra: Vec<String>,
}

impl Args {
    pub fn parse(v: &[String]) -> Args {
        if v.len() == 1 && matches!(v[0].as_str(), "--help" | "-h") {
            return Args { cmd: "help".into(), file: None, opts: HashMap::new(), extra: Vec::new() };
        }
        let mut pos = Vec::new();
        let mut opts: HashMap<String, Vec<String>> = HashMap::new();
        let mut i = 0;
        while i < v.len() {
            if v[i] == "--" {
                pos.extend(v[i + 1..].iter().cloned());
                break;
            }
            if let Some(k) = option(&v[i]) {
                let (k, val) = match k.split_once('=') {
                    Some((k, val)) => (k.to_string(), val.to_string()),
                    None if v.get(i + 1).is_some_and(|w| option(w).is_none()) => {
                        i += 1;
                        (k.to_string(), v[i].clone())
                    }
                    None if matches!(k, "out" | "hide") => (k.to_string(), String::new()),
                    None => (k.to_string(), "true".to_string()),
                };
                opts.entry(k).or_default().push(val);
            } else {
                pos.push(v[i].clone());
            }
            i += 1;
        }
        let mut pos = pos.into_iter();
        Args { cmd: pos.next().unwrap_or_else(|| "help".into()), file: pos.next(), opts, extra: pos.collect() }
    }

    pub fn get(&self, k: &str) -> Option<&str> {
        self.opts.get(k).and_then(|v| v.last()).map(|s| s.as_str())
    }

    pub fn flag(&self, k: &str) -> Result<bool, InkError> {
        match self.get(k) {
            None => Ok(false),
            Some("true") => Ok(true),
            Some(v) => Err(InkError::msg(format!("--{k} takes no value, got '{v}'"))),
        }
    }

    pub fn f64(&self, k: &str) -> Result<Option<f64>, InkError> {
        let q = match k {
            "res" | "max-res" | "accuracy" | "at" | "layer-height" | "bead-width" => Some(Quantity::Length),
            "max-overhang" => Some(Quantity::Angle),
            "t" | "timeout" => Some(Quantity::Time),
            _ => None,
        };
        self.get(k)
            .map(|s| match (s.parse::<f64>(), q) {
                (Ok(v), _) => Ok(v),
                (Err(_), Some(q)) => crate::sexp::number_of(s, q, &format!("--{k}")).map_err(InkError::msg),
                (Err(_), None) => Err(InkError::msg(format!("--{k} expects a number, got '{s}'"))),
            })
            .transpose()
    }

    pub fn timeout(&self) -> Result<Option<f64>, InkError> {
        match self.f64("timeout")? {
            Some(s) if !(s > 0.0 && s.is_finite()) => Err(InkError::msg(format!("--timeout expects seconds above 0, got '{}'", self.get("timeout").unwrap_or_default()))),
            s => Ok(s),
        }
    }

    pub fn moment(&self) -> Result<f64, InkError> {
        match self.f64("t")? {
            Some(t) if !t.is_finite() => Err(InkError::msg(format!("--t expects a moment, a finite number of seconds, got '{}'", self.get("t").unwrap_or_default()))),
            t => Ok(t.unwrap_or(0.0)),
        }
    }

    pub fn cell(&self, k: &str) -> Result<Option<f64>, InkError> {
        match self.f64(k)? {
            Some(h) if !(h > 0.0 && h.is_finite()) => Err(InkError::msg(format!("--{k} expects a cell size above 0, got '{}'", self.get(k).unwrap_or_default()))),
            h => Ok(h),
        }
    }
}

fn option(w: &str) -> Option<&str> {
    match w {
        "-o" => Some("out"),
        _ => w.strip_prefix("--"),
    }
}

/// Unix seconds as f64 bits; 0: none.
static DEADLINE: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);

pub fn set_limit(at: f64) {
    DEADLINE.store(at.to_bits(), std::sync::atomic::Ordering::Relaxed);
}

/// Unix seconds: `ink mcp` sets INK_DEADLINE; the CLI sets it from `--timeout`.
pub fn limit() -> Option<f64> {
    let from_flag = f64::from_bits(DEADLINE.load(std::sync::atomic::Ordering::Relaxed));
    let from_env = std::env::var("INK_DEADLINE").ok().and_then(|v| v.parse::<f64>().ok());
    match (from_flag > 0.0, from_env) {
        (true, Some(e)) => Some(from_flag.min(e)),
        (true, None) => Some(from_flag),
        (false, e) => e,
    }
}

pub fn solved(s: &ModelView) -> Result<(), InkError> {
    match s.unsolved.first() {
        Some((_, e)) => Err(e.clone()),
        None => Ok(()),
    }
}

pub fn items(s: &mut ModelView, a: &Args) -> Result<Vec<Item>, InkError> {
    Ok(match a.get("target") {
        Some(t) => s.doc.items(t)?,
        None => s.doc.default_items()?,
    })
}

pub fn form_named<T: Form>(s: &ModelView, kind: &str, a: &Args, flag: &str) -> Result<String, InkError> {
    s.doc.picked::<T>(kind, a.get(flag)).map(|e| e.name.clone()).map_err(|e| match s.doc.forms::<T>().next() {
        Some(_) if e.hint.is_none() => InkError { hint: Some(format!("--{flag} NAME picks one")), ..e },
        _ => e,
    })
}

/// The reader's grammar (Doc::check_param_name), so a printed name sets it via `--param` unquoted.
pub fn param_name(name: &str) -> bool {
    name.split('.').all(param_word)
}

pub fn param_word(w: &str) -> bool {
    let mut c = w.chars();
    c.next().is_some_and(|c| c.is_ascii_alphabetic()) && c.all(|c| c.is_ascii_alphanumeric() || c == '-' || c == '_')
}

pub struct ParamArgs {
    pub values: Vec<(String, crate::Given)>,
    pub ranges: Vec<(String, (f64, f64))>,
    pub pinned: Vec<String>,
}

fn param_specs(raw: &str) -> Vec<String> {
    let (mut out, mut cur, mut quoted, mut escaped) = (Vec::new(), String::new(), false, false);
    for c in raw.chars() {
        match c {
            _ if escaped => escaped = false,
            '\\' if quoted => escaped = true,
            '"' => quoted = !quoted,
            ',' if !quoted => {
                out.push(std::mem::take(&mut cur));
                continue;
            }
            _ => {}
        }
        cur.push(c);
    }
    out.push(cur);
    out
}

pub fn not_a_number(k: &str, v: &str) -> String {
    let num = |v: &str| crate::sexp::number(v.trim()).map(|_| ());
    let e = match v.split_once(':') {
        Some((lo, hi)) => num(lo).and_then(|_| num(hi)).err(),
        None => num(v).err(),
    };
    format!("--param {k}: {}", e.unwrap_or_else(|| format!("'{v}' is no number")))
}

/// `name=v` a value, `name=lo:hi` a range (valued at its middle), `name=v:v` a pin, `name="text"` a JSON string.
pub fn param_args(a: &Args) -> Result<ParamArgs, InkError> {
    let mut p = ParamArgs { values: Vec::new(), ranges: Vec::new(), pinned: Vec::new() };
    let num = |k: &str, v: &str| crate::sexp::number(v.trim()).map_err(|e| InkError::msg(format!("--param {k}: {e}")));
    for spec in a.opts.get("param").into_iter().flatten().flat_map(|s| param_specs(s)) {
        let (k, v) = spec.split_once('=').ok_or_else(|| InkError::msg(format!("--param expects name=value or name=lo:hi, got '{spec}'")))?;
        let k = k.trim().to_string();
        if p.values.iter().any(|(n, _)| *n == k) {
            return Err(InkError::msg(format!("--param {k} is given twice: give each param one value (name=v), range (name=lo:hi) or pin (name=v:v)")));
        }
        if v.trim_start().starts_with('"') {
            let t: String =
                serde_json::from_str(v.trim()).map_err(|e| InkError::msg(format!("--param {k}: a quoted text is a JSON string, \"...\" with escapes as JSON's ({e}), got {v}")))?;
            p.values.push((k, crate::Given::text(&t)));
            continue;
        }
        let text = Some(std::sync::Arc::<str>::from(v));
        let range = v.split_once(':').map(|(lo, hi)| (num(&k, lo), num(&k, hi)));
        match range {
            None | Some((Err(_), _) | (_, Err(_))) => match num(&k, v) {
                Ok((value, unit)) => p.values.push((k.clone(), crate::Given { value, unit, text, case: None })),
                Err(_) => p.values.push((k.clone(), crate::Given { value: f64::NAN, unit: None, text, case: None })),
            },
            Some((Ok((lo, ul)), Ok((hi, uh)))) => {
                let unit = match (ul, uh) {
                    (Some(a), Some(b)) => Some(crate::units::kept(a, b).map_err(|m| InkError::msg(format!("--param {k}: a range's ends {m}")))?),
                    (None, None) => None,
                    _ => return Err(InkError::msg(format!("--param {k}={v}: give both ends of the range a unit"))),
                };
                if !(lo <= hi && lo.is_finite() && hi.is_finite()) {
                    return Err(InkError::msg(format!("--param {k}={lo}:{hi}: a range needs finite lo <= hi")));
                }
                p.values.push((k.clone(), crate::Given { value: ink_core::eval::span_mid((lo, hi)), unit, text, case: None }));
                if lo == hi {
                    p.pinned.push(k);
                } else {
                    p.ranges.push((k, (lo, hi)));
                }
            }
        }
    }
    Ok(p)
}

pub fn nominal(a: &Args) -> Result<bool, InkError> {
    a.flag("nominal")
}

pub fn claim_scope(s: &ModelView, a: &Args) -> Result<crate::view::ClaimScope, InkError> {
    let (params, nominal) = (param_args(a)?, nominal(a)?);
    let given = t_span(a)?;
    let by_file = given.is_none() && a.get("t").is_none();
    let motion = given.or(s.doc.t_span.filter(|_| by_file));
    let mut spans: Vec<(usize, (f64, f64))> = if nominal { Vec::new() } else { s.declared_spans()? };
    let index = |k: &str| s.doc.param_index(k).ok_or_else(|| InkError::msg(format!("--param: unknown param '{k}'")));
    for k in &params.pinned {
        let i = index(k)?;
        spans.retain(|x| x.0 != i);
    }
    for (k, r) in &params.ranges {
        let i = index(k)?;
        spans.retain(|x| x.0 != i);
        spans.push((i, *r));
    }
    Ok(crate::view::ClaimScope { motion, by_file, spans })
}

pub fn t_span(a: &Args) -> Result<Option<(f64, f64)>, InkError> {
    let Some(raw) = a.get("t-span") else { return Ok(None) };
    let (x, y) = raw.split_once(':').ok_or_else(|| InkError::msg("--t-span expects a:b"))?;
    let time = |v: &str| crate::sexp::number_of(v.trim(), Quantity::Time, "--t-span").map_err(|e| InkError::msg(format!("--t-span a:b needs times: {e}")));
    let (x, y) = (time(x)?, time(y)?);
    if !(x < y && x.is_finite() && y.is_finite()) {
        return Err(InkError::msg("--t-span needs finite a < b"));
    }
    Ok(Some((x, y)))
}

/// Inline JSON, or `@file` / `-` (stdin): large probe sets exceed the argument limit.
pub fn json_arg(a: &Args, key: &str) -> Result<Option<J>, InkError> {
    let Some(raw) = a.get(key) else { return Ok(None) };
    let text = match raw {
        "-" => std::io::read_to_string(std::io::stdin()).map_err(|e| InkError::msg(format!("--{key} -: {e}")))?,
        _ => match raw.strip_prefix('@') {
            Some(path) => std::fs::read_to_string(path).map_err(|e| InkError::msg(format!("--{key} @{path}: {e}")))?,
            None => raw.to_string(),
        },
    };
    serde_json::from_str(&text).map(Some).map_err(|e| InkError::msg(format!("--{key} is not valid JSON: {e}")))
}

pub fn json_v3(p: &J) -> Option<V3> {
    let a = p.as_array().filter(|a| a.len() == 3)?;
    Some([a[0].as_f64()?, a[1].as_f64()?, a[2].as_f64()?])
}

pub fn parse_points(a: &Args) -> Result<Vec<V3>, InkError> {
    let v = json_arg(a, "points")?.ok_or_else(|| InkError::msg("eval needs --points '[[x,y,z],...]'"))?;
    if let Some(p) = json_v3(&v) {
        return Ok(vec![p]);
    }
    v.as_array().and_then(|arr| arr.iter().map(json_v3).collect::<Option<Vec<_>>>()).ok_or_else(|| InkError::msg("--points must be [x,y,z] or [[x,y,z],...]"))
}

/// Exact: rounding could move a bound past what it bounds.
pub fn n(v: f64) -> J {
    if v.is_finite() { json!(v) } else { J::Null }
}

pub fn v3(p: V3) -> J {
    json!([n(p[0]), n(p[1]), n(p[2])])
}

pub fn bounds(lo: f64, hi: f64) -> J {
    json!([n(lo), n(hi)])
}

/// An estimate, rounded to 10 significant digits; never a bound (use `n`).
pub fn measured(v: f64) -> J {
    if v.is_finite() { json!(format!("{v:.9e}").parse::<f64>().unwrap()) } else { J::Null }
}

pub fn extend(out: &mut J, more: J) {
    if let (Some(o), J::Object(m)) = (out.as_object_mut(), more) {
        o.extend(m);
    }
}

pub fn inexact_reads(s: &ModelView, out: &mut J, roots: &[NodeId]) {
    let x = s.doc.inexact(roots, &s.certified());
    if x.any() && out.is_object() {
        let names: Vec<String> = s.doc.params.iter().map(|p| p.name.clone()).collect();
        inexact_fields(out, &x, &names);
        out["measured"] = json!(true);
    }
    outside_band_reads(s, out, roots);
}

fn outside_band_reads(s: &ModelView, out: &mut J, roots: &[NodeId]) {
    let mut ks = s.doc.params_read(roots);
    ks.sort_unstable();
    ks.dedup();
    let o: serde_json::Map<String, J> = ks
        .into_iter()
        .filter_map(|k| {
            let p = &s.doc.params[k];
            let at_declared = s.ctx.params.get(k) == Some(&p.default) && !s.overrides.iter().any(|(name, _)| *name == p.name);
            p.outside_band().filter(|_| at_declared).and(p.band(p.default)).map(|(a, b)| (p.name.clone(), json!({"value": n(p.default), "band": bounds(a, b)})))
        })
        .collect();
    if !o.is_empty() && out.is_object() {
        out["outside_band"] = J::Object(o);
    }
}

pub fn inexact_fields(r: &mut J, x: &Inexact, names: &[String]) {
    if !x.samples.is_empty() {
        r["samples"] = sources_json(&x.samples);
    }
    if !x.solved.is_empty() {
        r["solved_inputs"] = json!(x.solved.iter().map(|&k| &names[k as usize]).collect::<Vec<_>>());
    }
    if !x.unsettled.is_empty() {
        r["unsettled"] = J::Object(x.unsettled.iter().map(|(k, why)| (names[*k as usize].clone(), json!(why))).collect());
    }
    if !x.notes.is_empty() {
        r["notes"] = json!(x.notes);
    }
    if !x.typical.is_empty() {
        r["typical_strengths"] = json!(x.typical);
    }
}

pub fn sources_json(sources: &[std::sync::Arc<ink_core::grid::Source>]) -> J {
    J::Array(
        sources
            .iter()
            .map(|s| {
                let mut o = json!({"source": s.what, "kind": s.kind, "at": s.at, "res": n(s.res),
                    "error_bound": s.band.map_or(J::Null, |b| n(b.err))});
                if let Some((m, k)) = s.measured {
                    o["measured_error"] = json!({"max": n(m), "points": k});
                }
                if let Some(note) = &s.note {
                    o["note"] = json!(note);
                }
                o
            })
            .collect(),
    )
}
