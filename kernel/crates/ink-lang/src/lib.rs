use ink_core::{V3, eval, graph, tape};
mod error;
pub use error::{InkError, Open, Refused};
use ink_kernel::{cache, mesh, query};
pub use units::Quantity;

mod grid {
    pub use ink_core::grid::*;
    pub use ink_io::stl::{MeshDistance, read_stl};
}

use crate::eval::{Ctx, eval_point};
use crate::graph::{BinOp, Graph, NodeId, UnOp, Var};
use crate::sexp::{SK, Sexp, parse};
use crate::tape::Tape;
use std::collections::{HashMap, HashSet};
use std::path::{Path, PathBuf};
use std::rc::Rc;

pub mod answer;
mod assert;
mod author;
mod build;
mod carried;
pub mod check;
pub mod claims;
pub mod command;
pub mod cost;
mod estimate;
mod expr;
mod ext;
pub mod family;
pub mod follow;
mod font;
mod frame;
mod inexact;
pub mod interfere;
mod load;
pub mod look;
mod lookup;
pub mod loose;
mod magnitude;
pub use magnitude::Magnitude;
pub mod materials;
pub mod motion;
pub mod pairs;
mod params;
mod place;
mod profile;
mod rates;
mod reach;
mod reader;
mod records;
mod results;
mod said;
mod services;
pub mod sexp;
mod targets;
mod top;
mod transform;
pub mod units;
mod v2;
pub use units::Given;
pub mod validity;
pub mod view;
mod words;

pub use self::ext::*;
pub use self::follow::Follow;
pub use self::inexact::*;
use self::load::{canonical, index_read, not_read, sibling};
pub use self::load::{import_dirs, import_path, shown};
pub use self::reach::{Reach, plane_reach, reach_in, reach_of};
pub use self::reader::*;
pub use self::results::sampled_result;
use self::words::{
    BUILTINS, Builtin, CAD_WORDS, COMPARISONS, CONSTANTS, FORM_FUNCTIONS, SPECIAL, builtin, comment_hint, fn_written_as_def, has_point, in_std, is_reserved, near, reserved_hint,
    std_forms, unknown_function_hint,
};
pub use self::words::{builtin_words, choices, closest};

pub const STD_SRC: &str = include_str!("../../../std/std.ink");

const MAX_CALL_DEPTH: usize = 256;
pub const DEFAULT_DOMAIN: (V3, V3) = ([-500.0; 3], [500.0; 3]);

/// 1/20 000 of the window: 0.05 mm, below what parts are made to.
pub const ACCURACY: f64 = 1.0 / 20_000.0;

#[derive(Clone, Debug)]
pub struct BridgeRegion {
    pub dirs: Vec<[NodeId; 2]>,
    pub span: NodeId,
    pub step: NodeId,
    pub fail_on_unbridged: bool,
}

#[derive(Clone, Debug)]
pub struct PrintRegion {
    pub shape: NodeId,
    pub region: Option<NodeId>,
    pub exclude: Option<NodeId>,
    pub bed: NodeId,
    pub slope: NodeId,
    pub height: NodeId,
    pub bridge: Option<BridgeRegion>,
}

impl PrintRegion {
    pub fn nodes(&self) -> Vec<NodeId> {
        let mut out = vec![self.shape];
        if let Some(r) = self.region {
            out.push(r);
        }
        if let Some(ex) = self.exclude {
            out.push(ex);
        }
        out.extend([self.bed, self.slope, self.height]);
        if let Some(b) = &self.bridge {
            out.extend([b.span, b.step]);
            for d in &b.dirs {
                out.extend(*d);
            }
        }
        out
    }

    pub fn clipped(&self, g: &mut Graph, r: NodeId) -> PrintRegion {
        let region = Some(match self.region {
            Some(prev) => g.max(prev, r),
            None => r,
        });
        PrintRegion { region, ..self.clone() }
    }

    pub fn excluded(&self, g: &mut Graph, target: NodeId) -> PrintRegion {
        let exclude = Some(match self.exclude {
            Some(prev) => g.min(prev, target),
            None => target,
        });
        PrintRegion { exclude, ..self.clone() }
    }

    pub fn map_nodes(&self, mut f: impl FnMut(NodeId) -> NodeId) -> PrintRegion {
        PrintRegion {
            shape: f(self.shape),
            region: self.region.map(&mut f),
            exclude: self.exclude.map(&mut f),
            bed: f(self.bed),
            slope: f(self.slope),
            height: f(self.height),
            bridge: self.bridge.as_ref().map(|b| BridgeRegion {
                dirs: b.dirs.iter().map(|[x, y]| [f(*x), f(*y)]).collect(),
                span: f(b.span),
                step: f(b.step),
                fail_on_unbridged: b.fail_on_unbridged,
            }),
        }
    }
}

#[derive(Clone, Debug)]
pub enum Value {
    Field(NodeId, Option<Rc<units::Said>>),
    Print(PrintRegion),
    Point([NodeId; 3]),
    Str(String),
    Vec(Rc<Vec<Value>>),
    Data(Data),
    Fn(Callable),
    Frame(Xf),
    Relation(Rc<RelationValue>),
}

#[derive(Debug)]
pub struct RelationValue {
    pub kind: String,
    pub zone: Option<(String, Zone)>,
    pub claims: Vec<(String, NodeId, NodeId, NodeId, Option<f64>)>,
    pub data: Vec<(String, Value)>,
    pub clauses: Vec<OwnedClause>,
}

impl RelationValue {
    pub fn fields(&self) -> Vec<NodeId> {
        let zone = self.zone.iter().flat_map(|(_, z)| std::iter::once(z.a).chain(z.b));
        let owned = self.clauses.iter().flat_map(|c| c.reads.fields.iter().chain(&c.reads.own_clock).copied());
        zone.chain(self.claims.iter().flat_map(|c| [c.1, c.2, c.3])).chain(owned).collect()
    }
}

#[derive(Clone, Debug)]
pub enum Callable {
    Builtin(String),
    User(String, Rc<FnDef>),
    Closure(Rc<Closure>),
}

#[derive(Debug)]
pub struct Closure {
    pub params: Vec<String>,
    pub rest: bool,
    pub body: Sexp,
    pub env: Vec<(String, Value)>,
    pub file: Rc<str>,
    pub scope: Scope,
    assembly: Option<Rc<str>>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Scope {
    pub file: u32,
}

impl Scope {
    pub const STD: Scope = Scope { file: 0 };
}

#[derive(Clone)]
struct Binding {
    file: u32,
    line: u32,
    value: BoundName,
}

#[derive(Clone)]
enum BoundName {
    Param(usize),
    Def(usize),
    Text { param: usize, def: usize },
    Function(Rc<FnDef>),
}

impl Binding {
    fn def(&self) -> Option<usize> {
        match self.value {
            BoundName::Def(i) | BoundName::Text { def: i, .. } => Some(i),
            _ => None,
        }
    }
}

#[derive(Default)]
struct SourceFile {
    span: Option<(f64, f64)>,
    name: Rc<str>,
    path: PathBuf,
    ns: Option<String>,
    dir: std::path::PathBuf,
    dir_canon: std::path::PathBuf,
    bindings: HashMap<String, Binding>,
    objects: HashMap<String, String>,
    ahead: HashMap<String, u32>,
    declared: HashSet<String>,
    given: Vec<ImportValue>,
    own: HashMap<String, (u32, u32)>,
    built_in_read: HashMap<String, u32>,
    member: Option<family::Member>,
    stem: Option<String>,
    members_read: bool,
}

impl SourceFile {
    fn new(name: Rc<str>, path: PathBuf, ns: Option<String>, dir: std::path::PathBuf) -> SourceFile {
        let dir_canon = if dir.as_os_str().is_empty() { Path::new(".") } else { dir.as_path() }.canonicalize().unwrap_or_else(|_| dir.clone());
        SourceFile { name, path, ns, dir, dir_canon, ..Self::default() }
    }
}

#[derive(Clone)]
struct TolEnd {
    value: f64,
    said: Option<Rc<units::Said>>,
    line: u32,
    col: u32,
}

impl TolEnd {
    fn check(&self, rule: &units::UnitRequirement, name: &str) -> Result<(), String> {
        rule.check(name, &format!("tol bound {}", self.value), self.said.as_ref().is_some_and(|s| s.explicit_when.is_none()), self.value == 0.0)
    }
}

#[derive(Clone)]
struct ImportValue {
    name: String,
    value: f64,
    text: Option<Rc<str>>,
    said: Option<Rc<units::Said>>,
    tol: Option<(f64, f64)>,
    file: Rc<str>,
    line: u32,
    col: u32,
    ends: Vec<TolEnd>,
    requirement: Option<units::UnitRequirement>,
}

impl ImportValue {
    fn error(&self, message: String, line: u32, col: u32) -> InkError {
        InkError { file: self.file.to_string(), line, col, ..InkError::msg(message) }
    }

    fn check_units(&self, rule: &units::UnitRequirement, name: &str) -> R<()> {
        rule.check(name, &format!("the import value {}", self.value), self.said.as_ref().is_some_and(|s| s.explicit_when.is_none()), self.value == 0.0)
            .map_err(|m| self.error(m, self.line, self.col))?;
        for end in &self.ends {
            end.check(rule, name).map_err(|m| self.error(m, end.line, end.col))?;
        }
        Ok(())
    }

    fn fits(&self, q: Quantity, what: &str) -> R<()> {
        let mut units = self.said.iter().map(|s| (s, self.line, self.col)).chain(self.ends.iter().filter_map(|e| Some((e.said.as_ref()?, e.line, e.col))));
        match units.find_map(|(s, line, col)| Some((s.misfit(q, what)?, line, col))) {
            Some((message, line, col)) => Err(self.error(message, line, col)),
            None => Ok(()),
        }
    }
}

#[derive(Clone, Debug)]
pub struct Data {
    root: Rc<serde_json::Value>,
    at: Rc<str>,
}

impl Data {
    pub fn new(v: serde_json::Value) -> Data {
        Data { root: Rc::new(v), at: Rc::from("") }
    }

    fn get(&self, key: &str) -> Option<Data> {
        self.value().get(key)?;
        Some(Data { root: self.root.clone(), at: Rc::from(format!("{}/{}", self.at, key.replace('~', "~0").replace('/', "~1"))) })
    }

    fn nth(&self, i: usize) -> Data {
        Data { root: self.root.clone(), at: Rc::from(format!("{}/{i}", self.at)) }
    }

    pub fn value(&self) -> &serde_json::Value {
        self.root.pointer(&self.at).expect("a place made from the document")
    }
}

fn said(v: &Value) -> Vec<&units::Said> {
    match v {
        Value::Field(_, Some(s)) => vec![s],
        Value::Vec(items) => items.iter().flat_map(said).collect(),
        _ => Vec::new(),
    }
}

impl Value {
    pub fn strings_first(list: &Value) -> Vec<String> {
        let Value::Vec(items) = list else { return Vec::new() };
        items.iter().filter_map(|item| if let Value::Vec(parts) = item { if let Some(Value::Str(s)) = parts.first() { Some(s.to_string()) } else { None } } else { None }).collect()
    }

    pub fn list(items: Vec<Value>) -> Value {
        Value::Vec(Rc::new(items))
    }

    pub fn kind(&self) -> &'static str {
        match self {
            Value::Field(..) => "field",
            Value::Print(..) => "region bounded for empty",
            Value::Point(..) => "point",
            Value::Str(_) => "string",
            Value::Vec(_) => "vec",
            Value::Data(_) => "data",
            Value::Fn(_) => "function",
            Value::Frame(_) => "frame",
            Value::Relation(_) => "relation",
        }
    }

    pub fn fields_into(&self, out: &mut Vec<NodeId>, closures: bool) {
        match self {
            Value::Field(f, _) => out.push(*f),
            Value::Print(p) => out.extend(p.nodes()),
            Value::Point(p) => out.extend(p),
            Value::Vec(items) => items.iter().for_each(|x| x.fields_into(out, closures)),
            Value::Fn(Callable::Closure(c)) if closures => c.env.iter().for_each(|(_, x)| x.fields_into(out, closures)),
            Value::Frame(xf) => out.extend(xf.r.iter().flatten().chain(&xf.t)),
            Value::Relation(r) => {
                out.extend(r.fields());
                r.data.iter().for_each(|(_, x)| x.fields_into(out, closures));
            }
            Value::Str(_) | Value::Data(_) | Value::Fn(_) => {}
        }
    }
}

#[derive(Debug)]
pub struct FnDef {
    pub params: Vec<String>,
    pub rest: bool,
    pub body: Sexp,
    pub file: Rc<str>,
    pub scope: Scope,
}

pub fn unnamed_range(name: &str) -> bool {
    name.contains(' ')
}

#[derive(Clone, Debug)]
pub struct TextParam {
    pub name: String,
    pub default: String,
    pub value: String,
    pub chars: Option<String>,
    pub len: Option<(usize, usize)>,
    pub set_at: Option<String>,
}

impl TextParam {
    pub fn refuses(&self, v: &str) -> Option<Refusal> {
        let n = v.chars().count();
        if let Some((lo, hi)) = self.len
            && !(lo..=hi).contains(&n)
        {
            return Some(Refusal::Length { n, lo, hi });
        }
        let allowed = self.chars.as_deref()?;
        let (at, c) = v.chars().enumerate().find(|(_, c)| !allowed.contains(*c))?;
        Some(Refusal::Char { at, c })
    }

    fn refused(&self, v: &str, by: &str) -> Option<String> {
        self.refuses(v).map(|r| format!("{by}: {}", r.said(self, v)))
    }
}

#[derive(Clone, Debug, PartialEq)]
pub enum Refusal {
    Length { n: usize, lo: usize, hi: usize },
    Char { at: usize, c: char },
}

impl Refusal {
    pub fn said(&self, p: &TextParam, v: &str) -> String {
        let v = serde_json::json!(v);
        match *self {
            Refusal::Length { n, lo, hi } => format!("{v} holds {n} characters; {} holds {lo} to {hi}", p.name),
            Refusal::Char { at, c } => format!(
                "{v} holds {} (character {}), which {} does not allow; it allows {}",
                serde_json::json!(c.to_string()),
                at + 1,
                p.name,
                serde_json::json!(p.chars.as_deref().unwrap_or_default())
            ),
        }
    }
}

pub struct Param {
    pub name: String,
    pub default: f64,
    pub tol: Option<(f64, f64)>,
}

impl Param {
    pub fn band(&self, value: f64) -> Option<(f64, f64)> {
        let (lo, hi) = self.tol?;
        let (a, b) = (add_rounded(value, lo, false), add_rounded(value, hi, true));
        (a.is_finite() && b.is_finite()).then_some((a, b))
    }

    pub fn outside_band(&self) -> Option<String> {
        let (v, (a, b)) = (self.default, self.band(self.default)?);
        if a <= v && v <= b {
            return None;
        }
        let num = |x: f64| (x * 1e9).round() / 1e9;
        let (a, b, mid) = (num(a), num(b), num(0.5 * a + 0.5 * b));
        let (name, half) = (&self.name, num(0.5 * (b - a)));
        Some(format!(
            "param {name} is {v} with its band {a}..{b}, which excludes {v} (a basic size with a fit's deviations): require and interfere cover the band, but the commands that work at one value (distance, mass, eval, render, mesh) measure {v}, a size no real part has, and say so (outside_band). \
             Write the value as a size in the band, e.g. (param {name} {mid} (tol -{half} {half})), or measure one with --param {name}=V"
        ))
    }
}

fn add_rounded(a: f64, b: f64, up: bool) -> f64 {
    let s = a + b;
    let bb = s - a;
    let err = (a - (s - bb)) + (b - bb);
    match (up, err) {
        (false, e) if e < 0.0 => s.next_down(),
        (true, e) if e > 0.0 => s.next_up(),
        _ => s,
    }
}

pub(crate) fn turn_sin_cos(g: &mut Graph, deg: NodeId) -> [NodeId; 2] {
    let (angle, quadrant) = match g.as_const(deg).filter(|d| d.is_finite()) {
        Some(d) => {
            let r = d % 360.0;
            let q = (r / 90.0).round();
            (g.constant(r - 90.0 * q), q.rem_euclid(4.0) as u8)
        }
        None => (deg, 0),
    };
    let [s, c] = g.turn_components(angle);
    match quadrant {
        0 => [s, c],
        1 => [c, g.neg(s)],
        2 => [g.neg(s), g.neg(c)],
        _ => [g.neg(c), s],
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Xf {
    pub r: [[NodeId; 3]; 3],
    pub t: [NodeId; 3],
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Placed {
    pub shape: NodeId,
    pub at: Xf,
}

pub struct Body {
    pub name: String,
    pub params: Vec<(String, String)>,
    pub of: Option<String>,
    pub shape: NodeId,
    pub attrs: Attrs,
    pub frames: Vec<(String, Xf)>,
    pub marks: Vec<(String, NodeId, NodeId)>,
    pub file: Rc<str>,
    pub(crate) scope: Scope,
}

impl Body {
    pub fn scope(&self) -> Scope {
        self.scope
    }
}

pub type Attrs = Rc<Vec<(String, Value)>>;

pub struct Instance {
    pub name: String,
    pub child: String,
    pub at: Xf,
    pub joint: Option<Joint>,
    pub on: Vec<String>,
    pub met: Option<String>,
    pub facts: Vec<Stated>,
}

#[derive(Clone, Debug)]
pub struct Stated {
    pub what: String,
    pub under: Vec<String>,
    pub frame: Option<String>,
    pub value: NodeId,
    pub unit: Option<&'static str>,
    pub file: Rc<str>,
    pub line: u32,
}

#[derive(Clone, Debug)]
pub struct Formula {
    pub what: String,
    pub reads: Vec<(String, usize, &'static str)>,
    pub value: NodeId,
    pub unit: Option<&'static str>,
    pub only: Option<(NodeId, String)>,
    pub file: Rc<str>,
    pub line: u32,
}

#[derive(Clone, Debug)]
pub struct Require {
    pub name: String,
    pub within: Option<String>,
    pub excluding: Vec<String>,
    pub file: Rc<str>,
    pub line: u32,
}

#[derive(Clone)]
pub struct Joint {
    pub turn: bool,
    pub axis: usize,
    pub anchor: Xf,
    pub below: Xf,
    pub motion: Xf,
    pub drive: NodeId,
    pub text: String,
    pub limits: Option<(NodeId, NodeId)>,
    pub speed_limits: Option<(NodeId, NodeId)>,
    pub clauses: Vec<OwnedClause>,
}

impl Joint {
    pub fn clause<T: std::any::Any>(&self, head: &str) -> Option<&T> {
        self.clauses.iter().find(|c| c.head == head).and_then(|c| c.kept.downcast_ref::<T>())
    }
}

pub struct Assembly {
    pub name: String,
    pub params: Vec<(String, String)>,
    pub of: Option<String>,
    pub instances: Vec<Instance>,
    coordinate_inputs: Vec<NodeId>,
    pub frames: Vec<(String, Xf)>,
    pub frame_on: Vec<(String, Vec<String>, Option<u32>)>,
    pub file: Rc<str>,
    pub relations: Vec<Relation>,
    pub clauses: Vec<OwnedClause>,
    pub mass: Option<AssemblyMass>,
    pub(crate) scope: Scope,
}

impl Assembly {
    pub fn scope(&self) -> Scope {
        self.scope
    }
}

#[derive(Clone, Debug)]
pub struct OwnedClause {
    pub package: &'static str,
    pub head: &'static str,
    pub kept: std::sync::Arc<dyn std::any::Any + Send + Sync>,
    pub reads: Reads,
    pub file: Rc<str>,
    pub scope: Scope,
    pub line: u32,
}

pub struct PlacedClause {
    pub path: String,
    pub at: Xf,
    pub clause: OwnedClause,
}

pub struct AssemblyMass {
    pub mass: NodeId,
    pub density: Option<NodeId>,
}

pub struct Relation {
    pub a: String,
    pub b: String,
    pub zone: Option<Zone>,
    pub kind: Option<Rc<Kind>>,
}

#[derive(Clone, Copy, Debug)]
pub struct Zone {
    pub a: NodeId,
    pub b: Option<NodeId>,
}

pub struct Kind {
    pub name: String,
    pub skipped: Option<String>,
    pub claims: Vec<String>,
    pub data: Vec<(String, Value)>,
    pub clauses: Vec<OwnedClause>,
    pub site: String,
}

pub struct PlacedRelation {
    pub a: String,
    pub b: String,
    pub zone: Option<NodeId>,
    pub local: Option<Zone>,
    pub kind: Option<Rc<Kind>>,
    pub at: Xf,
}

pub struct Target {
    pub path: String,
    pub def: String,
    pub file: Rc<str>,
    pub at: Xf,
    pub above: Vec<(String, String, Xf)>,
}

const INSTANCE: &str = "(instance NAME CHILD WHERE [CFRAME] [MOTION] [(limits LO HI [(accuracy x)])] [(speed-limits LO HI [(accuracy x)])] \
    [CLAUSE ...]): CHILD a body or assembly, or (CHILD ARG ...) to pass its arguments; WHERE a frame in this assembly's \
    coordinates, e.g. (at (move 0 0 5)) or (frame-of b top); CFRAME the name of a frame CHILD declares, met face to face with \
    WHERE; MOTION (turn AXIS deg) or (slide AXIS mm), AXIS x, y or z of WHERE; limits bound the motion's value, speed limits \
    its rate (deg/s or mm/s, t in seconds); (accuracy x), how far past them the claim allows, in their units; CLAUSE a package's joint clause";

struct Building {
    asm: Assembly,
    later: Vec<String>,
    passed: Option<(Rc<str>, u32, Scope)>,
    mass: Vec<(String, Value, Sexp)>,
    read: Vec<String>,
}

pub struct ArgDef {
    pub params: Vec<(String, Sexp)>,
    pub clauses: Vec<Sexp>,
    pub file: Rc<str>,
    pub scope: Scope,
}

pub use ink_kernel::ranged::Cmp;

#[derive(Clone)]
pub enum Claim {
    Empty(NodeId),
    Print(PrintRegion),
    Disjoint(NodeId, NodeId),
    Subset(NodeId, NodeId),
    Range(NodeId),
    Overlaps(NodeId, NodeId),
    Touches(NodeId, NodeId),
    Point { f: NodeId, at: [NodeId; 3], inside: bool },
    Clearance(NodeId, NodeId, f64),
    Metric { metric: FormMetric, cmp: Cmp, value: f64, excluding: Vec<&'static str> },
    Value(NodeId, Cmp, f64),
    Integral { parts: Vec<(NodeId, Vec<NodeId>)>, frames: Vec<Option<Placed>>, cmp: Cmp, bound: f64 },
    Mean { parts: Vec<(NodeId, NodeId, Vec<NodeId>)>, frames: Vec<Option<Placed>>, cmp: Cmp, bound: f64 },
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Accuracy {
    Length,
    Value,
    Exact,
}

impl Claim {
    pub fn accuracy(&self) -> Accuracy {
        match self {
            Claim::Empty(_) | Claim::Print(_) | Claim::Disjoint(..) | Claim::Subset(..) | Claim::Clearance(..) | Claim::Overlaps(..) | Claim::Touches(..) => Accuracy::Length,
            Claim::Value(..) | Claim::Integral { .. } | Claim::Mean { .. } | Claim::Metric { .. } => Accuracy::Value,
            Claim::Point { .. } | Claim::Range(_) => Accuracy::Exact,
        }
    }

    pub fn accuracy_is_length(&self) -> bool {
        self.accuracy() == Accuracy::Length
    }

    pub fn fields(&self) -> Vec<NodeId> {
        match self {
            Claim::Empty(f) | Claim::Range(f) | Claim::Value(f, ..) => vec![*f],
            Claim::Print(p) => p.nodes(),
            Claim::Clearance(p, q, _) | Claim::Disjoint(p, q) | Claim::Subset(p, q) | Claim::Overlaps(p, q) | Claim::Touches(p, q) => vec![*p, *q],
            Claim::Point { f, at, .. } => std::iter::once(*f).chain(at.iter().copied()).collect(),
            Claim::Integral { parts, frames, .. } => parts.iter().flat_map(|(s, gs)| std::iter::once(*s).chain(gs.iter().copied())).chain(placed_fields(frames)).collect(),
            Claim::Mean { parts, frames, .. } => parts.iter().flat_map(|(s, w, hs)| [*s, *w].into_iter().chain(hs.iter().copied())).chain(placed_fields(frames)).collect(),
            Claim::Metric { metric, .. } => metric.shape.into_iter().collect(),
        }
    }
}

fn placed_fields(frames: &[Option<Placed>]) -> impl Iterator<Item = NodeId> + '_ {
    frames.iter().flatten().flat_map(|f| std::iter::once(f.shape).chain(f.at.r.into_iter().flatten()).chain(f.at.t))
}

pub struct AssertDef {
    pub name: String,
    pub claim: Claim,
    pub text: String,
    pub bound: Option<NodeId>,
    pub res: Option<f64>,
    pub accuracy: Option<f64>,
    pub quantity: Option<Quantity>,
    pub file: Rc<str>,
    pub scope: Scope,
    pub line: u32,
    pub terms: Vec<(String, NodeId)>,
    pub fixed: Vec<usize>,
}

pub struct Item {
    pub label: String,
    pub shape: NodeId,
    pub attrs: Attrs,
    pub instance: Option<(String, Xf)>,
    pub links: Vec<Link>,
}

/// ```
/// fn placed(at: ink_lang::Xf) -> ink_lang::Link {
///     ink_lang::Link { path: "root/part".into(), at, joint: None, on: Vec::new() }
/// }
/// fn path(l: ink_lang::Link) -> String {
///     let ink_lang::Link { path, at: _, joint: _, on: _ } = l;
///     path
/// }
/// let _ = (placed, path);
/// ```
#[derive(Clone)]
pub struct Link {
    pub path: String,
    pub at: Xf,
    pub joint: Option<Joint>,
    pub on: Vec<String>,
}

pub struct Doc {
    pub solved: HashMap<u128, std::sync::Arc<dyn std::any::Any + Send + Sync>>,
    pub registry: &'static Registry,
    pub g: Graph,
    params_of: std::sync::Mutex<HashMap<Vec<NodeId>, Vec<usize>>>,
    pub params: Vec<Param>,
    pub texts: Vec<TextParam>,
    pub refused: Vec<(TextParam, String, Refusal)>,
    pub cases: Vec<(String, Vec<Given>)>,
    fonts: font::Fonts,
    pub defs: Vec<(String, Value)>,
    pub fns: HashMap<String, Rc<FnDef>>,
    pub bodies: Vec<Body>,
    pub assemblies: Vec<Assembly>,
    pub arg_defs: HashMap<String, Rc<ArgDef>>,
    built: HashMap<(String, String, Option<Scope>), String>,
    args: Env,
    pub asserts: Vec<AssertDef>,
    pub requires: Vec<Require>,
    claim_declarations: HashMap<String, String>,
    pub ext: Vec<ExtForm>,
    pub solves: Vec<Solve>,
    pub published: Vec<(usize, String)>,
    wanted: HashSet<usize>,
    provided: std::cell::RefCell<HashMap<usize, ext::Provided>>,
    follow: std::cell::RefCell<Option<std::sync::Arc<follow::Follow>>>,
    pub t_span: Option<(f64, f64)>,
    pub placed: HashMap<NodeId, Placed>,
    pub placed_labels: HashMap<NodeId, String>,
    imported: HashMap<(PathBuf, Option<String>), (usize, String)>,
    std_imported: bool,
    pub set_at: HashMap<usize, (f64, String)>,
    parsed: HashMap<String, std::sync::Arc<[Sexp]>>,
    json: HashMap<std::path::PathBuf, Data>,
    json_by_loc: HashMap<std::path::PathBuf, Data>,
    sources_read: Vec<u128>,
    files_read: Vec<(std::path::PathBuf, Option<u128>)>,
    pub solved_params: HashSet<usize>,
    found_from: Vec<(std::sync::Arc<crate::grid::Source>, Vec<std::sync::Arc<crate::grid::Source>>)>,
    pub ranged: Vec<(usize, (f64, f64))>,
    pub allowances: Vec<(usize, f64)>,
    allowance_next: HashMap<String, usize>,
    typical_seen: std::cell::Cell<(usize, bool)>,
    pub value_bounds: HashMap<(NodeId, u64), NodeId>,
    param_exact: HashMap<usize, Vec<(u64, ink_core::exact::Ratio)>>,
    held: HashMap<(usize, Var), String>,
    rated: Vec<(usize, NodeId, NodeId, NodeId, bool)>,
    unsolved: Option<InkError>,
    unsolved_t: Vec<(usize, InkError)>,
    pub conditions: Vec<Condition>,
    magnitudes: Vec<magnitude::Guard>,
    claim_materials: bool,
    bound: Option<NodeId>,
    pub load_warnings: Vec<String>,
    dropped_limits: HashMap<String, Vec<(String, UncheckedClaim)>>,
    param_said: HashMap<usize, Rc<units::Said>>,
    param_requirements: HashMap<String, units::UnitRequirement>,
    pub checks: Vec<check::Check>,
    checks_seen: HashSet<(u8, Vec<NodeId>)>,
    calls: Vec<(String, Rc<str>, u32)>,
    placed_fields: HashMap<(NodeId, Xf), NodeId>,
    warped: Vec<(NodeId, NodeId)>,
    pub(crate) warps: HashMap<NodeId, (NodeId, [NodeId; 3])>,
    xyz_read: HashMap<NodeId, [bool; 3]>,
    integrand_of: Option<(String, Result<Attrs, &'static str>)>,
    file: Rc<str>,
    scope: Scope,
    files: Vec<SourceFile>,
    running: Vec<u32>,
    origin: HashMap<String, (u32, u32)>,
    depth: usize,
    inputs: Vec<usize>,
    import_depth: usize,
    overrides: Vec<(String, Given)>,
    baked: std::cell::RefCell<HashSet<usize>>,
    materialized: std::cell::RefCell<HashMap<usize, String>>,
    covered: Vec<(usize, (f64, f64), String)>,
    load_t: Vec<((f64, f64), String)>,
    undefined_at_load: std::cell::RefCell<Vec<&'static str>>,
    shape_of: HashMap<(Scope, String), NodeId>,
    form_at: String,
    pub(crate) wild_written: Option<(f64, String)>,
    form_name: String,
    building: Option<Building>,
    local_assembly: Option<Rc<str>>,
    own_frame: bool,
    source: Option<Origin>,
    coordinates_of: Option<String>,
    states: bool,
    pub state_t: Option<usize>,
    pub coords: Vec<Coord>,
    pub coordinate_params: Vec<(NodeId, usize)>,
    member: Option<family::Member>,
}

#[derive(Clone)]
struct Origin {
    src: String,
    name: String,
    path: std::path::PathBuf,
    base: std::path::PathBuf,
    member: Option<family::Member>,
    import_dirs: Vec<std::path::PathBuf>,
    polygons: std::sync::Arc<profile::Solved>,
}

#[derive(Clone)]
pub struct Reload {
    registry: &'static Registry,
    origin: Origin,
    pub overrides: Vec<(String, Given)>,
}

impl Reload {
    pub fn with_coordinates(&self, target: &str) -> R<Doc> {
        Doc::load_origin(self.registry, self.origin.clone(), &self.overrides, Some((target.to_string(), false)), false).map_err(|(e, _)| e)
    }

    pub fn with_states(&self, target: &str) -> R<Doc> {
        Doc::load_origin(self.registry, self.origin.clone(), &self.overrides, Some((target.to_string(), true)), false).map_err(|(e, _)| e)
    }
}

#[derive(Clone, Debug)]
pub struct Coord {
    pub name: String,
    pub param: usize,
    pub value: NodeId,
    pub jet: Option<(usize, usize)>,
    pub passed: NodeId,
}

type Env = Vec<(String, Value)>;
type R<T> = Result<T, InkError>;

#[derive(Clone, Debug)]
pub struct Condition {
    pub len2: NodeId,
    pub what: String,
    pub site: String,
    pub at: InkError,
}

#[cfg(test)]
mod tests;

include!(concat!(env!("OUT_DIR"), "/code.rs"));
