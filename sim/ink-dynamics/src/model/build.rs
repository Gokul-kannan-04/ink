use super::bodies::{path_numbers, strip, weigh};
use super::couplings::belt_pieces;
use super::kinematics::{nums, partials, placement, xf_entries};
use super::sampling::Tracker;
use super::spin::{about_axis, known_round, own_round, round_part, spin, spun, turning};
use super::{
    Actuator, Applied, Balancing, Body, Coordinate, Coupled, End, FLOAT, Group, Input, M3, MadeRound, Model, NO_MASS, Num, ROUNDING, Reaction, Rides, Sets, Speed, SpinCentre,
    States, Turn, V3, mv,
};
use ink_carried::Carried;
use ink_core::graph::{Graph, Node, NodeId, Var};
use ink_core::v3::{dot, norm};
use ink_lang::view::ModelView;
use ink_lang::{Doc, InkError, Value};
use std::cell::RefCell;
use std::collections::{HashMap, HashSet};
use std::sync::{Arc, Mutex};

fn path_placement(v: &mut ModelView, items: &[ink_lang::Item], path: &str) -> Option<ink_lang::Xf> {
    let (it, i) = items.iter().find_map(|it| Some((it, it.links.iter().position(|l| l.path == path)?)))?;
    let mut x = v.doc.identity();
    for l in &it.links[..=i] {
        x = v.doc.compose(&l.at, &x);
    }
    Some(x)
}

pub(super) fn path_frame(v: &mut ModelView, items: &[ink_lang::Item], target: &str, path: &str) -> Option<[NodeId; 12]> {
    if path == target {
        let id = v.doc.identity();
        return Some(xf_entries(&id));
    }
    let (it, i) = items.iter().find_map(|it| Some((it, it.links.iter().position(|l| l.path == path)?)))?;
    let mut above = v.doc.identity();
    for l in &it.links[..i] {
        above = v.doc.compose(&l.at, &above);
    }
    let l = &it.links[i];
    let own = match &l.joint {
        Some(j) => {
            let back = v.doc.inverse(&j.below);
            v.doc.compose(&back, &l.at)
        }
        None => l.at,
    };
    let x = v.doc.compose(&own, &above);
    Some(xf_entries(&x))
}

pub(crate) fn joint_axis(v: &mut ModelView, items: &[ink_lang::Item], target: &str, path: &str) -> Option<(bool, V3, V3)> {
    let joint = items.iter().flat_map(|it| &it.links).find(|l| l.path == path)?.joint.as_ref()?;
    let (turn, axis) = (joint.turn, joint.axis);
    let frame = path_frame(v, items, target, path)?.map(|n| v.doc.scalar(n, &v.ctx));
    Some((turn, [frame[9], frame[10], frame[11]], [frame[axis], frame[3 + axis], frame[6 + axis]]))
}

pub fn riding(doc: &mut ink_lang::Doc, target: &str, path: &str) -> Option<String> {
    let items = doc.items(target).ok()?;
    rides(&items, path, target).0.map(|(joint, _)| joint)
}

pub(super) fn rides(items: &[ink_lang::Item], path: &str, target: &str) -> (Option<(String, NodeId)>, HashSet<String>) {
    let links: HashMap<&str, &ink_lang::Link> = items.iter().flat_map(|it| &it.links).map(|l| (l.path.as_str(), l)).collect();
    let (mut drive, mut supports, mut todo) = (None, HashSet::new(), vec![path.to_string()]);
    while let Some(q) = todo.pop() {
        if q == target || !supports.insert(q.clone()) {
            continue;
        }
        let Some(l) = links.get(q.as_str()) else { continue };
        if drive.is_none() {
            drive = l.joint.as_ref().map(|j| (q.clone(), j.drive));
        }
        let parent = q.rsplit_once('/').map_or(String::new(), |x| x.0.to_string());
        todo.push(parent.clone());
        todo.extend(l.on.iter().map(|o| format!("{parent}/{o}")));
    }
    supports.remove(path);
    (drive, supports)
}

pub(crate) fn carried(items: &[ink_lang::Item], paths: &[String]) -> (Vec<HashSet<String>>, Vec<Vec<String>>) {
    let mut links: Vec<(&str, &[String])> = Vec::new();
    let mut seen = HashSet::new();
    for l in items.iter().flat_map(|it| &it.links) {
        if seen.insert(l.path.as_str()) {
            links.push((&l.path, &l.on));
        }
    }
    paths
        .iter()
        .map(|p| {
            let below = format!("{p}/");
            let mut set: HashSet<String> =
                items.iter().map(|it| it.label.as_str()).chain(links.iter().map(|l| l.0)).filter(|q| *q == p || q.starts_with(&below)).map(String::from).collect();
            loop {
                let before = set.len();
                for &(q, on) in &links {
                    let parent = q.rsplit_once('/').map_or("", |x| x.0);
                    if !set.contains(q) && (set.contains(parent) || (!on.is_empty() && on.iter().all(|o| set.contains(&format!("{parent}/{o}"))))) {
                        set.insert(q.to_string());
                    }
                }
                if set.len() == before {
                    break;
                }
            }
            for it in items {
                if !set.contains(&it.label) && it.links.iter().any(|l| set.contains(&l.path)) {
                    set.insert(it.label.clone());
                }
            }
            let partly = items
                .iter()
                .filter(|it| {
                    !set.contains(&it.label)
                        && it.links.iter().any(|l| {
                            let parent = l.path.rsplit_once('/').map_or("", |x| x.0);
                            l.on.iter().any(|o| set.contains(&format!("{parent}/{o}")))
                        })
                })
                .map(|it| it.label.clone())
                .collect();
            (set, partly)
        })
        .unzip()
}

fn reads_t_besides(d: &Doc, n: NodeId, through: &HashSet<NodeId>) -> bool {
    let mut seen = HashSet::new();
    let mut todo = vec![n];
    while let Some(x) = todo.pop() {
        if through.contains(&x) || !seen.insert(x) {
            continue;
        }
        match d.g.nodes[x as usize] {
            Node::Var(Var::T) => return true,
            Node::Var(Var::Param(k)) => {
                if let Some(s) = d.solves.iter().find(|s| s.owns.contains(&(k as usize))) {
                    todo.extend(d.form_motion_inputs(&d.ext[s.ext]));
                }
            }
            node => {
                let (ch, k) = node.children();
                todo.extend(&ch[..k]);
            }
        }
    }
    false
}

fn published_reach(v: &ModelView, rho: NodeId) -> Option<f64> {
    let Node::Var(Var::Param(k)) = v.doc.g.nodes[rho as usize] else { return None };
    if !v.doc.published.iter().any(|p| p.0 == k as usize) {
        return None;
    }
    let value = v.ctx.params[k as usize];
    Some(match v.doc.provided_bounds(rho, &v.ctx) {
        Some(b) if value > 0.0 && b.lo.is_finite() && b.hi.is_finite() => (value - b.lo).max(b.hi - value) / value,
        _ => f64::INFINITY,
    })
}

fn own_published_mass(v: &ModelView, it: &ink_lang::Item, attrs: &[(String, Value)], rho: NodeId) -> Option<f64> {
    let d = &v.doc;
    let Node::Var(Var::Param(k)) = d.g.nodes[rho as usize] else { return None };
    let (name, _) = it.instance.as_ref()?;
    let mass = attrs.iter().find_map(|(a, x)| match x {
        Value::Field(f, _) if a == "mass" => Some(*f),
        _ => None,
    })?;
    if d.body(name)?.shape != it.shape || d.params[k as usize].name != format!("{name}.mass-density") || d.g.depends_on(mass, |x| x == Var::T) {
        return None;
    }
    let given: Vec<(usize, f64)> = match attrs.iter().find(|(a, _)| a == "mass-params") {
        None => Vec::new(),
        Some((_, Value::Data(g))) => {
            let pairs = g.value().as_object()?.iter().map(|(n, x)| Some((d.params.iter().position(|p| p.name == *n).or_else(|| d.param_index(n))?, x.as_f64()?)));
            pairs.collect::<Option<_>>()?
        }
        Some(_) => return None,
    };
    let follows = d.params_read(&[mass]);
    let ranged = |p: usize| v.ctx.p_spans.get(p as u32).is_some();
    if follows.iter().any(|&p| ranged(p)) {
        return None;
    }
    for p in d.params_read(&[it.shape]).into_iter().filter(|p| !follows.contains(p) && !d.solves.iter().any(|s| s.owns.contains(p))) {
        let published = given.iter().rev().find(|g| g.0 == p).map_or(d.params[p].default, |g| g.1);
        if v.ctx.params[p] != published || ranged(p) {
            return None;
        }
    }
    let m = d.scalar(mass, &v.ctx);
    (m.is_finite() && m > 0.0).then_some(m)
}

fn depends_param(d: &Doc, n: NodeId, param: usize) -> bool {
    let e = Var::Param(param as u32);
    d.g.depends_on(n, |x| x == e) || d.solves_read(&[n]).iter().any(|&i| d.solves[i].reads.contains(&param))
}

// Rejects stationary points (`100 + e^2` at e = 0), kinks and Ink's domain clamps (sqrt/ln/div/abs/pow
// evaluate to 0 off-domain), and atan2's branch cut on the negative x-axis.
fn carried_length_invariant(v: &mut ModelView, len: NodeId, param: usize, driven_params: &[u32]) -> bool {
    use ink_core::eval::{Ctx, eval_interval_scope};
    use ink_core::graph::{BinOp, UnOp};
    use ink_core::interval::I;
    use ink_core::tape::Tape;

    if !depends_param(&v.doc, len, param) {
        return true;
    }
    if !v.doc.solves_read(&[len]).is_empty() {
        return false;
    }
    let e = Var::Param(param as u32);
    let Some(&e0) = v.ctx.params.get(param) else { return false };
    if !e0.is_finite() {
        return false;
    }
    let reach = v.doc.g.reachable(&[len]);
    let mut dep: HashMap<NodeId, bool> = HashMap::with_capacity(reach.len());
    let mut positive: Vec<NodeId> = Vec::new();
    let mut nonzero: Vec<NodeId> = Vec::new();
    let mut atan2_args: Vec<(NodeId, NodeId)> = Vec::new();
    for &id in &reach {
        let node = v.doc.g.nodes[id as usize];
        let d = match node {
            Node::Var(var) => var == e,
            _ => {
                let (ch, k) = node.children();
                ch[..k].iter().any(|c| dep.get(c).copied().unwrap_or(false))
            }
        };
        dep.insert(id, d);
        if !d {
            continue;
        }
        match node {
            Node::Select(..)
            | Node::Bin(BinOp::Min | BinOp::Max | BinOp::Emax, _, _)
            | Node::Un(UnOp::Floor, _)
            | Node::Grid(..)
            | Node::Read(..)
            | Node::Within(..)
            | Node::CornerReach(..) => return false,
            Node::Un(UnOp::Abs, a) => nonzero.push(a),
            Node::Un(UnOp::Sqrt | UnOp::Ln, a) => positive.push(a),
            Node::Bin(BinOp::Div, _, b) if dep.get(&b).copied().unwrap_or(false) => nonzero.push(b),
            Node::Bin(BinOp::Atan2, y, x) => atan2_args.push((y, x)),
            Node::Bin(BinOp::Pow, a, b) => {
                let nonneg_int = !dep.get(&b).copied().unwrap_or(false) && v.doc.g.as_const(b).is_some_and(|p| p >= 0.0 && p.fract() == 0.0);
                if !nonneg_int {
                    positive.push(a);
                }
            }
            _ => {}
        }
    }
    let h = 1e-3 * (1.0 + e0.abs());
    let mut base = v.ctx.clone();
    if let Some((t0, t1)) = v.doc.t_span {
        if !base.t.is_finite() {
            return false;
        }
        let (lo, hi) = match base.t_span {
            Some((a, b)) => (a.min(t0).min(base.t), b.max(t1).max(base.t)),
            None => (t0.min(base.t), t1.max(base.t)),
        };
        if !(lo.is_finite() && hi.is_finite() && lo <= hi) {
            return false;
        }
        base.t_span = Some((lo, hi));
        base.t = 0.5 * (lo + hi);
    } else if base.t_span.is_none_or(|(a, b)| a == b) && v.doc.g.depends_on(len, |x| x == Var::T) {
        if !base.t.is_finite() {
            return false;
        }
        let ht = 1e-3 * (1.0 + base.t.abs());
        base.t_span = Some((base.t - ht, base.t + ht));
    }
    for &(k, span) in &v.doc.ranged {
        if k != param && base.p_spans.get(k as u32).is_none() && v.doc.g.depends_on(len, |x| x == Var::Param(k as u32)) {
            if !(span.0.is_finite() && span.1.is_finite()) {
                return false;
            }
            base = base.with_band(k as u32, span);
        }
    }
    for (k, p) in v.doc.params.iter().enumerate() {
        if k != param && p.tol.is_some() && base.p_spans.get(k as u32).is_none() && v.doc.g.depends_on(len, |x| x == Var::Param(k as u32)) {
            let Some(&val) = base.params.get(k) else { return false };
            let Some(span) = p.band(val) else { return false };
            base = base.with_band(k as u32, span);
        }
    }
    for &(k, allow) in &v.doc.allowances {
        if k != param && allow > 0.0 && base.p_spans.get(k as u32).is_none() && v.doc.g.depends_on(len, |x| x == Var::Param(k as u32)) {
            if !allow.is_finite() {
                return false;
            }
            base = base.with_band(k as u32, (-allow, allow));
        }
    }
    for &dp in driven_params {
        if dp as usize != param && base.p_spans.get(dp).is_none() && v.doc.g.depends_on(len, |x| x == Var::Param(dp)) {
            let Some(&d0) = base.params.get(dp as usize) else { return false };
            if !d0.is_finite() {
                return false;
            }
            let hd = 1e-3 * (1.0 + d0.abs());
            base = base.with_band(dp, (d0 - hd, d0 + hd));
        }
    }
    let band = base.with_band(param as u32, (e0 - h, e0 + h));
    let iv_of = |g: &Graph, n: NodeId, ctx: &Ctx| eval_interval_scope(&Tape::new(g, n), ctx, [I::point(0.0); 3], None);
    let finite = |iv: I| iv.lo.is_finite() && iv.hi.is_finite();
    let len_iv = iv_of(&v.doc.g, len, &band);
    if !finite(len_iv) {
        return false;
    }
    if positive.iter().any(|&a| {
        let iv = iv_of(&v.doc.g, a, &band);
        !(finite(iv) && iv.lo > 0.0)
    }) {
        return false;
    }
    if nonzero.iter().any(|&a| {
        let iv = iv_of(&v.doc.g, a, &band);
        !(finite(iv) && (iv.lo > 0.0 || iv.hi < 0.0))
    }) {
        return false;
    }
    if atan2_args.iter().any(|&(y, x)| {
        let (iy, ix) = (iv_of(&v.doc.g, y, &band), iv_of(&v.doc.g, x, &band));
        !(finite(iy) && finite(ix)) || (ix.lo <= 0.0 && iy.lo <= 0.0 && iy.hi >= 0.0)
    }) {
        return false;
    }
    let dl = v.doc.g.diff(len, e);
    if v.doc.g.constant_value(dl) == Some(0.0) {
        return true;
    }
    let d2l = v.doc.g.diff(dl, e);
    let tape_dl = Tape::new(&v.doc.g, dl);
    let tape_d2l = Tape::new(&v.doc.g, d2l);
    let len_scale = 1.0 + len_iv.lo.abs().max(len_iv.hi.abs());
    let tol_d1 = ROUNDING * len_scale;
    let tol_d2 = 1e-6 * len_scale;
    let tight_zero = |iv: I, tol: f64| finite(iv) && iv.lo <= 0.0 && iv.hi >= 0.0 && iv.lo.abs().max(iv.hi.abs()) <= tol;
    let check_zero = |ctx: &Ctx| -> bool {
        let d1 = eval_interval_scope(&tape_dl, ctx, [I::point(0.0); 3], None);
        if !tight_zero(d1, tol_d1) {
            return false;
        }
        let d2 = eval_interval_scope(&tape_d2l, ctx, [I::point(0.0); 3], None);
        tight_zero(d2, tol_d2)
    };
    // Also at asymmetric points, so tiny higher-order terms cannot slip through the band's enclosure.
    if !check_zero(&band) {
        return false;
    }
    for &off in &[0.0, 0.37 * h, -0.73 * h, h, -h] {
        let e_pt = e0 + off;
        let pt = base.with_band(param as u32, (e_pt, e_pt));
        if !check_zero(&pt) {
            return false;
        }
    }
    true
}

fn left_out(label: &str, mass: Option<f64>) -> String {
    match mass {
        Some(m) => format!("{label} ({m:.4} g)"),
        None => format!("{label} (no mass)"),
    }
}

impl Model {
    pub fn compile(v: &mut ModelView, target: &str, gravity: [f64; 3], wanted: &[String], claimed: bool) -> Result<Model, InkError> {
        Model::compile_in(v, target, gravity, wanted, claimed, false, false, |_, _, _| ()).map(|(model, ())| model)
    }

    pub fn compile_kinematic(v: &mut ModelView, target: &str, gravity: [f64; 3], wanted: &[String]) -> Result<Model, InkError> {
        Self::compile_partial(v, target, gravity, wanted, false)
    }

    pub fn compile_partial(v: &mut ModelView, target: &str, gravity: [f64; 3], wanted: &[String], claimed: bool) -> Result<Model, InkError> {
        Model::compile_in(v, target, gravity, wanted, claimed, false, true, |_, _, _| ()).map(|(model, ())| model)
    }

    pub(super) fn compile_in<T>(
        v: &mut ModelView,
        target: &str,
        gravity: [f64; 3],
        wanted: &[String],
        claimed: bool,
        sprung: bool,
        kinematic: bool,
        joint_derivatives: impl FnOnce(&mut ModelView, &[u32], Vec<(String, ink_lang::Joint)>) -> T,
    ) -> Result<(Model, T), InkError> {
        let items = v.doc.items(target).map_err(InkError::msg)?;
        let coords = v.doc.coords.clone();
        let mut joints: Vec<(String, ink_lang::Joint)> = Vec::new();
        for l in items.iter().flat_map(|it| &it.links) {
            if let Some(j) = &l.joint
                && !joints.iter().any(|(p, _)| *p == l.path)
            {
                joints.push((l.path.clone(), j.clone()));
            }
        }
        let timed: Vec<u32> = (0..v.doc.solves.len()).filter(|&i| v.doc.solves[i].on_t).flat_map(|i| v.doc.solves[i].owns.iter().map(|&k| k as u32)).collect();
        let driven_params: Vec<u32> = coords
            .iter()
            .filter(|c| {
                let e = Var::Param(c.param as u32);
                joints.iter().any(|(_, j)| v.doc.g.depends_on(j.drive, |x| x == e))
            })
            .map(|c| c.param as u32)
            .collect();
        let is_carried_pose = |v: &mut ModelView, it: &ink_lang::Item, param: usize| -> bool {
            let carried = it.instance.as_ref().and_then(|(name, _)| v.doc.body(name)).and_then(|b| Carried::in_attrs(&v.doc.g, &b.attrs).ok().flatten());
            let Some(car) = carried else { return false };
            if depends_param(&v.doc, car.profile, param) || !path_numbers(&car).iter().any(|&n| depends_param(&v.doc, n, param)) {
                return false;
            }
            carried_length_invariant(v, car.length, param, &driven_params)
        };
        let mut used: Vec<(&ink_lang::Coord, bool)> = Vec::new();
        for c in &coords {
            if !driven_params.contains(&(c.param as u32)) {
                continue;
            }
            let moving = v.doc.g.depends_on(c.value, |x| x == Var::T || matches!(x, Var::Param(k) if timed.contains(&k)));
            if moving || !items.iter().any(|it| depends_param(&v.doc, it.shape, c.param) && !is_carried_pose(v, it, c.param)) {
                used.push((c, moving));
            }
        }
        let eps: Vec<u32> = used.iter().map(|(c, _)| c.param as u32).collect();
        let along_nodes = RefCell::new(HashMap::new());
        let along_of = |d: &Doc, n: NodeId| -> Vec<usize> {
            along_nodes
                .borrow_mut()
                .entry(n)
                .or_insert_with(|| {
                    let solves = d.solves_read(&[n]);
                    (0..eps.len())
                        .filter(|&k| d.g.depends_on(n, |x| x == Var::Param(eps[k])) || solves.iter().any(|&i| d.solves[i].reads.contains(&(eps[k] as usize))))
                        .collect::<Vec<_>>()
                })
                .clone()
        };
        let along_all = |d: &Doc, ns: &[NodeId]| -> Vec<usize> {
            let mut along: Vec<usize> = ns.iter().flat_map(|&e| along_of(d, e)).collect();
            along.sort_unstable();
            along.dedup();
            along
        };
        let through: Vec<usize> = (0..v.doc.solves.len())
            .filter(|&i| v.doc.solves[i].on_t || v.doc.solves_under(&v.doc.solves[i].owns).iter().any(|&j| v.doc.solves[j].reads.iter().any(|k| eps.contains(&(*k as u32)))))
            .collect();
        let solved: Vec<u32> = through.iter().flat_map(|&i| v.doc.solves[i].owns.iter().map(|&k| k as u32)).collect();
        let changes_nodes = RefCell::new(HashMap::new());
        let changes = |g: &Graph, n: NodeId| {
            *changes_nodes.borrow_mut().entry(n).or_insert_with(|| g.depends_on(n, |x| x == Var::T || matches!(x, Var::Param(k) if solved.contains(&k) || eps.contains(&k))))
        };
        let commands: Vec<(String, NodeId)> = v.doc.forms::<crate::Command>().filter(|c| c.run).map(|c| (c.path.clone(), c.effort)).collect();
        let mut simulated = Vec::new();
        for s in v.doc.forms::<crate::Simulated>().filter(|_| target == "root") {
            let Some(k) = used.iter().position(|(c, _)| c.value == s.field) else {
                return Err(InkError {
                    hint: Some("pass it as an argument of an instance the target places, itself, read by a joint's drive: (instance arm (arm (simulate 30)))".into()),
                    ..InkError::msg(format!("(simulate ...) at line {} is no coordinate's motion: it is the motion of the argument it is passed as", s.line))
                });
            };
            simulated.push((k, s.owns));
        }
        let d = &mut v.doc;
        let passed: HashSet<NodeId> = used.iter().map(|(c, _)| c.passed).collect();
        let mut coupling = Sets((0..used.len()).collect());
        let mut actuators = Vec::new();
        let mut shaped: Vec<(usize, Vec<u32>)> = Vec::new();
        for (path, j, lim) in joints.iter().filter_map(|(p, j)| Some((p, j, crate::joint::effort(j)?))) {
            let along: Vec<NodeId> = eps.iter().map(|&k| d.derivative(j.drive, Var::Param(k))).collect();
            let reads = along_of(d, j.drive);
            let moved: Vec<usize> = (0..along.len()).filter(|&k| d.g.constant_value(along[k]) != Some(0.0) && reads.contains(&k)).collect();
            let sizes: Vec<u32> = coords.iter().map(|c| c.param as u32).filter(|k| !eps.contains(k) && d.g.depends_on(j.drive, |x| x == Var::Param(*k))).collect();
            if moved.is_empty() && !sizes.is_empty() {
                shaped.push((actuators.len(), sizes));
            } else if moved.is_empty() {
                return Err(InkError {
                    hint: Some(format!(
                        "pass the motion as an argument of an assembly the target places, read by the joint's drive: (assembly (arm (angle 0)) ... (turn z angle) (effort-limits ...)) and (instance a (arm {})) in {target}",
                        j.text
                    )),
                    ..InkError::msg(format!("actuator {path}: its drive, {}, reads no coordinate (an argument {target}'s instances pass), so no effort is along it", j.text))
                });
            }
            coupling.join(&moved);
            let rate = d.derivative(j.drive, Var::T);
            let num = |n| Num::of(&d.g, n);
            let source = format!("{}:{}", lim.file, lim.line);
            let command = commands.iter().find(|c| c.0 == *path).map(|c| num(c.1));
            let lo = num(lim.lo);
            // One field is one Num: model/bounded.rs reads equal limits as a fixed effort.
            let hi = if lim.hi == lim.lo { lo.clone() } else { num(lim.hi) };
            actuators.push(Actuator {
                path: path.clone(),
                turn: j.turn,
                along: along.iter().map(|&a| num(a)).collect(),
                rate: num(rate),
                lo,
                hi,
                coupled: moved,
                leaves_out: Vec::new(),
                source,
                command,
            });
        }
        let relations: Vec<crate::coupling::Related> =
            crate::coupling::related(d, target).into_iter().filter(|r| r.couple.as_ref().is_some_and(|c| !(sprung && c.lines.iter().any(|l| l.stiffness.is_some())))).collect();
        let passive: Vec<String> = joints.iter().filter(|(_, j)| crate::joint::effort(j).is_none()).map(|(p, _)| p.clone()).collect();
        let (passive_sets, _) = carried(&items, &passive);
        let reaches = |set: &HashSet<String>, r: &crate::coupling::Related| set.contains(&r.a) != set.contains(&r.b);
        let mut all: Vec<String> = wanted.to_vec();
        let mut balancing: Vec<(String, bool, usize)> = Vec::new();
        for (p, set) in passive.iter().zip(&passive_sets) {
            if relations.iter().any(|r| reaches(set, r)) {
                let j = &joints.iter().find(|(q, _)| q == p).unwrap().1;
                balancing.push((p.clone(), j.turn, j.axis));
                if !all.contains(p) {
                    all.push(p.clone());
                }
            }
        }
        let linked: Vec<crate::coupling::Related> = crate::coupling::related(d, target).into_iter().filter(|r| r.couple.is_some()).collect();
        let mut unlinked: Vec<(String, Vec<String>)> = Vec::new();
        for (p, set) in passive.iter().zip(&passive_sets) {
            let j = &joints.iter().find(|(q, _)| q == p).unwrap().1;
            let direct: Vec<usize> = (0..eps.len())
                .filter(|&k| {
                    let along = d.derivative(j.drive, Var::Param(eps[k]));
                    d.g.depends_on(j.drive, |x| x == Var::Param(eps[k])) && d.g.constant_value(along) != Some(0.0)
                })
                .collect();
            let by: Vec<String> = actuators.iter().filter(|a| a.coupled.iter().any(|k| direct.contains(k))).map(|a| a.path.clone()).collect();
            if !by.is_empty() && !linked.iter().any(|r| reaches(set, r)) {
                unlinked.push((p.clone(), by));
            }
        }
        let wanted: &[String] = &all;
        let mut read: Vec<NodeId> =
            used.iter().map(|(c, _)| c.value).chain(joints.iter().filter_map(|(_, j)| crate::joint::effort(j).map(|e| [j.drive, e.lo, e.hi])).flatten()).collect();
        read.extend(commands.iter().map(|c| c.1));
        let mut read_carried: Vec<NodeId> = Vec::new();
        let mut model = Model {
            gravity,
            coords: used
                .iter()
                .map(|&(c, moves)| {
                    let dq = d.derivative(c.value, Var::T);
                    let ddq = d.derivative(dq, Var::T);
                    let dddq = d.derivative(ddq, Var::T);
                    let d4q = d.derivative(dddq, Var::T);
                    Coordinate {
                        name: c.name.clone(),
                        q: Num::timed(d, c.value),
                        dq: Num::timed(d, dq),
                        ddq: Num::timed(d, ddq),
                        dddq: Num::timed(d, dddq),
                        d4q: Num::timed(d, d4q),
                        moves,
                    }
                })
                .collect(),
            actuators,
            bodies: Vec::new(),
            strips: Vec::new(),
            loads: Vec::new(),
            reactions: Vec::new(),
            couplings: Vec::new(),
            balances: Vec::new(),
            unseparated: Vec::new(),
            trains: Vec::new(),
            tracked: Vec::new(),
            groups: Vec::new(),
            reads: Vec::new(),
            reads_carried: Vec::new(),
            span: None,
            params: Vec::new(),
            driven_by_nothing: Vec::new(),
            held_by_nothing: Vec::new(),
            unlinked,
            made_round: Vec::new(),
            spin_centres: Vec::new(),
            deforming: Vec::new(),
            carried: Vec::new(),
            measured: 0,
            published: 0,
            spin_inertia: Vec::new(),
            res: (f64::INFINITY, 0.0),
            unsettled: Vec::new(),
            unsettled_carried: Vec::new(),
            massless: Vec::new(),
            sets: Vec::new(),
            solves: Vec::new(),
            follow: None,
            states: d.state_t.map(|t0| States { of: used.iter().map(|(c, _)| (c.param, c.jet)).collect(), t0 }),
            simulated,
            roots: Mutex::new(HashMap::new()),
            leaves: Vec::new(),
            speeds: Vec::new(),
            springs: None,
            moments: Mutex::new(HashMap::new()),
            chosen: Mutex::new(HashMap::new()),
            swept: Mutex::new(HashMap::new()),
            reads_moment: false,
            twin: None,
        };
        if model.states.is_some() {
            for (path, j) in &joints {
                if let Some((lo, hi)) = j.speed_limits {
                    let rate = d.derivative(j.drive, Var::T);
                    model.speeds.push(Speed { path: path.clone(), rate: Num::of(&d.g, rate), lo: Num::of(&d.g, lo), hi: Num::of(&d.g, hi) });
                }
            }
        }
        for p in wanted {
            let frame = path_frame(v, &items, target, p).ok_or_else(|| InkError::msg(format!("a reaction of {p}: no instance of that path is placed under {target}")))?;
            let frame = nums(&v.doc.g, &frame);
            model.reactions.push(Reaction {
                path: p.clone(),
                frame,
                carries: Vec::new(),
                without_mass: Vec::new(),
                leaves_out: Vec::new(),
                coords: Vec::new(),
                moves_with: Vec::new(),
                moved_by_t: Vec::new(),
                belts: Vec::new(),
                unbounded: Vec::new(),
            });
        }
        let (carried_paths, partly) = carried(&items, wanted);
        for (r, set) in model.reactions.iter_mut().zip(&carried_paths) {
            r.carries = items.iter().filter(|it| set.contains(&it.label)).map(|it| it.label.clone()).collect();
        }
        let mut along_coords: Vec<(String, Vec<usize>)> = Vec::new();
        let carriers: Vec<Vec<usize>> = items.iter().map(|it| (0..wanted.len()).filter(|&r| carried_paths[r].contains(&it.label)).collect()).collect();
        let mut moving = Vec::new();
        let mut without: Vec<(String, Vec<String>)> = Vec::new();
        for (i, it) in items.iter().enumerate() {
            let of = carriers[i].clone();
            let Some((name, xf)) = it.instance.clone() else { continue };
            let entries: Vec<NodeId> = xf.r.iter().flatten().chain(&xf.t).copied().collect();
            let attrs = v.doc.body(&name).map(|b| b.attrs.clone()).unwrap_or_default();
            let carried = Carried::in_attrs(&v.doc.g, &attrs)
                .map_err(|e| InkError::msg(format!("{}: {e}", it.label)))?
                .filter(|c| !changes(&v.doc.g, c.profile) && path_numbers(c).iter().any(|&n| changes(&v.doc.g, n)));
            let deforms = carried.is_none() && changes(&v.doc.g, it.shape);
            let mut moved_by = entries.clone();
            moved_by.extend(carried.iter().flat_map(path_numbers));
            let moves = deforms || moved_by.iter().any(|&e| changes(&v.doc.g, e));
            if !moves && of.is_empty() {
                continue;
            }
            let along = along_all(&v.doc, &moved_by);
            if moved_by.iter().any(|&e| reads_t_besides(&v.doc, e, &passed)) {
                model.driven_by_nothing.push(it.label.clone());
                if rides(&items, &it.label, target).0.is_none() {
                    model.held_by_nothing.push(it.label.clone());
                    for &r in &of {
                        model.reactions[r].moved_by_t.push(it.label.clone());
                    }
                }
            }
            if along.is_empty() && !deforms && of.is_empty() {
                continue;
            }
            let who = v.doc.named(it);
            let rho = ink_lang::materials::mass_density(&mut v.doc, &who, &attrs, None)?;
            if rho.is_none() && !deforms {
                if along.is_empty() {
                    for &r in &of {
                        model.reactions[r].without_mass.push(it.label.clone());
                    }
                    continue;
                }
                if kinematic {
                    for &r in &of {
                        model.reactions[r].without_mass.push(it.label.clone());
                        model.reactions[r].coords.extend(&along);
                    }
                    coupling.join(&along);
                    along_coords.push((it.label.clone(), along.clone()));
                    model.massless.push((it.label.clone(), name.clone(), along));
                    continue;
                }
                match without.iter_mut().find(|(b, _)| *b == name) {
                    Some((_, ls)) => ls.push(it.label.clone()),
                    None => without.push((name.clone(), vec![it.label.clone()])),
                }
            }
            for &r in &of {
                model.reactions[r].coords.extend(&along);
            }
            if !along.is_empty() {
                along_coords.push((it.label.clone(), along.clone()));
            }
            moving.push((it, xf, who, attrs, entries, deforms, carried, along, rho, of));
        }
        if !without.is_empty() {
            let list: Vec<String> = without.iter().map(|(b, ls)| format!("{b} ({})", ls.join(", "))).collect();
            return Err(InkError {
                hint: Some(NO_MASS.into()),
                open: Some(ink_lang::Open::Lacks),
                ..InkError::msg(format!("these moving bodies have no mass: {}", list.join("; ")))
            });
        }
        if kinematic && !model.massless.is_empty() {
            let mut sets = Sets(coupling.0.clone());
            moving.iter().for_each(|m: &(_, _, _, _, _, _, _, Vec<usize>, _, _)| sets.join(&m.7));
            let without: Vec<usize> = model.massless.iter().flat_map(|(_, _, along)| along.clone()).map(|k| sets.find(k)).collect();
            let (kept, dropped): (Vec<_>, Vec<_>) = moving.into_iter().partition(|m| !m.7.iter().any(|&k| without.contains(&sets.find(k))));
            for m in &dropped {
                coupling.join(&m.7);
            }
            moving = kept;
        }
        let mut tracker = Tracker::default();
        let mut turns: Vec<Arc<Turn>> = Vec::new();
        let (mut body_labels, mut strip_labels, mut load_paths): (Vec<String>, Vec<String>, Vec<String>) = (Vec::new(), Vec::new(), Vec::new());
        let mut strip_ends: Vec<Vec<[[NodeId; 3]; 2]>> = Vec::new();
        let turning = turning(v, &items, &changes, &eps, &solved);
        let mut deforming: Vec<(String, Vec<usize>, Option<f64>)> = Vec::new();
        for (it, xf, who, attrs, entries, deforms, carried, along, rho, of) in moving {
            let rho_node = rho.as_ref().map(|r| r.0);
            if let Some((rho, _)) = &rho {
                if v.doc.states() && changes(&v.doc.g, *rho) {
                    return Err(InkError::msg(format!("{who}: density depends on time or a moving coordinate; this simulation uses one mass and inertia throughout the motion")));
                }
                v.want(&[*rho])?;
            }
            if let Some(c) = carried {
                let (rho, what) = rho.expect("a density");
                coupling.join(&along);
                read.extend(path_numbers(&c));
                read.extend([c.profile, c.length, rho]);
                read.extend(&entries);
                let Some((mut strip, ends, m)) =
                    strip(v, &it.label, &c, &xf, rho, &along, &eps, of, &mut tracker).map_err(|_| InkError::time_limit(format!("measuring the carried profile of {who}")))?
                else {
                    return Err(InkError::msg(format!("{who}: its carried profile is not proven bounded, so its mass is not measured")));
                };
                let length = v.doc.scalar(c.length, &v.ctx);
                strip.err = match published_reach(v, rho).unwrap_or(0.0) {
                    _ if length <= 0.0 => 0.0,
                    reach if reach.is_finite() => (m.error(0) * (1.0 + reach) + m.sums[0].abs() * reach) / length,
                    _ => f64::INFINITY,
                };
                model.measured += 1;
                model.published += usize::from(what.starts_with("published mass"));
                model.res = (model.res.0.min(m.res), model.res.1.max(m.res));
                if let Some(why) = m.unsettled() {
                    model.unsettled.push(format!("{}: {why}", it.label));
                }
                model.carried.push((it.label.clone(), m.sums[0]));
                model.strips.push(strip);
                strip_ends.push(ends);
                strip_labels.push(it.label.clone());
                continue;
            }
            if deforms {
                let mut reads = along_of(&v.doc, it.shape);
                reads.extend(along);
                coupling.join(&reads);
                let mass = match rho {
                    Some((rho, _)) => weigh(v, it.shape, Some(rho), false).map_err(|_| InkError::time_limit(format!("measuring the mass of {who}")))?.map(|m| m.sums[0]),
                    None => None,
                };
                for &r in of.iter().filter(|_| mass != Some(0.0)) {
                    model.reactions[r].leaves_out.push(left_out(&it.label, mass));
                }
                model.deforming.push((it.label.clone(), mass));
                deforming.push((it.label.clone(), reads, mass));
                continue;
            }
            let (rho, what) = rho.expect("a density");
            let found = weigh(v, it.shape, Some(rho), true).map_err(|_| InkError::time_limit(format!("measuring the inertia of {who}")))?;
            coupling.join(&along);
            let (read, unsettled) = if along.is_empty() { (&mut read_carried, &mut model.unsettled_carried) } else { (&mut read, &mut model.unsettled) };
            read.push(it.shape);
            read.extend(rho_node);
            read.extend(&entries);
            let j = attrs.iter().find_map(|(k, v)| match v {
                Value::Field(f, _) if k == "spin-inertia" => Some(*f),
                _ => None,
            });
            read.extend(j);
            let reach = v.reach(it.shape);
            reach.check_stopped(&it.label)?;
            let Some(m) = found else { return Err(InkError::msg(format!("{who}: not proven bounded, so its mass is not measured"))) };
            if !reach.whole {
                if !along.is_empty() {
                    return Err(InkError::msg(format!("{who} ({}): not proven bounded, so its mass is measured over the window alone", it.label)));
                }
                for &r in &of {
                    model.reactions[r].unbounded.push(it.label.clone());
                }
                continue;
            }
            model.measured += 1;
            model.published += usize::from(what.starts_with("published mass"));
            model.res = (model.res.0.min(m.res), model.res.1.max(m.res));
            if let Some(why) = m.unsettled() {
                unsettled.push(format!("{}: {why}", it.label));
            }
            let own = own_published_mass(v, it, &attrs, rho).filter(|_| m.sums[0] > 0.0);
            let to = own.map_or(1.0, |mass| mass / m.sums[0]);
            let moments = ink_kernel::rigid::Moments { about: m.about, m: std::array::from_fn(|j| to * m.sums[j]) };
            let error = |j: usize| to * m.error(j);
            let Some(p) = ink_kernel::rigid::mass_props(&moments) else { continue };
            // Own published mass: e0 / (s0 - e0) = c / (1 - c), so 1 + common = 1 / (1 - c).
            let (first, common) = match own {
                Some(_) => {
                    let (e0, s0) = (m.error(0), m.sums[0].abs());
                    (1, if e0 < s0 { e0 / (s0 - e0) } else { f64::INFINITY })
                }
                None => (0, published_reach(v, rho).unwrap_or(0.0)),
            };
            let not_known = || vec![(f64::INFINITY, [0.0; 3], [[0.0; 3]; 3])];
            let change = |s: &ink_kernel::rigid::Moments| -> Option<(f64, V3, M3)> {
                let q = ink_kernel::rigid::mass_props(s)?;
                Some((q.mass - p.mass, std::array::from_fn(|k| q.center[k] - p.center[k]), std::array::from_fn(|r| std::array::from_fn(|c| q.inertia[r][c] - p.inertia[r][c]))))
            };
            let mut measure: Vec<(f64, V3, M3)> = match common.is_finite() {
                true => (first..10)
                    .filter_map(|j| {
                        let e = error(j) * (1.0 + common);
                        if !e.is_finite() {
                            return Some(not_known()[0]);
                        }
                        let mut s = moments;
                        s.m[j] += e;
                        change(&s).filter(|_| e > 0.0)
                    })
                    .collect(),
                false => not_known(),
            };
            if common > 0.0 && common.is_finite() {
                let mut s = moments;
                s.m[first..].iter_mut().for_each(|x| *x *= 1.0 + common);
                measure.extend(change(&s));
            }
            let factor = if common.is_finite() { 1.0 + common } else { f64::INFINITY };
            let moved = |k: std::ops::Range<usize>| k.map(|j| (error(j) * factor).powi(2)).sum::<f64>().sqrt();
            let off = norm(std::array::from_fn(|k| p.center[k] - m.about[k]));
            let known = [moved(1..4), moved(4..10) + 2.0 * off * moved(1..4)];
            let spin = spin(v, it, rho_node, j.is_some(), &changes, &turning, &eps, &solved);
            let serves: Vec<usize> = if along.is_empty() { of.clone() } else { Vec::new() };
            let track = along.is_empty().then_some(claimed);
            let mut unknown = [0.0; 2];
            let mut every = true;
            let (center, mut inertia, round) = match &spin {
                Some(s) if s.round => {
                    let (c, i) = about_axis(p.mass, p.center, &p.inertia, s.axis);
                    (c, i, [true; 2])
                }
                Some(s)
                    if let Some((c, i, first, second, all)) = own_round(v, it.shape, rho_node, &m, s.axis)
                        .map_err(|_| InkError::time_limit(format!("measuring the spinning parts of {who}")))?
                        .map(|(c, i, f, g, all)| (c, i.map(|r| r.map(|x| to * x)), to * f, to * g, all))
                        .filter(|o| o.2 <= known[0]) =>
                {
                    unknown = [first, second];
                    if unknown != [0.0; 2] {
                        model.made_round.push(MadeRound { body: it.label.clone(), first, second });
                    }
                    every = all;
                    if first > 0.0 && p.mass > 0.0 {
                        model.spin_centres.push(SpinCentre { body: it.label.clone(), within: first / p.mass, of: of.clone() });
                    }
                    (c, i, [true; 2])
                }
                Some(s) => {
                    let (c, i, made) = known_round(p.mass, p.center, &p.inertia, s.axis, known);
                    if known[0] > 0.0 && p.mass > 0.0 {
                        model.spin_centres.push(SpinCentre { body: it.label.clone(), within: known[0] / p.mass, of: of.clone() });
                    }
                    unknown = [if made[0] { known[0] } else { 0.0 }, if made[1] { known[1] } else { 0.0 }];
                    if made != [false; 2] {
                        model.made_round.push(MadeRound { body: it.label.clone(), first: unknown[0], second: unknown[1] });
                    }
                    (c, i, made)
                }
                None => (p.center, p.inertia, [false; 2]),
            };
            if let Some(s) = spin.as_ref().filter(|_| round != [false; 2]) {
                let u = s.axis.1;
                for d in measure.iter_mut().filter(|d| d.0.is_finite()) {
                    if round[0] {
                        d.1 = u.map(|x| x * dot(d.1, u));
                    }
                    if round[1] {
                        d.2 = match every {
                            true => round_part(&d.2, u),
                            false => {
                                let du: V3 = mv(&d.2, &u);
                                let uu = dot(u, du);
                                std::array::from_fn(|a| std::array::from_fn(|b| d.2[a][b] - u[a] * du[b] - du[a] * u[b] + 2.0 * uu * u[a] * u[b]))
                            }
                        };
                    }
                }
            }
            if let Some(j) = j {
                spun(p.mass, &center, &mut inertia, v.doc.scalar(j, &v.ctx));
                model.spin_inertia.push(it.label.clone());
            }
            let d = &mut v.doc;
            let turn = spin.as_ref().map(|s| match turns.iter().find(|t| t.link == s.link) {
                Some(t) => t.clone(),
                None => {
                    turns.push(Arc::new(Turn::of(d, s, &eps)));
                    turns[turns.len() - 1].clone()
                }
            });
            let group = spin.as_ref().zip(turn.as_ref()).filter(|(s, _)| !s.round).map(|(_, turn)| match model.groups.iter().position(|gr| gr.turn.link == turn.link) {
                Some(k) => k,
                None => {
                    model.groups.push(Group { turn: turn.clone(), members: Vec::new(), effort: !along.is_empty() });
                    model.groups.len() - 1
                }
            });
            if let (Some(k), Some(s)) = (group, &spin) {
                model.groups[k].members.push((it.label.clone(), model.bodies.len(), s.within.0, s.within.1));
            }
            let mut views = vec![match &spin {
                Some(s) => (s.rest.to_vec(), Some((s.angle, s.radians)), None),
                None => (entries.clone(), None, None),
            }];
            if group.is_some() {
                views.push((entries.clone(), None, group));
            }
            for (placed, angle, group) in views.iter().filter(|_| track != Some(false)) {
                let acc: Vec<NodeId> = placed[9..]
                    .iter()
                    .map(|&e| {
                        let de = d.derivative(e, Var::T);
                        d.derivative(de, Var::T)
                    })
                    .collect();
                tracker.add(d, &placed[..9], Some(1.0), *group, &serves);
                tracker.add(d, &acc, None, *group, &serves);
                if let Some((a, _)) = angle.filter(|&(a, _)| reads_t_besides(d, a, &passed)) {
                    let w = d.derivative(a, Var::T);
                    let wd = d.derivative(w, Var::T);
                    tracker.add(d, &[w], None, *group, &serves);
                    tracker.add(d, &[wd], None, *group, &serves);
                }
                for &k in &along {
                    let along_k = |d: &mut Doc, ns: &[NodeId]| -> Vec<NodeId> { ns.iter().map(|&e| d.derivative(e, Var::Param(eps[k]))).collect() };
                    let mut dk = along_k(d, placed);
                    if let Some((a, radians)) = *angle {
                        let rad = d.g.constant(radians);
                        dk.extend(along_k(d, &[a]).into_iter().map(|da| d.g.mul(rad, da)));
                    }
                    tracker.partial(d, &dk, *group, &serves);
                }
            }
            model.bodies.push(Body {
                label: it.label.clone(),
                mass: p.mass,
                center,
                inertia,
                at: placement(d, &entries, &along, &eps),
                spin: group.zip(spin.as_ref()).map(|(k, s)| (k, s.axis)),
                // Only where its placement is its link's frame spun to within the floats themselves.
                rest: turn.zip(spin.as_ref()).filter(|(_, s)| s.slack <= FLOAT).map(|(turn, s)| (turn, s.within.0, s.within.1)),
                unknown,
                measure,
                of,
                apart: false,
                released: Vec::new(),
            });
            body_labels.push(it.label.clone());
        }
        let mut loads: Vec<(String, [NodeId; 3], [NodeId; 3], Option<ink_lang::Xf>)> =
            v.doc.forms::<crate::Load>().filter(|l| l.run).map(|l| (l.path.clone(), l.force, l.torque, l.at)).collect();
        loads.extend(crate::clause::loads_under(&mut v.doc, target).into_iter().map(|l| (l.path, l.force, l.torque, l.at)));
        for (path, force, torque, at) in loads {
            if !path.starts_with(&format!("{target}/")) {
                continue;
            }
            let on = path_placement(v, &items, &path).ok_or_else(|| InkError::msg(format!("the load on {path}: no instance of that path is placed under {target}")))?;
            let mut inside: Vec<&str> = Vec::new();
            for it in items.iter().filter(|it| it.label.starts_with(&format!("{path}/"))) {
                for l in it.links.iter().filter(|l| l.path.len() > path.len() && l.path.starts_with(&path)) {
                    if l.at.r.iter().flatten().chain(&l.at.t).any(|&e| changes(&v.doc.g, e)) && !inside.contains(&l.path.as_str()) {
                        inside.push(&l.path);
                    }
                }
            }
            if !inside.is_empty() {
                return Err(InkError {
                    hint: Some(
                        "put it on the part its point rides, the instance FRAME is a frame of: (load NAME root/arm/fore (force ...) (at (frame-of root/arm/fore tip)))".into(),
                    ),
                    ..InkError::msg(format!(
                        "the load on {path}: {path} moves inside ({}), so what it acts on does not move as one piece: name the part it acts on",
                        inside.join(", ")
                    ))
                });
            }
            let (on, frame) = (xf_entries(&on), xf_entries(&at.unwrap_or(on)));
            let along = along_all(&v.doc, &on);
            let of: Vec<usize> = (0..wanted.len()).filter(|&r| carried_paths[r].contains(&path)).collect();
            for &r in &of {
                model.reactions[r].coords.extend(&along);
            }
            read.extend(force.iter().chain(&torque).chain(&frame[9..]).chain(&on));
            let d = &mut v.doc;
            tracker.add(d, &force, None, None, &[]);
            tracker.add(d, &torque, None, None, &[]);
            let dq = partials(d, &on, &along, &eps);
            let g = &d.g;
            let rest = model.bodies.iter().find(|b| b.label == path).and_then(|b| b.rest.as_ref()).map(|r| r.0.clone());
            model.loads.push(Applied {
                force: nums(g, &force),
                torque: nums(g, &torque),
                at: nums(g, &frame[9..]),
                on: nums(g, &on),
                dq,
                of,
                apart: false,
                path: path.clone(),
                released: Vec::new(),
                rest,
            });
            load_paths.push(path);
        }
        let mut span_ends: Vec<(usize, usize, [V3; 2])> = Vec::new();
        for r in &relations {
            let c = r.couple.as_ref().unwrap();
            let first: usize = model.couplings.iter().map(|c| c.lines.len()).sum();
            for (i, l) in c.lines.iter().enumerate() {
                let Some(length) = l.length else { continue };
                let num = |v: &ModelView, n: NodeId| v.doc.scalar(n, &v.ctx);
                let (q, u, len) = (l.at.map(|n| num(v, n)), l.dir.map(|n| num(v, n)), num(v, length));
                let size = norm(u);
                if !(size > 0.0 && len.is_finite()) {
                    continue;
                }
                let far: V3 = std::array::from_fn(|k| q[k] + u[k] / size * len);
                span_ends.push((model.couplings.len(), i, [far, q]));
                for (path, point) in [(&r.b, q), (&r.a, far)] {
                    let Some((jp, _)) = rides(&items, path, target).0 else { continue };
                    let Some(j) = joints.iter().find(|(p, _)| *p == jp).map(|(_, j)| j).filter(|j| j.turn) else { continue };
                    let Some(frame) = path_frame(v, &items, target, &jp) else { continue };
                    let frame = frame.map(|n| num(v, n));
                    let (axis, origin): (V3, V3) = ([frame[j.axis], frame[3 + j.axis], frame[6 + j.axis]], [frame[9], frame[10], frame[11]]);
                    let below = format!("{path}/");
                    let (mut low, mut high) = (f64::INFINITY, f64::NEG_INFINITY);
                    for it in items.iter().filter(|it| it.label == *path || it.label.starts_with(&below)) {
                        let (bounds, _) = v.item_bounds_checked(it).map_err(|_| InkError::bounds_stopped(&it.label))?;
                        let Some((lo, hi, _)) = bounds else { continue };
                        for corner in 0..8 {
                            let p: V3 = std::array::from_fn(|k| if corner >> k & 1 == 0 { lo[k] } else { hi[k] });
                            let h = (0..3).map(|k| (p[k] - origin[k]) * axis[k]).sum::<f64>();
                            (low, high) = (low.min(h), high.max(h));
                        }
                    }
                    let h = (0..3).map(|k| (point[k] - origin[k]) * axis[k]).sum::<f64>();
                    if low <= high && (h < low - 1.0 || h > high + 1.0) {
                        let name = r.kind.as_ref().map_or("", |k| k.name.as_str());
                        return Err(InkError::msg(format!(
                            "the line of {}~{} ({name}) meets {path} {:.3} mm along its axis from its joint's origin, and {path} reaches from {:.3} to {:.3} there: the line is \
                             beside the wheel, not on it. Put the line in the wheel's plane (a belt's span at its pulley's belt centre), or the wheel where the line is",
                            r.a, r.b, h, low, high
                        )));
                    }
                }
            }
            let d = &mut v.doc;
            let mut lines = Vec::new();
            for l in &c.lines {
                read.extend(l.at.iter().chain(&l.dir).chain([&l.pitch]).chain(&l.length));
                let length = l.length.map_or(Num::C(1.0), |n| Num::of(&d.g, n));
                lines.push((nums(&d.g, &l.at), nums(&d.g, &l.dir), Num::of(&d.g, l.pitch), length));
            }
            read.push(c.pretension);
            read.extend(c.efficiency.iter().flat_map(|e| [e.0, e.1]));
            let side = carried_paths.iter().map(|s| i8::from(s.contains(&r.b)) - i8::from(s.contains(&r.a))).collect();
            let carries = carried_paths.iter().map(|s| [s.contains(&r.a), s.contains(&r.b)]).collect();
            let mut ends = Vec::new();
            let joint_input = |v: &mut ModelView, jp: &str, drive: NodeId| -> Input {
                let j = &joints.iter().find(|(p, _)| *p == jp).unwrap().1;
                let (axis, turn) = (j.axis, j.turn);
                let frame = path_frame(v, &items, target, jp).expect("a joint placed under the target");
                let d = &mut v.doc;
                let rate = d.derivative(drive, Var::T);
                let along = (0..eps.len())
                    .filter_map(|k| {
                        let dk = d.derivative(drive, Var::Param(eps[k]));
                        (d.g.constant_value(dk) != Some(0.0)).then(|| (k, Num::of(&d.g, dk)))
                    })
                    .collect();
                Input { joint: jp.to_string(), frame: nums(&d.g, &frame), axis, turn, rate: Num::of(&d.g, rate), along }
            };
            for path in [&r.a, &r.b] {
                let on = xf_entries(&path_placement(v, &items, path).expect("a relation's end placed under the target"));
                let (own, outward) = rides(&items, path, target);
                let input = own.as_ref().map(|(jp, drive)| joint_input(v, jp, *drive));
                let mut outward: Vec<String> = outward.into_iter().filter(|q| own.as_ref().is_none_or(|o| o.0 != *q)).collect();
                outward.sort();
                let moving: Vec<(String, NodeId)> = outward
                    .iter()
                    .filter_map(|q| joints.iter().find(|(p, _)| p == q).map(|(p, j)| (p.clone(), j.drive)))
                    .filter(|(_, drive)| !along_of(&v.doc, *drive).is_empty())
                    .collect();
                let carriers: Vec<Input> = moving.into_iter().map(|(p, drive)| joint_input(v, &p, drive)).collect();
                let d = &mut v.doc;
                let along = along_all(d, &on);
                let dq = partials(d, &on, &along, &eps);
                ends.push(End { path: path.clone(), on: nums(&d.g, &on), dq, input, carriers });
            }
            let ends: [End; 2] = ends.try_into().unwrap_or_else(|_| unreachable!("a relation's two ends"));
            let g = &v.doc.g;
            let name = format!("{}~{} ({})", r.a, r.b, r.kind.as_ref().map_or("", |k| k.name.as_str()));
            let efficiency = c.efficiency.map(|(e, b)| (Num::of(g, e), Num::of(g, b)));
            model.couplings.push(Coupled { name, lines, first, pretension: Num::of(g, c.pretension), held: c.held, efficiency, side, carries, ends });
        }
        for (k, ends) in strip_ends.iter().enumerate() {
            let at: Vec<[V3; 2]> = ends.iter().map(|e| e.map(|p| p.map(|n| v.doc.scalar(n, &v.ctx)))).collect();
            let arcs: Vec<bool> = model.strips[k].sweeps.iter().map(Option::is_some).collect();
            if let Some(on) = belt_pieces(&at, &arcs, &span_ends) {
                model.strips[k].on = on;
            }
        }
        model.balances = balancing.iter().map(|(p, turn, axis)| Balancing { reaction: wanted.iter().position(|q| q == p).unwrap(), axis: *axis, turn: *turn }).collect();
        let nc = model.couplings.len();
        let mut trains = Sets((0..nc).collect());
        for b in &model.balances {
            trains.join(&(0..nc).filter(|&c| model.couplings[c].side[b.reaction] != 0).collect::<Vec<_>>());
        }
        for c in 0..nc {
            for d in 0..c {
                if model.couplings[c].ends.iter().any(|e| model.couplings[d].ends.iter().any(|f| f.path == e.path)) {
                    trains.join(&[c, d]);
                }
            }
        }
        model.trains = (0..nc).map(|c| trains.find(c)).collect();
        for c in &model.couplings {
            let mut coords: Vec<usize> = c.ends.iter().flat_map(|e| e.dq.iter().map(|(k, _)| *k).chain(e.input.iter().flat_map(|i| i.along.iter().map(|(k, _)| *k)))).collect();
            for b in model.balances.iter().filter(|b| c.side[b.reaction] != 0) {
                coords.extend(&model.reactions[b.reaction].coords);
            }
            coupling.join(&coords);
        }
        let rode: Vec<(Vec<usize>, HashSet<String>)> = wanted
            .iter()
            .map(|p| {
                let (drive, supports) = rides(&items, p, target);
                let own = match drive {
                    Some((_, d)) => along_of(&v.doc, d),
                    None => path_placement(v, &items, p).map_or_else(Vec::new, |x| xf_entries(&x).iter().flat_map(|&e| along_of(&v.doc, e)).collect()),
                };
                (own, supports)
            })
            .collect();
        let mut accounted: HashSet<String> = HashSet::new();
        if !model.couplings.is_empty() {
            let driven: Vec<String> = model.actuators.iter().map(|a| a.path.clone()).collect();
            accounted.extend(carried(&items, &driven).0.into_iter().flatten());
            accounted.extend(model.balances.iter().flat_map(|b| carried_paths[b.reaction].iter().cloned()));
        }
        let separated: Vec<String> = model.strips.iter().filter(|s| !s.on.is_empty()).map(|s| s.label.clone()).collect();
        let mut belts: Vec<Vec<String>> = vec![Vec::new(); model.reactions.len()];
        for s in model.strips.iter().filter(|s| !s.on.is_empty()) {
            for rides in &s.on {
                let (Rides::Span(c, _) | Rides::Wrap(c, _, _)) = *rides;
                for (r, b) in belts.iter_mut().enumerate() {
                    if model.couplings[c].carries[r].iter().any(|&x| x) && !s.of.contains(&r) && !b.contains(&s.label) {
                        b.push(s.label.clone());
                    }
                }
            }
        }
        for (k, r) in model.reactions.iter_mut().enumerate() {
            r.belts = std::mem::take(&mut belts[k]);
            r.coords.sort_unstable();
            r.coords.dedup();
            let (own, supports) = &rode[k];
            let coupled = model.couplings.iter().any(|c| c.side[k] != 0) || accounted.contains(&wanted[k]);
            let apart = |l: &String| (coupled && accounted.contains(l)) || carried_paths[k].contains(l) || supports.contains(l) || separated.contains(l);
            let mut with: Vec<String> = along_coords.iter().filter(|(l, a)| !apart(l) && a.iter().any(|c| own.contains(c))).map(|(l, _)| l.clone()).collect();
            for l in &partly[k] {
                if !with.contains(l) {
                    with.push(l.clone());
                }
            }
            r.moves_with = with;
        }
        for b in &model.balances {
            for l in &model.reactions[b.reaction].moves_with {
                if !model.unseparated.contains(l) {
                    model.unseparated.push(l.clone());
                }
            }
        }
        for (b, l) in model.bodies.iter_mut().zip(&body_labels) {
            b.apart = model.unseparated.contains(l);
        }
        for (s, l) in model.strips.iter_mut().zip(&strip_labels) {
            s.apart = model.unseparated.contains(l);
        }
        for (l, p) in model.loads.iter_mut().zip(&load_paths) {
            l.apart = model.unseparated.iter().any(|u| u == p || u.starts_with(&format!("{p}/")));
        }
        model.leaves = deforming.iter().filter(|(_, _, mass)| *mass != Some(0.0)).map(|(l, reads, _)| (l.clone(), reads.clone())).collect();
        model.sets = (0..eps.len()).map(|k| coupling.find(k)).collect();
        for a in &mut model.actuators {
            let sets: Vec<usize> = a.coupled.iter().map(|&k| coupling.find(k)).collect();
            a.coupled = (0..eps.len()).filter(|&k| sets.contains(&coupling.find(k))).collect();
            a.leaves_out =
                deforming.iter().filter(|(_, reads, mass)| reads.iter().any(|k| a.coupled.contains(k)) && *mass != Some(0.0)).map(|(l, _, mass)| left_out(l, *mass)).collect();
        }
        for (a, sizes) in shaped {
            let follows: Vec<&ink_lang::Item> = items.iter().filter(|it| v.doc.g.depends_on(it.shape, |x| matches!(x, Var::Param(k) if sizes.contains(&k)))).collect();
            for it in follows {
                let attrs = v.doc.body(&it.instance.as_ref().map_or(String::new(), |i| i.0.clone())).map(|b| b.attrs.clone()).unwrap_or_default();
                let who = v.doc.named(it);
                let mass = match ink_lang::materials::mass_density(&mut v.doc, &who, &attrs, None)? {
                    Some((rho, _)) => {
                        v.want(&[rho])?;
                        weigh(v, it.shape, Some(rho), false).map_err(|_| InkError::time_limit(format!("measuring the mass of {who}")))?.map(|m| m.sums[0])
                    }
                    None => None,
                };
                model.actuators[a].leaves_out.push(left_out(&it.label, mass));
            }
        }
        let own: Vec<usize> = coords.iter().map(|c| c.param).collect();
        model.reads = v.doc.params_read(&read).into_iter().filter(|k| !own.contains(k)).map(|k| v.doc.params[k].name.clone()).collect();
        model.reads_moment = v.doc.params_read(&read).iter().any(|&k| v.doc.solves.iter().any(|s| s.on_t && s.owns.contains(&k)));
        model.reads_carried = v.doc.params_read(&read_carried).into_iter().filter(|k| !own.contains(k)).map(|k| v.doc.params[k].name.clone()).collect();
        let derivatives = joint_derivatives(v, &eps, joints);
        model.params = v.ctx.params.clone();
        model.params.extend(v.doc.params[model.params.len()..].iter().map(|p| p.default));
        let eps_read = |i: usize| v.doc.solves_under(&v.doc.solves[i].owns).iter().any(|&j| v.doc.solves[j].reads.iter().any(|k| eps.contains(&(*k as u32))));
        model.solves = (0..v.doc.solves.len()).filter(|&i| (v.doc.solves[i].on_t || eps_read(i)) && !v.doc.solves[i].on_demand).collect();
        model.follow = Some(v.doc.follow());
        model.tracked = tracker.finish(&mut v.doc, &model, v.ctx.t);
        Ok((model, derivatives))
    }
}
