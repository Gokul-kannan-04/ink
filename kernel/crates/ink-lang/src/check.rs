use super::*;
use ink_core::v3::{cross, dot, norm, sub};
use ink_kernel::ranged::Cmp;

pub const LOOP_GAP: f64 = 1e-9;

#[derive(Clone, Debug)]
pub struct Check {
    pub test: Test,
    pub text: String,
    pub site: String,
    pub calls: Vec<String>,
}

#[derive(Clone, Debug)]
pub enum Test {
    Value { e: NodeId, cmp: Cmp, v: NodeId },
    PathThickness { pts: Vec<[NodeId; 3]>, v: NodeId },
    Offset { f: NodeId, d: NodeId },
}

impl Test {
    fn nodes(&self) -> Vec<NodeId> {
        match self {
            Test::Value { e, v, .. } | Test::Offset { f: e, d: v } => vec![*e, *v],
            Test::PathThickness { pts, v, .. } => pts.iter().flatten().copied().chain([*v]).collect(),
        }
    }

    fn shown(&self) -> Vec<NodeId> {
        match self {
            Test::Offset { d, .. } => vec![*d],
            t => t.nodes(),
        }
    }

    fn kind(&self) -> u8 {
        match self {
            Test::Value { cmp, .. } => 1 + *cmp as u8,
            Test::PathThickness { .. } => 0,
            Test::Offset { .. } => 10,
        }
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct Thin {
    pub radius: f64,
    pub s: Vec<f64>,
    pub at: Vec<V3>,
}

pub fn path_thickness(pts: &[V3], cap: f64) -> (Option<Thin>, Option<Thin>, usize) {
    let at = |a: V3, d: V3, s: f64| [a[0] + d[0] * s, a[1] + d[1] * s, a[2] + d[2] * s];
    let scale = pts.iter().flatten().fold(1.0f64, |m, c| m.max(c.abs()));
    let eps = 1e-12 * scale;
    let mut p: Vec<V3> = Vec::with_capacity(pts.len());
    for &q in pts {
        if p.last().is_none_or(|&l| norm(sub(q, l)) > eps) {
            p.push(q);
        }
    }
    let closed = p.len() >= 4 && norm(sub(p[0], p[p.len() - 1])) < LOOP_GAP;
    if closed {
        p.pop();
    }
    let n = if closed { p.len() } else { p.len().saturating_sub(1) };
    let end = |i: usize| p[(i + 1) % p.len()];
    let d: Vec<V3> = (0..n).map(|i| sub(end(i), p[i])).collect();
    let len: Vec<f64> = d.iter().map(|&v| norm(v)).collect();
    let u: Vec<V3> = (0..n).map(|i| at([0.0; 3], d[i], 1.0 / len[i])).collect();
    let station: Vec<f64> = std::iter::once(0.0)
        .chain(len.iter().scan(0.0, |s, l| {
            *s += l;
            Some(*s)
        }))
        .collect();
    let prev = |i: usize| {
        if i > 0 {
            Some(i - 1)
        } else if closed {
            Some(n - 1)
        } else {
            None
        }
    };
    let next = |i: usize| {
        if i + 1 < n {
            Some(i + 1)
        } else if closed {
            Some(0)
        } else {
            None
        }
    };
    let mitre = |i: usize, j: Option<usize>| -> V3 {
        let Some(j) = j else { return [0.0; 3] };
        let c = dot(u[i], u[j]);
        let w = sub(u[j], at([0.0; 3], u[i], c));
        let den = 1.0 + c;
        if den <= 1e-15 { [f64::INFINITY; 3] } else { at([0.0; 3], w, 1.0 / den) }
    };
    let mut bend: Option<Thin> = None;
    for i in 0..n {
        let m = sub(mitre(i, next(i)), mitre(i, prev(i)));
        let m = norm(m);
        let r = if m > 0.0 { len[i] / m } else { f64::INFINITY };
        if r < cap && bend.as_ref().is_none_or(|b| r < b.radius) {
            bend = Some(Thin { radius: r, s: vec![station[i] + 0.5 * len[i]], at: vec![at(p[i], d[i], 0.5)] });
        }
    }
    let critical = |i: usize, s: f64, q: V3, o: V3| -> bool {
        let w = sub(q, o);
        let slack = -1e-9 * norm(w) - eps;
        match (s <= 0.0, s >= 1.0) {
            (true, _) => prev(i).is_none_or(|j| dot(w, at([0.0; 3], u[j], -1.0)) >= slack),
            (_, true) => next(i).is_none_or(|j| dot(w, u[j]) >= slack),
            _ => true,
        }
    };
    let lo: Vec<V3> = (0..n).map(|i| [0, 1, 2].map(|k| p[i][k].min(end(i)[k]))).collect();
    let hi: Vec<V3> = (0..n).map(|i| [0, 1, 2].map(|k| p[i][k].max(end(i)[k]))).collect();
    let mut pair: Option<Thin> = None;
    let mut close = 0;
    for i in 0..n {
        for j in i + 2..n {
            if closed && i == 0 && j == n - 1 {
                continue;
            }
            let gap2: f64 = (0..3).map(|k| (lo[j][k] - hi[i][k]).max(lo[i][k] - hi[j][k]).max(0.0).powi(2)).sum();
            if gap2 >= 4.0 * cap * cap {
                continue;
            }
            let (s, t) = closest(p[i], d[i], p[j], d[j]);
            let (a, b) = (at(p[i], d[i], s), at(p[j], d[j], t));
            let r = 0.5 * norm(sub(a, b));
            if r < cap && critical(i, s, a, b) && critical(j, t, b, a) {
                close += 1;
                if pair.as_ref().is_none_or(|q| r < q.radius) {
                    pair = Some(Thin { radius: r, s: vec![station[i] + s * len[i], station[j] + t * len[j]], at: vec![a, b] });
                }
            }
        }
    }
    (bend, pair, close)
}

fn closest(a: V3, da: V3, b: V3, db: V3) -> (f64, f64) {
    let r = sub(a, b);
    let (aa, ee, bb) = (dot(da, da), dot(db, db), dot(da, db));
    let (c, f) = (dot(da, r), dot(db, r));
    // A cross product keeps the angle of near-parallel segments; a difference of squared dots loses it.
    let normal = cross(da, db);
    let den = dot(normal, normal);
    let t_of = |s: f64| ((bb * s + f) / ee).clamp(0.0, 1.0);
    if den == 0.0 {
        let (p0, p1) = (-c / aa, (bb - c) / aa);
        let (lo, hi) = (p0.min(p1).max(0.0), p0.max(p1).min(1.0));
        let s = if lo <= hi {
            0.5 * (lo + hi)
        } else if p0.max(p1) < 0.0 {
            0.0
        } else {
            1.0
        };
        let t = t_of(s);
        return (((bb * t - c) / aa).clamp(0.0, 1.0), t);
    }
    let s = (dot(cross(db, r), normal) / den).clamp(0.0, 1.0);
    let t = (bb * s + f) / ee;
    if t < 0.0 {
        ((-c / aa).clamp(0.0, 1.0), 0.0)
    } else if t > 1.0 {
        (((bb - c) / aa).clamp(0.0, 1.0), 1.0)
    } else {
        (s, t)
    }
}

impl Doc {
    pub(super) fn eval_check(&mut self, e: &Sexp, args: &[Sexp], env: &mut Env) -> R<Value> {
        let usage = "usage: (check TEST VALUE): VALUE, with a condition ink check reports when it fails; TEST is (value E CMP V), E a number \
                     of params and t, or (path-thickness PTS >= R), the thickness of the path PTS, a list of (vec x y z) or (vec x y)";
        let [test, value] = args else { return Err(self.err_hint(e, "bad check", Some(usage.into()))) };
        let Some([head, arg, op, v]) = test.list() else { return Err(self.err_hint(test, "bad check test", Some(usage.into()))) };
        let cmp = self.cmp_of(op)?;
        let v = self.field(v, env)?;
        let text = test.to_string();
        let test = match head.sym() {
            Some("value") => Test::Value { e: self.field(arg, env)?, cmp, v },
            Some("path-thickness") => {
                if cmp != Cmp::Ge {
                    return Err(self.err_hint(op, "path-thickness is tested with >=: the path must be at least as thick as R", Some(usage.into())));
                }
                let Value::Vec(items) = self.eval(arg, env)? else { return Err(self.err_hint(arg, "path-thickness takes a list of points", Some(usage.into()))) };
                let mut pts = Vec::with_capacity(items.len());
                for it in items.iter() {
                    let c: Option<Vec<NodeId>> = match it {
                        Value::Vec(c) if (2..=3).contains(&c.len()) => c.iter().map(|x| if let Value::Field(f, _) = x { Some(*f) } else { None }).collect(),
                        _ => None,
                    };
                    let Some(c) = c else { return Err(self.err_hint(arg, "a path's point is a (vec x y z) or (vec x y) of numbers", Some(usage.into()))) };
                    let z = if c.len() == 3 { c[2] } else { self.g.constant(0.0) };
                    pts.push([c[0], c[1], z]);
                }
                Test::PathThickness { pts, v }
            }
            _ => return Err(self.err_hint(test, "unknown check test", Some(usage.into()))),
        };
        let nodes = test.nodes();
        if nodes.iter().any(|&n| self.g.depends_on(n, |v| matches!(v, Var::X | Var::Y | Var::Z))) {
            return Err(self.err_hint(e, "a check's test takes numbers (constants, params, t), not fields of x y z", Some(usage.into())));
        }
        let value = self.eval(value, env)?;
        self.state(test, text);
        Ok(value)
    }

    fn state(&mut self, test: Test, text: String) {
        if self.checks_seen.insert((test.kind(), test.nodes())) {
            let calls = self.calls.iter().filter(|c| c.0 != "lambda").map(|(f, file, line)| format!("{f} ({file}:{line})")).collect();
            self.checks.push(Check { test, text, site: self.form_at.clone(), calls });
        }
    }

    pub(super) fn eval_offset(&mut self, e: &Sexp, args: &[Sexp], env: &mut Env) -> R<Value> {
        let usage = "usage: (offset-shape F d): the shape of F grown by d, everything within d of it, or for d < 0 shrunk, what lies farther than -d inside \
                     it; d a number (constants, params, t). ink check warns where F's value is not the distance this reads";
        let [fe, de] = args else { return Err(self.err_hint(e, "bad offset-shape", Some(usage.into()))) };
        let (f, d) = (self.field(fe, env)?, self.field(de, env)?);
        if self.g.depends_on(d, |v| matches!(v, Var::X | Var::Y | Var::Z)) {
            return Err(self.err_hint(de, "an offset's distance is a number (constants, params, t), not a field of x y z", Some(usage.into())));
        }
        let f = ink_core::distance::exact(&mut self.g, f);
        let out = self.g.sub(f, d);
        self.state(Test::Offset { f, d }, format!("(offset-shape {fe} {de})"));
        Ok(Value::Field(out, None))
    }

    pub fn check_failures(&self, ctx: &Ctx, tol: f64, failed: &[usize]) -> Vec<String> {
        let num = |n: NodeId| self.g.as_const(n).unwrap_or_else(|| self.scalar(n, ctx));
        let r3 = |v: V3| format!("({})", v.iter().map(|c| format!("{}", (c * 1e3).round() / 1e3)).collect::<Vec<_>>().join(", "));
        let r = |c: f64| (c * 1e3).round() / 1e3;
        let reported: Vec<&Check> = self.checks.iter().filter(|x| !self.solves_read(&x.test.nodes()).iter().any(|i| failed.contains(i))).collect();
        let mut largest: HashMap<&[[NodeId; 3]], f64> = HashMap::new();
        for x in &reported {
            if let Test::PathThickness { pts, v } = &x.test {
                let m = largest.entry(pts).or_insert(f64::NEG_INFINITY);
                *m = m.max(num(*v));
            }
        }
        let mut tested = HashSet::new();
        let mut out = Vec::new();
        for x in reported {
            let nodes = x.test.shown();
            let calls = if x.calls.is_empty() { String::new() } else { format!(", in {}", x.calls.join(" > ")) };
            let mut values: Vec<String> = self.params_read(&nodes).into_iter().map(|k| format!("{} = {}", self.params[k].name, ctx.params[k])).collect();
            if nodes.iter().any(|&n| self.g.depends_on(n, |v| matches!(v, Var::T))) {
                values.insert(0, format!("t = {}", ctx.t));
            }
            let values = if values.is_empty() { String::new() } else { format!(" (at {})", values.join(", ")) };
            let head = format!("{}{calls}{values}", x.site);
            match &x.test {
                Test::Value { e, cmp, v } => {
                    let (e, v) = (num(*e), num(*v));
                    if !cmp.holds(e, v) {
                        out.push(format!("{head}: check {} fails: {e} {} {v} is false", x.text, cmp_text(*cmp)));
                    }
                }
                Test::Offset { d, .. } if self.g.as_const(*d) == Some(0.0) => {}
                Test::Offset { f, d } => {
                    // Bounded outward in the proofs' context: a float of a real expression may not be its value.
                    let ranges = (0..self.params.len()).any(|k| self.has_range(k));
                    let unscoped = |n: NodeId| {
                        self.params_read(&[n])
                            .into_iter()
                            .any(|k| ctx.p_spans.get(k as u32).is_none() && (self.has_range(k) || (ranges && self.solves.iter().any(|s| s.owns.contains(&k)))))
                    };
                    let d = if unscoped(*d) {
                        ink_core::interval::I::ENTIRE
                    } else {
                        ink_core::eval::eval_interval(&Tape::new(&self.g, *d), ctx, [ink_core::interval::I::point(0.0); 3], None)
                    };
                    let slope = if unscoped(*f) { f64::INFINITY } else { ink_core::distance::slope(&self.g, *f, ctx) };
                    let grows = ink_core::distance::reach(&self.g, *f).grows((d.lo, d.hi), slope);
                    let sampled = self.g.sources(&[*f]).into_iter().filter(|s| matches!(s.kind, "mesh" | "redistance")).collect::<Vec<_>>();
                    if let Some(why) = offset_failure(grows, d.lo > 0.0, slope, &sampled) {
                        out.push(format!("{head}: {}: {why}", x.text));
                    }
                }
                Test::PathThickness { pts, v } => {
                    let reach = num(*v);
                    if largest.get(pts.as_slice()).is_some_and(|&m| m > reach) || !tested.insert(pts.as_slice()) {
                        continue;
                    }
                    let pts: Vec<V3> = pts.iter().map(|p| p.map(num)).collect();
                    let (bend, pair, close) = path_thickness(&pts, reach - 0.5 * tol);
                    let swept = format!("what is swept along it reaches {} mm from the path", r(reach));
                    if let Some(b) = bend {
                        out.push(format!(
                            "{head}: the path turns too sharply for what is swept along it: at {} ({} mm along it) the mitres at the ends of its segment \
                             cross {} mm from the path, and {swept}: a section that reaches that far across the turn folds over itself there. Make the \
                             turn gentler (a bend radius of at least {} mm, or longer segments between turns) or the section smaller. A flat strip \
                             bent across its thickness reaches less far across the turn and may be clear; in a plane, build it as a band extruded \
                             square to the plane, checked on its half-thickness (docs/IR.md, Paths)",
                            r3(b.at[0]),
                            r(b.s[0]),
                            r(b.radius),
                            r(reach)
                        ));
                    }
                    if let Some(p) = pair {
                        let others = if close > 1 { format!(" ({close} pairs of segments in all)") } else { String::new() };
                        out.push(format!(
                            "{head}: the path runs through itself: its stretches at {} and {} ({} and {} mm along it) are {} mm apart, and {swept}, \
                             so they must be {} mm apart: the body overlaps itself there{others}. Reroute the path to keep them apart, or make the section smaller",
                            r3(p.at[0]),
                            r3(p.at[1]),
                            r(p.s[0]),
                            r(p.s[1]),
                            r(2.0 * p.radius),
                            r(2.0 * reach)
                        ));
                    }
                }
            }
        }
        out
    }
}

fn offset_failure(g: ink_core::distance::Grows, grow: bool, slope: f64, sampled: &[std::sync::Arc<ink_core::grid::Source>]) -> Option<String> {
    use ink_core::distance::Grows;
    let fix = "ink shows a distance only from how it is built, of numbers written as constants: x, y and z moved by them, slabs, spheres, \
               cylinders and boxes along the axes (std's), their unions to grow, their intersections and subtracts to shrink. Build it so, or write \
               (- f d) for the field's own growth";
    Some(match g {
        Grows::Exact => return None,
        Grows::Sampled => sampled_offset(grow, sampled),
        Grows::Within(r) if grow => format!(
            "the field is not shown to be the distance outside its shape; its slope is at most {slope}, so this holds everything within {r} of it, and may \
             reach farther (corners grown sharp, a 0 the shape keeps out filled). {fix}"
        ),
        Grows::Within(r) => format!(
            "the field is not shown to be the distance inside its shape; its slope is at most {slope}, so this keeps only what lies farther than {r} \
             inside it, and may lose more. {fix}"
        ),
        Grows::Unknown => format!(
            "the field is not shown to be the distance to its shape, nor its slope bounded (or the amount's sign is not shown), so this need not hold \
             what lies near the shape, nor stay near it. {fix}"
        ),
    })
}

fn sampled_offset(grow: bool, sampled: &[std::sync::Arc<ink_core::grid::Source>]) -> String {
    let each: Vec<String> = sampled
        .iter()
        .map(|s| {
            let source = if s.kind == "mesh" { format!("the mesh {}", s.what) } else { format!("the surface of {}", s.what) };
            let error = match s.measured {
                Some((m, n)) => format!("error measured up to {} at {n} points, an estimate", crate::claims::sig(m)),
                None => "error not known".into(),
            };
            let between = (ink_core::grid::Source::interpolation_bound(s.res, 1.0) * 1e4).ceil() / 1e4;
            format!("{source}, sampled at {} every {} mm: {error}, plus {between}", s.at, s.res)
        })
        .collect();
    let way = if grow { "grows" } else { "shrinks" };
    format!(
        "an offset of sampled data is approximate: the field reads samples of a distance, and between samples it is their trilinear \
         interpolant, which is no distance (its slope reaches sqrt 3 times theirs). So this {way} what was sampled by the amount only to \
         within the samples' error plus sqrt 3 / 2 of their spacing ({}). Sample finer to tighten it, or offset the shape before it is sampled",
        each.join("; ")
    )
}

fn cmp_text(c: Cmp) -> &'static str {
    match c {
        Cmp::Lt => "<",
        Cmp::Le => "<=",
        Cmp::Gt => ">",
        Cmp::Ge => ">=",
    }
}
