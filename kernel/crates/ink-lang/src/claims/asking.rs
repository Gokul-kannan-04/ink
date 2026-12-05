use super::*;

pub fn check(v: &mut ModelView, claim: Claim, bound: Option<u32>, opts: ClaimOptions) -> Result<Check, InkError> {
    ask(v, claim, bound, opts)?.wait(v)
}

pub fn ask(v: &mut ModelView, claim: Claim, bound: Option<u32>, opts: ClaimOptions) -> Result<Asked<Check>, InkError> {
    ask_in(v, claim, bound, bound, opts, None)
}

pub(crate) fn ask_with_box(v: &mut ModelView, claim: Claim, bound: Option<u32>, opts: ClaimOptions, proven: Option<crate::motion::ProvenBox>) -> Result<Asked<Check>, InkError> {
    ask_in(v, claim, bound, bound, opts, proven)
}

pub(super) fn ask_bounded(v: &mut ModelView, claim: Claim, bound: Option<u32>, original_bound: Option<u32>, opts: ClaimOptions) -> Result<Asked<Check>, InkError> {
    ask_in(v, claim, bound, original_bound, opts, None)
}

fn ask_in(
    v: &mut ModelView,
    claim: Claim,
    bound: Option<u32>,
    original_bound: Option<u32>,
    opts: ClaimOptions,
    proven: Option<crate::motion::ProvenBox>,
) -> Result<Asked<Check>, InkError> {
    v.scope_question()?;
    let real_bound = bound.filter(|&b| !v.doc.g.fixed_scalar(b));
    let (claim, bound, compared) = match (&claim, real_bound) {
        (Claim::Value(f, cmp, _), Some(b)) => (Claim::Value(v.doc.g.bin_real(ink_core::graph::BinOp::Sub, *f, b), *cmp, 0.0), None, true),
        _ => (claim, bound, false),
    };
    let mut roots: Vec<u32> = v.doc.claim_roots(&claim).into_iter().chain(original_bound).collect();
    let mut parameters: Vec<_> = roots
        .iter()
        .filter(|&&f| crate::motion::needs_speed(&v.doc, f))
        .flat_map(|&f| v.doc.g.motion_reads(f))
        .filter_map(|r| match *r {
            ink_core::graph::MotionRead::Param(k) => v.doc.g.var_node(Var::Param(k)),
            _ => None,
        })
        .collect();
    parameters.sort_unstable();
    parameters.dedup();
    roots.extend(parameters);
    let mut masses = Vec::new();
    for i in v.doc.solves_read(&roots) {
        let solve = &v.doc.solves[i];
        if v.doc.ext[solve.ext].package == "mass" {
            masses.push(v.doc.g.var(Var::Param(solve.owns[0] as u32)));
        }
    }
    if !masses.is_empty()
        && let Err(e) = v.want(&masses)
    {
        return Ok(Asked::Done(checked(Status::Unknown, Evidence::Unsolved(e))));
    }
    let tol = claim_accuracy(v, &claim, opts.accuracy);
    let inexact = v.doc.inexact(&roots, &v.certified());
    let inputs = v.doc.claim_motion_inputs(&claim, original_bound);
    let jump = crate::motion::jumps(v, &claim, &inputs);
    let motion = v.motion.filter(|&s| moves(v, &inputs, s));
    let moment = v.ctx.t;
    let opts = ClaimOptions { accuracy: Some(tol), ..opts };
    if jump.is_none() && motion.is_none() && real_bound.is_none() && planar(v, &claim, &roots) {
        return v.in_plane(|v| {
            let (scope, span, _) = judged_scope(v, &roots, v.motion);
            let c = match validate(v, &claim, &roots, tol, opts.res, scope, span) {
                Some(c) => c,
                None => decide(v, claim.clone(), opts)?,
            };
            Ok(Asked::Done(finished(v, &claim, &roots, c, tol, inexact)))
        });
    }
    let (scope, span, _) = judged_scope(v, &roots, v.motion);
    if !compared && let Some(b) = real_bound {
        let iv = ink_core::eval::eval_interval_scope(&Tape::new(&v.doc.g, b), &scope, [I::point(0.0); 3], None);
        if iv != I::point(v.doc.scalar(b, &v.ctx)) {
            let c = Check { note: Some("the comparison threshold is known only within rounding bounds"), ..checked(Status::Unknown, Evidence::Unexamined) };
            return Ok(Asked::Done(finished(v, &claim, &roots, c, tol, inexact)));
        }
    }
    if let Some(c) = validate(v, &claim, &roots, tol, opts.res, scope, span) {
        return Ok(Asked::Done(finished(v, &claim, &roots, c, tol, inexact)));
    }
    let c = match motion {
        Some(span) => crate::motion::over_span(v, claim.clone(), bound, span, opts, proven)?.then(v, |_, c| {
            let ranged = c.motion.as_ref().is_some_and(|m| m.ranged);
            Ok(Asked::Done(Check { held: c.held.clone().filter(|_| ranged), ..c }))
        })?,
        None => Asked::Done(decide(v, claim.clone(), opts)?),
    };
    c.then(v, move |v, mut c| {
        if compared {
            c.note = c.note.or(Some("the value checked is the expression minus its enclosed threshold, against zero"));
        }
        let Some((unknown, narrowed)) = jump else {
            return Ok(Asked::Done(finished(v, &claim, &roots, c, tol, inexact)));
        };
        let at = witness_moment(&c, moment);
        if c.status == Status::Fails && !narrowed.is_some_and(|(a, b)| at.is_none_or(|t| a <= t && t <= b)) {
            let done = finished(v, &claim, &roots, c, tol, inexact.clone());
            if done.inexact.any() || at.is_some_and(|t| crate::motion::bounded_at(v, &claim, &inputs, t)) {
                return Ok(Asked::Done(done));
            }
        }
        Ok(Asked::Done(finished(v, &claim, &roots, unknown, tol, inexact)))
    })
}

fn witness_moment(c: &Check, moment: f64) -> Option<f64> {
    let at = match &c.evidence {
        Evidence::ValueSpan(ValueSpan { witness: Some((at, _)), .. }) => Some(at.t),
        _ => None,
    };
    match &c.motion {
        Some(m) => m.motion.t.or(at.filter(|_| m.ranged)),
        None => Some(at.unwrap_or(moment)),
    }
}

fn planar(v: &ModelView, claim: &Claim, roots: &[u32]) -> bool {
    let same = match claim {
        Claim::Empty(_) | Claim::Range(_) | Claim::Clearance(..) | Claim::Disjoint(..) | Claim::Subset(..) | Claim::Touches(..) | Claim::Overlaps(..) => true,
        Claim::Metric { metric, .. } => metric.shape.is_some() && v.doc.registry.plane_metric(metric.metric),
        _ => false,
    };
    same && roots.iter().all(|&r| !v.doc.g.value_depends_on(r, |x| x == Var::Z))
}

pub(crate) fn validate(v: &mut ModelView, claim: &Claim, roots: &[u32], tol: f64, res: Option<f64>, scope: Ctx, motion: Option<(f64, f64)>) -> Option<Check> {
    if let Err(e) = v.doc.check_conditions(&scope, motion, &v.unsolved_solves(), false, Some(roots)) {
        return Some(Check { accuracy: None, ..checked(Status::Unknown, Evidence::Unsolved(e)) });
    }
    for i in v.doc.solves_read(roots) {
        let solve = &v.doc.solves[i];
        if v.doc.ext[solve.ext].package != "mass" {
            continue;
        }
        let k = solve.owns[0];
        let field = v.doc.g.var(Var::Param(k as u32));
        let bounds = match scope.p_spans.get(k as u32) {
            Some((lo, hi)) => Some(I::new(lo, hi)),
            None => v.doc.provided_bounds(field, &scope),
        };
        if !bounds.is_some_and(|b| crate::materials::DENSITY.covers(b)) {
            let range = bounds.map_or_else(|| "unavailable".into(), |b| format!("{}..{}", b.lo, b.hi));
            let name = &v.doc.params[k].name;
            let advice = if scope.p_spans.get(k as u32).is_some_and(|(lo, _)| lo <= 0.0) {
                "Over the published mass's tolerance its low end leaves these bodies nothing: the bodies with a density of their own may weigh as much as it. \
                 Narrow the tolerance, or check the known bodies' densities"
            } else if crate::materials::DENSITY.covers(I::point(scope.params[k])) {
                "The density itself is in range: the mass is plausible, and ink's bounds on this shape's volume (a thread, fine features) are too loose to show it. \
                 A claim is decided only on bounds inside the range, so this one is not: no unit is wrong"
            } else {
                "Check the volume and the published mass unit"
            };
            let e = InkError::msg(format!("{name} = {} g/mm³ has measurement bounds {range}; expected {}. {advice}", scope.params[k], crate::materials::DENSITY.expected()));
            return Some(Check { accuracy: None, ..checked(Status::Unknown, Evidence::Unsolved(e)) });
        }
    }
    if let Some((what, why)) = v.doc.inexact(roots, &[]).samples.iter().find_map(|s| Some((s.what.clone(), s.undecided.clone()?))) {
        let e = InkError::msg(format!("it reads {what}, on which no claim is decided: {why}"));
        return Some(Check { accuracy: None, ..checked(Status::Unknown, Evidence::Unsolved(e)) });
    }
    let why = crate::validity::outside(v, claim, roots, tol, res, scope)?;
    Some(Check { accuracy: None, ..checked(Status::Unknown, Evidence::Outside(why)) })
}

pub(crate) fn judged_scope(v: &mut ModelView, roots: &[u32], motion: Option<(f64, f64)>) -> (Ctx, Option<(f64, f64)>, bool) {
    match motion.filter(|_| v.doc.solves_read(roots).iter().any(|&i| v.doc.solves[i].on_t)) {
        Some(span) => match crate::motion::scope_over(v, roots, span) {
            Ok((c, _)) => (Ctx { t_span: Some(span), ..c }, Some(span), true),
            Err(_) => (Ctx { t_span: None, ..v.ctx.clone() }, None, false),
        },
        None => (crate::validity::scope(v), motion, true),
    }
}

fn finished(v: &ModelView, claim: &Claim, roots: &[u32], c: Check, tol: f64, inexact: crate::Inexact) -> Check {
    let mut ranged = v.ranged_reads(roots);
    for &r in &c.ranged {
        if !ranged.contains(&r) {
            ranged.push(r);
        }
    }
    answer(c, tol, inexact, v.doc.accuracy_quantity(claim), ranged)
}

pub(crate) fn finish_later(v: &ModelView, claim: &Claim, bound: Option<u32>, c: Check, opts: ClaimOptions) -> Check {
    let roots: Vec<u32> = v.doc.claim_roots(claim).into_iter().chain(bound).collect();
    let tol = claim_accuracy(v, claim, opts.accuracy);
    let inexact = v.doc.inexact(&roots, &v.certified());
    finished(v, claim, &roots, c, tol, inexact)
}

pub(crate) fn answer(c: Check, tol: f64, inexact: crate::Inexact, quantity: Option<crate::units::Quantity>, ranged: Vec<(u32, (f64, f64))>) -> Check {
    let c = if inexact.any() { c.estimate() } else { c };
    Check { inexact, quantity, ranged, ..c.settle(tol) }
}

pub(crate) fn claim_accuracy(v: &ModelView, claim: &Claim, given: Option<f64>) -> f64 {
    match claim.accuracy() {
        crate::Accuracy::Length => given.unwrap_or_else(|| parts_accuracy(v, claim).0),
        crate::Accuracy::Value if v.doc.shape_accuracy(claim) => given.unwrap_or_else(|| parts_accuracy(v, claim).0),
        crate::Accuracy::Value => given.unwrap_or(0.0),
        crate::Accuracy::Exact => 0.0,
    }
}

fn parts_accuracy(v: &ModelView, claim: &Claim) -> (f64, Vec<(String, f64)>) {
    if v.doc.bodies.iter().all(|b| v.doc.tolerance(&b.attrs).is_none()) {
        return (v.accuracy(), Vec::new());
    }
    finest(v.accuracy(), v.doc.claim_roots(claim).into_iter().flat_map(|f| v.doc.parts_of(f)))
}

pub fn finest(model: f64, parts: impl IntoIterator<Item = Option<(String, f64)>>) -> (f64, Vec<(String, f64)>) {
    let (mut declared, mut undeclared) = (Vec::new(), false);
    for p in parts {
        match p {
            Some(p) if !declared.contains(&p) => declared.push(p),
            Some(_) => {}
            None => undeclared = true,
        }
    }
    let tol = declared.iter().map(|p| p.1).fold(f64::INFINITY, f64::min);
    match tol <= model || !undeclared {
        true if !declared.is_empty() => (tol, declared),
        _ => (model, Vec::new()),
    }
}

#[derive(Clone, Debug, PartialEq)]
pub enum AccuracyBy {
    Claim,
    Run,
    Tolerance(Vec<(String, f64)>),
}

pub fn accuracy_by(v: &ModelView, c: &Claim, own: Option<f64>, run: Option<f64>) -> Option<AccuracyBy> {
    let length = c.accuracy_is_length() || v.doc.shape_accuracy(c);
    match (own, run) {
        (Some(_), _) => Some(AccuracyBy::Claim),
        _ if !length => None,
        (_, Some(_)) => Some(AccuracyBy::Run),
        _ => Some(parts_accuracy(v, c).1).filter(|parts| !parts.is_empty()).map(AccuracyBy::Tolerance),
    }
}

pub(super) fn stays_inside(tape: &Tape, ctx: &Ctx, p: V3, spans: &[(u32, (f64, f64))]) -> bool {
    const STAYS: usize = 4096;
    let width = |b: &[(u32, (f64, f64))], i: usize| (b[i].1.1 - b[i].1.0) / (spans[i].1.1 - spans[i].1.0).max(f64::MIN_POSITIVE);
    let spans: Vec<(u32, (f64, f64))> = spans.iter().copied().filter(|&(k, _)| !ctx.p_spans.is_derived(k)).collect();
    let (mut todo, mut read) = (vec![spans.clone()], 0);
    while let Some(b) = todo.pop() {
        read += 1;
        if read > STAYS {
            return false;
        }
        let mut c = ctx.clone();
        for &(k, s) in &b {
            c.params[k as usize] = ink_core::eval::span_mid(s);
            c.p_spans.narrow(k, s);
        }
        c.derive();
        if eval_interval(tape, &c, p.map(I::point), None).hi < 0.0 {
            continue;
        }
        let Some(i) = (0..b.len()).max_by(|&i, &j| width(&b, i).total_cmp(&width(&b, j))) else { return false };
        let (lo, hi) = b[i].1;
        let mid = ink_core::eval::span_mid((lo, hi));
        if !(lo < mid && mid < hi) {
            return false;
        }
        for half in [(lo, mid), (mid, hi)] {
            let mut next = b.clone();
            next[i].1 = half;
            todo.push(next);
        }
    }
    true
}
