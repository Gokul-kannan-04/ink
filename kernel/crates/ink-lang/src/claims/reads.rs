use super::*;

pub(super) fn bodies_at(v: &ModelView, operands: &[u32], clearance: bool, check: &Check) -> Vec<Vec<String>> {
    if check.status != Status::Fails || operands.is_empty() {
        return Vec::new();
    }
    let (pts, t, params): ([V3; 2], f64, &[(u32, f64)]) = match &check.evidence {
        Evidence::Empty(Proof { verdict: Verdict::Disproven { witness, t, params, .. }, .. }) => ([*witness; 2], *t, params),
        Evidence::Print(ink_kernel::query::PrintProof { verdict: Verdict::Disproven { witness, t, params, .. }, .. }) => ([*witness; 2], *t, params),
        Evidence::ClearanceSearch { verdict: Verdict::Disproven { t, params, .. }, pair: Some((a, b)), .. } => ([*a, *b], *t, params),
        Evidence::Point { at, .. } => ([*at; 2], v.ctx.t, &[]),
        _ => return Vec::new(),
    };
    let mut c = Ctx { t, ..v.ctx.clone() };
    for &(k, x) in params {
        c.params[k as usize] = x;
    }
    let c = c.point();
    let g = &v.doc.g;
    operands
        .iter()
        .enumerate()
        .map(|(i, &f)| {
            let read: Vec<(f64, &String)> = g
                .reachable(&[f])
                .into_iter()
                .filter_map(|n| v.doc.placed_labels.get(&n).map(|l| (n, l)))
                .map(|(n, l)| {
                    let mut out = Vec::new();
                    eval_points(&Tape::new(g, n), &c, &[pts[i]], &mut out);
                    (out[0], l)
                })
                .collect();
            let near = read.iter().map(|x| x.0).fold(f64::INFINITY, f64::min);
            let at = if clearance { near.max(0.0) } else { 0.0 };
            let mut names: Vec<String> = read.into_iter().filter(|x| x.0 <= at).map(|x| x.1.clone()).collect();
            names.sort();
            names.dedup();
            names
        })
        .collect()
}

pub(super) fn terms_at(v: &ModelView, terms: &[(String, u32)], mut c: Ctx) -> Vec<(String, f64)> {
    let nodes: Vec<u32> = terms.iter().map(|t| t.1).collect();
    let moving: Vec<usize> = v.doc.solves_read(&nodes).into_iter().filter(|&i| v.doc.solves[i].on_t).collect();
    if !moving.is_empty()
        && c.t != v.ctx.t
        && let Ok((at, _)) = v.doc.ctx_at(&v.overrides, c.t)
    {
        for k in moving.iter().flat_map(|&i| v.doc.solves[i].owns.clone()) {
            c.params[k] = at.params[k];
        }
    }
    terms.iter().map(|(n, f)| (n.clone(), v.doc.scalar(*f, &c))).collect()
}

pub(super) fn at_one_value(v: &ModelView, nodes: &[u32]) -> String {
    v.doc.at_one_value(&v.ranged_reads(nodes).into_iter().map(|(k, _)| k as usize).collect::<Vec<_>>(), &v.ctx.p_spans)
}

pub fn one_moment_of(v: &ModelView, roots: &[u32]) -> Option<f64> {
    v.unspanned_moment().filter(|_| model_reads_t(v) && reads_t(v, roots)).map(|_| v.ctx.t)
}

pub fn model_reads_t(v: &ModelView) -> bool {
    v.doc.g.nodes.iter().any(|n| matches!(n, ink_core::graph::Node::Var(Var::T))) || v.doc.solves.iter().any(|s| s.on_t)
}

pub fn claims_at_one_moment(v: &mut ModelView) -> Result<Vec<String>, InkError> {
    let list: Vec<(String, Claim, Option<u32>, crate::Scope)> = v.doc.asserts.iter().map(|a| (a.name.clone(), a.claim.clone(), a.bound, a.scope)).collect();
    let mut out = Vec::new();
    for (name, claim, bound, file) in list {
        v.motion_of(file)?;
        let c = v.doc.claim_at(&claim, bound, &v.ctx);
        let roots = v.doc.claim_motion_inputs(&c, bound);
        if one_moment_of(v, &roots).is_some() {
            out.push(format!("claim {name}"));
        }
    }
    Ok(out)
}

pub fn reads_t(v: &ModelView, nodes: &[u32]) -> bool {
    nodes.iter().any(|&f| v.doc.g.depends_on(f, |x| x == Var::T)) || v.doc.solves_read(nodes).iter().any(|&i| v.doc.solves[i].on_t)
}

pub fn moves(v: &ModelView, nodes: &[u32], span: (f64, f64)) -> bool {
    v.doc.solves_read(nodes).iter().any(|&i| v.doc.solves[i].on_t)
        || nodes.iter().filter(|&&f| v.doc.g.depends_on(f, |x| x == Var::T)).any(|&f| !ink_kernel::motion::still(&Tape::new(&v.doc.g, f), &v.ctx, [I::ENTIRE; 3], span))
}

pub(crate) fn in_window(status: Status, whole: bool, evidence: Evidence) -> Check {
    let mut c = checked(status, evidence);
    if !whole && status != Status::Fails {
        if status == Status::Holds {
            (c.status, c.in_window) = (Status::Unknown, Some(status));
        }
        c.unbounded = match &c.evidence {
            Evidence::Empty(proof) | Evidence::Overlaps(proof, _) => !proof.stopped(),
            Evidence::Print(proof) => !proof.stopped(),
            _ => true,
        };
    }
    c
}
