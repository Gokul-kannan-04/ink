use ink_core::graph::{NodeId, Var};
use ink_lang::sexp::Sexp;
use ink_lang::{InkError, Joint, Quantity, Reader};
use std::any::Any;
use std::rc::Rc;
use std::sync::Arc;

#[derive(Clone)]
pub struct EffortLimits {
    pub lo: NodeId,
    pub hi: NodeId,
    pub accuracy: Option<f64>,
    pub file: Rc<str>,
    pub scope: ink_lang::Scope,
    pub line: u32,
    pub declared_at: String,
    pub claimed: bool,
}

#[derive(Clone)]
pub struct Stiffness {
    pub k: NodeId,
    pub site: String,
}

struct KeptEffort {
    declared_at: String,
    lo: NodeId,
    hi: NodeId,
    accuracy: Option<f64>,
    claimed: bool,
}

pub fn effort(j: &Joint) -> Option<EffortLimits> {
    let c = j.clauses.iter().find(|c| c.package == "dynamics" && matches!(c.head, "effort-limits" | "actuator"))?;
    let e = c.kept.downcast_ref::<KeptEffort>()?;
    Some(EffortLimits { lo: e.lo, hi: e.hi, accuracy: e.accuracy, file: c.file.clone(), scope: c.scope, line: c.line, declared_at: e.declared_at.clone(), claimed: e.claimed })
}

pub fn stiffness(j: &Joint) -> Option<&Stiffness> {
    j.clause::<Stiffness>("stiffness")
}

pub fn read(r: &mut Reader, c: &Sexp, head: &str, args: &[Sexp]) -> Result<Arc<dyn Any + Send + Sync>, InkError> {
    let turn = r.motion().expect("a joint clause is read with its motion");
    if head == "stiffness" {
        let [k] = args else { return Err(r.err(c, "usage: (stiffness K), K N*mm per radian a turn, N per mm a slide")) };
        let (q, what) = if turn { (Quantity::Torque, "a turn's stiffness, a torque per radian") } else { (Quantity::Stiffness, "a slide's stiffness") };
        let n = r.field_of(k, q, what)?;
        if r.graph().depends_on(n, |v| matches!(v, Var::X | Var::Y | Var::Z | Var::T)) {
            return Err(r.err(c, "a joint's stiffness is a number or a field of params, not of x y z or t"));
        }
        return Ok(Arc::new(Stiffness { k: n, site: r.site(c) }));
    }
    let claimed = head == "effort-limits";
    let usage = if claimed {
        "usage: (effort-limits LO HI [(accuracy x)])"
    } else {
        "usage: (actuator [LO HI]): the joint is driven, and the solver works out the effort it supplies; LO HI, what it can give, which no claim holds \
         ((effort-limits LO HI) claims it)"
    };
    if !claimed && args.is_empty() {
        let (lo, hi) = (r.graph().constant(f64::NEG_INFINITY), r.graph().constant(f64::INFINITY));
        return Ok(Arc::new(KeptEffort { lo, hi, accuracy: None, declared_at: r.site(c), claimed }));
    }
    let [lo, hi, tol @ ..] = args else { return Err(r.err(c, usage)) };
    if tol.len() > usize::from(claimed) {
        return Err(r.err(c, usage));
    }
    let q = if turn { Quantity::Torque } else { Quantity::Force };
    let (l, h) = (r.field_of(lo, q, head)?, r.field_of(hi, q, head)?);
    let space = |v: Var| matches!(v, Var::X | Var::Y | Var::Z);
    if r.graph().depends_on(l, space) || r.graph().depends_on(h, space) {
        return Err(r.err(c, format!("an actuator's limits ({head}) are fields of params and t (the drive's rate), not of x y z")));
    }
    if let (Some(a), Some(b)) = (r.graph().as_const(l), r.graph().as_const(h))
        && a > b
    {
        return Err(r.err(c, format!("{head} {a} > {b}: write ({head} LO HI) with LO <= HI")));
    }
    let accuracy = tol.first().map(|t| r.accuracy(t, Some(q))).transpose()?;
    Ok(Arc::new(KeptEffort { lo: l, hi: h, accuracy, declared_at: r.site(c), claimed }))
}
