use crate::query::{self, Verdict};
use crate::scope::{self, At};
use crate::search;
use ink_core::V3;
use ink_core::eval::{Ctx, eval_interval, eval_interval_cases, eval_interval_scope, eval_point, span_mid};
use ink_core::graph::Fingerprint;
use ink_core::interval::I;
use ink_core::tape::Tape;
use std::sync::Arc;

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ProofOptions {
    pub res: Option<f64>,
    pub finest: f64,
    pub depth: u32,
    pub tol: f64,
    pub boxes: usize,
}

impl ProofOptions {
    pub fn fingerprint(&self, fp: &mut Fingerprint) {
        let ProofOptions { res, finest, depth, tol, boxes } = *self;
        fp.f64(res.unwrap_or(-1.0)).word(res.is_some() as u64).f64(finest).word(depth as u64).f64(tol).word(boxes as u64);
    }

    pub fn floor(&self) -> f64 {
        if self.tol > 0.0 { (0.5 * self.tol).max(self.finest) } else { self.finest }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub enum Status {
    Proven,
    Disproven,
    Unknown,
}

pub use crate::query::Proof;

impl Proof {
    pub fn status(&self) -> Status {
        match self.verdict {
            Verdict::Proven => Status::Proven,
            Verdict::Disproven { .. } => Status::Disproven,
            Verdict::Unknown { .. } => Status::Unknown,
        }
    }

    pub fn stopped(&self) -> bool {
        matches!(self.verdict, Verdict::Unknown { ended: query::Ended::Stopped, .. })
    }

    pub fn disproven(&self) -> bool {
        matches!(self.verdict, Verdict::Disproven { .. })
    }

    pub fn exact(&self) -> bool {
        matches!(self.verdict, Verdict::Proven) && self.exact
    }
}

pub fn prove(tape: &Arc<Tape>, ctx: &Ctx, lo: V3, hi: V3, opts: &ProofOptions) -> Proof {
    prove_except(tape, None, ctx, lo, hi, opts)
}

pub fn prove_except(tape: &Arc<Tape>, except: Option<&query::Except>, ctx: &Ctx, lo: V3, hi: V3, opts: &ProofOptions) -> Proof {
    let tapes = asked(tape, except);
    let (key, projected) = crate::cache::ask_region(crate::code(), "prove", &tapes, ctx, (lo, hi), |fp| opts.fingerprint(fp));
    let p = crate::cache::answer_if(key, || prove_now(tape, except, &projected, lo, hi, opts), |p| !p.stopped());
    Proof { verdict: query::at_moment(p.verdict, ctx, &[tape]), ..p }
}

fn asked<'a>(tape: &'a Tape, except: Option<&'a query::Except>) -> Vec<&'a Tape> {
    std::iter::once(tape).chain(except.into_iter().flat_map(|e| [&*e.a, &*e.b])).collect()
}

pub fn prove_key(tape: &Tape, except: Option<&query::Except>, ctx: &Ctx, lo: V3, hi: V3, opts: &ProofOptions) -> Option<u128> {
    crate::cache::ask_region(crate::code(), "prove", &asked(tape, except), ctx, (lo, hi), |fp| opts.fingerprint(fp)).0
}

fn prove_now(tape: &Arc<Tape>, except: Option<&query::Except>, ctx: &Ctx, lo: V3, hi: V3, opts: &ProofOptions) -> Proof {
    let tape = &query::focus(tape, ctx, lo, hi);
    let e = except.map(|e| query::Except { a: query::focus(&e.a, ctx, lo, hi), b: query::focus(&e.b, ctx, lo, hi) });
    query::prove_empty_within(tape, e.as_ref(), ctx, lo, hi, opts.res, opts.floor(), opts.tol, opts.boxes)
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Cmp {
    Lt,
    Le,
    Gt,
    Ge,
}

impl Cmp {
    pub fn holds(self, v: f64, bound: f64) -> bool {
        match self {
            Cmp::Lt => v < bound,
            Cmp::Le => v <= bound,
            Cmp::Gt => v > bound,
            Cmp::Ge => v >= bound,
        }
    }

    pub fn holds_on(self, iv: I, bound: f64) -> bool {
        match self {
            Cmp::Lt => iv.hi < bound,
            Cmp::Le => iv.hi <= bound,
            Cmp::Gt => iv.lo > bound,
            Cmp::Ge => iv.lo >= bound,
        }
    }

    pub fn fails_on(self, iv: I, bound: f64) -> bool {
        match self {
            Cmp::Lt => iv.lo >= bound,
            Cmp::Le => iv.lo > bound,
            Cmp::Gt => iv.hi <= bound,
            Cmp::Ge => iv.hi < bound,
        }
    }
}

/// Holds where the value moved `tol` toward holding compares so; enclosures move outward, so both answers are sound.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Comparison {
    pub cmp: Cmp,
    pub bound: f64,
    pub tol: f64,
}

impl Comparison {
    pub fn exact(cmp: Cmp, bound: f64) -> Comparison {
        Comparison { cmp, bound, tol: 0.0 }
    }

    fn eased(self, iv: I) -> I {
        if self.tol == 0.0 {
            return iv;
        }
        let by = match self.cmp {
            Cmp::Lt | Cmp::Le => -self.tol,
            Cmp::Gt | Cmp::Ge => self.tol,
        };
        ink_core::interval::add_o(iv, I::point(by))
    }

    pub fn holds_on(self, iv: I) -> bool {
        self.cmp.holds_on(self.eased(iv), self.bound)
    }

    pub fn fails_on(self, iv: I) -> bool {
        self.cmp.fails_on(self.eased(iv), self.bound)
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct ValueSpan {
    pub status: Status,
    pub range: (f64, f64),
    pub witness: Option<(At, f64)>,
    pub witness_bounds: Option<I>,
    pub pieces: usize,
    pub ended: Option<query::Ended>,
    pub hunt: Option<search::Hunt>,
    pub halvings: u32,
}

pub fn value_span(tape: &Tape, ctx: &Ctx, at: V3, c: Comparison, opts: &ProofOptions) -> ValueSpan {
    assert!(!ctx.p_spans.is_empty() || ctx.t_span.is_some(), "a scope beyond space");
    let q = ValueOver { tape, at, c, splits: 4 * opts.depth };
    let p = search::Precision { finest: 0.0, splits: q.splits, maps: false, closing: false };
    let mut s = search::Search::new(&q, vec![search::Node { b: at.map(I::point), ctx: Arc::new(ctx.clone()), state: () }], p);
    let mut outcome = s.finish(&q, usize::MAX);
    if matches!(&outcome, search::Outcome::Unknown(u) if !u.stopped()) {
        s.hunt();
        outcome = s.finish(&q, opts.boxes);
    }
    let iv = eval_interval_scope(tape, ctx, at.map(I::point), None);
    let (range, pieces) = ((iv.lo, iv.hi), s.tested());
    let (status, witness, ended, hunt) = match outcome {
        search::Outcome::Proven => (Status::Proven, None, None, None),
        search::Outcome::Found(w) => (Status::Disproven, Some(w), None, None),
        search::Outcome::Unknown(u) => (Status::Unknown, None, Some(u.ended), u.hunt),
    };
    let witness_bounds = witness.as_ref().map(|w| w.2);
    let witness = witness.map(|(at, v, _)| (at, v));
    ValueSpan { status, range, witness, witness_bounds, pieces, ended, hunt, halvings: q.splits }
}

struct ValueOver<'a> {
    tape: &'a Tape,
    at: V3,
    c: Comparison,
    splits: u32,
}

impl search::Question for ValueOver<'_> {
    type State = ();
    type Witness = (At, f64, I);

    fn test(&self, n: &search::Node<()>) -> search::Test<(), (At, f64, I)> {
        let (piece, origin) = (&*n.ctx, n.b);
        let iv = eval_interval_scope(self.tape, piece, origin, None);
        if self.c.holds_on(iv) || self.c.holds_on(eval_interval_cases(self.tape, piece, origin)) {
            return search::Test::Settled;
        }
        let spans_t = scope::spans_t(self.tape, piece);
        let centre = scope::middle(piece, spans_t);
        let there = eval_interval(self.tape, &centre, origin, None);
        if self.c.fails_on(there) {
            let v = eval_point(self.tape, &centre, self.at).max(there.lo).min(there.hi);
            return search::Test::Found((At::of(&centre), v, there));
        }
        let t = match piece.t_span.filter(|_| spans_t) {
            Some(s) => {
                let v = eval_interval_scope(self.tape, &Ctx { t: span_mid(s), t_span: None, ..piece.clone() }, origin, None);
                ((iv.hi - iv.lo) - (v.hi - v.lo)).max(f64::MIN_POSITIVE)
            }
            None => 0.0,
        };
        let params = scope::halvable(&scope::read_params(self.tape, piece), piece, self.splits)
            .into_iter()
            .map(|k| {
                let m = span_mid(piece.p_spans.get(k).expect("a ranged param"));
                let v = eval_interval_scope(self.tape, &piece.with_param(k, (m, m)), origin, None);
                (k, ((iv.hi - iv.lo) - (v.hi - v.lo)).max(f64::MIN_POSITIVE))
            })
            .collect();
        search::Test::Open { bound: 0.0, smear: search::Smear { t, params, ..Default::default() }, state: () }
    }

    fn seek(&self, _: &search::Node<()>) -> Option<(At, f64, I)> {
        None
    }
}
