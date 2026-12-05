use super::*;
use ink_kernel::query::Extent;
use ink_kernel::stop::Limit;

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Reach {
    pub lo: V3,
    pub hi: V3,
    pub whole: bool,
    pub stopped: bool,
}

impl Reach {
    pub fn require_whole(&self, target: &str) -> Result<(), InkError> {
        self.check_stopped(target)?;
        if self.whole {
            return Ok(());
        }
        Err(InkError {
            hint: Some("intersect the field with a bounded shape that contains the entire intended part, e.g. (max f (box ...))".into()),
            ..InkError::msg(format!("{target} is not proven bounded: it may extend outside the 1 m window at the origin"))
        })
    }
    pub fn check_stopped(&self, target: &str) -> Result<(), InkError> {
        if self.stopped {
            return Err(InkError::bounds_stopped(target));
        }
        Ok(())
    }
}

impl Doc {
    pub fn domain(&self) -> (V3, V3) {
        DEFAULT_DOMAIN
    }

    pub fn finest(&self) -> f64 {
        let (lo, hi) = self.domain();
        ACCURACY / 2.0 * crate::query::max_extent(lo, hi)
    }

    pub fn reach(&self, f: NodeId, ctx: &Ctx) -> Reach {
        reach_in(&self.g, self.domain(), f, ctx)
    }

    pub fn box_field(&mut self, lo: V3, hi: V3) -> NodeId {
        let vars = [Var::X, Var::Y, Var::Z];
        let mut terms = Vec::new();
        for i in 0..3 {
            let v = self.g.var(vars[i]);
            if lo[i] > f64::NEG_INFINITY {
                let c = self.g.constant(lo[i]);
                terms.push(self.g.sub(c, v));
            }
            if hi[i] < f64::INFINITY {
                let c = self.g.constant(hi[i]);
                terms.push(self.g.sub(v, c));
            }
        }
        self.reduce(BinOp::Max, &terms)
    }

    pub(super) fn box_nodes(&mut self, lo: [NodeId; 3], hi: [NodeId; 3]) -> NodeId {
        let vars = [Var::X, Var::Y, Var::Z];
        let mut terms = Vec::new();
        for i in 0..3 {
            let v = self.g.var(vars[i]);
            terms.push(self.g.sub(lo[i], v));
            terms.push(self.g.sub(v, hi[i]));
        }
        self.reduce(BinOp::Max, &terms)
    }

    pub fn clip(&mut self, f: NodeId, lo: V3, hi: V3) -> NodeId {
        let b = self.box_field(lo, hi);
        self.g.max(f, b)
    }

    pub fn clip_reach(&mut self, f: NodeId, ctx: &Ctx) -> (NodeId, Reach) {
        let r = self.reach(f, ctx);
        (self.clip(f, r.lo, r.hi), r)
    }
}

pub fn reach_in(g: &ink_core::graph::Graph, window: (V3, V3), f: NodeId, ctx: &Ctx) -> Reach {
    reach_of(&std::sync::Arc::new(Tape::new(g, f)), window, ctx)
}

pub fn plane_reach(g: &ink_core::graph::Graph, window: (V3, V3), slab: NodeId, ctx: &Ctx) -> Reach {
    let tape = std::sync::Arc::new(Tape::new(g, slab));
    let limit = Limit::current();
    let r = reach_with_limit(&tape, window, ctx, limit);
    if r.stopped {
        return r;
    }
    let Ok(bounds) = crate::query::bounds_with_limit(&tape, ctx, r.lo, r.hi, limit) else {
        return Reach { whole: false, stopped: true, ..r };
    };
    let (lo, hi) = bounds.map_or((r.lo, r.hi), |b| (b.0, b.1));
    let half = 0.5 * (hi[0] - lo[0]).max(hi[1] - lo[1]);
    Reach { lo: [r.lo[0], r.lo[1], -half], hi: [r.hi[0], r.hi[1], half], ..r }
}

const REACH_PIECES: u32 = 6;

fn extent_in_pieces(tape: &std::sync::Arc<Tape>, ctx: &Ctx, window: (V3, V3), depth: u32, limit: Limit) -> Extent {
    if limit.reached() {
        return Extent::Stopped;
    }
    let ks: Vec<u32> = ctx
        .p_spans
        .iter()
        .filter(|s| !s.derived && s.span.0 < s.span.1 && tape.ssa.iter().any(|i| matches!(i.op, ink_core::tape::Op::Var(Var::Param(k)) if k == s.k)))
        .map(|s| s.k)
        .collect();
    let Some(&k) = ks.iter().max_by(|&&a, &&b| {
        let w = |k: u32| ctx.p_spans.get(k).map_or(0.0, |s| s.1 - s.0);
        w(a).total_cmp(&w(b))
    }) else {
        return Extent::Unbounded;
    };
    if depth == 0 {
        return Extent::Unbounded;
    }
    let (lo, hi) = ctx.p_spans.get(k).expect("a ranged param");
    let m = ink_core::eval::span_mid((lo, hi));
    if !(lo < m && m < hi) {
        return Extent::Unbounded;
    }
    let mut out = Extent::Empty;
    for half in [(lo, m), (m, hi)] {
        let c = ctx.with_param(k, half);
        let e = match crate::query::extent_with_limit(tape, &c, window, limit) {
            Extent::Unbounded => extent_in_pieces(tape, &c, window, depth - 1, limit),
            e => e,
        };
        out = match (out, e) {
            (Extent::Stopped, _) | (_, Extent::Stopped) => return Extent::Stopped,
            (Extent::Unbounded, _) | (_, Extent::Unbounded) => return Extent::Unbounded,
            (Extent::Empty, e) => e,
            (o, Extent::Empty) => o,
            (Extent::Bounded(a, b), Extent::Bounded(c, d)) => {
                let (lo, hi) = ink_core::v3::box_union((a, b), (c, d));
                Extent::Bounded(lo, hi)
            }
        };
    }
    out
}

fn finest_piece_extent(tape: &std::sync::Arc<Tape>, ctx: &Ctx, window: (V3, V3), depth: u32, limit: Limit) -> Extent {
    let mut c = ctx.clone();
    let mut any = false;
    for s in ctx.p_spans.iter().filter(|s| !s.derived && s.span.0 < s.span.1 && tape.ssa.iter().any(|i| matches!(i.op, ink_core::tape::Op::Var(Var::Param(k)) if k == s.k))) {
        let (lo, hi) = s.span;
        c = c.with_param(s.k, (lo, lo + (hi - lo) * 2f64.powi(-(depth as i32))));
        any = true;
    }
    if any { crate::query::extent_with_limit(tape, &c, window, limit) } else { Extent::Unbounded }
}

pub fn reach_of(tape: &std::sync::Arc<Tape>, window: (V3, V3), ctx: &Ctx) -> Reach {
    reach_with_limit(tape, window, ctx, Limit::current())
}

pub(crate) fn reach_with_limit(tape: &std::sync::Arc<Tape>, window: (V3, V3), ctx: &Ctx, limit: Limit) -> Reach {
    let (wlo, whi) = window;
    let extent = match crate::query::extent_with_limit(tape, ctx, window, limit) {
        Extent::Unbounded => match finest_piece_extent(tape, ctx, window, REACH_PIECES, limit) {
            Extent::Empty | Extent::Bounded(..) => extent_in_pieces(tape, ctx, window, REACH_PIECES, limit),
            e => e,
        },
        e => e,
    };
    match extent {
        Extent::Bounded(lo, hi) if (0..3).any(|k| lo[k] < wlo[k] || hi[k] > whi[k]) => Reach { lo, hi, whole: true, stopped: false },
        Extent::Empty | Extent::Bounded(..) => Reach { lo: wlo, hi: whi, whole: true, stopped: false },
        Extent::Unbounded | Extent::Stopped => Reach { lo: wlo, hi: whi, whole: false, stopped: extent == Extent::Stopped },
    }
}
