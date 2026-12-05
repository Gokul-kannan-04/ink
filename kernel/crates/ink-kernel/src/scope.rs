use ink_core::eval::{Ctx, span_mid};
use ink_core::graph::Var;
use ink_core::tape::{Op, Tape};

pub const PARAM_SPLITS: u32 = 8;

#[derive(Clone, Debug, Default, PartialEq)]
pub struct At {
    pub t: f64,
    pub params: Vec<(u32, f64)>,
}

impl At {
    pub fn of(ctx: &Ctx) -> At {
        At { t: ctx.t, params: ctx.p_spans.values(&ctx.params) }
    }
}

pub fn read_params(tape: &Tape, ctx: &Ctx) -> Vec<u32> {
    if ctx.p_spans.is_empty() {
        return Vec::new();
    }
    let mut ks: Vec<u32> = tape
        .ssa
        .iter()
        .filter_map(|i| match i.op {
            Op::Var(Var::Param(k)) if ctx.p_spans.get(k).is_some() => Some(k),
            _ => None,
        })
        .flat_map(|k| ctx.p_spans.sources(k))
        .collect();
    ks.sort_unstable();
    ks.dedup();
    ks
}

pub fn can_halve(span: (f64, f64), whole: (f64, f64), depth: u32) -> bool {
    let m = span_mid(span);
    span.0 < m && m < span.1 && (span.1 - span.0) * 2f64.powi(depth as i32) > whole.1 - whole.0
}

pub fn spans_t(tape: &Tape, ctx: &Ctx) -> bool {
    ctx.t_span.is_some_and(|s| s.0 < span_mid(s) && span_mid(s) < s.1) && tape.ssa.iter().any(|i| matches!(i.op, Op::Var(Var::T)))
}

pub fn middle(ctx: &Ctx, t: bool) -> Ctx {
    let c = ctx.param_mids();
    match ctx.t_span.filter(|_| t) {
        Some(s) => Ctx { t: span_mid(s), t_span: None, ..c },
        None => c,
    }
}

pub fn splittable(tape: &Tape, ctx: &Ctx, depth: u32) -> Vec<u32> {
    halvable(&read_params(tape, ctx), ctx, depth)
}

pub fn halvable(ks: &[u32], ctx: &Ctx, depth: u32) -> Vec<u32> {
    ks.iter().copied().filter(|&k| ctx.p_spans.iter().any(|s| s.k == k && can_halve(s.span, s.band, depth))).collect()
}

pub fn halvings(ctx: &Ctx, k: u32) -> f64 {
    let s = ctx.p_spans.iter().find(|s| s.k == k).expect("a ranged param");
    ((s.band.1 - s.band.0) / (s.span.1 - s.span.0)).log2()
}

pub fn halves(ctx: &Ctx, k: u32) -> (Ctx, Ctx) {
    let (lo, hi) = ctx.p_spans.get(k).expect("a ranged param");
    let m = span_mid((lo, hi));
    (ctx.with_param(k, (lo, m)), ctx.with_param(k, (m, hi)))
}

pub fn pushed(tapes: &[&Tape], ctx: &Ctx, p: ink_core::V3) -> Option<(Ctx, Vec<f64>)> {
    if ctx.p_spans.iter().all(|s| s.derived) {
        return None;
    }
    let mut c = ctx.clone();
    let mut moved = false;
    let duals = |c: &Ctx| -> Vec<Vec<f64>> {
        tapes
            .iter()
            .map(|t| {
                let mut d = ink_core::eval::eval_dual_ranged(t, c, p);
                c.p_spans.chain(c, &mut d[5..]);
                d
            })
            .collect()
    };
    let mut ds = duals(&c);
    let end = |span: (f64, f64), dk: f64| {
        if dk > 0.0 {
            Some(span.0)
        } else if dk < 0.0 {
            Some(span.1)
        } else {
            None
        }
    };
    for _ in 0..=ctx.p_spans.iter().count() {
        let mut again = false;
        for s in ctx.p_spans.iter().filter(|s| !s.derived) {
            let Some(v) = end(s.span, ds.iter().map(|d| d[5 + s.k as usize]).sum()) else { continue };
            again |= v != c.params[s.k as usize];
            c.params[s.k as usize] = v;
        }
        if !again {
            break;
        }
        moved = true;
        c.derive();
        ds = duals(&c);
    }
    moved.then(|| (c, ds.iter().map(|d| d[0]).collect()))
}

pub fn groups(tape: &Tape, ctx: &Ctx, ps: &[u32]) -> Vec<(Vec<u32>, Tape)> {
    if ps.len() < 2 || ps.len() > 64 || tape.forms.iter().any(|f| !f.params_read().is_empty()) {
        return Vec::new();
    }
    let bit = |k: u32| ps.iter().position(|&p| p == k).map_or(0u64, |j| 1 << j);
    let mut reads = vec![0u64; tape.ssa.len()];
    for i in 0..tape.ssa.len() {
        reads[i] = match tape.ssa[i].op {
            Op::Var(Var::Param(k)) if ctx.p_spans.get(k).is_some() => ctx.p_spans.sources(k).into_iter().fold(0, |m, k| m | bit(k)),
            _ => {
                let (args, m) = Tape::reads(&tape.ssa, i);
                args[..m].iter().fold(0, |r, &a| r | reads[a as usize])
            }
        };
    }
    let mut groups: Vec<(u64, Vec<(usize, bool)>)> = Vec::new();
    for (i, up, _) in tape.conjuncts() {
        let mut g = (reads[i], vec![(i, up)]);
        if g.0 == 0 {
            continue;
        }
        while let Some(j) = groups.iter().position(|h| h.0 & g.0 != 0) {
            let h = groups.swap_remove(j);
            g.0 |= h.0;
            g.1.extend(h.1);
        }
        groups.push(g);
    }
    if groups.len() < 2 {
        return Vec::new();
    }
    groups.sort_unstable_by_key(|g| g.0.trailing_zeros());
    groups.into_iter().map(|(mask, terms)| ((0..ps.len()).filter(|&j| mask >> j & 1 == 1).map(|j| ps[j]).collect(), tape.cone_terms(&terms))).collect()
}
