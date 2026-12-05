use crate::graph::{Var, bin_f64, un_f64};
use crate::interval::I;
use crate::tape::{Op, Tape};

#[derive(Clone, Debug, PartialEq)]
pub struct Ctx {
    pub t: f64,
    pub params: Vec<f64>,
    pub t_span: Option<(f64, f64)>,
    pub p_spans: ParamSpans,
}

impl Ctx {
    pub const fn new(t: f64, params: Vec<f64>) -> Ctx {
        Ctx { t, params, t_span: None, p_spans: ParamSpans::NONE }
    }

    pub fn read_by(&self, tapes: &[&Tape]) -> (Vec<u32>, Vec<std::sync::Arc<dyn Derive>>) {
        let mut read: Vec<u32> = tapes.iter().flat_map(|t| t.params_read()).collect();
        let mut derive = Vec::new();
        for d in self.p_spans.derive.0.iter().rev() {
            if d.owns().iter().any(|k| read.contains(k)) {
                read.extend(d.owns().iter().chain(d.reads()).copied().chain(d.tapes().iter().flat_map(|t| t.params_read())));
                derive.insert(0, d.clone());
            }
        }
        read.sort_unstable();
        read.dedup();
        (read, derive)
    }

    /// Bit for bit: NaN params alike, -0 apart from 0.
    pub(super) fn same(&self, other: &Ctx) -> bool {
        let bits = |a: f64, b: f64| a.to_bits() == b.to_bits();
        let pair = |a: (f64, f64), b: (f64, f64)| bits(a.0, b.0) && bits(a.1, b.1);
        let (p, q) = (&self.p_spans, &other.p_spans);
        bits(self.t, other.t)
            && self.params.len() == other.params.len()
            && self.params.iter().zip(&other.params).all(|(&a, &b)| bits(a, b))
            && match (self.t_span, other.t_span) {
                (None, None) => true,
                (Some(a), Some(b)) => pair(a, b),
                _ => false,
            }
            && p.mask == q.mask
            && p.derive == q.derive
            && p.list.len() == q.list.len()
            && p.list.iter().zip(&q.list).all(|(a, b)| a.k == b.k && a.derived == b.derived && pair(a.span, b.span) && pair(a.band, b.band))
    }

    /// A cached answer is computed from this context and keyed by all of it
    /// (`fingerprint`), so it cannot read what its key leaves out.
    pub fn project(&self, tapes: &[&Tape]) -> Ctx {
        let (keep, derive) = self.read_by(tapes);
        let mut params = vec![f64::NAN; keep.last().map_or(0, |&k| k as usize + 1)];
        for &k in &keep {
            params[k as usize] = self.params.get(k as usize).copied().unwrap_or(f64::NAN);
        }
        let list: Vec<ParamSpan> = self.p_spans.list.iter().filter(|s| keep.binary_search(&s.k).is_ok()).copied().collect();
        let mask = list.iter().fold(0, |m, s| m | 1 << (s.k % 64));
        Ctx { params, p_spans: ParamSpans { mask, list, derive: Derivations(derive) }, ..self.clone() }
    }

    /// False: a derivation is not data, so the answer must not be cached.
    pub fn fingerprint(&self, fp: &mut crate::graph::Fingerprint, names: &crate::tape::Names) -> bool {
        // Every field destructured: one added must be hashed too.
        let Ctx { t, params, t_span, p_spans } = self;
        // `mask` is the bits of `list`'s indices, hashed with them.
        let ParamSpans { mask: _, list, derive } = p_spans;
        fp.word(names.reads_t as u64);
        if names.reads_t {
            fp.f64(*t).word(t_span.is_some() as u64);
            if let Some((a, b)) = t_span {
                fp.f64(*a).f64(*b);
            }
        }
        fp.word(list.len() as u64);
        for &ParamSpan { k, span, band, derived } in list {
            fp.word(k as u64).word(names.param(k) as u64).f64(span.0).f64(span.1).f64(band.0).f64(band.1).word(derived as u64);
        }
        fp.word(names.params().len() as u64);
        names.params().iter().for_each(|&k| _ = fp.f64(params.get(k as usize).copied().unwrap_or(f64::NAN)));
        fp.word(derive.0.len() as u64);
        derive.0.iter().all(|d| {
            fp.word(d.tapes().len() as u64);
            d.tapes().iter().for_each(|t| t.fingerprint(fp, names));
            d.fingerprint(fp, names).map(|code| fp.key(code)).is_some()
        })
    }

    pub fn param(&self, k: u32) -> I {
        match self.p_spans.get(k) {
            Some((lo, hi)) => I::new(lo, hi),
            None => I::point(self.params[k as usize]),
        }
    }

    pub fn in_scope(&self) -> bool {
        self.t_span.is_none_or(|(a, b)| a <= self.t && self.t <= b)
            && self.p_spans.list.iter().all(|s| s.span.0 <= self.params[s.k as usize] && self.params[s.k as usize] <= s.span.1)
    }

    pub fn into_scope(&self) -> Ctx {
        let mut c = self.clone();
        if let Some(s) = c.t_span
            && !(s.0 <= c.t && c.t <= s.1)
        {
            c.t = span_mid(s);
        }
        for s in &self.p_spans.list {
            let v = &mut c.params[s.k as usize];
            if !(s.span.0 <= *v && *v <= s.span.1) {
                *v = span_mid(s.span);
            }
        }
        c.derive();
        c
    }

    pub fn point(&self) -> Ctx {
        let mut c = Ctx { t_span: None, ..self.clone() };
        let outside = self.p_spans.list.iter().any(|s| !s.derived && !(s.span.0..=s.span.1).contains(&self.params[s.k as usize]));
        for s in c.p_spans.list.iter_mut() {
            if !s.derived {
                let v = self.params[s.k as usize];
                s.span = (v, v);
            } else if outside {
                s.span = s.band;
            }
        }
        c.derive();
        c
    }

    pub fn with_param(&self, k: u32, span: (f64, f64)) -> Ctx {
        let mut c = self.clone();
        let mut widened = false;
        if let Some(s) = c.p_spans.list.iter_mut().find(|s| s.k == k) {
            debug_assert!(!s.derived, "a derived param follows the others");
            widened = !(s.span.0 <= span.0 && span.1 <= s.span.1);
            s.span = span;
            c.params[k as usize] = span_mid(span);
        }
        if widened {
            for s in c.p_spans.list.iter_mut().filter(|s| s.derived) {
                s.span = s.band;
            }
        }
        c.derive();
        c
    }

    pub fn with_band(&self, k: u32, band: (f64, f64)) -> Ctx {
        let mut c = self.clone();
        let s = ParamSpan { k, span: band, band, derived: false };
        match c.p_spans.list.iter_mut().find(|s| s.k == k) {
            Some(x) => {
                debug_assert!(!x.derived, "a derived param follows the others");
                *x = s;
            }
            None => {
                c.p_spans.list.push(s);
                c.p_spans.list.sort_by_key(|s| s.k);
                c.p_spans.mask |= 1 << (k % 64);
            }
        }
        if c.params.len() <= k as usize {
            c.params.resize(k as usize + 1, f64::NAN);
        }
        c.params[k as usize] = span_mid(band);
        for s in c.p_spans.list.iter_mut().filter(|s| s.derived) {
            s.span = s.band;
        }
        c.derive();
        c
    }

    pub fn param_mids(&self) -> Ctx {
        let mut c = self.clone();
        for s in c.p_spans.list.iter_mut().filter(|s| !s.derived) {
            let m = span_mid(s.span);
            c.params[s.k as usize] = m;
            s.span = (m, m);
        }
        c.derive();
        c
    }

    pub fn derive(&mut self) {
        if self.p_spans.derive.0.is_empty() {
            return;
        }
        let ds = self.p_spans.derive.clone();
        for d in &ds.0 {
            d.derive(self);
        }
    }
}

/// A ranged param means its value in real numbers even when its span is one
/// value: Tape::fixed's f64 fast path skips it, so a proof and its witness agree.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct ParamSpans {
    mask: u64,
    list: Vec<ParamSpan>,
    derive: Derivations,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ParamSpan {
    pub k: u32,
    pub span: (f64, f64),
    pub band: (f64, f64),
    pub derived: bool,
}

/// What it sets must hold for every value of the params it reads in their spans
/// (outward rounding throughout).
pub trait Derive: Send + Sync {
    fn owns(&self) -> &[u32];
    fn tapes(&self) -> &[Tape] {
        &[]
    }
    /// None: not data, so an answer reading its params is not cached.
    fn fingerprint(&self, _fp: &mut crate::graph::Fingerprint, _names: &crate::tape::Names) -> Option<u128> {
        None
    }
    fn reads(&self) -> &[u32];
    fn derive(&self, ctx: &mut Ctx);
    /// Floats, 0 where unknown: for witness searches only, never for a bound.
    fn rates(&self, ctx: &Ctx) -> Vec<Vec<f64>>;
    fn chains(&self) -> bool {
        false
    }
    fn rate_bounds(&self, _ctx: &Ctx) -> Option<Vec<(I, Vec<I>)>> {
        None
    }
}

#[derive(Clone, Default)]
pub struct Derivations(pub Vec<std::sync::Arc<dyn Derive>>);

impl std::fmt::Debug for Derivations {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "Derivations({})", self.0.len())
    }
}

impl PartialEq for Derivations {
    fn eq(&self, other: &Derivations) -> bool {
        self.0.len() == other.0.len() && self.0.iter().zip(&other.0).all(|(a, b)| std::sync::Arc::ptr_eq(a, b))
    }
}

impl ParamSpans {
    pub const NONE: ParamSpans = ParamSpans { mask: 0, list: Vec::new(), derive: Derivations(Vec::new()) };

    pub fn new(bands: impl IntoIterator<Item = (u32, (f64, f64))>) -> ParamSpans {
        let mut list: Vec<ParamSpan> = bands.into_iter().map(|(k, b)| ParamSpan { k, span: b, band: b, derived: false }).collect();
        list.sort_by_key(|s| s.k);
        list.dedup_by_key(|s| s.k);
        ParamSpans { mask: list.iter().fold(0, |m, s| m | 1 << (s.k % 64)), list, derive: Derivations::default() }
    }

    pub fn derived(self, d: std::sync::Arc<dyn Derive>, bands: &[(u32, (f64, f64))]) -> ParamSpans {
        let mut s = self.with_derived(bands);
        s.derive.0.push(d);
        s
    }

    pub fn with_derived(mut self, bands: &[(u32, (f64, f64))]) -> ParamSpans {
        for &(k, b) in bands {
            assert!(self.get(k).is_none(), "param {k} is ranged already");
            self.list.push(ParamSpan { k, span: b, band: b, derived: true });
            self.mask |= 1 << (k % 64);
        }
        self.list.sort_by_key(|s| s.k);
        self
    }

    pub fn with_band(mut self, k: u32, band: (f64, f64)) -> ParamSpans {
        assert!(self.get(k).is_none(), "param {k} is ranged already");
        self.list.push(ParamSpan { k, span: band, band, derived: false });
        self.mask |= 1 << (k % 64);
        self.list.sort_by_key(|s| s.k);
        self
    }

    pub fn narrow(&mut self, k: u32, span: (f64, f64)) {
        if let Some(s) = self.list.iter_mut().find(|s| s.k == k && !s.derived) {
            (s.span, s.band) = (span, span);
        }
    }

    pub fn set_span(&mut self, k: u32, span: (f64, f64)) {
        if let Some(s) = self.list.iter_mut().find(|s| s.k == k) {
            s.span = span;
        }
    }

    pub fn is_empty(&self) -> bool {
        self.list.is_empty()
    }

    pub fn iter(&self) -> impl Iterator<Item = &ParamSpan> {
        self.list.iter()
    }

    pub fn get(&self, k: u32) -> Option<(f64, f64)> {
        if self.mask & 1 << (k % 64) == 0 {
            return None;
        }
        self.list.iter().find(|s| s.k == k).map(|s| s.span)
    }

    pub fn chained(&self, k: u32) -> Option<&std::sync::Arc<dyn Derive>> {
        if !self.is_derived(k) {
            return None;
        }
        let d = self.derive.0.iter().find(|d| d.owns().contains(&k))?;
        (d.chains() && d.reads().iter().all(|&r| self.get(r).is_some() && !self.is_derived(r))).then_some(d)
    }

    pub fn is_derived(&self, k: u32) -> bool {
        self.mask & 1 << (k % 64) != 0 && self.list.iter().any(|s| s.k == k && s.derived)
    }

    pub fn sources(&self, k: u32) -> Vec<u32> {
        let mut out = Vec::new();
        let mut todo = vec![k];
        while let Some(k) = todo.pop() {
            if !self.is_derived(k) {
                out.push(k);
                continue;
            }
            if let Some(d) = self.derive.0.iter().find(|d| d.owns().contains(&k)) {
                todo.extend(d.reads().iter().copied());
            }
        }
        out.sort_unstable();
        out.dedup();
        out
    }

    pub fn chain(&self, ctx: &Ctx, grad: &mut [f64]) {
        for d in self.derive.0.iter().rev() {
            for (row, &u) in d.rates(ctx).iter().zip(d.owns()) {
                let g = grad[u as usize];
                if g == 0.0 {
                    continue;
                }
                for (&r, &du) in d.reads().iter().zip(row) {
                    grad[r as usize] += g * du;
                }
            }
        }
    }

    pub fn along(&self) -> Vec<u32> {
        let mut ks: Vec<u32> = self.list.iter().map(|s| s.k).collect();
        for d in &self.derive.0 {
            ks.extend(d.owns().iter().chain(d.reads()).copied());
        }
        ks.sort_unstable();
        ks.dedup();
        ks
    }

    pub fn values(&self, params: &[f64]) -> Vec<(u32, f64)> {
        self.list.iter().filter(|s| !s.derived).map(|s| (s.k, params[s.k as usize])).collect()
    }
}

/// Halved before the sum, which cannot overflow: 0.5 (t0 + t1) is infinite for
/// t0 = 1e308, t1 = 1.1e308.
pub fn span_mid((t0, t1): (f64, f64)) -> f64 {
    I { lo: t0, hi: t1 }.mid()
}

pub(super) fn input_at(ctx: &Ctx, var: Var, at: f64) -> Ctx {
    let mut c = ctx.clone();
    match var {
        Var::T => (c.t, c.t_span) = (at, None),
        Var::Param(k) => {
            c.params[k as usize] = at;
            c.p_spans.list.iter_mut().filter(|s| s.k == k).for_each(|s| s.span = (at, at));
        }
        _ => unreachable!("an input of the scope"),
    }
    c
}

pub const MAX_INPUTS: usize = 8;

#[derive(Clone, Debug, Default, PartialEq)]
pub struct Inputs {
    pub t: bool,
    pub params: Vec<u32>,
}

impl Inputs {
    pub fn of<'a>(tapes: impl IntoIterator<Item = &'a Tape>, ctx: &Ctx) -> Inputs {
        let mut all = Inputs::read(tapes, ctx);
        all.params.truncate(MAX_INPUTS - all.t as usize);
        all
    }

    pub(super) fn read<'a>(tapes: impl IntoIterator<Item = &'a Tape>, ctx: &Ctx) -> Inputs {
        let spans_t = ctx.t_span.is_some_and(|(a, b)| a < b);
        let (mut t, mut params) = (false, Vec::new());
        if spans_t || !ctx.p_spans.is_empty() {
            let mut stack: Vec<&Tape> = tapes.into_iter().collect();
            let mut seen = Vec::new();
            while let Some(tape) = stack.pop() {
                let ptr = tape as *const Tape;
                if seen.contains(&ptr) {
                    continue;
                }
                seen.push(ptr);
                for ins in &tape.ssa {
                    match ins.op {
                        Op::Var(Var::T) => t |= spans_t,
                        Op::Var(Var::Param(k)) if ctx.p_spans.get(k).is_some() => match ctx.p_spans.chained(k).filter(|d| rated(d.as_ref(), ctx).is_some()) {
                            Some(d) => params.extend(d.reads()),
                            None => params.push(k),
                        },
                        Op::CornerReach(fa, fb) => {
                            stack.push(&tape.forms[fa as usize]);
                            stack.push(&tape.forms[fb as usize]);
                        }
                        _ => {}
                    }
                }
            }
            params.sort_unstable();
            params.dedup();
        }
        Inputs { t, params }
    }

    pub(super) fn passes(&self) -> Vec<Inputs> {
        let first = MAX_INPUTS - self.t as usize;
        let mut out = vec![Inputs { t: self.t, params: self.params.iter().copied().take(first).collect() }];
        out.extend(self.params.get(first..).unwrap_or(&[]).chunks(MAX_INPUTS).map(|c| Inputs { t: false, params: c.to_vec() }));
        out.retain(|x| !x.is_empty());
        out
    }

    pub fn len(&self) -> usize {
        self.t as usize + self.params.len()
    }

    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    pub(super) fn axis(&self, v: Var) -> Option<usize> {
        match v {
            Var::T if self.t => Some(0),
            Var::Param(k) => self.params.iter().position(|&p| p == k).map(|j| j + self.t as usize),
            _ => None,
        }
    }

    pub(super) fn centre(&self, ctx: &Ctx) -> Ctx {
        let mut c = ctx.clone();
        if self.t
            && let Some(s) = c.t_span.take()
        {
            c.t = span_mid(s);
        }
        for s in c.p_spans.list.iter_mut().filter(|s| self.params.contains(&s.k)) {
            let m = span_mid(s.span);
            s.span = (m, m);
            c.params[s.k as usize] = m;
        }
        c
    }

    /// Rounded up: the centre may round to one end of a narrow span.
    pub fn half_widths(&self, ctx: &Ctx) -> [f64; MAX_INPUTS] {
        let hw = |s: (f64, f64)| {
            let m = span_mid(s);
            (s.1 - m).max(m - s.0).next_up()
        };
        let t = self.t.then(|| hw(ctx.t_span.expect("a time span")));
        let mut out = [0.0; MAX_INPUTS];
        for (o, h) in out.iter_mut().zip(t.into_iter().chain(self.params.iter().map(|&k| hw(ctx.p_spans.get(k).expect("a ranged param"))))) {
            *o = h;
        }
        out
    }
}

pub(super) fn rated(d: &dyn Derive, ctx: &Ctx) -> Option<Vec<(I, Vec<I>)>> {
    d.rate_bounds(ctx).filter(|b| b.iter().flat_map(|x| &x.1).all(|r| r.is_finite()))
}

/// Iterative so deep constant chains cannot overflow a worker thread's stack.
pub(super) fn eval_fixed(tape: &Tape, ctx: &Ctx, i: usize, memo: &mut std::collections::HashMap<usize, f64>, mut budget: Option<&mut usize>) -> Option<f64> {
    if let Some(&x) = memo.get(&i) {
        return Some(x);
    }
    let mut stack = vec![(i, false)];
    while let Some((j, ready)) = stack.pop() {
        if memo.contains_key(&j) {
            continue;
        }
        let ins = tape.ssa[j];
        if ready {
            let x = fixed_value(&ins, |a| memo[&(a as usize)], ctx);
            memo.insert(j, x);
        } else {
            if let Some(b) = budget.as_deref_mut() {
                *b = b.checked_sub(1)?;
            }
            stack.push((j, true));
            let (args, na) = ins.args();
            for &a in args[..na].iter().rev() {
                if !memo.contains_key(&(a as usize)) {
                    stack.push((a as usize, false));
                }
            }
        }
    }
    Some(memo[&i])
}

/// A param sharing only a ranged one's pmask bit (64 apart) stays in floats.
#[inline]
pub(crate) fn fixed(tape: &Tape, ctx: &Ctx, i: usize) -> bool {
    tape.fixed[i] && (tape.pmask[i] & ctx.p_spans.mask == 0 || tape.params_of(i).iter().all(|&k| ctx.p_spans.get(k).is_none()))
}

/// Params are fixed per query, so such an expression's bound is this point, not
/// an enclosure widening through long chains (or atan2 and floor near a cut).
pub(crate) fn fixed_value(ins: &crate::tape::Ins, arg: impl Fn(u32) -> f64, ctx: &Ctx) -> f64 {
    match ins.op {
        Op::Const(v) => v,
        Op::Var(Var::Param(p)) => ctx.params[p as usize],
        Op::Un(op) => un_f64(op, arg(ins.a)),
        Op::Bin(op) => bin_f64(op, arg(ins.a), arg(ins.b)),
        Op::Select => {
            if arg(ins.a) < 0.0 {
                arg(ins.b)
            } else {
                arg(ins.c)
            }
        }
        _ => arg(ins.a),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::graph::{Graph, UnOp, Var};

    #[test]
    fn eval_fixed_handles_deep_chain_without_stack_overflow() {
        let mut g = Graph::new();
        let mut cur = g.var(Var::Param(0));
        let mut want = 0.75_f64;
        for step in 0..20_000 {
            if step % 2 == 0 {
                cur = g.un(UnOp::Sin, cur);
                want = want.sin();
            } else {
                cur = g.un(UnOp::Cos, cur);
                want = want.cos();
            }
        }
        let tape = Tape::new(&g, cur);
        let ctx = Ctx::new(0.0, vec![0.75]);
        let handle = std::thread::Builder::new()
            .stack_size(2 * 1024 * 1024)
            .spawn(move || {
                let mut memo = std::collections::HashMap::new();
                eval_fixed(&tape, &ctx, tape.ssa.len() - 1, &mut memo, None)
            })
            .expect("spawn 2 MiB test thread");
        let got = handle.join().expect("deep chain must not overflow stack").expect("value");
        assert_eq!(got.to_bits(), want.to_bits());
    }
}
