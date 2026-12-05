use super::*;

pub(super) const DRIVE: &str = "searched over one period of the drive every read of t passes through (each shape turned with it repeating by its own turn symmetry): that period's angles stand for every moment";

pub(super) struct Drive {
    pub(super) node: u32,
    pub(super) window: (f64, f64),
    pub(super) slack: f64,
    #[cfg_attr(not(test), expect(dead_code))]
    pub(super) travel: f64,
}

pub(crate) struct DriveWitness {
    pub node: u32,
    pub k: u32,
    pub span: (f64, f64),
    pub scope: Ctx,
    pub world: Option<[u32; 3]>,
    pub tol: f64,
    pub charge: f64,
}

impl DriveWitness {
    pub(super) fn confirmed(&self, v: &mut ModelView, claim: &Claim, bound: Option<u32>, mut e: Evidence) -> Option<Evidence> {
        let (target, scope) = {
            let (params, _) = witness_at(&mut e)?;
            let target = params.iter().find(|p| p.0 == self.k)?.1;
            let mut scope = self.scope.into_scope();
            for &(k, x) in params.iter().filter(|p| p.0 != self.k) {
                let (lo, hi) = scope.p_spans.get(k)?;
                if !(lo..=hi).contains(&x) {
                    return None;
                }
                scope.params[k as usize] = x;
            }
            (target, scope.point())
        };
        let roots: Vec<_> = v.doc.claim_roots(claim).into_iter().chain(bound).collect();
        let read = v.doc.params_read(&roots);
        let bands = v.at_point(self.scope.clone(), |v| claims::error_bands(v, &roots));
        if !bands.0.is_empty() || !bands.1.is_empty() || v.doc.allowances.iter().any(|&(k, w)| w != 0.0 && read.contains(&k)) {
            return None;
        }
        let tape = Tape::new(&v.doc.g, self.node);
        if let Claim::Value(f, cmp, limit) = *claim {
            let (f, limit) = bound.map_or((f, limit), |b| (v.doc.g.sub(f, b), 0.0));
            let value = Tape::new(&v.doc.g, f);
            let cmp = ink_kernel::ranged::Comparison { cmp, bound: limit, tol: self.tol };
            let origin = [interval::I::point(0.0); 3];
            let Evidence::ValueSpan(proof) = &mut e else { return None };
            let (mut at, shown) = invert_drive(&tape, scope, self.span, target, |ctx| {
                let shown = ink_core::eval::eval_interval(&value, ctx, origin, None);
                cmp.fails_on(shown).then_some((ink_kernel::scope::At::of(ctx), shown))
            })?;
            at.params.iter_mut().find(|p| p.0 == self.k)?.1 = at.t;
            proof.witness = Some((at, shown.mid()));
            proof.witness_bounds = Some(shown);
            let over = Ctx { t: ink_core::eval::span_mid(self.span), t_span: Some(self.span), ..self.scope.clone() };
            let range = ink_core::eval::eval_interval_scope(&value, &over, origin, None);
            proof.range = (range.lo, range.hi);
            return Some(e);
        }
        let world = self.world.unwrap_or_else(|| [Var::X, Var::Y, Var::Z].map(|x| v.doc.g.var(x)));
        let frame = v.at_point(self.scope.clone(), |v| Frame::new(v, claim, world, self.k, self.span, self.tol, self.charge))?;
        invert_drive(&tape, scope, self.span, target, |ctx| {
            let (params, t) = witness_at(&mut e)?;
            params.iter_mut().find(|p| p.0 == self.k)?.1 = ctx.t;
            *t = ctx.t;
            frame.confirmed(v, e.clone())
        })
    }
}

fn witness_at(e: &mut Evidence) -> Option<(&mut Vec<(u32, f64)>, &mut f64)> {
    use ink_kernel::query::Verdict;
    match e {
        Evidence::Empty(Found { verdict, .. }) | Evidence::Overlaps(Found { verdict, .. }, _) | Evidence::ClearanceSearch { verdict, .. } => {
            let Verdict::Disproven { params, t, .. } = verdict else { return None };
            Some((params, t))
        }
        Evidence::Touches { overlap, gap } => witness_at(overlap).or_else(|| witness_at(gap)),
        Evidence::ValueSpan(p) => p.witness.as_mut().map(|(at, _)| (&mut at.params, &mut at.t)),
        _ => None,
    }
}

// Outward enclosure only proposes a candidate moment; `confirm` must verify the witness there.
fn invert_drive<T>(tape: &Tape, mut ctx: Ctx, span: (f64, f64), target: f64, mut confirm: impl FnMut(&Ctx) -> Option<T>) -> Option<T> {
    let origin = [interval::I::point(0.0); 3];
    let mut todo = vec![span];
    let mut confirmations = 0;
    for _ in 0..256 {
        if ink_kernel::stop::reached() || confirmations >= 4 {
            break;
        }
        let (lo, hi) = todo.pop()?;
        let mid = ink_core::eval::span_mid((lo, hi));
        (ctx.t, ctx.t_span) = (mid, Some((lo, hi)));
        if !ink_core::eval::eval_interval_scope(tape, &ctx, origin, None).contains(target) {
            continue;
        }
        if !(lo < mid && mid < hi) {
            for t in [lo, hi] {
                (ctx.t, ctx.t_span) = (t, Some((t, t)));
                confirmations += 1;
                if let Some(answer) = confirm(&ctx) {
                    return Some(answer);
                }
            }
            continue;
        }
        ctx.t_span = Some((mid, mid));
        if ink_core::eval::eval_interval(tape, &ctx, origin, None).contains(target) {
            confirmations += 1;
            if let Some(answer) = confirm(&ctx) {
                return Some(answer);
            }
        }
        todo.extend([(mid, hi), (lo, mid)]);
    }
    None
}

fn xy_radius(lo: V3, hi: V3) -> f64 {
    lo[0].abs().max(hi[0].abs()).hypot(lo[1].abs().max(hi[1].abs())).next_up()
}

pub(super) fn drive(v: &mut ModelView, roots: &[u32], span: (f64, f64), k: u32) -> Option<Drive> {
    use ink_core::symmetry::{Order, turn_symmetry};
    let tries = tries(v, roots, k)?;
    let g = &v.doc.g;
    let reached: std::collections::HashSet<u32> = g.reachable(roots).into_iter().collect();
    let moving = |n: u32| g.depends_on(n, |x| x == Var::T);
    let placed: Vec<(u32, crate::Placed)> = v
        .doc
        .placements()
        .into_iter()
        .filter(|(w, p)| reached.contains(w) && p.at.r.iter().flatten().chain(&p.at.t).any(|&n| moving(n)) && !g.depends_on(p.shape, |x| x == Var::T))
        .collect();
    let mut shapes = Vec::new();
    for (w, p) in placed {
        if ink_kernel::stop::reached() {
            return None;
        }
        let sym = turn_symmetry(&v.doc.g, p.shape);
        if sym.order != Order::Of(1) {
            shapes.push((w, p, sym));
        }
    }
    let g = &v.doc.g;
    let every: Vec<(u32, crate::Placed)> = v.doc.placements().into_iter().filter(|(w, p)| reached.contains(w) && !g.depends_on(p.shape, |x| x == Var::T)).collect();
    let every: Vec<(u32, crate::Placed, ink_core::symmetry::Symmetry)> = every.into_iter().map(|(w, p)| (w, p, turn_symmetry(&v.doc.g, p.shape))).collect();
    for d in tries {
        if ink_kernel::stop::reached() {
            return None;
        }
        let found = through(v, roots, &shapes, d, span, k).or_else(|| carried_round(v, roots, &every, d, span, k));
        if let Some(x) = found {
            return (!ink_kernel::stop::reached()).then_some(x);
        }
    }
    None
}

struct DriveParam {
    tn: u32,
    by: std::collections::HashMap<u32, u32>,
    range: interval::I,
    ctx: Ctx,
}

fn drive_param(v: &mut ModelView, d: u32, span: (f64, f64), k: u32) -> Option<DriveParam> {
    let tn = v.doc.g.var(Var::T);
    let a = v.doc.g.var(Var::Param(k));
    let by: std::collections::HashMap<u32, u32> = [(d, a)].into();
    let over = Ctx { t: ink_core::eval::span_mid(span), t_span: Some(span), ..v.ctx.clone() };
    let range = ink_core::eval::eval_interval_scope(&Tape::new(&v.doc.g, d), &over, [interval::I::point(0.0); 3], None);
    if !(range.lo.is_finite() && range.hi.is_finite() && range.lo < range.hi) {
        return None;
    }
    let mut ctx = v.ctx.clone();
    if ctx.params.len() <= k as usize {
        ctx.params.resize(k as usize + 1, f64::NAN);
    }
    ctx.params[k as usize] = ink_core::eval::span_mid((range.lo, range.hi));
    let ctx = ctx.with_band(k, (range.lo, range.hi));
    Some(DriveParam { tn, by, range, ctx })
}

fn winding_rate(g: &ink_core::graph::Graph, a: Var, ctx: &Ctx, wound: &[(u32, i32)]) -> Option<Option<ink_core::period::Coef>> {
    use ink_core::period::{Coef, form};
    wound.iter().try_fold(None, |sum: Option<Coef>, &(n, m)| match form(&Tape::new(g, n), a, ctx)? {
        None => Some(sum),
        Some(c) => {
            let c = c.times(m as i128)?;
            match sum {
                None => Some(Some(c)),
                Some(s) => s.plus(c),
            }
        }
    })
}

fn carried_round(v: &mut ModelView, roots: &[u32], placed: &[(u32, crate::Placed, ink_core::symmetry::Symmetry)], d: u32, span: (f64, f64), k: u32) -> Option<Drive> {
    use ink_core::period::{Coef, Shown, period_kept};
    use ink_core::symmetry::Order;
    if placed.len() < 2 {
        return None;
    }
    let DriveParam { tn, by, range, ctx } = drive_param(v, d, span, k)?;
    let is_a = |x: Var| x == Var::Param(k);
    let is_const = |g: &ink_core::graph::Graph, n: u32, x: f64| {
        let i = ink_core::eval::eval_interval(&Tape::new(g, n), &ctx, [interval::I::point(0.0); 3], None);
        i.lo == x && i.hi == x
    };
    let mut each: Vec<(u32, ink_core::symmetry::Symmetry, Option<Coef>, [u32; 3], u32)> = Vec::new();
    for &(w, p, sym) in placed {
        if ink_kernel::stop::reached() {
            return None;
        }
        let r = p.at.r.map(|row| row.map(|n| v.doc.g.replace(n, &by)));
        let t = p.at.t.map(|n| v.doc.g.replace(n, &by));
        let g = &v.doc.g;
        if !(is_const(g, r[0][2], 0.0)
            && is_const(g, r[1][2], 0.0)
            && is_const(g, r[2][0], 0.0)
            && is_const(g, r[2][1], 0.0)
            && (is_const(g, r[2][2], 1.0) || is_const(g, r[2][2], -1.0)))
        {
            return None;
        }
        let moving = |n: u32| g.depends_on(n, is_a);
        ink_kernel::rigid::own_turn(g, &r, &ctx, moving)?;
        let turned = winding_rate(g, Var::Param(k), &ctx, &ink_kernel::rigid::carried(g, r[0][0], r[1][0], &ctx, moving)?)?;
        each.push((w, sym, turned, t, p.shape));
    }
    let first = each[0].3;
    let mut round: Option<Coef> = None;
    for e in &each[1..] {
        let off: Vec<u32> = (0..3).map(|j| v.doc.g.sub(e.3[j], first[j])).collect();
        let off = ink_kernel::rigid::simplified(&mut v.doc.g, &off, &ctx).unwrap_or(off);
        let g = &v.doc.g;
        let moving = |n: u32| g.depends_on(n, is_a);
        if moving(off[2]) {
            return None;
        }
        if !moving(off[0]) && !moving(off[1]) {
            if !(is_const(g, off[0], 0.0) && is_const(g, off[1], 0.0)) {
                return None;
            }
            continue;
        }
        let th = winding_rate(g, Var::Param(k), &ctx, &ink_kernel::rigid::carried(g, off[0], off[1], &ctx, moving)?)??;
        if round.is_some_and(|r| r != th) {
            return None;
        }
        round = Some(th);
    }
    let round = round?;
    let (mut map, mut kept, mut slack) = (by.clone(), Vec::new(), 0.0);
    let mut kept_ctx = ctx.clone();
    for (w, sym, turned, _, shape) in each {
        let less = round.times(-1)?;
        let own = match turned {
            None => Some(less),
            Some(c) => c.plus(less)?,
        };
        let coef = match (sym.order, own) {
            (Order::Of(n), Some(c)) => Some(c.times(n as i128)?),
            (Order::Of(_), None) | (Order::Every, _) => None,
        };
        if sym.slack > 0.0 {
            let (lo, hi, _) = v.whole(shape).then(|| v.bounds(shape)).flatten()?;
            slack = interval::add_up(slack, interval::mul_up(interval::mul_up(2.0, sym.slack), xy_radius(lo, hi)));
        }
        let kd = kept_ctx.params.len().max(v.doc.params.len()) as u32;
        kept_ctx.params.resize(kd as usize + 1, 0.0);
        kept_ctx = kept_ctx.with_band(kd, (0.0, 0.0));
        map.insert(w, v.doc.g.var(Var::Param(kd)));
        kept.push((Var::Param(kd), coef));
    }
    let tops: Vec<u32> = roots.iter().map(|&n| v.doc.g.replace(n, &map)).collect();
    if v.doc.g.reachable(&tops).iter().any(|&n| n == tn || matches!(v.doc.g.nodes[n as usize], Node::Var(Var::X | Var::Y | Var::Z))) {
        return None;
    }
    let tapes: Vec<Tape> = tops.iter().map(|&n| Tape::new(&v.doc.g, n)).collect();
    let Shown::Base(b) = period_kept(&tapes.iter().collect::<Vec<_>>(), Var::Param(k), &kept_ctx, &kept)? else { return None };
    Some(Drive { node: d, window: b.window((range.lo, range.hi))?, slack, travel: range.hi - range.lo })
}

pub(super) fn tries(v: &ModelView, roots: &[u32], k: u32) -> Option<Vec<u32>> {
    let g = &v.doc.g;
    let tn = g.nodes.iter().position(|n| matches!(n, Node::Var(Var::T)))? as u32;
    let reach = g.reachable(roots);
    // Params derived from `k` depend on time values directly, not a rewritten drive.
    if reach.iter().any(|&n| matches!(g.nodes[n as usize], Node::Var(Var::Param(j)) if v.ctx.p_spans.is_derived(j) && v.ctx.p_spans.sources(j).contains(&k))) {
        return None;
    }
    let (mut on_t, mut on_p) = (std::collections::HashSet::new(), std::collections::HashSet::new());
    let mut ts: Vec<u32> = Vec::new();
    for &n in &reach {
        let (c, m) = g.nodes[n as usize].children();
        let node = g.nodes[n as usize];
        if n == tn || c[..m].iter().any(|a| on_t.contains(a)) {
            on_t.insert(n);
            ts.push(n);
        }
        if matches!(node, Node::Var(Var::X | Var::Y | Var::Z)) || c[..m].iter().any(|a| on_p.contains(a)) {
            on_p.insert(n);
        }
    }
    let at: std::collections::HashMap<u32, usize> = ts.iter().enumerate().map(|(i, &n)| (n, i)).collect();
    let first_root = roots.iter().filter_map(|r| at.get(r)).min().copied()?;
    let mut over = vec![0i64; ts.len() + 1];
    for (i, &n) in ts.iter().enumerate() {
        let (c, m) = g.nodes[n as usize].children();
        for a in &c[..m] {
            if let Some(&j) = at.get(a)
                && j + 1 < i
            {
                over[j + 1] += 1;
                over[i] -= 1;
            }
        }
    }
    let mut covered = 0;
    let mut chain: Vec<u32> = Vec::new();
    for (i, &n) in ts.iter().enumerate().take(first_root + 1) {
        covered += over[i];
        if on_p.contains(&n) {
            break;
        }
        if covered == 0 {
            chain.push(n);
        }
    }
    #[derive(Clone, Copy, PartialEq)]
    enum Read {
        Lin,
        Kept,
        Other,
    }
    let read_of = |n: u32, read: &std::collections::HashMap<u32, Read>| {
        let (c, m) = g.nodes[n as usize].children();
        let arg = |a: u32| if on_t.contains(&a) { read.get(&a).copied().unwrap_or(Read::Other) } else { Read::Kept };
        let free = |a: u32| !on_t.contains(&a);
        let args: Vec<Read> = c[..m].iter().map(|&a| arg(a)).collect();
        if args.contains(&Read::Other) {
            return Read::Other;
        }
        if !args.contains(&Read::Lin) {
            return Read::Kept;
        }
        match g.nodes[n as usize] {
            Node::Un(UnOp::Neg | UnOp::Rad | UnOp::Deg, _) | Node::Tag(..) | Node::Real(_) => Read::Lin,
            Node::Un(UnOp::Sin | UnOp::Cos | UnOp::Tan, _) => Read::Kept,
            Node::Bin(BinOp::Add | BinOp::Sub, a, b) if (arg(a) == Read::Lin || free(a)) && (arg(b) == Read::Lin || free(b)) => Read::Lin,
            Node::Bin(BinOp::Mul, a, b) if free(a) || free(b) => Read::Lin,
            Node::Bin(BinOp::Div, _, b) if free(b) => Read::Lin,
            _ => Read::Other,
        }
    };
    let last = *chain.last()?;
    let mut read: std::collections::HashMap<u32, Read> = std::collections::HashMap::new();
    let mut keeps: Vec<Read> = Vec::new();
    let mut next = 1;
    for &n in &ts[at[&chain[0]]..=at[&last]] {
        if n == chain[0] {
            read.insert(n, Read::Lin);
            continue;
        }
        let r = read_of(n, &read);
        if chain.get(next) == Some(&n) {
            keeps.push(r);
            read.insert(n, Read::Lin);
            next += 1;
        } else {
            read.insert(n, r);
        }
    }
    let mut proposed = vec![last];
    for j in (0..keeps.len()).rev() {
        match keeps[j] {
            Read::Other => break,
            Read::Kept => proposed.push(chain[j]),
            Read::Lin => {}
        }
    }
    let mut tries = vec![tn];
    for d in proposed.into_iter().rev() {
        if !tries.contains(&d) {
            tries.push(d);
        }
    }
    Some(tries)
}

fn through(v: &mut ModelView, roots: &[u32], shapes: &[(u32, crate::Placed, ink_core::symmetry::Symmetry)], d: u32, span: (f64, f64), k: u32) -> Option<Drive> {
    use ink_core::period::{Shown, period_kept};
    use ink_core::symmetry::Order;
    let DriveParam { tn, by, range, ctx } = drive_param(v, d, span, k)?;
    let mut kept_ctx = ctx.clone();
    let (mut map, mut kept, mut also, mut slack) = (by.clone(), Vec::new(), Vec::new(), 0.0);
    let mut rates: Vec<(f64, f64)> = Vec::new();
    let is_a = |x: Var| x == Var::Param(k);
    for &(w, p, sym) in shapes {
        if ink_kernel::stop::reached() {
            return None;
        }
        let r = p.at.r.map(|row| row.map(|n| v.doc.g.replace(n, &by)));
        let g = &v.doc.g;
        let Some(wound) = ink_kernel::rigid::own_turn(g, &r, &ctx, |n| g.depends_on(n, is_a)) else { continue };
        let Some(rate) = winding_rate(g, Var::Param(k), &ctx, &wound) else { continue };
        if let Some(c) = rate {
            let reach = v.whole(p.shape).then(|| v.bounds(p.shape)).flatten().map_or(f64::INFINITY, |(lo, hi, _)| xy_radius(lo, hi));
            let c = c.value();
            rates.push((c.lo.abs().max(c.hi.abs()), reach));
        }
        let coef = match (sym.order, rate) {
            (Order::Of(n), Some(c)) => match c.times(n as i128) {
                Some(c) => Some(c),
                None => continue,
            },
            _ => None,
        };
        let moved = match sym.slack > 0.0 {
            false => 0.0,
            true => {
                let Some((lo, hi, _)) = v.whole(p.shape).then(|| v.bounds(p.shape)).flatten() else { continue };
                interval::mul_up(interval::mul_up(2.0, sym.slack), xy_radius(lo, hi))
            }
        };
        let kd = kept_ctx.params.len().max(v.doc.params.len()) as u32;
        kept_ctx.params.resize(kd as usize + 1, 0.0);
        kept_ctx = kept_ctx.with_band(kd, (0.0, 0.0));
        let stand = v.doc.g.var(Var::Param(kd));
        map.insert(w, stand);
        kept.push((Var::Param(kd), coef));
        let t = p.at.t.map(|n| v.doc.g.replace(n, &by));
        also.extend(ink_kernel::rigid::simplified(&mut v.doc.g, &t, &ctx).unwrap_or(t.to_vec()));
        slack = interval::add_up(slack, moved);
    }
    let tops: Vec<u32> = roots.iter().map(|&n| v.doc.g.replace(n, &map)).chain(also).collect();
    if v.doc.g.reachable(&tops).contains(&tn) {
        return None;
    }
    let tapes: Vec<Tape> = tops.iter().map(|&n| Tape::new(&v.doc.g, n)).collect();
    let Shown::Base(b) = period_kept(&tapes.iter().collect::<Vec<_>>(), Var::Param(k), &kept_ctx, &kept)? else { return None };
    if let Some(window) = b.window((range.lo, range.hi)) {
        return Some(Drive { node: d, window, slack, travel: range.hi - range.lo });
    }
    let none: Vec<(Var, Option<ink_core::period::Coef>)> = kept.iter().map(|k| (k.0, None)).collect();
    let (Shown::Base(turns), Shown::Base(rest)) =
        (period_kept(&[], Var::Param(k), &kept_ctx, &kept)?, period_kept(&tapes.iter().collect::<Vec<_>>(), Var::Param(k), &kept_ctx, &none)?)
    else {
        return None;
    };
    nearly(turns.shift(), rest.shift(), (range.lo, range.hi)).map(|(window, off)| {
        let moved = rates.iter().fold(0.0, |sum, &(rate, reach)| interval::add_up(sum, interval::mul_up(interval::mul_up(2.0, interval::mul_up(off, rate)), reach)));
        Drive { node: d, window, slack: interval::add_up(slack, moved), travel: range.hi - range.lo }
    })
}

// Match rational multiples i*turns ~= j*rest (within 1e-9) and bound cumulative drift `off` over `range`.
fn nearly(turns: interval::I, rest: interval::I, range: (f64, f64)) -> Option<((f64, f64), f64)> {
    const NEARLY: u32 = 64;
    if !(turns.lo > 0.0 && rest.lo > 0.0 && turns.hi.is_finite() && rest.hi.is_finite()) {
        return None;
    }
    let (i, apart) = (1..=NEARLY)
        .flat_map(|i| (1..=NEARLY).map(move |j| (i, j)))
        .map(|(i, j)| {
            let (a, b) = (interval::mul_o(interval::I::point(i as f64), turns), interval::mul_o(interval::I::point(j as f64), rest));
            (i, (a.hi - b.lo).abs().max((b.hi - a.lo).abs()).next_up())
        })
        .find(|&(i, apart)| apart <= 1e-9 * i as f64 * turns.lo)?;
    let period = interval::mul_up(i as f64, turns.hi);
    let whole = ((range.1 - range.0) / (i as f64 * turns.lo)).ceil() + 1.0;
    let off = interval::mul_up(whole, apart);
    let end = interval::add_up(interval::add_up(range.0, period), interval::mul_up(2.0, off));
    (off.is_finite() && end < range.1).then_some(((range.0, end), off))
}

// Past 2^PARAM_SPLITS body sizes, even the finest t-subdivision sweeps over more than one body size.
const FAR: f64 = (1u32 << ink_kernel::scope::PARAM_SPLITS) as f64;

pub(super) fn sweeps_far(v: &mut ModelView, roots: &[u32], span: (f64, f64)) -> Option<String> {
    let (travel, own) = sweeps(v, roots, span, FAR)?;
    Some(format!(
        "a body it reads travels {travel:.1} over the span, over {FAR} times its size ({own:.2}). Even the finest pieces of t would sweep it by more than its size, so t ranged was not tried"
    ))
}

pub(super) fn sweeps(v: &mut ModelView, roots: &[u32], span: (f64, f64), far: f64) -> Option<(f64, f64)> {
    let within: Vec<u32> = v.doc.g.reachable(roots).into_iter().filter(|n| v.doc.placed.contains_key(n)).collect();
    let placed: Vec<(u32, Xf)> =
        within.iter().filter(|&&n| !within.iter().any(|&o| o != n && v.doc.g.reachable(&[o]).contains(&n))).filter_map(|n| v.doc.placed.get(n).map(|p| (p.shape, p.at))).collect();
    let size = |(lo, hi): (V3, V3)| (0..3).map(|k| hi[k] - lo[k]).fold(0.0, f64::max);
    for (shape, at) in placed {
        if !claims::reads_t(v, &at.r.iter().flatten().chain(&at.t).copied().collect::<Vec<u32>>()) {
            continue;
        }
        let local = match claims::reads_t(v, &[shape]) {
            false => v.whole(shape).then(|| v.bounds(shape)).flatten(),
            true => {
                let over = Ctx { t: ink_core::eval::span_mid(span), t_span: Some(span), ..v.ctx.clone() };
                v.at_point(over, |v| v.whole(shape).then(|| v.bounds(shape)).flatten())
            }
        };
        let Some((lo, hi, _)) = local else { continue };
        let Some(iso) = Isometry::over(&v.doc.g, &at.r, &at.t, &Ctx { t_span: Some(span), ..v.ctx.clone() }) else { continue };
        let Some(pieces) = swept(&v.doc.g, &v.ctx, &Sweep::from(&iso), (lo, hi), span, false) else { continue };
        let hull = pieces.iter().map(|p| p.1).reduce(ink_core::v3::box_union).expect("pieces");
        let (own, travel) = (size((lo, hi)), size(hull));
        if own > 0.0 && travel > far * own {
            return Some((travel, own));
        }
    }
    None
}
