use crate::view::ModelView;
use crate::{Claim, Doc};
use ink_core::eval::Ctx;
use ink_core::graph::{Var, wild};
use ink_core::interval::I;
use ink_core::tape::Tape;

use ink_kernel::query::REACH;
const FINEST: f64 = 1e-6;
const RELATIVE: f64 = 1e-9;

pub(crate) fn outside(v: &mut ModelView, claim: &Claim, roots: &[u32], tol: f64, res: Option<f64>, scope: Ctx) -> Option<String> {
    if let Some(why) = numbers(&v.doc, &scope, roots) {
        return Some(why);
    }
    let (mut far, mut finest) = (0.0f64, f64::INFINITY);
    match claim {
        Claim::Point { at, .. } => {
            for &n in at {
                let c = ink_core::eval::eval_interval_scope(&Tape::new(&v.doc.g, n), &scope, [I::point(0.0); 3], None);
                far = far.max(c.lo.abs()).max(c.hi.abs());
            }
        }
        Claim::Value(..) => {}
        _ => {
            for r in searched(v, claim, roots) {
                let reach = if scope != v.ctx { v.at_point(scope.clone(), |v| v.reach(r)) } else { v.reach(r) };
                far = reach.lo.iter().chain(&reach.hi).fold(far, |m, c| m.max(c.abs()));
            }
            let length = v.doc.accuracy_quantity(claim) == Some(crate::units::Quantity::Length);
            finest = asked(if length { tol } else { f64::INFINITY }, res, v.finest());
            if let Claim::Clearance(_, _, d) = *claim
                && d > 0.0
            {
                finest = finest.min(d);
            }
        }
    }
    scaled(far, finest)
}

pub(crate) fn scope(v: &ModelView) -> Ctx {
    Ctx { t_span: v.motion.or(v.ctx.t_span), ..v.ctx.clone() }
}

fn searched(v: &mut ModelView, claim: &Claim, roots: &[u32]) -> Vec<u32> {
    let g = &mut v.doc.g;
    match *claim {
        Claim::Empty(f) | Claim::Range(f) => vec![f],
        Claim::Print(ref p) => match p.region {
            Some(r) => vec![g.max(p.shape, r), p.shape],
            None => vec![p.shape],
        },
        Claim::Clearance(a, b, d) if d > 0.0 => vec![a, b],
        Claim::Disjoint(a, b) | Claim::Overlaps(a, b) | Claim::Clearance(a, b, _) => vec![g.max(a, b)],
        Claim::Subset(a, b) => vec![crate::claims::subset_reach(a, b)],
        Claim::Touches(a, b) => vec![g.max(a, b), a, b],
        Claim::Integral { ref parts, .. } => parts.iter().map(|p| p.0).collect(),
        Claim::Mean { ref parts, .. } => parts.iter().map(|p| p.0).collect(),
        Claim::Metric { ref metric, .. } => metric.shape.into_iter().collect(),
        _ => roots.iter().copied().filter(|&r| g.depends_on(r, |x| matches!(x, Var::X | Var::Y | Var::Z))).collect(),
    }
}

pub(crate) fn outside_region(doc: &Doc, ctx: &Ctx, (lo, hi): (ink_core::V3, ink_core::V3), moved: Option<&ink_kernel::rigid::Rigid>, tol: f64, res: Option<f64>) -> Option<String> {
    if let Some(why) = numbers(doc, ctx, &[]) {
        return Some(why);
    }
    let mut far = lo.iter().chain(&hi).fold(0.0f64, |m, c| m.max(c.abs()));
    if let Some(at) = moved {
        far = 2.0 * far + at.t.iter().fold(0.0f64, |m, c| m.max(c.abs()));
    }
    scaled(far, asked(tol, res, doc.finest()))
}

fn asked(tol: f64, res: Option<f64>, exact: f64) -> f64 {
    let a = if tol > 0.0 { tol } else { exact };
    res.filter(|&r| r > 0.0).map_or(a, |r| a.min(r))
}

pub fn refuse(doc: &Doc, ctx: &Ctx, fields: &[u32], boxes: impl IntoIterator<Item = (ink_core::V3, ink_core::V3)>, finest: f64) -> Result<(), crate::InkError> {
    let far = boxes.into_iter().flat_map(|(lo, hi)| lo.into_iter().chain(hi)).fold(0.0f64, |m, c| m.max(c.abs()));
    match numbers(doc, ctx, fields).or_else(|| scaled(far, finest)) {
        Some(why) => Err(crate::InkError::msg(why)),
        None => Ok(()),
    }
}

const RANGE: &str = "outside ink's range (0, or 1e-100 to 1e100 in size)";

pub(crate) fn numbers(doc: &Doc, ctx: &Ctx, fields: &[u32]) -> Option<String> {
    let what = |x: f64| {
        if wild(x) {
            format!("the number {x:e} is {RANGE}")
        } else {
            format!("an {} (a value floats rounded to {:e}) is {RANGE}", if x.is_infinite() { "overflow" } else { "underflow" }, x.abs())
        }
    };
    if let Some(x) = doc.g.wild() {
        return Some(match doc.wild_written.as_ref().filter(|w| w.0.to_bits() == x.to_bits()) {
            Some((_, at)) => format!("the number {x:e} written at {at} is {RANGE}"),
            None => what(x),
        });
    }
    let name = |k: usize| doc.params.get(k).map_or("?", |p| p.name.as_str());
    if let Some((k, x)) = ctx.params.iter().enumerate().find(|p| wild(*p.1)) {
        return Some(format!("param '{}' is {x:e}, {RANGE}", name(k)));
    }
    let band = ctx.p_spans.iter().find_map(|s| [s.span.0, s.span.1].into_iter().find(|&x| wild(x)).map(|x| (s.k, x)));
    if let Some((k, x)) = band {
        return Some(format!("param '{}' ranges to {x:e}, {RANGE}", name(k as usize)));
    }
    let (a, b) = ctx.t_span.unwrap_or((ctx.t, ctx.t));
    if let Some(t) = [ctx.t, a, b].into_iter().find(|&t| wild(t)) {
        return Some(format!("the moment {t:e} s is {RANGE}"));
    }
    fields.iter().find_map(|&f| lost_in(doc, &Tape::new(&doc.g, f), ctx)).map(what)
}

fn lost_in(doc: &Doc, tape: &Tape, ctx: &Ctx) -> Option<f64> {
    use ink_core::graph::{BinOp, UnOp, bin_f64, lost, un_f64};
    use ink_core::tape::{BOTH, FIRST, Op, SECOND};
    let ranged = |i: usize| tape.pmask[i] != 0 && tape.params_of(i).iter().any(|&k| ctx.p_spans.get(k).is_some() || doc.solved_params.contains(&(k as usize)));
    // At one moment, t is a number like any param: what reads only it and fixed values is too.
    let moment = ctx.t_span.is_none().then_some(ctx.t);
    let n = tape.ssa.len();
    let (mut v, mut known, mut choices, mut bad) = (vec![f64::NAN; n], vec![false; n], vec![BOTH; n], vec![None; n]);
    for (i, ins) in tape.ssa.iter().enumerate() {
        let (at, k) = ins.args();
        if matches!(ins.op, Op::Select) && known[ins.a as usize] {
            let cond = v[ins.a as usize];
            choices[i] = if cond < 0.0 {
                FIRST
            } else if cond >= 0.0 {
                SECOND
            } else {
                BOTH
            };
        }
        known[i] = match ins.op {
            Op::Var(Var::T) => moment.is_some(),
            Op::Select if !tape.fixed[i] => match choices[i] {
                FIRST => known[ins.b as usize],
                SECOND => known[ins.c as usize],
                _ => at[..k].iter().all(|&a| known[a as usize]),
            },
            Op::Un(_) | Op::Bin(_) | Op::Tag(_) if !tape.fixed[i] => at[..k].iter().all(|&a| known[a as usize]),
            _ => tape.fixed[i] && !ranged(i),
        };
        if !known[i] {
            continue;
        }
        let (a, b) = (v[ins.a as usize], v[ins.b as usize]);
        let (x, args, scales) = match ins.op {
            Op::Const(x) => (x, [x, x], false),
            Op::Var(Var::Param(p)) => (ctx.params.get(p as usize).copied().unwrap_or(f64::NAN), [0.0; 2], false),
            Op::Var(Var::T) => (ctx.t, [0.0; 2], false),
            Op::Un(op) => (un_f64(op, a), [a, a], matches!(op, UnOp::Square | UnOp::Exp)),
            Op::Bin(op) => (bin_f64(op, a, b), [a, b], matches!(op, BinOp::Mul | BinOp::Div | BinOp::Pow | BinOp::Emax)),
            Op::Select => {
                // The branch taken alone: the other is dead here, whatever it holds.
                let x = if a < 0.0 { b } else { v[ins.c as usize] };
                (x, [x, x], false)
            }
            _ => (a, [a, a], false),
        };
        if !matches!(ins.op, Op::Const(_) | Op::Var(_)) && lost(x, &args, scales) {
            bad[i] = Some(x);
        }
        v[i] = x;
    }
    first_live(tape, &choices, bad)
}

/// The first step a value reads whose problem is `bad`'s, skipping the dead branch
/// of each decided select: an untaken branch never rejects or explains a claim.
fn first_live<T>(tape: &Tape, choices: &[u8], bad: Vec<Option<T>>) -> Option<T> {
    if tape.ssa.is_empty() {
        return None;
    }
    let live = tape.live(choices);
    bad.into_iter().zip(live).find_map(|(b, l)| b.filter(|_| l))
}

/// Why floats left a value claim undecided, when they did: a step of it, over the
/// params and moments asked, overflows, underflows, is undefined (0/0, inf - inf) or
/// reaches a size outside the range, or the value's own rounding does.
pub(crate) fn undecided_value(doc: &Doc, ctx: &Ctx, f: u32, bound: f64) -> Option<String> {
    use ink_core::graph::{BinOp, UnOp};
    use ink_core::interval::{bin, select, un};
    use ink_core::tape::Op;
    // An inverted or NaN span asks about no moment or value at all.
    if ctx.t_span.is_some_and(|(a, b)| !(a <= b)) || ctx.p_spans.iter().any(|s| !(s.span.0 <= s.span.1)) {
        return None;
    }
    let size = |r: I| r.lo.abs().max(r.hi.abs());
    if let Some(e) = doc.g.real_value(f) {
        let d = bin(BinOp::Sub, e.band, I::point(bound)).0;
        let far = size(e.band).max(size(d)).max(d.hi - d.lo);
        return (!(far <= 1e100) || wild(e.band.lo) || wild(e.band.hi)).then(|| format!("floats carry this value only to {:e}..{:e}, a size {RANGE}", e.band.lo, e.band.hi));
    }
    let tape = Tape::new(&doc.g, f);
    let n = tape.ssa.len();
    let (mut v, mut choices, mut bad): (Vec<Option<I>>, _, Vec<Option<String>>) = (vec![None; n], vec![ink_core::tape::BOTH; n], vec![None; n]);
    for (i, ins) in tape.ssa.iter().enumerate() {
        let (at, k) = ins.args();
        let args: Option<Vec<I>> = at[..k].iter().map(|&a| v[a as usize]).collect();
        let Some(args) = args else { continue };
        let r = match ins.op {
            Op::Const(x) => I::point(x),
            Op::Var(Var::Param(p)) => ctx.p_spans.get(p).map_or_else(|| I::point(ctx.params.get(p as usize).copied().unwrap_or(f64::NAN)), |(lo, hi)| I::new(lo, hi)),
            Op::Var(Var::T) => ctx.t_span.map_or(I::point(ctx.t), |(lo, hi)| I::new(lo, hi)),
            Op::Un(op) => un(op, args[0]),
            Op::Bin(op) => bin(op, args[0], args[1]).0,
            Op::Select => {
                let (r, c) = select(args[0], args[1], args[2]);
                choices[i] = c;
                r
            }
            Op::Tag(_) => args[0],
            _ => continue,
        };
        v[i] = Some(r);
        if matches!(ins.op, Op::Const(_) | Op::Var(_)) || !args.iter().all(|a| a.lo.is_finite() && a.hi.is_finite()) {
            continue;
        }
        // Infinite at a pole is the operator's domain, not floats overflowing: an interval
        // divisor reaching 0 may only be lost correlation, so it explains nothing.
        let pole = match ins.op {
            Op::Bin(BinOp::Div) => args[1].lo <= 0.0 && args[1].hi >= 0.0,
            Op::Bin(BinOp::Pow) | Op::Un(UnOp::Ln) => args[0].lo <= 0.0,
            Op::Un(UnOp::Tan) => true,
            _ => false,
        };
        let scales = matches!(ins.op, Op::Un(UnOp::Square | UnOp::Exp) | Op::Bin(BinOp::Mul | BinOp::Div | BinOp::Pow | BinOp::Emax));
        let apart = args.iter().all(|a| a.lo > 0.0 || a.hi < 0.0);
        let ends = [r.lo, r.hi];
        bad[i] = if pole && ends.iter().any(|e| e.is_infinite()) {
            None
        } else if r.lo == f64::NEG_INFINITY && r.hi == f64::INFINITY {
            Some(format!("a step of this value is undefined or unbounded in floats (such as an overflow both ways), {RANGE}"))
        } else if let Some(e) = ends.into_iter().find(|e| e.is_infinite()) {
            Some(format!("an overflow (a step of this value floats rounded to {e:e}) is {RANGE}"))
        } else if let Some(e) = ends.into_iter().find(|&e| (e != 0.0 && e.abs() < f64::MIN_POSITIVE) || (e == 0.0 && scales && apart)) {
            Some(format!("an underflow (a step of this value floats rounded to {e:e}) is {RANGE}"))
        } else {
            ends.into_iter().find(|&e| wild(e)).map(|e| format!("a step of this value reaches {e:e}, {RANGE}"))
        };
    }
    first_live(&tape, &choices, bad)
}

fn scaled(far: f64, finest: f64) -> Option<String> {
    if !(far <= REACH) {
        return Some(format!("a coordinate {far:e} mm from the origin is outside ink's range (about 1 nm to 1,000 km)"));
    }
    let floor = FINEST.max(RELATIVE * far);
    (finest < floor).then(|| format!("a length of {finest:e} mm, {far:e} mm from the origin, is outside ink's range (no finer than {floor:e} mm there)"))
}
