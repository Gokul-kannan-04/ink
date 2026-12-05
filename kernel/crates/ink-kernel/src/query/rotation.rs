use crate::stop::Limit;
use ink_core::V3;
use ink_core::eval::{Ctx, Region, eval_interval_clamped, eval_interval_linear};
use ink_core::graph::{BinOp, UnOp};
use ink_core::interval::{I, add_o, mag, mul_o, sub_o, un};
use ink_core::tape::{Op, Tape};
use std::collections::HashMap;

const RADIAL_BUDGET: usize = 1 << 14;

struct Rotation {
    angle: usize,
    input: [usize; 2],
    output: [usize; 2],
}

/// Fixed operations use float arithmetic, so the real-number rotation identity does not hold for them.
fn rotations(t: &Tape) -> Vec<Rotation> {
    let product = |i: u32, op| {
        let p = t.ssa[i as usize];
        if t.fixed[i as usize] || !matches!(p.op, Op::Bin(BinOp::Mul)) {
            return None;
        }
        [(p.a, p.b), (p.b, p.a)].into_iter().find_map(|(trig, coord)| {
            let f = t.ssa[trig as usize];
            (matches!(f.op, Op::Un(o) if o == op) && !t.fixed[trig as usize]).then_some((f.a, coord))
        })
    };
    let mut sums = HashMap::new();
    let mut differences = Vec::new();
    for (i, ins) in t.ssa.iter().enumerate() {
        if t.fixed[i] || !matches!(ins.op, Op::Bin(BinOp::Add | BinOp::Sub)) {
            continue;
        }
        let terms = |a, b| {
            let (angle, u) = product(a, UnOp::Cos)?;
            let (other, v) = product(b, UnOp::Sin)?;
            (angle == other).then_some((angle, u, v))
        };
        if matches!(ins.op, Op::Bin(BinOp::Add)) {
            if let Some(key) = terms(ins.a, ins.b).or_else(|| terms(ins.b, ins.a)) {
                sums.insert(key, i);
            }
        } else if let Some((a, v, u)) = terms(ins.a, ins.b) {
            differences.push(((a, u, v), i));
        }
    }
    differences.into_iter().filter_map(|(key @ (a, u, v), j)| Some(Rotation { angle: a as usize, input: [u as usize, v as usize], output: [*sums.get(&key)?, j] })).collect()
}

fn solid_within(t: &Tape, ctx: &Ctx, node: usize, cap: f64, stop: Limit, scratch: &mut Vec<I>) -> bool {
    [I::new(f64::NEG_INFINITY, -cap), I::new(cap, f64::INFINITY)]
        .into_iter()
        .all(|side| !stop.reached() && eval_interval_clamped(t, ctx, [I::ENTIRE; 3], &[(node, side)], scratch).is_none_or(|v| v.none_inside()))
}

/// ink reads sin and cos of an infinite angle as 0, collapsing both rotated coordinates onto the axis.
fn angle_finite(t: &Tape, ctx: &Ctx, entire: &[I], window: &[I], angle: usize, stop: Limit) -> bool {
    let mut cone = vec![angle];
    let mut seen = std::collections::HashSet::from([angle]);
    let mut i = 0;
    while let Some(&j) = cone.get(i) {
        let (args, k) = t.ssa[j].args();
        cone.extend(args[..k].iter().map(|&a| a as usize).filter(|&a| seen.insert(a)));
        i += 1;
    }
    let mut scratch = Vec::new();
    let mut clamps = Vec::new();
    for k in cone {
        let cap = mag(window[k]).next_up();
        if !entire[k].is_finite() && cap.is_finite() && solid_within(t, ctx, k, cap, stop, &mut scratch) {
            clamps.push((k, I::new(-cap, cap)));
        }
    }
    !stop.reached() && eval_interval_clamped(t, ctx, [I::ENTIRE; 3], &clamps, &mut scratch).is_none_or(|_| scratch[angle].is_finite())
}

fn half_width(t: &Tape, ctx: &Ctx, coordinate: usize, limit: f64, stop: Limit) -> Option<f64> {
    let mut scratch = Vec::new();
    let mut fits = |cap: f64| solid_within(t, ctx, coordinate, cap, stop, &mut scratch);
    let (mut lo, mut hi) = (0.0, limit.next_up());
    if !hi.is_finite() || !fits(hi) {
        return None;
    }
    for _ in 0..24 {
        if stop.reached() {
            return None;
        }
        let mid = I::new(lo, hi).mid();
        if !(lo < mid && mid < hi) {
            break;
        }
        if fits(mid) { hi = mid } else { lo = mid }
    }
    Some(hi)
}

/// Adding a non-negative float, or +inf, never lowers a sum.
fn sum_of_squares(t: &Tape, entire: &[I], a: usize, b: usize) -> Vec<usize> {
    let is_square = |i: usize, coord: usize| {
        !t.fixed[i]
            && match t.ssa[i].op {
                Op::Un(UnOp::Square) => t.ssa[i].a as usize == coord,
                Op::Bin(BinOp::Mul) => t.ssa[i].a as usize == coord && t.ssa[i].b as usize == coord,
                _ => false,
            }
    };
    let mut out = Vec::new();
    let mut terms = Vec::with_capacity(8);
    let mut stack = Vec::with_capacity(8);
    for i in 0..t.ssa.len() {
        if t.fixed[i] || !matches!(t.ssa[i].op, Op::Bin(BinOp::Add)) {
            continue;
        }
        terms.clear();
        stack.clear();
        stack.push(i);
        let mut ok = true;
        while let Some(j) = stack.pop() {
            if !t.fixed[j] && matches!(t.ssa[j].op, Op::Bin(BinOp::Add)) {
                if terms.len() + stack.len() + 2 > 16 {
                    ok = false;
                    break;
                }
                stack.push(t.ssa[j].a as usize);
                stack.push(t.ssa[j].b as usize);
            } else {
                terms.push(j);
            }
        }
        if !ok {
            continue;
        }
        let (mut has_a, mut has_b, mut nonneg) = (false, false, true);
        for &term in &terms {
            if !has_a && is_square(term, a) {
                has_a = true;
            } else if !has_b && is_square(term, b) {
                has_b = true;
            } else if !(entire[term].lo >= 0.0) {
                nonneg = false;
                break;
            }
        }
        if has_a && has_b && nonneg {
            out.push(i);
        }
    }
    out
}

fn tighten_sum_of_squares(t: &Tape, entire: &[I], ctx: &Ctx, [a, b]: [usize; 2], cap_sq: f64, stop: Limit) -> Option<f64> {
    let rrs = sum_of_squares(t, entire, a, b);
    if rrs.is_empty() {
        return None;
    }
    let mut scratch = Vec::new();
    let mut clamps = Vec::with_capacity(rrs.len() + 1);
    let mut fits = |sq: f64| {
        if stop.reached() {
            return false;
        }
        // Every (a, b) with a² + b² >= sq satisfies |a| >= s or |b| >= s where 2 s² <= sq.
        let s = un(UnOp::Sqrt, mul_o(I::point(sq), I::point(0.5))).lo;
        let rr_band = I::new(sq, f64::INFINITY);
        [(a, I::new(f64::NEG_INFINITY, -s)), (a, I::new(s, f64::INFINITY)), (b, I::new(f64::NEG_INFINITY, -s)), (b, I::new(s, f64::INFINITY))].into_iter().all(|side| {
            if stop.reached() {
                return false;
            }
            clamps.clear();
            clamps.push(side);
            clamps.extend(rrs.iter().map(|&rr| (rr, rr_band)));
            eval_interval_clamped(t, ctx, [I::ENTIRE; 3], &clamps, &mut scratch).is_none_or(|v| v.none_inside())
        })
    };
    let (mut lo, mut hi) = (0.0, cap_sq);
    if !hi.is_finite() || !fits(hi) {
        return None;
    }
    for _ in 0..48 {
        if stop.reached() {
            return None;
        }
        let mid = I::new(lo, hi).mid();
        if !(lo < mid && mid < hi) {
            break;
        }
        if fits(mid) { hi = mid } else { lo = mid }
    }
    Some(hi)
}

fn tighten_radial(t: &Tape, ctx: &Ctx, [a, b]: [usize; 2], [w, h]: [f64; 2], stop: Limit) -> Option<f64> {
    let size = w.max(h);
    if size == 0.0 || !size.is_finite() || stop.reached() {
        return None;
    }
    let mut scratch = Vec::new();
    let found = super::bounds::radial_extent_by(ctx, ([-w, -h, 0.0], [w, h, 0.0]), false, 1e-6 * size, RADIAL_BUDGET, stop, |c, bx| {
        eval_interval_clamped(t, c, [I::ENTIRE; 3], &[(a, bx[0]), (b, bx[1])], &mut scratch)
    });
    if stop.reached() {
        return None;
    }
    // Every kept box has a² + b² <= upper² < r_sq, so u² + v² >= r_sq strictly excludes it.
    let r_sq = match found {
        None => 0.0,
        Some((_, upper)) => mul_o(I::point(upper), I::point(upper)).hi.next_up(),
    };
    r_sq.is_finite().then_some(r_sq)
}

/// (cu + sv)² + (cv - su)² = u² + v² for a finite angle, up to the float rotation's few ulps (`excludes`).
struct Cylinder {
    xy: [Tape; 2],
    output: [usize; 2],
    half: [f64; 2],
    radius_squared: f64,
}

impl Cylinder {
    fn excludes(&self, ctx: &Ctx, region: &Region) -> bool {
        let [u, v] = self.xy.each_ref().map(|t| {
            let r = eval_interval_linear(t, ctx, region, None);
            I::point(r.lo.max(-r.hi).max(0.0))
        });
        add_o(mul_o(u, u), mul_o(v, v)).lo >= self.radius_squared * (1.0 + 2f64.powi(-40)) + f64::MIN_POSITIVE
    }
}

fn exterior_empty(t: &Tape, ctx: &Ctx, cylinders: &[Cylinder], region: Region, depth: u8, stop: Limit) -> bool {
    if stop.reached() {
        return false;
    }
    if cylinders.iter().any(|c| c.excludes(ctx, &region)) || eval_interval_linear(t, ctx, &region, None).none_inside() {
        return true;
    }
    let Region::Sector { c, r, mut q, s } = region else { unreachable!() };
    if depth == 0 {
        return false;
    }
    let k = (0..3).max_by(|&a, &b| (q[a].hi - q[a].lo).total_cmp(&(q[b].hi - q[b].lo))).unwrap();
    let (span, mid) = (q[k], q[k].mid());
    [I::new(span.lo, mid), I::new(mid, span.hi)].into_iter().all(|part| {
        q[k] = part;
        exterior_empty(t, ctx, cylinders, Region::Sector { c, r, q, s }, depth - 1, stop)
    })
}

pub(super) fn inside_window(t: &Tape, ctx: &Ctx, (lo, hi): (V3, V3), stop: Limit) -> bool {
    if stop.reached() {
        return false;
    }
    let pairs = rotations(t);
    if pairs.is_empty() {
        return false;
    }
    let window: [I; 3] = std::array::from_fn(|k| I::new(lo[k], hi[k]));
    let mut entire = Vec::new();
    eval_interval_clamped(t, ctx, [I::ENTIRE; 3], &[], &mut entire);
    let mut values = Vec::new();
    eval_interval_clamped(t, ctx, window, &[], &mut values);
    let mut cylinders: Vec<_> = pairs
        .into_iter()
        .filter_map(|p| {
            if stop.reached() || !angle_finite(t, ctx, &entire, &values, p.angle, stop) {
                return None;
            }
            let [a, b] = p.output;
            let w = half_width(t, ctx, a, mag(values[a]), stop)?;
            let h = half_width(t, ctx, b, mag(values[b]), stop)?;
            let radius_squared = add_o(mul_o(I::point(w), I::point(w)), mul_o(I::point(h), I::point(h))).hi;
            radius_squared.is_finite().then(|| Cylinder { xy: p.input.map(|i| t.cone(i)), output: [a, b], half: [w, h], radius_squared })
        })
        .collect();
    if cylinders.is_empty() || stop.reached() {
        return false;
    }
    let c = window.map(|w| w.mid());
    let r: V3 = std::array::from_fn(|k| sub_o(I::point(c[k]), I::point(lo[k])).lo.min(sub_o(I::point(hi[k]), I::point(c[k])).lo));
    if !r.into_iter().all(|h| h > 0.0 && h.is_finite()) {
        return false;
    }
    let covers_exterior = |cylinders: &[Cylinder]| {
        (0..6).all(|face| {
            let mut q = [I::new(-1.0, 1.0); 3];
            q[face / 2] = I::point(if face % 2 == 0 { -1.0 } else { 1.0 });
            exterior_empty(t, ctx, cylinders, Region::Sector { c, r, q, s: I::new(1.0, f64::INFINITY) }, 6, stop)
        })
    };
    if covers_exterior(&cylinders) {
        return true;
    }
    let mut tighter = false;
    for cyl in &mut cylinders {
        if stop.reached() {
            return false;
        }
        if let Some(sq) = tighten_sum_of_squares(t, &entire, ctx, cyl.output, cyl.radius_squared, stop)
            && sq < cyl.radius_squared
        {
            cyl.radius_squared = sq;
            tighter = true;
        }
    }
    if tighter && covers_exterior(&cylinders) {
        return true;
    }
    let mut tighter = false;
    for cyl in &mut cylinders {
        if stop.reached() {
            return false;
        }
        if let Some(sq) = tighten_radial(t, ctx, cyl.output, cyl.half, stop)
            && sq < cyl.radius_squared
        {
            cyl.radius_squared = sq;
            tighter = true;
        }
    }
    tighter && covers_exterior(&cylinders)
}
