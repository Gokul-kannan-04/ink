use super::diagnostics::{undefined_cases, values};
use super::{Ctx, L, eval_dual, eval_grads, eval_point, eval_points};
use crate::V3;
use crate::graph::{BinOp, Graph, UnOp, Var};
use crate::tape::{Op, Tape};

fn field() -> (Graph, Tape) {
    let mut g = Graph::new();
    let (x, y, z) = (g.var(Var::X), g.var(Var::Y), g.var(Var::Z));
    let one = g.constant(1.0);
    let half = g.constant(0.5);
    let ratio = g.bin(BinOp::Div, y, x);
    let ratio = g.tag("ratio", ratio);
    let zz = g.un(UnOp::Square, z);
    let w = g.sub(one, zz);
    let log = g.un(UnOp::Ln, w);
    let log = g.tag("log", log);
    let lx = g.un(UnOp::Ln, x);
    let low = g.min(lx, y);
    let ym = g.sub(y, one);
    let inv = g.bin(BinOp::Div, one, ym);
    let lz = g.un(UnOp::Ln, z);
    let lz = g.tag("else", lz);
    let guarded = g.select(x, inv, lz);
    let guarded = g.tag("guarded", guarded);
    let root = g.bin(BinOp::Pow, z, half);
    let high = g.max(root, x);
    let mut f = g.add(ratio, log);
    for t in [low, guarded, high] {
        let s = g.mul(f, t);
        f = g.add(s, t);
    }
    let sq = g.un(UnOp::Sqrt, f);
    let f = g.sub(sq, x);
    let tape = Tape::new(&g, f);
    (g, tape)
}

fn points() -> Vec<V3> {
    let v = [-1.0, -0.0, 0.0, 0.5, 1.0, 2.0];
    let mut pts = Vec::new();
    for a in v {
        for b in v {
            for c in v {
                pts.push([a, b, c]);
            }
        }
    }
    pts.extend([[1.0, 0.0, 1.0]; 3]);
    pts
}

#[test]
fn the_test_field_reuses_operand_slots() {
    let (_, tape) = field();
    assert!(tape.code.iter().any(|ins| matches!(ins.op, Op::Bin(_) | Op::Un(_)) && (ins.out == ins.a || ins.out == ins.b)));
}

fn assert_grads_match_dual(tape: &Tape, ctx: &Ctx, pts: &[V3], sizes: &[usize], label: &str) {
    for &n in sizes {
        let got = eval_grads(tape, ctx, &pts[..n]);
        for (p, g) in pts[..n].iter().zip(got) {
            let d = eval_dual(tape, ctx, *p);
            assert_eq!(g.map(f64::to_bits), [d[0], d[1], d[2], d[3]].map(f64::to_bits), "{label} at {p:?} in {n}");
        }
    }
}

#[test]
fn batched_gradients_are_each_points_own() {
    let (_, tape) = field();
    let ctx = Ctx::new(0.0, vec![]);
    let pts = points();
    assert!(pts.len() > L && !pts.len().is_multiple_of(L));
    assert_grads_match_dual(&tape, &ctx, &pts, &[1, 2, 8, 9, 16, 17, 32, 33, L, pts.len()], "field");
}

#[test]
fn batched_values_are_each_points_own() {
    let (_, tape) = field();
    let ctx = Ctx::new(0.0, vec![]);
    let pts = points();
    for n in [1, 5, 8, 9, L, pts.len()] {
        let mut got = Vec::new();
        eval_points(&tape, &ctx, &pts[..n], &mut got);
        for (p, v) in pts[..n].iter().zip(got) {
            assert_eq!(v.to_bits(), eval_point(&tape, &ctx, *p).to_bits(), "at {p:?}");
            assert_eq!(v.to_bits(), values(&tape, &ctx, *p).last().unwrap().to_bits(), "at {p:?}");
        }
    }
}

fn undefined_one_by_one(tape: &Tape, ctx: &Ctx, pts: &[V3]) -> Vec<(&'static str, usize, Option<u32>, usize, [u64; 3])> {
    let n = tape.ssa.len();
    let mut owner: Vec<Option<u32>> = vec![None; n];
    for i in (0..n).rev() {
        let ins = &tape.ssa[i];
        let mine = if let Op::Tag(t) = ins.op { Some(t) } else { owner[i] };
        let (args, k) = ins.args();
        for &a in &args[..k] {
            if owner[a as usize].is_none() {
                owner[a as usize] = mine;
            }
        }
    }
    let mut found: Vec<(&'static str, usize, Option<u32>, usize, V3)> = Vec::new();
    for &p in pts {
        let v = values(tape, ctx, p);
        let mut active = vec![false; n];
        let mut bad = Vec::new();
        active[n - 1] = true;
        for i in (0..n).rev() {
            if !active[i] {
                continue;
            }
            let ins = &tape.ssa[i];
            let (a, b, c) = (ins.a as usize, ins.b as usize, ins.c as usize);
            let what = match ins.op {
                Op::Bin(op) => crate::graph::undefined_bin(op, v[a], v[b]),
                Op::Un(op) => crate::graph::undefined_un(op, v[a]),
                _ => None,
            };
            if let Some(what) = what {
                bad.push((i, what));
            }
            match ins.op {
                Op::Select => {
                    active[a] = true;
                    active[if v[a] < 0.0 { b } else { c }] = true;
                }
                Op::Bin(BinOp::Min) => {
                    active[a] |= v[a] <= v[b];
                    active[b] |= v[b] <= v[a];
                }
                Op::Bin(BinOp::Max) => {
                    active[a] |= v[a] >= v[b];
                    active[b] |= v[b] >= v[a];
                }
                _ => {
                    let (args, k) = ins.args();
                    args[..k].iter().for_each(|&x| active[x as usize] = true);
                }
            }
        }
        for (i, what) in bad.into_iter().rev() {
            match found.iter_mut().find(|u| u.1 == i && u.0 == what) {
                Some(u) => u.3 += 1,
                None => found.push((what, i, owner[i], 1, p)),
            }
        }
    }
    found.sort_by_key(|u| std::cmp::Reverse(u.3));
    found.into_iter().map(|(w, i, o, c, p)| (w, i, o, c, p.map(f64::to_bits))).collect()
}

#[test]
fn batched_undefined_cases_are_each_points_own() {
    let (g, tape) = field();
    let ctx = Ctx::new(0.0, vec![]);
    let pts = points();
    let mut kinds = std::collections::HashSet::new();
    let orders = [pts.clone(), pts.iter().rev().copied().collect(), (0..pts.len()).map(|k| pts[k * 7 % pts.len()]).collect::<Vec<_>>()];
    for pts in &orders {
        for n in [1, 2, 15, 16, 17, 64, 65, pts.len()] {
            let got: Vec<_> = undefined_cases(&tape, &ctx, &pts[..n]).into_iter().map(|u| (u.what, u.ins, u.name, u.count, u.at.map(f64::to_bits))).collect();
            assert_eq!(got, undefined_one_by_one(&tape, &ctx, &pts[..n]), "{n} points");
            kinds.extend(got.iter().map(|u| (u.0, u.2.map(|k| g.tag_names[k as usize].clone()))));
        }
    }
    for what in ["division by zero", "ln of a negative", "a negative base to a power that is not a whole number"] {
        assert!(kinds.iter().any(|k| k.0 == what), "{what}: {kinds:?}");
    }
    assert!(kinds.contains(&("division by zero", Some("guarded".to_string()))), "{kinds:?}");
    assert!(kinds.contains(&("ln of a negative", Some("else".to_string()))), "{kinds:?}");
}

#[test]
fn every_operations_batched_gradient_is_each_points_own() {
    let v = [f64::NEG_INFINITY, -1.5, -1.0, -0.0, 0.0, 0.3, 1.0, 2.0, 1e300, f64::INFINITY, f64::NAN];
    let mut pts = Vec::new();
    for a in v {
        for b in v {
            for c in v {
                pts.push([a, b, c]);
            }
        }
    }
    assert!(pts.len() > L && !pts.len().is_multiple_of(L));
    let ctx = Ctx::new(0.0, vec![]);
    let sizes = [1, 3, 8, 13, 16, 31, 32, 50, L, pts.len()];
    let check = |name: String, tape: &Tape| assert_grads_match_dual(tape, &ctx, &pts, &sizes, &name);
    let fields = |g: &mut Graph, op: &dyn Fn(&mut Graph, u32, u32) -> u32| {
        let (x, y, z) = (g.var(Var::X), g.var(Var::Y), g.var(Var::Z));
        let xy = g.mul(x, y);
        let e1 = g.sub(xy, z);
        let e2 = g.add(y, z);
        let e3 = g.mul(z, x);
        let in_place = op(g, e1, e2);
        let apart = op(g, e2, e3);
        let apart = g.mul(apart, e2);
        let f = g.add(in_place, apart);
        g.add(f, e3)
    };
    for op in UnOp::ALL {
        let mut g = Graph::new();
        let f = fields(&mut g, &|g, a, _| g.un(op, a));
        let tape = Tape::new(&g, f);
        assert!(tape.code.iter().any(|i| matches!(i.op, Op::Un(o) if o == op) && i.out == i.a), "{op:?} in place");
        check(format!("{op:?}"), &tape);
    }
    for op in BinOp::ALL {
        let mut g = Graph::new();
        let f = fields(&mut g, &|g, a, b| g.bin(op, a, b));
        check(format!("{op:?}"), &Tape::new(&g, f));
        let mut g = Graph::new();
        let f = fields(&mut g, &|g, a, _| g.bin(op, a, a));
        check(format!("{op:?} of one operand"), &Tape::new(&g, f));
    }
    let mut g = Graph::new();
    let f = fields(&mut g, &|g, a, b| g.select(a, b, a));
    check("select".into(), &Tape::new(&g, f));
}

fn cornered() -> (Tape, Tape) {
    let mut g = Graph::new();
    let (x, y, z) = (g.var(Var::X), g.var(Var::Y), g.var(Var::Z));
    let [xx, yy, zz] = [x, y, z].map(|v| g.un(UnOp::Square, v));
    let s = g.add(xx, yy);
    let s = g.add(s, zz);
    let len = g.un(UnOp::Sqrt, s);
    let one = g.constant(1.0);
    let ball = g.sub(len, one);
    let two = g.constant(2.0);
    let wx = g.mul(two, x);
    let wave = g.un(UnOp::Sin, wx);
    let small = g.constant(0.3);
    let wave = g.mul(small, wave);
    let lift = g.constant(0.4);
    let floor = g.add(z, lift);
    let floor = g.add(floor, wave);
    let r = g.constant(0.5);
    let (ar, br) = (g.sub(ball, r), g.sub(floor, r));
    let guard = g.max(ar, br);
    let reach = g.corner_reach(ball, floor, r, guard);
    let tiny = g.constant(5e-7);
    let fill = g.sub(tiny, reach);
    let sharp = g.min(ball, floor);
    let filled = g.sub(sharp, r);
    let f = g.select(fill, filled, sharp);
    (Tape::new(&g, reach), Tape::new(&g, f))
}

fn corner_points() -> Vec<V3> {
    let mut pts = Vec::new();
    for i in 0..7 {
        for j in 0..7 {
            for k in 0..7 {
                pts.push([-1.6 + 0.53 * i as f64, -1.6 + 0.53 * j as f64, -1.2 + 0.3 * k as f64]);
            }
        }
    }
    pts
}

#[test]
fn batched_corner_checks_are_each_points_own() {
    let ctx = Ctx::new(0.0, vec![]);
    let pts = corner_points();
    assert!(pts.len() > L && !pts.len().is_multiple_of(L));
    let (reach, field) = cornered();
    let (mut filled, mut not) = (0, 0);
    for p in &pts {
        let v = eval_point(&reach, &ctx, *p);
        if v > 5e-7 {
            filled += 1;
        } else if v < 0.0 {
            not += 1;
        }
    }
    assert!(filled > 20 && not > 5, "{filled} filled, {not} not");
    for tape in [reach, field] {
        for n in [1, 5, 8, 9, 17, L, pts.len()] {
            let mut got = Vec::new();
            eval_points(&tape, &ctx, &pts[..n], &mut got);
            let grads = eval_grads(&tape, &ctx, &pts[..n]);
            for ((p, v), g) in pts[..n].iter().zip(got).zip(grads) {
                let one = values(&tape, &ctx, *p).last().unwrap().to_bits();
                assert_eq!(v.to_bits(), one, "at {p:?} in {n}");
                assert_eq!(v.to_bits(), eval_point(&tape, &ctx, *p).to_bits(), "at {p:?} in {n}");
                let d = eval_dual(&tape, &ctx, *p);
                assert_eq!(g.map(f64::to_bits), [d[0], d[1], d[2], d[3]].map(f64::to_bits), "at {p:?} in {n}");
            }
        }
    }
}

#[test]
fn a_corners_bound_read_again_is_its_own() {
    use super::{eval_interval, eval_interval_grad};
    use crate::interval::I;
    let mut g = Graph::new();
    let (x, y, t) = (g.var(Var::X), g.var(Var::Y), g.var(Var::T));
    let p = g.var(Var::Param(0));
    let a = g.sub(x, p);
    let a = g.add(a, t);
    let r = g.constant(0.5);
    let guard = g.sub(y, r);
    let reach = g.corner_reach(a, y, r, guard);
    let tape = std::sync::Arc::new(Tape::new(&g, reach));
    let boxes = [[I::new(0.1, 0.3), I::new(0.0, 0.05), I::point(0.0)], [I::new(0.2, 0.45), I::new(0.1, 0.12), I::point(0.0)]];
    let mut ctxs = vec![Ctx::new(0.0, vec![0.0]), Ctx::new(0.0, vec![0.2]), Ctx::new(0.1, vec![0.0]), Ctx::new(0.0, vec![-0.0]), Ctx::new(0.0, vec![f64::NAN])];
    let mut spanned = Ctx::new(0.0, vec![0.0]);
    spanned.t_span = Some((0.0, 0.2));
    ctxs.push(spanned);
    let bound = |c: &Ctx, b: [I; 3]| {
        let gr = eval_interval_grad(&tape, c, b);
        [eval_interval(&tape, c, b, None), gr.v].map(|v| [v.lo.to_bits(), v.hi.to_bits()])
    };
    let fresh: Vec<_> =
        std::thread::scope(|s| ctxs.iter().flat_map(|c| boxes.map(|b| s.spawn(move || bound(c, b)))).collect::<Vec<_>>().into_iter().map(|h| h.join().unwrap()).collect());
    for _ in 0..2 {
        for (i, c) in ctxs.iter().enumerate() {
            for (j, &b) in boxes.iter().enumerate() {
                assert_eq!(bound(c, b), fresh[2 * i + j], "{c:?} over {b:?}");
            }
        }
    }
    assert!(fresh.iter().step_by(2).skip(1).take(2).all(|b| *b != fresh[0]), "{fresh:?}");
}
