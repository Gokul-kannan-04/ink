use super::{Ctx, eval_grads, eval_interval, eval_interval_grad, eval_point};
use crate::graph::{BinOp, Graph, NodeId, UnOp, Var};
use crate::interval::I;
use crate::tape::Tape;

fn remainder(p: f64, outer: impl Fn(&mut Graph, NodeId) -> NodeId) -> Tape {
    let mut g = Graph::new();
    let (x, p) = (g.var(Var::X), g.constant(p));
    let d = g.bin(BinOp::Div, x, p);
    let f = g.un(UnOp::Floor, d);
    let k = g.mul(p, f);
    let r = g.sub(x, k);
    let root = outer(&mut g, r);
    let tape = Tape::new(&g, root);
    assert!(!tape.remainders.is_empty());
    tape
}

fn bounds(tape: &Tape, lo: f64, hi: f64, xs: &[f64]) -> (I, I, Vec<f64>) {
    let ctx = Ctx::new(0.0, vec![]);
    let b = [I::new(lo, hi), I::point(0.0), I::point(0.0)];
    let pts: Vec<[f64; 3]> = xs.iter().map(|&x| [x, 0.0, 0.0]).collect();
    let rs = pts.iter().zip(eval_grads(tape, &ctx, &pts)).map(|(p, d)| {
        let r = eval_point(tape, &ctx, *p);
        assert!(r.to_bits() == d[0].to_bits() || r.is_nan() && d[0].is_nan(), "{r} {} at {}", d[0], p[0]);
        r
    });
    (eval_interval(tape, &ctx, b, None), eval_interval_grad(tape, &ctx, b).v, rs.collect())
}

fn holds(v: I, x: f64) -> bool {
    if x.is_nan() { v == I::ENTIRE } else { v.contains(x) }
}

#[test]
fn an_overflowing_remainder_is_in_its_bounds() {
    let tape = remainder(0.5, |g, r| {
        let one = g.constant(1.0);
        g.sub(one, r)
    });
    for (tape, lo, hi, x, at) in [(&tape, -1e308, -1e307, -1e308, f64::NEG_INFINITY), (&remainder(5e-324, |_, r| r), 0.5, 2.0, 1.0, f64::NEG_INFINITY)] {
        let (v, g, r) = bounds(tape, lo, hi, &[x]);
        assert_eq!(r[0], at, "at {x:e}");
        assert!(holds(v, r[0]) && holds(g, r[0]), "{} outside {v:?} {g:?} at {x:e}", r[0]);
    }
}

#[test]
fn a_remainders_bounds_are_its_divisors_where_floats_keep_it() {
    let ps = [0.5, 0.7, 3.358, 10.0, 0.1, 1e-3, 1e-300, 5e-324, 1e150, 1e308, f64::MAX];
    let mut state = 0u64;
    let mut rnd = move || {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        (state >> 11) as f64 / (1u64 << 53) as f64
    };
    let (mut narrowed, mut not) = (0, 0);
    for p in ps.into_iter().flat_map(|p| [p, -p]) {
        let mut centres = vec![0.0, 1.0, 1000.684, 7997667.347897253, 1e6, 1e15 * p, 1e150, 1e295, 1e307, 1e308, f64::MAX];
        centres.extend((0..40).map(|_| (10f64.powf(rnd() * 15.0)).round() * p));
        for c in centres.into_iter().filter(|c| c.is_finite()).flat_map(|c| [c, -c]) {
            for h in [0.0, c.abs() * 1e-15, p.abs(), c.abs() * 0.5] {
                let (lo, hi) = (c - h, c + h);
                let (lo, hi) = (if lo.is_finite() { lo } else { c }, if hi.is_finite() { hi } else { c });
                let mut xs = vec![lo, hi, c];
                let (mut up, mut down) = (c, c);
                for _ in 0..4 {
                    (up, down) = (up.next_up(), down.next_down());
                    xs.extend([up, down]);
                }
                xs.extend((0..16).map(|_| lo + (hi - lo) * rnd()));
                xs.retain(|x| (lo..=hi).contains(x));
                let (v, g, rs) = bounds(&remainder(p, |_, r| r), lo, hi, &xs);
                let m = lo.abs().max(hi.abs());
                let e = (m + p.abs()) * 2f64.powi(-51) + f64::MIN_POSITIVE;
                let within = I::new((p.min(0.0) - e).next_down(), (p.max(0.0) + e).next_up());
                for (x, r) in xs.iter().zip(rs) {
                    assert!(holds(v, r) && holds(g, r), "{r} outside {v:?} {g:?} at {x:e} mod {p:e} over [{lo:e}, {hi:e}]");
                }
                if m + p.abs() < 1e300 && m / p.abs() < 1e300 {
                    narrowed += 1;
                    assert!(within.lo <= v.lo && v.hi <= within.hi && within.lo <= g.lo && g.hi <= within.hi, "{v:?} {g:?} over [{lo:e}, {hi:e}] mod {p:e}");
                } else {
                    not += 1;
                }
            }
        }
    }
    assert!(narrowed > 1000 && not > 100, "{narrowed} {not}");
}

#[test]
fn a_remainder_floats_take_past_its_divisors_step_is_in_its_bounds() {
    let mut g = Graph::new();
    let (x, ten, a0, p) = (g.var(Var::X), g.constant(10.0), g.constant(1.7), g.constant(0.1));
    let s = g.sub(x, ten);
    let a = g.bin(BinOp::Max, a0, s);
    let d = g.bin(BinOp::Div, a, p);
    let f = g.un(UnOp::Floor, d);
    let k = g.mul(p, f);
    let r = g.sub(a, k);
    let tape = Tape::new(&g, r);
    assert!(!tape.remainders.is_empty());
    for (lo, hi) in [(0.0, 1.0), (0.0, 20.0), (11.0, 11.5)] {
        let (v, gr, rs) = bounds(&tape, lo, hi, &[lo, 0.5 * (lo + hi), hi]);
        assert!(rs[0] == 1.7 - 0.1 * 17.0 && rs[0] < 0.0, "{}", rs[0]);
        for r in rs {
            assert!(holds(v, r) && holds(gr, r), "{r} outside {v:?} {gr:?} over [{lo}, {hi}]");
        }
        assert!(v.lo > -1e-14 && v.hi < 0.1 + 1e-14, "{v:?}");
    }
}
