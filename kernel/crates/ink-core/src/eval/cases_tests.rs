use super::{Ctx, ParamSpans, eval_interval_cases, eval_interval_scope, span_mid};
use crate::graph::{BinOp, Graph, NodeId, Var};
use crate::interval::I;
use crate::tape::Tape;
use num_rational::BigRational as Q;

fn q(x: f64) -> Q {
    Q::from_float(x).unwrap()
}

const VARS: [Var; 5] = [Var::T, Var::X, Var::Y, Var::Z, Var::Param(0)];

#[derive(Clone)]
struct Cond {
    node: NodeId,
    k: [Q; 5],
    c: Q,
}

impl Cond {
    fn at(&self, p: &[Q; 5]) -> Q {
        self.k.iter().zip(p).fold(self.c.clone(), |s, (k, x)| s + k * x)
    }
}

fn scope() -> (Ctx, [I; 3], [(f64, f64); 5]) {
    let ranges = [(0.0, 1.0), (0.0, 1.0), (-1.0, 1.0), (0.0, 2.0), (-1.0, 1.0)];
    let ctx = Ctx { t_span: Some(ranges[0]), p_spans: ParamSpans::new([(0, ranges[4])]), ..Ctx::new(span_mid(ranges[0]), vec![0.0]) };
    let b = [1, 2, 3].map(|k| I::new(ranges[k].0, ranges[k].1));
    (ctx, b, ranges)
}

fn form(g: &mut Graph, a: [f64; 5], d: f64) -> Cond {
    let mut node = g.constant(d);
    for (k, &ak) in a.iter().enumerate() {
        if ak != 0.0 {
            let (v, c) = (g.var(VARS[k]), g.constant(ak));
            let term = g.bin(BinOp::Mul, c, v);
            node = g.bin(BinOp::Add, term, node);
        }
    }
    Cond { node, k: a.map(q), c: q(d) }
}

fn scaled(g: &mut Graph, c: &Cond, k: f64) -> Cond {
    let kn = g.constant(k);
    Cond { node: g.bin(BinOp::Mul, c.node, kn), k: c.k.clone().map(|a| a * q(k)), c: &c.c * q(k) }
}

fn cases(g: &mut Graph, sel: &[(&Cond, f64, f64)]) -> I {
    let mut f = g.constant(0.0);
    for &(c, lo, hi) in sel {
        let (l, h) = (g.constant(lo), g.constant(hi));
        let s = g.select(c.node, l, h);
        f = g.bin(BinOp::Add, f, s);
    }
    let (ctx, b, _) = scope();
    eval_interval_cases(&Tape::new(g, f), &ctx, b)
}

#[test]
fn multiples_of_one_form_switch_together_in_time() {
    let mut g = Graph::new();
    let c = form(&mut g, [3.0, 0.0, 0.0, 0.0, 0.0], -1.0);
    let six = form(&mut g, [6.0, 0.0, 0.0, 0.0, 0.0], -2.0);
    let neg = form(&mut g, [-6.0, 0.0, 0.0, 0.0, 0.0], 2.0);
    assert_eq!(cases(&mut g, &[(&c, 0.0, 1.0), (&six, 1.0, 0.0)]), I::point(1.0));
    assert_eq!(cases(&mut g, &[(&six, 0.0, 1.0), (&c, 1.0, 0.0)]), I::point(1.0));
    assert_eq!(cases(&mut g, &[(&c, 0.0, 1.0), (&neg, 0.0, 1.0)]), I::new(1.0, 2.0));
    let seven = form(&mut g, [7.0, 0.0, 0.0, 0.0, 0.0], -1.0);
    let half = scaled(&mut g, &seven, 0.5);
    let k3 = g.constant(3.0);
    let third = Cond { node: g.bin(BinOp::Div, seven.node, k3), ..seven.clone() };
    let minus = Cond { node: g.neg(seven.node), ..seven.clone() };
    assert_eq!(cases(&mut g, &[(&half, 0.0, 1.0), (&third, 1.0, 0.0)]), I::point(1.0));
    assert_eq!(cases(&mut g, &[(&half, 0.0, 1.0), (&minus, 0.0, 1.0)]), I::new(1.0, 2.0));
}

#[test]
fn multiples_of_one_half_plane_switch_together() {
    let mut g = Graph::new();
    let a = [0.0, 1.0, 2.0, -3.0, 0.0];
    let c = form(&mut g, a, 0.5);
    let neg = form(&mut g, a.map(|k| -2.0 * k), -1.0);
    let same = form(&mut g, a.map(|k| 4.0 * k), 2.0);
    assert_eq!(cases(&mut g, &[(&c, 0.0, 1.0), (&same, 1.0, 0.0)]), I::point(1.0));
    assert_eq!(cases(&mut g, &[(&c, 0.0, 1.0), (&neg, 0.0, 1.0)]), I::new(1.0, 2.0));
    let off = form(&mut g, a.map(|k| 4.0 * k), 2.0f64.next_up());
    assert_eq!(cases(&mut g, &[(&c, 0.0, 1.0), (&off, 1.0, 0.0)]), I::new(0.0, 2.0));
}

#[test]
fn only_a_constant_multiple_switches_together() {
    let mut g = Graph::new();
    let c = form(&mut g, [3.0, 0.0, 0.0, 0.0, 0.0], -1.0);
    let near = form(&mut g, [1.0, 0.0, 0.0, 0.0, 0.0], -(1.0f64 / 3.0));
    assert_eq!(cases(&mut g, &[(&c, 0.0, 1.0), (&near, 1.0, 0.0)]), I::new(0.0, 2.0));
    for v in [Var::T, Var::Param(0)] {
        let x = g.var(v);
        let times = Cond { node: g.bin(BinOp::Mul, x, c.node), ..c.clone() };
        assert_eq!(cases(&mut g, &[(&c, 0.0, 1.0), (&times, 1.0, 0.0)]), I::new(0.0, 2.0));
    }
    let (_, b, _) = scope();
    for (p, both) in [(3.0, Some(I::point(1.0))), (-3.0, Some(I::new(1.0, 2.0))), (0.0, None)] {
        let ctx = Ctx { t_span: Some((0.0, 1.0)), ..Ctx::new(0.5, vec![p]) };
        let x = g.var(Var::Param(0));
        let times = g.bin(BinOp::Mul, x, c.node);
        let (zero, one) = (g.constant(0.0), g.constant(1.0));
        let (s1, s2) = (g.select(c.node, zero, one), g.select(times, if p < 0.0 { zero } else { one }, if p < 0.0 { one } else { zero }));
        let f = g.bin(BinOp::Add, s1, s2);
        let v = eval_interval_cases(&Tape::new(&g, f), &ctx, b);
        assert_eq!(v, both.unwrap_or(I::new(0.0, 1.0)), "param {p}");
    }
}

struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    fn below(&mut self, n: usize) -> usize {
        (self.next() % n as u64) as usize
    }
    fn pick<T: Copy>(&mut self, xs: &[T]) -> T {
        xs[self.below(xs.len())]
    }
    fn unit(&mut self) -> f64 {
        (self.next() >> 11) as f64 / (1u64 << 53) as f64
    }
}

#[test]
fn bounds_by_case_hold_fields_switching_together() {
    let (ctx, b, ranges) = scope();
    let mut rng = Rng(0x5eed);
    let (mut narrower, mut checked) = (0, 0);
    for field in 0..1500 {
        let mut g = Graph::new();
        let nforms = 1 + rng.below(3);
        let mut forms = Vec::new();
        for _ in 0..nforms {
            let mut a = [0.0f64; 5];
            let reads: &[usize] = rng.pick(&[&[0][..], &[4], &[1], &[1, 2], &[1, 2, 3], &[0, 1]]);
            for &k in reads {
                a[k] = rng.pick(&[1.0, -1.0, 3.0, -2.0, 0.5, 0.1, 7.0, -0.3]);
            }
            let zero = rng.pick(&[1.0 / 3.0, 0.5, 1.0 / 7.0, 2.0 / 9.0, 0.3, 0.0, 0.25]);
            forms.push((a, zero));
        }
        let mut conds = Vec::new();
        for _ in 0..2 + rng.below(4) {
            let (a, zero) = rng.pick(&forms);
            let d = -zero * a.iter().map(|k: &f64| k.abs()).sum::<f64>() * 0.5;
            let base = form(&mut g, a, d);
            let c = match rng.below(7) {
                0 => base,
                1 => scaled(&mut g, &base, rng.pick(&[2.0, -2.0, 3.0, -0.25, 7.0, -6.0])),
                2 => {
                    let k = rng.pick(&[3.0, -3.0, 0.1]);
                    let kn = g.constant(k);
                    let node = g.bin(BinOp::Div, base.node, kn);
                    let r = q(k).recip();
                    Cond { node, k: base.k.map(|x| x * &r), c: base.c * &r }
                }
                3 => Cond { node: g.neg(base.node), k: base.k.map(|x| -x), c: -base.c },
                4 => {
                    let k = rng.pick(&[2.0, -4.0, 3.0, -6.0]);
                    form(&mut g, a.map(|x| x * k), d * k)
                }
                5 => form(&mut g, a, d.next_up()),
                _ => {
                    let zero = g.constant(0.0);
                    Cond { node: g.bin(BinOp::Sub, zero, base.node), k: base.k.map(|x| -x), c: -base.c }
                }
            };
            conds.push(c);
        }
        let mut sel: Vec<(usize, f64, f64)> = Vec::new();
        let mut f = g.constant(0.0);
        for _ in 0..2 + rng.below(4) {
            let (c, lo, hi) = (rng.below(conds.len()), rng.pick(&[0.0, 1.0, -2.0, 5.0]), rng.pick(&[0.0, 1.0, 3.0, -1.0]));
            let (l, h) = (g.constant(lo), g.constant(hi));
            let s = g.select(conds[c].node, l, h);
            f = g.bin(BinOp::Add, f, s);
            sel.push((c, lo, hi));
        }
        let tape = Tape::new(&g, f);
        let v = eval_interval_cases(&tape, &ctx, b);
        let wide = eval_interval_scope(&tape, &ctx, b, None);
        narrower += usize::from(v.hi - v.lo < wide.hi - wide.lo);
        let value = |p: &[Q; 5]| sel.iter().map(|&(c, lo, hi)| if conds[c].at(p) < q(0.0) { lo } else { hi }).sum::<f64>();
        let inside = |p: &[Q; 5]| p.iter().zip(&ranges).all(|(x, r)| q(r.0) <= *x && *x <= q(r.1));
        let mut points: Vec<[Q; 5]> = Vec::new();
        for _ in 0..40 {
            points.push(ranges.map(|r| q(r.0 + (r.1 - r.0) * rng.unit())));
        }
        for c in &conds {
            for _ in 0..8 {
                let mut p = ranges.map(|r| {
                    let mid = r.0 + (r.1 - r.0) * rng.unit();
                    q(rng.pick(&[r.0, r.1, mid]))
                });
                let Some(lead) = (0..5).find(|&k| c.k[k] != q(0.0)) else { continue };
                p[lead] = q(0.0);
                p[lead] = -c.at(&p) / &c.k[lead];
                if inside(&p) {
                    assert_eq!(c.at(&p), q(0.0));
                    points.push(p);
                }
            }
        }
        for p in &points {
            let x = value(p);
            checked += 1;
            assert!(v.lo <= x && x <= v.hi, "field {field}: {x} at {p:?} outside {v:?}");
        }
    }
    eprintln!("{checked} values checked; the bound by cases narrower than the scope's in {narrower} of 1500 fields");
    assert!(narrower > 300, "{narrower}");
}
