use crate::view::ModelView;
use crate::{Doc, Item, Link, Xf};
use ink_core::V3;
use ink_core::eval::Ctx;
use ink_core::graph::{BinOp, UnOp};
use ink_core::interval::{I, add_o, add_up, bin, mag, mul_o, mul_up, sqrt_up, sub_o};
use ink_core::tape::Tape;
use ink_kernel::query;
use ink_kernel::rigid::Rigid;

pub fn candidate_pairs(bounds: &[Option<(V3, V3, f64)>], whole: &[bool], over: &[Vec<((f64, f64), (V3, V3))>], kinds: &[&[bool]]) -> (Vec<(usize, usize)>, usize, Vec<usize>) {
    let throughout: Vec<[((f64, f64), (V3, V3)); 1]> = bounds.iter().map(|b| [((f64::NEG_INFINITY, f64::INFINITY), b.map_or(([0.0; 3], [0.0; 3]), |b| (b.0, b.1)))]).collect();
    let pieces = |i: usize| -> &[((f64, f64), (V3, V3))] { over.get(i).filter(|p| !p.is_empty()).map_or(&throughout[i], |p| p) };
    let moves = |i: usize| over.get(i).is_some_and(|p| !p.is_empty());
    let mut order: Vec<usize> = (0..bounds.len()).filter(|&i| whole[i] && bounds[i].is_some()).collect();
    order.sort_by(|&i, &j| bounds[i].unwrap().0[0].total_cmp(&bounds[j].unwrap().0[0]));
    let mut candidates = Vec::new();
    for (k, &i) in order.iter().enumerate() {
        let bi = bounds[i].unwrap();
        for &j in &order[k + 1..] {
            let bj = bounds[j].unwrap();
            if bj.0[0] > bi.1[0] {
                break;
            }
            if (1..3).all(|d| bi.0[d] <= bj.1[d] && bj.0[d] <= bi.1[d]) && !((moves(i) || moves(j)) && crate::motion::apart_over(pieces(i), pieces(j))) {
                candidates.push((i.min(j), i.max(j)));
            }
        }
    }
    let pairs = |n: usize| n * (n.max(1) - 1) / 2;
    let boxed_apart = pairs(order.len()) - candidates.len();
    let apart_among = |kind: &[bool]| pairs(order.iter().filter(|&&i| kind[i]).count()) - candidates.iter().filter(|&&(i, j)| kind[i] && kind[j]).count();
    let among = kinds.iter().map(|k| apart_among(k)).collect();
    for i in (0..bounds.len()).filter(|&i| !whole[i]) {
        for j in (0..bounds.len()).filter(|&j| j != i && !(whole[j] && bounds[j].is_none())) {
            candidates.push((i.min(j), i.max(j)));
        }
    }
    candidates.sort();
    candidates.dedup();
    (candidates, boxed_apart, among)
}

pub const FRAME_SHARE: f64 = 1.0 / (1u64 << 20) as f64;

pub struct Framed {
    pub items: [(u32, (V3, V3, f64)); 2],
    pub zone: Option<u32>,
    pub region: (V3, V3),
    pub at: Rigid,
    entries: [I; 12],
    pub error: f64,
    pub stretch: (f64, f64),
    pub det: I,
    exact_turn: bool,
}

impl Framed {
    pub fn asked(tol: f64) -> f64 {
        tol * (1.0 - FRAME_SHARE)
    }

    pub fn world(&self, c: V3) -> (V3, f64) {
        let p = self.at.apply(c);
        let mut e = 0.0;
        for (i, &pi) in p.iter().enumerate() {
            let mut x = self.entries[9 + i];
            for (j, &cj) in c.iter().enumerate() {
                x = add_o(x, mul_o(self.entries[3 * i + j], I::point(cj)));
            }
            let d = mag(sub_o(x, I::point(pi)));
            e = add_up(e, mul_up(d, d));
        }
        (p, sqrt_up(e))
    }

    pub fn cube(&self, tol: f64, off: f64) -> f64 {
        let ball = mul_up(tol, sqrt_up(3.0));
        let general = add_up(bin(BinOp::Div, I::point(add_up(ball, off)), I::point(self.stretch.0)).0.hi, self.error);
        if !self.exact_turn {
            return general;
        }
        let column = (0..3).map(|j| (0..3).fold(0.0, |s, i| add_up(s, mag(self.entries[3 * i + j])))).fold(0.0, f64::max);
        general.min(add_up(add_up(mul_up(tol, column), off), self.error))
    }
}

pub fn framed(v: &mut ModelView, a: &Item, b: &Item, zones: &[(u32, &str)], tol: f64) -> Option<Framed> {
    if !(tol > 0.0) {
        return None;
    }
    let mut k = a.links.iter().zip(&b.links).take_while(|(x, y)| x.path == y.path).count();
    let mut ends = Vec::with_capacity(zones.len());
    for &(f, end) in zones {
        let (it, m) = [a, b].into_iter().find_map(|it| it.links.iter().position(|l| l.path == end).map(|m| (it, m + 1)))?;
        k = k.min(m);
        ends.push((f, it, m));
    }
    let fold = |doc: &mut Doc, from: Xf, links: &[Link]| links.iter().fold(from, |x, l| doc.compose(&l.at, &x));
    let id = v.doc.identity();
    let mut s = fold(&mut v.doc, id, &a.links[..k]);
    let mut fields: Vec<(u32, Xf, Xf)> = Vec::with_capacity(2 + ends.len());
    for it in [a, b] {
        let (_, w) = it.instance.as_ref()?;
        let q = fold(&mut v.doc, id, &it.links[k..]);
        fields.push((it.shape, q, *w));
    }
    for &(f, it, m) in &ends {
        let q = fold(&mut v.doc, id, &it.links[k..m]);
        let w = fold(&mut v.doc, id, &it.links[..m]);
        fields.push((f, q, w));
    }
    if let Some((n, q)) = anchored(v, [a, b], &fields, tol) {
        s = v.doc.compose(&fields[n].1, &s);
        for (f, q) in fields.iter_mut().zip(q) {
            f.1 = q;
        }
    }
    if s == id {
        return None;
    }
    let entries_of = |x: &Xf| -> [u32; 12] { std::array::from_fn(|j| if j < 9 { x.r[j / 3][j % 3] } else { x.t[j - 9] }) };
    let moving = v.motion.filter(|&span| crate::claims::moves(v, &entries_of(&s), span));
    let mut items = [(0, ([0.0; 3], [0.0; 3], 0.0)); 2];
    for (n, it) in [a, b].into_iter().enumerate() {
        let (body, _) = it.instance.as_ref()?;
        let l = v.local_at(body, &fields[n].1)?;
        let (lo, hi, h) = v.bounds(l.shape)?;
        let (lo, hi) = l.world_box(lo, hi);
        items[n] = (v.doc.warped(it.shape, &fields[n].1), (lo, hi, h));
    }
    let (ba, bb) = (items[0].1, items[1].1);
    let (lo, hi): (V3, V3) = (std::array::from_fn(|d| ba.0[d].max(bb.0[d])), std::array::from_fn(|d| ba.1[d].min(bb.1[d])));
    let (lo, hi): (V3, V3) = (std::array::from_fn(|d| lo[d].min(hi[d])), std::array::from_fn(|d| lo[d].max(hi[d])));
    let pad = 1e-6 * query::max_extent(lo, hi).max(1e-9);
    let region = (lo.map(|x| x - pad), hi.map(|x| x + pad));
    let mut zone = None;
    for (f, q, _) in &fields[2..] {
        let z = v.doc.warped(*f, q);
        zone = Some(zone.map_or(z, |u| v.doc.g.min(u, z)));
    }
    let bound = |v: &ModelView, n: u32| -> Option<I> {
        let e = match v.doc.g.as_const(n) {
            Some(c) => I::point(c),
            None => ink_core::eval::eval_interval(&Tape::new(&v.doc.g, n), &v.ctx, [I::ENTIRE; 3], None),
        };
        (e.lo.is_finite() && e.hi.is_finite()).then_some(e)
    };
    let read = |v: &ModelView, x: &Xf| -> Option<([[I; 3]; 3], [I; 3])> {
        let mut r = [[I::point(0.0); 3]; 3];
        let mut t = [I::point(0.0); 3];
        for i in 0..3 {
            for j in 0..3 {
                r[i][j] = bound(v, x.r[i][j])?;
            }
            t[i] = bound(v, x.t[i])?;
        }
        Some((r, t))
    };
    let (rs, ts) = read(v, &s)?;
    let scope = match moving {
        Some(span) => Ctx { t_span: Some(span), ..v.ctx.clone() },
        None => v.ctx.clone(),
    };
    let turn = ink_kernel::rigid::turn_bounds(&v.doc.g, &s.r, &scope)?;
    let grow = 2.0 * tol;
    let far: V3 = std::array::from_fn(|d| sub_o(I::point(region.0[d]), I::point(grow)).lo.abs().max(add_o(I::point(region.1[d]), I::point(grow)).hi.abs()));
    let least = |skew: f64| sub_o(I::point(1.0), I::point(skew)).lo.max(0.0).sqrt().next_down();
    let mut error = 0.0f64;
    for (_, q, w) in &fields {
        let skew = ink_kernel::rigid::turn_bounds(&v.doc.g, &q.r, &v.ctx)?.skew;
        let (m, d): ([I; 9], [I; 3]) = match moving {
            Some(_) => ink_kernel::rigid::frame_delta(&v.doc.g, &scope, &entries_of(&s), &entries_of(q), &entries_of(w))?,
            None => {
                let ((rq, tq), (rw, tw)) = (read(v, q)?, read(v, w)?);
                let d = std::array::from_fn(|i| (0..3).fold(I::point(0.0), |d, k| add_o(add_o(d, mul_o(rw[k][i], sub_o(ts[k], tw[k]))), mul_o(rq[k][i], tq[k]))));
                let m = std::array::from_fn(|ij| {
                    let (i, j) = (ij / 3, ij % 3);
                    sub_o((0..3).fold(I::point(0.0), |m, k| add_o(m, mul_o(rw[k][i], rs[k][j]))), rq[j][i])
                });
                (m, d)
            }
        };
        let (mut delta, mut norm) = (0.0, 0.0);
        for i in 0..3 {
            let mut e = mag(d[i]);
            for j in 0..3 {
                let m = mag(m[3 * i + j]);
                e = add_up(e, mul_up(m, far[j]));
                norm = add_up(norm, mul_up(m, m));
            }
            delta = add_up(delta, mul_up(e, e));
        }
        let room = sub_o(I::point(least(skew)), I::point(sqrt_up(norm))).lo;
        if !(room > 0.0) {
            return None;
        }
        error = error.max(bin(BinOp::Div, I::point(sqrt_up(delta)), I::point(room)).0.hi);
    }
    let det = ink_core::interval::un(UnOp::Abs, turn.det);
    let stretch = (least(turn.skew), sqrt_up(add_up(1.0, turn.skew)));
    if !(det.lo > 0.0 && stretch.0 > 0.0 && mul_up(stretch.1, add_up(Framed::asked(tol), error)) <= tol) {
        return None;
    }
    let mut entries = [I::point(0.0); 12];
    for i in 0..3 {
        entries[3 * i..3 * i + 3].copy_from_slice(&rs[i]);
        entries[9 + i] = ts[i];
    }
    let num = |n: u32| v.doc.scalar(n, &v.ctx);
    let at = Rigid::from_entries(std::array::from_fn(|j| if j < 9 { num(s.r[j / 3][j % 3]) } else { num(s.t[j - 9]) }));
    Some(Framed { items, zone, region, at, entries, error, stretch, det, exact_turn: turn.skew == 0.0 })
}

fn anchored(v: &mut ModelView, ends: [&Item; 2], fields: &[(u32, Xf, Xf)], tol: f64) -> Option<(usize, Vec<Xf>)> {
    let mut boxes = [([0.0; 3], [0.0; 3]); 2];
    let mut bodies = [""; 2];
    for (n, it) in ends.into_iter().enumerate() {
        bodies[n] = &it.instance.as_ref()?.0;
        let (lo, hi, _) = v.bounds(v.doc.body(bodies[n])?.shape)?;
        boxes[n] = (lo, hi);
    }
    let extent = |(lo, hi): (V3, V3)| query::max_extent(lo, hi);
    let n = usize::from(extent(boxes[1]) < extent(boxes[0]));
    v.local_at(bodies[n], &fields[n].1)?;
    let nums: Vec<Rigid> = fields.iter().map(|(_, q, _)| v.numbers(q)).collect::<Option<_>>()?;
    let anchor = nums[n];
    let (lo, hi) = boxes[n];
    let reach = lo.iter().chain(&hi).fold(tol, |m, x| m.max(x.abs()));
    let fine = tol / (1u64 << 24) as f64;
    let below = |x: f64| (x >= f64::MIN_POSITIVE).then(|| f64::from_bits(x.to_bits() & 0xfff0_0000_0000_0000));
    let (gt, gr) = (below(fine)?, below((fine / reach).min(crate::view::RIGID / 64.0))?);
    let id = v.doc.identity();
    let g = &mut v.doc.g;
    let mut on = |x: f64, step: f64| g.constant((x / step).round() * step + 0.0);
    let q = (0..nums.len())
        .map(|f| match f == n {
            true => id,
            false => {
                let x = nums[f];
                let r = std::array::from_fn(|i| std::array::from_fn(|j| on((0..3).map(|k| anchor.r[k][i] * x.r[k][j]).sum(), gr)));
                let t = std::array::from_fn(|i| on((0..3).map(|k| anchor.r[k][i] * (x.t[k] - anchor.t[k])).sum(), gt));
                Xf { r, t }
            }
        })
        .collect();
    Some((n, q))
}
