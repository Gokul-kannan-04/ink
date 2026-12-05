use super::*;

pub(super) fn relabel(g: &mut ink_core::graph::Graph, f: u32, m: &[[f64; 3]; 3]) -> u32 {
    let xyz = [Var::X, Var::Y, Var::Z];
    let map: Vec<(Var, u32)> = (0..3)
        .map(|i| {
            let (j, s) = (0..3).find_map(|j| (m[i][j] != 0.0).then_some((j, m[i][j]))).expect("a signed permutation");
            let q = g.var(xyz[j]);
            (xyz[i], if s > 0.0 { q } else { g.neg(q) })
        })
        .collect();
    g.subst(f, &map)
}

fn fixed_params(v: &mut ModelView, f: u32) -> u32 {
    let ks: Vec<u32> = v
        .doc
        .g
        .reachable(&[f])
        .into_iter()
        .filter_map(|n| match v.doc.g.nodes[n as usize] {
            Node::Var(Var::Param(k)) if v.ctx.p_spans.get(k).is_none() => Some(k),
            _ => None,
        })
        .collect();
    let fixed: Vec<(Var, u32)> = ks.into_iter().map(|k| (Var::Param(k), v.doc.g.constant(v.ctx.params[k as usize]))).collect();
    if fixed.is_empty() { f } else { v.doc.g.subst(f, &fixed) }
}

// For z-turn-invariant subfields F, F(R^T(p - T)) = F(p - (T + R*l - l)) = F(p - moved) exactly.
pub(super) fn split_about(v: &mut ModelView, f: u32, turn: &Xf, centre: [f64; 2], moved: [u32; 3]) -> Option<u32> {
    let f = fixed_params(v, f);
    let invariant = ink_core::symmetry::carried(&v.doc.g, f, centre, None).invariant;
    if invariant.is_empty() {
        return None;
    }
    let (z, o) = (v.doc.g.constant(0.0), v.doc.g.constant(1.0));
    let moved = Xf { r: [[o, z, z], [z, o, z], [z, z, o]], t: moved };
    let (tm, mm) = (v.doc.inverse_map(turn), v.doc.inverse_map(&moved));
    Some(split(&mut v.doc.g, f, &invariant, &tm, &mm))
}

fn split(g: &mut ink_core::graph::Graph, n: u32, inv: &std::collections::HashSet<u32>, tm: &[(Var, u32)], mm: &[(Var, u32)]) -> u32 {
    if inv.contains(&n) {
        return g.subst(n, mm);
    }
    match g.nodes[n as usize] {
        Node::Bin(op @ (BinOp::Min | BinOp::Max), a, b) => {
            let (a, b) = (split(g, a, inv, tm, mm), split(g, b, inv, tm, mm));
            g.bin(op, a, b)
        }
        Node::Un(UnOp::Neg, a) => {
            let a = split(g, a, inv, tm, mm);
            g.neg(a)
        }
        Node::Tag(_, a) | Node::Lipschitz(a, ..) => split(g, a, inv, tm, mm),
        _ => g.subst(n, tm),
    }
}

// Equivalent to R^T(p - T) with T = -R*k, avoiding interval blowup from rotating a far origin and back.
pub(super) fn about_own(v: &mut ModelView, f: u32, rel: &Xf, k: [u32; 3], about_z: bool) -> u32 {
    let g = &mut v.doc.g;
    let p = [Var::X, Var::Y, Var::Z].map(|x| g.var(x));
    let tm: Vec<(Var, u32)> = [Var::X, Var::Y, Var::Z]
        .into_iter()
        .enumerate()
        .map(|(i, var)| {
            let mut acc = g.constant(0.0);
            for (j, &pj) in p.iter().enumerate() {
                let m = g.mul(rel.r[j][i], pj);
                acc = g.add(acc, m);
            }
            (var, g.add(acc, k[i]))
        })
        .collect();
    let centre = (g.as_const(k[0]), g.as_const(k[1]));
    if let (true, (Some(x), Some(y))) = (about_z, centre) {
        let f = fixed_params(v, f);
        let invariant = ink_core::symmetry::carried(&v.doc.g, f, [x, y], None).invariant;
        if !invariant.is_empty() {
            let g = &mut v.doc.g;
            let mm = vec![(Var::X, g.add(p[0], k[0])), (Var::Y, g.add(p[1], k[1])), tm[2]];
            return split(g, f, &invariant, &tm, &mm);
        }
    }
    v.doc.g.subst(f, &tm)
}

pub(super) struct Pivot {
    pub(super) l: [f64; 2],
    pub(super) c: [f64; 3],
    pub(super) delta: f64,
}

pub(super) fn pivot(v: &mut ModelView, f: u32, rel: &Xf, span: (f64, f64), tol: f64) -> Option<Pivot> {
    let k = v.t_param();
    let tk = v.doc.g.var(Var::Param(k));
    let rel = Xf { r: rel.r.map(|row| row.map(|n| v.doc.g.subst(n, &[(Var::T, tk)]))), t: rel.t.map(|n| v.doc.g.subst(n, &[(Var::T, tk)])) };
    let scope = v.ctx.clone();
    let over = |s: (f64, f64)| Ctx { t: ink_core::eval::span_mid(s), t_span: None, ..scope.with_band(k, s) };
    let tape = |v: &ModelView, n: u32| Tape::new(&v.doc.g, n);
    let (r, t) = (rel.r.map(|row| row.map(|n| tape(v, n))), rel.t.map(|n| tape(v, n)));
    let at = |s: f64| {
        let c = over((s, s));
        let e = |x: &Tape| ink_core::eval::eval_interval_scope(x, &c, [interval::I::point(0.0); 3], None).mid();
        (r.each_ref().map(|row| row.each_ref().map(e)), t.each_ref().map(e))
    };
    let n = claims::SAMPLES - 1;
    let moments: Vec<_> = (0..=n).map(|i| at(span.0 + (span.1 - span.0) * i as f64 / n as f64)).collect();
    let (r0, t0) = moments[0];
    let apart = |m: &([[f64; 3]; 3], [f64; 3])| (m.0[0][0] - r0[0][0]).hypot(m.0[1][0] - r0[1][0]);
    let (r1, t1) = *moments.iter().max_by(|x, y| apart(x).total_cmp(&apart(y)))?;
    let (a, b, c, d) = (r0[0][0] - r1[0][0], r0[0][1] - r1[0][1], r0[1][0] - r1[1][0], r0[1][1] - r1[1][1]);
    let det = a * d - b * c;
    if !(det.abs() > 0.0 && det.is_finite()) {
        return None;
    }
    let (u, w) = (t1[0] - t0[0], t1[1] - t0[1]);
    let fit = [(d * u - b * w) / det, (a * w - c * u) / det];
    let f = fixed_params(v, f);
    let centres = ink_core::symmetry::centres(&v.doc.g, f);
    let l: [f64; 2] = std::array::from_fn(|i| *centres[i].iter().min_by(|x, y| (*x - fit[i]).abs().total_cmp(&(*y - fit[i]).abs())).expect("0 is a centre"));
    let image = |m: &([[f64; 3]; 3], [f64; 3])| -> [f64; 3] { std::array::from_fn(|k| m.0[k][0] * l[0] + m.0[k][1] * l[1] + m.1[k]) };
    let c = image(&at(ink_core::eval::span_mid(span)));
    if moments.iter().any(|m| (0..3).map(|k| (image(m)[k] - c[k]).abs()).sum::<f64>() >= tol) {
        return None;
    }
    let g = &mut v.doc.g;
    let drift: Vec<Tape> = (0..3)
        .map(|k| {
            let (lx, ly, ck) = (g.constant(l[0]), g.constant(l[1]), g.constant(c[k]));
            let (x, y) = (g.bin_real(BinOp::Mul, rel.r[k][0], lx), g.bin_real(BinOp::Mul, rel.r[k][1], ly));
            let s = g.bin_real(BinOp::Add, x, y);
            let s = g.bin_real(BinOp::Add, s, rel.t[k]);
            let e = g.bin_real(BinOp::Sub, s, ck);
            Tape::new(g, e)
        })
        .collect();
    let bound = |s: (f64, f64)| -> f64 {
        let at = over(s);
        let b = drift.iter().fold(0.0, |b, e| interval::add_up(b, interval::mag(ink_core::eval::eval_interval_scope(e, &at, [interval::I::point(0.0); 3], None))));
        if b.is_nan() { f64::INFINITY } else { b }
    };
    // Bounds are >= 0, so IEEE-754 `to_bits` preserves numeric ordering in the heap.
    let mut pieces = std::collections::BinaryHeap::from([(bound(span).to_bits(), span.0.to_bits(), span.1.to_bits())]);
    while pieces.len() < MAX_STEPS {
        let &(b, s0, s1) = pieces.peek().expect("a piece");
        let (s0, s1) = (f64::from_bits(s0), f64::from_bits(s1));
        let m = ink_core::eval::span_mid((s0, s1));
        if f64::from_bits(b) == 0.0 || !(s0 < m && m < s1) {
            break;
        }
        pieces.pop();
        for h in [(s0, m), (m, s1)] {
            pieces.push((bound(h).to_bits(), h.0.to_bits(), h.1.to_bits()));
        }
    }
    let delta = f64::from_bits(pieces.peek().expect("a piece").0);
    (delta < tol).then_some(Pivot { l, c, delta })
}

#[derive(Clone)]
pub(super) struct NearTurn {
    pub(super) ideal: Xf,
    pub(super) l: [f64; 2],
    pub(super) c: [f64; 3],
    pub(super) delta: f64,
}

fn det3(a: &[[f64; 3]; 3]) -> f64 {
    a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1]) - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0]) + a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0])
}

fn inv_transpose(a: &[[f64; 3]; 3], d: f64) -> [[f64; 3]; 3] {
    [
        [(a[1][1] * a[2][2] - a[1][2] * a[2][1]) / d, (a[1][2] * a[2][0] - a[1][0] * a[2][2]) / d, (a[1][0] * a[2][1] - a[1][1] * a[2][0]) / d],
        [(a[0][2] * a[2][1] - a[0][1] * a[2][2]) / d, (a[0][0] * a[2][2] - a[0][2] * a[2][0]) / d, (a[0][1] * a[2][0] - a[0][0] * a[2][1]) / d],
        [(a[0][1] * a[1][2] - a[0][2] * a[1][1]) / d, (a[0][2] * a[1][0] - a[0][0] * a[1][2]) / d, (a[0][0] * a[1][1] - a[0][1] * a[1][0]) / d],
    ]
}

pub(super) fn phase_deg(rs: &[[f64; 3]; 3], ra: &[[f64; 3]; 3]) -> f64 {
    let r00 = rs[0][0] * ra[0][0] + rs[1][0] * ra[1][0];
    let r01 = rs[0][0] * ra[0][1] + rs[1][0] * ra[1][1];
    let r10 = rs[0][1] * ra[0][0] + rs[1][1] * ra[1][0];
    let r11 = rs[0][1] * ra[0][1] + rs[1][1] * ra[1][1];
    (r10 - r01).atan2(r00 + r11).to_degrees()
}

fn proven_box(v: &mut ModelView, f: u32, over: &Ctx) -> Option<(V3, V3)> {
    if ink_kernel::stop::reached() {
        return None;
    }
    let get = |v: &mut ModelView| -> Option<(V3, V3)> {
        let reach = v.reach(f);
        if reach.stopped || !reach.whole || ink_kernel::stop::reached() {
            return None;
        }
        let (lo, hi, _) = v.bounds_checked(f).ok()??;
        if ink_kernel::stop::reached() || !lo.iter().chain(&hi).all(|x| x.is_finite()) {
            return None;
        }
        Some((lo, hi))
    };
    if v.doc.g.depends_on(f, |x| x == Var::T) { v.at_point(over.clone(), get) } else { get(v) }
}

fn permute_box_transpose((lo, hi): (V3, V3), p: &[[f64; 3]; 3]) -> (V3, V3) {
    let (mut out_lo, mut out_hi) = ([0.0; 3], [0.0; 3]);
    for i in 0..3 {
        let (j, s) = (0..3).find_map(|j| (p[i][j] != 0.0).then_some((j, p[i][j]))).expect("a signed permutation");
        if s > 0.0 {
            (out_lo[j], out_hi[j]) = (lo[i], hi[i]);
        } else {
            (out_lo[j], out_hi[j]) = (-hi[i], -lo[i]);
        }
    }
    (out_lo, out_hi)
}

// Outward upper bound on max_{q in box(f), t} ||(actual.t + actual.r^{-T} q) - (ideal.t + ideal.r q)||_2.
// With R_actual = R_ideal(I+M), det(I+M) > 0, and skew = ||M+M^T+M^T M||_inf < 1: ||R_actual^{-T} - R_actual||_2 <= skew/sqrt(1-skew).
pub(super) fn placement_error(v: &mut ModelView, orig_f: u32, perm: Option<&[[f64; 3]; 3]>, actual: &Xf, ideal: &Xf, over: &Ctx, tol: f64) -> Option<f64> {
    use interval::I;
    if !(tol > 0.0 && tol.is_finite()) || ink_kernel::stop::reached() {
        return None;
    }
    Isometry::over(&v.doc.g, &ideal.r, &ideal.t, over)?;
    if !ink_kernel::rigid::finite_over(&v.doc.g, actual.r.iter().flatten().chain(&actual.t), over) {
        return None;
    }
    let local = proven_box(v, orig_f, over)?;
    let (lo, hi) = match perm {
        Some(p) => permute_box_transpose(local, p),
        None => local,
    };
    let r_max = interval::norm(std::array::from_fn(|k| lo[k].abs().max(hi[k].abs())));
    let c_box: V3 = std::array::from_fn(|k| I::new(lo[k], hi[k]).mid());
    let mut h: V3 = [0.0; 3];
    for k in 0..3 {
        let a = interval::sub_o(I::point(c_box[k]), I::point(lo[k])).hi;
        let b = interval::sub_o(I::point(hi[k]), I::point(c_box[k])).hi;
        if !(a.is_finite() && b.is_finite()) {
            return None;
        }
        h[k] = a.max(b);
    }
    if !r_max.is_finite() || !c_box.iter().all(|x| x.is_finite()) {
        return None;
    }
    let entries = |xf: &Xf| -> [u32; 12] { std::array::from_fn(|n| if n < 9 { xf.r[n / 3][n % 3] } else { xf.t[n - 9] }) };
    let id = v.doc.identity();
    let (s, q_id, w) = (entries(actual), entries(&id), entries(ideal));
    let delta_over = |g: &ink_core::graph::Graph, ctx: &Ctx, s: &[u32; 12], q_id: &[u32; 12], w: &[u32; 12]| -> Option<f64> {
        let (m, d) = ink_kernel::rigid::frame_delta(g, ctx, s, q_id, w)?;
        if !m.iter().chain(&d).all(|x| x.lo.is_finite() && x.hi.is_finite()) {
            return None;
        }
        let im = |i: usize, j: usize| if i == j { interval::add_o(I::point(1.0), m[3 * i + j]) } else { m[3 * i + j] };
        let minor = |a: (usize, usize), b: (usize, usize), c: (usize, usize), dd: (usize, usize)| {
            interval::sub_o(interval::mul_o(im(a.0, a.1), im(b.0, b.1)), interval::mul_o(im(c.0, c.1), im(dd.0, dd.1)))
        };
        let det = interval::add_o(
            interval::sub_o(interval::mul_o(im(0, 0), minor((1, 1), (2, 2), (1, 2), (2, 1))), interval::mul_o(im(0, 1), minor((1, 0), (2, 2), (1, 2), (2, 0)))),
            interval::mul_o(im(0, 2), minor((1, 0), (2, 1), (1, 1), (2, 0))),
        );
        if !(det.lo > 0.0 && det.hi.is_finite()) {
            return None;
        }
        let mut skew = 0.0f64;
        for i in 0..3 {
            let mut row_sum = 0.0f64;
            for j in 0..3 {
                let mut e = interval::add_o(m[3 * i + j], m[3 * j + i]);
                for kk in 0..3 {
                    e = interval::add_o(e, interval::mul_o(m[3 * kk + i], m[3 * kk + j]));
                }
                row_sum = interval::add_up(row_sum, interval::mag(e));
            }
            if !row_sum.is_finite() {
                return None;
            }
            skew = skew.max(row_sum);
        }
        if !(skew.is_finite() && skew < 1.0) {
            return None;
        }
        let skew_err = if skew == 0.0 {
            0.0
        } else {
            let one_minus_s = interval::sub_o(I::point(1.0), I::point(skew));
            if !(one_minus_s.lo > 0.0) {
                return None;
            }
            let denom = interval::un(UnOp::Sqrt, one_minus_s);
            if !(denom.lo > 0.0) {
                return None;
            }
            let coeff = interval::bin(BinOp::Div, I::point(skew), denom).0.hi;
            interval::mul_up(coeff, r_max)
        };
        let mut rows = [0.0; 3];
        for i in 0..3 {
            let mut vi = d[i];
            for j in 0..3 {
                vi = interval::add_o(vi, interval::mul_o(m[3 * i + j], I::point(c_box[j])));
            }
            let mut row = interval::mag(vi);
            for j in 0..3 {
                row = interval::add_up(row, interval::mul_up(interval::mag(m[3 * i + j]), h[j]));
            }
            rows[i] = row;
        }
        let total = interval::add_up(interval::norm(rows), skew_err);
        total.is_finite().then_some(total)
    };
    if let Some(d) = delta_over(&v.doc.g, over, &s, &q_id, &w)
        && d < tol
    {
        return Some(d);
    }
    const PLACEMENT_SUBDIV_MAX: usize = 64;
    let span = over.t_span?;
    if !(span.0 < span.1) {
        return None;
    }
    let k = v.t_param();
    let tk = v.doc.g.var(Var::Param(k));
    let sub_t = |g: &mut ink_core::graph::Graph, arr: &[u32; 12]| -> [u32; 12] { arr.map(|n| g.subst(n, &[(Var::T, tk)])) };
    let (sk, wk) = (sub_t(&mut v.doc.g, &s), sub_t(&mut v.doc.g, &w));
    let scope = v.ctx.clone();
    let piece_ctx = |p: (f64, f64)| Ctx { t: ink_core::eval::span_mid(p), t_span: None, ..scope.with_band(k, p) };
    let s_tapes: [Tape; 12] = sk.map(|n| Tape::new(&v.doc.g, n));
    let w_tapes: [Tape; 12] = wk.map(|n| Tape::new(&v.doc.g, n));
    let corners: [V3; 8] = std::array::from_fn(|c| [if c & 1 == 0 { lo[0] } else { hi[0] }, if c & 2 == 0 { lo[1] } else { hi[1] }, if c & 4 == 0 { lo[2] } else { hi[2] }]);
    let point_disp = |t_val: f64| -> Option<f64> {
        let ctx = piece_ctx((t_val, t_val));
        let eval12 = |ts: &[Tape; 12]| -> [f64; 12] { std::array::from_fn(|i| ink_core::eval::eval_interval_scope(&ts[i], &ctx, [I::point(0.0); 3], None).mid()) };
        let (sa, wi) = (eval12(&s_tapes), eval12(&w_tapes));
        if !sa.iter().chain(&wi).all(|x| x.is_finite()) {
            return None;
        }
        let ra = [[sa[0], sa[1], sa[2]], [sa[3], sa[4], sa[5]], [sa[6], sa[7], sa[8]]];
        let det = det3(&ra);
        if !(det > 0.0 && det.is_finite()) {
            return None;
        }
        let inv_t = inv_transpose(&ra, det);
        let mut max_d2 = 0.0f64;
        for q in corners {
            let mut d2 = 0.0f64;
            for i in 0..3 {
                let pa = inv_t[i][0] * q[0] + inv_t[i][1] * q[1] + inv_t[i][2] * q[2] + sa[9 + i];
                let pi = wi[3 * i] * q[0] + wi[3 * i + 1] * q[1] + wi[3 * i + 2] * q[2] + wi[9 + i];
                let diff = pa - pi;
                d2 += diff * diff;
            }
            max_d2 = max_d2.max(d2);
        }
        let d = max_d2.sqrt();
        d.is_finite().then_some(d)
    };
    for u in [0.0, 0.07, 0.13, 0.21, 0.29, 0.37, 0.47, 0.53, 0.61, 0.71, 0.79, 0.89, 0.97, 1.0] {
        let sample = span.0 + (span.1 - span.0) * u;
        if !(point_disp(sample)? < tol) {
            return None;
        }
    }
    for u in [0.0, 0.47, 1.0] {
        let sample = span.0 + (span.1 - span.0) * u;
        let d = delta_over(&v.doc.g, &piece_ctx((sample, sample)), &sk, &q_id, &wk)?;
        if !(d < tol) {
            return None;
        }
    }
    let bound = |p: (f64, f64)| -> f64 { delta_over(&v.doc.g, &piece_ctx(p), &sk, &q_id, &wk).unwrap_or(f64::INFINITY) };
    let mut pieces = std::collections::BinaryHeap::from([(bound(span).to_bits(), span.0.to_bits(), span.1.to_bits())]);
    while pieces.len() < PLACEMENT_SUBDIV_MAX {
        if ink_kernel::stop::reached() {
            return None;
        }
        let &(b, s0, s1) = pieces.peek().expect("a piece");
        if f64::from_bits(b) < tol {
            return Some(f64::from_bits(b));
        }
        let (s0, s1) = (f64::from_bits(s0), f64::from_bits(s1));
        let m = ink_core::eval::span_mid((s0, s1));
        if !(s0 < m && m < s1) {
            break;
        }
        if !(point_disp(m)? < tol) {
            return None;
        }
        pieces.pop();
        for half in [(s0, m), (m, s1)] {
            pieces.push((bound(half).to_bits(), half.0.to_bits(), half.1.to_bits()));
        }
    }
    let delta = f64::from_bits(pieces.peek().expect("a piece").0);
    (delta < tol).then_some(delta)
}

fn polar_so3(m: [[f64; 3]; 3]) -> Option<[[f64; 3]; 3]> {
    let mut q = m;
    for _ in 0..8 {
        let d = det3(&q);
        if !(d > 1e-6 && d.is_finite()) {
            return None;
        }
        let inv_t = inv_transpose(&q, d);
        q = std::array::from_fn(|i| std::array::from_fn(|j| 0.5 * (q[i][j] + inv_t[i][j])));
    }
    if !(det3(&q) > 0.999999 && q.iter().flatten().all(|x| x.is_finite())) {
        return None;
    }
    let ortho_err = (0..3).flat_map(|i| (0..3).map(move |j| ((0..3).map(|k| q[k][i] * q[k][j]).sum::<f64>() - if i == j { 1.0 } else { 0.0 }).abs())).fold(0.0f64, f64::max);
    (ortho_err < 1e-12).then_some(q)
}

fn exact_axis_turn(g: &mut ink_core::graph::Graph, axis: usize, deg: f64) -> [[u32; 3]; 3] {
    let (z, o) = (g.constant(0.0), g.constant(1.0));
    let mut r = [[z; 3]; 3];
    r[axis][axis] = o;
    let (i, j) = ((axis + 1) % 3, (axis + 2) % 3);
    let (s, c) = {
        let k = (deg / 90.0).round();
        if (deg - 90.0 * k).abs() < 1e-12 {
            match (k as i64).rem_euclid(4) {
                0 => (z, o),
                1 => (o, z),
                2 => (z, g.constant(-1.0)),
                _ => (g.constant(-1.0), z),
            }
        } else {
            let a = g.constant(deg);
            let [s, c] = g.turn_components(a);
            (s, c)
        }
    };
    r[i][i] = c;
    r[i][j] = g.neg(s);
    r[j][i] = s;
    r[j][j] = c;
    r
}

fn frame_mat_mul(g: &mut ink_core::graph::Graph, a: &[[u32; 3]; 3], b: &[[u32; 3]; 3]) -> [[u32; 3]; 3] {
    std::array::from_fn(|i| {
        std::array::from_fn(|j| {
            let mut acc = g.constant(0.0);
            for k in 0..3 {
                let p = g.frame_bin(BinOp::Mul, a[i][k], b[k][j]);
                acc = g.frame_bin(BinOp::Add, acc, p);
            }
            acc
        })
    })
}

pub(super) fn exact_const_rotation(g: &mut ink_core::graph::Graph, m: [[f64; 3]; 3]) -> Option<[[u32; 3]; 3]> {
    let q = polar_so3(m)?;
    if let Some(p) = near_signed_perm(&q, 1e-12) {
        return Some(p.map(|row| row.map(|e| g.constant(e))));
    }
    let pitch = (-q[2][0]).clamp(-1.0, 1.0).asin();
    let (yaw, roll) = if pitch.cos().abs() > 1e-12 { (q[1][0].atan2(q[0][0]), q[2][1].atan2(q[2][2])) } else { ((-q[0][1]).atan2(q[1][1]), 0.0) };
    let (rz, ry, rx) = (exact_axis_turn(g, 2, yaw.to_degrees()), exact_axis_turn(g, 1, pitch.to_degrees()), exact_axis_turn(g, 0, roll.to_degrees()));
    let ryx = frame_mat_mul(g, &ry, &rx);
    Some(frame_mat_mul(g, &rz, &ryx))
}

fn near_signed_perm(q: &[[f64; 3]; 3], eps: f64) -> Option<[[f64; 3]; 3]> {
    let mut p = [[0.0; 3]; 3];
    let mut cols = [false; 3];
    for i in 0..3 {
        let mut found = None;
        for j in 0..3 {
            let v = q[i][j];
            if (v.abs() - 1.0).abs() < eps {
                if found.is_some() || cols[j] {
                    return None;
                }
                found = Some((j, v.signum()));
                cols[j] = true;
            } else if v.abs() >= eps {
                return None;
            }
        }
        let (j, s) = found?;
        p[i][j] = s;
    }
    (det3(&p) == 1.0).then_some(p)
}

pub(super) fn exact_z_turn(g: &mut ink_core::graph::Graph, wound: &[(u32, i32)], phi_deg: f64) -> [[u32; 3]; 3] {
    let (z, o) = (g.constant(0.0), g.constant(1.0));
    let cmul = |g: &mut ink_core::graph::Graph, (c1, s1): (u32, u32), (c2, s2): (u32, u32)| {
        let (cc, ss) = (g.frame_bin(BinOp::Mul, c1, c2), g.frame_bin(BinOp::Mul, s1, s2));
        let (cs, sc) = (g.frame_bin(BinOp::Mul, c1, s2), g.frame_bin(BinOp::Mul, s1, c2));
        (g.frame_bin(BinOp::Sub, cc, ss), g.frame_bin(BinOp::Add, cs, sc))
    };
    let (mut cw, mut sw) = (o, z);
    for &(a, m) in wound {
        let c = g.un(UnOp::Cos, a);
        let s = g.un(UnOp::Sin, a);
        let base = if m < 0 { (c, g.neg(s)) } else { (c, s) };
        for _ in 0..m.unsigned_abs() {
            (cw, sw) = cmul(g, (cw, sw), base);
        }
    }
    let phase = exact_axis_turn(g, 2, phi_deg);
    let (cp, sp) = (phase[0][0], phase[1][0]);
    let (c, s) = cmul(g, (cw, sw), (cp, sp));
    let ns = g.neg(s);
    [[c, ns, z], [s, c, z], [z, z, o]]
}

pub(super) fn eval_xf_at(g: &ink_core::graph::Graph, xf: &Xf, scope: &Ctx, t_param: u32, t_val: f64) -> ([[f64; 3]; 3], [f64; 3]) {
    let c = Ctx { t: t_val, t_span: None, ..scope.with_band(t_param, (t_val, t_val)) };
    let e = |n: u32| ink_core::eval::eval_interval_scope(&Tape::new(g, n), &c, [interval::I::point(0.0); 3], None).mid();
    (xf.r.map(|row| row.map(e)), xf.t.map(e))
}

// Proposal-only folding of constant subtrees; soundness is always certified on the original nodes.
fn fold_const_for_winding(g: &mut ink_core::graph::Graph, n: u32, over: &Ctx) -> u32 {
    let moves = |g: &ink_core::graph::Graph, m: u32| g.depends_on(m, |v| matches!(v, Var::T) || matches!(v, Var::Param(k) if over.p_spans.get(k).is_some()));
    if !moves(g, n) {
        let v = ink_core::eval::eval_interval_scope(&Tape::new(g, n), over, [interval::I::point(0.0); 3], None).mid();
        return if v.is_finite() { g.constant(v) } else { n };
    }
    let mut vals = Vec::new();
    let mut seen = std::collections::HashSet::new();
    let mut stack = vec![n];
    while let Some(m) = stack.pop() {
        if !seen.insert(m) {
            continue;
        }
        if !moves(g, m) {
            let v = ink_core::eval::eval_interval_scope(&Tape::new(g, m), over, [interval::I::point(0.0); 3], None).mid();
            if v.is_finite() {
                vals.push((m, v));
            }
            continue;
        }
        let node = g.construction(m);
        if matches!(node, Node::Un(UnOp::Sin | UnOp::Cos, _)) {
            continue;
        }
        let (ch, k) = node.children();
        stack.extend(&ch[..k]);
    }
    let map: std::collections::HashMap<u32, u32> = vals.into_iter().map(|(m, v)| (m, g.constant(v))).collect();
    if map.is_empty() { n } else { g.replace(n, &map) }
}

pub(super) fn propose_winding(g: &mut ink_core::graph::Graph, rx: u32, ry: u32, over: &Ctx) -> Option<Vec<(u32, i32)>> {
    if let Some((w, _)) = ink_kernel::rigid::winding_near(g, rx, ry, over) {
        return Some(w);
    }
    let (fx, fy) = (fold_const_for_winding(g, rx, over), fold_const_for_winding(g, ry, over));
    ink_kernel::rigid::winding_near(g, fx, fy, over).map(|w| w.0)
}

// Internal near-axis turn fitting helper receiving the relabelled placement and scope directly.
#[allow(clippy::too_many_arguments)]
pub(super) fn near_turn_about_z(
    v: &mut ModelView,
    orig_f: u32,
    perm: &[[f64; 3]; 3],
    f_seen: u32,
    rel_seen: &Xf,
    hint_r: Option<&[[u32; 3]; 3]>,
    span: (f64, f64),
    over: &Ctx,
    tol: f64,
) -> Option<NearTurn> {
    if !(tol > 0.0 && tol.is_finite()) || ink_kernel::stop::reached() {
        return None;
    }
    let wound =
        propose_winding(&mut v.doc.g, rel_seen.r[0][0], rel_seen.r[1][0], over).or_else(|| hint_r.and_then(|hr| propose_winding(&mut v.doc.g, hr[0][0], hr[1][0], over)))?;
    let k = v.t_param();
    let tk = v.doc.g.var(Var::Param(k));
    let rel_k = Xf { r: rel_seen.r.map(|row| row.map(|n| v.doc.g.subst(n, &[(Var::T, tk)]))), t: rel_seen.t.map(|n| v.doc.g.subst(n, &[(Var::T, tk)])) };
    let scope = v.ctx.clone();
    // Non-aliasing fractions prevent integer-turn speeds from collapsing all samples to one angle.
    let n = claims::SAMPLES - 1;
    let mut fracs: Vec<f64> = (0..=n).map(|i| i as f64 / n as f64).collect();
    fracs.extend([0.13, 0.29, 0.47, 0.61, 0.83]);
    let moments: Vec<([[f64; 3]; 3], [f64; 3])> = fracs.into_iter().map(|u| eval_xf_at(&v.doc.g, &rel_k, &scope, k, span.0 + (span.1 - span.0) * u)).collect();
    let (r0, t0) = moments[0];
    let apart = |m: &([[f64; 3]; 3], [f64; 3])| (m.0[0][0] - r0[0][0]).hypot(m.0[1][0] - r0[1][0]);
    let (r1, t1) = *moments.iter().max_by(|x, y| apart(x).total_cmp(&apart(y)))?;
    let (a, b, c_e, d) = (r0[0][0] - r1[0][0], r0[0][1] - r1[0][1], r0[1][0] - r1[1][0], r0[1][1] - r1[1][1]);
    let det = a * d - b * c_e;
    if !(det.abs() > 1e-12 && det.is_finite()) {
        return None;
    }
    let (u, w_v) = (t1[0] - t0[0], t1[1] - t0[1]);
    let fit = [(d * u - b * w_v) / det, (a * w_v - c_e * u) / det];
    if !fit.iter().all(|x| x.is_finite()) {
        return None;
    }
    let f_fixed = fixed_params(v, f_seen);
    let centres = ink_core::symmetry::centres(&v.doc.g, f_fixed);
    let l: [f64; 2] = std::array::from_fn(|i| *centres[i].iter().min_by(|x, y| (*x - fit[i]).abs().total_cmp(&(*y - fit[i]).abs())).expect("0 is a centre"));
    if ink_core::symmetry::carried(&v.doc.g, f_fixed, l, None).invariant.is_empty() {
        return None;
    }
    let img_fit_0 = [r0[0][0] * fit[0] + r0[0][1] * fit[1] + t0[0], r0[1][0] * fit[0] + r0[1][1] * fit[1] + t0[1]];
    let img_fit_1 = [r1[0][0] * fit[0] + r1[0][1] * fit[1] + t1[0], r1[1][0] * fit[0] + r1[1][1] * fit[1] + t1[1]];
    let z_imgs = moments.iter().map(|m| m.0[2][0] * l[0] + m.0[2][1] * l[1] + m.1[2]);
    let (z_lo, z_hi) = z_imgs.fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), z| (lo.min(z), hi.max(z)));
    let clean = |x: f64| if x.abs() < 1e-12 { 0.0 } else { x };
    let c = [clean(0.5 * (img_fit_0[0] + img_fit_1[0])), clean(0.5 * (img_fit_0[1] + img_fit_1[1])), clean(0.5 * (z_lo + z_hi))];
    if !c.iter().all(|x| x.is_finite()) {
        return None;
    }
    let img_l = |m: &([[f64; 3]; 3], [f64; 3])| -> [f64; 3] { std::array::from_fn(|i| m.0[i][0] * l[0] + m.0[i][1] * l[1] + m.1[i]) };
    if moments.iter().any(|m| {
        let p = img_l(m);
        ((p[0] - c[0]).powi(2) + (p[1] - c[1]).powi(2) + (p[2] - c[2]).powi(2)).sqrt() >= tol
    }) {
        return None;
    }
    let r_spin_0 = exact_z_turn(&mut v.doc.g, &wound, 0.0);
    let t_mid = ink_core::eval::span_mid(span);
    let r_spin_k = Xf { r: r_spin_0.map(|row| row.map(|n| v.doc.g.subst(n, &[(Var::T, tk)]))), t: [v.doc.g.constant(0.0); 3] };
    let (rs, _) = eval_xf_at(&v.doc.g, &r_spin_k, &scope, k, t_mid);
    let (ra, _) = eval_xf_at(&v.doc.g, &rel_k, &scope, k, t_mid);
    let r_ideal = exact_z_turn(&mut v.doc.g, &wound, phase_deg(&rs, &ra));
    let g = &mut v.doc.g;
    let l_nodes = [g.constant(l[0]), g.constant(l[1])];
    let t_ideal: [u32; 3] = std::array::from_fn(|i| {
        let ck = g.constant(c[i]);
        if i < 2 {
            let (a, b) = (g.bin_real(BinOp::Mul, r_ideal[i][0], l_nodes[0]), g.bin_real(BinOp::Mul, r_ideal[i][1], l_nodes[1]));
            let rl = g.bin_real(BinOp::Add, a, b);
            g.bin_real(BinOp::Sub, ck, rl)
        } else {
            ck
        }
    });
    let ideal = Xf { r: r_ideal, t: t_ideal };
    let delta = placement_error(v, orig_f, Some(perm), rel_seen, &ideal, over, tol)?;
    Some(NearTurn { ideal, l, c, delta })
}

pub(super) fn near_static(v: &mut ModelView, orig_f: u32, rel: &Xf, span: (f64, f64), over: &Ctx, tol: f64) -> Option<(Xf, f64)> {
    if !(tol > 0.0 && tol.is_finite()) || ink_kernel::stop::reached() {
        return None;
    }
    let k = v.t_param();
    let tk = v.doc.g.var(Var::Param(k));
    let rel_k = Xf { r: rel.r.map(|row| row.map(|n| v.doc.g.subst(n, &[(Var::T, tk)]))), t: rel.t.map(|n| v.doc.g.subst(n, &[(Var::T, tk)])) };
    let scope = v.ctx.clone();
    let samples = [0.0, 0.13, 0.29, 0.47, 0.71, 1.0].map(|u| eval_xf_at(&v.doc.g, &rel_k, &scope, k, span.0 + (span.1 - span.0) * u));
    for i in 0..3 {
        for j in 0..3 {
            let (lo, hi) = samples.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), m| (a.min(m.0[i][j]), b.max(m.0[i][j])));
            if !(hi - lo < 0.05) {
                return None;
            }
        }
        let (lo, hi) = samples.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), m| (a.min(m.1[i]), b.max(m.1[i])));
        if !(hi - lo < 2.0 * tol) {
            return None;
        }
    }
    let r_mid = samples[1].0;
    let t_mid: [f64; 3] = std::array::from_fn(|i| {
        let (lo, hi) = samples.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), m| (a.min(m.1[i]), b.max(m.1[i])));
        let mid = 0.5 * (lo + hi);
        if mid.abs() < 1e-12 { 0.0 } else { mid }
    });
    let r_ideal = exact_const_rotation(&mut v.doc.g, r_mid)?;
    let t_ideal = t_mid.map(|x| v.doc.g.constant(x));
    let ideal = Xf { r: r_ideal, t: t_ideal };
    let delta = placement_error(v, orig_f, None, rel, &ideal, over, tol)?;
    Some((ideal, delta))
}

// Unions cannot be charged one move: members shifting apart can open a gap inside the witness cube.
pub(super) fn charge(g: &ink_core::graph::Graph, claim: &Claim, moved: &std::collections::HashMap<u32, f64>) -> Option<f64> {
    let reads = |n: u32| g.reachable(&[n]).into_iter().any(|m| moved.contains_key(&m));
    let whole = |mut n: u32| loop {
        match (moved.get(&n), g.nodes[n as usize]) {
            (Some(&d), _) => return Some(d),
            (None, Node::Tag(_, a) | Node::Lipschitz(a, ..)) => n = a,
            (None, _) => return (!reads(n)).then_some(0.0),
        }
    };
    fn literal(g: &ink_core::graph::Graph, n: u32, inside: bool, whole: &dyn Fn(u32) -> Option<f64>) -> Option<f64> {
        if let Some(d) = whole(n) {
            return Some(d);
        }
        match g.nodes[n as usize] {
            Node::Bin(BinOp::Max, a, b) if inside => Some(literal(g, a, inside, whole)?.max(literal(g, b, inside, whole)?)),
            Node::Bin(BinOp::Min, a, b) if !inside => Some(literal(g, a, inside, whole)?.max(literal(g, b, inside, whole)?)),
            Node::Un(UnOp::Neg, a) => literal(g, a, !inside, whole),
            Node::Tag(_, a) | Node::Lipschitz(a, ..) => literal(g, a, inside, whole),
            _ => None,
        }
    }
    match *claim {
        Claim::Clearance(a, b, _) => Some(interval::add_up(whole(a)?, whole(b)?)),
        Claim::Disjoint(a, b) | Claim::Overlaps(a, b) => Some(literal(g, a, true, &whole)?.max(literal(g, b, true, &whole)?)),
        Claim::Subset(a, b) => Some(literal(g, a, true, &whole)?.max(literal(g, b, false, &whole)?)),
        _ => None,
    }
}
