//! Printability proofs: PASS uses only outward interval bounds, Clarke gradient bounds and triangle-inequality
//! distances (no raw field value is a distance); FAIL certifies a witness every support option leaves farther than delta.

use super::bounds::{bounds_quick, focus, max_extent};
use super::cover::far;
use super::empty::lattice;
use super::proof::{Ended, Verdict, at_moment, box_samples, contract, grow_box, in_span, intersect_boxes, signed};
use crate::scope::{self, At};
use crate::search;
use ink_core::V3;
use ink_core::eval::{Ctx, eval_grads, eval_interval, eval_interval_grad, eval_point, eval_points};
use ink_core::graph::BinOp;
use ink_core::interval::{G, I, add_o, div_o, mul_o, norm, sub_o};
use ink_core::sign::inside;
use ink_core::tape::{BOTH, Op, Tape};
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, Ordering};

#[derive(Clone)]
pub struct BridgeQuery {
    pub dirs: Vec<[Arc<Tape>; 2]>,
    pub span: Arc<Tape>,
    pub step: Arc<Tape>,
    pub fail_on_unbridged: bool,
}

impl BridgeQuery {
    fn size_bounds(&self, ctx: &Ctx, b: [I; 3]) -> [I; 2] {
        [&self.span, &self.step].map(|t| eval_interval(t, ctx, b, None))
    }

    fn directions<'a>(&'a self, ctx: &'a Ctx, b: [I; 3]) -> impl Iterator<Item = Option<(V3, f64)>> + 'a {
        self.dirs.iter().map(move |d| unit_dir_bounds(eval_interval(&d[0], ctx, b, None), eval_interval(&d[1], ctx, b, None)))
    }
}

#[derive(Clone)]
pub struct PrintSpec {
    pub shape: Arc<Tape>,
    pub region: Option<Arc<Tape>>,
    pub exclude: Option<Arc<Tape>>,
    pub bed: Arc<Tape>,
    pub slope: Arc<Tape>,
    pub height: Arc<Tape>,
    pub bridge: Option<BridgeQuery>,
}

impl PrintSpec {
    fn tapes(&self) -> Vec<&Tape> {
        std::iter::once(self.shape.as_ref()).chain(self.overhang_tapes()).chain(self.region.as_deref()).chain(self.exclude.as_deref()).chain(self.bridge_tapes()).collect()
    }

    fn overhang_tapes(&self) -> [&Tape; 3] {
        [&self.bed, &self.slope, &self.height]
    }

    fn bridge_tapes(&self) -> impl Iterator<Item = &Tape> {
        self.bridge.iter().flat_map(|b| [&*b.span, &*b.step].into_iter().chain(b.dirs.iter().flatten().map(Arc::as_ref)))
    }
}

#[derive(Clone, Debug, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct PrintProof {
    pub verdict: Verdict,
    pub tol: f64,
    pub res: f64,
    pub exact: bool,
}

impl PrintProof {
    pub fn stopped(&self) -> bool {
        matches!(self.verdict, Verdict::Unknown { ended: Ended::Stopped, .. } | Verdict::Unknown { hunt: Some(search::Hunt { stopped: search::HuntEnd::Time, .. }), .. })
    }

    pub fn status(&self) -> crate::ranged::Status {
        match self.verdict {
            Verdict::Proven => crate::ranged::Status::Proven,
            Verdict::Disproven { .. } => crate::ranged::Status::Disproven,
            Verdict::Unknown { .. } => crate::ranged::Status::Unknown,
        }
    }
}

pub fn prove_print(spec: &PrintSpec, ctx: &Ctx, lo: V3, hi: V3, res: Option<f64>, tol: f64, boxes: usize) -> PrintProof {
    let tapes = spec.tapes();
    let fail_flag = spec.bridge.as_ref().map_or(2u64, |b| u64::from(b.fail_on_unbridged));
    let n_dirs = spec.bridge.as_ref().map_or(0usize, |b| b.dirs.len()) as u64;
    let mask_flags = u64::from(spec.region.is_some()) | (u64::from(spec.exclude.is_some()) << 1);
    let (key, projected) = crate::cache::ask_region(crate::code(), "print", &tapes, ctx, (lo, hi), |fp| {
        fp.f64(tol).f64(res.unwrap_or(-1.0)).word(boxes as u64).word(fail_flag).word(n_dirs).word(mask_flags);
    });
    let p = crate::cache::answer_if(key, || prove_print_now(spec, &projected, lo, hi, res, tol, boxes), |p| !p.stopped());
    PrintProof { verdict: at_moment(p.verdict, ctx, &tapes), ..p }
}

fn unknown_proof(tol: f64, res: f64, ended: Ended, cell: Option<[V3; 2]>) -> PrintProof {
    PrintProof {
        verdict: Verdict::Unknown { cells: 1, volume: cell.map_or(f64::INFINITY, |[a, b]| (0..3).map(|k| b[k] - a[k]).product()), ended, cell, attained: None, hunt: None },
        tol,
        res,
        exact: false,
    }
}

fn prove_print_now(spec: &PrintSpec, ctx: &Ctx, lo: V3, hi: V3, res: Option<f64>, tol: f64, boxes: usize) -> PrintProof {
    let limit = crate::stop::Limit::current();
    let ctx = Arc::new(in_span(ctx));
    if !(tol > 0.0 && tol.is_finite()) || spec.bed.space_read().iter().any(|&r| r) {
        return unknown_proof(tol, 0.0, Ended::Finest, Some([lo, hi]));
    }
    let bounds = || {
        let (a, b, _) = bounds_quick(&spec.shape, &ctx, lo, hi)?;
        let material = std::array::from_fn(|k| I::new(a[k], b[k]));
        let clipped = if let Some(reg) = &spec.region {
            let (rlo, rhi, _) = bounds_quick(reg, &ctx, a, b)?;
            intersect_boxes(material, std::array::from_fn(|k| I::new(rlo[k], rhi[k])))?
        } else {
            material
        };
        (!spec.exclude.as_ref().is_some_and(|ex| eval_interval(ex, &ctx, clipped, None).all_inside())).then_some(clipped)
    };
    let Some(root_box) = bounds() else {
        return PrintProof { verdict: Verdict::Proven, res: max_extent(lo, hi) / 32.0, tol, exact: true };
    };
    let (blo, bhi) = (root_box.map(|a| a.lo), root_box.map(|a| a.hi));
    let ext = max_extent(blo, bhi).max(tol);
    let floor = res.map_or(0.25 * tol, |r| r.min(0.25 * tol)).max(1e-9 * ext);
    let mut finest = (ext / 16.0).max(floor);
    while finest > floor {
        finest *= 0.5;
    }
    let Some(root) = lattice(blo, bhi, finest) else {
        return unknown_proof(tol, finest, Ended::Limit, Some([blo, bhi]));
    };

    let h_iv = eval_interval(&spec.height, &ctx, root_box, None);
    let s_iv = eval_interval(&spec.slope, &ctx, root_box, None);
    if h_iv.lo.is_nan() || h_iv.hi.is_nan() || h_iv.hi <= tol || h_iv.lo == f64::INFINITY || s_iv.lo.is_nan() || s_iv.hi.is_nan() || s_iv.hi < 0.0 || s_iv.lo == f64::INFINITY {
        return unknown_proof(tol, finest, Ended::Finest, Some([blo, bhi]));
    }
    let bridge_bounds = spec.bridge.as_ref().map(|bq| bq.size_bounds(&ctx, root_box));
    if spec.bridge.as_ref().is_some_and(|bq| bq.dirs.is_empty())
        || bridge_bounds.is_some_and(|sizes| sizes.iter().any(|i| i.lo.is_nan() || i.hi.is_nan() || i.hi <= 0.0 || i.lo == f64::INFINITY))
    {
        return unknown_proof(tol, finest, Ended::Finest, Some([blo, bhi]));
    }
    let shape_focused =
        support_envelope(root_box, h_iv, s_iv, bridge_bounds, tol).map_or_else(|| spec.shape.clone(), |env| focus(&spec.shape, &ctx, env.map(|a| a.lo), env.map(|a| a.hi)));

    let q = PrintQuestion { spec: PrintSpec { shape: shape_focused, ..spec.clone() }, region_box: root_box, tol, used_tol: AtomicBool::new(false) };
    let root_node = search::Node {
        b: root,
        ctx: ctx.clone(),
        state: BoxState { local_shape: q.spec.shape.clone(), local_region: q.spec.region.clone(), local_exclude: q.spec.exclude.clone() },
    };
    let mut s = search::Search::new(&q, vec![root_node], search::Precision::holds(1.5 * finest));
    let mut outcome = s.finish(&q, boxes);
    if let search::Outcome::Unknown(u) = &outcome
        && !u.stopped()
        && !limit.reached()
        && q.can_fail()
    {
        s.hunt();
        outcome = s.finish(&q, boxes);
    }
    let reached = finest * (s.res() / finest).log2().round().exp2();
    let verdict = match outcome {
        search::Outcome::Proven => Verdict::Proven,
        search::Outcome::Found((witness, at, value)) => Verdict::Disproven { witness, t: at.t, value, params: at.params },
        search::Outcome::Unknown(mut u) => {
            if !u.stopped() && limit.reached() {
                if let Some(h) = &mut u.hunt {
                    h.stopped = search::HuntEnd::Time;
                } else {
                    u.ended = Ended::Stopped;
                }
            }
            let volume = s.left().filter_map(|n| q.clip(n.b)).map(|b| b.iter().map(|x| x.hi - x.lo).product::<f64>()).sum();
            let cell = u.cell.and_then(|[a, b]| q.clip(std::array::from_fn(|k| I::new(a[k], b[k])))).map(|b| [b.map(|x| x.lo), b.map(|x| x.hi)]);
            Verdict::Unknown { cells: u.cells, volume, ended: u.ended, cell, attained: None, hunt: u.hunt }
        }
    };
    PrintProof { verdict, tol, res: reached, exact: !q.used_tol.load(Ordering::Relaxed) }
}

#[derive(Clone)]
struct BoxState {
    local_shape: Arc<Tape>,
    local_region: Option<Arc<Tape>>,
    local_exclude: Option<Arc<Tape>>,
}

type PrintWitness = (V3, At, f64);

struct PrintQuestion {
    spec: PrintSpec,
    region_box: [I; 3],
    tol: f64,
    used_tol: AtomicBool,
}

impl PrintQuestion {
    fn can_fail(&self) -> bool {
        self.spec.bridge.as_ref().is_none_or(|b| b.fail_on_unbridged)
    }

    fn clip(&self, b: [I; 3]) -> Option<[I; 3]> {
        intersect_boxes(b, self.region_box)
    }

    fn prove_box_for(&self, part: &Arc<Tape>, local_region: Option<&Tape>, local_exclude: Option<&Arc<Tape>>, ctx: &Ctx, mut b: [I; 3], union_depth: u32) -> Option<bool> {
        if crate::stop::reached() {
            return None;
        }
        let f_iv = eval_interval(part, ctx, b, None);
        if f_iv.none_inside() {
            return Some(true);
        }
        if let Some(reg) = local_region
            && eval_interval(reg, ctx, b, None).none_inside()
        {
            return Some(true);
        }
        if let Some(ex) = local_exclude
            && eval_interval(ex, ctx, b, None).all_inside()
        {
            return Some(true);
        }
        b = match contract(part, ctx, b) {
            Some(c) => c,
            None => return Some(true),
        };
        if let Some(ex) = local_exclude
            && eval_interval(ex, ctx, b, None).all_inside()
        {
            return Some(true);
        }
        let h_iv = eval_interval(&self.spec.height, ctx, b, None);
        let s_iv = eval_interval(&self.spec.slope, ctx, b, None);
        // Tolerance must be strictly below the lookdown height, or a tol ball covers the whole segment.
        if !(h_iv.lo > self.tol && h_iv.hi.is_finite() && s_iv.lo >= 0.0 && s_iv.hi.is_finite()) {
            return None;
        }
        let bed_iv = eval_interval(&self.spec.bed, ctx, b, None);
        if !bed_iv.lo.is_finite() {
            return None;
        }
        if sub_o(I::point(b[2].hi), I::point(bed_iv.lo)).hi <= 0.0 {
            return Some(true);
        }
        let within_bed_tol = sub_o(I::point(b[2].hi), I::point(bed_iv.lo)).hi <= self.tol;
        if b[2].lo < bed_iv.lo {
            b[2] = I::new(bed_iv.lo, b[2].hi);
            if eval_interval(part, ctx, b, None).none_inside() {
                return Some(true);
            }
        }
        let f_b = signed(part, ctx, b);
        if let Some(ex) = local_exclude {
            let id_map = MapP::sweep([0.0; 3], 0.0, 0.0);
            if implies_inside(&f_b, ex, ctx, b, id_map, None) {
                return Some(true);
            }
        }
        let f = &self.spec.shape;
        let bed_lo = bed_iv.lo;
        let h_hi = h_iv.hi;
        let delta = self.tol;
        let support = Support { f_b: &f_b, f, ctx, b, bed_lo, delta };

        if let Some(exact) = support.prove_segment([0.0, 0.0, -1.0], 0.0, h_hi, true, 0, &mut 20) {
            return Some(exact);
        }

        if union_depth < 3
            && let TopOp::Or(a, b_part) = split_top(&f_b)
        {
            if let Some(ok_a) = self.prove_box_for(&a, local_region, local_exclude, ctx, b, union_depth + 1)
                && let Some(ok_b) = self.prove_box_for(&b_part, local_region, local_exclude, ctx, b, union_depth + 1)
            {
                return Some(ok_a && ok_b);
            }
            return within_bed_tol.then_some(false);
        }

        if let Some(bq) = &self.spec.bridge
            && let Some(exact) = support.prove_bridge(bq, h_hi)
        {
            return Some(exact);
        }

        let t_max = s_iv.lo;
        if t_max > 0.0 {
            let dirs = overhang_directions(&f_b, f, ctx, b, t_max, h_hi, bed_lo);
            let solid_pts: Vec<V3> = {
                let mut pts = Vec::with_capacity(4);
                let c: V3 = std::array::from_fn(|k| b[k].mid());
                if inside(eval_point(&f_b, ctx, c)) {
                    pts.push(c);
                }
                for p in box_corners(b) {
                    if pts.len() >= 4 {
                        break;
                    }
                    if inside(eval_point(&f_b, ctx, p)) {
                        pts.push(p);
                    }
                }
                pts
            };
            let mut tried = 0usize;
            for d in dirs {
                if crate::stop::reached() {
                    return None;
                }
                let blocked = solid_pts.iter().any(|&p| {
                    let s_max = h_hi.min((p[2] - bed_lo - delta).max(0.0));
                    s_max > 0.0
                        && [s_max, 0.5 * s_max, 0.25 * s_max].into_iter().any(|s_check| {
                            let q = [p[0] + s_check * d[0], p[1] + s_check * d[1], p[2] + s_check * d[2]];
                            q[2] - bed_lo > delta && !inside(eval_point(f, ctx, q)) && eval_interval(f, ctx, grow_box(q.map(I::point), delta), None).none_inside()
                        })
                });
                if blocked {
                    continue;
                }
                let mut nodes = if tried < 3 { 20usize } else { 1usize };
                tried += 1;
                if let Some(exact) = support.prove_segment(d, 0.0, h_hi, true, 0, &mut nodes) {
                    return Some(exact);
                }
            }
        }

        if within_bed_tol {
            return Some(false);
        }

        None
    }

    fn find_witness(&self, local_shape: &Tape, local_region: Option<&Tape>, local_exclude: Option<&Tape>, ctx: &Ctx, b: [I; 3]) -> Option<PrintWitness> {
        if !self.can_fail() || crate::stop::reached() {
            return None;
        }
        let spec_tapes = self.spec.tapes();
        let contexts = witness_contexts(local_shape, &spec_tapes, ctx, b);
        let samples = box_samples(b, 3);
        let center: V3 = std::array::from_fn(|k| b[k].mid());
        for c_pt in contexts {
            if crate::stop::reached() {
                return None;
            }
            let mut candidates: Vec<V3> = Vec::with_capacity(16);
            if inside(eval_point(local_shape, &c_pt, center)) {
                candidates.push(center);
            }
            let mut vals = Vec::new();
            eval_points(local_shape, &c_pt, &samples, &mut vals);
            let mut in_pts: Vec<(f64, V3)> = Vec::new();
            let mut out_pts: Vec<(f64, V3)> = Vec::new();
            for (&p, v) in samples.iter().zip(vals) {
                if inside(v) {
                    in_pts.push((v, p));
                } else if v.is_finite() {
                    out_pts.push((v, p));
                }
            }
            in_pts.sort_by(|a, b| b.0.total_cmp(&a.0));
            for (_, p) in in_pts.iter().take(2) {
                candidates.push(*p);
                if let Some(u) = descend_to_underside(local_shape, &c_pt, *p, b[2].lo, self.tol) {
                    candidates.push(u);
                }
            }
            out_pts.sort_by(|a, b| a.0.total_cmp(&b.0));
            let step_count = if in_pts.is_empty() { 4 } else { 2 };
            for &(_, p) in out_pts.iter().take(step_count) {
                if let Some(q) = step_into_solid(local_shape, &c_pt, p, b) {
                    candidates.push(q);
                    if let Some(u) = descend_to_underside(local_shape, &c_pt, q, b[2].lo, self.tol) {
                        candidates.push(u);
                    }
                }
            }
            for p in candidates {
                if crate::stop::reached() {
                    return None;
                }
                if let Some(w) = self.certify_witness(local_region, local_exclude, &c_pt, p) {
                    return Some(w);
                }
            }
        }
        None
    }

    fn certify_witness(&self, local_region: Option<&Tape>, local_exclude: Option<&Tape>, ctx: &Ctx, p: V3) -> Option<PrintWitness> {
        if crate::stop::reached() || !ctx.in_scope() || !p.iter().all(|x| x.is_finite()) {
            return None;
        }
        let at = p.map(I::point);
        let f_iv = eval_interval(&self.spec.shape, ctx, at, None);
        if !f_iv.all_inside() {
            return None;
        }
        if let Some(reg) = local_region
            && !eval_interval(reg, ctx, at, None).all_inside()
        {
            return None;
        }
        if let Some(ex) = local_exclude
            && !eval_interval(ex, ctx, at, None).none_inside()
        {
            return None;
        }
        let bed_iv = eval_interval(&self.spec.bed, ctx, at, None);
        let h_iv = eval_interval(&self.spec.height, ctx, at, None);
        let s_iv = eval_interval(&self.spec.slope, ctx, at, None);
        if !(bed_iv.hi.is_finite() && h_iv.lo > self.tol && s_iv.hi >= 0.0 && s_iv.hi.is_finite()) {
            return None;
        }
        if !(sub_o(I::point(p[2]), I::point(bed_iv.hi)).lo > self.tol) {
            return None;
        }
        if !certify_overhang_fail(&self.spec.shape, ctx, p, bed_iv.hi, s_iv.hi, h_iv.lo, self.tol) {
            return None;
        }
        if let Some(bq) = &self.spec.bridge {
            let [l_iv, w_iv] = bq.size_bounds(ctx, at);
            if !(l_iv.hi > 0.0 && l_iv.hi.is_finite() && w_iv.lo > 0.0 && w_iv.lo.is_finite()) {
                return None;
            }
            for direction in bq.directions(ctx, at) {
                let (dir, dir_err) = direction?;
                let reach = add_o(I::point(l_iv.hi), I::point(w_iv.lo)).hi;
                let extra = mul_o(I::point(reach), I::point(dir_err)).hi;
                let delta_eff = add_o(I::point(self.tol), I::point(extra)).hi;
                if !certify_bridge_fail(&self.spec.shape, ctx, p, bed_iv.hi, h_iv.lo, dir, l_iv.hi, w_iv.lo, delta_eff) {
                    return None;
                }
            }
        }
        Some((p, At::of(ctx), f_iv.hi))
    }
}

impl search::Question for PrintQuestion {
    type State = BoxState;
    type Witness = PrintWitness;

    fn test(&self, n: &search::Node<BoxState>) -> search::Test<BoxState, PrintWitness> {
        use search::Test::{Open, Settled};
        let Some(b) = self.clip(n.b) else { return Settled };
        let ctx = &*n.ctx;
        let narrow = |tape: &Arc<Tape>, inactive: fn(I) -> bool| {
            let mut choices = vec![BOTH; tape.len()];
            let value = eval_interval(tape, ctx, b, Some(&mut choices));
            (!inactive(value)).then(|| tape.narrowed(&choices))
        };
        let Some(local_shape) = narrow(&n.state.local_shape, I::none_inside) else { return Settled };
        let local_region = if let Some(r) = &n.state.local_region {
            let Some(r) = narrow(r, I::none_inside) else { return Settled };
            Some(r)
        } else {
            None
        };
        let local_exclude = if let Some(ex) = &n.state.local_exclude {
            let Some(ex) = narrow(ex, I::all_inside) else { return Settled };
            Some(ex)
        } else {
            None
        };
        if let Some(exact) = self.prove_box_for(&local_shape, local_region.as_deref(), local_exclude.as_ref(), ctx, b, 0) {
            if !exact {
                self.used_tol.store(true, Ordering::Relaxed);
            }
            return Settled;
        }
        let h_iv = eval_interval(&self.spec.height, ctx, b, None);
        let s_iv = eval_interval(&self.spec.slope, ctx, b, None);
        let bridge_bounds = self.spec.bridge.as_ref().map(|bq| bq.size_bounds(ctx, b));
        let still = support_envelope(b, h_iv, s_iv, bridge_bounds, self.tol).map_or([false; 3], |env| {
            let mut read = signed(&self.spec.shape, ctx, env).space_read();
            for tape in self.spec.overhang_tapes().into_iter().chain(self.spec.bridge_tapes()).chain(local_region.as_deref()).chain(local_exclude.as_deref()) {
                let r = tape.space_read();
                for k in 0..3 {
                    read[k] |= r[k];
                }
            }
            [!read[0], !read[1], false]
        });

        let spec_tapes = self.spec.tapes();
        let mut ps = Vec::new();
        let mut ts = false;
        for t_tape in &spec_tapes {
            for k in scope::splittable(t_tape, ctx, scope::PARAM_SPLITS) {
                if !ps.contains(&k) {
                    ps.push(k);
                }
            }
            ts |= scope::spans_t(t_tape, ctx);
        }
        let mut params = Vec::new();
        let mut t = 0.0;
        for &k in &ps {
            let span = ctx.p_spans.get(k).map_or(0.0, |(a, b)| b - a);
            if span > 0.0 {
                let weight = if span > 0.5 * self.tol { span * 1e6 } else { span * 0.25 };
                params.push((k, weight));
            }
        }
        if ts {
            let span = ctx.t_span.map_or(0.0, |(a, b)| b - a);
            if span > 0.0 {
                t = span * 8.0;
            }
        }
        let mut bound = 0.0;
        if self.can_fail() && h_iv.lo > self.tol && s_iv.hi.is_finite() {
            let c: V3 = std::array::from_fn(|k| b[k].mid());
            let bed_hi = eval_interval(&self.spec.bed, ctx, b, None).hi;
            let at_mid = scope::middle(ctx, ctx.t_span.is_some()).point();
            let in_mask =
                local_region.as_deref().is_none_or(|r| inside(eval_point(r, &at_mid, c))) && local_exclude.as_deref().is_none_or(|ex| !inside(eval_point(ex, &at_mid, c)));
            if c[2] - bed_hi > self.tol
                && in_mask
                && inside(eval_point(&local_shape, &at_mid, c))
                && !any_ray_looks_solid(&self.spec.shape, &at_mid, c, bed_hi, s_iv.hi, h_iv.lo, self.tol)
            {
                bound = -1.0;
            }
        }
        let space: V3 = std::array::from_fn(|k| if still[k] { 0.0 } else { 0.5 * (n.b[k].hi - n.b[k].lo) });
        Open { bound, smear: search::Smear { space, params, t, still }, state: BoxState { local_shape, local_region, local_exclude } }
    }

    fn seek(&self, n: &search::Node<BoxState>) -> Option<PrintWitness> {
        let b = self.clip(n.b)?;
        self.find_witness(&n.state.local_shape, n.state.local_region.as_deref(), n.state.local_exclude.as_deref(), &n.ctx, b)
    }
}

fn shift_box(b: [I; 3], v: V3) -> [I; 3] {
    std::array::from_fn(|k| add_o(b[k], I::point(v[k])))
}

fn sweep_box(b: [I; 3], d: V3, s: I, v: V3) -> [I; 3] {
    std::array::from_fn(|k| add_o(add_o(b[k], mul_o(s, I::point(d[k]))), I::point(v[k])))
}

fn raise_floor(mut b: [I; 3], floor: f64) -> [I; 3] {
    if b[2].lo < floor {
        b[2] = I::new(floor, b[2].hi.max(floor));
    }
    b
}

fn hull_box(a: [I; 3], b: [I; 3]) -> [I; 3] {
    std::array::from_fn(|k| I::new(a[k].lo.min(b[k].lo), a[k].hi.max(b[k].hi)))
}

fn support_envelope(b: [I; 3], height: I, slope: I, bridge: Option<[I; 2]>, tol: f64) -> Option<[I; 3]> {
    if !height.hi.is_finite() || !slope.hi.is_finite() {
        return None;
    }
    let mut reach = mul_o(I::point(height.hi.max(0.0)), I::point(slope.hi.max(0.0))).hi;
    if let Some([span, width]) = bridge {
        if !span.hi.is_finite() || !width.hi.is_finite() {
            return None;
        }
        reach = reach.max(add_o(I::point(span.hi.max(0.0)), I::point(width.hi.max(0.0))).hi);
    }
    let pad_xy = (reach + 2.0 * tol).next_up();
    let pad_z = (height.hi.max(0.0) + 2.0 * tol).next_up();
    if !pad_xy.is_finite() || !pad_z.is_finite() {
        return None;
    }
    let mut env = grow_box(b, pad_xy);
    env[2] = I::new((b[2].lo - pad_z).next_down(), (b[2].hi + 2.0 * tol).next_up());
    Some(env)
}

fn dot_grad(g: &G, v: V3) -> Option<I> {
    let mut sum = I::point(0.0);
    for k in 0..3 {
        if v[k] != 0.0 {
            if !(g.d[k].lo.is_finite() && g.d[k].hi.is_finite()) {
                return None;
            }
            sum = add_o(sum, mul_o(g.d[k], I::point(v[k])));
        }
    }
    (sum.lo.is_finite() && sum.hi.is_finite()).then_some(sum)
}

fn clamp_vec_norm(mut v: V3, limit: f64) -> Option<V3> {
    if !(limit > 0.0 && v.iter().all(|x| x.is_finite())) {
        return None;
    }
    let n = norm(v);
    if n == 0.0 {
        return Some(v);
    }
    if n > limit {
        let s = (limit / n) * (1.0 - 16.0 * f64::EPSILON);
        v = v.map(|c| c * s);
    }
    (norm(v) <= limit).then_some(v)
}

fn unit_dir_bounds(dx_iv: I, dy_iv: I) -> Option<(V3, f64)> {
    if !(dx_iv.lo.is_finite() && dx_iv.hi.is_finite() && dy_iv.lo.is_finite() && dy_iv.hi.is_finite()) {
        return None;
    }
    let mut dx = dx_iv;
    let mut dy = dy_iv;
    let mut max_abs = dx.lo.abs().max(dx.hi.abs()).max(dy.lo.abs()).max(dy.hi.abs());
    if !(max_abs > 0.0 && max_abs.is_finite()) {
        return None;
    }
    // Scaled by an exact power of two so dx^2 + dy^2 neither overflows nor underflows.
    if !(1e-100..=1e100).contains(&max_abs) {
        if max_abs < f64::MIN_POSITIVE {
            let boost = I::point(2.0f64.powi(512));
            dx = mul_o(dx, boost);
            dy = mul_o(dy, boost);
            max_abs = dx.lo.abs().max(dx.hi.abs()).max(dy.lo.abs()).max(dy.hi.abs());
        }
        let exp = ((max_abs.to_bits() >> 52) & 0x7ff) as i32 - 1023;
        let scale = I::point(f64::from_bits(((1023 - exp).clamp(1, 2046) as u64) << 52));
        dx = mul_o(dx, scale);
        dy = mul_o(dy, scale);
    }
    let len2 = add_o(mul_o(dx, dx), mul_o(dy, dy));
    if !(len2.lo > 0.0) {
        return None;
    }
    let len_iv = ink_core::interval::un(ink_core::graph::UnOp::Sqrt, len2);
    if !(len_iv.lo > 0.0 && len_iv.hi.is_finite()) {
        return None;
    }
    let ux_iv = div_o(dx, len_iv);
    let uy_iv = div_o(dy, len_iv);
    let mx = ux_iv.mid();
    let my = uy_iv.mid();
    let m = mx.hypot(my);
    if !(m > 0.0 && m.is_finite()) {
        return None;
    }
    let dir = [mx / m, my / m, 0.0];
    let ex = sub_o(ux_iv, I::point(dir[0]));
    let ey = sub_o(uy_iv, I::point(dir[1]));
    let err = norm([ex.lo.abs().max(ex.hi.abs()), ey.lo.abs().max(ey.hi.abs()), 0.0]);
    err.is_finite().then_some((dir, err))
}

fn box_corners(q: [I; 3]) -> [V3; 8] {
    std::array::from_fn(|i| [if i & 1 == 0 { q[0].lo } else { q[0].hi }, if i & 2 == 0 { q[1].lo } else { q[1].hi }, if i & 4 == 0 { q[2].lo } else { q[2].hi }])
}

fn candidate_shifts(f: &Tape, ctx: &Ctx, q: [I; 3], r: f64) -> Vec<V3> {
    if !(r > 0.0) {
        return Vec::new();
    }
    let corners = box_corners(q);
    let grads = eval_grads(f, ctx, &corners);
    let mut out: Vec<V3> = Vec::with_capacity(8);
    let mut push = |u: V3| {
        if let Some(v) = clamp_vec_norm(u, r)
            && !out.contains(&v)
        {
            out.push(v);
        }
    };

    let mut sum = [0.0f64; 3];
    let mut worst_v = f64::NEG_INFINITY;
    let mut worst_g = [0.0f64; 3];
    let mut worst_c = corners[0];
    for (c, g) in corners.iter().zip(&grads) {
        if g[0] > worst_v {
            worst_v = g[0];
            worst_g = [g[1], g[2], g[3]];
            worst_c = *c;
        }
        if g[0] >= -2.0 * r {
            let n = (g[1] * g[1] + g[2] * g[2] + g[3] * g[3]).sqrt();
            if n > 1e-15 && n.is_finite() {
                sum[0] -= g[1] / n;
                sum[1] -= g[2] / n;
                sum[2] -= g[3] / n;
            }
        }
    }
    let sn = (sum[0] * sum[0] + sum[1] * sum[1] + sum[2] * sum[2]).sqrt();
    if sn > 1e-12 && sn.is_finite() {
        push([sum[0] / sn * 0.98 * r, sum[1] / sn * 0.98 * r, sum[2] / sn * 0.98 * r]);
        push([sum[0] / sn * 0.5 * r, sum[1] / sn * 0.5 * r, sum[2] / sn * 0.5 * r]);
    }
    let wn = (worst_g[0] * worst_g[0] + worst_g[1] * worst_g[1] + worst_g[2] * worst_g[2]).sqrt();
    if wn > 1e-15 && wn.is_finite() {
        push([-worst_g[0] / wn * 0.98 * r, -worst_g[1] / wn * 0.98 * r, -worst_g[2] / wn * 0.98 * r]);
    }

    let mut cube: Vec<V3> = Vec::with_capacity(26);
    for dx in [-1.0f64, 0.0, 1.0] {
        for dy in [-1.0f64, 0.0, 1.0] {
            for dz in [-1.0f64, 0.0, 1.0] {
                if dx == 0.0 && dy == 0.0 && dz == 0.0 {
                    continue;
                }
                let inv = 1.0 / (dx * dx + dy * dy + dz * dz).sqrt();
                if let Some(v) = clamp_vec_norm([dx * inv * 0.98 * r, dy * inv * 0.98 * r, dz * inv * 0.98 * r], r) {
                    cube.push(v);
                }
            }
        }
    }
    let test_pts: Vec<V3> = cube.iter().map(|v| [worst_c[0] + v[0], worst_c[1] + v[1], worst_c[2] + v[2]]).collect();
    let vals = eval_points_vec(f, ctx, &test_pts);
    let mut good: Vec<(f64, V3)> = cube.into_iter().zip(vals).filter(|&(_, val)| inside(val)).map(|(v, val)| (val, v)).collect();
    good.sort_by(|a, b| a.0.total_cmp(&b.0));
    for (_, v) in good.into_iter().take(4) {
        push(v);
    }
    out
}

fn box_within_support_flat(f: &Tape, ctx: &Ctx, q: [I; 3], bed_lo: f64, budget: f64, allow_candidates: bool) -> Option<f64> {
    let above_bed = sub_o(I::point(q[2].hi), I::point(bed_lo)).hi;
    if above_bed <= 0.0 {
        return Some(0.0);
    }
    if eval_interval(f, ctx, q, None).all_inside() {
        return Some(0.0);
    }
    if above_bed <= budget {
        return Some(above_bed.max(0.0));
    }
    if !(budget > 0.0) || !allow_candidates {
        return None;
    }
    if eval_interval(f, ctx, grow_box(q, budget), None).none_inside() {
        return None;
    }
    let shifts = candidate_shifts(f, ctx, q, budget);
    for v in &shifts {
        let rv = norm(*v);
        if rv <= budget && eval_interval(f, ctx, shift_box(q, *v), None).all_inside() {
            let half_v = v.map(|x| 0.5 * x);
            if norm(half_v) <= budget && eval_interval(f, ctx, shift_box(q, half_v), None).all_inside() {
                return Some(norm(half_v));
            }
            return Some(rv);
        }
    }
    let c: V3 = std::array::from_fn(|k| q[k].mid());
    let half: V3 = std::array::from_fn(|k| (0.5 * (q[k].hi - q[k].lo)).next_up());
    let reach = budget - norm(half);
    if reach > 0.0 {
        if eval_interval(f, ctx, c.map(I::point), None).all_inside() {
            let d = far(c, c, half, q, [false; 3]);
            if d <= budget {
                return Some(d);
            }
        }
        let scale = 0.95 * reach / budget;
        for v in shifts {
            let m = [c[0] + v[0] * scale, c[1] + v[1] * scale, c[2] + v[2] * scale];
            let d = far(m, c, half, q, [false; 3]);
            if d <= budget && eval_interval(f, ctx, m.map(I::point), None).all_inside() {
                return Some(d);
            }
        }
    }
    None
}

/// q(p, u) = p + u dir + shift on tracked axes (else fixed + shift); with `proj`, (p_x, p_y) projected
/// onto the line through p along (ex, ey) at coordinate u.
#[derive(Clone, Copy)]
struct MapP {
    tracked: [bool; 3],
    fixed: [I; 3],
    dir: V3,
    u_lo: f64,
    u_hi: f64,
    shift: V3,
    proj: Option<[f64; 2]>,
}

impl MapP {
    fn sweep(dir: V3, u_lo: f64, u_hi: f64) -> Self {
        Self { tracked: [true; 3], fixed: [I::point(0.0); 3], dir, u_lo, u_hi, shift: [0.0; 3], proj: None }
    }

    fn with_fixed(mut self, axis: usize, range: I) -> Self {
        self.tracked[axis] = false;
        self.fixed[axis] = range;
        self.dir[axis] = 0.0;
        self.shift[axis] = 0.0;
        self
    }

    fn shifted(mut self, v: V3) -> Self {
        for k in 0..3 {
            self.shift[k] += v[k];
        }
        self
    }

    fn proj_coeffs([ex, ey]: [f64; 2]) -> (I, I, I) {
        let ex_i = I::point(ex);
        let ey_i = I::point(ey);
        let cxx = sub_o(I::point(1.0), mul_o(ex_i, ex_i));
        let cyy = sub_o(I::point(1.0), mul_o(ey_i, ey_i));
        let cxy = mul_o(ex_i, ey_i);
        (cxx, cyy, cxy)
    }

    fn image(&self, b: [I; 3]) -> [I; 3] {
        self.image_at(b, I::new(self.u_lo, self.u_hi))
    }

    fn image_at(&self, b: [I; 3], u_iv: I) -> [I; 3] {
        if let Some([ex, ey]) = self.proj {
            let (cxx, cyy, cxy) = Self::proj_coeffs([ex, ey]);
            let qx = add_o(add_o(sub_o(mul_o(cxx, b[0]), mul_o(cxy, b[1])), mul_o(u_iv, I::point(ex))), I::point(self.shift[0]));
            let qy = add_o(add_o(sub_o(mul_o(cyy, b[1]), mul_o(cxy, b[0])), mul_o(u_iv, I::point(ey))), I::point(self.shift[1]));
            let qz_base = if self.tracked[2] { add_o(b[2], mul_o(u_iv, I::point(self.dir[2]))) } else { self.fixed[2] };
            let qz = add_o(qz_base, I::point(self.shift[2]));
            return [qx, qy, qz];
        }
        std::array::from_fn(|k| {
            let base = if self.tracked[k] { add_o(b[k], mul_o(u_iv, I::point(self.dir[k]))) } else { self.fixed[k] };
            add_o(base, I::point(self.shift[k]))
        })
    }

    fn tracked_dir(&self) -> V3 {
        if let Some([ex, ey]) = self.proj {
            [ex, ey, if self.tracked[2] { self.dir[2] } else { 0.0 }]
        } else {
            std::array::from_fn(|k| if self.tracked[k] { self.dir[k] } else { 0.0 })
        }
    }
}

/// forall p in b, u: f_b(p) < 0 => g(q(p, u)) < 0.
fn implies_inside(f_b: &Arc<Tape>, g: &Arc<Tape>, ctx: &Ctx, b: [I; 3], map: MapP, bed_z: Option<f64>) -> bool {
    implies_inside_in(f_b, g, ctx, b, map, 0, bed_z, &mut 32)
}

fn implies_inside_in(f_b: &Arc<Tape>, g: &Arc<Tape>, ctx: &Ctx, b: [I; 3], map: MapP, depth: u32, bed_z: Option<f64>, budget: &mut usize) -> bool {
    let Some(rem) = budget.checked_sub(1) else { return false };
    *budget = rem;
    let q_box = map.image(b);
    if let Some(zb) = bed_z {
        if q_box[2].hi <= zb {
            return true;
        }
        let mut q_above = q_box;
        if q_above[2].lo < zb {
            q_above[2] = I::new(zb, q_above[2].hi);
        }
        if eval_interval(g, ctx, q_above, None).all_inside() {
            return true;
        }
        // g <= 0 on z = zb and dg/dz < 0 above it give g < 0 for every q_z > zb.
        if q_above[2].hi > zb && q_above[2].lo == zb {
            let q_bed = [q_above[0], q_above[1], I::point(zb)];
            if eval_interval(g, ctx, q_bed, None).hi <= 0.0 {
                let gg = eval_interval_grad(g, ctx, q_above);
                if gg.d[2].lo.is_finite() && gg.d[2].hi < 0.0 {
                    return true;
                }
                // Split at quarters, away from an interior abs kink at the midpoint.
                let g_reads = g.space_read();
                if !g_reads[0] && !g_reads[1] && g_reads[2] && map.proj.is_none() && map.tracked[2] && map.dir[2] <= 0.0 && map.u_lo == 0.0 && map.shift[2] == 0.0 {
                    let mid_z = q_above[2].mid();
                    let q1 = I::new(zb, mid_z).mid();
                    let q3 = I::new(mid_z, q_above[2].hi).mid();
                    if zb < q1 && q1 < q3 && q3 < q_above[2].hi {
                        let bot = [q_above[0], q_above[1], I::new(zb, q1)];
                        let mid = [q_above[0], q_above[1], I::new(q1, q3)];
                        let top = [q_above[0], q_above[1], I::new(q3, q_above[2].hi)];
                        let bot_ok = eval_interval(g, ctx, bot, None).all_inside() || {
                            let gb = eval_interval_grad(g, ctx, bot);
                            gb.d[2].lo.is_finite() && gb.d[2].hi < 0.0
                        };
                        if bot_ok && eval_interval(g, ctx, mid, None).all_inside() {
                            let top_ok = eval_interval(g, ctx, top, None).all_inside() || {
                                let gt = eval_interval_grad(g, ctx, top);
                                gt.d[2].lo >= 0.0 && gt.d[2].hi.is_finite() && implies_inside_in(f_b, g, ctx, b, MapP { u_hi: 0.0, ..map }, depth + 1, None, budget)
                            };
                            if top_ok {
                                return true;
                            }
                        }
                    }
                }
            }
        }
    }
    if eval_interval(f_b, ctx, b, None).none_inside() || eval_interval(g, ctx, q_box, None).all_inside() {
        return true;
    }
    if mvf_implies(f_b, g, ctx, b, map, q_box) {
        return true;
    }
    if depth >= 6 || *budget == 0 {
        return false;
    }
    match split_top(g) {
        TopOp::Unwrap(sub) => return implies_inside_in(f_b, &sub, ctx, b, map, depth + 1, bed_z, budget),
        TopOp::And(g1, g2) => {
            return implies_inside_in(f_b, &g1, ctx, b, map, depth + 1, bed_z, budget) && implies_inside_in(f_b, &g2, ctx, b, map, depth + 1, bed_z, budget);
        }
        TopOp::Or(g1, g2) => {
            return implies_inside_in(f_b, &g1, ctx, b, map, depth + 1, bed_z, budget) || implies_inside_in(f_b, &g2, ctx, b, map, depth + 1, bed_z, budget);
        }
        TopOp::Leaf => {}
    }
    // Or(A, B) < 0 => g < 0 iff both imply g; And(A, B) < 0 => g < 0 if either does.
    match split_top(f_b) {
        TopOp::Unwrap(sub) => return implies_inside_in(&sub, g, ctx, b, map, depth + 1, bed_z, budget),
        TopOp::Or(f1, f2) => {
            return implies_inside_in(&f1, g, ctx, b, map, depth + 1, bed_z, budget) && implies_inside_in(&f2, g, ctx, b, map, depth + 1, bed_z, budget);
        }
        TopOp::And(f1, f2) => {
            return implies_inside_in(&f1, g, ctx, b, map, depth + 1, bed_z, budget) || implies_inside_in(&f2, g, ctx, b, map, depth + 1, bed_z, budget);
        }
        TopOp::Leaf => {}
    }
    false
}

/// Find alpha > 0 with alpha f_b(p) - g(q(p, u)) >= 0 over b and u.
fn mvf_implies(f_b: &Tape, g: &Tape, ctx: &Ctx, b: [I; 3], map: MapP, q_box: [I; 3]) -> bool {
    let g_reads = g.space_read();
    if map.proj.is_none() && f_b.same(g) && (0..3).all(|k| !g_reads[k] || (map.tracked[k] && map.shift[k] == 0.0 && (map.dir[k] == 0.0 || map.u_lo == map.u_hi))) {
        let u0 = map.u_lo;
        if (0..3).all(|k| !g_reads[k] || (u0 * map.dir[k] == 0.0)) {
            return true;
        }
    }
    let c: V3 = std::array::from_fn(|k| b[k].mid());
    let half: V3 = std::array::from_fn(|k| sub_o(I::point(b[k].hi), I::point(c[k])).hi.max(sub_o(I::point(c[k]), I::point(b[k].lo)).hi));
    let fc = eval_interval(f_b, ctx, c.map(I::point), None);
    if !(fc.lo.is_finite() && fc.hi.is_finite()) {
        return false;
    }
    let gf = eval_interval_grad(f_b, ctx, b);
    let gg = eval_interval_grad(g, ctx, q_box);
    // g(p + shift + u dir) - g(p) = zeta . shift + u (zeta . dir) for one subgradient zeta: u stays factored.
    if map.proj.is_none() && f_b.same(g) && (0..3).all(|k| !g_reads[k] || map.tracked[k]) {
        let hull = hull_box(b, q_box);
        let gh = eval_interval_grad(g, ctx, hull);
        let shift_m: V3 = std::array::from_fn(|k| if g_reads[k] { map.shift[k] } else { 0.0 });
        let dir_m: V3 = std::array::from_fn(|k| if g_reads[k] { map.dir[k] } else { 0.0 });
        if let (Some(st), Some(dt)) = (dot_grad(&gh, shift_m), dot_grad(&gh, dir_m)) {
            let rise = add_o(st, mul_o(I::new(map.u_lo, map.u_hi), dt));
            if rise.hi <= 0.0 {
                return true;
            }
        }
    }
    let (u_eval, u_err) = if map.u_hi > map.u_lo {
        let Some(du) = dot_grad(&gg, map.tracked_dir()) else { return false };
        if du.hi <= 0.0 {
            (map.u_lo, 0.0)
        } else if du.lo >= 0.0 {
            (map.u_hi, 0.0)
        } else {
            let u_mid = 0.5 * (map.u_lo + map.u_hi);
            let u_half = sub_o(I::point(map.u_hi), I::point(u_mid)).hi.max(sub_o(I::point(u_mid), I::point(map.u_lo)).hi);
            let du_max = du.lo.abs().max(du.hi.abs());
            (u_mid, mul_o(I::point(du_max), I::point(u_half)).hi)
        }
    } else {
        (map.u_lo, 0.0)
    };
    if !u_err.is_finite() {
        return false;
    }
    let gc = eval_interval(g, ctx, map.image_at(c.map(I::point), I::point(u_eval)), None);
    if !(gc.lo.is_finite() && gc.hi.is_finite()) {
        return false;
    }
    let gg_p: [I; 3] = if let Some([ex, ey]) = map.proj {
        let (cxx, cyy, cxy) = MapP::proj_coeffs([ex, ey]);
        let gpx = sub_o(mul_o(cxx, gg.d[0]), mul_o(cxy, gg.d[1]));
        let gpy = sub_o(mul_o(cyy, gg.d[1]), mul_o(cxy, gg.d[0]));
        let gpz = if map.tracked[2] { gg.d[2] } else { I::point(0.0) };
        [gpx, gpy, gpz]
    } else {
        std::array::from_fn(|k| if map.tracked[k] { gg.d[k] } else { I::point(0.0) })
    };
    {
        let mut err0 = u_err;
        let mut ok0 = true;
        for k in 0..3 {
            if map.proj.is_some() || map.tracked[k] {
                if !(gg_p[k].lo.is_finite() && gg_p[k].hi.is_finite()) {
                    ok0 = false;
                    break;
                }
                let dk_max = gg_p[k].lo.abs().max(gg_p[k].hi.abs());
                err0 = add_o(I::point(err0), mul_o(I::point(dk_max), I::point(half[k]))).hi;
            }
        }
        if ok0 && err0.is_finite() && add_o(I::point(gc.hi), I::point(err0)).hi < 0.0 {
            return true;
        }
    }
    let check_alpha = |alpha: f64| -> bool {
        if !(alpha > 0.0 && alpha.is_finite()) {
            return false;
        }
        let hc = sub_o(mul_o(I::point(alpha), fc), gc);
        let mut err = u_err;
        for k in 0..3 {
            let gfk = mul_o(I::point(alpha), gf.d[k]);
            let dk = sub_o(gfk, gg_p[k]);
            if !(dk.lo.is_finite() && dk.hi.is_finite()) {
                return false;
            }
            let dk_max = dk.lo.abs().max(dk.hi.abs());
            err = add_o(I::point(err), mul_o(I::point(dk_max), I::point(half[k]))).hi;
        }
        err.is_finite() && sub_o(I::point(hc.lo), I::point(err)).lo >= 0.0
    };
    if check_alpha(1.0) {
        return true;
    }
    let nf = (0..3).map(|k| gf.d[k].mid().powi(2)).sum::<f64>().sqrt();
    let ng = (0..3).map(|k| gg_p[k].mid().powi(2)).sum::<f64>().sqrt();
    if nf > 1e-12 && ng > 1e-12 && nf.is_finite() && ng.is_finite() {
        let alpha = ng / nf;
        if (alpha - 1.0).abs() > 1e-9 && check_alpha(alpha) {
            return true;
        }
    }
    false
}

enum TopOp {
    /// max(a, b) or -min(a, b): both must be < 0.
    And(Arc<Tape>, Arc<Tape>),
    /// min(a, b) or -max(a, b): either may be < 0.
    Or(Arc<Tape>, Arc<Tape>),
    Unwrap(Arc<Tape>),
    Leaf,
}

fn split_top(t: &Arc<Tape>) -> TopOp {
    let Some(mut idx) = t.ssa.len().checked_sub(1) else { return TopOp::Leaf };
    let mut neg = false;
    let mut stripped = false;
    for _ in 0..8 {
        let ins = &t.ssa[idx];
        match ins.op {
            Op::Tag(_) | Op::Lipschitz | Op::Real => {
                stripped = true;
                idx = ins.a as usize;
            }
            Op::Un(ink_core::graph::UnOp::Neg) => {
                if neg {
                    stripped = true;
                }
                neg = !neg;
                idx = ins.a as usize;
            }
            Op::Bin(op @ (BinOp::Max | BinOp::Emax | BinOp::Min)) => {
                let [a, b] = [ins.a, ins.b].map(|i| Arc::new(t.cone_terms(&[(i as usize, !neg)])));
                return if (op == BinOp::Min) ^ neg { TopOp::Or(a, b) } else { TopOp::And(a, b) };
            }
            _ => {
                return if stripped { TopOp::Unwrap(Arc::new(t.cone_terms(&[(idx, !neg)]))) } else { TopOp::Leaf };
            }
        }
    }
    TopOp::Leaf
}

fn collect_terms(t: &Arc<Tape>, conjunction: bool, levels: u32, out: &mut Vec<Arc<Tape>>) {
    if levels > 0 {
        match (conjunction, split_top(t)) {
            (true, TopOp::And(a, b)) | (false, TopOp::Or(a, b)) => {
                collect_terms(&a, conjunction, levels - 1, out);
                collect_terms(&b, conjunction, levels - 1, out);
                return;
            }
            (_, TopOp::Unwrap(sub)) => {
                out.push(sub);
                return;
            }
            _ => {}
        }
    }
    out.push(t.clone());
}

/// Find alpha > 0 with phi(q + v_a) + alpha psi(q + v_b) < 0 on q_box.
fn oppose_under_shifts(phi: &Tape, psi: &Tape, ctx: &Ctx, q_box: [I; 3], v_a: V3, v_b: V3) -> bool {
    let c: V3 = std::array::from_fn(|k| q_box[k].mid());
    let half: V3 = std::array::from_fn(|k| sub_o(I::point(q_box[k].hi), I::point(c[k])).hi.max(sub_o(I::point(c[k]), I::point(q_box[k].lo)).hi));
    let qa = shift_box(q_box, v_a);
    let qb = shift_box(q_box, v_b);
    let phi_c = eval_interval(phi, ctx, shift_box(c.map(I::point), v_a), None);
    let psi_c = eval_interval(psi, ctx, shift_box(c.map(I::point), v_b), None);
    if !(phi_c.hi.is_finite() && psi_c.hi.is_finite()) {
        return false;
    }
    let g_phi = eval_interval_grad(phi, ctx, qa);
    let g_psi = eval_interval_grad(psi, ctx, qb);
    let check_alpha = |alpha: f64| -> bool {
        if !(alpha > 0.0 && alpha.is_finite()) {
            return false;
        }
        let sum_c = add_o(phi_c, mul_o(I::point(alpha), psi_c));
        let mut err = 0.0f64;
        for k in 0..3 {
            let dk = add_o(g_phi.d[k], mul_o(I::point(alpha), g_psi.d[k]));
            if !(dk.lo.is_finite() && dk.hi.is_finite()) {
                return false;
            }
            let dk_max = dk.lo.abs().max(dk.hi.abs());
            err = add_o(I::point(err), mul_o(I::point(dk_max), I::point(half[k]))).hi;
        }
        err.is_finite() && add_o(I::point(sum_c.hi), I::point(err)).hi < 0.0
    };
    if check_alpha(1.0) {
        return true;
    }
    let np = (0..3).map(|k| g_phi.d[k].mid().powi(2)).sum::<f64>().sqrt();
    let nq = (0..3).map(|k| g_psi.d[k].mid().powi(2)).sum::<f64>().sqrt();
    if np > 1e-12 && nq > 1e-12 && np.is_finite() && nq.is_finite() {
        let alpha = np / nq;
        if (alpha - 1.0).abs() > 1e-9 && check_alpha(alpha) {
            return true;
        }
    }
    false
}

#[derive(Clone, Copy)]
struct Support<'a> {
    f_b: &'a Arc<Tape>,
    f: &'a Arc<Tape>,
    ctx: &'a Ctx,
    b: [I; 3],
    bed_lo: f64,
    delta: f64,
}

impl Support<'_> {
    fn cond_seam_split(&self, map: MapP) -> Option<f64> {
        let Self { f_b, f, ctx, b, delta: budget, .. } = *self;
        if !(budget > 0.0) {
            return None;
        }
        let q_box = map.image(b);
        let q_hull = grow_box(q_box, budget);
        let g_hull = signed(f, ctx, q_hull);
        let mut top_conj = Vec::new();
        collect_terms(&g_hull, true, 8, &mut top_conj);
        let mut union_idx = None;
        for (idx, c) in top_conj.iter().enumerate() {
            let mut br = Vec::new();
            collect_terms(c, false, 6, &mut br);
            if br.len() >= 2 {
                union_idx = Some((idx, br));
                break;
            }
        }
        let (u_idx, raw_branches) = union_idx?;
        let outer_conj: Vec<Arc<Tape>> = top_conj.into_iter().enumerate().filter_map(|(i, c)| (i != u_idx).then_some(c)).collect();
        let branches: Vec<Arc<Tape>> = raw_branches.into_iter().filter(|br| !eval_interval(br, ctx, q_hull, None).none_inside()).take(4).collect();
        if branches.len() < 2 {
            return None;
        }
        let mut one_rem: Vec<(Arc<Tape>, Vec<Arc<Tape>>)> = Vec::new();
        for br in &branches {
            let mut conjs = Vec::new();
            collect_terms(br, true, 8, &mut conjs);
            conjs.extend(outer_conj.iter().cloned());
            let mut unproved = Vec::new();
            let mut proved = Vec::with_capacity(conjs.len());
            for c in conjs {
                if implies_inside(f_b, &c, ctx, b, map, None) {
                    proved.push(c);
                } else {
                    unproved.push(c);
                    if unproved.len() > 1 {
                        break;
                    }
                }
            }
            if unproved.is_empty() {
                return Some(0.0);
            }
            if unproved.len() == 1 {
                one_rem.push((unproved.pop().unwrap(), proved));
            }
        }
        if one_rem.len() < 2 {
            return None;
        }
        for i in 0..one_rem.len() {
            let (ref phi, ref other_a) = one_rem[i];
            let g_phi = eval_interval_grad(phi, ctx, q_box);
            let n = [g_phi.d[0].mid(), g_phi.d[1].mid(), g_phi.d[2].mid()];
            let nm = (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt();
            if !(nm > 1e-12 && nm.is_finite()) {
                continue;
            }
            let u = [n[0] / nm, n[1] / nm, n[2] / nm];
            let Some(v_in_a) = clamp_vec_norm([-0.98 * budget * u[0], -0.98 * budget * u[1], -0.98 * budget * u[2]], budget) else { continue };
            let Some(v_in_b) = clamp_vec_norm([0.98 * budget * u[0], 0.98 * budget * u[1], 0.98 * budget * u[2]], budget) else { continue };
            for (psi, other_b) in &one_rem[(i + 1)..] {
                for (va, vb) in [(v_in_a, [0.0; 3]), ([0.0; 3], v_in_b), (v_in_a, v_in_b)] {
                    if !oppose_under_shifts(phi, psi, ctx, q_box, va, vb) {
                        continue;
                    }
                    let ok_a = va == [0.0; 3] || {
                        let ma = map.shifted(va);
                        other_a.iter().all(|c| implies_inside(f_b, c, ctx, b, ma, None))
                    };
                    if !ok_a {
                        continue;
                    }
                    let ok_b = vb == [0.0; 3] || {
                        let mb = map.shifted(vb);
                        other_b.iter().all(|c| implies_inside(f_b, c, ctx, b, mb, None))
                    };
                    if ok_b {
                        return Some(norm(va).max(norm(vb)));
                    }
                }
            }
        }
        None
    }

    fn cond_within_support_flat(&self, map: MapP, extra_shifts: &[V3], allow_candidates: bool) -> Option<f64> {
        let Self { f_b, f, ctx, b, bed_lo, delta: budget } = *self;
        let q_box = map.image(b);
        if let Some(r) = box_within_support_flat(f, ctx, q_box, bed_lo, 0.0, false) {
            return Some(r);
        }
        let g0 = signed(f, ctx, q_box);
        if implies_inside(f_b, &g0, ctx, b, map, None) {
            return Some(0.0);
        }
        if !(budget > 0.0) {
            return None;
        }
        if let Some(r) = box_within_support_flat(f, ctx, q_box, bed_lo, budget, allow_candidates) {
            return Some(r);
        }
        if allow_candidates && let Some(r) = self.cond_seam_split(map) {
            return Some(r);
        }
        let thin_z = q_box[2].hi - q_box[2].lo <= 0.6 * budget;
        let mut shifts: Vec<V3> = Vec::with_capacity(extra_shifts.len() + 6);
        for &v in extra_shifts {
            if !thin_z && v[2] != 0.0 {
                continue;
            }
            if norm(v) <= budget && !shifts.contains(&v) {
                shifts.push(v);
            }
        }
        if thin_z {
            for dz in [-0.95 * budget, 0.95 * budget] {
                if let Some(v) = clamp_vec_norm([0.0, 0.0, dz], budget)
                    && !shifts.contains(&v)
                {
                    shifts.push(v);
                }
            }
            if allow_candidates {
                let g = eval_grads(f_b, ctx, &[b.map(|x| x.mid())])[0];
                add_inward_shifts(&mut shifts, -g[1], -g[2], budget);
            }
        }
        if allow_candidates && shifts.len() < 6 {
            for v in candidate_shifts(f, ctx, q_box, budget).into_iter().take(3) {
                if norm(v) <= budget && !shifts.contains(&v) {
                    shifts.push(v);
                }
            }
        }
        let box_inside = |v| eval_interval(f, ctx, map.shifted(v).image(b), None).all_inside();
        let conditional = |v| {
            let shifted = map.shifted(v);
            implies_inside(f_b, &signed(f, ctx, shifted.image(b)), ctx, b, shifted, None)
        };
        for v in shifts {
            if box_inside(v) {
                return Some(tighten_shift(v, box_inside));
            }
            if conditional(v) {
                return Some(tighten_shift(v, conditional));
            }
        }
        None
    }
}

fn add_inward_shifts(shifts: &mut Vec<V3>, x: f64, y: f64, budget: f64) {
    let len = x.hypot(y);
    if len > 1e-12 && len.is_finite() {
        let (dx, dy) = (x / len * 0.6 * budget, y / len * 0.6 * budget);
        for dz in [0.0, -0.6 * budget, 0.6 * budget] {
            if let Some(v) = clamp_vec_norm([dx, dy, dz], budget)
                && !shifts.contains(&v)
            {
                shifts.push(v);
            }
        }
    }
}

fn tighten_shift(mut v: V3, inside: impl Fn(V3) -> bool) -> f64 {
    for _ in 0..3 {
        let half = v.map(|x| 0.5 * x);
        if !inside(half) {
            break;
        }
        v = half;
    }
    norm(v)
}

fn cover_z(z: I, budget: f64, floor: f64, end_candidates: bool, check: impl Fn(I, bool) -> Option<f64>) -> Option<f64> {
    check(I::point(z.hi), end_candidates)?;
    check(I::point(z.lo), end_candidates)?;
    bisect_z(z, budget, floor, &mut 80, &check)
}

fn bisect_z(z_iv: I, budget: f64, stop_dz: f64, nodes: &mut usize, check: &impl Fn(I, bool) -> Option<f64>) -> Option<f64> {
    if crate::stop::reached() {
        return None;
    }
    *nodes = nodes.checked_sub(1)?;
    let dz = z_iv.hi - z_iv.lo;
    let is_leaf = !(dz > 0.6 * budget);
    if let Some(r) = check(z_iv, is_leaf) {
        return Some(r);
    }
    if *nodes < 2 || !(dz > stop_dz) {
        return None;
    }
    let mid_z = z_iv.mid();
    if !(z_iv.lo < mid_z && mid_z < z_iv.hi) {
        return None;
    }
    let r1 = bisect_z(I::new(z_iv.lo, mid_z), budget, stop_dz, nodes, check)?;
    let r2 = bisect_z(I::new(mid_z, z_iv.hi), budget, stop_dz, nodes, check)?;
    Some(r1.max(r2))
}

impl Support<'_> {
    fn cond_within_support(&self, map: MapP, extra_shifts: &[V3]) -> Option<f64> {
        let Self { f_b, ctx, b, delta: budget, .. } = *self;
        if let Some(r) = self.cond_within_support_flat(map, extra_shifts, true) {
            return Some(r);
        }
        let q_box = map.image(b);
        let dz = q_box[2].hi - q_box[2].lo;
        if !(budget > 0.0 && dz > 0.5 * budget) {
            return None;
        }
        let mut local_shifts: Vec<V3> = extra_shifts.to_vec();
        if local_shifts.is_empty() && budget > 0.0 {
            let mut sx = 0.0f64;
            let mut sy = 0.0f64;
            for g in eval_grads(f_b, ctx, &box_corners(b)) {
                let gn = g[1].hypot(g[2]);
                if gn > 1e-12 && gn.is_finite() {
                    sx -= g[1] / gn;
                    sy -= g[2] / gn;
                }
            }
            add_inward_shifts(&mut local_shifts, sx, sy, budget);
        }
        cover_z(q_box[2], budget, 0.4 * budget, false, |z, candidates| self.cond_within_support_flat(map.with_fixed(2, z), &local_shifts, candidates))
    }

    fn cond_vertical_column(&self, base_map: MapP, h_hi: f64, extra_shifts: &[V3]) -> Option<f64> {
        let Self { f_b, f, ctx, b, bed_lo, delta: budget } = *self;
        let raw_lo = sub_o(I::point(b[2].lo), I::point(h_hi)).lo;
        if raw_lo < bed_lo && budget > 0.0 {
            if b[2].hi <= bed_lo {
                return Some(0.0);
            }
            let z_exact = I::new(bed_lo, b[2].hi);
            let m_exact = base_map.with_fixed(2, z_exact);
            let g_exact = signed(f, ctx, m_exact.image(b));
            if implies_inside(f_b, &g_exact, ctx, b, m_exact, Some(bed_lo)) {
                return Some(0.0);
            }
        }
        // Points with q_z <= bed_lo + budget are already within budget of the bed.
        let bed_tol = add_o(I::point(bed_lo), I::point(budget)).lo;
        let clipped_bed = raw_lo < bed_tol;
        let z_lo_col = raw_lo.max(bed_tol);
        let floor_r = if clipped_bed { budget } else { 0.0 };
        if b[2].hi <= z_lo_col {
            return Some(floor_r);
        }
        let z_full = I::new(z_lo_col, b[2].hi);
        if let Some(r) = self.cond_within_support(base_map.with_fixed(2, z_full), extra_shifts) {
            return Some(r.max(floor_r));
        }
        let dz = sub_o(I::point(b[2].hi), I::point(b[2].lo)).hi;
        if !(dz > 0.0) {
            return None;
        }
        let s_drop = dz.min(h_hi);
        let z_top_lo = sub_o(I::point(b[2].lo), I::point(s_drop)).lo.max(bed_tol);
        let z_top = I::new(z_top_lo, b[2].hi.max(z_top_lo));
        let mut top_s0 = base_map;
        top_s0.tracked[2] = true;
        top_s0.dir[2] = 0.0;
        let check_top_shift = |v: V3| -> Option<f64> {
            if !(norm(v) <= budget) {
                return None;
            }
            let m0 = top_s0.shifted(v);
            let mut q_top = m0.image(b);
            q_top[2] = add_o(z_top, I::point(v[2]));
            if q_top[2].lo < bed_lo {
                q_top[2] = I::new(bed_lo, q_top[2].hi.max(bed_lo));
            }
            let g_top = signed(f, ctx, q_top);
            // dg_top / dz >= 0 on q_top, so descending -s only decreases g_top.
            let grad_top = eval_interval_grad(&g_top, ctx, q_top);
            if !(grad_top.d[2].lo >= 0.0 && grad_top.d[2].hi.is_finite()) {
                return None;
            }
            implies_inside(f_b, &g_top, ctx, b, m0, None).then(|| norm(v))
        };
        let r_top = check_top_shift([0.0; 3]).or_else(|| extra_shifts.iter().copied().find_map(check_top_shift))?;
        if s_drop >= h_hi || b[2].lo <= z_lo_col {
            return Some(r_top.max(floor_r));
        }
        let z_bot = I::new(z_lo_col, b[2].lo);
        let r_bot = self.cond_within_support(base_map.with_fixed(2, z_bot), extra_shifts)?;
        Some(r_top.max(r_bot).max(floor_r))
    }
}

fn box_within_support(f: &Tape, ctx: &Ctx, q: [I; 3], bed_lo: f64, budget: f64) -> Option<f64> {
    if let Some(r) = box_within_support_flat(f, ctx, q, bed_lo, budget, true) {
        return Some(r);
    }
    let dz = q[2].hi - q[2].lo;
    if !(budget > 0.0 && dz > 0.5 * budget) {
        return None;
    }
    cover_z(q[2], budget, 0.5 * budget, true, |z, candidates| {
        let mut sub = q;
        sub[2] = z;
        box_within_support_flat(f, ctx, sub, bed_lo, budget, candidates)
    })
}

impl Support<'_> {
    /// dist(p + s d, M) <= delta for every p in b and s; `exact` iff zero tolerance was used.
    #[allow(clippy::too_many_arguments)]
    fn prove_segment(&self, d: V3, s_lo: f64, mut s_hi: f64, start_in_s: bool, depth: u32, nodes: &mut usize) -> Option<bool> {
        let Self { f_b, f, ctx, b, bed_lo, delta } = *self;
        if s_hi <= s_lo {
            return Some(true);
        }
        *nodes = nodes.checked_sub(1)?;
        let e0 = sweep_box(b, d, I::new(s_lo, s_hi), [0.0; 3]);
        let above_bed = sub_o(I::point(e0[2].hi), I::point(bed_lo)).hi;
        if above_bed <= 0.0 {
            return Some(true);
        }
        let z_floor_tol = add_o(I::point(bed_lo), I::point(delta)).lo;
        let clamp_z = |bx, floor| if d[2] < 0.0 { raise_floor(bx, floor) } else { bx };
        if d[2] < 0.0 && e0[2].lo < bed_lo {
            let drop = -d[2];
            let s_bed_exact = div_o(sub_o(I::point(b[2].hi), I::point(bed_lo)), I::point(drop)).hi;
            if s_bed_exact < s_hi {
                s_hi = s_bed_exact;
            }
            if s_hi <= s_lo {
                return Some(true);
            }
        }

        let e0_exact = clamp_z(sweep_box(b, d, I::new(s_lo, s_hi), [0.0; 3]), bed_lo);
        if eval_interval(f, ctx, e0_exact, None).all_inside() {
            return Some(true);
        }
        if start_in_s && s_lo == 0.0 {
            let f_sub = signed(f, ctx, hull_box(b, e0_exact));
            let g = eval_interval_grad(&f_sub, ctx, e0_exact);
            if dot_grad(&g, d).is_some_and(|dd| dd.hi <= 0.0) {
                return Some(true);
            }
        }
        if start_in_s {
            let seg_map = MapP::sweep(d, s_lo, s_hi);
            let g_seg = signed(f, ctx, e0_exact);
            if implies_inside(f_b, &g_seg, ctx, b, seg_map, (d[2] < 0.0).then_some(bed_lo)) {
                return Some(true);
            }
        }

        if above_bed <= delta {
            return Some(false);
        }
        let mut clipped_with_tol = false;
        if d[2] < 0.0 && e0[2].lo < bed_lo + delta {
            let drop = -d[2];
            let s_bed_tol = div_o(sub_o(I::point(b[2].hi), add_o(I::point(bed_lo), I::point(delta))), I::point(drop)).hi;
            if s_bed_tol <= s_lo {
                return Some(false);
            }
            if s_bed_tol < s_hi {
                s_hi = s_bed_tol;
                clipped_with_tol = true;
            }
        }

        let qb_end = clamp_z(sweep_box(b, d, I::point(s_hi), [0.0; 3]), bed_lo);
        if sub_o(I::point(qb_end[2].lo), I::point(bed_lo)).lo > delta && eval_interval(f, ctx, grow_box(qb_end, delta), None).none_inside() {
            return None;
        }

        let e0 = if clipped_with_tol { clamp_z(sweep_box(b, d, I::new(s_lo, s_hi), [0.0; 3]), bed_lo) } else { e0_exact };
        if clipped_with_tol && eval_interval(f, ctx, e0, None).all_inside() {
            return Some(false);
        }
        if d[0] == 0.0 && d[1] == 0.0 && depth == 0 {
            if start_in_s && s_lo == 0.0 {
                let base = MapP::sweep([0.0; 3], 0.0, 0.0).with_fixed(2, I::point(0.0));
                if let Some(r) = self.cond_vertical_column(base, s_hi, &[]) {
                    return Some(r == 0.0 && !clipped_with_tol);
                }
            } else if box_within_support(f, ctx, e0, bed_lo, delta).is_some() {
                return Some(false);
            }
        }

        if clipped_with_tol && start_in_s && s_lo == 0.0 {
            let f_sub = signed(f, ctx, hull_box(b, e0));
            let g = eval_interval_grad(&f_sub, ctx, e0);
            if dot_grad(&g, d).is_some_and(|dd| dd.hi <= 0.0) {
                return Some(false);
            }
        }

        if start_in_s {
            let seg_map = MapP::sweep(d, s_lo, s_hi);
            if clipped_with_tol {
                let g_seg = signed(f, ctx, e0);
                if implies_inside(f_b, &g_seg, ctx, b, seg_map, None) {
                    return Some(false);
                }
            }
            if delta > 0.0 && d[2] < 0.0 {
                let e0_tol_above = clamp_z(sweep_box(b, d, I::new(s_lo, s_hi), [0.0; 3]), z_floor_tol);
                let g_above = signed(f, ctx, e0_tol_above);
                if implies_inside(f_b, &g_above, ctx, b, seg_map, Some(z_floor_tol)) {
                    return Some(false);
                }
            }
            if depth == 0 && self.cond_seam_split(seg_map).is_some() {
                return Some(false);
            }
        }

        if delta > 0.0 && depth > 0 {
            let dxy = d[0].hypot(d[1]);
            if dxy > 1e-12
                && let Some(vh) = clamp_vec_norm([d[0] / dxy * 0.98 * delta, d[1] / dxy * 0.98 * delta, 0.0], delta)
            {
                let ev = clamp_z(shift_box(e0, vh), bed_lo);
                if eval_interval(f, ctx, ev, None).all_inside() {
                    return Some(false);
                }
                if start_in_s {
                    let seg_v = MapP::sweep(d, s_lo, s_hi).shifted(vh);
                    let ev_above = if d[2] < 0.0 { clamp_z(shift_box(e0, vh), z_floor_tol) } else { ev };
                    let gv = signed(f, ctx, ev_above);
                    if implies_inside(f_b, &gv, ctx, b, seg_v, (d[2] < 0.0).then_some(z_floor_tol)) {
                        return Some(false);
                    }
                }
            }
        }
        if delta > 0.0 && depth == 0 {
            let mid_s = 0.5 * (s_lo + s_hi);
            let q_mid = clamp_z(sweep_box(b, d, I::point(mid_s), [0.0; 3]), z_floor_tol);
            let mut shifts = Vec::with_capacity(5);
            let dxy = d[0].hypot(d[1]);
            if start_in_s && s_lo == 0.0 && dxy > 1e-12 {
                let (ux, uy) = (d[0] / dxy, d[1] / dxy);
                if let Some(vh) = clamp_vec_norm([ux * 0.98 * delta, uy * 0.98 * delta, 0.0], delta) {
                    shifts.push(vh);
                }
                let (mut sx, mut sy) = (ux, uy);
                for g in eval_grads(f_b, ctx, &box_corners(b)) {
                    let gn = g[1].hypot(g[2]);
                    if gn > 1e-12 && gn.is_finite() {
                        sx -= g[1] / gn;
                        sy -= g[2] / gn;
                    }
                }
                let sn = sx.hypot(sy);
                if sn > 1e-12
                    && sn.is_finite()
                    && let Some(vb) = clamp_vec_norm([sx / sn * 0.98 * delta, sy / sn * 0.98 * delta, 0.0], delta)
                    && !shifts.contains(&vb)
                {
                    shifts.push(vb);
                }
            }
            let target = if start_in_s && s_lo == 0.0 { b } else { q_mid };
            for v in candidate_shifts(f, ctx, target, delta).into_iter().take(2) {
                if !shifts.contains(&v) {
                    shifts.push(v);
                }
            }
            let b_above = raise_floor(b, z_floor_tol);
            let e0_tol = clamp_z(sweep_box(b_above, d, I::new(s_lo, s_hi), [0.0; 3]), z_floor_tol);
            let f_b_above = if start_in_s && s_lo == 0.0 && (d[0] != 0.0 || d[1] != 0.0) { Some(signed(f_b, ctx, b_above)) } else { None };
            for (v_idx, v) in shifts.into_iter().enumerate() {
                if !(norm(v) <= delta) {
                    continue;
                }
                let ev = clamp_z(shift_box(e0_tol, v), bed_lo);
                if eval_interval(f, ctx, ev, None).all_inside() {
                    return Some(false);
                }
                if start_in_s && s_lo == 0.0 {
                    let e_shift = hull_box(b_above, shift_box(b_above, v));
                    let f_sub = signed(f, ctx, hull_box(e_shift, ev));
                    let g0 = eval_interval_grad(&f_sub, ctx, e_shift);
                    if let Some(gain) = dot_grad(&g0, v)
                        && gain.hi < 0.0
                        && sliced_descent(&f_sub, ctx, b_above, d, v, z_floor_tol, bed_lo, 0.0, s_hi, gain.hi, 0).is_some()
                    {
                        return Some(false);
                    }
                    if v_idx < 3
                        && let Some(ref f_b) = f_b_above
                        && mvf_segment_sliced(f_b, f, ctx, b_above, d, v, z_floor_tol, 0.0, s_hi, 0)
                    {
                        return Some(false);
                    }
                }
            }
        }

        let qa_end = clamp_z(sweep_box(b, d, I::point(s_lo), [0.0; 3]), bed_lo);
        let end_dist = |s_val: f64, q_end: [I; 3]| -> Option<f64> {
            if start_in_s && s_val == 0.0 {
                return Some(0.0);
            }
            if start_in_s {
                let emap = MapP::sweep(d, s_val, s_val);
                let dxy = d[0].hypot(d[1]);
                let mut extra = Vec::with_capacity(2);
                if dxy > 1e-12 {
                    let (ux, uy) = (d[0] / dxy, d[1] / dxy);
                    for frac in [0.98, -0.98] {
                        if let Some(v) = clamp_vec_norm([ux * frac * delta, uy * frac * delta, 0.0], delta) {
                            extra.push(v);
                        }
                    }
                }
                return self.cond_within_support_flat(emap, &extra, false);
            }
            if d[0] == 0.0 && d[1] == 0.0 { box_within_support(f, ctx, q_end, bed_lo, delta) } else { box_within_support_flat(f, ctx, q_end, bed_lo, delta, depth == 0) }
        };
        let ra = end_dist(s_lo, qa_end)?;
        let rb = end_dist(s_hi, qb_end)?;
        let seg_len = mul_o(I::point(norm(d)), sub_o(I::point(s_hi), I::point(s_lo))).hi;
        let two_delta = mul_o(I::point(2.0), I::point(delta)).lo;
        if add_o(add_o(I::point(ra), I::point(rb)), I::point(seg_len)).hi <= two_delta {
            return Some(false);
        }

        if *nodes < 2 || depth >= 6 || !(s_hi - s_lo > 1e-12 * s_hi.abs().max(delta)) {
            return None;
        }
        if depth == 0 && start_in_s {
            let c: V3 = std::array::from_fn(|k| b[k].mid());
            if inside(eval_point(f_b, ctx, c)) {
                for i in 1..8 {
                    let s = s_lo + (s_hi - s_lo) * (i as f64 / 8.0);
                    let q = [c[0] + s * d[0], c[1] + s * d[1], c[2] + s * d[2]];
                    if q[2] > bed_lo + delta && !inside(eval_point(f, ctx, q)) && eval_interval(f, ctx, grow_box(q.map(I::point), delta), None).none_inside() {
                        return None;
                    }
                }
            }
        }
        let mid = 0.5 * (s_lo + s_hi);
        if !(s_lo < mid && mid < s_hi) {
            return None;
        }
        let qm = clamp_z(sweep_box(b, d, I::point(mid), [0.0; 3]), bed_lo);
        end_dist(mid, qm)?;
        let a = self.prove_segment(d, s_lo, mid, start_in_s, depth + 1, nodes)?;
        let b_ok = self.prove_segment(d, mid, s_hi, start_in_s, depth + 1, nodes)?;
        Some(a && b_ok && !clipped_with_tol)
    }
}

#[allow(clippy::too_many_arguments)]
fn sliced_descent(f_sub: &Tape, ctx: &Ctx, b_above: [I; 3], d: V3, v: V3, z_floor_tol: f64, z_floor_exact: f64, a: f64, b_s: f64, acc: f64, depth: u32) -> Option<f64> {
    let clamp = |bx, floor| if d[2] < 0.0 { raise_floor(bx, floor) } else { bx };
    let sub_e = clamp(shift_box(clamp(sweep_box(b_above, d, I::new(a, b_s), [0.0; 3]), z_floor_tol), v), z_floor_exact);
    let g = eval_interval_grad(f_sub, ctx, sub_e);
    let drift = dot_grad(&g, d)?;
    let ds = sub_o(I::point(b_s), I::point(a));
    let peak = add_o(I::point(acc), mul_o(ds, I::point(drift.hi.max(0.0)))).hi;
    if peak <= 0.0 {
        let end_acc = add_o(I::point(acc), mul_o(ds, I::point(drift.hi))).hi;
        return Some(end_acc.min(0.0));
    }
    if depth >= 4 {
        return None;
    }
    let m = 0.5 * (a + b_s);
    if !(a < m && m < b_s) {
        return None;
    }
    let acc_m = sliced_descent(f_sub, ctx, b_above, d, v, z_floor_tol, z_floor_exact, a, m, acc, depth + 1)?;
    sliced_descent(f_sub, ctx, b_above, d, v, z_floor_tol, z_floor_exact, m, b_s, acc_m, depth + 1)
}

#[allow(clippy::too_many_arguments)]
fn mvf_segment_sliced(f_b: &Arc<Tape>, f: &Arc<Tape>, ctx: &Ctx, b_above: [I; 3], d: V3, v: V3, bed_tol: f64, a: f64, b_s: f64, depth: u32) -> bool {
    let mut b_slice = b_above;
    if d[2] < 0.0 {
        let z_need = add_o(I::point(bed_tol), mul_o(I::point(a), I::point(-d[2]))).lo;
        if b_slice[2].hi <= z_need {
            return true;
        }
        if b_slice[2].lo < z_need {
            b_slice[2] = I::new(z_need, b_slice[2].hi);
        }
    }
    // Points with (p + s d)_z <= bed_tol are within delta of the bed.
    let z_bed_q = add_o(I::point(bed_tol), I::point(v[2])).lo;
    let map = MapP::sweep(d, a, b_s).shifted(v);
    let mut q_box = map.image(b_slice);
    if d[2] < 0.0 {
        if q_box[2].hi <= z_bed_q {
            return true;
        }
        if q_box[2].lo < z_bed_q {
            q_box[2] = I::new(z_bed_q, q_box[2].hi);
        }
    }
    if depth == 0 {
        let c: V3 = std::array::from_fn(|k| b_slice[k].mid());
        let fc = eval_point(f_b, ctx, c);
        let qe = [c[0] + b_s * d[0] + v[0], c[1] + b_s * d[1] + v[1], c[2] + b_s * d[2] + v[2]];
        if qe[2] > z_bed_q && inside(fc) && !inside(eval_point(f, ctx, qe)) {
            return false;
        }
        for pt in box_corners(b_slice) {
            let fpt = eval_point(f_b, ctx, pt);
            if inside(fpt) {
                let qpt = [pt[0] + b_s * d[0] + v[0], pt[1] + b_s * d[1] + v[1], pt[2] + b_s * d[2] + v[2]];
                if qpt[2] > z_bed_q && eval_point(f, ctx, qpt) >= 0.0 {
                    return false;
                }
            }
        }
        let end_map = MapP::sweep(d, b_s, b_s).shifted(v);
        let mut q_end = end_map.image(b_slice);
        if d[2] < 0.0 {
            if q_end[2].hi > z_bed_q {
                if q_end[2].lo < z_bed_q {
                    q_end[2] = I::new(z_bed_q, q_end[2].hi);
                }
                let g_end = signed(f, ctx, q_end);
                if !implies_inside(f_b, &g_end, ctx, b_slice, end_map, Some(z_bed_q)) {
                    return false;
                }
            }
        } else {
            let g_end = signed(f, ctx, q_end);
            if !implies_inside(f_b, &g_end, ctx, b_slice, end_map, None) {
                return false;
            }
        }
    }
    let g = signed(f, ctx, q_box);
    let ok = if d[2] < 0.0 { implies_inside(f_b, &g, ctx, b_slice, map, Some(z_bed_q)) } else { implies_inside(f_b, &g, ctx, b_slice, map, None) };
    if ok {
        return true;
    }
    if depth >= 3 {
        return false;
    }
    let m = 0.5 * (a + b_s);
    if !(a < m && m < b_s) {
        return false;
    }
    mvf_segment_sliced(f_b, f, ctx, b_above, d, v, bed_tol, a, m, depth + 1) && mvf_segment_sliced(f_b, f, ctx, b_above, d, v, bed_tol, m, b_s, depth + 1)
}

fn overhang_directions(local_shape: &Tape, f: &Tape, ctx: &Ctx, b: [I; 3], t_max: f64, h_hi: f64, bed_lo: f64) -> Vec<V3> {
    let mut dirs = Vec::with_capacity(13);
    let legal = |ux: f64, uy: f64| -> Option<V3> {
        let v = clamp_vec_norm([ux, uy, 0.0], t_max)?;
        Some([v[0], v[1], -1.0])
    };
    let mut push = |ux: f64, uy: f64| {
        if let Some(d) = legal(ux, uy)
            && !dirs.contains(&d)
        {
            dirs.push(d);
        }
    };
    let c: V3 = std::array::from_fn(|k| b[k].mid());
    let mut pts = Vec::with_capacity(9);
    pts.push(c);
    pts.extend(box_corners(b));
    let grads = eval_grads(local_shape, ctx, &pts);
    let mut push_grad = |g: [f64; 4]| {
        let n = g[1].hypot(g[2]);
        if n > 1e-15 && n.is_finite() {
            if g[3] < -1e-12 && g[3].is_finite() {
                let s_tan = (-g[3] / n).min(t_max);
                push(-s_tan * g[1] / n, -s_tan * g[2] / n);
                push(-t_max * g[1] / n, -t_max * g[2] / n);
            } else if g[3] > 1e-12 && g[3].is_finite() {
                let s_tan = (g[3] / n).min(t_max);
                push(s_tan * g[1] / n, s_tan * g[2] / n);
                push(t_max * g[1] / n, t_max * g[2] / n);
            } else {
                push(-t_max * g[1] / n, -t_max * g[2] / n);
                push(-t_max * g[2] / n, t_max * g[1] / n);
                push(t_max * g[2] / n, -t_max * g[1] / n);
            }
        }
    };
    push_grad(grads[0]);
    let below_pts = [[c[0], c[1], (c[2] - 0.5 * h_hi).max(bed_lo)], [c[0], c[1], (c[2] - h_hi).max(bed_lo)]];
    for gb in eval_grads(f, ctx, &below_pts) {
        push_grad(gb);
    }
    let mut sx = 0.0;
    let mut sy = 0.0;
    for g in &grads {
        if g[3] < -1e-12 {
            let n = g[1].hypot(g[2]);
            if n > 1e-15 && n.is_finite() {
                sx -= g[1] / n;
                sy -= g[2] / n;
            }
        }
    }
    let sn = sx.hypot(sy);
    if sn > 1e-12 && sn.is_finite() {
        push(t_max * sx / sn, t_max * sy / sn);
    }
    let q = t_max * std::f64::consts::FRAC_1_SQRT_2;
    for (ux, uy) in [(t_max, 0.0), (-t_max, 0.0), (0.0, t_max), (0.0, -t_max), (q, q), (-q, q), (-q, -q), (q, -q)] {
        push(ux, uy);
    }
    dirs
}

impl Support<'_> {
    fn prove_bridge(&self, bq: &BridgeQuery, h_hi: f64) -> Option<bool> {
        let Self { ctx, b, delta, .. } = *self;
        let [l_iv, w_iv] = bq.size_bounds(ctx, b);
        if !(l_iv.lo > 0.0 && l_iv.hi.is_finite() && w_iv.lo > 0.0 && w_iv.hi.is_finite()) {
            return None;
        }
        let l_lo = l_iv.lo;
        let w_hi = w_iv.hi;
        for (dir, dir_err) in bq.directions(ctx, b).flatten() {
            let reach = add_o(I::point(l_lo), I::point(w_hi)).hi;
            let dir_drift = mul_o(I::point(reach), I::point(dir_err)).hi;
            let delta_eff = sub_o(I::point(delta), I::point(dir_drift)).lo;
            if !(delta_eff >= 0.0) {
                continue;
            }
            if let Some(exact) = (Self { delta: delta_eff, ..*self }).prove_bridge_along(dir, l_lo, w_hi, h_hi, dir_drift == 0.0) {
                return Some(exact);
            }
        }
        None
    }
}

#[allow(clippy::too_many_arguments)]
fn locate_bearings(f: &Tape, ctx: &Ctx, c: V3, dir: V3, u_min_start: f64, u_max_start: f64, l_lo: f64, w_hi: f64, bed_lo: f64, h_hi: f64, delta: f64) -> Option<(f64, f64)> {
    let col_ok = |u: f64| -> bool {
        let px = c[0] + u * dir[0];
        let py = c[1] + u * dir[1];
        let drop = (c[2] - bed_lo).clamp(0.0, h_hi);
        for frac in [0.13, 0.37, 0.63, 0.87, 0.99] {
            let z = c[2] - drop * frac;
            if z > bed_lo && !inside(eval_point(f, ctx, [px, py, z])) {
                return false;
            }
        }
        true
    };
    let max_reach = l_lo + w_hi + 2.0 * delta;
    let max_steps = 4096usize;
    let base_step = (0.125 * w_hi).min(0.05 * max_reach).max(1e-6 * max_reach);
    let step = base_step.max(max_reach / max_steps as f64);
    let steps = (max_reach / step).ceil().min(max_steps as f64) as usize;
    let find_side = |sign: f64, start: f64| -> Option<f64> {
        let bisect_edge = |mut in_u: f64, mut out_u: f64| -> f64 {
            for _ in 0..24 {
                let m = 0.5 * (in_u + out_u);
                if col_ok(m) {
                    in_u = m;
                } else {
                    out_u = m;
                }
            }
            in_u
        };
        let edge_in = |rs: f64| {
            let prev = rs - sign * step;
            let lo = if (prev - start) * sign < 0.0 { start } else { prev };
            if col_ok(lo) { lo } else { bisect_edge(rs, lo) }
        };
        let min_w = (w_hi - 2.0 * delta).max(0.0);
        let mut run_start: Option<f64> = None;
        let mut prev_u = start;
        for i in 0..=steps {
            if crate::stop::reached() {
                return None;
            }
            let u = start + sign * (i as f64) * step;
            let past_reach = (u - start).abs() > max_reach;
            if !past_reach && col_ok(u) {
                let rs = *run_start.get_or_insert(u);
                if (u - rs).abs() >= w_hi {
                    return Some(edge_in(rs));
                }
            } else if let Some(rs) = run_start.take()
                && (prev_u - rs).abs() + 2.0 * step >= min_w
            {
                let inner = edge_in(rs);
                let outer = bisect_edge(prev_u, u);
                if (outer - inner).abs() >= min_w {
                    return Some(inner);
                }
            }
            if past_reach {
                break;
            }
            prev_u = u;
        }
        None
    };
    let mut u_minus = find_side(-1.0, u_min_start)?;
    let mut u_plus = find_side(1.0, u_max_start)?;
    let span = sub_o(I::point(u_plus), I::point(u_minus)).hi;
    if span > l_lo {
        let excess = span - l_lo;
        if excess > 2.0 * delta {
            return None;
        }
        let scale = u_plus.abs().max(u_minus.abs()).max(l_lo);
        let pull = 0.5 * excess + 4.0 * f64::EPSILON * scale;
        if pull <= delta {
            u_minus += pull;
            u_plus -= pull;
        }
    }
    (sub_o(I::point(u_plus), I::point(u_minus)).hi <= l_lo).then_some((u_minus, u_plus))
}

fn bearing_shifts(inward_dir: V3, side_inward: Option<V3>, delta: f64) -> Vec<V3> {
    let mut out = Vec::with_capacity(12);
    if !(delta > 0.0) {
        return out;
    }
    let mut push = |v: V3| {
        if let Some(c) = clamp_vec_norm(v, delta)
            && !out.contains(&c)
        {
            out.push(c);
        }
    };
    let s = side_inward.unwrap_or([0.0; 3]);
    let d5 = [0.5 * delta * inward_dir[0], 0.5 * delta * inward_dir[1], 0.0];
    let d9 = [0.9 * delta * inward_dir[0], 0.9 * delta * inward_dir[1], 0.0];
    let s3 = [0.3 * delta * s[0], 0.3 * delta * s[1], 0.0];
    for dz in [0.0, -0.75 * delta, 0.75 * delta] {
        push([d5[0], d5[1], dz]);
        push([d9[0], d9[1], dz]);
        if side_inward.is_some() {
            push([d5[0] + s3[0], d5[1] + s3[1], dz]);
            push([s3[0], s3[1], dz]);
        }
    }
    out
}

impl Support<'_> {
    fn prove_bridge_along(&self, dir: V3, l_lo: f64, w_hi: f64, h_hi: f64, exact_dir: bool) -> Option<bool> {
        let Self { f_b, f, ctx, b, bed_lo, delta } = *self;
        let c: V3 = std::array::from_fn(|k| b[k].mid());
        let mut probe = c;
        if !inside(eval_point(f_b, ctx, probe)) {
            let corners = box_corners(b);
            let vals = eval_points_vec(f_b, ctx, &corners);
            if let Some((&pt, _)) = corners.iter().zip(vals).find(|&(_, v)| inside(v)) {
                probe = pt;
            } else if let Some(v) = candidate_shifts(f_b, ctx, b, delta).into_iter().next() {
                probe = [c[0] + v[0], c[1] + v[1], c[2] + v[2]];
            }
        }

        if let Some(axis) = if dir[1] == 0.0 && dir[0].abs() == 1.0 {
            Some(0usize)
        } else if dir[0] == 0.0 && dir[1].abs() == 1.0 {
            Some(1usize)
        } else {
            None
        } {
            let sign = dir[axis];
            let u_lo = (b[axis].lo - probe[axis]) * sign;
            let u_hi = (b[axis].hi - probe[axis]) * sign;
            let (u_min, u_max) = (u_lo.min(u_hi), u_lo.max(u_hi));
            let (u_minus, u_plus) = locate_bearings(f, ctx, probe, dir, u_min, u_max, l_lo, w_hi, bed_lo, h_hi, delta)?;
            let p_minus = probe[axis] + u_minus * sign;
            let p_plus = probe[axis] + u_plus * sign;
            let (a_lo, a_hi) = if p_minus <= p_plus { (p_minus.min(b[axis].lo), p_plus.max(b[axis].hi)) } else { (p_plus.min(b[axis].lo), p_minus.max(b[axis].hi)) };
            if !(sub_o(I::point(a_hi), I::point(a_lo)).hi <= l_lo) {
                return None;
            }
            let mut along = [0.0; 3];
            along[axis] = 1.0;
            return self.bridge_row(BridgeLine { axis: Some(axis), along, side_inward: None }, b[axis], I::new(a_lo, a_hi), w_hi, h_hi, exact_dir);
        }

        let (ex, ey) = (dir[0], dir[1]);
        let u_p_iv = add_o(mul_o(b[0], I::point(ex)), mul_o(b[1], I::point(ey)));
        let probe_u = probe[0] * ex + probe[1] * ey;
        let du_lo = u_p_iv.lo - probe_u;
        let du_hi = u_p_iv.hi - probe_u;
        let (u_minus_rel, u_plus_rel) = locate_bearings(f, ctx, probe, dir, du_lo, du_hi, l_lo, w_hi, bed_lo, h_hi, delta)?;
        let mut u_minus_abs = (probe_u + u_minus_rel).min(u_p_iv.lo);
        let mut u_plus_abs = (probe_u + u_plus_rel).max(u_p_iv.hi);
        let dir_len_hi = norm(dir);
        let dir_len_lo = ink_core::interval::un(ink_core::graph::UnOp::Sqrt, add_o(mul_o(I::point(ex), I::point(ex)), mul_o(I::point(ey), I::point(ey)))).lo;
        if !(dir_len_lo > 0.0 && dir_len_hi.is_finite()) {
            return None;
        }
        let span_phys = mul_o(sub_o(I::point(u_plus_abs), I::point(u_minus_abs)), I::point(dir_len_hi)).hi;
        if span_phys > l_lo {
            let excess = span_phys - l_lo;
            if excess > 2.0 * delta {
                return None;
            }
            let scale = u_plus_abs.abs().max(u_minus_abs.abs()).max(l_lo);
            let pull = 0.5 * excess / dir_len_lo + 4.0 * f64::EPSILON * scale;
            if pull <= delta {
                u_minus_abs = (u_minus_abs + pull).min(u_p_iv.lo);
                u_plus_abs = (u_plus_abs - pull).max(u_p_iv.hi);
            }
        }
        if !(mul_o(sub_o(I::point(u_plus_abs), I::point(u_minus_abs)), I::point(dir_len_hi)).hi <= l_lo) {
            return None;
        }
        let w_step = div_o(I::point(w_hi), I::point(dir_len_lo)).hi;
        let side_inward = {
            let nx = -dir[1];
            let ny = dir[0];
            let probes = [c, [c[0], c[1], c[2] - 0.5 * delta], [c[0], c[1], c[2] + 0.5 * delta]];
            eval_grads(f_b, ctx, &probes).into_iter().find_map(|g| {
                let dot = g[1] * nx + g[2] * ny;
                if dot > 1e-12 {
                    Some([-nx, -ny, 0.0])
                } else if dot < -1e-12 {
                    Some([nx, ny, 0.0])
                } else {
                    None
                }
            })
        };
        self.bridge_row(BridgeLine { axis: None, along: dir, side_inward }, u_p_iv, I::new(u_minus_abs, u_plus_abs), w_step, h_hi, exact_dir)
    }

    fn bridge_row(&self, line: BridgeLine, start: I, roof: I, width: f64, height: f64, exact_dir: bool) -> Option<bool> {
        let delta = self.delta;
        let forward = line.along;
        let backward = [0.0 - forward[0], 0.0 - forward[1], 0.0];
        let side_shifts: Vec<V3> = line.side_inward.into_iter().filter_map(|s| clamp_vec_norm([0.5 * delta * s[0], 0.5 * delta * s[1], 0.0], delta)).collect();
        let row_exact = if let Some(r) = self.cond_within_support_flat(line.map(roof), &side_shifts, true) {
            r == 0.0
        } else {
            let dl = sub_o(I::point(start.hi), I::point(roof.lo)).hi.max(0.0);
            let dr = sub_o(I::point(roof.hi), I::point(start.lo)).hi.max(0.0);
            let left = self.prove_segment(backward, 0.0, dl, true, 0, &mut 16)?;
            let right = self.prove_segment(forward, 0.0, dr, true, 0, &mut 16)?;
            left && right
        };
        let left = I::new(sub_o(I::point(roof.lo), I::point(width)).lo, roof.lo);
        let right = I::new(roof.hi, add_o(I::point(roof.hi), I::point(width)).hi);
        let left_exact = self.bearing(line, left, backward, height, 0)?;
        let right_exact = self.bearing(line, right, forward, height, 0)?;
        Some(exact_dir && row_exact && left_exact && right_exact)
    }

    fn bearing(&self, line: BridgeLine, width: I, inward: V3, height: f64, depth: u32) -> Option<bool> {
        let map = line.map(width).with_fixed(2, I::point(0.0));
        let mut shifts = bearing_shifts(inward, line.side_inward, self.delta);
        if line.axis.is_some() && depth > 0 {
            for v in bearing_shifts(inward.map(|x| 0.0 - x), None, self.delta) {
                if !shifts.contains(&v) {
                    shifts.push(v);
                }
            }
        }
        if let Some(r) = self.cond_vertical_column(map, height, &shifts) {
            return Some(r == 0.0);
        }

        if line.axis.is_none() {
            let mut top = map.image(self.b);
            top[2] = self.b[2];
            if let Some(exact) = (Self { b: top, ..*self }).prove_segment([0.0, 0.0, -1.0], 0.0, height, false, 0, &mut 16) {
                return Some(exact);
            }
        }

        let mid = 0.5 * (width.lo + width.hi);
        if line.axis.is_some() {
            if depth >= 2 || !(width.lo < mid && mid < width.hi) {
                return None;
            }
        } else if depth >= 4 {
            return None;
        }
        let left = self.bearing(line, I::new(width.lo, mid), inward, height, depth + 1)?;
        let right = self.bearing(line, I::new(mid, width.hi), inward, height, depth + 1)?;
        Some(left && right)
    }
}

#[derive(Clone, Copy)]
struct BridgeLine {
    axis: Option<usize>,
    along: V3,
    side_inward: Option<V3>,
}

impl BridgeLine {
    fn map(self, u: I) -> MapP {
        if let Some(axis) = self.axis {
            MapP::sweep([0.0; 3], 0.0, 0.0).with_fixed(axis, u)
        } else {
            MapP { proj: Some([self.along[0], self.along[1]]), ..MapP::sweep(self.along, u.lo, u.hi) }
        }
    }
}

fn eval_points_vec(t: &Tape, ctx: &Ctx, pts: &[V3]) -> Vec<f64> {
    let mut out = Vec::new();
    eval_points(t, ctx, pts, &mut out);
    out
}

fn witness_contexts(tape: &Tape, spec_tapes: &[&Tape], ctx: &Ctx, b: [I; 3]) -> Vec<Ctx> {
    let mut out = Vec::new();
    let mid = scope::middle(ctx, ctx.t_span.is_some()).point();
    if mid.in_scope() {
        out.push(mid);
    }
    let c: V3 = std::array::from_fn(|k| b[k].mid());
    if let Some((pushed, _)) = scope::pushed(&[tape], ctx, c) {
        let p = pushed.point();
        if p.in_scope() {
            out.push(p);
        }
    }
    let mut ps = Vec::new();
    for t in spec_tapes {
        for k in scope::read_params(t, ctx) {
            if !ps.contains(&k) {
                ps.push(k);
            }
        }
    }
    if !ps.is_empty() && ps.len() <= 3 {
        let n = 1usize << ps.len();
        for mask in 0..n {
            let mut cc = ctx.clone();
            for (i, &k) in ps.iter().enumerate() {
                if let Some((lo, hi)) = ctx.p_spans.get(k) {
                    let val = if (mask >> i) & 1 == 0 { lo } else { hi };
                    cc = cc.with_param(k, (val, val));
                }
            }
            let cc = cc.into_scope().point();
            if cc.in_scope() {
                out.push(cc);
            }
        }
    }
    out
}

fn descend_to_underside(f: &Tape, ctx: &Ctx, p: V3, z_min: f64, tol: f64) -> Option<V3> {
    let mut hi = p[2];
    let mut lo = z_min.min(hi);
    if inside(eval_point(f, ctx, [p[0], p[1], lo])) {
        return Some([p[0], p[1], lo]);
    }
    for _ in 0..24 {
        let m = 0.5 * (lo + hi);
        if inside(eval_point(f, ctx, [p[0], p[1], m])) {
            hi = m;
        } else {
            lo = m;
        }
        if hi - lo <= 1e-4 * tol {
            break;
        }
    }
    inside(eval_point(f, ctx, [p[0], p[1], hi])).then_some([p[0], p[1], hi])
}

fn step_into_solid(f: &Tape, ctx: &Ctx, mut p: V3, b: [I; 3]) -> Option<V3> {
    for _ in 0..12 {
        let g = eval_grads(f, ctx, &[p])[0];
        if inside(g[0]) {
            return Some(p);
        }
        let n2 = g[1] * g[1] + g[2] * g[2] + g[3] * g[3];
        if !(n2 > 0.0 && n2.is_finite()) {
            return None;
        }
        let k = (g[0] / n2) * 1.1;
        let q = [p[0] - k * g[1], p[1] - k * g[2], p[2] - k * g[3]];
        if !(0..3).all(|i| q[i].is_finite() && b[i].contains(q[i])) {
            return None;
        }
        p = q;
    }
    inside(eval_point(f, ctx, p)).then_some(p)
}

/// q_z - bed_hi > delta and q_box + B(0, delta) proven air.
fn certify_air_far(f: &Tape, ctx: &Ctx, q_box: [I; 3], bed_hi: f64, delta: f64) -> bool {
    if !(sub_o(I::point(q_box[2].lo), I::point(bed_hi)).lo > delta) {
        return false;
    }
    let grown = grow_box(q_box, delta);
    if eval_interval(f, ctx, grown, None).none_inside() {
        return true;
    }
    let delta2_hi = mul_o(I::point(delta), I::point(delta)).hi;
    clear_ball(f, ctx, q_box, grown, delta2_hi, 0)
}

fn clear_ball(f: &Tape, ctx: &Ctx, q_box: [I; 3], sub: [I; 3], delta2_hi: f64, depth: u32) -> bool {
    if crate::stop::reached() {
        return false;
    }
    let mut d2_lo = 0.0f64;
    for k in 0..3 {
        let gap = if sub[k].lo > q_box[k].hi {
            sub_o(I::point(sub[k].lo), I::point(q_box[k].hi)).lo.max(0.0)
        } else if q_box[k].lo > sub[k].hi {
            sub_o(I::point(q_box[k].lo), I::point(sub[k].hi)).lo.max(0.0)
        } else {
            0.0
        };
        d2_lo = add_o(I::point(d2_lo), mul_o(I::point(gap), I::point(gap))).lo;
    }
    if d2_lo > delta2_hi {
        return true;
    }
    let iv = eval_interval(f, ctx, sub, None);
    if iv.none_inside() {
        return true;
    }
    if iv.all_inside() {
        let c: V3 = std::array::from_fn(|k| sub[k].mid());
        let mut cd2 = 0.0f64;
        for k in 0..3 {
            let g = if c[k] > q_box[k].hi {
                sub_o(I::point(c[k]), I::point(q_box[k].hi)).hi
            } else if q_box[k].lo > c[k] {
                sub_o(I::point(q_box[k].lo), I::point(c[k])).hi
            } else {
                0.0
            };
            cd2 = add_o(I::point(cd2), mul_o(I::point(g), I::point(g))).hi;
        }
        if cd2 <= delta2_hi {
            return false;
        }
    }
    if depth >= 5 {
        return false;
    }
    let k = (0..3).max_by(|&a, &b| (sub[a].hi - sub[a].lo).total_cmp(&(sub[b].hi - sub[b].lo))).unwrap();
    let mid = sub[k].mid();
    if !(sub[k].lo < mid && mid < sub[k].hi) {
        return false;
    }
    let (mut left, mut right) = (sub, sub);
    left[k] = I::new(sub[k].lo, mid);
    right[k] = I::new(mid, sub[k].hi);
    clear_ball(f, ctx, q_box, left, delta2_hi, depth + 1) && clear_ball(f, ctx, q_box, right, delta2_hi, depth + 1)
}

fn near_surface_depths(delta: f64, limit: f64) -> impl Iterator<Item = f64> {
    [1.15, 1.35, 1.6, 2.0, 2.5, 3.5].into_iter().map(move |m| m * delta).chain(std::iter::successors(Some(5.0 * delta), |s| Some(s * 2.0))).take_while(move |&s| s < limit)
}

fn air_depths_along(f: &Tape, ctx: &Ctx, p: V3, d: V3, s_max: f64, bed_hi: f64, delta: f64) -> Vec<f64> {
    let mut out = Vec::with_capacity(8);
    let max_above_bed = (p[2] - bed_hi - delta).min(s_max);
    if !(max_above_bed > 0.0) {
        return out;
    }
    let s_end = (p[2] - bed_hi - 1.5 * delta).min(s_max);
    if s_end > 0.0 {
        out.push(s_end);
    }
    let mut best_val = f64::NEG_INFINITY;
    let mut best_s = None;
    let mut run_start: Option<f64> = None;
    for i in 1..=32 {
        let s = max_above_bed * (i as f64 / 32.0);
        let q = [p[0] + s * d[0], p[1] + s * d[1], p[2] - s];
        let v = eval_point(f, ctx, q);
        if !inside(v) {
            run_start.get_or_insert(s);
            if v > best_val {
                best_val = v;
                best_s = Some(s);
            }
        } else if let Some(rs) = run_start.take() {
            out.push(0.5 * (rs + s - max_above_bed / 32.0));
        }
    }
    if let Some(rs) = run_start {
        out.push(0.5 * (rs + max_above_bed));
    }
    if let Some(bs) = best_s {
        out.push(bs);
    }
    for step in near_surface_depths(delta, max_above_bed) {
        let q = [p[0] + step * d[0], p[1] + step * d[1], p[2] - step];
        if !inside(eval_point(f, ctx, q)) {
            out.push(step);
        }
    }
    for k in [1, 2, 4, 8, 16] {
        let s = max_above_bed / f64::from(k);
        if s > 0.0 {
            out.push(s);
        }
    }
    out
}

fn any_ray_looks_solid(f: &Tape, ctx: &Ctx, p: V3, bed_hi: f64, slope_hi: f64, height_lo: f64, delta: f64) -> bool {
    let ray_looks_solid = |dx: f64, dy: f64| -> bool {
        let s_lim = (p[2] - bed_hi - delta).min(height_lo);
        if !(s_lim > 0.0) {
            return true;
        }
        for s in near_surface_depths(delta, s_lim) {
            if !inside(eval_point(f, ctx, [p[0] + s * dx, p[1] + s * dy, p[2] - s])) {
                return false;
            }
        }
        for i in 1..=16 {
            let s = s_lim * (i as f64 / 16.0);
            if !inside(eval_point(f, ctx, [p[0] + s * dx, p[1] + s * dy, p[2] - s])) {
                return false;
            }
        }
        true
    };
    if ray_looks_solid(0.0, 0.0) {
        return true;
    }
    if slope_hi > 0.0 {
        let g = eval_grads(f, ctx, &[p])[0];
        let gn = g[1].hypot(g[2]);
        if gn > 1e-15 && gn.is_finite() {
            let nx = -g[1] / gn;
            let ny = -g[2] / gn;
            if ray_looks_solid(slope_hi * nx, slope_hi * ny) || ray_looks_solid(0.5 * slope_hi * nx, 0.5 * slope_hi * ny) {
                return true;
            }
        }
        for i in 0..8 {
            let ang = (i as f64) * std::f64::consts::FRAC_PI_4;
            let (ux, uy) = (slope_hi * ang.cos(), slope_hi * ang.sin());
            if ray_looks_solid(ux, uy) || ray_looks_solid(0.5 * ux, 0.5 * uy) {
                return true;
            }
        }
    }
    false
}

/// Every direction of the cone ||d_xy|| <= slope_hi meets some q with dist(q, M) > delta.
fn certify_overhang_fail(f: &Tape, ctx: &Ctx, p: V3, bed_hi: f64, slope_hi: f64, height_lo: f64, delta: f64) -> bool {
    if any_ray_looks_solid(f, ctx, p, bed_hi, slope_hi, height_lo, delta) {
        return false;
    }
    let vert_depths = air_depths_along(f, ctx, p, [0.0, 0.0, -1.0], height_lo, bed_hi, delta);
    let vert_ok = vert_depths
        .iter()
        .copied()
        .any(|s| s > 0.0 && s <= height_lo && certify_air_far(f, ctx, [I::point(p[0]), I::point(p[1]), sub_o(I::point(p[2]), I::point(s))], bed_hi, delta));
    if !vert_ok {
        return false;
    }
    for &s in &vert_depths {
        if !(s > 0.0 && s <= height_lo) {
            continue;
        }
        let r = mul_o(I::point(s), I::point(slope_hi));
        let q_box = [add_o(I::point(p[0]), mul_o(r, I::new(-1.0, 1.0))), add_o(I::point(p[1]), mul_o(r, I::new(-1.0, 1.0))), sub_o(I::point(p[2]), I::point(s))];
        if certify_air_far(f, ctx, q_box, bed_hi, delta) {
            return true;
        }
    }
    clear_cone(f, ctx, p, bed_hi, slope_hi, height_lo, delta, [-1.0; 2], [1.0; 2], 0)
}

#[allow(clippy::too_many_arguments)]
fn clear_cone(f: &Tape, ctx: &Ctx, p: V3, bed_hi: f64, slope_hi: f64, height_lo: f64, delta: f64, lo: [f64; 2], hi: [f64; 2], level: u32) -> bool {
    if crate::stop::reached() {
        return false;
    }
    let r = [0, 1].map(|i| lo[i].max(-hi[i]).max(0.0));
    if add_o(mul_o(I::point(r[0]), I::point(r[0])), mul_o(I::point(r[1]), I::point(r[1]))).lo > 1.0 {
        return true;
    }
    let mid_dir = [0.5 * (lo[0] + hi[0]) * slope_hi, 0.5 * (lo[1] + hi[1]) * slope_hi, -1.0];
    let tx = I::new(lo[0], hi[0]);
    let ty = I::new(lo[1], hi[1]);
    for s in air_depths_along(f, ctx, p, mid_dir, height_lo, bed_hi, delta) {
        if !(s > 0.0 && s <= height_lo) {
            continue;
        }
        let rad = mul_o(I::point(s), I::point(slope_hi));
        let q_box = [add_o(I::point(p[0]), mul_o(rad, tx)), add_o(I::point(p[1]), mul_o(rad, ty)), sub_o(I::point(p[2]), I::point(s))];
        if certify_air_far(f, ctx, q_box, bed_hi, delta) {
            return true;
        }
    }
    if level >= 10 {
        return false;
    }
    let k = (level as usize) % 2;
    let mid = 0.5 * (lo[k] + hi[k]);
    let (mut left, mut right) = (hi, lo);
    left[k] = mid;
    right[k] = mid;
    clear_cone(f, ctx, p, bed_hi, slope_hi, height_lo, delta, lo, left, level + 1) && clear_cone(f, ctx, p, bed_hi, slope_hi, height_lo, delta, right, hi, level + 1)
}

#[allow(clippy::too_many_arguments)]
fn certify_bridge_fail(f: &Tape, ctx: &Ctx, p: V3, bed_hi: f64, height_lo: f64, dir: V3, l_hi: f64, w_lo: f64, delta: f64) -> bool {
    let reach = add_o(I::point(l_hi), I::point(w_lo)).hi;
    let find_roof_break = |sign: f64| -> Option<f64> {
        let steps = 128usize;
        let du = reach / steps as f64;
        let mut run_start: Option<f64> = None;
        for i in 1..=steps {
            if crate::stop::reached() {
                return None;
            }
            let u = sign * (i as f64) * du;
            let q = [p[0] + u * dir[0], p[1] + u * dir[1], p[2]];
            if !inside(eval_point(f, ctx, q)) {
                run_start.get_or_insert(u);
                if (u - run_start.unwrap()).abs() >= delta || i == steps {
                    let mid = 0.5 * (run_start.unwrap() + u);
                    let qb = sweep_box(p.map(I::point), dir, I::point(mid), [0.0; 3]);
                    if certify_air_far(f, ctx, qb, bed_hi, delta) {
                        return Some(mid);
                    }
                    let qb2 = sweep_box(p.map(I::point), dir, I::point(u), [0.0; 3]);
                    if certify_air_far(f, ctx, qb2, bed_hi, delta) {
                        return Some(u);
                    }
                }
            } else if let Some(rs) = run_start.take() {
                let mid = 0.5 * (rs + u - sign * du);
                let qb = sweep_box(p.map(I::point), dir, I::point(mid), [0.0; 3]);
                if certify_air_far(f, ctx, qb, bed_hi, delta) {
                    return Some(mid);
                }
            }
        }
        None
    };
    let (left_limit, left_broken) = match find_roof_break(-1.0) {
        Some(u) => (u, true),
        None => (-reach, false),
    };
    let (right_limit, right_broken) = match find_roof_break(1.0) {
        Some(u) => (u, true),
        None => (reach, false),
    };

    if crate::stop::reached() {
        return false;
    }

    let mut maybe: Vec<(f64, f64)> = Vec::new();
    if !collect_maybe_bearings(f, ctx, p, bed_hi, height_lo, dir, delta, w_lo, left_limit, right_limit, 0, &mut maybe) || crate::stop::reached() {
        return false;
    }
    maybe.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut merged: Vec<(f64, f64)> = Vec::new();
    for (a, b) in maybe {
        if let Some(last) = merged.last_mut()
            && a <= last.1
        {
            last.1 = last.1.max(b);
        } else {
            merged.push((a, b));
        }
    }

    let mut u_minus_max: Option<f64> = None;
    let mut u_plus_min: Option<f64> = None;
    for &(a, b) in &merged {
        if a < 0.0 && (!left_broken || b > left_limit) {
            let u = b.min(0.0);
            let a_eff = if left_broken { a.max(left_limit) } else { a };
            if sub_o(I::point(u), I::point(w_lo)).hi >= a_eff {
                u_minus_max = Some(u_minus_max.map_or(u, |prev| prev.max(u)));
            }
        }
        if b > 0.0 && (!right_broken || a < right_limit) {
            let u = a.max(0.0);
            let b_eff = if right_broken { b.min(right_limit) } else { b };
            if add_o(I::point(u), I::point(w_lo)).lo <= b_eff {
                u_plus_min = Some(u_plus_min.map_or(u, |prev| prev.min(u)));
            }
        }
    }
    match (u_minus_max, u_plus_min) {
        (Some(um), Some(up)) => sub_o(I::point(up), I::point(um)).lo > l_hi,
        _ => true,
    }
}

#[allow(clippy::too_many_arguments)]
fn collect_maybe_bearings(
    f: &Tape,
    ctx: &Ctx,
    p: V3,
    bed_hi: f64,
    height_lo: f64,
    dir: V3,
    delta: f64,
    w_lo: f64,
    ua: f64,
    ub: f64,
    depth: u32,
    out: &mut Vec<(f64, f64)>,
) -> bool {
    if crate::stop::reached() {
        return false;
    }
    if ub <= ua {
        return true;
    }
    let u_iv = I::new(ua, ub);
    let p_box = p.map(I::point);
    let mut col_box = sweep_box(p_box, dir, u_iv, [0.0; 3]);
    let z_lo = sub_o(I::point(p[2]), I::point(height_lo)).lo.max(bed_hi);
    col_box[2] = I::new(z_lo, p[2].max(z_lo));
    if eval_interval(f, ctx, col_box, None).all_inside() {
        out.push((ua, ub));
        return true;
    }
    let um = 0.5 * (ua + ub);
    let qm = [p[0] + um * dir[0], p[1] + um * dir[1], p[2]];
    let mut depths = vec![0.0];
    depths.extend(air_depths_along(f, ctx, qm, [0.0, 0.0, -1.0], height_lo, bed_hi, delta));
    for s in depths {
        if crate::stop::reached() {
            return false;
        }
        if !(s >= 0.0 && s <= height_lo) {
            continue;
        }
        let qb = sweep_box(p_box, dir, u_iv, [0.0, 0.0, -s]);
        if certify_air_far(f, ctx, qb, bed_hi, delta) {
            return true;
        }
    }
    if depth >= 12 || (ub - ua) <= (0.25 * w_lo).min(0.25 * delta) {
        out.push((ua, ub));
        return true;
    }
    collect_maybe_bearings(f, ctx, p, bed_hi, height_lo, dir, delta, w_lo, ua, um, depth + 1, out)
        && collect_maybe_bearings(f, ctx, p, bed_hi, height_lo, dir, delta, w_lo, um, ub, depth + 1, out)
}

#[cfg(test)]
mod tests {
    use super::super::empty::BOXES;
    use super::*;
    use ink_core::graph::{BinOp, Graph, UnOp, Var};

    fn box_node(g: &mut Graph, cx: f64, cy: f64, cz: f64, sx: f64, sy: f64, sz: f64) -> u32 {
        let (x, y, z) = (g.var(Var::X), g.var(Var::Y), g.var(Var::Z));
        let axis = |g: &mut Graph, v: u32, c: f64, h: f64| {
            let c = g.constant(c);
            let h = g.constant(h);
            let d = g.sub(v, c);
            let a = g.un(UnOp::Abs, d);
            g.sub(a, h)
        };
        let dx = axis(g, x, cx, 0.5 * sx);
        let dy = axis(g, y, cy, 0.5 * sy);
        let dz = axis(g, z, cz, 0.5 * sz);
        let m = g.max(dx, dy);
        g.max(m, dz)
    }

    fn const_tape(v: f64) -> Arc<Tape> {
        let mut g = Graph::new();
        let n = g.constant(v);
        Arc::new(Tape::new(&g, n))
    }

    #[test]
    fn flush_and_sub_ulp_gap_bridge_holds_while_physical_gap_fails() {
        let ctx = Ctx::new(0.0, vec![]);
        let make = |roof_cz: f64| {
            let mut g = Graph::new();
            let w1 = box_node(&mut g, -5.0, 0.0, 2.5, 2.0, 12.0, 5.0);
            let w2 = box_node(&mut g, 5.0, 0.0, 2.5, 2.0, 12.0, 5.0);
            let roof = box_node(&mut g, 0.0, 0.0, roof_cz, 12.0, 12.0, 0.8);
            let w = g.min(w1, w2);
            let part = g.min(w, roof);
            PrintSpec {
                shape: Arc::new(Tape::new(&g, part)),
                region: None,
                exclude: None,
                bed: const_tape(0.0),
                slope: const_tape(1.0),
                height: const_tape(1.0),
                bridge: Some(BridgeQuery { dirs: vec![[const_tape(1.0), const_tape(0.0)]], span: const_tape(10.0), step: const_tape(0.8), fail_on_unbridged: true }),
            }
        };
        let p_flush = prove_print(&make(5.4), &ctx, [-7.0, -7.0, -1.0], [7.0, 7.0, 7.0], None, 0.05, 32768);
        assert_eq!(p_flush.verdict, Verdict::Proven);
        let p_nano = prove_print(&make(5.4), &ctx, [-7.0, -7.0, -1.0], [7.0, 7.0, 7.0], None, 1e-5, 32768);
        assert_eq!(p_nano.verdict, Verdict::Proven);

        let p_gap = prove_print(&make(5.55), &ctx, [-7.0, -7.0, -1.0], [7.0, 7.0, 7.0], None, 0.05, 32768);
        assert!(matches!(p_gap.verdict, Verdict::Disproven { .. }), "{p_gap:?}");
    }

    #[test]
    fn tolerance_never_lies_across_gap_threshold() {
        let ctx = Ctx::new(0.0, vec![]);
        let run = |gap: f64, tol: f64| {
            let mut g = Graph::new();
            let lo = box_node(&mut g, 0.0, 0.0, 1.0, 10.0, 10.0, 2.0);
            let hi = box_node(&mut g, 0.0, 0.0, 2.5 + gap, 10.0, 10.0, 1.0);
            let part = g.min(lo, hi);
            let spec = PrintSpec {
                shape: Arc::new(Tape::new(&g, part)),
                region: None,
                exclude: None,
                bed: const_tape(0.0),
                slope: const_tape(1.0),
                height: const_tape(1.0),
                bridge: None,
            };
            prove_print(&spec, &ctx, [-6.0, -6.0, -1.0], [6.0, 6.0, 5.0], None, tol, BOXES).verdict
        };
        assert!(matches!(run(0.02, 0.05), Verdict::Proven));
        assert!(matches!(run(0.15, 0.05), Verdict::Disproven { .. }));
        assert!(matches!(run(0.002, 0.0005), Verdict::Disproven { .. }));
        assert!(matches!(run(1e-12, 0.0005), Verdict::Proven));
    }

    #[test]
    fn cone_at_45_holds_and_46_fails_at_tight_tolerance() {
        let ctx = Ctx::new(0.0, vec![]);
        let run = |k: f64, tol: f64| {
            let mut g = Graph::new();
            let (x, y, z) = (g.var(Var::X), g.var(Var::Y), g.var(Var::Z));
            let (x2, y2) = (g.un(UnOp::Square, x), g.un(UnOp::Square, y));
            let s = g.add(x2, y2);
            let r = g.un(UnOp::Sqrt, s);
            let four = g.constant(4.0);
            let kc = g.constant(k);
            let kz = g.bin(BinOp::Mul, kc, z);
            let rad = g.add(four, kz);
            let cone = g.sub(r, rad);
            let z0 = g.neg(z);
            let six = g.constant(6.0);
            let z6 = g.sub(z, six);
            let slab = g.max(z0, z6);
            let part = g.max(cone, slab);
            let spec = PrintSpec {
                shape: Arc::new(Tape::new(&g, part)),
                region: None,
                exclude: None,
                bed: const_tape(0.0),
                slope: const_tape(1.0),
                height: const_tape(1.0),
                bridge: None,
            };
            prove_print(&spec, &ctx, [-12.0, -12.0, -1.0], [12.0, 12.0, 7.0], None, tol, BOXES).verdict
        };
        assert_eq!(run(1.0, 0.05), Verdict::Proven);
        let k46 = 46f64.to_radians().tan();
        assert!(matches!(run(k46, 0.01), Verdict::Disproven { .. }));
    }

    #[test]
    fn rotated_flush_bridge_holds_and_round_hole_fails_along_axis() {
        let ctx = Ctx::new(0.0, vec![]);
        let ang = 30f64.to_radians();
        let (ca, sa) = (ang.cos(), ang.sin());
        let mut g = Graph::new();
        let (x, y, z) = (g.var(Var::X), g.var(Var::Y), g.var(Var::Z));
        let (c_n, s_n) = (g.constant(ca), g.constant(sa));
        let xca = g.bin(BinOp::Mul, x, c_n);
        let ysa = g.bin(BinOp::Mul, y, s_n);
        let u = g.add(xca, ysa);
        let xsa = g.bin(BinOp::Mul, x, s_n);
        let yca = g.bin(BinOp::Mul, y, c_n);
        let v = g.sub(yca, xsa);
        let rot_box = |g: &mut Graph, cu: f64, cv: f64, cz: f64, su: f64, sv: f64, sz: f64| {
            let axis = |g: &mut Graph, var: u32, center: f64, half: f64| {
                let c = g.constant(center);
                let h = g.constant(half);
                let d = g.sub(var, c);
                let a = g.un(UnOp::Abs, d);
                g.sub(a, h)
            };
            let du = axis(g, u, cu, 0.5 * su);
            let dv = axis(g, v, cv, 0.5 * sv);
            let dz = axis(g, z, cz, 0.5 * sz);
            let m = g.max(du, dv);
            g.max(m, dz)
        };
        let w1 = rot_box(&mut g, -5.0, 0.0, 2.5, 2.0, 12.0, 5.0);
        let w2 = rot_box(&mut g, 5.0, 0.0, 2.5, 2.0, 12.0, 5.0);
        let roof = rot_box(&mut g, 0.0, 0.0, 5.4, 12.0, 12.0, 0.8);
        let w = g.min(w1, w2);
        let part = g.min(w, roof);
        let spec = PrintSpec {
            shape: Arc::new(Tape::new(&g, part)),
            region: None,
            exclude: None,
            bed: const_tape(0.0),
            slope: const_tape(1.0),
            height: const_tape(1.0),
            bridge: Some(BridgeQuery { dirs: vec![[const_tape(ca), const_tape(sa)]], span: const_tape(10.0), step: const_tape(0.8), fail_on_unbridged: true }),
        };
        let r_rot = prove_print(&spec, &ctx, [-10.0, -10.0, -1.0], [10.0, 10.0, 7.0], None, 0.05, 32768);
        assert_eq!(r_rot.verdict, Verdict::Proven);

        let mut g2 = Graph::new();
        let blk = box_node(&mut g2, 0.0, 0.0, 5.0, 14.0, 10.0, 10.0);
        let (x2, z2) = (g2.var(Var::X), g2.var(Var::Z));
        let five = g2.constant(5.0);
        let dz = g2.sub(z2, five);
        let xx = g2.un(UnOp::Square, x2);
        let zz = g2.un(UnOp::Square, dz);
        let s2 = g2.add(xx, zz);
        let rad = g2.un(UnOp::Sqrt, s2);
        let r_hole = g2.constant(1.5);
        let cyl = g2.sub(rad, r_hole);
        let neg_cyl = g2.neg(cyl);
        let part2 = g2.max(blk, neg_cyl);
        let spec2 = PrintSpec {
            shape: Arc::new(Tape::new(&g2, part2)),
            region: None,
            exclude: None,
            bed: const_tape(0.0),
            slope: const_tape(1.0),
            height: const_tape(1.0),
            bridge: Some(BridgeQuery {
                dirs: vec![[const_tape(1.0), const_tape(0.0)], [const_tape(0.0), const_tape(1.0)]],
                span: const_tape(10.0),
                step: const_tape(0.8),
                fail_on_unbridged: false,
            }),
        };
        let r_hole_res = prove_print(&spec2, &ctx, [-8.0, -6.0, -1.0], [8.0, 6.0, 11.0], None, 0.05, BOXES);
        assert!(matches!(r_hole_res.verdict, Verdict::Unknown { .. }));
        let mut spec2_fail = spec2;
        spec2_fail.bridge.as_mut().unwrap().fail_on_unbridged = true;
        let r_hole_fail = prove_print(&spec2_fail, &ctx, [-8.0, -6.0, -1.0], [8.0, 6.0, 11.0], None, 0.05, BOXES);
        assert!(matches!(r_hole_fail.verdict, Verdict::Disproven { .. }));
    }

    #[test]
    fn clamped_endpoint_overhang_never_falsely_holds() {
        let ctx = Ctx::new(0.0, vec![]);
        let mut g = Graph::new();
        let (x, z) = (g.var(Var::X), g.var(Var::Z));
        let one = g.constant(1.0);
        let two = g.constant(2.0);
        let two_z = g.bin(BinOp::Mul, two, z);
        let one_mx = g.sub(one, x);
        let ramp = g.sub(one_mx, two_z);
        let blk = box_node(&mut g, 0.0, 0.0, 1.0, 4.0, 4.0, 2.0);
        let part = g.max(blk, ramp);
        let spec =
            PrintSpec { shape: Arc::new(Tape::new(&g, part)), region: None, exclude: None, bed: const_tape(0.0), slope: const_tape(1.0), height: const_tape(1.5), bridge: None };
        let proof = prove_print(&spec, &ctx, [-3.0, -3.0, -1.0], [3.0, 3.0, 3.0], None, 1.0 / 16.0, BOXES);
        assert!(matches!(proof.verdict, Verdict::Disproven { .. }), "{proof:?}");

        let mut g2 = Graph::new();
        let (x2, z2) = (g2.var(Var::X), g2.var(Var::Z));
        let ax = g2.un(UnOp::Abs, x2);
        let k = g2.constant(0.18);
        let kax = g2.bin(BinOp::Mul, k, ax);
        let apex = g2.constant(1.2);
        let roof_z = g2.sub(apex, kax);
        let under = g2.sub(roof_z, z2);
        let top = g2.sub(z2, apex);
        let tent_z = g2.max(under, top);
        let outer = box_node(&mut g2, 0.0, 0.0, 0.75, 10.0, 4.0, 1.5);
        let tent = g2.max(outer, tent_z);
        let spec2 =
            PrintSpec { shape: Arc::new(Tape::new(&g2, tent)), region: None, exclude: None, bed: const_tape(0.0), slope: const_tape(1.0), height: const_tape(1.0), bridge: None };
        let p2 = prove_print(&spec2, &ctx, [-6.0, -3.0, -1.0], [6.0, 3.0, 3.0], None, 0.05, BOXES);
        assert!(matches!(p2.verdict, Verdict::Disproven { .. }), "{p2:?}");

        let mut g3 = Graph::new();
        let (x3, z3) = (g3.var(Var::X), g3.var(Var::Z));
        let half = g3.constant(0.5);
        let roof_cut = g3.sub(z3, half);
        let off = g3.constant(0.5 + 0.5 * 0.18);
        let xpz = g3.add(x3, z3);
        let zmx = g3.sub(z3, x3);
        let side_r = g3.sub(xpz, off);
        let side_l = g3.sub(zmx, off);
        let tent_sides = g3.max(side_r, side_l);
        let tent_cav = g3.max(roof_cut, tent_sides);
        let neg_tent_cav = g3.neg(tent_cav);
        let stock = box_node(&mut g3, 0.0, 0.0, 1.5, 10.0, 10.0, 3.0);
        let part3 = g3.max(stock, neg_tent_cav);
        let spec3 =
            PrintSpec { shape: Arc::new(Tape::new(&g3, part3)), region: None, exclude: None, bed: const_tape(0.0), slope: const_tape(1.0), height: const_tape(1.0), bridge: None };
        let p3 = prove_print(&spec3, &ctx, [-6.0, -6.0, -1.0], [6.0, 6.0, 4.0], None, 0.05, BOXES);
        assert!(!matches!(p3.verdict, Verdict::Proven), "tent-018 cavity must never hold: {p3:?}");
    }

    #[test]
    fn stopped_includes_timed_out_witness_hunt() {
        let mk = |ended, hunt| PrintProof { verdict: Verdict::Unknown { cells: 1, volume: 1.0, ended, cell: None, attained: None, hunt }, tol: 0.05, res: 0.05, exact: false };
        assert!(mk(Ended::Stopped, None).stopped());
        assert!(mk(Ended::Finest, Some(search::Hunt { cells: 10, stopped: search::HuntEnd::Time })).stopped());
        assert!(!mk(Ended::Finest, Some(search::Hunt { cells: 10, stopped: search::HuntEnd::Cap })).stopped());
        assert!(!mk(Ended::Limit, None).stopped());
    }

    #[test]
    fn spatially_varying_height_refines_before_rejecting() {
        let ctx = Ctx::new(0.0, vec![]);
        let mut g = Graph::new();
        let blk = box_node(&mut g, 0.0, 0.0, 1.0, 10.0, 10.0, 2.0);
        let one = g.constant(1.0);
        let z = g.var(Var::Z);
        let h_expr = g.add(one, z);
        let spec = PrintSpec {
            shape: Arc::new(Tape::new(&g, blk)),
            region: None,
            exclude: None,
            bed: const_tape(0.0),
            slope: const_tape(1.0),
            height: Arc::new(Tape::new(&g, h_expr)),
            bridge: None,
        };
        let proof = prove_print(&spec, &ctx, [-500.0; 3], [500.0; 3], None, 0.05, BOXES);
        assert_eq!(proof.verdict, Verdict::Proven, "{proof:?}");
    }

    #[test]
    fn unit_dir_bounds_handles_extreme_scales() {
        for s in [1e200, 1e-200, 1e300, 1e-300, 1e-315] {
            let (dir, err) = unit_dir_bounds(I::point(s), I::point(s)).expect("extreme diagonal normalizes");
            assert!((dir[0] - std::f64::consts::FRAC_1_SQRT_2).abs() < 1e-12, "{s}: {dir:?}");
            assert!((dir[1] - std::f64::consts::FRAC_1_SQRT_2).abs() < 1e-12, "{s}: {dir:?}");
            assert!(err < 1e-12, "{s}: err={err}");
        }
        assert!(unit_dir_bounds(I::new(-1.0, 1.0), I::new(-1.0, 1.0)).is_none());
    }

    #[test]
    fn metre_scale_bridge_holds() {
        let ctx = Ctx::new(0.0, vec![]);
        let mut g = Graph::new();
        let outer = box_node(&mut g, 0.0, 0.0, 150.0, 1000.0, 400.0, 300.0);
        let hole = box_node(&mut g, 0.0, 0.0, 100.0, 600.0, 500.0, 200.0);
        let nhole = g.neg(hole);
        let part = g.max(outer, nhole);
        let spec = PrintSpec {
            shape: Arc::new(Tape::new(&g, part)),
            region: None,
            exclude: None,
            bed: const_tape(0.0),
            slope: const_tape(1.0),
            height: const_tape(50.0),
            bridge: Some(BridgeQuery { dirs: vec![[const_tape(1e200), const_tape(0.0)]], span: const_tape(600.0), step: const_tape(200.0), fail_on_unbridged: true }),
        };
        let proof = prove_print(&spec, &ctx, [-600.0, -300.0, -10.0], [600.0, 300.0, 350.0], None, 0.5, BOXES);
        assert_eq!(proof.verdict, Verdict::Proven, "{proof:?}");
    }

    #[test]
    fn on_bed_block_holds_outright_while_gapped_uses_tolerance() {
        let ctx = Ctx::new(0.0, vec![]);
        let mut g = Graph::new();
        let blk = box_node(&mut g, 0.0, 0.0, 1.0, 12.0, 12.0, 2.0);
        let spec =
            PrintSpec { shape: Arc::new(Tape::new(&g, blk)), region: None, exclude: None, bed: const_tape(0.0), slope: const_tape(1.0), height: const_tape(1.0), bridge: None };
        let p_exact = prove_print(&spec, &ctx, [-8.0, -8.0, -1.0], [8.0, 8.0, 4.0], None, 0.05, BOXES);
        assert_eq!(p_exact.verdict, Verdict::Proven);
        assert!(p_exact.exact, "plain block resting cleanly on bed must hold outright: {p_exact:?}");

        let mut g2 = Graph::new();
        let lifted = box_node(&mut g2, 0.0, 0.0, 1.02, 12.0, 12.0, 2.0);
        let spec2 =
            PrintSpec { shape: Arc::new(Tape::new(&g2, lifted)), region: None, exclude: None, bed: const_tape(0.0), slope: const_tape(1.0), height: const_tape(1.0), bridge: None };
        let p_tol = prove_print(&spec2, &ctx, [-8.0, -8.0, -1.0], [8.0, 8.0, 4.0], None, 0.05, BOXES);
        assert_eq!(p_tol.verdict, Verdict::Proven);
        assert!(!p_tol.exact, "block lifted 0.02 mm off bed must hold to accuracy, not outright: {p_tol:?}");
    }
}
