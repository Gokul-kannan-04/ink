use super::*;

pub(super) fn point_status(c: Comparison, x: f64) -> Status {
    let p = I::point(x);
    if c.holds_on(p) {
        Status::Holds
    } else if c.fails_on(p) || x.is_nan() {
        Status::Fails
    } else {
        Status::Unknown
    }
}

pub(crate) fn subset_field(g: &mut ink_core::graph::Graph, a: u32, b: u32) -> u32 {
    let nb = g.neg(b);
    g.max(a, nb)
}

pub(crate) fn subset_reach(a: u32, _b: u32) -> u32 {
    a
}

pub(super) fn shallow(v: &mut ModelView, f: u32, tol: f64, res: Option<f64>) -> Check {
    shallow_except(v, f, None, tol, res)
}

const PROBE_BOXES: usize = 1 << 14;

const PRIMES: [usize; 16] = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53];

/// Radical inverse of `index` in `base`: the Halton sequence point in (0, 1).
fn halton(index: usize, base: usize) -> f64 {
    let mut f = 1.0;
    let mut r = 0.0;
    let mut i = index;
    while i > 0 {
        f /= base as f64;
        r += f * (i % base) as f64;
        i /= base;
    }
    r
}

pub(super) fn shallow_except(v: &mut ModelView, f: u32, except: Option<(u32, u32)>, tol: f64, res: Option<f64>) -> Check {
    let ranged: Vec<(u32, (f64, f64))> =
        if v.motion.is_none() && v.ctx.t_span.is_none() { v.ranged_reads(&[f]).into_iter().filter(|&(k, (lo, hi))| lo < hi && !v.is_t_param(k)).collect() } else { Vec::new() };
    let (p, whole, tape) = if ranged.is_empty() {
        v.prove_except(f, except, res, tol)
    } else {
        let mut probe_opts = v.proof_options(res, tol);
        probe_opts.boxes = probe_opts.boxes.min(PROBE_BOXES);
        let remaining: Vec<(usize, (f64, f64))> = v.ctx.p_spans.iter().filter(|s| !s.derived && !ranged.iter().any(|&(k, _)| k == s.k)).map(|s| (s.k as usize, s.span)).collect();
        let saved_params = v.ctx.params.clone();
        let nominal_val = |k: u32, (lo, hi): (f64, f64)| {
            let val = saved_params.get(k as usize).copied().unwrap_or(f64::NAN);
            if (lo..=hi).contains(&val) { val } else { ink_core::eval::span_mid((lo, hi)) }
        };
        let found = v.at_point(v.ctx.clone(), |v| {
            for &(k, span) in &ranged {
                v.ctx.params[k as usize] = nominal_val(k, span);
            }
            if v.set_param_spans(&remaining).is_err() {
                return None;
            }
            let mut probe = v.prove_except_with(f, except, &probe_opts);
            {
                let accepted = match &mut probe.0.verdict {
                    ink_kernel::query::Verdict::Disproven { value, params, .. } if *value < -tol => {
                        params.retain(|(k, _)| !ranged.iter().any(|&(rk, _)| rk == *k));
                        for &(rk, _) in &ranged {
                            params.push((rk, v.ctx.params[rk as usize]));
                        }
                        true
                    }
                    _ => false,
                };
                if accepted {
                    return Some(probe);
                }
            }
            for &(k, (plo, phi)) in &ranged {
                let nom = nominal_val(k, (plo, phi));
                for end in [plo, phi] {
                    if end == nom {
                        continue;
                    }
                    v.ctx.params[k as usize] = end;
                    if v.set_param_spans(&remaining).is_err() {
                        continue;
                    }
                    let mut probe = v.prove_except_with(f, except, &probe_opts);
                    {
                        let accepted = match &mut probe.0.verdict {
                            ink_kernel::query::Verdict::Disproven { value, params, .. } if *value < -tol => {
                                params.retain(|(k, _)| !ranged.iter().any(|&(rk, _)| rk == *k));
                                for &(rk, _) in &ranged {
                                    params.push((rk, v.ctx.params[rk as usize]));
                                }
                                true
                            }
                            _ => false,
                        };
                        if accepted {
                            return Some(probe);
                        }
                    }
                }
                v.ctx.params[k as usize] = nom;
            }
            for i in 1..=8usize {
                for (d, &(k, (plo, phi))) in ranged.iter().enumerate() {
                    let u = halton(i, PRIMES[d % PRIMES.len()]);
                    v.ctx.params[k as usize] = plo + u * (phi - plo);
                }
                if v.set_param_spans(&remaining).is_err() {
                    continue;
                }
                let mut probe = v.prove_except_with(f, except, &probe_opts);
                {
                    let accepted = match &mut probe.0.verdict {
                        ink_kernel::query::Verdict::Disproven { value, params, .. } if *value < -tol => {
                            params.retain(|(k, _)| !ranged.iter().any(|&(rk, _)| rk == *k));
                            for &(rk, _) in &ranged {
                                params.push((rk, v.ctx.params[rk as usize]));
                            }
                            true
                        }
                        _ => false,
                    };
                    if accepted {
                        return Some(probe);
                    }
                }
            }
            None
        });
        found.unwrap_or_else(|| v.prove_except(f, except, res, tol))
    };
    let points = if p.exact { Vec::new() } else { Held::scoped(&p, &tape, &v.ctx) };
    let held = Some(Held::confirmed_at(p.exact, points, &tape, &v.ctx));
    Check { held, ..emptied(p, whole) }
}

pub(super) fn check_print(v: &mut ModelView, p: &crate::PrintRegion, res: Option<f64>, tol: f64) -> Check {
    if !(tol > 0.0 && tol.is_finite()) {
        return checked(Status::Unknown, Evidence::NotCovered("printability checking requires a finite positive accuracy".into()));
    }
    let shape_id = match p.region {
        Some(r) => v.doc.g.max(p.shape, r),
        None => p.shape,
    };
    let reach = v.reach(shape_id);
    if reach.stopped || ink_kernel::stop::reached() {
        return checked(Status::Unknown, Evidence::Stopped);
    }
    let whole = reach.whole;
    let tape = |id| Arc::new(Tape::new(&v.doc.g, id));
    let spec = ink_kernel::query::PrintSpec {
        shape: tape(p.shape),
        region: p.region.map(tape),
        exclude: p.exclude.map(tape),
        bed: tape(p.bed),
        slope: tape(p.slope),
        height: tape(p.height),
        bridge: p.bridge.as_ref().map(|b| ink_kernel::query::BridgeQuery {
            dirs: b.dirs.iter().map(|[x, y]| [tape(*x), tape(*y)]).collect(),
            span: tape(b.span),
            step: tape(b.step),
            fail_on_unbridged: b.fail_on_unbridged,
        }),
    };
    let root_box = std::array::from_fn(|k| I::new(reach.lo[k].min(reach.hi[k]), reach.lo[k].max(reach.hi[k])));
    let h_iv = ink_core::eval::eval_interval(&spec.height, &v.ctx.into_scope(), root_box, None);
    if h_iv.lo.is_nan() || h_iv.hi.is_nan() || h_iv.hi <= 0.0 || h_iv.lo == f64::INFINITY {
        return checked(Status::Unknown, Evidence::NotCovered("printability lookdown height h must be finite and positive".into()));
    }
    if h_iv.hi <= tol {
        return checked(
            Status::Unknown,
            Evidence::NotCovered(format!("printability lookdown height h ({}) must exceed accuracy ({tol}); use a smaller (accuracy ...) or larger h", h_iv.hi)),
        );
    }
    let proof = ink_kernel::query::prove_print(&spec, &v.ctx, reach.lo, reach.hi, res, tol, ink_kernel::query::BOXES);
    let status = Status::of(proof.status());
    let held = (status == Status::Holds && whole).then_some(if proof.exact { Held::Outright } else { Held::ToAccuracy { near: None } });
    let note = if status == Status::Unknown && p.bridge.as_ref().is_some_and(|b| !b.fail_on_unbridged) {
        Some(
            "a ceiling may lack support: no row along x or y was shown to bridge it, but a bridge may run another way. (unbridged-along part z0 a h l w dx dy) checks along the direction its bridges run",
        )
    } else {
        None
    };
    Check { held, note, ..in_window(status, whole, Evidence::Print(proof)) }
}

pub(crate) fn emptied(p: Proof, whole: bool) -> Check {
    in_window(Status::of(p.status()), whole, Evidence::Empty(p))
}

pub(crate) const NOT_TOUCHING: &str = "they come no nearer each other than the accuracy: not touching";

pub(super) fn touches(v: &mut ModelView, a: u32, b: u32, tol: f64, res: Option<f64>) -> Check {
    let f = v.doc.g.max(a, b);
    let over = shallow(v, f, tol, res);
    let overlap = Box::new(over.evidence.clone());
    if over.status != Status::Holds {
        return Check { evidence: Evidence::Touches { overlap, gap: Box::new(Evidence::Unexamined) }, ..over };
    }
    let gap = contact(v, a, b, tol, res);
    let mut c = Check { note: gap.note, ..checked(gap.status, Evidence::Touches { overlap, gap: Box::new(gap.evidence) }) };
    if c.status == Status::Fails {
        c.note = Some(NOT_TOUCHING);
    }
    if gap.unbounded {
        (c.unbounded, c.in_window) = (true, gap.in_window);
    }
    c
}

pub(crate) fn contact(v: &mut ModelView, a: u32, b: u32, d: f64, res: Option<f64>) -> Check {
    let finest = if d > 0.0 { 0.5 * d } else { v.finest() };
    let mut c = clearance(v, a, b, d, res, finest);
    c.status = match c.status {
        Status::Fails => Status::Holds,
        Status::Holds => Status::Fails,
        s => s,
    };
    if c.status == Status::Holds && !v.ranged_reads(&[a, b]).is_empty() {
        (c.status, c.note) = (Status::Unknown, Some(AT_ONE_VALUE));
    }
    c
}

pub(crate) const AT_ONE_VALUE: &str = "over ranged params, a point or pair found shows it at one value of them, not every value. Only apart at every value fails";

pub(super) fn point(v: &mut ModelView, f: u32, at: [u32; 3], inside: bool) -> Check {
    let cmp = if inside { Cmp::Lt } else { Cmp::Ge };
    let p = at.map(|n| v.doc.scalar(n, &v.ctx));
    let coords = at.map(|n| ink_core::eval::eval_interval_scope(&Tape::new(&v.doc.g, n), &v.ctx, [I::point(0.0); 3], None));
    if coords.iter().any(|c| !(c.lo.is_finite() && c.hi.is_finite())) {
        return checked(Status::Unknown, Evidence::Point { at: p, bounds: (f64::NEG_INFINITY, f64::INFINITY) });
    }
    let reads_t = |v: &ModelView, ns: &[u32]| ns.iter().any(|&n| v.doc.g.depends_on(n, |x| x == Var::T));
    let moves: Vec<(Var, u32)> = [Var::X, Var::Y, Var::Z]
        .into_iter()
        .zip(at)
        .enumerate()
        .filter_map(|(i, (axis, n))| (coords[i] != I::point(p[i]) || !v.ranged_reads(&[n]).is_empty() || reads_t(v, &[n])).then_some((axis, n)))
        .collect();
    let p = std::array::from_fn(|i| if coords[i].contains(p[i]) { p[i] } else { coords[i].mid() });
    let ranged = !v.ranged_reads(&at).is_empty() || !v.ranged_reads(&[f]).is_empty() || (v.ctx.t_span.is_some() && (reads_t(v, &at) || reads_t(v, &[f])));
    let tape = if !moves.is_empty() {
        let w = v.doc.g.subst(f, &moves);
        Tape::new(&v.doc.g, w)
    } else {
        Tape::new(&v.doc.g, f)
    };
    let iv = ink_core::eval::eval_interval_scope(&tape, &v.ctx, p.map(I::point), None);
    let evidence = Evidence::Point { at: p, bounds: (iv.lo, iv.hi) };
    if !ranged && iv == I::point(0.0) {
        return match ink_core::sign::at(&tape, &v.ctx, p, 0.0) {
            Some(i) => checked(if i == inside { Status::Holds } else { Status::Fails }, evidence),
            None => checked(Status::Unknown, evidence),
        };
    }
    let c = Comparison::exact(cmp, 0.0);
    if c.holds_on(iv) {
        return checked(Status::Holds, evidence);
    }
    if !ranged {
        return checked(if c.fails_on(iv) { Status::Fails } else { Status::Unknown }, evidence);
    }
    let result = ranged::value_span(&tape, &v.ctx, p, c, &v.proof_options(None, 0.0));
    checked(Status::of(result.status), Evidence::ValueSpan(result))
}

pub(super) fn all_of(each: impl Iterator<Item = Status>) -> Status {
    each.fold(Status::Holds, |all, s| match (all, s) {
        (Status::Fails, _) | (_, Status::Fails) => Status::Fails,
        (Status::Holds, Status::Holds) => Status::Holds,
        _ => Status::Unknown,
    })
}

pub(super) fn clearance(v: &mut ModelView, pa: u32, pb: u32, d: f64, res: Option<f64>, finest: f64) -> Check {
    if v.reach(pa).stopped || v.reach(pb).stopped {
        return checked(Status::Unknown, Evidence::Stopped);
    }
    if [pa, pb].into_iter().any(|f| v.whole(f) && v.bounds(f).is_none()) {
        return checked(Status::Holds, Evidence::Vacuous("one of the shapes is empty"));
    }
    let finest = res.map_or(finest, |r| r.min(finest));
    let (ta, tb) = (Arc::new(Tape::new(&v.doc.g, pa)), Arc::new(Tape::new(&v.doc.g, pb)));
    let whole = v.whole(pa) || v.whole(pb);
    if !whole {
        let all = query::Way { grown: ta.clone(), covered: tb.clone(), lo: [f64::NEG_INFINITY; 3], hi: [f64::INFINITY; 3], swapped: false };
        if let (verdict @ Verdict::Proven, pair, h) = query::clearance(&[all], &v.ctx, d, finest, v.search_boxes) {
            return checked(Status::Holds, Evidence::ClearanceSearch { verdict, pair, res: h });
        }
    }
    let Some(ways) = clearance_ways(v, (pa, &ta), (pb, &tb), d) else {
        return checked(Status::Holds, Evidence::Vacuous("the shapes' boxes are farther apart than the clearance"));
    };
    if ways.is_empty() {
        return Check { unbounded: true, ..checked(Status::Unknown, Evidence::Unexamined) };
    }
    let (verdict, pair, h) = query::clearance(&ways, &v.ctx, d, finest, v.search_boxes);
    let status = match verdict {
        Verdict::Proven => Status::Holds,
        Verdict::Disproven { .. } => Status::Fails,
        Verdict::Unknown { .. } => Status::Unknown,
    };
    let mut c = checked(status, Evidence::ClearanceSearch { verdict, pair, res: h });
    if !whole && status != Status::Fails {
        if status == Status::Holds {
            (c.status, c.in_window) = (Status::Unknown, Some(Status::Holds));
        }
        c.unbounded = true;
    }
    c
}

fn clearance_ways(v: &mut ModelView, (pa, ta): (u32, &Arc<Tape>), (pb, tb): (u32, &Arc<Tape>), d: f64) -> Option<Vec<query::Way>> {
    let whole = v.whole(pa) || v.whole(pb);
    let mut ways = Vec::new();
    for (cov, grown, swapped) in [(pb, pa, false), (pa, pb, true)] {
        if !(v.whole(cov) || !whole && !swapped) {
            continue;
        }
        let Some((mut lo, mut hi, _)) = v.bounds(cov) else { continue };
        if v.whole(grown) {
            let (glo, ghi, _) = v.bounds(grown).expect("not proven empty");
            for k in 0..3 {
                lo[k] = lo[k].max((glo[k] - d).next_down());
                hi[k] = hi[k].min((ghi[k] + d).next_up());
            }
        }
        if (0..3).any(|k| lo[k] > hi[k]) {
            return None;
        }
        let grown = if swapped { tb.clone() } else { ta.clone() };
        ways.push(query::Way { grown, covered: v.clipped(cov), lo, hi, swapped });
    }
    Some(ways)
}

pub struct Distance {
    pub lower: f64,
    pub upper: Option<(f64, V3, V3)>,
    pub undecided: Option<f64>,
    pub boxes: usize,
    pub stopped: bool,
}

pub fn distance(v: &mut ModelView, fa: u32, fb: u32, opts: ClaimOptions) -> Result<Distance, InkError> {
    let (Some((alo, ahi, _)), Some((blo, bhi, _))) = (v.bounds(fa), v.bounds(fb)) else { return Err(InkError::msg("a target is empty")) };
    let far = ink_core::interval::norm(std::array::from_fn(|k| (ahi[k] - blo[k]).max(bhi[k] - alo[k]).next_up()));
    let (ta, tb) = (Arc::new(Tape::new(&v.doc.g, fa)), Arc::new(Tape::new(&v.doc.g, fb)));
    let tol = v.accuracy();
    let finest = opts.res.map_or(v.finest(), |r| r.min(v.finest())).min(if tol > 0.0 { 0.5 * tol } else { f64::INFINITY });
    let ways = clearance_ways(v, (fa, &ta), (fb, &tb), far).unwrap_or_default();
    let mut found = query::min_distance(&ways, &v.ctx, far, None, tol, finest, query::BOXES);
    if found.upper.is_none()
        && matches!(found.ended, Some(query::Ended::Finest | query::Ended::Limit))
        && let Some(seed) = query::inside_pair(&ta, &tb, &v.ctx, (alo, ahi), (blo, bhi), finest)
    {
        let ways = clearance_ways(v, (fa, &ta), (fb, &tb), seed.0).unwrap_or_default();
        let again = query::min_distance(&ways, &v.ctx, far, Some(seed), tol, finest, query::BOXES);
        found = query::MinDistance { lower: again.lower.max(found.lower), tested: found.tested + again.tested, ..again };
    }
    let proven = (v.whole(fa) || v.whole(fb)) && !v.doc.inexact(&[fa, fb], &v.certified()).any();
    let stopped = found.ended == Some(query::Ended::Stopped);
    let undecided = matches!(found.ended, Some(query::Ended::Finest | query::Ended::Limit)).then(|| found.upper.map_or(far, |u| u.0) - tol);
    Ok(Distance { lower: if proven { found.lower } else { 0.0 }, upper: found.upper, undecided, boxes: found.tested, stopped })
}

#[cfg(test)]
mod tests {
    use super::halton;

    #[test]
    fn halton_points_cover_the_unit_interval() {
        assert_eq!(halton(1, 2), 0.5);
        assert_eq!(halton(2, 2), 0.25);
        assert_eq!(halton(3, 2), 0.75);
        assert_eq!(halton(4, 2), 0.125);
        assert!((halton(1, 3) - 1.0 / 3.0).abs() < 1e-12);
        assert!((halton(2, 3) - 2.0 / 3.0).abs() < 1e-12);
        assert!((halton(3, 3) - 1.0 / 9.0).abs() < 1e-12);
    }
}
