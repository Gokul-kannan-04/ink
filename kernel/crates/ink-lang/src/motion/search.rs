use super::*;

pub(crate) enum Ranged {
    Decided(Check),
    Left(String, Option<Check>),
    Wait(Search, bool, Vec<(u32, (f64, f64))>, WitnessScope, f64),
}

pub(crate) enum WitnessScope {
    Moment { world: Option<Frame>, periodic: bool },
    Drive(Box<DriveWitness>),
}

pub(super) fn decided(c: Check, k: u32, span: (f64, f64), own: bool) -> Ranged {
    match c.status {
        Status::Unknown => Ranged::Left(
            match own {
                true => "with t ranged over the span the search was not decided within half the call's time left".into(),
                false => "with t ranged over the span the search left it undecided".into(),
            },
            Some(c),
        ),
        status => {
            let t = witness_t(&c.evidence, k);
            let m = Motion { t, ..Motion::none(if status == Status::Holds { ink_kernel::ranged::Status::Proven } else { ink_kernel::ranged::Status::Disproven }, span) };
            Ranged::Decided(Check { motion: Some(Stepped { ranged: true, ..Stepped::of(m, true, None) }), ..c })
        }
    }
}

pub(crate) fn ranged(v: &mut ModelView, claim: &Claim, bound: Option<u32>, span: (f64, f64), opts: ClaimOptions, proven: Option<ProvenBox>) -> Result<Ranged, InkError> {
    let whole = ranged_whole(v, claim, bound, span, opts, proven)?;
    if matches!(whole, Ranged::Decided(_)) || !opts.in_pieces {
        return Ok(whole);
    }
    let Some(parts) = repeating_parts(v, claim) else { return Ok(whole) };
    let mut held: Option<Check> = None;
    for part in &parts {
        match ranged_whole(v, part, bound, span, opts, None)? {
            Ranged::Decided(c) if c.status == Status::Holds => held = Some(c),
            _ => return Ok(whole),
        }
    }
    Ok(match held {
        Some(c) => Ranged::Decided(Check { held: c.held.map(|_| claims::Held::ToAccuracy { near: None }), note: Some(PARTS), ..c }),
        None => whole,
    })
}

const PARTS: &str = "asked of the part of a shape that repeats about its own axis (a wheel's teeth and flanges, without its bore's flat or its set screw's hole), and of what is added to it: the shape lies within them, so clear of them is clear of it";

fn repeating_parts(v: &mut ModelView, claim: &Claim) -> Option<Vec<Claim>> {
    use ink_core::symmetry::{Order, nearly_about, turn_symmetry};
    let (a, b, gap) = match *claim {
        Claim::Disjoint(a, b) => (a, b, None),
        Claim::Clearance(a, b, d) => (a, b, Some(d)),
        _ => return None,
    };
    let again = |a: u32, b: u32| match gap {
        None => Claim::Disjoint(a, b),
        Some(d) => Claim::Clearance(a, b, d),
    };
    for (side, other, first) in [(b, a, false), (a, b, true)] {
        let reached: std::collections::HashSet<u32> = v.doc.g.reachable(&[side]).into_iter().collect();
        let placed: Vec<(u32, crate::Placed)> = v.doc.placements().into_iter().filter(|(w, _)| reached.contains(w)).collect();
        let outer: Vec<(u32, crate::Placed)> = placed.iter().filter(|(w, _)| !placed.iter().any(|(o, _)| o != w && v.doc.g.reachable(&[*o]).contains(w))).copied().collect();
        let [(w, p)] = outer[..] else { continue };
        if turn_symmetry(&v.doc.g, p.shape).order != Order::Of(1) {
            continue;
        }
        let Some(near) = nearly_about(&mut v.doc.g, p.shape, 2) else { continue };
        if near.at != [0.0; 3] || near.symmetry.order == Order::Of(1) {
            continue;
        }
        let of = |v: &mut ModelView, part: u32| {
            let crate::Value::Field(world, _) = v.doc.to_world(&crate::Value::Field(part, None), &p.at) else { return side };
            v.doc.g.replace(side, &[(w, world)].into())
        };
        let mut parts = vec![of(v, near.core)];
        parts.extend(near.added.map(|p| of(v, p)));
        return Some(parts.into_iter().map(|part| if first { again(part, other) } else { again(other, part) }).collect());
    }
    None
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum FrameMode {
    Exact,
    World,
    NearRigid,
}

enum Try {
    Done(Ranged),
    Undecided(Ranged, bool, Option<([u32; 3], f64)>),
    RetryOverT,
    RetryWorld,
}

#[cfg(test)]
pub(super) fn ranged_exact_only(v: &mut ModelView, claim: &Claim, span: (f64, f64), opts: ClaimOptions) -> Result<Ranged, InkError> {
    let (mut mode, mut through) = (FrameMode::Exact, true);
    loop {
        match ranged_in(v, claim, None, span, opts, mode, through, None, None)? {
            Try::Done(r) | Try::Undecided(r, ..) => return Ok(r),
            Try::RetryOverT if through => through = false,
            Try::RetryOverT | Try::RetryWorld if mode == FrameMode::Exact => {
                mode = FrameMode::World;
                through = true;
            }
            _ => unreachable!("a world search over t needs no confirming"),
        }
    }
}

pub(super) fn ranged_near(v: &mut ModelView, claim: &Claim, bound: Option<u32>, span: (f64, f64), opts: ClaimOptions) -> Result<Ranged, InkError> {
    let mut through = true;
    loop {
        match ranged_in(v, claim, bound, span, opts, FrameMode::NearRigid, through, None, None)? {
            Try::Done(r) | Try::Undecided(r, ..) => return Ok(r),
            Try::RetryOverT if through => through = false,
            Try::RetryOverT | Try::RetryWorld => return Ok(Ranged::Left("with t ranged over the span the search left it undecided".into(), None)),
        }
    }
}

pub(super) fn ranged_whole(v: &mut ModelView, claim: &Claim, bound: Option<u32>, span: (f64, f64), opts: ClaimOptions, proven: Option<ProvenBox>) -> Result<Ranged, InkError> {
    let (mut mode, mut through) = (FrameMode::Exact, true);
    let mut tried_exact: Option<([u32; 3], f64)> = None;
    let mut exact_left: Option<Ranged> = None;
    loop {
        match ranged_in(v, claim, bound, span, opts, mode, through, tried_exact, proven)? {
            Try::Done(r) => return Ok(r),
            Try::Undecided(left, own, sig) => {
                if mode != FrameMode::NearRigid && !own && !ink_kernel::stop::reached() && !opts.in_pieces {
                    tried_exact = sig;
                    exact_left = Some(left);
                    mode = FrameMode::NearRigid;
                    through = true;
                } else {
                    return Ok(exact_left.unwrap_or(left));
                }
            }
            Try::RetryOverT if through => through = false,
            Try::RetryOverT | Try::RetryWorld if mode == FrameMode::Exact => {
                mode = FrameMode::World;
                through = true;
            }
            Try::RetryOverT | Try::RetryWorld if mode == FrameMode::NearRigid => {
                return Ok(exact_left.unwrap_or_else(|| Ranged::Left("with t ranged over the span the search left it undecided".into(), None)));
            }
            _ => unreachable!("a world search over t needs no confirming"),
        }
    }
}

// Internal search-mode dispatcher forwarding claim, frame, and retry context.
#[allow(clippy::too_many_arguments)]
fn ranged_in(
    v: &mut ModelView,
    claim: &Claim,
    bound: Option<u32>,
    span: (f64, f64),
    opts: ClaimOptions,
    mode: FrameMode,
    through: bool,
    tried_exact: Option<([u32; 3], f64)>,
    proven: Option<ProvenBox>,
) -> Result<Try, InkError> {
    let roots: Vec<u32> = v.doc.claim_roots(claim).into_iter().chain(bound).collect();
    let (scope, k) = match scope_over(v, &roots, span) {
        Ok(s) => s,
        Err(why) => return Ok(Try::Done(Ranged::Left(why, None))),
    };
    let (ctx, motion) = (std::mem::replace(&mut v.ctx, scope), v.motion.take());
    let r = scoped(v, claim, bound, span, opts, (mode, through), tried_exact, k, &roots, proven);
    (v.ctx, v.motion) = (ctx, motion);
    r
}

pub(crate) fn scope_over(v: &mut ModelView, roots: &[u32], span: (f64, f64)) -> Result<(Ctx, u32), String> {
    let k = v.t_param();
    solved_over_t(v, roots, span)?;
    let mut c = v.ctx.clone();
    c.params[k as usize] = ink_core::eval::span_mid(span);
    c.p_spans = c.p_spans.with_band(k, span);
    c.derive();
    Ok((c, k))
}

// Internal scoped search driver taking the active scope, frame mode, and claim state.
#[allow(clippy::too_many_arguments)]
fn scoped(
    v: &mut ModelView,
    claim: &Claim,
    bound: Option<u32>,
    span: (f64, f64),
    opts: ClaimOptions,
    (mode, through): (FrameMode, bool),
    tried_exact: Option<([u32; 3], f64)>,
    k: u32,
    roots: &[u32],
    proven: Option<ProvenBox>,
) -> Result<Try, InkError> {
    if mode != FrameMode::NearRigid
        && let Some(why) = sweeps_far(v, roots, span)
    {
        return Ok(Try::Undecided(Ranged::Left(why, None), false, None));
    }
    let t = v.doc.g.var(Var::Param(k));
    if opts.in_pieces && !through {
        return Ok(Try::Done(Ranged::Left("its motion shows no period to ask in pieces".into(), None)));
    }
    let tol = claims::claim_accuracy(v, claim, opts.accuracy);
    let frame = match mode {
        FrameMode::Exact => exact_moving_frame(v, claim, span, Some(tol)),
        FrameMode::World => None,
        FrameMode::NearRigid => {
            let Some(m) = moving_frame(v, claim, span, Some(tol)) else {
                return Ok(Try::RetryWorld);
            };
            if tried_exact == Some((m.1, m.2)) {
                return Ok(Try::RetryWorld);
            }
            Some(m)
        }
    };
    let frame_sig = frame.as_ref().map(|f| (f.1, f.2));
    let charge = frame.as_ref().map_or(0.0, |f| f.2);
    let tn = v.doc.g.var(Var::T);
    let drive = match through {
        true => {
            let moves = roots.iter().any(|&n| {
                let n = frame.as_ref().map_or(n, |m| v.doc.g.replace(n, &m.0));
                v.doc.g.depends_on(n, |x| x == Var::T)
            });
            moves.then(|| drive(v, roots, span, k)).flatten()
        }
        false => None,
    };
    if opts.in_pieces && drive.is_none() {
        return Ok(Try::Done(Ranged::Left("its motion shows no period to ask in pieces".into(), None)));
    }
    let by: std::collections::HashMap<u32, u32> = [(drive.as_ref().map_or(tn, |d| d.node), t)].into();
    let moments = drive.as_ref().is_none_or(|d| d.node == tn && d.slack == 0.0);
    let witness_scope = match drive.as_ref().filter(|_| !moments) {
        Some(d) => WitnessScope::Drive(Box::new(DriveWitness {
            node: d.node,
            scope: v.ctx.clone(),
            k,
            span,
            world: frame.as_ref().map(|f| f.1),
            tol,
            charge: interval::add_up(charge, d.slack),
        })),
        None => WitnessScope::Moment { world: frame.as_ref().and_then(|f| Frame::new(v, claim, f.1, k, span, tol, charge)), periodic: drive.is_some() },
    };
    let mut on = |n: u32| {
        let n = match &frame {
            Some(m) => v.doc.g.replace(n, &m.0),
            None => n,
        };
        v.doc.g.replace(n, &by)
    };
    let Some(asked) = with_nodes(claim, &mut on) else {
        return Ok(Try::Done(Ranged::Left("a claim of this kind is not ranged".into(), None)));
    };
    let asked = match (asked, bound.map(&mut on)) {
        (Claim::Value(f, cmp, _), Some(b)) => Claim::Value(v.doc.g.sub(f, b), cmp, 0.0),
        (_, Some(_)) => return Ok(Try::Done(Ranged::Left("its bound moves (reads t), and is not ranged".into(), None))),
        (c, None) => c,
    };
    let asked = match frame.is_some() {
        false => asked,
        true => {
            let read = v.doc.claim_roots(&asked);
            let same = ink_kernel::rigid::cancelled(&mut v.doc.g, &read, &v.ctx, &|x| x == Var::T || x == Var::Param(k));
            match same.is_empty() {
                true => asked,
                false => with_nodes(&asked, &mut |n| v.doc.g.replace_equal(n, &same)).expect("a claim of its kind"),
            }
        }
    };
    let read = v.doc.claim_roots(&asked);
    if drive.is_some() && v.doc.g.reachable(&read).contains(&tn) {
        return Ok(Try::RetryOverT);
    }
    let slack = drive.as_ref().map_or(0.0, |d| d.slack);
    let charged = interval::add_up(charge, slack);
    let retry_charge = || if drive.is_some() && slack > 0.0 { Try::RetryOverT } else { Try::RetryWorld };
    let (asked, opts) = match asked {
        _ if charged == 0.0 => (asked, opts),
        // Printability is checked in world build (+z) coordinates.
        Claim::Print(..) => return Ok(retry_charge()),
        Claim::Clearance(a, b, gap) if gap > 0.0 => (Claim::Clearance(a, b, interval::add_up(gap, charged)), opts),
        Claim::Empty(..) | Claim::Disjoint(..) | Claim::Subset(..) | Claim::Clearance(..) => {
            let less = -interval::add_up(-tol, charged);
            if !(less > 0.0) {
                return Ok(retry_charge());
            }
            (asked, ClaimOptions { accuracy: Some(less), ..opts })
        }
        Claim::Overlaps(..) if slack == 0.0 => (asked, ClaimOptions { accuracy: Some(interval::add_up(tol, charged)), ..opts }),
        _ => return Ok(retry_charge()),
    };
    match &drive {
        Some(d) => {
            v.ctx.p_spans.narrow(k, d.window);
            v.ctx.params[k as usize] = ink_core::eval::span_mid(d.window);
        }
        None => {
            let tapes: Vec<Tape> = read.iter().map(|&n| Tape::new(&v.doc.g, n)).collect();
            if let Some(one) = ink_core::period::quotient(&tapes.iter().collect::<Vec<_>>(), &v.ctx) {
                v.ctx = one;
            }
        }
    }
    let at_span = |mut r: Vec<(u32, (f64, f64))>| {
        if !moments && let Some(t) = r.iter_mut().find(|x| x.0 == k) {
            t.1 = span;
        }
        r
    };
    let world_reach: Option<(u32, crate::Reach)> = proven.and_then(|pb| {
        if frame.is_some() || drive.as_ref().is_some_and(|d| d.node != tn) {
            return None;
        }
        if v.ctx.t_span.is_some() || v.ctx.p_spans.is_derived(k) {
            return None;
        }
        let (k_lo, k_hi) = v.ctx.p_spans.get(k)?;
        if !(pb.span.0 <= k_lo && k_lo <= k_hi && k_hi <= pb.span.1) {
            return None;
        }
        let target = match (claim, &asked) {
            (Claim::Disjoint(ca, cb), Claim::Disjoint(aa, ab)) if v.doc.g.max(*ca, *cb) == pb.field => v.doc.g.max(*aa, *ab),
            (Claim::Subset(ca, _), Claim::Subset(aa, _)) if *ca == pb.field => *aa,
            _ => return None,
        };
        if v.doc.g.reachable(&[target]).contains(&tn) {
            return None;
        }
        Some((target, crate::Reach { lo: pb.region.0, hi: pb.region.1, whole: true, stopped: false }))
    });
    match (opts.beside, &asked) {
        (true, Claim::Disjoint(a, b)) => {
            let tol = claims::claim_accuracy(v, &asked, opts.accuracy);
            let f = v.doc.g.max(*a, *b);
            if let Some((target, r)) = world_reach
                && target == f
            {
                v.seed_reach(f, r);
            }
            let crate::Reach { lo, hi, whole, stopped } = v.reach(f);
            if stopped {
                let c = claims::checked(Status::Unknown, claims::Evidence::Stopped);
                return Ok(Try::Done(Ranged::Left("the time limit stopped the bounds search".into(), Some(c))));
            }
            let tape = v.clipped(f);
            Ok(Try::Done(Ranged::Wait(Search(tape, v.ctx.clone(), (lo, hi), v.proof_options(opts.res, tol)), whole, at_span(v.ranged_reads(&read)), witness_scope, charged)))
        }
        _ => {
            let (c, own) = ink_kernel::stop::within(if opts.beside { 1.0 } else { 0.5 }, || match (&drive, opts.in_pieces) {
                (Some(d), true) => in_pieces(v, &asked, opts, k, d.window, world_reach),
                _ => {
                    if let Some((target, r)) = world_reach {
                        v.seed_reach(target, r);
                    }
                    claims::decide(v, asked, opts)
                }
            });
            let ranged = at_span(v.ranged_reads(&read));
            let c = c?;
            // Charged shapes cannot prove an overlap disjoint outright; retry uncharged.
            if charged > 0.0 && matches!(claim, Claim::Overlaps(..)) && c.status == Status::Fails {
                return Ok(retry_charge());
            }
            let c = Check { accuracy: c.accuracy.map(|_| tol), held: c.held.map(|h| h.charged(charged)), ..c };
            let c = match (&witness_scope, c.status) {
                (WitnessScope::Drive(d), status) if status == Status::Fails || status == Status::Holds && matches!(claim, Claim::Overlaps(..) | Claim::Touches(..)) => {
                    let Some(evidence) = c.accuracy.and_then(|_| d.confirmed(v, claim, bound, c.evidence)) else {
                        return Ok(Try::RetryOverT);
                    };
                    Check { evidence, ..c }
                }
                (WitnessScope::Drive(_), Status::Holds) => Check {
                    held: c.held.map(|h| match h {
                        claims::Held::Outright => claims::Held::Outright,
                        claims::Held::ToAccuracy { .. } => claims::Held::ToAccuracy { near: None },
                        h @ claims::Held::SetAside { .. } => h,
                    }),
                    note: c.note.or(Some(DRIVE)),
                    ..c
                },
                (WitnessScope::Moment { world: Some(w), .. }, status) if status != Status::Unknown => match w.confirmed(v, c.evidence.clone()) {
                    Some(evidence) => Check { evidence, held: c.held.clone().map(|h| w.held(v, h)), ..c },
                    None => return Ok(Try::RetryWorld),
                },
                _ => c,
            };
            let c = if moments && drive.is_some() && c.status == Status::Holds { Check { note: c.note.or(Some(DRIVE)), ..c } } else { c };
            // Tightened `tol - charged` may exhaust boxes where an uncharged search at full `tol` decides.
            if charged > 0.0 && c.status == Status::Unknown && !own && !ink_kernel::stop::reached() && !opts.in_pieces {
                if drive.is_some() {
                    return Ok(Try::RetryOverT);
                }
                if frame.is_some() {
                    return Ok(Try::RetryWorld);
                }
            }
            let r = decided(Check { ranged, ..c }, k, span, own);
            Ok(match r {
                Ranged::Left(..) => Try::Undecided(r, own, frame_sig),
                other => Try::Done(other),
            })
        }
    }
}

fn solved_over_t(v: &ModelView, roots: &[u32], span: (f64, f64)) -> Result<(), String> {
    let follow = v.doc.follow();
    let mut guarded = Ok(());
    let unbounded = |i: &usize| {
        let s = &v.doc.solves[*i];
        let Some(guard) = crate::estimate::Estimate::of(&v.doc.ext[s.ext]).filter(|_| s.on_t) else { return s.on_t };
        let mut over = Ctx { t: ink_core::eval::span_mid(span), t_span: Some(span), ..v.ctx.clone() };
        if let (Err(why), true) = (guard.provide_over(&mut over), guarded.is_ok()) {
            guarded = Err(crate::estimate::not_over(&why, span));
        }
        false
    };
    let found = v.doc.solves_read(roots).into_iter().find(unbounded);
    let Some(i) = found else { return guarded };
    if let Some(&r) = follow.rests_on(i).iter().find(|&&r| v.ctx.p_spans.get(r as u32).is_some()) {
        return Err(format!("it reads {}, which rests on ranged '{}' and is followed along t at one value of it", follow.followed(i).2, v.doc.params[r].name));
    }
    Err(format!("it reads {}, which rests on a value measured at moments along t (an effort at its steps, a simulation's state), not bounded", follow.followed(i).2))
}

pub(super) fn held_beside(v: &ModelView, p: &Found, (tape, ctx): &(std::sync::Arc<Tape>, Ctx), world: Option<&Frame>) -> Option<claims::Held> {
    if p.status() != ink_kernel::ranged::Status::Proven {
        return None;
    }
    let points = if p.exact { Vec::new() } else { claims::Held::scoped(p, tape, ctx) };
    let h = claims::Held::confirmed_at(p.exact, points, tape, ctx);
    Some(match world {
        Some(w) => w.held(v, h),
        None => h,
    })
}
