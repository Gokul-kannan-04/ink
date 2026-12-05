use crate::Held;
use crate::cells::place;
use crate::element::shape_n;
use crate::eval::Ctx;
use crate::multigrid::{Multigrid, pcg};
use crate::occupancy::at_xi;
use crate::report::Warning;
use crate::system::System;
use crate::tape::Tape;
use crate::transient::{INTEGRAL_TOL, MAX_PIECES, integral_in_t, jumps_in_t};
use crate::{GRAIN, MAX_ITER, Physics, Transient};
use ink_core::{V3, interval};
use ink_kernel::mesh::find;
use rayon::prelude::*;

use super::SolveError;
use super::assemble::{Mesh, Model, assemble};
use super::connect::Pieces;
use super::held::held_cells;
use super::holds::{Surfaces, hold_fixes};
use super::loads::Loads;
use super::readout::SurfaceReads;
use super::run::{Rhs, Run, lift as lift_of};
use super::study::Study;

#[allow(clippy::too_many_arguments)]
pub(super) fn transient(
    model: &Model,
    tr: Transient,
    sys: &mut System,
    rhs: &mut Rhs,
    loads: &mut Loads,
    joined: &mut Pieces,
    warnings: &mut Vec<Warning>,
    node_reliable: &[bool],
    lift: &[Option<f64>],
    reads: &SurfaceReads,
    surf: &Surfaces,
    run: &mut Run,
) -> Result<(), SolveError> {
    let st = model.st;
    let Study { s, ndof, ref grid, .. } = *st;
    let Mesh { nn, ref final_idx, ref final_pos, ref held_nodes, .. } = *model.mesh;
    let m = heat_capacity(model, tr, sys, joined)?;
    let (breaks, held_jumps) = breaks_of(model, tr, &loads.timed)?;
    let Rhs { ref mut f, ref f_held, ref mut f_loads } = *rhs;
    let timed_loads = &loads.timed;
    let keep = &joined.keep;
    let SurfaceReads { own: ref surface_points, ref held, ref held_from, .. } = *reads;
    let Run { ref mut x, ref mut iters, ref mut res, ref mut history, ref mut peak_time, ref mut peak, ref mut time_levels } = *run;
    let floor = 1e-8 * m.iter().sum::<f64>() / nn as f64;
    let md: Vec<f64> = (0..sys.ndofs).map(|i| m[i / ndof].max(floor)).collect();
    let tol = s.tol.max(1e-6);
    // Each step takes its sources' mean over it (`integral_in_t`), so a pulse shorter than a step still puts its heat in.
    let mut spread = 0.0f64;
    let mut force_over = |a: f64, b: f64| -> Result<Vec<f64>, String> {
        let mut out = f.clone();
        let (totals, sp) = totals_over(st, timed_loads, a, b)?;
        spread = spread.max(sp);
        add_spread(&mut out, timed_loads, &totals, ndof);
        Ok(out)
    };
    // A time-varying held temperature is held as at each step's end (backward Euler), its hold terms remade then;
    // read once at the start, NAFEMS T3 read 0 at 32 s for 36.6.
    let timed = st.timed.contains(&true);
    let held_at = |t: f64| -> Result<(Vec<f64>, Vec<Option<f64>>), SolveError> {
        st.hold_at(t);
        let mut again = Surfaces { pressure: None, measures: Vec::new(), split: surf.split.clone(), facets: surf.facets.clone(), samples: surf.samples.clone() };
        let mut holds = hold_fixes(st, model.cells, &mut again)?;
        let mut held = held_cells(st, model.cells, &mut holds)?;
        let (sys_t, mut f_t, mesh_t) = assemble(st, model.cells, &holds, &mut held, keep);
        sys_t.fold(&mut f_t, ndof);
        if f_t.len() != f_held.len() {
            return Err("a held temperature made again at a step numbered the nodes otherwise".into());
        }
        f_t.iter_mut().zip(f_held).for_each(|(a, b)| *a -= b);
        let lifted = lift_of(&Model { st, cells: model.cells, holds: &holds, lent: &held.lent, mesh: &mesh_t }, &sys_t);
        Ok((f_t, lifted))
    };
    let any_reliable = node_reliable.iter().any(|&r| r);
    let held_reads = || -> (Vec<Option<f64>>, Vec<Option<f64>>) {
        let mut read = vec![None; nn];
        let mut surface = vec![None; held.len()];
        for (fi, fx) in s.fixes.iter().enumerate() {
            let nodes: Vec<u32> = held_nodes.iter().filter(|h| h.1 == fi).map(|h| h.0).collect();
            let at: Vec<V3> = nodes.iter().map(|&n| final_pos[n as usize]).collect();
            nodes.iter().zip(st.values_at(fx, &at)).for_each(|(&n, v)| read[n as usize] = Some(v[0]));
            let on: Vec<(usize, V3)> = held_from.iter().enumerate().filter_map(|(i, h)| h.filter(|h| h.0 == fi).map(|h| (i, h.1))).collect();
            let at: Vec<V3> = on.iter().map(|h| h.1).collect();
            on.iter().zip(st.values_at(fx, &at)).for_each(|(&(i, _), v)| surface[i] = Some(v[0]));
        }
        (read, surface)
    };
    let fixed = (!timed).then(|| {
        let mut read = vec![None; nn];
        held_nodes.iter().for_each(|&(n, _, g)| read[n as usize] = Some(g[0]));
        (read, held.iter().map(|h| h.map(|h| h.1[0])).collect::<Vec<_>>())
    });
    // Peak over surface points too, through their cell's field as `max_nodal`: nodes alone read a face-heated slab low.
    let hottest = |u: &[f64], (read, surface_held): &(Vec<Option<f64>>, Vec<Option<f64>>)| -> (f64, V3) {
        let at_nodes = (0..nn)
            .filter(|&n| !any_reliable || node_reliable[n])
            .map(|n| (read[n].unwrap_or(u[n]), final_pos[n]))
            .fold((f64::NEG_INFINITY, [0.0; 3]), |a, b| if b.0 > a.0 { b } else { a });
        surface_points
            .iter()
            .zip(surface_held)
            .map(|(&(ci, xi), held)| {
                let c = &sys.cells[ci as usize];
                let xi = xi.map(|v| v.clamp(-2.0, 2.0));
                let (ctr, size) = place(grid, c);
                let v = held.unwrap_or_else(|| (0..8).map(|k| shape_n(k, xi) * u[c.nodes[k] as usize]).sum::<f64>());
                (v, at_xi(ctr, size, xi))
            })
            .filter(|x| x.0.is_finite())
            .fold(at_nodes, |a, b| if b.0 > a.0 { b } else { a })
    };
    let hottest_now = |u: &[f64]| match &fixed {
        Some(r) => hottest(u, r),
        None => hottest(u, &held_reads()),
    };
    // Each step solves for dT from zero, so its residual is relative to f - K T, not to the rhs the hold
    // penalty dominates (grows as 1/h^2; measured that way a held slab read 74% low).
    // A step ending at a held jump reads the value just before it: the float under the jump's span, no earlier than a.
    let held_before = |a: f64, t: f64| held_jumps.iter().find(|sp| sp.0 < t && t <= sp.1).map_or(t, |sp| sp.0.next_down().max(a));
    let levels = levels_of(tr);
    let mut ax = vec![0.0; sys.ndofs];
    for (li, &steps) in levels.iter().enumerate() {
        let own = li + 1 == levels.len();
        let start = if timed { held_at(0.0)?.1 } else { lift.to_vec() };
        *x = start.iter().map(|v| v.unwrap_or(tr.initial)).collect();
        sys.expand(x, ndof);
        let (v0, n0) = hottest_now(x);
        let mut best = (0.0, v0, n0);
        if own {
            history.push((0.0, v0));
        }
        let dt = tr.duration / steps as f64;
        let ends = step_ends(tr, &breaks, steps);
        sys.shift = md.iter().map(|c| c / dt).collect();
        let even = Multigrid::build(sys, final_idx);
        let (mut longest, mut other): (f64, Option<(f64, Multigrid)>) = (0.0, None);
        for w in ends.windows(2) {
            let (a, t) = (w[0], w[1]);
            longest = longest.max(t - a);
            sys.shift = md.iter().map(|c| c / (t - a)).collect();
            if t - a != dt && other.as_ref().is_none_or(|m| m.0 != t - a) {
                other = Some((t - a, Multigrid::build(sys, final_idx)));
            }
            let mg = if t - a == dt { &even } else { &other.as_ref().unwrap().1 };
            let precond = |r: &[f64]| mg.vcycle(0, sys, r);
            // (K + C/dt) dT = f + C/dt T - (K + C/dt) T
            let mut b = force_over(a, t)?;
            let now = held_before(a, t);
            if timed {
                b.iter_mut().zip(held_at(now)?.0).for_each(|(b, d)| *b += d);
            }
            sys.apply(x, &mut ax);
            b.par_iter_mut().with_min_len(GRAIN).zip(&sys.shift).zip(&*x).zip(&ax).for_each(|(((b, c), x), a)| *b += c * x - a);
            let mut dx = vec![0.0; sys.ndofs];
            let (it, r) = pcg(sys, &[], &precond, &b, &mut dx, tol, MAX_ITER);
            (*iters, *res) = (*iters + it, res.max(r));
            x.par_iter_mut().with_min_len(GRAIN).zip(&dx).for_each(|(x, d)| *x += d);
            sys.expand(x, ndof);
            let (v, n) = hottest_now(x);
            if v > best.1 {
                best = (t, v, n);
            }
            if own {
                history.push((t, v));
            }
        }
        time_levels.push((ends.len() - 1, best.1, longest));
        if own {
            *peak = Some(best);
        }
    }
    warnings.extend(spread_warning(spread).map(Warning::Plain));
    sys.shift = Vec::new();
    st.hold_at(tr.duration);
    let end = totals_at_end(st, tr, loads);
    add_spread(f, &loads.timed, &end, ndof);
    *f_loads = f.iter().zip(f_held).map(|(a, b)| a - b).collect();
    *peak_time = Some(tr.duration);
    Ok(())
}

fn add_spread(out: &mut [f64], timed: &[(usize, Vec<f64>, Vec<f64>)], totals: &[[f64; 3]], ndof: usize) {
    for ((_, unit, _), tot) in timed.iter().zip(totals) {
        for (n, u) in unit.iter().enumerate() {
            for d in 0..ndof {
                out[n * ndof + d] += tot[d] * u;
            }
        }
    }
}

/// Refuses and warns exactly as `transient` would, with its end totals, without solving.
pub(super) fn set_up_transient(model: &Model, tr: Transient, sys: &System, loads: &mut Loads, joined: &mut Pieces, warnings: &mut Vec<Warning>) -> Result<(), SolveError> {
    heat_capacity(model, tr, sys, joined)?;
    let (breaks, _) = breaks_of(model, tr, &loads.timed)?;
    let mut spread = 0.0f64;
    for steps in levels_of(tr) {
        for w in step_ends(tr, &breaks, steps).windows(2) {
            spread = spread.max(totals_over(model.st, &loads.timed, w[0], w[1])?.1);
        }
    }
    warnings.extend(spread_warning(spread).map(Warning::Plain));
    totals_at_end(model.st, tr, loads);
    Ok(())
}

fn heat_capacity(model: &Model, tr: Transient, sys: &System, joined: &mut Pieces) -> Result<Vec<f64>, SolveError> {
    let s = model.st.s;
    let Mesh { nn, ref remap, .. } = *model.mesh;
    let Pieces { ref mut insulated, ref mut parent, .. } = *joined;
    if s.physics != Physics::Heat {
        return Err("a transient study is a heat study".into());
    }
    let rho = s.density.as_ref().ok_or("a transient study needs a density")?;
    let parts: Vec<([f64; 8], f64)> = sys.cells.par_iter().map(|c| model.sample_cell(c, None, Some(rho))).collect();
    let share = model.held_share(&sys.cells);
    let mut m = vec![0.0; nn];
    for (ci, (c, (nodal, _))) in sys.cells.iter().zip(&parts).enumerate() {
        let held = share.get(&ci);
        for k in 0..8 {
            m[c.nodes[k] as usize] += nodal[k] * 1e-9 * tr.capacity * (1.0 - held.map_or(0.0, |h| h[k][0]));
        }
    }
    // The mass floor must not invent capacity for an insulated piece: its constant mode needs real capacity on it.
    if !insulated.is_empty() {
        for (old, &new) in remap.iter().enumerate() {
            if new != u32::MAX && m[new as usize] > 0.0 {
                insulated.remove(&find(parent, old as u32));
            }
        }
        if !insulated.is_empty() {
            return Err(
                "an insulated piece has no positive heat capacity: give it a density and specific heat capacity, or connect it to a temperature fix or convection surface".into()
            );
        }
    }
    sys.fold(&mut m, 1);
    Ok(m)
}

/// Each run's step breaks inside the duration, and the held temperatures' jump spans.
fn breaks_of(model: &Model, tr: Transient, timed_loads: &[(usize, Vec<f64>, Vec<f64>)]) -> Result<(Vec<f64>, Vec<(f64, f64)>), SolveError> {
    let st = model.st;
    let Study { s, ctx, ref grid, .. } = *st;
    // Backward Euler is first order, so runs at 4x, 2x and 1x the step estimate the time error. Every run's steps end
    // at each moment a source may jump, else all three miss a pulse's peak alike and their differences hide it.
    let sources: Vec<&Tape> = timed_loads.iter().flat_map(|(li, _, _)| s.loads[*li].total_t.as_ref().unwrap().iter().map(|t| &**t)).collect();
    let most = tr.steps.max(1);
    let inside = |sp: &(f64, f64)| sp.1 < tr.duration;
    let Some(source_jumps) = jumps_in_t(&sources, ctx, [interval::I::point(0.0); 3], tr.duration, most) else {
        // A source with no value somewhere is refused for that first.
        totals_over(st, timed_loads, 0.0, tr.duration)?;
        return Err(format!("a source may switch more often than its {most} steps: take at least as many (steps n) as the times its power can jump").into());
    };
    // Held temperatures' jumps too, bounded over their fix's cells only (over the whole part a moving hold switched always).
    let mut held_jumps: Vec<(f64, f64)> = Vec::new();
    for (fi, fx) in s.fixes.iter().enumerate().filter(|x| st.timed[x.0]) {
        let cells = model.holds.clamps.iter().filter(|c| c.fix == fi).map(|c| place(grid, &model.cells.classified[c.cell]));
        let Some(over) = cells
            .map(|(ctr, size)| std::array::from_fn(|a| interval::I::new(ctr[a] - 0.5 * size, ctr[a] + 0.5 * size)))
            .reduce(|a: [interval::I; 3], b| std::array::from_fn(|k| interval::I::new(a[k].lo.min(b[k].lo), a[k].hi.max(b[k].hi))))
        else {
            continue;
        };
        let tapes: Vec<&Tape> = fx.value.iter().filter_map(|v| if let Held::Field(t) = v { Some(&**t) } else { None }).collect();
        let Some(found) = jumps_in_t(&tapes, ctx, over, tr.duration, most) else {
            return Err(format!("held temperature '{}' may switch more often than its {most} steps: take at least as many (steps n) as the times it can jump", fx.name).into());
        };
        held_jumps.extend(found);
    }
    let mut breaks: Vec<f64> = source_jumps.into_iter().chain(held_jumps.iter().copied()).filter(inside).map(ink_core::eval::span_mid).collect();
    breaks.sort_by(f64::total_cmp);
    breaks.dedup();
    if breaks.len() > most {
        return Err(format!("its sources and held temperatures may switch more often than its {most} steps: take at least as many (steps n) as the times they can jump").into());
    }
    Ok((breaks, held_jumps))
}

/// Each varying load's mean over [a, b], and the widest relative spread of those integrals.
fn totals_over(st: &Study, timed_loads: &[(usize, Vec<f64>, Vec<f64>)], a: f64, b: f64) -> Result<(Vec<[f64; 3]>, f64), String> {
    let Study { s, ctx, ndof, .. } = *st;
    let mut spread = 0.0f64;
    let mut totals = Vec::with_capacity(timed_loads.len());
    for (li, _, _) in timed_loads {
        let tt = s.loads[*li].total_t.as_ref().unwrap();
        let mut tot = [0.0; 3];
        for d in 0..ndof.min(3) {
            let (v, sp) = integral_in_t(&tt[d], ctx, a, b).map_err(|why| format!("{} '{}': {why}", if ndof == 1 { "source" } else { "load" }, s.loads[*li].name))?;
            tot[d] = v / (b - a);
            spread = spread.max(sp);
        }
        totals.push(tot);
    }
    Ok((totals, spread))
}

fn spread_warning(spread: f64) -> Option<String> {
    (spread > INTEGRAL_TOL).then(|| {
        format!(
            "a source's heat over a time step is known only to {:.2}% (its power bounded over pieces of the step, {MAX_PIECES} at most): it varies too sharply to bound closer",
            100.0 * spread
        )
    })
}

fn levels_of(tr: Transient) -> Vec<usize> {
    let mut levels = vec![tr.steps.max(1)];
    while levels.len() < 3 && levels[levels.len() - 1] > 1 {
        levels.push(levels[levels.len() - 1].div_ceil(2));
    }
    levels.reverse();
    levels
}

/// Steps laid back from each break and the end, so the step reading a jump halves exactly from run to run.
fn step_ends(tr: Transient, breaks: &[f64], steps: usize) -> Vec<f64> {
    let dt = tr.duration / steps as f64;
    let mut ends = vec![0.0];
    let starts = std::iter::once(0.0).chain(breaks.iter().copied());
    for (a, b) in starts.zip(breaks.iter().copied().chain([tr.duration])) {
        // Shrunk by 4 eps so a whole number of steps leaves no sliver to rounding.
        let k = ((b - a) / dt * (1.0 - 4.0 * f64::EPSILON)).ceil().max(1.0) as usize;
        ends.extend((0..k).rev().map(|j| b - j as f64 * dt).filter(|&e| e > a));
    }
    ends
}

/// Each varying load's total at the end (the reported state) into `applied` and its fixes' `held_load`.
fn totals_at_end(st: &Study, tr: Transient, loads: &mut Loads) -> Vec<[f64; 3]> {
    let Study { s, ctx, .. } = *st;
    let Loads { ref mut applied, ref mut held_load, ref timed, .. } = *loads;
    let body = usize::from(s.body.is_some());
    let c = Ctx { t: tr.duration, ..ctx.clone() };
    let mut totals = Vec::with_capacity(timed.len());
    for (li, _, held) in timed {
        let tt = s.loads[*li].total_t.as_ref().unwrap();
        let tot: [f64; 3] = std::array::from_fn(|d| crate::eval::eval_point(&tt[d], &c, [0.0; 3]));
        if let Some(e) = applied.get_mut(body + *li) {
            e.1 = tot;
        }
        for (w, share) in held_load.iter_mut().zip(held) {
            w[0] += tot[0] * share;
        }
        totals.push(tot);
    }
    totals
}
