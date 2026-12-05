//! The simulation package: the `(study ...)` form and its solves, a study
//! read into an ink-fem setup and cached by `Setup::key`. It depends on
//! core, kernel, language and its solver, never on another package
//! (../kernel/docs/CORE.md).

use ink_core::{V3, eval, graph, tape};
use ink_kernel::{cache, query, stop::Limit};
use ink_lang as lang;
use ink_lang::InkError;
use ink_lang::sexp;

mod command;
mod forms;
mod receipt;
pub use self::forms::*;
pub use ink_fem::*;

use crate::eval::Ctx;
use crate::tape::Tape;
use std::sync::Arc;

/// Set up and solve a study.
pub fn run_study(doc: &mut lang::Doc, ctx: &Ctx, name: &str, res: Option<f64>, tol: f64) -> Result<(Solution, StudyPhysics, Option<u32>), InkError> {
    let (setup, physics, ys) = study_setup(doc, ctx, name, res, tol)?;
    Ok((solve_setup(doc, ctx, name, &setup)?, physics, ys))
}

/// A solve kept in `Doc::solved` by `Setup::key`. Its reads live with it, so a tighter solve put in
/// its place starts with none.
struct Kept {
    tol: f64,
    sol: Solution,
    reads: Arc<Readings>,
}

/// Solve study `name`'s setup, cached by `Setup::key` in memory and on
/// disk; a tighter cached tolerance serves looser requests.
pub fn solve_setup<'a>(doc: &mut lang::Doc, ctx: &Ctx, name: &str, setup: impl Into<SetupRef<'a>>) -> Result<Solution, InkError> {
    Ok(solve_kept(doc, ctx, name, setup.into())?.0)
}

/// `solve_setup` with the solve's `Readings`: the document's where it keeps the solve, else this run's own.
pub(crate) fn solve_kept(doc: &mut lang::Doc, ctx: &Ctx, name: &str, setup: SetupRef<'_>) -> Result<(Solution, Arc<Readings>), InkError> {
    let key = setup.key(ctx);
    let named = |mut sol: Solution, doc: &lang::Doc| {
        name_report(&mut sol.report, doc.form::<Study>(name).unwrap());
        sol
    };
    if let Some(kept) = solved(doc, setup, ctx) {
        if kept.sol.report.cached {
            cache::served()
        } else {
            cache::computed()
        }
        return Ok((named(kept.sol.clone(), doc), kept.reads.clone()));
    }
    // Kept at the tolerance it was solved to, which a tighter stored solve that served it sets.
    let (sol, tol) = solve_cached_at(setup, ctx).map_err(|m| InkError::msg(format!("study '{name}': {m}")))?;
    let reads = Arc::new(Readings::new());
    if let Some((k, _)) = key
        && sol.report.failure.is_none()
    {
        doc.solved.insert(k, Arc::new(Kept { tol, sol: sol.clone(), reads: reads.clone() }));
    }
    Ok((named(sol, doc), reads))
}

/// Study `name` set up and not solved, with its shape's tape, and the report of its solve where one
/// is held (in this document or on disk) as a whole `ink solve` would find it. Cached apart from the
/// solves: a later solve finds nothing of it.
pub fn set_up_study(doc: &mut lang::Doc, ctx: &Ctx, name: &str, res: Option<f64>) -> Result<(Landing, StudyPhysics, Arc<Tape>, Option<Report>), InkError> {
    let (setup, physics, _) = study_setup(doc, ctx, name, res, lang::RunOpts::default().tol)?;
    let mut landing = set_up_cached(&setup, ctx).map_err(|m| InkError::msg(format!("study '{name}': {m}")))?;
    let st = doc.form::<Study>(name).expect("a study set up");
    name_report(&mut landing.report, st);
    // Only a settled solve at exactly this tolerance: it sets how pressure is integrated, so its
    // reactions balance the very loads this landing reports.
    let held = solved(doc, (&setup).into(), ctx).filter(|k| k.tol == setup.tol && k.sol.report.settled()).map(|k| k.sol.report.clone());
    let solved = held.or_else(|| solved_report(&setup, ctx)).map(|mut r| {
        name_report(&mut r, st);
        r
    });
    Ok((landing, physics, setup.shape.clone(), solved))
}

/// Pre-solves study `name` at each moment of `at`, as many at once as memory allows (sized by a held
/// solve on the same cells, else the first solved alone), so `solve_setup` then finds each. A failed
/// one is left for `solve_setup` to report.
pub fn solve_each(doc: &mut lang::Doc, at: &[(Ctx, lang::RunOpts)], name: &str) -> Result<(), InkError> {
    let mut todo: Vec<(u128, RefinedSetup, &Ctx)> = Vec::new();
    for (ctx, opts) in at {
        let (mut setup, _, _) = study_setup(doc, ctx, name, opts.res, opts.tol)?;
        (setup.split_as, setup.both_ways) = (opts.split_as, opts.both_ways);
        let Some((k, _)) = setup.key(ctx) else { continue };
        let held = solved(doc, (&setup).into(), ctx).is_some();
        if !held && todo.iter().all(|t| t.0 != k) {
            todo.push((k, setup, ctx));
        }
    }
    if todo.len() < 2 {
        return Ok(());
    }
    let keep = |doc: &mut lang::Doc, k: u128, sol: Result<(Solution, f64), SolveError>| -> Option<f64> {
        let (sol, tol) = sol.ok().filter(|(s, _)| s.report.failure.is_none())?;
        let need = sol.report.memory_estimate;
        doc.solved.insert(k, Arc::new(Kept { tol, sol, reads: Arc::new(Readings::new()) }));
        Some(need)
    };
    let (k, setup, ctx) = &todo[0];
    let like =
        doc.solved.values().filter_map(|v| v.downcast_ref::<Kept>()).find(|k| k.sol.h == setup.h && k.sol.bounds == (setup.lo, setup.hi)).map(|k| k.sol.report.memory_estimate);
    let (need, from) = match like {
        Some(need) => (need, 0),
        None => match keep(doc, *k, solve_cached_at(setup, ctx)) {
            Some(need) => (need, 1),
            None => return Ok(()),
        },
    };
    let rest: Vec<_> = todo[from..].iter().map(|(k, s, c)| (*k, s, *c)).collect();
    for (k, sol) in at_once(solves_at_once(need), &rest, |(k, setup, ctx)| (*k, solve_cached_at(*setup, ctx))) {
        keep(doc, k, sol);
    }
    Ok(())
}

/// A held solve at this setup's tolerance or tighter: its own, or its `both_ways` twin, which holds all its own does.
fn solved<'a>(doc: &'a lang::Doc, setup: SetupRef<'_>, ctx: &Ctx) -> Option<&'a Kept> {
    let held = |key: Option<(u128, Ctx)>| doc.solved.get(&key?.0).and_then(|v| v.downcast_ref::<Kept>()).filter(|k| k.tol <= setup.tol());
    held(setup.key(ctx)).or_else(|| held(setup.key_both_ways(ctx)))
}

/// Solve a setup, cached on disk by `Setup::key` where it has one.
pub fn solve_cached<'a>(setup: impl Into<SetupRef<'a>>, ctx: &Ctx) -> Result<Solution, String> {
    solve_cached_checked(setup, ctx).map_err(|e| e.to_string())
}

/// A solve is keyed by content, not names, so a cached report carries the
/// first solver's names: rename by ordinal.
fn name_report(r: &mut Report, st: &Study) {
    let loads: Vec<&str> = st.loads.iter().map(|l| l.name.as_str()).collect();
    let fixes: Vec<&str> = st.fixes.iter().map(|f| f.name.as_str()).collect();
    r.name(&loads, &fixes);
}

/// The fields a study depends on.
pub fn study_inputs(doc: &lang::Doc, name: &str) -> Vec<u32> {
    use forms::Region;
    let Some(st) = doc.form::<Study>(name) else { return Vec::new() };
    let mut nodes = vec![st.shape];
    match st.physics {
        StudyPhysics::Elastic { e, nu, density, .. } => nodes.extend([e, nu].into_iter().chain(density)),
        StudyPhysics::Heat { k, density, .. } => nodes.extend(std::iter::once(k).chain(density)),
    }
    for r in st.fixes.iter().map(|f| &f.region).chain(st.loads.iter().map(|l| &l.region)) {
        if let Region::Field(f) = r {
            nodes.push(*f);
        }
    }
    nodes.extend(st.refinements.iter().map(|&(f, _)| f));
    nodes.extend(st.fixes.iter().flat_map(|f| f.value).filter(|&v| doc.g.as_const(v).is_none()));
    nodes.extend(st.loads.iter().flat_map(|l| l.vector_t.iter().flatten()));
    nodes.extend(st.loads.iter().flat_map(|l| l.from_model.iter().flatten()));
    nodes.extend(st.loads.iter().filter_map(|l| l.pressure));
    nodes
}

/// Build a solver setup from a `(study ...)`, with its physics and yield strength.
/// IR units: mm, N, MPa; density kg/m^3, gravity m/s^2; conductivity W/(m K), power W.
pub fn study_setup(doc: &mut lang::Doc, ctx: &Ctx, name: &str, res: Option<f64>, tol: f64) -> Result<(RefinedSetup, StudyPhysics, Option<u32>), InkError> {
    let st = doc.pick::<Study>("study", Some(name))?;
    let (shape, physics, res0, gravity, margin, modes, transient) = (st.shape, st.physics, st.res, st.gravity, st.support_margin, st.modes, st.transient);
    let fixes = st.fixes.clone();
    let mut loads = st.loads.clone();
    let refinements = st.refinements.clone();
    let modelled: Vec<Option<[f64; 3]>> = loads.iter().map(|l| l.from_model.map(|nodes| nodes.map(|n| doc.scalar(n, ctx)))).collect();
    if let Some(l) = loads.iter().zip(&modelled).find(|(_, m)| m.is_some_and(|m| m.iter().any(|x| !x.is_finite()))).map(|(l, _)| &l.name) {
        return Err(InkError::msg(format!(
            "study '{name}': load '{l}' reads what the model works out, and has no value here: a study that reads it is asked through `ink require` or `ink solve`, which run it at the motion's worst moment"
        )));
    }
    for (l, m) in loads.iter_mut().zip(modelled) {
        if let Some(m) = m {
            if l.torque.is_some() {
                l.torque = Some(m);
            } else {
                l.vector = m;
            }
        }
    }
    st.check_load_clock(doc, ctx)?;
    let target = format!("study '{name}'");
    let (bounded, reach) = doc.clip_reach(shape, ctx);
    reach.check_stopped(&target)?;
    if !reach.whole {
        return Err(InkError::msg(format!(
            "study '{name}': its shape is unbounded or not proven bounded (a half-space, an unclipped lattice, or a field whose bounds do not close far away), so the part it would solve is \
             only what lies in the window: intersect it with a containing shape first, e.g. (max (box 40 40 40) f)"
        )));
    }
    let (lo, hi, _) = query::bounds_with_limit(&Arc::new(Tape::new(&doc.g, bounded)), ctx, reach.lo, reach.hi, Limit::current())
        .map_err(|_| InkError::bounds_stopped(&target))?
        .ok_or_else(|| InkError::msg(format!("study '{name}': shape is empty")))?;
    let pressure_grid = res0.unwrap_or(query::max_extent(lo, hi) / 100.0);
    let h = res.unwrap_or(pressure_grid);
    let pad = 2.0 * if loads.iter().any(|l| l.pressure.is_some()) { pressure_grid } else { h };
    let clipped = doc.clip(bounded, [lo[0] - pad, lo[1] - pad, lo[2] - pad], [hi[0] + pad, hi[1] + pad, hi[2] + pad]);
    // Untagged so a def-named field keys as its inlined twin; only face regions need the tags.
    let faces = fixes.iter().map(|f| &f.region).chain(loads.iter().map(|l| &l.region)).any(|r| matches!(r, forms::Region::Face { .. }));
    let tape = |d: &mut lang::Doc, f: u32| {
        let f = d.g.untagged(f);
        Arc::new(Tape::new(&d.g, f))
    };
    let shape_tape = if faces { Arc::new(Tape::new(&doc.g, clipped)) } else { tape(doc, clipped) };
    let region_sel = |d: &mut lang::Doc, r: &forms::Region| match r {
        forms::Region::Field(f) => {
            let f = d.g.untagged(*f);
            let f = pieces_as_distances(d, ctx, f, (lo, hi));
            RegionSel::Field(tape(d, f))
        }
        forms::Region::Face { tag, normal, depth } => RegionSel::Face {
            shape: shape_tape.clone(),
            tag: d.g.tag_names.iter().position(|n| n == tag).expect("tag checked at parse") as u32,
            normal: *normal,
            depth: depth.unwrap_or(1.5 * h),
        },
    };
    let (sim_physics, coef, ys) = match physics {
        StudyPhysics::Elastic { e, nu, yield_strength, .. } => (Physics::Elastic { nu: doc.g.as_const(nu).unwrap_or(0.3) }, e, yield_strength),
        StudyPhysics::Heat { k, .. } => {
            let scale = doc.g.constant(1e-3); // W/(m K) -> W/(mm K)
            (Physics::Heat, doc.g.mul(k, scale), None)
        }
    };
    let body = match (physics, gravity) {
        // kg/m^3 * m/s^2 * 1e-9 m^3/mm^3 -> N/mm^3
        (StudyPhysics::Elastic { density: Some(rho), .. }, Some(g)) => Some((tape(doc, rho), g.map(|c| c * 1e-9))),
        _ => None,
    };
    let setup = Setup {
        physics: sim_physics,
        shape: shape_tape.clone(),
        coef: tape(doc, coef),
        coef_const: doc.g.as_const(coef),
        nu: match physics {
            StudyPhysics::Elastic { nu, .. } if doc.g.as_const(nu).is_none() => Some(tape(doc, nu)),
            _ => None,
        },
        strength: ys.filter(|&y| doc.g.as_const(y).is_none()).map(|y| tape(doc, y)),
        body,
        fixes: fixes
            .iter()
            .map(|f| Fix {
                name: f.name.clone(),
                region: region_sel(doc, &f.region),
                dofs: f.dofs,
                value: f.value.map(|v| match doc.g.as_const(v) {
                    Some(x) => Held::Number(x),
                    None => Held::Field(tape(doc, v)),
                }),
                film: f.film.map(|h| h * 1e-6),
                boundary: f.boundary,
                normal: f.normal,
                free: f.free.clone(),
                rigid: f.rigid,
            })
            .collect(),
        loads: loads
            .iter()
            .map(|l| Load {
                name: l.name.clone(),
                region: region_sel(doc, &l.region),
                total: l.vector,
                total_t: l.vector_t.map(|c| c.map(|f| tape(doc, f))),
                pressure: l.pressure.map(|f| tape(doc, f)),
                torque: l.torque,
            })
            .collect(),
        lo,
        hi,
        h,
        pressure_grid,
        tol,
        support_margin: margin.unwrap_or(SUPPORT_MARGIN_MM),
        modes: modes.unwrap_or(0),
        density: match physics {
            StudyPhysics::Elastic { density: Some(rho), .. } | StudyPhysics::Heat { density: Some(rho), .. } => Some(tape(doc, rho)),
            _ => None,
        },
        transient,
        split_as: None,
        both_ways: false,
    };
    let refinements = refinements.into_iter().map(|(f, res)| Refinement { region: tape(doc, f), res }).collect();
    Ok((setup.with_refinements(refinements), physics, ys))
}

/// Each max/min piece of a region rescaled to a distance by a positive constant (flat: its
/// gradient's size; curved: `curved_scale`), so faces are traced by nearness, not by which field
/// is largest. Unscaled, a face written 1000x itself went untraced and a hold's corner moved 0.137
/// for 0.103. A constant, not the gradient as a field, keeps the region's bounds as tight.
fn pieces_as_distances(d: &mut lang::Doc, ctx: &Ctx, f: u32, span: (V3, V3)) -> u32 {
    use graph::{BinOp, Node, Var};
    let piece = |d: &mut lang::Doc, f: u32| -> u32 {
        if matches!(d.g.nodes[f as usize], Node::Bin(BinOp::Max | BinOp::Min | BinOp::Emax, ..)) {
            return pieces_as_distances(d, ctx, f, span);
        }
        let grad: Option<Vec<f64>> = [Var::X, Var::Y, Var::Z]
            .into_iter()
            .map(|v| {
                let g = d.derivative(f, v);
                d.g.as_const(g)
            })
            .collect();
        let n = match grad {
            Some(g) => size([g[0], g[1], g[2]]),
            None => curved_scale(&Tape::new(&d.g, f), ctx, span),
        };
        if n >= f64::MIN_POSITIVE && n.is_finite() && n != 1.0 {
            let n = d.g.own(n);
            d.g.bin(BinOp::Div, f, n)
        } else {
            f
        }
    };
    match d.g.nodes[f as usize] {
        Node::Bin(op @ (BinOp::Max | BinOp::Min | BinOp::Emax), a, b) => {
            let (na, nb) = (piece(d, a), piece(d, b));
            if (na, nb) == (a, b) { f } else { d.g.bin(op, na, nb) }
        }
        _ => f,
    }
}

/// A curved field's gradient size where |value / gradient| is least among 9^3 points across
/// `span`; 0 where none has a gradient, 1 within 1e-6 of it so a plain distance stays exact.
fn curved_scale(tape: &Tape, ctx: &Ctx, (lo, hi): (V3, V3)) -> f64 {
    const N: usize = 9;
    let pts: Vec<V3> = (0..N * N * N).map(|i| std::array::from_fn(|a| lo[a] + (hi[a] - lo[a]) * (([i % N, i / N % N, i / (N * N)][a]) as f64 + 0.5) / N as f64)).collect();
    let near = eval::eval_grads(tape, ctx, &pts)
        .into_iter()
        .map(|g| (g[0], size([g[1], g[2], g[3]])))
        .filter(|&(v, n)| v.is_finite() && n >= f64::MIN_POSITIVE && n.is_finite())
        .min_by(|a, b| (a.0 / a.1).abs().total_cmp(&(b.0 / b.1).abs()));
    match near {
        Some((_, n)) if (n - 1.0).abs() > 1e-6 => n,
        Some(_) => 1.0,
        None => 0.0,
    }
}

/// A gradient's norm, scaled by its largest part so squares neither overflow nor underflow.
fn size(g: V3) -> f64 {
    let m = g.iter().fold(0.0f64, |m, x| m.max(x.abs()));
    if m == 0.0 || !m.is_finite() { m } else { m * g.iter().map(|x| (x / m).powi(2)).sum::<f64>().sqrt() }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_curved_pieces_scale_is_its_gradients_size_near_its_zero() {
        static REGISTRY: ink_lang::Registry = ink_lang::Registry::new(&[&crate::Sim]);
        let src = "(import \"std\")
(def thin (* 0.001 (- (len2 y z) 1.5)))
(def plain (- (len2 y z) 1.5))
(def wide (* 1000 (- (len2 (len2 x y) z) 1)))
(def level (max 0 (- (len2 y z) 100)))
(def tiny (* 1e-100 (* 1e-100 (- (len2 y z) 1.5))))
(def huge (* 1e100 (* 1e100 (- (len2 y z) 1.5))))
(def subnormal (* 1e-100 (* 1e-100 (* 1e-100 (* 1e-10 (- (len2 y z) 1.5))))))";
        let doc = ink_lang::Doc::load_str_in(&REGISTRY, src, "scales", std::path::Path::new("."), &[]).unwrap();
        let ctx = doc.ctx(&[], 0.0).unwrap();
        let span = ([-2.0, -2.0, -2.0], [2.0, 2.0, 2.0]);
        for (name, want) in [("thin", 0.001), ("plain", 1.0), ("wide", 1000.0), ("level", 0.0), ("tiny", 1e-200), ("huge", 1e200), ("subnormal", 0.0)] {
            let ink_lang::Value::Field(f, _) = doc.def(name).unwrap().clone() else { panic!("{name}: a field") };
            let got = curved_scale(&Tape::new(&doc.g, f), &ctx, span);
            assert!((got - want).abs() <= 1e-12 * want, "{name}: {got} for {want}");
        }
        for (g, want) in [([3e200, 4e200, 0.0], 5e200), ([3e-200, 0.0, 4e-200], 5e-200)] {
            assert!((size(g) / want - 1.0).abs() < 1e-15, "{g:?}: {}", size(g));
        }
        assert_eq!(size([0.0; 3]), 0.0);
    }

    #[test]
    fn sim_checks_solve_options_directly_through_registry() {
        static REGISTRY: ink_lang::Registry = ink_lang::Registry::new(&[&crate::Sim]);
        let args = |xs: &[&str]| ink_lang::command::Args::parse(&xs.iter().map(|s| s.to_string()).collect::<Vec<_>>());
        for (k, v) in [("points", "[[0,0,0]]"), ("render", "stress.png"), ("size", "512"), ("keys", "von_mises_mpa")] {
            let err = REGISTRY.check_command(&args(&["solve", "missing.ink", "--setup", &format!("--{k}"), v])).unwrap_err();
            assert!(err.message.contains(&format!("--setup does not combine with --{k}")), "{}", err.message);
        }
        for (k, v) in [("points", "[[0,0,0]]"), ("render", "stress.png")] {
            let err = REGISTRY.check_command(&args(&["solve", "missing.ink", "--plain", &format!("--{k}"), v])).unwrap_err();
            assert!(err.message.contains("--plain does not combine with --points or --render"), "{}", err.message);
        }
        REGISTRY.check_command(&args(&["solve", "missing.ink", "--setup", "--plain"])).unwrap();
        REGISTRY.check_command(&args(&["check", "missing.ink", "--setup", "--points", "[[0,0,0]]"])).unwrap();
    }

    #[test]
    fn a_tighter_stored_solve_is_kept_at_its_own_tolerance() {
        let dir = std::env::temp_dir().join(format!("ink-sim-kept-tol-{}", std::process::id()));
        let out = std::process::Command::new(std::env::current_exe().unwrap())
            .args(["--exact", "tests::kept_at_the_stored_solves_tolerance", "--ignored"])
            .env("XDG_CACHE_HOME", &dir)
            .env_remove("INK_NO_CACHE")
            .output()
            .unwrap();
        _ = std::fs::remove_dir_all(&dir);
        let said = String::from_utf8_lossy(&out.stdout);
        assert!(out.status.success() && said.contains("1 passed"), "{said}{}", String::from_utf8_lossy(&out.stderr));
    }

    #[test]
    #[ignore = "run by a_tighter_stored_solve_is_kept_at_its_own_tolerance, in a cache of its own"]
    fn kept_at_the_stored_solves_tolerance() {
        static REGISTRY: ink_lang::Registry = ink_lang::Registry::new(&[&crate::Sim]);
        let src = "(import \"std\")
(study press
  (shape (move (box 40 10 10) 20 0 0))
  (elastic (material aluminum-6061))
  (fix wall (- x 1))
  (load push (force 0 0 -100N) (region (- 39 x)))
  (res 2))";
        let load = || ink_lang::Doc::load_str_in(&REGISTRY, src, "kept-tol", std::path::Path::new("."), &[]).unwrap();
        let tol = ink_lang::RunOpts::default().tol;
        let tight = tol / 10.0;
        // A solve at a tighter tolerance stored on disk, as an earlier run would leave it.
        let mut doc = load();
        let ctx = doc.ctx(&[], 0.0).unwrap();
        let (setup, _, _) = study_setup(&mut doc, &ctx, "press", None, tight).unwrap();
        assert!(solve_cached_checked(&setup, &ctx).unwrap().report.settled());
        // A fresh document asks at the default tolerance: the tighter stored solve serves it.
        let mut doc = load();
        let (sol, _, _) = run_study(&mut doc, &ctx, "press", None, tol).unwrap();
        assert!(sol.report.cached);
        let (setup, _, _) = study_setup(&mut doc, &ctx, "press", None, tol).unwrap();
        assert_eq!(solved(&doc, (&setup).into(), &ctx).map(|k| k.tol), Some(tight), "kept at the tolerance it was solved to");
        // So a setup at the default tolerance is not answered with its reactions: they balance the
        // loads as the tighter tolerance integrates them.
        let (_, _, _, reacted) = set_up_study(&mut doc, &ctx, "press", None).unwrap();
        assert!(reacted.is_none(), "a tighter solve's reactions answered a setup at another tolerance");
        // Solved at the default tolerance itself (nothing tighter stored), its reactions answer it.
        let cache = std::path::PathBuf::from(std::env::var_os("XDG_CACHE_HOME").unwrap()).join("ink");
        for kind in ["studies", "solved-reports"] {
            std::fs::remove_dir_all(cache.join(kind)).unwrap();
        }
        let mut doc = load();
        assert!(!run_study(&mut doc, &ctx, "press", None, tol).unwrap().0.report.cached);
        let (_, _, _, reacted) = set_up_study(&mut doc, &ctx, "press", None).unwrap();
        assert!(reacted.is_some_and(|r| r.reactions.len() == 1));
    }
}

// `code()` (build.rs), last so it hashes the rest of the crate.
include!(concat!(env!("OUT_DIR"), "/code.rs"));
