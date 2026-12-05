//! The `(topology ...)` form: minimum-compliance SIMP layout of a static
//! elastic study's shape within a volume budget, run through the solver's
//! redesign interface (`ink_fem::Assembly`) with MMA updates (ink-mma).
//! Depends on no other package (../kernel/docs/CORE.md).

use ink_core::{V3, eval, graph, tape};
use ink_kernel::cache;
use ink_lang as lang;
use ink_lang::InkError;
use ink_lang::sexp;
use ink_sim as sim;

mod command;
mod forms;
pub use self::forms::*;

use crate::eval::Ctx;
use crate::tape::Tape;
use rayon::prelude::*;
use std::sync::Arc;

/// Fraction of the domain a settled run may exceed its volume budget by.
const VOLUME_TOL: f64 = 1e-3;

#[cfg(test)]
thread_local! {
    /// Per iteration: compliance, sum of stiffness-weighted cell energies,
    /// and the slope summed over the design.
    static PROBE: std::cell::RefCell<Vec<(f64, f64, f64)>> = const { std::cell::RefCell::new(Vec::new()) };
}

/// Material in `keep` stays solid.
#[derive(Clone)]
pub struct Settings {
    pub volume_fraction: f64,
    pub iterations: usize,
    /// Filter radius, mm (default 1.5 cells).
    pub filter: Option<f64>,
    pub keep: Option<Arc<Tape>>,
}

#[derive(Clone, serde::Serialize, serde::Deserialize)]
pub struct Record {
    /// Per cell (0..1), in `Assembly` order.
    pub density: Vec<f64>,
    /// Per design solved: (iteration, compliance, volume fraction, largest
    /// density change, projection beta). The last row is the design returned.
    pub history: Vec<(usize, f64, f64, f64, f64)>,
    /// No density moved by 0.01 at beta 16, within budget, before the
    /// iterations ran out.
    pub settled: bool,
    /// (fraction of the domain held solid by `keep` or a fix, target volume
    /// fraction). When the first reaches the second nothing is left to optimize.
    pub fixed: (f64, f64),
}

/// Iterations solve to `tol.max(1e-4)`, the returned design to `tol`.
/// `keep` is read in `ctx`.
pub fn optimize(a: &mut dyn sim::Assembly, top: &Settings, ctx: &Ctx, tol: f64) -> Result<Record, String> {
    let nc = a.cells();
    let h = a.h();
    let cells: Vec<([i64; 3], V3, f64)> = (0..nc).map(|i| a.cell(i)).collect();
    // Passive solid (Sigmund; Andreassen et al.): `keep`, and cells a fix
    // holds wholly. A hold scales with its cell's stiffness, so a wholly
    // held cell left to the optimizer went void and its part was held by
    // nothing (buckling factor 4e-6 vs 0.006). Cells a fix only cuts stay
    // designed. A 1e12 void penalty instead stalled the solve.
    let centers: Vec<V3> = cells.iter().map(|c| c.1).collect();
    let mut fixed = a.held();
    if let Some(k) = &top.keep {
        for (i, v) in eval::eval_points_par(k, ctx, &centers).iter().enumerate() {
            if *v < 0.0 {
                fixed[i] = true;
            }
        }
    }
    let vol: Vec<f64> = cells.iter().map(|c| c.2).collect();
    let total: f64 = vol.iter().sum();
    let held = ((0..nc).filter(|&i| fixed[i]).map(|i| vol[i]).sum::<f64>() / total, top.volume_fraction);
    let r = top.filter.unwrap_or(1.5 * h).max(h);
    let reach = (r / h).floor() as i64;
    let neighbours: Vec<Vec<(u32, f64)>> = cells
        .iter()
        .map(|&(idx, _, _)| {
            let mut out = Vec::new();
            for dz in -reach..=reach {
                for dy in -reach..=reach {
                    for dx in -reach..=reach {
                        let w = r - h * ((dx * dx + dy * dy + dz * dz) as f64).sqrt();
                        if w <= 0.0 {
                            continue;
                        }
                        out.extend(a.cells_at([idx[0] + dx, idx[1] + dy, idx[2] + dz]).map(|p| (p as u32, w)));
                    }
                }
            }
            out
        })
        .collect();
    let free: Vec<usize> = (0..nc).filter(|&i| !fixed[i]).collect();
    let pick = |v: &[f64]| -> Vec<f64> { free.iter().map(|&i| v[i]).collect() };
    let expand = |y: &[f64]| -> Vec<f64> {
        let mut v = vec![1.0; nc];
        free.iter().zip(y).for_each(|(&i, y)| v[i] = *y);
        v
    };
    let mut xs: Vec<f64> = fixed.iter().map(|&f| if f { 1.0 } else { top.volume_fraction }).collect();
    // Three-field scheme: design x, density-filtered x~, Heaviside-projected
    // x^ at 1/2 (beta doubling), stiffness x^^3.
    let weight: Vec<f64> = neighbours.iter().map(|n| n.iter().map(|&(_, w)| w).sum()).collect();
    let filter = |v: &[f64]| -> Vec<f64> { (0..nc).into_par_iter().map(|i| neighbours[i].iter().map(|&(j, w)| w * v[j as usize]).sum::<f64>() / weight[i]).collect() };
    let filter_t = |g: &[f64]| -> Vec<f64> {
        let gw: Vec<f64> = (0..nc).map(|i| g[i] / weight[i]).collect();
        (0..nc).into_par_iter().map(|j| if fixed[j] { 0.0 } else { neighbours[j].iter().map(|&(i, w)| w * gw[i as usize]).sum() }).collect()
    };
    let project = |beta: f64, t: f64| -> (f64, f64) {
        let a = libm::tanh(beta * 0.5);
        let d = a * 2.0;
        let th = libm::tanh(beta * (t - 0.5));
        ((a + th) / d, beta * (1.0 - th * th) / d)
    };
    let physical = |beta: f64, xs: &[f64]| -> (Vec<f64>, Vec<f64>) {
        let xt = filter(xs);
        (0..nc).map(|i| if fixed[i] { (1.0, 0.0) } else { project(beta, xt[i]) }).unzip()
    };
    let (penalty, emin) = (3.0, 1e-9);
    let stiffness = |xb: &[f64]| -> Vec<f64> { xb.iter().map(|v| emin + (1.0 - emin) * libm::pow(*v, penalty)).collect() };
    // MMA, not optimality criteria: OC (top88) oscillates at beta 16 by the
    // full move limit forever (MBB: 4.6e-2 rms after 100 iterations); MMA's
    // asymptotes close in. Gradients are scaled to order one per variable,
    // as its regularisation assumes; the volume is met exactly each iterate.
    let mut mma = ink_mma::Mma::new(0.2);
    let mut c0: Option<f64> = None;
    // Beta doubles 1 -> 16 when settled or after a tenth of the budget.
    // Settled is judged on physical densities: under a saturated projection
    // design variables creep (0.03/iteration) with no density moving.
    let (mut beta, every, mut since) = (1.0, (top.iterations / 10).max(1), 0usize);
    let volume_of = |xb: &[f64]| -> f64 { xb.iter().zip(&vol).map(|(a, b)| a * b).sum() };
    let change_from = |prev: &Option<Vec<f64>>, xb: &[f64]| prev.as_ref().map_or(1.0, |p| p.iter().zip(xb).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max));
    let mut prev: Option<Vec<f64>> = None;
    let (mut history, mut settled) = (Vec::new(), false);
    for it in 1..=top.iterations.max(1) {
        let (xb, dxu) = physical(beta, &xs);
        let mult = stiffness(&xb);
        let objective = a.solve(&mult, tol.max(1e-4))?;
        let energy = a.energies();
        let volume = volume_of(&xb);
        let change = change_from(&prev, &xb);
        history.push((it, objective, volume / total, change, beta));
        // A just-doubled beta may break the volume the last update met.
        if change < 0.01 && beta >= 16.0 && volume / total <= top.volume_fraction + VOLUME_TOL {
            settled = true;
            break;
        }
        let n = nc as f64;
        let c0 = *c0.get_or_insert(objective);
        let slope: Vec<f64> = (0..nc).map(|i| -penalty * (1.0 - emin) * libm::pow(xb[i], penalty - 1.0) * energy[i]).collect();
        let design = |g: &[f64], scale: f64| -> Vec<f64> { filter_t(&g.iter().zip(&dxu).map(|(g, d)| g * d * scale).collect::<Vec<_>>()) };
        #[cfg(test)]
        PROBE.with(|p| {
            let work = mult.iter().zip(&energy).map(|(m, e)| m * e).sum::<f64>();
            p.borrow_mut().push((objective, work, design(&slope, 1.0).iter().sum::<f64>()))
        });
        let (df, dv) = (design(&slope, n / c0), design(&vol, n / total));
        let over = |y: &[f64]| volume_of(&physical(beta, &expand(y)).0) > top.volume_fraction * total;
        let next = mma.update(&pick(&xs), &pick(&df), &[(n * (volume / total - top.volume_fraction), pick(&dv))], Some(&over));
        xs = expand(&next);
        since += 1;
        // Not after the last: the returned design must meet the volume at its beta.
        if beta < 16.0 && (change < 0.01 || since >= every) && it < top.iterations {
            (beta, since) = (beta * 2.0, 0);
        }
        prev = Some(xb);
    }
    // Out of iterations, the design after the last update gets a row of its own.
    let xb = physical(beta, &xs).0;
    let objective = a.solve(&stiffness(&xb), tol)?;
    let volume = volume_of(&xb) / total;
    if settled {
        let last = history.last_mut().expect("a settled run solved a design");
        (last.1, last.2) = (objective, volume);
    } else {
        history.push((history.len() + 1, objective, volume, change_from(&prev, &xb), beta));
    }
    Ok(Record { density: xb, history, settled, fixed: held })
}

#[derive(Clone, serde::Serialize, serde::Deserialize)]
pub struct Layout {
    pub sol: sim::Solution,
    pub record: Record,
    pub part: Part,
}

/// The layout's part (density over 1/2, as `(study-field TOPOLOGY solid)`
/// draws it), solved as a study of its own for buckling: the density model
/// cannot check it (grey cells at density^3 buckle where no part does).
#[derive(Clone, serde::Serialize, serde::Deserialize)]
pub struct Part {
    pub buckle: Option<sim::Buckle>,
    pub failure: Option<String>,
    /// Structured form of `failure` when `buckle` is `None` and the part's
    /// solve failed with a message naming loads or fixes by ordinal.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    failure_named: Option<sim::NamedMessage>,
    pub h: f64,
}

impl Part {
    fn valid_ordinals(&self, loads: usize, fixes: usize) -> bool {
        self.buckle.as_ref().is_none_or(|b| b.valid_ordinals(loads, fixes)) && self.failure_named.as_ref().is_none_or(|m| m.in_bounds(loads, fixes))
    }

    fn rename(&mut self, loads: &[&str], fixes: &[&str]) {
        if let Some(b) = &mut self.buckle {
            let before = b.failure.clone();
            b.rename(loads, fixes);
            if b.failure != before {
                self.failure.clone_from(&b.failure);
            }
        } else if let Some(m) = &self.failure_named {
            self.failure = Some(m.render(loads, fixes));
        }
    }
}

fn part(doc: &mut lang::Doc, ctx: &Ctx, study: &str, mut setup: sim::RefinedSetup, layout: &Layout) -> Part {
    use lang::Outcome;
    let h = setup.h;
    let failed = |why: String| Part { buckle: None, failure: Some(why), failure_named: None, h };
    let Some(solid) = layout.field("solid") else { return failed("the layout gave no part".into()) };
    let Some(shape) = doc.form::<sim::Study>(study).map(|st| st.shape) else { return failed(format!("no study '{study}'")) };
    let at = [doc.g.var(graph::Var::X), doc.g.var(graph::Var::Y), doc.g.var(graph::Var::Z)];
    let solid = doc.g.grid(Arc::new(solid), at);
    let drawn = doc.g.max(shape, solid);
    let drawn = doc.g.untagged(drawn);
    setup.shape = Arc::new(Tape::new(&doc.g, drawn));
    match sim::solve_cached_checked(&setup, ctx) {
        Ok(sol) => match (sol.report.failure, sol.report.buckle) {
            (Some(why), _) => failed(why),
            (None, Some(b)) => Part { failure: b.failure.clone(), failure_named: None, buckle: Some(b), h: sol.h },
            (None, None) => failed("its solve gave no buckling analysis".into()),
        },
        Err(why) => Part { buckle: None, failure: Some(why.to_string()), failure_named: why.into_named(), h: setup.h },
    }
}

#[derive(serde::Serialize, serde::Deserialize)]
struct Cached {
    tol: f64,
    layout: Layout,
}

/// Cached in memory and on disk by the study's `Setup::key` with the
/// settings and `keep`; a tighter cached tolerance serves looser requests.
pub fn run(doc: &mut lang::Doc, ctx: &Ctx, name: &str, res: Option<f64>, tol: f64) -> Result<Layout, InkError> {
    let def = doc.pick::<TopologyDef>("topology", Some(name))?;
    let (study, volume_fraction, iterations, filter, keep) = (def.study.clone(), def.volume_fraction, def.iterations, def.filter, def.keep);
    let (setup, _, _) = sim::study_setup(doc, ctx, &study, res, tol)?;
    let keep = keep.map(|k| {
        let k = doc.g.untagged(k);
        Arc::new(Tape::new(&doc.g, k))
    });
    let settings = Settings { volume_fraction, iterations, filter, keep };
    let words = format!("topology {volume_fraction:?} {iterations} {filter:?} {}", settings.keep.is_some());
    let key = setup.key_with(ctx, &words, &settings.keep.iter().map(|k| &**k).collect::<Vec<_>>()).map(|(k, at)| (cache::key(crate::code(), k), at));
    let rename = |l: &mut Layout| {
        l.sol.report.name_from(&setup);
        let loads: Vec<&str> = setup.loads.iter().map(|l| l.name.as_str()).collect();
        let fixes: Vec<&str> = setup.fixes.iter().map(|f| f.name.as_str()).collect();
        l.part.rename(&loads, &fixes);
    };
    if let Some((k, _)) = key {
        if let Some((ctol, l)) = doc.solved.get(&k).and_then(|v| v.downcast_ref::<(f64, Layout)>())
            && *ctol <= tol
        {
            let mut l = l.clone();
            rename(&mut l);
            return Ok(l);
        }
        if let Some(Cached { tol: ctol, layout: mut l }) = cache::load::<Cached>("topology", k)
            && ctol <= tol
            && l.sol.report.valid_for(&setup)
            && l.sol.report.reactions.len() == setup.fixes.len()
            && l.part.valid_ordinals(setup.loads.len(), setup.fixes.len())
        {
            l.sol.report.cached = true;
            doc.solved.insert(k, Arc::new((ctol, l.clone())));
            rename(&mut l);
            return Ok(l);
        }
    }
    let at = key.as_ref().map_or(ctx, |(_, at)| at);
    let mut record = None;
    let sol = sim::solve_redesigned(&setup, at, &mut |a| {
        record = Some(optimize(a, &settings, at, setup.tol)?);
        Ok(())
    })
    .map_err(|m| InkError::msg(format!("topology '{name}': {m}")))?;
    let mut layout = Layout { sol, record: record.expect("a redesigned solve ran its redesign"), part: Part { buckle: None, failure: None, failure_named: None, h: setup.h } };
    layout.part = part(doc, at, &study, setup, &layout);
    if let Some((k, _)) = key
        && layout.sol.report.failure.is_none()
    {
        cache::store("topology", k, &Cached { tol, layout: layout.clone() });
        doc.solved.insert(k, Arc::new((tol, layout.clone())));
    }
    Ok(layout)
}

#[cfg(test)]
mod tests {
    use super::*;
    use sim::{Fix, Held, Load, Motion, Physics, RegionSel, Setup};

    /// 12 x 2 x 2 beam, pin about y at x = -5.5, roller in z at x = 5.5,
    /// 1 N down over its middle, E 1000, nu 0, res 1.
    fn pinned_beam() -> (Setup, Ctx) {
        use crate::graph::{Graph, NodeId, UnOp, Var};
        let mut g = Graph::new();
        let (x, y, z) = (g.var(Var::X), g.var(Var::Y), g.var(Var::Z));
        let c = |g: &mut Graph, v: f64| g.constant(v);
        let less = |g: &mut Graph, a: NodeId, k: f64| {
            let a = g.un(UnOp::Abs, a);
            let k = g.constant(k);
            g.sub(a, k)
        };
        let (bx, by, bz) = (less(&mut g, x, 6.0), less(&mut g, y, 1.0), less(&mut g, z, 1.0));
        let shape = {
            let m = g.max(bx, by);
            g.max(m, bz)
        };
        let five = c(&mut g, 5.0);
        let left = g.add(x, five);
        let right = g.sub(five, x);
        let middle = less(&mut g, x, 0.5);
        let one = c(&mut g, 1000.0);
        let t = |n: NodeId| Arc::new(Tape::new(&g, n));
        let fix = |name: &str, region: NodeId, dofs: [bool; 3], at: f64| Fix {
            boundary: sim::Boundary::Unspecified,
            name: name.into(),
            region: RegionSel::Field(t(region)),
            dofs,
            value: [Held::Number(0.0), Held::Number(0.0), Held::Number(0.0)],
            film: None,
            normal: false,
            free: vec![Motion::turn([at, 0.0, 0.0], [0.0, 1.0, 0.0])],
            rigid: false,
        };
        let setup = Setup {
            physics: Physics::Elastic { nu: 0.0 },
            shape: t(shape),
            coef: t(one),
            coef_const: Some(1000.0),
            nu: None,
            strength: None,
            body: None,
            fixes: vec![fix("pin", left, [true; 3], -5.5), fix("roller", right, [false, false, true], 5.5)],
            loads: vec![Load { name: "down".into(), region: RegionSel::Field(t(middle)), total: [0.0, 0.0, -1.0], total_t: None, pressure: None, torque: None }],
            lo: [-6.0, -1.0, -1.0],
            hi: [6.0, 1.0, 1.0],
            h: 1.0,
            pressure_grid: 1.0,
            tol: 1e-10,
            support_margin: 2.0,
            modes: 0,
            density: None,
            transient: None,
            split_as: None,
            both_ways: false,
        };
        (setup, Ctx::new(0.0, vec![]))
    }

    #[test]
    fn slopes_take_a_pins_turn_as_no_stiffness() {
        // Summing u^T A u over a pin's cells once counted its free turn
        // (61.04 vs 0.0213 N mm). PROBE is thread-local: read it inside the redesign.
        let run = |vf: f64| {
            let (s, ctx) = pinned_beam();
            let top = Settings { volume_fraction: vf, iterations: 1, filter: Some(1.0), keep: None };
            let mut probe = None;
            sim::solve_redesigned(&s, &ctx, &mut |a| {
                PROBE.with(|p| p.borrow_mut().clear());
                optimize(a, &top, &ctx, s.tol)?;
                probe = PROBE.with(|p| p.borrow().first().copied());
                Ok(())
            })
            .unwrap();
            probe.unwrap()
        };
        let (c, work, slope) = run(0.5);
        assert!((work / c - 1.0).abs() < 1e-6, "energies {work}, compliance {c}");
        let d = 1e-4;
        let fd = (run(0.5 + d).0 - run(0.5 - d).0) / (2.0 * d);
        assert!((slope / fd - 1.0).abs() < 1e-3, "slope {slope}, differences {fd}");
    }

    #[test]
    fn pin_energies_follow_individual_changes_to_stiffness() {
        for rigid in [false, true] {
            let (mut s, ctx) = pinned_beam();
            for f in &mut s.fixes {
                f.rigid = rigid;
            }
            sim::solve_redesigned(&s, &ctx, &mut |a| {
                let mult: Vec<f64> = (0..a.cells()).map(|i| 0.5 + 0.125 * (i % 5) as f64).collect();
                let c = a.solve(&mult, s.tol)?;
                let e = a.energies();
                let work = mult.iter().zip(&e).map(|(m, e)| m * e).sum::<f64>();
                assert!((work / c - 1.0).abs() < 1e-6, "rigid {rigid}: energies {work}, compliance {c}");
                let delta: Vec<f64> = (0..a.cells()).map(|i| (i % 7) as f64 - 3.0).collect();
                let slope = |t: f64, a: &mut dyn sim::Assembly| a.solve(&mult.iter().zip(&delta).map(|(m, d)| m + t * d).collect::<Vec<_>>(), s.tol);
                let step = 1e-4;
                let fd = (slope(step, a)? - slope(-step, a)?) / (2.0 * step);
                let expected = -e.iter().zip(&delta).map(|(e, d)| e * d).sum::<f64>();
                assert!((fd - expected).abs() < 1e-6 * c, "rigid {rigid}: slope {expected}, differences {fd}");
                Ok(())
            })
            .unwrap();
        }
    }

    #[test]
    fn a_small_grid_runs_on_few_threads() {
        let (s, ctx) = pinned_beam();
        let top = Settings { volume_fraction: 0.5, iterations: 3, filter: Some(1.0), keep: None };
        let wide = rayon::ThreadPoolBuilder::new().num_threads(4).build().unwrap();
        let mut threads = 0;
        wide.install(|| {
            sim::solve_redesigned(&s, &ctx, &mut |a| {
                threads = rayon::current_num_threads();
                optimize(a, &top, &ctx, s.tol).map(|_| ())
            })
        })
        .unwrap();
        assert_eq!(threads, 1);
    }

    #[test]
    fn kept_cells_come_back_solid() {
        use crate::graph::{Graph, Var};
        let mut g = Graph::new();
        let x = g.var(Var::X);
        let four = g.constant(4.0);
        let end = g.sub(x, four);
        let keep = Arc::new(Tape::new(&g, end));
        let (s, ctx) = pinned_beam();
        let top = Settings { volume_fraction: 0.3, iterations: 2, filter: Some(1.0), keep: Some(keep.clone()) };
        let mut kept = vec![];
        sim::solve_redesigned(&s, &ctx, &mut |a| {
            let r = optimize(a, &top, &ctx, s.tol)?;
            let centers: Vec<V3> = (0..a.cells()).map(|i| a.cell(i).1).collect();
            let inside = eval::eval_points_par(&keep, &ctx, &centers);
            kept = (0..a.cells()).filter(|&i| inside[i] < 0.0).map(|i| r.density[i]).collect();
            Ok(())
        })
        .unwrap();
        assert!(!kept.is_empty());
        assert!(kept.iter().all(|&d| d == 1.0), "{kept:?}");
    }

    #[test]
    fn part_failure_without_buckle_renames_load_and_validates_ordinals() {
        use crate::graph::{Graph, Var};
        let (mut s, ctx) = pinned_beam();
        let mut g = Graph::new();
        let x = g.var(Var::X);
        let far = g.constant(50.0);
        let miss = g.sub(far, x);
        s.loads[0].region = RegionSel::Field(Arc::new(Tape::new(&g, miss)));
        let Err(err) = sim::solve_checked(&s, &ctx) else { panic!("load outside part must fail") };
        let part = Part { buckle: None, failure: Some(err.to_string()), failure_named: err.into_named(), h: s.h };
        assert!(part.failure.as_deref().unwrap().contains("load 'down'"), "{:?}", part.failure);
        let mut back: Part = serde_json::from_slice(&serde_json::to_vec(&part).unwrap()).unwrap();
        assert!(back.valid_ordinals(1, 2));
        assert!(!back.valid_ordinals(0, 2));
        back.rename(&["shove"], &["hinge", "slide"]);
        let renamed = back.failure.as_deref().unwrap();
        assert!(renamed.contains("load 'shove'") && !renamed.contains("down"), "{renamed}");
    }
}

// `code()`, the cache-key identity of this crate (build.rs). Must stay last.
include!(concat!(env!("OUT_DIR"), "/code.rs"));
