use crate::Claim;
use crate::claims;
use crate::view::ModelView;
use ink_core::tape::Tape;
use ink_kernel::feature::Sketch;
use std::collections::HashMap;
use std::sync::Arc;

const THICKNESS_RATE: f64 = 3.0e6;
const THICKNESS_START: f64 = 0.3;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Bound {
    About,
    Counted,
}

#[derive(Clone, Debug)]
pub struct Cost {
    pub secs: f64,
    pub bound: Bound,
    pub basis: String,
}

pub const CLASSES: [(f64, &str); 5] = [(1.0, "under a second"), (10.0, "seconds"), (60.0, "tens of seconds"), (600.0, "minutes"), (f64::INFINITY, "over ten minutes")];

impl Cost {
    pub fn class(&self) -> Option<&'static str> {
        (self.bound == Bound::About).then(|| CLASSES.iter().find(|c| self.secs < c.0).map_or("over ten minutes", |c| c.1))
    }

    pub fn json(&self) -> serde_json::Value {
        serde_json::json!({"class": self.class(), "basis": self.basis})
    }
}

#[derive(Default)]
pub struct Sketches(HashMap<u32, Option<Arc<Sketch>>>);

impl Sketches {
    pub fn seed(&mut self, f: u32, s: Sketch) {
        self.0.insert(f, Some(Arc::new(s)));
    }

    fn of(&self, f: u32) -> Result<Option<Arc<Sketch>>, ()> {
        match self.0.get(&f) {
            Some(None) => Err(()),
            Some(Some(s)) => Ok(Some(s.clone())),
            None => Ok(None),
        }
    }

    pub fn surveyed(v: &mut ModelView, fields: &[u32]) -> Sketches {
        let mut out = Sketches::default();
        let bodies: Vec<(String, u32)> = v.doc.bodies.iter().filter(|b| fields.contains(&b.shape)).map(|b| (b.name.clone(), b.shape)).collect();
        for (name, shape) in bodies {
            let check = ink_core::eval::Ctx { p_spans: ink_core::eval::ParamSpans::NONE, t_span: None, ..v.ctx.clone() };
            let found = v.bounds(shape).filter(|_| v.whole(shape)).and_then(|(lo, hi, _)| {
                let named = !v.doc.named_parts(&name, shape).is_empty();
                ink_kernel::feature::survey_cached(&Arc::new(Tape::new(&v.doc.g, shape)), &check, lo, hi, 128.0, named)
            });
            out.0.insert(shape, found.map(|s| Arc::new(s.sketch)));
        }
        out
    }
}

const UNSURVEYED: &str = "no survey yet; ink check computes it";

fn count(x: f64) -> String {
    match x {
        x if x >= 1e9 => format!("{:.1} billion", x / 1e9),
        x if x >= 1e6 => format!("{:.1} million", x / 1e6),
        x if x >= 1e4 => format!("{:.0} thousand", x / 1e3),
        x => format!("{:.0}", x),
    }
}

fn mm(x: f64) -> String {
    format!("{}", (x * 1e4).round() / 1e4)
}

fn threads() -> f64 {
    rayon::current_num_threads() as f64
}

pub fn proof(v: &ModelView, fields: &[u32]) -> Cost {
    // Tape::new emits one instruction per reachable node.
    let ops: usize = fields.iter().map(|&f| v.doc.g.reachable(&[f]).len()).sum();
    Cost {
        secs: f64::NAN,
        bound: Bound::Counted,
        basis: format!(
            "a proof: as many boxes as its bounds leave undecided, which no cheap look predicts (at most {} with its hunt), of a field of {} instructions",
            count(2.0 * ink_kernel::query::BOXES as f64),
            count(ops as f64)
        ),
    }
}

pub fn sketched(v: &ModelView, k: usize) -> Vec<u32> {
    let x = &v.doc.asserts[k];
    match v.doc.claim_at(&x.claim, x.bound, &v.ctx) {
        Claim::Metric { metric, .. } if metric.metric == "min-thickness" => metric.shape.into_iter().collect(),
        Claim::Integral { parts, .. } => parts.iter().map(|p| p.0).collect(),
        Claim::Mean { parts, .. } => parts.iter().map(|p| p.0).collect(),
        _ => Vec::new(),
    }
}

fn cased(v: &ModelView, params: &[usize]) -> (usize, Vec<String>) {
    let (mut combos, mut names) = (1usize, Vec::new());
    for (name, given) in v.doc.cases.iter().filter(|(n, _)| !v.doc.overrides.iter().any(|(o, _)| o == n)) {
        let text = v.doc.texts.iter().any(|p| &p.name == name);
        if text || v.doc.params.iter().position(|p| &p.name == name).is_some_and(|k| params.contains(&k)) {
            combos = combos.saturating_mul(given.len() + 1);
            names.push(name.clone());
        }
    }
    (combos.min(claims::MOST_CASES + 1), names)
}

pub fn of_assert(v: &mut ModelView, sk: &Sketches, k: usize, run_res: Option<f64>) -> Option<Cost> {
    let x = &v.doc.asserts[k];
    let (claim, bound, file, own_res) = (x.claim.clone(), x.bound, x.scope, x.res);
    let c = v.doc.claim_at(&claim, bound, &v.ctx);
    let roots = v.doc.claim_motion_inputs(&c, bound);
    let res = claims::claim_res(own_res, run_res).map(|r| r.0);
    let by_res = |h: f64, own: Option<f64>| if own.is_some_and(|o| o == h) { "its (res r)" } else { "--res" };
    let params = v.doc.params_read(&roots);
    let ranged: Vec<String> = params.iter().filter(|&&k| v.doc.has_range(k)).map(|&k| v.doc.params[k].name.clone()).collect();
    let moving = v.doc.span_of(file).is_some() && claims::reads_t(v, &roots);
    let (runs, cased) = cased(v, &params);
    let over = {
        let mut o = Vec::new();
        if moving {
            o.push("t over the motion's span".to_string());
        }
        if !ranged.is_empty() {
            o.push(format!("the ranged params {}", ranged.join(", ")));
        }
        o.join(" and ")
    };
    let mut cost = match &c {
        Claim::Subset(a, b) | Claim::Disjoint(a, b) | Claim::Touches(a, b) | Claim::Overlaps(a, b) | Claim::Clearance(a, b, _) => proof(v, &[*a, *b]),
        Claim::Empty(f) | Claim::Range(f) => proof(v, &[*f]),
        Claim::Print(p) => proof(v, &p.nodes()),
        Claim::Value(..) | Claim::Point { .. } if !over.is_empty() => Cost {
            secs: f64::NAN,
            bound: Bound::Counted,
            basis: format!("a search over {over}: interval bounds over pieces of their spans, halving undecided ones, as many as it leaves undecided"),
        },
        Claim::Value(..) | Claim::Point { .. } => Cost { secs: 0.0, basis: "one evaluation".into(), bound: Bound::About },
        Claim::Metric { .. } if !ranged.is_empty() => {
            Cost { secs: 0.0, bound: Bound::About, basis: format!("refused: a package's metric is solved at one value of each param, and it reads {over}") }
        }
        Claim::Metric { metric, .. } if metric.metric == "min-thickness" => {
            let f = metric.shape?;
            let (lo, hi, _) = v.bounds(f)?;
            let h = res.unwrap_or(ink_kernel::query::max_extent(lo, hi) / 128.0);
            match sk.of(f) {
                Err(()) => Cost { secs: f64::NAN, bound: Bound::Counted, basis: format!("rays from surface samples at {} mm; {UNSURVEYED}", mm(h)) },
                Ok(None) => Cost {
                    secs: f64::NAN,
                    bound: Bound::Counted,
                    basis: format!("rays from surface samples at {} mm; its shape is no body, whose surface ink check samples, so not counted", mm(h)),
                },
                Ok(Some(s)) => {
                    let samples = 1.3125 * s.area / (h * h);
                    Cost {
                        secs: THICKNESS_START + samples * s.ops / (THICKNESS_RATE * threads()),
                        basis: format!(
                            "rays from about {} surface samples ({} mm² at {} mm, {}, and twice and four times that to check its grid error), of {} instructions an evaluation",
                            count(samples),
                            count(s.area),
                            mm(h),
                            if res.is_some() { by_res(h, own_res) } else { "a 128th of its box" },
                            count(s.ops)
                        ),
                        bound: Bound::About,
                    }
                }
            }
        }
        Claim::Integral { parts, .. } => integral(sk, parts.iter().map(|p| (p.0, p.1.len())), res),
        Claim::Mean { parts, .. } => integral(sk, parts.iter().map(|p| (p.0, p.2.len() + 1)), res),
        _ => return None,
    };
    if runs > 1 {
        cost.secs *= runs as f64;
        let most = if runs > claims::MOST_CASES { " at most" } else { "" };
        cost.basis += &format!(", asked{most} {runs} times for the cases of {}", cased.join(", "));
    }
    if moving && cost.bound == Bound::About && matches!(c, Claim::Metric { .. }) {
        cost.secs *= claims::SAMPLES as f64;
        cost.basis += &format!(", at {} moments of the motion", claims::SAMPLES);
    } else if !over.is_empty() && !cost.basis.contains(&over) {
        cost.basis += &format!(", over {over}");
    }
    if cost.bound == Bound::About {
        cost.basis += &format!("; on {} threads", threads());
    }
    Some(cost)
}

fn integral(sk: &Sketches, parts: impl Iterator<Item = (u32, usize)>, res: Option<f64>) -> Cost {
    let (mut work, mut cells, mut seen, mut surveyed) = (0.0f64, 0.0f64, true, true);
    for (shape, n) in parts {
        let s = match sk.of(shape) {
            Ok(Some(s)) => s,
            Ok(None) => {
                seen = false;
                continue;
            }
            Err(()) => {
                surveyed = false;
                continue;
            }
        };
        let c = match res {
            Some(h) => s.area / (h * h),
            None => 4.0 / 3.0 * ink_kernel::integral::PASS_CELLS as f64,
        };
        cells += c;
        work += c * s.ops * n.max(1) as f64;
    }
    let basis = match (seen, res) {
        _ if !surveyed => format!("an integral; {UNSURVEYED}"),
        (false, _) => "an integral over shapes no body is, whose surface ink check samples: not counted".to_string(),
        (true, Some(h)) => format!("an integral: about {} cells on its surface at {} mm, at {} instructions an evaluation", count(cells), mm(h), count(work / cells.max(1.0))),
        (true, None) => format!(
            "an integral: passes halved until its error is within its margin, at most {} cells, at {} instructions an evaluation",
            count(cells),
            count(work / cells.max(1.0))
        ),
    };
    Cost { secs: f64::NAN, bound: Bound::Counted, basis }
}
