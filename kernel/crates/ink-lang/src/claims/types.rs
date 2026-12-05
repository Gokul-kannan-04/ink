use super::*;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Status {
    Holds,
    Fails,
    Unknown,
}

impl Status {
    pub const ALL: [Status; 3] = [Status::Holds, Status::Fails, Status::Unknown];

    pub fn as_str(self) -> &'static str {
        match self {
            Status::Holds => "holds",
            Status::Fails => "fails",
            Status::Unknown => "unknown",
        }
    }

    pub fn of(s: ranged::Status) -> Status {
        match s {
            ranged::Status::Proven => Status::Holds,
            ranged::Status::Disproven => Status::Fails,
            ranged::Status::Unknown => Status::Unknown,
        }
    }
}

#[derive(Clone, Debug)]
pub enum Evidence {
    Empty(Proof),
    Print(ink_kernel::query::PrintProof),
    Vacuous(&'static str),
    Unexamined,
    ClearanceSearch {
        verdict: Verdict,
        pair: Option<(V3, V3)>,
        res: f64,
    },
    Integral {
        integrals: Vec<(f64, Status)>,
        res: f64,
        sampled: Option<Sampled>,
    },
    Mean {
        weight: f64,
        means: Vec<(f64, Status)>,
        res: f64,
        sampled: Option<Sampled>,
    },
    Metric {
        measured: Measured,
        head: &'static str,
        form: String,
        of: Option<String>,
        quantity: Option<crate::Quantity>,
        undecided: Option<(String, String)>,
        estimate: Option<String>,
        grid_error: Option<(f64, &'static str)>,
    },
    Value(f64),
    ValueSpan(ValueSpan),
    NotCovered(String),
    Unproven(String),
    Overlaps(Proof, Option<f64>),
    Touches {
        overlap: Box<Evidence>,
        gap: Box<Evidence>,
    },
    Point {
        at: V3,
        bounds: (f64, f64),
    },
    Stepped,
    Unsolved(InkError),
    NotChecked(&'static str),
    Stopped,
    Outside(String),
}

#[derive(Clone, Debug)]
pub struct Sampled {
    pub values: usize,
    pub failing: Option<Vec<(u32, f64)>>,
}

#[derive(Clone, Debug)]
pub struct Check {
    pub status: Status,
    pub accuracy: Option<f64>,
    pub asked: Option<f64>,
    pub quantity: Option<crate::units::Quantity>,
    pub evidence: Evidence,
    pub in_window: Option<Status>,
    pub unbounded: bool,
    pub ranged: Vec<(u32, (f64, f64))>,
    pub note: Option<&'static str>,
    pub inexact: crate::Inexact,
    pub motion: Option<crate::motion::Stepped>,
    pub one_moment: Option<f64>,
    pub held: Option<Held>,
}

#[derive(Clone, Debug, PartialEq)]
pub enum Held {
    Outright,
    ToAccuracy { near: Option<(f64, Option<(V3, At)>)> },
    SetAside { cells: usize, at: Option<V3> },
}

const NEAR_SAMPLES: usize = 8;
const CONFIRM_TRIES: usize = 16;

impl Held {
    pub fn charged(self, charge: f64) -> Held {
        match self {
            Held::Outright if charge > 0.0 => Held::ToAccuracy { near: None },
            h => h,
        }
    }

    pub fn scoped(p: &Proof, tape: &Tape, ctx: &Ctx) -> Vec<(V3, At)> {
        let (mut values, mut below) = (Vec::new(), Vec::new());
        for l in &p.loose {
            let [lo, hi] = l.cell;
            let over = l.scope(ctx);
            let mut ch = vec![ink_core::tape::BOTH; tape.len()];
            eval_interval(tape, &over, std::array::from_fn(|k| I::new(lo[k], hi[k])), Some(&mut ch));
            let sub = tape.simplify(&ch);
            let points: Vec<V3> = (0..NEAR_SAMPLES.pow(3))
                .map(|i| {
                    let at = [i % NEAR_SAMPLES, i / NEAR_SAMPLES % NEAR_SAMPLES, i / NEAR_SAMPLES / NEAR_SAMPLES];
                    std::array::from_fn(|k| lo[k] + (hi[k] - lo[k]) * (at[k] as f64 + 0.5) / NEAR_SAMPLES as f64)
                })
                .collect();
            let mid = ink_kernel::scope::middle(&over, over.t_span.is_some());
            let centre = std::array::from_fn(|k| 0.5 * (lo[k] + hi[k]));
            let pushed = ink_kernel::scope::pushed(&[&sub], &over, centre).map(|x| x.0);
            for at in std::iter::once(mid).chain(pushed) {
                eval_points(&sub, &at, &points, &mut values);
                below.extend(values.iter().zip(&points).filter(|x| ink_core::sign::inside(*x.0)).map(|(f, c)| (*f, *c, At::of(&at))));
            }
        }
        below.sort_by(|a, b| a.0.total_cmp(&b.0));
        below.into_iter().take(CONFIRM_TRIES).map(|x| (x.1, x.2)).collect()
    }

    pub fn confirmed_at(exact: bool, points: impl IntoIterator<Item = (V3, At)>, world: &Tape, ctx: &Ctx) -> Held {
        if exact {
            return Held::Outright;
        }
        let bound = |c: V3, at: &At| {
            let mut x = Ctx { t: at.t, ..ctx.clone() };
            for &(k, v) in &at.params {
                x.params[k as usize] = v;
            }
            eval_interval(world, &x.point(), c.map(I::point), None).hi
        };
        let deepest = points.into_iter().map(|(c, at)| (bound(c, &at), (c, at))).filter(|x| ink_core::sign::inside(x.0)).min_by(|a, b| a.0.total_cmp(&b.0));
        let depth = deepest.as_ref().map_or(0.0, |d| -d.0);
        Held::ToAccuracy { near: Some(Held::near(depth, deepest.map(|d| d.1))) }
    }

    pub fn near(depth: f64, at: Option<(V3, At)>) -> (f64, Option<(V3, At)>) {
        let depth = (depth * 1e3).round().max(0.0) / 1e3;
        (depth, at.filter(|_| depth > 0.0))
    }
}

impl Check {
    pub(crate) fn estimate(self) -> Check {
        Check { accuracy: None, ..self }
    }

    pub fn holds_guaranteed(&self) -> bool {
        self.status == Status::Holds && self.accuracy.is_some()
    }

    pub(crate) fn settle(self, tol: f64) -> Check {
        let asked = self.accuracy.map(|_| tol);
        Check { asked, accuracy: asked.filter(|_| self.status != Status::Unknown), ..self }
    }

    pub fn attained(&self) -> Option<(f64, bool)> {
        let own = self.status == Status::Unknown && self.asked.is_some() && self.quantity == Some(crate::units::Quantity::Length) && self.motion.is_none();
        match &self.evidence {
            Evidence::ClearanceSearch { verdict: Verdict::Unknown { attained: Some(a), .. }, .. } if own => Some((*a, self.unbounded)),
            Evidence::Empty(Proof { verdict: ink_kernel::query::Verdict::Unknown { attained: Some(a), .. }, .. }) if own => Some((*a, self.unbounded)),
            _ => None,
        }
    }
}

#[derive(Clone, Copy, Debug, Default)]
pub struct ClaimOptions {
    pub res: Option<f64>,
    pub accuracy: Option<f64>,
    pub beside: bool,
    pub in_pieces: bool,
}

#[derive(Clone, Debug)]
pub struct AssertResult {
    pub name: String,
    pub claim: String,
    pub source: String,
    pub declared_at: Option<String>,
    pub res: Option<(f64, ResBy)>,
    pub check: Check,
    pub ms: f64,
    pub cached: bool,
    pub terms: Vec<(String, f64)>,
    pub accuracy_by: Option<AccuracyBy>,
    pub at_witness: Vec<Vec<String>>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ResBy {
    Claim,
    Run,
}

pub fn claim_res(own: Option<f64>, run: Option<f64>) -> Option<(f64, ResBy)> {
    match (own, run) {
        (Some(c), Some(r)) if c < r => Some((c, ResBy::Claim)),
        (Some(c), None) => Some((c, ResBy::Claim)),
        (_, Some(r)) => Some((r, ResBy::Run)),
        (None, None) => None,
    }
}

#[derive(Clone, Debug)]
pub struct AssertReport {
    pub asserts: Vec<AssertResult>,
    pub imported_not_run: Option<usize>,
}

impl AssertReport {
    pub fn note(&self) -> Option<String> {
        assert_note(&self.asserts)
    }
}

pub(super) fn assert_note(asserts: &[AssertResult]) -> Option<String> {
    one_moment_note(&asserts.iter().filter_map(|a| Some((format!("claim {}", a.name), a.check.one_moment?))).collect::<Vec<_>>())
}
