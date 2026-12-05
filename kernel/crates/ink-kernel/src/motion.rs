use crate::ranged::Status;
use ink_core::eval::{Ctx, Inputs, eval_interval_rates, eval_interval_rates_across, span_mid};
use ink_core::interval::I;
use ink_core::tape::Tape;

pub const MAX_STEPS: usize = 4096;

#[derive(Clone, Debug, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct Motion {
    pub status: Status,
    pub span: (f64, f64),
    pub steps: usize,
    pub t: Option<f64>,
    pub unchecked: Vec<(f64, f64)>,
    pub undecided: Vec<(f64, f64)>,
    pub loose: Vec<(f64, f64)>,
    #[serde(default)]
    pub stopped: usize,
}

impl Motion {
    pub fn none(status: Status, span: (f64, f64)) -> Motion {
        Motion { status, span, steps: 0, t: None, unchecked: Vec::new(), undecided: Vec::new(), loose: Vec::new(), stopped: 0 }
    }
}

fn over(ctx: &Ctx, s: (f64, f64)) -> Ctx {
    Ctx { t: span_mid(s), t_span: Some(s), ..ctx.clone() }
}

pub fn rate(tape: &Tape, ctx: &Ctx, b: [I; 3], s: (f64, f64)) -> Option<f64> {
    let (_, r) = eval_interval_rates(tape, &over(ctx, s), b, &Inputs { t: true, params: Vec::new() });
    let r = r.first().map_or(0.0, |r| ink_core::interval::mag(*r));
    r.is_finite().then_some(r)
}

pub fn still(tape: &Tape, ctx: &Ctx, b: [I; 3], s: (f64, f64)) -> bool {
    if crate::stop::reached() {
        return false;
    }
    let (_, r) = eval_interval_rates_across(tape, &over(ctx, s), b, &Inputs { t: true, params: Vec::new() });
    r.first().is_none_or(|r| ink_core::interval::mag(*r) == 0.0)
}
