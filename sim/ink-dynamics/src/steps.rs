use ink_core::eval::{Ctx, Inputs, eval_interval_rates, span_mid};
use ink_core::interval::{I, mag};
use ink_core::tape::Tape;

pub const START_STEPS: usize = 16;

pub const MAX_STEPS: usize = 4096;

pub fn rate(tape: &Tape, ctx: &Ctx, b: [I; 3], s: (f64, f64)) -> Option<f64> {
    let over = Ctx { t: span_mid(s), t_span: Some(s), ..ctx.clone() };
    let (_, r) = eval_interval_rates(tape, &over, b, &Inputs { t: true, params: Vec::new() });
    let r = r.first().map_or(0.0, |r| mag(*r));
    r.is_finite().then_some(r)
}

pub fn turn_back(mut lo: f64, mut hi: f64, falling: bool, rate: impl Fn(f64) -> f64) -> f64 {
    for _ in 0..60 {
        let mid = span_mid((lo, hi));
        if (rate(mid) < 0.0) == falling {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    span_mid((lo, hi))
}
