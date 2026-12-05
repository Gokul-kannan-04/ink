//! Equations of motion in embedded coordinates (Kane); loops follow their solves (Wehage and Haug 1982).
//! Dormand-Prince 5(4) (Hairer I, II.5), switching to Radau IIA 5 (Hairer II, IV.8) when stiff, as LSODA.

mod following;
mod forces;
mod integrators;
pub(crate) mod linalg;
mod masses;
mod simulation;
mod stepping;
mod trajectory;
mod types;

pub use forces::accelerations;
pub use simulation::Simulation;
pub use trajectory::Trajectory;
pub use types::{Fail, Following, Layout, Ringing, Span, Springs, Stepped};

use crate::model::Model;
#[cfg(test)]
use std::sync::Mutex;

pub const TOLERANCE: f64 = 1e-8;

pub const DEVIATION: f64 = 1e-6;

/// Measured (1 kg released, Radau IIA vs closed form, 1 s): within 68 tolerances at 335 Hz, 11 at 50 Hz.
pub const RESOLVE: f64 = 1e-6;
pub const UNRESOLVED: f64 = 100.0;
pub const PER_STEP: f64 = 0.06;

pub const EQUATIONS: &str = "simulated forward from each (simulate X0 V0) at the span's start: the equations of motion in the mechanism's \
    coordinates (its inverse dynamics and generalized inertia at each state), each actuator moving a simulated coordinate supplying its (command \
    PATH EFFORT) clamped to its effort limits, or none";
pub const INTEGRATOR: &str = "Dormand and Prince's 5(4) pair with error control, switching to Radau IIA of order 5 (implicit) where its \
    stiffness test finds the motion stiff, and back once it is not";

pub const SPRINGS_METHOD: &str = "each joint its springs hold (the file reads a following error) stepped too, from where they hold it at rest at \
    the start, as its deviation from what the coordinates command, each spring pulling by its stretch, and the whole by Radau IIA throughout (an \
    explicit method's steps grow an undamped ringing near the tolerance)";

const MAX_STAGES: usize = 20_000;

#[cfg(test)]
static LIMIT_AFTER: Mutex<Vec<((f64, f64), usize)>> = Mutex::new(Vec::new());

#[cfg(test)]
pub(crate) struct LimitAfter((f64, f64));

#[cfg(test)]
impl LimitAfter {
    pub(crate) fn new(span: (f64, f64), stages: usize) -> LimitAfter {
        LIMIT_AFTER.lock().unwrap_or_else(std::sync::PoisonError::into_inner).push((span, stages));
        LimitAfter(span)
    }
}

#[cfg(test)]
impl Drop for LimitAfter {
    fn drop(&mut self) {
        LIMIT_AFTER.lock().unwrap_or_else(std::sync::PoisonError::into_inner).retain(|(s, _)| *s != self.0);
    }
}

fn out_of_time(span: (f64, f64), evaluations: usize) -> bool {
    #[cfg(test)]
    if let Some(&(_, n)) = LIMIT_AFTER.lock().unwrap_or_else(std::sync::PoisonError::into_inner).iter().find(|(s, _)| *s == span) {
        return evaluations >= n;
    }
    let _ = (span, evaluations);
    ink_kernel::stop::reached()
}

pub fn simulate(model: Model, span: (f64, f64), start: &[(f64, f64)]) -> Result<Trajectory, String> {
    let sim = Simulation::start(model, span, start)?;
    sim.reach(span.1, |_| ());
    Ok(sim.progress.into_inner().unwrap_or_else(std::sync::PoisonError::into_inner).traj)
}
