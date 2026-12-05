use crate::InkError;
use crate::frame::in_frame;
use crate::motion::Asked;
use crate::view::ModelView;
use crate::{Claim, Cmp, FormMetric, Measured, Placed, ReadError, RunOpts};
use ink_core::V3;
use ink_core::eval::{Ctx, eval_interval, eval_points};
use ink_core::graph::Var;
use ink_core::interval::{I, add_o};
use ink_core::tape::Tape;
use ink_kernel::query::{self, Verdict};
use ink_kernel::ranged::{self, Comparison, Proof, ValueSpan};
use ink_kernel::scope::At;
use std::sync::Arc;

pub use ink_kernel::progress::progress;

mod asking;
mod asserts;
mod convergence;
mod deciding;
mod estimate;
mod metric;
mod reads;
mod shape;
mod types;

pub use asking::*;
pub use asserts::*;
pub use convergence::*;
pub(crate) use deciding::*;
pub use estimate::*;
use metric::*;
pub use reads::*;
pub use shape::*;
pub use types::*;

#[cfg(test)]
mod tests;
