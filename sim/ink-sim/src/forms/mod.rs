//! `(study ...)`: physics studies, their metrics and results.

use crate::eval::Ctx;
use crate::graph::{NodeId, Var};
use crate::lang::*;
use crate::sexp::{SK, Sexp};
use crate::{InkError, RESOLVED_RADIUS_CELLS, V3};

type R<T> = Result<T, InkError>;

mod measure;
mod outcome;
mod parts;
mod read;
mod solved;
mod study;

pub(crate) use self::read::read_study;
pub use self::{outcome::*, parts::*, solved::*, study::*};
