use super::*;

#[derive(Clone, Debug)]
pub struct Stepped {
    pub motion: Motion,
    pub bound: bool,
    pub ranged: bool,
    pub rigid: bool,
    pub step: Option<f64>,
    pub basis: Option<String>,
    pub left: Option<String>,
    pub left_answer: Option<Box<Check>>,
    pub between: Option<String>,
}

impl Stepped {
    pub fn unsettled(&self) -> Option<String> {
        let m = &self.motion;
        if self.between.is_none() && self.basis.is_some() && m.status == ink_kernel::ranged::Status::Unknown {
            let mut gaps: Vec<(f64, f64)> = m.unchecked.iter().chain(&m.loose).copied().collect();
            gaps.sort_by(|a, b| a.0.total_cmp(&b.0));
            return not_followed(MODEL_GAP, &gaps);
        }
        let between = self.between.as_ref()?;
        Some(match (self.left_answer.as_ref().is_some_and(|a| a.note == Some(claims::AT_ONE_VALUE)), &self.left) {
            (true, _) => format!(
                "{between}. A contact found at one moment says nothing of the next, so no step between them is shown: claim what can hold at every moment (a clearance, an overlap, disjoint, a value), or ask it at rest with why the motion can't change it"
            ),
            (false, Some(left)) => format!("{between}. There, {left}"),
            (false, None) => between.clone(),
        })
    }
    pub(super) fn of(motion: Motion, bound: bool, step: Option<f64>) -> Stepped {
        Stepped { motion, bound, ranged: false, rigid: false, step, basis: None, left: None, left_answer: None, between: None }
    }
    pub(crate) fn rigid(motion: Motion) -> Stepped {
        Stepped { rigid: true, ..Stepped::of(motion, true, None) }
    }
}

#[derive(Clone, Copy, Debug)]
pub(crate) struct ProvenBox {
    pub(crate) field: u32,
    pub(crate) span: (f64, f64),
    pub(crate) region: (V3, V3),
}

pub struct Search(pub(super) std::sync::Arc<Tape>, pub(super) Ctx, pub(super) (V3, V3), pub(super) ink_kernel::ranged::ProofOptions);

pub struct Upgrade {
    pub start: Box<dyn FnOnce(&mut ModelView) -> Result<Later, InkError>>,
}

pub enum Later {
    Now(Option<Check>),
    Wait(Search, Box<dyn FnOnce(&mut ModelView, Found) -> Result<Option<Check>, InkError>>),
}

pub type Found = ink_kernel::ranged::Proof;

impl Search {
    pub fn key(&self) -> Option<u128> {
        let Search(tape, ctx, (lo, hi), opts) = self;
        ink_kernel::ranged::prove_key(tape, None, ctx, *lo, *hi, opts)
    }

    pub fn run(&self) -> Found {
        let Search(tape, ctx, (lo, hi), opts) = self;
        ink_kernel::ranged::prove(tape, ctx, *lo, *hi, opts)
    }

    #[cfg(test)]
    pub(crate) fn region(&self) -> (V3, V3) {
        self.2
    }
}

pub enum Asked<T> {
    Done(T),
    Wait(Search, Box<dyn FnOnce(&mut ModelView, Found) -> Result<Asked<T>, InkError>>),
}

impl<T: 'static> Asked<T> {
    pub fn wait(mut self, v: &mut ModelView) -> Result<T, InkError> {
        loop {
            match self {
                Asked::Done(x) => return Ok(x),
                Asked::Wait(s, then) => self = then(v, s.run())?,
            }
        }
    }

    pub fn then<U: 'static>(self, v: &mut ModelView, f: impl FnOnce(&mut ModelView, T) -> Result<Asked<U>, InkError> + 'static) -> Result<Asked<U>, InkError> {
        match self {
            Asked::Done(x) => f(v, x),
            Asked::Wait(s, then) => Ok(Asked::Wait(s, Box::new(move |v, found| then(v, found)?.then(v, f)))),
        }
    }
}
