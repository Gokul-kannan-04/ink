//! Past the deadline every search stops and no answer is cached: it would hold what the stop left undecided.

use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};

static AT: AtomicU64 = AtomicU64::new(0);
static PASSED: AtomicBool = AtomicBool::new(false);
/// A search already in flight must still observe the stop, even if it returns after the scope ends.
static CLEARED: AtomicU64 = AtomicU64::new(0);

#[derive(Clone, Copy)]
pub struct Limit(Option<u64>);

impl Limit {
    pub const NEVER: Self = Self(None);

    pub fn current() -> Self {
        Self(Some(CLEARED.load(Ordering::Acquire)))
    }

    pub fn reached(self) -> bool {
        self.0.is_some_and(|started| reached() || CLEARED.load(Ordering::Acquire) != started)
    }
}

pub fn at(at: f64) {
    AT.store(at.to_bits(), Ordering::Relaxed);
}

#[derive(Clone, Copy, Debug, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct Stopped;

pub fn reached() -> bool {
    if PASSED.load(Ordering::Acquire) {
        return true;
    }
    let at = f64::from_bits(AT.load(Ordering::Relaxed));
    let passed = at > 0.0 && std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).is_ok_and(|d| d.as_secs_f64() >= at);
    if passed {
        PASSED.store(true, Ordering::Relaxed);
    }
    passed
}

pub fn within<T>(share: f64, f: impl FnOnce() -> T) -> (T, bool) {
    let limit = f64::from_bits(AT.load(Ordering::Relaxed));
    let now = || std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map_or(0.0, |d| d.as_secs_f64());
    if !(limit > 0.0) || reached() {
        return (f(), false);
    }
    AT.store((now() + share * (limit - now()).max(0.0)).to_bits(), Ordering::Relaxed);
    let out = f();
    AT.store(limit.to_bits(), Ordering::Relaxed);
    let own = PASSED.load(Ordering::Relaxed) && now() < limit;
    if own {
        CLEARED.fetch_add(1, Ordering::Release);
        PASSED.store(false, Ordering::Release);
    }
    (out, own)
}
