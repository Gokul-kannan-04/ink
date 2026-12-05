//! A thread waiting in rayon runs other queued work on its stack, so nothing that may wait in rayon
//! runs under a lock or in an initialiser: compute outside, then publish.

use std::sync::OnceLock;

/// `f` must give the same answer wherever it runs: a race costs the work twice, not a wait.
pub fn get_or_compute<T>(cell: &OnceLock<T>, f: impl FnOnce() -> T) -> &T {
    if let Some(v) = cell.get() {
        return v;
    }
    let v = f();
    cell.get_or_init(|| v)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::atomic::{AtomicBool, Ordering::SeqCst};
    use std::sync::mpsc;
    use std::time::Duration;

    fn within<T: Send + 'static>(secs: u64, ask: impl FnOnce() -> T + Send + 'static) -> Option<T> {
        let (tx, rx) = mpsc::channel();
        std::thread::spawn(move || _ = tx.send(ask()));
        rx.recv_timeout(Duration::from_secs(secs)).ok()
    }

    #[test]
    fn work_run_inside_a_computation_may_ask_for_its_cell() {
        static CELL: OnceLock<u32> = OnceLock::new();
        let got = within(30, || *get_or_compute(&CELL, || get_or_compute(&CELL, || 7) + 1));
        assert_eq!(got, Some(7), "the inner computation's value is published first, and read by both");
    }

    #[test]
    fn a_computation_may_wait_for_work_that_asks_for_its_cell() {
        fn ask(inside: bool) -> u32 {
            let cell: &'static OnceLock<u32> = Box::leak(Box::new(OnceLock::new()));
            let pool = rayon::ThreadPoolBuilder::new().num_threads(2).build().unwrap();
            let begun: &'static AtomicBool = Box::leak(Box::new(AtomicBool::new(false)));
            let compute = move || {
                let (_, b) = rayon::join(
                    || {
                        while !begun.load(SeqCst) {
                            std::thread::yield_now();
                        }
                    },
                    || {
                        begun.store(true, SeqCst);
                        match inside {
                            true => *cell.get_or_init(|| 5),
                            false => *get_or_compute(cell, || 5),
                        }
                    },
                );
                b
            };
            pool.install(|| match inside {
                true => *cell.get_or_init(compute),
                false => *get_or_compute(cell, compute),
            })
        }
        assert_eq!(within(30, || ask(false)), Some(5));
        assert_eq!(within(2, || ask(true)), None, "get_or_init with a join inside should deadlock in a pool of two");
    }
}
