//! Separate binary because `ink::stop` sets a process-wide deadline.

mod common;

use ink::claims::{ClaimOptions, Status, moves, run_asserts};
use ink::eval::forked_count;

#[test]
fn moves_runs_nothing_past_the_time_limit() {
    let dir = common::Scratch::new("moves-stopped");
    ink::stop::at(1.0);
    let pool = rayon::ThreadPoolBuilder::new().num_threads(1).build().unwrap();
    let (moving, check, n) = pool.install(|| {
        let mut v = common::over_motion(&dir, &common::handed(16));
        let span = v.motion.expect("a motion");
        let claim = v.doc.asserts[0].claim.clone();
        let roots = v.doc.claim_roots(&claim);
        let before = forked_count();
        let moving = moves(&v, &roots, span);
        let a = run_asserts(&mut v, None, false, ClaimOptions::default()).unwrap();
        (moving, a.asserts[0].check.clone(), forked_count() - before)
    });
    assert!(moving && n == 0, "{n} forks");
    assert_eq!(check.status, Status::Unknown, "{check:?}");
}
