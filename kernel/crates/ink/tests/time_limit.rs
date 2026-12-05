//! Separate binary because `ink::stop` sets a process-wide deadline.

mod common;

use ink::lang::answer::check_json;
use ink::lang::claims::{ClaimOptions, check};
use ink::lang::view::ModelView;
use serde_json::Value as J;
use std::path::Path;

const MODEL: &str = r#"(import "std")
(def finned (min (move (box 40 20 4) 0 0 2) (move (box 40 4 30) 0 0 15) (move (box 0.5 8 10) 19 -6 9)))
(require walls (min-thickness finned > 0.8))
(require thin (min-thickness finned > 0.2))
"#;

const H: f64 = 1.2512;

fn answer(dir: &Path, cache: &str, res: f64, idx: usize) -> J {
    // SAFETY: one test in this binary, and no ink work runs meanwhile.
    unsafe { std::env::set_var("XDG_CACHE_HOME", dir.join(cache)) };
    let mut v = ModelView::load_in(ink::registry(), &dir.join("m.ink"), &[], 0.0).unwrap_or_else(|e| panic!("{e:?}"));
    let (c, b) = (v.doc.asserts[idx].claim.clone(), v.doc.asserts[idx].bound);
    let c = v.doc.claim_at(&c, b, &v.ctx);
    check_json(&check(&mut v, c, b, ClaimOptions { res: Some(res), ..Default::default() }).unwrap_or_else(|e| panic!("{e:?}")), &[])
}

#[test]
fn a_stopped_thickness_is_not_settled() {
    // SAFETY: one test in this binary, and no ink work has begun.
    unsafe { std::env::remove_var("INK_NO_CACHE") };
    let dir = common::Scratch::new("time-limit");
    std::fs::write(dir.join("m.ink"), MODEL).unwrap();
    let asked = answer(&dir, "a", H, 0);
    assert!(asked["status"] == "fails" && asked["value"].as_f64().is_some_and(|t| (t - 0.5).abs() < 1e-9), "{asked:#}");
    let coarser = answer(&dir, "b", 2.0 * H, 0);
    assert_eq!(coarser["status"], "holds", "{coarser:#}");
    ink::stop::at(1.0);
    let stopped = answer(&dir, "b", H, 0);
    assert!(
        stopped["status"] == "unknown"
            && stopped["value"].is_null()
            && stopped["res"] == H
            && stopped["unavailable"].as_str().is_some_and(|why| why.contains("the call's time limit passed")),
        "{stopped:#}"
    );
    let grid_stopped = answer(&dir, "a", H, 1);
    let text = grid_stopped.to_string();
    assert!(grid_stopped["status"] == "unknown" && text.contains("the call's time limit passed") && text.contains("timeout") && !text.contains("refine it"), "{grid_stopped:#}");
}
