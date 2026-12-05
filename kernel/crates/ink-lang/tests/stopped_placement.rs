use ink_lang::claims::{self, ClaimOptions, Status};
use ink_lang::view::ModelView;
use ink_lang::{Doc, Registry};
use std::path::Path;

static CORE: Registry = Registry::new(&[]);

#[test]
fn stopped_placement_certificate_falls_back_without_cache_pollution() {
    // SAFETY: single test binary; no ink work has started.
    unsafe { std::env::set_var("INK_NO_CACHE", "1") };
    ink_kernel::stop::at(4e9);

    let src = std::fs::read_to_string(concat!(env!("CARGO_MANIFEST_DIR"), "/../../tests/motion/cad-roller.ink")).unwrap();
    let doc = Doc::load_str_in(&CORE, &src, "cad-roller", Path::new("."), &[]).unwrap_or_else(|e| panic!("{e:?}"));
    let (ctx, _) = doc.ctx_at(&[], 0.0).unwrap();
    let mut v = ModelView::new(doc, ctx);
    v.set_motion(v.doc.t_span).unwrap();

    let (stopped, own) = ink_kernel::stop::within(0.0, || claims::run_asserts(&mut v, Some("clear"), false, ClaimOptions::default()).unwrap());
    assert!(own && !ink_kernel::stop::reached());
    let c = &stopped.asserts[0].check;
    assert!(!c.holds_guaranteed(), "stopped deadline must not yield a guaranteed hold: {c:?}");
    assert!(c.status == Status::Unknown || c.accuracy.is_none(), "{c:?}");

    let retried = claims::run_asserts(&mut v, None, false, ClaimOptions::default()).unwrap();
    let by: std::collections::HashMap<&str, &claims::Check> = retried.asserts.iter().map(|a| (a.name.as_str(), &a.check)).collect();
    for name in ["clear", "far"] {
        assert!(by[name].holds_guaranteed() && by[name].motion.as_ref().is_some_and(|m| m.ranged), "{name}: {:?}", by[name]);
    }
    assert!(by["hits"].status == Status::Fails && by["hits"].accuracy.is_some(), "{:?}", by["hits"]);
}
