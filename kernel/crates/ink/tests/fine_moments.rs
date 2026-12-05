//! Separate binary because `ink::stop` sets a process-wide deadline.

use ink::lang::view::ModelView;
use ink::query::{self, Measured, Until};
use ink::tape::Tape;
use std::{f64::consts::PI, path::Path, sync::Arc};

#[test]
fn a_flanged_pulleys_moments_are_proven_without_more_boxes() {
    let src = r#"(import "std")
(body pulley (shape
  (subtract (min (move (cylinder-z 8 2) 0 0 -5) (cylinder-z 5 8) (move (cylinder-z 8 1) 0 0 4.5))
            (move (cylinder-z 2 20) 1.25 -0.75 0))))
(body ball (shape (sphere 10)))
"#;
    let doc = ink::load_str(src, "fine-moments", Path::new(".")).unwrap();
    let ctx = doc.ctx(&[], 0.0).unwrap();
    let mut view = ModelView::new(doc, ctx);
    let mut prepare = |name: &str| {
        let item = view.doc.items(name).unwrap().remove(0);
        let f = view.doc.placed_field(&item);
        let (lo, hi, _) = view.bounds(f).unwrap();
        (Arc::new(Tape::new(&view.doc.g, f)), lo, hi)
    };
    let (pulley, lo, hi) = prepare("pulley");
    let (ball, ball_lo, ball_hi) = prepare("ball");

    let a = 0.005;
    let m = query::integrate(&pulley, &[None, None], true, &view.ctx, lo, hi, Until::Moments(a));
    assert!(m.settled && m.sampled.is_none() && m.boxes < 1 << 16, "{m:?}");
    let cylinder = |radius: f64, h: f64, c: [f64; 3]| {
        let [x, y, z] = std::array::from_fn(|k| c[k] - m.about[k]);
        let v = PI * radius * radius * h;
        [1.0, x, y, z, x * x + radius * radius / 4.0, y * y + radius * radius / 4.0, z * z + h * h / 12.0, x * y, y * z, z * x].map(|q| v * q)
    };
    let bottom = cylinder(8.0, 2.0, [0.0, 0.0, -5.0]);
    let rim = cylinder(5.0, 8.0, [0.0; 3]);
    let top = cylinder(8.0, 1.0, [0.0, 0.0, 4.5]);
    let bore = cylinder(2.0, 11.0, [1.25, -0.75, -0.5]);
    let exact = std::array::from_fn(|k| bottom[k] + rim[k] + top[k] - bore[k]);
    encloses(&m, exact);
    let [v, _, _, _, xx, yy, zz, ..] = m.sums[..10] else { unreachable!() };
    let scales = [v, (v * xx).sqrt(), (v * yy).sqrt(), (v * zz).sqrt(), xx, yy, zz, (xx * yy).sqrt(), (yy * zz).sqrt(), (zz * xx).sqrt()];
    for (k, scale) in scales.into_iter().enumerate() {
        assert!(m.error(k) <= a * scale, "{k}: {m:?}");
    }

    let too_fine = query::integrate(&pulley, &[None], true, &view.ctx, lo, hi, Until::Moments(1e-7));
    assert!(!too_fine.settled && too_fine.sampled.is_some() && too_fine.boxes <= ink_kernel::integral::PASS_CELLS, "{too_fine:?}");
    encloses(&too_fine, exact);
    let too_fine = query::integrate(&ball, &[None], true, &view.ctx, ball_lo, ball_hi, Until::Moments(1e-7));
    assert!(!too_fine.settled && too_fine.sampled.is_some() && too_fine.boxes <= ink_kernel::integral::PASS_CELLS, "{too_fine:?}");
    let v = 4000.0 * PI / 3.0;
    let want_ball = [v, 0.0, 0.0, 0.0, 20.0 * v, 20.0 * v, 20.0 * v, 0.0, 0.0, 0.0];
    encloses(&too_fine, want_ball);

    ink::stop::at(1.0);
    let stopped = query::integrate(&pulley, &[None], true, &view.ctx, lo, hi, Until::Moments(a));
    assert!(stopped.boxes <= 2 && stopped.sampled.is_none() && stopped.why.as_deref().is_some_and(|why| why.contains("time limit passed")), "{stopped:?}");
    encloses(&stopped, exact);
}

fn encloses(m: &Measured, exact: [f64; 10]) {
    for (k, v) in exact.into_iter().enumerate() {
        assert!(m.lo[k] <= v && v <= m.hi[k] && m.lo[k] <= m.sums[k] && m.sums[k] <= m.hi[k], "{k}: {v}, {m:?}");
    }
}
