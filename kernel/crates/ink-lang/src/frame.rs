use crate::Placed;
use crate::view::ModelView;
use ink_core::graph::Var;
use ink_core::interval::{self, I};
use ink_core::tape::Tape;

pub(crate) struct InFrame {
    pub shape: u32,
    pub gs: Vec<Option<u32>>,
    pub inv_det: I,
}

pub(crate) fn in_frame(v: &mut ModelView, f: &Placed, gs: &[Option<u32>]) -> Option<InFrame> {
    use ink_core::graph::BinOp;
    // An entry past the floats over the scope (a move by e^1000) places nothing.
    let finite = |n: u32| {
        let x = ink_core::eval::eval_interval(&Tape::new(&v.doc.g, n), &v.ctx, [I::ENTIRE; 3], None);
        x.lo.is_finite() && x.hi.is_finite()
    };
    if !f.at.r.iter().flatten().chain(&f.at.t).all(|&n| finite(n)) {
        return None;
    }
    let turn = ink_kernel::rigid::turn_bounds(&v.doc.g, &f.at.r, &v.ctx)?;
    let det = match turn.det {
        d if d.lo > 0.0 => d,
        d if d.hi < 0.0 => I::new(-d.hi, -d.lo),
        _ => return None,
    };
    let slack = turn.slack()?;
    let inv_det = interval::bin(BinOp::Div, I::point(1.0), det).0;
    if !(inv_det.lo > 0.0 && inv_det.hi.is_finite()) {
        return None;
    }
    if slack > 1e-9 && gs.iter().flatten().any(|&g| v.doc.g.depends_on(g, |x| matches!(x, Var::X | Var::Y | Var::Z))) {
        return None;
    }
    let mut entry = |n: u32| match ink_kernel::rigid::constant_over(&v.doc.g, n, &v.ctx) {
        Some(c) => v.doc.g.constant(c),
        None => n,
    };
    let (r, t) = (f.at.r.map(|row| row.map(&mut entry)), f.at.t.map(&mut entry));
    let g = &mut v.doc.g;
    let p = [Var::X, Var::Y, Var::Z].map(|x| g.var(x));
    let map: Vec<(Var, u32)> = [Var::X, Var::Y, Var::Z]
        .into_iter()
        .enumerate()
        .map(|(i, x)| {
            let mut e = t[i];
            for (k, &pk) in p.iter().enumerate() {
                let m = g.mul(r[i][k], pk);
                e = g.add(e, m);
            }
            (x, e)
        })
        .collect();
    let gs = gs.iter().map(|h| h.map(|h| g.subst(h, &map))).collect();
    Some(InFrame { shape: f.shape, gs, inv_det })
}
