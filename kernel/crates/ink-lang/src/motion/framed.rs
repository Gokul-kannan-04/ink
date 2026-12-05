use super::*;

// Re-verifies moving-frame witnesses on world fields via outward-rounded intervals
// so float projection error cannot report a spurious world witness.
#[derive(Clone, Debug)]
pub(crate) struct Frame {
    world: [u32; 3],
    k: u32,
    span: (f64, f64),
    empty: u32,
    subset: bool,
    overlap: u32,
    a: u32,
    b: u32,
    d: f64,
    accuracy: f64,
    scope: Ctx,
    charge: f64,
}

const CONFIRM_SPLITS: u32 = 3;

impl Frame {
    pub(super) fn new(v: &mut ModelView, claim: &Claim, world: [u32; 3], k: u32, span: (f64, f64), accuracy: f64, charge: f64) -> Option<Frame> {
        let (a, b) = match *claim {
            Claim::Disjoint(a, b) | Claim::Clearance(a, b, _) | Claim::Touches(a, b) | Claim::Subset(a, b) | Claim::Overlaps(a, b) => (a, b),
            Claim::Empty(f) | Claim::Range(f) => (f, f),
            _ => return None,
        };
        let t = v.doc.g.var(Var::Param(k));
        let world = world.map(|n| v.doc.g.subst(n, &[(Var::T, t)]));
        let (a, b) = (v.doc.g.subst(a, &[(Var::T, t)]), v.doc.g.subst(b, &[(Var::T, t)]));
        let overlap = v.doc.g.max(a, b);
        let empty = match claim {
            Claim::Subset(..) => claims::subset_field(&mut v.doc.g, a, b),
            _ => overlap,
        };
        let d = match *claim {
            Claim::Clearance(_, _, d) => d,
            _ => accuracy,
        };
        let scope = if v.ctx.p_spans.get(k).is_some() { v.ctx.clone() } else { v.ctx.with_band(k, span) };
        Some(Frame { world, k, span, empty, subset: matches!(claim, Claim::Subset(..)), overlap, a, b, d, accuracy, scope, charge })
    }

    // Keep ranged params as point-spans rather than pinned floats to preserve outward real bounds.
    fn ctx(&self, params: &[(u32, f64)]) -> Ctx {
        let mut c = self.scope.clone();
        for &(k, x) in params {
            c.params[k as usize] = x;
        }
        c.t = c.params[self.k as usize];
        c.point()
    }

    fn t_of(&self, params: &[(u32, f64)]) -> f64 {
        params.iter().find(|x| x.0 == self.k).map_or(self.span.0, |x| x.1)
    }

    fn with_t(&self, params: &[(u32, f64)]) -> Vec<(u32, f64)> {
        let mut ps = params.to_vec();
        if !ps.iter().any(|p| p.0 == self.k) {
            ps.push((self.k, self.span.0));
        }
        ps
    }

    fn point(&self, v: &ModelView, c: &Ctx, p: V3) -> V3 {
        self.world.map(|n| ink_core::eval::eval_point(&Tape::new(&v.doc.g, n), c, p))
    }

    fn inside(tape: &Tape, c: &Ctx, b: [interval::I; 3], splits: u32) -> bool {
        let r = ink_core::eval::eval_interval(tape, c, b, None);
        if r.all_inside() {
            return true;
        }
        if splits == 0 || r.none_inside() || b.iter().all(|x| x.lo == x.hi) {
            return false;
        }
        (0..8).all(|m: usize| {
            let h: [interval::I; 3] = std::array::from_fn(|j| {
                let x = b[j];
                let mid = x.mid();
                if m >> j & 1 == 0 { interval::I::new(x.lo, mid) } else { interval::I::new(mid, x.hi) }
            });
            Frame::inside(tape, c, h, splits - 1)
        })
    }

    fn proof(&self, v: &ModelView, f: u32, p: ink_kernel::ranged::Proof) -> Option<ink_kernel::ranged::Proof> {
        use ink_kernel::{query::Verdict, ranged::Proof};
        let verdict = match p.verdict {
            Verdict::Disproven { witness, params, .. } => {
                let params = self.with_t(&params);
                let c = self.ctx(&params);
                let w = self.point(v, &c, witness);
                let tol = if self.charge > 0.0 { p.tol.max(self.accuracy) } else { p.tol };
                let cube = w.map(|x| if tol > 0.0 { interval::I::new((x - tol).next_down(), (x + tol).next_up()) } else { interval::I::point(x) });
                let tape = Tape::new(&v.doc.g, f);
                let shown = match self.subset && f == self.empty {
                    true => {
                        Frame::inside(&Tape::new(&v.doc.g, self.a), &c, cube, CONFIRM_SPLITS)
                            && ink_core::eval::eval_interval(&Tape::new(&v.doc.g, self.b), &c, cube, None).none_inside()
                    }
                    false => Frame::inside(&tape, &c, cube, CONFIRM_SPLITS),
                };
                if !shown {
                    return None;
                }
                Verdict::Disproven { witness: w, t: self.t_of(&params), value: ink_core::eval::eval_point(&tape, &c, w), params }
            }
            Verdict::Unknown { cells, volume, ended, attained, hunt, .. } => {
                Verdict::Unknown { cells, volume, ended, cell: None, attained: attained.map(|a| if self.charge > 0.0 { interval::add_up(a, self.charge) } else { a }), hunt }
            }
            o => o,
        };
        Some(Proof { verdict, ..p })
    }

    pub(super) fn held(&self, v: &ModelView, h: claims::Held) -> claims::Held {
        let claims::Held::ToAccuracy { near: Some((_, Some((p, at)))) } = h else { return h };
        let params = self.with_t(&at.params);
        let c = self.ctx(&params);
        let w = self.point(v, &c, p);
        let at = ink_kernel::scope::At { t: self.t_of(&params), params };
        match claims::Held::confirmed_at(false, [(w, at)], &Tape::new(&v.doc.g, self.empty), &c) {
            claims::Held::ToAccuracy { near: Some((_, None)) } => claims::Held::ToAccuracy { near: None },
            h => h,
        }
    }

    pub(super) fn confirmed(&self, v: &ModelView, e: Evidence) -> Option<Evidence> {
        use ink_kernel::query::Verdict;
        Some(match e {
            Evidence::Empty(p) => Evidence::Empty(self.proof(v, self.empty, p)?),
            Evidence::Overlaps(p, x) => Evidence::Overlaps(self.proof(v, self.overlap, p)?, x),
            Evidence::ClearanceSearch { verdict, pair, res } => {
                let (verdict, pair) = match verdict {
                    Verdict::Disproven { params, .. } => {
                        let params = self.with_t(&params);
                        let c = self.ctx(&params);
                        let (p, q) = pair?;
                        let (p, q) = (self.point(v, &c, p), self.point(v, &c, q));
                        let at = |f: u32, x: V3| Frame::inside(&Tape::new(&v.doc.g, f), &c, x.map(interval::I::point), 0);
                        let each = at(self.b, p) && at(self.a, q) || at(self.a, p) && at(self.b, q);
                        let value = ink_kernel::query::distance_up(p, q);
                        if !(each && value < self.d) {
                            return None;
                        }
                        (Verdict::Disproven { witness: p, t: self.t_of(&params), value, params }, Some((p, q)))
                    }
                    Verdict::Unknown { cells, volume, ended, attained, hunt, .. } => {
                        let attained = attained.map(|a| if self.charge > 0.0 { -interval::add_up(-a, self.charge) } else { a });
                        (Verdict::Unknown { cells, volume, ended, cell: None, attained, hunt }, None)
                    }
                    verdict => (verdict, pair),
                };
                Evidence::ClearanceSearch { verdict, pair, res }
            }
            Evidence::Touches { overlap, gap } => Evidence::Touches { overlap: Box::new(self.confirmed(v, *overlap)?), gap: Box::new(self.confirmed(v, *gap)?) },
            e => e,
        })
    }
}
