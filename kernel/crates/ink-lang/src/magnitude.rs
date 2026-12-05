use super::*;
use ink_core::interval::I;
use ink_kernel::ranged::{Cmp, Comparison, ProofOptions, Status, value_span};

#[derive(Clone, Copy, Debug)]
pub struct Magnitude {
    pub name: &'static str,
    pub range: (f64, f64),
    pub strict: bool,
    pub zero: bool,
    pub why: fn(f64) -> String,
}

impl Magnitude {
    pub(super) fn covers(self, v: I) -> bool {
        let (lo, hi) = self.range;
        (self.zero && v == I::point(0.0)) || if self.strict { lo < v.lo && v.hi < hi } else { lo <= v.lo && v.hi <= hi }
    }

    pub(super) fn expected(self) -> String {
        let (a, b) = self.range;
        if self.strict {
            format!("({a}, {b})")
        } else if self.zero {
            format!("{a}..{b} or zero")
        } else {
            format!("{a}..{b}")
        }
    }

    pub fn error(self, v: f64) -> Option<String> {
        (!self.covers(I::point(v))).then(|| format!("{} ({} = {v}, expected {})", (self.why)(v), self.name, self.expected()))
    }

    fn margin(self, g: &mut Graph, f: NodeId) -> NodeId {
        let (lo, hi) = (g.constant(if self.zero { 0.0 } else { self.range.0 }), g.constant(self.range.1));
        let (above, below) = (g.sub(f, lo), g.sub(hi, f));
        g.min(above, below)
    }
}

pub(super) struct Guard {
    rule: Magnitude,
    field: NodeId,
    margin: NodeId,
    material: Option<(NodeId, NodeId)>,
    density_regions: Option<(NodeId, NodeId)>,
    at: InkError,
}

impl Doc {
    pub(super) fn guard_magnitude(&mut self, at: &Sexp, field: NodeId, shape: Option<NodeId>, rule: Magnitude) -> R<()> {
        if let Some(guard) = self.make_guard(self.err(at, ""), field, shape, rule)? {
            self.magnitudes.push(guard);
        }
        Ok(())
    }

    pub fn check_density_attribute(&mut self, key: &str, who: &str, attrs: &[(String, Value)], shape: NodeId, field: NodeId, ctx: &Ctx) -> R<()> {
        let site = format!("--density {key} on {who}");
        if let Some((_, Value::Field(_, Some(s)))) = attrs.iter().find(|(name, _)| name == key)
            && let Some(why) = s.misfit(Quantity::Density, &site)
        {
            return Err(InkError::msg(why));
        }
        let at = InkError::msg(&site);
        let guard = self.make_guard(at, field, Some(shape), materials::DENSITY).map_err(|e| InkError::msg(format!("{site}: {}", e.message)))?;
        if let Some(why) = guard.and_then(|g| g.refusal(self, ctx)) {
            return Err(InkError::msg(format!("{site}: {why}")));
        }
        Ok(())
    }

    fn make_guard(&mut self, at: InkError, field: NodeId, shape: Option<NodeId>, rule: Magnitude) -> R<Option<Guard>> {
        if let Some(v) = self.g.as_const(field) {
            return rule.error(v).map_or(Ok(None), |message| Err(InkError { message, ..at }));
        }
        let spatial = self.g.value_depends_on(field, |v| matches!(v, Var::X | Var::Y | Var::Z));
        let margin = rule.margin(&mut self.g, field);
        let material = if spatial {
            let shape = shape.ok_or_else(|| InkError { message: format!("{} must be a scalar", rule.name), ..at.clone() })?;
            // Material is the open set shape < 0: for an open interval a zero margin also violates.
            let violation = if rule.strict {
                let inside = self.g.neg(margin);
                let (valid, invalid) = (self.g.constant(1.0), self.g.constant(-1.0));
                self.g.select(inside, valid, invalid)
            } else {
                margin
            };
            Some((shape, self.g.max(shape, violation)))
        } else {
            None
        };
        let density_regions = material.filter(|_| rule.zero).map(|(shape, _)| {
            let floor = self.g.constant(rule.range.0);
            let above = self.g.sub(field, floor);
            let (outside, inside) = (self.g.constant(1.0), self.g.constant(-1.0));
            let reaches = self.g.select(above, outside, inside);
            let neg = self.g.neg(field);
            (self.g.max(shape, reaches), self.g.max(shape, neg))
        });
        Ok(Some(Guard { rule, field, margin, material, density_regions, at }))
    }

    pub(super) fn check_magnitudes(&self, ctx: &Ctx, motion: Option<(f64, f64)>, failed: &[usize], at_load: bool, roots: Option<&[NodeId]>) -> R<()> {
        if self.magnitudes.is_empty() {
            return Ok(());
        }
        let read = roots.map(|roots| {
            let mut fields = roots.to_vec();
            for i in self.solves_read(roots) {
                fields.extend(self.form_inputs(&self.ext[self.solves[i].ext]));
            }
            let mut read: HashSet<_> = self.g.reachable(&fields).into_iter().collect();
            loop {
                let placed = self.placed_fields.iter().map(|(&(f, _), &w)| (f, w));
                let originals: Vec<_> = placed.chain(self.warped.iter().copied()).filter_map(|(f, w)| (read.contains(&w) && !read.contains(&f)).then_some(f)).collect();
                if originals.is_empty() {
                    break;
                }
                read.extend(self.g.reachable(&originals));
            }
            read
        });
        for guard in &self.magnitudes {
            if read.as_ref().is_some_and(|read| !read.contains(&guard.field)) {
                continue;
            }
            let roots: Vec<_> = std::iter::once(guard.field).chain(guard.material.map(|(shape, _)| shape)).collect();
            let solves = self.solves_read(&roots);
            if solves.iter().any(|i| failed.contains(i) || (!self.provided_always(*i) && self.solves[*i].owns.iter().any(|&k| !ctx.params[k].is_finite()))) {
                continue;
            }
            let on_t = solves.iter().any(|&i| self.solves[i].on_t) || roots.iter().any(|&f| self.g.depends_on(f, |v| v == Var::T));
            if at_load && on_t {
                continue;
            }
            let over = motion.filter(|_| on_t).map(|span| Ctx { t_span: Some(span), t: eval::span_mid(span), ..ctx.clone() });
            let ctx = over.as_ref().unwrap_or(ctx);
            if motion.is_some() && solves.iter().any(|&i| self.solves[i].on_t && self.solves[i].owns.iter().any(|&k| !ctx.p_spans.is_derived(k as u32))) {
                continue;
            }
            if let Some(message) = guard.refusal(self, ctx) {
                return Err(InkError { message, ..guard.at.clone() });
            }
        }
        Ok(())
    }
}

impl Guard {
    fn refusal(&self, doc: &Doc, ctx: &Ctx) -> Option<String> {
        let why = self.outside(doc, ctx)?;
        let inputs: Vec<_> = doc
            .params_read(&[self.field])
            .into_iter()
            .map(|k| {
                let name = &doc.params[k].name;
                match ctx.p_spans.get(k as u32) {
                    Some((lo, hi)) => format!("{name}={lo}..{hi}"),
                    None => format!("{name}={}", ctx.params[k]),
                }
            })
            .collect();
        let message = if inputs.is_empty() { why } else { format!("{why} (from {})", inputs.join(", ")) };
        Some(message)
    }

    fn outside(&self, doc: &Doc, ctx: &Ctx) -> Option<String> {
        let field = Tape::new(&doc.g, self.field);
        let b = [if self.material.is_some() { I::ENTIRE } else { I::point(0.0) }; 3];
        let mut range = eval::eval_interval_scope(&field, ctx, b, None);
        if self.rule.covers(range) {
            return None;
        }
        if range.lo == range.hi {
            return self.rule.error(range.lo);
        }
        let margin = Tape::new(&doc.g, self.margin);
        let cmp = Comparison::exact(if self.rule.strict { Cmp::Gt } else { Cmp::Ge }, 0.0);
        let opts = ProofOptions { res: None, finest: 0.0, depth: ink_kernel::scope::PARAM_SPLITS, tol: 0.0, boxes: ink_kernel::query::BOXES };
        let envelope = cmp.holds_on(eval::eval_interval_cases(&margin, ctx, b));
        if let Some((shape, violation)) = self.material {
            if envelope && !self.rule.zero {
                return None;
            }
            let reach = doc.reach(shape, ctx);
            let tape = |f| std::sync::Arc::new(Tape::new(&doc.g, f));
            if !reach.whole
                && envelope
                && range.hi >= self.rule.range.0
                && let Some((reaches, _)) = self.density_regions
                && has_unbounded_density_witness(&tape(reaches), ctx, doc, &reach)
            {
                return None;
            }
            if reach.whole {
                let (lo, hi, _) = query::bounds_quick(&tape(shape), ctx, reach.lo, reach.hi)?;
                let b = std::array::from_fn(|k| I::new(lo[k], hi[k]));
                range = eval::eval_interval_cases(&field, ctx, b);
                if self.rule.covers(range) {
                    return None;
                }
                let empty = |f| query::prove_empty(&tape(f), ctx, lo, hi, None, doc.finest(), 0.0);
                if envelope || cmp.holds_on(eval::eval_interval_cases(&margin, ctx, b)) || empty(violation).exact() {
                    match self.density_regions {
                        None => return None,
                        Some((reaches, positive)) if (range.hi >= self.rule.range.0 && empty(reaches).disproven()) || empty(positive).exact() => return None,
                        _ => {}
                    }
                }
            }
        } else {
            let status = |field: &Tape, cmp| value_span(field, ctx, [0.0; 3], cmp, &opts).status;
            if (envelope || status(&margin, cmp) == Status::Proven)
                && (!self.rule.zero
                    || status(&field, Comparison::exact(Cmp::Lt, self.rule.range.0)) == Status::Disproven
                    || status(&field, Comparison::exact(Cmp::Le, 0.0)) == Status::Proven)
            {
                return None;
            }
        }
        let peak = if self.rule.zero { " (the positive lower limit applies to the peak)" } else { "" };
        Some(format!(
            "{} has field bounds {}..{}; expected {}{peak}. Check the expression and write its inputs in the documented units",
            self.rule.name,
            range.lo,
            range.hi,
            self.rule.expected()
        ))
    }
}

const UNBOUNDED_WITNESS_BOXES: usize = 4096;

fn has_unbounded_density_witness(reaches: &std::sync::Arc<Tape>, ctx: &Ctx, doc: &Doc, reach: &Reach) -> bool {
    let finest = doc.finest();
    let probe = |lo: V3, hi: V3, boxes: usize| {
        let floor = finest.max(query::max_extent(lo, hi) * 1e-6);
        query::prove_empty_within(reaches, None, ctx, lo, hi, None, floor, 0.0, boxes)
    };
    let max_half = match query::extent(reaches, ctx, doc.domain()) {
        query::Extent::Empty | query::Extent::Stopped => return false,
        query::Extent::Bounded(lo, hi) => {
            let proof = probe(lo, hi, query::BOXES);
            if proof.disproven() {
                return true;
            }
            if proof.exact() {
                return false;
            }
            (0..3).map(|k| lo[k].abs().max(hi[k].abs())).fold(0.0f64, f64::max).min(query::REACH)
        }
        query::Extent::Unbounded => query::REACH,
    };
    if query::prove_empty(reaches, ctx, reach.lo, reach.hi, None, finest, 0.0).disproven() {
        return true;
    }
    let limit = ink_kernel::stop::Limit::current();
    let mut half = (0..3).map(|k| reach.lo[k].abs().max(reach.hi[k].abs())).fold(0.0f64, f64::max).max(500.0);
    while half < max_half && !limit.reached() {
        half = (half * 8.0).min(max_half);
        if probe([-half; 3], [half; 3], UNBOUNDED_WITNESS_BOXES).disproven() {
            return true;
        }
    }
    false
}

#[cfg(test)]
mod tests {
    use super::*;

    static CORE: Registry = Registry::new(&[]);

    fn load_ok(src: &str) -> R<Doc> {
        Doc::load_str_in(&CORE, src, "density.ink", std::path::Path::new("."), &[])
    }

    #[test]
    fn unbounded_body_density_witness_settles_near_and_distant_peaks_and_refuses_invalid() {
        load_ok("(body sheet (shape (- x 1)) (attr density (select (- 200 y) 0.001g/mm3 0)))").unwrap_or_else(|e| panic!("near peak: {e:?}"));
        load_ok("(body sheet (shape (- x 1)) (attr density (select (- 2000 y) 0.001g/mm3 0)))").unwrap_or_else(|e| panic!("2m peak: {e:?}"));
        load_ok("(body sheet (shape (- x 1)) (attr density (select (- 50000 y) 0.001g/mm3 0)))").unwrap_or_else(|e| panic!("50m peak: {e:?}"));
        load_ok("(body sheet (shape (- x 1)) (attr density (select (- (+ (* x x) (* (- y 50000) (- y 50000)) (* z z)) 1) 0.001g/mm3 0)))")
            .unwrap_or_else(|e| panic!("localized 50m peak: {e:?}"));
        load_ok(
            "(body sheet (shape (- x 1)) (attr density (select (min \
                (- (+ (* (+ x 0.37) (+ x 0.37)) (* (- y 1.23) (- y 1.23)) (* (- z 0.66) (- z 0.66))) 0.0025) \
                (- (+ (* (+ x 0.17) (+ x 0.17)) (* (- y 8000000.38) (- y 8000000.38)) (* (- z 0.85) (- z 0.85))) 0.0025)) \
            0.001g/mm3 0)))",
        )
        .unwrap_or_else(|e| panic!("two distant tiny spheres: {e:?}"));

        let refuses_range = |src: &str, why: &str| {
            let err = load_ok(src).err().unwrap_or_else(|| panic!("{why}: unexpectedly accepted"));
            assert!(err.message.contains("density (g/mm^3)") && err.message.contains("0.00000005..0.023"), "{why}: unexpected error: {}", err.message);
        };
        refuses_range("(body sheet (shape (- x 1)) (attr density (select (- 2000 y) 0.001g/mm3 -0.001g/mm3)))", "negative density");
        refuses_range("(body sheet (shape (- x 1)) (attr density (select (- 2000 y) 0.05g/mm3 0)))", "over-range density");
        refuses_range("(body sheet (shape (- x 1)) (attr density (select (- 2000 y) 1e-12g/mm3 0)))", "sub-floor density");
        refuses_range("(body sheet (shape (- x 1)) (attr density (select (- 1 x) 0.001g/mm3 0)))", "peak only outside material");
        load_ok("(body sheet (shape (- x 1)) (attr density 0))").unwrap_or_else(|e| panic!("zero const: {e:?}"));
        load_ok("(body sheet (shape (- x 1)) (attr density (select (- 2000 y) 0g/mm3 0)))").unwrap_or_else(|e| panic!("zero select: {e:?}"));
    }
}
