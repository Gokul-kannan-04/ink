use super::*;

impl Doc {
    pub(super) fn state_claim(&mut self, form: &Sexp, name: &Sexp, claim: &Sexp, options: &[Sexp]) -> R<()> {
        let n = self.public(&self.name_of(name)?);
        if self.asserts.iter().any(|a| a.name == n) {
            return Err(self.err(name, format!("requirement '{n}' already exists")));
        }
        let (c, bound) = self.claim(claim)?;
        let (res, tol) = self.assert_options(&c, options)?;
        let quantity = self.accuracy_quantity(&c);
        self.asserts.push(AssertDef {
            name: n,
            claim: c,
            text: claim.to_string(),
            bound,
            res,
            accuracy: tol,
            quantity,
            file: self.file.clone(),
            scope: self.scope,
            line: form.line,
            terms: Vec::new(),
            fixed: Vec::new(),
        });
        Ok(())
    }

    fn assert_options(&mut self, c: &Claim, options: &[Sexp]) -> R<(Option<f64>, Option<f64>)> {
        const USAGE: &str = "a claim's options: (res r), the cell size the claim needs; (accuracy x), the accuracy it is checked to";
        let mut res = None;
        let mut accuracy = None;
        for o in options {
            match o.list() {
                Some([head, _]) if head.sym() == Some("accuracy") => {
                    if accuracy.is_some() {
                        return Err(self.err(o, "a requirement has more than one (accuracy ...)"));
                    }
                    if c.accuracy() == Accuracy::Exact {
                        return Err(self.err_hint(
                            o,
                            "this claim is decided exactly, and has no accuracy to state",
                            Some("a point claim is decided by its sign there, and a range compares values exactly. Write any slack into its bounds".into()),
                        ));
                    }
                    let q = self.accuracy_quantity(c);
                    accuracy = Some(self.accuracy_clause(o, q, &mut Vec::new())?);
                }
                Some([head, r]) if head.sym() == Some("res") => {
                    if res.is_some() {
                        return Err(self.err(o, "a requirement has more than one (res ...)"));
                    }
                    if matches!(c, Claim::Metric { metric, .. } if metric.shape.is_none()) {
                        return Err(self.err_hint(
                            o,
                            "(res r) is the cell size of a geometry claim, and this claim is not checked on cells",
                            Some("a package form's metric is solved at its form's own (res ...)".into()),
                        ));
                    }
                    let f = self.field_of(r, Quantity::Length, "res", &mut Vec::new())?;
                    let h = self.g.as_const(f).ok_or_else(|| self.err(r, "expected a constant number"))?;
                    res = Some(self.check_cell(r, h)?);
                }
                Some([head, _]) if head.sym() == Some("tol") => {
                    return Err(self.err_hint(o, "(tol ...) is a param's tolerance. A claim states its accuracy: (accuracy x)", Some(USAGE.into())));
                }
                _ => return Err(self.err_hint(o, format!("unknown requirement option {o}"), Some(USAGE.into()))),
            }
        }
        Ok((res, accuracy))
    }

    pub fn shape_accuracy(&self, c: &Claim) -> bool {
        matches!(c, Claim::Metric { metric, .. } if metric.shape.is_some() && self.registry.shape_accuracy(metric.metric))
    }

    pub fn accuracy_quantity(&self, c: &Claim) -> Option<Quantity> {
        match c {
            _ if c.accuracy_is_length() || self.shape_accuracy(c) => Some(Quantity::Length),
            Claim::Metric { metric, .. } => self.registry.metric_quantity(metric.metric),
            _ => None,
        }
    }

    pub(super) fn accuracy_clause(&mut self, o: &Sexp, q: Option<Quantity>, env: &mut Env) -> R<f64> {
        const HINT: &str = "(accuracy x): how far the claim's answer may be off, in its units";
        let x = match o.list() {
            Some([head, x]) if head.sym() == Some("accuracy") => x,
            Some([head, _]) if head.sym() == Some("tol") => {
                return Err(self.err_hint(o, "(tol ...) is a param's tolerance. A claim states its accuracy instead", Some(HINT.into())));
            }
            _ => return Err(self.err_hint(o, format!("expected (accuracy x), not {o}"), Some(HINT.into()))),
        };
        let mut v = self.eval(x, env)?;
        if let Some(q) = q {
            self.fits(&mut v, x, q, "accuracy")?;
        }
        self.fits_change(&v, x, "an accuracy")?;
        let f = self.as_field(v, x)?;
        let t = self.g.as_const(f).ok_or_else(|| self.err(x, "expected a constant number"))?;
        if !(t > 0.0 && t.is_finite()) {
            return Err(self.err(x, format!("(accuracy x) expects an accuracy above 0 and finite, got {t}")));
        }
        Ok(t)
    }

    pub(super) fn claim(&mut self, c: &Sexp) -> R<(Claim, Option<NodeId>)> {
        let claim = self.claim_parse(c);
        let bound = self.bound.take();
        Ok((claim?, bound))
    }

    fn claim_parse(&mut self, c: &Sexp) -> R<Claim> {
        let usage = format!(
            "claims: (empty f) (disjoint a b) (subset a b) (within f (x0 y0 z0) (x1 y1 z1)) \
             (clearance a b d) (touches a b) (range f lo hi region) (volume f <|<=|>|>= v) \
             (value expr < v) (overlaps a b) (integral target g <|<=|>|>= v) \
             (mean target h [(weight w)] <|<=|>|>= v), and a package's metric of a form or a shape, (metric form <|<=|>|>= v [(of NAME)] [(excluding KEY ...)]): {}",
            self.registry.metrics()
        );
        let (head, a) = c.head_args().ok_or_else(|| self.err_hint(c, "a claim must be a list", Some(usage.clone())))?;
        let env = &mut Vec::new();
        let bad = |d: &Doc| d.err_hint(c, format!("malformed claim '{head}'"), Some(usage.clone()));
        const BOUND: &str = "a claim's bound must be a number (constants and params), not a field of x y z or t";
        Ok(match (head, a) {
            ("empty", [f]) => match self.eval(f, env)? {
                Value::Print(p) => Claim::Print(p),
                value => Claim::Empty(self.as_field(value, f)?),
            },
            ("overlaps", [p, q]) => match (self.shape_or_point(p, env)?, self.shape_or_point(q, env)?) {
                (Ok(p), Ok(q)) => Claim::Overlaps(p, q),
                (Err(at), Ok(f)) | (Ok(f), Err(at)) => Claim::Point { f, at, inside: true },
                (Err(_), Err(_)) => return Err(self.err(c, "overlaps takes a shape and a shape or a point, not two points")),
            },
            ("touches", [p, q]) => {
                let (p, q) = (self.field(p, env)?, self.field(q, env)?);
                Claim::Touches(p, q)
            }
            ("value", [f, op, v]) => {
                let (value, bound) = (self.eval(f, env)?, self.eval(v, env)?);
                if matches!((&value, &bound), (Value::Field(..), Value::Field(..))) {
                    self.one_said("value", &[value.clone(), bound.clone()], c)?;
                }
                let f = self.as_field(value, f)?;
                if self.g.depends_on(f, |v| matches!(v, Var::X | Var::Y | Var::Z)) {
                    return Err(self.err(c, "value claims take numbers (params, t), not fields of x y z"));
                }
                let cmp = self.cmp_of(op)?;
                let b = self.as_field(bound, v)?;
                let bound_node = b;
                let b = self.claim_bound(b).ok_or_else(|| self.err(c, BOUND))?;
                self.value_bounds.insert((f, b.to_bits()), bound_node);
                Claim::Value(f, cmp, b)
            }
            ("disjoint", [p, q]) => match (self.eval(p, env)?, self.eval(q, env)?) {
                (Value::Print(pr), Value::Field(r, _)) | (Value::Field(r, _), Value::Print(pr)) if pr.bridge.is_none() => Claim::Print(pr.clipped(&mut self.g, r)),
                (Value::Point(at), Value::Field(f, _)) | (Value::Field(f, _), Value::Point(at)) => Claim::Point { f, at, inside: false },
                (Value::Point(_), Value::Point(_)) => return Err(self.err(c, "disjoint takes a shape and a shape or a point, not two points")),
                (vp, vq) => Claim::Disjoint(self.as_field(vp, p)?, self.as_field(vq, q)?),
            },
            ("subset", [p, q]) => match (self.eval(p, env)?, self.field(q, env)?) {
                (Value::Print(pr), r) if pr.bridge.is_none() => Claim::Print(pr.excluded(&mut self.g, r)),
                (Value::Point(at), f) => Claim::Point { f, at, inside: true },
                (vp, r) => Claim::Subset(self.as_field(vp, p)?, r),
            },
            ("within", [f, lo, hi]) => {
                let f = self.field(f, env)?;
                let (lo, hi) = (self.corner(lo)?, self.corner(hi)?);
                let b = self.box_nodes(lo, hi);
                Claim::Subset(f, b)
            }
            ("clearance", [p, q, d]) => {
                let (p, q) = (self.field(p, env)?, self.field(q, env)?);
                let d = self.field_of(d, Quantity::Length, "clearance", env)?;
                let d = self.claim_bound(d).ok_or_else(|| self.err(c, "clearance distance must be a number (constants and params), not a field"))?;
                Claim::Clearance(p, q, d)
            }
            ("range", [f, lo, hi, region]) => {
                let (f, lo, hi, region) = (self.field(f, env)?, self.field(lo, env)?, self.field(hi, env)?, self.field(region, env)?);
                let below = self.g.bin_real(BinOp::Sub, f, lo);
                let above = self.g.bin_real(BinOp::Sub, hi, f);
                let violation = self.g.min(below, above);
                Claim::Range(self.g.max(region, violation))
            }
            ("volume", [f, op, v]) => {
                let f = self.field(f, env)?;
                let cmp = self.cmp_of(op)?;
                let v = self.field_of(v, Quantity::Volume, "volume", env)?;
                let bound = self.claim_bound(v).ok_or_else(|| self.err(c, BOUND))?;
                let one = self.g.constant(1.0);
                Claim::Integral { parts: vec![(f, vec![one])], frames: vec![None], cmp, bound }
            }
            ("integral", [target, g, op, v]) => {
                let (parts, frames) = self.integrands(target, &[g], env)?;
                let cmp = self.cmp_of(op)?;
                let v = self.field(v, env)?;
                let bound = self.claim_bound(v).ok_or_else(|| self.err(c, BOUND))?;
                Claim::Integral { parts: parts.into_iter().map(|(s, mut g)| (s, g.remove(0))).collect(), frames, cmp, bound }
            }
            ("mean", [target, h, rest @ ..]) if matches!(rest.len(), 2 | 3) => {
                let (w, op, v) = match rest {
                    [op, v] => (None, op, v),
                    [w, op, v] => match w.list() {
                        Some([head, w]) if head.sym() == Some("weight") => (Some(w), op, v),
                        _ => {
                            return Err(self.err_hint(
                                w,
                                "expected (weight w)",
                                Some("(mean target h (weight w) < v): the mean of h weighted by w, e.g. (weight (attr density)) for the centre of mass".into()),
                            ));
                        }
                    },
                    _ => unreachable!(),
                };
                let one = Sexp { k: SK::Num(1.0, None, None), ..h.clone() };
                let (parts, frames) = self.integrands(target, &[w.unwrap_or(&one), h], env)?;
                if parts.iter().any(|(_, f)| f[0].len() != 1) {
                    return Err(self.err(c, "a mean's weight is one field"));
                }
                let cmp = self.cmp_of(op)?;
                let v = self.field(v, env)?;
                let bound = self.claim_bound(v).ok_or_else(|| self.err(c, BOUND))?;
                Claim::Mean { parts: parts.into_iter().map(|(s, mut f)| (s, f[0][0], f.remove(1))).collect(), frames, cmp, bound }
            }
            (m, [of, op, v, rest @ ..]) if self.registry.metric(m).is_some() => {
                let mut excluding = Vec::new();
                let mut part: Option<&Sexp> = None;
                let known = self.registry.exclusions(m);
                let usage = || {
                    let list: Vec<String> = known.iter().map(|(k, about)| format!("{k}: {about}")).collect();
                    let leaves = if list.is_empty() { format!("'{m}' leaves nothing out") } else { format!("'{m}' may leave out {}", list.join("; ")) };
                    format!("after its bound, a claim on '{m}' takes (of NAME), the part of its form it is of, and (excluding KEY ...): {leaves}")
                };
                for x in rest {
                    match x.list() {
                        Some([head, name]) if head.sym() == Some("of") => {
                            if part.is_some() {
                                return Err(self.err(x, "a claim has more than one (of ...)"));
                            }
                            part = Some(name);
                        }
                        Some([head, ..]) if head.sym() == Some("of") => return Err(self.err_hint(x, "expected (of NAME), one name", Some(usage()))),
                        Some([head, keys @ ..]) if head.sym() == Some("excluding") && !keys.is_empty() => {
                            for k in keys {
                                match known.iter().find(|e| Some(e.0) == k.sym()) {
                                    Some(e) => excluding.push(e.0),
                                    None => return Err(self.err_hint(k, format!("'{m}' leaves out nothing called {}", k.sym().unwrap_or("that")), Some(usage()))),
                                }
                            }
                        }
                        _ => return Err(self.err_hint(x, format!("expected (of NAME) or (excluding KEY ...), not {x}"), Some(usage()))),
                    }
                }
                let metric = self.form_metric(m, of, part, env, "require")?;
                let cmp = self.cmp_of(op)?;
                let v = match self.registry.metric_quantity(m) {
                    Some(q) => self.field_of(v, q, m, env)?,
                    None => self.field(v, env)?,
                };
                let value = self.claim_bound(v).ok_or_else(|| self.err(c, BOUND))?;
                Claim::Metric { metric, cmp, value, excluding }
            }
            _ => return Err(bad(self)),
        })
    }

    fn claim_bound(&mut self, f: NodeId) -> Option<f64> {
        self.bound = Some(f);
        if let Some(v) = self.g.as_const(f) {
            return Some(v);
        }
        if self.g.depends_on(f, |v| matches!(v, Var::X | Var::Y | Var::Z | Var::T)) {
            return None;
        }
        Some(self.load_eval(f))
    }

    fn integrands(&mut self, target: &Sexp, exprs: &[&Sexp], env: &mut Env) -> R<(Vec<(NodeId, Vec<Vec<NodeId>>)>, Vec<Option<Placed>>)> {
        let path = target
            .sym()
            .filter(|s| s.contains('/') || self.files[self.scope.file as usize].objects.contains_key(*s))
            .map(|s| self.resolve(s))
            .transpose()
            .map_err(|m| self.err(target, m))?;
        let mut items: Vec<(NodeId, String, String, Result<Attrs, &'static str>, Option<Placed>)> = match path {
            Some(path) => {
                let items = self.items(&path).map_err(|m| self.err(target, m))?;
                items
                    .into_iter()
                    .map(|it| {
                        let who = self.named(&it);
                        let (shape, attrs) = (self.placed_field(&it), self.placed_attrs(&it));
                        let frame = it.instance.map(|(_, at)| Placed { shape: it.shape, at });
                        (shape, it.label, who, Ok(attrs), frame)
                    })
                    .collect()
            }
            None => vec![(self.field(target, env)?, target.to_string(), format!("'{target}'"), Err("is a field, with no attributes"), None)],
        };
        if items.is_empty() {
            let empty = self.g.constant(1.0);
            items.push((empty, target.to_string(), format!("'{target}'"), Err("has no bodies, so no attributes"), None));
        }
        let mut out: Vec<(NodeId, Vec<Vec<NodeId>>)> = Vec::new();
        let mut frames = Vec::new();
        let mut first = String::new();
        for (shape, label, who, attrs, frame) in items {
            let outer = self.integrand_of.replace((who, attrs));
            let fields = exprs.iter().map(|e| self.fields(e, env)).collect::<R<Vec<_>>>();
            self.integrand_of = outer;
            let fields = fields?;
            match out.first() {
                None => first = label,
                Some((_, those)) => {
                    let count = |n: usize| if n == 1 { "1 field".to_string() } else { format!("{n} fields") };
                    if let Some(((e, f), f0)) = exprs.iter().zip(&fields).zip(those).find(|((_, f), f0)| f.len() != f0.len()) {
                        return Err(self.err_hint(
                            e,
                            format!("{e} is {} for '{first}' but {} for '{label}'", count(f0.len()), count(f.len())),
                            Some("each field is one integral, summed over the bodies: every body must give the same number".into()),
                        ));
                    }
                }
            }
            out.push((shape, fields));
            frames.push(frame);
        }
        Ok((out, frames))
    }

    pub(super) fn fields(&mut self, e: &Sexp, env: &mut Env) -> R<Vec<NodeId>> {
        match self.eval(e, env)? {
            Value::Field(f, _) => Ok(vec![f]),
            Value::Vec(v) if !v.is_empty() => v
                .iter()
                .map(|x| match x {
                    Value::Field(f, _) => Ok(*f),
                    other => Err(self.err(e, format!("expected fields, got a {} in the vec: {e}", other.kind()))),
                })
                .collect(),
            other => Err(self.err(e, format!("expected a field or a vec of fields, got a {}: {e}", other.kind()))),
        }
    }

    pub fn claim_at(&self, c: &Claim, bound: Option<NodeId>, ctx: &Ctx) -> Claim {
        let mut claim = c.clone();
        if let Some(node) = bound {
            match &mut claim {
                Claim::Clearance(_, _, value)
                | Claim::Metric { value, .. }
                | Claim::Value(_, _, value)
                | Claim::Integral { bound: value, .. }
                | Claim::Mean { bound: value, .. } => *value = self.scalar(node, ctx),
                _ => {}
            }
        }
        claim
    }

    pub(super) fn construction_names(&self, name: &str) -> Vec<String> {
        let mut v = vec![name.to_string()];
        if let Some(ns) = &self.files[self.scope.file as usize].ns {
            match name.strip_prefix(&format!("{ns}.")) {
                Some(plain) => v.push(plain.to_string()),
                None => v.push(format!("{ns}.{name}")),
            }
        }
        v
    }

    pub(super) fn cmp_of(&self, op: &Sexp) -> R<Cmp> {
        Ok(match op.sym() {
            Some("<") => Cmp::Lt,
            Some("<=") => Cmp::Le,
            Some(">") => Cmp::Gt,
            Some(">=") => Cmp::Ge,
            Some("==" | "=") => {
                return Err(self.err_hint(op, "comparison must be one of < <= > >=", Some("for equality, bound the difference: (value (abs (- a b)) <= tol)".into())));
            }
            _ => return Err(self.err(op, "comparison must be one of < <= > >=")),
        })
    }
}
