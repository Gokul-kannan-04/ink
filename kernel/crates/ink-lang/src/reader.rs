use super::*;

pub struct Reader<'a> {
    doc: &'a mut Doc,
    env: Env,
    reads: Reads,
    turn: Option<bool>,
}

impl<'a> Reader<'a> {
    pub(super) fn new(doc: &'a mut Doc) -> Self {
        Self::in_env(doc, Vec::new())
    }

    pub(super) fn in_joint(doc: &'a mut Doc, env: Env, turn: bool) -> Self {
        Reader { turn: Some(turn), ..Self::in_env(doc, env) }
    }

    pub(super) fn in_env(doc: &'a mut Doc, env: Env) -> Self {
        Reader { doc, env, reads: Reads::default(), turn: None }
    }

    pub fn motion(&self) -> Option<bool> {
        self.turn
    }

    pub(super) fn into_reads(self) -> Reads {
        self.reads
    }

    pub fn coordinate_rates(&mut self, target: &str) -> Vec<NodeId> {
        let Some(a) = self.doc.resolve(target).ok().and_then(|name| self.doc.assembly(&name)) else { return Vec::new() };
        let mut fields = a.coordinate_inputs.clone();
        fields.sort_unstable();
        fields.dedup();
        fields.into_iter().map(|f| self.derivative(f, Var::T)).collect()
    }

    pub fn motion_inputs(&self) -> Vec<NodeId> {
        self.doc.inputs_of(&self.reads, false)
    }

    pub fn graph(&mut self) -> &mut Graph {
        &mut self.doc.g
    }

    pub fn derivative(&mut self, f: NodeId, var: Var) -> NodeId {
        self.doc.derivative(f, var)
    }

    pub fn registry(&self) -> &'static Registry {
        self.doc.registry
    }

    pub fn field(&mut self, e: &Sexp) -> R<NodeId> {
        let f = self.doc.field(e, &mut self.env)?;
        self.reads.fields.push(f);
        Ok(f)
    }

    pub fn on_own_clock(&mut self, f: NodeId) {
        if let Some(i) = self.reads.fields.iter().rposition(|&r| r == f) {
            self.reads.own_clock.push(self.reads.fields.remove(i));
        }
    }

    pub fn at_worst(&mut self, f: NodeId) {
        if let Some(i) = self.reads.fields.iter().rposition(|&r| r == f) {
            self.reads.worst.push(self.reads.fields.remove(i));
        }
    }

    pub fn number(&mut self, e: &Sexp) -> R<f64> {
        let f = self.field(e)?;
        self.load_number(e, f)
    }

    pub fn field_of(&mut self, e: &Sexp, q: Quantity, what: &str) -> R<NodeId> {
        let f = self.doc.field_of(e, q, what, &mut self.env)?;
        self.reads.fields.push(f);
        Ok(f)
    }

    pub fn material_field(&mut self, e: &Sexp, q: Quantity, what: &str) -> R<NodeId> {
        let wanted = self.doc.wanted.clone();
        let field = self.field_of(e, q, what);
        self.doc.wanted = wanted;
        field
    }

    pub fn value_of(&mut self, e: &Sexp, q: Quantity, what: &str) -> R<Value> {
        let mut v = self.value(e)?;
        self.doc.fits(&mut v, e, q, what)?;
        Ok(v)
    }

    pub fn accuracy(&mut self, e: &Sexp, q: Option<Quantity>) -> R<f64> {
        self.doc.accuracy_clause(e, q, &mut self.env)
    }

    pub fn number_of(&mut self, e: &Sexp, q: Quantity, what: &str) -> R<f64> {
        let f = self.field_of(e, q, what)?;
        self.load_number(e, f)
    }

    pub fn bounded_number_of(&mut self, e: &Sexp, q: Quantity, rule: Magnitude) -> R<f64> {
        let f = self.field_of(e, q, rule.name)?;
        self.guard_magnitude(e, f, None, rule)?;
        self.load_number(e, f)
    }

    fn load_number(&self, e: &Sexp, f: NodeId) -> R<f64> {
        self.doc.load_number(e, f)?.ok_or_else(|| self.err(e, "expected a number known at load time (constants and params only)"))
    }

    pub fn parametric_number_of(&mut self, at: &Sexp, q: Quantity, what: &str) -> R<(NodeId, NodeId)> {
        let value = self.value_of(at, q, what)?;
        let explicit = self.doc.explicit_unit(&value);
        let f = self.doc.as_field(value, at)?;
        self.doc.exact_at_load(at, f)?;
        if self.doc.g.depends_on(f, |v| !matches!(v, Var::Param(_))) {
            return Err(self.err(at, format!("{what} must be a number of constants and params only")));
        }
        let zero = self.doc.g.constant(0.0);
        let bare = self.doc.g.select(explicit, zero, f);
        Ok((f, bare))
    }

    pub fn guard_magnitude(&mut self, at: &Sexp, f: NodeId, shape: Option<NodeId>, rule: Magnitude) -> R<()> {
        self.reads.fields.push(f);
        self.doc.guard_magnitude(at, f, shape, rule)
    }

    pub fn cell_size(&mut self, e: &Sexp) -> R<f64> {
        let h = self.number_of(e, Quantity::Length, "res")?;
        self.doc.check_cell(e, h)
    }

    pub fn value(&mut self, e: &Sexp) -> R<Value> {
        let v = self.doc.eval(e, &mut self.env)?;
        self.record_value(&v);
        Ok(v)
    }

    fn record_value(&mut self, v: &Value) {
        v.fields_into(&mut self.reads.fields, true)
    }

    pub fn scalar(&self, f: NodeId, ctx: &Ctx) -> f64 {
        self.doc.scalar(f, ctx)
    }

    pub fn name(&self, e: &Sexp) -> R<String> {
        self.doc.name_of(e)
    }

    pub fn clauses(&mut self, clauses: &[Sexp]) -> R<Vec<Sexp>> {
        self.doc.expand_for(clauses)
    }

    pub fn claim(&mut self, c: &Sexp) -> R<(Claim, Option<NodeId>)> {
        let (claim, bound) = self.doc.claim(c)?;
        match &claim {
            Claim::Metric { metric, .. } => self.record_metric(metric),
            c => self.reads.fields.extend(c.fields()),
        }
        self.reads.fields.extend(bound);
        Ok((claim, bound))
    }

    pub fn metric(&mut self, head: &str, of: &Sexp, user: &str) -> R<FormMetric> {
        let m = self.doc.form_metric(head, of, None, &mut self.env, user)?;
        self.record_metric(&m);
        Ok(m)
    }

    fn record_metric(&mut self, m: &FormMetric) {
        if let Some(f) = m.shape {
            self.reads.fields.push(f);
        } else if let Some(i) = self.doc.ext.iter().position(|e| e.package == m.package && e.name == m.form) {
            self.reads.forms.push(i);
        }
    }

    pub fn form<T: Form>(&mut self, name: &str) -> Option<(String, &T)> {
        let name = self.doc.resolve(name).ok()?;
        let (i, form) =
            self.doc.ext.iter().enumerate().filter(|(_, e)| e.name == name).find_map(|(i, e)| Some((i, (e.form.as_ref() as &dyn std::any::Any).downcast_ref::<T>()?)))?;
        self.reads.forms.push(i);
        Some((name, form))
    }

    pub fn ranged_named(&self, name: &str) -> Option<(usize, (f64, f64))> {
        self.doc.ranged_named(name)
    }

    pub fn param_index(&mut self, name: &str) -> Option<usize> {
        let k = self.doc.param_index(name)?;
        let f = self.doc.g.var(Var::Param(k as u32));
        self.reads.fields.push(f);
        Some(k)
    }

    pub fn tag(&self, name: &str) -> Option<String> {
        self.doc.construction_names(name).into_iter().find(|n| self.doc.g.tag_names.contains(n))
    }

    pub fn material(&mut self, m: &Sexp) -> R<serde_json::Value> {
        self.doc.material_of(m, &mut self.env)
    }

    pub fn load_ctx(&self) -> Ctx {
        self.doc.load_ctx()
    }

    pub fn providers(&self) -> Providers {
        self.doc.providers()
    }

    pub fn reads_solved(&self, f: NodeId) -> bool {
        self.doc.params_read(&[f]).iter().any(|k| self.doc.solved_params.contains(k))
    }

    pub fn load_value(&self, f: NodeId) -> Option<f64> {
        self.doc.load_value(f)
    }

    pub fn bake(&self, fields: &[NodeId]) {
        self.doc.bake(fields);
    }

    pub fn new_result_name(&self, at: &Sexp, name: &str) -> R<()> {
        let public = self.doc.public(name);
        match self.doc.ext.iter().find(|e| e.name == public && !e.form.results().is_empty()) {
            Some(e) => Err(self.err(at, format!("'{name}' already names a {}", e.head))),
            None => Ok(()),
        }
    }

    pub fn solved(&mut self, k: usize) {
        self.doc.solved_params.insert(k);
    }

    pub fn derived(&mut self, name: &str) -> usize {
        self.doc.add_param(Param { name: name.to_string(), default: f64::NAN, tol: None });
        self.doc.params.len() - 1
    }

    pub fn as_coordinate(&mut self, value: NodeId, name: &str) -> NodeId {
        self.doc.add_param(Param { name: name.to_string(), default: 0.0, tol: None });
        let k = self.doc.params.len() - 1;
        let own = self.doc.g.var(Var::Param(k as u32));
        let sum = self.doc.g.add(value, own);
        self.doc.coordinate_params.push((sum, k));
        sum
    }

    pub fn in_file_run(&self) -> bool {
        self.doc.import_depth == 0
    }

    pub fn items(&mut self, target: &str) -> Result<Vec<Item>, String> {
        let (_, items) = self.doc.scoped_items(target)?;
        for it in &items {
            self.reads.fields.push(it.shape);
            if let Some((_, xf)) = &it.instance {
                self.record_value(&Value::Frame(*xf));
            }
            it.attrs.iter().for_each(|(_, v)| self.record_value(v));
            for j in it.links.iter().filter_map(|l| l.joint.as_ref()) {
                self.reads.fields.extend(std::iter::once(j.drive).chain([j.limits, j.speed_limits].into_iter().flatten().flat_map(|(lo, hi)| [lo, hi])));
                j.clauses.iter().for_each(|c| self.record_clause(c));
            }
        }
        Ok(items)
    }

    pub fn relations_under(&mut self, target: &str) -> Result<Vec<crate::PlacedRelation>, String> {
        let target = self.doc.resolve(target)?;
        let rs = self.doc.relations_under(&target);
        for r in &rs {
            r.kind.iter().flat_map(|k| &k.clauses).for_each(|c| self.record_clause(c));
            self.record_value(&Value::Frame(r.at));
        }
        Ok(rs)
    }

    fn record_clause(&mut self, c: &crate::OwnedClause) {
        self.reads.fields.extend(c.reads.fields.iter().copied());
        self.reads.own_clock.extend(&c.reads.own_clock);
        self.reads.worst.extend(&c.reads.worst);
        self.reads.forms.extend(c.reads.forms.iter().copied());
    }

    pub fn clauses_under(&mut self, target: &str, package: &str) -> Result<Vec<crate::PlacedClause>, String> {
        let target = self.doc.resolve(target)?;
        let cs = self.doc.clauses_under(&target, package);
        for c in &cs {
            self.record_clause(&c.clause);
            self.record_value(&Value::Frame(c.at));
        }
        Ok(cs)
    }

    pub fn instance_path(&self, e: &Sexp) -> R<String> {
        let p = self.doc.name_of(e)?;
        let asm = &self.doc.building.as_ref().ok_or_else(|| self.err(e, "an instance path is read in an assembly"))?.asm;
        self.doc.check_contact_path(asm, &p).map_err(|m| self.err(e, m))?;
        Ok(p)
    }

    pub fn kept(&self, head: &str) -> Vec<std::sync::Arc<dyn std::any::Any + Send + Sync>> {
        self.doc.building.as_ref().map_or(Vec::new(), |b| b.asm.clauses.iter().filter(|c| c.head == head).map(|c| c.kept.clone()).collect())
    }

    pub fn frame(&mut self, e: &Sexp, what: &str) -> R<Xf> {
        let mut env = self.env.clone();
        let f = self.doc.frame_value(e, &mut env, what)?;
        self.record_value(&Value::Frame(f));
        Ok(f)
    }

    pub fn compose(&mut self, a: &Xf, b: &Xf) -> Xf {
        self.doc.compose(a, b)
    }

    pub fn body(&self, name: &str) -> Option<&Body> {
        self.doc.body(&self.doc.resolve(name).ok()?)
    }

    pub fn forms<T: Form>(&mut self) -> Vec<&T> {
        self.doc
            .ext
            .iter()
            .enumerate()
            .filter_map(|(i, e)| {
                let form = (e.form.as_ref() as &dyn std::any::Any).downcast_ref::<T>()?;
                self.reads.forms.push(i);
                Some(form)
            })
            .collect()
    }

    pub fn param_names(&self) -> Vec<String> {
        self.doc.params.iter().map(|p| p.name.clone()).collect()
    }

    pub fn reloader(&self) -> Option<Reload> {
        self.doc.reloader()
    }

    pub fn assert(&mut self, at: &Sexp, a: AssertDef) -> R<()> {
        self.assert_from(at, a, None)
    }

    pub fn assert_from(&mut self, at: &Sexp, a: AssertDef, declared_at: Option<String>) -> R<()> {
        if self.doc.asserts.iter().any(|x| x.name == a.name) {
            return Err(self.err(at, format!("requirement '{}' already exists", a.name)));
        }
        if let Some(site) = declared_at {
            self.doc.claim_declarations.insert(a.name.clone(), site);
        }
        self.doc.asserts.push(a);
        Ok(())
    }

    pub fn keep(&mut self, package: &'static str, head: &'static str, at: &Sexp, form: std::sync::Arc<dyn Form>) -> R<()> {
        let reads = self.reads.clone();
        self.doc.keep_form(package, head, at, form, reads)
    }

    pub fn scope(&self) -> Scope {
        self.doc.scope
    }

    pub fn site(&self, at: &Sexp) -> String {
        format!("{}:{}", self.doc.file, at.line)
    }

    pub fn worked(&self, f: NodeId, q: Quantity, at: &Sexp) -> Value {
        let unit = units::unit(q.unit()).expect("a quantity's unit is a unit");
        Value::Field(f, Some(Rc::new(units::Said::worked(unit, None, None, &self.doc.file, at.line))))
    }

    pub fn err(&self, at: &Sexp, msg: impl Into<String>) -> InkError {
        self.doc.err(at, msg)
    }

    pub fn err_hint(&self, at: &Sexp, msg: impl Into<String>, hint: Option<String>) -> InkError {
        self.doc.err_hint(at, msg, hint)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_forms_own_clock_binds_only_that_read_of_time() {
        struct Source;
        impl Form for Source {
            fn name(&self) -> &str {
                "source"
            }
        }
        static CORE: Registry = Registry::new(&[]);
        let mut doc = Doc::load_str_in(&CORE, "(param gain 1)", "test", Path::new("."), &[]).unwrap();
        let expr = parse("(* (/ t 1s) gain)").unwrap().remove(0);
        let mut reader = Reader::new(&mut doc);
        let power = reader.field(&expr).unwrap();
        reader.on_own_clock(power);
        reader.keep("test", "source", &expr, std::sync::Arc::new(Source)).unwrap();

        let mut outer = Reader::new(&mut doc);
        outer.form::<Source>("source").unwrap();
        let reads = outer.into_reads();
        assert_eq!(doc.inputs_of(&reads, true), [power]);
        assert_eq!(doc.inputs_of(&reads, false), [doc.g.var(Var::Param(0))]);

        let mut outer = Reader::new(&mut doc);
        outer.form::<Source>("source").unwrap();
        outer.field(&expr).unwrap();
        let reads = outer.into_reads();
        assert!(doc.inputs_of(&reads, false).contains(&power));
    }
}
