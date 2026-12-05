use super::*;
use std::sync::Arc;

pub(super) const USE_IN_FIELDS: &str = "use it in fields (placements, shapes, claims), where answers that read it are measured. (A study's load may read it: \
    (load NAME (force FX FY FZ) ...) with a reaction's or a tension's components, taken at the motion's worst moment when the study is asked)";

pub(super) fn sampled_from(samples: &[Arc<crate::grid::Source>]) -> String {
    samples.iter().map(|s| format!("{} of {} at {}", s.kind, s.what, s.at)).collect::<Vec<_>>().join("; ")
}

const TYPICAL: &str = "typical strength: ";

#[derive(Clone, Debug, Default)]
pub struct Inexact {
    pub samples: Vec<Arc<crate::grid::Source>>,
    pub solved: Vec<u32>,
    pub unsettled: Vec<(u32, String)>,
    pub notes: Vec<String>,
    pub typical: Vec<String>,
}

impl Inexact {
    pub fn any(&self) -> bool {
        !self.samples.is_empty() || !self.solved.is_empty() || !self.typical.is_empty()
    }
}

impl Doc {
    pub fn inexact(&self, roots: &[NodeId], certified: &[u32]) -> Inexact {
        let typical = self.typical_read(roots);
        if self.solves.is_empty() && self.g.grids.is_empty() {
            return Inexact { typical, ..Inexact::default() };
        }
        let mut all = roots.to_vec();
        let mut todo = self.params_read(roots);
        let mut seen = HashSet::new();
        let (mut solved, mut unsettled, mut notes) = (Vec::new(), Vec::new(), Vec::new());
        while let Some(k) = todo.pop() {
            if !seen.insert(k) {
                continue;
            }
            for s in self.solves.iter().filter(|s| s.owns.contains(&k)) {
                if !certified.contains(&(k as u32)) {
                    solved.push(k as u32);
                    if let Some(why) = self.provided.borrow().get(&s.ext).and_then(|p| p.unsettled.clone()) {
                        unsettled.push((k as u32, why));
                    }
                    if let Some(n) = self.ext[s.ext].form.provider(self).and_then(|p| p.note()).filter(|n| !notes.contains(n)) {
                        notes.push(n);
                    }
                }
                let inputs = self.form_inputs(&self.ext[s.ext]);
                todo.extend(self.params_read(&inputs));
                all.extend(inputs);
            }
        }
        solved.sort_unstable();
        unsettled.sort_unstable();
        let mut samples = self.g.sources(&all);
        let mut grew = true;
        while grew {
            grew = false;
            for (found, from) in &self.found_from {
                if samples.iter().any(|x| Arc::ptr_eq(x, found)) {
                    for f in from {
                        if !samples.iter().any(|x| Arc::ptr_eq(x, f)) {
                            samples.push(f.clone());
                            grew = true;
                        }
                    }
                }
            }
        }
        let typical = if typical.is_empty() { self.typical_read(&all) } else { typical };
        Inexact { samples, solved, unsettled, notes, typical }
    }

    fn typical_read(&self, roots: &[NodeId]) -> Vec<String> {
        let (seen, found) = self.typical_seen.get();
        let found = found || self.g.tag_names[seen..].iter().any(|n| n.starts_with(TYPICAL));
        self.typical_seen.set((self.g.tag_names.len(), found));
        if !found {
            return Vec::new();
        }
        let mut out: Vec<String> = self
            .g
            .reachable(roots)
            .into_iter()
            .filter_map(|n| match self.g.nodes[n as usize] {
                crate::graph::Node::Tag(t, _) => self.g.tag_names[t as usize].strip_prefix(TYPICAL).map(str::to_string),
                _ => None,
            })
            .collect();
        out.sort();
        out.dedup();
        out
    }

    pub(super) fn typical_strength(&mut self, record: &Data, key: &str, v: Value) -> Value {
        let Value::Field(f, said) = v else { return v };
        if !["yield", "tensile", "compressive", "bending"].contains(&key) {
            return Value::Field(f, said);
        }
        let Some(kinds) = record.get("strength-kind").and_then(|k| k.value().as_str().map(str::to_string)) else { return Value::Field(f, said) };
        let kind = kinds.split(';').map(str::trim).find_map(|p| p.strip_prefix(&format!("{key}:")).map(|k| k.trim().to_string()));
        match kind {
            Some(k) if k == "specification minimum" => Value::Field(f, said),
            k => {
                let field = |k: &str| record.get(k).and_then(|n| n.value().as_str().map(str::to_string));
                let name = field("evidence").and_then(|e| e.rsplit('#').next().map(str::to_string)).or_else(|| field("name")).unwrap_or_else(|| "a material".into());
                let what = format!("{TYPICAL}{name} {key} ({})", k.unwrap_or_else(|| "kind not given".into()));
                Value::Field(self.g.tag(&what, f), said)
            }
        }
    }

    pub(super) fn load_number(&self, e: &Sexp, f: NodeId) -> R<Option<f64>> {
        self.exact_at_load(e, f)?;
        Ok(self.load_value(f))
    }

    pub(super) fn exact_at_load(&self, e: &Sexp, f: NodeId) -> R<()> {
        let x = self.inexact(&[f], &[]);
        if !x.any() {
            return Ok(());
        }
        let what = if !x.solved.is_empty() { "a solved value".to_string() } else { format!("sampled data ({})", sampled_from(&x.samples)) };
        Err(self.err_hint(e, format!("this reads {what}, which cannot shape the model at load time (a list, a condition, a count, a form's setting)"), Some(USE_IN_FIELDS.into())))
    }

    pub(super) fn measured_box(&mut self, e: &Sexp, what: &Sexp, lo: V3, hi: V3, from: &[Arc<crate::grid::Source>]) -> Value {
        let out = |v: f64, up: bool| {
            let s = v as f32;
            match (s as f64).partial_cmp(&v) {
                Some(std::cmp::Ordering::Less) if up => s.next_up(),
                Some(std::cmp::Ordering::Greater) if !up => s.next_down(),
                _ => s,
            }
        };
        let six: Vec<f32> = (0..6).map(|i| if i < 3 { out(lo[i], false) } else { out(hi[i - 3], true) }).collect();
        let values = (0..24).map(|l| six[l % 6]).collect();
        let mut text = what.to_string();
        if text.chars().count() > 80 {
            text = text.chars().take(77).chain("...".chars()).collect();
        }
        let source = crate::grid::Source {
            what: text,
            at: format!("{}:{}", self.file, e.line),
            kind: "bounds",
            res: from.iter().map(|s| s.res).fold(0.0, f64::max),
            band: None,
            measured: None,
            note: Some(format!("a box found from sampled data ({}): no error bound to what that was sampled from", sampled_from(from))),
            unit: "",
            span: None,
            component: None,
            undecided: undecided_from(from),
        };
        let data = Arc::new(crate::grid::GridData::new([0.0; 3], 1.0, [6, 2, 2], values).holding().with_source(source));
        if let Some(s) = data.source() {
            self.found_from.push((s.clone(), from.to_vec()));
        }
        let zero = self.g.constant(0.0);
        let mut n: Vec<Value> = (0..6)
            .map(|i| {
                let x = self.g.constant(i as f64);
                Value::Field(self.g.grid(data.clone(), [x, zero, zero]), None)
            })
            .collect();
        let hi = n.split_off(3);
        Value::list(vec![Value::list(n), Value::list(hi)])
    }

    pub(super) fn bake(&self, nodes: &[NodeId]) {
        self.pin(&self.params_read(nodes));
        let mut sites = self.materialized.borrow_mut();
        for &f in nodes {
            for read in self.g.motion_reads(f) {
                if let crate::graph::MotionRead::Param(k) = *read {
                    sites.entry(k as usize).or_insert_with(|| self.form_at.clone());
                }
            }
        }
    }

    pub(super) fn pin(&self, ks: &[usize]) {
        {
            let mut m = self.materialized.borrow_mut();
            for &k in ks {
                m.entry(k).or_insert_with(|| self.form_at.clone());
            }
        }
        self.baked.borrow_mut().extend(ks);
    }

    pub fn claim_roots(&self, claim: &Claim) -> Vec<NodeId> {
        match claim {
            Claim::Metric { metric, .. } => self.metric_roots(metric),
            c => c.fields(),
        }
    }

    pub(crate) fn claim_motion_inputs(&self, claim: &Claim, bound: Option<NodeId>) -> Vec<NodeId> {
        let mut inputs = match claim {
            Claim::Metric { metric, .. } if metric.shape.is_none() => self.ext_form(Some(metric.package), &metric.form).map(|e| self.form_motion_inputs(e)).unwrap_or_default(),
            _ => self.claim_roots(claim),
        };
        inputs.extend(bound);
        inputs
    }

    pub fn metric_roots(&self, metric: &FormMetric) -> Vec<NodeId> {
        if let Some(f) = metric.shape {
            return vec![f];
        }
        self.ext_form(Some(metric.package), &metric.form).map(|e| self.form_inputs(e)).unwrap_or_default()
    }
}

pub(crate) fn undecided_from(from: &[Arc<crate::grid::Source>]) -> Option<String> {
    from.iter().find_map(|s| s.undecided.clone())
}
