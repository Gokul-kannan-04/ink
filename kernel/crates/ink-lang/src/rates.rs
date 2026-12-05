use crate::Doc;
use crate::graph::{BinOp, NodeId, Var};

impl Doc {
    pub fn derivative(&mut self, root: NodeId, var: Var) -> NodeId {
        if var == Var::T {
            return self.speed(root, &[root]);
        }
        let d = self.g.derivative(root, var);
        let d = if matches!(var, Var::X | Var::Y | Var::Z) { d } else { self.through_solves(root, var, d) };
        crate::estimate::keep_conditions(self, root, d)
    }

    pub fn turn_rate(&mut self, deg: NodeId) -> NodeId {
        let read = crate::turn_sin_cos(&mut self.g, deg);
        self.speed(deg, &read)
    }

    fn speed(&mut self, drive: NodeId, read: &[NodeId]) -> NodeId {
        let partial = self.g.diff(drive, Var::T);
        let rate = self.through_solves(drive, Var::T, partial);
        let rate = if self.g.depends_on(drive, |v| v == Var::T) || self.solves_read(&[drive]).iter().any(|&i| self.solves[i].on_t) { self.g.mark_speed(rate, read) } else { rate };
        crate::estimate::keep_conditions(self, drive, rate)
    }

    fn through_solves(&mut self, root: NodeId, var: Var, d: NodeId) -> NodeId {
        for k in self.params_read(&[root]) {
            self.rate(k, var);
        }
        d
    }

    pub(super) fn rate_joints(&mut self) {
        for (i, drive, lo, hi, turn) in std::mem::take(&mut self.rated) {
            let rate = if turn { self.turn_rate(drive) } else { self.derivative(drive, Var::T) };
            let (a, b) = (self.g.bin_real(BinOp::Sub, rate, lo), self.g.bin_real(BinOp::Sub, hi, rate));
            let claim = self.g.min(a, b);
            let x = &mut self.asserts[i];
            x.claim = crate::Claim::Value(claim, crate::Cmp::Ge, 0.0);
            x.terms[0].1 = rate;
        }
    }

    pub fn rate(&mut self, k: usize, var: Var) -> Option<NodeId> {
        if var != Var::Param(k as u32) && !self.solves.iter().any(|s| s.owns.contains(&k)) {
            let site = self.form_at.clone();
            self.held.entry((k, var)).or_insert(site);
        }
        None
    }

    pub(super) fn varies_held(&self) -> Result<(), String> {
        let mut held: Vec<(&(usize, Var), &String)> = self.held.iter().collect();
        held.sort_by(|a, b| (a.0.0, a.1).cmp(&(b.0.0, b.1)));
        for (&(k, var), site) in held {
            let Some(i) = self.solves.iter().position(|s| s.owns.contains(&k)) else { continue };
            let varies = match var {
                Var::T => self.solves[i].on_t,
                Var::Param(p) => self.solves_under(&[k]).iter().any(|&j| self.solves[j].reads.contains(&(p as usize))),
                _ => false,
            };
            if varies {
                let along = match var {
                    Var::Param(p) => format!("'{}'", self.params[p as usize].name),
                    _ => "t".into(),
                };
                return Err(format!("it makes '{}' vary along {along}, which the derivative at {site} held fixed (no solve set it there)", self.params[k].name));
            }
        }
        Ok(())
    }
}
