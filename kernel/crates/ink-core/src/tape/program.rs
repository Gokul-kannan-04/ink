use super::joins::Joins;
use super::promise::Promises;
use super::{Ins, Op, Pass};
use crate::graph::Var;

#[derive(Clone, Debug)]
pub struct Tape {
    pub ssa: Vec<Ins>,
    pub code: Vec<Ins>,
    pub nslots: usize,
    pub grids: Vec<std::sync::Arc<crate::grid::GridData>>,
    pub opaque: Vec<u32>,
    /// Constants and params only (in the model, not just a simplified tape): taken as
    /// exact points in floats, unless one reads a ranged param.
    pub fixed: Vec<bool>,
    /// Two params 64 apart share a bit.
    pub pmask: Vec<u64>,
    pub pread: Vec<(u32, u32, u32)>,
    pub plist: Vec<u32>,
    pub slopes: Vec<bool>,
    pub forms: Vec<std::sync::Arc<Tape>>,
    pub jumps: Vec<u32>,
    pub(super) joins: std::sync::OnceLock<Joins>,
    pub(super) promises: std::sync::OnceLock<Promises>,
    pub(super) axes: std::sync::OnceLock<Vec<u8>>,
    pub(crate) levels: std::sync::OnceLock<Vec<(u32, f64)>>,
    /// They depend on the jump, its seam and the params, not on the region bounded.
    pub(crate) seams: crate::eval::Seams,
    pub apart: Vec<(u32, u32, bool)>,
    pub remainders: Vec<(u32, u32)>,
    pub(super) work: [usize; 3],
    pub(crate) spatial_minmax: u32,
}

impl Tape {
    pub fn apart(&self, i: usize) -> Option<(u32, bool)> {
        if self.apart.is_empty() {
            return None;
        }
        self.apart.binary_search_by_key(&(i as u32), |x| x.0).ok().map(|k| (self.apart[k].1, self.apart[k].2))
    }

    pub fn remainder(&self, i: usize) -> Option<u32> {
        if self.remainders.is_empty() {
            return None;
        }
        self.remainders.binary_search_by_key(&(i as u32), |x| x.0).ok().map(|k| self.remainders[k].1)
    }

    pub fn space_read(&self) -> [bool; 3] {
        let r = self.axes()[self.ssa.len() - 1];
        std::array::from_fn(|k| r & 1 << k != 0)
    }

    pub(super) fn axes(&self) -> Vec<u8> {
        let mut reads = vec![0u8; self.ssa.len()];
        for i in 0..self.ssa.len() {
            reads[i] = match self.ssa[i].op {
                Op::Var(v) => [Var::X, Var::Y, Var::Z].iter().position(|&w| w == v).map_or(0, |a| 1 << a),
                Op::Lipschitz | Op::Deriv(_) => reads[self.ssa[i].a as usize],
                Op::CornerReach(fa, fb) => {
                    let (ra, rb) = (self.forms[fa as usize].space_read(), self.forms[fb as usize].space_read());
                    let fr = &self.ssa[self.ssa[i].b as usize];
                    let fc = [fr.a, fr.b, fr.c];
                    let mut m = reads[self.ssa[i].a as usize] | reads[self.ssa[i].c as usize];
                    for k in 0..3 {
                        if ra[k] || rb[k] {
                            m |= reads[fc[k] as usize];
                        }
                    }
                    m
                }
                _ => {
                    let (args, m) = Self::reads(&self.ssa, i);
                    args[..m].iter().fold(0, |r, &a| r | reads[a as usize])
                }
            };
        }
        reads
    }

    pub fn axes_read(&self, i: usize) -> u8 {
        self.axes.get_or_init(|| {
            let mut m: Vec<u8> = Vec::with_capacity(self.ssa.len());
            for (j, ins) in self.ssa.iter().enumerate() {
                let own = match ins.op {
                    Op::Var(Var::X) => 1,
                    Op::Var(Var::Y) => 2,
                    Op::Var(Var::Z) => 4,
                    _ => 0,
                };
                let (args, k) = Self::reads(&self.ssa, j);
                m.push(args[..k].iter().fold(own, |a, &x| a | m[x as usize]));
            }
            m
        })[i]
    }

    pub fn params_of(&self, i: usize) -> &[u32] {
        match self.pread.binary_search_by_key(&(i as u32), |e| e.0) {
            Ok(j) => {
                let (_, start, len) = self.pread[j];
                &self.plist[start as usize..(start + len) as usize]
            }
            Err(_) => &[],
        }
    }

    pub fn params_read(&self) -> Vec<u32> {
        let mut out = self.plist.clone();
        out.extend(self.forms.iter().flat_map(|f| f.params_read()));
        out.sort_unstable();
        out.dedup();
        out
    }

    pub fn len(&self) -> usize {
        self.ssa.len()
    }

    #[inline(always)]
    pub fn work(&self, pass: Pass) -> usize {
        self.work[match pass {
            Pass::Point => 0,
            Pass::Gradient => 1,
            Pass::Box => 2,
        }]
    }

    pub fn is_empty(&self) -> bool {
        self.ssa.is_empty()
    }

    /// Affine pruning only pays for its per-op cost on jump-free, glyph-scale
    /// multi-branch spatial `min`/`max` envelopes (not small CSG solids or
    /// `select`-driven sweeps).
    #[inline(always)]
    pub(crate) fn affine_eligible(&self) -> bool {
        let n = self.code.len();
        self.jumps.is_empty() && (32..=3000).contains(&n) && self.spatial_minmax >= 12 && (self.spatial_minmax as usize) * 32 >= n
    }

    pub fn out_slot(&self) -> usize {
        self.code.last().unwrap().out as usize
    }

    pub fn bytes(&self) -> usize {
        use std::mem::size_of_val;
        let Tape {
            ssa,
            code,
            nslots: _,
            grids,
            opaque,
            fixed,
            pmask,
            pread,
            plist,
            slopes,
            forms,
            jumps,
            joins: _,
            promises: _,
            axes: _,
            levels: _,
            seams: _,
            apart,
            remainders,
            work: _,
            spatial_minmax: _,
        } = self;
        size_of_val(&**ssa)
            + size_of_val(&**code)
            + size_of_val(&**grids)
            + size_of_val(&**opaque)
            + size_of_val(&**fixed)
            + size_of_val(&**pmask)
            + size_of_val(&**pread)
            + size_of_val(&**plist)
            + size_of_val(&**slopes)
            + size_of_val(&**forms)
            + size_of_val(&**jumps)
            + size_of_val(&**apart)
            + size_of_val(&**remainders)
    }
}
