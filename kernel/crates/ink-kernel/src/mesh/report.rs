use super::brick::{B, N};
use crate::octree::Grid;
use ink_core::V3;
use std::collections::HashMap;

#[derive(Clone, Copy, Debug, Default)]
pub struct Limit {
    pub bricks: usize,
    pub search: f64,
}

pub const BRICK_TRIANGLES: f64 = 2.0 * (B * B) as f64;

impl Limit {
    pub const GRID: Limit = Limit { bricks: usize::MAX, search: 0.0 };

    pub fn bricks_for(triangles: f64) -> usize {
        (triangles / BRICK_TRIANGLES).max(1.0) as usize
    }
    pub fn samples_for(triangles: f64) -> f64 {
        triangles * (N * N * N) as f64 / BRICK_TRIANGLES
    }
}

#[derive(Clone, Debug, Default, serde::Serialize, serde::Deserialize)]
pub struct Unresolved {
    pub cells: usize,
    pub material: usize,
    pub thinnest: f64,
    pub undecided: usize,
    pub beside: usize,
    pub away: usize,
    pub at: Option<V3>,
    pub searched: f64,
    pub cost: f64,
    pub refused: f64,
    pub read: usize,
    pub sampled: usize,
    pub regions: Vec<Region>,
    pub seams: usize,
    pub thinner_than: f64,
    pub tapes: usize,
    pub untried: usize,
    pub whole: usize,
    pub whole_within: f64,
}

#[derive(Clone, Debug, Default, serde::Serialize, serde::Deserialize)]
pub struct Region {
    pub lo: V3,
    pub hi: V3,
    pub cells: usize,
    pub material: usize,
    pub gaps: usize,
    pub undecided: usize,
    pub beside: usize,
    pub seams: usize,
    pub searched: f64,
    pub thinner_than: f64,
    pub thinnest: f64,
    pub at: V3,
    pub found: bool,
    pub groups: usize,
    pub untried: usize,
}

pub const MAX_REGIONS: usize = 16;

#[derive(Default)]
pub(super) struct Regions(HashMap<[i64; 3], Region>);

impl Regions {
    pub(super) fn add(&mut self, grid: &Grid, c: [i64; 3], f: impl FnOnce(&mut Region)) {
        let (lo, hi) = (grid.pos(c), grid.pos(c.map(|x| x + 1)));
        let r = self.0.entry(c.map(|x| x.div_euclid(B))).or_insert_with(|| Region { lo, hi, groups: 1, ..Default::default() });
        r.lo = std::array::from_fn(|a| r.lo[a].min(lo[a]));
        r.hi = std::array::from_fn(|a| r.hi[a].max(hi[a]));
        r.cells += 1;
        f(r);
    }

    pub(super) fn merged(self, most: usize) -> Vec<Region> {
        let keys: Vec<[i64; 3]> = {
            let mut k: Vec<_> = self.0.keys().copied().collect();
            k.sort();
            k
        };
        let index: HashMap<[i64; 3], usize> = keys.iter().enumerate().map(|(i, k)| (*k, i)).collect();
        let mut parent: Vec<usize> = (0..keys.len()).collect();
        fn root(p: &mut [usize], mut i: usize) -> usize {
            while p[i] != i {
                p[i] = p[p[i]];
                i = p[i];
            }
            i
        }
        for (i, k) in keys.iter().enumerate() {
            for q in 0..27 {
                let n = [k[0] + q % 3 - 1, k[1] + q / 3 % 3 - 1, k[2] + q / 9 - 1];
                if let Some(&j) = index.get(&n) {
                    let (a, b) = (root(&mut parent, i), root(&mut parent, j));
                    parent[a.max(b)] = a.min(b);
                }
            }
        }
        let join = |a: &mut Region, b: &Region| {
            a.lo = std::array::from_fn(|i| a.lo[i].min(b.lo[i]));
            a.hi = std::array::from_fn(|i| a.hi[i].max(b.hi[i]));
            (a.cells, a.material, a.gaps, a.undecided, a.beside, a.seams, a.untried) =
                (a.cells + b.cells, a.material + b.material, a.gaps + b.gaps, a.undecided + b.undecided, a.beside + b.beside, a.seams + b.seams, a.untried + b.untried);
            a.searched = a.searched.max(b.searched);
            a.thinner_than = a.thinner_than.max(b.thinner_than);
            a.thinnest = match (a.thinnest, b.thinnest) {
                (0.0, t) | (t, 0.0) => t,
                (x, y) => x.min(y),
            };
            if !a.found && b.found {
                (a.at, a.found) = (b.at, true);
            }
        };
        let mut groups: Vec<([i64; 3], Region)> = Vec::new();
        let mut at: HashMap<usize, usize> = HashMap::new();
        for (i, k) in keys.iter().enumerate() {
            let r = root(&mut parent, i);
            let reg = &self.0[k];
            match at.get(&r) {
                Some(&g) => join(&mut groups[g].1, reg),
                None => {
                    at.insert(r, groups.len());
                    groups.push((*k, reg.clone()));
                }
            }
        }
        let mut s = 0;
        while groups.len() > most {
            s += 1;
            let mut by: Vec<([i64; 3], Region)> = Vec::new();
            let mut block: HashMap<[i64; 3], usize> = HashMap::new();
            for (k, r) in groups {
                let b = k.map(|x| x >> s);
                match block.get(&b) {
                    Some(&g) => {
                        join(&mut by[g].1, &r);
                        by[g].1.groups += r.groups;
                    }
                    None => {
                        block.insert(b, by.len());
                        by.push((k, r));
                    }
                }
            }
            groups = by;
        }
        groups.into_iter().map(|g| g.1).collect()
    }
}

#[derive(Default)]
pub(super) struct Ran {
    pub(super) boxes: std::sync::atomic::AtomicUsize,
    pub(super) points: std::sync::atomic::AtomicUsize,
    pub(super) tapes: std::sync::atomic::AtomicUsize,
}
