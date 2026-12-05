use crate::claims::{self, ClaimOptions, Status};
use crate::view::ModelView;
use crate::{Claim, InkError, Item};
use std::collections::HashMap;

pub fn loose(v: &mut ModelView, items: &[Item], relations: &[(String, String)], gap: f64) -> Result<Vec<Vec<String>>, InkError> {
    v.scope_question()?;
    let n = items.len();
    let mut groups = Groups((0..n).collect());
    let covers = |end: &str, label: &str| label == end || label.starts_with(&format!("{end}/"));
    for (a, b) in relations {
        let ends = |end: &str| (0..n).filter(|&i| covers(end, &items[i].label)).collect::<Vec<_>>();
        for i in ends(a).into_iter().chain(ends(b)).collect::<Vec<_>>().windows(2) {
            groups.join(i[0], i[1]);
        }
    }
    let certified = v.certified();
    let mut reads_inexact: HashMap<u32, bool> = HashMap::new();
    let unproven: Vec<bool> = items
        .iter()
        .map(|it| {
            let reads = v.doc.placed_reads(std::slice::from_ref(it));
            v.refusal(&reads).is_some() || reads.iter().any(|&f| *reads_inexact.entry(f).or_insert_with(|| v.doc.inexact(&[f], &certified).any()))
        })
        .collect();
    let fields: Vec<u32> = items.iter().map(|it| v.doc.placed_field(it)).collect();
    let whole: Vec<bool> = fields.iter().enumerate().map(|(i, &f)| !unproven[i] && v.whole(f)).collect();
    let bounds: Vec<Option<_>> =
        fields.iter().enumerate().map(|(i, &f)| (!unproven[i]).then(|| v.bounds(f).map(|(lo, hi, e)| (lo.map(|x| x - gap), hi.map(|x| x + gap), e))).flatten()).collect();
    let (mut near, _, _) = crate::pairs::candidate_pairs(&bounds, &whole, &[], &[]);
    let overlap = |(i, j): (usize, usize)| match (bounds[i], bounds[j]) {
        (Some(a), Some(b)) => (0..3).map(|k| a.1[k].min(b.1[k]) - a.0[k].max(b.0[k])).fold(f64::INFINITY, f64::min),
        _ => f64::INFINITY,
    };
    near.sort_by(|&p, &q| overlap(q).total_cmp(&overlap(p)));
    let opts = ClaimOptions { accuracy: Some(gap / 4.0), ..Default::default() };
    for (i, j) in near {
        if groups.find(i) == groups.find(j) {
            continue;
        }
        let apart = !unproven[i]
            && !unproven[j]
            && (whole[i] || whole[j])
            && claims::check(v, Claim::Clearance(fields[i], fields[j], gap), None, opts).is_ok_and(|c| c.status == Status::Holds && c.accuracy.is_some() && !c.unbounded);
        if !apart {
            groups.join(i, j);
        }
    }
    let mut by: Vec<Vec<usize>> = Vec::new();
    for i in (0..n).filter(|&i| !whole[i] || bounds[i].is_some()) {
        let root = groups.find(i);
        match by.iter_mut().find(|g| groups.find(g[0]) == root) {
            Some(g) => g.push(i),
            None => by.push(vec![i]),
        }
    }
    by.sort_by_key(|g| std::cmp::Reverse(g.len()));
    Ok(by.into_iter().skip(1).map(|g| g.into_iter().map(|i| items[i].label.clone()).collect()).collect())
}

struct Groups(Vec<usize>);

impl Groups {
    fn find(&self, mut r: usize) -> usize {
        while self.0[r] != r {
            r = self.0[r];
        }
        r
    }

    fn join(&mut self, i: usize, j: usize) {
        let (a, b) = (self.find(i), self.find(j));
        self.0[a.max(b)] = a.min(b);
    }
}
