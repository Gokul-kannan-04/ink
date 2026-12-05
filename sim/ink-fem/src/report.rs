use crate::cells::{MIN_FRACTION, THIN};
use crate::octree::Grid;
use crate::surface::{Facet, Patch, SPLIT_BLOCK};
use ink_core::V3;
use rayon::prelude::*;

#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub enum Subject {
    Load(usize),
    Fix(usize),
}

impl Subject {
    pub(crate) fn in_bounds(self, loads: usize, fixes: usize) -> bool {
        match self {
            Subject::Load(i) => i < loads,
            Subject::Fix(i) => i < fixes,
        }
    }

    pub(crate) fn resolve<'a>(self, loads: &'a [&str], fixes: &'a [&str]) -> Option<&'a str> {
        match self {
            Subject::Load(i) => loads.get(i).copied(),
            Subject::Fix(i) => fixes.get(i).copied(),
        }
    }
}

#[derive(Debug, Clone, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub struct NamedMessage {
    parts: Vec<MessagePart>,
}

#[derive(Debug, Clone, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
enum MessagePart {
    Text(String),
    Subject(Subject),
}

impl NamedMessage {
    pub(crate) fn with_subject(before: impl Into<String>, subject: Subject, after: impl Into<String>) -> Self {
        Self { parts: vec![MessagePart::Text(before.into()), MessagePart::Subject(subject), MessagePart::Text(after.into())] }
    }

    pub(crate) fn with_two(before: impl Into<String>, a: Subject, mid: impl Into<String>, b: Subject, after: impl Into<String>) -> Self {
        Self { parts: vec![MessagePart::Text(before.into()), MessagePart::Subject(a), MessagePart::Text(mid.into()), MessagePart::Subject(b), MessagePart::Text(after.into())] }
    }

    pub fn render(&self, loads: &[&str], fixes: &[&str]) -> String {
        let mut out = String::new();
        for p in &self.parts {
            match p {
                MessagePart::Text(t) => out.push_str(t),
                MessagePart::Subject(s) => out.push_str(s.resolve(loads, fixes).unwrap_or("")),
            }
        }
        out
    }

    pub fn in_bounds(&self, loads: usize, fixes: usize) -> bool {
        self.parts.iter().all(|p| match p {
            MessagePart::Text(_) => true,
            MessagePart::Subject(s) => s.in_bounds(loads, fixes),
        })
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub enum Actor {
    Load { index: usize, heat: bool },
    Film(usize),
    Gravity,
}

impl Actor {
    fn in_bounds(&self, loads: usize, fixes: usize) -> bool {
        match self {
            Self::Load { index, .. } => *index < loads,
            Self::Film(fix) => *fix < fixes,
            Self::Gravity => true,
        }
    }

    fn describe(&self, load_name: &dyn Fn(usize) -> String, fix_name: &dyn Fn(usize) -> String) -> String {
        match self {
            Self::Load { index, heat } => format!("{} '{}'", if *heat { "source" } else { "load" }, load_name(*index)),
            Self::Film(fix) => format!("film '{}'", fix_name(*fix)),
            Self::Gravity => "gravity".to_string(),
        }
    }
}

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub enum HeldIssue {
    AbsorbedActed { fix: usize, at: V3, by: Actor, refine: f64 },
    DroppedActed { fix: usize, at: V3, by: Actor },
    SliverActed { fix: usize, at: V3, by: Actor },
    LipActed { fix: usize, thin: f64, at: V3, area: f64, limit: f64, two_cells: f64, within: bool, by: Actor },
    AbsorbedSlivers { fix: usize, volume: f64, cells: usize, at: V3 },
}

fn lip_told(fix: &str, thin: f64, at: V3, area: f64, than: &str, limit: f64) -> String {
    format!(
        "fix '{fix}' leaves free material {thin:.3e} mm thick between its edge and the part's face near {at:?} mm (over {area:.3e} mm^2 of its edge), thinner than a {than} of the cells there ({limit:.4} mm)"
    )
}

fn lip_write(two_cells: f64) -> String {
    format!(
        "write the hold's region out to the part's face, or leave at least two cells ({two_cells:.4} mm) of free material between its edge and the face, or refine (res r) until the lip is two cells thick"
    )
}

impl HeldIssue {
    fn in_bounds(&self, loads: usize, fixes: usize) -> bool {
        match self {
            Self::AbsorbedActed { fix, by, .. } | Self::DroppedActed { fix, by, .. } | Self::SliverActed { fix, by, .. } | Self::LipActed { fix, by, .. } => {
                *fix < fixes && by.in_bounds(loads, fixes)
            }
            Self::AbsorbedSlivers { fix, .. } => *fix < fixes,
        }
    }

    pub(crate) fn describe(&self, load_name: &dyn Fn(usize) -> String, fix_name: &dyn Fn(usize) -> String) -> String {
        match self {
            Self::AbsorbedActed { fix, at, by, refine } => format!(
                "fix '{}' drops or absorbs free material under {}% of a cell near {at:?} mm, and {} acts on it: the cells cannot carry what it puts there, so the study is not settled. To settle it, write the hold's region out to the part's face, or refine (res r) to at least {refine:.4} mm",
                fix_name(*fix),
                100.0 * MIN_FRACTION,
                by.describe(load_name, fix_name),
            ),
            Self::DroppedActed { fix, at, by } => format!(
                "fix '{}' drops free material under {}% of a cell near {at:?} mm, and {} acts on it: the cells cannot carry what it puts there, so the study is not settled. To settle it, write the hold's region out to the part's face, or refine (res r)",
                fix_name(*fix),
                100.0 * MIN_FRACTION,
                by.describe(load_name, fix_name),
            ),
            Self::SliverActed { fix, at, by } => format!(
                "fix '{}' leaves a free sliver near {at:?} mm, and {} acts on it: the cells cannot carry what it puts there, so the study is not settled. To settle it, write the hold's region out to the part's face, or refine (res r)",
                fix_name(*fix),
                by.describe(load_name, fix_name),
            ),
            Self::LipActed { fix, thin, at, area, limit, two_cells, within, by } => {
                let (than, acts, what) = if *within { ("cell", "acts within it", "what is spread through it") } else { ("sample", "acts on it", "what it puts there") };
                format!(
                    "{}, and {} {acts}: the cells cannot carry {what}, so the study is not settled. To settle it, {}",
                    lip_told(&fix_name(*fix), *thin, *at, *area, than, *limit),
                    by.describe(load_name, fix_name),
                    lip_write(*two_cells)
                )
            }
            Self::AbsorbedSlivers { fix, volume, cells, at } => format!(
                "fix '{}' and the fixes beside it also hold {volume:.3e} mm^3 of free material, in {cells} cells near {at:?} mm: free slivers under {}% of a cell with no free material beside them, which the cells cannot carry (as material that thin is dropped), so the study reads as if they were held. Write the hold's region out to the part's face, or refine (res r)",
                fix_name(*fix),
                100.0 * MIN_FRACTION
            ),
        }
    }
}

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub(crate) enum Warning {
    Plain(String),
    ContactCorner { fix: usize, area: f64, owners: Vec<usize> },
    IdleLip { fix: usize, thin: f64, at: V3, area: f64, limit: f64, two_cells: f64, held_by: Option<usize> },
    Held(HeldIssue),
    LoadInsideFix { load: usize, heat: bool, share: f64 },
    LoadNearSupport { load: usize, share: f64, margin: f64 },
    UnseenMeasure { measure: usize },
    PressureLost { load: usize, lost: f64, all: f64, solved: bool },
    BucklingUnresolved,
}

impl Warning {
    fn in_bounds(&self, loads: usize, fixes: usize, measures: usize) -> bool {
        match self {
            Self::Plain(_) | Self::BucklingUnresolved => true,
            Self::ContactCorner { fix, owners, .. } => *fix < fixes && owners.iter().all(|&j| j < fixes),
            Self::IdleLip { fix, held_by, .. } => *fix < fixes && held_by.is_none_or(|j| j < fixes),
            Self::Held(issue) => issue.in_bounds(loads, fixes),
            Self::LoadInsideFix { load, .. } | Self::LoadNearSupport { load, .. } | Self::PressureLost { load, .. } => *load < loads,
            Self::UnseenMeasure { measure } => *measure < measures,
        }
    }

    pub(crate) fn render(&self, loads: &[&str], fixes: &[&str], measures: &[SurfaceMeasure], buckle: Option<&Buckle>) -> String {
        let load_name = |i: usize| loads.get(i).copied().unwrap_or("").to_string();
        let fix_name = |i: usize| fixes.get(i).copied().unwrap_or("").to_string();
        match self {
            Self::Plain(s) => s.clone(),
            Self::ContactCorner { fix, area, owners } => {
                let mut names: Vec<&str> = owners.iter().filter_map(|&j| fixes.get(j).copied()).collect();
                names.sort_unstable();
                names.dedup();
                format!(
                    "contact '{}' leaves {area:.4} mm^2 of the faces it takes in at a corner to the fix whose face they are ({}), holding its own face there",
                    fix_name(*fix),
                    names.iter().map(|n| format!("'{n}'")).collect::<Vec<_>>().join(", ")
                )
            }
            Self::IdleLip { fix, thin, at, area, limit, two_cells, held_by } => {
                let lip = lip_told(&fix_name(*fix), *thin, *at, *area, "sample", *limit);
                let write = lip_write(*two_cells);
                match held_by {
                    Some(other) => format!(
                        "{lip}, which fix '{}' holds: the two fixes are that far apart, and what passes between them through it is not resolved. To be rid of it, {write}",
                        fix_name(*other)
                    ),
                    None => format!("{lip}: no load or film acts on it, so it idles, read as the cells can. To be rid of it, {write}"),
                }
            }
            Self::Held(issue) => issue.describe(&load_name, &fix_name),
            Self::LoadInsideFix { load, heat, share } => {
                let what = if *heat { "source" } else { "load" };
                format!(
                    "{what} '{}': {:.0}% of it lies inside a fix's region, which holds that material still: that share goes \
                     straight into the fix's reaction and loads nothing else. Move the {what}'s region off the fix if it is to load the part",
                    load_name(*load),
                    share * 100.0
                )
            }
            Self::LoadNearSupport { load, share, margin } => format!(
                "load '{}': {:.0}% of it lies within the support margin ({margin} mm of a fix): the stress it causes there is \
                 left out of the peak stress and the claims on it (max_von_mises_near_supports_mpa reads it); \
                 set a smaller (support-margin mm) to count it, or model the support's contact",
                load_name(*load),
                share * 100.0
            ),
            Self::UnseenMeasure { measure } => format!(
                "{}: its claims are unknown. Refine (res r), or give the region faces the cells hold",
                measures.get(*measure).and_then(SurfaceMeasure::unseen).unwrap_or_default()
            ),
            Self::PressureLost { load, lost, all, solved } => format!(
                "load '{}' (a pressure): {lost:.3} N of its {all:.3} N, over facets of the part's surface no cell holds, was not applied: the study \
                 {} less load than written. Refine (res r), or press faces the cells hold",
                load_name(*load),
                if *solved { "solved the part under" } else { "applies" }
            ),
            Self::BucklingUnresolved => format!(
                "buckling not resolved: {}",
                buckle.and_then(|b| b.failure.as_deref()).unwrap_or("the eigensolver gave no factor. Refine (res r) or check the supported whole part")
            ),
        }
    }
}

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub enum Incomplete {
    Separation(String),
    Pressure { applied: usize, at: V3, lost: f64, variation: f64, meant: f64 },
    DuplicateCut { fix: usize },
    SharedHold { fixes: [usize; 2], at: V3 },
    Held(HeldIssue),
}

impl Incomplete {
    fn in_bounds(&self, loads: usize, fixes: usize, applied: usize) -> bool {
        match self {
            Self::Separation(_) => true,
            Self::Pressure { applied: i, .. } => *i < applied,
            Self::DuplicateCut { fix } => *fix < fixes,
            Self::SharedHold { fixes: [a, b], .. } => *a < fixes && *b < fixes,
            Self::Held(held) => held.in_bounds(loads, fixes),
        }
    }

    pub fn reason(&self, report: &Report) -> String {
        self.reason_with(report, &|i| report.reactions.get(i).map_or_else(String::new, |r| r.0.clone()))
    }

    pub fn reason_with(&self, report: &Report, name: &dyn Fn(usize) -> String) -> String {
        match self {
            Self::Separation(reason) => reason.clone(),
            Self::Held(held) => held.describe(&|i| report.load_spread.get(i).map_or_else(String::new, |l| l.0.clone()), name),
            Self::Pressure { applied, at, lost, variation, meant } => format!(
                "pressure load '{}' near {at:?} mm: on this facet {lost:.4e} N missed the cells and pressure variation between samples allows another {variation:.4e} N, against {meant:.4e} N of sampled magnitude (fraction {:.5}). Refine (res r) across the loaded surface",
                report.applied.get(*applied).map_or("", |a| a.0.as_str()),
                if *meant > 0.0 { (lost + variation) / meant } else { f64::INFINITY }
            ),
            Self::DuplicateCut { fix } => {
                format!("fix '{}' holds the same cut as a declared mirror. Remove the leftover fix, or mark it (support) if it is a physical restraint", name(*fix))
            }
            Self::SharedHold { fixes: [a, b], at } => format!(
                "fixes '{}' and '{}' hold different axes of the same material near {at:?} mm, and one of them moves it with a free motion (a pivot or a slide): \
                 the solver does not couple the two there, so the study is not settled. Hold those axes with one fix, or keep the regions apart",
                name(*a),
                name(*b)
            ),
        }
    }
}

/// JSON has no infinity or NaN: non-finite values are kept as their words.
mod unbounded {
    use serde::{Deserialize, Deserializer, Serialize, Serializer};

    #[derive(Serialize, Deserialize)]
    #[serde(untagged)]
    enum Kept {
        Number(f64),
        Word(String),
    }

    impl Kept {
        fn of(v: f64) -> Kept {
            if v.is_finite() { Kept::Number(v) } else { Kept::Word(v.to_string()) }
        }

        fn value<E: serde::de::Error>(self) -> Result<f64, E> {
            match self {
                Kept::Number(v) => Ok(v),
                Kept::Word(w) => w.parse().map_err(E::custom),
            }
        }
    }

    pub(super) fn serialize<S: Serializer>(v: &f64, s: S) -> Result<S::Ok, S::Error> {
        Kept::of(*v).serialize(s)
    }

    pub(super) fn deserialize<'de, D: Deserializer<'de>>(d: D) -> Result<f64, D::Error> {
        Kept::deserialize(d)?.value()
    }

    pub(super) mod each {
        use super::Kept;
        use serde::{Deserialize, Deserializer, Serializer};

        pub(crate) fn serialize<S: Serializer>(vs: &[Option<f64>], s: S) -> Result<S::Ok, S::Error> {
            s.collect_seq(vs.iter().map(|v| v.map(Kept::of)))
        }

        pub(crate) fn deserialize<'de, D: Deserializer<'de>>(d: D) -> Result<Vec<Option<f64>>, D::Error> {
            Vec::<Option<Kept>>::deserialize(d)?.into_iter().map(|v| v.map(Kept::value).transpose()).collect()
        }
    }

    #[test]
    fn an_unbounded_number_is_read_back_unbounded() {
        #[derive(Serialize, Deserialize)]
        struct R(#[serde(with = "super::unbounded")] f64, #[serde(with = "super::unbounded::each")] Vec<Option<f64>>);
        let vs = vec![None, Some(0.25), Some(f64::INFINITY), Some(f64::NEG_INFINITY), Some(f64::NAN)];
        for v in [0.5, f64::INFINITY, f64::NEG_INFINITY, f64::NAN] {
            let back: R = serde_json::from_slice(&serde_json::to_vec(&R(v, vs.clone())).unwrap()).unwrap();
            assert_eq!(format!("{:?} {:?}", back.0, back.1), format!("{v:?} {vs:?}"));
        }
    }
}

#[derive(Default, Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct Report {
    pub cells_full: usize,
    pub cells_cut: usize,
    #[serde(default)]
    pub cells_refined: usize,
    #[serde(default)]
    pub refine_depth: u8,
    pub nodes: usize,
    pub dofs: usize,
    pub clamped_volume: f64,
    #[serde(default)]
    pub held_edge: f64,
    pub dropped_cells: usize,
    pub dropped_volume: f64,
    #[serde(default)]
    pub dropped_at: Option<V3>,
    #[serde(default)]
    pub incomplete: Vec<Incomplete>,
    #[serde(default, with = "unbounded::each")]
    pub pressure_error: Vec<Option<f64>>,
    pub sliver_volume: f64,
    pub volume: f64,
    pub unresolved_volume: f64,
    pub iterations: usize,
    pub levels: usize,
    pub residual: f64,
    pub converged: bool,
    #[serde(default)]
    pub failure: Option<String>,
    pub setup_ms: f64,
    pub solve_ms: f64,
    pub applied: Vec<(String, [f64; 3])>,
    pub reactions: Vec<(String, [f64; 3])>,
    #[serde(default)]
    pub applied_moments: Vec<[f64; 3]>,
    #[serde(default)]
    pub reaction_moments: Vec<[f64; 3]>,
    pub energy: f64,
    pub modes: Vec<(f64, [f64; 6])>,
    #[serde(default)]
    pub rigid_modes: usize,
    pub mass_kg: f64,
    #[serde(default)]
    pub cached: bool,
    pub history: Vec<(f64, f64)>,
    pub peak_time: Option<f64>,
    #[serde(default)]
    pub peak: Option<(f64, f64, V3)>,
    #[serde(default)]
    pub time_levels: Vec<(usize, f64, f64)>,
    #[serde(default)]
    pub free_motions: Vec<(String, Vec<(String, f64)>)>,
    #[serde(default)]
    pub(crate) free_motion_fixes: Vec<usize>,
    #[serde(default)]
    pub warnings: Vec<String>,
    #[serde(default)]
    pub(crate) warnings_raw: Vec<Warning>,
    #[serde(default)]
    pub buckle: Option<Buckle>,
    #[serde(default)]
    pub modeled_buckle: Option<Buckle>,
    #[serde(default)]
    pub buckle_reversed: Option<Buckle>,
    #[serde(default)]
    pub parity_sectors: usize,
    #[serde(default)]
    pub possible_cuts: Vec<(usize, usize, f64)>,
    #[serde(default)]
    pub unstated_holds: Vec<usize>,
    #[serde(default)]
    pub glued: Option<(usize, V3, f64)>,
    #[serde(default)]
    pub thin_left: Option<(usize, V3)>,
    #[serde(default)]
    pub material_left: Option<(usize, V3)>,
    #[serde(default)]
    pub interface_shared: Option<(usize, V3, f64)>,
    #[serde(default)]
    pub interface_stepped: Option<(usize, V3)>,
    #[serde(default)]
    pub surface_measures: Vec<SurfaceMeasure>,
    #[serde(default)]
    pub load_spread: Vec<(String, V3)>,
    #[serde(default)]
    pub load_footprints: Vec<Option<Footprint>>,
    #[serde(default)]
    pub fix_footprints: Vec<Option<Footprint>>,
    #[serde(default)]
    pub centroid: V3,
    #[serde(default)]
    pub memory_estimate: f64,
}

impl Report {
    pub fn name(&mut self, loads: &[&str], fixes: &[&str]) {
        let body = self.applied.len().saturating_sub(loads.len());
        self.applied[body..].iter_mut().zip(loads).for_each(|(e, &n)| e.0 = n.to_string());
        self.reactions.iter_mut().zip(fixes).for_each(|(e, &n)| e.0 = n.to_string());
        self.load_spread.iter_mut().zip(loads).for_each(|(e, &n)| e.0 = n.to_string());
        for (entry, &fi) in self.free_motions.iter_mut().zip(&self.free_motion_fixes) {
            if let Some(&n) = fixes.get(fi) {
                entry.0 = n.to_string();
            }
        }
        for m in &mut self.surface_measures {
            m.rename(loads, fixes);
        }
        for b in [&mut self.buckle, &mut self.modeled_buckle, &mut self.buckle_reversed].into_iter().flatten() {
            b.rename(loads, fixes);
        }
        self.render_warnings(loads, fixes);
    }

    pub fn name_from(&mut self, setup: &crate::Setup) {
        let loads: Vec<&str> = setup.loads.iter().map(|l| l.name.as_str()).collect();
        let fixes: Vec<&str> = setup.fixes.iter().map(|f| f.name.as_str()).collect();
        self.name(&loads, &fixes);
    }

    pub fn valid_ordinals(&self, loads: usize, fixes: usize, has_body: bool) -> bool {
        let applied = usize::from(has_body) + loads;
        self.applied.len() == applied
            && self.load_spread.len() == loads
            && (self.reactions.is_empty() || self.reactions.len() == fixes)
            && self.free_motion_fixes.len() == self.free_motions.len()
            && self.free_motion_fixes.iter().all(|&fi| fi < fixes)
            && self.warnings_raw.len() == self.warnings.len()
            && self.surface_measures.iter().all(|m| m.subject.is_some_and(|s| s.in_bounds(loads, fixes)))
            && self.incomplete.iter().all(|e| e.in_bounds(loads, fixes, applied))
            && self.warnings_raw.iter().all(|w| w.in_bounds(loads, fixes, self.surface_measures.len()))
            && [&self.buckle, &self.modeled_buckle, &self.buckle_reversed].into_iter().flatten().all(|b| b.valid_ordinals(loads, fixes))
            && self.possible_cuts.iter().all(|&(fi, axis, _)| fi < fixes && axis < 3)
            && self.unstated_holds.iter().all(|&fi| fi < fixes)
    }

    /// Converged and not failed: its reactions are answers.
    pub fn settled(&self) -> bool {
        self.converged && self.failure.is_none()
    }

    pub fn valid_for(&self, setup: &crate::Setup) -> bool {
        self.valid_ordinals(setup.loads.len(), setup.fixes.len(), setup.body.is_some())
    }

    pub fn drop_buckling_warnings(&mut self) {
        self.warnings.retain(|w| !w.starts_with("buckles") && !w.starts_with("buckling not resolved"));
        self.warnings_raw.retain(|w| match w {
            Warning::BucklingUnresolved => false,
            Warning::Plain(s) => !s.starts_with("buckles") && !s.starts_with("buckling not resolved"),
            _ => true,
        });
    }

    pub(crate) fn render_warnings(&mut self, loads: &[&str], fixes: &[&str]) {
        self.warnings = self.warnings_raw.iter().map(|w| w.render(loads, fixes, &self.surface_measures, self.buckle.as_ref())).collect();
    }
}

pub(crate) const PRESSURE_COVERAGE_LIMIT: f64 = 0.03;

/// Facets' and lines' sum |n_a| dA over the region, compared per patch and its neighbours
/// against 3 sigma of the line count's noise plus rim rounding.
#[derive(Default, Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct SurfaceMeasure {
    pub name: String,
    pub kind: String,
    #[serde(default)]
    pub(crate) subject: Option<Subject>,
    pub covered: f64,
    pub lines: f64,
    pub uncertainty: f64,
    pub shortfall: f64,
    #[serde(default)]
    pub excess: f64,
    #[serde(default)]
    pub(crate) unused_pressure: bool,
    #[serde(default)]
    pub spread: V3,
}

#[derive(Default, Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct Footprint {
    pub lo: V3,
    pub hi: V3,
    pub at: V3,
    pub volume: f64,
    pub area: f64,
    pub pressure: Option<[f64; 3]>,
}

pub(crate) struct Gather {
    lo: V3,
    hi: V3,
    w: f64,
    wp: V3,
    pub(crate) volume: f64,
    pub(crate) area: f64,
    pressure: Option<[f64; 3]>,
}

impl Gather {
    pub(crate) fn new() -> Gather {
        Gather { lo: [f64::INFINITY; 3], hi: [f64::NEG_INFINITY; 3], w: 0.0, wp: [0.0; 3], volume: 0.0, area: 0.0, pressure: None }
    }
    pub(crate) fn reach(&mut self, p: V3) {
        for a in 0..3 {
            self.lo[a] = self.lo[a].min(p[a]);
            self.hi[a] = self.hi[a].max(p[a]);
        }
    }
    pub(crate) fn cell(&mut self, centre: V3, size: f64) {
        self.reach(centre.map(|c| c - 0.5 * size));
        self.reach(centre.map(|c| c + 0.5 * size));
    }
    pub(crate) fn weigh(&mut self, p: V3, w: f64) {
        self.w += w;
        for a in 0..3 {
            self.wp[a] += w * p[a];
        }
    }
    pub(crate) fn press(&mut self, p: V3, pressure: f64, patch: f64, force: f64) {
        self.reach(p);
        self.weigh(p, force);
        self.area += patch;
        let [lo, hi, sum] = self.pressure.get_or_insert([f64::INFINITY, f64::NEG_INFINITY, 0.0]);
        (*lo, *hi, *sum) = (lo.min(pressure), hi.max(pressure), *sum + pressure * patch);
    }
    pub(crate) fn footprint(self, (part_lo, part_hi): (V3, V3)) -> Option<Footprint> {
        if (0..3).any(|a| !(self.lo[a] <= self.hi[a] && part_lo[a] <= part_hi[a])) {
            return None;
        }
        let lo: V3 = std::array::from_fn(|a| self.lo[a].clamp(part_lo[a], part_hi[a]));
        let hi: V3 = std::array::from_fn(|a| self.hi[a].clamp(part_lo[a], part_hi[a]));
        let at = if self.w > 0.0 { self.wp.map(|v| v / self.w) } else { std::array::from_fn(|a| 0.5 * (lo[a] + hi[a])) };
        let pressure = self.pressure.map(|[l, h, sum]| [l, if self.area > 0.0 { sum / self.area } else { 0.0 }, h]);
        Some(Footprint { lo, hi, at, volume: self.volume, area: self.area, pressure })
    }
}

pub fn spread_of(pts: impl Iterator<Item = (V3, f64)>) -> V3 {
    let (mut w, mut m, mut q) = (0.0, [0.0; 3], [0.0; 3]);
    for (p, a) in pts {
        w += a;
        for k in 0..3 {
            m[k] += a * p[k];
            q[k] += a * p[k] * p[k];
        }
    }
    if w <= 0.0 {
        return [0.0; 3];
    }
    std::array::from_fn(|k| (q[k] / w - (m[k] / w).powi(2)).max(0.0).sqrt())
}

impl SurfaceMeasure {
    pub(crate) fn of(name: &str, kind: &str, subject: Option<Subject>, covered: &[(Facet, f64)], lines: Vec<([i64; 3], Patch)>, grid: &Grid) -> SurfaceMeasure {
        let h = grid.h;
        let patch = |p: V3| -> [i64; 3] { std::array::from_fn(|a| ((p[a] - grid.origin[a]) / h).floor() as i64).map(|x| x.div_euclid(SPLIT_BLOCK)) };
        let under = |p: V3, f: &Facet| patch(std::array::from_fn(|a| p[a] - 1e-6 * h * f.normal[a]));
        let mut by: Vec<([i64; 3], f64)> = covered
            .par_iter()
            .flat_map_iter(|(f, w)| {
                let ps: Vec<[i64; 3]> = f.corners.iter().map(|c| under(*c, f)).collect();
                if ps.iter().all(|p| *p == ps[0]) {
                    return vec![(ps[0], f.axial() * w)];
                }
                let (a, b): ([i64; 3], [i64; 3]) =
                    (std::array::from_fn(|k| ps.iter().map(|p| p[k]).min().unwrap_or(0)), std::array::from_fn(|k| ps.iter().map(|p| p[k]).max().unwrap_or(0)));
                let mut out = Vec::new();
                for x in a[0]..=b[0] {
                    for y in a[1]..=b[1] {
                        for z in a[2]..=b[2] {
                            let q = [x, y, z];
                            let (lo, hi) = (grid.pos(q.map(|v| v * SPLIT_BLOCK)), grid.pos(q.map(|v| (v + 1) * SPLIT_BLOCK)));
                            out.extend(f.clipped(lo, hi).iter().filter(|piece| under(piece.at, piece) == q).map(|piece| (q, piece.axial() * w)));
                        }
                    }
                }
                out
            })
            .collect();
        by.sort_unstable_by_key(|b| b.0);
        let mut facets: Vec<([i64; 3], f64)> = Vec::new();
        for (k, v) in by {
            match facets.last_mut() {
                Some(last) if last.0 == k => last.1 += v,
                _ => facets.push((k, v)),
            }
        }
        let mut per: std::collections::HashMap<[i64; 3], (f64, f64, f64)> = std::collections::HashMap::new();
        for (k, c) in &facets {
            per.entry(*k).or_default().0 -= c;
        }
        for (k, p) in &lines {
            let e = per.entry(*k).or_default();
            e.0 += p.lines;
            e.1 += p.var;
            e.2 += p.rim;
        }
        let local = |direction: f64| {
            per.iter()
                .filter(|(_, e)| direction * e.0 > e.2 + 3.0 * e.1.sqrt())
                .map(|(k, _)| {
                    let (mut ex, mut var, mut rim) = (0.0, 0.0, 0.0);
                    for d in 0..27 {
                        if let Some(e) = per.get(&[k[0] + d % 3 - 1, k[1] + d / 3 % 3 - 1, k[2] + d / 9 - 1]) {
                            ex += e.0;
                            var += e.1;
                            rim += e.2;
                        }
                    }
                    direction * ex - rim - 3.0 * var.sqrt()
                })
                .fold(0.0, f64::max)
        };
        let (var, rim): (f64, f64) = lines.iter().fold((0.0, 0.0), |a, l| (a.0 + l.1.var, a.1 + l.1.rim));
        let total: f64 = facets.iter().map(|f| f.1).sum();
        let all: f64 = lines.iter().map(|l| l.1.lines).sum();
        let uncertainty = rim + 3.0 * var.sqrt();
        let shortfall = (all - total - uncertainty).max(local(1.0));
        let excess = if kind == "load" { (total - all - uncertainty).max(local(-1.0)) } else { 0.0 };
        let spread = spread_of(covered.iter().map(|(f, w)| (f.at, f.area * w)));
        SurfaceMeasure { name: name.into(), kind: kind.into(), subject, covered: total, lines: all, uncertainty, shortfall, excess, unused_pressure: false, spread }
    }

    pub(crate) fn rename(&mut self, loads: &[&str], fixes: &[&str]) {
        if let Some(name) = self.subject.and_then(|s| s.resolve(loads, fixes)) {
            self.name = name.to_string();
        }
    }

    pub fn unseen(&self) -> Option<String> {
        if self.unused_pressure {
            return None;
        }
        let discrepancy = if self.excess > self.shortfall {
            format!("covered {:.4} mm2 beyond the pressure region", self.excess)
        } else if self.shortfall > 0.0 {
            format!("missed {:.4} mm2 of the region", self.shortfall)
        } else {
            return None;
        };
        Some(format!(
            "{} '{}' acts on {:.4} mm2 of the surface in its region (measured along the axes), where lines through the cells cross {:.4} mm2 \
             of it, to {:.4}: its integral over the surface {discrepancy}. Refine (res r) across the region's rim",
            self.kind, self.name, self.covered, self.lines, self.uncertainty
        ))
    }
}

/// Linear buckling: K phi = -lambda K_G phi, K_G the geometric stiffness of the solved stress.
#[derive(Default, Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct Buckle {
    #[serde(default)]
    pub antisymmetric: [bool; 3],
    /// The Rayleigh quotient of its mode, so an upper bound on the lowest factor; `low` the lower.
    #[serde(with = "unbounded")]
    pub factor: f64,
    #[serde(default, with = "unbounded")]
    pub low: f64,
    pub at: V3,
    pub iterations: usize,
    pub ms: f64,
    pub failure: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub(crate) unseen: Option<Box<SurfaceMeasure>>,
}

impl Buckle {
    pub fn bound(low: f64) -> Buckle {
        Buckle { low, factor: f64::INFINITY, ..Default::default() }
    }

    pub fn failed(failure: String) -> Buckle {
        Buckle { failure: Some(failure), ..Default::default() }
    }

    pub fn answer(&self) -> Option<(f64, f64)> {
        self.failure.is_none().then_some((self.low, self.factor))
    }

    pub fn valid_ordinals(&self, loads: usize, fixes: usize) -> bool {
        self.unseen.as_ref().is_none_or(|m| m.subject.is_some_and(|s| s.in_bounds(loads, fixes)))
    }

    pub fn rename(&mut self, loads: &[&str], fixes: &[&str]) {
        if let Some(m) = &mut self.unseen {
            m.rename(loads, fixes);
            if let Some(why) = m.unseen() {
                self.failure = Some(format!("the reflected part's prestress is unresolved: {why}"));
            }
        }
    }
}

pub fn cells_of(h: f64, depth: u8) -> String {
    if depth == 0 { format!("cells of {h} mm") } else { format!("cells of {h} mm split to {} mm", h / f64::from(1u32 << depth)) }
}

pub fn thin_left_warning(cells: usize, at: V3, of: &str) -> String {
    format!(
        "a feature thinner than {THIN} of its cells is left: {cells} {of}, one centred at {at:?}, hold material or air thinner than {THIN} \
         cells across beyond a taper's edge (a fin, a web or a ligament, which they hold too stiff and read only in part; a slit or a \
         clearance, whose sides they move as one). Refine (res r) to cells under a quarter of its thickness"
    )
}

pub fn material_left_warning(cells: usize, at: V3, of: &str) -> String {
    format!("{}. Refine (res r) to cells under a quarter of its thickness", material_left_what(cells, at, of))
}

pub fn interface_shared_what(cells: usize, at: V3, plane: f64, of: &str) -> String {
    format!(
        "an interface between materials less than half a cell off a plane of cells of {plane} mm: {cells} {of}, one centred at {at:?}, \
         hold a face parallel to that plane between their centres and it; a cell takes its centre's value, so these cells and those twice \
         as coarse both place the face on the plane, and their agreement does not show the error of its place (a band of another \
         stiffness or conductivity read as if it ran to the plane)"
    )
}

pub fn interface_stepped_what(cells: usize, at: V3, of: &str) -> String {
    format!(
        "an interface between materials that is not flat along the cells: {cells} {of}, one centred at {at:?}, hold two materials not as \
         layers along one axis, alike across their row (a face oblique to the cells, or curved, or its edge); a cell takes its centre's \
         value, so the cells along the face are a stair of one material or the other on any cells, and their agreement does not show its \
         error (a soft band's face turned a degree read 36 times its stress; an insulating face turned 2, 9 K low). Turn the part so the \
         face lies along an axis"
    )
}

pub fn material_left_what(cells: usize, at: V3, of: &str) -> String {
    format!(
        "a material thinner than {THIN} of its cells is left: {cells} {of}, one centred at {at:?}, are not of one material \
         (a property varies across them) and what they hold is held {THIN} cells across nowhere within {THIN} of them (a layer or a \
         strip of another conductivity, stiffness, density or yield), so each takes one value for it: the feature lost, or filling the cell"
    )
}

pub fn glued_warning(cells: usize, at: V3, width: f64, of: &str) -> String {
    glued_warning_with(cells, at, width, of, true)
}

pub(crate) fn glued_warning_with(cells: usize, at: V3, width: f64, of: &str, solved: bool) -> String {
    let (took, answers) = if solved { ("solved the part", "are") } else { ("sets the part up", "would be") };
    let what = if width > 0.0 {
        format!(
            "the narrowest about {width} mm wide, at {at:?}. The study {took} with the gap filled: its answers {answers} the filled part's. \
             Cells of {} mm or finer part it, split to an eighth (a claim's, checked on cells four times as coarse: (res {})); or close the gap \
             in the model",
            4.0 * width,
            width
        )
    } else {
        format!(
            "at {at:?} one whose sides bounds do not show joined, though no air was found between them (a hairline, or material too thin \
             for them to show solid). The study {took} joined there. Join the pieces with overlapping material, or open the gap"
        )
    };
    format!(
        "a gap is glued shut: {cells} {of} hold material on both sides of air too thin for their samples to part, which the part \
         is not shown to join round within the cells about them (a slit, a saw cut, a clearance between parts); {what}"
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn report_name_replaces_every_load_and_fix_name() {
        let unseen_load = SurfaceMeasure {
            name: "old_press".into(),
            kind: "load".into(),
            subject: Some(Subject::Load(1)),
            covered: 2.0,
            lines: 5.0,
            uncertainty: 0.1,
            shortfall: 2.9,
            excess: 0.0,
            unused_pressure: false,
            spread: [0.0; 3],
        };
        let unseen_fix = SurfaceMeasure {
            name: "old_seat".into(),
            kind: "fix".into(),
            subject: Some(Subject::Fix(0)),
            covered: 1.0,
            lines: 4.0,
            uncertainty: 0.1,
            shortfall: 2.9,
            excess: 0.0,
            unused_pressure: false,
            spread: [0.0; 3],
        };
        let mut buckle = Buckle::failed(format!("the reflected part's prestress is unresolved: {}", unseen_load.unseen().unwrap()));
        buckle.unseen = Some(Box::new(unseen_load.clone()));
        let mut report = Report {
            applied: vec![("body".into(), [0.0; 3]), ("old_push".into(), [1.0, 0.0, 0.0]), ("old_press".into(), [0.0, 1.0, 0.0])],
            reactions: vec![("old_seat".into(), [0.0; 3]), ("old_wall".into(), [0.0; 3]), ("old_pin".into(), [0.0; 3])],
            free_motions: vec![("old_pin".into(), vec![("slide along (1, 0, 0) (mm)".into(), 0.2)])],
            free_motion_fixes: vec![2],
            load_spread: vec![("old_push".into(), [0.1; 3]), ("old_press".into(), [1.0; 3])],
            surface_measures: vec![unseen_fix, unseen_load],
            incomplete: vec![
                Incomplete::Pressure { applied: 2, at: [1.0, 2.0, 3.0], lost: 0.5, variation: 0.1, meant: 1.0 },
                Incomplete::DuplicateCut { fix: 1 },
                Incomplete::SharedHold { fixes: [0, 2], at: [0.0; 3] },
                Incomplete::Held(HeldIssue::AbsorbedActed { fix: 1, at: [0.0; 3], by: Actor::Load { index: 0, heat: false }, refine: 0.25 }),
                Incomplete::Held(HeldIssue::DroppedActed { fix: 1, at: [0.0; 3], by: Actor::Load { index: 0, heat: true } }),
                Incomplete::Held(HeldIssue::SliverActed { fix: 1, at: [0.0; 3], by: Actor::Film(0) }),
                Incomplete::Held(HeldIssue::LipActed {
                    fix: 1,
                    thin: 0.01,
                    at: [0.0; 3],
                    area: 1.0,
                    limit: 0.1,
                    two_cells: 1.0,
                    within: true,
                    by: Actor::Load { index: 1, heat: false },
                }),
                Incomplete::Held(HeldIssue::AbsorbedSlivers { fix: 2, volume: 0.001, cells: 3, at: [0.0; 3] }),
            ],
            buckle: Some(buckle),
            warnings_raw: vec![
                Warning::ContactCorner { fix: 0, area: 1.5, owners: vec![1, 2] },
                Warning::IdleLip { fix: 1, thin: 0.01, at: [0.0; 3], area: 1.0, limit: 0.1, two_cells: 1.0, held_by: Some(2) },
                Warning::IdleLip { fix: 1, thin: 0.01, at: [0.0; 3], area: 1.0, limit: 0.1, two_cells: 1.0, held_by: None },
                Warning::Held(HeldIssue::AbsorbedSlivers { fix: 2, volume: 0.001, cells: 3, at: [0.0; 3] }),
                Warning::LoadInsideFix { load: 0, heat: false, share: 0.8 },
                Warning::LoadNearSupport { load: 1, share: 0.9, margin: 2.0 },
                Warning::UnseenMeasure { measure: 0 },
                Warning::UnseenMeasure { measure: 1 },
                Warning::PressureLost { load: 1, lost: 2.0, all: 5.0, solved: true },
                Warning::BucklingUnresolved,
            ],
            ..Report::default()
        };
        report.render_warnings(&["old_push", "old_press"], &["old_seat", "old_wall", "old_pin"]);
        let mut back: Report = serde_json::from_slice(&serde_json::to_vec(&report).unwrap()).unwrap();
        back.name(&["new_shove", "new_flank"], &["new_cradle", "new_zeta", "new_alpha"]);

        assert_eq!(back.applied.iter().map(|e| e.0.as_str()).collect::<Vec<_>>(), ["body", "new_shove", "new_flank"]);
        assert_eq!(back.reactions.iter().map(|e| e.0.as_str()).collect::<Vec<_>>(), ["new_cradle", "new_zeta", "new_alpha"]);
        assert_eq!(back.free_motions[0].0, "new_alpha");
        assert_eq!(back.load_spread.iter().map(|e| e.0.as_str()).collect::<Vec<_>>(), ["new_shove", "new_flank"]);
        assert_eq!(back.surface_measures.iter().map(|m| m.name.as_str()).collect::<Vec<_>>(), ["new_cradle", "new_flank"]);

        let reasons: Vec<String> = back.incomplete.iter().map(|e| e.reason(&back)).collect();
        let all_text = format!("{}\n{}\n{}", back.warnings.join("\n"), reasons.join("\n"), back.buckle.as_ref().unwrap().failure.as_deref().unwrap_or(""));
        for old in ["old_push", "old_press", "old_seat", "old_wall", "old_pin"] {
            assert!(!all_text.contains(old), "stale {old:?} in:\n{all_text}");
        }
        assert!(back.warnings[0].contains("contact 'new_cradle' leaves") && back.warnings[0].contains("('new_alpha', 'new_zeta')"), "{}", back.warnings[0]);
        assert!(back.warnings[1].contains("fix 'new_zeta'") && back.warnings[1].contains("which fix 'new_alpha' holds"), "{}", back.warnings[1]);
        assert!(back.warnings[6].contains("fix 'new_cradle' acts on"), "{}", back.warnings[6]);
        assert!(back.warnings[7].contains("load 'new_flank' acts on"), "{}", back.warnings[7]);
        assert!(back.warnings[8].contains("load 'new_flank' (a pressure)"), "{}", back.warnings[8]);
        assert!(back.warnings[9].contains("buckling not resolved:") && back.warnings[9].contains("load 'new_flank'"), "{}", back.warnings[9]);
        assert!(back.buckle.as_ref().unwrap().failure.as_deref().unwrap().contains("load 'new_flank'"));
        assert!(reasons[3].contains("fix 'new_zeta'") && reasons[3].contains("load 'new_shove'"), "{}", reasons[3]);
        assert!(reasons[4].contains("fix 'new_zeta'") && reasons[4].contains("source 'new_shove'"), "{}", reasons[4]);
        assert!(reasons[5].contains("fix 'new_zeta'") && reasons[5].contains("film 'new_cradle'"), "{}", reasons[5]);
        assert!(reasons[6].contains("fix 'new_zeta'") && reasons[6].contains("load 'new_flank'"), "{}", reasons[6]);
        assert!(reasons[7].contains("fix 'new_alpha'"), "{}", reasons[7]);
        assert!(back.valid_ordinals(2, 3, true));

        back.name(&["new_flank", "new_shove"], &["new_alpha", "new_cradle", "new_zeta"]);
        assert_eq!(back.applied.iter().map(|e| e.0.as_str()).collect::<Vec<_>>(), ["body", "new_flank", "new_shove"]);
        assert_eq!(back.reactions.iter().map(|e| e.0.as_str()).collect::<Vec<_>>(), ["new_alpha", "new_cradle", "new_zeta"]);
        assert_eq!(back.free_motions[0].0, "new_zeta");
        assert_eq!(back.load_spread.iter().map(|e| e.0.as_str()).collect::<Vec<_>>(), ["new_flank", "new_shove"]);
        assert_eq!(back.surface_measures.iter().map(|m| m.name.as_str()).collect::<Vec<_>>(), ["new_alpha", "new_shove"]);
        let swapped_reasons: Vec<String> = back.incomplete.iter().map(|e| e.reason(&back)).collect();
        assert!(swapped_reasons[0].contains("pressure load 'new_shove'"), "{}", swapped_reasons[0]);
        assert!(swapped_reasons[1].contains("fix 'new_cradle'"), "{}", swapped_reasons[1]);
        assert!(swapped_reasons[2].contains("fixes 'new_alpha' and 'new_zeta'"), "{}", swapped_reasons[2]);
        assert!(swapped_reasons[3].contains("fix 'new_cradle'") && swapped_reasons[3].contains("load 'new_flank'"), "{}", swapped_reasons[3]);
        assert!(swapped_reasons[5].contains("fix 'new_cradle'") && swapped_reasons[5].contains("film 'new_alpha'"), "{}", swapped_reasons[5]);
        assert!(swapped_reasons[6].contains("fix 'new_cradle'") && swapped_reasons[6].contains("load 'new_shove'"), "{}", swapped_reasons[6]);
        assert!(back.warnings[0].contains("contact 'new_alpha' leaves") && back.warnings[0].contains("('new_cradle', 'new_zeta')"), "{}", back.warnings[0]);
        assert!(back.warnings[9].contains("buckling not resolved:") && back.warnings[9].contains("load 'new_shove'"), "{}", back.warnings[9]);

        back.warnings_raw.push(Warning::Plain("buckles at 0.50 of the loads".into()));
        back.render_warnings(&["new_flank", "new_shove"], &["new_alpha", "new_cradle", "new_zeta"]);
        assert!(back.warnings.iter().any(|w| w.starts_with("buckles")));
        assert!(back.warnings.iter().any(|w| w.starts_with("buckling not resolved")));
        back.drop_buckling_warnings();
        assert_eq!(back.warnings.len(), back.warnings_raw.len());
        back.name(&["load_a", "load_b"], &["fix_a", "fix_b", "fix_c"]);
        assert!(back.warnings.iter().all(|w| !w.starts_with("buckles") && !w.starts_with("buckling not resolved")), "{:?}", back.warnings);
    }

    #[test]
    fn out_of_range_ordinals_fail_validation_and_never_panic() {
        let valid_measure = |subject| SurfaceMeasure { name: "m".into(), kind: "load".into(), subject, ..Default::default() };
        let base = || {
            let mut r = Report {
                applied: vec![("body".into(), [0.0; 3]), ("l0".into(), [1.0, 0.0, 0.0])],
                reactions: vec![("f0".into(), [0.0; 3])],
                load_spread: vec![("l0".into(), [0.1; 3])],
                free_motions: vec![("f0".into(), vec![])],
                free_motion_fixes: vec![0],
                surface_measures: vec![valid_measure(Some(Subject::Load(0)))],
                warnings_raw: vec![Warning::LoadNearSupport { load: 0, share: 1.0, margin: 1.0 }],
                ..Report::default()
            };
            r.render_warnings(&["l0"], &["f0"]);
            r
        };
        assert!(base().valid_ordinals(1, 1, true));

        let bad_cases: Vec<(&str, Report)> = vec![
            ("surface_measure load", {
                let mut r = base();
                r.surface_measures[0].subject = Some(Subject::Load(1));
                r
            }),
            ("surface_measure fix", {
                let mut r = base();
                r.surface_measures[0].subject = Some(Subject::Fix(1));
                r
            }),
            ("surface_measure none", {
                let mut r = base();
                r.surface_measures[0].subject = None;
                r
            }),
            ("held_issue fix", {
                let mut r = base();
                r.incomplete.push(Incomplete::Held(HeldIssue::AbsorbedSlivers { fix: 1, volume: 0.1, cells: 1, at: [0.0; 3] }));
                r
            }),
            ("held_issue load actor", {
                let mut r = base();
                r.incomplete.push(Incomplete::Held(HeldIssue::DroppedActed { fix: 0, at: [0.0; 3], by: Actor::Load { index: 1, heat: false } }));
                r
            }),
            ("held_issue film actor", {
                let mut r = base();
                r.incomplete.push(Incomplete::Held(HeldIssue::SliverActed { fix: 0, at: [0.0; 3], by: Actor::Film(1) }));
                r
            }),
            ("incomplete pressure", {
                let mut r = base();
                r.incomplete.push(Incomplete::Pressure { applied: 2, at: [0.0; 3], lost: 1.0, variation: 0.0, meant: 1.0 });
                r
            }),
            ("incomplete duplicate cut", {
                let mut r = base();
                r.incomplete.push(Incomplete::DuplicateCut { fix: 1 });
                r
            }),
            ("incomplete shared hold", {
                let mut r = base();
                r.incomplete.push(Incomplete::SharedHold { fixes: [0, 1], at: [0.0; 3] });
                r
            }),
            ("warning load", {
                let mut r = base();
                r.warnings_raw = vec![Warning::PressureLost { load: 1, lost: 1.0, all: 2.0, solved: true }];
                r
            }),
            ("warning contact owner", {
                let mut r = base();
                r.warnings_raw = vec![Warning::ContactCorner { fix: 0, area: 1.0, owners: vec![1] }];
                r
            }),
            ("warning idle lip held_by", {
                let mut r = base();
                r.warnings_raw = vec![Warning::IdleLip { fix: 0, thin: 0.01, at: [0.0; 3], area: 1.0, limit: 0.1, two_cells: 1.0, held_by: Some(1) }];
                r
            }),
            ("warning unseen measure", {
                let mut r = base();
                r.warnings_raw = vec![Warning::UnseenMeasure { measure: 1 }];
                r
            }),
            ("free_motion_fixes oob", {
                let mut r = base();
                r.free_motion_fixes = vec![1];
                r
            }),
            ("free_motion_fixes len", {
                let mut r = base();
                r.free_motion_fixes.clear();
                r
            }),
            ("buckle unseen oob", {
                let mut r = base();
                let mut b = Buckle::failed("unresolved".into());
                b.unseen = Some(Box::new(valid_measure(Some(Subject::Load(1)))));
                r.buckle = Some(b);
                r
            }),
            ("possible_cuts oob", {
                let mut r = base();
                r.possible_cuts.push((1, 0, 0.0));
                r
            }),
            ("possible_cuts invalid axis", {
                let mut r = base();
                r.possible_cuts.push((0, 3, 0.0));
                r
            }),
            ("unstated_holds oob", {
                let mut r = base();
                r.unstated_holds.push(1);
                r
            }),
            ("warnings length mismatch", {
                let mut r = base();
                r.warnings_raw.clear();
                r
            }),
        ];
        for (label, r) in bad_cases {
            assert!(!r.valid_ordinals(1, 1, true), "expected invalid for {label}");
        }

        let empty = Report::default();
        for inc in [
            Incomplete::Pressure { applied: 5, at: [0.0; 3], lost: 1.0, variation: 0.0, meant: 1.0 },
            Incomplete::DuplicateCut { fix: 5 },
            Incomplete::SharedHold { fixes: [3, 4], at: [0.0; 3] },
            Incomplete::Held(HeldIssue::DroppedActed { fix: 2, at: [0.0; 3], by: Actor::Load { index: 7, heat: false } }),
            Incomplete::Held(HeldIssue::SliverActed { fix: 2, at: [0.0; 3], by: Actor::Film(7) }),
        ] {
            assert!(!inc.reason(&empty).is_empty());
        }
    }
}
