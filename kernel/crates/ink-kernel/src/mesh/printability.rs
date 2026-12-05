use super::analysis::{Mesh, find};
use ink_core::V3;
use ink_core::v3::{cross, dot, norm, normal, sub};
use rayon::prelude::*;
use serde::Serialize;
use std::collections::HashMap;
use std::ops::Range;

/// A flat underside faces down within this (`n_z < -FLAT`).
const FLAT: f64 = 0.95;
/// mm above the bed a lifted flat face is looked for.
const LIFT_BAND: f64 = 3.0;
/// A hole is a floating ring when more of its rim than this is over air.
const RING_FREE: f64 = 0.75;
/// Bridges are parallel within this sine of the angle between them.
const PARALLEL: f64 = 0.1;
const MAX_LAYERS: f64 = 100_000.0;
const MAX_CELLS: usize = 50_000_000;
const MAX_ROWS: f64 = 4096.0;
const MAX_BANDS: f64 = 1024.0;
/// mm: a nanometre keeps half a layer and a quarter step nonzero, where a subnormal rounds to 0.
const MIN_LENGTH: f64 = 1e-6;

#[derive(Clone, Copy, Debug, Serialize)]
pub struct PrintCheckOpts {
    /// Layer height, mm.
    pub layer_h: f64,
    /// Steepest overhang printed without support, degrees from vertical.
    pub max_angle_deg: f64,
    /// Bead width, mm.
    pub nozzle_w: f64,
}

impl Default for PrintCheckOpts {
    fn default() -> Self {
        PrintCheckOpts { layer_h: 0.2, max_angle_deg: 45.0, nozzle_w: 0.4 }
    }
}

impl PrintCheckOpts {
    pub fn invalid(&self) -> Option<String> {
        let length = |x: f64| x >= MIN_LENGTH && x.is_finite();
        if !length(self.layer_h) {
            Some(format!("layer height {} mm is not a length of at least {MIN_LENGTH} mm", self.layer_h))
        } else if !length(self.nozzle_w) {
            Some(format!("bead width {} mm is not a length of at least {MIN_LENGTH} mm", self.nozzle_w))
        } else if !(self.max_angle_deg > 0.0 && self.max_angle_deg < 90.0) {
            Some(format!("overhang limit {}° is not between 0° and 90°", self.max_angle_deg))
        } else {
            None
        }
    }
}

#[derive(Clone, Debug, Serialize)]
pub struct LiftedFace {
    pub z: f64,
    pub gap: f64,
    pub area: f64,
    pub centroid: V3,
}

#[derive(Clone, Debug, Serialize)]
pub struct OverhangCluster {
    pub area: f64,
    pub centroid: V3,
    pub steepest_deg: f64,
}

#[derive(Clone, Debug, Serialize)]
pub struct FloatingIsland {
    pub z: f64,
    pub area: f64,
    pub centroid: [f64; 2],
}

#[derive(Clone, Debug, Serialize)]
pub struct FloatingRing {
    pub z: f64,
    pub center: [f64; 2],
    pub diameter: f64,
    pub unsupported_pct: f64,
}

#[derive(Clone, Debug, Default, Serialize)]
pub struct PrintReport {
    pub z_min: f64,
    /// Flat underside area (mm²) at or below the first-layer slice plane (`z_min + 0.5 * layer_h`).
    pub bed_contact_area: f64,
    pub bed_footprint_area: f64,
    pub lifted_face: Option<LiftedFace>,
    /// Total overhanging area (mm²) by face angle alone (bridges included; see `floating_rings`).
    pub overhang_area: f64,
    /// Individually reported connected overhang clusters above the minimum cluster area.
    pub overhang_clusters: Vec<OverhangCluster>,
    pub floating_islands: Vec<FloatingIsland>,
    pub floating_rings: Vec<FloatingRing>,
    pub unread: Option<String>,
}

impl PrintReport {
    pub fn has_issues(&self) -> bool {
        self.lifted_face.is_some() || !self.overhang_clusters.is_empty() || !self.floating_islands.is_empty() || !self.floating_rings.is_empty() || self.unread.is_some()
    }

    pub fn summary_warnings(&self) -> Vec<String> {
        let mut w = vec![];
        if let Some(u) = &self.unread {
            w.push(format!("not checked: {u}"));
        }
        if let Some(l) = &self.lifted_face {
            w.push(format!(
                "lifted plate: a {:.1} mm² flat face {:.2} mm above the bed at ({:.1}, {:.1}) rests on {:.1} mm² of bed contact",
                l.area, l.gap, l.centroid[0], l.centroid[1], self.bed_contact_area
            ));
        }
        if let Some(c) = self.overhang_clusters.first() {
            w.push(format!(
                "overhang: {:.1} mm² leans past the limit; largest {:.1} mm² at ({:.1}, {:.1}, {:.1}), up to {:.0}° from vertical",
                self.overhang_area, c.area, c.centroid[0], c.centroid[1], c.centroid[2], c.steepest_deg
            ));
        }
        for i in &self.floating_islands {
            w.push(format!("floating island: {:.1} mm² starts in mid-air at z {:.2}, ({:.1}, {:.1})", i.area, i.z, i.centroid[0], i.centroid[1]));
        }
        for r in &self.floating_rings {
            w.push(format!(
                "floating ring: Ø{:.1} mm hole at ({:.1}, {:.1}) starts {:.0}% over air at z {:.2}; bridge it in steps",
                r.diameter, r.center[0], r.center[1], r.unsupported_pct, r.z
            ));
        }
        w
    }
}

pub fn is_overhang_face(normal: V3, tri_z_max: f64, z_min: f64, opts: &PrintCheckOpts) -> bool {
    let l = norm(normal);
    l > 0.0 && normal[2] / l < -opts.max_angle_deg.to_radians().sin() && tri_z_max > z_min + 0.5 * opts.layer_h
}

pub fn check(mesh: &Mesh, opts: &PrintCheckOpts) -> PrintReport {
    let o = *opts;
    if let Some(why) = o.invalid() {
        return PrintReport { unread: Some(why), ..Default::default() };
    }
    let s = weld(mesh);
    let (lo, hi) = s.bounds();
    if !lo[2].is_finite() {
        return PrintReport::default();
    }
    let z_min = lo[2];
    let mut r = PrintReport { z_min, ..Default::default() };
    if !(0..3).all(|k| (hi[k] - lo[k]).is_finite()) {
        r.unread = Some("coordinates too far apart to measure".into());
        return r;
    }
    let bed = z_min + 0.5 * o.layer_h;
    let (mut lift, mut over) = (vec![], vec![]);
    for (i, t) in s.tris.iter().enumerate() {
        let (n, area, (zlo, zhi)) = (s.normal(t), s.area(t), s.z_range(t));
        let nz = n[2] / norm(n).max(f64::MIN_POSITIVE);
        if nz < -FLAT {
            r.bed_contact_area += s.area_below(t, bed);
            if zlo > bed && zhi <= z_min + LIFT_BAND {
                lift.push(i);
            }
        }
        if is_overhang_face(n, zhi, z_min, &o) {
            r.overhang_area += area;
            over.push(i);
        }
    }
    match footprint(&s, Grid::new(lo[1], hi[1], o.layer_h), MAX_CELLS) {
        Some(a) => r.bed_footprint_area = a.max(r.bed_contact_area),
        None => {
            r.bed_footprint_area = r.bed_contact_area;
            r.unread = Some(format!("{} triangles, past the {MAX_CELLS} the footprint is read from; lifted plates not read", s.tris.len()));
        }
    }

    let mut parent = vec![0; s.pts.len()];
    let faces = clusters(&s, &lift, &mut parent);
    if let Some(f) = faces.iter().max_by(|a, b| s.sum_area(a).total_cmp(&s.sum_area(b))) {
        let (area, c) = (s.sum_area(f), s.centroid(f));
        if area > 5.0 * r.bed_contact_area && r.bed_contact_area < 0.2 * r.bed_footprint_area {
            r.lifted_face = Some(LiftedFace { z: c[2], gap: c[2] - z_min, area, centroid: c });
        }
    }
    r.overhang_clusters = clusters(&s, &over, &mut parent)
        .iter()
        .map(|c| OverhangCluster {
            area: s.sum_area(c),
            centroid: s.centroid(c),
            steepest_deg: c.iter().map(|&i| (-s.normal(&s.tris[i])[2] / norm(s.normal(&s.tris[i]))).clamp(-1.0, 1.0).asin().to_degrees()).fold(0.0, f64::max),
        })
        .filter(|c| c.area >= o.nozzle_w * o.nozzle_w)
        .collect();
    r.overhang_clusters.sort_by(|a, b| b.area.total_cmp(&a.area));
    r.overhang_clusters.truncate(5);

    match layers(&s, z_min, hi[2], &o) {
        Ok(found) => (r.floating_islands, r.floating_rings) = found,
        Err(why) => r.unread = Some(r.unread.map_or(why.clone(), |u| format!("{u}; {why}"))),
    }
    r
}

struct Solid {
    pts: Vec<V3>,
    tris: Vec<[u32; 3]>,
}

fn key(a: u32, b: u32) -> u64 {
    ((a.min(b) as u64) << 32) | a.max(b) as u64
}

fn weld(m: &Mesh) -> Solid {
    let (mut ids, mut pts) = (HashMap::with_capacity(m.verts.len()), vec![]);
    let map: Vec<Option<u32>> = m
        .verts
        .iter()
        .map(|p| {
            p.iter().all(|c| c.is_finite()).then(|| {
                *ids.entry(p.map(|c| (c + 0.0).to_bits())).or_insert_with(|| {
                    pts.push(*p);
                    pts.len() as u32 - 1
                })
            })
        })
        .collect();
    let tris: Vec<[u32; 3]> = m
        .tris
        .iter()
        .filter_map(|t| {
            let t = [0, 1, 2].map(|k| map.get(t[k] as usize).copied().flatten());
            let [Some(a), Some(b), Some(c)] = t else { return None };
            (a != b && b != c && c != a).then_some([a, b, c])
        })
        .collect();
    let mut s = Solid { pts, tris };
    let flat: Vec<bool> = s.tris.iter().map(|t| s.degenerate(t)).collect();
    let mut shell: Vec<u32> = (0..s.tris.len() as u32).collect();
    let mut edges: HashMap<u64, (i32, Option<u32>)> = HashMap::with_capacity(s.tris.len() * 2);
    for (i, t) in s.tris.iter().enumerate() {
        for e in 0..3 {
            let (a, b) = (t[e], t[(e + 1) % 3]);
            let (n, by) = edges.entry(key(a, b)).or_default();
            *n += if a < b { 1 } else { -1 };
            if flat[i] {
                continue;
            }
            match *by {
                Some(j) => {
                    let (r, q) = (find(&mut shell, i as u32), find(&mut shell, j));
                    shell[r as usize] = q;
                }
                None => *by = Some(i as u32),
            }
        }
    }
    let mut closed = vec![true; s.tris.len()];
    for &(n, by) in edges.values() {
        if let (true, Some(j)) = (n != 0, by) {
            closed[find(&mut shell, j) as usize] = false;
        }
    }
    let mut volume = vec![0.0; s.tris.len()];
    for (i, t) in s.tris.iter().enumerate().filter(|&(i, _)| !flat[i]) {
        let r = find(&mut shell, i as u32) as usize;
        let o = s.p(s.tris[r][0]);
        let [a, b, c] = t.map(|v| sub(s.p(v), o));
        volume[r] += dot(a, cross(b, c));
    }
    let total: f64 = (0..s.tris.len()).filter(|&r| shell[r] == r as u32 && closed[r]).map(|r| volume[r]).sum();
    if total < 0.0 {
        for i in 0..s.tris.len() {
            if !flat[i] && closed[find(&mut shell, i as u32) as usize] {
                s.tris[i].swap(1, 2);
            }
        }
    }
    s
}

impl Solid {
    fn p(&self, i: u32) -> V3 {
        self.pts[i as usize]
    }
    fn normal(&self, t: &[u32; 3]) -> V3 {
        normal(t.map(|i| self.p(i)))
    }
    fn area(&self, t: &[u32; 3]) -> f64 {
        0.5 * norm(self.normal(t))
    }
    fn degenerate(&self, t: &[u32; 3]) -> bool {
        let p = t.map(|i| self.p(i));
        let d = [sub(p[1], p[0]), sub(p[2], p[0]), sub(p[2], p[1])];
        let m = d.iter().flatten().fold(0.0f64, |m, x| m.max(x.abs()));
        if m == 0.0 || !m.is_finite() {
            return m == 0.0;
        }
        let d = d.map(|v| v.map(|x| x / m));
        norm(cross(d[0], d[1])) <= 1e-12 * d.iter().map(|&v| dot(v, v)).fold(0.0, f64::max)
    }
    fn area_below(&self, t: &[u32; 3], z: f64) -> f64 {
        let p = t.map(|i| self.p(i));
        let (mut poly, mut n) = ([[0.0; 3]; 4], 0);
        for i in 0..3 {
            let (a, b) = (p[i], p[(i + 1) % 3]);
            if a[2] <= z {
                poly[n] = a;
                n += 1;
            }
            if (a[2] <= z) != (b[2] <= z) {
                let s = (z - a[2]) / (b[2] - a[2]);
                poly[n] = std::array::from_fn(|k| a[k] + s * (b[k] - a[k]));
                n += 1;
            }
        }
        (1..n.saturating_sub(1)).map(|i| 0.5 * norm(normal([poly[0], poly[i], poly[i + 1]]))).sum()
    }
    fn z_range(&self, t: &[u32; 3]) -> (f64, f64) {
        let z = t.map(|i| self.p(i)[2]);
        (z[0].min(z[1]).min(z[2]), z[0].max(z[1]).max(z[2]))
    }
    fn bounds(&self) -> (V3, V3) {
        self.tris.iter().filter(|t| !self.degenerate(t)).flatten().fold(([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]), |(lo, hi), &i| {
            let p = self.p(i);
            (std::array::from_fn(|k| lo[k].min(p[k])), std::array::from_fn(|k| hi[k].max(p[k])))
        })
    }
    fn sum_area(&self, ts: &[usize]) -> f64 {
        ts.iter().map(|&i| self.area(&self.tris[i])).sum()
    }
    fn centroid(&self, ts: &[usize]) -> V3 {
        let (mut c, mut w) = ([0.0; 3], 0.0);
        for &i in ts {
            let (t, a) = (self.tris[i], self.area(&self.tris[i]));
            for k in 0..3 {
                c[k] += a * (self.p(t[0])[k] + self.p(t[1])[k] + self.p(t[2])[k]) / 3.0;
            }
            w += a;
        }
        c.map(|x| x / w.max(f64::MIN_POSITIVE))
    }
}

fn clusters(s: &Solid, ts: &[usize], parent: &mut [u32]) -> Vec<Vec<usize>> {
    for &i in ts {
        s.tris[i].iter().for_each(|&v| parent[v as usize] = v);
    }
    for &i in ts {
        let t = s.tris[i];
        let r0 = find(parent, t[0]);
        for &v in &t[1..] {
            let r = find(parent, v);
            parent[r as usize] = r0;
        }
    }
    let mut groups: HashMap<u32, Vec<usize>> = HashMap::new();
    for &i in ts {
        groups.entry(find(parent, s.tris[i][0])).or_default().push(i);
    }
    groups.into_values().collect()
}

struct Grid {
    y0: f64,
    dy: f64,
    rows: usize,
}

impl Grid {
    fn new(y0: f64, y1: f64, h: f64) -> Grid {
        Grid::of(y0, y1, ((y1 - y0) / h).ceil().clamp(1.0, MAX_ROWS) as usize, h)
    }
    fn of(y0: f64, y1: f64, rows: usize, h: f64) -> Grid {
        Grid { y0, dy: if y1 > y0 { (y1 - y0) / rows as f64 } else { h }, rows }
    }
    fn y(&self, j: u32) -> f64 {
        self.y0 + (j as f64 + 0.5) * self.dy
    }
    fn rows(&self, a: f64, b: f64) -> Range<u32> {
        let n = self.rows as f64;
        let lo = (((a - self.y0) / self.dy - 0.5).ceil() - 1.0).clamp(0.0, n);
        let hi = (((b - self.y0) / self.dy - 0.5).floor() + 2.0).clamp(lo, n);
        lo as u32..hi as u32
    }
}

fn crossing(p: [f64; 2], q: [f64; 2], y: f64) -> Option<f64> {
    ((p[1] > y) != (q[1] > y)).then(|| p[0] + (y - p[1]) * (q[0] - p[0]) / (q[1] - p[1]))
}

fn footprint(s: &Solid, mut g: Grid, cap: usize) -> Option<f64> {
    let ys = |t: &[u32; 3]| {
        let y = t.map(|i| s.p(i)[1]);
        (y[0].min(y[1]).min(y[2]), y[0].max(y[1]).max(y[2]))
    };
    loop {
        let n: usize = s.tris.par_iter().map(|t| g.rows(ys(t).0, ys(t).1).len()).sum();
        if n <= cap {
            break;
        }
        if g.rows == 1 {
            return None;
        }
        let rows = (g.rows / 2).min((g.rows as f64 * cap as f64 / n as f64) as usize).max(1);
        g = Grid::of(g.y0, g.y0 + g.dy * g.rows as f64, rows, g.dy);
    }
    let g = &g;
    let mut spans: Vec<(u32, f64, f64)> = s
        .tris
        .par_iter()
        .flat_map_iter(|t| {
            let p = t.map(|i| [s.p(i)[0], s.p(i)[1]]);
            let (ya, yb) = ys(t);
            g.rows(ya, yb).filter_map(move |j| {
                let xs = (0..3).filter_map(|e| crossing(p[e], p[(e + 1) % 3], g.y(j)));
                let (a, b) = xs.fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), x| (a.min(x), b.max(x)));
                (a <= b).then_some((j, a, b))
            })
        })
        .collect();
    debug_assert!(spans.len() <= cap);
    spans.par_sort_unstable_by(|a, b| a.0.cmp(&b.0).then(a.1.total_cmp(&b.1)));
    let (mut sum, mut cur): (f64, Option<(u32, f64, f64)>) = (0.0, None);
    for sp in spans {
        cur = match cur {
            Some((j, a, b)) if j == sp.0 && sp.1 <= b => Some((j, a, b.max(sp.2))),
            Some((_, a, b)) => {
                sum += b - a;
                Some(sp)
            }
            None => Some(sp),
        };
    }
    Some((sum + cur.map_or(0.0, |c| c.2 - c.1)) * g.dy)
}

fn wind(a: [f64; 2], b: [f64; 2], p: [f64; 2]) -> i32 {
    match crossing(a, b, p[1]) {
        Some(x) if x > p[0] => {
            if b[1] > a[1] {
                1
            } else {
                -1
            }
        }
        _ => 0,
    }
}

fn to_segment2(a: [f64; 2], b: [f64; 2], p: [f64; 2]) -> f64 {
    let (d, e) = ([b[0] - a[0], b[1] - a[1]], [p[0] - a[0], p[1] - a[1]]);
    let l = d[0] * d[0] + d[1] * d[1];
    let t = if l > 0.0 { ((d[0] * e[0] + d[1] * e[1]) / l).clamp(0.0, 1.0) } else { 0.0 };
    (e[0] - t * d[0]).powi(2) + (e[1] - t * d[1]).powi(2)
}

fn between_segments2(a: [f64; 2], b: [f64; 2], p: [f64; 2], q: [f64; 2]) -> f64 {
    let side = |o: [f64; 2], u: [f64; 2], v: [f64; 2]| (u[0] - o[0]) * (v[1] - o[1]) - (u[1] - o[1]) * (v[0] - o[0]);
    let apart = |x: f64, y: f64| (x > 0.0 && y < 0.0) || (x < 0.0 && y > 0.0);
    let boxes = (0..2).all(|k| a[k].max(b[k]) >= p[k].min(q[k]) && p[k].max(q[k]) >= a[k].min(b[k]));
    if boxes && apart(side(a, b, p), side(a, b, q)) && apart(side(p, q, a), side(p, q, b)) {
        return 0.0;
    }
    to_segment2(a, b, p).min(to_segment2(a, b, q)).min(to_segment2(p, q, a)).min(to_segment2(p, q, b))
}

struct Contour {
    pts: Vec<[f64; 2]>,
    area: f64,
    centroid: [f64; 2],
    lo: [f64; 2],
    hi: [f64; 2],
}

impl Contour {
    fn new(pts: Vec<[f64; 2]>) -> Contour {
        let o = pts[0];
        let (mut a, mut c) = (0.0, [0.0; 2]);
        let (mut lo, mut hi) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
        for (i, p) in pts.iter().enumerate() {
            let q = pts[(i + 1) % pts.len()];
            let (u, v) = ([p[0] - o[0], p[1] - o[1]], [q[0] - o[0], q[1] - o[1]]);
            let w = u[0] * v[1] - v[0] * u[1];
            a += w;
            c = [c[0] + (u[0] + v[0]) * w, c[1] + (u[1] + v[1]) * w];
            lo = [lo[0].min(p[0]), lo[1].min(p[1])];
            hi = [hi[0].max(p[0]), hi[1].max(p[1])];
        }
        let centroid = if a != 0.0 { [o[0] + c[0] / (3.0 * a), o[1] + c[1] / (3.0 * a)] } else { [(lo[0] + hi[0]) / 2.0, (lo[1] + hi[1]) / 2.0] };
        Contour { pts, area: a / 2.0, centroid, lo, hi }
    }
    fn edges(&self) -> impl Iterator<Item = ([f64; 2], [f64; 2])> + '_ {
        self.pts.iter().enumerate().map(|(i, &p)| (p, self.pts[(i + 1) % self.pts.len()]))
    }
    fn winding(&self, p: [f64; 2]) -> i32 {
        self.edges().map(|(a, b)| wind(a, b, p)).sum()
    }
    fn boxed_in(&self, o: &Contour) -> bool {
        o.lo[0] <= self.lo[0] && o.lo[1] <= self.lo[1] && self.hi[0] <= o.hi[0] && self.hi[1] <= o.hi[1]
    }
    fn inside(&self, o: &Contour) -> bool {
        self.boxed_in(o) && o.winding(self.pts[0]) != 0
    }
}

fn slice(s: &Solid, ts: &[u32], z: f64) -> Vec<Contour> {
    let cut = |a: u32, b: u32| {
        let (p, q) = (s.p(a.min(b)), s.p(a.max(b)));
        let t = (z - p[2]) / (q[2] - p[2]);
        [p[0] + t * (q[0] - p[0]), p[1] + t * (q[1] - p[1])]
    };
    let mut segs = vec![];
    for &t in ts {
        let v = s.tris[t as usize];
        let up = v.map(|i| s.p(i)[2] >= z);
        let n = up.iter().filter(|&&u| u).count();
        if n == 0 || n == 3 {
            continue;
        }
        let i = (0..3).find(|&i| up[i] == (n == 1)).unwrap();
        let (a, b, c) = (v[i], v[(i + 1) % 3], v[(i + 2) % 3]);
        let ((e0, p0), e1) = if n == 1 { ((key(a, b), cut(a, b)), key(c, a)) } else { ((key(c, a), cut(c, a)), key(a, b)) };
        segs.push((e0, e1, p0));
    }
    let mut order: Vec<usize> = (0..segs.len()).collect();
    order.sort_unstable_by_key(|&i| segs[i].0);
    let mut used = vec![false; segs.len()];
    let mut out = vec![];
    for first in 0..segs.len() {
        if used[first] {
            continue;
        }
        let (mut pts, mut cur) = (vec![], first);
        let closed = loop {
            used[cur] = true;
            pts.push(segs[cur].2);
            let want = segs[cur].1;
            if want == segs[first].0 {
                break true;
            }
            let at = order.partition_point(|&i| segs[i].0 < want);
            match order[at..].iter().take_while(|&&i| segs[i].0 == want).find(|&&i| !used[i]) {
                Some(&i) => cur = i,
                None => break false,
            }
        };
        if closed && pts.len() >= 3 {
            out.push(Contour::new(pts));
        }
    }
    out
}

struct Floor<'a> {
    cs: &'a [Contour],
    edges: Vec<([f64; 2], [f64; 2])>,
    y0: f64,
    dy: f64,
    bands: f64,
    filed: Vec<(u32, u32)>,
    grow: f64,
}

impl<'a> Floor<'a> {
    fn new(cs: &'a [Contour], grow: f64) -> Floor<'a> {
        let edges: Vec<_> = cs.iter().flat_map(|c| c.edges()).collect();
        let (ya, yb) = cs.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), c| (a.min(c.lo[1]), b.max(c.hi[1])));
        let mut f = Floor { cs, edges, y0: 0.0, dy: 1.0, bands: 1.0, filed: vec![], grow };
        if ya > yb {
            return f;
        }
        let span = yb - ya + 2.0 * grow;
        f.bands = (span / grow).ceil().clamp(1.0, MAX_BANDS);
        (f.y0, f.dy) = (ya - grow, span / f.bands);
        for (e, (p, q)) in f.edges.iter().enumerate() {
            for b in f.band(p[1].min(q[1]) - grow)..=f.band(p[1].max(q[1]) + grow) {
                f.filed.push((b, e as u32));
            }
        }
        f.filed.sort_unstable();
        f
    }
    fn band(&self, y: f64) -> u32 {
        ((y - self.y0) / self.dy).floor().clamp(0.0, self.bands - 1.0) as u32
    }
    fn near(&self, a: f64, b: f64) -> impl Iterator<Item = ([f64; 2], [f64; 2])> + '_ {
        let (lo, hi) = (self.band(a), self.band(b));
        let from = self.filed.partition_point(|f| f.0 < lo);
        self.filed[from..].iter().take_while(move |f| f.0 <= hi).map(|f| self.edges[f.1 as usize])
    }
    fn inside(&self, p: [f64; 2]) -> bool {
        self.near(p[1], p[1]).map(|(a, b)| wind(a, b, p)).sum::<i32>() != 0
    }
    fn holds(&self, p: [f64; 2]) -> bool {
        self.inside(p) || self.near(p[1], p[1]).any(|(a, b)| to_segment2(a, b, p) <= self.grow * self.grow)
    }
    fn supports(&self, c: &Contour, holes: &[&Contour]) -> bool {
        let outline = || std::iter::once(c).chain(holes.iter().copied());
        let g2 = self.grow * self.grow;
        self.inside(c.pts[0])
            || outline().flat_map(|c| c.edges()).any(|(p, q)| {
                let (x0, x1) = (p[0].min(q[0]) - self.grow, p[0].max(q[0]) + self.grow);
                self.near(p[1].min(q[1]), p[1].max(q[1])).any(|(a, b)| a[0].max(b[0]) >= x0 && a[0].min(b[0]) <= x1 && between_segments2(a, b, p, q) <= g2)
            })
            || self.cs.iter().any(|b| b.area > 0.0 && b.boxed_in(c) && outline().map(|c| c.winding(b.pts[0])).sum::<i32>() != 0)
    }
}

struct Rim {
    pts: Vec<[f64; 2]>,
    along: Vec<f64>,
    len: f64,
}

fn samples(c: &Contour, step: f64) -> Rim {
    let len: f64 = c.edges().map(|(p, q)| (q[0] - p[0]).hypot(q[1] - p[1])).sum();
    let n = ((len / step).ceil() as usize).clamp(c.pts.len().min(8192), 8192);
    let (mut out, mut along, mut e, mut walked) = (Vec::with_capacity(n), Vec::with_capacity(n), c.edges(), 0.0);
    let (mut p, mut q) = e.next().unwrap();
    for i in 0..n {
        let want = len * i as f64 / n as f64;
        let at = loop {
            let l = (q[0] - p[0]).hypot(q[1] - p[1]);
            if want <= walked + l {
                break if l > 0.0 { (want - walked) / l } else { 0.0 };
            }
            match e.next() {
                Some(next) => {
                    walked += l;
                    (p, q) = next;
                }
                None => break 1.0,
            }
        };
        out.push([p[0] + at * (q[0] - p[0]), p[1] + at * (q[1] - p[1])]);
        along.push(want);
    }
    Rim { pts: out, along, len }
}

fn bridged(rim: &Rim, free: &[bool], o: &PrintCheckOpts) -> bool {
    let (pts, n) = (&rim.pts, rim.pts.len());
    let Some(s) = free.iter().position(|f| !f) else { return false };
    let at = |i: usize| pts[(s + i) % n];
    let dist = |p: [f64; 2], q: [f64; 2]| (q[0] - p[0]).hypot(q[1] - p[1]);
    let tol = 0.5 * o.nozzle_w.max(o.layer_h);
    let (mut dir, mut i) = (None::<[f64; 2]>, 0);
    while i < n {
        if !free[(s + i) % n] {
            i += 1;
            continue;
        }
        let start = i;
        while i < n && free[(s + i) % n] {
            i += 1;
        }
        let (a, b) = ((s + start - 1) % n, (s + i) % n);
        let walked = rim.along[b] - rim.along[a] + if b <= a { rim.len } else { 0.0 };
        if walked <= o.nozzle_w {
            continue;
        }
        let (p0, p1) = (at(start - 1), at(i));
        let l = dist(p0, p1);
        if l <= 0.0 {
            return false;
        }
        let u = [(p1[0] - p0[0]) / l, (p1[1] - p0[1]) / l];
        let off = |p: [f64; 2]| (u[0] * (p[1] - p0[1]) - u[1] * (p[0] - p0[0])).abs();
        if walked > l + tol || (start..i).any(|k| off(at(k)) > tol) || dir.is_some_and(|d| (d[0] * u[1] - d[1] * u[0]).abs() > PARALLEL) {
            return false;
        }
        dir.get_or_insert(u);
    }
    dir.is_some()
}

type Found = (Vec<FloatingIsland>, Vec<FloatingRing>);

fn layers(s: &Solid, z_min: f64, z_max: f64, o: &PrintCheckOpts) -> Result<Found, String> {
    let h = o.layer_h;
    let n = ((z_max - z_min) / h).ceil().max(1.0);
    if n > MAX_LAYERS {
        return Err(format!("{:.3e} mm tall is {n:.3e} layers, past the {MAX_LAYERS} sliced; islands and rings not read", z_max - z_min));
    }
    let count = n as usize;
    let z = |k: usize| z_min + (k as f64 + 0.5) * h;
    let reach = |t: &[u32; 3]| {
        let (zlo, zhi) = s.z_range(t);
        let k0 = ((zlo - z_min) / h - 0.5).floor().clamp(0.0, n) as usize;
        let k1 = (((zhi - z_min) / h - 0.5).ceil().max(0.0) as usize).min(count - 1);
        k0..k1 + 1
    };
    let cells: usize = s.tris.iter().map(|t| reach(t).len()).sum();
    if cells > MAX_CELLS {
        return Err(format!("{cells} triangle layers, past the {MAX_CELLS} sliced; islands and rings not read"));
    }
    let mut buckets = vec![vec![]; count];
    for (i, t) in s.tris.iter().enumerate() {
        reach(t).for_each(|k| buckets[k].push(i as u32));
    }
    let outlines: Vec<Vec<Contour>> = buckets.par_iter().enumerate().map(|(k, ts)| slice(s, ts, z(k))).collect();
    let grow = 0.5 * o.nozzle_w;
    let step = 0.25 * o.nozzle_w.max(h);
    let found: Vec<Found> = (1..count)
        .into_par_iter()
        .map(|k| {
            let below = Floor::new(&outlines[k - 1], grow);
            let bottom = z_min + k as f64 * h;
            let cs = &outlines[k];
            let mut holes: Vec<Vec<&Contour>> = cs.iter().map(|_| vec![]).collect();
            let mut owner = vec![None; cs.len()];
            for (i, c) in cs.iter().enumerate().filter(|(_, c)| c.area < 0.0) {
                owner[i] = (0..cs.len()).filter(|&j| cs[j].area > 0.0 && c.inside(&cs[j])).min_by(|&a, &b| cs[a].area.total_cmp(&cs[b].area));
                if let Some(j) = owner[i] {
                    holes[j].push(c);
                }
            }
            let floats: Vec<bool> = cs.iter().enumerate().map(|(i, c)| c.area > 0.0 && !below.supports(c, &holes[i])).collect();
            let islands = (0..cs.len()).filter(|&i| floats[i]).map(|i| {
                let parts = std::iter::once(&cs[i]).chain(holes[i].iter().copied());
                let area: f64 = parts.clone().map(|c| c.area).sum();
                let m = parts.fold([0.0; 2], |m, c| [m[0] + c.area * c.centroid[0], m[1] + c.area * c.centroid[1]]);
                FloatingIsland { z: bottom, area, centroid: if area > 0.0 { m.map(|x| x / area) } else { cs[i].centroid } }
            });
            let mut rings = vec![];
            for (c, _) in cs.iter().zip(&owner).filter(|(c, w)| c.area < 0.0 && !w.is_some_and(|j| floats[j])) {
                let rim = samples(c, step);
                let free: Vec<bool> = rim.pts.iter().map(|&p| !below.holds(p)).collect();
                let frac = free.iter().filter(|&&f| f).count() as f64 / rim.pts.len() as f64;
                if frac > RING_FREE && !bridged(&rim, &free, o) {
                    rings.push(FloatingRing { z: bottom, center: c.centroid, diameter: (-4.0 * c.area / std::f64::consts::PI).sqrt(), unsupported_pct: 100.0 * frac });
                }
            }
            (islands.collect(), rings)
        })
        .collect();
    let (mut islands, mut rings, mut last): (Vec<FloatingIsland>, Vec<FloatingRing>, Vec<[f64; 2]>) = (vec![], vec![], vec![]);
    for (i, r) in found {
        islands.extend(i);
        let fresh: Vec<FloatingRing> = r.iter().filter(|r| !last.iter().any(|c| (c[0] - r.center[0]).hypot(c[1] - r.center[1]) <= o.nozzle_w)).cloned().collect();
        last = r.iter().map(|r| r.center).collect();
        rings.extend(fresh);
    }
    islands.truncate(10);
    rings.truncate(10);
    Ok((islands, rings))
}
#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::{PI, TAU};

    fn opts() -> PrintCheckOpts {
        PrintCheckOpts::default()
    }

    fn outward(mut m: Mesh) -> Mesh {
        let v: f64 = m.tris.iter().map(|t| dot(m.verts[t[0] as usize], cross(m.verts[t[1] as usize], m.verts[t[2] as usize]))).sum();
        if v < 0.0 {
            m.tris.iter_mut().for_each(|t| t.swap(1, 2));
        }
        m
    }

    fn prism(base: &[V3], d: V3) -> Mesh {
        let n = base.len() as u32;
        let mut verts = base.to_vec();
        verts.extend(base.iter().map(|p| [p[0] + d[0], p[1] + d[1], p[2] + d[2]]));
        let mut tris = vec![];
        for i in 1..n - 1 {
            tris.push([0, i + 1, i]);
            tris.push([n, n + i, n + i + 1]);
        }
        for i in 0..n {
            let j = (i + 1) % n;
            tris.push([i, j, n + j]);
            tris.push([i, n + j, n + i]);
        }
        outward(Mesh { verts, tris })
    }

    fn cuboid(lo: V3, hi: V3) -> Mesh {
        prism(&[[lo[0], lo[1], lo[2]], [hi[0], lo[1], lo[2]], [hi[0], hi[1], lo[2]], [lo[0], hi[1], lo[2]]], [0.0, 0.0, hi[2] - lo[2]])
    }

    fn disc(r: f64, z0: f64, z1: f64) -> Mesh {
        let base: Vec<V3> = (0..128).map(|i| TAU * i as f64 / 128.0).map(|a| [r * a.cos(), r * a.sin(), z0]).collect();
        prism(&base, [0.0, 0.0, z1 - z0])
    }

    fn holed(z0: f64, z1: f64, hole: impl Fn(f64) -> f64) -> Mesh {
        let n = 720;
        let mut verts = vec![];
        for i in 0..n {
            let a = TAU * i as f64 / n as f64;
            let (c, s, r) = (a.cos(), a.sin(), hole(a));
            verts.extend([[20.0 * c, 20.0 * s, z0], [20.0 * c, 20.0 * s, z1], [r * c, r * s, z1], [r * c, r * s, z0]]);
        }
        let v = |i: u32, p: u32| (i % n) * 4 + p % 4;
        let mut tris = vec![];
        for i in 0..n {
            for p in 0..4 {
                tris.push([v(i, p), v(i + 1, p), v(i + 1, p + 1)]);
                tris.push([v(i, p), v(i + 1, p + 1), v(i, p + 1)]);
            }
        }
        outward(Mesh { verts, tris })
    }

    fn rect(w: f64, l: f64) -> impl Fn(f64) -> f64 {
        move |a: f64| (w / a.cos().abs()).min(l / a.sin().abs())
    }

    fn sphere(c: V3, r: f64) -> Mesh {
        let (nu, nv) = (64u32, 32u32);
        let mut verts = vec![[c[0], c[1], c[2] - r], [c[0], c[1], c[2] + r]];
        for j in 1..nv {
            let t = PI * j as f64 / nv as f64 - PI / 2.0;
            for i in 0..nu {
                let a = TAU * i as f64 / nu as f64;
                verts.push([c[0] + r * t.cos() * a.cos(), c[1] + r * t.cos() * a.sin(), c[2] + r * t.sin()]);
            }
        }
        let v = |j: u32, i: u32| 2 + (j - 1) * nu + i % nu;
        let mut tris = vec![];
        for i in 0..nu {
            tris.push([0, v(1, i + 1), v(1, i)]);
            tris.push([1, v(nv - 1, i), v(nv - 1, i + 1)]);
            for j in 1..nv - 1 {
                tris.push([v(j, i), v(j, i + 1), v(j + 1, i + 1)]);
                tris.push([v(j, i), v(j + 1, i + 1), v(j + 1, i)]);
            }
        }
        outward(Mesh { verts, tris })
    }

    fn join(ms: impl IntoIterator<Item = Mesh>) -> Mesh {
        let mut out = Mesh::default();
        for m in ms {
            let off = out.verts.len() as u32;
            out.verts.extend(m.verts);
            out.tris.extend(m.tris.iter().map(|t| t.map(|i| i + off)));
        }
        out
    }

    fn leaning(deg: f64) -> Mesh {
        let top = 10.0 + 10.0 * deg.to_radians().tan();
        prism(&[[0.0, 0.0, 0.0], [10.0, 0.0, 0.0], [top, 0.0, 10.0], [0.0, 0.0, 10.0]], [0.0, 10.0, 0.0])
    }

    fn close(a: f64, b: f64, tol: f64) -> bool {
        (a - b).abs() <= tol
    }

    #[test]
    fn a_cube_and_a_40_degree_lean_print_clean() {
        let r = check(&cuboid([0.0; 3], [20.0; 3]), &opts());
        assert!(!r.has_issues() && r.summary_warnings().is_empty(), "{r:?}");
        assert!(close(r.bed_contact_area, 400.0, 1e-9) && close(r.bed_footprint_area, 400.0, 1e-6), "{r:?}");
        let r = check(&leaning(40.0), &opts());
        assert!(!r.has_issues() && r.overhang_area == 0.0, "{r:?}");
    }

    #[test]
    fn a_60_degree_lean_is_an_overhang() {
        let r = check(&leaning(60.0), &opts());
        let c = &r.overhang_clusters[..];
        assert_eq!(c.len(), 1, "{r:?}");
        let (run, mid) = (10.0 * 60f64.to_radians().tan(), 10.0 + 5.0 * 60f64.to_radians().tan());
        assert!(close(c[0].area, 10.0 * run.hypot(10.0), 1e-9) && close(r.overhang_area, c[0].area, 1e-9), "{r:?}");
        assert!(close(c[0].centroid[0], mid, 1e-9) && close(c[0].centroid[1], 5.0, 1e-9) && close(c[0].centroid[2], 5.0, 1e-9), "{r:?}");
        assert!(close(c[0].steepest_deg, 60.0, 1e-9), "{r:?}");
        assert!(r.floating_islands.is_empty() && r.floating_rings.is_empty() && r.lifted_face.is_none(), "{r:?}");
        assert!(close(r.bed_footprint_area, 10.0 * (10.0 + run), 0.2 * 10.0), "{r:?}");
    }

    #[test]
    fn a_plate_on_a_small_boss_is_lifted() {
        let m = join([disc(2.7, 0.0, 0.6), cuboid([-20.0, -20.0, 0.6], [20.0, 20.0, 3.6])]);
        let r = check(&m, &opts());
        let boss = 0.5 * 128.0 * 2.7f64.powi(2) * (TAU / 128.0).sin();
        assert!(close(r.bed_contact_area, boss, 1e-9) && close(r.bed_footprint_area, 1600.0, 1e-6), "{r:?}");
        let l = r.lifted_face.as_ref().expect("lifted");
        assert!(close(l.area, 1600.0, 1e-9) && close(l.gap, 0.6, 1e-12) && close(l.centroid[0], 0.0, 1e-9), "{l:?}");
        assert!(r.overhang_clusters.len() == 1 && close(r.overhang_clusters[0].area, 1600.0, 1e-9), "{r:?}");
        assert!(r.summary_warnings()[0].starts_with("lifted plate"), "{:?}", r.summary_warnings());
        let r = check(&join([disc(18.0, 0.0, 0.6), cuboid([-20.0, -20.0, 0.6], [20.0, 20.0, 3.6])]), &opts());
        assert!(r.lifted_face.is_none(), "{r:?}");
    }

    #[test]
    fn a_rail_and_a_sphere_in_mid_air_are_islands() {
        let base = cuboid([0.0; 3], [40.0, 20.0, 10.0]);
        let rail = cuboid([45.0, 0.0, 5.0], [50.0, 20.0, 10.0]);
        let ball = sphere([20.0, 40.0, 8.0], 3.0);
        for m in [join([base.clone(), rail.clone(), ball.clone()]), outward_flipped(join([base, rail, ball]))] {
            let r = check(&m, &opts());
            assert_eq!(r.floating_islands.len(), 2, "{r:?}");
            let rail = r.floating_islands.iter().find(|i| i.centroid[0] > 40.0).unwrap();
            let ball = r.floating_islands.iter().find(|i| i.centroid[0] < 40.0).unwrap();
            assert!(close(rail.z, 5.0, 1e-9) && close(rail.area, 100.0, 1e-9) && close(rail.centroid[0], 47.5, 1e-9) && close(rail.centroid[1], 10.0, 1e-9), "{rail:?}");
            assert!(close(ball.z, 5.0, 1e-9) && close(ball.centroid[0], 20.0, 1e-9) && close(ball.centroid[1], 40.0, 1e-9) && ball.area < 2.0, "{ball:?}");
            assert!(r.floating_rings.is_empty() && r.lifted_face.is_none(), "{r:?}");
        }
    }

    fn outward_flipped(mut m: Mesh) -> Mesh {
        m.tris.iter_mut().for_each(|t| t.swap(0, 1));
        m
    }

    #[test]
    fn a_counterbore_facing_the_bed_is_a_floating_ring() {
        let m = join([holed(0.0, 3.0, |_| 11.3), holed(3.0, 10.0, |_| 3.5)]);
        let r = check(&m, &opts());
        assert_eq!(r.floating_rings.len(), 1, "{r:?}");
        let f = &r.floating_rings[0];
        assert!(close(f.z, 3.0, 1e-9) && close(f.diameter, 7.0, 0.01) && f.center[0].hypot(f.center[1]) < 1e-9 && f.unsupported_pct > 99.0, "{f:?}");
        assert!(r.floating_islands.is_empty(), "{r:?}");
    }

    #[test]
    fn a_counterbore_bridged_in_two_steps_has_no_ring() {
        let m = join([holed(0.0, 3.0, |_| 11.3), holed(3.0, 3.2, rect(3.5, 11.3)), holed(3.2, 3.4, rect(3.5, 3.5)), holed(3.4, 10.0, |_| 3.5)]);
        let r = check(&m, &opts());
        assert!(r.floating_rings.is_empty() && r.floating_islands.is_empty(), "{r:?}");
        assert!(r.overhang_clusters.iter().any(|c| close(c.centroid[2], 3.0, 1e-9)) && r.overhang_clusters.iter().any(|c| close(c.centroid[2], 3.2, 1e-9)), "{r:?}");
    }

    #[test]
    fn a_narrow_slot_is_bridged_only_when_it_reaches_the_wall() {
        let reach = join([holed(0.0, 3.0, |_| 11.3), holed(3.0, 3.2, rect(1.0, 11.3)), disc(20.0, 3.2, 6.0)]);
        let r = check(&reach, &opts());
        assert!(r.floating_rings.is_empty(), "{r:?}");
        let short = join([holed(0.0, 3.0, |_| 11.3), holed(3.0, 3.2, rect(1.0, 8.0)), disc(20.0, 3.2, 6.0)]);
        let r = check(&short, &opts());
        assert!(r.floating_rings.len() == 1 && r.floating_rings[0].unsupported_pct > 99.0, "{r:?}");
    }

    #[test]
    fn a_countersink_facing_the_bed_is_one_ring() {
        let rise = 6.0 / 60f64.to_radians().tan();
        let cone: Vec<Mesh> = (0..17).map(|k| holed(0.2 * k as f64, 0.2 * (k + 1) as f64, move |_| 8.0 - 6.0 * (0.2 * k as f64 / rise).min(1.0))).collect();
        let r = check(&join(cone), &opts());
        assert_eq!(r.floating_rings.len(), 1, "{r:?}");
    }

    #[test]
    fn the_shared_predicate_reads_the_angle_from_vertical() {
        let o = opts();
        assert!(!is_overhang_face([1.0, 0.0, 0.0], 5.0, 0.0, &o));
        assert!(!is_overhang_face([1.0, 0.0, -0.9], 5.0, 0.0, &o));
        assert!(is_overhang_face([1.0, 0.0, -1.1], 5.0, 0.0, &o));
        assert!(is_overhang_face([0.0, 0.0, -3.0], 5.0, 0.0, &o));
        assert!(!is_overhang_face([0.0, 0.0, -1.0], 0.1, 0.0, &o));
        assert!(is_overhang_face([0.0, 0.0, -1.0], 0.2, 0.0, &o));
        assert!(!is_overhang_face([0.0; 3], 5.0, 0.0, &o));
    }

    #[test]
    fn broken_meshes_answer_without_panicking() {
        let tri = Mesh { verts: vec![[0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 1.0]], tris: vec![[0, 1, 2]] };
        let cases = [
            Mesh::default(),
            Mesh { verts: vec![[0.0; 3]; 3], tris: vec![[0, 1, 2]] },
            Mesh { verts: vec![[0.0; 3], [1.0, 0.0, 0.0], [f64::NAN, 0.0, 0.0]], tris: vec![[0, 1, 2], [0, 1, 7]] },
            Mesh { verts: vec![[0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]], tris: vec![[0, 1, 2]] },
            tri.clone(),
            Mesh { verts: tri.verts.iter().map(|p| [p[0], p[1], p[2] + 9.0]).chain(tri.verts.clone()).collect(), tris: vec![[0, 1, 2], [0, 0, 1]] },
        ];
        for m in cases {
            let r = check(&m, &opts());
            assert!(r.z_min.is_finite() && r.bed_footprint_area.is_finite() && serde_json::to_string(&r).is_ok(), "{r:?}");
        }
        assert!(check(&Mesh::default(), &opts()).summary_warnings().is_empty());
    }

    #[test]
    fn out_of_range_options_are_said_not_read() {
        let cube = cuboid([0.0; 3], [1.0; 3]);
        let bad = [
            PrintCheckOpts { layer_h: 0.0, ..opts() },
            PrintCheckOpts { layer_h: -0.2, ..opts() },
            PrintCheckOpts { layer_h: f64::NAN, ..opts() },
            PrintCheckOpts { layer_h: f64::INFINITY, ..opts() },
            PrintCheckOpts { nozzle_w: 0.0, ..opts() },
            PrintCheckOpts { nozzle_w: f64::NAN, ..opts() },
            PrintCheckOpts { nozzle_w: f64::from_bits(1), ..opts() },
            PrintCheckOpts { layer_h: f64::from_bits(1), ..opts() },
            PrintCheckOpts { max_angle_deg: 0.0, ..opts() },
            PrintCheckOpts { max_angle_deg: 90.0, ..opts() },
            PrintCheckOpts { max_angle_deg: -45.0, ..opts() },
            PrintCheckOpts { max_angle_deg: f64::NAN, ..opts() },
        ];
        for o in bad {
            let r = check(&cube, &o);
            assert!(r.unread.is_some() && r.has_issues() && r.summary_warnings()[0].starts_with("not checked"), "{o:?} {r:?}");
        }
        assert!(check(&cube, &opts()).unread.is_none());
    }

    #[test]
    fn a_part_too_tall_to_slice_says_so() {
        let r = check(&cuboid([0.0; 3], [1.0, 1.0, 1e30]), &opts());
        assert!(r.unread.as_deref().is_some_and(|u| u.contains("islands and rings not read")) && r.has_issues(), "{r:?}");
        assert!(close(r.bed_contact_area, 1.0, 1e-12) && close(r.bed_footprint_area, 1.0, 1e-9), "{r:?}");
        let r = check(&cuboid([0.0; 3], [1.0, 1e30, 1.0]), &opts());
        assert!(r.unread.is_none() && close(r.bed_footprint_area, 1e30, 1e18) && r.floating_islands.is_empty(), "{r:?}");
        let r = check(&cuboid([-1e308; 3], [1e308; 3]), &opts());
        assert!(r.unread.is_some(), "{r:?}");
    }

    #[test]
    fn rows_never_lose_a_centre_on_an_end() {
        for (y0, h) in [(0.0, 0.2), (0.1234, 0.2), (-37.3, 0.12), (1e6 + 0.3, 0.2)] {
            let g = Grid::new(y0, y0 + 300.0, h);
            for j in 0..g.rows as u32 {
                let y = g.y(j);
                for (a, b) in [(y, y), (y, y + 1.0), (y - 1.0, y)] {
                    assert!(g.rows(a, b).contains(&j), "y0 {y0} row {j} at {y}: {:?}", g.rows(a, b));
                }
            }
        }
    }

    #[test]
    fn outlines_on_the_scanlines_read_the_same() {
        for i in 0..40 {
            let y = 0.2 * i as f64 + 0.1;
            let diamond =
                |c: [f64; 2], r: f64, z0: f64, z1: f64| prism(&[[c[0], c[1] - r, z0], [c[0] + r, c[1], z0], [c[0], c[1] + r, z0], [c[0] - r, c[1], z0]], [0.0, 0.0, z1 - z0]);
            let m = join([diamond([0.0, y], 3.0 + 0.1 * i as f64, 0.0, 4.0), diamond([20.0, y + 0.3], 2.1, 2.0, 4.0)]);
            let r = check(&m, &opts());
            assert!(r.floating_islands.len() == 1 && close(r.floating_islands[0].centroid[0], 20.0, 1e-9) && close(r.floating_islands[0].z, 2.0, 1e-9), "{i}: {r:?}");
            assert!(r.floating_rings.is_empty(), "{i}: {r:?}");
        }
    }

    #[test]
    fn a_collar_round_a_grounded_pin_floats() {
        let r = check(&join([disc(1.0, 0.0, 10.0), holed(5.0, 8.0, |_| 5.0)]), &opts());
        assert_eq!(r.floating_islands.len(), 1, "{r:?}");
        let i = &r.floating_islands[0];
        let ring = 0.5 * 720.0 * (TAU / 720.0).sin() * (20.0f64.powi(2) - 5.0f64.powi(2));
        assert!(close(i.z, 5.0, 1e-9) && close(i.area, ring, 1e-6) && i.centroid[0].hypot(i.centroid[1]) < 1e-9, "{i:?}");
        assert!(r.floating_rings.is_empty(), "{r:?}");
        let r = check(&join([disc(5.1, 0.0, 10.0), holed(5.0, 8.0, |_| 5.0)]), &opts());
        assert!(r.floating_islands.is_empty(), "{r:?}");
    }

    #[test]
    fn support_is_a_true_distance_of_half_a_bead() {
        let base = cuboid([0.0; 3], [10.0, 10.0, 5.0]);
        for (lo, floats) in [
            ([10.185, 10.185], true), // 0.262 mm apart
            ([10.13, 10.13], false),  // 0.184 mm
            ([10.25, 0.0], true),     // 0.25 mm
            ([10.15, 0.0], false),    // 0.15 mm
        ] {
            let block = cuboid([lo[0], lo[1], 5.0], [20.0, 20.0, 10.0]);
            let r = check(&join([base.clone(), block]), &opts());
            assert_eq!(r.floating_islands.len(), floats as usize, "{lo:?}: {r:?}");
        }
    }

    fn tilted_floor(n: usize) -> Mesh {
        let mut m = Mesh::default();
        for i in 0..=n {
            let x = 10.0 * i as f64 / n as f64;
            m.verts.extend([[x, 0.0, 0.05 * x], [x, 10.0, 0.05 * x]]);
        }
        for i in 0..n as u32 {
            let (a, b, c, d) = (2 * i, 2 * i + 2, 2 * i + 3, 2 * i + 1);
            m.tris.extend([[a, c, b], [a, d, c]]);
        }
        m
    }

    #[test]
    fn bed_contact_is_the_first_half_layer_clipped_exactly() {
        let want = 2.0 * 10.0 * 1.0025f64.sqrt();
        for n in [1, 3, 7, 50] {
            let r = check(&tilted_floor(n), &opts());
            assert!(close(r.bed_contact_area, want, 1e-9), "{n}: {r:?}");
        }
        let r = check(&join([disc(1.0, 0.0, 0.2), cuboid([-20.0, -20.0, 0.2], [20.0, 20.0, 3.2])]), &opts());
        let boss = 0.5 * 128.0 * (TAU / 128.0).sin();
        assert!(close(r.bed_contact_area, boss, 1e-9), "{r:?}");
        assert!(r.lifted_face.as_ref().is_some_and(|l| close(l.gap, 0.2, 1e-12) && close(l.area, 1600.0, 1e-9)), "{r:?}");
    }

    #[test]
    fn only_closed_shells_are_turned_outward() {
        let s = 10.0;
        let canopy = Mesh { verts: vec![[-s, -s, 10.0], [s, -s, 10.0], [s, s, 10.0], [-s, s, 10.0]], tris: vec![[0, 2, 1], [0, 3, 2]] };
        let r = check(&join([cuboid([0.0; 3], [1.0; 3]), canopy]), &opts());
        assert!(close(r.overhang_area, 400.0, 1e-9) && r.overhang_clusters.len() == 1 && close(r.bed_contact_area, 1.0, 1e-12), "{r:?}");
        let far = outward_flipped(cuboid([1e8; 3], [1e8 + 1.0; 3]));
        let r = check(&far, &opts());
        assert!(close(r.bed_contact_area, 1.0, 1e-6) && r.overhang_area == 0.0 && !r.has_issues(), "{r:?}");
        let sliver = Mesh { verts: vec![[0.0, 0.0, -5.0], [1.0, 0.0, -5.0], [2.0, 0.0, -5.0]], tris: vec![[0, 1, 2]] };
        let r = check(&join([cuboid([0.0; 3], [1.0; 3]), sliver]), &opts());
        assert!(r.z_min == 0.0 && close(r.bed_contact_area, 1.0, 1e-12) && !r.has_issues(), "{r:?}");
    }

    #[test]
    fn a_cavity_inside_a_solid_keeps_its_side() {
        let hollow = join([cuboid([0.0; 3], [10.0; 3]), outward_flipped(cuboid([2.0, 2.0, 0.5], [8.0, 8.0, 8.0]))]);
        for m in [hollow.clone(), outward_flipped(hollow)] {
            let r = check(&m, &opts());
            assert!(close(r.bed_contact_area, 100.0, 1e-9) && close(r.overhang_area, 36.0, 1e-9), "{r:?}");
            assert!(r.overhang_clusters.len() == 1 && close(r.overhang_clusters[0].centroid[2], 8.0, 1e-9), "{r:?}");
            assert!(r.floating_islands.is_empty() && r.floating_rings.is_empty(), "{r:?}");
        }
    }

    #[test]
    fn a_sliver_at_a_corner_leaves_a_cube_closed() {
        let mut m = outward_flipped(cuboid([0.0; 3], [1.0; 3]));
        m.verts.extend([[2.0, 0.0, 0.0], [2.0, 1.0, 0.0]]);
        m.tris.push([0, 8, 9]);
        let r = check(&m, &opts());
        assert!(close(r.bed_contact_area, 1.0, 1e-12) && r.overhang_clusters.is_empty(), "{r:?}");
    }

    fn turned(lo: V3, hi: V3, deg: f64, off: [f64; 2]) -> Mesh {
        let (s, c) = deg.to_radians().sin_cos();
        let mut m = cuboid(lo, hi);
        m.verts.iter_mut().for_each(|p| *p = [off[0] + c * p[0] - s * p[1], off[1] + s * p[0] + c * p[1], p[2]]);
        m
    }

    fn place(o: usize) -> [f64; 2] {
        [o as f64 * 0.37 - 7.0, o as f64 * 1.3 + 2.1]
    }

    #[test]
    fn a_block_in_line_with_another_but_apart_floats() {
        let post = cuboid([0.0, 5000.0, 0.0], [1.0, 5001.0, 10.0]);
        for (deg, gap, off, dy) in [(2.0, 18.0, place(0), -10.0), (7.0, 18.0, place(17), -10.0), (8.0, 9.0, place(1), 10.0)] {
            let m = join([turned([0.0; 3], [10.0, 10.0, 5.0], deg, off), turned([10.0 + gap, dy, 5.0], [20.0 + gap, 10.0 + dy, 10.0], deg, off), post.clone()]);
            let r = check(&m, &opts());
            assert_eq!(r.floating_islands.len(), 1, "{deg}° {gap} mm at {off:?}: {r:?}");
        }
    }

    #[test]
    fn segments_apart_on_one_line_are_apart() {
        for deg in [15.0f64, 30.0] {
            let (s, c) = deg.to_radians().sin_cos();
            for off in (0..60).map(place) {
                let at = |t: f64| [off[0] + c * t, off[1] + s * t];
                for g in [9.0, 12.5, 18.0] {
                    let (a, b, p, q) = (at(0.0), at(10.0), at(10.0 + g), at(20.0 + g));
                    for (a, b, p, q) in [(a, b, p, q), (b, a, q, p), (b, a, p, q), (a, b, q, p)] {
                        assert!(close(between_segments2(a, b, p, q), g * g, 1e-9) && close(between_segments2(p, q, a, b), g * g, 1e-9), "{deg}° {g} mm at {off:?}");
                    }
                }
            }
        }
        assert_eq!(between_segments2([0.0, 0.0], [2.0, 2.0], [0.0, 2.0], [2.0, 0.0]), 0.0);
    }

    #[test]
    fn a_footprint_too_fine_to_file_is_read_coarser() {
        let s = weld(&join((0..100).map(|i| cuboid([2.0 * i as f64, 0.0, 0.0], [2.0 * i as f64 + 1.0, 1000.0, 1.0]))));
        let g = Grid::new(0.0, 1000.0, 0.2);
        assert!(close(footprint(&s, g, usize::MAX).unwrap(), 1e5, 1e-6));
        assert!(close(footprint(&s, Grid::new(0.0, 1000.0, 0.2), 100_000).unwrap(), 1e5, 1e-6));
        assert!(footprint(&s, Grid::new(0.0, 1000.0, 0.2), 1000).is_none());
    }

    fn rim(pts: &[([f64; 2], bool)]) -> (Rim, Vec<bool>) {
        let free = pts.iter().map(|p| p.1).collect();
        let pts: Vec<_> = pts.iter().map(|p| p.0).collect();
        let c = Contour::new(pts.clone());
        let mut along = vec![0.0];
        for (p, q) in c.edges() {
            along.push(along.last().unwrap() + (q[0] - p[0]).hypot(q[1] - p[1]));
        }
        let len = along.pop().unwrap();
        (Rim { pts, along, len }, free)
    }

    #[test]
    fn a_bridge_is_read_along_its_path_not_its_chord() {
        let o = opts();
        let mut hairpin = vec![([0.0, 0.0], false)];
        hairpin.extend((1..=15).chain((11..15).rev()).map(|x| ([x as f64, 0.0], true)));
        hairpin.extend([([10.0, 0.0], false), ([10.0, -1.0], false), ([-5.0, -1.0], false), ([-5.0, 0.0], false)]);
        let (r, free) = rim(&hairpin);
        assert!(!bridged(&r, &free, &o));
        let lobe = [
            ([0.0, 0.0], false),
            ([0.1, 0.0], true),
            ([0.1, 5.0], true),
            ([0.2, 5.0], true),
            ([0.2, 0.0], true),
            ([0.3, 0.0], false),
            ([2.0, 0.0], true),
            ([4.0, 0.0], true),
            ([6.0, 0.0], true),
            ([8.0, 0.0], false),
            ([8.0, -1.0], false),
            ([0.0, -1.0], false),
        ];
        let (r, free) = rim(&lobe);
        assert!(!bridged(&r, &free, &o));
        let (r, free) = rim(&lobe[5..]);
        assert!(bridged(&r, &free, &o));
        let pts = vec![[0.0, 0.0], [1.0, 0.0], [2.0, 0.0], [3.0, 0.0], [4.0, 0.0], [5.0, 0.0], [5.0, -1.0], [0.0, -1.0]];
        let free = vec![false, true, true, true, true, false, false, false];
        let zigzag = Rim { pts: pts.clone(), along: vec![0.0, 1.0, 5.0, 6.0, 7.0, 8.0, 9.0, 14.0], len: 15.0 };
        assert!(!bridged(&zigzag, &free, &o));
        let straight = Rim { pts, along: vec![0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 11.0], len: 12.0 };
        assert!(bridged(&straight, &free, &o));
    }

    #[test]
    fn bridges_are_parallel_to_the_first_not_each_to_the_last() {
        let bridges = |turns: &[f64]| {
            let (mut pts, mut p) = (vec![([0.0, 0.0], false)], [0.0, 0.0]);
            for &deg in turns {
                let (s, c) = f64::to_radians(deg).sin_cos();
                for k in 1..=5 {
                    pts.push(([p[0] + c * k as f64, p[1] + s * k as f64], k < 5));
                }
                p = pts.last().unwrap().0;
            }
            pts.push(([p[0], -3.0], false));
            pts.push(([0.0, -3.0], false));
            rim(&pts)
        };
        let o = opts();
        let (r, free) = bridges(&[0.0, 5.0, -5.0]);
        assert!(bridged(&r, &free, &o));
        let (r, free) = bridges(&[0.0, 5.0, 10.0]);
        assert!(!bridged(&r, &free, &o));
    }

    #[test]
    fn a_rib_under_a_bridge_splits_it_into_bridges() {
        let c = Contour::new(vec![[-10.0, -1.0], [10.0, -1.0], [10.0, 1.0], [-10.0, 1.0]]);
        let pts = samples(&c, 0.1);
        let free: Vec<bool> = pts.pts.iter().map(|p| p[0].abs() < 9.95 && p[0].abs() > 0.5).collect();
        assert!(bridged(&pts, &free, &opts()));
    }

    #[test]
    fn outlines_far_from_the_origin_measure_true() {
        let c = Contour::new(vec![[1e8, 1e8], [1e8 + 1.0, 1e8], [1e8 + 1.0, 1e8 + 1.0], [1e8, 1e8 + 1.0]]);
        assert!(c.area == 1.0 && c.centroid == [1e8 + 0.5; 2], "{} {:?}", c.area, c.centroid);
    }

    #[test]
    fn inside_is_inside_not_within_the_box() {
        let l = Contour::new(vec![[0.0, 0.0], [10.0, 0.0], [10.0, 2.0], [2.0, 2.0], [2.0, 10.0], [0.0, 10.0]]);
        let sq = |x: f64, y: f64| Contour::new(vec![[x, y], [x, y + 1.0], [x + 1.0, y + 1.0], [x + 1.0, y]]);
        assert!(!sq(5.0, 5.0).inside(&l) && sq(0.5, 5.0).inside(&l) && sq(5.0, 0.5).inside(&l));
    }
}
