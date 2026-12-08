//! Orthographic renderer: normal-shaded views outlined at silhouettes, depth steps, creases and
//! object boundaries, so a view straight down an open tray still shows its pockets.

use ink_core::V3;
use ink_core::v3::{add, cross, dot, norm, normal, scale as times, unit};
use ink_kernel::mesh::Mesh;
use rayon::prelude::*;

#[derive(Clone, Debug)]
pub struct Camera {
    pub name: String,
    /// Direction from the model toward the camera.
    pub eye: V3,
    pub up: V3,
}

pub const NAMED: [(&str, V3, V3); 7] = [
    ("iso", [1.0, -1.0, 0.8], [0.0, 0.0, 1.0]),
    ("top", [0.0, 0.0, 1.0], [0.0, 1.0, 0.0]),
    ("front", [0.0, -1.0, 0.0], [0.0, 0.0, 1.0]),
    ("right", [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]),
    ("back", [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]),
    ("left", [-1.0, 0.0, 0.0], [0.0, 0.0, 1.0]),
    ("bottom", [0.0, 0.0, -1.0], [0.0, -1.0, 0.0]),
];

impl Camera {
    pub fn named(name: &str) -> Option<Camera> {
        NAMED.iter().find(|v| v.0 == name).map(|&(n, eye, up)| Camera { name: n.into(), eye: unit(eye), up })
    }

    pub fn looking_from(from: V3) -> Option<Camera> {
        let l = norm(from);
        if !(l > 0.0 && l.is_finite()) {
            return None;
        }
        let eye = times(from, 1.0 / l);
        let up = if eye[2].abs() > 0.999 { [0.0, eye[2].signum(), 0.0] } else { [0.0, 0.0, 1.0] };
        Some(Camera { name: format!("from {}", from_text(eye)), eye, up })
    }

    pub fn sheet() -> Vec<Camera> {
        NAMED[..4].iter().map(|v| Camera::named(v.0).unwrap()).collect()
    }
}

fn from_text(eye: V3) -> String {
    (0..3).filter(|&k| eye[k].abs() > 0.05).map(|k| format!("{}{}", if eye[k] > 0.0 { '+' } else { '-' }, ['x', 'y', 'z'][k])).collect::<Vec<_>>().join(" ")
}

/// Where two objects' surfaces coincide the earlier one shows: a later surface point, moved onto its
/// own surface, is hidden in or on an earlier `Solid` (decided by fields; meshes stand off by their error).
#[derive(Clone, Copy)]
pub struct Object<'a> {
    pub mesh: &'a Mesh,
    pub colors: &'a [[f32; 3]],
    /// Three unit normals per triangle (seen::corner_normals); empty: the mesh's own (`corner_normals`).
    pub normals: &'a [[f32; 3]],
    /// Each vertex's transmission; empty: opaque.
    pub transmission: &'a [f32],
    pub solid: Option<Solid<'a>>,
}

/// Material box, field and gradient at world points (< 0 inside), and how far its mesh stands off the surface.
#[derive(Clone, Copy)]
pub struct Solid<'a> {
    pub lo: V3,
    pub hi: V3,
    pub field: &'a (dyn Fn(&[V3]) -> Vec<[f64; 4]> + Sync),
    pub reach: f64,
}

impl<'a> Object<'a> {
    pub fn plain(mesh: &'a Mesh, colors: &'a [[f32; 3]]) -> Object<'a> {
        Object { mesh, colors, normals: &[], transmission: &[], solid: None }
    }
}

/// cos 30°: normals further apart meet at a crease (shading turns, an outline marks it).
const CREASE: f64 = 0.866;

/// Per-corner area-weighted mean of the adjacent face normals within CREASE of the triangle's own.
pub fn corner_normals(m: &Mesh) -> Vec<[V3; 3]> {
    let faces: Vec<V3> = m.tris.iter().map(|t| normal(t.map(|i| m.verts[i as usize]))).collect();
    let mut round = vec![Vec::new(); m.verts.len()];
    for (f, t) in m.tris.iter().enumerate() {
        t.iter().for_each(|&i| round[i as usize].push(f as u32));
    }
    m.tris
        .par_iter()
        .zip(&faces)
        .map(|(t, &face)| {
            let own = unit(face);
            t.map(|i| unit(round[i as usize].iter().map(|&g| faces[g as usize]).filter(|&n| dot(unit(n), own) >= CREASE).fold([0.0; 3], add)))
        })
        .collect()
}

/// Cosine floor for edge-on surfaces: caps their depth steps at 10x face-on.
const EDGE_ON: f64 = 0.1;

const LEFT_OUT: [u8; 3] = [230, 0, 230];

/// Distances from coordinates of magnitude m agree to m times this.
const ROUNDING: f64 = 1e-9;

pub struct View {
    pub name: String,
    pub eye: V3,
    pub right: V3,
    pub up: V3,
    pub mm_per_px: f64,
    pub origin: [usize; 2],
}

const OVERHANG: [f32; 3] = [235.0, 55.0, 35.0];

/// Total output pixels up to which panels render at 2x2 SSAA (keeps G-buffers under ~1 GiB).
const SSAA_MAX_OUTPUT_PIXELS: u64 = 2048 * 2048;

fn panel_ssaa(panel: usize, panels: usize) -> usize {
    let total = (panel as u64).saturating_mul(panel as u64).saturating_mul(panels.max(1) as u64);
    if total <= SSAA_MAX_OUTPUT_PIXELS { 2 } else { 1 }
}

#[derive(Clone, Copy, Debug, Default)]
pub struct Options<'a> {
    /// `(axis, at)`: faces lying on that plane, as a cut leaves them, are hatched.
    pub section: Option<(usize, f64)>,
    /// Boxes (world) where a mesh may leave material out, outlined in magenta unless `clean`.
    pub left_out: &'a [(V3, V3)],
    /// Regions counted in the caption but not boxed: seam/undecided-only
    /// regions (no thin material or gap found), plus all regions when `clean`.
    pub unboxed: usize,
    /// `(cos_angle, bed_cutoff_z)`: downward faces above `bed_cutoff_z` whose
    /// outward normal satisfies `-n[2] > cos_angle` blend vivid red-orange.
    pub overhang_cos: Option<(f64, f64)>,
    /// When true, omit magenta `left_out` boxes and only count them in the caption.
    pub clean: bool,
}

/// Views in a row-major grid `size` px across; transmission composites in depth order (no refraction).
pub fn render(objects: &[Object], cameras: &[Camera], size: usize, section: Option<(usize, f64)>, left_out: &[(V3, V3)]) -> (Vec<u8>, usize, usize, Vec<View>) {
    render_with(objects, cameras, size, Options { section, left_out, unboxed: 0, overhang_cos: None, clean: false })
}

pub fn render_with(objects: &[Object], cameras: &[Camera], size: usize, opts: Options) -> (Vec<u8>, usize, usize, Vec<View>) {
    let (cols, rows) = grid(cameras.len());
    let panel = size / cols;
    let (w, h) = (panel * cols, panel * rows);
    let ssaa = panel_ssaa(panel, cameras.len());
    let draw_opts = if opts.clean { Options { left_out: &[], ..opts } } else { opts };
    let drawn: Vec<(Vec<u8>, View)> =
        cameras.par_iter().enumerate().map(|(i, c)| draw_with_ssaa(objects, c, panel, [i % cols * panel, i / cols * panel], draw_opts, ssaa)).collect();
    let mut img = vec![245u8; w * h * 3];
    for (p, v) in &drawn {
        for y in 0..panel {
            let dst = ((v.origin[1] + y) * w + v.origin[0]) * 3;
            img[dst..dst + panel * 3].copy_from_slice(&p[y * panel * 3..(y + 1) * panel * 3]);
        }
    }
    for c in 1..cols {
        for x in [c * panel - 1, c * panel] {
            (0..h).for_each(|y| img[(y * w + x) * 3..][..3].copy_from_slice(&[150; 3]));
        }
    }
    for r in 1..rows {
        for y in [r * panel - 1, r * panel] {
            (0..w).for_each(|x| img[(y * w + x) * 3..][..3].copy_from_slice(&[150; 3]));
        }
    }
    let k = (panel / 256).max(1);
    let boxed_n = if opts.clean { 0 } else { opts.left_out.len() };
    let caption_n = if boxed_n > 0 { boxed_n } else { opts.left_out.len() + opts.unboxed };
    if caption_n > 0 {
        let caption = caption(boxed_n > 0, caption_n, panel, k);
        for (_, v) in &drawn {
            text(&mut img, w, [v.origin[0] + 4 * k, v.origin[1] + panel - 12 * k], v.origin[0] + panel - 2, &caption, k, LEFT_OUT);
        }
    }
    for (_, v) in &drawn {
        let label = match NAMED.iter().any(|n| n.0 == v.name) {
            true => format!("{}: from {}", v.name, from_text(v.eye)),
            false => v.name.clone(),
        };
        text(&mut img, w, [v.origin[0] + 4 * k, v.origin[1] + 4 * k], v.origin[0] + panel - 2, &label, k, [70; 3]);
    }
    (img, w, h, drawn.into_iter().map(|d| d.1).collect())
}

/// `img` with a colour-scale strip appended (`color` maps 0..1 over lo..hi); the image and its height.
pub fn with_scale(mut img: Vec<u8>, w: usize, label: &str, (lo, hi): (f64, f64), color: &dyn Fn(f64) -> [f32; 3], note: &str) -> (Vec<u8>, usize) {
    let k = (w / 512).max(1);
    let (top, strip) = (img.len() / 3 / w, 16 * k);
    img.extend(std::iter::repeat_n(245, w * strip * 3));
    (0..w).for_each(|x| img[(top * w + x) * 3..][..3].copy_from_slice(&[150; 3]));
    let (y, ink) = (top + 5 * k, [70; 3]);
    let width = |s: &str| s.chars().count() * 6 * k;
    let (lo, hi) = (significant(lo), significant(hi));
    let mut x = 4 * k;
    text(&mut img, w, [x, y], w, label, k, ink);
    x += width(label) + 6 * k;
    text(&mut img, w, [x, y], w, &lo, k, ink);
    x += width(&lo) + k;
    let bar = w.saturating_sub(x + width(&hi) + width(note) + 24 * k).max(16 * k);
    for i in 0..bar {
        let c = color(i as f64 / (bar - 1) as f64).map(|v| (v.clamp(0.0, 1.0) * 255.0) as u8);
        for yy in top + 4 * k..top + 12 * k {
            if x + i < w {
                img[(yy * w + x + i) * 3..][..3].copy_from_slice(&c);
            }
        }
    }
    x += bar + 2 * k;
    text(&mut img, w, [x, y], w, &hi, k, ink);
    text(&mut img, w, [x + width(&hi) + 18 * k, y], w, note, k, ink);
    (img, top + strip)
}

fn significant(v: f64) -> String {
    if v == 0.0 || !v.is_finite() {
        return format!("{v}");
    }
    let places = (2 - v.abs().log10().floor() as i32).max(0) as usize;
    format!("{v:.places$}")
}

/// Finest mm per pixel among `render`'s views of the box lo..hi in a `size` px image.
pub fn mm_per_px(lo: V3, hi: V3, cameras: &[Camera], size: usize) -> f64 {
    let panel = (size / grid(cameras.len()).0) as f64;
    let corners = box_corners(lo, hi);
    let per_px = |c: &Camera| {
        let (right, upv) = screen(c.eye, c.up);
        let (x0, x1, y0, y1) = extent(&corners, right, upv);
        (x1 - x0).max(y1 - y0).max(1e-9) / (FILL * panel)
    };
    cameras.iter().map(per_px).fold(f64::INFINITY, f64::min)
}

fn box_corners(lo: V3, hi: V3) -> [V3; 8] {
    std::array::from_fn(|k| std::array::from_fn(|a| if k >> a & 1 == 0 { lo[a] } else { hi[a] }))
}

fn grid(n: usize) -> (usize, usize) {
    let cols = (n as f64).sqrt().ceil() as usize;
    (cols, n.div_ceil(cols))
}

/// Longest caption that fits whole in a `panel` px view (glyphs 6k apart from 4k in, 2 px margin); empty if none.

/// Drop rects contained in a larger one (nested projections of stacked
/// regions, e.g. in top view) and exact duplicates, keeping the first.
fn dedup_rects(rects: Vec<(f64, f64, f64, f64, f64)>) -> Vec<(f64, f64, f64, f64, f64)> {
    let mut kept: Vec<(f64, f64, f64, f64, f64)> = Vec::new();
    for (i, r) in rects.iter().enumerate() {
        let area = (r.2 - r.0) * (r.3 - r.1);
        let contained = rects.iter().enumerate().any(|(j, o)| {
            j != i && o.0 <= r.0 && o.1 <= r.1 && o.2 >= r.2 && o.3 >= r.3 && ((o.2 - o.0) * (o.3 - o.1) > area || (j < i && o.0 == r.0 && o.1 == r.1 && o.2 == r.2 && o.3 == r.3))
        });
        if !contained {
            kept.push(*r);
        }
    }
    kept
}

fn caption(boxed: bool, n: usize, panel: usize, k: usize) -> String {
    let fits = |s: &String| 4 * k + (s.chars().count() * 6).saturating_sub(1) * k + 2 <= panel;
    let s = if n == 1 { "" } else { "s" };
    let sayings = match boxed {
        true => vec!["magenta: it may leave out features".to_string(), "magenta: may miss features".into(), "magenta: may miss".into(), "magenta".into()],
        false => vec![
            format!("{n} region{s} may miss features, not boxed"),
            format!("{n} region{s} may miss features"),
            format!("{n} region{s} unboxed"),
            format!("{n} unboxed"),
            n.to_string(),
        ],
    };
    sayings.into_iter().find(fits).unwrap_or_default()
}

const FILL: f64 = 0.9;

fn screen(eye: V3, up: V3) -> (V3, V3) {
    let f = [-eye[0], -eye[1], -eye[2]];
    let right = unit(cross(f, up));
    (right, cross(right, f))
}

fn extent<'a>(pts: impl IntoIterator<Item = &'a V3>, right: V3, upv: V3) -> (f64, f64, f64, f64) {
    pts.into_iter().fold((f64::INFINITY, f64::NEG_INFINITY, f64::INFINITY, f64::NEG_INFINITY), |(x0, x1, y0, y1), v| {
        let (sx, sy) = (dot(*v, right), dot(*v, upv));
        (x0.min(sx), x1.max(sx), y0.min(sy), y1.max(sy))
    })
}

const EMPTY: u32 = u32::MAX;

struct Studio {
    key: V3,
    fill: V3,
    half: V3,
    upv: V3,
    eye: V3,
}

impl Studio {
    fn new(eye: V3, right: V3, upv: V3) -> Self {
        let dir = |e: f64, u: f64, r: f64| unit(add(add(times(eye, e), times(upv, u)), times(right, r)));
        let key = dir(0.56, 0.62, -0.55);
        let fill = dir(0.35, -0.65, 0.67);
        let half = unit(add(key, eye));
        Self { key, fill, half, upv, eye }
    }

    /// Floor lift keeps very dark albedos (black PETG, anodized parts) readable.
    fn shade(&self, n: V3, col: [f32; 3]) -> [f32; 3] {
        let peak = (col[0].max(col[1]).max(col[2]) as f64).clamp(0.0, 1.0);
        let lift = 0.22 * (1.0 - (peak / 0.46).min(1.0)).powi(2);
        let ndotl = dot(n, self.key).max(0.0);
        let ndotf = dot(n, self.fill).max(0.0);
        let ndotv = dot(n, self.eye).clamp(0.0, 1.0);
        let hemi = 0.5 + 0.5 * dot(n, self.upv);
        let spec = if ndotl > 0.0 { 0.18 * dot(n, self.half).max(0.0).powi(40) } else { 0.0 };
        let rim = 0.16 * (1.0 - ndotv).powi(3);
        const KEY: [f64; 3] = [0.68, 0.67, 0.65];
        const FILL: [f64; 3] = [0.22, 0.24, 0.28];
        const SKY: [f64; 3] = [0.28, 0.29, 0.30];
        const GND: [f64; 3] = [0.16, 0.18, 0.22];
        const RIM: [f64; 3] = [0.95, 0.98, 1.04];
        std::array::from_fn(|c| {
            let a = (col[c] as f64).clamp(0.0, 1.0) + lift;
            let diff = ndotl * KEY[c] + ndotf * FILL[c] + GND[c] + hemi * (SKY[c] - GND[c]);
            ((a * diff + spec + rim * RIM[c]).clamp(0.0, 1.0) * 255.0) as f32
        })
    }
}

#[cfg(test)]
fn draw(objects: &[Object], cam: &Camera, panel: usize, origin: [usize; 2], opts: Options) -> (Vec<u8>, View) {
    draw_with_ssaa(objects, cam, panel, origin, opts, panel_ssaa(panel, 1))
}

fn draw_with_ssaa(objects: &[Object], cam: &Camera, panel: usize, origin: [usize; 2], opts: Options, ssaa: usize) -> (Vec<u8>, View) {
    let eye = cam.eye;
    let hi = panel * ssaa;
    let (right, upv) = screen(eye, cam.up);
    let (x0, x1, y0, y1) = extent(objects.iter().flat_map(|o| &o.mesh.verts), right, upv);
    let scale_hi = hi as f64 * FILL / (x1 - x0).max(y1 - y0).max(1e-9);
    let scale = scale_hi / ssaa as f64;
    let (cx, cy) = ((x0 + x1) / 2.0, (y0 + y1) / 2.0);
    let half_hi = hi as f64 / 2.0;
    let studio = Studio::new(eye, right, upv);
    let mut img_hi = vec![245u8; hi * hi * 3];
    let mut zbuf = vec![f64::NEG_INFINITY; hi * hi];
    let mut nbuf = vec![[0.0; 3]; hi * hi];
    let mut fbuf = vec![[0.0; 3]; hi * hi];
    let mut ibuf = vec![EMPTY; hi * hi];
    let mut cut = vec![false; hi * hi];
    let rounding = ROUNDING * objects.iter().flat_map(|o| &o.mesh.verts).fold(0.0, |m: f64, v| m.max(v[0].abs()).max(v[1].abs()).max(v[2].abs()));
    let on_plane = 0.01 / scale;
    struct Fragment {
        pixel: usize,
        depth: f64,
        color: [f32; 3],
        transmission: f32,
    }
    struct Opaque {
        pixel: usize,
        depth: f64,
        at: V3,
        color: [f32; 3],
        shaded: V3,
        face: V3,
        sectioned: bool,
    }
    let mut fragments = Vec::new();
    for (o, ob) in objects.iter().enumerate() {
        let (m, colors, transmission) = (ob.mesh, ob.colors, ob.transmission);
        let mut opaque = Vec::new();
        let corners: Vec<[V3; 3]> = match ob.normals.len() == 3 * m.tris.len() {
            true => ob.normals.chunks(3).map(|c| std::array::from_fn(|k| c[k].map(|x| x as f64))).collect(),
            false => corner_normals(m),
        };
        for (t, corner) in m.tris.iter().zip(&corners) {
            let v = t.map(|i| m.verts[i as usize]);
            let n = normal(v);
            let nl = norm(n);
            if nl == 0.0 {
                continue;
            }
            let outward_face = times(n, 1.0 / nl);
            // Corner normals on the face's side: shading flips toward the camera; overhang uses the unflipped outward normal.
            let outward_corner = corner.map(|c| {
                if c == [0.0; 3] {
                    outward_face
                } else if dot(c, outward_face) < 0.0 {
                    times(c, -1.0)
                } else {
                    c
                }
            });
            let flip = if dot(n, eye) < 0.0 { -1.0 } else { 1.0 };
            let u = times(outward_face, flip);
            let sectioned = opts.section.is_some_and(|(a, at)| u[a].abs() > 0.999 && v.iter().all(|p| (p[a] - at).abs() <= on_plane));
            let col: [f32; 3] = std::array::from_fn(|k| (colors[t[0] as usize][k] + colors[t[1] as usize][k] + colors[t[2] as usize][k]) / 3.0);
            let tr = t.map(|i| transmission.get(i as usize).copied().unwrap_or(0.0) as f64);
            let px = v.map(|p| [half_hi + (dot(p, right) - cx) * scale_hi, half_hi - (dot(p, upv) - cy) * scale_hi, dot(p, eye)]);
            let bx0 = px.iter().map(|p| p[0]).fold(f64::INFINITY, f64::min).floor().max(0.0) as usize;
            let bx1 = (px.iter().map(|p| p[0]).fold(f64::NEG_INFINITY, f64::max).ceil() as usize).min(hi - 1);
            let by0 = px.iter().map(|p| p[1]).fold(f64::INFINITY, f64::min).floor().max(0.0) as usize;
            let by1 = (px.iter().map(|p| p[1]).fold(f64::NEG_INFINITY, f64::max).ceil() as usize).min(hi - 1);
            let area = (px[1][0] - px[0][0]) * (px[2][1] - px[0][1]) - (px[2][0] - px[0][0]) * (px[1][1] - px[0][1]);
            if area.abs() < 1e-12 {
                continue;
            }
            // Top-left rule: a shared edge belongs to one triangle, or transparent seams blend twice.
            let owns = |mut a: [f64; 3], mut b: [f64; 3]| {
                if area < 0.0 {
                    std::mem::swap(&mut a, &mut b);
                }
                b[1] < a[1] || b[1] == a[1] && b[0] > a[0]
            };
            for yy in by0..=by1 {
                for xx in bx0..=bx1 {
                    let (sx, sy) = (xx as f64 + 0.5, yy as f64 + 0.5);
                    let e = |a: [f64; 3], b: [f64; 3]| (b[0] - a[0]) * (sy - a[1]) - (b[1] - a[1]) * (sx - a[0]);
                    let (w0, w1, w2) = (e(px[1], px[2]) / area, e(px[2], px[0]) / area, e(px[0], px[1]) / area);
                    if w0 < 0.0 || w1 < 0.0 || w2 < 0.0 || w0 == 0.0 && !owns(px[1], px[2]) || w1 == 0.0 && !owns(px[2], px[0]) || w2 == 0.0 && !owns(px[0], px[1]) {
                        continue;
                    }
                    let depth = w0 * px[0][2] + w1 * px[1][2] + w2 * px[2][2];
                    let k = yy * hi + xx;
                    if depth > zbuf[k] {
                        let transmission = (w0 * tr[0] + w1 * tr[1] + w2 * tr[2]).clamp(0.0, 1.0);
                        let outward = unit(add(add(times(outward_corner[0], w0), times(outward_corner[1], w1)), times(outward_corner[2], w2)));
                        let outward = if outward == [0.0; 3] { outward_face } else { outward };
                        let shaded = times(outward, flip);
                        let mut color = studio.shade(shaded, col);
                        if let Some((cos_angle, bed_z)) = opts.overhang_cos
                            && !sectioned
                            && -outward[2] > cos_angle
                        {
                            let at_z = w0 * v[0][2] + w1 * v[1][2] + w2 * v[2][2];
                            if at_z > bed_z {
                                let lit = (0.72 + 0.28 * dot(shaded, eye).abs()) as f32;
                                for c in 0..3 {
                                    color[c] = color[c] * 0.2 + OVERHANG[c] * lit * 0.8;
                                }
                            }
                        }
                        if transmission == 0.0 {
                            let at = std::array::from_fn(|a| w0 * v[0][a] + w1 * v[1][a] + w2 * v[2][a]);
                            opaque.push(Opaque { pixel: k, depth, at, color, shaded, face: u, sectioned });
                        } else if transmission < 1.0 {
                            fragments.push(Fragment { pixel: k, depth, color, transmission: transmission as f32 });
                        }
                    }
                }
            }
        }
        let earlier: Vec<Solid> = objects[..o].iter().filter_map(|e| e.solid).collect();
        let reach = ob.solid.map_or(0.0, |s| s.reach);
        let within = |p: &V3, s: &Solid| (0..3).all(|a| p[a] >= s.lo[a] - reach && p[a] <= s.hi[a] + reach);
        let asked: Vec<usize> = (0..opaque.len()).filter(|&i| opaque[i].depth > zbuf[opaque[i].pixel] && earlier.iter().any(|s| within(&opaque[i].at, s))).collect();
        let mut hidden = vec![false; opaque.len()];
        if !asked.is_empty() {
            let mut pts: Vec<V3> = asked.iter().map(|&i| opaque[i].at).collect();
            // Newton steps onto its own surface (one per face meeting at a box corner); the residual is charged to the test.
            let mut left = vec![0.0; pts.len()];
            if let Some(own) = ob.solid {
                for step in 0..4 {
                    let gs = (own.field)(&pts);
                    if step == 3 {
                        left = gs.iter().map(|g| (g[0] / norm([g[1], g[2], g[3]])).abs()).map(|d| if d.is_finite() { d } else { 0.0 }).collect();
                    } else {
                        pts = pts.iter().zip(gs).map(|(p, g)| onto(*p, g)).collect();
                    }
                }
            }
            for s in &earlier {
                let (idx, inside): (Vec<usize>, Vec<V3>) = asked.iter().zip(&pts).enumerate().filter(|(_, (_, p))| within(p, s)).map(|(j, (_, p))| (j, *p)).unzip();
                for (j, g) in idx.into_iter().zip((s.field)(&inside)) {
                    hidden[asked[j]] |= g[0] <= (left[j] + rounding) * norm([g[1], g[2], g[3]]);
                }
            }
        }
        for (f, _) in opaque.into_iter().zip(hidden).filter(|(_, h)| !h) {
            let k = f.pixel;
            if f.depth > zbuf[k] {
                zbuf[k] = f.depth;
                (nbuf[k], fbuf[k], ibuf[k], cut[k]) = (f.shaded, f.face, o as u32, f.sectioned);
                for c in 0..3 {
                    img_hi[k * 3 + c] = f.color[c] as u8;
                }
            }
        }
    }
    let pitch = (panel / 64).max(4) * ssaa;
    for k in 0..hi * hi {
        if cut[k] && (k % hi + k / hi) % pitch < ssaa {
            mark(&mut img_hi[k * 3..k * 3 + 3], 0.55);
        }
    }
    ssao(&mut img_hi, &zbuf, &nbuf, &ibuf, hi, ssaa, scale_hi, right, upv, eye);
    outline(&mut img_hi, &zbuf, &nbuf, &fbuf, &ibuf, hi, ssaa, eye, [times(right, 1.0 / scale_hi), times(upv, -1.0 / scale_hi)]);
    // Translucent layers over the opaque result, farthest first, regardless of object order.
    fragments.sort_unstable_by(|a, b| a.pixel.cmp(&b.pixel).then_with(|| a.depth.total_cmp(&b.depth)));
    for f in fragments {
        if f.depth > zbuf[f.pixel] {
            for c in 0..3 {
                let behind = img_hi[f.pixel * 3 + c] as f32;
                img_hi[f.pixel * 3 + c] = (f.color[c] * (1.0 - f.transmission) + behind * f.transmission) as u8;
            }
        }
    }
    let mut img = downsample(img_hi, panel, panel, ssaa);
    let half = panel as f64 / 2.0;
    let mut rects: Vec<(f64, f64, f64, f64, f64)> = Vec::new();
    for (lo, hi_box) in opts.left_out {
        let (sx0, sx1, sy0, sy1) = extent(&box_corners(*lo, *hi_box), right, upv);
        let (x0, x1, y0, y1) = (half + (sx0 - cx) * scale, half + (sx1 - cx) * scale, half - (sy1 - cy) * scale, half - (sy0 - cy) * scale);
        if !(x0.is_finite() && x1.is_finite() && y0.is_finite() && y1.is_finite()) {
            continue;
        }
        let front = box_corners(*lo, *hi_box).iter().map(|c| dot(*c, eye)).fold(f64::NEG_INFINITY, f64::max);
        rects.push((x0, y0, x1, y1, front));
    }
    for (x0, y0, x1, y1, front) in dedup_rects(rects) {
        let clampi = |v: f64| v.round().clamp(0.0, (panel - 1) as f64) as usize;
        for (d, color) in [(3.0, [40, 0, 40]), (2.0, LEFT_OUT), (1.0, LEFT_OUT)] {
            let (x0, x1, y0, y1) = (clampi(x0 - d), clampi(x1 + d), clampi(y0 - d), clampi(y1 + d));
            let mut put = |x: usize, y: usize| {
                let hx = (x * ssaa + ssaa / 2).min(hi - 1);
                let hy = (y * ssaa + ssaa / 2).min(hi - 1);
                if front >= zbuf[hy * hi + hx] - 0.01 {
                    img[(y * panel + x) * 3..][..3].copy_from_slice(&color);
                }
            };
            for x in x0..=x1 {
                put(x, y0);
                put(x, y1);
            }
            for y in y0..=y1 {
                put(x0, y);
                put(x1, y);
            }
        }
    }
    (img, View { name: cam.name.clone(), eye, right, up: upv, mm_per_px: 1.0 / scale, origin })
}

fn downsample(img_hi: Vec<u8>, pw: usize, ph: usize, ssaa: usize) -> Vec<u8> {
    if ssaa == 1 {
        return img_hi;
    }
    let hi_w = pw * ssaa;
    let area = (ssaa * ssaa) as u32;
    let half = area / 2;
    let mut img = vec![0u8; pw * ph * 3];
    for y in 0..ph {
        for x in 0..pw {
            let mut sum = [0u32; 3];
            for sy in 0..ssaa {
                let row = (y * ssaa + sy) * hi_w + x * ssaa;
                for sx in 0..ssaa {
                    let src = (row + sx) * 3;
                    for c in 0..3 {
                        sum[c] += img_hi[src + c] as u32;
                    }
                }
            }
            let dst = (y * pw + x) * 3;
            for c in 0..3 {
                img[dst + c] = ((sum[c] + half) / area) as u8;
            }
        }
    }
    img
}

fn onto(p: V3, g: [f64; 4]) -> V3 {
    let n2 = g[1] * g[1] + g[2] * g[2] + g[3] * g[3];
    let k = g[0] / n2;
    if n2 > 0.0 && k.is_finite() { [p[0] - k * g[1], p[1] - k * g[2], p[2] - k * g[3]] } else { p }
}

#[allow(clippy::too_many_arguments)]
fn ssao(img: &mut [u8], zbuf: &[f64], nbuf: &[V3], ibuf: &[u32], hi: usize, ssaa: usize, scale: f64, right: V3, upv: V3, eye: V3) {
    // Radius in output pixels, scaled by ssaa so pockets don't jump when panel_ssaa switches.
    let out_panel = hi / ssaa;
    let r2 = ((out_panel / 16).clamp(2, 10) * ssaa) as isize;
    let r1 = (r2 / 2).max(ssaa as isize);
    let d2 = (r2 * 7 + 5) / 10;
    let taps = [(r1, 0), (-r1, 0), (0, r1), (0, -r1), (d2, d2), (-d2, d2), (d2, -d2), (-d2, -d2)];
    let range = 3.0 * r2 as f64;
    let range2 = range * range;
    let p_isize = hi as isize;
    for y in 0..hi {
        for x in 0..hi {
            let k = y * hi + x;
            if ibuf[k] == EMPTY {
                continue;
            }
            let z0 = zbuf[k];
            let n = nbuf[k];
            let (nx, ny, nz) = (dot(n, right), -dot(n, upv), dot(n, eye));
            let mut occ = 0.0;
            for &(dx, dy) in &taps {
                let (sx, sy) = (x as isize + dx, y as isize + dy);
                if sx < 0 || sx >= p_isize || sy < 0 || sy >= p_isize {
                    continue;
                }
                let j = sy as usize * hi + sx as usize;
                if ibuf[j] == EMPTY {
                    continue;
                }
                let (vx, vy, vz) = (dx as f64, dy as f64, (zbuf[j] - z0) * scale);
                let dist2 = vx * vx + vy * vy + vz * vz;
                if dist2 > 0.0 && dist2 < range2 {
                    let dist = dist2.sqrt();
                    let sin_h = (vx * nx + vy * ny + vz * nz) / dist;
                    if sin_h > 0.08 {
                        occ += (sin_h - 0.08) * (1.0 - dist2 / range2);
                    }
                }
            }
            if occ > 0.0 {
                mark(&mut img[k * 3..k * 3 + 3], (occ * (1.35 / 8.0)).min(0.55) as f32);
            }
        }
    }
}

/// G-buffer feature lines (Saito & Takahashi): silhouettes, object boundaries, creases, and depth steps that
/// neither pixel's plane explains within 1.5 px; drawn on the nearer pixel, `ssaa` subpixels wide.
#[allow(clippy::too_many_arguments)]
fn outline(img: &mut [u8], zbuf: &[f64], nbuf: &[V3], fbuf: &[V3], ibuf: &[u32], panel: usize, ssaa: usize, eye: V3, step: [V3; 2]) {
    let gap = 1.5 * norm(step[0]);
    let rise = |k: usize, m: V3| -dot(fbuf[k], m) / dot(fbuf[k], eye).max(EDGE_ON);
    let mut line = vec![false; panel * panel];
    for y in 0..panel {
        for x in 0..panel {
            let k = y * panel + x;
            for (j, m, (dx, dy)) in
                [(x + 1 < panel).then(|| (k + 1, step[0], (1isize, 0isize))), (y + 1 < panel).then(|| (k + panel, step[1], (0isize, 1isize)))].into_iter().flatten()
            {
                if ibuf[k] == EMPTY && ibuf[j] == EMPTY {
                    continue;
                }
                let depth_step = (zbuf[j] - zbuf[k] - rise(k, m)).abs() > gap && (zbuf[k] - zbuf[j] - rise(j, times(m, -1.0))).abs() > gap;
                let same_obj = ibuf[k] == ibuf[j];
                let edge = !same_obj || dot(nbuf[k], nbuf[j]) < CREASE || depth_step;
                if edge {
                    let luma = |p: usize| img[p * 3] as u16 + img[p * 3 + 1] as u16 + img[p * 3 + 2] as u16;
                    let pick_k = if same_obj && !depth_step || (zbuf[k] - zbuf[j]).abs() <= 1e-6 * gap { luma(k) <= luma(j) } else { zbuf[k] > zbuf[j] };
                    let (mut prev, mut cx, mut cy, sdx, sdy, mv) =
                        if pick_k { (k, x as isize, y as isize, -dx, -dy, times(m, -1.0)) } else { (j, x as isize + dx, y as isize + dy, dx, dy, m) };
                    line[prev] = true;
                    for _ in 1..ssaa {
                        cx += sdx;
                        cy += sdy;
                        if cx < 0 || cx >= panel as isize || cy < 0 || cy >= panel as isize {
                            break;
                        }
                        let next = cy as usize * panel + cx as usize;
                        if ibuf[next] == ibuf[prev] && dot(nbuf[next], nbuf[prev]) >= CREASE && (zbuf[next] - zbuf[prev] - rise(prev, mv)).abs() <= gap {
                            line[next] = true;
                            prev = next;
                        } else {
                            break;
                        }
                    }
                }
            }
        }
    }
    for (k, _) in line.iter().enumerate().filter(|l| *l.1) {
        mark(&mut img[k * 3..k * 3 + 3], 0.7);
    }
}

fn mark(px: &mut [u8], by: f32) {
    px.iter_mut().for_each(|c| *c = (*c as f32 * (1.0 - by)) as u8);
}

fn text(img: &mut [u8], w: usize, at: [usize; 2], end: usize, s: &str, k: usize, color: [u8; 3]) {
    let h = img.len() / 3 / w;
    for (n, ch) in s.chars().enumerate() {
        for (r, row) in glyph(ch.to_ascii_uppercase()).iter().enumerate() {
            for (c, _) in row.bytes().enumerate().filter(|b| b.1 == b'#') {
                let (x0, y0) = (at[0] + (n * 6 + c) * k, at[1] + r * k);
                for y in y0..(y0 + k).min(h) {
                    for x in x0..(x0 + k).min(end.min(w)) {
                        img[(y * w + x) * 3..][..3].copy_from_slice(&color);
                    }
                }
            }
        }
    }
}

/// 5x7 bitmap (upper case; unknown characters blank).
pub fn glyph(c: char) -> [&'static str; 7] {
    match c {
        'A' => [".###.", "#...#", "#...#", "#####", "#...#", "#...#", "#...#"],
        'B' => ["####.", "#...#", "#...#", "####.", "#...#", "#...#", "####."],
        'C' => [".###.", "#...#", "#....", "#....", "#....", "#...#", ".###."],
        'D' => ["####.", "#...#", "#...#", "#...#", "#...#", "#...#", "####."],
        'E' => ["#####", "#....", "#....", "####.", "#....", "#....", "#####"],
        'F' => ["#####", "#....", "#....", "####.", "#....", "#....", "#...."],
        'G' => [".###.", "#...#", "#....", "#.###", "#...#", "#...#", ".####"],
        'H' => ["#...#", "#...#", "#...#", "#####", "#...#", "#...#", "#...#"],
        'I' => [".###.", "..#..", "..#..", "..#..", "..#..", "..#..", ".###."],
        'J' => ["..###", "...#.", "...#.", "...#.", "...#.", "#..#.", ".##.."],
        'K' => ["#...#", "#..#.", "#.#..", "##...", "#.#..", "#..#.", "#...#"],
        'L' => ["#....", "#....", "#....", "#....", "#....", "#....", "#####"],
        'M' => ["#...#", "##.##", "#.#.#", "#.#.#", "#...#", "#...#", "#...#"],
        'N' => ["#...#", "#...#", "##..#", "#.#.#", "#..##", "#...#", "#...#"],
        'O' => [".###.", "#...#", "#...#", "#...#", "#...#", "#...#", ".###."],
        'P' => ["####.", "#...#", "#...#", "####.", "#....", "#....", "#...."],
        'Q' => [".###.", "#...#", "#...#", "#...#", "#.#.#", "#..#.", ".##.#"],
        'R' => ["####.", "#...#", "#...#", "####.", "#.#..", "#..#.", "#...#"],
        'S' => [".####", "#....", "#....", ".###.", "....#", "....#", "####."],
        'T' => ["#####", "..#..", "..#..", "..#..", "..#..", "..#..", "..#.."],
        'U' => ["#...#", "#...#", "#...#", "#...#", "#...#", "#...#", ".###."],
        'V' => ["#...#", "#...#", "#...#", "#...#", "#...#", ".#.#.", "..#.."],
        'W' => ["#...#", "#...#", "#...#", "#.#.#", "#.#.#", "#.#.#", ".#.#."],
        'X' => ["#...#", "#...#", ".#.#.", "..#..", ".#.#.", "#...#", "#...#"],
        'Y' => ["#...#", "#...#", ".#.#.", "..#..", "..#..", "..#..", "..#.."],
        'Z' => ["#####", "....#", "...#.", "..#..", ".#...", "#....", "#####"],
        '0' => [".###.", "#...#", "#..##", "#.#.#", "##..#", "#...#", ".###."],
        '1' => ["..#..", ".##..", "..#..", "..#..", "..#..", "..#..", ".###."],
        '2' => [".###.", "#...#", "....#", "...#.", "..#..", ".#...", "#####"],
        '3' => ["#####", "...#.", "..#..", "...#.", "....#", "#...#", ".###."],
        '4' => ["...#.", "..##.", ".#.#.", "#..#.", "#####", "...#.", "...#."],
        '5' => ["#####", "#....", "####.", "....#", "....#", "#...#", ".###."],
        '6' => ["..##.", ".#...", "#....", "####.", "#...#", "#...#", ".###."],
        '7' => ["#####", "....#", "...#.", "..#..", ".#...", ".#...", ".#..."],
        '8' => [".###.", "#...#", "#...#", ".###.", "#...#", "#...#", ".###."],
        '9' => [".###.", "#...#", "#...#", ".####", "....#", "...#.", ".##.."],
        '.' => [".....", ".....", ".....", ".....", ".....", ".##..", ".##.."],
        ':' => [".....", ".##..", ".##..", ".....", ".##..", ".##..", "....."],
        '(' => ["...#.", "..#..", ".#...", ".#...", ".#...", "..#..", "...#."],
        ')' => [".#...", "..#..", "...#.", "...#.", "...#.", "..#..", ".#..."],
        '-' => [".....", ".....", ".....", "#####", ".....", ".....", "....."],
        '+' => [".....", "..#..", "..#..", "#####", "..#..", "..#..", "....."],
        '/' => [".....", "....#", "...#.", "..#..", ".#...", "#....", "....."],
        '·' => [".....", ".....", ".....", "..#..", ".....", ".....", "....."],
        '°' => [".##..", "#..#.", ".##..", ".....", ".....", ".....", "....."],
        ',' => [".....", ".....", ".....", ".....", ".##..", "..#..", ".#..."],
        '²' => [".##..", "...#.", "..#..", ".###.", ".....", ".....", "....."],
        _ => [".....", ".....", ".....", ".....", ".....", ".....", "....."],
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn transmission_composites_in_depth_order_once_per_surface() {
        let square = |z| Mesh { verts: vec![[-1.0, -1.0, z], [1.0, -1.0, z], [1.0, 1.0, z], [-1.0, 1.0, z]], tris: vec![[0, 1, 2], [0, 2, 3]] };
        let (back, front, behind) = (square(0.0), square(1.0), square(-1.0));
        let (red, blue, green) = ([[1.0, 0.0, 0.0]; 4], [[0.0, 0.0, 1.0]; 4], [[0.0, 1.0, 0.0]; 4]);
        let glass = [0.78; 4];
        let top = Camera::named("top").unwrap();
        let draw = |objects: &[Object]| super::draw(objects, &top, 64, [0, 0], Options::default()).0;
        let opaque = draw(&[Object::plain(&back, &red)]);
        let shown =
            draw(&[Object::plain(&back, &red), Object { transmission: &glass, ..Object::plain(&front, &blue) }, Object { transmission: &glass, ..Object::plain(&behind, &green) }]);
        let reversed =
            draw(&[Object { transmission: &glass, ..Object::plain(&behind, &green) }, Object { transmission: &glass, ..Object::plain(&front, &blue) }, Object::plain(&back, &red)]);
        assert_eq!(shown, reversed, "submission order must not change transparency or opaque occlusion");
        // (32, 32) lies on the shared diagonal: one layer, not two.
        for (x, y) in [(31, 32), (32, 32), (25, 30)] {
            let k = (y * 64 + x) * 3;
            assert!((shown[k] as f64 / opaque[k] as f64 - 0.78).abs() < 0.01, "{:?}", &shown[k..k + 3]);
            assert_eq!(shown[k + 1], 0, "the green layer behind the opaque one is hidden");
            assert!(shown[k + 2] > 0);
        }
        assert_eq!(draw(&[Object::plain(&back, &red), Object { transmission: &[1.0; 4], ..Object::plain(&front, &blue) }]), opaque);
    }

    fn squares(sq: &[(f64, f64)]) -> Mesh {
        let mut m = Mesh { verts: vec![], tris: vec![] };
        for &(c, z) in sq {
            let b = m.verts.len() as u32;
            m.verts.extend([[-c, -c, z], [c, -c, z], [c, c, z], [-c, c, z]]);
            m.tris.extend([[b, b + 1, b + 2], [b, b + 2, b + 3]]);
        }
        m
    }

    #[test]
    fn steps_in_depth_are_outlined_and_section_faces_hatched() {
        let m = squares(&[(1.0, 0.0), (0.5, 0.5)]);
        let grey = [[0.6; 3]; 8];
        let top = Camera::named("top").unwrap();
        let px = |img: &[u8], x: usize| img[(32 * 64 + x) * 3];
        let plain = super::draw(&[Object::plain(&m, &grey)], &top, 64, [0, 0], Options::default()).0;
        assert_eq!(px(&plain, 10), px(&plain, 25), "floor and plate are lit alike");
        assert!(px(&plain, 3) < px(&plain, 10) / 2, "the silhouette is a line");
        // 2x SSAA: the rim at x = 17.6 straddles pixels 17 and 18; 16 is pure floor.
        let px25 = px(&plain, 25) as u16;
        assert!((px(&plain, 17) as u16) < px25 * 4 / 5 && (px(&plain, 18) as u16) < px25 * 4 / 5, "the plate's rim is outlined");
        assert_eq!(px(&plain, 16), px(&plain, 10), "on the nearer side only");
        let cut = super::draw(&[Object::plain(&m, &grey)], &top, 64, [0, 0], Options { section: Some((2, 0.5)), ..Options::default() }).0;
        assert!(px(&cut, 24) < px(&plain, 24) && px(&cut, 25) == px(&plain, 25), "the plate on the plane is hatched");
        assert_eq!(px(&cut, 8), px(&plain, 8), "the floor off it is not");
    }

    fn boxed(c: V3, h: V3) -> impl Fn(&[V3]) -> Vec<[f64; 4]> + Sync {
        move |p: &[V3]| {
            p.iter()
                .map(|p| {
                    let d: Vec<f64> = (0..3).map(|a| (p[a] - c[a]).abs() - h[a]).collect();
                    let a = (0..3).max_by(|&i, &j| d[i].total_cmp(&d[j])).unwrap();
                    let mut g = [d[a], 0.0, 0.0, 0.0];
                    g[1 + a] = (p[a] - c[a]).signum();
                    g
                })
                .collect()
        }
    }

    #[test]
    fn coincident_faces_of_two_objects_show_one() {
        let slab = boxed([0.0, 0.0, -1.0], [1.0, 1.0, 1.0]);
        let solid = Solid { lo: [-1.0, -1.0, -2.0], hi: [1.0, 1.0, 0.0], field: &slab, reach: 0.1 };
        let (a, b) = (squares(&[(1.0, 0.0)]), squares(&[(1.05, 0.001)]));
        let (red, blue) = ([[1.0, 0.0, 0.0]; 4], [[0.0, 0.0, 1.0]; 4]);
        let top = Camera::named("top").unwrap();
        let img = super::draw(
            &[Object { solid: Some(solid), ..Object::plain(&a, &red) }, Object { solid: Some(solid), ..Object::plain(&b, &blue) }],
            &top,
            64,
            [0, 0],
            Options::default(),
        )
        .0;
        assert!(img.chunks(3).all(|p| p[2] <= p[0] || p == [245; 3]), "the blue square never shows through the red one");
        let raised = boxed([0.0, 0.0, -0.9995], [1.05, 1.05, 1.0]);
        let cover = Solid { lo: [-1.05, -1.05, -2.0], hi: [1.05, 1.05, 0.0005], field: &raised, reach: 0.1 };
        for z in [0.001, 0.0001] {
            let b = squares(&[(1.05, z)]);
            let img = super::draw(
                &[Object { solid: Some(solid), ..Object::plain(&a, &red) }, Object { solid: Some(cover), ..Object::plain(&b, &blue) }],
                &top,
                64,
                [0, 0],
                Options::default(),
            )
            .0;
            assert!(img.chunks(3).all(|p| p[0] <= p[2]), "the blue square, nearer, hides the red one (its mesh at {z})");
        }
    }

    fn sphere(n: usize) -> Mesh {
        let mut m = Mesh { verts: vec![[0.0, 0.0, 1.0], [0.0, 0.0, -1.0]], tris: vec![] };
        let (rings, at) = (n / 2, |r: usize, s: usize| (2 + (r - 1) * n + s % n) as u32);
        for r in 1..rings {
            let th = std::f64::consts::PI * r as f64 / rings as f64;
            m.verts.extend((0..n).map(|s| {
                let ph = std::f64::consts::TAU * s as f64 / n as f64;
                [th.sin() * ph.cos(), th.sin() * ph.sin(), th.cos()]
            }));
        }
        for s in 0..n {
            m.tris.push([0, at(1, s), at(1, s + 1)]);
            m.tris.push([1, at(rings - 1, s + 1), at(rings - 1, s)]);
            for r in 1..rings - 1 {
                m.tris.extend([[at(r, s), at(r + 1, s), at(r + 1, s + 1)], [at(r, s), at(r + 1, s + 1), at(r, s + 1)]]);
            }
        }
        m
    }

    #[test]
    fn a_faceted_smooth_surface_is_shaded_smooth() {
        let m = sphere(24);
        let grey = vec![[0.6; 3]; m.verts.len()];
        let exact: Vec<[f32; 3]> = m.tris.iter().flat_map(|t| t.map(|i| m.verts[i as usize].map(|x| x as f32))).collect();
        for normals in [&[][..], &exact[..]] {
            let img = super::draw(&[Object { normals, ..Object::plain(&m, &grey) }], &Camera::named("iso").unwrap(), 128, [0, 0], Options::default()).0;
            // Outline radius: 0.9 * 64 px.
            let inside = |x: usize, y: usize| ((x as f64 - 63.5).powi(2) + (y as f64 - 63.5).powi(2)).sqrt() < 0.8 * 57.6;
            let mut step = 0;
            for y in 0..127 {
                for x in (0..127).filter(|&x| inside(x, y) && inside(x + 1, y + 1)) {
                    let k = (y * 128 + x) * 3;
                    step = step.max(img[k].abs_diff(img[k + 3])).max(img[k].abs_diff(img[k + 128 * 3]));
                }
            }
            assert!(step <= 6, "neighbouring pixels differ by {step} levels, normals given: {}", !normals.is_empty());
        }
    }

    #[test]
    fn a_crease_is_a_dark_line_on_any_surface() {
        let roof = Mesh {
            verts: vec![[-1.0, -1.0, 0.0], [0.0, -1.0, 1.0], [0.0, 1.0, 1.0], [-1.0, 1.0, 0.0], [1.0, -1.0, 0.0], [1.0, 1.0, 0.0]],
            tris: vec![[0, 1, 2], [0, 2, 3], [1, 4, 5], [1, 5, 2]],
        };
        for shade in [0.9, 0.1] {
            let paint = [[shade; 3]; 6];
            let img = super::draw(&[Object::plain(&roof, &paint)], &Camera::named("top").unwrap(), 64, [0, 0], Options::default()).0;
            let px = |x: usize| img[(32 * 64 + x) * 3];
            let ridge = (30..34).map(px).min().unwrap();
            assert!(ridge < px(20) / 2 && ridge < px(44) / 2, "the ridge {ridge}, the faces {} and {}", px(20), px(44));
        }
    }

    #[test]
    fn a_colour_scale_reads_its_range_under_the_image() {
        let (img, h) = with_scale(vec![245; 512 * 100 * 3], 512, "stress (MPa)", (0.0, 34.66), &|t| [t as f32, 0.0, 1.0 - t as f32], "");
        assert_eq!((img.len(), h), (512 * 116 * 3, 116));
        let row: Vec<&[u8]> = img[(108 * 512) * 3..(109 * 512) * 3].chunks(3).collect();
        let (blue, red) = (row.iter().position(|p| p == &[0, 0, 255]).unwrap(), row.iter().rposition(|p| p == &[255, 0, 0]).unwrap());
        assert!(blue < red && red - blue > 200, "the bar runs low to high, left to right");
        assert_eq!([significant(34.66), significant(0.0), significant(1250.4), significant(0.012345)], ["34.7", "0", "1250", "0.0123"]);
    }

    #[test]
    fn a_caption_fits_its_panel_whole() {
        for panel in [32, 64, 100, 128, 255, 256, 300, 511, 512, 1024, 4096] {
            let k = (panel / 256).max(1);
            for (boxed, n) in [(true, 1), (false, 1), (false, 2), (false, 12), (false, 1234), (false, 10000), (false, usize::MAX)] {
                let c = caption(boxed, n, panel, k);
                let w = panel + 300 * k;
                let (mut clipped, mut whole) = (vec![245u8; w * 16 * k * 3], vec![245u8; w * 16 * k * 3]);
                text(&mut clipped, w, [4 * k, 4 * k], panel - 2, &c, k, LEFT_OUT);
                text(&mut whole, w, [4 * k, 4 * k], w, &c, k, LEFT_OUT);
                assert!(clipped == whole, "{panel} px, k {k}: '{c}' is cut");
                let count = n.to_string();
                if !boxed && (4 + count.len() * 6 - 1) * k + 2 <= panel {
                    assert!(c.contains(&count), "{panel} px: '{c}' leaves out the count {n}");
                }
            }
        }
        assert_eq!(caption(false, 1, 256, 1), "1 region may miss features, not boxed");
        assert_eq!(caption(false, 3, 200, 1), "3 regions may miss features");
        assert_eq!(caption(false, 3, 128, 1), "3 regions unboxed");
        assert_eq!(caption(false, 3, 64, 1), "3 unboxed");
        assert_eq!(caption(true, 3, 256, 1), "magenta: it may leave out features");
    }

    #[test]
    fn each_view_is_labelled() {
        let m = squares(&[(1.0, 0.0)]);
        let (img, w, _, views) = render(&[Object::plain(&m, &[[0.6; 3]; 4])], &Camera::sheet(), 512, None, &[]);
        for v in &views {
            let label = (v.origin[1] + 4..v.origin[1] + 18).any(|y| (v.origin[0] + 4..v.origin[0] + 60).any(|x| img[(y * w + x) * 3..][..3] == [70; 3]));
            assert!(label, "{}", v.name);
        }
        assert_eq!((w, views.len()), (512, 4));
        let (_, w, h, one) = render(&[Object::plain(&m, &[[0.6; 3]; 4])], &[Camera::named("back").unwrap()], 300, None, &[]);
        assert_eq!((w, h, one[0].right), (300, 300, [-1.0, 0.0, 0.0]));
    }

    #[test]
    fn ssaa_preserves_dimensions_antialiases_edges_and_keeps_labels_crisp() {
        let diamond = Mesh { verts: vec![[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [-1.0, 0.0, 0.0]], tris: vec![[0, 1, 2], [0, 2, 3]] };
        let grey = [[0.55; 3]; 4];
        let (img, w, h, views) = render(&[Object::plain(&diamond, &grey)], &Camera::sheet(), 256, None, &[]);
        assert_eq!((w, h, img.len(), views.len()), (256, 256, 256 * 256 * 3, 4));
        let top = &views[1];
        let mut blended_edge = 0;
        for y in top.origin[1] + 20..top.origin[1] + 108 {
            for x in top.origin[0] + 20..top.origin[0] + 108 {
                let p = img[(y * w + x) * 3];
                if p > 150 && p < 240 {
                    blended_edge += 1;
                }
            }
        }
        assert!(blended_edge > 40, "expected anti-aliased edge pixels under 2× SSAA, got {blended_edge}");
        assert_eq!(&img[(10 * w + 128) * 3..][..3], &[150; 3]);
        let has_crisp_label = (top.origin[1] + 4..top.origin[1] + 16).any(|y| (top.origin[0] + 4..top.origin[0] + 60).any(|x| img[(y * w + x) * 3..][..3] == [70; 3]));
        assert!(has_crisp_label, "1× label text should stay crisp");
    }

    #[test]
    fn dark_materials_stay_readable_with_studio_shading_and_highlights() {
        let m = sphere(24);
        let black_petg = vec![[0.03; 3]; m.verts.len()];
        let img = super::draw(&[Object::plain(&m, &black_petg)], &Camera::named("iso").unwrap(), 128, [0, 0], Options::default()).0;
        let interior: Vec<u8> = (0..128)
            .flat_map(|y| (0..128).map(move |x| (x, y)))
            .filter(|&(x, y)| ((x as f64 - 63.5).powi(2) + (y as f64 - 63.5).powi(2)).sqrt() < 0.75 * 57.6)
            .map(|(x, y)| img[(y * 128 + x) * 3])
            .collect();
        let lo = *interior.iter().min().unwrap();
        let hi = *interior.iter().max().unwrap();
        assert!(lo >= 12, "shadow side of black PETG crushed too dark: min {lo}");
        assert!(hi >= 75, "key + specular on black PETG should lift highlights: max {hi}");
        assert!(hi - lo >= 40, "black PETG lacks readable form contrast: {lo}..{hi}");
    }

    #[test]
    fn ssao_darkens_concave_pocket_relative_to_open_floor() {
        // Pocket floor at x >= 51 has the open floor's normal and lighting: only SSAO can darken it.
        let open = squares(&[(1.0, 0.0)]);
        let pocket = Mesh {
            verts: vec![
                [-1.0, -1.0, 0.14],
                [1.0, -1.0, 0.14],
                [1.0, 1.0, 0.14],
                [-1.0, 1.0, 0.14],
                [-0.25, -0.25, 0.14],
                [0.25, -0.25, 0.14],
                [0.25, 0.25, 0.14],
                [-0.25, 0.25, 0.14],
                [-0.25, -0.25, 0.0],
                [0.25, -0.25, 0.0],
                [0.25, 0.25, 0.0],
                [-0.25, 0.25, 0.0],
            ],
            tris: vec![[0, 1, 5], [0, 5, 4], [1, 2, 6], [1, 6, 5], [2, 3, 7], [2, 7, 6], [3, 0, 4], [3, 4, 7], [8, 9, 10], [8, 10, 11]],
        };
        let grey_open = vec![[0.65; 3]; open.verts.len()];
        let grey_pocket = vec![[0.65; 3]; pocket.verts.len()];
        let top = Camera::named("top").unwrap();
        let img_open = super::draw(&[Object::plain(&open, &grey_open)], &top, 128, [0, 0], Options::default()).0;
        let img_pocket = super::draw(&[Object::plain(&pocket, &grey_pocket)], &top, 128, [0, 0], Options::default()).0;
        let px = |img: &[u8], x: usize, y: usize| img[(y * 128 + x) * 3];
        let open_mid = px(&img_open, 64, 64);
        let pocket_mid = px(&img_pocket, 64, 64);
        let pocket_wall = px(&img_pocket, 51, 64);
        let pocket_corner = px(&img_pocket, 51, 51);
        assert_eq!(pocket_mid, open_mid, "open centre of pocket matches unoccluded floor");
        assert!(pocket_wall + 10 < open_mid, "pocket floor beside wall should darken under SSAO: wall {pocket_wall}, open {open_mid}");
        assert!(pocket_corner < pocket_wall, "pocket corner should darken more than single wall: corner {pocket_corner}, wall {pocket_wall}");
    }

    fn box_mesh(lo: V3, hi: V3) -> Mesh {
        let [x0, y0, z0] = lo;
        let [x1, y1, z1] = hi;
        Mesh {
            verts: vec![[x0, y0, z0], [x1, y0, z0], [x1, y1, z0], [x0, y1, z0], [x0, y0, z1], [x1, y0, z1], [x1, y1, z1], [x0, y1, z1]],
            tris: vec![[0, 2, 1], [0, 3, 2], [4, 5, 6], [4, 6, 7], [0, 1, 5], [0, 5, 4], [2, 3, 7], [2, 7, 6], [3, 0, 4], [3, 4, 7], [1, 2, 6], [1, 6, 5]],
        }
    }

    #[test]
    fn overhang_highlight_marks_steep_downward_faces_above_bed_only() {
        let mesh = Mesh {
            verts: vec![[-2.0, -1.0, 0.0], [-0.2, -1.0, 0.0], [-0.2, 1.0, 0.0], [-2.0, 1.0, 0.0], [0.2, -1.0, 5.0], [2.0, -1.0, 5.0], [2.0, 1.0, 5.0], [0.2, 1.0, 5.0]],
            tris: vec![[0, 2, 1], [0, 3, 2], [4, 6, 5], [4, 7, 6]],
        };
        let grey = [[0.6; 3]; 8];
        let bottom = Camera::named("bottom").unwrap();
        let top = Camera::named("top").unwrap();
        let cos45 = 45.0_f64.to_radians().cos();
        let opts = Options { overhang_cos: Some((cos45, 0.1)), ..Options::default() };
        let (img_on, w, _, _) = render_with(&[Object::plain(&mesh, &grey)], std::slice::from_ref(&bottom), 128, opts);
        let (img_off, _, _, _) = render(&[Object::plain(&mesh, &grey)], std::slice::from_ref(&bottom), 128, None, &[]);
        // From bottom, right = +x: x = 32 is the bed quad, x = 96 the elevated one.
        let bed_px = &img_on[(64 * w + 32) * 3..][..3];
        let bed_off = &img_off[(64 * w + 32) * 3..][..3];
        let over_px = &img_on[(64 * w + 96) * 3..][..3];
        let over_off = &img_off[(64 * w + 96) * 3..][..3];
        assert_eq!(bed_px, bed_off, "face on the bed must not be highlighted");
        assert!(over_px[0] > 170 && over_px[0] > over_px[1] + 90 && over_px[0] > over_px[2] + 100, "elevated downward face should blend vivid red-orange: {over_px:?}");
        assert!(over_off[0].abs_diff(over_off[2]) < 20, "without overhang_cos, surface stays neutral: {over_off:?}");

        let upward = Mesh { verts: mesh.verts.clone(), tris: vec![[0, 1, 2], [0, 2, 3], [4, 5, 6], [4, 6, 7]] };
        for cam in [&top, &bottom] {
            let (up_on, _, _, _) = render_with(&[Object::plain(&upward, &grey)], std::slice::from_ref(cam), 128, opts);
            let (up_off, _, _, _) = render(&[Object::plain(&upward, &grey)], std::slice::from_ref(cam), 128, None, &[]);
            assert_eq!(up_on, up_off, "upward-wound quads viewed from {} must not highlight", cam.name);
        }

        let glass = [0.7; 8];
        let bed_box = box_mesh([-1.0, -1.0, 0.0], [1.0, 1.0, 5.0]);
        for cam in [&bottom, &top] {
            let ob = [Object { transmission: &glass, ..Object::plain(&bed_box, &grey) }];
            let (on, _, _, _) = render_with(&ob, std::slice::from_ref(cam), 128, opts);
            let (off, _, _, _) = render(&ob, std::slice::from_ref(cam), 128, None, &[]);
            assert_eq!(on, off, "transparent box resting on bed must not highlight its upward top face from {}", cam.name);
        }
        let elev_box = box_mesh([-1.0, -1.0, 2.0], [1.0, 1.0, 5.0]);
        let mut both_down = elev_box.clone();
        both_down.tris[2] = [4, 6, 5];
        both_down.tris[3] = [4, 7, 6];
        let elev_ob = [Object { transmission: &glass, ..Object::plain(&elev_box, &grey) }];
        let both_ob = [Object { transmission: &glass, ..Object::plain(&both_down, &grey) }];
        let (bot_on, _, _, _) = render_with(&elev_ob, std::slice::from_ref(&bottom), 128, opts);
        let (bot_off, _, _, _) = render(&elev_ob, std::slice::from_ref(&bottom), 128, None, &[]);
        let (bot_both, _, _, _) = render_with(&both_ob, std::slice::from_ref(&bottom), 128, opts);
        let c_on = &bot_on[(64 * 128 + 64) * 3..][..3];
        let c_off = &bot_off[(64 * 128 + 64) * 3..][..3];
        let c_both = &bot_both[(64 * 128 + 64) * 3..][..3];
        assert!(c_on[0] > c_off[0] + 20 && c_on[0] > c_on[2] + 35, "elevated transparent box bottom should highlight from bottom: {c_on:?} vs {c_off:?}");
        assert!(c_on[0] < c_both[0] && c_on[2] > c_both[2], "elevated transparent box top face must not also highlight from bottom: outward {c_on:?} vs both-downward {c_both:?}");
        let (top_on, _, _, _) = render_with(&elev_ob, std::slice::from_ref(&top), 128, opts);
        let (top_off, _, _, _) = render(&elev_ob, std::slice::from_ref(&top), 128, None, &[]);
        let t_on = &top_on[(64 * 128 + 64) * 3..][..3];
        let t_off = &top_off[(64 * 128 + 64) * 3..][..3];
        assert!(t_on[0] > t_off[0] + 15 && t_on[0] > t_on[2] + 25, "downward underside seen from top through glass should highlight: {t_on:?} vs {t_off:?}");

        let mut ball = sphere(24);
        for v in &mut ball.verts {
            v[2] += 5.0;
        }
        let ball_grey = vec![[0.6; 3]; ball.verts.len()];
        let front = Camera::named("front").unwrap();
        let (ball_on, _, _, _) = render_with(&[Object::plain(&ball, &ball_grey)], std::slice::from_ref(&front), 128, opts);
        let (ball_off, _, _, _) = render(&[Object::plain(&ball, &ball_grey)], std::slice::from_ref(&front), 128, None, &[]);
        let gentle_on = &ball_on[(76 * 128 + 64) * 3..][..3];
        let gentle_off = &ball_off[(76 * 128 + 64) * 3..][..3];
        let steep_on = &ball_on[(114 * 128 + 64) * 3..][..3];
        assert_eq!(gentle_on, gentle_off, "downward slope gentler than 45° must not highlight");
        assert!(steep_on[0] > 150 && steep_on[0] > steep_on[2] + 80, "downward cap steeper than 45° should highlight red-orange: {steep_on:?}");
    }

    #[test]
    fn dynamic_ssaa_drops_to_1x_above_2048_and_downsamples_cleanly() {
        assert_eq!(panel_ssaa(512, 1), 2);
        assert_eq!(panel_ssaa(2048, 1), 2);
        assert_eq!(panel_ssaa(2049, 1), 1);
        assert_eq!(panel_ssaa(4096, 1), 1);
        assert_eq!(panel_ssaa(1024, 4), 2);
        assert_eq!(panel_ssaa(1025, 4), 1);
        assert_eq!(panel_ssaa(2048, 4), 1);

        let raw = vec![10, 20, 30, 40, 50, 60];
        assert_eq!(downsample(raw.clone(), 2, 1, 1), raw);
        let hi_2x = vec![0, 10, 20, 2, 10, 20, 100, 100, 100, 100, 100, 100, 0, 12, 21, 0, 12, 21, 100, 100, 100, 102, 103, 104];
        assert_eq!(downsample(hi_2x, 2, 1, 2), vec![1, 11, 21, 101, 101, 101]);

        let m = squares(&[(1.0, 0.0), (0.5, 0.5)]);
        let grey = [[0.6; 3]; 8];
        let top = Camera::named("top").unwrap();
        let px = |img: &[u8], x: usize| img[(32 * 64 + x) * 3];
        let plain = draw_with_ssaa(&[Object::plain(&m, &grey)], &top, 64, [0, 0], Options::default(), 1).0;
        assert_eq!(plain.len(), 64 * 64 * 3);
        assert_eq!(px(&plain, 10), px(&plain, 25), "floor and plate are lit alike at 1×");
        assert!(px(&plain, 18) < px(&plain, 25) / 2 && px(&plain, 3) < px(&plain, 10) / 2, "1× rim and silhouette are 1 px dark lines");
        assert_eq!(px(&plain, 17), px(&plain, 10), "1× outline stays on the nearer side only");
        assert_eq!(px(&plain, 19), px(&plain, 25), "1× outline is not widened past 1 pixel");
        let cut = draw_with_ssaa(&[Object::plain(&m, &grey)], &top, 64, [0, 0], Options { section: Some((2, 0.5)), ..Options::default() }, 1).0;
        assert!(px(&cut, 24) < px(&plain, 24) && px(&cut, 25) == px(&plain, 25), "1× section face is hatched");
        assert_eq!(px(&cut, 8), px(&plain, 8), "1× floor off section plane is not hatched");
    }

    #[test]
    fn dedup_rects_drops_contained_and_duplicate_rects() {
        let rects = vec![(0.0, 0.0, 100.0, 100.0, 1.0), (10.0, 10.0, 50.0, 50.0, 2.0), (0.0, 0.0, 100.0, 100.0, 3.0), (200.0, 0.0, 260.0, 40.0, 4.0)];
        let kept = dedup_rects(rects);
        assert_eq!(kept.len(), 2);
        assert_eq!(kept[0], (0.0, 0.0, 100.0, 100.0, 1.0));
        assert_eq!(kept[1], (200.0, 0.0, 260.0, 40.0, 4.0));
    }
}
