use super::*;

fn edge(pts: &[[f64; 3]], i: usize) -> (P, P, f64) {
    let q = pts[(i + 1) % pts.len()];
    ([pts[i][0], pts[i][1]], [q[0], q[1]], pts[i][2])
}

fn ev(t: &T, x: f64, y: f64) -> f64 {
    match t {
        T::Lin(a, b, c, _) => a * x + b * y + c,
        T::Disc(cx, cy, r, _) => (x - cx).hypot(y - cy) - r,
        T::Max(v) => v.iter().map(|t| ev(t, x, y)).fold(f64::MIN, f64::max),
        T::Min(v) => v.iter().map(|t| ev(t, x, y)).fold(f64::MAX, f64::min),
        T::Neg(a) => -ev(a, x, y),
    }
}

fn exact(pts: &[[f64; 3]], x: f64, y: f64) -> f64 {
    use std::f64::consts::{FRAC_PI_2, PI, TAU};
    let (n, p) = (pts.len(), [x, y]);
    let mut d = f64::MAX;
    let mut inside = false;
    let mut cross_at = |a: P, q: P, xq: &dyn Fn() -> f64| {
        if (a[1] > y) != (q[1] > y) && x < xq() {
            inside = !inside;
        }
    };
    for i in 0..n {
        let (a, q, b) = edge(pts, i);
        if b == 0.0 {
            cross_at(a, q, &|| a[0] + (y - a[1]) * (q[0] - a[0]) / (q[1] - a[1]));
            let e = sub(q, a);
            let t = (dot(sub(p, a), e) / dot(e, e)).clamp(0.0, 1.0);
            d = d.min(norm(sub(p, add(a, mul(e, t)))));
            continue;
        }
        let arc = arc_of(a, q, b);
        let (u, ua) = (sub(p, arc.c), sub(a, arc.c));
        let (t0, sweep) = (ua[1].atan2(ua[0]), 4.0 * b.atan());
        let turn = (b.signum() * cross(ua, u)).atan2(dot(ua, u)).rem_euclid(TAU);
        d = d.min(if turn <= sweep.abs() { (norm(u) - arc.r).abs() } else { norm(sub(p, a)).min(norm(sub(p, q))) });
        let mut cuts: Vec<(f64, P)> = vec![(0.0, a)];
        let first = ((t0 - FRAC_PI_2) / PI).floor() as i64 - 1;
        for k in first..first + 6 {
            let th = FRAC_PI_2 + k as f64 * PI;
            let along = (th - t0) * sweep.signum();
            if along > 0.0 && along < sweep.abs() {
                cuts.push((along, [arc.c[0], arc.c[1] + if k.rem_euclid(2) == 0 { arc.r } else { -arc.r }]));
            }
        }
        cuts.sort_by(|x, y| x.0.total_cmp(&y.0));
        cuts.push((sweep.abs(), q));
        for w in cuts.windows(2) {
            let mid = t0 + sweep.signum() * 0.5 * (w[0].0 + w[1].0);
            let side = mid.cos().signum();
            cross_at(w[0].1, w[1].1, &|| arc.c[0] + side * (arc.r * arc.r - (y - arc.c[1]).powi(2)).max(0.0).sqrt());
        }
    }
    if inside { -d } else { d }
}

fn signs(f: impl Fn(f64, f64) -> f64, sec: &[[f64; 3]], what: &str) {
    let n = sec.len();
    let (lo, hi) = (0..2).fold(([f64::MAX; 2], [f64::MIN; 2]), |(mut lo, mut hi), k| {
        for p in sec {
            lo[k] = lo[k].min(p[k]);
            hi[k] = hi[k].max(p[k]);
        }
        (lo, hi)
    });
    let size = norm(sub(hi, lo));
    let allow = 100.0 * 1e-9 * size;
    let probe = |x: f64, y: f64| {
        let (v, d) = (f(x, y), exact(sec, x, y));
        assert!((v < 0.0) == (d < 0.0) && v != 0.0 || (d.abs() <= allow && v.abs() <= allow), "{what}: sign at ({x}, {y}): {v} against {d}");
        assert!(v.abs() <= d.abs() * (1.0 + 1e-9) + allow, "{what}: over the distance at ({x}, {y}): {v} against {d}");
    };
    for i in 0..n {
        let (a, q, b) = edge(sec, i);
        for k in 1..24 {
            let u = k as f64 / 24.0;
            let (at, nrm) = if b == 0.0 {
                (add(a, mul(sub(q, a), u)), right(a, q))
            } else {
                let arc = arc_of(a, q, b);
                let ua = sub(a, arc.c);
                let t = ua[1].atan2(ua[0]) + 4.0 * b.atan() * u;
                let dir = [t.cos(), t.sin()];
                (add(arc.c, mul(dir, arc.r)), dir)
            };
            for e in [1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 1e-1, 1.0] {
                for side in [-1.0, 1.0] {
                    let p = add(at, mul(nrm, side * e * size));
                    probe(p[0], p[1]);
                }
            }
        }
    }
    for i in 0..=40 {
        for j in 0..=40 {
            probe(lo[0] - 0.1 * size + (hi[0] - lo[0] + 0.2 * size) * i as f64 / 40.0, lo[1] - 0.1 * size + (hi[1] - lo[1] + 0.2 * size) * j as f64 / 40.0);
        }
    }
}

struct Rng(u64);
impl Rng {
    fn f(&mut self) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }
    fn range(&mut self, a: f64, b: f64) -> f64 {
        a + (b - a) * self.f()
    }
}

fn star(rng: &mut Rng, n: usize, r0: f64, r1: f64, bulge: f64, cw: bool) -> Vec<[f64; 3]> {
    let mut v: Vec<[f64; 3]> = (0..n)
        .map(|i| {
            let a = std::f64::consts::TAU * (i as f64 + rng.range(-0.2, 0.2)) / n as f64;
            let r = rng.range(r0, r1);
            let b = if rng.f() < 0.4 { rng.range(-bulge, bulge) } else { 0.0 };
            [r * a.cos(), r * a.sin(), b]
        })
        .collect();
    if cw {
        let m = v.len();
        v = (0..m).map(|k| [v[m - 1 - k][0], v[m - 1 - k][1], -v[(2 * m - 2 - k) % m][2]]).collect();
    }
    v
}

fn simple(pts: &[[f64; 3]]) -> bool {
    let n = pts.len();
    let mut poly: Vec<P> = Vec::new();
    for i in 0..n {
        let (a, q, b) = edge(pts, i);
        for s in 0..40 {
            let u = s as f64 / 40.0;
            poly.push(if b == 0.0 {
                add(a, mul(sub(q, a), u))
            } else {
                let arc = arc_of(a, q, b);
                let a0 = (a[1] - arc.c[1]).atan2(a[0] - arc.c[0]);
                add(arc.c, mul([(a0 + 4.0 * b.atan() * u).cos(), (a0 + 4.0 * b.atan() * u).sin()], arc.r))
            });
        }
    }
    let m = poly.len();
    let lp = Loop { pts: poly, bs: vec![0.0; m], eps: 1e-9, defs: vec![Def::Half; m], ids: (0..m as u32).collect(), next: m as u32 };
    lp.crossing().is_none()
}

fn check(pts: &[[f64; 3]], rng: &mut Rng, what: &str) {
    let t = polygon(pts).unwrap_or_else(|e| panic!("{what}: {e}: {pts:?}"));
    let (lo, hi) = (0..2).fold(([f64::MAX; 2], [f64::MIN; 2]), |(mut lo, mut hi), k| {
        for p in pts {
            lo[k] = lo[k].min(p[k] - 8.0);
            hi[k] = hi[k].max(p[k] + 8.0);
        }
        (lo, hi)
    });
    for _ in 0..200 {
        let (x, y) = (rng.range(lo[0], hi[0]), rng.range(lo[1], hi[1]));
        let (f, d) = (ev(&t, x, y), exact(pts, x, y));
        if d.abs() > 1e-4 {
            assert_eq!(f < 0.0, d < 0.0, "{what}: sign at ({x}, {y}): {f} against {d}: {pts:?}");
        }
        assert!(f.abs() <= d.abs() + 1e-4, "{what}: over the distance at ({x}, {y}): {f} against {d}: {pts:?}");
    }
    fn leaves(t: &T, out: &mut Vec<T>) {
        match t {
            T::Lin(..) | T::Disc(..) => out.push(t.clone()),
            T::Max(v) | T::Min(v) => v.iter().for_each(|t| leaves(t, out)),
            T::Neg(a) => leaves(a, out),
        }
    }
    let mut ls = Vec::new();
    leaves(&t, &mut ls);
    let span = norm(sub(hi, lo));
    for l in &ls {
        for k in 0..8 {
            let s = rng.f();
            let [x, y] = match *l {
                T::Lin(a, b, c, _) => add(mul([a, b], -c), mul([-b, a], (s - 0.5) * 2.0 * span)),
                T::Disc(cx, cy, r, _) => add([cx, cy], mul([(s * std::f64::consts::TAU).cos(), (s * std::f64::consts::TAU).sin()], r)),
                _ => unreachable!(),
            };
            if !(lo[0]..hi[0]).contains(&x) || !(lo[1]..hi[1]).contains(&y) {
                continue;
            }
            let (f, d) = (ev(&t, x, y), exact(pts, x, y));
            if d.abs() > 1e-3 {
                assert!(f.abs() > 1e-9 && (f < 0.0) == (d < 0.0), "{what}: on a term's zero ({k}) at ({x}, {y}): {f} against {d}: {pts:?}");
            }
        }
    }
}

#[test]
fn collinear_arc_chords_keep_their_bumps() {
    let b = QUARTER;
    let pts = [
        [-22.75, -13.75, b],
        [-20.25, -16.25, -b],
        [-16.25, -20.25, b],
        [-13.75, -22.75, 0.0],
        [13.75, -22.75, b],
        [16.25, -20.25, -b],
        [20.25, -16.25, b],
        [22.75, -13.75, 0.0],
        [22.75, 13.75, b],
        [20.25, 16.25, -b],
        [16.25, 20.25, b],
        [13.75, 22.75, 0.0],
        [-13.75, 22.75, b],
        [-16.25, 20.25, -b],
        [-20.25, 16.25, b],
        [-22.75, 13.75, 0.0],
    ];
    let t = polygon(&pts).unwrap();
    let v = ev(&t, -22.017766952966, -15.517766952966);
    assert!(v.abs() <= 100.0 * allowance(&pts), "on the convex r2.5 arc: {v}");
    let v = ev(&t, -21.95, -15.45);
    assert!(v < 0.0, "inside the convex r2.5 arc: {v}");
    signs(|x, y| ev(&t, x, y), &pts, "collinear tangent arcs");
    for bs in [[-0.2, -0.2], [0.2, 0.2], [0.2, 0.0], [0.0, 0.2], [0.2, -0.2]] {
        let pts = [[0.0, 0.0, bs[0]], [4.0, 0.0, bs[1]], [8.0, 0.0, 0.0], [8.0, 6.0, 0.0], [0.0, 6.0, 0.0]];
        let t = polygon(&pts).unwrap();
        signs(|x, y| ev(&t, x, y), &pts, &format!("collinear chords {bs:?}"));
    }
}

#[test]
fn a_circular_wave_strip_keeps_its_trough() {
    let pts = [
        [-9.525, 6.2055375, -0.160222927551],
        [-7.14375, 5.422370833, 0.328888888889],
        [-2.38125, 5.422370833, -0.328888888889],
        [2.38125, 5.422370833, 0.328888888889],
        [7.14375, 5.422370833, -0.160222927551],
        [9.525, 6.2055375, 0.0],
        [9.525, 6.5357375, 0.160222927551],
        [6.947752424, 5.688109408, -0.328888888889],
        [2.577247576, 5.688109408, 0.328888888889],
        [-2.577247576, 5.688109408, -0.328888888889],
        [-6.947752424, 5.688109408, 0.160222927551],
        [-9.525, 6.5357375, 0.0],
    ];
    let t = polygon(&pts).unwrap();
    let v = ev(&t, -4.7625, 4.8);
    assert!(v < 0.0, "inside the wave strip's trough: {v}");
    signs(|x, y| ev(&t, x, y), &pts, "wave strip");
}

#[test]
fn random_tangent_arc_and_line_strips_have_the_winding_sign() {
    let mut rng = Rng(0xa703_6824_771e_903d);
    for case in 0..32 {
        let angle = rng.range(0.15, 0.7);
        let thickness = rng.range(0.1, 0.6);
        let count = 2 + (rng.f() * 5.0) as usize;
        let (mut p, mut heading) = ([0.0, 0.0], 0.0f64);
        let (mut lower, mut upper) = (Vec::new(), Vec::new());
        let mut edge = |turn: f64, size: f64| {
            let b = (turn / 4.0).tan();
            lower.push([p[0], p[1], b]);
            upper.push([p[0] - thickness * heading.sin(), p[1] + thickness * heading.cos(), b]);
            if turn == 0.0 {
                p = add(p, mul([heading.cos(), heading.sin()], size));
            } else {
                let c = add(p, mul([-heading.sin(), heading.cos()], size * turn.signum()));
                heading += turn;
                p = sub(c, mul([-heading.sin(), heading.cos()], size * turn.signum()));
            }
        };
        edge(0.0, rng.range(0.5, 3.0));
        edge(-angle, rng.range(2.0, 8.0));
        for k in 0..count {
            if case % 3 == 0 {
                edge(0.0, rng.range(0.2, 2.0));
            }
            edge(if k % 2 == 0 { 2.0 * angle } else { -2.0 * angle }, rng.range(2.0, 8.0));
        }
        edge(if count.is_multiple_of(2) { angle } else { -angle }, rng.range(2.0, 8.0));
        edge(0.0, rng.range(0.5, 3.0));
        edge(0.0, 0.0);
        let mut pts = lower;
        for k in (0..upper.len()).rev() {
            pts.push([upper[k][0], upper[k][1], if k == 0 { 0.0 } else { -upper[k - 1][2] }]);
        }
        if case % 2 == 0 {
            let n = pts.len();
            pts = (0..n).map(|k| [pts[n - 1 - k][0], pts[n - 1 - k][1], -pts[(2 * n - 2 - k) % n][2]]).collect();
        }
        let a = rng.range(0.0, std::f64::consts::TAU);
        let shift = [rng.range(-10.0, 10.0), rng.range(-10.0, 10.0)];
        for p in &mut pts {
            let q = add([a.cos() * p[0] - a.sin() * p[1], a.sin() * p[0] + a.cos() * p[1]], shift);
            (p[0], p[1]) = (q[0], q[1]);
        }
        let t = polygon(&pts).unwrap_or_else(|e| panic!("tangent strip {case}: {e}: {pts:?}"));
        signs(|x, y| ev(&t, x, y), &pts, &format!("tangent strip {case}"));
    }
}

#[test]
fn polygons_and_arcs() {
    let mut rng = Rng(0x9e37_79b9_7f4a_7c15);
    let q = (std::f64::consts::PI / 8.0).tan();
    let rr = [[4.0, -6.0, q], [6.0, -4.0, 0.0], [6.0, 4.0, q], [4.0, 6.0, 0.0], [-4.0, 6.0, q], [-6.0, 4.0, 0.0], [-6.0, -4.0, q], [-4.0, -6.0, 0.0]];
    let slot = [[-8.0, -2.0, 0.0], [8.0, -2.0, 1.0], [8.0, 2.0, 0.0], [-8.0, 2.0, 1.0]];
    for (p, name) in [(&rr[..], "rounded rectangle"), (&slot[..], "slot")] {
        check(p, &mut rng, name);
    }
    let mut tried = 0;
    while tried < 150 {
        let n = 3 + (rng.f() * 24.0) as usize;
        let cw = rng.f() < 0.5;
        let (r0, bulge) = if tried % 3 == 0 { (10.0, 0.0) } else { (rng.range(3.0, 9.0), rng.range(0.0, 0.4)) };
        let pts = star(&mut rng, n, r0, 12.0, bulge, cw);
        if !simple(&pts) {
            continue;
        }
        tried += 1;
        check(&pts, &mut rng, "star");
    }
}

const LOBES: [[f64; 3]; 24] = [
    [160.076496, 320.509146, -0.071943],
    [163.615709, 322.552512, 0.219551],
    [164.786824, 323.788159, -0.717273],
    [173.033176, 323.788159, 0.219551],
    [174.204291, 322.552512, -0.071943],
    [177.743504, 320.509146, 0.219551],
    [179.399163, 320.112755, -0.717273],
    [183.522339, 312.971204, 0.219551],
    [183.037794, 311.339165, -0.071943],
    [183.037794, 307.252435, 0.219551],
    [183.522339, 305.620396, -0.717273],
    [179.399163, 298.478845, 0.219551],
    [177.743504, 298.082454, -0.071943],
    [174.204291, 296.039088, 0.219551],
    [173.033176, 294.803441, -0.717273],
    [164.786824, 294.803441, 0.219551],
    [163.615709, 296.039088, -0.071943],
    [160.076496, 298.082454, 0.219551],
    [158.420837, 298.478845, -0.717273],
    [154.297661, 305.620396, 0.219551],
    [154.782206, 307.252435, -0.071943],
    [154.782206, 311.339165, 0.219551],
    [154.297661, 312.971204, -0.717273],
    [158.420837, 320.112755, 0.219551],
];

const EARS: [[f64; 3]; 16] = [
    [91.2812, 35.3019, -0.12284188688065735],
    [91.8392, 37.5387, 0.7401667088289183],
    [87.545, 41.833, -0.12284275700161461],
    [85.3082, 41.275, 0.0],
    [-85.3082, 41.275, -0.12284188688065707],
    [-87.545, 41.833, 0.7400962681121066],
    [-91.8392, 37.5387, -0.12284275700161412],
    [-91.2812, 35.3019, 0.0],
    [-91.2812, -35.3019, -0.12284188688065735],
    [-91.8392, -37.5387, 0.7401667088289183],
    [-87.545, -41.833, -0.12284275700161461],
    [-85.3082, -41.275, 0.0],
    [85.3082, -41.275, -0.12284188688065707],
    [87.545, -41.833, 0.7400962681121066],
    [91.8392, -37.5387, -0.12284275700161412],
    [91.2812, -35.3019, 0.0],
];
const BENDS: [[f64; 3]; 24] = [
    [-14.4432, 15.49135, -0.131652],
    [-15.08125, 17.8726, -0.339454],
    [-11.55138, 22.47282, -0.339454],
    [-6.1943, 20.25385, 0.0],
    [-5.49926, 19.05, 0.267949],
    [0.0, 15.875, -0.267949],
    [13.74815, 7.9375, 0.267949],
    [19.24741, 4.7625, 0.0],
    [20.6375, 4.7625, -0.414214],
    [25.4, 0.0, -0.414214],
    [20.6375, -4.7625, 0.0],
    [19.24741, -4.7625, 0.267949],
    [13.74815, -7.9375, -0.267949],
    [0.0, -15.875, 0.267949],
    [-5.49926, -19.05, 0.0],
    [-6.1943, -20.25385, -0.339454],
    [-11.55138, -22.47282, -0.339454],
    [-15.08125, -17.8726, -0.131652],
    [-14.4432, -15.49135, 0.0],
    [-13.74815, -14.2875, 0.267949],
    [-13.74815, -7.9375, -0.131652],
    [-15.875, 0.0, -0.131652],
    [-13.74815, 7.9375, 0.267949],
    [-13.74815, 14.2875, 0.0],
];

fn rounded_stars(rng: &mut Rng, count: usize) -> Vec<Vec<[f64; 3]>> {
    let mut out = Vec::new();
    while out.len() < count {
        let n = 3 + (rng.f() * 12.0) as usize;
        let cw = rng.f() < 0.5;
        let pts: Vec<[f64; 4]> = star(rng, n, 5.0, 12.0, 0.3, cw).iter().map(|p| [p[0], p[1], p[2], rng.range(0.3, 1.5)]).collect();
        let Ok(sec) = walls::Walls::new(&pts, &vec![0.0; n]).and_then(|w| w.solve(0.0)) else { continue };
        if simple(&sec.0) {
            out.push(sec.0);
        }
    }
    out
}

#[test]
fn tangent_arcs_leave_no_crease() {
    let mut rng = Rng(7);
    let t = polygon(&LOBES).unwrap();
    for (x, y) in [(154.7818, 306.9589), (153.7563, 304.1839)] {
        let (f, d) = (ev(&t, x, y), exact(&LOBES, x, y));
        assert!(f.abs() > 1e-4 && (f < 0.0) == (d < 0.0), "0409 at ({x}, {y}): {f} against {d}");
    }
    check(&LOBES, &mut rng, "0409's outer loop");
    let (t, _, tr) = build(&LOBES, allowance(&LOBES)).unwrap();
    fn terms(t: &T) -> usize {
        match t {
            T::Lin(..) | T::Disc(..) => 1,
            T::Max(v) | T::Min(v) => v.iter().map(terms).sum(),
            T::Neg(a) => terms(a),
        }
    }
    let pieces = tr.pieces;
    assert!(pieces <= 7 && terms(&t) <= 114, "0409's outer loop: {pieces} pieces, {} terms", terms(&t));
    check(&EARS, &mut rng, "ears");
    check(&BENDS, &mut rng, "S bends");
    for sec in rounded_stars(&mut rng, 40) {
        check(&sec, &mut rng, "rounded star");
    }
}

static CORE: crate::Registry = crate::Registry::new(&[]);

fn load(src: &str) -> R<Doc> {
    Doc::load_str_in(&CORE, src, "test", std::path::Path::new("."), &[])
}

fn def_f(d: &Doc) -> NodeId {
    let Value::Field(f, _) = d.def("f").unwrap().clone() else { panic!() };
    f
}

fn tape_of(src: &str) -> crate::tape::Tape {
    let d = load(src).unwrap_or_else(|e| panic!("{e:?}"));
    crate::tape::Tape::new(&d.g, def_f(&d))
}

fn field(src: &str) -> impl Fn([f64; 3]) -> f64 + use<> {
    let t = tape_of(&format!("(def f {src})"));
    move |p| crate::eval::eval_point(&t, &at_rest(), p)
}

fn ink_points(pts: &[[f64; 4]]) -> String {
    let v: Vec<String> = pts.iter().map(|p| format!("(vec {} {} {} {})", p[0], p[1], p[2], p[3])).collect();
    format!("(vec {})", v.join(" "))
}

fn drafted_src(pts: &[[f64; 4]], drafts: &[f64], z0: f64, z1: f64) -> String {
    let ds: Vec<String> = drafts.iter().map(|d| d.to_string()).collect();
    format!("(polygon {} (vec {}) {z0} {z1})", ink_points(pts), ds.join(" "))
}

fn drafted_walls(pts: &[[f64; 4]], drafts: &[f64]) -> walls::Walls {
    walls::Walls::new(pts, &drafts.iter().map(|d| d.to_radians().tan()).collect::<Vec<_>>()).unwrap()
}

fn section(pts: &[[f64; 4]]) -> Vec<[f64; 3]> {
    walls::Walls::new(pts, &vec![0.0; pts.len()]).unwrap().solve(0.0).unwrap().0
}

fn profiles() -> Vec<(&'static str, Vec<[f64; 4]>, Vec<f64>)> {
    let (ri, ro, hs, ang, r) = (11.0f64, 20.0f64, 2.4f64, std::f64::consts::PI / 5.0, 1.5);
    let (n, v) = ([-ang.cos(), ang.sin()], [ang.sin(), ang.cos()]);
    let on = |rad: f64| add(mul(n, hs), mul(v, (rad * rad - hs * hs).sqrt()));
    let (a, b) = (on(ri), on(ro));
    let half = |p: P| (p[0].atan2(p[1]) / 2.0).tan();
    let w = vec![[a[0], a[1], 0.0, r], [b[0], b[1], half(b), r], [-b[0], b[1], 0.0, r], [-a[0], a[1], -half(a), r]];
    let k = w.len();
    let cw: Vec<[f64; 4]> = (0..k).map(|i| [w[k - 1 - i][0], w[k - 1 - i][1], -w[(2 * k - 2 - i) % k][2], w[k - 1 - i][3]]).collect();
    let l = vec![[0.0, 0.0, 0.0, 1.0], [12.0, 0.0, 0.0, 1.0], [12.0, 4.0, 0.0, 0.0], [4.0, 4.0, 0.0, 1.0], [4.0, 10.0, 0.0, 0.0], [0.0, 10.0, 0.0, 1.0]];
    let mouth = vec![[0.0, 0.0, 0.0, 1.0], [12.0, 0.0, 0.0, 1.0], [12.0, 4.0, 0.0, 1.5], [4.0, 4.0, 0.0, 1.0], [4.0, 10.0, 0.0, 1.0], [0.0, 10.0, 0.0, 1.0]];
    let bump = vec![
        [7.3323, 0.0, 0.0, 0.0],
        [3.6662, 6.35, 0.0, 0.0],
        [2.4539, 6.35, -0.19272798, 0.0],
        [1.2269, 6.8411, 0.40032568, 0.0],
        [-1.2269, 6.8411, -0.19272798, 0.0],
        [-2.4539, 6.35, 0.0, 0.0],
        [-3.6662, 6.35, 0.0, 0.0],
        [-7.3323, 0.0, 0.0, 0.0],
        [-3.6662, -6.35, 0.0, 0.0],
        [3.6662, -6.35, 0.0, 0.0],
    ];
    let varied = |len: usize| (0..len).map(|i| [3.0, -2.0, 1.0, 4.0, 2.0, -1.0][i % 6]).collect();
    let alike = vec![2.0; bump.len()];
    vec![
        ("window", varied(w.len()), w),
        ("window, clockwise", varied(cw.len()), cw),
        ("L", varied(l.len()), l),
        ("L rounded at its mouth", varied(mouth.len()), mouth),
        ("bump", alike, bump),
    ]
    .into_iter()
    .map(|(n, d, p)| (n, p, d))
    .collect()
}

#[test]
fn rounded_corners_are_tangent_arcs() {
    let q = (std::f64::consts::PI / 8.0).tan();
    let w = walls::Walls::new(&[[-6.0, -6.0, 0.0, 2.0], [6.0, -6.0, 0.0, 2.0], [6.0, 6.0, 0.0, 2.0], [-6.0, 6.0, 0.0, 2.0]], &[0.0; 4]).unwrap();
    let (got, _) = w.solve(0.0).unwrap();
    let want = [[-4.0, -6.0, 0.0], [4.0, -6.0, q], [6.0, -4.0, 0.0], [6.0, 4.0, q], [4.0, 6.0, 0.0], [-4.0, 6.0, q], [-6.0, 4.0, 0.0], [-6.0, -4.0, q]];
    for k in 0..8 {
        let g = got[(k + 1) % 8];
        assert!((0..3).all(|i| (g[i] - want[k][i]).abs() < 1e-12), "{got:?}");
    }
    let mut rng = Rng(5);
    for (name, p, _) in profiles() {
        check(&section(&p), &mut rng, name);
    }
}

#[test]
fn drafted_profiles_lean_their_walls_and_keep_their_rounds() {
    let mut rng = Rng(11);
    for (name, p, drafts) in profiles() {
        let (z0, z1) = (-6.0, 8.0);
        let f = field(&drafted_src(&p, &drafts, z0, z1));
        let w = drafted_walls(&p, &drafts);
        for k in 0..40 {
            let z = match k {
                0 => z0,
                1 => z1,
                2 => z1 + 3.0,
                _ => rng.range(z0, z1),
            };
            let (sec, _) = w.solve(z.clamp(z0, z1)).unwrap();
            let tol = 1e-7;
            for _ in 0..60 {
                let (x, y) = (rng.range(-24.0, 24.0), rng.range(-4.0, 26.0));
                let (v, d) = (f([x, y, z]), exact(&sec, x, y));
                if d.abs() > tol + 1e-4 {
                    assert_eq!(v < 0.0, d < 0.0, "{name}: sign at ({x}, {y}, {z}): {v} against {d}");
                }
                assert!(v.abs() <= d.abs() + tol + 1e-4, "{name}: over the distance at ({x}, {y}, {z}): {v} against {d}");
            }
        }
        for _ in 0..4000 {
            let p: [f64; 3] = [rng.range(-80.0, 80.0), rng.range(-80.0, 80.0), rng.range(-40.0, 40.0)];
            let s = rng.range(1e-3, 30.0);
            let q = [p[0] + rng.range(-s, s), p[1] + rng.range(-s, s), p[2] + rng.range(-s, s)];
            let gap = ((p[0] - q[0]).powi(2) + (p[1] - q[1]).powi(2) + (p[2] - q[2]).powi(2)).sqrt();
            assert!((f(p) - f(q)).abs() <= gap * (1.0 + 1e-9) + 1e-12, "{name}: not 1-Lipschitz from {p:?} to {q:?}");
        }
    }
}

#[test]
fn a_drafted_circle_leans_out_either_way_round() {
    for b in [1.0, -1.0] {
        let f = field(&format!("(polygon (vec (vec -4 0 {b}) (vec 4 0 {b})) 10 -5 5)"));
        for z in [-5.0, 0.0, 5.0] {
            let r = 4.0 + z * 10f64.to_radians().tan();
            assert!(f([r - 1e-3, 0.0, z]) < 0.0 && f([r + 1e-3, 0.0, z]) > 0.0, "bulge {b} at z = {z}");
        }
    }
}

#[test]
fn a_file_loaded_again_solves_its_polygons_once_to_the_node() {
    let src = "(param w 10)
(def drafted (polygon (vec (vec -5 -2) (vec 5 -2 0 1) (vec 5 2) (vec -5 2 0.3)) (vec 4 2 4 2) 0 w))
(def again (polygon (vec (vec -5 -2) (vec 5 -2 0 1) (vec 5 2) (vec -5 2 0.3)) (vec 4 2 4 2) 0 w))
(def rounded (polygon (vec (vec 0 0) (vec 3 0 0 0.5) (vec 3 2) (vec 0 2))))
(body plate (shape (max (min drafted again rounded) (- z w))))
(assembly (lift (height 0)) (instance p plate (at) (slide z height)))
(assembly root (instance a (lift 2)) (instance b (lift 3)))
";
    let d = load(src).unwrap_or_else(|e| panic!("{e:?}"));
    let r = d.reloader().expect("loaded from a source");
    let memo = &r.origin.polygons;
    let solved = |m: &Solved| (m.flat.lock().unwrap().len(), m.drafted.lock().unwrap().len());
    let first: Vec<_> = memo.drafted.lock().unwrap().values().cloned().collect();
    assert_eq!(first.len(), 1);
    let before = solved(memo);
    let c = r.with_coordinates("root").unwrap_or_else(|e| panic!("{e:?}"));
    assert_eq!(c.coords.iter().map(|c| c.name.as_str()).collect::<Vec<_>>(), ["a.height", "b.height"]);
    assert_eq!(solved(memo), before, "loaded again, no polygon is solved again");
    assert!(std::sync::Arc::ptr_eq(&first[0], memo.drafted.lock().unwrap().values().next().unwrap()));
    let fresh = Reload { origin: Origin { polygons: Default::default(), ..r.origin.clone() }, ..r.clone() };
    let f = fresh.with_coordinates("root").unwrap_or_else(|e| panic!("{e:?}"));
    assert_eq!(solved(&fresh.origin.polygons), before);
    assert_eq!(format!("{:?}", c.g.nodes), format!("{:?}", f.g.nodes));
    assert_eq!(c.params.iter().map(|p| &p.name).collect::<Vec<_>>(), f.params.iter().map(|p| &p.name).collect::<Vec<_>>());
    assert_eq!(format!("{:?}", c.coords), format!("{:?}", f.coords));
}

#[test]
fn drafts_that_change_a_profile_are_refused() {
    let err = |src: &str| refused(src).expect("refused");
    let e = err("(polygon (vec (vec 0 0) (vec 10 0) (vec 10 1) (vec 0 1)) (vec -10 0 -10 0) 0 10)");
    assert!(e.contains("walls cross, at z = 2.83"), "{e}");
    let e = err("(polygon (vec (vec -5 -2) (vec 5 -2 1) (vec 5 2) (vec -5 2 1)) (vec 0 -2 0 -2) 0 5)");
    assert!(e.contains("no longer meet"), "{e}");
    let e = err("(polygon (vec (vec -5 -2) (vec 5 -2 1 1) (vec 5 2) (vec -5 2 1)))");
    assert!(e.contains("smooth"), "{e}");
    let e = err("(polygon (vec (vec 13.752523 -6.746875 0.004319) (vec 14.516837 -6.502706) (vec 14.516837 -6.746875)) (vec 0 34.051877 0) -1.130933 1.130933)");
    assert!(e.contains("walls cross, at z = -1.130933") && e.contains("it holds from z = -1.13093"), "{e}");
}

#[test]
fn a_curves_derivative_holds_its_value() {
    use curve::{Ex, kx, xdiv, xlin};
    use ink_core::interval::I;
    let d = Ex::d(&xdiv(&xlin(0.0, 1.0), &kx(3.0))).at(I::point(0.5));
    let third = 1.0 / 3.0;
    assert!(d.lo <= third && d.hi > third, "{d:?}");
}

fn slab() -> (Vec<[f64; 4]>, Vec<f64>, f64, f64) {
    let p: Vec<[f64; 4]> = vec![
        [-15.5315, 17.0928, 0.0, 0.0],
        [-18.0788, 21.5048, 0.475177, 0.0],
        [-19.2932, 21.7014, 0.161624, 0.0],
        [-28.4406, 5.8577, 0.475177, 0.0],
        [-27.6631, 4.90429, 0.0, 0.0],
        [-22.5685, 4.90429, 0.0, 0.0],
        [-19.737, 0.0, 0.0, 0.0],
        [-22.5685, -4.90429, 0.0, 0.0],
        [-27.6631, -4.90429, 0.475177, 0.0],
        [-28.4406, -5.8577, 0.161624, 0.0],
        [-19.2932, -21.7014, 0.475177, 0.0],
        [-18.0788, -21.5048, 0.0, 0.0],
        [-15.5315, -17.0928, 0.0, 0.0],
        [-9.86851, -17.0928, 0.0, 0.0],
        [-7.03702, -21.997, 0.0, 0.0],
        [-9.58429, -26.409, 0.475177, 0.0],
        [-9.14736, -27.5591, 0.0802909, 0.0],
        [-0.0, -29.0375, 0.0802909, 0.0],
        [9.14736, -27.5591, 0.475177, 0.0],
        [9.58429, -26.409, 0.0, 0.0],
        [7.03702, -21.997, 0.0, 0.0],
        [9.86851, -17.0928, 0.0, 0.0],
        [15.5315, -17.0928, 0.0, 0.0],
        [18.0788, -21.5048, 0.475177, 0.0],
        [19.2932, -21.7014, 0.161624, 0.0],
        [28.4406, -5.8577, 0.475177, 0.0],
        [27.6631, -4.90429, 0.0, 0.0],
        [22.5685, -4.90429, 0.0, 0.0],
        [19.737, -0.0, 0.0, 0.0],
        [22.5685, 4.90429, 0.0, 0.0],
        [27.6631, 4.90429, 0.475177, 0.0],
        [28.4406, 5.8577, 0.161624, 0.0],
        [19.2932, 21.7014, 0.475177, 0.0],
        [18.0788, 21.5048, 0.0, 0.0],
        [15.5315, 17.0928, 0.0, 0.0],
        [9.86851, 17.0928, 0.0, 0.0],
        [7.03702, 21.997, 0.0, 0.0],
        [9.58429, 26.409, 0.475177, 0.0],
        [9.14736, 27.5591, 0.0802909, 0.0],
        [0.0, 29.0375, 0.0802909, 0.0],
        [-9.14736, 27.5591, 0.475177, 0.0],
        [-9.58429, 26.409, 0.0, 0.0],
        [-7.03702, 21.997, 0.0, 0.0],
        [-9.86851, 17.0928, 0.0, 0.0],
    ];
    let drafts = [2, 2, 2, 2, 2, 1, 1, 2, 2, 2, 2, 2, 1, 1, 2, 2, 2, 2, 2, 2, 1, 1, 2, 2, 2, 2, 2, 1, 1, 2, 2, 2, 2, 2, 1, 1, 2, 2, 2, 2, 2, 2, 1, 1].map(f64::from);
    (p, drafts.to_vec(), -0.746125, 0.841375)
}

#[test]
fn the_sign_is_the_sections_densely() {
    let (_, w, _) = profiles().remove(0);
    let f = field(&format!("(polygon {} (vec 7.5 -5 2.5 10) -6 8)", ink_points(&w)));
    let v = f([3.383960840828903, 10.281094040663824, 1.0]);
    assert!(v < 0.0, "the window 1e-6 inside: {v}");
    let f = field("(polygon (vec (vec -1 -1 1) (vec 1 -1) (vec 1.001 -0.98) (vec 1.001 3) (vec -1 3)) 10 0 1)");
    let v = f([0.0, 0.0, 0.5]);
    assert!(v < -0.1, "the near-tangent profile: {v}");
    let mut rng = Rng(13);
    let mut flat: Vec<(String, Vec<[f64; 3]>)> = vec![("0409's outer loop".into(), LOBES.to_vec()), ("ears".into(), EARS.to_vec()), ("S bends".into(), BENDS.to_vec())];
    flat.extend(rounded_stars(&mut rng, 40).into_iter().map(|s| ("rounded star".into(), s)));
    for (name, p, _) in profiles() {
        flat.push((name.into(), section(&p)));
    }
    use rayon::prelude::*;
    flat.par_iter().for_each(|(name, sec)| {
        let t = polygon(sec).unwrap_or_else(|e| panic!("{name}: {e}"));
        signs(|x, y| ev(&t, x, y), sec, name);
    });
}

#[test]
fn the_sign_of_a_drafted_profile_is_its_sections_at_every_height() {
    use rayon::prelude::*;
    let window = profiles().remove(0).1;
    let mut drafted: Vec<(String, Vec<[f64; 4]>, Vec<f64>, f64, f64)> = profiles().into_iter().map(|(n, p, d)| (n.to_string(), p, d, -6.0, 8.0)).collect();
    drafted.push(("window drafted 7.5, -5, 2.5, 10".into(), window, vec![7.5, -5.0, 2.5, 10.0], -6.0, 8.0));
    let (p, d, z0, z1) = slab();
    drafted.push(("omni slab".into(), p, d, z0, z1));
    let near = vec![[-1.0, -1.0, 1.0, 0.0], [1.0, -1.0, 0.0, 0.0], [1.001, -0.98, 0.0, 0.0], [1.001, 3.0, 0.0, 0.0], [-1.0, 3.0, 0.0, 0.0]];
    drafted.push(("a line meeting an arc wall nearly tangentially".into(), near, vec![10.0; 5], 0.0, 1.0));
    drafted.par_iter().for_each(|(name, p, drafts, z0, z1)| drafted_signs(p, drafts, *z0, *z1, 24, name).unwrap());
}

fn drafted_signs(p: &[[f64; 4]], drafts: &[f64], z0: f64, z1: f64, k: usize, name: &str) -> Result<(), String> {
    let src = drafted_src(p, drafts, z0, z1);
    if let Some(e) = refused(&src) {
        return Err(format!("{name}: {e}: {src}"));
    }
    let f = field(&src);
    let w = drafted_walls(p, drafts);
    use rayon::prelude::*;
    (0..=k).into_par_iter().for_each(|i| {
        let mut z = z0 + (z1 - z0) * i as f64 / k as f64;
        if w.solve(z).is_err() && (i == 0 || i == k) {
            z += (z1 - z0) * if i == 0 { 1e-6 } else { -1e-6 };
        }
        let sec = w.solve(z).unwrap().0;
        signs(|x, y| f([x, y, z]), &sec, &format!("{name} at z = {z}"));
    });
    Ok(())
}

const HUBS: [&[[f64; 3]]; 3] = [
    &[
        [0.0, 0.0, 0.0],
        [50.057767, -36.288534, 0.0],
        [61.056055, -9.736318, 0.0],
        [63.617511, -9.401372, 0.0],
        [71.567189, -12.694236, -0.020852],
        [71.864856, -12.832024, 0.507218],
        [72.047687, -12.740877, 0.087739],
        [72.0477, 12.740801, 0.506242],
        [71.864851, 12.832055, -0.020942],
        [71.567189, 12.694236, 0.0],
        [63.617511, 9.401372, 0.0],
        [61.056055, 9.736318, 0.0],
        [50.057767, 36.288534, 0.0],
        [51.632147, 38.3366, 0.0],
        [59.581825, 41.629464, -0.020852],
        [59.889738, 41.742516, 0.507218],
        [59.954568, 41.936247, 0.087739],
        [41.93631, 59.954524, 0.0],
    ],
    &[
        [-10.1487, 14.3474, 0.0],
        [-19.9321, 31.3669, 0.26694],
        [-21.2992, 32.163, -0.67498],
        [-24.5013, 40.2358, 0.0],
        [-24.5755, 40.3649, 0.43156],
        [-26.822, 40.9011, 0.07137],
        [-37.2391, 31.7108, 0.29185],
        [-37.4985, 30.0769, 0.29134],
        [-36.1675, 29.1004, -0.43797],
        [-29.0969, 19.9684, 0.31266],
        [-28.328, 18.3318, 0.0],
        [-14.3091, 10.2027, 0.36167],
        [-12.3078, 10.5431, -0.0395],
        [-10.4966, 12.3474, 0.36167],
    ],
    &[
        [-36.1872, 29.0904, -0.43913],
        [-29.1103, 19.9586, 0.31308],
        [-28.3419, 18.3197, 0.0],
        [-14.3053, 10.1803, 0.3619],
        [-12.3031, 10.5217, -0.03991],
        [-10.4753, 12.3427, 0.3619],
        [-10.1263, 14.3435, 0.0],
        [-19.9187, 31.3784, 0.26751],
        [-21.2891, 32.1746, -0.67647],
        [-24.4867, 40.2337, 0.0],
        [-24.5716, 40.3813, 0.43148],
        [-26.8177, 40.9178, 0.07155],
        [-37.2631, 31.7006, 0.29214],
        [-37.5211, 30.0652, 0.29163],
    ],
];

fn decimals(sec: &[[f64; 3]], q: f64) -> Vec<[f64; 3]> {
    sec.iter().map(|p| [(p[0] * q).round() / q, (p[1] * q).round() / q, (p[2] * q * 10.0).round() / q / 10.0]).collect()
}

#[test]
fn rounded_data_is_read_exactly() {
    let mut rng = Rng(21);
    for (k, sec) in HUBS.iter().enumerate() {
        let t = polygon(sec).unwrap_or_else(|e| panic!("hub {k}: {e}"));
        check(sec, &mut rng, "hub");
        signs(|x, y| ev(&t, x, y), sec, "hub");
    }
    let stars = rounded_stars(&mut rng, 150);
    for (k, sec) in stars.iter().enumerate() {
        let r = decimals(sec, [1e2, 1e4, 1e6][k % 3]);
        if !simple(&r) {
            continue;
        }
        let t = polygon(&r).unwrap_or_else(|e| panic!("rounded star: {e}: {r:?}"));
        check(&r, &mut rng, "rounded star");
        signs(|x, y| ev(&t, x, y), &r, "rounded star");
    }
    let repeated = [[0.0, 0.0, 0.0], [10.0, 0.0, 0.0], [10.0, 0.0, 0.4], [10.0, 10.0, 0.0], [0.0, 10.0, 0.0]];
    check(&repeated, &mut rng, "a repeated point");
}

#[test]
fn edges_in_an_arcs_segment_are_kept_out() {
    let mut rng = Rng(9);
    let q = (std::f64::consts::PI / 8.0).tan();
    let mut profiles = vec![vec![[20.0, 0.0, q], [0.0, 20.0, 0.0], [12.0, 12.0, 0.0]]];
    for g in [1.0, 1e-2, 1e-4] {
        let mut band = vec![[20.0, 0.0, q], [0.0, 20.0, 0.0]];
        band.extend((0..=8).map(|k| {
            let a = std::f64::consts::FRAC_PI_2 * (8 - k) as f64 / 8.0;
            [(20.0 - g) * a.cos(), (20.0 - g) * a.sin(), 0.0]
        }));
        profiles.push(band);
    }
    for p in &profiles {
        let t = polygon(p).unwrap_or_else(|e| panic!("{e}: {p:?}"));
        check(p, &mut rng, "arc closed in on");
        signs(|x, y| ev(&t, x, y), p, "arc closed in on");
    }
}

#[test]
fn drafts_that_change_a_construction_are_read_in_pieces() {
    let notch = vec![
        [10.0, -10.0, 0.0, 0.0],
        [10.0, -5.0, 0.0, 0.0],
        [6.45, -3.0, 0.0, 1.75],
        [6.45, 3.0, 0.0, 1.75],
        [10.0, 5.0, 0.0, 0.0],
        [10.0, 10.0, 0.0, 0.0],
        [-10.0, 10.0, 0.0, 0.0],
        [-10.0, -10.0, 0.0, 0.0],
    ];
    for (z0, z1) in [(0.0, 2.0), (1.0, 2.0)] {
        drafted_signs(&notch, &[-45.0; 8], z0, z1, 32, "notch").unwrap();
    }
    for (k, hub) in HUB_LOOPS.iter().enumerate() {
        drafted_signs(hub, &vec![2.0; hub.len()], -2.075, 2.075, 8, &format!("hub loop {k}")).unwrap();
    }
}

const HUB_LOOPS: [&[[f64; 4]]; 3] = [
    &[
        [-5.5098, 14.8959, -0.04722, 0.0],
        [-2.6173, 15.665, 0.36603, 0.0],
        [-1.2919, 17.2273, 0.0, 0.0],
        [-1.2912, 17.5968, 0.58805, 0.0],
        [-3.6305, 18.9039, -0.1393, 0.0],
        [-6.1631, 18.1843, 0.0, 0.0],
        [-6.249, 18.185, 0.58268, 0.0],
        [-7.6055, 15.888, 0.0, 0.0],
        [-7.4361, 15.5934, 0.36603, 0.0],
    ],
    &[
        [38.6014, 2.0965, -0.27734, 0.0],
        [42.545, 4.4662, -0.23715, 0.0],
        [46.1289, 2.6651, 0.35135, 0.0],
        [47.9561, 2.1228, 0.35211, 0.0],
        [48.9853, 3.7328, 0.0688, 0.0],
        [46.1347, 16.8844, 0.29739, 0.0],
        [44.811, 17.9178, 0.29688, 0.0],
        [43.3027, 17.1875, -0.25714, 0.0],
        [36.8451, 13.6313, -0.18169, 0.0],
        [31.8128, 15.5224, 0.32052, 0.0],
        [29.9765, 15.7041, 0.0, 0.0],
        [15.5934, 7.4361, 0.36603, 0.0],
        [14.8959, 5.5098, -0.04722, 0.0],
        [15.665, 2.6173, 0.36603, 0.0],
        [17.2273, 1.2919, 0.0, 0.0],
        [37.197, 1.2542, 0.27786, 0.0],
    ],
    &[
        [42.545, -4.4662, -0.27023, 0.0],
        [38.6583, -2.2, 0.26974, 0.0],
        [37.28, -1.3946, 0.0, 0.0],
        [28.4581, -1.378, 0.58268, 0.0],
        [27.1383, -3.6963, -0.42831, 0.0],
        [25.2671, -10.4137, 0.58805, 0.0],
        [25.2193, -13.0929, 0.0, 0.0],
        [29.8709, -15.7903, 0.32558, 0.0],
        [31.7297, -15.5962, -0.18545, 0.0],
        [36.8451, -13.6313, -0.25714, 0.0],
        [43.3027, -17.1874, 0.29688, 0.0],
        [44.811, -17.9178, 0.29739, 0.0],
        [46.1347, -16.8844, 0.0739, 0.0],
        [49.0509, -2.7389, 0.38244, 0.0],
        [47.7295, -1.0852, 0.24345, 0.0],
        [46.56, -1.9562, -0.28686, 0.0],
    ],
];

#[test]
fn rounded_data_is_drafted_exactly() {
    use rayon::prelude::*;
    let mut rng = Rng(23);
    let stars = rounded_stars(&mut rng, 60);
    let results: Vec<Result<(), String>> = stars
        .par_iter()
        .enumerate()
        .filter_map(|(k, sec)| {
            let r = decimals(sec, [1e2, 1e4, 1e6][k % 3]);
            if !simple(&r) {
                return None;
            }
            let p: Vec<[f64; 4]> = r.iter().map(|p| [p[0], p[1], p[2], 0.0]).collect();
            let a = [-7.0, -2.0, 2.0, 7.0][k % 4];
            let drafts: Vec<f64> = (0..p.len()).map(|i| if k % 5 == 0 { a * [1.0, 0.5, 1.5][i % 3] } else { a }).collect();
            let (z0, z1) = [(-3.0, 3.0), (0.0, 5.0), (-5.0, 1.0)][k % 3];
            let w = drafted_walls(&p, &drafts);
            if (0..=8).any(|i| w.solve(z0 + (z1 - z0) * i as f64 / 8.0).map_or(true, |s| !simple(&s.0))) {
                return None;
            }
            Some(drafted_signs(&p, &drafts, z0, z1, 4, &format!("star {k}")))
        })
        .collect();
    let tried = results.len();
    let refused: Vec<String> = results.into_iter().filter_map(Result::err).collect();
    assert!(tried >= 30 && refused.is_empty(), "{} of {tried} refused: {refused:#?}", refused.len());
}

#[test]
// -6.28 is a test coordinate, not tau.
#[allow(clippy::approx_constant)]
fn a_construction_built_alike_where_it_stops_is_built_again_farther_on() {
    let rounded: Vec<[f64; 4]> = [
        [10.02, -1.53, 0.456],
        [10.72, 0.51, 0.0],
        [7.85, 5.47, 0.124],
        [7.48, 5.86, 0.0],
        [3.3, 8.44, 0.021],
        [3.27, 8.46, 0.0],
        [-2.05, 11.18, 0.328],
        [-2.94, 11.03, 0.107],
        [-6.97, 4.62, 0.13],
        [-7.01, 4.14, 0.0],
        [-6.26, -0.28, 0.003],
        [-6.26, -0.28, 0.0],
        [-5.74, -3.11, 0.22],
        [-5.02, -4.13, 0.0],
        [-2.38, -5.65, 0.125],
        [-1.7, -5.85, -0.113],
        [2.16, -6.84, 0.419],
        [3.88, -6.28, 0.0],
        [5.35, -3.32, -0.215],
        [5.8, -2.95, 0.03],
    ]
    .map(|p| [p[0], p[1], p[2], 0.0])
    .to_vec();
    drafted_signs(&rounded, &vec![7.0; rounded.len()], -3.0, 3.0, 12, "rounded data").unwrap();
    let strip: Vec<[f64; 4]> = [
        [-22.225, 6.1, 0.0],
        [22.225, 6.1, 0.0],
        [22.225, 2.0193, 1.0],
        [22.225, -2.0193, 0.0],
        [22.225, -6.1, 0.0],
        [5.735063, -6.1, -0.190935],
        [5.519564, -5.55625, 0.0],
        [5.519564, -4.92125, 0.414214],
        [4.725814, -4.1275, 0.0],
        [-15.832306, -4.1275, -0.145114],
        [-16.264929, -3.999239, 0.082904],
        [-21.62422, -1.663528, -0.343985],
        [-22.225, -0.893591, 0.0],
    ]
    .map(|p| [p[0], p[1], p[2], 0.0])
    .to_vec();
    let drafts = [45.0, 0.0, 0.0, 0.0, 45.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0];
    drafted_signs(&strip, &drafts, -0.25, 0.25, 12, "nut strip").unwrap();
    let f = field(&drafted_src(&strip, &drafts, -0.25, 0.25));
    for z in [-3.0, 0.5, 5.5] {
        let v = f([-10.0, 0.0, z]);
        assert!(v <= -(z.abs() - 0.25).min(4.1275) + 1e-9, "the strip's body at z = {z}: {v}");
    }
    let (plate, chamfers, z0, z1) = mpm_plate();
    drafted_signs(&plate, &chamfers, z0, z1, 12, "MPM saddle mount").unwrap();
}

#[test]
fn a_drafted_profile_may_degenerate_at_its_ends() {
    let wedge = [[36.83, 319.0875, 0.0, 0.0], [36.83, 317.5, 0.0, 0.0], [38.4175, 317.5, 0.0, 0.0]];
    drafted_signs(&wedge, &[45.0, 0.0, 0.0], -1.5875, 1.5875, 8, "wedge").unwrap();
    let ridge = [[-393.133162, -92.10675, 0.0, 0.0], [-392.68415, -92.42425, 0.0, 0.0], [-392.68415, -47.27575, 0.0, 0.0], [-393.133162, -47.59325, 0.0, 0.0]];
    drafted_signs(&ridge, &[30.0, 45.0, 30.0, 45.0], -0.224506, 0.224506, 8, "ridge").unwrap();
    let needle =
        [[-27.609593, -16.002, 0.0, 0.0], [-27.609593, -21.139, 0.0, 0.0], [-23.947809, -24.800784, 0.0, 0.0], [-28.206038, -21.139, 0.0, 0.0], [-28.206038, -16.002, 0.0, 0.0]];
    drafted_signs(&needle, &[0.0, 0.0, 21.156354, 30.691133, 0.0], -1.004882, 1.004882, 8, "needle").unwrap();
    let tooth = [[-0.805667, 6.94052, -0.057587, 0.0], [0.805813, 6.940436, 0.0, 0.0], [1.979946, 6.26255, 0.154314, 0.0], [-1.979946, 6.26255, 0.0, 0.0]];
    drafted_signs(&tooth, &[-45.0, 0.0, 0.0, 0.0], -0.418794, 0.418794, 8, "spool tooth").unwrap();
}

fn mpm_plate() -> (Vec<[f64; 4]>, Vec<f64>, f64, f64) {
    let plate: Vec<[f64; 4]> = [
        [-11.46338, -51.554063, -0.198912],
        [-11.807997, -51.411317, 0.0],
        [-23.471317, -39.747997, -0.198912],
        [-23.614062, -39.40338, 0.0],
        [-23.614062, 39.403432, -0.198912],
        [-23.471317, 39.74805, 0.0],
        [-20.69805, 42.521317, -0.198912],
        [-20.353432, 42.664062, 0.0],
        [20.35338, 42.664062, -0.198912],
        [20.697997, 42.521317, 0.0],
        [23.662613, 39.556701, -0.009867],
        [23.675942, 39.542836, 0.0],
        [32.053351, 30.476652, -0.403232],
        [32.7025, 29.802599, 0.0],
        [32.7025, -11.088539, -0.279351],
        [32.340152, -11.686481, 0.0],
        [23.673373, -39.467099, -0.121339],
        [23.552742, -39.666572, 0.0],
        [11.807997, -51.411317, -0.198912],
        [11.46338, -51.554063, 0.0],
        [6.661305, -51.554062, -0.199387],
        [6.183469, -51.7525, 0.0],
        [-6.183469, -51.7525, -0.199387],
        [-6.661305, -51.554062, 0.0],
    ]
    .map(|p| [p[0], p[1], p[2], 0.0])
    .to_vec();
    let chamfers =
        [-45.0, -45.0, -45.0, -45.0, -45.0, -45.0, -45.0, -45.0, -45.0, -45.0, -45.0, -45.0, 0.0, 0.0, 0.0, -45.0, -45.0, -45.0, -45.0, -45.0, 0.0, 0.0, 0.0, -45.0].to_vec();
    (plate, chamfers, -0.198437, 0.198437)
}

fn wall_distance(w: &walls::Walls, z0: f64, z1: f64) -> impl Fn(f64, f64, f64) -> f64 {
    let zs: Vec<f64> = (0..=200).map(|i| z0 + (z1 - z0) * i as f64 / 200.0).collect();
    let secs: Vec<Vec<[f64; 3]>> = zs.iter().map(|&z| w.solve(z).unwrap().0).collect();
    move |x, y, z| {
        let at = |k: usize, dz: f64| exact(&secs[k], x, y).abs().hypot(dz);
        let along = (0..zs.len()).map(|k| at(k, z - zs[k])).fold(f64::MAX, f64::min);
        let beyond = if z < z0 {
            at(0, 0.0)
        } else if z > z1 {
            at(200, 0.0)
        } else {
            f64::MAX
        };
        along.min(beyond)
    }
}

#[test]
fn a_drafted_wall_reads_its_plane() {
    let f = field("(polygon (vec (vec -5 -5) (vec 5 -5) (vec 5 5) (vec -5 5)) -45 0 2)");
    for (p, want) in [([3.8, 0.0, 1.0], -0.2 * 0.5f64.sqrt()), ([3.5, 0.0, 1.0], -0.5 * 0.5f64.sqrt()), ([4.5, 4.5, 1.0], 0.5 * 0.5f64.sqrt())] {
        let v = f(p);
        assert!((v - want).abs() < 1e-9, "at {p:?}: {v}, the distance {want}");
    }
    let f = field("(polygon (vec (vec -5 -5) (vec 5 -5) (vec 5 5) (vec -5 5)) 1 0 10)");
    let a = 1f64.to_radians();
    let want = (5.8 - (5.0 + 5.0 * a.tan())) * a.cos();
    let v = f([5.8, 5.8, 5.0]);
    assert!((v - want).abs() < 1e-9, "past the corner: {v}, the nearer wall's plane {want}");
}

#[test]
fn a_drafted_field_reads_the_distance_to_its_walls() {
    let (p, d, z0, z1) = mpm_plate();
    let tape = tape_of(&format!("(def f {})", drafted_src(&p, &d, z0, z1)));
    assert!(tape.len() <= 4000, "{} instructions", tape.len());
    let w = drafted_walls(&p, &d);
    let dist = wall_distance(&w, z0, z1);
    let mut rng = Rng(5);
    for z in [0.0, 0.1, 0.15] {
        let (sec, _) = w.solve(z).unwrap();
        let mut pts = Vec::new();
        while pts.len() < 60 {
            let (x, y) = (rng.range(-24.0, 33.0), rng.range(-52.0, 43.0));
            let e = exact(&sec, x, y);
            if e.abs() < 0.3 && e.abs() > 0.005 {
                pts.push(([x, y, z], e.signum()));
            }
        }
        let gs = crate::eval::eval_grads(&tape, &at_rest(), &pts.iter().map(|p| p.0).collect::<Vec<_>>());
        let mut ratios: Vec<f64> = pts
            .iter()
            .zip(&gs)
            .map(|(&([x, y, z], side), g)| {
                let (v, t) = (g[0], dist(x, y, z));
                assert!(v * side >= 0.1 * t && v.abs() <= t * (1.0 + 1e-9) + 1e-9, "({x}, {y}, {z}): {v} against {t} from the walls");
                assert!(g[1].hypot(g[2]).hypot(g[3]) <= 1.0 + 1e-9, "({x}, {y}, {z}): slope {g:?}");
                v * side / t
            })
            .collect();
        ratios.sort_by(f64::total_cmp);
        assert!(ratios[30] >= 0.9, "at z = {z}: the median {} of the distance", ratios[30]);
    }
    let v = crate::eval::eval_point(&tape, &at_rest(), [0.0, -45.0, 0.0]);
    assert!(v < -0.15, "6.4 deep: {v}");
}

#[test]
fn a_drafted_field_s_slope_is_at_most_1_where_its_construction_changes() {
    let (p, d, z0, z1) = mpm_plate();
    let tape = tape_of(&format!("(def f {})", drafted_src(&p, &d, z0, z1)));
    let at = |z: f64| crate::eval::eval_interval(&tape, &at_rest(), [29.0, 23.0, z].map(ink_core::interval::I::point), None);
    let (a, b) = (at(-0.168249779095), at(-0.168249779091));
    let apart = (b.lo - a.hi).max(a.lo - b.hi).max(0.0);
    assert!(apart <= (-0.168249779091f64 - -0.168249779095f64), "{a:?} {b:?}");
}

#[test]
fn a_polygon_across_any_magnitudes_is_built() {
    let src = "(def f (polygon (vec (vec 0 0) (vec 1e-100 0) (vec 2e-100 1e-100) (vec 1e70 1e70) (vec 0 1e70))))";
    assert!(interval_at(src, [1e60, 1e69]).hi < 0.0 && interval_at(src, [1e69, 1e60]).lo > 0.0);
}

#[test]
fn a_drafted_line_is_read_about_its_middle() {
    let outline = |drafts: &str| format!("(polygon (vec (vec 0 0 -2.9e-09 0.02) (vec 10 0 0 0.02) (vec 10 10 0 0.02) (vec 0 10 0 0.02)) (vec {drafts}) 0 0.5)");
    let ctx = at_rest();
    for (src, p) in [
        (outline("45 45 45 45"), [10.494142347710815, -0.4941423507183473, 0.5]),
        (outline("-17 7 23 -11"), [0.005857652285083452, 0.005857652319153936, 0.0]),
        (outline("-17 7 23 -11"), [0.032487754636732445, 0.047742755832634313, 0.137]),
        (outline("-17 7 23 -11"), [0.10304780685314548, 0.1587229936052508, 0.5]),
    ] {
        let t = tape_of(&format!("(def f {src})"));
        let v = crate::eval::eval_interval(&t, &ctx, p.map(ink_core::interval::I::point), None);
        assert!(v.lo > 0.0, "{src} at {p:?}: [{:e}, {:e}] spans 0, 3e-7 outside", v.lo, v.hi);
    }
}

#[test]
fn a_drafted_profile_prunes_to_a_short_formula_in_small_cells() {
    use ink_core::interval::I;
    let src = "(polygon (vec (vec -10 -0.2) (vec -10 10) (vec 10 10) (vec 10 -0.4) (vec 0 -0.4 -0.2) (vec -0.5 -0.2)) -45 -0.2 0.2)";
    let ctx = at_rest();
    let root = std::sync::Arc::new(tape_of(&format!("(def f {src})")));
    let mut cells = vec![([-12.0, -7.0, -12.0], 24.0, root)];
    let mut rng = Rng(0x9e3779b97f4a7c15);
    let (mut widest, mut lens) = (0.0f64, Vec::new());
    for level in 1..=12 {
        let mut next = Vec::new();
        for (o, s, t) in &cells {
            let h = 0.5 * s;
            for k in 0..8 {
                let a: [f64; 3] = std::array::from_fn(|j| o[j] + if k >> j & 1 == 1 { h } else { 0.0 });
                let mut ch = vec![crate::tape::BOTH; t.len()];
                let v = crate::eval::eval_interval(t, &ctx, a.map(|x| I::new(x, x + h)), Some(&mut ch));
                if v.lo <= 0.0 && v.hi >= 0.0 {
                    if level == 12 {
                        widest = widest.max((v.hi - v.lo) / (h * 3f64.sqrt()));
                        lens.push(t.simplify(&ch).len());
                    }
                    next.push((a, h, std::sync::Arc::new(t.simplify(&ch))));
                }
            }
        }
        while next.len() > 64 {
            let i = (rng.f() * next.len() as f64) as usize;
            next.swap_remove(i);
        }
        cells = next;
    }
    lens.sort();
    let median = lens[lens.len() / 2];
    assert!(widest <= 1.0 + 1e-9 && median <= 32, "widest {widest} of a cell's diagonal, median {median} instructions");
}

// Double-double (~32 digits) to detect ULP-level slope excess.
#[derive(Clone, Copy, PartialEq, PartialOrd)]
struct Dd(f64, f64);

impl Dd {
    fn k(v: f64) -> Dd {
        Dd(v, 0.0)
    }
    fn norm(hi: f64, lo: f64) -> Dd {
        let s = hi + lo;
        Dd(s, lo - (s - hi))
    }
    fn add(self, o: Dd) -> Dd {
        let s = self.0 + o.0;
        let bb = s - self.0;
        let e = (self.0 - (s - bb)) + (o.0 - bb);
        Dd::norm(s, e + self.1 + o.1)
    }
    fn neg(self) -> Dd {
        Dd(-self.0, -self.1)
    }
    fn mul(self, o: Dd) -> Dd {
        let p = self.0 * o.0;
        Dd::norm(p, self.0.mul_add(o.0, -p) + self.0 * o.1 + self.1 * o.0)
    }
    fn div(self, o: Dd) -> Dd {
        let q = self.0 / o.0;
        let r = self.add(o.mul(Dd::k(q)).neg());
        Dd::norm(q, r.0 / o.0)
    }
    fn sqrt(self) -> Dd {
        if self.0 <= 0.0 {
            return Dd::k(0.0);
        }
        let x = self.0.sqrt();
        let r = self.add(Dd::k(x).mul(Dd::k(x)).neg());
        Dd::norm(x, r.0 / (2.0 * x))
    }
}

fn dd_grad(t: &crate::tape::Tape, p: [f64; 3]) -> (Dd, [Dd; 3]) {
    use crate::graph::{BinOp, UnOp, Var};
    use crate::tape::Op;
    let z = Dd::k(0.0);
    let mut v: Vec<(Dd, [Dd; 3])> = Vec::with_capacity(t.ssa.len());
    for ins in &t.ssa {
        let (a, b) = (ins.a as usize, ins.b as usize);
        let lin = |f: &dyn Fn(Dd, Dd) -> Dd, (x, dx): (Dd, [Dd; 3]), (y, dy): (Dd, [Dd; 3])| (f(x, y), [0, 1, 2].map(|k| f(dx[k], dy[k])));
        let r = match ins.op {
            Op::Const(c) => (Dd::k(c), [z; 3]),
            Op::Within(_) => (v[ins.c as usize].0, [z; 3]),
            Op::Var(Var::X | Var::Y | Var::Z) => {
                let j = match ins.op {
                    Op::Var(Var::X) => 0,
                    Op::Var(Var::Y) => 1,
                    _ => 2,
                };
                (Dd::k(p[j]), [0, 1, 2].map(|k| Dd::k(if k == j { 1.0 } else { 0.0 })))
            }
            Op::Tag(_) | Op::Lipschitz | Op::Real => v[a],
            Op::Frame => (z, [z; 3]),
            Op::Bin(BinOp::Add) => lin(&|x, y| x.add(y), v[a], v[b]),
            Op::Bin(BinOp::Sub) => lin(&|x, y| x.add(y.neg()), v[a], v[b]),
            Op::Bin(BinOp::Mul) => {
                let ((x, dx), (y, dy)) = (v[a], v[b]);
                (x.mul(y), [0, 1, 2].map(|k| dx[k].mul(y).add(dy[k].mul(x))))
            }
            Op::Bin(BinOp::Div) => {
                let ((x, dx), (y, dy)) = (v[a], v[b]);
                let q = x.div(y);
                (q, [0, 1, 2].map(|k| dx[k].add(dy[k].mul(q).neg()).div(y)))
            }
            Op::Bin(BinOp::Min) => {
                if v[a].0 <= v[b].0 {
                    v[a]
                } else {
                    v[b]
                }
            }
            Op::Bin(BinOp::Max) => {
                if v[a].0 >= v[b].0 {
                    v[a]
                } else {
                    v[b]
                }
            }
            Op::Un(UnOp::Neg) => (v[a].0.neg(), v[a].1.map(Dd::neg)),
            Op::Un(UnOp::Square) => {
                let (x, dx) = v[a];
                (x.mul(x), dx.map(|d| d.mul(x).mul(Dd::k(2.0))))
            }
            Op::Un(UnOp::Sqrt) => {
                let (x, dx) = v[a];
                let r = x.sqrt();
                (r, dx.map(|d| if r.0 > 0.0 { d.div(r.mul(Dd::k(2.0))) } else { z }))
            }
            Op::Var(Var::Param(_)) => (z, [z; 3]),
            op => panic!("{op:?} in a drafted field"),
        };
        v.push(r);
    }
    v[v.len() - 1]
}

fn promise_excess(src: &str) -> Option<(Dd, [f64; 3])> {
    let doc = load(&format!("(def f {src})")).ok()?;
    let mut worst: Option<(Dd, [f64; 3])> = None;
    for node in &doc.g.nodes {
        let crate::graph::Node::Lipschitz(a, k, _) = *node else { continue };
        let k = doc.g.as_const(k).expect("a drafted promise's constant");
        let t = crate::tape::Tape::new(&doc.g, a);
        for x in [-10.0, -1.0, -0.3, 0.0, 0.004, 1.0] {
            for y in [-1.0, -0.004, 0.0, 1.0] {
                for z in [-0.02, -0.01, -0.005, 0.0, 0.005, 0.01, 0.02] {
                    let (_, g) = dd_grad(&t, [x, y, z]);
                    let over = g[0].mul(g[0]).add(g[1].mul(g[1])).add(g[2].mul(g[2])).sqrt().add(Dd::k(-k));
                    if worst.is_none_or(|w| over > w.0) {
                        worst = Some((over, [x, y, z]));
                    }
                }
            }
        }
    }
    worst
}

#[test]
fn a_drafted_profiles_promises_hold_in_real_numbers() {
    for src in [
        "(polygon (vec (vec -96.70866030515135 -0.41653411565695303) (vec -96.70866030515135 96.70866030515135) (vec 96.70866030515135 96.70866030515135) (vec 96.70866030515135 -0.8330682313139061) (vec 0.0 -0.8330682313139061 -0.2939028637685043) (vec -2.5553740565951535 -0.41653411565695303)) (vec -2.6115328216160507 0 -2.6115328216160507 -2.6115328216160507 -2.6115328216160507 -2.6115328216160507) -0.1277687028297577 0.1277687028297577)",
        "(polygon (vec (vec -112.21413049019851 -0.12157340354488907) (vec -112.21413049019851 112.21413049019851) (vec 112.21413049019851 112.21413049019851) (vec 112.21413049019851 -0.24314680708977815) (vec 0.0 -0.24314680708977815 -0.23441377092754592) (vec -0.17593704088099904 -0.12157340354488907)) -0.9288834944677701 -0.008796852044049952 0.008796852044049952)",
        "(polygon (vec (vec -0.016565269827376064 -3.174596157293424e-06) (vec -0.016565269827376064 0.016565269827376064) (vec 0.016565269827376064 0.016565269827376064) (vec 0.016565269827376064 -6.349192314586848e-06) (vec 0.0 -6.349192314586848e-06 -0.5341988189136128) (vec -2.799769430685777e-05 -3.174596157293424e-06)) -18.48080005810317 -1.3998847153428887e-06 1.3998847153428887e-06)",
    ] {
        let (over, at) = promise_excess(src).expect("promised leaves");
        assert!(over.0 <= 1e-28, "a promise exceeded by {} at {at:?}", over.0);
    }
}

#[test]
fn a_drafted_profiles_planes_and_cones_slope_at_most_1() {
    let t = tape_of("(def f (polygon (vec (vec 0 0) (vec 3 4) (vec 0 4)) 0 0 1))");
    for x in [-1.0, 0.5, 1.5, 2.0, 3.5] {
        for y in [-1.0, 1.0, 2.25, 3.0, 4.5] {
            for z in [0.25, 0.5, 0.75] {
                let (_, g) = dd_grad(&t, [x, y, z]);
                let slope = g[0].mul(g[0]).add(g[1].mul(g[1])).add(g[2].mul(g[2])).sqrt();
                assert!(slope <= Dd::k(1.0 + 1e-28), "sloped {} + {} at {:?}", slope.0, slope.1, [x, y, z]);
            }
        }
    }
    let (over, at) = promise_excess("(polygon (vec (vec -4 0 1) (vec 4 0 1)) 0.00000001 -1 1)").expect("promised leaves");
    assert!(over.0 <= 1e-28, "a promise exceeded by {} at {at:?}", over.0);
}

#[test]
fn a_filled_round_keeps_its_profile_in_its_box() {
    let src = "(def f (polygon (vec (vec 0 0) (vec 2 0) (vec 2 1) (vec 1 1 0 0.3) (vec 1 2) (vec 0 2))))";
    let tape = tape_of(src);
    let ctx = at_rest();
    let i = ink_core::interval::I::new;
    for b in [[i(3.0, 1e6), i(-1e6, 1e6)], [i(-1e6, 1e6), i(3.0, 1e6)], [i(-1e6, -1.0), i(-1e6, 1e6)]] {
        let v = crate::eval::eval_interval(&tape, &ctx, [b[0], b[1], i(0.0, 0.0)], None);
        assert!(v.lo > 0.0, "{b:?}: {v:?}");
    }
    let v = crate::eval::eval_point(&tape, &ctx, [1.05, 1.05, 0.0]);
    assert!(v < 0.0, "the fill: {v}");
}

#[test]
fn a_fill_is_held_to_its_corner() {
    let src = "(def f (polygon (vec (vec 0.8666265877365439 -0.02900635094611581) (vec 1.0 -0.06474364905389207 0 0.12) (vec 1.0 -0.1875) (vec 2.0 -0.1875) (vec 2.0 0.1875) (vec 1.0 0.1875) (vec 1.0 0.06474364905389207 0 0.12) (vec 0.8666265877365439 0.02900635094611581))))";
    let tape = tape_of(src);
    let ctx = at_rest();
    for (p, outside) in [([0.98, -0.12], true), ([0.98, 0.12], true), ([0.99, -0.08], false), ([0.96, 0.0], false)] {
        let v = crate::eval::eval_point(&tape, &ctx, [p[0], p[1], 0.0]);
        assert_eq!(v > 0.0, outside, "{p:?}: {v}");
    }
}

fn interval_at(src: &str, p: [f64; 2]) -> ink_core::interval::I {
    let tape = tape_of(src);
    let i = ink_core::interval::I::point;
    crate::eval::eval_interval(&tape, &at_rest(), [i(p[0]), i(p[1]), i(0.0)], None)
}

#[test]
fn a_round_s_triangle_is_bounded() {
    let src = "(def f (polygon (vec (vec 0.023 -0.054 0.37) (vec 0 0 0 0.006) (vec 0.55 -1.56) (vec 2 -2) (vec 2 2) (vec 0.1 2) (vec 0.1 -0.1))))";
    let v = interval_at(src, [1.0, 0.68]);
    assert!(v.hi < -0.8, "{v:?}");
}

#[test]
fn a_round_s_hold_is_rounded_out_at_its_exact_corners() {
    let src = "(def f (polygon (vec (vec 0 100000002.0) (vec 0 100000000.0 0 0.25) (vec 2 100000000.0) (vec 2 100000003.0) (vec -1 100000003.0) (vec -1 100000000.24999999) (vec -0.4 100000000.24999999) (vec -0.4 100000000.25000001) (vec -0.9 100000000.25000001) (vec -0.9 100000002.0))))";
    let v = interval_at(src, [-0.5, 100000000.25]);
    assert!(v.hi < 0.0, "{v:?}");
}

#[test]
fn two_arcs_whose_circles_round_alike_are_two_circles() {
    let src = "(def f (- (polygon (vec (vec 0 0 0.24876511400000006) (vec 1 0) (vec 1 1) (vec 0 1))) (polygon (vec (vec 0 0 0.24876511400000004) (vec 1 0) (vec 1 1) (vec 0 1)))))";
    let v = interval_at(src, [0.5, 0.0]);
    let truth = -(0.24876511400000006f64 - 0.24876511400000004) / 2.0;
    assert!(v.lo <= truth && truth <= v.hi, "{v:?} {truth}");
}

const TWO_ARC_NUMBERS: &str = "(def a (+ 0.5 (* 72057594037927936 (+ (warp (polygon (vec (vec 0 0 0.24876511400000004) (vec 1 0) (vec 1 1) (vec 0 1))) 0.5 0 0) 0.12438255700000002)))) (def b (+ 0.5 (* 72057594037927936 (+ (warp (polygon (vec (vec 0 0 0.24876511400000006) (vec 1 0) (vec 1 1) (vec 0 1))) 0.5 0 0) 0.12438255700000002)))) (def c (select a -1 1)) (def d (select b -1 1))";

#[test]
fn one_arc_number_twice_and_two_arc_numbers_key_apart() {
    let key = |f: &str| {
        let doc = load(&format!("{TWO_ARC_NUMBERS} (def f {f})")).unwrap_or_else(|e| panic!("{e:?}"));
        let fid = def_f(&doc);
        let mut fp = crate::graph::Fingerprint::default();
        doc.g.fingerprint(&[fid], &[], false, &mut fp);
        fp.value()
    };
    assert_ne!(key("(* c c)"), key("(* c d)"));
}

#[test]
fn a_select_between_two_arc_numbers_may_switch() {
    let t = tape_of(&format!("{TWO_ARC_NUMBERS} (def f (select (- x y) (+ x a) (+ x b)))"));
    let region = [ink_core::interval::I::new(-2.0, 2.0), ink_core::interval::I::point(0.0), ink_core::interval::I::point(0.0)];
    let mut choices = vec![crate::tape::BOTH; t.len()];
    crate::eval::eval_interval(&t, &at_rest(), region, Some(&mut choices));
    assert!(t.switches(&choices));
}

#[test]
fn a_select_of_an_arc_number_and_its_double_is_continuous() {
    let src = format!(
        "{TWO_ARC_NUMBERS} (def h (+ x (warp (polygon (vec (vec 0 0 0.24876511400000004) (vec 1 0) (vec 1 1) (vec 0 1))) 0.5 0 0))) (def j (* 2 h)) (def f (select (- h j) h j))"
    );
    let t = tape_of(&src);
    let region = [ink_core::interval::I::new(-1.0, 1.0), ink_core::interval::I::point(0.0), ink_core::interval::I::point(0.0)];
    let mut choices = vec![crate::tape::BOTH; t.len()];
    crate::eval::eval_interval(&t, &at_rest(), region, Some(&mut choices));
    assert!(!t.switches(&choices));
}

#[test]
fn an_arc_past_a_hull_line_over_a_pocket_keeps_its_segment() {
    let pts = "(vec (vec -6.5 -0.0 -0.71552) (vec 5.1456 3.9715 0.37636) (vec 6.4396 3.7179 -0.08405) (vec 7.7838 4.2218 0.0) (vec 7.8162 4.23 0.0) (vec 23.2851 9.0561 -0.50583) (vec 24.5829 8.1015 -0.03748) (vec 24.5717 7.9522 0.0) (vec 22.5925 -5.1567 -0.37098) (vec 21.4962 -6.1 0.0) (vec 9.3 -6.1 -0.41421) (vec 7.8 -4.6 0.0) (vec 7.8 -4.4665 0.34513) (vec 7.5717 -4.1752 -0.07135) (vec 6.4396 -3.7179 0.37636) (vec 5.1456 -3.9715 -0.71552))";
    let tape = tape_of(&format!("(def f (polygon {pts}))"));
    let v = crate::eval::eval_point(&tape, &at_rest(), [-0.3396011352538846, 5.392036247253436, 0.0]);
    assert!((v + 1.0973).abs() < 1e-3, "{v}");
}

#[test]
fn a_mesh_of_a_drafted_chamfer_lies_on_its_walls() {
    let (p, d, z0, z1) = mpm_plate();
    let src = format!("(max {} (- (abs z) {z1}))", drafted_src(&p, &d, z0, z1));
    let tape = std::sync::Arc::new(tape_of(&format!("(def f {src})")));
    let h = 0.05;
    let m = ink_kernel::mesh::mesh(&tape, &at_rest(), [-8.0, -52.5, -0.3], [-5.0, -50.5, 0.3], h);
    let w = drafted_walls(&p, &d);
    let dist = wall_distance(&w, z0, z1);
    assert!(m.verts.len() > 1000, "{} vertices", m.verts.len());
    let worst = m.verts.iter().map(|&[x, y, z]| dist(x, y, z).min((z.abs() - z1).abs())).fold(0.0, f64::max);
    assert!(worst <= h / 6.0, "a vertex {worst} from the plate's surface, at cells of {h}");
}

#[test]
fn a_drafted_wall_has_its_normal_on_it() {
    let src = "(polygon (vec (vec 23.7109 66.675) (vec 3.9751 66.675) (vec 3.9751 69.85) (vec 23.7109 69.85 -0.414214) (vec 28.1051 65.4558) (vec 28.1051 34.925) (vec 24.9301 34.925) (vec 24.9301 65.4558 0.414214)) (vec 0 -45 0 0 0 -45 0 0) -3.175 3.175)";
    let t = tape_of(&format!("(def f {src})"));
    let pts: Vec<[f64; 3]> = [10.0, 15.115, 20.0].iter().flat_map(|&x| [-2.5, 0.0, 2.667534].map(|z| [x, 66.675, z])).collect();
    for (p, g) in pts.iter().zip(crate::eval::eval_grads(&t, &at_rest(), &pts)) {
        assert!(g[0] == 0.0 && g[2] < -0.1 && g[1].abs() < 1e-9 && g[3].abs() < 1e-9, "on the wall at {p:?}: {g:?}");
    }
}

fn refused(src: &str) -> Option<String> {
    load(&format!("(def f {src})")).err().map(|e| e.message)
}

#[test]
fn a_drafted_profile_keeps_motion_small_beside_its_coordinates() {
    let x0 = 1e7;
    let src = format!("(polygon (vec (vec {x0} 0 0 1) (vec {} 0 0 1) (vec {} 10 0 1) (vec {x0} 10 0 1)) 45 0 0.000008)", x0 + 10.0, x0 + 10.0);
    if let Some(e) = refused(&src) {
        panic!("refused: {e}");
    }
    let f = field(&src);
    let z = 6e-6;
    assert!(f([x0 + 10.0 + 3e-6, 5.0, z]) < 0.0, "3e-6 inside the moving right wall");
    assert!(f([x0 + 10.0 + 9e-6, 5.0, z]) > 0.0, "3e-6 outside the moving right wall");
    let (c, u) = ([x0 + 9.0 + z, 1.0 - z], std::f64::consts::FRAC_1_SQRT_2);
    assert!(f([c[0] + u * (1.0 - 4e-6), c[1] - u * (1.0 - 4e-6), z]) < 0.0, "4e-6 inside the moving round");
    assert!(f([c[0] + u * (1.0 + 4e-6), c[1] - u * (1.0 + 4e-6), z]) > 0.0, "4e-6 outside the moving round");
}

#[test]
fn a_drafted_shallow_arc_keeps_its_radius_growing() {
    let src = "(polygon (vec (vec -5 0 0.000000025) (vec 5 0) (vec 5 10) (vec -5 10)) (vec 45 0 0 0) 0 0.00005)";
    if let Some(e) = refused(src) {
        panic!("refused: {e}");
    }
    let f = field(src);
    let (z, bottom) = (2.5e-5, -1.25e-7 - 2.5e-5);
    assert!(f([0.0, -1.25e-5, z]) < 0.0, "1.26e-5 inside the drafted arc");
    assert!(f([0.0, bottom + 5e-6, z]) < 0.0, "5e-6 inside the drafted arc");
    assert!(f([0.0, bottom - 5e-6, z]) > 0.0, "5e-6 outside the drafted arc");
}

#[test]
fn a_drafted_profile_far_from_the_origin_is_read() {
    let e = load("(def f (polygon (vec (vec 1000000000000 0 0 1) (vec 1000000000010 0 0 1) (vec 1000000000010 10 0 1) (vec 1000000000000 10 0 1)) 45 0 0.5))");
    if let Ok(d) = e {
        let f = def_f(&d);
        let t = crate::tape::Tape::new(&d.g, f);
        let f = |p| crate::eval::eval_point(&t, &at_rest(), p);
        let x0 = 1e12;
        assert!(f([x0 + 10.125, 0.75, 0.25]) < 0.0 && f([x0 + 10.375, 0.75, 0.25]) > 0.0);
    }
    for x in [1e12, 0.0] {
        let src = format!("(def f (polygon (vec (vec {x} 0) (vec {} 0) (vec {} 10) (vec {x} 10)) (vec 0 -45 0 -45) 0 0.5))", x + 0.5, x + 0.5);
        let e = load(&src).err().expect("refused").message;
        assert!(e.contains("walls cross, at z = 0.2"), "{src}: {e}");
    }
    for x0 in [1e9, 1e10, 1e12] {
        let p = |dx: f64, dy: f64| format!("(vec {} {dy} 0 1)", x0 + dx);
        let src = format!("(def f (polygon (vec {} {} {} {}) 45 0 0.5))", p(0.0, 0.0), p(8.0, 6.0), p(2.0, 14.0), p(-6.0, 8.0));
        match load(&src) {
            Err(e) => assert!(e.message.contains("refused, not built unproven"), "{x0}: {}", e.message),
            Ok(d) => {
                let f = def_f(&d);
                let t = crate::tape::Tape::new(&d.g, f);
                let at = |dd: f64| crate::eval::eval_point(&t, &at_rest(), [x0 + 4.0 + 0.6 * dd, 3.0 - 0.8 * dd, 0.25]);
                assert!(at(0.24) < 0.0 && at(0.26) > 0.0, "{x0}: {} {}", at(0.24), at(0.26));
                assert!(crate::eval::eval_point(&t, &at_rest(), [x0 + 1.0, 7.0, 0.25]) < -3.0, "{x0}");
            }
        }
    }
}

#[test]
fn a_drafted_polygon_s_box_is_outward() {
    let w = walls::Walls::new(&[[0.0, 0.0, 0.0, 0.0], [10.0, 0.0, 0.0, 0.0], [10.0, 10.0, 0.0, 0.0], [0.0, 10.0, 0.0, 0.0]], &[0.0, 45f64.to_radians().tan(), 0.0, 0.0]).unwrap();
    let d = w.drafted(0.0, 0.1).unwrap();
    assert!(d.hi[0] > 10.1 && d.hi[0] < 10.1 + 1e-5 && d.lo[0] < 0.0 && d.lo[1] < 0.0 && d.hi[1] > 10.0, "{:?} {:?}", d.lo, d.hi);
}

#[test]
fn a_contact_s_identities_are_taken_only_where_lowering_keeps_them() {
    use curve::{kx, pk, xlin};
    let fixed = curve::touch(&pk([0.0, 0.0]), &kx(1.0), &pk([3.0, 1.0]), &kx(0.0), 1.0);
    assert!(fixed.1, "fixed circles fold");
    assert!(fixed.0.iter().all(|x| matches!(**x, curve::Ex::K(_))), "folded to constants: {:?}", fixed.0);
    let moving = curve::touch(&pk([0.0, 0.0]), &kx(1.0), &[xlin(3.0, 4.0), kx(1.0)], &kx(0.0), 1.0);
    assert!(!moving.1, "a moving point does not");
}

#[test]
fn a_polygon_that_crosses_itself_is_refused_where_it_does() {
    let pts = [[5.04004, -1.33967668, 0.132669958832], [0.0, 0.0, 0.0], [10.0, 0.0, 0.0], [10.0, -5.0, 0.0], [5.04004, -5.0, 0.0]];
    let e = polygon(&pts).expect_err("refused");
    assert!(e.contains("crosses itself at (0.08"), "{e}");
    let cusp = [[-8.045452, 2.4257, 0.0], [-5.619752, 2.4257, 0.414214], [-8.045452, 0.0, 0.0]];
    if let Err(e) = polygon(&cusp) {
        panic!("a rounded cusp: {e}");
    }
    let q = -(std::f64::consts::PI / 8.0).tan();
    for (pts, what) in [
        (vec![[1.0, 1.0, q], [0.0, 0.0, 0.0], [2.0, 1.0, 0.0], [1e6, 1.0, 0.0], [1e6, 100.0, 0.0], [1.0, 100.0, 0.0]], "sag 0.1056"),
        (
            vec![[1.0, 1.0, q], [0.0, 0.0, 0.0], [1.9758289399641862, 1.6900000000000002, 0.0], [2112500.0, 1.6900000000000002, 0.0], [2112500.0, 100.0, 0.0], [1.0, 100.0, 0.0]],
            "sag 0.2401",
        ),
    ] {
        let e = polygon(&pts).expect_err(what);
        assert!(e.contains("crosses itself"), "{what}: {e}");
    }
    let mut rng = Rng(0x2545_f491_4f6c_dd1d);
    let mut tried = 0;
    while tried < 300 {
        let n = 3 + (rng.f() * 12.0) as usize;
        let (r0, bulge, cw) = (rng.range(1.0, 9.0), rng.range(0.2, 1.5), rng.f() < 0.5);
        let pts = star(&mut rng, n, r0, 12.0, bulge, cw);
        if simple(&pts) {
            continue;
        }
        tried += 1;
        if let Ok(t) = polygon(&pts) {
            panic!("accepted a crossing polygon: {pts:?}: {:?}", ev(&t, 0.0, 0.0));
        }
    }
}

#[test]
fn a_drafted_arc_s_kite_holds_its_segment_at_every_height() {
    let p = [
        [3.817476960510768, 1.4132037021445196, 0.3988299480498855, 0.0],
        [0.2132427884221318, 4.46646300085881, 0.3183941415556502, 0.0],
        [-2.4973677977119135, 1.6286268469258767, 0.4700696716958046, 0.0],
        [-2.3981339470084455, -1.8865535235948039, -0.03400373223432407, 0.0],
        [1.8946033478533517, -3.3376178328806096, -0.13959255589737474, 0.0],
    ];
    let dr = [8.665801747981483, -8.165957131037231, 10.677595788435706, 10.519288390416126, -6.688330681847795];
    drafted_signs(&p, &dr, -1.142905790518473, 0.685698611180729, 24, "five arcs").unwrap();
}

fn at_rest() -> crate::eval::Ctx {
    crate::eval::Ctx::new(0.0, vec![0.0; 256])
}

#[test]
fn a_drafted_tab_keeps_its_depth_where_an_arc_runs_to_nothing() {
    let pts = [
        [6.5272, -3.0, 0.0, 0.0],
        [5.7299, -3.0, -0.21568, 0.0],
        [1.5581, -6.2772, 0.0, 0.0],
        [1.5355, -6.3352, -0.17783, 0.0],
        [-2.9299, -5.823, 0.0, 0.0],
        [-2.9299, -5.766, -0.25844, 0.0],
        [-6.4421, -0.575, 0.0, 0.0],
        [-8.8125, -0.575, 0.0, 0.0],
        [-8.8125, 0.575, 0.0, 0.0],
        [-6.4421, 0.575, -0.25844, 0.0],
        [-2.9299, 5.766, 0.0, 0.0],
        [-2.9299, 5.823, -0.17783, 0.0],
        [1.5355, 6.3352, 0.0, 0.0],
        [1.532, 6.2836, -0.21558, 0.0],
        [5.7299, 3.0, 0.0, 0.0],
        [6.5272, 3.0, 0.0, 0.0],
    ];
    let drafts: [f64; 16] = [0.0, -1.0, -0.778, 0.575, -1.0, -1.0, 0.0, 51.34, 0.0, -1.0, -1.0, 0.575, -0.778, -1.0, 0.0, 0.844];
    let w = drafted_walls(&pts, &drafts);
    let d = w.drafted(-1.35, 1.35).unwrap();
    let mut doc = load("(def f 0)").unwrap();
    let f = doc.walls_drafted(&w, &d, &pts).unwrap();
    let t = crate::tape::Tape::new(&doc.g, f);
    let at = |p: [f64; 3]| crate::eval::eval_point(&t, &at_rest(), p);
    for z in [1.0, 1.16764, 1.2] {
        assert!((at([-8.0, 0.0, z]) + 0.575).abs() < 1e-6, "z = {z}: {}", at([-8.0, 0.0, z]));
    }
    assert!(at([-10.1725, 0.0, 1.15]) < -0.048, "{}", at([-10.1725, 0.0, 1.15]));
    let mut rng = Rng(0x9e37_79b9_7f4a_7c15);
    let mut rnd = |a: f64, b: f64| rng.range(a, b);
    let pts: Vec<[f64; 3]> = (0..4000).map(|_| [rnd(-12.0, -5.0), rnd(-2.5, 2.5), rnd(0.8, 1.5)]).collect();
    for (p, g) in pts.iter().zip(crate::eval::eval_grads(&t, &at_rest(), &pts)) {
        assert!(g[1] * g[1] + g[2] * g[2] + g[3] * g[3] <= 1.0 + 1e-9, "{p:?}: {g:?}");
    }
    for _ in 0..4000 {
        let p = [rnd(-12.0, -5.0), rnd(-2.5, 2.5), rnd(0.8, 1.5)];
        let r = 10f64.powf(rnd(-4.0, 0.0));
        let q = [p[0] + rnd(-r, r), p[1] + rnd(-r, r), p[2] + rnd(-r, r)];
        let d = ((p[0] - q[0]).powi(2) + (p[1] - q[1]).powi(2) + (p[2] - q[2]).powi(2)).sqrt();
        assert!((at(p) - at(q)).abs() <= d * (1.0 + 1e-9) + 1e-12, "{p:?} {q:?}: {} {}", at(p), at(q));
    }
    for k in 0..=100 {
        let z = 0.8 + 0.006 * k as f64;
        assert!(at([-8.0, 0.0, z]) <= 0.0, "z = {z}: {}", at([-8.0, 0.0, z]));
    }
}
