use ink_core::V3;
use ink_core::v3::{EMPTY_BOX, box_union, cross, direction, dot, norm, normal, sub};

type Map<K, V> = std::collections::HashMap<K, V, rustc_hash::FxBuildHasher>;

pub fn read_stl(bytes: &[u8]) -> Result<Vec<[V3; 3]>, String> {
    // Binary headers may begin with "solid": an exact binary length wins.
    let count = bytes.get(80..84).map(|n| u32::from_le_bytes(n.try_into().unwrap()));
    let binary = count.is_some_and(|n| 84 + u64::from(n) * 50 == bytes.len() as u64);
    let ascii = !binary && std::str::from_utf8(&bytes[..bytes.len().min(512)]).is_ok_and(|s| s.split_whitespace().next().is_some_and(|w| w.eq_ignore_ascii_case("solid")));
    if ascii {
        let text = std::str::from_utf8(bytes).map_err(|_| "STL is not valid UTF-8")?;
        return read_ascii(text);
    }
    let Some(n) = count else {
        return Err("STL too short".into());
    };
    let n = n as usize;
    if bytes.len() < 84 + 50 * n {
        return Err(format!("binary STL says {n} triangles but is truncated"));
    }
    Ok((0..n)
        .map(|t| {
            let o = 84 + 50 * t + 12;
            let f = |k: usize| f32::from_le_bytes(bytes[o + 4 * k..o + 4 * k + 4].try_into().unwrap()) as f64;
            [[f(0), f(1), f(2)], [f(3), f(4), f(5)], [f(6), f(7), f(8)]]
        })
        .collect())
}

// Strict: a skipped vertex would shift every triangle after it.
fn read_ascii(text: &str) -> Result<Vec<[V3; 3]>, String> {
    let coordinates = |words: &[&str]| -> Option<V3> {
        let [x, y, z] = words else { return None };
        Some([x.parse().ok()?, y.parse().ok()?, z.parse().ok()?])
    };
    // Next expected: 0 solid, 1 facet/endsolid, 2 outer loop, 3..=5 vertex, 6 endloop, 7 endfacet.
    let mut at = 0;
    let mut tri = [[0.0; 3]; 3];
    let mut tris = Vec::new();
    let mut last = 0;
    for (i, line) in text.lines().enumerate() {
        let words: Vec<&str> = line.split_whitespace().collect();
        let Some(word) = words.first() else { continue };
        last = i + 1;
        let err = |want: &str| format!("STL line {}: expected {want}, got '{}'", i + 1, line.trim());
        at = match (at, word.to_ascii_lowercase().as_str()) {
            (0, "solid") => 1,
            (1, "facet") => {
                if !words.get(1).is_some_and(|w| w.eq_ignore_ascii_case("normal")) || coordinates(&words[2..]).is_none() {
                    return Err(err("'facet normal nx ny nz', three numbers"));
                }
                2
            }
            (1, "endsolid") => 0,
            (2, "outer") if words.get(1).is_some_and(|w| w.eq_ignore_ascii_case("loop")) && words.len() == 2 => 3,
            (3..=5, "vertex") => {
                tri[at - 3] = coordinates(&words[1..]).ok_or_else(|| err("'vertex x y z', three numbers"))?;
                at + 1
            }
            (6, "endloop") if words.len() == 1 => 7,
            (7, "endfacet") if words.len() == 1 => {
                tris.push(tri);
                1
            }
            (0, _) => return Err(err("'solid'")),
            (1, _) => return Err(err("'facet' or 'endsolid'")),
            (2, _) => return Err(err("'outer loop'")),
            (3..=5, _) => return Err(err(&format!("vertex {} of 3", at - 2))),
            (6, _) => return Err(err("'endloop' (a facet has three vertices)")),
            _ => return Err(err("'endfacet'")),
        };
    }
    if at != 0 {
        return Err(format!("STL ends inside a {} at line {last}: the file is truncated", if at == 1 { "solid (no endsolid)" } else { "facet" }));
    }
    Ok(tris)
}

#[cfg(test)]
thread_local!(static MEASURED: std::cell::Cell<usize> = const { std::cell::Cell::new(0) });
#[cfg(test)]
thread_local!(static ASKED: std::cell::Cell<usize> = const { std::cell::Cell::new(0) });

struct TriBox {
    axes: [[f32; 3]; 3],
    lo: V3,
    hi: V3,
    t: u32,
}

// Scaled by 1 - 2e-6 so f32 axis rounding never overstates a distance.
#[inline(always)]
fn tri_box_d2(tb: &TriBox, c: V3, half: V3) -> (f64, f64) {
    let (mut boxed, mut at) = (0.0, 0.0);
    for a in 0..3 {
        let u = [tb.axes[a][0] as f64, tb.axes[a][1] as f64, tb.axes[a][2] as f64];
        let x = u[0] * c[0] + u[1] * c[1] + u[2] * c[2];
        let r = u[0].abs() * half[0] + u[1].abs() * half[1] + u[2].abs() * half[2];
        let e = fmax64(tb.lo[a] - x, x - tb.hi[a]);
        let eb = fmax64(e - r, 0.0);
        let ep = fmax64(e, 0.0);
        boxed += eb * eb;
        at += ep * ep;
    }
    (boxed * (1.0 - 2e-6), at * (1.0 - 2e-6))
}

#[inline(always)]
fn fmax64(a: f64, b: f64) -> f64 {
    if a > b { a } else { b }
}

// Outward-safe: the 4e-6 relative margin is over 30 f32 ULPs.
#[inline(always)]
fn most_f32(d2: f64, pad: f64) -> f32 {
    let r = d2.sqrt() * (1.0 + 4e-6) + pad;
    (r * r) as f32
}

#[inline(always)]
fn fmax(a: f32, b: f32) -> f32 {
    if a > b { a } else { b }
}

// Fused only with hardware FMA; the f32 box bounds are widened for either rounding.
#[inline(always)]
fn mul_add32(a: f32, b: f32, c: f32) -> f32 {
    if cfg!(target_feature = "fma") { a.mul_add(b, c) } else { a * b + c }
}

#[inline(always)]
fn f32_hi(x: f64) -> f32 {
    (x * (1.0 + 1e-6) + f32::MIN_POSITIVE as f64) as f32
}

#[inline(always)]
fn f32_lo(x: f64) -> f32 {
    (x * (1.0 - 1e-6)).max(0.0) as f32
}

#[derive(Default)]
struct BoxesF32 {
    anchor: V3,
    pad: f64,
    lanes: Vec<LaneF32>,
    lane_key: Vec<f32>,
}

impl BoxesF32 {
    #[inline(always)]
    fn pack_lanes(&mut self, sorted: &[u32], mut entry: impl FnMut(u32) -> ([[f32; 3]; 3], [f32; 3], [f32; 3], u32)) {
        self.lanes.clear();
        for chunk in sorted.chunks(LW) {
            let mut lane = EMPTY_LANE_F32;
            for (j, &k) in chunk.iter().enumerate() {
                let (axes, lo, hi, t) = entry(k);
                for a in 0..3 {
                    let ax = &mut lane.axes[a];
                    ax.ux[j] = axes[a][0];
                    ax.uy[j] = axes[a][1];
                    ax.uz[j] = axes[a][2];
                    ax.lo[j] = lo[a];
                    ax.hi[j] = hi[a];
                }
                lane.t[j] = t;
            }
            self.lanes.push(lane);
        }
    }

    fn near(&self, parent: &Block, b: &Block, reach: f64, w: &Witness, out: &mut Vec<(f32, u32)>) {
        out.clear();
        let dist_c = norm(sub(b.c, parent.c));
        let key_limit = f32_hi((reach + dist_c + b.r) * (1.0 + 4e-6) + self.pad);
        let nlanes = self.lane_key.partition_point(|&k| k <= key_limit);
        let dc = [(b.c[0] - self.anchor[0]) as f32, (b.c[1] - self.anchor[1]) as f32, (b.c[2] - self.anchor[2]) as f32];
        let half = [(b.half[0] * (1.0 + 1e-5)) as f32, (b.half[1] * (1.0 + 1e-5)) as f32, (b.half[2] * (1.0 + 1e-5)) as f32];
        let r2 = most_f32(reach * reach, self.pad);
        let qa = sub(w.q, self.anchor);
        let dca = sub(b.c, self.anchor);
        let span = 1.0 + norm(qa) + norm(dca) + w.r;
        let q32 = qa.map(|x| x as f32);
        // Rounding the frame, q and the bounds to f32 moves |x - q| by under 1e-5 of their sizes.
        let far_pad = (1e-5 * norm(qa) + 4.0 * self.pad) as f32;
        let near_q = f32_hi((w.dq2 + self.pad * (2.0 * w.dq + self.pad)) * (1.0 + 1e-5));
        let two_r = f32_hi(2.0 * w.r * (1.0 + 1e-5));
        let pad32 = f32_hi(self.pad);
        for (li, l) in self.lanes[..nlanes].iter().enumerate() {
            let mut d2_box = [0.0f32; LW];
            let mut d2_ctr = [0.0f32; LW];
            for ax in &l.axes {
                for j in 0..LW {
                    let x = mul_add32(ax.uz[j], dc[2], mul_add32(ax.uy[j], dc[1], ax.ux[j] * dc[0]));
                    let r = mul_add32(ax.uz[j].abs(), half[2], mul_add32(ax.uy[j].abs(), half[1], ax.ux[j].abs() * half[0]));
                    let e = fmax(ax.lo[j] - x, x - ax.hi[j]);
                    let eb = fmax(e - r, 0.0);
                    let ep = fmax(e, 0.0);
                    d2_box[j] = mul_add32(eb, eb, d2_box[j]);
                    d2_ctr[j] = mul_add32(ep, ep, d2_ctr[j]);
                }
            }
            let mut m = 0u32;
            for j in 0..LW {
                m |= ((d2_box[j] <= r2) as u32) << j;
            }
            if m != 0 {
                // Each entry is within far of q; long slivers this keeps, beyond_lane bounds per axis.
                let (mut off2, mut half2) = ([0.0f32; LW], [0.0f32; LW]);
                for ax in &l.axes {
                    for j in 0..LW {
                        let yq = mul_add32(ax.uz[j], q32[2], mul_add32(ax.uy[j], q32[1], ax.ux[j] * q32[0]));
                        let o = 0.5 * (ax.lo[j] + ax.hi[j]) - yq;
                        let h = 0.5 * (ax.hi[j] - ax.lo[j]);
                        off2[j] = mul_add32(o, o, off2[j]);
                        half2[j] = mul_add32(h, h, half2[j]);
                    }
                }
                let mut beyond = 0u32;
                for j in 0..LW {
                    let far = (off2[j].sqrt() + half2[j].sqrt()) * (1.0 + 1e-5) + far_pad;
                    let d = fmax(d2_ctr[j].sqrt() * (1.0 - 1e-5) - pad32, 0.0);
                    beyond |= ((d * d > mul_add32(two_r, far, near_q)) as u32) << j;
                }
                m &= !beyond;
            }
            if m != 0 {
                m &= !beyond_lane(l, b, w, dca, qa, span);
            }
            while m != 0 {
                let j = m.trailing_zeros() as usize;
                out.push((d2_ctr[j], (LW * li + j) as u32));
                m &= m - 1;
            }
        }
    }
}

// Which of a lane's entries are farther than the witness from every point of b, each
// bounded in its own frame y = U x, U orthonormal to 1e-6 and |U (p - c)|_a <= s_a:
// |p - x|^2 - |p - q|^2 >= sum_a min over y_a in [lo_a, hi_a] of
// (1 - 4e-6) (y_a - yc_a)^2 - 2 s_a |y_a - yq_a| - dq^2, each a convex quadratic either side of
// yq_a, least at its stationary point clamped to its side.
#[inline(always)]
fn axis_least(u: V3, lo: f64, hi: f64, b: &Block, r: f64, dc: V3, dq: V3) -> f64 {
    const K: f64 = 1.0 - 4e-6;
    let yc = u[0] * dc[0] + u[1] * dc[1] + u[2] * dc[2];
    let yq = u[0] * dq[0] + u[1] * dq[1] + u[2] * dq[2];
    let s = ((u[0].abs() * b.half[0] + u[1].abs() * b.half[1] + u[2].abs() * b.half[2] + 2.0 * b.slack).min(r) * (1.0 + 1e-5)) + 4e-6 * r;
    let at_q = hi.min(yq).max(lo);
    let right = hi.min((yc + s / K).max(at_q)).max(lo);
    let left = hi.min((yc - s / K).min(at_q)).max(lo);
    let f = |y: f64| K * (y - yc) * (y - yc) - 2.0 * s * (y - yq).abs();
    f(right).min(f(left))
}

// Rounding moves the sum by under 1e-15 of the largest square, far below this.
#[inline(always)]
fn axes_beyond(g: f64, dq2: f64, span: f64, size: f64) -> bool {
    g > dq2 + 1e-13 * (span + size) * (span + size)
}

#[inline(always)]
fn beyond_lane(l: &LaneF32, b: &Block, w: &Witness, dc: V3, dq: V3, span: f64) -> u32 {
    let mut g = [0.0f64; LW];
    let mut size = [0.0f64; LW];
    for ax in &l.axes {
        for j in 0..LW {
            let (lo, hi) = (ax.lo[j] as f64, ax.hi[j] as f64);
            g[j] += axis_least([ax.ux[j] as f64, ax.uy[j] as f64, ax.uz[j] as f64], lo, hi, b, w.r, dc, dq);
            size[j] += lo.abs() + hi.abs();
        }
    }
    let mut m = 0u32;
    for j in 0..LW {
        m |= (axes_beyond(g[j], w.dq2, span, size[j]) as u32) << j;
    }
    m
}

#[derive(Clone, Copy)]
#[repr(C)]
struct AxisLane {
    ux: [f32; LW],
    uy: [f32; LW],
    uz: [f32; LW],
    lo: [f32; LW],
    hi: [f32; LW],
}

#[derive(Clone, Copy)]
#[repr(C, align(64))]
struct LaneF32 {
    axes: [AxisLane; 3],
    t: [u32; LW],
}

const EMPTY_AXIS_LANE: AxisLane = AxisLane { ux: [0.0; LW], uy: [0.0; LW], uz: [0.0; LW], lo: [f32::INFINITY; LW], hi: [f32::NEG_INFINITY; LW] };

const EMPTY_LANE_F32: LaneF32 = LaneF32 { axes: [EMPTY_AXIS_LANE; 3], t: [0; LW] };

#[derive(Default)]
struct Scratch {
    near: Vec<(f32, u32)>,
    bins: Vec<u8>,
    sorted: Vec<u32>,
    top: BoxesF32,
    mid: BoxesF32,
    lane_d2: Vec<[f32; LW]>,
}

// How many of the ascending keys are at most limit, without a branch per step.
#[inline(always)]
fn count_at_most(keys: &[f32], limit: f32) -> usize {
    let (mut base, mut n) = (0usize, keys.len());
    if n == 0 {
        return 0;
    }
    while n > 1 {
        let half = n / 2;
        base = if keys[base + half] <= limit { base + half } else { base };
        n -= half;
    }
    base + (keys[base] <= limit) as usize
}

fn bin_sort(near: &[(f32, u32)], bins: &mut Vec<u8>, sorted: &mut Vec<u32>, lane_key: &mut Vec<f32>, key_scale: f64) {
    const BINS: usize = 64;
    let (mut lo_d2, mut hi_d2) = (f32::INFINITY, 0.0f32);
    for &(d2, _) in near {
        lo_d2 = lo_d2.min(d2);
        hi_d2 = hi_d2.max(d2);
    }
    let lo_d = lo_d2.sqrt();
    let span = hi_d2.sqrt() - lo_d;
    let scale = if span > 0.0 { BINS as f32 / span } else { 0.0 };
    bins.clear();
    bins.extend(near.iter().map(|x| (((x.0.sqrt() - lo_d) * scale) as usize).min(BINS - 1) as u8));
    let mut start = [0usize; BINS + 1];
    let mut least = [f32::INFINITY; BINS];
    for (&(d2, _), &bin) in near.iter().zip(bins.iter()) {
        start[bin as usize + 1] += 1;
        least[bin as usize] = least[bin as usize].min(d2);
    }
    for bin in 0..BINS {
        start[bin + 1] += start[bin];
    }
    sorted.resize(near.len(), 0);
    let mut next = start;
    for (&(_, k), &bin) in near.iter().zip(bins.iter()) {
        sorted[next[bin as usize]] = k;
        next[bin as usize] += 1;
    }
    lane_key.clear();
    let mut bin = 0usize;
    for idx in (0..sorted.len()).step_by(LW) {
        while bin + 1 < BINS && start[bin + 1] <= idx {
            bin += 1;
        }
        lane_key.push(f32_lo((least[bin] as f64).sqrt() * key_scale));
    }
}

// A point q dq or less from a block's centre c, within rounding of the mesh. For p within r
// of c and x on a triangle, |p - x|^2 - |p - q|^2 = |c - x|^2 - |c - q|^2 + 2 (p - c).(q - x)
// >= |c - x|^2 - dq^2 - 2 r |x - q|: where that exceeds the room for q's rounding for every x,
// the mesh is nearer every point of the block than the triangle is, which is never the nearest.
#[derive(Clone, Copy)]
struct Witness {
    q: V3,
    dq: f64,
    // The block's radius, and dq^2 plus the room for q being off the mesh by rounding.
    r: f64,
    dq2: f64,
}

impl Witness {
    // Bounds both q's off-triangle rounding and closest_on_triangle's distance error across b,
    // scaled by vertex and block coordinates so large cancelling operands are covered.
    fn off(b: &Block, q: V3, corners: [V3; 3]) -> f64 {
        let scale = corners.into_iter().flatten().chain(q).chain(b.lo).chain(b.hi).fold(0.0f64, |m, x| m.max(x.abs()));
        4.0 * b.slack + 1e-8 * scale
    }

    fn of(b: &Block, d2: f64, q: V3, corners: [V3; 3]) -> Witness {
        let dq = d2.sqrt() * (1.0 + 1e-9) + 4.0 * b.slack;
        let r = b.r + 2.0 * b.slack;
        let off = Self::off(b, q, corners);
        Witness { q, dq, r, dq2: dq * dq * (1.0 + 1e-9) + 2.0 * off * (dq + r) + off * off }
    }

    // True when what lies at least d from b's centre and within far of q is farther than q
    // from every point of b.
    #[inline(always)]
    fn beyond(&self, b: &Block, d: f64, far: f64) -> bool {
        let d = d - 4.0 * b.slack;
        d > 0.0 && d * d > (self.dq2 + 2.0 * self.r * far) * (1.0 + 1e-6)
    }
}

struct Block {
    lo: V3,
    hi: V3,
    c: V3,
    half: V3,
    r: f64,
    slack: f64,
}

impl Block {
    fn of(lo: V3, hi: V3) -> Block {
        let c = std::array::from_fn(|k| 0.5 * (lo[k] + hi[k]));
        let half: V3 = std::array::from_fn(|k| 0.5 * (hi[k] - lo[k]) * (1.0 + 1e-9));
        let slack = 1e-12 * (1.0 + lo.iter().chain(&hi).fold(0.0f64, |m, x| m.max(x.abs())));
        Block { lo, hi, c, half, r: norm(half) * (1.0 + 1e-9), slack }
    }
}

// Ericson's closest point; feature 0 face, 1..=3 vertex a/b/c, 4..=6 edge ab/bc/ca.
// Its degree-four products can overflow or underflow: those triangles take the scaled path.
#[cfg(test)]
#[inline(never)]
fn closest_on_triangle(p: V3, a: V3, b: V3, c: V3) -> (V3, u8) {
    if !fits_triangle(a, b, c) {
        #[cfg(test)]
        MEASURED.with(|m| m.set(m.get() + 1));
        return closest_on_triangle_scaled(p, a, b, c);
    }
    closest_on_fitting(p, a, b, c)
}

#[inline(always)]
fn closest_on_fitting(p: V3, a: V3, b: V3, c: V3) -> (V3, u8) {
    #[cfg(test)]
    MEASURED.with(|m| m.set(m.get() + 1));
    let (ab, ac, ap) = (sub(b, a), sub(c, a), sub(p, a));
    if !(ap[0].abs() <= FIT_MOST && ap[1].abs() <= FIT_MOST && ap[2].abs() <= FIT_MOST) {
        return closest_on_triangle_scaled(p, a, b, c);
    }
    let (d1, d2) = (dot(ab, ap), dot(ac, ap));
    if d1 <= 0.0 && d2 <= 0.0 {
        return (a, 1);
    }
    let bp = sub(p, b);
    let (d3, d4) = (dot(ab, bp), dot(ac, bp));
    if d3 >= 0.0 && d4 <= d3 {
        return (b, 2);
    }
    let vc = d1 * d4 - d3 * d2;
    if vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0 {
        let v = d1 / (d1 - d3);
        if v.is_nan() {
            return closest_on_triangle_scaled(p, a, b, c);
        }
        return ([a[0] + v * ab[0], a[1] + v * ab[1], a[2] + v * ab[2]], 4);
    }
    let cp = sub(p, c);
    let (d5, d6) = (dot(ab, cp), dot(ac, cp));
    if d6 >= 0.0 && d5 <= d6 {
        return (c, 3);
    }
    let vb = d5 * d2 - d1 * d6;
    if vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0 {
        let w = d2 / (d2 - d6);
        if w.is_nan() {
            return closest_on_triangle_scaled(p, a, b, c);
        }
        return ([a[0] + w * ac[0], a[1] + w * ac[1], a[2] + w * ac[2]], 6);
    }
    let va = d3 * d6 - d5 * d4;
    if va <= 0.0 && (d4 - d3) >= 0.0 && (d5 - d6) >= 0.0 {
        let w = (d4 - d3) / ((d4 - d3) + (d5 - d6));
        if w.is_nan() {
            return closest_on_triangle_scaled(p, a, b, c);
        }
        return ([b[0] + w * (c[0] - b[0]), b[1] + w * (c[1] - b[1]), b[2] + w * (c[2] - b[2])], 5);
    }
    // A face of zero area to rounding has no inside to project to.
    let denom = 1.0 / (va + vb + vc);
    if !(va >= 0.0 && vb >= 0.0 && vc >= 0.0 && denom.is_finite()) {
        return closest_on_triangle_scaled(p, a, b, c);
    }
    let (v, w) = (vb * denom, vc * denom);
    ([a[0] + ab[0] * v + ac[0] * w, a[1] + ab[1] * v + ac[1] * w, a[2] + ab[2] * v + ac[2] * w], 0)
}

// With edges within 2^±120 and p within 2^240 of a, no product of closest_on_fitting overflows.
const FIT_MOST: f64 = (1u128 << 120) as f64 * (1u128 << 120) as f64;

fn fits(e: V3) -> bool {
    const MOST: f64 = (1u128 << 120) as f64;
    e.iter().all(|&x| x == 0.0 || (1.0 / MOST..=MOST).contains(&x.abs()))
}

// Ericson's Voronoi test stays well-conditioned when edges are in range and the triangle is not
// a near-collinear sliver whose barycentric weights or edge signs suffer cancellation.
fn fits_triangle(a: V3, b: V3, c: V3) -> bool {
    let (ab, ac, bc) = (sub(b, a), sub(c, a), sub(c, b));
    if !(fits(ab) && fits(ac) && fits(bc)) {
        return false;
    }
    let n = cross(ab, ac);
    let max_e2 = dot(ab, ab).max(dot(ac, ac)).max(dot(bc, bc));
    dot(n, n) >= 1e-4 * max_e2 * max_e2
}

// Offsets from a scaled by exact powers of two so nothing overflows; the face is found
// by its unit normal so a needle a subnormal wide keeps it.
#[cold]
#[inline(never)]
fn closest_on_triangle_scaled(p: V3, a: V3, b: V3, c: V3) -> (V3, u8) {
    const LIMIT: f64 = f64::from_bits((1023 + 500) << 52);
    let scale = |v: V3, k: i32| v.map(|x| libm::scalbn(x, k));
    let span = |vs: &[V3]| vs.iter().flatten().fold(0.0f64, |m, x| m.max(x.abs()));
    let pre = if span(&[p, a, b, c]) >= f64::MAX / 16.0 { -4 } else { 0 };
    let (ps, vs) = (scale(p, pre), [scale(a, pre), scale(b, pre), scale(c, pre)]);
    // Anchor at the vertex nearest p so subtracting it does not round away p's offset near another corner.
    let l1 = |v: V3| sub(ps, v).into_iter().map(f64::abs).sum::<f64>();
    let rot = (0..3u8).min_by(|&i, &j| l1(vs[i as usize]).total_cmp(&l1(vs[j as usize]))).unwrap();
    let [a, b, c] = match rot {
        0 => [a, b, c],
        1 => [b, c, a],
        _ => [c, a, b],
    };
    let unrot = |feat: u8| match feat {
        1..=3 => ((feat - 1 + rot) % 3) + 1,
        4..=6 => ((feat - 4 + rot) % 3) + 4,
        _ => 0,
    };
    let [a4, b4_raw, c4_raw] = [vs[rot as usize], vs[(rot as usize + 1) % 3], vs[(rot as usize + 2) % 3]];
    let (b4, c4, p4) = (sub(b4_raw, a4), sub(c4_raw, a4), sub(ps, a4));
    let size = span(&[b4, c4]);
    if size == 0.0 {
        return (a, unrot(1));
    }
    let k = -libm::frexp(size).1;
    let n = cross(scale(b4, k), scale(c4, k));
    let area = span(&[n]);
    let n = (area > 0.0).then(|| {
        let n = scale(n, -libm::frexp(area).1);
        let len = norm(n);
        n.map(|x| x / len)
    });
    let p4 = match n {
        Some(n) if libm::scalbn(span(&[p4]), k) > LIMIT => {
            let h = dot(p4, n);
            std::array::from_fn(|x| p4[x] - h * n[x])
        }
        _ => p4,
    };
    let far = span(&[p4]);
    let k = if libm::scalbn(far, k) > LIMIT { 500 - libm::frexp(far).1 } else { k };
    let (vb, vc, vp) = (scale(b4, k), scale(c4, k), scale(p4, k));
    let corners = [[0.0; 3], vb, vc];
    let foot = match n {
        Some(n) if area >= 1.0 / (1u32 << 20) as f64 => {
            let h = dot(vp, n);
            std::array::from_fn(|x| vp[x] - h * n[x])
        }
        _ => vp,
    };
    // q is nearer than r iff (q - r).(q + r) < 2 (q - r).foot: the foot is never squared,
    // so a height off the plane swamps nothing.
    let nearer = |q: V3, r: V3| {
        let dq = sub(q, r);
        dot(dq, std::array::from_fn(|x| q[x] + r[x])) < 2.0 * dot(dq, foot)
    };
    let mut best = ([0.0; 3], 1u8);
    for (s, e, edge) in [(0, 1, 4u8), (1, 2, 5), (0, 2, 6)] {
        let (vs, se) = (corners[s], sub(corners[e], corners[s]));
        let len2 = dot(se, se);
        let t = if len2 > 0.0 { (dot(sub(vp, vs), se) / len2).clamp(0.0, 1.0) } else { 0.0 };
        let (q, feat) = if t == 0.0 {
            (vs, s as u8 + 1)
        } else if t == 1.0 {
            (corners[e], e as u8 + 1)
        } else {
            (std::array::from_fn(|x| vs[x] + t * se[x]), edge)
        };
        if nearer(q, best.0) {
            best = (q, feat);
        }
    }
    if let Some(n) = n {
        let share = |s: usize, e: usize| dot(n, cross(sub(corners[e], corners[s]), sub(vp, corners[s])));
        // Use corner 0 (the origin) for edge 2->0 too so small vp near the anchor does not cancel against vc.
        let (sa, sb, sc) = (share(1, 2), dot(n, cross(vp, vc)), share(0, 1));
        let total = sa + sb + sc;
        if sa >= 0.0 && sb >= 0.0 && sc >= 0.0 && total > 0.0 {
            let (wb, wc) = (sb / total, sc / total);
            let q = std::array::from_fn(|x| wb * vb[x] + wc * vc[x]);
            if nearer(q, best.0) {
                best = (q, 0);
            }
        }
    }
    match best.1 {
        1 => (a, unrot(1)),
        2 => (b, unrot(2)),
        3 => (c, unrot(3)),
        feat => {
            let q = scale(best.0, -k);
            let q = scale(std::array::from_fn(|x| a4[x] + q[x]), -pre);
            (std::array::from_fn(|x| q[x].clamp(a[x].min(b[x]).min(c[x]), a[x].max(b[x]).max(c[x]))), unrot(feat))
        }
    }
}

#[inline]
fn to_f32_down(x: f64) -> f32 {
    let y = x as f32;
    if (y as f64) > x { y.next_down() } else { y }
}

#[inline]
fn to_f32_up(x: f64) -> f32 {
    let y = x as f32;
    if (y as f64) < x { y.next_up() } else { y }
}

const IDENTITY: [[f32; 3]; 3] = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];

const LEAF_BIT: u32 = 1 << 31;

// Sibling pairs sit at (2m, 2m + 1). Branch: a = left child. Leaf: a = first in `order`,
// b = count | LEAF_BIT. Boxes are rounded outward.
#[derive(Clone, Copy)]
#[repr(C, align(32))]
struct Node {
    lo: [f32; 3],
    hi: [f32; 3],
    a: u32,
    b: u32,
}

const EMPTY_NODE: Node = Node { lo: [0.0; 3], hi: [0.0; 3], a: 0, b: LEAF_BIT };

impl Node {
    #[inline]
    fn leaf(lo: V3, hi: V3, start: u32, count: u32) -> Node {
        Node { lo: lo.map(to_f32_down), hi: hi.map(to_f32_up), a: start, b: count | LEAF_BIT }
    }

    #[inline]
    fn branch(lo: V3, hi: V3, child: u32) -> Node {
        Node { lo: lo.map(to_f32_down), hi: hi.map(to_f32_up), a: child, b: 0 }
    }

    #[inline(always)]
    fn is_leaf(&self) -> bool {
        (self.b & LEAF_BIT) != 0
    }

    #[inline(always)]
    fn leaf_range(&self) -> (usize, usize) {
        (self.a as usize, (self.b & !LEAF_BIT) as usize)
    }
}

#[derive(Clone, Copy)]
struct NodeOriented {
    axes: [[f32; 3]; 3],
    lo: [f32; 3],
    hi: [f32; 3],
}

// Distances are found as squares: beyond about 1e154 they are inf.
pub struct MeshDistance {
    verts: Vec<V3>,
    tris: Vec<[u32; 3]>,
    // Each triangle's corners, so a measurement reads one place.
    at: Vec<[V3; 3]>,
    face_n: Vec<V3>,
    vert_n: Vec<V3>,
    edge_n: Map<(u32, u32), (V3, u32)>,
    bounds: (V3, V3),
    nodes: Vec<Node>,
    order: Vec<u32>,
    turned: Vec<NodeOriented>,
    closed: bool,
    odd: usize,
    fitting: bool,
    // Per-triangle fast-path bits when `!fitting`; empty when every triangle fits.
    fit_mask: Vec<u64>,
}

impl MeshDistance {
    pub fn new(tris_in: &[[V3; 3]]) -> MeshDistance {
        Self::made(tris_in, false).expect("not timed")
    }

    // None where ink_kernel::stop's time limit passes first.
    pub fn in_time(tris_in: &[[V3; 3]]) -> Option<MeshDistance> {
        Self::made(tris_in, true)
    }

    fn made(tris_in: &[[V3; 3]], timed: bool) -> Option<MeshDistance> {
        let stopped = || timed && ink_kernel::stop::reached();
        let mut index: Map<[u64; 3], u32> = Map::default();
        let mut verts = Vec::new();
        let mut tris = Vec::with_capacity(tris_in.len());
        for (i, t) in tris_in.iter().enumerate() {
            if i % (1 << 16) == 0 && stopped() {
                return None;
            }
            let ids = t.map(|v| {
                *index.entry(v.map(|c| (c + 0.0).to_bits())).or_insert_with(|| {
                    verts.push(v);
                    (verts.len() - 1) as u32
                })
            });
            if ids[0] != ids[1] && ids[1] != ids[2] && ids[0] != ids[2] {
                tris.push(ids);
            }
        }
        let face_n: Vec<V3> = tris
            .iter()
            .map(|t| {
                let n = normal(t.map(|i| verts[i as usize]));
                let l = norm(n).max(1e-300);
                n.map(|c| c / l)
            })
            .collect();
        let mut vert_n = vec![[0.0; 3]; verts.len()];
        let mut edge_n: Map<(u32, u32), (V3, u32)> = Map::default();
        for (i, (t, n)) in tris.iter().zip(&face_n).enumerate() {
            if i % (1 << 16) == 0 && stopped() {
                return None;
            }
            for k in 0..3 {
                let (a, b, c) = (t[k], t[(k + 1) % 3], t[(k + 2) % 3]);
                let (e1, e2) = (sub(verts[b as usize], verts[a as usize]), sub(verts[c as usize], verts[a as usize]));
                let ang = libm::acos((dot(e1, e2) / (norm(e1) * norm(e2)).max(1e-300)).clamp(-1.0, 1.0));
                for d in 0..3 {
                    vert_n[a as usize][d] += ang * n[d];
                }
                let e = edge_n.entry((a.min(b), a.max(b))).or_insert(([0.0; 3], 0));
                for d in 0..3 {
                    e.0[d] += n[d];
                }
                e.1 += 1;
            }
        }
        let odd = edge_n.values().filter(|e| e.1 % 2 == 1).count();
        let at: Vec<[V3; 3]> = tris.iter().map(|t| t.map(|i| verts[i as usize])).collect();
        let fitting = at.iter().all(|&[a, b, c]| fits_triangle(a, b, c));
        let fit_mask = if fitting {
            Vec::new()
        } else {
            let mut mask = vec![0u64; at.len().div_ceil(64)];
            for (i, &[a, b, c]) in at.iter().enumerate() {
                if fits_triangle(a, b, c) {
                    mask[i >> 6] |= 1u64 << (i & 63);
                }
            }
            mask
        };
        let mut md = MeshDistance {
            at,
            verts,
            tris,
            face_n,
            vert_n,
            edge_n,
            bounds: EMPTY_BOX,
            nodes: Vec::new(),
            order: Vec::new(),
            turned: Vec::new(),
            closed: odd == 0,
            odd,
            fitting,
            fit_mask,
        };
        let mut order: Vec<u32> = (0..md.tris.len() as u32).collect();
        let boxes: Vec<(V3, V3)> = order.iter().map(|&t| md.tri_box(t)).collect();
        let mut sizes = Map::default();
        let total_nodes = Self::tree_size(order.len(), &mut sizes);
        // Slot 1 is padding so each sibling pair shares a 64-byte cache line.
        let mut nodes = vec![EMPTY_NODE; if total_nodes == 1 { 1 } else { total_nodes + 1 }];
        let bounds = if total_nodes == 1 {
            let (lo, hi) = order.iter().map(|&t| boxes[t as usize]).fold(EMPTY_BOX, box_union);
            nodes[0] = Node::leaf(lo, hi, 0, order.len() as u32);
            (lo, hi)
        } else {
            let (root_slice, rest) = nodes.split_at_mut(2);
            Self::build(&boxes, &mut order, 0, &mut root_slice[0], rest, 2, &sizes, &stopped)
        };
        if stopped() {
            return None;
        }
        (md.bounds, md.nodes, md.order) = (bounds, nodes, order);
        md.turned = md.oriented();
        if stopped() {
            return None;
        }
        Some(md)
    }

    fn tree_size(n: usize, sizes: &mut Map<usize, usize>) -> usize {
        if n <= 4 {
            return 1;
        }
        if let Some(&k) = sizes.get(&n) {
            return k;
        }
        let k = 1 + Self::tree_size(n / 2, sizes) + Self::tree_size(n - n / 2, sizes);
        sizes.insert(n, k);
        k
    }

    #[inline]
    fn corners(&self, t: u32) -> [V3; 3] {
        self.at[t as usize]
    }

    fn tri_box(&self, t: u32) -> (V3, V3) {
        let v = self.corners(t);
        (std::array::from_fn(|a| v[0][a].min(v[1][a]).min(v[2][a])), std::array::from_fn(|a| v[0][a].max(v[1][a]).max(v[2][a])))
    }

    fn build(
        boxes: &[(V3, V3)],
        order: &mut [u32],
        start: usize,
        node_out: &mut Node,
        desc: &mut [Node],
        desc_id: u32,
        sizes: &Map<usize, usize>,
        stopped: &(dyn Fn() -> bool + Sync),
    ) -> (V3, V3) {
        let n = order.len();
        if n > 1 << 12 && stopped() {
            return EMPTY_BOX;
        }
        let mut lo = [f64::INFINITY; 3];
        let mut hi = [f64::NEG_INFINITY; 3];
        let mut clo = [f64::INFINITY; 3];
        let mut chi = [f64::NEG_INFINITY; 3];
        for &t in order.iter() {
            let (tlo, thi) = boxes[t as usize];
            for a in 0..3 {
                lo[a] = lo[a].min(tlo[a]);
                hi[a] = hi[a].max(thi[a]);
                let c = tlo[a] + thi[a];
                clo[a] = clo[a].min(c);
                chi[a] = chi[a].max(c);
            }
        }
        if n <= 4 {
            *node_out = Node::leaf(lo, hi, start as u32, n as u32);
            return (lo, hi);
        }
        let axis = (0..3).max_by(|&a, &b| (chi[a] - clo[a]).total_cmp(&(chi[b] - clo[b]))).unwrap();
        let mid = n / 2;
        if chi[axis] > clo[axis] {
            let key = |t: &u32| boxes[*t as usize].0[axis] + boxes[*t as usize].1[axis];
            order.select_nth_unstable_by(mid, |x, y| key(x).total_cmp(&key(y)).then_with(|| x.cmp(y)));
        }
        let left_size = if mid <= 4 { 1 } else { sizes[&mid] };
        let left_desc = left_size - 1;
        *node_out = Node::branch(lo, hi, desc_id);
        let (lo_o, hi_o) = order.split_at_mut(mid);
        let (children, rest) = desc.split_at_mut(2);
        let (l_node, r_node) = children.split_at_mut(1);
        let (l_desc, r_desc) = rest.split_at_mut(left_desc);
        let l_desc_id = desc_id + 2;
        let r_desc_id = l_desc_id + left_desc as u32;
        if n > 1 << 12 {
            rayon::join(
                || Self::build(boxes, lo_o, start, &mut l_node[0], l_desc, l_desc_id, sizes, stopped),
                || Self::build(boxes, hi_o, start + mid, &mut r_node[0], r_desc, r_desc_id, sizes, stopped),
            );
        } else {
            Self::build(boxes, lo_o, start, &mut l_node[0], l_desc, l_desc_id, sizes, stopped);
            Self::build(boxes, hi_o, start + mid, &mut r_node[0], r_desc, r_desc_id, sizes, stopped);
        }
        (lo, hi)
    }

    fn oriented(&self) -> Vec<NodeOriented> {
        use rayon::prelude::*;
        let mut runs = vec![(0u32, 0u32); self.nodes.len()];
        for (i, n) in self.nodes.iter().enumerate().rev() {
            if i == 1 && self.nodes.len() > 1 {
                continue;
            }
            runs[i] = if n.is_leaf() {
                let (s, c) = n.leaf_range();
                (s as u32, (s + c) as u32)
            } else {
                (runs[n.a as usize].0, runs[n.a as usize + 1].1)
            };
        }
        let slack = self.slack();
        let area: Vec<f64> = (0..self.tris.len() as u32).into_par_iter().map(|t| norm(normal(self.corners(t)))).collect();
        runs.par_iter()
            .enumerate()
            .map(|(i, &(s, e))| {
                let ts = &self.order[s as usize..e as usize];
                match ts.iter().max_by(|&&x, &&y| area[x as usize].total_cmp(&area[y as usize])) {
                    Some(&big) => self.node_turned_to(&self.nodes[i], ts, big, slack),
                    None => NodeOriented { axes: IDENTITY, lo: [f32::INFINITY; 3], hi: [f32::NEG_INFINITY; 3] },
                }
            })
            .collect()
    }

    fn tri_axes(&self, big: u32) -> [V3; 3] {
        let v = self.corners(big);
        let len = |k: usize| norm(sub(v[(k + 1) % 3], v[k]));
        let k = (0..3).max_by(|&x, &y| len(x).total_cmp(&len(y))).unwrap();
        direction(sub(v[(k + 1) % 3], v[k]))
            .and_then(|u| {
                // A closed-form pair perpendicular to u keeps the axes orthonormal even when a
                // collinear triangle's normal is rounding noise.
                let min_axis = (0..3).min_by(|&x, &y| u[x].abs().total_cmp(&u[y].abs())).unwrap();
                let mut e = [0.0; 3];
                e[min_axis] = 1.0;
                let w = direction(cross(u, e))?;
                let t = cross(u, w);
                let n = normal(v);
                let (nw, nt) = (dot(n, w), dot(n, t));
                let n = direction(std::array::from_fn(|a| nw * w[a] + nt * t[a])).unwrap_or(w);
                let c = cross(n, u);
                let axes = [u, n, c];
                let ok = dot(u, n).abs() <= 1e-14 && dot(u, c).abs() <= 1e-14 && dot(n, c).abs() <= 1e-14 && axes.iter().all(|&x| (norm(x) - 1.0).abs() <= 1e-14);
                ok.then_some(axes)
            })
            .unwrap_or([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]])
    }

    #[inline(always)]
    fn node_centre(n: &Node) -> Option<V3> {
        let c = [0.5 * (n.lo[0] as f64 + n.hi[0] as f64), 0.5 * (n.lo[1] as f64 + n.hi[1] as f64), 0.5 * (n.lo[2] as f64 + n.hi[2] as f64)];
        // Finite f32 sums cannot overflow f64: non-finite means some bound is.
        (c[0] + c[1] + c[2]).is_finite().then_some(c)
    }

    fn node_turned_to(&self, node: &Node, ts: &[u32], big: u32, slack: f64) -> NodeOriented {
        let Some(centre) = Self::node_centre(node) else {
            return NodeOriented { axes: IDENTITY, lo: [f32::NEG_INFINITY; 3], hi: [f32::INFINITY; 3] };
        };
        let axes_f32: [[f32; 3]; 3] = self.tri_axes(big).map(|u| u.map(|x| x as f32));
        let axes_f64: [V3; 3] = axes_f32.map(|u| u.map(|x| x as f64));
        let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
        for &t in ts {
            for c in self.corners(t) {
                let d = sub(c, centre);
                for a in 0..3 {
                    let x = dot(axes_f64[a], d);
                    lo[a] = lo[a].min(x);
                    hi[a] = hi[a].max(x);
                }
            }
        }
        NodeOriented { axes: axes_f32, lo: lo.map(|x| to_f32_down(x - slack)), hi: hi.map(|x| to_f32_up(x + slack)) }
    }

    fn slack(&self) -> f64 {
        1e-12 * (1.0 + self.verts.iter().flatten().fold(0.0f64, |m, x| m.max(x.abs())))
    }

    fn turned_boxes(&self) -> Vec<TriBox> {
        use rayon::prelude::*;
        let slack = self.slack();
        self.order
            .par_iter()
            .map(|&t| {
                let axes_f32: [[f32; 3]; 3] = self.tri_axes(t).map(|u| u.map(|x| x as f32));
                let axes_f64: [V3; 3] = axes_f32.map(|u| u.map(|x| x as f64));
                let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
                for c in self.corners(t) {
                    for a in 0..3 {
                        let x = dot(axes_f64[a], c);
                        lo[a] = lo[a].min(x);
                        hi[a] = hi[a].max(x);
                    }
                }
                TriBox { axes: axes_f32, lo: lo.map(|x| x - slack), hi: hi.map(|x| x + slack), t }
            })
            .collect()
    }

    #[inline(always)]
    fn node_aabb_d2(n: &Node, p: V3) -> f64 {
        let mut aa = 0.0;
        for a in 0..3 {
            let d = fmax64(fmax64(n.lo[a] as f64 - p[a], p[a] - n.hi[a] as f64), 0.0);
            aa += d * d;
        }
        aa
    }

    // The farthest corner of n's box from q: every triangle under n is within it.
    #[inline(always)]
    fn node_far(n: &Node, q: V3) -> f64 {
        let mut f = 0.0;
        for a in 0..3 {
            let d = fmax64((q[a] - n.lo[a] as f64).abs(), (n.hi[a] as f64 - q[a]).abs());
            f += d * d;
        }
        f.sqrt() * (1.0 + 1e-9)
    }

    #[inline(always)]
    fn node_obb_d2(&self, id: u32, n: &Node, p: V3, slack: f64) -> f64 {
        let Some(c) = Self::node_centre(n) else {
            return 0.0;
        };
        let o = &self.turned[id as usize];
        let dp = [p[0] - c[0], p[1] - c[1], p[2] - c[2]];
        let mut oo = 0.0;
        for a in 0..3 {
            let u = o.axes[a];
            let x = u[0] as f64 * dp[0] + u[1] as f64 * dp[1] + u[2] as f64 * dp[2];
            let e = fmax64(fmax64(o.lo[a] as f64 - x, x - o.hi[a] as f64) - slack, 0.0);
            oo += e * e;
        }
        oo * (1.0 - 2e-6)
    }

    #[inline(always)]
    fn node_obb_box_d2(&self, id: u32, n: &Node, b: &Block) -> f64 {
        let Some(c) = Self::node_centre(n) else {
            return 0.0;
        };
        let o = &self.turned[id as usize];
        let dp = [b.c[0] - c[0], b.c[1] - c[1], b.c[2] - c[2]];
        let mut oo = 0.0;
        for a in 0..3 {
            let u = [o.axes[a][0] as f64, o.axes[a][1] as f64, o.axes[a][2] as f64];
            let x = u[0] * dp[0] + u[1] * dp[1] + u[2] * dp[2];
            let r = u[0].abs() * b.half[0] + u[1].abs() * b.half[1] + u[2].abs() * b.half[2];
            let e = fmax64(fmax64(o.lo[a] as f64 - x, x - o.hi[a] as f64) - r - b.slack, 0.0);
            oo += e * e;
        }
        oo * (1.0 - 2e-6)
    }

    #[cfg(test)]
    fn closest(&self, p: V3) -> (f64, V3, u32, u8) {
        self.closest_within(p, f64::INFINITY)
    }

    fn closest_within(&self, p: V3, reach: f64) -> (f64, V3, u32, u8) {
        self.closest_from(p, (reach * reach * (1.0 + 1e-9), [0.0; 3], 0u32, 0u8))
    }

    fn closest_from(&self, p: V3, mut best: (f64, V3, u32, u8)) -> (f64, V3, u32, u8) {
        let slack = 1e-12 * (1.0 + p.iter().fold(0.0f64, |m, x| m.max(x.abs())));
        let mut stack = [(0.0f64, 0u32); 64];
        let mut sp = 0usize;
        let root = &self.nodes[0];
        let mut d0 = Self::node_aabb_d2(root, p);
        if d0 < best.0 {
            d0 = fmax64(d0, self.node_obb_d2(0, root, p, slack));
            if d0 < best.0 {
                stack[0] = (d0, 0);
                sp = 1;
            }
        }
        while sp > 0 {
            sp -= 1;
            let (d, id) = stack[sp];
            if d >= best.0 {
                continue;
            }
            let n = self.nodes[id as usize];
            if n.is_leaf() {
                let (start, count) = n.leaf_range();
                for &t in &self.order[start..start + count] {
                    let hit = self.triangle_hit(p, t);
                    if hit.0 < best.0 {
                        best = hit;
                    }
                }
            } else {
                let c = n.a;
                let (nl, nr) = (&self.nodes[c as usize], &self.nodes[c as usize + 1]);
                let mut dl = Self::node_aabb_d2(nl, p);
                let mut dr = Self::node_aabb_d2(nr, p);
                if dl < best.0 {
                    dl = fmax64(dl, self.node_obb_d2(c, nl, p, slack));
                }
                if dr < best.0 {
                    dr = fmax64(dr, self.node_obb_d2(c + 1, nr, p, slack));
                }
                let far_first = if dl < dr { [(dr, c + 1), (dl, c)] } else { [(dl, c), (dr, c + 1)] };
                for (d, id) in far_first {
                    if d < best.0 {
                        stack[sp] = (d, id);
                        sp += 1;
                    }
                }
            }
        }
        best
    }

    fn gather_from_tree(
        &self,
        all: &[TriBox],
        b: &Block,
        reach: f64,
        w: &Witness,
        limit: usize,
        near: &mut Vec<(f32, u32)>,
        bins: &mut Vec<u8>,
        sorted: &mut Vec<u32>,
        out: &mut BoxesF32,
    ) -> bool {
        let reach = reach + b.slack;
        let r2 = reach * reach;
        near.clear();
        let mut stack = [0u32; 64];
        let mut sp = 1usize;
        while sp > 0 {
            sp -= 1;
            let id = stack[sp];
            let n = self.nodes[id as usize];
            let mut apart = 0.0;
            for k in 0..3 {
                let d = fmax64(fmax64(n.lo[k] as f64 - b.hi[k], b.lo[k] - n.hi[k] as f64), 0.0);
                apart += d * d;
            }
            if apart > r2 || self.node_obb_box_d2(id, &n, b) > r2 {
                continue;
            }
            let d2 = fmax64(Self::node_aabb_d2(&n, b.c), self.node_obb_d2(id, &n, b.c, b.slack));
            if w.beyond(b, d2.sqrt(), Self::node_far(&n, w.q)) {
                continue;
            }
            if !n.is_leaf() {
                stack[sp] = n.a;
                stack[sp + 1] = n.a + 1;
                sp += 2;
                continue;
            }
            let (start, count) = n.leaf_range();
            for (k, tb) in all[start..start + count].iter().enumerate() {
                let (boxed, at) = tri_box_d2(tb, b.c, b.half);
                if boxed <= r2 {
                    if near.len() == limit {
                        return false;
                    }
                    near.push((f32_lo(at.min(f32::MAX as f64)), (start + k) as u32));
                }
            }
        }
        bin_sort(near, bins, sorted, &mut out.lane_key, 1.0);
        out.anchor = b.c;
        out.pad = b.slack + 1e-6 * b.r;
        out.pack_lanes(sorted, |k| {
            let tb = &all[k as usize];
            let (mut lo, mut hi) = ([0.0f32; 3], [0.0f32; 3]);
            for a in 0..3 {
                let u = tb.axes[a];
                let shift = u[0] as f64 * b.c[0] + u[1] as f64 * b.c[1] + u[2] as f64 * b.c[2];
                let lo_rel = tb.lo[a] - shift;
                let hi_rel = tb.hi[a] - shift;
                let eps = 16.0 * f32::EPSILON as f64 * (lo_rel.abs().max(hi_rel.abs()) + b.r) + b.slack;
                lo[a] = (lo_rel - eps).min(f32::MAX as f64) as f32;
                hi[a] = (hi_rel + eps).max(f32::MIN as f64) as f32;
            }
            (tb.axes, lo, hi, tb.t)
        });
        true
    }

    fn gather_sub(
        parent: &Block,
        src: &BoxesF32,
        b: &Block,
        reach: f64,
        w: &Witness,
        near: &mut Vec<(f32, u32)>,
        bins: &mut Vec<u8>,
        sorted: &mut Vec<u32>,
        dst: &mut BoxesF32,
    ) -> bool {
        let reach = reach + b.slack;
        src.near(parent, b, reach, w, near);
        if near.len() > MOST {
            return false;
        }
        bin_sort(near, bins, sorted, &mut dst.lane_key, 1.0 - 3e-6);
        dst.anchor = src.anchor;
        dst.pad = src.pad.max(b.slack + 1e-6 * b.r);
        dst.pack_lanes(sorted, |k| {
            let (s, i) = (&src.lanes[k as usize / LW], k as usize % LW);
            let axes = std::array::from_fn(|a| [s.axes[a].ux[i], s.axes[a].uy[i], s.axes[a].uz[i]]);
            let lo = std::array::from_fn(|a| s.axes[a].lo[i]);
            let hi = std::array::from_fn(|a| s.axes[a].hi[i]);
            (axes, lo, hi, s.t[i])
        });
        true
    }

    // One pass bounds every lane in the window and keeps the nearest box; that triangle is
    // measured first, so the second pass measures only boxes within its distance.
    fn scan_point(&self, b: &Block, near: &BoxesF32, p: V3, mut best: (f64, u32), lane_d2: &mut Vec<[f32; LW]>) -> (f64, u32) {
        let pc = norm(sub(p, b.c));
        let root = best.0.sqrt();
        let key_limit = f32_hi((root + pc) * (1.0 + 4e-6) + near.pad);
        let nlanes = count_at_most(&near.lane_key, key_limit);
        let mut most = most_f32(best.0, near.pad);
        let dp = [(p[0] - near.anchor[0]) as f32, (p[1] - near.anchor[1]) as f32, (p[2] - near.anchor[2]) as f32];
        if lane_d2.len() < nlanes {
            lane_d2.resize(nlanes, [0.0; LW]);
        }
        let mut least = [f32::INFINITY; LW];
        let mut least_at = [0u32; LW];
        for (w, (l, out)) in near.lanes[..nlanes].iter().zip(lane_d2.iter_mut()).enumerate() {
            let mut d2 = [0.0f32; LW];
            for ax in &l.axes {
                for j in 0..LW {
                    let x = mul_add32(ax.uz[j], dp[2], mul_add32(ax.uy[j], dp[1], ax.ux[j] * dp[0]));
                    let e = fmax(fmax(ax.lo[j] - x, x - ax.hi[j]), 0.0);
                    d2[j] = mul_add32(e, e, d2[j]);
                }
            }
            for j in 0..LW {
                let nearer = d2[j] < least[j];
                least[j] = if nearer { d2[j] } else { least[j] };
                least_at[j] = if nearer { w as u32 } else { least_at[j] };
            }
            *out = d2;
        }
        let j = (0..LW).fold(0, |m, j| if least[j] < least[m] { j } else { m });
        let first = (least[j] <= most).then(|| near.lanes[least_at[j] as usize].t[j]);
        if let Some(t) = first.filter(|&t| t != best.1) {
            let d2 = self.triangle_hit(p, t).0;
            if d2 < best.0 {
                best = (d2, t);
                most = most_f32(d2, near.pad);
            }
        }
        for (l, d2) in near.lanes[..nlanes].iter().zip(lane_d2.iter()) {
            let mut m = 0u32;
            for j in 0..LW {
                m |= ((d2[j] <= most) as u32) << j;
            }
            while m != 0 {
                let j = m.trailing_zeros() as usize;
                m &= m - 1;
                let t = l.t[j];
                if d2[j] > most || t == best.1 || Some(t) == first {
                    continue;
                }
                let d2 = self.triangle_hit(p, t).0;
                if d2 < best.0 {
                    best = (d2, t);
                    most = most_f32(d2, near.pad);
                }
            }
        }
        best
    }

    // Signed by the nearest feature's pseudo-normal.
    pub fn distance(&self, p: V3) -> f64 {
        self.distance_within(p, f64::INFINITY)
    }

    // Given the mesh lies within `reach` of p; the answer is the same as `distance`.
    pub fn distance_within(&self, p: V3, reach: f64) -> f64 {
        let (d2, q, t, feat) = self.closest_within(p, reach);
        let tri = self.tris[t as usize];
        let n = match feat {
            0 => self.face_n[t as usize],
            1..=3 => self.vert_n[tri[(feat - 1) as usize] as usize],
            _ => {
                let (a, b) = match feat {
                    4 => (tri[0], tri[1]),
                    5 => (tri[1], tri[2]),
                    _ => (tri[2], tri[0]),
                };
                self.edge_n[&(a.min(b), a.max(b))].0
            }
        };
        let s = if dot(sub(p, q), n) < 0.0 { -1.0 } else { 1.0 };
        s * d2.sqrt()
    }

    pub fn triangles(&self) -> usize {
        self.tris.len()
    }

    pub fn bounds(&self) -> (V3, V3) {
        self.bounds
    }

    pub fn surface_points(&self) -> Vec<V3> {
        let centroid = |t: &[u32; 3]| -> V3 { std::array::from_fn(|a| t.iter().map(|&i| self.verts[i as usize][a]).sum::<f64>() / 3.0) };
        self.verts.iter().copied().chain(self.tris.iter().map(centroid)).collect()
    }

    // None means the mesh bounds a solid (a mod-2 cycle), whichever way it faces.
    pub fn odd_edges(&self) -> usize {
        self.odd
    }

    fn crossings(&self, y: f64, z: f64) -> Option<Vec<f64>> {
        let mut xs = Vec::new();
        let mut stack = [0u32; 64];
        let mut sp = 1usize;
        while sp > 0 {
            sp -= 1;
            let n = self.nodes[stack[sp] as usize];
            let y_pad = 128.0 * f64::EPSILON * (n.lo[1] as f64).abs().max((n.hi[1] as f64).abs());
            let z_pad = 128.0 * f64::EPSILON * (n.lo[2] as f64).abs().max((n.hi[2] as f64).abs());
            if y < n.lo[1] as f64 - y_pad || y > n.hi[1] as f64 + y_pad || z < n.lo[2] as f64 - z_pad || z > n.hi[2] as f64 + z_pad {
                continue;
            }
            if !n.is_leaf() {
                stack[sp] = n.a;
                stack[sp + 1] = n.a + 1;
                sp += 2;
                continue;
            }
            let (start, count) = n.leaf_range();
            for &t in &self.order[start..start + count] {
                let v = self.corners(t);
                let yz = tri_yz_bounds(v);
                if y < yz.wy_lo || y > yz.wy_hi || z < yz.wz_lo || z > yz.wz_hi {
                    continue;
                }
                match tri_crossing(v, y, z) {
                    TriCross::Hit(x) => xs.push(x),
                    TriCross::Unclear => return None,
                    TriCross::Miss => {}
                }
            }
        }
        xs.sort_by(f64::total_cmp);
        (xs.len() % 2 == 0).then_some(xs)
    }

    // Signed by ray parity for a closed mesh, else (or where unclear) as `distance`.
    pub fn signed(&self, p: V3) -> f64 {
        if self.closed
            && let Some(xs) = self.crossings(p[1], p[2])
        {
            line_sign(&xs, p[0]) * self.closest_within(p, f64::INFINITY).0.sqrt()
        } else {
            self.distance(p)
        }
    }

    // Bit-identical to `crossings` per line.
    fn grid_crossings(&self, origin: V3, h: f64, dims: [usize; 3]) -> Vec<Option<Vec<f64>>> {
        use rayon::prelude::*;
        let rows = dims[1] * dims[2];
        if !self.closed || rows == 0 {
            return vec![None; rows];
        }
        let mut lines: Vec<Option<Vec<f64>>> = (0..rows).map(|_| Some(Vec::new())).collect();
        let nchunks = (rayon::current_num_threads() * 2).clamp(1, dims[2].max(1));
        let k_per = dims[2].div_ceil(nchunks);
        let index_range = |lo: f64, hi: f64, o: f64, dim: usize| -> std::ops::Range<usize> {
            if dim == 0 || hi < o {
                return 0..0;
            }
            let last = o + h * (dim - 1) as f64;
            if lo > last {
                return 0..0;
            }
            let mut s = if lo <= o {
                0
            } else {
                let sf = ((lo - o) / h).floor();
                if sf >= dim as f64 { dim } else { (sf.max(0.0) as usize).saturating_sub(1) }
            };
            let mut e = if hi >= last {
                dim
            } else {
                let ef = ((hi - o) / h).ceil();
                if ef < 0.0 {
                    0
                } else if ef >= dim as f64 {
                    dim
                } else {
                    (ef as usize).saturating_add(2).min(dim)
                }
            };
            // Past |o| / h of 2^52 neighbouring indices round alike: search for the exact ends.
            if s > 0 && o + h * ((s - 1) as f64) >= lo {
                let (mut a, mut b) = (0, s);
                while a < b {
                    let m = a + (b - a) / 2;
                    if o + h * (m as f64) < lo {
                        a = m + 1;
                    } else {
                        b = m;
                    }
                }
                s = a;
            }
            if e < dim && o + h * (e as f64) <= hi {
                let (mut a, mut b) = (e, dim);
                while a < b {
                    let m = a + (b - a) / 2;
                    if o + h * (m as f64) <= hi {
                        a = m + 1;
                    } else {
                        b = m;
                    }
                }
                e = a;
            }
            s.min(e)..e
        };
        lines.par_chunks_mut(dims[1] * k_per).enumerate().for_each(|(chunk, slab)| {
            let k0 = chunk * k_per;
            let k1 = (k0 + k_per).min(dims[2]);
            let z_slab_lo = origin[2] + h * k0 as f64;
            let z_slab_hi = origin[2] + h * (k1 - 1) as f64;
            for t in 0..self.tris.len() as u32 {
                let v = self.corners(t);
                let yz = tri_yz_bounds(v);
                if yz.wz_hi < z_slab_lo || yz.wz_lo > z_slab_hi {
                    continue;
                }
                let kr = index_range(yz.wz_lo, yz.wz_hi, origin[2], dims[2]);
                for k in kr.start.max(k0)..kr.end.min(k1) {
                    let z = origin[2] + h * k as f64;
                    if z < yz.wz_lo || z > yz.wz_hi {
                        continue;
                    }
                    let (y0, y1) = if z <= yz.z_lo + yz.z_pad || z >= yz.z_hi - yz.z_pad {
                        (yz.wy_lo, yz.wy_hi)
                    } else {
                        let (mut y0, mut y1) = (f64::INFINITY, f64::NEG_INFINITY);
                        for (a, b) in [(v[0], v[1]), (v[1], v[2]), (v[2], v[0])] {
                            if (a[2] <= z && z <= b[2]) || (b[2] <= z && z <= a[2]) {
                                if a[2] == b[2] {
                                    y0 = y0.min(a[1]).min(b[1]);
                                    y1 = y1.max(a[1]).max(b[1]);
                                } else {
                                    let yi = a[1] + (b[1] - a[1]) * ((z - a[2]) / (b[2] - a[2]));
                                    y0 = y0.min(yi);
                                    y1 = y1.max(yi);
                                }
                            }
                        }
                        if y0 > y1 {
                            continue;
                        }
                        let margin = 128.0 * f64::EPSILON * yz.y_mag;
                        ((y0 - margin).max(yz.wy_lo), (y1 + margin).min(yz.wy_hi))
                    };
                    let row_off = (k - k0) * dims[1];
                    for j in index_range(y0, y1, origin[1], dims[1]) {
                        let y = origin[1] + h * j as f64;
                        if y < yz.wy_lo || y > yz.wy_hi {
                            continue;
                        }
                        let row = &mut slab[row_off + j];
                        let Some(xs) = row.as_mut() else { continue };
                        match tri_crossing(v, y, z) {
                            TriCross::Hit(x) => xs.push(x),
                            TriCross::Unclear => *row = None,
                            TriCross::Miss => {}
                        }
                    }
                }
            }
            for row in slab.iter_mut() {
                if let Some(xs) = row.as_mut() {
                    if xs.len() % 2 != 0 {
                        *row = None;
                    } else {
                        xs.sort_by(f64::total_cmp);
                    }
                }
            }
        });
        lines
    }

    // `signed` on the grid origin + h (i, j, k), i fastest, and how many lines fell back to `distance`.
    pub fn sample(&self, origin: V3, h: f64, dims: [usize; 3]) -> (Vec<f64>, usize) {
        use rayon::prelude::*;
        assert!(h.is_finite() && h >= 0.0, "sample: step {h} is negative or not finite");
        assert!(origin.iter().all(|x| x.is_finite()), "sample: origin {origin:?} is not finite");
        if dims.contains(&0) {
            return (Vec::new(), 0);
        }
        let points = dims.iter().try_fold(1usize, |n, &d| n.checked_mul(d)).expect("sample: more grid points than a usize counts");
        let lines = self.grid_crossings(origin, h, dims);
        let unclear = if self.closed { lines.iter().filter(|xs| xs.is_none()).count() } else { 0 };
        if self.tris.is_empty() {
            return (vec![f64::INFINITY; points], unclear);
        }
        // Room for three squared sums of differences, pads, reach and radius in f32.
        let coord_limit = (f32::MAX as f64).sqrt() / 32.0;
        let last: V3 = std::array::from_fn(|a| origin[a] + h * (dims[a] - 1) as f64);
        let use_box_filter = self.bounds.0.into_iter().chain(self.bounds.1).chain(origin).chain(last).all(|x| x.abs() <= coord_limit);
        let boxes = if use_box_filter { self.turned_boxes() } else { Vec::new() };
        let grid = Grid { origin, h, dims, lines, boxes };
        let layer = dims[0] * dims[1];
        let mut values = vec![0.0; points];
        let slabs = values.par_chunks_mut(layer * TOP).enumerate();
        if use_box_filter {
            slabs.for_each(|(k, slab)| {
                let mut seed = 0u32;
                let mut sc = Scratch::default();
                for j in (0..dims[1]).step_by(TOP) {
                    for i in (0..dims[0]).step_by(TOP) {
                        self.fill_top(&grid, [i, j, k * TOP], &mut seed, &mut sc, slab, k * TOP);
                    }
                }
            });
        } else {
            slabs.for_each(|(k, slab)| {
                let k0 = k * TOP;
                let mut seed = 0;
                self.fallback_block(&grid, [0..dims[0], 0..dims[1], k0..(k0 + TOP).min(dims[2])], &mut seed, slab, k0);
            });
        }
        (values, unclear)
    }

    fn fill_top(&self, grid: &Grid, from: [usize; 3], seed: &mut u32, sc: &mut Scratch, slab: &mut [f64], k0: usize) {
        let ends: [_; 3] = std::array::from_fn(|a| from[a]..(from[a] + TOP).min(grid.dims[a]));
        let b8 = Block::of(grid.at(ends.clone().map(|r| r.start)), grid.at(ends.clone().map(|r| r.end - 1)));
        let centre = self.closest_seeded(b8.c, *seed);
        *seed = centre.1;
        let reach = self.block_reach(&b8, centre);
        let w = self.witness(&b8, centre);
        let has_top = self.gather_from_tree(&grid.boxes, &b8, reach, &w, MOST_TOP, &mut sc.near, &mut sc.bins, &mut sc.sorted, &mut sc.top);
        if !has_top {
            self.fallback_block(grid, ends, seed, slab, k0);
            return;
        }
        for k in ends[2].clone().step_by(LEAF) {
            for j in ends[1].clone().step_by(LEAF) {
                for i in ends[0].clone().step_by(LEAF) {
                    self.fill_leaf(grid, [i, j, k], &b8, seed, sc, slab, k0);
                }
            }
        }
    }

    fn fill_leaf(&self, grid: &Grid, from: [usize; 3], b8: &Block, seed: &mut u32, sc: &mut Scratch, slab: &mut [f64], k0: usize) {
        let ends: [_; 3] = std::array::from_fn(|a| from[a]..(from[a] + LEAF).min(grid.dims[a]));
        let b4 = Block::of(grid.at(ends.clone().map(|r| r.start)), grid.at(ends.clone().map(|r| r.end - 1)));
        let centre = self.scan_point(b8, &sc.top, b4.c, (self.triangle_hit(b4.c, *seed).0, *seed), &mut sc.lane_d2);
        *seed = centre.1;
        let reach = self.block_reach(&b4, centre);
        let reach2 = reach * reach;
        let w = self.witness(&b4, centre);
        if !Self::gather_sub(b8, &sc.top, &b4, reach, &w, &mut sc.near, &mut sc.bins, &mut sc.sorted, &mut sc.mid) {
            self.fallback_block(grid, ends, seed, slab, k0);
            return;
        }
        self.eval_block(grid, ends, seed, slab, k0, |p, s| {
            let best = self.scan_point(&b4, &sc.mid, p, (self.triangle_hit(p, s).0, s), &mut sc.lane_d2);
            if best.0 <= reach2 {
                best
            } else {
                #[cfg(test)]
                ASKED.with(|m| m.set(m.get() + 1));
                self.closest_seeded(p, best.1)
            }
        });
    }

    fn fallback_block(&self, grid: &Grid, ends: [std::ops::Range<usize>; 3], seed: &mut u32, slab: &mut [f64], k0: usize) {
        self.eval_block(grid, ends, seed, slab, k0, |p, s| {
            #[cfg(test)]
            ASKED.with(|m| m.set(m.get() + 1));
            self.closest_seeded(p, s)
        });
    }

    #[inline(always)]
    fn eval_block(&self, grid: &Grid, ends: [std::ops::Range<usize>; 3], seed: &mut u32, slab: &mut [f64], k0: usize, mut nearest: impl FnMut(V3, u32) -> (f64, u32)) {
        let [ri, rj, rk] = ends;
        let stride_y = grid.dims[0];
        let stride_z = grid.dims[0] * grid.dims[1];
        for k in rk {
            let mut plane_seed = *seed;
            for j in rj.clone() {
                let xs = grid.lines[j + grid.dims[1] * k].as_deref();
                let row_base = stride_y * j + stride_z * (k - k0);
                let mut row_seed = *seed;
                for i in ri.clone() {
                    let p = grid.at([i, j, k]);
                    slab[row_base + i] = match xs {
                        Some(xs) => {
                            let (d2, t) = nearest(p, *seed);
                            *seed = t;
                            if i == ri.start {
                                row_seed = t;
                                if j == rj.start {
                                    plane_seed = t;
                                }
                            }
                            line_sign(xs, p[0]) * d2.sqrt()
                        }
                        None => self.distance(p),
                    };
                }
                *seed = row_seed;
            }
            *seed = plane_seed;
        }
    }

    // The centre's hit point witnesses the whole block; its farthest corner bounds every point.
    fn block_reach(&self, b: &Block, centre: (f64, u32)) -> f64 {
        let (_, q, _, _) = self.triangle_hit(b.c, centre.1);
        let off = Witness::off(b, q, self.corners(centre.1));
        let farthest: V3 = std::array::from_fn(|a| (b.lo[a] - q[a]).abs().max((b.hi[a] - q[a]).abs()));
        (norm(farthest).min(centre.0.sqrt() + b.r) + off) * (1.0 + 1e-9)
    }

    fn witness(&self, b: &Block, centre: (f64, u32)) -> Witness {
        let (d2, q, _, _) = self.triangle_hit(b.c, centre.1);
        Witness::of(b, d2, q, self.corners(centre.1))
    }

    fn closest_seeded(&self, p: V3, t: u32) -> (f64, u32) {
        let (d2, _, t, _) = self.closest_from(p, self.triangle_hit(p, t));
        (d2, t)
    }

    #[inline]
    fn triangle_hit(&self, p: V3, t: u32) -> (f64, V3, u32, u8) {
        let [a, b, c] = self.corners(t);
        let (q, feat) = if self.fitting || (self.fit_mask[t as usize >> 6] >> (t & 63)) & 1 != 0 {
            closest_on_fitting(p, a, b, c)
        } else {
            #[cfg(test)]
            MEASURED.with(|m| m.set(m.get() + 1));
            closest_on_triangle_scaled(p, a, b, c)
        };
        let d = sub(p, q);
        (dot(d, d), q, t, feat)
    }
}

struct TriYz {
    wy_lo: f64,
    wy_hi: f64,
    wz_lo: f64,
    wz_hi: f64,
    z_lo: f64,
    z_hi: f64,
    y_mag: f64,
    z_pad: f64,
}

enum TriCross {
    Miss,
    Hit(f64),
    Unclear,
}

// Shared by `crossings` and `grid_crossings` so both filter bit-identically.
#[inline]
fn tri_yz_bounds(v: [V3; 3]) -> TriYz {
    let y_lo = v[0][1].min(v[1][1]).min(v[2][1]);
    let y_hi = v[0][1].max(v[1][1]).max(v[2][1]);
    let z_lo = v[0][2].min(v[1][2]).min(v[2][2]);
    let z_hi = v[0][2].max(v[1][2]).max(v[2][2]);
    let y_mag = y_lo.abs().max(y_hi.abs());
    let z_mag = z_lo.abs().max(z_hi.abs());
    let y_pad = 64.0 * f64::EPSILON * y_mag;
    let z_pad = 64.0 * f64::EPSILON * z_mag;
    TriYz { wy_lo: y_lo - y_pad, wy_hi: y_hi + y_pad, wz_lo: z_lo - z_pad, wz_hi: z_hi + z_pad, z_lo, z_hi, y_mag, z_pad }
}

#[inline]
fn tri_crossing(v: [V3; 3], y: f64, z: f64) -> TriCross {
    let side = |p: V3, q: V3| (q[1] - p[1]) * (z - p[2]) - (q[2] - p[2]) * (y - p[1]);
    let w = [side(v[1], v[2]), side(v[2], v[0]), side(v[0], v[1])];
    if w.iter().all(|&x| x > 0.0) || w.iter().all(|&x| x < 0.0) {
        let total = w[0] + w[1] + w[2];
        TriCross::Hit((w[0] * v[0][0] + w[1] * v[1][0] + w[2] * v[2][0]) / total)
    } else if w.contains(&0.0) && !(w.iter().any(|&x| x > 0.0) && w.iter().any(|&x| x < 0.0)) && w.iter().any(|&x| x != 0.0) {
        TriCross::Unclear
    } else {
        TriCross::Miss
    }
}

#[inline]
fn line_sign(xs: &[f64], x: f64) -> f64 {
    if xs.iter().filter(|&&c| c > x).count() % 2 == 1 { -1.0 } else { 1.0 }
}

// Entries per SIMD lane.
const LW: usize = 16;
const TOP: usize = 8;
const LEAF: usize = 4;
const MOST_TOP: usize = 16384;
const MOST: usize = 4096;

struct Grid {
    origin: V3,
    h: f64,
    dims: [usize; 3],
    lines: Vec<Option<Vec<f64>>>,
    boxes: Vec<TriBox>,
}

impl Grid {
    fn at(&self, [i, j, k]: [usize; 3]) -> V3 {
        [self.origin[0] + self.h * i as f64, self.origin[1] + self.h * j as f64, self.origin[2] + self.h * k as f64]
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn coin_of(n: usize) -> Vec<[V3; 3]> {
        let rim = |k: usize, z: f64| -> V3 {
            let a = 2.0 * std::f64::consts::PI * (k % n) as f64 / n as f64;
            [10.0 * a.cos(), 10.0 * a.sin(), z]
        };
        let mut t = Vec::new();
        for k in 0..n {
            t.push([[0.0, 0.0, 1.0], rim(k, 1.0), rim(k + 1, 1.0)]);
            t.push([[0.0, 0.0, 0.0], rim(k + 1, 0.0), rim(k, 0.0)]);
            t.push([rim(k, 0.0), rim(k + 1, 0.0), rim(k + 1, 1.0)]);
            t.push([rim(k, 0.0), rim(k + 1, 1.0), rim(k, 1.0)]);
        }
        t
    }

    fn coin() -> Vec<[V3; 3]> {
        coin_of(720)
    }

    #[test]
    fn block_reach_uses_the_farthest_corner_from_the_hit() {
        let md = MeshDistance::new(&[[[-8.0, -8.0, 0.0], [8.0, -8.0, 0.0], [0.0, 8.0, 0.0]]]);
        let b = Block::of([-1.0, -1.0, 3.0], [1.0, 1.0, 5.0]);
        let centre = md.closest_seeded(b.c, 0);
        let reach = md.block_reach(&b, centre);
        assert!(reach >= 27.0f64.sqrt(), "reach misses the farthest corner: {reach}");
        assert!(reach < 5.5, "reach is still as wide as the centre distance plus the half-diagonal: {reach}");
    }

    #[test]
    fn a_blocks_candidates_keep_the_nearest_thin_triangle() {
        let a = [-2.8977450831680853, -3.149304231523823, 4.1636086179063545];
        let b = [-7.726046376475313, -4.309005578162985, -5.142638580228725];
        let c = [-7.378670127498295, -4.225570277481827, -4.4730936361585885];
        let d = [-7.378670229554812, -4.225570145124801, -4.473093193836915];
        let md = MeshDistance::new(&[[a, b, c], [a, d, b], [a, c, d], [b, d, c]]);
        assert_eq!(md.odd_edges(), 0);
        let (origin, h, dims) = ([-7.2046590605025855, -4.183785961964447, -4.137683642101432], 9.999999999999999e-6, [4, 4, 4]);
        let (grid, _) = md.sample(origin, h, dims);
        for (n, v) in grid.iter().enumerate() {
            let p = [origin[0] + h * (n % 4) as f64, origin[1] + h * (n / 4 % 4) as f64, origin[2] + h * (n / 16) as f64];
            assert_eq!(v.to_bits(), md.signed(p).to_bits(), "at {p:?}: {v}, signed {}", md.signed(p));
        }
    }

    #[test]
    fn a_grid_near_slivers_measures_few_triangles_a_point() {
        let md = MeshDistance::new(&coin());
        assert!(md.closed);
        let (origin, h, dims) = ([2.0191, 2.0137, -0.3191], 0.05, [24, 24, 32]);
        let pool = rayon::ThreadPoolBuilder::new().num_threads(1).build().unwrap();
        let (values, measured) = pool.install(|| {
            MEASURED.with(|m| m.set(0));
            let (v, unclear) = md.sample(origin, h, dims);
            assert_eq!(unclear, 0);
            (v, MEASURED.with(|m| m.get()))
        });
        for (n, v) in values.iter().enumerate() {
            let [i, j, k] = [n % dims[0], n / dims[0] % dims[1], n / (dims[0] * dims[1])];
            let p = [origin[0] + h * i as f64, origin[1] + h * j as f64, origin[2] + h * k as f64];
            assert_eq!(v.to_bits(), md.signed(p).to_bits(), "at {p:?}");
        }
        let points = values.len();
        assert!(measured < 8 * points, "{measured} triangles measured for {points} points");
    }

    #[test]
    fn a_block_near_too_many_triangles_reads_as_signed() {
        let md = MeshDistance::new(&coin_of(2400));
        let (origin, h, dims) = ([-0.4019, -0.3987, 0.1013], 0.05, [16, 16, 16]);
        let pool = rayon::ThreadPoolBuilder::new().num_threads(1).build().unwrap();
        let (values, unclear, asked) = pool.install(|| {
            ASKED.with(|m| m.set(0));
            let (v, unclear) = md.sample(origin, h, dims);
            (v, unclear, ASKED.with(|m| m.get()))
        });
        assert!(asked > 0, "no point asked the tree");
        assert_eq!(unclear, 0);
        for (n, v) in values.iter().enumerate() {
            let [i, j, k] = [n % dims[0], n / dims[0] % dims[1], n / (dims[0] * dims[1])];
            let p = [origin[0] + h * i as f64, origin[1] + h * j as f64, origin[2] + h * k as f64];
            assert_eq!(v.to_bits(), md.signed(p).to_bits(), "at {p:?}");
        }
    }

    #[test]
    fn a_grid_with_overflowing_f32_bounds_reads_as_signed() {
        let scale = 1e19;
        let far = [[-2.0, -2.0, 3.0], [8.0, -2.0, 3.0], [3.0, 4.0, 3.0]];
        let filler = [[-2.0, -2.0, 5.0], [8.0, -2.0, 5.0], [3.0, 4.0, 5.0]];
        for half_width in [0.25, 0.125] {
            let near = [[6.0 - half_width, -0.125, 1.0], [6.0 + half_width, -0.125, 1.0], [6.0, 0.125, 1.0]];
            let tris: Vec<_> = [far, far, near, near].into_iter().chain(std::iter::repeat_n(filler, 4096)).map(|t| t.map(|p| p.map(|x| x * scale))).collect();
            let md = MeshDistance::new(&tris);
            assert!(md.closed);
            let (samples, unclear) = md.sample([0.0; 3], 2.0 * scale, [4, 1, 1]);
            assert_eq!(unclear, 0);
            let exact = md.signed([6.0 * scale, 0.0, 0.0]);
            assert_eq!(exact, scale);
            assert_eq!(samples[3], exact, "final sample disagrees with the BVH at half-width {half_width}");
        }
    }

    #[test]
    fn a_blocks_reach_keeps_a_tied_triangle_on_a_tiny_grid() {
        let tet = |apex: V3, sign: f64| -> [[V3; 3]; 4] {
            let b = [apex[0] + sign * 1.0, apex[1] + sign * 0.2, apex[2] + sign * 0.2];
            let c = [apex[0] + sign * 0.2, apex[1] + sign * 1.0, apex[2] + sign * 0.2];
            let d = [apex[0] + sign * 0.2, apex[1] + sign * 0.2, apex[2] + sign * 1.0];
            if sign < 0.0 { [[apex, b, c], [apex, c, d], [apex, d, b], [b, d, c]] } else { [[apex, c, b], [apex, d, c], [apex, b, d], [b, c, d]] }
        };
        let mut tris = Vec::new();
        tris.extend_from_slice(&tet([1.5658009414360923, -2.827669168683515, -2.0668825626934093], -1.0));
        tris.extend_from_slice(&tet([3.6435262642795645, -0.7499438458400433, 0.010842760150062785], 1.0));
        let md = MeshDistance::new(&tris);
        let (origin, h, dims) = ([2.604663576492978, -1.7888065336266292, -1.0280199276365236], 8.788283415904935e-9, [4, 4, 4]);
        let (grid, _) = md.sample(origin, h, dims);
        for (n, v) in grid.iter().enumerate() {
            let p = [origin[0] + h * (n % 4) as f64, origin[1] + h * (n / 4 % 4) as f64, origin[2] + h * (n / 16) as f64];
            assert_eq!(v.to_bits(), md.signed(p).to_bits(), "at {p:?}: {v}, signed {}", md.signed(p));
        }
    }

    #[test]
    fn a_rotated_coins_closest_matches_a_linear_scan() {
        let (ca, sa) = (0.73_f64.cos(), 0.73_f64.sin());
        let (cb, sb) = (1.11_f64.cos(), 1.11_f64.sin());
        let rot = |p: V3| -> V3 {
            let [x, y, z] = [p[0] * ca - p[1] * sa, p[0] * sa + p[1] * ca, p[2]];
            [x, y * cb - z * sb, y * sb + z * cb]
        };
        let tris: Vec<[V3; 3]> = coin_of(120).into_iter().map(|t| t.map(rot)).collect();
        let md = MeshDistance::new(&tris);
        for k in 0..64 {
            let a = 2.0 * std::f64::consts::PI * (k as f64 + 0.37) / 64.0;
            let p = rot([6.3 * a.cos(), 6.3 * a.sin(), if k % 2 == 0 { 1.21 } else { -0.35 }]);
            let got = md.closest(p).0;
            let brute = tris
                .iter()
                .map(|v| {
                    let q = closest_on_triangle(p, v[0], v[1], v[2]).0;
                    dot(sub(p, q), sub(p, q))
                })
                .fold(f64::INFINITY, f64::min);
            assert_eq!(got.to_bits(), brute.to_bits(), "at {p:?}: tree {got}, brute {brute}");
        }
    }

    #[test]
    fn a_search_beside_slanted_slivers_measures_few_triangles() {
        let md = MeshDistance::new(&coin());
        let points: Vec<V3> = (0..64)
            .map(|k| {
                let a = 2.0 * std::f64::consts::PI * (k as f64 + 0.37) / 64.0;
                [6.3 * a.cos(), 6.3 * a.sin(), 1.21]
            })
            .collect();
        MEASURED.with(|m| m.set(0));
        for p in &points {
            assert!((md.closest(*p).0.sqrt() - 0.21).abs() < 1e-9);
        }
        let measured = MEASURED.with(|m| m.get());
        assert!(measured < 60 * points.len(), "{measured} triangles measured for {} points", points.len());
    }
    fn unscaled_tri_box_d(md: &MeshDistance, t: u32, p: V3, slack: f64) -> f64 {
        let axes = md.tri_axes(t);
        let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
        for c in md.corners(t) {
            for a in 0..3 {
                let x = dot(axes[a], c);
                lo[a] = lo[a].min(x);
                hi[a] = hi[a].max(x);
            }
        }
        let mut d2 = 0.0;
        for a in 0..3 {
            let x = dot(axes[a], p);
            let e = (lo[a] - slack - x).max(x - (hi[a] + slack)).max(0.0);
            d2 += e * e;
        }
        d2.sqrt()
    }

    #[test]
    fn a_triangles_turned_box_is_no_farther_than_it() {
        let mut s = 7u64;
        let mut rnd = move || {
            s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (s >> 11) as f64 / (1u64 << 53) as f64 - 0.5
        };
        let mut tris = Vec::new();
        for k in 0..600 {
            let a: V3 = std::array::from_fn(|_| 40.0 * rnd());
            let (e, f): (V3, V3) = (std::array::from_fn(|_| rnd()), std::array::from_fn(|_| rnd()));
            let (along, across) = [(0.3, 1.0), (1.0, 1e-3), (1e-6, 1e-7)][k % 3];
            let b = std::array::from_fn(|x| a[x] + 20.0 * e[x]);
            let c = std::array::from_fn(|x| a[x] + 20.0 * along * e[x] + across * f[x]);
            tris.push([a, b, c]);
        }
        let md = MeshDistance::new(&tris);
        let boxes = md.turned_boxes();
        let slack = md.slack();
        for (k, &t) in md.order.iter().enumerate() {
            let v = md.tris[t as usize].map(|i| md.verts[i as usize]);
            for _ in 0..40 {
                let p: V3 = std::array::from_fn(|x| v[0][x] + 30.0 * rnd());
                let q = closest_on_triangle(p, v[0], v[1], v[2]).0;
                let d = norm(sub(p, q));
                let exact_box = unscaled_tri_box_d(&md, t, p, slack);
                let boxed = tri_box_d2(&boxes[k], p, [0.0; 3]).1.sqrt();
                let allow = 1e-12 * (1.0 + p.iter().fold(0.0f64, |m, x| m.max(x.abs()))).max(slack);
                assert!(exact_box <= d + allow, "triangle {v:?}, at {p:?}: exact box {exact_box}, triangle {d}");
                assert!(boxed <= d + allow, "triangle {v:?}, at {p:?}: box {boxed}, triangle {d}");
            }
        }
    }

    #[test]
    fn a_collinear_triangles_turned_box_does_not_overstate_distance() {
        let a = [0.0, 0.0, 0.0];
        let b = [-1.4106750339264432e-7, 3.9357405707513915e-8, 9.999999999999998];
        let c = b.map(|x| 7.0 * x);
        let p = [-13.362115160553245, 1.6076857713522974, -11.63492542356469];
        let exact = norm(sub(p, closest_on_triangle(p, a, b, c).0));

        let dir = sub(a, p);
        let dir_n = norm(dir);
        let u = dir.map(|x| x / dir_n);
        let cube_tris = |corner: V3| -> Vec<[V3; 3]> {
            let other: V3 = std::array::from_fn(|i| corner[i] + u[i].signum());
            let [x0, y0, z0] = std::array::from_fn(|i| corner[i].min(other[i]));
            let [x1, y1, z1] = std::array::from_fn(|i| corner[i].max(other[i]));
            let pts = [[x0, y0, z0], [x1, y0, z0], [x1, y1, z0], [x0, y1, z0], [x0, y0, z1], [x1, y0, z1], [x1, y1, z1], [x0, y1, z1]];
            let faces = [[0, 2, 1], [0, 3, 2], [4, 5, 6], [4, 6, 7], [0, 1, 5], [0, 5, 4], [2, 3, 7], [2, 7, 6], [1, 2, 6], [1, 6, 5], [0, 4, 7], [0, 7, 3]];
            faces.iter().map(|&[i, j, k]| [pts[i], pts[j], pts[k]]).collect()
        };
        for gap in [2e-8, 5e-8, 1e-7] {
            let corner = std::array::from_fn(|i| p[i] + (exact + gap) * u[i]);
            let mut tris = vec![[a, b, c], [a, c, b]];
            tris.extend(cube_tris(corner));
            let md = MeshDistance::new(&tris);
            let boxes = md.turned_boxes();
            let slack = md.slack();
            let allow = 1e-12 * (1.0 + p.iter().fold(0.0f64, |m, x| m.max(x.abs())));
            for (k, &t) in md.order.iter().enumerate() {
                if t < 2 {
                    let exact_box = unscaled_tri_box_d(&md, t, p, slack);
                    let boxed = tri_box_d2(&boxes[k], p, [0.0; 3]).1.sqrt();
                    assert!(exact_box <= exact + allow, "collinear exact box {exact_box} > exact {exact} + {allow}");
                    assert!(boxed <= exact + allow, "collinear box {boxed} > exact {exact} + {allow}");
                }
            }
            for seed in 0..tris.len() as u32 {
                let got = md.closest_seeded(p, seed).0.sqrt();
                assert_eq!(got.to_bits(), exact.to_bits(), "seed {seed}, gap {gap:e}: got {got}, exact {exact}");
            }
            for h in [0.5, 2.0, 5.0] {
                for dims in [[1, 1, 1], [2, 2, 2], [3, 5, 7]] {
                    let (grid, _) = md.sample(p, h, dims);
                    assert_eq!(grid[0].abs().to_bits(), exact.to_bits(), "sample h={h} dims={dims:?} gap={gap:e}: got {}, exact {exact}", grid[0]);
                }
            }
        }
    }

    #[test]
    fn a_grid_reads_as_a_scan_of_every_triangle() {
        let (ca, sa) = (0.73_f64.cos(), 0.73_f64.sin());
        let (cb, sb) = (1.11_f64.cos(), 1.11_f64.sin());
        let rot = |p: V3| -> V3 {
            let [x, y, z] = [p[0] * ca - p[1] * sa, p[0] * sa + p[1] * ca, p[2]];
            [x, y * cb - z * sb, y * sb + z * cb]
        };
        let tris: Vec<[V3; 3]> = coin_of(2400).into_iter().map(|t| t.map(rot)).collect();
        let md = MeshDistance::new(&tris);
        let pool = rayon::ThreadPoolBuilder::new().num_threads(1).build().unwrap();
        let (origin, h, dims) = ([-1.0137, -0.9871, -1.4113], 0.4, [32, 8, 9]);
        let (values, asked) = pool.install(|| {
            ASKED.with(|m| m.set(0));
            let (v, _) = md.sample(origin, h, dims);
            (v, ASKED.with(|m| m.get()))
        });
        assert!(asked > 0, "no block was near too many triangles");
        for (n, v) in values.iter().enumerate() {
            let [i, j, k] = [n % dims[0], n / dims[0] % dims[1], n / (dims[0] * dims[1])];
            let p = [origin[0] + h * i as f64, origin[1] + h * j as f64, origin[2] + h * k as f64];
            let every = md.tris.iter().map(|t| {
                let v = t.map(|i| md.verts[i as usize]);
                let q = closest_on_triangle(p, v[0], v[1], v[2]).0;
                dot(sub(p, q), sub(p, q))
            });
            let d = every.fold(f64::INFINITY, f64::min).sqrt();
            assert_eq!(v.abs().to_bits(), d.to_bits(), "at {p:?}: {v}, every triangle {d}");
            assert_eq!(v.to_bits(), md.signed(p).to_bits(), "at {p:?}");
        }
    }

    fn hollow_cup(r_out: f64, wall: f64, height: f64, n: usize) -> Vec<[V3; 3]> {
        let r_in = r_out - wall;
        let ring = |r: f64, z: f64, i: usize| -> V3 {
            let a = 2.0 * std::f64::consts::PI * (i % n) as f64 / n as f64;
            [r * a.cos(), r * a.sin(), z]
        };
        let mut tris = Vec::new();
        let quad = |tris: &mut Vec<[V3; 3]>, a: V3, b: V3, c: V3, d: V3| {
            tris.push([a, b, c]);
            tris.push([a, c, d]);
        };
        for i in 0..n {
            let j = (i + 1) % n;
            quad(&mut tris, ring(r_out, 0.0, i), ring(r_out, 0.0, j), ring(r_out, height, j), ring(r_out, height, i));
            quad(&mut tris, ring(r_in, wall, i), ring(r_in, height, i), ring(r_in, height, j), ring(r_in, wall, j));
            quad(&mut tris, ring(r_in, height, i), ring(r_out, height, i), ring(r_out, height, j), ring(r_in, height, j));
            tris.push([[0.0, 0.0, 0.0], ring(r_out, 0.0, j), ring(r_out, 0.0, i)]);
            tris.push([[0.0, 0.0, wall], ring(r_in, wall, i), ring(r_in, wall, j)]);
        }
        tris
    }

    fn brute_d(md: &MeshDistance, p: V3) -> f64 {
        md.tris
            .iter()
            .map(|t| {
                let v = t.map(|i| md.verts[i as usize]);
                let q = closest_on_triangle(p, v[0], v[1], v[2]).0;
                dot(sub(p, q), sub(p, q))
            })
            .fold(f64::INFINITY, f64::min)
            .sqrt()
    }

    #[test]
    fn sample_matches_brute_force_and_signed_on_diverse_meshes() {
        let check = |label: &str, tris: &[[V3; 3]], origin: V3, h: f64, dims: [usize; 3], expect_unclear: bool| {
            let md = MeshDistance::new(tris);
            assert!(md.closed, "{label}: expected closed mesh");
            let lines = md.grid_crossings(origin, h, dims);
            for k in 0..dims[2] {
                for j in 0..dims[1] {
                    let y = origin[1] + h * j as f64;
                    let z = origin[2] + h * k as f64;
                    let got = &lines[j + dims[1] * k];
                    let want = md.crossings(y, z);
                    assert_eq!(got.is_some(), want.is_some(), "{label} crossings clarity mismatch at ({j}, {k})");
                    if let (Some(g), Some(w)) = (got, &want) {
                        assert_eq!(g.len(), w.len(), "{label} crossings len mismatch at ({j}, {k})");
                        for (a, b) in g.iter().zip(w.iter()) {
                            assert_eq!(a.to_bits(), b.to_bits(), "{label} crossing value mismatch at ({j}, {k})");
                        }
                    }
                }
            }
            let (vals, unclear) = md.sample(origin, h, dims);
            if expect_unclear {
                assert!(unclear > 0, "{label}: expected vertex/edge grazing lines to be flagged unclear");
            }
            for (n, &v) in vals.iter().enumerate() {
                let [i, j, k] = [n % dims[0], n / dims[0] % dims[1], n / (dims[0] * dims[1])];
                let p = [origin[0] + h * i as f64, origin[1] + h * j as f64, origin[2] + h * k as f64];
                assert_eq!(v.abs().to_bits(), brute_d(&md, p).to_bits(), "{label} abs mismatch at {p:?}");
                assert_eq!(v.to_bits(), md.signed(p).to_bits(), "{label} signed mismatch at {p:?}");
            }
        };

        let cup = hollow_cup(4.0, 0.25, 6.0, 32);
        check("thin-cup", &cup, [-4.41, -4.37, -0.43], 0.9, [11, 11, 9], false);

        let (ca, sa) = (0.83_f64.cos(), 0.83_f64.sin());
        let (cb, sb) = (1.27_f64.cos(), 1.27_f64.sin());
        let shift = [12_345.6, -98_765.4, 54_321.0];
        let xform = |p: V3| -> V3 {
            let [x, y, z] = [p[0] * ca - p[1] * sa, p[0] * sa + p[1] * ca, p[2]];
            [x + shift[0], y * cb - z * sb + shift[1], y * sb + z * cb + shift[2]]
        };
        let far_cup: Vec<[V3; 3]> = cup.iter().map(|t| t.map(xform)).collect();
        check("far-rotated-cup", &far_cup, [shift[0] - 5.1, shift[1] - 6.3, shift[2] - 4.7], 1.3, [9, 10, 9], false);

        let tall = hollow_cup(5.0, 1.0, 40.0, 96);
        check("tall-slivers", &tall, [-5.31, -5.29, -1.17], 1.6, [9, 9, 10], false);

        check("vertex-edge-rays", &cup, [-5.0, -4.0, 0.0], 1.0, [11, 9, 7], true);
    }

    #[test]
    fn sample_is_bit_identical_between_one_and_four_threads() {
        let (ca, sa) = (0.61_f64.cos(), 0.61_f64.sin());
        let (cb, sb) = (0.97_f64.cos(), 0.97_f64.sin());
        let rot = |p: V3| -> V3 {
            let [x, y, z] = [p[0] * ca - p[1] * sa, p[0] * sa + p[1] * ca, p[2]];
            [x + 42.3, y * cb - z * sb - 17.8, y * sb + z * cb + 9.4]
        };
        let tris: Vec<[V3; 3]> = hollow_cup(6.0, 0.5, 10.0, 64).into_iter().map(|t| t.map(rot)).collect();
        let md = MeshDistance::new(&tris);
        let (lo, hi) = md.bounds();
        let h = 0.75;
        let origin = std::array::from_fn(|a| lo[a] - h - 0.13);
        let dims = std::array::from_fn(|a| ((hi[a] + h - origin[a]) / h).ceil() as usize + 1);

        let p1 = rayon::ThreadPoolBuilder::new().num_threads(1).build().unwrap();
        let p4 = rayon::ThreadPoolBuilder::new().num_threads(4).build().unwrap();
        let (v1, u1) = p1.install(|| md.sample(origin, h, dims));
        let (v4, u4) = p4.install(|| md.sample(origin, h, dims));
        assert_eq!(u1, u4);
        assert_eq!(v1.len(), v4.len());
        for (i, (&a, &b)) in v1.iter().zip(v4.iter()).enumerate() {
            assert_eq!(a.to_bits(), b.to_bits(), "thread mismatch at {i}: 1T={a}, 4T={b}");
        }
    }

    #[test]
    fn sample_handles_randomized_tilts_scales_and_offsets_to_the_bit() {
        let base = hollow_cup(3.0, 0.4, 5.0, 16);
        let mut s = 0x9e37_79b9_7f4a_7c15u64;
        let mut rnd = move || {
            s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (s >> 11) as f64 / (1u64 << 53) as f64
        };
        let shapes = [[1, 1, 1], [3, 5, 7], [9, 3, 5], [5, 9, 9]];
        let scales = [1e-4, 1e-2, 1.0, 1e2, 1e4];
        for case in 0..20 {
            let a = rnd() * std::f64::consts::TAU;
            let b = rnd() * std::f64::consts::TAU;
            let g = rnd() * std::f64::consts::TAU;
            let (sa, ca) = a.sin_cos();
            let (sb, cb) = b.sin_cos();
            let (sg, cg) = g.sin_cos();
            let sc = scales[case % scales.len()];
            let off = std::array::from_fn::<f64, 3, _>(|_| (rnd() - 0.5) * 1e3 * sc);
            let xform = |p: V3| -> V3 {
                let [x, y, z] = [p[0] * sc, p[1] * sc, p[2] * sc];
                let [x, y, z] = [x * ca - y * sa, x * sa + y * ca, z];
                let [x, y, z] = [x, y * cb - z * sb, y * sb + z * cb];
                let [x, y, z] = [x * cg + z * sg, y, -x * sg + z * cg];
                [x + off[0], y + off[1], z + off[2]]
            };
            let tris: Vec<[V3; 3]> = base.iter().map(|t| t.map(xform)).collect();
            let md = MeshDistance::new(&tris);
            let (lo, hi) = md.bounds();
            let dims = shapes[case % shapes.len()];
            let span = (0..3).fold(0.0f64, |m, k| m.max(hi[k] - lo[k]));
            let h = span / 6.0;
            let origin = std::array::from_fn(|k| lo[k] - 0.5 * h + 0.23 * rnd() * h);
            let (vals, _) = md.sample(origin, h, dims);
            for (n, &v) in vals.iter().enumerate() {
                let [i, j, k] = [n % dims[0], n / dims[0] % dims[1], n / (dims[0] * dims[1])];
                let p = [origin[0] + h * i as f64, origin[1] + h * j as f64, origin[2] + h * k as f64];
                assert_eq!(v.abs().to_bits(), brute_d(&md, p).to_bits(), "case {case} abs at {p:?}");
                assert_eq!(v.to_bits(), md.signed(p).to_bits(), "case {case} signed at {p:?}");
            }
        }
    }

    #[test]
    fn sample_and_signed_agree_on_ulp_grazing_lattice_tets() {
        let a = [0.30000000000000004, 0.2, -0.1];
        let b = [0.1, 0.2, 0.30000000000000004];
        let c = [0.30000000000000004, 0.30000000000000004, -0.2];
        let d = [-0.2, 0.2, -0.1];
        let md = MeshDistance::new(&[[a, b, c], [a, d, b], [a, c, d], [b, d, c]]);
        let (origin, h, dims) = ([-0.363, -0.39999999999999974, -0.4000000000000003], 0.1, [10, 9, 9]);
        let (vals, _) = md.sample(origin, h, dims);
        for (n, &v) in vals.iter().enumerate() {
            let [i, j, k] = [n % dims[0], n / dims[0] % dims[1], n / (dims[0] * dims[1])];
            let p = [origin[0] + h * i as f64, origin[1] + h * j as f64, origin[2] + h * k as f64];
            assert_eq!(v.to_bits(), md.signed(p).to_bits(), "reproducer mismatch at ({i}, {j}, {k}) {p:?}: sample={v}, signed={}", md.signed(p));
        }

        let big = [[0.0, -1e10, -1e10], [0.0, 1e10, 1e10], [1.0, 1e10, -1e10], [-1.0, -1e10, 1e10]];
        let big_md = MeshDistance::new(&[[big[0], big[1], big[2]], [big[0], big[3], big[1]], [big[0], big[2], big[3]], [big[1], big[3], big[2]]]);
        let (bo, bh, bdims) = ([-2.0, -5e-5, -5e-5], 1e-5, [5, 11, 11]);
        let (bvals, _) = big_md.sample(bo, bh, bdims);
        for (n, &v) in bvals.iter().enumerate() {
            let [i, j, k] = [n % bdims[0], n / bdims[0] % bdims[1], n / (bdims[0] * bdims[1])];
            let p = [bo[0] + bh * i as f64, bo[1] + bh * j as f64, bo[2] + bh * k as f64];
            assert_eq!(v.to_bits(), big_md.signed(p).to_bits(), "large-span mismatch at ({i}, {j}, {k}) {p:?}");
        }

        let mut s = 0x517c_c1b7_2722_0a95u64;
        let mut next_u64 = move || {
            s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            s
        };
        let shift_ulps = |mut x: f64, k: i32| {
            for _ in 0..k.abs() {
                x = if k > 0 { x.next_up() } else { x.next_down() };
            }
            x
        };
        for case in 0..1000 {
            let mut v = [[0.0; 3]; 4];
            for vert in &mut v {
                for coord in vert {
                    *coord = ((next_u64() % 7) as i32 - 3) as f64 * 0.1;
                }
            }
            let tris = if case % 2 == 0 {
                [[v[0], v[1], v[2]], [v[0], v[3], v[1]], [v[0], v[2], v[3]], [v[1], v[3], v[2]]]
            } else {
                [[v[0], v[2], v[1]], [v[0], v[1], v[3]], [v[0], v[3], v[2]], [v[1], v[2], v[3]]]
            };
            let md = MeshDistance::new(&tris);
            if md.tris.is_empty() {
                continue;
            }
            let dy = (next_u64() % 5) as i32 - 2;
            let dz = (next_u64() % 5) as i32 - 2;
            let origin = [-0.363, shift_ulps(-0.4, dy), shift_ulps(-0.4, dz)];
            let (h, dims) = (0.1, [4, 9, 9]);
            let (vals, _) = md.sample(origin, h, dims);
            for (n, &val) in vals.iter().enumerate() {
                let [i, j, k] = [n % dims[0], n / dims[0] % dims[1], n / (dims[0] * dims[1])];
                let p = [origin[0] + h * i as f64, origin[1] + h * j as f64, origin[2] + h * k as f64];
                assert_eq!(val.to_bits(), md.signed(p).to_bits(), "case {case} mismatch at ({i}, {j}, {k}) {p:?}: sample={val}, signed={}", md.signed(p));
            }
        }
    }

    #[test]
    fn subnormal_needle_tets_give_no_nan() {
        let mut s = 0x2545_f491_4f6c_dd1du64;
        let mut lattice = move || {
            s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            ((s >> 33) % 7) as f64 * 0.1 - 0.3
        };
        let (a, b, c) = ([0.0, 0.2, -0.3], [5e-324, 0.2, -0.3], [0.1, 0.1, 0.2]);
        let p = [-0.2, -0.1, -0.1];
        let q = closest_on_triangle(p, a, b, c).0;
        assert!(q.iter().all(|x| x.is_finite()), "{q:?}");
        let (origin, h, dims) = ([-0.363, -0.4, -0.4], 0.1, [9, 9, 9]);
        let mut checked = 0;
        for case in 0..200 {
            let mut v: [V3; 4] = std::array::from_fn(|_| std::array::from_fn(|_| lattice()));
            let ax = case % 3;
            v[0][ax] = 0.0;
            v[1] = v[0];
            v[1][ax] = if case % 2 == 0 { 5e-324 } else { -5e-324 };
            let md = MeshDistance::new(&[[v[0], v[1], v[2]], [v[0], v[3], v[1]], [v[0], v[2], v[3]], [v[1], v[3], v[2]]]);
            if md.triangles() < 4 {
                continue;
            }
            checked += 1;
            let (vals, _) = md.sample(origin, h, dims);
            for (n, &val) in vals.iter().enumerate() {
                let [i, j, k] = [n % dims[0], n / dims[0] % dims[1], n / (dims[0] * dims[1])];
                let p = [origin[0] + h * i as f64, origin[1] + h * j as f64, origin[2] + h * k as f64];
                let (signed, distance) = (md.signed(p), md.distance(p));
                assert!(!val.is_nan() && !signed.is_nan() && !distance.is_nan(), "case {case} at {p:?}: sample {val}, signed {signed}, distance {distance}");
                assert_eq!(val.to_bits(), signed.to_bits(), "case {case} at {p:?}");
                assert_eq!(val.abs().to_bits(), distance.abs().to_bits(), "case {case} at {p:?}");
                assert_eq!(val.abs().to_bits(), brute_d(&md, p).to_bits(), "case {case} at {p:?}");
            }
        }
        assert!(checked > 100, "{checked}");
    }

    #[test]
    fn sample_is_exact_on_triangles_of_extreme_scale() {
        let (a, b, c, d) = ([0.0, 0.0, 0.0], [-1e308, 1.0, 0.0], [1e308, 2.0, 0.0], [0.0, 0.0, 1.0]);
        let md = MeshDistance::new(&[[a, b, c], [a, d, b], [a, c, d], [b, d, c]]);
        let p = [-1e308, 3.0, 0.0];
        assert_eq!((md.sample(p, 1.0, [1; 3]).0, md.signed(p)), (vec![2.0], 2.0));
        for s in [1e155, 1e200, 1e300] {
            let md = MeshDistance::new(&[[[0.0; 3], [s, 0.0, 0.0], [0.0, s, 0.0]]]);
            assert_eq!(md.sample([s / 2.0, 0.0, 1.0], 1.0, [1; 3]).0, vec![1.0], "{s}");
        }
        let s = 1.2e77;
        let (q, feat) = closest_on_triangle([4e76, 4e76, 1.0], [0.0; 3], [s, 0.0, 0.0], [0.0, s, 0.0]);
        assert_eq!((q, feat), ([4e76, 4e76, 0.0], 0));
        let md = MeshDistance::new(&[[[0.0; 3], [1e-160, 0.0, 0.0], [0.0, 1.0, 0.0]]]);
        assert_eq!(md.sample([5e-161, 0.25, 0.0], 1.0, [1; 3]).0, vec![0.0]);
        let p = [1e-161, 1e-5, 0.0];
        assert_eq!(closest_on_triangle(p, [0.0; 3], [1e-160, 0.0, 0.0], [0.0, 1.0, 0.0]), (p, 0));
        let tiny = |p| closest_on_triangle(p, [0.0; 3], [1e-200, 0.0, 0.0], [0.0, 1e-200, 0.0]);
        assert_eq!(tiny([5e-201, 5e-201, 0.0]), ([5e-201, 5e-201, 0.0], 5));
        let p = [2.5e-201, 2.5e-201, 0.0];
        let (q, feat) = tiny(p);
        assert!(feat == 0 && norm(sub(p, q)) <= 1e-215, "{q:?} {feat}");
    }

    #[test]
    fn closest_on_triangle_holds_at_every_scale() {
        let tri = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.25], [0.25, 1.0, 0.5]];
        let lattice: Vec<V3> = (0..9 * 9 * 5).map(|n| [(n % 9) as f64 / 4.0 - 0.75, (n / 9 % 9) as f64 / 4.0 - 0.75, (n / 81) as f64 / 4.0 - 0.5]).collect();
        for k in (-1000..=1000).step_by(25) {
            let s = |v: V3| v.map(|x| libm::scalbn(x, k));
            for &p in &lattice {
                let (q1, f1) = closest_on_triangle(p, tri[0], tri[1], tri[2]);
                let (q, f) = closest_on_triangle(s(p), s(tri[0]), s(tri[1]), s(tri[2]));
                let back = q.map(|x| libm::scalbn(x, -k));
                assert!(norm(sub(back, q1)) <= 1e-15, "2^{k} at {p:?}: {back:?} for {q1:?}");
                assert_eq!(f, f1, "2^{k} at {p:?}");
            }
        }
        for j in [10, 100, 160, 300, 511, 600, 1000, 1070] {
            let w = libm::scalbn(1.0, -j);
            let (a, b, c) = ([0.0; 3], [w, 0.0, 0.0], [0.0, 1.0, 0.0]);
            for y in [0.0, 1e-300, 1e-20, 1e-5, 0.25, 0.5, 0.999] {
                for (u, z) in [(0.0, 0.0), (0.5, 0.0), (0.25, 1.0), (0.75, -1e-3), (0.5, 1e-310)] {
                    let p = [w * u * (1.0 - y), y, z];
                    let (q, _) = closest_on_triangle(p, a, b, c);
                    let d = norm(sub(p, q));
                    assert!((d - z.abs()).abs() <= 1e-16 * (1.0 + z.abs()), "2^-{j} wide at {p:?}: {d} for {}", z.abs());
                }
            }
        }
    }

    #[test]
    fn sample_of_an_empty_grid_is_empty() {
        let md = MeshDistance::new(&coin_of(8));
        for dims in [[0, 4, 4], [4, 0, 4], [4, 4, 0], [0, 0, 0], [usize::MAX, usize::MAX, 0]] {
            assert_eq!(md.sample([-11.0; 3], 1.0, dims), (Vec::new(), 0), "{dims:?}");
        }
    }

    #[test]
    #[should_panic(expected = "more grid points than a usize counts")]
    fn sample_of_too_many_points_panics() {
        MeshDistance::new(&coin_of(8)).sample([0.0; 3], 1.0, [usize::MAX / 2 + 1, 1, 2]);
    }

    #[test]
    #[should_panic(expected = "is negative or not finite")]
    fn sample_with_a_negative_step_panics() {
        MeshDistance::new(&coin_of(8)).sample([0.0; 3], -1.0, [2, 2, 2]);
    }

    #[test]
    #[should_panic(expected = "is negative or not finite")]
    fn sample_with_an_infinite_step_panics() {
        MeshDistance::new(&coin_of(8)).sample([0.0; 3], f64::INFINITY, [2, 2, 2]);
    }

    #[test]
    #[should_panic(expected = "sample: origin")]
    fn sample_from_a_nan_origin_panics() {
        MeshDistance::new(&coin_of(8)).sample([f64::NAN, 0.0, 0.0], 1.0, [2, 2, 2]);
    }

    #[test]
    fn closest_on_triangle_is_finite_and_keeps_far_and_tiny_faces() {
        let (a, b, c) = ([-libm::scalbn(1.0, 1022), 0.0, 0.0], [f64::MAX, 0.0, 0.0], [f64::MAX, libm::scalbn(1.0, 1000), 0.0]);
        let (q, _) = closest_on_triangle([f64::MAX, libm::scalbn(1.0, 999), 1.0], a, b, c);
        assert!(q.iter().all(|x| x.is_finite()), "{q:?}");
        let unit = ([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        for z in [1e100, 1e200, 1e300, -1e300, f64::MAX] {
            assert_eq!(closest_on_triangle([0.25, 0.25, z], unit.0, unit.1, unit.2), ([0.25, 0.25, 0.0], 0), "{z}");
        }
        let (q, feat) = closest_on_triangle([0.25e-200, 0.25e-200, 1e200], [0.0; 3], [1e-200, 0.0, 0.0], [0.0, 1e-200, 0.0]);
        assert!(feat == 0 && (q[0] - 0.25e-200).abs() <= 1e-215 && (q[1] - 0.25e-200).abs() <= 1e-215 && q[2] == 0.0, "{q:?} {feat}");
        let l = libm::scalbn(1.0, -240);
        let p = [l / 4.0, libm::scalbn(1.0, -360), 0.0];
        assert_eq!(closest_on_triangle(p, [0.0; 3], [l, 0.0, 0.0], [0.0, l, 0.0]), (p, 0));
        let md = MeshDistance::new(&[[[0.0; 3], [l, 0.0, 0.0], [0.0, l, 0.0]]]);
        assert_eq!(md.sample(p, 1.0, [1; 3]).0, vec![0.0]);
    }

    #[test]
    fn closest_on_needle_and_segment_far_above_keeps_its_edge() {
        let (l, w, h) = (libm::scalbn(1.0, -121), libm::scalbn(1.0, -140), libm::scalbn(1.0, 40));
        let got = closest_on_triangle([l / 4.0, -w / 4.0, h], [0.0; 3], [0.0, w, 0.0], [l, 0.0, 0.0]);
        assert_eq!(got, ([l / 4.0, 0.0, 0.0], 6));
        let (q, feat) = closest_on_triangle([l / 4.0, -w / 4.0, h], [0.0; 3], [l / 2.0, 0.0, 0.0], [l, 0.0, 0.0]);
        assert!(q == [l / 4.0, 0.0, 0.0] && feat != 1, "{q:?} {feat}");
    }

    #[test]
    fn distance_and_signed_work_beyond_f32_max() {
        let tet_at = |o: V3, scale: f64| -> [[V3; 3]; 4] {
            let a = o;
            let b = [o[0] + scale, o[1], o[2]];
            let c = [o[0], o[1] + scale, o[2]];
            let d = [o[0], o[1], o[2] + scale];
            [[a, c, b], [a, b, d], [a, d, c], [b, c, d]]
        };
        let unit = tet_at([0.0, 0.0, 0.0], 1.0);
        let probes = [[0.3, 0.3, -2.0], [0.1, 0.1, 0.1], [0.5, 0.5, 0.5], [-1.0, 0.2, 0.3]];
        for &(offset, scale) in &[(3e38, 1e37), (1e39, 1e38), (-1e39, 1e38)] {
            let mut both = unit.to_vec();
            both.extend_from_slice(&tet_at([offset, offset, offset], scale));
            let md_both = MeshDistance::new(&both);
            let md_unit = MeshDistance::new(&unit);
            for &p in &probes {
                let d_got = md_both.distance(p);
                let d_want = md_unit.distance(p);
                assert!(d_got.is_finite(), "offset {offset:e}: distance({p:?}) = {d_got}");
                assert_eq!(d_got.to_bits(), d_want.to_bits(), "offset {offset:e}: distance({p:?}) mismatch");
                let s_got = md_both.signed(p);
                let s_want = md_unit.signed(p);
                assert!(s_got.is_finite(), "offset {offset:e}: signed({p:?}) = {s_got}");
                assert_eq!(s_got.to_bits(), s_want.to_bits(), "offset {offset:e}: signed({p:?}) mismatch");
            }
            let far = tet_at([offset, offset, offset], scale);
            let md_far = MeshDistance::new(&far);
            for &p in &[[0.3, 0.3, -2.0], [offset + 0.1 * scale, offset + 0.1 * scale, offset + 0.1 * scale], [offset - 0.5 * scale, offset, offset]] {
                let d_got = md_far.distance(p);
                let s_got = md_far.signed(p);
                let want_abs = brute_d(&md_far, p);
                assert!(d_got.is_finite(), "single offset {offset:e}: distance({p:?}) = {d_got}");
                assert!(s_got.is_finite(), "single offset {offset:e}: signed({p:?}) = {s_got}");
                assert_eq!(d_got.abs().to_bits(), want_abs.to_bits(), "single offset {offset:e}: distance abs at {p:?}");
                assert_eq!(s_got.abs().to_bits(), want_abs.to_bits(), "single offset {offset:e}: signed abs at {p:?}");
            }
        }
    }

    #[test]
    fn grid_crossings_matches_crossings_beyond_2_pow_52_over_h() {
        let base = 4.5e15;
        let a = [base, base + 0.5, base + 0.5];
        let b = [base + 4.0, base + 1.5, base + 0.5];
        let c = [base + 0.5, base + 2.0, base + 2.0];
        let d = [base + 1.0, base + 0.5, base + 2.5];
        let md = MeshDistance::new(&[[a, c, b], [a, b, d], [a, d, c], [b, c, d]]);
        assert!(md.closed);
        let origin = [base - 1.0, base, base];
        let h = 0.1;
        let dims = [4, 32, 32];
        let lines = md.grid_crossings(origin, h, dims);
        for k in 0..dims[2] {
            for j in 0..dims[1] {
                let y = origin[1] + h * j as f64;
                let z = origin[2] + h * k as f64;
                let got = &lines[j + dims[1] * k];
                let want = md.crossings(y, z);
                assert_eq!(got.is_some(), want.is_some(), "clarity mismatch at ({j}, {k}) y={y} z={z}");
                if let (Some(g), Some(w)) = (got, &want) {
                    assert_eq!(g.len(), w.len(), "len mismatch at ({j}, {k})");
                    for (x1, x2) in g.iter().zip(w.iter()) {
                        assert_eq!(x1.to_bits(), x2.to_bits(), "crossing mismatch at ({j}, {k})");
                    }
                }
            }
        }
        let (vals, _) = md.sample(origin, h, dims);
        for (n, &v) in vals.iter().enumerate() {
            let [i, j, k] = [n % dims[0], n / dims[0] % dims[1], n / (dims[0] * dims[1])];
            let p = [origin[0] + h * i as f64, origin[1] + h * j as f64, origin[2] + h * k as f64];
            assert_eq!(v.to_bits(), md.signed(p).to_bits(), "sample vs signed mismatch at ({i}, {j}, {k})");
        }
    }

    #[test]
    fn witness_cancellation_does_not_prune_nearer_triangle() {
        let witness = [
            [-1_688_849_860_263_935.0, -562_949_953_421_312.0, -1_099_511_627_776.0],
            [1_688_849_860_263_937.0, 562_949_953_421_312.0, -1_099_511_627_776.0],
            [1.0, 0.0, 1_099_511_627_776.0],
        ];
        let x = 1025.0 / 8192.0;
        let y = -1025.0 / 4096.0;
        let e = 2.0_f64.powi(-20);
        let near = [[x, y - e, -e], [x, y + e, -e], [x, y, e]];
        let far = [[2.0, y - e, -e], [2.0, y + e, -e], [2.0, y, e]];
        let tris = [witness, witness, near, near, near, near, far, far];
        let md = MeshDistance::new(&tris);
        let h = 2.0_f64.powi(-13);
        let origin = [-3.5 * h; 3];
        let dims = [8, 8, 8];
        let (vals, _) = md.sample(origin, h, dims);
        for (n, &v) in vals.iter().enumerate() {
            let [i, j, k] = [n % dims[0], n / dims[0] % dims[1], n / (dims[0] * dims[1])];
            let p = [origin[0] + h * i as f64, origin[1] + h * j as f64, origin[2] + h * k as f64];
            assert_eq!(v.to_bits(), md.signed(p).to_bits(), "sample vs signed mismatch at ({i}, {j}, {k})");
        }
    }

    #[test]
    fn skinny_triangle_does_not_lose_accuracy_or_prune_competitor() {
        let thin =
            [[-1.0, -0.8855008898346932, 0.4134221867938217], [1.0, 0.6742798225205078, 0.3181214896921165], [-0.28771685375127753, -0.3299981332074315, 0.3794816466081638]];
        let [x, y, z] = [0.25389606557900735, 0.09240055935941077, 0.35365833266572133];
        let e = 2.0_f64.powi(-26);
        let competitor = [[x, y - e, z - e], [x, y + e, z - e], [x, y, z + e]];
        let md = MeshDistance::new(&[thin, thin, thin, thin, competitor, competitor, competitor, competitor]);
        let origin = [0.2539787674166054, 0.09241803723223174, 0.3634458591915348];
        let h = 2.0_f64.powi(-14);
        let dims = [8, 8, 8];
        let (vals, _) = md.sample(origin, h, dims);
        for (n, &v) in vals.iter().enumerate() {
            let [i, j, k] = [n % dims[0], n / dims[0] % dims[1], n / (dims[0] * dims[1])];
            let p = [origin[0] + h * i as f64, origin[1] + h * j as f64, origin[2] + h * k as f64];
            assert_eq!(v.to_bits(), md.signed(p).to_bits(), "sample vs signed mismatch at ({i}, {j}, {k})");
        }
        // Thin triangle whose height rounds out of dot(ac, ap) must still hit vertex c exactly.
        let (a, b, c) = ([0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.5, 3e-9, 0.0]);
        let (q, _) = closest_on_triangle(c, a, b, c);
        assert_eq!(norm(sub(c, q)), 0.0, "got {q:?} for vertex c");
        // Point on or beside edge AB near B must not lose precision to a distant vertex A.
        let far_a = [libm::scalbn(1.0, 54), 0.0, 0.0];
        let (q, feat) = closest_on_triangle([1.0, 0.0, 0.0], far_a, [0.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        assert_eq!((q, feat), ([1.0, 0.0, 0.0], 4));
        let (q, feat) = closest_on_triangle([1.0, -0.01, 0.0], far_a, [0.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        assert_eq!((q, feat), ([1.0, 0.0, 0.0], 4));
    }
}
