use super::couplings::{compound_sites, times_up, unfed_need};
use super::drives::effort_split;
use super::spin::about_axis;
use super::{Coupled, M3, Model, Moment, Num, ROUNDING, Rides, Strip, V3, Wrench, dot_n, mul, mv, rot, split, tr, vee};
use ink_core::eval::Ctx;
use ink_core::interval::{I, add_up, mag, mul_up, sub_o};
use ink_core::v3::{cross, dot, norm};
use std::sync::Arc;

struct Sums<'a> {
    f: &'a mut [f64],
    scale: &'a mut [f64],
    gm: &'a mut [Vec<f64>],
    heft: Option<&'a mut [f64]>,
    wr: &'a mut [Wrench],
    gv: V3,
}

// A NaN or negative error fails closed to infinity rather than reading as exact.
fn known_err(s: &Strip) -> f64 {
    if s.err >= 0.0 { s.err } else { f64::INFINITY }
}

fn by(err: f64, x: f64) -> f64 {
    if x == 0.0 { 0.0 } else { err * x }
}

// Scale-invariant (hypot), so a 1e-200 N load does not square to 0 and read as exact.
pub(super) fn size_of(v: V3) -> f64 {
    v[0].abs().hypot(v[1]).hypot(v[2])
}

fn projected_size(direction: V3, magnitude: V3) -> f64 {
    dot(direction.map(f64::abs), magnitude.map(f64::abs))
}

struct Apart {
    f: Vec<f64>,
    size: Vec<f64>,
    scale: Vec<f64>,
}

impl Sums<'_> {
    // `apart` sums on its own, so a larger need summed before it cannot round it away.
    fn adding(&mut self, apart: Option<&mut Apart>, add: impl FnOnce(&mut Sums)) {
        let Some(apart) = apart else { return add(self) };
        let n = self.f.len();
        let (mut f, mut scale) = (vec![0.0; n], vec![0.0; n]);
        add(&mut Sums { f: &mut f, scale: &mut scale, gm: &mut *self.gm, heft: self.heft.as_deref_mut(), wr: &mut *self.wr, gv: self.gv });
        for k in 0..n {
            self.f[k] += f[k];
            self.scale[k] += scale[k];
        }
        for k in 0..apart.f.len() {
            apart.f[k] += f[k];
            apart.size[k] = add_up(apart.size[k], f[k].abs());
            apart.scale[k] = add_up(apart.scale[k], scale[k]);
        }
    }

    fn react(&mut self, of: &[usize], x: V3, force: V3, torque: V3, size: (f64, f64)) {
        if of.is_empty() {
            return;
        }
        let moment = cross(x, force);
        // A force at the origin moves no moment there, even if its size is infinite.
        let moment_size = size.1 + times_up(size_of(x), size.0);
        for &r in of {
            let w = &mut self.wr[r];
            for k in 0..3 {
                w.force[k] += force[k];
                w.moment[k] += torque[k] + moment[k];
            }
            w.noise.0 += size.0;
            w.noise.1 += moment_size;
        }
    }

    fn point(&mut self, mass: f64, x: V3, a: V3, dq: &[(usize, V3)], of: &[usize]) {
        let force: V3 = std::array::from_fn(|k| 1e-6 * mass * (a[k] - self.gv[k]));
        let size = 1e-6 * mass * (size_of(a) + size_of(self.gv));
        for &(k, jv) in dq {
            self.f[k] += dot(jv, force);
            self.scale[k] += 1e-6 * mass * projected_size(jv, std::array::from_fn(|i| a[i].abs() + self.gv[i].abs()));
            for &(l, kv) in dq {
                self.gm[k][l] += mass * dot(jv, kv);
            }
            if let Some(h) = self.heft.as_deref_mut() {
                h[k] += mass * dot(jv, jv);
            }
        }
        self.react(of, x, force, [0.0; 3], (size, 0.0));
    }

    fn held(&mut self, mass: f64, x: V3, a: V3, on: &[(usize, f64)]) {
        let force: V3 = std::array::from_fn(|k| 1e-6 * mass * (a[k] - self.gv[k]));
        let size = 1e-6 * mass * (size_of(a) + size_of(self.gv));
        for &(r, w) in on {
            self.react(&[r], x, force.map(|f| w * f), [0.0; 3], (w.abs() * size, 0.0));
        }
    }

    fn load(&mut self, force: V3, torque: V3, x: V3, dq: &[(usize, V3, V3)], of: &[usize]) {
        for &(k, jv, jw) in dq {
            self.f[k] -= dot(jv, force) + dot(jw, torque);
            self.scale[k] += projected_size(jv, force) + projected_size(jw, torque);
        }
        self.react(of, x, force.map(|v| -v), torque.map(|v| -v), (size_of(force), size_of(torque)));
    }

    fn rigid(&mut self, posed: &Posed, mass: f64, c: V3, inertia: &M3, of: &[usize]) {
        let Posed { r, rd, rdd, pdd, w, .. } = posed;
        let (x, a, force) = posed.moving(mass, c, self.gv);
        let partial: Vec<_> = posed.partials(c).collect();
        let (iw, torque) = posed.turning(inertia);
        let (w, al) = (*w, posed.al);
        let diagonal = (0..3).map(|i| iw[i][i].abs()).sum::<f64>();
        let big = iw.iter().flatten().fold(0.0f64, |s, x| s.hypot(*x));
        let size = (1e-6 * mass * (size_of(a) + size_of(self.gv)), 1e-6 * big * (size_of(al) + size_of(w) * size_of(w)));
        // A steady spin's alpha cancels inside R'' R^T + R' R'^T: keep the products' magnitudes before it does.
        let al_terms = std::array::from_fn(|i| {
            let (j, k) = ((i + 1) % 3, (i + 2) % 3);
            0.5 * (projected_size(rdd[j], r[k]) + projected_size(rdd[k], r[j])) + projected_size(rd[j], rd[k])
        });
        let force_terms = std::array::from_fn(|i| 1e-6 * mass * (projected_size(rdd[i], c) + pdd[i].abs() + self.gv[i].abs()));
        let angular = iw.map(|row| projected_size(row, al_terms));
        let momentum = iw.map(|row| projected_size(row, w));
        let torque_terms = std::array::from_fn(|i| {
            let (j, k) = ((i + 1) % 3, (i + 2) % 3);
            1e-6 * (angular[i] + w[j].abs() * momentum[k] + w[k].abs() * momentum[j])
        });
        let turned: Vec<V3> = partial.iter().map(|(_, _, kw)| mv(&iw, kw)).collect();
        for &(k, jv, jw) in &partial {
            self.f[k] += dot(jv, force) + dot(jw, torque);
            self.scale[k] += projected_size(jv, force_terms) + projected_size(jw, torque_terms);
            for (&(l, kv, _), iwkw) in partial.iter().zip(&turned) {
                self.gm[k][l] += mass * dot(jv, kv) + dot(jw, *iwkw);
            }
            if let Some(h) = self.heft.as_deref_mut() {
                h[k] += mass * dot(jv, jv) + dot(jw, jw) * diagonal;
            }
        }
        self.react(of, x, force, torque, size);
    }
}

struct Posed<'a> {
    r: M3,
    rd: M3,
    rt: M3,
    rdd: M3,
    pdd: V3,
    p: &'a [f64],
    w: V3,
    al: V3,
    partial: Vec<(usize, M3, V3, V3)>,
}

impl<'a> Posed<'a> {
    fn new(r: &[f64], dr: &[f64], p: &'a [f64], dt2: &[f64], dq: &[(usize, [f64; 12])]) -> Self {
        let (r, rd) = (rot(r), rot(dr));
        let (rdd, pdd) = split(dt2);
        let rt = tr(&r);
        let w = vee(&mul(&rd, &rt));
        let al = {
            let (x, y) = (mul(&rdd, &rt), mul(&rd, &tr(&rd)));
            vee(&std::array::from_fn(|i| std::array::from_fn(|j| x[i][j] + y[i][j])))
        };
        let partial = dq
            .iter()
            .map(|(k, d)| {
                let (dr, dp) = split(d);
                (*k, dr, dp, vee(&mul(&dr, &rt)))
            })
            .collect();
        Posed { r, rd, rt, rdd, pdd, p, w, al, partial }
    }

    fn moving(&self, mass: f64, c: V3, gv: V3) -> (V3, V3, V3) {
        let Posed { r, rdd, pdd, p, .. } = self;
        let (rc, rddc) = (mv(r, &c), mv(rdd, &c));
        let x: V3 = std::array::from_fn(|k| rc[k] + p[k]);
        let a: V3 = std::array::from_fn(|k| rddc[k] + pdd[k]);
        let force: V3 = std::array::from_fn(|k| 1e-6 * mass * (a[k] - gv[k]));
        (x, a, force)
    }

    fn partials(&self, c: V3) -> impl Iterator<Item = (usize, V3, V3)> + '_ {
        self.partial.iter().map(move |&(k, dr, dp, jw)| {
            let drc = mv(&dr, &c);
            (k, std::array::from_fn(|i| drc[i] + dp[i]), jw)
        })
    }

    fn turning(&self, inertia: &M3) -> (M3, V3) {
        let Posed { r, rt, w, al, .. } = self;
        let iw = mul(&mul(r, inertia), rt);
        let spin = cross(*w, mv(&iw, w));
        let ial = mv(&iw, al);
        (iw, std::array::from_fn(|k| 1e-6 * (ial[k] + spin[k])))
    }

    fn still(&self) -> bool {
        #[cfg(test)]
        if crate::tests::FULL.get() {
            return false;
        }
        self.w == [0.0; 3] && self.al == [0.0; 3]
    }

    // Sums::rigid's effort and wrench for this body alone, to the bit. A still body's torque where its
    // inertia turns finite is skipped: Sums::rigid's is then a 0 of either sign, summed onto +0 alike.
    fn alone(&self, mass: f64, c: V3, inertia: &M3, gv: V3, f: &mut [f64]) -> (V3, V3) {
        let (x, _, force) = self.moving(mass, c, gv);
        let torque = if self.still() && inertia_turns(inertia) { [0.0; 3] } else { self.turning(inertia).1 };
        for (k, jv, jw) in self.partials(c) {
            f[k] += dot(jv, force) + dot(jw, torque);
        }
        let moment = cross(x, force);
        // `0.0 +`: as Sums::react sums onto a +0 wrench.
        (std::array::from_fn(|k| 0.0 + force[k]), std::array::from_fn(|k| 0.0 + (torque[k] + moment[k])))
    }
}

// R I R^T entries are sums of nine of I's, each times at most 1: finite where every |I| <= 1e300.
fn inertia_turns(inertia: &M3) -> bool {
    inertia.iter().flatten().all(|x| x.abs() <= 1e300)
}

// Gauss-Legendre on -1..1: 2 nodes integrate a line's quadratic exactly; 4 an arc's degree-2 trig terms
// over a quarter turn to 5e-6.
const GAUSS2: [(f64, f64); 2] = [(-0.5773502691896257, 1.0), (0.5773502691896257, 1.0)];
const GAUSS4: [(f64, f64); 4] =
    [(-0.8611363115940526, 0.3478548451374538), (-0.3399810435848563, 0.6521451548625461), (0.3399810435848563, 0.6521451548625461), (0.8611363115940526, 0.3478548451374538)];

struct Placed {
    r: [f64; 9],
    p: V3,
    dq: Vec<(usize, [f64; 12])>,
    dr: [f64; 9],
    dt2: [f64; 12],
}

impl Model {
    fn placed(&self, b: &super::Body, ctx: &Ctx, frames: &[(V3, V3, bool)]) -> Placed {
        let at_ctx = |e: &Num| e.at(ctx);
        let at = &b.at;
        let (r, p) = (at.r.each_ref().map(at_ctx), at.p.each_ref().map(at_ctx));
        let dq =
            at.dq.iter().map(|(k, d)| (*k, d.each_ref().map(at_ctx))).chain(b.released.iter().map(|&i| (self.coords.len() + i, self.unit_motion(frames, i, &r, &p)))).collect();
        Placed { r, p, dq, dr: at.dr.each_ref().map(at_ctx), dt2: at.dt2.each_ref().map(at_ctx) }
    }

    pub(crate) fn mass_sources(&self, t: f64, q: &[[f64; 3]], released: &[f64]) -> Result<Vec<Vec<f64>>, String> {
        let ctx = self.near_ctx(t, q)?;
        let nq = self.coords.len();
        let n = nq + released.len();
        let gv = self.gravity.map(|x| 1000.0 * x);
        let frames = self.spring_frames(&ctx);
        let row = |f: &[f64], scale: &[f64], gm: &[Vec<f64>], k: usize| -> (f64, f64) {
            let terms = released.iter().enumerate().map(|(j, a)| 1e-6 * gm[k][nq + j] * a);
            (f[k] + terms.clone().sum::<f64>(), ROUNDING * (scale[k] + terms.map(f64::abs).sum::<f64>()))
        };
        let mut out = Vec::new();
        for b in self.bodies.iter().filter(|b| !b.measure.is_empty() || b.unknown != [0.0; 2]) {
            let Placed { r, p, dq, dr, dt2 } = self.placed(b, &ctx, &frames);
            let posed = Posed::new(&r, &dr, &p, &dt2, &dq);
            // A change within 16 roundings is none, as simulate::forces holds the accelerations' residual.
            let alone = |mass: f64, c: V3, inertia: &M3| -> Vec<(f64, f64)> {
                let (mut f, mut scale, mut gm) = (vec![0.0; n], vec![0.0; n], vec![vec![0.0; n]; n]);
                let mut wr = [Wrench { force: [0.0; 3], moment: [0.0; 3], frame: [0.0; 12], noise: (0.0, 0.0) }];
                Sums { f: &mut f, scale: &mut scale, gm: &mut gm, heft: None, wr: &mut wr, gv }.rigid(&posed, mass, c, inertia, &[0]);
                (0..n).map(|k| row(&f, &scale, &gm, k)).collect()
            };
            let base = alone(b.mass, b.center, &b.inertia);
            let change =
                |moved: Vec<(f64, f64)>| -> Vec<f64> { moved.iter().zip(&base).map(|(x, y)| if (x.0 - y.0).abs() <= 16.0 * x.1.max(y.1) { 0.0 } else { x.0 - y.0 }).collect() };
            for (dm, dc, di) in &b.measure {
                if !dm.is_finite() {
                    out.push((0..n).map(|k| if dq.iter().any(|d| d.0 == k) { f64::INFINITY } else { 0.0 }).collect());
                    continue;
                }
                out.push(change(alone(b.mass + dm, std::array::from_fn(|k| b.center[k] + dc[k]), &std::array::from_fn(|i| std::array::from_fn(|j| b.inertia[i][j] + di[i][j])))));
            }
            if let Some((_, (_, u))) = b.spin.filter(|_| b.unknown != [0.0; 2] && b.mass > 0.0) {
                let u = u.map(|x| x / norm(u));
                let least = (0..3).min_by(|&i, &j| u[i].abs().total_cmp(&u[j].abs())).expect("an axis");
                let a = cross(u, std::array::from_fn(|k| f64::from(u8::from(k == least))));
                let a = a.map(|x| x / norm(a));
                let w = cross(u, a);
                let [first, second] = b.unknown;
                let pair = |x: V3, y: V3| -> M3 { std::array::from_fn(|i| std::array::from_fn(|j| second * (x[i] * y[j] + y[i] * x[j]))) };
                let off = |e: V3| -> V3 { std::array::from_fn(|k| b.center[k] + first / b.mass * e[k]) };
                let plus = |d: M3| -> M3 { std::array::from_fn(|i| std::array::from_fn(|j| b.inertia[i][j] + d[i][j])) };
                let flat: M3 = std::array::from_fn(|i| std::array::from_fn(|j| second * (a[i] * a[j] - w[i] * w[j])));
                let departed = [alone(b.mass, off(a), &b.inertia), alone(b.mass, off(w), &b.inertia)]
                    .into_iter()
                    .chain([pair(a, u), pair(w, u), flat, pair(a, w)].map(|d| alone(b.mass, b.center, &plus(d))));
                out.extend(departed.map(change));
            }
        }
        for s in self.strips.iter().filter(|s| s.err != 0.0) {
            let err = known_err(s);
            let (f, scale, gm, _) = self.carried_alone(s, &ctx, n, gv);
            out.push(
                (0..n)
                    .map(|k| {
                        let (x, rounding) = row(&f, &scale, &gm, k);
                        if x.abs() <= 16.0 * rounding { 0.0 } else { by(err, x) }
                    })
                    .collect(),
            );
        }
        Ok(out)
    }

    fn carry(&self, s: &Strip, ctx: &Ctx, mass: f64, sums: &mut Sums) {
        let v3 = |n: &[Num; 3]| -> V3 { n.each_ref().map(|e| e.at(ctx)) };
        let (shift, length, total) = (s.shift.at(ctx), s.length.at(ctx), s.total.at(ctx));
        let n = s.pieces.len();
        let turns = if s.closed && total > 0.0 { (shift / total).floor() as i64..=((shift + length) / total).floor() as i64 } else { 0..=0 };
        for i in 0..n {
            let len = s.lengths[i].at(ctx);
            if len <= 0.0 {
                continue;
            }
            let (mut pts, mut ws) = (Vec::new(), Vec::new());
            for turn in turns.clone() {
                let start = s.starts[i].at(ctx) + turn as f64 * total;
                let lo = if !s.closed && i == 0 { f64::NEG_INFINITY } else { start };
                let hi = if !s.closed && i + 1 == n { f64::INFINITY } else { start + len };
                let (a, b) = (lo.max(shift), hi.min(shift + length));
                if !(b > a) {
                    continue;
                }
                let (rule, parts): (&[(f64, f64)], usize) = match &s.sweeps[i] {
                    None => (&GAUSS2, 1),
                    Some(sw) => (&GAUSS4, ((b - a) * sw.at(ctx).abs() / len / std::f64::consts::FRAC_PI_2).ceil().max(1.0) as usize),
                };
                let h = (b - a) / parts as f64;
                for part in 0..parts {
                    let mid = a + h * (part as f64 + 0.5);
                    for &(node, weight) in rule {
                        pts.push([mid + 0.5 * h * node - start, 0.0, 0.0]);
                        ws.push(0.5 * h * weight);
                    }
                }
            }
            if pts.is_empty() {
                continue;
            }
            let p = &s.pieces[i];
            let mut col = Vec::new();
            let mut at = |n: &[Num; 3]| -> Vec<V3> {
                let mut out = vec![[0.0; 3]; pts.len()];
                for (k, e) in n.iter().enumerate() {
                    e.at_points(ctx, &pts, &mut col);
                    for (o, v) in out.iter_mut().zip(&col) {
                        o[k] = *v;
                    }
                }
                out
            };
            let (pos, acc) = (at(&p.pos), at(&p.acc));
            let dq: Vec<(usize, Vec<V3>)> = p.dq.iter().map(|(k, d)| (*k, at(d))).collect();
            for (j, w) in ws.iter().enumerate() {
                let dq: Vec<(usize, V3)> = dq.iter().map(|(k, d)| (*k, d[j])).collect();
                sums.point(w * mass, pos[j], acc[j], &dq, &s.of);
            }
            if let Some(&rides) = s.on.get(i) {
                let nr = sums.wr.len();
                let on = |c: &Coupled, e: usize, x: f64| -> Vec<(usize, f64)> { (0..nr).filter(|&r| c.carries[r][e] && !s.of.contains(&r)).map(|r| (r, x)).collect() };
                for (j, w) in ws.iter().enumerate() {
                    match rides {
                        Rides::Span(c, l) => {
                            let c = &self.couplings[c];
                            let (q, u, _, len) = &c.lines[l];
                            let (q, u, len) = (v3(q), v3(u), len.at(ctx));
                            let n = norm(u);
                            let along = (0..3).map(|k| (pos[j][k] - q[k]) * u[k] / n).sum::<f64>() / len;
                            if (0.0..=1.0).contains(&along) {
                                let a_end: V3 = std::array::from_fn(|k| q[k] + u[k] / n * len);
                                sums.held(w * mass, a_end, acc[j], &on(c, 0, along));
                                sums.held(w * mass, q, acc[j], &on(c, 1, 1.0 - along));
                            } else {
                                sums.held(w * mass, pos[j], acc[j], &on(c, usize::from(along < 0.0), 1.0));
                            }
                        }
                        Rides::Wrap(c, _, e) => sums.held(w * mass, pos[j], acc[j], &on(&self.couplings[c], e, 1.0)),
                    }
                }
            }
        }
    }

    fn carried_alone(&self, s: &Strip, ctx: &Ctx, n: usize, gv: V3) -> (Vec<f64>, Vec<f64>, Vec<Vec<f64>>, Vec<Wrench>) {
        let (mut f, mut scale, mut gm) = (vec![0.0; n], vec![0.0; n], vec![vec![0.0; n]; n]);
        let mut wr: Vec<Wrench> = self.reactions.iter().map(|_| Wrench { force: [0.0; 3], moment: [0.0; 3], frame: [0.0; 12], noise: (0.0, 0.0) }).collect();
        self.carry(s, ctx, 1.0, &mut Sums { f: &mut f, scale: &mut scale, gm: &mut gm, heft: None, wr: &mut wr, gv });
        (f, scale, gm, wr)
    }

    pub fn at_once(&self, t: f64) -> Moment {
        self.compute(t, &vec![false; self.groups.len()])
    }

    pub fn at(&self, t: f64) -> Arc<Moment> {
        self.moment(t, &vec![false; self.groups.len()])
    }

    pub(super) fn moment(&self, t: f64, rest: &[bool]) -> Arc<Moment> {
        let key = (t.to_bits(), rest.to_vec());
        if let Some(m) = self.moments.lock().unwrap().get(&key) {
            return m.clone();
        }
        let mut m = self.compute(t, rest);
        let ctx = Ctx::new(t, self.params.clone());
        let coupled = match self.balances.is_empty() {
            true => vec![0.0; self.coords.len()],
            false => {
                let reach = self.spread(&m, &self.departures(&[], &ctx, &ctx));
                let passing = m.may_pass(&reach);
                m.lossless.extend(passing);
                reach.f
            }
        };
        let unknown: Vec<f64> = self.unknown_moves(&ctx).iter().zip(&coupled).map(|(x, y)| x + y).collect();
        if unknown.iter().any(|b| *b != 0.0) && m.pm.iter().all(|p| p.len() == unknown.len()) {
            m.set_coordinate_band(m.bound_f.iter().zip(&unknown).map(|(x, y)| x + y).collect());
        }
        let m = Arc::new(m);
        self.moments.lock().unwrap().insert(key, m.clone());
        m
    }

    fn compute(&self, t: f64, rest: &[bool]) -> Moment {
        self.compute_in(t, self.ctx(t), rest)
    }

    pub(super) fn compute_in(&self, t: f64, ctx: Result<Ctx, String>, rest: &[bool]) -> Moment {
        let nq = self.coords.len();
        let nr = self.springs.as_ref().map_or(0, |s| s.joints.len());
        let ctx = match ctx {
            Ok(ctx) => ctx,
            Err(why) => {
                let (na, nan) = (self.actuators.len(), f64::NAN);
                return Moment {
                    t,
                    q: vec![[nan; 3]; nq],
                    f: vec![nan; nq],
                    unpowered: vec![None; nq],
                    effort: vec![nan; na],
                    rate: vec![nan; na],
                    lo: vec![nan; na],
                    hi: vec![nan; na],
                    reflected: vec![nan; na],
                    noise_f: vec![0.0; nq],
                    noise: vec![0.0; na],
                    pm: vec![vec![0.0; nq]; na],
                    bound_f: vec![0.0; nq],
                    bound: vec![0.0; na],
                    mass: vec![0.0; na],
                    mass_w: vec![Vec::new(); self.reactions.len()],
                    mass_t: Vec::new(),
                    uncovered: vec![vec![0.0; nq]; nq],
                    bound_u: vec![0.0; nq],
                    reactions: self.reactions.iter().map(|_| Wrench { force: [nan; 3], moment: [nan; 3], frame: [nan; 12], noise: (0.0, 0.0) }).collect(),
                    tensions: Vec::new(),
                    tension_noise: Vec::new(),
                    tension_scale: Vec::new(),
                    reach: Vec::new(),
                    rounding_reach: Default::default(),
                    fixed: Vec::new(),
                    tension_modes: 0,
                    frictions: Vec::new(),
                    coupling: None,
                    lossless: Vec::new(),
                    idle: Vec::new(),
                    loss_bound: vec![0.0; na],
                    f_ideal: vec![nan; nq],
                    apart: vec![nan; nq],
                    worst: vec![0.0; na],
                    bm: vec![vec![nan; nq]; na],
                    sites: Vec::new(),
                    gm: vec![vec![nan; nq + nr]; nq + nr],
                    heft: vec![nan; nq + nr],
                    command: vec![None; na],
                    fr: vec![nan; nr],
                    noise_r: vec![0.0; nr],
                    springs: None,
                    unsolved: Some(why),
                };
            }
        };
        let gv = self.gravity.map(|x| 1000.0 * x);
        let n = nq + nr;
        let frames = self.spring_frames(&ctx);
        let mut carried = vec![0.0; nr];
        let mut f = vec![0.0; n];
        // |J| |F|: a dot product of orthogonal vectors rounds to 1e-16 of that, not 0.
        let mut scale = vec![0.0; n];
        let mut gm = vec![vec![0.0; n]; n];
        let mut heft = vec![0.0; n];
        let vals = |n: &[Num]| -> Vec<f64> { n.iter().map(|e| e.at(&ctx)).collect() };
        let v3 = |n: &[Num; 3]| -> V3 { n.each_ref().map(|e| e.at(&ctx)) };
        let mut reactions: Vec<Wrench> =
            self.reactions.iter().map(|r| Wrench { force: [0.0; 3], moment: [0.0; 3], frame: std::array::from_fn(|k| r.frame[k].at(&ctx)), noise: (0.0, 0.0) }).collect();
        let mut sums = Sums { f: &mut f, scale: &mut scale, gm: &mut gm, heft: Some(&mut heft), wr: &mut reactions, gv };
        let mut apart = Apart { f: vec![0.0; nq], size: vec![0.0; nq], scale: vec![0.0; nq] };
        let mut mass_f = vec![0.0; nq];
        let mut mass_apart = vec![0.0; nq];
        let mut changes: Vec<Vec<(usize, V3, V3)>> = Vec::new();
        let (mut base_f, mut moved_f) = (vec![0.0; n], vec![0.0; n]);
        for b in &self.bodies {
            let round = |mass: f64, c: V3, inertia: &M3| match b.spin {
                Some((g, axis)) if rest[g] => about_axis(mass, c, inertia, axis),
                _ => (c, *inertia),
            };
            let (c, inertia) = round(b.mass, b.center, &b.inertia);
            let Placed { r, p: pp, dq, dr, dt2 } = self.placed(b, &ctx, &frames);
            for &i in &b.released {
                carried[i] += b.mass;
            }
            let posed = Posed::new(&r, &dr, &pp, &dt2, &dq);
            sums.adding(b.apart.then_some(&mut apart), |sums| sums.rigid(&posed, b.mass, c, &inertia, &b.of));
            if !b.measure.is_empty() {
                let mut along: Vec<usize> = dq.iter().map(|d| d.0).filter(|&k| k < nq).collect();
                along.sort_unstable();
                along.dedup();
                base_f.fill(0.0);
                let base = posed.alone(b.mass, c, &inertia, gv, &mut base_f);
                // Still: every measure moving the inertia alone gives the same numbers, so the first stands for all.
                let still = posed.still() && inertia_turns(&inertia);
                let mut inertia_alone = false;
                for (dm, dc, di) in &b.measure {
                    if !dm.is_finite() || !dc.iter().chain(di.iter().flatten()).all(|x| x.is_finite()) {
                        for &(k, _) in dq.iter().filter(|(k, _)| *k < nq) {
                            mass_f[k] = f64::INFINITY;
                            if b.apart {
                                mass_apart[k] = f64::INFINITY;
                            }
                        }
                        changes.push(b.of.iter().map(|&r| (r, [f64::INFINITY; 3], [f64::INFINITY; 3])).collect());
                        continue;
                    }
                    let (c, inertia) =
                        round(b.mass + dm, std::array::from_fn(|k| b.center[k] + dc[k]), &std::array::from_fn(|i| std::array::from_fn(|j| b.inertia[i][j] + di[i][j])));
                    if still && *dm == 0.0 && *dc == [0.0; 3] && inertia_turns(&inertia) {
                        if inertia_alone {
                            continue;
                        }
                        inertia_alone = true;
                    }
                    moved_f.fill(0.0);
                    let (force, moment) = posed.alone(b.mass + dm, c, &inertia, gv, &mut moved_f);
                    for &k in &along {
                        let d = mag(sub_o(I::point(moved_f[k]), I::point(base_f[k])));
                        mass_f[k] = add_up(mass_f[k], d);
                        if b.apart {
                            mass_apart[k] = add_up(mass_apart[k], d);
                        }
                    }
                    let gap = |a: V3, b: V3| -> V3 { std::array::from_fn(|k| a[k] - b[k]) };
                    changes.push(b.of.iter().map(|&r| (r, gap(force, base.0), gap(moment, base.1))).collect());
                }
            }
        }
        // A load's point partial velocity: dR R^T (x - T) + dT.
        for l in &self.loads {
            let x: V3 = std::array::from_fn(|k| l.at[k].at(&ctx));
            let (force, torque) = (v3(&l.force), v3(&l.torque));
            let on = vals(&l.on);
            let (ro, o) = split(&on);
            let arm: V3 = std::array::from_fn(|k| x[k] - o[k]);
            let mut partials: Vec<(usize, Vec<f64>)> = l.dq.iter().map(|(k, d)| (*k, vals(d))).collect();
            partials.extend(l.released.iter().map(|&i| (nq + i, self.unit_motion(&frames, i, &on[..9], &on[9..]).to_vec())));
            let dq: Vec<(usize, V3, V3)> = partials
                .iter()
                .map(|(k, d)| {
                    let (dr, dp) = split(d);
                    let w = mul(&dr, &tr(&ro));
                    (*k, std::array::from_fn(|i| mv(&w, &arm)[i] + dp[i]), vee(&w))
                })
                .collect();
            sums.adding(l.apart.then_some(&mut apart), |sums| sums.load(force, torque, x, &dq, &l.of));
        }
        for s in &self.strips {
            sums.adding(s.apart.then_some(&mut apart), |sums| self.carry(s, &ctx, s.mass, sums));
            if s.err != 0.0 {
                let err = known_err(s);
                let (f, _, _, wr) = self.carried_alone(s, &ctx, n, gv);
                for (k, y) in f[..nq].iter().enumerate() {
                    let d = by(err, *y).abs();
                    mass_f[k] = add_up(mass_f[k], d);
                    if s.apart {
                        mass_apart[k] = add_up(mass_apart[k], d);
                    }
                }
                changes.push(
                    wr.iter()
                        .enumerate()
                        .filter(|(_, w)| w.force != [0.0; 3] || w.moment != [0.0; 3])
                        .map(|(r, w)| (r, w.force.map(|x| by(err, x)), w.moment.map(|x| by(err, x))))
                        .collect(),
                );
            }
        }
        let fr = f.split_off(nq);
        let noise_r: Vec<f64> = scale.split_off(nq).iter().map(|s| ROUNDING * s).collect();
        let springs = self.springs.as_ref().map(|_| Arc::new(self.springs_at(&ctx, &frames, carried)));
        let f_ideal = f.clone();
        let mut frictions = Vec::new();
        let (mut tension_noise, mut tension_scale) = (Vec::new(), Vec::new());
        let mut mass_t = Vec::new();
        let mut rounded = vec![0.0; nq];
        let (mut reach, mut unmoved, mut tension_modes, mut idle, mut pushed) = (Vec::new(), Vec::new(), 0, Vec::new(), Vec::new());
        let mut rounding_reach = Default::default();
        let (tensions, coupling, mut lossless, sites) = self.couple(
            &ctx,
            &mut reactions,
            &mut f,
            &mut scale,
            &mut rounded,
            &mut mass_f,
            &mut frictions,
            &mut tension_noise,
            &mut tension_scale,
            &mut changes,
            &mut mass_t,
            &mut reach,
            &mut rounding_reach,
            &mut unmoved,
            &mut tension_modes,
            &mut idle,
            &mut pushed,
        );
        let coupling = coupling.or_else(|| self.belts_off(&ctx));
        for c in self.idle_apart(&idle, &[&apart.size, &apart.scale, &mass_apart]) {
            if !lossless.contains(&c) {
                lossless.push(c);
            }
        }
        // B^T tau = f by least squares of least sum (tau / span)^2: with C = W B, tau = W C (C^T C)^+ f = P f.
        let na = self.actuators.len();
        let at = |n: &Num| n.at(&ctx);
        let (lo, hi): (Vec<f64>, Vec<f64>) = self.actuators.iter().map(|a| (at(&a.lo), at(&a.hi))).unzip();
        let span: Vec<f64> = (0..na).map(|a| 0.5 * hi[a] - 0.5 * lo[a]).collect();
        let bm: Vec<Vec<f64>> = self
            .actuators
            .iter()
            .map(|a| {
                let s = if a.turn { std::f64::consts::PI / 180.0 } else { 1.0 };
                a.along.iter().map(|x| s * x.at(&ctx)).collect()
            })
            .collect();
        let fixed: Vec<_> = (0..na).map(|a| if lo[a] == hi[a] { lo[a] } else { 0.0 }).collect();
        let (pm, offset) = effort_split(&bm, &span, &fixed, nq);
        let simulated = |a: usize| {
            let moved: Vec<usize> = (0..nq).filter(|&k| bm[a][k] != 0.0).collect();
            !moved.is_empty() && moved.iter().all(|k| self.simulated.iter().any(|s| s.0 == *k))
        };
        let effort: Vec<f64> = (0..na)
            .map(|a| match &self.actuators[a] {
                act if act.coupled.is_empty() => f64::NAN,
                act if simulated(a) => act.command.as_ref().map_or(0.0, |c| at(c).max(lo[a]).min(hi[a])),
                _ => offset[a] + dot_n(&pm[a], &f),
            })
            .collect();
        let noise_f: Vec<f64> = scale.iter().map(|s| mul_up(ROUNDING, *s)).collect();
        let carried = |a: usize, k: usize, by: f64| times_up(pm[a][k].abs(), by);
        let noise: Vec<f64> = (0..na).map(|a| (0..nq).fold(0.0, |s, k| add_up(s, carried(a, k, add_up(noise_f[k], rounded[k]))))).collect();
        // A simulated coordinate's residual is read to its own sums' rounding (drives cancelling along k).
        let own: Vec<f64> = (0..na).map(|a| (0..nq).fold(0.0, |s, k| add_up(s, carried(a, k, noise_f[k])))).collect();
        let unpowered = (0..nq)
            .map(|k| {
                let (supplied, rounding) = (0..na)
                    .filter(|&a| bm[a][k] != 0.0)
                    .map(|a| (bm[a][k] * effort[a], bm[a][k].abs() * (own[a] + ROUNDING * effort[a].abs())))
                    .fold((0.0, noise_f[k]), |(s, n), (x, e)| (s + x, n + e));
                let r = f[k] - supplied;
                (self.needs_drive(k) && !(r.abs() <= rounding)).then_some(r)
            })
            .collect();
        let uncovered = (0..nq)
            .map(|k| (0..nq).map(|l| (f64::from(u8::from(k == l)) - (0..na).filter(|&a| bm[a][k] != 0.0).map(|a| bm[a][k] * pm[a][l]).sum::<f64>()).abs()).collect())
            .collect();
        // Reflected inertia: B^+ = (B^T B)^+ B^T.
        let unit_shares = effort_split(&bm, &vec![1.0; na], &vec![0.0; na], nq).0;
        let reflected = (0..na).map(|a| (0..nq).map(|k| (0..nq).map(|l| pm[a][k] * gm[k][l] * unit_shares[a][l]).sum::<f64>()).sum()).collect();
        let worst: Vec<f64> = (0..na)
            .map(|a| {
                let act = &self.actuators[a];
                let moving = |s: &super::Site| act.coupled.iter().any(|&k| s.weights[k] != 0.0);
                sub_o(I::point(compound_sites(&sites, moving)), I::point(1.0)).hi
            })
            .collect();
        let loss_bound = (0..na).map(|a| worst[a] * unfed_need(&pm[a], &apart.f, &sites, None)).collect();
        let mut mass_w: Vec<Vec<(V3, V3)>> = vec![Vec::new(); self.reactions.len()];
        for ch in &changes {
            let mut each: Vec<(usize, V3, V3)> = Vec::new();
            for &(r, df, dm) in ch {
                match each.iter_mut().find(|e| e.0 == r) {
                    Some(e) => (0..3).for_each(|k| (e.1[k], e.2[k]) = (e.1[k] + df[k], e.2[k] + dm[k])),
                    None => each.push((r, df, dm)),
                }
            }
            for (r, df, dm) in each {
                mass_w[r].push((df, dm));
            }
        }
        let pushing = |c: usize| pushed.contains(&self.trains[c]);
        for (r, w) in mass_w.iter_mut().enumerate() {
            if (0..self.couplings.len()).any(|c| pushing(c) && self.reaches(c, r)) {
                *w = vec![([f64::INFINITY; 3], [f64::INFINITY; 3])];
            }
        }
        let refused = |a: usize| {
            self.couplings
                .iter()
                .enumerate()
                .any(|(c, k)| pushing(c) && k.moves(&self.actuators[a].coupled) && k.efficiency.as_ref().is_none_or(|(e, b)| e.at(&ctx) != 1.0 || b.at(&ctx) != 1.0))
        };
        let mass = (0..na)
            .map(|a| match simulated(a) {
                true => 0.0,
                false if refused(a) => f64::INFINITY,
                false => {
                    let direct = (0..nq).fold(0.0, |s, k| add_up(s, times_up(pm[a][k].abs(), mass_f[k])));
                    let apart = times_up(worst[a], (0..nq).fold(0.0, |s, k| add_up(s, times_up(pm[a][k].abs(), mass_apart[k]))));
                    add_up(direct, apart)
                }
            })
            .collect();
        Moment {
            t,
            q: self.coords.iter().map(|c| [at(&c.q), at(&c.dq), at(&c.ddq)]).collect(),
            f,
            unpowered,
            rate: self.actuators.iter().map(|a| at(&a.rate)).collect(),
            lo,
            hi,
            effort,
            reflected,
            noise_f,
            noise,
            pm,
            bound_f: vec![0.0; nq],
            bound: vec![0.0; na],
            mass,
            mass_w,
            mass_t,
            loss_bound,
            uncovered,
            bound_u: vec![0.0; nq],
            reactions: reactions.into_iter().map(|w| Wrench { noise: (times_up(ROUNDING, w.noise.0), times_up(ROUNDING, w.noise.1)), ..w }).collect(),
            tensions,
            tension_noise,
            tension_scale,
            reach,
            rounding_reach,
            fixed: unmoved,
            tension_modes,
            frictions,
            coupling,
            lossless,
            idle,
            f_ideal,
            apart: apart.f,
            worst,
            bm,
            sites,
            command: self.actuators.iter().map(|a| a.command.as_ref().map(at)).collect(),
            gm,
            heft,
            fr,
            noise_r,
            springs,
            unsolved: None,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::{M3, Posed, Sums, V3, Wrench};

    // Still, every inertia gives the same numbers: a measure moving the inertia alone moves none.
    #[test]
    fn a_body_alone_is_its_rigid_share_to_the_bit() {
        let mut seed = 0x9e37_79b9_7f4a_7c15u64;
        let mut next = move |scale: f64| {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            scale * ((seed >> 11) as f64 / (1u64 << 53) as f64 - 0.5)
        };
        let bits = |v: &[f64]| v.iter().map(|x| x.to_bits()).collect::<Vec<u64>>();
        for case in 0..500 {
            let size = [1e-3, 1.0, 1e3, 1e6][case % 4];
            let (u, v) = ([next(2.0), next(2.0), next(2.0)], next(6.3));
            let n = (u[0] * u[0] + u[1] * u[1] + u[2] * u[2]).sqrt();
            let u = u.map(|x| x / n);
            let (s, c) = v.sin_cos();
            let r: Vec<f64> = (0..9)
                .map(|e| (e / 3, e % 3))
                .map(|(i, j)| u[i] * u[j] * (1.0 - c) + if i == j { c } else { [0.0, -u[2], u[1], u[2], 0.0, -u[0], -u[1], u[0], 0.0][3 * i + j] * s })
                .collect();
            let dr: Vec<f64> = (0..9).map(|_| next(10.0)).collect();
            let p: Vec<f64> = (0..3).map(|_| next(size)).collect();
            let dt2: Vec<f64> = (0..12).map(|_| next(1e4)).collect();
            let dq: Vec<(usize, [f64; 12])> = (0..1 + case % 4).map(|k| (k, std::array::from_fn(|_| next(2.0)))).collect();
            let mass = next(1e3).abs();
            let centre: V3 = std::array::from_fn(|_| next(size));
            let inertia: M3 = std::array::from_fn(|_| std::array::from_fn(|_| next(size * size)));
            let gv: V3 = [0.0, 0.0, -9810.0];
            let mut measures: Vec<(f64, V3, M3)> = vec![(0.0, [0.0; 3], [[0.0; 3]; 3]), (next(1e2), [0.0; 3], [[0.0; 3]; 3])];
            measures.extend((0..3).map(|k| (0.0, std::array::from_fn(|i| if i == k { next(size) } else { 0.0 }), [[0.0; 3]; 3])));
            for (i, j) in [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)] {
                let x = next(size * size);
                measures.push((0.0, [0.0; 3], std::array::from_fn(|a| std::array::from_fn(|b| if (a, b) == (i, j) || (a, b) == (j, i) { x } else { 0.0 }))));
            }
            measures.push((next(1e2), std::array::from_fn(|_| next(size)), std::array::from_fn(|_| std::array::from_fn(|_| next(size * size)))));
            let still_dt2: Vec<f64> = (0..12).map(|k| if k < 9 { 0.0 } else { dt2[k] }).collect();
            for (dr, dt2, still) in [(&dr[..], &dt2[..], false), (&[0.0; 9][..], &still_dt2[..], true), (&[0.0; 9][..], &dt2[..], false)] {
                let posed = Posed::new(&r, dr, &p, dt2, &dq);
                assert_eq!(posed.still(), still, "case {case}");
                let mut still_alone = None;
                for (dm, dc, di) in &measures {
                    let (mass, centre) = (mass + dm, std::array::from_fn(|k| centre[k] + dc[k]));
                    let inertia: M3 = std::array::from_fn(|i| std::array::from_fn(|j| inertia[i][j] + di[i][j]));
                    let n = 4;
                    let (mut f, mut scale, mut gm) = (vec![0.0; n], vec![0.0; n], vec![vec![0.0; n]; n]);
                    let mut wr = [Wrench { force: [0.0; 3], moment: [0.0; 3], frame: [0.0; 12], noise: (0.0, 0.0) }];
                    Sums { f: &mut f, scale: &mut scale, gm: &mut gm, heft: None, wr: &mut wr, gv }.rigid(&posed, mass, centre, &inertia, &[0]);
                    let mut g = vec![0.0; n];
                    let (force, moment) = posed.alone(mass, centre, &inertia, gv, &mut g);
                    assert_eq!(bits(&f), bits(&g), "case {case} still {still}: effort");
                    assert_eq!(bits(&wr[0].force), bits(&force), "case {case} still {still}: force");
                    assert_eq!(bits(&wr[0].moment), bits(&moment), "case {case} still {still}: moment");
                    if still && *dm == 0.0 && *dc == [0.0; 3] {
                        let alone = (bits(&g), bits(&force), bits(&moment));
                        assert_eq!(*still_alone.get_or_insert(alone.clone()), alone, "case {case}: an inertia moved alone");
                    }
                }
            }
        }
    }
}
