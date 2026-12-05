use super::*;

pub fn sig(x: f64) -> String {
    if !x.is_finite() {
        return "unbounded".into();
    }
    if x == 0.0 {
        return "0".into();
    }
    let digits = 3 - x.abs().log10().floor() as i32;
    let r = if digits > 0 { format!("{:.*}", digits.min(17) as usize, x).parse::<f64>().unwrap_or(x) } else { (x / 10f64.powi(-digits)).round() * 10f64.powi(-digits) };
    if r.abs() < 1e-3 || r.abs() >= 1e9 { format!("{r:e}") } else { format!("{r}") }
}

// Roache GCI on grids h, 2h, 4h: 1.25*|d1|/(2^p - 1) floored at 1.25*|d1|, or 3*max(|d1|,|d2|) for two grids/bounded oscillation.
pub fn grid_error(x: f64, x2: f64, x4: Option<f64>, noise: f64) -> (f64, &'static str) {
    let (e, how) = if !(x.is_finite() && x2.is_finite() && x4.is_none_or(f64::is_finite)) {
        let alike = x == x2 && x4.is_none_or(|x4| x4 == x);
        match (alike, x4) {
            (true, Some(_)) => (0.0, "three grids alike"),
            (true, None) => (0.0, "two grids alike"),
            (false, _) => (f64::INFINITY, "a grid's value infinite where another's is not"),
        }
    } else {
        let d1 = x - x2;
        match x4.map(|x4| x2 - x4) {
            Some(d2) if d1.abs() <= noise && d2.abs() <= noise => (3.0 * d1.abs().max(d2.abs()), "three grids alike within what the solves resolve"),
            Some(d2) if d1.abs() <= noise || d2.abs() <= noise => (3.0 * d1.abs().max(d2.abs()), "three grids, one difference within what the solves resolve"),
            Some(d2) if d1 * d2 > 0.0 && d1.abs() < d2.abs() => {
                let p = (d2 / d1).log2();
                (1.25 * d1.abs() * (1.0f64 / (2f64.powf(p) - 1.0)).max(1.0), "three grids converging")
            }
            Some(d2) if d1 == 0.0 && d2 == 0.0 => (0.0, "three grids alike"),
            Some(d2) if d1 * d2 < 0.0 && d1.abs() > 3.0 * d2.abs() => (f64::INFINITY, "three grids swinging wider"),
            Some(d2) if d1 * d2 < 0.0 => (3.0 * d1.abs().max(d2.abs()), "three grids oscillating"),
            Some(_) => (f64::INFINITY, "three grids moving apart"),
            None => (3.0 * d1.abs(), "two grids"),
        }
    };
    (if noise.is_finite() { e.max(noise) } else { e }, how)
}

pub fn widened(x: f64, e: f64) -> (f64, f64) {
    let (lo, hi) = (x - e, x + e);
    (if lo.is_nan() { f64::NEG_INFINITY } else { lo }, if hi.is_nan() { f64::INFINITY } else { hi })
}

pub(super) fn spread(x: f64, e: f64, read: Option<ReadError>) -> (f64, f64) {
    let (lo, hi) = widened(x, e);
    match read.filter(|r| !r.proven && x.is_finite()) {
        Some(r) => {
            let (a, b) = r.span(x);
            (lo - (x - a), hi + (b - x))
        }
        None => (lo, hi),
    }
}

pub(super) const LADDER_TOL: f64 = 1e-8;

pub fn grids_error(grids: &[&Measured], order: f64) -> Result<(f64, &'static str), String> {
    comparable(grids)?;
    let x: Vec<f64> = grids.iter().map(|g| g.value.clone().expect("a grid's value")).collect();
    let floor = noise(grids);
    if let [x, x2, x4] = x[..]
        && (x - x2) * (x2 - x4) > 0.0
        && (x - x2).abs() > floor
        && (x2 - x4).abs() > floor
        && ((x2 - x4) / (x - x2)).log2() > order
    {
        return Ok((3.0 * (x - x4).abs(), "three grids converging faster than their elements can"));
    }
    let (e, how) = grid_error(x[0], x[1], x.get(2).copied(), floor);
    if let [x, x2, x4] = x[..]
        && matches!(how, "three grids moving apart" | "three grids swinging wider")
        && grids.iter().all(|g| g.unbounded.is_none())
        && !shrinks_with_the_cells(grids)
    {
        let larger = (x - x2).abs().max((x2 - x4).abs());
        return Ok(((3.0 * larger).max(floor), "three grids close, not in order"));
    }
    Ok((e, how))
}

fn comparable(grids: &[&Measured]) -> Result<(), String> {
    let finest: Vec<f64> = grids.iter().map(|g| g.finest.or(g.res).expect("a grid's measurement")).collect();
    if !finest.windows(2).all(|w| w[1] >= 2.0 * w[0] * (1.0 - 1e-9)) {
        let min_finest = finest.iter().copied().fold(f64::INFINITY, f64::min);
        return Err(format!(
            "its grids read the part on cells of {} mm at their finest (split where a feature is thinner than two of their cells), not each at least twice the last: \
             they do not show how the answer moves with the cells. A grid stops splitting at cells half the feature's thickness, so the feature is at least {} mm \
             thick, and at cells an eighth of that none of the three grids splits: refine (res r) to {} mm or finer (halving once may only repeat this), or thicken the feature",
            finest.iter().map(|v| format!("{v}")).collect::<Vec<_>>().join(", "),
            2.0 * min_finest,
            min_finest / 4.0
        ));
    }
    Ok(())
}

fn shrinks_with_the_cells(grids: &[&Measured]) -> bool {
    matches!(grids, [a, b, ..] if a.extent.zip(b.extent).is_some_and(|(a, b)| a < 0.75 * b))
}

fn noise(grids: &[&Measured]) -> f64 {
    let tol = LADDER_TOL * grids.iter().filter_map(|g| g.value.as_ref().ok()).fold(0.0_f64, |m, v| m.max(v.abs()));
    grids.iter().fold(tol, |m, g| m.max(g.resolves))
}

pub struct Ladder {
    pub finest: Measured,
    pub coarser: [Measured; 2],
    pub values: [f64; 3],
    pub cells: [f64; 3],
    pub named: [String; 3],
    error: (f64, &'static str),
}

impl Ladder {
    fn of(grids: [&Measured; 3], order: f64, own: impl FnOnce() -> Option<(f64, &'static str)>) -> Result<Ladder, String> {
        comparable(&grids)?;
        let error = match own() {
            Some(own) => own,
            None => grids_error(&grids, order)?,
        };
        let at = |i: usize| -> f64 { grids[i].res.expect("a grid's measurement") };
        let values = grids.map(|g| g.value.clone().expect("a grid's value"));
        let named = grids.map(|g| match (g.res, g.finest) {
            (Some(h), Some(f)) if f < h => format!("{} mm split to {} mm", sig(h), sig(f)),
            (h, _) => format!("{} mm", sig(h.expect("a grid's measurement"))),
        });
        Ok(Ladder { finest: grids[0].clone(), coarser: [grids[1].clone(), grids[2].clone()], values, cells: [at(0), at(1), at(2)], named, error })
    }

    pub fn error(&self) -> (f64, &'static str) {
        self.error
    }

    pub fn unbounded(&self) -> Option<String> {
        let grids = [&self.finest, &self.coarser[0], &self.coarser[1]];
        grids.iter().find_map(|g| g.unbounded.clone()).or_else(|| {
            shrinks_with_the_cells(&grids).then(|| {
                format!(
                    "its mode shrinks with the cells, reaching {} mm on cells of {} and {} mm on cells of {}: it lives in a few of them, where nothing bounds it",
                    sig(self.finest.extent.unwrap_or(0.0)),
                    self.named[0],
                    sig(self.coarser[0].extent.unwrap_or(0.0)),
                    self.named[1]
                )
            })
        })
    }

    pub fn excluded_error(&self, key: &str) -> (f64, f64) {
        let grids = [&self.finest, &self.coarser[0], &self.coarser[1]];
        let counted: Vec<f64> = grids.iter().zip(self.values).map(|(m, x)| m.excluded.iter().find(|e| e.key == key).map_or(x, |e| e.value)).collect();
        let side = counted.iter().zip(self.values).map(|(c, x)| c - x).find(|d| *d != 0.0).map_or(0.0, f64::signum);
        let share = grids.iter().zip(self.values).fold(LADDER_TOL, |m, (g, x)| if x != 0.0 { m.max(g.resolves / x.abs()) } else { m });
        let noise = share * counted.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
        let e = if counted.iter().all(|v| v.is_finite()) { grid_error(counted[0], counted[1], Some(counted[2]), noise).0 } else { 0.0 };
        (e, side)
    }
}

pub fn ladder(v: &mut ModelView, m: &FormMetric, accuracy: Option<f64>, base: &Measured) -> Result<Ladder, (f64, String)> {
    let h = base.res.expect("a grid's measurement");
    let order = v.metric_order(m);
    let package = v.doc.registry.packages.iter().copied().find(|p| p.name() == m.package);
    let mut read = |k: f64| -> Result<Measured, (String, bool)> {
        let r = v.measure(m, RunOpts { res: Some(k * h), tol: LADDER_TOL, accuracy, split_as: Some(h), both_ways: false }).map_err(|e| (e.message, true))?;
        match (&r.unseen, &r.value) {
            (Some(why), _) => Err((format!("cells of {} mm cannot see the part ({why})", k * h), r.unseen_finer)),
            (None, Err(why)) => Err((format!("cells of {} mm read nothing ({why})", k * h), true)),
            (None, Ok(_)) => Ok(r),
        }
    };
    let of = |grids: [&Measured; 3]| Ladder::of(grids, order, || package.and_then(|p| p.metric_grid_error(m.metric, grids))).map_err(|why| (h, why));
    let up = match read(2.0).and_then(|x2| read(4.0).map(|x4| (x2, x4))) {
        Ok((x2, x4)) => return of([base, &x2, &x4]),
        Err((why, false)) => return Err((h, why)),
        Err((why, true)) => why,
    };
    let fail = |(why, _): (String, bool)| (h, format!("{up}; {why}"));
    match read(2.0) {
        Ok(x2) => {
            let f = read(0.5).map_err(fail)?;
            of([&f, base, &x2])
        }
        Err(_) => {
            let f2 = read(0.5).map_err(fail)?;
            let f4 = read(0.25).map_err(fail)?;
            of([&f4, &f2, base])
        }
    }
}
