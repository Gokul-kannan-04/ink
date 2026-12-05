use super::*;

struct Decided {
    status: Status,
    crossing: Option<(String, String)>,
}

fn metric_status(c: Comparison, measured: &Measured, margin: Option<f64>, refused: bool) -> Decided {
    let (Ok(x), false) = (&measured.value, refused) else { return Decided { status: Status::Unknown, crossing: None } };
    let e = margin.unwrap_or(0.0);
    let band = measured.band.as_ref().filter(|_| !measured.proven);
    let read = measured.read_error;
    let (lo, hi) = band.map_or(spread(*x, e, read), |b| (spread(b.low, e, read).0, spread(b.high, e, read).1));
    let status = match (point_status(c, lo), point_status(c, hi)) {
        (a, z) if a == z => a,
        _ => Status::Unknown,
    };
    let crossing = band.filter(|_| status == Status::Unknown).map(|b| {
        let parts = b.parts.iter().cloned().chain(margin.map(|e| ("grid".to_string(), e)));
        let dominant = parts.max_by(|a, b| a.1.total_cmp(&b.1)).map_or("its band".to_string(), |p| p.0);
        let widened = margin.map_or(String::new(), |e| format!(" with its grid error ({} to {} measured, grid error {})", sig(b.low), sig(b.high), sig(e)));
        let narrows = b.narrows.iter().find(|n| n.0 == dominant).map_or("(res r) finer narrows each", |n| n.1.as_str());
        (
            format!("its measured band, {} to {}{widened}, crosses the bound; most of the band's width comes from {dominant}", sig(lo), sig(hi)),
            format!("to narrow the band: {narrows}; or move the bound past the band"),
        )
    });
    Decided { status, crossing }
}

pub(super) fn metric_claim(v: &mut ModelView, m: &FormMetric, c: Comparison, res: Option<f64>, accuracy: Option<f64>, excluding: &[&str]) -> Result<Check, InkError> {
    let moments = match v.moments_over(m) {
        Ok(moments) => moments,
        Err(e) if !m.form.is_empty() => return Ok(checked(Status::Unknown, Evidence::Unsolved(e)).estimate()),
        Err(e) => return Err(e),
    };
    if moments == 0 {
        return metric_claim_at(v, m, c, res, accuracy, excluding);
    }
    let rank = |s: Status| match s {
        Status::Fails => 0,
        Status::Unknown => 1,
        Status::Holds => 2,
    };
    let opts = RunOpts { res, tol: LADDER_TOL, accuracy, split_as: None, both_ways: false };
    let mut least: Option<(usize, Check)> = None;
    for k in 0..moments {
        v.pin(Some(k));
        let check = metric_claim_at(v, m, c, res, accuracy, excluding);
        v.pin(None);
        let check = check?;
        let less = match &least {
            None => true,
            Some((at, old)) => rank(check.status) < rank(old.status) || check.status == old.status && v.worse_moment(m, opts, k, *at),
        };
        if less {
            least = Some((k, check));
        }
    }
    Ok(least.expect("a moment").1)
}

fn metric_claim_at(v: &mut ModelView, m: &FormMetric, c: Comparison, res: Option<f64>, accuracy: Option<f64>, excluding: &[&str]) -> Result<Check, InkError> {
    let mut measured = match v.measure(m, RunOpts { res, tol: LADDER_TOL, accuracy, split_as: None, both_ways: false }) {
        Ok(m) => m,
        Err(e) if !m.form.is_empty() => return Ok(checked(Status::Unknown, Evidence::Unsolved(e)).estimate()),
        Err(e) => return Err(e),
    };
    let on_grid = |m: &Measured| !m.proven && m.unseen.is_none() && m.res.is_some() && m.value.is_ok();
    let proven_decides = |m: &Measured| {
        let allows = |x: f64, r: ReadError| I::new(r.span(x).0, r.span(x).1);
        let decides = |x: f64, r: ReadError| c.holds_on(allows(x, r)) || c.fails_on(allows(x, r));
        m.read_error.filter(|r| r.proven).is_some_and(|r| m.value.as_ref().is_ok_and(|&x| decides(x, r)))
    };
    let ladder = (on_grid(&measured) && !proven_decides(&measured)).then(|| ladder(v, m, accuracy, &measured));
    if let Some(Ok(l)) = &ladder {
        measured = l.finest.clone();
    }
    let head = v.doc.ext_form(Some(m.package), &m.form).map_or("form", |e| e.head);
    let mut undecided: Option<(Vec<String>, Vec<String>)> = None;
    let mut status = match measured.value {
        Ok(x) => point_status(c, x),
        Err(_) => Status::Unknown,
    };
    let banded = |m: &Measured| !m.proven && m.band.is_some();
    let mut refused = false;
    let mut margin: Option<f64> = None;
    let mut exact = measured.proven;
    if let Ok(x) = measured.value.clone() {
        let measured_status = status;
        for ex in &measured.excluded {
            let (e, side) = match &ladder {
                Some(Ok(l)) if !ex.singular => l.excluded_error(ex.key),
                _ => (0.0, 0.0),
            };
            let (ra, rb) = measured.read_error.filter(|r| !r.proven).map_or((ex.value, ex.value), |r| r.span(ex.value));
            let (below, above) = (ex.value - ra, rb - ex.value);
            let (lo, hi) = match side {
                s if s > 0.0 => ((ex.value - e - below).max(x), ex.value + e + above),
                s if s < 0.0 => (ex.value - e - below, (ex.value + e + above).min(x)),
                _ => (ra, rb),
            };
            let counted = [ex.value, lo, hi].map(|v| point_status(c, v)).into_iter().find(|&s| s != measured_status).unwrap_or(measured_status);
            if counted == measured_status && !(ex.possible && ex.value.is_infinite()) {
                continue;
            }
            let fmt_val = |x: f64| if e > 0.0 { format!("{}, its grid error about {}", sig(x), sig(e)) } else { sig(x) };
            let at = ex.at.map_or(String::new(), |p| format!(" at [{:.3}, {:.3}, {:.3}]", p[0], p[1], p[2]));
            let effect = if ex.possible {
                "Counting it may change the verdict".to_string()
            } else if ex.singular && (ex.value == 0.0 || ex.value.is_infinite()) {
                format!("Counted, it is unbounded, and the verdict is {}", counted.as_str())
            } else if point_status(c, ex.value) == counted {
                format!("Including its value ({}{at}), the verdict is {}", fmt_val(ex.value), counted.as_str())
            } else {
                format!("Including its value ({}{at}), which may lie from {} to {}, the verdict may be {}", fmt_val(ex.value), sig(lo), sig(hi), counted.as_str())
            };
            if excluding.contains(&ex.key) {
                exact = false;
                measured.warnings.push(format!("this claim {}, leaving out on purpose (excluding {}): {}. {effect}", measured_status.as_str(), ex.key, ex.what));
            } else {
                status = Status::Unknown;
                refused = true;
                let u = undecided.get_or_insert_with(Default::default);
                u.0.push(format!("it {} on a value that leaves out {}. {effect}", measured_status.as_str(), ex.what));
                let offered = v.doc.registry.exclusions(m.metric).iter().any(|(key, _)| *key == ex.key);
                u.1.push(if offered {
                    format!(
                        "{}; or leave it out on purpose, inside the claim after its bound: (require NAME ({} {} ...{} (excluding {}))), and the claim is then on what is read without it",
                        ex.decide,
                        m.metric,
                        m.form,
                        m.of_clause(),
                        ex.key
                    )
                } else {
                    ex.decide.clone()
                });
            }
        }
    }
    let mut grid: Option<String> = None;
    let mut grid_err: Option<(f64, &'static str)> = None;
    let read_as = match status {
        Status::Holds => "it holds",
        Status::Fails => "it fails",
        _ => "its band crosses the bound",
    };
    let reads = match banded(&measured) {
        true if refused => Status::Unknown,
        true => metric_status(c, &measured, None, false).status,
        false => status,
    };
    let where_res = if !m.form.is_empty() { format!(" in ({head} {} ...)", m.form) } else { String::new() };
    if (reads != Status::Unknown || banded(&measured) && !refused)
        && let Some(why) = measured.unseen.clone()
    {
        status = Status::Unknown;
        refused = true;
        let u = undecided.get_or_insert_with(Default::default);
        u.0.push(format!("{read_as} on a grid that cannot see the part: {why}"));
        u.1.push(format!(
            "refine (res r){where_res}: to under four times the width of a gap or wall it cannot see (split to an eighth, two of its cells across it), or as it says for a curve; or close the gap, thicken the wall or round the curve in the model"
        ));
    }
    if (status != Status::Unknown || banded(&measured) && !refused)
        && let Some(l) = ladder
    {
        match l {
            Err((h, why)) => {
                status = Status::Unknown;
                refused = true;
                let u = undecided.get_or_insert_with(Default::default);
                if ink_kernel::stop::reached() {
                    u.0.push(format!("{read_as} on cells of {h} mm, but the call's time limit passed before its coarser grids were checked: {why}"));
                    u.1.push("run again with a larger timeout (--timeout / timeout_s); the cells already measured stay cached".to_string());
                } else {
                    u.0.push(format!(
                        "{read_as} on cells of {h} mm, but no three grids, each twice as coarse as the last, the coarsest no coarser than four times these, all read the part: {why}"
                    ));
                    u.1.push(if why.contains("refine (res r) to") {
                        if m.form.is_empty() {
                            "refine it as that says, or give the part walls and rounds the cells can hold".to_string()
                        } else {
                            format!("refine it as that says, in ({head} {} ...), or give the part walls and rounds the cells can hold", m.form)
                        }
                    } else if m.form.is_empty() {
                        format!("refine it, (res r) at {} mm or finer, or give the part walls and rounds the cells can hold", h / 2.0)
                    } else {
                        format!("refine it, (res {}) in ({head} {} ...) or finer, or give the part walls and rounds the cells can hold", h / 2.0, m.form)
                    });
                }
            }
            Ok(l) => {
                let ([x, x2, x4], h) = (l.values, l.cells[0]);
                let [_, h2, h4] = &l.named;
                let (e, how) = l.error();
                grid_err = Some((e, how));
                margin = Some(e);
                let read = format!("{how}: {} on cells of {h2}, {} on cells of {h4}", sig(x2), sig(x4));
                grid = Some(match e.is_finite() {
                    true => format!("its grid error about {} ({read})", sig(e)),
                    false => format!("no grid error read from its grids ({read})"),
                });
                let (lo, hi) = spread(x, e, measured.read_error);
                if !banded(&measured) && (point_status(c, lo) != status || point_status(c, hi) != status) {
                    status = Status::Unknown;
                    let u = undecided.get_or_insert_with(Default::default);
                    let off = measured.read_error.filter(|r| !r.proven).map_or(String::new(), |r| {
                        let (a, b) = r.span(x);
                        let sides: Vec<String> = [(point_status(c, lo) != status, x - a, "under"), (point_status(c, hi) != status, b - x, "over")]
                            .into_iter()
                            .filter(|s| s.0)
                            .map(|(_, d, way)| format!("{} {way} it", sig(d)))
                            .collect();
                        format!(", and the value may lie up to {} ({})", sides.join(" or "), r.how)
                    });
                    if e.is_finite() {
                        u.0.push(format!("{read_as} at {} on cells of {h} mm, but its grid error is about {} ({read}){off}, more than its margin to the bound", sig(x), sig(e)));
                        u.1.push(if m.form.is_empty() {
                            format!("refine it, (res r) at {} mm or finer, until its value moves by less than its margin", h / 2.0)
                        } else {
                            format!("refine it, (res {}) in ({head} {} ...) or finer, until its value moves by less than its margin", h / 2.0, m.form)
                        });
                    } else {
                        let (d1, d2) = (x - x2, x2 - x4);
                        let swing = if d1 * d2 < 0.0 { ", the other way" } else { "" };
                        let margin = (x - c.bound).abs();
                        u.0.push(format!(
                            "{read_as} at {} on cells of {h} mm, but no grid error can be read from its grids ({read}): its last change, {}, is {} times the one before it, {}{swing}, \
                             and three grids converge only where each change is smaller than the last; its margin to the bound is {}, {} times its last change. {}",
                            sig(x),
                            sig(d1.abs()),
                            sig(d1.abs() / d2.abs().max(f64::MIN_POSITIVE)),
                            sig(d2.abs()),
                            sig(margin),
                            sig(margin / d1.abs().max(f64::MIN_POSITIVE)),
                            match l.unbounded() {
                                Some(why) => format!("It may grow without bound: {why}"),
                                None => "A value that moves away as the cells shrink may go on moving".to_string(),
                            }
                        ));
                        let refine = if m.form.is_empty() { format!("(res r) at {} mm", h / 2.0) } else { format!("(res {}) in ({head} {} ...)", h / 2.0, m.form) };
                        u.1.push(format!(
                            "refine it, {refine} (about 8 times these cells), and it is read on cells of {}, {h} and {} mm: settled there if its next change is smaller than {}",
                            h / 2.0,
                            2.0 * h,
                            sig(d1.abs())
                        ));
                    }
                }
            }
        }
    }
    let decided = metric_status(c, &measured, margin, refused);
    if decided.status == Status::Unknown
        && !refused
        && let Some(why) = decided.crossing
    {
        let u = undecided.get_or_insert_with(Default::default);
        u.0.push(why.0);
        u.1.push(why.1);
    }
    debug_assert!(banded(&measured) || decided.status == status, "decide {:?} against {status:?}", decided.status);
    status = decided.status;
    let undecided = undecided.map(|(why, how)| (why.join("; "), how.join("; ")));
    let quantity = v.doc.registry.metric_quantity(m.metric);
    let held = measured.held.clone();
    let estimate = (!exact).then(|| {
        let on = measured.res.map_or("a numerical value, not a bound".to_string(), |h| format!("a value on cells of {h} mm, not a bound"));
        let read = measured.read_error.filter(|_| status != Status::Unknown);
        let proven = read.filter(|r| r.proven && proven_decides(&measured));
        let proven = proven.map(|r| format!("{on}; bounding the true value ({}), so it {} at any value that allows, with no grid check", r.how, status.as_str()));
        let measured_read = read.filter(|r| !r.proven).map_or(String::new(), |r| format!("; and its read's error ({})", r.how));
        proven.or_else(|| grid.map(|g| format!("{on}; {g}{measured_read}"))).unwrap_or(on)
    });
    let check = Check { held, ..checked(status, Evidence::Metric { measured, head, form: m.form.clone(), of: m.of.clone(), quantity, undecided, estimate, grid_error: grid_err }) };
    Ok(if exact { check } else { check.estimate() })
}
