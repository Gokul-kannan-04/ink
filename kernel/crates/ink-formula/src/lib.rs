use ink_claims::{About, Claims, Fact, Strength, Tool, Unavailable, Verdict, resting, same};

/// A maker's curve, x rising. Between two points y is anywhere between theirs (an estimate), unless `line`
/// (the maker's own straight lines) or `drawn` (read off a drawn curve to within this much of y).
/// `below`: `Ok` reads the first point's y before it; `Err` says why not.
pub struct Table {
    pub x: String,
    pub y: String,
    pub points: Vec<(f64, f64)>,
    pub line: bool,
    pub drawn: Option<f64>,
    pub below: Result<(), String>,
}

pub struct Formula {
    pub about: About,
    pub table: Table,
    pub at: About,
    pub size: bool,
    pub from: String,
}

pub struct Formulas(pub Vec<Formula>);

impl Tool for Formulas {
    fn ask(&self, about: &About, claims: &mut Claims) -> Option<Fact> {
        let formula = self.0.iter().find(|f| &f.about == about)?;
        let x = claims.answer(&formula.at);
        let mut fact = resting(about, &formula.from, [&x].into_iter());
        let points = &formula.table.points;
        let outside = Verdict::NotAvailable(Unavailable::Outside);
        let (x_unit, first) = (&formula.table.x, points.first().map_or(f64::NAN, |p| p.0));
        let mut why: Option<String> = None;
        let mut before = false;
        let mut read = || {
            if let Some(why) = x.held.filter(|v| v.open()) {
                return Err(why);
            }
            if x.value.is_some() && x.unit != *x_unit {
                let stated = if x.unit.is_empty() { "no unit".to_string() } else { x.unit.clone() };
                why = Some(format!("its table reads '{}' in {x_unit}, and it is stated in {stated}", formula.at.what));
                return Err(Verdict::NotAvailable(Unavailable::Units));
            }
            let (low, high) = x.range().filter(|_| points.windows(2).all(|w| w[0].0 < w[1].0)).ok_or(outside)?;
            let (low, high) = match formula.size {
                true => (if low <= 0.0 && high >= 0.0 { 0.0 } else { low.abs().min(high.abs()) }, low.abs().max(high.abs())),
                false => (low, high),
            };
            let from = match (points.iter().rposition(|p| p.0 <= low || same(p.0, low)), &formula.table.below) {
                (Some(from), _) => from,
                (None, Ok(())) if !points.is_empty() => {
                    before = true;
                    0
                }
                (None, below) => {
                    let said = below.as_ref().err().map(|why| format!(": {why}")).unwrap_or_default();
                    why = Some(format!("its table begins at {first} {x_unit}, and '{}' is as low as {low} {x_unit}{said}", formula.at.what));
                    return Err(outside);
                }
            };
            let Some(to) = points.iter().position(|p| p.0 >= high || same(p.0, high)) else {
                let last = points.last().map_or(f64::NAN, |p| p.0);
                why = Some(format!("its table ends at {last} {x_unit}, and '{}' is as high as {high} {x_unit}", formula.at.what));
                return Err(outside);
            };
            Ok((low, high, from.min(to), from.max(to)))
        };
        let line = |x: f64| {
            let i = points.iter().rposition(|p| p.0 <= x).unwrap_or(0);
            let ((x0, y0), (x1, y1)) = (points[i], points[(i + 1).min(points.len() - 1)]);
            let t = if x1 > x0 { ((x - x0) / (x1 - x0)).clamp(0.0, 1.0) } else { 0.0 };
            y0 * (1.0 - t) + y1 * t
        };
        match read() {
            Ok((low, high, from, to)) => {
                let drawn = formula.table.drawn;
                let ys: Vec<f64> = match formula.table.line || drawn.is_some() {
                    true => [line(low), line(high)].into_iter().chain(points.get(from + 1..to).unwrap_or(&[]).iter().map(|p| p.1)).collect(),
                    false => points[from..=to].iter().map(|p| p.1).collect(),
                };
                let (least, most) = (ys.iter().copied().fold(f64::INFINITY, f64::min), ys.iter().copied().fold(f64::NEG_INFINITY, f64::max));
                let (least, most) = (least - drawn.unwrap_or(0.0), most + drawn.unwrap_or(0.0));
                fact.unit = formula.table.y.clone();
                fact.value = x.value.map(|x| line(if formula.size { x.abs() } else { x }));
                fact.band = (least < most).then_some((least, most));
                if ![least, most].into_iter().chain(fact.value).all(f64::is_finite) {
                    (fact.value, fact.band, fact.unit, fact.held, fact.strength) = (None, None, String::new(), Some(outside), None);
                    return Some(fact);
                }
                if let Some(read) = drawn {
                    fact.strength = Some(Strength::Estimated);
                    let shown = if read > 0.0 { format!("{:.5e}", read).parse::<f64>().unwrap_or(read) } else { read };
                    fact.notes.push(format!("the maker's drawn curve, read between its points as their line, to within {shown} {} either side", formula.table.y));
                } else if !formula.table.line && from < to {
                    fact.strength = Some(Strength::Estimated);
                    fact.left_out.push(format!("the table between {} and {} {}: taken as between its values there", points[from].0, points[to].0, formula.table.x));
                }
                if before {
                    fact.strength = Some(Strength::Estimated);
                    fact.left_out.push(format!("the table below its first point, {first} {x_unit}: taken as its value there"));
                }
            }
            Err(open) => {
                (fact.held, fact.strength) = (Some(open), None);
                fact.notes.extend(why);
            }
        }
        Some(fact)
    }
}
