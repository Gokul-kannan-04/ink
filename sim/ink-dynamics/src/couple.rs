use crate::model::eigen;

#[derive(Clone)]
pub struct Balance {
    pub joint: String,
    pub row: Vec<f64>,
    pub need: f64,
    pub noise: f64,
}

#[derive(Clone, Copy)]
pub struct Line {
    pub t0: f64,
    pub length: f64,
    pub held: bool,
}

pub(crate) struct Basis {
    scale: Vec<(f64, f64)>,
    a: Vec<Vec<f64>>,
    vals: Vec<f64>,
    vecs: Vec<Vec<f64>>,
    small: f64,
    free: usize,
    modes: Vec<Vec<(usize, f64)>>,
}

impl Basis {
    pub(crate) fn of(eqs: &[Balance], n: usize) -> Basis {
        let scale: Vec<(f64, f64)> = eqs
            .iter()
            .map(|e| {
                let squares = e.row.iter().map(|x| x * x).sum::<f64>();
                if squares.is_finite() && squares >= f64::MIN_POSITIVE / f64::EPSILON {
                    return (squares.sqrt(), 1.0);
                }
                let big = e.row.iter().fold(0.0f64, |m, x| m.max(x.abs()));
                (big, if big > 0.0 { e.row.iter().map(|x| (x / big) * (x / big)).sum::<f64>().sqrt() } else { 0.0 })
            })
            .collect();
        let a: Vec<Vec<f64>> = eqs.iter().zip(&scale).map(|(e, &(big, len))| e.row.iter().map(|x| if big > 0.0 { x / big / len } else { 0.0 }).collect()).collect();
        let ata: Vec<Vec<f64>> = (0..n).map(|i| (0..n).map(|j| a.iter().map(|r| r[i] * r[j]).sum()).collect()).collect();
        let (vals, vecs) = eigen(&ata);
        let small = 1e-10 * vals.iter().fold(1.0f64, |m, v| m.max(v.abs()));
        let free: Vec<_> = (0..n).filter(|&k| vals[k] <= small).collect();
        let modes = Self::sets(&vecs, &free);
        Basis { scale, a, vals, vecs, small, free: free.len(), modes }
    }

    fn scaled(&self, need: &[f64]) -> Vec<f64> {
        need.iter().enumerate().map(|(e, y)| self.over(e, *y)).collect()
    }

    fn over(&self, e: usize, y: f64) -> f64 {
        match self.scale[e] {
            (big, len) if big > 0.0 => y / big / len,
            _ => y,
        }
    }

    fn least(&self, b: &[f64]) -> (Vec<f64>, Vec<f64>) {
        let n = self.vals.len();
        let atb: Vec<f64> = (0..n).map(|i| self.a.iter().zip(b).map(|(r, y)| r[i] * y).sum()).collect();
        let (mut x, mut rounding) = (vec![0.0; n], vec![0.0; n]);
        for k in (0..n).filter(|&k| self.vals[k] > self.small) {
            let c: f64 = (0..n).map(|i| self.vecs[i][k] * atb[i]).sum::<f64>() / self.vals[k];
            for i in 0..n {
                let term = c * self.vecs[i][k];
                x[i] += term;
                rounding[i] = ink_core::interval::add_up(rounding[i], crate::model::times_up(1e-8, term.abs()));
            }
        }
        (x, rounding)
    }

    fn sets(vecs: &[Vec<f64>], free: &[usize]) -> Vec<Vec<(usize, f64)>> {
        let rows = vecs.iter().map(|v| free.iter().map(|&k| v[k]).collect::<Vec<_>>());
        let len = |r: &[f64]| r.iter().map(|x| x * x).sum::<f64>().sqrt();
        let mut sets: Vec<(Vec<f64>, Vec<(usize, f64)>)> = Vec::new();
        for (l, row) in rows.enumerate() {
            let size = len(&row);
            if size < 1e-6 {
                continue;
            }
            let dot = |d: &[f64]| d.iter().zip(&row).map(|(p, q)| p * q).sum::<f64>();
            match sets.iter_mut().find(|(d, _)| dot(d).abs() >= (1.0 - 1e-6) * size) {
                Some((d, ls)) => {
                    let c = dot(d);
                    ls.push((l, c));
                }
                None => sets.push((row.iter().map(|x| x / size).collect(), vec![(l, size)])),
            }
        }
        sets.into_iter().map(|(_, lines)| lines).collect()
    }
}

pub(crate) fn tensions(basis: &Basis, eqs: &[Balance], lines: &[Line], line: &dyn Fn(usize) -> String) -> Result<(Vec<f64>, Vec<Option<usize>>, Vec<f64>), String> {
    let n = lines.len();
    if let Some(e) = eqs.iter().find(|e| !e.need.is_finite() || !e.noise.is_finite() || !e.row.iter().all(|x| x.is_finite())) {
        return Err(format!("the balance of {} along its motion is not a finite number, so it fixes no coupling's tension", e.joint));
    }
    if let Some(l) = (0..n).find(|&l| !(lines[l].t0.is_finite() && lines[l].length >= 0.0 && lines[l].length.is_finite())) {
        return Err(format!("the pretension or the length of {} is not a finite number (a length at least 0), so no tension is found for it", line(l)));
    }
    if let Some(l) = (0..n).find(|&l| eqs.iter().all(|e| e.row[l] == 0.0)) {
        return Err(format!(
            "nothing fixes the force of {}: no part it acts on rides a passive joint (one with no effort-limits), whose balance along its motion \
             would give it",
            line(l)
        ));
    }
    let a = &basis.a;
    let need: Vec<f64> = eqs.iter().map(|e| e.need).collect();
    let b = basis.scaled(&need);
    if let Some(e) = (0..eqs.len()).find(|&e| !b[e].is_finite()) {
        return Err(format!("the balance of {} along its motion, over its lines' coefficients, is not a finite number, so it fixes no coupling's tension", eqs[e].joint));
    }
    let (mut x, mut rounding) = basis.least(&b);
    let worst = eqs
        .iter()
        .enumerate()
        .map(|(e, q)| {
            let got: f64 = (0..n).map(|l| a[e][l] * x[l]).sum();
            let tol = basis.over(e, q.noise) + 1e-8 * b[e].abs() + (0..n).map(|l| 1e-8 * (a[e][l] * x[l]).abs()).sum::<f64>();
            let (big, len) = basis.scale[e];
            let by = if big > 0.0 { (got - b[e]) * len * big } else { got - b[e] };
            let over = (got - b[e]).abs() - tol;
            (if got.is_finite() && tol.is_finite() && over.is_finite() { over } else { f64::INFINITY }, e, by)
        })
        .max_by(|p, q| p.0.total_cmp(&q.0));
    if let Some((over, e, by)) = worst
        && !(over <= 0.0)
    {
        return Err(format!(
            "the balance of {} along its motion is not met by the couplings acting on what it carries (off by {by:.6}): something no coupling \
             declares drives it (a part rigidly driving it: place it on its driver's frame, or relate the two)",
            eqs[e].joint
        ));
    }
    let modes = &basis.modes;
    let names = |ls: &[(usize, f64)]| ls.iter().map(|&(l, _)| line(l)).collect::<Vec<_>>().join(", ");
    if modes.len() != basis.free {
        let all: Vec<String> = modes.iter().map(|ls| names(ls)).collect();
        return Err(format!(
            "the parts' balances leave the couplings' tensions undetermined beyond each one's pretension ({} free, in {} sets: {}): couplings in \
             parallel (two belts between one pair of shafts) share by their stiffness, and two actuators driving one coupled train as their \
             control does, neither of which the model gives",
            basis.free,
            modes.len(),
            all.join("; ")
        ));
    }
    let mut mode = vec![None; n];
    for (k, ls) in modes.iter().enumerate() {
        let sign = ls[0].1.signum();
        if ls.iter().any(|&(_, c)| c.signum() != sign) {
            return Err(format!("a tension the balances leave free would pull some of {} and push the others, so no pretension sets it", names(ls)));
        }
        let held = ls.iter().filter(|&&(l, _)| lines[l].held).count();
        if held != 0 && held != ls.len() {
            return Err(format!("{} tighten together, and some are held by a tensioner and some locked: state one for the belt", names(ls)));
        }
        let lifts: Vec<f64> = candidates(ls, sign, lines, &x, &[]).iter().map(|c| c.0).collect();
        if lifts.iter().any(|c| !c.is_finite()) {
            return Err(format!("the pretension lift of {} is not a finite number: their pretensions and their loads, summed, are past what is carried", names(ls)));
        }
        let lift = lifts.into_iter().fold(f64::NEG_INFINITY, f64::max);
        for &(l, c) in ls {
            x[l] += lift * c * sign;
            rounding[l] = ink_core::interval::add_up(rounding[l], crate::model::times_up(1e-8, (lift * c).abs()));
            mode[l] = Some(k);
        }
    }
    if let Some(l) = (0..n).find(|&l| !x[l].is_finite() || !rounding[l].is_finite()) {
        return Err(format!("the tension of {} is not a finite number: its pretension and its load, summed, are past what is carried", line(l)));
    }
    if let Some(l) = (0..n).find(|&l| x[l] < -rounding[l]) {
        return Err(format!("the motion needs {} to push, by {:.6} N: a belt, chain or tooth flank only pulls or presses one way", line(l), -x[l]));
    }
    let scale = rounding.iter().map(|r| r * 1e8).collect();
    Ok((x, mode, scale))
}

fn candidates(ls: &[(usize, f64)], sign: f64, lines: &[Line], x: &[f64], units: &[Vec<f64>]) -> Vec<(f64, Vec<f64>)> {
    let line = |l: usize, c: f64, floor: f64| ((floor - x[l]) / (c * sign), units.iter().map(|dx| -dx[l] / (c * sign)).collect());
    if ls.iter().any(|&(l, _)| lines[l].held) {
        return ls.iter().map(|&(l, c)| line(l, c, lines[l].t0)).collect();
    }
    let w = weights(ls, lines);
    let den = ls.iter().zip(&w).map(|(&(_, c), w)| w * c * sign).sum::<f64>();
    let num = ls.iter().zip(&w).map(|(&(l, _), w)| w * (lines[l].t0 - x[l])).sum::<f64>();
    let stretch = (den > 0.0).then(|| (num / den, units.iter().map(|dx| -ls.iter().zip(&w).map(|(&(l, _), w)| w * dx[l]).sum::<f64>() / den).collect()));
    stretch.into_iter().chain(ls.iter().map(|&(l, c)| line(l, c, 0.0))).collect()
}

fn weights(ls: &[(usize, f64)], lines: &[Line]) -> Vec<f64> {
    let raw: Vec<f64> = ls.iter().map(|&(l, _)| lines[l].length).collect();
    let most = raw.iter().fold(0.0f64, |m, w| m.max(*w));
    raw.iter().map(|w| if most > 0.0 { w / most } else { 0.0 }).collect()
}

pub struct Lift {
    pub lines: Vec<(usize, f64)>,
    pub candidates: Vec<(f64, Vec<f64>)>,
    pub active: usize,
}

pub struct Slopes {
    pub least: Vec<Vec<f64>>,
    pub lifts: Vec<Lift>,
}

impl Slopes {
    pub fn with(&self, taken: &[usize]) -> Vec<Vec<f64>> {
        let mut slopes = self.least.clone();
        for (lift, &c) in self.lifts.iter().zip(taken) {
            for (b, s) in slopes.iter_mut().enumerate() {
                for &(l, k) in &lift.lines {
                    s[l] += k * lift.candidates[c].1[b];
                }
            }
        }
        slopes
    }
}

pub(crate) fn tension_slopes(basis: &Basis, eqs: &[Balance], lines: &[Line], units: &[Vec<f64>]) -> Slopes {
    let (x, _) = basis.least(&basis.scaled(&eqs.iter().map(|e| e.need).collect::<Vec<_>>()));
    let least: Vec<Vec<f64>> = units.iter().map(|u| basis.least(&basis.scaled(u)).0).collect();
    let lifts = basis
        .modes
        .iter()
        .map(|ls| {
            let sign = ls[0].1.signum();
            let candidates = candidates(ls, sign, lines, &x, &least);
            let active = (0..candidates.len()).fold(0, |m, i| if candidates[i].0 > candidates[m].0 { i } else { m });
            Lift { lines: ls.iter().map(|&(l, c)| (l, c * sign)).collect(), candidates, active }
        })
        .collect();
    Slopes { least, lifts }
}

pub(crate) type TensionMove = (Vec<f64>, Vec<(f64, Vec<(usize, f64)>)>);

pub(crate) fn tension_move(basis: &Basis, lines: &[Line], dneed: &[f64]) -> TensionMove {
    let (dx, _) = basis.least(&basis.scaled(dneed));
    let lifts = basis
        .modes
        .iter()
        .map(|ls| {
            let sign = ls[0].1.signum();
            let line_move = ls.iter().map(|&(l, c)| dx[l].abs() / c.abs()).fold(0.0, f64::max);
            let held = ls.iter().any(|&(l, _)| lines[l].held);
            let (num, den) = ls.iter().zip(weights(ls, lines)).fold((0.0, 0.0), |(p, q), (&(l, c), w)| (p + w * dx[l], q + w * c * sign));
            let lift = if held || den == 0.0 { line_move } else { line_move.max(num.abs() / den.abs()) };
            (lift, ls.iter().map(|&(l, c)| (l, c * sign)).collect())
        })
        .collect();
    (dx, lifts)
}

#[cfg(test)]
mod tests {
    use super::{Balance, Basis, Line};

    fn tensions(eqs: &[Balance], lines: &[Line], line: &dyn Fn(usize) -> String) -> Result<(Vec<f64>, Vec<Option<usize>>), String> {
        super::tensions(&Basis::of(eqs, lines.len()), eqs, lines, line).map(|(x, mode, _)| (x, mode))
    }

    fn tension_slopes(eqs: &[Balance], lines: &[Line]) -> super::Slopes {
        let units: Vec<Vec<f64>> = (0..eqs.len()).map(|b| (0..eqs.len()).map(|c| f64::from(u8::from(b == c))).collect()).collect();
        super::tension_slopes(&Basis::of(eqs, lines.len()), eqs, lines, &units)
    }

    #[test]
    fn tension_in_another_line_cannot_hide_a_push() {
        let eqs = [eq(vec![1.0, 0.0], 1e16), eq(vec![0.0, 1.0], -1.0)];
        let err = tensions(&eqs, &belt(0.0, false), &|l| format!("line {l}")).unwrap_err();
        assert!(err.contains("line 1 to push, by 1.000000 N"), "{err}");
    }

    fn eq(row: Vec<f64>, need: f64) -> Balance {
        Balance { joint: "j".into(), row, need, noise: 0.0 }
    }

    fn belt(t0: f64, held: bool) -> [Line; 2] {
        [Line { t0, length: 100.0, held }; 2]
    }

    #[test]
    fn a_belts_spans_share_its_torque_as_installed() {
        let at = |need: f64, held: bool| tensions(&[eq(vec![10.0, -10.0], need)], &belt(40.0, held), &|l| format!("line {l}")).unwrap();
        let (t, mode) = at(500.0, false);
        assert!((t[0] - 65.0).abs() < 1e-9 && (t[1] - 15.0).abs() < 1e-9 && mode == [Some(0), Some(0)], "{t:?} {mode:?}");
        let (t, _) = at(-500.0, false);
        assert!((t[0] - 15.0).abs() < 1e-9 && (t[1] - 65.0).abs() < 1e-9, "{t:?}");
        let (t, _) = at(1000.0, false);
        assert!((t[0] - 100.0).abs() < 1e-9 && t[1].abs() < 1e-9, "{t:?}");
        let (t, _) = at(500.0, true);
        assert!((t[0] - 90.0).abs() < 1e-9 && (t[1] - 40.0).abs() < 1e-9, "{t:?}");
    }

    #[test]
    fn a_belts_slopes_are_read_exactly_at_any_pretension() {
        let at = |need: f64, t0: f64, held: bool| {
            let s = tension_slopes(&[eq(vec![10.0, -10.0], need)], &belt(t0, held));
            s.with(&s.lifts.iter().map(|l| l.active).collect::<Vec<_>>()).remove(0)
        };
        for t0 in [40.0, 1e6, 1e13, 1e15] {
            assert_eq!(at(500.0, t0, false), [0.05, -0.05], "{t0}");
        }
        let near = |s: Vec<f64>, want: [f64; 2]| assert!(s.iter().zip(want).all(|(a, b)| (a - b).abs() < 1e-15), "{s:?}");
        near(at(1000.0, 40.0, false), [0.1, 0.0]);
        near(at(500.0, 40.0, true), [0.1, 0.0]);
        near(at(-500.0, 1e15, true), [0.0, -0.1]);
    }

    #[test]
    fn a_belt_of_no_length_takes_its_lift_by_its_slack() {
        let none = [Line { t0: 40.0, length: 0.0, held: false }; 2];
        let s = tension_slopes(&[eq(vec![10.0, -10.0], 500.0)], &none);
        let lift = &s.lifts[0];
        assert!(lift.candidates.iter().all(|c| c.0.is_finite() && c.1.iter().all(|d| d.is_finite())), "{:?}", lift.candidates);
        let slopes = s.with(&[lift.active]).remove(0);
        assert!(slopes.iter().all(|x| x.is_finite()), "{slopes:?}");
        let (t, _) = tensions(&[eq(vec![10.0, -10.0], 500.0)], &none, &|l| format!("line {l}")).unwrap();
        assert!((t[0] - 50.0).abs() < 1e-9 && t[1].abs() < 1e-9, "{t:?}");
    }

    #[test]
    fn a_line_nothing_balances_and_a_balance_nothing_meets_are_refused() {
        let free = [Line { t0: 0.0, length: 1.0, held: false }; 2];
        assert!(tensions(&[eq(vec![10.0, 0.0], 5.0)], &free, &|l| format!("line {l}")).unwrap_err().contains("line 1"));
        let e = tensions(&[eq(vec![10.0, -10.0], 500.0), eq(vec![10.0, -10.0], 700.0)], &free, &|l| format!("line {l}")).unwrap_err();
        assert!(e.contains("not met"), "{e}");
    }

    #[test]
    fn a_balance_that_is_not_a_number_is_refused() {
        let free = [Line { t0: 0.0, length: 1.0, held: false }; 2];
        for (row, need) in [(vec![f64::NAN, -1.0], 1.0), (vec![f64::INFINITY, -1.0], 1.0), (vec![1.0, -1.0], f64::NAN)] {
            let e = tensions(&[eq(row.clone(), need), eq(vec![0.0, 1.0], 0.0)], &free, &|l| format!("line {l}")).unwrap_err();
            assert!(e.contains("not a finite number"), "{row:?} {need}: {e}");
        }
        let noisy = Balance { noise: f64::NAN, ..eq(vec![10.0, -10.0], 500.0) };
        let e = tensions(&[noisy, eq(vec![10.0, -10.0], 700.0)], &free, &|l| format!("line {l}")).unwrap_err();
        assert!(e.contains("not a finite number"), "{e}");
    }

    #[test]
    fn a_balance_of_any_finite_size_gives_its_tension_or_is_refused() {
        let one = [Line { t0: 50.0, length: 100.0, held: false }];
        let at = |row: f64, need: f64| tensions(&[eq(vec![row], need)], &one, &|l| format!("line {l}"));
        let pushes = at(1e200, -1e200).unwrap_err();
        assert!(pushes.contains("to push, by 1.000000 N"), "{pushes}");
        let (t, mode) = at(1e308, 1e308).unwrap();
        assert!((t[0] - 1.0).abs() < 1e-12 && mode == [None], "{t:?} {mode:?}");
        let (t, mode) = at(1e-200, 0.0).unwrap();
        assert!(t == [0.0] && mode == [None], "{t:?} {mode:?}");
        let (t, _) = at(1e-200, 1e-200).unwrap();
        assert!((t[0] - 1.0).abs() < 1e-12, "{t:?}");
        let e = at(1e-100, -1e250).unwrap_err();
        assert!(e.contains("not a finite number"), "{e}");
        let free = [Line { t0: 0.0, length: 1.0, held: false }; 2];
        let e = tensions(&[eq(vec![10.0, -10.0], 500.0), eq(vec![10.0, -10.0], 700.0), eq(vec![0.0, 1e-100], 1e250)], &free, &|l| format!("line {l}")).unwrap_err();
        assert!(e.contains("not a finite number"), "{e}");
    }

    #[test]
    fn a_line_not_a_finite_number_is_refused() {
        for (t0, length) in [(1e308, 100.0), (f64::INFINITY, 100.0), (f64::NAN, 100.0), (50.0, f64::NAN), (50.0, f64::INFINITY)] {
            let lines = [Line { t0, length, held: false }; 2];
            let e = tensions(&[eq(vec![10.0, -10.0], 500.0)], &lines, &|l| format!("line {l}")).unwrap_err();
            assert!(e.contains("not a finite number"), "{t0} {length}: {e}");
        }
        let long = [Line { t0: 50.0, length: 1e308, held: false }; 2];
        let (t, _) = tensions(&[eq(vec![10.0, -10.0], 500.0)], &long, &|l| format!("line {l}")).unwrap();
        assert!((t[0] - 75.0).abs() < 1e-9 && (t[1] - 25.0).abs() < 1e-9, "{t:?}");
        let short = [Line { t0: 50.0, length: 5e-324, held: false }; 2];
        let (t, _) = tensions(&[eq(vec![10.0, -10.0], 500.0)], &short, &|l| format!("line {l}")).unwrap();
        assert!((t[0] - 75.0).abs() < 1e-9 && (t[1] - 25.0).abs() < 1e-9, "{t:?}");
        let negative = [Line { t0: 50.0, length: -100.0, held: false }; 2];
        let e = tensions(&[eq(vec![10.0, -10.0], 500.0)], &negative, &|l| format!("line {l}")).unwrap_err();
        assert!(e.contains("not a finite number"), "{e}");
    }

    #[test]
    fn balances_near_the_largest_float_that_contradict_are_not_met() {
        let lines = [Line { t0: 50.0, length: 100.0, held: false }; 2];
        let eqs = [eq(vec![1.0, -1.0], 1e308), eq(vec![1.0, -1.0], -1e308), eq(vec![0.5, 0.5], 1.25e308)];
        let e = tensions(&eqs, &lines, &|l| format!("line {l}")).unwrap_err();
        assert!(e.contains("not met"), "{e}");
    }

    #[test]
    fn a_push_near_the_largest_float_is_refused() {
        let lines = [Line { t0: 0.0, length: 1.0, held: false }; 4];
        let eqs = [
            eq(vec![0.5, -0.5, 0.0, 0.0], -0.55e308),
            eq(vec![0.5, -0.5, 0.0, 0.0], -0.55e308),
            eq(vec![1.0 / 6.0, 1.0 / 6.0, -2.0 / 6.0, 0.1 / 6.0], -0.45e308),
            eq(vec![1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0, 0.0], 0.85e308),
            eq(vec![0.0, 0.0, 0.0, 1.0], 0.0),
            eq(vec![0.0, 0.0, 0.0, 1.0], 0.0),
            eq(vec![0.0, 0.0, 0.0, 1.0], 0.0),
        ];
        let e = tensions(&eqs, &lines, &|l| format!("line {l}")).unwrap_err();
        assert!(e.contains("line 0 to push"), "{e}");
    }

    #[test]
    fn a_lift_that_is_not_a_number_is_refused() {
        let t0 = [0.0, 0.0, 0.0, 0.0, 1.7e308];
        let lines: Vec<Line> = t0.iter().map(|&t0| Line { t0, length: 1.0, held: false }).collect();
        let eqs = [
            eq(vec![1.0, -1.0, 0.0, 0.0, 0.0], 0.0),
            eq(vec![0.0, 1.0, -1.0, 0.0, 0.0], 0.0),
            eq(vec![0.0, 0.0, 1.0, -1.0, 0.0], 0.0),
            eq(vec![1.0, 0.0, 0.0, 0.0, -0.1], 0.52e308),
        ];
        let e = tensions(&eqs, &lines, &|l| format!("line {l}")).unwrap_err();
        assert!(e.contains("not a finite number"), "{e}");
    }
}
