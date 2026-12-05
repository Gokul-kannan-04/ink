//! Unicode UAX #9 (P2-P3, W1-W7, N1-N2, I1-I2, L1); N0 omitted (bracket pairs split conservatively).

mod table;

// Matches Unicode Bidi_Class names.
#[allow(clippy::upper_case_acronyms)]
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub(super) enum Class {
    L,
    R,
    AL,
    EN,
    ES,
    ET,
    AN,
    CS,
    NSM,
    BN,
    B,
    S,
    WS,
    ON,
    X,
}

pub(super) fn class(c: char) -> Class {
    use Class::*;
    const ALL: [Class; 15] = [L, R, AL, EN, ES, ET, AN, CS, NSM, BN, B, S, WS, ON, X];
    let i = table::RUNS.partition_point(|&r| r >> 4 <= c as u32) - 1;
    ALL[(table::RUNS[i] & 15) as usize]
}

pub(super) fn levels(text: &str) -> Vec<(char, u8)> {
    use Class::*;
    let chars: Vec<(char, Class)> = text.chars().map(|c| (c, class(c))).filter(|&(_, k)| k != BN).collect();
    let orig: Vec<Class> = chars.iter().map(|&(_, k)| k).collect();
    let para = orig
        .iter()
        .find_map(|k| match k {
            L => Some(0u8),
            R | AL => Some(1),
            _ => None,
        })
        .unwrap_or(0);
    let e = if para == 0 { L } else { R };
    let mut t = orig.clone();
    let n = t.len();
    for i in 0..n {
        if t[i] == NSM {
            t[i] = if i == 0 { e } else { t[i - 1] };
        }
    }
    let mut strong = e;
    for k in t.iter_mut() {
        match *k {
            L | R | AL => strong = *k,
            EN if strong == AL => *k = AN,
            _ => {}
        }
    }
    for k in t.iter_mut().filter(|k| **k == AL) {
        *k = R;
    }
    for i in 1..n.saturating_sub(1) {
        let (a, b) = (t[i - 1], t[i + 1]);
        t[i] = match t[i] {
            ES if a == EN && b == EN => EN,
            CS if a == b && matches!(a, EN | AN) => a,
            k => k,
        };
    }
    let mut i = 0;
    while i < n {
        let end = (i..n).find(|&j| t[j] != ET).unwrap_or(n);
        if end > i && ((i > 0 && t[i - 1] == EN) || (end < n && t[end] == EN)) {
            t[i..end].fill(EN);
        }
        i = end.max(i + 1);
    }
    for k in t.iter_mut().filter(|k| matches!(k, ES | ET | CS)) {
        *k = ON;
    }
    let mut strong = e;
    for k in t.iter_mut() {
        match *k {
            L | R => strong = *k,
            EN if strong == L => *k = L,
            _ => {}
        }
    }
    let dir = |k: Class| if k == L { L } else { R };
    let mut i = 0;
    while i < n {
        let end = (i..n).find(|&j| !matches!(t[j], B | S | WS | ON)).unwrap_or(n);
        if end > i {
            let before = if i == 0 { e } else { dir(t[i - 1]) };
            let after = if end == n { e } else { dir(t[end]) };
            t[i..end].fill(if before == after { before } else { e });
        }
        i = end.max(i + 1);
    }
    let mut lv: Vec<u8> = t
        .iter()
        .map(|&k| match (para, k) {
            (0, R) => 1,
            (0, AN | EN) => 2,
            (0, _) => 0,
            (_, L | EN | AN) => 2,
            _ => 1,
        })
        .collect();
    let mut trailing = true;
    for i in (0..n).rev() {
        match orig[i] {
            S => {
                lv[i] = para;
                trailing = true;
            }
            WS if trailing => lv[i] = para,
            _ => trailing = false,
        }
    }
    chars.iter().zip(lv).map(|(&(c, _), l)| (c, l)).collect()
}
