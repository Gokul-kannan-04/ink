use super::bidi;
use super::face::Face;
use std::collections::HashMap;
use unicode_properties::{GeneralCategoryGroup, UnicodeGeneralCategory};

pub(super) struct Placed {
    pub id: u16,
    pub x: f64,
    pub y: f64,
    pub adv: f64,
    pub cluster: usize,
}

pub(super) fn shape(font: &harfrust::Font, key: &str, text: &str) -> Result<(Vec<Placed>, f64, usize), String> {
    let dir = direction(text)?.map_err(|(r, l)| {
        format!(
            "{text:?} runs both right to left ({}) and left to right ({}), which lettering does not order: set each direction as a lettering of its own",
            super::char_name(r as u32),
            super::char_name(l as u32)
        )
    })?;
    shape_in(font, key, text, dir)
}

pub(super) fn shape_in(font: &harfrust::Font, key: &str, text: &str, dir: harfrust::Direction) -> Result<(Vec<Placed>, f64, usize), String> {
    let sf = harfrust::ShaperFont::new(font);
    let mut buf = harfrust::Buffer::new();
    buf.push_str(text);
    buf.guess_segment_properties();
    buf.set_direction(dir);
    harfrust::shape(&sf, &mut buf, harfrust::ShapeOptions::new()).map_err(|e| format!("font {key} cannot shape {text:?}: {e:?}"))?;
    let (mut pen, mut placed, mut clusters) = (0.0, Vec::new(), Vec::<u32>::new());
    for (i, p) in buf.glyph_infos().iter().zip(buf.glyph_positions()) {
        if i.glyph_id == 0 {
            let c = text[i.cluster as usize..].chars().next().unwrap_or('?');
            return Err(format!("font {key} has no glyph for {}", super::char_name(c as u32)));
        }
        if clusters.last() != Some(&i.cluster) {
            clusters.push(i.cluster);
        }
        placed.push(Placed { id: i.glyph_id as u16, x: pen + p.x_offset as f64, y: p.y_offset as f64, adv: p.x_advance as f64, cluster: clusters.len() - 1 });
        pen += p.x_advance as f64;
    }
    Ok((placed, pen, clusters.len()))
}

pub(super) fn direction(text: &str) -> R<Result<harfrust::Direction, (char, char)>> {
    use bidi::Class::{B, X};
    use harfrust::Direction::{LeftToRight, RightToLeft};
    if let Some(c) = text.chars().find(|&c| matches!(c, '\u{61c}' | '\u{200e}' | '\u{200f}') || matches!(bidi::class(c), X | B)) {
        let what = if bidi::class(c) == B { "the end of a paragraph" } else { "a control of the direction text runs" };
        return Err(format!("{text:?} holds {}, {what}, which lettering does not follow", super::char_name(c as u32)));
    }
    let lv = bidi::levels(text);
    let (odd, even) = (lv.iter().find(|l| l.1 % 2 == 1), lv.iter().find(|l| l.1 % 2 == 0));
    Ok(match (odd, even) {
        (Some(r), Some(l)) => Err((r.0, l.0)),
        (Some(_), None) => Ok(RightToLeft),
        _ => Ok(LeftToRight),
    })
}

type R<T> = Result<T, String>;

const ENDS_EARLY: &str = "has a layout table ink cannot read (it ends early)";

fn rd(t: &[u8], at: usize) -> R<usize> {
    t.get(at..at + 2).map(|b| usize::from(u16::from_be_bytes([b[0], b[1]]))).ok_or_else(|| ENDS_EARLY.into())
}

fn rd32(t: &[u8], at: usize) -> R<usize> {
    t.get(at..at + 4).map(|b| u32::from_be_bytes([b[0], b[1], b[2], b[3]]) as usize).ok_or_else(|| ENDS_EARLY.into())
}

fn coverage(t: &[u8], at: usize) -> R<Vec<(u16, usize)>> {
    let mut out = Vec::new();
    match rd(t, at)? {
        1 => {
            for i in 0..rd(t, at + 2)? {
                out.push((rd(t, at + 4 + 2 * i)? as u16, i));
            }
        }
        2 => {
            for r in 0..rd(t, at + 2)? {
                let (start, end, first) = (rd(t, at + 4 + 6 * r)?, rd(t, at + 6 + 6 * r)?, rd(t, at + 8 + 6 * r)?);
                for g in start..=end {
                    out.push((g as u16, first + g - start));
                }
            }
        }
        f => return Err(format!("has a coverage table of format {f}")),
    }
    Ok(out)
}

fn classes(t: &[u8], at: usize) -> R<HashMap<u16, usize>> {
    let mut out = HashMap::new();
    match rd(t, at)? {
        1 => {
            let start = rd(t, at + 2)?;
            for i in 0..rd(t, at + 4)? {
                out.insert((start + i) as u16, rd(t, at + 6 + 2 * i)?);
            }
        }
        2 => {
            for r in 0..rd(t, at + 2)? {
                let (start, end, class) = (rd(t, at + 4 + 6 * r)?, rd(t, at + 6 + 6 * r)?, rd(t, at + 8 + 6 * r)?);
                for g in start..=end {
                    out.insert(g as u16, class);
                }
            }
        }
        f => return Err(format!("has a class definition of format {f}")),
    }
    Ok(out)
}

struct Layout<'a> {
    t: &'a [u8],
    ext: usize,
    name: &'static str,
}

impl<'a> Layout<'a> {
    fn new(t: &'a [u8], gsub: bool) -> R<Layout<'a>> {
        let name = if gsub { "GSUB" } else { "GPOS" };
        let (major, minor) = (rd(t, 0)?, rd(t, 2)?);
        if major != 1 || minor > 1 {
            return Err(format!("has a {name} table of version {major}.{minor}"));
        }
        Ok(Layout { t, ext: if gsub { 7 } else { 9 }, name })
    }

    fn lookups(&self) -> R<Vec<(usize, Vec<usize>)>> {
        (0..rd(self.t, rd(self.t, 8)?)?).map(|li| self.lookup(li)).collect()
    }

    fn lookup(&self, li: usize) -> R<(usize, Vec<usize>)> {
        let t = self.t;
        let list = rd(t, 8)?;
        let lookup = list + rd(t, list + 2 + 2 * li)?;
        let mut kind = rd(t, lookup)?;
        let wrapped = kind == self.ext;
        let mut inner = None;
        let mut out = Vec::new();
        for si in 0..rd(t, lookup + 4)? {
            let mut sub = lookup + rd(t, lookup + 6 + 2 * si)?;
            if wrapped {
                let (f, k) = (rd(t, sub)?, rd(t, sub + 2)?);
                if f != 1 || inner.is_some_and(|i| i != k) || k == self.ext {
                    return Err(format!("has an extension in {} lookup {li} ink cannot read", self.name));
                }
                inner = Some(k);
                sub += rd32(t, sub + 4)?;
            }
            out.push(sub);
        }
        if wrapped {
            kind = inner.unwrap_or(0);
        }
        Ok((kind, out))
    }

    fn feature_versions(&self) -> R<Vec<(usize, [u8; 4], Vec<usize>)>> {
        let t = self.t;
        let list = rd(t, 6)?;
        let read_lookups = |f: usize| (0..rd(t, f + 2)?).map(|j| rd(t, f + 4 + 2 * j)).collect::<R<Vec<usize>>>();
        let mut tags = Vec::new();
        let mut out = Vec::new();
        for i in 0..rd(t, list)? {
            let rec = list + 2 + 6 * i;
            let tag: [u8; 4] = t.get(rec..rec + 4).and_then(|b| b.try_into().ok()).ok_or(ENDS_EARLY)?;
            let lookups = read_lookups(list + rd(t, rec + 4)?)?;
            tags.push(tag);
            out.push((i, tag, lookups));
        }
        if rd(t, 2)? == 1 && rd32(t, 10)? != 0 {
            let fv = rd32(t, 10)?;
            for r in 0..rd32(t, fv + 4)? {
                let subst = fv + rd32(t, fv + 8 + 8 * r + 4)?;
                for k in 0..rd(t, subst + 4)? {
                    let at = subst + 6 + 6 * k;
                    let fi = rd(t, at)?;
                    let lookups = read_lookups(subst + rd32(t, at + 2)?)?;
                    let tag = *tags.get(fi).ok_or("has a feature variation of no feature")?;
                    out.push((fi, tag, lookups));
                }
            }
        }
        Ok(out)
    }

    fn required(&self) -> R<Vec<usize>> {
        let t = self.t;
        let list = rd(t, 4)?;
        let mut out = Vec::new();
        let mut langsys = |ls: usize| -> R<()> {
            let req = rd(t, ls + 2)?;
            if req != 0xffff {
                out.push(req);
            }
            Ok(())
        };
        for i in 0..rd(t, list)? {
            let script = list + rd(t, list + 2 + 6 * i + 4)?;
            let def = rd(t, script)?;
            if def != 0 {
                langsys(script + def)?;
            }
            for j in 0..rd(t, script + 2)? {
                langsys(script + rd(t, script + 4 + 6 * j + 4)?)?;
            }
        }
        Ok(out)
    }

    fn calls(&self, sub: usize, f: usize, chained: bool) -> R<Vec<usize>> {
        let t = self.t;
        let mut out = Vec::new();
        let records = |at: usize, n: usize, out: &mut Vec<usize>| -> R<()> {
            for k in 0..n {
                out.push(rd(t, at + 4 * k + 2)?);
            }
            Ok(())
        };
        let rule = |r: usize, out: &mut Vec<usize>| -> R<()> {
            if chained {
                let back = rd(t, r)?;
                let input = r + 2 + 2 * back;
                let ni = rd(t, input)?;
                let ahead = input + 2 + 2 * ni.saturating_sub(1);
                let na = rd(t, ahead)?;
                let recs = ahead + 2 + 2 * na;
                records(recs + 2, rd(t, recs)?, out)
            } else {
                let n = rd(t, r)?;
                records(r + 4 + 2 * n.saturating_sub(1), rd(t, r + 2)?, out)
            }
        };
        match (chained, f) {
            (_, 1 | 2) => {
                let (count_at, first) = match (chained, f) {
                    (_, 1) => (sub + 4, sub + 6),
                    (false, _) => (sub + 6, sub + 8),
                    (true, _) => (sub + 10, sub + 12),
                };
                for i in 0..rd(t, count_at)? {
                    let off = rd(t, first + 2 * i)?;
                    if off == 0 {
                        continue;
                    }
                    let set = sub + off;
                    for j in 0..rd(t, set)? {
                        let r = rd(t, set + 2 + 2 * j)?;
                        if r != 0 {
                            rule(set + r, &mut out)?;
                        }
                    }
                }
            }
            (false, 3) => {
                let n = rd(t, sub + 2)?;
                records(sub + 6 + 2 * n, rd(t, sub + 4)?, &mut out)?;
            }
            (true, 3) => {
                let back = rd(t, sub + 2)?;
                let input = sub + 4 + 2 * back;
                let ahead = input + 2 + 2 * rd(t, input)?;
                let recs = ahead + 2 + 2 * rd(t, ahead)?;
                records(recs + 2, rd(t, recs)?, &mut out)?;
            }
            _ => return Err(format!("has a contextual {} subtable of format {f}", self.name)),
        }
        Ok(out)
    }
}

// Default shaper runs 2 GSUB stages (rvrn + required, then rest + required) and 1 GPOS stage.
fn applications(layout: &Layout, gsub: bool, calls: &[Vec<usize>]) -> R<Vec<u64>> {
    let n = calls.len();
    let required = layout.required()?;
    let (mut first, mut rest) = (vec![false; n], vec![false; n]);
    for (fi, tag, ls) in layout.feature_versions()? {
        let req = required.contains(&fi);
        for l in ls {
            if l < n {
                if !gsub || &tag != b"rvrn" || req {
                    rest[l] = true;
                }
                if gsub && (&tag == b"rvrn" || req) {
                    first[l] = true;
                }
            }
        }
    }
    let stages: Vec<u64> = (0..n).map(|l| first[l] as u64 + rest[l] as u64).collect();
    let mut m = stages.clone();
    for (caller, cs) in calls.iter().enumerate() {
        for &c in cs {
            if c < n && !calls[c].is_empty() {
                return Err(format!("has a contextual lookup ({caller}) calling another ({c})"));
            }
            if c < n {
                m[c] += stages[caller];
            }
        }
    }
    Ok(m)
}

// OpenType ValueRecord: 0x8000 is VariationIndex device format.
fn value_at(t: &[u8], at: usize, f: usize, base: usize, dev: &dyn Fn(u16, u16) -> f64) -> R<[f64; 3]> {
    let mut v = [0.0f64; 8];
    let mut p = at;
    for (k, x) in v.iter_mut().enumerate() {
        if f & (1 << k) != 0 {
            let w = rd(t, p)?;
            *x = if k < 4 {
                w as u16 as i16 as f64
            } else if w == 0 {
                0.0
            } else {
                let d = base + w;
                if rd(t, d + 4)? == 0x8000 { dev(rd(t, d)? as u16, rd(t, d + 2)? as u16) } else { 0.0 }
            };
            p += 2;
        }
    }
    Ok([v[2] + v[6], v[0] + v[4], v[1] + v[5]])
}

// HarfBuzz casts exact values to f32 before rounding, which can shift values past 2^24.
pub(super) fn rounded(v: f64) -> [f64; 2] {
    let c = v as f32 as f64;
    [v.floor().min(c.floor()), v.ceil().max(c.ceil())]
}

fn value_len(f: usize) -> usize {
    2 * (f & 0xff).count_ones() as usize
}

pub(super) struct Bound {
    pub per_char: u64,
    pub advance: [f64; 2],
    pub dx: [f64; 2],
    pub dy: [f64; 2],
}

const SCRIPTS: &[harfrust::Script] = &[harfrust::Script::LATIN, harfrust::Script::GREEK, harfrust::Script::CYRILLIC, harfrust::Script::COMMON, harfrust::Script::INHERITED];

pub(super) fn bound(face: &Face, key: &str, chars: &str) -> R<Bound> {
    let refusal = |why: String| format!("{why}, which lettering-max does not bound: name the texts to check as cases");
    let font_says = |w: String| format!("font {key} {w}");
    let refused = |w: String| refusal(font_says(w));
    for t in [b"morx", b"mort", b"kerx", b"trak", b"kern"] {
        if face.table(t).is_some() {
            return Err(refused(format!("has a {} table", String::from_utf8_lossy(t))));
        }
    }
    let mut class = HashMap::new();
    if let Some(g) = face.table(b"GDEF") {
        let v = (rd(g, 0).map_err(font_says)?, rd(g, 2).map_err(font_says)?);
        if !matches!(v, (1, 0) | (1, 2) | (1, 3)) {
            return Err(refused(format!("has a GDEF table of version {}.{}", v.0, v.1)));
        }
        let at = rd(g, 4).map_err(font_says)?;
        if at != 0 {
            class = classes(g, at).map_err(refused)?;
        }
    }
    let is_mark = |g: u16| class.get(&g) == Some(&3);
    let font = face.font;
    for c in chars.chars().filter(|&c| c != '\n') {
        let name = super::char_name(c as u32);
        let Some(g) = face.glyph_index(c) else { return Err(format!("font {key} has no glyph for {name}")) };
        if c.general_category_group() == GeneralCategoryGroup::Mark || is_mark(g) {
            return Err(refusal(format!("{name} is a combining mark, placed on the letter before it")));
        }
        let sf = harfrust::ShaperFont::new(font);
        let mut buf = harfrust::Buffer::new();
        buf.push_str(&c.to_string());
        buf.guess_segment_properties();
        if let Some(sc) = buf.script()
            && !SCRIPTS.contains(&sc)
        {
            return Err(refusal(format!("{name} is in a script with its own shaping rules")));
        }
        buf.set_direction(harfrust::Direction::LeftToRight);
        harfrust::shape(&sf, &mut buf, harfrust::ShapeOptions::new()).map_err(|e| format!("font {key} cannot shape {name}: {e:?}"))?;
        if buf.glyph_infos().len() > 1 {
            return Err(refusal(format!("{name} sets as {} glyphs in font {key}", buf.glyph_infos().len())));
        }
    }
    let mut per_char = 1u64;
    if let Some(t) = face.table(b"GSUB") {
        let layout = Layout::new(t, true).map_err(refused)?;
        let lookups = layout.lookups().map_err(refused)?;
        let mut calls = vec![Vec::new(); lookups.len()];
        for (li, (kind, subs)) in lookups.iter().enumerate() {
            if matches!(kind, 5 | 6) {
                for &sub in subs {
                    let f = rd(t, sub).map_err(refused)?;
                    calls[li].extend(layout.calls(sub, f, *kind == 6).map_err(refused)?);
                }
            }
        }
        let m = applications(&layout, true, &calls).map_err(refused)?;
        for (li, (kind, subs)) in lookups.iter().enumerate() {
            let mut longest = 1u64;
            for &sub in subs {
                let f = rd(t, sub).map_err(refused)?;
                let outs = |sub: usize| -> R<Vec<(u16, Vec<u16>)>> {
                    let cov = coverage(t, sub + rd(t, sub + 2)?)?;
                    let list = |at: usize| -> R<Vec<u16>> { (0..rd(t, at)?).map(|k| rd(t, at + 2 + 2 * k).map(|g| g as u16)).collect() };
                    let mut out = Vec::new();
                    for (g, i) in cov {
                        let o = match (kind, f) {
                            (1, 1) => vec![(g as i32 + rd(t, sub + 4)? as u16 as i16 as i32) as u16],
                            (1, 2) => vec![rd(t, sub + 6 + 2 * i)? as u16],
                            (2, 1) | (3, 1) => list(sub + rd(t, sub + 6 + 2 * i)?)?,
                            (4, 1) => {
                                let set = sub + rd(t, sub + 6 + 2 * i)?;
                                (0..rd(t, set)?).map(|k| Ok(rd(t, set + rd(t, set + 2 + 2 * k)?)? as u16)).collect::<R<Vec<u16>>>()?
                            }
                            _ => unreachable!(),
                        };
                        out.push((g, o));
                    }
                    Ok(out)
                };
                let pairs = match (kind, f) {
                    (1, 1) | (1, 2) | (2, 1) | (3, 1) | (4, 1) => outs(sub).map_err(refused)?,
                    (5, 1..=3) | (6, 1..=3) => Vec::new(),
                    (8, 1) => {
                        let rev = || -> R<Vec<(u16, Vec<u16>)>> {
                            let back = rd(t, sub + 4)?;
                            let ahead = sub + 6 + 2 * back;
                            let subs = ahead + 2 + 2 * rd(t, ahead)?;
                            coverage(t, sub + rd(t, sub + 2)?)?.into_iter().map(|(g, i)| Ok((g, vec![rd(t, subs + 2 + 2 * i)? as u16]))).collect()
                        };
                        rev().map_err(refused)?
                    }
                    _ => return Err(refused(format!("has a GSUB lookup ({li}) of type {kind}, format {f}, not read here"))),
                };
                for (g, o) in pairs {
                    if *kind == 2 {
                        longest = longest.max(o.len() as u64);
                    }
                    if m[li] > 0
                        && !is_mark(g)
                        && let Some(x) = o.into_iter().find(|&x| is_mark(x))
                    {
                        return Err(refused(format!("substitutes glyph {x}, a mark, for glyph {g}")));
                    }
                }
            }
            for _ in 0..m[li].min(64) {
                per_char = per_char.saturating_mul(longest);
            }
        }
    }
    let (mut advance, mut dx, mut dy) = ([0.0f64; 2], [0.0f64; 2], [0.0f64; 2]);
    if let Some(t) = face.table(b"GPOS") {
        let layout = Layout::new(t, false).map_err(refused)?;
        let lookups = layout.lookups().map_err(refused)?;
        let m = applications(&layout, false, &vec![Vec::new(); lookups.len()]).map_err(refused)?;
        let store = face.var_store().map_err(refused)?;
        let coords = face.coords();
        let delta = |outer: u16, inner: u16| store.as_ref().map_or(0.0, |s| Face::delta(s, coords, outer, inner));
        let below = |outer: u16, inner: u16| rounded(delta(outer, inner))[0];
        let above = |outer: u16, inner: u16| rounded(delta(outer, inner))[1];
        for (li, (kind, subs)) in lookups.iter().enumerate() {
            let mut sides: [Vec<[f64; 3]>; 2] = [Vec::new(), Vec::new()];
            for &sub in subs {
                let f = rd(t, sub).map_err(refused)?;
                let read = |dev: &dyn Fn(u16, u16) -> f64, sides: &mut [Vec<[f64; 3]>; 2]| -> R<()> {
                    match (kind, f) {
                        (1, 1) => sides[0].push(value_at(t, sub + 6, rd(t, sub + 4)?, sub, dev)?),
                        (1, 2) => {
                            let vf = rd(t, sub + 4)?;
                            for i in 0..rd(t, sub + 6)? {
                                sides[0].push(value_at(t, sub + 8 + i * value_len(vf), vf, sub, dev)?);
                            }
                        }
                        (2, 1) => {
                            let (f1, f2) = (rd(t, sub + 4)?, rd(t, sub + 6)?);
                            let rec = 2 + value_len(f1) + value_len(f2);
                            for k in 0..rd(t, sub + 8)? {
                                let set = sub + rd(t, sub + 10 + 2 * k)?;
                                for i in 0..rd(t, set)? {
                                    let at = set + 2 + i * rec + 2;
                                    sides[0].push(value_at(t, at, f1, set, dev)?);
                                    sides[1].push(value_at(t, at + value_len(f1), f2, set, dev)?);
                                }
                            }
                        }
                        (2, 2) => {
                            let (f1, f2) = (rd(t, sub + 4)?, rd(t, sub + 6)?);
                            let rec = value_len(f1) + value_len(f2);
                            for i in 0..rd(t, sub + 12)? * rd(t, sub + 14)? {
                                let at = sub + 16 + i * rec;
                                sides[0].push(value_at(t, at, f1, sub, dev)?);
                                sides[1].push(value_at(t, at + value_len(f1), f2, sub, dev)?);
                            }
                        }
                        _ => {}
                    }
                    Ok(())
                };
                match (kind, f) {
                    (1, 1) | (1, 2) | (2, 1) | (2, 2) => {
                        read(&below, &mut sides).map_err(refused)?;
                        read(&above, &mut sides).map_err(refused)?;
                    }
                    (3, _) => return Err(refused("joins glyphs by cursive attachment".into())),
                    (4, 1) | (5, 1) | (6, 1) => {
                        let cov = coverage(t, sub + rd(t, sub + 2).map_err(refused)?).map_err(refused)?;
                        if let Some((g, _)) = cov.into_iter().find(|&(g, _)| !is_mark(g)) {
                            return Err(refused(format!("positions glyph {g} as a mark, though it is not one")));
                        }
                    }
                    (7, _) | (8, _) => return Err(refused(format!("positions glyphs by context (GPOS lookup {li})"))),
                    _ => return Err(refused(format!("has a GPOS lookup ({li}) of type {kind}, format {f}, not read here"))),
                }
            }
            let times = m[li] as f64;
            for side in sides {
                for (k, r) in [&mut advance, &mut dx, &mut dy].into_iter().enumerate() {
                    let lo = side.iter().map(|x| x[k]).fold(0.0f64, f64::min);
                    let hi = side.iter().map(|x| x[k]).fold(0.0f64, f64::max);
                    r[0] += times * lo;
                    r[1] += times * hi;
                }
            }
        }
    }
    Ok(Bound { per_char, advance, dx, dy })
}
