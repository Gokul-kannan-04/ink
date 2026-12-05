use super::*;

pub(super) fn exact_moving_frame(v: &mut ModelView, claim: &Claim, span: (f64, f64), tol: Option<f64>) -> Option<(std::collections::HashMap<u32, u32>, [u32; 3], f64)> {
    let (Claim::Disjoint(a, b) | Claim::Clearance(a, b, _) | Claim::Touches(a, b) | Claim::Subset(a, b) | Claim::Overlaps(a, b)) = *claim else { return None };
    let over = Ctx { t_span: Some(span), ..v.ctx.clone() };
    let placements = v.doc.placements();
    let id = v.doc.identity();
    let has_non_iso_const_link = |v: &mut ModelView, w: u32, at: Xf| -> bool {
        let Some(label) = v.doc.placed_labels.get(&w).cloned() else { return false };
        let Ok(items) = v.doc.items(&label) else { return false };
        if items.len() != 1 || items[0].links.is_empty() {
            return false;
        }
        let links = items[0].links.clone();
        if !links.iter().all(|l| ink_kernel::rigid::finite_over(&v.doc.g, l.at.r.iter().flatten().chain(&l.at.t), &over))
            || links.iter().fold(id, |x, l| v.doc.compose(&l.at, &x)) != at
        {
            return false;
        }
        links.iter().any(|l| {
            (!moving(&v.doc.g, &l.at) && Isometry::over(&v.doc.g, &l.at.r, &l.at.t, &over).is_none())
                || l.joint.as_ref().is_some_and(|j| !moving(&v.doc.g, &j.anchor) && Isometry::over(&v.doc.g, &j.anchor.r, &j.anchor.t, &over).is_none())
        })
    };
    let mut frames: Vec<Xf> = Vec::new();
    let mut checked_xf: std::collections::HashSet<Xf> = std::collections::HashSet::new();
    for s in [a, b] {
        let within: std::collections::HashSet<u32> = v.doc.g.reachable(&[s]).into_iter().collect();
        let mut moving_placed: Vec<(u32, Xf)> = placements.iter().filter(|(w, p)| within.contains(w) && moving(&v.doc.g, &p.at)).map(|(w, p)| (*w, p.at)).collect();
        moving_placed.sort_by_key(|(w, _)| !v.doc.placed_labels.contains_key(w));
        for (w, xf) in moving_placed {
            if frames.contains(&xf) {
                break;
            }
            if !checked_xf.insert(xf) {
                continue;
            }
            if !has_non_iso_const_link(v, w, xf)
                && let Some(iso) = Isometry::over(&v.doc.g, &xf.r, &xf.t, &over)
            {
                frames.push(Xf { r: *iso.r(), t: *iso.t() });
                break;
            }
        }
    }
    frames.dedup();
    if frames.is_empty() {
        return None;
    }
    let read: std::collections::HashSet<u32> = v.doc.g.reachable(&[a, b]).into_iter().collect();
    let mut placed: Vec<((u32, Xf), u32)> = placements.iter().filter(|(w, _)| read.contains(w)).map(|(w, p)| ((p.shape, p.at), *w)).collect();
    if !placed.iter().all(|((_, xf), _)| ink_kernel::rigid::finite_over(&v.doc.g, xf.r.iter().flatten().chain(&xf.t), &over)) {
        return None;
    }
    let g = &v.doc.g;
    for s in [a, b] {
        let within: std::collections::HashSet<u32> = g.reachable(&[s]).into_iter().collect();
        if !placed.iter().any(|(_, w)| within.contains(w)) && g.depends_on(s, |x| matches!(x, Var::X | Var::Y | Var::Z)) {
            placed.push(((s, id), s));
        }
    }
    frames.push(id);
    let own = placed.iter().any(|((f, _), _)| v.doc.g.depends_on(*f, |x| matches!(x, Var::T)));
    let empty_hints = Hints::new();
    let mut first = None;
    for (i, fa) in frames.into_iter().enumerate() {
        let rels = relative(v, fa, &placed, &empty_hints, &over);
        let axes_map = axes_of_rels(&v.doc.g, &rels, &over);
        let may = !own && rels.iter().all(|(_, _, rel, _)| rel.as_ref().is_none_or(|rel| !moving(&v.doc.g, rel) || axes_map.get(rel).copied().flatten().is_some()));
        if i > 0 && !may {
            continue;
        }
        let m = in_frame(v, claim, fa, rels, &axes_map, &empty_hints, span, tol, &over, false);
        let g = &mut v.doc.g;
        let still = may
            && [a, b].into_iter().all(|s| {
                let s = g.replace(s, &m.0);
                !g.depends_on(s, |x| matches!(x, Var::T))
            });
        if still {
            return Some(m);
        }
        first.get_or_insert(m);
    }
    first
}

pub(super) fn moving_frame(v: &mut ModelView, claim: &Claim, span: (f64, f64), tol: Option<f64>) -> Option<(std::collections::HashMap<u32, u32>, [u32; 3], f64)> {
    let (Claim::Disjoint(a, b) | Claim::Clearance(a, b, _) | Claim::Touches(a, b) | Claim::Subset(a, b) | Claim::Overlaps(a, b)) = *claim else { return None };
    let over = Ctx { t_span: Some(span), ..v.ctx.clone() };
    let placements = v.doc.placements();
    let read: std::collections::HashSet<u32> = v.doc.g.reachable(&[a, b]).into_iter().collect();
    let mut placed: Vec<((u32, Xf), u32)> = placements.iter().filter(|(w, _)| read.contains(w)).map(|(w, p)| ((p.shape, p.at), *w)).collect();
    if !placed.iter().all(|((_, xf), _)| ink_kernel::rigid::finite_over(&v.doc.g, xf.r.iter().flatten().chain(&xf.t), &over)) {
        return None;
    }
    if !placed.iter().any(|((_, xf), _)| moving(&v.doc.g, xf)) {
        return None;
    }
    let mut candidates = candidate_frames(v, [a, b], &placements, span, &over);
    let identity = v.doc.identity();
    let g = &v.doc.g;
    for s in [a, b] {
        let within: std::collections::HashSet<u32> = g.reachable(&[s]).into_iter().collect();
        if !placed.iter().any(|(_, w)| within.contains(w)) && g.depends_on(s, |x| matches!(x, Var::X | Var::Y | Var::Z)) {
            placed.push(((s, identity), s));
        }
    }
    if !candidates.iter().any(|(fa, _, _)| *fa == identity) {
        candidates.push((identity, std::collections::HashMap::new(), false));
    }
    let own = placed.iter().any(|((f, _), _)| v.doc.g.depends_on(*f, |x| matches!(x, Var::T)));
    let world_score = motion_travel(&v.doc.g, &[a, b], &over);
    let mut best: Option<((std::collections::HashMap<u32, u32>, [u32; 3], f64), (usize, f64))> = None;
    for (i, (fa, hints, exact_full)) in candidates.into_iter().enumerate() {
        let rels = relative(v, fa, &placed, &hints, &over);
        let axes_map = axes_of_rels(&v.doc.g, &rels, &over);
        let exact_may = !own && rels.iter().all(|(_, _, rel, _)| rel.as_ref().is_none_or(|rel| !moving(&v.doc.g, rel) || axes_map.get(rel).copied().flatten().is_some()));
        let near_may = !own
            && tol.is_some()
            && rels
                .iter()
                .any(|(_, _, rel, _)| rel.as_ref().is_some_and(|rel| moving(&v.doc.g, rel) && (Axes::near(v, rel, span).is_some() || !hints.is_empty() || fa != identity)));
        if (i > 0 || !exact_full) && !exact_may && !near_may {
            continue;
        }
        let m = in_frame(v, claim, fa, rels, &axes_map, &hints, span, tol, &over, true);
        let g = &mut v.doc.g;
        let mapped = [g.replace(a, &m.0), g.replace(b, &m.0)];
        let score = motion_travel(g, &mapped, &over);
        let still = score.0 == 0;
        if still && m.2 == 0.0 {
            return Some(m);
        }
        let improves_world = score.0 < world_score.0 || (score.0 == world_score.0 && score.1.is_finite() && score.1 < 0.9 * world_score.1);
        if !exact_full && !improves_world {
            continue;
        }
        let better = match &best {
            None => true,
            Some((bm, bs)) => {
                let b_still = bs.0 == 0;
                if still != b_still {
                    still
                } else if still {
                    m.2 < bm.2
                } else if score.1.is_finite() && score.1 < 0.5 * bs.1 {
                    true
                } else if bs.1.is_finite() && bs.1 < 0.5 * score.1 {
                    false
                } else if score.0 != bs.0 {
                    score.0 < bs.0
                } else if (m.2 == 0.0) != (bm.2 == 0.0) {
                    m.2 == 0.0
                } else {
                    m.2 < bm.2
                }
            }
        };
        if better {
            best = Some((m, score));
        }
    }
    best.map(|(m, _)| m)
}

fn axes_of_rels(g: &ink_core::graph::Graph, rels: &[Rel], over: &Ctx) -> std::collections::HashMap<Xf, Option<Axes>> {
    let mut map = std::collections::HashMap::new();
    for (_, _, rel, _) in rels {
        if let Some(rel) = rel.filter(|r| moving(g, r)) {
            map.entry(rel).or_insert_with(|| Axes::of(g, &rel, over));
        }
    }
    map
}

type Hints = std::collections::HashMap<u32, (Xf, bool)>;

fn signed_perm_term(g: &mut ink_core::graph::Graph, terms: impl IntoIterator<Item = (f64, u32)>) -> u32 {
    let (s, n) = terms.into_iter().find(|(s, _)| *s != 0.0).expect("a signed permutation has one term a row");
    if s > 0.0 { n } else { g.neg(n) }
}

fn candidate_frames(v: &mut ModelView, sides: [u32; 2], placements: &[(u32, crate::Placed)], span: (f64, f64), over: &Ctx) -> Vec<(Xf, Hints, bool)> {
    let mut out: Vec<(Xf, Hints, bool)> = Vec::new();
    let mut push = |xf: Xf, hint: Option<(u32, Xf, bool)>, exact_full: bool| {
        if let Some((_, hints, ef)) = out.iter_mut().find(|(f, _, _)| *f == xf) {
            *ef |= exact_full;
            if let Some((w, h, exact)) = hint {
                hints
                    .entry(w)
                    .and_modify(|e| {
                        if exact && !e.1 {
                            *e = (h, true);
                        }
                    })
                    .or_insert((h, exact));
            }
            return;
        }
        let mut hints = std::collections::HashMap::new();
        if let Some((w, h, exact)) = hint {
            hints.insert(w, (h, exact));
        }
        out.push((xf, hints, exact_full));
    };
    let id = v.doc.identity();
    let links_of = |v: &mut ModelView, w: u32, at: Xf| -> Option<Vec<crate::Link>> {
        let label = v.doc.placed_labels.get(&w)?.clone();
        let items = v.doc.items(&label).ok()?;
        if items.len() != 1 {
            return None;
        }
        let links = items[0].links.clone();
        if !links.is_empty()
            && links.iter().all(|l| ink_kernel::rigid::finite_over(&v.doc.g, l.at.r.iter().flatten().chain(&l.at.t), over))
            && links.iter().fold(id, |x, l| v.doc.compose(&l.at, &x)) == at
        {
            Some(links)
        } else {
            None
        }
    };
    let mut cached_links: std::collections::HashMap<(u32, Xf), Option<Vec<crate::Link>>> = std::collections::HashMap::new();
    let mut checked_full: std::collections::HashSet<Xf> = std::collections::HashSet::new();
    for s in sides {
        let within: std::collections::HashSet<u32> = v.doc.g.reachable(&[s]).into_iter().collect();
        let mut moving_placed: Vec<(u32, Xf)> = placements.iter().filter(|(w, p)| within.contains(w) && moving(&v.doc.g, &p.at)).map(|(w, p)| (*w, p.at)).collect();
        moving_placed.sort_by_key(|(w, _)| !v.doc.placed_labels.contains_key(w));
        for (w, xf) in moving_placed {
            let links = cached_links.entry((w, xf)).or_insert_with(|| links_of(v, w, xf));
            if !checked_full.insert(xf) {
                continue;
            }
            let skip = links.as_ref().is_some_and(|ls| {
                ls.len() > 1
                    && ls.iter().any(|l| {
                        (!moving(&v.doc.g, &l.at) && Isometry::over(&v.doc.g, &l.at.r, &l.at.t, over).is_none())
                            || l.joint.as_ref().is_some_and(|j| !moving(&v.doc.g, &j.anchor) && Isometry::over(&v.doc.g, &j.anchor.r, &j.anchor.t, over).is_none())
                    })
            });
            if !skip && let Some(iso) = Isometry::over(&v.doc.g, &xf.r, &xf.t, over) {
                push(Xf { r: *iso.r(), t: *iso.t() }, None, true);
                break;
            }
        }
    }
    let k = v.t_param();
    let t_mid = ink_core::eval::span_mid(span);
    let mut linked_ats: std::collections::HashSet<Xf> = std::collections::HashSet::new();
    let mut unlinked_ats: Vec<Xf> = Vec::new();
    for s in sides {
        let within: std::collections::HashSet<u32> = v.doc.g.reachable(&[s]).into_iter().collect();
        let moving_placed: Vec<(u32, Xf)> = placements.iter().filter(|(w, p)| within.contains(w) && moving(&v.doc.g, &p.at)).map(|(w, p)| (*w, p.at)).collect();
        for (w, at) in moving_placed {
            if let Some(links) = cached_links.remove(&(w, at)).flatten().or_else(|| links_of(v, w, at)) {
                linked_ats.insert(at);
                // Composing exact-isometry factors via `frame_bin` stays an exact isometry
                // when finite, avoiding polynomial blowup in `Isometry::over`.
                let mut prefix = id;
                let mut prefix_iso = true;
                let mut proj_prefix = id;
                let mut proj_iso = true;
                let mut projected = false;
                let is_iso = |g: &ink_core::graph::Graph, xf: &Xf| Isometry::over(g, &xf.r, &xf.t, over).is_some();
                let is_finite = |g: &ink_core::graph::Graph, xf: &Xf| ink_kernel::rigid::finite_over(g, xf.r.iter().flatten().chain(&xf.t), over);
                for (idx, l) in links.iter().enumerate() {
                    let rest_moves = links[idx + 1..].iter().any(|lk| moving(&v.doc.g, &lk.at));
                    if !moving(&v.doc.g, &l.at) && !rest_moves {
                        break;
                    }
                    let tail = |v: &mut ModelView, start: usize, seed: Xf| -> Xf { links[start..].iter().fold(seed, |acc, lk| v.doc.compose(&lk.at, &acc)) };
                    let project_const = |v: &mut ModelView, xf: &Xf| -> Option<Xf> {
                        if moving(&v.doc.g, xf) {
                            return None;
                        }
                        if Isometry::over(&v.doc.g, &xf.r, &xf.t, over).is_some() {
                            return Some(*xf);
                        }
                        let (rm, _) = eval_xf_at(&v.doc.g, xf, &v.ctx, k, t_mid);
                        let r = exact_const_rotation(&mut v.doc.g, rm)?;
                        let cand = Xf { r, t: xf.t };
                        Isometry::over(&v.doc.g, &cand.r, &cand.t, over).map(|_| cand)
                    };
                    let joint_ok = l.joint.as_ref().is_some_and(|j| {
                        let moved = v.doc.compose(&j.below, &j.motion);
                        v.doc.compose(&moved, &j.anchor) == l.at
                    });
                    if let Some(j) = l.joint.as_ref().filter(|_| joint_ok) {
                        let below_before = {
                            let m = v.doc.compose(&j.below, &j.motion);
                            links[idx + 1..].iter().fold(m, |acc, lk| v.doc.compose(&lk.at, &acc))
                        };
                        let below_after = links[idx + 1..].iter().fold(j.below, |acc, lk| v.doc.compose(&lk.at, &acc));
                        let anc_iso = is_iso(&v.doc.g, &j.anchor);
                        let mot_iso = is_iso(&v.doc.g, &j.motion);
                        let bel_iso = is_iso(&v.doc.g, &j.below);
                        let before = v.doc.compose(&j.anchor, &prefix);
                        let before_iso = prefix_iso && anc_iso && is_finite(&v.doc.g, &before);
                        if before_iso && moving(&v.doc.g, &before) {
                            push(before, Some((w, below_before, true)), false);
                        }
                        let after = v.doc.compose(&j.motion, &before);
                        let after_iso = before_iso && mot_iso && is_finite(&v.doc.g, &after);
                        if after_iso && moving(&v.doc.g, &after) {
                            push(after, Some((w, below_after, true)), false);
                        }
                        prefix = v.doc.compose(&l.at, &prefix);
                        prefix_iso = after_iso && bel_iso && is_finite(&v.doc.g, &prefix);
                        if let Some(p_anc) = project_const(v, &j.anchor) {
                            if p_anc != j.anchor {
                                projected = true;
                            }
                            let p_before = v.doc.compose(&p_anc, &proj_prefix);
                            let p_before_iso = proj_iso && is_finite(&v.doc.g, &p_before);
                            if projected && p_before_iso && moving(&v.doc.g, &p_before) {
                                push(p_before, Some((w, below_before, false)), false);
                            }
                            let p_after = v.doc.compose(&j.motion, &p_before);
                            let p_after_iso = p_before_iso && mot_iso && is_finite(&v.doc.g, &p_after);
                            if projected && p_after_iso && moving(&v.doc.g, &p_after) {
                                push(p_after, Some((w, below_after, false)), false);
                            }
                            let (p_below, p_bel_iso) = if rest_moves {
                                match project_const(v, &j.below) {
                                    Some(pb) => (pb, true),
                                    None => (j.below, bel_iso),
                                }
                            } else {
                                (j.below, bel_iso)
                            };
                            if p_below != j.below {
                                projected = true;
                            }
                            proj_prefix = v.doc.compose(&p_below, &p_after);
                            proj_iso = p_after_iso && p_bel_iso && is_finite(&v.doc.g, &proj_prefix);
                        } else {
                            let l_iso = anc_iso && mot_iso && bel_iso;
                            proj_prefix = v.doc.compose(&l.at, &proj_prefix);
                            proj_iso = proj_iso && l_iso && is_finite(&v.doc.g, &proj_prefix);
                        }
                    } else {
                        let l_iso = is_iso(&v.doc.g, &l.at);
                        if let Some(p_l) = project_const(v, &l.at) {
                            if p_l != l.at {
                                projected = true;
                            }
                            proj_prefix = v.doc.compose(&p_l, &proj_prefix);
                            proj_iso = proj_iso && is_finite(&v.doc.g, &proj_prefix);
                        } else {
                            proj_prefix = v.doc.compose(&l.at, &proj_prefix);
                            proj_iso = proj_iso && l_iso && is_finite(&v.doc.g, &proj_prefix);
                        }
                        prefix = v.doc.compose(&l.at, &prefix);
                        prefix_iso = prefix_iso && l_iso && is_finite(&v.doc.g, &prefix);
                    }
                    let below = tail(v, idx + 1, id);
                    if prefix != at && prefix_iso && moving(&v.doc.g, &prefix) {
                        push(prefix, Some((w, below, true)), false);
                    }
                    if projected && proj_iso && moving(&v.doc.g, &proj_prefix) {
                        push(proj_prefix, Some((w, below, false)), false);
                    }
                }
            } else {
                unlinked_ats.push(at);
            }
        }
    }
    let mut seen_unlinked: std::collections::HashSet<Xf> = std::collections::HashSet::new();
    for at in unlinked_ats {
        if linked_ats.contains(&at) || !seen_unlinked.insert(at) {
            continue;
        }
        if Isometry::over(&v.doc.g, &at.r, &at.t, over).is_none()
            && let Some(axes) = Axes::near(v, &at, span)
        {
            let zero = v.doc.g.constant(0.0);
            let (_, rel_seen) = axes.seen(&mut v.doc.g, zero, &at);
            if let Some(wound) = propose_winding(&mut v.doc.g, rel_seen.r[0][0], rel_seen.r[1][0], over) {
                let tk = v.doc.g.var(Var::Param(k));
                let r_spin_0 = exact_z_turn(&mut v.doc.g, &wound, 0.0);
                let r_spin_k = Xf { r: r_spin_0.map(|row| row.map(|n| v.doc.g.subst(n, &[(Var::T, tk)]))), t: [v.doc.g.constant(0.0); 3] };
                let at_k = Xf { r: rel_seen.r.map(|row| row.map(|n| v.doc.g.subst(n, &[(Var::T, tk)]))), t: rel_seen.t.map(|n| v.doc.g.subst(n, &[(Var::T, tk)])) };
                let (rs, _) = eval_xf_at(&v.doc.g, &r_spin_k, &v.ctx, k, t_mid);
                let (ra, _) = eval_xf_at(&v.doc.g, &at_k, &v.ctx, k, t_mid);
                let r_z = exact_z_turn(&mut v.doc.g, &wound, phase_deg(&rs, &ra));
                let (m, p) = (axes.frame, axes.own);
                let r_world =
                    std::array::from_fn(|i| std::array::from_fn(|j| signed_perm_term(&mut v.doc.g, (0..3).flat_map(|a| (0..3).map(move |b| (m[i][a] * p[j][b], r_z[a][b]))))));
                let cand = Xf { r: r_world, t: at.t };
                if moving(&v.doc.g, &cand) && Isometry::over(&v.doc.g, &cand.r, &cand.t, over).is_some() {
                    push(cand, None, false);
                }
            }
        }
    }
    out
}

fn motion_travel(g: &ink_core::graph::Graph, roots: &[u32], over: &Ctx) -> (usize, f64) {
    let moving_sides = roots.iter().filter(|&&r| g.depends_on(r, |x| matches!(x, Var::T))).count();
    if moving_sides == 0 {
        return (0, 0.0);
    }
    let mut angles = std::collections::HashSet::new();
    for n in g.reachable(roots) {
        if let Node::Un(UnOp::Sin | UnOp::Cos, a) = g.nodes[n as usize]
            && g.depends_on(a, |x| matches!(x, Var::T))
        {
            angles.insert(a);
        }
    }
    let travel: f64 = angles
        .into_iter()
        .map(|a| {
            let iv = ink_core::eval::eval_interval(&Tape::new(g, a), over, [interval::I::point(0.0); 3], None);
            if iv.lo.is_finite() && iv.hi.is_finite() { (iv.hi - iv.lo).max(0.0) } else { f64::INFINITY }
        })
        .sum();
    (moving_sides, travel)
}

type Rel = (u32, u32, Option<Xf>, Option<[u32; 3]>);

fn relative(v: &mut ModelView, fa: Xf, placed: &[((u32, Xf), u32)], hints: &Hints, over: &Ctx) -> Vec<Rel> {
    let over = over.clone();
    let identity = v.doc.identity();
    let mut rels: Vec<Rel> = Vec::with_capacity(placed.len());
    for &((f, xf), w) in placed {
        if xf == fa {
            rels.push((w, f, None, None));
            continue;
        }
        if fa == identity {
            rels.push((w, f, Some(xf), None));
            continue;
        }
        if let Some(&(below, true)) = hints.get(&w) {
            let rel = if below == identity { None } else { Some(below) };
            rels.push((w, f, rel, None));
            continue;
        }
        let g = &mut v.doc.g;
        let dot = |g: &mut ink_core::graph::Graph, u: [u32; 3], w: [u32; 3]| {
            let p: Vec<u32> = (0..3).map(|k| g.bin_real(BinOp::Mul, u[k], w[k])).collect();
            let s = g.bin_real(BinOp::Add, p[0], p[1]);
            g.bin_real(BinOp::Add, s, p[2])
        };
        let col = |m: &[[u32; 3]; 3], j: usize| [m[0][j], m[1][j], m[2][j]];
        let d: [u32; 3] = std::array::from_fn(|k| g.bin_real(BinOp::Sub, xf.t[k], fa.t[k]));
        let r: [[u32; 3]; 3] = std::array::from_fn(|i| std::array::from_fn(|j| dot(g, col(&fa.r, i), col(&xf.r, j))));
        let t: [u32; 3] = std::array::from_fn(|i| dot(g, col(&fa.r, i), d));
        let is_projected = hints.values().any(|&(_, exact)| !exact);
        let rel = if is_projected {
            Xf { r, t }
        } else {
            let entries: Vec<u32> = r.iter().flatten().copied().chain(t).collect();
            match ink_kernel::rigid::simplified(g, &entries, &over) {
                Some(e) => Xf { r: std::array::from_fn(|i| std::array::from_fn(|j| e[3 * i + j])), t: [e[9], e[10], e[11]] },
                None => Xf { r, t },
            }
        };
        let fixed = |g: &ink_core::graph::Graph, n: u32| g.enclosed_constant(n).is_some() || ink_kernel::rigid::constant_over(g, n, &over).is_some();
        let own = xf.r.iter().flatten().chain(&d).all(|&n| fixed(g, n)).then(|| {
            let zero = g.constant(0.0);
            std::array::from_fn(|i| {
                let s = dot(g, col(&xf.r, i), d);
                g.bin_real(BinOp::Sub, zero, s)
            })
        });
        rels.push((w, f, Some(rel), own));
    }
    rels
}

fn moving(g: &ink_core::graph::Graph, xf: &Xf) -> bool {
    xf.r.iter().flatten().chain(&xf.t).any(|&n| g.depends_on(n, |x| matches!(x, Var::T)))
}

// Internal frame-rewriting helper taking precomputed relative placements, axes, hints, and tolerance.
#[allow(clippy::too_many_arguments)]
fn in_frame(
    v: &mut ModelView,
    claim: &Claim,
    fa: Xf,
    rels: Vec<Rel>,
    axes_map: &std::collections::HashMap<Xf, Option<Axes>>,
    hints: &Hints,
    span: (f64, f64),
    tol: Option<f64>,
    over: &Ctx,
    allow_near: bool,
) -> (std::collections::HashMap<u32, u32>, [u32; 3], f64) {
    let over = over.clone();
    let moves = |v: &ModelView, xf: &Xf| moving(&v.doc.g, xf);
    let about_z = |v: &ModelView, rel: &Xf| Isometry::over(&v.doc.g, &rel.r, &rel.t, &over).filter(|_| ink_kernel::rigid::constant_over(&v.doc.g, rel.r[2][2], &over) == Some(1.0));
    let mut seen: std::collections::HashMap<u32, (Axes, u32, Xf, Xf)> = std::collections::HashMap::new();
    for (w, f, rel, _) in &rels {
        let Some(rel) = rel.filter(|rel| moves(v, rel)) else { continue };
        let Some(axes) = axes_map.get(&rel).copied().flatten() else { continue };
        let (f, rel) = axes.seen(&mut v.doc.g, *f, &rel);
        if let Some(turn) = about_z(v, &rel) {
            seen.insert(*w, (axes, f, rel, Xf { r: *turn.r(), t: *turn.t() }));
        }
    }
    let exact: std::collections::HashMap<u32, [u32; 3]> = rels
        .iter()
        .filter_map(|(w, _, rel, own)| {
            let rel = rel.as_ref().filter(|rel| moving(&v.doc.g, rel))?;
            let unfixed = !rel.t.iter().all(|&n| v.doc.g.enclosed_constant(n).is_some() || ink_kernel::rigid::constant_over(&v.doc.g, n, &over).is_some());
            own.filter(|_| unfixed).map(|k| (*w, k))
        })
        .collect();
    let mut pivots: std::collections::HashMap<u32, Pivot> = std::collections::HashMap::new();
    for (w, (_, f, rel, _)) in &seen {
        if !exact.contains_key(w)
            && !rel.t.iter().all(|&n| v.doc.g.enclosed_constant(n).is_some() || ink_kernel::rigid::constant_over(&v.doc.g, n, &over).is_some())
            && let Some(p) = tol.and_then(|tol| pivot(v, *f, rel, span, tol))
        {
            pivots.insert(*w, p);
        }
    }
    let mut near_turns: std::collections::HashMap<u32, (Axes, u32, NearTurn)> = std::collections::HashMap::new();
    let mut near_statics: std::collections::HashMap<u32, (u32, Xf, f64)> = std::collections::HashMap::new();
    if allow_near && let Some(tol) = tol.filter(|&t| t > 0.0 && t.is_finite()) {
        let mut static_cache: std::collections::HashMap<(u32, Xf), Option<(Xf, f64)>> = std::collections::HashMap::new();
        let mut turn_cache: std::collections::HashMap<(u32, Xf, Option<Xf>), Option<(Axes, u32, NearTurn)>> = std::collections::HashMap::new();
        for &(w, f, rel, _) in &rels {
            let Some(rel) = rel.filter(|rel| moves(v, rel)) else { continue };
            if exact.contains_key(&w) || seen.contains_key(&w) {
                continue;
            }
            let ns = match static_cache.get(&(f, rel)) {
                Some(&cached) => cached,
                None => {
                    let res = near_static(v, f, &rel, span, &over, tol);
                    static_cache.insert((f, rel), res);
                    res
                }
            };
            if let Some((ideal, delta)) = ns {
                near_statics.insert(w, (f, ideal, delta));
                continue;
            }
            let hint_xf = hints.get(&w).map(|(h, _)| *h);
            let key = (f, rel, hint_xf);
            let found = match turn_cache.get(&key) {
                Some(cached) => cached.clone(),
                None => {
                    let try_turn = |v: &mut ModelView, orig_f: u32, rel: &Xf, hint: Option<&Xf>| -> Option<(Axes, u32, NearTurn)> {
                        let axes = Axes::near(v, rel, span)?;
                        let (f_seen, rel_seen) = axes.seen(&mut v.doc.g, orig_f, rel);
                        let hint_r = hint.map(|h| {
                            let zero = v.doc.g.constant(0.0);
                            axes.seen(&mut v.doc.g, zero, h).1.r
                        });
                        let nt = near_turn_about_z(v, orig_f, &axes.own, f_seen, &rel_seen, hint_r.as_ref(), span, &over, tol)?;
                        Some((axes, f_seen, nt))
                    };
                    let mut res = try_turn(v, f, &rel, hint_xf.as_ref());
                    if res.is_none()
                        && let Some(inner) = v.doc.placement_of(f)
                        && !moving(&v.doc.g, &inner.at)
                        && inner.at.t.iter().all(|&n| v.doc.g.constant_value(n) == Some(0.0))
                        && v.doc.warped(inner.shape, &inner.at) == f
                    {
                        let rel_inner = v.doc.compose(&inner.at, &rel);
                        let hint_inner = hint_xf.as_ref().map(|h| v.doc.compose(&inner.at, h));
                        res = try_turn(v, inner.shape, &rel_inner, hint_inner.as_ref());
                    }
                    turn_cache.insert(key, res.clone());
                    res
                }
            };
            if let Some(found) = found {
                near_turns.insert(w, found);
            }
        }
    }
    let charge = match pivots.is_empty() && near_turns.is_empty() && near_statics.is_empty() {
        true => 0.0,
        false => {
            let mut moved: std::collections::HashMap<u32, f64> = pivots.iter().map(|(w, p)| (*w, p.delta)).collect();
            for (w, (_, _, nt)) in &near_turns {
                moved.insert(*w, nt.delta);
            }
            for (w, (_, _, d)) in &near_statics {
                moved.insert(*w, *d);
            }
            match self::charge(&v.doc.g, claim, &moved) {
                Some(c) if tol.is_none_or(|t| c < t) => c,
                _ => {
                    pivots.clear();
                    near_turns.clear();
                    near_statics.clear();
                    0.0
                }
            }
        }
    };
    // Keep `c - l` as an exact real expression (`Graph::real`) rather than folding to float.
    let pivot_shift = |g: &mut ink_core::graph::Graph, c: [f64; 3], l: [u32; 2]| -> [u32; 3] {
        std::array::from_fn(|k| {
            let ck = g.constant(c[k]);
            if k < 2 {
                let ck = g.real(ck);
                g.sub(ck, l[k])
            } else {
                ck
            }
        })
    };
    let mut map = std::collections::HashMap::new();
    for (w, f, rel, _) in rels {
        let to = match rel {
            None => f,
            Some(rel) if exact.contains_key(&w) => about_own(v, f, &rel, exact[&w], seen.get(&w).is_some_and(|s| s.0.identity())),
            Some(_) if near_statics.contains_key(&w) => {
                let (nf, ideal, _) = near_statics[&w];
                v.doc.warped(nf, &ideal)
            }
            Some(_) if near_turns.contains_key(&w) => {
                let (axes, f_seen, nt) = &near_turns[&w];
                let l = [v.doc.g.constant(nt.l[0]), v.doc.g.constant(nt.l[1])];
                let moved = pivot_shift(&mut v.doc.g, nt.c, l);
                let placed = split_about(v, *f_seen, &nt.ideal, nt.l, moved).unwrap_or_else(|| v.doc.warped(*f_seen, &nt.ideal));
                axes.back(&mut v.doc.g, placed)
            }
            Some(rel) => match (seen.get(&w).cloned(), pivots.get(&w)) {
                (Some((axes, f, rel, _)), Some(p)) => {
                    let g = &mut v.doc.g;
                    let l = [g.constant(p.l[0]), g.constant(p.l[1])];
                    let t: [u32; 3] = std::array::from_fn(|k| {
                        let (a, b) = (g.bin_real(BinOp::Mul, rel.r[k][0], l[0]), g.bin_real(BinOp::Mul, rel.r[k][1], l[1]));
                        let rl = g.bin_real(BinOp::Add, a, b);
                        let c = g.constant(p.c[k]);
                        g.bin_real(BinOp::Sub, c, rl)
                    });
                    let turn = Xf { r: rel.r, t };
                    let moved = pivot_shift(g, p.c, l);
                    let placed = split_about(v, f, &turn, p.l, moved).unwrap_or_else(|| v.doc.warped(f, &turn));
                    axes.back(&mut v.doc.g, placed)
                }
                (Some((axes, seen_f, _, turn)), None) => match split_about(v, seen_f, &turn, [0.0; 2], turn.t) {
                    Some(placed) => axes.back(&mut v.doc.g, placed),
                    None => v.doc.warped(f, &rel),
                },
                (None, _) => v.doc.warped(f, &rel),
            },
        };
        map.insert(w, to);
    }
    let g = &mut v.doc.g;
    let p = [Var::X, Var::Y, Var::Z].map(|x| g.var(x));
    let world: [u32; 3] = std::array::from_fn(|i| {
        let terms: Vec<u32> = (0..3).map(|k| g.mul(fa.r[i][k], p[k])).collect();
        let s = g.add(terms[0], terms[1]);
        let s = g.add(s, terms[2]);
        g.add(s, fa.t[i])
    });
    for i in 0..3 {
        map.entry(p[i]).or_insert(world[i]);
    }
    (map, world, charge)
}

// Signed permutations P (own) and M (frame) with det = +1 map R*e_k = s*e_j to a z-turn:
// f(R^T(p - T)) = (f o P)((M^T R P)^T(M^T p - M^T T)).
#[derive(Clone, Copy)]
struct Axes {
    own: [[f64; 3]; 3],
    frame: [[f64; 3]; 3],
}

impl Axes {
    fn cycle(k: usize) -> [[f64; 3]; 3] {
        std::array::from_fn(|i| std::array::from_fn(|j| if j == (i + 2 - k) % 3 { 1.0 } else { 0.0 }))
    }

    fn of(g: &ink_core::graph::Graph, rel: &Xf, over: &Ctx) -> Option<Axes> {
        let sample = match over.t_span {
            Some((a, b)) => Ctx { t: a + 0.37 * (b - a), t_span: None, ..over.clone() },
            None => over.clone(),
        };
        [2, 0, 1].into_iter().find_map(|k| {
            let ivs: [interval::I; 3] = std::array::from_fn(|i| ink_core::eval::eval_interval_scope(&Tape::new(g, rel.r[i][k]), &sample, [interval::I::point(0.0); 3], None));
            let axis_possible = (0..3).any(|j| (ivs[j].contains(1.0) || ivs[j].contains(-1.0)) && (0..3).all(|i| i == j || ivs[i].contains(0.0)));
            if !axis_possible {
                return None;
            }
            let col: Vec<f64> = (0..3).map(|i| ink_kernel::rigid::constant_over(g, rel.r[i][k], over)).collect::<Option<_>>()?;
            let j = (0..3).find(|&j| col[j].abs() == 1.0 && (0..3).all(|i| i == j || col[i] == 0.0))?;
            let s = col[j];
            let frame = Self::cycle(j).map(|row| std::array::from_fn(|c| row[c] * if c == 0 { 1.0 } else { s }));
            Some(Axes { own: Self::cycle(k), frame })
        })
    }

    fn near(v: &mut ModelView, rel: &Xf, span: (f64, f64)) -> Option<Axes> {
        const NEAR: f64 = 0.05;
        let k_t = v.t_param();
        let tk = v.doc.g.var(Var::Param(k_t));
        let rel_k = Xf { r: rel.r.map(|row| row.map(|n| v.doc.g.subst(n, &[(Var::T, tk)]))), t: [v.doc.g.constant(0.0); 3] };
        let scope = v.ctx.clone();
        let samples: Vec<[[f64; 3]; 3]> = [0.0, 0.17, 0.41, 0.73, 1.0].into_iter().map(|u| eval_xf_at(&v.doc.g, &rel_k, &scope, k_t, span.0 + (span.1 - span.0) * u).0).collect();
        let mut best: Option<(f64, Axes)> = None;
        for k in [2, 0, 1] {
            let col: [(f64, f64); 3] = std::array::from_fn(|i| {
                let (lo, hi) = samples.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), r| (a.min(r[i][k]), b.max(r[i][k])));
                (0.5 * (lo + hi), 0.5 * (hi - lo))
            });
            if !col.iter().all(|(c, d)| c.is_finite() && d.is_finite()) {
                continue;
            }
            for j in 0..3 {
                let diag = (col[j].0.abs() - 1.0).abs() + col[j].1;
                if !(diag < NEAR) {
                    continue;
                }
                let mut err = diag;
                let mut ok = true;
                for (i, &(c, d)) in col.iter().enumerate() {
                    if i != j {
                        let off = c.abs() + d;
                        if !(off < NEAR) {
                            ok = false;
                            break;
                        }
                        err += off;
                    }
                }
                if !ok || best.as_ref().is_some_and(|(be, _)| *be <= err) {
                    continue;
                }
                let s = col[j].0.signum();
                let frame = Self::cycle(j).map(|row| std::array::from_fn(|c| row[c] * if c == 0 { 1.0 } else { s }));
                best = Some((err, Axes { own: Self::cycle(k), frame }));
            }
        }
        best.map(|(_, a)| a)
    }

    fn identity(&self) -> bool {
        let i: [[f64; 3]; 3] = std::array::from_fn(|a| std::array::from_fn(|b| if a == b { 1.0 } else { 0.0 }));
        self.own == i && self.frame == i
    }

    fn seen(&self, g: &mut ink_core::graph::Graph, f: u32, rel: &Xf) -> (u32, Xf) {
        if self.identity() {
            return (f, *rel);
        }
        let (p, m) = (self.own, self.frame);
        let r = std::array::from_fn(|a| std::array::from_fn(|b| signed_perm_term(g, (0..3).flat_map(|i| (0..3).map(move |c| (m[i][a] * p[c][b], rel.r[i][c]))))));
        let t = std::array::from_fn(|a| signed_perm_term(g, (0..3).map(|i| (m[i][a], rel.t[i]))));
        (relabel(g, f, &p), Xf { r, t })
    }

    fn back(&self, g: &mut ink_core::graph::Graph, f: u32) -> u32 {
        if self.identity() {
            return f;
        }
        let mt = std::array::from_fn(|a| std::array::from_fn(|b| self.frame[b][a]));
        relabel(g, f, &mt)
    }
}
