use super::brick::{B, Brick, brick, cell_of};
use super::contour::split_quads;
use super::proof::{CROSSED, resolve_untried, sheet, split};
use super::report::Ran;
use super::search::{finest_length, lattice_points, search};
use super::{Limit, mesh_checked};
use crate::octree::{Cell, Grid, Local};
use ink_core::V3;
use ink_core::eval::{Ctx, eval_interval, eval_points};
use ink_core::graph::{Graph, UnOp, Var};
use ink_core::interval::I;
use ink_core::tape::{Pass, Sheet, Tape};
use std::sync::Arc;

fn cell_0(g: &Graph, f: ink_core::graph::NodeId) -> (Brick, bool) {
    let (tape, ctx) = (Tape::new(g, f), Ctx::new(0.0, vec![]));
    let b =
        brick(&Arc::new(tape.clone()), &tape, &ctx, &Grid::new([0.0; 3], 1.0), Cell { i: [0; 3], size: B }, None, (&Default::default(), usize::MAX), Some(&Ran::default()), false)
            .unwrap();
    let drawn = !b.open.iter().any(|o| o.0 == 0);
    (b, drawn)
}

#[test]
fn a_cell_is_shown_drawn_over_all_its_vertex_may_reach() {
    let mut g = Graph::new();
    let [x, y, z] = [Var::X, Var::Y, Var::Z].map(|v| g.var(v));
    let (half, top) = (g.constant(0.5), g.constant(1.2));
    let (dx, dy) = (g.sub(x, half), g.sub(y, half));
    let (ax, ay) = (g.un(UnOp::Abs, dx), g.un(UnOp::Abs, dy));
    let m = g.max(ax, ay);
    let s = g.add(z, m);
    let f = g.sub(s, top);
    let (b, drawn) = cell_0(&g, f);
    let p = b.patches.iter().find(|q| q.0 == [0; 3]).unwrap().2;
    assert!(drawn && p.iter().all(|&v| (-0.5..=1.5).contains(&v)), "{p:?}");
    let mut g = Graph::new();
    let [x, z] = [Var::X, Var::Z].map(|v| g.var(v));
    let (half, at, zero, eight, one) = (g.constant(0.5), g.constant(1.05), g.constant(0.0), g.constant(8.0), g.constant(1.0));
    let (dz, dx) = (g.sub(z, half), g.sub(x, at));
    let past = g.max(dx, zero);
    let k = g.mul(eight, past);
    let k = g.sub(one, k);
    let f = g.mul(dz, k);
    assert!(!cell_0(&g, f).1);
}

#[test]
fn a_crossed_cells_box_holding_a_piece_besides_its_sheet_is_not_shown_drawn() {
    let mut g = Graph::new();
    let [x, y, z] = [Var::X, Var::Y, Var::Z].map(|v| g.var(v));
    let c = |g: &mut Graph, v: f64| g.constant(v);
    let (q, h) = (c(&mut g, 0.25), c(&mut g, 0.5));
    let plane = g.sub(z, q);
    let (dy, zc) = (g.sub(y, h), c(&mut g, 1.25));
    let dz = g.sub(z, zc);
    let (yy, zz) = (g.un(UnOp::Square, dy), g.un(UnOp::Square, dz));
    let s = g.add(yy, zz);
    let radial = g.un(UnOp::Sqrt, s);
    let dx = g.sub(x, h);
    let ax = g.un(UnOp::Abs, dx);
    let (k, w) = (c(&mut g, 0.25), c(&mut g, 0.05));
    let taper = g.mul(k, ax);
    let r = g.sub(w, taper);
    let cone = g.sub(radial, r);
    let f = g.min(plane, cone);
    assert!(!cell_0(&g, f).1);
}

#[test]
fn a_comparison_that_jumps_past_equality_is_a_seam() {
    let mut g = Graph::new();
    let [x, y, z] = [Var::X, Var::Y, Var::Z].map(|v| g.var(v));
    let (offset, two, one, k) = (g.constant(0.05), g.constant(2.0), g.constant(1.0), g.constant(0.2));
    let fl = g.un(UnOp::Floor, x);
    let twice = g.mul(two, fl);
    let a = g.add(twice, one);
    let cond = g.sub(a, y);
    let (aa, bb, zz) = (g.un(UnOp::Square, a), g.un(UnOp::Square, y), g.un(UnOp::Square, z));
    let (aa, bb) = (g.mul(k, aa), g.mul(k, bb));
    let (xa, xb) = (g.add(x, aa), g.add(x, bb));
    let (xa, xb) = (g.add(xa, zz), g.add(xb, zz));
    let (left, right) = (g.sub(xa, offset), g.sub(xb, offset));
    let f = g.select(cond, left, right);
    let (tape, ctx) = (Tape::new(&g, f), Ctx::new(0.0, vec![]));
    let b = brick(
        &Arc::new(tape.clone()),
        &tape,
        &ctx,
        &Grid::new([-0.25; 3], 0.5),
        Cell { i: [0; 3], size: B },
        None,
        (&Default::default(), usize::MAX),
        Some(&Ran::default()),
        false,
    )
    .unwrap();
    let mut v = Vec::new();
    eval_points(&tape, &ctx, &[[-0.2, 0.0, 0.0], [-0.1, 0.0, 0.0], [0.025, 0.0, 0.0], [0.1, 0.0, 0.0]], &mut v);
    assert_eq!(v.iter().map(|v| *v < 0.0).collect::<Vec<_>>(), [true, false, true, false]);
    assert!(b.open.iter().any(|o| o.0 == 0));
}

#[test]
fn a_seams_reach_reads_the_boxs_bounds_once() {
    let mut g = Graph::new();
    let [x, y, z] = [Var::X, Var::Y, Var::Z].map(|v| g.var(v));
    let (lower, upper) = (g.constant(0.1), g.constant(0.2));
    let xy = g.add(x, y);
    let cond = g.add(xy, z);
    let (a, b) = (g.sub(y, lower), g.sub(y, upper));
    let f = g.select(cond, a, b);
    let (tape, ctx) = (Tape::new(&g, f), Ctx::new(0.0, vec![]));
    let mut read = 0;
    let (held, seam) = sheet(&tape, &ctx, [-0.5; 3], [0.5; 3], &mut read);
    assert!(seam && matches!(held, Sheet::Thin(t) if (0.1..0.11).contains(&t)), "{held:?}");
    assert!(read <= 11 * tape.work(Pass::Box), "{read} instructions, {} a pass", tape.work(Pass::Box));
}

#[test]
fn a_split_box_is_bounded_once_for_every_direction() {
    let mut g = Graph::new();
    let [x, y] = [Var::X, Var::Y].map(|v| g.var(v));
    let quarter = g.constant(0.25);
    let (nx, top) = (g.un(UnOp::Neg, x), g.sub(y, quarter));
    let f = g.max(nx, top);
    let (tape, ctx) = (Tape::new(&g, f), Ctx::new(0.0, vec![]));
    let b = [I::new(-1.0, 1.0); 3];
    let ls = ink_core::sign::levels(&tape).to_vec();
    let s = std::f64::consts::FRAC_1_SQRT_2;
    let dirs = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [s, s, 0.0], [s, -s, 0.0]];
    let (mut all, mut alone) = (0, 0);
    let together = split(&tape, &ctx, b, &dirs, ink_core::sign::SPLITS, &ls, &mut all);
    let apart: Vec<i8> = dirs.iter().map(|&d| split(&tape, &ctx, b, &[d], ink_core::sign::SPLITS, &ls, &mut alone)[0]).collect();
    assert_eq!(together, apart);
    assert!(together.iter().any(|&w| w != 0), "{together:?}");
    assert!(5 * all < 3 * alone, "{all} instructions at once, {alone} apart");
}

#[test]
fn a_seams_bound_is_kept_whole() {
    let h = 1e6;
    let mut g = Graph::new();
    let [x, y, z] = [Var::X, Var::Y, Var::Z].map(|v| g.var(v));
    let c = |g: &mut Graph, v: f64| g.constant(v);
    let (lower, switch, upper, half, radius) = (c(&mut g, 0.1 * h), c(&mut g, 0.10000001 * h), c(&mut g, 0.90000003 * h), c(&mut g, 0.5 * h), c(&mut g, 0.45 * h));
    let (b, top) = (g.sub(y, lower), g.sub(y, upper));
    let (dx, dz) = (g.sub(x, half), g.sub(z, half));
    let (ax, az) = (g.un(UnOp::Abs, dx), g.un(UnOp::Abs, dz));
    let radial = g.max(ax, az);
    let radial = g.sub(radial, radius);
    let above = g.sub(switch, y);
    let cond = g.max(radial, above);
    let f = g.select(cond, top, b);
    let (tape, ctx) = (Tape::new(&g, f), Ctx::new(0.0, vec![]));
    let br =
        brick(&Arc::new(tape.clone()), &tape, &ctx, &Grid::new([0.0; 3], h), Cell { i: [0; 3], size: B }, None, (&Default::default(), usize::MAX), Some(&Ran::default()), false)
            .unwrap();
    let k = br.open.iter().position(|o| o.0 == 0).unwrap();
    let (_, u) = mesh_checked(&Arc::new(tape), &ctx, [0.0; 3], [h; 3], h, Limit::GRID, 0.0).unwrap();
    assert!(br.thin[k] >= 0.800000019 * h && u.thinner_than >= 0.800000019 * h, "{} {}", br.thin[k], u.thinner_than);
}

#[test]
fn a_bricks_samples_run_the_field_of_its_own_box() {
    let mut g = Graph::new();
    let (x, z) = (g.var(Var::X), g.var(Var::Z));
    let (four, k, eight) = (g.constant(4.0), g.constant(8.25), g.constant(8.0));
    let mid = g.constant(4.5);
    let f = g.sub(z, mid);
    let d = g.sub(k, x);
    let b = g.mul(d, eight);
    let b = g.add(b, four);
    let f = g.min(f, b);
    let (tape, ctx) = (Tape::new(&g, f), Ctx::new(0.0, vec![]));
    let (grid, c) = (Grid::new([0.0; 3], 1.0), Cell { i: [0; 3], size: B });
    let mut ch = vec![ink_core::tape::BOTH; tape.len()];
    eval_interval(&tape, &ctx, grid.cell_box(c), Some(&mut ch));
    let own = tape.simplify(&ch);
    assert!(own.len() < tape.len(), "the branch is dropped over the brick");
    let ran = |t: &Tape| {
        let r = Ran::default();
        let b = brick(&Arc::new(t.clone()), &tape, &ctx, &grid, c, None, (&Default::default(), usize::MAX), Some(&r), false).unwrap();
        (b.patches.len(), r.points.load(std::sync::atomic::Ordering::Relaxed))
    };
    assert_eq!(ran(&tape), ran(&own));
}

#[test]
fn a_walls_face_is_one_sheet_in_a_box_reaching_its_middle() {
    let wall = |w: f64| {
        let mut g = Graph::new();
        let z = g.var(Var::Z);
        let a = g.un(UnOp::Abs, z);
        let w = g.constant(w);
        let f = g.sub(a, w);
        cell_0(&g, f).1
    };
    assert!(wall(0.6));
    assert!(!wall(0.3));
}

#[test]
fn split_quads_breaks_roundoff_ties_by_grid_coords_and_keeps_creases() {
    let ctx = Ctx::new(0.0, vec![]);
    let run = |g: &Graph, f: ink_core::graph::NodeId, verts: &[V3], cells: &[[i64; 3]], quads: Vec<[u32; 4]>| {
        let tape = Arc::new(Tape::new(g, f));
        let local = Local::new(&tape, &ctx, [0.0; 3], 8.0);
        split_quads(&local, verts, cells, quads, 1.0, &|| false).unwrap()
    };

    let flat_verts = [[0.1, 0.1, 0.5], [0.9, 0.2, 0.5], [0.9, 0.9, 0.5], [0.2, 0.9, 0.5]];
    let flat_cells = [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0]];
    let tilted = |eps: f64| {
        let mut g = Graph::new();
        let (x, z) = (g.var(Var::X), g.var(Var::Z));
        let (half, k) = (g.constant(0.5), g.constant(eps));
        let dz = g.sub(z, half);
        let tilt = g.mul(k, x);
        let f = g.add(dz, tilt);
        (g, f)
    };
    let (gp, fp) = tilted(1e-14);
    let (gn, fn_) = tilted(-1e-14);
    let tp = run(&gp, fp, &flat_verts, &flat_cells, vec![[0, 1, 2, 3]]);
    let tn = run(&gn, fn_, &flat_verts, &flat_cells, vec![[0, 1, 2, 3]]);
    assert_eq!(tp, vec![[0, 1, 2], [0, 2, 3]]);
    assert_eq!(tp, tn);
    let rot = run(&gp, fp, &flat_verts, &flat_cells, vec![[1, 2, 3, 0]]);
    assert_eq!(rot, vec![[1, 2, 0], [2, 3, 0]]);

    let mut g = Graph::new();
    let [x, y, z] = [Var::X, Var::Y, Var::Z].map(|v| g.var(v));
    let d = g.sub(x, y);
    let a = g.un(UnOp::Abs, d);
    let f = g.sub(z, a);
    let crease_verts = [[0.0, 1.0, 1.0], [0.0, 0.0, 0.0], [1.0, 0.0, 1.0], [1.0, 1.0, 0.0]];
    let crease_cells = [[0, 0, 0], [0, 1, 0], [1, 0, 0], [1, 1, 0]];
    let tc = run(&g, f, &crease_verts, &crease_cells, vec![[0, 1, 2, 3]]);
    assert_eq!(tc, vec![[0, 1, 3], [1, 2, 3]]);
}

#[test]
fn a_seam_that_does_not_need_thickness_skips_centre_evaluation_when_slopes_differ() {
    let mut g = Graph::new();
    let [x, y] = [Var::X, Var::Y].map(|v| g.var(v));
    let (half, k) = (g.constant(0.5), g.constant(0.25));
    let cond = g.add(x, y);
    let a = g.sub(y, half);
    let kx = g.mul(k, x);
    let b = g.add(a, kx);
    let f = g.select(cond, a, b);
    let (tape, ctx) = (Tape::new(&g, f), Ctx::new(0.0, vec![]));
    let bx = [I::new(-0.5, 0.5); 3];
    let mut ch = vec![ink_core::tape::BOTH; tape.len()];
    eval_interval(&tape, &ctx, bx, Some(&mut ch));
    let live = tape.live(&ch);
    let grads = ink_core::eval::eval_interval_grad_live(&tape, &ctx, bx, &ch, &live);
    let sheets = tape.sheets_live(&ch, &grads, live);
    assert!(sheets.switches());
    let mut scratch = ink_core::tape::SheetScratch::default();
    let mut pv = ink_core::tape::PointValues::new(&tape, &ctx, [0.0; 3], &ch, sheets.live());
    let held = sheets.sheet_lazy(&mut pv, [0.5; 3], false, [0.0, 1.0, 0.0], &mut scratch);
    assert_eq!(held, Sheet::Unknown);
    assert_eq!(pv.read, 0, "centre should not be evaluated when slopes differ and thickness is not needed");
    let held_thin = sheets.sheet_lazy(&mut pv, [0.5; 3], true, [0.0, 1.0, 0.0], &mut scratch);
    assert!(matches!(held_thin, Sheet::Thin(_)), "{held_thin:?}");
    assert!(pv.read > 0);
}

#[test]
fn lattice_points_stay_within_box_at_ulp_boundary() {
    let lo = [-1.0 + 2.0f64.powi(-53); 3];
    let hi = [2.0f64.powi(-54); 3];
    assert!(lo[0] + (hi[0] - lo[0]) > hi[0], "naive lo + (hi - lo) overshoots hi by 1 ULP");

    let pts: Vec<V3> = lattice_points(lo, hi).collect();
    assert_eq!(pts.len(), 27);
    for &p in &pts {
        for a in 0..3 {
            assert!(lo[a] <= p[a] && p[a] <= hi[a], "lattice point {p:?} escaped [{lo:?}, {hi:?}] on axis {a}");
        }
    }

    // A select switching strictly above `hi` simplifies away over [lo, hi]; every lattice
    // point must stay inside [lo, hi] so the simplified tape agrees with the full tape.
    let mut g = Graph::new();
    let x = g.var(Var::X);
    let cut = g.constant(hi[0].next_up());
    let cond = g.sub(x, cut);
    let (neg, pos) = (g.constant(-1.0), g.constant(1.0));
    let f = g.select(cond, neg, pos);
    let (tape, ctx) = (Tape::new(&g, f), Ctx::new(0.0, vec![]));
    let bx: [I; 3] = std::array::from_fn(|a| I::new(lo[a], hi[a]));
    let mut ch = vec![ink_core::tape::BOTH; tape.len()];
    eval_interval(&tape, &ctx, bx, Some(&mut ch));
    let focused = tape.simplify(&ch);
    assert!(focused.len() < tape.len());
    let (mut v_full, mut v_focused) = (Vec::new(), Vec::new());
    eval_points(&tape, &ctx, &pts, &mut v_full);
    eval_points(&focused, &ctx, &pts, &mut v_focused);
    assert_eq!(v_full, v_focused);
}

#[test]
fn demand_driven_untried_resolution_reports_a_hidden_feature_beside_a_seam() {
    // Jump seam across x = 0.5 with gap 3.4 > 2h (for h = 1.0): settles the brick at cell (0,0,0),
    // leaving later crossed cells (including adjacent (0,3,1) and distant (7,3,7)) untried.
    // A small sphere in uncrossed cell (0,4,1) sits inside (0,3,1)'s covering range.
    let mut g = Graph::new();
    let [x, y, z] = [Var::X, Var::Y, Var::Z].map(|v| g.var(v));
    let (half, c0, c1) = (g.constant(0.5), g.constant(0.1), g.constant(3.5));
    let cond = g.sub(x, half);
    let (a, b) = (g.sub(y, c0), g.sub(y, c1));
    let seam_plane = g.select(cond, a, b);
    let (sx, sy, sz) = (g.constant(0.5), g.constant(4.2), g.constant(1.5));
    let (dx, dy, dz) = (g.sub(x, sx), g.sub(y, sy), g.sub(z, sz));
    let (dx2, dy2, dz2) = (g.un(UnOp::Square, dx), g.un(UnOp::Square, dy), g.un(UnOp::Square, dz));
    let s = g.add(dx2, dy2);
    let s = g.add(s, dz2);
    let r = g.un(UnOp::Sqrt, s);
    let rad = g.constant(0.15);
    let dot = g.sub(r, rad);
    let f = g.min(seam_plane, dot);
    let (tape, ctx) = (Arc::new(Tape::new(&g, f)), Ctx::new(0.0, vec![]));

    // 1. End-to-end: hidden sphere beside an untried failing seam cell is found, while
    //    unqueried untried cells stay in the unresolved report.
    let (m, u) = mesh_checked(&tape, &ctx, [0.0; 3], [8.0; 3], 1.0, Limit { bricks: usize::MAX, search: 1e6 }, 0.0).unwrap();
    assert!(!m.tris.is_empty());
    assert!(u.material > 0, "hidden sphere beside seam must still be found: {u:?}");
    assert!(u.untried > 0, "unqueried untried cells must remain in unresolved report: {u:?}");
    assert!(u.cells >= u.untried && u.thinner_than >= 2.0, "{u:?}");

    // 2. Direct search check: an untried cell in `cells` is never treated as covering before
    //    resolution, is resolved on demand when queried, and unqueried untried cells stay untouched.
    let grid = Grid::new([0.0; 3], 1.0);
    let make_brick = || brick(&tape, &tape, &ctx, &grid, Cell { i: [0; 3], size: B }, None, (&Default::default(), usize::MAX), Some(&Ran::default()), true).unwrap();
    let br = make_brick();
    let k_adj = (3 * B + B * B) as u16; // cell (0, 3, 1), adjacent to sphere cell (0, 4, 1)
    let k_far = (7 + 3 * B + 7 * B * B) as u16; // cell (7, 3, 7), far from sphere
    assert!(br.untried.iter().any(|&(k, _)| k == k_adj), "expected adjacent seam cell (0,3,1) to start untried");
    assert!(br.untried.iter().any(|&(k, _)| k == k_far), "expected distant cell (7,3,7) to start untried");

    let cells: std::collections::HashMap<[i64; 3], (u32, u8)> = br.patches.iter().enumerate().map(|(idx, p)| (p.0, (idx as u32, 1u8))).collect();
    assert!(cells.contains_key(&cell_of(br.i0, k_adj)));
    let mut failing: std::collections::HashSet<[i64; 3]> = br.open.iter().filter(|o| o.1 & CROSSED != 0).map(|o| cell_of(br.i0, o.0)).collect();
    let mut untried_cells: std::collections::HashMap<[i64; 3], (usize, u16)> = br.untried.iter().map(|&(k, _)| (cell_of(br.i0, k), (0usize, k))).collect();
    let mut bricks = vec![br];
    let ran = Ran::default();
    let (found, _, _, _) = search(&mut bricks, &tape, &ctx, &grid, 1e6, finest_length([0.0; 3], [8.0; 3]), &cells, &mut failing, &mut untried_cells, &ran);
    assert!(found.iter().any(|f| f.0 == [0, 4, 1]), "untried cell must not cover hidden hit before resolution: {found:?}");
    assert!(!untried_cells.contains_key(&cell_of(bricks[0].i0, k_adj)), "queried untried cell should be resolved");
    assert!(failing.contains(&cell_of(bricks[0].i0, k_adj)), "resolved seam cell should be marked failing");
    assert!(untried_cells.contains_key(&cell_of(bricks[0].i0, k_far)), "unqueried untried cell should remain untried");
    assert!(bricks[0].untried.iter().any(|&(k, _)| k == k_far));

    // 3. `resolve_untried` produces identical output regardless of `by_brick` key/cell ordering.
    let mut bricks_asc = vec![make_brick(), make_brick()];
    let mut bricks_rev = vec![make_brick(), make_brick()];
    let ks_asc: Vec<u16> = bricks_asc[0].untried.iter().map(|&(k, _)| k).take(6).collect();
    assert!(ks_asc.len() >= 4);
    let mut ks_rev = ks_asc.clone();
    ks_rev.reverse();
    let mut by_asc = std::collections::HashMap::new();
    by_asc.insert(0usize, ks_asc.clone());
    by_asc.insert(1usize, ks_asc);
    let mut by_rev = std::collections::HashMap::new();
    by_rev.insert(1usize, ks_rev.clone());
    by_rev.insert(0usize, ks_rev);
    let failed_asc = resolve_untried(&mut bricks_asc, &by_asc, &ctx, &grid, &Ran::default());
    let failed_rev = resolve_untried(&mut bricks_rev, &by_rev, &ctx, &grid, &Ran::default());
    assert_eq!(failed_asc, failed_rev);
    for bi in 0..2 {
        assert_eq!(bricks_asc[bi].open, bricks_rev[bi].open);
        assert_eq!(bricks_asc[bi].thin, bricks_rev[bi].thin);
        assert_eq!(bricks_asc[bi].untried, bricks_rev[bi].untried);
    }
}
