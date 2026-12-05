use ink::eval::{Ctx, ParamSpans};
use ink::query::{BOXES, Until, Verdict, Way, clearance, integrate, prove_empty};
use ink::ranged::{ProofOptions, prove};
use std::sync::Arc;

#[test]
fn every_answer_is_the_same_at_any_thread_count() {
    type Run = Box<dyn Fn() -> String + Send + Sync>;
    fn computed<T>(ask: impl FnOnce() -> T) -> T {
        let before = ink::cache::here().0;
        let answer = ink::cache::trial(ask);
        let (misses, found) = ink::cache::here();
        assert!(misses > before && !found, "served from the cache, not computed: a run outside a trial stored this question");
        answer
    }
    let mut cases: Vec<(&str, Vec<usize>, usize, Run)> = Vec::new();

    cases.push((
        "query accumulations",
        vec![2, 4],
        1,
        Box::new(|| {
            let (d, shape) = super::geometry::field("(param r 3.7) (def f (sphere r))", "f");
            let ctx = d.ctx(&[], 0.0).unwrap();
            let shape = Arc::new(shape);
            let (_, touch) = super::geometry::field("(def f (max (move (box 7.4 5.3 2.9) 0.123 0.234 0.355) (move (box 7.4 5.3 2.9) 7.523 0.234 0.355)))", "f");
            let (_, a) = super::geometry::field("(def f (sphere 3.7))", "f");
            let (_, b) = super::geometry::field("(def f (move (sphere 2.9) 7.13 0.234 0.355))", "f");
            let (touch, a, b) = (Arc::new(touch), Arc::new(a), Arc::new(b));
            let mut bits = Vec::new();
            let m = integrate(&shape, &[None, None], true, &ctx, [-4.1; 3], [4.2; 3], Until::Res(0.35));
            bits.extend(m.sums.iter().map(|v| v.to_bits()));
            let ctx = Ctx::new(0.0, Vec::new());
            let empty = prove_empty(&touch, &ctx, [-5.1; 3], [12.3; 3], Some(0.37), 0.37, 0.0).verdict;
            let way = Way { grown: a, covered: b, lo: [-4.1; 3], hi: [11.1; 3], swapped: false };
            let clear = computed(|| clearance(&[way], &ctx, 0.53, 0.37, BOXES).0);
            for (verdict, x) in [(empty, Some(3.823)), (clear, None)] {
                let Verdict::Unknown { cells, volume, ended, cell: Some([lo, hi]), .. } = verdict else { panic!("{verdict:?}") };
                assert!(ended == ink::query::Ended::Finest, "exercise a complete search, not the shared proof budget");
                assert!(x.is_none_or(|x| lo[0] <= x && x <= hi[0]), "{lo:?} {hi:?}");
                bits.extend([cells as u64, volume.to_bits()]);
                bits.extend(lo.iter().chain(&hi).map(|v| v.to_bits()));
            }
            format!("{bits:?}")
        }),
    ));

    cases.push((
        "an undecided proof",
        vec![2, 7, 16],
        1,
        Box::new(|| {
            let (d, t) = super::geometry::field("(def f (max (box 10 10 10) (move (box 10 10 10) 9.9 0.5 0)))", "f");
            let (lo, hi) = d.domain();
            let opts = ProofOptions { res: None, finest: 0.025, depth: 0, tol: 0.05, boxes: ink::query::BOXES };
            let p = computed(|| prove(&Arc::new(t), &Ctx::new(0.0, Vec::new()), lo, hi, &opts));
            assert!(matches!(p.verdict, Verdict::Unknown { .. }), "{p:?}");
            format!("{p:?}")
        }),
    ));

    cases.push((
        "witnesses",
        vec![2, 3, 8, 16, 32],
        4,
        Box::new(|| {
            let src = "(param p 0)
(def lower (max (- (abs x) 30) (- (abs y) 30) (- (abs z) 1)))
(def upper (max (- (abs x) 30) (- (abs y) 30) (- (abs (- z 2.05)) 1)))
(fn post (cx cy) (max (- (abs (- (- x p) cx)) 1) (- (abs (- y cy)) 1) (- (abs z) 2)))
(def both (max lower (min (post -20 -20) (post 20 -20) (post -20 20) (post 20 20))))";
            let tape = |n: &str| Arc::new(super::geometry::field(src, n).1);
            let (lower, upper, both) = (tape("lower"), tape("upper"), tape("both"));
            let at = Ctx::new(0.0, vec![0.0]);
            let ranged = Ctx { p_spans: ParamSpans::new([(0, (0.0, 0.5))]), ..Ctx::new(0.0, vec![0.25]) };
            let (lo, hi) = ([-32.0; 3], [32.0; 3]);
            let overlap = prove_empty(&both, &at, lo, hi, None, 0.025, 0.05).verdict;
            let ranged = prove_empty(&both, &ranged, lo, hi, None, 0.5, 0.0).verdict;
            let way = Way { grown: lower, covered: upper, lo: [-30.0, -30.0, 1.05], hi: [30.0, 30.0, 3.05], swapped: false };
            let clearance = computed(|| clearance(&[way], &at, 0.2, 0.1, BOXES).0);
            let all = format!("{overlap:?} {ranged:?} {clearance:?}");
            assert!(all.matches("Disproven").count() == 3, "{all}");
            all
        }),
    ));

    std::thread::scope(|scope| {
        let runs: Vec<_> = cases
            .iter()
            .map(|(name, threads, times, run)| {
                (
                    name,
                    scope.spawn(move || {
                        let at = |n| rayon::ThreadPoolBuilder::new().num_threads(n).build().unwrap().install(run);
                        let one = at(1);
                        for &n in threads {
                            for _ in 0..*times {
                                assert!(at(n) == one, "{name}: the answer differs with {n} threads");
                            }
                        }
                    }),
                )
            })
            .collect();
        let failed: Vec<_> = runs.into_iter().filter_map(|(name, r)| r.join().is_err().then_some(*name)).collect();
        assert!(failed.is_empty(), "differs with the thread count: {failed:?}");
    });
}
