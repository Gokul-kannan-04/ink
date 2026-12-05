use crate::common::*;
use std::path::Path;

const MODEL: &str = r#"(import "std")
(def domain (move (box 12 1 4) 6 0.5 2))
(study mbb (shape domain) (elastic (E 1MPa) (nu 0.3)) (fix sym (- x 0.25) (dofs x)) (fix roller (max (- 11.75 x) (- z 0.25)) (dofs z))
  (load top (force 0 0 -1N) (region (max (- x 0.25) (- 3.75 z)))) (res 1))
(topology light (study mbb) (volume-fraction 0.5) (iterations 3) (filter 1.5))
"#;

#[test]
fn the_solver_in_this_test_binary() {
    let Some(model) = std::env::var_os("INK_SAME_CODE") else { return };
    let mut doc = ink_ext::load_file(Path::new(&model)).unwrap();
    let ctx = doc.ctx(&[], 0.0).unwrap();
    let study = ink_ext::sim::run_study(&mut doc, &ctx, "mbb", None, 1.0).unwrap().0;
    println!("study cached: {}", study.report.cached);
    let layout = ink_ext::topology::run(&mut doc, &ctx, "light", None, 1.0).unwrap();
    println!("topology cached: {}", layout.sol.report.cached);
}

#[test]
fn a_solve_one_program_computed_is_cached_for_another_built_on_the_same_solver() {
    if no_cache() {
        return;
    }
    let s = Scratch::new("same-solver");
    let m = s.model("layout.ink", MODEL);
    let cache = s.path("cache");
    let ink = |cmd: &[&str]| s.ink(cmd).env("XDG_CACHE_HOME", &cache).env_remove("INK_NO_CACHE").ok();
    assert_eq!(ink(&["solve", &m, "--study", "mbb"])["solver"]["cached"], false);
    assert_eq!(ink(&["topology", &m, "--name", "light"])["solver"]["cached"], false);
    let said = this_binary("cache::the_solver_in_this_test_binary", &[("INK_SAME_CODE", &m), ("XDG_CACHE_HOME", &cache)]);
    assert!(said.contains("study cached: true") && said.contains("topology cached: true"), "{said}");
    #[cfg(target_os = "linux")]
    {
        assert_eq!(padded(&s, &cache, &["solve", &m, "--study", "mbb"])["solver"]["cached"], true);
        assert_eq!(padded(&s, &cache, &["topology", &m, "--name", "light"])["solver"]["cached"], true);
    }
}
