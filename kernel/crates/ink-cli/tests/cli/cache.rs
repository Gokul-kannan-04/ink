use crate::common::*;
use serde_json::Value;
use std::collections::BTreeMap;

const MODEL: &str = r#"(import "std")
(param w 10)
(body plate (shape (box w 4 2)))
(body pin (shape (move (sphere 1) 20 0 0)))
(require inside (within (shape-of plate) (-6 -3 -2) (6 3 2)))
(require apart (clearance (shape-of plate) (shape-of pin) 5))
(require small (volume (shape-of plate) < 100))
(require walls (min-thickness (shape-of pin) > 1))
"#;

fn cached(d: &Value) -> BTreeMap<String, bool> {
    d["requirements"].as_array().unwrap().iter().map(|a| (a["name"].as_str().unwrap().to_string(), a["cached"] == true)).collect()
}

#[test]
fn the_command_line_in_this_test_binary() {
    let Some(model) = std::env::var_os("INK_SAME_CODE") else { return };
    let args = vec!["require".to_string(), model.into_string().unwrap()];
    let code = std::thread::Builder::new().stack_size(256 << 20).spawn(move || ink_cli::run(args)).unwrap().join().unwrap();
    assert_eq!(code, 0);
}

#[test]
fn an_answer_one_program_computed_is_cached_for_another_built_from_the_same_code() {
    if no_cache() {
        return;
    }
    let s = Scratch::new("same-code");
    let m = s.model("m.ink", MODEL);
    let cache = s.path("cache");
    let all = |yes: bool| -> BTreeMap<String, bool> { ["inside", "apart", "small", "walls"].iter().map(|n| (n.to_string(), yes)).collect() };
    let first = s.ink(["require", &m]).env("XDG_CACHE_HOME", &cache).env_remove("INK_NO_CACHE").ok();
    assert_eq!(cached(&first), all(false), "{}", pretty(&first));
    let said = this_binary("cache::the_command_line_in_this_test_binary", &[("INK_SAME_CODE", &m), ("XDG_CACHE_HOME", &cache)]);
    let answer: Value = serde_json::Deserializer::from_str(&said[said.find('{').unwrap_or_else(|| panic!("no answer in:\n{said}"))..]).into_iter().next().unwrap().unwrap();
    assert_eq!(cached(&answer), all(true), "{}", pretty(&answer));
    #[cfg(target_os = "linux")]
    {
        let answer = padded(&s, &cache, &["require", &m]);
        assert_eq!(cached(&answer), all(true), "{}", pretty(&answer));
    }
}
