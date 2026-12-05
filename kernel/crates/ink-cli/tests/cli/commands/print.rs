use super::*;
use crate::imports::png_rows;

const TEE: &str = "(import \"std\")\n(body t (shape (min (move (box 6 6 20) 0 0 10) (move (box 30 30 4) 0 0 22))))\n";

#[test]
fn print_check_passes_a_box_on_the_bed_and_finds_a_ceiling_and_a_floating_block() {
    let s = Scratch::new("print-check");
    let cube = s.model("box.ink", "(import \"std\")\n(body b (shape (move (box 20 20 10) 0 0 5)))\n");
    let d = ink(["print-check", &cube]);
    let b = &d["targets"][0];
    assert!(d["printable"] == true && b["printable"] == true && b["issues"] == serde_json::json!([]), "{}", pretty(&d));
    assert!((num(&b["bed_contact_area"]) - 400.0).abs() < 2.0 && num(&b["overhang_area"]) == 0.0, "{}", pretty(b));

    let d = ink(["print-check", &s.model("tee.ink", TEE)]);
    let t = &d["targets"][0];
    let ceiling = &t["overhang_clusters"][0];
    assert!(d["printable"] == false && (num(&t["bed_contact_area"]) - 36.0).abs() < 1.0, "{}", pretty(&d));
    assert!((num(&ceiling["area"]) - 864.0).abs() < 9.0 && (num(&ceiling["centroid"][2]) - 20.0).abs() < 0.1, "{}", pretty(t));
    assert!(t["issues"][0].as_str().unwrap().starts_with("overhang: "), "{}", pretty(t));

    let floating = s.model("float.ink", "(import \"std\")\n(body f (shape (min (move (box 10 10 4) 0 0 2) (move (box 6 6 4) 30 0 12))))\n");
    let d = ink(["print-check", &floating]);
    let island = &d["targets"][0]["floating_islands"][0];
    assert!(d["printable"] == false && (num(&island["z"]) - 10.0).abs() < 0.1 && (num(&island["area"]) - 36.0).abs() < 1.0, "{}", pretty(&d));
    assert!((num(&island["centroid"][0]) - 30.0).abs() < 0.1 && num(&island["centroid"][1]).abs() < 0.1, "{}", pretty(island));

    let e = &ink_err(["print-check", &cube, "--max-overhang", "95"])["error"];
    assert_eq!(e["message"], "overhang limit 95° is not between 0° and 90°");
}

#[test]
fn render_highlight_overhangs_reds_a_ceiling_and_not_a_foot_on_the_bed() {
    let s = Scratch::new("render-overhangs");
    let tee = s.model("tee.ink", TEE);
    let (plain, red) = (s.path("plain.png"), s.path("red.png"));
    ink(["render", &tee, "--view", "bottom", "--size", "128", "--out", &plain]);
    let d = ink(["render", &tee, "--view", "bottom", "--size", "128", "--out", &red, "--highlight-overhangs"]);
    assert!(num(&d["overhangs"]["max_overhang"]) == 45.0 && num(&d["overhangs"]["above_z"]) < 0.2, "{}", pretty(&d));
    let (_, _, plain) = png_rows(&plain);
    let (_, _, red) = png_rows(&red);
    let px = |rows: &[Vec<u8>], x: usize, y: usize| -> [i32; 3] { std::array::from_fn(|c| rows[y][1 + 3 * x + c] as i32) };
    let reddish = |p: [i32; 3]| p[0] > p[1] + 60 && p[0] > p[2] + 60;
    let ceiling = (px(&red, 64, 24), px(&plain, 64, 24));
    assert!(reddish(ceiling.0) && !reddish(ceiling.1), "{ceiling:?}");
    assert_eq!(px(&red, 64, 64), px(&plain, 64, 64), "the column's foot is on the bed");

    let d = ink(["render", &tee, "--size", "128", "--out", &s.path("sheet.png"), "--highlight-overhangs"]);
    assert_eq!(d["views"][1]["view"], "from +x -y -z", "the sheet looks up at the overhangs: {}", pretty(&d));
}
