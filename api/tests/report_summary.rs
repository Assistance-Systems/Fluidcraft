//! `report.summary`: the settings of a case as Markdown or JSON, read-only.

use fluidcraft_api::{execute, Session};
use serde_json::json;

#[test]
fn the_summary_lists_settings_with_their_source() {
    let mut s = Session::default();
    execute(&mut s, "case.set", json!({"speed": 33.0})).unwrap();
    let steps = s.history.entries().len();
    let r = execute(&mut s, "report.summary", json!({})).unwrap().json;
    assert_eq!(r["format"], "md");
    let t = r["text"].as_str().unwrap();
    assert!(t.starts_with("# Settings summary"), "{t}");
    assert!(t.contains("| Inlet speed | 33.00 m/s | set by you |"), "{t}");
    assert!(t.contains("## Physics") && t.contains("## Mesh"), "{t}");
    // read-only: no undo step, no journal entry that changes the case
    assert_eq!(s.history.entries().len(), steps);
}

#[test]
fn json_form_and_file_output() {
    let mut s = Session::default();
    let f = std::env::temp_dir().join(format!("fluidcraft-summary-{}", std::process::id())).join("s.json");
    let r = execute(&mut s, "report.summary", json!({"format": "json", "path": f})).unwrap().json;
    assert!(r["summary"]["settings"].as_array().is_some_and(|a| !a.is_empty()), "{r}");
    let on_disk: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(&f).unwrap()).unwrap();
    assert_eq!(on_disk["title"], r["summary"]["title"]);
    std::fs::remove_dir_all(f.parent().unwrap()).ok();
    assert_eq!(execute(&mut s, "report.summary", json!({"format": "xml"})).unwrap_err().code, "bad_params");
}

#[test]
fn it_is_listed_as_read_only() {
    let c = fluidcraft_api::find("report.summary").unwrap();
    assert!(c.read_only);
    assert!(c.input_schema()["properties"]["format"].is_object());
}

/// A chip of 20 × 20 × 4 mm that makes 5 W, on a board, in air at 5 m/s along +X.
fn chip_on_a_board() -> Session {
    let mut s = Session::default();
    let mut run = |id: &str, p: serde_json::Value| execute(&mut s, id, p).unwrap_or_else(|e| panic!("{id}: {e}")).json;
    let part = |name: &str, size: [f64; 3], z: f64| json!({"name": name, "source": {"type": "box", "size": size}, "placement": {"translate": [0.0, 0.0, z]}});
    run("parts.add", part("Board", [0.06, 0.04, 0.002], 0.0));
    run("parts.add", part("Chip", [0.02, 0.02, 0.004], 0.003));
    run("solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "laminar"}}));
    run("case.set", json!({"speed": 5.0}));
    run("energy.set", json!({"physics": "Fluid", "energy": {"initial_temperature": 293.15}}));
    run("solid.add", json!({"solid": {"name": "Chip", "shape": {"type": "part", "part": "Chip"}, "material": "Copper", "heat_source": {"type": "total", "value": 5.0}}}));
    run("solid.add", json!({"solid": {"name": "Board", "shape": {"type": "part", "part": "Board"}, "material": "Aluminium"}}));
    run("solid.contact", json!({"solids": ["Chip", "Board"], "contact": {"type": "layer", "thickness": 1e-4, "conductivity": 1.0}}));
    s
}

/// Who gets a report has not seen the case: it says what the parts are made of and how much heat they make, what comes in
/// and goes out where, and how large what is simulated is, before the settings one by one.
#[test]
fn a_report_says_what_was_simulated() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-told-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let mut s = chip_on_a_board();
    execute(&mut s, "case.save", json!({"path": dir.join("chip.fluidcraft.toml")})).unwrap();
    let mut page = |lang: &str| {
        execute(&mut s, "report.html", json!({"path": dir.join("chip.html"), "lang": lang})).unwrap();
        std::fs::read_to_string(dir.join("chip.html")).unwrap()
    };
    let html = page("en");
    let row = |name: &str, value: &str| assert!(html.contains(&format!("<th>{name}</th><td>{value}</td>")), "{name}: {value}\n{html}");
    row("Parts", "Board, Chip (60 × 40 × 6 mm)");
    row("Chip", "Copper, 401 W/(m·K); makes 5 W");
    row("Chip and Board", "a layer between them, 0.1 mm of 1 W/(m·K)");
    row("Inlet", "inlet, 5 m/s along +X; 293.15 K; on −X");
    assert!(html.contains("<h1>Simulation report: chip</h1>"), "{html}");
    let html = page("nb");
    assert!(html.contains("<h1>Simuleringsrapport: chip</h1>") && html.contains("lager 5 W") && html.contains("innløp, 5 m/s langs +X"), "{html}");

    // the summary for a diff in git tells the same
    let t = execute(&mut s, "report.summary", json!({})).unwrap().json["text"].as_str().unwrap().to_string();
    let at = |what: &str| t.find(what).unwrap_or_else(|| panic!("no {what:?} in {t}"));
    assert!(at("## What is simulated") < at("### Solids") && at("| Chip | Copper, 401 W/(m·K); makes 5 W |") < at("\n## Physics"), "{t}");
    assert!(t.contains("- solids: Chip, Board"), "{t}");
    std::fs::remove_dir_all(&dir).ok();
}
