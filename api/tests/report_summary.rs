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
