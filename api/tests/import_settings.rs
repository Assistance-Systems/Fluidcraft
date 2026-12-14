//! File > Import settings from a case: `case.import_settings` and its preview.

use fluidcraft_api::{execute, Session};
use fluidcraft_case::setup::BoundaryKind;
use serde_json::{json, Value};

fn ok(s: &mut Session, id: &str, p: Value) -> Value {
    execute(s, id, p).unwrap_or_else(|e| panic!("{id}: {e}")).json
}

fn inlet_speed(s: &Session) -> f64 {
    match s.case.setup.regions.get(0).unwrap().boundaries.by_name("Inlet").unwrap().kind {
        BoundaryKind::Inlet { speed, .. } => speed,
        ref k => panic!("{k:?}"),
    }
}

/// A case file with a 40 m/s inlet, a "Margin" report and a stopping criterion of 7 passes, and
/// a session of the default case to import it into.
fn pair(tag: &str) -> (Session, std::path::PathBuf) {
    let dir = std::env::temp_dir().join(format!("fluidcraft-import-{tag}-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let mut other = Session::default();
    ok(&mut other, "boundary.set", json!({"region": "Tunnel", "name": "Inlet", "kind": {"type": "inlet", "speed": 40.0, "direction": [1.0, 0.0, 0.0]}}));
    ok(&mut other, "report.add", json!({"report": {"name": "Margin", "type": "force", "direction": [1.0, 0.0, 0.0]}}));
    ok(&mut other, "boundary.add", json!({"region": "Tunnel", "boundary": {"name": "Hull", "surfaces": [], "type": "wall", "slip": false}}));
    let path = dir.join("other.fluidcraft.toml");
    ok(&mut other, "case.save", json!({"path": path}));
    (Session::default(), path)
}

#[test]
fn a_boundary_matches_by_name_and_the_import_is_one_undo_step() {
    let (mut s, path) = pair("one");
    let was = inlet_speed(&s);
    assert_ne!(was, 40.0);
    let reports = s.case.reports.len();
    let r = ok(&mut s, "case.import_settings", json!({"path": path, "include": ["boundaries", "reports"], "match": "name"}));
    assert_eq!(inlet_speed(&s), 40.0, "{r}");
    assert_eq!(s.case.reports.len(), reports + 1);
    assert!(s.case.reports.find("Margin").is_some());
    let labels: Vec<&str> = r["entries"].as_array().unwrap().iter().filter_map(|e| e["label"].as_str()).collect();
    assert!(labels.contains(&"Inlet -> Inlet"), "{labels:?}");
    assert!(labels.contains(&"Margin -> new"), "{labels:?}");
    // the journal names it, and one undo takes all of it back
    assert!(ok(&mut s, "journal.get", json!({})).to_string().contains("case.import_settings"));
    let u = ok(&mut s, "case.undo", json!({}));
    assert!(u["undone"].as_str().unwrap().starts_with("import settings of"), "{u}");
    assert_eq!(inlet_speed(&s), was);
    assert_eq!(s.case.reports.len(), reports);
}

#[test]
fn only_the_chosen_folders_are_imported() {
    let (mut s, path) = pair("folders");
    let was = inlet_speed(&s);
    ok(&mut s, "case.import_settings", json!({"path": path, "include": ["reports"]}));
    assert_eq!(inlet_speed(&s), was);
    assert!(s.case.reports.find("Margin").is_some());
    let e = execute(&mut s, "case.import_settings", json!({"path": path, "include": ["nothing"]})).unwrap_err();
    assert!(e.message.contains("not a folder"), "{e}");
}

#[test]
fn the_preview_changes_nothing_and_says_what_has_no_match() {
    let (mut s, path) = pair("preview");
    let was = s.case.clone();
    let r = ok(&mut s, "case.import_settings_preview", json!({"path": path}));
    assert!(s.case == was, "the preview changed the case");
    let labels: Vec<&str> = r["entries"].as_array().unwrap().iter().filter_map(|e| e["label"].as_str()).collect();
    assert!(labels.contains(&"Inlet -> Inlet"), "{labels:?}");
    assert!(labels.contains(&"Margin -> new"), "{labels:?}");
    assert!(r["folders"].as_array().unwrap().iter().any(|f| f["key"] == "boundaries" && f["count"].as_u64().unwrap() > 0));
    let hull = r["entries"].as_array().unwrap().iter().find(|e| e["name"] == "Hull").expect("Hull listed");
    assert_eq!(hull["label"], "Hull -> no match, skipped");
    assert_eq!(hull["action"], "skip");
    assert!(!ok(&mut s, "journal.get", json!({})).to_string().contains("case.import_settings_preview"));
}

#[test]
fn an_object_of_the_same_name_gets_the_other_cases_settings_and_keeps_its_references() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-import-same-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("other.fluidcraft.toml");
    let mut other = Session::default();
    ok(&mut other, "stopping.add", json!({"criterion": {"name": "Passes", "type": "flow_throughs", "passes": 9.0}}));
    ok(&mut other, "case.save", json!({"path": path}));
    let mut s = Session::default();
    ok(&mut s, "stopping.add", json!({"criterion": {"name": "Passes", "type": "flow_throughs", "passes": 2.0}}));
    let r = ok(&mut s, "case.import_settings", json!({"path": path, "include": ["stopping", "solver", "physics", "materials"]}));
    assert_eq!(s.case.stopping.by_name("Passes").unwrap().kind, fluidcraft::case::StopKind::FlowThroughs { passes: 9.0 }, "{r}");
    let e = r["entries"].as_array().unwrap().iter().find(|e| e["name"] == "Passes").unwrap();
    assert_eq!(e["label"], "Passes -> Passes");
}
