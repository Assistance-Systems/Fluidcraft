//! File > Save a copy: `case.save` with `copy` writes the case to another file and keeps working
//! on its own file.

use fluidcraft_api::{execute, Session};
use serde_json::json;

fn tmp(name: &str) -> std::path::PathBuf {
    let d = std::env::temp_dir().join(format!("fluidcraft-save-copy-{name}-{}", std::process::id()));
    std::fs::create_dir_all(&d).unwrap();
    d
}

#[test]
fn a_copy_leaves_the_case_on_its_own_file() {
    let dir = tmp("copy");
    let own = dir.join("wing.fluidcraft.toml");
    let copy = dir.join("wing copy.fluidcraft.toml");
    let mut s = Session::default();
    execute(&mut s, "case.save", json!({"path": own})).unwrap();
    execute(&mut s, "case.set", json!({"speed": 33.0})).unwrap();
    let steps = s.history.entries().len();

    let r = execute(&mut s, "case.save", json!({"path": copy, "copy": true})).unwrap().json;
    assert_eq!(r["copy"], true, "{r}");
    assert_eq!(r["unsaved_changes"], true, "the change is still unsaved in the case's own file");
    // the session goes on with its own file, which still has the old speed
    assert_eq!(s.case_path.as_deref(), Some(own.as_path()));
    assert!(s.dirty());
    assert_ne!(fluidcraft::case::Case::load(&own).unwrap().tunnel.speed, 33.0);
    assert_eq!(fluidcraft::case::Case::load(&copy).unwrap().tunnel.speed, 33.0);
    // nothing to undo: the case did not change (the journal has the save)
    assert_eq!(s.history.entries().len(), steps + 1);
    assert_eq!(s.history.label(false, &s.case).as_deref(), Some("set inlet speed to 33 m/s"));

    // a copy needs a path of its own
    assert_eq!(execute(&mut s, "case.save", json!({"copy": true})).unwrap_err().code, "bad_params");
    assert_eq!(execute(&mut s, "case.save", json!({"path": own, "copy": true})).unwrap_err().code, "bad_params");

    // Save as moves the case to the new file
    let other = dir.join("wing v2.fluidcraft.toml");
    execute(&mut s, "case.save", json!({"path": other})).unwrap();
    assert_eq!(s.case_path.as_deref(), Some(other.as_path()));
    assert!(!s.dirty());
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn the_schema_offers_copy() {
    let c = fluidcraft_api::find("case.save").unwrap();
    assert!(c.input_schema()["properties"]["copy"].is_object(), "{}", c.input_schema());
    assert!(c.summary.contains("copy"));
}
