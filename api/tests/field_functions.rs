// SPDX-License-Identifier: AGPL-3.0-or-later
//! Field functions through the command layer: each change one undo step and a journal line, a
//! function in use cannot be deleted (the answer names what uses it), and functions travel
//! between cases as TOML (field_function.export, field_function.import).

use fluidcraft_api::{execute, Session};
use serde_json::json;

fn session() -> Session {
    let mut s = Session::default();
    execute(&mut s, "field_function.add", json!({"function": {"name": "Speed", "expression": "mag($Velocity)", "unit": "m/s"}})).unwrap();
    s
}

#[test]
fn changes_are_commands_with_one_undo_step_each() {
    let mut s = session();
    let r = execute(&mut s, "field_function.set", json!({"name": "Speed", "expression": "mag($Velocity) / 20"})).unwrap().json;
    assert_eq!(r["function"]["expression"], "mag($Velocity) / 20");
    assert_eq!(r["used_by"], json!([]));
    assert!(r.get("problem").is_none(), "{r}");
    execute(&mut s, "field_function.set", json!({"name": "Speed", "unit": " - "})).unwrap();
    assert_eq!(s.case.field_functions.by_name("Speed").unwrap().unit, "-");
    // a mistake is kept, as typed, and said
    let r = execute(&mut s, "field_function.set", json!({"name": "Speed", "expression": "mag($Velocity"})).unwrap().json;
    assert!(r["problem"].as_str().is_some_and(|p| !p.is_empty()), "{r}");

    for want in ["mag($Velocity) / 20", "mag($Velocity) / 20", "mag($Velocity)"] {
        execute(&mut s, "case.undo", json!({})).unwrap();
        assert_eq!(s.case.field_functions.by_name("Speed").unwrap().expression, want);
    }
    let journal = execute(&mut s, "journal.get", json!({})).unwrap().json.to_string();
    assert!(journal.contains("field_function.set"), "{journal}");
    assert_eq!(execute(&mut s, "field_function.set", json!({"name": "Nope", "unit": "m"})).unwrap_err().code, "bad_params");
}

#[test]
fn a_function_in_use_is_not_deleted() {
    let mut s = session();
    execute(&mut s, "field_function.add", json!({"function": {"name": "Ratio", "expression": "$Speed / 20"}})).unwrap();
    execute(&mut s, "derived_part.add", json!({"part": {"name": "Slow", "shape": {"type": "isosurface", "field": {"name": "Speed"}, "value": 1.0}}})).unwrap();
    assert_eq!(s.case.field_users("Speed"), vec![(fluidcraft::case::Kind::DerivedPart, "Slow".to_string()), (fluidcraft::case::Kind::FieldFunction, "Ratio".to_string())]);
    let e = execute(&mut s, "field_function.delete", json!({"name": "Speed"})).unwrap_err();
    assert!(e.message.contains("derived part \"Slow\"") && e.message.contains("field function \"Ratio\""), "{}", e.message);
    // the generic delete says the same
    let e = execute(&mut s, "object.delete", json!({"kind": "field_function", "name": "Speed"})).unwrap_err();
    assert!(e.message.contains("used by"), "{}", e.message);
    assert!(s.case.field_functions.by_name("Speed").is_some());

    // once nothing reads it, it goes
    execute(&mut s, "object.delete", json!({"kind": "derived_part", "name": "Slow"})).unwrap();
    execute(&mut s, "field_function.delete", json!({"name": "Ratio"})).unwrap();
    execute(&mut s, "field_function.delete", json!({"name": "Speed"})).unwrap();
    assert!(s.case.field_functions.is_empty());
    execute(&mut s, "case.undo", json!({})).unwrap();
    assert!(s.case.field_functions.by_name("Speed").is_some(), "one undo step brings it back");
}

#[test]
fn functions_travel_between_cases_as_toml() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-field-functions-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let file = dir.join("functions.toml");
    let mut a = session();
    execute(&mut a, "field_function.add", json!({"function": {"name": "Ratio", "expression": "$Speed / 20"}})).unwrap();
    let r = execute(&mut a, "field_function.export", json!({"path": file})).unwrap().json;
    assert_eq!(r["field_functions"], json!(["Speed", "Ratio"]));
    assert!(std::fs::read_to_string(&file).unwrap().contains("[[field_functions]]"));

    // into a case that has them: nothing new
    let r = execute(&mut a, "field_function.import", json!({"path": file})).unwrap().json;
    assert_eq!((r["added"].clone(), r["already_there"].clone()), (json!([]), json!(["Speed", "Ratio"])));

    // into a case with another "Speed": the import is renamed and the imported ratio follows it
    let mut b = Session::default();
    execute(&mut b, "field_function.add", json!({"function": {"name": "Speed", "expression": "$Velocity[0]"}})).unwrap();
    let r = execute(&mut b, "field_function.import", json!({"path": file})).unwrap().json;
    assert_eq!(r["added"], json!(["Speed 2", "Ratio"]), "{r}");
    assert_eq!(b.case.field_functions.by_name("Ratio").unwrap().expression, "${Speed 2} / 20");
    assert_eq!(b.case.field_functions.by_name("Speed").unwrap().expression, "$Velocity[0]", "the case's own stays");
    execute(&mut b, "case.undo", json!({})).unwrap();
    assert_eq!(b.case.field_functions.len(), 1, "the import is one undo step");

    // only some, by name
    let r = execute(&mut a, "field_function.export", json!({"path": file, "names": ["Ratio"]})).unwrap().json;
    assert_eq!(r["field_functions"], json!(["Ratio"]));
    assert_eq!(execute(&mut a, "field_function.export", json!({"path": file, "names": ["Nope"]})).unwrap_err().code, "bad_params");
    std::fs::remove_dir_all(&dir).ok();
}
