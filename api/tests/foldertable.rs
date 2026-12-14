//! A folder's objects in one table (`folder.table`): a row per object, a column per main
//! setting, the cells that can be set saying how, and the table as CSV.

use fluidcraft_api::foldertable::{csv, set, table};
use fluidcraft_api::{execute, Session};
use serde_json::{json, Value};

fn column(t: &Value, title: &str) -> usize {
    t["columns"].as_array().unwrap().iter().position(|c| c["title"] == title).unwrap_or_else(|| panic!("no column {title}: {}", t["columns"]))
}

fn row<'a>(t: &'a Value, name: &str) -> &'a Value {
    t["rows"].as_array().unwrap().iter().find(|r| r["name"] == name).unwrap_or_else(|| panic!("no row {name}"))
}

#[test]
fn the_boundaries_of_a_region_side_by_side() {
    let mut s = Session::default();
    let t = execute(&mut s, "folder.table", json!({"path": "regions/Tunnel/boundaries", "csv": true})).unwrap().json;
    let titles: Vec<&str> = t["columns"].as_array().unwrap().iter().map(|c| c["title"].as_str().unwrap()).collect();
    assert_eq!(titles, ["Type", "Surfaces", "Speed", "Pressure", "Temperature"]);
    let inlet = row(&t, "Inlet");
    assert_eq!(inlet["path"], "regions/Tunnel/Inlet");
    assert_eq!(inlet["cells"][column(&t, "Type")]["text"], "Inlet");
    assert_eq!(inlet["cells"][column(&t, "Surfaces")]["text"], "\u{2212}X");
    let speed = &inlet["cells"][column(&t, "Speed")];
    assert_eq!((speed["unit"].as_str(), speed["edit"].as_str()), (Some("m/s"), Some("/speed")), "{speed}");
    assert_eq!(row(&t, "Outlet")["cells"][column(&t, "Pressure")]["edit"], "/pressure");
    assert_eq!(row(&t, "Outlet")["cells"][column(&t, "Speed")]["text"], "", "an outlet has no speed");
    // a cell set: the command that does it, one undo step
    let steps = set(&s.case, "regions/Tunnel/Inlet", "/speed", &json!(12.5)).unwrap();
    assert_eq!(steps.len(), 1);
    execute(&mut s, steps[0]["command"].as_str().unwrap(), steps[0]["params"].clone()).unwrap();
    let t = table(&s, "regions/Tunnel/boundaries").unwrap();
    assert_eq!(row(&t, "Inlet")["cells"][column(&t, "Speed")]["value"], 12.5);
    assert!(set(&s.case, "regions/Tunnel/Inlet", "/speed", &json!(12.5)).unwrap().is_empty(), "nothing to do");
    // as CSV, for a spreadsheet
    let text = t["csv"].as_str().map(str::to_string).unwrap_or_else(|| csv(&t));
    assert!(text.starts_with("Name,Type,Surfaces,Speed,Pressure,Temperature\n"), "{text}");
    assert!(text.contains("Inlet,Inlet,\u{2212}X,12.5 m/s"), "{text}");
}

#[test]
fn stopping_criteria_reports_and_meshes() {
    let mut s = Session::default();
    execute(&mut s, "stopping.add", json!({"criterion": {"name": "Short", "type": "steps", "steps": 50}})).unwrap();
    let t = table(&s, "stopping").unwrap();
    let short = row(&t, "Short");
    assert_eq!(short["cells"][column(&t, "On")], json!({"text": "on", "value": true, "edit": "enabled"}));
    assert_eq!(short["cells"][column(&t, "Watches")]["text"], "steps");
    assert_eq!(short["cells"][column(&t, "Limit")]["edit"], "/steps");
    // switched off and given another limit, each one command
    let off = set(&s.case, "stopping/Short", "enabled", &json!(false)).unwrap();
    assert_eq!(off[0]["command"], "stopping.enable");
    execute(&mut s, "stopping.enable", off[0]["params"].clone()).unwrap();
    let limit = set(&s.case, "stopping/Short", "/steps", &json!(80.0)).unwrap();
    execute(&mut s, limit[0]["command"].as_str().unwrap(), limit[0]["params"].clone()).unwrap();
    let c = s.case.stopping.by_name("Short").unwrap();
    assert!(!c.enabled);
    assert_eq!(serde_json::to_value(c).unwrap()["steps"], 80);
    assert!(set(&s.case, "stopping/Short", "/steps", &json!(80.5)).unwrap_err().contains("whole number"));

    let t = table(&s, "reports").unwrap();
    let cd = row(&t, "Drag coefficient");
    assert_eq!(cd["cells"][column(&t, "Kind")]["text"], "Force coefficient");
    assert_eq!(cd["cells"][column(&t, "Direction")]["text"], "+X");
    assert_eq!(cd["cells"][column(&t, "Surfaces")]["text"], "the whole part");

    let t = table(&s, "meshes").unwrap();
    let first = &t["rows"][0];
    assert_eq!(first["cells"][column(&t, "Solver's")]["value"], true);
    assert!(table(&s, "plots").unwrap_err().contains("has no table"));
    assert!(execute(&mut s, "folder.table", json!({"path": "regions/Nowhere/boundaries"})).is_err());
}
