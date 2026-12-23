//! `object.patch`: one setting of an object by its JSON pointer (units, ${Param}, refusals, a run
//! that goes) and the commands a panel's in-place edit turns into (`objectpatch::commands_for`).

use fluidcraft_api::objectpatch::{commands_for, json_diff};
use fluidcraft_api::{execute, Session};
use serde_json::{json, Value};

fn ok(s: &mut Session, id: &str, p: Value) -> Value {
    execute(s, id, p).unwrap_or_else(|e| panic!("{id}: {e}")).json
}

fn err(s: &mut Session, id: &str, p: Value) -> String {
    execute(s, id, p).expect_err(id).message
}

fn with_stop() -> (Session, String) {
    let mut s = Session::default();
    ok(&mut s, "stopping.add", json!({"criterion": {"name": "Passes", "type": "flow_throughs", "passes": 2.0}}));
    (s, "Passes".into())
}

#[test]
fn a_setting_is_set_by_its_pointer_with_a_label_and_one_undo_step() {
    let (mut s, n) = with_stop();
    let r = ok(&mut s, "object.patch", json!({"kind": "stop", "name": n, "path": "/passes", "value": 3.5}));
    assert_eq!(r["object"]["passes"], 3.5);
    assert_eq!(s.case.stopping.by_name(&n).unwrap().kind, fluidcraft::case::StopKind::FlowThroughs { passes: 3.5 });
    let j = ok(&mut s, "journal.get", json!({}));
    assert!(j.to_string().contains("object.patch"), "{j}");
    let u = ok(&mut s, "case.undo", json!({}));
    assert_eq!(u["undone"], "set passes of stopping criterion \"Passes\" to 3.5");
    assert_eq!(s.case.stopping.by_name(&n).unwrap().kind, fluidcraft::case::StopKind::FlowThroughs { passes: 2.0 });
    ok(&mut s, "case.redo", json!({}));
    // several settings of one object are one step
    ok(&mut s, "object.patch", json!({"kind": "stop", "name": n, "changes": [{"path": "/passes", "value": 5.0}, {"path": "/enabled", "value": false}]}));
    let st = s.case.stopping.by_name(&n).unwrap();
    assert!(!st.enabled && st.kind == fluidcraft::case::StopKind::FlowThroughs { passes: 5.0 });
    let u = ok(&mut s, "case.undo", json!({}));
    assert!(u["undone"].as_str().unwrap().contains("2 settings"), "{u}");
    assert!(s.case.stopping.by_name(&n).unwrap().enabled);
}

#[test]
fn a_number_takes_a_unit_or_an_expression_of_parameters() {
    let mut s = Session::default();
    ok(&mut s, "stopping.add", json!({"criterion": {"name": "Time", "type": "physical_time", "seconds": 1.0}}));
    ok(&mut s, "object.patch", json!({"kind": "stop", "name": "Time", "path": "/seconds", "value": "2 min"}));
    assert_eq!(ok(&mut s, "object.get", json!({"kind": "stop", "name": "Time"}))["object"]["seconds"], 120.0);
    // the wrong kind of unit is refused with the reason, and nothing changes
    let e = err(&mut s, "object.patch", json!({"kind": "stop", "name": "Time", "path": "/seconds", "value": "3 m"}));
    assert!(e.contains("time") || e.contains("length"), "{e}");
    assert_eq!(ok(&mut s, "object.get", json!({"kind": "stop", "name": "Time"}))["object"]["seconds"], 120.0);
    // a parameter's expression: the number follows it
    ok(&mut s, "parameter.add", json!({"name": "T_end", "value": "30 s"}));
    ok(&mut s, "object.patch", json!({"kind": "stop", "name": "Time", "path": "/seconds", "value": "${T_end} * 2"}));
    assert_eq!(ok(&mut s, "object.get", json!({"kind": "stop", "name": "Time"}))["object"]["seconds"], 60.0);
    assert!(s.case.bindings.iter().any(|b| b.node == "stopping/Time" && b.field == "seconds"));
    ok(&mut s, "parameter.set", json!({"name": "T_end", "value": "1 min"}));
    assert_eq!(ok(&mut s, "object.get", json!({"kind": "stop", "name": "Time"}))["object"]["seconds"], 120.0);
}

#[test]
fn a_bad_pointer_or_value_is_refused_with_the_reason_and_changes_nothing() {
    let (mut s, n) = with_stop();
    let before = s.case.clone();
    for (path, value, word) in [
        ("passes", json!(1.0), "JSON pointer"),
        ("/pases", json!(1.0), "not a setting"),
        ("/a/b/c", json!(1.0), "not a setting"),
        ("/passes/more", json!(1.0), "is not an object"),
        ("/name", json!("x"), "rename"),
        ("/passes", json!("fast"), "parameter"),
        ("/enabled", json!(3), "object"),
    ] {
        let e = err(&mut s, "object.patch", json!({"kind": "stop", "name": n, "path": path, "value": value}));
        assert!(e.contains(word) || e.contains("invalid") || e.contains("bool"), "{path}: {e}");
        assert_eq!(s.case, before, "{path}");
    }
    assert!(err(&mut s, "object.patch", json!({"kind": "stop", "name": n})).contains("path"));
    assert!(err(&mut s, "object.patch", json!({"kind": "stop", "name": "Nope", "path": "/passes", "value": 1})).contains("no "));
    // a change that is refused part-way leaves the first one out too
    let e = err(&mut s, "object.patch", json!({"kind": "stop", "name": n, "changes": [{"path": "/passes", "value": 9.0}, {"path": "/typo", "value": 1}]}));
    assert!(e.contains("not a setting"), "{e}");
    assert_eq!(s.case, before);
}

#[test]
fn reports_plots_scenes_field_functions_and_meshes_take_patches() {
    let mut s = Session::default();
    ok(&mut s, "report.add", json!({"report": {"name": "Fx", "type": "force", "direction": [1.0, 0.0, 0.0]}}));
    ok(&mut s, "object.patch", json!({"kind": "report", "name": "Fx", "path": "/direction", "value": [0.0, 1.0, 0.0]}));
    assert_eq!(ok(&mut s, "object.get", json!({"kind": "report", "name": "Fx"}))["object"]["direction"], json!([0.0, 1.0, 0.0]));
    ok(&mut s, "field_function.add", json!({"function": {"name": "Half", "expression": "$Pressure / 2", "unit": "Pa"}}));
    ok(&mut s, "object.patch", json!({"kind": "field_function", "name": "Half", "path": "/expression", "value": "$Pressure / 4"}));
    assert_eq!(s.case.field_functions.by_name("Half").unwrap().expression, "$Pressure / 4");
    let scene = s.case.scenes.get(0).unwrap().name.clone();
    // a setting that is not there yet (an optional one) is put in
    ok(&mut s, "object.patch", json!({"kind": "scene", "name": scene, "path": "/group", "value": "Views"}));
    assert_eq!(s.case.scenes.by_name(&scene).unwrap().group.as_deref(), Some("Views"));
    // a place in a list that has no such place
    let e = err(&mut s, "object.patch", json!({"kind": "report", "name": "Fx", "path": "/direction/3", "value": 1.0}));
    assert!(e.contains("\"/direction\" is a list of 3"), "{e}");
    ok(&mut s, "object.patch", json!({"kind": "report", "name": "Fx", "path": "/direction/2", "value": 1.0}));
    assert_eq!(ok(&mut s, "object.get", json!({"kind": "report", "name": "Fx"}))["object"]["direction"], json!([0.0, 1.0, 1.0]));
    let mesh = s.case.meshes.get(0).unwrap().name.clone();
    let kind = ok(&mut s, "object.get", json!({"kind": "mesh", "name": mesh}))["object"].clone();
    if kind["type"] == "lattice" {
        ok(&mut s, "object.patch", json!({"kind": "mesh", "name": mesh, "path": "/cells", "value": 48}));
        assert_eq!(ok(&mut s, "object.get", json!({"kind": "mesh", "name": mesh}))["object"]["cells"], 48);
    }
}

#[test]
fn a_setting_can_go_back_to_its_default_and_a_misspelled_one_is_no_setting() {
    let mut s = Session::default();
    ok(&mut s, "mesh.add", json!({"mesh": {"name": "M", "type": "polyhedral", "source": "automated", "base_size": 0.1, "controls": {"no_prism_layers": true}}}));
    let layers = |s: &mut Session, off: bool| {
        ok(s, "object.patch", json!({"kind": "mesh", "name": "M", "path": "/controls/no_prism_layers", "value": off}));
        ok(s, "object.get", json!({"kind": "mesh", "name": "M"}))["object"].clone()
    };
    // the object leaves out a setting that is off, and with it the group it is alone in: it is a
    // setting of the mesh all the same, to switch off again or on
    assert_eq!(layers(&mut s, false).get("controls"), None);
    assert_eq!(layers(&mut s, false).get("controls"), None);
    assert_eq!(layers(&mut s, true)["controls"], json!({"no_prism_layers": true}));
    let mesh = layers(&mut s, false);
    let before = s.case.clone();
    let e = err(&mut s, "object.patch", json!({"kind": "mesh", "name": "M", "path": "/controls/no_prism_layer", "value": true}));
    assert!(e.contains("not a setting of this mesh: unknown field `no_prism_layer` in `controls` (did you mean `no_prism_layers`?)"), "{e}");
    // object.set takes what object.get gives, and says which name it does not know
    ok(&mut s, "object.set", json!({"kind": "mesh", "name": "M", "object": mesh}));
    let mut wrong = mesh;
    wrong["growth_ratio"] = json!(1.2);
    let e = err(&mut s, "object.set", json!({"kind": "mesh", "name": "M", "object": wrong}));
    assert!(e.contains("unknown field `growth_ratio`") && e.contains("`base_size`"), "{e}");
    assert_eq!(s.case, before);
}

#[test]
fn what_a_panel_changed_becomes_commands() {
    let (mut s, n) = with_stop();
    ok(&mut s, "report.add", json!({"report": {"name": "Fx", "type": "force", "direction": [1.0, 0.0, 0.0]}}));
    let before = s.case.clone();
    let mut after = before.clone();
    if let Some(c) = after.stopping.find(&n).and_then(|i| after.stopping.get_mut(i)) {
        c.kind = fluidcraft::case::StopKind::FlowThroughs { passes: 7.0 };
    }
    let c = commands_for(&before, &after);
    assert!(!c.unmapped);
    assert_eq!(c.commands, vec![("object.patch".to_string(), json!({"kind": "stop", "name": n, "path": "/passes", "value": 7.0}))]);
    // the commands make the same case
    for (id, p) in c.commands {
        ok(&mut s, &id, p);
    }
    assert_eq!(s.case.stopping.by_name(&n), after.stopping.by_name(&n));
    // several settings of one object: one command; two objects: two
    let mut after = s.case.clone();
    after.stopping.get_mut(after.stopping.find(&n).unwrap()).unwrap().enabled = false;
    after.stopping.get_mut(after.stopping.find(&n).unwrap()).unwrap().kind = fluidcraft::case::StopKind::FlowThroughs { passes: 1.0 };
    after.reports.get_mut(0).unwrap().name = "Fx".into();
    let c = commands_for(&s.case, &after);
    assert_eq!(c.commands.len(), 1);
    assert_eq!(c.commands[0].1["changes"].as_array().unwrap().len(), 2);
    // an added object, or a change nothing maps, is said so
    let mut more = s.case.clone();
    more.stopping.add(fluidcraft::case::StopCriterion::new(fluidcraft::case::StopKind::Steps { steps: 3 }));
    assert!(commands_for(&s.case, &more).unmapped);
    let mut other = s.case.clone();
    other.solver.mesh = "elsewhere".into();
    assert!(commands_for(&s.case, &other).unmapped);
    // the diff names the settings that differ
    assert_eq!(json_diff(&json!({"a": 1, "b": {"c": [1, 2]}}), &json!({"a": 1, "b": {"c": [1, 3]}, "d": 2})).len(), 2);
}

#[test]
fn a_run_takes_patches_of_stops_reports_plots_and_scenes_but_not_a_mesh() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-object-patch-run-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 2)).unwrap();
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    execute(&mut s, "case.set", json!({"cells": 8, "flow_throughs": 50.0, "device": "cpu", "out": dir.join("out")})).unwrap();
    ok(&mut s, "report.add", json!({"report": {"name": "Fx", "type": "force", "direction": [1.0, 0.0, 0.0]}}));
    ok(&mut s, "run.start", json!({}));
    assert!(s.running());
    let stop = s.case.stopping.get(0).unwrap().name.clone();
    ok(&mut s, "object.patch", json!({"kind": "report", "name": "Fx", "path": "/direction", "value": [0.0, 0.0, 1.0]}));
    ok(&mut s, "object.patch", json!({"kind": "stop", "name": stop, "path": "/enabled", "value": true}));
    let scene = s.case.scenes.get(0).unwrap().name.clone();
    ok(&mut s, "object.patch", json!({"kind": "scene", "name": scene, "path": "/group", "value": "Views"}));
    let mesh = s.case.meshes.get(0).unwrap().name.clone();
    let e = err(&mut s, "object.patch", json!({"kind": "mesh", "name": mesh, "path": "/cells", "value": 16}));
    assert!(e.contains("run is going"), "{e}");
    ok(&mut s, "run.stop", json!({}));
    ok(&mut s, "run.status", json!({"wait_s": 120, "until_end": true}));
    std::fs::remove_dir_all(&dir).ok();
}
