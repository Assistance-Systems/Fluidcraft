//! `object.patch`: one setting of an object by its JSON pointer (units, ${Param}, refusals, a run
//! that goes) and the commands a panel's in-place edit turns into (`objectpatch::commands_for`).

use fluidcraft::case::{Case, ObjectList};
use fluidcraft_api::objectpatch::{commands_for, json_diff};
use fluidcraft_api::{execute, Session};
use serde::{de::DeserializeOwned, Serialize};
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

/// A setting is named as `value.set` names it too, and several are given as a map of names and values.
#[test]
fn a_setting_goes_by_its_plain_name_too_and_several_in_a_map() {
    let (mut s, n) = with_stop();
    let passes = |s: &Session| s.case.stopping.by_name("Passes").unwrap().kind.clone();
    ok(&mut s, "object.patch", json!({"kind": "stop", "name": n, "path": "passes", "value": 3.5}));
    assert_eq!(passes(&s), fluidcraft::case::StopKind::FlowThroughs { passes: 3.5 });
    ok(&mut s, "object.patch", json!({"kind": "stop", "name": n, "changes": {"passes": 5.0, "/enabled": false}}));
    assert_eq!((passes(&s), s.case.stopping.by_name(&n).unwrap().enabled), (fluidcraft::case::StopKind::FlowThroughs { passes: 5.0 }, false));
    // (one change that was not put into a list)
    ok(&mut s, "object.patch", json!({"kind": "stop", "name": n, "changes": {"path": "/enabled", "value": true}}));
    assert!(s.case.stopping.by_name(&n).unwrap().enabled);
    // further down, and in a list
    ok(&mut s, "mesh.add", json!({"mesh": {"name": "M", "type": "polyhedral", "source": "automated", "base_size": 0.1}}));
    ok(&mut s, "object.patch", json!({"kind": "mesh", "name": "M", "path": "controls.no_prism_layers", "value": true}));
    assert_eq!(ok(&mut s, "object.get", json!({"kind": "mesh", "name": "M"}))["object"]["controls"], json!({"no_prism_layers": true}));
    ok(&mut s, "report.add", json!({"report": {"name": "Fx", "type": "force", "direction": [1.0, 0.0, 0.0]}}));
    ok(&mut s, "object.patch", json!({"kind": "report", "name": "Fx", "path": "direction.2", "value": 1.0}));
    assert_eq!(ok(&mut s, "object.get", json!({"kind": "report", "name": "Fx"}))["object"]["direction"], json!([1.0, 0.0, 1.0]));
    // an empty map changes nothing, and says what to give
    assert!(err(&mut s, "object.patch", json!({"kind": "stop", "name": n, "changes": {}})).contains("a map of names and values"));
}

/// A number that is at its default is left out of the object: it takes a unit or an expression all the same.
#[test]
fn a_number_that_is_not_in_the_object_yet_takes_a_unit_or_an_expression() {
    let mut s = Session::default();
    ok(&mut s, "mesh.add", json!({"mesh": {"name": "M", "type": "polyhedral", "source": "automated", "base_size": 0.1}}));
    let first = |s: &mut Session| ok(s, "object.get", json!({"kind": "mesh", "name": "M"}))["object"]["controls"]["first_layer"].clone();
    assert_eq!(first(&mut s), json!(null));
    ok(&mut s, "object.patch", json!({"kind": "mesh", "name": "M", "path": "/controls/first_layer", "value": "0.2 mm"}));
    assert_eq!(first(&mut s), json!(0.0002));
    ok(&mut s, "object.patch", json!({"kind": "mesh", "name": "M", "path": "/controls/first_layer", "value": null}));
    assert_eq!(first(&mut s), json!(null));
    ok(&mut s, "parameter.add", json!({"name": "h", "value": "0.1 mm"}));
    ok(&mut s, "object.patch", json!({"kind": "mesh", "name": "M", "path": "/controls/first_layer", "value": "${h} * 3"}));
    assert!((first(&mut s).as_f64().unwrap() - 0.0003).abs() < 1e-12);
    ok(&mut s, "parameter.set", json!({"name": "h", "value": "0.2 mm"}));
    assert!((first(&mut s).as_f64().unwrap() - 0.0006).abs() < 1e-12);
    let e = err(&mut s, "object.patch", json!({"kind": "mesh", "name": "M", "path": "/controls/first_layer", "value": "3 s"}));
    assert!(e.contains("length"), "{e}");
}

/// A command that takes a number and is given a text with a unit says what the number is.
#[test]
fn a_text_with_a_unit_where_a_number_goes_is_told_as_the_number_it_is() {
    let mut s = Session::default();
    let e = err(&mut s, "mesh.add", json!({"mesh": {"name": "M", "type": "polyhedral", "source": "automated", "base_size": "12 mm"}}));
    assert!(e.ends_with("expected f64: give the number alone, and in SI units 12 mm is 0.012 m"), "{e}");
    let e = err(&mut s, "case.set", json!({"speed": "100 km/h"}));
    assert!(e.ends_with("in SI units 100 km/h is 27.7777778 m/s"), "{e}");
    let e = err(&mut s, "stopping.add", json!({"criterion": {"name": "Time", "type": "physical_time", "seconds": "2 min"}}));
    assert!(e.ends_with("in SI units 2 min is 120 s"), "{e}");
    // no unit, or one that says nothing about the number to give
    for given in ["fast", "12", "5°"] {
        let e = err(&mut s, "case.set", json!({"speed": given}));
        assert!(e.ends_with("expected f64"), "{given}: {e}");
    }
}

#[test]
fn a_bad_pointer_or_value_is_refused_with_the_reason_and_changes_nothing() {
    let (mut s, n) = with_stop();
    let before = s.case.clone();
    for (path, value, word) in [
        ("", json!(1.0), "names no setting"),
        ("/", json!(1.0), "names no setting"),
        ("pases", json!(1.0), "not a setting"),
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

/// A case with objects of each kind that have as much set as they take: all that is left out of an object at its default.
fn with_all_set() -> Case {
    let mut s = Session::default();
    s.case.tunnel.out = std::env::temp_dir();
    let field = json!({"name": "Pressure"});
    let repeat = json!({"type": "delta", "count": 3, "start": 0.0, "step": 0.1});
    for part in [
        json!({"name": "Point", "shape": {"type": "point", "at": [1.0, 0.0, 0.0]}}),
        json!({"name": "Planes", "group": "Cuts", "shape": {"type": "plane", "origin": [0.0, 0.0, 0.0], "normal": [1.0, 0.0, 0.0], "repeat": repeat}}),
        json!({"name": "Shells", "shape": {"type": "isosurface", "field": field, "value": 1.0, "repeat": repeat, "smooth_geometry": 4}}),
    ] {
        ok(&mut s, "derived_part.add", json!({ "part": part }));
    }
    let force = json!({"direction": [1.0, 0.0, 0.0], "surfaces": ["Body"], "display_unit": "kN", "average_over": {"last_samples": 50}, "group": "Forces", "part": "pressure", "per_surface": true});
    let with = |base: &Value, more: Value| {
        let mut all = base.clone();
        all.as_object_mut().unwrap().extend(more.as_object().unwrap().clone());
        all
    };
    for report in [
        with(&force, json!({"name": "Force", "type": "force"})),
        with(&force, json!({"name": "Coefficient", "type": "force_coefficient", "display_unit": null, "reference_area": 2.0, "reference_speed": 30.0, "reference_density": 1.2})),
        json!({"name": "Drop", "type": "pressure_drop", "from": ["Inlet"], "to": ["Outlet"], "display_unit": "bar"}),
        json!({"name": "Probe", "type": "probe", "at": [1.0, 0.0, 0.0], "field": field, "at_part": "Point"}),
        json!({"name": "Sum", "type": "expression", "expression": "${Force} * 2", "unit": "N"}),
    ] {
        ok(&mut s, "report.add", json!({ "report": report }));
    }
    let axis = json!({"log": true, "label": "Newton", "min": 1.0, "max": 10.0, "reverse": true});
    let plot = json!({
        "name": "Plot", "reports": ["Force"], "normalisation": "off", "group": "Plots", "tables": [{"table": "Measured", "x": "a", "y": "b"}], "in_report": false,
        "sampling": {"every": {"steps": 5}, "start": {"step": 10}}, "show_mean": {"last_samples": 50}, "show_each_surface": true,
        "style": {"title": "Forces", "x": axis, "y": axis, "y2": axis, "series": {"Force": {"colour": "#ff0000", "width": 3.0, "dashed": true, "visible": false}}},
    });
    ok(&mut s, "monitor.add", json!({ "monitor": plot }));
    ok(&mut s, "monitor.add", json!({"monitor": {"name": "Residuals too", "reports": [], "residuals": true, "equations": ["p"]}}));
    ok(
        &mut s,
        "mesh.add",
        json!({"mesh": {"name": "Second", "type": "polyhedral", "source": "automated", "base_size": 0.1, "controls": {"level": "final", "no_prism_layers": true, "curvature": 24.0}}}),
    );
    let first = s.case.meshes.get(0).unwrap().name.clone();
    let update = json!({"every": 5.0, "unit": "steps"});
    ok(&mut s, "scene.add", json!({"scene": {"name": "Meshes", "type": "mesh", "mesh": first, "also": ["Second"], "update": update, "in_report": false, "group": "Views"}}));
    let scene = json!({
        "name": "Flow", "type": "field", "update": update, "outline": false, "axes": false, "background": [0.0, 0.0, 0.0], "mirror_at_symmetry": true,
        "annotations": [{"text": "Hello"}], "clip": [{"point": [0.0, 0.0, 0.0], "normal": [1.0, 0.0, 0.0]}],
        "picture": {"width": 800, "height": 600, "text_scale": 2.0, "transparent": true},
    });
    ok(&mut s, "scene.add", json!({ "scene": scene }));
    ok(&mut s, "field_function.add", json!({"function": {"name": "Half", "expression": "$Pressure / 2", "unit": "Pa"}}));
    for stop in [
        json!({"name": "Low", "type": "residual", "equations": ["p"], "below": 1e-6, "enabled": false, "logic": "and"}),
        json!({"name": "High", "type": "report_limit", "report": "Force", "value": 5.0, "above": true, "start": 3.0, "basis": "iterations"}),
    ] {
        ok(&mut s, "stopping.add", json!({ "criterion": stop }));
    }
    s.case.clone()
}

/// The settings of an object, each as the place of the group it is in and its name there, the innermost first.
fn settings(v: &Value, at: &str, out: &mut Vec<(String, String)>) {
    for (k, inner) in v.as_object().into_iter().flatten() {
        settings(inner, &format!("{at}/{k}"), out);
        out.push((at.to_string(), k.clone()));
    }
}

/// Take each setting of the objects of `list`, of the kind `kind`, that has a default back to it, as a panel that edits the
/// case in place does, and run the command that is made of it. What was tried is added to `tried`, what went wrong to `wrong`.
fn back_to_defaults<T: Serialize + DeserializeOwned>(case: &Case, kind: &str, list: fn(&mut Case) -> &mut ObjectList<T>, tried: &mut Vec<String>, wrong: &mut Vec<String>) {
    let objects: Vec<Value> = list(&mut case.clone()).0.iter().map(|o| serde_json::to_value(o).unwrap()).collect();
    for (i, object) in objects.iter().enumerate() {
        let mut places = vec![];
        settings(object, "", &mut places);
        // (a name is no setting: object.rename changes it)
        for (group, name) in places.into_iter().filter(|(group, name)| !(group.is_empty() && name == "name")) {
            let mut less = object.clone();
            less.pointer_mut(&group).and_then(Value::as_object_mut).and_then(|g| g.remove(&name)).unwrap();
            // (one that every such object must have has no default)
            let Ok(edited) = serde_json::from_value::<T>(less.clone()) else { continue };
            let mut after = case.clone();
            list(&mut after).0[i] = edited;
            // the object written without it, where some units are worked out again from what a report reads
            let mut without = Session::default();
            without.case = case.clone();
            ok(&mut without, "object.set", json!({"kind": kind, "name": object["name"], "object": less}));
            let mut s = Session::default();
            s.case = case.clone();
            let commands = commands_for(&s.case, &after);
            let what = format!("{} {group}/{name}", object["name"]);
            assert!(!commands.unmapped, "{what}");
            let refused = commands.commands.into_iter().find_map(|(id, p)| execute(&mut s, &id, p).err());
            match refused {
                Some(e) => wrong.push(format!("{what}: {e}")),
                None if s.case != without.case => wrong.push(format!("{what}: another case")),
                None => {}
            }
            tried.push(what);
        }
    }
}

/// What a panel puts back as it was at first, a box that is unticked or a list that is emptied, is left out of the object
/// as it is written down. It went to the command as null, which only a setting that may be missing takes.
#[test]
fn every_setting_goes_back_to_its_default_in_a_panel() {
    let case = with_all_set();
    let (mut tried, mut wrong) = (vec![], vec![]);
    back_to_defaults(&case, "mesh", |c| &mut c.meshes, &mut tried, &mut wrong);
    back_to_defaults(&case, "stop", |c| &mut c.stopping, &mut tried, &mut wrong);
    back_to_defaults(&case, "report", |c| &mut c.reports, &mut tried, &mut wrong);
    back_to_defaults(&case, "monitor", |c| &mut c.monitors, &mut tried, &mut wrong);
    back_to_defaults(&case, "scene", |c| &mut c.scenes, &mut tried, &mut wrong);
    back_to_defaults(&case, "field_function", |c| &mut c.field_functions, &mut tried, &mut wrong);
    back_to_defaults(&case, "derived_part", |c| &mut c.derived_parts, &mut tried, &mut wrong);
    println!("{} settings:\n{}", tried.len(), tried.join("\n"));
    assert!(wrong.is_empty(), "{} of {}:\n{}", wrong.len(), tried.len(), wrong.join("\n"));
    assert!(tried.len() > 60, "{}", tried.len());
}

/// null for a setting's default, as the command says: alone or among other changes, and for a setting that has no null.
#[test]
fn null_is_the_default_of_a_setting() {
    let mut s = Session::default();
    s.case = with_all_set();
    let also = |s: &Session| match &s.case.scenes.by_name("Meshes").unwrap().kind {
        fluidcraft::case::SceneKind::Mesh { mesh, also } => (mesh.clone(), also.clone()),
        _ => unreachable!(),
    };
    let (first, _) = also(&s);
    // the second of two meshes in a scene taken away, then the first of them, as Studio's boxes do
    ok(&mut s, "object.patch", json!({"kind": "scene", "name": "Meshes", "path": "/also", "value": null}));
    assert_eq!(also(&s), (first, vec![]));
    let u = ok(&mut s, "case.undo", json!({}));
    assert_eq!(u["undone"], "set also of scene \"Meshes\" back to its default");
    ok(&mut s, "object.patch", json!({"kind": "scene", "name": "Meshes", "changes": [{"path": "/mesh", "value": "Second"}, {"path": "/also", "value": null}]}));
    assert_eq!(also(&s), ("Second".to_string(), vec![]));
    // a box and a number that may be missing
    let r = ok(
        &mut s,
        "object.patch",
        json!({"kind": "report", "name": "Coefficient", "changes": [{"path": "/per_surface", "value": null}, {"path": "/reference_speed", "value": null}]}),
    );
    assert!(r["object"].get("per_surface").is_none() && r["object"].get("reference_speed").is_none(), "{r}");
    // what an object must have has no default, and a misspelt name is one with null too
    let before = s.case.clone();
    for (path, word) in [("/mesh", "mesh"), ("/alos", "did you mean `also`")] {
        let e = err(&mut s, "object.patch", json!({"kind": "scene", "name": "Meshes", "path": path, "value": null}));
        assert!(e.contains(word), "{e}");
    }
    assert!(err(&mut s, "object.patch", json!({"kind": "scene", "name": "Meshes", "path": "/also"})).contains("null for its default"));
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
