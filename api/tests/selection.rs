//! Several nodes of the tree selected together: `case.batch`, which runs several commands as
//! one step; the menu of a selection (`node.actions` with `paths`); and the settings selected
//! objects share, which an edit sets in all of them (`selection::shared`, `selection::set`).

use fluidcraft_api::nodeactions::{actions_of, NodeAction, Role, State};
use fluidcraft_api::{execute, selection, Session};
use serde_json::{json, Value};

/// The wind tunnel with its sides split into four boundaries (slip walls), and their paths.
fn four_sides() -> (Session, Vec<String>) {
    let mut s = Session::default();
    execute(&mut s, "boundary.split", json!({"region": "Tunnel", "name": "Tunnel sides"})).unwrap();
    let sides = ["\u{2212}Y", "+Y", "\u{2212}Z", "+Z"].iter().map(|x| format!("regions/Tunnel/Tunnel sides {x}")).collect();
    (s, sides)
}

fn side(s: &Session, which: &str) -> Value {
    let b = s.case.setup.regions.get(0).unwrap().boundaries.by_name(&format!("Tunnel sides {which}")).unwrap();
    serde_json::to_value(&b.kind).unwrap()
}

fn entry<'a>(list: &'a [NodeAction], label: &str) -> &'a NodeAction {
    list.iter().find(|a| a.label == label).unwrap_or_else(|| panic!("no \"{label}\" in {:?}", list.iter().map(|a| &a.label).collect::<Vec<_>>()))
}

/// Run what entry `a` runs.
fn run(s: &mut Session, a: &NodeAction) -> Value {
    assert!(a.enabled, "\"{}\" is greyed: {:?}", a.label, a.why_not);
    execute(s, a.command.as_deref().unwrap(), a.params.clone().unwrap()).unwrap_or_else(|e| panic!("\"{}\": {e}", a.label)).json
}

#[test]
fn a_batch_is_one_step_and_all_or_nothing() {
    let mut s = Session::default();
    let (reports, speed) = (s.case.reports.len(), s.case.tunnel.speed);
    let (entries, steps) = (s.history.entries().len(), s.history.undo_steps());
    let three = json!([
        {"command": "report.add", "params": {"report": {"name": "Lift", "type": "force_coefficient", "direction": [0, 0, 1]}}},
        {"command": "object.rename", "params": {"kind": "report", "name": "Lift", "new_name": "Cl"}},
        {"command": "case.set", "params": {"speed": 12.0}},
    ]);
    let r = execute(&mut s, "case.batch", json!({ "commands": three })).unwrap().json;
    assert_eq!(r["steps"], 3, "{r}");
    assert!(s.case.reports.by_name("Cl").is_some());
    assert_eq!(s.case.tunnel.speed, 12.0);
    // one journal entry and one undo step, which say what the batch began with
    assert_eq!(s.history.entries().len(), entries + 1);
    assert_eq!(s.history.undo_steps(), steps + 1);
    let j = execute(&mut s, "journal.get", json!({})).unwrap().json;
    let last = j["entries"].as_array().unwrap().last().unwrap().clone();
    assert_eq!(last["command"], "case.batch");
    assert_eq!(last["label"], "add report \"Lift\" and 2 more", "{last}");
    let u = execute(&mut s, "case.undo", json!({})).unwrap().json;
    assert_eq!(u["undone"], "add report \"Lift\" and 2 more");
    assert_eq!((s.case.reports.len(), s.case.tunnel.speed), (reports, speed), "one undo takes all three back");
    execute(&mut s, "case.redo", json!({})).unwrap();
    assert_eq!(s.case.tunnel.speed, 12.0);
    execute(&mut s, "case.undo", json!({})).unwrap();

    // its own words, when it has them
    execute(&mut s, "case.batch", json!({"commands": [{"command": "case.set", "params": {"speed": 7.0}}], "label": "set the speed of the test"})).unwrap();
    assert_eq!(s.history.label(false, &s.case).as_deref(), Some("set the speed of the test"));
    execute(&mut s, "case.undo", json!({})).unwrap();

    // a step that fails: nothing changed, no undo step, and the error says which step
    let steps = s.history.undo_steps();
    let e = execute(&mut s, "case.batch", json!({"commands": [{"command": "case.set", "params": {"speed": 12.0}}, {"command": "object.rename", "params": {"kind": "report", "name": "Nothing", "new_name": "x"}}]})).unwrap_err();
    assert!(e.message.starts_with("step 2 of 2 (object.rename) failed, so nothing changed: "), "{e}");
    assert_eq!(s.case.tunnel.speed, speed);
    assert_eq!(s.history.undo_steps(), steps);

    // what it does not take
    for (commands, says) in [
        (json!([]), "give the commands to run as one step"),
        (json!([{"command": "nope.nope"}]), "no command `nope.nope`"),
        (json!([{"command": "case.check"}]), "`case.check` only reads"),
        (json!([{"command": "case.undo"}]), "`case.undo` does more than change the case"),
        (json!([{"command": "case.batch", "params": {"commands": []}}]), "`case.batch` does more than change the case"),
        (json!([{"command": "run.start"}]), "`run.start` does more than change the case"),
    ] {
        let e = execute(&mut s, "case.batch", json!({ "commands": commands })).unwrap_err();
        assert!(e.message.contains(says), "{commands}: {e}");
    }
    assert_eq!(s.history.undo_steps(), steps);
    // every command of the objects of the tree can be a step of it
    for id in ["boundary.set", "object.delete", "setup.delete", "stopping.enable", "object.set", "value.set", "clipboard.paste"] {
        assert!(fluidcraft_api::commands::find(id).unwrap().batch, "{id}");
    }
}

#[test]
fn the_menu_of_several_boundaries() {
    let (mut s, sides) = four_sides();
    let r = execute(&mut s, "node.actions", json!({ "paths": sides })).unwrap().json;
    assert_eq!(r["selection"], "4 boundaries", "{r}");
    assert_eq!(r["paths"].as_array().unwrap().len(), 4);
    let list = actions_of(&s.case, &sides, State::of(&s)).unwrap();
    let roles: Vec<Role> = list.iter().map(|a| a.role).collect();
    assert_eq!(roles[..4], [Role::Rename, Role::Duplicate, Role::Copy, Role::Paste]);
    assert_eq!(list.last().unwrap().role, Role::Help);
    assert_eq!(entry(&list, "Rename").why_not.as_deref(), Some("Rename one at a time"));
    // Copy puts all four on the clipboard
    assert_eq!(entry(&list, "Copy").params, Some(json!({ "paths": sides })));

    // Type: a choice sets all four, ticked when all four have it
    let ty = &entry(&list, "Type").items;
    assert_eq!(entry(ty, "Slip wall").checked, Some(true));
    let wall = entry(ty, "Wall");
    assert_eq!(wall.checked, Some(false));
    assert_eq!(wall.command.as_deref(), Some("case.batch"));
    assert_eq!(wall.params.as_ref().unwrap()["label"], "type: Wall for 4 boundaries");
    run(&mut s, wall);
    for x in ["\u{2212}Y", "+Y", "\u{2212}Z", "+Z"] {
        assert_eq!(side(&s, x), json!({"type": "wall", "slip": false}), "{x}");
    }
    let u = execute(&mut s, "case.undo", json!({})).unwrap().json;
    assert_eq!(u["undone"], "type: Wall for 4 boundaries");
    assert_eq!(side(&s, "+Z"), json!({"type": "wall", "slip": true}), "one undo brings all four back");

    // Combine: the first keeps its settings and takes the others' surfaces
    let combine = entry(&list, "Combine");
    assert_eq!(combine.params, Some(json!({"region": "Tunnel", "names": ["Tunnel sides \u{2212}Y", "Tunnel sides +Y", "Tunnel sides \u{2212}Z", "Tunnel sides +Z"]})));
    run(&mut s, combine);
    let names: Vec<String> = s.case.setup.regions.get(0).unwrap().boundaries.iter().map(|b| b.name.clone()).collect();
    assert_eq!(names, ["Inlet", "Outlet", "Tunnel sides \u{2212}Y", "Part surface"]);
    execute(&mut s, "case.undo", json!({})).unwrap();

    // Copy conditions from: the boundary picked gives the others its type and values, as one
    // step; picked among them, the other three
    let from = &entry(&list, "Copy conditions from").items;
    let inlet = entry(from, "Inlet");
    assert_eq!(inlet.command.as_deref(), Some("boundary.copy_conditions"));
    run(&mut s, inlet);
    let kind = |s: &Session, n: &str| serde_json::to_value(&s.case.setup.regions.get(0).unwrap().boundaries.by_name(n).unwrap().kind).unwrap();
    for x in ["\u{2212}Y", "+Y", "\u{2212}Z", "+Z"] {
        assert_eq!(side(&s, x), kind(&s, "Inlet"), "{x}");
    }
    execute(&mut s, "case.undo", json!({})).unwrap();
    assert_eq!(side(&s, "+Z"), json!({"type": "wall", "slip": true}));
    let first = entry(from, "Tunnel sides \u{2212}Y");
    assert_eq!(first.params.as_ref().unwrap()["to"], json!(["Tunnel sides +Y", "Tunnel sides \u{2212}Z", "Tunnel sides +Z"]));

    // Delete: all four go, and one undo brings them back
    let n = s.case.setup.regions.get(0).unwrap().boundaries.len();
    let delete = entry(&list, "Delete");
    assert_eq!(delete.params.as_ref().unwrap()["label"], "delete 4 boundaries");
    run(&mut s, delete);
    assert_eq!(s.case.setup.regions.get(0).unwrap().boundaries.len(), n - 4);
    execute(&mut s, "case.undo", json!({})).unwrap();
    assert_eq!(s.case.setup.regions.get(0).unwrap().boundaries.len(), n);

    // Duplicate: a copy of each
    run(&mut s, entry(&list, "Duplicate"));
    assert_eq!(s.case.setup.regions.get(0).unwrap().boundaries.len(), n + 4);

    // while a run goes, what changes the set-up is greyed
    let busy = State { busy: true, ..State::of(&s) };
    let list = actions_of(&s.case, &sides, busy).unwrap();
    for label in ["Type", "Combine", "Copy conditions from", "Delete"] {
        assert!(!entry(&list, label).enabled, "{label}");
    }
}

/// Several parts of a setup case: Assign to region… picks them all, and the region filled in
/// (as Studio's dialog does) puts them there in one step.
#[test]
fn several_parts_are_assigned_to_a_region_together() {
    let mut s = Session::default();
    let inputs = json!({"template": "free_fall_lifeboat", "hull": "/nonexistent/hull.stl", "scale": 1.0, "mass": 14000.0, "cg": [4.0, 0.0, 1.2], "inertia": [2e4, 1e5, 1e5], "drop_height": 32.0, "ramp_angle": 0.61, "slide_length": 6.0, "hull_length": 8.0});
    execute(&mut s, "template.apply", json!({ "inputs": inputs })).unwrap();
    execute(&mut s, "part.add", json!({"part": {"name": "Fin", "file": "fin.stl", "scale": 1.0, "surfaces": ["surface"]}})).unwrap();
    let parts = vec!["geometry/Hull".to_string(), "geometry/Fin".to_string()];
    let list = actions_of(&s.case, &parts, State::of(&s)).unwrap();
    let a = entry(&list, "Assign to region…");
    assert_eq!((a.studio, a.fill), (Some("assign_parts"), Some("region")));
    let mut p = a.params.clone().unwrap();
    assert_eq!(p, json!({"parts": ["Hull", "Fin"]}));
    p["region"] = json!("Inner");
    execute(&mut s, "parts.assign", p).unwrap();
    let inner: Vec<String> = s.case.setup.regions.by_name("Inner").unwrap().boundaries.iter().flat_map(|b| b.surfaces.clone()).collect();
    assert!(inner.iter().any(|x| x.starts_with("Hull/")) && inner.iter().any(|x| x.starts_with("Fin/")), "{inner:?}");
}

#[test]
fn several_stopping_criteria_are_switched_on_and_off_together() {
    let mut s = Session::default();
    execute(&mut s, "stopping.add", json!({"criterion": {"name": "Short", "type": "steps", "steps": 50}})).unwrap();
    let names: Vec<String> = s.case.stopping.iter().map(|c| c.name.clone()).collect();
    assert!(names.len() >= 2, "{names:?}");
    let paths: Vec<String> = names.iter().map(|n| format!("stopping/{n}")).collect();
    let menu = |s: &Session| actions_of(&s.case, &paths, State::of(s)).unwrap();
    let list = menu(&s);
    assert_eq!(entry(&list, "Enable").why_not.as_deref(), Some("They are all on already"));
    let disable = entry(&list, "Disable");
    run(&mut s, disable);
    assert!(s.case.stopping.iter().all(|c| !c.enabled));
    // one of them on again: Enable switches on the others only
    execute(&mut s, "stopping.enable", json!({"name": names[0], "enabled": true})).unwrap();
    let list = menu(&s);
    let enable = entry(&list, "Enable");
    let steps = enable.params.as_ref().unwrap();
    let n = if names.len() == 2 { 1 } else { steps["commands"].as_array().unwrap().len() };
    assert_eq!(n, names.len() - 1, "{steps}");
    run(&mut s, enable);
    assert!(s.case.stopping.iter().all(|c| c.enabled));
}

#[test]
fn a_selection_of_several_kinds() {
    let mut s = Session::default();
    let paths = vec!["reports/Drag force".to_string(), "regions/Tunnel/Inlet".to_string()];
    let r = execute(&mut s, "node.actions", json!({ "paths": paths })).unwrap().json;
    assert_eq!(r["selection"], "2 objects");
    let list = actions_of(&s.case, &paths, State::of(&s)).unwrap();
    assert!(!list.iter().any(|a| a.label == "Type" || a.label == "Combine"));
    assert_eq!(list.last().unwrap().params, Some(json!({"term": "Selection"})));
    // Delete takes both, as one step
    let reports = s.case.reports.len();
    run(&mut s, entry(&list, "Delete"));
    assert_eq!(s.case.reports.len(), reports - 1);
    assert!(s.case.setup.regions.get(0).unwrap().boundaries.by_name("Inlet").is_none());
    execute(&mut s, "case.undo", json!({})).unwrap();
    assert_eq!(s.case.reports.len(), reports);
    assert!(s.case.setup.regions.get(0).unwrap().boundaries.by_name("Inlet").is_some());
    // what one of them cannot do is greyed with its reason
    let paths = vec!["reports/Drag force".to_string(), "stopping".to_string()];
    let list = actions_of(&s.case, &paths, State::of(&s)).unwrap();
    assert_eq!(entry(&list, "Delete").why_not.as_deref(), Some("stopping: not for this kind of node"));
    // the settings of objects of several kinds are not set together
    assert!(selection::shared(&s.case, &paths).unwrap_err().contains("several kinds"));
    // nothing at a path
    assert!(execute(&mut s, "node.actions", json!({"paths": ["reports/Drag force", "reports/Nothing"]})).unwrap_err().message.contains("reports/Nothing"));
    assert!(execute(&mut s, "node.actions", json!({})).is_err());
}

#[test]
fn what_selected_objects_share_is_set_in_all_of_them_as_one_step() {
    let (mut s, sides) = four_sides();
    let two = &sides[2..];
    for (name, speed) in [("Tunnel sides \u{2212}Z", 10.0), ("Tunnel sides +Z", 20.0)] {
        execute(&mut s, "boundary.set", json!({"region": "Tunnel", "name": name, "kind": {"type": "inlet", "speed": speed, "direction": [0.0, 0.0, 1.0]}})).unwrap();
    }
    let fields = selection::shared(&s.case, two).unwrap();
    let keys: Vec<&str> = fields.iter().map(|f| f.key.as_str()).collect();
    assert_eq!(keys, ["/direction/0", "/direction/1", "/direction/2", "/speed"], "{fields:?}");
    let speed = &fields[3];
    assert_eq!((speed.field.as_str(), speed.same(), speed.distinct()), ("speed", None, 2));
    assert_eq!(fields[2].same(), Some(&json!(1.0)));
    assert_eq!(fields[2].component, Some(2));
    // a slip wall and an inlet share nothing to set
    assert!(selection::shared(&s.case, &sides[1..3]).unwrap().is_empty());

    // 15 m/s for both: one boundary.set each, as one step
    let steps = selection::set(&s.case, two, "/speed", &json!(15.0)).unwrap();
    assert_eq!(steps.len(), 2);
    assert_eq!(steps[0]["command"], "boundary.set");
    let label = selection::label(&s.case, two, "speed", &json!(15.0));
    assert_eq!(label, "set speed of 2 boundaries to 15.0");
    execute(&mut s, "case.batch", json!({"commands": steps, "label": label})).unwrap();
    assert_eq!(side(&s, "\u{2212}Z")["speed"], 15.0);
    assert_eq!(side(&s, "+Z")["speed"], 15.0);
    assert_eq!(side(&s, "+Z")["direction"], json!([0.0, 0.0, 1.0]), "the rest stays");
    // those that have the value already are left alone
    assert!(selection::set(&s.case, two, "/speed", &json!(15.0)).unwrap().is_empty());
    execute(&mut s, "case.undo", json!({})).unwrap();
    assert_eq!((side(&s, "\u{2212}Z")["speed"].clone(), side(&s, "+Z")["speed"].clone()), (json!(10.0), json!(20.0)));

    // reports: a setting of their own, set with object.set
    let reports: Vec<String> = ["Drag force", "Lift force", "Side force"].iter().map(|r| format!("reports/{r}")).collect();
    assert_eq!(selection::word(&s.case, &reports), "3 reports");
    let fields = selection::shared(&s.case, &reports).unwrap();
    let f = fields.iter().find(|f| f.component == Some(0)).unwrap_or_else(|| panic!("a vector they share: {fields:?}"));
    let steps = selection::set(&s.case, &reports, &f.key, &json!(0.5)).unwrap();
    assert!(!steps.is_empty() && steps.iter().all(|x| x["command"] == "object.set"), "{steps:?}");
    execute(&mut s, "case.batch", json!({ "commands": steps })).unwrap();
    let after = selection::shared(&s.case, &reports).unwrap();
    assert_eq!(after.iter().find(|g| g.key == f.key).unwrap().same(), Some(&json!(0.5)), "{after:?}");
    // the words for a selection
    assert_eq!(selection::word(&s.case, &sides), "4 boundaries");
    assert_eq!(selection::word(&s.case, &sides[..1]), "boundary");
    assert_eq!(selection::word(&s.case, &["reports/Drag force".to_string(), "stopping".to_string()]), "2 objects");
}

/// No-slip walls selected together share their solar absorptivity and transmissivity once
/// their physics has a solar load; a transmissivity set in all of them leaves each absorptivity
/// at most what is left of 1, as the wall's own panel does, as one step.
#[test]
fn walls_selected_together_take_one_solar_setting() {
    let (mut s, sides) = four_sides();
    let two = &sides[2..];
    for name in ["Tunnel sides \u{2212}Z", "Tunnel sides +Z"] {
        execute(&mut s, "boundary.set", json!({"region": "Tunnel", "name": name, "kind": {"type": "wall", "slip": false}})).unwrap();
    }
    let keys = |s: &Session, paths: &[String]| -> Vec<String> { selection::shared(&s.case, paths).unwrap().into_iter().map(|f| f.key).collect() };
    // no sun, no solar settings
    assert!(!keys(&s, two).iter().any(|k| k.starts_with("/solar")), "{:?}", keys(&s, two));
    let p = s.case.setup.physics.0[0].name.clone();
    execute(&mut s, "solar.set", json!({"physics": p, "city": "Oslo"})).unwrap();
    let fields = selection::shared(&s.case, two).unwrap();
    let f = fields.iter().find(|f| f.key == "/solar/transmissivity").unwrap_or_else(|| panic!("{fields:?}"));
    assert_eq!((f.field.as_str(), f.same()), ("solar_transmissivity", Some(&json!(0.0))));
    assert!(fields.iter().any(|f| f.field == "solar_absorptivity" && f.same() == Some(&json!(1.0))), "{fields:?}");
    // a slip wall takes no sun
    assert!(!keys(&s, &sides[1..3]).iter().any(|k| k.starts_with("/solar")));

    let steps = selection::set(&s.case, two, "/solar/transmissivity", &json!(0.5)).unwrap();
    assert!(steps.len() == 2 && steps.iter().all(|x| x["command"] == "boundary.solar" && x["params"]["solar"] == json!({"transmissivity": 0.5})), "{steps:?}");
    let label = selection::label(&s.case, two, "solar_transmissivity", &json!(0.5));
    assert_eq!(label, "set solar transmissivity of 2 boundaries to 0.5");
    execute(&mut s, "case.batch", json!({"commands": steps, "label": label})).unwrap();
    let solar = |s: &Session, which: &str| s.case.setup.regions.get(0).unwrap().boundaries.by_name(&format!("Tunnel sides {which}")).unwrap().solar;
    for w in ["\u{2212}Z", "+Z"] {
        let x = solar(&s, w).unwrap_or_else(|| panic!("{w} has no solar settings"));
        assert_eq!((x.absorptivity, x.transmissivity), (0.5, 0.5), "{w}");
    }
    execute(&mut s, "case.undo", json!({})).unwrap();
    assert!(solar(&s, "\u{2212}Z").is_none() && solar(&s, "+Z").is_none());
}

/// Refinement zones selected together: Duplicate and Delete do them all, each as one step
/// (`case.batch` takes the `mesh.zone.*` commands).
#[test]
fn several_refinement_zones_are_duplicated_and_deleted_together() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-selection-zones-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 1)).unwrap();
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    let auto = json!({"name": "Auto", "type": "polyhedral", "source": "automated", "base_size": 0.0});
    execute(&mut s, "mesh.add", json!({ "mesh": auto })).unwrap();
    for z in ["Nose", "Tail"] {
        execute(&mut s, "mesh.zone.add", json!({"mesh": "Auto", "name": z})).unwrap();
    }
    let zones = |s: &mut Session| -> Vec<String> {
        let m = execute(s, "object.get", json!({"kind": "mesh", "name": "Auto"})).unwrap().json;
        m["object"]["zones"].as_array().unwrap().iter().map(|z| z["name"].as_str().unwrap().to_string()).collect()
    };
    let paths: Vec<String> = ["Nose", "Tail"].iter().map(|z| format!("meshes/Auto/zones/{z}")).collect();
    assert_eq!(selection::word(&s.case, &paths), "2 refinement zones");
    let menu = actions_of(&s.case, &paths, State::of(&s)).unwrap();
    let dup = entry(&menu, "Duplicate");
    assert_eq!(dup.command.as_deref(), Some("case.batch"));
    run(&mut s, dup);
    assert_eq!(zones(&mut s), ["Nose", "Tail", "Nose copy", "Tail copy"]);
    let menu = actions_of(&s.case, &paths, State::of(&s)).unwrap();
    run(&mut s, entry(&menu, "Delete"));
    assert_eq!(zones(&mut s), ["Nose copy", "Tail copy"]);
    execute(&mut s, "case.undo", json!({})).unwrap();
    assert_eq!(zones(&mut s).len(), 4);
    execute(&mut s, "case.undo", json!({})).unwrap();
    assert_eq!(zones(&mut s), ["Nose", "Tail"]);
    std::fs::remove_dir_all(&dir).ok();
}
