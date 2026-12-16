//! Drag and drop in the tree: what a drop does is one command (one undo step), or the reason
//! the target does not take it.

use fluidcraft_api::dragdrop::{draggable, plan, Drop};
use fluidcraft_api::nodeactions::{State, LOCKED};
use fluidcraft_api::{execute, Session};
use serde_json::{json, Value};

fn paths(p: &[&str]) -> Vec<String> {
    p.iter().map(|x| x.to_string()).collect()
}

fn drop_ok(s: &Session, dragged: &[&str], onto: &str) -> Drop {
    match plan(&s.case, &paths(dragged), onto, State::default()) {
        Some(Ok(d)) => d,
        other => panic!("{dragged:?} onto {onto}: {other:?}"),
    }
}

fn refused(s: &Session, dragged: &[&str], onto: &str) -> String {
    match plan(&s.case, &paths(dragged), onto, State::default()) {
        Some(Err(why)) => why,
        other => panic!("{dragged:?} onto {onto} should be refused: {other:?}"),
    }
}

/// Run what the drop does, as Studio does: one command, one undo step.
fn run(s: &mut Session, d: &Drop) -> Value {
    execute(s, &d.command, d.params.clone()).unwrap_or_else(|e| panic!("{} {}: {e}", d.command, d.params)).json
}

#[test]
fn a_report_dropped_on_a_plot_or_the_stopping_criteria() {
    let mut s = Session::default();
    assert!(draggable(&s.case, "reports/Drag coefficient") && !draggable(&s.case, "regions/Tunnel/Inlet") && !draggable(&s.case, "solvers/solver"));
    execute(&mut s, "monitor.add", json!({"monitor": {"name": "Forces", "reports": ["Drag force"], "x_axis": "step", "residuals": false}})).unwrap();
    execute(&mut s, "monitor.add", json!({"monitor": {"name": "My residuals", "reports": [], "x_axis": "step", "residuals": true}})).unwrap();
    // onto a plot: it shows it too, as one undo step
    let d = drop_ok(&s, &["reports/Drag coefficient"], "plots/Forces");
    assert_eq!((d.command.as_str(), d.words.as_str()), ("monitor.set_reports", "Show \"Drag coefficient\" in the plot \"Forces\""));
    run(&mut s, &d);
    assert_eq!(s.case.monitors.by_name("Forces").unwrap().reports, ["Drag force", "Drag coefficient"]);
    assert!(refused(&s, &["reports/Drag coefficient"], "plots/Forces").contains("shows \"Drag coefficient\" already"));
    assert!(refused(&s, &["reports/Drag force"], "plots/My residuals").contains("plots the residuals, not reports"));
    execute(&mut s, "case.undo", json!({})).unwrap();
    assert_eq!(s.case.monitors.by_name("Forces").unwrap().reports, ["Drag force"]);
    // onto the Plots folder: a new plot of it
    let d = drop_ok(&s, &["reports/Drag coefficient"], "plots");
    assert_eq!(d.command, "monitor.add");
    run(&mut s, &d);
    assert!(s.case.monitors.iter().any(|m| m.reports == ["Drag coefficient"] && !m.residuals));
    // onto the Stopping criteria: Stop when converged on it, once
    let before = s.case.stopping.len();
    let d = drop_ok(&s, &["reports/Drag coefficient"], "stopping");
    assert_eq!((d.command.as_str(), d.words.as_str()), ("stopping.add", "Stop the run when \"Drag coefficient\" converges"));
    run(&mut s, &d);
    assert_eq!(s.case.stopping.len(), before + 1);
    assert!(refused(&s, &["reports/Drag coefficient"], "stopping").contains("watches \"Drag coefficient\" already"));
    // two reports: one step for both
    let d = drop_ok(&s, &["reports/Drag coefficient", "reports/Drag force"], "stopping");
    assert_eq!(d.command, "stopping.add", "only the force has none yet: {d:?}");
    // anywhere else: where it can go
    let why = refused(&s, &["reports/Drag force"], "regions/Tunnel/Inlet");
    assert!(why.contains("onto a plot") && why.contains("Stopping criteria"), "{why}");
    // onto itself: nothing to say
    assert_eq!(plan(&s.case, &paths(&["reports/Drag force"]), "reports/Drag force", State::default()), None);
}

#[test]
fn several_reports_on_the_stopping_criteria_are_one_step() {
    let mut s = Session::default();
    let reports: Vec<String> = s.case.reports.iter().map(|r| format!("reports/{}", r.name)).collect();
    assert!(reports.len() >= 2, "{reports:?}");
    let before = s.case.stopping.len();
    let d = match plan(&s.case, &reports, "stopping", State::default()) {
        Some(Ok(d)) => d,
        other => panic!("{other:?}"),
    };
    assert_eq!(d.command, "case.batch", "{d:?}");
    assert!(d.words.starts_with("Stop the run when each of"), "{}", d.words);
    run(&mut s, &d);
    assert_eq!(s.case.stopping.len(), before + reports.len());
    execute(&mut s, "case.undo", json!({})).unwrap();
    assert_eq!(s.case.stopping.len(), before, "one undo takes them all back");
}

#[test]
fn an_object_dropped_on_another_of_its_folder_takes_its_place() {
    let mut s = Session::default();
    for n in ["A", "B", "C"] {
        execute(&mut s, "stopping.add", json!({"criterion": {"name": n, "type": "steps", "steps": 100}})).unwrap();
    }
    let names = |s: &Session| s.case.stopping.iter().map(|c| c.name.clone()).filter(|n| ["A", "B", "C"].contains(&n.as_str())).collect::<Vec<_>>();
    let d = drop_ok(&s, &["stopping/A"], "stopping/C");
    assert_eq!((d.params["by"].as_i64(), d.words.as_str()), (Some(2), "Move \"A\" after \"C\""));
    run(&mut s, &d);
    assert_eq!(names(&s), ["B", "C", "A"], "the others close up");
    let d = drop_ok(&s, &["stopping/A"], "stopping/B");
    assert_eq!(d.words, "Move \"A\" before \"B\"");
    run(&mut s, &d);
    assert_eq!(names(&s), ["A", "B", "C"]);
    let undo = execute(&mut s, "case.undo", json!({})).unwrap().json;
    assert!(undo.to_string().contains("2 places earlier"), "{undo}");
    assert_eq!(names(&s), ["B", "C", "A"]);
    // not onto another kind, and one at a time
    assert!(refused(&s, &["stopping/A"], "reports/Drag force").contains("onto another stopping criterion"));
    assert!(refused(&s, &["stopping/A", "stopping/B"], "stopping/C").contains("one node at a time"));
    // a mesh keeps its place while a run goes
    let busy = State { busy: true, ..State::default() };
    execute(&mut s, "mesh.add", json!({"mesh": {"name": "Second", "type": "lattice", "cells": 64}})).unwrap();
    let a = s.case.meshes.get(0).unwrap().name.clone();
    assert_eq!(plan(&s.case, &paths(&["meshes/Second"]), &format!("meshes/{a}"), busy), Some(Err(LOCKED.to_string())));
    assert!(matches!(plan(&s.case, &paths(&["meshes/Second"]), &format!("meshes/{a}"), State::default()), Some(Ok(_))));
}

#[test]
fn a_surface_in_another_region_is_not_dropped_on_a_boundary() {
    let mut s = Session::default();
    let part = s.case.setup.parts.get(0).expect("the tunnel's part").clone();
    let surface = format!("{}/{}", part.name, part.surfaces[0]);
    let first = s.case.setup.regions.get(0).unwrap().name.clone();
    execute(&mut s, "region.add", json!({"name": "Second"})).unwrap();
    let second = s.case.setup.regions.by_name("Second").unwrap().boundaries.get(0).unwrap().name.clone();
    // the surface is in a boundary of the first region: it cannot go onto the second region's boundary
    let why = refused(&s, &[&format!("geometry/{surface}")], &format!("regions/Second/{second}"));
    assert!(why.contains("of the region") && why.contains(&first) && why.contains("one region"), "{why}");
    // the refusal changes nothing; inside its own region the drop still works
    assert!(matches!(plan(&s.case, &[format!("geometry/{surface}")], &format!("regions/{first}/Outlet"), State::default()), Some(Ok(_))));
}

#[test]
fn a_part_or_its_surface_dropped_on_a_boundary() {
    let mut s = Session::default();
    let part = s.case.setup.parts.get(0).expect("the tunnel's part").clone();
    let surface = format!("{}/{}", part.name, part.surfaces[0]);
    let holder = |s: &Session| s.case.setup.regions.get(0).unwrap().boundaries.iter().filter(|b| b.surfaces.contains(&surface)).map(|b| b.name.clone()).collect::<Vec<_>>();
    let was = holder(&s);
    assert_eq!(was.len(), 1, "{was:?}");
    let region = s.case.setup.regions.get(0).unwrap().name.clone();
    assert!(draggable(&s.case, &format!("geometry/{}", part.name)) && draggable(&s.case, &format!("geometry/{surface}")));
    // the surface moves from its boundary to the one it is dropped on, as one step
    let d = drop_ok(&s, &[&format!("geometry/{surface}")], &format!("regions/{region}/Outlet"));
    assert_eq!(d.command, "case.batch", "{d:?}");
    assert_eq!(d.words, format!("Put \"{surface}\" on the boundary \"Outlet\", taking it from \"{}\"", was[0]));
    run(&mut s, &d);
    assert_eq!(holder(&s), ["Outlet"]);
    execute(&mut s, "case.undo", json!({})).unwrap();
    assert_eq!(holder(&s), was);
    // the part: all of its surfaces
    let d = drop_ok(&s, &[&format!("geometry/{}", part.name)], &format!("regions/{region}/Outlet"));
    run(&mut s, &d);
    assert_eq!(holder(&s), ["Outlet"]);
    assert!(refused(&s, &[&format!("geometry/{surface}")], &format!("regions/{region}/Outlet")).contains("has \"") );
    // not onto anything else, nor while a run goes
    assert!(refused(&s, &[&format!("geometry/{surface}")], "reports/Drag force").contains("onto a boundary"));
    let busy = State { busy: true, ..State::default() };
    assert_eq!(plan(&s.case, &[format!("geometry/{surface}")], &format!("regions/{region}/Inlet"), busy), Some(Err(LOCKED.to_string())));
    assert!(refused(&s, &[&format!("geometry/{surface}"), "reports/Drag force"], &format!("regions/{region}/Inlet")).contains("one kind"));
}

#[test]
fn a_table_dropped_on_a_plot_draws_its_measurements_there() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-dragdrop-table-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let csv = dir.join("tank.csv");
    std::fs::write(&csv, "t [s],Drag (N),Lift (N)\n0,0,0\n1,2.5,0.1\n2,5,0.2\n").unwrap();
    let mut s = Session::default();
    execute(&mut s, "table.import", json!({"path": csv})).unwrap();
    execute(&mut s, "monitor.add", json!({"monitor": {"name": "Forces", "reports": ["Drag force"], "x_axis": "time", "residuals": false}})).unwrap();
    execute(&mut s, "monitor.add", json!({"monitor": {"name": "My residuals", "reports": [], "x_axis": "step", "residuals": true}})).unwrap();
    assert!(draggable(&s.case, "tables/tank"));
    // every column against the first, as one undo step
    let d = drop_ok(&s, &["tables/tank"], "plots/Forces");
    assert_eq!((d.command.as_str(), d.words.as_str()), ("case.batch", "Show the measurements of \"tank\" in the plot \"Forces\""));
    run(&mut s, &d);
    let drawn = |s: &Session| s.case.monitors.by_name("Forces").unwrap().tables.iter().map(|t| t.y.clone()).collect::<Vec<_>>();
    assert_eq!(drawn(&s), ["Drag", "Lift"]);
    assert!(refused(&s, &["tables/tank"], "plots/Forces").contains("already"));
    execute(&mut s, "case.undo", json!({})).unwrap();
    assert!(drawn(&s).is_empty(), "one undo takes both series back");
    // one column left to draw: that one command
    execute(&mut s, "monitor.table_series", json!({"name": "Forces", "table": "tank", "y": "Drag"})).unwrap();
    let d = drop_ok(&s, &["tables/tank"], "plots/Forces");
    assert_eq!(d.command, "monitor.table_series");
    assert_eq!(d.params["y"], "Lift");
    // not onto residuals or the Plots folder
    assert!(refused(&s, &["tables/tank"], "plots/My residuals").contains("plots the residuals"));
    assert!(refused(&s, &["tables/tank"], "plots").contains("onto a plot of reports"));
    assert!(refused(&s, &["tables/tank"], "reports/Drag force").contains("onto a plot"));
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn a_derived_part_dropped_on_a_scene_or_the_scenes_folder_is_shown_there() {
    let mut s = Session::default();
    execute(&mut s, "derived_part.add", json!({"part": {"name": "Plane 1", "shape": {"type": "plane", "origin": [0.0, 0.0, 0.0], "normal": [0.0, 0.0, 1.0]}}})).unwrap();
    execute(&mut s, "scene.add", json!({"scene": {"name": "F", "type": "field", "view": {"type": "iso"}, "displayers": []}})).unwrap();
    assert!(draggable(&s.case, "derived_parts/Plane 1"));
    // onto a field scene: a displayer of the part there
    let d = drop_ok(&s, &["derived_parts/Plane 1"], "scenes/F");
    assert_eq!(d.command, "scene.add_displayer");
    run(&mut s, &d);
    // onto the Scenes folder: a new scene
    let before = s.case.scenes.iter().count();
    let d = drop_ok(&s, &["derived_parts/Plane 1"], "scenes");
    assert_eq!(d.command, "scene.add");
    run(&mut s, &d);
    assert_eq!(s.case.scenes.iter().count(), before + 1);
}
