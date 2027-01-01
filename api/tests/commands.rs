//! Drives whole cases through the command layer, as an agent would.

use fluidcraft_api::{execute, registry, Session};
use serde_json::{json, Value};

fn tmp(name: &str) -> std::path::PathBuf {
    let d = std::env::temp_dir().join(format!("fluidcraft-api-{name}-{}", std::process::id()));
    std::fs::create_dir_all(&d).unwrap();
    d
}

fn ball(dir: &std::path::Path, r: f64) -> std::path::PathBuf {
    let p = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&p, &fluidcraft::stl::icosphere([0.0; 3], r, 2)).unwrap();
    p
}

fn run_to_end(s: &mut Session) -> Value {
    execute(s, "run.start", json!({})).unwrap();
    let st = execute(s, "run.status", json!({"wait_s": 120, "until_end": true})).unwrap().json;
    assert!(!["starting", "initialising", "running"].contains(&st["state"].as_str().unwrap()), "{st}");
    st
}

#[test]
fn every_command_has_an_object_schema() {
    let ids: Vec<_> = registry().iter().map(|c| c.id).collect();
    for id in ["case.set", "report.add", "stopping.add", "object.rename", "solver.set", "monitor.set_reports", "object.set", "run.status"] {
        assert!(ids.contains(&id), "{id} missing: {ids:?}");
    }
    for c in registry() {
        let s = c.input_schema();
        assert_eq!(s["type"], "object", "{}", c.id);
        assert!(s.pointer("/properties/command").is_none(), "{}", c.id);
        // every reference resolves inside the schema
        let text = s.to_string();
        for r in text.split("\"#/$defs/").skip(1) {
            let name = &r[..r.find('"').unwrap()];
            assert!(s["$defs"].get(name).is_some(), "{}: {name}", c.id);
        }
    }
}

#[test]
fn bad_input_is_refused() {
    let mut s = Session::default();
    assert_eq!(execute(&mut s, "case.set", json!({"spead": 3})).unwrap_err().code, "bad_params");
    assert_eq!(execute(&mut s, "case.set", json!({"cells": 2})).unwrap_err().code, "bad_params");
    assert_eq!(execute(&mut s, "run.strt", json!(null)).unwrap_err().code, "unknown_command");
    assert_eq!(execute(&mut s, "run.start", json!(null)).unwrap_err().code, "state");
    assert_eq!(execute(&mut s, "object.rename", json!({"kind": "report", "name": "nope", "new_name": "x"})).unwrap_err().code, "bad_params");
    assert_eq!(execute(&mut s, "object.delete", json!({"kind": "mesh", "name": "Lattice"})).unwrap_err().code, "bad_params");
}

#[test]
fn every_command_refuses_a_name_it_does_not_have() {
    let mut s = Session::default();
    for c in registry() {
        assert_eq!(c.input_schema()["additionalProperties"], false, "{}: its schema takes other names", c.id);
        let e = execute(&mut s, c.id, json!({"no_such_name": 1})).unwrap_err();
        assert!(e.code == "bad_params" && e.message.starts_with(&format!("{}: unknown field `no_such_name`", c.id)), "{}: {e}", c.id);
    }
    assert_eq!(s.case, Session::default().case);
    // a setting of another command, a misspelled one of an object, and one in a step of a batch:
    // nothing is changed, and the error says what is meant or what there is
    let before = s.case.clone();
    let e = execute(&mut s, "physics.set", json!({"name": "Fluid", "initial_turbulence": 0.1})).unwrap_err().message;
    assert!(e.starts_with("physics.set: unknown field `initial_turbulence`, expected one of ") && e.contains("`turbulence`"), "{e}");
    let mesh = json!({"name": "M", "type": "polyhedral", "source": "automated", "base_size": 0.1, "controls": {"no_prism_layer": true}});
    let e = execute(&mut s, "mesh.add", json!({"mesh": mesh})).unwrap_err().message;
    assert!(e.starts_with("mesh.add: unknown field `no_prism_layer` in `mesh.controls` (did you mean `no_prism_layers`?)"), "{e}");
    let steps = json!([{"command": "case.set", "params": {"speed": 7.0}}, {"command": "mesh.add", "params": {"mesh": {"name": "M", "type": "lattice", "cels": 20}}}]);
    let e = execute(&mut s, "case.batch", json!({"commands": steps})).unwrap_err().message;
    assert!(e.starts_with("step 2 of 2 (mesh.add) failed, so nothing changed: mesh.add: unknown field `cels` in `mesh` (did you mean `cells`?)"), "{e}");
    assert_eq!(s.case, before);
    // an edit sent whole, as Studio sends it, has its command's name in it
    let edit = fluidcraft::case::Edit::AddReport { report: serde_json::from_value(json!({"name": "Lift", "type": "force", "direction": [0.0, 0.0, 1.0]})).unwrap() };
    let whole = serde_json::to_value(&edit).unwrap();
    assert_eq!(whole["command"], "report.add");
    execute(&mut s, edit.id(), whole).unwrap();
    assert!(s.case.reports.by_name("Lift").is_some());
    let e = execute(&mut s, "report.add", json!({"command": "mesh.add", "report": {"name": "Drag", "type": "force"}})).unwrap_err().message;
    assert!(e.starts_with("report.add: unknown field `command`"), "{e}");
}

#[test]
fn tree_edits_match_the_case() {
    let mut s = Session::default();
    let r = execute(&mut s, "report.add", json!({"report": {"name": "Lift coefficient", "type": "force_coefficient", "direction": [0, 0, 1]}})).unwrap().json;
    assert_eq!(r["touched"]["name"], "Lift coefficient");
    execute(&mut s, "object.rename", json!({"kind": "report", "name": "Drag coefficient", "new_name": "Cd"})).unwrap();
    // the monitor follows the rename
    let m = execute(&mut s, "object.get", json!({"kind": "monitor", "name": "Drag coefficient monitor"})).unwrap().json;
    assert_eq!(m["object"]["reports"], json!(["Cd"]));
    execute(&mut s, "object.set", json!({"kind": "mesh", "name": "Lattice", "object": {"type": "lattice", "cells": 20}})).unwrap();
    assert_eq!(s.case.lattice_cells(), Some(20));
    assert_eq!(execute(&mut s, "object.set", json!({"kind": "mesh", "name": "Lattice", "object": {"name": "X", "type": "lattice", "cells": 20}})).unwrap_err().code, "bad_params");
    execute(&mut s, "case.set", json!({"cells": 24, "collision": "cumulant", "device": "cpu"})).unwrap();
    assert_eq!(s.case.lattice_cells(), Some(24));
    assert_eq!(s.case.tunnel_opts().collision, fluidcraft::solver::Collision::Cumulant);
    assert!(!s.case.gpu());
    // switching to FV adds the automated mesh and uses it
    execute(&mut s, "solver.set", json!({"method": {"method": "fv_rans"}})).unwrap();
    let c = execute(&mut s, "case.get", json!({})).unwrap().json;
    assert_eq!(c["solver"]["mesh"], "Automated mesh", "{c}");
    assert!(c["meshes"].as_array().unwrap().iter().any(|m| m["source"] == "automated"), "{c}");
}

#[test]
fn sphere_case_end_to_end() {
    let dir = tmp("sphere");
    let stl = ball(&dir, 25.0); // a 50 mm sphere written in millimetres
    let mut s = Session::default();

    let r = execute(&mut s, "geometry.import", json!({"path": stl})).unwrap().json;
    assert_eq!(r["tunnel"]["unit"], "mm", "{r}");
    let r = execute(&mut s, "case.set", json!({"speed": 2.0, "cells": 8, "flow_throughs": 0.1, "device": "cpu"})).unwrap().json;
    assert!(r["derived"]["cells"].as_u64().unwrap() > 1000, "{r}");
    execute(&mut s, "report.add", json!({"report": {"name": "Fz", "type": "force", "direction": [0, 0, 1]}})).unwrap();

    let case = dir.join("a.fluidcraft.toml");
    execute(&mut s, "case.save", json!({"path": case})).unwrap();
    let mut s = Session::default();
    execute(&mut s, "case.open", json!({"path": case})).unwrap();
    let c = execute(&mut s, "case.get", json!({})).unwrap().json;
    assert_eq!(c["tunnel"]["speed_m_s"], 2.0);
    assert!(c["reports"].as_array().unwrap().iter().any(|r| r["name"] == "Fz"));

    let st = run_to_end(&mut s);
    assert_eq!(st["state"], "finished", "{st}");
    assert_eq!(st["reason"], "Flow-throughs", "{st}");
    assert!(st["device"].as_str().unwrap().starts_with("CPU"));

    let rep = execute(&mut s, "report.get", json!({})).unwrap().json;
    assert!(rep["reports"]["Drag coefficient"]["latest"].as_f64().unwrap().is_finite(), "{rep}");
    assert!(rep["reports"]["Fz"]["mean_last_quarter"].as_f64().is_some(), "{rep}");
    let h = execute(&mut s, "report.history", json!({"max_points": 5})).unwrap().json;
    assert!(h["rows"].as_array().unwrap().len() <= 6);
    assert!(h["columns"].as_array().unwrap().iter().any(|c| c == "Fz [N]"), "headed with its unit: {h}");

    let pic = execute(&mut s, "scene.render", json!({"plane": "xz", "scale": 2})).unwrap();
    assert_eq!(&pic.images[0].bytes[1..4], b"PNG");

    let out = dir.join("results");
    execute(&mut s, "export.results", json!({"path": out})).unwrap();
    for f in ["forces.csv", "speed_xy.png", "speed_xz.png", "flow.vtk"] {
        assert!(out.join(f).exists(), "{f}");
    }
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn stopping_criteria_and_stop() {
    let dir = tmp("stop");
    let stl = ball(&dir, 0.5);
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    execute(&mut s, "case.set", json!({"cells": 10, "flow_throughs": 50.0, "device": "cpu"})).unwrap();
    execute(&mut s, "stopping.add", json!({"criterion": {"name": "One second", "type": "wall_time", "seconds": 1.0}})).unwrap();
    let st = run_to_end(&mut s);
    assert_eq!(st["reason"], "One second", "{st}");

    execute(&mut s, "stopping.enable", json!({"name": "One second", "enabled": false})).unwrap();
    execute(&mut s, "run.start", json!({})).unwrap();
    execute(&mut s, "run.status", json!({"wait_s": 5.0})).unwrap();
    let r = execute(&mut s, "run.stop", json!({})).unwrap().json;
    assert_eq!(r["state"], "stopped", "{r}");
    // the stopped run's field is still there
    assert_eq!(execute(&mut s, "scene.render", json!({"plane": "xy"})).unwrap().images.len(), 1);

    // criteria added while running take effect in that run
    execute(&mut s, "run.start", json!({})).unwrap();
    execute(&mut s, "run.status", json!({"wait_s": 5.0})).unwrap();
    execute(&mut s, "stopping.add", json!({"criterion": {"name": "Now", "type": "steps", "steps": 1}})).unwrap();
    let st = execute(&mut s, "run.status", json!({"wait_s": 60, "until_end": true})).unwrap().json;
    assert_eq!(st["reason"], "Now", "{st}");
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn precursor_initialisation() {
    let dir = tmp("pre");
    let stl = ball(&dir, 0.5);
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    execute(&mut s, "case.set", json!({"cells": 8, "flow_throughs": 0.05, "device": "cpu", "init": {"mode": "precursor", "precursor": {"coarsen": 1, "flow_throughs": 0.05}}})).unwrap();
    let st = run_to_end(&mut s);
    assert_eq!(st["state"], "finished", "{st}");
    assert!(st["summary"].as_str().unwrap().len() > 10);
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn preflight_and_levels() {
    let d = tmp("preflight");
    let mut s = Session::default();
    let r = execute(&mut s, "run.preflight", json!({})).unwrap().json;
    assert_eq!(r["can_run"], false);
    assert!(r["next_step"].as_str().unwrap().contains("geometry.import"));
    execute(&mut s, "geometry.import", json!({"path": ball(&d, 0.5)})).unwrap();
    execute(&mut s, "case.set", json!({"gpu": false})).ok();
    let r = execute(&mut s, "case.level", json!({"level": "draft"})).unwrap().json;
    assert!(r["changed"].as_str().unwrap().starts_with("Draft"), "{r}");
    let r = execute(&mut s, "run.preflight", json!({})).unwrap().json;
    assert_eq!(r["estimate"]["level"], "draft", "{r}");
    assert_eq!(r["estimate"]["cells_across"], 16);
    assert!(r["time"].as_str().unwrap().starts_with("about"), "{r}");
    let levels = r["levels"].as_array().unwrap();
    assert_eq!(levels.len(), 3);
    let secs: Vec<f64> = levels.iter().map(|l| l["seconds"].as_f64().unwrap()).collect();
    assert!(secs[0] < secs[1] && secs[1] < secs[2], "{secs:?}");
    // the level change is undoable like any other command
    execute(&mut s, "case.level", json!({"level": "final"})).unwrap();
    execute(&mut s, "case.undo", json!({})).unwrap();
    assert_eq!(s.case.lattice_cells(), Some(16));
    assert!(execute(&mut s, "case.level", json!({"level": "best"})).is_err());
}

#[test]
fn field_scenes_and_field_functions_through_commands() {
    let mut s = Session::default();
    let r = execute(&mut s, "field_function.add", json!({"function": {"name": "Speed", "expression": "mag($Velocity)", "unit": "m/s"}})).unwrap().json;
    assert_eq!(r["touched"]["kind"], "field_function", "{r}");
    let scene = json!({"name": "Flow", "type": "field", "displayers": [
        {"name": "Mid plane", "shape": {"type": "section", "origin": [0.0, 0.0, 0.0], "normal": [0.0, 0.0, 1.0]},
         "color": {"type": "field", "field": {"name": "Speed"}}},
        {"name": "Vortices", "shape": {"type": "isosurface", "field": {"name": "Q-criterion"}, "value": 1000.0}}
    ]});
    let r = execute(&mut s, "scene.add", json!({"scene": scene})).unwrap().json;
    assert_eq!(r["touched"]["name"], "Flow", "{r}");
    let got = execute(&mut s, "object.get", json!({"kind": "scene", "name": "Flow"})).unwrap().json;
    assert_eq!(got["object"]["type"], "field", "{got}");
    assert_eq!(got["object"]["displayers"][1]["shape"]["field"]["name"], "Q-criterion", "{got}");
    // change one displayer through object.set (what Studio's scene editor does), then undo it
    let mut o = got["object"].clone();
    o["displayers"][0]["opacity"] = json!(0.5);
    execute(&mut s, "object.set", json!({"kind": "scene", "name": "Flow", "object": o})).unwrap();
    let got = execute(&mut s, "object.get", json!({"kind": "scene", "name": "Flow"})).unwrap().json;
    assert_eq!(got["object"]["displayers"][0]["opacity"], 0.5, "{got}");
    // renaming the function follows it into the scene
    execute(&mut s, "object.rename", json!({"kind": "field_function", "name": "Speed", "new_name": "Flow speed"})).unwrap();
    let got = execute(&mut s, "object.get", json!({"kind": "scene", "name": "Flow"})).unwrap().json;
    assert_eq!(got["object"]["displayers"][0]["color"]["field"]["name"], "Flow speed", "{got}");
    let f = execute(&mut s, "object.get", json!({"kind": "field_function", "name": "Flow speed"})).unwrap().json;
    assert_eq!(f["object"]["unit"], "m/s", "{f}");
}

#[test]
fn precision_is_an_explained_auto_value() {
    let mut s = Session::default();
    // lattice Boltzmann: single precision automatically
    let r = execute(&mut s, "value.explain", json!({"node": "solvers/solver", "field": "precision"})).unwrap().json;
    assert_eq!((r["value"].as_str(), r["auto"].as_bool()), (Some("single"), Some(true)), "{r}");
    assert!(r["explain"].as_str().unwrap().contains("automatic"), "{r}");
    let listed = execute(&mut s, "value.list", json!({})).unwrap().json;
    assert!(listed["values"].as_array().unwrap().iter().any(|v| v["field"] == "precision"), "{listed}");
    // pick double: locked; a GPU without 64-bit floats cannot run it, so the case warns and
    // offers the CPU
    let r = execute(&mut s, "value.set", json!({"node": "solvers/solver", "field": "precision", "value": "Double"})).unwrap().json;
    assert_eq!((r["value"].as_str(), r["locked"].as_bool()), (Some("double"), Some(true)), "{r}");
    assert_eq!(s.case.solver.precision(), fluidcraft::case::Precision::Double);
    assert!(s.case.gpu());
    if fluidcraft::preflight::runs_in_f64() {
        // this GPU runs double, or there is only the CPU: no warning, the run uses it
        assert!(s.case.issues().iter().all(|i| i.rule != "solver.precision_unavailable"));
        assert_eq!(s.case.tunnel_opts().precision, fluidcraft::case::Precision::Double);
        execute(&mut s, "value.reset", json!({"node": "solvers/solver", "field": "precision"})).unwrap();
        assert_eq!(s.case.solver.precision(), fluidcraft::case::Precision::Single);
        return;
    }
    let warned = s.case.issues().into_iter().find(|i| i.rule == "solver.precision_unavailable");
    let fix = warned.and_then(|i| i.fix).expect("a warning with a fix while double is not available on the GPU");
    execute(&mut s, &fix.command, fix.params).unwrap();
    assert!(!s.case.gpu(), "the fix runs on the CPU");
    assert_eq!(s.case.solver.precision(), fluidcraft::case::Precision::Double);
    assert_eq!(s.case.tunnel_opts().precision, fluidcraft::case::Precision::Double);
    assert!(s.case.issues().iter().all(|i| i.rule != "solver.precision_unavailable"));
    // undo brings the GPU back, and with it the warning
    execute(&mut s, "case.undo", json!({})).unwrap();
    assert!(s.case.gpu());
    assert_eq!(s.case.tunnel_opts().precision, fluidcraft::case::Precision::Single);
    // reset: automatic single again
    execute(&mut s, "value.reset", json!({"node": "solvers/solver", "field": "precision"})).unwrap();
    assert_eq!(s.case.solver.precision(), fluidcraft::case::Precision::Single);
    assert!(s.case.issues().iter().all(|i| i.rule != "solver.precision_unavailable"));
    assert!(execute(&mut s, "value.set", json!({"node": "solvers/solver", "field": "precision", "value": "quad"})).is_err());
}

/// A session whose finite-volume solver runs on a block mesh of `n`³ cells.
fn fv_block_session(n: usize) -> Session {
    use fluidcraft::case::{MeshKind, MeshSpec, PolySource, RansModel, SolverMethod, TimeScheme};
    let mut s = Session::default();
    s.case.meshes.add(MeshSpec::new("Block", MeshKind::Polyhedral { source: PolySource::Block { cells: [n, n, n] } }));
    s.case.solver.mesh = "Block".into();
    s.case.solver.method = SolverMethod::FvRans { time: TimeScheme::Steady, turbulence: RansModel::KOmegaSst };
    s
}

#[test]
fn pressure_solver_is_an_explained_auto_value() {
    // the lattice Boltzmann solver has none
    let mut s = Session::default();
    assert!(execute(&mut s, "value.explain", json!({"node": "solvers/solver", "field": "linear_solver"})).is_err());
    let listed = execute(&mut s, "value.list", json!({})).unwrap().json;
    assert!(listed["values"].as_array().unwrap().iter().all(|v| v["field"] != "linear_solver"), "{listed}");
    // a mesh of a million cells: AMG, because of the count
    let mut s = fv_block_session(100);
    let r = execute(&mut s, "value.explain", json!({"node": "solvers/solver", "field": "linear_solver"})).unwrap().json;
    assert_eq!((r["value"].as_str(), r["resolved"].as_str(), r["auto"].as_bool()), (Some("auto"), Some("amg"), Some(true)), "{r}");
    let why = r["explain"].as_str().unwrap();
    assert!(why.contains("AMG because the mesh has 1000000 cells") && why.contains("4000"), "{why}");
    assert_eq!(r["source"]["kind"], "auto");
    let listed = execute(&mut s, "value.list", json!({})).unwrap().json;
    assert!(listed["values"].as_array().unwrap().iter().any(|v| v["field"] == "linear_solver"), "{listed}");
    // a small mesh: DIC
    let mut small = fv_block_session(15);
    let r = execute(&mut small, "value.explain", json!({"node": "solvers/solver", "field": "linear_solver"})).unwrap().json;
    assert_eq!(r["resolved"], "dic", "{r}");
    assert!(r["explain"].as_str().unwrap().contains("DIC because the mesh has 3375 cells"), "{r}");
    // pick DIC: locked, in the case, and a run applies it with the multigrid's settings
    let r = execute(&mut s, "value.set", json!({"node": "solvers/solver", "field": "linear_solver", "value": "DIC"})).unwrap().json;
    assert_eq!((r["value"].as_str(), r["locked"].as_bool(), r["auto"].as_bool()), (Some("dic"), Some(true), Some(false)), "{r}");
    assert!(r["explain"].as_str().unwrap().contains("set by you") && r["explain"].as_str().unwrap().contains("Automatic would use AMG"), "{r}");
    assert_eq!(s.case.solver.linear_solver, fluidcraft::linear_solver::LinearSolver::Dic);
    execute(&mut s, "value.set", json!({"node": "solvers/solver", "field": "amg_cycle", "value": "V"})).unwrap();
    execute(&mut s, "value.set", json!({"node": "solvers/solver", "field": "amg_pre_sweeps", "value": 2})).unwrap();
    execute(&mut s, "value.set", json!({"node": "solvers/solver", "field": "amg_post_sweeps", "value": "3"})).unwrap();
    execute(&mut s, "value.set", json!({"node": "solvers/solver", "field": "amg_min_cells", "value": 500000})).unwrap();
    let o = s.case.solver.amg;
    assert_eq!((o.cycle, o.pre_sweeps, o.post_sweeps, o.auto_min_cells), (fluidcraft::linear_solver::AmgCycle::V, 2, 3, 500_000));
    let r = execute(&mut s, "value.explain", json!({"node": "solvers/solver", "field": "amg_pre_sweeps"})).unwrap().json;
    assert_eq!((r["value"].as_u64(), r["locked"].as_bool()), (Some(2), Some(true)), "{r}");
    assert!(r["explain"].as_str().unwrap().contains("does not use it"), "the solver is DIC: {r}");
    fluidcraft_api::fv::apply_pressure_solver(&s.case);
    assert_eq!(fluidcraft_fv::solve::sym_solver(), fluidcraft_fv::solve::SymSolver::Dic);
    let a = fluidcraft_fv::solve::amg_settings();
    assert_eq!((a.cycle, a.pre_sweeps, a.post_sweeps, a.auto_min_cells), (fluidcraft_fv::solve::Cycle::V, 2, 3, 500_000));
    // refused values
    for (f, v) in [("linear_solver", json!("gauss")), ("amg_cycle", json!("Z")), ("amg_pre_sweeps", json!(0)), ("amg_post_sweeps", json!(1.5)), ("amg_min_cells", json!("many"))] {
        assert!(execute(&mut s, "value.set", json!({"node": "solvers/solver", "field": f, "value": v})).is_err(), "{f}");
    }
    // reset hands everything back
    for f in ["linear_solver", "amg_cycle", "amg_pre_sweeps", "amg_post_sweeps", "amg_min_cells"] {
        execute(&mut s, "value.reset", json!({"node": "solvers/solver", "field": f})).unwrap();
    }
    assert_eq!(s.case.solver.linear_solver, fluidcraft::linear_solver::LinearSolver::Auto);
    assert!(s.case.solver.amg.is_default());
    fluidcraft_api::fv::apply_pressure_solver(&s.case);
    assert_eq!(fluidcraft_fv::solve::sym_solver(), fluidcraft_fv::solve::SymSolver::Auto);
    assert_eq!(fluidcraft_fv::solve::amg_settings().auto_min_cells, 4_000);
}

#[test]
fn collision_model_is_an_explained_auto_value() {
    let d = tmp("collision");
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": ball(&d, 0.5)})).unwrap();
    // 1 m ball at 10 m/s in air: Re ≈ 6.7e5, so the cumulant model
    let r = execute(&mut s, "value.explain", json!({"node": "solvers/solver", "field": "collision"})).unwrap().json;
    assert_eq!(r["value"], "cumulant", "{r}");
    assert_eq!(r["auto"], true);
    assert!(r["explain"].as_str().unwrap().contains("Reynolds number"), "{r}");
    let listed = execute(&mut s, "value.list", json!({})).unwrap().json;
    assert!(listed["values"].as_array().unwrap().iter().any(|v| v["node"] == "solvers/solver"), "{listed}");
    // pick TRT: locked, and the run uses it
    let r = execute(&mut s, "value.set", json!({"node": "solvers/solver", "field": "collision", "value": "TRT"})).unwrap().json;
    assert_eq!((r["value"].as_str(), r["locked"].as_bool()), (Some("trt"), Some(true)), "{r}");
    assert_eq!(s.case.tunnel_opts().collision, fluidcraft::solver::Collision::Trt);
    execute(&mut s, "case.set", json!({"speed": 12.0})).unwrap();
    assert_eq!(s.case.tunnel_opts().collision, fluidcraft::solver::Collision::Trt, "a picked model does not follow the speed");
    // hand it back
    let r = execute(&mut s, "value.reset", json!({"node": "solvers/solver", "field": "collision"})).unwrap().json;
    assert_eq!(r["value"], "cumulant", "{r}");
    assert_eq!(r["auto"], true);
    // picking it through case.set locks it too
    execute(&mut s, "case.set", json!({"collision": "trt"})).unwrap();
    let r = execute(&mut s, "value.explain", json!({"node": "solvers/solver", "field": "collision"})).unwrap().json;
    assert_eq!(r["locked"], true, "{r}");
    assert!(execute(&mut s, "value.set", json!({"node": "solvers/solver", "field": "collision", "value": "bgk"})).is_err());
}

#[test]
fn the_turbulence_model_follows_the_flow_regime() {
    use fluidcraft::case::{RansModel, SolverMethod};
    use fluidcraft_case::setup::Turbulence;
    let d = tmp("regime");
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": ball(&d, 0.5)})).unwrap();
    let model = |s: &Session| s.case.setup.physics.get(0).unwrap().turbulence;
    let explain = |s: &mut Session| execute(s, "value.explain", json!({"node": "physics/Fluid", "field": "turbulence_choice"})).unwrap().json;
    // switching to the finite-volume solver leaves the model to FluidCraft: a 1 m ball at
    // 10 m/s in air (Re 6.8e5, 1 % inflow turbulence) has laminar boundary layers to about its
    // equator, so the transition model
    let r = execute(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady"}})).unwrap().json;
    assert_eq!(model(&s), Turbulence::KOmegaSstGamma);
    // the reply names the model the run gets
    assert_eq!(r["touched"]["name"].as_str(), Some(s.case.solver.method.describe().as_str()), "{r}");
    assert!(matches!(s.case.solver.method, SolverMethod::FvRans { turbulence: RansModel::KOmegaSstGamma, .. }), "{:?}", s.case.solver.method);
    let r = explain(&mut s);
    assert_eq!((r["auto"].as_bool(), r["locked"].as_bool()), (Some(true), Some(false)), "{r}");
    let why = r["explain"].as_str().unwrap();
    assert!(why.contains("transitional flow") && why.contains("Reynolds number (body length) = 6.8e5"), "{why}");
    // fast: fully turbulent (Re 2e7); slow: laminar (Re 670)
    execute(&mut s, "case.set", json!({"speed": 300.0})).unwrap();
    assert_eq!(model(&s), Turbulence::KOmegaSst);
    execute(&mut s, "case.set", json!({"speed": 0.01})).unwrap();
    assert_eq!(model(&s), Turbulence::Laminar);
    // a model you pick is locked: it does not follow the speed
    execute(&mut s, "physics.set", json!({"name": "Fluid", "turbulence": "k_omega_sst"})).unwrap();
    execute(&mut s, "case.set", json!({"speed": 10.0})).unwrap();
    assert_eq!(model(&s), Turbulence::KOmegaSst);
    assert_eq!(explain(&mut s)["locked"], true);
    // handing it back lets FluidCraft choose again
    execute(&mut s, "value.reset", json!({"node": "physics/Fluid", "field": "turbulence_choice"})).unwrap();
    assert_eq!(model(&s), Turbulence::KOmegaSstGamma);
    // and picking through the value locks it as well
    execute(&mut s, "value.set", json!({"node": "physics/Fluid", "field": "turbulence_choice", "value": "realizable_k_epsilon"})).unwrap();
    assert_eq!(model(&s), Turbulence::RealizableKEpsilon);
    assert!(matches!(s.case.solver.method, SolverMethod::FvRans { turbulence: RansModel::RealizableKEpsilon, .. }));
    // the transition model resolves the laminar layer: no wall functions with it
    execute(&mut s, "physics.set", json!({"name": "Fluid", "turbulence": "k_omega_sst_gamma", "wall_treatment": "wall_functions"})).unwrap();
    assert_eq!(s.case.setup.physics.get(0).unwrap().wall_treatment, fluidcraft_case::setup::WallTreatment::AllYPlus);
}

/// A turbulence model that `solver.set` names is the one the run gets, whatever the flow, also in a new case that comes
/// from the lattice solver. It got the transition model, and the reply said k-ω SST. A model the command leaves out is
/// the one the case has.
#[test]
fn a_turbulence_model_the_solver_command_names_is_the_one_the_run_gets() {
    use fluidcraft_case::setup::Turbulence;
    let d = tmp("named-model");
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": ball(&d, 0.5)})).unwrap();
    let model = |s: &Session| s.case.setup.physics.get(0).unwrap().turbulence;
    let set = |s: &mut Session, method: Value| execute(s, "solver.set", json!({ "method": method })).unwrap().json["touched"]["name"].as_str().unwrap().to_string();
    let name = set(&mut s, json!({"method": "fv_rans", "turbulence": "k_omega_sst"}));
    assert_eq!((model(&s), name.as_str()), (Turbulence::KOmegaSst, "Finite volume RANS, steady, k-ω SST"));
    let r = execute(&mut s, "value.explain", json!({"node": "physics/Fluid", "field": "turbulence_choice"})).unwrap().json;
    assert_eq!(r["locked"], true, "{r}");
    execute(&mut s, "case.set", json!({"speed": 0.01})).unwrap();
    assert_eq!(model(&s), Turbulence::KOmegaSst);
    // in time, without a word on the model: it stays, and so does one that FluidCraft picks
    set(&mut s, json!({"method": "fv_rans", "turbulence": "spalart_allmaras"}));
    let name = set(&mut s, json!({"method": "fv_rans", "time": "transient"}));
    assert_eq!((model(&s), name.contains("transient")), (Turbulence::SpalartAllmaras, true), "{name}");
    execute(&mut s, "value.reset", json!({"node": "physics/Fluid", "field": "turbulence_choice"})).unwrap();
    assert_eq!(model(&s), Turbulence::Laminar);
    set(&mut s, json!({"method": "fv_rans", "time": "steady"}));
    execute(&mut s, "case.set", json!({"speed": 300.0})).unwrap();
    assert_eq!(model(&s), Turbulence::KOmegaSst);
}

/// A length scale you set gives the inflow's turbulence, also after a new speed made the
/// template's objects again: the run's ω comes from it, and the viscosity ratio it implies
/// follows the new speed.
#[test]
fn a_length_scale_you_set_gives_the_inflow_after_a_new_speed() {
    use fluidcraft_case::setup::{TurbulenceSpec, C_MU};
    let d = tmp("length-scale");
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": ball(&d, 0.5)})).unwrap();
    let node = "regions/Tunnel/Inlet/turbulence";
    execute(&mut s, "value.set", json!({"node": node, "field": "length_scale", "value": "0.01 m"})).unwrap();
    execute(&mut s, "case.set", json!({"speed": 3.0})).unwrap();
    let t = s.case.setup.regions.get(0).unwrap().boundaries.by_name("Inlet").unwrap().turbulence.clone().unwrap();
    assert_eq!(t.specification, TurbulenceSpec::LengthScale, "{t:?}");
    let l = execute(&mut s, "value.explain", json!({"node": node, "field": "length_scale"})).unwrap().json;
    assert_eq!((l["value"].as_f64(), l["locked"].as_bool()), (Some(0.01), Some(true)), "{l}");
    let nu = s.case.setup.region_nu(s.case.setup.regions.get(0).unwrap()).unwrap();
    let (k, w) = t.k_omega(3.0, nu);
    assert!((w - k.sqrt() / (C_MU.powf(0.25) * 0.01)).abs() <= 1e-9 * w, "ω {w}");
    let r = execute(&mut s, "value.explain", json!({"node": node, "field": "viscosity_ratio"})).unwrap().json;
    let ratio = r["value"].as_f64().unwrap();
    assert!(r["locked"] == false && (ratio - C_MU.powf(0.25) * k.sqrt() * 0.01 / nu).abs() <= 1e-5 * ratio, "{r}");
    assert!(r["source"].to_string().contains("3 m/s"), "{r}");
}

/// `case.set {device}` says where the case runs, and the case keeps its solver: a finite-volume case
/// got the lattice Boltzmann solver with it, without a word.
#[test]
fn a_device_leaves_the_solver_alone() {
    let d = tmp("device-and-solver");
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": ball(&d, 0.5)})).unwrap();
    // the solver after `set`, and where it runs
    let mut after = |command: &str, set: Value| {
        let solver = execute(&mut s, command, set).unwrap().json["solver"]["method"].clone();
        let device = execute(&mut s, "value.explain", json!({"node": "solvers/solver", "field": "device"})).unwrap().json["value"].clone();
        (solver, device)
    };
    assert_eq!(after("case.set", json!({"device": "cpu"})), (json!("lbm"), json!("cpu")));
    after("solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "k_omega_sst"}}));
    for to in ["cpu", "gpu"] {
        assert_eq!(after("case.set", json!({"device": to, "speed": 3.0})), (json!("fv_rans"), json!(to)));
    }
    // the collision model is the lattice's, and brings its solver
    assert_eq!(after("case.set", json!({"collision": "cumulant", "device": "cpu"})), (json!("lbm"), json!("cpu")));
}

/// `case.set` answers with the setup as the new settings make it, and names what did not
/// follow them. The tunnel's speed is its inlet's: an inlet you changed otherwise (its
/// direction) takes the new speed, keeps your change, and is named.
#[test]
fn case_set_shows_the_new_setup_and_what_did_not_follow() {
    let d = tmp("setup-conflicts");
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": ball(&d, 0.5)})).unwrap();
    let inlet = |r: &Value| r["setup"]["regions"][0]["boundaries"].as_array().unwrap().iter().find(|b| b["name"] == "Inlet").unwrap().clone();
    let r = execute(&mut s, "case.set", json!({"speed": 3.0})).unwrap().json;
    assert_eq!(inlet(&r)["speed"], 3.0, "{r}");
    assert!(r.get("setup_conflicts").is_none(), "{r}");
    // an inlet touched but not changed is the template's
    let surfaces = inlet(&r)["surfaces"].clone();
    execute(&mut s, "boundary.set", json!({"region": "Tunnel", "name": "Inlet", "surfaces": surfaces})).unwrap();
    let r = execute(&mut s, "case.set", json!({"speed": 4.0})).unwrap().json;
    assert_eq!(inlet(&r)["speed"], 4.0, "{r}");
    assert!(r.get("setup_conflicts").is_none(), "{r}");
    // an inlet blowing at an angle keeps its angle and takes the speed
    execute(&mut s, "boundary.set", json!({"region": "Tunnel", "name": "Inlet", "kind": {"type": "inlet", "speed": 4.0, "direction": [1.0, 0.25, 0.0]}})).unwrap();
    let r = execute(&mut s, "case.set", json!({"speed": 5.0})).unwrap().json;
    assert_eq!(inlet(&r)["speed"], 5.0, "the inlet's speed is the tunnel's: {r}");
    assert_eq!(inlet(&r)["direction"], json!([1.0, 0.25, 0.0]), "{r}");
    let c = r["setup_conflicts"].as_array().unwrap();
    assert!(c.len() == 1 && c[0].as_str().unwrap().contains("boundary \"Inlet\" was changed by you"), "{r}");
    // also with a solver change in the same call, which brings the setup in step itself
    let r = execute(&mut s, "case.set", json!({"speed": 7.0, "device": "cpu"})).unwrap().json;
    assert_eq!(inlet(&r)["speed"], 7.0, "{r}");
    let c = r["setup_conflicts"].as_array().unwrap();
    assert!(c.iter().any(|m| m.as_str().unwrap().contains("boundary \"Inlet\" was changed by you")), "{r}");
}
