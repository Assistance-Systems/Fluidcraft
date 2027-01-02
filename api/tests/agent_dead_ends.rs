// SPDX-License-Identifier: AGPL-3.0-or-later
//! Dead ends an agent met driving the command layer, and the ways out they now give: a
//! finite-volume case has no lattice numbers, a folder or file that cannot be written is named
//! by its absolute path with the command that changes it, `run.more` with steps runs them when
//! a stopping criterion is met, the schema of `cells` says what the command accepts, and setting
//! the fluid a case has changes nothing.

use fluidcraft_api::{execute, Session};
use serde_json::{json, Value};
use std::path::{Path, PathBuf};

fn tmp(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("fluidcraft-dead-ends-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

/// A 1 m ball as an STL in metres, imported; a small lattice case, results in `dir/out`.
fn ball(dir: &Path) -> Session {
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 2)).unwrap();
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    execute(&mut s, "case.set", json!({"speed": 1.0, "cells": 8, "flow_throughs": 0.1, "device": "cpu", "out": dir.join("out")})).unwrap();
    s
}

/// The ball as a laminar steady finite-volume case on an 8 × 4 × 4 block mesh that stops at
/// `steps` iterations alone.
fn steady_ball(dir: &Path, steps: usize) -> Session {
    let mut s = ball(dir);
    execute(&mut s, "mesh.add", json!({"mesh": {"name": "Block", "type": "polyhedral", "source": "block", "cells": [8, 4, 4]}})).unwrap();
    execute(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "laminar"}})).unwrap();
    execute(&mut s, "solver.use_mesh", json!({"mesh": "Block"})).unwrap();
    execute(&mut s, "physics.set", json!({"name": "Fluid", "time": "steady", "turbulence": "laminar"})).unwrap();
    execute(&mut s, "boundary.set", json!({"region": "Tunnel", "name": "Tunnel sides", "kind": {"type": "wall", "slip": false}})).unwrap();
    execute(&mut s, "object.delete", json!({"kind": "stop", "name": "Residual limit"})).unwrap();
    execute(&mut s, "object.set", json!({"kind": "stop", "name": "Maximum steps", "object": {"name": "Maximum steps", "type": "steps", "steps": steps}})).unwrap();
    s
}

fn until_end(s: &mut Session) -> Value {
    let st = execute(s, "run.status", json!({"wait_s": 120, "until_end": true})).unwrap().json;
    assert!(st["state"] == "finished" || st["state"] == "stopped", "{st}");
    st
}

/// A finite-volume case makes its mesh around the part when it runs: no lattice grid, cells,
/// memory, LES switch or time step is given for it, while the Reynolds and Mach numbers stay.
#[test]
fn a_finite_volume_case_has_no_lattice_numbers() {
    let dir = tmp("derived");
    let mut s = ball(&dir);
    let lattice = ["grid", "cells", "cell_size_m", "levels", "cell_updates_per_step", "memory_gb", "les", "wall_law", "les_note", "flow_through_time_s", "time_step_s"];
    let d = execute(&mut s, "case.get", json!({})).unwrap().json["derived"].clone();
    for k in lattice {
        assert!(!d[k].is_null(), "{k} of a lattice case: {d}");
    }
    assert!(d["reynolds"].as_f64().unwrap() > 0.0 && d["mach"].as_f64().is_some(), "{d}");

    execute(&mut s, "mesh.add", json!({"mesh": {"name": "Block", "type": "polyhedral", "source": "block", "cells": [8, 4, 4]}})).unwrap();
    execute(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "laminar"}})).unwrap();
    execute(&mut s, "solver.use_mesh", json!({"mesh": "Block"})).unwrap();
    let d = execute(&mut s, "case.get", json!({})).unwrap().json["derived"].clone();
    for k in lattice {
        assert!(d.get(k).is_none(), "{k} is a lattice number, and this case has none: {d}");
    }
    assert!(d["reynolds"].as_f64().unwrap() > 0.0 && d["mach"].as_f64().is_some() && d["part_size_m"].is_array(), "{d}");
    assert!(d["mesh_note"].as_str().unwrap().contains("mesh.plan"), "{d}");
    // the same everywhere derived is given
    let r = execute(&mut s, "case.set", json!({"speed": 2.0})).unwrap().json;
    assert!(r["derived"].get("memory_gb").is_none() && r["derived"]["reynolds"].as_f64().is_some(), "{r}");
    let _ = std::fs::remove_dir_all(&dir);
}

/// A results folder, a case file or an input file that cannot be used is named by its absolute
/// path, with the command that gives another.
#[test]
fn folder_and_file_errors_give_the_absolute_path_and_the_way_out() {
    let dir = tmp("paths");
    let mut s = ball(&dir);
    // a folder that cannot be made: its parent is a file
    let blocker = dir.join("blocker");
    std::fs::write(&blocker, "a file").unwrap();
    s.case.tunnel.out = blocker.join("out");
    let e = execute(&mut s, "run.start", json!({})).unwrap_err();
    assert!(e.message.contains(&*blocker.to_string_lossy()), "the absolute path tried: {e}");
    assert!(e.message.contains("case.set") && e.message.contains("\"out\"") && e.message.contains("<an absolute folder>"), "the way out: {e}");

    // a relative folder is named as it is taken, from the working folder
    let relative = format!("blocker-relative-{}", std::process::id());
    s.case.tunnel.out = PathBuf::from(&relative).join("out");
    std::fs::write(&relative, "a file").unwrap();
    let e = execute(&mut s, "run.start", json!({})).unwrap_err();
    std::fs::remove_file(&relative).ok();
    let wanted = std::path::absolute(&relative).unwrap();
    assert!(e.message.contains(&*wanted.to_string_lossy()), "{e}");

    // a case file that cannot be written
    let e = execute(&mut s, "case.save", json!({"path": blocker.join("case.fluidcraft.toml")})).unwrap_err();
    assert!(e.message.contains(&*blocker.to_string_lossy()) && e.message.contains("case.save") && e.message.contains("<an absolute file path>"), "{e}");
    let e = execute(&mut s, "case.save", json!({"path": blocker.join("copy.fluidcraft.toml"), "copy": true})).unwrap_err();
    assert!(e.message.contains(&*blocker.to_string_lossy()) && e.message.contains("case.save"), "{e}");

    // an input file that is not there
    let missing = std::path::absolute("missing-part-file.stl").unwrap();
    let mut t = Session::default();
    let e = execute(&mut t, "geometry.import", json!({"path": "missing-part-file.stl"})).unwrap_err();
    assert!(e.message.contains(&*missing.to_string_lossy()), "{e}");
    let e = execute(&mut t, "geometry.import", json!({"files": [{"path": "missing-part-file.stl"}]})).unwrap_err();
    assert!(e.message.contains(&*missing.to_string_lossy()), "{e}");
    let e = execute(&mut t, "case.open", json!({"path": "missing-case.fluidcraft.toml"})).unwrap_err();
    assert!(e.message.contains(&*std::path::absolute("missing-case.fluidcraft.toml").unwrap().to_string_lossy()), "{e}");
    let _ = std::fs::remove_dir_all(&dir);
}

/// `run.more` with steps runs them also when a stopping criterion is met (the run ended at it),
/// as run.step does; without steps the error names the commands that go on.
#[test]
fn run_more_with_steps_goes_on_past_a_criterion_that_is_met() {
    let dir = tmp("more-fv");
    let mut s = steady_ball(&dir, 3);
    execute(&mut s, "run.start", json!({})).unwrap();
    let st = until_end(&mut s);
    assert_eq!((&st["step"], &st["reason"]), (&json!(3), &json!("Maximum steps")), "{st}");

    // without steps: nothing to do, and the error says what to do
    let e = execute(&mut s, "run.more", json!({})).unwrap_err();
    for want in ["\"Maximum steps\" is met already", "3 steps", "run.more {\"steps\"", "object.patch", "\"/steps\"", "stopping.enable"] {
        assert!(e.message.contains(want), "{want}: {e}");
    }
    assert_eq!(execute(&mut s, "run.status", json!({})).unwrap().json["state"], "finished");

    // with steps: they run, past Maximum steps
    let r = execute(&mut s, "run.more", json!({"steps": 2})).unwrap().json;
    assert_eq!((&r["from_step"], &r["step_limit"]), (&json!(3), &json!(5)), "{r}");
    assert!(r["note"].as_str().unwrap().contains("Maximum steps"), "{r}");
    let st = until_end(&mut s);
    assert_eq!((&st["step"], &st["went_on_from_step"]), (&json!(5), &json!(3)), "{st}");

    // a criterion that is not met keeps limiting them: at most that many more
    execute(&mut s, "object.set", json!({"kind": "stop", "name": "Maximum steps", "object": {"name": "Maximum steps", "type": "steps", "steps": 6}})).unwrap();
    execute(&mut s, "run.more", json!({"steps": 4})).unwrap();
    let st = until_end(&mut s);
    assert_eq!((&st["step"], &st["reason"]), (&json!(6), &json!("Maximum steps")), "{st}");
    let _ = std::fs::remove_dir_all(&dir);
}

/// A run that ended because its answer had settled says how it had, and what makes the criterion ask for more.
#[test]
fn run_more_says_how_to_tighten_the_criterion_that_the_answer_has_settled() {
    let dir = tmp("more-settled");
    let mut s = steady_ball(&dir, 20);
    // (any drag will do: it "stays within" that much from the start)
    execute(&mut s, "stopping.add", json!({"criterion": {"name": "Still", "type": "asymptotic", "report": "Drag force", "window": 2.0, "tolerance": 1e9, "basis": "iterations"}}))
        .unwrap();
    execute(&mut s, "run.start", json!({})).unwrap();
    let st = until_end(&mut s);
    assert_eq!(st["reason"], "Still", "{st}");
    let e = execute(&mut s, "run.more", json!({})).unwrap_err();
    for want in [
        "\"Still\" is met already (\"Drag force\" stays within 1000000000 over 2 iterations)",
        "or tighten it with object.patch",
        "\"/tolerance\", \"value\": <less than 1000000000>} and run.more again",
    ] {
        assert!(e.message.contains(want), "{want}: {e}");
    }
    let _ = std::fs::remove_dir_all(&dir);
}

/// The error of Run on a lattice run that ended at its flow-throughs names `case.set`, which
/// is what changes them.
#[test]
fn run_more_names_the_command_that_raises_the_flow_throughs() {
    let dir = tmp("more-lattice");
    let mut s = ball(&dir);
    execute(&mut s, "run.start", json!({})).unwrap();
    let first = until_end(&mut s);
    let n = first["step"].as_u64().unwrap();
    assert!(n > 0, "{first}");
    let e = execute(&mut s, "run.more", json!({})).unwrap_err();
    for want in ["\"Flow-throughs\" is met already", "0.1 flow-throughs", "case.set", "flow_throughs", "run.more {\"steps\""] {
        assert!(e.message.contains(want), "{want}: {e}");
    }
    assert!(!e.message.contains("stopping.set"), "{e}");
    execute(&mut s, "run.more", json!({"steps": 3})).unwrap();
    let st = until_end(&mut s);
    assert_eq!(st["step"].as_u64(), Some(n + 3), "{st}");
    let _ = std::fs::remove_dir_all(&dir);
}

/// The schema of `cells` says what the command accepts.
#[test]
fn the_schema_of_cells_is_what_the_command_accepts() {
    let schema = fluidcraft_api::commands::find("case.set").expect("a command").input_schema();
    let cells = &schema["properties"]["cells"];
    assert_eq!((cells["minimum"].as_u64(), cells["maximum"].as_u64()), (Some(8), Some(1024)), "{cells}");
    let mut s = Session::default();
    for c in [7, 1025] {
        let e = execute(&mut s, "case.set", json!({"cells": c})).unwrap_err();
        assert!(e.message.contains("between 8 and 1024"), "{e}");
    }
}

/// Setting the fluid a case has changes nothing: the physics stays the template's, so the speed
/// still reaches it and nothing is named as changed by you. A fluid that is another one does
/// change it, and the physics follows the speed after that too.
#[test]
fn setting_the_fluid_a_case_has_leaves_the_physics_the_templates() {
    let dir = tmp("fluid");
    let mut s = ball(&dir);
    let template = |s: &Session| s.case.setup.physics.by_name("Fluid").unwrap().provenance.rebuildable();
    let start = |s: &Session| serde_json::to_value(&s.case.setup.physics.by_name("Fluid").unwrap().initial).unwrap();
    assert!(template(&s));
    let r = execute(&mut s, "case.set", json!({"fluid": "air"})).unwrap().json;
    assert!(r.get("setup_conflicts").is_none(), "{r}");
    assert!(template(&s), "air again is no change by you");
    let before = start(&s);
    let r = execute(&mut s, "case.set", json!({"speed": 7.0})).unwrap().json;
    assert!(r.get("setup_conflicts").is_none(), "{r}");
    assert!(template(&s));
    assert_ne!(start(&s), before, "the new speed reaches the physics' start: {r}");

    // another fluid is a change of the case, and the physics goes on following the speed
    let r = execute(&mut s, "case.set", json!({"fluid": "water"})).unwrap().json;
    assert!(r.get("setup_conflicts").is_none(), "{r}");
    let before = start(&s);
    let r = execute(&mut s, "case.set", json!({"speed": 3.0})).unwrap().json;
    assert!(r.get("setup_conflicts").is_none(), "{r}");
    assert_ne!(start(&s), before, "{r}");

    // what a conflict says is a command that exists: the one that sets the object
    execute(&mut s, "physics.set", json!({"name": "Fluid", "turbulence": "laminar"})).unwrap();
    assert!(!template(&s), "a real change is yours");
    let r = execute(&mut s, "case.set", json!({"speed": 4.0})).unwrap().json;
    let c = r["setup_conflicts"].to_string();
    assert!(c.contains("physics \\\"Fluid\\\" was changed by you") && c.contains("physics.set") && !c.contains("reset it to the template"), "{r}");
    let _ = std::fs::remove_dir_all(&dir);
}
