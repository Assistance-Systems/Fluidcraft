// SPDX-License-Identifier: AGPL-3.0-or-later
//! The mesh a finite-volume run makes before it can start: `run.status` says how far it is, Stop
//! ends the run there, and the next run starts on the same mesh without meshing again.

use fluidcraft_api::{execute, Session};
use serde_json::{json, Value};
use std::path::{Path, PathBuf};
use std::time::{Duration, Instant};

fn temp(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("fluidcraft-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

/// A steady laminar finite-volume case of two iterations around a 1 m ball, on the automated mesh
/// `mesh` of `base` m cells (each test here has its own name and size: the meshes and the jobs
/// making them are shared by the whole process).
fn ball(dir: &Path, mesh: &str, base: f64) -> Session {
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 3)).unwrap();
    let mut s = Session::default();
    let auto = json!({"name": mesh, "type": "polyhedral", "source": "automated", "base_size": base, "prism_layers": 2});
    for (command, params) in [
        ("geometry.import", json!({"path": stl, "unit": "m"})),
        ("case.set", json!({"speed": 1.0, "out": dir.join("out")})),
        ("mesh.add", json!({"mesh": auto})),
        ("solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "laminar"}})),
        ("solver.use_mesh", json!({"mesh": mesh})),
        ("physics.set", json!({"name": "Fluid", "time": "steady", "turbulence": "laminar"})),
        ("stopping.add", json!({"criterion": {"name": "Two", "type": "steps", "steps": 2}})),
    ] {
        execute(&mut s, command, params).unwrap_or_else(|e| panic!("{command}: {}", e.message));
    }
    s
}

fn status(s: &mut Session) -> Value {
    execute(s, "run.status", json!({})).unwrap().json
}

fn notes(s: &Session) -> Vec<String> {
    s.run.as_ref().unwrap().progress(|p| p.notes.clone())
}

/// Look at the run until `there` says its status has what is waited for, or the run is past it.
fn until(s: &mut Session, there: impl Fn(&Value) -> bool) -> Value {
    let t = Instant::now();
    loop {
        let st = status(s);
        if there(&st) || st["state"] != "starting" {
            return st;
        }
        assert!(t.elapsed().as_secs() < 300, "{st}");
        std::thread::sleep(Duration::from_millis(5));
    }
}

#[test]
fn a_run_says_how_far_its_mesh_is_and_stop_ends_it_there() {
    let dir = temp("run-mesh-stop");
    let mut s = ball(&dir, "Auto", 0.4);
    execute(&mut s, "run.start", json!({})).unwrap();
    let st = until(&mut s, |st| !st["meshing"].is_null());
    assert_eq!((&st["state"], &st["meshing"]["mesh"]), (&json!("starting"), &json!("Auto")), "{st}");
    assert!(st["meshing"]["text"].as_str().unwrap().starts_with("Meshing Auto: "), "{st}");
    // `mesh.status` shows the same job
    assert!(execute(&mut s, "mesh.status", json!({})).unwrap().json["meshing"]["text"].as_str().unwrap().starts_with("Meshing Auto: "));

    // Stop does not wait for the mesh: the run has ended, with nothing to go on with
    let t = Instant::now();
    let r = execute(&mut s, "run.stop", json!({})).unwrap().json;
    assert_eq!((&r["state"], &r["was"]), (&json!("stopped"), &json!("starting")), "{r}");
    println!("stopped after {:.2} s", t.elapsed().as_secs_f64());
    let st = status(&mut s);
    assert_eq!((&st["reason"], &st["can_go_on"], &st["meshing"], &st["error"]), (&json!("stopped while its mesh was made"), &json!(false), &Value::Null, &Value::Null), "{st}");
    assert!(execute(&mut s, "run.more", json!({})).is_err());
    let ms = execute(&mut s, "mesh.status", json!({})).unwrap().json;
    assert_eq!((ms.get("meshing"), ms.get("in_memory")), (None, None), "the run's own mesh job ends with it: {ms}");
    let runs = execute(&mut s, "results.list", json!({})).unwrap().json;
    assert!(runs.to_string().contains("stopped while its mesh was made"), "{runs}");

    // started again it makes the mesh, and keeps it: a later run on the same sizes starts at once
    execute(&mut s, "run.start", json!({})).unwrap();
    let st = execute(&mut s, "run.status", json!({"wait_s": 300, "until_end": true})).unwrap().json;
    assert_eq!((&st["state"], &st["step"], &st["meshing"]), (&json!("finished"), &json!(2), &Value::Null), "{st}");
    let first = notes(&s);
    assert!(first.iter().any(|n| n.starts_with("meshing first: \"Auto\" has no generated mesh")), "{first:?}");
    let ms = execute(&mut s, "mesh.status", json!({})).unwrap().json;
    let cells = ms["in_memory"].as_u64().unwrap();
    assert_eq!(ms["generated"], false, "a run does not change the case: {ms}");
    let pre = execute(&mut s, "run.preflight", json!({})).unwrap().json;
    assert_eq!((&pre["estimate"]["cells"], &pre["estimate"]["cells_exact"]), (&json!(cells), &json!(true)), "{pre}");

    execute(&mut s, "run.clear", json!({})).unwrap();
    execute(&mut s, "run.start", json!({})).unwrap();
    let st = execute(&mut s, "run.status", json!({"wait_s": 300, "until_end": true})).unwrap().json;
    assert_eq!(st["state"], "finished", "{st}");
    let again = notes(&s);
    assert!(again.contains(&format!("uses the mesh \"Auto\" made before ({cells} cells) without meshing again")), "{again:?}");
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn a_run_takes_the_mesh_that_is_being_made_already_and_leaves_it_when_stopped() {
    let dir = temp("run-mesh-join");
    let mut s = ball(&dir, "Joined", 0.42);
    let r = execute(&mut s, "mesh.make", json!({"wait_s": 0})).unwrap().json;
    assert_eq!(r["state"], "meshing", "{r}");
    execute(&mut s, "run.start", json!({})).unwrap();
    let st = until(&mut s, |st| !st["meshing"].is_null());
    assert_eq!(st["state"], "starting", "{st}");
    assert!(notes(&s).contains(&"waits for the mesh \"Joined\", which is being made already".to_string()), "{:?}", notes(&s));
    execute(&mut s, "run.stop", json!({})).unwrap();
    assert_eq!(status(&mut s)["state"], "stopped");
    // the mesh you asked for goes on being made
    let ms = execute(&mut s, "mesh.status", json!({})).unwrap().json;
    assert_eq!(ms["meshing"]["state"], "meshing", "{ms}");
    let g = execute(&mut s, "mesh.make", json!({})).unwrap().json;
    assert!(g["up_to_date"] == true && g["cells"].as_u64().unwrap() > 1000, "{g}");
    std::fs::remove_dir_all(&dir).ok();
}
