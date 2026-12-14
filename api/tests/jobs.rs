// SPDX-License-Identifier: AGPL-3.0-or-later
//! Detached runs: a submitted case waits in the queue, the runner works through it, the
//! results land in the case's output folder and the queue shows how each job went.

use fluidcraft_api::{execute, jobs, Session};
use serde_json::json;

#[test]
fn queued_jobs_run_detached_and_can_be_cancelled() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-jobs-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let queue = dir.join("queue");
    std::env::set_var("FLUIDCRAFT_JOBS_DIR", &queue);
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 2)).unwrap();
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    execute(&mut s, "case.set", json!({"cells": 8, "flow_throughs": 0.05, "device": "cpu", "out": dir.join("out")})).unwrap();
    execute(&mut s, "case.save", json!({"path": dir.join("ball.fluidcraft.toml")})).unwrap();

    let a = execute(&mut s, "job.submit", json!({"start": false})).unwrap().json;
    assert_eq!(a["job"]["name"], "ball");
    assert_eq!(a["job"]["state"], "queued");
    let b = execute(&mut s, "job.submit", json!({"name": "second", "start": false})).unwrap().json;
    assert_eq!(b["ahead_in_queue"], 1);
    // changing the case after submitting does not change the job
    execute(&mut s, "case.set", json!({"cells": 99})).unwrap();
    let id_b = b["job"]["id"].as_str().unwrap().to_string();
    execute(&mut s, "job.cancel", json!({"id": id_b})).unwrap();
    assert_eq!(execute(&mut s, "job.cancel", json!({"id": id_b})).unwrap_err().code, "state");

    // the runner (fluidcraft-mcp --jobs does exactly this)
    assert_eq!(jobs::work(&queue), 1);
    let l = execute(&mut s, "job.list", json!({})).unwrap().json;
    let js = l["jobs"].as_array().unwrap();
    assert_eq!(js.len(), 2);
    assert_eq!(js[0]["job"]["state"], "finished", "{l}");
    assert_eq!(js[1]["job"]["state"], "cancelled");
    assert_eq!(js[0]["progress"]["state"], "finished");
    assert_eq!(l["runner"], "idle");
    // the results are where the case's results always go
    let run_dir = std::path::PathBuf::from(js[0]["job"]["run_dir"].as_str().unwrap());
    assert!(run_dir.starts_with(dir.join("out")), "{run_dir:?}");
    let m = fluidcraft_case::results::read_manifest(&run_dir).unwrap();
    let as_run = fluidcraft::case::Case::load(&run_dir.join("case.fluidcraft.toml")).unwrap();
    assert_eq!(as_run.lattice_cells(), Some(8), "the job ran the case as submitted");
    assert_eq!(m.state, "finished");
    std::fs::remove_dir_all(&dir).ok();
}
