// SPDX-License-Identifier: AGPL-3.0-or-later
//! A job whose runner died (a restarted machine) continues from its run's restart file the
//! next time a runner starts, instead of being lost.

use fluidcraft_api::{execute, jobs, Session};
use serde_json::json;

#[test]
fn a_job_whose_runner_died_continues_from_its_restart_file() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-jobs-restart-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let queue = dir.join("queue");
    std::env::set_var("FLUIDCRAFT_JOBS_DIR", &queue);
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 2)).unwrap();
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    execute(&mut s, "case.set", json!({"cells": 8, "flow_throughs": 0.1, "device": "cpu", "out": dir.join("out")})).unwrap();
    // the run the dead runner had made: it left a restart file
    execute(&mut s, "run.start", json!({})).unwrap();
    execute(&mut s, "run.status", json!({"wait_s": 120, "until_end": true})).unwrap();
    let first = s.run_dir.clone().unwrap();
    let saved = fluidcraft_case::restart::RestartDir::new(first.join("restart"), 1).latest().unwrap().0.step;

    // the job, as the runner left it when the machine went down: running, its process gone
    execute(&mut s, "case.set", json!({"flow_throughs": 0.2})).unwrap();
    let j = execute(&mut s, "job.submit", json!({"start": false})).unwrap().json;
    let id = j["job"]["id"].as_str().unwrap().to_string();
    let mut job = jobs::read(&queue, &id).unwrap();
    let mut gone = std::process::Command::new("true").spawn().unwrap();
    gone.wait().unwrap();
    job.state = "running".into();
    job.pid = Some(gone.id());
    job.run_dir = Some(first.clone());
    jobs::write(&queue, &job).unwrap();

    let notes = jobs::recover(&queue);
    assert!(notes[0].contains("continues from step"), "{notes:?}");
    let job = jobs::read(&queue, &id).unwrap();
    assert_eq!((job.state.as_str(), job.continued), ("queued", 1));
    assert!(job.resume.as_ref().unwrap().starts_with(&first));
    assert_eq!(jobs::work(&queue), 1);
    let job = jobs::read(&queue, &id).unwrap();
    assert_eq!(job.state, "finished", "{job:?}");
    let m = fluidcraft_case::results::read_manifest(job.run_dir.as_ref().unwrap()).unwrap();
    assert!(m.resumed_from.is_some(), "{m:?}");
    assert!(m.steps > saved, "continued past step {saved}: {m:?}");

    // a job with no restart file to continue from is marked failed, with the reason
    let j = execute(&mut s, "job.submit", json!({"start": false})).unwrap().json;
    let id = j["job"]["id"].as_str().unwrap().to_string();
    let mut job = jobs::read(&queue, &id).unwrap();
    (job.state, job.pid, job.run_dir) = ("running".into(), Some(gone.id()), Some(dir.join("nowhere")));
    jobs::write(&queue, &job).unwrap();
    jobs::recover(&queue);
    let job = jobs::read(&queue, &id).unwrap();
    assert_eq!(job.state, "failed");
    assert!(job.reason.unwrap().contains("no restart file"));
    std::fs::remove_dir_all(&dir).ok();
}
