// SPDX-License-Identifier: AGPL-3.0-or-later
//! The job queue's row actions through the command layer: a job's log (`job.log`), running it
//! again (`job.rerun`) and moving a queued job earlier or later (`job.move`).

use fluidcraft_api::{execute, jobs, Session};
use serde_json::{json, Value};

fn ids(l: &Value) -> Vec<String> {
    l["jobs"].as_array().unwrap().iter().map(|j| j["job"]["id"].as_str().unwrap().to_string()).collect()
}

#[test]
fn jobs_have_a_log_run_again_and_move_in_the_queue() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-job-queue-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let queue = dir.join("queue");
    std::env::set_var("FLUIDCRAFT_JOBS_DIR", &queue);
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 2)).unwrap();
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    execute(&mut s, "case.set", json!({"cells": 8, "flow_throughs": 0.05, "device": "cpu", "out": dir.join("out")})).unwrap();
    let submit = |s: &mut Session, name: &str| execute(s, "job.submit", json!({"name": name, "start": false, "threads": 2})).unwrap().json["job"]["id"].as_str().unwrap().to_string();
    let (a, b, c) = (submit(&mut s, "first"), submit(&mut s, "second"), submit(&mut s, "third"));

    // the queue's order, with each queued job's place
    let l = execute(&mut s, "job.list", json!({})).unwrap().json;
    assert_eq!(ids(&l), [a.clone(), b.clone(), c.clone()]);
    let pos = |l: &Value| l["jobs"].as_array().unwrap().iter().map(|j| j["position"].as_u64()).collect::<Vec<_>>();
    assert_eq!(pos(&l), [Some(1), Some(2), Some(3)]);
    // nothing to read from a job that has not started
    let log = execute(&mut s, "job.log", json!({"id": a})).unwrap().json;
    assert_eq!((log["total"].as_u64(), log["lines"].clone()), (Some(0), json!([])));
    assert!(log["note"].is_string(), "{log}");

    // the third goes first; a place beyond the end is the last; 0 and unknown jobs are refused
    let r = execute(&mut s, "job.move", json!({"id": c, "position": 1})).unwrap().json;
    assert_eq!(r["position"], 1);
    let l = execute(&mut s, "job.list", json!({})).unwrap().json;
    let order: Vec<(String, u64)> = l["jobs"].as_array().unwrap().iter().map(|j| (j["job"]["name"].as_str().unwrap().to_string(), j["position"].as_u64().unwrap())).collect();
    assert_eq!(order.iter().find(|(n, _)| n == "third").map(|x| x.1), Some(1), "{order:?}");
    assert_eq!(order.iter().find(|(n, _)| n == "first").map(|x| x.1), Some(2));
    let r = execute(&mut s, "job.move", json!({"id": c, "position": 99})).unwrap().json;
    assert_eq!(r["position"], 3);
    execute(&mut s, "job.move", json!({"id": c, "position": 2})).unwrap();
    assert_eq!(execute(&mut s, "job.move", json!({"id": c, "position": 0})).unwrap_err().code, "bad_params");
    assert!(execute(&mut s, "job.move", json!({"id": "nope", "position": 1})).is_err());
    // now: first, third, second. Cancel the middle one: its place is gone, the others close up
    execute(&mut s, "job.cancel", json!({"id": c})).unwrap();
    assert_eq!(execute(&mut s, "job.move", json!({"id": c, "position": 1})).unwrap_err().code, "state");
    execute(&mut s, "job.move", json!({"id": b, "position": 1})).unwrap();

    // the runner takes them in the new order: second, then first
    assert_eq!(jobs::work(&queue), 2);
    let l = execute(&mut s, "job.list", json!({})).unwrap().json;
    let started = |id: &str| l["jobs"].as_array().unwrap().iter().find(|j| j["job"]["id"] == id).unwrap()["job"]["started_ms"].as_u64().unwrap();
    assert!(started(&b) <= started(&a), "second ran before first");
    assert!(l["jobs"].as_array().unwrap().iter().all(|j| j["position"].is_null()), "no job is queued now");

    // the log of a job that ran: its output, ending with how it ended
    let log = execute(&mut s, "job.log", json!({"id": a})).unwrap().json;
    let lines: Vec<&str> = log["lines"].as_array().unwrap().iter().map(|x| x.as_str().unwrap()).collect();
    assert!(lines.last().is_some_and(|x| x.starts_with("finished")), "{lines:#?}");
    assert_eq!(log["total"].as_u64(), Some(lines.len() as u64));
    let tail = execute(&mut s, "job.log", json!({"id": a, "lines": 1})).unwrap().json;
    assert_eq!(tail["lines"].as_array().unwrap().len(), 1);
    assert_eq!(tail["total"], log["total"]);
    assert!(execute(&mut s, "job.log", json!({"id": "nope"})).is_err());

    // run again: the same case, name and threads, a new job at the end of the queue; the case
    // open now (changed since) is not what it runs
    execute(&mut s, "case.set", json!({"cells": 99})).unwrap();
    let r = execute(&mut s, "job.rerun", json!({"id": a, "start": false})).unwrap().json;
    let again = r["job"]["id"].as_str().unwrap().to_string();
    assert_ne!(again, a);
    assert_eq!((r["job"]["name"].as_str(), r["job"]["state"].as_str(), r["job"]["threads"].as_u64()), (Some("first"), Some("queued"), Some(2)), "{r}");
    assert_eq!(jobs::work(&queue), 1);
    let l = execute(&mut s, "job.list", json!({})).unwrap().json;
    let job = l["jobs"].as_array().unwrap().iter().find(|j| j["job"]["id"] == again.as_str()).unwrap()["job"].clone();
    assert_eq!(job["state"], "finished", "{job}");
    let as_run = fluidcraft::case::Case::load(&std::path::PathBuf::from(job["run_dir"].as_str().unwrap()).join("case.fluidcraft.toml")).unwrap();
    assert_eq!(as_run.lattice_cells(), Some(8), "it ran the job's case, not the one open now");
    assert!(execute(&mut s, "job.rerun", json!({"id": "nope"})).is_err());
    std::fs::remove_dir_all(&dir).ok();
}
