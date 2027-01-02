// SPDX-License-Identifier: AGPL-3.0-or-later
//! Parameter studies of the cases people make now: a part in a wind tunnel on an automated mesh.
//! What can be varied (`study.inputs`), what a plan says before anything runs (`study.plan`), and
//! that a study's variants are ordinary runs of the case, which are not made twice, are there when
//! the case is opened again, and give the case their set-up (`version.restore`).

use fluidcraft_api::study::{time_words, Now, StudyProgress};
use fluidcraft_api::{execute, Session};
use fluidcraft_report::study::{Outcome, Variant};
use serde_json::{json, Value};
use std::path::{Path, PathBuf};

fn tmp(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("fluidcraft-parameter-study-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

fn ok(s: &mut Session, id: &str, p: Value) -> Value {
    execute(s, id, p).unwrap_or_else(|e| panic!("{id}: {e}")).json
}

fn refused(s: &mut Session, id: &str, p: Value) -> String {
    execute(s, id, p).map(|o| o.json).expect_err("refused").message
}

/// A box with its middle at the origin.
fn write_box(file: &Path, size: [f64; 3]) {
    let at = |i: usize| [0, 1, 2].map(|a| if i >> a & 1 == 1 { 0.5 * size[a] } else { -0.5 * size[a] });
    let sides = [[0, 2, 3, 1], [4, 5, 7, 6], [0, 1, 5, 4], [2, 6, 7, 3], [0, 4, 6, 2], [1, 3, 7, 5]];
    let tris: Vec<[[f64; 3]; 3]> = sides.iter().flat_map(|q| [[q[0], q[1], q[2]], [q[0], q[2], q[3]]]).map(|t| t.map(at)).collect();
    fluidcraft::stl::write_stl(file, &tris).unwrap();
}

/// A session as Studio's: a case without a file writes to a folder all of them share.
fn session(dir: &Path) -> Session {
    let mut s = Session::default();
    s.unsaved_output_root = Some(dir.join("Documents"));
    s
}

/// A few iterations of a steady flow, laminar at Reynolds numbers of a few hundred, round the plate in `stl`, on some thousand cells.
fn set_up(s: &mut Session, stl: &Path) {
    ok(s, "case.new", json!({}));
    ok(s, "geometry.import", json!({"path": stl, "unit": "m"}));
    ok(s, "case.set", json!({"speed": 1.0, "nu": 0.01}));
    ok(s, "mesh.add", json!({"mesh": {"name": "Auto", "type": "polyhedral", "source": "automated", "base_size": 1.0, "prism_layers": 1}}));
    ok(s, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "laminar"}}));
    ok(s, "solver.use_mesh", json!({"mesh": "Auto"}));
    ok(s, "physics.set", json!({"name": "Fluid", "time": "steady", "turbulence": "laminar"}));
    ok(s, "object.set", json!({"kind": "stop", "name": "Maximum steps", "object": {"name": "Maximum steps", "type": "steps", "steps": 5}}));
}

/// Run the study to its end; the status then.
fn study(s: &mut Session, p: Value) -> Value {
    ok(s, "study.start", p);
    ended(s)
}

/// The status of the study once it has ended. (Its values are of the case as it is: these tests change nothing while it runs.)
fn ended(s: &mut Session) -> Value {
    for _ in 0..200 {
        let st = ok(s, "study.status", json!({"wait_s": 5}));
        assert_eq!(st["changed_since"], json!([]), "{st}");
        if st["state"] != "running" {
            return st;
        }
    }
    panic!("the study did not end");
}

/// The runs of the case by number, each with what a study gave it ("" for one of the case as it was).
fn runs(s: &mut Session) -> Vec<(u64, String)> {
    let l = ok(s, "results.list", json!({}));
    let of = |r: &Value| (r["run"].as_u64().unwrap(), r["variant"].as_str().unwrap_or("").to_string());
    l["runs"].as_array().unwrap().iter().filter(|r| r.get("of_case").is_none()).map(of).collect()
}

/// The runs of a study that a limit ended before they had settled go on for twice the time, and the others are not made
/// again. (Until 2026-12-25 another limit meant that every run was, and until 2026-12-31 a run that went on began from the
/// start.)
#[test]
fn the_runs_that_had_not_settled_get_more_time() {
    let dir = tmp("longer");
    let mut s = session(&dir);
    ok(&mut s, "mesh.airfoil", json!({"naca": "0012", "points_around": 40, "radius_chords": 10}));
    ok(&mut s, "object.set", json!({"kind": "stop", "name": "Maximum steps", "object": {"name": "Maximum steps", "type": "steps", "steps": 60}}));
    // a section at 8° ends by its lift, one at 0° has none
    ok(
        &mut s,
        "stopping.add",
        json!({"criterion": {"name": "Lift reached", "type": "report_limit", "report": "Lift force", "value": 0.3, "above": true, "start": 12, "basis": "iterations"}}),
    );
    let st = study(&mut s, json!({"parameters": [{"key": "angle_of_attack", "values": [0, 8]}], "name": "Two angles"}));
    let ended_by = |s: &mut Session| -> Vec<(u64, String, u64)> {
        let l = ok(s, "results.list", json!({}));
        l["runs"].as_array().unwrap().iter().map(|r| (r["run"].as_u64().unwrap(), r["reason"].as_str().unwrap().to_string(), r["steps"].as_u64().unwrap())).collect()
    };
    let first = ended_by(&mut s);
    assert_eq!(first[0], (1, "Maximum steps".to_string(), 60));
    assert!(first[1].1 == "Lift reached" && first[1].2 < 60, "{first:?}");
    assert!(st["outcomes"][0]["still_changing"].as_array().is_some_and(|v| v.contains(&json!("Drag force"))), "{st}");

    let l = s.study_longer().expect("the limit that ended the first run, twice as long");
    assert_eq!((l.was.as_str(), l.to.as_str(), l.runs, l.go_on), ("60 iterations", "120 iterations", 1, true));
    let next = st["next"].as_str().unwrap();
    assert!(next.contains("go on with the run that \"Maximum steps\" ended at 60 iterations, to 120 iterations"), "{next}");
    ok(&mut s, "object.set", json!({"kind": "stop", "name": l.criterion.name, "object": l.criterion}));
    assert_eq!(s.study_longer(), None, "the case has another limit now: running the study again does it");
    let again = s.study.as_ref().unwrap().progress(|p| p.spec.given());
    let plan = ok(&mut s, "study.plan", again.clone());
    assert_eq!((&plan["to_run"], &plan["variants"][1]["already_run"]), (&json!(1), &json!(2)), "{plan}");
    assert_eq!(plan["variants"][0]["goes_on_from"], json!({"run": 1, "step": 60}), "{plan}");
    let st = study(&mut s, again.clone());
    assert_eq!((&st["name"], &st["outcomes"][0]["run"], &st["outcomes"][1]["run"]), (&json!("Two angles"), &json!(3), &json!(2)), "{st}");
    let now = ended_by(&mut s);
    assert_eq!((now.len(), now[2].2), (3, 120), "{now:?}");
    // it did the 60 iterations that were left, and has the values of all 120
    let of = |s: &mut Session, run: u64| ok(s, "results.get", json!({"run": run, "samples": true, "max_rows": 1000}));
    let (first, g) = (of(&mut s, 1), of(&mut s, 3));
    assert!(g["manifest"]["resumed_from"].as_str().is_some_and(|f| f.contains("restart-0000000060")), "{g}");
    let rows = |g: &Value| g["rows"].as_array().unwrap().clone();
    assert!(rows(&g).len() == 120 && rows(&g).starts_with(&rows(&first)), "{g}");

    // the case has the answer of a run that would have ended there all the same, and not of the one that would not
    let has = |s: &mut Session, angle: f64| {
        ok(s, "case.set", json!({ "angle_of_attack": angle }));
        fluidcraft_api::runs::as_now(s).map(|r| r.run)
    };
    assert_eq!((has(&mut s, 8.0), has(&mut s, 0.0)), (Some(2), Some(3)));

    // one that was let go on past its limit until it settled is the study's, whatever the limit
    ok(&mut s, "run.resume", json!({"run": 3, "steps": 330}));
    ok(&mut s, "run.status", json!({"wait_s": 300, "until_end": true}));
    for most in [120, 500] {
        ok(&mut s, "object.set", json!({"kind": "stop", "name": "Maximum steps", "object": {"name": "Maximum steps", "type": "steps", "steps": most}}));
        let plan = ok(&mut s, "study.plan", again.clone());
        let of = |i: usize| &plan["variants"][i]["already_run"];
        assert_eq!((&plan["to_run"], of(0), of(1)), (&json!(0), &json!(4), &json!(2)), "{most}: {plan}");
    }
    std::fs::remove_dir_all(&dir).ok();
}

/// Have the folder of a run of 40 iterations as it is when the power goes at iteration 35, without what it saves at its end.
fn cut(folder: &Path) {
    say(folder, "running");
    let file = folder.join("samples.csv");
    let text = std::fs::read_to_string(&file).unwrap();
    // (in the middle of a line)
    std::fs::write(&file, text.lines().take(35).collect::<Vec<_>>().join("\n") + "\n35,0.3").unwrap();
    std::fs::remove_file(folder.join("restart/restart-0000000040.fcck")).unwrap();
}

/// Write in the folder of a run how it stands.
fn say(folder: &Path, state: &str) {
    let file = folder.join("run.json");
    let mut m: Value = serde_json::from_str(&std::fs::read_to_string(&file).unwrap()).unwrap();
    (m["state"], m["reason"], m["finished_ms"]) = (json!(state), Value::Null, Value::Null);
    if state == "running" {
        // (known when it ends)
        (m["steps"], m["time"]) = (json!(0), json!(0.0));
    }
    std::fs::write(&file, m.to_string()).unwrap();
}

/// A study goes on with a run that was cut off, or stopped, from the last state it saved, and gives what a run that was
/// left alone gives. One that did only the steps it was asked for is no answer either, and goes on in the same way.
#[test]
fn a_study_goes_on_with_a_run_that_was_cut_off() {
    let dir = tmp("cut");
    let mut s = session(&dir);
    ok(&mut s, "mesh.airfoil", json!({"naca": "0012", "points_around": 40, "radius_chords": 10}));
    ok(&mut s, "object.set", json!({"kind": "stop", "name": "Maximum steps", "object": {"name": "Maximum steps", "type": "steps", "steps": 40}}));
    ok(&mut s, "run.autosave", json!({"every_steps": 15, "every_minutes": 0, "keep": 2}));
    let given = json!({"parameters": [{"key": "angle_of_attack", "values": [2, 4]}]});
    let first = study(&mut s, given.clone())["outcomes"][1].clone();
    let folder = |n: u64| Path::new(first["folder"].as_str().unwrap()).with_file_name(format!("{n:03}"));
    assert_eq!(folder(2).as_os_str().to_str(), first["folder"].as_str());
    for (state, n) in [("running", 3), ("stopped", 4)] {
        if state == "stopped" {
            // the run made of it was cut off before it saved anything, so the one that was stopped is what there is
            say(&folder(2), state);
            cut(&folder(3));
        } else {
            cut(&folder(2));
        }
        let plan = ok(&mut s, "study.plan", given.clone());
        assert_eq!((&plan["to_run"], &plan["variants"][0]["already_run"]), (&json!(1), &json!(1)), "{state}: {plan}");
        assert_eq!(plan["variants"][1]["goes_on_from"], json!({"run": 2, "step": 30}), "{state}: {plan}");
        let st = study(&mut s, given.clone());
        let now = &st["outcomes"][1];
        assert_eq!((&now["run"], drag(now)), (&json!(n), drag(&first)), "{state}: {st}");
        let g = ok(&mut s, "results.get", json!({"run": n, "samples": true, "max_rows": 100}));
        assert_eq!((g["rows"].as_array().unwrap().len(), &g["manifest"]["steps"]), (40, &json!(40)), "{state}: {g}");
    }

    ok(&mut s, "case.set", json!({"angle_of_attack": 6}));
    ok(&mut s, "run.step", json!({"n": 5}));
    ok(&mut s, "run.status", json!({"wait_s": 300, "until_end": true}));
    let given = json!({"parameters": [{"key": "angle_of_attack", "values": [6]}]});
    let plan = ok(&mut s, "study.plan", given.clone());
    assert_eq!((plan["variants"][0].get("already_run"), &plan["variants"][0]["goes_on_from"]), (None, &json!({"run": 5, "step": 5})), "{plan}");
    let st = study(&mut s, given);
    let g = ok(&mut s, "results.get", json!({"run": 6, "samples": true, "max_rows": 100}));
    assert_eq!((&st["outcomes"][0]["run"], g["rows"].as_array().unwrap().len()), (&json!(6), 40), "{st}");
    std::fs::remove_dir_all(&dir).ok();
}

fn drag(o: &Value) -> f64 {
    o["goals"]["Drag force"].as_f64().unwrap_or_else(|| panic!("no drag: {o}"))
}

/// Every input that is listed can be varied, with the values it is listed with; and what the solver
/// of the case has no use for is refused with what to vary in its place.
#[test]
fn what_can_be_varied() {
    let dir = tmp("inputs");
    let stl = dir.join("plate.stl");
    write_box(&stl, [0.1, 1.0, 1.0]);
    let mut s = session(&dir);
    ok(&mut s, "template.apply", json!({"inputs": {"template": "wind_tunnel", "part": stl, "scale": 1.0, "speed": 20.0}}));
    ok(&mut s, "parameter.add", json!({"name": "Gust", "value": "5 m/s"}));
    let keys = |s: &mut Session| -> Vec<(String, Value)> {
        let v = ok(s, "study.inputs", json!({}));
        v["inputs"].as_array().unwrap().iter().map(|i| (i["key"].as_str().unwrap().to_string(), i.clone())).collect()
    };
    let all = keys(&mut s);
    let of = |k: &str| &all.iter().find(|i| i.0 == k).unwrap_or_else(|| panic!("no {k} among {:?}", all.iter().map(|i| &i.0).collect::<Vec<_>>())).1;
    // the speed and the fidelity first
    assert_eq!((all[0].0.as_str(), all[1].0.as_str()), ("speed", "fidelity"));
    assert_eq!(
        (&of("speed")["label"], &of("speed")["unit"], &of("speed")["now"], &of("speed")["try"]),
        (&json!("Inlet speed"), &json!("m/s"), &json!(20.0), &json!([16.0, 20.0, 24.0]))
    );
    assert_eq!((&of("fidelity")["now"], &of("fidelity")["choices"]), (&json!("Standard"), &json!(["Draft", "Standard", "Final"])));
    let turn = of("Part/rotate.y");
    assert_eq!((&turn["label"], &turn["unit"], &turn["try"], &turn["group"]), (&json!("Part turned about Y"), &json!("°"), &json!([-5.0, 0.0, 5.0]), &json!("Part")));
    assert_eq!(of("Part/file")["now"], json!(stl));
    assert_eq!((&of("${Gust}")["group"], &of("${Gust}")["now"]), (&json!("Parameters"), &json!(5.0)));
    // the case's own objects, the inlet's speed under its short name only
    assert!(all.iter().any(|i| i.0.ends_with("/density")), "{:?}", all.iter().map(|i| &i.0).collect::<Vec<_>>());
    assert!(!all.iter().any(|i| ["cells", "flow_throughs"].contains(&i.0.as_str()) || i.0.ends_with("Inlet/speed")));
    // no number that a steady run without heat does not read
    assert!(!all.iter().any(|i| i.0.contains("/thermal.") || i.0.ends_with("time_step")));
    // a size FluidCraft chooses for the mesh is what to start from, and not the case's own
    let base = of("meshes/Automated mesh/base_size");
    assert_eq!((&base["label"], &base["unit"], &base["now"], base["try"].as_array().unwrap().len()), (&json!("Automated mesh: base size"), &json!("m"), &Value::Null, 3), "{base}");
    // the free length of a domain that each solver sizes itself
    assert_eq!(of("regions/Tunnel/domain.x_max")["label"], "Tunnel: free length towards +X, in part lengths");

    for (key, i) in &all {
        let values = i["try"].as_array().unwrap();
        if values.is_empty() {
            continue;
        }
        let plan = ok(&mut s, "study.plan", json!({"parameters": [{"key": key, "values": values}]}));
        assert_eq!(plan["count"], values.len(), "{key}: {plan}");
        for v in plan["variants"].as_array().unwrap() {
            assert_eq!(v.get("error"), None, "{key}: {v}");
        }
        // the value it has now is the case as it is
        let is_case: Vec<bool> = plan["variants"].as_array().unwrap().iter().map(|v| v["is_the_case_as_it_is"] == true).collect();
        let now = values.iter().position(|v| *v == i["now"]);
        assert_eq!(is_case.iter().position(|c| *c), now, "{key}: {values:?}, now {}", i["now"]);
        assert!(is_case.iter().filter(|c| **c).count() <= 1, "{key}: {plan}");
    }

    let e = refused(&mut s, "study.plan", json!({"parameters": [{"key": "cells", "values": [16, 32]}]}));
    assert!(e.contains("lattice") && e.contains("fidelity"), "{e}");
    let e = refused(&mut s, "study.plan", json!({"parameters": [{"key": "flow_throughs", "values": [2, 4]}]}));
    assert!(e.contains("steady"), "{e}");
    let e = refused(&mut s, "study.plan", json!({"parameters": [{"key": "fidelity", "values": ["Coarse"]}]}));
    assert!(e.contains("Draft, Standard, Final"), "{e}");
    let e = refused(&mut s, "study.plan", json!({"parameters": [{"key": "Part/file", "values": ["gone.stl"]}]}));
    assert!(e.contains("no file"), "{e}");
    let _ = std::fs::remove_dir_all(&dir);
}

/// Before anything runs a plan says what each variant is, what it costs and which cannot run.
#[test]
fn a_plan_says_what_the_runs_take() {
    let dir = tmp("plan");
    let stl = dir.join("plate.stl");
    write_box(&stl, [0.1, 1.0, 1.0]);
    let mut s = session(&dir);
    ok(&mut s, "template.apply", json!({"inputs": {"template": "wind_tunnel", "part": stl, "scale": 1.0, "speed": 10.0}}));
    // a value with a unit, and a choice in small letters
    let p = json!({"parameters": [{"key": "speed", "values": ["36 km/h", 20]}, {"key": "fidelity", "values": ["draft", "Standard"]}]});
    let plan = ok(&mut s, "study.plan", p);
    let v = plan["variants"].as_array().unwrap();
    assert_eq!(
        v.iter().map(|v| v["in_words"].as_str().unwrap()).collect::<Vec<_>>(),
        ["Inlet speed 10 m/s, Fidelity Draft", "Inlet speed 10 m/s, Fidelity Standard", "Inlet speed 20 m/s, Fidelity Draft", "Inlet speed 20 m/s, Fidelity Standard"]
    );
    // or with one unit for all of its numbers
    let same = ok(&mut s, "study.plan", json!({"parameters": [{"key": "speed", "unit": "km/h", "values": [36, 72]}]}));
    assert_eq!(same["variants"].as_array().unwrap().iter().map(|v| v["in_words"].clone()).collect::<Vec<_>>(), ["Inlet speed 10 m/s", "Inlet speed 20 m/s"]);
    assert!(refused(&mut s, "study.plan", json!({"parameters": [{"key": "speed", "unit": "mm", "values": [36, 72]}]})).contains("length"));
    let cells: Vec<f64> = v.iter().map(|v| v["cells"].as_f64().unwrap_or_else(|| panic!("no cells: {v}"))).collect();
    assert!(cells[0] < 0.5 * cells[1] && cells[2] < 0.5 * cells[3], "{cells:?}");
    assert!(v.iter().all(|v| v["time"].is_string()) && plan["time"].is_string(), "{plan}");
    assert_eq!((v[1]["is_the_case_as_it_is"].clone(), plan["to_run"].clone(), plan["invalid"].clone()), (json!(true), json!(4), json!(0)));

    let p = json!({"parameters": [{"key": "speed", "values": [10, -5]}]});
    let plan = ok(&mut s, "study.plan", p.clone());
    assert_eq!((&plan["invalid"], &plan["variants"][0]["cannot_run"]), (&json!(1), &Value::Null), "{plan}");
    let why = plan["variants"][1]["cannot_run"].as_str().unwrap().to_string();
    let e = refused(&mut s, "study.start", p);
    assert!(e.contains("Inlet speed -5 m/s") && e.contains(&why), "{e}");
    let _ = std::fs::remove_dir_all(&dir);
}

/// A value whose mesh does not fit in the computer's memory was found out when the study had come to it, after the runs
/// before it.
#[test]
fn a_value_that_does_not_fit_in_the_memory_is_told_before_the_study() {
    let dir = tmp("memory");
    let stl = dir.join("plate.stl");
    write_box(&stl, [0.1, 1.0, 1.0]);
    let mut s = session(&dir);
    set_up(&mut s, &stl);
    let p = json!({"parameters": [{"key": "meshes/Auto/base_size", "values": [1.0, 0.004]}]});
    let plan = ok(&mut s, "study.plan", p.clone());
    let (large, small) = (&plan["variants"][0], &plan["variants"][1]);
    assert!(large["cannot_run"].is_null() && large["warning"].is_null(), "{large}");
    let why = small["cannot_run"].as_str().unwrap_or_else(|| panic!("{small}"));
    assert!(why.starts_with("too little memory to run ") && why.contains("it takes about"), "{why}");
    assert_eq!((&plan["invalid"], &plan["to_run"]), (&json!(1), &json!(1)));
    let e = refused(&mut s, "study.start", p);
    assert!(e.contains("cannot run: too little memory to run"), "{e}");
    std::fs::remove_dir_all(&dir).ok();
}

/// The variants are runs of the case like any other: they stand among them with what the study gave
/// them, none is made twice, the case takes the set-up of one, and the study is there again when the
/// case is opened later.
#[test]
fn a_study_makes_ordinary_runs_of_the_case() {
    let dir = tmp("runs");
    let (stl, file) = (dir.join("plate.stl"), dir.join("work/plate.fluidcraft.toml"));
    std::fs::create_dir_all(dir.join("work")).unwrap();
    write_box(&stl, [0.4, 2.0, 2.0]);
    let mut s = session(&dir);
    set_up(&mut s, &stl);
    ok(&mut s, "case.save", json!({ "path": file }));
    let was = s.case.clone();

    let turns = |v: &[f64]| json!({"parameters": [{"key": "Part/rotate.y", "values": v}], "name": "Angles"});
    let st = study(&mut s, turns(&[0.0, 60.0]));
    let of = |st: &Value| -> Vec<Value> { st["outcomes"].as_array().unwrap().clone() };
    let o = of(&st);
    assert_eq!((st["state"].as_str(), o.len()), (Some("finished"), 2), "{st}");
    assert_eq!(o.iter().map(|o| o["in_words"].as_str().unwrap()).collect::<Vec<_>>(), ["Part turned about Y 0°", "Part turned about Y 60°"]);
    assert!(drag(&o[1]) < 0.9 * drag(&o[0]), "a plate turned away from the wind has less drag: {st}");
    // five iterations are too few to tell where the flow ends, so neither has settled
    assert!(o.iter().all(|o| o["still_changing"].as_array().is_some_and(|v| v.contains(&json!("Drag force")))), "{st}");
    // each angle has a frontal area of its own: the force says more than the coefficient
    assert_eq!(st["goals"], json!(["Drag force", "Drag coefficient"]), "{st}");
    // the case is as it was, and the run of it as it was is its own
    assert_eq!(s.case, was);
    assert_eq!(runs(&mut s), [(1, String::new()), (2, "Part turned about Y 60°".to_string())]);
    assert_eq!(ok(&mut s, "report.get", json!({}))["from_run"]["run"], 1, "the case shows the answer it has, not a variant's");
    // what the checks go by is kept with each
    assert!((1..=2).all(|run| s.output_dir().join(format!("runs/{run:03}/checks.json")).is_file()));

    // one more value: only that one is run, and what the case has is there from the start (but for a
    // part that is still to be turned: that the run is of the same shape is seen when its turn comes)
    let started = ok(&mut s, "study.start", turns(&[0.0, 30.0, 60.0]));
    let at_once = ok(&mut s, "study.status", json!({}));
    assert_eq!((&started["variants"], &started["to_run"], &at_once["done"]), (&json!(3), &json!(1), &json!(1)), "{started}");
    assert_eq!((&at_once["outcomes"][0]["in_words"], &at_once["outcomes"][0]["run"]), (&json!("Part turned about Y 0°"), &json!(1)), "{at_once}");
    let st = ended(&mut s);
    let o = of(&st);
    assert_eq!(o.iter().map(|o| (o["run"].as_u64().unwrap(), o["from_before"] == true)).collect::<Vec<_>>(), [(1, true), (3, false), (2, true)], "{st}");
    let d: Vec<f64> = o.iter().map(drag).collect();
    let already = |plan: &Value| plan["variants"].as_array().unwrap().iter().map(|v| v["already_run"].as_u64()).collect::<Vec<_>>();
    let plan = ok(&mut s, "study.plan", turns(&[0.0, 30.0, 45.0]));
    assert_eq!((&plan["to_run"], already(&plan)), (&json!(1), vec![Some(1), Some(3), None]), "{plan}");
    // a file written since may hold another part: only one that has not been written is known to be the same
    write_box(&stl, [0.4, 2.0, 2.0]);
    let plan = ok(&mut s, "study.plan", turns(&[0.0, 30.0, 45.0]));
    assert_eq!((&plan["to_run"], already(&plan)), (&json!(2), vec![Some(1), None, None]), "{plan}");

    // opened later the case has the study and its runs
    let mut t = session(&dir);
    ok(&mut t, "case.open", json!({ "path": file }));
    let st = ok(&mut t, "study.status", json!({}));
    assert_eq!((&st["name"], &st["state"]), (&json!("Angles"), &json!("finished")), "{st}");
    // a number read from a file may differ in its last digit
    assert!(of(&st).len() == 3 && of(&st).iter().zip(&d).all(|(o, d)| (drag(o) - d).abs() < 1e-12 * d.abs()), "{st}");
    assert_eq!(ok(&mut t, "report.get", json!({}))["from_run"]["run"], 1);
    // its flow is of that run as well, not of the study's last one
    assert_eq!(t.runs_newest_first().iter().map(|r| r.0).collect::<Vec<_>>(), [1, 3, 2]);
    assert_eq!(ok(&mut t, "results.open", json!({}))["opened"]["run"], 1);
    ok(&mut t, "results.close", json!({}));
    // the case takes the set-up of the one at 30 degrees, whose run is its own from then on
    ok(&mut t, "version.restore", json!({"name": "run 3"}));
    assert_eq!(t.case.tunnel.parts[0].placement.rotate[1], 30.0);
    assert_eq!(runs(&mut t)[2], (3, String::new()));
    assert_eq!(ok(&mut t, "report.get", json!({}))["from_run"]["run"], 3);
    assert_eq!(ok(&mut t, "advice.list", json!({}))["run_checked"], true);
    ok(&mut t, "run.start", json!({}));
    let r = ok(&mut t, "run.status", json!({"wait_s": 120, "until_end": true}));
    assert_eq!((&r["before"]["compared_with_run"], &r["before"]["changed"]), (&json!(3), &json!([])), "{}", r["before"]);

    // another case has no study
    ok(&mut t, "case.new", json!({}));
    assert!(refused(&mut t, "study.status", json!({})).contains("no study"));
    let _ = std::fs::remove_dir_all(&dir);
}

/// The values of a run that is there already are taken for a variant only when they were worked out as the case works them out
/// now: after a point that a report reads at was moved, they are read again from what the run saved.
#[test]
fn values_from_before_a_point_was_moved_are_read_again() {
    let dir = tmp("moved-point");
    let stl = dir.join("plate.stl");
    write_box(&stl, [0.4, 2.0, 2.0]);
    let mut s = session(&dir);
    set_up(&mut s, &stl);
    ok(&mut s, "derived_part.add", json!({"part": {"name": "Point", "shape": {"type": "point", "at": [-4.0, 0.0, 0.0]}}}));
    ok(&mut s, "report.add", json!({"report": {"name": "Speed there", "type": "probe", "at_part": "Point", "quantity": "speed"}}));
    let turns = || json!({"parameters": [{"key": "Part/rotate.y", "values": [0.0, 60.0]}], "name": "Angles"});
    let runs_and_speeds = |st: &Value| -> Vec<(u64, f64)> {
        let of = |o: &Value| (o["run"].as_u64().unwrap(), o["goals"]["Speed there"].as_f64().unwrap_or_else(|| panic!("no speed: {o}")));
        st["outcomes"].as_array().unwrap().iter().map(of).collect()
    };
    let already = |s: &mut Session| -> Vec<Option<u64>> { ok(s, "study.plan", turns())["variants"].as_array().unwrap().iter().map(|v| v["already_run"].as_u64()).collect() };
    let move_to = |s: &mut Session, x: f64| ok(s, "object.patch", json!({"kind": "derived_part", "name": "Point", "path": "/shape/at/0", "value": x}));

    ok(&mut s, "case.save", json!({ "path": dir.join("plate.fluidcraft.toml") }));
    let before = runs_and_speeds(&study(&mut s, turns()));
    assert_eq!((before.iter().map(|r| r.0).collect::<Vec<_>>(), already(&mut s)), (vec![1, 2], vec![Some(1), Some(2)]));
    // the checks of the run are of its flow, wherever the point is: also in the case opened again
    let mut later = session(&dir);
    ok(&mut later, "case.open", json!({ "path": dir.join("plate.fluidcraft.toml") }));
    let checked = |s: &mut Session| ok(s, "advice.list", json!({}))["run_checked"].clone();
    assert_eq!(checked(&mut later), true);
    move_to(&mut later, 0.6);
    assert_eq!(checked(&mut later), true);
    // from in front of the plate to behind it, where the air is slow
    move_to(&mut s, 0.6);
    assert_eq!(already(&mut s), [Some(1), Some(2)]);
    // (the drag of the run is what it was: the case still has that answer)
    assert_eq!(fluidcraft_api::runs::as_now(&s).map(|r| r.run), Some(1));
    let after = runs_and_speeds(&study(&mut s, turns()));
    assert_eq!(after.iter().map(|r| r.0).collect::<Vec<_>>(), [1, 2]);
    assert!(after[0].1 < 0.7 * before[0].1, "{before:?}, then {after:?}");
    // back where it was, they have the values they had
    move_to(&mut s, -4.0);
    assert_eq!((runs_and_speeds(&study(&mut s, turns())), runs(&mut s).len()), (before, 2));
    let _ = std::fs::remove_dir_all(&dir);
}

/// A report that is added when the study is done gets its values from what the runs saved, and none of them is made again: the
/// values are those of a study that had the report from its start. So does one that was changed since. Means over some time are
/// not in the flow that a run ended with.
#[test]
fn a_report_added_after_a_study_is_read_from_its_runs() {
    let dir = tmp("added");
    let (stl, file) = (dir.join("plate.stl"), dir.join("plate.fluidcraft.toml"));
    write_box(&stl, [0.4, 2.0, 2.0]);
    let speeds = || json!({"parameters": [{"key": "speed", "values": [1, 2]}], "name": "Speeds"});
    let add = |s: &mut Session| {
        for r in [
            json!({"name": "Friction", "type": "force", "direction": [1.0, 0.0, 0.0], "part": "shear"}),
            json!({"name": "Loss", "type": "pressure_drop", "from": ["Inlet"], "to": ["Outlet"]}),
            json!({"name": "Speed there", "type": "probe", "at": [0.7, 0.3, 0.1], "quantity": "speed"}),
            json!({"name": "Loss of 1 m/s", "type": "expression", "expression": "${Loss} / 0.5"}),
        ] {
            ok(s, "report.add", json!({ "report": r }));
        }
    };
    let names = ["Drag force", "Friction", "Loss", "Speed there", "Loss of 1 m/s"];
    let values = |st: &Value| -> Vec<[f64; 5]> {
        let of = |o: &Value| names.map(|n| o["goals"][n].as_f64().unwrap_or_else(|| panic!("no {n}: {o}")));
        st["outcomes"].as_array().unwrap().iter().map(of).collect()
    };
    let numbers = |s: &mut Session| runs(s).iter().map(|r| r.0).collect::<Vec<_>>();
    let alike = |a: &[[f64; 5]], b: &[[f64; 5]]| a.iter().flatten().zip(b.iter().flatten()).all(|(x, y)| (x - y).abs() <= 2e-5 * y.abs());

    // what a study gives that had them from its start
    let mut whole = session(&dir.join("whole"));
    set_up(&mut whole, &stl);
    add(&mut whole);
    let with_them = study(&mut whole, speeds());
    let from_the_start = values(&with_them);

    let mut s = session(&dir);
    set_up(&mut s, &stl);
    ok(&mut s, "case.save", json!({ "path": file }));
    assert_eq!(study(&mut s, speeds())["reports_since"], Value::Null);
    // another day, in the case opened again
    let mut t = session(&dir);
    ok(&mut t, "case.open", json!({ "path": file }));
    add(&mut t);
    let st = ok(&mut t, "study.status", json!({}));
    assert_eq!(st["reports_since"], json!({"added": names[1..], "changed": [], "runs_to_make": 0}));
    // (what gives its runs more time is said first)
    let next = st["next"].as_str().unwrap();
    assert!(next.contains("\"Maximum steps\" ended at 5 iterations") && next.ends_with("and \"Loss of 1 m/s\" too, from the runs there are"), "{next}");
    let plan = ok(&mut t, "study.plan", speeds());
    assert_eq!((&plan["to_run"], &plan["variants"][0]["already_run"], &plan["variants"][1]["already_run"]), (&json!(0), &json!(1), &json!(2)), "{plan}");
    let st = study(&mut t, speeds());
    assert!(alike(&values(&st), &from_the_start), "{:?}, and with them from the start {from_the_start:?}", values(&st));
    assert_eq!((numbers(&mut t), &st["reports_since"], &st["outcomes"][1]["from_before"]), (vec![1, 2], &Value::Null, &json!(true)));
    // (five iterations tell nothing yet, of these as of the others)
    let not_final = |st: &Value| st["outcomes"][0]["still_changing"].clone();
    assert_eq!(not_final(&st), not_final(&with_them));
    assert!(not_final(&st).as_array().unwrap().contains(&json!("Friction")), "{st}");

    // a point that was moved since is told, and read where it is now: here, and in the case opened again
    ok(&mut t, "object.patch", json!({"kind": "report", "name": "Speed there", "path": "/at/0", "value": -3.0}));
    let now = ok(&mut t, "study.status", json!({}));
    assert_eq!((&now["changed_since"], &now["reports_since"]), (&json!([]), &json!({"added": [], "changed": ["Speed there"], "runs_to_make": 0})));
    assert!(now["next"].as_str().unwrap().ends_with("gives the values of \"Speed there\" as it is now, from the runs there are"), "{now}");
    let again = study(&mut t, speeds());
    let moved = values(&again);
    assert!(moved[0][3] > 1.3 * from_the_start[0][3] && moved[0][2] == values(&st)[0][2], "{moved:?}, {from_the_start:?}");
    ok(&mut t, "case.save", json!({}));
    let mut u = session(&dir);
    ok(&mut u, "case.open", json!({ "path": file }));
    let st = ok(&mut u, "study.status", json!({}));
    assert_eq!((&again["reports_since"], &st["reports_since"], values(&st), numbers(&mut u)), (&Value::Null, &Value::Null, moved, vec![1, 2]));

    // a mean over the iterations is not in what a run saved at its end
    ok(&mut u, "report.add", json!({"report": {"name": "Mean loss", "type": "statistic", "of": "Loss", "statistic": "mean"}}));
    let st = ok(&mut u, "study.status", json!({}));
    assert_eq!(st["reports_since"], json!({"added": ["Mean loss"], "changed": [], "runs_to_make": 2}));
    assert_eq!(ok(&mut u, "study.plan", speeds())["to_run"], 2);
    let _ = std::fs::remove_dir_all(&dir);
}

/// A mesh made elsewhere is written to the same file again, and a table that an inlet follows is read again with other numbers:
/// the case names what it did, and holds something else. Runs from before are not taken then, and the next one says what is new.
#[test]
fn files_that_hold_something_else_make_other_runs() {
    use fluidcraft_mesh::{block::BlockMesh, foam, PatchKind};
    let dir = tmp("same-name");
    let (mesh, ramp) = (dir.join("channel"), dir.join("ramp.csv"));
    let make_mesh = |high: f64| {
        let block = BlockMesh::new([8, 4, 4], [0.0; 3], [4.0, high, 1.0]);
        let sides = fluidcraft_case::setup::DOMAIN_SURFACES.iter().enumerate();
        foam::write(&mesh, &sides.fold(block, |b, (i, n)| b.side(i, n, PatchKind::Patch)).build().unwrap()).unwrap();
    };
    make_mesh(1.0);
    let mut s = session(&dir);
    ok(&mut s, "case.new", json!({}));
    ok(&mut s, "mesh.add", json!({"mesh": {"name": "Channel", "type": "polyhedral", "source": "file", "path": mesh}}));
    ok(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "laminar"}}));
    ok(&mut s, "solver.use_mesh", json!({"mesh": "Channel"}));
    ok(&mut s, "physics.set", json!({"name": "Fluid", "time": "steady", "turbulence": "laminar"}));
    ok(&mut s, "boundary.set", json!({"region": "Tunnel", "name": "Tunnel sides", "kind": {"type": "wall", "slip": false}}));
    ok(&mut s, "object.set", json!({"kind": "stop", "name": "Maximum steps", "object": {"name": "Maximum steps", "type": "steps", "steps": 5}}));
    ok(&mut s, "report.add", json!({"report": {"name": "Pressure drop", "type": "pressure_drop", "from": ["Inlet"], "to": ["Outlet"]}}));
    ok(&mut s, "case.save", json!({ "path": dir.join("channel.fluidcraft.toml") }));

    let thick = || json!({"parameters": [{"key": "nu", "values": [0.01, 0.02]}], "name": "Thicker"});
    let already = |s: &mut Session| -> Vec<Option<u64>> { ok(s, "study.plan", thick())["variants"].as_array().unwrap().iter().map(|v| v["already_run"].as_u64()).collect() };
    let runs = |st: &Value| -> Vec<u64> { st["outcomes"].as_array().unwrap().iter().map(|o| o["run"].as_u64().unwrap()).collect() };
    // what was changed from run `with` to run `run`
    let changed = |s: &Session, run: u32, with: u32| -> Vec<String> {
        let (lines, _) = fluidcraft_api::runs::table(s, Some(with), None);
        let line = lines.iter().find(|l| l.run == run).unwrap();
        line.beside.as_ref().unwrap().changed.iter().map(|c| c.text()).collect()
    };
    assert_eq!((runs(&study(&mut s, thick())), already(&mut s)), (vec![1, 2], vec![Some(1), Some(2)]));
    make_mesh(0.5);
    assert_eq!(already(&mut s), [None, None]);
    assert_eq!(runs(&study(&mut s, thick())), [3, 4]);
    assert_eq!(changed(&s, 3, 1), ["Mesh \"channel\": other contents than before, under the same name"]);
    // the mesh of before again
    make_mesh(1.0);
    assert_eq!(already(&mut s), [Some(1), Some(2)]);

    let numbers = |u: f64| std::fs::write(&ramp, format!("t [s],U [m/s]\n0,{u}\n2,{u}\n")).unwrap();
    numbers(3.0);
    ok(&mut s, "table.import", json!({"path": ramp, "name": "Ramp"}));
    ok(&mut s, "boundary.table", json!({"region": "Tunnel", "name": "Inlet", "quantity": "speed", "table": {"name": "Ramp", "time": "t", "value": "U"}}));
    assert_eq!((runs(&study(&mut s, thick())), already(&mut s)), (vec![5, 6], vec![Some(5), Some(6)]));
    numbers(4.0);
    // (the case has the numbers it read, until it reads them again)
    assert_eq!(already(&mut s), [Some(5), Some(6)]);
    ok(&mut s, "table.reload", json!({"name": "Ramp"}));
    assert_eq!(already(&mut s), [None, None]);
    assert_eq!(runs(&study(&mut s, thick())), [7, 8]);
    assert_eq!(changed(&s, 7, 5), ["Table \"Ramp\": other contents than before, under the same name"]);
    let _ = std::fs::remove_dir_all(&dir);
}

/// The values of a study are of the case as it was when it ran. One that was changed since says so, for as long as it is,
/// but not for what the study varies itself.
#[test]
fn what_was_changed_since_a_study_is_told() {
    let dir = tmp("since");
    let (stl, file) = (dir.join("plate.stl"), dir.join("plate.fluidcraft.toml"));
    write_box(&stl, [0.4, 2.0, 2.0]);
    let mut s = session(&dir);
    set_up(&mut s, &stl);
    ok(&mut s, "case.save", json!({ "path": file }));
    let since = |s: &mut Session| -> Vec<String> {
        let st = ok(s, "study.status", json!({}));
        st["changed_since"].as_array().unwrap().iter().map(|c| c.as_str().unwrap().to_string()).collect()
    };
    study(&mut s, json!({"parameters": [{"key": "speed", "values": [1, 2]}], "name": "Speeds"}));
    // the speed is what it varies, and how long a run goes at most does not make another case of it
    let turn = |s: &mut Session, by: f64| ok(s, "part.set", json!({"name": "Part", "placement": {"rotate": [0.0, by, 0.0]}}));
    let most = |s: &mut Session, n: usize| ok(s, "object.patch", json!({"kind": "stop", "name": "Maximum steps", "path": "/steps", "value": n}));
    ok(&mut s, "case.set", json!({"speed": 3.0}));
    most(&mut s, 50);
    assert_eq!(since(&mut s), [""; 0]);
    most(&mut s, 5);
    // the air, and how the part stands
    ok(&mut s, "case.set", json!({"nu": 0.02}));
    assert_eq!(since(&mut s), ["Viscosity of material \"Air\" 0.01225 → 0.0245 Pa·s"]);
    ok(&mut s, "case.set", json!({"nu": 0.01}));
    turn(&mut s, 30.0);
    assert_eq!(since(&mut s), ["Part \"Part\" turned about Y 0° → 30°"]);
    // the case opened again has the same to say, and so does the page of the study
    ok(&mut s, "case.save", json!({}));
    let mut t = session(&dir);
    ok(&mut t, "case.open", json!({ "path": file }));
    assert_eq!(since(&mut t), ["Part \"Part\" turned about Y 0° → 30°"]);
    let page = |s: &mut Session| std::fs::read_to_string(ok(s, "study.report", json!({}))["wrote"].as_str().unwrap()).unwrap();
    assert!(page(&mut t).contains("Changed since: Part &quot;Part&quot; turned about Y 0° → 30°."), "{}", page(&mut t));
    turn(&mut s, 0.0);
    assert_eq!((since(&mut s), page(&mut s).contains("Changed since")), (vec![], false));

    // a study of how the part stands, in a case where it stands otherwise than in any of them
    let turns = json!({"parameters": [{"key": "Part/rotate.y", "values": [20, 40]}], "name": "Angles"});
    study(&mut s, turns);
    turn(&mut s, 10.0);
    assert_eq!(since(&mut s), [""; 0]);
    // its file was written again: what shape the part had then is not known without making it
    std::thread::sleep(std::time::Duration::from_millis(20));
    write_box(&stl, [0.4, 1.0, 2.0]);
    assert_eq!(since(&mut s), ["File \"plate.stl\" written again"]);
    let _ = std::fs::remove_dir_all(&dir);
}

/// A study of several designs of a part on cells larger than Final's says what tells the best of them: such cells can
/// turn two designs round. One of the speed has none to pick.
#[test]
fn a_study_of_designs_says_what_tells_the_best() {
    let dir = tmp("designs");
    let files = [0.4, 0.5].map(|x| {
        let file = dir.join(format!("plate-{x}.stl"));
        write_box(&file, [x, 2.0, 2.0]);
        file
    });
    let mut s = session(&dir);
    ok(&mut s, "template.apply", json!({"inputs": {"template": "wind_tunnel", "part": files[0], "speed": 1.0, "scale": 1.0}}));
    let mut told = |level: &str, key: &str, values: Value| {
        ok(&mut s, "case.level", json!({ "level": level }));
        ok(&mut s, "study.start", json!({"parameters": [{"key": key, "values": values}]}));
        let st = ok(&mut s, "study.status", json!({}));
        ok(&mut s, "study.stop", json!({}));
        st["to_pick_one"].clone()
    };
    let at_draft = told("draft", "Part/file", json!(files));
    assert!(at_draft.as_str().is_some_and(|t| t.contains("at Final")), "{at_draft}");
    assert_eq!((told("final", "Part/file", json!(files)), told("draft", "speed", json!([1.0, 2.0]))), (Value::Null, Value::Null));
    let _ = std::fs::remove_dir_all(&dir);
}

/// How long is left follows how fast the runs go: the one that runs tells until one is done.
#[test]
fn the_time_left_follows_the_runs() {
    let variants = ["V01", "V02", "V03"].map(|id| Variant { id: id.into(), values: vec![] }).to_vec();
    let mut p = StudyProgress { variants, state: "running".into(), current: Some(0), expected: vec![Some((100.0, 200.0)); 3], ..Default::default() };
    assert_eq!(p.left(None), Some((300.0, 600.0)));
    let at = |step, seconds| Some(Now { step, from: 0, last: Some(100), seconds });
    // the first steps have the time the mesh took in them
    assert_eq!(p.left(at(5, 20.0)), Some((280.0, 580.0)));
    // half of the steps in a quarter of the time: twice as fast as expected
    assert_eq!(p.left(at(50, 50.0)), Some((100.0, 250.0)));
    // and so it is for one that goes on from step 40 and has done half of the 60 it has left
    let on = Now { step: 70, from: 40, last: Some(100), seconds: 50.0 };
    assert_eq!((on.part(), p.left(Some(on))), (0.5, Some((100.0, 250.0))));
    // one ended after 80 of its 200 s, so the others are taken to do that as well
    p.outcomes = vec![Outcome { id: "V01".into(), state: "finished".into(), seconds: Some(80.0), ..Default::default() }];
    p.current = Some(1);
    assert_eq!(p.left(at(50, 30.0)), Some((130.0, 130.0)));
    // the second takes longer than that: its steps can last for 60 s more, and the third is still to come
    assert_eq!(p.left(at(60, 90.0)), Some((80.0, 140.0)));
    p.outcomes.push(Outcome { id: "V02".into(), state: "finished".into(), seconds: Some(80.0), ..Default::default() });
    p.current = Some(2);
    let last = p.left(at(60, 90.0));
    assert_eq!((last, time_words(last.unwrap())), (Some((0.0, 60.0)), "at most 60 s".to_string()));
    assert_eq!(p.left(at(100, 90.0)), None, "it can end at any moment");
}

/// A case made after another one ran shows the run that its study made of it as it is, and nothing of
/// the other's.
#[test]
fn a_case_made_after_another_ran_shows_its_own() {
    let dir = tmp("after");
    let stl = dir.join("plate.stl");
    write_box(&stl, [0.4, 2.0, 2.0]);
    for d in ["first", "second"] {
        std::fs::create_dir_all(dir.join(d)).unwrap();
    }
    let mut s = session(&dir);
    set_up(&mut s, &stl);
    ok(&mut s, "case.save", json!({"path": dir.join("first/plate.fluidcraft.toml")}));
    ok(&mut s, "run.start", json!({}));
    ok(&mut s, "run.status", json!({"wait_s": 120, "until_end": true}));
    assert!(s.run_dir.is_some());

    set_up(&mut s, &stl);
    assert!(s.run_dir.is_none() && s.newest_run().is_none());
    ok(&mut s, "case.save", json!({"path": dir.join("second/plate.fluidcraft.toml")}));
    let st = study(&mut s, json!({"parameters": [{"key": "speed", "values": [2, 1]}]}));
    let now = ok(&mut s, "report.get", json!({}));
    let (its, studys) = (now["reports"]["Drag force"]["latest"].as_f64().unwrap(), drag(&st["outcomes"][1]));
    assert!(now["from_run"]["run"] == 2 && (its / studys - 1.0).abs() < 1e-9, "{now} {st}");
    let _ = std::fs::remove_dir_all(&dir);
}

/// A case that has no file yet: the study's runs go where its others go, and with the case when it
/// is saved. The file of a part is one more thing to vary.
#[test]
fn a_study_before_the_case_is_saved() {
    let dir = tmp("unsaved");
    let (a, b) = (dir.join("plate.stl"), dir.join("small.stl"));
    write_box(&a, [0.4, 2.0, 2.0]);
    write_box(&b, [0.4, 1.4, 1.4]);
    let mut s = session(&dir);
    set_up(&mut s, &a);
    let st = study(&mut s, json!({"parameters": [{"key": "Part/file", "values": [a, b]}], "worst": {"Drag force": "max"}}));
    let o = st["outcomes"].as_array().unwrap();
    assert_eq!(o[1]["in_words"], "Part from file small.stl");
    assert!(drag(&o[1]) < 0.8 * drag(&o[0]), "{st}");
    assert!(o.iter().all(|o| Path::new(o["folder"].as_str().unwrap()).starts_with(dir.join("Documents"))), "{st}");
    assert_eq!(s.case.tunnel.stl, a);
    assert_eq!(runs(&mut s).len(), 2);
    // a page that is asked for without a path is beside those runs
    let page = ok(&mut s, "study.report", json!({}));
    let page = Path::new(page["wrote"].as_str().unwrap());
    assert!(page.starts_with(dir.join("Documents")) && page.is_file(), "{page:?}");

    let file = dir.join("plate.fluidcraft.toml");
    ok(&mut s, "case.save", json!({ "path": file }));
    let mut t = session(&dir);
    ok(&mut t, "case.open", json!({ "path": file }));
    assert_eq!(runs(&mut t), [(1, String::new()), (2, "Part from file small.stl".to_string())]);
    let st = ok(&mut t, "study.status", json!({}));
    assert_eq!((&st["done"], &st["outcomes"][1]["run"]), (&json!(2), &json!(2)));
    // a study of load cases names the one that governs
    let page = dir.join("study.html");
    ok(&mut t, "study.report", json!({ "path": page }));
    let text = std::fs::read_to_string(&page).unwrap();
    assert!(text.contains("Governing variant: V01") && text.contains("Part from file small.stl"), "{text}");
    let _ = std::fs::remove_dir_all(&dir);
}
