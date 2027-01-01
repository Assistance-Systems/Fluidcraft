// SPDX-License-Identifier: AGPL-3.0-or-later
//! Restart files through the commands: runs save them as run.autosave says and when they end,
//! and run.resume continues a run from the newest one, as a new run that picks up at the saved
//! step, giving the same numbers as a run that never stopped: until its stopping criteria say so, or
//! for as many steps as asked.

use fluidcraft_api::{execute, Session};
use serde_json::{json, Value};

fn ball(dir: &std::path::Path, steps: u64) -> Session {
    let _ = std::fs::remove_dir_all(dir);
    std::fs::create_dir_all(dir).unwrap();
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 2)).unwrap();
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    execute(&mut s, "case.set", json!({"speed": 1.0, "out": dir.join("out")})).unwrap();
    execute(&mut s, "mesh.add", json!({"mesh": {"name": "Block", "type": "polyhedral", "source": "block", "cells": [10, 5, 5]}})).unwrap();
    execute(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "k_omega_sst"}})).unwrap();
    execute(&mut s, "solver.use_mesh", json!({"mesh": "Block"})).unwrap();
    execute(&mut s, "physics.set", json!({"name": "Fluid", "time": "steady", "turbulence": "k_omega_sst"})).unwrap();
    execute(&mut s, "stopping.add", json!({"criterion": {"name": "Limit", "type": "steps", "steps": steps}})).unwrap();
    s
}

fn run(s: &mut Session, cmd: &str, p: Value) -> Value {
    execute(s, cmd, p).unwrap();
    let st = execute(s, "run.status", json!({"wait_s": 300, "until_end": true})).unwrap().json;
    assert!(st["state"] == "finished" || st["state"] == "stopped", "{st}");
    execute(s, "results.get", json!({"samples": true, "max_rows": 1000})).unwrap().json
}

/// The solver's fields in a run's restart file of `step`.
fn fields(g: &Value, step: u64) -> Vec<Vec<f64>> {
    let dir = std::path::PathBuf::from(g["folder"].as_str().unwrap()).join("restart");
    let (info, r) = fluidcraft_case::restart::open(&fluidcraft_case::restart::RestartDir::new(dir, 1).path_for(step)).unwrap();
    assert_eq!(info.step, step);
    ["flow/u0", "flow/u1", "flow/p", "flow/k", "flow/omega", "flow/nut", "flow/flux"].iter().map(|n| r.f64s(n).unwrap_or_else(|e| panic!("{n}: {e}"))).collect()
}

#[test]
fn a_finite_volume_run_continues_from_its_restart_file_as_if_it_had_not_stopped() {
    let base = std::env::temp_dir().join(format!("fluidcraft-api-restart-{}", std::process::id()));
    // the run that never stops: 16 iterations
    let mut a = ball(&base.join("a"), 16);
    let r = execute(&mut a, "run.autosave", json!({"every_steps": 4, "every_minutes": 0, "keep": 2})).unwrap().json;
    assert_eq!(r["in_words"], "every 4 steps, keeping the last 2", "{r}");
    let ga = run(&mut a, "run.start", json!({}));
    let restarts = ga["manifest"]["restarts"].as_array().unwrap();
    // saved as it went and at the end; the newest two kept
    assert_eq!(restarts.len(), 2, "{ga}");
    assert_eq!(restarts[1]["step"], 16, "{ga}");

    // the same case stopped after 8 iterations, then continued to 16
    let mut b = ball(&base.join("b"), 8);
    execute(&mut b, "run.autosave", json!({"every_steps": 4, "every_minutes": 0, "keep": 2})).unwrap();
    run(&mut b, "run.start", json!({}));
    assert!(execute(&mut b, "run.resume", json!({"run": 7})).is_err());
    // run it for longer: a later step limit in place of the first
    execute(&mut b, "stopping.enable", json!({"name": "Limit", "enabled": false})).unwrap();
    execute(&mut b, "stopping.add", json!({"criterion": {"name": "Longer", "type": "steps", "steps": 16}})).unwrap();
    let r = execute(&mut b, "run.resume", json!({})).unwrap().json;
    assert_eq!(r["step"], 8, "{r}");
    let st = execute(&mut b, "run.status", json!({"wait_s": 300, "until_end": true})).unwrap().json;
    // (the time left is told from the iterations of this run: it counted those of the first run as well)
    assert_eq!((&st["step"], &st["went_on_from_step"]), (&json!(16), &json!(8)), "{st}");
    let gb = execute(&mut b, "results.get", json!({"samples": true, "max_rows": 1000})).unwrap().json;
    assert_eq!(gb["manifest"]["run"], 2);
    assert_eq!(gb["manifest"]["steps"], 16);
    assert!(gb["manifest"]["resumed_from"].as_str().unwrap().contains("restart-0000000008"), "{gb}");
    let first = gb["rows"][0][0].as_f64().unwrap();
    assert!(first > 8.0, "the continuation starts after the saved step: {gb}");
    // after 16 iterations: the same flow, to the last bit
    let (fa, fb) = (fields(&ga, 16), fields(&gb, 16));
    for (k, (x, y)) in fa.iter().zip(&fb).enumerate() {
        assert!(x.iter().zip(y).all(|(p, q)| p.to_bits() == q.to_bits()), "field {k} differs after the restart");
    }
    // and the same residuals, normalised by the first run's first 5 iterations: the curves go on
    let residuals = |g: &Value| fluidcraft_case::results::read_residuals(std::path::Path::new(g["folder"].as_str().unwrap())).unwrap();
    let (ra, rb) = (residuals(&ga), residuals(&gb));
    assert_eq!(rb.first().map(|l| l.step), Some(9), "{rb:?}");
    assert_eq!(rb, ra[8..], "the continued run's residuals, in each normalisation, are the unbroken run's");
    std::fs::remove_dir_all(&base).ok();
}

/// A run in time whose time step follows the flow goes on with the step it had come to, and gives the times and forces
/// of the run that never stopped. (It used to begin again with the first step of all: far too long a one where the
/// flow had made it shorter.)
#[test]
fn a_run_whose_time_step_follows_the_flow_goes_on_with_the_step_it_had_come_to() {
    let base = std::env::temp_dir().join(format!("fluidcraft-api-restart-dt-{}", std::process::id()));
    let make = |name: &str, steps: u64| {
        let mut s = ball(&base.join(name), steps);
        execute(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "transient", "turbulence": "k_omega_sst"}})).unwrap();
        execute(&mut s, "physics.set", json!({"name": "Fluid", "time": "transient", "turbulence": "k_omega_sst"})).unwrap();
        // the first step is ten times what the Courant number allows
        execute(&mut s, "value.set", json!({"node": "physics/Fluid", "field": "time_step", "value": 1.0})).unwrap();
        execute(&mut s, "value.set", json!({"node": "physics/Fluid", "field": "time_stepping", "value": {"type": "adaptive", "target_max_courant": 0.5}})).unwrap();
        execute(&mut s, "run.autosave", json!({"every_steps": 4, "every_minutes": 0, "keep": 2})).unwrap();
        s
    };
    let ga = run(&mut make("a", 8), "run.start", json!({}));
    let mut b = make("b", 4);
    run(&mut b, "run.start", json!({}));
    execute(&mut b, "stopping.enable", json!({"name": "Limit", "enabled": false})).unwrap();
    execute(&mut b, "stopping.add", json!({"criterion": {"name": "Longer", "type": "steps", "steps": 8}})).unwrap();
    let gb = run(&mut b, "run.resume", json!({}));
    let rows = |g: &Value| g["rows"].as_array().unwrap().clone();
    let (ra, rb) = (rows(&ga), rows(&gb));
    let first = ra[0][1].as_f64().unwrap();
    assert!((first - 1.0).abs() < 1e-12 && ra[7][1].as_f64().unwrap() < 4.0, "the time step follows the flow: {ga}");
    assert_eq!(rb, ra[4..], "steps 5 to 8, as in the run that never stopped");
    std::fs::remove_dir_all(&base).ok();
}

/// A run that goes on has the particles that were in the flow, their paths so far and the force they put on the
/// flow, and gives what the run that never stopped gives. (They used to be gone, without a word.)
#[test]
fn a_run_goes_on_with_its_particles() {
    let base = std::env::temp_dir().join(format!("fluidcraft-api-restart-particles-{}", std::process::id()));
    for time in ["transient", "steady"] {
        let make = |name: &str, steps: u64| {
            let mut s = ball(&base.join(format!("{time}-{name}")), steps);
            execute(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": time, "turbulence": "k_omega_sst"}})).unwrap();
            execute(&mut s, "physics.set", json!({"name": "Fluid", "time": time, "turbulence": "k_omega_sst"})).unwrap();
            if time == "transient" {
                execute(&mut s, "value.set", json!({"node": "physics/Fluid", "field": "time_step", "value": 0.05})).unwrap();
            }
            // a steady run tracks them every third iteration: the last time before the stop is two back
            execute(&mut s, "particles.set", json!({"physics": "Fluid", "particles": {"coupling": "two_way", "coupling_every": 3}})).unwrap();
            let nozzle = json!({"type": "cone", "position": [-1.0, 0.0, 0.0], "direction": [1.0, 0.2, 0.0], "half_angle": 0.5, "speed": 2.0});
            let size = json!({"type": "rosin_rammler", "size": 3e-4, "spread": 3.0});
            execute(&mut s, "injector.add", json!({"injector": {"name": "Grit", "shape": nozzle, "density": 2650.0, "diameter": size, "mass_flow": 5.0, "parcels": 20}})).unwrap();
            execute(&mut s, "run.autosave", json!({"every_steps": 5, "every_minutes": 0, "keep": 2})).unwrap();
            s
        };
        let ga = run(&mut make("a", 10), "run.start", json!({}));
        let mut b = make("b", 5);
        let before = run(&mut b, "run.start", json!({}));
        execute(&mut b, "stopping.enable", json!({"name": "Limit", "enabled": false})).unwrap();
        execute(&mut b, "stopping.add", json!({"criterion": {"name": "Longer", "type": "steps", "steps": 10}})).unwrap();
        let gb = run(&mut b, "run.resume", json!({}));
        let particles =
            |g: &Value| -> Value { serde_json::from_slice(&std::fs::read(std::path::Path::new(g["folder"].as_str().unwrap()).join("particles.json")).unwrap()).unwrap() };
        let released = |g: &Value| particles(g)["fates"]["injected"]["parcels"].as_u64().unwrap();
        assert_eq!((released(&before), released(&ga)), if time == "transient" { (100, 200) } else { (20, 20) });
        assert!(particles(&ga) == particles(&gb), "{time}: the particles are not those of the run that never stopped");
        let (fa, fb) = (fields(&ga, 10), fields(&gb, 10));
        assert!(fa == fb, "{time}: the flow is not that of the run that never stopped");
        // the flow has felt them
        let mut without = make("c", 10);
        execute(&mut without, "particles.set", json!({"physics": "Fluid", "particles": null})).unwrap();
        assert!(fields(&run(&mut without, "run.start", json!({})), 10) != fa, "{time}: nothing to see here");
    }
    std::fs::remove_dir_all(&base).ok();
}

/// A damaged newest file (a bad disk, a power cut) costs the steps after the one before it, and the
/// answer says so: the run starts from an earlier step than the last one saved.
#[test]
fn continuing_past_a_damaged_restart_file_names_it() {
    let base = std::env::temp_dir().join(format!("fluidcraft-api-restart-damaged-{}", std::process::id()));
    let mut s = ball(&base, 4);
    execute(&mut s, "run.autosave", json!({"every_steps": 2, "every_minutes": 0, "keep": 2})).unwrap();
    let g = run(&mut s, "run.start", json!({}));
    let newest = fluidcraft_case::restart::RestartDir::new(std::path::PathBuf::from(g["folder"].as_str().unwrap()).join("restart"), 1).path_for(4);
    let whole = std::fs::read(&newest).unwrap();
    std::fs::write(&newest, &whole[..whole.len() / 2]).unwrap();
    let r = execute(&mut s, "run.resume", json!({})).unwrap().json;
    assert_eq!(r["step"], 2, "{r}");
    let damaged = r["damaged_restart_files"].as_array().unwrap();
    assert!(damaged.len() == 1 && damaged[0].as_str().unwrap().contains("restart-0000000004"), "{r}");
    execute(&mut s, "run.status", json!({"wait_s": 300, "until_end": true})).unwrap();
    // nothing to say when every file is whole
    std::fs::write(&newest, &whole).unwrap();
    let r = execute(&mut s, "run.resume", json!({"run": 1, "steps": 1})).unwrap().json;
    assert_eq!((r["step"].as_u64(), r.get("damaged_restart_files")), (Some(4), None), "{r}");
    execute(&mut s, "run.status", json!({"wait_s": 300, "until_end": true})).unwrap();
    std::fs::remove_dir_all(&base).ok();
}

/// A run that ended at its limit is done. Continuing it says so and what goes on, where it used to make
/// a run that ended before its first step; and it goes on for as many steps as asked, also in a case
/// opened again.
#[test]
fn a_run_past_its_limit_goes_on_for_the_steps_asked_for() {
    let base = std::env::temp_dir().join(format!("fluidcraft-api-restart-limit-{}", std::process::id()));
    let file = base.join("ball.fluidcraft.toml");
    let mut s = ball(&base, 4);
    run(&mut s, "run.start", json!({}));
    execute(&mut s, "case.save", json!({"path": file})).unwrap();
    let mut s = Session::default();
    execute(&mut s, "case.open", json!({"path": file})).unwrap();
    let e = execute(&mut s, "run.resume", json!({"run": 1})).expect_err("nothing left to do").message;
    assert_eq!(fluidcraft_api::run::met_in(&e), Some("Limit"), "{e}");
    assert!(
        e.contains("(4 steps)") && e.contains(r#"run.resume {"run": 1, "steps": N} runs N more steps"#) && e.contains("and run.resume again") && !e.contains("run.more"),
        "{e}"
    );
    assert!(execute(&mut s, "run.resume", json!({"steps": 0})).is_err());
    assert_eq!(execute(&mut s, "results.list", json!({})).unwrap().json["runs"].as_array().unwrap().len(), 1, "it made no run");
    let g = run(&mut s, "run.resume", json!({"steps": 3}));
    assert_eq!((g["manifest"]["run"].as_u64(), g["manifest"]["steps"].as_u64(), g["manifest"]["state"].as_str()), (Some(2), Some(7), Some("finished")), "{g}");
    assert!(g["manifest"]["resumed_from"].as_str().unwrap().contains("restart-0000000004"), "{g}");
    assert_eq!(g["rows"].as_array().unwrap().len(), 3, "a sample of each of its own iterations: {g}");
    std::fs::remove_dir_all(&base).ok();
}

#[test]
fn a_lattice_run_continues_from_its_restart_file() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-api-restart-lbm-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 2)).unwrap();
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    execute(&mut s, "case.set", json!({"cells": 8, "flow_throughs": 0.2, "device": "cpu", "out": dir.join("out")})).unwrap();
    execute(&mut s, "run.autosave", json!({"every_steps": 20, "every_minutes": 0})).unwrap();
    let g1 = run(&mut s, "run.start", json!({}));
    let saved = g1["manifest"]["restarts"].as_array().unwrap().last().unwrap()["step"].as_u64().unwrap();
    assert_eq!(saved, g1["manifest"]["steps"].as_u64().unwrap(), "the end state is saved: {g1}");
    let e = execute(&mut s, "run.resume", json!({"run": 1})).expect_err("it has run as long as it should").message;
    assert!(e.contains("\"Flow-throughs\" is met already (0.2 flow-throughs)"), "{e}");
    execute(&mut s, "case.set", json!({"flow_throughs": 0.4})).unwrap();
    let r = execute(&mut s, "run.resume", json!({"run": 1})).unwrap().json;
    assert_eq!(r["step"].as_u64(), Some(saved), "{r}");
    execute(&mut s, "run.status", json!({"wait_s": 300, "until_end": true})).unwrap();
    let g2 = execute(&mut s, "results.get", json!({"samples": true, "max_rows": 1000})).unwrap().json;
    assert!(g2["manifest"]["resumed_from"].is_string(), "{g2}");
    assert!(g2["rows"][0][0].as_f64().unwrap() > saved as f64, "{g2}");
    assert!(g2["manifest"]["steps"].as_u64().unwrap() > saved, "{g2}");
    let st = execute(&mut s, "run.status", json!({})).unwrap().json;
    assert!(st.to_string().contains("continued from"), "{st}");
    assert_eq!(st["went_on_from_step"].as_u64(), Some(saved), "{st}");
    std::fs::remove_dir_all(&dir).ok();
}

/// Restart files are saved in the middle of a sample too, by the count of steps and by the clock: the run that goes on
/// from one gives the samples that the run that never stopped gives. (The first one used to leave out the steps before
/// the file.)
#[test]
fn a_lattice_run_goes_on_in_the_middle_of_a_sample() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-api-restart-sample-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 2)).unwrap();
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    execute(&mut s, "case.set", json!({"cells": 8, "flow_throughs": 0.5, "device": "cpu", "out": dir.join("out")})).unwrap();
    execute(&mut s, "run.autosave", json!({"every_steps": 250, "every_minutes": 0, "keep": 2})).unwrap();
    let rows = |g: &Value| g["rows"].as_array().unwrap().clone();
    let step = |r: &Value| r[0].as_f64().unwrap() as u64;
    let unbroken = run(&mut s, "run.start", json!({}));
    let all = rows(&unbroken);
    let sampling = step(&all[0]);
    assert!(sampling > 1 && step(&all[1]) == 2 * sampling, "samples of more than one step: {unbroken}");
    // from the file before the last one of each run; the second saves by the clock, as often as it can
    execute(&mut s, "run.autosave", json!({"every_steps": 0, "every_minutes": 1e-6, "keep": 2})).unwrap();
    let mut before = unbroken;
    for how in ["by the count of steps", "by the clock"] {
        let file = &before["manifest"]["restarts"][0];
        let at = file["step"].as_u64().unwrap();
        let folder = std::path::PathBuf::from(before["folder"].as_str().unwrap());
        before = run(&mut s, "run.resume", json!({"file": folder.join(file["file"].as_str().unwrap())}));
        println!("{how}: after {at} steps, {} of a sample of {sampling}", at % sampling);
        assert!(!at.is_multiple_of(sampling) || how == "by the clock", "the file of step {at} is of the end of a sample");
        let after: Vec<Value> = all.iter().filter(|r| step(r) > at).cloned().collect();
        assert!(!after.is_empty() && rows(&before) == after, "{how}, after {at} steps: {before} against {after:?}");
    }
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn a_refined_lattice_says_why_it_cannot_continue_instead_of_picking_another_grids_restart_file() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-api-restart-refined-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 2)).unwrap();
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    execute(&mut s, "case.set", json!({"speed": 1.0, "cells": 32, "out": dir.join("out")})).unwrap();
    execute(&mut s, "case.set", json!({"refinement": {"mode": "auto"}})).unwrap_or_default();
    assert!(s.refined_lattice(), "32 cells with auto refinement are a refined lattice");
    let e = execute(&mut s, "run.resume", json!({})).expect_err("a refined lattice cannot be continued");
    assert!(e.message.contains("refined lattice"), "{}", e.message);
    execute(&mut s, "case.set", json!({"refinement": {"mode": "off"}})).unwrap_or_default();
    assert!(!s.refined_lattice());
}

/// Stop a run, change its turbulence model and continue: velocity and pressure carry over, the new model's fields are
/// estimated from the old model's (STAR-CCM+'s "change the model and go on"), and the run goes on without a crash.
#[test]
fn a_run_goes_on_with_another_turbulence_model_than_the_one_it_was_stopped_with() {
    let base = std::env::temp_dir().join(format!("fluidcraft-api-restart-switch-{}", std::process::id()));
    for (n, to) in ["spalart_allmaras", "realizable_k_epsilon", "k_omega_sst_gamma", "k_omega"].into_iter().enumerate() {
        let mut s = ball(&base.join(format!("m{n}")), 6);
        execute(&mut s, "run.autosave", json!({"every_steps": 3, "every_minutes": 0, "keep": 2})).unwrap();
        run(&mut s, "run.start", json!({}));
        execute(&mut s, "physics.set", json!({"name": "Fluid", "time": "steady", "turbulence": to})).unwrap();
        execute(&mut s, "stopping.enable", json!({"name": "Limit", "enabled": false})).unwrap();
        execute(&mut s, "stopping.add", json!({"criterion": {"name": "Longer", "type": "steps", "steps": 10}})).unwrap();
        let g = run(&mut s, "run.resume", json!({}));
        assert_eq!(g["manifest"]["steps"], 10, "{to}: {g}");
        assert!(g["manifest"]["resumed_from"].as_str().unwrap().contains("restart-0000000006"), "{to}: {g}");
        let dir = std::path::PathBuf::from(g["folder"].as_str().unwrap()).join("restart");
        let (_, r) = fluidcraft_case::restart::open(&fluidcraft_case::restart::RestartDir::new(dir, 1).path_for(10)).unwrap();
        let nut = r.f64s("flow/nut").unwrap();
        assert!(nut.iter().all(|x| x.is_finite() && *x >= 0.0), "{to}: eddy viscosity");
        assert!(r.f64s("flow/u0").unwrap().iter().all(|x| x.is_finite()), "{to}: velocity");
    }
    std::fs::remove_dir_all(&base).ok();
}

/// The use that started it: a steady RANS run initialises the flow, then DES or LES continues it in time.
#[test]
fn a_steady_rans_run_initialises_a_transient_des_or_les_run() {
    let base = std::env::temp_dir().join(format!("fluidcraft-api-restart-rans-to-les-{}", std::process::id()));
    for (n, to) in ["des", "les"].into_iter().enumerate() {
        let mut s = ball(&base.join(format!("m{n}")), 6);
        execute(&mut s, "run.autosave", json!({"every_steps": 3, "every_minutes": 0, "keep": 2})).unwrap();
        run(&mut s, "run.start", json!({}));
        execute(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "transient", "turbulence": "k_omega_sst"}})).unwrap();
        execute(&mut s, "physics.set", json!({"name": "Fluid", "time": "transient", "turbulence": to})).unwrap();
        execute(&mut s, "value.set", json!({"node": "physics/Fluid", "field": "time_step", "value": 0.01})).unwrap();
        execute(&mut s, "stopping.enable", json!({"name": "Limit", "enabled": false})).unwrap();
        execute(&mut s, "stopping.add", json!({"criterion": {"name": "Longer", "type": "steps", "steps": 10}})).unwrap();
        let g = run(&mut s, "run.resume", json!({}));
        assert_eq!(g["manifest"]["steps"], 10, "{to}: {g}");
        let dir = std::path::PathBuf::from(g["folder"].as_str().unwrap()).join("restart");
        let (_, r) = fluidcraft_case::restart::open(&fluidcraft_case::restart::RestartDir::new(dir, 1).path_for(10)).unwrap();
        assert!(r.f64s("flow/u0").unwrap().iter().all(|x| x.is_finite()), "{to}: velocity");
        assert!(r.f64("flow/time").unwrap() > 0.0, "{to}: time");
    }
    std::fs::remove_dir_all(&base).ok();
}
