// SPDX-License-Identifier: AGPL-3.0-or-later
//! The best-practice advisor through the commands: advice with fixes that work, deliberate
//! deviations accepted with a reason (kept in the case file), the validity ladder, and the
//! checks of a finished run.

use fluidcraft_api::{execute, Session};
use serde_json::{json, Value};

fn ball(dir: &std::path::Path, speed: f64) -> Session {
    let _ = std::fs::remove_dir_all(dir);
    std::fs::create_dir_all(dir).unwrap();
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 2)).unwrap();
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    execute(&mut s, "case.set", json!({"speed": speed, "out": dir.join("out")})).unwrap();
    execute(&mut s, "mesh.add", json!({"mesh": {"name": "Block", "type": "polyhedral", "source": "block", "cells": [8, 4, 4]}})).unwrap();
    execute(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "laminar"}})).unwrap();
    execute(&mut s, "solver.use_mesh", json!({"mesh": "Block"})).unwrap();
    execute(&mut s, "physics.set", json!({"name": "Fluid", "time": "steady", "turbulence": "laminar"})).unwrap();
    execute(&mut s, "boundary.set", json!({"region": "Tunnel", "name": "Tunnel sides", "kind": {"type": "wall", "slip": false}})).unwrap();
    execute(&mut s, "stopping.add", json!({"criterion": {"name": "Ten", "type": "steps", "steps": 10}})).unwrap();
    s
}

fn advice(s: &mut Session) -> Value {
    execute(s, "advice.list", json!({})).unwrap().json
}

fn find<'a>(a: &'a Value, rule: &str) -> Option<&'a Value> {
    a["advice"].as_array().unwrap().iter().find(|i| i["rule"] == rule)
}

#[test]
fn mesh_quality_advice_uses_the_current_mesh_and_raw_numbers() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-advice-mesh-{}", std::process::id()));
    let mut s = ball(&dir, 1.0);
    let rule = "bp.mesh.volume_change";
    assert!(find(&advice(&mut s), rule).is_none());
    execute(&mut s, "mesh.make", json!({})).unwrap();
    assert!(find(&advice(&mut s), rule).is_none());

    // Keep the actual mesh identity and simulate a measured jump. In particular,
    // leave the displayed text, legacy bad_cells count and ok flag unchanged.
    let m = s.case.meshes.0.iter_mut().find(|m| m.name == "Block").unwrap();
    let checks = &mut m.generated.as_mut().unwrap().quality;
    checks.iter_mut().find(|c| c.field == "min_volume_change").unwrap().value = 0.00622;
    let before = s.case.clone();
    let a = advice(&mut s);
    let i = find(&a, rule).expect("ratio warning");
    assert_eq!(i["node"], "meshes/Block");
    assert!(i["message"].as_str().unwrap().contains("161 to 1"));
    let current = fluidcraft_api::mesh::status(&s.case, None, s.part_box(), "Block").unwrap();
    assert!(s.advice_with_status(Some(&current)).1.mesh_quality.is_some());
    assert!(s.advice_with_status(None).1.mesh_quality.is_none());
    let mut stale = current;
    stale.up_to_date = false;
    assert!(s.advice_with_status(Some(&stale)).1.mesh_quality.is_none());
    assert!(i["fix"].is_null());
    assert_eq!(s.case, before);

    // An edit keeps the old check rows but the next run will remake the mesh.
    let changed = json!({"name": "Block", "type": "polyhedral", "source": "block", "cells": [10, 4, 4]});
    execute(&mut s, "object.set", json!({"kind": "mesh", "name": "Block", "object": changed})).unwrap();
    assert!(s.case.active_mesh().unwrap().generated.is_some());
    assert!(find(&advice(&mut s), rule).is_none());
    let _ = std::fs::remove_dir_all(dir);
}

#[test]
fn advice_fixes_and_accepted_deviations() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-advice-{}", std::process::id()));
    // 100 m/s over a 1 m ball in air: Re 6.7e6, turbulent boundary layers
    let mut s = ball(&dir, 100.0);
    let a = advice(&mut s);
    assert_eq!(a["verdict"]["stage"], "against_best_practice", "{a}");
    let lam = find(&a, "bp.physics.laminar_at_high_re").expect("laminar flagged");
    assert_eq!(lam["severity"], "warning");
    assert_eq!(lam["category"], "physics");
    assert!(lam["source"].as_str().unwrap().contains("Abu-Ghannam"), "{lam}");
    assert!(find(&a, "bp.mesh.block_for_body").is_some(), "{a}");
    // advice is in case.check too, and its folder turns yellow
    let check = execute(&mut s, "case.check", json!({})).unwrap().json;
    assert_eq!(check["status"]["physics"], "warning", "{check}");
    assert_eq!(check["can_run"], true, "advice never blocks a run: {check}");

    // the fix is a command that works as is
    let fix = lam["fix"].clone();
    execute(&mut s, fix["command"].as_str().unwrap(), fix["params"].clone()).unwrap();
    let a = advice(&mut s);
    assert!(find(&a, "bp.physics.laminar_at_high_re").is_none(), "{a}");

    // accept the block mesh on purpose; a reason is required and only advice can be accepted
    let node = find(&a, "bp.mesh.block_for_body").unwrap()["node"].clone();
    assert!(execute(&mut s, "advice.accept", json!({"rule": "bp.mesh.block_for_body", "node": node, "reason": "  "})).is_err());
    assert!(execute(&mut s, "advice.accept", json!({"rule": "geometry.none", "node": "geometry", "reason": "x"})).is_err());
    execute(&mut s, "advice.accept", json!({"rule": "bp.mesh.block_for_body", "node": node, "reason": "smoke test of the solver, not for numbers"})).unwrap();
    let a = advice(&mut s);
    let b = find(&a, "bp.mesh.block_for_body").unwrap();
    assert_eq!((b["severity"].as_str(), b["accepted"].as_bool()), (Some("info"), Some(true)), "{b}");
    assert!(b["message"].as_str().unwrap().contains("smoke test"));
    let mesh = a["verdict"]["categories"].as_array().unwrap().iter().find(|c| c["category"] == "mesh").unwrap().clone();
    assert_eq!(mesh["accepted"], 1, "{a}");

    // undo takes it back, and it is kept in the case file
    execute(&mut s, "case.undo", json!({})).unwrap();
    assert!(s.case.accepted.is_empty());
    execute(&mut s, "case.redo", json!({})).unwrap();
    assert_eq!(s.case.accepted.len(), 1);
    let file = dir.join("case.toml");
    execute(&mut s, "case.save", json!({"path": file})).unwrap();
    assert!(std::fs::read_to_string(&file).unwrap().contains("smoke test"));
    let mut t = Session::default();
    execute(&mut t, "case.open", json!({"path": file})).unwrap();
    assert_eq!(t.case.accepted.len(), 1);
    assert_eq!(find(&advice(&mut t), "bp.mesh.block_for_body").unwrap()["accepted"], true);
    execute(&mut s, "advice.revoke", json!({"rule": "bp.mesh.block_for_body", "node": node})).unwrap();
    assert_eq!(find(&advice(&mut s), "bp.mesh.block_for_body").unwrap()["severity"], "warning");

    let rules = execute(&mut s, "advice.rules", json!({})).unwrap().json;
    assert!(rules["rules"].as_array().unwrap().len() >= 20);
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn a_finished_run_is_checked_until_the_setup_changes() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-advice-run-{}", std::process::id()));
    let mut s = ball(&dir, 1.0);
    assert_eq!(advice(&mut s)["run_checked"], false);
    execute(&mut s, "run.start", json!({})).unwrap();
    let st = execute(&mut s, "run.status", json!({"wait_s": 120, "until_end": true})).unwrap().json;
    assert_eq!(st["state"], "finished", "{st}");
    let a = advice(&mut s);
    assert_eq!(a["run_checked"], true, "{a}");
    // ten laminar iterations from rest are nowhere near converged
    let r = find(&a, "bp.convergence.residuals").expect("residual drop checked");
    assert_eq!(r["category"], "convergence");
    assert!(find(&a, "bp.verification.grid_study").is_some(), "{a}");
    // a changed setup is a new case: the old run no longer speaks for it
    execute(&mut s, "case.set", json!({"speed": 2.0})).unwrap();
    let a = advice(&mut s);
    assert_eq!(a["run_checked"], false);
    assert!(find(&a, "bp.convergence.residuals").is_none());
    assert_eq!(a["verdict"]["stage"], "against_best_practice", "{a}");
    let _ = std::fs::remove_dir_all(&dir);
}

/// Twenty iterations tell nothing about where the flow settles: a run you ended there is told
/// neither that its residuals fell too little nor that the flow never settles.
#[test]
fn a_run_ended_during_its_start_up_is_not_judged() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-advice-early-{}", std::process::id()));
    let mut s = ball(&dir, 1.0);
    let until_end = |s: &mut Session| {
        let st = execute(s, "run.status", json!({"wait_s": 120, "until_end": true})).unwrap().json;
        assert_eq!(st["state"], "finished", "{st}");
        st["step"].as_u64().unwrap()
    };
    execute(&mut s, "object.set", json!({"kind": "stop", "name": "Ten", "object": {"name": "Ten", "type": "steps", "steps": 60}})).unwrap();
    // with the other advice out of the way, the verdict is about the run
    for w in advice(&mut s)["advice"].as_array().unwrap().iter().filter(|w| w["severity"] == "warning") {
        execute(&mut s, "advice.accept", json!({"rule": w["rule"], "node": w["node"], "reason": "not what this test is about"})).unwrap();
    }
    let about_the_run = |a: &Value| {
        a["advice"]
            .as_array()
            .unwrap()
            .iter()
            .filter(|i| ["convergence", "verification"].contains(&i["category"].as_str().unwrap()) && i["rule"] != "bp.convergence.criterion")
            .count()
    };
    execute(&mut s, "run.step", json!({"n": 20})).unwrap();
    assert_eq!(until_end(&mut s), 20);
    let a = advice(&mut s);
    assert_eq!((&a["run_checked"], about_the_run(&a)), (&json!(false), 0), "{a}");
    assert_eq!(a["verdict"]["stage"], "ready_to_run", "{a}");
    assert!(a["verdict"]["next"].as_str().unwrap().starts_with("the run was stopped before its result had settled: Run goes on from there"), "{a}");
    // ended by its own criterion it is judged, however short
    execute(&mut s, "run.more", json!({})).unwrap();
    assert!((21..=60).contains(&until_end(&mut s)));
    let a = advice(&mut s);
    assert_eq!(a["run_checked"], true, "{a}");
    assert!(about_the_run(&a) > 0, "{a}");
    let _ = std::fs::remove_dir_all(&dir);
}

/// A run in time that is to last some flow-throughs is only starting during the first of them,
/// however many small time steps that takes: a lattice run you stop there is not told that its
/// forces still change.
#[test]
fn a_run_in_time_stopped_in_its_first_flow_through_is_not_judged() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-advice-crossing-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 2)).unwrap();
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    execute(&mut s, "case.set", json!({"speed": 10.0, "cells": 8, "flow_throughs": 2.0, "out": dir.join("out")})).unwrap();
    let (step, pass) = s.timing().unwrap();
    assert!(pass / step > 300.0, "the flow crosses the domain in {} steps", pass / step);
    execute(&mut s, "run.step", json!({"n": 120})).unwrap();
    let st = execute(&mut s, "run.status", json!({"wait_s": 120, "until_end": true})).unwrap().json;
    assert_eq!((&st["state"], &st["step"]), (&json!("finished"), &json!(120)), "{st}");
    // enough samples to tell how the drag stands, also where 120 steps take no time
    let samples = s.run.as_ref().unwrap().progress(|p| p.samples.len());
    assert!(samples >= 100, "{samples} samples");
    assert_eq!(st["answer"]["trend"], "changing", "{st}");
    let a = advice(&mut s);
    assert_eq!(a["run_checked"], false, "{a}");
    assert!(find(&a, "bp.convergence.settled").is_none(), "{a}");
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn a_ball_fills_its_disc_of_the_tunnel_not_its_bounding_box() {
    // the lattice tunnel is 1.5 diameters to each side, so 4 D across: a ball's bounding box would
    // fill 1/16 = 6.25 % of it, its disc π/64 = 4.9 % (the projected area its drag coefficient
    // divides by; an icosphere's polygon is a little smaller than the circle)
    let dir = std::env::temp_dir().join(format!("fluidcraft-advice-blockage-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.005, 3)).unwrap();
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    execute(&mut s, "case.set", json!({"speed": 0.15, "out": dir.join("out")})).unwrap();
    let a = advice(&mut s);
    let b = find(&a, "bp.domain.blockage").unwrap_or_else(|| panic!("a narrow tunnel is told: {a}"));
    let msg = b["message"].as_str().unwrap();
    let pct: f64 = msg.split("fills ").nth(1).and_then(|r| r.split(' ').next()).and_then(|n| n.parse().ok()).unwrap_or_else(|| panic!("a percentage in {msg}"));
    assert!((4.5..=4.95).contains(&pct), "the disc's share, not the box's 6.2 %: {msg}");
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn mach_heat_on_lbm_and_compressible_gas() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-advice-mach-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 2)).unwrap();
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    // 400 m/s in air on the lattice: shock waves, a warning that does not block the run
    let r = execute(&mut s, "case.set", json!({"speed": 400.0, "out": dir.join("out")})).unwrap().json;
    assert!((r["derived"]["mach"].as_f64().unwrap() - 1.1755).abs() < 1e-3, "{r}");
    assert_eq!(r["derived"]["mach_regime"], "transonic");
    let a = advice(&mut s);
    let m = find(&a, "bp.physics.shock_waves").expect("Mach 1.18 flagged");
    assert_eq!((&m["severity"], &m["category"], &m["node"]), (&json!("warning"), &json!("physics"), &json!("physics/Fluid")));
    let text = m["message"].as_str().unwrap();
    let lattice = format!("lattice runs at Mach {:.2}", fluidcraft::tunnel::U_LAT * 3f64.sqrt());
    assert!(text.contains("Mach 1.18") && text.contains(&lattice), "{text}");
    let check = execute(&mut s, "case.check", json!({})).unwrap().json;
    assert_eq!(check["can_run"], true, "{check}");
    // 150 m/s: density changes; 30 m/s: nothing; water at 400 m/s: nothing, and no Mach number
    execute(&mut s, "case.set", json!({"speed": 150.0})).unwrap();
    let a = advice(&mut s);
    assert!(find(&a, "bp.physics.compressibility").is_some() && find(&a, "bp.physics.shock_waves").is_none(), "{a}");
    let r = execute(&mut s, "case.set", json!({"speed": 30.0})).unwrap().json;
    assert_eq!(r["derived"]["mach_regime"], "incompressible");
    let a = advice(&mut s);
    assert!(find(&a, "bp.physics.compressibility").is_none() && find(&a, "bp.physics.shock_waves").is_none(), "{a}");
    let r = execute(&mut s, "case.set", json!({"speed": 400.0, "fluid": "water"})).unwrap().json;
    assert!(r["derived"]["mach"].is_null() && r["derived"]["mach_regime"].is_null(), "{r}");
    assert_eq!(r["derived"]["mach_note"], "not computed: FluidCraft gives a Mach number for a gas only");
    let a = advice(&mut s);
    assert!(find(&a, "bp.physics.compressibility").is_none() && find(&a, "bp.physics.shock_waves").is_none(), "{a}");
    execute(&mut s, "case.set", json!({"speed": 10.0, "fluid": "air"})).unwrap();

    // radiation on the lattice Boltzmann method is ignored, and heat is not; the fix switches to finite volume
    let heat = |radiation: bool| {
        let mut e = json!({"initial_temperature": 293.15});
        if radiation {
            e["radiation"] = json!(fluidcraft_case::radiation::Radiation::new(fluidcraft_case::radiation::RadiationModel::DiscreteOrdinates));
        }
        json!({"physics": "Fluid", "energy": e})
    };
    execute(&mut s, "energy.set", heat(false)).unwrap();
    let ignored = |a: &Value| find(a, "bp.radiation.ignored_by_lbm").cloned();
    assert!(ignored(&advice(&mut s)).is_none(), "the lattice carries heat");
    execute(&mut s, "energy.set", heat(true)).unwrap();
    let h = ignored(&advice(&mut s)).expect("radiation on LBM flagged");
    assert_eq!(h["severity"], "warning");
    let fix = h["fix"].clone();
    execute(&mut s, fix["command"].as_str().unwrap(), fix["params"].clone()).unwrap();
    assert!(matches!(s.case.solver.method, fluidcraft::case::SolverMethod::FvRans { .. }));
    assert!(ignored(&advice(&mut s)).is_none(), "radiation on finite volume is not flagged");

    // compressible gas: on gives the not-active-yet warning, off gives nothing
    execute(&mut s, "energy.set", json!({"physics": "Fluid", "energy": null})).unwrap();
    let gas = |on: bool| json!({"name": "Fluid", "phases": {"type": "free_surface", "liquid": "Water", "gas": "Air", "compressible_gas": on}, "initial": {"type": "calm_water", "level": 0.0}});
    execute(&mut s, "physics.set", gas(true)).unwrap();
    let has = |s: &mut Session| execute(s, "case.check", json!({})).unwrap().json["issues"].as_array().unwrap().iter().any(|i| i["rule"] == "physics.compressible_gas_inactive" && i["severity"] == "warning");
    assert!(has(&mut s));
    execute(&mut s, "physics.set", gas(false)).unwrap();
    assert!(!has(&mut s));
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn mach_on_finite_volume_comes_from_the_inlet() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-advice-mach-fv-{}", std::process::id()));
    // 150 m/s at the inlet of a finite-volume case: Mach 0.44, density changes left out
    let mut s = ball(&dir, 150.0);
    let a = advice(&mut s);
    let m = find(&a, "bp.physics.compressibility").expect("Mach 0.44 flagged");
    assert!(find(&a, "bp.physics.shock_waves").is_none(), "{a}");
    let text = m["message"].as_str().unwrap();
    assert!(text.contains("Mach 0.44 (150 m/s in air at 15 °C)") && !text.contains("lattice"), "{text}");
    assert!(m["hint"].as_str().unwrap().contains("first look"), "{m}");
    let d = execute(&mut s, "case.get", json!({})).unwrap().json["derived"].clone();
    assert!((d["mach"].as_f64().unwrap() - 150.0 / 340.29).abs() < 1e-9, "{d}");
    assert_eq!(d["mach_regime"], "subsonic");
    // 400 m/s: shock waves, and the hint says not to use the forces
    execute(&mut s, "case.set", json!({"speed": 400.0})).unwrap();
    let a = advice(&mut s);
    let m = find(&a, "bp.physics.shock_waves").expect("Mach 1.18 flagged");
    assert!(find(&a, "bp.physics.compressibility").is_none(), "{a}");
    assert!(m["hint"].as_str().unwrap().contains("do not use its forces or pressures"), "{m}");
    // the inlet made a wall: no speed to take a Mach number from, and no warning
    execute(&mut s, "boundary.set", json!({"region": "Tunnel", "name": "Inlet", "kind": {"type": "wall", "slip": true}})).unwrap();
    let a = advice(&mut s);
    assert!(find(&a, "bp.physics.compressibility").is_none() && find(&a, "bp.physics.shock_waves").is_none(), "{a}");
    let d = execute(&mut s, "case.get", json!({})).unwrap().json["derived"].clone();
    assert!(d["mach"].is_null() && d["mach_regime"].is_null(), "{d}");
    assert_eq!(d["mach_note"], "not computed: the case has no inlet speed");
    let _ = std::fs::remove_dir_all(&dir);
}

/// A pressure-based case at Mach 0.44 with a constant density is offered the ideal gas, and its
/// fix sets it; the gas has nothing to warn of until the shock-wave limit, where the advice says
/// the solver does not capture them and its fix is the density-based solver.
#[test]
fn the_pressure_based_gas_is_offered_where_the_density_changes_and_ends_at_the_shock_waves() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-advice-gas-{}", std::process::id()));
    let mut s = ball(&dir, 150.0);
    let a = advice(&mut s);
    let m = find(&a, "bp.physics.compressibility").expect("Mach 0.44 flagged");
    assert_eq!(m["fix"]["label"], "Let the gas compress (ideal gas)", "{m}");
    assert!(m["hint"].as_str().unwrap().contains("first look") && m["hint"].as_str().unwrap().contains("ideal gas"), "{m}");
    let fix = m["fix"].clone();
    execute(&mut s, fix["command"].as_str().unwrap(), fix["params"].clone()).unwrap();
    let p = s.case.setup.physics.get(0).unwrap();
    assert!(!p.equation_of_state.is_constant_density() && p.energy.is_some(), "the gas and its energy equation: {p:?}");
    // the gas compresses: nothing to say at Mach 0.44, and it is the same at Mach 0.69
    for speed in [150.0, 0.69 * 340.29] {
        execute(&mut s, "case.set", json!({"speed": speed})).unwrap();
        let a = advice(&mut s);
        assert!(find(&a, "bp.physics.compressibility").is_none() && find(&a, "bp.physics.shock_waves").is_none(), "{speed} m/s: {a}");
    }
    let d = execute(&mut s, "case.get", json!({})).unwrap().json["derived"].clone();
    assert!((d["mach"].as_f64().unwrap() - 0.69).abs() < 1e-3, "{d}");
    // Mach 0.8: the gas is there, the shock waves are not
    execute(&mut s, "case.set", json!({"speed": 272.0})).unwrap();
    let a = advice(&mut s);
    let i = find(&a, "bp.physics.shock_waves").expect("Mach 0.8 flagged");
    assert!(find(&a, "bp.physics.compressibility").is_none(), "{a}");
    let text = i["message"].as_str().unwrap();
    assert!(text.contains("Mach 0.80") && text.contains("does not capture them"), "{text}");
    assert_eq!((i["severity"].as_str(), i["node"].as_str()), (Some("warning"), Some("physics/Fluid")), "{i}");
    // its fix is the density-based solver, as for a constant density
    let fix = i["fix"].clone();
    assert_eq!((fix["command"].as_str(), fix["label"].as_str()), (Some("solver.set"), Some("Use the density-based solver")), "{i}");
    execute(&mut s, fix["command"].as_str().unwrap(), fix["params"].clone()).unwrap();
    assert!(matches!(s.case.solver.method, fluidcraft::case::SolverMethod::FvDensity { .. }), "{:?}", s.case.solver.method);
    let a = advice(&mut s);
    assert!(find(&a, "bp.physics.shock_waves").is_none() && find(&a, "bp.physics.compressibility").is_none(), "{a}");
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn des_advice_points_to_ddes_with_a_fix_that_works() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-advice-des-{}", std::process::id()));
    let mut s = ball(&dir, 10.0);
    execute(&mut s, "physics.set", json!({"name": "Fluid", "time": "transient", "turbulence": "des"})).unwrap();
    execute(&mut s, "scale_resolving.set", json!({"physics": "Fluid", "des": "des"})).unwrap();
    let a = advice(&mut s);
    let gis = find(&a, "bp.des.grid_induced_separation").expect("the original DES flagged");
    assert!(gis["source"].as_str().unwrap().contains("Spalart"), "{gis}");
    assert!(find(&a, "bp.des.grey_area").is_some(), "{a}");
    let fix = gis["fix"].clone();
    execute(&mut s, fix["command"].as_str().unwrap(), fix["params"].clone()).unwrap();
    let a = advice(&mut s);
    assert!(find(&a, "bp.des.grid_induced_separation").is_none(), "{a}");
    assert_eq!(s.case.setup.physics.get(0).unwrap().scale_resolving.as_ref().unwrap().des, fluidcraft_case::setup::DesVariant::Ddes);
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn cavitation_is_set_through_the_commands_and_advised() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-advice-cavitation-{}", std::process::id()));
    // 10 m/s of water past a 1 m ball, cavitating with an empirical model
    let mut s = ball(&dir, 10.0);
    execute(&mut s, "physics.set", json!({"name": "Fluid", "time": "transient", "phases": {"type": "single", "material": "Water"}})).unwrap();
    execute(&mut s, "cavitation.set", json!({"physics": "Fluid", "cavitation": {"model": {"type": "kunz"}}})).unwrap();
    let cv = |s: &Session| s.case.setup.physics.by_name("Fluid").unwrap().cavitation.clone().unwrap();
    // the vapour and the automatic values came with it
    let p = s.case.setup.physics.by_name("Fluid").unwrap();
    assert!(matches!(&p.phases, fluidcraft_case::setup::Phases::FreeSurface { gas, .. } if gas == "Water vapour"), "{:?}", p.phases);
    assert_eq!((cv(&s).vapour_pressure.value, cv(&s).reference_speed.value), (2339.2, 10.0));
    let a = advice(&mut s);
    // the reference pressure is still the atmosphere, the model is empirical, and the time
    // step's note; σ = 1.98 is no extreme, and 2 g h / U² = 0.196 is under 10 % of it
    for rule in ["bp.cavitation.reference_pressure", "bp.cavitation.empirical_constants", "bp.cavitation.time_scales"] {
        assert!(find(&a, rule).is_some(), "{rule}: {a}");
    }
    assert!(find(&a, "bp.cavitation.regime").is_none() && find(&a, "bp.cavitation.hydrostatics").is_none(), "{a}");
    // the fix switches to Schnerr–Sauer and keeps the rest
    let fix = find(&a, "bp.cavitation.empirical_constants").unwrap()["fix"].clone();
    execute(&mut s, fix["command"].as_str().unwrap(), fix["params"].clone()).unwrap();
    assert_eq!(cv(&s).model.id(), "schnerr_sauer");
    assert!(find(&advice(&mut s), "bp.cavitation.empirical_constants").is_none());
    // an automatic value is set with its unit and handed back
    execute(&mut s, "value.set", json!({"node": "physics/Fluid/cavitation", "field": "vapour_pressure", "value": "3 kPa"})).unwrap();
    assert_eq!(cv(&s).vapour_pressure.value, 3000.0);
    execute(&mut s, "value.reset", json!({"node": "physics/Fluid/cavitation", "field": "vapour_pressure"})).unwrap();
    assert_eq!(cv(&s).vapour_pressure.value, 2339.2);
    // switched off, the physics is the water alone again
    execute(&mut s, "cavitation.set", json!({"physics": "Fluid", "cavitation": null})).unwrap();
    let p = s.case.setup.physics.by_name("Fluid").unwrap();
    assert!(p.cavitation.is_none() && matches!(&p.phases, fluidcraft_case::setup::Phases::Single { material } if material == "Water"));
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn radiation_advice_through_the_commands() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-advice-radiation-{}", std::process::id()));
    // an 800 K ball in slow air on the finite-volume solver: radiation carries most of its heat
    let mut s = ball(&dir, 0.2);
    execute(&mut s, "energy.set", json!({"physics": "Fluid", "energy": {"initial_temperature": 293.15}})).unwrap();
    execute(&mut s, "boundary.thermal", json!({"region": "Tunnel", "name": "Part surface", "thermal": {"type": "temperature", "value": 800.0}})).unwrap();
    let a = advice(&mut s);
    let i = find(&a, "bp.radiation.needed").unwrap_or_else(|| panic!("radiation needed: {a}"));
    assert_eq!(i["node"], "physics/Fluid/energy");
    let fix = i["fix"].clone();
    execute(&mut s, fix["command"].as_str().unwrap(), fix["params"].clone()).unwrap();
    let a = advice(&mut s);
    assert!(find(&a, "bp.radiation.needed").is_none(), "{a}");
    // on: the ball radiates as a black body until it has an emissivity, and S4 in clear air
    // shows the ray effect, whose fix raises the order
    let e = find(&a, "bp.radiation.emissivity_missing").unwrap_or_else(|| panic!("emissivity missing: {a}"));
    assert_eq!(e["node"], "regions/Tunnel/Part surface");
    let fix = find(&a, "bp.radiation.ray_effect").unwrap_or_else(|| panic!("ray effect: {a}"))["fix"].clone();
    execute(&mut s, fix["command"].as_str().unwrap(), fix["params"].clone()).unwrap();
    execute(&mut s, "boundary.radiation", json!({"region": "Tunnel", "name": "Part surface", "radiation": {"emissivity": 0.3}})).unwrap();
    let a = advice(&mut s);
    assert!(find(&a, "bp.radiation.ray_effect").is_none() && find(&a, "bp.radiation.emissivity_missing").is_none(), "{a}");
    let rad = &s.case.setup.physics.by_name("Fluid").unwrap().energy.as_ref().unwrap().radiation;
    assert_eq!(rad.as_ref().map(|r| r.order), Some(6));
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn a_conducting_ball_gets_its_biot_number_from_the_flow_around_it() {
    // a 1 m copper ball in 10 m/s of air: Re 6.7e5, h ≈ 19 W/(m²·K) over the body, L = V/A of
    // its box ≈ 1/6 m, so Bi = h L / k ≈ 0.008: it stays at one temperature
    let dir = std::env::temp_dir().join(format!("fluidcraft-advice-cht-{}", std::process::id()));
    let mut s = ball(&dir, 10.0);
    execute(&mut s, "energy.set", json!({"physics": "Fluid", "energy": {"initial_temperature": 293.15}})).unwrap();
    let part = s.case.setup.parts.get(0).unwrap().name.clone();
    // a material name is enough: the properties come from the library
    execute(&mut s, "solid.add", json!({"solid": {"name": "Ball", "shape": {"type": "part", "part": part}, "material": "Copper"}})).unwrap();
    assert_eq!(s.case.setup.solids.by_name("Ball").unwrap().properties.value.conductivity, 401.0);
    let f = s.advice_facts();
    let solid = &f.solids[0];
    assert!(solid.coupled && !solid.thin_wall);
    let (h, l) = (solid.h.unwrap(), solid.length.unwrap());
    assert!((10.0..30.0).contains(&h) && (0.1..0.2).contains(&l), "h {h}, L {l}");
    let a = advice(&mut s);
    let b = find(&a, "bp.cht.biot").expect("a copper ball is one lump");
    assert_eq!((&b["severity"], &b["node"]), (&json!("info"), &json!("solids/Ball")));
    // PVC conducts 2000 times worse: Bi ≈ 16, no hint
    execute(&mut s, "solid.material", json!({"name": "Ball", "material": "PVC"})).unwrap();
    assert!(find(&advice(&mut s), "bp.cht.biot").is_none());
    let _ = std::fs::remove_dir_all(&dir);
}

/// Five aluminium plates 2 mm thick and 10 mm apart, as the fins of a heat sink, follow the air in minutes: they have 1 mm of
/// volume over their surface, where the box round them has 11 mm.
#[test]
fn thin_fins_are_not_taken_for_the_box_round_them() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-advice-fins-{}", std::process::id()));
    let mut s = ball(&dir, 5.0);
    solid_of_boxes(&mut s, &dir, &fins(0.002));
    let l = s.advice_facts().solids[0].length.unwrap();
    assert!((l - 2e-5 / (2.0 * 0.01 + 4.0 * 2e-4)).abs() < 1e-8, "{l}");
    let b = find(&advice(&mut s), "bp.cht.biot").expect("they stay at one temperature").clone();
    assert!(b["message"].as_str().unwrap().contains("L = V/A ≈ 0.96 mm"), "{b}");
    let _ = std::fs::remove_dir_all(&dir);
}

/// Five plates `thick` metres thick, 100 mm long and high, 10 mm apart along Y: the corners of each.
fn fins(thick: f64) -> Vec<[[f64; 3]; 2]> {
    (0..5).map(|k| [[0.0, 0.01 * k as f64, 0.0], [0.1, 0.01 * k as f64 + thick, 0.1]]).collect()
}

/// `boxes` (the corners of each, m) in one file.
fn boxes_in_a_file(dir: &std::path::Path, boxes: &[[[f64; 3]; 2]]) -> std::path::PathBuf {
    let sides = [[0, 4, 6, 2], [1, 3, 7, 5], [0, 1, 5, 4], [2, 6, 7, 3], [0, 2, 3, 1], [4, 5, 7, 6]];
    let tris = |b: &[[f64; 3]; 2]| {
        let corner = |c: usize| [0, 1, 2].map(|a| b[c >> a & 1][a]);
        sides.iter().flat_map(|q| [[q[0], q[1], q[2]], [q[0], q[2], q[3]]]).map(|t| t.map(corner)).collect::<Vec<_>>()
    };
    let stl = dir.join("boxes.stl");
    fluidcraft::stl::write_stl(&stl, &boxes.iter().flat_map(tris).collect::<Vec<_>>()).unwrap();
    stl
}

/// Three houses in one file are one surface, and a force is the one on all of them. Two buttons give the load on each.
#[test]
fn houses_in_one_file_get_a_load_each_with_two_buttons() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-advice-houses-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let houses = [[[0.0, 0.0, 0.0], [20.0, 12.0, 30.0]], [[30.0, 10.0, 0.0], [45.0, 25.0, 18.0]], [[5.0, -28.0, 0.0], [35.0, -18.0, 12.0]]];
    let stl = boxes_in_a_file(&dir, &houses);
    let mut s = Session::default();
    execute(&mut s, "template.apply", json!({"inputs": {"template": "wind_on_building", "part": stl, "speed": 10.0}})).unwrap();
    let press = |s: &mut Session, rule: &str| {
        let i = find(&advice(s), rule).unwrap_or_else(|| panic!("{rule} is told")).clone();
        execute(s, i["fix"]["command"].as_str().unwrap(), i["fix"]["params"].clone()).unwrap();
        i["message"].as_str().unwrap().to_string()
    };
    let told = press(&mut s, "bp.reports.split_parts");
    assert!(told.contains("made of 3 separate pieces"), "{told}");
    let part = s.case.tunnel.parts[0].clone();
    assert_eq!(part.surface_names(std::path::Path::new(".")).unwrap().len(), 3);
    let told = press(&mut s, "bp.reports.per_surface");
    assert!(told.contains("the body has 3 surfaces"), "{told}");
    let split = s.case.reports.iter().find(|r| r.per_surface).expect("a report that tells the load on each").clone();
    assert_eq!(s.case.breakdown_surfaces(&split).len(), 3);
    // the others are left as they are, without being asked about one by one
    assert!(find(&advice(&mut s), "bp.reports.per_surface").is_none());
    let _ = std::fs::remove_dir_all(&dir);
}

/// Makes the case's part of `boxes` (the corners of each, m), a solid of aluminium in a flow of its own temperature.
/// Returns the part's name.
fn solid_of_boxes(s: &mut Session, dir: &std::path::Path, boxes: &[[[f64; 3]; 2]]) -> String {
    let stl = boxes_in_a_file(dir, boxes);
    execute(s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    execute(s, "energy.set", json!({"physics": "Fluid", "energy": {"initial_temperature": 293.15}})).unwrap();
    let part = s.case.setup.parts.get(0).unwrap().name.clone();
    execute(s, "solid.add", json!({"solid": {"name": "Sink", "shape": {"type": "part", "part": part}, "material": "Aluminium"}})).unwrap();
    part
}

/// A heat sink comes out of CAD turned any way, and the stream of a new case goes along X. Across the stream its fins get
/// next to none of it in between them, so the advice offers the quarter turn that lets it through. Pins are the same either
/// way, and a single plate is no fins.
#[test]
fn fins_across_the_stream_are_offered_a_quarter_turn() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-advice-across-{}", std::process::id()));
    let rule = "bp.cht.fins_across";
    let turn = |s: &mut Session, part: &str, z: f64| execute(s, "part.set", json!({"name": part, "placement": {"rotate": [0.0, 0.0, z], "pivot": "centre"}})).unwrap();
    let mut s = ball(&dir, 2.0);
    let part = solid_of_boxes(&mut s, &dir, &fins(0.002));
    assert!(find(&advice(&mut s), rule).is_none(), "the stream goes in between them");
    turn(&mut s, &part, 90.0);
    let i = find(&advice(&mut s), rule).expect("they stand across it").clone();
    let says = i["message"].as_str().unwrap();
    assert!(says.contains("solid \"Sink\"") && says.contains("about 5 one behind another") && says.contains("90° about Z"), "{i}");
    let fix = i["fix"].clone();
    execute(&mut s, fix["command"].as_str().unwrap(), fix["params"].clone()).unwrap();
    assert_eq!(s.case.tunnel.parts[0].placement.rotate[2].abs(), 180.0);
    assert!(find(&advice(&mut s), rule).is_none());
    // turned a little off square is across it still, and half-way round is neither
    turn(&mut s, &part, 75.0);
    assert!(find(&advice(&mut s), rule).is_some());
    turn(&mut s, &part, 45.0);
    assert!(find(&advice(&mut s), rule).is_none());
    let pins = (0..16).map(|k| [[0.02 * (k % 4) as f64, 0.02 * (k / 4) as f64, 0.0], [0.02 * (k % 4) as f64 + 0.01, 0.02 * (k / 4) as f64 + 0.01, 0.1]]).collect::<Vec<_>>();
    for boxes in [pins, vec![[[0.0; 3], [0.002, 0.1, 0.1]]]] {
        let mut s = ball(&dir, 2.0);
        solid_of_boxes(&mut s, &dir, &boxes);
        assert!(find(&advice(&mut s), rule).is_none(), "{} boxes", boxes.len());
    }
    let _ = std::fs::remove_dir_all(&dir);
}

/// A solid that makes heat is there for its temperature: the advice asks for a report of it until
/// there is one, its menu makes the same report, and the case knows what that is taken on.
#[test]
fn a_solid_that_makes_heat_gets_a_report_of_how_hot_it_gets() {
    use fluidcraft_api::nodeactions::{actions, State};
    let dir = std::env::temp_dir().join(format!("fluidcraft-advice-hot-{}", std::process::id()));
    let mut s = ball(&dir, 10.0);
    execute(&mut s, "energy.set", json!({"physics": "Fluid", "energy": {"initial_temperature": 293.15}})).unwrap();
    let part = s.case.setup.parts.get(0).unwrap().name.clone();
    execute(&mut s, "solid.add", json!({"solid": {"name": "Ball", "shape": {"type": "part", "part": part}, "material": "Copper"}})).unwrap();
    let rule = "bp.cht.temperature_report";
    assert!(find(&advice(&mut s), rule).is_none(), "it makes no heat");
    execute(&mut s, "solid.heat_source", json!({"name": "Ball", "heat_source": {"type": "total", "value": 50.0}})).unwrap();
    let item = |s: &Session| actions(&s.case, "solids/Ball", State::of(s)).unwrap().into_iter().find(|a| a.label == "Report its highest temperature").unwrap();
    let offered = item(&s);
    assert!(offered.enabled, "{offered:?}");
    let fix = find(&advice(&mut s), rule).expect("nothing reports how hot it gets")["fix"].clone();
    execute(&mut s, fix["command"].as_str().unwrap(), fix["params"].clone()).unwrap();
    let r = s.case.reports.iter().last().unwrap().clone();
    assert_eq!((r.name.as_str(), r.unit().as_ref()), ("Highest temperature of Ball", "K"));
    assert_eq!(serde_json::to_value(&r).unwrap(), offered.params.unwrap()["report"], "the menu makes the same report");
    assert!(find(&advice(&mut s), rule).is_none());
    assert!(!s.case.issues().iter().any(|i| i.rule == "report.part_unknown"), "{:?}", s.case.issues());
    assert_eq!(item(&s).why_not.as_deref(), Some("Report \"Highest temperature of Ball\" gives it"));
    let _ = std::fs::remove_dir_all(&dir);
}

/// A block of 20 × 20 × 4 mm that gives 20 W to air at 3 m/s gets to some 665 K by a flow along a plate, and is said to radiate a lot
/// of that. How much is known from the case: its heat over its surface, and how much of that sees past it.
#[test]
fn a_hot_solid_is_told_what_its_run_leaves_out() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-advice-glow-{}", std::process::id()));
    let rule = "bp.cht.radiation_left_out";
    let hot = |boxes: &[[[f64; 3]; 2]], watts: f64| {
        let mut s = ball(&dir, 3.0);
        solid_of_boxes(&mut s, &dir, boxes);
        execute(&mut s, "solid.heat_source", json!({"name": "Sink", "heat_source": {"type": "total", "value": watts}})).unwrap();
        s
    };
    let block = [[[0.0; 3], [0.02, 0.02, 0.004]]];
    let mut s = hot(&block, 20.0);
    let of = |s: &mut Session| s.advice_facts().solids[0].radiating.clone();
    let r = of(&mut s).expect("it makes heat in air");
    assert!((r.flux - 20.0 / 1.12e-3).abs() < 1.0 && (r.open - 1.0).abs() < 1e-9 && r.alone && r.gas == 293.15 && r.report.is_none(), "{r:?}");
    let i = find(&advice(&mut s), rule).expect("a black one would be far cooler").clone();
    let says = i["message"].as_str().unwrap();
    assert!(i["severity"] == "warning" && i["node"] == "solids/Sink" && says.contains("the flow alone would leave solid \"Sink\" at about 6"), "{i}");
    // the report that says how hot it gets is the one its run is judged by
    let fix = find(&advice(&mut s), "bp.cht.temperature_report").unwrap()["fix"].clone();
    execute(&mut s, fix["command"].as_str().unwrap(), fix["params"].clone()).unwrap();
    assert_eq!(of(&mut s).unwrap().report.as_deref(), Some("Highest temperature of Sink"));
    // nothing to tell of a part that stays cool, of one that gives its heat off another way too, and of one in water
    execute(&mut s, "solid.heat_source", json!({"name": "Sink", "heat_source": {"type": "total", "value": 0.5}})).unwrap();
    assert!(find(&advice(&mut s), rule).is_none());
    let mut s = hot(&block, 20.0);
    execute(&mut s, "solid.outside", json!({"name": "Sink", "condition": {"type": "temperature", "value": 293.15}})).unwrap();
    assert_eq!(of(&mut s), None);
    let mut s = hot(&block, 20.0);
    execute(&mut s, "physics.set", json!({"name": "Fluid", "phases": {"type": "single", "material": "Water"}})).unwrap();
    assert_eq!(of(&mut s), None);
    // fins see each other: what gets away from them is no more than from the box round them
    let mut s = hot(&fins(0.002), 100.0);
    let r = of(&mut s).unwrap();
    let round = 2.0 * (0.1 * 0.042 + 0.042 * 0.1 + 0.1 * 0.1);
    assert!((r.open - round / 0.104).abs() < 0.01, "{r:?}");
    let _ = std::fs::remove_dir_all(&dir);
}

/// The wind near the ground brings turbulence of its own, so the flow over a building is turbulent
/// from its edges on. FluidCraft's choice of model goes by that, and so does the advice on yours: a
/// transition model is for the same building in a smooth stream.
#[test]
fn a_building_in_the_wind_gets_no_transition_model() {
    use fluidcraft_case::setup::Turbulence;
    let dir = std::env::temp_dir().join(format!("fluidcraft-advice-wind-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let stl = dir.join("dome.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0, 0.0, 5.0], 5.0, 2)).unwrap();
    let mut s = Session::default();
    execute(&mut s, "template.apply", json!({"inputs": {"template": "wind_tunnel", "part": stl, "scale": 1.0, "speed": 8.0, "ground": true}})).unwrap();
    execute(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "k_omega_sst"}})).unwrap();
    execute(&mut s, "value.reset", json!({"node": "physics/Fluid", "field": "turbulence_choice"})).unwrap();
    let model = |s: &Session| s.case.setup.physics.get(0).unwrap().turbulence;
    let blow = |s: &mut Session, wind: Value| execute(s, "boundary.wind", json!({"region": "Tunnel", "name": "Inlet", "wind": wind})).unwrap();
    let open_land = json!({"reference_height": 10.0, "roughness_length": 0.05});
    assert_eq!(model(&s), Turbulence::KOmegaSstGamma);
    blow(&mut s, open_land.clone());
    assert_eq!(model(&s), Turbulence::KOmegaSst);
    blow(&mut s, Value::Null);
    assert_eq!(model(&s), Turbulence::KOmegaSstGamma);

    let rule = "bp.physics.transitional";
    execute(&mut s, "physics.set", json!({"name": "Fluid", "turbulence": "k_omega_sst"})).unwrap();
    let i = find(&advice(&mut s), rule).expect("a smooth stream")["message"].as_str().unwrap().to_string();
    assert!(i.contains("at 1 % free-stream turbulence"), "{i}");
    blow(&mut s, open_land);
    assert!(find(&advice(&mut s), rule).is_none());
    let tu = s.advice_with_status(None).1.inlet.unwrap().intensity;
    assert!((tu - 0.115).abs() < 0.001, "{tu}");
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn more_fluids_are_set_through_the_commands_and_advised() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-advice-multiphase-{}", std::process::id()));
    // a 1 m ball in a tank of 1 m cells along z (the 8 × 4 × 4 block over 4 m)
    let mut s = ball(&dir, 1.0);
    execute(&mut s, "physics.set", json!({"name": "Fluid", "time": "transient", "initial": {"type": "calm_water", "level": 0.0}})).unwrap();
    execute(&mut s, "material.add", json!({"material": {"name": "Oil", "density": 850.0, "viscosity": 0.03}})).unwrap();
    let start = json!([{"material": "Oil", "region": {"type": "layer", "from": 0.0, "to": 0.3}}]);
    execute(&mut s, "multiphase.set", json!({"physics": "Fluid", "multiphase": {"fluids": ["Oil"], "start": start}, "liquid": "Water"})).unwrap();
    let p = s.case.setup.physics.by_name("Fluid").unwrap();
    assert!(matches!(&p.phases, fluidcraft_case::setup::Phases::FreeSurface { liquid, gas, .. } if liquid == "Water" && gas == "Air"), "{:?}", p.phases);
    assert_eq!(p.multiphase.as_ref().unwrap().fluids, ["Oil"]);
    let a = advice(&mut s);
    // 0.3 m of oil on 1 m cells: a warning; oil on water: the slow interface
    let i = find(&a, "bp.multiphase.interface_resolution").unwrap_or_else(|| panic!("{a}"));
    assert_eq!(i["severity"], "warning", "{i}");
    assert_eq!(i["node"], "physics/Fluid/multiphase");
    assert!(find(&a, "bp.multiphase.reduced_gravity").is_some(), "{a}");
    assert!(find(&a, "bp.multiphase.density_ratio").is_none(), "{a}");
    // the case check: the oil starts somewhere and is lighter than the water, so nothing to fix
    // (the advice above may be listed too: its rules are named bp.multiphase.*)
    let case_rules = |check: &Value| -> Vec<String> {
        let issues = check["issues"].as_array().cloned().unwrap_or_default();
        issues.iter().filter_map(|i| i["rule"].as_str()).filter(|r| r.starts_with("multiphase.")).map(str::to_string).collect()
    };
    let check = execute(&mut s, "case.check", json!({})).unwrap().json;
    assert!(case_rules(&check).is_empty(), "{check}");
    // a fluid that is not a material is an error the case check names, and one that starts
    // nowhere a warning with a fix
    execute(&mut s, "multiphase.set", json!({"physics": "Fluid", "multiphase": {"fluids": ["Tar"]}})).unwrap();
    let check = execute(&mut s, "case.check", json!({})).unwrap().json;
    assert_eq!(case_rules(&check), ["multiphase.material_unknown", "multiphase.start_none"], "{check}");
    // renaming the oil follows into the fluids
    execute(&mut s, "multiphase.set", json!({"physics": "Fluid", "multiphase": {"fluids": ["Oil"], "start": start}})).unwrap();
    execute(&mut s, "setup.rename", json!({"kind": "material", "name": "Oil", "new_name": "Crude oil"})).unwrap();
    let mp = s.case.setup.physics.by_name("Fluid").unwrap().multiphase.clone().unwrap();
    assert_eq!((mp.fluids[0].as_str(), mp.start[0].material.as_str()), ("Crude oil", "Crude oil"));
    // off: the free surface stays
    execute(&mut s, "multiphase.set", json!({"physics": "Fluid", "multiphase": null})).unwrap();
    let p = s.case.setup.physics.by_name("Fluid").unwrap();
    assert!(p.multiphase.is_none() && p.free_surface());
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn mixture_advice_through_the_commands() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-advice-mixture-{}", std::process::id()));
    // water past a 1 m ball without gravity, steady; air bubbles of 3 mm come in with the inlet
    let mut s = ball(&dir, 0.5);
    execute(&mut s, "physics.set", json!({"name": "Fluid", "phases": {"type": "single", "material": "Water"}, "gravity_off": true})).unwrap();
    let mixture = json!({"dispersed": {"type": "bubbles", "gas": "air"}, "diameter": 0.003, "drag": {"type": "schiller_naumann"}});
    execute(&mut s, "mixture.set", json!({"physics": "Fluid", "mixture": mixture})).unwrap();
    execute(&mut s, "boundary.dispersed", json!({"region": "Tunnel", "name": "Inlet", "dispersed": {"type": "fraction", "value": 0.01}})).unwrap();
    let fixed = |s: &mut Session, rule: &str| {
        let a = advice(s);
        let i = find(&a, rule).unwrap_or_else(|| panic!("{rule}: {a}"));
        assert_eq!(i["node"], "physics/Fluid/mixture");
        let fix = i["fix"].clone();
        execute(s, fix["command"].as_str().unwrap(), fix["params"].clone()).unwrap_or_else(|e| panic!("{rule}: {fix}: {}", e.message));
        let a = advice(s);
        assert!(find(&a, rule).is_none(), "{rule} after its fix: {a}");
        a
    };
    // without gravity nothing rises; then 3 mm bubbles are distorted (Eötvös number about 1.2),
    // and bubbles fed in rise as a plume that a steady run cannot hold
    fixed(&mut s, "bp.mixture.gravity_off");
    fixed(&mut s, "bp.mixture.distorted_bubbles");
    let a = fixed(&mut s, "bp.mixture.transient_plume");
    let p = s.case.setup.physics.by_name("Fluid").unwrap();
    let m = p.mixture.as_ref().unwrap();
    assert!(p.gravity.is_some() && p.time == fluidcraft_case::setup::Time::Transient && m.drag == fluidcraft_case::mixture::SlipLaw::IshiiZuber);
    // the outlet lets them out; the bubbles follow the flow closely (Stokes number about 0.006);
    // the finite-volume solver carries the model
    for rule in ["bp.mixture.degassing", "bp.mixture.stokes_number", "bp.mixture.solver", "bp.mixture.fraction_range"] {
        assert!(find(&a, rule).is_none(), "{rule}: {a}");
    }
    // closed at the outlet they have no way out; the part's surface is no water surface, so the
    // advice names no boundary to degas at
    execute(&mut s, "boundary.set", json!({"region": "Tunnel", "name": "Outlet", "kind": {"type": "wall", "slip": true}})).unwrap();
    let a = advice(&mut s);
    let i = find(&a, "bp.mixture.degassing").unwrap_or_else(|| panic!("degassing: {a}"));
    assert!(i["fix"].is_null(), "{i}");
    execute(&mut s, "boundary.dispersed", json!({"region": "Tunnel", "name": "Tunnel sides", "dispersed": {"type": "degassing"}})).unwrap();
    assert!(find(&advice(&mut s), "bp.mixture.degassing").is_none());
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn surface_tension_and_zones_through_the_free_surface_are_set_and_advised() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-advice-surface-tension-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    // a 1 mm drop at 1 cm/s, half under calm water, in a block of 1 mm cells along z
    let stl = dir.join("drop.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 2)).unwrap();
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "mm"})).unwrap();
    execute(&mut s, "case.set", json!({"speed": 0.01, "out": dir.join("out")})).unwrap();
    execute(&mut s, "mesh.add", json!({"mesh": {"name": "Block", "type": "polyhedral", "source": "block", "cells": [8, 4, 4]}})).unwrap();
    execute(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "transient", "turbulence": "laminar"}})).unwrap();
    execute(&mut s, "solver.use_mesh", json!({"mesh": "Block"})).unwrap();
    let phases = json!({"type": "free_surface", "liquid": "Water", "gas": "Air"});
    let calm = json!({"type": "calm_water", "level": 0.0});
    execute(&mut s, "physics.set", json!({"name": "Fluid", "time": "transient", "turbulence": "laminar", "phases": phases, "gravity": [0.0, 0.0, -9.81], "initial": calm})).unwrap();
    // We = 1.4e-3 and Bo = 0.13 at the drop's size: surface tension shapes it, and it is off
    let a = advice(&mut s);
    let i = find(&a, "bp.surface_tension.needed").unwrap_or_else(|| panic!("{a}"));
    assert_eq!((i["severity"].as_str(), i["node"].as_str()), (Some("warning"), Some("physics/Fluid")), "{i}");
    let fix = i["fix"].clone();
    execute(&mut s, fix["command"].as_str().unwrap(), fix["params"].clone()).unwrap();
    let st = |s: &Session| s.case.setup.physics.by_name("Fluid").unwrap().surface_tension.clone();
    assert_eq!(st(&s).unwrap().coefficient.value, fluidcraft_case::surface_tension::WATER_AIR);
    // on: 1 mm cells give half a cell across the drop's radius
    let a = advice(&mut s);
    assert!(find(&a, "bp.surface_tension.needed").is_none() && find(&a, "bp.surface_tension.negligible").is_none(), "{a}");
    let i = find(&a, "bp.surface_tension.cells").unwrap_or_else(|| panic!("{a}"));
    assert!(i["message"].as_str().unwrap().contains("across half the part's smallest size"), "{i}");
    assert!(i["hint"].as_str().unwrap().contains("e-5 m or finer"), "{i}");
    assert!(find(&a, "bp.surface_tension.time_step").is_none(), "{a}");
    // a fixed 10 ms step is above the capillary limit of 1 mm cells (1.05 ms); the fix gives
    // the time step back to FluidCraft
    execute(&mut s, "value.set", json!({"node": "physics/Fluid", "field": "time_step", "value": "10 ms"})).unwrap();
    let i = find(&advice(&mut s), "bp.surface_tension.time_step").cloned().unwrap_or_else(|| panic!("no time step advice"));
    let fix = i["fix"].clone();
    execute(&mut s, fix["command"].as_str().unwrap(), fix["params"].clone()).unwrap();
    assert!(find(&advice(&mut s), "bp.surface_tension.time_step").is_none());
    // the coefficient is set with its unit, a contact angle on a wall, and the case check
    // has nothing to say about either
    execute(&mut s, "value.set", json!({"node": "physics/Fluid/surface_tension", "field": "coefficient", "value": "50 mN/m"})).unwrap();
    assert!((st(&s).unwrap().coefficient.value - 0.05).abs() < 1e-12);
    execute(&mut s, "boundary.contact_angle", json!({"region": "Tunnel", "name": "Part surface", "angle": 60.0})).unwrap();
    let r = s.case.setup.regions.get(0).unwrap();
    assert_eq!(r.boundaries.iter().find(|b| b.name == "Part surface").unwrap().contact_angle, Some(60.0));
    let check = execute(&mut s, "case.check", json!({})).unwrap().json;
    let issues = check["issues"].as_array().cloned().unwrap_or_default();
    assert!(!issues.iter().filter_map(|i| i["rule"].as_str()).any(|r| r.starts_with("surface_tension.") || r.starts_with("boundary.contact_angle")), "{check}");
    // a propeller disk through the still water level, and a porous zone, which acts in a
    // free-surface run
    let disk = json!({"name": "Prop", "shape": {"type": "cylinder", "centre": [0.002, 0.0, 0.0], "axis": [1.0, 0.0, 0.0], "radius": 2.5e-4, "length": 1e-4},
                      "model": {"type": "actuator_disk", "thrust": 1e-6, "torque": 0.0}});
    execute(&mut s, "zone.add", json!({"region": "Tunnel", "zone": disk})).unwrap();
    let porous = json!({"name": "Filter", "shape": {"type": "box", "min": [-0.003, -0.001, -0.001], "max": [-0.002, 0.001, -0.0005]},
                        "model": {"type": "porous", "viscous": [2e4, 2e4, 2e4], "inertial": [0.04, 0.04, 0.04]}});
    execute(&mut s, "zone.add", json!({"region": "Tunnel", "zone": porous})).unwrap();
    let a = advice(&mut s);
    let i = find(&a, "bp.free_surface.zone_crossing").unwrap_or_else(|| panic!("{a}"));
    assert_eq!((i["severity"].as_str(), i["node"].as_str()), (Some("warning"), Some("regions/Tunnel/zones/Prop")), "{i}");
    assert!(i["message"].as_str().unwrap().contains("50 % of its height"), "{i}");
    let crossing: Vec<&Value> = a["advice"].as_array().unwrap().iter().filter(|i| i["rule"] == "bp.free_surface.zone_crossing").collect();
    assert_eq!(crossing.len(), 1, "the filter stays under the surface: {a}");
    assert!(find(&a, "bp.porous.solver").is_none(), "{a}");
    // switched off, the physics keeps its free surface
    execute(&mut s, "surface_tension.set", json!({"physics": "Fluid", "surface_tension": null})).unwrap();
    assert!(st(&s).is_none() && s.case.setup.physics.by_name("Fluid").unwrap().free_surface());
    let _ = std::fs::remove_dir_all(&dir);
}

/// The pressure solver rule: DIC forced on a mesh of a million cells warns with a fix that
/// hands the choice back, AMG forced on a small mesh is a tip, automatic says nothing.
#[test]
fn pressure_solver_advice_follows_the_mesh_size() {
    use fluidcraft::case::{MeshKind, MeshSpec, PolySource, RansModel, SolverMethod, TimeScheme};
    let mut s = Session::default();
    s.case.meshes.add(MeshSpec::new("Block", MeshKind::Polyhedral { source: PolySource::Block { cells: [100, 100, 100] } }));
    s.case.solver.mesh = "Block".into();
    s.case.solver.method = SolverMethod::FvRans { time: TimeScheme::Steady, turbulence: RansModel::KOmegaSst };
    let rule = |s: &mut Session| {
        let a = execute(s, "advice.list", json!({})).unwrap().json;
        find(&a, "bp.mesh.pressure_solver").cloned()
    };
    assert!(rule(&mut s).is_none(), "automatic: nothing to say");
    execute(&mut s, "value.set", json!({"node": "solvers/solver", "field": "linear_solver", "value": "dic"})).unwrap();
    let i = rule(&mut s).expect("DIC on a million cells");
    assert_eq!(i["severity"], "warning", "{i}");
    assert!(i["message"].as_str().unwrap().contains("DIC on a mesh of 1000000 cells"), "{i}");
    let fix = &i["fix"];
    assert_eq!(fix["command"], "value.reset", "{i}");
    execute(&mut s, fix["command"].as_str().unwrap(), fix["params"].clone()).unwrap();
    assert!(rule(&mut s).is_none(), "the fix hands the choice back");
    // AMG on a mesh of 1000 cells: a tip
    s.case.meshes = [MeshSpec::new("Block", MeshKind::Polyhedral { source: PolySource::Block { cells: [10, 10, 10] } })].into_iter().collect();
    execute(&mut s, "value.set", json!({"node": "solvers/solver", "field": "linear_solver", "value": "amg"})).unwrap();
    let i = rule(&mut s).expect("AMG on a small mesh");
    assert_eq!(i["severity"], "info", "{i}");
    // DIC on the small mesh and AMG on the big one are fine
    execute(&mut s, "value.set", json!({"node": "solvers/solver", "field": "linear_solver", "value": "dic"})).unwrap();
    assert!(rule(&mut s).is_none());
    s.case.meshes = [MeshSpec::new("Block", MeshKind::Polyhedral { source: PolySource::Block { cells: [100, 100, 100] } })].into_iter().collect();
    execute(&mut s, "value.set", json!({"node": "solvers/solver", "field": "linear_solver", "value": "amg"})).unwrap();
    assert!(rule(&mut s).is_none());
}

/// A lattice case around a ball of `radius` m in air at `speed` m/s, `cells` across it.
fn lattice_ball(dir: &std::path::Path, radius: f64, speed: f64, cells: usize) -> Session {
    let _ = std::fs::remove_dir_all(dir);
    std::fs::create_dir_all(dir).unwrap();
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], radius, 2)).unwrap();
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    execute(&mut s, "case.set", json!({"speed": speed, "cells": cells, "out": dir.join("out")})).unwrap();
    s
}

/// A lattice grid that cannot resolve the Reynolds number makes the lattice switch Smagorinsky
/// LES on, and its forces are indicative only: that is a warning, the case's own `derived.les`
/// and the advisor agreeing at every grid, and the case stays against best practice until the
/// deviation is accepted with a reason.
#[test]
fn a_lattice_result_the_grid_cannot_resolve_is_against_best_practice() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-advice-les-{}", std::process::id()));
    // a ball of 1 mm in air at 20 m/s: Reynolds number about 1300
    let mut s = lattice_ball(&dir, 0.0005, 20.0, 24);
    let r = execute(&mut s, "case.set", json!({"cells": 24})).unwrap().json;
    assert_eq!(r["derived"]["les"], true, "{r}");
    assert!((r["derived"]["reynolds"].as_f64().unwrap() / 1300.0 - 1.0).abs() < 0.1, "{r}");
    let a = advice(&mut s);
    let i = find(&a, "bp.mesh.lattice_under_resolved").unwrap_or_else(|| panic!("the under-resolved lattice is flagged: {a}"));
    assert_eq!((i["severity"].as_str(), i["category"].as_str(), i["node"].as_str()), (Some("warning"), Some("mesh"), Some("meshes/Lattice")), "{i}");
    // warnings come before tips in the list
    let rank = |i: &Value| match i["severity"].as_str() {
        Some("error") => 0,
        Some("warning") => 1,
        _ => 2,
    };
    let ranks: Vec<i32> = a["advice"].as_array().unwrap().iter().map(rank).collect();
    assert!(ranks.windows(2).all(|w| w[0] <= w[1]) && ranks.contains(&1) && ranks.contains(&2), "{ranks:?}");
    // a plain one-body part's "split it into surfaces" tip is about the geometry, not convergence
    assert_eq!(find(&a, "bp.reports.split_parts").map(|i| i["category"].clone()), Some(json!("mesh")), "{a}");
    let message = i["message"].as_str().unwrap();
    for want in ["24 cells across the body", "indicative, not validated", "0.75 against about 0.44", "70 % high"] {
        assert!(message.contains(want), "{want} missing from {message}");
    }
    assert!(i["why"].as_str().unwrap().contains("0.75") && i["source"].as_str().unwrap().contains("VALIDATION.md"), "{i}");
    assert!(i["hint"].as_str().unwrap().contains("case.level"), "{i}");
    // not ready to run: the verdict says what to do about it first
    assert_eq!(a["verdict"]["stage"], "against_best_practice", "{a}");
    // it is advice, not an error: the run is not blocked
    let check = execute(&mut s, "case.check", json!({})).unwrap().json;
    assert_eq!(check["can_run"], true, "{check}");
    // a finer grid and a slower flow, one by one: the rule and the case's `derived.les` agree
    let (mut on, mut off) = (0, 0);
    for (speed, cells) in [(20.0, 16), (20.0, 48), (20.0, 96), (20.0, 200), (2.0, 24), (0.5, 24), (100.0, 200)] {
        let r = execute(&mut s, "case.set", json!({"speed": speed, "cells": cells})).unwrap().json;
        let les = r["derived"]["les"].as_bool().unwrap();
        let fired = find(&advice(&mut s), "bp.mesh.lattice_under_resolved").is_some();
        assert_eq!(fired, les, "{speed} m/s, {cells} cells: derived.les {les}, advice {fired}: {}", r["derived"]);
        if les {
            on += 1
        } else {
            off += 1
        }
    }
    assert!(on >= 3 && off >= 3, "both sides were tried: {on} under-resolved, {off} resolved");
    // accepted with a reason, it shows as accepted and the reason is kept
    execute(&mut s, "case.set", json!({"speed": 20.0, "cells": 24})).unwrap();
    execute(&mut s, "advice.accept", json!({"rule": "bp.mesh.lattice_under_resolved", "node": "meshes/Lattice", "reason": "a first look at the wake, not for numbers"})).unwrap();
    let a = advice(&mut s);
    let i = find(&a, "bp.mesh.lattice_under_resolved").unwrap();
    assert_eq!((i["severity"].as_str(), i["accepted"].as_bool()), (Some("info"), Some(true)), "{i}");
    assert!(i["message"].as_str().unwrap().contains("a first look at the wake"), "{i}");
    let _ = std::fs::remove_dir_all(&dir);
}

/// A new case at the default Draft level (16 cells across) is not flagged for being the program's
/// own default: the quick solver's indicative forces are a tip with a one-click switch to the
/// finite-volume solver, and the models that are not validated yet are named only when used.
#[test]
fn the_default_lattice_case_is_a_tip_with_a_switch_to_the_finite_volume_solver() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-advice-default-{}", std::process::id()));
    // a ball of 0.5 m radius in air at 20 m/s: Reynolds number about 1.3e6 on 16 cells
    let mut s = lattice_ball(&dir, 0.5, 20.0, 16);
    let a = advice(&mut s);
    let i = find(&a, "bp.mesh.lattice_under_resolved").unwrap_or_else(|| panic!("the quick solver's forces are noted: {a}"));
    assert_eq!(i["severity"], "info", "{i}");
    assert!(i["message"].as_str().unwrap().starts_with("Good for pictures and flow patterns"), "{i}");
    // at that Reynolds number the walls take the law of the wall, and the tip says what that gives
    assert!(i["message"].as_str().unwrap().contains("law of the wall"), "{i}");
    assert_eq!(i["fix"]["label"], "Switch to the finite-volume solver", "{i}");
    assert_ne!(a["verdict"]["stage"], "against_best_practice", "{a}");
    assert!(find(&a, "bp.physics.unvalidated_models").is_none(), "{a}");
    // the fix is a command that works as is, and the tip is gone with the lattice
    let fix = i["fix"].clone();
    execute(&mut s, fix["command"].as_str().unwrap(), fix["params"].clone()).unwrap();
    let a = advice(&mut s);
    assert!(find(&a, "bp.mesh.lattice_under_resolved").is_none(), "{a}");
    assert!(find(&a, "bp.physics.unvalidated_models").is_none(), "{a}");
    let _ = std::fs::remove_dir_all(&dir);
}

/// On a lattice too coarse for the flow the walls take the law of the wall from the Reynolds number at which the layer
/// beside them is turbulent, or as the physics' wall treatment says, and the case says which.
#[test]
fn the_wall_treatment_says_whether_the_walls_of_a_lattice_take_the_law_of_the_wall() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-advice-law-{}", std::process::id()));
    // a ball of 0.5 m radius in air: Reynolds number about 1.3e6 at 20 m/s and 1.3e5 at 2 m/s
    let mut s = lattice_ball(&dir, 0.5, 20.0, 16);
    let choice = |s: &mut Session, name: &str| {
        let r = execute(s, "physics.choices", json!({"name": name})).unwrap().json;
        let c = r["choices"].as_array().unwrap().iter().filter(|c| c["field"] == "wall_treatment").cloned().collect::<Vec<_>>();
        assert!(c.len() == 3 && c.iter().all(|c| c["why_not"].is_null()), "all three can be picked: {c:?}");
        r["physics"]["wall_treatment"].clone()
    };
    let name = s.case.setup.physics.0[0].name.clone();
    choice(&mut s, &name);
    for (treatment, fast, slow) in [("all_y_plus", true, false), ("low_y_plus", false, false), ("wall_functions", true, true)] {
        execute(&mut s, "physics.set", json!({"name": name, "wall_treatment": treatment})).unwrap();
        for (speed, takes) in [(20.0, fast), (2.0, slow)] {
            let d = execute(&mut s, "case.set", json!({"speed": speed})).unwrap().json["derived"].clone();
            assert_eq!((d["les"].as_bool(), d["wall_law"].as_bool()), (Some(true), Some(takes)), "{treatment} at {speed} m/s: {d}");
            assert_eq!(d["les_note"].as_str().unwrap().contains("law of the wall"), takes, "{d}");
            let cost = execute(&mut s, "run.preflight", json!({})).unwrap().json;
            assert_eq!(cost.to_string().contains("law of the wall"), takes, "{treatment} at {speed} m/s: {cost}");
        }
    }
    // where the cells see all of the flow the walls hold it, whatever is picked
    let d = execute(&mut s, "case.set", json!({"speed": 2e-4})).unwrap().json["derived"].clone();
    assert_eq!((d["les"].as_bool(), d["wall_law"].as_bool()), (Some(false), Some(false)), "{d}");
    let _ = std::fs::remove_dir_all(&dir);
}

/// Shock waves at Mach 2 on the lattice: the advice says to use the density-based solver, and
/// its fix does it.
#[test]
fn the_shock_wave_advice_switches_to_the_density_based_solver() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-advice-shock-{}", std::process::id()));
    // 680 m/s in air at 15 °C: Mach 2
    let mut s = lattice_ball(&dir, 0.5, 680.0, 24);
    let a = advice(&mut s);
    let i = find(&a, "bp.physics.shock_waves").expect("Mach 2 flagged");
    assert!(i["hint"].as_str().unwrap().contains("density"), "{i}");
    let fix = i["fix"].clone();
    assert_eq!(fix["command"], "solver.set", "{i}");
    assert_eq!(fix["label"], "Use the density-based solver", "{i}");
    execute(&mut s, fix["command"].as_str().unwrap(), fix["params"].clone()).unwrap();
    assert!(matches!(s.case.solver.method, fluidcraft::case::SolverMethod::FvDensity { .. }), "{:?}", s.case.solver.method);
    let a = advice(&mut s);
    assert!(find(&a, "bp.physics.shock_waves").is_none() && find(&a, "bp.physics.compressibility").is_none(), "{a}");
    // and the case still runs: the fix left it with no error
    let check = execute(&mut s, "case.check", json!({})).unwrap().json;
    assert_eq!(check["can_run"], true, "{check}");
    assert!(check["issues"].as_array().unwrap().iter().all(|i| i["error"] != true), "{check}");
    let _ = std::fs::remove_dir_all(&dir);
}

/// Only advice that is firing can be accepted, at the node it fires at: a typo, a node of the
/// wrong case, a rule that is not firing and an error each get an answer that says what is
/// wrong.
#[test]
fn only_advice_that_is_firing_can_be_accepted() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-advice-accept-{}", std::process::id()));
    let mut s = lattice_ball(&dir, 0.0005, 20.0, 24);
    assert_eq!(s.check_accept("bp.mesh.lattice_under_resolved", "meshes/Lattice"), Ok(()));
    // a misspelt rule is told what it could be, and nothing about errors
    let e = s.check_accept("bp.mesh.lattice_under_resolvd", "meshes/Lattice").unwrap_err();
    assert!(e.contains("is not a rule of the advisor") && e.contains("did you mean bp.mesh.lattice_under_resolved") && !e.contains("errors"), "{e}");
    // the node is case-sensitive, and the error lists where the advice fires
    let e = s.check_accept("bp.mesh.lattice_under_resolved", "meshes/lattice").unwrap_err();
    assert!(e.contains("does not fire at \"meshes/lattice\"") && e.ends_with("it fires at: \"meshes/Lattice\""), "{e}");
    // a rule that is not firing now
    let e = s.check_accept("bp.mesh.pressure_solver", "solvers/solver").unwrap_err();
    assert!(e.contains("not firing in this case now"), "{e}");
    // an error of the case cannot be accepted: a conducting solid in the density-based solver
    execute(&mut s, "solver.set", json!({"method": {"method": "fv_density", "flux": "hllc"}})).unwrap();
    execute(&mut s, "energy.set", json!({"physics": "Fluid", "energy": {"initial_temperature": 293.15}})).unwrap();
    let part = s.case.setup.parts.get(0).unwrap().name.clone();
    execute(&mut s, "solid.add", json!({"solid": {"name": "Ball", "shape": {"type": "part", "part": part}, "material": "Copper"}})).unwrap();
    let error = execute(&mut s, "case.check", json!({})).unwrap().json["issues"].as_array().unwrap().iter().find(|i| i["rule"] == "solid.density_based").cloned().expect("the refusal is an error of the check");
    let e = s.check_accept("solid.density_based", error["node"].as_str().unwrap()).unwrap_err();
    assert!(e.contains("errors cannot be accepted"), "{e}");
    let _ = std::fs::remove_dir_all(&dir);
}

/// Going on with a run (a longer stopping criterion, more flow-throughs, run.more) keeps the
/// checks of the run it goes on with; a changed setup takes them away and the case says so.
#[test]
fn a_run_that_goes_on_keeps_its_checks_and_a_changed_setup_says_so() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-advice-more-{}", std::process::id()));
    let mut s = ball(&dir, 1.0);
    let until_end = |s: &mut Session| {
        let st = execute(s, "run.status", json!({"wait_s": 120, "until_end": true})).unwrap().json;
        assert_eq!(st["state"], "finished", "{st}");
    };
    execute(&mut s, "run.start", json!({})).unwrap();
    until_end(&mut s);
    let a = advice(&mut s);
    assert_eq!(a["run_checked"], true, "{a}");
    assert!(find(&a, "bp.convergence.run_outdated").is_none(), "{a}");

    // only the stopping criteria and the run length change: the checks stay
    execute(&mut s, "object.set", json!({"kind": "stop", "name": "Ten", "object": {"name": "Ten", "type": "steps", "steps": 14}})).unwrap();
    execute(&mut s, "case.set", json!({"flow_throughs": 6})).unwrap();
    let a = advice(&mut s);
    assert_eq!(a["run_checked"], true, "{a}");
    assert!(find(&a, "bp.convergence.residuals").is_some() && find(&a, "bp.convergence.run_outdated").is_none(), "{a}");
    execute(&mut s, "run.more", json!({})).unwrap();
    until_end(&mut s);
    let a = advice(&mut s);
    assert_eq!(a["run_checked"], true, "run.more keeps its checks: {a}");
    assert!(find(&a, "bp.convergence.residuals").is_some(), "{a}");
    assert!(s.run_is_current());
    // a mesh the run does not use may come and go
    execute(&mut s, "mesh.add", json!({"mesh": {"name": "Spare", "type": "polyhedral", "source": "block", "cells": [4, 2, 2]}})).unwrap();
    assert_eq!(advice(&mut s)["run_checked"], true);
    // a new report is not what the run measured
    execute(&mut s, "report.add", json!({"report": {"name": "Spare force", "type": "force", "direction": [0.0, 0.0, 1.0]}})).unwrap();
    let a = advice(&mut s);
    assert_eq!(a["run_checked"], false, "{a}");
    assert!(find(&a, "bp.convergence.run_outdated").unwrap()["message"].as_str().unwrap().contains("(the reports)"), "{a}");
    execute(&mut s, "object.delete", json!({"kind": "report", "name": "Spare force"})).unwrap();
    assert_eq!(advice(&mut s)["run_checked"], true);

    // a changed setup: the run is no longer of this case, and the case says so
    execute(&mut s, "case.set", json!({"speed": 2.0})).unwrap();
    assert!(!s.run_is_current());
    let a = advice(&mut s);
    assert_eq!(a["run_checked"], false, "{a}");
    assert!(find(&a, "bp.convergence.residuals").is_none(), "{a}");
    let i = find(&a, "bp.convergence.run_outdated").unwrap_or_else(|| panic!("the stale run is said: {a}"));
    assert_eq!((i["severity"].as_str(), i["category"].as_str()), (Some("info"), Some("convergence")), "{i}");
    assert!(i["message"].as_str().unwrap().contains("changed since run 1") && i["message"].as_str().unwrap().contains("run it again"), "{i}");
    // with the other advice out of the way, the verdict's next step is to run it again
    for w in a["advice"].as_array().unwrap().iter().filter(|w| w["severity"] == "warning") {
        execute(&mut s, "advice.accept", json!({"rule": w["rule"], "node": w["node"], "reason": "not what this test is about"})).unwrap();
    }
    let a = advice(&mut s);
    assert_eq!(a["verdict"]["stage"], "ready_to_run", "{a}");
    assert_eq!(a["verdict"]["next"], "the case changed since the run: run it again to check the result", "{a}");
    // run again, and the checks are back
    execute(&mut s, "run.start", json!({})).unwrap();
    until_end(&mut s);
    let a = advice(&mut s);
    assert_eq!(a["run_checked"], true, "{a}");
    assert!(find(&a, "bp.convergence.run_outdated").is_none(), "{a}");
    let _ = std::fs::remove_dir_all(&dir);
}

/// `advice.accept` keeps only what the advisor says now: a misspelt rule is told the closest
/// ones (not "errors must be fixed"), a node that is not where the advice fires is told where it
/// does, and advice that is not firing cannot be accepted.
#[test]
fn advice_accept_refuses_what_is_not_firing() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-advice-accept-cmd-{}", std::process::id()));
    let mut s = lattice_ball(&dir, 0.0005, 20.0, 24);
    let accept = |s: &mut Session, rule: &str, node: &str| execute(s, "advice.accept", json!({"rule": rule, "node": node, "reason": "a test"}));
    let e = accept(&mut s, "bp.mesh.lattice_under_resolvd", "meshes/Lattice").unwrap_err();
    assert!(e.message.contains("did you mean bp.mesh.lattice_under_resolved") && !e.message.contains("errors must be fixed"), "{e}");
    let e = accept(&mut s, "bp.mesh.lattice_under_resolved", "meshes/lattice").unwrap_err();
    assert!(e.message.contains("it fires at: \"meshes/Lattice\""), "{e}");
    let e = accept(&mut s, "bp.mesh.pressure_solver", "solvers/solver").unwrap_err();
    assert!(e.message.contains("not firing"), "{e}");
    assert!(s.case.accepted.is_empty(), "nothing was kept");
    accept(&mut s, "bp.mesh.lattice_under_resolved", "meshes/Lattice").unwrap();
    assert_eq!(s.case.accepted.len(), 1);
    // again, with another reason: the same acceptance
    execute(&mut s, "advice.accept", json!({"rule": "bp.mesh.lattice_under_resolved", "node": "meshes/Lattice", "reason": "a second reason"})).unwrap();
    assert_eq!((s.case.accepted.len(), s.case.accepted[0].reason.as_str()), (1, "a second reason"));
    // an error is not advice, and the error says so: a conducting solid in the density-based solver
    execute(&mut s, "solver.set", json!({"method": {"method": "fv_density", "flux": "hllc"}})).unwrap();
    execute(&mut s, "energy.set", json!({"physics": "Fluid", "energy": {"initial_temperature": 293.15}})).unwrap();
    let part = s.case.setup.parts.get(0).unwrap().name.clone();
    execute(&mut s, "solid.add", json!({"solid": {"name": "Ball", "shape": {"type": "part", "part": part}, "material": "Copper"}})).unwrap();
    let e = accept(&mut s, "solid.density_based", "regions/Tunnel").unwrap_err();
    assert!(e.message.contains("errors cannot be accepted"), "{e}");
    let _ = std::fs::remove_dir_all(&dir);
}
