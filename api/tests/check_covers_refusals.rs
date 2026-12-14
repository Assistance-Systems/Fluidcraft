// SPDX-License-Identifier: AGPL-3.0-or-later
//! What the finite-volume run builder refuses at its start, the case check says first: an error
//! with its rule, a fix where a command can make it, and a case that cannot run (an agent that
//! checks, sees no error and starts the run must not meet a refusal). Each test builds the
//! smallest case that meets one refusal, asks `case.check`, gives the same case to the run
//! builder and checks that it refuses, and then takes the fix (or the offending item away) and
//! checks that the error is gone.

use fluidcraft_api::fv::{run, FvJob};
use fluidcraft_api::run::{RunEvent, RunRequest};
use fluidcraft_api::{execute, Session};
use fluidcraft_case::eulerian::Eulerian;
use fluidcraft_case::fsi::{FsiCoupling, MountSpec, Structure};
use fluidcraft_case::particles::ParticleModel;
use fluidcraft_case::periodic::{MeshInterface, PeriodicPair};
use serde_json::{json, Value};
use std::cell::RefCell;

/// A laminar steady finite-volume case around a ball on a small block mesh (what `fv_run.rs`
/// runs), with its own folder.
fn ball(name: &str) -> (Session, std::path::PathBuf) {
    let dir = std::env::temp_dir().join(format!("fluidcraft-check-refusals-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 2)).unwrap();
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    execute(&mut s, "case.set", json!({"speed": 1.0, "out": dir.join("out")})).unwrap();
    execute(&mut s, "mesh.add", json!({"mesh": {"name": "Block", "type": "polyhedral", "source": "block", "cells": [8, 4, 4]}})).unwrap();
    execute(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "laminar"}})).unwrap();
    execute(&mut s, "solver.use_mesh", json!({"mesh": "Block"})).unwrap();
    execute(&mut s, "physics.set", json!({"name": "Fluid", "time": "steady", "turbulence": "laminar"})).unwrap();
    execute(&mut s, "boundary.set", json!({"region": "Tunnel", "name": "Tunnel sides", "kind": {"type": "wall", "slip": false}})).unwrap();
    execute(&mut s, "stopping.add", json!({"criterion": {"name": "Ten", "type": "steps", "steps": 10}})).unwrap();
    (s, dir)
}

/// The same case with a water-and-air free surface, run in time.
fn free_surface(s: &mut Session) {
    execute(s, "solver.set", json!({"method": {"method": "fv_rans", "time": "transient", "turbulence": "laminar"}})).unwrap();
    let phases = json!({"type": "free_surface", "liquid": "Water", "gas": "Air"});
    execute(s, "physics.set", json!({"name": "Fluid", "time": "transient", "turbulence": "laminar", "phases": phases, "gravity": [0.0, 0.0, -9.81], "initial": {"type": "calm_water", "level": 0.0}})).unwrap();
    assert!(s.case.setup.physics.0[0].free_surface());
}

fn density_based(s: &mut Session) {
    execute(s, "solver.set", json!({"method": {"method": "fv_density", "flux": "hllc"}})).unwrap();
}

/// Heat on in the physics and the ball a copper solid.
fn conducting_ball(s: &mut Session) {
    execute(s, "energy.set", json!({"physics": "Fluid", "energy": {"initial_temperature": 293.15}})).unwrap();
    let part = s.case.setup.parts.get(0).unwrap().name.clone();
    execute(s, "solid.add", json!({"solid": {"name": "Ball", "shape": {"type": "part", "part": part}, "material": "Copper"}})).unwrap();
}

/// The ball as an FSI coupling, on springs.
fn ball_on_springs(s: &mut Session) {
    s.case.sync_setup_parts();
    let surfaces: Vec<String> = s.case.setup.surfaces().into_iter().filter(|x| !x.starts_with("domain/")).collect();
    assert!(!surfaces.is_empty());
    let spring = Structure::SpringMount(MountSpec { mass: 1.0, free: [false, true, false], stiffness: [0.0, 100.0, 0.0], damping: [0.0; 3] });
    execute(s, "fsi.add", json!({"fsi": FsiCoupling::new("Ball on springs", surfaces, spring)})).unwrap();
}

/// The issue of rule `rule` in `case.check`, when there is one: it is an error, the check says the
/// case cannot run, and the verdict is "cannot run".
fn check_error(s: &mut Session, rule: &str) -> Option<Value> {
    let check = execute(s, "case.check", json!({})).unwrap().json;
    let issue = check["issues"].as_array().unwrap().iter().find(|i| i["rule"] == rule).cloned()?;
    assert_eq!(issue["error"], true, "{issue}");
    assert_eq!(check["can_run"], false, "{check}");
    assert_eq!(check["verdict"]["stage"], "not_runnable", "{}", check["verdict"]);
    Some(issue)
}

/// The rules of the errors `case.check` lists, in its order.
fn error_rules(s: &mut Session) -> Vec<String> {
    let check = execute(s, "case.check", json!({})).unwrap().json;
    check["issues"].as_array().unwrap().iter().filter(|i| i["error"] == true).map(|i| i["rule"].as_str().unwrap_or("").to_string()).collect()
}

/// The same case in `advice.list`, the advisor's ladder: its verdict is "cannot run".
fn advisor_says_cannot_run(s: &mut Session) {
    let a = execute(s, "advice.list", json!({})).unwrap().json;
    assert_eq!(a["verdict"]["stage"], "not_runnable", "{}", a["verdict"]);
}

/// The message of the finite-volume run builder when it is given the case as a run would start it
/// (None: it did not refuse). The run is told to stop before it starts, and its owner is gone, so a
/// case it takes ends at once: a run that has finished keeps its solution until its owner drops it.
fn refusal(s: &mut Session) -> Option<String> {
    s.refresh_auto();
    let mut case = s.case.clone();
    case.resolve_frames();
    let (tx, rx) = std::sync::mpsc::channel();
    tx.send(RunRequest::Stop).unwrap();
    drop(tx);
    let events = RefCell::new(Vec::new());
    run(FvJob { case: case.clone(), part_box: s.part_box() }, case.stopping.clone(), case.reports.clone(), None, &|e| events.borrow_mut().push(e), rx);
    events.into_inner().into_iter().find_map(|e| match e {
        RunEvent::Error(m) => Some(m),
        _ => None,
    })
}

/// Take the fix the issue offers.
fn take_fix(s: &mut Session, issue: &Value) {
    let fix = &issue["fix"];
    execute(s, fix["command"].as_str().unwrap_or_else(|| panic!("a fix: {issue}")), fix["params"].clone()).unwrap();
}

fn is_pressure_based(s: &Session) -> bool {
    matches!(s.case.solver.method, fluidcraft::case::SolverMethod::FvRans { .. })
}

#[test]
fn conducting_solids_with_the_eulerian_model_are_an_error_with_a_way_out() {
    let (mut s, dir) = ball("solid-eulerian");
    conducting_ball(&mut s);
    // (the Eulerian model with heat is an error of its own, eulerian.energy; its fix switches the
    // heat off, which the solids' own check then asks for again: the rule below says what the
    // two do not go together in)
    s.case.setup.physics.0[0].eulerian = Some(Eulerian::air_bubbles());
    let issue = check_error(&mut s, "solid.eulerian").expect("the check names solids and the Eulerian model");
    assert!(issue["message"].as_str().unwrap().contains("conducting solids are not available with the Eulerian multiphase model"), "{issue}");
    assert_eq!(issue["node"], "solids", "{issue}");
    assert!(issue["hint"].as_str().unwrap().contains("delete the solids"), "{issue}");
    advisor_says_cannot_run(&mut s);
    let said = refusal(&mut s).expect("the run builder refuses");
    assert!(said.contains("solids that conduct heat do not run with the Eulerian multiphase model"), "{said}");

    // the fix switches the Eulerian model off: no such error, and the run builder does not stop at the solids
    take_fix(&mut s, &issue);
    assert!(s.case.setup.physics.0[0].eulerian.is_none());
    assert!(check_error(&mut s, "solid.eulerian").is_none());
    assert!(refusal(&mut s).is_none_or(|m| !m.contains("Eulerian")));
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn conducting_solids_with_a_free_surface_are_an_error() {
    // already covered: solid.free_surface (with heat off the check asks for heat first, solid.needs_energy)
    let (mut s, dir) = ball("solid-free-surface");
    free_surface(&mut s);
    conducting_ball(&mut s);
    let issue = check_error(&mut s, "solid.free_surface").expect("the check names solids and the free surface");
    assert!(issue["message"].as_str().unwrap().contains("conducting solids are not available with a free surface"), "{issue}");
    advisor_says_cannot_run(&mut s);
    let said = refusal(&mut s).expect("the run builder refuses");
    assert!(said.contains("do not exchange heat with them"), "{said}");
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn conducting_solids_with_the_density_based_solver_are_an_error_with_a_fix() {
    let (mut s, dir) = ball("solid-density");
    density_based(&mut s);
    conducting_ball(&mut s);
    let issue = check_error(&mut s, "solid.density_based").expect("the check names solids and the density-based solver");
    // (it is the only thing against the case: before the rule the check was green and the run refused)
    assert_eq!(error_rules(&mut s), ["solid.density_based"]);
    assert!(issue["message"].as_str().unwrap().contains("not available with the density-based solver"), "{issue}");
    assert_eq!(issue["node"], "solids", "{issue}");
    assert!(issue["hint"].as_str().unwrap().contains("delete the solids"), "{issue}");
    advisor_says_cannot_run(&mut s);
    let said = refusal(&mut s).expect("the run builder refuses");
    assert!(said.contains("solids that conduct heat run with the pressure-based finite-volume solver") && said.contains("do not exchange heat with them"), "{said}");

    // the fix is the pressure-based solver, and the error is gone with it
    take_fix(&mut s, &issue);
    assert!(is_pressure_based(&s));
    assert!(check_error(&mut s, "solid.density_based").is_none());
    assert_eq!(error_rules(&mut s), Vec::<String>::new());
    assert!(refusal(&mut s).is_none_or(|m| !m.contains("do not exchange heat")));
    // and without the solids the density-based solver has no such error either
    density_based(&mut s);
    assert!(check_error(&mut s, "solid.density_based").is_some());
    execute(&mut s, "setup.delete", json!({"kind": "solid", "name": "Ball"})).unwrap();
    assert!(check_error(&mut s, "solid.density_based").is_none());
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn periodic_pairs_and_interfaces_with_the_density_based_solver_are_an_error_with_a_fix() {
    let (mut s, dir) = ball("periodic-density");
    // the pair on the pressure-based solver, which joins it: not this error (the control)
    let pair = PeriodicPair::translation("Channel", &["domain/y-"], &["domain/y+"]);
    execute(&mut s, "periodic.add", json!({"region": "Tunnel", "pair": pair})).unwrap();
    assert!(is_pressure_based(&s));
    assert!(check_error(&mut s, "periodic.density_based").is_none());
    density_based(&mut s);

    let issue = check_error(&mut s, "periodic.density_based").expect("the check names the pair and the density-based solver");
    let message = issue["message"].as_str().unwrap();
    assert!(message.contains("region \"Tunnel\" has periodic pairs, which the density-based solver does not join yet"), "{issue}");
    assert_eq!(issue["node"], "regions/Tunnel", "{issue}");
    assert!(issue["hint"].as_str().unwrap().contains("delete them"), "{issue}");
    advisor_says_cannot_run(&mut s);
    let said = refusal(&mut s).expect("the run builder refuses");
    assert!(said.contains("which the density-based solver does not join yet"), "{said}");

    // an interface beside the pair: both are named
    let join = MeshInterface::new("Join", &["domain/z-"], &["domain/z+"]);
    execute(&mut s, "interface.add", json!({"region": "Tunnel", "interface": join})).unwrap();
    let issue = check_error(&mut s, "periodic.density_based").unwrap();
    assert!(issue["message"].as_str().unwrap().contains("periodic pairs and mesh interfaces"), "{issue}");
    // an interface alone is refused too
    execute(&mut s, "setup.delete", json!({"kind": "periodic", "name": "Channel", "region": "Tunnel"})).unwrap();
    let issue = check_error(&mut s, "periodic.density_based").unwrap();
    assert!(issue["message"].as_str().unwrap().contains("has mesh interfaces, which"), "{issue}");
    assert!(refusal(&mut s).expect("the run builder refuses").contains("which the density-based solver does not join yet"));

    // the fix is the pressure-based solver, which joins them: no such error
    take_fix(&mut s, &issue);
    assert!(is_pressure_based(&s));
    assert!(check_error(&mut s, "periodic.density_based").is_none());
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn fsi_runs_with_the_pressure_based_single_phase_solver_and_the_check_says_so() {
    // the density-based solver: already covered by fsi.solver (also for the lattice Boltzmann solver)
    let (mut s, dir) = ball("fsi-density");
    ball_on_springs(&mut s);
    density_based(&mut s);
    let issue = check_error(&mut s, "fsi.solver").expect("the check names the solver");
    advisor_says_cannot_run(&mut s);
    let said = refusal(&mut s).expect("the run builder refuses");
    assert!(said.contains("FSI runs with the pressure-based single-phase solver"), "{said}");
    take_fix(&mut s, &issue);
    assert!(is_pressure_based(&s));
    assert!(check_error(&mut s, "fsi.solver").is_none());
    std::fs::remove_dir_all(&dir).ok();

    // a free surface: already covered by fsi.free_surface
    let (mut s, dir) = ball("fsi-free-surface");
    free_surface(&mut s);
    ball_on_springs(&mut s);
    check_error(&mut s, "fsi.free_surface").expect("the check names the free surface");
    let said = refusal(&mut s).expect("the run builder refuses");
    assert!(said.contains("FSI runs with the pressure-based single-phase solver"), "{said}");
    std::fs::remove_dir_all(&dir).ok();

    // the Eulerian model, on the pressure-based solver the check had nothing against
    let (mut s, dir) = ball("fsi-eulerian");
    ball_on_springs(&mut s);
    // the run reads the first region's physics: an Eulerian model on a physics no region uses is not what it stops at
    let mut unused = s.case.setup.physics.0[0].clone();
    unused.name = "Unused".into();
    unused.eulerian = Some(Eulerian::air_bubbles());
    s.case.setup.physics.0.push(unused);
    assert!(check_error(&mut s, "fsi.eulerian").is_none());
    assert!(refusal(&mut s).is_none_or(|m| !m.contains("FSI runs with")));
    s.case.setup.physics.0[0].eulerian = Some(Eulerian::air_bubbles());
    assert!(is_pressure_based(&s));
    let issue = check_error(&mut s, "fsi.eulerian").expect("the check names the Eulerian model");
    assert!(issue["message"].as_str().unwrap().contains("not with the Eulerian multiphase model"), "{issue}");
    assert!(issue["hint"].as_str().unwrap().contains("remove the FSI coupling"), "{issue}");
    advisor_says_cannot_run(&mut s);
    let said = refusal(&mut s).expect("the run builder refuses");
    assert!(said.contains("FSI runs with the pressure-based single-phase solver"), "{said}");
    take_fix(&mut s, &issue);
    assert!(s.case.setup.physics.0[0].eulerian.is_none());
    assert!(check_error(&mut s, "fsi.eulerian").is_none());
    assert!(refusal(&mut s).is_none_or(|m| !m.contains("FSI runs with")));
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn particles_run_with_the_pressure_based_solver_and_the_check_says_so() {
    let model = || json!({"physics": "Fluid", "particles": ParticleModel::default()});
    // the density-based solver
    let (mut s, dir) = ball("particles-density");
    execute(&mut s, "particles.set", model()).unwrap();
    density_based(&mut s);
    let issue = check_error(&mut s, "particles.density_based").expect("the check names the particles and the density-based solver");
    assert_eq!(error_rules(&mut s), ["particles.density_based"]);
    assert!(issue["message"].as_str().unwrap().contains("particles are tracked with the pressure-based finite-volume solver only"), "{issue}");
    assert_eq!(issue["node"], "physics/Fluid/particles", "{issue}");
    assert!(issue["hint"].as_str().unwrap().contains("switch the particles off"), "{issue}");
    advisor_says_cannot_run(&mut s);
    let said = refusal(&mut s).expect("the run builder refuses");
    assert!(said.contains("particles are tracked with the pressure-based finite-volume solver only"), "{said}");
    // the fix is the pressure-based solver
    take_fix(&mut s, &issue);
    assert!(is_pressure_based(&s));
    assert!(check_error(&mut s, "particles.density_based").is_none());
    assert_eq!(error_rules(&mut s), Vec::<String>::new());
    assert!(refusal(&mut s).is_none_or(|m| !m.contains("particles are tracked")));
    // and the density-based solver without particles has no such error
    density_based(&mut s);
    assert!(check_error(&mut s, "particles.density_based").is_some());
    execute(&mut s, "particles.set", json!({"physics": "Fluid", "particles": null})).unwrap();
    assert!(check_error(&mut s, "particles.density_based").is_none());
    std::fs::remove_dir_all(&dir).ok();

    // a free surface: already covered by particles.free_surface (and not doubled by the new rule)
    let (mut s, dir) = ball("particles-free-surface");
    free_surface(&mut s);
    execute(&mut s, "particles.set", model()).unwrap();
    let issue = check_error(&mut s, "particles.free_surface").expect("the check names the free surface");
    assert!(issue["fix"]["command"] == "particles.set", "{issue}");
    assert!(check_error(&mut s, "particles.density_based").is_none());
    let said = refusal(&mut s).expect("the run builder refuses");
    assert!(said.contains("particles are tracked with the pressure-based finite-volume solver only"), "{said}");
    std::fs::remove_dir_all(&dir).ok();
}
