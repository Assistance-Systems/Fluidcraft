// SPDX-License-Identifier: AGPL-3.0-or-later
//! Moving walls through the command layer: a wind tunnel's −Z face as a moving ground, a wall
//! that slides or turns (`boundary.motion`), what the checks say about a slip wall that moves,
//! old cases without wall motion, the lattice solver's "not yet", and a slip wall's heat
//! (a wall for heat, a symmetry plane a mirror).

use fluidcraft_api::{execute, Session};
use serde_json::{json, Value};

fn ok(s: &mut Session, id: &str, p: Value) -> Value {
    execute(s, id, p).unwrap_or_else(|e| panic!("{id}: {e:?}")).json
}

fn ground_tunnel() -> Session {
    let mut s = Session::default();
    ok(&mut s, "case.set", json!({"speed": 25.0}));
    ok(&mut s, "boundary.split", json!({"region": "Tunnel", "name": "Tunnel sides"}));
    s
}

fn finite_volume(s: &mut Session) {
    ok(s, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "k_omega_sst"}}));
}

#[test]
fn a_tunnels_floor_becomes_a_moving_ground_at_the_free_stream_speed() {
    let mut s = ground_tunnel();
    finite_volume(&mut s);
    let floor = "Tunnel sides \u{2212}Z";
    // the shortcut Studio offers: no-slip wall, then a slide at the inlet's velocity
    let v = fluidcraft_case::rotation::free_stream_velocity(s.case.setup.regions.get(0).unwrap()).unwrap();
    assert_eq!(v, [25.0, 0.0, 0.0]);
    assert_eq!(fluidcraft_case::rotation::ground_boundary(s.case.setup.regions.get(0).unwrap()).map(|b| b.name.as_str()), Some(floor));
    ok(&mut s, "boundary.set", json!({"region": "Tunnel", "name": floor, "kind": {"type": "wall", "slip": false}}));
    ok(&mut s, "boundary.motion", json!({"region": "Tunnel", "name": floor, "motion": {"type": "slides", "velocity": v}}));
    let g = ok(&mut s, "setup.get", json!({}));
    let b = g["setup"]["regions"][0]["boundaries"].as_array().unwrap().iter().find(|b| b["name"] == floor).unwrap().clone();
    assert_eq!(b["motion"], json!({"type": "slides", "velocity": [25.0, 0.0, 0.0]}), "{b}");
    assert!(s.case.issues().iter().all(|i| !i.is_error()), "{:?}", s.case.issues());
    // the ground follows no one: a new tunnel speed does not move it (it is a value you set)
    ok(&mut s, "case.set", json!({"speed": 30.0}));
    let again = fluidcraft_case::rotation::free_stream_velocity(s.case.setup.regions.get(0).unwrap()).unwrap();
    assert_eq!(again, [30.0, 0.0, 0.0]);

    // undo takes the motion away, then the wall type
    ok(&mut s, "case.undo", json!({}));
    let motion = |s: &Session| s.case.setup.regions.get(0).unwrap().boundaries.by_name(floor).unwrap().motion.clone();
    assert!(motion(&s).is_some(), "undoing the speed change leaves the motion");
    ok(&mut s, "case.undo", json!({}));
    assert!(motion(&s).is_none(), "undoing the motion");
}

#[test]
fn only_a_no_slip_wall_moves_and_the_check_says_so_with_a_fix() {
    let mut s = ground_tunnel();
    let floor = "Tunnel sides \u{2212}Z";
    // a slip wall: refused by the command ...
    let e = execute(&mut s, "boundary.motion", json!({"region": "Tunnel", "name": floor, "motion": {"type": "slides", "velocity": [1.0, 0.0, 0.0]}}));
    assert!(e.is_err(), "a slip wall has no friction to pass motion on");
    let msg = format!("{:?}", e.err().unwrap());
    assert!(msg.contains("no-slip"), "{msg}");
    // ... and a case that has it (made by hand) is an error with a fix that removes the motion
    s.case.setup.regions.0[0].boundaries.0.iter_mut().find(|b| b.name == floor).unwrap().motion = Some(fluidcraft_case::rotation::WallMotion::Slides { velocity: [1.0, 0.0, 0.0] });
    let issues = s.case.setup.issues();
    let i = issues.iter().find(|i| i.rule == "boundary.motion_kind").expect("an issue for the slip wall that moves");
    assert!(i.message.contains("slides"), "{}", i.message);
    let fix = i.fix.as_ref().unwrap();
    ok(&mut s, &fix.command, fix.params.clone());
    assert!(s.case.setup.regions.get(0).unwrap().boundaries.by_name(floor).unwrap().motion.is_none());
    // a velocity that is not a number
    ok(&mut s, "boundary.set", json!({"region": "Tunnel", "name": floor, "kind": {"type": "wall", "slip": false}}));
    let nan = fluidcraft_case::rotation::WallMotion::Slides { velocity: [f64::NAN, 0.0, 0.0] };
    assert!(nan.problem().is_some());
}

#[test]
fn a_case_saved_before_wall_motion_opens_with_fixed_walls_and_a_rotating_wall_still_does_too() {
    let mut s = Session::default();
    let g = ok(&mut s, "setup.get", json!({}));
    assert!(g["setup"]["regions"][0]["boundaries"].as_array().unwrap().iter().all(|b| b.get("motion").is_none()), "walls at rest carry no motion key");
    let setup: fluidcraft_case::setup::Setup = serde_json::from_value(g["setup"].clone()).unwrap();
    assert!(setup.regions.get(0).unwrap().boundaries.iter().all(|b| b.motion.is_none()));
    let m: fluidcraft_case::rotation::WallMotion = serde_json::from_value(json!({"type": "rotating", "rpm": 30.0, "origin": [0, 0, 0], "axis": [0, 0, 1]})).unwrap();
    assert!(matches!(m, fluidcraft_case::rotation::WallMotion::Rotating { .. }));
}

#[test]
fn the_lattice_solver_says_not_yet_to_a_moving_wall() {
    let mut s = ground_tunnel();
    let floor = "Tunnel sides \u{2212}Z";
    ok(&mut s, "boundary.set", json!({"region": "Tunnel", "name": floor, "kind": {"type": "wall", "slip": false}}));
    ok(&mut s, "boundary.motion", json!({"region": "Tunnel", "name": floor, "motion": {"type": "slides", "velocity": [25.0, 0.0, 0.0]}}));
    // (a new case runs on the lattice solver)
    let check = ok(&mut s, "case.check", json!({}));
    let issue = check["issues"].as_array().unwrap().iter().find(|i| i["rule"] == "lbm.boundary_unsupported" && i["message"].as_str().unwrap().contains("moving walls")).unwrap_or_else(|| panic!("{check}")).clone();
    assert_eq!(check["can_run"], false, "{check}");
    assert!(issue["message"].as_str().unwrap().contains(floor), "{issue}");
    // the fix goes to the finite-volume solver, which has them
    ok(&mut s, issue["fix"]["command"].as_str().unwrap(), issue["fix"]["params"].clone());
    let check = ok(&mut s, "case.check", json!({}));
    assert!(check["issues"].as_array().unwrap().iter().all(|i| i["rule"] != "lbm.boundary_unsupported"), "{check}");
}

#[test]
fn a_symmetry_plane_ignores_a_heat_condition_and_a_slip_wall_keeps_it() {
    let mut s = ground_tunnel();
    ok(&mut s, "energy.set", json!({"physics": "Fluid", "energy": {"initial_temperature": 288.15}}));
    ok(&mut s, "boundary.thermal", json!({"region": "Tunnel", "name": "Tunnel sides \u{2212}Z", "thermal": {"type": "temperature", "value": 320.0}}));
    assert!(s.case.setup.issues().iter().all(|i| i.rule != "boundary.thermal_symmetry"), "a slip wall takes a temperature");
    ok(&mut s, "boundary.set", json!({"region": "Tunnel", "name": "Tunnel sides \u{2212}Z", "kind": {"type": "symmetry"}}));
    let i = s.case.setup.issues().into_iter().find(|i| i.rule == "boundary.thermal_symmetry").expect("a mirror takes no heat condition");
    assert!(i.message.contains("mirror"), "{}", i.message);
    let fix = i.fix.unwrap();
    ok(&mut s, &fix.command, fix.params);
    assert!(s.case.setup.issues().iter().all(|i| i.rule != "boundary.thermal_symmetry"));
}
