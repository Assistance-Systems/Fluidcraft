// SPDX-License-Identifier: AGPL-3.0-or-later
//! Moving walls through the command layer: a wind tunnel's −Z face as a moving ground, a wall
//! that slides or turns (`boundary.motion`), what the checks say about a slip wall that moves,
//! old cases without wall motion, the lattice solver, which has no wall that turns with a zone,
//! and a slip wall's heat (a wall for heat, a symmetry plane a mirror).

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

/// A new case runs on the lattice solver. It slides a ground and turns a wheel, but has no rotating zones.
#[test]
fn the_lattice_solver_moves_walls_but_not_with_a_rotating_zone() {
    let mut s = ground_tunnel();
    let floor = "Tunnel sides \u{2212}Z";
    ok(&mut s, "boundary.set", json!({"region": "Tunnel", "name": floor, "kind": {"type": "wall", "slip": false}}));
    for motion in [json!({"type": "slides", "velocity": [25.0, 0.0, 0.0]}), json!({"type": "rotating", "rpm": 60.0, "origin": [0, 0, 0], "axis": [0, 0, 1]})] {
        ok(&mut s, "boundary.motion", json!({"region": "Tunnel", "name": floor, "motion": motion}));
        let check = ok(&mut s, "case.check", json!({}));
        assert!(check["issues"].as_array().unwrap().iter().all(|i| i["rule"] != "lbm.boundary_unsupported"), "{check}");
        assert_eq!(s.case.tunnel_opts().moving.iter().map(|w| w.surface.as_str()).collect::<Vec<_>>(), ["domain/z-"]);
    }

    let shape = json!({"type": "cylinder", "centre": [0, 0, 0], "axis": [0, 0, 1], "radius": 0.2, "length": 0.2});
    ok(&mut s, "zone.add", json!({"region": "Tunnel", "zone": {"name": "Rotor", "shape": shape, "model": {"type": "rotating", "rpm": 60.0}}}));
    ok(&mut s, "boundary.motion", json!({"region": "Tunnel", "name": floor, "motion": {"type": "with_zone", "zone": "Rotor"}}));
    let check = ok(&mut s, "case.check", json!({}));
    let issue = check["issues"].as_array().unwrap().iter().find(|i| i["rule"] == "lbm.boundary_unsupported" && i["message"].as_str().unwrap().contains("no rotating zones")).unwrap_or_else(|| panic!("{check}")).clone();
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

/// Between a ball and a ground the wind is some tenth faster than what came in. In the lowest cells of a lattice run a ground
/// that goes along with the wind slows it from there towards its own speed, and no further. One that stands still takes most
/// of it.
#[test]
fn a_ground_that_goes_along_takes_nothing_from_the_wind() {
    let floor = "Tunnel sides \u{2212}Z";
    let [goes_along, slips, stands] = ["goes along", "slips", "stands"].map(|ground| {
        let dir = std::env::temp_dir().join(format!("fluidcraft-ground-that-{ground}-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let stl = dir.join("ball.stl");
        fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 2)).unwrap();
        let mut s = Session::default();
        ok(&mut s, "geometry.import", json!({"path": stl, "unit": "m"}));
        ok(&mut s, "case.set", json!({"cells": 8, "device": "cpu", "speed": 5.0, "flow_throughs": 1.0, "out": dir.join("out")}));
        // (cells of 0.125 m, and a floor 1 m under the ball)
        ok(&mut s, "region.set", json!({"name": "Tunnel", "domain": {"unit": "metres", "x_min": 2.0, "x_max": 4.0, "y_min": 1.5, "y_max": 1.5, "z_min": 1.0, "z_max": 1.5}}));
        ok(&mut s, "boundary.split", json!({"region": "Tunnel", "name": "Tunnel sides"}));
        ok(&mut s, "boundary.set", json!({"region": "Tunnel", "name": floor, "kind": {"type": "wall", "slip": ground == "slips"}}));
        if ground == "goes along" {
            ok(&mut s, "boundary.motion", json!({"region": "Tunnel", "name": floor, "motion": {"type": "slides", "velocity": [5.0, 0.0, 0.0]}}));
        }
        ok(&mut s, "report.add", json!({"report": {"name": "Low", "type": "probe", "at": [1.5, 0.0, -1.4375], "quantity": "velocity_x"}}));
        ok(&mut s, "run.start", json!({}));
        let st = ok(&mut s, "run.status", json!({"wait_s": 300, "until_end": true}));
        assert_eq!(st["state"], "finished", "{st}");
        let low = ok(&mut s, "report.get", json!({}))["reports"]["Low"]["latest"].as_f64().unwrap();
        std::fs::remove_dir_all(&dir).unwrap();
        low / 5.0
    });
    println!("{goes_along} of the wind that came in, {slips} without friction, {stands} over a ground that stands still");
    assert!((1.0..slips).contains(&goes_along) && (1.05..1.15).contains(&slips) && stands < 0.5, "{goes_along}, {slips}, {stands}");
}

/// The walls of a part move and are rough on the lattice whether or not a report asks for the force on them. A stream lifts a
/// wheel whose top goes along with it, and not one that stands still.
#[test]
fn the_walls_of_a_part_move_and_are_rough_without_a_report_on_them() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-wheel-in-a-stream-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let mut s = Session::default();
    ok(&mut s, "parts.add", json!({"name": "Wheel", "source": {"type": "cylinder", "radius": 0.5, "length": 1.0, "axis": "y"}}));
    ok(&mut s, "case.set", json!({"cells": 8, "device": "cpu", "speed": 5.0, "flow_throughs": 1.0, "out": dir.join("out")}));
    ok(&mut s, "region.set", json!({"name": "Tunnel", "domain": {"unit": "metres", "x_min": 2.0, "x_max": 4.0, "y_min": 1.5, "y_max": 1.5, "z_min": 1.5, "z_max": 1.5}}));
    let run = |s: &mut Session| {
        ok(s, "run.start", json!({}));
        let st = ok(s, "run.status", json!({"wait_s": 300, "until_end": true}));
        assert_eq!(st["state"], "finished", "{st}");
        (ok(s, "report.get", json!({}))["reports"]["Lift force"]["latest"].as_f64().unwrap(), st["notes"].to_string())
    };
    let (still, _) = run(&mut s);
    ok(&mut s, "boundary.motion", json!({"region": "Tunnel", "name": "Part surface", "motion": {"type": "rotating", "rpm": 95.5, "origin": [0, 0, 0], "axis": [0, 1, 0]}}));
    let (turning, notes) = run(&mut s);
    println!("a stream lifts a wheel with {still:.3} N while it stands still, and with {turning:.3} N while it turns");
    assert!(!notes.contains("stands still"), "{notes}");
    assert!(turning > 1.0 && still.abs() < 0.2 * turning, "{still}, {turning}");

    ok(&mut s, "boundary.roughness", json!({"region": "Tunnel", "name": "Part surface", "roughness": {"type": "sand_grain", "height": 0.005}}));
    ok(&mut s, "physics.set", json!({"name": "Fluid", "wall_treatment": "wall_functions"}));
    ok(&mut s, "stopping.add", json!({"criterion": {"name": "Steps", "type": "steps", "steps": 20}}));
    let (_, notes) = run(&mut s);
    assert!(!notes.contains("no surface of that name") && !notes.contains("run as smooth"), "{notes}");
    let _ = std::fs::remove_dir_all(&dir);
}
