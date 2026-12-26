// SPDX-License-Identifier: AGPL-3.0-or-later
//! A finite-volume case runs through the same commands as a lattice Boltzmann one: the run
//! engine drives the solver contract, and the run writes the common result folder.

use fluidcraft_api::{execute, Session};
use serde_json::json;

/// A laminar steady finite-volume case around a ball, ten iterations, results in `dir`.
fn steady_ball(dir: &std::path::Path) -> Session {
    let _ = std::fs::remove_dir_all(dir);
    std::fs::create_dir_all(dir).unwrap();
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 2)).unwrap();
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    execute(&mut s, "case.set", json!({"speed": 1.0, "out": dir.join("out")})).unwrap();
    execute(&mut s, "mesh.add", json!({"mesh": {"name": "Block", "type": "polyhedral", "source": "block", "cells": [8, 4, 4]}})).unwrap();
    execute(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "laminar"}})).unwrap();
    execute(&mut s, "solver.use_mesh", json!({"mesh": "Block"})).unwrap();
    // laminar, steady, no-slip tunnel walls: what the FV solver runs today
    execute(&mut s, "physics.set", json!({"name": "Fluid", "time": "steady", "turbulence": "laminar"})).unwrap();
    execute(&mut s, "boundary.set", json!({"region": "Tunnel", "name": "Tunnel sides", "kind": {"type": "wall", "slip": false}})).unwrap();
    execute(&mut s, "stopping.add", json!({"criterion": {"name": "Ten", "type": "steps", "steps": 10}})).unwrap();
    s
}

/// The equations of the latest residuals `run.status` returned, in alphabetical order.
fn residual_names(st: &serde_json::Value) -> Vec<String> {
    st["residuals"]["values"].as_object().map(|m| m.keys().cloned().collect()).unwrap_or_default()
}

#[test]
fn a_steady_fv_case_runs_through_the_commands() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-fv-run-{}", std::process::id()));
    let mut s = steady_ball(&dir);
    let check = execute(&mut s, "case.check", json!({})).unwrap().json;
    assert_eq!(check["can_run"], true, "{check}");

    execute(&mut s, "run.start", json!({})).unwrap();
    let st = execute(&mut s, "run.status", json!({"wait_s": 120, "until_end": true})).unwrap().json;
    assert_eq!(st["state"], "finished", "{st}");
    assert!(st["summary"].as_str().unwrap().contains("Finite volume"), "{st}");
    // automatic precision: double for the finite-volume solver
    assert_eq!(st["device"], "CPU, double precision", "{st}");
    // the case's own ten steps, or its residual limit (solver.set gave it one)
    assert!(["Ten", "Residual limit"].contains(&st["reason"].as_str().unwrap()), "{st}");

    let g = execute(&mut s, "results.get", json!({"samples": true})).unwrap().json;
    let m = &g["manifest"];
    assert_eq!(m["solver"], "fv_rans", "{m}");
    assert_eq!(m["state"], "finished");
    assert!(m["steps"].as_u64().unwrap() >= 1 && m["steps"].as_u64().unwrap() <= 10, "{m}");
    assert_eq!(m["history"].as_array().unwrap().len(), 1);
    let rows = g["rows"].as_array().unwrap();
    assert!(!rows.is_empty() && rows.iter().all(|r| r.as_array().unwrap().iter().all(|v| v.as_f64().unwrap().is_finite())), "{g}");
    // pictures of FV fields are not there yet: refused at once, not after a timeout
    let t = std::time::Instant::now();
    assert!(execute(&mut s, "scene.render", json!({"plane": "xy"})).is_err());
    assert!(t.elapsed().as_secs() < 10);
    // the velocity-plane scenes are drawn from the finite-volume fields, coloured by velocity
    for name in ["Velocity, Z section", "Velocity, Y section"] {
        let pic = execute(&mut s, "scene.render", json!({"scene": name, "width": 320, "height": 200})).unwrap();
        assert_eq!(pic.images.len(), 1, "{name}");
        let scales = pic.json["colour_scales"].as_array().unwrap();
        assert!(
            scales.iter().any(|c| c["field"].as_str().unwrap().starts_with("Velocity") && c["max"].as_f64().unwrap() > 0.1 && c["min"].as_f64().unwrap() >= 0.0),
            "{name}: {}",
            pic.json
        );
        // (this block mesh has no part cut out, so only the part may be missing)
        assert!(pic.json["notes"].as_array().unwrap().iter().all(|n| n.as_str().unwrap().contains("\"Part\"")), "{name}: {}", pic.json);
    }
    std::fs::remove_dir_all(&dir).ok();
}

/// Single precision for the finite-volume solver is mixed precision, and it runs: no warning,
/// and the run says what it computed in.
#[test]
fn a_steady_fv_case_runs_in_mixed_precision() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-fv-mixed-{}", std::process::id()));
    let mut s = steady_ball(&dir);
    let r = execute(&mut s, "value.set", json!({"node": "solvers/solver", "field": "precision", "value": "Single"})).unwrap().json;
    assert_eq!((r["value"].as_str(), r["locked"].as_bool()), (Some("single"), Some(true)), "{r}");
    assert_eq!(r["label"], "mixed (32-bit solves)", "{r}");
    assert!(!r["explain"].as_str().unwrap().contains("not available"), "{r}");
    assert!(s.case.issues().iter().all(|i| i.rule != "solver.precision_unavailable"));
    let check = execute(&mut s, "case.check", json!({})).unwrap().json;
    assert_eq!(check["can_run"], true, "{check}");

    execute(&mut s, "run.start", json!({})).unwrap();
    let st = execute(&mut s, "run.status", json!({"wait_s": 120, "until_end": true})).unwrap().json;
    assert_eq!(st["state"], "finished", "{st}");
    assert_eq!(st["device"], "CPU, mixed precision", "{st}");
    let notes = s.run.as_ref().unwrap().progress(|p| p.notes.clone());
    assert!(notes.iter().any(|n| n.starts_with("mixed precision: ") && n.contains("in 32 bits")), "{notes:?}");
    let g = execute(&mut s, "results.get", json!({})).unwrap().json;
    assert_eq!(g["manifest"]["device"], "CPU, mixed precision", "{g}");
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn a_free_surface_sea_runs_through_the_commands() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-vof-run-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let hull = dir.join("hull.stl");
    fluidcraft::stl::write_stl(&hull, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 1)).unwrap();
    let mut s = Session::default();
    let inputs = json!({"template": "free_fall_lifeboat", "hull": hull, "scale": 1.0, "mass": 400.0, "cg": [0.0, 0.0, 0.0], "inertia": [50.0, 50.0, 50.0], "drop_height": 2.0, "ramp_angle": 0.61, "slide_length": 1.0});
    execute(&mut s, "template.apply", json!({"inputs": inputs})).unwrap();
    execute(&mut s, "case.set", json!({"out": dir.join("out")})).unwrap();
    execute(&mut s, "mesh.add", json!({"mesh": {"name": "Block", "type": "polyhedral", "source": "block", "cells": [6, 6, 6]}})).unwrap();
    execute(&mut s, "solver.use_mesh", json!({"mesh": "Block"})).unwrap();
    execute(&mut s, "stopping.add", json!({"criterion": {"name": "Three", "type": "steps", "steps": 3}})).unwrap();
    // the run records the boat's motion
    execute(&mut s, "run.autosave", json!({"every_steps": 2, "every_minutes": 0, "keep": 2})).unwrap();
    execute(&mut s, "run.start", json!({})).unwrap();
    let st = execute(&mut s, "run.status", json!({"wait_s": 300, "until_end": true})).unwrap().json;
    assert_eq!(st["state"], "finished", "{st}");
    assert!(st["summary"].as_str().unwrap().contains("free surface"), "{st}");
    // the template's physics has k-ω SST, but this block mesh has no no-slip wall (the hull is
    // not meshed): the run is laminar and says so, as the run's warnings in its summary
    let summary = st["summary"].as_str().unwrap();
    let (name, warnings) = summary.split_once("; warning: ").unwrap_or((summary, ""));
    assert!(!name.contains("SST"), "{summary}");
    assert!(warnings.contains("k-ω SST is on in the physics, but the run is laminar") && warnings.contains("no-slip wall"), "{summary}");
    let g = execute(&mut s, "results.get", json!({})).unwrap().json;
    assert_eq!(g["manifest"]["solver"], "fv_rans");
    assert_eq!(g["manifest"]["steps"], 3, "{g}");

    // one line of the boat's motion per time step
    let folder = std::path::PathBuf::from(g["folder"].as_str().unwrap());
    let body = fluidcraft_case::results::read_body(&folder).unwrap();
    assert_eq!(body.len(), 3);
    assert!(body.windows(2).all(|w| w[1].0 > w[0].0), "{body:?}");
    assert!(body.iter().all(|(_, b)| b.pos.iter().chain(&b.quat).chain(&b.acc).chain(&b.alpha).all(|v| v.is_finite())), "{body:?}");
    execute(&mut s, "report.html", json!({"path": dir.join("report.html")})).unwrap();

    // continued from the restart file of step 2 for longer: the motion before it comes along
    let restart = g["manifest"]["restarts"].as_array().unwrap().iter().find(|h| h["step"] == 2).unwrap_or_else(|| panic!("no restart file of step 2: {g}"));
    execute(&mut s, "stopping.enable", json!({"name": "Three", "enabled": false})).unwrap();
    execute(&mut s, "stopping.add", json!({"criterion": {"name": "Five", "type": "steps", "steps": 5}})).unwrap();
    execute(&mut s, "run.resume", json!({"file": folder.join(restart["file"].as_str().unwrap())})).unwrap();
    let st = execute(&mut s, "run.status", json!({"wait_s": 300, "until_end": true})).unwrap().json;
    assert_eq!(st["state"], "finished", "{st}");
    let g2 = execute(&mut s, "results.get", json!({})).unwrap().json;
    assert_eq!(g2["manifest"]["steps"], 5, "{g2}");
    let body2 = fluidcraft_case::results::read_body(std::path::Path::new(g2["folder"].as_str().unwrap())).unwrap();
    assert_eq!(body2.len(), 5, "{body2:?}");
    assert_eq!(body2[..2], body[..2], "the first run's motion up to the restart");
    assert!(body2.windows(2).all(|w| w[1].0 > w[0].0), "{body2:?}");
    std::fs::remove_dir_all(&dir).ok();
}

/// The free-fall lifeboat template on a coarse block mesh, for three steps, results in `dir`. The hull is not in that mesh, so the sea
/// floor is made a no-slip wall: the template's k-ω SST needs one to measure the wall distance from.
fn lifeboat_over_blocks(dir: &std::path::Path) -> Session {
    let _ = std::fs::remove_dir_all(dir);
    std::fs::create_dir_all(dir).unwrap();
    let hull = dir.join("hull.stl");
    fluidcraft::stl::write_stl(&hull, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 1)).unwrap();
    let mut s = Session::default();
    // as in Studio's session: the run then hands its fields to the session, which the advisor reads
    // (a session without a tap keeps none, and the advisor has no wall y+ to judge)
    s.tap = Some(std::sync::Arc::new(|_: u64, _: fluidcraft_api::run::RunEvent| {}));
    let inputs = json!({"template": "free_fall_lifeboat", "hull": hull, "scale": 1.0, "mass": 400.0, "cg": [0.0, 0.0, 0.0], "inertia": [50.0, 50.0, 50.0], "drop_height": 2.0, "ramp_angle": 0.61, "slide_length": 1.0});
    execute(&mut s, "template.apply", json!({"inputs": inputs})).unwrap();
    execute(&mut s, "case.set", json!({"out": dir.join("out")})).unwrap();
    execute(&mut s, "mesh.add", json!({"mesh": {"name": "Block", "type": "polyhedral", "source": "block", "cells": [6, 6, 6]}})).unwrap();
    execute(&mut s, "solver.use_mesh", json!({"mesh": "Block"})).unwrap();
    // the water moves along the floor in waves: the floor stands still, whatever the hull does
    let water = s.case.setup.physics.get(0).unwrap().name.clone();
    execute(&mut s, "waves.set", json!({"physics": water, "waves": {"wave": {"kind": "regular", "height": 1.0, "period": 8.0}}})).unwrap();
    // the model needs a no-slip wall to measure the wall distance from: the hull is not in this mesh
    execute(&mut s, "boundary.set", json!({"region": "Sea", "name": "Sea floor", "kind": {"type": "wall", "slip": false}})).unwrap();
    execute(&mut s, "stopping.add", json!({"criterion": {"name": "Three", "type": "steps", "steps": 3}})).unwrap();
    s
}

/// The launch leaves the boat above the water with its bow 58° down. A mesh that is not made for that pose is drawn round the boat as its
/// geometry is, level, and the run starts with that mesh turned with the boat. It used to start with the mesh as drawn: the first time
/// step, 0.01 s, then turned the whole mesh by those 58° through a sea at rest, at a Courant number of 24.
#[test]
fn a_launched_boat_starts_with_its_mesh_where_the_launch_leaves_it() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-vof-launched-{}", std::process::id()));
    let mut s = lifeboat_over_blocks(&dir);
    execute(&mut s, "run.start", json!({})).unwrap();
    let st = execute(&mut s, "run.status", json!({"wait_s": 300, "until_end": true})).unwrap().json;
    assert_eq!(st["state"], "finished", "{st}");
    let folder = execute(&mut s, "results.get", json!({})).unwrap().json["folder"].as_str().unwrap().to_string();
    let (names, rows) = fluidcraft_case::results::read_samples(std::path::Path::new(&folder)).unwrap();
    let k = names.iter().position(|n| n.starts_with("Maximum Courant number")).unwrap_or_else(|| panic!("{names:?}"));
    let courant: Vec<f64> = rows.iter().map(|r| r[k]).collect();
    let set = s.run.as_ref().unwrap().progress(|p| p.fields.clone()).expect("the session kept the run's fields");
    let fastest = set.zones.iter().filter_map(|z| z.field("Velocity")).flat_map(|f| f.values.iter().copied()).filter(|v| v.is_finite()).fold(0.0f64, |m, v| m.max(v.abs()));
    println!("Courant numbers {courant:?}, the sea's highest speed {fastest} m/s");
    // the boat falls at 6.4 m/s and turns at 0.9 rad/s: the far ends of the mesh, 42 m off, pass the water at 40 m/s in cells 1.5 m high,
    // which is a Courant number of 0.27
    assert!(courant.len() == 3 && courant.iter().all(|c| *c < 0.3), "Courant numbers {courant:?}");
    assert!(fastest < 0.5, "the sea is at rest: {fastest} m/s");
    std::fs::remove_dir_all(&dir).ok();
}

/// A wind tunnel whose physics gets a free surface was "ready to run", and filled with water: it starts with air alone,
/// its inlet lets water in from top to bottom, and its outlet holds none back. The check says the three in turn, and with
/// their fixes it is a towing tank: the water stands where it stood, and water and air pass at the tank's speed.
#[test]
fn a_wind_tunnel_becomes_a_towing_tank_through_the_commands() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-vof-tank-{}", std::process::id()));
    let mut s = steady_ball(&dir);
    s.tap = Some(std::sync::Arc::new(|_: u64, _: fluidcraft_api::run::RunEvent| {}));
    let ok = |s: &mut Session, name: &str, args: serde_json::Value| execute(s, name, args.clone()).unwrap_or_else(|e| panic!("{name} {args}: {e:?}")).json;
    ok(&mut s, "case.set", json!({"speed": 2.0}));
    ok(&mut s, "boundary.set", json!({"region": "Tunnel", "name": "Tunnel sides", "kind": {"type": "wall", "slip": true}}));
    ok(
        &mut s,
        "physics.set",
        json!({"name": "Fluid", "time": "transient", "gravity": [0.0, 0.0, -9.80665], "phases": {"type": "free_surface", "liquid": "Water", "gas": "Air", "compressible_gas": false}}),
    );
    ok(&mut s, "stopping.enable", json!({"name": "Ten", "enabled": false}));
    ok(&mut s, "stopping.add", json!({"criterion": {"name": "Hundred", "type": "steps", "steps": 100}}));
    let ours = ["physics.starts_without_water", "boundary.inlet_water_everywhere", "boundary.outlet_drains"];
    let mut said = vec![];
    while let Some(i) = ok(&mut s, "run.preflight", json!({}))["issues"].as_array().unwrap().iter().find(|i| ours.contains(&i["rule"].as_str().unwrap_or(""))).cloned() {
        ok(&mut s, i["fix"]["command"].as_str().unwrap(), i["fix"]["params"].clone());
        said.push(i["rule"].as_str().unwrap().to_string());
        assert!(said.len() <= 3, "{said:?}");
    }
    assert_eq!(said, ours);
    assert_eq!(ok(&mut s, "run.preflight", json!({}))["can_run"], true);
    ok(&mut s, "run.start", json!({}));
    let st = ok(&mut s, "run.status", json!({"wait_s": 300, "until_end": true}));
    assert!(st["state"] == "finished" && st["step"] == 100, "{st}");
    // what the run sees itself: a ship's waves would come back from the end of the tank
    assert!(st["summary"].as_str().unwrap().contains("Waves reflect from the open side 'domain/x+'"), "{st}");
    assert!(st["residuals"]["values"]["water volume error"].as_f64().unwrap() < 1e-12, "{st}");
    let set = s.run.as_ref().unwrap().progress(|p| p.fields.clone()).expect("the session kept the run's fields");
    let field = |name: &str| set.zones.iter().find_map(|z| z.field(name)).unwrap_or_else(|| panic!("no {name}")).values.to_vec();
    let (u, water) = (field("Velocity"), field("Water fraction"));
    let off = u.chunks(3).flat_map(|u| [u[0] - 2.0, u[1], u[2]]).fold(0.0f64, |a, v| a.max(v.abs()));
    assert!(off < 1e-9, "water and air pass at 2 m/s: {off} m/s off");
    // the calm water's surface is at 0 m, in the middle of the tank or between two layers of cells
    assert!(water.contains(&0.0) && water.contains(&1.0), "{water:?}");
    std::fs::remove_dir_all(&dir).ok();
}

/// The advisor reads the wall y+ of a finished run from the cell field of that name. A free-surface
/// run gave it on the wall faces only, so a ship case (a hull in a sea) got no y+ advice after its
/// run. Here the sea floor under the boat slides at 5 m/s (in a sea at rest a floor at rest has no
/// y+): k-ω SST runs, and its wall y+ is in the run's fields, in the saved ones, and in the advice.
#[test]
fn a_free_surface_run_with_a_wall_gets_the_wall_y_plus_advice() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-vof-yplus-{}", std::process::id()));
    let mut s = lifeboat_over_blocks(&dir);
    execute(&mut s, "boundary.motion", json!({"region": "Sea", "name": "Sea floor", "motion": {"type": "slides", "velocity": [5.0, 0.0, 0.0]}})).unwrap();
    execute(&mut s, "run.start", json!({})).unwrap();
    let st = execute(&mut s, "run.status", json!({"wait_s": 300, "until_end": true})).unwrap().json;
    assert_eq!(st["state"], "finished", "{st}");
    assert!(st["summary"].as_str().unwrap().contains("k-ω SST"), "the run has the model: {st}");
    // the fields the run saved have the wall y+ of its cells
    let saved = execute(&mut s, "results.fields", json!({})).unwrap().json;
    let names: Vec<&str> = saved["fields"].as_array().unwrap().iter().filter_map(|f| f["name"].as_str()).collect();
    assert!(names.contains(&"Wall y+"), "{names:?}");
    // the run's last fields have it too, in the wall cells only
    let set = s.run.as_ref().unwrap().progress(|p| p.fields.clone()).expect("the session kept the run's fields");
    let y: Vec<f64> = set.zones.iter().filter_map(|z| z.field("Wall y+")).flat_map(|f| f.values.iter().copied()).filter(|v| v.is_finite()).collect();
    assert!(y.iter().any(|v| *v > 0.0) && y.len() <= 6 * 6, "wall y+ in {} cells (the floor has 36 faces): {y:?}", y.len());
    // the coarse floor cells are far above the log layer: the advisor says so after the run
    let a = execute(&mut s, "advice.list", json!({})).unwrap().json;
    let issue = ["issues", "advice", "accepted"].iter().filter_map(|k| a[k].as_array()).flatten().find(|i| i["rule"] == "bp.mesh.wall_y_plus").unwrap_or_else(|| panic!("no wall y+ advice after the run: {a}"));
    assert!(issue["message"].as_str().unwrap().contains("wall y+ was"), "{issue}");
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn an_automated_mesh_runs_around_the_part() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-fv-auto-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 3)).unwrap();
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    execute(&mut s, "case.set", json!({"speed": 1.0, "out": dir.join("out")})).unwrap();
    execute(&mut s, "mesh.add", json!({"mesh": {"name": "Auto", "type": "polyhedral", "source": "automated", "base_size": 0.5, "prism_layers": 3}})).unwrap();
    execute(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "laminar"}})).unwrap();
    execute(&mut s, "solver.use_mesh", json!({"mesh": "Auto"})).unwrap();
    execute(&mut s, "physics.set", json!({"name": "Fluid", "time": "steady", "turbulence": "laminar"})).unwrap();
    execute(&mut s, "boundary.set", json!({"region": "Tunnel", "name": "Tunnel sides", "kind": {"type": "wall", "slip": false}})).unwrap();
    execute(&mut s, "stopping.add", json!({"criterion": {"name": "Five", "type": "steps", "steps": 5}})).unwrap();
    let check = execute(&mut s, "case.check", json!({})).unwrap().json;
    assert_eq!(check["can_run"], true, "{check}");

    // the same mesh the run makes, with its plan and quality
    let (plan, auto) = fluidcraft_api::fv::automated_mesh(&s.case).unwrap();
    assert!(!plan.base_size.is_auto() && plan.surface_size.value == 0.5 / 16.0);
    let q = &auto.quality;
    assert!(q.cells > 1_000 && q.min_volume > 0.0 && q.max_non_orthogonality < 89.0, "{q:?}");
    assert_eq!(auto.layers.prism_cells, 3 * auto.mesh.patch("Part/surface").unwrap().len, "{:?}", auto.layers);
    assert!(auto.mesh.patch("Part/surface").is_some_and(|p| p.len > 100));

    execute(&mut s, "run.start", json!({})).unwrap();
    let st = execute(&mut s, "run.status", json!({"wait_s": 300, "until_end": true})).unwrap().json;
    assert_eq!(st["state"], "finished", "{st}");
    let g = execute(&mut s, "results.get", json!({"samples": true})).unwrap().json;
    let rows = g["rows"].as_array().unwrap();
    assert!(!rows.is_empty() && rows.iter().all(|r| r.as_array().unwrap().iter().all(|v| v.as_f64().unwrap().is_finite())), "{g}");
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn a_rans_run_checks_the_wall_y_plus_against_the_wall_treatment() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-fv-yplus-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 2)).unwrap();
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    execute(&mut s, "case.set", json!({"speed": 1.0, "out": dir.join("out")})).unwrap();
    execute(&mut s, "mesh.add", json!({"mesh": {"name": "Block", "type": "polyhedral", "source": "block", "cells": [8, 4, 4]}})).unwrap();
    execute(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "k_omega_sst"}})).unwrap();
    execute(&mut s, "solver.use_mesh", json!({"mesh": "Block"})).unwrap();
    // low y+ on a mesh far too coarse for it: the run says so at the end, with the fix
    execute(&mut s, "physics.set", json!({"name": "Fluid", "time": "steady", "turbulence": "k_omega_sst", "wall_treatment": "low_y_plus"})).unwrap();
    execute(&mut s, "boundary.set", json!({"region": "Tunnel", "name": "Tunnel sides", "kind": {"type": "wall", "slip": false}})).unwrap();
    execute(&mut s, "stopping.add", json!({"criterion": {"name": "Ten", "type": "steps", "steps": 10}})).unwrap();
    execute(&mut s, "run.start", json!({})).unwrap();
    let st = execute(&mut s, "run.status", json!({"wait_s": 120, "until_end": true})).unwrap().json;
    assert_eq!(st["state"], "finished", "{st}");
    let notes: Vec<&str> = st["notes"].as_array().unwrap().iter().filter_map(|n| n.as_str()).collect();
    let y = notes.iter().find(|n| n.starts_with("Wall y+")).unwrap_or_else(|| panic!("no wall y+ note: {st}"));
    println!("{y}");
    assert!(y.contains("Low y+") && y.contains("choose the all-y+ wall treatment"), "{y}");
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn spalart_allmaras_runs_through_the_commands() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-fv-sa-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 2)).unwrap();
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    execute(&mut s, "case.set", json!({"speed": 1.0, "out": dir.join("out")})).unwrap();
    execute(&mut s, "mesh.add", json!({"mesh": {"name": "Block", "type": "polyhedral", "source": "block", "cells": [8, 4, 4]}})).unwrap();
    execute(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "spalart_allmaras"}})).unwrap();
    execute(&mut s, "solver.use_mesh", json!({"mesh": "Block"})).unwrap();
    execute(&mut s, "physics.set", json!({"name": "Fluid", "time": "steady", "turbulence": "spalart_allmaras"})).unwrap();
    execute(&mut s, "boundary.set", json!({"region": "Tunnel", "name": "Tunnel sides", "kind": {"type": "wall", "slip": false}})).unwrap();
    execute(&mut s, "stopping.add", json!({"criterion": {"name": "Ten", "type": "steps", "steps": 10}})).unwrap();
    execute(&mut s, "run.start", json!({})).unwrap();
    let st = execute(&mut s, "run.status", json!({"wait_s": 120, "until_end": true})).unwrap().json;
    assert_eq!(st["state"], "finished", "{st}");
    assert!(st["summary"].as_str().unwrap().contains("Spalart–Allmaras"), "{st}");
    let notes: Vec<&str> = st["notes"].as_array().unwrap().iter().filter_map(|n| n.as_str()).collect();
    assert!(notes.iter().any(|n| n.starts_with("Wall y+") && n.contains("All y+")), "{st}");
    // one turbulence residual, ν̃'s, beside the flow's; the residual monitor lists the same
    assert_eq!(residual_names(&st), ["Ux", "Uy", "Uz", "continuity", "nu_tilde", "p"], "{st}");
    let mut predicted = s.case.residual_equations();
    predicted.sort();
    assert_eq!(residual_names(&st), predicted);
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn realizable_k_epsilon_runs_through_the_commands() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-fv-rke-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 2)).unwrap();
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    execute(&mut s, "case.set", json!({"speed": 1.0, "out": dir.join("out")})).unwrap();
    execute(&mut s, "mesh.add", json!({"mesh": {"name": "Block", "type": "polyhedral", "source": "block", "cells": [8, 4, 4]}})).unwrap();
    execute(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "realizable_k_epsilon"}})).unwrap();
    execute(&mut s, "solver.use_mesh", json!({"mesh": "Block"})).unwrap();
    execute(&mut s, "physics.set", json!({"name": "Fluid", "time": "steady", "turbulence": "realizable_k_epsilon"})).unwrap();
    execute(&mut s, "boundary.set", json!({"region": "Tunnel", "name": "Tunnel sides", "kind": {"type": "wall", "slip": false}})).unwrap();
    execute(&mut s, "stopping.add", json!({"criterion": {"name": "Ten", "type": "steps", "steps": 10}})).unwrap();
    execute(&mut s, "run.start", json!({})).unwrap();
    let st = execute(&mut s, "run.status", json!({"wait_s": 120, "until_end": true})).unwrap().json;
    assert_eq!(st["state"], "finished", "{st}");
    assert!(st["summary"].as_str().unwrap().contains("Realizable k-ε"), "{st}");
    let notes: Vec<&str> = st["notes"].as_array().unwrap().iter().filter_map(|n| n.as_str()).collect();
    assert!(notes.iter().any(|n| n.starts_with("Wall y+")), "{st}");
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn wilcox_k_omega_runs_through_the_commands() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-fv-kw-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 2)).unwrap();
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    execute(&mut s, "case.set", json!({"speed": 1.0, "out": dir.join("out")})).unwrap();
    execute(&mut s, "mesh.add", json!({"mesh": {"name": "Block", "type": "polyhedral", "source": "block", "cells": [8, 4, 4]}})).unwrap();
    execute(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "k_omega"}})).unwrap();
    execute(&mut s, "solver.use_mesh", json!({"mesh": "Block"})).unwrap();
    execute(&mut s, "physics.set", json!({"name": "Fluid", "time": "steady", "turbulence": "k_omega"})).unwrap();
    execute(&mut s, "boundary.set", json!({"region": "Tunnel", "name": "Tunnel sides", "kind": {"type": "wall", "slip": false}})).unwrap();
    execute(&mut s, "stopping.add", json!({"criterion": {"name": "Ten", "type": "steps", "steps": 10}})).unwrap();
    execute(&mut s, "run.start", json!({})).unwrap();
    let st = execute(&mut s, "run.status", json!({"wait_s": 120, "until_end": true})).unwrap().json;
    assert_eq!(st["state"], "finished", "{st}");
    assert!(st["summary"].as_str().unwrap().contains("Standard k-ω (Wilcox 2006)"), "{st}");
    let notes: Vec<&str> = st["notes"].as_array().unwrap().iter().filter_map(|n| n.as_str()).collect();
    assert!(notes.iter().any(|n| n.starts_with("Wall y+")), "{st}");
    // k's and ω's residuals beside the flow's
    assert_eq!(residual_names(&st), ["Ux", "Uy", "Uz", "continuity", "k", "omega", "p"], "{st}");
    let mut predicted = s.case.residual_equations();
    predicted.sort();
    assert_eq!(residual_names(&st), predicted);
    std::fs::remove_dir_all(&dir).ok();
}

/// A supersonic ball: the density-based solver picked through the commands, the tunnel's
/// inlet made a Mach 2 free stream. The physics follows the solver (an inviscid, steady ideal
/// gas with heat), and the run writes the gas fields.
#[test]
fn a_compressible_case_runs_through_the_commands() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-fv-gas-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 2)).unwrap();
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    execute(&mut s, "case.set", json!({"speed": 1.0, "out": dir.join("out")})).unwrap();
    execute(&mut s, "mesh.add", json!({"mesh": {"name": "Block", "type": "polyhedral", "source": "block", "cells": [8, 4, 4]}})).unwrap();
    execute(&mut s, "solver.set", json!({"method": {"method": "fv_density", "flux": "hlle"}})).unwrap();
    execute(&mut s, "solver.use_mesh", json!({"mesh": "Block"})).unwrap();
    let phys = s.case.setup.physics.get(0).unwrap();
    assert_eq!(phys.turbulence, fluidcraft_case::setup::Turbulence::Inviscid);
    assert_eq!(phys.time, fluidcraft_case::setup::Time::Steady);
    assert_eq!(phys.equation_of_state, fluidcraft_case::setup::EquationOfState::air());
    assert!(phys.energy.is_some());
    // an inlet at 1 m/s in an ideal gas is a free stream too; make it Mach 2
    execute(&mut s, "boundary.set", json!({"region": "Tunnel", "name": "Inlet", "kind": {"type": "free_stream", "mach": 2.0, "direction": [1.0, 0.0, 0.0], "temperature": 288.15}})).unwrap();
    execute(&mut s, "stopping.add", json!({"criterion": {"name": "Ten", "type": "steps", "steps": 10}})).unwrap();
    let check = execute(&mut s, "case.check", json!({})).unwrap().json;
    assert_eq!(check["can_run"], true, "{check}");
    // the gas compresses on this solver: no warning that the density is constant at Mach 2
    let advice = execute(&mut s, "advice.list", json!({})).unwrap().json;
    let rules: Vec<&str> = advice["advice"].as_array().unwrap().iter().filter_map(|i| i["rule"].as_str()).collect();
    assert!(!rules.iter().any(|r| r.starts_with("bp.physics.compressibility") || r.starts_with("bp.physics.shock_waves")), "{rules:?}");
    // the tunnel's slip sides reflect the bow shock; the advisor's fix makes them a free stream
    let side = advice["advice"].as_array().unwrap().iter().find(|i| i["rule"] == "bp.boundary.reflecting_sides").expect("the sides reflect the shock").clone();
    assert_eq!(side["node"], "regions/Tunnel/Tunnel sides", "{side}");
    execute(&mut s, side["fix"]["command"].as_str().unwrap(), side["fix"]["params"].clone()).unwrap();
    let sides = &s.case.setup.regions.get(0).unwrap().boundaries.iter().find(|b| b.name == "Tunnel sides").unwrap().kind;
    assert!(
        matches!(sides, fluidcraft_case::setup::BoundaryKind::FreeStream { mach, direction, pressure, temperature }
            if (mach - 2.0).abs() < 1e-12 && *direction == [1.0, 0.0, 0.0] && pressure.abs() < 1e-9 && (temperature - 288.15).abs() < 1e-9),
        "{sides:?}"
    );
    let again = execute(&mut s, "advice.list", json!({})).unwrap().json;
    assert!(!again["advice"].as_array().unwrap().iter().any(|i| i["rule"] == "bp.boundary.reflecting_sides"), "{again}");

    execute(&mut s, "run.start", json!({})).unwrap();
    let st = execute(&mut s, "run.status", json!({"wait_s": 120, "until_end": true})).unwrap().json;
    assert_eq!(st["state"], "finished", "{st}");
    assert!(st["summary"].as_str().unwrap().contains("density-based"), "{st}");
    let g = execute(&mut s, "results.get", json!({"samples": true})).unwrap().json;
    assert_eq!(g["manifest"]["solver"], "fv_density", "{g}");
    let rows = g["rows"].as_array().unwrap();
    assert!(!rows.is_empty() && rows.iter().all(|r| r.as_array().unwrap().iter().all(|v| v.as_f64().unwrap().is_finite())), "{g}");
    let pic = execute(&mut s, "scene.render", json!({"scene": "Velocity, Y section", "width": 320, "height": 200})).unwrap();
    assert_eq!(pic.images.len(), 1);
    // back to the pressure-based solver: the density is constant again
    execute(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "laminar"}})).unwrap();
    assert!(s.case.setup.physics.get(0).unwrap().equation_of_state.is_constant_density());
    std::fs::remove_dir_all(&dir).ok();
}

/// The supersonic ball made laminar: the density-based solver keeps a laminar physics, a
/// turbulence model is an error with a fix, the ball is held at 300 K, and the run gives the
/// forces with friction and the wall fields, which a scene draws on the ball.
#[test]
fn a_laminar_compressible_case_runs_with_friction_and_wall_heat() {
    use fluidcraft_case::setup::Turbulence;
    let dir = std::env::temp_dir().join(format!("fluidcraft-fv-gas-laminar-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 3)).unwrap();
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    execute(&mut s, "case.set", json!({"speed": 1.0, "out": dir.join("out")})).unwrap();
    execute(&mut s, "mesh.add", json!({"mesh": {"name": "Auto", "type": "polyhedral", "source": "automated", "base_size": 0.5}})).unwrap();
    // laminar on the pressure-based solver first: the switch keeps it laminar
    execute(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "laminar"}})).unwrap();
    execute(&mut s, "physics.set", json!({"name": "Fluid", "time": "steady", "turbulence": "laminar"})).unwrap();
    execute(&mut s, "solver.set", json!({"method": {"method": "fv_density", "flux": "hllc"}})).unwrap();
    execute(&mut s, "solver.use_mesh", json!({"mesh": "Auto"})).unwrap();
    assert_eq!(s.case.setup.physics.get(0).unwrap().turbulence, Turbulence::Laminar);
    execute(&mut s, "boundary.set", json!({"region": "Tunnel", "name": "Inlet", "kind": {"type": "free_stream", "mach": 2.0, "direction": [1.0, 0.0, 0.0], "temperature": 288.15}})).unwrap();
    execute(&mut s, "boundary.set", json!({"region": "Tunnel", "name": "Tunnel sides", "kind": {"type": "free_stream", "mach": 2.0, "direction": [1.0, 0.0, 0.0], "temperature": 288.15}})).unwrap();
    execute(&mut s, "boundary.thermal", json!({"region": "Tunnel", "name": "Part surface", "thermal": {"type": "temperature", "value": 300.0}})).unwrap();
    execute(&mut s, "stopping.add", json!({"criterion": {"name": "Ten", "type": "steps", "steps": 10}})).unwrap();
    let check = execute(&mut s, "case.check", json!({})).unwrap().json;
    assert_eq!(check["can_run"], true, "{check}");
    // k-ω SST runs on this solver, and the other turbulence models do not: an error, and its
    // fix makes the flow k-ω SST
    execute(&mut s, "physics.set", json!({"name": "Fluid", "turbulence": "k_omega_sst"})).unwrap();
    let check = execute(&mut s, "case.check", json!({})).unwrap().json;
    assert!(!check["issues"].as_array().unwrap().iter().any(|i| i["rule"] == "physics.density_based_turbulence"), "{check}");
    execute(&mut s, "physics.set", json!({"name": "Fluid", "turbulence": "spalart_allmaras"})).unwrap();
    let check = execute(&mut s, "case.check", json!({})).unwrap().json;
    assert_eq!(check["can_run"], false, "{check}");
    let issue = check["issues"].as_array().unwrap().iter().find(|i| i["rule"] == "physics.density_based_turbulence").expect("the turbulence error").clone();
    assert!(issue["message"].as_str().unwrap().contains("inviscid, laminar or k-ω SST"), "{issue}");
    execute(&mut s, issue["fix"]["command"].as_str().unwrap(), issue["fix"]["params"].clone()).unwrap();
    assert_eq!(s.case.setup.physics.get(0).unwrap().turbulence, Turbulence::KOmegaSst);
    execute(&mut s, "physics.set", json!({"name": "Fluid", "turbulence": "laminar"})).unwrap();
    let check = execute(&mut s, "case.check", json!({})).unwrap().json;
    assert_eq!(check["can_run"], true, "{check}");
    // laminar flow has boundary layers: the automated mesh gives the ball prism layers, sized
    // from the free stream's own density and viscosity, which inviscid flow does without
    let plan = fluidcraft_api::fv::automated_plan(&s.case).unwrap();
    assert!(plan.prism_layers.value >= 2, "{:?}", plan.prism_layers);
    let rho = 101_325.0 / (287.05 * 288.15);
    let nu = 1.789e-5 / rho;
    assert!((plan.flow.nu / nu - 1.0).abs() < 0.01, "ν {} against {nu}", plan.flow.nu);
    // HLLE smears the thermal boundary layer, which puts the wall heat flux too high: the
    // advisor warns, and its fix goes back to HLLC
    execute(&mut s, "solver.set", json!({"method": {"method": "fv_density", "flux": "hlle"}})).unwrap();
    let advice = execute(&mut s, "advice.list", json!({})).unwrap().json;
    let flux = advice["advice"].as_array().unwrap().iter().find(|i| i["rule"] == "bp.physics.laminar_gas_flux").expect("the flux warning").clone();
    assert_eq!(flux["node"], "solvers/solver", "{flux}");
    assert!(flux["message"].as_str().unwrap().contains("HLLE"), "{flux}");
    execute(&mut s, flux["fix"]["command"].as_str().unwrap(), flux["fix"]["params"].clone()).unwrap();
    assert_eq!(s.case.solver.method, fluidcraft::case::SolverMethod::FvDensity { flux: fluidcraft::case::GasFlux::Hllc, time: Default::default() });
    assert_eq!(s.case.setup.physics.get(0).unwrap().turbulence, Turbulence::Laminar, "the fix keeps the flow laminar");
    let again = execute(&mut s, "advice.list", json!({})).unwrap().json;
    assert!(!again["advice"].as_array().unwrap().iter().any(|i| i["rule"] == "bp.physics.laminar_gas_flux"), "{again}");

    let scene = json!({"name": "Ball heat", "type": "field", "view": {"type": "iso"}, "displayers": [
        {"name": "Ball", "shape": {"type": "surfaces", "names": ["Part/surface"]}, "color": {"type": "field", "field": {"name": "Wall heat flux"}}}
    ]});
    execute(&mut s, "scene.add", json!({"scene": scene})).unwrap();
    execute(&mut s, "run.start", json!({})).unwrap();
    let st = execute(&mut s, "run.status", json!({"wait_s": 120, "until_end": true})).unwrap().json;
    assert_eq!(st["state"], "finished", "{st}");
    assert!(st["summary"].as_str().unwrap().contains("Navier–Stokes, laminar, HLLC flux"), "{st}");
    let g = execute(&mut s, "results.get", json!({"samples": true})).unwrap().json;
    let rows = g["rows"].as_array().unwrap();
    assert!(!rows.is_empty() && rows.iter().all(|r| r.as_array().unwrap().iter().all(|v| v.as_f64().unwrap().is_finite())), "{g}");
    let r = execute(&mut s, "scene.render", json!({"scene": "Ball heat", "width": 320, "height": 200})).unwrap();
    assert_eq!(r.images.len(), 1);
    let scales = r.json["colour_scales"].as_array().unwrap();
    assert_eq!(scales.len(), 1, "{}", r.json);
    assert_eq!(scales[0]["field"], "Wall heat flux", "{}", r.json);
    assert_eq!(scales[0]["unit"], "W/m²", "{}", r.json);
    assert!(scales[0]["min"].as_f64().unwrap().is_finite() && scales[0]["max"].as_f64().unwrap().is_finite(), "{}", r.json);
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn les_and_des_run_through_the_commands() {
    for (turbulence, model) in [("les", "LES, WALE"), ("des", "SST-DDES")] {
        let dir = std::env::temp_dir().join(format!("fluidcraft-fv-{turbulence}-{}", std::process::id()));
        let mut s = steady_ball(&dir);
        execute(&mut s, "physics.set", json!({"name": "Fluid", "time": "transient", "turbulence": turbulence})).unwrap();
        // average from the first step, so the short run has statistics; the LES with synthetic
        // inflow turbulence
        let synthetic = turbulence == "les";
        execute(&mut s, "scale_resolving.set", json!({"physics": "Fluid", "statistics_start": 0.0, "synthetic_inflow": synthetic})).unwrap();
        execute(&mut s, "run.start", json!({})).unwrap();
        let st = execute(&mut s, "run.status", json!({"wait_s": 120, "until_end": true})).unwrap().json;
        assert_eq!(st["state"], "finished", "{st}");
        assert!(st["summary"].as_str().unwrap().contains(model), "{st}");
        // the saved fields have the time statistics and the Courant number
        let r = execute(&mut s, "results.fields", json!({})).unwrap().json;
        for f in ["Mean velocity", "Velocity RMS", "Courant number"] {
            assert!(r["fields"].as_array().unwrap().iter().any(|x| x["name"] == f), "{turbulence}: {f} missing from {r}");
        }
        std::fs::remove_dir_all(&dir).ok();
    }
}

/// The density-based solver runs in time: the physics' time makes the method transient, the run
/// takes time steps (sub-cycled at the stable step) and the time advances.
#[test]
fn a_compressible_case_runs_in_time() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-fv-gas-transient-{}", std::process::id()));
    let mut s = steady_ball(&dir);
    execute(&mut s, "solver.set", json!({"method": {"method": "fv_density", "flux": "hllc"}})).unwrap();
    execute(&mut s, "boundary.set", json!({"region": "Tunnel", "name": "Inlet", "kind": {"type": "free_stream", "mach": 2.0, "direction": [1.0, 0.0, 0.0], "temperature": 288.15}})).unwrap();
    execute(&mut s, "boundary.set", json!({"region": "Tunnel", "name": "Tunnel sides", "kind": {"type": "free_stream", "mach": 2.0, "direction": [1.0, 0.0, 0.0], "temperature": 288.15}})).unwrap();
    execute(&mut s, "physics.set", json!({"name": "Fluid", "time": "transient", "turbulence": "inviscid"})).unwrap();
    assert_eq!(s.case.solver.method.run_kind(), fluidcraft::case::RunKind::Transient);
    let check = execute(&mut s, "case.check", json!({})).unwrap().json;
    assert_eq!(check["can_run"], true, "{check}");
    execute(&mut s, "run.start", json!({})).unwrap();
    let st = execute(&mut s, "run.status", json!({"wait_s": 120, "until_end": true})).unwrap().json;
    assert_eq!(st["state"], "finished", "{st}");
    assert!(st["summary"].as_str().unwrap().contains("transient"), "{st}");
    // back to steady
    execute(&mut s, "physics.set", json!({"name": "Fluid", "time": "steady"})).unwrap();
    assert_eq!(s.case.solver.method.run_kind(), fluidcraft::case::RunKind::Steady);
    std::fs::remove_dir_all(&dir).ok();
}
