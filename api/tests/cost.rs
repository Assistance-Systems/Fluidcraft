// SPDX-License-Identifier: AGPL-3.0-or-later
//! What a finite-volume run will cost, as `run.preflight` and `case.level` tell it before the run
//! starts: the cells of its mesh at each fidelity, the longest it can take, and whether it goes to
//! the graphics card, which has to be what the solver itself decides when the run starts.

use fluidcraft::case::{MeshKind, StopKind};
use fluidcraft::preflight::duration;
use fluidcraft_api::{execute, Session};
use fluidcraft_case::results::{RunManifest, RunWriter};
use serde_json::{json, Value};
use std::path::{Path, PathBuf};

fn temp(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("fluidcraft-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

/// A new case as Studio starts one, on the finite-volume solver and its automated mesh, around a
/// 1 m ball.
fn ball(dir: &Path) -> Session {
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 2)).unwrap();
    let mut s = Session::default();
    s.case = fluidcraft::case::Case::starting(Default::default());
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    execute(&mut s, "case.set", json!({"speed": 5.0, "out": dir.join("out")})).unwrap();
    s
}

fn preflight(s: &mut Session) -> Value {
    execute(s, "run.preflight", json!({})).unwrap().json
}

#[test]
fn a_finite_volume_run_has_an_estimate_at_every_fidelity() {
    let dir = temp("cost-levels");
    let mut s = ball(&dir);
    let p = preflight(&mut s);
    let e = &p["estimate"];
    assert_eq!((&e["level"], &e["cells_exact"], &e["steps"]), (&json!("standard"), &json!(false), &json!(2000)), "{p}");
    assert!(p["time"].as_str().unwrap().starts_with("up to "), "{p}");
    let levels = p["levels"].as_array().unwrap();
    assert_eq!(levels.iter().map(|l| l["level"].as_str().unwrap()).collect::<Vec<_>>(), ["draft", "standard", "final"], "{p}");
    let cells: Vec<f64> = levels.iter().map(|l| l["cells"].as_f64().unwrap()).collect();
    let time: Vec<f64> = levels.iter().map(|l| l["seconds"].as_f64().unwrap()).collect();
    assert!(cells[1] > 2.0 * cells[0] && cells[2] > 2.0 * cells[1] && time[1] > 5.0 * time[0] && time[2] > 2.0 * time[1], "{p}");
    assert_eq!(e["cells"].as_f64().unwrap(), cells[1], "the case is at Standard");

    // picking one sizes the mesh, and says what it costs
    let r = execute(&mut s, "case.level", json!({"level": "draft"})).unwrap().json;
    assert_eq!(r["cells"].as_f64().unwrap(), cells[0], "{r}");
    assert!(r["changed"].as_str().unwrap().starts_with("Draft: ") && r["time"].is_string(), "{r}");
    let p = preflight(&mut s);
    assert_eq!((&p["estimate"]["level"], &p["estimate"]["steps"]), (&json!("draft"), &json!(500)), "{p}");

    // the mesh made: its own count, and the other levels as they were
    let g = execute(&mut s, "mesh.make", json!({})).unwrap().json;
    let p = preflight(&mut s);
    assert_eq!((&p["estimate"]["cells"], &p["estimate"]["cells_exact"]), (&g["cells"], &json!(true)), "{p}");
    assert_eq!(p["levels"][1]["cells"].as_f64().unwrap(), cells[1], "{p}");

    // a base size of your own is no level, and another one can still be picked
    let mesh = s.case.solver.mesh.clone();
    execute(&mut s, "value.set", json!({"node": format!("meshes/{mesh}"), "field": "base_size", "value": 0.4})).unwrap();
    let p = preflight(&mut s);
    assert!(p["estimate"]["level"].is_null() && p["levels"].as_array().unwrap().len() == 3, "{p}");
    std::fs::remove_dir_all(&dir).ok();
}

/// Keep a run of the case as it is now with it, on `cells` cells and ended after `steps` iterations by the criterion `by`, and
/// change the speed for the next one.
fn has_run(s: &mut Session, cells: u64, steps: u64, by: &str) {
    let mut m = RunManifest::new(0, "fv_rans");
    (m.summary, m.steps) = (format!("Finite volume, steady (SIMPLEC); {cells} cells; steady"), steps);
    let mut w = RunWriter::create(&s.output_dir(), m, &s.case.to_toml().unwrap()).unwrap();
    w.sample(steps, steps as f64, &[]).unwrap();
    w.finish("finished", Some(by.into())).unwrap();
    let speed = s.case.tunnel.speed + 1.0;
    execute(s, "case.set", json!({"speed": speed})).unwrap();
}

#[test]
fn a_run_likely_takes_as_long_as_the_one_before_it() {
    let dir = temp("cost-like");
    let mut s = ball(&dir);
    execute(&mut s, "case.level", json!({"level": "standard"})).unwrap();
    let first = preflight(&mut s);
    let time = |p: &Value| p["time"].as_str().unwrap().to_string();
    assert!(time(&first).contains(" to ") && first["estimate"]["like"].is_null(), "{first}");
    let study = |s: &mut Session| {
        let p = execute(s, "study.plan", json!({"parameters": [{"key": "speed", "values": [31.0, 47.0]}]})).unwrap().json;
        let each = p["variants"].as_array().unwrap().iter().map(&time).collect::<Vec<_>>();
        (time(&p), each)
    };
    let (in_all, each) = study(&mut s);
    assert!(in_all.contains(" to ") && each.iter().all(|t| t.contains(" to ")), "{in_all} {each:?}");
    let cells = first["estimate"]["cells"].as_u64().unwrap();
    let drag = s.case.stopping.iter().find(|c| matches!(c.kind, StopKind::Asymptotic { .. })).unwrap().name.clone();

    // one that had settled tells how many iterations it takes, also with something else in the set-up
    has_run(&mut s, cells + cells / 10, 321, &drag);
    let p = preflight(&mut s);
    let e = &p["estimate"];
    assert_eq!((&e["like"]["run"], &e["like"]["steps"]), (&json!(1), &json!(321)), "{p}");
    let seconds = e["like"]["seconds"].as_f64().unwrap();
    assert!((seconds - 321.0 * e["seconds_per_step"].as_f64().unwrap()).abs() < 1e-9 * seconds, "{p}");
    assert_eq!(time(&p), format!("about {} on the CPU, like run 1", duration(seconds)));
    assert_eq!(e["steps"], first["estimate"]["steps"], "the most it can take is the same");
    // and so it does for the runs of a study
    let (in_all, each) = study(&mut s);
    assert!(in_all.starts_with("about ") && each.len() == 2 && each.iter().all(|t| t.starts_with("about ")), "{in_all} {each:?}");
    // of the fidelities the one it had
    let levels: Vec<bool> = p["levels"].as_array().unwrap().iter().map(|l| time(l).ends_with(", like run 1")).collect();
    assert_eq!(levels, [false, true, false], "{p}");

    // the newest one that had: not one that went on to its limit, nor one on other cells
    has_run(&mut s, cells, 2000, "Maximum steps");
    has_run(&mut s, 3 * cells, 700, &drag);
    assert_eq!(preflight(&mut s)["estimate"]["like"]["run"], json!(1));
    has_run(&mut s, cells, 290, &drag);
    let p = preflight(&mut s);
    assert_eq!((&p["estimate"]["like"]["run"], &p["estimate"]["like"]["steps"]), (&json!(4), &json!(290)), "{p}");

    // and one that was solved in another way tells nothing
    s.case.solver.numerics.momentum_relaxation = Some(0.3);
    let p = preflight(&mut s);
    assert!(p["estimate"]["like"].is_null() && time(&p).contains(" to "), "{p}");
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn undo_takes_a_level_back() {
    let dir = temp("cost-undo");
    let mut s = ball(&dir);
    let before = s.case.clone();
    execute(&mut s, "case.level", json!({"level": "final"})).unwrap();
    assert_ne!(s.case.meshes, before.meshes);
    execute(&mut s, "case.undo", json!({})).unwrap();
    assert_eq!((&s.case.meshes, &s.case.stopping), (&before.meshes, &before.stopping));
    std::fs::remove_dir_all(&dir).ok();
}

/// The solver that a run of the case builds, on a few cells, and what it finds that the device
/// does not have.
fn solver_says(s: &Session) -> Result<Vec<String>, String> {
    let mut c = s.case.clone();
    c.sync_setup_parts();
    c.bake_tables()?;
    c.read_functions()?;
    let part_box = s.part_box().ok_or("no part")?;
    let region = c.setup.regions.get(0).ok_or("no region")?;
    let mesh = fluidcraft::model::poly_mesh(&fluidcraft::case::PolySource::Block { cells: [6, 4, 4] }, Some(part_box), Some(&region.domain))?;
    let e = |e: fluidcraft_case::solver::SolverError| format!("{e:?}");
    if c.setup.physics.by_name(&region.physics).is_some_and(|p| p.free_surface()) {
        return fluidcraft_fv::vof::case::free_surface_run(&c.setup, &region.name, mesh).map(|(r, _)| r.solver.gpu_blockers()).map_err(e);
    }
    fluidcraft_fv::solver::FvSolver::new(&c.setup, &region.name, mesh).map(|f| f.gpu_blockers()).map_err(e)
}

#[test]
fn the_device_told_before_the_run_is_the_one_the_solver_takes() {
    let dir = temp("cost-device");
    let base = ball(&dir);
    let differ = std::cell::RefCell::new(vec![]);
    let agree = |what: &str, s: &Session| {
        let (told, solver) = (fluidcraft_api::cost::cpu_only(&s.case), solver_says(s));
        if solver.as_ref().map(|b| b.is_empty()) != Ok(told.is_none()) {
            differ.borrow_mut().push(format!("{what}: the estimate says {told:?}, the solver {solver:?}"));
        }
    };
    // the few cells have no part cut into them, so the tunnel's sides are the walls
    let side = |s: &mut Session| execute(s, "boundary.set", json!({"region": "Tunnel", "name": "Tunnel sides", "kind": {"type": "wall", "slip": false}})).unwrap();
    let set = |what: &str, commands: &[(&str, Value)]| {
        let mut s = ball(&dir);
        side(&mut s);
        for (c, p) in commands {
            execute(&mut s, c, p.clone()).unwrap_or_else(|e| panic!("{what}: {c}: {e:?}"));
        }
        agree(what, &s);
    };
    agree("a new case", &base);
    // every model of the pressure-based solver, steady or in time as it needs
    for t in fluidcraft_case::setup::Turbulence::ALL.into_iter().filter(|t| *t != fluidcraft_case::setup::Turbulence::Inviscid) {
        let time = if t.is_scale_resolving() { "transient" } else { "steady" };
        set(t.id(), &[("physics.set", json!({"name": "Fluid", "time": time, "turbulence": t.id()}))]);
    }
    // and what a case around a part most often has besides, on a model the card has
    let sst = || ("physics.set", json!({"name": "Fluid", "time": "steady", "turbulence": "k_omega_sst"}));
    let shape = json!({"type": "cylinder", "centre": [1.5, 0.0, 0.0], "axis": [1.0, 0.0, 0.0], "radius": 2.5, "length": 3.0});
    let phases = json!({"type": "free_surface", "liquid": "Water", "gas": "Air"});
    let sea =
        |t: &str| json!({"name": "Fluid", "time": "transient", "turbulence": t, "phases": phases, "gravity": [0.0, 0.0, -9.81], "initial": {"type": "calm_water", "level": 0.0}});
    set("heat", &[sst(), ("energy.set", json!({"physics": "Fluid", "energy": {"initial_temperature": 293.15}}))]);
    set("a compressible gas", &[sst(), ("physics.set", json!({"name": "Fluid", "equation_of_state": {"type": "ideal_gas"}}))]);
    set("gravity", &[sst(), ("physics.set", json!({"name": "Fluid", "gravity": [0.0, 0.0, -9.81]}))]);
    set(
        "a disk",
        &[sst(), ("zone.add", json!({"region": "Tunnel", "zone": {"name": "Disk", "shape": shape, "model": {"type": "actuator_disk", "thrust": 0.5}, "refine": "off"}}))],
    );
    set("a total pressure", &[sst(), ("boundary.set", json!({"region": "Tunnel", "name": "Inlet", "kind": {"type": "total_pressure_inlet", "total_pressure": 50.0}}))]);
    let moving = |m: Value| ("boundary.motion", json!({"region": "Tunnel", "name": "Tunnel sides", "motion": m}));
    set("a sliding wall", &[sst(), moving(json!({"type": "slides", "velocity": [5.0, 0.0, 0.0]}))]);
    set("a spinning wall", &[sst(), moving(json!({"type": "rotating", "origin": [0.0, 0.0, 0.0], "axis": [1.0, 0.0, 0.0], "rpm": 60.0}))]);
    set("a rough wall", &[sst(), ("boundary.roughness", json!({"region": "Tunnel", "name": "Tunnel sides", "roughness": {"type": "sand_grain", "height": 1e-3}}))]);
    for t in ["laminar", "k_omega_sst", "realizable_k_epsilon"] {
        set(&format!("a free surface, {t}"), &[("physics.set", sea(t))]);
    }
    for corrected in ["k_omega_sst", "realizable_k_epsilon"] {
        let correction = ("curvature_correction.set", json!({"physics": "Fluid", "on": true}));
        set(&format!("curved streamlines, {corrected}"), &[("physics.set", json!({"name": "Fluid", "time": "steady", "turbulence": corrected})), correction.clone()]);
        set(&format!("curved streamlines under a free surface, {corrected}"), &[("physics.set", sea(corrected)), correction]);
    }
    set(
        "a free surface that damps the turbulence",
        &[("physics.set", sea("k_omega_sst")), ("free_surface_turbulence.set", json!({"physics": "Fluid", "interface_damping": true}))],
    );
    set("the full stress at a free surface", &[("physics.set", sea("laminar")), ("full_viscous_stress.set", json!({"physics": "Fluid", "on": true}))]);
    let outlet = |c: &'static str, field: &str, v: Value| (c, json!({"region": "Tunnel", "name": "Outlet", field: v}));
    set("an outlet that lets nothing back in", &[sst(), outlet("boundary.backflow", "backflow", json!("prevent"))]);
    set("an outlet that holds a mass flow", &[sst(), outlet("boundary.target_mass_flow", "target_mass_flow", json!(2.0))]);
    let ramp = dir.join("ramp.csv");
    std::fs::write(&ramp, "t (s),U (m/s)\n0,1\n1,5\n").unwrap();
    let follow = json!({"region": "Tunnel", "name": "Inlet", "quantity": "speed", "table": {"name": "Ramp", "time": "t", "value": "U"}});
    set("an inlet that follows a table", &[sst(), ("table.import", json!({"path": ramp, "name": "Ramp"})), ("boundary.table", follow)]);
    // a function of the time holds up only a run in time
    for time in ["steady", "transient"] {
        let sst = ("physics.set", json!({"name": "Fluid", "time": time, "turbulence": "k_omega_sst"}));
        for f in ["value * (1 + 0.1 * sin(2 * pi * 1 Hz * t))", "value * (max(z + 3 m, 0 m) / 10 m)^0.16"] {
            let f = ("boundary.function", json!({"region": "Tunnel", "name": "Inlet", "field": "speed", "expression": f}));
            set(&format!("a function, {time}: {}", f.1["expression"]), &[sst.clone(), f]);
        }
    }
    let les = ("physics.set", json!({"name": "Fluid", "time": "transient", "turbulence": "les"}));
    set("eddies at the inlet", &[les, ("scale_resolving.set", json!({"physics": "Fluid", "synthetic_inflow": true}))]);
    let yogurt = ("material.non_newtonian", json!({"material": "Air", "non_newtonian": {"law": "power_law", "consistency": 0.5, "index": 0.6}}));
    for t in ["laminar", "k_omega_sst", "spalart_allmaras", "realizable_k_epsilon"] {
        set(&format!("a fluid that thins with shear, {t}"), &[("physics.set", json!({"name": "Fluid", "time": "steady", "turbulence": t})), yogurt.clone()]);
    }
    let pair = |sides: [&str; 2], transform: Value| {
        (
            "periodic.add",
            json!({"region": "Tunnel", "pair": {"name": "Pair", "side_a": [format!("domain/{}", sides[0])], "side_b": [format!("domain/{}", sides[1])], "transform": transform}}),
        )
    };
    set("a channel that repeats itself", &[sst(), pair(["y-", "y+"], json!({"type": "translation"}))]);
    assert!(differ.borrow().is_empty(), "{}", differ.borrow().join("\n"));
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn a_lattice_case_keeps_its_own_estimate() {
    let dir = temp("cost-lattice");
    let mut s = ball(&dir);
    execute(&mut s, "case.level", json!({"level": "draft"})).unwrap();
    execute(&mut s, "solver.set", json!({"method": {"method": "lbm", "collision": "trt", "gpu": false}})).unwrap();
    assert!(matches!(s.case.active_mesh().unwrap().kind, MeshKind::Lattice { cells: 16 }), "the fidelity comes along");
    let p = preflight(&mut s);
    assert_eq!(p["estimate"]["cells_across"], json!(16), "{p}");
    assert!(s.fv_estimate(None).is_none() && s.fv_levels(None).is_empty());
    std::fs::remove_dir_all(&dir).ok();
}

/// A long, thin part: the shells of growing cells around it hold far more than its own surface
/// would tell, and the sides of its tunnel are not a whole number of base sizes, so the mesher
/// halves its cells once more along them.
#[test]
fn the_cells_planned_are_about_the_cells_made_also_round_a_slender_part() {
    let dir = temp("cost-slender");
    let stl = dir.join("rod.stl");
    let rod = fluidcraft::stl::icosphere([0.0; 3], 0.5, 2).into_iter().map(|t| t.map(|[x, y, z]| [2.0 * x, 0.2 * y, 0.2 * z])).collect::<Vec<_>>();
    fluidcraft::stl::write_stl(&stl, &rod).unwrap();
    let mut s = Session::default();
    s.case = fluidcraft::case::Case::starting(Default::default());
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    execute(&mut s, "case.set", json!({"speed": 5.0, "out": dir.join("out")})).unwrap();
    let mesh = format!("meshes/{}", s.case.solver.mesh);
    // (left to itself a part this thin has them)
    execute(&mut s, "value.set", json!({"node": mesh, "field": "curvature", "value": "off"})).unwrap();
    let mut without = 0.0;
    for base in [1.4, 1.6] {
        execute(&mut s, "value.set", json!({"node": mesh, "field": "base_size", "value": base})).unwrap();
        let planned = execute(&mut s, "mesh.status", json!({})).unwrap().json["planned_cells"].as_f64().unwrap();
        let made = execute(&mut s, "mesh.make", json!({})).unwrap().json["cells"].as_f64().unwrap();
        assert!((0.75..1.35).contains(&(planned / made)), "base size {base}: planned {planned}, made {made}");
        without = made;
    }
    // finer cells where the rod curves are most of a mesh that has them, and count too
    execute(&mut s, "value.set", json!({"node": mesh, "field": "curvature", "value": 12})).unwrap();
    execute(&mut s, "value.set", json!({"node": mesh, "field": "min_surface_size", "value": "5 cm"})).unwrap();
    let planned = execute(&mut s, "mesh.status", json!({})).unwrap().json["planned_cells"].as_f64().unwrap();
    let made = execute(&mut s, "mesh.make", json!({})).unwrap().json["cells"].as_f64().unwrap();
    assert!((0.75..1.35).contains(&(planned / made)), "12 points per circle: planned {planned}, made {made}");
    assert!(made > 1.5 * without, "12 points per circle: {made} cells, {without} without");
    std::fs::remove_dir_all(&dir).ok();
}
