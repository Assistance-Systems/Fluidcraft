// SPDX-License-Identifier: AGPL-3.0-or-later
//! The pressure the pressure coefficients are measured from. A density-based case measures
//! them from its free stream's pressure (gauge, Pa), so the pressure coefficient is 0 in the
//! undisturbed stream at any altitude and the total pressure coefficient there is the isentropic
//! (p0/p - 1) / (gamma/2 M^2) (2.44 at Mach 2). The lattice, pressure-based and free-surface
//! solvers measure from a gauge pressure of 0. The density-based solver's total pressure is
//! gauge, like its pressure; its absolute total pressure is the cell's absolute pressure times
//! the isentropic ratio.

use fluidcraft_api::fields::{far_field_pressure, fv_reference, FieldSet};
use fluidcraft_api::run::RunEvent;
use fluidcraft_api::{execute, Session};
use fluidcraft_case::gas;
use fluidcraft_post::Evaluator;
use serde_json::json;
use std::sync::{Arc, Mutex};

/// A 1 m ball in a block-meshed tunnel, on the density-based solver with a Mach 2 free stream
/// at `gauge` Pa (relative to the physics' reference pressure) in the tunnel's inlet, ten
/// iterations.
fn gas_ball(name: &str, gauge: f64) -> (Session, std::path::PathBuf) {
    let dir = std::env::temp_dir().join(format!("fluidcraft-cp-ref-{name}-{}", std::process::id()));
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
    set_free_stream(&mut s, gauge);
    execute(&mut s, "stopping.add", json!({"criterion": {"name": "Ten", "type": "steps", "steps": 10}})).unwrap();
    (s, dir)
}

/// The inlet a Mach 2 free stream at 288.15 K and `gauge` Pa.
fn set_free_stream(s: &mut Session, gauge: f64) {
    let kind = json!({"type": "free_stream", "mach": 2.0, "direction": [1.0, 0.0, 0.0], "pressure": gauge, "temperature": 288.15});
    execute(s, "boundary.set", json!({"region": "Tunnel", "name": "Inlet", "kind": kind})).unwrap();
}

/// Run `s` to its end and return the run's last fields.
fn run(s: &mut Session) -> Arc<FieldSet> {
    let last: Arc<Mutex<Option<Arc<FieldSet>>>> = Arc::default();
    let l = last.clone();
    s.tap = Some(Arc::new(move |_: u64, e: RunEvent| {
        if let RunEvent::Fields(f) = e {
            *l.lock().unwrap() = Some(f);
        }
    }));
    execute(s, "run.start", json!({})).unwrap();
    let st = execute(s, "run.status", json!({"wait_s": 300, "until_end": true})).unwrap().json;
    assert_eq!(st["state"], "finished", "{st}");
    let fields = last.lock().unwrap().take();
    fields.expect("the run's fields")
}

/// The values of field `name` of a run's first zone.
fn field(f: &FieldSet, name: &str) -> Vec<f64> {
    f.zones[0].fields.iter().find(|x| x.name == name).unwrap_or_else(|| panic!("no field {name}")).values.to_vec()
}

#[test]
fn the_pressure_based_and_free_surface_references_are_gauge_zero() {
    let mut s = Session::default();
    // the lattice tunnel of a new case: its pressure is p - p_inf already
    assert_eq!(far_field_pressure(&s.case), 0.0);
    execute(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "laminar"}})).unwrap();
    assert_eq!(far_field_pressure(&s.case), 0.0);
    assert_eq!(fv_reference(&s.case, None).pressure, 0.0);
    // an outlet at 250 Pa does not move it: the pressure-based solver's gauge zero is the reference pressure
    execute(&mut s, "boundary.set", json!({"region": "Tunnel", "name": "Outlet", "kind": {"type": "outlet", "pressure": 250.0}})).unwrap();
    assert_eq!(fv_reference(&s.case, None).pressure, 0.0);
    // the free-surface solver too
    let phases = json!({"type": "free_surface", "liquid": "Water", "gas": "Air"});
    let calm = json!({"type": "calm_water", "level": 0.0});
    execute(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "transient", "turbulence": "laminar"}})).unwrap();
    execute(&mut s, "physics.set", json!({"name": "Fluid", "time": "transient", "turbulence": "laminar", "phases": phases, "gravity": [0.0, 0.0, -9.81], "initial": calm})).unwrap();
    assert!(s.case.setup.physics.by_name("Fluid").unwrap().free_surface());
    assert_eq!(fv_reference(&s.case, None).pressure, 0.0);
}

/// Only the density-based solver reads the free stream: a case with an ideal gas and a free stream
/// at 75 kPa below the reference pressure, run by another solver, still measures from 0. (The
/// pressure-based solver and the lattice take a constant density, so the gas is put in by hand.)
#[test]
fn another_solver_ignores_a_gas_free_stream() {
    let (mut s, dir) = gas_ball("ignored", -75_000.0);
    assert_eq!(far_field_pressure(&s.case), -75_000.0);
    for method in [json!({"method": "fv_rans", "time": "steady", "turbulence": "laminar"}), json!({"method": "lbm", "collision": "trt"})] {
        s.case.solver.method = serde_json::from_value(method.clone()).unwrap();
        assert!(s.case.setup.free_stream(s.case.setup.regions.get(0).unwrap()).is_some(), "{method}: the free stream is still there");
        assert_eq!(far_field_pressure(&s.case), 0.0, "{method}");
        assert_eq!(fv_reference(&s.case, None).pressure, 0.0, "{method}");
    }
    std::fs::remove_dir_all(&dir).ok();
}

/// A density-based case with no free stream and no velocity inlet has no undisturbed stream to
/// measure from: a total-pressure inlet (a nozzle) leaves the reference at 0 whatever the outlet's
/// pressure is, as before; a velocity inlet is at the reference pressure, so it gives 0 too.
#[test]
fn a_density_based_case_without_a_free_stream_measures_from_gauge_zero() {
    let (mut s, dir) = gas_ball("nozzle", 0.0);
    execute(&mut s, "boundary.set", json!({"region": "Tunnel", "name": "Outlet", "kind": {"type": "outlet", "pressure": 50_000.0}})).unwrap();
    // the free stream and the outlet at 50 kPa: the free stream's pressure is what counts
    assert_eq!(far_field_pressure(&s.case), 0.0);
    set_free_stream(&mut s, -75_000.0);
    assert_eq!(far_field_pressure(&s.case), -75_000.0);

    let inlet = |s: &mut Session, kind: serde_json::Value| execute(s, "boundary.set", json!({"region": "Tunnel", "name": "Inlet", "kind": kind})).unwrap();
    inlet(&mut s, json!({"type": "total_pressure_inlet", "total_pressure": 150_000.0}));
    let region = s.case.setup.regions.get(0).unwrap();
    // Setup::free_stream still makes up a gas at rest at the outlet's pressure; it is not one to measure from
    assert_eq!(s.case.setup.free_stream(region).unwrap().pressure, 101_325.0 + 50_000.0);
    assert_eq!(far_field_pressure(&s.case), 0.0);
    assert_eq!(fv_reference(&s.case, None).pressure, 0.0);

    inlet(&mut s, json!({"type": "inlet", "speed": 100.0, "direction": [1.0, 0.0, 0.0]}));
    assert_eq!(far_field_pressure(&s.case), 0.0);
    // no inlet at all: nothing to take a pressure from
    inlet(&mut s, json!({"type": "wall"}));
    assert_eq!(far_field_pressure(&s.case), 0.0);
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn the_density_based_solver_measures_from_its_free_streams_gauge_pressure() {
    let (mut s, dir) = gas_ball("far-field", 0.0);
    assert_eq!(far_field_pressure(&s.case), 0.0, "sea-level air");
    // high air: a free stream 75 kPa below the reference pressure
    set_free_stream(&mut s, -75_000.0);
    assert_eq!(far_field_pressure(&s.case), -75_000.0);
    assert_eq!(fv_reference(&s.case, s.part_box()).pressure, -75_000.0);
    // a reference pressure of the free stream's own: the gauge pressure is 0 again, whatever the absolute one
    set_free_stream(&mut s, 0.0);
    execute(&mut s, "physics.set", json!({"name": "Fluid", "reference_pressure": 26_325.0})).unwrap();
    assert_eq!(s.case.setup.physics.by_name("Fluid").unwrap().equation_of_state.reference_pressure(), 26_325.0);
    assert_eq!(far_field_pressure(&s.case), 0.0);
    std::fs::remove_dir_all(&dir).ok();
}

/// Cp is 0 and the total pressure coefficient the isentropic value in the free stream of a ten-step
/// Mach 2 run, at sea level and at 75 kPa below it, and the total pressure is gauge.
#[test]
fn a_mach_2_run_reads_zero_pressure_coefficient_and_the_isentropic_total_pressure_coefficient_upstream() {
    for (name, gauge) in [("sea", 0.0), ("high", -75_000.0)] {
        let (mut s, dir) = gas_ball(name, gauge);
        let free = s.case.setup.free_stream(s.case.setup.regions.get(0).unwrap()).unwrap();
        let (gamma, mach) = (free.gas.gamma, free.mach);
        assert!((free.pressure - (101_325.0 + gauge)).abs() < 1e-9, "{}", free.pressure);
        let set = run(&mut s);
        assert_eq!(set.reference.pressure, gauge, "{name}");

        let ev = Evaluator::new(&set, &[]);
        let cp = ev.field(0, "Pressure coefficient").unwrap().values;
        let cp0 = ev.field(0, "Total pressure coefficient").unwrap().values;
        // the corner cell of the tunnel is far from the ball: ten iterations leave the free stream as it is there
        let want = (gas::total_pressure_ratio(gamma, mach) - 1.0) / (0.5 * gamma * mach * mach);
        assert!((want - 2.437).abs() < 0.01, "{want}");
        assert!(cp[0].abs() < 1e-3, "{name}: the pressure coefficient upstream is {} (should be 0)", cp[0]);
        assert!((cp0[0] - want).abs() < 2e-3, "{name}: the total pressure coefficient upstream is {} (isentropic {want})", cp0[0]);

        // gauge total pressure, as the pressure is gauge; the absolute one adds the reference pressure
        let (p, p0, p_abs, p0_abs, m) = (field(&set, "Pressure"), field(&set, "Total pressure"), field(&set, "Absolute pressure"), field(&set, "Absolute total pressure"), field(&set, "Mach number"));
        for c in 0..p.len() {
            let ratio = gas::total_pressure_ratio(gamma, m[c]);
            assert!((p0_abs[c] - p_abs[c] * ratio).abs() < 1e-9 * p0_abs[c], "cell {c}");
            assert!((p0[c] + 101_325.0 - p0_abs[c]).abs() < 1e-9 * p0_abs[c], "cell {c}: total pressure {} Pa, absolute {} Pa", p0[c], p0_abs[c]);
            assert!((p_abs[c] - p[c] - 101_325.0).abs() < 1e-9 * p_abs[c], "cell {c}");
        }
        std::fs::remove_dir_all(&dir).ok();
    }
}
