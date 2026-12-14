// SPDX-License-Identifier: AGPL-3.0-or-later
//! A moving overset body against whole-domain motion (VAL-07 part 2), coarse version of
//! `examples/oscillating_cylinder.rs`.

#[path = "../examples/oscillating_cylinder.rs"]
#[allow(dead_code)]
mod osc;

/// Cylinder oscillating in line, KC = π, Re = 31, one and a half periods on a coarse mesh: the
/// overset body and the whole-domain motion give the same in-line force (peak within 3 %).
#[test]
fn oscillating_cylinder_overset_matches_whole_domain_motion() {
    let (n_theta, steps) = (24, 16);
    let w = osc::whole_domain(n_theta, steps, 1.5);
    let o = osc::overset(n_theta, steps, 1.5);
    let (po, pw, rms) = osc::compare(&o, &w, steps);
    println!(
        "cells: overset {}, whole domain {}; peak |F_x| overset {po:.4e}, whole domain {pw:.4e} ({:+.2} %), RMS difference {:.2} %",
        o.cells,
        w.cells,
        100.0 * (po / pw - 1.0),
        100.0 * rms
    );
    assert!((po / pw - 1.0).abs() < 0.03, "peak force: overset {po} vs whole domain {pw}");
    assert!(rms < 0.05, "force histories differ by {rms} (RMS, relative to the peak)");
    assert!(o.fx.iter().chain(&w.fx).all(|f| f.is_finite()));
}

/// The same overset cylinder through the solver contract (`FvSolver::new_overset`), as the run
/// engine drives it: the body state each step moves the body mesh. Same force history as the
/// direct run.
#[test]
fn oscillating_cylinder_through_the_solver_contract() {
    use fluidcraft_case::setup::Setup;
    use fluidcraft_case::solver::Solver;
    use fluidcraft_case::RigidBodyState;
    use fluidcraft_fv::solver::FvSolver;
    use fluidcraft_overset::{MovingOverset, Settings};
    use std::f64::consts::PI;
    let (n_theta, steps) = (24, 16);
    let setup: Setup = serde_json::from_value(serde_json::json!({
        "materials": [{"name": "Test fluid", "density": 1000.0, "viscosity": osc::NU * 1000.0}],
        "physics": [{"name": "Flow", "phases": {"type": "single", "material": "Test fluid"}, "time": "transient",
                     "turbulence": "laminar", "gravity": null, "initial": {"type": "uniform", "velocity": [0.0, 0.0, 0.0]}}],
        "regions": [{"name": "Tank", "physics": "Flow",
                     "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": [
                        {"name": "Far field", "surfaces": ["far"], "type": "inlet", "speed": 0.0, "direction": [1.0, 0.0, 0.0]},
                        {"name": "Cylinder wall", "surfaces": ["wall"], "type": "wall"}]}],
        "bodies": [{"name": "Cylinder", "surfaces": ["wall"], "mass": 1.0, "cg": [0.0, 0.0, 0.0], "inertia": [1.0, 1.0, 1.0],
                    "motion": {"type": "fixed"}}]
    }))
    .unwrap();
    let ov = MovingOverset::new(osc::overset_meshes(n_theta), Settings::default());
    let (mesh, constraint) = (ov.composite.mesh.clone(), ov.assembly.clone());
    let mut s = FvSolver::new_overset(&setup, "Tank", mesh, &["overset".into()], constraint, Box::new(ov)).unwrap();
    let dt = osc::PERIOD / steps as f64;
    let n = (1.5 * steps as f64).round() as usize;
    let mut fx = Vec::new();
    for k in 1..=n {
        let t = k as f64 * dt;
        s.begin_step(dt).unwrap();
        let v = osc::A * 2.0 * PI / osc::PERIOD * (2.0 * PI * t / osc::PERIOD).sin();
        let body = RigidBodyState { pos: [osc::x_body(t), 0.0, 0.0], vel: [v, 0.0, 0.0], ..Default::default() };
        for _ in 0..30 {
            if s.outer_iter(&[body]).unwrap().converged {
                break;
            }
        }
        s.end_step().unwrap();
        fx.push(s.flow.force(&["wall"])[0] / osc::T);
    }
    let direct = osc::overset(n_theta, steps, 1.5);
    let c = osc::History { t: direct.t.clone(), fx, cells: direct.cells, seconds: 0.0 };
    let (pc, pd, rms) = osc::compare(&c, &direct, steps);
    println!("peak |F_x| contract {pc:.4e}, direct {pd:.4e} ({:+.2} %), RMS difference {:.2} %", 100.0 * (pc / pd - 1.0), 100.0 * rms);
    assert!((pc / pd - 1.0).abs() < 0.01, "contract {pc} vs direct {pd}");
    assert!(rms < 0.02, "{rms}");
}
