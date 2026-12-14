// SPDX-License-Identifier: AGPL-3.0-or-later
//! Rotating walls and rotating frames through the solver contract, on circular Couette flow:
//! the fluid between a cylinder of radius R₁ turning at Ω and a fixed cylinder of radius R₂.
//! The exact solution (e.g. Batchelor 1967, ch. 4; Schlichting & Gersten 2017, ch. 5) is
//!
//! ```text
//! u_θ(r) = A r + B / r,   A = −Ω R₁² / (R₂² − R₁²),   B = Ω R₁² R₂² / (R₂² − R₁²),
//! ```
//!
//! and the torque of the fluid on the inner cylinder, per unit length, is
//! T = −4π μ Ω R₁² R₂² / (R₂² − R₁²) (against the rotation). The same flow is solved with the
//! inner wall turning on its own and with a frozen-rotor zone around it that the wall turns
//! with: the absolute velocity does not depend on the frame.

use fluidcraft_case::setup::Setup;
use fluidcraft_case::solver::{step_coupled, ReportQuantity, ReportSpec, Solver};
use fluidcraft_fv::solver::FvSolver;
use fluidcraft_mesh::block::hex_faces;
use fluidcraft_mesh::build::{build, PatchSpec};
use fluidcraft_mesh::{PatchKind, PolyMesh};
use serde_json::{json, Value};
use std::f64::consts::PI;

const R1: f64 = 0.5;
const R2: f64 = 1.0;
const DEPTH: f64 = 0.1;
const RPM: f64 = 60.0;
const RHO: f64 = 1000.0;
const MU: f64 = 100.0;

/// A 2D annulus R₁ < r < R₂ (one cell deep), `nt` cells round and `nr` across: patches inner,
/// outer and frontAndBack.
fn annulus(nt: usize, nr: usize) -> PolyMesh {
    let pid = |i: usize, j: usize, k: usize| i % nt + nt * (j + (nr + 1) * k);
    let mut pts = vec![];
    for z in [0.0, DEPTH] {
        for j in 0..=nr {
            let r = R1 + (R2 - R1) * j as f64 / nr as f64;
            for i in 0..nt {
                let t = 2.0 * PI * i as f64 / nt as f64;
                pts.push([r * t.cos(), r * t.sin(), z]);
            }
        }
    }
    let mut cells = vec![];
    for j in 0..nr {
        for i in 0..nt {
            cells.push(hex_faces(&[
                pid(i, j, 0),
                pid(i + 1, j, 0),
                pid(i + 1, j + 1, 0),
                pid(i, j + 1, 0),
                pid(i, j, 1),
                pid(i + 1, j, 1),
                pid(i + 1, j + 1, 1),
                pid(i, j + 1, 1),
            ]));
        }
    }
    let specs = [PatchSpec::new("inner", PatchKind::Wall), PatchSpec::new("outer", PatchKind::Wall), PatchSpec::new("frontAndBack", PatchKind::Empty)];
    build(pts, &cells, &specs, |_, p| {
        let radius = |q: &[f64; 3]| (q[0] * q[0] + q[1] * q[1]).sqrt();
        if p.iter().all(|q| q[2].abs() < 1e-12) || p.iter().all(|q| (q[2] - DEPTH).abs() < 1e-12) {
            2
        } else if p.iter().all(|q| (radius(q) - R1).abs() < 1e-9) {
            0
        } else {
            1
        }
    })
    .unwrap()
}

/// Laminar steady flow in the annulus, with the inner wall's motion `motion` and the zones
/// `zones`.
fn setup(motion: Value, zones: Value) -> Setup {
    serde_json::from_value(json!({
        "materials": [{"name": "Oil", "density": RHO, "viscosity": MU}],
        "physics": [{"name": "Flow", "phases": {"type": "single", "material": "Oil"}, "time": "steady",
                     "turbulence": "laminar", "gravity": null, "initial": {"type": "uniform", "velocity": [0.0, 0.0, 0.0]}}],
        "regions": [{"name": "Gap", "physics": "Flow",
                     "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": [
                        {"name": "Rotor", "surfaces": ["inner"], "type": "wall", "motion": motion},
                        {"name": "Casing", "surfaces": ["outer"], "type": "wall"}],
                     "zones": zones}]
    }))
    .unwrap()
}

/// [`setup`] with the casing's motion `casing` as well.
fn setup_both(motion: Value, casing: Value, zones: Value) -> Setup {
    let mut s = setup(motion, zones);
    s.regions.0[0].boundaries.0[1].motion = serde_json::from_value(casing).unwrap();
    s
}

fn exact(r: f64) -> f64 {
    let w = RPM * PI / 30.0;
    let d = R2 * R2 - R1 * R1;
    -w * R1 * R1 / d * r + w * R1 * R1 * R2 * R2 / d / r
}

/// Run to convergence; the largest error of u_θ (or of u_r, zero) over the wall speed ΩR₁, and
/// the torque on the inner wall (report "Torque") over the exact one. On 32 × 8 cells the
/// velocity is within 1.7 to 2.5 % and the torque within 1 %; on 48 × 12 cells within 0.8 to
/// 1.2 % and 0.4 % (second order).
fn couette(s: &mut FvSolver) -> (f64, f64) {
    for _ in 0..250 {
        step_coupled(s, &mut [], 1.0, 1, 0.0).unwrap();
    }
    let f = s.fields();
    let u = f.cell_values(0, "Velocity").unwrap();
    let cells = match f.mesh_view(0) {
        fluidcraft_case::field::MeshView::Poly { mesh, .. } => mesh.cell_centres().to_vec(),
        _ => unreachable!(),
    };
    let tip = RPM * PI / 30.0 * R1;
    let mut worst = 0.0_f64;
    for (c, x) in cells.iter().enumerate() {
        let r = (x[0] * x[0] + x[1] * x[1]).sqrt();
        let ut = (-x[1] * u[3 * c] + x[0] * u[3 * c + 1]) / r;
        let ur = (x[0] * u[3 * c] + x[1] * u[3 * c + 1]) / r;
        worst = worst.max((ut - exact(r)).abs()).max(ur.abs());
    }
    let report = ReportSpec { id: "Torque".into(), quantity: ReportQuantity::Moment { body: Some("inner".into()), axis: [0.0, 0.0, 1.0], origin: [0.0; 3] } };
    let torque = s.sample(&[report])[0].value;
    let w = RPM * PI / 30.0;
    let want = -4.0 * PI * MU * w * R1 * R1 * R2 * R2 / (R2 * R2 - R1 * R1) * DEPTH;
    (worst / tip, torque / want)
}

/// Run to convergence; the largest |u − Ω × r| over the casing's speed ΩR₂ (zero when the
/// fluid turns as a solid body), and the torque on the inner wall in N·m. On 32 × 8 cells, with
/// the walls turning on their own: 2.5 % and 0.7 % of the Couette torque (the convection of the
/// swirl on a coarse mesh); seen from a zone turning with them: 0.23 % and 0.5 %.
fn solid_body(s: &mut FvSolver) -> (f64, f64) {
    for _ in 0..150 {
        step_coupled(s, &mut [], 1.0, 1, 0.0).unwrap();
    }
    let f = s.fields();
    let u = f.cell_values(0, "Velocity").unwrap();
    let cells = match f.mesh_view(0) {
        fluidcraft_case::field::MeshView::Poly { mesh, .. } => mesh.cell_centres().to_vec(),
        _ => unreachable!(),
    };
    let w = RPM * PI / 30.0;
    let worst = cells.iter().enumerate().map(|(c, x)| (u[3 * c] + w * x[1]).hypot(u[3 * c + 1] - w * x[0])).fold(0.0_f64, f64::max);
    let report = ReportSpec { id: "Torque".into(), quantity: ReportQuantity::Moment { body: Some("inner".into()), axis: [0.0, 0.0, 1.0], origin: [0.0; 3] } };
    (worst / (w * R2), s.sample(&[report])[0].value)
}

#[test]
fn a_drum_whose_walls_all_turn_turns_its_fluid_as_a_solid_body() {
    // both cylinders turn at the same rate, each on its own or both with a zone that holds the
    // whole gap: the fluid turns with them as a solid body, u = Ω × r, and no wall feels a torque
    let turn = json!({"type": "rotating", "rpm": RPM, "origin": [0.0, 0.0, 0.0], "axis": [0.0, 0.0, 1.0]});
    let mut s = FvSolver::new(&setup_both(turn.clone(), turn, json!([])), "Gap", annulus(32, 8)).unwrap();
    assert!(s.warnings().is_empty(), "{:?}", s.warnings());
    let (error, torque) = solid_body(&mut s);
    let couette = 4.0 * PI * MU * RPM * PI / 30.0 * R1 * R1 * R2 * R2 / (R2 * R2 - R1 * R1) * DEPTH;
    assert!(error < 0.03, "largest velocity error {error} of the casing's speed");
    assert!(torque.abs() < 0.02 * couette, "torque {torque} N·m");
    let zone = json!([{"name": "Drum", "shape": {"type": "cylinder", "centre": [0.0, 0.0, 0.05], "axis": [0.0, 0.0, 1.0], "radius": 2.0, "length": 1.0},
                       "model": {"type": "rotating", "rpm": RPM}}]);
    let with = json!({"type": "with_zone", "zone": "Drum"});
    let mut s = FvSolver::new(&setup_both(with.clone(), with, zone), "Gap", annulus(32, 8)).unwrap();
    assert!(s.warnings().is_empty(), "{:?}", s.warnings());
    let (error, torque) = solid_body(&mut s);
    assert!(error < 0.005, "largest velocity error {error} of the casing's speed");
    assert!(torque.abs() < 0.01 * couette, "torque {torque} N·m");
}

#[test]
fn a_rotating_inner_cylinder_drives_circular_couette_flow() {
    let motion = json!({"type": "rotating", "rpm": RPM, "origin": [0.0, 0.0, 0.0], "axis": [0.0, 0.0, 1.0]});
    let mut s = FvSolver::new(&setup(motion, json!([])), "Gap", annulus(32, 8)).unwrap();
    assert!(s.warnings().is_empty(), "{:?}", s.warnings());
    let (error, torque) = couette(&mut s);
    assert!(error < 0.03, "largest velocity error {error} of the wall speed");
    assert!((torque - 1.0).abs() < 0.02, "torque {torque} of the exact one");
    // the run's summary has the rotor's torque, shaft power and moment coefficient
    let lines = s.report_lines();
    assert!(lines.iter().any(|l| l.starts_with("wall Rotor at 60.00 rpm: torque") && l.contains("shaft power")), "{lines:?}");
}

#[test]
fn a_rotating_frame_around_the_cylinder_gives_the_same_flow() {
    // frozen rotor: a zone out to r = 0.75 turns with the inner wall; the casing is outside it
    let zone = json!([{"name": "Rotor zone", "shape": {"type": "cylinder", "centre": [0.0, 0.0, 0.05], "axis": [0.0, 0.0, 1.0], "radius": 0.75, "length": 1.0},
                       "model": {"type": "rotating", "rpm": RPM}}]);
    let mut s = FvSolver::new(&setup(json!({"type": "with_zone", "zone": "Rotor zone"}), zone), "Gap", annulus(32, 8)).unwrap();
    assert!(s.warnings().is_empty(), "{:?}", s.warnings());
    let (error, torque) = couette(&mut s);
    assert!(error < 0.03, "largest velocity error {error} of the wall speed");
    assert!((torque - 1.0).abs() < 0.02, "torque {torque} of the exact one");
    let lines = s.report_lines();
    assert!(lines.iter().any(|l| l.starts_with("rotating zone Rotor zone at 60.00 rpm: torque")), "{lines:?}");
    // the relative velocity is a field of the run: u − Ω × r in the zone
    let names: Vec<String> = s.fields().names(0).into_iter().map(|i| i.name).collect();
    assert!(names.iter().any(|n| n == "Relative velocity"), "{names:?}");
}

#[test]
fn a_casing_at_rest_inside_the_zone_is_no_problem_but_a_sliding_mesh_is_refused() {
    // the whole gap turns, casing included: a surface of revolution at rest in a rotating zone
    // is right (no warning), and the flow is the same
    let zone = |mode: &str| {
        json!([{"name": "Rotor zone", "shape": {"type": "cylinder", "centre": [0.0, 0.0, 0.05], "axis": [0.0, 0.0, 1.0], "radius": 2.0, "length": 1.0},
                 "model": {"type": "rotating", "rpm": RPM, "mode": mode}}])
    };
    let mut s = FvSolver::new(&setup(json!({"type": "with_zone", "zone": "Rotor zone"}), zone("frozen_rotor")), "Gap", annulus(32, 8)).unwrap();
    assert!(s.warnings().is_empty(), "{:?}", s.warnings());
    let (error, _) = couette(&mut s);
    assert!(error < 0.03, "largest velocity error {error} of the wall speed");
    let e = FvSolver::new(&setup(json!({"type": "with_zone", "zone": "Rotor zone"}), zone("sliding_mesh")), "Gap", annulus(32, 8)).err().unwrap();
    assert!(e.message.contains("sliding"), "{}", e.message);
    assert!(e.hint.as_deref().is_some_and(|h| h.contains("frozen rotor")), "{:?}", e.hint);
}
