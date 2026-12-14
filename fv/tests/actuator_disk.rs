// SPDX-License-Identifier: AGPL-3.0-or-later
//! Propeller disks and fans through the case: a zone in the setup becomes a force on the flow,
//! shows as a field, reports its operating point and warns in plain words.

use fluidcraft_case::setup::Setup;
use fluidcraft_case::solver::{step_coupled, Solver};
use fluidcraft_fv::solver::FvSolver;
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::{BlockMesh, CellShape};
use fluidcraft_mesh::PatchKind;
use serde_json::{json, Value};

/// A channel 1 m long and 0.1 m square, 40 cells along it; slip sides, one patch per plane.
fn mesh() -> fluidcraft_mesh::PolyMesh {
    BlockMesh::new([40, 2, 2], [0.0; 3], [1.0, 0.1, 0.1])
        .shape(CellShape::Hex)
        .side(0, "inlet", PatchKind::Patch)
        .side(1, "outlet", PatchKind::Patch)
        .side(2, "bottom", PatchKind::Symmetry)
        .side(3, "top", PatchKind::Symmetry)
        .side(4, "back", PatchKind::Symmetry)
        .side(5, "front", PatchKind::Symmetry)
        .build()
        .unwrap()
}

/// Water at 1 m/s through the channel, with `zone` (a physics zone's JSON) in it.
fn setup(zone: Value) -> Setup {
    serde_json::from_value(json!({
        "materials": [{"name": "Water", "density": 1000.0, "viscosity": 1e-3}],
        "physics": [{"name": "Flow", "phases": {"type": "single", "material": "Water"}, "time": "steady",
                     "turbulence": "laminar", "gravity": null, "initial": {"type": "uniform", "velocity": [1.0, 0.0, 0.0]}}],
        "regions": [{"name": "Channel", "physics": "Flow",
                     "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": [
                        {"name": "Inflow", "surfaces": ["inlet"], "type": "inlet", "speed": 1.0, "direction": [1.0, 0.0, 0.0]},
                        {"name": "Outflow", "surfaces": ["outlet"], "type": "outlet", "pressure": 0.0},
                        {"name": "Sides", "surfaces": ["bottom", "top", "back", "front"], "type": "symmetry"}],
                     "zones": [zone]}]
    }))
    .unwrap()
}

/// A disk across the channel at `x`, 0.1 m thick, with the channel's area (0.01 m²).
fn cylinder(x: f64) -> Value {
    json!({"type": "cylinder", "centre": [x, 0.05, 0.05], "axis": [1.0, 0.0, 0.0], "radius": 0.1 / std::f64::consts::PI.sqrt(), "length": 0.1})
}

fn run(s: &mut FvSolver, iterations: usize) {
    for _ in 0..iterations {
        step_coupled(s, &mut [], 1.0, 1, 0.0).unwrap();
    }
}

/// The pressure (Pa) averaged over the cells with x < 0.2.
fn upstream_pressure(s: &FvSolver) -> f64 {
    let p = s.fields().cell_values(0, "Pressure").unwrap();
    let m = FvMesh::new(mesh());
    let up: Vec<f64> = m.mesh.cell_centres().iter().zip(p.iter()).filter(|(c, _)| c[0] < 0.2).map(|(_, p)| *p).collect();
    up.iter().sum::<f64>() / up.len() as f64
}

#[test]
fn a_propeller_disk_in_the_case_pushes_shows_and_reports() {
    // C_T = 1: 5 N on 0.01 m² of water at 1 m/s raises the pressure by 500 Pa across the disk,
    // so with the outlet at 0 Pa the channel upstream is at −500 Pa
    let zone = json!({"name": "Prop", "shape": cylinder(0.5), "model": {"type": "actuator_disk", "thrust": 5.0, "torque": 0.05}});
    let mut s = FvSolver::new(&setup(zone), "Channel", mesh()).unwrap();
    run(&mut s, 300);
    let p = upstream_pressure(&s);
    assert!((p + 500.0).abs() < 5.0, "upstream pressure {p} Pa, expected −500");
    // the force field integrates to the thrust
    let f = s.fields().cell_values(0, "Propeller force").expect("a propeller force field");
    let m = FvMesh::new(mesh());
    let thrust: f64 = m.mesh.cell_volumes().iter().enumerate().map(|(c, v)| f[3 * c] * v).sum();
    assert!((thrust - 5.0).abs() < 1e-9, "thrust {thrust}");
    let info = s.fields().names(0).into_iter().find(|i| i.name == "Propeller force").unwrap();
    assert_eq!((info.unit.as_str(), info.components), ("N/m³", 3));
    let report = s.report_lines();
    assert!(report.iter().any(|l| l.starts_with("Zone Prop: Thrust 5.000 N, Torque 0.05000 N·m")), "{report:?}");
    // 16 cells: the run says so, with what to do
    let w = s.warnings();
    assert!(w.iter().any(|w| w.contains("only 16 cells") && w.contains("refine")), "{w:?}");
}

#[test]
fn the_open_water_curve_sets_the_thrust_from_the_inflow() {
    // n = 10 rev/s, D = 0.113 m; the advance speed on a plane one diameter upstream is the
    // channel's 1 m/s (to the cell velocities' wiggle), so J = 1/(nD) = 0.886
    let curve = json!([{"j": 0.0, "kt": 0.5, "kq": 0.07}, {"j": 1.2, "kt": 0.08, "kq": 0.022}]);
    let model = json!({"type": "actuator_disk", "thrust": 0.0, "mode": "open_water", "rpm": 600.0, "open_water": curve, "inflow": "upstream", "rotation": "clockwise"});
    let mut s = FvSolver::new(&setup(json!({"name": "Prop", "shape": cylinder(0.5), "model": model})), "Channel", mesh()).unwrap();
    run(&mut s, 100);
    let d = 0.2 / std::f64::consts::PI.sqrt();
    let j = 1.0 / (10.0 * d);
    let kt = 0.5 - 0.35 * j;
    let report = s.report_lines().join("\n");
    let value = |label: &str| -> f64 {
        let at = report.find(label).unwrap_or_else(|| panic!("{label} in {report}")) + label.len() + 1;
        report[at..].split([' ', ',']).next().unwrap().parse().unwrap()
    };
    assert!((value("Advance ratio J") - j).abs() < 0.01 * j, "{report}");
    assert!((value("Thrust coefficient KT") - kt).abs() < 0.01 * kt, "{report}");
    // T = ρ n² D⁴ KT, to the four figures the report gives
    let t = 1000.0 * 100.0 * d.powi(4) * value("Thrust coefficient KT");
    assert!((value("Thrust") - t).abs() < 2e-3 * t, "{report}");
    assert!(report.contains("Open-water efficiency") && report.contains("Power"), "{report}");
    assert!(!s.warnings().iter().any(|w| w.contains("beyond")), "{:?}", s.warnings());
}

#[test]
fn a_fan_in_the_case_works_at_its_curves_point() {
    // 0.01 m³/s through the fan, where its curve rises 300 Pa
    let curve = json!([{"flow": 0.0, "pressure_rise": 400.0}, {"flow": 0.02, "pressure_rise": 200.0}]);
    let zone = json!({"name": "Fan", "shape": cylinder(0.5), "model": {"type": "fan", "curve": curve}});
    let mut s = FvSolver::new(&setup(zone), "Channel", mesh()).unwrap();
    run(&mut s, 300);
    let p = upstream_pressure(&s);
    assert!((p + 300.0).abs() < 5.0, "upstream pressure {p} Pa, expected −300");
    // the flow through the fan is the mean axial velocity of its cells (1 m/s to the cell
    // velocities' wiggle) times its area
    let report = s.report_lines().join("\n");
    let value = |label: &str| -> f64 {
        let at = report.find(label).unwrap_or_else(|| panic!("{label} in {report}")) + label.len() + 1;
        report[at..].split([' ', ',']).next().unwrap().parse().unwrap()
    };
    let (flow, rise) = (value("Volume flow"), value("Pressure rise"));
    assert!(report.starts_with("Zone Fan: ") && (flow - 0.01).abs() < 1e-4, "{report}");
    assert!((rise - (400.0 - 1e4 * flow)).abs() < 0.1, "{report}");
    assert!(s.fields().cell_values(0, "Fan force").is_some());
}

#[test]
fn disks_out_of_place_give_plain_errors_and_warnings() {
    // a ball is no disk
    let ball = json!({"name": "Prop", "shape": {"type": "sphere", "centre": [0.5, 0.05, 0.05], "radius": 0.05}, "model": {"type": "actuator_disk", "thrust": 5.0}});
    let e = FvSolver::new(&setup(ball), "Channel", mesh()).err().unwrap();
    assert!(e.message.contains("cylinder") && e.hint.is_some(), "{e}");
    assert!(e.node.as_ref().is_some_and(|n| n.0.ends_with("zones/Prop")), "{e:?}");
    let fan_ball =
        json!({"name": "Fan", "shape": {"type": "sphere", "centre": [0.5, 0.05, 0.05], "radius": 0.05}, "model": {"type": "fan", "curve": [{"flow": 0.0, "pressure_rise": 1.0}]}});
    let e = FvSolver::new(&setup(fan_ball), "Channel", mesh()).err().unwrap();
    assert!(e.message.contains("cylinder"), "{e}");
    // a disk 0.15 m from the inlet (1.4 diameters to the nearest inlet face) is warned about
    let near = json!({"name": "Prop", "shape": cylinder(0.15), "model": {"type": "actuator_disk", "thrust": 5.0}});
    let s = FvSolver::new(&setup(near), "Channel", mesh()).unwrap();
    let w = s.warnings();
    assert!(w.iter().any(|w| w.contains("the inlet \"Inflow\" is 1.4 diameters")), "{w:?}");
    assert!(!w.iter().any(|w| w.contains("outlet")), "{w:?}");
}
