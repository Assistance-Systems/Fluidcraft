// SPDX-License-Identifier: AGPL-3.0-or-later
//! Blade-element disks and actuator lines through the case: a zone in the setup becomes a force
//! on the flow, shows as a field, reports its thrust, torque and coefficients and the loading
//! along its blades, and warns in plain words.

use fluidcraft_case::setup::Setup;
use fluidcraft_case::solver::{step_coupled, Solver};
use fluidcraft_fv::solver::FvSolver;
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::{BlockMesh, CellShape};
use fluidcraft_mesh::PatchKind;
use serde_json::{json, Value};

/// A box `size` long, wide and high around the origin, `n` cells along each side; slip sides,
/// one patch per plane, the flow along x.
fn mesh(n: usize, size: [f64; 3]) -> fluidcraft_mesh::PolyMesh {
    let h = size.map(|s| s / 2.0);
    BlockMesh::new([n, n, n], [-h[0], -h[1], -h[2]], h)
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

/// A fluid of density `rho` and viscosity `mu` at 1 m/s along x through the box, `time`
/// steady or transient, with `zone` (a physics zone's JSON) in it.
fn setup(zone: Value, rho: f64, mu: f64, time: &str) -> Setup {
    serde_json::from_value(json!({
        "materials": [{"name": "Fluid", "density": rho, "viscosity": mu}],
        "physics": [{"name": "Flow", "phases": {"type": "single", "material": "Fluid"}, "time": time,
                     "turbulence": "laminar", "gravity": null, "initial": {"type": "uniform", "velocity": [1.0, 0.0, 0.0]}}],
        "regions": [{"name": "Box", "physics": "Flow",
                     "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": [
                        {"name": "Inflow", "surfaces": ["inlet"], "type": "inlet", "speed": 1.0, "direction": [1.0, 0.0, 0.0]},
                        {"name": "Outflow", "surfaces": ["outlet"], "type": "outlet", "pressure": 0.0},
                        {"name": "Sides", "surfaces": ["bottom", "top", "back", "front"], "type": "symmetry"}],
                     "zones": [zone]}]
    }))
    .unwrap()
}

/// The number after `label` in `report`.
fn value(report: &str, label: &str) -> f64 {
    let at = report.find(label).unwrap_or_else(|| panic!("{label} in {report}")) + label.len() + 1;
    report[at..].split([' ', ',']).next().unwrap().parse().unwrap_or_else(|_| panic!("{label} in {report}"))
}

/// The integral of the x component of the three-component cell field `name` over the cells.
fn integral_x(s: &FvSolver, m: &FvMesh, name: &str) -> f64 {
    let f = s.fields().cell_values(0, name).unwrap_or_else(|| panic!("a field {name}"));
    m.mesh.cell_volumes().iter().enumerate().map(|(c, v)| f[3 * c] * v).sum()
}

#[test]
fn a_blade_element_disk_in_the_case_pushes_reports_and_tabulates() {
    // a three-bladed propeller filling a water channel at 1 m/s; its thrust comes from its
    // sections (thin-aerofoil default) at the velocity the flow has at the disk
    // (J = 0.8: about 5° angle of attack at 0.7 R before the flow speeds up, C_T ≈ 0.7)
    let blades = json!({"count": 3, "kind": "propeller",
                        "sections": [{"r": 0.2, "chord": 0.2, "twist": 25.0}, {"r": 1.0, "chord": 0.2, "twist": 25.0}],
                        "reference_speed": 1.0});
    let model = json!({"type": "actuator_disk", "mode": "blade_element", "rpm": 187.5, "hub_radius": 0.04, "rotation": "clockwise", "blades": blades});
    let shape = json!({"type": "cylinder", "centre": [0.0, 0.0, 0.0], "axis": [1.0, 0.0, 0.0], "radius": 0.2, "length": 0.25});
    let size = [1.0, 0.4, 0.4];
    let mut s = FvSolver::new(&setup(json!({"name": "Prop", "shape": shape, "model": model}), 1000.0, 1e-3, "steady"), "Box", mesh(10, size)).unwrap();
    for _ in 0..60 {
        step_coupled(&mut s, &mut [], 1.0, 1, 0.0).unwrap();
    }
    let report = s.report_lines().join("\n");
    assert!(report.starts_with("Zone Prop: Thrust "), "{report}");
    for label in ["Torque", "Power", "Advance ratio J", "Thrust coefficient KT", "Torque coefficient KQ", "Open-water efficiency"] {
        assert!(report.contains(label), "{label}: {report}");
    }
    // a propeller pushes the fluid downstream; the force field integrates to the thrust
    let thrust = value(&report, "Thrust");
    assert!(thrust > 0.0, "{report}");
    let m = FvMesh::new(mesh(10, size));
    let pushed = integral_x(&s, &m, "Propeller force");
    assert!((pushed - thrust).abs() < 1e-3 * thrust, "{pushed} vs {thrust}: {report}");
    // J = U/(nD) with the reference speed
    let j = 1.0 / (187.5 / 60.0 * 0.4);
    assert!((value(&report, "Advance ratio J") - j).abs() < 1e-3 * j, "{report}");
    // the loading along the blades, then what the run found: the thin-aerofoil default and a
    // coarse disk
    assert!(report.contains("Zone Prop: loading along the blades, averaged around the disk"), "{report}");
    let w = s.warnings().join("\n");
    assert!(w.contains("thin-aerofoil") && w.contains("blade-element disk \"Prop\""), "{w}");
}

#[test]
fn an_actuator_line_in_the_case_turns_reports_and_shows() {
    // a three-bladed turbine in air at 1 m/s, turning at 60 rpm, for a few steps
    let polar = json!({"name": "Flat", "rows": [{"alpha": -20.0, "cl": -2.0, "cd": 0.01}, {"alpha": 20.0, "cl": 2.0, "cd": 0.01}]});
    let blades = json!({"count": 3, "kind": "turbine", "polars": [polar],
                        "sections": [{"r": 0.1, "chord": 0.1, "twist": 5.0}, {"r": 1.0, "chord": 0.05, "twist": 0.0}]});
    let model = json!({"type": "actuator_line", "rpm": 60.0, "hub_radius": 0.05, "blades": blades});
    let shape = json!({"type": "cylinder", "centre": [0.0, 0.0, 0.0], "axis": [1.0, 0.0, 0.0], "radius": 0.6, "length": 0.3});
    let size = [2.0, 2.0, 2.0];
    let mut s = FvSolver::new(&setup(json!({"name": "Rotor", "shape": shape, "model": model}), 1.2, 1.8e-5, "transient"), "Box", mesh(12, size)).unwrap();
    for _ in 0..4 {
        step_coupled(&mut s, &mut [], 0.02, 3, 0.0).unwrap();
    }
    let report = s.report_lines().join("\n");
    assert!(report.starts_with("Zone Rotor: Thrust "), "{report}");
    for label in ["Torque", "Power", "Tip speed ratio", "Thrust coefficient CT", "Power coefficient CP"] {
        assert!(report.contains(label), "{label}: {report}");
    }
    // λ = Ω R / U with the inlet's speed: 2π · 0.6
    assert!((value(&report, "Tip speed ratio") - 2.0 * std::f64::consts::PI * 0.6).abs() < 1e-3, "{report}");
    // a turbine brakes the flow: the force field integrates to minus its thrust
    let thrust = value(&report, "Thrust");
    assert!(thrust > 0.0, "{report}");
    let m = FvMesh::new(mesh(12, size));
    let braked = integral_x(&s, &m, "Actuator line force");
    assert!((braked + thrust).abs() < 1e-3 * thrust, "{braked} vs {thrust}: {report}");
    assert!(report.contains("Zone Rotor: loading along the blades, all blades, at the last time step"), "{report}");
    // a coarse rotor: the run says so, with what to do
    let w = s.warnings().join("\n");
    assert!(w.contains("radius spans only") && w.contains("refine"), "{w}");
}

#[test]
fn blade_models_out_of_place_give_plain_errors_and_warnings() {
    // a disk on its blade elements without blades
    let shape = json!({"type": "cylinder", "centre": [0.0, 0.0, 0.0], "axis": [1.0, 0.0, 0.0], "radius": 0.6, "length": 0.5});
    let disk = json!({"name": "Prop", "shape": shape, "model": {"type": "actuator_disk", "mode": "blade_element", "rpm": 600.0}});
    let e = FvSolver::new(&setup(disk, 1000.0, 1e-3, "steady"), "Box", mesh(6, [2.0; 3])).err().unwrap();
    assert!(e.message.contains("needs its blades") && e.hint.is_some(), "{e:?}");
    assert!(e.node.as_ref().is_some_and(|n| n.0.ends_with("zones/Prop")), "{e:?}");
    // an actuator line in a steady run (which the case's check stops first) stands still, and
    // says so
    let blades = json!({"sections": [{"r": 0.2, "chord": 0.1, "twist": 5.0}, {"r": 1.0, "chord": 0.05, "twist": 0.0}]});
    let line = json!({"name": "Rotor", "shape": shape, "model": {"type": "actuator_line", "rpm": 60.0, "blades": blades}});
    let mut s = FvSolver::new(&setup(line, 1.2, 1.8e-5, "steady"), "Box", mesh(6, [2.0; 3])).unwrap();
    step_coupled(&mut s, &mut [], 1.0, 1, 0.0).unwrap();
    assert!(s.warnings().iter().any(|w| w.contains("the run is steady")), "{:?}", s.warnings());
}
