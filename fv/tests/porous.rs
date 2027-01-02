// SPDX-License-Identifier: AGPL-3.0-or-later
//! Porous zones and nets through the shared solver contract: built from the case's physics
//! zones, run like any case, their figures in the run's notes in SI units, plain errors for a
//! zone without cells.

use fluidcraft_case::setup::Setup;
use fluidcraft_case::solver::{step_coupled, Solver};
use fluidcraft_fv::solver::FvSolver;
use fluidcraft_mesh::block::{BlockMesh, CellShape};
use fluidcraft_mesh::PatchKind;
use serde_json::{json, Value};

/// A slip channel 1 m long and 0.1 m high (40 × 2 cells, 2D), 0.1 m deep.
fn mesh() -> fluidcraft_mesh::PolyMesh {
    mesh_n(40)
}

/// The channel with `n` cells along it.
fn mesh_n(n: usize) -> fluidcraft_mesh::PolyMesh {
    BlockMesh::new_2d(n, 2, [0.0, 0.0], [1.0, 0.1], 0.1)
        .shape(CellShape::Hex)
        .side(0, "inlet", PatchKind::Patch)
        .side(1, "outlet", PatchKind::Patch)
        .side(2, "bottom", PatchKind::Symmetry)
        .side(3, "top", PatchKind::Symmetry)
        .build()
        .unwrap()
}

/// Water at 1 m/s through the channel, with the physics zones `zones`.
fn setup(zones: Value) -> Setup {
    serde_json::from_value(json!({
        "materials": [{"name": "Water", "density": 1000.0, "viscosity": 1e-3}],
        "physics": [{"name": "Flow", "phases": {"type": "single", "material": "Water"}, "time": "steady",
                     "turbulence": "laminar", "gravity": null, "initial": {"type": "uniform", "velocity": [1.0, 0.0, 0.0]}}],
        "regions": [{"name": "Channel", "physics": "Flow",
                     "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "zones": zones,
                     "boundaries": [
                        {"name": "Inflow", "surfaces": ["inlet"], "type": "inlet", "speed": 1.0, "direction": [1.0, 0.0, 0.0]},
                        {"name": "Outflow", "surfaces": ["outlet"], "type": "outlet", "pressure": 0.0},
                        {"name": "Sides", "surfaces": ["bottom", "top"], "type": "wall", "slip": true}]}]
    }))
    .unwrap()
}

fn run(s: &mut FvSolver, steps: usize) {
    for _ in 0..steps {
        step_coupled(s, &mut [], 1.0, 1, 0.0).unwrap();
    }
}

/// The number after `label` in the note of zone `zone`.
fn figure(notes: &[String], zone: &str, label: &str) -> f64 {
    let line = notes.iter().find(|n| n.starts_with(&format!("Zone {zone}:"))).unwrap_or_else(|| panic!("no note for {zone}: {notes:?}"));
    let rest = &line[line.find(label).unwrap_or_else(|| panic!("no {label} in {line}")) + label.len()..];
    rest.split_whitespace().next().unwrap().trim_end_matches(',').parse().unwrap()
}

#[test]
fn a_porous_zone_from_the_case_takes_its_pressure_drop() {
    // Δp = μ/K u L + ½ ρ C2 u² L = 1e-3 · 2e4 · 0.5 + 0.5 · 1000 · 0.04 · 0.5 = 10 + 10 Pa
    let s = setup(json!([{"name": "Filter", "shape": {"type": "box", "min": [0.25, -1, -1], "max": [0.75, 1, 1]},
                          "model": {"type": "porous", "viscous": [2e4, 2e4, 2e4], "inertial": [0.04, 0.04, 0.04]}}]));
    let mut f = FvSolver::new(&s, "Channel", mesh()).unwrap();
    run(&mut f, 300);
    let notes = f.report_lines();
    let dp = figure(&notes, "Filter", "pressure drop");
    assert!((dp - 20.0).abs() < 0.01, "Δp = {dp} Pa: {notes:?}");
    // the force on the filter: Δp over the 0.1 × 0.1 m cross-section
    let fx = figure(&notes, "Filter", "force x");
    assert!((fx - 0.2).abs() < 0.001, "{notes:?}");
    // the zones' resistance is a field for scenes
    use fluidcraft_case::field::FieldSource;
    assert!(f.names(0).iter().any(|i| i.name == "Zone resistance"));
}

#[test]
fn a_packed_bed_takes_ergun_s_pressure_drop() {
    // spheres of 5 cm at porosity 0.4, water at 1 m/s superficial, a bed 0.5 m long (Ergun 1952):
    // Δp/L = 150 μ (1 − ε)² u / (ε³ d²) + 1.75 ρ (1 − ε) u² / (ε³ d) = 337.5 + 328 125 Pa/m
    let (eps, d, mu, rho, u) = (0.4f64, 0.05, 1e-3, 1000.0, 1.0);
    let ergun = 0.5 * (150.0 * mu * (1.0 - eps).powi(2) * u / (eps.powi(3) * d * d) + 1.75 * rho * (1.0 - eps) * u * u / (eps.powi(3) * d));
    let s = setup(json!([{"name": "Bed", "shape": {"type": "box", "min": [0.25, -1, -1], "max": [0.75, 1, 1]},
                          "model": {"type": "porous", "viscous": [0, 0, 0], "inertial": [0, 0, 0], "porosity": 0.4,
                                    "fit": {"from": "packed_bed", "diameter": 0.05}}}]));
    // Each cell of the bed takes 16 (20 cells along) or 4 (80 cells) dynamic pressures. Up to 0.14.0 the pressure drop
    // came out low by about one cell's share.
    let error = |n: usize| {
        let mut f = FvSolver::new(&s, "Channel", mesh_n(n)).unwrap();
        run(&mut f, 400);
        let notes = f.report_lines();
        figure(&notes, "Bed", "pressure drop") / ergun - 1.0
    };
    let (coarse, fine) = (error(40), error(160));
    println!("a packed bed's pressure drop against Ergun's: {coarse:.1e} off with 20 cells along it, {fine:.1e} with 80");
    assert!(coarse.abs() < 1e-4 && fine.abs() < 1e-4, "{coarse} with 20 cells along the bed, {fine} with 80");
}

#[test]
fn a_net_across_the_channel_reports_its_drag() {
    // Sn = 0.25, flow straight through: C_D = 0.33·0.25 + 6.54·0.0625 − 4.88·0.015625 = 0.415;
    // drag ½ ρ C_D u² A = 0.5 · 1000 · 0.415 · 0.01 = 2.075 N
    let s = setup(json!([{"name": "Net", "shape": {"type": "box", "min": [0.45, -1, -1], "max": [0.55, 1, 1]},
                          "model": {"type": "net", "solidity": 0.25, "twine_diameter": 0.002, "bar_length": 0.02, "open_water": false}}]));
    let mut f = FvSolver::new(&s, "Channel", mesh()).unwrap();
    run(&mut f, 300);
    let notes = f.report_lines();
    let drag = figure(&notes, "Net", "drag");
    assert!((drag - 2.075).abs() < 0.001, "drag {drag} N: {notes:?}");
    assert!(figure(&notes, "Net", "lift").abs() < 1e-3);
    assert!((figure(&notes, "Net", "net solidity") - 0.25).abs() < 1e-9);
}

#[test]
fn a_net_cage_slows_the_flow_inside_and_reports_its_drag() {
    // a cage of radius 0.45 m and depth 0.9 m (axis up) in a slip box of 0.15 m cells, a viscous
    // fluid so that the laminar run settles in a few iterations; Løland's net of Sn ≈ 0.23 in
    // open water
    let m = BlockMesh::new([16, 10, 10], [-0.9, -0.75, -0.75], [1.5, 0.75, 0.75]).side(0, "inlet", PatchKind::Patch).side(1, "outlet", PatchKind::Patch).build().unwrap();
    let s: Setup = serde_json::from_value(json!({
        "materials": [{"name": "Syrup", "density": 1000.0, "viscosity": 0.05}],
        "physics": [{"name": "Flow", "phases": {"type": "single", "material": "Syrup"}, "time": "steady",
                     "turbulence": "laminar", "gravity": null, "initial": {"type": "uniform", "velocity": [1.0, 0.0, 0.0]}}],
        "regions": [{"name": "Sea", "physics": "Flow",
                     "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "zones": [{"name": "Cage", "shape": {"type": "cylinder", "centre": [0, 0, 0], "axis": [0, 0, 1], "radius": 0.45, "length": 0.9},
                                "model": {"type": "net", "twine_diameter": 0.003, "bar_length": 0.025}}],
                     "boundaries": [
                        {"name": "Inflow", "surfaces": ["inlet"], "type": "inlet", "speed": 1.0, "direction": [1.0, 0.0, 0.0]},
                        {"name": "Outflow", "surfaces": ["outlet"], "type": "outlet", "pressure": 0.0},
                        {"name": "Sides", "surfaces": ["ymin", "ymax", "zmin", "zmax"], "type": "wall", "slip": true}]}]
    }))
    .unwrap();
    let mut f = FvSolver::new(&s, "Sea", m).unwrap();
    run(&mut f, 25);
    let notes = f.report_lines();
    let drag = figure(&notes, "Cage", "drag");
    let inside = figure(&notes, "Cage", "speed inside");
    println!("the cage: drag {drag:.1} N, speed inside {inside:.1} % of the inflow");
    // the cage holds the flow back: of the order of ½ ρ C_D U² over the front and the back of
    // the net (C_D0 ≈ 0.41 for Sn ≈ 0.23, 0.81 m² each, more in open water): a few hundred N
    assert!(drag > 100.0 && drag < 600.0, "{notes:?}");
    assert!(inside > 50.0 && inside < 99.0, "{notes:?}");
    assert!(figure(&notes, "Cage", "lift").abs() < 0.05 * drag, "{notes:?}");
    assert!((figure(&notes, "Cage", "cells across the net layer") - 3.0).abs() < 1e-9);
}

#[test]
fn a_zone_without_cells_and_a_bad_zone_are_plain_errors() {
    // a box between two cell centres holds none
    let s = setup(json!([{"name": "Thin", "shape": {"type": "box", "min": [0.5, -1, -1], "max": [0.51, 1, 1]},
                          "model": {"type": "porous", "viscous": [1e4, 1e4, 1e4], "inertial": [0, 0, 0]}}]));
    let e = FvSolver::new(&s, "Channel", mesh()).err().unwrap();
    assert!(e.message.contains("holds no cell centre"), "{e}");
    assert_eq!(e.node.unwrap().0, "regions/Channel/zones/Thin");
    // a packed bed needs a porosity below 1
    let s = setup(json!([{"name": "Bed", "shape": {"type": "box", "min": [0.25, -1, -1], "max": [0.75, 1, 1]},
                          "model": {"type": "porous", "viscous": [0, 0, 0], "inertial": [0, 0, 0], "fit": {"from": "packed_bed", "diameter": 0.005}}}]));
    let e = FvSolver::new(&s, "Channel", mesh()).err().unwrap();
    assert!(e.message.contains("porosity"), "{e}");
    // a cage that misses the mesh
    let s = setup(json!([{"name": "Cage", "shape": {"type": "cylinder", "centre": [5, 5, 0], "axis": [0, 0, 1], "radius": 0.2, "length": 0.1},
                          "model": {"type": "net", "twine_diameter": 0.002, "bar_length": 0.02}}]));
    assert!(FvSolver::new(&s, "Channel", mesh()).is_err());
}
