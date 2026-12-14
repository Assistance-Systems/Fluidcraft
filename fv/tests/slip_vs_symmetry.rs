// SPDX-License-Identifier: AGPL-3.0-or-later
//! A slip wall and a symmetry plane move the fluid alike (no flow through, no shear) but are not
//! the same for heat and passive scalars: a slip wall is a wall, adiabatic and without scalar
//! flux unless you give it a temperature, a flux or a scalar value; a symmetry plane is a
//! mirror, and nothing is imposed on it. One channel, the same condition on a slip floor and on
//! a symmetry ceiling.

use fluidcraft_case::setup::{Energy, PassiveScalar, Setup, SetupEdit, ThermalBc};
use fluidcraft_case::solver::step_coupled;
use fluidcraft_fv::solver::FvSolver;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::PatchKind;
use serde_json::json;

fn mesh() -> fluidcraft_mesh::PolyMesh {
    BlockMesh::new_2d(12, 6, [0.0, 0.0], [2.0, 1.0], 0.1)
        .side(0, "inlet", PatchKind::Patch)
        .side(1, "outlet", PatchKind::Patch)
        .side(2, "floor", PatchKind::Wall)
        .side(3, "ceiling", PatchKind::Symmetry)
        .build()
        .unwrap()
}

/// Air at 300 K and a tracer at 0 coming in, a slip floor and a symmetry ceiling, each with
/// `give` the same heat and tracer conditions when it is true.
fn channel(give: bool) -> Setup {
    let mut s: Setup = serde_json::from_value(json!({
        "materials": [{"name": "Gas", "density": 1.0, "viscosity": 0.01, "thermal": {"specific_heat": 1000.0, "conductivity": 10.0, "expansion": 3e-3}}],
        "physics": [{"name": "Flow", "phases": {"type": "single", "material": "Gas"}, "time": "steady",
                     "turbulence": "laminar", "gravity": null, "initial": {"type": "uniform", "velocity": [1.0, 0.0, 0.0]}}],
        "regions": [{"name": "Channel", "physics": "Flow",
                     "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": [
                        {"name": "Inflow", "surfaces": ["inlet"], "type": "inlet", "speed": 1.0, "direction": [1.0, 0.0, 0.0]},
                        {"name": "Outflow", "surfaces": ["outlet"], "type": "outlet", "pressure": 0.0},
                        {"name": "Floor", "surfaces": ["floor"], "type": "wall", "slip": true},
                        {"name": "Ceiling", "surfaces": ["ceiling"], "type": "symmetry"}]}]
    }))
    .unwrap();
    s.apply(SetupEdit::SetEnergy { physics: "Flow".into(), energy: Some(Energy::at(300.0)) }).unwrap();
    let mut tracer = PassiveScalar::gas("Tracer");
    tracer.diffusivity = 1e-2;
    tracer.initial = 0.0;
    s.apply(SetupEdit::AddScalar { physics: "Flow".into(), scalar: tracer }).unwrap();
    if give {
        for name in ["Floor", "Ceiling"] {
            s.apply(SetupEdit::SetBoundaryThermal { region: "Channel".into(), name: name.into(), thermal: Some(ThermalBc::Temperature { value: 340.0 }) }).unwrap();
            s.apply(SetupEdit::SetBoundaryScalar { region: "Channel".into(), name: name.into(), scalar: "Tracer".into(), value: Some(1.0), flux: false }).unwrap();
        }
    }
    s
}

/// The largest T − 300 and the largest tracer in the cells of the row next to `y`.
fn near(s: &FvSolver, y: f64) -> (f64, f64) {
    let (t, tr) = (s.flow.scalar("T").unwrap(), s.flow.scalar("Tracer").unwrap());
    let cc = s.flow.m.mesh.cell_centres();
    let rows: Vec<usize> = (0..cc.len()).filter(|&c| (cc[c][1] - y).abs() < 0.1).collect();
    assert!(!rows.is_empty());
    (rows.iter().map(|&c| t.cells[c] - 300.0).fold(0.0, f64::max), rows.iter().map(|&c| tr.cells[c]).fold(0.0, f64::max))
}

fn run(s: &Setup) -> FvSolver {
    let mut f = FvSolver::new(s, "Channel", mesh()).unwrap();
    for _ in 0..300 {
        step_coupled(&mut f, &mut [], 1.0, 1, 0.0).unwrap();
    }
    f
}

#[test]
fn a_slip_wall_is_adiabatic_without_a_condition_and_a_wall_with_one_a_symmetry_plane_stays_a_mirror() {
    // without conditions: both are adiabatic and pass no tracer
    let f = run(&channel(false));
    for y in [0.05, 0.95] {
        let (dt, tracer) = near(&f, y);
        assert!(dt.abs() < 1e-6 && tracer.abs() < 1e-6, "y = {y}: T rise {dt}, tracer {tracer}");
    }
    // the same 340 K and tracer 1 given to both: the slip floor takes them, the symmetry ceiling does not
    let f = run(&channel(true));
    let (floor_t, floor_tracer) = near(&f, 0.05);
    let (ceiling_t, ceiling_tracer) = near(&f, 0.95);
    assert!(floor_t > 1.0 && floor_tracer > 0.01, "the slip floor heats and feeds the fluid: T rise {floor_t}, tracer {floor_tracer}");
    // (what reaches the ceiling is the floor's heat conducted and its tracer diffused across)
    assert!(ceiling_t < 0.01 * floor_t && ceiling_tracer < 0.01 * floor_tracer, "a mirror imposes nothing: T rise {ceiling_t}, tracer {ceiling_tracer}");
    // and the same with the floor's conditions left off: the ceiling then sees the same, nothing of its own
    let mut s = channel(true);
    s.apply(SetupEdit::SetBoundaryThermal { region: "Channel".into(), name: "Floor".into(), thermal: None }).unwrap();
    s.apply(SetupEdit::SetBoundaryScalar { region: "Channel".into(), name: "Floor".into(), scalar: "Tracer".into(), value: None, flux: false }).unwrap();
    let (ceiling_t, ceiling_tracer) = near(&run(&s), 0.95);
    assert!(ceiling_t.abs() < 1e-6 && ceiling_tracer.abs() < 1e-6, "T rise {ceiling_t}, tracer {ceiling_tracer}");
}

#[test]
fn the_setup_check_says_a_symmetry_plane_ignores_a_heat_condition() {
    let s = channel(true);
    let issues = s.issues();
    let hit: Vec<_> = issues.iter().filter(|i| i.rule == "boundary.thermal_symmetry").collect();
    assert_eq!(hit.len(), 1, "{issues:?}");
    assert!(hit[0].message.contains("Ceiling") && hit[0].message.contains("mirror"), "{}", hit[0].message);
    assert!(channel(false).issues().iter().all(|i| i.rule != "boundary.thermal_symmetry"));
}
