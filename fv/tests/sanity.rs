// SPDX-License-Identifier: AGPL-3.0-or-later
//! A flow that cannot be is told: a run whose speed passes anything there is, or whose numbers are no numbers, stops with an error at
//! once instead of going on until they are infinite, and a steady flow that holds more energy than comes in with it ends with a warning.

use fluidcraft_case::setup::{Energy, Setup, SetupEdit};
use fluidcraft_case::solver::{step_coupled, Solver};
use fluidcraft_fv::eulerian::case::eulerian_run;
use fluidcraft_fv::sanity::{most_energy, GAIN, LIMIT};
use fluidcraft_fv::solver::FvSolver;
use fluidcraft_fv::vof::inter::Settings;
use fluidcraft_fv::vof::{FreeSurfaceBc, FreeSurfaceRun, TimeStepControl, TwoPhase};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::PatchKind;
use serde_json::json;

/// A cylinder in a channel of water that comes in at 0.2 m/s and 300 K, steady.
fn cylinder(turbulence: &str) -> FvSolver {
    let path = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/data/dfg_h010.msh");
    let mesh = fluidcraft_mesh::gmsh::read(std::path::Path::new(path), 0.01).unwrap();
    let mut setup: Setup = serde_json::from_value(json!({
        "materials": [{"name": "Test fluid", "density": 1000.0, "viscosity": 1.0,
                       "thermal": {"specific_heat": 1000.0, "conductivity": 1000.0, "expansion": 3e-3}}],
        "physics": [{"name": "Flow", "phases": {"type": "single", "material": "Test fluid"}, "time": "steady", "turbulence": turbulence,
                     "gravity": null, "initial": {"type": "uniform", "velocity": [0.2, 0.0, 0.0]}}],
        "regions": [{"name": "Channel", "physics": "Flow",
                     "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": [
                        {"name": "Inflow", "surfaces": ["inlet"], "type": "inlet", "speed": 0.2, "direction": [1.0, 0.0, 0.0]},
                        {"name": "Outflow", "surfaces": ["outlet"], "type": "outlet", "pressure": 0.0},
                        {"name": "Channel walls", "surfaces": ["walls"], "type": "wall"},
                        {"name": "cylinder", "surfaces": [], "type": "wall"}]}]
    }))
    .unwrap();
    setup.apply(SetupEdit::SetEnergy { physics: "Flow".into(), energy: Some(Energy::at(300.0)) }).unwrap();
    FvSolver::new(&setup, "Channel", mesh).unwrap()
}

#[test]
fn a_speed_no_flow_can_have_stops_the_run() {
    let mut s = cylinder("laminar");
    step_coupled(&mut s, &mut [], 1.0, 1, 0.0).unwrap();
    // finite, and far from where the numbers end: a run used to go on like this for tens of iterations
    s.flow.u[0].cells[1000] = 1e12;
    let at = s.flow.m.mesh.cell_centres()[1000];
    let e = step_coupled(&mut s, &mut [], 1.0, 1, 0.0).unwrap_err();
    assert!(e.message.starts_with("the flow diverged: its speed reached "), "{e}");
    assert!(e.hint.as_ref().unwrap().contains("Momentum under-relaxation (now 0.6)"), "{e}");
    // the place is where it goes fastest, beside the cell it began in: not the first of those it has got to
    let off = fluidcraft_mesh::geom::norm(fluidcraft_mesh::geom::sub(e.position.unwrap(), at));
    assert!(off < 0.02, "{off} m from it: {e}");
    assert_eq!(e.fix.unwrap().params["field"], "momentum_relaxation");
}

/// What is no number has got to a few cells when the run stops, and one of them is named. Where most of the mesh has none, no
/// place is.
#[test]
fn a_flow_without_numbers_says_where_it_began() {
    let mut s = cylinder("laminar");
    step_coupled(&mut s, &mut [], 1.0, 1, 0.0).unwrap();
    s.flow.p.cells[1000] = f64::NAN;
    let at = s.flow.m.mesh.cell_centres()[1000];
    let e = step_coupled(&mut s, &mut [], 1.0, 1, 0.0).unwrap_err();
    let off = fluidcraft_mesh::geom::norm(fluidcraft_mesh::geom::sub(e.position.unwrap(), at));
    assert!(e.message == "the flow diverged" && off < 0.02, "{off} m from it: {e}");
    assert!(e.hint.as_ref().unwrap().contains("near this point"), "{e}");
    s.flow.p.cells.fill(f64::NAN);
    let e = step_coupled(&mut s, &mut [], 1.0, 1, 0.0).unwrap_err();
    assert_eq!((e.message.as_str(), e.position), ("the flow diverged", None), "{e}");
    assert!(!e.hint.as_ref().unwrap().contains("near this point"), "{e}");
}

#[test]
fn a_temperature_that_is_no_number_stops_the_run() {
    let mut s = cylinder("laminar");
    step_coupled(&mut s, &mut [], 1.0, 1, 0.0).unwrap();
    // the water does not feel its temperature: the flow stays sound, and only the temperature is lost
    s.flow.scalars[0].field.cells[1000] = f64::NAN;
    let e = step_coupled(&mut s, &mut [], 1.0, 1, 0.0).unwrap_err();
    assert_eq!(e.message, "the temperature diverged");
    assert!(e.hint.as_ref().unwrap().contains("Energy under-relaxation"), "{e}");
    assert_eq!(e.fix.unwrap().params["field"], "energy_relaxation");
}

/// The flow stays sound without its turbulence, and a run went on to a drag that had nothing of it: a simple car with
/// Spalart–Allmaras, which had no wall distance in a few of its crushed cells.
#[test]
fn a_turbulence_equation_without_a_solution_stops_the_run() {
    let mut s = cylinder("spalart_allmaras");
    step_coupled(&mut s, &mut [], 1.0, 1, 0.0).unwrap();
    s.flow.turbulence.as_mut().unwrap().y[1000] = 1e-300;
    let e = step_coupled(&mut s, &mut [], 1.0, 1, 0.0).unwrap_err();
    assert_eq!(e.message, "the turbulence diverged: the equation for nu_tilde has no solution");
    assert!(e.hint.as_ref().unwrap().contains("Turbulence under-relaxation (now 0."), "{e}");
    assert_eq!(e.fix.unwrap().params["field"], "turbulence_relaxation");
}

/// A column of water about to fall in a tank.
fn tank() -> FreeSurfaceRun {
    let mesh = BlockMesh::new_2d(24, 12, [0.0, 0.0], [0.4, 0.2], 0.4 / 24.0)
        .side(0, "walls", PatchKind::Wall)
        .side(1, "walls", PatchKind::Wall)
        .side(2, "walls", PatchKind::Wall)
        .side(3, "atmosphere", PatchKind::Patch)
        .build()
        .unwrap();
    let bcs = [("walls", FreeSurfaceBc::Wall([0.0; 3])), ("atmosphere", FreeSurfaceBc::Atmosphere(0.0))];
    let mut s = TwoPhase::new(FvMesh::new(mesh), &bcs, Settings::default()).unwrap();
    s.set_water(|x| x[0] < 0.1 && x[1] < 0.12);
    FreeSurfaceRun::new(s, TimeStepControl::default())
}

#[test]
fn a_free_surface_run_without_numbers_stops() {
    for (value, says) in [(f64::NAN, "the velocity became infinite"), (1e12, "the speed reached")] {
        let mut run = tank();
        let dt = run.max_dt().unwrap();
        step_coupled(&mut run, &mut [], dt, 1, 0.0).unwrap();
        run.solver.u[0].cells[40] = value;
        let e = step_coupled(&mut run, &mut [], dt, 1, 0.0).expect_err("a cell of the last step had no number, and the largest speed left it out");
        assert!(e.message.contains(says) && e.message.contains("diverged"), "{value}: {e}");
        assert!(e.position.is_some(), "{value}: {e}");
    }
}

#[test]
fn a_two_fluid_run_that_runs_away_stops() {
    let mesh = BlockMesh::new_2d(4, 20, [0.0, 0.0], [0.04, 0.2], 0.01)
        .side(0, "walls", PatchKind::Wall)
        .side(1, "walls", PatchKind::Wall)
        .side(2, "walls", PatchKind::Wall)
        .side(3, "walls", PatchKind::Wall)
        .build()
        .unwrap();
    let setup: Setup = serde_json::from_value(json!({
        "physics": [{"name": "Water", "phases": {"type": "single", "material": "Water"}, "time": "transient", "turbulence": "laminar",
                     "gravity": [0.0, -9.80665, 0.0], "initial": {"type": "uniform", "velocity": [0.0, 0.0, 0.0]},
                     "eulerian": {"phases": [{"name": "Air", "material": {"type": "bubbles", "gas": "air"}, "diameter": 0.003, "initial": 0.02}]}}],
        "regions": [{"name": "Column", "physics": "Water",
                     "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": [{"name": "Walls", "surfaces": ["walls"], "type": "wall"}]}]
    }))
    .unwrap();
    let (mut run, _) = eulerian_run(&setup, "Column", mesh).unwrap();
    step_coupled(&mut run, &mut [], 1e-3, 1, 0.0).unwrap();
    run.solver.uc[0].cells[30] = 1e12;
    let e = step_coupled(&mut run, &mut [], 1e-3, 1, 0.0).unwrap_err();
    assert!(e.message.contains("the Eulerian solution diverged in cell"), "{e}");
}

/// Friction only takes from the total pressure that comes in, so a solved flow has no cell above it but for the mesh's error, and one
/// that a bad cell drives is told with the place.
#[test]
fn a_steady_flow_with_more_energy_than_comes_in_is_told() {
    let mut s = cylinder("laminar");
    for i in 0..150 {
        step_coupled(&mut s, &mut [], 1.0, 1, 0.0).unwrap();
        // nor while it settles
        assert!(i % 10 != 4 || s.warnings().is_empty() && s.energy_spot().is_none(), "iteration {i}: {:?}", s.warnings());
    }
    let e = most_energy(&s.flow).unwrap();
    println!("the most energy: {e:?}");
    assert!(e.times < 0.05 && e.past == 0, "{e:?}");
    assert!(s.warnings().is_empty(), "{:?}", s.warnings());

    // one cell at ten times the speed that comes in: a hundred times its energy
    s.flow.u[1].cells[1000] = 2.0;
    let e = most_energy(&s.flow).unwrap();
    assert!(e.cell == 1000 && e.past == 1 && e.times > LIMIT, "{e:?}");
    let w = s.warnings();
    assert!(w.len() == 1 && w[0].contains("more energy than what drives it") && w[0].contains("moves at 2."), "{w:?}");
    // the same for the run's answer, by numbers
    let spot = s.energy_spot().unwrap();
    assert_eq!((spot.at, spot.speed, spot.cells), (s.flow.m.mesh.cell_centres()[1000], e.speed, 1));

    s.flow.u[1].cells[1000] = 0.0;
    assert!(s.energy_spot().is_none());

    // where the rule does not hold nothing is said: a wall that drags a laminar flow along can add to it
    let walls = s.flow.m.mesh.patches().iter().position(|p| p.name == "walls").unwrap();
    let first = s.flow.m.mesh.patches()[walls].faces().start - s.flow.m.n_internal();
    s.flow.u[0].boundary[first] = 0.1;
    assert!(most_energy(&s.flow).is_none());
}

/// The channel's walls and its cylinder take energy from the water, so it leaves with less than it came in with. One whose pressure
/// rises on the way cannot be, though none of its cells stands out.
#[test]
fn a_steady_flow_that_leaves_with_more_energy_than_it_came_in_with_is_told() {
    let mut s = cylinder("laminar");
    for _ in 0..150 {
        step_coupled(&mut s, &mut [], 1.0, 1, 0.0).unwrap();
    }
    let gained = |s: &FvSolver| most_energy(&s.flow).unwrap().gained;
    let as_solved = gained(&s).unwrap();
    println!("what it leaves with: {as_solved}");
    assert!((-1.0..-0.1).contains(&as_solved) && s.energy_spot().is_none(), "{as_solved}");

    // the pressure where it leaves raised by more than friction took on the way (over ρ, m²/s²)
    let outlet = s.flow.m.mesh.patches().iter().find(|p| p.name == "outlet").unwrap().faces();
    for f in outlet {
        s.flow.p.boundary[f - s.flow.m.n_internal()] += 0.1;
    }
    let raised = gained(&s).unwrap();
    assert!(raised > GAIN, "{raised}");
    let spot = s.energy_spot().unwrap();
    assert!(spot.cells == 0 && spot.gained == Some(raised), "{spot:?}");
    let w = s.warnings();
    assert!(w.len() == 1 && w[0].starts_with("the flow leaves with more energy than it came in with, by "), "{w:?}");
}
