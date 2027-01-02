//! How a finite-volume run starts: from the inlets, from expressions of x, y and z, at an
//! initial pressure and turbulence, and a region's own start in place of its physics' (SET-24).

use fluidcraft_case::field::FieldSource;
use fluidcraft_case::setup::{Initial, Setup, SetupEdit, StartTurbulence};
use fluidcraft_fv::solver::FvSolver;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::{PatchKind, PolyMesh};
use serde_json::json;

/// A box with an inlet at −X blowing at 2 m/s along +X, an outlet at +X and slip sides; a
/// transient run (no potential-flow start, so the starting field is the one set), `turbulence`
/// its model.
fn setup(turbulence: &str) -> Setup {
    serde_json::from_value(json!({
        "materials": [{"name": "Test fluid", "density": 2.0, "viscosity": 0.01}],
        "physics": [{"name": "Flow", "phases": {"type": "single", "material": "Test fluid"}, "time": "transient",
                     "turbulence": turbulence, "gravity": null, "initial": {"type": "uniform", "velocity": [0.0, 0.0, 0.0]}}],
        "regions": [{"name": "Box", "physics": "Flow",
                     "domain": {"x_min": 1.0, "x_max": 1.0, "y_min": 1.0, "y_max": 1.0, "z_min": 1.0, "z_max": 1.0},
                     "boundaries": [
                        {"name": "Inlet", "surfaces": ["domain/x-"], "type": "inlet", "speed": 2.0, "direction": [1.0, 0.0, 0.0]},
                        {"name": "Outlet", "surfaces": ["domain/x+"], "type": "outlet", "pressure": 0.0},
                        {"name": "Sides", "surfaces": ["domain/y-", "domain/y+", "domain/z-", "domain/z+"], "type": "wall", "slip": true}]}]
    }))
    .unwrap()
}

fn mesh() -> PolyMesh {
    BlockMesh::new([6, 3, 4], [0.0, 0.0, 0.0], [3.0, 1.0, 2.0])
        .side(0, "domain/x-", PatchKind::Patch)
        .side(1, "domain/x+", PatchKind::Patch)
        .side(2, "domain/y-", PatchKind::Patch)
        .side(3, "domain/y+", PatchKind::Patch)
        .side(4, "domain/z-", PatchKind::Patch)
        .side(5, "domain/z+", PatchKind::Patch)
        .build()
        .unwrap()
}

fn start(s: &mut Setup, i: Initial) {
    s.apply(SetupEdit::SetInitial { physics: "Flow".into(), initial: Some(i), pressure: None, turbulence: None, turbulence_from_inlet: false }).unwrap();
}

#[test]
fn a_run_starts_from_the_inlets_or_from_expressions_of_the_position() {
    let mut s = setup("laminar");
    start(&mut s, Initial::FromInlets);
    let run = FvSolver::new(&s, "Box", mesh()).unwrap_or_else(|e| panic!("{e:?}"));
    assert!(run.flow.u[0].cells.iter().all(|u| *u == 2.0) && run.flow.u[1].cells.iter().all(|u| *u == 0.0), "the inlet's 2 m/s along +X");

    // each component an expression of x, y, z
    start(&mut s, Initial::Field { velocity: ["1 m/s * z / 1 m".into(), "0.5 m/s".into(), "-0.1 m/s * x / 1 m".into()] });
    let run = FvSolver::new(&s, "Box", mesh()).unwrap_or_else(|e| panic!("{e:?}"));
    let centres = run.flow.m.mesh.cell_centres().to_vec();
    for (c, x) in centres.iter().enumerate() {
        let u = [run.flow.u[0].cells[c], run.flow.u[1].cells[c], run.flow.u[2].cells[c]];
        assert!((u[0] - x[2]).abs() < 1e-12 && u[1] == 0.5 && (u[2] + 0.1 * x[0]).abs() < 1e-12, "{u:?} at {x:?}");
    }
    // without a value somewhere, the run says where
    s.physics.0[0].initial = Initial::Field { velocity: ["1 m/s * sqrt((1.3 m - x) / 1 m)".into(), "0".into(), "0".into()] };
    let e = FvSolver::new(&s, "Box", mesh()).map(|_| ()).unwrap_err();
    assert!(e.message.contains("the starting velocity has no value at (") && !e.message.contains("at (0.2500"), "{}", e.message);

    // a region's own start comes before its physics'
    start(&mut s, Initial::FromInlets);
    s.apply(SetupEdit::SetRegionInitial { region: "Box".into(), initial: Some(Initial::Uniform { velocity: [0.0, 3.0, 0.0] }) }).unwrap();
    let run = FvSolver::new(&s, "Box", mesh()).unwrap_or_else(|e| panic!("{e:?}"));
    assert!(run.flow.u[1].cells.iter().all(|u| *u == 3.0) && run.flow.u[0].cells.iter().all(|u| *u == 0.0));

    // calm water in one fluid, which the case check warns of: at rest
    s.apply(SetupEdit::SetRegionInitial { region: "Box".into(), initial: Some(Initial::CalmWater { level: 0.5 }) }).unwrap();
    let run = FvSolver::new(&s, "Box", mesh()).unwrap_or_else(|e| panic!("{e:?}"));
    assert!((0..3).all(|k| run.flow.u[k].cells.iter().all(|u| *u == 0.0)));
}

#[test]
fn a_steady_start_from_the_inlets_is_the_uniform_start_at_their_speed() {
    let mut s = setup("laminar");
    s.physics.0[0].time = fluidcraft_case::setup::Time::Steady;
    let field = |s: &Setup| FvSolver::new(s, "Box", mesh()).unwrap_or_else(|e| panic!("{e:?}")).flow.u[0].cells.clone();
    start(&mut s, Initial::FromInlets);
    let from_inlets = field(&s);
    start(&mut s, Initial::Uniform { velocity: [2.0, 0.0, 0.0] });
    assert_eq!(from_inlets, field(&s));
}

/// A pressure given at the outlet, and not to start at, is what the run starts at: it only sets the level, and moves nothing. A gas in
/// time starts at the reference pressure, as a vessel that something is let into does.
#[test]
fn a_run_starts_at_the_pressure_of_its_outlet() {
    let started = |time: &str, gas: bool| {
        let mut s = setup("laminar");
        let mut j = serde_json::to_value(&s).unwrap();
        j["physics"][0]["time"] = json!(time);
        j["regions"][0]["boundaries"][1]["pressure"] = json!(5000.0);
        if gas {
            j["materials"] = json!([]);
            j["physics"][0]["phases"]["material"] = json!("Air");
            j["physics"][0]["equation_of_state"] = json!({"type": "ideal_gas"});
            j["physics"][0]["energy"] = json!({"initial_temperature": 300.0});
        }
        s = serde_json::from_value(j).unwrap();
        s.resolve();
        let run = FvSolver::new(&s, "Box", mesh()).unwrap_or_else(|e| panic!("{e:?}"));
        run.cell_values(0, "Pressure").unwrap().to_vec()
    };
    for (time, gas, starts_at) in [("steady", false, 5000.0), ("transient", false, 5000.0), ("steady", true, 5000.0), ("transient", true, 0.0)] {
        let p = started(time, gas);
        assert!(p.iter().all(|p| (p - starts_at).abs() < 1e-9), "{time}, a gas: {gas}: starts at {} Pa", p[0]);
    }
}

#[test]
fn a_run_starts_at_its_initial_pressure_and_turbulence() {
    let mut s = setup("k_omega_sst");
    let set = |s: &mut Setup, pressure: Option<f64>, turbulence: Option<StartTurbulence>| {
        s.apply(SetupEdit::SetInitial { physics: "Flow".into(), initial: Some(Initial::Uniform { velocity: [4.0, 0.0, 0.0] }), pressure, turbulence, turbulence_from_inlet: false }).unwrap();
    };
    // by default: no pressure, and the inlet's turbulence (1 % of its 2 m/s)
    set(&mut s, None, None);
    let run = FvSolver::new(&s, "Box", mesh()).unwrap_or_else(|e| panic!("{e:?}"));
    assert!(run.flow.p.cells.iter().all(|p| *p == 0.0));
    let k = run.flow.turbulence.as_ref().unwrap().k().unwrap().to_vec();
    assert!(k.iter().all(|k| (k - 1.5 * (0.01_f64 * 2.0).powi(2)).abs() < 1e-12), "{:?}", &k[..3]);
    // 300 Pa (per unit density in the solver) and 10 % of the starting 4 m/s
    set(&mut s, Some(300.0), Some(StartTurbulence { intensity: 0.1, viscosity_ratio: 5.0 }));
    let run = FvSolver::new(&s, "Box", mesh()).unwrap_or_else(|e| panic!("{e:?}"));
    assert!(run.flow.p.cells.iter().all(|p| *p == 150.0), "{:?}", &run.flow.p.cells[..3]);
    let k = run.flow.turbulence.as_ref().unwrap().k().unwrap().to_vec();
    assert!(k.iter().all(|k| (k - 1.5 * (0.1_f64 * 4.0).powi(2)).abs() < 1e-12), "{:?}", &k[..3]);
}
