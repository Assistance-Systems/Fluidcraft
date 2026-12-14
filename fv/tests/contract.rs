//! The finite-volume solver through the shared `fluidcraft_case::Solver` contract: the same
//! physics as the direct API, reports in SI units, exact checkpoint restarts, plain-language
//! errors for what it cannot do yet.

use fluidcraft_case::checkpoint::{Reader, Writer};
use fluidcraft_case::setup::Setup;
use fluidcraft_case::solver::{step_coupled, ReportQuantity, ReportSpec, Solver};
use fluidcraft_fv::simple::{FlowBc, Settings, Simple};
use fluidcraft_fv::solver::FvSolver;
use fluidcraft_fv::FvMesh;
use serde_json::json;

fn mesh() -> fluidcraft_mesh::PolyMesh {
    let path = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/data/dfg_h010.msh");
    fluidcraft_mesh::gmsh::read(std::path::Path::new(path), 0.01).unwrap()
}

/// Cylinder in a channel with a uniform inflow of 0.2 m/s, water-like density 1000.
fn setup(time: &str, turbulence: &str) -> Setup {
    serde_json::from_value(json!({
        "materials": [{"name": "Test fluid", "density": 1000.0, "viscosity": 1.0}],
        "physics": [{"name": "Flow", "phases": {"type": "single", "material": "Test fluid"}, "time": time,
                     "turbulence": turbulence, "gravity": null, "initial": {"type": "uniform", "velocity": [0.2, 0.0, 0.0]}}],
        "regions": [{"name": "Channel", "physics": "Flow",
                     "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": [
                        {"name": "Inflow", "surfaces": ["inlet"], "type": "inlet", "speed": 0.2, "direction": [1.0, 0.0, 0.0]},
                        {"name": "Outflow", "surfaces": ["outlet"], "type": "outlet", "pressure": 0.0},
                        {"name": "Channel walls", "surfaces": ["walls"], "type": "wall"},
                        {"name": "cylinder", "surfaces": [], "type": "wall"}]}]
    }))
    .unwrap()
}

#[test]
fn steady_run_through_the_contract_matches_the_direct_solver() {
    let mut s = FvSolver::new(&setup("steady", "laminar"), "Channel", mesh()).unwrap();
    assert!(s.name().contains("steady"));
    for _ in 0..150 {
        step_coupled(&mut s, &mut [], 1.0, 1, 0.0).unwrap();
    }
    let bcs = [
        ("inlet", FlowBc::inlet(|_| [0.2, 0.0, 0.0])),
        ("outlet", FlowBc::Outlet(0.0)),
        ("walls", FlowBc::Wall([0.0; 3])),
        ("cylinder", FlowBc::Wall([0.0; 3])),
    ];
    let mut d = Simple::new(
        FvMesh::new(mesh()),
        &bcs,
        Settings {
            nu: 1e-3,
            // what FvSolver sets up for a steady run: momentum relaxed at 0.6, potential start
            alpha_u: 0.6,
            ..Default::default()
        },
    )
    .unwrap();
    d.set_velocity(|_| [0.2, 0.0, 0.0]);
    d.potential_start();
    for i in 0..150 {
        // as the contract solver does: the convection gradient limited while the flow settles
        d.limit_convection = i < fluidcraft_fv::solver::LIMITED_START;
        d.iterate();
    }
    let f = d.force(&["cylinder"])[0] * 1000.0;
    let reports = [
        ReportSpec {
            id: "Drag".into(),
            quantity: ReportQuantity::Force {
                body: Some("cylinder".into()),
                direction: [1.0, 0.0, 0.0],
            },
        },
        ReportSpec {
            id: "All walls".into(),
            quantity: ReportQuantity::Force {
                body: None,
                direction: [1.0, 0.0, 0.0],
            },
        },
        ReportSpec {
            id: "p front".into(),
            quantity: ReportQuantity::FieldAt {
                field: "Pressure".into(),
                point: [0.15, 0.2, 0.005],
                component: 0,
            },
        },
        ReportSpec {
            id: "Inlet speed".into(),
            quantity: ReportQuantity::SurfaceAverage {
                field: "Velocity".into(),
                surface: "inlet".into(),
                component: 0,
            },
        },
    ];
    let r = s.sample(&reports);
    println!("{r:?}, direct drag {f}");
    assert_eq!(r.len(), 4);
    assert!(
        (r[0].value - f).abs() < 1e-9 * f.abs(),
        "same physics: {} vs {f}",
        r[0].value
    );
    assert_eq!(r[0].unit, "N");
    assert!(r[1].value > r[0].value, "channel walls add drag");
    assert!(r[2].value > 0.0, "stagnation pressure in front of the cylinder");
    assert!((r[3].value - 0.2).abs() < 1e-12);
    assert_eq!(s.time(), 150.0);
    let fs = s.fields();
    assert_eq!(fs.cell_values(0, "Velocity").unwrap().len(), 3 * 2808);
    let (lo, hi) = fluidcraft_case::field::field_range(fs, 0, "Velocity").unwrap();
    assert!(lo >= 0.0 && hi > 0.2 && hi < 0.6, "{lo} {hi}");
}

#[test]
fn transient_checkpoint_restart_is_exact() {
    let make = || FvSolver::new(&setup("transient", "laminar"), "Channel", mesh()).unwrap();
    let mut a = make();
    for _ in 0..3 {
        let info = step_coupled(&mut a, &mut [], 0.05, 20, 0.0).unwrap();
        assert!(info.outer_iters > 1 && info.cfl_flow.unwrap() > 0.0);
    }
    let mut w = Writer::new();
    w.object("fv", &a);
    let bytes = w.finish();
    let ia = step_coupled(&mut a, &mut [], 0.05, 20, 0.0).unwrap();
    let mut b = make();
    Reader::new(bytes).unwrap().object("fv", &mut b).unwrap();
    assert!((b.time() - 0.15).abs() < 1e-12);
    let ib = step_coupled(&mut b, &mut [], 0.05, 20, 0.0).unwrap();
    assert_eq!(ia.outer_iters, ib.outer_iters);
    let diff = (0..2808)
        .map(|c| (a.flow.u[0].cells[c] - b.flow.u[0].cells[c]).abs())
        .fold(0.0, f64::max);
    assert!(diff < 1e-12, "restart continues exactly: {diff}");
}

#[test]
fn rans_checkpoint_restart_with_a_wall_law_is_exact() {
    // All y+ (the default wall treatment) takes the wall shear from the wall law. Its state (u_τ,
    // y+ and the wall viscosity of the momentum flux) is not in the checkpoint; the restart
    // rebuilds it from the velocity, so the next iteration is the same as without a restart.
    let max_diff = |p: &[f64], q: &[f64]| {
        assert!(p.iter().chain(q).all(|v| v.is_finite()));
        p.iter().zip(q).map(|(x, y)| (x - y).abs()).fold(0.0, f64::max)
    };
    for model in ["k_omega_sst", "spalart_allmaras", "realizable_k_epsilon", "k_omega"] {
        let make = || FvSolver::new(&setup("steady", model), "Channel", mesh()).unwrap();
        let mut a = make();
        for _ in 0..20 {
            step_coupled(&mut a, &mut [], 1.0, 1, 0.0).unwrap();
        }
        let mut w = Writer::new();
        w.object("fv", &a);
        let bytes = w.finish();
        let mut b = make();
        Reader::new(bytes).unwrap().object("fv", &mut b).unwrap();
        for x in [&mut a, &mut b] {
            step_coupled(x, &mut [], 1.0, 1, 0.0).unwrap();
        }
        let nut = |x: &FvSolver| x.flow.turbulence.as_ref().unwrap().nut().to_vec();
        assert_eq!(
            max_diff(&a.flow.u[0].cells, &b.flow.u[0].cells),
            0.0,
            "{model}: velocity after the restart"
        );
        assert_eq!(
            max_diff(&nut(&a), &nut(&b)),
            0.0,
            "{model}: eddy viscosity after the restart"
        );
    }
}

#[test]
fn unsupported_setups_give_plain_errors() {
    let e = FvSolver::new(&setup("steady", "les"), "Channel", mesh()).err().unwrap();
    assert!(e.message.contains("LES") && e.hint.is_some() && e.node.is_some(), "{e}");
    let sst = FvSolver::new(&setup("steady", "k_omega_sst"), "Channel", mesh()).unwrap();
    assert!(sst.name().contains("SST"));
    let mut st = setup("steady", "laminar");
    st.regions.0[0].boundaries.0.retain(|b| b.name != "Outflow");
    let e = FvSolver::new(&st, "Channel", mesh()).err().unwrap();
    assert!(e.message.contains("outlet"), "{e}");
    assert!(FvSolver::new(&setup("steady", "laminar"), "Nowhere", mesh()).is_err());
}

/// The cylinder channel with heat: the cylinder at 320 K, the inflow at 300 K, a passive tracer
/// coming in at 1, Pr = 1.
fn heated(time: &str) -> Setup {
    let mut s = setup(time, "laminar");
    let mut v = serde_json::to_value(&s).unwrap();
    v["materials"][0]["thermal"] = json!({"specific_heat": 1000.0, "conductivity": 1000.0, "expansion": 3e-3});
    s = serde_json::from_value(v).unwrap();
    use fluidcraft_case::setup::{Energy, PassiveScalar, SetupEdit, ThermalBc};
    s.apply(SetupEdit::SetEnergy { physics: "Flow".into(), energy: Some(Energy::at(300.0)) }).unwrap();
    s.apply(SetupEdit::SetBoundaryThermal { region: "Channel".into(), name: "cylinder".into(), thermal: Some(ThermalBc::Temperature { value: 320.0 }) })
        .unwrap();
    let mut tracer = PassiveScalar::gas("Tracer");
    tracer.diffusivity = 1e-3;
    s.apply(SetupEdit::AddScalar { physics: "Flow".into(), scalar: tracer }).unwrap();
    s.apply(SetupEdit::SetBoundaryScalar { region: "Channel".into(), name: "Inflow".into(), scalar: "Tracer".into(), value: Some(1.0), flux: false })
        .unwrap();
    assert!(s.issues().iter().all(|i| !i.rule.starts_with("energy")), "{:?}", s.issues());
    s
}

#[test]
fn heat_and_a_tracer_run_through_the_contract() {
    let mut s = FvSolver::new(&heated("steady"), "Channel", mesh()).unwrap();
    for _ in 0..400 {
        step_coupled(&mut s, &mut [], 1.0, 1, 0.0).unwrap();
    }
    let fs = s.fields();
    let (lo, hi) = fluidcraft_case::field::field_range(fs, 0, "Temperature").unwrap();
    assert!(lo >= 300.0 - 1e-6 && hi <= 320.0 + 1e-6 && hi > 305.0, "{lo} {hi}");
    let (lo, hi) = fluidcraft_case::field::field_range(fs, 0, "Tracer").unwrap();
    assert!(lo > 0.999 && hi <= 1.0, "the tracer fills the channel: {lo} {hi}");
    // heat balance: what the cylinder gives the fluid leaves through the outlet
    let q = fs.boundary_values(0, "Wall heat flux").unwrap();
    let m = &s.flow.m;
    let ni = m.n_internal();
    let sf = m.mesh.face_areas();
    let into = m.mesh.patch("cylinder").unwrap().faces().map(|f| q[f - ni] * fluidcraft_mesh::geom::norm(sf[f])).sum::<f64>();
    let t = s.flow.scalar_index("T").unwrap();
    // ρ c_p (outflow of T − inflow of T)
    let out = 1000.0 * 1000.0 * (s.flow.scalar_outflow(t, &["outlet"]) + s.flow.scalar_outflow(t, &["inlet"]));
    println!("heat from the cylinder {into:.4} W, carried out {out:.4} W");
    assert!(into > 0.0);
    assert!((out / into - 1.0).abs() < 0.01, "heat balance {into} {out}");
    let r = s.sample(&[ReportSpec {
        id: "T behind".into(),
        quantity: ReportQuantity::FieldAt { field: "Temperature".into(), point: [0.4, 0.2, 0.005], component: 0 },
    }]);
    assert_eq!(r[0].unit, "K");
    assert!(r[0].value > 300.0 && r[0].value < 320.0);
}

#[test]
fn transient_restart_with_heat_is_exact() {
    let make = || FvSolver::new(&heated("transient"), "Channel", mesh()).unwrap();
    let mut a = make();
    for _ in 0..3 {
        step_coupled(&mut a, &mut [], 0.05, 20, 0.0).unwrap();
    }
    let mut w = Writer::new();
    w.object("fv", &a);
    let bytes = w.finish();
    step_coupled(&mut a, &mut [], 0.05, 20, 0.0).unwrap();
    let mut b = make();
    Reader::new(bytes).unwrap().object("fv", &mut b).unwrap();
    step_coupled(&mut b, &mut [], 0.05, 20, 0.0).unwrap();
    for name in ["T", "Tracer"] {
        let (ta, tb) = (a.flow.scalar(name).unwrap(), b.flow.scalar(name).unwrap());
        let diff = ta.cells.iter().zip(&tb.cells).map(|(x, y)| (x - y).abs()).fold(0.0, f64::max);
        assert!(diff < 1e-10, "{name}: restart continues exactly: {diff}");
    }
}

#[test]
fn buoyancy_without_gravity_is_a_plain_error() {
    let mut s = heated("steady");
    let mut e = s.physics.by_name("Flow").unwrap().energy.clone().unwrap();
    e.buoyancy = true;
    s.apply(fluidcraft_case::setup::SetupEdit::SetEnergy { physics: "Flow".into(), energy: Some(e) }).unwrap();
    assert!(s.issues().iter().any(|i| i.rule == "energy.buoyancy_gravity"));
    let e = FvSolver::new(&s, "Channel", mesh()).err().unwrap();
    assert!(e.message.contains("gravity"), "{}", e.message);
}
