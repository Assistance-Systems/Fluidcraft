//! Inlets given by a flow rate, by their total pressure and by a profile file (SET-28, SET-29,
//! SET-39): the solver turns each into the velocity or pressure at the inlet faces.

use fluidcraft_case::setup::Setup;
use fluidcraft_fv::simple::{FlowBc, Settings, Simple};
use fluidcraft_fv::solver::FvSolver;
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::{BlockMesh, CellShape};
use fluidcraft_mesh::PatchKind;
use serde_json::{json, Value};

fn dfg() -> fluidcraft_mesh::PolyMesh {
    let path = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/data/dfg_h010.msh");
    fluidcraft_mesh::gmsh::read(std::path::Path::new(path), 0.01).unwrap()
}

/// The DFG channel with its inflow given as `inflow`.
fn setup(inflow: Value) -> Setup {
    let mut inflow = inflow;
    inflow["name"] = json!("Inflow");
    inflow["surfaces"] = json!(["inlet"]);
    serde_json::from_value(json!({
        "materials": [{"name": "Test fluid", "density": 1000.0, "viscosity": 1.0}],
        "physics": [{"name": "Flow", "phases": {"type": "single", "material": "Test fluid"}, "time": "steady",
                     "turbulence": "laminar", "gravity": null, "initial": {"type": "uniform", "velocity": [0.0, 0.0, 0.0]}}],
        "regions": [{"name": "Channel", "physics": "Flow",
                     "domain": {"x_min": 1.0, "x_max": 1.0, "y_min": 1.0, "y_max": 1.0, "z_min": 1.0, "z_max": 1.0},
                     "boundaries": [
                        inflow,
                        {"name": "Outflow", "surfaces": ["outlet"], "type": "outlet", "pressure": 0.0},
                        {"name": "Channel walls", "surfaces": ["walls"], "type": "wall"},
                        {"name": "cylinder", "surfaces": ["cylinder"], "type": "wall"}]}]
    }))
    .unwrap()
}

/// The volume flow in through the faces of the patch "inlet", m³/s.
fn inflow(s: &FvSolver) -> f64 {
    let m = &s.flow.m;
    let ni = m.n_internal();
    let sf = m.mesh.face_areas();
    m.mesh
        .patches()
        .iter()
        .find(|p| p.name == "inlet")
        .unwrap()
        .faces()
        .map(|f| -(0..3).map(|i| s.flow.u[i].boundary[f - ni] * sf[f][i]).sum::<f64>())
        .sum()
}

#[test]
fn a_mass_flow_inlet_carries_its_mass_flow() {
    // 1000 kg/m³: 0.6 kg/s is 6e-4 m³/s
    let s = FvSolver::new(&setup(json!({"type": "mass_flow_inlet", "mass_flow_rate": 0.6})), "Channel", dfg()).unwrap();
    let q = inflow(&s);
    assert!((q - 6e-4).abs() < 1e-9, "{q}");
    // normal to the boundary: along +X, the same speed on every face
    let ni = s.flow.m.n_internal();
    let inlet = s.flow.m.mesh.patches().iter().find(|p| p.name == "inlet").unwrap();
    let speeds: Vec<f64> = inlet.faces().map(|f| s.flow.u[0].boundary[f - ni]).collect();
    assert!(speeds.iter().all(|u| (u - speeds[0]).abs() < 1e-12 && *u > 0.0), "{speeds:?}");
}

#[test]
fn a_volume_flow_inlet_along_a_direction_carries_its_flow() {
    // along +X it sees the whole area; along a slanted direction the same flow needs more speed
    let straight = FvSolver::new(&setup(json!({"type": "volume_flow_inlet", "volume_flow_rate": 0.001, "direction": [1.0, 0.0, 0.0]})), "Channel", dfg()).unwrap();
    let slanted = FvSolver::new(&setup(json!({"type": "volume_flow_inlet", "volume_flow_rate": 0.001, "direction": [1.0, 1.0, 0.0]})), "Channel", dfg()).unwrap();
    for s in [&straight, &slanted] {
        assert!((inflow(s) - 1e-3).abs() < 1e-9, "{}", inflow(s));
    }
    let ni = straight.flow.m.n_internal();
    let f = straight.flow.m.mesh.patches().iter().find(|p| p.name == "inlet").unwrap().faces().next().unwrap();
    let speed = |s: &FvSolver| (0..3).map(|i| s.flow.u[i].boundary[f - ni].powi(2)).sum::<f64>().sqrt();
    assert!((speed(&slanted) / speed(&straight) - 2f64.sqrt()).abs() < 1e-9);
}

/// The turbulence given to an inlet with a flow rate or a total pressure is what comes in there: k from
/// its intensity and ω from its length scale or its viscosity ratio, at the speed the solver finds for it.
#[test]
fn an_inlet_without_a_speed_of_its_own_brings_in_the_turbulence_given_to_it() {
    // 1 Pa·s over 1000 kg/m³
    let nu = 1e-3;
    for (inflow, speed) in [
        (json!({"type": "mass_flow_inlet", "mass_flow_rate": 0.6}), None),
        (json!({"type": "volume_flow_inlet", "volume_flow_rate": 0.001}), None),
        // the speed of its Bernoulli equation, √(2 · 50 Pa / 1000 kg/m³), until the flow has found its own
        (json!({"type": "total_pressure_inlet", "total_pressure": 50.0}), Some(0.1f64.sqrt())),
    ] {
        let mut given = setup(inflow.clone());
        given.physics.0[0].turbulence = fluidcraft_case::setup::Turbulence::KOmegaSst;
        given.refresh_auto();
        // what comes in over the inlet: its speed, k and ω
        let at_inlet = |c: &Setup| {
            let s = FvSolver::new(c, "Channel", dfg()).unwrap_or_else(|e| panic!("{inflow}: {}", e.message));
            let ni = s.flow.m.n_internal();
            let f = s.flow.m.mesh.patches().iter().find(|p| p.name == "inlet").unwrap().faces().next().unwrap() - ni;
            let fields = s.flow.turbulence.as_ref().unwrap().model.fields();
            let of = |name: &str| fields.iter().find(|v| v.name == name).unwrap().boundary[f];
            (speed.unwrap_or(s.flow.u[0].boundary[f]), of("k"), of("omega"))
        };
        let near = |a: f64, b: f64| assert!((a / b - 1.0).abs() < 1e-9, "{inflow}: {a} against {b}");
        // nothing given: 1 % and ν_t/ν = 10
        let (u, k, w) = at_inlet(&given);
        near(k, 1.5 * (0.01 * u).powi(2));
        near(w, k / (10.0 * nu));
        // 5 % and a length scale of 2 cm
        let t = given.regions.0[0].boundaries.0[0].turbulence.as_mut().expect("it has a turbulence of its own");
        t.intensity.set(0.05);
        t.length_scale.set(0.02);
        given.refresh_auto();
        let (u, k, w) = at_inlet(&given);
        near(k, 1.5 * (0.05 * u).powi(2));
        near(w, k.sqrt() / (0.09f64.powf(0.25) * 0.02));
    }
}

#[test]
fn a_flow_inlet_pointing_out_of_the_domain_is_refused() {
    let e = FvSolver::new(&setup(json!({"type": "mass_flow_inlet", "mass_flow_rate": 0.6, "direction": [-1.0, 0.0, 0.0]})), "Channel", dfg()).err().expect("refused");
    assert!(e.message.contains("does not point into the domain"), "{}", e.message);
}

#[test]
fn a_total_pressure_inlet_is_built_with_the_total_pressure_as_its_face_pressure() {
    let s = FvSolver::new(&setup(json!({"type": "total_pressure_inlet", "total_pressure": 50.0})), "Channel", dfg()).unwrap();
    let ni = s.flow.m.n_internal();
    for f in s.flow.m.mesh.patches().iter().find(|p| p.name == "inlet").unwrap().faces() {
        assert!((s.flow.p.boundary[f - ni] - 0.05).abs() < 1e-12, "50 Pa over 1000 kg/m³");
    }
}

/// A slip channel 2 m long, 40 × 2 cells, driven by total pressure `p0` (m²/s²) at its X− end
/// against 0 at its X+ end.
fn driven(p0: f64, nu: f64) -> Simple {
    let mesh = BlockMesh::new_2d(40, 2, [0.0, 0.0], [2.0, 0.1], 0.1)
        .shape(CellShape::Hex)
        .side(0, "inlet", PatchKind::Patch)
        .side(1, "outlet", PatchKind::Patch)
        .side(2, "bottom", PatchKind::Symmetry)
        .side(3, "top", PatchKind::Symmetry)
        .build()
        .unwrap();
    let bcs = [("inlet", FlowBc::TotalPressure(p0)), ("outlet", FlowBc::Outlet(0.0))];
    let mut s = Simple::new(FvMesh::new(mesh), &bcs, Settings { nu, ..Default::default() }).unwrap();
    // from the speed the pressure drives, as a case starts from its inlet's
    s.set_velocity(|_| [(2.0 * p0).sqrt(), 0.0, 0.0]);
    s
}

#[test]
fn a_channel_driven_by_total_pressure_flows_at_bernoulli_speed() {
    // frictionless (slip) and uniform: p0 = u²/2 at the inlet, so u = sqrt(2 p0) = 1 for p0 = 0.5
    let mut s = driven(0.5, 1e-3);
    for _ in 0..600 {
        s.iterate();
    }
    let ni = s.m.n_internal();
    let inlet = s.m.mesh.patches().iter().find(|p| p.name == "inlet").unwrap();
    // the face velocity and the pressure there follow Bernoulli: p + u²/2 = p0
    for f in inlet.faces() {
        let u = s.u[0].boundary[f - ni];
        let p = s.p.boundary[f - ni];
        assert!((u - 1.0).abs() < 0.05, "u = {u}");
        assert!((p + 0.5 * u * u - 0.5).abs() < 0.02, "p0 = {}", p + 0.5 * u * u);
    }
    // and the flow through the channel is the same everywhere (continuity)
    let u_mid = s.u[0].cells[s.m.n_cells() / 2];
    assert!((u_mid - 1.0).abs() < 0.05, "mid-channel u = {u_mid}");
}

/// What leaves through an opening at a total pressure takes its own heat or gas along: the sides of a box in still air go both ways, and the
/// value given to them is that of what comes in. Held on their faces it let the fluid out as if that carried nothing, and the
/// warmth of a part or the gas of a leak piled up in the last cells.
#[test]
fn what_leaves_through_a_total_pressure_opening_takes_its_own_along() {
    use fluidcraft_fv::scalar::{ScalarBc, ScalarKind, ScalarSpec};
    let channel = |left: FlowBc, from_the_left: ScalarBc, u: f64| {
        let mesh = BlockMesh::new_2d(40, 2, [0.0, 0.0], [2.0, 0.1], 0.1)
            .shape(CellShape::Hex)
            .side(0, "left", PatchKind::Patch)
            .side(1, "right", PatchKind::Patch)
            .side(2, "bottom", PatchKind::Symmetry)
            .side(3, "top", PatchKind::Symmetry)
            .build()
            .unwrap();
        let mut s = Simple::new(FvMesh::new(mesh), &[("left", left), ("right", FlowBc::TotalPressure(0.0))], Settings { nu: 1e-3, ..Default::default() }).unwrap();
        s.set_velocity(|_| [u, 0.0, 0.0]);
        let gas = ScalarSpec {
            name: "gas".into(),
            kind: ScalarKind::Passive,
            diffusivity: 1e-3,
            turbulent_number: 0.9,
            initial: 0.5,
            bcs: vec![("left".into(), from_the_left), ("right".into(), ScalarBc::Value(0.2))],
            source: None,
            bounds: None,
        };
        let i = s.add_scalar(gas).unwrap();
        for _ in 0..300 {
            s.iterate();
        }
        (s, i)
    };
    // 1 m/s with a share of 1 comes in on the left and leaves through the opening on the right, outside which the share is 0.2
    let (s, i) = channel(FlowBc::Inlet(std::sync::Arc::new(|_| [1.0, 0.0, 0.0])), ScalarBc::Value(1.0), 1.0);
    for (c, v) in s.scalars[i].field.cells.iter().enumerate() {
        assert!((v - 1.0).abs() < 1e-3, "{v} in cell {c}");
    }
    let (came, left) = (-s.scalar_outflow(i, &["left"]), s.scalar_outflow(i, &["right"]));
    assert!((came - 0.01).abs() < 1e-5 && (left - came).abs() < 1e-3 * came, "{came} m³/s of it came in and {left} left");
    // and the other way round: what the opening lets in has the share outside
    let (s, i) = channel(FlowBc::Outlet(-0.5), ScalarBc::ZeroGradient, -1.0);
    let middle = s.u[0].cells[s.m.n_cells() / 2];
    assert!((middle + 1.0).abs() < 0.05, "{middle} m/s");
    for (c, v) in s.scalars[i].field.cells.iter().enumerate() {
        assert!((v - 0.2).abs() < 1e-3, "{v} in cell {c}");
    }
}

#[test]
fn a_profile_file_gives_the_inlet_its_velocity() {
    let dir = std::env::temp_dir().join(format!("fc_profile_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let file = dir.join("inlet.csv");
    // the inlet's faces lie on x = 0, y in 0..0.41: u grows linearly with y, from 0.1 to 0.5 m/s
    std::fs::write(&file, "x,y,z,u,v,w\n0,0.0,0,0.1,0,0\n0,0.41,0,0.5,0,0\n").unwrap();
    let inlet = json!({"type": "inlet", "speed": 9.0, "direction": [1.0, 0.0, 0.0], "profile": {"file": file, "method": "inverse_distance"}});
    let s = FvSolver::new(&setup(inlet), "Channel", dfg()).unwrap();
    let m = &s.flow.m;
    let ni = m.n_internal();
    let centres = m.mesh.face_centres();
    for f in m.mesh.patches().iter().find(|p| p.name == "inlet").unwrap().faces() {
        let (u, y) = (s.flow.u[0].boundary[f - ni], centres[f][1]);
        assert!(u > 0.1 - 1e-9 && u < 0.5 + 1e-9, "u = {u} at y = {y}: between the two points, not the inlet's 9 m/s");
    }
    // the near end takes the near point's value
    let low = m.mesh.patches().iter().find(|p| p.name == "inlet").unwrap().faces().min_by(|a, b| centres[*a][1].total_cmp(&centres[*b][1])).unwrap();
    assert!((s.flow.u[0].boundary[low - ni] - 0.1).abs() < 0.02);
    // a file that is not there is an error that names it
    std::fs::remove_file(&file).unwrap();
    let inlet = json!({"type": "inlet", "speed": 9.0, "direction": [1.0, 0.0, 0.0], "profile": {"file": file}});
    let e = FvSolver::new(&setup(inlet), "Channel", dfg()).err().expect("a missing file is refused");
    assert!(e.message.contains("inlet.csv") && e.message.contains("cannot read"), "{}", e.message);
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn a_total_pressure_case_started_from_rest_settles_to_a_flow_below_the_bernoulli_speed() {
    // 0.05 m²/s² over the outlet's 0: at most sqrt(2 · 0.05) = 0.316 m/s, less what the cylinder
    // and the walls take
    let mut s = FvSolver::new(&setup(json!({"type": "total_pressure_inlet", "total_pressure": 50.0})), "Channel", dfg()).unwrap();
    for _ in 0..400 {
        s.flow.iterate();
    }
    let ni = s.flow.m.n_internal();
    let inlet = s.flow.m.mesh.patches().iter().find(|p| p.name == "inlet").unwrap();
    for f in inlet.faces() {
        let (u, p) = (s.flow.u[0].boundary[f - ni], s.flow.p.boundary[f - ni]);
        assert!(u.is_finite() && u > 0.0 && u <= 0.32, "u = {u}");
        // total pressure is kept at the face: p + u²/2 = p0
        assert!((p + 0.5 * u * u - 0.05).abs() < 1e-3, "p0 = {}", p + 0.5 * u * u);
    }
    let q = inflow(&s);
    assert!(q > 0.0 && q.is_finite(), "{q}");
}

/// The density-based solver maps a total-pressure inlet to a stagnation inlet: a 2D duct from
/// 1.2 bar total pressure to a 1 bar outlet fills with flow towards +X, subsonic and in
/// Bernoulli's range (Mach about 0.5 for the pressure ratio, less the start-up).
#[test]
fn the_density_based_solver_takes_a_total_pressure_inlet() {
    use fluidcraft_case::setup::templates::wind_tunnel;
    use fluidcraft_case::solver::Solver;
    use fluidcraft_case::setup::{material, BoundaryKind, EquationOfState, SetupEdit, Time, Turbulence};
    use fluidcraft_fv::compressible::solver::GasSolver;
    use fluidcraft_fv::compressible::FluxScheme;
    let mut setup = wind_tunnel("part.stl".into(), 1.0, 10.0, material("Air").unwrap());
    setup
        .apply(SetupEdit::SetPhysics {
            name: "Fluid".into(),
            time: Some(Time::Steady),
            turbulence: Some(Turbulence::Inviscid),
            wall_treatment: None,
            gravity: None,
            gravity_off: false,
            phases: None,
            initial: None,
            equation_of_state: Some(EquationOfState::IdealGas { molar_mass: EquationOfState::AIR_MOLAR_MASS, reference_pressure: 1e5 }),
            reference_pressure: None,
        })
        .unwrap();
    {
        let kinds = &mut setup.regions.0[0].boundaries.0;
        kinds[0].kind = BoundaryKind::TotalPressureInlet { total_pressure: 0.2e5, direction: None, temperature: Some(300.0) };
        let outlet = kinds.iter().position(|b| b.name == "Outlet").unwrap();
        kinds[outlet].kind = BoundaryKind::Outlet { pressure: 0.0 };
    }
    let mesh = BlockMesh::new_2d(30, 4, [0.0, 0.0], [3.0, 0.4], 0.1)
        .side(0, "domain/x-", PatchKind::Patch)
        .side(1, "domain/x+", PatchKind::Patch)
        .side(2, "domain/y-", PatchKind::Symmetry)
        .side(3, "domain/y+", PatchKind::Symmetry)
        .build()
        .unwrap();
    let mut s = GasSolver::from_setup(&setup, "Tunnel", mesh, FluxScheme::Hlle).unwrap();
    s.first_order = 200;
    for _ in 0..300 {
        s.begin_step(1.0).unwrap();
        s.outer_iter(&[]).unwrap();
        s.end_step().unwrap();
    }
    let mach = s.fields().cell_values(0, "Mach number").unwrap();
    let mid = mach[mach.len() / 2];
    assert!(mid > 0.3 && mid < 0.7, "Mach {mid} in the middle of the duct");
}

/// What comes in is as warm as its inlet says. The density-based solver took it as warm as the gas the run starts from, and the pressure-based one
/// did the same at a total-pressure inlet.
#[test]
fn what_comes_in_is_as_warm_as_the_inlet_says() {
    use fluidcraft_case::setup::templates::wind_tunnel;
    use fluidcraft_case::setup::{material, BoundaryKind, EquationOfState, SetupEdit};
    use fluidcraft_case::solver::Solver;
    use fluidcraft_case::thermal::{Energy, ThermalBc};
    use fluidcraft_fv::compressible::solver::GasSolver;
    use fluidcraft_fv::compressible::FluxScheme;
    // air of 400 K into air of 300 K, at 700 m/s: Mach 1.75 where sound goes at 401 m/s, and 2.02 where it goes at 347
    let mut setup = wind_tunnel("part.stl".into(), 1.0, 700.0, material("Air").unwrap());
    let gas = json!({"command": "physics.set", "name": "Fluid", "time": "steady", "turbulence": "inviscid",
                     "equation_of_state": {"type": "ideal_gas", "molar_mass": EquationOfState::AIR_MOLAR_MASS, "reference_pressure": 1e5}});
    setup.apply(serde_json::from_value::<SetupEdit>(gas).unwrap()).unwrap();
    setup.apply(SetupEdit::SetEnergy { physics: "Fluid".into(), energy: Some(Energy::at(300.0)) }).unwrap();
    let inlet = setup.regions.0[0].boundaries.0.iter_mut().find(|b| matches!(b.kind, BoundaryKind::Inlet { .. })).unwrap();
    inlet.thermal = Some(ThermalBc::Temperature { value: 400.0 });
    let mesh = BlockMesh::new_2d(30, 4, [0.0, 0.0], [3.0, 0.4], 0.1)
        .side(0, "domain/x-", PatchKind::Patch)
        .side(1, "domain/x+", PatchKind::Patch)
        .side(2, "domain/y-", PatchKind::Symmetry)
        .side(3, "domain/y+", PatchKind::Symmetry)
        .build()
        .unwrap();
    let mut s = GasSolver::from_setup(&setup, "Tunnel", mesh, FluxScheme::Hllc).unwrap();
    for _ in 0..200 {
        s.begin_step(1.0).unwrap();
        s.outer_iter(&[]).unwrap();
        s.end_step().unwrap();
    }
    let middle = |name: &str| s.fields().cell_values(0, name).map(|v| v[v.len() / 2]).unwrap_or_else(|| panic!("no {name}"));
    let (t, mach) = (middle("Temperature"), middle("Mach number"));
    assert!((t - 400.0).abs() < 0.5 && (mach - 1.746).abs() < 0.005, "{t} K at Mach {mach}");
    // and the case's own free stream, which the coefficients are taken with, is that of the inlet
    let free = setup.free_stream(setup.regions.get(0).unwrap()).unwrap();
    assert!((free.temperature - 400.0).abs() < 1e-9 && (free.mach - 1.746).abs() < 0.001, "{} K at Mach {}", free.temperature, free.mach);

    // water of 330 K pushed by a total pressure into water of 300 K
    let mut setup = setup_with_heat(json!({"type": "total_pressure_inlet", "total_pressure": 50.0, "temperature": 330.0}));
    let inlet_of = |setup: &Setup| {
        let mut s = FvSolver::new(setup, "Channel", dfg()).unwrap();
        for _ in 0..20 {
            s.flow.iterate();
        }
        let ni = s.flow.m.n_internal();
        let t = s.flow.scalar("T").unwrap();
        let faces = s.flow.m.mesh.patches().iter().find(|p| p.name == "inlet").unwrap().faces();
        faces.map(|f| t.boundary[f - ni]).fold([f64::INFINITY, f64::NEG_INFINITY], |[a, b], x| [a.min(x), b.max(x)])
    };
    assert_eq!(inlet_of(&setup), [330.0; 2]);
    // without a temperature of its own it brings what the run starts from
    if let BoundaryKind::TotalPressureInlet { temperature, .. } = &mut setup.regions.0[0].boundaries.0[0].kind {
        *temperature = None;
    }
    assert_eq!(inlet_of(&setup), [300.0; 2]);
}

/// [`setup`] with a fluid that carries heat, 300 K at the start.
fn setup_with_heat(inflow: Value) -> Setup {
    let mut s = setup(inflow);
    let m = s.materials.get_mut(0).unwrap();
    m.thermal = Some(fluidcraft_case::thermal::ThermalProperties { specific_heat: 4000.0, conductivity: 0.6, expansion: 2e-4 });
    s.physics.get_mut(0).unwrap().energy = Some(fluidcraft_case::thermal::Energy::at(300.0));
    s
}
