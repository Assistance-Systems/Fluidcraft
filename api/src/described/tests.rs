// SPDX-License-Identifier: AGPL-3.0-or-later
//! What the report and the summary say that a case simulates, in both languages.

use super::*;
use crate::{execute, Session};
use fluidcraft_case::given::TimeTable;
use fluidcraft_case::profile::InletProfile;
use fluidcraft_case::setup::InletTurbulence;
use fluidcraft_case::wind::WindProfile;

/// What the row of the inlet says, in both languages, in the default wind tunnel after `change`.
fn inlet(change: impl FnOnce(&mut Case)) -> [String; 2] {
    let mut c = Case::default();
    c.solver.method = SolverMethod::FvRans { time: Default::default(), turbulence: Default::default() };
    c.setup.physics.get_mut(0).unwrap().turbulence = Turbulence::Laminar;
    change(&mut c);
    [false, true].map(|nb| groups(&c, nb).iter().flat_map(|g| &g.rows).find(|r| r.name == "Inlet").unwrap().value.clone())
}

fn at_inlet(c: &mut Case) -> &mut Boundary {
    let of = &mut c.setup.regions.get_mut(0).unwrap().boundaries;
    let i = of.find("Inlet").unwrap();
    of.get_mut(i).unwrap()
}

#[test]
fn an_inlet_says_what_comes_in_there() {
    let kind = |speed| BoundaryKind::inlet(speed, [1.0, 0.0, 0.0]);
    let plain = |c: &mut Case| at_inlet(c).kind = kind(5.0);
    assert_eq!(inlet(plain), ["inlet, 5 m/s along +X; on −X", "innløp, 5 m/s langs +X; på −X"]);

    // what comes in is as warm as the flow at the start where nothing else is said
    let warm = |own: Option<f64>| {
        inlet(move |c| {
            c.setup.physics.get_mut(0).unwrap().energy = Some(Energy::at(293.15));
            at_inlet(c).kind = kind(5.0);
            at_inlet(c).thermal = own.map(|value| ThermalBc::Temperature { value });
        })
    };
    assert_eq!(warm(None), ["inlet, 5 m/s along +X; 293.15 K; on −X", "innløp, 5 m/s langs +X; 293.15 K; på −X"]);
    assert_eq!(warm(Some(310.0))[0], "inlet, 5 m/s along +X; 310 K; on −X");

    // a wind, and a table that takes the place of the speed
    let wind = |c: &mut Case| {
        at_inlet(c).kind = kind(12.0);
        at_inlet(c).wind = Some(WindProfile { roughness_length: 0.03, ..Default::default() });
    };
    assert_eq!(
        inlet(wind),
        [
            "inlet, a wind along +X: 12 m/s at a height of 10 m over ground with a roughness length of 30 mm; on −X",
            "innløp, vind langs +X: 12 m/s i 10 m høyde over bakke med ruhetslengde 30 mm; på −X"
        ]
    );
    let measured = |c: &mut Case| at_inlet(c).profile = Some(InletProfile { file: "in/measured.csv".into(), table: None, method: Default::default() });
    assert_eq!(inlet(measured)[0], "inlet, with the velocities of the table measured.csv; on −X");
    let ramp = |c: &mut Case| at_inlet(c).tables.speed = Some(TimeTable::new("Ramp", "t", "U"));
    assert_eq!(inlet(ramp)[0], "inlet, with a speed that follows the table Ramp, along +X; on −X");
    // a flow that is given for the speed to follow, which the lattice solver leaves out
    let flow = |c: &mut Case| {
        at_inlet(c).kind = kind(5.0);
        at_inlet(c).mass_flow = Some(0.5);
    };
    assert_eq!(inlet(flow), ["inlet, 0.5 kg/s along +X; on −X", "innløp, 0.5 kg/s langs +X; på −X"]);
    let on_lattice = |c: &mut Case| {
        flow(c);
        c.solver.method = Case::default().solver.method;
    };
    assert_eq!(inlet(on_lattice)[0], "inlet, 5 m/s along +X; on −X");

    // a pressure drives what comes in, or it comes from rest
    let pressed = |total_pressure| inlet(move |c| at_inlet(c).kind = BoundaryKind::TotalPressureInlet { total_pressure, direction: None, temperature: None });
    assert_eq!(pressed(250.0)[0], "inlet, total pressure 250 Pa normal to the boundary; on −X");
    assert_eq!(pressed(0.0), ["open to fluid at rest (total pressure 0 Pa); on −X", "åpen mot fluid i ro (totaltrykk 0 Pa); på −X"]);

    // the turbulence of what comes in is told where the model has one
    let stirred = |c: &mut Case| {
        c.setup.physics.get_mut(0).unwrap().turbulence = Turbulence::KOmegaSst;
        at_inlet(c).kind = kind(5.0);
        at_inlet(c).turbulence = Some(InletTurbulence::auto(5.0, 1.46e-5));
    };
    assert_eq!(inlet(stirred)[0], "inlet, 5 m/s along +X; turbulence 1 %, ν_t/ν = 10; on −X");
}

/// The default wind tunnel, with the pressure-based solver in time and laminar flow, after `edits`.
fn after(edits: &[(&str, Value)]) -> Case {
    let mut s = Session::default();
    let solver = ("solver.set", json!({"method": {"method": "fv_rans", "time": "transient", "turbulence": "laminar"}}));
    for (id, params) in std::iter::once(&solver).chain(edits) {
        execute(&mut s, id, params.clone()).unwrap_or_else(|e| panic!("{id} {params}: {}", e.message));
    }
    s.case.clone()
}

/// The case after `edits` has the row `en` in English and `nb` in Norwegian, each "<name>: <what it is>".
fn says(edits: &[(&str, Value)], en: &str, nb: &str) {
    let case = after(edits);
    for (norwegian, row) in [(false, en), (true, nb)] {
        let rows: Vec<String> = groups(&case, norwegian).into_iter().flat_map(|g| g.rows).map(|r| format!("{}: {}", r.name, r.value)).collect();
        assert!(rows.iter().any(|r| r == row), "no {row:?} in {rows:#?}");
    }
}

/// `params` of a command on the physics of the tunnel.
fn of_fluid(command: &'static str, name: &str, params: Value) -> (&'static str, Value) {
    (command, json!({"physics": "Fluid", name: params}))
}

#[test]
fn walls_that_move_or_are_rough_are_told_in_both_languages() {
    let sides = |command: &'static str, name: &str, params: Value| (command, json!({"region": "Tunnel", "name": "Tunnel sides", name: params}));
    let told = |edit: (&'static str, Value), en: &str, nb: &str| {
        let wall = sides("boundary.type", "type", json!("wall"));
        says(&[wall, edit], &format!("Tunnel sides: wall; {en}; on −Y, +Y, −Z, +Z"), &format!("Tunnel sides: vegg; {nb}; på −Y, +Y, −Z, +Z"));
    };
    told(sides("boundary.motion", "motion", json!({"type": "slides", "velocity": [5.0, 0.0, 0.0]})), "slides at 5 m/s along +X", "glir med 5 m/s langs +X");
    let about_z = json!({"type": "rotating", "rpm": 100.0, "axis": [0.0, 0.0, 1.0], "origin": [1.0, 0.0, 0.0]});
    told(sides("boundary.motion", "motion", about_z), "turns at 100 rpm about +Z through (1, 0, 0) m", "går rundt med 100 rpm om +Z gjennom (1, 0, 0) m");
    told(sides("boundary.roughness", "roughness", json!({"type": "sand_grain", "height": 0.02})), "rough: sand grain k_s = 20 mm", "ru: sandkorn k_s = 20 mm");
}

#[test]
fn models_that_few_cases_have_are_told_in_both_languages() {
    let block = json!({"type": "box", "min": [0.0, 0.0, 0.0], "max": [1.0, 2.0, 3.0]});
    let heat = of_fluid("energy.set", "energy", json!({"initial_temperature": 293.15}));
    let zone = |model: Value| ("zone.add", json!({"region": "Tunnel", "zone": {"name": "Zone", "shape": block, "model": model}}));

    says(
        &[of_fluid("fire.set", "fire", json!({"name": "Bin", "hrr": {"type": "constant", "hrr": 5e4}, "shape": block}))],
        "Fire: Bin: 50 kW steady, Design fire (C/VM2), in the box from (0, 0, 0) m to (1, 2, 3) m; 35 % of the heat leaves as radiation",
        "Brann: Bin: 50 kW hele tiden, Design fire (C/VM2), i boksen fra (0, 0, 0) m til (1, 2, 3) m; 35 % av varmen går bort som stråling",
    );
    let methane = of_fluid("species.set", "species", json!({"components": [{"gas": "Methane", "initial": 0.1}]}));
    let leak = of_fluid("release.set", "release", json!({"name": "Leak", "gas": "Methane", "mass_flow": 2.0, "shape": block}));
    says(&[methane, leak], "Release: Leak: 2 kg/s Methane, in the box from (0, 0, 0) m to (1, 2, 3) m", "Utslipp: Leak: 2 kg/s Methane, i boksen fra (0, 0, 0) m til (1, 2, 3) m");
    says(
        &[heat.clone(), of_fluid("radiation.set", "radiation", json!({"model": "p1", "absorption": 0.5}))],
        "Thermal radiation: P-1; the fluid takes up 0.5 1/m",
        "Varmestråling: P-1; fluiden tar opp 0.5 1/m",
    );
    says(
        &[zone(json!({"type": "porous", "viscous": [1e6, 1e6, 1e6], "inertial": [50.0, 50.0, 50.0]}))],
        "Zone: Porous medium; resistance 1e6 1/m² and 50 1/m; in the box from (0, 0, 0) m to (1, 2, 3) m",
        "Zone: Porous medium; motstand 1e6 1/m² og 50 1/m; i boksen fra (0, 0, 0) m til (1, 2, 3) m",
    );
    // how the fluid takes up heat and leads it
    says(&[heat], "Conductivity and specific heat of Air: 0.0253 W/(m·K), 1005 J/(kg·K)", "Varmeledning og varmekapasitet i Air: 0.0253 W/(m·K), 1005 J/(kg·K)");
    says(
        &[of_fluid("mixture.set", "mixture", json!({"diameter": 1e-4, "dispersed": {"type": "particles", "name": "sand", "density": 2650.0}, "initial": 0.05}))],
        "Spread out in the fluid: sand of 0.1 mm (2650 kg/m³); 5 % of the volume at the start; falls or rises through it by Schiller–Naumann (spheres) (mixture model)",
        "Spredt i fluiden: sand på 0.1 mm (2650 kg/m³); 5 % av volumet ved start; synker eller stiger gjennom den etter Schiller–Naumann (spheres) (blandingsmodell)",
    );
}

/// A run in time that resolves eddies gathers the mean of the flow by itself, another one when it is asked to.
#[test]
fn what_a_run_gathers_over_time_is_told() {
    says(
        &[("physics.set", json!({"name": "Fluid", "turbulence": "les"}))],
        "Time statistics: mean and fluctuations of the flow once it has passed through the domain twice",
        "Statistikk over tid: middel og svingninger av strømmen når den har gått to ganger gjennom domenet",
    );
    let means = ("scale_resolving.set", json!({"physics": "Fluid", "statistics": "on", "statistics_start": 2.0}));
    says(std::slice::from_ref(&means), "Time statistics: mean and fluctuations of the flow from 2 s", "Statistikk over tid: middel og svingninger av strømmen fra 2 s");
    let steady = ("solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "laminar"}}));
    for without in [after(&[]), after(&[means, steady])] {
        assert!(groups(&without, false).iter().flat_map(|g| &g.rows).all(|r| r.name != "Time statistics"));
    }
    let constant = ("scale_resolving.set", json!({"physics": "Fluid", "subgrid": "smagorinsky", "constant": 0.15}));
    says(
        &[("physics.set", json!({"name": "Fluid", "turbulence": "les"})), constant],
        "Eddies smaller than the cells: Smagorinsky (van Driest damping) with the constant 0.15",
        "Virvler mindre enn cellene: Smagorinsky (van Driest damping) med konstanten 0.15",
    );
}

#[test]
fn the_solver_is_told_by_the_flow_that_it_solves() {
    let words = |edits: &[(&str, Value)]| {
        let c = after(edits);
        [false, true].map(|nb| solver(&c, nb))
    };
    let turbulence = |t: &str| ("physics.set", json!({"name": "Fluid", "turbulence": t}));
    assert_eq!(words(&[]), ["Finite volume, transient, laminar", "Finite volume, transient, laminær"]);
    // the method itself knows RANS models only, and an LES was told as the last of them
    assert_eq!(words(&[turbulence("les")])[0], "Finite volume, transient, LES");
    assert_eq!(words(&[turbulence("k_omega_sst")])[0], "Finite volume RANS, transient, k-ω SST");
    let steady = ("solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "k_omega_sst"}}));
    assert_eq!(words(&[steady]), ["Finite volume RANS, steady, k-ω SST", "Finite volume RANS, stasjonær, k-ω SST"]);
    let sea = ("physics.set", json!({"name": "Fluid", "phases": {"type": "free_surface", "liquid": "Water", "gas": "Air"}, "gravity": [0.0, 0.0, -9.81]}));
    assert_eq!(words(&[sea]), ["Finite volume, transient, laminar, free surface (VOF)", "Finite volume, transient, laminær, fri overflate (VOF)"]);
}

#[test]
fn both_fluids_of_a_free_surface_are_told_with_their_numbers() {
    let sea = ("physics.set", json!({"name": "Fluid", "phases": {"type": "free_surface", "liquid": "Water", "gas": "Air"}, "gravity": [0.0, 0.0, -9.81]}));
    let case = after(&[sea]);
    let facts = key_facts(&case, None, None, false);
    let fluid = facts.iter().find(|f| f.0 == "Fluid").unwrap();
    assert_eq!(fluid.1, "Water (ρ = 998.2 kg/m³, μ = 0.001002 Pa·s) under Air (ρ = 1.225 kg/m³, μ = 1.789e-5 Pa·s)");
    let settings = crate::report::settings(&case, None, false);
    let value = |name: &str| settings.iter().find(|s| s.name == name).map(|s| s.value.value.as_str());
    assert_eq!((value("Density, Water"), value("Density, Air"), value("Density")), (Some("998.2"), Some("1.225"), None));
}

#[test]
fn a_polynomial_has_the_signs_of_its_terms() {
    let mut water = fluidcraft_case::setup::material("Water").unwrap();
    water.laws.density = Some(PropertyLaw::Polynomial { coefficients: vec![753.0, 1.88, -0.00357], t_min: 280.0, t_max: 370.0 });
    assert_eq!(models::material(&water, false)[0].value, "by the temperature: Polynomial in T; 753 + 1.88 T - 0.00357 T², 280 K to 370 K");
}

#[test]
fn what_is_set_for_the_solver_is_told_beside_the_order_of_its_schemes() {
    let set = |field: &str, to: Value| ("value.set", json!({"node": "solvers/solver", "field": field, "value": to}));
    let told = |edits: &[(&str, Value)]| -> Vec<(String, String, bool)> {
        numerics(&after(edits), false).into_iter().map(|s| (s.name, s.value.value, s.value.source == Source::User)).collect()
    };
    let row = |name: &str, value: &str, yours: bool| (name.to_string(), value.to_string(), yours);
    // (a laminar run has no equation for the turbulence)
    let orders = [row("Momentum convection", "Second order (accurate)", false), row("Time discretization", "Second order (BDF2)", false)];
    assert_eq!(told(&[]), orders);
    // the flow may stand still while the heat goes on
    let heat = of_fluid("energy.set", "energy", json!({"initial_temperature": 293.15}));
    let frozen = set("frozen", json!(["flow"]));
    let mine = told(&[heat, set("momentum_convection", json!("first")), set("momentum_relaxation", json!(0.5)), frozen, set("step_size", json!(7))]);
    assert!(mine.contains(&row("Momentum convection", "First order (robust)", true)), "{mine:?}");
    assert!(mine.contains(&row("Momentum under-relaxation", "0.5", true)) && mine.contains(&row("Frozen equations", "Flow", true)), "{mine:?}");
    assert_eq!(mine.len(), 4, "the steps of a command have no say in the answer: {mine:?}");
}

#[test]
fn what_ends_a_run_is_told_in_norwegian_too() {
    let nb = |k: StopKind| stops(&k, RunKind::Steady, true);
    assert_eq!(nb(StopKind::Steps { steps: 2000 }), "2000 iterasjoner");
    assert_eq!(nb(StopKind::Residual { equations: vec![], below: 1e-5 }), "alle residualer under 1e-5");
    assert_eq!(
        nb(StopKind::Asymptotic { report: "Drag".into(), window: 100.0, tolerance: 0.005, relative: true, start: 0.0, basis: Basis::Iterations }),
        "Drag varierer ≤ 0.005 (relativt) over 100 iterasjoner"
    );
    assert_eq!(stops(&StopKind::MaxInnerIterations { iterations: 20 }, RunKind::Transient, true), "høyst 20 indre iterasjoner i hvert tidssteg");
    assert_eq!(stops(&StopKind::Steps { steps: 2000 }, RunKind::Steady, false), "2000 iterations");
}
