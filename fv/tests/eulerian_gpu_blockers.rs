// SPDX-License-Identifier: AGPL-3.0-or-later
//! What the Eulerian two-fluid solver on the device does not have, as `TwoFluid::gpu_blockers` names it (the function needs no GPU and
//! no cargo feature): laminar flow or k-omega SST turbulence of the continuous phase, with its bubble-induced viscosity, turbulent
//! dispersion and eddy viscosity in the dispersed phase, with one bubble or particle size or with the size classes of a population balance
//! (carried with the dispersed phase, with the inlets' own class shares, the Sauter mean diameter in the interphase forces and the break-up and
//! coalescence of the classes, Luo and Svendsen's and Prince and Blanch's or the constant ones), with walls, symmetry sides, inlets, pressure
//! outlets and degassing surfaces, with or without the lift force
//! and Antal's wall lubrication, and with heat between the phases (the five thermal conditions of the patches, work package E8), has no
//! blockers, and every feature the device solver lacks (periodic faces, a table of thermal conditions that does not fit the
//! patches or holds a number the device cannot take) is named in plain words, one entry each, so that a case that uses it is told why it runs
//! on the CPU. The dispersed gas that expands with the pressure and its temperature (work package E9), alone or with a population balance, with heat
//! between the phases, with SST, with a pressure outlet, a degassing surface or neither, is on the device and is not named. The precision of the device's arithmetic (64-bit, 32-bit, the mixed-precision pressure solve) is not among the entries: since
//! work package E5 it is a choice made when the device solver is built, not a feature of the case (heat between the phases in 32-bit numbers is
//! refused by `GpuTwoFluid::new`, by name, for the reason the decision table of the `gpu` module gives; `gpu_eulerian_heat.rs` tests that; expanding
//! gas without heat is on the device in 32-bit numbers, `gpu_eulerian_gas.rs`).

use fluidcraft_case::eulerian::{LiftModel, TurbulentDispersion, WallLubrication};
use fluidcraft_case::setup::Setup;
use fluidcraft_case::turbulence_options::QcrVariant;
use fluidcraft_fv::eulerian::case::eulerian_run;
use fluidcraft_fv::eulerian::PatchBc;
use fluidcraft_fv::turbulence::curvature::Curvature;
use fluidcraft_fv::turbulence::qcr::Qcr;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::periodic::{couple, PeriodicKind, PeriodicSpec};
use fluidcraft_mesh::PatchKind;
use serde_json::{json, Value};

fn column(nx: usize, ny: usize, w: f64, h: f64) -> fluidcraft_mesh::PolyMesh {
    BlockMesh::new_2d(nx, ny, [0.0, 0.0], [w, h], 0.01)
        .side(0, "left", PatchKind::Wall)
        .side(1, "right", PatchKind::Wall)
        .side(2, "bottom", PatchKind::Wall)
        .side(3, "top", PatchKind::Wall)
        .build()
        .unwrap()
}

/// Water at rest under gravity with the Eulerian model `eulerian`, extra physics settings `extra` (merged in) and the boundaries
/// `boundaries`.
fn setup(eulerian: Value, extra: Value, boundaries: Value) -> Setup {
    let mut phys = json!({"name": "Water", "phases": {"type": "single", "material": "Water"}, "time": "transient", "turbulence": "laminar",
                          "gravity": [0.0, -9.80665, 0.0], "initial": {"type": "uniform", "velocity": [0.0, 0.0, 0.0]},
                          "eulerian": eulerian});
    for (k, v) in extra.as_object().unwrap() {
        phys[k] = v.clone();
    }
    serde_json::from_value(json!({
        "physics": [phys],
        "regions": [{"name": "Column", "physics": "Water",
                     "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": boundaries}]
    }))
    .unwrap()
}

fn walls() -> Value {
    json!([{"name": "Walls", "surfaces": ["left", "right", "bottom", "top"], "type": "wall"}])
}

fn bubbles() -> Value {
    json!({"phases": [{"name": "Air", "material": {"type": "bubbles", "gas": "air"}, "diameter": 0.003, "initial": 0.02,
                       "interaction": {"lift": {"type": "none"}, "wall_lubrication": {"type": "none"}}}]})
}

/// The blockers of the case on a small column.
fn blockers(s: &Setup) -> Vec<String> {
    let (run, _) = eulerian_run(s, "Column", column(2, 6, 0.02, 0.06)).unwrap();
    run.solver.gpu_blockers()
}

fn named(list: &[String], what: &str) -> bool {
    list.iter().filter(|b| b.contains(what)).count() == 1
}

#[test]
fn a_closed_laminar_box_has_nothing_the_device_lacks() {
    // a swarm of bubbles in a box with a symmetry side, and sand: both with the drag and virtual mass the device has
    let swarm =
        setup(bubbles(), json!({}), json!([{"name": "Sides", "surfaces": ["left", "right"], "type": "symmetry"}, {"name": "Ends", "surfaces": ["bottom", "top"], "type": "wall"}]));
    assert_eq!(blockers(&swarm), Vec::<String>::new());
    let sand =
        setup(json!({"phases": [{"name": "Sand", "material": {"type": "particles", "name": "Sand", "density": 2650.0}, "diameter": 0.0003, "initial": 0.1}]}), json!({}), walls());
    assert_eq!(blockers(&sand), Vec::<String>::new());
}

#[test]
fn inlets_outlets_degassing_and_expanding_gas_are_not_named() {
    // a sparger, walls and a degassing surface (the bubble column of the tests of the CPU's solver) and a pressure outlet column: the device has both
    let column_with_sparger = setup(
        json!({"phases": [{"name": "Air", "material": {"type": "bubbles", "gas": "air"}, "diameter": 0.004,
                           "interaction": {"lift": {"type": "none"}, "wall_lubrication": {"type": "none"}}}]}),
        json!({}),
        json!([{"name": "Sparger", "surfaces": ["bottom"], "type": "inlet", "speed": 0.0, "direction": [0.0, 1.0, 0.0],
                "eulerian": {"type": "inflow", "phases": [{"phase": "Air", "fraction": 1.0, "velocity": [0.0, 0.1, 0.0]}]}},
               {"name": "Walls", "surfaces": ["left", "right"], "type": "wall"},
               {"name": "Surface", "surfaces": ["top"], "type": "wall", "slip": true, "eulerian": {"type": "degassing"}}]),
    );
    let b = blockers(&column_with_sparger);
    println!("{b:#?}");
    assert!(b.is_empty(), "{b:?}");

    let outlet_column = setup(
        json!({"phases": [{"name": "Air", "material": {"type": "bubbles", "gas": "air"}, "diameter": 0.004,
                           "interaction": {"lift": {"type": "none"}, "wall_lubrication": {"type": "none"}}}]}),
        json!({}),
        json!([{"name": "Sparger", "surfaces": ["bottom"], "type": "inlet", "speed": 0.0, "direction": [0.0, 1.0, 0.0],
                "eulerian": {"type": "inflow", "phases": [{"phase": "Air", "fraction": 0.02, "velocity": [0.0, 0.2, 0.0]}]}},
               {"name": "Sides", "surfaces": ["left", "right"], "type": "symmetry"},
               {"name": "Top", "surfaces": ["top"], "type": "outlet", "pressure": 0.0}]),
    );
    let b = blockers(&outlet_column);
    println!("{b:#?}");
    assert!(b.is_empty(), "{b:?}");

    // the gas that expands with the depth is on the device (work package E9): nothing is named
    let deep = setup(
        json!({"phases": [{"name": "Air", "material": {"type": "bubbles", "gas": "air"}, "diameter": 0.004,
                           "interaction": {"lift": {"type": "none"}, "wall_lubrication": {"type": "none"}}}], "gas_expansion": true}),
        json!({}),
        json!([{"name": "Sparger", "surfaces": ["bottom"], "type": "inlet", "speed": 0.0, "direction": [0.0, 1.0, 0.0],
                "eulerian": {"type": "inflow", "phases": [{"phase": "Air", "fraction": 0.02, "velocity": [0.0, 0.2, 0.0]}]}},
               {"name": "Sides", "surfaces": ["left", "right"], "type": "symmetry"},
               {"name": "Top", "surfaces": ["top"], "type": "outlet", "pressure": 0.0}]),
    );
    let b = blockers(&deep);
    println!("{b:#?}");
    assert!(b.is_empty(), "{b:?}");
}

/// The bubble column's gas with a population balance of the given settings (the `population` object of the model) and the case's boundaries.
fn with_population(population: Value, boundaries: Value) -> Setup {
    setup(
        json!({"phases": [{"name": "Air", "material": {"type": "bubbles", "gas": "air"}, "diameter": 0.003, "initial": 0.05,
                           "interaction": {"lift": {"type": "none"}, "wall_lubrication": {"type": "none"}}}],
               "population": population}),
        json!({}),
        boundaries,
    )
}

/// The population balance with no break-up and no coalescence, `classes` of them.
fn transport_only(classes: usize) -> Value {
    json!({"classes": classes, "breakup": {"type": "none"}, "coalescence": {"type": "none"}, "dissipation_floor": 0.1})
}

#[test]
fn a_population_balance_with_its_break_up_and_coalescence_is_on_the_device() {
    // the size classes carried with the dispersed phase: from the fewest to the most the model allows (the device carries up to 64, the
    // sources of the classes up to the 40 of the case file), with the diameters given or automatic
    for population in [
        transport_only(2),
        transport_only(10),
        transport_only(40),
        json!({"classes": 12, "smallest": 0.001, "largest": 0.008, "breakup": {"type": "none"}, "coalescence": {"type": "none"}}),
    ] {
        let s = with_population(population.clone(), walls());
        let (run, _) = eulerian_run(&s, "Column", column(2, 6, 0.02, 0.06)).unwrap();
        assert!(run.solver.pop.is_some() && run.solver.settings.population.is_some());
        let b = run.solver.gpu_blockers();
        assert!(b.is_empty(), "{population}: {b:?}");
    }
    // with inlets that bring bubbles of their own sizes, an outlet and a degassing surface
    let inlets = json!([{"name": "Sparger", "surfaces": ["bottom"], "type": "inlet", "speed": 0.0, "direction": [0.0, 1.0, 0.0],
                         "eulerian": {"type": "inflow", "phases": [{"phase": "Air", "fraction": 1.0, "velocity": [0.0, 0.1, 0.0], "diameter": 0.0055}]}},
                        {"name": "Sides", "surfaces": ["left", "right"], "type": "symmetry"},
                        {"name": "Top", "surfaces": ["top"], "type": "outlet", "pressure": 0.0}]);
    let s = with_population(transport_only(10), inlets.clone());
    let (run, _) = eulerian_run(&s, "Column", column(2, 6, 0.02, 0.06)).unwrap();
    assert!(!run.solver.settings.inlet_diameters.is_empty(), "the inlet has its own bubble size");
    assert_eq!(run.solver.gpu_blockers(), Vec::<String>::new());

    // every kernel is on the device since work package E7, alone and together, with the numbers of classes the case file takes (2 to 40): the
    // break-up and the coalescence of the model's defaults (Luo and Svendsen, Prince and Blanch) and the two constant kernels of the checks
    // against exact solutions, with the inlets above too
    let kernels = [
        (json!({"type": "luo_svendsen"}), json!({"type": "none"})),
        (json!({"type": "constant", "frequency": 0.5}), json!({"type": "none"})),
        (json!({"type": "none"}), json!({"type": "prince_blanch"})),
        (json!({"type": "none"}), json!({"type": "constant", "rate": 1e-6})),
        (json!({"type": "luo_svendsen"}), json!({"type": "prince_blanch"})),
        (json!({"type": "constant", "frequency": 0.5}), json!({"type": "constant", "rate": 1e-6})),
    ];
    for (breakup, coalescence) in kernels {
        for classes in [2, 10, 40] {
            for boundaries in [walls(), inlets.clone()] {
                let s = with_population(json!({"classes": classes, "breakup": breakup, "coalescence": coalescence}), boundaries);
                let (run, _) = eulerian_run(&s, "Column", column(2, 6, 0.02, 0.06)).unwrap();
                let b = run.solver.gpu_blockers();
                assert!(b.is_empty(), "{breakup} and {coalescence}, {classes} classes: {b:?}");
            }
        }
    }
    // the model's own defaults of the two kernels (a population with no kernel given)
    let s = with_population(json!({"classes": 10}), walls());
    let (run, _) = eulerian_run(&s, "Column", column(2, 6, 0.02, 0.06)).unwrap();
    assert!(run.solver.gpu_blockers().is_empty(), "{:?}", run.solver.gpu_blockers());
}

#[test]
fn more_size_classes_than_the_device_carries_are_named_once_and_the_most_it_carries_are_not() {
    let diameters = |n: usize| -> Vec<f64> { (0..n).map(|i| 0.001 * 12.0f64.powf(i as f64 / (n - 1) as f64)).collect() };
    let many = "a population balance of more than 64 size classes (PopSettings::diameters: the device carries 64 at most)";
    let many_sources =
        "break-up or coalescence with more than 40 size classes (PopSettings::diameters: the kernels on the device take 40 at most; a population without a kernel carries 64)";
    // the model allows 40 classes; the settings of a solver made by hand can have more, which the device refuses by name, the case's settings
    // and the state's population balance counted as one entry: the transport of the classes alone up to 64 of them
    let s = with_population(transport_only(10), walls());
    let (mut run, _) = eulerian_run(&s, "Column", column(2, 6, 0.02, 0.06)).unwrap();
    assert!(run.solver.gpu_blockers().is_empty());
    for (n, want) in [(fluidcraft_fv::eulerian::GPU_POP_CLASSES_MAX, vec![]), (fluidcraft_fv::eulerian::GPU_POP_CLASSES_MAX + 1, vec![many]), (100, vec![many])] {
        run.solver.settings.population.as_mut().unwrap().diameters = diameters(n);
        run.solver.pop.as_mut().unwrap().s.diameters = diameters(n);
        let b = run.solver.gpu_blockers();
        println!("{n} classes, no kernel: {b:?}");
        assert_eq!(b, want, "{n} classes, no kernel");
    }
    assert_eq!(fluidcraft_fv::eulerian::GPU_POP_CLASSES_MAX, 64);
    // with a break-up or a coalescence kernel the sources take the 40 of the case file, more are named (with those the transport does not take)
    let s = with_population(json!({"classes": 10}), walls());
    let (mut run, _) = eulerian_run(&s, "Column", column(2, 6, 0.02, 0.06)).unwrap();
    assert!(run.solver.gpu_blockers().is_empty());
    for (n, want) in [
        (fluidcraft_fv::eulerian::GPU_POP_SOURCES_CLASSES_MAX, vec![]),
        (fluidcraft_fv::eulerian::GPU_POP_SOURCES_CLASSES_MAX + 1, vec![many_sources]),
        (fluidcraft_fv::eulerian::GPU_POP_CLASSES_MAX, vec![many_sources]),
        (fluidcraft_fv::eulerian::GPU_POP_CLASSES_MAX + 1, vec![many, many_sources]),
    ] {
        run.solver.settings.population.as_mut().unwrap().diameters = diameters(n);
        run.solver.pop.as_mut().unwrap().s.diameters = diameters(n);
        let b = run.solver.gpu_blockers();
        println!("{n} classes, with the kernels: {b:?}");
        assert_eq!(b, want, "{n} classes, with the kernels");
    }
    assert_eq!(fluidcraft_fv::eulerian::GPU_POP_SOURCES_CLASSES_MAX, 40);
}

/// Sand of 1 mm at a volume fraction of 0.1 and 300 K in water at 350 K: the heat between the phases with the thermal conditions `boundaries`.
fn heated(boundaries: Value) -> Setup {
    setup(
        json!({"phases": [{"name": "Sand", "material": {"type": "particles", "name": "Sand", "density": 2650.0}, "diameter": 1e-3, "initial": 0.1,
                           "thermal": {"specific_heat": 800.0, "conductivity": 1.4, "expansion": 0.0}, "temperature": 300.0}]}),
        json!({"gravity": [0.0, 0.0, 0.0], "energy": {"initial_temperature": 350.0}}),
        boundaries,
    )
}

#[test]
fn expanding_gas_and_heat_between_the_phases_are_not_named() {
    // the gas that expands with the depth is on the device (work package E9), with a population balance or without, with heat or without: nothing is named
    let deep = |population: Option<Value>, energy: bool, turbulence: &str| {
        let mut e = json!({"phases": [{"name": "Air", "material": {"type": "bubbles", "gas": "air"}, "diameter": 0.004,
                                       "interaction": {"lift": {"type": "none"}, "wall_lubrication": {"type": "none"}}}], "gas_expansion": true});
        if let Some(p) = population {
            e["population"] = p;
        }
        let extra = if energy { json!({"energy": {"initial_temperature": 300.0}, "turbulence": turbulence}) } else { json!({"turbulence": turbulence}) };
        setup(
            e,
            extra,
            json!([{"name": "Sparger", "surfaces": ["bottom"], "type": "inlet", "speed": 0.0, "direction": [0.0, 1.0, 0.0],
                    "eulerian": {"type": "inflow", "phases": [{"phase": "Air", "fraction": 0.02, "velocity": [0.0, 0.2, 0.0]}]}},
                   {"name": "Sides", "surfaces": ["left", "right"], "type": "symmetry"},
                   {"name": "Top", "surfaces": ["top"], "type": "outlet", "pressure": 0.0}]),
        )
    };
    for (what, setup) in [
        ("gas", deep(None, false, "laminar")),
        ("gas with the classes' transport", deep(Some(transport_only(10)), false, "laminar")),
        ("gas with the classes' sources", deep(Some(json!({"classes": 10})), false, "laminar")),
        ("gas with heat between the phases", deep(None, true, "laminar")),
        ("gas with the classes' sources and heat", deep(Some(json!({"classes": 10})), true, "laminar")),
        ("gas with SST", deep(None, false, "k_omega_sst")),
        ("gas with SST, the classes' sources and heat", deep(Some(json!({"classes": 10})), true, "k_omega_sst")),
    ] {
        let b = blockers(&setup);
        println!("{what}: {b:?}");
        assert!(b.is_empty(), "{what}: {b:?}");
    }
    // the gas in a closed column (the pressure held in the top cell) and under a degassing surface
    for (what, boundaries) in [
        ("a closed column", json!([{"name": "Walls", "surfaces": ["left", "right", "bottom", "top"], "type": "wall"}])),
        (
            "a degassing surface",
            json!([{"name": "Sparger", "surfaces": ["bottom"], "type": "inlet", "speed": 0.0, "direction": [0.0, 1.0, 0.0],
                    "eulerian": {"type": "inflow", "phases": [{"phase": "Air", "fraction": 0.02, "velocity": [0.0, 0.2, 0.0]}]}},
                   {"name": "Walls", "surfaces": ["left", "right"], "type": "wall"},
                   {"name": "Surface", "surfaces": ["top"], "type": "wall", "slip": true, "eulerian": {"type": "degassing"}}]),
        ),
    ] {
        let s = setup(
            json!({"phases": [{"name": "Air", "material": {"type": "bubbles", "gas": "air"}, "diameter": 0.004, "initial": 0.02,
                               "interaction": {"lift": {"type": "none"}, "wall_lubrication": {"type": "none"}}}], "gas_expansion": true}),
            json!({}),
            boundaries,
        );
        let b = blockers(&s);
        println!("gas, {what}: {b:?}");
        assert!(b.is_empty(), "{what}: {b:?}");
    }
    // what is left of the gas's entries is the mesh's: periodic faces are named, with the gas or without it
    let periodic = || {
        let m = BlockMesh::new_2d(2, 6, [0.0, 0.0], [0.02, 0.06], 0.01)
            .side(0, "left", PatchKind::Patch)
            .side(1, "right", PatchKind::Patch)
            .side(2, "bottom", PatchKind::Wall)
            .side(3, "top", PatchKind::Wall)
            .build()
            .unwrap();
        couple(&m, &[PeriodicSpec { name: "period".into(), side_a: vec!["left".into()], side_b: vec!["right".into()], kind: PeriodicKind::Translation { offset: None } }])
            .unwrap()
            .mesh
    };
    for (what, gas) in [("with expanding gas", true), ("without it", false)] {
        let mut e = json!({"phases": [{"name": "Air", "material": {"type": "bubbles", "gas": "air"}, "diameter": 0.004, "initial": 0.02,
                                       "interaction": {"lift": {"type": "none"}, "wall_lubrication": {"type": "none"}}}]});
        if gas {
            e["gas_expansion"] = json!(true);
        }
        let s = setup(e, json!({}), json!([{"name": "Ends", "surfaces": ["bottom", "top"], "type": "wall"}]));
        let (run, _) = eulerian_run(&s, "Column", periodic()).unwrap();
        let b = run.solver.gpu_blockers();
        println!("periodic faces, {what}: {b:?}");
        assert_eq!(b.len(), 1, "{what}: {b:?}");
        assert!(named(&b, "periodic faces"), "{what}: {b:?}");
        assert!(!b.iter().any(|x| x.contains("gas expansion")), "{what}: {b:?}");
    }

    // heat between the phases of a closed box: the walls adiabatic, at a temperature, with a heat flux, with convection: nothing is named
    for (what, boundaries) in [
        ("adiabatic walls", walls()),
        ("a wall temperature", json!([{"name": "Walls", "surfaces": ["left", "right", "bottom", "top"], "type": "wall", "thermal": {"type": "temperature", "value": 320.0}}])),
        ("a wall heat flux", json!([{"name": "Walls", "surfaces": ["left", "right", "bottom", "top"], "type": "wall", "thermal": {"type": "heat_flux", "value": 1.0e4}}])),
        (
            "convection",
            json!([{"name": "Walls", "surfaces": ["left", "right", "bottom", "top"], "type": "wall", "thermal": {"type": "convection", "htc": 100.0, "ambient": 290.0}}]),
        ),
    ] {
        let b = blockers(&heated(boundaries));
        println!("heat, {what}: {b:?}");
        assert!(b.is_empty(), "{what}: {b:?}");
    }
    // the inlet's temperatures, with a pressure outlet and a wall with a thermal condition of its own
    let b = blockers(&heated(json!([
        {"name": "Inlet", "surfaces": ["bottom"], "type": "inlet", "speed": 0.1, "direction": [0.0, 1.0, 0.0], "thermal": {"type": "temperature", "value": 330.0},
         "eulerian": {"type": "inflow", "phases": [{"phase": "Sand", "fraction": 0.05, "velocity": [0.0, 0.1, 0.0], "temperature": 360.0}]}},
        {"name": "Sides", "surfaces": ["left", "right"], "type": "wall", "thermal": {"type": "convection", "htc": 100.0, "ambient": 290.0}},
        {"name": "Top", "surfaces": ["top"], "type": "outlet", "pressure": 0.0}
    ])));
    println!("heat with an inlet: {b:?}");
    assert!(b.is_empty(), "{b:?}");
    // the precision of the device's arithmetic is a choice of the device solver, never a feature of the case that the blockers name (work package E5)
    let everything = blockers(&deep(Some(json!({"classes": 10})), true, "laminar")).into_iter().chain(blockers(&heated(walls())));
    assert!(!everything.into_iter().any(|x| x.contains("precision") || x.contains("32-bit") || x.contains("mixed")));
}

#[test]
fn a_table_of_thermal_conditions_the_device_cannot_take_is_named() {
    // all five kinds of thermal conditions of a patch are on the device, so what is named is a table that does not fit the case's patches and
    // numbers the device cannot take
    use fluidcraft_fv::eulerian::thermo::ThermalPatch;
    let boundaries = json!([
        {"name": "Inlet", "surfaces": ["bottom"], "type": "inlet", "speed": 0.1, "direction": [0.0, 1.0, 0.0], "thermal": {"type": "temperature", "value": 330.0},
         "eulerian": {"type": "inflow", "phases": [{"phase": "Sand", "fraction": 0.05, "velocity": [0.0, 0.1, 0.0], "temperature": 360.0}]}},
        {"name": "Left", "surfaces": ["left"], "type": "wall", "thermal": {"type": "heat_flux", "value": 1.0e4}},
        {"name": "Right", "surfaces": ["right"], "type": "wall", "thermal": {"type": "convection", "htc": 100.0, "ambient": 290.0}},
        {"name": "Top", "surfaces": ["top"], "type": "outlet", "pressure": 0.0}
    ]);
    let (mut run, _) = eulerian_run(&heated(boundaries), "Column", column(2, 6, 0.02, 0.06)).unwrap();
    assert!(run.solver.gpu_blockers().is_empty(), "{:?}", run.solver.gpu_blockers());
    let patches = run.solver.heat.as_ref().unwrap().s.patches.clone();
    println!("the thermal conditions of the patches: {patches:?}");
    assert!(
        patches.iter().any(|p| matches!(p, ThermalPatch::Inlet { .. }))
            && patches.iter().any(|p| matches!(p, ThermalPatch::Flux(_)))
            && patches.iter().any(|p| matches!(p, ThermalPatch::Convection { .. }))
    );
    fn heat(run: &mut fluidcraft_fv::eulerian::case::EulerianRun) -> &mut fluidcraft_fv::eulerian::thermo::HeatState {
        run.solver.heat.as_mut().unwrap()
    }

    // a table with a patch too few, and one too many
    heat(&mut run).s.patches.pop();
    let b = run.solver.gpu_blockers();
    println!("{b:#?}");
    assert!(b.len() == 1 && named(&b, "thermal conditions for") && b[0].contains("HeatSettings::patches"), "{b:?}");
    heat(&mut run).s.patches = patches.clone();
    heat(&mut run).s.patches.push(ThermalPatch::Adiabatic);
    let b = run.solver.gpu_blockers();
    assert!(b.len() == 1 && named(&b, "thermal conditions for"), "{b:?}");
    heat(&mut run).s.patches = patches.clone();

    // a number the device cannot take: not finite (each kind), a negative heat transfer coefficient
    for (k, bad) in [
        (0, ThermalPatch::Inlet { tc: f64::NAN, td: 300.0 }),
        (0, ThermalPatch::Inlet { tc: 300.0, td: f64::INFINITY }),
        (1, ThermalPatch::Flux(f64::NAN)),
        (2, ThermalPatch::Convection { htc: -1.0, ambient: 290.0 }),
        (2, ThermalPatch::Convection { htc: 100.0, ambient: f64::NAN }),
        (3, ThermalPatch::Temperature(f64::INFINITY)),
    ] {
        heat(&mut run).s.patches[k] = bad;
        let b = run.solver.gpu_blockers();
        println!("{bad:?}: {b:?}");
        assert!(b.len() == 1 && b[0].contains(&format!("patch {k}")) && b[0].contains("HeatSettings::patches"), "{bad:?}: {b:?}");
        heat(&mut run).s.patches = patches.clone();
    }
    assert!(run.solver.gpu_blockers().is_empty());

    // heat properties that are not positive finite numbers
    for (what, set) in [
        (
            "c_p of the continuous phase",
            Box::new(|h: &mut fluidcraft_fv::eulerian::thermo::HeatSettings| h.cp_c = 0.0) as Box<dyn Fn(&mut fluidcraft_fv::eulerian::thermo::HeatSettings)>,
        ),
        ("conductivity", Box::new(|h| h.k_c = f64::NAN)),
        ("c_p of the dispersed phase", Box::new(|h| h.cp_d = -1.0)),
        ("turbulent Prandtl number", Box::new(|h| h.prandtl_t = 0.0)),
    ] {
        set(&mut heat(&mut run).s);
        let b = run.solver.gpu_blockers();
        println!("{what}: {b:?}");
        assert!(b.len() == 1 && named(&b, "heat properties that are not positive finite numbers"), "{what}: {b:?}");
        heat(&mut run).s.cp_c = 4182.0;
        heat(&mut run).s.k_c = 0.598;
        heat(&mut run).s.cp_d = 800.0;
        heat(&mut run).s.prandtl_t = 0.85;
    }
    assert!(run.solver.gpu_blockers().is_empty(), "{:?}", run.solver.gpu_blockers());
}

#[test]
fn k_omega_sst_with_its_dispersion_and_bubble_induced_viscosity_is_on_the_device() {
    // laminar: the bubble-induced viscosity works without an eddy viscosity and the dispersion has nothing to act on; the device has both
    let s = setup(bubbles(), json!({}), walls());
    let (mut run, _) = eulerian_run(&s, "Column", column(2, 6, 0.02, 0.06)).unwrap();
    assert!(run.solver.turbulence.is_none() && run.solver.gpu_blockers().is_empty());
    run.solver.settings.pair.dispersion = TurbulentDispersion::Burns { prandtl: 0.9 };
    run.solver.settings.bit = 0.6;
    let b = run.solver.gpu_blockers();
    assert!(b.is_empty(), "{b:?}");

    // k-omega SST: every combination of the dispersion models, the bubble-induced viscosity and the eddy viscosity in the dispersed phase
    let sst = setup(bubbles(), json!({"turbulence": "k_omega_sst"}), walls());
    let (mut run, _) = eulerian_run(&sst, "Column", column(2, 6, 0.02, 0.06)).unwrap();
    assert!(run.solver.turbulence.is_some());
    let mut tried = 0;
    for dispersion in [TurbulentDispersion::None, TurbulentDispersion::Burns { prandtl: 0.9 }, TurbulentDispersion::LopezDeBertodano { coefficient: 0.1 }] {
        for bit in [0.0, 0.6] {
            for dispersed_turbulent in [false, true] {
                run.solver.settings.pair.dispersion = dispersion;
                run.solver.settings.bit = bit;
                run.solver.settings.dispersed_turbulent = dispersed_turbulent;
                let b = run.solver.gpu_blockers();
                assert!(b.is_empty(), "{dispersion:?}, bit {bit}, dispersed_turbulent {dispersed_turbulent}: {b:?}");
                tried += 1;
            }
        }
    }
    assert_eq!(tried, 12);
}

#[test]
fn the_lift_force_and_wall_lubrication_are_on_the_device_with_sst_and_k_epsilon_is_refused() {
    // the lateral forces the phases' interaction has by itself (Tomiyama's lift and Antal's wall lubrication for bubbles in water) and the ones
    // set by hand: nothing the device lacks
    let by_hand = |lift: Value| {
        json!({"phases": [{"name": "Air", "material": {"type": "bubbles", "gas": "air"}, "diameter": 0.003, "initial": 0.02,
                                                  "interaction": {"lift": lift, "wall_lubrication": {"type": "antal", "c1": -0.02, "c2": 0.07}}}]})
    };
    for lift in [json!({"type": "constant", "coefficient": 0.1}), json!({"type": "tomiyama"})] {
        let s = setup(by_hand(lift), json!({}), walls());
        let (run, _) = eulerian_run(&s, "Column", column(2, 6, 0.02, 0.06)).unwrap();
        let pr = &run.solver.settings.pair;
        assert!(!matches!(pr.lift, LiftModel::None) && matches!(pr.lubrication, WallLubrication::Antal { .. }), "{pr:?}");
        let b = run.solver.gpu_blockers();
        assert!(b.is_empty(), "{b:?}");
    }
    let automatic = setup(json!({"phases": [{"name": "Air", "material": {"type": "bubbles", "gas": "air"}, "diameter": 0.003, "initial": 0.02}]}), json!({}), walls());
    let (run, _) = eulerian_run(&automatic, "Column", column(2, 6, 0.02, 0.06)).unwrap();
    let pr = &run.solver.settings.pair;
    assert!(matches!(pr.lift, LiftModel::Tomiyama) && matches!(pr.lubrication, WallLubrication::Antal { .. }), "{pr:?}");
    assert!(run.solver.gpu_blockers().is_empty());

    // with k-omega SST the forces are on the device with the turbulence (work package E4)
    let sst = setup(by_hand(json!({"type": "tomiyama"})), json!({"turbulence": "k_omega_sst"}), walls());
    let b = blockers(&sst);
    assert!(b.is_empty(), "{b:?}");

    // with k-epsilon the case is refused, and the forces are not what it is refused for
    let turbulent = setup(by_hand(json!({"type": "tomiyama"})), json!({"turbulence": "standard_k_epsilon"}), walls());
    let b = blockers(&turbulent);
    println!("{b:#?}");
    assert!(named(&b, "the turbulence model"), "{b:?}");
    assert!(!b.iter().any(|x| x.contains("lift force") || x.contains("wall lubrication")), "{b:?}");
}

#[test]
fn a_turbulence_model_other_than_sst_is_named_and_the_patch_kinds_are_not() {
    // the k-epsilon family and Wilcox's k-omega: named by the name the CPU gives the model, one entry each and nothing else (the dispersion, the
    // bubble-induced viscosity and the dispersed phase's eddy viscosity are on the device); the entry says that this stays on the CPU by design
    // and what the device does run
    for model in ["standard_k_epsilon", "realizable_k_epsilon", "rng_k_epsilon", "k_omega"] {
        let s = setup(bubbles(), json!({"turbulence": model}), walls());
        let (run, _) = eulerian_run(&s, "Column", column(2, 6, 0.02, 0.06)).unwrap();
        let b = run.solver.gpu_blockers();
        println!("{model}: {b:#?}");
        assert!(named(&b, "the turbulence model"), "{model}: {b:?}");
        assert_eq!(b.len(), 1, "{model}: {b:?}");
        let label = run.solver.turbulence.as_ref().unwrap().model.model().label();
        assert!(b[0].contains(label), "{model}: the entry names the model as {label}: {b:?}");
        assert!(b[0].contains("stays on the CPU") && b[0].contains("laminar flow and k-ω SST only"), "{model}: {b:?}");
    }
    // k-omega SST itself is not named, with the options of the model the device does not have named one by one
    let s = setup(bubbles(), json!({"turbulence": "k_omega_sst"}), walls());
    let (mut run, _) = eulerian_run(&s, "Column", column(2, 6, 0.02, 0.06)).unwrap();
    assert!(run.solver.gpu_blockers().is_empty());
    let n = run.solver.m.n_cells();
    let t = run.solver.turbulence.as_mut().unwrap();
    t.curvature = Curvature::new(t.model.model(), n, 1.0);
    assert!(t.curvature.is_some());
    let b = run.solver.gpu_blockers();
    println!("{b:#?}");
    assert!(named(&b, "curvature correction"), "{b:?}");
    assert_eq!(b.len(), 1, "{b:?}");
    assert!(b[0].contains("stays on the CPU") && b[0].contains("k-ω SST runs on the GPU without it"), "{b:?}");
    // the quadratic constitutive relation is named in the same way (one entry for the option, none for the model)
    let t = run.solver.turbulence.as_mut().unwrap();
    t.curvature = None;
    t.qcr = Some(Qcr::new(QcrVariant::default()));
    let b = run.solver.gpu_blockers();
    println!("{b:#?}");
    assert!(named(&b, "quadratic constitutive relation (QCR)"), "{b:?}");
    assert!(b.len() == 1 && b[0].contains("stays on the CPU"), "{b:?}");
    run.solver.turbulence.as_mut().unwrap().qcr = None;
    assert!(run.solver.gpu_blockers().is_empty());

    // the patch kinds are read from the patches themselves: every kind the solver has is on the device
    let s = setup(bubbles(), json!({}), walls());
    let (mut run, _) = eulerian_run(&s, "Column", column(2, 6, 0.02, 0.06)).unwrap();
    for bc in
        [PatchBc::Degassing, PatchBc::Inlet { uc: [0.0, 0.1, 0.0], ud: [0.0, 0.2, 0.0], alpha: 0.05 }, PatchBc::Outlet { pressure: 0.0, alpha: 0.0 }, PatchBc::Slip, PatchBc::Empty]
    {
        run.solver.bcs[0] = bc.clone();
        let b = run.solver.gpu_blockers();
        assert!(b.is_empty(), "{bc:?}: {b:?}");
    }
}
