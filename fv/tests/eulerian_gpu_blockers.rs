// SPDX-License-Identifier: AGPL-3.0-or-later
//! What the Eulerian two-fluid solver on the device does not have, as `TwoFluid::gpu_blockers` names it (the function needs no GPU and
//! no cargo feature): laminar flow or k-omega SST turbulence of the continuous phase, with its bubble-induced viscosity, turbulent
//! dispersion and eddy viscosity in the dispersed phase, with one bubble or particle size or with the size classes of a population balance
//! (carried with the dispersed phase, with the inlets' own class shares, the Sauter mean diameter in the interphase forces and the break-up and
//! coalescence of the classes, Luo and Svendsen's and Prince and Blanch's or the constant ones), with walls, symmetry sides, inlets, pressure
//! outlets and degassing surfaces, with or without the lift force
//! and Antal's wall lubrication, has no blockers, and every feature the device solver lacks is named in plain words, one entry each, so that
//! a case that uses it is told why it runs on the CPU. The precision of the device's arithmetic (64-bit, 32-bit, the mixed-precision
//! pressure solve) is not among the entries: since work package E5 it is a choice made when the device solver is built, not a feature of
//! the case, and no case is refused for it.

use fluidcraft_case::eulerian::{LiftModel, TurbulentDispersion, WallLubrication};
use fluidcraft_case::setup::Setup;
use fluidcraft_fv::eulerian::case::eulerian_run;
use fluidcraft_fv::eulerian::PatchBc;
use fluidcraft_fv::turbulence::curvature::Curvature;
use fluidcraft_mesh::block::BlockMesh;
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
fn inlets_outlets_and_degassing_are_not_named_but_expanding_gas_is() {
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

    // the gas that expands with the depth is the one thing of such a column the device does not have yet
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
    assert_eq!(b.len(), 1, "{b:?}");
    assert!(named(&b, "gas expansion"), "{b:?}");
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
    let many = "a population balance of more than 64 size classes (PopSettings::diameters)";
    let many_sources = "population sources with more than 40 size classes (PopSettings::diameters)";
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

#[test]
fn gas_expansion_with_a_population_balance_and_heat_between_the_phases_are_named() {
    // the gas that expands with the depth is not on the device (work package E9), with a population balance or without: it is named, and
    // the classes with their transport and their sources are not
    let deep = |population: Option<Value>| {
        let mut e = json!({"phases": [{"name": "Air", "material": {"type": "bubbles", "gas": "air"}, "diameter": 0.004,
                                       "interaction": {"lift": {"type": "none"}, "wall_lubrication": {"type": "none"}}}], "gas_expansion": true});
        if let Some(p) = population {
            e["population"] = p;
        }
        setup(
            e,
            json!({}),
            json!([{"name": "Sparger", "surfaces": ["bottom"], "type": "inlet", "speed": 0.0, "direction": [0.0, 1.0, 0.0],
                    "eulerian": {"type": "inflow", "phases": [{"phase": "Air", "fraction": 0.02, "velocity": [0.0, 0.2, 0.0]}]}},
                   {"name": "Sides", "surfaces": ["left", "right"], "type": "symmetry"},
                   {"name": "Top", "surfaces": ["top"], "type": "outlet", "pressure": 0.0}]),
        )
    };
    let b = blockers(&deep(Some(transport_only(10))));
    println!("{b:#?}");
    assert_eq!(b.len(), 1, "{b:?}");
    assert!(named(&b, "gas expansion"), "{b:?}");
    // the kernels are on the device (work package E7): with them it is still the one entry
    let b = blockers(&deep(Some(json!({"classes": 10}))));
    println!("{b:#?}");
    assert_eq!(b.len(), 1, "{b:?}");
    assert!(named(&b, "gas expansion") && !b.iter().any(|x| x.contains("population")), "{b:?}");

    let heated = setup(
        json!({"phases": [{"name": "Sand", "material": {"type": "particles", "name": "Sand", "density": 2650.0}, "diameter": 1e-3, "initial": 0.1,
                           "thermal": {"specific_heat": 800.0, "conductivity": 1.4, "expansion": 0.0}, "temperature": 300.0}]}),
        json!({"gravity": [0.0, 0.0, 0.0], "energy": {"initial_temperature": 350.0}}),
        walls(),
    );
    let b = blockers(&heated);
    println!("{b:#?}");
    assert!(named(&b, "interphase heat transfer"), "{b:?}");
    // the precision of the device's arithmetic is a choice of the device solver, never a reason to run a case on the CPU (work package E5)
    let everything = blockers(&deep(Some(json!({"classes": 10})))).into_iter().chain(b);
    assert!(!everything.into_iter().any(|x| x.contains("precision") || x.contains("32-bit") || x.contains("mixed")));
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
    // the k-epsilon family and Wilcox's k-omega: named by the turbulence model's own text (the one every device solver uses), one entry
    // each and nothing else (the dispersion, the bubble-induced viscosity and the dispersed phase's eddy viscosity are on the device)
    for model in ["standard_k_epsilon", "realizable_k_epsilon", "rng_k_epsilon", "k_omega"] {
        let s = setup(bubbles(), json!({"turbulence": model}), walls());
        let (run, _) = eulerian_run(&s, "Column", column(2, 6, 0.02, 0.06)).unwrap();
        let b = run.solver.gpu_blockers();
        println!("{model}: {b:#?}");
        assert!(named(&b, "the turbulence model"), "{model}: {b:?}");
        assert_eq!(b, run.solver.turbulence.as_ref().unwrap().gpu_blockers(), "{model}: the entries are the turbulence model's own");
        assert!(b[0].contains("k-ω SST") && b[0].contains("are on the device"), "{model}: {b:?}");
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
