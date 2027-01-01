// SPDX-License-Identifier: AGPL-3.0-or-later
//! A run that is saved, stopped and started again goes on as if it had not stopped: with any physics the
//! finite-volume solver has, the steps after the restart file give the same numbers to the last bit.

use fluidcraft_case::setup::{Multiphase, Setup, SetupEdit};
use fluidcraft_case::solid::{HeatSource, Solid, SolidProperties};
use fluidcraft_case::solver::{step_coupled, Solver};
use fluidcraft_case::table::{Table, TableColumn};
use fluidcraft_case::{FieldSource, Reader, Writer};
use fluidcraft_fv::cht::case::SolidMeshes;
use fluidcraft_fv::compressible::solver::GasSolver;
use fluidcraft_fv::compressible::{FluxScheme, Prim};
use fluidcraft_fv::eulerian::case::eulerian_run;
use fluidcraft_fv::solver::FvSolver;
use fluidcraft_fv::vof::case::free_surface_run;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::{PatchKind, PolyMesh};
use serde_json::{json, Value};

/// What a kind of run has beside the laminar air of the plain channel, merged into each object.
#[derive(Clone, Default)]
struct Extra {
    physics: Value,
    material: Value,
    inlet: Value,
    outlet: Value,
    floor: Value,
    region: Value,
    /// Commands on the finished setup.
    edits: Vec<SetupEdit>,
    /// The part "Plate" lies under the channel, and its surface is the floor.
    plate: bool,
    /// The solver has it for runs in time only.
    only_in_time: bool,
    /// Straight cells: the two ends of a channel that repeats itself have to match.
    straight: bool,
}

const FLOOR: &str = "Plate/top";

/// A channel 2 × 0.5 × 0.5 m of 10 × 6 × 4 slanted cells: inflow at x = 0, a floor and a ceiling, open sides.
fn mesh(slant: f64) -> PolyMesh {
    BlockMesh::new([10, 6, 4], [0.0; 3], [2.0, 0.5, 0.5])
        .side(0, "inlet", PatchKind::Patch)
        .side(1, "outlet", PatchKind::Patch)
        .side(2, FLOOR, PatchKind::Wall)
        .side(3, "ceiling", PatchKind::Wall)
        .side(4, "sides", PatchKind::Symmetry)
        .side(5, "sides", PatchKind::Symmetry)
        .distort(slant)
        .build()
        .unwrap()
}

/// The inside of the plate under the channel, 0.1 m thick.
fn plate() -> PolyMesh {
    let mut b = BlockMesh::new([10, 3, 4], [0.0, -0.1, 0.0], [2.0, 0.0, 0.5]);
    for side in 0..6 {
        b = b.side(side, if side == 3 { FLOOR } else { "Plate/back" }, PatchKind::Wall);
    }
    b.build().unwrap()
}

fn merge(into: &mut Value, more: &Value) {
    for (k, v) in more.as_object().into_iter().flatten() {
        into[k] = v.clone();
    }
}

/// The plain channel of a solver: its physics, its fluid and what its ends and its ceiling do.
struct Channel {
    physics: Value,
    material: Value,
    inlet: Value,
    outlet: Value,
    ceiling: Value,
}

/// Air that flows through the channel: the pressure-based solver.
fn air(time: &str) -> Channel {
    Channel {
        physics: json!({"name": "Flow", "phases": {"type": "single", "material": "Fluid"}, "time": time, "turbulence": "laminar",
                        "gravity": null, "initial": {"type": "uniform", "velocity": [1.0, 0.0, 0.0]}}),
        material: json!({"name": "Fluid", "density": 1.2, "viscosity": 1.8e-3, "thermal": {"specific_heat": 1005.0, "conductivity": 2.5, "expansion": 3.4e-3}}),
        inlet: json!({"name": "Inflow", "surfaces": ["inlet"], "type": "inlet", "speed": 1.0, "direction": [1.0, 0.0, 0.0]}),
        outlet: json!({"name": "Outflow", "surfaces": ["outlet"], "type": "outlet", "pressure": 0.0}),
        ceiling: json!({"name": "Ceiling", "surfaces": ["ceiling"], "type": "wall"}),
    }
}

fn setup(plain: Channel, x: &Extra) -> Setup {
    let Channel { mut physics, mut material, mut inlet, mut outlet, ceiling } = plain;
    let mut floor = json!({"name": "Floor", "surfaces": [FLOOR], "type": "wall"});
    for (object, extra) in [(&mut physics, &x.physics), (&mut material, &x.material), (&mut inlet, &x.inlet), (&mut outlet, &x.outlet), (&mut floor, &x.floor)] {
        merge(object, extra);
    }
    let mut region = json!({"name": "Channel", "physics": "Flow",
                            "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                            "boundaries": [inlet, outlet, floor, ceiling, {"name": "Sides", "surfaces": ["sides"], "type": "symmetry"}]});
    merge(&mut region, &x.region);
    let mut case = json!({"materials": [material], "physics": [physics], "regions": [region]});
    if x.plate {
        case["parts"] = json!([{"name": "Plate", "file": "plate.stl", "scale": 1.0, "surfaces": ["top", "back"]}]);
    }
    let mut s: Setup = serde_json::from_value(case).unwrap();
    s.resolve();
    for e in &x.edits {
        s.apply(e.clone()).unwrap();
    }
    // the speed and the temperature that follow the table "Day"
    let day = |name: &str| (name == "Day").then(day);
    for b in s.regions.0.iter_mut().flat_map(|r| r.boundaries.0.iter_mut()) {
        b.bake_tables(&day).unwrap();
    }
    s
}

/// A table in time: a speed that grows and a floor that gets warmer.
fn day() -> Table {
    let mut t = Table::extracted("Day", vec![], vec![]);
    t.extract = None;
    t.columns = ["t", "U", "T"].iter().map(|c| TableColumn { name: c.to_string(), unit: String::new() }).collect();
    t.rows = std::sync::Arc::new(vec![vec![0.0, 0.8, 300.0], vec![0.09, 1.0, 340.0], vec![1.0, 2.0, 400.0]]);
    t
}

/// The fields a solver shows, in the cells and on the boundary.
fn shown(f: &dyn FieldSource) -> Vec<(String, Vec<f64>)> {
    let cells = f.names(0).into_iter().filter_map(|i| Some((i.name.clone(), f.cell_values(0, &i.name)?.to_vec())));
    let faces = f.boundary_names(0).into_iter().filter_map(|i| Some((format!("{} on the boundary", i.name), f.boundary_values(0, &i.name)?.to_vec())));
    cells.chain(faces).collect()
}

/// What differs between two runs: the field, the largest difference and the field's largest value.
type Found = Vec<(String, f64, f64)>;

/// Four steps of `a`, a restart file, and three more steps of `a` and of a new solver that starts from the file:
/// what differs between the two in the end. `dt` and `inner`: the time step and the most iterations in it.
fn compare<S: Solver>(mut a: S, make: impl Fn() -> Result<S, String>, (dt, inner): (f64, usize), state: impl Fn(&S) -> Vec<(String, Vec<f64>)>) -> Result<Found, String> {
    let go = |s: &mut S, n: usize| (0..n).try_for_each(|_| step_coupled(s, &mut [], dt, inner, 0.0).map(|_| ()).map_err(|e| format!("{e:?}")));
    go(&mut a, 4)?;
    let mut w = Writer::new();
    a.save(&mut w);
    let mut b = make()?;
    b.load(&mut Reader::new(w.finish()).unwrap()).map_err(|e| format!("{e:?}"))?;
    go(&mut a, 3)?;
    go(&mut b, 3)?;
    let worst = |x: &[f64], y: &[f64]| x.iter().zip(y).filter(|(p, q)| p.to_bits() != q.to_bits()).map(|(p, q)| (p - q).abs().max(f64::MIN_POSITIVE)).fold(0.0, f64::max);
    let size = |x: &[f64]| x.iter().filter(|v| v.is_finite()).fold(0.0, |m: f64, v| m.max(v.abs()));
    Ok(state(&a).iter().zip(state(&b)).map(|((n, p), (_, q))| (n.clone(), worst(p, &q), size(p))).filter(|d| d.1 != 0.0).collect())
}

/// Compare the runs `runs`, each on a thread of its own, and fail with the ones that do not go on as they were.
fn all_go_on<X: Sync>(runs: &[(String, X)], difference: impl Fn(&X) -> Result<Found, String> + Sync) {
    let found: Vec<String> = std::thread::scope(|scope| {
        let difference = &difference;
        let handles: Vec<_> = runs
            .iter()
            .map(|(name, x)| {
                let run = scope.spawn(move || {
                    // the multigrid solver is built anew after a restart, and its last digits with it
                    fluidcraft_fv::solve::set_sym_solver(fluidcraft_fv::solve::SymSolver::Dic);
                    difference(x)
                });
                (name, run)
            })
            .collect();
        handles
            .into_iter()
            .filter_map(|(name, run)| match run.join() {
                Ok(Ok(d)) if d.is_empty() => None,
                Ok(Ok(d)) => Some(format!("{name}: {d:?}")),
                Ok(Err(e)) => Some(format!("{name}: {e}")),
                Err(_) => Some(format!("{name}: panicked")),
            })
            .collect()
    });
    assert!(found.is_empty(), "{} of {} runs do not go on as they were:\n{}", found.len(), runs.len(), found.join("\n"));
}

/// [`compare`] for the pressure-based solver with what `x` adds, `time` "steady" or "transient".
fn difference(time: &str, x: &Extra) -> Result<Found, String> {
    let setup = setup(air(time), x);
    let make = || {
        FvSolver::with_solids(
            &setup,
            "Channel",
            mesh(if x.straight { 0.0 } else { 0.2 }),
            if x.plate { SolidMeshes::Ready(vec![("Plate".into(), plate())]) } else { SolidMeshes::FromFluidMesh },
        )
        .map_err(|e| format!("{e:?}"))
    };
    let mut a = make()?;
    if time != "steady" {
        // something that moves
        let centres = a.flow.m.mesh.cell_centres().to_vec();
        for (u, x) in a.flow.u[1].cells.iter_mut().zip(&centres) {
            *u += 0.2 * (6.0 * x[0]).sin() * (12.0 * x[2]).cos();
        }
    }
    compare(a, make, if time == "steady" { (1.0, 1) } else { (0.02, 4) }, |s| {
        let mut v = shown(s);
        v.extend(s.cht().iter().flat_map(|c| &c.solids).map(|solid| ("the plate's temperature".into(), solid.t.cells.clone())));
        v.push(("flux".into(), s.flow.flux.clone()));
        v
    })
}

fn kinds() -> Vec<(&'static str, Extra)> {
    let phys = |physics: Value| Extra { physics, ..Default::default() };
    let hot = json!({"thermal": {"type": "temperature", "value": 400.0}});
    let warm = |physics: Value| {
        let mut p = json!({"energy": {"initial_temperature": 293.15}});
        merge(&mut p, &physics);
        Extra { physics: p, floor: hot.clone(), ..Default::default() }
    };
    let in_time = |x: Extra| Extra { only_in_time: true, ..x };
    let zone = |shape: Value, model: Value| Extra { region: json!({"zones": [{"name": "Zone", "shape": shape, "model": model}]}), ..Default::default() };
    let boxed = json!({"type": "box", "min": [0.6, 0.0, 0.0], "max": [1.2, 0.3, 0.5]});
    let duct = json!({"type": "cylinder", "centre": [1.0, 0.25, 0.25], "axis": [1.0, 0.0, 0.0], "radius": 0.24, "length": 0.4});
    let down = json!([0.0, -9.81, 0.0]);
    let polynomial = |coefficients: [f64; 2]| json!({"method": "polynomial", "coefficients": coefficients, "t_min": 250.0, "t_max": 500.0});
    let polars = json!([{"name": "Flat", "rows": [{"alpha": -20.0, "cl": -2.0, "cd": 0.01}, {"alpha": 20.0, "cl": 2.0, "cd": 0.01}]}]);
    let blades = json!({"count": 3, "kind": "turbine", "polars": polars, "sections": [{"r": 0.1, "chord": 0.03, "twist": 5.0}, {"r": 1.0, "chord": 0.02, "twist": 0.0}]});
    let floor_film = |more: Value| {
        let mut f = json!({"walls": [{"boundary": "Floor", "initial_thickness": 1e-4}]});
        merge(&mut f, &more);
        f
    };
    let sand = json!({"dispersed": {"type": "particles", "name": "Sand", "density": 2650.0}, "diameter": 1e-4});
    let flame = json!({"density": {"type": "ideal_gas"}, "species": {"carrier": "n2", "components": [{"gas": "ch4", "initial": 0.05}, {"gas": "o2", "initial": 0.2}, {"gas": "co2"}, {"gas": "h2o"}]}});
    let burning = vec![
        SetupEdit::PresetReactions { physics: "Flow".into(), mechanism: "methane_1step".into(), rate: None },
        SetupEdit::SetIgnition {
            physics: "Flow".into(),
            ignition: serde_json::from_value(
                json!({"name": "Spark", "shape": {"type": "box", "min": [0.0, 0.0, 0.0], "max": [0.6, 0.5, 0.5]}, "temperature": 2000.0, "iterations": 5}),
            )
            .unwrap(),
        },
    ];
    let on_a_plate = |x: Extra| Extra {
        plate: true,
        edits: vec![
            SetupEdit::AddSolid { solid: Solid::part("Plate", "Plate", "Copper") },
            SetupEdit::SetSolidMaterial { name: "Plate".into(), material: "Light metal".into(), properties: Some(SolidProperties::new(2000.0, 10.0, 5.0)) },
            SetupEdit::SetSolidHeatSource { name: "Plate".into(), heat_source: Some(HeatSource::Total { value: 200.0 }) },
        ],
        floor: Value::Null,
        ..x
    };
    let driven = |physics: Value| Extra {
        region: json!({"boundaries": [{"name": "Floor", "surfaces": [FLOOR, "ceiling"], "type": "wall"}, {"name": "Sides", "surfaces": ["sides"], "type": "symmetry"}],
                       "periodic": [{"name": "Pair", "side_a": ["inlet"], "side_b": ["outlet"], "transform": {"type": "translation", "offset": [2.0, 0.0, 0.0]},
                                     "drive": {"type": "mass_flow", "mass_flow": 0.5}}]}),
        straight: true,
        ..phys(physics)
    };
    vec![
        ("laminar", phys(json!({}))),
        // turbulence
        ("k-ω SST", phys(json!({"turbulence": "k_omega_sst"}))),
        ("k-ω SST, wall functions", phys(json!({"turbulence": "k_omega_sst", "wall_treatment": "wall_functions"}))),
        ("k-ω SST, transition γ", phys(json!({"turbulence": "k_omega_sst_gamma"}))),
        ("k-ω SST, transition γ-Reθ", phys(json!({"turbulence": "k_omega_sst_gamma_re_theta"}))),
        ("k-ω SST, curvature", phys(json!({"turbulence": "k_omega_sst", "curvature_correction": {}}))),
        ("k-ω SST, quadratic stresses", phys(json!({"turbulence": "k_omega_sst", "qcr": {}}))),
        ("k-ω SST, rough floor", Extra { floor: json!({"roughness": {"type": "sand_grain", "height": 2e-3}}), ..phys(json!({"turbulence": "k_omega_sst"})) }),
        ("Spalart-Allmaras", phys(json!({"turbulence": "spalart_allmaras"}))),
        ("Spalart-Allmaras, curvature", phys(json!({"turbulence": "spalart_allmaras", "curvature_correction": {}}))),
        ("realizable k-ε", phys(json!({"turbulence": "realizable_k_epsilon"}))),
        ("standard k-ε", phys(json!({"turbulence": "standard_k_epsilon"}))),
        ("standard k-ε, Kato-Launder", phys(json!({"turbulence": "standard_k_epsilon", "kato_launder": true}))),
        ("RNG k-ε", phys(json!({"turbulence": "rng_k_epsilon"}))),
        ("elliptic blending k-ε", phys(json!({"turbulence": "elliptic_blending_k_epsilon"}))),
        ("k-ω", phys(json!({"turbulence": "k_omega"}))),
        ("algebraic stresses", phys(json!({"turbulence": "k_omega_earsm"}))),
        ("Reynolds stresses", phys(json!({"turbulence": "ssg_lrr_rsm"}))),
        (
            "wind over a rough ground",
            Extra {
                inlet: json!({"wind": {"reference_height": 0.4, "roughness_length": 1e-3}}),
                floor: json!({"roughness": {"type": "sand_grain", "height": 2e-3}}),
                ..phys(json!({"turbulence": "k_omega_sst"}))
            },
        ),
        ("SAS", in_time(phys(json!({"turbulence": "k_omega_sst_sas"})))),
        ("LES, WALE, with statistics", in_time(phys(json!({"turbulence": "les", "scale_resolving": {"statistics_start": 0.0}})))),
        ("LES, dynamic", in_time(phys(json!({"turbulence": "les", "scale_resolving": {"subgrid": "dynamic_smagorinsky"}})))),
        ("LES, eddies at the inlet", in_time(phys(json!({"turbulence": "les", "scale_resolving": {"synthetic_inflow": true}})))),
        ("DDES", in_time(phys(json!({"turbulence": "des"})))),
        ("DDES on Spalart-Allmaras", in_time(phys(json!({"turbulence": "des", "scale_resolving": {"des_base": "spalart_allmaras"}})))),
        ("IDDES", in_time(phys(json!({"turbulence": "des", "scale_resolving": {"des": "iddes"}})))),
        // heat
        ("heat", warm(json!({}))),
        ("heat, turbulent", warm(json!({"turbulence": "k_omega_sst"}))),
        ("heat, buoyant", warm(json!({"gravity": down, "energy": {"initial_temperature": 293.15, "buoyancy": true}}))),
        ("heat, density of an ideal gas", warm(json!({"gravity": down, "density": {"type": "ideal_gas"}}))),
        ("heat, density of an ideal gas, turbulent", warm(json!({"gravity": down, "density": {"type": "ideal_gas"}, "turbulence": "k_omega_sst"}))),
        ("heat, density of an ideal gas, LES", in_time(warm(json!({"gravity": down, "density": {"type": "ideal_gas"}, "turbulence": "les"})))),
        ("heat, density as a polynomial", warm(json!({"gravity": down, "density": {"type": "polynomial", "coefficients": [2.4, -4e-3]}}))),
        (
            "heat, all properties by laws",
            Extra {
                material: json!({"laws": {"density": polynomial([2.4, -4e-3]), "viscosity": polynomial([1.0e-4, 6e-6]), "conductivity": polynomial([0.5, 7e-3]), "specific_heat": polynomial([900.0, 0.4])}}),
                ..warm(json!({"gravity": down}))
            },
        ),
        ("heat, a given flux", Extra { floor: json!({"thermal": {"type": "heat_flux", "value": 500.0}}), ..warm(json!({})) }),
        ("heat, to the surroundings", Extra { floor: json!({"thermal": {"type": "convection", "htc": 50.0, "ambient": 350.0}}), ..warm(json!({})) }),
        (
            "heat, through a thin wall",
            Extra { floor: json!({"thermal": {"type": "temperature", "value": 400.0}, "thin_wall": {"thickness": 0.004, "conductivity": 0.5}}), ..warm(json!({})) },
        ),
        ("heat, a plate that conducts", on_a_plate(warm(json!({})))),
        ("heat, a plate that conducts, turbulent", on_a_plate(warm(json!({"turbulence": "k_omega_sst"})))),
        ("radiation, P1", warm(json!({"energy": {"initial_temperature": 293.15, "radiation": {"model": "p1", "absorption": 0.5}}}))),
        ("radiation, discrete ordinates", warm(json!({"energy": {"initial_temperature": 293.15, "radiation": {"model": "discrete_ordinates", "order": 4, "absorption": 0.5}}}))),
        ("radiation, surface to surface", warm(json!({"energy": {"initial_temperature": 293.15, "radiation": {"model": "surface_to_surface"}}}))),
        (
            "sun",
            Extra {
                floor: json!({"solar": {"absorptivity": 0.6}, "thermal": {"type": "convection", "htc": 5.0, "ambient": 300.0}}),
                ..warm(json!({"gravity": down, "solar": {"north": [1.0, 0.0, 0.0]}}))
            },
        ),
        (
            "metal that melts",
            in_time(Extra {
                material: json!({"density": 7500.0, "viscosity": 6e-3, "thermal": {"specific_heat": 200.0, "conductivity": 60.0, "expansion": 2.67e-4}, "phase_change": {"solidus": 300.0, "liquidus": 305.0, "latent_heat": 6e3}}),
                ..warm(json!({"gravity": down}))
            }),
        ),
        // what the air carries
        ("a dye", Extra { inlet: json!({"scalars": [{"scalar": "Dye", "value": 1.0}]}), ..phys(json!({"scalars": [{"name": "Dye", "diffusivity": 2e-3, "initial": 0.0}]})) }),
        ("ventilation", warm(json!({"ventilation": {}}))),
        (
            "gases, heavy",
            phys(json!({"gravity": down, "density": {"type": "ideal_gas"},
                        "species": {"components": [{"gas": "CO2"}], "releases": [{"name": "Leak", "gas": "CO2", "mass_flow": 0.02, "start": 0.03, "duration": 0.08, "shape": boxed}]}})),
        ),
        (
            "gases, a little heavy",
            phys(
                json!({"gravity": down, "density": {"type": "boussinesq"}, "species": {"components": [{"gas": "CO2"}], "releases": [{"name": "Leak", "gas": "CO2", "mass_flow": 0.002, "shape": boxed}]}}),
            ),
        ),
        ("a flame", Extra { edits: burning, ..warm(flame) }),
        ("a fire", phys(json!({"gravity": down, "fires": [{"name": "Fire", "shape": boxed, "hrr": {"type": "constant", "hrr": 5000.0}}]}))),
        (
            "sand in water",
            Extra {
                material: json!({"density": 998.0, "viscosity": 1e-3}),
                inlet: json!({"dispersed": {"type": "fraction", "value": 0.01}}),
                ..phys(json!({"gravity": down, "mixture": sand}))
            },
        ),
        (
            "sand in water, turbulent",
            Extra {
                material: json!({"density": 998.0, "viscosity": 1e-3}),
                inlet: json!({"dispersed": {"type": "fraction", "value": 0.01}}),
                ..phys(json!({"gravity": down, "mixture": sand, "turbulence": "k_omega_sst"}))
            },
        ),
        // liquids
        (
            "a liquid that thins when it is stirred",
            Extra { material: json!({"non_newtonian": {"law": "carreau", "zero_shear": 3.0e-3, "infinite_shear": 1.8e-4, "time_constant": 0.5, "index": 0.4}}), ..phys(json!({})) },
        ),
        ("a film on the floor", phys(json!({"gravity": down, "film": floor_film(json!({}))}))),
        ("a film on a warm floor", warm(json!({"gravity": down, "film": floor_film(json!({"heat": {}}))}))),
        ("a film that dries", warm(json!({"gravity": down, "film": floor_film(json!({"evaporation": {}})), "species": {"components": [{"gas": "H2O", "initial": 0.0}]}}))),
        // zones
        ("a porous block", zone(boxed.clone(), json!({"type": "porous", "viscous": [2e4, 2e4, 2e4], "inertial": [4.0, 4.0, 4.0]}))),
        ("a net", zone(boxed.clone(), json!({"type": "net", "twine_diameter": 0.003, "bar_length": 0.025}))),
        ("a fan", zone(duct.clone(), json!({"type": "fan", "curve": [{"flow": 0.0, "pressure_rise": 3.0}, {"flow": 0.4, "pressure_rise": 0.0}]}))),
        ("a propeller disk", zone(duct.clone(), json!({"type": "actuator_disk", "thrust": 0.1, "torque": 0.004}))),
        (
            "a propeller disk on its curve",
            zone(
                duct.clone(),
                json!({"type": "actuator_disk", "mode": "open_water", "rpm": 200.0, "open_water": [{"j": 0.0, "kt": 0.4, "kq": 0.05}, {"j": 1.2, "kt": 0.0, "kq": 0.01}]}),
            ),
        ),
        ("a propeller disk of blade elements", zone(duct.clone(), json!({"type": "actuator_disk", "mode": "blade_element", "rpm": 60.0, "blades": blades}))),
        ("blades as lines", in_time(zone(duct.clone(), json!({"type": "actuator_line", "rpm": 60.0, "blades": blades})))),
        ("a frozen rotor", zone(duct, json!({"type": "rotating", "rpm": 30.0}))),
        // boundaries
        ("a mass flow in", Extra { inlet: json!({"type": "mass_flow_inlet", "mass_flow_rate": 0.3}), ..Default::default() }),
        ("a total pressure in", Extra { inlet: json!({"type": "total_pressure_inlet", "total_pressure": 0.8}), ..Default::default() }),
        ("an outflow", Extra { outlet: json!({"type": "outflow"}), ..Default::default() }),
        ("a mass flow out", Extra { inlet: json!({"type": "total_pressure_inlet", "total_pressure": 0.8}), outlet: json!({"target_mass_flow": 0.3}), ..Default::default() }),
        ("no flow back in", Extra { outlet: json!({"backflow": "prevent"}), ..Default::default() }),
        ("an outlet that is closed", Extra { floor: json!({"type": "outlet", "pressure": 5.0, "backflow": "prevent"}), ..Default::default() }),
        ("an outlet that is closed in part", Extra { floor: json!({"type": "outlet", "pressure": 0.2, "backflow": "prevent"}), ..Default::default() }),
        ("a channel that repeats itself, driven", driven(json!({}))),
        ("a channel that repeats itself, driven, LES", in_time(driven(json!({"turbulence": "les"})))),
        (
            "a speed and a floor that follow a table",
            in_time(Extra {
                inlet: json!({"tables": {"speed": {"name": "Day", "time": "t", "value": "U"}}}),
                floor: json!({"thermal": {"type": "temperature", "value": 300.0}, "tables": {"temperature": {"name": "Day", "time": "t", "value": "T"}}}),
                ..warm(json!({}))
            }),
        ),
        // a gas that compresses
        ("a compressible gas", warm(json!({"equation_of_state": {"type": "ideal_gas"}, "initial": {"type": "uniform", "velocity": [60.0, 0.0, 0.0]}}))),
        (
            "a compressible gas, turbulent",
            warm(json!({"equation_of_state": {"type": "ideal_gas"}, "turbulence": "k_omega_sst", "initial": {"type": "uniform", "velocity": [60.0, 0.0, 0.0]}})),
        ),
    ]
}

#[test]
fn a_run_of_any_physics_goes_on_from_its_restart_file_as_if_it_had_not_stopped() {
    let runs: Vec<(String, (&str, Extra))> = kinds()
        .into_iter()
        .flat_map(|(name, x)| {
            ["steady", "transient"].into_iter().filter(|t| !(x.only_in_time && *t == "steady")).map(|t| (format!("{name}, {t}"), (t, x.clone()))).collect::<Vec<_>>()
        })
        .collect();
    all_go_on(&runs, |(time, x)| difference(time, x));
}

/// Water 0.3 m deep that flows under air through the channel: the free-surface solver.
fn water_under_air() -> Channel {
    Channel {
        physics: json!({"name": "Flow", "phases": {"type": "free_surface", "liquid": "Fluid", "gas": "Air"}, "time": "transient", "turbulence": "laminar",
                        "gravity": [0.0, -9.81, 0.0], "initial": {"type": "calm_water", "level": 0.3}}),
        material: json!({"name": "Fluid", "density": 1000.0, "viscosity": 1e-3, "thermal": {"specific_heat": 4180.0, "conductivity": 0.6, "expansion": 2e-4}}),
        inlet: json!({"name": "Inflow", "surfaces": ["inlet"], "type": "inlet", "speed": 0.5, "direction": [1.0, 0.0, 0.0]}),
        outlet: json!({"name": "Outflow", "surfaces": ["outlet"], "type": "calm_sea", "level": 0.3, "pressure": 0.0}),
        ceiling: json!({"name": "Ceiling", "surfaces": ["ceiling"], "type": "outlet", "pressure": 0.0}),
    }
}

fn free_surface_kinds() -> Vec<(&'static str, Extra)> {
    let phys = |physics: Value| Extra { physics, ..Default::default() };
    let hot = json!({"thermal": {"type": "temperature", "value": 340.0}});
    let warm = |physics: Value| {
        let mut p = json!({"energy": {"initial_temperature": 293.15}});
        merge(&mut p, &physics);
        Extra { physics: p, floor: hot.clone(), ..Default::default() }
    };
    let zone = |shape: Value, model: Value| Extra { region: json!({"zones": [{"name": "Zone", "shape": shape, "model": model}]}), ..Default::default() };
    let boxed = json!({"type": "box", "min": [0.6, 0.0, 0.0], "max": [1.2, 0.3, 0.5]});
    let duct = json!({"type": "cylinder", "centre": [1.0, 0.15, 0.25], "axis": [1.0, 0.0, 0.0], "radius": 0.14, "length": 0.4});
    let cavitating = |model: &str| Extra {
        inlet: json!({"speed": 8.0}),
        outlet: json!({"type": "outlet"}),
        ..phys(json!({"phases": {"type": "free_surface", "liquid": "Water", "gas": "Water vapour"}, "gravity": null, "initial": {"type": "uniform", "velocity": [8.0, 0.0, 0.0]},
                      "cavitation": {"model": {"type": model}, "reference_pressure": 2360.0}}))
    };
    let waves = json!({"wave": {"kind": "regular", "height": 0.04, "period": 0.8}});
    let polynomial = |coefficients: [f64; 2]| json!({"method": "polynomial", "coefficients": coefficients, "t_min": 250.0, "t_max": 500.0});
    vec![
        ("water under air", phys(json!({}))),
        ("the whole viscous stress", phys(json!({"full_viscous_stress": true}))),
        ("surface tension", Extra { floor: json!({"contact_angle": 60.0}), ..phys(json!({"surface_tension": {"coefficient": 0.07}})) }),
        (
            "three fluids",
            Extra {
                edits: vec![
                    SetupEdit::AddMaterial { material: serde_json::from_value(json!({"name": "Oil", "density": 850.0, "viscosity": 0.05})).unwrap() },
                    SetupEdit::SetMultiphase { physics: "Flow".into(), multiphase: Some(Multiphase::layer("Oil", 0.2, 0.3)), liquid: None, gas: None },
                ],
                ..phys(json!({"initial": {"type": "calm_water", "level": 0.2}}))
            },
        ),
        (
            "waves",
            Extra {
                inlet: json!({"type": "wave_inlet", "damping": {"length": 0.5, "strength": 5.0}}),
                outlet: json!({"damping": {"length": 0.5, "strength": 5.0}}),
                ..phys(json!({"waves": waves}))
            },
        ),
        // turbulence
        ("k-ω SST", phys(json!({"turbulence": "k_omega_sst"}))),
        ("k-ω SST, damped at the surface", phys(json!({"turbulence": "k_omega_sst", "free_surface_turbulence": {"interface_damping": {}}}))),
        ("k-ω SST, curvature", phys(json!({"turbulence": "k_omega_sst", "curvature_correction": {}}))),
        ("k-ω SST, a rough floor", Extra { floor: json!({"roughness": {"type": "sand_grain", "height": 2e-3}}), ..phys(json!({"turbulence": "k_omega_sst"})) }),
        ("Spalart-Allmaras", phys(json!({"turbulence": "spalart_allmaras"}))),
        ("realizable k-ε", phys(json!({"turbulence": "realizable_k_epsilon"}))),
        ("standard k-ε", phys(json!({"turbulence": "standard_k_epsilon"}))),
        ("RNG k-ε", phys(json!({"turbulence": "rng_k_epsilon"}))),
        ("k-ω", phys(json!({"turbulence": "k_omega"}))),
        ("SAS", phys(json!({"turbulence": "k_omega_sst_sas"}))),
        ("LES, WALE, with statistics", phys(json!({"turbulence": "les", "scale_resolving": {"statistics_start": 0.0}}))),
        ("LES, dynamic", phys(json!({"turbulence": "les", "scale_resolving": {"subgrid": "dynamic_smagorinsky"}}))),
        ("LES, eddies at the inlet", phys(json!({"turbulence": "les", "scale_resolving": {"synthetic_inflow": true}}))),
        ("DDES", phys(json!({"turbulence": "des"}))),
        ("DDES on Spalart-Allmaras", phys(json!({"turbulence": "des", "scale_resolving": {"des_base": "spalart_allmaras"}}))),
        ("IDDES", phys(json!({"turbulence": "des", "scale_resolving": {"des": "iddes"}}))),
        // heat and change of phase
        ("heat", warm(json!({}))),
        ("heat, turbulent", warm(json!({"turbulence": "k_omega_sst"}))),
        (
            "heat, properties by laws",
            Extra {
                material: json!({"laws": {"viscosity": polynomial([4e-3, -9e-6]), "conductivity": polynomial([0.1, 1.7e-3]), "specific_heat": polynomial([4000.0, 0.6])}}),
                ..warm(json!({"turbulence": "k_omega_sst"}))
            },
        ),
        (
            "boiling",
            Extra {
                floor: json!({"thermal": {"type": "temperature", "value": 390.0}}),
                ..phys(
                    json!({"phases": {"type": "free_surface", "liquid": "Water at 100 °C", "gas": "Steam at 100 °C"}, "energy": {"initial_temperature": 378.0}, "evaporation": {}}),
                )
            },
        ),
        ("cavitation, Schnerr-Sauer", cavitating("schnerr_sauer")),
        ("cavitation, Zwart", cavitating("zwart")),
        ("cavitation, Kunz, turbulent", {
            let mut x = cavitating("kunz");
            x.physics["turbulence"] = json!("k_omega_sst");
            x.physics["cavitation"]["reference_length"] = json!(0.5);
            x
        }),
        // zones
        ("a porous block", zone(boxed.clone(), json!({"type": "porous", "viscous": [2e6, 2e6, 2e6], "inertial": [4.0, 4.0, 4.0]}))),
        ("a net", zone(boxed, json!({"type": "net", "twine_diameter": 0.003, "bar_length": 0.025}))),
        ("a fan", zone(duct.clone(), json!({"type": "fan", "curve": [{"flow": 0.0, "pressure_rise": 300.0}, {"flow": 0.2, "pressure_rise": 0.0}]}))),
        ("a propeller disk", zone(duct.clone(), json!({"type": "actuator_disk", "thrust": 20.0, "torque": 0.4}))),
        (
            "a propeller disk on its curve",
            zone(
                duct.clone(),
                json!({"type": "actuator_disk", "mode": "open_water", "rpm": 300.0, "open_water": [{"j": 0.0, "kt": 0.4, "kq": 0.05}, {"j": 1.2, "kt": 0.0, "kq": 0.01}]}),
            ),
        ),
        ("a frozen rotor", zone(duct.clone(), json!({"type": "rotating", "rpm": 30.0}))),
        (
            "a frozen rotor, curvature",
            Extra { physics: json!({"turbulence": "spalart_allmaras", "curvature_correction": {}}), ..zone(duct, json!({"type": "rotating", "rpm": 30.0})) },
        ),
    ]
}

#[test]
fn a_run_with_a_free_surface_goes_on_from_its_restart_file_as_if_it_had_not_stopped() {
    let runs: Vec<(String, Extra)> = free_surface_kinds().into_iter().map(|(name, x)| (name.into(), x)).collect();
    all_go_on(&runs, |x| {
        let mut setup = setup(water_under_air(), x);
        setup.refresh_auto();
        let make = || free_surface_run(&setup, "Channel", mesh(0.0)).map(|(run, _)| run).map_err(|e| format!("{e:?}"));
        let mut a = make()?;
        // something that moves
        let across = |x: [f64; 3]| 0.2 * (6.0 * x[0]).sin() * (12.0 * x[2]).cos();
        let u0 = a.solver.u[0].cells[0];
        a.solver.set_velocity(|x| [u0, across(x), 0.0]);
        compare(a, make, (0.01, 2), |s| {
            let mut v = shown(s.fields());
            v.push(("flux".into(), s.solver.flux.clone()));
            v
        })
    });
}

/// Water with 2 % of air bubbles that flows through the channel, the ceiling lets the bubbles out: the two-fluid solver.
fn bubbles_in_water() -> Channel {
    Channel {
        physics: json!({"name": "Flow", "phases": {"type": "single", "material": "Fluid"}, "time": "transient", "turbulence": "laminar",
                        "gravity": [0.0, -9.81, 0.0], "initial": {"type": "uniform", "velocity": [0.3, 0.0, 0.0]}, "eulerian": {"phases": [bubbles(json!({}))]}}),
        material: json!({"name": "Fluid", "density": 1000.0, "viscosity": 1e-3, "thermal": {"specific_heat": 4180.0, "conductivity": 0.6, "expansion": 2e-4}}),
        inlet: json!({"name": "Inflow", "surfaces": ["inlet"], "type": "inlet", "speed": 0.3, "direction": [1.0, 0.0, 0.0],
                      "eulerian": {"type": "inflow", "phases": [{"phase": "Air", "fraction": 0.05}]}}),
        outlet: json!({"name": "Outflow", "surfaces": ["outlet"], "type": "outlet", "pressure": 0.0}),
        ceiling: json!({"name": "Ceiling", "surfaces": ["ceiling"], "type": "wall", "slip": true, "eulerian": {"type": "degassing"}}),
    }
}

/// Air bubbles of 3 mm with what `more` adds to the phase.
fn bubbles(more: Value) -> Value {
    let mut b = json!({"name": "Air", "material": {"type": "bubbles", "gas": "air"}, "diameter": 0.003, "initial": 0.02});
    merge(&mut b, &more);
    b
}

fn two_fluid_kinds() -> Vec<(&'static str, Extra)> {
    let phys = |physics: Value| Extra { physics, ..Default::default() };
    let hot = json!({"thermal": {"type": "temperature", "value": 340.0}});
    let sand = |more: Value| {
        let mut p = json!({"eulerian": {"phases": [{"name": "Sand", "material": {"type": "particles", "name": "Sand", "density": 2650.0}, "diameter": 2e-4, "initial": 0.1,
                                                    "thermal": {"specific_heat": 800.0, "conductivity": 1.4, "expansion": 0.0}}]}});
        merge(&mut p, &more);
        Extra { inlet: json!({"eulerian": {"type": "inflow", "phases": [{"phase": "Sand", "fraction": 0.1}]}}), ..phys(p) }
    };
    vec![
        ("bubbles", phys(json!({}))),
        ("bubbles, k-ω SST", phys(json!({"turbulence": "k_omega_sst"}))),
        ("bubbles, k-ω", phys(json!({"turbulence": "k_omega"}))),
        ("bubbles, realizable k-ε", phys(json!({"turbulence": "realizable_k_epsilon"}))),
        ("bubbles, standard k-ε", phys(json!({"turbulence": "standard_k_epsilon"}))),
        ("bubbles, RNG k-ε", phys(json!({"turbulence": "rng_k_epsilon"}))),
        ("bubbles that split and join", phys(json!({"turbulence": "k_omega_sst", "eulerian": {"phases": [bubbles(json!({}))], "population": {"classes": 6}}}))),
        ("bubbles that grow as they rise", phys(json!({"eulerian": {"phases": [bubbles(json!({}))], "gas_expansion": true}}))),
        (
            "bubbles that grow and are heated",
            Extra {
                floor: hot.clone(),
                ..phys(json!({"energy": {"initial_temperature": 293.15}, "eulerian": {"phases": [bubbles(json!({"temperature": 320.0}))], "gas_expansion": true}}))
            },
        ),
        ("sand", sand(json!({}))),
        ("sand, k-ω SST", sand(json!({"turbulence": "k_omega_sst"}))),
        ("sand, heated", Extra { floor: hot, ..sand(json!({"energy": {"initial_temperature": 293.15}})) }),
    ]
}

#[test]
fn a_run_with_two_fluids_goes_on_from_its_restart_file_as_if_it_had_not_stopped() {
    let runs: Vec<(String, Extra)> = two_fluid_kinds().into_iter().map(|(name, x)| (name.into(), x)).collect();
    all_go_on(&runs, |x| {
        let mut setup = setup(bubbles_in_water(), x);
        setup.refresh_auto();
        let make = || eulerian_run(&setup, "Channel", mesh(0.0)).map(|(run, _)| run).map_err(|e| format!("{e:?}"));
        compare(make()?, make, (0.01, 1), |s| shown(s.fields()))
    });
}

/// Air at Mach 0.4 through the channel: the density-based solver.
fn fast_air(time: &str) -> Channel {
    Channel {
        physics: json!({"name": "Flow", "phases": {"type": "single", "material": "Fluid"}, "time": time, "turbulence": "inviscid", "gravity": null,
                        "equation_of_state": {"type": "ideal_gas"}, "initial": {"type": "uniform", "velocity": [130.0, 0.0, 0.0]}}),
        material: json!({"name": "Fluid", "density": 1.2, "viscosity": 1.8e-3, "thermal": {"specific_heat": 1005.0, "conductivity": 2.5, "expansion": 3.4e-3}}),
        inlet: json!({"name": "Inflow", "surfaces": ["inlet"], "type": "free_stream", "mach": 0.4, "direction": [1.0, 0.0, 0.0], "pressure": 0.0, "temperature": 293.15}),
        outlet: json!({"name": "Outflow", "surfaces": ["outlet"], "type": "outlet", "pressure": 0.0}),
        ceiling: json!({"name": "Ceiling", "surfaces": ["ceiling"], "type": "wall"}),
    }
}

#[test]
fn a_density_based_run_goes_on_from_its_restart_file_as_if_it_had_not_stopped() {
    let phys = |physics: Value| Extra { physics, ..Default::default() };
    let hot = json!({"thermal": {"type": "temperature", "value": 400.0}});
    let kinds = [
        ("inviscid", phys(json!({}))),
        ("laminar", phys(json!({"turbulence": "laminar"}))),
        ("laminar, a hot floor", Extra { floor: hot.clone(), ..phys(json!({"turbulence": "laminar", "energy": {"initial_temperature": 293.15}})) }),
        ("k-ω SST", phys(json!({"turbulence": "k_omega_sst"}))),
        ("k-ω SST, a hot floor", Extra { floor: hot, ..phys(json!({"turbulence": "k_omega_sst", "energy": {"initial_temperature": 293.15}})) }),
        ("a total pressure in", Extra { inlet: json!({"type": "total_pressure_inlet", "total_pressure": 1e4}), ..phys(json!({})) }),
        ("an outflow", Extra { outlet: json!({"type": "outflow"}), ..phys(json!({})) }),
    ];
    let schemes = [FluxScheme::Hllc, FluxScheme::Hlle, FluxScheme::Rusanov, FluxScheme::AusmPlusUp];
    let runs: Vec<(String, (&str, FluxScheme, Extra))> = kinds
        .iter()
        .flat_map(|(name, x)| ["steady", "transient"].into_iter().flat_map(move |time| schemes.into_iter().map(move |f| (format!("{name}, {time}, {f:?}"), (time, f, x.clone())))))
        .collect();
    all_go_on(&runs, |(time, flux, x)| {
        let mut setup = setup(fast_air(time), x);
        setup.refresh_auto();
        let make = || {
            let mut s = GasSolver::from_setup(&setup, "Channel", mesh(0.2), *flux).map_err(|e| format!("{e:?}"))?;
            // the limiter takes over in the middle of the steps
            s.first_order = 3;
            Ok(s)
        };
        let mut a = make()?;
        // something that moves
        let gas = a.euler.gas;
        a.euler.set_state(|x| {
            let p = 101325.0 * (1.0 + 0.2 * (3.0 * x[0]).sin() * (6.0 * x[1]).cos());
            Prim { rho: gas.density(p, 293.15 + 20.0 * x[2]), u: [130.0, 10.0 * (6.0 * x[0]).sin(), 0.0], p }
        });
        compare(a, make, (2e-4, 1), |s| {
            let mut v = shown(s.fields());
            v.push(("conserved".into(), s.euler.cons.iter().flatten().copied().collect()));
            v
        })
    });
}
