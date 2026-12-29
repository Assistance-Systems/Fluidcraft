// SPDX-License-Identifier: AGPL-3.0-or-later
//! A slice of a ring whose two cut sides are joined as a rotational periodic pair gives what the whole ring gives,
//! cell by cell: every vector and every tensor that one cell takes from the cell across the pair has to be turned into
//! its own frame.
//!
//! The ring lies round the z axis between a round hub that turns and a shroud with four waves, and air goes through it
//! along z: a flow that turns and is not the same all the way round, but four times the same. The cells' sides are
//! twisted, so that no line between two centres goes straight through the pair. The slice is a quarter of the ring.
//!
//! In 0.13.0 all of these 33 kinds of physics differed beside the pair, by a share of the field's largest value of 1.8 %
//! in the shear on the walls of a laminar flow, 2.3 % in the velocity through a frozen rotor, 12 % in how fast sand sinks
//! through water and 400 % in the coefficient of the dynamic subgrid model. Not here, because they still do: the Reynolds
//! stress model (the check warns of it), radiation along directions and from surface to surface, a liquid film and
//! particles. A compressible gas is refused with such a pair.

use fluidcraft_case::field::MeshView;
use fluidcraft_case::numerics::FvNumerics;
use fluidcraft_case::setup::Setup;
use fluidcraft_case::solver::{step_coupled, Solver};
use fluidcraft_fv::solver::FvSolver;
use fluidcraft_fv::turbulence::ScaleResolvingSettings;
use fluidcraft_mesh::block::hex_faces;
use fluidcraft_mesh::build::{build, PatchSpec};
use fluidcraft_mesh::{PatchKind, PolyMesh};
use serde_json::{json, Value};
use std::collections::HashMap;
use std::f64::consts::FRAC_PI_2;
use std::sync::atomic::{AtomicUsize, Ordering};

/// Cells from the hub to the shroud, round a quarter of the ring, and along it.
const CELLS: [usize; 3] = [5, 6, 5];

/// The ring's first `quarters` quarters; four are the whole ring, whose first and last cells meet.
fn ring(quarters: usize) -> PolyMesh {
    let [nr, nq, nz] = CELLS;
    let nt = nq * quarters;
    let whole = quarters == 4;
    let round = if whole { nt } else { nt + 1 };
    let id = |i: usize, j: usize, k: usize| i + (nr + 1) * (j % round + round * k);
    let mut points = Vec::new();
    for k in 0..=nz {
        for j in 0..round {
            for i in 0..=nr {
                let (s, z) = (i as f64 / nr as f64, k as f64 / nz as f64);
                let cut = 0.3 + FRAC_PI_2 * j as f64 / nq as f64;
                let angle = cut + 0.4 * z + 0.2 * s;
                let r = 0.5 + s * (0.5 + 0.06 * (4.0 * angle).cos());
                points.push([r * angle.cos(), r * angle.sin(), z]);
            }
        }
    }
    let mut cells = Vec::new();
    for k in 0..nz {
        for j in 0..nt {
            for i in 0..nr {
                let c = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)].map(|(a, b, c)| id(i + a, j + b, k + c));
                cells.push(hex_faces(&c));
            }
        }
    }
    let specs =
        [("hub", PatchKind::Wall), ("shroud", PatchKind::Wall), ("inlet", PatchKind::Patch), ("outlet", PatchKind::Patch), ("first", PatchKind::Patch), ("last", PatchKind::Patch)];
    let specs = specs.map(|(name, kind)| PatchSpec::new(name, kind));
    build(points, &cells, &specs[..if whole { 4 } else { 6 }], |face, _| {
        // the point's place in the ring from its number: how far out, how far round, how far along
        let all = |on: &dyn Fn([usize; 3]) -> bool| face.iter().all(|&p| on([p % (nr + 1), p / (nr + 1) % round, p / (nr + 1) / round]));
        [all(&|q| q[0] == 0), all(&|q| q[0] == nr), all(&|q| q[2] == 0), all(&|q| q[2] == nz), all(&|q| q[1] == 0)].iter().position(|&on| on).unwrap_or(5)
    })
    .unwrap()
}

/// What a kind of run has beside the laminar air of the plain ring, merged into each object.
#[derive(Clone, Default)]
struct Extra {
    physics: Value,
    material: Value,
    inlet: Value,
    hub: Value,
    region: Value,
    numerics: FvNumerics,
}

fn merge(into: &mut Value, more: &Value) {
    for (k, v) in more.as_object().into_iter().flatten() {
        into[k] = v.clone();
    }
}

fn setup(time: &str, x: &Extra, joined: bool) -> Setup {
    let mut physics = json!({"name": "Flow", "phases": {"type": "single", "material": "Fluid"}, "time": time, "turbulence": "laminar",
                             "gravity": null, "initial": {"type": "uniform", "velocity": [0.0, 0.0, 1.0]}});
    let mut material = json!({"name": "Fluid", "density": 1.2, "viscosity": 6e-3, "thermal": {"specific_heat": 1005.0, "conductivity": 60.0, "expansion": 3.4e-3}});
    let mut inlet = json!({"name": "Inflow", "surfaces": ["inlet"], "type": "inlet", "speed": 1.0, "direction": [0.0, 0.0, 1.0]});
    let mut hub = json!({"name": "Hub", "surfaces": ["hub"], "type": "wall", "motion": {"type": "rotating", "rpm": 20.0, "origin": [0.0, 0.0, 0.0], "axis": [0.0, 0.0, 1.0]}});
    for (object, extra) in [(&mut physics, &x.physics), (&mut material, &x.material), (&mut inlet, &x.inlet), (&mut hub, &x.hub)] {
        merge(object, extra);
    }
    let mut region = json!({"name": "Ring", "physics": "Flow",
                            "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                            "boundaries": [inlet, hub, {"name": "Outflow", "surfaces": ["outlet"], "type": "outlet", "pressure": 0.0}, {"name": "Shroud", "surfaces": ["shroud"], "type": "wall"}]});
    if joined {
        region["periodic"] = json!([{"name": "Cut", "side_a": ["first"], "side_b": ["last"], "transform": {"type": "rotation", "axis": [0.0, 0.0, 1.0]}}]);
    }
    merge(&mut region, &x.region);
    let mut s: Setup = serde_json::from_value(json!({"materials": [material], "physics": [physics], "regions": [region]})).unwrap();
    s.resolve();
    s
}

/// The fields a solver shows, with where each of their values is.
type Shown = Vec<(String, HashMap<[i64; 3], Vec<f64>>)>;

fn shown(s: &FvSolver) -> Shown {
    let f = s.fields();
    let MeshView::Poly { mesh, .. } = f.mesh_view(0) else { panic!("a polyhedral mesh") };
    let place = |x: &[f64; 3]| x.map(|v| (v * 1e7).round() as i64);
    let at = |centres: &[[f64; 3]], v: &[f64]| centres.iter().zip(v.chunks(v.len() / centres.len())).map(|(x, v)| (place(x), v.to_vec())).collect();
    let cells = f.names(0).into_iter().filter_map(|i| Some((i.name.clone(), at(mesh.cell_centres(), &f.cell_values(0, &i.name)?))));
    let faces = &mesh.face_centres()[mesh.n_internal_faces()..];
    let sides = f.boundary_names(0).into_iter().filter_map(|i| Some((format!("{} on the boundary", i.name), at(faces, &f.boundary_values(0, &i.name)?))));
    cells.chain(sides).collect()
}

/// The run on the ring's first `quarters` quarters, brought to rest (`time` "steady"), or a few steps in time.
fn run(time: &str, x: &Extra, quarters: usize) -> Shown {
    let mut s = FvSolver::new(&setup(time, x, quarters < 4), "Ring", ring(quarters)).unwrap();
    let (steps, dt, inner) = if time == "steady" { (800, 1.0, 1) } else { (4, 0.05, 120) };
    s.set_numerics(&x.numerics);
    s.set_inner_tolerance(1e-11);
    if let Some(t) = s.flow.turbulence.as_mut() {
        // the hybrid scheme's floor goes by the length of the box round the walls, which is another one for the slice
        t.model.configure(&ScaleResolvingSettings { constant: None, time_scale: Some(1.0) });
    }
    for _ in 0..steps {
        step_coupled(&mut s, &mut [], dt, inner, 0.0).unwrap();
    }
    assert!(s.flow.u.iter().all(|u| u.cells.iter().all(|v| v.is_finite())), "the run was lost");
    shown(&s)
}

/// The largest difference between the slice and the ring in every field, as a share of the field's largest value. A field of
/// the walls has no value (NaN) in the other cells, in both of them; one that only the slice or only the ring has counts as NaN.
fn differences(time: &str, x: &Extra) -> Vec<(String, f64)> {
    let (part, whole) = (run(time, x, 1), run(time, x, 4));
    let differences = part.iter().zip(&whole).map(|((name, a), (other, b))| {
        assert_eq!(name, other);
        let size = b.values().flatten().filter(|v| v.is_finite()).fold(1e-300, |m: f64, v| m.max(v.abs()));
        let apart = |v: f64, w: f64| if v.is_nan() && w.is_nan() { 0.0 } else { (v - w).abs() };
        // the ring has all the slice's places but the two sides of the pair
        let both: Vec<_> = a.iter().filter_map(|(x, v)| Some((v, b.get(x)?))).collect();
        assert_eq!(a.len() - both.len(), if name.ends_with("boundary") { 2 * CELLS[0] * CELLS[2] } else { 0 }, "{name}");
        let worst = both.iter().flat_map(|(v, w)| v.iter().zip(*w).map(|(v, w)| apart(*v, *w))).max_by(f64::total_cmp).unwrap();
        (name.clone(), worst / size)
    });
    differences.collect()
}

fn kinds() -> Vec<(&'static str, &'static str, Extra)> {
    let phys = |physics: Value| Extra { physics, ..Default::default() };
    let warm = |physics: Value| {
        let mut p = json!({"energy": {"initial_temperature": 293.15}});
        merge(&mut p, &physics);
        Extra { physics: p, hub: json!({"thermal": {"type": "temperature", "value": 400.0}}), ..Default::default() }
    };
    let down = json!([0.0, 0.0, -9.81]);
    let limited = FvNumerics { start_iterations: Some(1_000_000), ..Default::default() };
    let polynomial = |coefficients: [f64; 2]| json!({"method": "polynomial", "coefficients": coefficients, "t_min": 250.0, "t_max": 500.0});
    let zone = |shape: Value, model: Value| Extra { region: json!({"zones": [{"name": "Zone", "shape": shape, "model": model}]}), ..Default::default() };
    let disc = json!({"type": "cylinder", "centre": [0.0, 0.0, 0.5], "axis": [0.0, 0.0, 1.0], "radius": 2.0, "length": 0.45});
    let sand = json!({"dispersed": {"type": "particles", "name": "Sand", "density": 2650.0}, "diameter": 2e-4});
    let water = |physics: Value| Extra { material: json!({"density": 998.0, "viscosity": 5.0}), inlet: json!({"dispersed": {"type": "fraction", "value": 0.05}}), ..phys(physics) };
    vec![
        ("laminar", "steady", phys(json!({}))),
        ("laminar, in time", "transient", phys(json!({}))),
        ("laminar, slopes limited as on tetrahedra", "steady", Extra { numerics: limited, ..phys(json!({})) }),
        ("k-ω SST", "steady", phys(json!({"turbulence": "k_omega_sst"}))),
        ("k-ω SST, wall functions", "steady", phys(json!({"turbulence": "k_omega_sst", "wall_treatment": "wall_functions"}))),
        ("k-ω SST, transition γ", "steady", phys(json!({"turbulence": "k_omega_sst_gamma"}))),
        ("k-ω SST, transition γ-Reθ", "steady", phys(json!({"turbulence": "k_omega_sst_gamma_re_theta"}))),
        ("k-ω SST, curvature", "steady", phys(json!({"turbulence": "k_omega_sst", "curvature_correction": {}}))),
        ("k-ω SST, quadratic stresses", "steady", phys(json!({"turbulence": "k_omega_sst", "qcr": {}}))),
        ("Spalart-Allmaras", "steady", phys(json!({"turbulence": "spalart_allmaras"}))),
        ("Spalart-Allmaras, curvature", "steady", phys(json!({"turbulence": "spalart_allmaras", "curvature_correction": {}}))),
        ("realizable k-ε", "steady", phys(json!({"turbulence": "realizable_k_epsilon"}))),
        ("standard k-ε, Kato-Launder", "steady", phys(json!({"turbulence": "standard_k_epsilon", "kato_launder": true}))),
        ("RNG k-ε", "steady", phys(json!({"turbulence": "rng_k_epsilon"}))),
        ("elliptic blending k-ε", "steady", phys(json!({"turbulence": "elliptic_blending_k_epsilon"}))),
        ("k-ω", "steady", phys(json!({"turbulence": "k_omega"}))),
        ("algebraic stresses", "steady", phys(json!({"turbulence": "k_omega_earsm"}))),
        ("SAS", "transient", phys(json!({"turbulence": "k_omega_sst_sas"}))),
        ("LES, WALE", "transient", phys(json!({"turbulence": "les"}))),
        ("LES, Smagorinsky", "transient", phys(json!({"turbulence": "les", "scale_resolving": {"subgrid": "smagorinsky"}}))),
        ("LES, dynamic", "transient", phys(json!({"turbulence": "les", "scale_resolving": {"subgrid": "dynamic_smagorinsky"}}))),
        ("DDES", "transient", phys(json!({"turbulence": "des"}))),
        ("IDDES", "transient", phys(json!({"turbulence": "des", "scale_resolving": {"des": "iddes"}}))),
        ("heat", "steady", warm(json!({}))),
        ("heat, buoyant", "steady", warm(json!({"gravity": down, "energy": {"initial_temperature": 293.15, "buoyancy": true}}))),
        ("heat, density of an ideal gas", "steady", warm(json!({"gravity": down, "density": {"type": "ideal_gas"}}))),
        (
            "heat, all properties by laws",
            "steady",
            Extra {
                material: json!({"laws": {"density": polynomial([2.4, -4e-3]), "viscosity": polynomial([1.0e-3, 2e-5]), "conductivity": polynomial([20.0, 0.1]), "specific_heat": polynomial([900.0, 0.4])}}),
                ..warm(json!({"gravity": down}))
            },
        ),
        ("radiation, P1", "steady", warm(json!({"energy": {"initial_temperature": 293.15, "radiation": {"model": "p1", "absorption": 0.5}}}))),
        ("sand in water", "steady", water(json!({"gravity": down, "mixture": sand}))),
        ("sand in water, in time", "transient", water(json!({"gravity": down, "mixture": sand}))),
        (
            "a liquid that thins when it is stirred",
            "steady",
            Extra { material: json!({"non_newtonian": {"law": "carreau", "zero_shear": 2.0e-2, "infinite_shear": 2e-3, "time_constant": 0.5, "index": 0.4}}), ..phys(json!({})) },
        ),
        ("a porous block", "steady", zone(disc.clone(), json!({"type": "porous", "viscous": [2e3, 2e3, 2e3], "inertial": [4.0, 4.0, 4.0]}))),
        ("a frozen rotor", "steady", zone(disc, json!({"type": "rotating", "rpm": 30.0}))),
    ]
}

/// The largest share of a field's largest value by which a cell of the slice may differ. What is left is how far the runs
/// have come to rest: 6e-8 in the worst field.
const SAME: f64 = 1e-6;

#[test]
fn a_quarter_of_a_ring_gives_what_the_whole_ring_gives() {
    let kinds = kinds();
    let next = AtomicUsize::new(0);
    let work = || {
        let mut wrong = vec![];
        while let Some((name, time, x)) = kinds.get(next.fetch_add(1, Ordering::Relaxed)) {
            let mut fields = differences(time, x);
            assert!(fields.iter().any(|(name, _)| name == "Velocity"), "{name} shows no velocity");
            fields.sort_by(|a, b| b.1.total_cmp(&a.1));
            let fields: Vec<String> = fields.iter().filter(|(_, share)| share.is_nan() || *share >= SAME).map(|(field, share)| format!("{field} {share:.1e}")).collect();
            if !fields.is_empty() {
                wrong.push(format!("{name}: {}", fields.join(", ")));
            }
        }
        wrong
    };
    let threads = std::thread::available_parallelism().map_or(1, |n| n.get());
    let wrong: Vec<String> = std::thread::scope(|scope| {
        let workers: Vec<_> = (0..threads).map(|_| scope.spawn(work)).collect();
        workers.into_iter().flat_map(|w| w.join().unwrap()).collect()
    });
    assert!(wrong.is_empty(), "the slice and the ring differ:\n{}", wrong.join("\n"));
}
