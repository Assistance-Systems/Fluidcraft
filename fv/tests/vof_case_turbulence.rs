// SPDX-License-Identifier: AGPL-3.0-or-later
//! The turbulence model of the physics in the free-surface solver built from a case
//! (`fluidcraft_fv::vof::case`): k-ω SST is switched on with the physics' wall treatment, each
//! inlet's own turbulence and the start values from the physics' initial turbulence, else the
//! first inlet's, else 1 % and ν_t/ν = 10 at the inlet speed; laminar physics is built as it was
//! (no turbulence at all); a mesh without a no-slip wall stays laminar and says so; any other
//! model is refused, if the case check was skipped. With heat, a no-slip wall conducts with the
//! eddy viscosity of the wall law (not the wall cell's), and the wall y+ output counts the wall
//! faces the liquid wets only. The physics' curvature correction is the run's.
//!
//! The same box, 2 m × 1 m × 1 m with water to half its height and gravity along −z: an inlet
//! on x− and another on y−, a calm-sea outlet on x+, a slip side on y+, the floor on z− and an
//! open top.

use fluidcraft_case::field::FieldSource;
use fluidcraft_case::setup::{InletTurbulence, Setup};
use fluidcraft_case::solver::Solver;
use fluidcraft_case::Resolved;
use fluidcraft_fv::turbulence::WallTreatment;
use fluidcraft_fv::vof::case::free_surface_run;
use fluidcraft_fv::vof::{FreeSurfaceRun, TwoPhase};
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::geom::{dot, norm};
use fluidcraft_mesh::{PatchKind, PolyMesh};
use serde_json::{json, Value};

/// Water's kinematic viscosity, from the built-in material.
fn water_nu(setup: &Setup) -> f64 {
    let w = setup.material("Water").unwrap();
    w.viscosity / w.density
}

fn box_setup(turbulence: &str, floor_slip: bool, extra: Value) -> Setup {
    box_setup_with(turbulence, floor_slip, extra, json!({}), json!({"type": "outlet", "pressure": 0.0}))
}

/// [`box_setup`] with more keys on the floor boundary (`floor`: a thermal condition) and the top
/// boundary's own type and keys (`top`: an outlet, or a no-slip lid).
fn box_setup_with(turbulence: &str, floor_slip: bool, extra: Value, floor: Value, top: Value) -> Setup {
    let mut floor_b = json!({"name": "Floor", "surfaces": ["floor"], "type": "wall", "slip": floor_slip});
    for (k, v) in floor.as_object().unwrap() {
        floor_b[k] = v.clone();
    }
    let mut top_b = json!({"name": "Top", "surfaces": ["top"]});
    for (k, v) in top.as_object().unwrap() {
        top_b[k] = v.clone();
    }
    let mut physics = json!({"name": "Flow", "phases": {"type": "free_surface", "liquid": "Water", "gas": "Air"}, "time": "transient",
                             "turbulence": turbulence, "gravity": [0.0, 0.0, -9.81], "initial": {"type": "calm_water", "level": 0.5}});
    for (k, v) in extra.as_object().unwrap() {
        physics[k] = v.clone();
    }
    serde_json::from_value(json!({
        "physics": [physics],
        "regions": [{"name": "Tank", "physics": "Flow",
                     "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": [
                        {"name": "Inflow A", "surfaces": ["a"], "type": "inlet", "speed": 0.5, "direction": [1.0, 0.0, 0.0]},
                        {"name": "Inflow B", "surfaces": ["b"], "type": "inlet", "speed": 0.5, "direction": [0.0, 1.0, 0.0]},
                        {"name": "Outflow", "surfaces": ["outlet"], "type": "calm_sea", "level": 0.5, "pressure": 0.0},
                        {"name": "Side", "surfaces": ["side"], "type": "wall", "slip": true},
                        floor_b, top_b]}]
    }))
    .unwrap()
}

fn box_mesh() -> PolyMesh {
    box_mesh_of([12, 6, 6])
}

/// [`box_mesh`] with `n` cells along x, y and z.
fn box_mesh_of(n: [usize; 3]) -> PolyMesh {
    BlockMesh::new(n, [0.0, 0.0, 0.0], [2.0, 1.0, 1.0])
        .side(0, "a", PatchKind::Patch)
        .side(1, "outlet", PatchKind::Patch)
        .side(2, "b", PatchKind::Patch)
        .side(3, "side", PatchKind::Patch)
        .side(4, "floor", PatchKind::Wall)
        .side(5, "top", PatchKind::Patch)
        .build()
        .unwrap()
}

/// The values of the model's field `name` on the boundary faces of patch `patch`.
fn boundary_values(run: &fluidcraft_fv::vof::run::FreeSurfaceRun, name: &str, patch: &str) -> Vec<f64> {
    let s = &run.solver;
    let ni = s.m.n_internal();
    let t = s.turbulence.as_ref().expect("a turbulence model");
    let f = t.model.fields().into_iter().find(|f| f.name == name).unwrap_or_else(|| panic!("no field {name}"));
    s.m.mesh.patch(patch).unwrap().faces().map(|face| f.boundary[face - ni]).collect()
}

/// k-ω SST of the physics is on, each inlet has its own turbulence, and the field starts from
/// the first inlet's (a calm start has no speed of its own).
#[test]
fn each_inlet_keeps_its_own_turbulence_and_the_field_starts_from_the_first() {
    let mut setup = box_setup("k_omega_sst", false, json!({}));
    let nu = water_nu(&setup);
    // inlet B: 5 % intensity; inlet A: the automatic 1 % and ν_t/ν = 10
    let mut t = InletTurbulence::auto(0.5, nu);
    t.intensity = Resolved::user(0.05);
    t.refresh(0.5, nu);
    let b = setup.regions.0[0].boundaries.0.iter_mut().find(|b| b.name == "Inflow B").unwrap();
    b.turbulence = Some(t);
    let (run, names) = free_surface_run(&setup, "Tank", box_mesh()).unwrap();
    assert_eq!(names.turbulence_note, None);
    let (ka, kb) = (1.5 * (0.01f64 * 0.5).powi(2), 1.5 * (0.05f64 * 0.5).powi(2));
    let near = |a: f64, b: f64| (a / b - 1.0).abs() < 1e-9;
    let k_a = boundary_values(&run, "k", "a");
    let k_b = boundary_values(&run, "k", "b");
    assert!(!k_a.is_empty() && k_a.iter().all(|v| near(*v, ka)), "inlet A k {k_a:?} ≠ {ka}");
    assert!(!k_b.is_empty() && k_b.iter().all(|v| near(*v, kb)), "inlet B k {k_b:?} ≠ {kb}");
    // ν_t/ν = 10 at both: ω = k / (10 ν)
    let w_a = boundary_values(&run, "omega", "a");
    let w_b = boundary_values(&run, "omega", "b");
    assert!(w_a.iter().all(|v| near(*v, ka / (10.0 * nu))), "{w_a:?}");
    assert!(w_b.iter().all(|v| near(*v, kb / (10.0 * nu))), "{w_b:?}");
    // the no-slip floor holds k at zero, the slip side and the outlet follow the cells
    assert!(boundary_values(&run, "k", "floor").iter().all(|v| *v == 0.0));
    assert!(boundary_values(&run, "k", "side").iter().all(|v| near(*v, ka)));
    // the field starts from the first inlet's values
    let k = run.solver.turbulence.as_ref().unwrap().k().unwrap().to_vec();
    assert!(k.iter().all(|v| near(*v, ka)), "start k {:?}", &k[..3]);
}

/// The physics' initial turbulence starts the field, of the starting speed (here the inlet
/// speed: a calm start has none); the inlets keep their own.
#[test]
fn the_physics_initial_turbulence_starts_the_field() {
    let setup = box_setup("k_omega_sst", false, json!({"initial_turbulence": {"intensity": 0.02, "viscosity_ratio": 5.0}}));
    let nu = water_nu(&setup);
    let (run, _) = free_surface_run(&setup, "Tank", box_mesh()).unwrap();
    let t = run.solver.turbulence.as_ref().unwrap();
    let k0 = 1.5 * (0.02f64 * 0.5).powi(2);
    assert!(t.k().unwrap().iter().all(|v| (v / k0 - 1.0).abs() < 1e-9), "start k {:?}", &t.k().unwrap()[..3]);
    let ratio = t.nut()[0] / nu;
    assert!((ratio - 5.0).abs() < 1e-6, "ν_t/ν {ratio}");
    let ka = 1.5 * (0.01f64 * 0.5).powi(2);
    assert!(boundary_values(&run, "k", "a").iter().all(|v| (v / ka - 1.0).abs() < 1e-9));
}

/// Laminar physics is built with no turbulence and no note, k-ω SST without a no-slip wall
/// (the floor here is a slip wall) stays laminar and says why.
#[test]
fn laminar_physics_has_no_turbulence_and_a_mesh_without_a_wall_stays_laminar_with_a_note() {
    let (run, names) = free_surface_run(&box_setup("laminar", false, json!({})), "Tank", box_mesh()).unwrap();
    assert!(run.solver.turbulence.is_none() && names.turbulence_note.is_none());
    // the wall is there, the model is not asked for: no turbulence fields either
    assert!(run.solver.has_wall());
    assert!(run.fields().names(0).iter().all(|f| f.name != "Turbulent viscosity" && f.name != "Turbulent kinetic energy"));

    let (run, names) = free_surface_run(&box_setup("k_omega_sst", true, json!({})), "Tank", box_mesh()).unwrap();
    assert!(!run.solver.has_wall());
    assert!(run.solver.turbulence.is_none());
    let note = names.turbulence_note.expect("a note");
    assert!(note.contains("k-ω SST") && note.contains("laminar") && note.contains("no-slip wall"), "{note}");
    assert!(!run.name().contains("SST"), "{}", run.name());

    // with the wall it has the model, and no note
    let (run, names) = free_surface_run(&box_setup("k_omega_sst", false, json!({})), "Tank", box_mesh()).unwrap();
    assert!(run.solver.has_wall() && run.solver.turbulence.is_some() && names.turbulence_note.is_none());
    assert!(run.name().contains("k-ω SST"), "{}", run.name());
}

/// A model the free-surface solver does not run is refused by the builder too, with the case's
/// node and what to do, for a case that skipped the check.
#[test]
fn a_model_the_free_surface_solver_does_not_run_is_refused() {
    for t in ["k_omega_earsm", "inviscid", "k_omega_sst_gamma"] {
        let setup = box_setup(t, false, json!({}));
        let e = free_surface_run(&setup, "Tank", box_mesh()).err().unwrap_or_else(|| panic!("{t} was built"));
        assert!(e.message.contains(fluidcraft_case::turbulence_options::FREE_SURFACE_MODELS), "{t}: {}", e.message);
        assert_eq!(e.node.as_ref().map(|n| n.0.as_str()), Some("physics/Flow"), "{t}");
        assert!(e.hint.as_deref().is_some_and(|h| h.contains("k-ω SST")), "{t}");
    }
}

/// The physics' curvature correction is the run's: its factor is a field of the run and stands in the report, a strength of the case scales it,
/// and it changes the turbulence of water that turns. A model that has no such correction runs without it, as the case check says.
#[test]
fn the_physics_curvature_correction_is_the_runs() {
    let turning = |model: &str, correction: Value| {
        let extra = if correction.is_null() { json!({}) } else { json!({"curvature_correction": correction}) };
        let (mut run, _) = free_surface_run(&box_setup(model, false, extra), "Tank", box_mesh()).unwrap();
        // round the middle of the box, slower outside
        run.solver.set_velocity(|x| {
            let (a, b) = (x[0] - 1.0, x[1] - 0.5);
            let turn = 2.0 / (1.0 + 4.0 * (a * a + b * b));
            [-turn * b, turn * a, 0.0]
        });
        for _ in 0..4 {
            step(&mut run, 0.01);
        }
        run
    };
    let factor = |run: &FreeSurfaceRun| {
        let named = run.solver.names(0).iter().any(|f| f.name == "Curvature correction factor");
        let told = run.report_lines().iter().any(|l| l.starts_with("curvature correction "));
        let values = run.solver.cell_values(0, "Curvature correction factor").map(|v| v.into_owned());
        assert_eq!((named, told), (values.is_some(), values.is_some()), "{:?}", run.report_lines());
        values
    };
    let k = |run: &FreeSurfaceRun| run.solver.turbulence.as_ref().unwrap().k().unwrap().to_vec();
    for model in ["k_omega_sst", "spalart_allmaras", "des"] {
        let (off, on) = (turning(model, Value::Null), turning(model, json!({})));
        assert!(factor(&off).is_none(), "{model}: off unless it is asked for");
        let f = factor(&on).unwrap_or_else(|| panic!("{model}: no correction"));
        assert!(f.iter().all(|v| (0.0..=1.25).contains(v)) && f.iter().any(|v| *v < 0.5), "{model}: {f:?}");
        let nut = |run: &FreeSurfaceRun| run.solver.turbulence.as_ref().unwrap().nut().to_vec();
        assert_ne!(nut(&on), nut(&off), "{model}: it changes the eddy viscosity");
        // a thousandth as strong, next to nothing is left of it
        let weak = factor(&turning(model, json!({"scale": 1e-3}))).unwrap();
        assert!(weak.iter().all(|v| (v - 1.0).abs() < 1e-2), "{model}: {weak:?}");
    }
    let (off, on) = (turning("realizable_k_epsilon", Value::Null), turning("realizable_k_epsilon", json!({})));
    assert!(factor(&on).is_none());
    assert_eq!(k(&on), k(&off), "a model without a correction runs as it does without the setting");
}

fn step(run: &mut FreeSurfaceRun, dt: f64) {
    run.begin_step(dt).unwrap();
    run.outer_iter(&[]).unwrap();
    run.end_step().unwrap();
}

/// A run of the box with the water in motion along x, `steps` steps in.
fn moving(setup: &Setup, steps: usize) -> FreeSurfaceRun {
    let (mut run, _) = free_surface_run(setup, "Tank", box_mesh()).unwrap();
    run.solver.set_velocity(|_| [0.5, 0.0, 0.0]);
    for _ in 0..steps {
        step(&mut run, 0.02);
    }
    run
}

/// A heated no-slip wall conducts with the eddy viscosity of the wall law, ν_w − ν, as the
/// momentum equation's wall flux does, and not with the wall cell's own ν_t: the wall heat flux
/// of the run is k_b (T_w − T_P)/d with k_b = k + C (ν_w − ν)/Pr_t from the wall state the
/// energy equation took.
#[test]
fn a_heated_wall_conducts_with_the_wall_laws_eddy_viscosity_not_the_wall_cells() {
    let heat = json!({"energy": {"initial_temperature": 300.0}});
    let setup = box_setup_with("k_omega_sst", false, heat, json!({"thermal": {"type": "temperature", "value": 320.0}}), json!({"type": "outlet", "pressure": 0.0}));
    let nu = water_nu(&setup);
    let mut run = moving(&setup, 4);
    assert!(run.solver.turbulence.is_some() && run.solver.heat.is_some());
    let ni = run.solver.m.n_internal();
    let own = run.solver.m.mesh.owner().to_vec();
    let floor: Vec<usize> = run.solver.m.mesh.patch("floor").unwrap().faces().collect();
    // what the next step's energy equation takes: the wall state and the cells' ν_t as they are
    let before: Vec<(f64, f64)> = {
        let t = run.solver.turbulence.as_ref().unwrap();
        floor.iter().map(|&f| (t.wall_nu(f - ni, nu), t.nut()[own[f]])).collect()
    };
    step(&mut run, 0.02);
    let (s, h) = (&run.solver, run.solver.heat.as_ref().unwrap());
    let sf = s.m.mesh.face_areas();
    let mut checked = 0;
    for (&f, &(nu_w, nu_t)) in floor.iter().zip(&before) {
        let (p, a) = (own[f], s.alpha.cells[own[f]]);
        // the pure water under the surface: its conductivity is the water's
        if a < 1.0 - 1e-9 {
            continue;
        }
        let dn = dot(s.m.delta[f], sf[f]) / norm(sf[f]);
        let k_wall = h.wall_flux[f - ni] * dn / (320.0 - h.t.cells[p]);
        let k_law = h.liquid.k + h.capacity(a) * (nu_w - nu) / h.turbulent_prandtl;
        let k_cell = h.liquid.k + h.capacity(a) * nu_t / h.turbulent_prandtl;
        assert!(nu_w > 5.0 * nu, "the wall law's ν_w {nu_w} is the water's {nu}: the test shows nothing");
        assert!((k_wall / k_law - 1.0).abs() < 1e-6, "face {f}: the wall conducts with {k_wall} W/(m K), the wall law's is {k_law}, the wall cell's ν_t would give {k_cell}");
        assert!((k_cell / k_law - 1.0).abs() > 0.1, "the wall cell's ν_t {nu_t} gives {k_cell}, the wall law's {k_law}: the test cannot tell them apart");
        checked += 1;
    }
    assert!(checked > floor.len() / 2, "{checked} of {} floor faces checked", floor.len());
}

/// The wall y+ of a wetted wall is the wall law's; on a wall the gas touches it is NaN, as is any
/// boundary face that is no no-slip wall: the law takes the liquid's viscosity there, which is
/// not the gas's, so its y+ means nothing, and the y+ note counts the wetted faces only.
#[test]
fn the_wall_y_plus_of_a_wall_in_the_gas_is_nan() {
    // a no-slip lid over the water: air along it
    let setup = box_setup_with("k_omega_sst", false, json!({}), json!({}), json!({"type": "wall", "slip": false}));
    let run = moving(&setup, 4);
    let s = &run.solver;
    let ni = s.m.n_internal();
    assert!(s.boundary_names(0).iter().any(|f| f.name == "Wall y+"));
    let y = s.boundary_values(0, "Wall y+").expect("a wall y+").into_owned();
    assert_eq!(y.len(), s.m.mesh.n_faces() - ni);
    let faces = |name: &str| s.m.mesh.patch(name).unwrap().faces().map(|f| f - ni).collect::<Vec<_>>();
    // the water along the floor: the wall law's y+
    let t = s.turbulence.as_ref().unwrap();
    for b in faces("floor") {
        let law = t.wall.y_plus[t.wall.position(b).unwrap()];
        assert!(law > 0.0 && y[b] == law, "floor face {b}: {} against the law's {law}", y[b]);
    }
    // the air along the lid: the law has a y+ there, the output has none
    let lid = faces("top");
    assert!(lid.iter().all(|&b| s.alpha.boundary[b] < 0.5), "the lid is in the air");
    assert!(lid.iter().any(|&b| t.wall.y_plus[t.wall.position(b).unwrap()] > 0.0), "the wall law gives the lid a y+, or the test shows nothing");
    assert!(lid.iter().all(|&b| y[b].is_nan()), "the lid's y+ is {:?}", lid.iter().map(|&b| y[b]).collect::<Vec<_>>());
    // the boundary faces that are no wall
    for name in ["a", "b", "outlet", "side"] {
        assert!(faces(name).iter().all(|&b| y[b].is_nan()), "{name}");
    }
    // the cell field: the y+ of the cells along the wet floor, NaN in the cells along the lid in the
    // air and in every other cell
    let cell_y = s.cell_values(0, "Wall y+").expect("a cell field").into_owned();
    let own = s.m.mesh.owner();
    for b in faces("floor") {
        assert!(cell_y[own[ni + b]] == y[b], "floor face {b}: the cell holds {}, the face {}", cell_y[own[ni + b]], y[b]);
    }
    let floor_cells: Vec<usize> = faces("floor").iter().map(|&b| own[ni + b]).collect();
    for (c, v) in cell_y.iter().enumerate() {
        assert_eq!(v.is_finite(), floor_cells.contains(&c), "cell {c}: {v}");
    }
}

/// The wall y+ of a cell is the largest y+ of the wall faces it owns that the liquid wets, and a
/// cell whose wall faces are all dry has none, as a cell without a wall. One layer of cells
/// between the floor and a no-slip lid gives every cell two wall faces; water to the lid wets
/// both, and some faces are then dried by hand. The law's y+ is set by hand too, to different
/// numbers on the faces, so that the larger of two is neither always the floor's nor the lid's.
#[test]
fn the_wall_y_plus_of_a_cell_is_the_largest_of_its_wetted_wall_faces() {
    let level = json!({"initial": {"type": "calm_water", "level": 2.0}});
    let setup = box_setup_with("k_omega_sst", false, level, json!({}), json!({"type": "wall", "slip": false}));
    let (mut run, _) = free_surface_run(&setup, "Tank", box_mesh_of([12, 6, 1])).unwrap();
    let s = &mut run.solver;
    let (ni, n) = (s.m.n_internal(), s.m.n_cells());
    let own = s.m.mesh.owner().to_vec();
    let faces = |name: &str| -> Vec<usize> { s.m.mesh.patch(name).unwrap().faces().map(|f| f - ni).collect() };
    let (floor, lid) = (faces("floor"), faces("top"));
    assert!(floor.len() == n && lid.len() == n, "a floor face and a lid face to every cell");
    assert!(floor.iter().chain(&lid).all(|&b| s.alpha.boundary[b] >= 0.5), "the water reaches the lid");
    for (i, y) in s.turbulence.as_mut().unwrap().wall.y_plus.iter_mut().enumerate() {
        *y = 1.0 + ((7 * i) % 11) as f64;
    }
    // the face of a cell on the floor and on the lid
    let by_cell = |faces: &[usize]| {
        let mut v = vec![usize::MAX; n];
        for &b in faces {
            v[own[ni + b]] = b;
        }
        v
    };
    let (floor_of, lid_of) = (by_cell(&floor), by_cell(&lid));
    assert!(floor_of.iter().chain(&lid_of).all(|&b| b != usize::MAX));
    let same = |a: &[f64], b: &[f64]| a.len() == b.len() && a.iter().zip(b).all(|(x, y)| x == y || (x.is_nan() && y.is_nan()));
    let fields = |s: &TwoPhase| (s.boundary_values(0, "Wall y+").unwrap().into_owned(), s.cell_values(0, "Wall y+").unwrap().into_owned());

    // wet all over: each cell holds the larger of its two faces' y+, in both directions
    let (y, cell_y) = fields(&*s);
    let (on_floor, on_lid): (Vec<f64>, Vec<f64>) = (0..n).map(|c| (y[floor_of[c]], y[lid_of[c]])).unzip();
    assert!(on_floor.iter().chain(&on_lid).all(|v| v.is_finite() && *v > 0.0));
    assert!((0..n).any(|c| on_floor[c] > on_lid[c]) && (0..n).any(|c| on_lid[c] > on_floor[c]));
    let largest: Vec<f64> = (0..n).map(|c| on_floor[c].max(on_lid[c])).collect();
    assert!(same(&cell_y, &largest), "{cell_y:?} against {largest:?}");

    // the lid dried in every third cell, and both walls in every third cell: the wet faces count only
    for c in 0..n {
        match c % 3 {
            1 => s.alpha.boundary[lid_of[c]] = 0.0,
            2 => (s.alpha.boundary[lid_of[c]], s.alpha.boundary[floor_of[c]]) = (0.0, 0.0),
            _ => {}
        }
    }
    let (y, cell_y) = fields(&*s);
    let want: Vec<f64> = (0..n).map(|c| [largest[c], on_floor[c], f64::NAN][c % 3]).collect();
    assert!(same(&cell_y, &want), "{cell_y:?} against {want:?}");
    // the faces dried have no y+ either, the others keep the law's
    assert!((0..n).all(|c| y[floor_of[c]].is_nan() == (c % 3 == 2) && y[lid_of[c]].is_nan() == (c % 3 != 0)));
    assert_eq!(cell_y.iter().filter(|v| v.is_nan()).count(), (0..n).filter(|c| c % 3 == 2).count());
}

/// The wall functions the physics asks for are the ones the run uses (all y+ is the default),
/// and the run steps with them: the first cells sit at y+ in the log layer, and k, ν_t and the
/// wall y+ stay finite.
#[test]
fn the_physics_wall_treatment_is_the_runs() {
    let treatment = |extra: Value| {
        let (run, _) = free_surface_run(&box_setup("k_omega_sst", false, extra), "Tank", box_mesh()).unwrap();
        run.solver.turbulence.as_ref().unwrap().wall.treatment
    };
    assert_eq!(treatment(json!({})), WallTreatment::AllYPlus);
    assert_eq!(treatment(json!({"wall_treatment": "low_y_plus"})), WallTreatment::LowYPlus);
    assert_eq!(treatment(json!({"wall_treatment": "wall_functions"})), WallTreatment::WallFunctions);
    let run = moving(&box_setup("k_omega_sst", false, json!({"wall_treatment": "wall_functions"})), 5);
    let s = &run.solver;
    let t = s.turbulence.as_ref().unwrap();
    assert_eq!(t.wall.treatment, WallTreatment::WallFunctions);
    assert!(t.k().unwrap().iter().chain(t.nut()).all(|v| v.is_finite() && *v >= 0.0));
    assert!(s.u[0].cells.iter().all(|v| v.is_finite()));
    let y = s.boundary_values(0, "Wall y+").unwrap();
    let floor: Vec<f64> = s.m.mesh.patch("floor").unwrap().faces().map(|f| y[f - s.m.n_internal()]).collect();
    assert!(floor.iter().all(|v| v.is_finite() && *v > 30.0), "the floor's y+ {floor:?}");
}
