// SPDX-License-Identifier: AGPL-3.0-or-later
//! A block on the ground of a wind tunnel, meshed as the case would be: its walls lean, so the wall
//! layers on them end on the ground at a slant.

use fluidcraft_case::roughness::WallRoughness;
use fluidcraft_case::setup::{AutoMeshControls, Domain, MeshLength, Setup};
use fluidcraft_case::solver::Solver;
use fluidcraft_fv::auto_mesh::{generate, plan_with, Flow};
use fluidcraft_fv::simple::{FlowBc, Settings, Simple};
use fluidcraft_fv::solver::FvSolver;
use fluidcraft_fv::turbulence::{Inflow, Model, WallTreatment};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::{PatchKind, PolyMesh};
use serde_json::json;

type V3 = [f64; 3];

/// The surface of a block from `a` to `b` whose walls lean in: its top ends `lean` before its foot on every side.
fn block(a: V3, b: V3, lean: f64) -> Vec<[V3; 3]> {
    let p = |i: usize| {
        let (x, y, up) = (i & 1, i >> 1 & 1, i >> 2);
        let inwards = [lean, -lean].map(|v| up as f64 * v);
        [[a[0], b[0]][x] + inwards[x], [a[1], b[1]][y] + inwards[y], [a[2], b[2]][up]]
    };
    let sides = [[0, 4, 6, 2], [1, 3, 7, 5], [0, 1, 5, 4], [2, 6, 7, 3], [0, 2, 3, 1], [4, 5, 7, 6]];
    sides.iter().flat_map(|q| [[p(q[0]), p(q[1]), p(q[2])], [p(q[0]), p(q[2]), p(q[3])]]).collect()
}

/// How many faces of the ground lie off to the side of their cell's centre by more than the cell is
/// thick, in cells a tenth as thick as they are wide at most.
fn askew(m: &PolyMesh) -> usize {
    let size = |v: V3| v.iter().map(|x| x * x).sum::<f64>().sqrt();
    let ground = m.patches().iter().find(|p| p.name == "domain/z-").unwrap();
    ground.faces().filter(|&f| {
        let (c, x) = (m.owner()[f], m.face_centres()[f]);
        let widest = m.cell_faces(c).iter().map(|&g| size(m.face_areas()[g])).fold(0.0, f64::max);
        let thick = m.cell_volumes()[c] / widest;
        let y = m.cell_centres()[c];
        thick < 0.1 * widest.sqrt() && size([x[0] - y[0], x[1] - y[1], 0.0]) > thick
    }).count()
}

#[test]
fn the_ground_beside_a_block_sees_the_wind_of_its_own_cells() {
    // 8 m deep, 12 m wide and 6 m high, on a field (roughness length 50 mm), in 8 m/s. Its walls lean by 14°: those of
    // an upright block used to do so by themselves over the lowest cells, before the mesh had their foot in its place
    let parts = vec![("Block/surface".to_string(), block([-4.0, -6.0, 0.0], [4.0, 6.0, 6.0], 1.5))];
    let domain: Domain = serde_json::from_value(json!({
        "x_min": 22.0, "x_max": 40.0, "y_min": 21.0, "y_max": 21.0, "z_min": 0.0, "z_max": 18.0,
        "unit": "metres", "automatic": false
    })).unwrap();
    let controls = AutoMeshControls {
        surface_size: Some(MeshLength::Metres(1.5)),
        first_layer: Some(0.015),
        prism_ratio: Some(1.6),
        ..Default::default()
    };
    let flow = Flow { speed: 8.0, nu: 1.46e-5, y_plus: 100.0, resolve_wall: false, inviscid: false };
    let mesh = generate(&plan_with(&parts, &domain, 3.0, 5, &controls, flow).unwrap()).unwrap().mesh;
    let n = askew(&mesh);
    assert!(n > 40, "the wall layers meet the ground at a slant in {n} faces only: nothing to see here");

    let setup: Setup = serde_json::from_value(json!({
        "materials": [{"name": "Air", "density": 1.225, "viscosity": 1.789e-5}],
        "physics": [{"name": "Air", "phases": {"type": "single", "material": "Air"}, "time": "steady",
                     "turbulence": "k_omega_sst", "wall_treatment": "all_y_plus", "gravity": null,
                     "initial": {"type": "uniform", "velocity": [8.0, 0.0, 0.0]}}],
        "regions": [{"name": "Tunnel", "physics": "Air",
                     "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 0.0},
                     "boundaries": [
            {"name": "Wind", "surfaces": ["domain/x-"], "type": "inlet", "speed": 8.0, "direction": [1.0, 0.0, 0.0]},
            {"name": "Out", "surfaces": ["domain/x+"], "type": "outlet", "pressure": 0.0},
            {"name": "Sides", "surfaces": ["domain/y-", "domain/y+", "domain/z+"], "type": "wall", "slip": true},
            {"name": "Ground", "surfaces": ["domain/z-"], "type": "wall", "roughness": {"type": "roughness_length", "length": 0.05}},
            {"name": "Block", "surfaces": ["Block/surface"], "type": "wall"}]}]
    })).unwrap();
    let mut s = FvSolver::new(&setup, "Tunnel", mesh).unwrap();
    for _ in 0..10 {
        s.begin_step(1.0).unwrap();
        s.outer_iter(&[]).unwrap();
        s.end_step().unwrap();
    }
    let f = &s.flow;
    let fastest = (0..f.m.n_cells()).map(|c| f.u.iter().map(|u| u.cells[c].powi(2)).sum::<f64>().sqrt()).fold(0.0, f64::max);
    let wall = &f.turbulence.as_ref().unwrap().wall;
    let seen = wall.u_t.iter().copied().fold(0.0, f64::max);
    println!("{} cells, {n} faces askew, fastest {fastest:.2} m/s in a cell and {seen:.2} m/s at a wall", f.m.n_cells());
    // before, the wall law carried the speed to the face's normal, far outside the thin cell, and
    // saw 25 m/s
    assert!(seen < 1.05 * fastest, "the wall law sees {seen} m/s, the fastest cell has {fastest} m/s");
}

/// Wind along a wall that stands on the ground, 8 m/s. The wall has thin layers of cells on it, the
/// first 1.5 mm thick, and they end on the ground, whose own cells are 0.2 m high.
fn beside_a_wall(model: Model, roughness_length: Option<f64>) -> Simple {
    let mesh = BlockMesh::new(BESIDE, [0.0; 3], [8.0, 1.2, 0.6])
        .grading([1.0, 1.0, 125.0])
        .side(0, "inlet", PatchKind::Patch)
        .side(1, "outlet", PatchKind::Patch)
        .side(2, "ground", PatchKind::Wall)
        .side(3, "top", PatchKind::Symmetry)
        .side(4, "wall", PatchKind::Wall)
        .side(5, "open", PatchKind::Symmetry)
        .build()
        .unwrap();
    let bcs = [("inlet", FlowBc::inlet(|_| [8.0, 0.0, 0.0])), ("outlet", FlowBc::Outlet(0.0)), ("ground", FlowBc::Wall([0.0; 3])), ("wall", FlowBc::Wall([0.0; 3]))];
    let mut s = Simple::new(FvMesh::new(mesh), &bcs, Settings { nu: AIR, alpha_u: 0.7, alpha_p: 0.3, ..Default::default() }).unwrap();
    s.set_velocity(|_| [8.0, 0.0, 0.0]);
    s.enable_turbulence(model, WallTreatment::AllYPlus, Inflow::from_intensity(8.0, 0.05, 10.0, AIR), &[]).unwrap();
    let on = s.m.mesh.patches().iter().position(|p| p.name == "ground").unwrap();
    let t = s.turbulence.as_mut().unwrap();
    let rough: Vec<_> = roughness_length.map(|z0| (on, WallRoughness::roughness_length(z0))).into_iter().collect();
    t.wall.set_roughness(&s.m, &t.y, &rough);
    s
}

/// Its kinematic viscosity, m²/s.
const AIR: f64 = 1.46e-5;
/// Cells along the wall, up it and away from it.
const BESIDE: [usize; 3] = [8, 6, 14];

/// Before, the lowest cells of the layers took their turbulence from the ground's wall law, 0.1 m off, with the
/// wall a few mm beside them, and had up to 740 times the viscosity of the cells above them.
#[test]
fn the_wall_layers_that_end_on_the_ground_keep_their_own_turbulence() {
    let k_epsilon = [Model::StandardKEpsilon { kato_launder: false }, Model::RngKEpsilon { kato_launder: false }, Model::RealizableKEpsilon];
    let k_omega = [Model::KOmegaSst, Model::KOmegaSstGamma, Model::KOmega, Model::Earsm, Model::SsgLrrRsm];
    let models = [Model::SpalartAllmaras].into_iter().chain(k_epsilon).chain(k_omega);
    for (model, rough) in models.flat_map(|m| [(m, None), (m, Some(0.05))]) {
        let mut s = beside_a_wall(model, rough);
        for _ in 0..40 {
            s.iterate();
        }
        let nut = s.turbulence.as_ref().unwrap().nut();
        // half way down the wall, the lowest cell of each layer over the one above it: the viscosity the flow feels
        let at = |row: usize, layer: usize| BESIDE[0] / 2 + BESIDE[0] * (row + BESIDE[1] * layer);
        let close = (0..BESIDE[2]).filter(|&l| s.m.mesh.cell_centres()[at(0, l)][2] < 0.025);
        let ratio: Vec<f64> = close.map(|l| (AIR + nut[at(0, l)]) / (AIR + nut[at(1, l)])).collect();
        println!("{}, roughness length {rough:?}: {ratio:.2?}", model.label());
        // rough ground slows the wind in the lowest cells, so theirs may be far lower
        let fine = if rough.is_some() { 0.0..5.0 } else { 0.5..2.5 };
        assert!(ratio.len() == 6 && ratio.iter().all(|r| fine.contains(r)), "{model:?}, roughness length {rough:?}: {ratio:.2?}");
    }
}
