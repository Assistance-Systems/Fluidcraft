// SPDX-License-Identifier: AGPL-3.0-or-later
//! An atmospheric boundary layer at an inlet: the velocity, k and ω on the inlet follow the
//! Richards & Hoxey (1993) profiles over the height above the ground.

use fluidcraft_case::setup::Setup;
use fluidcraft_case::solver::Solver;
use fluidcraft_case::wind::WindProfile;
use fluidcraft_fv::solver::FvSolver;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::PatchKind;
use serde_json::json;

fn setup(model: &str) -> Setup {
    serde_json::from_value(json!({
        "materials": [{"name": "Air", "density": 1.2, "viscosity": 1.8e-5}],
        "physics": [{"name": "Air", "phases": {"type": "single", "material": "Air"}, "time": "steady",
                     "turbulence": model, "wall_treatment": "all_y_plus", "gravity": null,
                     "initial": {"type": "uniform", "velocity": [10.0, 0.0, 0.0]}}],
        "regions": [{"name": "Sea", "physics": "Air",
                     "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 0.0},
                     "boundaries": [
                        {"name": "Wind", "surfaces": ["inlet"], "type": "inlet", "speed": 10.0, "direction": [1.0, 0.0, 0.0],
                         "wind": {"reference_height": 10.0, "roughness_length": 0.0002}},
                        {"name": "Out", "surfaces": ["outlet"], "type": "outlet", "pressure": 0.0},
                        {"name": "Sides", "surfaces": ["sides", "top"], "type": "wall", "slip": true},
                        {"name": "Sea surface", "surfaces": ["ground"], "type": "wall"}]}]
    }))
    .unwrap()
}

fn mesh() -> fluidcraft_mesh::PolyMesh {
    BlockMesh::new([6, 2, 12], [0.0, 0.0, -5.0], [60.0, 10.0, 55.0])
        .side(0, "inlet", PatchKind::Patch)
        .side(1, "outlet", PatchKind::Patch)
        .side(2, "sides", PatchKind::Patch)
        .side(3, "sides", PatchKind::Patch)
        .side(4, "ground", PatchKind::Wall)
        .side(5, "top", PatchKind::Patch)
        .build()
        .unwrap()
}

#[test]
fn the_inlet_carries_the_wind_profile() {
    // no ground given: the bottom of the domain, z = −5
    let w = WindProfile {
        reference_height: 10.0,
        roughness_length: 0.0002,
        ground: Some(-5.0),
        gusts: None,
    };
    for model in ["k_omega_sst", "realizable_k_epsilon", "spalart_allmaras", "k_omega"] {
        let mut s = FvSolver::new(&setup(model), "Sea", mesh()).unwrap();
        for _ in 0..3 {
            s.begin_step(1.0).unwrap();
            s.outer_iter(&[]).unwrap();
            s.end_step().unwrap();
        }
        let f = &s.flow;
        let m = &f.m;
        let (ni, fc) = (m.n_internal(), m.mesh.face_centres());
        let inlet = m.mesh.patch("inlet").unwrap();
        for face in inlet.faces() {
            let z = fc[face][2];
            let u = f.u[0].boundary[face - ni];
            assert!((u - w.speed(10.0, z)).abs() < 1e-12, "{model}: u {u} at z {z}");
        }
        let t = f.turbulence.as_ref().unwrap();
        for field in t.model.fields() {
            for face in inlet.faces() {
                let z = fc[face][2];
                let v = field.boundary[face - ni];
                let want = match field.name.as_str() {
                    "k" => w.k(10.0),
                    "omega" => w.omega(10.0, z),
                    "epsilon" => w.epsilon(10.0, z),
                    "nu_tilde" => fluidcraft_fv::turbulence::sa::inflow_nu_tilde(
                        fluidcraft_fv::turbulence::Inflow {
                            k: w.k(10.0),
                            omega: w.omega(10.0, z),
                        },
                        1.5e-5,
                    ),
                    _ => continue,
                };
                assert!(
                    (v - want).abs() <= 1e-9 * want.abs(),
                    "{model}: {} {v}, want {want} at z {z}",
                    field.name
                );
            }
        }
    }
}
