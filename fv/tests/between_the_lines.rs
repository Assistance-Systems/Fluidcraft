// SPDX-License-Identifier: AGPL-3.0-or-later
//! A building whose walls lie half way between the lines of the mesh, where its cells change size
//! along the walls: until 2026-12-23 the wall there got cells a millionth the size of the ones
//! beside them, and the run diverged on them.

use fluidcraft_case::setup::{AutoMeshControls, Domain, MeshLength, Setup};
use fluidcraft_case::solver::Solver;
use fluidcraft_fv::auto_mesh::{generate, plan_with, Flow};
use fluidcraft_fv::solver::FvSolver;
use serde_json::json;

type V3 = [f64; 3];

/// The surface of the box from `a` to `b`.
fn block(a: V3, b: V3) -> Vec<[V3; 3]> {
    let p = |i: usize| [0, 1, 2].map(|k| if i >> k & 1 == 1 { b[k] } else { a[k] });
    let sides = [[0, 4, 6, 2], [1, 3, 7, 5], [0, 1, 5, 4], [2, 6, 7, 3], [0, 2, 3, 1], [4, 5, 7, 6]];
    sides.iter().flat_map(|q| [[p(q[0]), p(q[1]), p(q[2])], [p(q[0]), p(q[2]), p(q[3])]]).collect()
}

#[test]
fn a_building_between_the_lines_of_the_mesh_gets_whole_cells_and_runs() {
    // 8 m deep, 12 m wide and 6 m high, in 8 m/s; 1.5 m cells on its walls, 0.75 m in its wake
    let parts = vec![("Block/surface".to_string(), block([-4.0, -6.0, 0.0], [4.0, 6.0, 6.0]))];
    let controls = AutoMeshControls { surface_size: Some(MeshLength::Metres(1.5)), first_layer: Some(0.015), prism_ratio: Some(1.6), ..Default::default() };
    let flow = Flow { speed: 8.0, nu: 1.46e-5, y_plus: 100.0, resolve_wall: false, inviscid: false };
    let mut ran = false;
    for i in 0..8 {
        // the tunnel moves by an eighth of a cell at a time, the building stands still
        let s = 1.5 * i as f64 / 8.0;
        let domain: Domain = serde_json::from_value(json!({
            "x_min": 22.0 + s, "x_max": 40.0 - s, "y_min": 21.0 + s, "y_max": 21.0 - s, "z_min": 0.0, "z_max": 18.0,
            "unit": "metres", "automatic": false
        }))
        .unwrap();
        let made = generate(&plan_with(&parts, &domain, 3.0, 5, &controls, flow).unwrap()).unwrap();
        let smallest = made.mesh.cell_volumes().iter().copied().fold(f64::INFINITY, f64::min);
        println!("{s:.4} m: {} cells, the smallest {smallest:.1e} m3, {} points held back", made.mesh.n_cells(), made.snap.held_back);
        // the thinnest whole cell in the layers on the walls is 0.75 m wide and 15 mm thick, 8e-3 m3
        assert!(smallest > 5e-4, "{s} m: a cell of {smallest:e} m3");
        if i != 4 {
            continue;
        }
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
        }))
        .unwrap();
        let mut run = FvSolver::new(&setup, "Tunnel", made.mesh).unwrap();
        for it in 1..=60 {
            run.begin_step(1.0).unwrap();
            run.outer_iter(&[]).unwrap();
            run.end_step().unwrap();
            let f = &run.flow;
            let fastest = (0..f.m.n_cells()).map(|c| f.u.iter().map(|u| u.cells[c].powi(2)).sum::<f64>().sqrt()).fold(0.0, f64::max);
            if it % 10 == 0 {
                println!("  iteration {it}: fastest {fastest:.2} m/s");
            }
            // the start from an even wind passes in 20 iterations; before, 30 m/s at iteration 41,
            // 230 m/s at 51 and a million at 97
            assert!(it < 20 || fastest < 20.0, "{fastest} m/s in a wind of 8 m/s at iteration {it}");
        }
        ran = true;
    }
    assert!(ran);
}
