// SPDX-License-Identifier: AGPL-3.0-or-later
//! A wall that slides (a lid, a belt, a moving ground) through the solver contract: the
//! lid-driven square cavity at Re = 100, against the centreline velocities of U. Ghia, K. N.
//! Ghia and C. T. Shin, "High-Re solutions for incompressible flow using the Navier–Stokes
//! equations and a multigrid method", Journal of Computational Physics 48 (1982) 387–411, table
//! I. The lid's velocity is given with a part through the wall too, which must do nothing.

use fluidcraft_case::setup::Setup;
use fluidcraft_case::solver::{step_coupled, Solver};
use fluidcraft_fv::solver::FvSolver;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::PatchKind;
use serde_json::{json, Value};

fn setup(lid: Value) -> Setup {
    serde_json::from_value(json!({
        "materials": [{"name": "Fluid", "density": 1.0, "viscosity": 0.01}],
        "physics": [{"name": "Flow", "phases": {"type": "single", "material": "Fluid"}, "time": "steady",
                     "turbulence": "laminar", "gravity": null, "initial": {"type": "uniform", "velocity": [0.0, 0.0, 0.0]}}],
        "regions": [{"name": "Cavity", "physics": "Flow",
                     "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": [
                        {"name": "Lid", "surfaces": ["top"], "type": "wall", "motion": lid},
                        {"name": "Walls", "surfaces": ["left", "right", "bottom"], "type": "wall"}]}]
    }))
    .unwrap()
}

fn cavity(n: usize) -> fluidcraft_mesh::PolyMesh {
    BlockMesh::new_2d(n, n, [0.0, 0.0], [1.0, 1.0], 0.05)
        .side(0, "left", PatchKind::Wall)
        .side(1, "right", PatchKind::Wall)
        .side(2, "bottom", PatchKind::Wall)
        .side(3, "top", PatchKind::Wall)
        .build()
        .unwrap()
}

#[test]
fn a_lid_that_slides_drives_the_cavity_flow_of_ghia_et_al() {
    let n = 32;
    // 0.3 m/s of the lid's velocity is through the wall: only the 1 m/s along it counts
    let mut s = FvSolver::new(&setup(json!({"type": "slides", "velocity": [1.0, 0.3, 0.0]})), "Cavity", cavity(n)).unwrap();
    assert!(s.warnings().is_empty(), "{:?}", s.warnings());
    for _ in 0..500 {
        step_coupled(&mut s, &mut [], 1.0, 1, 0.0).unwrap();
    }
    let f = s.fields();
    let u = f.cell_values(0, "Velocity").unwrap();
    let cells = match f.mesh_view(0) {
        fluidcraft_case::field::MeshView::Poly { mesh, .. } => mesh.cell_centres().to_vec(),
        _ => unreachable!(),
    };
    // u along the vertical centreline x = 0.5, from the nearest cell centres (linear in y)
    let h = 1.0 / n as f64;
    let at = |y: f64| {
        let col: Vec<usize> = (0..cells.len()).filter(|&c| (cells[c][0] - 0.5).abs() < 0.6 * h).collect();
        let mut pts: Vec<(f64, f64)> = col.iter().map(|&c| (cells[c][1], u[3 * c])).collect();
        pts.sort_by(|a, b| a.0.total_cmp(&b.0));
        // the average of the two columns beside x = 0.5, per height
        let mut line: Vec<(f64, f64)> = vec![];
        for p in pts {
            match line.last_mut() {
                Some(l) if (l.0 - p.0).abs() < 1e-9 => l.1 = 0.5 * (l.1 + p.1),
                _ => line.push(p),
            }
        }
        let i = line.iter().position(|p| p.0 >= y).unwrap().max(1);
        let (a, b) = (line[i - 1], line[i]);
        a.1 + (b.1 - a.1) * (y - a.0) / (b.0 - a.0)
    };
    for (y, want) in [(0.2813, -0.15662), (0.5, -0.20581), (0.6172, -0.13641), (0.7344, 0.00332), (0.8516, 0.23151)] {
        let got = at(y);
        assert!((got - want).abs() < 0.03, "u(0.5, {y}) = {got}, Ghia et al. {want}");
    }
    // the part through the lid was dropped: the same flow as with the lid's velocity along it
    let mut t = FvSolver::new(&setup(json!({"type": "slides", "velocity": [1.0, 0.0, 0.0]})), "Cavity", cavity(n)).unwrap();
    for _ in 0..500 {
        step_coupled(&mut t, &mut [], 1.0, 1, 0.0).unwrap();
    }
    let tf = t.fields();
    let v = tf.cell_values(0, "Velocity").unwrap();
    let worst = u.iter().zip(v.iter()).map(|(a, b)| (a - b).abs()).fold(0.0_f64, f64::max);
    assert!(worst < 1e-9, "the lid's through-wall part changed the flow by {worst}");
}
