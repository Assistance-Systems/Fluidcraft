// SPDX-License-Identifier: AGPL-3.0-or-later
//! An automated mesh keeps no stack of prism layers that is far lower than the cell over it, and a flow over a mesh with such stacks, where
//! they were asked for, is not lost.

use fluidcraft_case::setup::{AutoMeshControls, Domain, Setup};
use fluidcraft_case::solver::Solver;
use fluidcraft_fv::auto_mesh::{generate, plan_with, AutoMesh, Flow};
use fluidcraft_fv::solver::FvSolver;
use fluidcraft_mesh::geom::{dot, norm, sub};
use fluidcraft_mesh::layers::crushed::leave_out_lowest;
use fluidcraft_mesh::V3;
use serde_json::json;

/// A cross of four arms, 1 m across and 0.3 thick, turned 20° in its plane and 15° out of it: its walls lie along none of the cells.
fn cross() -> Vec<[V3; 3]> {
    let ring: Vec<[f64; 2]> = (0..4)
        .flat_map(|k| [(0.0, 0.3), (0.3, 0.3), (0.36, 0.5), (0.94, 0.5)].map(|(t, r)| ((k as f64 + t) * std::f64::consts::FRAC_PI_2, r)))
        .map(|(t, r)| [r * t.cos(), r * t.sin()])
        .collect();
    let (s, c) = 20f64.to_radians().sin_cos();
    let (u, v) = 15f64.to_radians().sin_cos();
    let at = |[x, y]: [f64; 2], z: f64| {
        let (x, y) = (c * x - s * y, s * x + c * y);
        [v * x + u * z, y, v * z - u * x]
    };
    let mut out = vec![];
    for (k, &p) in ring.iter().enumerate() {
        let q = ring[(k + 1) % ring.len()];
        let ([a, b], [d, e]) = ([at(p, 0.0), at(q, 0.0)], [at(p, 0.3), at(q, 0.3)]);
        out.extend([[a, b, e], [a, e, d], [at([0.0; 2], 0.0), b, a], [at([0.0; 2], 0.3), d, e]]);
    }
    out
}

/// Its mesh in a wind of 30 m/s, with `layers` prism layers (0: as many as the mesher finds right) and the first at y⁺ = 1.
fn meshed(layers: usize, controls: &AutoMeshControls) -> AutoMesh {
    let flow = Flow { speed: 30.0, nu: 1.5e-5, y_plus: 1.0, resolve_wall: false, inviscid: false };
    generate(&plan_with(&[("Part/surface".into(), cross())], &Domain::automatic(), 0.8, layers, controls, flow).unwrap()).unwrap()
}

/// The full stacks fold at the inner corners of the cross, and the search thins them and those around them. A tenth of its wall was left with
/// stacks lower than 3 % of the cells over them, and a turbulent flow gets half its friction there or less.
#[test]
fn a_cross_turned_in_two_directions_keeps_no_stack_that_is_far_too_low() {
    let made = meshed(0, &AutoMeshControls::default());
    let (l, wall) = (&made.layers, made.mesh.patch("Part/surface").unwrap().len);
    println!("{} cells, {wall} wall faces, {l:?}", made.mesh.n_cells());
    let on = l.prism_cells / l.layers;
    assert!(l.left_out > 0 && l.left_out <= l.unlayered_faces && 5 * l.unlayered_faces < on, "{l:?}");
    assert!(wall > on + l.unlayered_faces, "the sides of the stacks beside the bare faces are the wall's too");
    let told = made.warnings.iter().filter(|w| w.contains("have no prism layers") && w.contains(&format!("at {} only layers under 3% of the cell above them", l.left_out))).count();
    assert_eq!(told, 1, "{:?}", made.warnings);
    let q = made.quality.detail.as_ref().unwrap();
    assert!(made.quality.bad_cells == 0 && q.ok(), "{q:?}");
    // none is left
    let mut after = l.clone();
    let again = leave_out_lowest(made.mesh.clone(), &["Part/surface".into()], &mut after).unwrap();
    assert_eq!((again.n_cells(), &after), (made.mesh.n_cells(), l));
}

/// Five layers that start at y⁺ = 1 are 0.2 mm high in all, under cells of 50 mm. Where a wall face lies folded over an edge, the sides of the thin
/// cells on it lie off their plane by hundreds of their thicknesses. One that leaned by 47° was taken for the top of its cell, and got a velocity
/// that rose across the layers for all that way: the flow round a car was lost in 31 iterations, that round a house in 25.
#[test]
fn a_wind_over_layers_as_flat_as_paper_is_not_lost() {
    let mesh = meshed(5, &AutoMeshControls { y_plus: Some(1.0), ..Default::default() }).mesh;
    let setup: Setup = serde_json::from_value(json!({
        "materials": [{"name": "Air", "density": 1.225, "viscosity": 1.8375e-5}],
        "physics": [{"name": "Air", "phases": {"type": "single", "material": "Air"}, "time": "steady", "turbulence": "k_omega_sst",
                     "wall_treatment": "all_y_plus", "gravity": null, "initial": {"type": "uniform", "velocity": [30.0, 0.0, 0.0]}}],
        "regions": [{"name": "Tunnel", "physics": "Air", "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": [
            {"name": "Wind", "surfaces": ["domain/x-"], "type": "inlet", "speed": 30.0, "direction": [1.0, 0.0, 0.0]},
            {"name": "Out", "surfaces": ["domain/x+"], "type": "outlet", "pressure": 0.0},
            {"name": "Sides", "surfaces": ["domain/y-", "domain/y+", "domain/z-", "domain/z+"], "type": "wall", "slip": true},
            {"name": "Cross", "surfaces": ["Part/surface"], "type": "wall"}]}]
    }))
    .unwrap();
    let mut run = FvSolver::new(&setup, "Tunnel", mesh).unwrap();
    // no face that lies further off the plane of a thin cell than the cell is thick is reached across the layer
    let m = &run.flow.m;
    let (sf, mut far, mut most) = (m.mesh.face_areas(), 0, 0.0f64);
    for c in (0..m.n_cells()).filter(|&c| m.in_bent_layer(c)) {
        let faces = m.mesh.cell_faces(c);
        let wide = *faces.iter().max_by(|a, b| norm(sf[**a]).total_cmp(&norm(sf[**b]))).unwrap();
        let (n, thick) = (sf[wide].map(|x| x / norm(sf[wide])), m.mesh.cell_volumes()[c] / norm(sf[wide]));
        for &f in faces.iter().filter(|&&f| f < m.n_internal() && f != wide) {
            let to = sub(m.mesh.face_centres()[f], m.mesh.cell_centres()[c]);
            if dot(to, n).abs() > 1.01 * thick {
                far += 1;
                most = most.max(dot(to, n).abs() / thick);
                assert!(dot(m.way(f, c, to), n).abs() < 1e-9, "face {f} of cell {c} lies {} thicknesses off its plane", dot(to, n) / thick);
            }
        }
    }
    println!("{} cells, {far} faces lie up to {most:.0} thicknesses off the plane of their cell", m.n_cells());
    assert!(far > 100 && most > 50.0, "{far} faces, {most}");
    for it in 1..=40u32 {
        run.begin_step(1.0).unwrap();
        run.outer_iter(&[]).unwrap();
        run.end_step().unwrap();
        let f = &run.flow;
        let fastest = (0..f.m.n_cells()).map(|c| f.u.iter().map(|u| u.cells[c].powi(2)).sum::<f64>().sqrt()).fold(0.0, f64::max);
        if it.is_multiple_of(5) {
            println!("  iteration {it}: fastest {fastest:.1} m/s");
        }
        assert!(it < 20 || fastest < 60.0, "{fastest} m/s in a wind of 30 m/s at iteration {it}");
    }
}
