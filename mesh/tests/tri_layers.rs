// SPDX-License-Identifier: AGPL-3.0-or-later
//! Prism layers grown from flat triangles on a snapped sphere.
use fluidcraft_mesh::layers::{add_layers, LayerSpec};
use fluidcraft_mesh::octree::{generate, OctreeSpec, Surface};
use fluidcraft_mesh::snap::snap;

use fluidcraft_mesh::V3;

/// A UV sphere of radius `r`, outward-facing.
fn sphere(c: V3, r: f64, n: usize) -> Vec<[V3; 3]> {
    let pt = |i: usize, j: usize| {
        let th = std::f64::consts::PI * i as f64 / n as f64;
        let ph = 2.0 * std::f64::consts::PI * j as f64 / (2 * n) as f64;
        [
            c[0] + r * th.sin() * ph.cos(),
            c[1] + r * th.sin() * ph.sin(),
            c[2] + r * th.cos(),
        ]
    };
    let mut t = Vec::new();
    for i in 0..n {
        for j in 0..2 * n {
            let (a, b, cc, d) = (pt(i, j), pt(i + 1, j), pt(i + 1, j + 1), pt(i, j + 1));
            if i > 0 {
                t.push([a, b, d]);
            }
            if i + 1 < n {
                t.push([b, cc, d]);
            }
        }
    }
    t
}


#[test]
fn thin_layers_on_a_snapped_sphere_with_and_without_triangles() {
    let tris = sphere([0.0; 3], 0.5, 48);
    let mut spec = OctreeSpec::new([-2.0; 3], [2.0; 3], 0.5);
    spec.surfaces.push(Surface { name: "ball".into(), triangles: tris.clone(), size: Some(0.0625), remove_inside: true });
    let mut m = generate(&spec).unwrap().mesh;
    snap(&mut m, &[("ball", &tris)], 3);
    let grow = |tri: bool| {
        let ls = LayerSpec { patches: vec!["ball".into()], layers: 8, first: 1e-6, ratio: 1.5, max_fraction: 0.5, max_lean_deg: 90.0, triangulate_walls: tri };
        add_layers(&m, &ls).unwrap()
    };
    let (quads, rq) = grow(false);
    let (tris, rt) = grow(true);
    let (qq, qt) = (fluidcraft_mesh::quality::check(&quads), fluidcraft_mesh::quality::check(&tris));
    println!("quads: {rq:?}\n{qq}\ntriangles: {rt:?}\n{qt}");
    // flat triangular bases keep the micrometre stacks from folding where quads cannot
    assert!(qt.ok() && qt.n_negative_volumes == 0);
    // no cell next to a stack is above 70° (the faces that would be get no layers instead)
    assert!(qt.max_non_orthogonality < 70.0 + 1e-9, "{qt}");
    assert!(rt.prism_cells > 0 && rt.unlayered_faces > 0);
}
