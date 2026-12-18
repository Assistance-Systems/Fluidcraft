// SPDX-License-Identifier: AGPL-3.0-or-later
//! Prism layers on a snapped sphere: micrometre stacks on warped wall faces.
use fluidcraft_mesh::layers::{add_layers, LayerSpec};
use fluidcraft_mesh::octree::{generate, OctreeSpec, Surface};
use fluidcraft_mesh::progress::Progress;
use fluidcraft_mesh::snap::snap_relaxed;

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


/// A sphere of radius 0.5 meshed with 0.0625 wall cells, snapped (and relaxed when asked).
fn snapped_sphere(relax: usize) -> fluidcraft_mesh::PolyMesh {
    let tris = sphere([0.0; 3], 0.5, 48);
    let mut spec = OctreeSpec::new([-2.0; 3], [2.0; 3], 0.5);
    spec.surfaces.push(Surface { name: "ball".into(), triangles: tris.clone(), size: Some(0.0625), remove_inside: true });
    let mut m = generate(&spec).unwrap().mesh;
    snap_relaxed(&mut m, &[("ball", &tris)], 3, relax, &Progress::NONE).unwrap();
    m
}

fn spec(first: f64, max_non_orthogonality: f64) -> LayerSpec {
    LayerSpec { patches: vec!["ball".into()], layers: 8, first, ratio: 1.5, max_fraction: 0.5, max_lean_deg: 90.0, max_non_orthogonality }
}

#[test]
fn micrometre_layers_on_a_snapped_sphere_cover_every_wall_face() {
    // a first layer of a micrometre is thinner than the warp of the snapped wall faces: the
    // centre of such a thin cell must stay between its faces (it sits at their mean, not at the
    // volume centroid, which lies far off the wall), or the prisms over the worst faces fold
    let m = snapped_sphere(0);
    let (l, r) = add_layers(&m, &spec(1e-6, 89.0)).unwrap();
    let q = fluidcraft_mesh::quality::check(&l);
    println!("{r:?}\n{q}");
    assert!(q.ok() && q.n_negative_volumes == 0, "{q}");
    assert_eq!(r.unlayered_faces, 0, "{r:?}");
    assert_eq!(r.prism_cells, 8 * m.patch("ball").unwrap().len);
}

#[test]
fn layers_on_a_relaxed_sphere_keep_every_cell_under_70_degrees() {
    let m = snapped_sphere(20);
    let walls = m.patch("ball").unwrap().len;
    let before = fluidcraft_mesh::quality::check(&m);
    for first in [1e-6, 1e-4] {
        let (l, r) = add_layers(&m, &spec(first, 70.0)).unwrap();
        let q = fluidcraft_mesh::quality::check(&l);
        println!("first {first:e}: {r:?}\n{q}\nbefore {before}");
        assert!(q.ok() && q.n_negative_volumes == 0, "{q}");
        // no worse than the mesh the layers grew on
        assert!(q.max_non_orthogonality <= before.max_non_orthogonality.max(70.0) + 1e-6, "{q}");
        // the wall cells of this coarse sphere are tilted against their wall faces, a third of them past 70°: those stay bare
        assert!(r.prism_cells > 0 && r.unlayered_faces * 2 <= walls, "{} of {walls} faces bare", r.unlayered_faces);
    }
}
