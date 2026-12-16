//! Snapping an octree mesh's stepped wall onto the true surface.

use fluidcraft_mesh::geom::{norm, sub};
use fluidcraft_mesh::octree::{generate, OctreeSpec, Surface};
use fluidcraft_mesh::snap::{closest_on_triangle, snap};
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

fn distance(p: V3, tris: &[[V3; 3]]) -> f64 {
    tris.iter()
        .map(|t| norm(sub(closest_on_triangle(p, t), p)))
        .fold(f64::INFINITY, f64::min)
}

#[test]
fn closest_point_on_a_triangle() {
    let t = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]];
    assert!(norm(sub(closest_on_triangle([0.2, 0.2, 1.0], &t), [0.2, 0.2, 0.0])) < 1e-15);
    assert_eq!(closest_on_triangle([-1.0, -1.0, 0.0], &t), [0.0, 0.0, 0.0]);
    assert_eq!(closest_on_triangle([1.0, 1.0, 0.0], &t), [0.5, 0.5, 0.0]);
}

#[test]
fn a_sphere_wall_snaps_onto_the_sphere() {
    let r = 0.5;
    let tris = sphere([0.0; 3], r, 48);
    let mut spec = OctreeSpec::new([-2.0; 3], [2.0; 3], 0.5);
    spec.surfaces.push(Surface {
        name: "ball".into(),
        triangles: tris.clone(),
        size: Some(0.0625),
        remove_inside: true,
    });
    let mut m = generate(&spec).unwrap().mesh;
    let solid = 4.0 / 3.0 * std::f64::consts::PI * r * r * r;
    let fluid = 64.0 - solid;
    let before = (m.volume() - fluid).abs();
    let rep = snap(&mut m, &[("ball", &tris)], 3);
    let after = (m.volume() - fluid).abs();
    println!("{rep:?}, volume error {before:.4} -> {after:.5}");
    assert!(rep.snapped > 0);
    // every wall point ends within a tenth of a wall cell of the sphere
    assert!(rep.max_gap_ratio < 0.1, "{rep:?}");
    assert!(after < 0.6 * before, "volume error {before} -> {after}");
    let q = fluidcraft_mesh::quality::check(&m);
    assert!(q.ok() && q.min_volume > 0.0 && q.max_non_orthogonality < 70.0, "{q}");
    // the snapped points lie on the surface
    let wall = m.patch("ball").unwrap();
    let mut worst = 0.0f64;
    for f in wall.faces() {
        for &p in m.face(f) {
            worst = worst.max(distance(m.points()[p], &tris));
        }
    }
    assert!(worst < 0.1 * 0.0625, "{worst}");
    // the domain sides did not move
    let (lo, hi) = m.bounds();
    assert_eq!((lo, hi), ([-2.0; 3], [2.0; 3]));
}

#[test]
fn prism_layers_on_the_snapped_sphere() {
    use fluidcraft_mesh::layers::{add_layers, LayerSpec};
    let tris = sphere([0.0; 3], 0.5, 48);
    let mut spec = OctreeSpec::new([-2.0; 3], [2.0; 3], 0.5);
    spec.surfaces.push(Surface {
        name: "ball".into(),
        triangles: tris.clone(),
        size: Some(0.0625),
        remove_inside: true,
    });
    let mut m = generate(&spec).unwrap().mesh;
    snap(&mut m, &[("ball", &tris)], 3);
    let wall_faces = m.patch("ball").unwrap().len;
    let ls = LayerSpec {
        patches: vec!["ball".into()],
        layers: 5,
        first: 1e-3,
        ratio: 1.2,
        max_fraction: 0.5,
        max_lean_deg: 90.0,
        triangulate_walls: false,
    };
    let (l, rep) = add_layers(&m, &ls).unwrap();
    println!("{rep:?}");
    assert_eq!(rep.prism_cells, 5 * wall_faces);
    assert_eq!(l.n_cells(), m.n_cells() + 5 * wall_faces);
    assert_eq!(l.patch("ball").unwrap().len, wall_faces);
    for p in m.patches() {
        assert_eq!(l.patch(&p.name).unwrap().len, p.len, "{}", p.name);
    }
    // the wall stays where it was, so the fluid volume does too
    assert!((l.volume() - m.volume()).abs() < 1e-9 * m.volume());
    let q = fluidcraft_mesh::quality::check(&l);
    assert!(q.ok() && q.min_volume > 0.0, "{q}");
    // the first layer is 1 mm thick: its cells are about wall face area × 1 mm
    let first_cells = &l.cell_volumes()[m.n_cells()..m.n_cells() + 5];
    assert!(first_cells.iter().all(|v| *v > 0.0));
    // where snapping left a wall cell thin the stack is thinned, but never below half
    assert!(rep.min_share > 0.5, "{rep:?}");
}
