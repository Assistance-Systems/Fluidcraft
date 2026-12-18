// SPDX-License-Identifier: AGPL-3.0-or-later
//! A snapped wing: the wall faces after relaxing, and prism layers on them.
use fluidcraft_mesh::geom::{norm, sub};
use fluidcraft_mesh::layers::{add_layers, LayerSpec};
use fluidcraft_mesh::octree::{generate, OctreeSpec, Surface};
use fluidcraft_mesh::progress::Progress;
use fluidcraft_mesh::snap::snap_relaxed;
use fluidcraft_mesh::V3;

/// NACA 0012 of chord 1 extruded 0.5 along y, closed at both ends; outward-facing triangles.
pub fn wing(n: usize, span: f64) -> Vec<[V3; 3]> {
    let half = |x: f64| 5.0 * 0.12 * (0.2969 * x.sqrt() - 0.1260 * x - 0.3516 * x * x + 0.2843 * x.powi(3) - 0.1015 * x.powi(4));
    let xs: Vec<f64> = (0..=n).map(|i| 0.5 * (1.0 - (std::f64::consts::PI * i as f64 / n as f64).cos())).collect();
    let mut pts: Vec<[f64; 2]> = xs.iter().rev().map(|&x| [x, half(x)]).collect();
    pts.extend(xs.iter().skip(1).take(n - 1).map(|&x| [x, -half(x)]));
    let m = pts.len();
    let p = |i: usize, y: f64| -> V3 { [pts[i % m][0], y, pts[i % m][1]] };
    let mut t = Vec::new();
    for i in 0..m {
        t.push([p(i, 0.0), p(i, span), p(i + 1, span)]);
        t.push([p(i, 0.0), p(i + 1, span), p(i + 1, 0.0)]);
    }
    for i in 1..m - 1 {
        t.push([p(0, 0.0), p(i + 1, 0.0), p(i, 0.0)]);
        t.push([p(0, span), p(i, span), p(i + 1, span)]);
    }
    t
}

fn aspects(m: &fluidcraft_mesh::PolyMesh, patch: &str) -> Vec<f64> {
    let mut v = Vec::new();
    for f in m.patch(patch).unwrap().faces() {
        let pts = m.face(f);
        let e: Vec<f64> = (0..pts.len()).map(|i| norm(sub(m.points()[pts[i]], m.points()[pts[(i + 1) % pts.len()]]))).collect();
        let (lo, hi) = (e.iter().cloned().fold(f64::INFINITY, f64::min), e.iter().cloned().fold(0.0, f64::max));
        v.push(lo / hi.max(1e-300));
    }
    v.sort_by(|a, b| a.partial_cmp(b).unwrap());
    v
}

/// The wing meshed with the automated mesher's steps: octree, snap with relaxation.
fn snapped_wing(relax: usize) -> fluidcraft_mesh::PolyMesh {
    let tris = wing(160, 0.4);
    let mut spec = OctreeSpec::new([-1.0, -0.5, -1.0], [2.0, 1.0, 1.0], 0.25);
    spec.surfaces.push(Surface { name: "wing".into(), triangles: tris.clone(), size: Some(0.03125), remove_inside: true });
    let mut m = generate(&spec).unwrap().mesh;
    snap_relaxed(&mut m, &[("wing", &tris)], 3, relax, &Progress::NONE).unwrap();
    m
}

fn slivers(m: &fluidcraft_mesh::PolyMesh) -> (usize, usize) {
    let a = aspects(m, "wing");
    (a.iter().filter(|&&r| r < 0.3).count(), a.len())
}

#[test]
fn relaxing_the_wall_takes_the_slivers_out_of_a_snapped_wing() {
    // snapping the staircase onto the shallow surface leaves wall faces a fraction as wide as they are long
    let (before, n) = slivers(&snapped_wing(0));
    let (after, _) = slivers(&snapped_wing(30));
    println!("wall faces below 0.3 shortest/longest edge: {before} of {n} before relaxing, {after} after");
    assert!(before > 0 && after * 4 <= before.max(4), "{before} slivers before, {after} after");
    assert!(after * 50 <= n, "{after} of {n} wall faces are slivers after relaxing");
}

#[test]
fn a_wing_gets_layers_on_most_wall_faces_and_no_bad_cell() {
    let m = snapped_wing(30);
    let walls = m.patch("wing").unwrap().len;
    let before = fluidcraft_mesh::quality::check(&m);
    let ls = LayerSpec { patches: vec!["wing".into()], layers: 10, first: 3.4e-5, ratio: 1.46, max_fraction: 0.5, max_lean_deg: 90.0, max_non_orthogonality: 70.0 };
    let (l, r) = add_layers(&m, &ls).unwrap();
    let q = fluidcraft_mesh::quality::check(&l);
    println!("{r:?}\n{q}\nbefore {before}");
    assert!(q.ok() && q.n_negative_volumes == 0, "{q}");
    // no cell beside a stack above the limit (the base mesh's own faces stay as they were)
    assert!(q.max_non_orthogonality <= before.max_non_orthogonality.max(70.0) + 1e-6, "{q}");
    assert!(fluidcraft_mesh::quality::bad_cells(&l).iter().filter(|b| **b).count() <= fluidcraft_mesh::quality::bad_cells(&m).iter().filter(|b| **b).count());
    // every layered wall face has all its layers; some at the sharp trailing edge stay bare
    assert_eq!(r.prism_cells, 10 * (walls - r.unlayered_faces));
    assert!(r.unlayered_faces * 100 <= 6 * walls, "{} of {walls} wall faces without layers", r.unlayered_faces);
}
