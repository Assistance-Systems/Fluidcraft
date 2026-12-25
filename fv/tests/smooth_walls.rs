// SPDX-License-Identifier: AGPL-3.0-or-later
//! The wall of an automated mesh at Draft: none of its faces is a needle, and whole prism layers cover it.

use fluidcraft_case::setup::{AutoMeshControls, Domain};
use fluidcraft_fv::auto_mesh::{generate, plan_with, AutoMesh, Flow};
use fluidcraft_mesh::geom::{norm, sub};
use fluidcraft_mesh::V3;

/// The mesh round a part 1 m long, in the open or on the ground.
fn mesh_round(part: Vec<[V3; 3]>, on_the_ground: bool) -> AutoMesh {
    let mut domain = Domain::automatic();
    if on_the_ground {
        domain.z_min = 0.0;
    }
    let flow = Flow { speed: 30.0, nu: 1.46e-5, y_plus: 1.0, resolve_wall: true, inviscid: false };
    generate(&plan_with(&[("Part/surface".into(), part)], &domain, 0.5, 5, &AutoMeshControls::default(), flow).unwrap()).unwrap()
}

/// The narrowest of the part's wall faces: its width as a share of its length.
fn narrowest(m: &AutoMesh) -> f64 {
    let (x, sf) = (m.mesh.points(), m.mesh.face_areas());
    let share = |f: usize| {
        let face = m.mesh.face(f);
        let longest = face.iter().flat_map(|&a| face.iter().map(move |&b| norm(sub(x[a], x[b])))).fold(0.0, f64::max);
        norm(sf[f]) / (longest * longest)
    };
    m.mesh.patch("Part/surface").unwrap().faces().map(share).fold(f64::INFINITY, f64::min)
}

/// A lens is nearly in line with the cells over most of its surface, with a step of the mesh here and there.
/// Where the surface slopes along a step, its two long sides have their places on one line. They were held back a
/// hair's width apart, and the layers on that needle were crushed or missing: 1366 points had them at a hundredth of
/// their height, and 8 faces had none.
#[test]
fn a_lens_is_covered_by_whole_layers() {
    const N: usize = 48;
    let at = |i: usize, j: usize| -> V3 {
        let (s, c) = (std::f64::consts::PI * i as f64 / N as f64).sin_cos();
        let (v, u) = (std::f64::consts::PI * (j % (2 * N)) as f64 / N as f64).sin_cos();
        // (both poles to the last digit)
        let s = if i % N == 0 { 0.0 } else { s };
        [-0.5 * c, 0.5 * s * u, 0.1 * s * v]
    };
    let mut lens = vec![];
    for i in 0..N {
        for j in 0..2 * N {
            let [a, b, c, d] = [at(i, j), at(i, j + 1), at(i + 1, j + 1), at(i + 1, j)];
            lens.extend((i > 0).then_some([a, b, c]).into_iter().chain((i + 1 < N).then_some([a, c, d])));
        }
    }
    let m = mesh_round(lens, false);
    let (q, l) = (&m.quality, &m.layers);
    println!("{:.3}, {q:?}, {:?}, {l:?}", narrowest(&m), m.snap);
    assert_eq!((l.unlayered_faces, l.thinned_points, q.bad_cells), (0, 0, 0), "{l:?}");
    assert!(narrowest(&m) > 0.2 && q.max_non_orthogonality < 70.0, "{} {q:?}", narrowest(&m));
}

/// The ridge of a house in the middle of its domain lies on a line of the mesh, and the top step under it is two
/// cells wide. Its middle and both of its corners used to go onto the ridge: two rows of wall faces along it a
/// thousandth of a cell wide, with a stack of layers on each.
#[test]
fn the_ridge_of_a_roof_has_one_row_of_points() {
    let gable: [[f64; 2]; 5] = [[-0.3, 0.0], [0.3, 0.0], [0.3, 0.3], [0.0, 0.5], [-0.3, 0.3]];
    let at = |i: usize, x: f64| [x, gable[i % 5][0], gable[i % 5][1]];
    let mut house = vec![];
    for i in 0..5 {
        house.extend([[at(i, -0.5), at(i + 1, -0.5), at(i + 1, 0.5)], [at(i, -0.5), at(i + 1, 0.5), at(i, 0.5)]]);
    }
    for i in 1..4 {
        house.extend([[at(0, 0.5), at(i, 0.5), at(i + 1, 0.5)], [at(0, -0.5), at(i + 1, -0.5), at(i, -0.5)]]);
    }
    let m = mesh_round(house, true);
    println!("{:.3}, {:?}, {:?}, {:?}", narrowest(&m), m.quality, m.snap, m.layers);
    assert_eq!((m.layers.unlayered_faces, m.layers.thinned_points, m.quality.bad_cells), (0, 0, 0), "{:?}", m.layers);
    assert!(narrowest(&m) > 0.2, "{}", narrowest(&m));
    // the ridge is still an edge of the mesh, from gable to gable
    let on: std::collections::BTreeSet<i64> =
        m.mesh.points().iter().filter(|p| p[1].abs() < 1e-9 && (p[2] - 0.5).abs() < 1e-9 && p[0].abs() < 0.5 + 1e-9).map(|p| (p[0] * 1e6).round() as i64).collect();
    let widest = on.iter().zip(on.iter().skip(1)).map(|(a, b)| b - a).max().unwrap();
    assert!(on.first() == Some(&-500_000) && on.last() == Some(&500_000) && widest < 70_000, "{on:?}");
}
