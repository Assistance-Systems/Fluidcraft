// SPDX-License-Identifier: AGPL-3.0-or-later
//! The wall of an automated mesh: its faces are as large as asked for and none is a needle, and whole prism layers
//! cover it.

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

/// A flat wall just past the side of a cell takes the fine cells that hold it into the part with it. The cells beside
/// them, twice as large, were its wall then: so it was with one wall of four, by the last digits of where it stood.
#[test]
fn a_flat_wall_has_cells_of_its_size_wherever_it_stands() {
    for k in 1..5 {
        let size = [1.0, 0.4 + 0.02 * k as f64, 0.3 + 0.03 * k as f64];
        // a corner has one bit for each axis; each side as two triangles
        let sides = [[0, 4, 6, 2], [1, 3, 7, 5], [0, 1, 5, 4], [2, 6, 7, 3], [0, 2, 3, 1], [4, 5, 7, 6]];
        let corner = |c: usize| [0, 1, 2].map(|a| if c >> a & 1 == 1 { size[a] } else { 0.0 });
        let parts: Vec<_> = sides.iter().enumerate().map(|(i, q)| (format!("Box/{i}"), [[q[0], q[1], q[2]], [q[0], q[2], q[3]]].map(|t| t.map(corner)).to_vec())).collect();
        let flow = Flow { speed: 30.0, nu: 1.46e-5, y_plus: 1.0, resolve_wall: false, inviscid: false };
        let plan = plan_with(&parts, &Domain::automatic(), 0.5, 0, &AutoMeshControls::default(), flow).unwrap();
        let m = generate(&plan).unwrap();
        let [x, y, z] = plan.grid().cell_size(plan.surface_size.value);
        let sf = m.mesh.face_areas();
        let largest: Vec<f64> = parts.iter().map(|(n, _)| m.mesh.patch(n).unwrap().faces().map(|f| norm(sf[f])).fold(0.0, f64::max) / x.max(y).max(z).powi(2)).collect();
        println!("{size:?}: {} cells, the largest face of each side in cells: {largest:.2?}", m.mesh.n_cells());
        assert!(largest.iter().all(|a| *a < 2.0), "{size:?}: {largest:.2?}");
    }
}

/// The car of Ahmed, Ramm and Faltin (SAE 840300) by its surfaces: 1.044 m long with a rear that slopes by 25°, the
/// edges of its nose rounded by 100 mm, on four legs over the ground.
fn car() -> Vec<(String, Vec<[V3; 3]>)> {
    const N: usize = 12;
    let (length, half, z0, height, r) = (1.044, 0.1945, 0.05, 0.288, 0.1);
    let z1 = z0 + height;
    let (sin, cos) = 25f64.to_radians().sin_cos();
    let (edge, low) = (length - 0.222 * cos, z1 - 0.222 * sin);
    // how far the nose has turned at each of its lines, from one side to the other, and where the line lies
    let turn = |i: usize| (if i <= N { i as f64 - N as f64 } else { i as f64 - N as f64 - 1.0 }) * std::f64::consts::FRAC_PI_2 / N as f64;
    let at = |half: f64, i: usize| (if i <= N { r - half } else { half - r }) + r * turn(i).sin();
    let (y, z) = (|i: usize| at(half, i), |j: usize| z0 + 0.5 * height + at(0.5 * height, j));
    let on_nose = |i: usize, j: usize| [r - r * turn(i).abs().max(turn(j).abs()).cos(), y(i), z(j)];
    let fan = |p: V3, ring: Vec<V3>| ring.windows(2).map(|w| [p, w[0], w[1]]).collect::<Vec<_>>();
    let last = 2 * N + 1;
    let mut nose = vec![];
    for (i, j) in (0..last).flat_map(|i| (0..last).map(move |j| (i, j))) {
        let [a, b, c, d] = [on_nose(i, j), on_nose(i + 1, j), on_nose(i + 1, j + 1), on_nose(i, j + 1)];
        // the two roundings meet along the diagonal at the corners
        nose.extend(if i.max(j) < N || i.min(j) > N { [[a, c, b], [a, d, c]] } else { [[a, d, b], [b, d, c]] });
    }
    let side = |s: f64| fan([length, s, z0], (0..=last).map(|j| [r, s, z(j)]).chain([[edge, s, z1], [length, s, low]]).collect());
    let across = |x: f64, h: f64| fan([x, -half, h], (0..=last).map(|i| [r, y(i), h]).chain([[x, half, h]]).collect());
    let quad = |a: V3, b: V3, c: V3, d: V3| vec![[a, b, c], [a, c, d]];
    let leg = |x: f64, s: f64| {
        let ring = move |k: usize, h: f64| {
            let (v, u) = (std::f64::consts::TAU * (k % 24) as f64 / 24.0).sin_cos();
            [x + 0.015 * u, s + 0.015 * v, h]
        };
        (0..24).flat_map(move |k| {
            let [a, b, c, d] = [ring(k, 0.0), ring(k + 1, 0.0), ring(k + 1, 0.07), ring(k, 0.07)];
            [[a, b, c], [a, c, d], [[x, s, 0.0], b, a], [[x, s, 0.07], d, c]]
        })
    };
    let sides = [
        ("nose", nose),
        ("sides", [side(-half), side(half)].concat()),
        ("roof", across(edge, z1)),
        ("floor", across(length, z0)),
        ("slant", quad([edge, -half, z1], [length, -half, low], [length, half, low], [edge, half, z1])),
        ("base", quad([length, -half, low], [length, -half, z0], [length, half, z0], [length, half, low])),
        ("legs", [0.202, 0.672].iter().flat_map(|&x| [-0.1635, 0.1635].map(|s| (x, s))).flat_map(|(x, s)| leg(x, s)).collect()),
    ];
    // (points that are one have one place, to the last digit)
    sides.map(|(name, tris)| (format!("Car/{name}"), tris.into_iter().map(|t| t.map(|p| p.map(|v: f64| (v * 1e9).round() / 1e9))).collect())).into()
}

/// The layers are thinned where they are in trouble and stay whole on the rest of the car. Two cells inside the mesh that
/// no thinner layer would have helped once halved them everywhere, and the car lost four tenths of its lift.
#[test]
fn a_car_has_whole_layers_away_from_its_corners() {
    let mut domain = Domain::automatic();
    domain.z_min = 0.0;
    let flow = Flow { speed: 40.0, nu: 1.5e-5, y_plus: 30.0, resolve_wall: false, inviscid: false };
    let plan = plan_with(&car(), &domain, 1.044 / 4.0, 10, &AutoMeshControls::default(), flow).unwrap();
    let m = generate(&plan).unwrap();
    println!("{} cells, first layer {:.3e} m, {:?}, {:?}", m.mesh.n_cells(), plan.first_layer.value, m.quality, m.layers);
    assert!(m.layers.unlayered_faces < 10 && m.quality.max_non_orthogonality < 89.0, "{:?}, {:?}", m.layers, m.quality);
    let (vol, sf, own) = (m.mesh.cell_volumes(), m.mesh.face_areas(), m.mesh.owner());
    for name in ["sides", "roof", "floor", "slant", "base"] {
        let mut height: Vec<f64> = m.mesh.patch(&format!("Car/{name}")).unwrap().faces().map(|f| vol[own[f]] / norm(sf[f])).collect();
        height.sort_by(f64::total_cmp);
        let whole = height.iter().filter(|h| **h > 0.9 * plan.first_layer.value).count();
        println!("{name}: {whole} of {} faces, median {:.3e} m", height.len(), height[height.len() / 2]);
        assert!(whole * 10 > height.len() * 8, "{name}: {whole} of {}", height.len());
    }
}
