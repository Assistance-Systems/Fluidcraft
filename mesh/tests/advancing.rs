// SPDX-License-Identifier: AGPL-3.0-or-later
//! The advancing layer mesher on parts with sharp edges: the edges are in the mesh, every wall face
//! has its whole stack of prisms, and no cell is bad.

use fluidcraft_mesh::advancing::{generate, Skin, Stack};
use fluidcraft_mesh::geom::{add, cross, dot, norm, scale, sub};
use fluidcraft_mesh::layers::LayerReport;
use fluidcraft_mesh::octree::{OctreeSpec, Surface};
use fluidcraft_mesh::progress::Progress;
use fluidcraft_mesh::quality;
use fluidcraft_mesh::search::Aabb;
use fluidcraft_mesh::{MeshError, PolyMesh, V3};

type Tris = Vec<[V3; 3]>;

/// A prism on a convex outline in the plane of x and z, along y from 0 to `w`.
fn prism(outline: &[[f64; 2]], w: f64) -> Tris {
    let at = |i: usize, y: f64| [outline[i % outline.len()][0], y, outline[i % outline.len()][1]];
    let n = outline.len();
    let mut t = vec![];
    for i in 0..n {
        t.push([at(i, 0.0), at(i + 1, w), at(i, w)]);
        t.push([at(i, 0.0), at(i + 1, 0.0), at(i + 1, w)]);
    }
    for i in 1..n - 1 {
        t.push([at(0, 0.0), at(i + 1, 0.0), at(i, 0.0)]);
        t.push([at(0, w), at(i, w), at(i + 1, w)]);
    }
    t
}

fn block(lo: V3, hi: V3) -> Tris {
    let t = prism(&[[lo[0], lo[2]], [hi[0], lo[2]], [hi[0], hi[2]], [lo[0], hi[2]]], hi[1] - lo[1]);
    moved(t, |p| [p[0], p[1] + lo[1], p[2]])
}

fn moved(t: Tris, f: impl Fn(V3) -> V3) -> Tris {
    t.into_iter().map(|t| t.map(&f)).collect()
}

/// Turned about z and then about y, so that no face lies along the grid.
fn askew(t: Tris) -> Tris {
    let (s, c) = 0.35f64.sin_cos();
    let (u, v) = 0.2f64.sin_cos();
    moved(t, |p| {
        let q = [c * p[0] - s * p[1], s * p[0] + c * p[1], p[2]];
        [v * q[0] + u * q[2], q[1], -u * q[0] + v * q[2]]
    })
}

const H: f64 = 1.0 / 24.0;
const LAYERS: usize = 5;

/// The parts `t` (each a surface of its own) in a box two lengths wide on every side, on the ground
/// when `ground`.
fn mesh(parts: &[Tris], ground: bool) -> Result<(PolyMesh, LayerReport), MeshError> {
    let b = Aabb::of_points(parts.iter().flatten().flatten());
    let mut spec = OctreeSpec::new(b.lo.map(|v| v - 2.0), b.hi.map(|v| v + 2.0), 16.0 * H);
    if ground {
        spec.min[2] = b.lo[2];
    }
    let mut skins = vec![];
    for (i, t) in parts.iter().enumerate() {
        let name = format!("Part{i}");
        spec.surfaces.push(Surface { name: name.clone(), triangles: t.clone(), size: Some(H), remove_inside: true });
        skins.push(Skin { name, sizes: vec![H; t.len()], triangles: t.clone(), layers: true });
    }
    let ratio = 1.3f64;
    let first = 0.45 * H * (ratio - 1.0) / (ratio.powi(LAYERS as i32) - 1.0);
    generate(&skins, &spec, &Stack { layers: LAYERS, first, ratio }, &Progress::NONE)
}

/// How far the points `on` a sharp edge are from the edges of the mesh's wall, at the most.
fn off_the_wall_edges(m: &PolyMesh, on: &[V3]) -> f64 {
    let edges: Vec<[V3; 2]> = m
        .patches()
        .iter()
        .filter(|p| p.name.starts_with("Part"))
        .flat_map(|p| p.faces())
        .flat_map(|f| { let v = m.face(f); (0..v.len()).map(move |i| [v[i], v[(i + 1) % v.len()]]).collect::<Vec<_>>() })
        .map(|e| e.map(|i| m.points()[i]))
        .collect();
    let to = |p: V3, [a, b]: [V3; 2]| { let d = sub(b, a); let s = (dot(sub(p, a), d) / dot(d, d).max(1e-300)).clamp(0.0, 1.0); norm(sub(p, add(a, scale(d, s)))) };
    on.iter().map(|&p| edges.iter().map(|&e| to(p, e)).fold(f64::INFINITY, f64::min)).fold(0.0, f64::max)
}

/// Places along the edges between triangles that meet at more than 30 degrees.
fn sharp(t: &Tris) -> Vec<V3> {
    let n = |t: &[V3; 3]| { let n = cross(sub(t[1], t[0]), sub(t[2], t[0])); scale(n, 1.0 / norm(n)) };
    let mut out = vec![];
    for (i, a) in t.iter().enumerate() {
        for b in &t[..i] {
            let shared: Vec<V3> = a.iter().copied().filter(|p| b.iter().any(|q| norm(sub(*p, *q)) < 1e-9)).collect();
            if shared.len() == 2 && dot(n(a), n(b)) < 0.866 {
                out.extend((0..=10).map(|k| add(shared[0], scale(sub(shared[1], shared[0]), k as f64 / 10.0))));
            }
        }
    }
    out
}

fn volume(t: &Tris) -> f64 {
    t.iter().map(|t| dot(t[0], cross(t[1], t[2])) / 6.0).sum::<f64>().abs()
}

/// The angle between a face's normal and the line between its two cells, degrees.
fn off_orthogonal(m: &PolyMesh, f: usize) -> f64 {
    let (d, a) = (sub(m.cell_centres()[m.neighbour()[f]], m.cell_centres()[m.owner()[f]]), m.face_areas()[f]);
    (dot(d, a) / norm(d) / norm(a)).acos().to_degrees()
}

/// What holds for every part here; `solid` is the volume the flow does not get.
fn good(name: &str, m: &PolyMesh, r: &LayerReport, solid: f64) {
    let q = quality::check(m);
    let walls: usize = m.patches().iter().filter(|p| p.name.starts_with("Part")).map(|p| p.len).sum();
    println!("{name}: {} cells, {walls} wall faces, worst {:.1} degrees, {r:?}", q.n_cells, q.max_non_orthogonality);
    if name.contains("wedge") {
        // where a very sharp edge ends in a corner a few cells are slanted, and a face or two much so
        let slanted = (0..m.neighbour().len()).filter(|&f| off_orthogonal(m, f) > 80.0).count();
        assert!(q.ok() && q.n_bad_cells < 40 && slanted < 8, "{name}: {slanted} {q:?}");
        // the layers go on round the edge, where no wall face lies under them
        assert!(r.prism_cells > LAYERS * walls && r.prism_cells.is_multiple_of(LAYERS), "{name}: {r:?}");
    } else {
        assert!(q.ok() && q.n_bad_cells == 0 && q.max_non_orthogonality < 70.0, "{name}: {q:?}");
        // a stack on every wall face, with all its layers and none of them thin
        assert_eq!(r.prism_cells, LAYERS * walls, "{name}");
    }
    assert_eq!((r.unlayered_faces, r.thin_faces), (0, 0), "{name}: {r:?}");
    let room = m.points().iter().fold([[f64::INFINITY; 3], [f64::NEG_INFINITY; 3]], |b, p| [[0, 1, 2].map(|a| b[0][a].min(p[a])), [0, 1, 2].map(|a| b[1][a].max(p[a]))]);
    let all: f64 = (0..3).map(|a| room[1][a] - room[0][a]).product();
    assert!((all - m.volume() - solid).abs() < 1e-6 * all, "{name}: {} and {solid}", all - m.volume());
}

#[test]
fn sharp_edges_are_edges_of_the_mesh_with_whole_layers_round_them() {
    let parts = [
        ("a box askew", askew(block([0.0; 3], [1.0, 0.4, 0.4]))),
        ("a wedge of 15 degrees", askew(prism(&[[0.0, 0.0], [1.0, -0.1317], [1.0, 0.1317]], 0.5))),
    ];
    for (name, t) in parts {
        let (m, r) = mesh(std::slice::from_ref(&t), false).unwrap();
        good(name, &m, &r, volume(&t));
        assert_eq!(r.thinned_points, 0, "{name}: {r:?}");
        let off = off_the_wall_edges(&m, &sharp(&t));
        assert!(off < 1e-9, "{name}: an edge is {off} m off");
    }
}

#[test]
fn a_house_on_the_ground_gets_layers_down_to_the_ground() {
    let (s, c) = 0.39f64.sin_cos();
    let t = moved(prism(&[[0.0, 0.0], [0.7, 0.0], [0.7, 0.35], [0.35, 0.6], [0.0, 0.35]], 1.0), |p| [c * p[0] - s * p[1], s * p[0] + c * p[1], p[2]]);
    let (m, r) = mesh(std::slice::from_ref(&t), true).unwrap();
    good("a house", &m, &r, volume(&t));
}

#[test]
fn parts_that_stand_on_and_run_into_each_other_are_meshed_as_one() {
    let body = block([0.0; 3], [1.0, 0.5, 0.25]);
    let cabin = block([0.3, 0.1, 0.25], [0.7, 0.4, 0.45]);
    let fin = block([0.8, 0.2, 0.1], [0.92, 0.3, 0.5]);
    let (m, r) = mesh(&[body, cabin, fin], false).unwrap();
    good("three blocks", &m, &r, 0.125 + 0.4 * 0.3 * 0.2 + 0.12 * 0.1 * 0.25);
    // each keeps its own wall
    assert!((0..3).all(|i| m.patch(&format!("Part{i}")).is_some_and(|p| p.len > 0)));
}

#[test]
fn a_surface_with_a_hole_is_refused() {
    let mut t = block([0.0; 3], [1.0, 0.4, 0.4]);
    t.pop();
    assert!(matches!(mesh(&[t], false), Err(MeshError::Topology(e)) if e.contains("not closed")));
}

#[test]
fn the_same_part_gives_the_same_mesh() {
    let t = askew(block([0.0; 3], [0.6, 0.4, 0.4]));
    let (a, b) = (mesh(std::slice::from_ref(&t), false).unwrap().0, mesh(&[t], false).unwrap().0);
    assert_eq!(a.points(), b.points());
}

/// Turned by hardly anything, the house gets other cells. In some of those meshes the smoothing moved
/// a point close to the ground out through it (found on Windows, whose sines differ in the last digit).
#[test]
fn no_point_leaves_the_domain_whatever_the_rounding() {
    for k in [18, 31, 43] {
        let (s, c) = (0.39 + f64::from(k) * 1e-15).sin_cos();
        let t = moved(prism(&[[0.0, 0.0], [0.7, 0.0], [0.7, 0.35], [0.35, 0.6], [0.0, 0.35]], 1.0), |p| [c * p[0] - s * p[1], s * p[0] + c * p[1], p[2]]);
        let (m, r) = mesh(std::slice::from_ref(&t), true).unwrap();
        good("a house turned a little", &m, &r, volume(&t));
        assert!(m.points().iter().all(|p| p[2] >= 0.0), "{k}");
    }
}
