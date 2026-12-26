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
const RATIO: f64 = 1.3;

/// The parts `t` (each a surface of its own) in a box two lengths wide on every side, on the ground
/// when `ground`.
fn mesh(parts: &[Tris], ground: bool) -> Result<(PolyMesh, LayerReport), MeshError> {
    mesh_with(parts, ground, Stack { layers: LAYERS, first: first(), ratio: RATIO })
}

fn mesh_with(parts: &[Tris], ground: bool, stack: Stack) -> Result<(PolyMesh, LayerReport), MeshError> {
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
    generate(&skins, &spec, &stack, &Progress::NONE)
}

/// The thickness of the layer on the wall.
fn first() -> f64 {
    0.45 * H * (RATIO - 1.0) / (RATIO.powi(LAYERS as i32) - 1.0)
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

/// The volume of the box the mesh fills round the part.
fn room(m: &PolyMesh) -> f64 {
    let b = Aabb::of_points(m.points().iter());
    (0..3).map(|a| b.hi[a] - b.lo[a]).product()
}

/// The volume the part takes up in the mesh, by its wall. The room less the cells' volumes is that only roughly:
/// at a warped face a thin cell goes by the face's triangles and a thick one by its centre and area
/// (`cell_centre_volume` in `geom.rs`), and the little between the two is counted twice or not at all.
fn enclosed(m: &PolyMesh) -> f64 {
    let wall = m.patches().iter().filter(|p| p.name.starts_with("Part")).flat_map(|p| p.faces());
    let triangles = |f: usize| {
        let p: Vec<V3> = m.face(f).iter().map(|&i| m.points()[i]).collect();
        let middle = scale(p.iter().fold([0.0; 3], |s, &q| add(s, q)), 1.0 / p.len() as f64);
        (0..p.len()).map(move |i| [middle, p[i], p[(i + 1) % p.len()]]).collect::<Vec<_>>()
    };
    volume(&wall.flat_map(triangles).collect())
}

/// What a mesh is measured by here.
struct Marks {
    /// The share of the wall whose first layer has the thickness asked for, within a tenth.
    first: f64,
    /// How far off the part's volume may be: nothing with flat sides, a little where it is round.
    volume: f64,
    /// The least a cell may have of its neighbour's volume. Less where the layers are pressed together.
    change: f64,
    /// How many faces may be more than 70 degrees off orthogonal, none of them more than 110.
    slanted: usize,
    /// The share of the wall where the last layer may be under a fifth of the cell above it.
    tall: f64,
}

/// A part whose edges and corners have room round them.
const OPEN: Marks = Marks { first: 0.999, volume: 0.0, change: 0.004, slanted: 0, tall: 0.05 };

/// What holds for every part here; `solid` is the volume the flow does not get.
fn good(name: &str, m: &PolyMesh, r: &LayerReport, solid: f64, marks: &Marks) {
    let q = quality::check(m);
    let walls: Vec<usize> = m.patches().iter().filter(|p| p.name.starts_with("Part")).flat_map(|p| p.faces()).collect();
    let mut off: Vec<(f64, V3)> = (0..m.neighbour().len()).map(|f| (off_orthogonal(m, f), m.face_centres()[f])).filter(|o| o.0 > 70.0).collect();
    off.sort_by(|a, b| b.0.total_cmp(&a.0));
    let area = |f: usize| norm(m.face_areas()[f]);
    let whole: f64 = walls.iter().filter(|&&f| (m.cell_volumes()[m.owner()[f]] / area(f) / first() - 1.0).abs() < 0.1).map(|&f| area(f)).sum();
    let share = whole / walls.iter().map(|&f| area(f)).sum::<f64>();
    println!("{name}: {} cells, {} wall faces, worst {:.1} degrees, {} over 70, first layer {share:.4}, {r:?}", q.n_cells, walls.len(), q.max_non_orthogonality, off.len());
    let most = if marks.slanted > 0 { 110.0 } else { 70.0 };
    assert!(q.ok() && off.len() <= marks.slanted && q.max_non_orthogonality < most, "{name}: {} faces over 70 degrees, the worst {:.3?}", off.len(), &off[..off.len().min(8)]);
    assert!(share >= marks.first, "{name}: the first layer is right on {share} of the wall");
    // a stack on every wall face with all its layers, thick enough at the top for the core above it
    assert_eq!(r.prism_cells, LAYERS * walls.len(), "{name}: {r:?}");
    let above = r.handoff.unwrap();
    println!("    last layer {:.3} of the cell above at least, {} of {} below 0.2; volume change {:.4}, skewness {:.2}", above.min_ratio, above.below_target, above.columns, q.min_volume_change, q.max_skewness);
    assert!(above.columns == walls.len() && above.below_target as f64 <= marks.tall * above.columns as f64, "{name}: {above:?}");
    // no needles where a fan starts from an edge or a corner
    assert!(q.min_volume_change > marks.change, "{name}: a cell has {} of its neighbour's volume", q.min_volume_change);
    let (all, part) = (room(m), enclosed(m));
    assert!((part - solid).abs() < 1e-9 * all + marks.volume * solid, "{name}: {part} and {solid}");
    assert!((all - m.volume() - part).abs() < 1e-5 * all, "{name}: {} and {part} in a room of {all}", all - m.volume());
}

#[test]
fn sharp_edges_are_edges_of_the_mesh_with_whole_layers_round_them() {
    let parts = [
        ("a box askew", askew(block([0.0; 3], [1.0, 0.4, 0.4]))),
        ("a wedge of 15 degrees", askew(prism(&[[0.0, 0.0], [1.0, -0.1317], [1.0, 0.1317]], 0.5))),
    ];
    for (name, t) in parts {
        let (m, r) = mesh(std::slice::from_ref(&t), false).unwrap();
        good(name, &m, &r, volume(&t), &OPEN);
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
    good("a house", &m, &r, volume(&t), &OPEN);
}

#[test]
fn parts_that_stand_on_and_run_into_each_other_are_meshed_as_one() {
    let body = block([0.0; 3], [1.0, 0.5, 0.25]);
    let cabin = block([0.3, 0.1, 0.25], [0.7, 0.4, 0.45]);
    let fin = block([0.8, 0.2, 0.1], [0.92, 0.3, 0.5]);
    let (m, r) = mesh(&[body, cabin, fin], false).unwrap();
    good("three blocks", &m, &r, 0.125 + 0.4 * 0.3 * 0.2 + 0.12 * 0.1 * 0.25, &OPEN);
    // each keeps its own wall
    assert!((0..3).all(|i| m.patch(&format!("Part{i}")).is_some_and(|p| p.len > 0)));
}

/// Corners where edges go out and in at once, needles, and walls that nearly meet.
#[test]
fn hard_corners_get_their_layers_too() {
    let ring = |n: usize, at: &dyn Fn(usize) -> f64| (0..n).map(|i| { let a = std::f64::consts::TAU * i as f64 / n as f64; [at(i) * a.cos(), at(i) * a.sin()] }).collect::<Vec<_>>();
    // a point on a round foot 4.3 cells in radius: the volume between so few straight sides is a little less
    let cone: Tris = { let c = ring(48, &|_| 0.18); (0..48).flat_map(|i| { let (a, b) = (c[i], c[(i + 1) % 48]); [[[a[0], a[1], 0.0], [b[0], b[1], 0.0], [0.0, 0.0, 1.0]], [[b[0], b[1], 0.0], [a[0], a[1], 0.0], [0.0; 3]]] }).collect() };
    // a block with a groove along it, of three blocks that run into each other
    let groove = |w: f64| [block([0.0; 3], [1.0, 0.4, 0.2]), block([0.0, 0.0, 0.1], [0.5 - 0.5 * w, 0.4, 0.5]), block([0.5 + 0.5 * w, 0.0, 0.1], [1.0, 0.4, 0.5])].to_vec();
    let grooved = |w: f64| 0.4 * (0.5 - 0.3 * w);
    // a block with a sharp groove of 23 degrees along it. Layers have no room at the bottom, where the cells
    // over them are higher than they are, and a few cells are slanted where it ends at the sides of the block
    let sharp_groove = prism(&[[0.5, 0.1], [0.4, 0.6], [0.0, 0.6], [0.0, 0.0], [1.0, 0.0], [1.0, 0.6], [0.6, 0.6]], 0.5);
    // three blocks in a corner of a fourth: edges that go out and edges that go in meet in one point
    let corner = vec![block([0.0; 3], [0.5; 3]), block([0.4, 0.4, 0.0], [1.0, 1.0, 0.5]), block([0.0, 0.1, 0.4], [0.5, 0.5, 1.0])];
    let cornered = 0.125 + 0.18 - 0.005 + 0.12 - 0.02;
    // the edges of a wheel face the body, 2 cm off, and the body's lower edge faces the wheel
    let wheel = vec![block([0.0, 0.06, 0.03], [1.0, 0.26, 0.2]), block([0.3, 0.0, 0.0], [0.6, 0.04, 0.08])];
    // two parts that share a whole face
    let house = block([0.0; 3], [0.7, 1.0, 0.35]);
    let roof = moved(prism(&[[0.0, 0.0], [0.7, 0.0], [0.35, 0.2]], 1.0), |p| [p[0], p[1], p[2] + 0.35]);
    for (name, parts, solid, marks) in [
        ("a cone of 20 degrees", vec![cone.clone()], volume(&cone), Marks { first: 0.96, volume: 0.02, ..OPEN }),
        ("a groove two cells wide", groove(2.0 * H), grooved(2.0 * H), OPEN),
        ("a groove half a cell wide", groove(0.5 * H), grooved(0.5 * H), Marks { first: 0.85, change: 0.0015, ..OPEN }),
        ("a groove of 23 degrees", vec![sharp_groove], 0.5 * (0.6 - 0.05), Marks { first: 0.95, change: 0.0002, slanted: 40, tall: 0.07, ..OPEN }),
        ("blocks round a corner", corner, cornered, OPEN),
        ("a block close to the side of another", wheel, 0.2 * 0.17 + 0.3 * 0.04 * 0.08, Marks { first: 0.9, ..OPEN }),
        ("a roof on a house", vec![house, roof], 0.7 * 0.35 + 0.7 * 0.2 / 2.0, Marks { first: 0.997, ..OPEN }),
    ] {
        let parts: Vec<Tris> = parts.into_iter().map(askew).collect();
        let (m, r) = mesh(&parts, false).unwrap();
        good(name, &m, &r, solid, &marks);
        if let [t] = &parts[..] {
            // the round edge of the foot has fewer points in the mesh than in the part
            let off = off_the_wall_edges(&m, &sharp(t));
            assert!(off < 0.02 * H, "{name}: an edge is {off} m off");
        }
    }
}

/// The middles of the triangles of a round wall lie under it, and the wall is moved out onto the part.
#[test]
fn a_round_wall_lies_on_the_part() {
    let n = 96;
    let r = 0.25;
    let ring: Vec<[f64; 2]> = (0..n).map(|i| { let a = std::f64::consts::TAU * f64::from(i) / f64::from(n); [r * a.cos(), r * a.sin()] }).collect();
    let t = prism(&ring, 0.5);
    let (m, rep) = mesh(std::slice::from_ref(&t), false).unwrap();
    good("a cylinder", &m, &rep, volume(&t), &Marks { volume: 0.003, ..OPEN });
    // every corner of the wall, on the side and on the rims
    let flat = r * (std::f64::consts::PI / f64::from(n)).cos();
    for p in m.patches().iter().filter(|p| p.name.starts_with("Part")).flat_map(|p| p.faces()).flat_map(|f| m.face(f).to_vec()) {
        let x = m.points()[p];
        let d = x[0].hypot(x[2]);
        assert!(d < r + 1e-9 && (d > flat - 1e-9 || x[1] < 1e-9 || x[1] > 0.5 - 1e-9), "{x:?} {d}");
    }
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
        good("a house turned a little", &m, &r, volume(&t), &OPEN);
        assert!(m.points().iter().all(|p| p[2] >= 0.0), "{k}");
    }
}

#[test]
fn layers_far_thinner_than_a_cell_are_whole_on_round_parts_too() {
    // the round part comes out of the triangles by more than the layers are high
    let ring = |z: f64, r: f64| (0..96).map(move |i| { let a = i as f64 * std::f64::consts::TAU / 96.0; [r * a.cos(), r * a.sin(), z] }).collect::<Vec<V3>>();
    let (a, b) = (ring(0.0, 0.2), ring(0.5, 0.2));
    let rod: Tris = (0..96).flat_map(|i| { let j = (i + 1) % 96; [[a[i], b[j], b[i]], [a[i], a[j], b[j]], [[0.0; 3], a[j], a[i]], [[0.0, 0.0, 0.5], b[i], b[j]]] }).collect();
    for part in [rod, prism(&[[0.0, 0.0], [0.6, 0.0], [0.0, 0.2]], 0.5)] {
        for layers in [1, 4] {
            let first = 0.02 * H / layers as f64;
            let (m, r) = mesh_with(&[askew(part.clone())], false, Stack { layers, first, ratio: 1.0 }).unwrap();
            let q = quality::check(&m);
            let walls: Vec<usize> = m.patches().iter().filter(|p| p.name.starts_with("Part")).flat_map(|p| p.faces()).collect();
            let area = |f: usize| norm(m.face_areas()[f]);
            let whole: f64 = walls.iter().filter(|&&f| (m.cell_volumes()[m.owner()[f]] / area(f) / first - 1.0).abs() < 0.1).map(|&f| area(f)).sum();
            let share = whole / walls.iter().map(|&f| area(f)).sum::<f64>();
            println!("{layers} thin layers: {} cells, worst {:.1} degrees, first layer {share:.4}", q.n_cells, q.max_non_orthogonality);
            assert!(q.ok() && q.max_non_orthogonality < 70.0, "{q:?}");
            assert!(share > 0.98, "{share}");
            assert_eq!(r.prism_cells, layers * walls.len(), "{r:?}");
            assert!((enclosed(&m) - volume(&part)).abs() < 0.005 * volume(&part), "{}", enclosed(&m));
        }
    }
}
