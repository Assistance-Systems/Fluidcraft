//! Snapping an octree mesh's stepped wall onto the true surface.

use fluidcraft_mesh::geom::{cross, dot, norm, sub};
use fluidcraft_mesh::layers::part_sides;
use fluidcraft_mesh::merge::merge_wall_faces;
use fluidcraft_mesh::octree::{generate, generate_wall_resolved, OctreeSpec, RefinementBox, Surface};
use fluidcraft_mesh::progress::Progress;
use fluidcraft_mesh::snap::{closest_on_triangle, snap, snap_inside, snap_relaxed};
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
        max_non_orthogonality: 89.0,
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

/// The 12 triangles of the box `lo`..`hi`, outward-facing.
fn cuboid(lo: V3, hi: V3) -> Vec<[V3; 3]> {
    let p = |x: usize, y: usize, z: usize| [[lo[0], hi[0]][x], [lo[1], hi[1]][y], [lo[2], hi[2]][z]];
    let quads = [
        [p(0, 0, 0), p(0, 1, 0), p(1, 1, 0), p(1, 0, 0)],
        [p(0, 0, 1), p(1, 0, 1), p(1, 1, 1), p(0, 1, 1)],
        [p(0, 0, 0), p(1, 0, 0), p(1, 0, 1), p(0, 0, 1)],
        [p(0, 1, 0), p(0, 1, 1), p(1, 1, 1), p(1, 1, 0)],
        [p(0, 0, 0), p(0, 0, 1), p(0, 1, 1), p(0, 1, 0)],
        [p(1, 0, 0), p(1, 1, 0), p(1, 1, 1), p(1, 0, 1)],
    ];
    quads.iter().flat_map(|q| [[q[0], q[1], q[2]], [q[0], q[2], q[3]]]).collect()
}

/// Wall points that lie on one of the box's 12 edges, and the corners that have a point on them.
fn on_edges(m: &fluidcraft_mesh::PolyMesh, patches: &[&str], lo: V3, hi: V3) -> (usize, usize) {
    let tol = 1e-9;
    let mut pts: Vec<usize> = patches.iter().flat_map(|p| m.patch(p).unwrap().faces()).flat_map(|f| m.face(f).to_vec()).collect();
    pts.sort_unstable();
    pts.dedup();
    // a point is on an edge when two of its coordinates are on the box's faces
    let on_face = |v: f64, k: usize| (v - lo[k]).abs() < tol || (v - hi[k]).abs() < tol;
    let edge = |x: V3| (0..3).filter(|&k| on_face(x[k], k)).count() >= 2;
    let corner = |x: V3| (0..3).all(|k| on_face(x[k], k));
    let on = pts.iter().filter(|&&p| edge(m.points()[p])).count();
    let corners = pts.iter().filter(|&&p| corner(m.points()[p])).count();
    (on, corners)
}

#[test]
fn the_edges_and_corners_of_a_box_get_wall_points_on_them() {
    // a box that sits off the grid: its edges run through the cells
    let (lo, hi) = ([-0.63, -0.41, -0.52], [0.58, 0.37, 0.44]);
    let tris = cuboid(lo, hi);
    let mut spec = OctreeSpec::new([-2.0; 3], [2.0; 3], 0.5);
    spec.surfaces.push(Surface { name: "box".into(), triangles: tris.clone(), size: Some(0.0625), remove_inside: true });
    let mut m = generate(&spec).unwrap().mesh;
    let rep = fluidcraft_mesh::snap::snap_features(&mut m, &[("box", &tris)], 3, 10, 40.0, &fluidcraft_mesh::progress::Progress::NONE).unwrap();
    let (on, corners) = on_edges(&m, &["box"], lo, hi);
    let q = fluidcraft_mesh::quality::check(&m);
    println!("{rep:?}: {on} wall points on the 12 edges, {corners} of 8 corners\n{q}");
    assert!(q.ok() && q.n_negative_volumes == 0, "{q}");
    // the edges are 1.2 + 0.8 + 1.0 m long (four times each) in 0.0625 m cells: a ridge of points
    // along most of each, not a chamfer cut across it
    assert!(on >= 150, "{on} wall points on the edges");
    assert_eq!(corners, 8);
}

#[test]
fn a_box_gets_whole_wall_faces_and_all_its_edges_wherever_it_stands_on_the_grid() {
    // The cells are half as large behind the middle of the box, so where a wall lies between the lines
    // of the coarse cells and those of the fine ones it has a step there. Until 2026-12-23 both ends of
    // the step had their place on one point of the wall, and the faces on it came out a five hundredth
    // of a face wide, with 181 points held back; and a wall half a cell off the lines lost its edges.
    let (h, fine) = (0.125, 0.0625);
    for i in 0..16 {
        let s = h * i as f64 / 16.0;
        let (lo, hi) = ([-0.53 + 0.3 * s, -0.75 + s, -0.5 + s], [0.61 + 0.3 * s, 0.5 + s, 0.38 + s]);
        let tris = cuboid(lo, hi);
        let mut spec = OctreeSpec::new([-2.0; 3], [2.0; 3], 0.5);
        spec.surfaces.push(Surface { name: "box".into(), triangles: tris.clone(), size: Some(h), remove_inside: true });
        spec.boxes.push(RefinementBox { min: [0.05, -1.0, -1.0], max: [1.5, 1.0, 1.0], size: fine });
        let mut m = generate(&spec).unwrap().mesh;
        let rep = fluidcraft_mesh::snap::snap_features(&mut m, &[("box", &tris)], 3, 10, 40.0, &fluidcraft_mesh::progress::Progress::NONE).unwrap();
        let q = fluidcraft_mesh::quality::check(&m);
        let (on, corners) = on_edges(&m, &["box"], lo, hi);
        let smallest = m.patch("box").unwrap().faces().map(|f| norm(m.face_areas()[f])).fold(f64::INFINITY, f64::min);
        println!("{s:.4}: {rep:?}, {on} points on the edges, {corners} corners");
        println!("  smallest cell {:.3} and wall face {:.3} of a fine one", q.min_volume / fine.powi(3), smallest / fine.powi(2));
        assert!(q.ok() && q.n_negative_volumes == 0 && q.max_non_orthogonality < 70.0, "{s}: {q}");
        // a few stay a little off where such a step meets an edge of the box
        assert!(rep.held_back <= 12 && rep.max_gap < 0.1 * h, "{s}: {rep:?}");
        assert!(q.min_volume > 0.15 * fine.powi(3) && smallest > 0.05 * fine.powi(2), "{s}: {:e} m3, {smallest:e} m2", q.min_volume);
        assert!(corners >= 7 && on >= 130, "{s}: {on} points on the edges, {corners} corners");
    }
}

/// A house whose walls, roof and underside have names of their own gets the edges between them as well, and each its
/// own faces: until 2026-12-24 only the edges inside a surface were followed, and the eaves of every building were cut
/// off.
#[test]
fn a_house_with_named_walls_and_roof_keeps_its_edges() {
    let (h, fine) = (0.125, 0.0625);
    for i in 0..16 {
        let s = h * i as f64 / 16.0;
        // low, so that its corners alone are too short an edge to follow
        let (lo, hi) = ([-0.53 + 0.3 * s, -0.75 + s, -2.0], [0.61 + 0.3 * s, 0.5 + s, -1.6 + 0.7 * s]);
        let box_ = cuboid(lo, hi);
        let house = [("House/Walls", &box_[4..]), ("House/Roofs", &box_[2..4]), ("House/Bottoms", &box_[..2])];
        let mut spec = OctreeSpec::new([-2.0; 3], [2.0; 3], 0.5);
        for (name, tris) in house {
            spec.surfaces.push(Surface { name: name.into(), triangles: tris.to_vec(), size: Some(h), remove_inside: true });
        }
        spec.joined.push(vec![0, 1, 2]);
        spec.boxes.push(RefinementBox { min: [0.05, -1.0, -2.0], max: [1.5, 1.0, -1.0], size: fine });
        let mut m = generate(&spec).unwrap().mesh;
        let rep = fluidcraft_mesh::snap::snap_features(&mut m, &house, 3, 10, 40.0, &fluidcraft_mesh::progress::Progress::NONE).unwrap();
        let q = fluidcraft_mesh::quality::check(&m);
        assert!(q.ok() && q.n_negative_volumes == 0 && q.max_non_orthogonality < 70.0, "{s}: {q}");
        let size: Vec<f64> = (0..3).map(|k| hi[k] - lo[k]).collect();
        let filled = 64.0 - m.volume();
        let solid = size[0] * size[1] * size[2];
        let area = |name: &str| m.patch(name).unwrap().faces().map(|f| norm(m.face_areas()[f])).sum::<f64>();
        let (walls, roof) = (area("House/Walls") / (2.0 * (size[0] + size[1]) * size[2]), area("House/Roofs") / (size[0] * size[1]));
        let (on, corners) = on_edges(&m, &["House/Walls", "House/Roofs"], lo, hi);
        println!("{s:.4}: {rep:?}, {on} points on the edges, {corners} corners, volume {:.4}, walls {walls:.4}, roof {roof:.4} of the house's", filled / solid);
        // twelve to 56 points and two corners before; what is left of the volume is at the foot of the walls, whose points
        // stay on the lines of the mesh on the ground
        assert!(on >= 65 && corners >= 3, "{s}: {on} points on the edges, {corners} corners");
        assert!((filled / solid - 1.0).abs() < 5e-3, "{s}: {filled} of {solid} m3");
        assert!((walls - 1.0).abs() < 0.01 && (roof - 1.0).abs() < 2e-3, "{s}: {walls} of the walls and {roof} of the roof");
    }
}

/// A box made of six named sides, as FluidCraft's own is, has all its edges and corners, and each side its own faces, all
/// of them and no others: the box in the mesh is the box itself.
#[test]
fn a_box_with_named_sides_is_that_box_in_the_mesh() {
    let (h, fine) = (0.125, 0.0625);
    for i in [1, 6, 11, 13] {
        let s = h * i as f64 / 16.0;
        let (lo, hi) = ([-0.53 + 0.3 * s, -0.5 + s, -0.5 + 0.6 * s], [0.61 + 0.3 * s, 0.5 + s, 0.5 + 0.6 * s]);
        let box_ = cuboid(lo, hi);
        let names = ["ZMin", "ZMax", "YMin", "YMax", "XMin", "XMax"];
        let sides: Vec<(&str, &[[V3; 3]])> = names.into_iter().zip(box_.chunks(2)).collect();
        let mesh = |of: &[(&str, &[[V3; 3]])]| {
            let mut spec = OctreeSpec::new([-2.0; 3], [2.0; 3], 0.5);
            for (name, tris) in of {
                spec.surfaces.push(Surface { name: name.to_string(), triangles: tris.to_vec(), size: Some(h), remove_inside: true });
            }
            spec.joined.push((0..of.len()).collect());
            spec.boxes.push(RefinementBox { min: [0.05, -1.0, -1.0], max: [1.5, 1.0, 1.0], size: fine });
            let mut m = generate(&spec).unwrap().mesh;
            let rep = fluidcraft_mesh::snap::snap_features(&mut m, of, 3, 10, 40.0, &fluidcraft_mesh::progress::Progress::NONE).unwrap();
            let patches: Vec<&str> = of.iter().map(|s| s.0).collect();
            let q = fluidcraft_mesh::quality::check(&m);
            assert!(q.ok() && q.n_negative_volumes == 0, "{q}");
            let areas: Vec<f64> = patches.iter().map(|p| m.patch(p).unwrap().faces().map(|f| norm(m.face_areas()[f])).sum()).collect();
            let (on, corners) = on_edges(&m, &patches, lo, hi);
            println!("{s:.4} in {} pieces: {rep:?}, volume {:.5}, {on} points on the edges, {corners} corners, areas {areas:.4?}", of.len(), 64.0 - m.volume());
            assert!(on >= 125 && corners == 8, "{s}: {on} points on the edges, {corners} corners");
            (m.n_cells(), 64.0 - m.volume(), areas)
        };
        let (one, six) = (mesh(&[("box", &box_)]), mesh(&sides));
        let size = [0, 1, 2].map(|k| hi[k] - lo[k]);
        let whole = size[0] * size[1] * size[2];
        assert!(one.0 == six.0 && (six.1 / whole - 1.0).abs() < 1e-9, "{} and {} cells, {} of {whole} m3", one.0, six.0, six.1);
        // (as one surface it lacks a little at its edges)
        assert!((one.1 / whole - 1.0).abs() < 2e-3, "{} of {whole} m3", one.1);
        for (k, area) in six.2.iter().enumerate() {
            let side = whole / size[2 - k / 2];
            assert!((area / side - 1.0).abs() < 1e-9, "{s}, {}: {area} of {side} m2", names[k]);
        }
    }
}

/// The triangles of the upright prism on the outline `ring` (counter-clockwise, seen from above) from
/// `lo` to `hi` in z.
fn prism(ring: &[[f64; 2]], lo: f64, hi: f64) -> Vec<[V3; 3]> {
    let at = |i: usize, z: f64| [ring[i % ring.len()][0], ring[i % ring.len()][1], z];
    let mut t = Vec::new();
    for i in 0..ring.len() {
        t.extend([[at(i, lo), at(i + 1, lo), at(i + 1, hi)], [at(i, lo), at(i + 1, hi), at(i, hi)]]);
    }
    for i in 1..ring.len() - 1 {
        t.extend([[at(0, hi), at(i, hi), at(i + 1, hi)], [at(0, lo), at(i + 1, lo), at(i, lo)]]);
    }
    t
}

#[test]
fn the_foot_of_a_wall_stands_on_the_line_where_the_surface_meets_the_ground() {
    // Until 2026-12-24 the points that a wall shares with the ground stayed on the steps of the mesh, up to
    // half a cell off the surface: the ground left free was 2.2 % off its true size beside a box, 3.5 % beside
    // a chimney or half a ball.
    let turned = |lx: f64, ly: f64, deg: f64, at: [f64; 2]| -> Vec<[f64; 2]> {
        let (s, c) = f64::to_radians(deg).sin_cos();
        [[-lx, -ly], [lx, -ly], [lx, ly], [-lx, ly]].iter().map(|[x, y]| [at[0] + 0.5 * (c * x - s * y), at[1] + 0.5 * (s * x + c * y)]).collect()
    };
    let circle = |r: f64, n: usize| -> Vec<[f64; 2]> { (0..n).map(|i| (2.0 * std::f64::consts::PI * i as f64 / n as f64).sin_cos()).map(|(s, c)| [r * c, r * s]).collect() };
    let half_ball: Vec<[f64; 2]> = circle(0.5, 96);
    let h = 0.0625;
    // what it is, its surface, the outline of its foot, and how many corners that has
    type Part = (&'static str, Vec<[V3; 3]>, Vec<[f64; 2]>, usize);
    let cases: Vec<Part> = vec![
        ("a box off the lines of the mesh", prism(&turned(1.21, 0.78, 0.0, [0.013, -0.021]), 0.0, 0.9), turned(1.21, 0.78, 0.0, [0.013, -0.021]), 4),
        ("a turned box", prism(&turned(1.21, 0.78, 23.0, [0.013, -0.021]), 0.0, 0.9), turned(1.21, 0.78, 23.0, [0.013, -0.021]), 4),
        ("the same a hair above the ground", prism(&turned(1.21, 0.78, 23.0, [0.013, -0.021]), 1e-7, 0.9), turned(1.21, 0.78, 23.0, [0.013, -0.021]), 4),
        ("and sunk into it", prism(&turned(1.21, 0.78, 23.0, [0.013, -0.021]), -0.3, 0.9), turned(1.21, 0.78, 23.0, [0.013, -0.021]), 4),
        ("a chimney", prism(&half_ball, 0.0, 0.9), half_ball.clone(), 0),
        ("half a ball", sphere([0.0; 3], 0.5, 48), half_ball, 0),
    ];
    for (what, tris, ring, corners) in cases {
        let mut spec = OctreeSpec::new([-2.0, -2.0, 0.0], [2.0; 3], 0.5);
        spec.surfaces.push(Surface { name: "part".into(), triangles: tris.clone(), size: Some(h), remove_inside: true });
        let mut m = generate(&spec).unwrap().mesh;
        let ground = |m: &fluidcraft_mesh::PolyMesh| -> f64 {
            let on = |f: &usize| m.face_centres()[*f][2].abs() < 1e-9 && m.face(*f).iter().all(|&p| m.points()[p][2].abs() < 1e-9);
            (m.n_internal_faces()..m.n_faces()).filter(on).map(|f| norm(m.face_areas()[f])).sum()
        };
        let base: f64 = 0.5 * (0..ring.len()).map(|i| (ring[i], ring[(i + 1) % ring.len()])).map(|(a, b)| a[0] * b[1] - a[1] * b[0]).sum::<f64>();
        let before = 16.0 - base - ground(&m);
        let rep = fluidcraft_mesh::snap::snap_relaxed(&mut m, &[("part", &tris)], 3, 20, &fluidcraft_mesh::progress::Progress::NONE).unwrap();
        let after = 16.0 - base - ground(&m);
        // how far the foot is from the outline, and whether each corner has a point
        let mut feet: Vec<usize> = m.patch("part").unwrap().faces().flat_map(|f| m.face(f).to_vec()).filter(|&p| m.points()[p][2].abs() < 1e-9).collect();
        feet.sort_unstable();
        feet.dedup();
        let flat = |a: [f64; 2]| [a[0], a[1], 0.0];
        let off = |p: usize| {
            (0..ring.len())
                .map(|i| norm(sub(fluidcraft_mesh::features::closest_on_segment(m.points()[p], flat(ring[i]), flat(ring[(i + 1) % ring.len()])), m.points()[p])))
                .fold(f64::INFINITY, f64::min)
        };
        let far = feet.iter().filter(|&&p| off(p) > 1e-6).count();
        let at_corner = ring.iter().filter(|c| feet.iter().any(|&p| norm(sub(flat(**c), m.points()[p])) < 1e-6)).count();
        let q = fluidcraft_mesh::quality::check(&m);
        println!(
            "{what}: {} points of the foot, {far} off the outline, {at_corner} corners, base area off by {:.3} % before and {:.4} % after\n  {rep:?}\n{q}",
            feet.len(),
            100.0 * before / base,
            100.0 * after / base
        );
        assert!(q.ok() && q.n_negative_volumes == 0 && q.max_non_orthogonality < 70.0, "{what}: {q}");
        assert!(feet.len() > 40 && far * 20 <= feet.len(), "{what}: {far} of {} points of the foot are off the outline", feet.len());
        assert!(at_corner >= corners, "{what}: {at_corner} corners");
        assert!(after.abs() < 2e-3 * base, "{what}: the base is {:.3} % off", 100.0 * after / base);
    }
}

#[test]
fn no_wall_point_off_the_ground_goes_onto_the_edge_a_box_has_there() {
    // The cells are half as large behind the middle of the box. Where its walls lie about half way between
    // the lines of the coarse cells, the wall has a step there, and the point half way up the first coarse
    // cell of the step is within reach of the box's lower edge. Until 2026-12-25 it went for that edge,
    // was stopped a tenth of a cell above the ground, and the prism layers there were a hundredth as wide
    // as their neighbours.
    let (h, fine) = (0.125, 0.0625);
    for i in 0..16 {
        let s = h * i as f64 / 16.0;
        let (lo, hi) = ([-0.53, -0.75 + s, 0.0], [0.61, 0.5 + s, 0.75]);
        let tris = cuboid(lo, hi);
        let mut spec = OctreeSpec::new([-2.0, -2.0, 0.0], [2.0; 3], 0.5);
        spec.surfaces.push(Surface { name: "box".into(), triangles: tris.clone(), size: Some(h), remove_inside: true });
        spec.boxes.push(RefinementBox { min: [0.05, -1.0, 0.0], max: [1.5, 1.0, 1.0], size: fine });
        let mut m = generate(&spec).unwrap().mesh;
        let rep = fluidcraft_mesh::snap::snap_relaxed(&mut m, &[("box", &tris)], 3, 20, &fluidcraft_mesh::progress::Progress::NONE).unwrap();
        let lowest = m.patch("box").unwrap().faces().flat_map(|f| m.face(f).to_vec()).map(|p| m.points()[p][2]).filter(|z| *z > 0.0).fold(f64::INFINITY, f64::min);
        println!("{s:.4}: {rep:?}, the lowest point off the ground is {:.2} fine cells above it", lowest / fine);
        assert!(lowest > 0.7 * fine, "{s}: a wall point {lowest} m above the ground, with cells of {fine} m");
        assert_eq!(rep.held_back, 0, "{s}: {rep:?}");
    }
}

/// A mesh of one cell between its front and its back: the wall points moved apart stay in those planes.
#[test]
fn the_steps_of_a_flat_mesh_move_apart_in_its_plane() {
    // a long slope of 1 in 12 on a wedge, across the depth of the mesh
    let ring = [[-1.0, 0.03], [1.0, -0.21], [1.0, 0.2]];
    let tris = prism(&ring, -1.0, 1.0);
    let mut spec = OctreeSpec::new([-2.0, -2.0, 0.0], [2.0, 2.0, 0.0625], 0.0625);
    spec.two_d = true;
    spec.surfaces.push(Surface { name: "wedge".into(), triangles: tris.clone(), size: None, remove_inside: true });
    let mut m = generate(&spec).unwrap().mesh;
    let before = m.points().to_vec();
    let rep = snap(&mut m, &[("wedge", &tris)], 3);
    println!("{rep:?}, {} cells", m.n_cells());
    assert!(rep.snapped > 100, "{rep:?}");
    assert!(m.points().iter().zip(&before).all(|(a, b)| (a[2] - b[2]).abs() < 1e-12));
    assert!(m.points() != before);
}

/// A plate 1 m wide and a quarter thick, turned `lean` radians about the y axis, its top through
/// `mid` and in the top a round hollow of radius `r` about it, `deep` there.
fn hollowed(mid: V3, lean: f64, r: f64, deep: f64) -> Vec<[V3; 3]> {
    const N: usize = 80;
    let turned = |x: f64, y: f64, d: f64| [mid[0] + x * lean.cos() + d * lean.sin(), mid[1] + y, mid[2] + d * lean.cos() - x * lean.sin()];
    let at = |k: usize| k as f64 / N as f64 - 0.5;
    let top = |i: usize, j: usize| turned(at(i), at(j), -deep * (1.0 - (at(i).powi(2) + at(j).powi(2)) / (r * r)).max(0.0));
    let foot = |i: usize, j: usize| turned(at(i), at(j), -0.25);
    let mut t = Vec::new();
    for i in 0..N {
        for j in 0..N {
            let (a, b, c, d) = ((i, j), (i + 1, j), (i + 1, j + 1), (i, j + 1));
            for q in [[a, b, c], [a, c, d]] {
                t.push(q.map(|(i, j)| top(i, j)));
                t.push([q[0], q[2], q[1]].map(|(i, j)| foot(i, j)));
            }
        }
        for ((i, j), (k, l)) in [((i, 0), (i + 1, 0)), ((i + 1, N), (i, N)), ((0, i + 1), (0, i)), ((N, i), (N, i + 1))] {
            t.extend([[top(i, j), foot(i, j), foot(k, l)], [top(i, j), foot(k, l), top(k, l)]]);
        }
    }
    t
}

/// A cell of the stepped mesh in a notch no wider than itself has wall on opposite sides, so all its
/// corners go onto the surface and it ends as a flake on the wall. Along the edges of a propeller's
/// blades some had one wall face for four sides and three faces in all, and its run was lost there
/// within three iterations.
#[test]
fn a_cell_in_a_notch_of_the_steps_is_not_squashed_onto_the_wall() {
    let h = 0.0625;
    for z in [0.1, 0.2, 0.3] {
        let mid = [0.5 * h, 0.5 * h, z * h];
        let tris = hollowed(mid, std::f64::consts::FRAC_PI_4, 1.7 * h, 0.7 * h);
        let mut spec = OctreeSpec::new([-1.0; 3], [1.0; 3], 0.25);
        spec.surfaces.push(Surface { name: "plate".into(), triangles: tris.clone(), size: Some(h), remove_inside: true });
        let mut m = generate(&spec).unwrap().mesh;
        snap_relaxed(&mut m, &[("plate", &tris)], 3, 60, &Progress::NONE).unwrap();
        let (m, _) = merge_wall_faces(&m, &["plate"]).unwrap();
        let round = |f: &usize| norm(sub(m.face_centres()[*f], mid)) < 5.0 * h;
        let height = |f: usize| m.cell_volumes()[m.owner()[f]] / norm(m.face_areas()[f]) / h;
        let least = m.patch("plate").unwrap().faces().filter(round).map(height).fold(f64::INFINITY, f64::min);
        assert!(least > 0.3, "the hollow at z = {z} cells: a wall cell {least:.3} of its size high");
    }
}

/// How many times the closed wall made of `faces` winds round `p`: 1 inside it, 0 outside.
fn winding(p: V3, faces: &[[V3; 3]]) -> f64 {
    let solid = |t: &[V3; 3]| {
        let [a, b, c] = t.map(|q| sub(q, p));
        let (la, lb, lc) = (norm(a), norm(b), norm(c));
        let volume = dot(a, cross(b, c));
        2.0 * volume.atan2(la * lb * lc + dot(a, b) * lc + dot(b, c) * la + dot(c, a) * lb)
    };
    (faces.iter().map(solid).sum::<f64>() / (4.0 * std::f64::consts::PI)).abs()
}

/// A plate thinner than its cells is a plate in the mesh too: each of its sides has a wall of its own, on that side.
/// The steps of one side can lie nearer to the other side, and points that went there took their faces with them:
/// the two walls fell on one another, and the flow passed through where they did. That goes for a plate of one surface
/// and for one whose sides have names, in the wind and inside a tank.
#[test]
fn a_plate_thinner_than_its_cells_keeps_both_its_sides() {
    let half = [0.6, 0.45, 0.02];
    let sides = ["ZMin", "ZMax", "YMin", "YMax", "XMin", "XMax"];
    for (lean, turn) in [(0.0f64, 0.0f64), (20.0, 0.0), (45.0, 0.0), (30.0, 25.0), (55.0, 40.0)] {
        let ((s, c), (t, u)) = (lean.to_radians().sin_cos(), turn.to_radians().sin_cos());
        let at = |p: V3| -> V3 {
            let q = [p[0], c * p[1] - s * p[2], s * p[1] + c * p[2]];
            [u * q[0] - t * q[1], t * q[0] + u * q[1], q[2]]
        };
        // whether its triangles face outwards, whether its sides have names, and whether it stands in a tank
        let ways = [("one surface", true, false, false), ("inside out", false, false, false), ("named sides", true, true, false), ("in a tank", true, true, true)];
        for (what, outwards, named, tank) in ways {
            let plate: Vec<[V3; 3]> = cuboid(half.map(|h| -h), half).iter().map(|t| if outwards { t.map(at) } else { [t[0], t[2], t[1]].map(at) }).collect();
            let mut parts: Vec<(&str, &[[V3; 3]])> = if named { sides.into_iter().zip(plate.chunks(2)).collect() } else { vec![("plate", &plate)] };
            let of_plate = parts.len();
            let walls = cuboid([-0.83; 3], [0.77; 3]);
            if tank {
                parts.push(("tank", &walls));
            }
            let mut spec = OctreeSpec::new([-1.03; 3], [0.97; 3], 0.4);
            for (k, (name, tris)) in parts.iter().enumerate() {
                spec.surfaces.push(Surface { name: name.to_string(), triangles: tris.to_vec(), size: Some(0.1), remove_inside: k < of_plate });
            }
            spec.joined.push((0..of_plate).collect());
            if tank {
                spec.volumes.push(vec![of_plate]);
            }
            let m = generate_wall_resolved(&spec, &Progress::NONE).unwrap().0.mesh;
            let names: Vec<String> = parts.iter().map(|(name, _)| name.to_string()).collect();
            let mut m = part_sides(&m, &names).unwrap().unwrap_or(m);
            if tank {
                snap_inside(&mut m, &parts, &spec.joined, 3, 60, &Progress::NONE).unwrap();
            } else {
                snap_relaxed(&mut m, &parts, 3, 60, &Progress::NONE).unwrap();
            }
            let wall: Vec<[V3; 3]> = parts[..of_plate]
                .iter()
                .filter_map(|(name, _)| m.patch(name))
                .flat_map(|patch| patch.faces())
                .flat_map(|f| {
                    let pts: Vec<V3> = m.face(f).iter().map(|&p| m.points()[p]).collect();
                    let middle = m.face_centres()[f];
                    (0..pts.len()).map(|i| [middle, pts[i], pts[(i + 1) % pts.len()]]).collect::<Vec<_>>()
                })
                .collect();
            // points half-way through it, out to its rim
            let grid = |n: usize, h: f64| (0..n).map(move |i| h * (2.0 * (i as f64 + 0.5) / n as f64 - 1.0));
            let holes: Vec<V3> = grid(24, half[0]).flat_map(|x| grid(18, half[1]).map(move |y| [x, y, 0.0])).filter(|&p| winding(at(p), &wall) < 0.5).collect();
            let deep = holes.iter().filter(|p| (0..2).all(|k| p[k].abs() < 0.8 * half[k])).count();
            println!("leaning {lean}, turned {turn}, {what}: {} of 432 places open, {deep} of them away from the rim", holes.len());
            assert!(deep <= 1, "leaning {lean}, turned {turn}, {what}: {deep} holes");
            assert!(holes.len() < 54, "leaning {lean}, turned {turn}, {what}: {} of 432 places open", holes.len());
            assert!(fluidcraft_mesh::quality::check(&m).ok());
        }
    }
}

/// A sheet thinner than its cells keeps its size. Its wall folds back round the rim, and nothing holds the points there
/// that are not on a sharp edge: evened out with all their neighbours they were drawn in, round after round. The walls
/// of these three then had 0.982, 0.931 and 0.954 of their area.
#[test]
fn the_rim_of_a_sheet_thinner_than_its_cells_is_not_drawn_in() {
    let turned = |deg: f64| {
        let (s, c) = deg.to_radians().sin_cos();
        [[-0.5, -0.5], [0.5, -0.5], [0.5, 0.5], [-0.5, 0.5]].map(|[x, y]: [f64; 2]| [c * x - s * y + 0.6, s * x + c * y + 0.6]).to_vec()
    };
    let round = |r: f64| (0..72).map(|i| (5.0 * i as f64).to_radians().sin_cos()).map(|(s, c)| [0.621 + r * c, 0.637 + r * s]).collect::<Vec<_>>();
    // what it is, its outline, how thick it is, and the part of its area the wall has at least
    for (what, outline, thick, least) in [("a plate", turned(0.0), 0.003, 0.985), ("a plate, turned", turned(17.0), 0.001, 0.95), ("a round sheet", round(0.5), 0.001, 0.97)] {
        let sheet = prism(&outline, 0.1, 0.1 + thick);
        let mut spec = OctreeSpec::new([-2.0; 3], [3.0; 3], 0.5);
        spec.surfaces.push(Surface { name: "sheet".into(), triangles: sheet.clone(), size: Some(0.0625), remove_inside: true });
        let m = generate_wall_resolved(&spec, &Progress::NONE).unwrap().0.mesh;
        let mut m = part_sides(&m, &["sheet".to_string()]).unwrap().unwrap_or(m);
        snap_relaxed(&mut m, &[("sheet", &sheet)], 3, 60, &Progress::NONE).unwrap();
        let wall: f64 = m.patch("sheet").unwrap().faces().map(|f| norm(m.face_areas()[f])).sum();
        let true_area: f64 = sheet.iter().map(|t| 0.5 * norm(cross(sub(t[1], t[0]), sub(t[2], t[0])))).sum();
        println!("{what}, {} mm thick: {:.4} of its area", 1e3 * thick, wall / true_area);
        assert!((least..1.01).contains(&(wall / true_area)), "{what}: {:.4} of its area", wall / true_area);
    }
}

/// A sheet thinner than its cells and a bar one cell wide keep their edges. The two round a sheet are nearer to each other
/// than its wall points, so a point on one of them kept those across the rim off the other. And a wall face between two edges
/// lost points of one of them for having more than two on "an edge". That left bites up to a cell deep in the rim: beside
/// finer cells, at one corner in four, and wherever the sheet stands askew. Round four of them in a road sign 4 mm thick the
/// flow reached a million metres a second in 33 iterations.
#[test]
fn a_sheet_and_a_slender_bar_keep_their_edges() {
    let sides = ["ZMin", "ZMax", "YMin", "YMax", "XMin", "XMax"];
    let mut wrong = Vec::new();
    // How thick and wide it is in cells of 40 mm, whether its sides have names, how it is turned about z and about y, whether
    // the cells in the middle are 20 mm, and how far from its edges the wall is on average, mm: at most, and before.
    for (thick, wide, named, turn, lean, fine, most, was) in [
        (0.004, 0.6, false, 0.0, 0.0, false, 1e-6, 0.79),
        (0.004, 0.6, false, 0.0, 0.0, true, 1e-6, 0.81),
        (0.004, 0.6, true, 0.0, 0.0, true, 1e-6, 0.004),
        (0.012, 0.6, false, 0.0, 0.0, true, 1e-6, 0.98),
        (0.05, 0.6, false, 0.0, 0.0, false, 0.2, 4.06),
        (0.004, 0.6, false, 10.0, 0.0, true, 0.6, 2.46),
        (0.004, 0.6, false, 0.0, 10.0, false, 0.1, 1.7),
        (0.012, 0.6, false, 0.0, 45.0, false, 1.4, 4.54),
        (0.018, 0.6, false, 20.0, 30.0, true, 2.8, 4.4),
        (0.05, 0.05, false, 0.0, 0.0, false, 1e-6, 2.0),
        (0.05, 0.05, false, 3.0, 0.0, false, 0.3, 2.65),
        (0.07, 0.07, false, 10.0, 0.0, false, 1.3, 5.14),
    ] {
        let (lo, hi) = ([-0.5 * thick, -0.6, -0.5 * wide], [0.5 * thick, 0.6, 0.5 * wide]);
        let ((s, c), (t, u)) = (f64::to_radians(turn).sin_cos(), f64::to_radians(lean).sin_cos());
        let at = |p: V3| -> V3 {
            let q = [c * p[0] - s * p[1], s * p[0] + c * p[1], p[2]];
            [u * q[0] + t * q[2] + 0.06, q[1], -t * q[0] + u * q[2] + 2.3]
        };
        let part: Vec<[V3; 3]> = cuboid(lo, hi).iter().map(|t| t.map(at)).collect();
        let parts: Vec<(&str, &[[V3; 3]])> = if named { sides.into_iter().zip(part.chunks(2)).collect() } else { vec![("part", &part)] };
        let mut spec = OctreeSpec::new([-0.9628, -1.28, 1.28], [0.9572, 1.28, 3.2], 0.32);
        for (name, tris) in &parts {
            spec.surfaces.push(Surface { name: name.to_string(), triangles: tris.to_vec(), size: Some(0.04), remove_inside: true });
        }
        spec.joined.push((0..parts.len()).collect());
        if fine {
            spec.boxes.push(RefinementBox { min: [-0.3, -0.2, 1.9], max: [0.4, 0.2, 2.8], size: 0.02 });
        }
        let m = generate_wall_resolved(&spec, &Progress::NONE).unwrap().0.mesh;
        let names: Vec<String> = parts.iter().map(|(name, _)| name.to_string()).collect();
        let mut m = part_sides(&m, &names).unwrap().unwrap_or(m);
        snap_relaxed(&mut m, &parts, 3, 60, &Progress::NONE).unwrap();
        assert!(fluidcraft_mesh::quality::check(&m).ok());
        let wall: Vec<[V3; 3]> = names
            .iter()
            .filter_map(|name| m.patch(name))
            .flat_map(|patch| patch.faces())
            .flat_map(|f| {
                let pts: Vec<V3> = m.face(f).iter().map(|&p| m.points()[p]).collect();
                let middle = m.face_centres()[f];
                (0..pts.len()).map(|i| [middle, pts[i], pts[(i + 1) % pts.len()]]).collect::<Vec<_>>()
            })
            .collect();
        // places all along the four long edges, and the four across them
        let along = |a: f64, b: f64, n: usize| (0..=n).map(move |i| a + (b - a) * i as f64 / n as f64);
        let mut places: Vec<V3> = Vec::new();
        for x in [lo[0], hi[0]] {
            places.extend([lo[2], hi[2]].iter().flat_map(|&z| along(lo[1], hi[1], 150).map(move |y| [x, y, z])));
            places.extend([lo[1], hi[1]].iter().flat_map(|&y| along(lo[2], hi[2], 75).map(move |z| [x, y, z])));
        }
        let off: Vec<f64> = places.iter().map(|&p| 1e3 * distance(at(p), &wall)).collect();
        let (mean, worst) = (off.iter().sum::<f64>() / off.len() as f64, off.iter().fold(0.0, |a: f64, b| a.max(*b)));
        println!("{} by {} mm, turned {turn}, leaning {lean}, named {named}, finer {fine}: {mean:.3} mm off its edges, {worst:.1} at most (was {was})", 1e3 * thick, 1e3 * wide);
        if mean > most {
            wrong.push((thick, wide, turn, lean, mean));
        }
    }
    assert!(wrong.is_empty(), "{wrong:?}");
}

/// Where a part runs out thin, like the tail of a wing, the last wall faces of its two sides are about as long as each
/// other, and each lies on its own side. The steps the mesh starts from end at other places on the two sides, and the
/// strip left over on one of them stayed as it was: a tenth as long as the face it met. The wall layers there leaned by
/// 80° however thin they were, so a row of faces along the whole tail went without. The part that lies midway between
/// two rows of cells had one row or the other left out, as rounding would have it, and a notch where it changed.
///
/// A few faces in the corners at the tips have to go without layers still. The search thinned the stacks there six times
/// first, for nothing, and left them thin: nearly half of the wall had squeezed layers.
#[test]
fn the_two_sides_of_a_thin_tail_end_in_faces_of_the_same_length() {
    use fluidcraft_mesh::layers::{add_layers, LayerSpec};
    let size = 0.05;
    let mut wrong = Vec::new();
    for (thick, lean, off) in [(0.16f64, 0.0f64, 0.0), (0.16, 0.0, 0.013), (0.16, 4.0, 0.0), (0.16, 4.0, 0.021), (0.24, 8.0, 0.007), (0.24, 13.0, 0.034), (0.3, 20.0, 0.018)] {
        let (s, c) = lean.to_radians().sin_cos();
        let to = |x: f64, y: f64| [c * x + s * y + off, -s * x + c * y + 0.4 * off];
        let tris = prism(&[to(-0.6, -0.5 * thick), to(0.6, 0.0), to(-0.6, 0.5 * thick)], -0.4, 0.4);
        let mut spec = OctreeSpec::new([-1.6; 3], [1.6; 3], 0.2);
        spec.surfaces.push(Surface { name: "tail".into(), triangles: tris.clone(), size: Some(size), remove_inside: true });
        let mut m = generate_wall_resolved(&spec, &Progress::NONE).unwrap().0.mesh;
        if let Some(sides) = part_sides(&m, &["tail".to_string()]).unwrap() {
            m = sides;
        }
        snap_relaxed(&mut m, &[("tail", &tris)], 3, 60, &Progress::NONE).unwrap();
        let m = merge_wall_faces(&m, &["tail"]).unwrap().0;
        // The part's own direction from its thick end to its tail, and across it. Four cells at each of its tips are left
        // out: the tail ends in corners there.
        let along = |p: V3| c * (p[0] - off) - s * (p[1] - 0.4 * off);
        let across = |p: V3| s * (p[0] - off) + c * (p[1] - 0.4 * off);
        let mut on_edge: std::collections::HashMap<(usize, usize), Vec<usize>> = Default::default();
        let (mut stray, mut wall) = (0, 0);
        for f in m.patch("tail").unwrap().faces() {
            let pts = m.face(f);
            for (i, &a) in pts.iter().enumerate() {
                let b = pts[(i + 1) % pts.len()];
                on_edge.entry((a.min(b), a.max(b))).or_default().push(f);
            }
            let middle = m.face_centres()[f];
            if middle[2].abs() < 0.2 && along(middle) > -0.5 {
                // its points are on the side its middle is on
                let side = |p: V3| across(p).abs() - 0.5 * thick * (0.6 - along(p)) / 1.2;
                let own = pts.iter().all(|&p| side(m.points()[p]).abs() < 0.1 * size && across(m.points()[p]) * across(middle) > -1e-9);
                (stray, wall) = (stray + usize::from(!own), wall + 1);
            }
        }
        let long = |f: usize| {
            let at = m.face(f).iter().map(|&p| along(m.points()[p]));
            at.clone().fold(f64::MIN, f64::max) - at.fold(f64::MAX, f64::min)
        };
        let mut worst = 1.0f64;
        let mut met = 0;
        for ((a, b), faces) in &on_edge {
            let mid = [0, 1, 2].map(|k| 0.5 * (m.points()[*a][k] + m.points()[*b][k]));
            if mid[2].abs() < 0.2 && along(mid) > 0.59 && faces.len() == 2 && across(m.face_centres()[faces[0]]) * across(m.face_centres()[faces[1]]) < 0.0 {
                let (f, g) = (long(faces[0]), long(faces[1]));
                (worst, met) = (worst.max(f / g).max(g / f), met + 1);
            }
        }
        let layers = LayerSpec { max_non_orthogonality: 70.0, ..LayerSpec::new(vec!["tail".into()], 8, 1e-3, 1.3) };
        let (l, rep) = add_layers(&m, &layers).unwrap();
        // a face without layers has kept its points
        let bare = l.patch("tail").unwrap().faces().filter(|&f| {
            let x = l.face_centres()[f];
            x[2].abs() < 0.2 && along(x) > 0.4 && l.face(f).iter().all(|&p| p < m.n_points())
        });
        let bare = bare.count();
        let (missing, thin, all) = (rep.unlayered_faces, rep.thin_faces, m.patch("tail").unwrap().len);
        println!("{thick} thick, leaning {lean}, off by {off}: {met} edges at the tail, faces up to {worst:.2} times as long as the one they meet, {stray} of {wall} faces on both sides, {bare} there without layers and {missing} in all, {thin} of {all} with squeezed ones");
        assert_eq!(met, 8, "edges at the tail");
        if worst >= 2.0 || stray > 0 || bare > 0 || 6 * thin > all || rep.past_limit.is_some() {
            wrong.push((thick, lean, off));
        }
    }
    assert!(wrong.is_empty(), "{wrong:?}");
}
