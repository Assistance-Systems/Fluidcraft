// SPDX-License-Identifier: AGPL-3.0-or-later
//! Meshes that fill closed volumes (the flow inside a pipe, a duct or a tank) instead of the box
//! around a body.

use fluidcraft_mesh::geom::{add, cross, dot, norm, scale, sub};
use fluidcraft_mesh::octree::{generate, OctreeSpec, Surface};
use fluidcraft_mesh::progress::Progress;
use fluidcraft_mesh::quality::check;
use fluidcraft_mesh::snap::snap_inside;
use fluidcraft_mesh::{MeshError, PatchKind, PolyMesh, V3};
use std::f64::consts::PI;

type Tris = Vec<[V3; 3]>;

/// A straight tube from `from` along the unit vector `along` with the cross-section `ring` (points
/// in the plane across it): its wall, and the lids on its two ends.
fn tube(from: V3, along: V3, length: f64, rings: usize, ring: impl Fn(V3, V3) -> Vec<V3>) -> [Tris; 3] {
    let a = {
        let c = cross(along, if along[2].abs() < 0.9 { [0.0, 0.0, 1.0] } else { [0.0, 1.0, 0.0] });
        scale(c, 1.0 / norm(c))
    };
    let section = ring(a, cross(along, a));
    let n = section.len();
    let at = |i: usize, k: usize| add(add(from, scale(along, length * i as f64 / rings as f64)), section[k % n]);
    let mut wall = Vec::new();
    for i in 0..rings {
        for k in 0..n {
            wall.push([at(i, k), at(i, k + 1), at(i + 1, k + 1)]);
            wall.push([at(i, k), at(i + 1, k + 1), at(i + 1, k)]);
        }
    }
    let lid = |i: usize| -> Tris {
        let c = add(from, scale(along, length * i as f64 / rings as f64));
        (0..n).map(|k| if i == 0 { [c, at(i, k + 1), at(i, k)] } else { [c, at(i, k), at(i, k + 1)] }).collect()
    };
    [wall, lid(0), lid(rings)]
}

/// A round section of radius `r` with `n` sides.
fn round(r: f64, n: usize) -> impl Fn(V3, V3) -> Vec<V3> {
    move |a, b| {
        (0..n)
            .map(|k| {
                let t = 2.0 * PI * k as f64 / n as f64;
                add(scale(a, r * t.cos()), scale(b, r * t.sin()))
            })
            .collect()
    }
}

/// The area of that section.
fn polygon(r: f64, n: usize) -> f64 {
    0.5 * n as f64 * r * r * (2.0 * PI / n as f64).sin()
}

/// A mesh spec for `volumes`, each a list of named surfaces: those named `wall…` are walls, the
/// others openings. The box is their bounding box.
fn spec(volumes: &[Vec<(&str, Tris)>], size: f64) -> OctreeSpec {
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for p in volumes.iter().flatten().flat_map(|(_, t)| t.iter().flatten()) {
        for a in 0..3 {
            lo[a] = lo[a].min(p[a]);
            hi[a] = hi[a].max(p[a]);
        }
    }
    let mut s = OctreeSpec::new(lo, hi, size);
    for v in volumes {
        let first = s.surfaces.len();
        for (name, tris) in v {
            if !name.starts_with("wall") {
                s.open.push(s.surfaces.len());
            }
            s.surfaces.push(Surface { name: name.to_string(), triangles: tris.clone(), size: None, remove_inside: false });
        }
        s.volumes.push((first..s.surfaces.len()).collect());
    }
    s
}

fn snapped(s: &OctreeSpec, mesh: &PolyMesh) -> PolyMesh {
    let mut m = mesh.clone();
    // the walls first: a point of an opening and a wall that share no edge follows the wall
    let (open, walls): (Vec<usize>, Vec<usize>) = (0..s.surfaces.len()).partition(|k| s.open.contains(k));
    let refs: Vec<(&str, &[[V3; 3]])> = walls.iter().chain(&open).map(|&k| (s.surfaces[k].name.as_str(), s.surfaces[k].triangles.as_slice())).collect();
    snap_inside(&mut m, &refs, &[], 3, 30, &Progress::NONE).unwrap();
    m
}

/// The area of a patch and the largest distance of its points from the plane through `on` with
/// the unit normal `n`.
fn opening(m: &PolyMesh, name: &str, on: V3, n: V3) -> (f64, f64) {
    let p = m.patch(name).unwrap();
    let area = p.faces().fold([0.0; 3], |a, f| add(a, m.face_areas()[f]));
    let off = p.faces().flat_map(|f| m.face(f).iter()).map(|&q| dot(sub(m.points()[q], on), n).abs()).fold(0.0, f64::max);
    (norm(area), off)
}

#[test]
fn a_pipe_is_filled_from_its_inlet_to_its_outlet() {
    let (r, length, n) = (0.05, 0.3, 48);
    let [wall, inlet, outlet] = tube([0.0; 3], [1.0, 0.0, 0.0], length, 12, round(r, n));
    let s = spec(&[vec![("wall", wall), ("inlet", inlet), ("outlet", outlet)]], 0.1 / 12.0);
    let m = generate(&s).unwrap();
    assert!(m.warnings.is_empty(), "{:?}", m.warnings);
    // the box around it makes no patches: every boundary face is on one of the pipe's surfaces
    let patches: Vec<(&str, PatchKind)> = m.mesh.patches().iter().map(|p| (p.name.as_str(), p.kind)).collect();
    assert_eq!(patches, [("wall", PatchKind::Wall), ("inlet", PatchKind::Patch), ("outlet", PatchKind::Patch)]);
    let ends = |m: &PolyMesh| [("inlet", 0.0), ("outlet", length)].map(|(name, x)| opening(m, name, [x, 0.0, 0.0], [1.0, 0.0, 0.0]));
    assert!(ends(&m.mesh).iter().all(|e| e.1 < 1e-12));
    let m = snapped(&s, &m.mesh);
    let q = check(&m);
    assert_eq!((q.n_negative_volumes, q.n_bad_cells), (0, 0), "{q:?}");
    // the rim's points are on the rim: the openings stay flat and have the area of the pipe
    for (area, off) in ends(&m) {
        assert!(off < 1e-12, "a point {off} m off the opening's plane");
        assert!((area / polygon(r, n) - 1.0).abs() < 0.01, "{area} of {}", polygon(r, n));
    }
    assert!((q.volume / (polygon(r, n) * length) - 1.0).abs() < 0.01, "{} m³", q.volume);
}

#[test]
fn a_tilted_pipe_gets_flat_openings_too() {
    let (r, length, n) = (0.05, 0.3, 48);
    let along = scale([1.0, 0.5, 0.3], 1.0 / norm([1.0, 0.5, 0.3]));
    let [wall, inlet, outlet] = tube([0.1, -0.2, 0.3], along, length, 12, round(r, n));
    let s = spec(&[vec![("wall", wall), ("inlet", inlet), ("outlet", outlet)]], 0.1 / 14.0);
    let m = snapped(&s, &generate(&s).unwrap().mesh);
    let q = check(&m);
    assert_eq!((q.n_negative_volumes, q.n_bad_cells), (0, 0), "{q:?}");
    for (name, x) in [("inlet", 0.0), ("outlet", length)] {
        let (area, off) = opening(&m, name, add([0.1, -0.2, 0.3], scale(along, x)), along);
        // a few rim points are held back where the cells could not take the whole move
        assert!(off < 0.02 * 0.1 / 14.0 * 10.0, "{name}: a point {off} m off the opening's plane");
        assert!((area / polygon(r, n) - 1.0).abs() < 0.01, "{name}: {area} of {}", polygon(r, n));
    }
    assert!((q.volume / (polygon(r, n) * length) - 1.0).abs() < 0.01, "{} m³", q.volume);
}

/// The rim of a rectangular duct has a wall point on each of its corners, so the opening is the
/// rectangle and not one with its corners cut.
#[test]
fn a_rectangular_opening_keeps_its_corners() {
    let (w, h, length) = (0.12, 0.08, 0.25);
    let tilt = scale([1.0, 0.2, 0.0], 1.0 / norm([1.0, 0.2, 0.0]));
    let section = |a: V3, b: V3| [(-0.5, -0.5), (0.5, -0.5), (0.5, 0.5), (-0.5, 0.5)].map(|(x, y)| add(scale(a, w * x), scale(b, h * y))).to_vec();
    for along in [[1.0, 0.0, 0.0], tilt] {
        let [wall, inlet, outlet] = tube([0.0; 3], along, length, 5, section);
        let corners: Vec<V3> = inlet.iter().map(|t| t[1]).collect();
        let s = spec(&[vec![("wall", wall), ("inlet", inlet), ("outlet", outlet)]], 0.01);
        let m = snapped(&s, &generate(&s).unwrap().mesh);
        let on: Vec<V3> = m.patch("inlet").unwrap().faces().flat_map(|f| m.face(f).iter()).map(|&p| m.points()[p]).collect();
        for c in corners {
            let gap = on.iter().map(|p| norm(sub(*p, c))).fold(f64::INFINITY, f64::min);
            assert!(gap < 1e-9, "the nearest point of the inlet is {gap} m from its corner {c:?}");
        }
        let (area, off) = opening(&m, "inlet", [0.0; 3], along);
        assert!(off < 1e-9 && (area / (w * h) - 1.0).abs() < 0.005, "{area} of {}, {off} m off", w * h);
    }
}

#[test]
fn where_two_volumes_meet_there_is_no_lid() {
    // a branch that starts on the axis of the main pipe: its first lid is inside the main pipe
    let main = tube([-0.15, 0.0, 0.0], [1.0, 0.0, 0.0], 0.3, 12, round(0.05, 48));
    let branch = tube([0.0; 3], [0.0, 1.0, 0.0], 0.15, 8, round(0.03, 32));
    let [w1, a, b] = main;
    let [w2, inner, c] = branch;
    let s = spec(&[vec![("wall1", w1), ("inlet", a), ("outlet", b)], vec![("wall2", w2), ("inner", inner), ("branch", c)]], 0.1 / 12.0);
    let m = generate(&s).unwrap();
    assert!(m.warnings.is_empty(), "{:?}", m.warnings);
    let len = |name: &str| m.mesh.patch(name).unwrap().len;
    assert_eq!(len("inner"), 0);
    assert!(len("inlet") > 80 && len("outlet") == len("inlet") && len("branch") > 25 && len("wall2") > 50);
    let q = check(&snapped(&s, &m.mesh));
    assert_eq!((q.n_negative_volumes, q.n_bad_cells), (0, 0), "{q:?}");
}

/// A wide pipe that ends at a plate with a narrower hole in it: the lids of both lie on the
/// plate's face, and what is left of it around the hole is wall.
#[test]
fn a_lid_against_a_wall_leaves_the_wall() {
    let x = [1.0, 0.0, 0.0];
    let [wall1, inlet, end] = tube([0.0; 3], x, 0.2, 8, round(0.05, 32));
    let [wall2, start, outlet] = tube([0.2, 0.0, 0.0], x, 0.1, 4, round(0.03, 32));
    let mut s = spec(&[vec![("wall1", wall1), ("inlet", inlet), ("end", end)], vec![("wall2", wall2.clone()), ("start", start), ("outlet", outlet)]], 0.1 / 16.0);
    // the plate: a ring from the hole's radius to 80 mm, 100 mm thick
    let [rim, ..] = tube([0.2, 0.0, 0.0], x, 0.1, 4, round(0.08, 32));
    let back = |t: Tris| t.into_iter().map(|t| [t[0], t[2], t[1]]).collect::<Tris>();
    let (inner, outer) = (round(0.03, 32)([0.0, 1.0, 0.0], [0.0, 0.0, 1.0]), round(0.08, 32)([0.0, 1.0, 0.0], [0.0, 0.0, 1.0]));
    let ring = |x: f64| -> Tris {
        let at = |p: V3| add([x, 0.0, 0.0], p);
        (0..32).flat_map(|k| [[at(inner[k]), at(outer[k]), at(outer[(k + 1) % 32])], [at(inner[k]), at(outer[(k + 1) % 32]), at(inner[(k + 1) % 32])]]).collect()
    };
    let plate = [rim, back(wall2), ring(0.3), back(ring(0.2))].concat();
    s.surfaces.push(Surface { name: "plate".into(), triangles: plate, size: None, remove_inside: true });
    let m = generate(&s).unwrap().mesh;
    assert_eq!((m.patch("end").unwrap().len, m.patch("start").unwrap().len), (0, 0), "the flow goes on through the hole");
    let area = |name: &str| opening(&m, name, [0.2, 0.0, 0.0], x).0;
    assert!((area("plate") / (polygon(0.05, 32) - polygon(0.03, 32)) - 1.0).abs() < 0.1, "{} m²", area("plate"));
    assert!(m.patch("wall2").unwrap().len > 0 && (area("outlet") / polygon(0.03, 32) - 1.0).abs() < 0.2);
}

#[test]
fn a_body_in_the_pipe_is_cut_out() {
    let [wall, inlet, outlet] = tube([0.0; 3], [1.0, 0.0, 0.0], 0.3, 12, round(0.05, 48));
    let mut s = spec(&[vec![("wall", wall), ("inlet", inlet), ("outlet", outlet)]], 0.1 / 16.0);
    let empty = check(&generate(&s).unwrap().mesh).volume;
    // a bar across the pipe that sticks out through its wall on both sides
    let [side, end, other] = tube([0.15, 0.0, -0.08], [0.0, 0.0, 1.0], 0.16, 4, round(0.0125, 24));
    s.surfaces.push(Surface { name: "bar".into(), triangles: [side, end, other].concat(), size: None, remove_inside: true });
    let m = generate(&s).unwrap().mesh;
    let bar = m.patch("bar").unwrap();
    assert!(bar.kind == PatchKind::Wall && bar.len > 50, "{bar:?}");
    let q = check(&m);
    assert_eq!(q.n_negative_volumes, 0);
    let taken = empty - q.volume;
    assert!((taken / (polygon(0.0125, 24) * 0.1) - 1.0).abs() < 0.25, "the bar takes {taken} m³");
}

#[test]
fn cells_the_flow_does_not_reach_are_left_out() {
    let [w1, inlet, outlet] = tube([0.0; 3], [1.0, 0.0, 0.0], 0.3, 12, round(0.05, 48));
    let [w2, a, b] = tube([0.0, 0.2, 0.0], [1.0, 0.0, 0.0], 0.1, 4, round(0.04, 32));
    // a closed bottle beside the pipe
    let pipe = vec![("wall1", w1), ("inlet", inlet), ("outlet", outlet)];
    let both = spec(&[pipe.clone(), vec![("wall2", [w2, a, b].concat())]], 0.01);
    let m = generate(&both).unwrap();
    assert_eq!(m.warnings.len(), 1);
    assert!(m.warnings[0].contains("1 pocket that the flow does not reach"), "{}", m.warnings[0]);
    assert_eq!(m.mesh.patch("wall2").unwrap().len, 0);
    let alone = {
        let mut s = spec(&[pipe], 0.01);
        (s.min, s.max) = (both.min, both.max);
        generate(&s).unwrap()
    };
    assert_eq!(m.mesh.n_cells(), alone.mesh.n_cells());
}

/// A closed tank with no opening is meshed whole, and of two only the larger.
#[test]
fn a_volume_without_openings_is_one_piece() {
    let tank = |y: f64, r: f64| -> Tris { tube([0.0, y, 0.0], [1.0, 0.0, 0.0], 0.2, 8, round(r, 32)).concat() };
    let one = generate(&spec(&[vec![("wall1", tank(0.0, 0.05))]], 0.01)).unwrap();
    assert!(one.warnings.is_empty() && one.mesh.patches().len() == 1 && one.mesh.patches()[0].len > 0);
    let two = generate(&spec(&[vec![("wall1", tank(0.0, 0.05))], vec![("wall2", tank(0.2, 0.08))]], 0.01)).unwrap();
    assert_eq!((two.mesh.patch("wall1").unwrap().len, two.warnings.len()), (0, 1));
    assert!(two.mesh.patch("wall2").unwrap().len > 0);
}

#[test]
fn a_volume_no_cell_fits_in_is_an_error() {
    let [wall, inlet, outlet] = tube([0.0; 3], [1.0, 0.0, 0.0], 0.3, 4, round(0.002, 12));
    let mut s = spec(&[vec![("wall", wall), ("inlet", inlet), ("outlet", outlet)]], 0.05);
    // a box much larger than the volume, so that no cell's centre is on the pipe's axis
    (s.min, s.max) = ([-0.1, -0.11, -0.12], [0.4, 0.1, 0.1]);
    match generate(&s) {
        Err(MeshError::Topology(e)) => assert!(e.contains("inside the fluid volume"), "{e}"),
        other => panic!("{:?}", other.map(|m| m.mesh.n_cells())),
    }
}

/// The tilt of a pipe in the xy plane and a little out of it, so that no wall lies along an axis.
fn tilted(deg: f64) -> V3 {
    let (s, c) = deg.to_radians().sin_cos();
    let v = [c, s, 0.4 * s];
    scale(v, 1.0 / norm(v))
}

/// Cells of the stepped mesh with walls on two opposite sides, and wall faces of one cell with less
/// than `share` of their outline along other wall faces.
fn steps(m: &PolyMesh, wall: &str, share: f64) -> (usize, usize) {
    let p = m.patch(wall).unwrap();
    let edges = |f: usize| {
        let v = m.face(f);
        (0..v.len()).map(|k| (v[k].min(v[(k + 1) % v.len()]), v[k].max(v[(k + 1) % v.len()]))).collect::<Vec<_>>()
    };
    let mut on_edge: std::collections::HashMap<(usize, usize), Vec<usize>> = Default::default();
    let mut of_cell: std::collections::HashMap<usize, Vec<usize>> = Default::default();
    for f in p.faces() {
        for e in edges(f) {
            on_edge.entry(e).or_default().push(f);
        }
        of_cell.entry(m.owner()[f]).or_default().push(f);
    }
    let axis = |f: usize| {
        let s = m.face_areas()[f];
        let a = (0..3).max_by(|&i, &j| s[i].abs().total_cmp(&s[j].abs())).unwrap();
        (a, s[a] > 0.0)
    };
    let studs = of_cell.values().filter(|fs| fs.iter().any(|&f| fs.iter().any(|&g| axis(f).0 == axis(g).0 && axis(f).1 != axis(g).1))).count();
    let tongues = of_cell
        .values()
        .filter(|fs| {
            let rim: Vec<_> = fs.iter().flat_map(|&f| edges(f)).filter(|e| on_edge[e].iter().filter(|f| fs.contains(f)).count() == 1).collect();
            let own = rim.iter().filter(|e| on_edge[*e].len() > 1).count();
            own > 0 && (own as f64) < share * rim.len() as f64
        })
        .count();
    (studs, tongues)
}

#[test]
fn the_steps_of_a_tilted_pipe_can_be_snapped() {
    let (r, length, n) = (0.05, 0.2, 48);
    for deg in [0.0, 5.0, 12.5, 25.0, 35.0, 45.0] {
        let [wall, inlet, outlet] = tube([0.0; 3], tilted(deg), length, 8, round(r, n));
        let s = spec(&[vec![("wall", wall), ("inlet", inlet), ("outlet", outlet)]], 0.1 / 16.0);
        let m = generate(&s).unwrap().mesh;
        assert_eq!(steps(&m, "wall", 0.3), (0, 0), "studs and tongues of the wall at {deg}°");
        // (steps of a sixteenth of the diameter: a straight pipe's are 3.7 % too large)
        let whole = polygon(r, n) * length;
        assert!((check(&m).volume / whole - 1.0).abs() < 0.05, "{} of {whole} m³ at {deg}°", check(&m).volume);
        let q = check(&snapped(&s, &m));
        assert_eq!((q.n_negative_volumes, q.n_bad_cells), (0, 0), "{q:?} at {deg}°");
        assert!((q.volume / whole - 1.0).abs() < 0.01, "{} of {whole} m³ at {deg}°", q.volume);
    }
}

#[test]
fn a_slot_one_cell_wide_and_a_plate_thinner_than_a_cell_stay() {
    let x = [1.0, 0.0, 0.0];
    let section = |w: f64, h: f64| move |a: V3, b: V3| [(-0.5, -0.5), (0.5, -0.5), (0.5, 0.5), (-0.5, 0.5)].map(|(x, y)| add(scale(a, w * x), scale(b, h * y))).to_vec();
    // walls on two opposite sides of every cell
    let [wall, inlet, outlet] = tube([0.0; 3], x, 0.3, 5, section(0.1, 0.009));
    let mut s = spec(&[vec![("wall", wall), ("inlet", inlet), ("outlet", outlet)]], 0.01);
    s.root = Some([30, 10, 1]);
    let m = generate(&s).unwrap().mesh;
    assert_eq!((m.n_cells(), m.patch("inlet").unwrap().len, m.patch("wall").unwrap().len), (300, 10, 660));
    // a splitter plate 4 mm thick along a duct, with one layer of cell centres in it
    let [wall, inlet, outlet] = tube([0.0; 3], x, 0.3, 5, section(0.1, 0.09));
    let mut s = spec(&[vec![("wall", wall), ("inlet", inlet), ("outlet", outlet)]], 0.01);
    s.root = Some([30, 10, 9]);
    let whole = generate(&s).unwrap().mesh.n_cells();
    let [side, front, back] = tube([0.1, 0.0, 0.0], x, 0.1, 5, section(0.08, 0.004));
    s.surfaces.push(Surface { name: "plate".into(), triangles: [side, front, back].concat(), size: None, remove_inside: true });
    let m = generate(&s).unwrap().mesh;
    let plate = m.patch("plate").map_or(0, |p| p.len);
    assert!(whole == 2700 && whole - m.n_cells() == 80 && plate > 160, "{whole} cells, {} with the plate, which has {plate} faces", m.n_cells());
}
