// SPDX-License-Identifier: AGPL-3.0-or-later
//! The tetrahedral and polyhedral meshers on the shapes that go wrong in practice: parts that rest
//! on or cross a side of the domain, thin parts, parts that touch, surfaces that are open or have
//! degenerate triangles, and parts of any size. Each is meshed and checked for what a solver
//! needs: closed cells with volume, the fluid's volume, a wall where the part is.

use fluidcraft_mesh::geom::{cross, norm, sub, V3};
use fluidcraft_mesh::implicit::triangulate;
use fluidcraft_mesh::octree::{OctreeSpec, Surface};
use fluidcraft_mesh::tetmesh::{generate, TetMesh, TetOptions};
use fluidcraft_mesh::{polyhedral, quality, MeshError, PolyMesh};
use std::f64::consts::PI;

/// The 12 triangles of a box, facing outwards.
fn box_triangles(lo: V3, hi: V3) -> Vec<[V3; 3]> {
    let c = |i: usize| [if i & 1 > 0 { hi[0] } else { lo[0] }, if i & 2 > 0 { hi[1] } else { lo[1] }, if i & 4 > 0 { hi[2] } else { lo[2] }];
    let quads = [[0, 2, 3, 1], [4, 5, 7, 6], [0, 1, 5, 4], [2, 6, 7, 3], [0, 4, 6, 2], [1, 3, 7, 5]];
    quads.iter().flat_map(|q| [[c(q[0]), c(q[1]), c(q[2])], [c(q[0]), c(q[2]), c(q[3])]]).collect()
}

fn ball_triangles(c: V3, r: f64, h: f64) -> Vec<[V3; 3]> {
    triangulate(&|p| norm(sub(p, c)) - r, c.map(|v| v - 1.2 * r), c.map(|v| v + 1.2 * r), h)
}

/// A cylinder along x from `x0` to `x1`.
fn pipe_triangles(r: f64, x0: f64, x1: f64, h: f64) -> Vec<[V3; 3]> {
    let (xm, half) = (0.5 * (x0 + x1), 0.5 * (x1 - x0));
    triangulate(&|p| (p[1].hypot(p[2]) - r).max((p[0] - xm).abs() - half), [x0 - 2.0 * h, -1.2 * r, -1.2 * r], [x1 + 2.0 * h, 1.2 * r, 1.2 * r], h)
}

fn area(t: &[[V3; 3]]) -> f64 {
    t.iter().map(|t| 0.5 * norm(cross(sub(t[1], t[0]), sub(t[2], t[0])))).sum()
}

fn spec(lo: V3, hi: V3, base: f64, bodies: Vec<(&str, Vec<[V3; 3]>, f64)>) -> OctreeSpec {
    let mut s = OctreeSpec::new(lo, hi, base);
    for (name, triangles, size) in bodies {
        s.surfaces.push(Surface { name: name.into(), triangles, size: Some(size), remove_inside: true });
    }
    s
}

fn tets(name: &str, s: &OctreeSpec) -> TetMesh {
    generate(s, &TetOptions::default()).unwrap_or_else(|e| panic!("{name}: {e}"))
}

fn patch_area(m: &PolyMesh, patch: &str) -> f64 {
    m.patch(patch).map_or(0.0, |p| p.faces().map(|f| norm(m.face_areas()[f])).sum())
}

/// Closed cells with volume, and the fluid's volume to within `tol` of the part's.
fn valid(name: &str, m: &PolyMesh, domain: f64, part: f64, tol: f64) -> quality::Quality {
    let q = quality::check(m);
    println!("{name}: {} cells, bad {}, non-orthogonality {:.1}, skewness {:.2}, volume {:.4} (fluid {:.4})", m.n_cells(), q.n_bad_cells, q.max_non_orthogonality, q.max_skewness, m.volume(), domain - part);
    assert!(q.ok(), "{name}: {q:?}");
    assert_eq!(q.n_bad_cells, 0, "{name}: {} cells above 70° or without volume", q.n_bad_cells);
    assert!((m.volume() - (domain - part)).abs() <= tol * part, "{name}: volume {} against {}", m.volume(), domain - part);
    q
}

fn dual_of(name: &str, tm: &TetMesh) -> Result<PolyMesh, MeshError> {
    let t = std::time::Instant::now();
    let d = polyhedral::dual(&tm.mesh);
    println!("{name}: dual {} in {:.1} s", d.as_ref().map_or_else(|e| format!("fails: {e}"), |d| format!("{} cells", d.n_cells())), t.elapsed().as_secs_f64());
    d
}

#[test]
fn a_box_resting_on_the_floor_has_its_wall_and_the_floor_closed() {
    let (lo, hi) = ([-2.0, -2.0, 0.0], [2.0, 2.0, 3.0]);
    // the box's bottom lies on the floor, z = 0
    let s = spec(lo, hi, 0.5, vec![("Box", box_triangles([-0.53, -0.41, 0.0], [0.47, 0.39, 0.6]), 0.15)]);
    let tm = tets("box on the floor", &s);
    valid("box on the floor, tets", &tm.mesh, 48.0, 0.48, 0.05);
    // the wall is the top and the four sides; the floor is the whole floor but the box's footprint
    let wall = patch_area(&tm.mesh, "Box");
    let floor = patch_area(&tm.mesh, "domain/z-");
    assert!((wall - 2.96).abs() < 0.15, "wall {wall}");
    assert!((floor - 15.2).abs() < 0.05, "floor {floor}");
    let d = dual_of("box on the floor", &tm).expect("a box on the floor makes polyhedra");
    valid("box on the floor, polyhedra", &d, 48.0, 0.48, 0.05);
}

#[test]
fn a_ball_across_a_side_is_a_half_model() {
    // the domain starts at the ball's centre plane: a symmetry plane
    let (lo, hi) = ([-2.0, 0.0, -2.0], [2.0, 2.0, 2.0]);
    let r = 0.5;
    let s = spec(lo, hi, 0.5, vec![("Ball", ball_triangles([0.05, 0.0, 0.03], r, 0.04), 0.08)]);
    let tm = tets("half ball", &s);
    let half = 2.0 / 3.0 * PI * r * r * r;
    let q = valid("half ball, tets", &tm.mesh, 32.0, half, 0.08);
    assert_eq!((tm.report.inverted, tm.report.guessed), (0, 0), "{:?}", tm.report);
    // the wall is the half of the ball's surface; the side has a hole where the ball is
    let wall = patch_area(&tm.mesh, "Ball");
    assert!((wall - 2.0 * PI * r * r).abs() < 0.1 * 2.0 * PI * r * r, "wall {wall}");
    assert!(q.max_skewness < 3.0, "skewness {}", q.max_skewness);
    let d = dual_of("half ball", &tm).expect("a half model makes polyhedra");
    valid("half ball, polyhedra", &d, 32.0, half, 0.08);
}

#[test]
fn a_pipe_through_the_domain_has_its_wall_from_inlet_to_outlet() {
    let (lo, hi) = ([-2.0, -1.0, -1.0], [2.0, 1.0, 1.0]);
    let r = 0.3;
    let s = spec(lo, hi, 0.5, vec![("Pipe", pipe_triangles(r, -3.0, 3.0, 0.04), 0.1)]);
    let tm = tets("pipe", &s);
    let inside = PI * r * r * 4.0;
    valid("pipe, tets", &tm.mesh, 16.0, inside, 0.08);
    let wall = patch_area(&tm.mesh, "Pipe");
    assert!((wall - 2.0 * PI * r * 4.0).abs() < 0.1 * 2.0 * PI * r * 4.0, "wall {wall}");
    // the ends of the domain are the annulus round the pipe
    let ends = patch_area(&tm.mesh, "domain/x-") + patch_area(&tm.mesh, "domain/x+");
    assert!((ends - 2.0 * (4.0 - PI * r * r)).abs() < 0.2, "ends {ends}");
    let d = dual_of("pipe", &tm).expect("a pipe makes polyhedra");
    valid("pipe, polyhedra", &d, 16.0, inside, 0.08);
}

#[test]
fn a_plate_as_thick_as_one_cell_is_cut_out_whole() {
    let (lo, hi) = ([-1.0; 3], [1.0; 3]);
    // 10 mm thick, with cells of 10 mm round it
    let plate = box_triangles([-0.103, -0.071, 0.0031], [0.097, 0.069, 0.0131]);
    let surface = area(&plate);
    let s = spec(lo, hi, 0.5, vec![("Plate", plate, 0.01)]);
    let tm = tets("plate", &s);
    let part = 0.2 * 0.14 * 0.01;
    valid("plate, tets", &tm.mesh, 8.0, part, 0.3);
    let wall = patch_area(&tm.mesh, "Plate");
    println!("plate wall {wall} of {surface}, report {:?}", tm.report);
    assert!((0.7 * surface..1.4 * surface).contains(&wall), "wall {wall} against {surface}");
    let _ = dual_of("plate", &tm);
}

#[test]
fn two_balls_that_touch_at_a_point_are_meshed_or_refused_by_name() {
    let (lo, hi) = ([-1.5, -1.0, -1.0], [1.5, 1.0, 1.0]);
    let s = spec(lo, hi, 0.5, vec![("A", ball_triangles([-0.3, 0.0, 0.0], 0.3, 0.03), 0.06), ("B", ball_triangles([0.3, 0.0, 0.0], 0.3, 0.03), 0.06)]);
    let tm = tets("two balls", &s);
    let part = 2.0 * 4.0 / 3.0 * PI * 0.027;
    valid("two balls, tets", &tm.mesh, 12.0, part, 0.1);
    assert!(patch_area(&tm.mesh, "A") > 1.0 && patch_area(&tm.mesh, "B") > 1.0);
    match dual_of("two balls", &tm) {
        Ok(d) => {
            valid("two balls, polyhedra", &d, 12.0, part, 0.1);
        }
        Err(e) => assert!(e.to_string().contains("touch"), "{e}"),
    }
}

#[test]
fn two_boxes_touching_along_an_edge_make_tetrahedra_and_stop_the_polyhedra_by_name() {
    let (lo, hi) = ([-1.5, -1.5, -1.0], [1.5, 1.5, 1.0]);
    let a = box_triangles([-0.5, -0.5, -0.3], [0.0, 0.0, 0.3]);
    let b = box_triangles([0.0, 0.0, -0.3], [0.5, 0.5, 0.3]);
    let s = spec(lo, hi, 0.5, vec![("A", a, 0.1), ("B", b, 0.1)]);
    let tm = tets("two boxes", &s);
    valid("two boxes, tets", &tm.mesh, 18.0, 2.0 * 0.15, 0.1);
    let e = dual_of("two boxes", &tm).err().map(|e| e.to_string()).unwrap_or_default();
    assert!(e.contains("touch along a line"), "{e:?}");
    // the trimmed mesher makes cells there, as the error text says
    let hex = fluidcraft_mesh::octree::generate(&s).unwrap_or_else(|e| panic!("two boxes, trimmed: {e}"));
    let q = quality::check(&hex.mesh);
    println!("two boxes, trimmed: {} cells, bad {}, skewness {:.2}", hex.mesh.n_cells(), q.n_bad_cells, q.max_skewness);
    assert!(q.ok(), "two boxes, trimmed: {q:?}");
}

#[test]
fn a_box_standing_on_an_edge_of_the_floor_is_meshed_or_refused_by_name() {
    // a box turned 45° about x, its lowest edge exactly on the floor: the part touches the side along a line
    let (lo, hi) = ([-1.5, -1.5, -1.0], [1.5, 1.5, 1.0]);
    let (h, c) = (0.5_f64.sqrt(), [0.0, 0.0, -1.0 + 0.3 * 2.0_f64.sqrt()]);
    let turn = |p: V3| [p[0], c[1] + h * (p[1] - c[1]) - h * (p[2] - c[2]), c[2] + h * (p[1] - c[1]) + h * (p[2] - c[2])];
    let b: Vec<[V3; 3]> = box_triangles([-0.4, -0.3, c[2] - 0.3], [0.4, 0.3, c[2] + 0.3]).into_iter().map(|t| t.map(|p| turn([p[0], p[1], p[2]]))).collect();
    let part = 0.8 * 0.6 * 0.6;
    let s = spec(lo, hi, 0.5, vec![("B", b, 0.1)]);
    let tm = tets("box on an edge", &s);
    valid("box on an edge, tets", &tm.mesh, 3.0 * 3.0 * 2.0, part, 0.15);
    match dual_of("box on an edge", &tm) {
        Ok(d) => {
            valid("box on an edge, polyhedra", &d, 3.0 * 3.0 * 2.0, part, 0.15);
        }
        Err(e) => assert!(e.to_string().contains("touch along a line"), "{e}"),
    }
    // the trimmed mesher makes cells there, as the error text says
    let hex = fluidcraft_mesh::octree::generate(&s).unwrap_or_else(|e| panic!("box on an edge, trimmed: {e}"));
    let q = quality::check(&hex.mesh);
    println!("box on an edge, trimmed: {} cells, bad {}, skewness {:.2}", hex.mesh.n_cells(), q.n_bad_cells, q.max_skewness);
    assert!(q.ok(), "box on an edge, trimmed: {q:?}");
}

#[test]
fn a_surface_with_a_hole_does_not_panic() {
    // a ball with a patch of its triangles missing: its inside is no longer well defined
    let (lo, hi) = ([-1.0; 3], [1.0; 3]);
    let mut ball = ball_triangles([0.01, 0.02, 0.03], 0.4, 0.04);
    let before = ball.len();
    ball.retain(|t| (t[0][2] + t[1][2] + t[2][2]) / 3.0 < 0.3);
    println!("{} of {} triangles left", ball.len(), before);
    let s = spec(lo, hi, 0.5, vec![("Ball", ball, 0.08)]);
    match generate(&s, &TetOptions::default()) {
        Ok(tm) => {
            let q = quality::check(&tm.mesh);
            println!("open ball: {} cells, ok {}, warnings {:?}", tm.mesh.n_cells(), q.ok(), tm.warnings);
            assert!(tm.mesh.n_cells() > 0);
            // the mesh says that the surface is not what it takes it for
            assert!(tm.warnings.iter().any(|w| w.contains("found from the distances")), "{:?}", tm.warnings);
        }
        Err(e) => println!("open ball: {e}"),
    }
}

#[test]
fn degenerate_and_repeated_triangles_do_not_change_the_mesh() {
    let (lo, hi) = ([-1.0; 3], [1.0; 3]);
    let ball = ball_triangles([0.01, 0.02, 0.03], 0.4, 0.04);
    let clean = tets("clean", &spec(lo, hi, 0.5, vec![("Ball", ball.clone(), 0.08)]));
    let mut dirty = ball.clone();
    // a triangle with no area, a point, and three repeats
    dirty.push([[0.1, 0.1, 0.1], [0.2, 0.2, 0.2], [0.3, 0.3, 0.3]]);
    dirty.push([[0.2, 0.0, 0.0]; 3]);
    dirty.extend_from_slice(&ball[..3]);
    let tm = tets("dirty", &spec(lo, hi, 0.5, vec![("Ball", dirty, 0.08)]));
    let q = quality::check(&tm.mesh);
    println!("clean {} cells, dirty {} cells, ok {}", clean.mesh.n_cells(), tm.mesh.n_cells(), q.ok());
    assert!(q.ok(), "{q:?}");
    let ratio = tm.mesh.n_cells() as f64 / clean.mesh.n_cells() as f64;
    assert!((0.98..1.02).contains(&ratio), "{ratio}");
}

#[test]
fn the_mesh_does_not_depend_on_the_unit_of_the_geometry() {
    // the same ball, domain and sizes in mm, m and km: the same mesh
    let cells = |k: f64| {
        let s = spec([-k; 3], [k; 3], 0.5 * k, vec![("Ball", ball_triangles([0.01 * k, 0.02 * k, 0.03 * k], 0.4 * k, 0.04 * k), 0.08 * k)]);
        let tm = tets("scaled", &s);
        let q = quality::check(&tm.mesh);
        assert!(q.ok(), "{k}: {q:?}");
        (tm.mesh.n_cells(), tm.mesh.volume() / (k * k * k))
    };
    let (m, vm) = cells(1.0);
    for k in [1e-3, 1e3] {
        let (n, v) = cells(k);
        println!("scale {k}: {n} cells against {m}, volume {v} against {vm}");
        assert!((n as f64 / m as f64 - 1.0).abs() < 0.01, "{k}: {n} against {m} cells");
        assert!((v / vm - 1.0).abs() < 1e-6, "{k}: volume {v} against {vm}");
    }
}

#[test]
fn each_part_has_its_own_wall() {
    let (lo, hi) = ([-1.5, -1.0, -1.0], [1.5, 1.0, 1.0]);
    let a = ball_triangles([-0.7, 0.0, 0.0], 0.3, 0.03);
    let b = box_triangles([0.3, -0.2, -0.25], [0.8, 0.2, 0.25]);
    let (sa, sb) = (area(&a), area(&b));
    let s = spec(lo, hi, 0.5, vec![("Ball", a, 0.06), ("Box", b, 0.06)]);
    let tm = tets("two parts", &s);
    valid("two parts, tets", &tm.mesh, 12.0, 4.0 / 3.0 * PI * 0.027 + 0.5 * 0.4 * 0.5, 0.1);
    for (name, stl) in [("Ball", sa), ("Box", sb)] {
        let wall = patch_area(&tm.mesh, name);
        assert!((wall - stl).abs() < 0.1 * stl, "{name}: wall {wall} against {stl}");
    }
    let d = dual_of("two parts", &tm).expect("two parts make polyhedra");
    for (name, stl) in [("Ball", sa), ("Box", sb)] {
        let wall = patch_area(&d, name);
        assert!((wall - stl).abs() < 0.1 * stl, "{name}: polyhedral wall {wall} against {stl}");
    }
}
