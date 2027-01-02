// SPDX-License-Identifier: AGPL-3.0-or-later
//! A uniform stream between slip sides stays uniform on cells of every shape: a little noise in it dies out, however flat the
//! cells are. With the centres of flat triangles and tetrahedra in the middle of their faces, as those of the cells of a wall layer,
//! it grew instead. On triangles four times as long as high, in a mesh as deep as those that come from other programs often are,
//! 0.13.0 lost the stream in iteration 28.
//!
//! It dies out too where the stream leaves at a given velocity, through a fan that draws it out or on the lee side of a domain with
//! a wind given all round. Until December 2026 the fluid left with that velocity whatever its own was, so that nothing said what
//! the one in the last cells was: noise grew on every mesh, on tetrahedra to several times the speed of the stream. And so it does
//! where a flow-split outlet takes it all. The velocity on those was held at zero: in the last cells the stream was off by 94 % of its
//! speed even on straight boxes, and on many other meshes it was lost.
//!
//! On tetrahedra twice as long across the stream as along it or longer, it grew at the outlet up to 0.14.0, by up to 1.3 times in every iteration, and a duct
//! with such cells was lost: what left a cell was mostly the velocity of the cells beside it (`grad::openings`). And beside a plane of symmetry it grew
//! on tetrahedra and prisms, by up to 1.5 times, where an iteration keeps more than half of the latest velocity and takes that to the faces with its own slopes
//! (`simple::parts`).
//!
//! A stream whose speed is given and changes with time stays uniform as well, a breath or a gust: the pressure that makes it go faster
//! is there from the first cells on. Until December 2026 the cells at an inlet got half of it, and the slowest were 50 to 86 % behind.

use fluidcraft_fv::ops::TimeScheme;
use fluidcraft_fv::simple::{FlowBc, Settings, Simple};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::{BlockMesh, CellShape, SIDE_NAMES};
use fluidcraft_mesh::build::{build, PatchSpec};
use fluidcraft_mesh::octree::{generate, OctreeSpec, RefinementBox};
use fluidcraft_mesh::{PatchKind, PolyMesh};
use std::cell::RefCell;

/// The speed of the stream, m/s, and the height of a cell, m.
const SPEED: f64 = 4.0;
const HEIGHT: f64 = 0.05;

/// Numbers between -1 and 1, the same ones every time.
fn numbers(mut seed: u64) -> impl FnMut() -> f64 {
    move || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        (seed >> 33) as f64 / (1u64 << 30) as f64 - 1.0
    }
}

/// How far the stream is from uniform after `iterations` from a start with a thousandth of noise, as a share of its speed: the
/// cell that is farthest off. It leaves through `out`. The numerics are the ones the program picks for the shape of the cells
/// (`FvSolver::new`).
fn left_after(iterations: usize, mesh: PolyMesh, out: &FlowBc) -> f64 {
    left_at((0.6, None), iterations, mesh, out)
}

/// [`left_after`] with this relaxation of the velocity, and with that of the pressure where it is given.
fn left_at((alpha_u, alpha_p): (f64, Option<f64>), iterations: usize, mesh: PolyMesh, out: &FlowBc) -> f64 {
    let m = FvMesh::new(mesh);
    let patches: Vec<(String, PatchKind)> = m.mesh.patches().iter().map(|p| (p.name.clone(), p.kind)).collect();
    let bcs: Vec<(&str, FlowBc)> = patches
        .iter()
        .map(|(name, kind)| match (name.as_str(), kind) {
            ("in", _) => ("in", FlowBc::inlet(|_| [SPEED, 0.0, 0.0])),
            ("out", _) => ("out", out.clone()),
            (side, PatchKind::Empty) => (side, FlowBc::Empty),
            (side, _) => (side, FlowBc::Symmetry),
        })
        .collect();
    let faces = m.faces_per_cell();
    let alpha_p = alpha_p.unwrap_or(if (5.0..=8.0).contains(&faces) { 1.0 } else { 0.7 });
    let settings = Settings { nu: 1.5e-5, alpha_u, alpha_p, non_orth_correctors: (faces <= 8.0) as usize, ..Default::default() };
    let plane = patches.iter().any(|(_, kind)| *kind == PatchKind::Empty);
    let mut s = Simple::new(m, &bcs, settings).unwrap();
    s.limit_convection = faces < 5.0;
    let noise = RefCell::new(numbers(12345));
    let some = |share: f64| share * SPEED * (*noise.borrow_mut())();
    s.set_velocity(|_| [SPEED + some(1e-3), some(1e-3), if plane { 0.0 } else { some(1e-3) }]);
    for _ in 0..iterations {
        s.iterate();
    }
    let off = |c: usize| (0..3).map(|i| (s.u[i].cells[c] - if i == 0 { SPEED } else { 0.0 }).powi(2)).sum::<f64>().sqrt() / SPEED;
    (0..s.m.n_cells()).map(off).fold(0.0, |worst, x| if x.is_finite() { worst.max(x) } else { f64::INFINITY })
}

/// Fails when more than a share `most` of the speed is left as noise after `iterations` on any of the meshes `made` for cells of these lengths over
/// their height.
fn dies_out(what: &str, lengths: &[f64], (iterations, most): (usize, f64), made: impl Fn(f64) -> PolyMesh) {
    for &long in lengths {
        for (way, out) in [("an outlet", FlowBc::Outlet(0.0)), ("a given velocity", FlowBc::inlet(|_| [SPEED, 0.0, 0.0])), ("a flow split", FlowBc::Outflow(1.0))] {
            let left = left_after(iterations, made(long), &out);
            println!("{what}, {long} times as long as high, out through {way}: {left:.1e} of the speed is left");
            assert!(left < most, "{what}, {long} times as long as high, out through {way}: {left:.1e} of the speed is left of the noise, or it has grown");
        }
    }
}

#[test]
fn noise_in_a_stream_dies_out_on_flat_cells_in_a_plane() {
    for (shape, name) in [(CellShape::Hex, "quads"), (CellShape::Prism, "triangles"), (CellShape::Poly, "polygons")] {
        for (depth, uneven) in [(HEIGHT, 0.0), (20.0 * HEIGHT, 0.0), (20.0 * HEIGHT, 0.2)] {
            dies_out(&format!("{name} in a mesh {depth} m deep, uneven by {uneven}"), &[1.0, 4.0, 8.0, 16.0, 32.0], (200, 1e-3), |long| {
                let (nx, ny) = (12, 8);
                let b = BlockMesh::new_2d(nx, ny, [0.0; 2], [long * HEIGHT * nx as f64, HEIGHT * ny as f64], depth).shape(shape);
                let b = b.side(0, "in", PatchKind::Patch).side(1, "out", PatchKind::Patch).side(2, "low", PatchKind::Symmetry).side(3, "high", PatchKind::Symmetry);
                if uneven > 0.0 { b.distort(uneven) } else { b }.build().unwrap()
            });
        }
    }
}

#[test]
fn noise_in_a_stream_dies_out_on_flat_cells_in_space() {
    for (shape, name) in [(CellShape::Hex, "hexahedra"), (CellShape::Prism, "prisms"), (CellShape::Tet, "tetrahedra"), (CellShape::Poly, "polyhedra")] {
        for (uneven, lengths) in [(0.0, vec![4.0, 8.0, 32.0]), (0.2, vec![1.0, 8.0])] {
            dies_out(&format!("{name}, uneven by {uneven}"), &lengths, (200, 1e-3), |long| {
                let n = [8, 4, 4];
                let mut b = BlockMesh::new(n, [0.0; 3], [long * HEIGHT * n[0] as f64, HEIGHT * n[1] as f64, HEIGHT * n[2] as f64]).shape(shape);
                b = b.side(0, "in", PatchKind::Patch).side(1, "out", PatchKind::Patch);
                for (k, side) in ["left", "right", "low", "high"].into_iter().enumerate() {
                    b = b.side(k + 2, side, PatchKind::Symmetry);
                }
                if uneven > 0.0 { b.distort(uneven) } else { b }.build().unwrap()
            });
        }
    }
}

/// Six by six by six boxes with sides of these lengths over [`HEIGHT`], cut into cells of this `shape`; each box the mirror image of those beside it where
/// they are cut `in turn`.
fn cut_boxes(shape: CellShape, sides: [f64; 3], in_turn: bool) -> PolyMesh {
    let n = 6;
    let named = |mut b: BlockMesh| {
        b = b.side(0, "in", PatchKind::Patch).side(1, "out", PatchKind::Patch);
        for (k, side) in ["left", "right", "low", "high"].into_iter().enumerate() {
            b = b.side(k + 2, side, PatchKind::Symmetry);
        }
        b
    };
    let all = named(BlockMesh::new([n; 3], [0.0; 3], sides.map(|s| n as f64 * HEIGHT * s)));
    if !in_turn {
        return all.shape(shape).build().unwrap();
    }
    let corner = |at: [usize; 3]| at[0] + (n + 1) * (at[1] + (n + 1) * at[2]);
    let points = (0..(n + 1).pow(3)).map(|p| [p % (n + 1), p / (n + 1) % (n + 1), p / (n + 1).pow(2)].map(|i| i as f64));
    let points = points.map(|at| [0, 1, 2].map(|k| at[k] * HEIGHT * sides[k])).collect();
    // (the cells of one box, by its corners)
    let one = BlockMesh::new([1; 3], [0.0; 3], [1.0; 3]).shape(shape).build().unwrap();
    let mut cells = Vec::new();
    for b in 0..n.pow(3) {
        let at = [b % n, b / n % n, b / n.pow(2)];
        let moved = |p: usize| corner([0, 1, 2].map(|k| at[k] + usize::from((one.points()[p][k] > 0.5) != (at[k] % 2 == 1))));
        cells.extend((0..one.n_cells()).map(|c| one.cell_faces(c).iter().map(|f| one.face(*f).iter().map(|p| moved(*p)).collect::<Vec<_>>()).collect::<Vec<_>>()));
    }
    let far = sides.map(|s| n as f64 * HEIGHT * s);
    let specs: Vec<PatchSpec> = all.build().unwrap().patches().iter().map(|p| PatchSpec::new(&p.name, p.kind)).collect();
    build(points, &cells, &specs, |_, p| {
        let on = |k: usize, v: f64| p.iter().all(|q| (q[k] - v).abs() < 1e-9);
        (0..6).position(|i| on(i / 2, [0.0, far[i / 2]][i % 2])).unwrap()
    })
    .unwrap()
}

/// Fails when more than a thousandth of the speed is left as noise after 200 iterations on boxes with these `sides` (along the stream and across it), cut into cells of this
/// `shape`, with any of these relaxations of the velocity and the pressure. (Out through a flow split noise can still grow where the boxes are five times as wide as long, and
/// that is left out here: `docs/known-limits.md`.)
fn dies_out_in_boxes(shape: CellShape, sides: &[[f64; 3]], in_turn: bool, relaxations: &[(f64, Option<f64>)]) {
    for sides in sides {
        let wide = sides[1].max(sides[2]) > 3.0 * sides[0];
        for relaxation in relaxations {
            let ways = [("an outlet", FlowBc::Outlet(0.0)), ("a given velocity", FlowBc::inlet(|_| [SPEED, 0.0, 0.0])), ("a flow split", FlowBc::Outflow(1.0))];
            for (way, out) in &ways[..if wide { 2 } else { 3 }] {
                let left = left_at(*relaxation, 200, cut_boxes(shape, *sides, in_turn), out);
                let what = format!("{shape:?} from boxes of {sides:?}{}, relaxation {relaxation:?}, out through {way}", if in_turn { ", cut in turn" } else { "" });
                println!("{what}: {left:.1e} of the speed is left");
                assert!(left < 1e-3, "{what}: {left:.1e} of the speed is left");
            }
        }
    }
}

#[test]
fn noise_in_a_stream_dies_out_on_cells_stretched_across_it() {
    let sides = [[1.0, 3.0, 1.0], [1.0, 5.0, 1.0], [1.0, 1.0, 5.0], [1.0, 3.0, 3.0], [1.0, 5.0, 5.0]];
    dies_out_in_boxes(CellShape::Tet, &sides, false, &[(0.3, None), (0.6, None)]);
    dies_out_in_boxes(CellShape::Prism, &[[1.0, 3.0, 1.0], [1.0, 1.0, 5.0]], false, &[(0.3, None), (0.6, None)]);
}

/// (With all of the pressure's correction, as meshes get whose cells have five sides or more in the mean.)
#[test]
fn noise_in_a_stream_dies_out_beside_mirrors_where_much_of_the_velocity_is_kept() {
    dies_out_in_boxes(CellShape::Tet, &[[1.0; 3], [5.0, 1.0, 1.0], [1.0, 3.0, 3.0]], true, &[(0.2, Some(1.0)), (0.4, Some(1.0))]);
    dies_out_in_boxes(CellShape::Tet, &[[1.0, 5.0, 5.0]], true, &[(0.2, Some(1.0))]);
    dies_out_in_boxes(CellShape::Prism, &[[1.0; 3], [1.0, 3.0, 3.0], [1.0, 5.0, 5.0]], false, &[(0.2, Some(1.0)), (0.4, Some(1.0))]);
}

const LOWER_HALF: [f64; 3] = [6.0, 6.0, 2.9];

/// The cells of an octree, 6 x 6 x 6 of them and those in the corner that reaches to `fine` half as large, pressed flat until they are `flat` times as high as
/// wide. The points between the sides are moved by up to a fifth of the large ones' size.
fn pressed_flat(flat: f64, fine: [f64; 3], seed: u64) -> PolyMesh {
    let mut spec = OctreeSpec::new([0.0; 3], [6.0; 3], 1.0);
    spec.buffer_layers = 1;
    spec.boxes = vec![RefinementBox { min: [0.0; 3], max: fine, size: 0.5 }];
    let mut mesh = generate(&spec).unwrap().mesh;
    let mut random = numbers(seed);
    let moved = mesh.points().iter().map(|p| p.map(|x| (x, 0.2 * random())).map(|(x, by)| if x < 1e-9 || x > 6.0 - 1e-9 { x } else { x + by }));
    let points = moved.map(|[x, y, z]| [x, y, flat * z]).collect();
    mesh.set_points(points);
    mesh.name_patches(|p| match p.name.as_str() {
        "domain/x-" => ("in".into(), PatchKind::Patch),
        "domain/x+" => ("out".into(), PatchKind::Patch),
        side => (side.into(), PatchKind::Symmetry),
    });
    mesh
}

/// In a flat cell with six faces or more the slope of the pressure is all that pushes the fluid. Beside finer cells such a one may send on little of its own
/// value, and its slope was held then to what the pressure rises by around it: to nothing, where its pressure is higher, or lower, than in all the cells
/// around. The rule at closed sides asked for more and more there and was never answered, and the stream was lost in some hundred iterations
/// (`giving_way` in `grad.rs`).
#[test]
fn noise_in_a_stream_dies_out_on_flat_boxes_with_finer_ones_below() {
    for seed in [7936, 15855] {
        dies_out(&format!("boxes pressed flat, {seed}"), &[5.0, 8.0], (200, 1e-3), |long| pressed_flat(1.0 / long, LOWER_HALF, seed));
    }
}

/// Pressed flatter still, such cells lean on the ones over and under them as bricks do that hardly cover each other. Along their narrow sides the rule at closed
/// sides then answered itself (`LEANS` in `simple/walls.rs`), and the stream was lost in 23 to 190 iterations on 31 of 48 meshes. And where the points have moved
/// by many times the height of the cells, a narrow face may be turned over half-way along. Its centre was two cells away then, and on the fourth of these meshes
/// the fluid beside it stayed off by 1.3 times the speed of the stream (`PolyMesh::hold_face_centres`). On the first and the last two noise comes back where a cell takes its
/// own value for what the sides of it leave open (`BentLayers::slope` in `grad/layers.rs`).
#[test]
fn noise_in_a_stream_dies_out_on_very_flat_boxes_that_lean_on_each_other() {
    const FRONT_HALF: [f64; 3] = [2.9, 6.0, 6.0];
    for (fine, seed) in [(LOWER_HALF, 7936), (LOWER_HALF, 47531), (FRONT_HALF, 31693), (FRONT_HALF, 47531), (LOWER_HALF, 63369), (FRONT_HALF, 95045)] {
        dies_out(&format!("boxes pressed very flat, fine to {fine:?}, {seed}"), &[20.0, 100.0 / 3.0], (200, 1e-9), |long| pressed_flat(1.0 / long, fine, seed));
    }
}

/// Quads `long` times as long as high, half of them cut in two along one of their diagonals, in a mesh 1 m deep.
fn quads_and_triangles(long: f64) -> PolyMesh {
    let (nx, ny) = (16, 12);
    let (dx, dy) = (long * HEIGHT, HEIGHT);
    let flat: Vec<[f64; 2]> = (0..=ny).flat_map(|j| (0..=nx).map(move |i| [i as f64 * dx, j as f64 * dy])).collect();
    let points: Vec<[f64; 3]> = [0.0, 1.0].iter().flat_map(|&z| flat.iter().map(move |p| [p[0], p[1], z])).collect();
    let mut random = numbers(777);
    let mut rings: Vec<Vec<usize>> = Vec::new();
    for j in 0..ny {
        for i in 0..nx {
            let low = j * (nx + 1) + i;
            let (a, b, c, d) = (low, low + 1, low + nx + 2, low + nx + 1);
            match (random() < 0.0, random() < 0.0) {
                (false, _) => rings.push(vec![a, b, c, d]),
                (true, false) => rings.extend([vec![a, b, c], vec![a, c, d]]),
                (true, true) => rings.extend([vec![a, b, d], vec![b, c, d]]),
            }
        }
    }
    let cell = |ring: &Vec<usize>| {
        let n = ring.len();
        let mut faces: Vec<Vec<usize>> = vec![ring.iter().rev().copied().collect(), ring.iter().map(|q| q + flat.len()).collect()];
        faces.extend((0..n).map(|k| (ring[k], ring[(k + 1) % n])).map(|(a, b)| vec![a, b, b + flat.len(), a + flat.len()]));
        faces
    };
    let cells: Vec<Vec<Vec<usize>>> = rings.iter().map(cell).collect();
    let sides =
        [("in", PatchKind::Patch), ("out", PatchKind::Patch), ("low", PatchKind::Symmetry), ("high", PatchKind::Symmetry), ("front", PatchKind::Empty), ("back", PatchKind::Empty)];
    let sides = sides.map(|(name, kind)| PatchSpec::new(name, kind));
    build(points, &cells, &sides, |_, p| {
        let all = |k: usize, v: f64| p.iter().all(|q| (q[k] - v).abs() < 1e-9);
        let planes = [(0, 0.0), (0, nx as f64 * dx), (1, 0.0), (1, ny as f64 * dy), (2, 0.0), (2, 1.0)];
        planes.iter().position(|&(k, v)| all(k, v)).unwrap()
    })
    .unwrap()
}

/// (Out through a given velocity, or with cells 32 times as long as high, noise can grow tenfold for some hundred iterations before it dies. When that is
/// hangs on the last digits, so this runs longer and asks for less to be left.)
#[test]
fn noise_in_a_stream_dies_out_on_quads_and_triangles_side_by_side() {
    dies_out("quads and triangles", &[1.0, 4.0, 8.0, 16.0, 32.0], (600, 1e-4), quads_and_triangles);
}

/// Water at rest that is set going by the velocity given on one side of the box or on all of them, faster and faster.
#[test]
fn a_stream_that_goes_faster_and_faster_stays_uniform() {
    let push = [3.0, 1.0, -2.0];
    for shape in [CellShape::Hex, CellShape::Prism, CellShape::Tet, CellShape::Poly] {
        for (scheme, all_round) in [(TimeScheme::Euler, true), (TimeScheme::Bdf2, true), (TimeScheme::Bdf2, false)] {
            // (in at one end and out at the other the stream goes along the sides between them)
            let push = if all_round { push } else { [push[0], 0.0, 0.0] };
            let speed = move |t: f64| push.map(|a| a * t);
            let given = |k: usize| all_round || k == 0;
            let b = BlockMesh::new([5; 3], [0.0; 3], [1.0, 0.8, 0.6]).shape(shape).distort(0.2);
            let kind = |k: usize| if all_round || k < 2 { PatchKind::Patch } else { PatchKind::Symmetry };
            let mesh = (0..6).fold(b, |b, k| b.side(k, SIDE_NAMES[k], kind(k))).build().unwrap();
            for out in [FlowBc::Outlet(0.0), FlowBc::Outflow(1.0)].into_iter().take(if all_round { 1 } else { 2 }) {
                let bc = |k: usize| match k {
                    _ if given(k) => FlowBc::inlet(|_| [0.0; 3]),
                    1 => out.clone(),
                    _ => FlowBc::Symmetry,
                };
                let bcs: Vec<(&str, FlowBc)> = (0..6).map(|k| (SIDE_NAMES[k], bc(k))).collect();
                let mut s = Simple::new(FvMesh::new(mesh.clone()), &bcs, Settings { nu: 1e-6, ..Default::default() }).unwrap();
                (0..6).filter(|k| given(*k)).for_each(|k| s.follow_time(SIDE_NAMES[k], move |t, _| speed(t)).unwrap());
                let dt = 0.01;
                s.start_transient(dt, scheme);
                let mut worst = 0.0f64;
                for k in 1..=10 {
                    s.step(20, 0.0);
                    let u = speed(k as f64 * dt);
                    let off = (0..s.m.n_cells()).map(|c| (0..3).map(|i| (s.u[i].cells[c] - u[i]).abs()).fold(0.0, f64::max)).fold(0.0, f64::max);
                    worst = worst.max(off / u[0]);
                }
                let how = if all_round {
                    "given all round".into()
                } else {
                    format!("given at one end, out through {}", if matches!(out, FlowBc::Outflow(_)) { "a flow split" } else { "an outlet" })
                };
                println!("{shape:?} {scheme:?}, {how}: off by {worst:.1e} of the speed");
                assert!(worst < 2e-3, "{shape:?} {scheme:?}, {how}: off by {worst:.1e} of the speed");
            }
        }
    }
}
