// SPDX-License-Identifier: AGPL-3.0-or-later
//! What the unit tests of the device's operators share: the device, meshes of all shapes, and fields without order.

use super::{context, FvDevice, FvKernels, GpuContext, GpuGeom, GpuMesh, Kernels, Precision};
use crate::simple::{FlowBc, Settings, Simple};
use crate::{FvMesh, V3};
use fluidcraft_mesh::block::{hex_faces, BlockMesh, CellShape, SIDE_NAMES};
use fluidcraft_mesh::build::{build, PatchSpec};
use fluidcraft_mesh::PatchKind;
use std::collections::HashMap;
use std::sync::{Arc, Mutex};

#[path = "../../tests/common/thin_and_wide.rs"]
mod thin_and_wide;

type Cache = HashMap<Precision, (Arc<FvKernels>, Arc<Kernels>)>;

/// A graphics card or a software one, and the precisions it has; None without one, with a word on it.
pub fn device() -> Option<(Arc<GpuContext>, Vec<Precision>)> {
    match context() {
        Ok(c) => {
            let all = if c.f64 { vec![Precision::F64, Precision::F32] } else { vec![Precision::F32] };
            Some((c, all))
        }
        Err(e) => {
            println!("skipped: no GPU adapter ({e})");
            None
        }
    }
}

/// The operators of `m`, with the compiled kernels shared between the meshes.
pub fn device_of(ctx: &Arc<GpuContext>, m: &FvMesh, prec: Precision) -> FvDevice {
    static KERNELS: Mutex<Option<Cache>> = Mutex::new(None);
    let (fk, k) = {
        let mut all = KERNELS.lock().unwrap_or_else(|e| e.into_inner());
        all.get_or_insert_with(HashMap::new).entry(prec).or_insert_with(|| (Arc::new(FvKernels::new(ctx, prec).unwrap()), Arc::new(Kernels::new(ctx, prec).unwrap()))).clone()
    };
    let (mesh, geom) = (Arc::new(GpuMesh::upload(ctx, m).unwrap()), Arc::new(GpuGeom::upload(ctx, m, prec).unwrap()));
    let mut dev = FvDevice::from_parts(ctx, fk, k, mesh, geom).unwrap();
    dev.attach_topology(m);
    dev
}

/// Numbers from -1 to 1 without order, the same ones every time for the same `seed`.
pub fn noise(n: usize, seed: u64) -> Vec<f64> {
    let mut state = seed.wrapping_mul(0x9e37_79b9_7f4a_7c15) | 1;
    let mut next = || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        (state >> 11) as f64 / (1u64 << 52) as f64 - 1.0
    };
    (0..n).map(|_| next()).collect()
}

/// Meshes of every shape: even and distorted, flat cells, narrow and wide ones in turn, thin layers over a hill and over a sharp edge, a block with sharp edges on
/// the floor, a 2D mesh with empty sides, and layers a ten thousandth as thick as the cells over them.
pub fn meshes() -> Vec<(&'static str, FvMesh)> {
    let block = |shape: CellShape, size: V3, distort: f64| FvMesh::new(BlockMesh::new([6, 5, 4], [0.0; 3], size).shape(shape).distort(distort).build().unwrap());
    // (its layers may lean, by the tangent `lean` in the middle and not at all at the ends)
    let hill = |shape: CellShape, lean: f64| {
        let mut mesh = BlockMesh::new([6, 5, 6], [0.0; 3], [1.0; 3]).shape(shape).build().unwrap();
        let height = |x: f64, y: f64| 0.15 * (std::f64::consts::PI * x).sin() * (0.5 + y).sin();
        let points = mesh.points().iter().map(|&[x, y, z]| {
            let up = 0.01 * (1.4f64.powf(6.0 * z) - 1.0);
            [x + lean * up * (std::f64::consts::PI * x).sin(), y, height(x, y) + up]
        });
        let points = points.collect();
        mesh.set_points(points);
        FvMesh::new(mesh)
    };
    // (every other cell along the stream is five times as wide)
    let uneven = |shape: CellShape| {
        let mut mesh = BlockMesh::new([6, 5, 4], [0.0; 3], [6.0, 5.0, 4.0]).shape(shape).build().unwrap();
        let points = mesh.points().iter().map(|&[x, y, z]| [((x / 2.0).floor() * 6.0 + x % 2.0) / 18.0, 0.2 * y, 0.25 * z]);
        let points = points.collect();
        mesh.set_points(points);
        FvMesh::new(mesh)
    };
    let mut all = vec![
        ("boxes", block(CellShape::Hex, [1.0; 3], 0.0)),
        ("distorted boxes", block(CellShape::Hex, [1.0; 3], 0.2)),
        ("prisms", block(CellShape::Prism, [1.0; 3], 0.2)),
        ("tetrahedra", block(CellShape::Tet, [1.0; 3], 0.2)),
        ("polyhedra", block(CellShape::Poly, [1.0; 3], 0.2)),
        ("flat tetrahedra", block(CellShape::Tet, [1.0, 1.0, 0.1], 0.1)),
        ("flat prisms", block(CellShape::Prism, [1.0, 0.1, 1.0], 0.1)),
        ("flat boxes", block(CellShape::Hex, [1.0, 1.0, 0.06], 0.2)),
        ("flat polyhedra", block(CellShape::Poly, [1.0, 1.0, 0.06], 0.2)),
        ("sides of five and six corners", many_corners()),
        ("narrow and wide boxes", uneven(CellShape::Hex)),
        ("narrow and wide prisms", uneven(CellShape::Prism)),
        ("a hill of boxes", hill(CellShape::Hex, 0.0)),
        ("a hill of prisms", hill(CellShape::Prism, 0.0)),
        ("a hill under layers that lean by 58 degrees", hill(CellShape::Hex, 1.6)),
        ("layers of boxes over an edge", over_an_edge(CellShape::Hex, 0.25)),
        ("layers of short boxes over an edge", over_an_edge(CellShape::Hex, 0.005)),
        ("layers of prisms over an edge", over_an_edge(CellShape::Prism, 0.25)),
        ("round a block", round_a_block()),
        ("wedges that meet in an axis", round_an_axis()),
        ("in a plane", FvMesh::new(BlockMesh::new_2d(9, 7, [0.0, 0.0], [1.0, 0.8], 0.1).shape(CellShape::Prism).distort(0.15).build().unwrap())),
    ];
    all.extend(thin_and_wide::meshes(1e-4).map(|(name, mesh)| (name, FvMesh::new(mesh))));
    all
}

/// Whether `name` is one of [`meshes`] with layers a ten thousandth as thick as the cells over them.
pub fn as_thin_as_paper(name: &str) -> bool {
    thin_and_wide::NAMES.contains(&name)
}

/// Five thin layers and a thick one on a wall that turns away from them by 80 degrees halfway along: what comes over the edge passes the cells behind it
/// ([`crate::grad::edges`]). The cells are as long as this along the wall.
fn over_an_edge(shape: CellShape, length: f64) -> FvMesh {
    let mut mesh = BlockMesh::new([8, 4, 6], [0.0; 3], [1.0; 3]).shape(shape).build().unwrap();
    let half = 40f64.to_radians();
    let points = mesh.points().iter().map(|&[x, y, z]| {
        let (from, level) = ((8.0 * x).round() - 4.0, (6.0 * z).round());
        let height = 0.002 * (1.4f64.powf(level.min(5.0)) - 1.0) + if level > 5.0 { 0.3 } else { 0.0 };
        // (out from the wall, and at the edge halfway between its two sides)
        let out = if from == 0.0 { [0.0, 1.0 / half.cos()] } else { [from.signum() * half.sin(), half.cos()] };
        [length * from * half.cos() + height * out[0], y, -length * from.abs() * half.sin() + height * out[1]]
    });
    let points = points.collect();
    mesh.set_points(points);
    let m = FvMesh::new(mesh);
    assert!(m.edges().is_some_and(|e| (0..m.n_internal()).any(|f| e.goes_over(f))), "no layer of {shape:?} goes over the edge");
    m
}

/// Boxes, none of them quite straight, round a block that stands on the floor.
fn round_a_block() -> FvMesh {
    const N: [usize; 3] = [7, 6, 5];
    let at = |i: usize, j: usize, k: usize| (i * (N[1] + 1) + j) * (N[2] + 1) + k;
    let aside = noise(3 * (N[0] + 1) * (N[1] + 1) * (N[2] + 1), 5);
    let mut points = vec![];
    for i in 0..=N[0] {
        for j in 0..=N[1] {
            for k in 0..=N[2] {
                let on = |d: usize| if [i, j, k][d] > 0 && [i, j, k][d] < N[d] { 0.15 * aside[3 * at(i, j, k) + d] } else { 0.0 };
                points.push([(i as f64 + on(0)) / N[0] as f64, (j as f64 + on(1)) / N[1] as f64, (k as f64 + on(2)) / N[2] as f64]);
            }
        }
    }
    let mut cells = vec![];
    for (i, j, k) in (0..N[0]).flat_map(|i| (0..N[1]).flat_map(move |j| (0..N[2]).map(move |k| (i, j, k)))) {
        if !((2..5).contains(&i) && (2..4).contains(&j) && k < 3) {
            let corners = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)];
            cells.push(hex_faces(&corners.map(|(a, b, c)| at(i + a, j + b, k + c))));
        }
    }
    // (the points within the block are no cell's)
    let mut used = vec![usize::MAX; points.len()];
    let mut kept = vec![];
    for q in cells.iter_mut().flatten().flatten() {
        if used[*q] == usize::MAX {
            used[*q] = kept.len();
            kept.push(points[*q]);
        }
        *q = used[*q];
    }
    let sides = SIDE_NAMES.map(|name| PatchSpec::new(name, PatchKind::Patch));
    let side = |_: &[usize], p: &[V3]| (0..6).find(|side| p.iter().all(|x| x[side / 2] == (side % 2) as f64)).unwrap_or(4);
    FvMesh::new(build(kept, &cells, &sides, side).unwrap())
}

/// A room of which every cell goes round its middle, in two layers: 48 thin wedges that meet there, and 48 boxes from them to the sides.
fn round_an_axis() -> FvMesh {
    const AROUND: usize = 48;
    const LEVELS: [f64; 3] = [0.0, 0.4, 1.0];
    // round a square from corner to corner, 12 steps along each side
    let on_square = |k: usize| {
        let t = (k % 12) as f64 / 6.0 - 1.0;
        [[t, -1.0], [1.0, t], [-t, 1.0], [-1.0, -t]][k / 12]
    };
    let (at, up) = (|i: usize, j: usize| if i == 0 { 0 } else { 1 + (i - 1) * AROUND + j % AROUND }, 1 + 2 * AROUND);
    let mut points = vec![];
    for z in LEVELS {
        points.push([0.5, 0.5, z]);
        points.extend((0..2 * AROUND).map(|k| (on_square(k % AROUND), 0.25 * (1 + k / AROUND) as f64)).map(|(way, far)| [0.5 + far * way[0], 0.5 + far * way[1], z]));
    }
    let mut cells = vec![];
    for (k, i, j) in (0..2).flat_map(|k| (0..2).flat_map(move |i| (0..AROUND).map(move |j| (k, i, j)))) {
        let mut round = vec![at(i, j), at(i + 1, j), at(i + 1, j + 1), at(i, j + 1)];
        round.truncate(3 + i);
        round.iter_mut().for_each(|a| *a += k * up);
        let mut faces: Vec<Vec<usize>> = (0..round.len()).map(|a| (round[a], round[(a + 1) % round.len()])).map(|(a, b)| vec![a, b, b + up, a + up]).collect();
        faces.push(round.iter().map(|a| a + up).collect());
        faces.push(round);
        cells.push(faces);
    }
    let sides = SIDE_NAMES.map(|name| PatchSpec::new(name, PatchKind::Patch));
    let side = |_: &[usize], p: &[V3]| (0..6).find(|side| p.iter().all(|x| x[side / 2] == (side % 2) as f64)).unwrap();
    FvMesh::new(build(points, &cells, &sides, side).unwrap())
}

/// Two flat cells over each other in every column of a slab, cut at another height than in the columns beside it: all of
/// their sides but the lids have more than four corners, and none is flat.
fn many_corners() -> FvMesh {
    const N: [usize; 2] = [6, 5];
    let levels = [0.0, 0.35, 0.5, 0.65, 1.0];
    let at = |i: usize, j: usize, k: usize| (i * (N[1] + 1) + j) * 5 + k;
    let aside = noise((N[0] + 1) * (N[1] + 1) * 5, 3);
    let mut points = vec![];
    for i in 0..=N[0] {
        for j in 0..=N[1] {
            for (k, level) in levels.iter().enumerate() {
                let inside = |i: usize, n: usize| if i > 0 && i < n { 0.02 } else { 0.0 };
                let (a, b) = (aside[points.len()], aside[(7 * points.len()) % aside.len()]);
                points.push([i as f64 / N[0] as f64 + inside(i, N[0]) * a, j as f64 / N[1] as f64 + inside(j, N[1]) * b, 0.04 * (level + inside(k, 4) * (a - b))]);
            }
        }
    }
    let mut cells = vec![];
    for i in 0..N[0] {
        for j in 0..N[1] {
            let cut = 1 + (i + j) % 3;
            let corners = [(i, j), (i + 1, j), (i + 1, j + 1), (i, j + 1)];
            for (low, high) in [(0, cut), (cut, 4)] {
                let lid = |k: usize| corners.iter().map(|&(i, j)| at(i, j, k)).collect::<Vec<_>>();
                let mut faces = vec![lid(low).into_iter().rev().collect(), lid(high)];
                for side in 0..4 {
                    let ((a, b), (c, d)) = (corners[side], corners[(side + 1) % 4]);
                    // the column beside this one has its own cut there, and the face ends at it
                    let beside = [(i as i32, j as i32 - 1), (i as i32 + 1, j as i32), (i as i32, j as i32 + 1), (i as i32 - 1, j as i32)][side];
                    let outside = beside.0 < 0 || beside.1 < 0 || beside.0 >= N[0] as i32 || beside.1 >= N[1] as i32;
                    let other = if outside { cut } else { 1 + (beside.0 + beside.1) as usize % 3 };
                    let mut ends = vec![low, high];
                    if other > low && other < high {
                        ends.insert(1, other);
                    }
                    for part in ends.windows(2) {
                        let up = (part[0]..=part[1]).map(|k| at(c, d, k));
                        faces.push((part[0]..=part[1]).rev().map(|k| at(a, b, k)).chain(up).collect());
                    }
                }
                cells.push(faces);
            }
        }
    }
    let sides = SIDE_NAMES.map(|name| PatchSpec::new(name, PatchKind::Patch));
    let side = |_: &[usize], p: &[V3]| {
        let on = |d: usize, at: f64| p.iter().all(|x| (x[d] - at).abs() < 1e-12);
        (0..3).find_map(|d| [0.0, [1.0, 1.0, 0.04][d]].iter().position(|at| on(d, *at)).map(|end| 2 * d + end)).unwrap()
    };
    FvMesh::new(build(points, &cells, &sides, side).unwrap())
}

/// A flow through `m`, one of [`meshes`], from side to side between walls and a symmetry plane, with a velocity and a pressure without order.
pub fn flow(m: FvMesh, settings: Settings) -> Simple {
    flow_at(1.0, m, settings)
}

/// [`flow`] with the speed `speed`, m/s.
pub fn flow_at(speed: f64, m: FvMesh, settings: Settings) -> Simple {
    flow_through([FlowBc::inlet(move |_| [speed, 0.0, 0.0]), FlowBc::Outlet(0.0)], speed, m, settings)
}

/// [`flow_at`] with other `ends` than an inlet and an outlet.
pub fn flow_through(ends: [FlowBc; 2], speed: f64, m: FvMesh, settings: Settings) -> Simple {
    let flat = m.mesh.patch("zmin").is_none_or(|p| p.kind == PatchKind::Empty);
    let [first, last] = ends;
    let mut bcs = vec![("xmin", first), ("xmax", last), ("ymin", FlowBc::Wall([0.0; 3])), ("ymax", FlowBc::Symmetry)];
    if !flat {
        bcs.extend([("zmin", FlowBc::Wall([0.0; 3])), ("zmax", FlowBc::Wall([0.3 * speed, 0.0, 0.0]))]);
    }
    // (the ends of a period are no longer there)
    bcs.retain(|(name, _)| m.mesh.patch(name).is_some());
    let mut s = Simple::new(m, &bcs, settings).unwrap();
    let (n, nb) = (s.m.n_cells(), s.p.boundary.len());
    for i in 0..s.dims {
        s.u[i].cells = noise(n, 11 + i as u64).iter().map(|x| speed * (0.3 * x + if i == 0 { 1.0 } else { 0.0 })).collect();
    }
    s.p.cells = noise(n, 21).iter().map(|x| speed * speed * x).collect();
    for (b, x) in noise(nb, 22).into_iter().enumerate() {
        s.p.boundary[b] = s.p.cells[s.m.mesh.owner()[s.m.n_internal() + b]] + 0.2 * speed * speed * x;
    }
    s
}

/// Say where the most of `got` is off from `want` by more than the share `within` of the largest there.
pub fn same(got: &[f64], want: &[f64], within: f64, what: &str) {
    assert_eq!(got.len(), want.len(), "{what}");
    let largest = want.iter().map(|v| v.abs()).fold(1e-300, f64::max);
    let (at, off) = got.iter().zip(want).map(|(a, b)| (a - b).abs()).enumerate().fold((0, 0.0), |m, x| if x.1 > m.1 || x.1.is_nan() { x } else { m });
    assert!(off <= within * largest, "{what}: off by {:.1e} of the largest, at {at}: {} for {}", off / largest, got[at], want[at]);
}

/// [`same`] for vectors.
pub fn same_vectors(got: &[V3], want: &[V3], within: f64, what: &str) {
    same(got.as_flattened(), want.as_flattened(), within, what);
}
