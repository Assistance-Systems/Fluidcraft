// SPDX-License-Identifier: AGPL-3.0-or-later
//! Steady flows whose answer is known, on the cells that a mesher makes and set up as the program does it: water through a nozzle on four kinds of cells and round a
//! bend on two, a cylinder that draws in the water round it through thin layers, one that turns and takes the fluid along, and a stream that leaves the edges of a ramp, of
//! a slanted back and of square steps up and down with thin layers on them. All were wrong in 0.14.0, and most hung on the relaxation or on the shape of the cells: what
//! pushes a cell came from the slope of the pressure in it and not from the pressure on its faces, what goes through a face took the pressure's slope apart in another way
//! than the cell, and the layers on the two sides of an edge were taken for one.

use fluidcraft_fv::ops::Convection;
use fluidcraft_fv::simple::{FlowBc, Settings, Simple};
use fluidcraft_fv::turbulence::{Inflow, Model, WallTreatment};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::{hex_faces, BlockMesh, CellShape};
use fluidcraft_mesh::build::{build, PatchSpec};
use fluidcraft_mesh::{PatchKind, PolyMesh};
use std::f64::consts::{FRAC_PI_2, PI, TAU};

const SHAPES: [CellShape; 4] = [CellShape::Hex, CellShape::Prism, CellShape::Tet, CellShape::Poly];

/// A steady run with the program's own numerics, but for the relaxation `alpha_u` of the velocity.
fn steady(mesh: PolyMesh, sides: &[(&str, FlowBc)], nu: f64, convection: Convection, alpha_u: f64) -> Simple {
    let m = FvMesh::new(mesh);
    let faces = m.faces_per_cell();
    let alpha_p = if (5.0..=8.0).contains(&faces) { 1.0 } else { 0.7 };
    let non_orth_correctors = if faces > 8.0 { 0 } else { 1 };
    Simple::new(m, sides, Settings { nu, alpha_u, alpha_p, non_orth_correctors, convection, ..Default::default() }).unwrap()
}

/// `n` iterations, the first 60 of them with bounded slopes, and all on tetrahedra.
fn iterate(s: &mut Simple, n: usize) {
    for i in 0..n {
        s.limit_convection = i < 60 || s.m.faces_per_cell() < 5.0;
        s.iterate();
    }
}

fn speed(s: &Simple, c: usize) -> f64 {
    (0..3).map(|i| s.u[i].cells[c].powi(2)).sum::<f64>().sqrt()
}

/// A nozzle 2 m long that narrows from 0.2 m to 0.102 m: how far the speeds in the upper part are from those by its area, over them (the root of the
/// mean square, and the farthest off).
fn off_in_a_nozzle(shape: CellShape) -> [f64; 2] {
    let (long, high) = (2.0, 0.2);
    let floor = move |x: f64| 0.49 * high * (PI * x / (2.0 * long)).sin().powi(2);
    let names = [(0, "in", PatchKind::Patch), (1, "out", PatchKind::Patch), (2, "floor", PatchKind::Wall)];
    let flat = [(3, "top", PatchKind::Symmetry), (4, "left", PatchKind::Symmetry), (5, "right", PatchKind::Symmetry)];
    let block = BlockMesh::new([40, 6, 4], [0.0; 3], [long, high, 0.1]).shape(shape);
    let mut mesh = names.iter().chain(&flat).fold(block, |b, (k, name, kind)| b.side(*k, name, *kind)).build().unwrap();
    let points = mesh.points().iter().map(|p| [p[0], floor(p[0]) + p[1] * (1.0 - floor(p[0]) / high), p[2]]).collect();
    mesh.set_points(points);
    let sides = [("in", FlowBc::inlet(|_| [1.0, 0.0, 0.0])), ("out", FlowBc::Outlet(0.0)), ("floor", FlowBc::Wall([0.0; 3])), ("top", FlowBc::Symmetry)];
    let mut s = steady(mesh, &[&sides[..], &[("left", FlowBc::Symmetry), ("right", FlowBc::Symmetry)]].concat(), 1e-7, Convection::LinearUpwind, 0.6);
    s.set_velocity(|_| [1.0, 0.0, 0.0]);
    s.potential_start();
    iterate(&mut s, 300);
    let cc = s.m.mesh.cell_centres();
    let off = (0..cc.len()).filter(|&c| cc[c][0] < 0.95 * long && cc[c][1] > 0.6 * high).map(|c| speed(&s, c) * (1.0 - floor(cc[c][0]) / high) - 1.0);
    let off: Vec<f64> = off.collect();
    [(off.iter().map(|e| e * e).sum::<f64>() / off.len() as f64).sqrt(), off.iter().fold(0.0, |a: f64, e| a.max(e.abs()))]
}

/// In 0.14.0 the speed was off by 0.15 % on boxes, by 6.9 % on prisms (17 % in the worst cell), by 2.3 % on tetrahedra (13 %) and by 1.2 % on polyhedra.
#[test]
fn a_nozzle_speeds_the_water_up_by_its_area() {
    for (shape, limits) in SHAPES.into_iter().zip([[0.002, 0.005], [0.002, 0.005], [0.002, 0.005], [0.013, 0.025]]) {
        let off = off_in_a_nozzle(shape);
        println!("{shape:?}: speed off by {:.3} %, at most {:.2} %", 100.0 * off[0], 100.0 * off[1]);
        assert!(off[0] < limits[0] && off[1] < limits[1], "{shape:?}: off by {off:.4?}, may be {limits:?}");
    }
}

/// A channel 1 m wide that goes 2 m straight on, round a quarter of a circle of 1.25 m and 3 m straight on again: the total pressure that water loses in it at
/// 1 m/s, over ρ U²/2. There is next to no friction, and so no loss.
fn lost_in_a_bend(shape: CellShape, alpha_u: f64) -> f64 {
    let (before, radius, after) = (2.0, 1.25, 3.0);
    let round = radius * FRAC_PI_2;
    let long = before + round + after;
    let names = [(0, "in", PatchKind::Patch), (1, "out", PatchKind::Patch), (2, "outer", PatchKind::Wall), (3, "inner", PatchKind::Wall)];
    let block = names.iter().fold(BlockMesh::new_2d(70, 10, [0.0, -0.5], [long, 0.5], 0.1).shape(shape), |b, (k, name, kind)| b.side(*k, name, *kind));
    let mut mesh = block.build().unwrap();
    let points = mesh.points().iter().map(|p| {
        let (x, r) = (p[0] - before, radius - p[1]);
        let turned = (x / radius).clamp(0.0, FRAC_PI_2);
        let further = if x < 0.0 { [x, 0.0] } else { [0.0, (x - round).max(0.0)] };
        [r * turned.sin() + further[0], radius - r * turned.cos() + further[1], p[2]]
    });
    let points = points.collect();
    mesh.set_points(points);
    let sides = [("in", FlowBc::inlet(|_| [1.0, 0.0, 0.0])), ("out", FlowBc::Outlet(0.0)), ("outer", FlowBc::Wall([0.0; 3])), ("inner", FlowBc::Wall([0.0; 3]))];
    let mut s = steady(mesh, &sides, 1e-7, Convection::LimitedLinear, alpha_u);
    s.potential_start();
    iterate(&mut s, 400);
    let head = |name: &str| {
        let (mut flow, mut head) = (0.0, 0.0);
        for f in s.m.mesh.patch(name).unwrap().faces() {
            let c = s.m.mesh.owner()[f];
            flow += s.flux[f];
            head += s.flux[f] * (s.p.cells[c] / 0.5 + speed(&s, c).powi(2));
        }
        head / flow
    };
    head("in") - head("out")
}

/// In 0.14.0 the water lost 0.16 of its dynamic pressure on boxes with a relaxation of 0.6 and 0.17 with one of 0.9, and on prisms the run was lost.
#[test]
fn water_loses_nothing_in_a_bend() {
    for shape in [CellShape::Hex, CellShape::Prism] {
        let lost = [0.6, 0.9].map(|alpha_u| lost_in_a_bend(shape, alpha_u));
        println!("{shape:?}: {:.4} and {:.4} of the dynamic pressure lost with a relaxation of 0.6 and 0.9", lost[0], lost[1]);
        assert!((lost[0] - lost[1]).abs() < 0.004 && lost.iter().all(|l| (-0.003..0.008).contains(l)), "{shape:?}: {lost:.4?}");
    }
}

/// The radii of the rows of points round the cylinder, from 1 m to 2 m: layers from 0.5 mm on, each 1.2 times as thick as the one before it up to 0.05 m, from
/// the wall out and from the far side in.
fn rows() -> Vec<f64> {
    let (mut thick, mut h, mut all) = (vec![], 5e-4f64, 0.0);
    while all < 0.5 {
        thick.push(h);
        all += h;
        h = (1.2 * h).min(0.05);
    }
    let mut r = vec![1.0];
    thick.iter().chain(thick.iter().rev()).for_each(|h| r.push(r[r.len() - 1] + 0.5 * h / all));
    r
}

/// Cells round a cylinder between rows of points at the radii `r`, `n` of them round. They are 1 + `uneven` and 1 − `uneven` times as wide as the mean in
/// turn, and with `split` each wall face is two triangles.
fn rings(r: &[f64], n: usize, uneven: f64, split: bool) -> PolyMesh {
    let k = r.len();
    let id = |i: usize, j: usize, l: usize| i + k * (j % n + n * l);
    let angle = |j: usize| TAU * (j as f64 + 0.5 * uneven * [1.0, -1.0][j % 2]) / n as f64;
    let layers = if split { 2 } else { 1 };
    let points = (0..=layers).flat_map(|l| (0..n).map(move |j| (j, l))).flat_map(|(j, l)| r.iter().map(move |r| [r * angle(j).cos(), r * angle(j).sin(), 0.1 * l as f64]));
    let points: Vec<[f64; 3]> = points.collect();
    let mut cells = vec![];
    for (l, j, i) in (0..layers).flat_map(|l| (0..n).flat_map(move |j| (0..k - 1).map(move |i| (l, j, i)))) {
        let at = |(a, b, c): (usize, usize, usize)| id(i + a, j + b, l + c);
        if !split {
            cells.push(hex_faces(&[(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)].map(at)));
            continue;
        }
        let halves = if (j + l).is_multiple_of(2) { [[(0, 0), (1, 0), (1, 1)], [(0, 0), (1, 1), (0, 1)]] } else { [[(0, 0), (1, 0), (0, 1)], [(1, 0), (1, 1), (0, 1)]] };
        for t in halves {
            let (a, b) = (t.map(|(b, c)| at((0, b, c))), t.map(|(b, c)| at((1, b, c))));
            let side = |p: usize, q: usize| vec![a[p], a[q], b[q], b[p]];
            cells.push(vec![vec![a[0], a[2], a[1]], b.to_vec(), side(0, 1), side(1, 2), side(2, 0)]);
        }
    }
    let kind = if split { PatchKind::Symmetry } else { PatchKind::Empty };
    let sides = [PatchSpec::new("wall", PatchKind::Patch), PatchSpec::new("far", PatchKind::Patch), PatchSpec::new("low", kind), PatchSpec::new("high", kind)];
    let mesh = build(points, &cells, &sides, |face, _| match face {
        f if f.iter().all(|p| p.is_multiple_of(k)) => 0,
        f if f.iter().all(|p| p % k == k - 1) => 1,
        f if f.iter().all(|p| *p < k * n) => 2,
        _ => 3,
    });
    mesh.unwrap()
}

/// The conditions `on_wall` and `far` round the cells of [`rings`].
fn round_them(on_wall: FlowBc, far: FlowBc, split: bool) -> [(&'static str, FlowBc); 4] {
    let flat = || if split { FlowBc::Symmetry } else { FlowBc::Empty };
    [("wall", on_wall), ("far", far), ("low", flat()), ("high", flat())]
}

/// Water with a circulation round a cylinder of 1 m, 72 cells round, that draws in water through its wall: u_r = −22 ν/r and u_t = (1 − r^−20)/r is exact.
/// How far the speed round the cylinder is off in the layer at it and further out (m/s, root of the mean square).
fn off_round_a_cylinder(uneven: f64, split: bool) -> [f64; 2] {
    let nu = 1e-3;
    let round = |r: f64| (1.0 - r.powi(-20)) / r;
    let exact = move |x: [f64; 3]| {
        let r = x[0].hypot(x[1]);
        let (into, round) = (22.0 * nu / (r * r), round(r) / r);
        [-round * x[1] - into * x[0], round * x[0] - into * x[1], 0.0]
    };
    let sides = round_them(FlowBc::inlet(exact), FlowBc::inlet(exact), split);
    let mut s = steady(rings(&rows(), 72, uneven, split), &sides, nu, Convection::LinearUpwind, 0.7);
    s.set_velocity(exact);
    iterate(&mut s, 400);
    let (cc, vol) = (s.m.mesh.cell_centres(), s.m.mesh.cell_volumes());
    [0.0, 0.2].map(|from| {
        let (mut sum, mut all) = (0.0, 0.0);
        for (c, x) in cc.iter().enumerate() {
            let r = x[0].hypot(x[1]);
            if (from..from + if from > 0.0 { 9.0 } else { 0.2 }).contains(&(r - 1.0)) {
                sum += vol[c] * ((s.u[1].cells[c] * x[0] - s.u[0].cells[c] * x[1]) / r - round(r)).powi(2);
                all += vol[c];
            }
        }
        (sum / all).sqrt()
    })
}

fn round_a_cylinder(what: &str, uneven: f64, split: bool, limits: [f64; 2]) {
    let off = off_round_a_cylinder(uneven, split);
    println!("{what}: off by {:.5} m/s in the layer, {:.5} outside it", off[0], off[1]);
    assert!(off[0] < limits[0] && off[1] < limits[1], "{what}: off by {off:.5?}, may be {limits:?}");
}

/// In 0.14.0 the speed was off by 0.0070 and 0.0039 m/s on the even boxes, and wide and narrow ones in turn lost the run. (Most of what is left comes from the
/// thick rows between the wall and the far side.) With the usual weights in all that goes through the faces the latter are off by 0.7 m/s
/// (`simple/coefficient.rs`).
#[test]
fn thin_layers_of_boxes_carry_the_water_round_a_cylinder() {
    round_a_cylinder("even boxes", 0.0, false, [0.008, 0.005]);
    round_a_cylinder("wide and narrow boxes in turn", 0.8, false, [0.008, 0.007]);
}

/// In 0.14.0 the speed was off by 0.020 and 0.0023 m/s.
#[test]
fn thin_layers_of_prisms_carry_the_water_round_a_cylinder() {
    round_a_cylinder("prisms", 0.0, true, [0.006, 0.0025]);
}

/// Fluid that goes in circles between a cylinder of 1 m, which turns with 1 m/s at its surface, and a wall 4 m from its middle that stands still, at a Reynolds
/// number of 200: u = A r + B/r is exact. On 60 cells round, whose layers are 0.02 m at the cylinder and each `grow` times as thick as the one before it. How far
/// the torque on the cylinder and what the pressure rises by from the innermost cells to the outermost are off, over the exact ones.
///
/// (With more relaxation, and after a thousand iterations with this one too, a wave grows in such a flow out of rounding. It is the iterations that make it: in
/// time there is none.)
fn off_in_circles(grow: f64, split: bool) -> [f64; 2] {
    let (nu, a, b) = (0.01, -1.0 / 15.0, 16.0 / 15.0);
    let layers = ((3.0 / 0.02 * (grow - 1.0) + 1.0).ln() / grow.ln()).round() as i32;
    let r: Vec<f64> = (0..=layers).map(|k| 1.0 + 3.0 * (grow.powi(k) - 1.0) / (grow.powi(layers) - 1.0)).collect();
    let still = || FlowBc::Wall([0.0; 3]);
    let mut s = steady(rings(&r, 60, 0.0, split), &round_them(still(), still(), split), nu, Convection::LinearUpwind, 0.3);
    // the cylinder turns by one radian a second
    let faces = s.m.mesh.patches().iter().find(|p| p.name == "wall").unwrap().faces();
    let mut spin = vec![[0.0; 3]; s.m.mesh.n_faces() - s.m.n_internal()];
    for f in faces {
        let (x, k) = (s.m.mesh.face_centres()[f], f - s.m.n_internal());
        (s.u[0].boundary[k], s.u[1].boundary[k]) = (-x[1], x[0]);
        spin[k] = [0.0, 0.0, 1.0];
    }
    s.wall_spin = Some(spin);
    s.set_velocity(move |x| {
        let round = a + b / (x[0] * x[0] + x[1] * x[1]);
        [-round * x[1], round * x[0], 0.0]
    });
    iterate(&mut s, 300);
    let torque: f64 = s.face_forces(&["wall"]).iter().map(|(x, f)| x[1] * f[0] - x[0] * f[1]).sum();
    let deep = if split { 0.2 } else { 0.1 };
    // (in the mean over the cells of a ring)
    let ring = |out: bool| {
        let r = |c: usize| s.m.mesh.cell_centres()[c][0].hypot(s.m.mesh.cell_centres()[c][1]);
        let at = (0..s.m.n_cells()).fold(if out { 0.0 } else { 9.0 }, |at: f64, c| if out { at.max(r(c)) } else { at.min(r(c)) });
        let cells: Vec<usize> = (0..s.m.n_cells()).filter(|&c| (r(c) - at).abs() < 1e-3).collect();
        let exact = 0.5 * a * a * at * at + 2.0 * a * b * at.ln() - 0.5 * b * b / (at * at);
        (cells.iter().map(|&c| s.p.cells[c]).sum::<f64>() / cells.len() as f64, exact)
    };
    let ((inner, p), (outer, q)) = (ring(false), ring(true));
    [torque / (4.0 * PI * nu * b * deep) - 1.0, (outer - inner) / (q - p) - 1.0]
}

/// In 0.14.0 the torque was off by 0.7 %, 3.8 % and 1.7 %, and the rise of the pressure by 2.1 %, 3.4 % and 2.3 %. With the slopes of the pressure's push taken to
/// the faces as they are, with the change of its coefficient from cell to cell in them (`simple/coefficient.rs`), the layers that grow the most had 1.6 % too
/// much torque, and the pressure rose 3.2 % too little through them.
#[test]
fn a_cylinder_that_turns_has_its_torque_through_layers_that_grow() {
    for (what, grow, split, limits) in [("boxes", 1.25, false, [0.006, 0.005]), ("boxes", 1.8, false, [0.01, 0.005]), ("prisms", 1.25, true, [0.015, 0.01])] {
        let off = off_in_circles(grow, split);
        println!(
            "{what}, each layer {grow} times as thick as the one before it: the torque is off by {:.2} %, the rise of the pressure by {:.2} %",
            100.0 * off[0],
            100.0 * off[1]
        );
        assert!(off[0].abs() < limits[0] && off[1].abs() < limits[1], "{what}, layers growing by {grow}: off by {off:.4?}, may be {limits:?}");
    }
}

/// Lines from 0 on, `n` of them `d` apart and those after that each `grow` times as far apart, up to `most`, until `end`, where the last one is.
fn spread(d: f64, n: usize, grow: f64, most: f64, end: f64) -> Vec<f64> {
    let (mut x, mut d) = (vec![0.0], d);
    while x[x.len() - 1] < end {
        d = if x.len() > n { (d * grow).min(most) } else { d };
        x.push(x[x.len() - 1] + d);
    }
    let l = x.len() - 1;
    if x[l] - end > 0.5 * d {
        x.pop();
    }
    let l = x.len() - 1;
    x[l] = end;
    x
}

/// A stream 6 m high at a Reynolds number of a million that goes up a ramp of `angle` degrees, 1 m high, or `down` one, with `many` thin layers on the floor, the
/// first of them `first` high, and eight cells in the height of the ramp: the ramp's drag by pressure over ρ U²/2 after `n` iterations.
fn drag_of_a_ramp(angle: f64, down: bool, (first, many): (f64, usize), n: usize) -> f64 {
    let (d, top, long) = (0.125, 6.0, 1.0 / angle.to_radians().tan());
    let floor = |x: f64| (x / long).clamp(0.0, 1.0);
    // from where the stream comes up, or to where it goes down; the roof is on the other side
    let (low, high, grow) = if down { (12.0, 6.0 - long, 1.05) } else { (6.0, 13.0, 1.2) };
    let mut xs: Vec<f64> = spread(d, 12, grow, 8.0 * d, low).iter().rev().map(|x| -x).collect();
    xs.extend((1..8).map(|i| long * d * i as f64));
    xs.extend(spread(d, 24, grow, 8.0 * d, high).iter().map(|x| long + x));
    // the layers, and the cells over them, as shares of the way from the last layer to the top
    let mut layers = vec![0.0];
    (0..many).for_each(|j| layers.push(layers[j] + first * 1.3f64.powi(j as i32)));
    let last = layers[many];
    let mut up = vec![last];
    let mut h = last - layers[many - 1];
    while up[up.len() - 1] < top {
        h = if up[up.len() - 1] < 2.0 { (1.5 * h).min(d) } else { (1.2 * h).min(6.0 * d) };
        up.push(up[up.len() - 1] + h);
    }
    let l = up.len() - 1;
    up[l] = top;
    // the way out from the floor, square to it, and halfway between at a bend
    let out = |i: usize| {
        let square = |a: usize| {
            let (x, y) = (xs[a + 1] - xs[a], floor(xs[a + 1]) - floor(xs[a]));
            [-y / x.hypot(y), x / x.hypot(y)]
        };
        let (a, b) = (square(i.max(1) - 1), square(i.min(xs.len() - 2)));
        [0, 1].map(|k| (a[k] + b[k]) / (1.0 + a[0] * b[0] + a[1] * b[1]))
    };
    let (nx, ny) = (xs.len() - 1, many + up.len() - 1);
    let names = [(0, "left", PatchKind::Patch), (1, "right", PatchKind::Patch), (2, "floor", PatchKind::Wall), (3, "top", PatchKind::Symmetry)];
    let mut mesh = names.iter().fold(BlockMesh::new_2d(nx, ny, [0.0; 2], [1.0; 2], 0.1), |b, (k, name, kind)| b.side(*k, name, *kind)).build().unwrap();
    let points = mesh.points().iter().map(|p| {
        let (i, j) = ((p[0] * nx as f64).round() as usize, (p[1] * ny as f64).round() as usize);
        let from = |h: f64| [xs[i] + out(i)[0] * h, floor(xs[i]) + out(i)[1] * h];
        let [x, y] = if j <= many {
            from(layers[j])
        } else {
            let (low, share) = (from(last), (up[j - many] - last) / (top - last));
            [low[0] + share * (xs[i] - low[0]), low[1] + share * (top - low[1])]
        };
        [x, y, p[2]]
    });
    let points = points.collect();
    mesh.set_points(points);
    let way = if down { -1.0 } else { 1.0 };
    let (front, back) = if down { ("right", "left") } else { ("left", "right") };
    let sides = [(front, FlowBc::inlet(move |_| [way, 0.0, 0.0])), (back, FlowBc::Outlet(0.0)), ("floor", FlowBc::Wall([0.0; 3])), ("top", FlowBc::Symmetry)];
    let mut s = steady(mesh, &sides, 1e-6, Convection::LimitedLinear, 0.6);
    s.potential_start();
    s.enable_turbulence(Model::KOmegaSst, WallTreatment::AllYPlus, Inflow::from_intensity(1.0, 0.01, 1.0, 1e-6), &[]).unwrap();
    iterate(&mut s, n);
    s.patch_face_force_split(&["floor"]).iter().flat_map(|(_, faces)| faces).map(|(_, _, pressure)| way * pressure[0]).sum::<f64>() / 0.05
}

/// Eight layers of 2.5 mm and more.
const LAYERS: (f64, usize) = (0.0025, 8);

/// With cells so fine that they resolve the friction layer where it leaves the ramp the drag is 0.74 to 0.75, on two meshes of which one is twice as fine.
/// On these coarse ones 0.14.0 gave 0.47: the stream was held on to the roof.
#[test]
fn a_stream_leaves_a_ramp_at_its_upper_edge() {
    let drag = drag_of_a_ramp(45.0, false, LAYERS, 600);
    println!("drag of the ramp by pressure: {drag:.4}");
    assert!((0.67..0.83).contains(&drag), "a drag of {drag:.4}");
}

/// Down a ramp of 35°, as steep as the back of a car that its stream no longer follows, the drag is 0.323 with such cells. In 0.14.0 it was 0.245 on these: the pressure
/// behind the edge was too high.
#[test]
fn a_stream_leaves_a_slanted_back_at_its_edge() {
    let drag = drag_of_a_ramp(35.0, true, LAYERS, 400);
    println!("drag of the slanted back by pressure: {drag:.4}");
    assert!((drag - 0.323).abs() < 0.03, "a drag of {drag:.4}");
}

/// The pressure on the walls of a channel 6 m high whose floor goes down a square step of 1 m, or `up` one, at a Reynolds number of a million, over ρ U²/2 and after `n`
/// iterations, each value with the way along the wall from the edge: less than 0 on the step, more on the wall above it. The cells are those of an automated mesh
/// there: thin layers that meet at the edge in a mitre, the first of them `first` high, each `grows` times as high as the one below, and square cells of an eighth of a
/// metre over them.
fn along_a_square_step(up: bool, (first, many, grows): (f64, usize, f64), n: usize) -> Vec<(f64, f64)> {
    let (d, top) = (0.125, 6.0);
    let h: Vec<f64> = (0..=many).map(|j| first * (grows.powi(j as i32) - 1.0) / (grows - 1.0)).collect();
    let t = h[many];
    // the lines between the square cells: back along the wall above the step, on along the floor, up the step, and up to the top
    let (above, below) = if up { (14.0, 6.0) } else { (6.0, 14.0) };
    let line = |from: f64, way: f64, even: usize, long: f64| -> Vec<f64> { spread(d, even, 1.2, 8.0 * d, long).iter().map(|x| from + way * x).collect() };
    let (left, right) = (line(t, -1.0, 24, above), line(t, 1.0, if up { 24 } else { 64 }, below));
    let (low, high) = (line(t, 1.0, 8, 1.0), line(1.0 + t, 1.0, 12, top - 1.0 - t));
    let mut quads: Vec<[[f64; 2]; 4]> = vec![];
    for (near, far) in h.iter().zip(&h[1..]) {
        let on_top = |i: usize, h: f64| [if i == 0 { h } else { left[i] }, 1.0 + h];
        let on_the_step = |i: usize, h: f64| {
            [
                h,
                if i == 0 {
                    h
                } else if i == 8 {
                    1.0 + h
                } else {
                    low[i]
                },
            ]
        };
        let on_the_floor = |i: usize, h: f64| [if i == 0 { h } else { right[i] }, h];
        let mut row = |walls: usize, at: &dyn Fn(usize, f64) -> [f64; 2]| (0..walls).for_each(|i| quads.push([at(i, *near), at(i + 1, *near), at(i + 1, *far), at(i, *far)]));
        row(left.len() - 1, &on_top);
        row(8, &on_the_step);
        row(right.len() - 1, &on_the_floor);
    }
    let xs: Vec<f64> = left.iter().rev().chain(&right[1..]).copied().collect();
    let ys: Vec<f64> = low.iter().chain(&high[1..]).copied().collect();
    for (x, y) in xs.windows(2).flat_map(|x| ys.windows(2).map(move |y| (x, y))).filter(|(x, y)| x[0] > t - 1e-9 || y[0] > 1.0 + t - 1e-9) {
        quads.push([[x[0], y[0]], [x[1], y[0]], [x[1], y[1]], [x[0], y[1]]]);
    }
    let (mut points, mut known) = (vec![], std::collections::HashMap::new());
    let mut point = |[x, y]: [f64; 2]| {
        *known.entry([x, y].map(|x| (x * 1e9).round() as i64)).or_insert_with(|| {
            points.extend([[x, y, 0.0], [x, y, 0.1]]);
            points.len() - 2
        })
    };
    let cells = quads.iter().map(|q| {
        let c = q.map(&mut point);
        let sides = (0..4).map(|i| vec![c[i], c[(i + 1) % 4], c[(i + 1) % 4] + 1, c[i] + 1]);
        sides.chain([c.to_vec(), c.map(|p| p + 1).to_vec()]).collect()
    });
    let cells: Vec<Vec<Vec<usize>>> = cells.collect();
    let patches = [("left", PatchKind::Patch), ("right", PatchKind::Patch), ("top", PatchKind::Symmetry), ("sides", PatchKind::Empty), ("floor", PatchKind::Wall)];
    let ends = [(0, t - above), (0, t + below), (1, top), (2, 0.0), (2, 0.1)];
    let mesh = build(points, &cells, &patches.map(|(name, kind)| PatchSpec::new(name, kind)), |_, face| {
        ends.iter().position(|(k, at)| face.iter().all(|p| (p[*k] - at).abs() < 1e-9)).map_or(4, |i| i.min(3))
    });
    let (way, front, back) = if up { (-1.0, "right", "left") } else { (1.0, "left", "right") };
    let sides = [(front, FlowBc::inlet(move |_| [way, 0.0, 0.0])), (back, FlowBc::Outlet(0.0)), ("floor", FlowBc::Wall([0.0; 3])), ("top", FlowBc::Symmetry)];
    let mut s = steady(mesh.unwrap(), &sides, 1e-6, Convection::LimitedLinear, 0.6);
    s.potential_start();
    s.enable_turbulence(Model::KOmegaSst, WallTreatment::AllYPlus, Inflow::from_intensity(1.0, 0.01, 1.0, 1e-6), &[]).unwrap();
    iterate(&mut s, n);
    let floor = s.m.mesh.patch("floor").unwrap().faces().map(|f| (s.m.mesh.face_centres()[f], s.p.boundary[f - s.m.n_internal()] / 0.5));
    floor.filter(|(at, _)| at[1] > 1e-9).map(|(at, p)| (if at[1] > 1.0 - 1e-9 { -at[0] } else { at[1] - 1.0 }, p)).collect()
}

/// What the values of [`along_a_square_step`] between two places come to in the mean. (All cells are as long, but those next to the edge.)
fn mean(walls: &[(f64, f64)], from: f64, to: f64) -> f64 {
    let there: Vec<f64> = walls.iter().filter(|(at, _)| (from..to).contains(at)).map(|(_, p)| *p).collect();
    there.iter().sum::<f64>() / there.len() as f64
}

/// Eight layers of 2.5 mm and more, and fourteen of 0.3 mm and more: cells at the edge that are 50 and 400 times as long as thick.
const AT_THE_EDGE: [(f64, usize, f64); 2] = [(0.0025, 8, 1.3), (0.0003, 14, 1.35)];

/// Down a square step the stream leaves the wall for good at the edge, and the air before the edge has nearly the pressure of the still air under it: −0.28 to −0.33, on cells
/// half as large too. 0.14.0 drew the stream round the edge: on the cells next to it −0.71 on the wall above and −0.62 on the step.
#[test]
fn a_stream_leaves_a_step_down_at_its_edge() {
    for layers in AT_THE_EDGE {
        let walls = along_a_square_step(false, layers, 400);
        println!("{} layers: on the step {:.3}, before its edge {:.3}", layers.1, mean(&walls, -1.0, 0.0), mean(&walls, 0.0, 0.5));
        let off = walls.iter().filter(|(at, p)| at.abs() < 0.5 && !(-0.37..-0.25).contains(p));
        assert_eq!(off.collect::<Vec<_>>(), Vec::<&(f64, f64)>::new(), "with {} layers", layers.1);
    }
}

/// Up a square step it leaves the wall at the edge too, and the roof behind it lies in still air, whose pressure changes little along it. With cells that resolve the friction
/// layer at the edge the mean on the step is 1.25. 0.14.0 drew the stream round the edge here too: −2.43 on the first cell of the roof and −1.21 on the next.
#[test]
fn a_stream_leaves_a_roof_at_its_front_edge() {
    for layers in AT_THE_EDGE {
        let walls = along_a_square_step(true, layers, 400);
        let (step, roof, behind) = (mean(&walls, -1.0, 0.0), mean(&walls, 0.0, 0.25), mean(&walls, 0.25, 1.0));
        println!("{} layers: on the step {step:.3}, on the roof {roof:.3} at the edge, {behind:.3} behind it", layers.1);
        assert!((step - 1.25).abs() < 0.15, "with {} layers {step:.3} on the step", layers.1);
        let off = walls.iter().filter(|(at, p)| (0.0..1.0).contains(at) && !(-1.55..-0.9).contains(p));
        assert_eq!(off.collect::<Vec<_>>(), Vec::<&(f64, f64)>::new(), "on the roof with {} layers", layers.1);
    }
}
