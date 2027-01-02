// SPDX-License-Identifier: AGPL-3.0-or-later
//! Flow that walls turn, with an exact answer: water that goes round a shaft, water that comes straight at a wall, and oil that creeps
//! to one. And a turbulent stream past a plate, which it leaves at the edges.
//!
//! What turns it is the pressure on the walls. Nobody gives that, and until December 2026 the cells on a wall got only half of the
//! push that turns the flow. In 0.14.0 the water beside the shaft lost 17 to 27 % of its speed in less than half a turn.
//!
//! The water that comes at the wall leaves again through a side with a given velocity. Until December 2026 it left with that
//! velocity whatever its own was, so that nothing said what the one in the last cells was: 0.14.0 is off by 0.02 to 0.2 m/s on
//! these hexahedra and polyhedra, by 0.3 to 0.6 m/s on the prisms and by 1.3 to 22 m/s on the tetrahedra.
//!
//! The oil is as thick as it can be: only friction and pressure are left. The pressure on the wall was off by 10 to 12 % of all it goes
//! up and down on prisms and tetrahedra in 0.14.0, and finer cells did not make that better.
//!
//! The plate stands across the stream and is a quarter as thick as it is high. Held to the wall behind the edge as water is that goes along
//! one, the stream was drawn round it, and the wake was too narrow: 5.6 % too little drag with eight cells in the plate's height.
//!
//! And water goes round in a square box whose walls it sticks to. The layer at them is far thinner than a cell. With a scheme that takes the
//! velocity to the faces with the slope of the cell, the cells along the walls sent on one and a half times the speed that they had, and lost it: they
//! were off by a fifth of the speed after half a second, in 0.14.0 too.
//!
//! What a wall pushes back with hangs on what flows through the cell, and that on the push. A time step that finds one after the other takes twice
//! as many rounds or more as one that finds them together.

use fluidcraft_fv::field::Bc;
use fluidcraft_fv::ops::{Convection, TimeScheme};
use fluidcraft_fv::simple::{FlowBc, Settings, Simple};
use fluidcraft_fv::turbulence::{Inflow, Model, WallTreatment};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::{hex_faces, BlockMesh, CellShape};
use fluidcraft_mesh::build::{build, PatchSpec};
use fluidcraft_mesh::geom::{dot, norm};
use fluidcraft_mesh::periodic::{couple, PeriodicKind, PeriodicSpec};
use fluidcraft_mesh::PatchKind;
use std::collections::BTreeMap;
use std::f64::consts::FRAC_PI_2;

/// From the shaft to the wall outside it, round a quarter of the ring, and along it.
const CELLS: [usize; 3] = [8, 9, 2];

/// A free vortex round the z axis, 1 m/s at 1 m from it.
fn vortex(x: [f64; 3]) -> [f64; 3] {
    let r2 = x[0] * x[0] + x[1] * x[1];
    [-x[1] / r2, x[0] / r2, 0.0]
}

/// The vortex between a shaft of 1 m and a wall at 2 m that turn with it: a quarter of the ring, whose two ends are joined.
fn ring(shape: CellShape, nu: f64) -> Simple {
    let [nr, nq, nz] = CELLS;
    let mut mesh = BlockMesh::new([nq, nr, nz], [0.0, 1.0, 0.0], [FRAC_PI_2, 2.0, 0.25])
        .side(4, "bottom", PatchKind::Symmetry)
        .side(5, "top", PatchKind::Symmetry)
        .shape(shape)
        .build()
        .unwrap();
    let points = mesh.points().iter().map(|x| [x[1] * x[0].sin(), x[1] * x[0].cos(), x[2]]).collect();
    mesh.set_points(points);
    let ends = PeriodicSpec {
        name: "round".into(),
        side_a: vec!["xmin".into()],
        side_b: vec!["xmax".into()],
        kind: PeriodicKind::Rotation { axis: [0.0, 0.0, 1.0], origin: [0.0; 3], angle: None },
    };
    let m = FvMesh::new(couple(&mesh, &[ends]).unwrap().mesh);
    let still = || FlowBc::Wall([0.0; 3]);
    let poor = m.faces_per_cell() < 5.0;
    let settings = Settings { nu, alpha_u: 0.7, alpha_p: if poor { 0.7 } else { 1.0 }, ..Default::default() };
    let mut s = Simple::new(m, &[("ymin", still()), ("ymax", still())], settings).unwrap();
    // the two walls go with the water, along their flat faces
    let ni = s.m.n_internal();
    for f in ni..s.m.mesh.n_faces() {
        if s.p.bcs[s.m.face_patch[f - ni]] == Bc::Empty || !s.m.mesh.patches()[s.m.face_patch[f - ni]].name.starts_with('y') {
            continue;
        }
        let (v, a) = (vortex(s.m.mesh.face_centres()[f]), s.m.mesh.face_areas()[f]);
        let through = dot(v, a) / dot(a, a);
        (0..3).for_each(|k| s.u[k].boundary[f - ni] = v[k] - through * a[k]);
    }
    s.set_velocity(vortex);
    s
}

/// The speed of the water beside the shaft and in the ring of cells outside it, over the exact one, the fastest it goes in and out, and the
/// pressure between the two walls over the exact one.
fn told(s: &Simple) -> [f64; 4] {
    let (cc, vol) = (s.m.mesh.cell_centres(), s.m.mesh.cell_volumes());
    let mut rings = [[0.0; 2]; 2];
    let mut out: f64 = 0.0;
    for c in 0..s.m.n_cells() {
        let (x, u) = (cc[c], [0, 1, 2].map(|i| s.u[i].cells[c]));
        let r = x[0].hypot(x[1]);
        out = out.max(((x[0] * u[0] + x[1] * u[1]) / r).abs());
        let k = ((r - 1.0) * CELLS[0] as f64) as usize;
        if k < 2 {
            rings[k][0] += vol[c];
            rings[k][1] += vol[c] * (x[0] * u[1] - x[1] * u[0]);
        }
    }
    let ni = s.m.n_internal();
    let mean = |name: &str| {
        let faces = s.m.mesh.patches().iter().find(|p| p.name == name).unwrap().faces();
        let (a, p) = faces.map(|f| (norm(s.m.mesh.face_areas()[f]), s.p.boundary[f - ni], s.m.mesh.face_centres()[f])).fold((0.0, 0.0), |(a, p), (s, b, x)| {
            // (over the exact pressure where the flat face is, −v²/2)
            let v = vortex(x);
            (a + s, p + s * (b + 0.5 * dot(v, v)))
        });
        p / a
    };
    [rings[0][1] / rings[0][0], rings[1][1] / rings[1][0], out, 1.0 + (mean("ymax") - mean("ymin")) / 0.375]
}

/// How far what is [`told`] may be off: after 50 steps of 0.05 s, which is less than half a turn at the shaft, and in a steady run.
/// (On a mesh twice as fine, with steps half as long, the water beside the shaft is off by 0.01 % on hexahedra, 1.9 % on prisms, 1.0 %
/// on tetrahedra and 0.3 % on polyhedra, and by 0.03 to 0.7 % in a steady run.)
const LIMITS: [(CellShape, [f64; 4], [f64; 4]); 4] = [
    (CellShape::Hex, [0.002, 0.005, 0.005, 0.025], [0.006, 0.008, 0.005, 0.01]),
    (CellShape::Prism, [0.06, 0.02, 0.04, 0.05], [0.02, 0.02, 0.04, 0.04]),
    (CellShape::Tet, [0.04, 0.02, 0.06, 0.04], [0.01, 0.01, 0.06, 0.01]),
    (CellShape::Poly, [0.02, 0.025, 0.02, 0.05], [0.025, 0.04, 0.02, 0.03]),
];

#[test]
fn a_vortex_round_a_shaft_keeps_its_speed() {
    let within = |what: &str, s: &Simple, limits: [f64; 4]| {
        let told = told(s);
        println!("{what}: beside the shaft {:.4}, next to that {:.4}, in or out {:.4} m/s, pressure between the walls {:.4}", told[0], told[1], told[2], told[3]);
        let off = [told[0] - 1.0, told[1] - 1.0, told[2], told[3] - 1.0];
        assert!((0..4).all(|i| off[i].abs() < limits[i]), "{what}: off by {off:.4?}, may be {limits:?}");
    };
    for (shape, in_time, steady) in LIMITS {
        let mut s = ring(shape, 1e-6);
        s.start_transient(0.05, TimeScheme::Bdf2);
        for _ in 0..50 {
            s.step(4, 0.0);
        }
        within(&format!("{shape:?} in time"), &s, in_time);
        let mut s = ring(shape, 0.02);
        for _ in 0..300 {
            s.iterate();
        }
        within(&format!("{shape:?} steady"), &s, steady);
    }
}

/// Water that comes down on a flat wall and goes out along it, u = (x, −y) and p = −(x² + y²)/2, on `n` cells each way: how far
/// the speed in the cells and the pressure on the wall are from that, the root of the mean square and the farthest off.
fn off_at_the_wall(shape: CellShape, n: usize) -> [f64; 2] {
    let mut b = BlockMesh::new([n, n, 2], [0.0; 3], [1.0, 1.0, 0.25]).distort(0.2).shape(shape);
    for (side, name) in [(0, "middle"), (2, "wall"), (4, "bottom"), (5, "top")] {
        b = b.side(side, name, PatchKind::Symmetry);
    }
    let m = FvMesh::new(b.build().unwrap());
    let poor = m.faces_per_cell() < 5.0;
    let settings = Settings { nu: 1e-3, alpha_u: 0.7, alpha_p: if poor { 0.7 } else { 1.0 }, ..Default::default() };
    let u = |x: [f64; 3]| [x[0], -x[1], 0.0];
    let p = |x: [f64; 3]| -0.5 * (x[0] * x[0] + x[1] * x[1]);
    let mut s = Simple::new(m, &[("xmax", FlowBc::inlet(u)), ("ymax", FlowBc::inlet(u))], settings).unwrap();
    s.set_velocity(u);
    for _ in 0..300 {
        s.iterate();
    }
    let (cc, vol, ni) = (s.m.mesh.cell_centres(), s.m.mesh.cell_volumes(), s.m.n_internal());
    let mean = |v: &dyn Fn(usize) -> f64| (0..cc.len()).map(|c| vol[c] * v(c)).sum::<f64>() / vol.iter().sum::<f64>();
    let speed = mean(&|c| (0..3).map(|i| (s.u[i].cells[c] - u(cc[c])[i]).powi(2)).sum::<f64>()).sqrt();
    let level = mean(&|c| s.p.cells[c] - p(cc[c]));
    let wall = s.m.mesh.patches().iter().find(|q| q.name == "wall").unwrap().faces();
    let pressure = wall.map(|f| (s.p.boundary[f - ni] - level - p(s.m.mesh.face_centres()[f])).abs()).fold(0.0, f64::max);
    [speed, pressure]
}

#[test]
fn water_that_comes_straight_at_a_wall_goes_out_along_it() {
    // (the greatest speed is 1.4 m/s, and the pressure on the wall goes from 0 to -0.5 m²/s²)
    for (shape, coarse, fine) in [
        (CellShape::Hex, [0.018, 0.03], [0.007, 0.015]),
        (CellShape::Prism, [0.032, 0.06], [0.011, 0.035]),
        (CellShape::Tet, [0.029, 0.04], [0.012, 0.017]),
        (CellShape::Poly, [0.042, 0.09], [0.012, 0.045]),
    ] {
        for (n, limits) in [(8, coarse), (16, fine)] {
            let off = off_at_the_wall(shape, n);
            println!("{shape:?}, {n} cells each way: speed off by {:.4} m/s, pressure on the wall by up to {:.4} m²/s²", off[0], off[1]);
            assert!(off[0] < limits[0] && off[1] < limits[1], "{shape:?}, {n} cells each way: off by {off:.4?}, may be {limits:?}");
        }
    }
}

/// Oil that creeps to a wall it sticks to, u = (2xy, −y²) and p = −2νy, on `n` cells each way: how far the speed in the cells is from
/// that, the root of the mean square, and the pressure on the wall over the viscosity, on the average and as the root of the mean square.
fn off_in_creeping_flow(shape: CellShape, n: usize) -> [f64; 3] {
    let mut b = BlockMesh::new([n, n, 2], [0.0; 3], [1.0, 1.0, 0.25]).distort(0.2).shape(shape).side(2, "wall", PatchKind::Wall);
    for (side, name) in [(4, "bottom"), (5, "top")] {
        b = b.side(side, name, PatchKind::Symmetry);
    }
    let m = FvMesh::new(b.build().unwrap());
    let poor = m.faces_per_cell() < 5.0;
    let nu = 1e3;
    let settings = Settings { nu, alpha_u: 0.7, alpha_p: if poor { 0.7 } else { 1.0 }, ..Default::default() };
    let u = |x: [f64; 3]| [2.0 * x[0] * x[1], -x[1] * x[1], 0.0];
    let given = ["xmin", "xmax", "ymax"].map(|name| (name, FlowBc::inlet(u)));
    let mut s = Simple::new(m, &[&given[..], &[("wall", FlowBc::Wall([0.0; 3]))]].concat(), settings).unwrap();
    s.set_velocity(u);
    for _ in 0..400 {
        s.iterate();
    }
    let (cc, vol, ni) = (s.m.mesh.cell_centres(), s.m.mesh.cell_volumes(), s.m.n_internal());
    let mean = |v: &dyn Fn(usize) -> f64| (0..cc.len()).map(|c| vol[c] * v(c)).sum::<f64>() / vol.iter().sum::<f64>();
    let speed = mean(&|c| (0..3).map(|i| (s.u[i].cells[c] - u(cc[c])[i]).powi(2)).sum::<f64>()).sqrt();
    let level = mean(&|c| s.p.cells[c] / nu + 2.0 * cc[c][1]);
    let off: Vec<f64> = s.m.mesh.patches().iter().find(|q| q.name == "wall").unwrap().faces().map(|f| s.p.boundary[f - ni] / nu - level).collect();
    let mean = |v: &dyn Fn(f64) -> f64| off.iter().map(|q| v(*q)).sum::<f64>() / off.len() as f64;
    [speed, mean(&|q| q), mean(&|q| q * q).sqrt()]
}

#[test]
fn oil_that_creeps_to_a_wall_presses_on_it_as_it_should() {
    // (the greatest speed is 2 m/s, and the pressure over the viscosity goes from 0 on the wall to -2 at the other end)
    for (shape, coarse, fine) in [
        (CellShape::Hex, [0.0045, 0.2, 0.22], [0.0015, 0.08, 0.13]),
        (CellShape::Prism, [0.0028, 0.035, 0.065], [0.0008, 0.02, 0.035]),
        (CellShape::Tet, [0.0015, 0.032, 0.065], [0.0004, 0.021, 0.03]),
        (CellShape::Poly, [0.0043, 0.19, 0.2], [0.0015, 0.08, 0.09]),
    ] {
        for (n, limits) in [(8, coarse), (16, fine)] {
            let off = off_in_creeping_flow(shape, n);
            println!("{shape:?}, {n} cells each way: speed off by {:.5} m/s, pressure on the wall by {:+.4} and {:.4} times the viscosity", off[0], off[1], off[2]);
            assert!((0..3).all(|i| off[i].abs() < limits[i]), "{shape:?}, {n} cells each way: off by {off:.5?}, may be {limits:?}");
        }
    }
}

/// The lines between columns or rows of cells, `k` of the same size between each two of `ends`.
fn lines(ends: &[f64], k: usize) -> Vec<f64> {
    let cut = ends.windows(2).flat_map(|w| (0..k).map(|i| w[0] + (w[1] - w[0]) * i as f64 / k as f64));
    cut.chain(ends.last().copied()).collect()
}

/// A plate 1 m high and 0.25 m thick on the plane of symmetry of a stream 12 m wide at Re 100 000, with `4 k` cells in its height, after `n` iterations.
fn plate(k: usize, n: usize) -> Simple {
    let along = [
        -6.0, -4.5, -3.25, -2.25, -1.5, -1.0, -0.75, -0.5, -0.25, 0.0, 0.25, 0.5, 0.75, 1.0, 1.25, 1.5, 1.75, 2.0, 2.25, 2.5, 2.75, 3.0, 3.5, 4.0, 4.5, 5.0, 6.0, 7.0, 8.5, 10.0,
        12.0, 14.0,
    ];
    let up = [0.0, 0.25, 0.5, 0.75, 1.0, 1.25, 1.5, 1.75, 2.0, 2.5, 3.0, 3.75, 4.75, 6.0];
    let (xs, ys) = (lines(&along, k), lines(&up, k));
    let mut number = BTreeMap::new();
    let mut points = vec![];
    let mut cells = vec![];
    for (j, y) in ys.windows(2).enumerate() {
        for (i, x) in xs.windows(2).enumerate() {
            if x[0] >= 0.0 && x[1] <= 0.25 && y[1] <= 1.0 {
                continue;
            }
            let mut at = |i: usize, j: usize, l: usize| {
                *number.entry((i, j, l)).or_insert_with(|| {
                    points.push([xs[i], ys[j], 0.1 * l as f64]);
                    points.len() - 1
                })
            };
            let corners = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)];
            cells.push(hex_faces(&corners.map(|(a, b, l)| at(i + a, j + b, l))));
        }
    }
    let sides = [
        PatchSpec::new("plate", PatchKind::Wall),
        PatchSpec::new("in", PatchKind::Patch),
        PatchSpec::new("out", PatchKind::Patch),
        PatchSpec::new("middle", PatchKind::Symmetry),
        PatchSpec::new("flat", PatchKind::Empty),
    ];
    let mesh = build(points, &cells, &sides, |_, p| {
        let all = |i: usize, at: f64| p.iter().all(|x| x[i] == at);
        [all(0, -6.0), all(0, 14.0), all(1, 0.0) || all(1, 6.0), all(2, 0.0) || all(2, 0.1)].iter().position(|on| *on).map_or(0, |k| k + 1)
    });
    let ahead = [1.0, 0.0, 0.0];
    let sides = [("in", FlowBc::inlet(move |_| ahead)), ("out", FlowBc::Outlet(0.0)), ("plate", FlowBc::Wall([0.0; 3])), ("middle", FlowBc::Symmetry)];
    let settings = Settings { nu: 1e-5, alpha_u: 0.7, convection: Convection::LimitedLinear, ..Default::default() };
    let mut s = Simple::new(FvMesh::new(mesh.unwrap()), &sides, settings).unwrap();
    s.set_velocity(|_| ahead);
    s.enable_turbulence(Model::KOmegaSst, WallTreatment::AllYPlus, Inflow::from_intensity(1.0, 0.01, 1.0, 1e-5), &[]).unwrap();
    for _ in 0..n {
        s.iterate();
    }
    s
}

/// The drag of the plate over ρ U²/2 times its height.
fn drag(s: &Simple) -> f64 {
    s.face_forces(&["plate"]).iter().map(|(_, force)| force[0]).sum::<f64>() / (0.5 * 0.1)
}

/// The stream leaves the plate at its front edge. With 32 cells in the plate's height the drag is 2.456 after 6000 iterations (0.14.0: 2.451), with 16 it is
/// 2.444 (2.436), with eight 2.347 (2.398) and with four 2.486 (2.452). On eight it was 2.440 as long as each component of the velocity had a limiter of its own, which
/// took less of it from upwind where the stream turns round the edge (`ops::velocity_shares`): hence 5 % there. What this is here for, a cell that is kept
/// beside the plate at the edge, took 5.6 % more off it.
#[test]
fn a_stream_leaves_a_plate_at_its_edge() {
    for (k, off) in [(1, 0.025), (2, 0.05)] {
        let drag = drag(&plate(k, 800));
        println!("{} cells: {drag:.4}", 4 * k);
        assert!((drag / 2.456 - 1.0).abs() < off, "{} cells in the plate's height: a drag of {drag:.4}", 4 * k);
    }
}

/// With steps far shorter than the flow takes through a cell the drag goes on evenly. The cells behind the edge go with the stream that comes over it, but
/// the fluid in them has its inertia. In the first form of that rule they got a new velocity at once, and the drag jumped by half of itself and more from
/// one step to the next.
#[test]
fn the_drag_of_a_plate_goes_on_evenly_with_short_steps() {
    let mut s = plate(2, 400);
    s.start_transient(0.001, TimeScheme::Bdf2);
    let mut drags = vec![];
    for _ in 0..60 {
        s.step(10, 1e-6);
        drags.push(drag(&s));
    }
    // (the first steps are those of a flow that was not quite at rest in the steady run, and has to come to be what it is in time)
    let jump = drags[20..].windows(2).map(|d| (d[1] - d[0]).abs()).fold(0.0, f64::max);
    println!("drag {:.4} after 20 steps, {:.4} at the end, by up to {jump:.1e} from one to the next", drags[20], drags[59]);
    assert!(jump < 0.01, "the drag of the plate jumps by {jump:.3} from one step to the next: {drags:.3?}");
}

/// Water that goes round in a box 1 m wide, each speed along its wall as large as the one into it: how far it is off (m/s, root mean square) in the cells
/// along the walls and in the others after half a second.
fn off_round_in_a_box(shape: CellShape, sides: PatchKind) -> [f64; 2] {
    let (n, pi) = (24, std::f64::consts::PI);
    let names = ["left", "right", "bottom", "top"];
    let mesh = names.iter().enumerate().fold(BlockMesh::new_2d(n, n, [0.0; 2], [1.0; 2], 0.1).shape(shape), |m, (k, name)| m.side(k, name, sides));
    let bc = || if sides == PatchKind::Wall { FlowBc::Wall([0.0; 3]) } else { FlowBc::Symmetry };
    let settings = Settings { nu: 1e-9, alpha_u: 0.7, convection: Convection::LinearUpwind, ..Default::default() };
    let mut s = Simple::new(FvMesh::new(mesh.build().unwrap()), &names.map(|name| (name, bc())), settings).unwrap();
    let round = |x: [f64; 3]| [(pi * x[0]).sin() * (pi * x[1]).cos(), -(pi * x[0]).cos() * (pi * x[1]).sin(), 0.0];
    s.set_velocity(round);
    s.start_transient(0.2 / n as f64, TimeScheme::Bdf2);
    for _ in 0..60 {
        s.step(4, 0.0);
    }
    let cells = s.m.mesh.cell_centres();
    [true, false].map(|beside| {
        let off = |c: usize| (0..2).map(|i| (s.u[i].cells[c] - round(cells[c])[i]).powi(2)).sum::<f64>();
        let is_beside = |x: [f64; 3]| (0..2).any(|i| x[i].min(1.0 - x[i]) < 1.0 / n as f64);
        let off: Vec<f64> = (0..cells.len()).filter(|c| is_beside(cells[*c]) == beside).map(off).collect();
        (off.iter().sum::<f64>() / off.len() as f64).sqrt()
    })
}

/// It goes round as well beside walls that it sticks to as beside walls that it slides along. On the boxes 0.14.0 is off by 0.219 m/s in the cells along the
/// sticky walls and by 0.061 in the others. (Beside sticky walls the boxes may be a little further off, 0.0026 m/s: the speed is at its largest in the cells
/// there, 1.7 % over that in the next, and leaves them as large as it is in them. See `grad/walls.rs`.)
#[test]
fn water_goes_round_in_a_box_with_sticky_walls() {
    let (straight, sticky, prisms) = ([0.001, 0.001], [0.004, 0.001], [0.05, 0.013]);
    let boxes = [(PatchKind::Wall, CellShape::Hex, sticky), (PatchKind::Symmetry, CellShape::Hex, straight)];
    for (sides, shape, limits) in boxes.into_iter().chain([PatchKind::Wall, PatchKind::Symmetry].map(|sides| (sides, CellShape::Prism, prisms))) {
        let off = off_round_in_a_box(shape, sides);
        println!("{shape:?}, {sides:?}: off by {:.4} m/s beside the walls, {:.4} elsewhere", off[0], off[1]);
        assert!(off[0] < limits[0] && off[1] < limits[1], "{shape:?}, {sides:?}: off by {off:.4?} m/s beside the walls and elsewhere, may be {limits:?}");
    }
}

/// How many rounds twelve time steps take in a closed box with sticky walls whose lid starts to go.
fn rounds_under_a_lid(uneven: f64, grading: f64) -> usize {
    let wall = PatchKind::Wall;
    let b = BlockMesh::new_2d(24, 12, [0.0, 0.0], [2.0, 1.0], 0.1).grading([1.0, grading, 1.0]).distort(uneven);
    let mesh = b.side(0, "left", wall).side(1, "right", wall).side(2, "floor", wall).side(3, "lid", wall).build().unwrap();
    let still = |name| (name, FlowBc::Wall([0.0; 3]));
    let set = Settings { nu: 1e-2, alpha_u: 0.9, convection: Convection::LinearUpwind, ..Settings::default() };
    let mut s = Simple::new(FvMesh::new(mesh), &[still("left"), still("right"), still("floor"), ("lid", FlowBc::Wall([1.0, 0.0, 0.0]))], set).unwrap();
    s.set_velocity(|x| [0.3 * (x[1] - 0.5), -0.2 * (x[0] - 1.0), 0.0]);
    s.potential_start();
    s.start_transient(0.02, TimeScheme::Bdf2);
    (0..12).map(|_| s.step(40, 1e-5).outer_iterations).sum()
}

#[test]
fn a_time_step_in_a_closed_box_takes_few_rounds() {
    // (72, 72 and 79; and 116, 120 and 160 with the push of the round before)
    for (uneven, grading) in [(0.0, 1.0), (0.2, 1.0), (0.0, 8.0)] {
        let rounds = rounds_under_a_lid(uneven, grading);
        assert!(rounds < 90, "cells uneven by {uneven}, graded {grading}: {rounds} rounds for twelve steps");
    }
}
