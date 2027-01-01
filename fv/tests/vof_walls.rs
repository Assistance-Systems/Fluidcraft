// SPDX-License-Identifier: AGPL-3.0-or-later
//! The cells beside walls in the free-surface solver (`fv/src/vof/inter/walls.rs`): a wall that turns the flow
//! presses on the cell beside it, and one that the flow meets head on does not.
//!
//! * A steady vortex round a shaft stays as it is, to the innermost ring of cells. That ring lost 30 % of its speed in a
//!   twentieth of a second, and moved off the shaft at 0.05 m/s. Where the cells lean over the shaft it still lost 9 % of its speed, or
//!   won 6 % where they lean the other way.
//! * Water in a closed box that is pushed sideways goes with the box, and nothing moves inside it.
//! * So it does on cells that lean and on polygons, and with a box that turns with its mesh. It fell back by up to 9 % of the box's speed.
//! * Water that goes round in a square box, and meets each wall head on in its middle, keeps its speed and its pressure
//!   (u = sin πx cos πy, v = −cos πx sin πy, a steady flow without friction).
//! * A jet of oil goes on beside cells 10 µm thin that end on the wall it comes out of. Friction alone says how fast those go, and the wall's
//!   push on them, which is meant for the cells that the flow turns, sent the oil about at 6 m/s.
//! * A stream that comes over the edge of a plate goes on as it came, and leaves the plate there. Held to the wall behind the edge it was
//!   drawn round it, and a plate across the stream had 3 to 4 % too little drag on coarse grids.

#[path = "common/head_on.rs"]
mod head_on;
#[path = "common/jet.rs"]
mod jet;
#[path = "common/plate.rs"]
mod plate;

use fluidcraft_fv::ops::Convection;
use fluidcraft_fv::turbulence::{Inflow, Model, WallTreatment};
use fluidcraft_fv::vof::inter::{Phases, Settings, TwoPhase};
use fluidcraft_fv::vof::FreeSurfaceBc;
use fluidcraft_fv::{FvMesh, PatchKind};
use fluidcraft_mesh::block::{hex_faces, BlockMesh, CellShape};
use fluidcraft_mesh::build::{build, PatchSpec};
use std::f64::consts::TAU;

/// Water with next to no friction, without gravity.
fn water() -> Settings {
    Settings { phases: Phases { rho_water: 1000.0, rho_air: 1.0, mu_water: 1e-6, mu_air: 1e-9 }, gravity: [0.0; 3], ..Settings::default() }
}

/// The vortex: speed at the radius `r`, m/s. It is fastest (0.65 m/s) at 22 mm.
fn vortex(r: f64) -> f64 {
    let (fastest, at) = (0.65, 0.022);
    2.0 * fastest * at * r / (at * at + r * r)
}

/// Each ring's speed over what it should be, from the shaft outwards, and how fast it moves outwards in m/s, after 0.05 s of the vortex
/// round a shaft. The sides of the cells `lean` by so many degrees off the shaft's normal, the way the vortex turns, and the cells are `finer`
/// times as fine.
fn round_a_shaft(lean: f64, finer: usize) -> (Vec<f64>, Vec<f64>) {
    let (shaft, out, rings, round) = (0.0085, 0.05, 16 * finer, 36 * finer);
    let id = |i: usize, j: usize, k: usize| i + (rings + 1) * (j % round + round * k);
    let mut points = vec![];
    for k in 0..2 {
        for j in 0..round {
            for i in 0..=rings {
                let r: f64 = shaft + (out - shaft) * i as f64 / rings as f64;
                // (a line that crosses every circle at the same angle)
                let t = TAU * j as f64 / round as f64 + lean.to_radians().tan() * (r / shaft).ln();
                points.push([r * t.cos(), r * t.sin(), 0.004 * k as f64]);
            }
        }
    }
    let mut cells = vec![];
    for j in 0..round {
        for i in 0..rings {
            cells.push(hex_faces(&[id(i, j, 0), id(i + 1, j, 0), id(i + 1, j + 1, 0), id(i, j + 1, 0), id(i, j, 1), id(i + 1, j, 1), id(i + 1, j + 1, 1), id(i, j + 1, 1)]));
        }
    }
    let specs = ["shaft", "wall", "below", "above"].map(|name| PatchSpec::new(name, PatchKind::Wall));
    let mesh = build(points, &cells, &specs, |_, p| {
        let round_at = |r: f64| p.iter().all(|q| (q[0].hypot(q[1]) - r).abs() < 1e-9);
        match (round_at(shaft), round_at(out)) {
            (true, _) => 0,
            (_, true) => 1,
            _ if p[0][2] < 0.002 => 2,
            _ => 3,
        }
    })
    .unwrap();
    let bcs = [("shaft", FreeSurfaceBc::Wall([0.0; 3])), ("wall", FreeSurfaceBc::Wall([0.0; 3])), ("below", FreeSurfaceBc::Slip), ("above", FreeSurfaceBc::Slip)];
    let mut s = TwoPhase::new(FvMesh::new(mesh), &bcs, water()).unwrap();
    s.set_water(|_| true);
    let speed = |x: [f64; 3]| {
        let r = x[0].hypot(x[1]);
        [-vortex(r) * x[1] / r, vortex(r) * x[0] / r, 0.0]
    };
    s.set_velocity(speed);
    // the shaft and the wall turn with the water beside them
    let (ni, fc) = (s.m.n_internal(), s.m.mesh.face_centres());
    for f in s.m.mesh.patches()[..2].iter().flat_map(|p| p.faces()) {
        for (u, v) in s.u.iter_mut().zip(speed(fc[f])) {
            u.boundary[f - ni] = v;
        }
    }
    for _ in 0..40 * finer {
        s.step(1.25e-3 / finer as f64);
    }
    let cc = s.m.mesh.cell_centres();
    let (mut round_it, mut outwards) = (vec![0.0; rings], vec![0.0; rings]);
    for (c, x) in cc.iter().enumerate() {
        let r = x[0].hypot(x[1]);
        let u = [0, 1].map(|i| s.u[i].cells[c]);
        round_it[c % rings] += (x[0] * u[1] - x[1] * u[0]) / r / vortex(r) / round as f64;
        outwards[c % rings] += (x[0] * u[0] + x[1] * u[1]) / r / round as f64;
    }
    println!("a vortex round a shaft after 0.05 s, cells that lean by {lean} degrees, {finer} times as fine, from the shaft outwards: speed over the exact {round_it:.3?}, outwards {outwards:.3?} m/s");
    (round_it, outwards)
}

#[test]
fn a_vortex_round_a_shaft_keeps_its_speed() {
    let (round_it, outwards) = round_a_shaft(0.0, 1);
    for (i, (v, w)) in round_it.iter().zip(&outwards).enumerate() {
        assert!((v - 1.0).abs() < 0.015, "ring {i} from the shaft: {v} of its speed");
        assert!(w.abs() < 0.005, "ring {i} from the shaft moves outwards at {w} m/s");
    }
}

#[test]
fn a_vortex_round_a_shaft_keeps_its_speed_on_cells_that_lean() {
    // (the lines between the centres of a ring's cells and the next ring's stand askew on the faces by as much as the cells lean)
    for (lean, finer, off) in [(30.0, 1, 0.035), (-30.0, 1, 0.04), (30.0, 2, 0.018)] {
        let (round_it, _) = round_a_shaft(lean, finer);
        for (i, v) in round_it.iter().enumerate() {
            assert!((v - 1.0).abs() < off, "cells that lean by {lean} degrees, {finer} times as fine: ring {i} from the shaft has {v} of its speed");
        }
    }
}

#[test]
fn water_goes_with_a_box_that_is_pushed_sideways() {
    let mut mesh = BlockMesh::new([6, 5, 4], [0.0; 3], [0.6, 0.5, 0.4]);
    for side in 0..6 {
        mesh = mesh.side(side, "walls", PatchKind::Wall);
    }
    let mut s = TwoPhase::new(FvMesh::new(mesh.build().unwrap()), &[("walls", FreeSurfaceBc::Wall([0.0; 3]))], water()).unwrap();
    s.set_water(|_| true);
    // seen from the box: a force on all the water, which the pressure holds
    let push = [2.0, -1.0, 0.5];
    s.set_frame_acceleration(push);
    let mut most = 0.0f64;
    for _ in 0..50 {
        most = most.max(s.step(0.01).max_speed);
    }
    println!("water in a box pushed sideways: at most {most:.1e} m/s in it after the box has reached {:.1} m/s", 0.5 * push[0]);
    assert!(most < 1e-6, "{most} m/s in the box");
    // and the pressure rises along the way as hard as it must
    let (cc, p) = (s.m.mesh.cell_centres(), &s.p_rgh.cells);
    let far = s.m.n_cells() - 1;
    let right: f64 = (0..3).map(|i| 1000.0 * push[i] * (cc[far][i] - cc[0][i])).sum();
    assert!(((p[far] - p[0]) / right - 1.0).abs() < 1e-6, "{} Pa from corner to corner where {right} is right", p[far] - p[0]);
}

/// A closed box full of water, 1 m square in 12 × 12 cells, whose lines from the floor to the lid lean by up to atan(`lean`/4) inside it.
fn full_box(shape: CellShape, distort: f64, lean: f64) -> TwoPhase {
    let mut mesh = BlockMesh::new_2d(12, 12, [-0.5; 2], [0.5; 2], 0.1).shape(shape).distort(distort);
    for side in 0..4 {
        mesh = mesh.side(side, "walls", PatchKind::Wall);
    }
    let mesh = mesh.build().unwrap();
    let points = mesh.points().iter().map(|&[x, y, z]| [x + lean * (0.25 - x * x) * y, y, z]).collect();
    let mut m = FvMesh::new(mesh);
    m.set_points(points);
    let mut s = TwoPhase::new(m, &[("walls", FreeSurfaceBc::Wall([0.0; 3]))], water()).unwrap();
    s.set_water(|_| true);
    s
}

/// Water in a box that is pushed or turned goes as the box does, whatever its cells are like: nothing but the pressure moves it, and that
/// has to come through the cells beside the walls.
#[test]
fn water_goes_with_its_box_on_cells_that_lean_and_on_polygons() {
    let (pushed, turns) = ([2.0, -1.0, 0.0], 5.0);
    for (what, shape, distort, lean, far, askew) in [
        ("boxes that lean", CellShape::Hex, 0.0, 1.5, 0.003, 0.04),
        ("distorted boxes", CellShape::Hex, 0.25, 0.0, 0.002, 0.05),
        ("polygons", CellShape::Poly, 0.0, 0.0, 0.006, 0.12),
        ("distorted polygons", CellShape::Poly, 0.25, 0.0, 0.007, 0.12),
    ] {
        // seen from the box, that is pushed until it goes at 1.1 m/s
        let mut s = full_box(shape, distort, lean);
        s.set_frame_acceleration(pushed);
        let seen_from_it = (0..50).map(|_| s.step(0.01).max_speed).fold(0.0, f64::max);
        // the same, with the box's mesh going along
        let mut s = full_box(shape, distort, lean);
        let start = s.m.mesh.points().to_vec();
        let mut with_it = 0.0f64;
        for step in 1..=50 {
            let t = 0.01 * step as f64;
            s.move_mesh(start.iter().map(|p| [0, 1, 2].map(|i| p[i] + 0.5 * pushed[i] * t * t)).collect(), 0.01);
            s.set_wall_speed(|_, _| Some(pushed.map(|a| a * t)));
            s.step(0.01);
            with_it = off(&s, |_| pushed.map(|a| a * t)).max(with_it);
        }
        // turned by 57 degrees with its mesh: 3.5 m/s in the corners
        let mut s = full_box(shape, distort, lean);
        let round = |x: [f64; 3]| [-turns * x[1], turns * x[0], 0.0];
        s.set_wall_speed(|_, x| Some(round(x)));
        s.set_velocity(round);
        let mut turned = 0.0f64;
        for step in 1..=40 {
            let (sin, cos) = (turns * 5e-3 * step as f64).sin_cos();
            s.move_mesh(start.iter().map(|p| [cos * p[0] - sin * p[1], sin * p[0] + cos * p[1], p[2]]).collect(), 5e-3);
            s.set_wall_speed(|_, x| Some(round(x)));
            s.step(5e-3);
            turned = off(&s, round).max(turned);
        }
        println!("water in a box, {what}: pushed to 1.1 m/s, at most {seen_from_it:.1e} m/s in it seen from the box and {with_it:.1e} with its mesh; turned at up to 3.5 m/s, {turned:.3} m/s off");
        assert!(seen_from_it < far && with_it < far, "{what}: {seen_from_it} and {with_it} m/s in a box that is pushed");
        assert!(turned < askew, "{what}: {turned} m/s off in a box that turns");
    }
}

/// How far the water of `s` is from the velocity `right` in the worst cell, m/s.
fn off(s: &TwoPhase, right: impl Fn([f64; 3]) -> [f64; 3]) -> f64 {
    let far = |(c, x): (usize, &[f64; 3])| right(*x).iter().zip(&s.u).map(|(v, u)| (u.cells[c] - v).powi(2)).sum::<f64>().sqrt();
    s.m.mesh.cell_centres().iter().enumerate().map(far).fold(0.0, f64::max)
}

/// On walls without friction, and on walls that the water sticks to: friction holds back a layer that is a thousandth as thick as the cells
/// in the time this takes. Triangles do worse than boxes, but on walls that hold the water no worse than on those that do not.
#[test]
fn water_that_meets_a_wall_head_on_keeps_its_speed_and_its_pressure() {
    for (shape, far, low) in [(CellShape::Hex, 0.003, 0.01), (CellShape::Prism, 0.07, 0.03)] {
        for (what, wall) in [("slippery", FreeSurfaceBc::Slip), ("sticky", FreeSurfaceBc::Wall([0.0; 3]))] {
            let (beside, elsewhere, up) = head_on(shape, &wall);
            println!("water that meets {what} walls head on, {shape:?}: {beside:.4} m/s off beside the walls, {elsewhere:.4} elsewhere; the pressure rises to {up:.4} of what it should at the wall");
            assert!(beside < far && elsewhere < far, "{what} walls, {shape:?}: {beside} and {elsewhere} m/s off");
            assert!((up - 1.0).abs() < low, "{what} walls, {shape:?}: the pressure rises to {up} of what it should");
        }
    }
}

/// How far the water in the box is off the exact flow after half a second (root mean square, m/s), in the cells beside walls and in the
/// others, and its pressure's rise from the middle of the box to that of a wall over p = ρ/4 (cos 2πx + cos 2πy).
fn head_on(shape: CellShape, wall: &FreeSurfaceBc) -> (f64, f64, f64) {
    let n = 24;
    let mut s = head_on::going_round(n, shape, wall, wall, Settings::default());
    for _ in 0..60 {
        s.step(0.2 / n as f64);
    }
    let cc = s.m.mesh.cell_centres();
    let h = 1.0 / n as f64;
    let off = |beside: bool| {
        let at_wall = |x: [f64; 3]| (0..2).any(|i| x[i] < h || x[i] > 1.0 - h);
        let cells: Vec<usize> = (0..s.m.n_cells()).filter(|&c| at_wall(cc[c]) == beside).collect();
        let sum: f64 = cells.iter().map(|&c| (0..2).map(|i| (s.u[i].cells[c] - head_on::exact(cc[c])[i]).powi(2)).sum::<f64>()).sum();
        (sum / cells.len() as f64).sqrt()
    };
    let near = |x: f64| {
        let far = |c: usize| (cc[c][0] - x).hypot(cc[c][1] - 0.5);
        (0..s.m.n_cells()).min_by(|&a, &b| far(a).total_cmp(&far(b))).unwrap()
    };
    let p = |c: usize| 250.0 * ((TAU * cc[c][0]).cos() + (TAU * cc[c][1]).cos());
    let (wall, middle) = (near(0.0), near(0.5));
    (off(true), off(false), (s.p_rgh.cells[wall] - s.p_rgh.cells[middle]) / (p(wall) - p(middle)))
}

#[test]
fn a_jet_of_oil_goes_on_beside_very_thin_cells() {
    for lean in [0.0, 0.6, -0.6] {
        let mut s = jet::beside_thin_cells(1e-5, lean, Settings::default());
        let fastest = (0..60).map(|_| s.step(2e-3).max_speed).fold(0.0, f64::max);
        println!("cells that lean by {lean}: the oil goes at {fastest:.3} m/s at most");
        assert!(fastest < 1.25 * jet::JET, "{fastest:.3} m/s where the sides lean by {lean}");
    }
}

/// The drag, over ρ U²/2 times its height, of a plate across a stream at Re 100 000 with the k-ω SST model. The solver of one fluid gives 2.45
/// with 32 cells in its height. Held to the walls behind its edges the stream gave 2.36 with four and 2.39 with eight.
#[test]
fn a_stream_leaves_a_plate_at_its_edge() {
    let phases = Phases { rho_water: 1.0, rho_air: 1.0, mu_water: 1e-5, mu_air: 1e-5 };
    let settings = Settings { phases, gravity: [0.0; 3], convection: Convection::LimitedLinear, ..Default::default() };
    for (k, off) in [(1, 0.04), (2, 0.02)] {
        let mut s = plate::across_a_stream(k, settings);
        s.enable_turbulence(Model::KOmegaSst, WallTreatment::AllYPlus, Inflow::from_intensity(1.0, 0.01, 1.0, 1e-5), &[]).unwrap();
        let (dt, end) = (0.08 / k as f64, 60.0);
        (0..(end / dt) as usize).for_each(|_| {
            s.step(dt);
        });
        // (the plate is 0.1 m wide)
        let drag = s.wall_tractions("plate").iter().map(|(_, p, v)| p[0] + v[0]).sum::<f64>() / (0.5 * 0.1);
        println!("{} cells in the plate's height: a drag of {drag:.3}", 4 * k);
        assert!((drag / 2.45 - 1.0).abs() < off, "{} cells in the plate's height: a drag of {drag:.4}", 4 * k);
    }
}
