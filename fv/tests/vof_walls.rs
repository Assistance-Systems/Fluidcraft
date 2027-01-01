// SPDX-License-Identifier: AGPL-3.0-or-later
//! The cells beside walls in the free-surface solver (`fv/src/vof/inter/walls.rs`): a wall that turns the flow
//! presses on the cell beside it, and one that the flow meets head on does not.
//!
//! * A steady vortex round a shaft stays as it is, to the innermost ring of cells. That ring lost 30 % of its speed in a
//!   twentieth of a second, and moved off the shaft at 0.05 m/s.
//! * Water in a closed box that is pushed sideways goes with the box, and nothing moves inside it.
//! * Water that goes round in a square box, and meets each wall head on in its middle, keeps its speed and its pressure
//!   (u = sin πx cos πy, v = −cos πx sin πy, a steady flow without friction).

use fluidcraft_fv::vof::inter::{Phases, Settings, TwoPhase};
use fluidcraft_fv::vof::FreeSurfaceBc;
use fluidcraft_fv::{FvMesh, PatchKind};
use fluidcraft_mesh::block::{hex_faces, BlockMesh};
use fluidcraft_mesh::build::{build, PatchSpec};
use std::f64::consts::{PI, TAU};

/// Water with next to no friction, without gravity.
fn water() -> Settings {
    Settings { phases: Phases { rho_water: 1000.0, rho_air: 1.0, mu_water: 1e-6, mu_air: 1e-9 }, gravity: [0.0; 3], ..Settings::default() }
}

/// The vortex: speed at the radius `r`, m/s. It is fastest (0.65 m/s) at 22 mm.
fn vortex(r: f64) -> f64 {
    let (fastest, at) = (0.65, 0.022);
    2.0 * fastest * at * r / (at * at + r * r)
}

#[test]
fn a_vortex_round_a_shaft_keeps_its_speed() {
    let (shaft, out, rings, round) = (0.0085, 0.05, 16, 36);
    let id = |i: usize, j: usize, k: usize| i + (rings + 1) * (j % round + round * k);
    let mut points = vec![];
    for k in 0..2 {
        for j in 0..round {
            for i in 0..=rings {
                let (r, t) = (shaft + (out - shaft) * i as f64 / rings as f64, TAU * j as f64 / round as f64);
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
    for _ in 0..40 {
        s.step(1.25e-3);
    }
    // each ring's speed over what it should be, and how fast it moves outwards
    let cc = s.m.mesh.cell_centres();
    let (mut round_it, mut outwards) = (vec![0.0; rings], vec![0.0; rings]);
    for (c, x) in cc.iter().enumerate() {
        let r = x[0].hypot(x[1]);
        let u = [0, 1].map(|i| s.u[i].cells[c]);
        round_it[c % rings] += (x[0] * u[1] - x[1] * u[0]) / r / vortex(r) / round as f64;
        outwards[c % rings] += (x[0] * u[0] + x[1] * u[1]) / r / round as f64;
    }
    println!("a vortex round a shaft after 0.05 s, from the shaft outwards: speed over the exact {round_it:.3?}, outwards {outwards:.3?} m/s");
    for (i, (v, w)) in round_it.iter().zip(&outwards).enumerate() {
        assert!((v - 1.0).abs() < 0.015, "ring {i} from the shaft: {v} of its speed");
        assert!(w.abs() < 0.005, "ring {i} from the shaft moves outwards at {w} m/s");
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

#[test]
fn water_that_meets_a_wall_head_on_keeps_its_speed_and_its_pressure() {
    let n = 24;
    let sides = ["left", "right", "bottom", "top"];
    let mut mesh = BlockMesh::new_2d(n, n, [0.0; 2], [1.0; 2], 0.1);
    for (k, side) in sides.into_iter().enumerate() {
        mesh = mesh.side(k, side, PatchKind::Wall);
    }
    let mut s = TwoPhase::new(FvMesh::new(mesh.build().unwrap()), &sides.map(|side| (side, FreeSurfaceBc::Slip)), water()).unwrap();
    s.set_water(|_| true);
    let exact = |x: [f64; 3]| [(PI * x[0]).sin() * (PI * x[1]).cos(), -(PI * x[0]).cos() * (PI * x[1]).sin(), 0.0];
    s.set_velocity(exact);
    for _ in 0..60 {
        s.step(0.2 / n as f64);
    }
    let cc = s.m.mesh.cell_centres();
    let h = 1.0 / n as f64;
    // off the exact flow, root mean square in m/s: in the cells beside walls, and in the others
    let off = |beside: bool| {
        let at_wall = |x: [f64; 3]| (0..2).any(|i| x[i] < h || x[i] > 1.0 - h);
        let cells: Vec<usize> = (0..s.m.n_cells()).filter(|&c| at_wall(cc[c]) == beside).collect();
        let sum: f64 = cells.iter().map(|&c| (0..2).map(|i| (s.u[i].cells[c] - exact(cc[c])[i]).powi(2)).sum::<f64>()).sum();
        (sum / cells.len() as f64).sqrt()
    };
    // the pressure in the middle of a wall over that in the middle of the box, against p = ρ/4 (cos 2πx + cos 2πy)
    let near = |x: f64| {
        let far = |c: usize| (cc[c][0] - x).hypot(cc[c][1] - 0.5);
        (0..s.m.n_cells()).min_by(|&a, &b| far(a).total_cmp(&far(b))).unwrap()
    };
    let p = |c: usize| 250.0 * ((TAU * cc[c][0]).cos() + (TAU * cc[c][1]).cos());
    let (wall, middle) = (near(0.0), near(0.5));
    let up = (s.p_rgh.cells[wall] - s.p_rgh.cells[middle]) / (p(wall) - p(middle));
    println!("water that meets walls head on: {:.4} m/s off beside the walls, {:.4} elsewhere; the pressure rises to {up:.4} of what it should at the wall", off(true), off(false));
    assert!(off(true) < 0.003 && off(false) < 0.003, "{} and {} m/s off", off(true), off(false));
    assert!((up - 1.0).abs() < 0.01, "the pressure rises to {up} of what it should");
}
