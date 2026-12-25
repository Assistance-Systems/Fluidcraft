// SPDX-License-Identifier: AGPL-3.0-or-later
//! Water where the lines between the centres of the cells stand askew on the faces, for the free-surface solvers of
//! the processor and of the graphics card: in a box whose rows of cells wave, and over a steep ridge with thin wall
//! layers. The test's root needs `common/crushed.rs` as the module `crushed` too.
#![allow(dead_code)]

use crate::crushed::{Stack, SIZE};
use fluidcraft_fv::vof::inter::{Phases, Settings};
use fluidcraft_fv::vof::{FreeSurfaceBc, TwoPhase};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::PatchKind;
use std::f64::consts::PI;

/// The waviness of [`waved`], m, that sets the lines between the centres 11° askew on the faces in the mean.
pub const WAVY: f64 = 0.05;
/// Kinematic viscosity of the water of [`vortex`], m²/s.
const NU: f64 = 1e-3;
/// Acceleration of gravity, m/s².
const G: f64 = 9.81;

/// A square of 1 m in `n` × `n` cells whose rows wave by `wave` m: patches `left`, `right`, `bottom` and `top`.
fn waved(n: usize, wave: f64) -> FvMesh {
    let mut b = BlockMesh::new_2d(n, n, [0.0; 2], [1.0; 2], 1.0 / n as f64);
    for (k, side) in ["left", "right", "bottom", "top"].into_iter().enumerate() {
        b = b.side(k, side, PatchKind::Wall);
    }
    let mut mesh = b.build().unwrap();
    let moved = |&[x, y, z]: &[f64; 3]| [x + wave * (PI * x).sin() * (2.0 * PI * y).sin(), y + wave * (2.0 * PI * x).sin() * (PI * y).sin(), z];
    mesh.set_points(mesh.points().iter().map(moved).collect());
    FvMesh::new(mesh)
}

/// The box full of water without gravity that turns as one vortex. Friction takes its speed and leaves its shape.
pub fn vortex(n: usize, wave: f64, settings: Settings) -> TwoPhase {
    let phases = Phases { rho_water: 1000.0, rho_air: 1.0, mu_water: 1000.0 * NU, mu_air: 1e-5 };
    let sides = ["left", "right", "bottom", "top"].map(|side| (side, FreeSurfaceBc::Slip));
    let mut s = TwoPhase::new(waved(n, wave), &sides, Settings { phases, gravity: [0.0; 3], ..settings }).unwrap();
    s.set_water(|_| true);
    s.set_velocity(turning);
    s
}

fn turning(x: [f64; 3]) -> [f64; 3] {
    let (a, b) = (PI * x[0], PI * x[1]);
    [a.sin() * b.cos(), -a.cos() * b.sin(), 0.0]
}

/// How far the velocity in [`vortex`] is from what friction has left of the start's, over that (root mean square).
pub fn off_the_vortex(s: &TwoPhase) -> f64 {
    let left = (-2.0 * PI * PI * NU * s.time).exp();
    let (vol, cc) = (s.m.mesh.cell_volumes(), s.m.mesh.cell_centres());
    let (mut wrong, mut right) = (0.0, 0.0);
    for c in 0..s.m.n_cells() {
        for (u, v) in s.u.iter().zip(turning(cc[c])).take(2) {
            wrong += vol[c] * (u.cells[c] - left * v).powi(2);
            right += vol[c] * (left * v).powi(2);
        }
    }
    (wrong / right).sqrt()
}

/// The box half full of water under air, its surface a standing wave `height` m high.
pub fn basin(n: usize, wave: f64, height: f64, settings: Settings) -> TwoPhase {
    let phases = Phases { rho_water: 1000.0, rho_air: 1.2, mu_water: 1e-3, mu_air: 1.8e-5 };
    let bcs = [("left", FreeSurfaceBc::Slip), ("right", FreeSurfaceBc::Slip), ("bottom", FreeSurfaceBc::Slip), ("top", FreeSurfaceBc::Atmosphere(0.0))];
    let mut s = TwoPhase::new(waved(n, wave), &bcs, Settings { phases, gravity: [0.0, -G, 0.0], ..settings }).unwrap();
    if height > 0.0 {
        s.set_water(|x| x[1] < 0.5 + height * (PI * x[0]).cos());
    } else {
        s.set_calm_water(0.5);
    }
    s
}

/// The period of a low wave in [`basin`], s (linear theory).
pub fn period() -> f64 {
    2.0 * PI / (G * PI * (PI * 0.5).tanh()).sqrt()
}

/// How high the water of [`basin`] stands at the left over the right, as the part of its surface that has the wave's shape, m.
pub fn wave(s: &TwoPhase) -> f64 {
    let (vol, cc) = (s.m.mesh.cell_volumes(), s.m.mesh.cell_centres());
    let thick = vol.iter().sum::<f64>();
    2.0 / thick * (0..vol.len()).map(|c| s.alpha.cells[c] * vol[c] * (PI * cc[c][0]).cos()).sum::<f64>()
}

/// Water 0.7 m deep at 1 m/s under air in a channel 1 m high, over a ridge `height` m high and 1 m wide with three wall
/// layers `layer` m thick that lean along the wall by `lean` m per m of their thickness: at the ridge's top the
/// lines to the next cells of a layer stand up to 90° askew on the faces.
pub fn ridge(height: f64, layer: f64, lean: f64, settings: Settings) -> TwoPhase {
    let (flow, level) = ([1.0, 0.0, 0.0], 0.7);
    let mut m = Stack { layer: Some(layer), lean, bump: 0.0, pushed: 0.0 }.mesh();
    let up = |x: f64| height * (1.0 - 2.0 * (x - 1.5).abs()).max(0.0);
    let points = m.mesh.points().iter().map(|&[x, y, z]| [x, y + up(x) * (1.0 - y / SIZE[1]), z]).collect();
    m.set_points(points);
    let bcs = [
        ("inlet", FreeSurfaceBc::InletLevel { velocity: flow, level }),
        ("outlet", FreeSurfaceBc::HydrostaticOutlet { pressure: 0.0, level }),
        ("floor", FreeSurfaceBc::Wall([0.0; 3])),
        ("roof", FreeSurfaceBc::Atmosphere(0.0)),
    ];
    let mut s = TwoPhase::new(m, &bcs, Settings { gravity: [0.0, -G, 0.0], ..settings }).unwrap();
    s.set_calm_water(level);
    s.set_velocity(|_| flow);
    s
}

/// The largest speed in the cells with water, m/s, without end where a cell has no number.
pub fn fastest_water(s: &TwoPhase) -> f64 {
    let speed = |c: usize| s.u.iter().map(|u| u.cells[c].powi(2)).sum::<f64>().sqrt();
    (0..s.m.n_cells()).filter(|&c| s.alpha.cells[c] > 0.5).map(speed).fold(0.0, |top, v| if v.is_finite() { top.max(v) } else { f64::INFINITY })
}
