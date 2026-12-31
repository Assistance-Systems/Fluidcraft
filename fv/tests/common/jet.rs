// SPDX-License-Identifier: AGPL-3.0-or-later
//! A jet of oil out of a slot in a wall, with layers of very thin cells beside its edge that end on that wall, for the free-surface
//! solvers of the processor and of the graphics card. The layers at the walls of a nozzle come to lie like that where the
//! mesh takes them on into the jet.
#![allow(dead_code)]

use fluidcraft_fv::vof::inter::{Phases, Settings};
use fluidcraft_fv::vof::{FreeSurfaceBc, TwoPhase};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::hex_faces;
use fluidcraft_mesh::build::{build, PatchSpec};
use fluidcraft_mesh::PatchKind;

/// How fast the oil comes out of the slot, m/s.
pub const JET: f64 = 1.0;

/// The upper half of a jet 20 mm wide, 0.2 m long in 20 cells, in oil at rest a hundred times as thick as water. Six layers of cells 10 mm
/// long and `thin` m thick lie beside its edge. The sides of the cells `lean` by so many metres along the jet for each off its edge.
pub fn beside_thin_cells(thin: f64, lean: f64, settings: Settings) -> TwoPhase {
    let (slot, long, columns) = (0.01, 0.01, 20);
    let mut heights: Vec<f64> = (0..=10).map(|j| 0.1 * slot * j as f64).collect();
    let mut last = slot;
    let mut step = thin;
    for layer in 0.. {
        if last >= 0.06 {
            break;
        }
        if layer >= 6 {
            step = f64::min(1.3 * step, 3e-3);
        }
        last += step;
        heights.push(last);
    }
    let rows = heights.len() - 1;
    let id = |i: usize, j: usize, k: usize| i + (columns + 1) * (j + (rows + 1) * k);
    let mut points = vec![];
    for k in 0..2 {
        for &y in &heights {
            for i in 0..=columns {
                let off = if i > 0 && i < columns { lean * f64::min(y - slot, 0.005) } else { 0.0 };
                points.push([long * i as f64 + off, y, 1e-3 * k as f64]);
            }
        }
    }
    let mut cells = vec![];
    for j in 0..rows {
        for i in 0..columns {
            let corners = [(i, j), (i + 1, j), (i + 1, j + 1), (i, j + 1)];
            let corner = |c: usize| id(corners[c % 4].0, corners[c % 4].1, c / 4);
            cells.push(hex_faces(&[0, 1, 2, 3, 4, 5, 6, 7].map(corner)));
        }
    }
    let kinds = [("jet", PatchKind::Patch), ("wall", PatchKind::Wall), ("open", PatchKind::Patch), ("middle", PatchKind::Wall), ("sides", PatchKind::Empty)];
    let specs = kinds.map(|(name, kind)| PatchSpec::new(name, kind));
    let (far, top) = (long * columns as f64, last);
    let mesh = build(points, &cells, &specs, |_, corners| {
        let all = |at: &dyn Fn(&[f64; 3]) -> bool| corners.iter().all(at);
        let near = |a: f64, b: f64| (a - b).abs() < 1e-9;
        if all(&|x| near(x[0], 0.0)) {
            usize::from(!all(&|x| x[1] < slot + 1e-9))
        } else if all(&|x| near(x[0], far)) || all(&|x| near(x[1], top)) {
            2
        } else if all(&|x| near(x[1], 0.0)) {
            3
        } else {
            4
        }
    })
    .unwrap();
    let sides = [
        ("jet", FreeSurfaceBc::Inlet { velocity: [JET, 0.0, 0.0], alpha: 1.0 }),
        ("wall", FreeSurfaceBc::Wall([0.0; 3])),
        ("open", FreeSurfaceBc::HydrostaticOutlet { pressure: 0.0, level: 1.0 }),
        ("middle", FreeSurfaceBc::Slip),
        ("sides", FreeSurfaceBc::Empty),
    ];
    let phases = Phases { rho_water: 1000.0, rho_air: 1.0, mu_water: 0.1, mu_air: 1e-5 };
    let mut s = TwoPhase::new(FvMesh::new(mesh), &sides, Settings { phases, gravity: [0.0; 3], ..settings }).unwrap();
    s.set_water(|_| true);
    s.set_velocity(|x| [if x[1] < slot { JET } else { 0.0 }, 0.0, 0.0]);
    s
}
