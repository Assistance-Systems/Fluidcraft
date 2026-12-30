// SPDX-License-Identifier: AGPL-3.0-or-later
//! A small 2D channel with thin wall layers over a ridge, for the solvers of the processor and of the
//! graphics card: at the ridge's top and feet the cell beside lies out of a layer's plane by more than
//! the layer is thick, as on the parts of an automated mesh.
#![allow(dead_code)]

use fluidcraft_fv::simple::{FlowBc, Settings, Simple};
use fluidcraft_fv::vof::inter::{self, FreeSurfaceBc, TwoPhase};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::PatchKind;

/// The channel's length and height, m, and the ridge's place, half its width and its height.
const SIZE: [f64; 2] = [3.0, 1.0];
const RIDGE: [f64; 3] = [1.5, 0.5, 0.25];
/// Cells along the channel, layers on its floor and rows over them.
const CELLS: [usize; 3] = [24, 6, 8];

/// The channel with a lowest layer `first` m thick, each layer 2.5 times the one below it, on a floor with the
/// ridge or a flat one: patches `inlet`, `outlet`, `floor` and `roof`.
pub fn mesh(first: f64, ridge: bool) -> FvMesh {
    let [nx, layers, rows] = CELLS;
    let ny = layers + rows;
    let mesh = BlockMesh::new_2d(nx, ny, [0.0, 0.0], SIZE, 0.1)
        .side(0, "inlet", PatchKind::Patch)
        .side(1, "outlet", PatchKind::Patch)
        .side(2, "floor", PatchKind::Wall)
        .side(3, "roof", PatchKind::Wall)
        .build()
        .unwrap();
    let mut m = FvMesh::new(mesh);
    let top = |k: usize| first * (2.5f64.powi(k as i32) - 1.0) / 1.5;
    let points = m.mesh.points().iter().map(|&[x, y, z]| {
        let row = (y * ny as f64 / SIZE[1]).round() as usize;
        let height = if row <= layers { top(row) } else { top(layers) + (row - layers) as f64 / rows as f64 * (SIZE[1] - top(layers)) };
        let floor = if ridge { RIDGE[2] * (1.0 - (x - RIDGE[0]).abs() / RIDGE[1]).max(0.0) } else { 0.0 };
        [x, floor + height * (1.0 - floor / SIZE[1]), z]
    });
    let points = points.collect();
    m.set_points(points);
    m
}

/// Air at 1 m/s through the channel, laminar, from the uniform flow.
pub fn air() -> Simple {
    let wind = [1.0, 0.0, 0.0];
    let bcs = [("inlet", FlowBc::inlet(move |_| wind)), ("outlet", FlowBc::Outlet(0.0)), ("floor", FlowBc::Wall([0.0; 3])), ("roof", FlowBc::Wall(wind))];
    let mut s = Simple::new(mesh(1e-3, true), &bcs, Settings { nu: 1.5e-5, ..Settings::default() }).unwrap();
    s.set_velocity(|_| wind);
    s
}

/// Water at 0.5 m/s through the channel, 0.8 m deep before the ridge, with air over it.
pub fn stream(settings: inter::Settings) -> TwoPhase {
    let (flow, level) = ([0.5, 0.0, 0.0], 0.8);
    let bcs = [
        ("inlet", FreeSurfaceBc::InletLevel { velocity: flow, level }),
        ("outlet", FreeSurfaceBc::HydrostaticOutlet { pressure: 0.0, level }),
        ("floor", FreeSurfaceBc::Wall([0.0; 3])),
        ("roof", FreeSurfaceBc::Atmosphere(0.0)),
    ];
    let mut s = TwoPhase::new(mesh(1e-3, true), &bcs, settings).unwrap();
    s.set_calm_water(level);
    s.set_velocity(|_| flow);
    s
}

/// The largest speed in the cells, m/s, without end where a cell has no number.
pub fn fastest(u: &[fluidcraft_fv::ScalarField; 3]) -> f64 {
    let speed = |c: usize| u.iter().map(|u| u.cells[c].powi(2)).sum::<f64>().sqrt();
    (0..u[0].cells.len()).map(speed).fold(0.0, |top, v| if v.is_finite() { top.max(v) } else { f64::INFINITY })
}
