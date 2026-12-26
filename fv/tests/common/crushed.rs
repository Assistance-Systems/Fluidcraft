// SPDX-License-Identifier: AGPL-3.0-or-later
//! A small 2D channel with a stack of crushed prism layers on its lower wall, as the mesher leaves
//! one in a corner where the layers found no room: three rows of cells a micrometre high under
//! core cells of 8 cm. Shared by the tests of the processor's solver and the graphics card's.
#![allow(dead_code)]

use fluidcraft_fv::simple::{FlowBc, Settings, Simple};
use fluidcraft_fv::turbulence::{Inflow, Model, WallTreatment};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::PatchKind;

/// Cells along and across the channel, and how many of the rows across are crushed.
pub const CELLS: [usize; 2] = [24, 12];
pub const LAYERS: usize = 3;
/// The channel's size, m.
pub const SIZE: [f64; 2] = [3.0, 1.0];

/// The shape of the channel's mesh.
#[derive(Clone, Copy, Debug)]
pub struct Stack {
    /// Thickness of each crushed layer, m; `None` leaves the crushed rows out.
    pub layer: Option<f64>,
    /// How far the stack leans along the wall, m per m of its thickness.
    pub lean: f64,
    /// Height of the smooth bump on the lower wall, m.
    pub bump: f64,
    /// How far the points of the core are pushed about, in cell sizes.
    pub pushed: f64,
}

impl Stack {
    /// The channel's mesh: patches `inlet`, `outlet`, `floor` and `roof`.
    pub fn mesh(self) -> FvMesh {
        let stack = if self.layer.is_some() { LAYERS } else { 0 };
        let (nx, ny) = (CELLS[0], CELLS[1] - LAYERS + stack);
        let mesh = BlockMesh::new_2d(nx, ny, [0.0, 0.0], SIZE, 0.1)
            .side(0, "inlet", PatchKind::Patch)
            .side(1, "outlet", PatchKind::Patch)
            .side(2, "floor", PatchKind::Wall)
            .side(3, "roof", PatchKind::Wall)
            .build()
            .unwrap();
        let mut m = FvMesh::new(mesh);
        let (h, k) = (self.layer.unwrap_or(0.0), stack as f64);
        let (dx, dy) = (SIZE[0] / nx as f64, SIZE[1] / (ny - stack) as f64);
        let points = m.mesh.points().iter().map(|&[x, y, z]| {
            let row = (y * ny as f64 / SIZE[1]).round();
            // height over a flat floor: the stack, and the other rows sharing the rest
            let height = if row <= k { row * h } else { k * h + (row - k) / (ny as f64 - k) * (SIZE[1] - k * h) };
            let inside = x > 1e-9 && x < SIZE[0] - 1e-9;
            let lean = if inside { self.lean * height.min(k * h) } else { 0.0 };
            // the same pushes with the stack and without it
            let core = row - k;
            let push = |a: f64| if inside && core > 0.5 && row < ny as f64 - 0.5 { self.pushed * ((x * 131.7 + core * 57.3 + a).sin() * 43_758.545_3).fract() } else { 0.0 };
            let floor = self.bump * (-((x - 1.2) / 0.3).powi(2)).exp();
            [x + lean + dx * push(1.0), floor + (height + dy * push(2.0)) * (1.0 - floor / SIZE[1]), z]
        });
        let points = points.collect();
        m.set_points(points);
        m
    }

    /// [`Stack::mesh`] with a floor that rises by `slope` m per m along it: where the stack ends, at
    /// `inlet` and `outlet`, the middle of a cell is not level with the middle of its boundary face.
    pub fn on_a_slope(self, slope: f64) -> FvMesh {
        let mut m = self.mesh();
        let points = m.mesh.points().iter().map(|&[x, y, z]| [x, y + slope * x * (1.0 - y / SIZE[1]), z]).collect();
        m.set_points(points);
        m
    }

    /// [`Stack::mesh`] with a ridge on the floor, `height` m high, from 1 to 2 m behind the inlet: the wall
    /// folds at its top and at its two feet, between two stacks each time.
    pub fn over_a_ridge(self, height: f64) -> FvMesh {
        let mut m = self.mesh();
        let ridge = |x: f64| height * (1.0 - 2.0 * (x - 1.5).abs()).max(0.0);
        let points = m.mesh.points().iter().map(|&[x, y, z]| [x, y + ridge(x) * (1.0 - y / SIZE[1]), z]).collect();
        m.set_points(points);
        m
    }

    /// Laminar flow through the channel at a Reynolds number of 100 (mean velocity 1 m/s), started as
    /// the program starts a steady run.
    pub fn channel(self) -> Simple {
        let bcs = [
            ("inlet", FlowBc::inlet(|x| [6.0 * x[1] * (1.0 - x[1]), 0.0, 0.0])),
            ("outlet", FlowBc::Outlet(0.0)),
            ("floor", FlowBc::Wall([0.0; 3])),
            ("roof", FlowBc::Wall([0.0; 3])),
        ];
        let mut s = Simple::new(self.mesh(), &bcs, Settings { nu: 0.01, alpha_u: 0.6, ..Settings::default() }).unwrap();
        s.set_velocity(|_| [1.0, 0.0, 0.0]);
        s.potential_start();
        s
    }

    /// A wind of 10 m/s over a ridge of 0.25 m ([`Stack::over_a_ridge`]), under a roof that goes with it,
    /// started as the program starts a steady run. The air comes in with eddies as large as those over
    /// open country for a house: an eddy viscosity of 0.4 m²/s.
    pub fn in_the_wind(self, model: Model) -> Simple {
        let wind = [10.0, 0.0, 0.0];
        let bcs = [("inlet", FlowBc::inlet(move |_| wind)), ("outlet", FlowBc::Outlet(0.0)), ("floor", FlowBc::Wall([0.0; 3])), ("roof", FlowBc::Wall(wind))];
        let mut s = Simple::new(self.over_a_ridge(0.25), &bcs, Settings { nu: 1.5e-5, alpha_u: 0.6, ..Settings::default() }).unwrap();
        s.enable_turbulence(model, WallTreatment::AllYPlus, Inflow { k: 1.0, omega: 2.5 }, &[]).unwrap();
        s.set_velocity(|_| wind);
        s.potential_start();
        s
    }

    /// The channel closed by walls all round, its air full of noise of up to 2 mm/s (the same every time: a
    /// number made of the cell's place), with the relaxation of a run in time.
    pub fn noisy_box(self) -> Simple {
        let walls = ["inlet", "outlet", "floor", "roof"].map(|p| (p, FlowBc::Wall([0.0; 3])));
        let mut s = Simple::new(self.mesh(), &walls, Settings { nu: 1.5e-5, alpha_u: 0.9, ..Settings::default() }).unwrap();
        let noise = |a: f64| 2e-3 * (a.sin() * 43_758.545_3).fract();
        s.set_velocity(|[x, y, _]| [noise(91.7 * x + 47.3 * y), noise(47.3 * x - 91.7 * y), 0.0]);
        s
    }
}

/// The largest speed in the cells, m/s.
pub fn fastest(s: &Simple) -> f64 {
    (0..s.m.n_cells()).map(|c| s.u.iter().map(|u| u.cells[c].powi(2)).sum::<f64>().sqrt()).fold(0.0, f64::max)
}
