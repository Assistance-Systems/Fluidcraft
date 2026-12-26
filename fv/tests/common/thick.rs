// SPDX-License-Identifier: AGPL-3.0-or-later
//! A block of a thick liquid that slumps under its own weight, for the free-surface solvers of the processor and of the
//! graphics card: honey and up, 100 mm square, against the left wall of a dry box 300 mm wide and 150 mm high.
#![allow(dead_code)]

use fluidcraft_fv::vof::inter::{Phases, Settings};
use fluidcraft_fv::vof::{FreeSurfaceBc, TwoPhase};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::PatchKind;

/// The largest step of a user's run, s.
pub const LONGEST: f64 = 0.01;
/// How high above the floor [`front`] looks, m.
const LOW: f64 = 0.005;
/// The liquid's density, kg/m³, the air's, and gravity, m/s².
const RHO: [f64; 2] = [1400.0, 1.2];
const G: f64 = 9.81;

/// The block and what it stands on.
#[derive(Clone, Copy)]
pub struct Block {
    /// Viscosity of the liquid, Pa·s (honey has about 10).
    pub mu: f64,
    /// Cells along the floor; half as many above each other.
    pub cells: usize,
    /// The thickness of the last row of cells over that of the first, which lies on the floor.
    pub grade: f64,
    /// The liquid slides on the floor.
    pub slippery: bool,
    /// The mesh is this deep, m, between two planes without friction (0: a flat one).
    pub deep: f64,
}

impl Block {
    pub fn of(mu: f64) -> Block {
        Block { mu, cells: 60, grade: 1.0, slippery: false, deep: 0.0 }
    }

    pub fn start(&self) -> TwoPhase {
        let (n, size) = (self.cells, [0.3, 0.15]);
        let block = if self.deep > 0.0 {
            BlockMesh::new([n, n / 2, 1], [0.0; 3], [size[0], size[1], self.deep]).side(4, "front", PatchKind::Wall).side(5, "back", PatchKind::Wall)
        } else {
            BlockMesh::new_2d(n, n / 2, [0.0; 2], size, 0.01)
        };
        let mesh = block
            .grading([1.0, self.grade, 1.0])
            .side(0, "left", PatchKind::Wall)
            .side(1, "right", PatchKind::Wall)
            .side(2, "floor", PatchKind::Wall)
            .side(3, "top", PatchKind::Patch)
            .build()
            .unwrap();
        let still = FreeSurfaceBc::Wall([0.0; 3]);
        let mut sides =
            vec![("left", still.clone()), ("right", still.clone()), ("floor", if self.slippery { FreeSurfaceBc::Slip } else { still }), ("top", FreeSurfaceBc::Atmosphere(0.0))];
        if self.deep > 0.0 {
            sides.extend([("front", FreeSurfaceBc::Slip), ("back", FreeSurfaceBc::Slip)]);
        }
        let phases = Phases { rho_water: RHO[0], rho_air: RHO[1], mu_water: self.mu, mu_air: 1.8e-5 };
        let mut s = TwoPhase::new(FvMesh::new(mesh), &sides, Settings { phases, gravity: [0.0, -G, 0.0], ..Default::default() }).unwrap();
        s.set_water(|x| x[0] < 0.1 && x[1] < 0.1);
        s
    }
}

/// How far along the floor the liquid reaches, mm: what the lowest 5 mm hold of it.
pub fn front(s: &TwoPhase) -> f64 {
    let (vol, cc) = (s.m.mesh.cell_volumes(), s.m.mesh.cell_centres());
    let low = |c: &usize| cc[*c][1] < LOW;
    let all: f64 = (0..vol.len()).filter(low).map(|c| vol[c]).sum();
    let liquid: f64 = (0..vol.len()).filter(low).map(|c| vol[c] * s.alpha.cells[c]).sum();
    300.0 * liquid / all
}

/// The pressure's force on the floor over the weight of the liquid.
pub fn on_the_floor(s: &TwoPhase) -> f64 {
    let m = &s.m.mesh;
    let rho = |c: usize| RHO[1] + (RHO[0] - RHO[1]) * s.alpha.cells[c];
    let floor = m.patches().iter().find(|p| p.name == "floor").unwrap();
    // the floor lies at y = 0, where p and p_rgh are the same
    let up: f64 = floor.faces().map(|f| s.p_rgh.boundary[f - s.m.n_internal()] * m.face_areas()[f][1].abs()).sum();
    up / (0..m.n_cells()).map(|c| rho(c) * G * m.cell_volumes()[c]).sum::<f64>()
}

/// Goes on to the time `end`, s, with the steps a user's run takes, but none longer than `longest`. Returns the
/// highest speed on the way, m/s.
pub fn run(s: &mut TwoPhase, end: f64, longest: f64) -> f64 {
    let mut fastest: f64 = 0.0;
    while s.time < end * (1.0 - 1e-9) {
        let dt = s.stable_dt(0.5, 0.25, longest).min(end - s.time);
        let speed = s.step(dt).max_speed;
        // (the largest of a number and of none is the number)
        assert!(speed < 100.0, "the run is lost at {} s: {speed} m/s", s.time);
        fastest = fastest.max(speed);
    }
    fastest
}
