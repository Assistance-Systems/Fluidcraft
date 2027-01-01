// SPDX-License-Identifier: AGPL-3.0-or-later
//! The turbulence of a fluid at rest dies out at its own rate, whatever solver steps it in time.
//!
//! Far from walls, without shear, the k-omega SST model leaves d(omega)/dt = -beta omega^2 and dk/dt = -beta* k omega, so
//! omega = omega0 / (1 + beta omega0 t) and k = k0 (1 + beta omega0 t)^(-beta*/beta). beta lies between 0.075 and 0.0828 (the model blends its two sets
//! of constants), which moves k by 0.4 % over the time here. The free-surface and the two-fluid solver step the turbulence once in a time step. An
//! under-relaxation left in that step lets through a part of the change only: with the 0.7 of a steady run k is 9 % too high after this time.

use fluidcraft_case::eulerian::{DragLaw, LiftModel, Pair, PairKind, TurbulentDispersion, WallLubrication};
use fluidcraft_fv::eulerian::{self, PatchBc, TwoFluid};
use fluidcraft_fv::turbulence::{Inflow, Model, TurbBc, Turbulence, WallTreatment};
use fluidcraft_fv::vof::inter::{Phases, Settings};
use fluidcraft_fv::vof::{FreeSurfaceBc, TwoPhase};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::PatchKind;

const NU: f64 = 1.0e-6;
const START: Inflow = Inflow { k: 2.0e-3, omega: 100.0 };
/// The time the decay is followed for, s: four turnover times 1/omega0.
const TIME: f64 = 0.04;
const STEPS: usize = 80;

/// The sides without friction of the box.
const SIDES: [&str; 5] = ["west", "east", "south", "north", "top"];

/// A box of 100 mm of 8 x 8 x 8 cells with a floor for the model's distance to a wall.
fn box_of_water() -> FvMesh {
    let mut mesh = BlockMesh::new([8, 8, 8], [0.0; 3], [0.1; 3]).side(4, "floor", PatchKind::Wall);
    for (side, name) in [0, 1, 2, 3, 5].into_iter().zip(SIDES) {
        mesh = mesh.side(side, name, PatchKind::Wall);
    }
    FvMesh::new(mesh.build().unwrap())
}

/// k and omega in the middle of the box against the exact decay.
fn check(what: &str, m: &FvMesh, t: &Turbulence) {
    let middle = m.mesh.cell_centres().iter().position(|c| c.iter().all(|x| (x - 0.05).abs() < 0.013)).unwrap();
    let (k, omega) = (t.k().unwrap()[middle], t.omega().unwrap()[middle]);
    let decay = |beta: f64| {
        let f = 1.0 + beta * START.omega * TIME;
        (START.k * f.powf(-0.09 / beta), START.omega / f)
    };
    let (low, high) = (decay(0.075), decay(0.0828));
    println!("{what}: k {k:.4e} (exact {:.4e} to {:.4e}), omega {omega:.2} ({:.2} to {:.2})", low.0, high.0, high.1, low.1);
    assert!(k > 0.99 * low.0 && k < 1.01 * high.0, "{what}: k {k:.4e} against {:.4e} to {:.4e}", low.0, high.0);
    assert!(omega > 0.99 * high.1 && omega < 1.01 * low.1, "{what}: omega {omega:.2} against {:.2} to {:.2}", high.1, low.1);
}

#[test]
fn the_free_surface_solver_lets_the_turbulence_die_out_at_its_own_rate() {
    let phases = Phases { rho_water: 1000.0, rho_air: 1.2, mu_water: 1000.0 * NU, mu_air: 1.8e-5 };
    let mut bcs = vec![("floor", FreeSurfaceBc::Wall([0.0; 3]))];
    bcs.extend(SIDES.map(|side| (side, FreeSurfaceBc::Slip)));
    let mut s = TwoPhase::new(box_of_water(), &bcs, Settings { phases, gravity: [0.0; 3], ..Settings::default() }).unwrap();
    s.set_water(|_| true);
    s.enable_turbulence(Model::KOmegaSst, WallTreatment::LowYPlus, START, &[]).unwrap();
    for _ in 0..STEPS {
        s.step(TIME / STEPS as f64);
    }
    check("free surface", &s.m, s.turbulence.as_ref().unwrap());
}

#[test]
fn the_two_fluid_solver_lets_the_turbulence_die_out_at_its_own_rate() {
    let pair = Pair {
        drag: DragLaw::SchillerNaumann,
        lift: LiftModel::None,
        virtual_mass: 0.5,
        dispersion: TurbulentDispersion::None,
        lubrication: WallLubrication::None,
        diameter: 1e-3,
        rho_c: 1000.0,
        mu_c: 1000.0 * NU,
        rho_d: 1.2,
        mu_d: 1.8e-5,
        fluid: true,
        surface_tension: 0.07,
        gravity: 0.0,
        packing: 1.0,
        kind: PairKind::BubblesInLiquid,
    };
    let m = box_of_water();
    let wall = |name: &str| if name == "floor" { TurbBc::Wall } else { TurbBc::ZeroGradient };
    let kinds: Vec<TurbBc> = m.mesh.patches().iter().map(|p| wall(&p.name)).collect();
    let t = Turbulence::new(&m, Model::KOmegaSst, WallTreatment::LowYPlus, &kinds, START, NU).unwrap();
    let mut bcs = vec![("floor".to_string(), PatchBc::Wall)];
    bcs.extend(SIDES.map(|side| (side.to_string(), PatchBc::Slip)));
    // no bubbles
    let alpha = vec![0.0; m.n_cells()];
    let mut s = TwoFluid::new(m, &bcs, eulerian::Settings::new(pair, [0.0; 3]), alpha, &|_| [0.0; 3], Some(t)).unwrap();
    for _ in 0..STEPS {
        s.step(TIME / STEPS as f64).unwrap();
    }
    check("two fluids", &s.m, s.turbulence.as_ref().unwrap());
}
