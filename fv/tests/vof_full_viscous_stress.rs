// SPDX-License-Identifier: AGPL-3.0-or-later
//! The full viscous stress at the interface of the free-surface solver (`Settings::full_viscous_stress`, the case's
//! `full_viscous_stress` setting): the transposed part ∇·(μ (∇u)ᵀ) of the viscous stress, added where the viscosity jumps.
//!
//! The decay of a small standing wave, which the option is for, is in `vof_standing_wave_decay.rs`. Here: the option comes from
//! the case and is off by default, the GPU solver refuses it by name, water at rest stays at rest with it on, and a column of
//! water and of a viscous liquid collapsing on a dry floor (a dam break, the free-surface solver's usual smoke test) stays
//! stable with it on, in the case of water within a few per cent of the run without it.
//!
//! `cargo test --release -p fluidcraft-fv --test vof_full_viscous_stress -- --nocapture` prints the numbers.
#![allow(clippy::needless_range_loop)]

use fluidcraft_case::setup::templates::{free_fall_lifeboat, Lifeboat};
use fluidcraft_fv::vof::case::free_surface_run;
use fluidcraft_fv::vof::inter::{Phases, Settings};
use fluidcraft_fv::vof::{FreeSurfaceBc, TwoPhase};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::PatchKind;

const G: f64 = 9.81;

fn tank(n: usize, settings: Settings) -> TwoPhase {
    let mesh = BlockMesh::new_2d(n, n, [0.0, 0.0], [1.0, 1.0], 1.0 / n as f64)
        .side(0, "walls", PatchKind::Wall)
        .side(1, "walls", PatchKind::Wall)
        .side(2, "walls", PatchKind::Wall)
        .side(3, "atmosphere", PatchKind::Patch)
        .build()
        .unwrap();
    TwoPhase::new(FvMesh::new(mesh), &[("walls", FreeSurfaceBc::Wall([0.0; 3])), ("atmosphere", FreeSurfaceBc::Atmosphere(0.0))], settings).unwrap()
}

fn full(on: bool) -> Settings {
    Settings { full_viscous_stress: on, ..Default::default() }
}

#[test]
fn the_option_is_off_by_default_and_the_gpu_solver_refuses_it_by_name() {
    assert!(!Settings::default().full_viscous_stress);
    let off = tank(8, full(false));
    let on = tank(8, full(true));
    let named = |s: &TwoPhase| s.gpu_blockers().into_iter().filter(|b| b.contains("full viscous stress")).count();
    assert_eq!(named(&off), 0, "{:?}", off.gpu_blockers());
    assert_eq!(named(&on), 1, "{:?}", on.gpu_blockers());
    // the option is the only difference
    assert_eq!(on.gpu_blockers().len(), off.gpu_blockers().len() + 1);
}

#[test]
fn the_case_setting_reaches_the_solver() {
    let lifeboat = || {
        free_fall_lifeboat(&Lifeboat {
            hull: "hull.stl".into(),
            scale: 1.0,
            mass: 14000.0,
            cg: [0.0, 0.0, 6.0],
            inertia: [2e4, 1e5, 1e5],
            drop_height: 20.0,
            ramp_angle: 35f64.to_radians(),
            slide_length: 6.0,
            water: "Sea water".into(),
            hull_length: None,
        })
    };
    let sea_box = || {
        BlockMesh::new([4, 4, 4], [-20.0, -20.0, -8.0], [20.0, 20.0, 8.0])
            .side(0, "domain/x-", PatchKind::Patch)
            .side(1, "domain/x+", PatchKind::Patch)
            .side(2, "domain/y-", PatchKind::Patch)
            .side(3, "domain/y+", PatchKind::Patch)
            .side(4, "domain/z-", PatchKind::Wall)
            .side(5, "domain/z+", PatchKind::Patch)
            .build()
            .unwrap()
    };
    let setup = lifeboat();
    let (run, _) = free_surface_run(&setup, "Sea", sea_box()).unwrap();
    assert!(!run.solver.settings.full_viscous_stress, "off unless the case asks");
    let mut setup = lifeboat();
    setup.physics.get_mut(0).unwrap().full_viscous_stress = true;
    let (run, _) = free_surface_run(&setup, "Sea", sea_box()).unwrap();
    assert!(run.solver.settings.full_viscous_stress, "the case's setting reaches the solver");
    assert!(run.solver.gpu_blockers().iter().any(|b| b.contains("full viscous stress")));
}

/// Water at rest in a closed tank, a viscous liquid too, stays at rest with the option on: the velocity gradient is zero, so is the term.
#[test]
fn a_liquid_at_rest_stays_at_rest_with_the_option_on() {
    for mu in [1.0e-3, 1.0] {
        for level in [0.5, 0.52] {
            let phases = Phases { mu_water: mu, ..Settings::default().phases };
            let mut s = tank(20, Settings { phases, full_viscous_stress: true, ..Default::default() });
            s.set_water(|x| x[1] < level);
            let v0 = s.water_volume();
            let mut umax: f64 = 0.0;
            for _ in 0..50 {
                umax = umax.max(s.step(0.01).max_speed);
            }
            let dv = (s.water_volume() - v0).abs() / v0;
            println!("liquid of {mu} Pa s at rest, level {level}, option on: max |u| = {umax:.2e} m/s, volume change {dv:.1e}");
            assert!(umax < 1e-5, "spurious currents {umax}");
            assert!(dv < 1e-12, "water volume changed by {dv}");
        }
    }
}

/// What a dam break gives: the position of the front at the floor (m), the largest speed over the run (m/s) and the change of the water volume.
struct Collapse {
    front: f64,
    /// The largest speed of the mixture over the run, and of the cells more than half liquid
    speed: f64,
    liquid_speed: f64,
    volume: f64,
}

/// A column of liquid of width a and height 2a on a dry floor in a tank 6a long and 2.5a high (Martin and Moyce 1952, the larger column:
/// a = 2.25 in) with `n` cells per a, collapsing for `t_end` seconds; `mu` the liquid's dynamic viscosity.
fn dam_break(n: usize, mu: f64, rho: f64, on: bool, t_end: f64) -> Collapse {
    let a = 0.05715;
    let (lx, ly) = (6.0 * a, 2.5 * a);
    let (nx, ny) = (6 * n, (2.5 * n as f64).round() as usize);
    let dx = lx / nx as f64;
    let mesh = BlockMesh::new_2d(nx, ny, [0.0, 0.0], [lx, ly], dx)
        .side(0, "walls", PatchKind::Wall)
        .side(1, "walls", PatchKind::Wall)
        .side(2, "walls", PatchKind::Wall)
        .side(3, "atmosphere", PatchKind::Patch)
        .build()
        .unwrap();
    let settings = Settings { phases: Phases { rho_water: rho, mu_water: mu, ..Settings::default().phases }, full_viscous_stress: on, ..Default::default() };
    let mut s = TwoPhase::new(FvMesh::new(mesh), &[("walls", FreeSurfaceBc::Wall([0.0; 3])), ("atmosphere", FreeSurfaceBc::Atmosphere(0.0))], settings).unwrap();
    s.set_water(|x| x[0] < a && x[1] < 2.0 * a);
    let v0 = s.water_volume();
    let (mut t, mut dt, mut speed, mut liquid_speed) = (0.0, 1e-4_f64, 0.0_f64, 0.0_f64);
    while t < t_end {
        dt = s.stable_dt(0.5, 0.25, (dt * 1.2).min(2e-3));
        speed = speed.max(s.step(dt).max_speed);
        t += dt;
        for c in 0..s.m.n_cells() {
            if s.alpha.cells[c] > 0.5 {
                liquid_speed = liquid_speed.max(s.u[0].cells[c].hypot(s.u[1].cells[c]));
            }
        }
    }
    let cc = s.m.mesh.cell_centres();
    // the front: the farthest cell of the floor row that is more than half liquid
    let front = (0..cc.len()).filter(|&c| cc[c][1] < dx && s.alpha.cells[c] > 0.5).map(|c| cc[c][0] + 0.5 * dx).fold(0.0, f64::max);
    for i in 0..2 {
        assert!(s.u[i].cells.iter().all(|v| v.is_finite()), "the velocity is not finite");
    }
    Collapse { front, speed, liquid_speed, volume: (s.water_volume() - v0).abs() / v0 }
}

/// Water (ρ = 998.2, μ = 1.0e-3 Pa s): the collapse to T = t √(2g/a) = 3.4 stays stable with the option on, and the front is where it is
/// without it (water's viscosity is small next to inertia here, so the term is too).
#[test]
fn a_water_dam_break_is_stable_with_the_option_on_and_gives_the_front_of_the_run_without() {
    let t_end = 3.4 / (2.0 * G / 0.05715_f64).sqrt();
    let off = dam_break(16, 1.0e-3, 998.2, false, t_end);
    let on = dam_break(16, 1.0e-3, 998.2, true, t_end);
    println!(
        "water dam break, 16 cells per a, T = 3.4: front {:.4} m without the option, {:.4} m with it ({:+.2} %); largest speed of the liquid {:.3} and {:.3} m/s, of the mixture {:.3} and {:.3} m/s; volume change {:.1e} and {:.1e}",
        off.front,
        on.front,
        100.0 * (on.front / off.front - 1.0),
        off.liquid_speed,
        on.liquid_speed,
        off.speed,
        on.speed,
        off.volume,
        on.volume
    );
    assert!(on.volume < 1e-9 && off.volume < 1e-9);
    assert!(on.liquid_speed < 3.0, "the largest speed of the liquid is {} m/s (the front runs at about 2 √(g 2a) = 2.1 m/s at most)", on.liquid_speed);
    assert!((on.front / off.front - 1.0).abs() < 0.03, "the front moved by {:+.2} % with the option", 100.0 * (on.front / off.front - 1.0));
}

/// A viscous liquid (glycerol-like: ρ = 1260, μ = 1.0 Pa s, 1000 times water's viscosity, so a viscosity ratio of 5.5e4 at the interface): the
/// collapse is slower than water's, both with and without the option, and with it stays stable (the explicit term at the large ratio of
/// viscosities) with a front close to the run without it.
#[test]
fn a_viscous_dam_break_is_stable_with_the_option_on() {
    let t_end = 3.4 / (2.0 * G / 0.05715_f64).sqrt();
    let water = dam_break(16, 1.0e-3, 998.2, true, t_end);
    let off = dam_break(16, 1.0, 1260.0, false, t_end);
    let on = dam_break(16, 1.0, 1260.0, true, t_end);
    println!(
        "viscous dam break (1 Pa s), 16 cells per a, T = 3.4: front {:.4} m without the option, {:.4} m with it ({:+.2} %), water's {:.4} m; largest speed of the liquid {:.3} and {:.3} m/s, of the mixture {:.3} and {:.3} m/s; volume change {:.1e} and {:.1e}",
        off.front,
        on.front,
        100.0 * (on.front / off.front - 1.0),
        water.front,
        off.liquid_speed,
        on.liquid_speed,
        off.speed,
        on.speed,
        off.volume,
        on.volume
    );
    assert!(on.volume < 1e-9);
    assert!(on.liquid_speed < 3.0, "the largest speed of the liquid is {} m/s", on.liquid_speed);
    assert!(on.front < water.front, "the viscous liquid ran as far as water: {} against {}", on.front, water.front);
    // the viscous stress at the free surface of a spreading column is a small part of the drag of its floor and walls
    assert!((on.front / off.front - 1.0).abs() < 0.10, "the front moved by {:+.2} % with the option", 100.0 * (on.front / off.front - 1.0));
}
