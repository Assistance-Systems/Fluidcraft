// SPDX-License-Identifier: AGPL-3.0-or-later
//! Thick liquids with a free surface, at the time steps a user's run takes. The pressure correctors bring friction one
//! cell further each, so in a liquid like honey most of it came many steps late: a block 100 mm long that is let go
//! had its front at 125 mm after 0.15 s where 155 mm is right (132 mm in this test, whose steps are cut to end at the
//! times it looks at), and one a hundred times as thick stood still. See `fv/src/vof/inter/friction.rs`.
//!
//! The right numbers are this solver's own with steps of 0.002 to 0.02 ms, a thousand times as short, which leave out next to no
//! friction (on the thin cells 0.02 ms is as short as can be run, and the step is finished there too). They were taken again when
//! the cells beside walls and the faces between water and air got new rules (`fv/src/vof/inter/walls.rs`, `Gain` in
//! `fv/src/vof/inter.rs`).

#[path = "common/thick.rs"]
mod thick;

use fluidcraft_fv::vof::inter::{Phases, Settings};
use fluidcraft_fv::vof::{FreeSurfaceBc, TwoPhase};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::PatchKind;
use std::f64::consts::PI;
use thick::{front, on_the_floor, run, Block, LONGEST};

/// Lets `block` go and looks at its front after 50, 100 and 150 ms, mm: how far it has come must be within `within` of `right`,
/// and its highest speed at most a tenth above `fastest`, m/s.
fn spreads(name: &str, block: Block, right: [f64; 3], within: f64, fastest: f64) -> [f64; 3] {
    let mut s = block.start();
    let mut top: f64 = 0.0;
    let fronts = [0.05, 0.1, 0.15].map(|t| {
        top = top.max(run(&mut s, t, LONGEST));
        front(&s)
    });
    println!("{name}: front at {fronts:.3?} mm, right {right:.3?}, at most {top:.3} m/s");
    for (f, r) in fronts.iter().zip(right) {
        assert!(((f - 100.0) / (r - 100.0) - 1.0).abs() < within, "{name}: {f} mm where {r} is right");
    }
    assert!(top < 1.1 * fastest, "{name}: {top} m/s where {fastest} is right");
    fronts
}

#[test]
fn honey_spreads_as_fast_as_it_should() {
    spreads("honey", Block::of(10.0), [107.897, 130.831, 154.836], 0.12, 0.943);
}

#[test]
fn a_liquid_ten_times_as_thick_spreads_as_fast_as_it_should() {
    let right = [101.658, 104.437, 108.115];
    let flat = spreads("ten times honey", Block::of(100.0), right, 0.1, 0.322);
    // a thin slice between two planes without friction is the same flow
    let slice = spreads("ten times honey in a slice", Block { deep: 5e-4, ..Block::of(100.0) }, right, 0.1, 0.322);
    for (a, b) in flat.iter().zip(slice) {
        assert!((a - b).abs() < 1e-3, "{flat:?} and {slice:?} mm");
    }
}

#[test]
fn a_liquid_a_hundred_times_as_thick_spreads_as_fast_as_it_should() {
    spreads("a hundred times honey", Block::of(1000.0), [100.188, 100.389, 100.598], 0.08, 0.038);
    // cells on the floor 0.1 mm thin
    spreads("on thin cells", Block { grade: 200.0, ..Block::of(1000.0) }, [100.174, 100.370, 100.580], 0.13, 0.023);
}

#[test]
fn a_thick_liquid_slides_on_a_floor_without_friction() {
    spreads("on a slippery floor", Block { slippery: true, ..Block::of(100.0) }, [108.809, 123.069, 137.985], 0.09, 0.381);
    spreads("on thin cells there", Block { grade: 20.0, slippery: true, ..Block::of(1000.0) }, [101.373, 102.833, 104.302], 0.1, 0.038);
}

/// A still liquid stays still in cells ninety times as high as they are wide, under an open side and under air, with steps a thousand times as
/// long as friction takes across them: what little it moves by at the start dies out.
#[test]
fn noise_dies_out_in_a_thick_liquid_in_narrow_cells() {
    const CELLS: [usize; 2] = [120, 5];
    for (top, level) in [(PatchKind::Patch, 1.0), (PatchKind::Wall, 0.5)] {
        let size = [1e-4 * CELLS[0] as f64, 9e-3 * CELLS[1] as f64];
        let open = top == PatchKind::Patch;
        let mesh = BlockMesh::new_2d(CELLS[0], CELLS[1], [0.0; 2], size, 0.01);
        let mesh = mesh.side(0, "left", PatchKind::Wall).side(1, "right", PatchKind::Wall).side(2, "floor", PatchKind::Wall).side(3, "top", top).build().unwrap();
        let still = FreeSurfaceBc::Wall([0.0; 3]);
        let sides = [("left", FreeSurfaceBc::Slip), ("right", FreeSurfaceBc::Slip), ("floor", still.clone()), ("top", if open { FreeSurfaceBc::Atmosphere(0.0) } else { still })];
        let phases = Phases { mu_water: 1.0, ..Phases::water_air() };
        let mut s = TwoPhase::new(FvMesh::new(mesh), &sides, Settings { phases, gravity: [0.0; 3], ..Default::default() }).unwrap();
        s.set_water(|x| x[1] < level * size[1]);
        for i in 0..2 {
            for c in 0..s.m.n_cells() {
                s.u[i].cells[c] = 1e-9 * ((7919 * c + 4729 * i) % 1009) as f64 / 1009.0 - 5e-10;
            }
        }
        for _ in 0..24 {
            s.step(0.01);
        }
        let fastest = (0..s.m.n_cells()).map(|c| s.u[0].cells[c].hypot(s.u[1].cells[c])).fold(0.0, |a, b| if b <= a { a } else { b });
        println!("{}: at most {fastest:.1e} m/s after 24 steps", if open { "under an open side" } else { "under air" });
        assert!(fastest < 1e-10, "{fastest} m/s");
    }
}

/// The pressure on the floor carries the liquid, with long steps as with short ones.
#[test]
fn the_floor_carries_a_thick_liquid() {
    for (mu, at, right) in [(10.0, [0.05, 0.1, 0.15], [0.7980, 1.0477, 1.0286]), (100.0, [0.025, 0.05, 0.075], [0.8058, 0.8521, 0.8689])] {
        let mut s = Block::of(mu).start();
        for (t, right) in at.into_iter().zip(right) {
            run(&mut s, t, LONGEST);
            let share = on_the_floor(&s);
            println!("{mu} Pa·s after {:.0} ms: the floor carries {share:.4} of the weight, right {right:.4}", 1e3 * t);
            assert!((share / right - 1.0).abs() < 0.03, "{share} of the weight where {right} is right");
        }
    }
}

/// Friction takes a vortex of Taylor and Green in a thick liquid at its own rate, exp(−2π²νt/L²), in few steps as in many.
#[test]
fn a_vortex_in_a_thick_liquid_fades_at_its_own_rate_whatever_the_step() {
    const NU: f64 = 0.01;
    let n = 16;
    let sides = ["left", "right", "bottom", "top"];
    let mut block = BlockMesh::new_2d(n, n, [0.0; 2], [1.0; 2], 1.0 / n as f64);
    for (k, side) in sides.into_iter().enumerate() {
        block = block.side(k, side, PatchKind::Wall);
    }
    let mesh = block.build().unwrap();
    let phases = Phases { rho_water: 1000.0, rho_air: 1.0, mu_water: 1000.0 * NU, mu_air: 1e-5 };
    // so slow that the longest step takes it over a tenth of a cell
    let turning = |x: [f64; 3]| [0.01 * (PI * x[0]).sin() * (PI * x[1]).cos(), -0.01 * (PI * x[0]).cos() * (PI * x[1]).sin(), 0.0];
    let end = 1.0 / (2.0 * PI * PI * NU);
    for steps in [12, 25, 50, 100, 200, 400] {
        let mut s =
            TwoPhase::new(FvMesh::new(mesh.clone()), &sides.map(|side| (side, FreeSurfaceBc::Slip)), Settings { phases, gravity: [0.0; 3], ..Settings::default() }).unwrap();
        s.set_water(|_| true);
        s.set_velocity(turning);
        for _ in 0..steps {
            s.step(end / steps as f64);
        }
        // the share of the start's velocity that is left, by projection
        let (mut now, mut then) = (0.0, 0.0);
        for (c, &x) in s.m.mesh.cell_centres().iter().enumerate() {
            for (u, v) in s.u.iter().zip(turning(x)).take(2) {
                now += u.cells[c] * v;
                then += v * v;
            }
        }
        let left = now / then;
        println!("{steps} steps: {left:.5} of the vortex left, right {:.5}", (-1.0f64).exp());
        assert!((left * 1.0f64.exp() - 1.0).abs() < 0.01, "{left} of the vortex left after {steps} steps");
    }
}
