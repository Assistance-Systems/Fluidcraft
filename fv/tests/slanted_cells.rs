// SPDX-License-Identifier: AGPL-3.0-or-later
//! A free surface on a mesh whose cells slant. The free-surface solver took the forces along the lines between the
//! centres of the cells for the forces through the faces, so a vortex under water was 8 to 10 % off after a second,
//! half a turn, on cells 11° askew in the mean, on a fine mesh as on a coarse one, and water over a steep ridge with
//! thin wall layers got speeds of 13 to 78 m/s there or was lost.

#[path = "common/crushed.rs"]
mod crushed;
#[path = "common/slanted.rs"]
mod slanted;

use crushed::Stack;
use fluidcraft_fv::vof::inter::Settings;
use fluidcraft_fv::vof::{FreeSurfaceBc, TwoPhase};
use slanted::{basin, fastest_water, off_the_vortex, period, ridge, vortex, wave, WAVY};

/// The time step a user's run takes: a Courant number of 0.5, of 0.25 at the surface, growing by a fifth at most.
fn next_step(s: &TwoPhase, last: f64) -> f64 {
    s.stable_dt(0.5, 0.25, 0.01).min(1.2 * last)
}

#[test]
fn a_vortex_under_water_is_as_exact_as_on_straight_cells() {
    let off = [0.0, WAVY].map(|askew| {
        let mut s = vortex(32, askew, Settings::default());
        for _ in 0..128 {
            s.step(1.0 / 128.0);
        }
        off_the_vortex(&s)
    });
    println!("off the vortex after a second: {:.2e} on straight cells, {:.2e} on slanted ones", off[0], off[1]);
    assert!(off[0] < 4e-3 && off[1] < 4e-3, "{off:?}");
}

#[test]
fn water_at_rest_on_slanted_cells_stays_at_rest() {
    let mut s = basin(24, WAVY, 0.0, Settings::default());
    for step in 1..=60 {
        s.step(0.01);
        let top = s.u.iter().flat_map(|u| &u.cells).fold(0.0, |top: f64, v| top.max(v.abs()));
        assert!(top < 1e-5, "{top:.1e} m/s after {step} steps");
    }
}

#[test]
fn a_standing_wave_on_slanted_cells_keeps_its_time() {
    let mut s = basin(32, WAVY, 0.05, Settings::default());
    let (step, mut last, mut level) = (period() / 400.0, wave(&s), Vec::new());
    while s.time < 0.8 * period() {
        s.step(step);
        let now = wave(&s);
        if now * last < 0.0 {
            level.push((s.time - step * now / (now - last)) / period());
        }
        last = now;
    }
    println!("level after {level:.4?} periods");
    assert!(level.len() == 2 && (level[0] - 0.25).abs() < 0.005 && (level[1] - 0.75).abs() < 0.012, "{level:?}");
}

#[test]
fn water_over_a_steep_ridge_with_thin_layers_keeps_its_speed() {
    for (height, layer, lean) in [(0.25, 1e-4, 0.0), (0.4, 1e-3, -0.5), (0.5, 5e-3, 0.0), (0.5, 1e-3, -0.5), (0.5, 1e-5, 0.5)] {
        let mut s = ridge(height, layer, lean, Settings::default());
        let (mut dt, mut top, mut steps) = (f64::INFINITY, 0.0, 0);
        while s.time < 0.3 {
            dt = next_step(&s, dt);
            s.step(dt);
            steps += 1;
            top = fastest_water(&s).max(top);
            // the highest ridge leaves 0.2 m of the 0.7 m of water: 3.5 m/s over it
            assert!(top < 7.0 && steps < 1000, "{top} m/s after {steps} steps, a ridge of {height} m, layers of {layer} m that lean by {lean}");
        }
        println!("a ridge of {height} m, layers of {layer} m that lean by {lean}: at most {top:.2} m/s in {steps} steps");
    }
}

/// Noise in water between walls dies out, whatever the thin layers are like and however short the step.
#[test]
fn noise_in_a_closed_box_does_not_grow() {
    let shapes = [(1e-4, 0.0, 0.0), (1e-5, 0.0, 0.0), (1e-4, 1.0, 0.3), (1e-5, 1.0, 0.45)];
    for (layer, lean, pushed) in shapes {
        for dt in [3e-7, 1e-5, 1e-3] {
            let walls = ["inlet", "outlet", "floor", "roof"].map(|p| (p, FreeSurfaceBc::Wall([0.0; 3])));
            let m = Stack { layer: Some(layer), lean, bump: 0.2, pushed }.mesh();
            let mut s = TwoPhase::new(m, &walls, Settings { gravity: [0.0; 3], ..Settings::default() }).unwrap();
            s.set_water(|_| true);
            let noise = |a: f64| 2e-3 * (a.sin() * 43_758.545_3).fract();
            s.set_velocity(|[x, y, _]| [noise(91.7 * x + 47.3 * y), noise(47.3 * x - 91.7 * y), 0.0]);
            let energy = |s: &TwoPhase| s.m.mesh.cell_volumes().iter().enumerate().map(|(c, v)| v * s.u.iter().map(|u| u.cells[c].powi(2)).sum::<f64>()).sum::<f64>();
            s.step(dt);
            let first = energy(&s);
            for step in 2..=60 {
                s.step(dt);
                let now = energy(&s) / first;
                assert!(now < 1.02, "layers of {layer} m, lean {lean}, pushed {pushed}, steps of {dt} s: {now:.3} of the first step's energy after {step}");
            }
        }
    }
}
