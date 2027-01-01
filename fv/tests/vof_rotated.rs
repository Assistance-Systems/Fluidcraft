// SPDX-License-Identifier: AGPL-3.0-or-later
//! Still water on a rotated mesh (the surface cuts every cell at an angle, as on a lifeboat
//! mesh that pitches with the boat) and a standing wave, for both forms of gravity.
//!
//! * Rotated tank: with the water spread over its cell a level surface through oblique cells is
//!   not in balance and drives air currents of about 0.7 m/s at 0.4 rad; with the water level in its
//!   cell ([`Settings::level_gravity`], the default) it stays at round-off.
//! * Standing wave (2 m long, 0.5 m deep, 2 cm amplitude, 1.2 cells from trough to crest): with either
//!   it must have the period of linear theory, 1.182 s, and with the level water keep its height.
//!
//! `cargo test -p fluidcraft-fv --release --test vof_rotated -- --nocapture` prints the numbers.

use fluidcraft_fv::vof::inter::Settings;
use fluidcraft_fv::vof::{FreeSurfaceBc, TwoPhase};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::PatchKind;

/// Largest speed over 50 steps of 0.01 s in a 1 m square tank of `n`² cells rotated by
/// `angle`, calm water to y = 0 (exact fill), closed walls.
fn rotated(n: usize, angle: f64, level_gravity: bool) -> (f64, f64) {
    let h = 1.0 / n as f64;
    let mut mesh = BlockMesh::new_2d(n, n, [-0.5, -0.5], [0.5, 0.5], h)
        .side(0, "walls", PatchKind::Wall)
        .side(1, "walls", PatchKind::Wall)
        .side(2, "walls", PatchKind::Wall)
        .side(3, "walls", PatchKind::Wall)
        .build()
        .unwrap();
    let (c, s) = (angle.cos(), angle.sin());
    let pts: Vec<[f64; 3]> = mesh
        .points()
        .iter()
        .map(|p| [c * p[0] - s * p[1], s * p[0] + c * p[1], p[2]])
        .collect();
    mesh.set_points(pts);
    let settings = Settings {
        level_gravity,
        ..Default::default()
    };
    let mut t = TwoPhase::new(FvMesh::new(mesh), &[("walls", FreeSurfaceBc::Wall([0.0; 3]))], settings).unwrap();
    t.set_calm_water(0.0);
    let mut umax = 0.0f64;
    for _ in 0..50 {
        umax = umax.max(t.step(0.01).max_speed);
    }
    (umax, t.mass_error())
}

#[test]
fn still_water_on_a_rotated_mesh() {
    for angle in [0.0, 0.4, std::f64::consts::FRAC_PI_4] {
        let (mix, _) = rotated(24, angle, false);
        let (lvl, e) = rotated(24, angle, true);
        println!(
            "tank rotated {angle:.3} rad: max |u| {lvl:.2e} m/s, with the water spread over its cell {mix:.2e} m/s"
        );
        assert!(lvl < 1e-6, "spurious currents {lvl} m/s at {angle} rad");
        assert!(e.abs() < 1e-12, "water volume error {e}");
    }
}

/// Period (mean between up-crossings at the left wall) and the crest heights there.
fn standing_wave(level_gravity: bool) -> (f64, Vec<f64>) {
    let (nx, ny, len, hgt, still, amp) = (40, 24, 2.0, 0.8, 0.5, 0.02);
    let dx = len / nx as f64;
    let mesh = BlockMesh::new_2d(nx, ny, [0.0, 0.0], [len, hgt], dx)
        .side(0, "ends", PatchKind::Wall)
        .side(1, "ends", PatchKind::Wall)
        .side(2, "floor", PatchKind::Wall)
        .side(3, "floor", PatchKind::Wall)
        .build()
        .unwrap();
    // ALPHA_SUBSTEPS=N (with FLOW_CO, MAX_DT): alpha sub-stepping at a larger flow Courant number
    let n_sub: usize = std::env::var("ALPHA_SUBSTEPS").ok().and_then(|v| v.parse().ok()).unwrap_or(1);
    let flow_co: f64 = std::env::var("FLOW_CO").ok().and_then(|v| v.parse().ok()).unwrap_or(0.5);
    let max_dt: f64 = std::env::var("MAX_DT").ok().and_then(|v| v.parse().ok()).unwrap_or(0.005);
    let settings = Settings {
        level_gravity,
        alpha_substeps: n_sub,
        ..Default::default()
    };
    let bcs = [("ends", FreeSurfaceBc::Slip), ("floor", FreeSurfaceBc::Slip)];
    let mut s = TwoPhase::new(FvMesh::new(mesh), &bcs, settings).unwrap();
    let k = std::f64::consts::PI / 1.0; // wavelength 2 m
    s.set_water(|x| x[1] < still + amp * (k * x[0]).cos());
    let cc = s.m.mesh.cell_centres().to_vec();
    let vol = s.m.mesh.cell_volumes().to_vec();
    let elevation = |s: &TwoPhase| {
        let (mut w, mut v) = (0.0, 0.0);
        for c in 0..cc.len() {
            if cc[c][0] < dx {
                w += s.alpha.cells[c] * vol[c];
                v += vol[c];
            }
        }
        w / v * hgt - still
    };
    let (mut t, mut dt, mut steps) = (0.0, 1e-3_f64, 0usize);
    let (mut ups, mut crests) = (Vec::new(), Vec::new());
    let (mut e0, mut e1) = (elevation(&s), elevation(&s));
    while t < 3.6 {
        dt = s.stable_dt(flow_co, 0.25 * n_sub as f64, (dt * 1.2).min(max_dt));
        s.step(dt);
        t += dt;
        steps += 1;
        let e = elevation(&s);
        if e1 < 0.0 && e >= 0.0 {
            ups.push(t);
        }
        if e1 > e0 && e1 > e && e1 > 0.5 * amp {
            crests.push(e1);
        }
        (e0, e1) = (e1, e);
    }
    let period = (ups[ups.len() - 1] - ups[0]) / (ups.len() - 1) as f64;
    println!("standing wave: {steps} steps, {n_sub} alpha sub-steps, mass error {:.1e}", s.mass_error());
    (period, crests)
}

#[test]
fn standing_wave_keeps_its_period() {
    let w2 = 9.81 * std::f64::consts::PI * (std::f64::consts::PI * 0.5).tanh();
    let theory = 2.0 * std::f64::consts::PI / w2.sqrt();
    let (tm, cm) = standing_wave(false);
    let (tl, cl) = standing_wave(true);
    println!("standing wave: period theory {theory:.3} s, computed {tl:.3} s, with the water spread over its cell {tm:.3} s");
    println!("  crests {cl:.4?}, spread {cm:.4?}");
    // −0.6 % and +0.4 % on these cells
    assert!((tl / theory - 1.0).abs() < 0.015, "period {tl} s");
    assert!((tm / theory - 1.0).abs() < 0.02, "period {tm} s with the mixture's weight");
    let last = *cl.last().unwrap();
    assert!(last > 0.85 * 0.02, "the wave decays to {last} m");
}
