// SPDX-License-Identifier: AGPL-3.0-or-later
//! Free-surface boundary conditions and start-up (FV-15, validation case vof-boundaries).
//!
//! * Hydrostatic outlet at the tank's own level: calm water stays calm.
//! * Hydrostatic outlet below / above the tank's level: water drains out / flows in until the
//!   level inside matches the level outside, with the water volume balance closed.
//! * Damping zone: a wave pulse running down a channel towards a wall comes back much weaker
//!   when the end of the channel is a damping zone.
//!
//! `cargo test -p fluidcraft-fv --release --test vof_boundaries -- --nocapture`

#![allow(clippy::needless_range_loop)]

use fluidcraft_fv::vof::inter::Settings;
use fluidcraft_fv::vof::{init, DampingZone, FreeSurfaceBc, TwoPhase};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::{BlockMesh, CellShape};
use fluidcraft_mesh::PatchKind;

/// 1 m × 1 m tank, wall on the left and bottom, open top, the right side a hydrostatic
/// outlet at `outside` m.
fn basin(n: usize, outside: f64) -> TwoPhase {
    let mesh = BlockMesh::new_2d(n, n, [0.0, 0.0], [1.0, 1.0], 1.0 / n as f64)
        .side(0, "walls", PatchKind::Wall)
        .side(1, "outlet", PatchKind::Patch)
        .side(2, "walls", PatchKind::Wall)
        .side(3, "atmosphere", PatchKind::Patch)
        .build()
        .unwrap();
    let bcs = [
        ("walls", FreeSurfaceBc::Wall([0.0; 3])),
        ("atmosphere", FreeSurfaceBc::Atmosphere(0.0)),
        (
            "outlet",
            FreeSurfaceBc::HydrostaticOutlet {
                pressure: 0.0,
                level: outside,
            },
        ),
    ];
    TwoPhase::new(FvMesh::new(mesh), &bcs, Settings::default()).unwrap()
}

/// Water depth that the mean pressure on the floor stands for, p/(ρ_w g) at the floor. This is
/// what balances the outside: filling through the outlet pours in over the basin's surface
/// and mixes some air into the water, which VOF (one velocity for both phases) keeps in the
/// basin for a long time, so the water volume alone reads a few centimetres low.
fn pressure_depth(s: &TwoPhase) -> f64 {
    let cc = s.m.mesh.cell_centres();
    let vol = s.m.mesh.cell_volumes();
    let g = 9.81;
    let (mut sum, mut w) = (0.0, 0.0);
    for c in 0..s.m.n_cells() {
        if cc[c][1] < 0.05 {
            // p = p_rgh + ρ g·x at the centre, plus ρ g h of the cell down to the floor (y = 0):
            // p_rgh itself.
            let p = s.p_rgh.cells[c];
            sum += p / (s.settings.phases.rho_water * g) * vol[c];
            w += vol[c];
        }
    }
    sum / w
}

/// Mean water depth from the water volume (2D, unit width and the mesh thickness).
fn depth(s: &TwoPhase, width: f64) -> f64 {
    let b = s.m.mesh.bounds();
    s.water_volume() / (width * (b.1[2] - b.0[2]))
}

#[test]
fn hydrostatic_outlet_at_the_same_level_stays_calm() {
    for level in [0.5, 0.52] {
        let mut s = basin(20, level);
        s.set_calm_water(level);
        let mut umax: f64 = 0.0;
        for _ in 0..50 {
            umax = umax.max(s.step(0.01).max_speed);
        }
        println!(
            "calm basin, level {level}: max |u| = {umax:.2e} m/s, water volume error {:.1e}",
            s.mass_error()
        );
        assert!(umax < 1e-3, "spurious currents {umax} m/s");
        assert!(s.mass_error().abs() < 1e-9);
    }
}

#[test]
fn hydrostatic_outlet_drains_and_fills_to_the_outside_level() {
    for (inside, outside) in [(0.6, 0.4), (0.4, 0.6)] {
        let mut s = basin(20, outside);
        s.set_calm_water(inside);
        // A pressure boundary reflects surface waves, so without damping the basin and the
        // outside level form an undamped manometer (period about 2 s); the damping zone next to
        // the outlet stands in for the sea outside, as in a real set-up.
        s.add_damping_zone(DampingZone {
            start: [0.5, 0.0, 0.0],
            direction: [1.0, 0.0, 0.0],
            length: 0.5,
            strength: env("ZS", 5.0),
        });
        let mut t = 0.0;
        let mut dt: f64 = 1e-3;
        while t < env("TEND", 4.0) {
            dt = s.stable_dt(0.5, 0.25, (dt * 1.2).min(0.01));
            s.step(dt);
            t += dt;
            if std::env::var("VOF_DEBUG").is_ok() && (t * 4.0).fract() < dt * 4.0 {
                println!("  t {t:.2} level {:.4}", depth(&s, 1.0));
            }
        }
        let (h, hv) = (pressure_depth(&s), depth(&s, 1.0));
        println!(
            "basin {inside} m, outside {outside} m: after 4 s depth from the floor pressure {h:.4} m, \
             from the water volume {hv:.4} m, water volume error {:.1e}",
            s.mass_error()
        );
        assert!((h - outside).abs() < 0.02, "level {h}, outside {outside}");
        assert!(s.mass_error().abs() < 1e-9, "volume balance {}", s.mass_error());
    }
}

fn env(k: &str, d: f64) -> f64 {
    std::env::var(k).map(|v| v.parse().unwrap()).unwrap_or(d)
}

/// Surface elevation per column of a 2D channel (Σ α V / column area) about the mean level.
fn elevation(s: &TwoPhase, nx: usize, dx: f64, still: f64) -> Vec<f64> {
    let cc = s.m.mesh.cell_centres();
    let vol = s.m.mesh.cell_volumes();
    let b = s.m.mesh.bounds();
    let t = b.1[2] - b.0[2];
    let mut e = vec![0.0; nx];
    for c in 0..s.m.n_cells() {
        let i = ((cc[c][0] / dx) as usize).min(nx - 1);
        e[i] += s.alpha.cells[c] * vol[c] / (dx * t);
    }
    // About the mean level (the hump adds water), so only the waves count.
    let mean = e.iter().sum::<f64>() / nx as f64;
    let _ = still;
    e.iter().map(|h| h - mean).collect()
}

/// Channel 4 m long, 0.5 m water, a 2 cm Gaussian hump at x = 1 m released at rest. The
/// pulse splits into waves of about 1–2 m length that run to both ends; by t = 4–5 s they
/// have met the far end once or twice. Returns the RMS surface elevation over x < 2.5 m
/// (outside the zone) in that window: with a wall at the end the waves are still there, with a
/// 1.5 m damping zone most have been absorbed (the short, slow waves have not reached it yet).
fn channel(damped: bool) -> f64 {
    let (nx, ny) = (80, 24);
    let (len, hgt, still) = (4.0, 0.8, 0.5);
    let dx = len / nx as f64;
    let mesh = BlockMesh::new_2d(nx, ny, [0.0, 0.0], [len, hgt], dx)
        .side(0, "ends", PatchKind::Wall)
        .side(1, "ends", PatchKind::Wall)
        .side(2, "floor", PatchKind::Wall)
        .side(3, "atmosphere", PatchKind::Patch)
        .build()
        .unwrap();
    let bcs = [
        ("ends", FreeSurfaceBc::Slip),
        ("floor", FreeSurfaceBc::Slip),
        ("atmosphere", FreeSurfaceBc::Atmosphere(0.0)),
    ];
    let mut s = TwoPhase::new(FvMesh::new(mesh), &bcs, Settings::default()).unwrap();
    s.set_water(|x| x[1] < still + 0.02 * (-((x[0] - 1.0) / 0.5).powi(2)).exp());
    if damped {
        s.add_damping_zone(DampingZone {
            start: [4.0 - env("ZL", 1.5), 0.0, 0.0],
            direction: [1.0, 0.0, 0.0],
            length: env("ZL", 1.5),
            strength: env("ZS", 10.0),
        });
    }
    let (mut t, mut dt, mut sum, mut k) = (0.0, 1e-3_f64, 0.0, 0usize);
    while t < 5.0 {
        dt = s.stable_dt(0.5, 0.25, (dt * 1.2).min(0.01));
        s.step(dt);
        t += dt;
        if t > 4.0 {
            let e = elevation(&s, nx, dx, still);
            let n = (2.5 / dx) as usize;
            sum += e[..n].iter().map(|x| x * x).sum::<f64>() / n as f64;
            k += 1;
        }
    }
    assert!(s.mass_error().abs() < 1e-9);
    (sum / k as f64).sqrt()
}

#[test]
fn damping_zone_absorbs_a_wave() {
    let wall = channel(false);
    let beach = channel(true);
    println!(
        "waves left after 4–5 s, RMS elevation for x < 2.5 m: wall {:.2} mm, damping zone {:.2} mm (ratio {:.2})",
        1e3 * wall,
        1e3 * beach,
        beach / wall
    );
    assert!(
        beach < 0.4 * wall,
        "damping zone keeps {:.0} % of the reflection",
        100.0 * beach / wall
    );
}

#[test]
fn calm_water_fill_is_exact_on_any_cells() {
    // A tilted plane through distorted and polygonal 3D-ish cells: the clipped volume must match
    // fine sampling to the sampling error, and the total to round-off.
    for (shape, distort) in [(CellShape::Hex, 0.0), (CellShape::Hex, 0.15), (CellShape::Poly, 0.0)] {
        let mesh = BlockMesh::new_2d(12, 12, [0.0, 0.0], [1.0, 1.0], 0.1)
            .shape(shape)
            .distort(distort)
            .side(0, "walls", PatchKind::Wall)
            .side(1, "walls", PatchKind::Wall)
            .side(2, "walls", PatchKind::Wall)
            .side(3, "walls", PatchKind::Wall)
            .build()
            .unwrap();
        let m = FvMesh::new(mesh);
        let up = [0.28, 0.96, 0.0];
        let level = 0.53;
        let mut exact = fluidcraft_fv::field::ScalarField::uniform(&m, "a", 0.0, fluidcraft_fv::field::Bc::ZeroGradient);
        let mut sampled = exact.clone();
        init::fill_below_plane(&m, &mut exact, up, level);
        init::fill(&m, &mut sampled, 5, |x| x[0] * up[0] + x[1] * up[1] < level);
        let worst = (0..m.n_cells())
            .map(|c| (exact.cells[c] - sampled.cells[c]).abs())
            .fold(0.0, f64::max);
        let vol = m.mesh.cell_volumes();
        let wet: f64 = (0..m.n_cells()).map(|c| exact.cells[c] * vol[c]).sum::<f64>() / 0.1;
        // Area of the unit square below the line 0.28 x + 0.96 y = 0.53.
        let area = (0.53 - 0.14) / 0.96;
        println!("{shape:?} distort {distort}: largest difference to sampling {worst:.1e}, wet area {wet:.12} (exact {area:.12})");
        assert!(worst < 2e-3, "{worst}");
        assert!((wet - area).abs() < 1e-12, "{wet} vs {area}");
    }
}

#[test]
fn preflight_flags_open_sides_without_damping() {
    let rules = |s: &TwoPhase| -> Vec<String> {
        fluidcraft_fv::vof::help::check(s, None, "Water and air")
            .into_iter()
            .map(|i| i.rule)
            .collect()
    };
    let mut s = basin(20, 0.5);
    s.set_calm_water(0.5);
    let r = rules(&s);
    assert!(r.iter().any(|x| x == "vof.outlet.no_damping"), "{r:?}");
    assert!(!r.iter().any(|x| x == "vof.outlet.level_outside"), "{r:?}");
    // A zone two cells long: covered, but too short.
    s.add_damping_zone(DampingZone {
        start: [0.9, 0.0, 0.0],
        direction: [1.0, 0.0, 0.0],
        length: 0.1,
        strength: 5.0,
    });
    let r = rules(&s);
    assert!(!r.iter().any(|x| x == "vof.outlet.no_damping"), "{r:?}");
    assert!(r.iter().any(|x| x == "vof.damping.too_short"), "{r:?}");
    // A sensible zone, and an outside level above the whole side.
    let mut s = basin(20, 1.5);
    s.set_calm_water(0.5);
    s.add_damping_zone(DampingZone {
        start: [0.5, 0.0, 0.0],
        direction: [1.0, 0.0, 0.0],
        length: 0.5,
        strength: 5.0,
    });
    let r = rules(&s);
    assert!(!r.iter().any(|x| x.starts_with("vof.damping")), "{r:?}");
    assert!(r.iter().any(|x| x == "vof.outlet.level_outside"), "{r:?}");
    for (term, _) in [("Open to calm sea", 0), ("Damping zone", 0)] {
        assert!(fluidcraft_fv::vof::help::GLOSSARY.iter().any(|g| g.term == term));
    }
}

/// Damping zone in a towing tank: a full channel with a stream of 1 m/s. Relaxed to rest, the
/// zone brakes the stream and needs a pressure drop of ρ σ̄ U L (about 2.5 kPa here) to push
/// the water through; relaxed to the stream velocity, the stream passes untouched.
#[test]
fn damping_zone_lets_the_stream_through_when_its_target_is_the_stream() {
    let drop = |target: Option<[f64; 3]>| -> f64 {
        let (n, len) = (40, 4.0);
        let mesh = BlockMesh::new_2d(n, 10, [0.0, 0.0], [len, 1.0], 0.1)
            .side(0, "inlet", PatchKind::Patch)
            .side(1, "outlet", PatchKind::Patch)
            .side(2, "slip", PatchKind::Wall)
            .side(3, "slip", PatchKind::Wall)
            .build()
            .unwrap();
        let u = [1.0, 0.0, 0.0];
        let bcs = [
            (
                "inlet",
                FreeSurfaceBc::Inlet {
                    velocity: u,
                    alpha: 1.0,
                },
            ),
            ("slip", FreeSurfaceBc::Slip),
            (
                "outlet",
                FreeSurfaceBc::HydrostaticOutlet {
                    pressure: 0.0,
                    level: 2.0,
                },
            ),
        ];
        let mut s = TwoPhase::new(FvMesh::new(mesh), &bcs, Settings::default()).unwrap();
        s.set_calm_water(2.0);
        s.set_velocity(|_| u);
        s.add_damping_zone(DampingZone {
            start: [len - 1.5, 0.0, 0.0],
            direction: [1.0, 0.0, 0.0],
            length: 1.5,
            strength: 5.0,
        });
        if let Some(t) = target {
            s.set_damping_target(t);
        }
        for _ in 0..20 {
            s.step(0.02);
        }
        let cc = s.m.mesh.cell_centres();
        let mean = |lo: f64, hi: f64| {
            let c: Vec<usize> = (0..s.m.n_cells()).filter(|&c| cc[c][0] > lo && cc[c][0] < hi).collect();
            c.iter().map(|&c| s.p_rgh.cells[c]).sum::<f64>() / c.len() as f64
        };
        mean(0.0, 0.1) - mean(len - 0.1, len)
    };
    let to_rest = drop(None);
    let to_stream = drop(Some([1.0, 0.0, 0.0]));
    println!("pressure drop over the channel: damped to rest {to_rest:.1} Pa, to the stream {to_stream:.1} Pa");
    assert!(to_rest > 1500.0, "{to_rest}");
    assert!(to_stream.abs() < 50.0, "{to_stream}");
}

/// Speeding up a towing tank: the inflow of a full channel ramps up at 0.5 m/s². Without a
/// frame acceleration the stream needs a pressure drop of ρ L a (about 2 kPa over 4 m) to
/// speed up, which in a tank with a free surface is a long wave raised at the inlet; with the
/// frame acceleration the whole channel speeds up together and the pressure stays level.
#[test]
fn frame_acceleration_speeds_the_whole_tank_up_together() {
    let drop = |frame: bool| -> f64 {
        let (n, len, acc) = (40, 4.0, 0.5);
        let mesh = BlockMesh::new_2d(n, 10, [0.0, 0.0], [len, 1.0], 0.1)
            .side(0, "inlet", PatchKind::Patch)
            .side(1, "outlet", PatchKind::Patch)
            .side(2, "slip", PatchKind::Wall)
            .side(3, "slip", PatchKind::Wall)
            .build()
            .unwrap();
        let bcs = [
            (
                "inlet",
                FreeSurfaceBc::Inlet {
                    velocity: [0.0; 3],
                    alpha: 1.0,
                },
            ),
            ("slip", FreeSurfaceBc::Slip),
            (
                "outlet",
                FreeSurfaceBc::HydrostaticOutlet {
                    pressure: 0.0,
                    level: 2.0,
                },
            ),
        ];
        let mut s = TwoPhase::new(FvMesh::new(mesh), &bcs, Settings::default()).unwrap();
        s.set_calm_water(2.0);
        if frame {
            s.set_frame_acceleration([acc, 0.0, 0.0]);
        }
        let dt = 0.02;
        for k in 1..=20 {
            s.set_patch_velocity("inlet", [acc * k as f64 * dt, 0.0, 0.0]);
            s.step(dt);
        }
        let cc = s.m.mesh.cell_centres();
        let mean = |lo: f64, hi: f64| {
            let c: Vec<usize> = (0..s.m.n_cells()).filter(|&c| cc[c][0] > lo && cc[c][0] < hi).collect();
            c.iter().map(|&c| s.p_rgh.cells[c]).sum::<f64>() / c.len() as f64
        };
        mean(0.0, 0.1) - mean(len - 0.1, len)
    };
    let plain = drop(false);
    let framed = drop(true);
    println!("pressure drop while speeding up: inflow only {plain:.1} Pa, with frame acceleration {framed:.1} Pa");
    assert!(plain > 1500.0, "{plain}");
    assert!(framed.abs() < 50.0, "{framed}");
}
