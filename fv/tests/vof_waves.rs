// SPDX-License-Identifier: AGPL-3.0-or-later
//! Numerical wave tank (validation case vof-wave-tank): regular waves made at one end by a
//! wave boundary and a forcing zone, absorbed at the other end by a forcing zone towards calm
//! water. Checks that the waves arrive with the right height and phase, that little comes back
//! from the absorbing end, and that the water volume balance closes.
//!
//! `cargo test -p fluidcraft-fv --release --test vof_waves -- --nocapture`

use fluidcraft_fv::vof::inter::Settings;
use fluidcraft_fv::vof::{ForcingTarget, ForcingZone, FreeSurfaceBc, TwoPhase, WaveProbe};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::PatchKind;
use fluidcraft_waves::{CurrentCriterion, Ramp, RegularWave, Theory, Wave, WaveField};
use std::sync::Arc;

fn env(k: &str, d: f64) -> f64 {
    std::env::var(k).map(|v| v.parse().unwrap()).unwrap_or(d)
}

/// Heights of the horizontal grid lines: `dy` in a band of ± `band` about the still water level
/// `d`, growing by `ratio` per cell towards the floor (0) and the top.
fn column(d: f64, top: f64, dy: f64, band: f64, ratio: f64) -> Vec<f64> {
    let mut ys = vec![d - band];
    let mut h = dy;
    let mut y = d - band;
    while y > 1e-9 {
        h = (h * ratio).min(y);
        y -= h;
        if y < 0.3 * h {
            y = 0.0;
        }
        ys.push(y);
    }
    ys.reverse();
    let mut y = d - band;
    while y < d + band - 1e-9 {
        y += dy;
        ys.push(y);
    }
    let mut h = dy;
    let mut y = *ys.last().unwrap();
    while y < top - 1e-9 {
        h *= ratio;
        y = (y + h).min(top);
        if top - y < 0.3 * h {
            y = top;
        }
        ys.push(y);
    }
    ys
}

struct Tank {
    s: TwoPhase,
    wave: Arc<WaveField>,
    lambda: f64,
}

/// 2D tank: x along the waves, y up. Generation zone of `gen` wave lengths at x = 0, absorption
/// zone of `absorb` wave lengths before the end wall.
#[allow(clippy::too_many_arguments)]
fn tank(
    theory: Theory,
    h: f64,
    t: f64,
    d: f64,
    cells_per_length: f64,
    cells_per_height: f64,
    gen: f64,
    work: f64,
    absorb: f64,
) -> Tank {
    let g = 9.81;
    let w = RegularWave::with_gravity(theory, h, t, d, CurrentCriterion::MassTransport(0.0), g).unwrap();
    let lambda = w.wave_length();
    let crest = w.crest();
    let len = (gen + work + absorb) * lambda;
    let nx = (len / lambda * cells_per_length).round() as usize;
    let dx = len / nx as f64;
    let dy = h / cells_per_height;
    let ys = column(d, d + 2.0 * crest + 0.5 * h, dy, 1.25 * crest, 1.12);
    let ny = ys.len() - 1;
    let mesh = BlockMesh::new_2d(nx, ny, [0.0, 0.0], [len, 1.0], dx)
        .side(0, "inlet", PatchKind::Patch)
        .side(1, "end", PatchKind::Wall)
        .side(2, "floor", PatchKind::Wall)
        .side(3, "atmosphere", PatchKind::Patch)
        .build()
        .unwrap();
    let mut m = FvMesh::new(mesh);
    let pts: Vec<[f64; 3]> = m
        .mesh
        .points()
        .iter()
        .map(|p| [p[0], ys[(p[1] * ny as f64).round() as usize], p[2]])
        .collect();
    m.set_points(pts);
    let omega = w.omega;
    let field = Arc::new(
        WaveField::new(
            Arc::new(w),
            d,
            [0.0, 1.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0; 3],
            Ramp {
                duration: env("RAMP", 0.0) * t,
            },
        )
        .unwrap(),
    );
    let bcs = [
        ("inlet", FreeSurfaceBc::Wave(field.clone())),
        ("end", FreeSurfaceBc::Slip),
        ("floor", FreeSurfaceBc::Slip),
        ("atmosphere", FreeSurfaceBc::Atmosphere(0.0)),
    ];
    let mut settings = Settings {
        convection: match env("CONV", 1.0) as i32 {
            0 => fluidcraft_fv::ops::Convection::Upwind,
            2 => fluidcraft_fv::ops::Convection::Central,
            3 => fluidcraft_fv::ops::Convection::LimitedLinear,
            _ => fluidcraft_fv::ops::Convection::LinearUpwind,
        },
        // The water level in its cell for gravity (default); LG=0 with it spread over the cell.
        level_gravity: env("LG", 1.0) > 0.5,
        correctors: env("NCORR", 3.0) as usize,
        time_scheme: if env("TS", 2.0) > 1.5 {
            fluidcraft_fv::ops::TimeScheme::Bdf2
        } else {
            fluidcraft_fv::ops::TimeScheme::Euler
        },
        ..Default::default()
    };
    if env("HRIC", 0.0) > 0.5 {
        settings.alpha.scheme = fluidcraft_fv::vof::InterfaceScheme::Hric;
    }
    let mut s = TwoPhase::new(m, &bcs, settings).unwrap();
    let strength = env("ZS", 2.0) * omega;
    s.add_forcing_zone(ForcingZone {
        start: [gen * lambda, 0.0, 0.0],
        direction: [-1.0, 0.0, 0.0],
        length: gen * lambda,
        strength,
        target: ForcingTarget::Wave(field.clone()),
    });
    s.add_forcing_zone(ForcingZone {
        start: [len - absorb * lambda, 0.0, 0.0],
        direction: [1.0, 0.0, 0.0],
        length: absorb * lambda,
        strength,
        target: ForcingTarget::Calm { level: d },
    });
    if env("START", 1.0) > 0.5 {
        s.set_wave(&field);
    } else {
        s.set_calm_water(d);
    }
    println!(
        "tank: λ = {lambda:.3} m, {nx} × {ny} = {} cells, dx = {dx:.4} m, dy = {dy:.4} m",
        s.m.n_cells()
    );
    Tank { s, wave: field, lambda }
}

#[test]
fn regular_waves_cross_the_tank_and_are_absorbed() {
    let (h, t, d) = (env("H", 0.04), env("T", 1.0), env("D", 0.5));
    let theory = Theory::Stokes5;
    let (gen, work, absorb) = (env("GEN", 1.0), env("WORK", 2.0), env("ABS", 1.5));
    let mut k = tank(theory, h, t, d, env("NL", 50.0), env("NH", 8.0), gen, work, absorb);
    let lambda = k.lambda;
    // Probes over one wave length in the middle of the working section.
    let x0 = (gen + 0.5 * (work - 1.0)) * lambda;
    let n_probes = 13;
    let probes: Vec<WaveProbe> = (0..n_probes)
        .map(|i| {
            WaveProbe::new(
                &k.s.m,
                [x0 + lambda * i as f64 / (n_probes - 1) as f64, 0.0, 0.0],
                [0.0, 1.0, 0.0],
            )
            .unwrap()
        })
        .collect();
    let periods = env("PERIODS", 8.0);
    let steps_per_period = env("NT", 100.0) as usize;
    let dt = t / steps_per_period as f64;
    let window = 3.0 * t;
    // Envelope along the whole tank, every quarter wave length.
    let len = (gen + work + absorb) * lambda;
    let along: Vec<WaveProbe> = (0..((len / lambda * 4.0) as usize))
        .map(|i| WaveProbe::new(&k.s.m, [(i as f64 + 0.5) * 0.25 * lambda, 0.0, 0.0], [0.0, 1.0, 0.0]).unwrap())
        .collect();
    let mut env_lo = vec![f64::MAX; along.len()];
    let mut env_hi = vec![f64::MIN; along.len()];
    let mut series: Vec<Vec<f64>> = vec![Vec::new(); n_probes];
    let mut exact: Vec<Vec<f64>> = vec![Vec::new(); n_probes];
    let clock = std::time::Instant::now();
    let mut co: f64 = 0.0;
    let mut time = 0.0;
    let mut total = 0;
    let end = periods * t;
    while time < end - 1e-9 {
        // Adaptive step: at most T/NT, flow Courant 0.5, interface Courant 0.25; land on the end.
        let mut h = k.s.stable_dt(env("CO", 0.5), 0.25, dt).min(end - time);
        if end - time - h < 0.1 * h {
            h = end - time;
        }
        let r = k.s.step(h);
        total += 1;
        co = co.max(r.courant);
        time += h;
        if time > end - window - 1e-9 {
            for (j, pr) in along.iter().enumerate() {
                let e = pr.surface(&k.s) - d;
                env_lo[j] = env_lo[j].min(e);
                env_hi[j] = env_hi[j].max(e);
            }
            for (p, pr) in probes.iter().enumerate() {
                series[p].push(pr.surface(&k.s) - d);
                exact[p].push(k.wave.surface(pr.point, time) - d);
            }
        }
    }
    let secs = clock.elapsed().as_secs_f64();
    let env: Vec<String> = env_lo
        .iter()
        .zip(&env_hi)
        .map(|(a, b)| format!("{:.2}", (b - a) / h))
        .collect();
    println!("H/H_target every λ/4 from the inlet: {}", env.join(" "));
    let heights: Vec<f64> = series
        .iter()
        .map(|s| s.iter().cloned().fold(f64::MIN, f64::max) - s.iter().cloned().fold(f64::MAX, f64::min))
        .collect();
    let hmax = heights.iter().cloned().fold(f64::MIN, f64::max);
    let hmin = heights.iter().cloned().fold(f64::MAX, f64::min);
    let hmean = heights.iter().sum::<f64>() / n_probes as f64;
    let kr = (hmax - hmin) / (hmax + hmin);
    let rms: f64 = series
        .iter()
        .zip(&exact)
        .map(|(a, b)| a.iter().zip(b).map(|(x, y)| (x - y).powi(2)).sum::<f64>() / a.len() as f64)
        .sum::<f64>()
        / n_probes as f64;
    let rms = rms.sqrt() / h;
    println!(
        "{} H={h} T={t} d={d}: {total} steps in {secs:.0} s, max Co {co:.2}; wave height {:.4} m ({:+.1} %), reflection {:.1} %, RMS surface error {:.1} % of H, mass error {:.1e}, zone volume {:.2e} m³",
        theory.label(),
        hmean,
        100.0 * (hmean / h - 1.0),
        100.0 * kr,
        100.0 * rms,
        k.s.mass_error(),
        k.s.zone_volume
    );
    let _ = k.wave.wave.crest();
    assert!(k.s.mass_error().abs() < 1e-9, "volume balance {}", k.s.mass_error());
    // 50 cells per λ, 8 per H: −3.0 %, Kr 0.8 %, RMS 2.3 % (80 and 12: −1.4 %, 0.6 %, 1.2 %).
    assert!((hmean / h - 1.0).abs() < 0.10, "wave height {hmean} vs {h}");
    assert!(kr < 0.05, "reflection {kr}");
    assert!(rms < 0.06, "surface error {rms}");
}
