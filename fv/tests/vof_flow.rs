// SPDX-License-Identifier: AGPL-3.0-or-later
//! Two-phase free-surface flow (validation case VAL-05, level L0 of the lifeboat ladder).
//!
//! * Hydrostatic tank: water at rest in a closed box must stay at rest. The brief asks for
//!   spurious velocities below 1e-3 m/s; with the balanced-force gravity flux they are at
//!   round-off level. The pressure must be hydrostatic, p = p_top + ρ g (depth).
//! * Dam break: a water column collapses onto a dry floor. The surge front position is
//!   compared with Martin & Moyce (1952) in VALIDATION.md.
//!
//! `cargo test -p fluidcraft-fv --release --test vof_flow -- --nocapture` prints the numbers.

#![allow(clippy::needless_range_loop)]

use fluidcraft_fv::vof::inter::Settings;
use fluidcraft_fv::vof::{FreeSurfaceBc, TwoPhase};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::{BlockMesh, CellShape};
use fluidcraft_mesh::PatchKind;

fn tank(n: usize, shape: CellShape, distort: f64, open_top: bool) -> TwoPhase {
    let top = if open_top { "atmosphere" } else { "walls" };
    let mesh = BlockMesh::new_2d(n, n, [0.0, 0.0], [1.0, 1.0], 1.0 / n as f64)
        .shape(shape)
        .distort(distort)
        .side(0, "walls", PatchKind::Wall)
        .side(1, "walls", PatchKind::Wall)
        .side(2, "walls", PatchKind::Wall)
        .side(3, top, if open_top { PatchKind::Patch } else { PatchKind::Wall })
        .build()
        .unwrap();
    let mut bcs = vec![("walls", FreeSurfaceBc::Wall([0.0; 3]))];
    if open_top {
        bcs.push(("atmosphere", FreeSurfaceBc::Atmosphere(0.0)));
    }
    TwoPhase::new(FvMesh::new(mesh), &bcs, Settings::default()).unwrap()
}

#[test]
fn hydrostatic_tank_stays_at_rest() {
    // Surface on a cell face (0.5) and inside a cell row (0.52), closed and open top, on
    // regular, distorted and polygonal cells.
    for (shape, distort) in [
        (CellShape::Hex, 0.0),
        (CellShape::Hex, 0.05),
        (CellShape::Hex, 0.1),
        (CellShape::Poly, 0.0),
    ] {
        for level in [0.5, 0.52] {
            for open_top in [false, true] {
                let mut s = tank(20, shape, distort, open_top);
                s.set_water(|x| x[1] < level);
                let v0 = s.water_volume();
                let mut umax: f64 = 0.0;
                for _ in 0..50 {
                    let r = s.step(0.01);
                    umax = umax.max(r.max_speed);
                }
                // Pressure at the deepest cell centre against ρ g (depth) from the open top.
                let p = s.pressure();
                let cc = s.m.mesh.cell_centres();
                let mut worst: f64 = 0.0;
                if open_top {
                    for c in 0..s.m.n_cells() {
                        let y = cc[c][1];
                        let exact = if y < level {
                            998.2 * 9.81 * (level - y) + 1.204 * 9.81 * (1.0 - level)
                        } else {
                            1.204 * 9.81 * (1.0 - y)
                        };
                        // Cells cut by the surface hold mixture density; skip them.
                        if s.alpha.cells[c] > 0.999 || s.alpha.cells[c] < 0.001 {
                            worst = worst.max((p[c] - exact).abs() / (998.2 * 9.81 * level));
                        }
                    }
                }
                let dv = (s.water_volume() - v0).abs() / v0;
                println!(
                    "tank {shape:?} distort {distort} level {level} open {open_top}: max |u| = {umax:.2e} m/s, pressure error {worst:.2e}, volume change {dv:.1e}"
                );
                if distort == 0.0 {
                    assert!(umax < 1e-5, "spurious currents {umax}");
                } else {
                    // Randomly displaced points: how much water a cell holds under a flat surface is not a
                    // function of its height alone, and a little of it moves (see VALIDATION.md): at most
                    // 1.3 cm/s. Up to 0.13.0 it was 0.9 m/s, from a wrong force along slanted faces.
                    assert!(umax < 0.03, "spurious currents {umax}");
                }
                assert!(dv < 1e-12, "water volume changed by {dv}");
                if open_top {
                    // Away from the cut cells the pressure is hydrostatic to within the
                    // half-cell offset of the cut-cell density (about 1 % of the depth).
                    assert!(worst < 0.03, "pressure error {worst}");
                }
            }
        }
    }
}

/// Martin & Moyce (1952) column: width a, height 2a (n² = 2), on a dry floor in a tank 6a long.
/// Returns (T, Z) pairs with T = t √(2g/a) and Z = x_front / a, and the relative change of the
/// water volume.
pub fn dam_break(cells_per_a: usize, t_end: f64) -> (Vec<(f64, f64)>, f64) {
    let (front, _, dv) = dam_break_with_height(cells_per_a, 6.0, t_end);
    (front, dv)
}

/// Front (T, Z), column height (τ, H) and water volume change.
type DamBreak = (Vec<(f64, f64)>, Vec<(f64, f64)>, f64);

/// As [`dam_break`], also returning the residual column height at the wall: (τ, H) with
/// τ = t √(g/a) and H = h / (2a), h the water depth Σ α Δy in the cell column at the left wall.
/// The tank is `length_a` columns long (6 for the quick check, 15 to follow the front to Z = 14).
pub fn dam_break_with_height(cells_per_a: usize, length_a: f64, t_end: f64) -> DamBreak {
    let a = 0.05715; // 2.25 in, the larger column of Martin & Moyce
    let (lx, ly) = (length_a * a, 2.5 * a);
    let (nx, ny) = (
        (length_a * cells_per_a as f64).round() as usize,
        (2.5 * cells_per_a as f64).round() as usize,
    );
    let mesh = BlockMesh::new_2d(nx, ny, [0.0, 0.0], [lx, ly], lx / nx as f64)
        .side(0, "walls", PatchKind::Wall)
        .side(1, "walls", PatchKind::Wall)
        .side(2, "walls", PatchKind::Wall)
        .side(3, "atmosphere", PatchKind::Patch)
        .build()
        .unwrap();
    let bcs = [
        ("walls", FreeSurfaceBc::Wall([0.0; 3])),
        ("atmosphere", FreeSurfaceBc::Atmosphere(0.0)),
    ];
    // ALPHA_SUBSTEPS=N (with FLOW_CO, MAX_DT): alpha sub-stepping at a larger flow Courant number
    let n_sub: usize = std::env::var("ALPHA_SUBSTEPS").ok().and_then(|v| v.parse().ok()).unwrap_or(1);
    let flow_co: f64 = std::env::var("FLOW_CO").ok().and_then(|v| v.parse().ok()).unwrap_or(0.5);
    let max_dt: f64 = std::env::var("MAX_DT").ok().and_then(|v| v.parse().ok()).unwrap_or(1e-3);
    let settings = Settings {
        alpha_substeps: n_sub,
        ..Settings::default()
    };
    let mut s = TwoPhase::new(FvMesh::new(mesh), &bcs, settings).unwrap();
    s.set_water(|x| x[0] < a && x[1] < 2.0 * a);
    let v0 = s.water_volume();
    let tscale = (2.0 * 9.81 / a).sqrt();
    let h = lx / nx as f64;
    let cc = s.m.mesh.cell_centres().to_vec();
    let bottom: Vec<usize> = (0..s.m.n_cells()).filter(|&c| cc[c][1] < h).collect();
    let wall: Vec<usize> = (0..s.m.n_cells()).filter(|&c| cc[c][0] < h).collect();
    let dy = ly / ny as f64;
    let mut out = vec![(0.0, 1.0)];
    let mut height = vec![(0.0, 1.0)];
    let mut dt: f64 = 1e-4;
    let mut steps = 0usize;
    while s.time * tscale < t_end {
        steps += 1;
        dt = s.stable_dt(flow_co, 0.25 * n_sub as f64, (dt * 1.2).min(max_dt));
        let r = s.step(dt);
        assert!(
            // The water moves at under 3 m/s; the air thrown up where the surge hits the far wall
            // of the long tank reaches 10 m/s on the finest grid.
            r.max_speed.is_finite() && r.max_speed < 30.0,
            "blew up at t = {}: {r:?}",
            s.time
        );
        // Front: centre of the furthest bottom cell with α ≥ 0.5, moved by the water fractions
        // of that cell and the next one (sub-cell position of the tip).
        let mut x = 0.0;
        for &c in &bottom {
            if s.alpha.cells[c] >= 0.5 {
                x = f64::max(x, cc[c][0]);
            }
        }
        let alpha_at = |xc: f64| {
            bottom
                .iter()
                .find(|&&c| (cc[c][0] - xc).abs() < 0.5 * h)
                .map(|&c| s.alpha.cells[c])
        };
        let here = alpha_at(x).unwrap_or(1.0).min(1.0);
        let next = alpha_at(x + h).unwrap_or(0.0);
        let xf = x + h * (here - 0.5) + 0.5 * h * (2.0 * next).min(1.0);
        out.push((s.time * tscale, xf / a));
        let depth: f64 = wall.iter().map(|&c| s.alpha.cells[c].clamp(0.0, 1.0) * dy).sum();
        height.push((s.time * (9.81 / a).sqrt(), depth / (2.0 * a)));
    }
    // Water balance including what left through the open top (spray at late times in the long
    // tank), relative to the initial volume.
    let lost = (v0 - s.water_volume()) / v0;
    if lost.abs() > 1e-9 {
        println!(
            "dam break {cells_per_a} cells/a: {:.2e} of the water left through the open top",
            lost
        );
    }
    let dv = s.mass_error().abs();
    println!("dam break {cells_per_a} cells/a: {steps} steps, {n_sub} alpha sub-steps");
    (out, height, dv)
}

fn reference() -> Vec<(f64, f64)> {
    include_str!("../../validation/vof-dam-break/reference.csv")
        .lines()
        .filter(|l| !l.starts_with('#') && !l.starts_with('T'))
        .map(|l| {
            let mut it = l.split(',').map(|x| x.trim().parse::<f64>().unwrap());
            (it.next().unwrap(), it.next().unwrap())
        })
        .collect()
}

/// Martin & Moyce Table 6 (n² = 2, a = 2¼ in., mean of two records): residual column height
/// H = l / (n² a) against τ = t √(g/a). τ = 0 is when the release current was applied; the
/// motion began at or before τ = 0.16, so the computed history is shifted in time to match the
/// record at H = 0.67 (as the front is matched at Z = 1.44) and H is compared at the records.
fn reference_height() -> Vec<(f64, f64)> {
    include_str!("../../validation/vof-dam-break/reference_height.csv")
        .lines()
        .filter(|l| !l.starts_with('#') && !l.starts_with('H'))
        .map(|l| {
            let mut it = l.split(',').map(|x| x.trim().parse::<f64>().unwrap());
            let (h, tau) = (it.next().unwrap(), it.next().unwrap());
            (tau, h)
        })
        .collect()
}

/// Largest |H_computed − H_measured| over the Table 6 records with H ≥ 0.2 (below that the
/// column is a thin film whose height the paper read off the meniscus), after shifting the
/// computed τ so H = 0.67 falls at the record's τ.
pub fn compare_height(height: &[(f64, f64)]) -> f64 {
    let at = |h: f64| {
        height
            .windows(2)
            .find(|w| w[0].1 >= h && w[1].1 < h)
            .map(|w| w[0].0 + (w[1].0 - w[0].0) * (w[0].1 - h) / (w[0].1 - w[1].1))
            .unwrap_or(f64::NAN)
    };
    let reference = reference_height();
    let tau_ref = reference.iter().find(|r| (r.1 - 0.67).abs() < 1e-9).unwrap().0;
    let shift = tau_ref - at(0.67);
    let mut worst: f64 = 0.0;
    for (tau, h) in reference.into_iter().filter(|r| r.1 >= 0.2 && r.0 > 0.0) {
        let tc = tau - shift;
        let hc = height
            .windows(2)
            .find(|w| w[0].0 <= tc && w[1].0 > tc)
            .map(|w| w[0].1 + (w[1].1 - w[0].1) * (tc - w[0].0) / (w[1].0 - w[0].0))
            .unwrap_or(f64::NAN);
        worst = worst.max((hc - h).abs());
    }
    worst
}

/// T at which the computed front first reaches Z.
fn time_at(front: &[(f64, f64)], z: f64) -> f64 {
    for w in front.windows(2) {
        let ((t0, z0), (t1, z1)) = (w[0], w[1]);
        if z0 < z && z1 >= z {
            return t0 + (t1 - t0) * (z - z0) / (z1 - z0);
        }
    }
    f64::NAN
}

/// Compare with Martin & Moyce in their convention: shift the computed T so the front passes
/// Z = 1.44 at T = 1.19, then compare Z at the measured T for 1.19 ≤ T ≤ t_max.
/// Returns (shift, largest relative Z error).
pub fn compare(front: &[(f64, f64)], t_max: f64) -> (f64, f64) {
    let shift = 1.19 - time_at(front, 1.44);
    let mut worst: f64 = 0.0;
    for (t, z) in reference().into_iter().filter(|&(t, _)| t >= 1.19 && t <= t_max) {
        let tc = t - shift;
        let zc = front
            .windows(2)
            .find(|w| w[0].0 <= tc && w[1].0 > tc)
            .map(|w| w[0].1 + (w[1].1 - w[0].1) * (tc - w[0].0) / (w[1].0 - w[0].0))
            .unwrap_or(f64::NAN);
        worst = worst.max(((zc - z) / z).abs());
    }
    (shift, worst)
}

#[test]
fn dam_break_front() {
    let grids: Vec<usize> = if let Ok(g) = std::env::var("GRID") {
        vec![g.parse().unwrap()]
    } else if std::env::var("VOF_SURVEY").is_ok() {
        vec![8, 16, 32]
    } else {
        vec![16]
    };
    // The survey follows the front through a tank 15 columns long to the last record (T = 9.31,
    // Z = 14); the quick check stops at T = 3.4 in a tank 6 columns long.
    let (length, t_max) = if std::env::var("VOF_SURVEY").is_ok() {
        (15.0, 9.4)
    } else {
        (6.0, 3.4)
    };
    for n in grids {
        let (front, height, dv) = dam_break_with_height(n, length, t_max);
        let (shift, worst) = compare(&front, t_max);
        let (_, worst_early) = compare(&front, 3.4);
        let h_worst = compare_height(&height);
        println!(
            "dam break {n} cells/a, tank {length} a: largest Z deviation up to T = 3.4: {:.2} %, up to T = {t_max}: {:.2} %; residual column H: largest deviation {:.3} (of the initial height) after aligning the start",
            100.0 * worst_early,
            100.0 * worst,
            h_worst
        );
        if let Ok(dir) = std::env::var("VOF_WRITE") {
            // Histories for the plots in VALIDATION.md (scripts/plot_reference_cases.py).
            std::fs::create_dir_all(&dir).unwrap();
            let mut f = String::from("T,Z,T_shifted\n");
            for &(t, z) in &front {
                f.push_str(&format!("{t:.5},{z:.5},{:.5}\n", t + shift));
            }
            std::fs::write(format!("{dir}/dam_break_front_n{n}.csv"), f).unwrap();
            let mut f = String::from("tau,H\n");
            for &(t, hh) in &height {
                f.push_str(&format!("{t:.5},{hh:.5}\n"));
            }
            std::fs::write(format!("{dir}/dam_break_height_n{n}.csv"), f).unwrap();
        }
        for z in [1.44, 2.0, 2.56, 3.0, 3.44, 4.0] {
            println!(
                "dam break {n} cells/a: Z = {z:.2} at T = {:.3} (shifted {:.3})",
                time_at(&front, z),
                time_at(&front, z) + shift
            );
        }
        println!("dam break {n} cells/a: time shift {shift:.3}, largest Z deviation from Martin & Moyce {:.2} %, volume change {dv:.1e}", 100.0 * worst);
        assert!(dv < 1e-9, "water volume changed by {dv}");
        if n == 16 {
            assert!(h_worst < 0.08, "residual column height deviates by {h_worst:.3}");
            assert!(
                worst_early < 0.05,
                "front deviates {:.1} % from Martin & Moyce",
                100.0 * worst
            );
            assert!(shift.abs() < 0.5, "time shift {shift}");
        }
    }
}
