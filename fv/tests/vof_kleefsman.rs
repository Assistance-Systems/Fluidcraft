// SPDX-License-Identifier: AGPL-3.0-or-later
//! 3D dam break against a box, the MARIN experiment of Kleefsman et al. (2005) (validation case
//! `vof-kleefsman-dambreak`, SPHERIC test 2). The tank, door and box are built by
//! `fv/examples/dambreak_box.rs`; this test runs it on the 80 mm grid to 0.7 s and compares the
//! arrival of the water at the probes H2 and H4 and the first pressure peaks with the measurements
//! in `validation/vof-kleefsman-dambreak/reference.csv` (Pa and m, 1 kHz).
//!
//! A second test has the same dam break in two dimensions and shows what the thin layer of water that the floor slows down does in front of the box.
//!
//! `cargo test -p fluidcraft-fv --release --test vof_kleefsman -- --nocapture`

#![allow(dead_code)]

#[path = "common/box_in_a_tank.rs"]
mod box_in_a_tank;
#[path = "../examples/dambreak_box.rs"]
mod dambreak_box;

use fluidcraft_fv::turbulence::{Inflow, Model, WallTreatment};
use std::path::PathBuf;

/// Columns of a CSV by name.
fn read(path: &std::path::Path) -> Vec<(String, Vec<f64>)> {
    let text = std::fs::read_to_string(path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    let mut lines = text.lines().filter(|l| !l.starts_with('#'));
    let names: Vec<String> = lines.next().unwrap().split(',').map(str::to_string).collect();
    let mut cols = vec![Vec::new(); names.len()];
    for l in lines {
        for (c, v) in cols.iter_mut().zip(l.split(',')) {
            c.push(v.parse::<f64>().unwrap());
        }
    }
    names.into_iter().zip(cols).collect()
}

fn col<'a>(t: &'a [(String, Vec<f64>)], n: &str) -> &'a [f64] {
    &t.iter()
        .find(|(k, _)| k == n)
        .unwrap_or_else(|| panic!("no column {n}"))
        .1
}

/// First time the series is above `limit` (or below it, when `below`).
fn crossing(t: &[f64], y: &[f64], limit: f64, below: bool) -> f64 {
    let i = y
        .iter()
        .position(|&v| if below { v < limit } else { v > limit })
        .expect("never crosses");
    t[i]
}

/// Peak of the running mean over `w` seconds, for t < `t_max`.
fn peak(t: &[f64], y: &[f64], w: f64, t_max: f64) -> f64 {
    let mut best = f64::MIN;
    for i in 0..t.len() {
        if t[i] > t_max {
            break;
        }
        let (mut s, mut n) = (0.0, 0);
        for j in (0..=i).rev() {
            if t[i] - t[j] > w {
                break;
            }
            s += y[j];
            n += 1;
        }
        best = best.max(s / n as f64);
    }
    best
}

#[test]
fn kleefsman_dambreak_box_80mm() {
    let out = std::env::temp_dir().join("fluidcraft-kleefsman-test");
    let a = dambreak_box::Args {
        h: 0.08,
        t_end: 0.7,
        out: out.clone(),
        noslip: true,
        mesh_only: false,
        gpu: false,
        layers: None,
        floor_only: false,
        sst: false,
    };
    dambreak_box::simulate(&a);
    let sim = read(&out.join("history_h80.0.csv"));
    let exp =
        read(&PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../validation/vof-kleefsman-dambreak/reference.csv"));
    let (ts, te) = (col(&sim, "t"), col(&exp, "t"));

    let t2s = crossing(ts, col(&sim, "H2"), 0.05, false);
    let t2e = crossing(te, col(&exp, "H2"), 0.05, false);
    let t4s = crossing(ts, col(&sim, "H4"), 0.40, true);
    let t4e = crossing(te, col(&exp, "H4"), 0.40, true);
    println!("H2 above 0.05 m: {t2s:.3} s (measured {t2e:.3}); H4 below 0.40 m: {t4s:.3} s (measured {t4e:.3})");
    assert!((t2s - t2e).abs() < 0.03, "front arrival at H2");
    assert!((t4s - t4e).abs() < 0.03, "reservoir level H4");

    let mut ratios = Vec::new();
    for k in ["P1", "P2", "P3", "P4"] {
        let ps = peak(ts, col(&sim, k), 0.02, 0.7); // kPa
        let pe = peak(
            te,
            &col(&exp, k).iter().map(|v| v * 1e-3).collect::<Vec<_>>(),
            0.02,
            0.7,
        );
        println!("{k}: peak {ps:.2} kPa (measured {pe:.2}), ratio {:.2}", ps / pe);
        ratios.push(ps / pe);
    }
    // status partial: these hold today's level on the 80 mm grid, they are not accuracy claims
    assert!(ratios[0] > 0.6 && ratios[0] < 1.0, "P1 peak ratio {}", ratios[0]);
    assert!(ratios[2] > 0.4 && ratios[2] < 0.95, "P3 peak ratio {}", ratios[2]);
    let mass = col(&sim, "mass_error").iter().fold(0.0f64, |m, v| m.max(v.abs()));
    assert!(mass < 1e-9, "water volume changed by {mass}");
}

/// 0.2 s after the first blow the pressure up the front of the box falls off as in still water in the experiment: a pool of slow water stands
/// there, for the floor has slowed down the lowest of the water, and that comes to rest in front of the box while the rest goes over it. Cells of
/// 40 mm have no room for the floor's layer. The stream then turns up along the box, and the pressure falls off more than one and a half times as fast.
/// With thin cells along the floor and the box the pool is there.
#[test]
fn the_floor_makes_a_pool_in_front_of_the_box() {
    let fall = |thin: Option<f64>| -> f64 {
        let mut s = box_in_a_tank::behind_the_door(0.25 * box_in_a_tank::HEIGHT, thin);
        s.enable_turbulence(Model::KOmegaSst, WallTreatment::AllYPlus, Inflow::from_intensity(1.0, 0.01, 1.0, 1e-6), &[]).unwrap();
        let (mut dt, mut sum, mut time) = (1e-4f64, 0.0, 0.0);
        while s.time < 0.7 {
            dt = s.stable_dt(0.5, 0.25, (1.2 * dt).min(1e-3));
            s.settings.alpha_substeps = s.auto_alpha_substeps(dt, 0.25, 8);
            s.step(dt);
            if s.time > 0.6 {
                // between the lowest and the highest of the four sensors
                sum += dt * (box_in_a_tank::pressure_on_the_front(&s, 0.021) - box_in_a_tank::pressure_on_the_front(&s, 0.141));
                time += dt;
            }
        }
        sum / time
    };
    let still = 998.2 * 9.81 * 0.12;
    let (plain, layers) = (fall(None) / still, fall(Some(4e-3)) / still);
    println!("from 21 to 141 mm up the front of the box the pressure falls by {plain:.2} times what it does in still water, with 4 mm cells along the walls by {layers:.2}");
    assert!(plain > 1.4, "{plain:.3} times still water without thin cells");
    assert!(layers < 1.0, "{layers:.3} times still water with thin cells");
}
