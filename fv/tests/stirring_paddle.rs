// SPDX-License-Identifier: AGPL-3.0-or-later
//! A paddle that stirs thick liquids in a round tank without baffles (validation case `fv-stirred-tank-paddle`), against two formulas made from measurements.
//!
//! Two flat blades on a shaft in the middle of a tank that is as deep as it is wide. Thick liquid takes the power that friction asks for: the power number N_P = P/(ρN³d⁵),
//! with N the turns a second and d the paddle's diameter, goes as one over the Reynolds number Re = ρNd²/μ. In thinner liquid the blades throw it outwards
//! and round the tank, and more power goes into that.
//!
//! One formula is that of Kamei and others (Kagaku Kogaku Ronbunshu 21, 1995, 41-48) for paddles of any size in thick to thin liquids, as printed in table 1 of Y. Kato, Y. Tada,
//! Y. Takeda, Y. Hirai and Y. Nagatsu, "Correlation of Power Consumption for Propeller and Pfaudler Type Impellers", J. Chem. Eng. Japan 42 (2009) 6-9. The other is for the thickest
//! liquids alone, where N_P Re is one number: S. Hiraoka, I. Yamada, N. Doi, H. Takeda, A. Kawai, Y. Usui and R. Ito, "General Correlation Method of Power Consumption in Agitated
//! Vessels" (Nagoya Institute of Technology, 1974), eq. 9, made from what Nagata and others measured with paddles of two blades. For this paddle the first says 36.4 and the second 31.1.
//!
//! Half the tank is run, from one blade to the other, with the cut joined as a rotational periodic pair, in the frame that goes round with the paddle. The blades
//! have no thickness.
//!
//! Tests that take minutes are `#[ignore]`d: `cargo test --release -p fluidcraft-fv --test stirring_paddle -- --ignored --nocapture`.

use fluidcraft_case::setup::Setup;
use fluidcraft_case::solver::{step_coupled, Solver};
use fluidcraft_fv::solver::FvSolver;
use fluidcraft_mesh::block::hex_faces;
use fluidcraft_mesh::build::{build, PatchSpec};
use fluidcraft_mesh::{PatchKind, PolyMesh};
use serde_json::json;
use std::collections::HashMap;
use std::f64::consts::PI;

#[path = "common/turned.rs"]
#[allow(dead_code)]
mod turned;
use turned::{pieces, two_sided};

/// The paddle's diameter, how high its blades are and the shaft's radius (m). The tank is 1 m across and as deep, with the paddle halfway down.
const ACROSS: f64 = 0.5;
const HIGH: f64 = 0.1;
const SHAFT: f64 = 0.03;

/// The power number of a paddle with two upright blades in a tank without baffles: table 1 of Kato and others 2009, with the tank 1 m across and deep.
fn formula(re: f64) -> f64 {
    let (n, d, b) = (2.0f64, ACROSS, HIGH);
    let ln = (1.0 / d).ln();
    let beta = 2.0 * ln / (1.0 / d - d);
    let eta = 0.711 * (0.157 + (n * ln).powf(0.611)) / (n.powf(0.52) * (1.0 - d * d));
    let gamma = (eta * ln / (beta / d).powi(5)).cbrt();
    let x = gamma * n.powf(0.7) * b;
    let laminar = 0.215 * eta * n * d * (1.0 - d * d) + 1.83 * b * (0.5 * n).cbrt();
    let either = |a: f64, b: f64| (a.powf(-7.8) + b.powf(-7.8)).powf(-1.0 / 7.8);
    let (turbulent, m) = (either(1.96 * x.powf(1.19), 0.25), either(0.71 * x.powf(0.373), 0.333));
    let between = 23.8 * d.powf(-3.24) * b.powf(-1.18) * x.powf(-0.74);
    let rough = 0.0151 * d * turbulent.powf(0.308);
    let re_g = PI * eta * ln * beta / (4.0 * d) * re;
    let f = laminar / re_g + turbulent * (1.0 / (between / re_g + re_g) + (rough / turbulent).powf(1.0 / m)).powf(m);
    1.2 * PI.powi(4) * beta * beta / (8.0 * d.powi(3)) * f
}

/// The power number times the Reynolds number in the thickest liquids, for a paddle with two upright blades: eq. 9 of Hiraoka and others 1974.
fn thickest() -> f64 {
    13.0 + 34.0 * (2.0 * HIGH) / ACROSS.powi(2) / (1.0 / ACROSS - ACROSS)
}

/// Half of the tank, from one blade to the other. `fine` divides the size of all cells: about 46 000 of them with 1.
fn mesh(fine: f64) -> PolyMesh {
    let n = |cells: f64| (cells * fine).round() as usize;
    let h = |size: f64| size / fine;
    let (tip, low, high) = (0.5 * ACROSS, 0.5 - 0.5 * HIGH, 0.5 + 0.5 * HIGH);
    // the cells at the blades' edges and at the tank's wall and floor
    let (edge, wall) = (h(0.006), h(0.02));
    let r = pieces(0.0, &[(SHAFT, n(3.0), h(0.012), h(0.008)), (tip, n(14.0), h(0.008), edge), (0.5, n(16.0), edge, wall)]);
    let z = pieces(0.0, &[(low, n(18.0), wall, edge), (high, n(10.0), edge, edge), (1.0, n(18.0), edge, h(0.04))]);
    let on_a_blade = edge / (tip * PI);
    let round: Vec<f64> = two_sided(n(32.0), on_a_blade, on_a_blade).iter().map(|s| s * PI).collect();
    let shaft = |i: usize, k: usize| r[i] < SHAFT - 1e-9 && z[k] > low - 1e-9;
    let (mut points, mut cells, mut ids): (Vec<[f64; 3]>, Vec<Vec<Vec<usize>>>, _) = (vec![], vec![], HashMap::new());
    let mut at = |i: usize, j: usize, k: usize| {
        let j = if i == 0 { 0 } else { j };
        *ids.entry((i, j, k)).or_insert_with(|| {
            points.push([r[i] * round[j].cos(), r[i] * round[j].sin(), z[k]]);
            points.len() - 1
        })
    };
    for k in 0..z.len() - 1 {
        for j in 0..round.len() - 1 {
            for i in (0..r.len() - 1).filter(|&i| !shaft(i, k)) {
                let q = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)].map(|(a, b, c)| at(i + a, j + b, k + c));
                // the cells at the axis are wedges
                cells.push(match i {
                    0 => vec![vec![q[0], q[2], q[1]], vec![q[4], q[5], q[6]], vec![q[0], q[1], q[5], q[4]], vec![q[1], q[2], q[6], q[5]], vec![q[2], q[0], q[4], q[6]]],
                    _ => hex_faces(&q),
                });
            }
        }
    }
    let sides = [
        ("blades", PatchKind::Wall),
        ("shaft", PatchKind::Wall),
        ("tank", PatchKind::Wall),
        ("surface", PatchKind::Symmetry),
        ("first", PatchKind::Patch),
        ("last", PatchKind::Patch),
    ]
    .map(|(name, kind)| PatchSpec::new(name, kind));
    build(points, &cells, &sides, |_, face| {
        let radius = |p: &[f64; 3]| p[0].hypot(p[1]);
        let mean = |of: &dyn Fn(&[f64; 3]) -> f64| face.iter().map(of).sum::<f64>() / face.len() as f64;
        let all = |on: &dyn Fn(&[f64; 3]) -> bool| face.iter().all(on);
        let (middle, height) = (mean(&radius), mean(&|p| p[2]));
        match () {
            // the cut through the axis, with a blade on each side of the shaft
            _ if all(&|p| p[1].abs() < 1e-9) => match middle > SHAFT && middle < tip && height > low && height < high {
                true => 0,
                false => 4 + (mean(&|p| p[0]) < 0.0) as usize,
            },
            _ if all(&|p| p[2] > 1.0 - 1e-9) => 3,
            _ if all(&|p| p[2] < 1e-9) || all(&|p| radius(p) > 0.5 - 1e-9) => 2,
            _ => 1,
        }
    })
    .unwrap()
}

/// The paddle turns once a second. The whole tank is solved in the frame that goes round with it, and the tank's own wall stands still.
fn setup(re: f64) -> Setup {
    let axis = [0.0, 0.0, 1.0];
    let mut s: Setup = serde_json::from_value(json!({
        "materials": [{"name": "Oil", "density": 1.0, "viscosity": ACROSS * ACROSS / re}],
        "physics": [{"name": "Flow", "phases": {"type": "single", "material": "Oil"}, "time": "steady", "turbulence": "laminar", "gravity": null,
                     "initial": {"type": "uniform", "velocity": [0.0, 0.0, 0.0]}}],
        "regions": [{"name": "Tank", "physics": "Flow",
                     "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": [
                        {"name": "Paddle", "surfaces": ["blades", "shaft"], "type": "wall", "motion": {"type": "with_zone", "zone": "Round"}},
                        {"name": "Tank", "surfaces": ["tank"], "type": "wall"},
                        {"name": "Surface", "surfaces": ["surface"], "type": "symmetry"}],
                     "zones": [{"name": "Round", "model": {"type": "rotating", "rpm": 60.0, "mode": "frozen_rotor"},
                                "shape": {"type": "cylinder", "centre": [0.0, 0.0, 0.5], "axis": axis, "radius": 5.0, "length": 10.0}}],
                     "periodic": [{"name": "Cut", "side_a": ["first"], "side_b": ["last"], "transform": {"type": "rotation", "axis": axis, "angle": 180.0}}]}]
    }))
    .unwrap();
    s.resolve();
    s
}

/// The power number after `iterations` of the steady solver, from the torque on the paddle and its shaft and from that on the tank.
fn power(re: f64, fine: f64, iterations: usize) -> [f64; 2] {
    let mut s = FvSolver::new(&setup(re), "Tank", mesh(fine)).unwrap();
    for _ in 0..iterations {
        step_coupled(&mut s, &mut [], 1.0, 1, 0.0).unwrap();
    }
    let mut torque = [0.0; 2];
    s.surface_loads().iter().for_each(|l| torque[(l.surface == "tank") as usize] += l.moment[2]);
    // both halves, over ρN³d⁵
    let n_p = [-1.0, 1.0].map(|sign| sign * 2.0 * 2.0 * PI / ACROSS.powi(5)).iter().zip(torque).map(|(over, t)| over * t).collect::<Vec<_>>();
    let want = formula(re);
    println!(
        "Re {re}, {} cells: power number {:.4} at the paddle and {:.4} at the tank; Kamei and others {want:.4} ({:+.1} and {:+.1} %)",
        s.flow.m.mesh.n_cells(),
        n_p[0],
        n_p[1],
        off(n_p[0], want),
        off(n_p[1], want)
    );
    [n_p[0], n_p[1]]
}

/// How far `a` is from `b`, in per cent.
fn off(a: f64, b: f64) -> f64 {
    100.0 * (a / b - 1.0)
}

/// Thick liquid on few cells: about the power of the formula, and what the paddle puts into the liquid's turning comes out at the tank's wall (that settles last: it is
/// still on its way up when these runs stop).
#[test]
fn a_paddle_in_thick_liquid_takes_about_the_power_of_the_formula() {
    let [paddle, tank] = power(10.0, 0.7, 600);
    assert!(off(paddle, formula(10.0)).abs() < 20.0, "power number {paddle}");
    assert!(off(tank, paddle).abs() < 10.0, "{tank} at the tank and {paddle} at the paddle");
}

/// From thick to thinner liquid on more cells. In the thickest the power lies between the two formulas'; a hundred times thinner, it falls to a twentieth of what it was
/// and not to a hundredth.
#[test]
#[ignore = "takes a quarter of an hour"]
fn the_power_from_thick_to_thinner_liquid() {
    for (re, within) in [(1.0, 16.0), (10.0, 16.0), (100.0, 8.0)] {
        let [paddle, tank] = power(re, 1.0, 1000);
        assert!(off(paddle, formula(re)).abs() < within, "Re {re}: power number {paddle}");
        assert!(off(tank, paddle).abs() < 10.0, "Re {re}: {tank} at the tank and {paddle} at the paddle");
        if re == 1.0 {
            println!("    in the thickest liquids {:.1} by Hiraoka and others, {:.1} by Kamei and others", thickest(), formula(re));
            assert!(paddle > thickest() && paddle < formula(re), "power number {paddle}");
        }
    }
}
