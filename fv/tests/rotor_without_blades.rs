// SPDX-License-Identifier: AGPL-3.0-or-later
//! A model wind turbine without its blades in the grid (validation cases `fv-blade-ntnu-bt1` and `fv-line-ntnu-bt1`): a disk on its
//! blade elements, and three lines of force that turn, in the wind tunnel of NTNU in Trondheim, against the measured power and thrust.
//!
//! The rotor is the one of `wind_turbine_blades.rs`, which has its blades in the grid: three blades of the NREL S826 section,
//! D = 0.944 m, in a stream of 11.5 m/s with 0.23 % turbulence. J. Bartl and L. Sætran (2017), Wind Energ. Sci. 2, 55-76,
//! https://doi.org/10.5194/wes-2-55-2017, measured the power coefficient 0.462 (± 3 %) and the thrust coefficient 0.811 (± 2 %) at the
//! tip speed ratio 6. Chord and twist: P.-Å. Krogstad, P. E. Eriksen and J. A. Melheim (2011), as in
//! [`fluidcraft_case::blades::NTNU_BT1`].
//!
//! The section's lift and drag are measured ones too, at chord Reynolds numbers from 40 000 to 400 000: H. Sarlak, A. Frère,
//! R. Mikkelsen and J. N. Sørensen (2018), Energies 11(6), 1418, https://doi.org/10.3390/en11061418, tables A2 and A3. Every section of
//! the blade takes them at its own Reynolds number, so nothing here is fitted to the rotor.
//!
//! In a tunnel four times as wide the disk is held to the theory of rotors (blade elements and momentum, ring by ring) with the same
//! sections: that tells an error of the disk from what blade elements leave out.
//!
//! Tests that take minutes are `#[ignore]`d: `cargo test --release -p fluidcraft-fv --test rotor_without_blades -- --ignored --nocapture`.

use fluidcraft_case::blades::NTNU_BT1;
use fluidcraft_case::setup::{InletTurbulence, Setup};
use fluidcraft_case::solver::{step_coupled, Solver};
use fluidcraft_fv::solver::FvSolver;
use fluidcraft_mesh::block::hex_faces;
use fluidcraft_mesh::build::{build, PatchSpec};
use fluidcraft_mesh::{PatchKind, PolyMesh};
use serde_json::{json, Value};
use std::f64::consts::PI;

/// The rotor's radius, how much further out its hub holds the blades than on the workshops' rotor, and the hub's radius (m).
const R: f64 = 0.472;
const OUT: f64 = 0.025;
const HUB: f64 = 0.07;
const BLADES: f64 = 3.0;
/// The stream (m/s), and the air's density (kg/m³) and kinematic viscosity (m²/s).
const SPEED: f64 = 11.5;
const DENSITY: f64 = 1.2;
const NU: f64 = 1.5e-5;
/// The tunnel's test section: width, height and length, the rotor's height over its floor, and its distance to the entrance (m).
const WIDTH: f64 = 2.71;
const HEIGHT: f64 = 1.81;
const LENGTH: f64 = 11.15;
const HUB_HEIGHT: f64 = 0.817;
const AHEAD: f64 = 4.0 * R;

/// The numbers of a table with `N` columns; lines that do not start with a number are left out.
fn numbers<const N: usize>(text: &str) -> Vec<[f64; N]> {
    text.lines()
        .filter(|l| l.starts_with(|c: char| c.is_ascii_digit() || c == '-'))
        .map(|l| {
            let v: Vec<f64> = l.split(',').map(|x| x.trim().parse().expect("a number")).collect();
            v.try_into().expect("as many columns as the table")
        })
        .collect()
}

/// Column `to` of `table` where column `from` (which grows) is `x`: straight lines between the rows, the end rows' beyond them.
fn read<const N: usize>(table: &[[f64; N]], from: usize, to: usize, x: f64) -> f64 {
    let k = table.partition_point(|p| p[from] <= x).clamp(1, table.len() - 1);
    let (a, b) = (table[k - 1], table[k]);
    a[to] + ((x - a[from]) / (b[from] - a[from])).clamp(0.0, 1.0) * (b[to] - a[to])
}

/// The power and thrust coefficients measured at the tip speed ratio `ratio`.
fn measured(ratio: f64) -> [f64; 2] {
    let curve = numbers::<3>(include_str!("../../validation/fv-turbine-ntnu-t1/power-curve.csv"));
    [1, 2].map(|i| read(&curve, 0, i, ratio))
}

/// A station of the blade: its radius and chord (m), its twist (degrees), and the section's polar there (angle in degrees, C_L, C_D).
struct Station {
    r: f64,
    chord: f64,
    twist: f64,
    polar: Vec<[f64; 3]>,
}

/// The S826's lift and drag at the Reynolds number `re`, between the two nearest measured ones by the logarithm.
fn polar(re: f64) -> Vec<[f64; 3]> {
    const RE: [f64; 9] = [4e4, 6e4, 8e4, 1e5, 1.2e5, 1.5e5, 2e5, 3e5, 4e5];
    let k = RE.partition_point(|r| *r <= re).clamp(1, RE.len() - 1);
    let t = ((re / RE[k - 1]).ln() / (RE[k] / RE[k - 1]).ln()).clamp(0.0, 1.0);
    let at = |v: &[f64; 10]| v[k] + t * (v[k + 1] - v[k]);
    let [lift, drag] = [include_str!("../../validation/fv-blade-ntnu-bt1/s826-lift.csv"), include_str!("../../validation/fv-blade-ntnu-bt1/s826-drag.csv")].map(numbers::<10>);
    lift.iter().zip(&drag).map(|(l, d)| [l[0], at(l), at(d)]).collect()
}

/// The blade at the tip speed ratio `ratio`, each station's Reynolds number being that of its own speed and of a stream slowed to two
/// thirds, as at a turbine's best. The round pin at the root is left out, and the first section goes on to the hub.
fn blade(ratio: f64) -> Vec<Station> {
    let small = NTNU_BT1.radius;
    let of = |s: &fluidcraft_case::blades::BladeSection| {
        let (r, chord) = (s.r * small + OUT, s.chord * small);
        Station { r, chord, twist: s.twist, polar: polar(chord * (ratio * SPEED * r / R).hypot(SPEED / 1.5) / NU) }
    };
    (NTNU_BT1.blades)().sections.iter().filter(|s| s.aerofoil == "S826").map(of).collect()
}

/// Points along a line: steps of `h` from `from` to `to`, and steps that grow by `growth` as far as `longest` out to `ends`.
fn line(ends: [f64; 2], from: f64, to: f64, h: f64, growth: [f64; 2], longest: f64) -> Vec<f64> {
    let away = |length: f64, growth: f64| -> Vec<f64> {
        let (mut x, mut step, mut v) = (0.0, h, vec![]);
        while x < length {
            step = (step * growth).min(longest);
            x += step;
            v.push(x);
        }
        v.iter().map(|y| y * length / x).collect()
    };
    let n = ((to - from) / h).round().max(1.0) as usize;
    let mut x: Vec<f64> = away(from - ends[0], growth[0]).iter().rev().map(|d| from - d).collect();
    x.extend((0..=n).map(|i| from + (to - from) * i as f64 / n as f64));
    x.extend(away(ends[1] - to, growth[1]).iter().map(|d| to + d));
    x
}

/// The tunnel, `wide` times as large as it is, with the stream along x and the rotor's middle at the origin: cubes of `R / along`
/// round the rotor and just behind it.
fn tunnel(along: f64, wide: f64) -> PolyMesh {
    let h = R / along;
    let y = line([-0.5 * WIDTH * wide, 0.5 * WIDTH * wide], -1.2 * R, 1.2 * R, h, [1.15; 2], 4.0 * h * wide);
    let z = line([-HUB_HEIGHT * wide, (HEIGHT - HUB_HEIGHT) * wide], -1.2 * R, 1.2 * R, h, [1.15; 2], 4.0 * h * wide);
    let x = line([-AHEAD * wide, (LENGTH - AHEAD) * wide], -0.6 * R, R, h, [1.15, 1.05], 6.0 * h * wide);
    let id = |i: usize, j: usize, k: usize| (k * y.len() + j) * x.len() + i;
    let points: Vec<[f64; 3]> = z.iter().flat_map(|&z| y.iter().flat_map(move |&y| [(y, z)])).flat_map(|(y, z)| x.iter().map(move |&x| [x, y, z])).collect();
    let mut cells = vec![];
    for k in 0..z.len() - 1 {
        for j in 0..y.len() - 1 {
            for i in 0..x.len() - 1 {
                let p = |a: usize, b: usize, c: usize| id(i + a, j + b, k + c);
                cells.push(hex_faces(&[p(0, 0, 0), p(1, 0, 0), p(1, 1, 0), p(0, 1, 0), p(0, 0, 1), p(1, 0, 1), p(1, 1, 1), p(0, 1, 1)]));
            }
        }
    }
    let ends = [("inlet", PatchKind::Patch), ("outlet", PatchKind::Patch), ("sides", PatchKind::Symmetry), ("floor", PatchKind::Symmetry)];
    let specs = ends.map(|(name, kind)| PatchSpec::new(name, kind));
    let (first, last) = ([x[0], y[0]], [x[x.len() - 1], y[y.len() - 1]]);
    build(points, &cells, &specs, |_, p| {
        let all = |axis: usize, at: f64| p.iter().all(|q| (q[axis] - at).abs() < 1e-9);
        if all(0, first[0]) {
            0
        } else if all(0, last[0]) {
            1
        } else if all(1, first[1]) || all(1, last[1]) {
            2
        } else {
            3
        }
    })
    .expect("a valid mesh")
}

/// The number after `label` in a report.
fn value(report: &str, label: &str) -> f64 {
    let at = report.find(label).unwrap_or_else(|| panic!("{label} in {report}")) + label.len() + 1;
    report[at..].split([' ', ',', '\n']).next().unwrap().parse().unwrap_or_else(|_| panic!("{label} in {report}"))
}

/// The rotor at the tip speed ratio `ratio` in a tunnel `wide` times as large as it is, with `along` cells along its radius: as a disk,
/// steady, or as `lines` of force that turn.
fn rotor(ratio: f64, along: f64, wide: f64, lines: bool) -> FvSolver {
    let (mut sections, mut polars) = (vec![], vec![]);
    for (i, s) in blade(ratio).iter().enumerate() {
        let rows: Vec<Value> = s.polar.iter().map(|[alpha, cl, cd]| json!({"alpha": alpha, "cl": cl, "cd": cd})).collect();
        polars.push(json!({"name": format!("S826 {i}"), "rows": rows}));
        sections.push(json!({"r": s.r / R, "chord": s.chord / R, "twist": s.twist, "aerofoil": format!("S826 {i}")}));
    }
    let blades = json!({"count": BLADES as u32, "kind": "turbine", "sections": sections, "polars": polars, "reference_speed": SPEED});
    let mut model = json!({"type": "actuator_line", "rpm": ratio * SPEED / R * 30.0 / PI, "hub_radius": HUB, "rotation": "clockwise", "blades": blades});
    if !lines {
        (model["type"], model["mode"]) = (json!("actuator_disk"), json!("blade_element"));
    }
    let mut turbulence = InletTurbulence::auto(SPEED, NU);
    (turbulence.intensity.value, turbulence.intensity.locked) = (0.0023, true);
    (turbulence.viscosity_ratio.value, turbulence.viscosity_ratio.locked) = (2.0, true);
    turbulence.refresh(SPEED, NU);
    let stream = [1.0, 0.0, 0.0];
    let setup: Setup = serde_json::from_value(json!({
        "materials": [{"name": "Air", "density": DENSITY, "viscosity": DENSITY * NU}],
        "physics": [{"name": "Flow", "phases": {"type": "single", "material": "Air"}, "time": if lines { "transient" } else { "steady" },
            "turbulence": "k_omega_sst", "gravity": null, "initial": {"type": "uniform", "velocity": [SPEED, 0.0, 0.0]},
            "initial_turbulence": {"intensity": 0.0023, "viscosity_ratio": 2.0}}],
        "regions": [{"name": "Tunnel", "physics": "Flow", "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
            "boundaries": [
                {"name": "Inflow", "surfaces": ["inlet"], "type": "inlet", "speed": SPEED, "direction": stream, "turbulence": turbulence},
                {"name": "Outflow", "surfaces": ["outlet"], "type": "outlet", "pressure": 0.0},
                {"name": "Walls", "surfaces": ["sides", "floor"], "type": "symmetry"}],
            "zones": [{"name": "Rotor", "model": model,
                "shape": {"type": "cylinder", "centre": [0.0, 0.0, 0.0], "axis": stream, "radius": R, "length": 4.0 * R / along}}]}]
    }))
    .expect("the case");
    FvSolver::new(&setup, "Tunnel", tunnel(along, wide)).unwrap_or_else(|e| panic!("{}: {:?}", e.message, e.hint))
}

/// Say what a run gave beside `want`, and return it.
fn tell(run: &str, solver: &FvSolver, ratio: f64, along: f64, got: [f64; 2], want: [f64; 2], source: &str) -> [f64; 2] {
    let off = [0, 1].map(|i| 100.0 * (got[i] / want[i] - 1.0));
    println!(
        "{run} at the tip speed ratio {ratio}, {} cells, {along} along the radius: C_P {:.3} and C_T {:.3}, {source} {:.3} and {:.3} ({:+.0} and {:+.0} %)",
        solver.flow.m.mesh.n_cells(),
        got[0],
        got[1],
        want[0],
        want[1],
        off[0],
        off[1]
    );
    got
}

/// The disk's power and thrust coefficients, once neither moves by more than a thousandth in fifty iterations.
fn disk(ratio: f64, along: f64, wide: f64) -> [f64; 2] {
    let mut solver = rotor(ratio, along, wide, false);
    let mut last = [0.0; 2];
    for i in 1.. {
        step_coupled(&mut solver, &mut [], 1.0, 1, 0.0).unwrap_or_else(|e| panic!("iteration {i}: {}", e.message));
        if i % 50 == 0 {
            let report = solver.report_lines().join("\n");
            let now = [value(&report, "Power coefficient CP"), value(&report, "Thrust coefficient CT")];
            let still = (0..2).all(|k| (now[k] / last[k] - 1.0).abs() < 1e-3);
            last = now;
            if still {
                break;
            }
            assert!(i < 1500, "the disk does not settle: {now:?}");
        }
    }
    if wide > 1.0 {
        tell("disk in the open", &solver, ratio, along, last, theory(ratio), "by theory")
    } else {
        tell("disk", &solver, ratio, along, last, measured(ratio), "measured")
    }
}

/// The lines' power and thrust coefficients over the last of `turns` turns, in steps that take the tips on by one cell.
fn lines(ratio: f64, along: f64, turns: usize) -> [f64; 2] {
    let mut solver = rotor(ratio, along, 1.0, true);
    let steps = (2.0 * PI * along).ceil();
    let dt = 2.0 * PI * R / (ratio * SPEED) / steps;
    let mut went = vec![];
    for turn in 1..=turns {
        let mut sum = [0.0; 2];
        for step in 0..steps as usize {
            step_coupled(&mut solver, &mut [], dt, 3, 0.0).unwrap_or_else(|e| panic!("turn {turn}, step {step}: {}", e.message));
            let report = &solver.report_lines()[0];
            sum[0] += value(report, "Power coefficient CP") / steps;
            sum[1] += value(report, "Thrust coefficient CT") / steps;
        }
        went.push(sum);
        println!("turn {turn}: C_P {:.4}, C_T {:.4}", sum[0], sum[1]);
    }
    tell("lines", &solver, ratio, along, went[turns - 1], measured(ratio), "measured")
}

/// The rotor's power and thrust coefficients in the open by the theory of rotors: each ring of the disk takes from the stream the
/// momentum that the blades' elements in it are pushed with, and by Prandtl's factor the stream round the turn is slowed by that share
/// of what it is slowed by at the blades (Glauert 1935). It holds where no ring stops more than about 40 % of the stream.
fn theory(ratio: f64) -> [f64; 2] {
    let stations = blade(ratio);
    let shape: Vec<[f64; 3]> = stations.iter().map(|s| [s.r, s.chord, s.twist]).collect();
    let (rings, mut sum) = (200, [0.0; 2]);
    let dr = (R - HUB) / rings as f64;
    for i in 0..rings {
        let r = HUB + (i as f64 + 0.5) * dr;
        let (chord, twist) = (read(&shape, 0, 1, r), read(&shape, 0, 2, r));
        let k = stations.partition_point(|s| s.r <= r).clamp(1, stations.len() - 1);
        let (a, b) = (&stations[k - 1], &stations[k]);
        let t = ((r - a.r) / (b.r - a.r)).clamp(0.0, 1.0);
        let local = ratio * r / R;
        // the angle of the flow at the blade: from it the elements' push and turn, from those how much the blade slows and swirls the
        // stream, and from that the angle again
        let (mut phi, mut load, mut off) = ((1.0 / 1.5_f64).atan2(local), [0.0; 2], 1.0_f64);
        for _ in 0..1000 {
            let (s, c) = phi.sin_cos();
            let [cl, cd] = [1, 2].map(|col| (1.0 - t) * read(&a.polar, 0, col, phi.to_degrees() - twist) + t * read(&b.polar, 0, col, phi.to_degrees() - twist));
            let tip = 2.0 / PI * (-BLADES * (R - r) / (2.0 * r * s)).exp().acos();
            let solid = BLADES * chord / (2.0 * PI * r);
            let [push, turn] = [solid * (cl * c + cd * s), solid * (cl * s - cd * c)];
            // the push is 4 tip slow (1 - tip slow) of the stream's, at the speed (1 - slow) / sin phi
            let g = push / (4.0 * tip * s * s);
            let slow = (2.0 * g + 1.0 - (4.0 * g * (1.0 - tip) + 1.0).sqrt()) / (2.0 * (g + tip));
            let w2 = ((1.0 - slow) / s).powi(2);
            load = [push * w2, turn * w2];
            let swirl = load[1] / (4.0 * tip * (1.0 - tip * slow) * local);
            off = (1.0 - slow).atan2(local * (1.0 + swirl)) - phi;
            phi += 0.1 * off;
        }
        assert!(off.abs() < 1e-6, "the ring at {r:.3} m does not come to rest: {off}");
        let ring = 2.0 * r * dr / (R * R);
        sum[0] += load[1] * local * ring;
        sum[1] += load[0] * ring;
    }
    sum
}

/// The power and thrust coefficients `got` are held to `want` within `power` and `thrust`.
fn hold(got: [f64; 2], want: [f64; 2], power: f64, thrust: f64) {
    assert!((got[0] - want[0]).abs() < power, "C_P {:.3}, not {:.3}", got[0], want[0]);
    assert!((got[1] - want[1]).abs() < thrust, "C_T {:.3}, not {:.3}", got[1], want[1]);
}

#[test]
fn a_coarse_blade_element_disk_takes_about_the_turbines_power() {
    hold(disk(6.0, 6.0, 1.0), measured(6.0), 0.05, 0.1);
}

#[test]
#[ignore = "minutes"]
fn a_blade_element_disk_follows_the_turbines_curve() {
    let speeds = [4.5, 6.0, 8.0, 10.0];
    let got = speeds.map(|ratio| disk(ratio, 12.0, 1.0));
    // at 10 the blades would stop most of the stream, and lift and drag nearly cancel in the power
    for ((got, ratio), [power, thrust]) in got.into_iter().zip(speeds).zip([[0.05, 0.08], [0.05, 0.05], [0.05, 0.06], [0.08, 0.15]]) {
        hold(got, measured(ratio), power, thrust);
    }
}

#[test]
#[ignore = "about half an hour"]
fn a_blade_element_disk_on_three_grids() {
    let got = [8.0, 14.0, 20.0].map(|along| disk(6.0, along, 1.0));
    for run in got {
        hold(run, measured(6.0), 0.05, 0.05);
    }
    hold(got[2], got[1], 0.01, 0.01);
}

#[test]
#[ignore = "about ten minutes"]
fn a_blade_element_disk_in_the_open_agrees_with_rotor_theory() {
    let speeds = [4.5, 6.0];
    let got = speeds.map(|ratio| disk(ratio, 10.0, 4.0));
    for (got, want) in got.into_iter().zip(speeds.map(theory)) {
        hold(got, want, 0.05 * want[0], 0.05 * want[1]);
    }
}

#[test]
#[ignore = "about ten minutes"]
fn turning_lines_of_force_take_about_the_turbines_power() {
    // they take more than was measured: spread over two cells the force near the tips meets a stream that their own vortices slow too little
    hold(lines(6.0, 8.0, 6), measured(6.0), 0.1, 0.08);
}

#[test]
#[ignore = "about half an hour"]
fn turning_lines_of_force_at_two_more_speeds() {
    let got = [(4.5, 5), (8.0, 7)].map(|(ratio, turns)| lines(ratio, 8.0, turns));
    hold(got[0], measured(4.5), 0.1, 0.13);
    // the faster the rotor turns the more of its power comes from the tips, where the lines take too much
    hold(got[1], measured(8.0), 0.18, 0.08);
}

#[test]
#[ignore = "about two hours"]
fn turning_lines_of_force_on_a_finer_grid() {
    hold(lines(6.0, 16.0, 8), measured(6.0), 0.08, 0.08);
}

#[test]
#[ignore = "about two hours"]
fn turning_lines_of_force_at_a_high_speed_on_a_finer_grid() {
    // finer cells take away a part of what is too much
    hold(lines(8.0, 16.0, 8), measured(8.0), 0.14, 0.08);
}
