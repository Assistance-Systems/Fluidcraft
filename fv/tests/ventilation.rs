// SPDX-License-Identifier: AGPL-3.0-or-later
//! Ventilation and indoor-climate results.
//!
//! * runs without them are unchanged, bit for bit (fingerprints taken before they went in);
//! * plug flow along a duct: the age of the air is x/U, and the air leaving is τn = V/Q old;
//! * a tracer flushed out of the duct (the step-down method): the area under each point's decay
//!   curve is the age there, the area under the exhaust's is τn, and the transient age is
//!   min(x/U, t); the same on finer and finer cells, and in a room whose air goes round;
//! * a room: once the flow has settled the air leaving is τn old (every second the room's air
//!   grows V seconds older, and all of that leaves with Q), and a gas released in it leaves at
//!   the supply's concentration plus ṁ/(ρQ);
//! * a heated room: PPD follows PMV, the operative temperature weighs air and radiation
//!   equally in still air, the cold window lowers the mean radiant temperature next to it, and
//!   a window colder than the dew point of the room air gets wet;
//! * water vapour in the mixture sets the relative humidity, the dew point and the humidity
//!   ratio;
//! * the occupied zone of a room, and the age of a transient run counting from its start.

mod golden;

use fluidcraft_case::checkpoint::{Checkpointable, Reader, Writer};
use fluidcraft_case::comfort;
use fluidcraft_case::field::FieldSource;
use fluidcraft_case::setup::{Energy, Setup, SetupEdit, ThermalBc};
use fluidcraft_case::solver::{step_coupled, Solver};
use fluidcraft_case::ventilation::{Comfort, OccupiedZone, Ventilation};
use fluidcraft_fv::solver::FvSolver;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::PatchKind;
use serde_json::json;

/// A 2D room 3 m long and 2.5 m high, `nx` × `ny` cells: a supply slot at the top of the left
/// wall, an exhaust at the bottom of the right wall and a window above it.
fn room_mesh(nx: usize, ny: usize) -> fluidcraft_mesh::PolyMesh {
    BlockMesh::new_2d(nx, ny, [0.0, 0.0], [3.0, 2.5], 0.1)
        .side(0, "left", PatchKind::Wall)
        .side(1, "right", PatchKind::Wall)
        .side(2, "floor", PatchKind::Wall)
        .side(3, "ceiling", PatchKind::Wall)
        .build()
        .unwrap()
        .split_patch("left", "supply", |x| x[1] > 2.25)
        .unwrap()
        .split_patch("right", "exhaust", |x| x[1] < 0.25)
        .unwrap()
        .split_patch("right", "window", |x| x[1] > 1.0)
        .unwrap()
}

/// The room's setup: air through the supply slot at `speed`, out through the exhaust.
fn room(time: &str, turbulence: &str, speed: f64) -> Setup {
    serde_json::from_value(json!({
        "physics": [{"name": "Air", "phases": {"type": "single", "material": "Air"}, "time": time,
                     "turbulence": turbulence, "gravity": [0.0, -9.81, 0.0],
                     "initial": {"type": "uniform", "velocity": [0.0, 0.0, 0.0]}}],
        "regions": [{"name": "Room", "physics": "Air",
                     "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": [
                        {"name": "Supply", "surfaces": ["supply"], "type": "inlet", "speed": speed, "direction": [1.0, 0.0, 0.0]},
                        {"name": "Exhaust", "surfaces": ["exhaust"], "type": "outlet", "pressure": 0.0},
                        {"name": "Window", "surfaces": ["window"], "type": "wall"},
                        {"name": "Walls", "surfaces": ["left", "right", "floor", "ceiling"], "type": "wall"}]}]
    }))
    .unwrap()
}

/// The room with heat: air at 295 K, supply at 290 K, a window at 283 K, buoyancy on.
fn heated(mut s: Setup) -> Setup {
    s.apply(SetupEdit::SetEnergy {
        physics: "Air".into(),
        energy: Some(Energy {
            buoyancy: true,
            ..Energy::at(295.0)
        }),
    })
    .unwrap();
    s.apply(SetupEdit::SetBoundaryThermal {
        region: "Room".into(),
        name: "Supply".into(),
        thermal: Some(ThermalBc::Temperature { value: 290.0 }),
    })
    .unwrap();
    s.apply(SetupEdit::SetBoundaryThermal {
        region: "Room".into(),
        name: "Window".into(),
        thermal: Some(ThermalBc::Temperature { value: 283.0 }),
    })
    .unwrap();
    s
}

/// `s` with the ventilation results `v`.
fn ventilated(mut s: Setup, v: Ventilation) -> Setup {
    s.apply(SetupEdit::SetVentilation {
        physics: "Air".into(),
        ventilation: Some(v),
    })
    .unwrap();
    s
}

/// `n` steady iterations (or transient steps of `dt` with up to 5 outer iterations).
fn run(s: &mut FvSolver, n: usize, dt: f64) {
    for _ in 0..n {
        step_coupled(s, &mut [], dt, if dt < 1.0 { 5 } else { 1 }, 0.0).unwrap();
    }
}

/// One transient step of `dt` with `outer` outer iterations.
fn run_outer(s: &mut FvSolver, dt: f64, outer: usize) {
    step_coupled(s, &mut [], dt, outer, 0.0).unwrap();
}

fn cells(s: &FvSolver, name: &str) -> Vec<f64> {
    s.cell_values(0, name)
        .unwrap_or_else(|| panic!("no field {name}"))
        .into_owned()
}

/// FNV-1a over the bits of every cell value, face flux and boundary value of the flow and the
/// scalars: any change in the last bit changes it.
fn fingerprint(s: &FvSolver) -> u64 {
    let f = &s.flow;
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    let mut eat = |v: &[f64]| {
        for x in v {
            for b in x.to_bits().to_le_bytes() {
                h ^= b as u64;
                h = h.wrapping_mul(0x0000_0100_0000_01b3);
            }
        }
    };
    for c in &f.u {
        eat(&c.cells);
        eat(&c.boundary);
    }
    eat(&f.p.cells);
    eat(&f.p.boundary);
    eat(&f.flux);
    for t in &f.scalars {
        eat(&t.field.cells);
        eat(&t.field.boundary);
    }
    if let Some(t) = &f.turbulence {
        eat(t.nut());
    }
    h
}

/// Fingerprints of runs without ventilation results: steady k-ω SST with heat and buoyancy,
/// transient laminar with heat (BDF2), and steady laminar with water vapour in variable density.
fn fingerprints() -> [u64; 3] {
    let mut a = FvSolver::new(
        &heated(room("steady", "k_omega_sst", 0.5)),
        "Room",
        room_mesh(12, 10),
    )
    .unwrap();
    for _ in 0..15 {
        step_coupled(&mut a, &mut [], 1.0, 1, 0.0).unwrap();
    }
    let mut b = FvSolver::new(
        &heated(room("transient", "laminar", 0.2)),
        "Room",
        room_mesh(12, 10),
    )
    .unwrap();
    for _ in 0..4 {
        step_coupled(&mut b, &mut [], 0.1, 5, 0.0).unwrap();
    }
    let mut c = FvSolver::new(
        &moist(heated(room("steady", "laminar", 0.2))),
        "Room",
        room_mesh(12, 10),
    )
    .unwrap();
    for _ in 0..10 {
        step_coupled(&mut c, &mut [], 1.0, 1, 0.0).unwrap();
    }
    [fingerprint(&a), fingerprint(&b), fingerprint(&c)]
}

/// `s` with water vapour (8 g per kg) in an ideal-gas mixture of variable density.
fn moist(mut s: Setup) -> Setup {
    let species: fluidcraft_case::species::Species =
        serde_json::from_value(json!({"components": [{"gas": "h2o", "initial": 0.008}]})).unwrap();
    s.apply(SetupEdit::SetDensity {
        physics: "Air".into(),
        density: fluidcraft_case::species::DensityModel::ideal_gas(),
    })
    .unwrap();
    s.apply(SetupEdit::SetSpecies {
        physics: "Air".into(),
        species: Some(species),
    })
    .unwrap();
    s
}

/// Taken on main before the ventilation results went in (41b6370), on the reference machine's
/// floating point (see `golden/mod.rs`), except the first, a k-ω SST run: SST takes the cell mean of its ω sources
/// next to walls since 2026-12-19, so it was taken again then (it was 0x7c31_1f3e_2451_935e).
/// All three were taken again on 2026-12-25 (they were 0x9e6e_d4b5_5527_2763, 0x80f6_182d_881f_afef and
/// 0xa762_2833_4320_9cb0). The second, in time, when the face fluxes took in what the iterations of a step hold
/// back, and kept what they have over the interpolated velocity for a time that goes by the flow and not by the
/// step: after its first steps from rest its speeds are up to 9 % from what they were, and its pressure, 0.02 Pa
/// at most, up to 42 %. A run of such a room with cells and steps eight times finer is as far from the one as from
/// the other. In the other two every field is the same within 5·10⁻¹² of itself.
/// All three were taken again on 2027-01-01 (they were 0xeb4d_03bd_6608_98cd, 0xee25_8a8e_3647_8b85 and
/// 0xc53c_81d7_0774_6ed3), when air that weighs came to be held by the pressure through the faces of its cells,
/// and the pressure on a wall came to count what the air beside it does. The two steady ones are on their way
/// to their answers after these few steps: the first is at 0.53 m/s where it was at 0.66, and after nine
/// hundred steps both are at 0.55; the third is at 0.18 m/s where it was at 0.24. In the second, in time, the
/// speeds moved by 5 to 8 % and the pressure, 0.03 Pa at most, by 16 % (root mean squares).
const BEFORE: [u64; 3] = [0x9aea_9335_1d57_1396, 0xdc01_aafa_55aa_5a59, 0x6a87_6fca_9a98_888c];

#[test]
fn runs_without_ventilation_results_are_unchanged() {
    let f = fingerprints();
    println!("fingerprints {:#x} {:#x} {:#x}", f[0], f[1], f[2]);
    golden::check("runs without ventilation results", f, BEFORE, fingerprints);
}

#[test]
fn plug_flow_ages_as_it_goes() {
    // a 2 m duct with slip sides: the air moves as a plug at U = 0.5 m/s and is x/U old
    let mesh = BlockMesh::new_2d(40, 4, [0.0, 0.0], [2.0, 0.2], 0.1)
        .side(0, "inlet", PatchKind::Patch)
        .side(1, "outlet", PatchKind::Patch)
        .side(2, "bottom", PatchKind::Symmetry)
        .side(3, "top", PatchKind::Symmetry)
        .build()
        .unwrap();
    let setup: Setup = serde_json::from_value(json!({
        "physics": [{"name": "Air", "phases": {"type": "single", "material": "Air"}, "time": "steady", "turbulence": "laminar",
                     "initial": {"type": "uniform", "velocity": [0.5, 0.0, 0.0]}}],
        "regions": [{"name": "Duct", "physics": "Air", "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": [
                        {"name": "Inlet", "surfaces": ["inlet"], "type": "inlet", "speed": 0.5, "direction": [1.0, 0.0, 0.0]},
                        {"name": "Outlet", "surfaces": ["outlet"], "type": "outlet", "pressure": 0.0},
                        {"name": "Sides", "surfaces": ["bottom", "top"], "type": "symmetry"}]}]
    }))
    .unwrap();
    let mut s = FvSolver::new(&ventilated(setup, Ventilation::default()), "Duct", mesh).unwrap();
    run(&mut s, 120, 1.0);
    let tau = cells(&s, "Age of air");
    let cc = s.flow.m.mesh.cell_centres().to_vec();
    let tau_n = 2.0 / 0.5;
    // within half a cell's transit time Δx/2U: the outlet takes what leaves at the last cell's
    // value (zero gradient), first order there, and the age's linear profile along the duct
    // carries that back as an alternation between neighbours
    let worst = cc
        .iter()
        .zip(&tau)
        .map(|(x, t)| (t - x[0] / 0.5).abs())
        .fold(0.0, f64::max);
    assert!(
        worst <= 0.5 * 0.05 / 0.5 + 1e-6,
        "age off x/U by up to {worst} s"
    );
    // neighbours together are on it: their mean is the age at the face between them
    for k in 0..38 {
        let pair = 0.5 * (tau[k] + tau[k + 1]);
        assert!(
            (pair - 0.05 * (k + 1) as f64 / 0.5).abs() < 0.005,
            "cells {k} and {}: {pair}",
            k + 1
        );
    }
    let v = s.ventilation().unwrap();
    let (n, volume, q) = v.nominal(&s.flow).unwrap();
    assert!(
        (n - tau_n).abs() < 1e-9 && (volume - 0.04).abs() < 1e-12 && (q - 0.01).abs() < 1e-12,
        "{n} {volume} {q}"
    );
    // the local air change index is τn/τ
    let index = cells(&s, "Local air change index");
    assert!((index[39] - tau_n / tau[39]).abs() < 1e-12);
    let notes = s.report_lines().join("\n");
    println!("{notes}");
    assert!(
        notes.contains("nominal time constant τn = V/Q = 4.000 s"),
        "{notes}"
    );
    assert!(
        notes.contains("in the air leaving (τn 4.000 s: they agree"),
        "{notes}"
    );
}

#[test]
fn a_tracer_flushed_out_of_a_duct_takes_the_age_with_it() {
    // the step-down (decay) method of measuring the age of air (Sandberg 1981; Sandberg &
    // Sjöberg 1983; Etheridge & Sandberg 1996): the duct starts full of tracer and takes in
    // clean air. What tracer is left at a point at time s is the share of its air older than s,
    // so the area under its decay curve up to t is E[min(age, t)], the age of a run that counts
    // it from the start; the area under the exhaust's curve is τn, as all the tracer leaves
    // with Q. Piston flow at U: each curve is a step at x/U, the age min(x/U, t). The areas are
    // integrated in time as the solver steps (Euler, then BDF2), so the identities hold step by
    // step, up to the limiter of the convection scheme
    let mesh = BlockMesh::new_2d(40, 1, [0.0, 0.0], [2.0, 0.05], 0.1)
        .side(0, "inlet", PatchKind::Patch)
        .side(1, "outlet", PatchKind::Patch)
        .side(2, "bottom", PatchKind::Symmetry)
        .side(3, "top", PatchKind::Symmetry)
        .build()
        .unwrap();
    let setup: Setup = serde_json::from_value(json!({
        "physics": [{"name": "Air", "phases": {"type": "single", "material": "Air"}, "time": "transient", "turbulence": "laminar",
                     "initial": {"type": "uniform", "velocity": [0.5, 0.0, 0.0]},
                     "scalars": [{"name": "Tracer", "diffusivity": 2e-5, "initial": 1.0}]}],
        "regions": [{"name": "Duct", "physics": "Air", "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": [
                        {"name": "Inlet", "surfaces": ["inlet"], "type": "inlet", "speed": 0.5, "direction": [1.0, 0.0, 0.0],
                         "scalars": [{"scalar": "Tracer", "value": 0.0}]},
                        {"name": "Outlet", "surfaces": ["outlet"], "type": "outlet", "pressure": 0.0},
                        {"name": "Sides", "surfaces": ["bottom", "top"], "type": "symmetry"}]}]
    }))
    .unwrap();
    let mut s = FvSolver::new(&ventilated(setup, Ventilation::default()), "Duct", mesh).unwrap();
    let (u, tau_n, dt) = (0.5, 4.0, 0.05);
    let cc = s.flow.m.mesh.cell_centres().to_vec();
    let vol = s.flow.m.mesh.cell_volumes().to_vec();
    let volume: f64 = vol.iter().sum();
    // the duct is L = 2 m long: V/Q = L/U
    let q = volume / tau_n;
    let n = cc.len();
    let ni = s.flow.m.n_internal();
    let tracer = s.flow.scalar_index("Tracer").unwrap();
    let outlet: Vec<usize> = s.flow.m.mesh.patch("outlet").unwrap().faces().collect();
    // x¹ = Δt c¹, then 3xⁿ⁺¹ − 4xⁿ + xⁿ⁻¹ = 2Δt cⁿ⁺¹
    let (mut area, mut before) = (vec![0.0; n], vec![0.0; n]);
    let (mut exhaust, mut exhaust_before) = (0.0, 0.0);
    let worst = |a: &[f64], b: &dyn Fn(usize) -> f64| {
        (0..n).map(|i| (a[i] - b(i)).abs()).fold(0.0, f64::max)
    };
    for step in 1..=120 {
        run(&mut s, 1, dt);
        let t = step as f64 * dt;
        let c = cells(&s, "Tracer");
        let b = &s.flow.scalars[tracer].field.boundary;
        let ce = outlet.iter().map(|f| b[f - ni]).sum::<f64>() / outlet.len() as f64;
        let bdf = |x: f64, x0: f64, c: f64| {
            if step == 1 {
                x + dt * c
            } else {
                (4.0 * x - x0 + 2.0 * dt * c) / 3.0
            }
        };
        let next: Vec<f64> = (0..n).map(|i| bdf(area[i], before[i], c[i])).collect();
        before = std::mem::replace(&mut area, next);
        let e = bdf(exhaust, exhaust_before, ce);
        exhaust_before = std::mem::replace(&mut exhaust, e);
        // all the tracer is either still in the duct or gone out with the exhaust, but for
        // what diffuses out through the inlet against the clean air in the first steps
        // (D/(Δx/2) · A · Δt, 2·10⁻⁵ of the duct's volume a step while the first cell is full)
        let left: f64 = (0..n).map(|i| vol[i] * c[i]).sum();
        assert!(
            (q * exhaust + left - volume).abs() < 1e-4 * volume,
            "t = {t}: {} m³ gone, {left} m³ left",
            q * exhaust
        );
        if step == 40 {
            // halfway: the air that came in is x/U old, the rest as old as the run. The corner
            // at x = Ut is rounded over about a cell (within a cell's transit time Δx/U =
            // 0.1 s), and the convection scheme's limiter treats the tracer's step and the
            // age's corner a little differently (within half of it)
            let tau = cells(&s, "Age of air");
            let piston = worst(&tau, &|i| (cc[i][0] / u).min(t));
            let identity = worst(&tau, &|i| area[i]);
            println!("t = {t} s: age off min(x/U, t) by {piston:.4} s, off the decay curves' areas by {identity:.2e} s");
            assert!(piston < 0.1, "age off min(x/U, t) by {piston} s");
            assert!(
                identity < 0.05,
                "age off the area under the decay curve by {identity} s"
            );
        }
    }
    // after 1.5 τn: every parcel came in after the start, so the age is x/U, the area under the
    // exhaust's curve τn and the mean area τn/2 (air exchange efficiency 100 %)
    let tau = cells(&s, "Age of air");
    let piston = worst(&tau, &|i| cc[i][0] / u);
    let identity = worst(&tau, &|i| area[i]);
    let mean = (0..n).map(|i| vol[i] * area[i]).sum::<f64>() / volume;
    println!("t = 6 s: age off x/U by {piston:.4} s, off the areas by {identity:.2e} s; exhaust area {exhaust:.5} s, mean area {mean:.5} s");
    // within half a cell's transit time Δx/2U = 0.05 s, as in steady plug flow
    assert!(piston < 0.05, "age off x/U by {piston} s");
    assert!(
        identity < 0.05,
        "age off the area under the decay curve by {identity} s"
    );
    assert!(
        (exhaust - tau_n).abs() < 1e-3 * tau_n,
        "exhaust area {exhaust} s"
    );
    assert!(
        (mean - 0.5 * tau_n).abs() < 0.01 * tau_n,
        "mean area {mean} s"
    );
}

/// The step-down in the duct on `n` cells with time steps of half a cell's transit time: how far the
/// age of the air is from its exact value on average over the duct, s, halfway through (min(x/U, t)
/// at t = 2 s, with its corner) and once all the air is new (x/U), and how far the mean area under
/// the decay curves is from τn/2, s.
fn errors_of_the_age(n: usize) -> [f64; 3] {
    let mesh = BlockMesh::new_2d(n, 1, [0.0, 0.0], [2.0, 0.05], 0.1)
        .side(0, "inlet", PatchKind::Patch)
        .side(1, "outlet", PatchKind::Patch)
        .side(2, "bottom", PatchKind::Symmetry)
        .side(3, "top", PatchKind::Symmetry)
        .build()
        .unwrap();
    let setup: Setup = serde_json::from_value(json!({
        "physics": [{"name": "Air", "phases": {"type": "single", "material": "Air"}, "time": "transient", "turbulence": "laminar",
                     "initial": {"type": "uniform", "velocity": [0.5, 0.0, 0.0]},
                     "scalars": [{"name": "Tracer", "diffusivity": 1e-9, "initial": 1.0}]}],
        "regions": [{"name": "Duct", "physics": "Air", "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": [
                        {"name": "Inlet", "surfaces": ["inlet"], "type": "inlet", "speed": 0.5, "direction": [1.0, 0.0, 0.0],
                         "scalars": [{"scalar": "Tracer", "value": 0.0}]},
                        {"name": "Outlet", "surfaces": ["outlet"], "type": "outlet", "pressure": 0.0},
                        {"name": "Sides", "surfaces": ["bottom", "top"], "type": "symmetry"}]}]
    }))
    .unwrap();
    let mut s = FvSolver::new(&ventilated(setup, Ventilation::default()), "Duct", mesh).unwrap();
    let x: Vec<f64> = s.flow.m.mesh.cell_centres().iter().map(|c| c[0]).collect();
    let dt = 2.0 / n as f64;
    let off = |age: &[f64], exact: &dyn Fn(f64) -> f64| age.iter().zip(&x).map(|(a, x)| (a - exact(*x)).abs()).sum::<f64>() / n as f64;
    let (mut area, mut before, mut halfway) = (vec![0.0; n], vec![0.0; n], 0.0);
    for step in 1..=3 * n {
        run(&mut s, 1, dt);
        // the areas in time as the solver steps: Euler first, then BDF2
        let c = cells(&s, "Tracer");
        let next = (0..n).map(|i| if step == 1 { area[i] + dt * c[i] } else { (4.0 * area[i] - before[i] + 2.0 * dt * c[i]) / 3.0 }).collect();
        before = std::mem::replace(&mut area, next);
        if step == n {
            halfway = off(&cells(&s, "Age of air"), &|x| (x / 0.5).min(2.0));
        }
    }
    [halfway, off(&cells(&s, "Age of air"), &|x| x / 0.5), (area.iter().sum::<f64>() / n as f64 - 2.0).abs()]
}

#[test]
fn the_age_of_the_air_converges_with_the_cells_and_the_time_steps() {
    let e = [20, 40, 80].map(errors_of_the_age);
    for (k, what) in ["the age halfway", "the age at the end", "the mean area"].into_iter().enumerate() {
        let e = e.map(|e| e[k]);
        let p: Vec<f64> = e.windows(2).map(|e| (e[0] / e[1]).log2()).collect();
        println!("{what}: errors {} s, orders {p:.2?}", e.map(|e| format!("{e:.2e}")).join(", "));
        assert!(p[1] > 0.9, "{what}: {e:?}, orders {p:?}");
    }
}

/// The step-down in a room, whose air goes round as well as through, on 12`k` × 10`k` cells in steps of
/// 60/`k` s: 2 mm/s through a slot of 0.25 m, so slow that the flow settles, which makes τn 15 000 s.
/// The flow and the age of the air settle in a steady run; a transient one goes on from it, full of
/// tracer and with the age counted from nought, for eight nominal time constants. What is left of the
/// areas under the decay curves after that is the last steps' exponential. Returns, in shares of τn:
/// the area under the exhaust's curve off τn, the largest difference of a cell's area from the age
/// that the transient run counted, and from the steady age, the latter's mean over the cells, and the
/// steady age averaged over the room.
fn step_down_in_a_room(k: usize) -> [f64; 5] {
    let (speed, tau_n, dt) = (0.002, 15_000.0, 60.0 / k as f64);
    let solver = |time: &str| {
        let mut setup = serde_json::to_value(room(time, "laminar", speed)).unwrap();
        setup["physics"][0]["scalars"] = json!([{"name": "Tracer", "diffusivity": 2e-5, "initial": 1.0}]);
        setup["regions"][0]["boundaries"][0]["scalars"] = json!([{"scalar": "Tracer", "value": 0.0}]);
        FvSolver::new(&ventilated(serde_json::from_value(setup).unwrap(), Ventilation::default()), "Room", room_mesh(12 * k, 10 * k)).unwrap()
    };
    let mut steady = solver("steady");
    let mut age = vec![0.0; steady.flow.m.n_cells()];
    let settled = (0..100).any(|_| {
        run(&mut steady, 50, 1.0);
        let now = cells(&steady, "Age of air");
        let moved = now.iter().zip(&age).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
        age = now;
        moved < 1e-4 * tau_n
    });
    assert!(settled, "the steady run does not settle");
    let mut kept = Writer::new();
    steady.save(&mut kept);
    let mut s = solver("transient");
    s.load(&mut Reader::new(kept.finish()).unwrap()).unwrap();
    for (name, value) in [("Tracer", 1.0), ("Age of air", 0.0)] {
        let i = s.flow.scalar_index(name).unwrap();
        s.flow.set_scalar(i, |_| value);
    }
    let (n, ni) = (s.flow.m.n_cells(), s.flow.m.n_internal());
    let tracer = s.flow.scalar_index("Tracer").unwrap();
    let out: Vec<usize> = s.flow.m.mesh.patch("exhaust").unwrap().faces().collect();
    let exhaust = |s: &FvSolver| out.iter().map(|&f| s.flow.flux[f] * s.flow.scalars[tracer].field.boundary[f - ni]).sum::<f64>() / out.iter().map(|&f| s.flow.flux[f]).sum::<f64>();
    // the cells' curves with the exhaust's as the last, their areas in time as the solver steps
    let curves = |s: &FvSolver| cells(s, "Tracer").into_iter().chain([exhaust(s)]).collect::<Vec<f64>>();
    let steps = (8.0 * tau_n / dt).round() as usize;
    let (mut area, mut before, mut last) = (vec![0.0; n + 1], vec![0.0; n + 1], vec![0.0; n + 1]);
    let mut left = vec![0.0; n + 1];
    for step in 1..=steps {
        run_outer(&mut s, dt, 2);
        let c = curves(&s);
        let next = (0..=n).map(|i| if step == 1 { dt * c[i] } else { (4.0 * area[i] - before[i] + 2.0 * dt * c[i]) / 3.0 }).collect();
        before = std::mem::replace(&mut area, next);
        if step == steps - 50 {
            last = c;
        } else if step == steps {
            left = (0..=n).map(|i| c[i] * 50.0 * dt / (last[i] / c[i]).ln()).collect();
        }
    }
    let counted = cells(&s, "Age of air");
    let worst = |f: &dyn Fn(usize) -> f64| (0..n).map(|i| f(i).abs()).fold(0.0, f64::max) / tau_n;
    [
        (area[n] + left[n]) / tau_n - 1.0,
        worst(&|i| area[i] - counted[i]),
        worst(&|i| area[i] + left[i] - age[i]),
        (0..n).map(|i| (area[i] + left[i] - age[i]).abs()).sum::<f64>() / n as f64 / tau_n,
        age.iter().sum::<f64>() / n as f64 / tau_n,
    ]
}

/// The step-down on 12`k` × 10`k` cells, and how far the areas are from the steady age, in shares of τn:
/// the worst cell's and the mean over the cells. On all cells the air leaving is τn old, but for the half
/// per cent of the tracer that spreads out through the supply against the clean air.
fn areas_off_the_steady_age(k: usize) -> [f64; 2] {
    let [exhaust, counted, steady, average, mean] = step_down_in_a_room(k);
    println!("{} x {} cells, in shares of the time constant: area under the exhaust's curve {:.4}, the worst cell's area off the age counted {counted:.1e} and off the steady age {steady:.1e} (mean over the cells {average:.1e}), mean age {mean:.3}", 12 * k, 10 * k, 1.0 + exhaust);
    assert!(exhaust.abs() < 0.01, "the exhaust's area is {exhaust} off");
    assert!(counted < 0.02, "the areas are {counted} off the age counted");
    [steady, average]
}

#[test]
fn the_decay_of_a_tracer_in_a_room_gives_the_age_everywhere() {
    // 0.117 and 0.037, of the flow and not of the age: a steady run and one in time that has come to rest differ in how much the pressure
    // smooths the flow, and since runs in time keep their small eddies they differ more (0.044 and 0.026 in 0.13.0, whose limit was 0.05; 0.093
    // and 0.040 in 0.14.0). With the pressure on a wall that turns the flow in the cells beside it, it was 0.176 and 0.041. The
    // rule for the fall of the speed to a wall (`fv/src/grad/walls.rs`) brings the two nearer to each other and to the age on 96 x 80 cells: by the root
    // mean square they are off by 0.11 and 0.12 on 12 x 10 cells, where they were off by 0.30 and 0.26. Where a wall does not count at all beside a jet
    // the two are less than 0.09 from each other, but 0.15 and 0.17 from that age
    let (coarse, fine) = (areas_off_the_steady_age(1), areas_off_the_steady_age(2));
    assert!(coarse[0] < 0.13 && fine[0] < 0.4 * coarse[0], "{coarse:?} and {fine:?}");
    // (0.040 and 0.009)
    assert!(coarse[1] < 0.045 && fine[1] < 0.3 * coarse[1], "mean over the cells: {coarse:?} and {fine:?}");
}

#[test]
#[ignore = "8 minutes on 4 busy cores"]
fn the_decay_of_a_tracer_in_a_room_on_fine_cells() {
    // 0.013, for the same reason (0.022 before the fall to the walls no longer counted; 0.0072 in 0.13.0, whose limit was 0.01)
    let e = areas_off_the_steady_age(4);
    assert!(e[0] < 0.018 && e[1] < 0.002, "{e:?}");
}

#[test]
fn a_room_lets_its_air_out_as_old_as_its_time_constant() {
    // laminar and slow, so that the steady iterations settle; with CO2 released by a person
    let mut setup = room("steady", "laminar", 0.02);
    setup
        .apply(SetupEdit::AddSpecies {
            physics: "Air".into(),
            component: fluidcraft_case::species::Component::of("CO2"),
        })
        .unwrap();
    let person: fluidcraft_case::species::ReleaseZone = serde_json::from_value(json!(
        {"name": "Person", "gas": "CO2", "mass_flow": 1e-7, "shape": {"type": "box", "min": [1.2, 0.0, 0.0], "max": [1.6, 1.2, 0.1]}}
    ))
    .unwrap();
    setup
        .apply(SetupEdit::SetRelease {
            physics: "Air".into(),
            release: person,
        })
        .unwrap();
    let setup = ventilated(
        setup,
        Ventilation {
            contaminant: Some("co2".into()),
            occupied_zone: OccupiedZone::room(),
            ..Ventilation::default()
        },
    );
    let mut s = FvSolver::new(&setup, "Room", room_mesh(12, 10)).unwrap();
    run(&mut s, 400, 1.0);
    let v = s.ventilation().unwrap();
    let (tau_n, volume, q) = v.nominal(&s.flow).unwrap();
    // Q = 0.02 m/s through the top cell's face, 0.25 m by 0.1 m
    assert!((q - 0.02 * 0.25 * 0.1).abs() < 1e-12 && (volume - 0.75).abs() < 1e-12);
    assert!((tau_n - 1500.0).abs() < 1e-6, "{tau_n}");
    // what leaves: Σ F τ / Σ F over the outflow
    let ni = s.flow.m.n_internal();
    let age = s.flow.scalar("Age of air").unwrap();
    let co2 = s.flow.scalar("CO2 mass fraction").unwrap();
    let exhaust = s.flow.m.mesh.patch("exhaust").unwrap().faces();
    let flow: f64 = exhaust.clone().map(|f| s.flow.flux[f]).sum();
    let tau_e: f64 = exhaust
        .clone()
        .map(|f| s.flow.flux[f] * age.boundary[f - ni])
        .sum::<f64>()
        / flow;
    let c_e: f64 = exhaust
        .map(|f| s.flow.flux[f] * co2.boundary[f - ni])
        .sum::<f64>()
        / flow;
    println!("τ_e {tau_e} s against τn {tau_n} s; CO2 leaving {c_e:e}");
    assert!(
        (tau_e / tau_n - 1.0).abs() < 0.01,
        "the air leaves {tau_e} s old, τn is {tau_n} s"
    );
    // the released gas leaves at ṁ/(ρ Q) above the supply's (none)
    let rho = setup.material("Air").unwrap().density;
    let want = 1e-7 / (rho * q);
    assert!(
        (c_e / want - 1.0).abs() < 0.01,
        "CO2 leaves at {c_e}, the balance says {want}"
    );
    let notes = s.report_lines().join("\n");
    println!("{notes}");
    for want in [
        "air change effectiveness",
        "air exchange efficiency",
        "contaminant CO2: removal effectiveness",
        "occupied zone: up to 1.8 m above the floor, 0.5 m from the walls, 56 of 120 cells",
    ] {
        assert!(notes.contains(want), "no \"{want}\" in\n{notes}");
    }
    assert!(s.cell_values(0, "Local air quality index").is_some());
}

#[test]
fn a_heated_room_reports_comfort_and_condensation() {
    let v = Ventilation {
        comfort: Some(Comfort::default()),
        ..Ventilation::default()
    };
    let mut s = FvSolver::new(
        &ventilated(heated(room("steady", "laminar", 0.2)), v),
        "Room",
        room_mesh(12, 10),
    )
    .unwrap();
    run(&mut s, 30, 1.0);
    let names: Vec<String> = s.names(0).into_iter().map(|i| i.name).collect();
    for f in [
        "Age of air",
        "Local air change index",
        "Relative humidity",
        "Mean radiant temperature",
        "Operative temperature",
        "PMV",
        "PPD",
        "Draught rate",
    ] {
        assert!(names.iter().any(|n| n == f), "no field {f} in {names:?}");
    }
    let (pmv, ppd, t, mrt, top, dr) = (
        cells(&s, "PMV"),
        cells(&s, "PPD"),
        cells(&s, "Temperature"),
        cells(&s, "Mean radiant temperature"),
        cells(&s, "Operative temperature"),
        cells(&s, "Draught rate"),
    );
    let speed: Vec<f64> = (0..t.len())
        .map(|c| {
            (0..3)
                .map(|i| s.flow.u[i].cells[c].powi(2))
                .sum::<f64>()
                .sqrt()
        })
        .collect();
    for c in 0..t.len() {
        assert!((ppd[c] - comfort::ppd(pmv[c])).abs() < 1e-12);
        assert!((0.0..=100.0).contains(&dr[c]));
        if speed[c] < 0.2 {
            assert!((top[c] - 0.5 * (t[c] + mrt[c])).abs() < 1e-9);
        }
    }
    // reports read the comfort fields too
    let probe = fluidcraft_case::solver::ReportSpec {
        id: "pmv".into(),
        quantity: fluidcraft_case::solver::ReportQuantity::VolumeAverage {
            field: "PMV".into(),
            component: 0,
            zone: None,
        },
    };
    assert!(s.sample(&[probe])[0].value.is_finite());
    // next to the cold window the walls look colder than next to the warm left wall
    let cc = s.flow.m.mesh.cell_centres().to_vec();
    let at = |x: f64, y: f64| {
        (0..cc.len())
            .min_by(|&a, &b| {
                ((cc[a][0] - x).hypot(cc[a][1] - y)).total_cmp(&(cc[b][0] - x).hypot(cc[b][1] - y))
            })
            .unwrap()
    };
    let (window, left) = (at(2.9, 1.9), at(0.1, 1.4));
    println!(
        "mean radiant temperature {} K by the window, {} K by the left wall",
        mrt[window], mrt[left]
    );
    assert!(mrt[window] < mrt[left] - 1.0);
    assert!(mrt[window] > 283.0 && mrt[window] < t[window]);
    // 50 % at 21.85 °C has its dew point at 11.0 °C, above the window's 9.85 °C
    let margin = s
        .boundary_values(0, "Dew point margin")
        .unwrap()
        .into_owned();
    let ni = s.flow.m.n_internal();
    let dew = comfort::dew_point(comfort::vapour_pressure(50.0, 295.0 - 273.15)) + 273.15;
    for f in s.flow.m.mesh.patch("window").unwrap().faces() {
        assert!((margin[f - ni] - (283.0 - dew)).abs() < 1e-9);
    }
    let notes = s.report_lines().join("\n");
    println!("{notes}");
    for want in ["thermal comfort in the room (1.2 met, 1 clo; mean radiant temperature from the surface temperatures", "operative temperature in the room", "humidity: relative humidity", "condensation risk: walls colder than the dew point of the air next to them: window on 0.150 m²"] {
        assert!(notes.contains(want), "no \"{want}\" in\n{notes}");
    }
}

#[test]
fn water_vapour_sets_the_humidity() {
    let mut s = FvSolver::new(
        &ventilated(
            moist(heated(room("steady", "laminar", 0.2))),
            Ventilation::default(),
        ),
        "Room",
        room_mesh(12, 10),
    )
    .unwrap();
    run(&mut s, 5, 1.0);
    let (rh, dew, w) = (
        cells(&s, "Relative humidity"),
        cells(&s, "Dew point"),
        cells(&s, "Humidity ratio"),
    );
    let t = cells(&s, "Temperature");
    let y = cells(&s, "H2O mass fraction");
    let (mw, ma) = (
        0.018_015_28,
        fluidcraft_case::species::library_gas("air")
            .unwrap()
            .properties
            .molar_mass,
    );
    for c in 0..t.len() {
        let x = (y[c] / mw) / (y[c] / mw + (1.0 - y[c]) / ma);
        let pv = x * 101_325.0;
        assert!((rh[c] - 100.0 * pv / comfort::saturation_pressure(t[c] - 273.15)).abs() < 1e-9);
        assert!((dew[c] - (comfort::dew_point(pv) + 273.15)).abs() < 1e-9);
        assert!((w[c] - y[c] / (1.0 - y[c])).abs() < 1e-12);
    }
    // the vapour pressure is the one of ASHRAE's psychrometrics for that humidity ratio,
    // p_v = p W / (0.621945 + W): the molar masses of water and air in another form
    let pv = comfort::saturation_pressure(dew[60] - 273.15);
    let want = 101_325.0 * w[60] / (0.621_945 + w[60]);
    println!("relative humidity {:.1} %, dew point {:.2} K, vapour pressure {pv:.1} Pa against {want:.1} Pa", rh[60], dew[60]);
    assert!((pv / want - 1.0).abs() < 1e-3);
}

#[test]
fn the_occupied_zone_of_a_room_and_a_transient_age() {
    // up to 1.8 m and 0.5 m from the walls: 8 of the 12 columns and 7 of the 10 rows; the front
    // and back of the 2D mesh are not trimmed
    let v = Ventilation {
        occupied_zone: OccupiedZone::room(),
        ..Ventilation::default()
    };
    let mut s = FvSolver::new(
        &ventilated(room("transient", "laminar", 0.2), v),
        "Room",
        room_mesh(12, 10),
    )
    .unwrap();
    assert_eq!(
        s.ventilation()
            .unwrap()
            .occupied()
            .iter()
            .filter(|&&o| o)
            .count(),
        56
    );
    // a transient run counts the age from its start: never more than the time run
    run(&mut s, 4, 0.1);
    let tau = cells(&s, "Age of air");
    let top = tau.iter().fold(0.0, |a: f64, b| a.max(*b));
    assert!(top <= 0.4 + 1e-9 && top > 0.3, "{top}");
    // a box that holds no cell is refused, with where and what to do
    let v = Ventilation {
        occupied_zone: OccupiedZone::Box {
            min: [5.0, 0.0, 0.0],
            max: [6.0, 1.0, 1.0],
        },
        ..Ventilation::default()
    };
    let e = FvSolver::new(
        &ventilated(room("steady", "laminar", 0.2), v),
        "Room",
        room_mesh(12, 10),
    )
    .err()
    .expect("refused");
    assert!(
        e.message.contains("holds no cell centre")
            && e.node.unwrap().0.ends_with("ventilation/occupied_zone"),
        "{}",
        e.message
    );
}
