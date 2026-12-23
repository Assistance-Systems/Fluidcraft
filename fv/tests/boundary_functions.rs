// SPDX-License-Identifier: AGPL-3.0-or-later
//! Boundary values that follow functions of the position and the time ("Given as: Function"), against
//! flows and temperatures whose exact solutions are known:
//!
//! * the developed laminar flow between two plates, which stays as the inlet gives it;
//! * a column of fluid in a frictionless channel that speeds up steadily, p₁ − p₂ = ρ L du/dt (the
//!   unsteady Bernoulli equation: F. M. White, *Fluid Mechanics*, §3.5), driven by its inlet's speed,
//!   its flow rate or the total pressure in front of it;
//! * the flow between two plates that a pulsating pressure drives, whose core lags behind the pressure
//!   and whose layers at the walls run ahead of it (J. R. Womersley, *J. Physiol.* 127, 553–563, 1955,
//!   for the pipe; H. Schlichting & K. Gersten, *Boundary-Layer Theory*, §5.3, for the walls' layers);
//! * the temperature wave that a wall whose temperature or heat flux swings sends into a medium at rest,
//!   and the steady temperature over a wall whose heat flux varies along it (H. S. Carslaw & J. C.
//!   Jaeger, *Conduction of Heat in Solids*, 2nd ed., §2.6, §2.9 and §5.3).
//!
//! The pulsating flow and the swinging wall are the validation case `fv-boundary-functions`: they print
//! what they measure as JSON lines.

use fluidcraft_case::params::{Parameter, Values};
use fluidcraft_case::setup::Setup;
use fluidcraft_case::solver::Solver;
use fluidcraft_fv::solver::FvSolver;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::{PatchKind, PolyMesh};
use serde_json::{json, Value};
use std::f64::consts::PI;

const RHO: f64 = 1000.0;
const NU: f64 = 1e-3;
/// ρ c_p, J/(m³ K), and the conductivity, W/(m K): a thermal diffusivity of 1e-4 m²/s.
const RHO_CP: f64 = 4e6;
const CONDUCTIVITY: f64 = 400.0;

/// A 2D channel `l` long (x) and `h` high (y) of `n` cells.
fn channel(n: [usize; 2], l: f64, h: f64) -> PolyMesh {
    let b = BlockMesh::new_2d(n[0], n[1], [0.0, 0.0], [l, h], 0.1);
    let named = [("inlet", PatchKind::Patch), ("outlet", PatchKind::Patch), ("floor", PatchKind::Wall), ("roof", PatchKind::Wall)];
    named.iter().enumerate().fold(b, |b, (i, (name, kind))| b.side(i, name, *kind)).build().unwrap()
}

/// Boundary `name` of the mesh's surface of that name, with functions (field, expression).
fn boundary(name: &str, mut conditions: Value, functions: &[(&str, &str)]) -> Value {
    conditions["name"] = json!(name);
    conditions["surfaces"] = json!([name]);
    conditions["functions"] = functions.iter().map(|(field, e)| json!({"field": field, "expression": e})).collect();
    conditions
}

/// The solver of `mesh` with `boundaries`, their functions read as a run does. It starts at rest.
fn solver(mesh: PolyMesh, time: &str, energy: bool, boundaries: Vec<Value>, parameters: &[Parameter]) -> Result<FvSolver, String> {
    starting(json!({"type": "uniform", "velocity": [0.0, 0.0, 0.0]}), mesh, time, energy, boundaries, parameters)
}

/// [`solver`], starting from `initial`.
fn starting(initial: Value, mesh: PolyMesh, time: &str, energy: bool, boundaries: Vec<Value>, parameters: &[Parameter]) -> Result<FvSolver, String> {
    let mut physics = json!({"name": "Flow", "phases": {"type": "single", "material": "Test fluid"}, "time": time,
                             "turbulence": "laminar", "gravity": null, "initial": initial});
    if energy {
        physics["energy"] = json!({"initial_temperature": 300.0});
    }
    let mut setup: Setup = serde_json::from_value(json!({
        "materials": [{"name": "Test fluid", "density": RHO, "viscosity": RHO * NU,
                       "thermal": {"specific_heat": RHO_CP / RHO, "conductivity": CONDUCTIVITY, "expansion": 0.0002}}],
        "physics": [physics],
        "regions": [{"name": "Channel", "physics": "Flow",
                     "domain": {"x_min": 1.0, "x_max": 1.0, "y_min": 1.0, "y_max": 1.0, "z_min": 1.0, "z_max": 1.0},
                     "boundaries": boundaries}]
    }))
    .unwrap();
    let values = Values::of(parameters);
    for b in setup.regions.0[0].boundaries.0.iter_mut() {
        b.read_functions(&values)?;
    }
    FvSolver::new(&setup, "Channel", mesh).map_err(|e| e.message)
}

/// One time step to convergence, `most` outer iterations at most.
fn step(s: &mut FvSolver, dt: f64, most: usize) {
    s.begin_step(dt).unwrap();
    for _ in 0..most {
        if s.outer_iter(&[]).unwrap().converged {
            break;
        }
    }
    s.end_step().unwrap();
}

/// The value of `of` in every cell with the cell's centre.
fn cells<'a>(s: &'a FvSolver, of: &'a [f64]) -> impl Iterator<Item = ([f64; 3], f64)> + 'a {
    s.flow.m.mesh.cell_centres().iter().copied().zip(of.iter().copied())
}

#[test]
fn a_developed_flow_stays_as_the_inlet_gives_it() {
    let (l, h, u) = (0.4, 0.1, 0.1);
    let inlet = |functions: &[(&str, &str)]| boundary("inlet", json!({"type": "inlet", "speed": u, "direction": [1.0, 0.0, 0.0], "given": "normal"}), functions);
    let outlet = boundary("outlet", json!({"type": "outlet", "pressure": 0.0}), &[]);
    let wall = |name: &str| boundary(name, json!({"type": "wall"}), &[]);
    let run = |inlet: Value| {
        let mut s = solver(channel([20, 20], l, h), "steady", false, vec![inlet, outlet.clone(), wall("floor"), wall("roof")], &[]).unwrap();
        for _ in 0..400 {
            step(&mut s, 1.0, 1);
        }
        s
    };
    let s = run(inlet(&[("speed", "1.5 * value * (1 - (1 - 4 * edge / width)^2)")]));
    assert_eq!(s.function_notes(), ["the function of speed at inlet: 0.01463 m/s to 0.1496 m/s over the surface at the start, mean 0.1001 m/s"]);
    let exact = |y: f64| 6.0 * u * (y / h) * (1.0 - y / h);
    for (x, v) in cells(&s, &s.flow.u[0].cells) {
        assert!((v - exact(x[1])).abs() < 0.015 * 1.5 * u, "at {x:?}: {v} against {}", exact(x[1]));
    }
    // the pressure falls by 12 μ U / H² for each metre, from close behind the inlet on
    let fall = |s: &FvSolver| {
        let row: Vec<_> = cells(s, &s.flow.p.cells).filter(|(x, _)| (x[1] - 0.525 * h).abs() < 0.01 * h && x[0] > 0.04 && x[0] < 0.12).collect();
        let (first, last) = (row.first().unwrap(), row.last().unwrap());
        RHO * (first.1 - last.1) / (last.0[0] - first.0[0])
    };
    let want = 12.0 * RHO * NU * u / (h * h);
    assert!((fall(&s) / want - 1.0).abs() < 0.01, "{} Pa/m against {want}", fall(&s));
    // the same speed all over the inlet has to develop first, which costs more
    let flat = run(inlet(&[]));
    assert!(fall(&flat) > 1.05 * want, "{}", fall(&flat));
}

/// The amplitude and the phase (rad, ahead of cos ωt) of the wave in `samples` (time, value) taken over
/// whole periods, their mean taken off.
fn wave(samples: &[(f64, f64)], omega: f64) -> (f64, f64) {
    let n = samples.len() as f64;
    let part = |f: fn(f64) -> f64| 2.0 / n * samples.iter().map(|(t, v)| v * f(omega * t)).sum::<f64>();
    let (c, s) = (part(f64::cos), part(f64::sin));
    (c.hypot(s), (-s).atan2(c))
}

/// How far a wave (amplitude, phase in rad) is from another at the most: the distance of the two as
/// pointers.
fn apart((a, i): (f64, f64), (b, j): (f64, f64)) -> f64 {
    (a * a + b * b - 2.0 * a * b * (i - j).cos()).max(0.0).sqrt()
}

/// Between plates 2h apart, the speed that the pressure gradient ρ G cos ωt drives, over G/ω, `y` from
/// the middle: the real and imaginary parts of −i (1 − cosh(λy)/cosh(λh)), λ = √(iω/ν).
fn pulsating(y: f64, h: f64, omega: f64) -> (f64, f64) {
    // λ = (1 + i) k: cosh((1 + i) a) = cosh a cos a + i sinh a sin a
    let k = (omega / (2.0 * NU)).sqrt();
    let cosh = |a: f64| (a.cosh() * a.cos(), a.sinh() * a.sin());
    let ((a, b), (c, d)) = (cosh(k * y), cosh(k * h));
    let size = c * c + d * d;
    let (re, im) = (1.0 - (a * c + b * d) / size, -(b * c - a * d) / size);
    (im, -re)
}

/// The flow between two plates under a pressure gradient ρ G (0.2 + cos ωt), at a Womersley number
/// h √(ω/ν) of 5, with `ny` cells from plate to plate and `steps` time steps to the period: the
/// amplitude over G/ω and the phase (degrees ahead) of each row of cells in the fourth period, and how
/// far that wave is from the exact one, over G/ω too.
fn womersley(ny: usize, steps: usize) -> Vec<[f64; 3]> {
    // the mean pressure keeps the flow in one direction, and the run starts from the flow it drives alone
    let (l, half) = (0.2, 0.05);
    let omega = 25.0 * NU / (half * half);
    let period = 2.0 * PI / omega;
    // slow enough that ρu²/2, which the inlet takes off the total pressure, is no part of the fall
    let p = [Parameter::new("G", "1 Pa/m"), Parameter::new("L", "0.2 m"), Parameter::new("omega", format!("{omega} rad/s"))];
    let inlet = boundary("inlet", json!({"type": "total_pressure_inlet", "total_pressure": 1.0}), &[("total_pressure", "G * L * (0.2 + cos(omega * t))")]);
    let outlet = boundary("outlet", json!({"type": "outlet", "pressure": 0.0}), &[]);
    let wall = |name: &str| boundary(name, json!({"type": "wall"}), &[]);
    let mean = json!({"type": "field", "velocity": ["2.5e-4 m/s * (1 - (y / 0.05 m - 1)^2)", "0 m/s", "0 m/s"]});
    let mut s = starting(mean, channel([8, ny], l, 2.0 * half), "transient", false, vec![inlet, outlet, wall("floor"), wall("roof")], &p).unwrap();
    let mut samples: Vec<Vec<(f64, f64)>> = vec![vec![]; ny];
    for n in 1..=4 * steps {
        step(&mut s, period / steps as f64, 10);
        if n > 3 * steps {
            // half the channel down
            for (x, u) in cells(&s, &s.flow.u[0].cells).filter(|(x, _)| (x[0] - 0.5 * l - 0.5 * l / 8.0).abs() < 1e-6) {
                samples[(x[1] / (2.0 * half) * ny as f64) as usize].push((period * n as f64 / steps as f64, u));
            }
        }
    }
    let scale = 1e-3 / omega;
    let row = |(j, of): (usize, &Vec<(f64, f64)>)| {
        let (size, ahead) = wave(of, omega);
        let (re, im) = pulsating((2 * j + 1) as f64 / ny as f64 * half - half, half, omega);
        [size / scale, ahead.to_degrees(), apart((size / scale, ahead), (re.hypot(im), im.atan2(re)))]
    };
    samples.iter().enumerate().map(row).collect()
}

#[test]
fn a_pulsating_pressure_drives_the_flow_of_womersley() {
    let mut coarser = f64::INFINITY;
    for (ny, steps) in [(20, 50), (40, 100)] {
        let rows = womersley(ny, steps);
        let worst = rows.iter().map(|r| r[2]).fold(0.0, f64::max);
        let (middle, quarter) = (rows[ny / 2], rows[ny / 4]);
        println!(
            "{{\"case\": \"boundary_functions\", \"run\": \"pulsating-flow\", \"cells\": {ny}, \"steps\": {steps}, \"amplitude_middle\": {:.4}, \"lag_middle_deg\": {:.2}, \"amplitude_quarter\": {:.4}, \"lag_quarter_deg\": {:.2}, \"worst\": {worst:.4}}}",
            middle[0], -middle[1], quarter[0], -quarter[1]
        );
        assert!(worst < coarser / 3.0, "half the cells and steps: {coarser}, all of them: {worst}");
        coarser = worst;
    }
    assert!(coarser < 0.01, "{coarser}");
}

/// A frictionless channel 2 m long whose fluid speeds up by 0.5 m/s each second.
const LENGTH: f64 = 2.0;
const RATE: f64 = 0.5;

/// The cells of the speeding-up channel from a quarter of its length on. (An inlet with a given speed
/// takes its pressure from the cell behind it, so that the first cells feel less than the whole fall of
/// the pressure and lag.)
fn past_the_inlet<'a>(s: &'a FvSolver, of: &'a [f64]) -> impl Iterator<Item = ([f64; 3], f64)> + 'a {
    cells(s, of).filter(|(x, _)| x[0] > LENGTH / 4.0)
}

fn speeding_up(inlet: Value, outlet: Value) -> FvSolver {
    let slip = |name: &str| boundary(name, json!({"type": "wall", "slip": true}), &[]);
    let p = [Parameter::new("rate", "0.5 m/s2"), Parameter::new("L", "2 m"), Parameter::new("rho", "1000 kg/m3")];
    solver(channel([20, 2], LENGTH, 0.2), "transient", false, vec![inlet, outlet, slip("floor"), slip("roof")], &p).unwrap()
}

#[test]
fn an_inlets_speed_and_an_outlets_pressure_follow_the_time() {
    let inlet = boundary("inlet", json!({"type": "inlet", "speed": 1.0, "direction": [1.0, 0.0, 0.0], "given": "normal"}), &[("speed", "rate * t")]);
    let outlet = boundary("outlet", json!({"type": "outlet", "pressure": 100.0}), &[("pressure", "value + 2000 Pa * t / 1 s")]);
    let mut s = speeding_up(inlet, outlet);
    assert!(s.function_notes().iter().all(|n| n.ends_with("; it changes with time")), "{:?}", s.function_notes());
    for n in 1..=6 {
        step(&mut s, 0.1, 40);
        let t = 0.1 * n as f64;
        for (x, u) in past_the_inlet(&s, &s.flow.u[0].cells) {
            assert!((u - RATE * t).abs() < 0.005 * RATE * t, "t = {t}, {x:?}: {u}");
        }
        for (x, p) in past_the_inlet(&s, &s.flow.p.cells) {
            let want = 100.0 + 2000.0 * t + RHO * RATE * (LENGTH - x[0]);
            assert!((RHO * p - want).abs() < 0.005 * RHO * RATE * LENGTH, "t = {t}, {x:?}: {} against {want}", RHO * p);
        }
    }
}

#[test]
fn a_total_pressure_drives_the_flow_it_should_in_time() {
    // p₀ = ρ (L a + (a t)² / 2) in front of the channel gives u = a t in it
    let inlet = boundary("inlet", json!({"type": "total_pressure_inlet", "total_pressure": 1000.0}), &[("total_pressure", "rho * (L * rate + (rate * t)^2 / 2)")]);
    let outlet = boundary("outlet", json!({"type": "outlet", "pressure": 0.0}), &[]);
    let mut s = speeding_up(inlet, outlet);
    for n in 1..=10 {
        step(&mut s, 0.1, 200);
        let t = 0.1 * n as f64;
        for (x, u) in cells(&s, &s.flow.u[0].cells) {
            assert!((u - RATE * t).abs() < 0.03 * RATE * t, "t = {t}, {x:?}: {u} against {}", RATE * t);
        }
    }
}

#[test]
fn a_flow_rate_follows_the_time() {
    for (kind, field, rate, function) in [
        ("mass_flow_inlet", "mass_flow_rate", 20.0, "value * min(t / 0.5 s, 1)"),
        ("volume_flow_inlet", "volume_flow_rate", 0.02, "t < 0.5 s ? value * t / 0.5 s : value"),
    ] {
        let mut inlet = json!({"type": kind});
        inlet[field] = json!(rate);
        let s = speeding_up(boundary("inlet", inlet, &[(field, function)]), boundary("outlet", json!({"type": "outlet", "pressure": 0.0}), &[]));
        // 20 kg/s of water-like fluid through 0.2 m by 0.1 m: 1 m/s
        let mut s = s;
        for n in 1..=7 {
            step(&mut s, 0.1, 40);
            let want = (0.2 * n as f64).min(1.0);
            for (x, u) in past_the_inlet(&s, &s.flow.u[0].cells) {
                assert!((u - want).abs() < 0.005 * want, "{field}, step {n}, {x:?}: {u} against {want}");
            }
        }
    }
}

/// A box of fluid at rest `l` by `h`, its sides as given (without: no heat through).
fn at_rest(n: [usize; 2], l: f64, h: f64, time: &str, heated: Vec<Value>) -> FvSolver {
    let named = |n: &str| heated.iter().any(|b| b["name"] == n);
    let rest: Vec<Value> = ["inlet", "outlet", "floor", "roof"].iter().filter(|n| !named(n)).map(|n| boundary(n, json!({"type": "wall"}), &[])).collect();
    solver(channel(n, l, h), time, true, heated.into_iter().chain(rest).collect(), &[]).unwrap()
}

/// A slab 12 cm deep of a medium at rest, `n` cells deep, whose surface `wall` swings with a period of
/// 10 s, `steps` time steps each: the depth, the amplitude (K) and the lag (rad) of the temperature in
/// each cell down to 8 cm, over the fourth swing (the start has died away by then).
fn heat_wave(n: usize, steps: usize, wall: Value) -> Vec<[f64; 3]> {
    let mut s = at_rest([n, 1], 0.12, 0.01, "transient", vec![wall]);
    let mut samples: Vec<Vec<(f64, f64)>> = vec![vec![]; n];
    for k in 1..=4 * steps {
        step(&mut s, 10.0 / steps as f64, 3);
        if k > 3 * steps {
            for (x, v) in cells(&s, &s.flow.scalars[0].field.cells) {
                samples[(x[0] / 0.12 * n as f64) as usize].push((10.0 * k as f64 / steps as f64, v));
            }
        }
    }
    let depth = |i: usize| (i as f64 + 0.5) * 0.12 / n as f64;
    let of = |i: usize| {
        let (size, ahead) = wave(&samples[i], 2.0 * PI / 10.0);
        [depth(i), size, -ahead]
    };
    (0..n).filter(|i| depth(*i) < 0.08).map(of).collect()
}

#[test]
fn a_swinging_temperature_or_heat_flux_sends_a_wave_into_the_medium() {
    // T = 300 K + A e^(−kx) cos(ωt − kx), and for the flux q cos ωt, q = √2 λ k A, an eighth of a turn later
    let swing = 10.0;
    let k = (2.0 * PI / 10.0 / (2.0 * CONDUCTIVITY / RHO_CP)).sqrt();
    let q = swing * CONDUCTIVITY * k * 2f64.sqrt();
    let heat = |thermal: Value, function: &str| boundary("inlet", json!({"type": "wall", "thermal": thermal}), &[("thermal.value", function)]);
    let cases = [
        (heat(json!({"type": "temperature", "value": 300.0}), "value + 10 K * cos(2 * pi * t / 10 s)"), 0.0),
        (heat(json!({"type": "heat_flux", "value": q}), "value * cos(2 * pi * t / 10 s)"), PI / 4.0),
    ];
    for ((wall, late), run) in cases.into_iter().zip(["swinging-temperature", "swinging-heat-flux"]) {
        let mut coarser = f64::INFINITY;
        for (n, steps) in [(20, 34), (60, 100)] {
            let cells = heat_wave(n, steps, wall.clone());
            // how far the wave is from the exact one, over the surface's swing
            let worst = cells.iter().map(|c| apart((c[1] / swing, c[2]), ((-k * c[0]).exp(), k * c[0] + late))).fold(0.0, f64::max);
            // the cell whose middle is 21 mm deep on the finer mesh
            let deep = cells.iter().min_by(|a, b| (a[0] - 0.021).abs().total_cmp(&(b[0] - 0.021).abs())).unwrap();
            println!(
                "{{\"case\": \"boundary_functions\", \"run\": \"{run}\", \"cells\": {n}, \"steps\": {steps}, \"depth_mm\": {:.0}, \"amplitude\": {:.4}, \"lag_deg\": {:.2}, \"worst\": {worst:.4}}}",
                1e3 * deep[0],
                deep[1] / swing,
                deep[2].to_degrees()
            );
            assert!(worst < coarser / 4.0, "{run}, a third of the cells and steps: {coarser}, all of them: {worst}");
            coarser = worst;
            if n == 60 {
                assert!(worst < 0.01, "{run}: {worst}");
                assert!((deep[1] / swing - (-k * 0.021).exp()).abs() < 0.005 && (deep[2] - k * 0.021 - late).to_degrees().abs() < 1.0, "{run}: {deep:?}");
            }
        }
    }
}

#[test]
fn a_heat_flux_varies_along_a_wall() {
    // q cos(πx/L) into the floor, the roof held at 300 K, nothing through the ends
    let (l, h) = (0.2, 0.1);
    let floor = boundary("floor", json!({"type": "wall", "thermal": {"type": "heat_flux", "value": 1e5}}), &[("thermal.value", "value * cos(pi * x / 0.2 m)")]);
    let roof = boundary("roof", json!({"type": "wall", "thermal": {"type": "temperature", "value": 300.0}}), &[]);
    let mut s = at_rest([40, 20], l, h, "steady", vec![floor, roof]);
    for _ in 0..300 {
        step(&mut s, 1.0, 1);
    }
    let scale = 1e5 * l / (PI * CONDUCTIVITY);
    for (x, t) in cells(&s, &s.flow.scalars[0].field.cells) {
        let want = 300.0 + scale * (PI * x[0] / l).cos() * (PI * (h - x[1]) / l).sinh() / (PI * h / l).cosh();
        assert!((t - want).abs() < 0.01 * scale, "at {x:?}: {t} against {want}");
    }
    // the wall gives what the function says, and all of it leaves through the roof
    let mesh = &s.flow.m.mesh;
    let fluxes = s.flow.scalar_wall_flux(0, &["floor"]);
    for (f, q) in &fluxes {
        let want = 1e5 * (PI * mesh.face_centres()[*f][0] / l).cos();
        assert!((q * RHO_CP - want).abs() < 1e-6 * 1e5, "{} against {want}", q * RHO_CP);
    }
    let through = |patch: &str| RHO_CP * s.flow.scalar_outflow(0, &[patch]);
    assert!((through("floor") + through("roof")).abs() < 1e-3 * 1e5 * l * 0.1, "{} and {}", through("floor"), through("roof"));
}

#[test]
fn what_cannot_follow_a_function_is_refused_and_a_value_that_is_lost_stops_the_run() {
    let wall = |name: &str, thermal: Value, f: &str| boundary(name, json!({"type": "wall", "thermal": thermal}), &[("thermal.value", f)]);
    let refused = |b: Value| {
        let rest: Vec<Value> = ["inlet", "outlet", "floor", "roof"].iter().filter(|n| b["name"] != **n).map(|n| boundary(n, json!({"type": "wall"}), &[])).collect();
        solver(channel([4, 4], 0.2, 0.1), "transient", true, [vec![b], rest].concat(), &[]).err().expect("refused")
    };
    let t = json!({"type": "temperature", "value": 300.0});
    let e = refused(wall("floor", t.clone(), "20 K * (1 + x / 1 m) - 25 K"));
    assert!(e.contains("somewhere at the start"), "{e}");
    let e = refused(wall("floor", t.clone(), "value * sqrt(0.05 - x / 1 m)"));
    assert!(e.contains("has no value at"), "{e}");
    let mut thin = wall("floor", t.clone(), "value + 1 K * x / 1 m");
    thin["thin_wall"] = json!({"thickness": 0.01, "conductivity": 0.1});
    assert!(refused(thin).contains("behind a thin wall"));
    let mut outlet = boundary("outlet", json!({"type": "outlet", "pressure": 0.0, "target_mass_flow": 1.0}), &[("pressure", "value + 1 Pa * y / 1 m")]);
    assert!(refused(outlet.clone()).contains("target mass flow"));
    outlet["functions"] = json!([]);
    // one that is gone after half a second
    let floor = wall("floor", t, "value + 10 K * sqrt(0.5 - t / 1 s)");
    let mut s = at_rest([4, 4], 0.2, 0.1, "transient", vec![floor]);
    step(&mut s, 0.4, 3);
    let e = s.begin_step(0.4).unwrap_err();
    assert!(e.message.contains("the function of thermal.value at floor has no value at") && e.message.contains("t = 0.8000 s"), "{}", e.message);
    assert!(e.hint.is_some());
}

#[test]
fn a_function_that_says_what_the_number_says_runs_as_the_number() {
    let run = |functions: bool| {
        let f = |field: &'static str, e: &'static str| if functions { vec![(field, e)] } else { vec![] };
        let b = vec![
            boundary("inlet", json!({"type": "inlet", "speed": 0.1, "direction": [1.0, 0.0, 0.0], "thermal": {"type": "temperature", "value": 310.0}}), &[f("speed", "value"), f("thermal.value", "value")].concat()),
            boundary("outlet", json!({"type": "outlet", "pressure": 5.0}), &f("pressure", "value")),
            boundary("floor", json!({"type": "wall", "thermal": {"type": "heat_flux", "value": 2000.0}}), &f("thermal.value", "value")),
            boundary("roof", json!({"type": "wall", "thermal": {"type": "temperature", "value": 290.0}}), &f("thermal.value", "value")),
        ];
        let mut s = solver(channel([12, 8], 0.4, 0.1), "transient", true, b, &[]).unwrap();
        (0..5).for_each(|_| step(&mut s, 0.1, 5));
        s
    };
    let (a, b) = (run(false), run(true));
    let same = |x: &[f64], y: &[f64], size: f64| x.iter().zip(y).all(|(x, y)| (x - y).abs() <= 1e-12 * size);
    assert!(same(&a.flow.u[0].cells, &b.flow.u[0].cells, 0.1) && same(&a.flow.p.cells, &b.flow.p.cells, 0.1));
    assert!(same(&a.flow.scalars[0].field.cells, &b.flow.scalars[0].field.cells, 300.0));
}

/// On the graphics card a function of the position alone gives each face its own value, as on the CPU;
/// one that changes with time keeps the run on the CPU, and the run says why.
#[cfg(feature = "gpu")]
#[test]
fn a_function_of_the_position_alone_runs_on_the_graphics_card() {
    if !fluidcraft_fv::gpu::context().is_ok_and(|c| c.supports(fluidcraft_fv::gpu::Precision::F64)) {
        println!("skipped: no GPU adapter with 64-bit floats; try WGPU_BACKEND=vulkan with a software device such as lavapipe");
        return;
    }
    let make = |time: &str, speed: &str| {
        let inlet = boundary("inlet", json!({"type": "inlet", "speed": 0.1, "direction": [1.0, 0.0, 0.0], "given": "normal"}), &[("speed", speed)]);
        let outlet = boundary("outlet", json!({"type": "outlet", "pressure": 0.0}), &[("pressure", "value + 2 Pa * y / 0.1 m")]);
        let wall = |name: &str| boundary(name, json!({"type": "wall"}), &[]);
        solver(channel([12, 10], 0.4, 0.1), time, false, vec![inlet, outlet, wall("floor"), wall("roof")], &[]).unwrap()
    };
    const DEVELOPED: &str = "1.5 * value * (1 - (1 - 4 * edge / width)^2)";
    let (mut cpu, mut gpu) = (make("steady", DEVELOPED), make("steady", DEVELOPED));
    gpu.use_gpu(false, true).unwrap_or_else(|e| panic!("{e}"));
    // (to the end: on the way the two linear solvers stop at different places)
    for _ in 0..300 {
        step(&mut cpu, 1.0, 1);
        step(&mut gpu, 1.0, 1);
    }
    assert!(gpu.gpu_active(), "it left the device");
    let apart = |a: &[f64], b: &[f64]| a.iter().zip(b).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
    let (du, dp) = (apart(&cpu.flow.u[0].cells, &gpu.flow.u[0].cells), apart(&cpu.flow.p.cells, &gpu.flow.p.cells));
    assert!(du < 1e-6 * 0.1 && dp < 1e-6 * 0.01, "speed {du:e}, pressure {dp:e}");
    // the outlet's pressure is not the same all over it, and the flow bends for it
    let last = |f: &[f64]| cells(&cpu, f).filter(|(x, _)| x[0] > 0.38).map(|(_, v)| v).fold(0.0, |m: f64, v| m.max(v.abs()));
    assert!(last(&cpu.flow.u[1].cells) > 1e-4, "{}", last(&cpu.flow.u[1].cells));
    let ramp = "value * min(t / 1 s, 1)";
    assert!(make("steady", ramp).use_gpu(false, true).is_ok(), "a steady run takes it at time 0");
    let e = make("transient", ramp).use_gpu(false, true).unwrap_err();
    assert!(e.contains("boundary values that follow time"), "{e}");
}
