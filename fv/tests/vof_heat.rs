// SPDX-License-Identifier: AGPL-3.0-or-later
//! Heat in free-surface runs ([`fluidcraft_fv::vof::heat`]) and evaporation and condensation at
//! the free surface ([`fluidcraft_fv::vof::lee`]), built from case files as a user's run is:
//!
//! * conduction across a layer of water under air against the exact series resistance, with the
//!   surface on a face and inside a cell;
//! * the energy of a sloshing tank with closed adiabatic walls conserved to round-off, and its
//!   temperature bounded;
//! * natural convection under a free surface from a hot and a cold wall (with the Boussinesq
//!   force inside each fluid), and none without it;
//! * a run with heat whose flow is bit for bit the plain free-surface run's;
//! * the one-dimensional Stefan problem: a vapour layer growing on a superheated wall at the
//!   rate of the exact solution (V. Alexiades & A. D. Solomon, *Mathematical Modeling of Melting
//!   and Freezing Processes*, Hemisphere 1993, ch. 2; S. W. J. Welch & J. Wilson, J. Comput.
//!   Phys. 160 (2000) 662–682), with mass and energy conserved.
//!
//! Run with `cargo test -p fluidcraft-fv --profile fast --test vof_heat`.

mod golden;

use fluidcraft_case::setup::Setup;
use fluidcraft_case::solver::Solver;
use fluidcraft_fv::vof::case::free_surface_run;
use fluidcraft_fv::vof::FreeSurfaceRun;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::PatchKind;
use serde_json::{json, Value};

fn setup(physics: Value, boundaries: Value) -> Setup {
    serde_json::from_value(json!({
        "physics": [physics],
        "regions": [{"name": "Tank", "physics": "Flow",
                     "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": boundaries}]
    }))
    .unwrap()
}

fn step(run: &mut FreeSurfaceRun, dt: f64) {
    run.begin_step(dt).unwrap();
    run.outer_iter(&[]).unwrap();
    run.end_step().unwrap();
}

/// A column one cell wide: water below `level`, air above, the floor at `t_floor` K and the lid
/// at `t_lid` K. Returns the run and the exact heat flux and temperature profile.
fn layer(n: usize, level: f64) -> (FreeSurfaceRun, f64, impl Fn(f64) -> f64) {
    let (h, t_floor, t_lid) = (0.01, 310.0, 290.0);
    let s = setup(
        json!({"name": "Flow", "phases": {"type": "free_surface", "liquid": "Water", "gas": "Air"}, "time": "transient",
               "turbulence": "laminar", "gravity": [0.0, -9.81, 0.0], "initial": {"type": "calm_water", "level": level},
               "energy": {"initial_temperature": 300.0}}),
        json!([
            {"name": "Floor", "surfaces": ["bottom"], "type": "wall", "slip": false, "thermal": {"type": "temperature", "value": t_floor}},
            {"name": "Lid", "surfaces": ["top"], "type": "wall", "slip": false, "thermal": {"type": "temperature", "value": t_lid}},
            {"name": "Sides", "surfaces": ["left", "right"], "type": "wall", "slip": true}
        ]),
    );
    let mesh = BlockMesh::new_2d(1, n, [0.0, 0.0], [0.002, h], 0.002)
        .side(0, "left", PatchKind::Wall)
        .side(1, "right", PatchKind::Wall)
        .side(2, "bottom", PatchKind::Wall)
        .side(3, "top", PatchKind::Wall)
        .build()
        .unwrap();
    let (run, _) = free_surface_run(&s, "Tank", mesh).unwrap();
    let (kl, kg) = (0.598, 0.0253);
    let q = (t_floor - t_lid) / (level / kl + (h - level) / kg);
    let ti = t_floor - q * level / kl;
    let exact = move |y: f64| if y < level { t_floor - q * y / kl } else { ti - q * (y - level) / kg };
    (run, q, exact)
}

#[test]
fn conduction_across_a_layer_of_water_under_air_is_the_series_resistance() {
    // the surface on a face (level 4 mm on 0.5 mm cells), then inside a cell (4.25 mm)
    for level in [0.004, 0.00425] {
        let (mut run, q, exact) = layer(20, level);
        // the slowest mode (the water layer between the floor and the air) decays in about a
        // minute: 60 steps of 20 s reach the steady state to about 1e-6
        for _ in 0..60 {
            step(&mut run, 20.0);
        }
        let s = &run.solver;
        let h = s.heat.as_ref().unwrap();
        // the heat flux through the floor and the lid: the series resistance's, both ways
        let ni = s.m.n_internal();
        let patches = s.m.mesh.patches();
        let flux_of = |name: &str| {
            let p = patches.iter().find(|p| p.name == name).unwrap();
            let fl: Vec<f64> = p.faces().map(|f| h.wall_flux[f - ni]).collect();
            fl.iter().sum::<f64>() / fl.len() as f64
        };
        let (q_floor, q_lid) = (flux_of("bottom"), flux_of("top"));
        // the series resistance of the layers the run holds (round-off velocities move the
        // surface by a fraction of a micrometre over the run)
        let cc = s.m.mesh.cell_centres();
        let dy = 0.01 / s.m.n_cells() as f64;
        let r: f64 = s.alpha.cells.iter().map(|a| dy * (a / 0.598 + (1.0 - a) / 0.0253)).sum();
        let q_layers = 20.0 / r;
        assert!((q_layers - q).abs() < 1e-5 * q, "level {level}: the surface moved: {q_layers} against {q}");
        // (to the 1e-5 that the transient of 60 steps leaves)
        assert!((q_floor - q_layers).abs() < 1e-5 * q, "level {level}: floor {q_floor} W/m², series resistance {q_layers}");
        assert!((q_lid + q_layers).abs() < 1e-5 * q, "level {level}: lid {q_lid} W/m², series resistance {}", -q_layers);
        // every cell that one fluid fills has the exact temperature
        for (c, x) in cc.iter().enumerate().take(s.m.n_cells()) {
            let a = s.alpha.cells[c];
            if a > 1e-3 && a < 1.0 - 1e-3 {
                continue;
            }
            let t = h.t.cells[c];
            assert!((t - exact(x[1])).abs() < 1e-4, "level {level}: cell at y = {}: {t} K, exact {}", x[1], exact(x[1]));
        }
        // the fluids stayed at rest
        assert!(run.solver.u[1].cells.iter().all(|v| v.abs() < 1e-9));
        assert!(run.report_lines().iter().any(|l| l.contains("energy balance error")));
    }
}

/// A closed square tank with adiabatic walls, water up to `level` on the left, air above.
fn tank(n: usize, buoyancy: bool, walls: Value) -> FreeSurfaceRun {
    let s = setup(
        json!({"name": "Flow", "phases": {"type": "free_surface", "liquid": "Water", "gas": "Air"}, "time": "transient",
               "turbulence": "laminar", "gravity": [0.0, -9.81, 0.0], "initial": {"type": "calm_water", "level": 0.07},
               "energy": {"initial_temperature": 300.0, "buoyancy": buoyancy}}),
        walls,
    );
    let mesh = BlockMesh::new_2d(n, n, [0.0, 0.0], [0.1, 0.1], 0.01)
        .side(0, "left", PatchKind::Wall)
        .side(1, "right", PatchKind::Wall)
        .side(2, "bottom", PatchKind::Wall)
        .side(3, "top", PatchKind::Wall)
        .build()
        .unwrap();
    free_surface_run(&s, "Tank", mesh).unwrap().0
}

#[test]
fn a_sloshing_tank_keeps_its_energy_to_round_off_and_its_temperature_bounded() {
    let mut run = tank(16, false, json!([{"name": "Walls", "surfaces": ["left", "right", "bottom", "top"], "type": "wall", "slip": false}]));
    // a dam of warm water on the left, cool air: the water slumps and sloshes
    run.solver.set_water(|x| x[0] < 0.05 && x[1] < 0.07);
    {
        let m = &run.solver.m;
        let h = run.solver.heat.as_mut().unwrap();
        h.set_temperature(m, |x| if x[1] < 0.07 && x[0] < 0.05 { 320.0 + 50.0 * x[1] } else { 290.0 - 30.0 * x[0] });
        let alpha = run.solver.alpha.cells.clone();
        let h = run.solver.heat.as_mut().unwrap();
        h.reset_monitor(&run.solver.m, &alpha);
    }
    let (lo, hi) = {
        let t = &run.solver.heat.as_ref().unwrap().t.cells;
        (t.iter().cloned().fold(f64::INFINITY, f64::min), t.iter().cloned().fold(f64::NEG_INFINITY, f64::max))
    };
    for _ in 0..25 {
        let dt = run.max_dt().unwrap();
        step(&mut run, dt);
    }
    let s = &run.solver;
    assert!(s.time > 0.0 && s.u[0].cells.iter().any(|u| u.abs() > 1e-3), "the water moved");
    let h = s.heat.as_ref().unwrap();
    let (err, rel) = h.energy_error(&s.m, &s.alpha.cells);
    assert!(rel.abs() < 1e-10, "energy error {err} J ({rel:e} of the energy)");
    assert_eq!(h.boundary_heat, 0.0);
    // bounded: no new extremes
    for &t in &h.t.cells {
        assert!(t >= lo - 1e-9 && t <= hi + 1e-9, "{t} outside [{lo}, {hi}]");
    }
}

#[test]
fn a_hot_wall_stirs_the_water_under_the_free_surface_only_with_buoyancy() {
    let walls = json!([
        {"name": "Hot", "surfaces": ["left"], "type": "wall", "slip": false, "thermal": {"type": "temperature", "value": 320.0}},
        {"name": "Cold", "surfaces": ["right"], "type": "wall", "slip": false, "thermal": {"type": "temperature", "value": 280.0}},
        {"name": "Floor and lid", "surfaces": ["bottom", "top"], "type": "wall", "slip": false}
    ]);
    let mut speeds = vec![];
    for buoyancy in [true, false] {
        let mut run = tank(16, buoyancy, walls.clone());
        let v0 = run.solver.water_volume();
        for _ in 0..40 {
            step(&mut run, 0.02);
        }
        let s = &run.solver;
        let h = s.heat.as_ref().unwrap();
        // heat came in at the hot wall and left at the cold one; bounded by the wall temperatures
        assert!(h.last.min >= 280.0 - 1e-9 && h.last.max <= 320.0 + 1e-9, "{:?}", h.last);
        assert!(h.boundary_heat.abs() < 1e3, "{}", h.boundary_heat);
        assert!((s.water_volume() - v0).abs() < 1e-9 * v0);
        // in the water: rising at the hot wall, sinking at the cold one
        let cc = s.m.mesh.cell_centres();
        let (mut up_hot, mut up_cold) = (0.0, 0.0);
        for (c, x) in cc.iter().enumerate().take(s.m.n_cells()) {
            if s.alpha.cells[c] > 0.99 && x[1] > 0.02 && x[1] < 0.05 {
                if x[0] < 0.01 {
                    up_hot += s.u[1].cells[c];
                } else if x[0] > 0.09 {
                    up_cold += s.u[1].cells[c];
                }
            }
        }
        let max_speed = (0..s.m.n_cells()).filter(|&c| s.alpha.cells[c] > 0.99).map(|c| s.u[0].cells[c].hypot(s.u[1].cells[c])).fold(0.0, f64::max);
        if buoyancy {
            assert!(up_hot > 0.0 && up_cold < 0.0, "hot wall {up_hot}, cold wall {up_cold}");
        }
        speeds.push(max_speed);
        let notes = run.report_lines().join("\n");
        assert!(notes.contains("heat (free surface)"), "{notes}");
    }
    // the fluids' own densities do not change with temperature: no convection without buoyancy
    assert!(speeds[0] > 1e-4, "{speeds:?}");
    assert!(speeds[1] < 1e-3 * speeds[0], "{speeds:?}");
}

/// FNV-1a over the bits of every value.
fn hash(values: &[&[f64]]) -> u64 {
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    for v in values {
        for x in v.iter() {
            for b in x.to_bits().to_le_bytes() {
                h ^= b as u64;
                h = h.wrapping_mul(0x0100_0000_01b3);
            }
        }
    }
    h
}

/// The hash of `vof_unchanged.rs`: the plain free-surface channel after 30 steps, on the reference
/// machine's floating point (see `golden/mod.rs`).
/// Taken again on 2026-12-25 (it was 0xf4554c5fe509cd21), when the free-surface solver learnt to
/// handle slanted cells and thick liquids: this run has neither, and every field is the same within
/// 3·10⁻¹⁴ of itself. And on 2026-12-30 (it was 0xe71c80bb03016fb1), when a cell beside a wall, a
/// symmetry plane or an inlet took the part of its velocity that goes across them from the fluxes
/// (`vof_walls.rs`): the velocities moved by 0.035 m/s of 0.40 (root mean squares), 88 % of the square
/// of that in the cells along the channel's sides. Once more the same day (it was 0xba46272ee03a35df), when a
/// face between water and air took each fluid's share of the way between the centres, and the water of every cell
/// its own weight (`vof_faces.rs`): the velocities moved by 0.031 m/s in the water and 0.070 m/s in the air. And on
/// 2026-12-31 (it was 0xe4de15b7166eb9b0), when what convection takes to the faces left out the fall to the speed of the
/// floor (`vof_walls.rs`): the velocities moved by 0.010 of 0.36 m/s in the water (root mean squares).
const GOLDEN: u64 = 0x990d56dcc7369f07;

/// The plain free-surface channel of `vof_unchanged.rs` after 30 steps, with `energy` as the physics'
/// heat (None: without heat), and the hash of its flow.
fn plain_channel(energy: &Option<Value>) -> (FreeSurfaceRun, u64) {
    let mut phys = json!({"name": "Flow", "phases": {"type": "free_surface", "liquid": "Water", "gas": "Air"}, "time": "transient",
                 "turbulence": "laminar", "gravity": [0.0, -9.81, 0.0], "initial": {"type": "calm_water", "level": 0.12}});
    if let Some(e) = energy {
        phys["energy"] = e.clone();
    }
    let s: Setup = serde_json::from_value(json!({
        "physics": [phys],
        "regions": [{"name": "Channel", "physics": "Flow",
                     "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": [
                        {"name": "Inflow", "surfaces": ["inlet"], "type": "inlet", "speed": 0.5, "direction": [1.0, 0.0, 0.0]},
                        {"name": "Outflow", "surfaces": ["outlet"], "type": "calm_sea", "level": 0.12, "pressure": 0.0},
                        {"name": "Floor", "surfaces": ["bottom"], "type": "wall", "slip": false},
                        {"name": "Top", "surfaces": ["top"], "type": "outlet", "pressure": 0.0}]}]
    }))
    .unwrap();
    let mesh = BlockMesh::new_2d(24, 12, [0.0, 0.0], [0.6, 0.3], 0.025)
        .side(0, "inlet", PatchKind::Patch)
        .side(1, "outlet", PatchKind::Patch)
        .side(2, "bottom", PatchKind::Wall)
        .side(3, "top", PatchKind::Patch)
        .build()
        .unwrap();
    let (mut run, _) = free_surface_run(&s, "Channel", mesh).unwrap();
    assert_eq!(run.solver.heat.is_some(), energy.is_some());
    let mut steps = vec![];
    for _ in 0..30 {
        let dt = run.max_dt().unwrap();
        steps.push(dt);
        step(&mut run, dt);
    }
    let s = &run.solver;
    let h = hash(&[&steps, &s.alpha.cells, &s.u[0].cells, &s.u[1].cells, &s.u[2].cells, &s.p_rgh.cells, &s.flux]);
    (run, h)
}

#[test]
fn the_flow_of_a_run_without_heat_and_of_one_with_heat_but_no_buoyancy_is_unchanged_bit_for_bit() {
    for energy in [None, Some(json!({"initial_temperature": 293.15}))] {
        let (run, h) = plain_channel(&energy);
        golden::check(&format!("energy {energy:?}: the flow ({h:#018x})"), h, GOLDEN, || plain_channel(&None).1);
        if let Some(heat) = &run.solver.heat {
            // a uniform temperature stays uniform through inflow, outflow and the moving surface
            assert!(heat.t.cells.iter().all(|t| (t - 293.15).abs() < 1e-9), "{:?}", heat.last);
        }
    }
}

/// erf(x) by the series (|x| < 3) and the asymptotic expansion beyond, to 1e-12 for the
/// arguments here.
fn erf(x: f64) -> f64 {
    if x.abs() > 3.0 {
        return x.signum();
    }
    // Maclaurin series: 2/√π Σ (−1)ⁿ x^(2n+1) / (n! (2n+1))
    let mut term = x;
    let mut sum = x;
    for n in 1..100 {
        term *= -x * x / n as f64;
        let add = term / (2 * n + 1) as f64;
        sum += add;
        if add.abs() < 1e-17 {
            break;
        }
    }
    2.0 / std::f64::consts::PI.sqrt() * sum
}

/// The root β of β exp(β²) erf(β) = St/√π of the one-phase Stefan problem (Alexiades &
/// Solomon 1993, ch. 2), by bisection.
fn stefan_beta(st: f64) -> f64 {
    let f = |b: f64| b * (b * b).exp() * erf(b) - st / std::f64::consts::PI.sqrt();
    let (mut lo, mut hi) = (1e-9, 2.0);
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if f(mid) > 0.0 {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    0.5 * (lo + hi)
}

/// The Stefan problem of evaporation on `n` cells: water at 1 atm against a wall 10 K above
/// saturation (Welch & Wilson 2000, with water's properties). The vapour layer grows as
/// s = 2 β √(α_v t), the liquid at saturation pushed out of the open end at nearly the
/// interface speed. Gravity points from the wall into the liquid, so the calm water level puts
/// the vapour at the wall; it plays no other part. Starts from the exact solution when the
/// layer is a quarter of a millimetre thick and runs until it is three times as thick; returns
/// the run, the layer's thickness Σ (1 − α) V / A and the exact one, and the vapour volume at
/// the start.
fn stefan(n: usize) -> (FreeSurfaceRun, f64, f64, f64) {
    let (length, s0, superheat) = (0.002, 0.00025, 10.0);
    let mut s = setup(
        json!({"name": "Flow", "phases": {"type": "free_surface", "liquid": "Water at 100 °C", "gas": "Steam at 100 °C"}, "time": "transient",
               "turbulence": "laminar", "gravity": [9.81, 0.0, 0.0], "initial": {"type": "calm_water", "level": -s0},
               "energy": {"initial_temperature": 373.124}, "evaporation": {}}),
        json!([
            {"name": "Hot wall", "surfaces": ["left"], "type": "wall", "slip": false, "thermal": {"type": "temperature", "value": 373.124 + superheat}},
            {"name": "Open end", "surfaces": ["right"], "type": "outlet", "pressure": 0.0},
            {"name": "Sides", "surfaces": ["bottom", "top"], "type": "wall", "slip": true}
        ]),
    );
    s.refresh_auto();
    let ev = s.physics.0[0].evaporation.clone().unwrap();
    let (t_sat, latent) = (ev.saturation_temperature.value, ev.latent_heat.value);
    assert!((t_sat - 373.124).abs() < 2e-3 && (latent - 2.2567e6).abs() < 2e3, "{t_sat} K, {latent} J/kg");
    let mesh = BlockMesh::new_2d(n, 1, [0.0, 0.0], [length, length / n as f64], length / n as f64)
        .side(0, "left", PatchKind::Wall)
        .side(1, "right", PatchKind::Patch)
        .side(2, "bottom", PatchKind::Wall)
        .side(3, "top", PatchKind::Wall)
        .build()
        .unwrap();
    let (mut run, _) = free_surface_run(&s, "Tank", mesh).unwrap();
    // the steam's properties (the built-in material's) and the exact solution
    let (rho_v, cp_v, k_v) = (0.5976, 2080.0, 0.0251);
    let alpha_v = k_v / (rho_v * cp_v);
    let beta = stefan_beta(cp_v * superheat / latent);
    let t0 = (s0 / (2.0 * beta)).powi(2) / alpha_v;
    let tw = t_sat + superheat;
    {
        let m = &run.solver.m;
        let h = run.solver.heat.as_mut().unwrap();
        h.set_temperature(m, |x| if x[0] < s0 { tw - superheat * erf(x[0] / (2.0 * (alpha_v * t0).sqrt())) / erf(beta) } else { t_sat });
        let alpha = run.solver.alpha.cells.clone();
        let h = run.solver.heat.as_mut().unwrap();
        h.reset_monitor(&run.solver.m, &alpha);
    }
    let area = (length / n as f64).powi(2);
    let v0 = vapour(&run);
    assert!((v0 / area - s0).abs() < 1e-12, "the start: {} m", v0 / area);
    let t_end = 9.0 * t0;
    let mut t = 0.0;
    while t < t_end - t0 - 1e-12 {
        let dt = run.max_dt().unwrap().min(t_end - t0 - t);
        step(&mut run, dt);
        t += dt;
    }
    let thickness = vapour(&run) / area;
    let exact = 2.0 * beta * (alpha_v * t_end).sqrt();
    println!(
        "{n} cells, β = {beta:.5}, t0 = {t0:.4} s: layer {thickness:.4e} m at {t_end:.3} s, exact {exact:.4e} m ({:.2} % of the growth)",
        100.0 * (thickness - exact) / (exact - s0)
    );
    (run, thickness, exact, v0)
}

/// Vapour volume Σ (1 − α) V, m³.
fn vapour(run: &FreeSurfaceRun) -> f64 {
    run.solver.alpha.cells.iter().zip(run.solver.m.mesh.cell_volumes()).map(|(a, v)| (1.0 - a) * v).sum::<f64>()
}

#[test]
fn a_vapour_layer_grows_on_a_superheated_wall_as_the_stefan_problem_says() {
    let s0 = 0.00025;
    // with the automatic coefficients the error falls with the mesh: about 5 % of the growth
    // on 20 cells (5 across the layer at the start), 2 % on 40, under 1 % on 80
    let (_, coarse, exact, _) = stefan(20);
    let (run, thickness, exact40, v0) = stefan(40);
    assert_eq!(exact, exact40);
    let (err20, err40) = ((coarse - exact) / (exact - s0), (thickness - exact) / (exact - s0));
    assert!(err40.abs() < 0.03 && err20.abs() < 0.06 && err40.abs() < 0.6 * err20.abs(), "{err20} on 20 cells, {err40} on 40");
    let rho_v = 0.5976;
    let h = run.solver.heat.as_ref().unwrap();
    let lee = h.lee.as_ref().unwrap();
    assert!(lee.evaporation > 100.0 && lee.condensation > lee.evaporation, "the automatic coefficients: {} and {}", lee.evaporation, lee.condensation);
    // mass: the vapour made is the vapour the domain gained, but for any liquid that keeping α
    // inside [0, 1] made up (which takes the room of vapour), and that is round-off
    let gained = (vapour(&run) - v0) * rho_v;
    let made = lee.evaporated - lee.condensed - lee.vapour_outflow;
    assert!((gained - (made - rho_v * lee.clipped)).abs() < 1e-9 * made, "vapour gained {gained} kg, made {made} kg, clipped {} m³", lee.clipped);
    assert!(rho_v * lee.clipped.abs() < 1e-9 * made, "clipped {} m³ of liquid", lee.clipped);
    assert!(lee.evaporated > 0.0 && lee.condensed < 1e-6 * lee.evaporated);
    // the liquid pushed out of the open end
    let pushed = run.solver.mass_monitor().1;
    assert!(pushed > 0.0, "{pushed}");
    // energy: what came in through the hot wall is in the vapour's latent and sensible heat
    let (e, rel) = h.energy_error(&run.solver.m, &run.solver.alpha.cells);
    assert!(rel.abs() < 1e-9, "energy error {e} J ({rel:e})");
    let notes = run.report_lines().join("\n");
    assert!(notes.contains("kg evaporated") && notes.contains("automatic for the smallest cell"), "{notes}");
    use fluidcraft_case::FieldSource;
    assert!(run.solver.names(0).iter().any(|f| f.name == "Mass transfer rate"));
    assert!(run.solver.cell_values(0, "Mass transfer rate").unwrap().iter().any(|r| *r > 0.0));
}
