// SPDX-License-Identifier: AGPL-3.0-or-later
//! The Eulerian model's second round: a population balance (bubble sizes that change by break-up
//! and coalescence), heat between the phases and gas that expands. Runs without the new options
//! are unchanged bit for bit; the options are checked against what is exact for them.

mod golden;

use fluidcraft_case::field::FieldSource;
use fluidcraft_case::setup::Setup;
use fluidcraft_case::solver::{step_coupled, Solver};
use fluidcraft_fv::eulerian::case::{eulerian_run, EulerianRun};
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::PatchKind;
use serde_json::{json, Value};

/// A 2-D column `w` × `h` m of `nx` × `ny` cells: sides "left", "right", "bottom", "top".
fn column(nx: usize, ny: usize, w: f64, h: f64) -> fluidcraft_mesh::PolyMesh {
    BlockMesh::new_2d(nx, ny, [0.0, 0.0], [w, h], 0.01)
        .side(0, "left", PatchKind::Wall)
        .side(1, "right", PatchKind::Wall)
        .side(2, "bottom", PatchKind::Wall)
        .side(3, "top", PatchKind::Wall)
        .build()
        .unwrap()
}

/// Water at rest under gravity with the Eulerian model `eulerian`, extra physics settings
/// `extra` (merged in) and the boundaries `boundaries`.
fn setup(eulerian: Value, extra: Value, boundaries: Value) -> Setup {
    let mut phys = json!({"name": "Water", "phases": {"type": "single", "material": "Water"}, "time": "transient", "turbulence": "laminar",
                          "gravity": [0.0, -9.80665, 0.0], "initial": {"type": "uniform", "velocity": [0.0, 0.0, 0.0]},
                          "eulerian": eulerian});
    for (k, v) in extra.as_object().unwrap() {
        phys[k] = v.clone();
    }
    serde_json::from_value(json!({
        "physics": [phys],
        "regions": [{"name": "Column", "physics": "Water",
                     "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": boundaries}]
    }))
    .unwrap()
}

/// FNV-1a over the bits of every cell and boundary field the run shows (less the fields later
/// versions added for every run: the Courant number, the wall shear stress and the boundary
/// faces' velocity, pressure and mass flux).
fn fingerprint(run: &EulerianRun) -> u64 {
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    let mut eat = |v: &[f64]| {
        for x in v {
            for b in x.to_bits().to_le_bytes() {
                h ^= b as u64;
                h = h.wrapping_mul(0x0000_0100_0000_01b3);
            }
        }
    };
    let f = run.fields();
    for info in f.names(0).into_iter().filter(|i| i.name != "Courant number" && i.name != "Wall shear stress") {
        eat(&f.cell_values(0, &info.name).unwrap());
    }
    for info in f.boundary_names(0).into_iter().filter(|i| !["Velocity", "Pressure", "Mass flux"].contains(&i.name.as_str())) {
        eat(&f.boundary_values(0, &info.name).unwrap());
    }
    h
}

fn advance(run: &mut EulerianRun, steps: usize, dt_max: f64) {
    for _ in 0..steps {
        let dt = run.max_dt().unwrap().min(dt_max);
        step_coupled(run, &mut [], dt, 1, 0.0).unwrap();
    }
}

/// A one-diameter bubble column: air from a sparger, degassing top, laminar.
fn one_diameter_column() -> u64 {
    let s = setup(
        json!({"phases": [{"name": "Air", "material": {"type": "bubbles", "gas": "air"}, "diameter": 0.004}]}),
        json!({}),
        json!([{"name": "Sparger", "surfaces": ["bottom"], "type": "inlet", "speed": 0.0, "direction": [0.0, 1.0, 0.0],
                "eulerian": {"type": "inflow", "phases": [{"phase": "Air", "fraction": 1.0, "velocity": [0.0, 0.1, 0.0]}]}},
               {"name": "Walls", "surfaces": ["left", "right"], "type": "wall"},
               {"name": "Surface", "surfaces": ["top"], "type": "wall", "slip": true, "eulerian": {"type": "degassing"}}]),
    );
    let (mut run, _) = eulerian_run(&s, "Column", column(6, 20, 0.06, 0.2)).unwrap();
    advance(&mut run, 25, 0.01);
    fingerprint(&run)
}

/// Taken on Linux x86-64 glibc with the code before the second round went in (590aace).
/// Taken again on 2026-12-25 (it was 0x5382a5558765d005), when the forces on the two fluids came to
/// be balanced on the faces and their friction to be solved along with the drag: 25 steps after the
/// start in this coarse column the speeds, 0.1 to 0.3 m/s, moved by up to 62 %, the pressure by up
/// to 10 %.
const ONE_DIAMETER_COLUMN: u64 = 0xe45eb846d930ecc8;

#[test]
fn runs_without_the_new_options_are_unchanged_bit_for_bit() {
    let now = one_diameter_column();
    println!("fingerprint: {now:#018x}");
    golden::check("one-diameter runs", now, ONE_DIAMETER_COLUMN, one_diameter_column);
}

fn walls_all_round() -> Value {
    json!([{"name": "Walls", "surfaces": ["left", "right", "bottom", "top"], "type": "wall"}])
}

/// The dispersed volume of a run, m³.
fn dispersed_volume(run: &EulerianRun) -> f64 {
    run.solver.volumes().0
}

/// Sauter mean diameter of the whole box, m.
fn mean_d32(run: &EulerianRun) -> f64 {
    let d = run.cell_values(0, "Sauter mean diameter").unwrap();
    let a = &run.solver.alpha;
    let vol = run.solver.m.mesh.cell_volumes();
    let (num, den): (f64, f64) = (0..a.len()).fold((0.0, 0.0), |(n, m), c| (n + a[c] * vol[c], m + a[c] * vol[c] / d[c]));
    num / den
}

/// Coalescence only, in a closed box without gravity at a held dissipation rate: the gas volume
/// stays what it was to round-off and the Sauter mean diameter grows.
#[test]
fn coalescence_alone_keeps_the_gas_volume_and_grows_the_bubbles() {
    let s = setup(
        json!({"phases": [{"name": "Air", "material": {"type": "bubbles", "gas": "air"}, "diameter": 0.003, "initial": 0.05}],
               "population": {"breakup": {"type": "none"}, "dissipation_floor": 0.1}}),
        json!({"gravity": [0.0, 0.0, 0.0]}),
        walls_all_round(),
    );
    let (mut run, notes) = eulerian_run(&s, "Column", column(4, 4, 0.04, 0.04)).unwrap();
    assert!(notes.iter().any(|n| n.contains("Population balance")), "{notes:?}");
    let (v0, d0) = (dispersed_volume(&run), mean_d32(&run));
    advance(&mut run, 40, 0.01);
    let (v1, d1) = (dispersed_volume(&run), mean_d32(&run));
    println!("gas volume {v0} -> {v1}, d32 {d0} -> {d1}");
    assert!((v1 / v0 - 1.0).abs() < 1e-12, "{v0} {v1}");
    assert!(d1 > 1.3 * d0, "{d0} {d1}");
}

/// Break-up only: the number of bubbles grows, the gas volume is kept, the bubbles get smaller.
#[test]
fn breakup_alone_makes_more_and_smaller_bubbles_of_the_same_volume() {
    let s = setup(
        json!({"phases": [{"name": "Air", "material": {"type": "bubbles", "gas": "air"}, "diameter": 0.006, "initial": 0.02}],
               "population": {"coalescence": {"type": "none"}, "dissipation_floor": 1.0}}),
        json!({"gravity": [0.0, 0.0, 0.0]}),
        walls_all_round(),
    );
    let (mut run, _) = eulerian_run(&s, "Column", column(4, 4, 0.04, 0.04)).unwrap();
    let number = |r: &EulerianRun| -> f64 { (0..r.solver.m.n_cells()).map(|c| r.solver.pop.as_ref().unwrap().number_density(c, 1.0) * r.solver.m.mesh.cell_volumes()[c]).sum() };
    let (v0, n0, d0) = (dispersed_volume(&run), number(&run), mean_d32(&run));
    advance(&mut run, 40, 0.01);
    let (v1, n1, d1) = (dispersed_volume(&run), number(&run), mean_d32(&run));
    println!("gas volume {v0} -> {v1}, bubbles {n0:.4e} -> {n1:.4e}, d32 {d0} -> {d1}");
    assert!((v1 / v0 - 1.0).abs() < 1e-12, "{v0} {v1}");
    assert!(n1 > 1.2 * n0 && d1 < 0.9 * d0, "{n0} {n1} {d0} {d1}");
}

/// Uniform sand at 300 K in water at 350 K, still (so Nu = 2): the temperature difference decays
/// as exp(−t/τ), 1/τ = h a (1/C_c + 1/C_d), and the heat-capacity-weighted mean stays.
#[test]
fn heated_particles_relax_with_the_ranz_marshall_time_constant() {
    let (d, alpha, t_c0, t_d0) = (1e-3, 0.1, 350.0, 300.0);
    let s = setup(
        json!({"phases": [{"name": "Sand", "material": {"type": "particles", "name": "Sand", "density": 2650.0}, "diameter": d, "initial": alpha,
                           "thermal": {"specific_heat": 800.0, "conductivity": 1.4, "expansion": 0.0}, "temperature": t_d0}]}),
        json!({"gravity": [0.0, 0.0, 0.0], "energy": {"initial_temperature": t_c0}}),
        walls_all_round(),
    );
    let (mut run, notes) = eulerian_run(&s, "Column", column(3, 3, 0.03, 0.03)).unwrap();
    assert!(notes.iter().any(|n| n.contains("Ranz")), "{notes:?}");
    let (k, rho_c, cp_c) = (0.598, 998.2, 4182.0);
    let (cc, cd) = ((1.0 - alpha) * rho_c * cp_c, alpha * 2650.0 * 800.0);
    let h_a = 2.0 * k / d * 6.0 * alpha / d;
    let tau = 1.0 / (h_a * (1.0 / cc + 1.0 / cd));
    let mean = (cc * t_c0 + cd * t_d0) / (cc + cd);
    let t_end = 1.5 * tau;
    let steps = 30;
    for _ in 0..steps {
        step_coupled(&mut run, &mut [], t_end / steps as f64, 1, 0.0).unwrap();
    }
    let tc = run.cell_values(0, "Temperature of Water").unwrap();
    let td = run.cell_values(0, "Temperature of Sand").unwrap();
    let want = (t_d0 - t_c0) * (-t_end / tau).exp();
    for c in 0..tc.len() {
        assert!(((td[c] - tc[c]) / want - 1.0).abs() < 1e-6, "cell {c}: {} against {want} (tau {tau})", td[c] - tc[c]);
        let m = (cc * tc[c] + cd * td[c]) / (cc + cd);
        assert!((m - mean).abs() < 1e-9, "{m} {mean}");
    }
    println!("tau {tau} s, difference {} K against {want} K", td[0] - tc[0]);
}

/// An air column 20 m deep fed at the bottom with gas that expands: in steady state the gas mass
/// flux is the same at every height, so the gas volume flux j = α u_d grows with height as
/// p(bottom)/p(height) (ideal gas, isothermal), and the gas mass is kept to round-off.
#[test]
fn expanding_gas_in_a_deep_column_has_a_volume_flux_that_grows_with_the_pressure_ratio() {
    let s = setup(
        json!({"phases": [{"name": "Air", "material": {"type": "bubbles", "gas": "air"}, "diameter": 0.004}], "gas_expansion": true}),
        json!({}),
        json!([{"name": "Sparger", "surfaces": ["bottom"], "type": "inlet", "speed": 0.0, "direction": [0.0, 1.0, 0.0],
                "eulerian": {"type": "inflow", "phases": [{"phase": "Air", "fraction": 0.02, "velocity": [0.0, 0.2, 0.0]}]}},
               {"name": "Sides", "surfaces": ["left", "right"], "type": "symmetry"},
               {"name": "Top", "surfaces": ["top"], "type": "outlet", "pressure": 0.0}]),
    );
    let (mut run, _) = eulerian_run(&s, "Column", column(2, 40, 1.0, 20.0)).unwrap();
    let mut t = 0.0;
    while t < 150.0 {
        let dt = run.max_dt().unwrap().min(1.0);
        step_coupled(&mut run, &mut [], dt, 1, 0.0).unwrap();
        t += dt;
    }
    let p = run.cell_values(0, "Pressure").unwrap();
    let cc = run.solver.m.mesh.cell_centres().to_vec();
    let j = |c: usize| run.solver.alpha[c] * run.solver.ud_at(c)[1];
    let cell = |y: f64| (0..cc.len()).min_by(|&a, &b| (cc[a][1] - y).abs().total_cmp(&(cc[b][1] - y).abs())).unwrap();
    let (c0, c1, c2) = (cell(2.0), cell(10.0), cell(18.0));
    let p_abs = |c: usize| 101_325.0 + p[c];
    for c in [c1, c2] {
        let want = p_abs(c0) / p_abs(c);
        let got = j(c) / j(c0);
        println!("height {}: j ratio {got:.4}, pressure ratio {want:.4}", cc[c][1]);
        assert!((got / want - 1.0).abs() < 0.015, "{got} against {want}");
    }
    // the water between the bubbles hardly moves, and evenly: its speed used to go up and down from cell to cell, by 20 mm/s at the top
    let mut up: Vec<usize> = (0..cc.len()).filter(|&c| cc[c][0] < 0.5).collect();
    up.sort_by(|a, b| cc[*a][1].total_cmp(&cc[*b][1]));
    let speed = |c: usize| run.solver.uc_at(c)[1];
    let swing = up.windows(3).map(|w| 0.25 * (speed(w[0]) - 2.0 * speed(w[1]) + speed(w[2])).abs()).fold(0.0f64, f64::max);
    println!("the water's speed swings by {swing:.1e} m/s from cell to cell");
    assert!(swing < 1e-3, "{swing}");
    let imb = run.solver.gas_mass_imbalance().unwrap();
    let mass = run.solver.gas_mass().unwrap();
    println!("gas mass {mass:e} kg, imbalance {imb:e}");
    assert!(imb.abs() < 1e-9 * mass.abs().max(1e-12), "{imb} {mass}");
    // the bubbles are bigger at the top than at the bottom, d ∝ ρ^(-1/3)
    let d = run.cell_values(0, "Sauter mean diameter").unwrap();
    let want = (p_abs(c2) / p_abs(c0)).powf(-1.0 / 3.0);
    assert!((d[c2] / d[c0] / want - 1.0).abs() < 1e-3, "{} {want}", d[c2] / d[c0]);
}
