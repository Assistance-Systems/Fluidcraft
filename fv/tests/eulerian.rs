// SPDX-License-Identifier: AGPL-3.0-or-later
//! The Eulerian multiphase (two-fluid) solver built from cases: a uniform bubble swarm rises at
//! the slip its drag law gives (exact for the model), settling sand keeps each phase's volume to
//! round-off and its volume fraction between 0 and 1, and a small bubble column with a
//! degassing top holds up the gas the drift-flux balance says.

use fluidcraft_case::eulerian::{column_holdup, Pair};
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

/// Water at rest under gravity with the Eulerian model `eulerian` and the boundaries `boundaries`.
fn setup(eulerian: Value, boundaries: Value) -> Setup {
    serde_json::from_value(json!({
        "physics": [{"name": "Water", "phases": {"type": "single", "material": "Water"}, "time": "transient", "turbulence": "laminar",
                     "gravity": [0.0, -9.80665, 0.0], "initial": {"type": "uniform", "velocity": [0.0, 0.0, 0.0]},
                     "eulerian": eulerian}],
        "regions": [{"name": "Column", "physics": "Water",
                     "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": boundaries}]
    }))
    .unwrap()
}

fn pair_of(s: &Setup) -> Pair {
    let phys = s.physics.by_name("Water").unwrap();
    let mut e = phys.eulerian.clone().unwrap();
    e.refresh(s, phys);
    e.phases[0].pair(s, phys).unwrap()
}

fn cell_at(run: &EulerianRun, x: [f64; 3]) -> usize {
    let cc = run.solver.m.mesh.cell_centres();
    let d2 = |c: usize| (0..3).map(|i| (cc[c][i] - x[i]).powi(2)).sum::<f64>();
    (0..cc.len()).min_by(|&a, &b| d2(a).total_cmp(&d2(b))).unwrap()
}

/// Air bubbles of 3 mm at 2 % in a closed column of still water: in the middle, away from where
/// the swarm thins out at the bottom and gathers at the top, the bubbles rise against the water
/// at the slip that balances drag (Tomiyama, slightly contaminated) and buoyancy for the
/// model's equations, K u_r = α_d α_c (ρ_c − ρ_d) g.
#[test]
fn a_uniform_swarm_rises_at_the_slip_of_its_drag_law() {
    let s = setup(
        json!({"phases": [{"name": "Air", "material": {"type": "bubbles", "gas": "air"}, "diameter": 0.003, "initial": 0.02}]}),
        json!([{"name": "Sides", "surfaces": ["left", "right"], "type": "symmetry"},
               {"name": "Ends", "surfaces": ["bottom", "top"], "type": "wall"}]),
    );
    let pair = pair_of(&s);
    let (mut run, _) = eulerian_run(&s, "Column", column(2, 60, 0.02, 0.6)).unwrap();
    let mid = cell_at(&run, [0.005, 0.3, 0.005]);
    let mut t = 0.0;
    while t < 0.3 {
        let dt = run.max_dt().unwrap().min(0.01);
        step_coupled(&mut run, &mut [], dt, 1, 0.0).unwrap();
        t += dt;
    }
    let sv = &run.solver;
    let a = sv.alpha[mid];
    let slip = sv.ud_at(mid)[1] - sv.uc_at(mid)[1];
    let exact = pair.uniform_slip(a);
    println!("α {a}, slip {slip} m/s, drag law's {exact} m/s, single bubble {} m/s", pair.terminal());
    assert!((a - 0.02).abs() < 1e-9, "the middle is still the starting swarm: {a}");
    assert!((slip / exact - 1.0).abs() < 1e-6, "{slip} against {exact}");
    // the water goes down as the bubbles go up: no net volume flux through a horizontal plane
    let net = (1.0 - a) * sv.uc_at(mid)[1] + a * sv.ud_at(mid)[1];
    assert!(net.abs() < 1e-9 * slip, "{net}");
    // and the pressure gradient carries the mixture's weight: d p_static/dy = −ρ_m g
    let p = run.cell_values(0, "Pressure").unwrap();
    let (below, above) = (cell_at(&run, [0.005, 0.295, 0.005]), cell_at(&run, [0.005, 0.305, 0.005]));
    let cc = sv.m.mesh.cell_centres();
    let dpdy = (p[above] - p[below]) / (cc[above][1] - cc[below][1]);
    let rho_m = a * pair.rho_d + (1.0 - a) * pair.rho_c;
    assert!((dpdy / (-rho_m * 9.80665) - 1.0).abs() < 1e-6, "{dpdy} against {}", -rho_m * 9.80665);
}

/// Sand (0.3 mm, 10 %) in the upper half of a closed box of water settles: each phase's volume
/// stays what it was to round-off, the volume fraction stays between 0 and the packing limit,
/// and the sand gathers at the bottom.
#[test]
fn settling_sand_keeps_each_phase_to_round_off() {
    let s = setup(
        json!({"phases": [{"name": "Sand", "material": {"type": "particles", "name": "Sand", "density": 2650.0}, "diameter": 0.0003,
                           "start": [{"region": {"type": "box", "min": [-1.0, 0.05, -1.0], "max": [1.0, 1.0, 1.0]}, "fraction": 0.1}]}]}),
        json!([{"name": "Walls", "surfaces": ["left", "right", "bottom", "top"], "type": "wall"}]),
    );
    let (mut run, _) = eulerian_run(&s, "Column", column(6, 20, 0.03, 0.1)).unwrap();
    let vol: Vec<f64> = run.solver.m.mesh.cell_volumes().to_vec();
    let total: f64 = vol.iter().sum();
    let (d0, c0) = run.solver.volumes();
    assert!((d0 - 0.1 * total / 2.0).abs() < 1e-12 * total, "{d0}");
    let packing = run.solver.settings.pair.packing;
    let bottom = cell_at(&run, [0.015, 0.0025, 0.005]);
    let mut t = 0.0;
    let mut worst: f64 = 0.0;
    for _ in 0..300 {
        let dt = run.max_dt().unwrap().min(0.02);
        step_coupled(&mut run, &mut [], dt, 1, 0.0).unwrap();
        t += dt;
        let (d, c) = run.solver.volumes();
        worst = worst.max(((d - d0) / d0).abs()).max(((c - c0) / c0).abs());
        let (lo, hi) = (run.solver.last.alpha_min, run.solver.last.alpha_max);
        assert!(lo >= 0.0 && hi <= packing + 1e-9, "α between {lo} and {hi} at t = {t}");
    }
    let (ed, ec) = run.solver.imbalance();
    println!("t = {t} s, worst relative volume change {worst:e}, ledger imbalance {ed:e} {ec:e} m³, α at the bottom {}", run.solver.alpha[bottom]);
    assert!(worst < 1e-12, "{worst}");
    assert!(run.solver.ledger.clipped == 0.0, "nothing clipped: {}", run.solver.ledger.clipped);
    // the sand has reached the bottom and thickened there
    assert!(run.solver.alpha[bottom] > 0.15, "{}", run.solver.alpha[bottom]);
    assert!(run.report_lines().iter().any(|l| l.starts_with("Mass balance of Sand")));
}

/// A small 2-D bubble column: air comes in through the whole floor at a superficial velocity
/// of 5 mm/s and leaves through a degassing top. Its gas hold-up comes close to the 1-D
/// drift-flux balance with the liquid at rest on average, α_g = j_g / u_r(α_g) (the
/// relation α_g = j_g / (j_g + u_gj) with the drift velocity u_gj = α_c u_r).
#[test]
fn a_bubble_column_holds_up_what_the_slip_says() {
    let jg = 0.005;
    let s = setup(
        json!({"phases": [{"name": "Air", "material": {"type": "bubbles", "gas": "air"}, "diameter": 0.003}]}),
        json!([{"name": "Sparger", "surfaces": ["bottom"], "type": "inlet", "speed": 0.0, "direction": [0.0, 1.0, 0.0],
                "eulerian": {"type": "inflow", "phases": [{"phase": "Air", "fraction": 1.0, "velocity": [0.0, jg, 0.0]}]}},
               {"name": "Walls", "surfaces": ["left", "right"], "type": "wall"},
               {"name": "Surface", "surfaces": ["top"], "type": "wall", "slip": true, "eulerian": {"type": "degassing"}}]),
    );
    let rules: Vec<String> = s.issues().into_iter().filter(|i| i.rule.starts_with("eulerian")).map(|i| i.rule).collect();
    assert!(rules.is_empty(), "{rules:?}");
    let pair = pair_of(&s);
    let expected = column_holdup(&pair, jg);
    let (mut run, notes) = eulerian_run(&s, "Column", column(8, 32, 0.08, 0.32)).unwrap();
    println!("{}", notes.join("\n"));
    let mut t = 0.0;
    let mut steps = 0;
    while t < 4.0 {
        let dt = run.max_dt().unwrap().min(0.02);
        step_coupled(&mut run, &mut [], dt, 1, 0.0).unwrap();
        t += dt;
        steps += 1;
    }
    let holdup = run.solver.holdup();
    let (ed, ec) = run.solver.imbalance();
    println!("{steps} steps to t = {t:.2} s: hold-up {holdup:.5}, 1-D estimate {expected:.5}; imbalance {ed:e} {ec:e} m³");
    for l in run.report_lines() {
        println!("{l}");
    }
    assert!((holdup / expected - 1.0).abs() < 0.15, "{holdup} against {expected}");
    // what came in left or is held up, to round-off
    let l = run.solver.ledger;
    assert!(ed.abs() < 1e-12 * l.dispersed_in.max(1e-12), "{ed}");
    assert!(ec.abs() < 1e-12 * l.continuous0, "{ec}");
    assert!(run.solver.last.alpha_min >= 0.0 && run.solver.last.alpha_max <= 1.0);
}

/// The same column turbulent (k-ω SST, with Burns et al.'s turbulent dispersion and Sato's
/// bubble-induced turbulence picked automatically), and open at the top through a pressure
/// outlet instead of degassing: it runs, keeps the gas to round-off and holds up about as much.
#[test]
fn a_turbulent_column_with_an_outlet_runs_and_keeps_its_gas() {
    let jg = 0.005;
    let mut s = setup(
        json!({"phases": [{"name": "Air", "material": {"type": "bubbles", "gas": "air"}, "diameter": 0.003}]}),
        json!([{"name": "Sparger", "surfaces": ["bottom"], "type": "inlet", "speed": 0.0, "direction": [0.0, 1.0, 0.0],
                "eulerian": {"type": "inflow", "phases": [{"phase": "Air", "fraction": 1.0, "velocity": [0.0, jg, 0.0]}]}},
               {"name": "Walls", "surfaces": ["left", "right"], "type": "wall"},
               {"name": "Top", "surfaces": ["top"], "type": "outlet", "pressure": 0.0}]),
    );
    s.physics.0[0].turbulence = fluidcraft_case::setup::Turbulence::KOmegaSst;
    s.refresh_auto();
    let e = s.physics.by_name("Water").unwrap().eulerian.clone().unwrap();
    assert_eq!(e.phases[0].interaction.turbulent_dispersion.value, fluidcraft_case::eulerian::TurbulentDispersion::burns());
    assert_eq!(e.bubble_induced_turbulence.value, fluidcraft_case::eulerian::BubbleInducedTurbulence::sato());
    let expected = column_holdup(&pair_of(&s), jg);
    let (mut run, _) = eulerian_run(&s, "Column", column(8, 32, 0.08, 0.32)).unwrap();
    assert!(run.name().contains("SST"), "{}", run.name());
    let mut t = 0.0;
    while t < 3.0 {
        let dt = run.max_dt().unwrap().min(0.02);
        step_coupled(&mut run, &mut [], dt, 1, 0.0).unwrap();
        t += dt;
    }
    let holdup = run.solver.holdup();
    let (ed, _) = run.solver.imbalance();
    println!("turbulent, outlet: hold-up {holdup:.5} against {expected:.5}, imbalance {ed:e} m³");
    for l in run.report_lines() {
        println!("{l}");
    }
    assert!((holdup / expected - 1.0).abs() < 0.25, "{holdup} against {expected}");
    assert!(ed.abs() < 1e-12 * run.solver.ledger.dispersed_in, "{ed}");
    let nut = run.cell_values(0, "Turbulent viscosity").unwrap();
    assert!(nut.iter().all(|x| x.is_finite() && *x >= 0.0));
    assert!(run.cell_values(0, "Bubble-induced viscosity").unwrap().iter().any(|x| *x > 0.0));
}

/// A checkpoint taken during a run gives the same run when read back.
#[test]
fn a_checkpoint_continues_the_run_exactly() {
    use fluidcraft_case::checkpoint::{Checkpointable, Reader, Writer};
    let s = setup(
        json!({"phases": [{"name": "Air", "material": {"type": "bubbles", "gas": "air"}, "diameter": 0.003, "initial": 0.05}]}),
        json!([{"name": "Walls", "surfaces": ["left", "right", "bottom"], "type": "wall"},
               {"name": "Surface", "surfaces": ["top"], "type": "wall", "slip": true, "eulerian": {"type": "degassing"}}]),
    );
    let run_for = |n: usize, run: &mut EulerianRun| {
        for _ in 0..n {
            step_coupled(run, &mut [], 0.01, 1, 0.0).unwrap();
        }
    };
    let (mut a, _) = eulerian_run(&s, "Column", column(4, 12, 0.04, 0.12)).unwrap();
    run_for(5, &mut a);
    let mut w = Writer::new();
    a.save(&mut w);
    let bytes = w.finish();
    run_for(5, &mut a);
    let (mut b, _) = eulerian_run(&s, "Column", column(4, 12, 0.04, 0.12)).unwrap();
    let mut r = Reader::new(bytes).unwrap();
    b.load(&mut r).unwrap();
    run_for(5, &mut b);
    assert_eq!(a.solver.alpha, b.solver.alpha);
    assert_eq!(a.solver.ud[1].cells, b.solver.ud[1].cells);
    assert_eq!(a.solver.ledger, b.solver.ledger);
}
