// SPDX-License-Identifier: AGPL-3.0-or-later
//! The forces of the two-fluid solver balance: the one on each phase between two cells and the one in the cells come from
//! the same numbers (notes 3 and 4 of `eulerian/mod.rs`). So what lies still stays still (a bed of sand that has settled,
//! oil on water, gas that has gathered under a ceiling), and where the phases speed up the pressure is smooth from cell to
//! cell, however short the steps are.

use fluidcraft_case::setup::Setup;
use fluidcraft_case::solver::{step_coupled, Solver};
use fluidcraft_fv::eulerian::case::{eulerian_run, EulerianRun};
use fluidcraft_fv::field::ScalarField;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::PatchKind;
use serde_json::{json, Value};

/// Water under gravity in a box `size` m wide and high in `cells`, with `phase` in it. Its sides are "left", "right",
/// "bottom" and "top".
fn water_with(phase: Value, cells: [usize; 2], size: [f64; 2], boundaries: Value) -> EulerianRun {
    let s: Setup = serde_json::from_value(json!({
        "materials": [{"name": "Water", "density": 998.2, "viscosity": 1.002e-3}, {"name": "Oil", "density": 850.0, "viscosity": 5e-3}],
        "physics": [{"name": "Water", "phases": {"type": "single", "material": "Water"}, "time": "transient", "turbulence": "laminar",
                     "gravity": [0.0, -9.80665, 0.0], "initial": {"type": "uniform", "velocity": [0.0, 0.0, 0.0]},
                     "eulerian": {"phases": [phase]}}],
        "regions": [{"name": "Box", "physics": "Water",
                     "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": boundaries}]
    }))
    .unwrap();
    let mesh = BlockMesh::new_2d(cells[0], cells[1], [0.0; 2], size, 0.01)
        .side(0, "left", PatchKind::Wall)
        .side(1, "right", PatchKind::Wall)
        .side(2, "bottom", PatchKind::Wall)
        .side(3, "top", PatchKind::Wall)
        .build()
        .unwrap();
    eulerian_run(&s, "Box", mesh).unwrap().0
}

/// The same with walls all round.
fn closed(phase: Value, cells: [usize; 2], size: [f64; 2]) -> EulerianRun {
    water_with(phase, cells, size, json!([{"name": "Walls", "surfaces": ["left", "right", "bottom", "top"], "type": "wall"}]))
}

/// Runs `run` for `seconds` with the steps it asks for, none over `longest`.
fn run_for(run: &mut EulerianRun, seconds: f64, longest: f64) {
    let mut t = 0.0;
    while t < seconds {
        let dt = run.max_dt().unwrap().min(longest);
        step_coupled(run, &mut [], dt, 1, 0.0).unwrap();
        t += dt;
    }
}

/// The highest speeds of the water and of the other phase, where there is more than a hundredth of them, m/s.
fn fastest(run: &EulerianRun) -> [f64; 2] {
    let s = &run.solver;
    let most = |u: &[ScalarField; 3], share: &dyn Fn(usize) -> f64| {
        let speed = |c: usize| (0..3).map(|i| u[i].cells[c].powi(2)).sum::<f64>().sqrt();
        // (a speed that is not a number counts as the highest)
        (0..s.alpha.len()).filter(|&c| share(c) > 0.01).map(speed).fold(0.0f64, |a, b| if b <= a { a } else { b })
    };
    [most(&s.uc, &|c| 1.0 - s.alpha[c]), most(&s.ud, &|c| s.alpha[c])]
}

/// Sand of 0.3 mm that starts as a cloud in the upper part of the box and settles to a packed bed. Before the pressure and the
/// weights were balanced in the cells as between them the bed went on boiling at 0.12 to 0.14 m/s for ever.
#[test]
fn a_bed_of_sand_comes_to_rest() {
    let sand = json!({"name": "Sand", "material": {"type": "particles", "name": "Sand", "density": 2650.0}, "diameter": 0.0003,
                      "start": [{"region": {"type": "box", "min": [-1.0, 0.04, -1.0], "max": [1.0, 1.0, 1.0]}, "fraction": 0.1}]});
    let mut run = closed(sand, [10, 40], [0.025, 0.1]);
    let before = run.solver.volumes().0;
    run_for(&mut run, 6.0, 0.02);
    // the fastest of the last half second
    let mut most = [0.0f64; 2];
    for _ in 0..25 {
        run_for(&mut run, 0.02, 0.02);
        let now = fastest(&run);
        most = [most[0].max(now[0]), most[1].max(now[1])];
    }
    let (after, packed) = (run.solver.volumes().0, run.solver.alpha.iter().fold(0.0f64, |a, b| a.max(*b)));
    println!("sand {:.1e} off its volume, packed to {packed:.3}; the water moves at {:.2e} m/s, the sand at {:.2e} m/s", after / before - 1.0, most[0], most[1]);
    assert!((after / before - 1.0).abs() < 1e-10, "{before} {after}");
    assert!(packed > 0.55 && packed < 0.65, "{packed}");
    assert!(most[0] < 5e-3 && most[1] < 5e-3, "{most:?}");
}

/// Oil that lies on water. It moved at 9 cm/s after two seconds, and faster and faster.
#[test]
fn oil_on_water_stays_where_it_is() {
    let oil = json!({"name": "Oil", "material": {"type": "material", "material": "Oil"}, "diameter": 0.002,
                     "start": [{"region": {"type": "box", "min": [-1.0, 0.1, -1.0], "max": [1.0, 1.0, 1.0]}, "fraction": 1.0}]});
    let mut run = closed(oil, [10, 20], [0.1, 0.2]);
    run_for(&mut run, 2.0, 0.01);
    let [water, oil] = fastest(&run);
    println!("after 2 s the water moves at {water:.2e} m/s, the oil at {oil:.2e} m/s");
    assert!(water < 1e-5 && oil < 1e-5, "{water} {oil}");
}

/// Bubbles that rise and gather under a ceiling until there is only gas there. The run stopped after a second: "the
/// Eulerian solution diverged".
#[test]
fn gas_gathers_under_a_ceiling() {
    let air = json!({"name": "Air", "material": {"type": "bubbles", "gas": "air"}, "diameter": 0.003, "initial": 0.1});
    let mut run = closed(air, [10, 20], [0.1, 0.2]);
    let before = run.solver.volumes().0;
    run_for(&mut run, 4.0, 0.01);
    let (after, most) = (run.solver.volumes().0, run.solver.alpha.iter().fold(0.0f64, |a, b| a.max(*b)));
    let [water, gas] = fastest(&run);
    // the gas that is left in the lower half
    let cc = run.solver.m.mesh.cell_centres();
    let low = (0..cc.len()).filter(|&c| cc[c][1] < 0.1).map(|c| run.solver.alpha[c]).fold(0.0f64, f64::max);
    println!(
        "gas {:.1e} off its volume, at most {most:.3} under the ceiling and {low:.1e} low down; the water moves at {water:.2e} m/s, the gas at {gas:.2e} m/s",
        after / before - 1.0
    );
    assert!((after / before - 1.0).abs() < 1e-10, "{before} {after}");
    assert!(most > 0.95 && low < 1e-2, "{most} {low}");
    assert!(water < 0.1, "{water}");
}

/// Bubbles come into a column at the water's speed and rise ever faster over the first few cells, which takes a force that the
/// pressure has to carry. The steady pressure went up and down from cell to cell, the more the shorter the steps: by 5 Pa with
/// steps of 1 ms.
#[test]
fn the_pressure_above_an_inlet_is_smooth_whatever_the_step() {
    let profile = |step: f64| {
        let air = json!({"name": "Air", "material": {"type": "bubbles", "gas": "air"}, "diameter": 0.003, "initial": 0.1});
        let sides = json!([{"name": "In", "surfaces": ["bottom"], "type": "inlet", "speed": 0.3, "direction": [0.0, 1.0, 0.0],
                            "eulerian": {"type": "inflow", "phases": [{"phase": "Air", "fraction": 0.1, "velocity": [0.0, 0.3, 0.0]}]}},
                           {"name": "Sides", "surfaces": ["left", "right"], "type": "symmetry"},
                           {"name": "Out", "surfaces": ["top"], "type": "outlet", "pressure": 0.0}]);
        let mut run = water_with(air, [2, 20], [0.02, 0.2], sides);
        run_for(&mut run, 1.0, step);
        let cc = run.solver.m.mesh.cell_centres();
        let mut column: Vec<usize> = (0..cc.len()).filter(|&c| cc[c][0] < 0.01).collect();
        column.sort_by(|a, b| cc[*a][1].total_cmp(&cc[*b][1]));
        column.iter().map(|&c| run.solver.p.cells[c]).collect::<Vec<f64>>()
    };
    let long = profile(1e-2);
    for step in [1e-3, 1e-4] {
        let short = profile(step);
        let off = long.iter().zip(&short).map(|(a, b)| (a - b).abs()).fold(0.0f64, f64::max);
        println!("steps of {step} s: the pressure is at most {off:.2} Pa from the one with steps of 10 ms: {short:.1?}");
        assert!(off < 1.5, "{off}: {long:?} {short:?}");
    }
}
