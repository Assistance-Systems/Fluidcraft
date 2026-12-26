// SPDX-License-Identifier: AGPL-3.0-or-later
//! The tetrahedral and the polyhedral mesher on the finite-volume solver, end to end: the same
//! sphere as `sphere_fv`, its automated mesh made by the other meshers, and a steady run at
//! Re 100. Run before a change to the meshers or the solver's face loops:
//! `cargo test --release -p fluidcraft-api --test mesher_sphere_fv -- --nocapture`.
//!
//! The run must converge and the drag must be of the right size. This is a guard against a mesh
//! the solver cannot run on (flat cells, missing faces, a cell without a neighbour), not a
//! measure of how accurate the meshers are: that is not measured.
//!
//! It found that the first polyhedral mesh diverged within 8 iterations, with no worse face than
//! 57° off orthogonal (and the trimmed mesh without prism layers diverges the same way): the
//! second pressure pass of an iteration made the explicit non-orthogonal correction grow. A mesh
//! of polyhedra now takes one pass (`FvMesh::faces_per_cell`, in `FvSolver::new`), in a run in
//! time as well: the same sphere started from uniform flow diverged within 6 steps with the
//! second pass (at a step of 20 s and of 5 s), and ran on without it.
//!
//! A second finding, on coarse meshes: the polyhedral mesh of root cell 1.4 m (36 thousand cells,
//! no face worse than 61° off) diverged within 70 iterations although the root cells 1.2 to 1.6
//! on both sides of it ran, and the tetrahedral one of the same root cell had a disturbance
//! from the inlet that grew to 32 times the free stream. SIMPLEC's pressure relaxation of 1.0 is
//! on the edge of stability there; a steady run on either kind of mesh takes 0.7
//! (`FvSolver::new`), and the answer and the path to it are the same. The two `stays_bounded`
//! tests guard that: they look at the speed in every iteration, not at the drag's convergence.
//!
//! A third, in long runs on tetrahedra: once the convection gradient is released from its limiter
//! (after the robust start) a disturbance grew upstream of the sphere, at the edge of the
//! refinement, from about iteration 300 (or step 130 in time) while the flow round the sphere had
//! long settled. A solver on tetrahedra keeps the limiter for the whole run. The two long tests
//! at the end (ignored by default) guard that.
//!
//! The meshes carry the plan's prism layers, as in any case (two for this laminar sphere), and
//! the helper asserts that they stand on every wall face. The coarse polyhedral mesh of root
//! cell 1.4 m diverged with layers on it as well, and runs with the rules above.

use fluidcraft::case::{MeshKind, Mesher, PolySource};
use fluidcraft_api::{execute, Session};
use fluidcraft_case::solver::Solver;
use serde_json::json;

/// The default sphere case at `speed`, laminar, `time` ("steady" or "transient"), its automated
/// mesh made by `mesher` with a root cell of `base_size`.
fn sphere(speed: f64, mesher: Mesher, base_size: f64, time: &str) -> (fluidcraft_fv::solver::FvSolver, usize) {
    let dir = std::env::temp_dir().join(format!(
        "fluidcraft-mesher-sphere-fv-{}-{}",
        std::process::id(),
        mesher.word()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 4)).unwrap();
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    execute(&mut s, "case.set", json!({"speed": speed, "out": dir.join("out")})).unwrap();
    execute(
        &mut s,
        "solver.set",
        json!({"method": {"method": "fv_rans", "time": time, "turbulence": "laminar"}}),
    )
    .unwrap();
    execute(
        &mut s,
        "physics.set",
        json!({"name": "Fluid", "time": time, "turbulence": "laminar"}),
    )
    .unwrap();
    let name = s.case.solver.mesh.clone();
    for m in s.case.meshes.0.iter_mut().filter(|m| m.name == name) {
        if let MeshKind::Polyhedral {
            source: PolySource::Automated { base_size: b, controls, .. },
        } = &mut m.kind
        {
            *b = base_size;
            controls.mesher = mesher;
        }
    }
    let (_, auto) = fluidcraft_api::fv::automated_mesh(&s.case).unwrap();
    let q = &auto.quality;
    println!(
        "{}: {} cells, {:?}\n{:?}",
        mesher.word(),
        auto.mesh.n_cells(),
        q,
        auto.layers
    );
    assert_eq!(q.bad_cells, 0, "{}: cells the solver cannot use: {q:?}", mesher.word());
    // the plan's prism layers stand on the whole wall (a sphere has no edge to fold them at)
    assert!(auto.layers.prism_cells > 0 && auto.layers.unlayered_faces == 0, "{}: {:?}", mesher.word(), auto.layers);
    let n = auto.mesh.n_cells();
    let mut case = s.case.clone();
    case.sync_setup();
    let region = case.setup.regions.get(0).unwrap().name.clone();
    (
        fluidcraft_fv::solver::FvSolver::new(&case.setup, &region, auto.mesh).unwrap(),
        n,
    )
}

fn drag(solver: &fluidcraft_fv::solver::FvSolver, speed: f64) -> f64 {
    let f = solver.flow.force(&["Part/surface"]);
    2.0 * f[0] / (speed * speed * std::f64::consts::PI * 0.25)
}

/// Re 100 in air (ν = 1.5e-5) on a `mesher` mesh: converge (the drag changes by less than
/// `settled` of itself over the last 25 iterations) and report C_D.
fn run(mesher: Mesher, base_size: f64, iterations: usize, settled: f64) -> f64 {
    let speed = 1.5e-3;
    let (mut solver, cells) = sphere(speed, mesher, base_size, "steady");
    let mut history = Vec::new();
    for i in 0..iterations {
        solver.begin_step(1.0).unwrap();
        solver.outer_iter(&[]).unwrap_or_else(|e| panic!("iteration {i}: {e}"));
        solver.end_step().unwrap();
        history.push(drag(&solver, speed));
        if i % 25 == 24 {
            println!("{} {i:3} C_D {:.4}", mesher.word(), history[i]);
        }
    }
    let cd = *history.last().unwrap();
    let change = (cd - history[history.len() - 26]).abs() / cd;
    println!(
        "{} on {cells} cells, Re 100: C_D {cd:.4} (literature 1.087), change over the last 25 iterations {change:.1e}",
        mesher.word()
    );
    assert!(cd.is_finite(), "{}: C_D {cd}", mesher.word());
    assert!(change < settled, "{} converged: {history:?}", mesher.word());
    cd
}

#[test]
fn a_sphere_at_re_100_runs_on_the_polyhedral_mesh() {
    let cd = run(Mesher::Polyhedral, 0.5, 250, 2e-3);
    assert!((cd - 1.087).abs() < 0.12 * 1.087, "C_D {cd}");
}

#[test]
fn a_sphere_at_re_100_runs_on_the_tetrahedral_mesh() {
    // The tetrahedra are twelve to a cube: a coarser root cell keeps the run short. They settle
    // more slowly than the other meshes (their drag still falls by 0.6 % over the last 25 of 250
    // iterations, steadily from above, and by 0.35 % over the last 25 of 325), so they get more
    // iterations and the bound on the change is looser.
    let cd = run(Mesher::Tet, 1.0, 325, 5e-3);
    assert!((cd - 1.087).abs() < 0.12 * 1.087, "C_D {cd}");
}

/// The largest speed in any cell, in units of the free stream.
fn fastest(solver: &fluidcraft_fv::solver::FvSolver, speed: f64) -> f64 {
    let n = solver.flow.u[0].cells.len();
    (0..n)
        .map(|c| (0..3).map(|k| solver.flow.u[k].cells[c].powi(2)).sum::<f64>().sqrt())
        .fold(0.0, f64::max)
        / speed
}

/// The sphere started from uniform flow and stepped in time on a `mesher` mesh: the speed must stay
/// of the free stream's size (a step of 20 s is half a cell of the surface; three outer iterations
/// to a step).
fn start(mesher: Mesher, base_size: f64, steps: usize) {
    let speed = 1.5e-3;
    let (mut solver, cells) = sphere(speed, mesher, base_size, "transient");
    for i in 0..steps {
        solver.begin_step(20.0).unwrap();
        for _ in 0..3 {
            solver.outer_iter(&[]).unwrap_or_else(|e| panic!("step {i}: {e}"));
        }
        solver.end_step().unwrap();
        let (cd, top) = (drag(&solver, speed), fastest(&solver, speed));
        println!("{} step {i:2} C_D {cd:.4} fastest cell {top:.2} U", mesher.word());
        assert!(cd.is_finite() && top < 2.5, "{} on {cells} cells, step {i}: C_D {cd}, fastest cell {top} U", mesher.word());
    }
}

#[test]
fn a_sphere_started_in_time_runs_on_the_polyhedral_mesh() {
    // 37 thousand polyhedra: with the second pressure pass the speed reached 1500 U in 6 steps
    start(Mesher::Polyhedral, 1.0, 8);
}

#[test]
fn a_sphere_started_in_time_runs_on_the_tetrahedral_mesh() {
    start(Mesher::Tet, 1.0, 8);
}

/// A steady run that must keep the speed of every cell below `limit` free streams in every iteration
/// from the tenth on (the flow round a sphere is at most 1.3 U): the speed is the first thing to
/// go in a run that swings, which the drag's convergence would only see at the end.
fn stays_bounded(mesher: Mesher, base_size: f64, iterations: usize, limit: f64) {
    let speed = 1.5e-3;
    let (mut solver, cells) = sphere(speed, mesher, base_size, "steady");
    for i in 0..iterations {
        solver.begin_step(1.0).unwrap();
        solver.outer_iter(&[]).unwrap_or_else(|e| panic!("iteration {i}: {e}"));
        solver.end_step().unwrap();
        let (cd, top) = (drag(&solver, speed), fastest(&solver, speed));
        if i % 25 == 24 {
            println!("{} on {cells} cells, iteration {i:3}: C_D {cd:.4}, fastest cell {top:.2} U", mesher.word());
        }
        assert!(cd.is_finite() && top.is_finite(), "{} on {cells} cells, iteration {i}: C_D {cd}, fastest cell {top} U", mesher.word());
        assert!(i < 10 || top < limit, "{} on {cells} cells, iteration {i}: fastest cell {top} U (limit {limit})", mesher.word());
    }
}

#[test]
fn a_coarse_polyhedral_sphere_stays_bounded() {
    // 36 thousand polyhedra: with the pressure relaxation at 1.0 the speed reached 1300 U by
    // iteration 71
    stays_bounded(Mesher::Polyhedral, 1.4, 150, 3.0);
}

#[test]
fn a_coarse_tetrahedral_sphere_stays_bounded() {
    // 191 thousand tetrahedra: with the pressure relaxation at 1.0 a disturbance from the inlet
    // reached 5 U by iteration 50 and 32 U by iteration 80
    stays_bounded(Mesher::Tet, 1.4, 100, 3.0);
}

#[test]
#[ignore = "about 5 minutes with --release: run with --release -- --ignored"]
fn a_tetrahedral_sphere_stays_bounded_over_a_long_steady_run() {
    // 78 thousand tetrahedra: with the convection gradient released from its limiter after the 60
    // start iterations, a disturbance grew upstream from about iteration 300 (2 U at 365, 3 U at
    // 424)
    stays_bounded(Mesher::Tet, 2.0, 400, 2.0);
}

#[test]
#[ignore = "about 4 minutes with --release: run with --release -- --ignored"]
fn a_tetrahedral_sphere_stays_bounded_over_many_steps_in_time() {
    // the same disturbance in time, 3 outer iterations to a step: 2 U by step 160, 2.7 U by step 180
    start(Mesher::Tet, 2.0, 190);
}
