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
//! of polyhedra now takes one pass (`FvMesh::faces_per_cell`, in `FvSolver::new`).

use fluidcraft::case::{MeshKind, Mesher, PolySource};
use fluidcraft_api::{execute, Session};
use fluidcraft_case::solver::Solver;
use serde_json::json;

/// The default sphere case at `speed`, laminar, its automated mesh made by `mesher` with a root
/// cell of `base_size`.
fn sphere(speed: f64, mesher: Mesher, base_size: f64) -> (fluidcraft_fv::solver::FvSolver, usize) {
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
        json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "laminar"}}),
    )
    .unwrap();
    execute(
        &mut s,
        "physics.set",
        json!({"name": "Fluid", "time": "steady", "turbulence": "laminar"}),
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
    let (mut solver, cells) = sphere(speed, mesher, base_size);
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
    // more slowly than the other meshes (their drag still falls by 0.3 % over the last 25 of 250
    // iterations, steadily from above), so the bound on the change is looser.
    let cd = run(Mesher::Tet, 1.0, 250, 5e-3);
    assert!((cd - 1.087).abs() < 0.12 * 1.087, "C_D {cd}");
}
