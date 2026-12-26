// SPDX-License-Identifier: AGPL-3.0-or-later
//! Validation of the flow inside a part (`validation/fv-pipe-inside-part`): a pipe imported with its
//! wall thickness, its openings closed, the automated mesh of its bore and the finite-volume solver,
//! against the friction factor 64 / Re of Hagen and Poiseuille's laminar flow and Petukhov's
//! correlation for turbulent flow in smooth pipes. The pipe lies along the mesh's X axis, or askew to
//! all three axes, where every wall and both openings cut the octree at an angle.

use fluidcraft_api::{execute, Session};
use fluidcraft_case::solver::Solver;
use fluidcraft_fv::solver::FvSolver;
use fluidcraft_mesh::geom::{dot, norm};
use serde_json::{json, Value};
use std::f64::consts::PI;

type V3 = [f64; 3];

/// The bore, m, and the mean speed, m/s.
const D: f64 = 0.1;
const U: f64 = 1.0;
/// Sides of the round pipe's polygon.
const SIDES: usize = 96;

/// `p` turned from +X by `tilt` towards +Y and 0.4 `tilt` towards +Z.
fn turned(p: V3, tilt: f64) -> V3 {
    let (s, c) = tilt.sin_cos();
    let q = [c * p[0] - s * p[1], s * p[0] + c * p[1], p[2]];
    let (s, c) = (0.4 * tilt).sin_cos();
    [c * q[0] - s * q[2], q[1], s * q[0] + c * q[2]]
}

/// A pipe `length` long from the origin with a wall a tenth of its bore thick.
fn pipe(length: f64, tilt: f64) -> Vec<[V3; 3]> {
    let at = |x: f64, r: f64, k: usize| {
        let a = 2.0 * PI * (k % SIDES) as f64 / SIDES as f64;
        turned([x, r * a.cos(), r * a.sin()], tilt)
    };
    let ring = [(0.0, 0.5 * D), (length, 0.5 * D), (length, 0.6 * D), (0.0, 0.6 * D)];
    let side = |i: usize, k: usize| {
        let (p, q) = (ring[i], ring[(i + 1) % 4]);
        let (a, b, c, d) = (at(p.0, p.1, k), at(q.0, q.1, k), at(q.0, q.1, k + 1), at(p.0, p.1, k + 1));
        [[a, b, c], [a, c, d]]
    };
    (0..4).flat_map(|i| (0..SIDES).flat_map(move |k| side(i, k))).collect()
}

/// A run of the pipe: its Reynolds number, turbulence model, length in diameters, angle to the mesh's
/// axes in degrees, the size of its cells over the one the mesh picks itself, and iterations.
struct Pipe {
    re: f64,
    model: &'static str,
    long: f64,
    tilt: f64,
    cells: f64,
    iterations: usize,
}

/// Darcy's friction factor of the flow in the pipe: the slope of the pressure over the last 40 % of it,
/// but for the half diameter before its end, over the dynamic pressure of the mean speed. With it how
/// far it moved over the last 100 iterations, the cells and the mean speed through the pipe.
fn friction(tag: &str, of: &Pipe) -> (f64, f64, usize, f64) {
    let (re, long, tilt) = (of.re, of.long, of.tilt.to_radians());
    let dir = std::env::temp_dir().join(format!("fluidcraft-pipe-{tag}-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let stl = dir.join("pipe.stl");
    fluidcraft::stl::write_stl(&stl, &pipe(long * D, tilt)).unwrap();
    let mut s = Session::default();
    s.case = fluidcraft::case::Case::starting(Default::default());
    let run = |s: &mut Session, id: &str, p: Value| execute(s, id, p).unwrap_or_else(|e| panic!("{id}: {e}")).json;
    run(&mut s, "geometry.import", json!({"path": stl, "unit": "m"}));
    let region = s.case.setup.regions.get(0).unwrap().name.clone();
    let out = run(&mut s, "region.set", json!({"name": region, "domain": {"fluid": "inside"}}));
    assert_eq!(out["inside"]["openings"].as_array().unwrap().len(), 2, "{out}");
    run(&mut s, "case.set", json!({"speed": U, "nu": U * D / re, "rho": 1.0}));
    let physics = s.case.setup.physics.iter().next().unwrap().name.clone();
    run(&mut s, "physics.set", json!({"name": physics, "time": "steady", "turbulence": of.model}));
    if of.cells != 1.0 {
        let mesh = format!("meshes/{}", s.case.solver.mesh);
        let own = run(&mut s, "value.explain", json!({"node": mesh, "field": "base_size"}))["value"].as_f64().unwrap();
        run(&mut s, "value.set", json!({"node": mesh, "field": "base_size", "value": own * of.cells}));
    }
    let (_, made) = fluidcraft_api::fv::automated_mesh(&s.case).unwrap();
    let cells = made.mesh.n_cells();
    let mut case = s.case.clone();
    case.sync_setup();
    let mut solver = FvSolver::new(&case.setup, &region, made.mesh).unwrap();
    let axis = turned([1.0, 0.0, 0.0], tilt);
    let (lo, hi) = (0.6 * long * D, (long - 0.5) * D);
    let factor = |solver: &FvSolver| {
        let m = &solver.flow.m.mesh;
        // a straight line through the pressure of the cells there, weighted by their volumes
        let mut sums = [0.0; 5];
        for (c, v) in m.cell_volumes().iter().enumerate() {
            let (x, p) = (dot(m.cell_centres()[c], axis), solver.flow.p.cells[c]);
            if x > lo && x < hi {
                sums.iter_mut().zip([1.0, x, p, x * x, x * p]).for_each(|(s, q)| *s += v * q);
            }
        }
        let [w, x, p, xx, xp] = sums;
        let slope = (xp / w - x * p / (w * w)) / (xx / w - (x / w).powi(2));
        -2.0 * D * slope / (U * U)
    };
    let mut before = 0.0;
    for i in 0..of.iterations {
        if i + 100 == of.iterations {
            before = factor(&solver);
        }
        solver.begin_step(1.0).unwrap();
        solver.outer_iter(&[]).unwrap_or_else(|e| panic!("iteration {i}: {e}"));
        solver.end_step().unwrap();
    }
    let _ = std::fs::remove_dir_all(&dir);
    let m = &solver.flow.m.mesh;
    let f = factor(&solver);
    // the mean speed over the whole section, from what comes in through the mesh's opening
    let inflow: f64 = m.patches().iter().filter(|p| p.name.ends_with("Opening 1")).flat_map(|p| p.faces()).map(|f| U * norm(m.face_areas()[f])).sum();
    let section = 0.125 * SIDES as f64 * D * D * (2.0 * PI / SIDES as f64).sin();
    (f, f / before - 1.0, cells, inflow / section)
}

/// Runs `friction` and holds it against `exact` within `within` (a share).
fn check(tag: &str, of: Pipe, exact: f64, within: f64) {
    let t = std::time::Instant::now();
    let (f, moved, cells, bulk) = friction(tag, &of);
    let off = f / exact - 1.0;
    println!("{{\"case\": \"pipe_inside_part\", \"run\": \"{tag}\", \"re\": {}, \"cells\": {cells}, \"friction_factor\": {f:.6}, \"reference\": {exact:.6}, \"error_pct\": {:.3}, \"last_100_iterations_pct\": {:.3}, \"seconds\": {:.0}}}", of.re, 100.0 * off, 100.0 * moved, t.elapsed().as_secs_f64());
    // (coarser cells round the opening off more)
    assert!((bulk - 1.0).abs() < 5e-3 * of.cells.max(1.0), "the opening of the mesh lets in {bulk} of the pipe's flow");
    assert!(off.abs() < within, "{tag}: friction factor {f} against {exact} ({:+.2} %)", 100.0 * off);
}

#[test]
fn a_laminar_pipe_has_the_friction_of_hagen_and_poiseuille() {
    for (tag, tilt) in [("laminar-straight", 0.0), ("laminar-askew", 25.0)] {
        check(tag, Pipe { re: 50.0, model: "laminar", long: 6.0, tilt, cells: 1.0, iterations: 200 }, 64.0 / 50.0, 0.015);
    }
}

/// Petukhov's friction factor of a smooth pipe, (0.790 ln Re − 1.64)⁻² for Re 3000 to 5·10⁶.
fn petukhov(re: f64) -> f64 {
    (0.790 * re.ln() - 1.64).powi(-2)
}

#[test]
#[ignore = "about 10 minutes: 20 diameters of pipe with prism layers down to the wall"]
fn a_turbulent_pipe_askew_has_the_friction_of_a_smooth_pipe() {
    check("turbulent-askew", Pipe { re: 1e5, model: "k_omega_sst", long: 20.0, tilt: 25.0, cells: 1.0, iterations: 400 }, petukhov(1e5), 0.03);
}

#[test]
#[ignore = "about 20 minutes: 20 diameters of pipe with prism layers down to the wall"]
fn a_turbulent_pipe_along_the_mesh_has_the_friction_of_a_smooth_pipe() {
    check("turbulent-straight", Pipe { re: 1e5, model: "k_omega_sst", long: 20.0, tilt: 0.0, cells: 1.0, iterations: 400 }, petukhov(1e5), 0.05);
}

/// The turbulent pipe askew again on cells 0.7 times as large as the mesh picks itself. The correlation is
/// good to about 5 %.
#[test]
#[ignore = "about an hour on four threads: 500 000 cells"]
fn a_turbulent_pipe_askew_on_finer_cells() {
    check("turbulent-askew-x0.7", Pipe { re: 1e5, model: "k_omega_sst", long: 20.0, tilt: 25.0, cells: 0.7, iterations: 600 }, petukhov(1e5), 0.05);
}

/// The laminar pipe again on cells 2, 1.4 and 0.7 times as large as the mesh picks itself.
#[test]
#[ignore = "about 5 minutes: the finest has 70 000 cells"]
fn a_laminar_pipe_on_coarser_and_finer_cells() {
    for (cells, within) in [(2.0, 0.01), (1.4, 0.004), (0.7, 0.004)] {
        for (lies, tilt) in [("straight", 0.0), ("askew", 25.0)] {
            check(&format!("laminar-{lies}-x{cells}"), Pipe { re: 50.0, model: "laminar", long: 6.0, tilt, cells, iterations: 500 }, 64.0 / 50.0, within);
        }
    }
}
