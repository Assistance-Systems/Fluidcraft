// SPDX-License-Identifier: AGPL-3.0-or-later
//! Grid refinement keeps a uniform stream uniform: no spurious velocity or mass
//! change where the levels meet.
use fluidcraft::geometry::{Grid, Sphere};
use fluidcraft::refine::{Adapt, Criterion, Refined, Region};
use fluidcraft::solver::{Face, Obstacle, Setup, Solver};

const U: f64 = 0.05;

#[test]
fn uniform_stream_crosses_level_boundaries() {
    let dx = 0.25;
    let faces = [[Face::Velocity, Face::Pressure], [Face::Velocity, Face::Velocity], [Face::Velocity, Face::Velocity]];
    let base = Setup {
        collision: Default::default(),
        grid: Grid::new([24, 12, 12], [0.5 * dx; 3], dx),
        faces,
        nu: 0.02,
        smagorinsky: None,
        obstacles: vec![],
        velocity: Box::new(|_| [U, 0.0, 0.0]),
        ramp_steps: 0,
        incompressible: true,
        sponge: None,
        precision: Default::default(),
    };
    let mut r = Refined::new(base, &[Region { lo: [6, 3, 3], hi: [18, 9, 9] }], || Box::new(|_| [U, 0.0, 0.0])).expect("levels");
    for _ in 0..150 {
        r.step();
    }
    let mut worst: f64 = 0.0;
    for &x in &[1.0, 1.6, 2.0, 3.0, 4.4, 5.0] {
        for &y in &[0.8, 1.5, 2.2] {
            let (rho, u) = r.sample_moments([x, y, 1.5]);
            worst = worst.max((u[0] / U - 1.0).abs()).max(u[1].abs() / U).max(u[2].abs() / U);
            assert!((rho - 1.0).abs() < 1e-3, "density {rho} at ({x}, {y})");
        }
    }
    assert!(worst < 1e-3, "velocity error {worst} of the stream");
    assert_eq!(r.level_at([3.0, 1.5, 1.5]), 1);
}

const FACES: [[Face; 2]; 3] = [[Face::Velocity, Face::Pressure], [Face::Velocity, Face::Velocity], [Face::Velocity, Face::Velocity]];

/// Sphere of diameter 1 at the origin in the box [-3, 6] × [-3, 3]².
fn sphere(dx: f64, nu: f64) -> Setup {
    let dims = [(9.0 / dx).round() as usize, (6.0 / dx).round() as usize, (6.0 / dx).round() as usize];
    Setup {
        collision: Default::default(),
        grid: Grid::new(dims, [-3.0 + 0.5 * dx; 3], dx),
        faces: FACES,
        nu,
        smagorinsky: None,
        obstacles: vec![Obstacle { shape: Box::new(Sphere { c: [0.0; 3], r: 0.5 }), measure: true }],
        velocity: Box::new(|_| [U, 0.0, 0.0]),
        ramp_steps: 0,
        incompressible: true,
        sponge: None,
        precision: Default::default(),
    }
}

/// Validation case lbm-refinement: the sphere at Re = 20 on a two-level grid (coarse 1/4,
/// fine box 1/8 around the body and wake) gives the drag of the uniform 1/8 grid.
#[test]
#[cfg_attr(debug_assertions, ignore = "release only: cargo xtask validate lbm-refinement")]
fn refined_sphere_drag_matches_uniform_grid() {
    let n = 8.0;
    let dx = 1.0 / n;
    let nu = U * n / 20.0;
    let cd = |f: f64| f / (0.5 * U * U * std::f64::consts::PI * (0.5 / dx).powi(2));
    let steps = (2.0 * 9.0 / dx / U) as usize;
    let mean_force = |step: &mut dyn FnMut() -> f64, steps: usize| {
        let avg = steps / 5;
        (0..steps).map(|k| (k, step())).filter(|(k, _)| *k >= steps - avg).map(|(_, f)| f).sum::<f64>() / avg as f64
    };
    let mut s = Solver::new(sphere(dx, nu));
    let cd_uniform = cd(mean_force(&mut || { s.step(); s.force[0] }, steps));

    let base = sphere(2.0 * dx, nu / 2.0);
    let g = base.grid;
    let cell = |x: f64, a: usize| ((x - (g.origin[a] - g.dx)) / (2.0 * dx)).round() as usize;
    let region = Region { lo: [cell(-1.5, 0), cell(-1.25, 1), cell(-1.25, 2)], hi: [cell(3.0, 0), cell(1.25, 1), cell(1.25, 2)] };
    let mut r = Refined::new(base, &[region], || Box::new(|_| [U, 0.0, 0.0])).expect("levels");
    let cd_refined = cd(mean_force(&mut || { r.step(); r.force[0] }, steps / 2));
    let (cells, _) = r.cells();
    let diff = cd_refined / cd_uniform - 1.0;
    println!("lbm-refinement n8: Cd uniform {cd_uniform:.4} ({} cells), refined {cd_refined:.4} ({cells} cells), {:+.2} %", s.grid.n(), diff * 100.0);
    // measured 2026-12-25: 2.9265 against 2.9325, +0.21 %
    assert!(diff.abs() < 0.01, "refined drag {cd_refined} against uniform {cd_uniform}");
    assert!(cells * 4 < s.grid.n(), "refinement should need far fewer cells");
}

/// Sphere of diameter 1 in a sponged tunnel with one or two refinement boxes.
fn build(levels: usize) -> Refined {
    let dx = 0.25;
    let faces = [[Face::Velocity, Face::Pressure], [Face::Velocity, Face::Velocity], [Face::Velocity, Face::Velocity]];
    let base = Setup {
        collision: Default::default(),
        grid: Grid::new([36, 24, 24], [-3.0 + 0.5 * dx; 3], dx),
        faces,
        nu: 0.004,
        smagorinsky: None,
        obstacles: vec![Obstacle { shape: Box::new(Sphere { c: [0.0; 3], r: 0.5 }), measure: true }],
        velocity: Box::new(|_| [U, 0.0, 0.0]),
        ramp_steps: 0,
        incompressible: true,
        sponge: Some((3, 0.15)),
        precision: Default::default(),
    };
    // level 1: [-1.75, 3.25] × [-1.5, 1.5]², level 2 inside it: [-1, 1.5] × [-0.875, 0.875]²
    let mut regions = vec![Region { lo: [5, 6, 6], hi: [25, 18, 18] }];
    if levels > 2 {
        regions.push(Region { lo: [6, 5, 5], hi: [20, 19, 19] });
    }
    Refined::new(base, &regions, || Box::new(|_| [U, 0.0, 0.0])).expect("levels")
}

/// Every box keeps a small box around the sphere; the flow decides the rest.
fn adapt() -> Adapt {
    Adapt {
        criterion: Criterion::Vorticity,
        threshold: 0.05,
        u_ref: U,
        max_cells: 0,
        keep: vec![([-1.0, -1.0, -1.0], [1.0, 1.0, 1.0]), ([-0.75, -0.75, -0.75], [0.75, 0.75, 0.75])],
        clear: 5,
    }
}

/// A box moved while a uniform stream runs through it leaves the stream uniform: the cells it
/// keeps keep their populations, the new ones come from the parent.
#[test]
fn regrid_keeps_a_uniform_stream() {
    let dx = 0.25;
    let base = Setup {
        collision: Default::default(),
        grid: Grid::new([24, 12, 12], [0.5 * dx; 3], dx),
        faces: FACES,
        nu: 0.02,
        smagorinsky: None,
        obstacles: vec![],
        velocity: Box::new(|_| [U, 0.0, 0.0]),
        ramp_steps: 0,
        incompressible: true,
        sponge: None,
        precision: Default::default(),
    };
    let mut r = Refined::new(base, &[Region { lo: [6, 3, 3], hi: [12, 9, 9] }], || Box::new(|_| [U, 0.0, 0.0])).expect("levels");
    for _ in 0..30 {
        r.step();
    }
    let before = r.levels[1].solver.grid;
    // the part's box moved downstream: the level must follow
    let a = Adapt { keep: vec![([2.5, 1.0, 1.0], [4.5, 2.0, 2.0])], clear: 2, ..adapt() };
    let rep = r.regrid(&a).expect("regrid");
    assert!(rep.any(), "{rep:?}");
    let after = r.levels[1].solver.grid;
    assert!(after.origin[0] >= before.origin[0] + 0.5, "box did not move: {:?} → {:?}", before.origin, after.origin);
    for _ in 0..100 {
        r.step();
    }
    let mut worst: f64 = 0.0;
    for &x in &[1.0, 2.0, 3.0, 3.6, 4.4, 5.0] {
        for &y in &[0.8, 1.5, 2.2] {
            let (rho, u) = r.sample_moments([x, y, 1.5]);
            worst = worst.max((u[0] / U - 1.0).abs()).max(u[1].abs() / U).max(u[2].abs() / U);
            assert!((rho - 1.0).abs() < 1e-3, "density {rho} at ({x}, {y})");
        }
    }
    assert!(worst < 1e-3, "velocity error {worst} of the stream after the regrid");
    // nothing to change the second time
    assert!(!r.regrid(&a).unwrap().any());
}

/// The boxes start larger than the young wake needs, fit themselves to it, and reach further
/// downstream than upstream.
#[test]
fn dynamic_boxes_follow_the_wake() {
    let mut r = build(3);
    let a = adapt();
    let first = fluidcraft::refine::grid_bounds(&r.levels[1].solver.grid);
    let mut moved = 0;
    for _ in 0..4 {
        for _ in 0..25 {
            r.step();
        }
        let rep = r.regrid(&a).expect("regrid");
        moved += rep.any() as usize;
    }
    let last = fluidcraft::refine::grid_bounds(&r.levels[1].solver.grid);
    assert!(moved > 0, "the boxes never moved");
    // it reaches further into the wake than upstream
    assert!(last.1[0] > -last.0[0] + 0.5, "level 1 does not follow the wake: {first:?} → {last:?}");
    assert!(r.force[0].is_finite() && r.force[0] > 0.0, "{:?}", r.force);
    // the finest box still holds the sphere with its margin
    let fine = fluidcraft::refine::grid_bounds(&r.levels[2].solver.grid);
    assert!(fine.0[0] <= -0.75 && fine.1[0] >= 0.75, "{fine:?}");
}

/// Validation case lbm-dynamic-refinement: the sphere at Re = 100 in the wind tunnel, 16
/// cells across on the finest of three levels, with the boxes starting around the sphere and
/// following |ω|Δx/U > 0.05, gives the drag of one uniform grid of the finest spacing.
#[test]
#[cfg_attr(debug_assertions, ignore = "release only: cargo xtask validate lbm-dynamic-refinement")]
fn dynamic_refinement_sphere_drag_matches_uniform_grid() {
    use fluidcraft::tunnel::{RefineMode, RefineOpts, TunnelCase, TunnelOpts};
    let tris = fluidcraft::stl::icosphere([0.0; 3], 0.5, 4);
    let refinement = RefineOpts { mode: RefineMode::Fixed, levels: 2, wake: 0.0, dynamic: true, threshold: 0.05, ..Default::default() };
    let o = TunnelOpts { cells: 16, speed: 1.0, nu: 0.01, flow_throughs: 2.0, refinement, ..Default::default() };
    let mut c = TunnelCase::new(fluidcraft::geometry::TriMesh::new(tris), &o, false).unwrap();
    let mut cds = vec![];
    while !c.done() {
        cds.push(c.advance(50).cd);
    }
    let tail = &cds[cds.len() * 4 / 5..];
    let cd = tail.iter().sum::<f64>() / tail.len() as f64;
    // uniform grid, 16 cells across, same tunnel (reference.csv)
    let uniform = 1.2793;
    let diff = cd / uniform - 1.0;
    println!("lbm-dynamic-refinement n16: C_D {cd:.4} against uniform {uniform}, {:+.2} %, {} regrids, {:.3} M cells", diff * 100.0, c.regrids.len(), c.total_cells() as f64 / 1e6);
    assert!(!c.regrids.is_empty(), "the boxes never moved");
    assert!(diff.abs() < 0.01, "C_D {cd} against {uniform}");
}

#[cfg(feature = "gpu")]
mod gpu {
    use super::*;
    use fluidcraft::sim::Sim;

    /// Validation case lbm-refinement, GPU run: two and three levels on the GPU give the CPU
    /// result to single-precision round-off.
    #[test]
    fn gpu_refined_matches_cpu() {
        for (levels, steps) in [(2, 40), (3, 30)] {
            let mut cpu = build(levels);
            let mut fc = [0.0; 3];
            for _ in 0..steps {
                cpu.step();
                for a in 0..3 {
                    fc[a] += cpu.force[a] / steps as f64;
                }
            }
            let mut gpu = Sim::with_levels(build(levels), true).expect("GPU");
            let fg = gpu.advance(steps);
            let g = gpu.levels();
            for (l, (a, b)) in cpu.levels.iter().zip(&g.levels).enumerate() {
                let (_, ua) = a.solver.fields();
                let (_, ub) = b.solver.fields();
                let d = ua.iter().zip(&ub).map(|(x, y)| (0..3).map(|k| (x[k] - y[k]).abs() as f64).fold(0.0, f64::max)).fold(0.0, f64::max);
                println!("lbm-refinement gpu: {levels} levels, level {l}: max |du| {:.2e} of the stream", d / U);
                assert!(d / U < 1e-4, "level {l} of {levels}: GPU and CPU velocity differ by {d}");
            }
            let df = (fc[0] - fg[0]).abs() / fc[0].abs();
            println!("lbm-refinement gpu: {levels} levels, drag CPU {:.6e} GPU {:.6e}, relative difference {df:.2e}", fc[0], fg[0]);
            assert!(df < 1e-5, "{levels} levels: drag differs by {df}");
        }
    }

    /// Regridding on the GPU (read back, rebuild, upload) gives what it gives on the CPU.
    #[test]
    fn gpu_regrid_matches_cpu() {
        let a = adapt();
        let mut cpu = build(3);
        let mut gpu = Sim::with_levels(build(3), true).expect("GPU");
        for round in 0..3 {
            for _ in 0..25 {
                cpu.step();
            }
            gpu.advance(25);
            let rc = cpu.regrid(&a).expect("CPU regrid");
            let rg = gpu.regrid(&a).expect("GPU regrid");
            assert_eq!(rc.changed, rg.changed, "round {round}");
            assert_eq!(rc.cells_after, rg.cells_after, "round {round}");
        }
        gpu.advance(10);
        for _ in 0..10 {
            cpu.step();
        }
        let g = gpu.levels();
        for (l, (a, b)) in cpu.levels.iter().zip(&g.levels).enumerate() {
            assert_eq!(a.solver.grid.dims(), b.solver.grid.dims());
            let (_, ua) = a.solver.fields();
            let (_, ub) = b.solver.fields();
            let d = ua.iter().zip(&ub).map(|(x, y)| (0..3).map(|k| (x[k] - y[k]).abs() as f64).fold(0.0, f64::max)).fold(0.0, f64::max);
            println!("lbm-refinement gpu regrid: level {l}: max |du| {:.2e} of the stream", d / U);
            assert!(d / U < 1e-4, "level {l}: GPU and CPU velocity differ by {d}");
        }
    }
}
