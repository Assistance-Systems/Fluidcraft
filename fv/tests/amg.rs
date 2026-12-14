//! Aggregation multigrid as the preconditioner of PCG: same answers as DIC-PCG, far fewer
//! iterations on stretched cells and big jumps in the coefficient, iterations that stay flat
//! under refinement, frozen (overset) rows, distorted and non-hexahedral meshes, results that do
//! not depend on the number of threads, and mixed precision.

use fluidcraft_fv::amg;
use fluidcraft_fv::field::{Bc, ScalarField};
use fluidcraft_fv::ops;
use fluidcraft_fv::solve::{self, AmgSettings, Arith, Controls, Cycle, SolveInfo, SymSolver};
use fluidcraft_fv::{FvMesh, LduMatrix, V3};
use fluidcraft_mesh::block::{BlockMesh, CellShape};

fn exact3(x: V3) -> f64 {
    (2.0 * x[0] + 0.5).sin() * (1.5 * x[1] + 0.3).cos() * (0.7 * x[2]).exp()
}

fn mesh(n: [usize; 3], size: [f64; 3], shape: CellShape, distort: f64) -> FvMesh {
    FvMesh::new(BlockMesh::new(n, [0.0; 3], size).shape(shape).distort(distort).build().unwrap())
}

fn cube(n: usize) -> FvMesh {
    mesh([n; 3], [1.0; 3], CellShape::Hex, 0.0)
}

/// −∇²φ = S with φ = exact3 on the boundary.
fn poisson(m: &FvMesh) -> LduMatrix {
    let mut phi = ScalarField::uniform(m, "phi", 0.0, Bc::Fixed);
    phi.fix_all(m, exact3);
    let mut a = ops::laplacian(m, &ops::uniform_gamma(m, 1.0), &phi, None);
    ops::add_source(m, &mut a, |x| (4.0 + 2.25 - 0.49) * exact3(x));
    a
}

/// A pressure-like equation: zero-gradient walls all round, a source of zero sum, coefficient 1
/// below z = ½ of the box and `jump` above, the level pinned in cell 0 (when `pin`).
fn pressure_like(m: &FvMesh, jump: f64, pin: bool) -> LduMatrix {
    let phi = ScalarField::uniform(m, "p", 0.0, Bc::ZeroGradient);
    let top = m.mesh.points().iter().fold(0.0f64, |s, p| s.max(p[2]));
    let cf = m.mesh.face_centres();
    let gamma: Vec<f64> = (0..cf.len()).map(|f| if cf[f][2] > 0.5 * top { jump } else { 1.0 }).collect();
    let mut a = ops::laplacian(m, &gamma, &phi, None);
    let vol = m.mesh.cell_volumes();
    let cc = m.mesh.cell_centres();
    let s: Vec<f64> = (0..m.n_cells()).map(|c| exact3(cc[c]) * vol[c]).collect();
    let mean = s.iter().sum::<f64>() / s.len() as f64;
    for (b, v) in a.source.iter_mut().zip(&s) {
        *b += v - mean;
    }
    if pin {
        a.diag[0] *= 2.0;
    }
    a
}

fn tight() -> Controls {
    Controls { tolerance: 1e-12, rel_tol: 0.0, max_iter: 5000 }
}

/// A coarse-enough hierarchy that the small test meshes get several levels.
fn small() -> AmgSettings {
    AmgSettings { max_coarse: 100, ..AmgSettings::default() }
}

fn run(kind: SymSolver, s: AmgSettings, a: &LduMatrix, m: &FvMesh, c: &Controls) -> (Vec<f64>, SolveInfo) {
    let old = solve::amg_settings();
    solve::set_amg_settings(s);
    let mut x = vec![0.0; m.n_cells()];
    let info = solve::with_sym_solver(kind, || solve::pcg(a, m, &mut x, c));
    solve::set_amg_settings(old);
    (x, info)
}

fn rel_diff(x: &[f64], y: &[f64]) -> f64 {
    let d = x.iter().zip(y).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
    d / y.iter().map(|v| v.abs()).fold(1e-300, f64::max)
}

/// The residual of `x` normalised as the solver does for a zero start.
fn true_residual(a: &LduMatrix, m: &FvMesh, x: &[f64]) -> f64 {
    a.residual(m, x).iter().map(|v| v.abs()).sum::<f64>() / a.norm_factor(m, &vec![0.0; x.len()])
}

#[test]
fn poisson_matches_dic() {
    for (shape, distort) in [(CellShape::Hex, 0.0), (CellShape::Hex, 0.25)] {
        let m = mesh([18; 3], [1.0; 3], shape, distort);
        let a = poisson(&m);
        let (xd, id) = run(SymSolver::Dic, small(), &a, &m, &tight());
        let (xa, ia) = run(SymSolver::Amg, small(), &a, &m, &tight());
        println!("Poisson {shape:?} distort {distort}: DIC {} iters, AMG {} iters", id.iterations, ia.iterations);
        assert!(id.converged && ia.converged, "{id:?} {ia:?}");
        assert!(rel_diff(&xa, &xd) < 1e-9, "{}", rel_diff(&xa, &xd));
        assert!(true_residual(&a, &m, &xa) < 1e-11);
        assert!(ia.iterations < id.iterations, "{} vs {}", ia.iterations, id.iterations);
        // the solution is the discretisation's: close to the exact one
        let cc = m.mesh.cell_centres();
        let err = (0..m.n_cells()).map(|c| (xa[c] - exact3(cc[c])).abs()).fold(0.0, f64::max);
        assert!(err < 0.05, "{err}");
    }
}

#[test]
fn all_neumann_with_pinned_cell() {
    let m = cube(20);
    let a = pressure_like(&m, 1.0, true);
    let (xd, id) = run(SymSolver::Dic, small(), &a, &m, &tight());
    let (xa, ia) = run(SymSolver::Amg, small(), &a, &m, &tight());
    println!("pinned Neumann: DIC {} iters, AMG {} iters", id.iterations, ia.iterations);
    assert!(id.converged && ia.converged);
    assert!(rel_diff(&xa, &xd) < 1e-8, "{}", rel_diff(&xa, &xd));
    assert!(true_residual(&a, &m, &xa) < 1e-11);
    assert!(ia.iterations < id.iterations);
}

/// Without the pin the matrix is singular (a constant is in its null space) and the source has
/// zero sum: the coarsest factorisation breaks down, Gauss–Seidel sweeps stand in, and CG still
/// finds a solution (up to a constant).
#[test]
fn singular_pure_neumann_falls_back_on_sweeps() {
    let m = cube(20);
    let a = pressure_like(&m, 1.0, false);
    let (xa, ia) = run(SymSolver::Amg, small(), &a, &m, &tight());
    println!("pure Neumann: AMG {ia:?}");
    assert!(ia.converged, "{ia:?}");
    assert!(true_residual(&a, &m, &xa) < 1e-11);
    let (xd, _) = run(SymSolver::Dic, small(), &a, &m, &tight());
    let level = |x: &[f64]| x.iter().sum::<f64>() / x.len() as f64;
    let (la, ld) = (level(&xa), level(&xd));
    let xa: Vec<f64> = xa.iter().map(|v| v - la).collect();
    let xd: Vec<f64> = xd.iter().map(|v| v - ld).collect();
    assert!(rel_diff(&xa, &xd) < 1e-8, "{}", rel_diff(&xa, &xd));
}

/// 4:1 flat cells and a 1000-fold jump in the coefficient: AMG needs a fraction of DIC's
/// iterations, and its iterations stay flat when the mesh is refined.
#[test]
fn flat_cells_and_jump_far_fewer_iterations_and_flat_under_refinement() {
    let jump = 1000.0;
    let mut amg_iters = Vec::new();
    for n in [20, 30, 40] {
        let m = mesh([n; 3], [4.0, 4.0, 1.0], CellShape::Hex, 0.0);
        let a = pressure_like(&m, jump, true);
        let (xa, ia) = run(SymSolver::Amg, AmgSettings::default(), &a, &m, &tight());
        assert!(ia.converged && true_residual(&a, &m, &xa) < 1e-9, "{n}: {ia:?}");
        if n == 30 {
            let (xd, id) = run(SymSolver::Dic, AmgSettings::default(), &a, &m, &tight());
            println!("{n}³: DIC {} iters, AMG {} iters", id.iterations, ia.iterations);
            assert!(id.converged);
            assert!(rel_diff(&xa, &xd) < 1e-8);
            assert!(ia.iterations * 4 < id.iterations, "AMG {} vs DIC {}", ia.iterations, id.iterations);
        }
        amg_iters.push(ia.iterations);
    }
    println!("AMG iterations at 20³, 30³, 40³: {amg_iters:?}");
    let growth = amg_iters[2] as f64 / amg_iters[0] as f64;
    assert!(growth < 1.5, "iterations grow {growth:.2}x for 8x the cells: {amg_iters:?}");
}

#[test]
fn v_w_and_f_cycles_and_sweep_counts_converge() {
    let m = mesh([24, 24, 24], [4.0, 4.0, 1.0], CellShape::Hex, 0.0);
    let a = pressure_like(&m, 1000.0, true);
    let (xd, _) = run(SymSolver::Dic, small(), &a, &m, &tight());
    for (cycle, pre, post) in [
        (Cycle::V, 1, 1),
        (Cycle::W, 1, 1),
        (Cycle::F, 1, 1),
        (Cycle::V, 2, 2),
        (Cycle::W, 2, 2),
        // unequal sweeps: not a symmetric operator, CG runs in its flexible form
        (Cycle::V, 1, 2),
        (Cycle::F, 2, 1),
    ] {
        let s = AmgSettings { cycle, pre_sweeps: pre, post_sweeps: post, ..small() };
        let (xa, ia) = run(SymSolver::Amg, s, &a, &m, &tight());
        println!("{cycle:?} {pre}+{post}: {} iters", ia.iterations);
        assert!(ia.converged, "{cycle:?} {pre}+{post}: {ia:?}");
        assert!(rel_diff(&xa, &xd) < 1e-8);
    }
}

/// A hexahedral mesh with distorted cells, and tetrahedra, prisms and polyhedra.
#[test]
fn distorted_and_non_hex_meshes() {
    for (shape, n, distort) in [
        (CellShape::Hex, [16, 16, 16], 0.3),
        (CellShape::Tet, [10, 10, 10], 0.0),
        (CellShape::Tet, [10, 10, 10], 0.2),
        (CellShape::Prism, [14, 14, 3], 0.0),
        (CellShape::Poly, [10, 10, 10], 0.0),
    ] {
        let m = mesh(n, [1.0; 3], shape, distort);
        let a = pressure_like(&m, 50.0, true);
        let (xd, id) = run(SymSolver::Dic, small(), &a, &m, &tight());
        let (xa, ia) = run(SymSolver::Amg, small(), &a, &m, &tight());
        println!(
            "{shape:?} {n:?} distort {distort}: {} cells, DIC {} iters, AMG {} iters",
            m.n_cells(),
            id.iterations,
            ia.iterations
        );
        assert!(id.converged && ia.converged, "{shape:?}: {id:?} {ia:?}");
        assert!(rel_diff(&xa, &xd) < 1e-8, "{shape:?}: {}", rel_diff(&xa, &xd));
    }
}

/// Frozen cells (overset holes and fringe) become rows with only a diagonal. They keep their
/// values, the rest of the solve is unaffected, and the hierarchy is built again when the
/// frozen pattern changes (and only then).
#[test]
fn frozen_rows() {
    let m = mesh([20, 20, 20], [1.0; 3], CellShape::Hex, 0.0);
    let cc = m.mesh.cell_centres();
    let n = m.n_cells();
    let hole = |lo: f64, hi: f64| -> Vec<bool> {
        (0..n)
            .map(|c| (lo..hi).contains(&cc[c][0]) && (0.3..0.7).contains(&cc[c][1]) && (0.3..0.7).contains(&cc[c][2]))
            .collect()
    };
    let make = |frozen: &[bool], scale: f64| {
        let mut a = pressure_like(&m, 1.0, true);
        for d in a.diag.iter_mut() {
            *d *= scale;
        }
        for u in a.upper.iter_mut().chain(a.lower.iter_mut()) {
            *u *= scale;
        }
        let x0: Vec<f64> = (0..n).map(|c| 1.0 + cc[c][0]).collect();
        a.freeze(&m, frozen, &x0);
        (a, x0)
    };
    let (fa, fb) = (hole(0.3, 0.6), hole(0.45, 0.75));
    assert!(fa.iter().filter(|&&f| f).count() > 100);
    let old = solve::amg_settings();
    solve::set_amg_settings(small());
    amg::clear_cache();
    amg::take_stats();
    let check = |frozen: &[bool], scale: f64| {
        let (a, x0) = make(frozen, scale);
        let mut x = vec![0.0; n];
        let ia = solve::with_sym_solver(SymSolver::Amg, || solve::pcg(&a, &m, &mut x, &tight()));
        let mut xd = vec![0.0; n];
        let id = solve::with_sym_solver(SymSolver::Dic, || solve::pcg(&a, &m, &mut xd, &tight()));
        assert!(ia.converged && id.converged, "{ia:?} {id:?}");
        assert!(rel_diff(&x, &xd) < 1e-8, "{}", rel_diff(&x, &xd));
        for c in 0..n {
            if frozen[c] {
                assert!((x[c] - x0[c]).abs() < 1e-10, "cell {c}: {} vs {}", x[c], x0[c]);
            }
        }
        println!(
            "frozen {} cells: AMG {} iters, DIC {} iters",
            frozen.iter().filter(|&&f| f).count(),
            ia.iterations,
            id.iterations
        );
        amg::take_stats()
    };
    let s1 = check(&fa, 1.0);
    assert_eq!((s1.setups, s1.refills), (1, 0), "{s1:?}");
    // new coefficients, same frozen cells: only the sums again
    let s2 = check(&fa, 3.0);
    assert_eq!((s2.setups, s2.refills), (0, 1), "{s2:?}");
    // another frozen pattern: a new hierarchy
    let s3 = check(&fb, 3.0);
    assert_eq!((s3.setups, s3.refills), (1, 0), "{s3:?}");
    // everything frozen but one cell: all rows but one are diagonal-only
    let mut most = vec![true; n];
    most[0] = false;
    most[1] = false;
    let _ = check(&most, 1.0);
    solve::set_amg_settings(old);
}

/// Another mesh gets its own hierarchy; the same mesh with changed coefficients reuses it.
#[test]
fn hierarchy_is_kept_per_mesh_and_rebuilt_when_the_strong_couplings_change() {
    let old = solve::amg_settings();
    solve::set_amg_settings(small());
    amg::clear_cache();
    amg::take_stats();
    let m = mesh([16; 3], [4.0, 4.0, 1.0], CellShape::Hex, 0.0);
    let go = |a: &LduMatrix, m: &FvMesh| {
        let mut x = vec![0.0; m.n_cells()];
        let info = solve::with_sym_solver(SymSolver::Amg, || solve::pcg(a, m, &mut x, &tight()));
        assert!(info.converged);
        amg::take_stats()
    };
    let a = pressure_like(&m, 1.0, true);
    assert_eq!(go(&a, &m).setups, 1);
    // a smooth change of the coefficients: the strong couplings stay
    let mut b = a.clone();
    for (u, l) in b.upper.iter_mut().zip(b.lower.iter_mut()) {
        *u *= 1.05;
        *l *= 1.05;
    }
    for d in b.diag.iter_mut() {
        *d *= 1.05;
    }
    let s = go(&b, &m);
    assert_eq!((s.setups, s.refills), (0, 1), "{s:?}");
    // another cycle or sweep count does not touch the aggregation
    solve::set_amg_settings(AmgSettings { cycle: Cycle::V, pre_sweeps: 2, post_sweeps: 2, ..small() });
    let s = go(&b, &m);
    assert_eq!((s.setups, s.refills), (0, 1), "{s:?}");
    solve::set_amg_settings(small());
    // faces that are weak in one place and strong in another (a stretched cell turned, an
    // interface moved): many strong couplings flip, so the aggregation is made again
    let phi = ScalarField::uniform(&m, "p", 0.0, Bc::ZeroGradient);
    let gamma: Vec<f64> = (0..m.mesh.n_faces()).map(|f| if (f / 7) % 2 == 0 { 1.0 } else { 0.01 }).collect();
    let mut c = ops::laplacian(&m, &gamma, &phi, None);
    c.source = a.source.clone();
    c.diag[0] *= 2.0;
    let s = go(&c, &m);
    assert_eq!(s.setups, 1, "{s:?}");
    // another mesh
    let m2 = cube(12);
    let s = go(&pressure_like(&m2, 1.0, true), &m2);
    assert_eq!(s.setups, 1, "{s:?}");
    solve::set_amg_settings(old);
}

#[test]
fn auto_switches_on_the_cell_count_and_dic_is_untouched() {
    let m = cube(14);
    let a = pressure_like(&m, 1.0, true);
    let old = solve::amg_settings();
    // Auto below the limit: DIC, exactly as with SymSolver::Dic
    amg::take_stats();
    let (x_auto, i_auto) =
        run(SymSolver::Auto, AmgSettings { auto_min_cells: m.n_cells() + 1, ..small() }, &a, &m, &tight());
    assert_eq!(amg::take_stats().solves, 0);
    let (x_dic, i_dic) = run(SymSolver::Dic, small(), &a, &m, &tight());
    assert_eq!(i_auto.iterations, i_dic.iterations);
    assert!(x_auto.iter().zip(&x_dic).all(|(p, q)| p.to_bits() == q.to_bits()));
    // Auto at the limit: AMG
    let (_, i) = run(SymSolver::Auto, AmgSettings { auto_min_cells: m.n_cells(), ..small() }, &a, &m, &tight());
    assert!(i.converged);
    assert_eq!(amg::take_stats().solves, 1);
    assert_eq!(solve::sym_solver(), SymSolver::Auto);
    assert_eq!(solve::amg_settings(), old);
    assert_eq!(AmgSettings::default().auto_min_cells, 200_000);
}

/// A small mesh needs no hierarchy at all: one level, the dense solve.
#[test]
fn a_mesh_below_max_coarse_is_solved_directly() {
    let m = cube(6);
    let a = pressure_like(&m, 10.0, true);
    let s = AmgSettings { max_coarse: 1000, ..AmgSettings::default() };
    let (x, info) = run(SymSolver::Amg, s, &a, &m, &tight());
    assert!(info.converged && info.iterations <= 2, "{info:?}");
    assert!(true_residual(&a, &m, &x) < 1e-11);
}

/// The solution does not depend on the number of threads: bit for bit, in 64 bits and mixed.
#[test]
fn results_are_the_same_on_one_and_four_threads() {
    // enough cells for the parallel branches of the sweeps (colours of 16 384 rows and more)
    let m = mesh([34, 34, 34], [4.0, 4.0, 1.0], CellShape::Hex, 0.0);
    let a = pressure_like(&m, 1000.0, true);
    for (arith, cycle) in
        [(Arith::Double, Cycle::V), (Arith::Double, Cycle::W), (Arith::Double, Cycle::F), (Arith::Mixed, Cycle::W)]
    {
        {
            let go = |threads: usize| {
                let pool = rayon::ThreadPoolBuilder::new().num_threads(threads).build().unwrap();
                pool.install(|| {
                    solve::set_amg_settings(AmgSettings { cycle, ..AmgSettings::default() });
                    let mut x = vec![0.0; m.n_cells()];
                    let info = solve::with_arith(arith, || {
                        solve::with_sym_solver(SymSolver::Amg, || solve::pcg(&a, &m, &mut x, &tight()))
                    });
                    (x, info)
                })
            };
            let (x1, i1) = go(1);
            let (x4, i4) = go(4);
            println!("{arith:?} {cycle:?}: {} iterations on 1 and {} on 4 threads", i1.iterations, i4.iterations);
            assert!(i1.converged);
            assert_eq!(i1.iterations, i4.iterations);
            assert_eq!(i1.final_residual.to_bits(), i4.final_residual.to_bits());
            assert!(x1.iter().zip(&x4).all(|(p, q)| p.to_bits() == q.to_bits()), "{arith:?} {cycle:?}");
        }
    }
}

/// Mixed precision: 32-bit AMG cycles inside 64-bit refinement reach the same tolerance and the
/// same solution as the 64-bit solve.
#[test]
fn mixed_precision_reaches_the_same_tolerance() {
    let c = Controls { tolerance: 1e-10, rel_tol: 0.0, max_iter: 5000 };
    for (n, size, jump) in [(24, [1.0; 3], 1.0), (24, [4.0, 4.0, 1.0], 1000.0)] {
        let m = mesh([n; 3], size, CellShape::Hex, 0.0);
        let a = pressure_like(&m, jump, true);
        let (xd, id) = run(SymSolver::Amg, small(), &a, &m, &c);
        solve::take_mixed_stats();
        let (xm, im) = solve::with_arith(Arith::Mixed, || run(SymSolver::Amg, small(), &a, &m, &c));
        let st = solve::take_mixed_stats();
        println!("jump {jump}: double {} iters, mixed {} iters\n  {st:?}", id.iterations, im.iterations);
        assert!(im.converged, "{im:?}");
        assert!(st.iterations_32 > 0, "{st:?}");
        assert_eq!(id.initial_residual, im.initial_residual);
        assert!(true_residual(&a, &m, &xm) < 1.5e-10, "{}", true_residual(&a, &m, &xm));
        assert!(rel_diff(&xm, &xd) < 1e-7, "{}", rel_diff(&xm, &xd));
        // the iteration count is about that of the 64-bit solve
        assert!(im.iterations <= id.iterations * 2 + 10, "{} vs {}", im.iterations, id.iterations);
    }
}

/// A tolerance at the round-off floor of the 64-bit residual (1e-12 of this problem's scale):
/// refinement notices that it gains nothing and finishes in 64 bits, as for DIC.
#[test]
fn mixed_precision_at_the_round_off_floor_finishes() {
    let m = mesh([20; 3], [4.0, 4.0, 1.0], CellShape::Hex, 0.0);
    let a = pressure_like(&m, 1000.0, true);
    solve::take_mixed_stats();
    let (_, im) = solve::with_arith(Arith::Mixed, || run(SymSolver::Amg, small(), &a, &m, &tight()));
    let st = solve::take_mixed_stats();
    println!("{im:?}\n  {st:?}");
    assert!(im.converged, "{im:?}");
    assert!(im.iterations < 400, "{im:?}");
}

/// The relative tolerance, the iteration limit and the starting residual mean what they mean
/// for DIC.
#[test]
fn controls_mean_the_same() {
    let m = cube(20);
    let a = pressure_like(&m, 1.0, true);
    let c = Controls { tolerance: 1e-12, rel_tol: 0.01, max_iter: 1000 };
    let (_, id) = run(SymSolver::Dic, small(), &a, &m, &c);
    let (_, ia) = run(SymSolver::Amg, small(), &a, &m, &c);
    assert_eq!(id.initial_residual, ia.initial_residual);
    assert!(ia.converged && ia.final_residual < 0.01 * ia.initial_residual, "{ia:?}");
    // the iteration limit
    let c = Controls { tolerance: 1e-14, rel_tol: 0.0, max_iter: 2 };
    let (_, ia) = run(SymSolver::Amg, small(), &a, &m, &c);
    assert_eq!(ia.iterations, 2);
    assert!(!ia.converged);
    // already converged: no iterations
    let mut x = vec![0.0; m.n_cells()];
    let zero = LduMatrix { source: vec![0.0; m.n_cells()], ..a.clone() };
    let info = solve::with_sym_solver(SymSolver::Amg, || solve::pcg(&zero, &m, &mut x, &tight()));
    assert!(info.converged && info.iterations == 0);
}
