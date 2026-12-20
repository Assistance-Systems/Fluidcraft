//! Mixed precision ("single precision" for the finite-volume solver): iterative refinement with
//! 32-bit inner solves gives the double-precision answer, converges to tight tolerances, and a
//! SIMPLEC run ends where the double-precision run does.

use fluidcraft_fv::field::{Bc, ScalarField};
use fluidcraft_fv::ops::{self, Convection};
use fluidcraft_fv::simple::{FlowBc, Settings, Simple};
use fluidcraft_fv::solve::{self, Arith, Controls, MixedStats, SolveInfo};
use fluidcraft_fv::{grad, FvMesh, LduMatrix, PatchKind, V3};
use fluidcraft_mesh::block::{BlockMesh, CellShape};

fn exact3(x: V3) -> f64 {
    (2.0 * x[0] + 0.5).sin() * (1.5 * x[1] + 0.3).cos() * (0.7 * x[2]).exp()
}

fn mesh(n: [usize; 3], shape: CellShape, distort: f64) -> FvMesh {
    FvMesh::new(BlockMesh::new(n, [0.0; 3], [1.0; 3]).shape(shape).distort(distort).build().unwrap())
}

/// −∇²φ = S with φ = offset + exact3 on the boundary.
fn poisson(m: &FvMesh, offset: f64) -> LduMatrix {
    let mut phi = ScalarField::uniform(m, "phi", 0.0, Bc::Fixed);
    phi.fix_all(m, |x| offset + exact3(x));
    let mut a = ops::laplacian(m, &ops::uniform_gamma(m, 1.0), &phi, None);
    ops::add_source(m, &mut a, |x| (4.0 + 2.25 - 0.49) * exact3(x));
    a
}

/// A pressure-like equation: zero-gradient walls all round, a source of zero sum, the level
/// pinned in cell 0 as the SIMPLEC pressure equation does.
fn pressure_like(m: &FvMesh) -> LduMatrix {
    let phi = ScalarField::uniform(m, "p", 0.0, Bc::ZeroGradient);
    let mut a = ops::laplacian(m, &ops::uniform_gamma(m, 1.0), &phi, None);
    let vol = m.mesh.cell_volumes();
    let cc = m.mesh.cell_centres();
    let s: Vec<f64> = (0..m.n_cells()).map(|c| exact3(cc[c]) * vol[c]).collect();
    let mean = s.iter().sum::<f64>() / s.len() as f64;
    for (b, v) in a.source.iter_mut().zip(&s) {
        *b += v - mean;
    }
    a.diag[0] *= 2.0;
    a
}

/// −∇·(Γ∇φ) + ∇·(uφ) = S, upwind matrix with the linear-upwind correction in the source.
fn convection_diffusion(m: &FvMesh) -> LduMatrix {
    let mut phi = ScalarField::uniform(m, "phi", 0.0, Bc::Fixed);
    phi.fix_all(m, exact3);
    let g = grad::least_squares(m, &phi);
    let flux = ops::flux_of(m, |_| [1.0, 0.6, 0.3]);
    let mut a = ops::laplacian(m, &ops::uniform_gamma(m, 0.05), &phi, Some(&g));
    a.add(&ops::convection(m, &flux, &phi, Convection::LinearUpwind, Some(&g)));
    ops::add_source(m, &mut a, |x| exact3(x) + 1.0);
    assert!(!a.is_symmetric());
    a
}

fn tight(tolerance: f64) -> Controls {
    Controls { tolerance, rel_tol: 0.0, max_iter: 5000 }
}

type Method = fn(&LduMatrix, &FvMesh, &mut [f64], &Controls) -> SolveInfo;

/// Solve from `x0` in `arith`: the solution, what the solver said, and the 32/64-bit split.
fn run_from(
    x0: f64,
    arith: Arith,
    method: Method,
    a: &LduMatrix,
    m: &FvMesh,
    c: &Controls,
) -> (Vec<f64>, SolveInfo, MixedStats) {
    solve::with_arith(arith, || {
        solve::take_mixed_stats();
        let mut x = vec![x0; m.n_cells()];
        let info = method(a, m, &mut x, c);
        (x, info, solve::take_mixed_stats())
    })
}

fn run(arith: Arith, method: Method, a: &LduMatrix, m: &FvMesh, c: &Controls) -> (Vec<f64>, SolveInfo, MixedStats) {
    run_from(0.0, arith, method, a, m, c)
}

/// max |x − y| / max |y|
fn rel_diff(x: &[f64], y: &[f64]) -> f64 {
    let d = x.iter().zip(y).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
    d / y.iter().map(|v| v.abs()).fold(1e-300, f64::max)
}

/// The true residual of `x`, normalised as the solver did for its start `x0`.
fn true_residual(a: &LduMatrix, m: &FvMesh, x0: f64, x: &[f64]) -> f64 {
    a.residual(m, x).iter().map(|v| v.abs()).sum::<f64>() / a.norm_factor(m, &vec![x0; x.len()])
}

fn compare(label: &str, method: Method, a: &LduMatrix, m: &FvMesh, c: &Controls) -> (SolveInfo, MixedStats, f64) {
    compare_from(0.0, label, method, a, m, c)
}

fn compare_from(
    x0: f64,
    label: &str,
    method: Method,
    a: &LduMatrix,
    m: &FvMesh,
    c: &Controls,
) -> (SolveInfo, MixedStats, f64) {
    let (xd, id, _) = run_from(x0, Arith::Double, method, a, m, c);
    let (xm, im, st) = run_from(x0, Arith::Mixed, method, a, m, c);
    let diff = rel_diff(&xm, &xd);
    println!(
        "{label}: {} cells\n  double: {id:?}, true residual {:.2e}\n  mixed:  {im:?}, true residual {:.2e}\n          {st:?}\n  max difference {diff:.2e} of max |x|",
        m.n_cells(),
        true_residual(a, m, x0, &xd),
        true_residual(a, m, x0, &xm)
    );
    assert!(id.converged && im.converged, "{label}: double {id:?}, mixed {im:?}");
    (im, st, diff)
}

#[test]
fn mixed_pcg_gives_the_double_answer_on_a_poisson_problem() {
    let m = mesh([20, 20, 20], CellShape::Hex, 0.2);
    let a = poisson(&m, 0.0);
    let (im, st, diff) = compare("Poisson, PCG", solve::pcg, &a, &m, &tight(1e-12));
    assert!(diff < 1e-8, "{diff}");
    // refinement did the work in 32 bits
    assert!(st.updates >= 2 && st.iterations_32 > 0 && st.fallbacks == 0, "{st:?}");
    assert_eq!(im.iterations, st.iterations_32 + st.iterations_64);
    // and the pressure-like (pinned, ill-conditioned) system
    let a = pressure_like(&m);
    let (_, st, diff) = compare("pressure-like, PCG", solve::pcg, &a, &m, &tight(1e-12));
    assert!(diff < 1e-8, "{diff}");
    assert!(st.iterations_32 > st.iterations_64, "{st:?}");
}

#[test]
fn mixed_bicgstab_gives_the_double_answer_on_a_convection_diffusion_problem() {
    let m = mesh([16, 16, 16], CellShape::Poly, 0.2);
    let a = convection_diffusion(&m);
    let (_, st, diff) = compare("convection-diffusion, BiCGStab", solve::bicgstab, &a, &m, &tight(1e-12));
    assert!(diff < 1e-8, "{diff}");
    assert!(st.updates >= 2 && st.iterations_32 > 0 && st.fallbacks == 0, "{st:?}");
}

/// A nonuniform warm start exercises both products, including the mean vector.
#[test]
fn initial_residual_matches_separate_matrix_products() {
    let m = mesh([12, 10, 9], CellShape::Hex, 0.15);
    let n = m.n_cells();
    let x0: Vec<f64> = (0..n).map(|i| 0.25 + (i % 17) as f64 / 7.0).collect();
    let c = Controls { tolerance: 1e10, rel_tol: 0.0, max_iter: 0 };
    for (method, a) in [(solve::pcg as Method, poisson(&m, 0.3)), (solve::bicgstab as Method, convection_diffusion(&m))] {
        let expected = a.residual(&m, &x0).iter().map(|v| v.abs()).sum::<f64>() / a.norm_factor(&m, &x0);
        let mut x = x0.clone();
        let info = method(&a, &m, &mut x, &c);
        assert!(info.converged && info.iterations == 0);
        assert_eq!(info.initial_residual.to_bits(), expected.to_bits());
        assert_eq!(x, x0);
    }

    // Asymmetric couplings outside the face stencil must enter both products.
    let a = convection_diffusion(&m);
    let extra = |x: &[f64], y: &mut [f64]| {
        y[0] -= 0.125 * x[n - 1];
        y[n - 1] += 0.75 * x[0];
    };
    let product = |v: &[f64]| {
        let mut y = vec![0.0; n];
        a.mul(&m, v, &mut y);
        extra(v, &mut y);
        y
    };
    let ax = product(&x0);
    let avg = product(&vec![x0.iter().sum::<f64>() / n as f64; n]);
    let norm = ax.iter().zip(&avg).zip(&a.source).map(|((p, q), b)| (p - q).abs() + (b - q).abs()).sum::<f64>() + 1e-300;
    let expected = a.source.iter().zip(&ax).map(|(b, v)| (b - v).abs()).sum::<f64>() / norm;
    let mut x = x0.clone();
    let info = solve::bicgstab_with(&a, &m, &mut x, &c, Some(&extra));
    assert_eq!(info.initial_residual.to_bits(), expected.to_bits());
    assert_eq!(x, x0);
}

/// Extra couplings (as overset fringe rows have): moving some face couplings out of the matrix
/// into `E` leaves the system, and so the answer, unchanged.
#[test]
fn mixed_bicgstab_with_extra_couplings() {
    let m = mesh([12, 12, 12], CellShape::Hex, 0.0);
    let full = convection_diffusion(&m);
    let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
    let moved: Vec<usize> = (0..m.n_internal()).filter(|f| f % 7 == 0).collect();
    let mut part = full.clone();
    for &f in &moved {
        part.upper[f] = 0.0;
        part.lower[f] = 0.0;
    }
    let extra = |v: &[f64], out: &mut [f64]| {
        for &f in &moved {
            out[own[f]] += full.upper[f] * v[nb[f]];
            out[nb[f]] += full.lower[f] * v[own[f]];
        }
    };
    let c = tight(1e-12);
    let (xd, _, _) = run(Arith::Double, solve::bicgstab, &full, &m, &c);
    let (xm, im, st) = solve::with_arith(Arith::Mixed, || {
        solve::take_mixed_stats();
        let mut x = vec![0.0; m.n_cells()];
        let info = solve::bicgstab_with(&part, &m, &mut x, &c, Some(&extra));
        (x, info, solve::take_mixed_stats())
    });
    println!("extra couplings, mixed: {im:?}\n  {st:?}");
    assert!(im.converged, "{im:?}");
    assert!(st.iterations_32 > 0, "{st:?}");
    let diff = rel_diff(&xm, &xd);
    assert!(diff < 1e-8, "{diff}");
}

/// A tolerance below the round-off floor of the 64-bit residual (a solution of about 10⁶ that
/// varies by about 1, solved from a start near it, as an outer iteration does): refinement
/// stalls at the floor, and the solve finishes in 64 bits as a double-precision solve does.
#[test]
fn tight_tolerances_converge_in_mixed_precision() {
    let m = mesh([16, 16, 16], CellShape::Hex, 0.2);
    let a = poisson(&m, 1e6);
    let (im, st, diff) = compare_from(1e6, "Poisson + 10⁶, PCG, 1e-13", solve::pcg, &a, &m, &tight(1e-13));
    assert!(im.converged && diff < 1e-12, "{diff}");
    assert_eq!(st.fallbacks, 1, "{st:?}");
    assert!(st.iterations_32 > 0 && st.iterations_64 > 0, "{st:?}");
    // the same with BiCGStab
    let (im, st, diff) = compare_from(1e6, "Poisson + 10⁶, BiCGStab, 1e-13", solve::bicgstab, &a, &m, &tight(1e-13));
    assert!(im.converged && diff < 1e-12, "{diff}");
    assert_eq!(st.fallbacks, 1, "{st:?}");
    // 1e-13 without the offset: refinement alone reaches it, or falls back
    let a = poisson(&m, 0.0);
    let (_, _, diff) = compare("Poisson, PCG, 1e-13", solve::pcg, &a, &m, &tight(1e-13));
    assert!(diff < 1e-9, "{diff}");
    let a = convection_diffusion(&m);
    let (_, _, diff) = compare("convection-diffusion, BiCGStab, 1e-13", solve::bicgstab, &a, &m, &tight(1e-13));
    assert!(diff < 1e-9, "{diff}");
}

/// The relative tolerances of SIMPLEC (0.1 for momentum, 0.01 for pressure) take one round.
#[test]
fn relative_tolerances_take_one_round() {
    let m = mesh([16, 16, 16], CellShape::Hex, 0.2);
    for (label, method, a, rel) in [
        ("pressure-like, PCG", solve::pcg as Method, pressure_like(&m), 0.01),
        ("convection-diffusion, BiCGStab", solve::bicgstab as Method, convection_diffusion(&m), 0.1),
    ] {
        let c = Controls { tolerance: 1e-12, rel_tol: rel, max_iter: 1000 };
        let (_, id, _) = run(Arith::Double, method, &a, &m, &c);
        let (_, im, st) = run(Arith::Mixed, method, &a, &m, &c);
        println!("{label}, rel_tol {rel}: double {id:?}\n  mixed {im:?}\n  {st:?}");
        assert!(im.converged && im.final_residual < rel * im.initial_residual, "{im:?}");
        assert_eq!(id.initial_residual, im.initial_residual);
        assert_eq!(st.updates, 1, "{st:?}");
    }
}

/// What a SIMPLEC run ended with.
struct Ended {
    u: [Vec<f64>; 2],
    /// Pressure less its mean (a closed cavity pins its level softly, so the level can differ).
    p: Vec<f64>,
    iterations: usize,
    stats: MixedStats,
}

fn simplec(arith: Arith, mut s: Simple, tol: f64, max_iter: usize) -> Ended {
    solve::with_arith(arith, || {
        solve::take_mixed_stats();
        let (iterations, r) = s.solve(tol, max_iter, |_, _| {});
        assert!(iterations < max_iter, "{arith:?}: did not converge: {r:?}");
        let mean = s.p.cells.iter().sum::<f64>() / s.p.cells.len() as f64;
        Ended {
            u: [s.u[0].cells.clone(), s.u[1].cells.clone()],
            p: s.p.cells.iter().map(|p| p - mean).collect(),
            iterations,
            stats: solve::take_mixed_stats(),
        }
    })
}

/// A laminar channel (plane Poiseuille flow) and the lid-driven cavity at Re = 100, steady
/// SIMPLEC run to convergence: mixed precision ends at the double-precision velocity and pressure.
#[test]
fn simplec_runs_end_where_double_precision_does() {
    let channel = || {
        let mesh = BlockMesh::new_2d(32, 16, [0.0, 0.0], [2.0, 1.0], 0.1)
            .side(0, "inlet", PatchKind::Patch)
            .side(1, "outlet", PatchKind::Patch)
            .side(2, "walls", PatchKind::Wall)
            .side(3, "walls", PatchKind::Wall)
            .build()
            .unwrap();
        let bcs = [
            ("inlet", FlowBc::inlet(|x| [4.0 * x[1] * (1.0 - x[1]), 0.0, 0.0])),
            ("outlet", FlowBc::Outlet(0.0)),
            ("walls", FlowBc::Wall([0.0; 3])),
        ];
        Simple::new(FvMesh::new(mesh), &bcs, Settings { nu: 0.1, ..Default::default() }).unwrap()
    };
    let cavity = || {
        let mesh = BlockMesh::new_2d(32, 32, [0.0, 0.0], [1.0, 1.0], 0.1)
            .side(0, "walls", PatchKind::Wall)
            .side(1, "walls", PatchKind::Wall)
            .side(2, "walls", PatchKind::Wall)
            .side(3, "lid", PatchKind::Wall)
            .build()
            .unwrap();
        let bcs = [("walls", FlowBc::Wall([0.0; 3])), ("lid", FlowBc::Wall([1.0, 0.0, 0.0]))];
        Simple::new(FvMesh::new(mesh), &bcs, Settings { nu: 0.01, alpha_u: 0.7, ..Default::default() }).unwrap()
    };
    for (label, make, tol) in [("channel", &channel as &dyn Fn() -> Simple, 1e-9), ("cavity", &cavity, 1e-8)] {
        let d = simplec(Arith::Double, make(), tol, 5000);
        let m = simplec(Arith::Mixed, make(), tol, 5000);
        let (du, dv, dp) = (rel_diff(&m.u[0], &d.u[0]), rel_diff(&m.u[1], &d.u[1]), rel_diff(&m.p, &d.p));
        println!(
            "{label}: SIMPLEC iterations double {} mixed {}; mixed {:?}\n  max difference u {du:.1e}, v {dv:.1e}, p {dp:.1e}",
            d.iterations, m.iterations, m.stats
        );
        assert!(du < 1e-6 && dv < 1e-6 && dp < 1e-6, "{label}: {du:e} {dv:e} {dp:e}");
        assert!(m.stats.iterations_32 > 10 * m.stats.iterations_64, "{:?}", m.stats);
    }
}

/// The iteration limit counts every inner iteration: a solve cut short stops after as many
/// iterations as the double-precision one, and reports its true residual.
#[test]
fn max_iter_counts_every_inner_iteration() {
    let m = mesh([16, 16, 16], CellShape::Hex, 0.2);
    for (label, method, a) in [
        ("pressure-like, PCG", solve::pcg as Method, pressure_like(&m)),
        ("convection-diffusion, BiCGStab", solve::bicgstab as Method, convection_diffusion(&m)),
    ] {
        for max_iter in [0, 1, 7] {
            let c = Controls { tolerance: 1e-14, rel_tol: 0.0, max_iter };
            let (_, id, _) = run(Arith::Double, method, &a, &m, &c);
            let (x, im, st) = run(Arith::Mixed, method, &a, &m, &c);
            assert_eq!((id.iterations, im.iterations), (max_iter, max_iter), "{label}: {id:?} {im:?}");
            assert!(!im.converged, "{label}: {im:?}");
            assert_eq!(st.iterations_32 + st.iterations_64, max_iter, "{label}: {st:?}");
            let t = true_residual(&a, &m, 0.0, &x);
            assert!(
                (im.final_residual - t).abs() <= 1e-14 * t,
                "{label}: reported {:e}, true {t:e}",
                im.final_residual
            );
        }
    }
}

/// Double against mixed precision on a 201 600-cell block mesh, best of three runs each, then
/// whole SIMPLEC iterations on a 110 592-cell cube, best of two. Run in release:
/// cargo test -p fluidcraft-fv --release --test mixed_precision speed -- --ignored --nocapture
#[test]
#[ignore]
fn speed_on_200k_cells() {
    let m = mesh([60, 60, 56], CellShape::Hex, 0.0);
    println!("{} cells, {} internal faces, {} threads", m.n_cells(), m.n_internal(), rayon::current_num_threads());
    let systems = [
        ("Poisson, PCG", solve::pcg as Method, poisson(&m, 0.0), 0.01),
        ("pressure-like, PCG", solve::pcg as Method, pressure_like(&m), 0.01),
        ("convection-diffusion, BiCGStab", solve::bicgstab as Method, convection_diffusion(&m), 0.1),
    ];
    println!(
        "{:<32} {:<16} {:>16} {:>16} {:>12} {:>9}",
        "system", "controls", "double", "mixed", "per iter", "speed-up"
    );
    for (label, method, a, rel) in &systems {
        for (what, c) in [
            ("tolerance 1e-10".to_string(), tight(1e-10)),
            (format!("rel_tol {rel}"), Controls { tolerance: 1e-12, rel_tol: *rel, max_iter: 5000 }),
        ] {
            let time = |arith| {
                let mut best = (f64::INFINITY, None);
                for _ in 0..3 {
                    let t = std::time::Instant::now();
                    let (x, info, st) = run(arith, *method, a, &m, &c);
                    let s = t.elapsed().as_secs_f64();
                    if s < best.0 {
                        best = (s, Some((x, info, st)));
                    }
                }
                let (x, info, st) = best.1.unwrap();
                (best.0, x, info, st)
            };
            let (td, xd, id, _) = time(Arith::Double);
            let (tm, xm, im, st) = time(Arith::Mixed);
            assert!(id.converged && im.converged, "{label} {what}: {id:?} {im:?}");
            let per = (td / id.iterations as f64) / (tm / im.iterations as f64);
            println!(
                "{label:<32} {what:<16} {:>9.3} s {:>4} {:>9.3} s {:>4} {per:>11.2}x {:>8.2}x   ({} updates, {} in 64 bits; difference {:.1e})",
                td,
                id.iterations,
                tm,
                im.iterations,
                td / tm,
                st.updates,
                st.iterations_64,
                rel_diff(&xm, &xd)
            );
        }
    }
    // Whole SIMPLEC iterations (the assembly as well as the solves): a lid-driven cube.
    let cube = || {
        let mesh = BlockMesh::new([48, 48, 48], [0.0; 3], [1.0; 3])
            .side(0, "walls", PatchKind::Wall)
            .side(1, "walls", PatchKind::Wall)
            .side(2, "walls", PatchKind::Wall)
            .side(3, "lid", PatchKind::Wall)
            .side(4, "walls", PatchKind::Wall)
            .side(5, "walls", PatchKind::Wall)
            .build()
            .unwrap();
        let bcs = [("walls", FlowBc::Wall([0.0; 3])), ("lid", FlowBc::Wall([1.0, 0.0, 0.0]))];
        Simple::new(FvMesh::new(mesh), &bcs, Settings { nu: 0.01, alpha_u: 0.7, ..Default::default() }).unwrap()
    };
    let iterations = 10;
    let time = |arith| {
        solve::with_arith(arith, || {
            let mut s = cube();
            solve::take_mixed_stats();
            let t = std::time::Instant::now();
            for _ in 0..iterations {
                s.iterate();
            }
            (t.elapsed().as_secs_f64(), solve::take_mixed_stats())
        })
    };
    let (mut td, mut tm, mut st) = (f64::INFINITY, f64::INFINITY, MixedStats::default());
    for _ in 0..2 {
        td = td.min(time(Arith::Double).0);
        let (t, s) = time(Arith::Mixed);
        (tm, st) = (tm.min(t), s);
    }
    println!(
        "SIMPLEC, lid-driven cube of 48³ = 110 592 cells, {iterations} iterations: double {td:.2} s, mixed {tm:.2} s, speed-up {:.2}x\n  ({st:?})",
        td / tm
    );
}
