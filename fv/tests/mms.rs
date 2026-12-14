//! Verification with manufactured solutions: pick an exact solution, derive the source that
//! makes it satisfy the equation, solve on a sequence of meshes and check that the error falls
//! at second order. Done on hexahedral, tetrahedral and polyhedral meshes, straight and
//! distorted, in 3D and in 2D.

use fluidcraft_fv::field::{Bc, ScalarField};
use fluidcraft_fv::ops::{self, Convection};
use fluidcraft_fv::solve::{self, Controls};
use fluidcraft_fv::{grad, FvMesh, V3};
use fluidcraft_mesh::block::{BlockMesh, CellShape};

fn exact3(x: V3) -> f64 {
    (2.0 * x[0] + 0.5).sin() * (1.5 * x[1] + 0.3).cos() * (0.7 * x[2]).exp()
}
fn grad3(x: V3) -> V3 {
    let (a, b, c) = ((2.0 * x[0] + 0.5), (1.5 * x[1] + 0.3), (0.7 * x[2]).exp());
    [
        2.0 * a.cos() * b.cos() * c,
        -1.5 * a.sin() * b.sin() * c,
        0.7 * a.sin() * b.cos() * c,
    ]
}
/// −∇²φ for exact3.
fn neg_lap3(x: V3) -> f64 {
    (4.0 + 2.25 - 0.49) * exact3(x)
}
fn exact2(x: V3) -> f64 {
    (2.0 * x[0] + 0.5).sin() * (1.5 * x[1] + 0.3).cos()
}

fn mesh(n: usize, shape: CellShape, distort: f64) -> FvMesh {
    FvMesh::new(
        BlockMesh::new([n, n, n], [0.0; 3], [1.0; 3])
            .shape(shape)
            .distort(distort)
            .build()
            .unwrap(),
    )
}

fn l2_error(m: &FvMesh, phi: &[f64], exact: impl Fn(V3) -> f64) -> f64 {
    let (cc, vol) = (m.mesh.cell_centres(), m.mesh.cell_volumes());
    let mut s = 0.0;
    for c in 0..m.n_cells() {
        s += vol[c] * (phi[c] - exact(cc[c])).powi(2);
    }
    (s / m.mesh.volume()).sqrt()
}

/// Solve −∇·(Γ∇φ) + ∇·(uφ) = S with Dirichlet boundaries; returns the L2 error.
fn solve_case(m: &FvMesh, gamma: f64, u: Option<V3>, exact: &dyn Fn(V3) -> f64, source: &dyn Fn(V3) -> f64) -> f64 {
    let mut phi = ScalarField::uniform(m, "phi", 0.0, Bc::Fixed);
    phi.fix_all(m, exact);
    let gam = ops::uniform_gamma(m, gamma);
    let flux = u.map(|u| ops::flux_of(m, |_| u));
    let ctl = Controls {
        tolerance: 1e-13,
        rel_tol: 0.0,
        max_iter: 5000,
    };
    // Outer iterations bring the explicit corrections (non-orthogonality, linear upwind) up to date.
    for _ in 0..60 {
        let g = grad::least_squares(m, &phi);
        let mut a = ops::laplacian(m, &gam, &phi, Some(&g));
        if let Some(flux) = &flux {
            a.add(&ops::convection(m, flux, &phi, Convection::LinearUpwind, Some(&g)));
        }
        ops::add_source(m, &mut a, source);
        let old = phi.cells.clone();
        let info = solve::solve(&a, m, &mut phi.cells, &ctl);
        assert!(info.converged, "{info:?}");
        let change = old
            .iter()
            .zip(&phi.cells)
            .map(|(a, b)| (a - b).abs())
            .fold(0.0, f64::max);
        if change < 1e-11 {
            break;
        }
    }
    l2_error(m, &phi.cells, exact)
}

fn order(e_coarse: f64, e_fine: f64) -> f64 {
    (e_coarse / e_fine).log2()
}

fn check_order(label: &str, shape: CellShape, distort: f64, n: usize, convective: bool) {
    let (gamma, u) = if convective {
        (0.05, Some([1.0, 0.6, 0.3]))
    } else {
        (1.0, None)
    };
    let source = move |x: V3| {
        let mut s = gamma * neg_lap3(x);
        if let Some(u) = u {
            let g = grad3(x);
            s += u[0] * g[0] + u[1] * g[1] + u[2] * g[2];
        }
        s
    };
    // Three meshes; the order between the two finest must be about 2.
    let e: Vec<f64> = [n, 2 * n, 4 * n]
        .iter()
        .map(|&k| solve_case(&mesh(k, shape, distort), gamma, u, &exact3, &source))
        .collect();
    let p = order(e[1], e[2]);
    println!(
        "{label:<36} n={n:>2}: {:.3e}  n={:>2}: {:.3e} (order {:.2})  n={:>2}: {:.3e} (order {p:.2})",
        e[0],
        2 * n,
        e[1],
        order(e[0], e[1]),
        4 * n,
        e[2]
    );
    assert!(p > 1.85, "{label}: order {p:.2} ({e:?})");
}

#[test]
fn diffusion_is_second_order_on_all_cell_shapes() {
    check_order("diffusion hex", CellShape::Hex, 0.0, 6, false);
    check_order("diffusion hex distorted", CellShape::Hex, 0.3, 6, false);
    check_order("diffusion tet", CellShape::Tet, 0.0, 5, false);
    check_order("diffusion tet distorted", CellShape::Tet, 0.3, 5, false);
    check_order("diffusion prism distorted", CellShape::Prism, 0.3, 6, false);
    check_order("diffusion poly", CellShape::Poly, 0.0, 6, false);
    check_order("diffusion poly distorted", CellShape::Poly, 0.3, 6, false);
}

#[test]
fn convection_diffusion_is_second_order_on_all_cell_shapes() {
    check_order("convection-diffusion hex", CellShape::Hex, 0.0, 6, true);
    check_order("convection-diffusion hex distorted", CellShape::Hex, 0.3, 6, true);
    check_order("convection-diffusion tet", CellShape::Tet, 0.0, 5, true);
    check_order("convection-diffusion prism", CellShape::Prism, 0.0, 6, true);
    check_order("convection-diffusion poly distorted", CellShape::Poly, 0.3, 6, true);
}

#[test]
fn two_d_with_empty_patches() {
    let run = |n: usize| {
        let m = FvMesh::new(
            BlockMesh::new_2d(n, n, [0.0, 0.0], [1.0, 1.0], 0.1)
                .distort(0.3)
                .build()
                .unwrap(),
        );
        solve_case(&m, 1.0, None, &exact2, &|x| 6.25 * exact2(x))
    };
    let (e1, e2) = (run(16), run(32));
    let p = order(e1, e2);
    println!("2D distorted quads n=16: {e1:.3e}  n=32: {e2:.3e}  order {p:.2}");
    assert!(p > 1.8);
}

#[test]
fn least_squares_gradient_is_exact_for_linear_fields() {
    let lin = |x: V3| 1.0 + 2.0 * x[0] - 3.0 * x[1] + 0.5 * x[2];
    for shape in [CellShape::Hex, CellShape::Tet, CellShape::Poly] {
        let m = mesh(5, shape, 0.3);
        let mut phi = ScalarField::uniform(&m, "phi", 0.0, Bc::Fixed);
        phi.fix_all(&m, lin);
        for (c, x) in m.mesh.cell_centres().iter().enumerate() {
            phi.cells[c] = lin(*x);
        }
        for g in grad::least_squares(&m, &phi) {
            let err = (g[0] - 2.0).abs() + (g[1] + 3.0).abs() + (g[2] - 0.5).abs();
            assert!(err < 1e-10, "{shape:?}: {g:?}");
        }
    }
}

#[test]
fn zero_gradient_boundary_extrapolates_to_second_order() {
    // Field with zero normal gradient on x = 1: φ = cos(π x) · (1 + y). Fixed elsewhere.
    let ex = |x: V3| (std::f64::consts::PI * x[0]).cos() * (1.0 + x[1]);
    let src = |x: V3| std::f64::consts::PI.powi(2) * ex(x);
    let run = |n: usize| {
        let m = FvMesh::new(
            BlockMesh::new([n, n, 2], [0.0; 3], [1.0, 1.0, 0.2])
                .distort(0.2)
                .build()
                .unwrap(),
        );
        let mut phi = ScalarField::uniform(&m, "phi", 0.0, Bc::Fixed);
        phi.fix_all(&m, ex);
        phi.set_bc(&m, "xmax", Bc::ZeroGradient);
        let gam = ops::uniform_gamma(&m, 1.0);
        for _ in 0..80 {
            let g = grad::least_squares(&m, &phi);
            phi.update_boundary(&m, Some(&g));
            let mut a = ops::laplacian(&m, &gam, &phi, Some(&g));
            ops::add_source(&m, &mut a, src);
            solve::pcg(&a, &m, &mut phi.cells, &Controls::default());
        }
        l2_error(&m, &phi.cells, ex)
    };
    let (e0, e1, e2) = (run(10), run(20), run(40));
    let p = order(e1, e2);
    println!(
        "zero-gradient boundary: {e0:.3e} -> {e1:.3e} -> {e2:.3e}, order {:.2} then {p:.2}",
        order(e0, e1)
    );
    assert!(p > 1.8);
}

#[test]
fn pcg_and_bicgstab_agree() {
    let m = mesh(10, CellShape::Poly, 0.2);
    let mut phi = ScalarField::uniform(&m, "phi", 0.0, Bc::Fixed);
    phi.fix_all(&m, exact3);
    let mut a = ops::laplacian(&m, &ops::uniform_gamma(&m, 1.0), &phi, None);
    ops::add_source(&m, &mut a, neg_lap3);
    assert!(a.is_symmetric());
    let ctl = Controls {
        tolerance: 1e-14,
        ..Default::default()
    };
    let mut x1 = vec![0.0; m.n_cells()];
    let mut x2 = vec![0.0; m.n_cells()];
    let i1 = solve::pcg(&a, &m, &mut x1, &ctl);
    let i2 = solve::bicgstab(&a, &m, &mut x2, &ctl);
    println!("PCG {i1:?}\nBiCGStab {i2:?}");
    assert!(i1.converged && i2.converged);
    let diff = x1.iter().zip(&x2).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
    assert!(diff < 1e-10, "{diff}");
    let mut x3 = vec![0.0; m.n_cells()];
    solve::gauss_seidel(&a, &m, &mut x3, 4000);
    let diff = x1.iter().zip(&x3).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
    assert!(diff < 1e-8, "Gauss-Seidel {diff}");
}

/// Heat equation ∂φ/∂t = ∇²φ on the unit square (φ = 0 on the walls, a sine mode at t = 0),
/// stepped to t = 0.05 with Δt, 2Δt, 4Δt and compared with a run at Δt/8 on the same mesh, so
/// only the time error is measured: first order for Euler, second for BDF2.
#[test]
fn time_schemes_have_their_order() {
    use fluidcraft_fv::ops::TimeScheme;
    let m = FvMesh::new(BlockMesh::new_2d(16, 16, [0.0, 0.0], [1.0, 1.0], 0.1).build().unwrap());
    let pi = std::f64::consts::PI;
    let run = |dt: f64, scheme: TimeScheme| {
        let mut phi = ScalarField::uniform(&m, "phi", 0.0, Bc::Fixed);
        for (c, x) in m.mesh.cell_centres().iter().enumerate() {
            phi.cells[c] = (pi * x[0]).sin() * (pi * x[1]).sin();
        }
        let gam = ops::uniform_gamma(&m, 1.0);
        let steps = (0.05 / dt).round() as usize;
        for _ in 0..steps {
            phi.store_old();
            let mut a = ops::laplacian(&m, &gam, &phi, None);
            a.add(&ops::ddt(&m, &phi, dt, scheme, 1.0));
            solve::pcg(
                &a,
                &m,
                &mut phi.cells,
                &Controls {
                    tolerance: 1e-14,
                    rel_tol: 0.0,
                    max_iter: 2000,
                },
            );
        }
        phi.cells
    };
    for (scheme, want) in [(TimeScheme::Euler, 1.0), (TimeScheme::Bdf2, 2.0)] {
        let dt = 0.0025;
        let reference = run(dt / 8.0, scheme);
        let e: Vec<f64> = [dt, 2.0 * dt, 4.0 * dt]
            .iter()
            .map(|&d| {
                run(d, scheme)
                    .iter()
                    .zip(&reference)
                    .map(|(a, b)| (a - b).abs())
                    .fold(0.0, f64::max)
            })
            .collect();
        let p = order(e[1], e[0]);
        println!(
            "{scheme:?}: max error {:.3e} {:.3e} {:.3e}, order {:.2} {p:.2}",
            e[2],
            e[1],
            e[0],
            order(e[2], e[1])
        );
        assert!((p - want).abs() < 0.2, "{scheme:?} order {p}");
    }
}
