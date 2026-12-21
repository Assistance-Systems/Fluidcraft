// SPDX-License-Identifier: AGPL-3.0-or-later
//! Periodic pairs and non-conformal interfaces in the SIMPLEC solver, on small meshes.
//!
//! * A channel whose ends are joined by a translational periodic pair and whose flow is held at
//!   a bulk velocity by the flow driver: the fully developed (plane Poiseuille) profile and the
//!   pressure gradient 12 ν U / H² (e.g. White, Viscous Fluid Flow, 3rd ed., sec. 3-3); on a
//!   skewed mesh, one length closed by the pair gives the same solution as two lengths.
//! * Circular Couette flow in a 30° sector closed by a rotational periodic pair: the velocity
//!   turns by 30° across the pair, the solution is the full ring's, and the profile is close to
//!   u_θ = A r + B / r (exact).
//! * A Laplace problem across a non-conformal interface: a linear field is reproduced exactly,
//!   and the flux that leaves one side enters the other.
//! * A manufactured solution of diffusion and of convection-diffusion across the same interface
//!   (the method of manufactured solutions: Roache, Verification and Validation in Computational
//!   Science and Engineering, 1998): the error falls at second order as both sides are refined.
#![allow(clippy::needless_range_loop)]

use fluidcraft_fv::field::{Bc, ScalarField};
use fluidcraft_fv::periodic::{DriveTarget, FlowDriver};
use fluidcraft_fv::simple::{FlowBc, Settings, Simple};
use fluidcraft_fv::{grad, ops, solve, FvMesh};
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::interface::{glue, InterfaceSpec};
use fluidcraft_mesh::periodic::{couple, PeriodicKind, PeriodicSpec};
use fluidcraft_mesh::{PatchKind, PolyMesh};

fn pair(a: &str, b: &str, kind: PeriodicKind) -> PeriodicSpec {
    PeriodicSpec { name: "period".into(), side_a: vec![a.into()], side_b: vec![b.into()], kind }
}

/// A 2D channel of height 1 and `periods` lengths 1, `nx` cells per length, periodic along x,
/// with its inside skewed in a way that repeats every length.
fn channel(nx: usize, ny: usize, skew: f64, periods: usize) -> PolyMesh {
    let mut m = BlockMesh::new_2d(nx * periods, ny, [0.0, 0.0], [periods as f64, 1.0], 0.1)
        .side(0, "left", PatchKind::Patch)
        .side(1, "right", PatchKind::Patch)
        .side(2, "walls", PatchKind::Wall)
        .side(3, "walls", PatchKind::Wall)
        .build()
        .unwrap();
    if skew != 0.0 {
        let pts = m
            .points()
            .iter()
            .map(|p| {
                let inner = p[1] > 1e-9 && p[1] < 1.0 - 1e-9;
                let dy = if inner { skew * (2.0 * std::f64::consts::PI * p[0]).sin() / ny as f64 } else { 0.0 };
                [p[0], p[1] + dy, p[2]]
            })
            .collect();
        m.set_points(pts);
    }
    m
}

/// Iterate until the streamwise velocity and continuity are converged. (In fully developed
/// parallel flow the cross-stream velocity is zero and the pressure uniform: their normalised
/// residuals compare round-off with round-off and do not fall.)
fn converge(s: &mut Simple, max_iter: usize) -> usize {
    for it in 1..=max_iter {
        let r = s.iterate();
        if r.u[0] < 1e-10 && r.continuity < 1e-12 {
            return it;
        }
    }
    panic!("not converged in {max_iter} iterations");
}

fn report(s: &Simple, label: &str) -> f64 {
    s.source_report().iter().find(|r| r.1.starts_with(label)).map(|r| r.2).unwrap()
}

/// Run a channel from [`channel`] to convergence at bulk velocity 1, ν = 0.01; returns the
/// solver and the pressure gradient the driver found (kinematic, −dp/dx / ρ).
fn poiseuille(mesh: PolyMesh) -> (Simple, f64) {
    let j = couple(&mesh, &[pair("left", "right", PeriodicKind::Translation { offset: None })]).unwrap();
    let pair_report = j.pairs[0].clone();
    let mut s = Simple::new(FvMesh::new(j.mesh), &[("walls", FlowBc::Wall([0.0; 3]))], Settings { nu: 0.01, alpha_u: 0.7, ..Default::default() }).unwrap();
    let mut d = FlowDriver::new(&pair_report, DriveTarget::BulkVelocity(1.0), 0.0).unwrap();
    d.alpha_u = 0.7;
    s.add_momentum_source(Box::new(d));
    converge(&mut s, 3000);
    let ub = report(&s, "bulk velocity");
    assert!((ub - 1.0).abs() < 1e-9, "bulk velocity {ub}");
    let beta = -report(&s, "pressure gradient");
    (s, beta)
}

#[test]
fn periodic_channel_reproduces_the_poiseuille_profile() {
    // fully developed flow: u = 6 U y (1 − y) and β = 12 ν U / H², to second order in the
    // cell height
    let (s, beta) = poiseuille(channel(4, 16, 0.0, 1));
    let exact = 12.0 * 0.01;
    assert!((beta / exact - 1.0).abs() < 0.01, "β {beta} against {exact}");
    let cc = s.m.mesh.cell_centres();
    let mut worst: f64 = 0.0;
    for c in 0..s.m.n_cells() {
        let y = cc[c][1];
        worst = worst.max((s.u[0].cells[c] - 6.0 * y * (1.0 - y)).abs());
        assert!(s.u[1].cells[c].abs() < 1e-9, "v = {} at {:?}", s.u[1].cells[c], cc[c]);
    }
    assert!(worst < 0.01, "largest error {worst}");
    // the periodic part of the pressure is uniform: nothing changes along the channel
    let p = &s.p.cells;
    let (lo, hi) = p.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), &v| (a.min(v), b.max(v)));
    assert!(hi - lo < 1e-9, "pressure varies by {}", hi - lo);
}

#[test]
fn a_periodic_pair_is_an_ordinary_face_in_disguise() {
    // a skewed channel: one length closed by a pair, and two lengths closed by a pair with an
    // ordinary face between them. Same cells, same discrete solution, length after length.
    let (one, b1) = poiseuille(channel(4, 12, 0.3, 1));
    let (two, b2) = poiseuille(channel(4, 12, 0.3, 2));
    assert!((b1 - b2).abs() < 1e-9 * b1, "{b1} against {b2}");
    let mean = |p: &[f64]| p.iter().sum::<f64>() / p.len() as f64;
    let (m1, m2) = (mean(&one.p.cells), mean(&two.p.cells));
    let mut worst: f64 = 0.0;
    for j in 0..12 {
        for i in 0..4 {
            let c = i + 4 * j;
            for copy in [i + 8 * j, i + 4 + 8 * j] {
                for k in 0..2 {
                    worst = worst.max((one.u[k].cells[c] - two.u[k].cells[copy]).abs());
                }
                worst = worst.max((one.p.cells[c] - m1 - (two.p.cells[copy] - m2)).abs());
            }
        }
    }
    assert!(worst < 1e-8, "one and two lengths differ by {worst}");
}

#[test]
fn a_fixed_pressure_gradient_drives_the_matching_flow() {
    // the gradient the driver found for bulk velocity 1, given as a fixed gradient, drives
    // bulk velocity 1 (the momentum balance is linear in parallel flow)
    let (_, beta) = poiseuille(channel(3, 12, 0.0, 1));
    let j = couple(&channel(3, 12, 0.0, 1), &[pair("left", "right", PeriodicKind::Translation { offset: None })]).unwrap();
    let pair_report = j.pairs[0].clone();
    let mut s = Simple::new(FvMesh::new(j.mesh), &[("walls", FlowBc::Wall([0.0; 3]))], Settings { nu: 0.01, alpha_u: 0.7, ..Default::default() }).unwrap();
    s.add_momentum_source(Box::new(FlowDriver::new(&pair_report, DriveTarget::Gradient(beta), 0.0).unwrap()));
    converge(&mut s, 3000);
    assert!((report(&s, "pressure gradient") + beta).abs() < 1e-12, "the gradient moved");
    let ub = report(&s, "bulk velocity");
    assert!((ub - 1.0).abs() < 1e-6, "bulk velocity {ub}");
}

/// An annular sector of `deg` degrees about z, radii 1 to 2, one cell thick.
fn sector(nr: usize, nt: usize, deg: f64) -> PolyMesh {
    let m = BlockMesh::new([nr, nt, 1], [1.0, 0.0, 0.0], [2.0, 1.0, 0.1])
        .side(0, "inner", PatchKind::Wall)
        .side(1, "outer", PatchKind::Wall)
        .side(2, "theta0", PatchKind::Patch)
        .side(3, "theta1", PatchKind::Patch)
        .side(4, "frontAndBack", PatchKind::Empty)
        .side(5, "frontAndBack", PatchKind::Empty)
        .build()
        .unwrap();
    let a = deg.to_radians();
    let pts = m
        .points()
        .iter()
        .map(|p| {
            let (r, t) = (p[0], p[1] * a + 0.3);
            [r * t.cos(), r * t.sin(), p[2]]
        })
        .collect();
    let mut m = m;
    m.set_points(pts);
    m
}

/// A full ring about z, radii 1 to 2, `nt` cells round (from 0.3 rad, as [`sector`]), one cell
/// thick: the same cells as a ring of sectors, joined by ordinary internal faces.
fn ring(nr: usize, nt: usize) -> PolyMesh {
    use fluidcraft_mesh::block::hex_faces;
    use fluidcraft_mesh::build::{build, PatchSpec};
    let id = |i: usize, j: usize, k: usize| i + (nr + 1) * (j % nt + nt * k);
    let mut points = Vec::new();
    for k in 0..2 {
        for j in 0..nt {
            for i in 0..=nr {
                let (r, t) = (1.0 + i as f64 / nr as f64, 2.0 * std::f64::consts::PI * j as f64 / nt as f64 + 0.3);
                points.push([r * t.cos(), r * t.sin(), 0.1 * k as f64]);
            }
        }
    }
    let mut cells = Vec::new();
    for j in 0..nt {
        for i in 0..nr {
            let c = [id(i, j, 0), id(i + 1, j, 0), id(i + 1, j + 1, 0), id(i, j + 1, 0), id(i, j, 1), id(i + 1, j, 1), id(i + 1, j + 1, 1), id(i, j + 1, 1)];
            cells.push(hex_faces(&c));
        }
    }
    let specs = [PatchSpec::new("inner", PatchKind::Wall), PatchSpec::new("outer", PatchKind::Wall), PatchSpec::new("frontAndBack", PatchKind::Empty)];
    build(points, &cells, &specs, |_, p| {
        let r = |q: &[f64; 3]| (q[0] * q[0] + q[1] * q[1]).sqrt();
        if p.iter().all(|q| (r(q) - 1.0).abs() < 1e-9) {
            0
        } else if p.iter().all(|q| (r(q) - 2.0).abs() < 1e-9) {
            1
        } else {
            2
        }
    })
    .unwrap()
}

/// Circular Couette flow between r = 1 (turning at Ω = 1) and r = 2 (at rest), ν = 0.1,
/// converged.
fn couette(mesh: PolyMesh) -> Simple {
    let omega = 1.0;
    let bcs = [("inner", FlowBc::inlet(move |x| [-omega * x[1], omega * x[0], 0.0])), ("outer", FlowBc::Wall([0.0; 3]))];
    let mut s = Simple::new(FvMesh::new(mesh), &bcs, Settings { nu: 0.1, alpha_u: 0.7, ..Default::default() }).unwrap();
    let (it, r) = s.solve(1e-9, 4000, |_, _| {});
    assert!(it < 4000, "not converged: {r:?}");
    s
}

#[test]
fn circular_couette_flow_across_a_rotational_pair() {
    // a 30° sector closed by a rotational pair, and the full ring of twelve such sectors
    let spec = pair("theta0", "theta1", PeriodicKind::Rotation { axis: [0.0, 0.0, 1.0], origin: [0.0; 3], angle: None });
    let j = couple(&sector(12, 4, 30.0), &[spec]).unwrap();
    assert!((j.pairs[0].transform.angle().to_degrees() - 30.0).abs() < 1e-9);
    let s = couette(j.mesh);
    let full = couette(ring(12, 48));
    // the sector's cells are the ring's first 48: the same discrete solution
    let mut worst: f64 = 0.0;
    for c in 0..s.m.n_cells() {
        for i in 0..2 {
            worst = worst.max((s.u[i].cells[c] - full.u[i].cells[c]).abs());
        }
    }
    assert!(worst < 1e-7, "sector and ring differ by {worst}");
    // and both are close to u_θ = A r + B / r, A = −Ω r1² / (r2² − r1²), B = Ω r1² r2² / (r2² − r1²)
    let (r1, r2) = (1.0f64, 2.0f64);
    let (a, b) = (-r1 * r1 / (r2 * r2 - r1 * r1), r1 * r1 * r2 * r2 / (r2 * r2 - r1 * r1));
    let cc = s.m.mesh.cell_centres();
    let mut err: f64 = 0.0;
    for c in 0..s.m.n_cells() {
        let (x, y) = (cc[c][0], cc[c][1]);
        let r = (x * x + y * y).sqrt();
        let ut = (-y * s.u[0].cells[c] + x * s.u[1].cells[c]) / r;
        let ur = (x * s.u[0].cells[c] + y * s.u[1].cells[c]) / r;
        err = err.max((ut - (a * r + b / r)).abs());
        assert!(ur.abs() < 0.01, "u_r = {ur} at r = {r}");
    }
    // (the error is the mesh's: 12 cells across the gap, 7.5° round)
    assert!(err < 0.01, "largest error in u_θ: {err}");
}

/// Two blocks side by side in x, 1 × 1 × 0.5 each, meshed differently (4r × 3r × 2r and
/// 3r × 5r × 3r cells), touching at x = 1 without shared points.
fn glued_blocks(r: usize) -> PolyMesh {
    use fluidcraft_mesh::block::hex_faces;
    use fluidcraft_mesh::build::{build, PatchSpec};
    let mut points = Vec::new();
    let mut cells: Vec<Vec<Vec<usize>>> = Vec::new();
    for (n, x0) in [([4 * r, 3 * r, 2 * r], 0.0), ([3 * r, 5 * r, 3 * r], 1.0)] {
        let base = points.len();
        let id = |i: usize, j: usize, k: usize| base + i + (n[0] + 1) * (j + (n[1] + 1) * k);
        for k in 0..=n[2] {
            for j in 0..=n[1] {
                for i in 0..=n[0] {
                    points.push([x0 + i as f64 / n[0] as f64, j as f64 / n[1] as f64, 0.5 * k as f64 / n[2] as f64]);
                }
            }
        }
        for k in 0..n[2] {
            for j in 0..n[1] {
                for i in 0..n[0] {
                    let c =
                        [id(i, j, k), id(i + 1, j, k), id(i + 1, j + 1, k), id(i, j + 1, k), id(i, j, k + 1), id(i + 1, j, k + 1), id(i + 1, j + 1, k + 1), id(i, j + 1, k + 1)];
                    cells.push(hex_faces(&c));
                }
            }
        }
    }
    let first = (4 * r + 1) * (3 * r + 1) * (2 * r + 1);
    let specs = [PatchSpec::new("walls", PatchKind::Wall), PatchSpec::new("a_side", PatchKind::Patch), PatchSpec::new("b_side", PatchKind::Patch)];
    build(points, &cells, &specs, |f, p| {
        let on = |v: f64| p.iter().all(|q| (q[0] - v).abs() < 1e-12);
        if on(1.0) && f[0] < first {
            1
        } else if on(1.0) {
            2
        } else {
            0
        }
    })
    .unwrap()
}

fn glue_spec() -> InterfaceSpec {
    InterfaceSpec { name: "glue".into(), side_a: vec!["a_side".into()], side_b: vec!["b_side".into()] }
}

#[test]
fn a_linear_field_crosses_a_non_conformal_interface_exactly() {
    let g = glue(&glued_blocks(1), &[glue_spec()]).unwrap();
    let report = g.interfaces[0].clone();
    let m = FvMesh::new(g.mesh);
    let exact = |x: [f64; 3]| 1.0 + 2.0 * x[0] - 0.5 * x[1] + 0.75 * x[2];
    let mut phi = ScalarField::uniform(&m, "phi", 0.0, Bc::Fixed);
    phi.fix_all(&m, exact);
    let gamma = ops::uniform_gamma(&m, 1.0);
    for _ in 0..6 {
        let gphi = grad::least_squares(&m, &phi);
        let a = ops::laplacian(&m, &gamma, &phi, Some(&gphi));
        solve::pcg(&a, &m, &mut phi.cells, &solve::Controls { tolerance: 1e-14, rel_tol: 0.0, max_iter: 2000 });
    }
    let cc = m.mesh.cell_centres();
    for c in 0..m.n_cells() {
        assert!((phi.cells[c] - exact(cc[c])).abs() < 1e-9, "cell {c}: {} against {}", phi.cells[c], exact(cc[c]));
    }
    // the diffusive flux through the interface: −∇φ·n A = −2 × 0.5 from side A into side B
    let gphi = grad::least_squares(&m, &phi);
    let fl = ops::laplacian_flux(&m, &gamma, &phi, Some(&gphi));
    let across = fluidcraft_mesh::interface::flow_across(&report, &fl);
    assert!((across - 1.0).abs() < 1e-9, "flux across {across}");
    // and every cell balances
    let div = ops::divergence(&m, &fl);
    assert!(div.iter().all(|d| d.abs() < 1e-9), "{:?}", div.iter().fold(0.0f64, |a, b| a.max(b.abs())));
}

#[test]
fn a_manufactured_solution_converges_at_second_order_across_an_interface() {
    // −∇·(Γ ∇φ) + ∇·(u φ) = S with φ = sin(2x + 0.5) cos(1.5y + 0.3) exp(0.7z) and S made to fit,
    // φ fixed on the outside: diffusion alone, and convection-diffusion with linear upwind
    use fluidcraft_fv::ops::Convection;
    let exact = |x: [f64; 3]| (2.0 * x[0] + 0.5).sin() * (1.5 * x[1] + 0.3).cos() * (0.7 * x[2]).exp();
    let slope = |x: [f64; 3]| {
        let (a, b, c) = (2.0 * x[0] + 0.5, 1.5 * x[1] + 0.3, (0.7 * x[2]).exp());
        [2.0 * a.cos() * b.cos() * c, -1.5 * a.sin() * b.sin() * c, 0.7 * a.sin() * b.cos() * c]
    };
    for (gamma, u) in [(1.0, None), (0.05, Some([1.0, 0.6, 0.3]))] {
        let source = move |x: [f64; 3]| {
            let g = slope(x);
            gamma * (4.0 + 2.25 - 0.49) * exact(x) + u.map_or(0.0, |u: [f64; 3]| u[0] * g[0] + u[1] * g[1] + u[2] * g[2])
        };
        let error = |r: usize| {
            let g = glue(&glued_blocks(r), &[glue_spec()]).unwrap();
            assert!(g.interfaces[0].min_cover > 1.0 - 1e-9);
            let m = FvMesh::new(g.mesh);
            let mut phi = ScalarField::uniform(&m, "phi", 0.0, Bc::Fixed);
            phi.fix_all(&m, exact);
            let gam = ops::uniform_gamma(&m, gamma);
            let flux = u.map(|u| ops::flux_of(&m, |_| u));
            let ctl = solve::Controls { tolerance: 1e-13, rel_tol: 0.0, max_iter: 5000 };
            // outer iterations bring the explicit corrections (non-orthogonality, upwinding) up to date
            for _ in 0..60 {
                let gphi = grad::least_squares(&m, &phi);
                let mut a = ops::laplacian(&m, &gam, &phi, Some(&gphi));
                if let Some(flux) = &flux {
                    a.add(&ops::convection(&m, flux, &phi, Convection::LinearUpwind, Some(&gphi)));
                }
                ops::add_source(&m, &mut a, source);
                let old = phi.cells.clone();
                assert!(solve::solve(&a, &m, &mut phi.cells, &ctl).converged);
                if old.iter().zip(&phi.cells).all(|(a, b)| (a - b).abs() < 1e-11) {
                    break;
                }
            }
            let (cc, vol) = (m.mesh.cell_centres(), m.mesh.cell_volumes());
            let e2: f64 = (0..m.n_cells()).map(|c| vol[c] * (phi.cells[c] - exact(cc[c])).powi(2)).sum();
            (e2 / m.mesh.volume()).sqrt()
        };
        let e = [error(1), error(2), error(4)];
        let order = (e[1] / e[2]).log2();
        println!("Γ = {gamma}, u = {u:?}: L2 errors {:.3e}, {:.3e}, {:.3e}: order {:.2} then {order:.2}", e[0], e[1], e[2], (e[0] / e[1]).log2());
        // (the pieces are skewed, their centres off the line between the cells' centres, which
        // costs a little on coarse meshes: 1.70 then 1.83 for diffusion, 1.91 then 2.05 with
        // convection, on the way to 2)
        assert!(order > 1.75, "order {order:.2} ({e:?})");
    }
}

/// Physical control for the handoff experiment. Build both wall stacks before
/// connecting periodic faces. All cap points on this 2D extrusion are on the
/// empty planes, so an optimizer must respect their fixed positions.
#[test]
fn periodic_channel_with_generated_layers() {
    use fluidcraft_mesh::layers::{add_layers, LayerSpec};
    use fluidcraft_mesh::optimise::transition::handoff::{enhance, profile};
    let walls = vec!["walls".to_owned()];
    let spec = LayerSpec::new(walls.clone(), 3, 0.004, 1.2);
    let (mut m, mut layers) = add_layers(&channel(4, 24, 0., 1), &spec).unwrap();
    assert_eq!(
        (layers.layers, layers.prism_cells, layers.unlayered_faces),
        (3, 24, 0)
    );
    let before = profile::examine(&m, &walls, &layers).unwrap();
    let changes = enhance::extend(&mut m, &walls, &mut layers).unwrap();
    assert_eq!(changes.moved, 0);
    assert_eq!(profile::examine(&m, &walls, &layers).unwrap(), before);
    let (s, beta) = poiseuille(m);
    let exact = 12. * 0.01;
    assert!((beta / exact - 1.).abs() < 0.01, "pressure gradient {beta}");
    let (shear, imbalance) = wall_and_mass(&s);
    assert!(imbalance < 1e-9);
    println!("generated channel gradient={beta} shear={shear} imbalance={imbalance}");
}

/// A deliberately depressed outer cap leaves the wall and the first
/// layer intact. Compare both actual meshes at the same bulk velocity.
#[test]
fn periodic_channel_outer_prism_repair() {
    use fluidcraft_mesh::layers::{add_layers, LayerSpec};
    use fluidcraft_mesh::optimise::transition::handoff::{enhance, profile};
    let walls = vec!["walls".to_owned()];
    let mesh = BlockMesh::new([6, 24, 6], [0.; 3], [0.24, 1., 0.24])
        .side(0, "left", PatchKind::Patch)
        .side(1, "right", PatchKind::Patch)
        .side(2, "walls", PatchKind::Wall)
        .side(3, "walls", PatchKind::Wall)
        .side(4, "span", PatchKind::Symmetry)
        .side(5, "span", PatchKind::Symmetry)
        .build()
        .unwrap();
    let (mut mesh, mut layers) =
        add_layers(&mesh, &LayerSpec::new(walls.clone(), 3, 0.0055, 1.2)).unwrap();
    let mut pts = mesh.points().to_vec();
    let mut count = 0;
    for [x, y, z] in &mut pts {
        if (*y - 0.02002).abs() < 1e-8
            && *x > 1e-8
            && *x < 0.24 - 1e-8
            && *z > 1e-8
            && *z < 0.24 - 1e-8
        {
            *y -= 0.0012;
            count += 1;
        }
    }
    assert_eq!(count, 25);
    mesh.set_points(pts);
    let old = mesh.clone();
    let before = profile::examine(&mesh, &walls, &layers).unwrap();
    let stats = enhance::extend(&mut mesh, &walls, &mut layers).unwrap();
    let after = profile::examine(&mesh, &walls, &layers).unwrap();
    let weak = |v: &[profile::Column]| v.iter().filter(|a| a.weak()).count();
    println!(
        "3d channel weak {} to {} stats={stats:?}",
        weak(&before),
        weak(&after)
    );
    assert!(stats.moved > 0 && weak(&after) < weak(&before));
    for (a, b) in before.iter().zip(&after) {
        assert_eq!((a.wall, a.first), (b.wall, b.first));
    }
    for m in [old, mesh] {
        let (s, beta) = poiseuille(m);
        let (shear, imbalance) = wall_and_mass(&s);
        assert!(imbalance < 1e-9);
        println!("3d channel gradient {beta} shear={shear} imbalance={imbalance}");
        assert!((beta / 0.12 - 1.).abs() < 0.01);
    }
}

/// The first layer spacing is measured from the solved mesh. Compare the
/// largest per-cell flux defect to the bulk flow through a channel section.
fn wall_and_mass(s: &Simple) -> (f64, f64) {
    use fluidcraft_mesh::geom::norm;
    let m = &s.m.mesh;
    let wall = m.patch("walls").unwrap();
    let (mut area, mut force) = (0., 0.);
    for f in wall.faces() {
        let c = m.owner()[f];
        let dy = (m.face_centres()[f][1] - m.cell_centres()[c][1]).abs();
        let a = norm(m.face_areas()[f]);
        area += a;
        force += a * 0.01 * s.u[0].cells[c].abs() / dy;
    }
    let shear = force / area;
    assert!((shear / 0.06 - 1.).abs() < 0.05, "wall shear {shear}");
    let mut peak = 0.0_f64;
    for c in 0..m.n_cells() {
        let net: f64 = m
            .cell_faces(c)
            .iter()
            .map(|&f| {
                if m.owner()[f] == c {
                    s.flux[f]
                } else {
                    -s.flux[f]
                }
            })
            .sum();
        assert!(net.is_finite());
        peak = peak.max(net.abs());
    }
    // Both tests use unit height and bulk velocity. Obtain the span
    // from the boundary points (both paired ends have the same span).
    let (lo, hi) = m
        .points()
        .iter()
        .map(|p| p[2])
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), z| {
            (lo.min(z), hi.max(z))
        });
    (shear, peak / (hi - lo))
}
