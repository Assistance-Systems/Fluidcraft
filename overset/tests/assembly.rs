// SPDX-License-Identifier: AGPL-3.0-or-later
//! Overset assembly: classification, donors, interpolation and the overlap check, plus a
//! manufactured-solution test of the lagged coupling.

use fluidcraft_fv::field::{Bc, ScalarField};
use fluidcraft_fv::solve::{self, Controls};
use fluidcraft_fv::{grad, ops, CellConstraint, FvMesh, V3};
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_overset::{shapes, Assembly, CellKind, Component, Composite, Rigid, Settings};

const T: f64 = 0.1;

/// A square background `[-2, 2]²` with `n × n` cells and an O-grid around a cylinder at the
/// origin.
fn cylinder_case(n: usize, n_theta: usize, n_r: usize, r_out: f64) -> Composite {
    let bg = BlockMesh::new_2d(n, n, [-2.0, -2.0], [2.0, 2.0], T).build().unwrap();
    let ring = shapes::ring_2d(0.25, r_out, n_theta, n_r, 2.0, T).unwrap();
    Composite::new(vec![Component::background("Background", bg), Component::body("Cylinder", ring, &["overset"], &["wall"])]).unwrap()
}

/// A background square and a rotated, shifted square patch (no wall) on top of it.
fn patch_case(n: usize, angle: f64) -> Composite {
    let bg = BlockMesh::new_2d(n, n, [0.0, 0.0], [1.0, 1.0], T).build().unwrap();
    let m = n / 2;
    let patch = BlockMesh::new_2d(m, m, [-0.22, -0.22], [0.22, 0.22], T)
        .side(0, "overset", fluidcraft_mesh::PatchKind::Patch)
        .side(1, "overset", fluidcraft_mesh::PatchKind::Patch)
        .side(2, "overset", fluidcraft_mesh::PatchKind::Patch)
        .side(3, "overset", fluidcraft_mesh::PatchKind::Patch)
        .build()
        .unwrap();
    let place = Rigid::rotation([0.0, 0.0, 1.0], angle, [0.0; 3]).then(&Rigid::translation([0.52, 0.47, 0.0]));
    Composite::new(vec![Component::background("Background", bg), Component::body("Patch", patch, &["overset"], &[]).placed(place)]).unwrap()
}

#[test]
fn cylinder_classification_is_clean() {
    let c = cylinder_case(64, 96, 16, 0.9);
    let a = Assembly::new(&c, Settings::default());
    for f in &a.issues {
        println!("{f}");
    }
    println!("{:#?}", a.describe());
    assert_eq!(a.n_errors(), 0);
    assert!(a.issues.is_empty(), "{:?}", a.issues);
    // Every fringe cell has donors from the other mesh, weights sum to one, donors are solved.
    for s in &a.stencils {
        let w: f64 = s.donors.iter().map(|d| d.1).sum();
        assert!((w - 1.0).abs() < 1e-12);
        assert!(!s.chained);
        assert!(s.donors.iter().all(|d| a.kinds[d.0] == CellKind::Active));
        assert_ne!(c.component_of(s.receptor), s.component);
    }
    // Background cells inside the cylinder are holes; far away they are solved; the ring is
    // solved next to the wall.
    let cc = c.mesh.cell_centres();
    for cell in c.parts[0].cells.clone() {
        let r = (cc[cell][0].powi(2) + cc[cell][1].powi(2)).sqrt();
        if r < 0.25 {
            assert_eq!(a.kinds[cell], CellKind::Hole, "r = {r}");
        }
        if r > 1.0 {
            assert_eq!(a.kinds[cell], CellKind::Active, "r = {r}");
        }
    }
    for cell in c.parts[1].cells.clone().take(96 * 4) {
        assert_eq!(a.kinds[cell], CellKind::Active);
    }
    assert!(a.overlap.is_auto());
    assert_eq!(a.counts[1][CellKind::Fringe as usize], 2 * 96);
}

#[test]
fn interpolation_is_exact_for_quadratic_fields() {
    for c in [cylinder_case(48, 72, 12, 0.9), patch_case(40, 0.4)] {
        let a = Assembly::new(&c, Settings::default());
        assert_eq!(a.n_errors(), 0, "{:?}", a.issues);
        let f = |x: V3| 1.5 + 2.0 * x[0] - 0.7 * x[1] + 0.8 * x[0] * x[0] - 0.3 * x[0] * x[1] + 0.5 * x[1] * x[1];
        let mut phi: Vec<f64> = c.mesh.cell_centres().iter().map(|x| f(*x)).collect();
        for s in &a.stencils {
            phi[s.receptor] = 0.0;
        }
        a.update(&mut phi);
        for s in &a.stencils {
            let want = f(c.mesh.cell_centres()[s.receptor]);
            assert!((phi[s.receptor] - want).abs() < 1e-10, "{} vs {want}", phi[s.receptor]);
        }
    }
}

#[test]
fn body_outside_the_background_gives_orphans_with_a_place_and_a_fix() {
    let mut c = cylinder_case(32, 48, 8, 0.9);
    c.place(1, Rigid::translation([1.6, 0.0, 0.0]));
    let a = Assembly::new(&c, Settings::default());
    let e: Vec<_> = a.issues.iter().filter(|i| i.rule == "overset.orphans").collect();
    assert_eq!(e.len(), 1, "{:?}", a.issues);
    println!("{}", e[0]);
    assert!(e[0].location.unwrap()[0] > 2.0);
    assert!(e[0].message.contains("Cylinder"));
    let issue = e[0].to_issue();
    assert!(issue.is_error() && issue.hint.as_deref().unwrap().contains("background"));
    assert!(issue.location.unwrap()[0] > 2.0);
}

#[test]
fn too_thin_body_mesh_is_reported() {
    // A ring only 3 cells thick, with background cells larger than the ring: no overlap fits.
    let c = cylinder_case(12, 32, 3, 0.45);
    let a = Assembly::new(&c, Settings::default());
    for f in &a.issues {
        println!("{f}");
    }
    assert!(a.issues.iter().any(|i| i.rule == "overset.orphans" || i.rule == "overset.overlap"), "{:?}", a.issues);
}

#[test]
fn a_fixed_overlap_is_kept_and_marked_as_set_by_the_user() {
    let c = cylinder_case(64, 96, 16, 0.9);
    let a = Assembly::new(&c, Settings { overlap: Some(8), ..Default::default() });
    assert!(!a.overlap.is_auto() && a.overlap.value == 8);
}

#[test]
fn moving_the_body_moves_the_hole() {
    let mut c = cylinder_case(64, 96, 16, 0.9);
    let mut a = Assembly::new(&c, Settings::default());
    let holes0 = a.counts[0][CellKind::Hole as usize];
    c.place(1, Rigid::translation([0.3, -0.2, 0.0]));
    a.assemble(&c);
    assert_eq!(a.n_errors(), 0);
    let cc = c.mesh.cell_centres();
    for cell in c.parts[0].cells.clone() {
        let r = ((cc[cell][0] - 0.3).powi(2) + (cc[cell][1] + 0.2).powi(2)).sqrt();
        if r < 0.25 {
            assert_eq!(a.kinds[cell], CellKind::Hole);
        }
    }
    let holes1 = a.counts[0][CellKind::Hole as usize];
    assert!((holes1 as f64 - holes0 as f64).abs() < 0.1 * holes0 as f64);
}

/// Solve −∇²φ = S on the overset pair with Dirichlet data on the outer boundary and lagged
/// interpolation at the fringes; returns the L2 error over solved cells.
fn poisson(c: &Composite, a: &Assembly) -> f64 {
    let exact = |x: V3| (2.0 * x[0] + 0.5).sin() * (1.5 * x[1] + 0.3).cos();
    let src = |x: V3| 6.25 * (2.0 * x[0] + 0.5).sin() * (1.5 * x[1] + 0.3).cos();
    let m = FvMesh::new(c.mesh.clone());
    let mut phi = ScalarField::uniform(&m, "phi", 0.0, Bc::ZeroGradient);
    for p in ["xmin", "xmax", "ymin", "ymax"] {
        phi.set_patch(&m, p, exact);
    }
    let gam = ops::uniform_gamma(&m, 1.0);
    let ctl = Controls { tolerance: 1e-14, rel_tol: 0.0, max_iter: 5000 };
    let mut it = 0;
    loop {
        it += 1;
        let g = grad::least_squares(&m, &phi);
        phi.update_boundary(&m, Some(&g));
        let mut mat = ops::laplacian(&m, &gam, &phi, Some(&g));
        ops::add_source(&m, &mut mat, src);
        mat.freeze(&m, a.frozen(), &phi.cells);
        let old = phi.cells.clone();
        solve::pcg(&mat, &m, &mut phi.cells, &ctl);
        a.update(&mut phi.cells);
        let change = old.iter().zip(&phi.cells).map(|(x, y)| (x - y).abs()).fold(0.0, f64::max);
        if change < 1e-12 || it > 2000 {
            break;
        }
    }
    assert!(it < 2000, "lagged overset iteration did not converge");
    let (cc, vol) = (m.mesh.cell_centres(), m.mesh.cell_volumes());
    let (mut e, mut v) = (0.0, 0.0);
    for cell in 0..m.n_cells() {
        if a.kinds[cell] == CellKind::Active {
            e += vol[cell] * (phi.cells[cell] - exact(cc[cell])).powi(2);
            v += vol[cell];
        }
    }
    println!("{} cells, {it} outer iterations, error {:.3e}", m.n_cells(), (e / v).sqrt());
    (e / v).sqrt()
}

#[test]
fn poisson_on_overset_meshes_converges_at_second_order() {
    let mut errs = Vec::new();
    for n in [40, 80, 160] {
        let c = patch_case(n, 0.4);
        let a = Assembly::new(&c, Settings::default());
        assert_eq!(a.n_errors(), 0, "{:?}", a.issues);
        errs.push(poisson(&c, &a));
    }
    let o1 = (errs[0] / errs[1]).log2();
    let o2 = (errs[1] / errs[2]).log2();
    println!("orders {o1:.2} {o2:.2}");
    assert!(o2 > 1.8, "order {o2}");
}

#[test]
fn interpolation_error_falls_at_third_order() {
    let mut errs = Vec::new();
    for n in [20, 40, 80] {
        let c = patch_case(n, 0.4);
        let a = Assembly::new(&c, Settings::default());
        let f = |x: V3| (2.0 * x[0] + 0.5).sin() * (1.5 * x[1] + 0.3).cos();
        let mut phi: Vec<f64> = c.mesh.cell_centres().iter().map(|x| f(*x)).collect();
        a.update(&mut phi);
        let e = a.stencils.iter().map(|s| (phi[s.receptor] - f(c.mesh.cell_centres()[s.receptor])).abs()).fold(0.0, f64::max);
        errs.push(e);
    }
    let order = (errs[1] / errs[2]).log2();
    println!("max interpolation errors {errs:?}, order {order:.2}");
    assert!(order > 2.6, "{order}");
}

/// The volume each point is counted with (coverage) stays the true fluid volume while a body
/// mesh slides through the background by fractions of a cell: the water volume of a VOF run
/// cannot jump when the overlap moves. Sample points (the earlier method) swung by ±6e-4 of the
/// volume; clipping the cells against each other is exact to round-off.
#[test]
fn covered_volume_stays_put_as_the_body_slides() {
    let h = 1.0 / 40.0;
    let n_theta = 48;
    let r_in = 0.05;
    // the wall is the inscribed polygon
    let solid = 0.5 * n_theta as f64 * r_in * r_in * (2.0 * std::f64::consts::PI / n_theta as f64).sin();
    let exact = (1.0 - solid) * h;
    let mut worst: f64 = 0.0;
    for i in 0..10 {
        let bg = BlockMesh::new_2d(40, 40, [0.0, 0.0], [1.0, 1.0], h).build().unwrap();
        let ring = shapes::ring_2d(r_in, 0.2, n_theta, 10, 4.0, h).unwrap();
        let place = Rigid::translation([0.35 + 0.003 * i as f64, 0.3, 0.0]);
        let c = Composite::new(vec![Component::background("Tank", bg), Component::body("Cylinder", ring, &["overset"], &["wall"]).placed(place)]).unwrap();
        let a = Assembly::new(&c, Settings::default());
        let vol = c.mesh.cell_volumes();
        let v = a.integrate(&vec![1.0; vol.len()], vol);
        worst = worst.max(((v - exact) / exact).abs());
    }
    println!("covered volume within {worst:.1e} of the fluid volume");
    assert!(worst < 1e-10, "{worst}");
}
