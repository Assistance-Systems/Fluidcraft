// SPDX-License-Identifier: AGPL-3.0-or-later
//! Motion preview, volume integrals without double counting, and a 3D assembly.

use fluidcraft_case::RigidBodyState;
use fluidcraft_fv::field::{Bc, ScalarField};
use fluidcraft_fv::solve::{self, Controls};
use fluidcraft_fv::{grad, ops, CellConstraint, FvMesh, V3};
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::PatchKind;
use fluidcraft_overset::preview::{check_motion, orphans};
use fluidcraft_overset::{shapes, Assembly, CellKind, Component, Composite, Overset, Rigid, Settings};

fn cylinder() -> Overset {
    let bg = BlockMesh::new_2d(64, 64, [-2.0, -2.0], [2.0, 2.0], 0.1).build().unwrap();
    let ring = shapes::ring_2d(0.25, 0.9, 96, 16, 2.0, 0.1).unwrap();
    let c = Composite::new(vec![Component::background("Background", bg), Component::body("Cylinder", ring, &["overset"], &["wall"])]).unwrap();
    Overset::new(c, Settings::default(), vec![None, Some(0)])
}

#[test]
fn motion_preview_finds_when_the_body_leaves_the_background() {
    let mut o = cylinder();
    let kinds0 = o.assembly.kinds.clone();
    // Move right at 1 m/s for 1.6 s: the ring (radius 0.9) leaves the background (x ≤ 2) after
    // about 1.1 s (first fringe centres outside at 1.2 s).
    let path: Vec<(f64, Vec<RigidBodyState>)> = (0..=16).map(|i| (i as f64 * 0.1, vec![RigidBodyState { pos: [i as f64 * 0.1, 0.0, 0.0], ..Default::default() }])).collect();
    let r = check_motion(&mut o, &path);
    assert!(!r.ok());
    let first_bad = r.samples.iter().find(|s| orphans(s) > 0).unwrap().t;
    println!("first orphans at t = {first_bad}");
    for f in &r.findings {
        println!("{f}");
    }
    assert!((1.0..=1.3).contains(&first_bad), "{first_bad}");
    assert!(r.samples.iter().take(10).all(|s| s.errors == 0));
    let f = r.findings.iter().find(|f| f.rule == "overset.orphans").unwrap();
    assert!(f.message.starts_with("At t = 1.2"), "{}", f.message);
    // The case is back where it started.
    assert_eq!(o.assembly.kinds, kinds0);
}

#[test]
fn volume_integrals_count_the_overlap_once() {
    let o = cylinder();
    let vol = o.composite.mesh.cell_volumes();
    let one = vec![1.0; vol.len()];
    let v = o.assembly.integrate(&one, vol);
    let exact = (16.0 - std::f64::consts::PI * 0.25 * 0.25) * 0.1;
    println!("covered volume {v:.5} vs {exact:.5}");
    // exact up to the polygonal wall (the exact value is for a round one)
    assert!((v - exact).abs() < 1e-4 * exact, "{v} vs {exact}");
}

/// 3D: a rotated cube patch inside a unit-cube background; Poisson with a manufactured
/// solution converges at second order on the solved cells.
fn poisson_3d(n: usize) -> f64 {
    let bg = BlockMesh::new([n, n, n], [0.0; 3], [1.0; 3]).build().unwrap();
    let m = n / 2;
    let mut patch = BlockMesh::new([m, m, m], [-0.22; 3], [0.22; 3]);
    for s in 0..6 {
        patch = patch.side(s, "overset", PatchKind::Patch);
    }
    let place = Rigid::rotation([1.0, 1.0, 0.3], 0.5, [0.0; 3]).then(&Rigid::translation([0.5, 0.48, 0.52]));
    let c = Composite::new(vec![Component::background("Background", bg), Component::body("Patch", patch.build().unwrap(), &["overset"], &[]).placed(place)]).unwrap();
    let a = Assembly::new(&c, Settings::default());
    assert_eq!(a.n_errors(), 0, "{:?}", a.issues);
    let exact = |x: V3| (2.0 * x[0] + 0.5).sin() * (1.5 * x[1] + 0.3).cos() * (0.7 * x[2]).exp();
    let src = |x: V3| (4.0 + 2.25 - 0.49) * exact(x);
    let fm = FvMesh::new(c.mesh.clone());
    let mut phi = ScalarField::uniform(&fm, "phi", 0.0, Bc::ZeroGradient);
    for p in ["xmin", "xmax", "ymin", "ymax", "zmin", "zmax"] {
        phi.set_patch(&fm, p, exact);
    }
    let gam = ops::uniform_gamma(&fm, 1.0);
    let ctl = Controls { tolerance: 1e-14, rel_tol: 0.0, max_iter: 5000 };
    for it in 0..3000 {
        let g = grad::least_squares(&fm, &phi);
        phi.update_boundary(&fm, Some(&g));
        let mut mat = ops::laplacian(&fm, &gam, &phi, Some(&g));
        ops::add_source(&fm, &mut mat, src);
        mat.freeze(&fm, a.frozen(), &phi.cells);
        let old = phi.cells.clone();
        solve::pcg(&mat, &fm, &mut phi.cells, &ctl);
        a.update(&mut phi.cells);
        let change = old.iter().zip(&phi.cells).map(|(x, y)| (x - y).abs()).fold(0.0, f64::max);
        if change < 1e-12 {
            break;
        }
        assert!(it < 2999);
    }
    let (cc, vol) = (fm.mesh.cell_centres(), fm.mesh.cell_volumes());
    let (mut e, mut v) = (0.0, 0.0);
    for cell in 0..fm.n_cells() {
        if a.kinds[cell] == CellKind::Active {
            e += vol[cell] * (phi.cells[cell] - exact(cc[cell])).powi(2);
            v += vol[cell];
        }
    }
    println!("3D n = {n}: {} cells, {:?}, error {:.3e}", fm.n_cells(), a.counts, (e / v).sqrt());
    (e / v).sqrt()
}

#[test]
fn poisson_3d_on_overset_meshes_converges_at_second_order() {
    let e1 = poisson_3d(16);
    let e2 = poisson_3d(32);
    let order = (e1 / e2).log2();
    println!("3D order {order:.2}");
    assert!(order > 1.7, "{order}");
}
