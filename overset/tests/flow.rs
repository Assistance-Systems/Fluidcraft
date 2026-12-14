// SPDX-License-Identifier: AGPL-3.0-or-later
//! Laminar flow with SIMPLEC on overset meshes (lagged interpolation).

use fluidcraft_fv::simple::{FlowBc, Settings as FlowSettings, Simple};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::PatchKind;
use fluidcraft_overset::{Assembly, CellKind, Component, Composite, Rigid, Settings};
use std::sync::Arc;

const T: f64 = 0.1;

/// Plane Poiseuille flow through a channel with a rotated overset patch in the middle. The
/// patch must not disturb the parabola: same error level as without it.
fn poiseuille(n: usize, with_patch: bool) -> f64 {
    let (l, h, um, nu) = (2.0, 1.0, 1.0, 0.1);
    let bg = BlockMesh::new_2d(2 * n, n, [0.0, 0.0], [l, h], T)
        .side(0, "inlet", PatchKind::Patch)
        .side(1, "outlet", PatchKind::Patch)
        .side(2, "walls", PatchKind::Wall)
        .side(3, "walls", PatchKind::Wall)
        .build()
        .unwrap();
    let mut comps = vec![Component::background("Background", bg)];
    if with_patch {
        let m = n / 2;
        let mut patch = BlockMesh::new_2d(m, m, [-0.2, -0.2], [0.2, 0.2], T);
        for s in 0..4 {
            patch = patch.side(s, "overset", PatchKind::Patch);
        }
        let place = Rigid::rotation([0.0, 0.0, 1.0], 0.5, [0.0; 3]).then(&Rigid::translation([1.0, 0.5, 0.0]));
        comps.push(Component::body("Patch", patch.build().unwrap(), &["overset"], &[]).placed(place));
    }
    let c = Composite::new(comps).unwrap();
    let a = Arc::new(Assembly::new(&c, Settings::default()));
    assert_eq!(a.n_errors(), 0, "{:?}", a.issues);
    let exact = move |y: f64| 4.0 * um * y * (h - y) / (h * h);
    let bcs = [("inlet", FlowBc::inlet(move |x| [exact(x[1]), 0.0, 0.0])), ("outlet", FlowBc::Outlet(0.0)), ("walls", FlowBc::Wall([0.0; 3])), ("overset", FlowBc::Overset)];
    let mut s = Simple::new(FvMesh::new(c.mesh.clone()), &bcs, FlowSettings { nu, ..Default::default() }).unwrap();
    s.set_constraint(a.clone());
    let (it, r) = s.solve(1e-8, 3000, |_, _| {});
    println!("n = {n}, patch = {with_patch}: {it} iterations, {r:?}");
    assert!(it < 3000, "did not converge: {r:?}");
    let cc = s.m.mesh.cell_centres();
    let vol = s.m.mesh.cell_volumes();
    let (mut err, mut v) = (0.0, 0.0);
    for c in 0..s.m.n_cells() {
        if a.kinds[c] == CellKind::Active {
            err += vol[c] * (s.u[0].cells[c] - exact(cc[c][1])).powi(2);
            v += vol[c];
        }
    }
    let err = (err / v).sqrt() / um;
    // Mass across the hand-over, relative to the channel throughflow (2/3 U H T).
    let q = a.interface_flux(&s.m.mesh, &s.flux);
    let through = 2.0 / 3.0 * um * h * T;
    println!("  hand-over mass imbalance per mesh: {:?} (relative)", q.iter().map(|x| x / through).collect::<Vec<_>>());
    if with_patch {
        assert!(q.iter().all(|x| x.abs() < 1e-3 * through), "{q:?}");
    }
    let worst = (0..s.m.n_cells())
        .filter(|&c| a.kinds[c] == CellKind::Active)
        .max_by(|&p, &q| (s.u[0].cells[p] - exact(cc[p][1])).abs().total_cmp(&(s.u[0].cells[q] - exact(cc[q][1])).abs()))
        .unwrap();
    println!("  worst cell {worst} (component {}) at {:?}: u {:.4} vs {:.4}", c.component_of(worst), cc[worst], s.u[0].cells[worst], exact(cc[worst][1]));
    println!("  L2 error of u: {err:.3e}");
    err
}

#[test]
fn poiseuille_through_an_overset_patch() {
    for n in [16, 32] {
        let plain = poiseuille(n, false);
        let over = poiseuille(n, true);
        assert!(over < 1.3 * plain, "n = {n}: overset {over:.3e} vs single mesh {plain:.3e}");
    }
}
