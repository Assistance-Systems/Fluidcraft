//! The solver on octree meshes: hanging nodes and castellated bodies.

use fluidcraft_fv::simple::{FlowBc, Settings, Simple};
use fluidcraft_fv::{FvMesh, V3};
use fluidcraft_mesh::octree::{generate, OctreeSpec, RefinementBox, Surface};
use std::f64::consts::PI;

fn poiseuille(refine: bool) -> f64 {
    let (h, um, nu) = (1.0, 1.0, 0.1);
    let mut spec = OctreeSpec::new([0.0, 0.0, 0.0], [2.0, h, 0.1], 0.125);
    spec.two_d = true;
    spec.buffer_layers = 2;
    if refine {
        spec.boxes.push(RefinementBox {
            min: [0.8, 0.3, -1.0],
            max: [1.2, 0.7, 1.0],
            size: 0.03125,
        });
    }
    let mesh = generate(&spec).unwrap().mesh;
    let exact = move |y: f64| 4.0 * um * y * (h - y) / (h * h);
    let bcs = [
        ("domain/x-", FlowBc::inlet(move |x: V3| [exact(x[1]), 0.0, 0.0])),
        ("domain/x+", FlowBc::Outlet(0.0)),
        ("domain/y-", FlowBc::Wall([0.0; 3])),
        ("domain/y+", FlowBc::Wall([0.0; 3])),
    ];
    let mut s = Simple::new(
        FvMesh::new(mesh),
        &bcs,
        Settings {
            nu,
            ..Default::default()
        },
    )
    .unwrap();
    let (it, r) = s.solve(1e-9, 3000, |_, _| {});
    assert!(it < 3000, "did not converge: {r:?}");
    let cc = s.m.mesh.cell_centres();
    let vol = s.m.mesh.cell_volumes();
    let mut err = 0.0;
    for c in 0..s.m.n_cells() {
        err += vol[c] * (s.u[0].cells[c] - exact(cc[c][1])).powi(2);
    }
    let err = (err / s.m.mesh.volume()).sqrt() / um;
    println!("{} cells, {it} iterations, L2 error {err:.2e}", s.m.n_cells());
    err
}

/// Two refinement levels with hanging nodes in the middle of the channel cost little accuracy:
/// the error stays within 10 % of the uniform base grid's (6.5e-3 on 16 x 8).
#[test]
fn poiseuille_through_refinement_levels() {
    let (uniform, refined) = (poiseuille(false), poiseuille(true));
    assert!(uniform < 7e-3, "{uniform}");
    assert!(refined < 1.1 * uniform, "{refined} vs {uniform}");
}

/// DFG 2D-1 (Schäfer & Turek, Re 20) around a castellated cylinder, before any snapping.
/// Reference C_D = 5.5795. Surface cells D/25, D/50, D/100 give 5.534, 5.576, 5.593 (8–10k
/// cells), which needs the full wall velocity difference in the shear (see `Simple::face_forces`).
#[test]
fn dfg_2d1_castellated() {
    let (d, um, nu, t) = (0.1, 0.3, 1e-3, 0.01);
    let n = 128;
    let tris: Vec<[V3; 3]> = (0..n)
        .flat_map(|k| {
            let p = |k: usize, z: f64| {
                let a = 2.0 * PI * k as f64 / n as f64;
                [0.2 + 0.05 * a.cos(), 0.2 + 0.05 * a.sin(), z]
            };
            [
                [p(k, -1.0), p(k + 1, -1.0), p(k + 1, 1.0)],
                [p(k, -1.0), p(k + 1, 1.0), p(k, 1.0)],
            ]
        })
        .collect();
    let mut spec = OctreeSpec::new([0.0, 0.0, 0.0], [2.2, 0.41, t], 0.41 / 8.0);
    spec.two_d = true;
    spec.buffer_layers = 4;
    spec.surfaces.push(Surface {
        name: "cylinder".into(),
        triangles: tris,
        size: Some(d / 50.0),
        remove_inside: true,
    });
    spec.boxes.push(RefinementBox {
        min: [0.1, 0.1, -1.0],
        max: [0.6, 0.3, 1.0],
        size: d / 12.0,
    });
    spec.boxes.push(RefinementBox {
        min: [-1.0, -1.0, -1.0],
        max: [3.0, 1.0, 1.0],
        size: d / 4.0,
    });
    let mesh = generate(&spec).unwrap().mesh;
    let h = 0.41;
    let bcs = [
        (
            "domain/x-",
            FlowBc::inlet(move |x: V3| [4.0 * um * x[1] * (h - x[1]) / (h * h), 0.0, 0.0]),
        ),
        ("domain/x+", FlowBc::Outlet(0.0)),
        ("domain/y-", FlowBc::Wall([0.0; 3])),
        ("domain/y+", FlowBc::Wall([0.0; 3])),
        ("cylinder", FlowBc::Wall([0.0; 3])),
    ];
    let mut s = Simple::new(
        FvMesh::new(mesh),
        &bcs,
        Settings {
            nu,
            alpha_u: 0.8,
            ..Default::default()
        },
    )
    .unwrap();
    let (it, r) = s.solve(1e-7, 4000, |_, _| {});
    let f = s.force(&["cylinder"]);
    let ubar = 2.0 * um / 3.0;
    let cd = 2.0 * f[0] / (ubar * ubar * d * t);
    println!("{} cells, {it} iterations, {r:?}, C_D = {cd:.4}", s.m.n_cells());
    assert!(it < 4000, "did not converge: {r:?}");
    assert!((cd - 5.5795).abs() / 5.5795 < 0.03, "C_D {cd}");
}

/// DFG 2D-1 on a coarse wall (D/16), snapped onto the cylinder: within 3% of the benchmark
/// C_D and no worse than the stepped wall on the same cells (both 0.8% low: the steps' errors
/// largely cancel in the drag of a cylinder, but not in its pressure distribution or wall shear).
#[test]
fn dfg_2d1_snapped() {
    let (d, um, nu, t) = (0.1, 0.3, 1e-3, 0.01);
    let n = 128;
    let tris: Vec<[V3; 3]> = (0..n)
        .flat_map(|k| {
            let p = |k: usize, z: f64| {
                let a = 2.0 * PI * k as f64 / n as f64;
                [0.2 + 0.05 * a.cos(), 0.2 + 0.05 * a.sin(), z]
            };
            [[p(k, -1.0), p(k + 1, -1.0), p(k + 1, 1.0)], [p(k, -1.0), p(k + 1, 1.0), p(k, 1.0)]]
        })
        .collect();
    let mut spec = OctreeSpec::new([0.0, 0.0, 0.0], [2.2, 0.41, t], 0.41 / 8.0);
    spec.two_d = true;
    spec.buffer_layers = 4;
    spec.surfaces.push(Surface { name: "cylinder".into(), triangles: tris.clone(), size: Some(d / 16.0), remove_inside: true });
    spec.boxes.push(RefinementBox { min: [0.1, 0.1, -1.0], max: [0.6, 0.3, 1.0], size: d / 12.0 });
    spec.boxes.push(RefinementBox { min: [-1.0, -1.0, -1.0], max: [3.0, 1.0, 1.0], size: d / 4.0 });
    let castellated = generate(&spec).unwrap().mesh;
    let mut snapped = castellated.clone();
    let rep = fluidcraft_mesh::snap::snap(&mut snapped, &[("cylinder", &tris)], 3);
    println!("{rep:?}");
    let h = 0.41;
    let cd = |mesh: fluidcraft_mesh::PolyMesh| {
        let bcs = [
            ("domain/x-", FlowBc::inlet(move |x: V3| [4.0 * um * x[1] * (h - x[1]) / (h * h), 0.0, 0.0])),
            ("domain/x+", FlowBc::Outlet(0.0)),
            ("domain/y-", FlowBc::Wall([0.0; 3])),
            ("domain/y+", FlowBc::Wall([0.0; 3])),
            ("cylinder", FlowBc::Wall([0.0; 3])),
        ];
        let mut s = Simple::new(FvMesh::new(mesh), &bcs, Settings { nu, alpha_u: 0.8, ..Default::default() }).unwrap();
        let (it, r) = s.solve(1e-7, 4000, |_, _| {});
        assert!(it < 4000, "did not converge: {r:?}");
        let f = s.force(&["cylinder"]);
        let ubar = 2.0 * um / 3.0;
        2.0 * f[0] / (ubar * ubar * d * t)
    };
    // and with four prism layers on the snapped cylinder (D/400 first, ratio 1.3)
    let ls = fluidcraft_mesh::layers::LayerSpec { patches: vec!["cylinder".into()], layers: 4, first: d / 400.0, ratio: 1.3, max_fraction: 0.5, max_lean_deg: 90.0, max_non_orthogonality: 89.0 };
    let (layered, lrep) = fluidcraft_mesh::layers::add_layers(&snapped, &ls).unwrap();
    println!("{lrep:?}");
    assert_eq!(layered.patch("frontAndBack").map(|p| p.len), snapped.patch("frontAndBack").map(|p| p.len + 2 * lrep.prism_cells));
    let (c0, c1, c2) = (cd(castellated), cd(snapped), cd(layered));
    let e = |c: f64| (c - 5.5795).abs() / 5.5795;
    println!(
        "C_D castellated {c0:.4} ({:.1}%), snapped {c1:.4} ({:.1}%), with layers {c2:.4} ({:.1}%)",
        100.0 * e(c0),
        100.0 * e(c1),
        100.0 * e(c2)
    );
    assert!(rep.max_gap_ratio < 0.1, "{rep:?}");
    assert!(e(c1) < 0.03 && e(c1) <= e(c0) + 0.005, "C_D castellated {c0}, snapped {c1}");
    assert!(e(c2) < 0.03, "C_D with layers {c2}");
}
