//! Laminar incompressible flow with SIMPLEC.

use fluidcraft_fv::simple::{FlowBc, Settings, Simple};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::{BlockMesh, CellShape};
use fluidcraft_mesh::PatchKind;

#[test]
fn cell_quality_remediation_preserves_a_clean_channel_and_tracks_motion() {
    let make = || {
        let m = BlockMesh::new_2d(12, 6, [0.0, 0.0], [2.0, 1.0], 0.1)
            .side(0, "inlet", PatchKind::Patch)
            .side(1, "outlet", PatchKind::Patch)
            .side(2, "walls", PatchKind::Wall)
            .side(3, "walls", PatchKind::Wall)
            .build().unwrap();
        let bc = [
            ("inlet", FlowBc::inlet(|_| [1.0, 0.0, 0.0])),
            ("outlet", FlowBc::Outlet(0.0)),
            ("walls", FlowBc::Wall([0.0; 3])),
        ];
        Simple::new(FvMesh::new(m), &bc, Settings { nu: 0.1, ..Default::default() }).unwrap()
    };
    let mut a = make();
    let mut b = make();
    assert!(a.prepare_cell_quality().unwrap().is_none());
    b.cell_quality_remediation = true;
    assert!(!b.prepare_cell_quality().unwrap().unwrap().active());
    for force in [true, false, false, false] {
        a.limit_convection = force;
        b.limit_convection = force;
        a.iterate();
        b.try_iterate().unwrap();
        assert_eq!(a.p.cells, b.p.cells);
        assert_eq!(a.flux, b.flux);
        for i in 0..3 {
            assert_eq!(a.u[i].cells, b.u[i].cells);
        }
    }
    let points = b.m.mesh.points().to_vec();
    b.m.set_points(points.iter().map(|&[x, y, z]| [x, y + 3.0 * x, z]).collect());
    assert!(b.prepare_cell_quality().unwrap().unwrap().active());
    b.m.set_points(points);
    assert!(!b.prepare_cell_quality().unwrap().unwrap().active());
    b.cell_quality_remediation = false;
    assert!(b.prepare_cell_quality().unwrap().is_none());
}

/// Plane Poiseuille flow: parabolic inlet, walls, outlet at p = 0. The exact solution keeps the
/// parabola and has dp/dx = −8 ν U / H².
/// Cell-centred walls make it second order, not exact (the wall shear comes from a
/// half-cell difference).
fn poiseuille(n: usize, shape: CellShape, distort: f64) -> (f64, f64) {
    let (l, h, um, nu) = (2.0, 1.0, 1.0, 0.1);
    let mesh = BlockMesh::new_2d(2 * n, n, [0.0, 0.0], [l, h], 0.1)
        .shape(shape)
        .distort(distort)
        .side(0, "inlet", PatchKind::Patch)
        .side(1, "outlet", PatchKind::Patch)
        .side(2, "walls", PatchKind::Wall)
        .side(3, "walls", PatchKind::Wall)
        .build()
        .unwrap();
    let exact = move |y: f64| 4.0 * um * y * (h - y) / (h * h);
    let bcs = [
        ("inlet", FlowBc::inlet(move |x| [exact(x[1]), 0.0, 0.0])),
        ("outlet", FlowBc::Outlet(0.0)),
        ("walls", FlowBc::Wall([0.0; 3])),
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
    let (it, r) = s.solve(1e-9, 2000, |_, _| {});
    println!("{shape:?} {distort}: {it} iterations, {r:?}");
    assert!(it < 2000, "did not converge: {r:?}");
    let cc = s.m.mesh.cell_centres();
    let vol = s.m.mesh.cell_volumes();
    let mut err = 0.0;
    for c in 0..s.m.n_cells() {
        err += vol[c] * (s.u[0].cells[c] - exact(cc[c][1])).powi(2);
    }
    let err = (err / s.m.mesh.volume()).sqrt() / um;
    // Pressure gradient from a least-squares fit p = a + b x over the cells in the middle half
    // (away from the inlet, where a zero-gradient pressure condition is only approximate).
    let mid: Vec<usize> = (0..s.m.n_cells())
        .filter(|&c| cc[c][0] > 0.5 && cc[c][0] < 1.5)
        .collect();
    let n = mid.len() as f64;
    let (sx, sp) = (
        mid.iter().map(|&c| cc[c][0]).sum::<f64>() / n,
        mid.iter().map(|&c| s.p.cells[c]).sum::<f64>() / n,
    );
    let (mut sxx, mut sxp) = (0.0, 0.0);
    for &c in &mid {
        sxx += (cc[c][0] - sx).powi(2);
        sxp += (cc[c][0] - sx) * (s.p.cells[c] - sp);
    }
    let dpdx = sxp / sxx;
    let want = -8.0 * nu * um / (h * h);
    (err, (dpdx - want) / want)
}

#[test]
fn poiseuille_flow_converges_at_second_order() {
    for (shape, dist) in [
        (CellShape::Hex, 0.0),
        (CellShape::Hex, 0.3),
        (CellShape::Poly, 0.0),
        (CellShape::Poly, 0.3),
        (CellShape::Prism, 0.0),
    ] {
        let (e1, d1) = poiseuille(8, shape, dist);
        let (e2, d2) = poiseuille(16, shape, dist);
        let (o_u, o_p) = ((e1 / e2).log2(), (d1 / d2).abs().log2());
        println!(
            "{shape:?} distorted {dist}: L2 velocity error {e1:.2e} -> {e2:.2e} (order {o_u:.2}), dp/dx error {d1:.2e} -> {d2:.2e} (order {o_p:.2})"
        );
        assert!(o_u > 1.7, "{shape:?} {dist}: velocity order {o_u:.2}");
        // Known limitation: on triangles the pressure gradient in the core is off by 1–2 % and
        // does not converge yet (the velocity does). See VALIDATION.md.
        let limit = if shape == CellShape::Prism { 0.03 } else { 0.01 };
        assert!(d2.abs() < limit, "{shape:?} {dist}: dp/dx error {d2:.2e}");
    }
}

/// Ghia, Ghia & Shin (1982), Table I, Re = 100: u along the vertical centreline x = 0.5.
const GHIA_RE100_U: [(f64, f64); 17] = [
    (1.0000, 1.0),
    (0.9766, 0.84123),
    (0.9688, 0.78871),
    (0.9609, 0.73722),
    (0.9531, 0.68717),
    (0.8516, 0.23151),
    (0.7344, 0.00332),
    (0.6172, -0.13641),
    (0.5000, -0.20581),
    (0.4531, -0.21090),
    (0.2813, -0.15662),
    (0.1719, -0.10150),
    (0.1016, -0.06434),
    (0.0703, -0.04775),
    (0.0625, -0.04192),
    (0.0547, -0.03717),
    (0.0000, 0.0),
];

/// Lid-driven cavity at Re = 100 against Ghia et al. Closed domain, so the pressure level is
/// pinned in one cell. Velocity on the centreline is interpolated linearly between cell centres.
fn cavity(n: usize, shape: CellShape) -> f64 {
    let mesh = BlockMesh::new_2d(n, n, [0.0, 0.0], [1.0, 1.0], 0.1)
        .shape(shape)
        .side(0, "walls", PatchKind::Wall)
        .side(1, "walls", PatchKind::Wall)
        .side(2, "walls", PatchKind::Wall)
        .side(3, "lid", PatchKind::Wall)
        .build()
        .unwrap();
    let bcs = [
        ("walls", FlowBc::Wall([0.0; 3])),
        ("lid", FlowBc::Wall([1.0, 0.0, 0.0])),
    ];
    let mut s = Simple::new(
        FvMesh::new(mesh),
        &bcs,
        Settings {
            nu: 0.01,
            alpha_u: 0.7,
            ..Default::default()
        },
    )
    .unwrap();
    let (it, r) = s.solve(1e-7, 3000, |_, _| {});
    println!("cavity {shape:?} n={n}: {it} iterations, {r:?}");
    assert!(it < 3000, "did not converge: {r:?}");
    // Profile at x = 0.5: least-squares-gradient reconstruction from the nearest cell.
    let g = fluidcraft_fv::grad::least_squares(&s.m, &s.u[0]);
    let cc = s.m.mesh.cell_centres();
    let mut worst: f64 = 0.0;
    for &(y, u_ref) in &GHIA_RE100_U[1..16] {
        let x = [0.5, y, 0.05];
        let c = (0..s.m.n_cells())
            .min_by(|&a, &b| {
                let d = |c: usize| (cc[c][0] - x[0]).powi(2) + (cc[c][1] - x[1]).powi(2);
                d(a).total_cmp(&d(b))
            })
            .unwrap();
        let u = s.u[0].cells[c] + g[c][0] * (x[0] - cc[c][0]) + g[c][1] * (x[1] - cc[c][1]);
        worst = worst.max((u - u_ref).abs());
    }
    println!("cavity {shape:?} n={n}: largest deviation from Ghia {worst:.4}");
    worst
}

#[test]
fn lid_driven_cavity_matches_ghia_at_re_100() {
    assert!(cavity(64, CellShape::Hex) < 0.01);
    assert!(cavity(48, CellShape::Poly) < 0.01);
    // Triangles: same pressure-gradient limitation as in the Poiseuille test (VALIDATION.md).
    assert!(cavity(48, CellShape::Prism) < 0.03);
}

/// DFG benchmark 2D-1 (Schäfer & Turek 1996), cylinder at Re = 20 on the coarse mesh from
/// `scripts/dfg_mesh.py 0.01` (2808 quadrilaterals, 60 cylinder faces after subdivision): the
/// validation case `fv-cylinder-2d1`. Finer meshes are run with
/// `cargo run --release -p fluidcraft-fv --example dfg`; see VALIDATION.md.
#[test]
fn dfg_2d1_cylinder_drag_and_pressure_drop() {
    let path = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/data/dfg_h010.msh");
    let thickness = 0.01;
    let mesh = fluidcraft_mesh::gmsh::read(&data_path(path), thickness).unwrap();
    assert_eq!(mesh.patch("cylinder").unwrap().len, 60);
    let (um, h, d) = (0.3, 0.41, 0.1);
    let bcs = [
        (
            "inlet",
            FlowBc::inlet(move |x| [4.0 * um * x[1] * (h - x[1]) / (h * h), 0.0, 0.0]),
        ),
        ("outlet", FlowBc::Outlet(0.0)),
        ("walls", FlowBc::Wall([0.0; 3])),
        ("cylinder", FlowBc::Wall([0.0; 3])),
    ];
    let mut s = Simple::new(
        FvMesh::new(mesh),
        &bcs,
        Settings {
            nu: 1e-3,
            ..Default::default()
        },
    )
    .unwrap();
    let (it, r) = s.solve(1e-8, 2000, |_, _| {});
    assert!(it < 2000, "did not converge: {r:?}");
    let f = s.force(&["cylinder"]);
    let ubar = 2.0 * um / 3.0;
    let (cd, cl) = (2.0 * f[0] / (ubar * ubar * d * thickness), 2.0 * f[1] / (ubar * ubar * d * thickness));
    let g = fluidcraft_fv::grad::least_squares(&s.m, &s.p);
    let cc = s.m.mesh.cell_centres();
    let probe = |x: [f64; 2]| {
        let c = (0..s.m.n_cells())
            .min_by(|&a, &b| {
                let dd = |c: usize| (cc[c][0] - x[0]).powi(2) + (cc[c][1] - x[1]).powi(2);
                dd(a).total_cmp(&dd(b))
            })
            .unwrap();
        s.p.cells[c] + g[c][0] * (x[0] - cc[c][0]) + g[c][1] * (x[1] - cc[c][1])
    };
    let dp = probe([0.15, 0.2]) - probe([0.25, 0.2]);
    println!("DFG 2D-1 coarse: {it} iterations, C_D {cd:.4}, C_L {cl:.5}, dp {dp:.5}");
    // measured C_D −0.01 %, Δp +0.14 % (the lift, 0.2 % of the drag, needs a finer mesh)
    assert!((cd / 5.57953523384 - 1.0).abs() < 0.005, "C_D {cd}");
    assert!((dp / 0.11752016697 - 1.0).abs() < 0.005, "dp {dp}");
}

/// The transient solver started from the steady DFG 2D-1 solution must stay there: with the
/// transient Rhie–Chow correction the steady state of the time-stepping equations does not
/// depend on the time step. Large steps (Courant number above 1) also check stability.
#[test]
fn transient_solver_keeps_a_steady_solution() {
    use fluidcraft_fv::ops::TimeScheme;
    let path = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/data/dfg_h010.msh");
    let thickness = 0.01;
    let mesh = fluidcraft_mesh::gmsh::read(&data_path(path), thickness).unwrap();
    let (um, h) = (0.3, 0.41);
    let bcs = [
        (
            "inlet",
            FlowBc::inlet(move |x| [4.0 * um * x[1] * (h - x[1]) / (h * h), 0.0, 0.0]),
        ),
        ("outlet", FlowBc::Outlet(0.0)),
        ("walls", FlowBc::Wall([0.0; 3])),
        ("cylinder", FlowBc::Wall([0.0; 3])),
    ];
    let mut s = Simple::new(
        FvMesh::new(mesh),
        &bcs,
        Settings {
            nu: 1e-3,
            ..Default::default()
        },
    )
    .unwrap();
    s.solve(1e-9, 2000, |_, _| {});
    let f0 = s.force(&["cylinder"])[0];
    for (dt, scheme) in [(0.01, TimeScheme::Euler), (0.05, TimeScheme::Bdf2)] {
        s.start_transient(dt, scheme);
        let mut last = None;
        for _ in 0..10 {
            last = Some(s.step(20, 1e-7));
        }
        let r = last.unwrap();
        let f = s.force(&["cylinder"])[0];
        println!(
            "{scheme:?} dt {dt}: Co {:.2}, drag change {:.2e}, {r:?}",
            r.courant,
            f / f0 - 1.0
        );
        assert!((f / f0 - 1.0).abs() < 1e-3, "drag moved by {}", f / f0 - 1.0);
    }
}

/// Half of the Poiseuille channel with a symmetry plane on the centreline gives the same
/// parabola and pressure gradient as the full channel.
#[test]
fn symmetry_plane_halves_the_channel() {
    let (l, h, um, nu) = (2.0, 1.0, 1.0, 0.1);
    let mesh = BlockMesh::new_2d(32, 8, [0.0, 0.0], [l, h / 2.0], 0.1)
        .side(0, "inlet", PatchKind::Patch)
        .side(1, "outlet", PatchKind::Patch)
        .side(2, "wall", PatchKind::Wall)
        .side(3, "centre", PatchKind::Symmetry)
        .build()
        .unwrap();
    let exact = move |y: f64| 4.0 * um * y * (h - y) / (h * h);
    let bcs = [
        ("inlet", FlowBc::inlet(move |x| [exact(x[1]), 0.0, 0.0])),
        ("outlet", FlowBc::Outlet(0.0)),
        ("wall", FlowBc::Wall([0.0; 3])),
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
    let (it, r) = s.solve(1e-9, 2000, |_, _| {});
    assert!(it < 2000, "{r:?}");
    let cc = s.m.mesh.cell_centres();
    let err = (0..s.m.n_cells())
        .map(|c| (s.u[0].cells[c] - exact(cc[c][1])).abs())
        .fold(0.0, f64::max);
    // Wall shear on the half channel: ν dU/dy at y = 0 times the wall length, per unit depth.
    let f = s.force(&["wall"])[0] / 0.1;
    let want = nu * 4.0 * um / h * l;
    println!("symmetry: max velocity error {err:.2e}, wall force {f:.5} (exact {want:.5})");
    assert!(err < 0.01, "{err}");
    assert!((f / want - 1.0).abs() < 0.02, "{f}");
}

/// A symmetry plane of patch kind Symmetry is closed to flow: with uniform inflow the
/// developing profile pushes fluid towards the centreline, and all of it must leave through
/// the outlet. (The plane's normal velocity used to be extrapolated from the cells, so about
/// 7 % of a heated channel's flow left through its centreline.)
#[test]
fn symmetry_plane_carries_no_flow() {
    let mesh = BlockMesh::new_2d(40, 10, [0.0, 0.0], [4.0, 0.5], 0.1)
        .side(0, "inlet", PatchKind::Patch)
        .side(1, "outlet", PatchKind::Patch)
        .side(2, "wall", PatchKind::Wall)
        .side(3, "centre", PatchKind::Symmetry)
        .build()
        .unwrap();
    let bcs = [
        ("inlet", FlowBc::inlet(|_| [1.0, 0.0, 0.0])),
        ("outlet", FlowBc::Outlet(0.0)),
        ("wall", FlowBc::Wall([0.0; 3])),
    ];
    let mut s = Simple::new(FvMesh::new(mesh), &bcs, Settings { nu: 0.01, ..Default::default() }).unwrap();
    let (it, r) = s.solve(1e-9, 2000, |_, _| {});
    assert!(it < 2000, "{r:?}");
    let flow = |name: &str| {
        let p = s.m.mesh.patch(name).unwrap();
        p.faces().map(|f| s.flux[f]).sum::<f64>()
    };
    println!("inlet {:.6}, outlet {:.6}, centre {:.2e}", flow("inlet"), flow("outlet"), flow("centre"));
    assert!(flow("centre").abs() < 1e-12);
    assert!((flow("outlet") + flow("inlet")).abs() < 1e-9);
}

/// A data file of the repository, or the file of the same name in the working folder when the
/// repository is not there (the test run from the Windows package's reference cases).
fn data_path(in_repo: &str) -> std::path::PathBuf {
    let p = std::path::PathBuf::from(in_repo);
    if p.exists() {
        return p;
    }
    p.file_name().map(std::path::PathBuf::from).unwrap_or(p)
}
