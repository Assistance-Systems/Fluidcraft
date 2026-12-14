// SPDX-License-Identifier: AGPL-3.0-or-later
//! Transported scalars and Boussinesq buoyancy: exact solutions of conduction and
//! convection–diffusion, a stratified fluid at rest, and the differentially heated cavity of
//! de Vahl Davis (1983).

use fluidcraft_fv::scalar::{Buoyancy, BuoyancyTerm, ScalarBc, ScalarSpec};
use fluidcraft_fv::simple::{FlowBc, Settings, Simple};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::{BlockMesh, CellShape};
use fluidcraft_mesh::PatchKind;

mod common;
use common::cavity::{cavity, CavityResult, DE_VAHL_DAVIS};

/// A channel 0 ≤ x ≤ 1 of `n` cells with slip top and bottom and plug flow at `u`.
fn channel(n: usize, u: f64, shape: CellShape) -> Simple {
    let mesh = BlockMesh::new_2d(n, 4, [0.0, 0.0], [1.0, 0.25], 0.1)
        .shape(shape)
        .side(0, "inlet", PatchKind::Patch)
        .side(1, "outlet", PatchKind::Patch)
        .side(2, "bottom", PatchKind::Symmetry)
        .side(3, "top", PatchKind::Symmetry)
        .build()
        .unwrap();
    let bcs = [
        ("inlet", FlowBc::inlet(move |_| [u, 0.0, 0.0])),
        ("outlet", FlowBc::Outlet(0.0)),
    ];
    let mut s = Simple::new(
        FvMesh::new(mesh),
        &bcs,
        Settings {
            nu: 1e-2,
            ..Default::default()
        },
    )
    .unwrap();
    s.set_velocity(|_| [u, 0.0, 0.0]);
    s
}

fn worst_error(s: &Simple, name: &str, exact: impl Fn(f64) -> f64) -> f64 {
    let t = s.scalar(name).unwrap();
    let cc = s.m.mesh.cell_centres();
    (0..s.m.n_cells())
        .map(|c| (t.cells[c] - exact(cc[c][0])).abs())
        .fold(0.0, f64::max)
}

#[test]
fn conduction_through_a_slab_is_linear() {
    let mut s = channel(20, 0.0, CellShape::Hex);
    let spec = ScalarSpec::passive("T", 0.1, 0.0)
        .bc("inlet", ScalarBc::Value(1.0))
        .bc("outlet", ScalarBc::Value(3.0));
    s.add_scalar(spec).unwrap();
    for _ in 0..30 {
        s.iterate();
    }
    let e = worst_error(&s, "T", |x| 1.0 + 2.0 * x);
    assert!(e < 1e-8, "error {e}");
}

#[test]
fn heat_flux_wall_gives_the_gradient_and_balances() {
    // q into the fluid at x = 0, T = 0 at x = 1, no flow: T = q (1 − x) / D
    let (q, d) = (0.3, 0.1);
    let mut s = channel(16, 0.0, CellShape::Poly);
    s.add_scalar(
        ScalarSpec::passive("T", d, 0.0)
            .bc("inlet", ScalarBc::Flux(q))
            .bc("outlet", ScalarBc::Value(0.0)),
    )
    .unwrap();
    for _ in 0..30 {
        s.iterate();
    }
    let e = worst_error(&s, "T", |x| q * (1.0 - x) / d);
    assert!(e < 1e-6, "error {e}");
    // the wall temperature follows from the flux
    let t = s.scalar("T").unwrap();
    let ni = s.m.n_internal();
    for f in s.m.mesh.patch("inlet").unwrap().faces() {
        assert!((t.boundary[f - ni] - q / d).abs() < 1e-6);
    }
    // what goes in comes out
    let out = s.scalar_outflow(0, &["outlet"]);
    let area = 0.25 * 0.1;
    assert!((out - q * area).abs() < 1e-8 * q, "outflow {out}");
}

/// Steady convection–diffusion along the channel with both ends held: the exact solution is
/// (e^{Pe x} − 1)/(e^{Pe} − 1). Second order on hexahedra and polyhedra.
#[test]
fn convection_diffusion_matches_the_exact_profile() {
    let pe: f64 = 10.0;
    let exact = |x: f64| ((pe * x).exp() - 1.0) / (pe.exp() - 1.0);
    for shape in [CellShape::Hex, CellShape::Poly] {
        let mut errs = vec![];
        for n in [20, 40, 80] {
            let mut s = channel(n, 1.0, shape);
            s.add_scalar(
                ScalarSpec::passive("c", 1.0 / pe, 0.0)
                    .bc("inlet", ScalarBc::Value(0.0))
                    .bc("outlet", ScalarBc::Value(1.0)),
            )
            .unwrap();
            for _ in 0..30 {
                s.iterate();
            }
            errs.push(worst_error(&s, "c", exact));
        }
        let order = (errs[1] / errs[2]).log2();
        println!("{shape:?}: errors {errs:?}, order {order:.2}");
        assert!(errs[2] < 1e-2, "{shape:?}: {errs:?}");
        assert!(order > 1.5, "{shape:?}: order {order}");
    }
}

/// A closed box with a stable linear temperature stratification under gravity: buoyancy and
/// pressure balance, so the fluid stays at rest up to the discretisation error of the
/// pressure gradient in the cells next to the top and bottom walls (the least-squares gradient
/// of the quadratic hydrostatic pressure there is one-sided), which falls at second order.
fn stratified_box(n: usize) -> f64 {
    let mesh = BlockMesh::new_2d(n, n, [0.0, 0.0], [1.0, 1.0], 0.1)
        .side(0, "walls", PatchKind::Wall)
        .side(1, "walls", PatchKind::Wall)
        .side(2, "bottom", PatchKind::Wall)
        .side(3, "top", PatchKind::Wall)
        .build()
        .unwrap();
    let bcs = [
        ("walls", FlowBc::Wall([0.0; 3])),
        ("bottom", FlowBc::Wall([0.0; 3])),
        ("top", FlowBc::Wall([0.0; 3])),
    ];
    let nu = 0.1;
    let mut s = Simple::new(
        FvMesh::new(mesh),
        &bcs,
        Settings {
            nu,
            alpha_u: 0.7,
            ..Default::default()
        },
    )
    .unwrap();
    let i = s
        .add_scalar(
            ScalarSpec::temperature(nu, 0.71, 0.0)
                .bc("bottom", ScalarBc::Value(0.0))
                .bc("top", ScalarBc::Value(1.0)),
        )
        .unwrap();
    s.set_scalar(i, |x| x[1]);
    let (g, beta) = (9.81, 0.1);
    s.set_buoyancy(Buoyancy {
        gravity: [0.0, -g, 0.0],
        terms: vec![BuoyancyTerm {
            scalar: i,
            beta,
            reference: 0.5,
        }],
    })
    .unwrap();
    let (it, r) = s.solve(1e-10, 2000, |_, _| {});
    assert!(it < 2000, "{r:?}");
    let umax = (0..s.m.n_cells())
        .map(|c| s.u[0].cells[c].hypot(s.u[1].cells[c]))
        .fold(0.0, f64::max);
    // against the viscous velocity scale of the buoyancy, g β ΔT L² / ν
    umax / (g * beta / nu)
}

#[test]
fn stratified_fluid_stays_at_rest() {
    let (coarse, fine) = (stratified_box(12), stratified_box(24));
    println!("spurious velocity / buoyancy scale: {coarse:e} (12²), {fine:e} (24²)");
    assert!(coarse < 3e-4, "{coarse}");
    assert!(coarse / fine > 3.5, "not second order: {coarse} {fine}");
}

fn check(r: &CavityResult, tol_nu: f64, tol_u: f64) {
    let reference = DE_VAHL_DAVIS.iter().find(|b| b.ra == r.ra).unwrap();
    let e_nu = (r.nu_mean / reference.nu_mean - 1.0).abs();
    let e_u = (r.u_max / reference.u_max - 1.0).abs();
    let e_v = (r.v_max / reference.v_max - 1.0).abs();
    println!(
        "Ra {:e}: Nu {:.4} (ref {}), err {:.2} %; u_max {:.3} ({}) {:.2} %; v_max {:.3} ({}) {:.2} %",
        r.ra,
        r.nu_mean,
        reference.nu_mean,
        100.0 * e_nu,
        r.u_max,
        reference.u_max,
        100.0 * e_u,
        r.v_max,
        reference.v_max,
        100.0 * e_v
    );
    assert!(e_nu < tol_nu, "Nu off by {:.2} %", 100.0 * e_nu);
    assert!(
        e_u < tol_u && e_v < tol_u,
        "velocity off: u {:.2} %, v {:.2} %",
        100.0 * e_u,
        100.0 * e_v
    );
}

#[test]
fn heated_cavity_matches_de_vahl_davis_at_ra_1e3_and_1e4() {
    check(&cavity(1e3, 32, CellShape::Hex), 0.01, 0.01);
    check(&cavity(1e4, 40, CellShape::Hex), 0.01, 0.015);
    check(&cavity(1e4, 64, CellShape::Poly), 0.015, 0.02);
}

#[test]
fn heated_cavity_matches_de_vahl_davis_at_ra_1e5() {
    check(&cavity(1e5, 64, CellShape::Hex), 0.015, 0.02);
}
