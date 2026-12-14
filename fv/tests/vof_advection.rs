// SPDX-License-Identifier: AGPL-3.0-or-later
//! Phase-fraction transport on prescribed velocity fields (validation case VAL-05a).
//!
//! * Zalesak's slotted disk (Zalesak 1979), one full solid-body rotation.
//! * Rider & Kothe's single vortex (1998): a circle stretched into a thin spiral and brought
//!   back by reversing the flow; tests the scheme where the surface is under-resolved.
//! * Translation of a circle on triangles (unstructured mesh).
//!
//! The fluxes come from a stream function evaluated at the face edges, so they are exactly
//! divergence free and the tests measure the α scheme alone.
//!
//! Error measure (Rider & Kothe): E = Σ |α − α_exact| V / Σ α_exact V.
//! Run with `cargo test -p fluidcraft-fv --release --test vof_advection -- --nocapture` to see
//! the numbers that VALIDATION.md quotes; set VOF_SURVEY=1 to print them all without asserting.

#![allow(clippy::needless_range_loop)]

use fluidcraft_fv::field::{Bc, ScalarField};
use fluidcraft_fv::vof::{self, init, AlphaSettings, InterfaceScheme};
use fluidcraft_fv::{FvMesh, V3};
use fluidcraft_mesh::block::{BlockMesh, CellShape};

/// Face fluxes of the 2D velocity u = (∂ψ/∂y, −∂ψ/∂x): ψ(b) − ψ(a) along the bottom edge of
/// each side face, times the thickness.
fn stream_flux(m: &FvMesh, psi: &dyn Fn(f64, f64) -> f64) -> Vec<f64> {
    let pts = m.mesh.points();
    let sf = m.mesh.face_areas();
    let zmin = m.mesh.bounds().0[2];
    let zmax = m.mesh.bounds().1[2];
    (0..m.mesh.n_faces())
        .map(|f| {
            let bottom: Vec<V3> = m
                .mesh
                .face(f)
                .iter()
                .map(|&p| pts[p])
                .filter(|p| (p[2] - zmin).abs() < 1e-12)
                .collect();
            if bottom.len() != 2 {
                return 0.0; // front or back face
            }
            let (a, b) = (bottom[0], bottom[1]);
            let n = [b[1] - a[1], -(b[0] - a[0])];
            let sign = if sf[f][0] * n[0] + sf[f][1] * n[1] >= 0.0 {
                1.0
            } else {
                -1.0
            };
            sign * (psi(b[0], b[1]) - psi(a[0], a[1])) * (zmax - zmin)
        })
        .collect()
}

fn mesh(n: usize, shape: CellShape) -> FvMesh {
    FvMesh::new(
        BlockMesh::new_2d(n, n, [0.0, 0.0], [1.0, 1.0], 1.0 / n as f64)
            .shape(shape)
            .build()
            .unwrap(),
    )
}

fn error(m: &FvMesh, a: &[f64], exact: &[f64]) -> f64 {
    let vol = m.mesh.cell_volumes();
    let num: f64 = (0..a.len()).map(|c| (a[c] - exact[c]).abs() * vol[c]).sum();
    let den: f64 = (0..a.len()).map(|c| exact[c] * vol[c]).sum();
    num / den
}

struct Outcome {
    error: f64,
    mass_error: f64,
    min: f64,
    max: f64,
    /// Cells with 0.01 < α < 0.99 per unit surface length: a measure of smearing (≈1–2 is sharp).
    band_cells: usize,
}

fn run(
    m: &FvMesh,
    scheme: InterfaceScheme,
    shape0: &dyn Fn(V3) -> bool,
    psi: &dyn Fn(f64, f64, f64) -> f64,
    t_end: f64,
    steps: usize,
) -> Outcome {
    let mut alpha = ScalarField::uniform(m, "alpha", 0.0, Bc::ZeroGradient);
    init::fill(m, &mut alpha, 3, shape0);
    let exact = alpha.cells.clone();
    let vol = m.mesh.cell_volumes();
    let v0: f64 = exact.iter().zip(vol).map(|(a, v)| a * v).sum();
    let dt = t_end / steps as f64;
    let settings = AlphaSettings {
        scheme,
        ..Default::default()
    };
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    let mut out = 0.0;
    for k in 0..steps {
        let t = (k as f64 + 0.5) * dt;
        let flux = stream_flux(m, &|x, y| psi(x, y, t));
        let (_, st) = vof::advance(m, &mut alpha, &flux, dt, &settings);
        lo = lo.min(st.min);
        hi = hi.max(st.max);
        out += st.boundary_outflow;
    }
    let v1: f64 = alpha.cells.iter().zip(vol).map(|(a, v)| a * v).sum();
    Outcome {
        error: error(m, &alpha.cells, &exact),
        mass_error: (v1 + out - v0).abs() / v0,
        min: lo,
        max: hi,
        band_cells: alpha.cells.iter().filter(|&&a| a > 0.01 && a < 0.99).count(),
    }
}

fn zalesak(x: V3) -> bool {
    let (cx, cy, r) = (0.5, 0.75, 0.15);
    let inside = (x[0] - cx).powi(2) + (x[1] - cy).powi(2) <= r * r;
    let slot = (x[0] - cx).abs() <= 0.025 && x[1] <= cy + 0.1;
    inside && !slot
}

/// Solid-body rotation, one revolution per unit time, about (0.5, 0.5).
fn rotation(x: f64, y: f64, _t: f64) -> f64 {
    -std::f64::consts::PI * ((x - 0.5).powi(2) + (y - 0.5).powi(2))
}

fn circle(x: V3) -> bool {
    (x[0] - 0.5).powi(2) + (x[1] - 0.75).powi(2) <= 0.15 * 0.15
}

const T_VORTEX: f64 = 4.0;

/// Rider & Kothe single vortex, reversed with cos(π t / T).
fn vortex(x: f64, y: f64, t: f64) -> f64 {
    use std::f64::consts::PI;
    (PI * x).sin().powi(2) * (PI * y).sin().powi(2) / PI * (PI * t / T_VORTEX).cos()
}

fn report(name: &str, o: &Outcome) {
    println!(
        "{name}: E = {:.4}, mass error = {:.1e}, α in [{:.2e}, 1 + {:.2e}], surface cells = {}",
        o.error,
        o.mass_error,
        o.min,
        o.max - 1.0,
        o.band_cells
    );
}

fn check_bounded_and_conservative(o: &Outcome) {
    assert!(
        o.mass_error < 1e-12,
        "water volume balance (change + boundary outflow) off: {:e}",
        o.mass_error
    );
    assert!(
        o.min > -1e-12 && o.max < 1.0 + 1e-12,
        "α out of bounds: [{}, {}]",
        o.min,
        o.max
    );
}

#[test]
fn zalesak_disk_one_revolution() {
    // Max speed π·0.4·2 ≈ 2.5 at the outer edge of the disk; 1000 steps give a Courant
    // number of about 0.25 on the 100-cell mesh.
    for (n, steps) in [(50, 500), (100, 1000)] {
        let m = mesh(n, CellShape::Hex);
        for scheme in [InterfaceScheme::Upwind, InterfaceScheme::Hric, InterfaceScheme::Cicsam] {
            let o = run(&m, scheme, &zalesak, &rotation, 1.0, steps);
            report(&format!("Zalesak {n}x{n} {scheme:?}"), &o);
            if std::env::var("VOF_SURVEY").is_ok() {
                continue;
            }
            check_bounded_and_conservative(&o);
            if n == 100 {
                match scheme {
                    InterfaceScheme::Upwind => assert!(o.error > 0.3),
                    // Regression bounds; see VALIDATION.md for the numbers and comparison.
                    InterfaceScheme::Hric => assert!(o.error < 0.2, "{scheme:?}: E = {}", o.error),
                    InterfaceScheme::Cicsam => assert!(o.error < 0.08, "{scheme:?}: E = {}", o.error),
                }
            }
        }
    }
}

#[test]
fn single_vortex_reversed() {
    let m = mesh(64, CellShape::Hex);
    for scheme in [InterfaceScheme::Hric, InterfaceScheme::Cicsam] {
        let o = run(&m, scheme, &circle, &vortex, T_VORTEX, 1600);
        report(&format!("vortex 64x64 T={T_VORTEX} {scheme:?}"), &o);
        if std::env::var("VOF_SURVEY").is_ok() {
            continue;
        }
        check_bounded_and_conservative(&o);
        let limit = if scheme == InterfaceScheme::Cicsam { 0.08 } else { 0.45 };
        assert!(o.error < limit, "{scheme:?}: E = {}", o.error);
    }
}

#[test]
fn translation_on_triangles() {
    // Diagonal translation u = (1, 1) via ψ = y − x, moving the circle from (0.3, 0.3) to (0.6, 0.6).
    let m = mesh(60, CellShape::Prism);
    let start = |x: V3| (x[0] - 0.3).powi(2) + (x[1] - 0.3).powi(2) <= 0.15 * 0.15;
    let end = |x: V3| (x[0] - 0.6).powi(2) + (x[1] - 0.6).powi(2) <= 0.15 * 0.15;
    for scheme in [InterfaceScheme::Upwind, InterfaceScheme::Hric, InterfaceScheme::Cicsam] {
        let mut alpha = ScalarField::uniform(&m, "alpha", 0.0, Bc::ZeroGradient);
        init::fill(&m, &mut alpha, 3, start);
        let mut exact = alpha.clone();
        init::fill(&m, &mut exact, 3, end);
        let flux = stream_flux(&m, &|x, y| y - x);
        let settings = AlphaSettings {
            scheme,
            ..Default::default()
        };
        let v0: f64 = alpha.cells.iter().zip(m.mesh.cell_volumes()).map(|(a, v)| a * v).sum();
        let (mut lo, mut hi, mut out) = (1.0f64, 0.0f64, 0.0);
        for _ in 0..120 {
            let (_, st) = vof::advance(&m, &mut alpha, &flux, 0.3 / 120.0, &settings);
            lo = lo.min(st.min);
            hi = hi.max(st.max);
            out += st.boundary_outflow;
        }
        let v1: f64 = alpha.cells.iter().zip(m.mesh.cell_volumes()).map(|(a, v)| a * v).sum();
        let o = Outcome {
            error: error(&m, &alpha.cells, &exact.cells),
            mass_error: (v1 + out - v0).abs() / v0,
            min: lo,
            max: hi,
            band_cells: alpha.cells.iter().filter(|&&a| a > 0.01 && a < 0.99).count(),
        };
        report(&format!("translation triangles {scheme:?}"), &o);
        if std::env::var("VOF_SURVEY").is_ok() {
            continue;
        }
        check_bounded_and_conservative(&o);
        if scheme != InterfaceScheme::Upwind {
            assert!(o.error < 0.16, "{scheme:?}: E = {}", o.error);
        }
    }
}

#[test]
fn fill_gives_exact_volume_of_a_circle() {
    let m = mesh(40, CellShape::Hex);
    let mut alpha = ScalarField::uniform(&m, "alpha", 0.0, Bc::ZeroGradient);
    init::fill(&m, &mut alpha, 3, circle);
    let v: f64 = alpha
        .cells
        .iter()
        .zip(m.mesh.cell_volumes())
        .map(|(a, v)| a * v)
        .sum::<f64>()
        * 40.0;
    let exact = std::f64::consts::PI * 0.15 * 0.15;
    assert!((v - exact).abs() / exact < 2e-3, "{v} vs {exact}");
}

#[test]
fn interface_courant_only_counts_surface_cells() {
    let m = mesh(20, CellShape::Hex);
    let mut alpha = ScalarField::uniform(&m, "alpha", 0.0, Bc::ZeroGradient);
    init::fill(&m, &mut alpha, 2, |x| x[1] < 0.5);
    // Fast flow only near the top, slow elsewhere: the surface Courant number is the slow one.
    let flux = stream_flux(&m, &|_x, y| if y > 0.8 { 10.0 * y } else { 0.0 });
    let co_all = vof::alpha::cell_courant(&m, &flux, 0.01)
        .into_iter()
        .fold(0.0, f64::max);
    let co_s = vof::interface_courant(&m, &alpha, &flux, 0.01);
    assert!(co_all > 0.0 && co_s < co_all, "{co_s} {co_all}");
}
