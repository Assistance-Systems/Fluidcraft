// SPDX-License-Identifier: AGPL-3.0-or-later
//! Alpha sub-stepping: N bounded, conservative sub-steps of a flow step with the same volume
//! flux ([`fluidcraft_fv::vof::alpha::advance_substeps`]). Zalesak's slotted disk in solid-body
//! rotation with a flow step whose free-surface Courant number is up to 2.5, divergence-free fluxes
//! from a stream function, so the tests measure the α transport alone.

#![allow(clippy::needless_range_loop)]

use fluidcraft_fv::field::{Bc, ScalarField};
use fluidcraft_fv::vof::{self, alpha, init, AlphaSettings};
use fluidcraft_fv::{FvMesh, V3};
use fluidcraft_mesh::block::BlockMesh;

const N: usize = 32;

fn mesh() -> FvMesh {
    FvMesh::new(
        BlockMesh::new_2d(N, N, [0.0, 0.0], [1.0, 1.0], 1.0 / N as f64)
            .build()
            .unwrap(),
    )
}

/// Face fluxes of solid-body rotation, one revolution per unit time, about (0.5, 0.5).
fn flux(m: &FvMesh) -> Vec<f64> {
    let psi = |x: f64, y: f64| -std::f64::consts::PI * ((x - 0.5).powi(2) + (y - 0.5).powi(2));
    let pts = m.mesh.points();
    let sf = m.mesh.face_areas();
    let (zmin, zmax) = (m.mesh.bounds().0[2], m.mesh.bounds().1[2]);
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
                return 0.0;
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

fn disk(x: V3) -> bool {
    let inside = (x[0] - 0.5).powi(2) + (x[1] - 0.75).powi(2) <= 0.15 * 0.15;
    let slot = (x[0] - 0.5).abs() <= 0.025 && x[1] <= 0.85;
    inside && !slot
}

fn start(m: &FvMesh) -> ScalarField {
    let mut a = ScalarField::uniform(m, "alpha", 0.0, Bc::ZeroGradient);
    init::fill(m, &mut a, 3, disk);
    a
}

fn volume(m: &FvMesh, a: &ScalarField) -> f64 {
    a.cells.iter().zip(m.mesh.cell_volumes()).map(|(a, v)| a * v).sum()
}

/// Σ |α − α₀| V / Σ α₀ V after one revolution in `steps` flow steps with `substeps` sub-steps.
fn revolution(m: &FvMesh, steps: usize, substeps: usize) -> (f64, f64, f64, f64) {
    let f = flux(m);
    let s = AlphaSettings::default();
    let a0 = start(m);
    let mut a = a0.clone();
    let dt = 1.0 / steps as f64;
    let (mut lo, mut hi, mut out) = (f64::INFINITY, f64::NEG_INFINITY, 0.0);
    for _ in 0..steps {
        let (_, st) = alpha::advance_substeps(m, &mut a, &f, dt, &s, substeps);
        lo = lo.min(st.min);
        hi = hi.max(st.max);
        out += st.boundary_outflow;
    }
    let vol = m.mesh.cell_volumes();
    let num: f64 = (0..a.cells.len())
        .map(|c| (a.cells[c] - a0.cells[c]).abs() * vol[c])
        .sum();
    let mass = (volume(m, &a) + out - volume(m, &a0)).abs() / volume(m, &a0);
    (num / volume(m, &a0), mass, lo, hi)
}

#[test]
fn one_substep_is_the_plain_advance_bit_for_bit() {
    let m = mesh();
    let f = flux(&m);
    let s = AlphaSettings::default();
    let (mut a, mut b) = (start(&m), start(&m));
    for _ in 0..8 {
        let (fa, sa) = vof::advance(&m, &mut a, &f, 1.0 / 32.0, &s);
        let (fb, sb) = alpha::advance_substeps(&m, &mut b, &f, 1.0 / 32.0, &s, 1);
        assert_eq!(fa, fb);
        assert_eq!(sa.sub_cycles, sb.sub_cycles);
    }
    assert_eq!(a.cells, b.cells);
}

#[test]
fn substeps_conserve_volume_and_stay_bounded() {
    let m = mesh();
    for n in [2, 4, 8, 16] {
        let (e, mass, lo, hi) = revolution(&m, 32, n);
        println!(
            "{n} sub-steps: E = {e:.4}, mass error {mass:.1e}, α in [{lo:.2e}, 1 + {:.2e}]",
            hi - 1.0
        );
        assert!(mass < 1e-12, "{n} sub-steps: volume balance off by {mass:e}");
        assert!(lo > -1e-12 && hi < 1.0 + 1e-12, "{n} sub-steps: α in [{lo}, {hi}]");
    }
}

#[test]
fn the_mean_alpha_flux_carries_exactly_the_volume_the_cells_gained() {
    // ρφ = ρ_air φ + Δρ ⟨αφ⟩ must be the mass the α field gained over the step: per cell,
    // (α_new − α_old) V = −Δt Σ_faces ⟨αφ⟩ (the mean flux over the sub-steps)
    let m = mesh();
    let f = flux(&m);
    let s = AlphaSettings::default();
    let mut a = start(&m);
    let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
    let (ni, vol) = (m.n_internal(), m.mesh.cell_volumes());
    let dt = 1.0 / 32.0;
    for substeps in [4, 7] {
        let old = a.cells.clone();
        let (af, st) = alpha::advance_substeps(&m, &mut a, &f, dt, &s, substeps);
        assert_eq!(
            st.sub_cycles,
            substeps.max((st.courant / alpha::MAX_FORCED_SUBSTEP_COURANT).ceil() as usize)
        );
        let mut net = vec![0.0; m.n_cells()];
        for k in 0..ni {
            net[own[k]] += af[k];
            net[nb[k]] -= af[k];
        }
        for k in ni..m.mesh.n_faces() {
            net[own[k]] += af[k];
        }
        for c in 0..m.n_cells() {
            let gained = (a.cells[c] - old[c]) * vol[c];
            assert!(
                (gained + dt * net[c]).abs() < 1e-13 * vol[c].max(1e-30) + 1e-16,
                "cell {c}: {gained:e} vs {:e}",
                -dt * net[c]
            );
        }
    }
}

#[test]
fn substeps_make_a_large_flow_step_accurate() {
    // flow steps with a surface Courant number of about 2.5: eight sub-steps keep the disk about
    // as sharp as the plain advance does (which cuts its steps by the largest Courant number of
    // any cell), at a bounded cost
    let m = mesh();
    let (e1, ..) = revolution(&m, 32, 1);
    let (e8, ..) = revolution(&m, 32, 8);
    println!("E with the plain advance {e1:.4}, with 8 sub-steps {e8:.4}");
    assert!(e8 < 1.5 * e1 + 0.02, "{e8} vs {e1}");
}
