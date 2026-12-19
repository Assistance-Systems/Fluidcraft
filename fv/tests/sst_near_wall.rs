// SPDX-License-Identifier: AGPL-3.0-or-later
//! The discrete ω equation of k-ω SST next to a wall, diffusion against destruction, is balanced
//! by the viscous sublayer's profile ω = 6 ν / (β₁ y²) on a graded mesh, and with the cell mean
//! of ω² instead of its centre value it is balanced to rounding: the profile is an exact solution
//! of ν ω'' = β₁ ω² and the discrete fluxes and the destruction both follow it
//! ([`near_wall_flux`], [`near_wall_source_factor`]). With the centre value the second cell of a
//! mesh that grows by 12 % per cell is out by 50 %, and a solution has to make up for it with a
//! higher ω (20 to 30 % in the buffer layer), a lower eddy viscosity and a skin friction that
//! depends on the height of the first cell.

use fluidcraft_fv::turbulence::sst::{near_wall_source_factor, near_wall_flux};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::geom::norm;
use fluidcraft_mesh::PatchKind;

const BETA1: f64 = 0.075;
const NU: f64 = 2e-7;

/// A column of `ny` cells above a wall, the last cell `ratio_total` times the first.
fn column(ny: usize, ratio_total: f64) -> FvMesh {
    FvMesh::new(
        BlockMesh::new_2d(3, ny, [0.0, 0.0], [0.3, 1.0e-3], 0.01)
            .grading([1.0, ratio_total, 1.0])
            .side(0, "left", PatchKind::Symmetry)
            .side(1, "right", PatchKind::Symmetry)
            .side(2, "wall", PatchKind::Wall)
            .side(3, "top", PatchKind::Symmetry)
            .build()
            .unwrap(),
    )
}

/// The residual of the ω equation of every cell of the column (diffusion minus destruction per
/// unit volume, over the destruction) for ω = 6 ν / (β₁ y²) at the cell centres; `None` for the
/// cells that are not balanced by construction (next to the wall, held; next to the top).
fn residuals(m: &FvMesh, with_mean: bool) -> Vec<Option<f64>> {
    let n = m.n_cells();
    let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
    let (cc, vol, sf) = (m.mesh.cell_centres(), m.mesh.cell_volumes(), m.mesh.face_areas());
    let y: Vec<f64> = cc.iter().map(|c| c[1]).collect();
    let omega: Vec<f64> = y.iter().map(|y| 6.0 * NU / (BETA1 * y * y)).collect();
    let ymin = y.iter().cloned().fold(f64::MAX, f64::min);
    let held: Vec<bool> = y.iter().map(|v| (*v - ymin).abs() < 1e-12).collect();
    let mut gamma = vec![NU; m.n_internal()];
    near_wall_flux(m, &y, &omega, &mut gamma);
    let mut diffusion = vec![0.0; n];
    for f in 0..m.n_internal() {
        // the faces between cells of the same height (the columns side by side) carry no flux
        let flux = gamma[f] * norm(sf[f]) * (omega[nb[f]] - omega[own[f]]) / norm(m.delta[f]);
        diffusion[own[f]] += flux;
        diffusion[nb[f]] -= flux;
    }
    let dest = if with_mean { near_wall_source_factor(m, &y, &omega, &held) } else { vec![1.0; n] };
    let top = y.iter().cloned().fold(0.0, f64::max);
    (0..n)
        .map(|c| {
            if held[c] || (y[c] - top).abs() < 1e-12 {
                return None;
            }
            let sink = BETA1 * omega[c] * omega[c] * dest[c] * vol[c];
            Some((diffusion[c] - sink) / sink)
        })
        .collect()
}

#[test]
fn the_sublayer_profile_balances_diffusion_and_destruction_with_the_cell_mean() {
    // 40 cells, the last 400 times the first: growth of about 16 % per cell
    let m = column(40, 400.0);
    let r = residuals(&m, true);
    let worst = r.iter().flatten().fold(0.0f64, |a, v| a.max(v.abs()));
    println!("with the cell mean: worst residual {worst:.2e}");
    assert!(worst < 1e-9, "the profile is an exact solution: {worst:e}");
}

#[test]
fn the_centre_value_leaves_the_second_cell_out_by_half() {
    let m = column(40, 400.0);
    let r = residuals(&m, false);
    let second = r.iter().flatten().next().copied().unwrap();
    println!("with the centre value: second cell {second:+.3}");
    // diffusion exceeds the destruction at the centre value by 30 to 60 %: the discrete solution
    // has to push ω up until the two balance
    assert!(second > 0.3 && second < 0.7, "{second}");
    // the cell mean takes it away
    let fixed = residuals(&m, true).iter().flatten().next().copied().unwrap();
    assert!(fixed.abs() < 1e-9, "{fixed}");
}

#[test]
fn the_factor_is_one_for_a_flat_profile_and_the_mean_of_y_to_minus_two_in_the_log_layer() {
    let m = column(30, 50.0);
    let n = m.n_cells();
    let (cc, fc) = (m.mesh.cell_centres(), m.mesh.face_centres());
    let y: Vec<f64> = cc.iter().map(|c| c[1]).collect();
    // ω the same in every cell: no factor, wherever the cell is
    let flat = near_wall_source_factor(&m, &y, &vec![3.0; n], &vec![false; n]);
    assert!(flat.iter().all(|f| (f - 1.0).abs() < 1e-9), "{flat:?}");
    // the log layer, ω ∝ 1/y: production and destruction both go like y⁻², and the factor is the
    // mean of y⁻² over the cell, y_c² / (y_lo y_hi), to the piecewise linear ψ's accuracy
    let omega: Vec<f64> = y.iter().map(|y| 1.0 / y).collect();
    let f = near_wall_source_factor(&m, &y, &omega, &vec![false; n]);
    let (bottom, top) = (y.iter().cloned().fold(f64::MAX, f64::min), y.iter().cloned().fold(0.0, f64::max));
    let mut checked = 0;
    for c in 0..n {
        if (y[c] - bottom).abs() < 1e-12 || (y[c] - top).abs() < 1e-12 {
            continue;
        }
        let ys: Vec<f64> = m.mesh.cell_faces(c).iter().map(|&k| fc[k][1]).collect();
        let (lo, hi) = (ys.iter().cloned().fold(f64::MAX, f64::min), ys.iter().cloned().fold(0.0, f64::max));
        // (the first cells above the wall, as tall as they are high, are left to the sublayer test)
        if hi - lo > 0.45 * y[c] {
            continue;
        }
        let exact = y[c] * y[c] / (lo * hi);
        assert!(f[c] >= 1.0 && (f[c] / exact - 1.0).abs() < 0.02, "cell at {}: {} against {exact}", y[c], f[c]);
        checked += 1;
    }
    assert!(checked > 40, "{checked}");
}
