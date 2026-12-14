// SPDX-License-Identifier: AGPL-3.0-or-later
//! The P-1 approximation: the first-order spherical-harmonics expansion of the intensity,
//! I(r, s) = (G + 3 q·s)/(4π), which turns the radiative transfer equation of a gray medium with
//! isotropic scattering into one diffusion equation for the incident radiation G (W/m²):
//!
//! ```text
//! q = −Γ ∇G,   Γ = 1/(3β),   β = κ + σ_s
//! −∇·(Γ ∇G) + κ G = 4 κ n² σ T⁴        (so that ∇·q = κ (4 n² σ T⁴ − G))
//! ```
//!
//! At a diffuse gray wall of emissivity ε, Marshak's condition (the first moment of the wall's
//! intensity condition over the directions leaving the wall) gives the net radiative flux from
//! the wall into the medium,
//!
//! ```text
//! q·n_in = ε / (2 (2 − ε)) · (4 n² σ T_w⁴ − G_w)
//! ```
//!
//! An opening is a black wall at its radiation temperature (ε = 1); a symmetry plane lets no
//! flux through. In the finite-volume form the wall flux and the diffusion from the wall cell's
//! centre to the face act in series: q·n_in = (4 n² σ T_w⁴ − G_P) / (1/h + d/Γ) with
//! h = ε/(2(2 − ε)) and d the centre's distance from the face, which adds A/(1/h + d/Γ) to the
//! wall cell's diagonal.
//!
//! In the optically thick limit Γ ∇G → (16 σ T³/(3β)) ∇T: Rosseland's diffusion of radiation.
//! In optically thin media (κ L below about 1) P-1 spreads radiation like heat and loses the
//! line of sight, so wall fluxes and the gas's emission are off.
//!
//! Sources: Modest, *Radiative Heat Transfer* (3rd ed., 2013), the chapter on the method of
//! spherical harmonics (P_N approximation), with Marshak's boundary condition; Siegel & Howell,
//! *Thermal Radiation Heat Transfer*, the differential (P_N) approximation. Derived here from
//! the intensity expansion above.

use super::{Medium, Surface, SIGMA};
use crate::field::{Bc, ScalarField};
use crate::solve::{self, Controls};
use crate::{grad, ops, FvMesh};
use fluidcraft_mesh::geom::{dot, norm};

/// The P-1 equation of a mesh, with G as a field.
#[derive(Clone, Debug)]
pub struct P1 {
    /// G, zero-gradient on every patch (the walls' Marshak flux is added to the matrix): for
    /// the gradient of the non-orthogonal correction.
    pub field: ScalarField,
    /// Linear solves per call, each with the non-orthogonal correction of the one before (1:
    /// in a coupled run the outer iterations bring the correction up to date).
    pub correctors: usize,
    /// Radiant power that sources inside the fluid give off on top of its own emission, W/m³
    /// per cell (a fire's radiative part): −∇·(Γ∇G) + κG = 4κn²σT⁴ + e.
    pub emission: Option<Vec<f64>>,
}

impl P1 {
    /// G starting at `g0` everywhere (4 σ T⁴ of the starting temperature is a good start).
    pub fn new(m: &FvMesh, g0: f64) -> P1 {
        P1 { field: ScalarField::uniform(m, "G", g0, Bc::ZeroGradient), correctors: 1, emission: None }
    }

    /// Solve for G with cell temperatures `t` and boundary face temperatures `tw` (walls; the
    /// openings use their own). Fills `g` per cell, and per boundary face the net flux into the
    /// medium `q` (W/m²) and the coefficients `coeff` of q = a σ T_w⁴ − b. Returns the linear
    /// solver's iterations.
    #[allow(clippy::too_many_arguments)]
    pub fn solve(&mut self, m: &FvMesh, medium: &Medium, surfaces: &[Surface], t: &[f64], tw: &[f64], g: &mut [f64], q: &mut [f64], coeff: &mut [[f64; 2]]) -> usize {
        let beta = medium.extinction().max(1e-300);
        let gamma = 1.0 / (3.0 * beta);
        let kappa = medium.absorption;
        let n2 = medium.refractive_index.powi(2);
        let ni = m.n_internal();
        let nb = m.mesh.n_faces() - ni;
        let own = m.mesh.owner();
        let sf = m.mesh.face_areas();
        let vol = m.mesh.cell_volumes();
        // the series resistance 1/h + d/Γ of each radiating boundary face, and its 4 n² σ T⁴
        let mut robin: Vec<(usize, f64, f64)> = Vec::new();
        for b in 0..nb {
            let f = b + ni;
            let (h, temp) = match surfaces[m.face_patch[b]] {
                Surface::Wall { emissivity } => (emissivity / (2.0 * (2.0 - emissivity)), tw[b]),
                Surface::Open { temperature } => (0.5, temperature),
                Surface::Symmetry | Surface::Empty => continue,
            };
            if h <= 0.0 {
                continue;
            }
            let a = norm(sf[f]);
            let d = (dot(m.delta[f], sf[f]) / a).abs().max(1e-300);
            robin.push((b, 1.0 / h + d / gamma, 4.0 * n2 * SIGMA * temp.powi(4)));
        }
        let gam = ops::uniform_gamma(m, gamma);
        let ctl = Controls { tolerance: 1e-12, rel_tol: 0.0, max_iter: 5000 };
        let mut iterations = 0;
        for _ in 0..self.correctors.max(1) {
            let gr = grad::least_squares(m, &self.field);
            let mut a = ops::laplacian(m, &gam, &self.field, Some(&gr));
            for c in 0..m.n_cells() {
                a.diag[c] += kappa * vol[c];
                a.source[c] += 4.0 * kappa * n2 * SIGMA * t[c].powi(4) * vol[c];
            }
            if let Some(e) = &self.emission {
                for c in 0..m.n_cells() {
                    a.source[c] += e[c] * vol[c];
                }
            }
            for &(b, r, e) in &robin {
                let f = b + ni;
                let c = norm(sf[f]) / r;
                a.diag[own[f]] += c;
                a.source[own[f]] += c * e;
            }
            let mut x = self.field.cells.clone();
            iterations += solve::pcg(&a, m, &mut x, &ctl).iterations;
            self.field.cells = x;
            self.field.update_boundary(m, Some(&gr));
        }
        g.copy_from_slice(&self.field.cells);
        q.iter_mut().for_each(|v| *v = 0.0);
        coeff.iter_mut().for_each(|v| *v = [0.0; 2]);
        for &(b, r, e) in &robin {
            let gp = self.field.cells[own[b + ni]];
            q[b] = (e - gp) / r;
            coeff[b] = [4.0 * n2 / r, gp / r];
        }
        iterations
    }
}
