// SPDX-License-Identifier: AGPL-3.0-or-later
//! The molecular viscosity the turbulence models see, where it varies from cell to cell.
//!
//! The momentum and energy equations take a viscosity that follows the temperature (the
//! material's laws, [`crate::properties`]), the shear rate (non-Newtonian laws,
//! [`crate::viscosity`]) or the density (gas mixtures and gases at varying temperature,
//! [`crate::density`]). The turbulence models used to take one number, the viscosity at the
//! reference state; they now take the kinematic viscosity ν = μ/ρ of every cell and of every
//! wall face ([`crate::turbulence::LocalNu`]): in their diffusion, in the arguments of their
//! blending and damping functions (500ν/(y²ω), the low-Reynolds-number terms, χ = ν̃/ν, the
//! transition correlations), in the wall treatment's friction velocity and y+, and in the
//! hybrid RANS–LES shielding functions.
//!
//! Where nothing varies the viscosity ([`Simple::local_molecular_viscosity`] is `None`) the
//! models get the scalar `nu` and do the same arithmetic as before, bit for bit.
//!
//! Which source sets the viscosity of a run, first match: a non-Newtonian law (ν of the cell,
//! constant density), a variable density (μ/ρ of the cell, with μ from the density model: its
//! viscosity law or the property laws), temperature-dependent properties (μ(T)/ρ_ref).

use crate::simple::Simple;
use crate::turbulence::LocalNu;

impl Simple {
    /// The kinematic molecular viscosity μ/ρ in every cell and on every boundary face, m²/s,
    /// where it varies; `None` where the viscosity is the same everywhere.
    pub fn local_molecular_viscosity(&self) -> Option<LocalNu> {
        if self.turbulence_reference_viscosity {
            return None;
        }
        let m = &self.m;
        let ni = m.n_internal();
        let nu = self.settings.nu;
        let (cells, boundary): (Vec<f64>, Vec<f64>) = if let Some(v) = &self.laminar_viscosity {
            (v.nu.clone(), v.nu_face[ni..].to_vec())
        } else if let Some(d) = &self.density {
            let nu_of = |mu: &f64, r: &f64| mu / r;
            (d.mu.iter().zip(&d.cells).map(|(a, b)| nu_of(a, b)).collect(), d.mu_boundary.iter().zip(&d.boundary).map(|(a, b)| nu_of(a, b)).collect())
        } else {
            let p = self.properties.as_ref().filter(|p| p.varies_viscosity())?;
            p.kinematic_viscosity(m)
        };
        // a value that is not a viscosity (a field not yet worked out) takes the reference
        let ok = |v: f64| if v.is_finite() && v > 0.0 { v } else { nu };
        Some(LocalNu { cells: cells.into_iter().map(ok).collect(), boundary: boundary.into_iter().map(ok).collect() })
    }

    /// Hand the turbulence model the viscosity as it stands now ([`Simple::local_molecular_viscosity`]).
    pub fn sync_turbulence_viscosity(&mut self) {
        if self.turbulence.is_none() {
            return;
        }
        let local = self.local_molecular_viscosity();
        if let Some(t) = self.turbulence.as_mut() {
            t.set_local_nu(local);
        }
    }
}

/// The kinematic viscosity (m²/s) of the fluid coming in at inlet `b` at `speed` m/s through a
/// patch of equivalent diameter `diameter` m, for sizing the inlet's turbulence from its
/// ν_t/ν ratio:
///
/// * a viscosity that follows the temperature (the material's laws, [`crate::properties`]):
///   μ(T)/ρ at the temperature of the inlet's thermal condition, when it gives one;
/// * a non-Newtonian fluid: the Metzner & Reed (1955) viscosity of the law at the nominal wall
///   shear rate 8V/D of a pipe of the inlet's diameter ([`fluidcraft_case::rheology::NonNewtonian::metzner_reed_viscosity`]);
/// * otherwise the reference viscosity `reference.nu()`.
///
/// `original` is the material as the case has it, `reference` the material with its values at
/// the reference temperature ([`crate::properties::reference_material`]).
pub fn inlet_viscosity(
    phys: &fluidcraft_case::setup::Continuum,
    original: &fluidcraft_case::setup::Material,
    reference: &fluidcraft_case::setup::Material,
    b: &fluidcraft_case::setup::Boundary,
    speed: f64,
    diameter: f64,
) -> f64 {
    if let Some(nn) = &reference.non_newtonian {
        return nn.metzner_reed_viscosity(speed.abs(), diameter).map_or_else(|| reference.nu(), |mu| mu / reference.density);
    }
    if let Some(fluidcraft_case::thermal::ThermalBc::Temperature { value }) = b.thermal {
        if let Some(mu) = crate::properties::viscosity_at(phys, original, value) {
            return mu / reference.density;
        }
    }
    reference.nu()
}
