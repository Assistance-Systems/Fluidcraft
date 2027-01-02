// SPDX-License-Identifier: AGPL-3.0-or-later
//! The pressure-based solver for a compressible gas, Mach 0 to about 0.8 (the module
//! [`crate::density`] holds the equation of state and the pressure equation's terms; this one
//! the rest of the gas's physics).
//!
//! The solver stays the SIMPLEC solver of [`crate::simple`]: momentum, pressure correction,
//! temperature. What a gas adds (step 1 of the all-Mach solver, no shocks):
//!
//! * **Energy.** The temperature equation r DT/Dt = ∇·((k/(ρ_ref c_p) + r ν_t/Pr_t) ∇T) +
//!   (∂p/∂t + u·∇p)/c_p + Φ_v/(ρ_ref c_p) in the static temperature, with the pressure work of
//!   the kinematic pressure p and the viscous heating Φ = μ_eff (2 S:S − ⅔ (∇·u)²) of the effective
//!   viscosity μ_eff = μ + μ_t (the work of the Reynolds stress that the eddy viscosity stands for
//!   heats the gas, as the work of the molecular stress does: with the molecular viscosity alone a
//!   turbulent boundary layer recovers half the temperature rise of friction). It is the enthalpy
//!   equation of a calorically perfect gas, exact for smooth flow; across a shock it is not
//!   conservative (step 2 of the all-Mach solver moves to a conservative form).
//! * **Stress.** The viscous force of the Navier–Stokes equations is ∇·(μ [∇u + (∇u)ᵀ −
//!   ⅔ (∇·u) I]); the momentum matrix holds μ ∇u, and the rest, ∇·(μ [(∇u)ᵀ − ⅔ θ I]) =
//!   ∇μ·(∇u) + (μ/3) ∇θ − ⅔ θ ∇μ with the dilatation θ = ∇·u, is an explicit source. The
//!   dilatation comes from the volume fluxes of the cell ([`Simple::dilatation`]), not from the
//!   trace of the velocity gradient, so that a gas that stays incompressible has no part of it
//!   left, on any mesh.
//! * **Conduction** follows the viscosity's law of the temperature, k = μ(T) c_p/Pr
//!   ([`crate::scalar`]).
//!
//! The solver for the pressure and the density is in [`crate::density`] (the compressibility
//! terms of the pressure equation) and [`crate::simple`].

pub mod case;

use crate::density::{Compressible, Law, Temperature};
use crate::grad;
use crate::ops;
use crate::simple::Simple;
use crate::turbulence::TurbBc;
use crate::V3;
use fluidcraft_case::checkpoint::{CheckpointError, Reader};

impl Simple {
    /// Read the density's state ([`VariableDensity::save`](crate::density::VariableDensity::save), under "density")
    /// after the pressure, the temperature, the gases and the fluxes were read. A file without it (an older one):
    /// the density follows from them, and the next step is a first one. Nothing for a run of constant density.
    pub(crate) fn load_density(&mut self, r: &Reader) -> Result<(), CheckpointError> {
        let Some(d) = self.density.as_mut() else { return Ok(()) };
        if d.compressible.is_some() {
            d.set_pressure(&self.p);
        }
        d.update(&self.m, &self.scalars, 1.0);
        d.reset_mass_flux(&self.flux);
        self.set_energy_source();
        self.density.as_mut().expect("the density").load(&self.m, r, "density")?;
        Ok(())
    }

    /// Make the gas of the variable density ([`Simple::enable_variable_density`], an ideal gas
    /// whose temperature is a transported scalar) compressible: its density follows the
    /// pressure as well, the pressure equation gets the density's response, and the temperature
    /// the pressure work and the viscous heating. The pressure level is the reference pressure
    /// of the law (P = P_ref + ρ_ref p). Mass fluxes are corrected with the pressure the equation gives; the pressure itself is relaxed as in the incompressible solver.
    pub fn enable_compressible(&mut self, c: Compressible) -> Result<(), String> {
        if !(c.cp.is_finite() && c.cp > 0.0 && c.prandtl.is_finite() && c.prandtl > 0.0) {
            return Err("compressible gas: the specific heat and the Prandtl number must be above zero".into());
        }
        let Some(d) = self.density.as_mut() else {
            return Err("compressible gas: switch on the variable density with an ideal gas first".into());
        };
        match &d.law {
            Law::IdealGas { temperature: Temperature::Scalar(_), .. } => {}
            _ => return Err("compressible gas: the density law must be an ideal gas whose temperature is solved".into()),
        }
        d.compressible = Some(c);
        d.set_pressure(&self.p);
        d.update(&self.m, &self.scalars, 1.0);
        d.reset_mass_flux(&self.flux);
        self.set_energy_source();
        Ok(())
    }

    /// The gradients ∂u_i/∂x_j of the velocity in every cell, `g[i][c][j]`.
    pub(crate) fn velocity_gradients(&self) -> Vec<Vec<V3>> {
        (0..3).map(|i| crate::periodic::velocity_gradient(&self.m, &self.u, i)).collect()
    }

    /// Set the pressure work and the viscous heating of the temperature of a compressible gas,
    /// per unit volume and time in every cell (K/s): (∂p/∂t + u·∇p)/c_p + Φ/(ρ_ref c_p), with the
    /// viscous heating Φ = (μ + μ_t) (2 S:S − ⅔ (∇·u)²) from the latest velocities and the
    /// turbulence model's eddy viscosity (none without a model) and ∂p/∂t from the time scheme
    /// of the run (zero in a steady run).
    pub(crate) fn set_energy_source(&mut self) {
        let Some(d) = &self.density else { return };
        let Some(gas) = d.compressible else { return };
        let Law::IdealGas { temperature: Temperature::Scalar(ti), .. } = &d.law else { return };
        let ti = *ti;
        let n = self.m.n_cells();
        let g = self.velocity_gradients();
        let theta = self.dilatation();
        let mut gp = grad::least_squares(&self.m, &self.p);
        // What a body that holds the gas back takes from it comes back as heat: a gas leaves a filter as warm as it came to it.
        if let Some(resisted) = &self.resisted {
            let held = grad::least_squares_of_rises(&self.m, &self.p, resisted);
            gp.iter_mut().zip(&held).for_each(|(g, h)| (0..3).for_each(|i| g[i] -= h[i]));
        }
        let ddt = self.transient.as_ref().and_then(|t| {
            let old = self.p.old.as_ref()?;
            let (c0, c1, c2) = crate::ops::ddt_coefficients(t.scheme, self.p.old_old.is_some());
            Some((t.dt, c0, c1, c2, old.clone(), self.p.old_old.clone()))
        });
        let mu = &d.mu;
        let nut = self.turbulence.as_ref().map(|t| t.nut());
        let cs: Vec<f64> = (0..n)
            .map(|c| {
                let grad_u = |i: usize, j: usize| g[i][c][j];
                let mut ss = 0.0;
                for i in 0..3 {
                    for j in 0..3 {
                        let s = 0.5 * (grad_u(i, j) + grad_u(j, i));
                        ss += s * s;
                    }
                }
                // μ is over ρ_ref here (kinematic): Φ/(ρ_ref c_p) = (μ_eff/ρ_ref)(…)/c_p
                // μ_t over ρ_ref is r ν_t
                let mu_eff = mu[c] + nut.map_or(0.0, |n| d.cells[c] * n[c]);
                let heating = mu_eff * (2.0 * ss - 2.0 / 3.0 * theta[c] * theta[c]);
                let u = [self.u[0].cells[c], self.u[1].cells[c], self.u[2].cells[c]];
                let dpdt = match &ddt {
                    Some((dt, c0, c1, c2, old, old_old)) => (c0 * self.p.cells[c] - c1 * old[c] + old_old.as_ref().map_or(0.0, |oo| c2 * oo[c])) / dt,
                    None => 0.0,
                };
                (dpdt + u[0] * gp[c][0] + u[1] * gp[c][1] + u[2] * gp[c][2] + heating) / gas.cp
            })
            .collect();
        self.scalars[ti].work_source = Some(cs);
    }

    /// Let the variable density take the latest pressure (a compressible gas's), temperature and composition, the cells relaxed by
    /// `alpha`. In a steady run of a compressible gas what comes in through the inlets goes only the share `follows` of the way there
    /// ([`INFLOW_FOLLOWS`](crate::density::INFLOW_FOLLOWS)).
    pub(crate) fn take_density(&mut self, alpha: f64, follows: f64) {
        let Some(d) = self.density.as_mut() else { return };
        let gas = d.compressible.is_some();
        let before = if gas && self.transient.is_none() { d.boundary.clone() } else { vec![] };
        if gas {
            d.set_pressure(&self.p);
        }
        d.update(&self.m, &self.scalars, alpha);
        let ni = self.m.n_internal();
        for (b, before) in before.iter().enumerate().filter(|(b, _)| matches!(self.kinds[self.m.face_patch[*b]], TurbBc::Inlet(_))) {
            let now = before + follows * (d.boundary[b] - before);
            d.boundary[b] = now;
            d.faces[ni + b] = now;
        }
    }

    /// The dilatation ∇·u of every cell (1/s), from the volume fluxes through its faces: Σ φ_f/V.
    /// The fluxes obey the continuity equation, so this is −(1/r) Dr/Dt of the gas, and it is zero
    /// (to the tolerance of the pressure equation) where the gas is incompressible. The trace of
    /// the cells' velocity gradient is not: it differs from the dilatation by the truncation error
    /// of the gradients, which on a coarse mesh is as large as the viscous force itself.
    pub(crate) fn dilatation(&self) -> Vec<f64> {
        let vol = self.m.mesh.cell_volumes();
        ops::divergence(&self.m, &self.flux).iter().zip(vol).map(|(d, v)| d / v).collect()
    }

    /// The explicit part of the viscous force that the dilatation brings, ∇·(μ [(∇u)ᵀ − ⅔ θ I])
    /// with the viscosity over ρ_ref (m²/s) and θ = ∇·u, in every cell (m/s²: the force per unit
    /// volume over ρ_ref). Since ∂_j(μ ∂_i u_j) = ∂_jμ ∂_i u_j + μ ∂_i θ it is
    ///
    /// ∂_jμ ∂_i u_j + (μ/3) ∂_i θ − ⅔ θ ∂_iμ,
    ///
    /// with θ from the fluxes ([`Simple::dilatation`]) and the gradients ∇θ and ∇μ of the cells
    /// (Green–Gauss, the boundary faces taking the cells' values: no force from the boundaries).
    /// It has no part left for a gas of constant viscosity that stays incompressible, whatever
    /// the mesh: the stress tensor of the same gas, taken face by face from the cells' velocity
    /// gradients, gave a force of 0.5 % of the drag on the cylinder of the DFG benchmark at a
    /// Mach number of 1e-3. None unless the gas is compressible.
    pub(crate) fn dilatation_stress(&self, g: &[Vec<V3>]) -> Option<Vec<V3>> {
        let d = self.density.as_ref().filter(|d| d.compressible.is_some())?;
        let theta = self.dilatation();
        let grad_theta = cell_gradients(&self.m, &theta);
        let grad_mu = cell_gradients(&self.m, &d.mu);
        Some(
            (0..self.m.n_cells())
                .map(|c| {
                    let mut force = [0.0; 3];
                    for (i, fi) in force.iter_mut().enumerate() {
                        // Σ_j ∂_jμ ∂_i u_j, with ∂_i u_j = g[j][c][i]
                        let transposed: f64 = (0..3).map(|j| grad_mu[c][j] * g[j][c][i]).sum();
                        *fi = transposed + d.mu[c] / 3.0 * grad_theta[c][i] - 2.0 / 3.0 * theta[c] * grad_mu[c][i];
                    }
                    force
                })
                .collect(),
        )
    }
}

/// The Green–Gauss gradient of a cell field, the boundary faces taking the value of their cell
/// (zero gradient there).
fn cell_gradients(m: &crate::FvMesh, v: &[f64]) -> Vec<V3> {
    let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
    let sf = m.mesh.face_areas();
    let vol = m.mesh.cell_volumes();
    let vf = ops::interpolate(m, v);
    let mut g = vec![[0.0; 3]; m.n_cells()];
    for f in 0..m.mesh.n_faces() {
        for i in 0..3 {
            g[own[f]][i] += vf[f] * sf[f][i];
        }
        if f < m.n_internal() {
            for i in 0..3 {
                g[nb[f]][i] -= vf[f] * sf[f][i];
            }
        }
    }
    for (c, gc) in g.iter_mut().enumerate() {
        for x in gc.iter_mut() {
            *x /= vol[c];
        }
    }
    g
}
