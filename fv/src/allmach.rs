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
//!   the kinematic pressure p and the viscous heating Φ_v = μ (2 S:S − ⅔ (∇·u)²) of the laminar
//!   viscosity (the turbulent dissipation is not added). It is the enthalpy equation of a
//!   calorically perfect gas, exact for smooth flow; across a shock it is not conservative
//!   (step 2 of the all-Mach solver moves to a conservative form).
//! * **Stress.** The viscous force of the Navier–Stokes equations is ∇·(μ [∇u + (∇u)ᵀ −
//!   ⅔ (∇·u) I]); the momentum matrix holds μ ∇u, and the rest, ∇·(μ [(∇u)ᵀ − ⅔ (∇·u) I]), is
//!   an explicit source from the cell gradients (inner faces only: it vanishes at walls and
//!   leaves the open boundaries traction-free).
//! * **Conduction** follows the viscosity's law of the temperature, k = μ(T) c_p/Pr
//!   ([`crate::scalar`]).
//!
//! The solver for the pressure and the density is in [`crate::density`] (the compressibility
//! terms of the pressure equation) and [`crate::simple`].

use crate::density::{Compressible, Law, Temperature};
use crate::grad;
use crate::simple::Simple;
use crate::V3;

impl Simple {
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
    /// per unit volume and time in every cell (K/s): (∂p/∂t + u·∇p)/c_p + Φ_v/(ρ_ref c_p), with
    /// the viscous heating Φ_v = μ (2 S:S − ⅔ (∇·u)²) from the latest velocities and ∂p/∂t from
    /// the time scheme of the run (zero in a steady run).
    pub(crate) fn set_energy_source(&mut self) {
        let Some(d) = &self.density else { return };
        let Some(gas) = d.compressible else { return };
        let Law::IdealGas { temperature: Temperature::Scalar(ti), .. } = &d.law else { return };
        let ti = *ti;
        let n = self.m.n_cells();
        let g = self.velocity_gradients();
        let gp = grad::least_squares(&self.m, &self.p);
        let ddt = self.transient.as_ref().and_then(|t| {
            let old = self.p.old.as_ref()?;
            let (c0, c1, c2) = crate::ops::ddt_coefficients(t.scheme, self.p.old_old.is_some());
            Some((t.dt, c0, c1, c2, old.clone(), self.p.old_old.clone()))
        });
        let mu = &d.mu;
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
                let div = grad_u(0, 0) + grad_u(1, 1) + grad_u(2, 2);
                // μ is over ρ_ref here (kinematic): Φ_v/(ρ_ref c_p) = (μ/ρ_ref)(…)/c_p
                let heating = mu[c] * (2.0 * ss - 2.0 / 3.0 * div * div);
                let u = [self.u[0].cells[c], self.u[1].cells[c], self.u[2].cells[c]];
                let dpdt = match &ddt {
                    Some((dt, c0, c1, c2, old, old_old)) => (c0 * self.p.cells[c] - c1 * old[c] + old_old.as_ref().map_or(0.0, |oo| c2 * oo[c])) / dt,
                    None => 0.0,
                };
                (dpdt + u[0] * gp[c][0] + u[1] * gp[c][1] + u[2] * gp[c][2] + heating) / gas.cp
            })
            .collect();
        self.scalars[ti].work_source = Some(cs);
        // a steady run: the pseudo-time of the density's response to the pressure
        let pseudo = if self.transient.is_none() && gas.pseudo_cfl > 0.0 {
            let sf = self.m.mesh.face_areas();
            let vol = self.m.mesh.cell_volumes();
            let temp = &self.scalars[ti].field.cells;
            let psi = &self.density.as_ref().map_or(vec![], |d| d.psi.clone());
            (0..n)
                .map(|c| {
                    // the cell's size over the speed a sound wave crosses it at: V over half the
                    // area of its faces (the cell's length in one dimension)
                    let area: f64 = self.m.mesh.cell_faces(c).iter().map(|&f| (sf[f][0] * sf[f][0] + sf[f][1] * sf[f][1] + sf[f][2] * sf[f][2]).sqrt()).sum::<f64>() * 0.5;
                    let r_gas = 1.0 / (psi[c] * temp[c]);
                    let sound = (gas.cp / (gas.cp - r_gas) / psi[c]).sqrt();
                    let speed = (self.u[0].cells[c].powi(2) + self.u[1].cells[c].powi(2) + self.u[2].cells[c].powi(2)).sqrt();
                    (speed + sound) * area / (vol[c] * gas.pseudo_cfl)
                })
                .collect()
        } else {
            vec![]
        };
        if let Some(d) = self.density.as_mut() {
            d.pseudo_rate = pseudo;
        }
    }

    /// The explicit part of the viscous force that the dilatation brings, ∇·(ν_f [(∇u)ᵀ −
    /// ⅔ (∇·u) I]) with ν_f = μ_f/ρ_ref, in every cell (m/s² times the cell's volume is the
    /// force per unit ρ_ref; this returns the force per unit volume over ρ_ref): the inner
    /// faces' sum of ν_f [(∇u)_f·S − ⅔ tr(∇u)_f S]/V with the face gradient the weighted mean of
    /// the cells'. None unless the gas is compressible.
    pub(crate) fn dilatation_stress(&self, g: &[Vec<V3>]) -> Option<Vec<V3>> {
        let d = self.density.as_ref().filter(|d| d.compressible.is_some())?;
        let m = &self.m;
        let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
        let sf = m.mesh.face_areas();
        let vol = m.mesh.cell_volumes();
        let mu_f = crate::ops::interpolate(m, &d.mu);
        let mut force = vec![[0.0; 3]; m.n_cells()];
        for f in 0..m.n_internal() {
            let (o, n) = (own[f], nb[f]);
            let w = m.weight[f];
            // gf[i][j] = ∂u_i/∂x_j at the face
            let gf = |i: usize, j: usize| w * g[i][o][j] + (1.0 - w) * g[i][n][j];
            let s = sf[f];
            let div = gf(0, 0) + gf(1, 1) + gf(2, 2);
            let mut t = [0.0; 3];
            for (i, ti) in t.iter_mut().enumerate() {
                // Σ_j ∂_i u_j S_j − ⅔ (∇·u) S_i
                let tr: f64 = (0..3).map(|j| gf(j, i) * s[j]).sum();
                *ti = mu_f[f] * (tr - 2.0 / 3.0 * div * s[i]);
            }
            for i in 0..3 {
                force[o][i] += t[i];
                force[n][i] -= t[i];
            }
        }
        for (c, fc) in force.iter_mut().enumerate() {
            for v in fc.iter_mut() {
                *v /= vol[c];
            }
        }
        Some(force)
    }
}
