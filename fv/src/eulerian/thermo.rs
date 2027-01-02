// SPDX-License-Identifier: AGPL-3.0-or-later
//! Heat between the phases and gas that expands, for the Eulerian two-fluid model.
//!
//! **Heat.** Each phase has a temperature, T_c and T_d. In the form "α ρ c_p DT/Dt" (constant
//! specific heats; no pressure work or viscous heating):
//!
//! ```text
//! α_c ρ_c c_pc DT_c/Dt = ∇·(α_c (k_c + ρ_c c_pc ν_t/Pr_t) ∇T_c) − Q
//! α_d ρ_d c_pd DT_d/Dt = ∇·(α_d ρ_d c_pd ν_t,d/Pr_t ∇T_d)        + Q
//! Q = h a_i (T_c − T_d),  a_i = 6 α_d / d,  h = Nu k_c / d,  Nu = 2 + 0.6 Re^½ Pr^⅓
//! ```
//!
//! (Ranz & Marshall 1952, *Evaporation from drops*, Chem. Eng. Prog. 48(3) 141–146 and 48(4)
//! 173–180; Ishii & Hibiki 2011, *Thermo-Fluid Dynamics of Two-Phase Flow*, ch. 9 and 13). Each
//! time step: convection with the phases' volume fluxes of the volume-fraction transport
//! (implicit upwind, in the form that keeps Σ α T conservative) and conduction; then the exchange
//! Q is integrated over the step exactly in each cell: the heat-capacity-weighted mean of the two
//! temperatures stays, and their difference decays as exp(−Δt/τ), 1/τ = h a_i (1/C_c + 1/C_d),
//! C_k = α_k ρ_k c_pk. Uniform fields therefore relax with the exact time constant for any time
//! step. Walls give the continuous phase a temperature, a heat flux or a convection condition; an
//! inlet gives each phase its own temperature.
//!
//! **Expanding gas.** The dispersed gas is an ideal gas, ρ_d = p M/(R T_d) with the absolute
//! pressure p = p_ref + the static (gauge) pressure; its mass α_d ρ_d is the conserved quantity:
//!
//! ```text
//! ∂(α_d ρ_d)/∂t + ∇·(α_d ρ_d u_d) = 0
//! ```
//!
//! transported with the dispersed volume flux times the donor cell's density; the volume fraction
//! follows as α_d = (α_d ρ_d)/ρ_d(p, T). The liquid is incompressible, so what the gas gains in
//! volume the mixture's volume flux must carry away: ∇·(α_c u_c + α_d u_d) = S with
//! S = ∂α_d/∂t + ∇·(α_d u_d) taken from the step just made (the pressure equation's source).
//! A bubble's diameter follows the density, d = d_ref (ρ_ref/ρ)^{1/3}, class by class with the
//! population balance.
//!
//! Written from the references cited, not from any CFD code.

use super::{PatchBc, TwoFluid, ALPHA_MIN};
use crate::matrix::LduMatrix;
use crate::solve::{self, Controls};
use crate::FvMesh;
use fluidcraft_case::eulerian::Pair;
use fluidcraft_case::eulerian_pop::HeatTransfer;
/// Universal gas constant, J/(mol·K).
const R_UNIVERSAL: f64 = 8.314_462_618_153_24;
use fluidcraft_mesh::geom::{dot, norm, sub};

/// What a patch does with the temperatures.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum ThermalPatch {
    /// No heat through it; what flows through carries the cell's temperature.
    Adiabatic,
    /// A wall at temperature T_w, K (the continuous phase).
    Temperature(f64),
    /// A wall giving the continuous phase a heat flux, W/m² (into the fluid).
    Flux(f64),
    /// A wall with convection to surroundings at `ambient` K through h W/(m²·K).
    Convection { htc: f64, ambient: f64 },
    /// An inlet: the temperature of each phase coming in, K.
    Inlet { tc: f64, td: f64 },
}

/// Heat settings as the solver takes them.
#[derive(Clone, Debug)]
pub struct HeatSettings {
    pub model: HeatTransfer,
    /// Continuous phase: specific heat J/(kg·K), conductivity W/(m·K).
    pub cp_c: f64,
    pub k_c: f64,
    /// Dispersed phase: specific heat and conductivity.
    pub cp_d: f64,
    pub k_d: f64,
    pub prandtl_t: f64,
    /// Temperature at the start of each phase, K.
    pub t_c0: f64,
    pub t_d0: f64,
    /// One entry per patch.
    pub patches: Vec<ThermalPatch>,
}

/// Gas expansion settings.
#[derive(Clone, Copy, Debug)]
pub struct GasSettings {
    /// kg/mol
    pub molar_mass: f64,
    /// Absolute pressure of gauge zero, Pa.
    pub p_ref: f64,
    /// Temperature of the gas when there is no heat equation, K.
    pub temperature: f64,
}

pub struct HeatState {
    pub s: HeatSettings,
    pub tc: Vec<f64>,
    pub td: Vec<f64>,
    /// Heat from the continuous to the dispersed phase of each cell over the last step, W/m³.
    pub q: Vec<f64>,
}

pub struct GasState {
    pub s: GasSettings,
    /// Gas density of each cell, kg/m³.
    pub rho: Vec<f64>,
    /// Gas mass per volume of mixture α_d ρ_d, kg/m³.
    pub mass: Vec<f64>,
    /// ∂α_d/∂t + ∇·(α_d u_d) of the last step: the mixture volume flux's divergence, 1/s.
    pub dilatation: Vec<f64>,
    /// The pressure the density was taken at (the solver's p) and the compressibility α_d/p_abs
    /// of each cell, 1/Pa: the pressure equation's implicit part of the gas's response to the
    /// pressure change of the correction (without it the lag makes pressure waves unstable).
    pub p_used: Vec<f64>,
    pub compress: Vec<f64>,
    /// Gas mass in the domain at the start and what crossed the boundaries since, kg.
    pub mass0: f64,
    pub mass_in: f64,
    pub mass_out: f64,
    pub started: bool,
}

impl HeatState {
    pub fn new(s: HeatSettings, n: usize) -> HeatState {
        HeatState { tc: vec![s.t_c0; n], td: vec![s.t_d0; n], q: vec![0.0; n], s }
    }
}

impl GasState {
    pub fn new(s: GasSettings, n: usize) -> GasState {
        GasState {
            s,
            rho: vec![0.0; n],
            mass: vec![0.0; n],
            dilatation: vec![0.0; n],
            p_used: vec![],
            compress: vec![0.0; n],
            mass0: 0.0,
            mass_in: 0.0,
            mass_out: 0.0,
            started: false,
        }
    }
}

/// The density of the expanding gas that passes boundary face `f`: that of the cell, at the inlet's own temperature where one is
/// given.
fn gas_density_through(m: &FvMesh, bcs: &[PatchBc], gas: &GasState, heat: Option<&HeatState>, f: usize) -> f64 {
    let (p, patch) = (m.mesh.owner()[f], m.face_patch[f - m.n_internal()]);
    match (&bcs[patch], heat) {
        (PatchBc::Inlet { .. }, Some(hs)) => match hs.s.patches[patch] {
            ThermalPatch::Inlet { td, .. } => gas.rho[p] * hs.td[p] / td,
            _ => gas.rho[p],
        },
        _ => gas.rho[p],
    }
}

/// Carry the gas's mass with the dispersed volume flux `g` over `h` s (donor cell's density). Public (and hidden) so that the tests of the device solver can
/// run this stage alone from a state.
#[doc(hidden)]
pub fn gas_advect(m: &FvMesh, bcs: &[PatchBc], gas: &mut GasState, heat: Option<&HeatState>, g: &[f64], h: f64) {
    let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
    let ni = m.n_internal();
    let vol = m.mesh.cell_volumes();
    let mut change = vec![0.0; m.n_cells()];
    let (mut din, mut dout) = (0.0, 0.0);
    for f in 0..m.mesh.n_faces() {
        if g[f] == 0.0 {
            continue;
        }
        let p = own[f];
        if f < ni {
            let donor = if g[f] >= 0.0 { p } else { nb[f] };
            let mf = g[f] * gas.rho[donor];
            change[p] -= mf;
            change[nb[f]] += mf;
        } else {
            let mf = g[f] * gas_density_through(m, bcs, gas, heat, f);
            change[p] -= mf;
            if mf >= 0.0 {
                dout += mf * h;
            } else {
                din -= mf * h;
            }
        }
    }
    for c in 0..change.len() {
        gas.mass[c] = (gas.mass[c] + h * change[c] / vol[c]).max(0.0);
    }
    gas.mass_in += din;
    gas.mass_out += dout;
}

impl TwoFluid {
    /// Temperature of the dispersed phase in cell `c`.
    pub(crate) fn td_at(&self, c: usize) -> f64 {
        match (&self.heat, &self.gas) {
            (Some(h), _) => h.td[c],
            (None, Some(g)) => g.s.temperature,
            _ => 0.0,
        }
    }

    /// The phase pair of cell `c`: the diameter (Sauter mean of the size classes, following the
    /// gas's density) and the dispersed density of the cell. The pair of the settings where
    /// neither the population balance nor gas expansion is on.
    #[doc(hidden)]
    pub fn pair_at(&self, c: usize) -> Pair {
        let mut p = self.settings.pair;
        if self.pop.is_none() && !self.gas.as_ref().is_some_and(|g| g.started) {
            return p;
        }
        let gas = self.gas.as_ref().filter(|g| g.started);
        let scale = gas.map_or(1.0, |g| p.rho_d / g.rho[c]);
        if let Some(g) = gas {
            p.rho_d = g.rho[c];
        }
        p.diameter = match &self.pop {
            Some(pop) => pop.d32_ref[c] * scale.cbrt(),
            None => p.diameter * scale.cbrt(),
        };
        p
    }

    /// The density of the dispersed phase that passes boundary face `f`, kg/m³.
    pub(crate) fn dispersed_density_through(&self, f: usize) -> f64 {
        match self.gas.as_ref().filter(|g| g.started) {
            Some(g) => gas_density_through(&self.m, &self.bcs, g, self.heat.as_ref(), f),
            None => self.settings.pair.rho_d,
        }
    }

    fn gas_density(&self, p_abs: f64, t: f64) -> f64 {
        let g = &self.gas.as_ref().expect("gas").s;
        p_abs * g.molar_mass / (R_UNIVERSAL * t)
    }

    /// Start the gas's mass from the first (hydrostatic) pressure. Public (and hidden) so that the tests of the device solver can run this stage alone from
    /// a state.
    #[doc(hidden)]
    pub fn init_gas(&mut self) {
        if self.gas.as_ref().is_none_or(|g| g.started) {
            return;
        }
        let ps = self.static_pressure();
        let p_ref = self.gas.as_ref().expect("gas").s.p_ref;
        let rho: Vec<f64> = (0..ps.len()).map(|c| self.gas_density(p_ref + ps[c], self.td_at(c))).collect();
        let vol = self.m.mesh.cell_volumes();
        let g = self.gas.as_mut().expect("gas");
        g.mass = self.alpha.iter().zip(&rho).map(|(a, r)| a * r).collect();
        g.mass0 = g.mass.iter().zip(vol).map(|(m, v)| m * v).sum();
        g.rho = rho;
        g.started = true;
    }

    /// After the transport: the gas density from the present pressure and temperature, the
    /// volume fraction from the mass, and the dilatation the pressure equation carries. Public
    /// (and hidden) so that the tests of the device solver can run this stage alone from a state.
    #[doc(hidden)]
    pub fn gas_update(&mut self, alpha_old: &[f64], dt: f64) {
        let ps = self.static_pressure();
        let p_ref = self.gas.as_ref().expect("gas").s.p_ref;
        let rho: Vec<f64> = (0..ps.len()).map(|c| self.gas_density(p_ref + ps[c], self.td_at(c))).collect();
        let m = &self.m;
        let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
        let ni = m.n_internal();
        let vol = m.mesh.cell_volumes();
        let mut div = vec![0.0; m.n_cells()];
        for f in 0..m.mesh.n_faces() {
            div[own[f]] += self.gd[f];
            if f < ni {
                div[nb[f]] -= self.gd[f];
            }
        }
        let gas = self.gas.as_mut().expect("gas");
        for c in 0..rho.len() {
            let a = (gas.mass[c] / rho[c]).clamp(0.0, 1.0 - 1e-9);
            gas.dilatation[c] = (a - alpha_old[c]) / dt + div[c] / vol[c];
            gas.compress[c] = a / (p_ref + ps[c]);
            self.alpha[c] = a;
        }
        gas.p_used = self.p.cells.clone();
        gas.rho = rho;
    }

    /// Dispersed-phase gas mass in the domain, kg.
    pub fn gas_mass(&self) -> Option<f64> {
        let g = self.gas.as_ref()?;
        Some(g.mass.iter().zip(self.m.mesh.cell_volumes()).map(|(m, v)| m * v).sum())
    }

    /// How far the gas's mass is from the start plus what the boundaries carried, kg.
    pub fn gas_mass_imbalance(&self) -> Option<f64> {
        let g = self.gas.as_ref()?;
        Some(self.gas_mass()? - (g.mass0 + g.mass_in - g.mass_out))
    }

    /// Heat transfer coefficient times area density H = h a_i of each cell, W/(m³·K).
    fn interphase_coefficient(&self, hs: &HeatState) -> Vec<f64> {
        let pr = &self.settings.pair;
        (0..self.m.n_cells())
            .map(|c| {
                let p = self.pair_at(c);
                let ur = norm(sub(self.ud_at(c), self.uc_at(c)));
                let re = p.reynolds(ur);
                let prandtl = pr.mu_c * hs.s.cp_c / hs.s.k_c;
                let nu = hs.s.model.nusselt(re, prandtl);
                let d = p.diameter;
                nu * hs.s.k_c / d * 6.0 * self.alpha[c] / d
            })
            .collect()
    }

    /// One time step of the temperatures: convection and conduction of each phase, then the
    /// exchange between them. `alpha_old` is the dispersed fraction before the transport. Public
    /// (and hidden) so that the tests of the device solver can run this stage alone from a state.
    #[doc(hidden)]
    pub fn heat_step(&mut self, dt: f64, alpha_old: &[f64]) {
        let Some(mut hs) = self.heat.take() else { return };
        let m = &self.m;
        let n = m.n_cells();
        let nf = m.mesh.n_faces();
        let ni = m.n_internal();
        let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
        let sf = m.mesh.face_areas();
        let vol = m.mesh.cell_volumes();
        let pr = self.settings.pair;
        let nu_c = pr.mu_c / pr.rho_c;
        let nut: Vec<f64> = self.turbulence.as_ref().map_or_else(|| vec![0.0; n], |t| t.nut().to_vec());
        let rcp_c = pr.rho_c * hs.s.cp_c;
        let rcp_d: Vec<f64> = (0..n).map(|c| self.pair_at(c).rho_d * hs.s.cp_d).collect();
        let coef: Vec<f64> = (0..nf).map(|f| dot(sf[f], sf[f]) / crate::ops::diffusion_ds(m.delta[f], sf[f])).collect();
        let lerp = |f: usize, v: &[f64]| m.weight[f] * v[own[f]] + (1.0 - m.weight[f]) * v[nb[f]];
        for phase in 0..2 {
            let cont = phase == 0;
            let flux = if cont { &self.gc } else { &self.gd };
            let (t_old, a_new, a_old): (Vec<f64>, Vec<f64>, Vec<f64>) = if cont {
                (hs.tc.clone(), self.alpha.iter().map(|a| 1.0 - a).collect(), alpha_old.iter().map(|a| 1.0 - a).collect())
            } else {
                (hs.td.clone(), self.alpha.clone(), alpha_old.to_vec())
            };
            // diffusivity per unit heat capacity of each cell's phase: (k + ρ c_p ν_t/Pr_t)/(ρ c_p)
            let diff: Vec<f64> = (0..n)
                .map(|c| {
                    if cont {
                        hs.s.k_c / rcp_c + nut[c] / hs.s.prandtl_t
                    } else if self.settings.dispersed_turbulent {
                        nut[c] / hs.s.prandtl_t
                    } else {
                        0.0
                    }
                })
                .collect();
            let mut a = LduMatrix::zeros(m);
            for c in 0..n {
                a.diag[c] += a_new[c].max(ALPHA_MIN) * vol[c] / dt;
                a.source[c] += a_old[c].max(ALPHA_MIN) * vol[c] / dt * t_old[c];
            }
            for f in 0..nf {
                let p = own[f];
                let g = flux[f];
                if f < ni {
                    let q = nb[f];
                    if g >= 0.0 {
                        a.diag[p] += g;
                        a.lower[f] -= g;
                    } else {
                        a.diag[q] -= g;
                        a.upper[f] += g;
                    }
                    let af = if cont { 1.0 - self.face_alpha(f) } else { self.face_alpha(f) };
                    let d = af * lerp(f, &diff) * coef[f];
                    if d > 0.0 {
                        a.diag[p] += d;
                        a.diag[q] += d;
                        a.upper[f] -= d;
                        a.lower[f] -= d;
                    }
                    continue;
                }
                let b = f - ni;
                let patch = m.face_patch[b];
                if matches!(self.bcs[patch], PatchBc::Empty) {
                    continue;
                }
                let th = hs.s.patches[patch];
                match th {
                    ThermalPatch::Inlet { tc, td } if g < 0.0 => a.source[p] -= g * if cont { tc } else { td },
                    _ => a.diag[p] += g,
                }
                if cont && matches!(self.bcs[patch], PatchBc::Wall) {
                    let af = 1.0 - self.alpha[p];
                    let area = norm(sf[f]);
                    // the wall's effective conductivity: laminar plus the wall function's eddy part
                    let nuw = self.turbulence.as_ref().map_or(nu_c, |t| t.wall_nu(b, nu_c));
                    let kw = hs.s.k_c + rcp_c * (nuw - nu_c).max(0.0) / hs.s.prandtl_t;
                    let cond = af * kw * coef[f] / rcp_c;
                    match th {
                        ThermalPatch::Temperature(tw) => {
                            a.diag[p] += cond;
                            a.source[p] += cond * tw;
                        }
                        ThermalPatch::Flux(q) => a.source[p] += q * area / rcp_c,
                        ThermalPatch::Convection { htc, ambient } => {
                            let g_eff = 1.0 / (1.0 / (htc * area) + 1.0 / (af * kw * coef[f]).max(1e-300));
                            a.diag[p] += g_eff / rcp_c;
                            a.source[p] += g_eff / rcp_c * ambient;
                        }
                        _ => {}
                    }
                }
            }
            let t = if cont { &mut hs.tc } else { &mut hs.td };
            solve::solve(&a, m, t, &Controls { tolerance: 1e-12, rel_tol: 0.0, max_iter: 1000 });
        }
        // the exchange, exactly over the step
        let h_coef = self.interphase_coefficient(&hs);
        for c in 0..n {
            let ad = self.alpha[c];
            if ad <= 0.0 {
                hs.td[c] = hs.tc[c];
                hs.q[c] = 0.0;
                continue;
            }
            let cc = (1.0 - ad) * rcp_c;
            let cd = ad * rcp_d[c];
            let before = hs.td[c];
            let mean = (cc * hs.tc[c] + cd * before) / (cc + cd);
            let dtemp = (before - hs.tc[c]) * (-dt * h_coef[c] * (1.0 / cc + 1.0 / cd)).exp();
            hs.tc[c] = mean - cd / (cc + cd) * dtemp;
            hs.td[c] = mean + cc / (cc + cd) * dtemp;
            hs.q[c] = cd * (hs.td[c] - before) / dt;
        }
        self.heat = Some(hs);
    }
}
