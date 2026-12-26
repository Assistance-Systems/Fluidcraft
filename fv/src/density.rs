// SPDX-License-Identifier: AGPL-3.0-or-later
//! Variable density at low Mach number in the pressure-based solver: the density follows the
//! temperature and the composition (an ideal-gas mixture at a fixed thermodynamic pressure, or
//! a polynomial of temperature for a liquid), but not the flow's own pressure changes.
//!
//! The equations, divided by a constant reference density ρ_ref (the surroundings' density, so
//! the solver's pressure stays a kinematic pressure and r = ρ/ρ_ref is the density ratio):
//!
//! ```text
//! ∂r/∂t + ∇·Φ = S_m                                      continuity, Φ = r u·S (mass flux / ρ_ref)
//! ∂(r u)/∂t + ∇·(Φ u) = −∇p + ∇·(μ_eff/ρ_ref ∇u) + (r − 1) g
//! ∂(r Y)/∂t + ∇·(Φ Y) = ∇·(r (D + ν_t/Sc_t) ∇Y) + S_Y      species (mass fractions)
//! ∂(r T)/∂t + ∇·(Φ T) = ∇·((k/(ρ_ref c_p) + r ν_t/Pr_t) ∇T) + q'''/(ρ_ref c_p)
//! ```
//!
//! with p the pressure minus the hydrostatic pressure of the reference density, over ρ_ref,
//! as in the Boussinesq path: (r − 1) g is the buoyancy, exactly, at any density ratio.
//!
//! SIMPLEC carries over with mass fluxes (Ferziger & Perić, *Computational Methods for Fluid
//! Dynamics*, 3rd ed., on pressure correction with variable density at low Mach number): the
//! momentum matrix holds the density (its time term r V/Δt and the mass fluxes), so its H/a and
//! the SIMPLEC coefficient rAt are those of ρu; the face mass flux is r_f (HbyA_f − rAt_f ∇p_f)·S,
//! and continuity gives the pressure equation
//!
//! ```text
//! ∇·(r_f rAt_f ∇p) = ∇·(r_f HbyA) + ∂r/∂t − S_m
//! ```
//!
//! with ∂r/∂t from the latest temperature and composition and no compressibility (∂ρ/∂p) term.
//! After the scalars are solved the density follows them (under-relaxed in steady runs).
//!
//! Buoyancy and pressure are balanced on the faces: the body force (r − 1) g enters the face
//! fluxes as (r_f − 1) g·S next to the pressure's face difference, and the cells feel the two
//! together, rebuilt from their face values (Mencinger & Žun, *On the finite volume
//! discretization of discontinuous body force field on collocated grid: Application to VOF
//! method*, J. Comput. Phys. 221, 2007). A layered fluid at rest then stays at rest; cell-centred
//! forces and gradients would leave a residue wherever the density jumps (a release, the edge
//! of a plume, a heavy-gas layer) that drives spurious velocities.
//!
//! Convection of momentum and scalars subtracts the value times the continuity error
//! (∂r/∂t + ∇·Φ − S_m), which is zero once the outer iterations have converged: the
//! conservative equations then become ρ Dφ/Dt, which keeps mass fractions between 0 and 1
//! while the iterations still carry a continuity error (the identity ∂(ρφ)/∂t + ∇·(ρuφ) =
//! ρ Dφ/Dt + φ (∂ρ/∂t + ∇·(ρu)), from the continuity equation).
//!
//! # Compressible gas (Mach 0 to about 0.8)
//!
//! With [`Compressible`] switched on the density also follows the pressure: with the absolute
//! pressure P = P_ref + ρ_ref p (P_ref is the law's pressure), r = r₀(T, Y) (1 + ρ_ref p / P_ref),
//! where r₀ is what the law gives at P_ref, and ψ = ∂r/∂p = r₀ ρ_ref / P_ref = 1/(R T) per unit of
//! the kinematic pressure. The continuity equation then holds the density's response to the
//! pressure in the pressure equation: a time term V ψ δp/Δt on the diagonal and, in the face mass
//! flux Φ_f = r_f F_f with F the face volume flux, the density correction ψ_up δp_up F*_f
//! (upwind, F* the flux of the current pressure). The matrix is no longer symmetric
//! ([`crate::solve::bicgstab`] solves it); in the limit M → 0 both terms are O(M²) of the
//! Laplacian and the solution is the low-Mach one. The energy equation of the temperature gets
//! the pressure work (∂p/∂t + u·∇p)/c_p and the viscous heating
//! (μ/(ρ_ref c_p)) (2 S:S − ⅔ (∇·u)²), and the momentum equation the stress terms
//! ∇·(μ [(∇u)ᵀ − ⅔ (∇·u) I]) that the dilatation brings ([`crate::simple::Simple`]).
//!
//! A steady run has no time term to hold the diagonal of the pressure equation when the flow is
//! fast, and the iteration then does not settle above about Mach 0.5 (a heated duct at Mach 0.6
//! blows up, a straight channel at Mach 0.5 on a fine mesh oscillates). The solver adds the term of
//! a pseudo-time step, V ψ (p − p*)/Δτ, to the diagonal, with Δτ the time a sound wave takes to cross
//! the cell over [`Compressible::pseudo_cfl`]; it vanishes at convergence (p = p*), so it changes
//! the way to the solution and not the solution.
//!
//! # Two fluids that keep their volume
//!
//! The density of the mixture model ([`crate::mixture`]) follows a fraction of volume, and neither
//! fluid is compressed. The pressure equation is then that of a constant density, for the volume
//! that passes the faces: ∇·(rAt_f ∇p) = ∇·HbyA − S, with S the volume that comes in
//! ([`VolumeBalance`]); the mass fluxes that momentum is carried by follow from the fractions.
//!
//! With `None` for the density (the default) none of this runs and the solver is the
//! constant-density one, bit for bit.

use crate::field::{Bc, ScalarField};
use crate::grad::solve3;
use crate::matrix::LduMatrix;
use crate::ops::{self, TimeScheme};
use crate::scalar::Transported;
use crate::{FvMesh, V3};
use fluidcraft_case::checkpoint::{CheckpointError, Reader, Writer};
use fluidcraft_case::species::{ideal_gas_density, wilke_viscosity, GasProperties};
use fluidcraft_mesh::geom::{dot, norm};

/// Where the temperature comes from.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Temperature {
    /// The transported scalar with this index, K.
    Scalar(usize),
    /// The same everywhere, K.
    Constant(f64),
}

/// The gas's compressibility, for flow where the density follows the pressure too (see the
/// module's section on compressible gas).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Compressible {
    /// Specific heat at constant pressure c_p, J/(kg K).
    pub cp: f64,
    /// Prandtl number of the laminar heat conduction, k = μ c_p / Pr.
    pub prandtl: f64,
    /// The acoustic Courant number of the pseudo-time term that a steady run adds to the density's
    /// response to the pressure (0: none). It makes the pressure equation diagonally dominant where
    /// the flow is fast, without changing the converged solution: see the module's section on a
    /// compressible gas. A transient run has the real time term instead.
    pub pseudo_cfl: f64,
}

impl Compressible {
    /// The acoustic Courant number of the pseudo-time term of a steady run
    /// ([`Compressible::pseudo_cfl`]) that [`Compressible::new`] gives: the runs of a heated duct and
    /// of a nozzle at Mach 0.5 to 0.8 settle from 5 to 20, and slower below that.
    pub const PSEUDO_CFL: f64 = 5.0;

    /// A gas of specific heat `cp` and laminar Prandtl number `prandtl`, with the default
    /// pseudo-time term.
    pub fn new(cp: f64, prandtl: f64) -> Compressible {
        Compressible { cp, prandtl, pseudo_cfl: Compressible::PSEUDO_CFL }
    }
}

/// One gas of a mixture.
#[derive(Clone, Debug, PartialEq)]
pub struct Gas {
    /// The transported scalar that holds its mass fraction; `None` for the carrier, which takes
    /// what the others leave (1 − Σ Y).
    pub scalar: Option<usize>,
    pub props: GasProperties,
}

/// How the density follows the transported scalars.
#[derive(Clone, Debug, PartialEq)]
pub enum Law {
    /// An ideal-gas mixture at the absolute pressure `pressure` (Pa): ρ = p M / (R_u T), with
    /// 1/M = Σ Y_k / M_k. A single gas is a mixture of its carrier alone.
    IdealGas { pressure: f64, temperature: Temperature, gases: Vec<Gas> },
    /// ρ = a₀ + a₁ T + a₂ T² + … (kg/m³), T the transported scalar `temperature` (K).
    Polynomial { temperature: usize, coefficients: Vec<f64> },
    /// A dispersed phase in a continuous fluid, the mixture model ([`crate::mixture`]):
    /// ρ = α ρ_d + (1 − α) ρ_c, with α the transported volume fraction `fraction` and the two
    /// densities of `slip`.
    Mixture { fraction: usize, slip: fluidcraft_case::mixture::Slip },
    /// The material's own law of the temperature ([`fluidcraft_case::property_law`]: a
    /// polynomial, a table, water's density of Kell 1975, …), T the transported scalar
    /// `temperature` (K) ([`crate::properties`]).
    Material { temperature: usize, material: Box<fluidcraft_case::setup::Material> },
}

/// How the laminar viscosity follows the scalars.
#[derive(Clone, Copy, Debug, PartialEq)]
#[allow(clippy::large_enum_variant)]
pub enum ViscosityLaw {
    /// The same everywhere, Pa·s.
    Constant(f64),
    /// A gas's law of the temperature (Sutherland or constant).
    Gas(fluidcraft_case::gas::Viscosity),
    /// The mixture's, by Wilke's rule from its gases (needs [`Law::IdealGas`]).
    Wilke,
    /// The mixture model's, from the dispersed fraction by the law of its settings (needs
    /// [`Law::Mixture`]; Ishii–Zuber or Krieger–Dougherty).
    Mixture,
    /// Set from outside, cell by cell: the temperature-dependent properties
    /// ([`crate::properties`]) write `mu` and `mu_boundary` themselves.
    Given,
}

impl Law {
    /// Temperature (K) at a point whose scalar values `value` gives.
    fn temperature(&self, value: &impl Fn(usize) -> f64) -> f64 {
        match self {
            Law::IdealGas { temperature: Temperature::Scalar(i), .. } | Law::Polynomial { temperature: i, .. } | Law::Material { temperature: i, .. } => value(*i).max(1.0),
            Law::IdealGas { temperature: Temperature::Constant(t), .. } => *t,
            // (the mixture model carries no heat)
            Law::Mixture { .. } => fluidcraft_case::species::STANDARD_TEMPERATURE,
        }
    }

    /// Mass fractions of the gases (the carrier's from the others), clipped to [0, 1].
    fn mass_fractions(gases: &[Gas], value: &impl Fn(usize) -> f64) -> Vec<f64> {
        let mut y: Vec<f64> = gases.iter().map(|g| g.scalar.map_or(0.0, |i| value(i).clamp(0.0, 1.0))).collect();
        let rest = (1.0 - y.iter().sum::<f64>()).max(0.0);
        for (g, yk) in gases.iter().zip(y.iter_mut()) {
            if g.scalar.is_none() {
                *yk = rest;
            }
        }
        y
    }

    /// Density (kg/m³) and dynamic viscosity (Pa·s) at a point whose scalar values `value`
    /// gives.
    pub fn state(&self, viscosity: ViscosityLaw, value: impl Fn(usize) -> f64) -> (f64, f64) {
        let t = self.temperature(&value);
        let rho = match self {
            Law::IdealGas { pressure, gases, .. } => {
                let y = Law::mass_fractions(gases, &value);
                let m: Vec<f64> = gases.iter().map(|g| g.props.molar_mass).collect();
                ideal_gas_density(*pressure, fluidcraft_case::species::mixture_molar_mass(&y, &m), t)
            }
            Law::Polynomial { coefficients, .. } => fluidcraft_case::species::DensityModel::polynomial(coefficients, t),
            Law::Mixture { fraction, slip } => slip.mixture_density(value(*fraction)),
            Law::Material { material, .. } => material.density_at_temperature(t),
        };
        let mu = match viscosity {
            ViscosityLaw::Constant(mu) => mu,
            ViscosityLaw::Gas(law) => law.at(t),
            ViscosityLaw::Wilke => match self {
                Law::IdealGas { gases, .. } => {
                    let y = Law::mass_fractions(gases, &value);
                    let m: Vec<f64> = gases.iter().map(|g| g.props.molar_mass).collect();
                    let x = fluidcraft_case::species::mole_fractions(&y, &m);
                    let mu: Vec<f64> = gases.iter().map(|g| g.props.viscosity_at(t)).collect();
                    wilke_viscosity(&x, &mu, &m)
                }
                Law::Polynomial { .. } | Law::Mixture { .. } | Law::Material { .. } => f64::NAN,
            },
            ViscosityLaw::Mixture => match self {
                Law::Mixture { fraction, slip } => slip.mixture_viscosity(value(*fraction)),
                _ => f64::NAN,
            },
            ViscosityLaw::Given => f64::NAN,
        };
        (rho, mu)
    }
}

/// What the mixture model ([`crate::mixture`]) tells the flow of its two fluids, which both keep their volume. The
/// flow is then solved for the volume that passes the faces, as one of constant density is, and the mass follows.
///
/// Solved for the mass instead, the volume came out as the difference of two masses, and their densities at a face
/// were not the same: the flow's was interpolated and the dispersed phase's came with the flow. The speed was off
/// by the factor 1/(1 + (ρ_d/ρ_c − 1)(α_f − α_upwind)) where the fraction changes from cell to cell: a few per cent
/// for sand in water, and ten times too fast or too slow for a thousandth of sand in air (0.13.0).
#[derive(Clone, Debug, PartialEq)]
pub struct VolumeBalance {
    /// The density over ρ_ref that the flow carried through every face: that of the fraction it brought along.
    pub carried: Vec<f64>,
    /// The mass over ρ_ref that crosses every face besides, m³/s: the mass flux is `carried` times the flow's volume
    /// flux and this, where one fluid drifts through the other.
    pub besides: Vec<f64>,
    /// The volume that every cell gives to the flow, m³/s: of what is injected and what leaves with a velocity of its
    /// own, and of the volume the continuous fluid gives way with where the dispersed phase drifts through it.
    pub source: Vec<f64>,
}

/// The density state of a variable-density run.
#[derive(Clone, Debug)]
pub struct VariableDensity {
    pub law: Law,
    pub viscosity: ViscosityLaw,
    /// The reference density ρ_ref, kg/m³: the surroundings' density. Pressures and the
    /// momentum equation are per unit ρ_ref, and the buoyancy is (ρ/ρ_ref − 1) g.
    pub rho_ref: f64,
    /// Gravity, m/s² (None: no buoyancy).
    pub gravity: Option<V3>,
    /// Under-relaxation of the density between outer iterations (steady runs need about 0.5).
    pub relax: f64,
    /// r = ρ/ρ_ref in every cell.
    pub cells: Vec<f64>,
    /// r on every boundary face (index f − n_internal), from the boundary values of the scalars.
    pub boundary: Vec<f64>,
    /// r on every face: interpolated inside, the boundary value on the boundary.
    pub faces: Vec<f64>,
    /// r at the previous two time levels.
    pub old: Option<Vec<f64>>,
    pub old_old: Option<Vec<f64>>,
    /// Mass flux over ρ_ref through every face, r_f u_f·S (m³/s), positive out of the owner.
    pub mass_flux: Vec<f64>,
    /// Mass released per unit volume and time, over ρ_ref (1/s), in every cell.
    pub mass_source: Vec<f64>,
    /// Laminar dynamic viscosity over ρ_ref (m²/s) in the cells and on the boundary faces.
    pub mu: Vec<f64>,
    pub mu_boundary: Vec<f64>,
    /// Take ∂r/∂t of the continuity equation by Euler's formula, (r − r_old)/Δt, whatever the
    /// time scheme: the mixture model updates its volume fraction explicitly by Euler's formula
    /// and the mass it adds or takes must be what the density gains or loses. (What it does to the
    /// time term of a carried quantity: [`VariableDensity::time_densities`].)
    pub euler: bool,
    /// Set for a flow whose fluids keep their volume ([`crate::mixture`]).
    pub volume: Option<VolumeBalance>,
    /// End a time step with the density the last scalar solve conserved mass with (the one
    /// before the last update from the temperature and composition), so that the gases' and
    /// the enthalpy's masses carry over to the next step exactly; the next step's continuity
    /// takes up what the last update changed. For reacting flow, where a cell that a flame
    /// crosses can still change its density several-fold between the last outer iterations.
    pub conserve_steps: bool,
    /// The cell values before the latest update (with `conserve_steps`).
    before: Option<Vec<f64>>,
    /// Set for a gas whose density follows the pressure too ([`Compressible`]).
    pub compressible: Option<Compressible>,
    /// ψ = ∂r/∂p = r₀ ρ_ref / P_ref in every cell (with `compressible`).
    pub psi: Vec<f64>,
    /// A steady compressible run's pseudo-time rate of the density's response to the pressure,
    /// per cell (1/s; empty: none).
    pub pseudo_rate: Vec<f64>,
    /// The pressure (kinematic, gauge) the density was taken at: cells and boundary faces (with
    /// `compressible`, from [`VariableDensity::set_pressure`]).
    p_cells: Vec<f64>,
    p_boundary: Vec<f64>,
}

impl VariableDensity {
    /// A density state for mesh `m`; the cell values follow with [`VariableDensity::update`]
    /// (done by [`crate::simple::Simple::enable_variable_density`]).
    pub fn new(m: &FvMesh, law: Law, viscosity: ViscosityLaw, rho_ref: f64, gravity: Option<V3>) -> VariableDensity {
        let n = m.n_cells();
        let nb = m.mesh.n_faces() - m.n_internal();
        VariableDensity {
            law,
            viscosity,
            rho_ref,
            gravity,
            relax: 1.0,
            cells: vec![1.0; n],
            boundary: vec![1.0; nb],
            faces: vec![1.0; m.mesh.n_faces()],
            old: None,
            old_old: None,
            mass_flux: vec![0.0; m.mesh.n_faces()],
            mass_source: vec![0.0; n],
            mu: vec![0.0; n],
            mu_boundary: vec![0.0; nb],
            euler: false,
            volume: None,
            conserve_steps: false,
            before: None,
            compressible: None,
            psi: Vec::new(),
            pseudo_rate: Vec::new(),
            p_cells: Vec::new(),
            p_boundary: Vec::new(),
        }
    }

    /// The pressure P_ref (Pa) at which the law gives the density, when it is an ideal gas.
    pub fn reference_pressure(&self) -> Option<f64> {
        match &self.law {
            Law::IdealGas { pressure, .. } => Some(*pressure),
            _ => None,
        }
    }

    /// Hand the pressure p (kinematic, gauge: P = P_ref + ρ_ref p) to a compressible gas: the
    /// next [`VariableDensity::update`] takes the density at it.
    pub fn set_pressure(&mut self, p: &ScalarField) {
        self.p_cells.clone_from(&p.cells);
        self.p_boundary.clone_from(&p.boundary);
    }

    /// The factor 1 + ρ_ref p / P_ref of the density's response to the pressure (kept above
    /// 1 % so that a runaway iteration cannot make the density negative).
    fn pressure_factor(&self, p: f64) -> f64 {
        match (self.compressible, self.reference_pressure()) {
            (Some(_), Some(p_ref)) => (1.0 + self.rho_ref * p / p_ref).max(0.01),
            _ => 1.0,
        }
    }

    /// Bring the density and viscosity up to date with the scalars, relaxing the cell values
    /// by `alpha` (1: take the new values).
    pub fn update(&mut self, m: &FvMesh, scalars: &[Transported], alpha: f64) {
        let ni = m.n_internal();
        if self.conserve_steps {
            self.before = Some(self.cells.clone());
        }
        let compressible = self.compressible.is_some() && self.p_cells.len() == m.n_cells();
        if compressible {
            self.psi.resize(m.n_cells(), 0.0);
        }
        for c in 0..m.n_cells() {
            let (rho, mu) = self.law.state(self.viscosity, |i| scalars[i].field.cells[c]);
            let mut r = rho / self.rho_ref;
            if compressible {
                if let Some(p_ref) = self.reference_pressure() {
                    self.psi[c] = r * self.rho_ref / p_ref;
                }
                r *= self.pressure_factor(self.p_cells[c]);
            }
            self.cells[c] += alpha * (r - self.cells[c]);
            if self.viscosity != ViscosityLaw::Given {
                self.mu[c] = mu / self.rho_ref;
            }
        }
        for b in 0..self.boundary.len() {
            let (rho, mu) = self.law.state(self.viscosity, |i| scalars[i].field.boundary[b]);
            let mut r = rho / self.rho_ref;
            if compressible {
                r *= self.pressure_factor(self.p_boundary[b]);
            }
            self.boundary[b] = r;
            if self.viscosity != ViscosityLaw::Given {
                self.mu_boundary[b] = mu / self.rho_ref;
            }
        }
        let mut faces = ops::interpolate(m, &self.cells);
        faces[ni..].copy_from_slice(&self.boundary);
        self.faces = faces;
    }

    /// Start a time step: the current density becomes the old level.
    pub fn store_old(&mut self) {
        self.old_old = self.old.take();
        let now = match self.before.take() {
            Some(b) if self.conserve_steps => b,
            _ => self.cells.clone(),
        };
        self.old = Some(now);
    }

    /// Write what the next iterations and the next time step go on from, under the names `<key>.r`, …: the cells'
    /// density, its levels before and the mass fluxes, the viscosity (the temperature may have moved on from both:
    /// reactions end a step), and where a step ends with the density of the scalars' last solve (`conserve_steps`)
    /// that one too.
    pub fn save(&self, w: &mut Writer, key: &str) {
        for (name, v) in [("r", &self.cells), ("boundary", &self.boundary), ("mass_flux", &self.mass_flux), ("viscosity", &self.mu), ("viscosity.boundary", &self.mu_boundary)] {
            w.f64s(&format!("{key}.{name}"), v);
        }
        for (name, v) in [("old", &self.old), ("old_old", &self.old_old), ("solved", &self.before)] {
            if let Some(v) = v {
                w.f64s(&format!("{key}.{name}"), v);
            }
        }
        if !self.pseudo_rate.is_empty() {
            w.f64s(&format!("{key}.pseudo_rate"), &self.pseudo_rate);
        }
    }

    /// Read what [`VariableDensity::save`] wrote under `key`, after an [`VariableDensity::update`] from the state
    /// read. A file without it (false): the density is the update's, and the step before had it too.
    pub fn load(&mut self, m: &FvMesh, r: &Reader, key: &str) -> Result<bool, CheckpointError> {
        // (what the cells held before that update belongs to no step)
        self.before = None;
        if !r.has(&format!("{key}.r")) {
            return Ok(false);
        }
        r.f64s_into(&format!("{key}.r"), &mut self.cells)?;
        r.f64s_into(&format!("{key}.mass_flux"), &mut self.mass_flux)?;
        // (older files have no more than that and the levels before)
        for (name, v) in [("boundary", &mut self.boundary), ("viscosity", &mut self.mu), ("viscosity.boundary", &mut self.mu_boundary)] {
            let name = format!("{key}.{name}");
            if r.has(&name) {
                r.f64s_into(&name, v)?;
            }
        }
        for (name, v) in [("old", &mut self.old), ("old_old", &mut self.old_old), ("solved", &mut self.before)] {
            let name = format!("{key}.{name}");
            *v = if r.has(&name) { Some(r.f64s(&name)?) } else { None };
        }
        if r.has(&format!("{key}.pseudo_rate")) {
            self.pseudo_rate = r.f64s(&format!("{key}.pseudo_rate"))?;
        }
        // the faces follow the cells as in the run
        let mut faces = ops::interpolate(m, &self.cells);
        faces[m.n_internal()..].copy_from_slice(&self.boundary);
        self.faces = faces;
        Ok(true)
    }

    /// Density in every cell, kg/m³.
    pub fn density(&self) -> Vec<f64> {
        self.cells.iter().map(|r| r * self.rho_ref).collect()
    }

    /// ∂r/∂t in cell `c` with the time scheme's coefficients (0 without an old level).
    fn rate(&self, c: usize, time: Option<(f64, TimeScheme)>) -> f64 {
        let (Some((dt, scheme)), Some(old)) = (time, self.old.as_ref()) else {
            return 0.0;
        };
        let (c0, c1, c2) = if self.euler { (1.0, 1.0, 0.0) } else { ops::ddt_coefficients(scheme, self.old_old.is_some()) };
        (c0 * self.cells[c] - c1 * old[c] + self.old_old.as_ref().map_or(0.0, |oo| c2 * oo[c])) / dt
    }

    /// Continuity error of every cell for face mass fluxes `flux`: (∂r/∂t − S_m) V + Σ Φ,
    /// leaving out the mass source when `with_source` is false (a scalar that the released gas
    /// brings in at the cell's own value, such as the temperature).
    pub fn continuity_error(&self, m: &FvMesh, flux: &[f64], time: Option<(f64, TimeScheme)>, with_source: bool) -> Vec<f64> {
        let div = ops::divergence(m, flux);
        let vol = m.mesh.cell_volumes();
        (0..m.n_cells())
            .map(|c| {
                let s = if with_source { self.mass_source[c] } else { 0.0 };
                div[c] + vol[c] * (self.rate(c, time) - s)
            })
            .collect()
    }

    /// The mass flux that convects: the flow's mass flux minus the density times the part of
    /// the volume flux `flux` that the convective volume flux `conv` leaves out (a moving
    /// mesh's or a rotating frame's flux).
    pub fn convective(&self, flux: &[f64], conv: &[f64]) -> Vec<f64> {
        self.mass_flux.iter().zip(flux.iter().zip(conv)).zip(self.carried()).map(|((phi, (f, c)), r)| phi - r * (f - c)).collect()
    }

    /// The density over ρ_ref that the flow carries through every face.
    fn carried(&self) -> &[f64] {
        self.volume.as_ref().map_or(&self.faces, |v| &v.carried)
    }

    /// The face diffusivity of momentum: (μ + ρ ν_t)/ρ_ref from the constant-density one,
    /// `nu_f` = ν + ν_t (or the wall treatment's value on walls), with ν = `nu`.
    pub fn momentum_gamma(&self, m: &FvMesh, nu_f: &[f64], nu: f64) -> Vec<f64> {
        let ni = m.n_internal();
        let mut mu_f = ops::interpolate(m, &self.mu);
        mu_f[ni..].copy_from_slice(&self.mu_boundary);
        nu_f.iter().zip(&self.faces).zip(&mu_f).map(|((g, r), mu)| r * (g - nu) + mu).collect()
    }

    /// `v` on every face times the face density.
    fn on_faces(&self, v: &[f64]) -> Vec<f64> {
        v.iter().zip(&self.faces).map(|(a, r)| a * r).collect()
    }

    /// The coefficient of the pressure equation on the faces, from that of the velocity, `r_at_f`: with the density for
    /// the mass that the pressure moves, without it where the flow is solved for its volume.
    pub fn pressure_coefficient(&self, r_at_f: &[f64]) -> Vec<f64> {
        match &self.volume {
            Some(_) => r_at_f.to_vec(),
            None => self.on_faces(r_at_f),
        }
    }

    /// Right-hand side of the pressure equation: ∇·(r_f HbyA) + (∂r/∂t − S_m) V in every cell,
    /// from the volume fluxes of HbyA; ∇·HbyA minus the volume that comes in where both fluids keep theirs.
    pub fn pressure_source(&self, m: &FvMesh, flux_hbya: &[f64], time: Option<(f64, TimeScheme)>) -> Vec<f64> {
        match &self.volume {
            Some(v) => volume_error(m, flux_hbya, &v.source),
            None => self.continuity_error(m, &self.on_faces(flux_hbya), time, true),
        }
    }

    /// How far the fluxes are from continuity in every cell, and what passes the faces in all (to measure it by): of
    /// the volume `flux` where both fluids keep theirs, else of the mass.
    pub fn imbalance(&self, m: &FvMesh, flux: &[f64], time: Option<(f64, TimeScheme)>) -> (Vec<f64>, f64) {
        let through = |v: &[f64]| v.iter().map(|f| f.abs()).sum::<f64>() * 0.5 + 1e-300;
        match &self.volume {
            Some(v) => (volume_error(m, flux, &v.source), through(flux)),
            None => (self.continuity_error(m, &self.mass_flux, time, true), through(&self.mass_flux)),
        }
    }

    /// What the mixture's volume grows by in all cells together, m³/s, for the outlets that take what comes in.
    pub fn added_volume(&self) -> f64 {
        self.volume.as_ref().map_or(0.0, |v| v.source.iter().sum())
    }

    /// The corrected fluxes after the pressure solve: mass flux r_f HbyA_f − `corr` (the
    /// pressure equation's own face flux, so continuity holds exactly), zero through closed
    /// boundary faces (`closed`, by boundary face), and the volume flux Φ / r_f in `flux`.
    pub fn set_fluxes(&mut self, flux_hbya: &[f64], corr: &[f64], closed: &[bool], ni: usize, flux: &mut [f64]) {
        self.set_fluxes_with(flux_hbya, corr, None, closed, ni, flux);
    }

    /// [`VariableDensity::set_fluxes`] with the compressible gas's density correction `extra`
    /// ([`VariableDensity::compressibility_correction`]) added to the mass flux.
    pub fn set_fluxes_with(&mut self, flux_hbya: &[f64], corr: &[f64], extra: Option<&[f64]>, closed: &[bool], ni: usize, flux: &mut [f64]) {
        let shut = |f: usize| f >= ni && closed[f - ni];
        if let Some(v) = &self.volume {
            for f in 0..flux.len() {
                flux[f] = if shut(f) { 0.0 } else { flux_hbya[f] - corr[f] };
                self.mass_flux[f] = v.carried[f] * flux[f] + v.besides[f];
            }
            return;
        }
        for f in 0..flux.len() {
            let shut = shut(f);
            let phi = if shut { 0.0 } else { self.faces[f] * flux_hbya[f] - corr[f] + extra.map_or(0.0, |e| e[f]) };
            self.mass_flux[f] = phi;
            flux[f] = phi / self.faces[f];
        }
    }

    /// The coefficient c₀/Δt of the density's time derivative (0 without an old time level).
    fn rate_coefficient(&self, time: Option<(f64, TimeScheme)>) -> f64 {
        let (Some((dt, scheme)), Some(_)) = (time, self.old.as_ref()) else {
            return 0.0;
        };
        let c0 = if self.euler { 1.0 } else { ops::ddt_coefficients(scheme, self.old_old.is_some()).0 };
        c0 / dt
    }

    /// The flux ψ_up F*_f of the density's response to the pressure through every face of a
    /// compressible gas: ψ of the cell the face volume flux `f_star` comes from, zero where it
    /// comes in through the boundary (that face value stays at its lagged value).
    fn compressibility_flux(&self, m: &FvMesh, f_star: &[f64]) -> Vec<f64> {
        let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
        let ni = m.n_internal();
        (0..m.mesh.n_faces())
            .map(|f| {
                if f_star[f] >= 0.0 {
                    self.psi[own[f]] * f_star[f]
                } else if f < ni {
                    self.psi[nb[f]] * f_star[f]
                } else {
                    0.0
                }
            })
            .collect()
    }

    /// What the density's response to the pressure adds to the pressure equation of a
    /// compressible gas, in the form that acts on the change of pressure from the iterate `p`
    /// (see the module's section): the matrix `a` of ∇·(r_f rAt_f ∇p) = … gets the time term
    /// V ψ c₀/Δt on the diagonal and the convective term Σ ψ_up F*_f p_up (upwind in the face
    /// volume flux `f_star` of the iterate), and the right-hand side the same terms of the
    /// iterate, so that p = p* is a solution of the old equation and only a change of pressure
    /// moves the density.
    pub fn add_compressibility(&self, m: &FvMesh, a: &mut LduMatrix, p: &ScalarField, f_star: &[f64], time: Option<(f64, TimeScheme)>) {
        let g = self.compressibility_flux(m, f_star);
        let mut c = ops::convection(m, &g, p, ops::Convection::Upwind, None);
        c.source.iter_mut().for_each(|s| *s = 0.0);
        let mut cp = vec![0.0; m.n_cells()];
        c.mul(m, &p.cells, &mut cp);
        a.add(&c);
        for (s, v) in a.source.iter_mut().zip(&cp) {
            *s += v;
        }
        let rate = self.rate_coefficient(time);
        let vol = m.mesh.cell_volumes();
        if rate != 0.0 {
            for (c, (v, psi)) in vol.iter().zip(&self.psi).enumerate() {
                let k = v * psi * rate;
                a.diag[c] += k;
                a.source[c] += k * p.cells[c];
            }
        } else if time.is_none() && self.pseudo_rate.len() == m.n_cells() {
            for (c, ((v, psi), pseudo)) in vol.iter().zip(&self.psi).zip(&self.pseudo_rate).enumerate() {
                let k = v * psi * pseudo;
                a.diag[c] += k;
                a.source[c] += k * p.cells[c];
            }
        }
    }

    /// The part of the face mass fluxes that the density's response to the pressure adds in a
    /// compressible gas, ψ_up F*_f (p_up − p*_up) with `p_star` the cell pressure the pressure
    /// equation was linearised about and `p` the solved one: Φ_f = r_f HbyA_f − (r rAt ∇p)_f + this.
    /// Zero through faces where the pressure is given, and where the flow comes in through the
    /// boundary.
    pub fn compressibility_correction(&self, m: &FvMesh, p: &ScalarField, p_star: &[f64], f_star: &[f64]) -> Vec<f64> {
        let g = self.compressibility_flux(m, f_star);
        let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
        let ni = m.n_internal();
        (0..m.mesh.n_faces())
            .map(|f| {
                let up = if f_star[f] >= 0.0 {
                    own[f]
                } else if f < ni {
                    nb[f]
                } else {
                    return 0.0;
                };
                if f >= ni && matches!(p.bc_of(m, f), Bc::Fixed) {
                    return 0.0;
                }
                g[f] * (p.cells[up] - p_star[up])
            })
            .collect()
    }

    /// Mass flux from the volume flux `flux` (a new start, or after a flux was set from outside).
    pub fn reset_mass_flux(&mut self, flux: &[f64]) {
        self.mass_flux = flux.iter().zip(self.carried()).map(|(f, r)| f * r).collect();
        if let Some(v) = &self.volume {
            self.mass_flux.iter_mut().zip(&v.besides).for_each(|(m, b)| *m += b);
        }
    }

    /// The body force (r − 1) g in every cell and on every boundary face.
    pub fn body_force(&self) -> Option<(Vec<V3>, Vec<V3>)> {
        let g = self.gravity?;
        let f = |r: &f64| g.map(|gi| (r - 1.0) * gi);
        Some((self.cells.iter().map(f).collect(), self.boundary.iter().map(f).collect()))
    }

    /// The buoyancy on every face, (r_f − 1) g·S_f; None without gravity.
    pub fn face_buoyancy(&self, m: &FvMesh) -> Option<Vec<f64>> {
        let g = self.gravity?;
        Some(self.faces.iter().zip(m.mesh.face_areas()).map(|(r, s)| (r - 1.0) * dot(g, *s)).collect())
    }

    /// ∇p − (r − 1) g in every cell, rebuilt from its normal components on the faces: the
    /// pressure's face differences of the pressure equation (`gp`, the cell gradient of `p`,
    /// gives their non-orthogonal part) minus [`VariableDensity::face_buoyancy`]. Faces where
    /// the pressure has zero gradient (walls, inlets, symmetry planes) carry no net force: the
    /// boundary pressure balances the buoyancy there. None without gravity.
    pub fn balanced_gradient(&self, m: &FvMesh, p: &ScalarField, gp: &[V3]) -> Option<Vec<V3>> {
        let b = self.face_buoyancy(m)?;
        let ni = m.n_internal();
        let pf = ops::laplacian_flux(m, &vec![1.0; m.mesh.n_faces()], p, Some(gp));
        let net: Vec<f64> = (0..m.mesh.n_faces()).map(|f| if f < ni || matches!(p.bc_of(m, f), Bc::Fixed) { pf[f] - b[f] } else { 0.0 }).collect();
        Some(reconstruct(m, &net))
    }

    /// A force given on the faces (`face`, per unit volume over ρ_ref) in the cells, rebuilt as
    /// [`VariableDensity::balanced_gradient`] rebuilds the pressure gradient it is balanced by:
    /// nothing through the faces where the pressure has zero gradient. None without gravity.
    pub fn rebuild_face_force(&self, m: &FvMesh, p: &ScalarField, face: &[V3]) -> Option<Vec<V3>> {
        self.gravity?;
        let (ni, sf) = (m.n_internal(), m.mesh.face_areas());
        let net: Vec<f64> = (0..m.mesh.n_faces()).map(|f| if f < ni || matches!(p.bc_of(m, f), Bc::Fixed) { dot(face[f], sf[f]) } else { 0.0 }).collect();
        Some(reconstruct(m, &net))
    }

    /// The buoyancy's share of the face fluxes, rAt_f (r_f − 1) g·S_f, added to `flux` (volume
    /// fluxes of HbyA) on the inner faces and where the pressure is given (also where an outlet is
    /// closed: what would flow through it decides whether it opens); `r_at_f` is the
    /// pressure equation's coefficient on the faces, without the density.
    pub fn add_buoyancy_flux(&self, m: &FvMesh, r_at_f: &[f64], p: &ScalarField, flux: &mut [f64]) {
        let Some(b) = self.face_buoyancy(m) else { return };
        let ni = m.n_internal();
        for f in 0..flux.len() {
            if f < ni || matches!(p.bcs[m.face_patch[f - ni]], Bc::Fixed) {
                flux[f] += r_at_f[f] * b[f];
            }
        }
    }

    /// The density (over ρ_ref) that the new value of a carried quantity φ and its two old ones have in the time term of
    /// cell `c`, (c₀ r₀ φ − c₁ r₁ φ_old + c₂ r₂ φ_old_old)/Δt, for a scheme with the coefficients `(c₀, c₁, c₂)`.
    ///
    /// Each value has the density of its own time, as continuity has it by the same scheme. Where continuity goes by
    /// Euler's formula ([`VariableDensity::euler`]) that would leave a force on a uniform φ, half of
    /// (r − 2 r_old + r_old_old) φ/Δt: a flame or a cloud of dust that crosses a cell within a step changed the
    /// velocity there by as much as the velocity itself. What BDF2 has more than Euler's formula,
    /// ½ (φ − 2 φ_old + φ_old_old)/Δt, gets one density then, the smallest of the three: the whole of it where the
    /// density stays, and next to nothing where it jumps.
    pub fn time_densities(&self, c: usize, (c0, c1, _): (f64, f64, f64)) -> [f64; 3] {
        let r = self.cells[c];
        let r1 = self.old.as_ref().map_or(r, |o| o[c]);
        let r2 = self.old_old.as_ref().map_or(r1, |o| o[c]);
        if self.euler {
            let steady = r.min(r1).min(r2);
            [(r + (c0 - 1.0) * steady) / c0, (r1 + (c1 - 1.0) * steady) / c1, steady]
        } else {
            [r, r1, r2]
        }
    }

    /// What variable density adds to the matrix `a` of a convected field `phi` that the solver
    /// assembled for constant density: the density in the time term (ddt(r φ) − ddt(φ)), and
    /// minus φ times the continuity error `cont` on the diagonal.
    pub fn add_terms(&self, m: &FvMesh, a: &mut LduMatrix, phi: &ScalarField, time: Option<(f64, TimeScheme)>, cont: &[f64]) {
        let vol = m.mesh.cell_volumes();
        if let (Some((dt, scheme)), Some(old)) = (time, phi.old.as_ref()) {
            let coefficients = ops::ddt_coefficients(scheme, phi.old_old.is_some());
            let (c0, c1, c2) = coefficients;
            for c in 0..m.n_cells() {
                let k = vol[c] / dt;
                let [r, r1, r2] = self.time_densities(c, coefficients);
                a.diag[c] += c0 * (r - 1.0) * k;
                a.source[c] += c1 * (r1 - 1.0) * k * old[c];
                if let Some(oo) = &phi.old_old {
                    a.source[c] -= c2 * (r2 - 1.0) * k * oo[c];
                }
            }
        }
        for (d, e) in a.diag.iter_mut().zip(cont) {
            *d -= e;
        }
    }
}

/// What leaves every cell with the volume fluxes `flux` beyond the volume it gives, `source` (m³/s).
fn volume_error(m: &FvMesh, flux: &[f64], source: &[f64]) -> Vec<f64> {
    let mut d = ops::divergence(m, flux);
    d.iter_mut().zip(source).for_each(|(d, s)| *d -= s);
    d
}

/// Cell vectors v from their face values v·S_f (`face`), by least squares: (Σ S Sᵀ/|S|) v =
/// Σ S (v·S)/|S| over the cell's faces, exact for a uniform v.
fn reconstruct(m: &FvMesh, face: &[f64]) -> Vec<V3> {
    let sf = m.mesh.face_areas();
    (0..m.n_cells())
        .map(|c| {
            let mut t = [[0.0; 3]; 3];
            let mut b = [0.0; 3];
            for &f in m.mesh.cell_faces(c) {
                let s = sf[f];
                let a = norm(s);
                if a <= 0.0 {
                    continue;
                }
                for i in 0..3 {
                    for j in 0..3 {
                        t[i][j] += s[i] * s[j] / a;
                    }
                    b[i] += s[i] * face[f] / a;
                }
            }
            solve3(t, b)
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use fluidcraft_case::species::library_gas;

    fn props(id: &str) -> GasProperties {
        library_gas(id).unwrap().properties
    }

    #[test]
    fn helium_air_mixture_state() {
        let law = Law::IdealGas {
            pressure: 101_325.0,
            temperature: Temperature::Constant(293.15),
            gases: vec![Gas { scalar: Some(0), props: props("he") }, Gas { scalar: None, props: props("air") }],
        };
        let (air, mu_air) = law.state(ViscosityLaw::Wilke, |_| 0.0);
        let (he, mu_he) = law.state(ViscosityLaw::Wilke, |_| 1.0);
        assert!((air - 1.204).abs() < 2e-3, "{air}");
        assert!((he / air - 4.002_602 / 28.964_7).abs() < 1e-9, "{he} {air}");
        // pure gases keep their own viscosity at 293 K
        assert!((mu_air / props("air").viscosity_at(293.15) - 1.0).abs() < 1e-12);
        assert!((mu_he / props("he").viscosity_at(293.15) - 1.0).abs() < 1e-12);
        // a 50/50 mixture by mass is mostly helium by volume
        let (mix, _) = law.state(ViscosityLaw::Wilke, |_| 0.5);
        let m = 1.0 / (0.5 / 0.004_002_602 + 0.5 / 0.028_964_7);
        assert!((mix - 101_325.0 * m / (8.314_462_618 * 293.15)).abs() < 1e-9);
        let poly = Law::Polynomial { temperature: 0, coefficients: vec![1000.0, -0.2] };
        assert_eq!(poly.state(ViscosityLaw::Constant(1e-3), |_| 300.0), (940.0, 1e-3));
    }

    /// A flow of one speed keeps it where the density jumps within a time step (a flame, the edge of a cloud), also
    /// where continuity goes by Euler's formula and momentum by BDF2. What went before never counts less than nothing
    /// there, and where the density stays the scheme is BDF2 as it is.
    #[test]
    fn a_density_that_jumps_in_a_time_step_moves_no_uniform_flow() {
        use fluidcraft_mesh::block::BlockMesh;
        let m = FvMesh::new(BlockMesh::new([1; 3], [0.0; 3], [0.1; 3]).build().unwrap());
        let (dt, speed) = (0.01, 3.0);
        let mut phi = ScalarField::uniform(&m, "u", speed, Bc::ZeroGradient);
        phi.store_old();
        for levels in 1..=2 {
            for [r, r1, r2] in [[5.0, 1.0, 1.0], [1.0, 5.0, 1.0], [1.0, 1.0, 5.0], [0.1, 1.0, 3.0], [400.0, 1.0, 1.0], [1.0, 400.0, 400.0]] {
                for euler in [true, false] {
                    let mut d = VariableDensity::new(&m, Law::Polynomial { temperature: 0, coefficients: vec![1.0] }, ViscosityLaw::Constant(0.0), 1.0, None);
                    (d.cells, d.old, d.old_old, d.euler) = (vec![r], Some(vec![r1]), (levels == 2).then(|| vec![r2]), euler);
                    let time = Some((dt, TimeScheme::Bdf2));
                    let mut a = ops::ddt(&m, &phi, dt, TimeScheme::Bdf2, 1.0);
                    let cont = d.continuity_error(&m, &vec![0.0; m.mesh.n_faces()], time, true);
                    d.add_terms(&m, &mut a, &phi, time, &cont);
                    let force = a.diag[0] * speed - a.source[0];
                    let scale = r.max(r1).max(r2) * speed * m.mesh.cell_volumes()[0] / dt;
                    assert!(force.abs() < 1e-12 * scale, "{r} {r1} {r2}, {levels} levels, Euler {euler}: {force:e} of {scale:e}");
                    let (c0, c1, c2) = ops::ddt_coefficients(TimeScheme::Bdf2, levels == 2);
                    let [now, before, first] = d.time_densities(0, (c0, c1, c2));
                    if euler {
                        assert!(c0 * now >= r && c1 * before >= r1 && first <= r.min(r1), "{now} {before} {first}");
                        // the old speed counts for more than the one before it
                        assert!(c1 * before > c2 * first);
                    } else {
                        assert_eq!([now, before], [r, r1]);
                    }
                }
            }
            phi.store_old();
        }
        let mut d = VariableDensity::new(&m, Law::Polynomial { temperature: 0, coefficients: vec![1.0] }, ViscosityLaw::Constant(0.0), 1.0, None);
        (d.cells, d.old, d.old_old, d.euler) = (vec![2.5], Some(vec![2.5]), Some(vec![2.5]), true);
        assert_eq!(d.time_densities(0, ops::ddt_coefficients(TimeScheme::Bdf2, true)), [2.5; 3]);
    }
}
