// SPDX-License-Identifier: AGPL-3.0-or-later
//! Heat in free-surface runs: the energy equation of the two-fluid mixture of
//! [`super::inter::TwoPhase`] in temperature form, with an optional Boussinesq force inside each
//! fluid and the evaporation and condensation of [`super::lee`].
//!
//! One temperature T for the mixture, as one velocity. With θ = T − T_ref (T_ref a constant: the
//! saturation temperature with phase change, the initial temperature without) the equation is
//!
//! ```text
//! ∂(C θ)/∂t + ∇·(C u θ) − ∇·(k ∇T) = −ṁ L,     C = α ρ_l c_l + (1 − α) ρ_g c_g,
//! ```
//!
//! the volume-fraction weighted heat capacity per volume C (the one-fluid energy equation of
//! VOF phase-change methods, C. R. Kharangate & I. Mudawar, *Review of computational studies on
//! boiling and condensation*, Int. J. Heat Mass Transfer 108 (2017) 1164–1196, §4). It is the
//! conservation of E = C θ + (1 − α) ρ_g L: with the enthalpies measured from the liquid at
//! T_ref and the vapour's latent heat L taken at T_ref, the latent heat at another temperature
//! follows Kirchhoff's law L(T) = L + (c_g − c_l)(T − T_ref) without a further term, and ṁ L is
//! the only source (ṁ, kg/(m³ s), positive where liquid evaporates).
//!
//! The discretisation keeps three things exact:
//!
//! * **Convection by the same face fluxes as the phase fraction.** The heat capacity flux of a
//!   face is F = ρ_g c_g φ + (ρ_l c_l − ρ_g c_g) φ_α with the volume flux φ and the α flux φ_α
//!   of the α step that has just been taken, as the momentum equation builds its mass flux
//!   (H. Rusche, PhD thesis, Imperial College London, 2002). The time term uses C from α
//!   before and after that step, so C V changes by exactly −Δt Σ F: a uniform temperature stays
//!   uniform to round-off, and with upwind face temperatures the matrix has positive
//!   coefficients whose off-diagonal sum the diagonal covers (S. V. Patankar, *Numerical Heat
//!   Transfer and Fluid Flow*, Hemisphere 1980, §5.2: the four basic rules), so T stays within
//!   the bounds of its neighbours, its old value and the boundary values (bounded).
//! * **Conservation.** Every face's convective and conductive heat leaves one cell and enters
//!   the next, so Σ C θ V changes only by what crosses the boundary and by ṁ L (the energy
//!   monitor of [`VofHeat`] checks it).
//! * **The interface's conductivity.** In a cell the surface cuts, the two fluids lie in layers
//!   across the surface normal n = ∇α/|∇α|: heat crossing the layers sees their resistances in
//!   series, heat along them in parallel (O. Wiener, *Die Theorie des Mischkörpers für das Feld
//!   der stationären Strömung*, Abh. Math.-Phys. Kl. Kön. Sächs. Ges. Wiss. 32 (1912) 509–604:
//!   the harmonic and the arithmetic mean are the bounds of any mixture; G. W. Milton, *The
//!   Theory of Composites*, Cambridge University Press 2002: a laminate has the conductivity
//!   tensor k_∥ (I − n n) + k_⊥ n n). Along a face normal e the cell's conductivity is
//!   k_∥ (1 − (n·e)²) + k_⊥ (n·e)², with k_∥ = α k_l + (1 − α) k_g and
//!   1/k_⊥ = α/k_l + (1 − α)/k_g; a cell without a surface direction takes the average over
//!   all directions, (n·e)² = 1/3. A face takes the harmonic mean of its two cells, weighted by
//!   distance (Patankar 1980, §4.2-3), so a layer of liquid under gas conducts exactly as the
//!   series resistance of the two layers, whether the surface lies on a face or in a cell.
//!
//! Boundaries: walls at a given temperature, with a given heat flux into the fluid, or
//! adiabatic (the default, also for slip walls and symmetry planes); inlets bring fluid at their
//! temperature and conduct as a wall at that temperature; openings (outlets, a calm sea) let
//! fluid leave at its own temperature and bring any that flows back in at theirs, without
//! conduction through them.
//!
//! Buoyancy: the densities of the two fluids are constant, so gravity acts on the difference
//! between them (the free surface) and nowhere else. A heated wall under the surface drives no
//! flow that way. With [`VofHeat::buoyancy`] on, each fluid's density also falls with its
//! temperature in the gravity term only, ρ_k (1 − β_k (T − T₀)) (the Boussinesq approximation
//! inside each fluid, valid while β ΔT stays small, about 0.1: D. D. Gray & A. Giorgini, *The
//! validity of the Boussinesq approximation for liquids and gases*, Int. J. Heat Mass Transfer
//! 19 (1976) 545–551). The extra force −(g·x) ∇ρ′ with ρ′ = −(α ρ_l β_l + (1 − α) ρ_g β_g)(T − T₀)
//! is added as a face flux built like the gravity term, so the pressure balances it at rest.
//!
//! **Turbulence.** A RANS run adds the eddy conductivity C ν_t/Pr_t to the conduction of the
//! cells. At a no-slip wall face it takes the eddy viscosity the wall law puts in the momentum
//! flux instead, ν_w − ν (ν_w = u_τ² d/u_t, [`crate::turbulence::Turbulence::wall_nu`]; zero with
//! a resolved sublayer), as the wall function of the eddy diffusivity α_t = ν_t,w/Pr_t does in
//! OpenFOAM's `compressible::alphatWallFunction`: the wall cell's own ν_t is the eddy viscosity
//! of the cell centre (about κ u_τ d in the log layer), not of the wall-law layer that the
//! half cell between the centre and the wall stands for, and over the whole distance to the wall
//! it would carry the wall heat flux far above the wall law's (the Stanton number ν_t/(Pr_t d)
//! times u_τ/U, an order of magnitude too high). The wall flux, the energy balance and the
//! temperature a given heat flux leaves at the wall all use it.
//!
//! Not included yet: the non-orthogonal correction of the conduction (the orthogonal part is
//! used, exact on orthogonal meshes), radiation, the convective (heat transfer coefficient)
//! wall condition, heat in solids next to the fluid.

use super::inter::Phases;
use crate::field::{Bc, ScalarField};
use crate::grad;
use crate::matrix::LduMatrix;
use crate::solve::{self, Controls};
use crate::{FvMesh, PatchKind};
use fluidcraft_mesh::geom::dot;

/// Heat properties of one fluid.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct FluidHeat {
    /// Density, kg/m³ (the phase's, as in [`Phases`]).
    pub rho: f64,
    /// Specific heat, J/(kg K).
    pub cp: f64,
    /// Thermal conductivity, W/(m K).
    pub k: f64,
    /// Thermal expansion coefficient, 1/K (only for the optional Boussinesq force).
    pub beta: f64,
}

impl FluidHeat {
    /// Heat capacity per volume ρ c_p, J/(m³ K).
    pub fn rho_cp(&self) -> f64 {
        self.rho * self.cp
    }

    /// Thermal diffusivity k/(ρ c_p), m²/s.
    pub fn diffusivity(&self) -> f64 {
        self.k / self.rho_cp()
    }
}

/// What a boundary patch does with heat.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum HeatBc {
    /// A wall at this temperature (K), or an inlet whose fluid comes in at it: conduction
    /// through the face, and convection at this temperature where fluid enters.
    Temperature(f64),
    /// A wall with this heat flux into the fluid, W/m².
    HeatFlux(f64),
    /// No heat through it (walls without a condition, slip walls, symmetry planes).
    Adiabatic,
    /// An opening: fluid leaves at its own temperature and comes back in at this one (K); no
    /// conduction through it.
    Opening(f64),
}

/// What the last energy solve did.
#[derive(Clone, Copy, Debug, Default)]
pub struct HeatStats {
    pub iterations: usize,
    pub residual: f64,
    pub min: f64,
    pub max: f64,
}

/// The state that redoes a step (outer coupling iterations) and continues a run (checkpoints).
#[derive(Clone, Debug)]
pub struct HeatState {
    pub t: Vec<f64>,
    pub t_boundary: Vec<f64>,
    pub boundary_heat: f64,
    pub convected_in: f64,
    pub lee: Option<super::lee::LeeState>,
}

/// The energy equation of a free-surface run. See the module documentation.
#[derive(Clone, Debug)]
pub struct VofHeat {
    /// The liquid (α = 1) and the gas (α = 0).
    pub liquid: FluidHeat,
    pub gas: FluidHeat,
    /// Temperature, K, in every cell and on every boundary face.
    pub t: ScalarField,
    /// Condition of every mesh patch, in patch order.
    pub bcs: Vec<HeatBc>,
    /// T_ref of the stored heat θ = T − T_ref, K (the saturation temperature with
    /// evaporation, the initial temperature without).
    pub reference: f64,
    /// The Boussinesq force inside each fluid: the temperature T₀ at which the fluids have
    /// their densities (None: off; gravity acts on the density difference of the fluids only).
    pub buoyancy: Option<f64>,
    /// Turbulent Prandtl number, for the eddy conductivity C ν_t / Pr_t of a RANS run.
    pub turbulent_prandtl: f64,
    /// Evaporation and condensation at the free surface ([`super::lee`]; None: none).
    pub lee: Option<super::lee::Lee>,
    /// Heat that came in through the boundaries since the start (conduction at walls and inlets,
    /// given heat fluxes), J (per metre of depth on a 2D mesh: the mesh's thickness counts).
    pub boundary_heat: f64,
    /// Heat C θ carried in by fluid crossing inlets and openings since the start (out: −), J.
    pub convected_in: f64,
    /// E = Σ (C θ + (1 − α) ρ_g L) V at the start, J ([`VofHeat::reset_monitor`]).
    pub energy0: f64,
    /// Heat flux into the fluid through each boundary face after the last solve, W/m² (NaN
    /// at openings).
    pub wall_flux: Vec<f64>,
    /// Conductivity of the fluid next to each boundary face along its normal, W/(m K), from
    /// the last solve (0 before it).
    face_k: Vec<f64>,
    /// Laws of the temperature of the fluids' viscosity, conductivity and specific heat
    /// ([`super::laws`]); None: the constants of `liquid` and `gas` (the default).
    pub laws: Option<super::laws::PhaseLaws>,
    pub last: HeatStats,
}

impl VofHeat {
    /// Heat for a run on `m` with fluids `liquid` and `gas`, patch conditions `bcs` (one per
    /// mesh patch), everything at `initial` K, and the stored heat measured from `reference` K.
    pub fn new(m: &FvMesh, liquid: FluidHeat, gas: FluidHeat, bcs: Vec<HeatBc>, initial: f64, reference: f64) -> Result<VofHeat, String> {
        let patches = m.mesh.patches();
        if bcs.len() != patches.len() {
            return Err(format!("heat needs a condition for each of the {} mesh patches, got {}", patches.len(), bcs.len()));
        }
        for f in [liquid, gas] {
            if !(f.rho > 0.0 && f.cp > 0.0 && f.k > 0.0 && f.rho.is_finite() && f.cp.is_finite() && f.k.is_finite() && f.beta.is_finite()) {
                return Err("the fluids' density, specific heat and conductivity must be positive".into());
            }
        }
        let mut t = ScalarField::uniform(m, "T", initial, Bc::ZeroGradient);
        let ni = m.n_internal();
        for (k, p) in patches.iter().enumerate() {
            if p.kind == PatchKind::Empty {
                continue;
            }
            match bcs[k] {
                HeatBc::Temperature(v) | HeatBc::Opening(v) => {
                    for f in p.faces() {
                        t.boundary[f - ni] = v;
                    }
                    if matches!(bcs[k], HeatBc::Temperature(_)) {
                        t.bcs[k] = Bc::Fixed;
                    }
                }
                HeatBc::HeatFlux(_) | HeatBc::Adiabatic => {}
            }
        }
        let nb = m.mesh.n_faces() - ni;
        Ok(VofHeat {
            liquid,
            gas,
            t,
            bcs,
            reference,
            buoyancy: None,
            turbulent_prandtl: 0.85,
            lee: None,
            boundary_heat: 0.0,
            convected_in: 0.0,
            energy0: 0.0,
            wall_flux: vec![f64::NAN; nb],
            face_k: vec![0.0; nb],
            laws: None,
            last: HeatStats { min: initial, max: initial, ..Default::default() },
        })
    }

    /// Heat capacity per volume of the mixture at liquid fraction `a`, J/(m³ K).
    pub fn capacity(&self, a: f64) -> f64 {
        let a = a.clamp(0.0, 1.0);
        a * self.liquid.rho_cp() + (1.0 - a) * self.gas.rho_cp()
    }

    /// The fluids' heat properties as the phases of a run: their densities must be those of
    /// `ph` (the heat capacity flux is built from the α fluxes with them).
    pub fn check_phases(&self, ph: &Phases) -> Result<(), String> {
        let close = |a: f64, b: f64| (a - b).abs() <= 1e-12 * a.abs().max(b.abs());
        if !close(self.liquid.rho, ph.rho_water) || !close(self.gas.rho, ph.rho_air) {
            return Err("the heat properties' densities differ from the phases'".into());
        }
        Ok(())
    }

    /// Set every cell to temperature `t(x)` K (an initial state), keeping the boundary values.
    pub fn set_temperature(&mut self, m: &FvMesh, t: impl Fn(crate::V3) -> f64) {
        for (c, x) in m.mesh.cell_centres().iter().enumerate() {
            self.t.cells[c] = t(*x);
        }
        self.refresh_boundary(m, None);
    }

    /// E = Σ (C θ + (1 − α) ρ_g L) V + L Σ m_pending, J: the heat the run holds, with the latent
    /// heat of its vapour when it evaporates and condenses (and of the mass whose latent heat
    /// the last solve took for the next α step to convert, [`super::lee::Lee::pending`]).
    pub fn energy(&self, m: &FvMesh, alpha: &[f64]) -> f64 {
        let vol = m.mesh.cell_volumes();
        let latent = self.lee.as_ref().map_or(0.0, |l| l.latent_heat);
        // the latent heat already taken for the mass the next α step converts
        let pending = self.lee.as_ref().map_or(0.0, |l| l.latent_heat * l.pending.iter().sum::<f64>());
        if let Some(l) = self.laws.as_ref().filter(|l| l.specific_heat_acts()) {
            // the enthalpies of the fluids' specific-heat laws
            return (0..m.n_cells())
                .map(|c| {
                    let a = alpha[c].clamp(0.0, 1.0);
                    let t = self.t.cells[c];
                    (a * self.liquid.rho * l.enthalpy(0, t, self.liquid.cp) + (1.0 - a) * self.gas.rho * (l.enthalpy(1, t, self.gas.cp) + latent)) * vol[c]
                })
                .sum::<f64>()
                + pending;
        }
        (0..m.n_cells())
            .map(|c| {
                let a = alpha[c].clamp(0.0, 1.0);
                (self.capacity(a) * (self.t.cells[c] - self.reference) + (1.0 - a) * self.gas.rho * latent) * vol[c]
            })
            .sum::<f64>()
            + pending
    }

    /// Start the energy monitor from the run's state now (after the initial state is set).
    pub fn reset_monitor(&mut self, m: &FvMesh, alpha: &[f64]) {
        self.energy0 = self.energy(m, alpha);
        self.boundary_heat = 0.0;
        self.convected_in = 0.0;
        if let Some(l) = self.lee.as_mut() {
            l.evaporated = 0.0;
            l.condensed = 0.0;
        }
    }

    /// The energy monitor: E now minus E at the start minus what came in through the
    /// boundaries (J), and that relative to the largest of those amounts. Zero to round-off
    /// when no fluid has been clipped into or out of existence (see [`super::lee`]).
    pub fn energy_error(&self, m: &FvMesh, alpha: &[f64]) -> (f64, f64) {
        let e = self.energy(m, alpha);
        // the latent heat of vapour that left through the boundaries is part of what went out
        let latent_out = self.lee.as_ref().map_or(0.0, |l| l.vapour_outflow * l.latent_heat);
        let err = e - self.energy0 - self.boundary_heat - self.convected_in + latent_out;
        let scale = self.energy0.abs().max(self.boundary_heat.abs()).max(self.convected_in.abs()).max(e.abs()).max(1e-300);
        (err, err / scale)
    }

    /// Heat in through the boundaries now, W: Σ over walls and inlets of the conducted heat
    /// and the given fluxes, after the last solve.
    pub fn wall_heat_flow(&self, m: &FvMesh) -> f64 {
        let ni = m.n_internal();
        let sf = m.mesh.face_areas();
        self.wall_flux.iter().enumerate().filter(|(_, q)| q.is_finite()).map(|(b, q)| q * dot(sf[b + ni], sf[b + ni]).sqrt()).sum()
    }

    /// The cell's conductivity along unit vector `e` for a surface normal `n` (unit, or zero
    /// for a cell without a surface direction) at liquid fraction `a`: the laminate rule of the
    /// module documentation.
    pub fn directional_conductivity(&self, a: f64, n: [f64; 3], e: [f64; 3]) -> f64 {
        self.directional_conductivity_of(a, n, e, self.liquid.k, self.gas.k)
    }

    /// [`VofHeat::directional_conductivity`] for conductivities `kl` and `kg` of the two fluids
    /// (those of the cell's temperature where they follow a law).
    pub fn directional_conductivity_of(&self, a: f64, n: [f64; 3], e: [f64; 3], kl: f64, kg: f64) -> f64 {
        let a = a.clamp(0.0, 1.0);
        let parallel = a * kl + (1.0 - a) * kg;
        let series = 1.0 / (a / kl + (1.0 - a) / kg);
        let nn = dot(n, n);
        let c2 = if nn > 0.0 { dot(n, e).powi(2) / nn } else { 1.0 / 3.0 };
        parallel * (1.0 - c2) + series * c2
    }

    /// One step of the energy equation, after the α step of the same flow step.
    ///
    /// `alpha_old` is α at the start of the step (before the α step; on a mesh that deformed,
    /// before it was rescaled to the new volumes), `vol_old` the cell volumes then (None: the
    /// mesh did not change), `alpha` the field after the α step, `flux` the volume fluxes and
    /// `alpha_flux` the α fluxes that step used (relative to moving faces), `nut` the eddy
    /// viscosity of a RANS run and `wall_nut` the eddy viscosity of the wall law at each boundary
    /// face (one per boundary face, in face order after the internal ones: the no-slip wall
    /// faces' ν_w − ν; NaN on the others, which take their cell's `nut`; None: every boundary
    /// face takes its cell's). With evaporation the latent heat of the next step's rates is
    /// taken implicitly, with the difference between what this step's α step converted
    /// ([`super::lee::Lee::converted`]) and what the last solve took for it, and the new rates
    /// go to [`super::lee::Lee::set_rates`] (`p_abs`: the absolute pressure of each cell when
    /// the saturation temperature follows it; `ph`: the run's phases, for the step limit).
    #[allow(clippy::too_many_arguments)]
    pub fn solve(
        &mut self,
        m: &FvMesh,
        alpha_old: &[f64],
        vol_old: Option<&[f64]>,
        alpha: &ScalarField,
        flux: &[f64],
        alpha_flux: &[f64],
        nut: Option<&[f64]>,
        wall_nut: Option<&[f64]>,
        p_abs: Option<&[f64]>,
        ph: &Phases,
        dt: f64,
    ) -> HeatStats {
        let n = m.n_cells();
        let nf = m.mesh.n_faces();
        let ni = m.n_internal();
        let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
        let sf = m.mesh.face_areas();
        let vol = m.mesh.cell_volumes();
        let t_ref = self.reference;
        let (cl, cg) = (self.liquid.rho_cp(), self.gas.rho_cp());
        // surface normals for the laminate conductivity
        let ga = grad::least_squares(m, alpha);
        let normal = |c: usize| {
            let a = alpha.cells[c];
            if a <= 1e-8 || a >= 1.0 - 1e-8 {
                return [0.0; 3];
            }
            let g = ga[c];
            let len = dot(g, g).sqrt();
            // a gradient smaller than one cell's worth over the domain carries no direction
            let h = vol[c].cbrt();
            if len * h < 1e-6 {
                [0.0; 3]
            } else {
                [g[0] / len, g[1] / len, g[2] / len]
            }
        };
        let normals: Vec<[f64; 3]> = (0..n).map(normal).collect();
        // Laws of the temperature ([`super::laws`]), at each cell's temperature as the step
        // starts: the conductivities of the fluids, and the specific heats through the
        // enthalpies (the secant c̄ = h/(T − T_ref) in the convection, the tangent c_p in the
        // time term, and the enthalpy itself for the old state).
        let laws = self.laws.clone();
        let cond_law = laws.as_ref().filter(|l| l.conductivity_acts());
        let cap_law = laws.as_ref().filter(|l| l.specific_heat_acts());
        let (kl_cell, kg_cell): (Vec<f64>, Vec<f64>) = match cond_law {
            Some(l) => (0..n).map(|c| (l.conductivity(0, self.t.cells[c], self.liquid.k), l.conductivity(1, self.t.cells[c], self.gas.k))).unzip(),
            None => (Vec::new(), Vec::new()),
        };
        let (rho_l, rho_g, cp_l0, cp_g0) = (self.liquid.rho, self.gas.rho, self.liquid.cp, self.gas.cp);
        // ρ c̄ of the liquid and the gas at temperature `t`
        let secant = |t: f64| -> (f64, f64) {
            match cap_law {
                Some(l) => (rho_l * l.secant_specific_heat(0, t, cp_l0), rho_g * l.secant_specific_heat(1, t, cp_g0)),
                None => (cl, cg),
            }
        };
        let secant_cells: Vec<(f64, f64)> = if cap_law.is_some() { self.t.cells.iter().map(|&t| secant(t)).collect() } else { Vec::new() };
        // ρ c_p of the mixture at each cell's tangent specific heat, at fraction `a`
        let tangent = |c: usize, a: f64| -> f64 {
            let l = cap_law.expect("a specific heat law");
            let a = a.clamp(0.0, 1.0);
            a * rho_l * l.specific_heat(0, self.t.cells[c], cp_l0) + (1.0 - a) * rho_g * l.specific_heat(1, self.t.cells[c], cp_g0)
        };
        let capacity_now = |c: usize| -> f64 {
            if cap_law.is_some() {
                tangent(c, alpha.cells[c])
            } else {
                self.capacity(alpha.cells[c])
            }
        };
        let eddy: Vec<f64> = match nut {
            Some(nut) => (0..n).map(|c| capacity_now(c) * nut[c].max(0.0) / self.turbulent_prandtl).collect(),
            None => vec![0.0; n],
        };
        let k_dir = |c: usize, e: [f64; 3]| {
            let (kl, kg) = if cond_law.is_some() { (kl_cell[c], kg_cell[c]) } else { (self.liquid.k, self.gas.k) };
            self.directional_conductivity_of(alpha.cells[c], normals[c], e, kl, kg) + eddy[c]
        };

        let mut a = LduMatrix::zeros(m);
        let theta_old: Vec<f64> = self.t.cells.iter().map(|t| t - t_ref).collect();
        for c in 0..n {
            let v_old = vol_old.map_or(vol[c], |v| v[c]);
            if let Some(l) = cap_law {
                // E = C* θ + R*: the old state's enthalpy less the part of the new state that
                // does not change with θ (zero for a constant specific heat)
                let (a_new, a_old, t) = (alpha.cells[c].clamp(0.0, 1.0), alpha_old[c].clamp(0.0, 1.0), self.t.cells[c]);
                let (hl, hg) = (l.enthalpy(0, t, cp_l0), l.enthalpy(1, t, cp_g0));
                let th = t - t_ref;
                let cstar = tangent(c, a_new);
                let r_star = a_new * rho_l * (hl - l.specific_heat(0, t, cp_l0) * th) + (1.0 - a_new) * rho_g * (hg - l.specific_heat(1, t, cp_g0) * th);
                let e_old = (a_old * rho_l * hl + (1.0 - a_old) * rho_g * hg) * v_old;
                a.diag[c] = cstar * vol[c] / dt;
                a.source[c] = (e_old - r_star * vol[c]) / dt;
                continue;
            }
            a.diag[c] = self.capacity(alpha.cells[c]) * vol[c] / dt;
            a.source[c] = self.capacity(alpha_old[c]) * v_old * theta_old[c] / dt;
        }
        // the heat capacity flux of each face: what the α step moved (with specific heats that
        // follow a law, the secant ρ c̄ of the upwind side: the enthalpy flux ρ φ h = ρ c̄ θ φ)
        let bcs = self.bcs.clone();
        let fe_with = |f: usize, c: (f64, f64)| c.1 * flux[f] + (c.0 - c.1) * alpha_flux[f];
        let fe = |f: usize| -> f64 {
            if cap_law.is_none() {
                return fe_with(f, (cl, cg));
            }
            let p = own[f];
            let fp = fe_with(f, secant_cells[p]);
            if fp >= 0.0 {
                return fp;
            }
            if f < ni {
                return fe_with(f, secant_cells[nb[f]]).min(0.0);
            }
            // fluid coming in through a boundary brings the boundary's temperature
            match bcs[m.face_patch[f - ni]] {
                HeatBc::Temperature(tb) | HeatBc::Opening(tb) => fe_with(f, secant(tb)).min(0.0),
                _ => fp,
            }
        };
        let mut boundary_heat = 0.0;
        let mut convected = 0.0;
        let mut wall_coef = vec![0.0; nf - ni];
        let mut face_k = vec![0.0; nf - ni];
        for f in 0..nf {
            let s = sf[f];
            let area = dot(s, s).sqrt();
            if area == 0.0 {
                continue;
            }
            let e = [s[0] / area, s[1] / area, s[2] / area];
            let d = m.delta[f];
            let ds = dot(d, s);
            let p = own[f];
            let fl = fe(f);
            if f < ni {
                let q = nb[f];
                // conduction: harmonic mean of the two cells' conductivities along the face
                let w = m.weight[f];
                let (kp, kq) = (k_dir(p, e), k_dir(q, e));
                let kf = if kp > 0.0 && kq > 0.0 { 1.0 / ((1.0 - w) / kp + w / kq) } else { 0.0 };
                let coef = if ds > 0.0 { kf * dot(s, s) / ds } else { 0.0 };
                a.diag[p] += coef;
                a.diag[q] += coef;
                a.upper[f] -= coef;
                a.lower[f] -= coef;
                // convection, upwind
                if fl >= 0.0 {
                    a.diag[p] += fl;
                    a.lower[f] -= fl;
                } else {
                    a.upper[f] += fl;
                    a.diag[q] -= fl;
                }
                continue;
            }
            let b = f - ni;
            let patch = m.face_patch[b];
            if m.mesh.patches()[patch].kind == PatchKind::Empty {
                continue;
            }
            // a no-slip wall face takes the wall law's eddy conductivity, the other boundary faces
            // their cell's
            let kb = match wall_nut.and_then(|w| w.get(b)).copied().filter(|v| v.is_finite()) {
                Some(w) => self.directional_conductivity(alpha.cells[p], normals[p], e) + self.capacity(alpha.cells[p]) * w.max(0.0) / self.turbulent_prandtl,
                None => k_dir(p, e),
            };
            face_k[b] = kb;
            let coef = if ds > 0.0 { kb * dot(s, s) / ds } else { 0.0 };
            match self.bcs[patch] {
                HeatBc::Temperature(tb) => {
                    let th = tb - t_ref;
                    a.diag[p] += coef;
                    a.source[p] += coef * th;
                    wall_coef[b] = coef;
                    if fl >= 0.0 {
                        a.diag[p] += fl;
                    } else {
                        a.source[p] -= fl * th;
                    }
                }
                HeatBc::HeatFlux(q) => {
                    a.source[p] += q * area;
                    if fl >= 0.0 {
                        a.diag[p] += fl;
                    }
                }
                HeatBc::Adiabatic => {
                    if fl >= 0.0 {
                        a.diag[p] += fl;
                    }
                }
                HeatBc::Opening(tb) => {
                    if fl >= 0.0 {
                        a.diag[p] += fl;
                    } else {
                        a.source[p] -= fl * (tb - t_ref);
                    }
                }
            }
        }
        self.face_k = face_k;
        let mut theta = theta_old.clone();
        let ctl = Controls { tolerance: 1e-13, rel_tol: 0.0, max_iter: 1000 };
        // Evaporation and condensation (see `super::lee`): what this step's α step converted
        // beyond what the last solve took for it, explicitly, and the latent heat of the next
        // rates ṁ = K (T − T_sat) implicitly, on the branch (evaporating or condensing) of the
        // cell's new temperature.
        let mut lee_rates: Option<(Vec<f64>, Vec<f64>)> = None;
        let info = match self.lee.as_ref() {
            None => solve::solve(&a, m, &mut theta, &ctl),
            Some(l) => {
                for c in 0..n {
                    a.source[c] -= l.latent_heat * (l.converted[c] - l.pending[c]) / dt;
                }
                let t_sat = l.saturation_temperatures(n, p_abs);
                let th_sat: Vec<f64> = t_sat.iter().map(|t| t - t_ref).collect();
                let (diag0, source0) = (a.diag.clone(), a.source.clone());
                let mut evaporating: Vec<bool> = (0..n).map(|c| theta_old[c] >= th_sat[c]).collect();
                let mut slope = vec![0.0; n];
                let mut pass = 0;
                let info = loop {
                    for c in 0..n {
                        slope[c] = l.slope(alpha.cells[c], t_sat[c], evaporating[c], self.liquid.rho, self.gas.rho);
                        let k = l.latent_heat * slope[c] * vol[c];
                        a.diag[c] = diag0[c] + k;
                        a.source[c] = source0[c] + k * th_sat[c];
                    }
                    let info = solve::solve(&a, m, &mut theta, &ctl);
                    pass += 1;
                    let mut switched = false;
                    for c in 0..n {
                        let e = theta[c] >= th_sat[c];
                        if e != evaporating[c] {
                            evaporating[c] = e;
                            switched = true;
                        }
                    }
                    if !switched || pass == 4 {
                        break info;
                    }
                };
                // the rates of the slopes this solve used, whose latent heat it took
                let raw: Vec<f64> = (0..n).map(|c| slope[c] * (theta[c] - th_sat[c])).collect();
                lee_rates = Some((raw, t_sat));
                info
            }
        };
        // what crossed the boundary with this solution
        for f in ni..nf {
            let b = f - ni;
            let patch = m.face_patch[b];
            if m.mesh.patches()[patch].kind == PatchKind::Empty {
                continue;
            }
            let p = own[f];
            let fl = fe(f);
            let area = dot(sf[f], sf[f]).sqrt();
            match self.bcs[patch] {
                HeatBc::Temperature(tb) => {
                    let th = tb - t_ref;
                    let q = wall_coef[b] * (th - theta[p]);
                    boundary_heat += q * dt;
                    self.wall_flux[b] = q / area.max(1e-300);
                    convected -= fl * if fl >= 0.0 { theta[p] } else { th } * dt;
                }
                HeatBc::HeatFlux(q) => {
                    boundary_heat += q * area * dt;
                    self.wall_flux[b] = q;
                    if fl >= 0.0 {
                        convected -= fl * theta[p] * dt;
                    }
                }
                HeatBc::Adiabatic => {
                    self.wall_flux[b] = 0.0;
                    if fl >= 0.0 {
                        convected -= fl * theta[p] * dt;
                    }
                }
                HeatBc::Opening(tb) => {
                    self.wall_flux[b] = f64::NAN;
                    convected -= fl * if fl >= 0.0 { theta[p] } else { tb - t_ref } * dt;
                }
            }
        }
        self.boundary_heat += boundary_heat;
        self.convected_in += convected;
        if let Some(l) = self.lee.as_mut() {
            // vapour that crossed the boundary (its latent heat left with it)
            let out: f64 = (ni..nf).map(|f| flux[f] - alpha_flux[f]).sum();
            l.vapour_outflow += self.gas.rho * out * dt;
        }
        for c in 0..n {
            self.t.cells[c] = theta[c] + t_ref;
        }
        if let (Some(l), Some((raw, t_sat))) = (self.lee.as_mut(), lee_rates) {
            l.set_rates(&alpha.cells, &raw, &self.t.cells, &t_sat, vol, dt, ph);
        }
        self.refresh_boundary(m, Some(flux));
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        for &t in &self.t.cells {
            lo = lo.min(t);
            hi = hi.max(t);
        }
        self.last = HeatStats { iterations: info.iterations, residual: info.final_residual, min: lo, max: hi };
        self.last
    }

    /// Boundary values for output and the next step: the given temperature, the temperature a
    /// given heat flux needs across the half cell, the cell's own at adiabatic faces and
    /// outflow, and an opening's at inflow (`flux`: the face fluxes; None: as outflow).
    pub fn refresh_boundary(&mut self, m: &FvMesh, flux: Option<&[f64]>) {
        let ni = m.n_internal();
        let own = m.mesh.owner();
        let sf = m.mesh.face_areas();
        for f in ni..m.mesh.n_faces() {
            let b = f - ni;
            let patch = m.face_patch[b];
            let p = own[f];
            let tp = self.t.cells[p];
            self.t.boundary[b] = match self.bcs[patch] {
                HeatBc::Temperature(v) => v,
                HeatBc::HeatFlux(q) => {
                    // the temperature that drives q across the half cell next to the wall
                    let s = sf[f];
                    let area = dot(s, s).sqrt();
                    let dn = if area > 0.0 { dot(m.delta[f], s) / area } else { 0.0 };
                    let k = if self.face_k[b] > 0.0 { self.face_k[b] } else { self.liquid.k };
                    tp + q * dn / k
                }
                HeatBc::Adiabatic => tp,
                HeatBc::Opening(v) => match flux {
                    Some(fl) if fl[f] < 0.0 => v,
                    _ => tp,
                },
            };
        }
    }

    /// Add the Boussinesq force inside each fluid to the gravity face fluxes `phig` of the
    /// pressure equation: −(g·x_f) (ρ′_N − ρ′_P) |S|²/(d·S) rAU_f, with
    /// ρ′ = −(α ρ_l β_l + (1 − α) ρ_g β_g)(T − T₀), the form of the gravity term (see the module
    /// documentation). `ghf` holds g·x at the face centres.
    pub fn add_buoyancy_flux(&self, m: &FvMesh, alpha: &[f64], ghf: &[f64], r_auf: &[f64], phig: &mut [f64]) {
        let Some(t0) = self.buoyancy else {
            return;
        };
        let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
        let sf = m.mesh.face_areas();
        let (bl, bg) = (self.liquid.rho * self.liquid.beta, self.gas.rho * self.gas.beta);
        let rho_prime: Vec<f64> = (0..m.n_cells())
            .map(|c| {
                let a = alpha[c].clamp(0.0, 1.0);
                -(a * bl + (1.0 - a) * bg) * (self.t.cells[c] - t0)
            })
            .collect();
        for f in 0..m.n_internal() {
            let s = sf[f];
            let ds = dot(m.delta[f], s);
            if ds <= 0.0 {
                continue;
            }
            let coef = dot(s, s) / ds;
            phig[f] -= ghf[f] * (rho_prime[nb[f]] - rho_prime[own[f]]) * coef * r_auf[f];
        }
    }

    /// The state to redo a step or continue a run.
    pub fn state(&self) -> HeatState {
        HeatState {
            t: self.t.cells.clone(),
            t_boundary: self.t.boundary.clone(),
            boundary_heat: self.boundary_heat,
            convected_in: self.convected_in,
            lee: self.lee.as_ref().map(|l| l.state()),
        }
    }

    /// Put back a state from [`VofHeat::state`].
    pub fn set_state(&mut self, s: &HeatState) {
        self.t.cells.clone_from(&s.t);
        if s.t_boundary.len() == self.t.boundary.len() {
            self.t.boundary.clone_from(&s.t_boundary);
        }
        self.boundary_heat = s.boundary_heat;
        self.convected_in = s.convected_in;
        if let (Some(l), Some(ls)) = (self.lee.as_mut(), &s.lee) {
            l.set_state(ls);
        }
    }

    /// Lines for the run notes: the temperature range, the heat through the boundaries and the
    /// energy balance, and the evaporation and condensation.
    pub fn report(&self, m: &FvMesh, alpha: &[f64]) -> Vec<String> {
        let mut v = vec![];
        let (err, rel) = self.energy_error(m, alpha);
        v.push(format!(
            "heat (free surface): temperature {:.2} K to {:.2} K; heat in through walls and inlets {:.4e} W now, {:.4e} J since the start; energy balance error {:.2e} J ({:.1e} of the energy turned over)",
            self.last.min,
            self.last.max,
            self.wall_heat_flow(m),
            self.boundary_heat,
            err,
            rel.abs()
        ));
        if let Some(t0) = self.buoyancy {
            v.push(format!("heat (free surface): Boussinesq buoyancy inside each fluid about {t0:.2} K"));
        }
        if let Some(l) = &self.lee {
            v.extend(l.report());
        }
        v
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn water() -> FluidHeat {
        FluidHeat { rho: 998.2, cp: 4182.0, k: 0.598, beta: 2.07e-4 }
    }

    fn air() -> FluidHeat {
        FluidHeat { rho: 1.225, cp: 1005.0, k: 0.0253, beta: 1.0 / 288.15 }
    }

    #[test]
    fn the_laminate_rule_gives_series_across_and_parallel_along_the_layers() {
        let m = crate::FvMesh::new(
            fluidcraft_mesh::block::BlockMesh::new_2d(2, 2, [0.0, 0.0], [1.0, 1.0], 0.1)
                .side(0, "a", PatchKind::Wall)
                .side(1, "b", PatchKind::Wall)
                .side(2, "c", PatchKind::Wall)
                .side(3, "d", PatchKind::Wall)
                .build()
                .unwrap(),
        );
        let h = VofHeat::new(&m, water(), air(), vec![HeatBc::Adiabatic; m.mesh.patches().len()], 300.0, 300.0).unwrap();
        let (kl, kg) = (0.598, 0.0253);
        let up = [0.0, 1.0, 0.0];
        let side = [1.0, 0.0, 0.0];
        // across the layers: the series value; along them: the parallel one
        let series = 1.0 / (0.5 / kl + 0.5 / kg);
        assert!((h.directional_conductivity(0.5, up, up) - series).abs() < 1e-12);
        assert!((h.directional_conductivity(0.5, up, side) - 0.5 * (kl + kg)).abs() < 1e-12);
        // pure fluids are themselves whatever the direction
        assert!((h.directional_conductivity(1.0, [0.0; 3], side) - kl).abs() < 1e-12);
        assert!((h.directional_conductivity(0.0, up, up) - kg).abs() < 1e-12);
        // without a direction: between the bounds
        let k = h.directional_conductivity(0.5, [0.0; 3], up);
        assert!(k > series && k < 0.5 * (kl + kg));
    }

    /// One water cell on a heated wall (its side "a"), one step, with the eddy viscosity of a RANS
    /// run: what the wall face conducts with. Returns the wall's heat flux (W/m²), the cell's
    /// temperature (K), the temperature at a wall of the given heat flux (K) and the distance from
    /// the cell centre to the wall (m).
    fn heated_wall_cell(nut: Option<f64>, wall_nut: Option<f64>, fixed: bool) -> (f64, f64, f64, f64) {
        let m = crate::FvMesh::new(
            fluidcraft_mesh::block::BlockMesh::new_2d(1, 1, [0.0, 0.0], [1.0, 1.0], 0.1)
                .side(0, "a", PatchKind::Wall)
                .side(1, "b", PatchKind::Wall)
                .side(2, "c", PatchKind::Wall)
                .side(3, "d", PatchKind::Wall)
                .build()
                .unwrap(),
        );
        let wall = m.mesh.patches().iter().position(|p| p.name == "a").unwrap();
        let mut bcs = vec![HeatBc::Adiabatic; m.mesh.patches().len()];
        bcs[wall] = if fixed { HeatBc::Temperature(350.0) } else { HeatBc::HeatFlux(1000.0) };
        let mut h = VofHeat::new(&m, water(), air(), bcs, 300.0, 300.0).unwrap();
        let ni = m.n_internal();
        let nf = m.mesh.n_faces();
        let alpha = ScalarField::uniform(&m, "alpha", 1.0, Bc::ZeroGradient);
        let ph = Phases::water_air();
        let nut = nut.map(|v| vec![v]);
        // the wall law's eddy viscosity on the wall's face, NaN on the others
        let wall_nut = wall_nut.map(|v| {
            let mut w = vec![f64::NAN; nf - ni];
            for f in m.mesh.patches()[wall].faces() {
                w[f - ni] = v;
            }
            w
        });
        h.solve(&m, &[1.0], None, &alpha, &vec![0.0; nf], &vec![0.0; nf], nut.as_deref(), wall_nut.as_deref(), None, &ph, 10.0);
        let f = m.mesh.patches()[wall].faces().next().unwrap();
        let s = m.mesh.face_areas()[f];
        let dn = dot(m.delta[f], s) / dot(s, s).sqrt();
        (h.wall_flux[f - ni], h.t.cells[0], h.t.boundary[f - ni], dn)
    }

    #[test]
    fn a_no_slip_wall_conducts_with_the_wall_laws_eddy_viscosity_not_the_wall_cells() {
        // Pr_t = 0.85; the wall cell's ν_t (the cell centre in the log layer) is far above the
        // wall law's ν_w − ν
        let (cell_nut, law_nut) = (1.0e-3, 2.0e-5);
        let eddy = |nu_t: f64| water().rho_cp() * nu_t / 0.85;
        let k = water().k;
        // the heat flux of a wall at 350 K into water at 300 K of conductivity `kb` on a half cell
        // of distance `dn`, after one implicit step of 10 s: q = kb (T_w − T_P)/dn with the cell
        // heated by what came in
        let step = |kb: f64, dn: f64| {
            let (c_v, coef) = (water().rho_cp() * 0.1, kb * 0.1 / dn);
            let t_p = (c_v / 10.0 * 300.0 + coef * 350.0) / (c_v / 10.0 + coef);
            (kb * (350.0 - t_p) / dn, t_p)
        };
        let (q_lam, t_lam, _, dn) = heated_wall_cell(None, None, true);
        assert!((dn - 0.5).abs() < 1e-12, "{dn}");
        let (q, t) = step(k, dn);
        assert!((q_lam / q - 1.0).abs() < 1e-9 && (t_lam / t - 1.0).abs() < 1e-9, "laminar {q_lam} {t_lam} against {q} {t}");
        // the wall law's value at the wall face, whatever the cell's ν_t
        let (q_wall, t_wall, _, _) = heated_wall_cell(Some(cell_nut), Some(law_nut), true);
        let (q, t) = step(k + eddy(law_nut), dn);
        assert!((q_wall / q - 1.0).abs() < 1e-9 && (t_wall / t - 1.0).abs() < 1e-9, "wall law {q_wall} {t_wall} against {q} {t}");
        // no wall-law value (every boundary face takes its cell's): the cell's ν_t over the half
        // cell, many times the flux of the wall law
        let (q_cell, _, _, _) = heated_wall_cell(Some(cell_nut), None, true);
        let (q, _) = step(k + eddy(cell_nut), dn);
        assert!((q_cell / q - 1.0).abs() < 1e-9, "cell {q_cell} against {q}");
        assert!(q_cell > 5.0 * q_wall, "{q_cell} against {q_wall}");
        // a resolved sublayer (ν_w = ν, no eddy part) is the laminar wall, whatever the cell's ν_t
        let (q_low, _, _, _) = heated_wall_cell(Some(cell_nut), Some(0.0), true);
        assert!((q_low / q_lam - 1.0).abs() < 1e-9, "{q_low} against {q_lam}");
        // NaN is no wall-law value: the cell's
        let (q_nan, _, _, _) = heated_wall_cell(Some(cell_nut), Some(f64::NAN), true);
        assert!((q_nan / q_cell - 1.0).abs() < 1e-12, "{q_nan} against {q_cell}");
    }

    #[test]
    fn the_temperature_a_given_heat_flux_leaves_at_the_wall_uses_the_wall_laws_conductivity_too() {
        let (cell_nut, law_nut) = (1.0e-3, 2.0e-5);
        let kb = |nu_t: f64| water().k + water().rho_cp() * nu_t / 0.85;
        // the wall's temperature is the cell's plus q d/k of the wall face
        let (_, t_p, t_w, dn) = heated_wall_cell(Some(cell_nut), Some(law_nut), false);
        assert!((t_w - t_p - 1000.0 * dn / kb(law_nut)).abs() < 1e-9, "{t_w} {t_p}");
        let (_, t_p, t_w_cell, dn) = heated_wall_cell(Some(cell_nut), None, false);
        assert!((t_w_cell - t_p - 1000.0 * dn / kb(cell_nut)).abs() < 1e-9, "{t_w_cell} {t_p}");
        // the wall law's conductivity is much lower, so the wall is much hotter than the cell
        let (_, t_p, t_w, _) = heated_wall_cell(Some(cell_nut), Some(law_nut), false);
        assert!(t_w - t_p > 10.0 * (t_w_cell - t_p), "{} against {}", t_w - t_p, t_w_cell - t_p);
    }
}
