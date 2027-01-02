// SPDX-License-Identifier: AGPL-3.0-or-later
//! RANS turbulence models. A model gives the eddy viscosity ν_t that the momentum equation
//! adds to ν, and solves its own transport equations once per outer iteration, after the
//! pressure correction, with the new fluxes.
//!
//! * [`sst`]: k-ω SST (Menter, Kuntz & Langtry 2003), optionally with [`gamma`], Menter's
//!   one-equation γ transition model (2015), or with [`gamma_re_theta`], the four-equation
//!   γ-Re_θ transition model of Langtry & Menter (2009).
//! * [`ebke`]: the elliptic-blending k-ε model (Billard & Laurence 2012), resolved to the wall.
//! * [`sa`]: Spalart–Allmaras (SA-noft2).
//! * [`rke`]: realizable k-ε (Shih et al. 1995), two-layer near walls.
//! * [`ke`]: standard k-ε (Launder & Spalding 1974) and RNG k-ε (Yakhot et al. 1992), with the
//!   realizable model's wall treatments, optionally with Kato–Launder production.
//! * [`kw`]: Wilcox's 2006 k-ω.
//! * [`les`]: large-eddy simulation, the subgrid models WALE, Smagorinsky and dynamic
//!   Smagorinsky.
//! * [`des`]: detached-eddy simulation (DES, DDES, IDDES) on SST and Spalart–Allmaras.
//! * [`sas`]: scale-adaptive simulation on SST (SST-SAS, Menter & Egorov 2010).
//! * [`qcr`]: the quadratic constitutive relation (Spalart 2000) for SA and SST.
//! * [`rough`]: rough walls (equivalent sand grain, roughness length) for the RANS models.
//! * [`curvature`]: the curvature correction of SST and Spalart–Allmaras (Spalart & Shur 1997):
//!   their production follows the rotation and curvature of the streamlines.
//! * [`earsm`]: the explicit algebraic Reynolds stress model of Hellsten (2005) on Wallin &
//!   Johansson (2000), a k-ω model with anisotropic stresses.
//! * [`rsm`]: the SSG/LRR-ω Reynolds stress transport model (Eisfeld et al. 2016),
//!   experimental. What the two share is in [`stress`]; their stress beyond the eddy
//!   viscosity reaches the momentum equation through [`RansModel::stress_force`].
//!
//! A model implements [`RansModel`] and is built by [`Turbulence::new`] from its [`Model`]
//! name. What the models share lives here and in [`wall`]: wall distance, the wall faces with
//! the friction velocity from the wall law, the [`WallTreatment`], inflow values
//! ([`Inflow`]), strain and vorticity, and [`solve_transport`] for one bounded transport
//! equation. Two defaults of the trait a model may override: the law of the wall
//! ([`RansModel::wall_law`], Spalding's) and the eddy viscosity on the faces of the momentum
//! equation ([`RansModel::face_nut`], the cell values interpolated).

#![allow(clippy::needless_range_loop)]

pub mod curvature;
pub mod des;
pub mod earsm;
pub mod ebke;
pub mod gamma;
pub mod gamma_re_theta;
pub mod ke;
pub mod kw;
pub mod les;
pub mod qcr;
pub mod rke;
pub mod rough;
pub mod rsm;
pub mod sa;
pub mod sas;
pub mod sst;
pub mod stress;
pub mod wall;

use crate::field::ScalarField;
use crate::matrix::LduMatrix;
use crate::ops::{self, Convection, TimeScheme};
use crate::solve::{self, Controls};
use crate::{FvMesh, V3};
use fluidcraft_case::checkpoint::{CheckpointError, Reader, Writer};
use std::borrow::Cow;
use std::sync::Arc;

pub use sst::KOmegaSst;
pub use wall::{wall_distance, Spalding, WallFace, WallLaw, WallState, WallTreatment, WallValues, NO_WALL};

/// β* = C_μ of the k-ω family.
pub const BETA_STAR: f64 = 0.09;
/// C_μ of the k-ε family (equal to β*).
pub const C_MU: f64 = 0.09;
/// von Kármán constant.
pub const KAPPA: f64 = 0.41;

/// The RANS models, by name.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Model {
    /// k-ω SST (Menter, Kuntz & Langtry 2003).
    KOmegaSst,
    /// k-ω SST with Menter's one-equation γ transition model (Menter et al. 2015): laminar
    /// boundary layers and where they turn turbulent.
    KOmegaSstGamma,
    /// k-ω SST with the four-equation γ-Re_θ transition model of Langtry & Menter (2009;
    /// [`gamma_re_theta`]): intermittency and the transported onset Reynolds number, with
    /// separation-induced transition.
    KOmegaSstGammaReTheta,
    /// Spalart–Allmaras, one equation for ν̃.
    SpalartAllmaras,
    /// Realizable k-ε (Shih et al. 1995), two-layer near walls.
    RealizableKEpsilon,
    /// Standard k-ε (Launder & Spalding 1974), two-layer near walls ([`ke`]); `kato_launder`:
    /// production ν_t S Ω (Kato & Launder 1993).
    StandardKEpsilon { kato_launder: bool },
    /// RNG k-ε (Yakhot et al. 1992), two-layer near walls ([`ke`]).
    RngKEpsilon { kato_launder: bool },
    /// Standard k-ω (Wilcox 2006).
    KOmega,
    /// Large-eddy simulation with a subgrid model ([`les`]).
    Les(les::Subgrid),
    /// Detached-eddy simulation on k-ω SST ([`des`]).
    SstDes(des::Variant),
    /// Detached-eddy simulation on Spalart–Allmaras ([`des`]).
    SaDes(des::Variant),
    /// Scale-adaptive simulation on k-ω SST ([`sas`]).
    SstSas,
    /// The explicit algebraic Reynolds stress model, k-ω (Hellsten 2005; [`earsm`]).
    Earsm,
    /// The SSG/LRR-ω Reynolds stress transport model (Eisfeld et al. 2016; [`rsm`]).
    SsgLrrRsm,
    /// The elliptic-blending k-ε model (Billard & Laurence 2012; [`ebke`]), resolved to the
    /// wall.
    EllipticBlendingKEpsilon,
}

impl Model {
    pub fn label(self) -> &'static str {
        match self {
            Model::KOmegaSst => "k-ω SST (Menter 2003)",
            Model::KOmegaSstGamma => "k-ω SST with γ transition (Menter 2015)",
            Model::KOmegaSstGammaReTheta => "k-ω SST with γ-Re_θ transition (Langtry & Menter 2009)",
            Model::SpalartAllmaras => "Spalart–Allmaras",
            Model::RealizableKEpsilon => "Realizable k-ε (two-layer)",
            Model::StandardKEpsilon { kato_launder: false } => "Standard k-ε (two-layer)",
            Model::StandardKEpsilon { kato_launder: true } => "Standard k-ε (two-layer), Kato–Launder production",
            Model::RngKEpsilon { kato_launder: false } => "RNG k-ε (two-layer)",
            Model::RngKEpsilon { kato_launder: true } => "RNG k-ε (two-layer), Kato–Launder production",
            Model::KOmega => "Standard k-ω (Wilcox 2006)",
            Model::Les(les::Subgrid::Wale) => "LES, WALE (Nicoud & Ducros 1999)",
            Model::Les(les::Subgrid::Smagorinsky) => "LES, Smagorinsky with van Driest damping",
            Model::Les(les::Subgrid::DynamicSmagorinsky) => "LES, dynamic Smagorinsky (Germano 1991, Lilly 1992)",
            Model::SstDes(des::Variant::Des) => "SST-DES (Strelets 2001)",
            Model::SstDes(des::Variant::Ddes) => "SST-DDES (Gritskevich et al. 2012)",
            Model::SstDes(des::Variant::Iddes) => "SST-IDDES (Gritskevich et al. 2012)",
            Model::SaDes(des::Variant::Des) => "SA-DES (Spalart et al. 1997)",
            Model::SaDes(des::Variant::Ddes) => "SA-DDES (Spalart et al. 2006)",
            Model::SaDes(des::Variant::Iddes) => "SA-IDDES (Shur et al. 2008)",
            Model::SstSas => "SST-SAS (Menter & Egorov 2010)",
            Model::Earsm => "EARSM k-ω (Hellsten 2005)",
            Model::SsgLrrRsm => "SSG/LRR-ω Reynolds stress model (Eisfeld et al. 2016), experimental",
            Model::EllipticBlendingKEpsilon => "Elliptic-blending k-ε (Billard & Laurence 2012)",
        }
    }

    /// The model a physics continuum's turbulence choice runs, LES and DES with the default
    /// scale-resolving settings ([`crate::scale_resolving::model_of`]); `None` for laminar flow
    /// and for inviscid flow (the density-based solver's).
    pub fn of(t: fluidcraft_case::setup::Turbulence) -> Option<Model> {
        use fluidcraft_case::setup::Turbulence;
        match t {
            Turbulence::KOmegaSst => Some(Model::KOmegaSst),
            Turbulence::KOmegaSstGamma => Some(Model::KOmegaSstGamma),
            Turbulence::KOmegaSstGammaReTheta => Some(Model::KOmegaSstGammaReTheta),
            Turbulence::SpalartAllmaras => Some(Model::SpalartAllmaras),
            Turbulence::RealizableKEpsilon => Some(Model::RealizableKEpsilon),
            Turbulence::StandardKEpsilon => Some(Model::StandardKEpsilon { kato_launder: false }),
            Turbulence::RngKEpsilon => Some(Model::RngKEpsilon { kato_launder: false }),
            Turbulence::KOmega => Some(Model::KOmega),
            Turbulence::KOmegaSstSas => Some(Model::SstSas),
            Turbulence::KOmegaEarsm => Some(Model::Earsm),
            Turbulence::SsgLrrRsm => Some(Model::SsgLrrRsm),
            Turbulence::EllipticBlendingKEpsilon => Some(Model::EllipticBlendingKEpsilon),
            Turbulence::Les | Turbulence::Des => crate::scale_resolving::model_of(t, &Default::default()),
            Turbulence::Laminar | Turbulence::Inviscid => None,
        }
    }

    /// A scale-resolving model (LES, DES or SAS): it resolves eddies through time and needs a
    /// transient run with a low-dissipation convection scheme.
    pub fn scale_resolving(self) -> bool {
        matches!(self, Model::Les(_) | Model::SstDes(_) | Model::SaDes(_) | Model::SstSas)
    }
}

/// What a case gives a scale-resolving model besides its name: the model constant (C_w or C_s
/// of an LES subgrid model; `None`: the published default) and a convective time scale of the
/// flow (body length over free-stream speed, s), the floor of the hybrid convection's blending
/// function ([`des::hybrid_blend`]). Other models ignore them.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct ScaleResolvingSettings {
    pub constant: Option<f64>,
    pub time_scale: Option<f64>,
}

/// Turbulence of an inflow (or of the initial field), as k (m²/s²) and ω (1/s). Models that
/// carry other quantities convert: ε = β* k ω, ν̃ from the same eddy viscosity ν_t = k/ω.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Inflow {
    pub k: f64,
    pub omega: f64,
}

impl Inflow {
    /// From a turbulence intensity I = u′/U and a viscosity ratio ν_t/ν: k = 3/2 (I U)²,
    /// ω = k / ν_t.
    pub fn from_intensity(speed: f64, intensity: f64, viscosity_ratio: f64, nu: f64) -> Inflow {
        let (k, omega) = freestream(speed, intensity, viscosity_ratio, nu);
        Inflow { k, omega }
    }

    /// Eddy viscosity k/ω, m²/s.
    pub fn nut(&self) -> f64 {
        self.k / self.omega
    }

    /// Dissipation rate ε = β* k ω, m²/s³.
    pub fn epsilon(&self) -> f64 {
        BETA_STAR * self.k * self.omega
    }
}

/// Freestream k and ω from a turbulence intensity and a ratio ν_t / ν.
pub fn freestream(speed: f64, intensity: f64, viscosity_ratio: f64, nu: f64) -> (f64, f64) {
    let k = 1.5 * (intensity * speed).powi(2);
    (k, k / (viscosity_ratio * nu))
}

/// What a patch is, for the turbulence quantities.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum TurbBc {
    /// No-slip wall (fixed or moving): the wall treatment sets the near-wall values.
    Wall,
    /// Given inflow turbulence.
    Inlet(Inflow),
    /// Zero gradient (outlets, symmetry planes, slip walls, overset boundaries).
    ZeroGradient,
    Empty,
}

/// What a model needs from the flow for one update.
pub struct FlowState<'a> {
    pub m: &'a FvMesh,
    /// Convective face fluxes (relative to the mesh when it moves), m³/s.
    pub flux: &'a [f64],
    /// Velocity, with boundary values up to date.
    pub u: &'a [ScalarField; 3],
    /// Velocity gradients in the cells: `grad_u[i][c]` = ∇u_i.
    pub grad_u: &'a [Vec<V3>],
    /// Kinematic viscosity, m²/s: the reference value, which every cell takes where
    /// [`FlowState::nu_cells`] is `None`.
    pub nu: f64,
    /// The molecular kinematic viscosity μ/ρ of every cell, m²/s, when it varies from cell to
    /// cell (a temperature law, a non-Newtonian law, a variable density); `None`: `nu`
    /// everywhere. Models read it through [`FlowState::nu_at`]. A wall face's value is in
    /// [`WallState::nu_mol`].
    pub nu_cells: Option<&'a [f64]>,
    /// (Δt, scheme) of a transient run.
    pub time: Option<(f64, TimeScheme)>,
    /// Cell volumes of the two previous time levels on a moving mesh.
    pub old_volumes: (Option<&'a [f64]>, Option<&'a [f64]>),
    /// Wall distance of each cell, m.
    pub y: &'a [f64],
    /// Wall faces with their friction velocity, y+ and the wall treatment.
    pub wall: &'a WallState,
    /// The convection of the model's equations: bounded second order (limited linear), or
    /// first-order upwind when the numerics ask for it.
    pub convection: Convection,
    /// The curvature correction's factor f_r1 on the production of each cell (None: no
    /// correction), [`curvature`].
    pub curvature: Option<&'a [f64]>,
}

impl FlowState<'_> {
    /// The molecular kinematic viscosity of cell `c`, m²/s.
    #[inline]
    pub fn nu_at(&self, c: usize) -> f64 {
        match self.nu_cells {
            Some(v) => v[c],
            None => self.nu,
        }
    }

    /// Bring the boundary values of `phi`, a quantity that the flow carries, up to date with its gradients `grad` in the cells
    /// ([`ScalarField::update_carried`]).
    pub(crate) fn carry(&self, phi: &mut ScalarField, grad: &[V3]) {
        let ni = self.m.n_internal();
        phi.update_carried(self.m, grad, self.flux, |f| self.wall.position(f - ni).is_some());
    }

    /// The molecular kinematic viscosity at wall face number `i` of [`WallState::faces`], m²/s.
    #[inline]
    pub fn nu_wall(&self, i: usize) -> f64 {
        self.wall.nu_mol_at(i, self.nu)
    }

    /// S² = 2 S_ij S_ij in every cell (S the strain-rate magnitude).
    pub fn strain_rate_squared(&self) -> Vec<f64> {
        strain_rate_squared(self.grad_u, self.m.n_cells())
    }

    /// Ω² = 2 W_ij W_ij in every cell (Ω the vorticity magnitude).
    pub fn vorticity_squared(&self) -> Vec<f64> {
        let g = self.grad_u;
        (0..self.m.n_cells())
            .map(|c| {
                let mut s = 0.0;
                for i in 0..3 {
                    for j in 0..3 {
                        let wij = 0.5 * (g[i][c][j] - g[j][c][i]);
                        s += 2.0 * wij * wij;
                    }
                }
                s
            })
            .collect()
    }
}

/// S² = 2 S_ij S_ij from the velocity gradients.
pub fn strain_rate_squared(grad_u: &[Vec<V3>], n: usize) -> Vec<f64> {
    (0..n)
        .map(|c| {
            let mut s = 0.0;
            for i in 0..3 {
                for j in 0..3 {
                    let sij = 0.5 * (grad_u[i][c][j] + grad_u[j][c][i]);
                    s += 2.0 * sij * sij;
                }
            }
            s
        })
        .collect()
}

/// What a model needs to give the momentum equation the part of its turbulent stress that an
/// eddy viscosity does not carry ([`RansModel::stress_force`]).
pub struct StressFlow<'a> {
    pub m: &'a FvMesh,
    /// Velocity, with boundary values up to date.
    pub u: &'a [ScalarField; 3],
    /// The wall faces with their friction velocity.
    pub wall: &'a WallState,
    /// Wall distance of each cell, m.
    pub y: &'a [f64],
    /// Kinematic viscosity, m²/s.
    pub nu: f64,
    /// The turbulence kind of every patch.
    pub kinds: &'a [TurbBc],
    /// The ratio ρ/ρ_ref of every cell with variable density.
    pub density: Option<&'a [f64]>,
}

/// A RANS turbulence model.
pub trait RansModel: Send + Sync {
    fn model(&self) -> Model;

    /// Solve the model's transport equations once and update ν_t.
    fn update(&mut self, flow: &FlowState);

    /// Eddy viscosity in the cells, m²/s.
    fn nut(&self) -> &[f64];
    fn nut_mut(&mut self) -> &mut Vec<f64>;

    /// Initial residuals of the last solves (the second is 0 for one-equation models).
    fn residuals(&self) -> [f64; 2];

    /// The initial residual of every equation the model solved last, under its variable's name
    /// ("k", "omega", "epsilon", "nu_tilde", "intermittency"): one per transported field, so
    /// Spalart–Allmaras reports one.
    fn equation_residuals(&self) -> Vec<(&str, f64)> {
        self.fields()
            .into_iter()
            .zip(self.residuals())
            .map(|(f, r)| (f.name.as_str(), r))
            .collect()
    }

    /// The transported fields (named "k", "omega", "epsilon", "nu_tilde"), for checkpoints and
    /// time levels.
    fn fields(&self) -> Vec<&ScalarField>;
    fn fields_mut(&mut self) -> Vec<&mut ScalarField>;

    /// Replace the per-cell state of a detached-eddy simulation (the upwind weight σ of the hybrid convection, the
    /// shielding function and the LES region of the last update) by values made elsewhere, the GPU solver's.
    /// Returns whether the model has that state (`false`, the default, for the others).
    fn set_des_state(&mut self, _blend: Vec<f64>, _shielding: Vec<f64>, _les_region: Vec<f64>) -> bool {
        false
    }

    /// Turbulent kinetic energy (m²/s²), if the model has it.
    fn k(&self) -> Option<&[f64]> {
        None
    }
    /// Specific dissipation rate ω (1/s), if the model has or implies it.
    fn omega(&self) -> Option<Cow<'_, [f64]>> {
        None
    }
    /// Dissipation rate ε (m²/s³), if the model has or implies it.
    fn epsilon(&self) -> Option<Cow<'_, [f64]>> {
        None
    }
    /// Spalart–Allmaras' ν̃ (m²/s).
    fn nu_tilde(&self) -> Option<&[f64]> {
        None
    }
    /// Intermittency γ of a transition model (0 laminar to 1 turbulent).
    fn intermittency(&self) -> Option<&[f64]> {
        None
    }
    /// Per-cell values besides [`RansModel::fields`] and ν_t that the next update starts from
    /// (such as an under-relaxed blending factor), by name. A checkpoint stores them, so that a
    /// restart continues exactly. None by default.
    fn state(&self) -> Vec<(&'static str, &[f64])> {
        Vec::new()
    }
    /// The values of [`RansModel::state`], for a restart to restore.
    fn state_mut(&mut self) -> Vec<(&'static str, &mut Vec<f64>)> {
        Vec::new()
    }
    /// Eddy viscosity on every face (m²/s, indexed like the faces) for the diffusion flux of the
    /// momentum equation, or `None` (the default) for the cell values [`RansModel::nut`]
    /// interpolated linearly to the faces. A model whose ν_t is a steep function of a smoother
    /// transported quantity gives better face values from that quantity: Spalart–Allmaras'
    /// ν_t = ν̃ f_v1 grows like y⁴ next to a wall while ν̃ grows like y, so the mean of two cells'
    /// ν_t overstates it on the face between them; that model takes the harmonic mean of ν + ν_t
    /// along the line between the cells instead, the exact flux of its own inner layer. The wall
    /// treatment's viscosity replaces the value on no-slip wall faces. `nu` is the kinematic
    /// viscosity, m²/s.
    fn face_nut(&self, _m: &FvMesh, _nu: f64, _nu_cells: Option<&[f64]>) -> Option<Vec<f64>> {
        None
    }
    /// The law of the wall that gives u_τ, y+ and the momentum wall flux with the `AllYPlus` and
    /// `WallFunctions` treatments: Spalding's ([`Spalding`]) by default. A model whose own
    /// solution of the inner layer is known supplies that, so that the wall shear matches the
    /// velocity profile the model produces above the wall cell.
    fn wall_law(&self) -> Arc<dyn WallLaw> {
        Arc::new(Spalding)
    }
    /// Fields for scenes besides ν_t and the transported ones, as (name, unit, cell values):
    /// the filter width of an LES model, the shielding function and LES region of a DES. None
    /// by default.
    fn output_fields(&self) -> Vec<(&'static str, &'static str, Cow<'_, [f64]>)> {
        Vec::new()
    }
    /// Per-cell upwind weight σ (0 central, 1 upwind) of the hybrid convection of momentum
    /// (Travin et al. 2000), for models that compute one (DES); `None` by default.
    fn convection_blend(&self) -> Option<&[f64]> {
        None
    }
    /// Give the model an extra source (1/s²) in its ω equation, per cell, from now on (`None`:
    /// none): the damping of turbulence at a free-surface interface
    /// (`crate::vof::scale`). Returns whether the model has an ω equation to take it (k-ω SST
    /// and the DES and SAS built on it); the default does not.
    fn set_interface_source(&mut self, _source: Option<Vec<f64>>) -> bool {
        false
    }
    /// Give the model the plants that make and break up its turbulence, from now on
    /// ([`crate::vegetation`]). Returns whether the model has the terms for it (the standard,
    /// RNG and realizable k-ε models, k-ω, k-ω SST without DES or SAS, and EARSM); the default
    /// does not.
    fn set_canopies(&mut self, _canopies: Vec<Arc<crate::vegetation::Canopy>>) -> bool {
        false
    }
    /// Take the case's settings of a scale-resolving model ([`ScaleResolvingSettings`]).
    /// Ignored by default.
    fn configure(&mut self, _settings: &ScaleResolvingSettings) {}
    /// The force per unit mass (m/s²) of the turbulent stress the eddy viscosity [`RansModel::nut`]
    /// does not carry, in every cell: the extra anisotropy of an explicit algebraic stress
    /// model, the transported stresses of a Reynolds stress model less their apparent
    /// viscosity. `None` (the default) for eddy-viscosity models.
    fn stress_force(&self, _flow: &StressFlow) -> Option<Vec<V3>> {
        None
    }
    /// Whether [`RansModel::stress_force`] is the whole turbulent stress less ν_t ∇u (a Reynolds stress model), not what it has
    /// beyond the whole of the eddy viscosity's, ν_t (∇u + (∇u)ᵀ).
    fn gives_the_whole_stress(&self) -> bool {
        false
    }
    /// One line for the run's output about the model's state, if it has something to say
    /// (the Reynolds stress models: how anisotropic the stresses got). None by default.
    fn summary(&self) -> Option<String> {
        None
    }
    /// Under-relaxation of the model's equations.
    fn set_relaxation(&mut self, alpha: f64);
    /// The under-relaxation of the model's equations, for models that under-relax them.
    fn relaxation(&self) -> Option<f64> {
        None
    }
    /// The model itself, for model-specific output (e.g. SST's F1).
    fn as_any(&self) -> &dyn std::any::Any;
}

/// A model with the wall data it shares with the flow.
pub struct Turbulence {
    pub model: Box<dyn RansModel>,
    /// Wall distance of each cell, m.
    pub y: Vec<f64>,
    pub wall: WallState,
    /// The convection of the model's equations ([`FlowState::convection`]).
    pub convection: Convection,
    /// The curvature correction of SST and Spalart–Allmaras (None: off), [`curvature`].
    pub curvature: Option<curvature::Curvature>,
    /// The quadratic constitutive relation of SA and SST (None: off), [`qcr`].
    pub qcr: Option<qcr::Qcr>,
    /// The molecular viscosity of every cell and boundary face when it varies (None: the
    /// scalar `nu` everywhere), set by the flow before each update ([`Turbulence::set_local_nu`]).
    pub local_nu: Option<LocalNu>,
    /// What the fields started from.
    start: Inflow,
}

/// The molecular kinematic viscosity μ/ρ where it varies from place to place (m²/s): a
/// temperature law of the viscosity, a non-Newtonian law, a density that follows the
/// temperature or composition. The turbulence models take their ν from it cell by cell and the
/// wall treatment from the boundary value of each wall face.
#[derive(Clone, Debug, Default)]
pub struct LocalNu {
    /// In every cell.
    pub cells: Vec<f64>,
    /// On every boundary face (index: face minus the number of internal faces).
    pub boundary: Vec<f64>,
}

/// What a time step changes in a [`Turbulence`]: the model's fields with their old time levels
/// and boundary values, its eddy viscosity and per-cell state, the wall state and the curvature
/// correction's strain rates. Saved before
/// a step by [`Turbulence::save_state`] and put back by [`Turbulence::restore_state`], so that a
/// step redone in an outer coupling iteration advances the turbulence once, from where the first
/// try started, and gives the same result bit for bit.
#[derive(Clone, Debug)]
pub struct TurbulenceState {
    fields: Vec<ScalarField>,
    nut: Vec<f64>,
    state: Vec<Vec<f64>>,
    wall: WallValues,
    curvature: Option<curvature::Curvature>,
}

impl Turbulence {
    /// Hand the models the molecular viscosity that varies from cell to cell (None: the scalar
    /// reference value everywhere, which is what every run without a varying viscosity has).
    pub fn set_local_nu(&mut self, nu: Option<LocalNu>) {
        self.local_nu = nu;
    }

    /// Give inlet patch `patch` turbulence that varies over it (an atmospheric boundary layer):
    /// each face takes `f` at its centre, in the quantities the model carries (`nu`: the
    /// fluid's kinematic viscosity, for Spalart–Allmaras' ν̃).
    pub fn set_inflow(&mut self, m: &FvMesh, patch: usize, nu: f64, f: &dyn Fn(V3) -> Inflow) {
        let Some(p) = m.mesh.patches().get(patch) else { return };
        let (ni, fc) = (m.n_internal(), m.mesh.face_centres());
        let elliptic_blending = self.model.model() == Model::EllipticBlendingKEpsilon;
        for field in self.model.fields_mut() {
            let value: fn(Inflow, f64) -> f64 = match field.name.as_str() {
                "k" => |t, _| t.k.max(1e-12),
                "omega" => |t, _| t.omega.max(1e-12),
                // the elliptic-blending model's ε and φ: isotropic turbulence with ν_t = k/ω
                "epsilon" if elliptic_blending => ebke::inflow_epsilon,
                "phi" if elliptic_blending => ebke::inflow_phi,
                "epsilon" => |t, _| t.epsilon().max(1e-12),
                "nu_tilde" => sa::inflow_nu_tilde,
                // a Reynolds stress model's stresses: isotropic inflow turbulence
                "Rxx" | "Ryy" | "Rzz" => |t, _| 2.0 / 3.0 * t.k.max(1e-12),
                "Rxy" | "Rxz" | "Ryz" => |_, _| 0.0,
                _ => continue,
            };
            for face in p.faces() {
                field.boundary[face - ni] = value(f(fc[face]), nu);
            }
        }
    }

    /// `bcs` has one entry per patch, in patch order; `start` starts the field.
    pub fn new(
        m: &FvMesh,
        model: Model,
        treatment: WallTreatment,
        bcs: &[TurbBc],
        start: Inflow,
        nu: f64,
    ) -> Result<Turbulence, String> {
        let walls: Vec<usize> = (0..bcs.len()).filter(|&p| bcs[p] == TurbBc::Wall).collect();
        let y = wall_distance(m, &walls);
        // the elliptic-blending model resolves the viscous sublayer, with no wall law
        let treatment = if model == Model::EllipticBlendingKEpsilon { WallTreatment::LowYPlus } else { treatment };
        let mut wall = WallState::new(m, walls, treatment, nu);
        let model: Box<dyn RansModel> = match model {
            Model::KOmegaSst => Box::new(KOmegaSst::new(m, bcs, start)),
            Model::KOmegaSstGamma => Box::new(KOmegaSst::new(m, bcs, start).with_transition(m, bcs)),
            Model::KOmegaSstGammaReTheta => Box::new(KOmegaSst::new(m, bcs, start).with_gamma_re_theta(m, bcs)),
            Model::SpalartAllmaras => Box::new(sa::SpalartAllmaras::new(m, bcs, start, nu)),
            Model::RealizableKEpsilon => Box::new(rke::RealizableKEpsilon::new(m, bcs, start)),
            Model::StandardKEpsilon { kato_launder } => Box::new(ke::KEpsilon::new(m, bcs, start, ke::Variant::Standard, kato_launder)),
            Model::RngKEpsilon { kato_launder } => Box::new(ke::KEpsilon::new(m, bcs, start, ke::Variant::Rng, kato_launder)),
            Model::SstSas => Box::new(KOmegaSst::new(m, bcs, start).with_sas(m)),
            Model::KOmega => Box::new(kw::KOmega2006::new(m, bcs, start)),
            Model::Les(subgrid) => Box::new(les::Les::new(m, subgrid)),
            Model::SstDes(variant) => Box::new(KOmegaSst::new(m, bcs, start).with_des(m, variant)),
            Model::SaDes(variant) => Box::new(sa::SpalartAllmaras::new(m, bcs, start, nu).with_des(m, variant)),
            Model::Earsm => Box::new(earsm::Earsm::new(m, bcs, start)),
            Model::SsgLrrRsm => Box::new(rsm::Rsm::new(m, bcs, start)),
            Model::EllipticBlendingKEpsilon => Box::new(ebke::EllipticBlending::new(m, bcs, start, nu)),
        };
        wall.law = model.wall_law();
        Ok(Turbulence { model, y, wall, convection: Convection::LimitedLinear, curvature: None, qcr: None, local_nu: None, start })
    }

    /// Start the turbulence near the walls with eddies that have room there: an eddy viscosity of at most
    /// `κ y C_μ^¼ √k`, as in the log layer of a boundary layer, and the ω, ε or ν̃ that goes with it.
    ///
    /// The fields start from the inflow's turbulence everywhere. In the wind on a house that is an eddy
    /// viscosity of 3 m²/s, also in cells 0.1 mm from the wall: they were so stiff that the first iteration
    /// took pressures of 3·10⁵ m²/s², and the stacks of crushed layers ([`FvMesh::crushed`]) kept a k of
    /// 10³ m²/s² and speeds of 100 m/s from it. Other meshes forget it within 50 iterations.
    pub fn start_near_walls(&mut self) {
        let k0 = self.start.k;
        // the share of its eddy viscosity each cell has room for
        let share: Vec<f64> = {
            let (nut, k) = (self.model.nut(), self.model.k());
            let room = |c: usize| KAPPA * self.y[c] * C_MU.powf(0.25) * k.map_or(k0, |k| k[c]).max(0.0).sqrt();
            (0..nut.len()).map(|c| if nut[c] > room(c) { (room(c) / nut[c]).max(1e-12) } else { 1.0 }).collect()
        };
        for field in self.model.fields_mut() {
            let of_share: fn(f64, f64) -> f64 = match field.name.as_str() {
                "omega" | "epsilon" => |v, share| v / share,
                "nu_tilde" => |v, share| v * share,
                _ => continue,
            };
            field.cells.iter_mut().zip(&share).for_each(|(v, &s)| *v = of_share(*v, s));
        }
        self.model.nut_mut().iter_mut().zip(&share).for_each(|(v, s)| *v *= s);
    }

    pub fn nut(&self) -> &[f64] {
        self.model.nut()
    }

    pub fn k(&self) -> Option<&[f64]> {
        self.model.k()
    }

    pub fn omega(&self) -> Option<Cow<'_, [f64]>> {
        self.model.omega()
    }

    pub fn residuals(&self) -> [f64; 2] {
        self.model.residuals()
    }

    /// The residual of every equation the model solved last, by variable name.
    pub fn equation_residuals(&self) -> Vec<(&str, f64)> {
        self.model.equation_residuals()
    }

    /// The k-ω SST model, if that is the one running.
    pub fn sst(&self) -> Option<&KOmegaSst> {
        self.model.as_any().downcast_ref()
    }

    /// The Spalart–Allmaras model, if that is the one running (with or without its detached-eddy variant: see
    /// [`sa::SpalartAllmaras::des`]).
    pub fn sa(&self) -> Option<&sa::SpalartAllmaras> {
        self.model.as_any().downcast_ref()
    }

    /// The realizable k-ε model, if that is the one running.
    pub fn rke(&self) -> Option<&rke::RealizableKEpsilon> {
        self.model.as_any().downcast_ref()
    }

    /// The large-eddy simulation subgrid model, if that is the one running.
    pub fn les(&self) -> Option<&les::Les> {
        self.model.as_any().downcast_ref()
    }

    /// What of this turbulence set-up the GPU solver ([`crate::gpu::GpuSimple`], cargo feature `gpu`)
    /// does not have; empty when it runs on the device. On the device: k-ω SST ([`Model::KOmegaSst`]),
    /// Spalart–Allmaras ([`Model::SpalartAllmaras`], [`crate::gpu::GpuSa`]) and the realizable k-ε model with its two-layer
    /// wall treatment ([`Model::RealizableKEpsilon`], [`crate::gpu::GpuKe`]; both for single phase flows only)
    /// with the wall treatments [`WallTreatment::LowYPlus`], [`WallTreatment::AllYPlus`] and
    /// [`WallTreatment::WallFunctions`], with the inflow, zero-gradient and wall conditions of
    /// [`TurbBc`]; the detached-eddy simulation on SST ([`Model::SstDes`]: DES, DDES and IDDES, with the hybrid
    /// convection of momentum); and the large-eddy simulation models WALE and Smagorinsky
    /// ([`Model::Les`]), which have no transported field. Not on the device: every other model
    /// (the standard and RNG k-ε models, the elliptic-blending k-ε model, Wilcox k-ω, the EARSM and Reynolds stress models), the dynamic
    /// Smagorinsky model (its test filter averages over the neighbours of every cell), SA-DES, SST-SAS,
    /// SST's transition (γ, γ-Re_θ), the curvature correction, the quadratic constitutive relation and rough walls.
    pub fn gpu_blockers(&self) -> Vec<String> {
        let mut v = Vec::new();
        let model = self.model.model();
        match model {
            Model::KOmegaSst | Model::SstDes(_) | Model::SpalartAllmaras | Model::RealizableKEpsilon | Model::Les(les::Subgrid::Wale | les::Subgrid::Smagorinsky) => {}
            Model::Les(les::Subgrid::DynamicSmagorinsky) => {
                v.push("the dynamic Smagorinsky model (its test filter averages over the neighbours of every cell and stays on the CPU: WALE and Smagorinsky are on the device)".to_string())
            }
            Model::SaDes(_) => v.push(format!("{} (detached-eddy simulation on Spalart–Allmaras stays on the CPU: plain Spalart–Allmaras and the SST-based DES, DDES and IDDES are on the device)", model.label())),
            Model::SstSas => v.push(format!("{} (scale-adaptive simulation stays on the CPU)", model.label())),
            _ => v.push(format!("the turbulence model {} (k-ω SST, its detached-eddy variants, Spalart–Allmaras, the realizable k-ε model and the LES models WALE and Smagorinsky are on the device)", model.label())),
        }
        if self.curvature.is_some() {
            v.push("the curvature correction of the turbulence model".to_string());
        }
        if self.qcr.is_some() {
            v.push("the quadratic constitutive relation (QCR) of the turbulence model".to_string());
        }
        if self.wall.has_roughness() {
            v.push("rough walls".to_string());
        }
        v
    }

    /// The force per unit mass (m/s²) of the quadratic constitutive relation's extra stress in
    /// every cell, if it is on ([`qcr`]): `kinds` has the turbulence kind of every patch,
    /// `density` the ratio ρ/ρ_ref of every cell with variable density.
    pub fn qcr_force(&self, m: &FvMesh, u: &[ScalarField; 3], kinds: &[TurbBc], density: Option<&[f64]>) -> Option<Vec<V3>> {
        let q = self.qcr.as_ref()?;
        Some(q.force(m, u, self.model.nut(), kinds, density))
    }

    /// The force per unit mass (m/s²) of the turbulent stress beyond the eddy viscosity in
    /// every cell, if there is one: the quadratic constitutive relation's extra stress
    /// ([`Turbulence::qcr_force`]) or a Reynolds stress model's ([`RansModel::stress_force`]).
    /// `kinds` has the turbulence kind of every patch, `density` the ratio ρ/ρ_ref of every
    /// cell with variable density, `nu` is the kinematic viscosity (m²/s).
    pub fn stress_force(&self, m: &FvMesh, u: &[ScalarField; 3], kinds: &[TurbBc], density: Option<&[f64]>, nu: f64) -> Option<Vec<V3>> {
        let qcr = self.qcr_force(m, u, kinds, density);
        let flow = StressFlow { m, u, wall: &self.wall, y: &self.y, nu, kinds, density };
        match (qcr, self.model.stress_force(&flow)) {
            (Some(mut a), Some(b)) => {
                for (x, y) in a.iter_mut().zip(&b) {
                    for i in 0..3 {
                        x[i] += y[i];
                    }
                }
                Some(a)
            }
            (a, None) => a,
            (None, b) => b,
        }
    }

    /// The state a time step changes ([`TurbulenceState`]).
    pub fn save_state(&self) -> TurbulenceState {
        TurbulenceState {
            fields: self.model.fields().into_iter().cloned().collect(),
            nut: self.model.nut().to_vec(),
            state: self.model.state().into_iter().map(|(_, v)| v.to_vec()).collect(),
            wall: self.wall.values(),
            curvature: self.curvature.clone(),
        }
    }

    /// Put back what [`Turbulence::save_state`] saved.
    pub fn restore_state(&mut self, saved: &TurbulenceState) {
        for (f, s) in self.model.fields_mut().into_iter().zip(&saved.fields) {
            f.cells.clone_from(&s.cells);
            f.boundary.clone_from(&s.boundary);
            f.old.clone_from(&s.old);
            f.old_old.clone_from(&s.old_old);
        }
        self.model.nut_mut().clone_from(&saved.nut);
        for ((_, v), s) in self.model.state_mut().into_iter().zip(&saved.state) {
            v.clone_from(s);
        }
        self.wall.set_values(&saved.wall);
        self.curvature.clone_from(&saved.curvature);
    }

    /// Write what the next iteration goes on from besides the model's own fields and state: the wall treatment's
    /// values, the viscosity the model took last and the curvature correction's strain rates.
    pub fn save(&self, w: &mut Writer) {
        self.wall.save(w);
        if let Some(l) = &self.local_nu {
            w.f64s("turbulence.viscosity", &l.cells);
            w.f64s("turbulence.viscosity.boundary", &l.boundary);
        }
        if let Some(c) = &self.curvature {
            c.save(w);
        }
    }

    /// Read what [`Turbulence::save`] wrote, after [`Turbulence::refresh_wall`] (a file without it leaves that).
    pub fn load(&mut self, r: &Reader) -> Result<(), CheckpointError> {
        if let Some(l) = self.local_nu.as_mut().filter(|_| r.has("turbulence.viscosity")) {
            r.f64s_into("turbulence.viscosity", &mut l.cells)?;
            r.f64s_into("turbulence.viscosity.boundary", &mut l.boundary)?;
        }
        if let Some(c) = self.curvature.as_mut() {
            c.load(r)?;
        }
        self.wall.load(r)
    }

    /// The layout of the model's transported fields, as saved in a restart file ("k,omega"): two
    /// models with the same layout read each other's fields directly.
    pub fn layout(&self) -> String {
        self.model.fields().iter().map(|f| f.name.as_str()).collect::<Vec<_>>().join(",")
    }

    /// Whether a restart file's turbulence is of this model's layout, so that
    /// [`Turbulence::hand_over`] is not needed. Files from before the layout was saved count as
    /// the same when they hold every one of the model's fields and an eddy viscosity.
    pub fn same_layout(&self, r: &Reader) -> bool {
        if r.has("turbulence.layout") {
            return r.str("turbulence.layout").is_ok_and(|s| s == self.layout());
        }
        r.has("nut") && self.model.fields().iter().all(|f| r.has(&f.name))
    }

    /// Continue a run with another turbulence model than the restart file's (stop, change the
    /// model, continue). The velocity and pressure are taken as they are; the new model's
    /// fields come from the old model's where it has the same one (k, ω, ε, ν̃), from the
    /// relations between them where it does not (ω = ε/(β* k), ε = β* k ω, ν_t = k/ω, ν̃ from
    /// ν_t through f_v1), from simple wall-distance estimates where the old model only had
    /// the eddy viscosity (a laminar or a Smagorinsky start), and stay at the start values where
    /// there is no estimate (intermittency, the stresses of a Reynolds stress model).
    /// Returns what was done, in words, for the run's notes.
    pub fn hand_over(&mut self, r: &Reader, nu: f64) -> Result<Vec<String>, CheckpointError> {
        let n = self.model.nut().len();
        let get = |name: &str| -> Result<Option<Vec<f64>>, CheckpointError> {
            if r.has(name) {
                let v = r.f64s(name)?;
                Ok((v.len() == n).then_some(v))
            } else {
                Ok(None)
            }
        };
        let (k0, w0, e0, nt0, nut0) = (get("k")?, get("omega")?, get("epsilon")?, get("nu_tilde")?, get("nut")?);
        let from = if r.has("turbulence.layout") { r.str("turbulence.layout").unwrap_or_default() } else { String::new() };
        let mut notes = vec![format!(
            "the turbulence model changed since the restart file was written ({}): velocity and pressure are continued, the new model's fields are estimated from the old ones",
            if from.is_empty() { "fields of the old model: ".to_string() + &["k", "omega", "epsilon", "nu_tilde"].iter().filter(|x| r.has(x)).copied().collect::<Vec<_>>().join(", ") } else { format!("it had {from}") }
        )];
        // wall-distance estimate of ω for a start with no ω, ε or k: the near-wall law 6ν/(β₁ y²),
        // not below the new model's own start value
        let y = self.y.clone();
        let start_w = |f: &Self, i: usize| -> f64 {
            let w = f.model.omega().map_or(1.0, |w| w[i]);
            let wall = if y.get(i).is_some_and(|y| *y > 0.0) { 6.0 * nu / (0.075 * y[i] * y[i]) } else { 0.0 };
            w.max(wall).max(1e-12)
        };
        let omega: Vec<f64> = (0..n)
            .map(|i| match (&w0, &e0, &k0, &nut0) {
                (Some(w), ..) => w[i],
                (None, Some(e), Some(k), _) if k[i] > 0.0 => e[i] / (BETA_STAR * k[i]),
                (None, _, Some(k), Some(t)) if t[i] > 0.0 => k[i] / t[i],
                _ => start_w(self, i),
            })
            .map(|w| w.max(1e-12))
            .collect();
        let k: Vec<f64> = (0..n)
            .map(|i| match (&k0, &e0, &nut0) {
                (Some(k), ..) => k[i],
                (None, Some(e), Some(t)) => (t[i].max(0.0) * e[i].max(0.0) / C_MU).sqrt(),
                (None, _, Some(t)) => t[i].max(0.0) * omega[i],
                _ => self.model.k().map_or(1e-12, |k| k[i]),
            })
            .map(|k| k.max(1e-14))
            .collect();
        let epsilon: Vec<f64> = (0..n)
            .map(|i| match &e0 {
                Some(e) => e[i],
                None => BETA_STAR * k[i] * omega[i],
            })
            .collect();
        // Spalart–Allmaras' ν̃ with f_v1 = χ³/(χ³ + 7.1³) of the eddy viscosity
        let nu_tilde_of = |nut: f64| -> f64 {
            let g = |x: f64| {
                let chi3 = (x / nu).powi(3);
                x * chi3 / (chi3 + 7.1f64.powi(3)) - nut
            };
            let (mut lo, mut hi) = (nut.max(0.0), nut.max(0.0) + nu);
            while g(hi) < 0.0 {
                hi *= 2.0;
            }
            for _ in 0..60 {
                let mid = 0.5 * (lo + hi);
                if g(mid) < 0.0 {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            0.5 * (lo + hi)
        };
        for f in self.model.fields_mut() {
            f.old = None;
            f.old_old = None;
            let name = f.name.clone();
            if r.has(&name) && r.f64s(&name).is_ok_and(|v| v.len() == f.cells.len()) {
                r.f64s_into(&name, &mut f.cells)?;
                if r.has(&format!("{name}.boundary")) {
                    let _ = r.f64s_into(&format!("{name}.boundary"), &mut f.boundary);
                }
                notes.push(format!("{name}: continued from the old model"));
                continue;
            }
            let have_nut = nut0.is_some();
            let est: Option<Vec<f64>> = match name.as_str() {
                "k" if have_nut || e0.is_some() => Some(k.clone()),
                "omega" if have_nut || e0.is_some() || k0.is_some() => Some(omega.clone()),
                "epsilon" if have_nut || w0.is_some() || k0.is_some() => Some(epsilon.clone()),
                "nu_tilde" => match (&nt0, &nut0) {
                    (None, Some(t)) => Some(t.iter().map(|x| nu_tilde_of(*x)).collect()),
                    _ => None,
                },
                _ => None,
            };
            match est {
                Some(v) => {
                    f.cells.copy_from_slice(&v);
                    notes.push(format!("{name}: estimated from the old model's fields"));
                }
                None => notes.push(format!("{name}: no estimate from the old model, starts from the start value")),
            }
        }
        // nu_tilde of a model that has it from the old fields' eddy viscosity is estimated above; the
        // eddy viscosity itself is the old model's until the new model's first update replaces it
        if let Some(t) = &nut0 {
            self.model.nut_mut().copy_from_slice(t);
        }
        Ok(notes)
    }

    /// Start a time step (transient runs).
    pub fn store_old(&mut self) {
        for f in self.model.fields_mut() {
            f.store_old();
        }
        if let Some(c) = self.curvature.as_mut() {
            c.store_old();
        }
    }

    /// Forget the old time levels (the time step changed).
    pub fn drop_old(&mut self) {
        for f in self.model.fields_mut() {
            f.old = None;
            f.old_old = None;
        }
        if let Some(c) = self.curvature.as_mut() {
            c.drop_old();
        }
    }

    /// Viscosity (m²/s) of the momentum flux through boundary face `b` (face index minus the
    /// number of internal faces) of a no-slip wall: ν where the mesh resolves the sublayer,
    /// more where a wall law carries the shear.
    ///
    /// With a molecular viscosity that varies ([`LocalNu`]) the wall's value of ν is part of
    /// this and the momentum assembly's substitution of the reference ν by the local one
    /// (laminar law, property law, density) takes it out again: the result is shifted by
    /// `nu` less the wall's ν so that substitution lands on the wall treatment's value.
    pub fn wall_nu(&self, b: usize, nu: f64) -> f64 {
        let w = self.wall.nu_wall(b, nu);
        match (&self.local_nu, self.wall.position(b)) {
            (Some(l), Some(_)) => w + (nu - l.boundary[b]),
            _ => w,
        }
    }

    /// Update the wall state from the velocity and solve the model's equations once.
    /// Rebuilds the wall state (u_τ, y+ and the wall viscosity of the momentum flux) from the
    /// velocity `u`, as [`Turbulence::update`] leaves it: for a restart file that does not have it
    /// ([`Turbulence::load`]).
    pub fn refresh_wall(&mut self, m: &FvMesh, u: &[ScalarField; 3], nu: f64) {
        let grad_u: Vec<Vec<V3>> = (0..3).map(|i| crate::periodic::velocity_gradient(m, u, i)).collect();
        self.wall.update(m, u, &grad_u, nu, self.local_nu.as_ref().map(|l| l.boundary.as_slice()));
    }

    pub fn update(
        &mut self,
        m: &FvMesh,
        flux: &[f64],
        u: &[ScalarField; 3],
        nu: f64,
        time: Option<(f64, TimeScheme)>,
        old_volumes: (Option<&[f64]>, Option<&[f64]>),
    ) {
        let grad_u: Vec<Vec<V3>> = (0..3).map(|i| crate::periodic::velocity_gradient(m, u, i)).collect();
        self.wall.update(m, u, &grad_u, nu, self.local_nu.as_ref().map(|l| l.boundary.as_slice()));
        // the curvature correction's factor on the production, from the flow as it stands
        if let Some(c) = self.curvature.as_mut() {
            let omega = (c.form == curvature::Form::Sst).then(|| self.model.omega()).flatten();
            c.update(m, flux, &grad_u, time, omega.as_deref());
        }
        let flow = FlowState {
            m,
            flux,
            u,
            grad_u: &grad_u,
            nu,
            nu_cells: self.local_nu.as_ref().map(|l| l.cells.as_slice()),
            time,
            old_volumes,
            y: &self.y,
            wall: &self.wall,
            convection: self.convection,
            curvature: self.curvature.as_ref().map(|c| c.factor.as_slice()),
        };
        self.model.update(&flow);
    }
}

/// The controls of the linear solve of a turbulence equation ([`solve_transport`]): a tenth of the
/// initial residual, at most 200 iterations.
pub const TRANSPORT_CONTROLS: Controls = Controls { tolerance: 1e-14, rel_tol: 0.1, max_iter: 200 };

thread_local! {
    static TRANSPORT: std::cell::Cell<Controls> = const { std::cell::Cell::new(TRANSPORT_CONTROLS) };
}

/// The controls [`solve_transport`] uses on this thread ([`TRANSPORT_CONTROLS`] unless set by
/// [`with_transport_controls`]).
pub fn transport_controls() -> Controls {
    TRANSPORT.with(|c| c.get())
}

/// Run `f` with the linear solves of the turbulence equations on this thread taken to `c` (for
/// comparing two implementations of the model at a tolerance tighter than the production one), then
/// restore the controls.
pub fn with_transport_controls<R>(c: Controls, f: impl FnOnce() -> R) -> R {
    struct Restore(Controls);
    impl Drop for Restore {
        fn drop(&mut self) {
            TRANSPORT.with(|c| c.set(self.0));
        }
    }
    let _restore = Restore(transport_controls());
    TRANSPORT.with(|t| t.set(c));
    f()
}

/// The most a loss made implicit ([`implicit_losses`]) adds to a cell's coefficient, in times the
/// coefficient that convection and diffusion give it.
pub(crate) const LOSS_LIMIT: f64 = 1e3;

/// Linearise in the cell value what the explicit part of a scheme takes out of a cell beyond what
/// it puts in (Patankar's rule for negative sources): `a` is the matrix of the scheme, `plain` the
/// one of the same equation without an explicit part, `phi` the field.
///
/// The loss over the value grows without bound where a cell empties: a k of 10⁻¹⁶ made it 10¹⁶. A
/// solve measures its residual against the coefficients times the mean value, so a few such cells
/// took it below the tolerance and the equation was left unsolved, in every cell and without a
/// word: on the automated mesh of a car k stood still in 218 of 300 iterations and ω in 246, and
/// the drag came out 5 % too low. Held to [`LOSS_LIMIT`] the row stays of the size of the others,
/// the value stays positive, and where the limit acts the cell keeps about a thousandth of what
/// flows into it.
pub(super) fn implicit_losses(a: &mut LduMatrix, plain: &LduMatrix, phi: &[f64]) {
    for c in 0..phi.len() {
        let loss = plain.source[c] - a.source[c];
        if loss > 0.0 && phi[c] > 0.0 {
            a.source[c] += loss;
            a.diag[c] += (loss / phi[c]).min(LOSS_LIMIT * a.diag[c].abs());
        }
    }
}

/// How many times the coefficient that convection, diffusion and the time step give it a row of a
/// turbulence equation may have before it counts less in the solve ([`LduMatrix::tame_rows`]). The
/// models' own sinks can run away: ε/k has no bound where k runs out, as it does in the free stream
/// of the elliptic-blending model. With [`LOSS_LIMIT`] alone k was 0 in half the cells round a car,
/// its equation was left unsolved in the others, and the drag came out 11 % too low. In the layer
/// next to a wall the sinks of the k-ε models reach 10⁴ times the rest, which is as it should be.
pub(crate) const ROW_LIMIT: f64 = 1e5;

/// Add the time derivative `ddt` to the matrix `a` and to `own`, the coefficients without the sinks.
pub(super) fn add_ddt(a: &mut LduMatrix, own: &mut [f64], ddt: &LduMatrix) {
    a.add(ddt);
    own.iter_mut().zip(&ddt.diag).for_each(|(o, d)| *o += d);
}

/// Assemble and solve one transport equation of a turbulence quantity,
///
///   ∂φ/∂t + ∇·(F φ) − ∇·(Γ ∇φ) = S_u − S_p φ,
///
/// with bounded (TVD, limitedLinear) convection, or first-order upwind when the numerics ask for
/// it ([`FlowState::convection`]): unlimited schemes overshoot where a quantity
/// changes by orders of magnitude between cells, as ω does at a leading edge, and drive it to
/// its floor. The explicit parts of the scheme (the TVD face values beyond upwind and the
/// non-orthogonal part of the diffusion) are linearised in the cell value where they take
/// more out of a cell than they put in, so the solution stays positive (see the body).
/// `grad` is the gradient of φ (boundary values up to date), `gamma_f` the face
/// diffusivity, `su` and `sp ≥ 0` the source per unit volume (explicit part and implicit
/// coefficient). Cells marked in `fixed` keep their values. The result is floored at `floor`;
/// returns the initial residual.
#[allow(clippy::too_many_arguments)]
pub fn solve_transport(
    flow: &FlowState,
    phi: &mut ScalarField,
    grad: &[V3],
    gamma_f: &[f64],
    su: &[f64],
    sp: &[f64],
    alpha: f64,
    fixed: Option<&[bool]>,
    floor: f64,
) -> f64 {
    let m = flow.m;
    let vol = m.mesh.cell_volumes();
    // (the thin cells of a layer that bends have slopes of their own)
    let along = crate::grad::unlimited_for_convection(m, phi, grad);
    let mut a = ops::convection(m, flow.flux, phi, flow.convection, Some(along.as_deref().unwrap_or(grad)));
    a.add(&ops::laplacian(m, gamma_f, phi, Some(grad)));
    // The explicit parts can take more out of a cell than it holds where the field rises by
    // orders of magnitude downstream, as the TVD face value then lies near the far larger
    // downstream value. Next to the wall cells of snapped prism layers, whose ω is fixed and
    // grows like 1/d² where the layers thin, that drove ω and k negative, ω to its floor and
    // through the cross-diffusion term to 10⁴⁰, and the boundary layer laminar (the automated
    // mesh of a sphere). Where they are a net loss they are linearised in the cell value
    // instead (Patankar's rule for negative sources), which keeps the matrix an M-matrix and
    // the solution positive and gives the same correction once converged.
    let mut plain = ops::convection(m, flow.flux, phi, Convection::Upwind, None);
    plain.add(&ops::laplacian(m, gamma_f, phi, None));
    let mut own = a.diag.clone();
    implicit_losses(&mut a, &plain, &phi.cells);
    if let Some((dt, sch)) = flow.time {
        add_ddt(&mut a, &mut own, &ops::ddt_moving(m, phi, dt, sch, 1.0, flow.old_volumes.0, flow.old_volumes.1));
    }
    for c in 0..m.n_cells() {
        a.source[c] += vol[c] * su[c];
        a.diag[c] += vol[c] * sp[c];
    }
    a.relax(m, &phi.cells, alpha);
    a.tame_rows(m, &own, ROW_LIMIT);
    if let Some(fr) = fixed {
        a.freeze(m, fr, &phi.cells);
    }
    let ctl = transport_controls();
    let r = solve::bicgstab(&a, m, &mut phi.cells, &ctl).initial_residual;
    for v in phi.cells.iter_mut() {
        *v = v.max(floor);
    }
    r
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::field::Bc;
    use crate::grad;
    use fluidcraft_mesh::block::BlockMesh;
    use fluidcraft_mesh::PatchKind;

    /// A row of `n` unit cells along x with unit flow through it, and φ = 1 with the inlet
    /// held at 1.
    fn row(n: usize) -> (FvMesh, Vec<f64>, ScalarField) {
        let mesh = BlockMesh::new_2d(n, 1, [0.0, 0.0], [n as f64, 1.0], 1.0)
            .side(0, "inlet", PatchKind::Patch)
            .side(1, "outlet", PatchKind::Patch)
            .side(2, "bottom", PatchKind::Symmetry)
            .side(3, "top", PatchKind::Symmetry)
            .build()
            .unwrap();
        let m = FvMesh::new(mesh);
        let sf = m.mesh.face_areas();
        let flux = (0..m.mesh.n_faces()).map(|f| sf[f][0]).collect();
        let mut phi = ScalarField::uniform(&m, "phi", 1.0, Bc::ZeroGradient);
        let inlet = m.mesh.patches().iter().position(|p| p.name == "inlet").unwrap();
        phi.bcs[inlet] = Bc::Fixed;
        (m, flux, phi)
    }

    fn solve(
        m: &FvMesh,
        flux: &[f64],
        phi: &mut ScalarField,
        grad: &[V3],
        gamma: f64,
        su: &[f64],
        fixed: Option<&[bool]>,
    ) {
        solve_with_sink(m, flux, phi, grad, gamma, su, &vec![0.0; m.n_cells()], fixed);
    }

    #[allow(clippy::too_many_arguments)]
    fn solve_with_sink(m: &FvMesh, flux: &[f64], phi: &mut ScalarField, grad: &[V3], gamma: f64, su: &[f64], sp: &[f64], fixed: Option<&[bool]>) {
        let n = m.n_cells();
        let vel = [1.0, 0.0, 0.0].map(|v| ScalarField::uniform(m, "u", v, Bc::Fixed));
        let grad_u = vec![vec![[0.0; 3]; n]; 3];
        let y = vec![1.0; n];
        let wall = WallState::new(m, vec![], WallTreatment::AllYPlus, 1e-6);
        let flow = FlowState {
            m,
            flux,
            u: &vel,
            grad_u: &grad_u,
            nu: 1e-6,
            nu_cells: None,
            time: None,
            old_volumes: (None, None),
            y: &y,
            wall: &wall,
            convection: Convection::LimitedLinear,
            curvature: None,
        };
        let gamma_f = vec![gamma; m.mesh.n_faces()];
        solve_transport(&flow, phi, grad, &gamma_f, su, sp, 0.7, fixed, 1e-30);
    }

    /// Every model reports one residual per transported variable, under the name the case's
    /// turbulence choice gives it ([`fluidcraft_case::setup::Turbulence::variables`], what the
    /// residual monitor lists before a run): one for Spalart–Allmaras, three with the
    /// transition model, none for LES, k and ω for DES on k-ω SST.
    #[test]
    fn every_model_reports_a_residual_per_variable() {
        use fluidcraft_case::setup::Turbulence as Choice;
        let (m, _, _) = row(4);
        let start = Inflow { k: 1e-4, omega: 10.0 };
        let bcs = [TurbBc::Inlet(start), TurbBc::ZeroGradient, TurbBc::Wall, TurbBc::ZeroGradient];
        let mut models = 0;
        for choice in Choice::ALL {
            let Some(model) = Model::of(choice) else {
                assert!(choice.variables().is_empty(), "{choice:?}");
                continue;
            };
            let t = Turbulence::new(&m, model, WallTreatment::AllYPlus, &bcs, start, 1e-5).unwrap();
            let names: Vec<&str> = t.equation_residuals().into_iter().map(|(n, _)| n).collect();
            assert_eq!(names, choice.variables(), "{choice:?}");
            models += 1;
        }
        assert_eq!(models, 14);
        assert_eq!(Choice::SpalartAllmaras.variables().len(), 1);
    }

    /// The cell before a block held at 10⁶ times its value (as next to the wall cells of a
    /// thinned prism layer, where ω is fixed): when its gradient makes the field look smooth,
    /// as a least-squares gradient with such a neighbour does, the TVD face value is the mean
    /// of the two and the explicit correction takes far more out of the cell than flows in.
    /// The cell has to stay positive, and the cells upstream untouched.
    #[test]
    fn transport_stays_positive_before_a_much_larger_fixed_value() {
        let (m, flux, mut phi) = row(20);
        let n = m.n_cells();
        let frozen: Vec<bool> = (0..n).map(|c| c >= 15).collect();
        for c in 15..n {
            phi.cells[c] = 1e6;
        }
        let su = vec![0.0; n];
        for _ in 0..50 {
            // in the cell before the block the downwind difference: the TVD ratio r = 1, full
            // linear interpolation
            let mut grad = vec![[0.0; 3]; n];
            grad[14][0] = phi.cells[15] - phi.cells[14];
            solve(&m, &flux, &mut phi, &grad, 0.0, &su, Some(&frozen));
            assert!(phi.cells.iter().all(|v| *v > 1e-30), "{:?}", &phi.cells[..15]);
        }
        for c in 0..14 {
            assert!((phi.cells[c] - 1.0).abs() < 1e-9, "cell {c}: {}", phi.cells[c]);
        }
    }

    /// A cell that the correction has emptied (the one before the block of the test above) does
    /// not hide from the solve what the others lack: a new value at the inlet reaches them.
    #[test]
    fn an_emptied_cell_does_not_stop_the_others_from_being_solved() {
        let (m, flux, mut phi) = row(20);
        let n = m.n_cells();
        let frozen: Vec<bool> = (0..n).map(|c| c >= 15).collect();
        phi.cells[15..].fill(1e6);
        let su = vec![0.0; n];
        let run = |phi: &mut ScalarField| {
            for _ in 0..100 {
                let mut grad = vec![[0.0; 3]; n];
                grad[14][0] = phi.cells[15] - phi.cells[14];
                solve(&m, &flux, phi, &grad, 0.0, &su, Some(&frozen));
            }
        };
        run(&mut phi);
        assert!(phi.cells[14] < 0.01, "the cell before the block holds {}", phi.cells[14]);
        let inlet = m.mesh.patches().iter().find(|p| p.name == "inlet").unwrap();
        for f in inlet.faces() {
            phi.boundary[f - m.n_internal()] = 2.0;
        }
        run(&mut phi);
        // (to the tolerance, 10⁻¹⁴ of the coefficients times a mean value of 2.5 · 10⁵)
        for c in 0..14 {
            assert!((phi.cells[c] - 2.0).abs() < 1e-4, "cell {c}: {}", phi.cells[c]);
        }
    }

    /// The same with a sink that has run away (ε/k where k has run out): the cells upstream of it
    /// follow the inlet, and the cells it empties stay empty.
    #[test]
    fn a_runaway_sink_does_not_stop_the_others_from_being_solved() {
        let (m, flux, mut phi) = row(20);
        let n = m.n_cells();
        let (grad, su) = (vec![[0.0; 3]; n], vec![0.0; n]);
        let sp: Vec<f64> = (0..n).map(|c| if c < 15 { 0.0 } else { 1e16 }).collect();
        let run = |phi: &mut ScalarField| {
            for _ in 0..100 {
                solve_with_sink(&m, &flux, phi, &grad, 0.0, &su, &sp, None);
            }
        };
        run(&mut phi);
        let inlet = m.mesh.patches().iter().find(|p| p.name == "inlet").unwrap();
        for f in inlet.faces() {
            phi.boundary[f - m.n_internal()] = 2.0;
        }
        run(&mut phi);
        for c in 0..15 {
            assert!((phi.cells[c] - 2.0).abs() < 1e-9, "cell {c}: {}", phi.cells[c]);
        }
        assert!(phi.cells[15..].iter().all(|v| *v < 1e-15), "{:?}", &phi.cells[15..]);
    }

    /// A loss goes to the coefficient over the cell's value, bit for bit, up to the limit: a cell
    /// with next to nothing left gets [`LOSS_LIMIT`] times its own coefficient. What is no loss,
    /// and a cell without a positive value, stay as they are.
    #[test]
    fn an_implicit_loss_adds_at_most_the_limit_to_the_coefficient() {
        let (m, _, _) = row(7);
        let phi = [2.0, 0.3, 1e-16, 5e-324, 2.0, 0.0, -1.0];
        let loss = [3.0, 0.7, 3.0, 1.0, -3.0, 3.0, 3.0];
        let (mut a, mut plain) = (LduMatrix::zeros(&m), LduMatrix::zeros(&m));
        a.diag.fill(0.5);
        plain.source.copy_from_slice(&loss);
        implicit_losses(&mut a, &plain, &phi);
        let limit = 0.5 + 0.5 * LOSS_LIMIT;
        assert_eq!(a.diag, [0.5 + 3.0 / 2.0, 0.5 + 0.7 / 0.3, limit, limit, 0.5, 0.5, 0.5]);
        assert_eq!(a.source, [3.0, 0.7, 3.0, 1.0, 0.0, 0.0, 0.0]);
    }

    /// Where the correction is a net loss it is implicit in the cell value, so a converged
    /// solution satisfies the scheme with the correction explicit: φ growing smoothly along
    /// the row, by a factor 1.28 per cell, from a source that rises downstream.
    #[test]
    fn converged_transport_is_the_explicit_scheme() {
        let (m, flux, mut phi) = row(40);
        let n = m.n_cells();
        let cc = m.mesh.cell_centres();
        let su: Vec<f64> = (0..n).map(|c| (cc[c][0] / 4.0).exp()).collect();
        let gamma = 0.05;
        let grad_of = |phi: &mut ScalarField| {
            let g = grad::least_squares(&m, phi);
            phi.update_boundary(&m, Some(&g));
            grad::least_squares(&m, phi)
        };
        for _ in 0..400 {
            let g = grad_of(&mut phi);
            solve(&m, &flux, &mut phi, &g, gamma, &su, None);
        }
        let g = grad_of(&mut phi);
        let gamma_f = vec![gamma; m.mesh.n_faces()];
        let mut a = ops::convection(&m, &flux, &phi, Convection::LimitedLinear, Some(&g));
        a.add(&ops::laplacian(&m, &gamma_f, &phi, Some(&g)));
        let mut plain = ops::convection(&m, &flux, &phi, Convection::Upwind, None);
        plain.add(&ops::laplacian(&m, &gamma_f, &phi, None));
        let losing = (0..n).filter(|&c| plain.source[c] > a.source[c]).count();
        assert!(losing >= n / 4, "the correction is a net loss in {losing} of {n} cells");
        let vol = m.mesh.cell_volumes();
        for c in 0..n {
            a.source[c] += vol[c] * su[c];
        }
        let r = a.residual(&m, &phi.cells);
        let scale = phi.cells.iter().fold(0.0f64, |s, v| s.max(*v));
        let worst = r.iter().fold(0.0f64, |s, v| s.max(v.abs())) / scale;
        assert!(worst < 1e-9, "residual of the explicit scheme {worst:e}");
    }
}
