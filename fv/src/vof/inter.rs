// SPDX-License-Identifier: AGPL-3.0-or-later
//! Transient incompressible flow of two immiscible fluids (water and air) with a free surface.
//!
//! One set of equations for the mixture: density and viscosity follow the water fraction α,
//! ρ = α ρ_w + (1 − α) ρ_a. Each time step
//!
//! 1. moves α with the fluxes of the previous step ([`super::alpha::advance`]) and builds the
//!    mass flux from the α fluxes, ρφ = ρ_a φ + (ρ_w − ρ_a) φ_α, so that momentum and mass are
//!    carried consistently (essential at a density ratio of 1000);
//! 2. assembles the momentum equation ∂(ρu)/∂t + ∇·(ρφ u) − ∇·(μ ∇u) = −∇p_rgh − (g·x) ∇ρ
//!    (BDF2 or backward Euler in time);
//! 3. runs PISO pressure correctors on the modified pressure p_rgh = p − ρ g·x. Every corrector takes friction one
//!    cell further; in a fluid so thick that this leaves some of it out, the step ends with [`friction`].
//!
//! The pressure is solved as p_rgh, not p: in water at rest p changes by 10 kPa per metre,
//! p_rgh not at all, so the pressure equation sees only the dynamic part. Gravity enters as a
//! face flux −(g·x_f) (∂ρ/∂n)_f |S| built with exactly the same face difference as the
//! pressure Laplacian ("balanced force"): in water at rest the two cancel to round-off on any
//! mesh, so a still tank stays still. Cell velocities are rebuilt from the same face forces, but for how fast the
//! cells beside a wall go across it, which the fluxes say ([`walls`]).
//!
//! The transient Rhie–Chow correction (Choi 1999) keeps the face fluxes consistent with the
//! previous step's fluxes, so results do not depend on the time-step size through the
//! interpolation.
//!
//! Sources (papers only): H. Rusche, *Computational fluid dynamics of dispersed two-phase flows
//! at high phase fractions*, PhD thesis, Imperial College London, 2002 (mixture formulation,
//! p_rgh); S. M. Damián, *An extended mixture model for the simultaneous treatment of short and
//! long scale interfaces*, PhD thesis, Univ. Nacional del Litoral, 2013 (balanced-force
//! gravity flux); S. K. Choi, *Note on the use of momentum interpolation method for unsteady
//! flows*, Numer. Heat Transfer A 36, 1999.
//!
//! The ∇·(μ (∇u)ᵀ) part of the viscous stress is zero for constant μ, small next to inertia in
//! slamming and at high Reynolds numbers, and so left out by default (taken while a rotating zone
//! turns, see [`TwoPhase::transpose_stress`]); where the viscosity of a liquid is large its
//! omission halves the damping of waves, and [`Settings::full_viscous_stress`] adds it
//! ([`TwoPhase::interface_stress`]). Not yet included: the damping of turbulence at the
//! interface of RANS runs beyond the ω source of [`super::scale`]. Surface tension
//! ([`super::surface_tension`]) is included. An eddy-viscosity RANS model can be switched
//! on with [`TwoPhase::enable_turbulence`]: a run built from a case (`vof::case::free_surface_run`)
//! does for k-ω SST, the physics' default, and stays laminar for laminar physics, on an overset
//! sea (its wall distance is not measured across the meshes) and on a mesh without a no-slip
//! wall. The other models, DES, SST-SAS, the Reynolds stress models and the solver's missing LES
//! among them, are refused with a free surface by the case checks.

use super::alpha::{self, AlphaSettings, AlphaStats};
use super::waves::{zone_cells, ForcingZone, ZoneCell};
use crate::constraint::CellConstraint;
use crate::field::{Bc, ScalarField};
use crate::grad::{self, solve3};
use crate::matrix::LduMatrix;
use crate::ops::{self, Convection, TimeScheme};
use crate::solve::{self, Controls};
use crate::turbulence::{Inflow, Model, TurbBc, Turbulence, WallTreatment};
use crate::{par, FvMesh, PatchKind, V3};
use fluidcraft_mesh::geom::{dot, norm, sub};
use fluidcraft_waves::WaveField;
use rayon::prelude::*;
use std::borrow::Cow;
use std::sync::Arc;

mod frame;
pub(crate) mod friction;
mod hand_over;
mod projection;
mod remesh;
mod stress;
pub(crate) mod walls;

use hand_over::HandOver;
use projection::{Found, Projection};

/// Densities and dynamic viscosities of the two phases.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Phases {
    pub rho_water: f64,
    pub rho_air: f64,
    pub mu_water: f64,
    pub mu_air: f64,
}

impl Phases {
    /// Fresh water and air at 20 °C.
    pub fn water_air() -> Phases {
        Phases {
            rho_water: 998.2,
            rho_air: 1.204,
            mu_water: 1.002e-3,
            mu_air: 1.813e-5,
        }
    }
    /// Sea water (35 g/kg, 15 °C) and air, the default for marine cases.
    pub fn sea_water_air() -> Phases {
        Phases {
            rho_water: 1025.9,
            rho_air: 1.225,
            mu_water: 1.22e-3,
            mu_air: 1.79e-5,
        }
    }
    pub fn rho(&self, a: f64) -> f64 {
        let a = a.clamp(0.0, 1.0);
        a * self.rho_water + (1.0 - a) * self.rho_air
    }
    pub fn mu(&self, a: f64) -> f64 {
        let a = a.clamp(0.0, 1.0);
        a * self.mu_water + (1.0 - a) * self.mu_air
    }
}

/// Boundary condition of a patch for free-surface flow.
#[derive(Clone)]
pub enum FreeSurfaceBc {
    /// No-slip wall moving with the given velocity.
    Wall(V3),
    /// Axis-aligned symmetry plane or frictionless wall: no flow through it, no shear.
    Slip,
    /// Given velocity and water fraction (e.g. 1 = water flows in).
    Inlet { velocity: V3, alpha: f64 },
    /// Given velocity, with water below the still water level `level` (height measured
    /// against gravity) and air above: the inflow end of a towing tank. The water fraction of
    /// each face is the share of it below the level, recomputed when the mesh moves.
    InletLevel { velocity: V3, level: f64 },
    /// Open to the atmosphere at the given total pressure: fluid may leave, air flows in.
    Atmosphere(f64),
    /// Open boundary to calm water outside: the pressure is hydrostatic about a still water
    /// level (`level`, height measured against gravity), water flows in below the level and
    /// air above, and whatever leaves takes the cell's water fraction. `pressure` is the air
    /// pressure at the top of the domain, as for [`FreeSurfaceBc::Atmosphere`] on the top, so
    /// the weight of the air column is the same inside and outside. The side of a basin, or
    /// the far end of a channel.
    HydrostaticOutlet { pressure: f64, level: f64 },
    /// Waves come in: velocity and water fraction of each face from the wave at the current
    /// time (water below the wave surface, air above; the air moves with the surface). Pair it
    /// with a forcing zone towards the same wave, so waves reflected inside the domain are
    /// absorbed instead of bouncing off the boundary.
    Wave(Arc<WaveField>),
    /// Front and back of a 2D mesh.
    Empty,
    /// Outer boundary of an overset component mesh: no flux through it and zero gradient for
    /// everything; the cells next to it are interpolated from another mesh
    /// ([`TwoPhase::set_constraint`]).
    Overset,
}

#[derive(Clone, Copy, Debug)]
pub struct Settings {
    pub phases: Phases,
    pub gravity: V3,
    /// Pressure correctors per time step (PISO).
    pub correctors: usize,
    /// Extra solves of the pressure in every corrector on a mesh whose cells slant (default 0). The part of
    /// the forces that the lines between the centres miss there is always in the fluxes, from the
    /// latest pressure ([`TwoPhase::askew_force`]); every extra solve renews it from the pressure just found.
    pub non_orth_correctors: usize,
    pub convection: Convection,
    pub alpha: AlphaSettings,
    /// Gravity term from a level-surface potential (default on). With the mixture density at
    /// the face centre (off), −(g·x_f) Δρ is not a discrete gradient where a level surface cuts
    /// cells at an angle (a tilted or rotated mesh), and still water drives air currents of
    /// order 1 m/s. On: the face term is the difference of a cell potential, the hydrostatic
    /// p_rgh that a level surface through the cut cell(s) at the face gives each cell (from its
    /// own α and centre height), so a flat surface is in exact discrete balance on any cells,
    /// while the term stays as smooth in α as the mixture one (waves keep their period).
    pub level_gravity: bool,
    /// Time discretisation of the momentum equations. BDF2 (default) is second order and
    /// keeps waves: backward Euler takes about 2π²/N of a wave's height per period at N steps
    /// per period. Its three time levels allow a changing step (variable-step coefficients);
    /// the first step and the first after a restart or a new initial state use Euler.
    pub time_scheme: TimeScheme,
    /// Solve the momentum equations for the velocities before the pressure correctors (with
    /// the balanced face forces of the last pressure as their source), instead of starting the
    /// correctors from the old velocities. Off: the classic PISO, fine at cell Courant numbers
    /// below about 1. On: the correctors start from velocities that already carry this step's
    /// implicit convection and viscosity, which keeps thin cells (prism layers) stable at
    /// higher cell Courant numbers. Not for a thick fluid in long steps (a kinematic viscosity
    /// times the step of more than about 25 times a cell's face): that is thrown about, where
    /// the correctors alone finish the friction at the end of the step ([`friction`]).
    pub momentum_predictor: bool,
    /// Outer iterations per time step: the momentum equations and the pressure correctors are
    /// repeated with the new velocities and fluxes (the α step is done once). 1 is plain PISO.
    pub outer_iterations: usize,
    /// Under-relaxation of the momentum predictor (implicit, 0 < λ ≤ 1) on every outer
    /// iteration but the last. 1: none.
    pub relax_u: f64,
    /// Limiting of the velocity gradient that linear-upwind convection extrapolates with.
    /// Unlimited, the extrapolation overshoots in thin cells (prism layers under a free
    /// surface) and grows a cell's velocity step by step until the run diverges.
    pub gradient_limiter: GradientLimiter,
    /// Alpha sub-steps per flow step. 1 (default): the α step splits itself by the Courant
    /// number of its cells ([`alpha::advance`]). N > 1: exactly N bounded, conservative α
    /// sub-steps of Δt/N with the same volume flux, so the flow step is set by the flow Courant
    /// number and the interface Courant number per sub-step is its value over N. The mass flux
    /// of the momentum equation is the mean over the sub-steps. Only the plain two-phase α step
    /// takes it; several fluids, evaporation (Lee) and cavitation keep their own sub-cycling.
    /// [`super::run::FreeSurfaceRun`] sets it every step when the time-step control allows
    /// several (`max_alpha_substeps`).
    pub alpha_substeps: usize,
    /// Normalised residual the p_rgh solves stop at (default 1e-12). The pressure equation of
    /// the last corrector is solved to this; the correctors before it stop once the residual has
    /// dropped by 0.01.
    pub pressure_tolerance: f64,
    /// Drop of the residual (from its value at the start of the solve) that also ends the last
    /// corrector's p_rgh solve (default 0: off, only `pressure_tolerance` ends it). Engineering
    /// practice is 1e-3–1e-4 per solve, with an absolute tolerance near 1e-7 (OpenFOAM user
    /// guide, fvSolution: tolerance 1e-7, pFinal relTol 0; Fluent AMG termination criterion 0.1).
    pub pressure_final_rel_tol: f64,
    /// Drop of the residual that ends the p_rgh solves of the PISO correctors before the last
    /// (default 0.01: the later correctors only need a pressure that is good enough to start
    /// from). Set it to 0 to take them to `pressure_tolerance` too, as a comparison of two
    /// implementations at a tolerance tighter than the production one needs.
    pub corrector_rel_tol: f64,
    /// Drop of the residual that ends the linear solves of the momentum predictor (default 0.01;
    /// see [`Settings::momentum_predictor`]) before they reach 1e-10. Set it to 0 to take them to
    /// `pressure_tolerance`, for a comparison of two implementations.
    pub predictor_rel_tol: f64,
    /// The full viscous stress at the interface (default off). The momentum equation takes the
    /// viscous force as ∇·(μ ∇u) and leaves out ∇·(μ (∇u)ᵀ): zero where μ is uniform, but at the
    /// interface μ jumps (a factor 55 for water and air, 10⁵ and more for oils) and the stress
    /// the interface passes from one fluid to the other is then wrong: a small wave on a
    /// viscous liquid decays at about half its rate and a wave of wavelength λ on a liquid of
    /// kinematic viscosity ν is not damped as 2νk² (k = 2π/λ; Lamb 1932 art. 349). On: the
    /// term is added from the faces of the cells where μ differs ([`TwoPhase::interface_stress`]).
    /// At high Reynolds numbers it is small and the default leaves the run as it was. Not on the
    /// GPU ([`TwoPhase::gpu_blockers`]).
    pub full_viscous_stress: bool,
}

/// Which cells' convection gradients are limited (Barth–Jespersen: the face values a cell
/// extrapolates stay between its own and its neighbours' values).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum GradientLimiter {
    /// Limit on a mesh with rough cells ([`crate::FvMesh::poor`]), and on a good mesh in the cells that
    /// overreach ([`crate::FvMesh::overreaching`]), as the single-phase solvers do; the other cells of a
    /// good mesh keep the full second-order gradient.
    #[default]
    Auto,
    /// Always limit.
    Always,
    /// Never limit (the raw least-squares gradient).
    Off,
}

impl Default for Settings {
    fn default() -> Self {
        Settings {
            phases: Phases::water_air(),
            gravity: [0.0, -9.81, 0.0],
            correctors: 3,
            non_orth_correctors: 0,
            convection: Convection::LinearUpwind,
            alpha: AlphaSettings::default(),
            level_gravity: true,
            time_scheme: TimeScheme::Bdf2,
            momentum_predictor: false,
            outer_iterations: 1,
            relax_u: 1.0,
            gradient_limiter: GradientLimiter::Auto,
            alpha_substeps: 1,
            pressure_tolerance: 1e-12,
            pressure_final_rel_tol: 0.0,
            corrector_rel_tol: 0.01,
            predictor_rel_tol: 0.01,
            full_viscous_stress: false,
        }
    }
}

impl Settings {
    /// Where the linear solves of the momentum predictor end.
    pub(crate) fn predictor_controls(&self) -> Controls {
        let tolerance = if self.predictor_rel_tol > 0.0 { 1e-10 } else { self.pressure_tolerance };
        Controls { tolerance, rel_tol: self.predictor_rel_tol, max_iter: 200 }
    }
}

/// What happened in one time step.
#[derive(Clone, Copy, Debug, Default)]
pub struct StepReport {
    pub time: f64,
    pub dt: f64,
    /// Largest cell Courant number of the flow.
    pub courant: f64,
    /// Largest Courant number at the free surface.
    pub interface_courant: f64,
    pub alpha: AlphaStats,
    /// Initial residual of the first pressure solve.
    pub pressure_residual: f64,
    /// Σ |∇·φ| V relative to Σ |φ| / 2 after the last corrector.
    pub continuity: f64,
    pub max_speed: f64,
    /// Water volume error since the start (see [`TwoPhase::mass_error`]).
    pub mass_error: f64,
    /// Water volume added (+) or removed (−) this step by clipping interpolated α to [0, 1]
    /// in overset fringe cells; zero without overset.
    pub overset_volume_correction: f64,
    /// Linear iterations of the pressure (p_rgh) solves of this step, summed over the correctors
    /// and non-orthogonal corrections.
    pub pressure_iterations: usize,
    /// Whether any of those solves ran out of iterations before reaching its tolerance.
    pub pressure_hit_max_iter: bool,
}

pub struct TwoPhase {
    pub m: FvMesh,
    pub u: [ScalarField; 3],
    pub p_rgh: ScalarField,
    pub alpha: ScalarField,
    /// Volume flux through every face, positive out of the owner.
    pub flux: Vec<f64>,
    pub rho: Vec<f64>,
    pub settings: Settings,
    pub time: f64,
    /// Velocity components solved (z is skipped on 2D meshes).
    pub dims: usize,
    /// g·x at cell and face centres.
    gh: Vec<f64>,
    ghf: Vec<f64>,
    /// Pressure-controlled patches: (patch, total pressure, still water level; None = all air).
    pub(crate) atmosphere: Vec<(usize, f64, Option<f64>)>,
    pressure_fixed: bool,
    /// The correctors of a step, and the ν Δt from which they leave out too much of a fluid's friction on this mesh
    /// (see [`friction`]; made in the first step).
    thick_from: (usize, f64),
    /// Momentum damping rate σ (1/s) per cell from the damping zones.
    damping: Vec<f64>,
    /// Velocity the damping zones relax the flow to (zero by default: still water).
    damping_target: V3,
    /// Uniform acceleration added to the fluid (m/s²), for a frame that accelerates.
    frame_acceleration: V3,
    /// Height of the highest mesh point (reference height of the outlet air pressure).
    top: f64,
    /// Volume swept by each face per unit time when the mesh moves (zero for a fixed mesh);
    /// α and momentum are carried by the flux relative to the faces, `flux − mesh_flux`.
    pub mesh_flux: Vec<f64>,
    /// Points of the mesh as built ([`TwoPhase::apply`] moves the mesh relative to them).
    reference: Vec<V3>,
    /// Wall patches (their velocity follows the mesh when it moves) and slip patches with
    /// their normal axis.
    walls: Vec<usize>,
    slips: Vec<(usize, usize)>,
    /// The damping zones, for preflight and reports.
    pub damping_zones: Vec<DampingZone>,
    /// Water volume at the start and the net volume that has left through the boundary since,
    /// for the mass-error monitor.
    volume0: f64,
    outflow: f64,
    /// Cells set from outside (overset fringe and hole cells), if any.
    pub constraint: Option<std::sync::Arc<dyn CellConstraint>>,
    /// Water volume booked by clipping interpolated α since the start (overset only).
    pub overset_volume_correction: f64,
    /// Linear iterations of all pressure (p_rgh) solves since the start of this run (not
    /// restored from a restart file), and how many of those solves ran out of iterations before
    /// reaching their tolerance. Take the difference across a step for that step's cost.
    pub pressure_iterations_total: u64,
    pub pressure_max_iter_hits: u64,
    overset_patches: Vec<usize>,
    /// Inlets with a still water level ([`FreeSurfaceBc::InletLevel`]).
    inlet_levels: Vec<(usize, f64)>,
    /// Wave inlets ([`FreeSurfaceBc::Wave`]).
    wave_inlets: Vec<(usize, Arc<WaveField>)>,
    /// Time the boundary values and forcing targets are evaluated at (the end of the step
    /// being solved).
    wave_time: f64,
    /// Forcing zones (wave making and absorbing) and their cells.
    pub forcing_zones: Vec<ForcingZone>,
    zone_cells: Vec<Vec<ZoneCell>>,
    /// Water volume the forcing zones put in (+) or took out (−) since the start.
    pub zone_volume: f64,
    /// The RANS model, once switched on with [`TwoPhase::enable_turbulence`]; `None` is
    /// laminar.
    pub turbulence: Option<Turbulence>,
    /// Turbulence boundary condition of each patch (inlets carry a placeholder until
    /// [`TwoPhase::enable_turbulence`] sets their inflow).
    turb_kinds: Vec<TurbBc>,
    /// The time level before the current one, for BDF2 (`None` on the first step).
    previous: Option<PreviousLevel>,
    /// Cell volumes before the last [`TwoPhase::move_mesh`], for the time step that follows:
    /// on a deforming mesh the cells change volume, and α and momentum must carry their old
    /// amounts (α V and ρ u V) into the new volume (geometric conservation).
    volume_before_move: Option<Vec<f64>>,
    /// Whether the mesh moves ([`TwoPhase::move_mesh`]): the walls go with it, but for those that stay
    /// (`stays`), and nothing passes them.
    moves: bool,
    /// Whether the faces have turned under the fluxes since the last step ([`TwoPhase::move_mesh`],
    /// [`TwoPhase::replace_mesh`]).
    turned: bool,
    /// Whether the step to come is done again from its start ([`TwoPhase::restore`]), and the potentials that
    /// made its fluxes divergence free the time before (overset).
    again: bool,
    potentials: Found,
    /// The patches whose walls stay where they are in the room while the mesh moves
    /// ([`TwoPhase::set_moving_walls`]).
    stays: Vec<bool>,
    /// Cavitation ([`super::cavitation`]): the phases are a liquid and its vapour, and liquid
    /// turns into vapour where the pressure falls below the vapour pressure. `None`: two
    /// immiscible fluids, nothing turns into the other.
    pub cavitation: Option<super::cavitation::Cavitation>,
    /// What flows in through a pressure boundary without a still water level
    /// ([`FreeSurfaceBc::Atmosphere`]): air (false, the default) or liquid at rest under its own
    /// weight from the height of the origin (true: the outlet of a cavitation tunnel).
    pub liquid_outside: bool,
    /// Three or more immiscible fluids ([`super::multi`]): their fractions move together, and α
    /// is the share of the density range ρ_air … ρ_water that their mixture has. `None`: α is
    /// the water fraction of two fluids.
    pub multiphase: Option<super::multi::Multiphase>,
    /// Physics zones: porous media, nets, propeller disks and fans ([`super::zones`]). `None`:
    /// no zones.
    pub zones: Option<super::zones::VofZones>,
    /// Surface tension and the contact angle at walls ([`super::surface_tension`]). `None`: no
    /// surface tension.
    pub surface_tension: Option<super::surface_tension::SurfaceTension>,
    /// Heat: the energy equation of the two fluids, with evaporation and condensation at the
    /// free surface ([`super::heat`], [`super::lee`]). `None`: isothermal.
    pub heat: Option<super::heat::VofHeat>,
    /// Rotating zones: frozen-rotor frames (their flux, Coriolis and centrifugal force) and a
    /// zone that turns as a sliding mesh, with the rotors' walls ([`super::rotation`]). `None`:
    /// nothing turns.
    pub rotation: Option<super::rotation::VofRotation>,
    /// What a scale-resolving or damped turbulence run adds: the low-dissipation convection
    /// away from the interface, damping of turbulence at the interface and the time statistics
    /// ([`super::scale`]). `None`: a RANS model as before, or laminar flow.
    pub scale: Option<super::scale::VofScale>,
}

/// Velocity and face fluxes of an earlier time level and the step that led from it.
#[derive(Clone, Debug)]
pub struct PreviousLevel {
    pub u: [Vec<f64>; 3],
    pub flux: Vec<f64>,
    pub dt: f64,
}

impl TwoPhase {
    /// Set up a case. Every non-empty patch needs a condition in `bcs`. α starts at 0 (all air);
    /// fill it with [`super::init::fill`] or [`TwoPhase::set_water`].
    pub fn new(
        m: FvMesh,
        bcs: &[(&str, FreeSurfaceBc)],
        settings: Settings,
    ) -> Result<TwoPhase, String> {
        let m = m.keep_straight();
        let mut u =
            [0, 1, 2].map(|i| ScalarField::uniform(&m, ["Ux", "Uy", "Uz"][i], 0.0, Bc::Fixed));
        let mut p_rgh = ScalarField::uniform(&m, "p_rgh", 0.0, Bc::ZeroGradient);
        let mut alpha = ScalarField::uniform(&m, "alpha.water", 0.0, Bc::ZeroGradient);
        let ni = m.n_internal();
        let sf = m.mesh.face_areas();
        let mut atmosphere = Vec::new();
        let mut pressure_fixed = false;
        let mut walls = Vec::new();
        let mut slips = Vec::new();
        let mut overset_patches = Vec::new();
        let mut inlet_levels = Vec::new();
        let mut wave_inlets = Vec::new();
        let mut turb_kinds = vec![TurbBc::ZeroGradient; m.mesh.patches().len()];
        for (k, patch) in m.mesh.patches().iter().enumerate() {
            if patch.kind == PatchKind::Empty {
                turb_kinds[k] = TurbBc::Empty;
                continue;
            }
            let bc = bcs
                .iter()
                .find(|(n, _)| *n == patch.name)
                .map(|(_, b)| b.clone())
                .ok_or_else(|| format!("no boundary condition for patch {}", patch.name))?;
            let set_u = |u: &mut [ScalarField; 3], v: V3| {
                for f in patch.faces() {
                    for i in 0..3 {
                        u[i].boundary[f - ni] = v[i];
                    }
                }
            };
            match bc {
                FreeSurfaceBc::Wall(v) => {
                    set_u(&mut u, v);
                    walls.push(k);
                    turb_kinds[k] = TurbBc::Wall;
                }
                FreeSurfaceBc::Slip => {
                    let f0 = patch
                        .faces()
                        .next()
                        .ok_or_else(|| format!("patch {} has no faces", patch.name))?;
                    let n = sf[f0];
                    let axis = (0..3)
                        .max_by(|&a, &b| n[a].abs().total_cmp(&n[b].abs()))
                        .unwrap();
                    for f in patch.faces() {
                        let s = sf[f];
                        if (s[axis].abs() / norm(s) - 1.0).abs() > 1e-6 {
                            return Err(format!(
                                "patch {}: slip is only supported on planes normal to x, y or z",
                                patch.name
                            ));
                        }
                    }
                    for (i, c) in u.iter_mut().enumerate() {
                        c.bcs[k] = if i == axis {
                            Bc::Fixed
                        } else {
                            Bc::ZeroGradient
                        };
                    }
                    slips.push((k, axis));
                    set_u(&mut u, [0.0; 3]);
                }
                FreeSurfaceBc::Inlet { velocity, alpha: a } => {
                    set_u(&mut u, velocity);
                    alpha.bcs[k] = Bc::Fixed;
                    for f in patch.faces() {
                        alpha.boundary[f - ni] = a;
                    }
                    turb_kinds[k] = TurbBc::Inlet(Inflow { k: 0.0, omega: 1.0 });
                }
                FreeSurfaceBc::InletLevel { velocity, level } => {
                    set_u(&mut u, velocity);
                    alpha.bcs[k] = Bc::Fixed;
                    inlet_levels.push((k, level));
                    turb_kinds[k] = TurbBc::Inlet(Inflow { k: 0.0, omega: 1.0 });
                }
                FreeSurfaceBc::Wave(w) => {
                    alpha.bcs[k] = Bc::Fixed;
                    wave_inlets.push((k, w));
                    turb_kinds[k] = TurbBc::Inlet(Inflow { k: 0.0, omega: 1.0 });
                }
                FreeSurfaceBc::Atmosphere(_) | FreeSurfaceBc::HydrostaticOutlet { .. } => {
                    for c in u.iter_mut() {
                        c.bcs[k] = Bc::ZeroGradient;
                    }
                    p_rgh.bcs[k] = Bc::Fixed;
                    alpha.bcs[k] = Bc::Fixed;
                    atmosphere.push(match bc {
                        FreeSurfaceBc::HydrostaticOutlet { pressure, level } => {
                            (k, pressure, Some(level))
                        }
                        FreeSurfaceBc::Atmosphere(p0) => (k, p0, None),
                        _ => unreachable!(),
                    });
                    pressure_fixed = true;
                }
                FreeSurfaceBc::Overset => {
                    for c in u.iter_mut() {
                        c.bcs[k] = Bc::ZeroGradient;
                    }
                    overset_patches.push(k);
                }
                FreeSurfaceBc::Empty => {
                    return Err(format!("patch {} is not of kind empty", patch.name))
                }
            }
        }
        let dims = if m.mesh.patches().iter().any(|p| p.kind == PatchKind::Empty) {
            2
        } else {
            3
        };
        let g = settings.gravity;
        let gh = m.mesh.cell_centres().iter().map(|x| dot(g, *x)).collect();
        let ghf = m.mesh.face_centres().iter().map(|x| dot(g, *x)).collect();
        let n = m.n_cells();
        let nf_all = m.mesh.n_faces();
        let points0 = m.mesh.points().to_vec();
        let stays = vec![false; m.mesh.patches().len()];
        let up = height_axis(g);
        let top = m
            .mesh
            .points()
            .iter()
            .map(|&x| dot(x, up))
            .fold(f64::NEG_INFINITY, f64::max);
        let mut s = TwoPhase {
            flux: vec![0.0; m.mesh.n_faces()],
            rho: vec![settings.phases.rho_air; n],
            m,
            u,
            p_rgh,
            alpha,
            settings,
            time: 0.0,
            dims,
            gh,
            ghf,
            atmosphere,
            pressure_fixed,
            thick_from: (0, f64::INFINITY),
            damping: vec![0.0; n],
            damping_target: [0.0; 3],
            frame_acceleration: [0.0; 3],
            top,
            mesh_flux: vec![0.0; nf_all],
            reference: points0,
            walls,
            slips,
            damping_zones: Vec::new(),
            volume0: 0.0,
            outflow: 0.0,
            constraint: None,
            overset_volume_correction: 0.0,
            pressure_iterations_total: 0,
            pressure_max_iter_hits: 0,
            overset_patches,
            inlet_levels,
            wave_inlets,
            wave_time: 0.0,
            forcing_zones: Vec::new(),
            zone_cells: Vec::new(),
            zone_volume: 0.0,
            turbulence: None,
            turb_kinds,
            previous: None,
            volume_before_move: None,
            moves: false,
            turned: false,
            again: false,
            potentials: Found::new(),
            stays,
            cavitation: None,
            liquid_outside: false,
            multiphase: None,
            zones: None,
            surface_tension: None,
            heat: None,
            rotation: None,
            scale: None,
        };
        s.update_properties();
        s.update_boundaries();
        s.flux = s.face_flux(&[
            s.u[0].cells.clone(),
            s.u[1].cells.clone(),
            s.u[2].cells.clone(),
        ]);
        Ok(s)
    }

    /// Fill the water from an indicator function and set the hydrostatic pressure.
    pub fn set_water(&mut self, inside: impl Fn(V3) -> bool) {
        super::init::fill(&self.m, &mut self.alpha, 3, inside);
        if let Some(c) = &self.constraint {
            let c = c.clone();
            self.interpolate_alpha(&*c);
        }
        self.update_properties();
        self.init_hydrostatic();
        self.reset_mass_monitor();
    }

    /// Calm water up to `level` (height measured against gravity, see [`TwoPhase::height`]),
    /// air above, at rest, with the hydrostatic pressure. The water fraction of the cells the
    /// level cuts is exact, so a hydrostatic outlet at the same level starts in balance.
    pub fn set_calm_water(&mut self, level: f64) {
        let up = height_axis(self.settings.gravity);
        super::init::fill_below_plane(&self.m, &mut self.alpha, up, level);
        self.update_properties();
        self.init_hydrostatic();
        self.reset_mass_monitor();
    }

    /// Start from the fractions of [`TwoPhase::multiphase`] as they were placed
    /// ([`super::multi::Multiphase::place`]): α and the densities from them, at rest under the
    /// hydrostatic pressure of the layers, with the volume monitors from here.
    pub fn start_multiphase(&mut self) {
        let Some(mp) = self.multiphase.as_mut() else {
            return;
        };
        self.alpha.cells = mp.alpha();
        mp.reset_monitor(&self.m);
        self.alpha.update_boundary(&self.m, None);
        self.update_properties();
        self.init_hydrostatic();
        self.reset_mass_monitor();
    }

    /// Height of a point against gravity, −g·x/|g| (the y or z coordinate for the usual
    /// gravity directions). With gravity off the z coordinate.
    pub fn height(&self, x: V3) -> f64 {
        dot(x, height_axis(self.settings.gravity))
    }

    /// Add a zone where waves and currents are damped out before they reach the boundary
    /// (a numerical beach): the momentum equation gets a sink −ρ σ u, with σ rising from 0 at
    /// the start of the zone to `strength` at its end as the square of the distance.
    ///
    /// The sink pulls the flow to rest unless [`TwoPhase::set_damping_target`] names another
    /// velocity; in a towing tank, where the water streams past the body, set it to the
    /// inflow, or the zones brake the stream and the water piles up in front of them.
    pub fn add_damping_zone(&mut self, z: DampingZone) {
        let cc = self.m.mesh.cell_centres();
        for (c, x) in cc.iter().enumerate() {
            self.damping[c] += z.rate(*x);
        }
        self.damping_zones.push(z);
    }

    /// Add a forcing zone (wave making or absorbing; see [`super::waves`]).
    pub fn add_forcing_zone(&mut self, z: ForcingZone) {
        let up = height_axis(self.settings.gravity);
        self.zone_cells.push(zone_cells(&self.m, &z, up));
        self.forcing_zones.push(z);
    }

    /// Start from a wave: water below its surface and its velocity at the current time
    /// (calm water at rest if the wave's ramp has not started), with the hydrostatic pressure
    /// of that water. Starting from the full wave saves the time it takes to fill a tank.
    pub fn set_wave(&mut self, wave: &WaveField) {
        let up = height_axis(self.settings.gravity);
        let t = self.time;
        let cc = self.m.mesh.cell_centres().to_vec();
        for c in 0..self.m.n_cells() {
            let (lo, hi) = super::waves::cell_span(&self.m, c, up);
            self.alpha.cells[c] = wave.fraction(cc[c], lo, hi, t);
        }
        self.update_properties();
        self.init_hydrostatic();
        self.set_velocity(|x| wave.velocity(x, t));
        self.reset_mass_monitor();
    }

    /// Velocity that the damping zones relax the flow to: the sink becomes −ρ σ (u − target).
    /// Zero (the default) damps waves and currents out; the inflow velocity of a towing tank
    /// damps only the waves and lets the stream through.
    pub fn set_damping_target(&mut self, target: V3) {
        self.damping_target = target;
    }

    /// Uniform acceleration that the frame adds to every fluid parcel (m/s²): the fictitious
    /// force −a_frame of a frame that accelerates at a_frame. In a towing tank whose inflow is
    /// ramped up, set it to the rate of change of the inflow velocity: the whole tank then
    /// speeds up together, as it does around a towed model, instead of the inflow raising a long
    /// wave at the inlet that sloshes through the tank for many seconds.
    pub fn set_frame_acceleration(&mut self, a: V3) {
        self.frame_acceleration = a;
    }

    /// The inlets that let liquid in up to a level, by patch ([`FreeSurfaceBc::InletLevel`]).
    pub(super) fn inlet_levels(&self) -> &[(usize, f64)] {
        &self.inlet_levels
    }

    /// The patches that let liquid in over their whole height ([`FreeSurfaceBc::Inlet`]).
    pub(super) fn whole_inlets(&self) -> impl Iterator<Item = usize> + '_ {
        let ni = self.m.n_internal();
        let levelled = |k: &usize| self.inlet_levels.iter().any(|(l, _)| l == k) || self.wave_inlets.iter().any(|(w, _)| w == k);
        let liquid = move |k: &usize| self.m.mesh.patches()[*k].faces().any(|f| self.alpha.boundary[f - ni] > 0.5);
        (0..self.turb_kinds.len()).filter(|k| matches!(self.turb_kinds[*k], TurbBc::Inlet(_))).filter(move |k| !levelled(k)).filter(liquid)
    }

    /// The velocity the damping zones relax the flow to ([`TwoPhase::set_damping_target`]).
    pub fn damping_target(&self) -> V3 {
        self.damping_target
    }

    /// The uniform acceleration of the frame ([`TwoPhase::set_frame_acceleration`]).
    pub fn frame_acceleration(&self) -> V3 {
        self.frame_acceleration
    }

    /// The damping rate σ (1/s) of every cell: the sum over the damping zones
    /// ([`TwoPhase::add_damping_zone`]), zero outside them.
    pub fn damping_rates(&self) -> &[f64] {
        &self.damping
    }

    /// Set the cell velocities from a function of position and recompute the face fluxes
    /// (an initial condition; the first pressure solve makes it divergence free).
    pub fn set_velocity(&mut self, f: impl Fn(V3) -> V3) {
        let cc = self.m.mesh.cell_centres().to_vec();
        for (c, x) in cc.into_iter().enumerate() {
            let v = f(x);
            for i in 0..3 {
                self.u[i].cells[c] = v[i];
            }
        }
        self.update_boundaries();
        self.flux = self.face_flux(&[
            self.u[0].cells.clone(),
            self.u[1].cells.clone(),
            self.u[2].cells.clone(),
        ]);
        self.project_velocity();
        self.previous = None;
    }

    /// Make the current velocity divergence free with a density-weighted potential-flow
    /// correction u ← u − ∇φ/ρ, ∇·(∇φ/ρ) = ∇·u (φ = 0 where the pressure is fixed). Used for initial
    /// conditions, so the first time step does not start with a pressure impulse (which on a
    /// non-orthogonal mesh next to light air would throw the air about).
    pub fn project_velocity(&mut self) {
        let m = &self.m;
        let nf = m.mesh.n_faces();
        let mut phi = self.p_rgh.clone();
        phi.cells.iter_mut().for_each(|x| *x = 0.0);
        phi.boundary.iter_mut().for_each(|x| *x = 0.0);
        // Weight 1/ρ: the light air is diverted around obstacles, the water hardly at all, as
        // an impulsive start of the real fluids would do.
        let inv_rho: Vec<f64> = self.rho.iter().map(|r| 1.0 / r).collect();
        let mut ones = ops::interpolate(m, &inv_rho);
        for f in m.n_internal()..nf {
            ones[f] = inv_rho[m.mesh.owner()[f]];
        }
        let div = ops::divergence(m, &self.flux);
        let ctl = Controls {
            tolerance: 1e-13,
            rel_tol: 0.0,
            max_iter: 5000,
        };
        let mut fl = vec![0.0; nf];
        for _ in 0..=self.settings.non_orth_correctors.max(2) {
            let g = grad::least_squares(m, &phi);
            let mut a = ops::laplacian(m, &ones, &phi, Some(&g));
            for (s, d) in a.source.iter_mut().zip(&div) {
                *s -= d;
            }
            if !self.pressure_fixed {
                a.source[0] += a.diag[0] * phi.cells[0];
                a.diag[0] *= 2.0;
            }
            let before = phi.cells.clone();
            solve::pcg(&a, m, &mut phi.cells, &ctl);
            phi.update_boundary(m, None);
            fl = ops::laplacian_flux_after(m, &ones, &phi, Some(&g), &before);
        }
        for f in 0..nf {
            self.flux[f] -= fl[f];
        }
        let straight = ops::laplacian_flux(m, &ones, &phi, None);
        let corr = self.in_the_cells(&fl, || self.fit_faces(&straight));
        for i in 0..self.dims {
            for c in 0..m.n_cells() {
                self.u[i].cells[c] -= corr[c][i];
            }
        }
        for c in self.u.iter_mut() {
            c.update_boundary(&self.m, None);
        }
    }

    /// Hold some cells at values set from outside (overset fringe and hole cells): α is
    /// interpolated after its transport and clipped to [0, 1] there (booked in
    /// [`TwoPhase::overset_volume_correction`]), the velocities after the last pressure corrector, and the
    /// pressure follows its donors while the pressure equation is solved ([`hand_over`]). The water volume counts
    /// each point once. Restarts the mass monitor. Set it before [`TwoPhase::set_water`], whose
    /// hydrostatic start then belongs to all the meshes.
    pub fn set_constraint(&mut self, c: std::sync::Arc<dyn CellConstraint>) {
        self.constraint = Some(c.clone());
        self.refresh_constrained();
        self.interpolate_pressure(&*c);
        self.update_boundaries();
        self.reset_mass_monitor();
    }

    /// Swap in the constraint of a moved overset body (inside a run): like
    /// [`TwoPhase::set_constraint`], but the mass monitor and the pressure keep running.
    pub fn replace_constraint(&mut self, c: std::sync::Arc<dyn CellConstraint>) {
        self.constraint = Some(c.clone());
        self.overset_volume_correction += self.refresh_constrained();
        self.interpolate_pressure(&*c);
        self.update_boundaries();
    }

    /// Give `cells` (just uncovered by a moving body: they were inside the solid) the mean of
    /// their face neighbours among the `known` cells, layer by layer, for u, p_rgh and α.
    pub fn fill_uncovered(&mut self, cells: &[usize], known: &[bool]) {
        if cells.is_empty() {
            return;
        }
        let mesh = &self.m.mesh;
        let (own, nb) = (mesh.owner(), mesh.neighbour());
        let ni = mesh.n_internal_faces();
        let nbrs_of: Vec<Vec<usize>> = cells
            .iter()
            .map(|&c| {
                mesh.cell_faces(c)
                    .iter()
                    .filter(|&&f| f < ni)
                    .map(|&f| if own[f] == c { nb[f] } else { own[f] })
                    .collect()
            })
            .collect();
        let mut have = known.to_vec();
        let mut todo: Vec<usize> = (0..cells.len()).collect();
        for _ in 0..100 {
            if todo.is_empty() {
                break;
            }
            let (mut next, mut set) = (Vec::new(), Vec::new());
            for &t in &todo {
                let n: Vec<usize> = nbrs_of[t].iter().copied().filter(|&o| have[o]).collect();
                if n.is_empty() {
                    next.push(t);
                } else {
                    set.push((cells[t], n));
                }
            }
            for (c, n) in &set {
                let mean = |v: &[f64]| n.iter().map(|&o| v[o]).sum::<f64>() / n.len() as f64;
                for i in 0..3 {
                    self.u[i].cells[*c] = mean(&self.u[i].cells);
                }
                self.p_rgh.cells[*c] = mean(&self.p_rgh.cells);
                self.alpha.cells[*c] = mean(&self.alpha.cells).clamp(0.0, 1.0);
            }
            for (c, _) in set {
                have[c] = true;
            }
            todo = next;
        }
        self.update_properties();
    }

    /// Interpolate u and α into the constrained cells; returns the water volume the α
    /// clipping added.
    fn refresh_constrained(&mut self) -> f64 {
        let Some(c) = self.constraint.clone() else {
            return 0.0;
        };
        for i in 0..self.dims {
            c.update(&mut self.u[i].cells);
        }
        self.interpolate_alpha(&*c);
        let vol = self.m.mesh.cell_volumes();
        let mut added = 0.0;
        for (cell, fr) in c.frozen().iter().enumerate() {
            if *fr {
                let a = &mut self.alpha.cells[cell];
                let clipped = a.clamp(0.0, 1.0);
                added += (clipped - *a) * vol[cell];
                *a = clipped;
            }
        }
        added
    }

    /// Overset mass correction: put back the water volume the hand-over lost or made (the
    /// interpolated α where the surface crosses an overlap is not conservative, and the volume
    /// each point counts with moves with the overlap), so that V = V₀ − outflow. The difference
    /// goes to the solved surface cells in proportion to α(1 − α) (none to pure water or air, so
    /// the surface keeps its shape and nothing appears away from it), clipped to [0, 1].
    /// Returns the volume put in (+) or taken out (−); zero without overset or before the
    /// mass monitor started.
    fn conserve_water(&mut self) -> f64 {
        let Some(c) = self.constraint.clone() else {
            return 0.0;
        };
        if self.volume0.is_nan() || self.volume0 <= 0.0 {
            return 0.0;
        }
        let vol = self.m.mesh.cell_volumes();
        let frozen = c.frozen();
        let cover = c.coverage();
        let w = |k: usize| vol[k] * cover.map_or(1.0, |cv| cv[k]);
        const CUT: f64 = 1e-3;
        let mut put = 0.0;
        for _ in 0..3 {
            let missing = self.volume0 - self.outflow - self.water_volume();
            if missing.abs() < 1e-14 * self.volume0 {
                break;
            }
            // surface cells only (round-off α next to a surface on a face must not get it all)
            let share = |a: f64| {
                if a > CUT && a < 1.0 - CUT {
                    a * (1.0 - a)
                } else {
                    0.0
                }
            };
            let sum: f64 = (0..vol.len())
                .filter(|&k| !frozen[k])
                .map(|k| share(self.alpha.cells[k]) * w(k))
                .sum();
            if sum.is_nan() || sum <= 0.0 {
                break;
            }
            // at most a tenth of a cell's α per pass, the rest the next step
            let scale = (0.1 * sum / (0.25 * missing.abs())).min(1.0);
            for k in (0..vol.len()).filter(|&k| !frozen[k]) {
                let a = &mut self.alpha.cells[k];
                let s = share(*a);
                if s > 0.0 {
                    let new = (*a + scale * missing * s / sum).clamp(0.0, 1.0);
                    put += (new - *a) * w(k);
                    *a = new;
                }
            }
        }
        put
    }

    /// Make the face fluxes divergence free after they were made from the cells' velocities.
    pub fn correct_flux(&mut self) {
        let mut flux = std::mem::take(&mut self.flux);
        self.projection(Found::new()).apply(self, &mut flux);
        self.flux = flux;
    }

    /// The old flux of the momentum equations on the cells solved now: that of the last pressure solve, made
    /// divergence free in the cells that were held then too (an overset hand-over changes which are solved) and with
    /// nothing going into the hand-over. Between two cells that were held then it is exactly nothing (see
    /// [`TwoPhase::step`]); there it starts from the cells' velocities, or water would stop and start again round
    /// a cell that changes hands, and the body feel it. The walls count with the speed they had then.
    fn settled_flux(&self, by: &mut Projection) -> Vec<f64> {
        let of_cells = self.face_flux(&[0, 1, 2].map(|i| self.u[i].cells.clone()));
        let mut flux = self.flux.clone();
        par::update(&mut flux[..self.m.n_internal()], |f, x| if x == 0.0 { of_cells[f] } else { x });
        by.apply(self, &mut flux);
        flux
    }

    /// Each cell as a hydrostatic column: (lowest point height, highest point height, α), with
    /// heights against gravity. Its surface level is lo + α (hi − lo).
    fn columns(&self) -> Vec<(f64, f64, f64)> {
        let g = self.settings.gravity;
        let gm = norm(g).max(1e-300);
        let pts = self.m.mesh.points();
        par::map(self.m.n_cells(), |k| {
            // min/max do not care about repeated points: no distinct-point list (and no Vec).
            let (lo, hi) = self.m.mesh.cell_face_points(k).fold(
                (f64::INFINITY, f64::NEG_INFINITY),
                |(lo, hi), i| {
                    let h = -dot(g, pts[i]) / gm;
                    (lo.min(h), hi.max(h))
                },
            );
            (lo, hi, self.alpha.cells[k].clamp(0.0, 1.0))
        })
    }

    /// α in constrained cells from the surface level of the donor mesh: a quadratic (or even a
    /// bounded) interpolation of α smears the surface over the stencil and puts mixture
    /// density into air cells next to it, which the pressure cannot balance. Where the donors
    /// are all one phase the receptor takes it; elsewhere the donors give the local surface
    /// level l_s (cut donors their own level, pure donors bracket it) and the receptor is
    /// filled up to it: α = (l_s − lo)/(hi − lo), the same column model the pressure uses.
    fn interpolate_alpha(&mut self, c: &dyn CellConstraint) {
        if self.settings.gravity == [0.0; 3] {
            c.update_bounded(&mut self.alpha.cells);
            return;
        }
        let mut found: Vec<(usize, Vec<(usize, f64)>)> = Vec::new();
        if !c.visit_stencils(&mut |r, donors| found.push((r, donors.to_vec()))) {
            c.update_bounded(&mut self.alpha.cells);
            return;
        }
        // One phase: its value (bounded interpolation of identical values).
        let mean = |donors: &[(usize, f64)]| donors.iter().map(|(d, w)| w * self.alpha.cells[*d]).sum::<f64>().clamp(0.0, 1.0);
        // Plane-consistent: the receptor holds the water below the plane that holds the
        // water of its donors and itself (exact on a level surface at any cell angle, as
        // the level gravity term needs).
        let up = height_axis(self.settings.gravity);
        let below_the_plane = |r: usize, donors: &[(usize, f64)]| {
            let group: Vec<usize> = donors.iter().map(|d| d.0).chain([r]).collect();
            self.stencil_level(&group).map_or_else(|| mean(donors), |l| super::init::cell_fraction_below(&self.m, r, up, l))
        };
        let col = if self.level_gravity() { Vec::new() } else { self.columns() };
        let in_its_column = |r: usize, donors: &[(usize, f64)]| match surface_level(&col, donors.iter().map(|d| d.0)) {
            None => mean(donors),
            Some(ls) => {
                let (lo, hi, _) = col[r];
                if hi > lo {
                    ((ls - lo) / (hi - lo)).clamp(0.0, 1.0)
                } else {
                    0.5
                }
            }
        };
        let level = self.level_gravity();
        let out: Vec<(usize, f64)> = found.par_iter().with_min_len(8).map(|(r, d)| (*r, if level { below_the_plane(*r, d) } else { in_its_column(*r, d) })).collect();
        for (r, a) in out {
            self.alpha.cells[r] = a;
        }
    }

    /// Give the constrained cells the pressure of their donors, for the water where it is now (see [`hand_over`]).
    fn interpolate_pressure(&mut self, c: &dyn CellConstraint) {
        self.update_properties();
        match self.hand_over(c) {
            Some(h) => h.set(&mut self.p_rgh.cells),
            None => c.update(&mut self.p_rgh.cells),
        }
    }

    /// Start the mass-error monitor from the current water volume (call after changing α by hand).
    pub fn reset_mass_monitor(&mut self) {
        self.volume0 = self.water_volume();
        self.outflow = 0.0;
        self.zone_volume = 0.0;
        self.previous = None;
    }

    /// Water volume error since the start, relative to the initial volume:
    /// (V − V₀ + net outflow) / V₀. Zero to round-off with the bounded conservative α scheme;
    /// the report shows it so a user can trust that no water was lost or created.
    pub fn mass_error(&self) -> f64 {
        if self.volume0 > 0.0 {
            (self.water_volume() - self.volume0 + self.outflow) / self.volume0
        } else {
            0.0
        }
    }

    /// The mass-error monitor's state: (water volume at the start, net volume out since).
    pub fn mass_monitor(&self) -> (f64, f64) {
        (self.volume0, self.outflow)
    }

    /// Restore the mass-error monitor (checkpoint load).
    /// The time level before the current one that BDF2 uses (velocity components, face
    /// fluxes, and the step from it to the current level); `None` before the second step.
    pub fn previous_level(&self) -> Option<&PreviousLevel> {
        self.previous.as_ref()
    }

    /// Set the earlier time level of BDF2 (checkpoint load); `None` starts with an Euler step.
    pub fn set_previous_level(&mut self, level: Option<PreviousLevel>) {
        self.previous = level;
    }

    pub fn set_mass_monitor(&mut self, volume0: f64, outflow: f64) {
        self.volume0 = volume0;
        self.outflow = outflow;
    }

    /// Recompute density and boundary values after the fields were replaced (checkpoint load).
    pub fn refresh_after_load(&mut self) {
        self.update_properties();
        self.update_boundaries();
    }

    /// Flux relative to the (moving) faces: what carries α and momentum. In a frozen-rotor zone
    /// it is also relative to the zone's frame ([`super::rotation`]).
    pub fn relative_flux(&self) -> Vec<f64> {
        self.relative_to_faces(self.flux.clone())
    }

    /// The volume flux `flux` as the faces see it, which move with the mesh or turn with a rotating zone.
    fn relative_to_faces(&self, flux: Vec<f64>) -> Vec<f64> {
        let mut rel = flux;
        par::update(&mut rel, |f, x| x - self.mesh_flux[f]);
        if self.moves {
            for f in self.closed_faces() {
                rel[f] = 0.0;
            }
        }
        if let Some(r) = &self.rotation {
            r.relative(&mut rel);
        }
        rel
    }

    /// Put the mesh somewhere else before the run, as if it had been built there: with `at` for every point
    /// as built. The fluid does not feel it, unlike [`TwoPhase::move_mesh`]. The slip walls keep the axis that
    /// they had where the mesh was built, as they do when the mesh turns during a run.
    pub fn place(&mut self, at: &fluidcraft_case::Transform) {
        let points: Vec<V3> = self.reference.iter().map(|p| at.apply(*p)).collect();
        let up = height_axis(self.settings.gravity);
        self.top = points.iter().map(|&x| dot(x, up)).fold(f64::NEG_INFINITY, f64::max);
        self.reference.clone_from(&points);
        self.m.set_points(points);
        self.refresh_gravity_heights();
    }

    /// Move the mesh to `points` over the time step `dt` that follows (arbitrary
    /// Lagrangian–Eulerian: the cells move, the fluid is carried by the flux relative to the
    /// faces). The face mesh fluxes are the swept volumes over `dt`, so a rigid motion keeps
    /// every cell volume and the geometric conservation law holds exactly. Walls move with the
    /// mesh (their velocity is the face velocity), the normal velocity on slip patches too.
    /// Cell values stay with their cells; the flux keeps its part that is not the cell
    /// velocities' (the transient Rhie–Chow correction) and its velocity part is rebuilt on the
    /// moved faces. So does the flux of the earlier time level (BDF2), or the water of a mesh that
    /// turns would be told to go another way than its velocity does.
    ///
    /// Where the faces turn, those fluxes no longer add up to nothing in a cell. The step then makes the
    /// flux that carries α divergence free first, as after [`TwoPhase::replace_mesh`]. A mesh that is
    /// pushed without turning keeps its fluxes as they were.
    pub fn move_mesh(&mut self, points: Vec<V3>, dt: f64) {
        let nf = self.m.mesh.n_faces();
        let swept: Vec<f64> = {
            let m = &self.m;
            let old = m.mesh.points();
            par::map(nf, |f| {
                let face = m.mesh.face(f);
                let o: Vec<fluidcraft_motion::Vec3> = face.iter().map(|&i| old[i].into()).collect();
                let n: Vec<fluidcraft_motion::Vec3> =
                    face.iter().map(|&i| points[i].into()).collect();
                fluidcraft_motion::swept_volume(&o, &n)
            })
        };
        let fc_old = self.m.mesh.face_centres().to_vec();
        let uc = [
            self.u[0].cells.clone(),
            self.u[1].cells.clone(),
            self.u[2].cells.clone(),
        ];
        let before = self.face_flux(&uc);
        let previous = self.previous.take();
        let before_previous = previous.as_ref().map(|p| self.face_flux(&p.u));
        // Each cell keeps the pressure of the hydrostatic line through its own surface level
        // (from its α in its old place): p changes by −g ∫ρ dh from the old to the new centre
        // height, water below the level and air above. A pure cell keeps its p_rgh; a cut cell
        // whose centre crosses its level changes it (p_rgh holds the mixture density, and an
        // overset hand-over reads these values before the next pressure solve).
        let col = self.columns();
        let gh_old = std::mem::take(&mut self.gh);
        self.volume_before_move = Some(self.m.mesh.cell_volumes().to_vec());
        let faces_before = self.m.mesh.face_areas().to_vec();
        self.m.set_points(points);
        self.refresh_gravity_heights();
        let gm = norm(self.settings.gravity);
        if gm > 0.0 {
            let ph = self.settings.phases;
            let line =
                |h: f64, l: f64| -gm * (ph.rho_water * h.min(l) + ph.rho_air * (h - l).max(0.0));
            for (c, &(lo, hi, a)) in col.iter().enumerate() {
                let l = lo + a * (hi - lo);
                let (h0, h1) = (-gh_old[c] / gm, -self.gh[c] / gm);
                let p = self.p_rgh.cells[c] + self.rho[c] * gh_old[c] + line(h1, l) - line(h0, l);
                self.p_rgh.cells[c] = p - self.rho[c] * self.gh[c];
            }
        }
        self.mesh_flux = swept.iter().map(|v| v / dt).collect();
        self.moves = true;
        // the flux of the last pressure solve on the faces as they lie now, the walls with the speed they had
        // then: it is the old flux of the step that follows
        let after = self.face_flux(&uc);
        par::update(&mut self.flux, |f, x| x + (after[f] - before[f]));
        if let (Some(mut p), Some(b)) = (previous, before_previous) {
            let a = self.face_flux(&p.u);
            par::update(&mut p.flux, |f, x| x + (a[f] - b[f]));
            self.previous = Some(p);
        }
        let turned = |(now, was): (&V3, &V3)| norm(sub(*now, *was)) > SAME_FACE * norm(*was);
        self.turned = self.m.mesh.face_areas().iter().zip(&faces_before).any(turned);
        let fc = self.m.mesh.face_centres().to_vec();
        let vel = |f: usize| [0, 1, 2].map(|i| (fc[f][i] - fc_old[f][i]) / dt);
        self.set_wall_speed(|f, _| Some(vel(f)));
        self.update_boundaries();
    }

    /// Which walls go with the mesh when it moves ([`TwoPhase::move_mesh`]): those of `patches`, and all of
    /// them before the first call. The others stay where they are in the room, like the sea floor under a boat
    /// that the whole mesh goes with: they keep their own speed, nothing passes them, and the mesh slides
    /// past the water beside them. A floor that went with the boat would draw the whole sea down after it.
    pub fn set_moving_walls(&mut self, patches: &[String]) {
        let of_wall = |k: usize| self.walls.contains(&k) || self.slips.iter().any(|(s, _)| *s == k);
        self.stays = self.m.mesh.patches().iter().enumerate().map(|(k, p)| of_wall(k) && !patches.contains(&p.name)).collect();
    }

    /// The speed of the walls at the end of the step that follows, after [`TwoPhase::move_mesh`]: `speed` of
    /// a face (index, centre), `None` to leave it. The mesh gives the mean speed over the step only, the one
    /// half a step before. A body that gains speed then meets the water it pushes away half a step late: the
    /// force alternates from step to step (a light body the more), and it jumps whenever the step changes
    /// length, by half the added mass's share for a step half as long as the last.
    pub fn set_wall_speed(&mut self, speed: impl Fn(usize, V3) -> Option<V3>) {
        let ni = self.m.n_internal();
        let fc = self.m.mesh.face_centres();
        for &k in self.walls.iter().filter(|k| !self.stays[**k]) {
            for f in self.m.mesh.patches()[k].faces() {
                if let Some(v) = speed(f, fc[f]) {
                    for i in 0..3 {
                        self.u[i].boundary[f - ni] = v[i];
                    }
                }
            }
        }
        for &(k, axis) in self.slips.iter().filter(|(k, _)| !self.stays[*k]) {
            for f in self.m.mesh.patches()[k].faces() {
                if let Some(v) = speed(f, fc[f]) {
                    self.u[axis].boundary[f - ni] = v[axis];
                }
            }
        }
    }

    /// The faces that nothing passes and that go with the mesh, whatever their speed: the walls and the slip
    /// walls, but for those that stay.
    fn closed_faces(&self) -> impl Iterator<Item = usize> + '_ {
        let walls = self.walls.iter().chain(self.slips.iter().map(|(k, _)| k)).filter(|k| !self.stays[**k]);
        walls.flat_map(|&k| self.m.mesh.patches()[k].faces())
    }

    /// Apply a motion contract update (`fluidcraft_motion::WholeDomainMotion` gives a rigid
    /// transform of the mesh as built) for the time step `dt` that follows.
    pub fn apply(&mut self, update: &fluidcraft_case::MeshUpdate, dt: f64) {
        use fluidcraft_case::MeshUpdate;
        let points = match update {
            MeshUpdate::None => return,
            MeshUpdate::Rigid { transform, .. } => {
                self.reference.iter().map(|p| transform.apply(*p)).collect()
            }
            MeshUpdate::Deform { displacement, .. } => self
                .reference
                .iter()
                .zip(displacement)
                .map(|(p, d)| [p[0] + d[0], p[1] + d[1], p[2] + d[2]])
                .collect(),
        };
        self.move_mesh(points, dt);
    }

    /// Recompute g·x at the cell and face centres after the mesh has moved.
    fn refresh_gravity_heights(&mut self) {
        let g = self.settings.gravity;
        self.gh = self
            .m
            .mesh
            .cell_centres()
            .iter()
            .map(|x| dot(g, *x))
            .collect();
        self.ghf = self
            .m
            .mesh
            .face_centres()
            .iter()
            .map(|x| dot(g, *x))
            .collect();
    }

    /// Restore the state saved by [`TwoPhase::snapshot`] (to redo a time step in an outer
    /// coupling iteration).
    pub fn restore(&mut self, snap: &Snapshot) {
        if self.m.mesh.points() != snap.points.as_slice() {
            self.m.set_points(snap.points.clone());
            self.refresh_gravity_heights();
        }
        self.alpha.cells.clone_from(&snap.alpha);
        self.p_rgh.cells.clone_from(&snap.p_rgh);
        for i in 0..3 {
            self.u[i].cells.clone_from(&snap.u[i]);
            self.u[i].boundary.clone_from(&snap.u_boundary[i]);
        }
        self.flux.clone_from(&snap.flux);
        self.mesh_flux.clone_from(&snap.mesh_flux);
        self.time = snap.time;
        self.outflow = snap.outflow;
        self.zone_volume = snap.zone_volume;
        self.overset_volume_correction = snap.overset_volume_correction;
        self.wave_time = snap.time;
        self.previous.clone_from(&snap.previous);
        if let (Some(t), Some(state)) = (self.turbulence.as_mut(), &snap.turbulence) {
            t.restore_state(state);
        }
        if let (Some(c), Some(r)) = (self.cavitation.as_mut(), &snap.cavitation_rate) {
            c.rate.clone_from(r);
        }
        if let (Some(h), Some(state)) = (self.heat.as_mut(), &snap.heat) {
            h.set_state(state);
        }
        self.update_properties();
        self.update_boundaries();
        self.again = true;
    }

    /// The state needed to redo a time step.
    pub fn snapshot(&self) -> Snapshot {
        Snapshot {
            points: self.m.mesh.points().to_vec(),
            alpha: self.alpha.cells.clone(),
            p_rgh: self.p_rgh.cells.clone(),
            u: [0, 1, 2].map(|i| self.u[i].cells.clone()),
            u_boundary: [0, 1, 2].map(|i| self.u[i].boundary.clone()),
            flux: self.flux.clone(),
            mesh_flux: self.mesh_flux.clone(),
            time: self.time,
            outflow: self.outflow,
            zone_volume: self.zone_volume,
            overset_volume_correction: self.overset_volume_correction,
            previous: self.previous.clone(),
            turbulence: self.turbulence.as_ref().map(|t| t.save_state()),
            cavitation_rate: self.cavitation.as_ref().map(|c| c.rate.clone()),
            heat: self.heat.as_ref().map(|h| h.state()),
        }
    }

    /// Put the mesh at `points` with the given face mesh fluxes (restart of a moving-mesh
    /// run); wall and slip velocities are rebuilt from the mesh fluxes' face velocities on the
    /// next [`TwoPhase::move_mesh`].
    pub fn set_mesh_state(&mut self, points: Vec<V3>, mesh_flux: Vec<f64>) {
        self.m.set_points(points);
        self.refresh_gravity_heights();
        self.moves = mesh_flux.iter().any(|x| *x != 0.0);
        self.mesh_flux = mesh_flux;
    }

    /// Points of the mesh as built.
    pub fn reference_points(&self) -> &[V3] {
        &self.reference
    }

    /// The wall patches (by index): their velocity follows the mesh when it moves.
    pub fn wall_patches(&self) -> &[usize] {
        &self.walls
    }

    /// Whether the mesh has a no-slip wall. A RANS model measures the wall distance from the
    /// no-slip walls: without one the distance is not defined ([`TwoPhase::enable_turbulence`]).
    pub fn has_wall(&self) -> bool {
        !self.walls.is_empty()
    }

    /// Gravity vector in m/s².
    pub fn gravity(&self) -> V3 {
        self.settings.gravity
    }

    /// Hydrostatic p_rgh for the current α with the fluid at rest: solves the pressure equation
    /// with zero velocity, so the first step starts in balance.
    pub fn init_hydrostatic(&mut self) {
        self.update_boundaries();
        let m = &self.m;
        let ones = vec![1.0; m.mesh.n_faces()];
        let phig = self.gravity_flux(&ones);
        let div = ops::divergence(m, &phig);
        // Overset: the meshes are solved as one, but where no boundary gives the pressure each by
        // itself ([`solve_pressure`]), and then again (Schwarz) until p_rgh no longer changes.
        let constraint = self.constraint.clone();
        let sweeps = if constraint.is_some() { 200 } else { 1 };
        let c0 = constraint
            .as_ref()
            .and_then(|c| c.frozen().iter().position(|f| !f))
            .unwrap_or(0);
        let hand_over = constraint.as_ref().and_then(|c| self.hand_over(&**c));
        for sweep in 0..sweeps {
            let before = self.p_rgh.cells.clone();
            self.hydrostatic_solve(&div, &ones, c0, hand_over.as_ref());
            if let Some(c) = &constraint {
                match &hand_over {
                    Some(h) => h.set(&mut self.p_rgh.cells),
                    None => c.update(&mut self.p_rgh.cells),
                }
                self.p_rgh.update_boundary(&self.m, None);
                let scale = self.p_rgh.cells.iter().fold(0.0f64, |a, b| a.max(b.abs())) + 1.0;
                let change = before
                    .iter()
                    .zip(&self.p_rgh.cells)
                    .fold(0.0f64, |a, (x, y)| a.max((x - y).abs()));
                if sweep > 0 && change < 1e-10 * scale {
                    break;
                }
            }
        }
    }

    fn hydrostatic_solve(&mut self, div: &[f64], ones: &[f64], c0: usize, hand_over: Option<&HandOver>) {
        let m = &self.m;
        let held = self.constraint.as_deref().map(|constraint| Held { cells: constraint.frozen(), constraint, hand_over });
        for _ in 0..=self.settings.non_orth_correctors {
            let mut a = ops::laplacian(m, ones, &self.p_rgh, None);
            for (s, d) in a.source.iter_mut().zip(div) {
                *s -= d;
            }
            if !self.pressure_fixed {
                a.source[c0] += a.diag[c0] * self.p_rgh.cells[c0];
                a.diag[c0] *= 2.0;
            }
            let ctl = Controls { tolerance: 1e-13, rel_tol: 0.0, max_iter: 5000 };
            solve_pressure(&a, m, &mut self.p_rgh.cells, held.as_ref(), self.pressure_fixed, &ctl);
        }
        self.p_rgh.update_boundary(m, None);
    }

    fn update_properties(&mut self) {
        let ph = self.settings.phases;
        self.rho = self.alpha.cells.iter().map(|&a| ph.rho(a)).collect();
    }

    /// Boundary values that depend on the solution: α at the atmosphere (air flows in, the
    /// cell value flows out) and p_rgh = p₀ − ρ g·x there.
    fn update_boundaries(&mut self) {
        let m = &self.m;
        let ni = m.n_internal();
        let own = m.mesh.owner();
        let ph = self.settings.phases;
        let g = norm(self.settings.gravity);
        let up = height_axis(self.settings.gravity);
        let pts = m.mesh.points();
        let fc = m.mesh.face_centres();
        let heights = |f: usize| {
            m.mesh
                .face(f)
                .iter()
                .map(|&i| dot(pts[i], up))
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), h| {
                    (lo.min(h), hi.max(h))
                })
        };
        for &(k, level) in &self.inlet_levels {
            for f in m.mesh.patches()[k].faces() {
                let (lo, hi) = heights(f);
                self.alpha.boundary[f - ni] = if hi - lo < 1e-12 {
                    if dot(fc[f], up) < level {
                        1.0
                    } else {
                        0.0
                    }
                } else {
                    ((level - lo) / (hi - lo)).clamp(0.0, 1.0)
                };
            }
        }
        for (k, w) in &self.wave_inlets {
            for f in m.mesh.patches()[*k].faces() {
                let (lo, hi) = heights(f);
                self.alpha.boundary[f - ni] = w.fraction(fc[f], lo, hi, self.wave_time);
                let v = w.velocity(fc[f], self.wave_time);
                for i in 0..3 {
                    self.u[i].boundary[f - ni] = v[i];
                }
            }
        }
        for &(k, p0, level) in &self.atmosphere {
            for f in m.mesh.patches()[k].faces() {
                // Outside water fraction: the share of the face below the still water level,
                // from the heights of its points (exact for faces with a horizontal edge).
                let outside = match level {
                    None if self.liquid_outside => 1.0,
                    None => 0.0,
                    Some(l) => {
                        let (lo, hi) = heights(f);
                        if hi - lo < 1e-12 {
                            if dot(fc[f], up) < l {
                                1.0
                            } else {
                                0.0
                            }
                        } else {
                            ((l - lo) / (hi - lo)).clamp(0.0, 1.0)
                        }
                    }
                };
                let a = if self.flux[f] - self.mesh_flux[f] > 0.0 {
                    self.alpha.cells[own[f]]
                } else {
                    outside
                };
                self.alpha.boundary[f - ni] = a;
                let level_gravity = self.level_gravity();
                self.p_rgh.boundary[f - ni] = match level {
                    // liquid outside, at p0 at the height of the origin and hydrostatic about it
                    None if self.liquid_outside => p0 + (ph.rho_water - ph.rho(a)) * self.ghf[f],
                    None => p0 - ph.rho(a) * self.ghf[f],
                    Some(l) if level_gravity => {
                        // The calm water outside as a ghost cell in balance with it: the face
                        // term and the ghost pressure cancel, which leaves the air value plus the
                        // cell's own level potential for the outside level.
                        let p_level = p0 + ph.rho_air * g * (self.top - l);
                        let c = own[f];
                        p_level
                            + ph.rho_air * g * l
                            + self.level_potential(c, dot(m.mesh.cell_centres()[c], up), l)
                    }
                    Some(l) => {
                        // p_rgh of the calm water outside, discretised like a column of cells:
                        // constant in the water (p_l + ρ_w g l) and in the air (p_l + ρ_a g l),
                        // and in a cell the level cuts, the value that balances its mixture
                        // density against both (the level sits at h_lo + α (h_hi − h_lo) there,
                        // as in the cells). With the exact pressure at the face centre instead,
                        // the cut cells would see a jump of order ρ_w g Δh and calm water would
                        // start to flow.
                        let p_level = p0 + ph.rho_air * g * (self.top - l);
                        let (lo, hi) = heights(f);
                        let (pw, pa) =
                            (p_level + ph.rho_water * g * l, p_level + ph.rho_air * g * l);
                        let column = if hi <= l {
                            pw
                        } else if lo >= l {
                            pa
                        } else {
                            pw - g * lo * (ph.rho_water - ph.rho_air) * (1.0 - outside)
                        };
                        // The gravity flux is zero on boundary faces, so carry the density
                        // difference between outside and cell here: the face flux is then driven
                        // by the outside pressure against the cell's own pressure at the face
                        // height, independent of where g·x = 0.
                        column + (ph.rho(outside) - self.rho[own[f]]) * self.ghf[f]
                    }
                };
            }
        }
        for c in self.u.iter_mut() {
            c.update_boundary(m, None);
        }
        self.alpha.update_boundary(m, None);
        self.p_rgh.update_boundary(m, None);
    }

    /// Fluxes of a cell vector field: linear interpolation inside, the velocity condition on
    /// fixed boundary components and the owner value on the others.
    fn face_flux(&self, v: &[Vec<f64>; 3]) -> Vec<f64> {
        let m = &self.m;
        let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
        let sf = m.mesh.face_areas();
        let ni = m.n_internal();
        par::map(m.mesh.n_faces(), |f| {
            if f < ni {
                let w = m.weight[f];
                (0..3).map(|i| (w * v[i][own[f]] + (1.0 - w) * v[i][nb[f]]) * sf[f][i]).sum()
            } else if *self.u[0].bc_of(m, f) == Bc::Empty || self.overset_patches.contains(&m.face_patch[f - ni]) || (self.moves && self.stays[m.face_patch[f - ni]]) {
                // (a wall that stays where the mesh turns past it: its axis is no longer the faces')
                0.0
            } else {
                (0..3)
                    .map(|i| {
                        let vb = if *self.u[i].bc_of(m, f) == Bc::Fixed {
                            self.u[i].boundary[f - ni]
                        } else {
                            v[i][own[f]]
                        };
                        vb * sf[f][i]
                    })
                    .sum()
            }
        })
    }

    /// Gravity face flux −(g·x_f) Δρ |S|²/(d·S) · rAUf, the same face difference as the
    /// implicit part of the pressure Laplacian. Zero on boundary faces (ρ has zero gradient
    /// there, except at the atmosphere where p_rgh carries the hydrostatic part).
    fn gravity_flux(&self, r_auf: &[f64]) -> Vec<f64> {
        if self.level_gravity() {
            return self.level_gravity_flux(r_auf);
        }
        let m = &self.m;
        let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
        let sf = m.mesh.face_areas();
        let mut phig = vec![0.0; m.mesh.n_faces()];
        for f in 0..m.n_internal() {
            let s = sf[f];
            let coef = dot(s, s) / ops::diffusion_ds(m.delta[f], s);
            phig[f] = -self.ghf[f] * (self.rho[nb[f]] - self.rho[own[f]]) * coef * r_auf[f];
        }
        phig
    }

    /// Whether the level-potential gravity term is in use: [`Settings::level_gravity`] with
    /// gravity on. On overset meshes the hand-over then follows the same plane model: receptors
    /// take α below the local water plane and p_rgh − Φ(l) from their donors (the column model
    /// is kept for the mixture term).
    pub fn level_gravity(&self) -> bool {
        self.settings.level_gravity && norm(self.settings.gravity) > 0.0
    }

    /// What of this case the GPU step ([`crate::gpu::GpuTwoPhase`], cargo feature `gpu`) does not
    /// have; empty when it runs on the device. On the device: the two-phase mixture on a fixed mesh
    /// with walls, slip planes, velocity inlets (also with a still water level), pressure
    /// boundaries to the atmosphere or to calm water, 2D (empty patches) or 3D, Euler or BDF2, the
    /// momentum predictor, outer iterations, the non-orthogonal correctors, the plain or the level
    /// gravity flux, damping zones (with their target velocity), the uniform acceleration of the
    /// frame, and laminar flow, k-ω SST or its detached-eddy variants (DES, DDES and IDDES, with
    /// the low-dissipation convection of momentum away from the interface). Not on the device: a
    /// moving mesh, overset constraints, cavitation, heat (evaporation and condensation), more
    /// than two fluids, physics zones, surface tension, rotating zones, forcing zones, wave
    /// inlets, a liquid outside a pressure boundary, periodic faces, large-eddy simulation, the
    /// damping of the turbulence at the interface, the full viscous stress at the interface
    /// ([`Settings::full_viscous_stress`]), and the turbulence models and options
    /// [`Turbulence::gpu_blockers`] names. The caller runs such a case on the CPU.
    pub fn gpu_blockers(&self) -> Vec<String> {
        let mut v = Vec::new();
        let mut no = |cond: bool, what: &str| {
            if cond {
                v.push(what.to_string());
            }
        };
        no(self.mesh_flux.iter().any(|x| *x != 0.0) || self.volume_before_move.is_some(), "a moving mesh (mesh_flux)");
        no(self.constraint.is_some() || !self.overset_patches.is_empty(), "an overset constraint");
        no(self.cavitation.is_some(), "cavitation");
        no(self.heat.is_some(), "heat (the energy equation, evaporation and condensation)");
        no(self.multiphase.is_some(), "more than two fluids (multiphase)");
        no(self.zones.is_some(), "physics zones (porous media, nets, propeller disks, fans)");
        no(self.surface_tension.is_some(), "surface tension");
        no(self.rotation.is_some(), "rotating zones");
        no(!self.forcing_zones.is_empty(), "forcing zones (wave making and absorbing)");
        no(!self.wave_inlets.is_empty(), "wave inlets (FreeSurfaceBc::Wave)");
        no(self.liquid_outside, "liquid outside a pressure boundary (liquid_outside)");
        no(self.m.mesh.coupled().is_some(), "periodic faces or interfaces in a free-surface case (the transport of the volume fraction has no periodic pairs on the device)");
        no(self.scale.as_ref().is_some_and(|s| s.damping.is_some()), "damping of the turbulence at the interface (the source in the ω equation of a free-surface run)");
        no(self.settings.full_viscous_stress, "the full viscous stress at the interface (the transposed part of the viscous stress, Settings::full_viscous_stress)");
        if let Some(t) = &self.turbulence {
            v.extend(t.gpu_blockers());
            // large-eddy simulation is on the device for single-phase flow only
            if t.gpu_blockers().is_empty() && t.les().is_some() {
                v.push("large-eddy simulation in a free-surface case (the subgrid models are on the device for single-phase flow)".to_string());
            }
            // Spalart–Allmaras is on the device for single-phase flow only
            if t.gpu_blockers().is_empty() && t.sa().is_some() {
                v.push("the turbulence model Spalart–Allmaras in a free-surface case (the model is on the device for single-phase flow)".to_string());
            }
            // the realizable k-ε model is on the device for single-phase flow only
            if t.gpu_blockers().is_empty() && t.rke().is_some() {
                v.push("the turbulence model realizable k-ε in a free-surface case (the model is on the device for single-phase flow)".to_string());
            }
        }
        v
    }

    /// The level of the plane that holds the water of an overset stencil, `cells` its donors
    /// with the receptor last, if one of them is clearly cut or they hold both phases (a surface
    /// on a face); `None` when they are all (nearly) one phase, where plain interpolation is
    /// exact and a plane fitted to a trace of water would be wrong. The plane holds the donors'
    /// water when they show the surface themselves: the receptor's own α is the old value (or
    /// what the α step carried into it), and counting it would hold the receptor's plane back
    /// by its own error. Only a surface the donors do not show (one on the face between them
    /// and the receptor) is placed with the receptor's water.
    fn stencil_level(&self, cells: &[usize]) -> Option<f64> {
        const CUT: f64 = 1e-3;
        let a = &self.alpha.cells;
        let surface = |cs: &[usize]| {
            cs.iter().any(|&c| a[c] > CUT && a[c] < 1.0 - CUT)
                || (cs.iter().any(|&c| a[c] >= 0.5) && cs.iter().any(|&c| a[c] < 0.5))
        };
        let donors = &cells[..cells.len().saturating_sub(1)];
        let fit = if surface(donors) {
            donors
        } else if surface(cells) {
            cells
        } else {
            return None;
        };
        Some(super::init::group_level(
            &self.m,
            fit,
            height_axis(self.settings.gravity),
            a,
        ))
    }

    /// Hydrostatic p_rgh of cell `c` (above the air value p_l + ρ_a g l) for a level surface at
    /// height `l`: the true pressure at the centre height h plus ρ_c g h, with the cell's own
    /// mixture density ρ_c. Water cells below the surface give Δρ g l, air cells above it 0.
    fn level_potential(&self, c: usize, h: f64, l: f64) -> f64 {
        let ph = self.settings.phases;
        let g = norm(self.settings.gravity);
        let rho_c = self.rho[c];
        let side = if h < l { ph.rho_water } else { ph.rho_air };
        (rho_c - side) * g * h + (side - ph.rho_air) * g * l
    }

    /// The local level of cut cell `c`: that of the level surface holding the water of the cell
    /// and its face neighbours above and below, and how much it counts, 0 to 1 (see
    /// [`Self::level_gravity_flux`]).
    fn cut_level(&self, c: usize) -> (f64, f64) {
        let m = &self.m;
        let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
        let sf = m.mesh.face_areas();
        let up = height_axis(self.settings.gravity);
        let a = &self.alpha.cells;
        let frozen = self.constraint.as_ref().map(|c| c.frozen());
        // The group lives on the stack for ordinary cells (this runs for every cut cell, in
        // parallel: a Vec per call queues the threads on the allocator).
        let faces = m.mesh.cell_faces(c);
        let mut buf = [0usize; 24];
        let mut heap;
        let group: &mut [usize] = if faces.len() < buf.len() {
            &mut buf[..=faces.len()]
        } else {
            heap = vec![0usize; faces.len() + 1];
            &mut heap[..]
        };
        group[0] = c;
        let vol = m.mesh.cell_volumes();
        let of = |k: usize| (a[k].clamp(0.0, 1.0) * vol[k], vol[k]);
        let (mut water, mut all) = of(c);
        // A boundary face counts the cell itself again (its mirror image), so
        // cells at a wall see the same level as those inside.
        // Overset: held cells (receptors of another mesh's values, holes) count
        // like a boundary too; only cells of the same solved region set the level.
        for (i, &g) in faces.iter().enumerate() {
            // Only neighbours above and below (faces that look up or down by
            // more than 60°): side neighbours on a wave's flank hold the surface
            // at another height, and averaging it in flattens the wave the
            // pressure sees (about 6 % of the height per wave length on 50
            // cells per λ). They count like a boundary face (the cell itself
            // again). A level surface gives every group the same plane.
            let s = sf[g];
            let side = dot(s, up).abs() < 0.5 * norm(s);
            let other = if g >= m.n_internal() || side {
                c
            } else if own[g] == c {
                nb[g]
            } else {
                own[g]
            };
            group[i + 1] = if frozen.is_some_and(|fr| fr[other] && !fr[c]) {
                c
            } else {
                other
            };
            let (w, v) = of(group[i + 1]);
            water += w;
            all += v;
        }
        let share = water / all;
        let clear = (share.min(1.0 - share) / CLEARLY_CUT).min(1.0);
        (super::init::group_level(m, group, up, a), clear * clear)
    }

    /// The gravity flux of [`Settings::level_gravity`]: (Φ_n − Φ_o) |S|²/(d·S) rAUf on faces next
    /// to a cut cell (or between a water and an air cell), Φ the [`Self::level_potential`] for
    /// the local level of the cut cell(s) there (their mean; the α = ½ point between the centres
    /// when neither is cut). The local level of a cut cell is that of the level surface holding
    /// the water of the cell and its face neighbours, so a surface smeared over two or three
    /// cells gets the level a column of cells would give it. On a level surface every face uses the same level, so the face terms
    /// are differences of one cell potential and sum to zero round any loop of faces.
    ///
    /// A cell with a trace of air deep in the water (or of water in the air) has a column that is
    /// all but full: its level is the top of the column, which only says that the surface is no
    /// lower. The cell beside it may well stand higher, on a skewed mesh or along the wall
    /// layers of a slanted plate, and counted as water above the surface: still water beside a cell
    /// with 1e-10 of air got the whole difference in density between their heights as a force.
    /// So a level counts by how clearly the column is cut ([`CLEARLY_CUT`]), and between two cells of
    /// mostly water, or of mostly air, what is left is their force in that fluid, without a level.
    /// Where a surface does pass between two centres it changes nothing: one cell is then
    /// mostly water and the other mostly air.
    pub fn level_gravity_flux(&self, r_auf: &[f64]) -> Vec<f64> {
        let m = &self.m;
        let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
        let sf = m.mesh.face_areas();
        let cc = m.mesh.cell_centres();
        let up = height_axis(self.settings.gravity);
        let a = &self.alpha.cells;
        let cut = |c: usize| a[c] > 1e-10 && a[c] < 1.0 - 1e-10;
        let g = norm(self.settings.gravity);
        if g == 0.0 {
            return vec![0.0; m.mesh.n_faces()];
        }
        let ni = m.n_internal();
        // The local level of every cut cell, all cells in parallel (each is independent; see
        // [`Self::cut_level`]).
        // Cut cells cluster along the surface, so equal slices of the cell range would leave some
        // threads with all the work: list the cut cells and share those out instead.
        let cuts: Vec<usize> = (0..m.n_cells()).into_par_iter().with_min_len(par::MIN_LEN).filter(|&c| cut(c)).collect();
        let cut_levels: Vec<(f64, f64)> = cuts.par_iter().with_min_len(8).map(|&c| self.cut_level(c)).collect();
        // the level of a cell and how much it counts: nothing where the cell is not cut
        let mut level = vec![(0.0, 0.0); m.n_cells()];
        for (&c, &l) in cuts.iter().zip(&cut_levels) {
            level[c] = l;
        }
        par::map(m.mesh.n_faces(), |f| {
            if f >= ni {
                return 0.0;
            }
            let (o, n) = (own[f], nb[f]);
            if self.rho[o] == self.rho[n] && !cut(o) {
                return 0.0;
            }
            let h = [o, n].map(|c| dot(cc[c], up));
            let within = |k: usize, rho: f64| (self.rho[[o, n][k]] - rho) * g * h[k];
            let Some(step) = self.level_step([o, n], &level, h, within) else { return 0.0 };
            let s = sf[f];
            step * (dot(s, s) / ops::diffusion_ds(m.delta[f], s)) * r_auf[f]
        })
    }

    /// The step in the hydrostatic p_rgh from the first of two `cells` to the second (see
    /// [`Self::level_gravity_flux`]); `None` between two uncut cells of one fluid. `level` holds the
    /// level of every cut cell and how much it counts, zeros elsewhere; `height` the heights of the two
    /// centres as the levels are measured; `within(k, ρ)` is the potential of the k-th of the two
    /// inside the fluid of density ρ, but for the level's own term.
    fn level_step(&self, cells: [usize; 2], level: &[(f64, f64)], height: [f64; 2], within: impl Fn(usize, f64) -> f64) -> Option<f64> {
        let ph = self.settings.phases;
        let g = norm(self.settings.gravity);
        let a = cells.map(|c| self.alpha.cells[c]);
        let cut = a.iter().filter(|a| **a > 1e-10 && **a < 1.0 - 1e-10).count();
        let [(l0, w0), (l1, w1)] = cells.map(|c| level[c]);
        let step = |l: f64| {
            let potential = |k: usize| {
                let side = if height[k] < l { ph.rho_water } else { ph.rho_air };
                within(k, side) + (side - ph.rho_air) * g * l
            };
            potential(1) - potential(0)
        };
        let clear = w0.max(w1);
        let surface = || step((w0 * l0 + w1 * l1) / (w0 + w1));
        // the fluid that both cells are mostly made of
        let fluid = if a.iter().all(|a| *a > 0.5) {
            Some(ph.rho_water)
        } else if a.iter().all(|a| *a < 0.5) {
            Some(ph.rho_air)
        } else {
            None
        };
        match fluid {
            _ if clear >= 1.0 => Some(surface()),
            Some(_) if cut == 0 => None,
            Some(rho) => {
                let inside = within(1, rho) - within(0, rho);
                Some(if clear > 0.0 { inside + clear * (surface() - inside) } else { inside })
            }
            None if clear > 0.0 => Some(surface()),
            None if cut > 0 => Some(step((l0 + l1) / cut as f64)),
            None if (a[0] - 0.5) * (a[1] - 0.5) < 0.0 => {
                let t = (0.5 - a[0]) / (a[1] - a[0]);
                Some(step(height[0] + t * (height[1] - height[0])))
            }
            None => None,
        }
    }

    /// Cell vectors from face values F_f of (vector · S_f/|S_f|): least-squares inverse of
    /// Σ S_f F_f/|S_f| = (Σ S_f S_fᵀ/|S_f|) v.
    fn reconstruct(&self, face: &[f64]) -> Vec<V3> {
        let m = &self.m;
        let sf = m.mesh.face_areas();
        par::map(m.n_cells(), |c| {
            let (t, b) = face_sums(m, sf, face, c);
            solve3(t, b)
        })
    }

    /// Cell vectors from what the faces have of them along the lines between the centres, given as fluxes
    /// `straight` (the component along the line times |S|²/|d·S| · |d|, as the pressure's Laplacian makes them): the
    /// least-squares fit that gives a pressure its gradient. It looks at the neighbours round a cell and
    /// not at the areas of its faces. Through walls and all other faces whose flux is given nothing goes.
    fn fit_faces(&self, straight: &[f64]) -> Vec<V3> {
        let m = &self.m;
        let geo = m.diffusion();
        let closed = self.p_rgh.bcs.iter().map(|b| *b != Bc::Fixed).collect();
        grad::fit_lines(m, closed, |f| straight[f] * geo[f][1] / geo[f][0])
    }

    /// Cell vectors from the fluxes `face` of a force or a velocity: [`Self::reconstruct`], which in the mesh's
    /// rough cells ([`crate::FvMesh::rough`]) leans on the fit `fitted` of the parts along the lines between the
    /// centres with a tenth of the weight of the cell's faces ([`LEAN_ON_FIT`]).
    ///
    /// A cell of a thin wall layer under a bend has side faces a thousandth of the size of its top and
    /// bottom, up to 90° off the line to the next centre, and only they say how fast it goes along the wall.
    /// What the over-relaxed Laplacian makes of the small pressure step along the line there is up to 28
    /// times too much (`ops::diffusion_ds`): no flow to speak of, but as the velocity of the cell it is one. Water that
    /// went over a ridge at 1 m/s had 17 m/s in the layers at its top from the first step on. The tenth outweighs those
    /// small faces altogether. Across the cell the large ones keep their say: they know what the wall lets
    /// through, and the fit alone threw water at 400 m/s out of layers 10 µm thin.
    fn in_the_cells(&self, face: &[f64], fitted: impl FnOnce() -> Vec<V3>) -> Vec<V3> {
        let mut v = self.reconstruct(face);
        if self.m.poor {
            let (m, fit) = (&self.m, fitted());
            let sf = m.mesh.face_areas();
            par::update(&mut v, |c, v| {
                if !m.rough[c] {
                    return v;
                }
                let (mut t, mut b) = face_sums(m, sf, face, c);
                let lean = LEAN_ON_FIT * (t[0][0] + t[1][1] + t[2][2]);
                for i in 0..3 {
                    t[i][i] += lean;
                    b[i] += lean * fit[c][i];
                }
                solve3(t, b)
            });
        }
        v
    }

    /// How many diagonals the momentum matrices of a step have: one for all components of the velocity, or one each where a
    /// patch is a symmetry plane or a slip wall, since only the component along its normal feels its friction.
    pub(crate) fn diagonals(&self) -> usize {
        if self.slips.is_empty() {
            1
        } else {
            self.dims
        }
    }

    /// Whether any line between two centres stands askew on its face.
    pub(crate) fn slanted(&self) -> bool {
        self.m.diffusion().par_iter().with_min_len(par::MIN_LEN).any(|[ss, _, k0, k1, k2]| dot([*k0, *k1, *k2], [*k0, *k1, *k2]) > ASKEW * ASKEW * ss)
    }

    /// The force per unit volume left when gravity, the other forces on the faces (`applied`, as fluxes with the
    /// coefficients `r_auf`) and the latest pressure are taken together: along the lines between the
    /// centres, as [`Self::fit_faces`] wants it, and in the cells. Nothing in still water.
    fn net_force(&self, applied: &[f64], r_auf: &[f64], seam: &[(usize, f64)]) -> NetForce {
        let p = ops::laplacian_flux(&self.m, r_auf, &self.p_rgh, None);
        let straight = self.force_on_the_faces(applied, &p, r_auf, seam);
        let cells = self.fit_faces(&straight);
        NetForce { straight, cells }
    }

    /// The force per unit volume on the faces, times their areas, that makes the fluxes `applied` − `p` with the
    /// coefficients `r_auf`; on the faces of an overset case's `seam` the part of it that moves the solved cell
    /// ([`join_at_the_seam`]).
    fn force_on_the_faces(&self, applied: &[f64], p: &[f64], r_auf: &[f64], seam: &[(usize, f64)]) -> Vec<f64> {
        let mut force = par::map(p.len(), |f| if r_auf[f] > 0.0 { (applied[f] - p[f]) / r_auf[f] } else { 0.0 });
        for &(f, part) in seam {
            force[f] *= part;
        }
        force
    }

    /// How much the cells' forces count in [`Self::askew_force`], 0 to 1, by how alike the densities of a cell and
    /// its neighbours are ([`ALIKE`]). At the surface a force per unit volume jumps with the density, and air just
    /// above the water that got a share of the water's would leave at metres per second.
    fn alike(&self) -> Vec<f64> {
        let m = &self.m;
        let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
        par::map(m.n_cells(), |c| {
            let faces = m.mesh.cell_faces(c).iter().filter(|f| **f < m.n_internal());
            let ratio = faces.map(|&f| [self.rho[own[f]], self.rho[nb[f]]]).fold(1.0, |lo: f64, [a, b]| lo.min(a.min(b) / a.max(b)));
            ((ratio - ALIKE[0]) / (ALIKE[1] - ALIKE[0])).clamp(0.0, 1.0)
        })
    }

    /// What the forces along the lines between the centres leave out where a line stands askew on its face: the part
    /// k = S − d |S|²/(d·S) of the face's area times the force `net` of the cells on its two sides, the non-orthogonal
    /// correction of the pressure's Laplacian, for all forces together. Without it a face had tan θ times the net
    /// force along itself too much, at an angle θ, which a finer mesh does not mend: a vortex under water was 8 to 10 % off
    /// after half a turn on cells 11° askew in the mean.
    ///
    /// The forces together and not the pressure alone: they nearly balance, so what is left is smooth, and
    /// nothing in still water. `alike` says how much a cell counts ([`Self::alike`]), `held` which
    /// cells take their values from another mesh: across a face to one of them the other cell's force counts alone.
    fn askew_force(&self, net: &NetForce, alike: &[f64], held: Option<&[bool]>) -> Vec<f64> {
        let m = &self.m;
        let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
        let geo = m.diffusion();
        let ni = m.n_internal();
        let held = |c: usize| held.is_some_and(|h| h[c]);
        par::map(m.mesh.n_faces(), |f| {
            let k = [geo[f][2], geo[f][3], geo[f][4]];
            let o = own[f];
            let (askew, share) = if f < ni {
                let n = nb[f];
                let w = match (held(o), held(n)) {
                    (true, true) => return 0.0,
                    (true, false) => 0.0,
                    (false, true) => 1.0,
                    (false, false) => ops::way_weight(m.weight[f]),
                };
                (w * dot(k, net.cells[o]) + (1.0 - w) * dot(k, m.from_neighbour(f, net.cells[n])), alike[o].min(alike[n]))
            } else if *self.p_rgh.bc_of(m, f) == Bc::Fixed {
                (dot(k, net.cells[o]), alike[o])
            } else {
                return 0.0;
            };
            share * ops::limited(askew, net.straight[f], m.poor)
        })
    }

    /// Courant numbers (all cells, free surface) for a time step `dt` with the current fluxes.
    pub fn courant(&self, dt: f64) -> (f64, f64) {
        let rel = self.relative_flux();
        let co = alpha::cell_courant(&self.m, &rel, dt)
            .into_iter()
            .fold(0.0, f64::max);
        (co, alpha::interface_courant(&self.m, &self.alpha, &rel, dt))
    }

    /// Where the flow and the free-surface Courant numbers are largest for a time step `dt`.
    pub fn courant_spot(&self, dt: f64) -> Option<fluidcraft_case::solver::CourantSpot> {
        let rel = self.relative_flux();
        let co = alpha::cell_courant(&self.m, &rel, dt);
        let at = alpha::interface_cells(&self.m, &self.alpha);
        fluidcraft_case::solver::CourantSpot::of(&co, self.m.mesh.cell_centres(), Some(&at))
    }

    /// The largest time step that keeps the flow Courant number at or below `max_co` and the
    /// free-surface Courant number at or below `max_interface_co`, capped at `max_dt`.
    pub fn stable_dt(&self, max_co: f64, max_interface_co: f64, max_dt: f64) -> f64 {
        let (co, ico) = self.courant(1.0);
        let mut dt = max_dt;
        if co > 0.0 {
            dt = dt.min(max_co / co);
        }
        if ico > 0.0 {
            dt = dt.min(max_interface_co / ico);
        }
        dt
    }

    /// The alpha sub-steps a flow step of `dt` needs for its free-surface Courant number to stay
    /// at or below `max_interface_co` in each sub-step: ⌈Co_surface / limit⌉, within 1 and `cap`.
    pub fn auto_alpha_substeps(&self, dt: f64, max_interface_co: f64, cap: usize) -> usize {
        let (_, ico) = self.courant(dt);
        ((ico / max_interface_co).ceil() as usize).clamp(1, cap.max(1))
    }

    /// Total pressure p = p_rgh + ρ g·x in the cells.
    pub fn pressure(&self) -> Vec<f64> {
        self.p_rgh
            .cells
            .iter()
            .zip(&self.rho)
            .zip(&self.gh)
            .map(|((p, r), g)| p + r * g)
            .collect()
    }

    /// Total pressure on the boundary faces of a patch, with the face centres.
    pub fn patch_pressure(&self, patch: &str) -> Vec<(V3, f64)> {
        let m = &self.m;
        let ni = m.n_internal();
        let fc = m.mesh.face_centres();
        let own = m.mesh.owner();
        let Some(p) = m.mesh.patch(patch) else {
            return Vec::new();
        };
        p.faces()
            .map(|f| {
                (
                    fc[f],
                    self.p_rgh.boundary[f - ni] + self.rho[own[f]] * self.ghf[f],
                )
            })
            .collect()
    }

    /// Total pressure on every boundary face (as [`Self::patch_pressure`]).
    pub(crate) fn boundary_pressure(&self) -> Vec<f64> {
        let (ni, own) = (self.m.n_internal(), self.m.mesh.owner());
        self.p_rgh.boundary.iter().enumerate().map(|(b, p)| p + self.rho[own[ni + b]] * self.ghf[ni + b]).collect()
    }

    /// The faces of the patches named `names`, patch by patch in the mesh's order: centre,
    /// area, total pressure (as [`Self::patch_pressure`]) and the water fraction of the cell
    /// beside the face. Names the mesh has no patch for are left out.
    pub fn wall_faces(&self, names: &[String]) -> Vec<fluidcraft_case::solver::WallFace> {
        let m = &self.m;
        let ni = m.n_internal();
        let (fc, sf, own) = (m.mesh.face_centres(), m.mesh.face_areas(), m.mesh.owner());
        m.mesh
            .patches()
            .iter()
            .filter(|p| names.contains(&p.name))
            .flat_map(|p| p.faces())
            .map(|f| fluidcraft_case::solver::WallFace {
                center: fc[f],
                area: norm(sf[f]),
                pressure: self.p_rgh.boundary[f - ni] + self.rho[own[f]] * self.ghf[f],
                water: self.alpha.cells[own[f]],
            })
            .collect()
    }

    /// Set the velocity of an inlet (or moving wall) patch, for example to ramp a towing
    /// tank's inflow up from rest. Unknown patches are ignored.
    pub fn set_patch_velocity(&mut self, patch: &str, v: V3) {
        let ni = self.m.n_internal();
        if let Some(p) = self.m.mesh.patch(patch) {
            for f in p.faces() {
                for i in 0..3 {
                    self.u[i].boundary[f - ni] = v[i];
                }
            }
        }
    }

    /// Switch on a RANS model with a wall treatment. Inlets get `inflow` unless `per_inlet`
    /// names their patch with its own; the field starts from `inflow`. Call it after the start
    /// velocities and the wall velocities are set: the wall state is built from them. Only k-ω
    /// SST is tested with a free surface; the case checks refuse the models that need more than
    /// the solver has (LES, DES, SST-SAS, the Reynolds stress models).
    ///
    /// The model's equations are solved in kinematic form with the volume flux and the water's
    /// kinematic viscosity, and its ν_t enters the momentum equation as μ_t = ρ ν_t. This is
    /// the usual simplification for ship flows: the turbulence that matters lives in the water
    /// boundary layer and wake; in the air it only has to stay small. No damping of turbulence
    /// at the interface yet. The model needs a no-slip wall for its wall distance
    /// ([`TwoPhase::has_wall`]). The wall distance is not moved with the mesh: it holds for
    /// the whole domain moving as one rigid body, not for an overset body mesh.
    pub fn enable_turbulence(
        &mut self,
        model: Model,
        treatment: WallTreatment,
        inflow: Inflow,
        per_inlet: &[(&str, Inflow)],
    ) -> Result<(), String> {
        let bcs: Vec<TurbBc> = self
            .turb_kinds
            .iter()
            .zip(self.m.mesh.patches())
            .map(|(b, p)| match b {
                TurbBc::Inlet(_) => TurbBc::Inlet(
                    per_inlet
                        .iter()
                        .find(|(n, _)| *n == p.name)
                        .map_or(inflow, |t| t.1),
                ),
                b => *b,
            })
            .collect();
        let ph = self.settings.phases;
        let nu_w = ph.mu_water / ph.rho_water;
        let mut t = Turbulence::new(&self.m, model, treatment, &bcs, inflow, nu_w)?;
        // the model's equations are solved once in a time step: an under-relaxation left in would let through
        // a part of the step's change only, and the turbulence would live more slowly than the flow
        t.model.set_relaxation(1.0);
        t.refresh_wall(&self.m, &self.u, nu_w);
        self.turbulence = Some(t);
        Ok(())
    }

    /// The turbulence kind of every patch (for the quadratic constitutive relation).
    pub(super) fn turbulence_kinds(&self) -> &[TurbBc] {
        &self.turb_kinds
    }

    /// The viscosity of the mixture, α μ_l(T) + (1 − α) μ_g(T), in every cell and on every
    /// boundary face (Pa·s), when a fluid's viscosity follows a law of the temperature
    /// ([`super::laws`]); `None` for the constant viscosities of [`Phases`].
    pub fn law_viscosity(&self) -> Option<(Vec<f64>, Vec<f64>)> {
        let h = self.heat.as_ref()?;
        let l = h.laws.as_ref().filter(|l| l.viscosity_acts())?;
        let cells = (0..self.m.n_cells()).map(|c| l.mixture_viscosity(self.alpha.cells[c], h.t.cells[c])).collect();
        let boundary = (0..self.alpha.boundary.len()).map(|b| l.mixture_viscosity(self.alpha.boundary[b], h.t.boundary[b])).collect();
        Some((cells, boundary))
    }

    /// The liquid's kinematic viscosity μ_l(T)/ρ_l in every cell and on every boundary face,
    /// m²/s, when it follows a law of the temperature: what the turbulence models take as the
    /// molecular viscosity ([`crate::local_viscosity`]).
    pub fn law_liquid_nu(&self) -> Option<crate::turbulence::LocalNu> {
        let h = self.heat.as_ref()?;
        let l = h.laws.as_ref().filter(|l| l.viscosity_acts())?;
        let rho = self.settings.phases.rho_water;
        Some(crate::turbulence::LocalNu {
            cells: h.t.cells.iter().map(|&t| l.viscosity(0, t) / rho).collect(),
            boundary: h.t.boundary.iter().map(|&t| l.viscosity(0, t) / rho).collect(),
        })
    }

    /// Dynamic viscosity of the momentum flux through wall face `f`: the phase mixture's μ,
    /// scaled by the wall treatment where a wall law carries the shear.
    fn wall_mu(&self, f: usize) -> f64 {
        let ph = self.settings.phases;
        let ni = self.m.n_internal();
        let a = self.alpha.boundary[f - ni];
        let mu = match &self.multiphase {
            Some(mp) => mp.boundary_viscosity(f - ni),
            None => match self.heat.as_ref().and_then(|h| h.laws.as_ref().filter(|l| l.viscosity_acts()).map(|l| l.mixture_viscosity(a, h.t.boundary[f - ni]))) {
                Some(mu) => mu,
                None => ph.mu(a),
            },
        };
        match &self.turbulence {
            Some(t) => match &t.local_nu {
                // the wall treatment's share against the liquid's viscosity at the wall
                Some(l) => mu * t.wall.nu_wall(f - ni, l.boundary[f - ni]) / l.boundary[f - ni],
                None => {
                    let nu_w = ph.mu_water / ph.rho_water;
                    mu * t.wall_nu(f - ni, nu_w) / nu_w
                }
            },
            None => mu,
        }
    }

    /// Force of the fluid on each face of the wall patch `patch`, split into pressure and
    /// viscous (shear) parts, with the face centre: (centre, pressure force, viscous force), N.
    /// S_f points out of the fluid, so these are the loads on the body. The pressure is the
    /// face value of [`TwoPhase::patch_pressure`]; the shear is the wall flux of the momentum
    /// equation, μ_w (u_c − u_wall) / d_n |S|, with the owner value moved to the wall normal
    /// through the face centre.
    pub fn wall_tractions(&self, patch: &str) -> Vec<(V3, V3, V3)> {
        let m = &self.m;
        let ni = m.n_internal();
        let sf = m.mesh.face_areas();
        let fc = m.mesh.face_centres();
        let own = m.mesh.owner();
        let Some(p) = m.mesh.patches().iter().find(|p| p.name == patch) else {
            return Vec::new();
        };
        let gu: Vec<Vec<V3>> = (0..3).map(|i| grad::least_squares(m, &self.u[i])).collect();
        let pressure = self.patch_pressure(patch);
        p.faces()
            .zip(pressure)
            .map(|(f, (_, pf))| {
                let s = sf[f];
                let area = norm(s);
                let n = [s[0] / area, s[1] / area, s[2] / area];
                let c = own[f];
                let dn = dot(m.delta[f], n);
                let dt = [
                    m.delta[f][0] - dn * n[0],
                    m.delta[f][1] - dn * n[1],
                    m.delta[f][2] - dn * n[2],
                ];
                let du: V3 = [0, 1, 2]
                    .map(|i| self.u[i].cells[c] + dot(gu[i][c], dt) - self.u[i].boundary[f - ni]);
                let mu = self.wall_mu(f);
                (
                    fc[f],
                    [pf * s[0], pf * s[1], pf * s[2]],
                    [0, 1, 2].map(|i| mu * du[i] / dn * area),
                )
            })
            .collect()
    }

    /// Water volume Σ α V.
    pub fn water_volume(&self) -> f64 {
        let cover = self.constraint.as_ref().and_then(|c| c.coverage());
        self.alpha
            .cells
            .iter()
            .zip(self.m.mesh.cell_volumes())
            .enumerate()
            .map(|(c, (a, v))| a * v * cover.map_or(1.0, |w| w[c]))
            .sum()
    }

    /// Relax α towards the forcing zones' targets, implicitly: α ← (α + Δt Σσ α_ref) / (1 + Δt Σσ).
    /// Returns the water volume this put in (+) or took out (−).
    fn relax_alpha(&mut self, dt: f64) -> f64 {
        if self.forcing_zones.is_empty() {
            return 0.0;
        }
        let up = height_axis(self.settings.gravity);
        let n = self.m.n_cells();
        let cc = self.m.mesh.cell_centres();
        let vol = self.m.mesh.cell_volumes();
        let mut rate = vec![0.0; n];
        let mut target = vec![0.0; n];
        for (z, cells) in self.forcing_zones.iter().zip(&self.zone_cells) {
            for zc in cells {
                rate[zc.cell] += zc.sigma;
                target[zc.cell] += zc.sigma
                    * z.target
                        .fraction(cc[zc.cell], zc.lo, zc.hi, up, self.wave_time);
            }
        }
        let frozen = self.constraint.as_ref().map(|c| c.frozen().to_vec());
        let mut added = 0.0;
        for c in 0..n {
            if rate[c] > 0.0 && frozen.as_ref().is_none_or(|f| !f[c]) {
                let a = &mut self.alpha.cells[c];
                let new = ((*a + dt * target[c]) / (1.0 + dt * rate[c])).clamp(0.0, 1.0);
                added += (new - *a) * vol[c];
                *a = new;
            }
        }
        added
    }

    /// Advance one time step of size `dt`.
    pub fn step(&mut self, dt: f64) -> StepReport {
        let st = self.settings;
        let (co, ico) = self.courant(dt);
        let n = self.m.n_cells();
        let nf = self.m.mesh.n_faces();
        let ni = self.m.n_internal();
        // whether the correctors leave out too much of the friction inside a fluid (see `friction`)
        let thick = self.thick(dt);

        self.wave_time = self.time + dt;
        // 1. Phase fraction and mass flux.
        if let Some(t) = self.turbulence.as_mut() {
            t.store_old();
        }
        self.update_boundaries();
        let rho_old = self.rho.clone();
        let before = std::mem::take(&mut self.potentials);
        let again = std::mem::take(&mut self.again);
        let mut projection = self.constraint.is_some().then(|| self.projection(if again { before } else { Found::new() }));
        let flux_old = projection.as_mut().map_or_else(|| self.flux.clone(), |by| self.settled_flux(by));
        let u_old: [Vec<f64>; 3] = [0, 1, 2].map(|i| self.u[i].cells.clone());
        let previous = match st.time_scheme {
            TimeScheme::Bdf2 => self.previous.take(),
            TimeScheme::Euler => None,
        };
        // With BDF2 the α step carries the flux extrapolated to the middle of the step,
        // φⁿ + ω/2 (φⁿ − φⁿ⁻¹) (Adams–Bashforth 2; still divergence free). With φⁿ alone the
        // pair "α forward with the old flux, momentum by BDF2" makes a wave grow about 2π²/N
        // per period at N steps per period, as backward Euler damps it; with the extrapolated
        // flux it is second order and neutral.
        let mut carried = flux_old.clone();
        if let Some(p) = &previous {
            let h = 0.5 * dt / p.dt;
            par::update(&mut carried, |f, x| x + h * (x - p.flux[f]));
        }
        // Nothing passes a wall that moves with the mesh.
        if self.moves {
            for f in self.closed_faces() {
                carried[f] = self.mesh_flux[f];
            }
        }
        // A body that gained speed pushes on fluid that still has its old speed, and after an overset
        // hand-over cells are solved that were held before: the flux that carries α is made divergence free
        // for the walls and the cells of this step, or α would leave its bounds (by Δv Δt / h beside the
        // wall). Only α rides on it: the momentum equations start from the flux the fluid had, and it is
        // their pressure that sets it in motion (a flux that already moves with the body would leave the
        // pressure nothing to do, and the body would not feel the water it has to push away).
        if let (Some(c), Some(by)) = (&self.constraint, &mut projection) {
            by.apply(self, &mut carried);
            // Held cells take α from their donors. Inside a body there are none, and there it stays as it is.
            let held = c.frozen();
            let (own, nb) = (self.m.mesh.owner(), self.m.mesh.neighbour());
            par::update(&mut carried[..ni], |f, x| if held[own[f]] && held[nb[f]] { 0.0 } else { x });
        }
        // So is it where the faces have turned under the fluid, with a sliding zone or the whole mesh. The pressure of
        // the step turns the fluid with them.
        if std::mem::take(&mut self.turned) && projection.is_none() {
            self.projection(Found::new()).apply(self, &mut carried);
        }
        self.potentials = projection.map_or_else(Found::new, |by| by.found);
        let rel = self.relative_to_faces(carried);
        // Heat: α at the start of the step, before it is rescaled to a deformed cell's volume.
        let alpha_start: Option<Vec<f64>> = self.heat.as_ref().map(|_| self.alpha.cells.clone());
        // A deformed cell holds the water it had in its old volume: α V is what is carried.
        let vol_old = self.volume_before_move.take();
        if let Some(vo) = &vol_old {
            let vn = self.m.mesh.cell_volumes();
            for c in 0..n {
                self.alpha.cells[c] *= vo[c] / vn[c];
            }
        }
        let (alpha_flux, astats) = match self.cavitation.as_mut() {
            // more fluids: their fractions move together and α follows their density
            None if self.multiphase.is_some() => {
                let mp = self.multiphase.as_mut().expect("checked by the guard");
                mp.alpha_step(&self.m, &mut self.alpha, &rel, dt, &st.alpha)
            }
            // evaporation and condensation (Lee): the rates of the last energy solve, the ones
            // the fluxes of the last pressure solve carry
            None if self.heat.as_ref().is_some_and(|h| h.lee.is_some()) => {
                let lee = self
                    .heat
                    .as_mut()
                    .and_then(|h| h.lee.as_mut())
                    .expect("checked by the guard");
                let r = lee.alpha_step(&self.m, &mut self.alpha, &rel, dt, &st.alpha, &st.phases);
                self.outflow += lee.last_transferred;
                r
            }
            None => alpha::advance_substeps(&self.m, &mut self.alpha, &rel, dt, &st.alpha, st.alpha_substeps),
            Some(cav) => {
                // u·∇α and the mass transfer of the last pressure solve; liquid that turned into
                // vapour counts as gone for the volume monitor
                let r = cav.alpha_step(&self.m, &mut self.alpha, &rel, dt, &st.alpha, &st.phases);
                self.outflow += cav.last_transferred;
                r
            }
        };
        self.outflow += astats.boundary_outflow;
        let forced = self.relax_alpha(dt);
        self.zone_volume += forced;
        self.outflow -= forced;
        let clipped = self.refresh_constrained();
        self.overset_volume_correction += clipped + self.conserve_water();
        self.update_properties();
        let constraint = self.constraint.clone();
        // the water stays where it is now to the end of the step, and so does what the held cells make of
        // their donors' pressures
        let hand_over = constraint.as_ref().and_then(|c| self.hand_over(&**c));
        if let Some(c) = &constraint {
            // The α step changed ρ; keep the pressure p = p_rgh + ρ g·x of the solved cells, so
            // that the hand-over reads a p_rgh that belongs to the new densities (a donor
            // whose α the surface just reached would otherwise hand over its old air p_rgh
            // under a water potential).
            for c in 0..n {
                self.p_rgh.cells[c] += (rho_old[c] - self.rho[c]) * self.gh[c];
            }
            match &hand_over {
                Some(h) => h.set(&mut self.p_rgh.cells),
                None => c.update(&mut self.p_rgh.cells),
            }
        }
        self.update_boundaries();
        let frozen: Option<Vec<bool>> = constraint.as_ref().map(|c| c.frozen().to_vec());
        let held = constraint.as_deref().map(|constraint| Held { cells: constraint.frozen(), constraint, hand_over: hand_over.as_ref() });
        let ph = st.phases;
        let rho_flux: Vec<f64> = par::map(nf, |f| {
            ph.rho_air * rel[f] + (ph.rho_water - ph.rho_air) * alpha_flux[f]
        });
        // Heat: the energy equation with the fluxes of the α step just taken, then the new
        // evaporation and condensation rates (see `super::heat`).
        if let Some(a0) = &alpha_start {
            let p_abs: Option<Vec<f64>> = match self.heat.as_ref().and_then(|h| h.lee.as_ref()) {
                Some(l) if !l.saturation.is_constant() => Some(
                    self.pressure()
                        .iter()
                        .map(|p| p + l.reference_pressure)
                        .collect(),
                ),
                _ => None,
            };
            let nut = self.turbulence.as_ref().map(|t| t.nut().to_vec());
            // At the no-slip walls the energy equation takes the eddy viscosity of the wall law
            // (ν_w − ν, as the momentum equation's wall flux has it: `wall_mu`), not the wall cell's
            // own, which is the centre's in the log layer (see `super::heat`).
            let wall_nut: Option<Vec<f64>> = self.turbulence.as_ref().map(|t| {
                let nu_w = ph.mu_water / ph.rho_water;
                let ni = self.m.n_internal();
                let mut v = vec![f64::NAN; self.m.mesh.n_faces() - ni];
                for w in &t.wall.faces {
                    v[w.face - ni] = (t.wall_nu(w.face - ni, nu_w) - nu_w).max(0.0);
                }
                v
            });
            if let Some(h) = self.heat.as_mut() {
                h.solve(
                    &self.m,
                    a0,
                    vol_old.as_deref(),
                    &self.alpha,
                    &rel,
                    &alpha_flux,
                    nut.as_deref(),
                    wall_nut.as_deref(),
                    p_abs.as_deref(),
                    &ph,
                    dt,
                );
            }
        }
        // Physics zones: their force per unit volume, from the velocities at the start of the
        // step and the fluids' fractions after the α step (see `super::zones`).
        let zone_terms = self.zone_terms(dt);
        // Frozen-rotor frames: the shift of the Coriolis force, with the mixture density after
        // the α step (the force itself is a face flux, below; see `super::rotation`).
        let frame_terms = self
            .rotation
            .as_ref()
            .and_then(|r| r.shift(&self.m, &self.u, &self.rho, dt));

        // 2.–3. Momentum and pressure, repeated over the outer iterations (the α step and the
        // mass flux it carried stay as they are).
        let mut res_p = 0.0;
        let mut p_iters = 0usize;
        let mut p_hit_max = false;
        let outers = st.outer_iterations.max(1);
        for outer in 0..outers {
        let last_outer = outer + 1 == outers;
        // 2. Momentum matrices.
        let m = &self.m;
        let vol = m.mesh.cell_volumes().to_vec();
        let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
        // fluids whose viscosity follows the temperature: α μ_l(T) + (1 − α) μ_g(T)
        let laws_mu = self.law_viscosity();
        let mut mu_cells: Vec<f64> = match (&self.turbulence, &laws_mu) {
            // μ + ρ ν_t: the eddy viscosity of the model carried by the mixture density.
            (Some(t), None) => {
                let nut = t.nut();
                par::map(n, |c| ph.mu(self.alpha.cells[c]) + self.rho[c] * nut[c])
            }
            (None, None) => self.alpha.cells.iter().map(|&a| ph.mu(a)).collect(),
            (Some(t), Some((mu, _))) => {
                let nut = t.nut();
                par::map(n, |c| mu[c] + self.rho[c] * nut[c])
            }
            (None, Some((mu, _))) => mu.clone(),
        };
        let mut mu_f = ops::interpolate(m, &mu_cells);
        for f in ni..nf {
            mu_f[f] = match &laws_mu {
                Some((_, b)) => b[f - ni],
                None => ph.mu(self.alpha.boundary[f - ni]),
            };
        }
        // More fluids: the mixture's viscosity Σ β_k μ_k from their fractions (not a function
        // of α).
        if let Some(mp) = &self.multiphase {
            let (mut cells, faces) = mp.viscosity();
            if let Some(t) = &self.turbulence {
                for c in 0..n {
                    cells[c] += self.rho[c] * t.nut()[c];
                }
            }
            mu_f = ops::interpolate(m, &cells);
            mu_f[ni..].copy_from_slice(&faces);
            mu_cells = cells;
        }
        if self.turbulence.is_some() {
            for &k in &self.walls {
                for f in m.mesh.patches()[k].faces() {
                    mu_f[f] = self.wall_mu(f);
                }
            }
        }
        // Forcing zones: −ρ σ (u − u_ref), implicit; Σσ per cell and Σ σ u_ref.
        let mut forcing_rate = vec![0.0; n];
        let mut forcing_target: [Vec<f64>; 3] = [vec![0.0; n], vec![0.0; n], vec![0.0; n]];
        {
            let cc = m.mesh.cell_centres();
            for (z, cells) in self.forcing_zones.iter().zip(&self.zone_cells) {
                for zc in cells {
                    let v = z.target.velocity(cc[zc.cell], self.wave_time);
                    forcing_rate[zc.cell] += zc.sigma;
                    for i in 0..3 {
                        forcing_target[i][zc.cell] += zc.sigma * v[i];
                    }
                }
            }
        }
        // BDF2 with a variable step, ω = Δt/Δt_old: ∂u/∂t ≈ (a0 uⁿ⁺¹ + a1 uⁿ + a2 uⁿ⁻¹)/Δt,
        // a0 = (1+2ω)/(1+ω), a1 = −(1+ω), a2 = ω²/(1+ω). The conservative Euler term
        // (ρⁿ⁺¹uⁿ⁺¹ − ρⁿuⁿ)/Δt stays, so momentum matches the α (mass) step, and ρⁿ⁺¹ times
        // the difference of the two schemes, ((a0−1) uⁿ⁺¹ + (a1+1) uⁿ + a2 uⁿ⁻¹)/Δt, is added:
        // a second difference in time that vanishes when u changes linearly.
        let (e0, e1, e2) = match &previous {
            Some(p) => {
                let w = dt / p.dt;
                (w / (1.0 + w), w, w * w / (1.0 + w))
            }
            None => (0.0, 0.0, 0.0),
        };
        // The (∇u)ᵀ part of the viscous stress: the whole of it where the viscosity jumps when
        // the full stress at the interface is on (see `stress`; it is also what a rigid rotation
        // under a surface that is not level needs, so the rotating zones' own term, see `frame`,
        // is not added to it); else only in rotating zones.
        let stress_t = if st.full_viscous_stress {
            Some(self.interface_stress(&mu_f, &mu_cells))
        } else {
            self.transpose_stress(&mu_f)
        };
        let mut mats: Vec<LduMatrix> = Vec::with_capacity(3);
        // a scale-resolving model: the low-dissipation convection away from the interface; the
        // quadratic constitutive relation's force
        let mut low = self.low_dissipation();
        let qcr = self.qcr_force();
        // the gradient of a component, and as convection takes it
        let slopes = |i: usize| {
            let gu = grad::least_squares(m, &self.u[i]);
            let gc = match st.gradient_limiter {
                GradientLimiter::Auto => grad::for_convection(m, &self.u[i], &gu, st.convection),
                GradientLimiter::Always => grad::barth_jespersen(m, &self.u[i], &gu),
                GradientLimiter::Off => gu.clone(),
            };
            (gu, gc)
        };
        if let Some(l) = &mut low {
            l.weigh(m, &rho_flux, &self.u, |i| slopes(i).1);
        }
        for i in 0..3 {
            let (gu, gc) = slopes(i);
            let mut a = match &low {
                Some(l) => super::scale::convection(m, &rho_flux, &self.u[i], &gc, st.convection, l),
                None => ops::convection(m, &rho_flux, &self.u[i], st.convection, Some(&gc)),
            };
            if let Some(q) = &qcr {
                for c in 0..n {
                    a.source[c] += vol[c] * q[c][i];
                }
            }
            a.add(&ops::laplacian(m, &mu_f, &self.u[i], Some(&gu)));
            let (rho, damping) = (&self.rho, &self.damping);
            let (damping_target, frame_acceleration) =
                (self.damping_target[i], self.frame_acceleration[i]);
            a.diag
                .par_iter_mut()
                .zip(a.source.par_iter_mut())
                .enumerate()
                .with_min_len(par::MIN_LEN)
                .for_each(|(c, (d, src))| {
                    *d += rho[c] * vol[c] * ((1.0 + e0) / dt + damping[c] + forcing_rate[c]);
                    if let Some(p) = &previous {
                        *src += rho[c] * vol[c] * (e1 * u_old[i][c] - e2 * p.u[i][c]) / dt;
                    }
                    let v_old = vol_old.as_ref().map_or(vol[c], |v| v[c]);
                    *src += rho_old[c] * u_old[i][c] * v_old / dt
                        + rho[c]
                            * vol[c]
                            * (damping[c] * damping_target
                                + forcing_target[i][c]
                                + frame_acceleration);
                    if let Some((su, sp)) = &zone_terms {
                        *d += sp[c] * vol[c];
                        *src += su[i][c] * vol[c];
                    }
                    if let Some((su, sp)) = &frame_terms {
                        *d += sp[c] * vol[c];
                        *src += su[i][c] * vol[c];
                    }
                    if let Some(t) = &stress_t {
                        *src += t[i][c];
                    }
                });
            mats.push(a);
        }
        // Cavitation: the mixture's mass balance of the step, (ρV − ρ⁰V⁰)/Δt + Σ ρφ, is zero only
        // as far as the α step took the rate its fluxes carry (the boundedness limit and the lag
        // of one step leave a remainder E). The conservative momentum equation would turn E into
        // a force −E u, so it is taken out (at most half the time term, to keep the diagonal).
        if self.cavitation.is_some() || self.heat.as_ref().is_some_and(|h| h.lee.is_some()) {
            let net = ops::divergence(m, &rho_flux);
            for c in 0..n {
                let v_old = vol_old.as_ref().map_or(vol[c], |v| v[c]);
                let e = ((self.rho[c] * vol[c] - rho_old[c] * v_old) / dt + net[c])
                    .min(0.5 * self.rho[c] * vol[c] / dt);
                for a in mats.iter_mut() {
                    a.diag[c] -= e;
                }
            }
        }
        // What a force makes of each component of a cell's velocity, V/A. (With the largest diagonal for all
        // of them, and what the others have less of from their latest velocities, a thick fluid between two
        // symmetry planes hardly moved.)
        let each = self.diagonals();
        let r_a: Vec<Vec<f64>> = mats[..each].iter().map(|a| par::map(n, |c| vol[c] / a.diag[c])).collect();
        let mut r_auf = through_faces(m, &r_a, |r| on_the_faces(m, r));
        let seam = frozen.as_ref().map_or_else(Vec::new, |fr| join_at_the_seam(m, fr, &r_a, &mut r_auf));
        // Transient Rhie–Chow: the part of HbyA that comes from the old time level uses the old
        // face flux instead of the interpolated old velocity.
        // Coefficient ρⁿ rAU / Δt per cell (close to 1), interpolated as a whole: interpolating
        // ρ and rAU separately across the surface would multiply the correction by up to ρ_w/ρ_a.
        // With BDF2 the old levels enter with (ρⁿ + ω ρⁿ⁺¹) and −a2 ρⁿ⁺¹.
        let ddt_coef: Vec<Vec<f64>> = r_a.iter().map(|r| par::map(n, |c| (rho_old[c] + e1 * self.rho[c]) * r[c] / dt)).collect();
        let ddt_coef_f = through_faces(m, &ddt_coef, |x| ops::interpolate(m, x));
        let flux_u_old = self.face_flux(&u_old);
        let mut ddt_corr: Vec<f64> = par::map(nf, |f| {
            if f < ni {
                ddt_coef_f[f] * (flux_old[f] - flux_u_old[f])
            } else {
                0.0
            }
        });
        if let Some(p) = &previous {
            let coef: Vec<Vec<f64>> = r_a.iter().map(|r| par::map(n, |c| -e2 * self.rho[c] * r[c] / dt)).collect();
            let coef_f = through_faces(m, &coef, |x| ops::interpolate(m, x));
            let flux_u_prev = self.face_flux(&p.u);
            par::update(&mut ddt_corr[..ni], |f, x| {
                x + coef_f[f] * (p.flux[f] - flux_u_prev[f])
            });
        }
        let mut phig = self.gravity_flux(&r_auf);
        // Frozen-rotor frames: the centrifugal force, balanced like gravity (`frame`).
        self.add_frame_gravity(&r_auf, &mut phig);
        // Surface tension σ κ ∇α at the faces, with the pressure's own face difference, so that
        // it reaches the fluxes and the cell velocities exactly as the pressure does (balanced
        // force; see `super::surface_tension`).
        if let Some(sigma) = &self.surface_tension {
            sigma.add_face_flux(self, &r_auf, &mut phig);
        }
        // Heat: the Boussinesq force inside each fluid, in the same face form (`super::heat`).
        if let Some(h) = &self.heat {
            h.add_buoyancy_flux(m, &self.alpha.cells, &self.ghf, &r_auf, &mut phig);
        }

        // Cavitation: absolute pressure p = p_rgh + p_ref + ρ g·x of the mass transfer.
        let cav_offset: Vec<f64> = match &self.cavitation {
            Some(cv) => (0..n)
                .map(|c| cv.reference_pressure + self.rho[c] * self.gh[c])
                .collect(),
            None => Vec::new(),
        };

        // Where the cells slant: the net force of the last pressure, for what the lines between the centres
        // miss (`askew_force`). α does not change below, so how much a cell counts is made once.
        let alike = self.slanted().then(|| self.alike());
        // The forces the velocities start the step from: a predictor needs the Coriolis force of a frozen rotor's
        // frame too, from the velocities as they stand, or it has the centrifugal force without what goes with it
        // and throws still water outwards.
        let coriolis = frame_terms.as_ref().filter(|_| st.momentum_predictor).and_then(|_| self.frame_coriolis_flux(&r_auf));
        let started = match &coriolis {
            Some(c) => Cow::Owned(par::map(nf, |f| phig[f] + c[f])),
            None => Cow::Borrowed(&phig),
        };
        let mut net = alike.as_ref().map(|_| self.net_force(&started, &r_auf, &seam));

        // Momentum predictor: each velocity component from its own matrix, with the cell force
        // of the balanced face forces (gravity, the pressure of the last solve and the rest of
        // `phig`) reconstructed as the correctors do, so a still, level surface stays still.
        if st.momentum_predictor {
            let fc = match (&net, &alike) {
                (Some(net), Some(alike)) => {
                    let mut force = self.askew_force(net, alike, frozen.as_deref());
                    par::update(&mut force, |f, x| net.straight[f] + x);
                    self.in_the_cells(&force, || net.cells.clone())
                }
                _ => {
                    let p_flux0 = ops::laplacian_flux(m, &r_auf, &self.p_rgh, None);
                    self.reconstruct(&self.force_on_the_faces(&started, &p_flux0, &r_auf, &seam))
                }
            };
            let lambda = if last_outer { 1.0 } else { st.relax_u.clamp(1e-3, 1.0) };
            let ctl_u = st.predictor_controls();
            for i in 0..self.dims {
                let mut a = mats[i].clone();
                let u0 = self.u[i].cells.clone();
                par::update(&mut a.source, |c, x| {
                    x + vol[c] * fc[c][i] + (1.0 - lambda) / lambda * a.diag[c] * u0[c]
                });
                // the shift of the Coriolis force, from the same velocities as the force
                if let (Some(r), Some(_), true) = (&self.rotation, &frame_terms, outer > 0) {
                    r.shift_update(&self.u, &u_old, &self.rho, dt, i, &vol, &mut a.source);
                }
                par::update(&mut a.diag, |_, d| d / lambda);
                let held_cells = frozen.as_ref();
                // overset hole and fringe cells keep their prescribed values in the solve, so
                // they reach the active cells as given (as in the pressure solve)
                if let Some(fr) = held_cells {
                    a.freeze(m, fr, &u0);
                }
                let mut x = u0.clone();
                solve::bicgstab(&a, m, &mut x, &ctl_u);
                par::update(&mut self.u[i].cells, |c, old| {
                    if held_cells.is_some_and(|fr| fr[c]) {
                        old
                    } else {
                        x[c]
                    }
                });
                self.u[i].update_boundary(m, None);
            }
        }

        // 3. PISO correctors.
        let sf_all = m.mesh.face_areas();
        // in a thick fluid the neighbours' share of a face's velocity comes from its flux (see `friction`)
        let shared = thick.then(|| self.neighbours_share(&mats[..each]));
        let mut remembered: Vec<f64> = Vec::new();
        let mut latest_force: Vec<V3> = Vec::new();
        // Where no boundary gives the pressure, the first solved cell holds its level (overset: cell 0
        // may be interpolated).
        let c0 = frozen.as_ref().and_then(|fr| fr.iter().position(|f| !f)).unwrap_or(0);
        let beside = self.beside_given_fluxes();
        for corr in 0..st.correctors {
            let mut hbya: [Vec<f64>; 3] = [vec![0.0; n], vec![0.0; n], vec![0.0; n]];
            for i in 0..self.dims {
                let a = &mats[i];
                let x = &self.u[i].cells;
                // H = source − Σ off-diagonal × neighbour, each cell gathering its faces in face
                // order (the order of the serial face loop, so the sums are the same).
                let mut h = par::map(n, |c| {
                    let mut h = a.source[c];
                    for &f in m.mesh.cell_faces(c) {
                        if f >= ni {
                            continue;
                        }
                        if own[f] == c {
                            h -= a.upper[f] * x[nb[f]];
                        } else {
                            h -= a.lower[f] * x[own[f]];
                        }
                    }
                    h
                });
                // the Coriolis force's shift from the latest velocities, as the neighbours' terms
                let moved = corr > 0 || outer > 0 || st.momentum_predictor;
                if let (Some(r), Some(_), true) = (&self.rotation, &frame_terms, moved) {
                    r.shift_update(&self.u, &u_old, &self.rho, dt, i, &vol, &mut h);
                }
                par::update(&mut h, |c, h| h / a.diag[c]);
                hbya[i] = h;
            }
            let mut phi_hbya = self.face_flux(&hbya);
            par::update(&mut phi_hbya, |f, x| x + (phig[f] + ddt_corr[f]));
            // Between a crushed cell and a much larger one what the step does to the two velocities, all but
            // the forces on the faces, stands against the pressure along the way between the centres, so it
            // counts by their shares of the way there. By the distance to the face it was the crushed cell's
            // alone, no pressure ever answered what the large one gained, and it drifted off: 26 m/s over a ridge
            // in a stream of 1 m/s. (The old velocities stay as they are, as the flux of the last step does.)
            for &f in &m.lopsided {
                let gain = |c: usize| {
                    [0, 1, 2].map(|i| {
                        let k = i.min(each - 1);
                        let before = previous.as_ref().map_or(0.0, |p| -e2 * self.rho[c] * r_a[k][c] / dt * p.u[i][c]);
                        hbya[i][c] - ddt_coef[k][c] * u_old[i][c] - before
                    })
                };
                let (o, n) = (gain(own[f]), m.from_neighbour(f, gain(nb[f])));
                phi_hbya[f] += (1.0 - 2.0 * m.weight[f]) * (dot(o, sf_all[f]) - dot(n, sf_all[f]));
            }
            if let Some(share) = &shared {
                remembered = self.off_the_mean(share);
                par::update(&mut phi_hbya[..ni], |f, x| x + remembered[f]);
            }
            // Frozen-rotor frames: the Coriolis force from the latest velocities, as a face flux
            // with the gravity flux (`frame`).
            let phic = frame_terms
                .as_ref()
                .and_then(|_| self.frame_coriolis_flux(&r_auf));
            // gravity, surface tension and the like, with the Coriolis force
            let mut applied = Cow::Borrowed(&phig);
            if let Some(c) = &phic {
                par::update(&mut phi_hbya, |f, x| x + c[f]);
                applied = Cow::Owned(par::map(nf, |f| phig[f] + c[f]));
                net = net.map(|_| self.net_force(&applied, &r_auf, &seam));
            }
            let div = ops::divergence(m, &phi_hbya);
            let last = corr + 1 == st.correctors;
            let ctl = Controls {
                tolerance: st.pressure_tolerance,
                rel_tol: if last { st.pressure_final_rel_tol } else { st.corrector_rel_tol },
                max_iter: 2000,
            };
            let p_ref = self.p_rgh.cells[c0];
            let mut p_flux = vec![0.0; nf];
            for k in 0..=st.non_orth_correctors {
                // what the lines between the centres miss of the forces, with the latest pressure
                let askew = net.as_ref().zip(alike.as_ref()).map(|(net, alike)| {
                    let mut x = self.askew_force(net, alike, frozen.as_deref());
                    par::update(&mut x, |f, x| x * r_auf[f]);
                    x
                });
                let mut a = ops::laplacian(m, &r_auf, &self.p_rgh, None);
                // Each cell adds its faces' parts in face order, then −div.
                par::update(&mut a.source, |c, mut src| {
                    if let Some(x) = &askew {
                        for &f in m.mesh.cell_faces(c) {
                            if own[f] == c {
                                src -= x[f];
                            } else if f < ni {
                                src += x[f];
                            }
                        }
                    }
                    src - div[c]
                });
                // Evaporation and condensation: the volume source ṁ (1/ρ_v − 1/ρ_l) of the rates
                // of this step's energy solve (`super::lee`).
                if let Some(lee) = self.heat.as_ref().and_then(|h| h.lee.as_ref()) {
                    lee.add_pressure_source(&mut a, &vol, &ph);
                }
                // Cavitation: the volume source of the mass transfer, ∇·u = ṁ (1/ρ_v − 1/ρ_l),
                // with ṁ linearised about the latest pressure (implicit part on the diagonal).
                let cav_lin = self.cavitation.as_ref().map(|cav| {
                    let p_abs: Vec<f64> = (0..n)
                        .map(|c| self.p_rgh.cells[c] + cav_offset[c])
                        .collect();
                    let lin = cav.linearise(&self.alpha.cells, &p_abs, &ph, dt);
                    cav.add_pressure_terms(&mut a, &lin, &cav_offset, &vol, &ph);
                    lin
                });
                if !self.pressure_fixed {
                    a.source[c0] += a.diag[c0] * p_ref;
                    a.diag[c0] *= 2.0;
                }
                let info = solve_pressure(&a, m, &mut self.p_rgh.cells, held.as_ref(), self.pressure_fixed, &ctl);
                p_iters += info.iterations;
                if !info.converged && info.iterations >= ctl.max_iter {
                    p_hit_max = true;
                    self.pressure_max_iter_hits += 1;
                }
                if let Some(lin) = &cav_lin {
                    // the rates whose volume source the new fluxes carry
                    let p_abs: Vec<f64> = (0..n)
                        .map(|c| self.p_rgh.cells[c] + cav_offset[c])
                        .collect();
                    if let Some(cav) = self.cavitation.as_mut() {
                        cav.set_rates(lin, &p_abs);
                    }
                }
                if outer == 0 && corr == 0 && k == 0 {
                    res_p = info.initial_residual;
                }
                if k == st.non_orth_correctors {
                    self.p_rgh.update_boundary(m, None);
                    p_flux = ops::laplacian_flux(m, &r_auf, &self.p_rgh, None);
                    if let Some(x) = &askew {
                        par::update(&mut p_flux, |f, p| p - x[f]);
                    }
                }
                // for the next solve, and for the velocities of rough cells
                if net.is_some() && (k < st.non_orth_correctors || !last || m.poor) {
                    net = Some(self.net_force(&applied, &r_auf, &seam));
                }
            }
            par::update(&mut self.flux, |f, _| phi_hbya[f] - p_flux[f]);
            // Overset patch faces carry nothing relative to the moving faces.
            for &k in &self.overset_patches {
                for f in m.mesh.patches()[k].faces() {
                    self.flux[f] = self.mesh_flux[f];
                }
            }
            // Faces between two held cells carry nothing (holes inside a solid would otherwise
            // drift on the fluxes their own stale values make).
            if let Some(fr) = &frozen {
                for f in 0..ni {
                    if fr[own[f]] && fr[nb[f]] {
                        self.flux[f] = 0.0;
                    }
                }
            }
            // Cell velocities from the same face forces (balanced force).
            let force = self.force_on_the_faces(&applied, &p_flux, &r_auf, &seam);
            let fc = self.in_the_cells(&force, || net.as_ref().map_or_else(Vec::new, |net| net.cells.clone()));
            for i in 0..self.dims {
                let r = &r_a[i.min(each - 1)];
                // Held cells keep their values (interpolated ones are set again below).
                par::update(&mut self.u[i].cells, |c, x| if frozen.as_ref().is_none_or(|fr| !fr[c]) { hbya[i][c] + r[c] * fc[c][i] } else { x });
            }
            // Across a wall the fluxes say how fast the cell beside it goes (see `walls`), and that says with
            // what force the wall holds it.
            latest_force = fc;
            for (c, u) in self.led_by_the_fluxes(&beside, frozen.as_deref()) {
                for i in 0..self.dims {
                    self.u[i].cells[c] = u[i];
                    latest_force[c][i] = (u[i] - hbya[i][c]) / r_a[i.min(each - 1)][c];
                }
            }
            for u in &mut self.u[..self.dims] {
                u.update_boundary(m, None);
            }
        }
        if thick && last_outer {
            let (more, hit) = self.finish_friction(&mats, each, &latest_force, &remembered, c0, frozen.as_deref());
            p_iters += more;
            p_hit_max |= hit;
            self.pressure_max_iter_hits += hit as u64;
        }
        if let Some(c) = &constraint {
            // The held cells take the new velocities and pressures of their donors.
            for i in 0..self.dims {
                c.update(&mut self.u[i].cells);
            }
            match &hand_over {
                Some(h) => h.set(&mut self.p_rgh.cells),
                None => c.update(&mut self.p_rgh.cells),
            }
            self.update_boundaries();
        }
        }
        // 4. Turbulence, with the new fluxes and velocities (kinematic form with the water
        // viscosity; see `enable_turbulence`).
        let rel = if self.turbulence.is_some() {
            self.relative_flux()
        } else {
            Vec::new()
        };
        self.apply_interface_damping();
        // the liquid's viscosity at each cell's temperature, where it follows a law
        let local_nu = self.law_liquid_nu();
        if let Some(t) = self.turbulence.as_mut() {
            t.set_local_nu(local_nu);
            let nu_w = ph.mu_water / ph.rho_water;
            t.update(
                &self.m,
                &rel,
                &self.u,
                nu_w,
                Some((dt, TimeScheme::Euler)),
                (None, None),
            );
        }
        if st.time_scheme == TimeScheme::Bdf2 {
            self.previous = Some(PreviousLevel {
                u: u_old,
                flux: flux_old,
                dt,
            });
        }
        let m = &self.m;
        self.time += dt;
        let div = ops::divergence(m, &self.flux);
        let div: Vec<f64> = match &frozen {
            Some(fr) => div
                .iter()
                .zip(fr)
                .map(|(d, f)| if *f { 0.0 } else { *d })
                .collect(),
            None => div,
        };
        let total: f64 = self.flux.iter().map(|f| f.abs()).sum::<f64>() * 0.5 + 1e-300;
        // once a cell's speed is no number, so is the largest (`f64::max` would leave it out)
        let max_speed = (0..n)
            .map(|c| {
                (0..3)
                    .map(|i| self.u[i].cells[c].powi(2))
                    .sum::<f64>()
                    .sqrt()
            })
            .fold(0.0, |most: f64, v| if most.is_nan() || most >= v { most } else { v });
        self.pressure_iterations_total += p_iters as u64;
        StepReport {
            time: self.time,
            dt,
            courant: co,
            interface_courant: ico,
            alpha: astats,
            pressure_residual: res_p,
            continuity: div.iter().map(|d| d.abs()).sum::<f64>() / total,
            max_speed,
            mass_error: self.mass_error(),
            overset_volume_correction: clipped,
            pressure_iterations: p_iters,
            pressure_hit_max_iter: p_hit_max,
        }
    }
}

/// Unit vector against gravity (up); +z when gravity is off.
pub fn up_axis(g: V3) -> V3 {
    height_axis(g)
}

/// On the faces, a quantity of the cells of which each component of the velocity has its own (`by`; a single entry is
/// that of all of them): each component counts by how much of the face it goes through.
fn through_faces(m: &FvMesh, by: &[Vec<f64>], to_faces: impl Fn(&[f64]) -> Vec<f64>) -> Vec<f64> {
    let mut out = to_faces(&by[0]);
    if by.len() > 1 {
        let sf = m.mesh.face_areas();
        let rest: Vec<Vec<f64>> = by[1..].iter().map(|x| to_faces(x)).collect();
        par::update(&mut out, |f, x| {
            let s = &sf[f][..by.len()];
            let all: f64 = s.iter().map(|s| s * s).sum();
            // (the empty faces of a 2D mesh lie across the components it has)
            if all == 0.0 {
                return x;
            }
            rest.iter().zip(&s[1..]).fold(x * s[0] * s[0], |sum, (r, s)| sum + r[f] * s * s) / all
        });
    }
    out
}

/// The pressure's coefficient on the faces from the cells' `r`; on the boundary it is the cell's.
fn on_the_faces(m: &FvMesh, r: &[f64]) -> Vec<f64> {
    let mut out = crate::simple::pressure_coefficient(m, r);
    for f in m.n_internal()..m.mesh.n_faces() {
        out[f] = r[m.mesh.owner()[f]];
    }
    out
}

/// On the seam of an overset case, the faces between a `held` and a solved cell, the fluids of the two stand one behind
/// the other in the way of a flow, each for its share of the way between the centres: the coefficients `r_auf` take
/// that form there (`by` has the cells', as [`through_faces`] wants them). The mean of the two is the air's alone where
/// one of them is water. Between solved cells that does no harm, since the water's pressure gives way until no more
/// comes in than goes out, but a held cell has the pressure it is given: 0.1 Pa too much in one that holds
/// water blew the air over it away at 0.4 m/s.
///
/// Gives those faces, each with the part of the force on it that the solved cell gets, so that the cell gains the
/// speed that passes the face.
fn join_at_the_seam(m: &FvMesh, held: &[bool], by: &[Vec<f64>], r_auf: &mut [f64]) -> Vec<(usize, f64)> {
    let (own, nb, ni) = (m.mesh.owner(), m.mesh.neighbour(), m.n_internal());
    let seam = |f: usize| f < ni && held[own[f]] != held[nb[f]];
    let joined = through_faces(m, by, |r| par::map(r_auf.len(), |f| if seam(f) { 1.0 / ((1.0 - m.weight[f]) / r[own[f]] + m.weight[f] / r[nb[f]]) } else { 0.0 }));
    let solved = through_faces(m, by, |r| par::map(r_auf.len(), |f| if seam(f) { r[if held[own[f]] { nb[f] } else { own[f] }] } else { 0.0 }));
    let faces = (0..ni).filter(|&f| seam(f)).map(|f| (f, joined[f] / solved[f])).collect();
    r_auf.iter_mut().enumerate().filter(|(f, _)| seam(*f)).for_each(|(f, r)| *r = joined[f]);
    faces
}

/// The forces left on the faces and in the cells (see [`TwoPhase::net_force`]).
struct NetForce {
    straight: Vec<f64>,
    cells: Vec<V3>,
}

/// Σ S Sᵀ/|S| and Σ S F/|S| over the faces of cell `c`, F the fluxes `face` (see [`TwoPhase::reconstruct`]).
#[inline(always)]
fn face_sums(m: &FvMesh, sf: &[V3], face: &[f64], c: usize) -> ([[f64; 3]; 3], V3) {
    let mut t = [[0.0; 3]; 3];
    let mut b = [0.0; 3];
    for &f in m.mesh.cell_faces(c) {
        let s = sf[f];
        let a = norm(s);
        for i in 0..3 {
            for j in 0..3 {
                t[i][j] += s[i] * s[j] / a;
            }
            b[i] += s[i] * face[f] / a;
        }
    }
    (t, b)
}

/// The weight of the fit in a rough cell, of all its faces' together (see [`TwoPhase::in_the_cells`]).
pub(crate) const LEAN_ON_FIT: f64 = 0.1;

/// The slope of a line to its face, over which it counts as askew (rounding, in meshes read from files in 32-bit numbers too).
const ASKEW: f64 = 1e-6;

/// The lighter of two neighbours over the heavier one: up to the first nothing, from the second on everything
/// (see [`TwoPhase::alike`]).
pub(crate) const ALIKE: [f64; 2] = [0.5, 0.9];

/// How much of a column of cells must be air, and how much water, for the level of its surface to count
/// in full (see [`TwoPhase::level_gravity_flux`]). A surface in the cell or the one above leaves far more.
pub(crate) const CLEARLY_CUT: f64 = 0.05;

/// A face that has turned (or changed its size) by a smaller share than this in a step lies as it did. A mesh that is
/// only pushed gives back its faces to rounding, and an angle of 1e-7 between two steps moves α by some 1e-14.
const SAME_FACE: f64 = 1e-7;

fn height_axis(g: V3) -> V3 {
    let n = norm(g);
    if n < 1e-12 {
        [0.0, 0.0, 1.0]
    } else {
        [-g[0] / n, -g[1] / n, -g[2] / n]
    }
}

/// A slab where the flow is damped (see [`TwoPhase::add_damping_zone`]). The zone starts at
/// `start` and runs `length` metres along `direction` (towards the boundary it protects).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct DampingZone {
    pub start: V3,
    pub direction: V3,
    pub length: f64,
    /// Damping rate at the end of the zone in 1/s. About 2π/T for waves of period T is
    /// usually enough; much stronger damping reflects waves from the start of the zone.
    pub strength: f64,
}

impl DampingZone {
    /// Damping rate at a point: strength · s², s the fraction of the zone length travelled.
    pub fn rate(&self, x: V3) -> f64 {
        let d = self.direction;
        let n = norm(d);
        if n < 1e-12 || self.length <= 0.0 {
            return 0.0;
        }
        let s = (0..3).map(|i| (x[i] - self.start[i]) * d[i]).sum::<f64>() / (n * self.length);
        if s <= 0.0 {
            0.0
        } else {
            self.strength * s.min(1.0).powi(2)
        }
    }
}

/// State saved before a time step, to redo it in an outer coupling iteration.
#[derive(Clone, Debug)]
pub struct Snapshot {
    points: Vec<V3>,
    alpha: Vec<f64>,
    p_rgh: Vec<f64>,
    u: [Vec<f64>; 3],
    u_boundary: [Vec<f64>; 3],
    flux: Vec<f64>,
    mesh_flux: Vec<f64>,
    time: f64,
    outflow: f64,
    zone_volume: f64,
    overset_volume_correction: f64,
    previous: Option<PreviousLevel>,
    /// The turbulence model's fields with their old time levels, its eddy viscosity and wall
    /// state: a time step advances them, and redoing it must start from where it started.
    turbulence: Option<crate::turbulence::TurbulenceState>,
    /// The mass-transfer rates of a cavitating run.
    cavitation_rate: Option<Vec<f64>>,
    /// The temperature (and evaporation state) of a run with heat.
    heat: Option<super::heat::HeatState>,
}

/// Local surface level from a set of cell columns (lo, hi, α): the mean level of the cut cells
/// among them, or, if none is cut, the middle of the bracket the pure cells give (water cells
/// lie below it, air cells above). `None` if all cells are one phase.
fn surface_level(col: &[(f64, f64, f64)], cells: impl Iterator<Item = usize>) -> Option<f64> {
    // The cells must show both phases (some mostly water, some mostly air): a submerged cell at
    // α = 0.999 (smearing, round-off) would otherwise put a surface at its own top, deep under
    // water, and empty the cells above it.
    const CUT: f64 = 1e-3;
    let (mut sum, mut cnt, mut floor, mut ceil) = (0.0, 0.0, f64::NEG_INFINITY, f64::INFINITY);
    let (mut water, mut air) = (false, false);
    for k in cells {
        let (lo, hi, a) = col[k];
        water |= a >= 0.5;
        air |= a < 0.5;
        if a > CUT && a < 1.0 - CUT {
            sum += lo + a * (hi - lo);
            cnt += 1.0;
        } else if a >= 0.5 {
            floor = floor.max(hi);
        } else {
            ceil = ceil.min(lo);
        }
    }
    if !(water && air) {
        return None;
    }
    if cnt > 0.0 {
        // The surface lies above every full cell and below every empty one.
        let l = sum / cnt;
        Some(if floor <= ceil {
            l.clamp(floor, ceil)
        } else {
            l
        })
    } else if floor.is_finite() && ceil.is_finite() {
        Some(0.5 * (floor + ceil))
    } else {
        None
    }
}

/// The held cells of an overset case while the pressure is solved: which they are, and what becomes of them when
/// the pressure of the others changes ([`hand_over`]).
struct Held<'a> {
    cells: &'a [bool],
    constraint: &'a dyn CellConstraint,
    hand_over: Option<&'a HandOver>,
}

/// Solve the pressure equation `a` for `p`. With held cells (overset) the meshes are solved as one, since what the
/// hand-over makes of the pressure is linear but for a part that depends on α alone, which `p` has already. Each
/// mesh by itself, with the other's pressure of the step before, a body that gains speed felt a fifth of the water it
/// pushes away too little at first, and it took some fifteen steps before it felt it all. Where no boundary gives
/// the pressure (`level` is false) the meshes are still solved each by itself: a closed box of two meshes does
/// not hold quite the same volume in both, and the held cells take up the difference.
fn solve_pressure(a: &LduMatrix, m: &FvMesh, p: &mut [f64], held: Option<&Held>, level: bool, c: &Controls) -> solve::SolveInfo {
    let Some(k) = held else {
        return solve::pcg(a, m, p, c);
    };
    let mut alone = a.clone();
    alone.freeze(m, k.cells, p);
    if level {
        let before = p.to_vec();
        let follow = |x: &mut [f64]| match k.hand_over {
            Some(h) => h.follow(x),
            None => k.constraint.update(x),
        };
        let info = solve::joined(a, &alone, m, p, k.cells, &follow, c);
        if info.converged {
            return info;
        }
        p.copy_from_slice(&before);
    }
    solve::pcg(&alone, m, p, c)
}

