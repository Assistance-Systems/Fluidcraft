// SPDX-License-Identifier: AGPL-3.0-or-later
//! Eulerian multiphase, the two-fluid model ("Eulerian Multiphase" in STAR-CCM+, "Eulerian" in
//! Fluent): a continuous phase c (the physics' fluid) and a dispersed phase d (bubbles, drops or
//! particles of one diameter), each with its own volume fraction α_k and velocity u_k, sharing
//! one pressure. The case contract and the formulas are in [`fluidcraft_case::eulerian`];
//! [`case`] builds this solver from a case.
//!
//! The equations (constant densities; Ishii & Hibiki 2011, *Thermo-Fluid Dynamics of Two-Phase
//! Flow*, ch. 9; Drew & Passman 1999, *Theory of Multicomponent Fluids*):
//!
//! ```text
//! ∂α_k/∂t + ∇·(α_k u_k) = 0,  α_c + α_d = 1
//! α_k ρ_k (∂u_k/∂t + u_k·∇u_k) = −α_k ∇p + ∇·(α_k μ_eff,k ∇u_k) + α_k ρ_k g + M_k,  M_c = −M_d
//! ```
//!
//! How they are solved, each time step:
//!
//! 1. **Volume fractions**, explicitly and conservatively with the face fluxes of the last step,
//!    sub-cycled to a Courant number below one. The dispersed phase's flux through a face is
//!    split into the mixture's (divergence-free) volume flux Φ = α_c φ_c + α_d φ_d and the drift
//!    of the phases against each other, α_d φ_d = α_d Φ + α_d α_c φ_r with φ_r = φ_d − φ_c: the
//!    first is taken upwind, the second with the monotone flux α_donor (1 − α_receiver) φ_r of the
//!    nonlinear drift flux α(1 − α) (LeVeque 2002, *Finite Volume Methods for Hyperbolic
//!    Problems*, Cambridge, §12.12 and §15.2), and the drift stops at the packing limit. Both
//!    keep 0 ≤ α_d ≤ 1 under the Courant condition; α_c = 1 − α_d, and each phase's volume
//!    changes only by what its boundary fluxes carry, to round-off. In a uniform region the flux
//!    is exactly α_d u_d, so a uniform swarm moves at the slip of the momentum equations.
//! 2. **Momentum** of each phase per unit mass (each equation divided by α_k ρ_k, with α_k not
//!    below [`ALPHA_MIN`]: a phase that is absent still has a velocity, the one drag gives it),
//!    convection in non-conservative form with the phase fluxes that moved the volume fractions
//!    (upwind), the viscous term ∇·(α_k ν_eff ∇u_k), implicit time.
//! 3. **Drag** couples the phases implicitly by the partial elimination algorithm (Spalding
//!    1980, *Numerical computation of multi-phase fluid flow and heat transfer*, in Recent
//!    Advances in Numerical Methods in Fluids 1, Pineridge; Vasquez & Ivanov 2000, *A phase
//!    coupled method for solving multiphase problems on unstructured meshes*, ASME FEDSM2000-11159):
//!    in each cell the 2×2 system of the two velocities with drag and the virtual-mass
//!    acceleration is solved for each velocity in terms of the net force on the mixture,
//!    u_k = h_k − D_k N with N = ∇p − α_d (ρ_d − ρ_c) g, so that drag as large as that of tiny
//!    particles stays stable at any time step. h_k has the slip that the phases' unlike weights
//!    give them.
//! 4. **Pressure**: the sum of the phases' continuity equations, Σ_k ∇·(α_k u_k) = 0, with
//!    those velocities gives a Poisson equation for p (the volume-fraction-weighted pressure
//!    equation), solved a few times per step (PISO-like correctors), with Rhie–Chow face fluxes.
//!    N is found on the faces, from the pressure difference across each and the weight between its
//!    two sides, and the cells' N is made of their faces'. So where the pressure carries the weight
//!    nothing moves, also where the volume fraction jumps: sand that has settled, oil on water, gas
//!    under a ceiling.
//! 5. **The end of the step**, where a phase is so thick that the correctors leave out part of its
//!    friction: see [`friction`].
//!
//! The pressure solved for is p − ρ_c g·(x − x_top): the continuous phase's hydrostatic
//! pressure from the top of the domain is taken out, so the continuous phase feels no gravity
//! and the dispersed phase the buoyancy (1 − ρ_c/ρ_d) g per unit mass.
//!
//! Interphase forces (all from [`fluidcraft_case::eulerian::Pair`]): drag (implicit),
//! virtual mass (its time derivatives implicit in the 2×2 system, the convective ones explicit),
//! lift and wall lubrication (explicit forces), turbulent dispersion as the drift it causes
//! where drag balances it: Burns et al.'s (2004) force −K (ν_t/σ)(∇α_d/α_d − ∇α_c/α_c) over the
//! drag gives the dispersed flux −(ν_t/σ) ∇α_d/α_c, a diffusion of the volume fraction (and
//! Lopez de Bertodano's −C ρ_c k ∇α_d over K/α_d another), added to the volume-fraction
//! transport. Turbulence: the continuous phase's RANS model of the physics on its velocity with
//! the mixture flux (exact in the dilute limit; the equations are not weighted by α_c), plus
//! Sato's bubble-induced eddy viscosity; the dispersed phase takes the continuous phase's eddy
//! viscosity or none.
//!
//! Written from the papers and books cited, not from any CFD code.

pub mod case;
pub(crate) mod friction;
pub mod popbal;
pub mod thermo;

use crate::field::{Bc, ScalarField};
use crate::matrix::LduMatrix;
use crate::ops::{diffusion_ds, TimeScheme};
use crate::solve::{self, Controls};
use crate::turbulence::{Model, Turbulence};
use crate::{grad, FvMesh, PatchKind, V3};
use fluidcraft_case::eulerian::{Pair, TurbulentDispersion, WallLubrication};
use fluidcraft_case::eulerian_pop::{Breakup, Coalescence};
use fluidcraft_mesh::geom::{cross, dot, norm, scale, sub};
use friction::Made;

/// The smallest volume fraction a phase's momentum equation is divided by: where a phase is
/// absent its velocity is still defined (the drag and its neighbours set it).
pub const ALPHA_MIN: f64 = 1e-6;
/// Turbulent dispersion's 1/α_c is taken at α_c no lower than this (dense pockets of the
/// dispersed phase).
const TD_ALPHA_C_FLOOR: f64 = 0.2;
/// Courant number of the volume-fraction sub-steps.
const SUBSTEP_COURANT: f64 = 0.45;
/// At most this many volume-fraction sub-steps per time step.
const MAX_SUBSTEPS: usize = 1000;
/// How far the pressure is solved: what the mixture's flux has left of a source goes into the volume fractions.
const PRESSURE: Controls = Controls { tolerance: 1e-12, rel_tol: 0.0, max_iter: 2000 };
/// The most size classes of a population balance the solver on the device carries (`gpu::NC_MAX`, cargo feature `gpu`); a case with more is
/// named by [`TwoFluid::gpu_blockers`]. The case file takes 2 to 40.
pub const GPU_POP_CLASSES_MAX: usize = 64;
/// The most size classes the break-up and coalescence kernels on the device take (`gpu::POP_SRC_MAX`): the case file's own most. The kernels
/// of a cell keep the classes, the coalescence rates of their pairs and the break-up rates in private memory; a case with a population balance
/// that has a kernel and more classes than this is named by [`TwoFluid::gpu_blockers`], one without a kernel carries up to
/// [`GPU_POP_CLASSES_MAX`].
pub const GPU_POP_SOURCES_CLASSES_MAX: usize = 40;

/// What a mesh patch does with the two phases.
#[derive(Clone, Debug, PartialEq)]
pub enum PatchBc {
    /// A no-slip wall for the continuous phase; the dispersed phase slides along it unless
    /// [`Settings::dispersed_no_slip`]. Nothing goes through.
    Wall,
    /// A slip wall or symmetry plane: no flow through it, no shear, for both phases.
    Slip,
    /// An inlet: the velocity of each phase and the dispersed phase's volume fraction coming in.
    Inlet { uc: V3, ud: V3, alpha: f64 },
    /// A pressure outlet holding the pressure (less the continuous phase's hydrostatic
    /// pressure, as the solver's pressure) at `pressure` Pa; what flows back in carries dispersed
    /// volume fraction `alpha`.
    Outlet { pressure: f64, alpha: f64 },
    /// Degassing: the dispersed phase leaves with its own velocity, the continuous phase sees a
    /// slip wall (the liquid's surface at the top of a bubble column). Without a pressure
    /// boundary the continuous phase crosses it as the column swells or settles (the level of
    /// the liquid's surface would move), spread over the surface by its own volume fraction.
    Degassing,
    /// Front and back of a 2-D mesh.
    Empty,
}

/// What the solver needs besides the mesh and the boundaries.
#[derive(Clone, Debug)]
pub struct Settings {
    /// The phases and their interaction ([`Pair`]).
    pub pair: Pair,
    /// Gravity, m/s².
    pub gravity: V3,
    /// Sato's coefficient of bubble-induced turbulence, C_μb in ν_BIT = C_μb α_d d |u_r| (0: none).
    pub bit: f64,
    /// The dispersed phase takes the continuous phase's eddy viscosity.
    pub dispersed_turbulent: bool,
    /// The dispersed phase sticks to no-slip walls (else it slides along them).
    pub dispersed_no_slip: bool,
    /// Pressure corrections per time step.
    pub correctors: usize,
    /// Courant number of the automatic time step ([`TwoFluid::max_dt`]).
    pub courant: f64,
    /// A population balance of the dispersed phase ([`popbal`]); None: one diameter.
    pub population: Option<popbal::PopSettings>,
    /// Bubble sizes coming in through inlets that give their own, by patch name, m.
    pub inlet_diameters: Vec<(String, f64)>,
    /// Heat between the phases ([`thermo`]); None: no temperatures.
    pub heat: Option<thermo::HeatSettings>,
    /// The dispersed gas as an ideal gas ([`thermo`]); None: constant density.
    pub gas: Option<thermo::GasSettings>,
}

impl Settings {
    pub fn new(pair: Pair, gravity: V3) -> Settings {
        Settings {
            pair,
            gravity,
            bit: 0.0,
            dispersed_turbulent: true,
            dispersed_no_slip: false,
            correctors: 3,
            courant: 0.5,
            population: None,
            inlet_diameters: vec![],
            heat: None,
            gas: None,
        }
    }
}

/// Volumes of each phase that entered and left the domain since the start, m³ (times the
/// phase's density: its mass).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Ledger {
    /// Volumes of each phase in the domain at the start.
    pub dispersed0: f64,
    pub continuous0: f64,
    pub dispersed_in: f64,
    pub dispersed_out: f64,
    pub continuous_in: f64,
    pub continuous_out: f64,
    /// Of the continuous phase's: what crossed degassing boundaries as the column swelled or
    /// settled (in and out).
    pub level_in: f64,
    pub level_out: f64,
    /// Dispersed volume added (positive) or removed by keeping the volume fraction between 0 and
    /// 1 where round-off took it past (normally zero).
    pub clipped: f64,
}

/// What one time step did.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct StepStats {
    /// Largest Courant number of either phase's velocity.
    pub courant: f64,
    /// Volume-fraction sub-steps.
    pub substeps: usize,
    /// The pressure equation's residual before and after the last correction, and its
    /// iterations.
    pub pressure_initial: f64,
    pub pressure_final: f64,
    pub pressure_iterations: usize,
    /// Smallest and largest dispersed volume fraction.
    pub alpha_min: f64,
    pub alpha_max: f64,
    /// Largest |∇·Φ| Δt / V of the mixture's volume flux after the last correction.
    pub continuity: f64,
}

/// The two-fluid solver on one mesh.
pub struct TwoFluid {
    pub m: FvMesh,
    pub settings: Settings,
    /// What each patch does (one per patch, in patch order).
    pub bcs: Vec<PatchBc>,
    /// Dispersed-phase volume fraction α_d of each cell (α_c = 1 − α_d).
    pub alpha: Vec<f64>,
    /// Velocity of the continuous phase.
    pub uc: [ScalarField; 3],
    /// Velocity of the dispersed phase.
    pub ud: [ScalarField; 3],
    /// The pressure less the continuous phase's hydrostatic pressure, p − ρ_c g·(x − x_top), Pa.
    pub p: ScalarField,
    /// Volume fluxes of each phase's velocity through the faces, u_k·S, m³/s.
    pub phi_c: Vec<f64>,
    pub phi_d: Vec<f64>,
    /// The mixture's volume flux α_c φ_c + α_d φ_d of the last pressure correction (divergence
    /// free), m³/s.
    pub flux: Vec<f64>,
    /// The phase volume fluxes α_k u_k·S that moved the volume fractions in the last time step,
    /// m³/s.
    pub gc: Vec<f64>,
    pub gd: Vec<f64>,
    /// Continuous-phase volume flux of each degassing face as the column swells or settles,
    /// m³/s (by boundary face, `f − n_internal`; zero elsewhere). Public (and hidden) so that the
    /// solver on the device can fill it when it hands its state back.
    #[doc(hidden)]
    pub level: Vec<f64>,
    pub time: f64,
    /// The continuous phase's turbulence model, if the flow is turbulent.
    pub turbulence: Option<Turbulence>,
    /// Bubble-induced eddy viscosity of each cell, m²/s.
    pub nu_bit: Vec<f64>,
    /// Drag force per unit volume on the dispersed phase, K (u_c − u_d), N/m³, of the last
    /// correction.
    pub drag: Vec<V3>,
    /// Distance to the nearest no-slip wall and the unit vector away from it, for wall
    /// lubrication. Public (and hidden) so that the solver on the device can upload them once
    /// (they are set-up work of the mesh) and the tests of it can form the force.
    #[doc(hidden)]
    pub wall_y: Vec<f64>,
    #[doc(hidden)]
    pub wall_n: Vec<V3>,
    /// A boundary holds the pressure (else one cell does).
    fixed_pressure: bool,
    /// Height of the top of the domain along −g, m.
    top: f64,
    /// A speed the flow will reach (the terminal slip, the inlets'), for the first time step.
    /// Public (and hidden) for the time-step control of the solver on the device.
    #[doc(hidden)]
    pub speed_hint: f64,
    /// The smallest distance between neighbouring cell centres, m. Public (and hidden) as
    /// `speed_hint` is.
    #[doc(hidden)]
    pub h_min: f64,
    pub ledger: Ledger,
    pub last: StepStats,
    /// The face fluxes come from a pressure solve (else the first step makes them so before it
    /// moves the volume fractions).
    pub(crate) projected: bool,
    /// For how many correctors [`thick_from`](crate::thick::thick_from) was asked last, and what it gave.
    thick_from: (usize, f64),
    /// The population balance's classes, when on.
    pub pop: Option<popbal::PopBal>,
    /// Heat between the phases, when on.
    pub heat: Option<thermo::HeatState>,
    /// Expanding gas, when on.
    pub gas: Option<thermo::GasState>,
}

/// Unit vector against gravity (+z without gravity).
pub fn up_of(g: V3) -> V3 {
    let n = norm(g);
    if n > 0.0 {
        scale(g, -1.0 / n)
    } else {
        [0.0, 0.0, 1.0]
    }
}

impl TwoFluid {
    /// The solver on mesh `m` with `bcs` (patch name and condition, every non-empty patch),
    /// `alpha` the dispersed fraction of each cell at the start, `uc` the continuous phase's
    /// velocity of each cell at the start (the dispersed phase starts with it), and the
    /// continuous phase's `turbulence` model, built on the same mesh.
    pub fn new(m: FvMesh, bcs: &[(String, PatchBc)], settings: Settings, alpha: Vec<f64>, uc: &dyn Fn(V3) -> V3, mut turbulence: Option<Turbulence>) -> Result<TwoFluid, String> {
        // its equations are solved once in a time step: an under-relaxation left in would let through a part
        // of the step's change only, and the turbulence would live more slowly than the flow
        if let Some(t) = turbulence.as_mut() {
            t.model.set_relaxation(1.0);
        }
        let n = m.n_cells();
        let nf = m.mesh.n_faces();
        let ni = m.n_internal();
        if alpha.len() != n {
            return Err("one starting volume fraction per cell".into());
        }
        let mut pbcs = Vec::with_capacity(m.mesh.patches().len());
        for p in m.mesh.patches() {
            if p.kind == PatchKind::Empty {
                pbcs.push(PatchBc::Empty);
                continue;
            }
            let bc = bcs.iter().find(|(name, _)| *name == p.name).map(|(_, b)| b.clone()).ok_or_else(|| format!("no boundary condition for patch {}", p.name))?;
            if bc == PatchBc::Empty {
                return Err(format!("patch {} is not of kind empty", p.name));
            }
            pbcs.push(bc);
        }
        let field = |name: &str| ScalarField::uniform(&m, name, 0.0, Bc::ZeroGradient);
        let mut fc = [field("Ux"), field("Uy"), field("Uz")];
        let mut fd = [field("Udx"), field("Udy"), field("Udz")];
        let mut p = ScalarField::uniform(&m, "p", 0.0, Bc::Fixed);
        let cc = m.mesh.cell_centres().to_vec();
        for (c, x) in cc.iter().enumerate() {
            let v = uc(*x);
            for i in 0..3 {
                fc[i].cells[c] = v[i];
                fd[i].cells[c] = v[i];
            }
        }
        let mut fixed_pressure = false;
        for (k, (patch, bc)) in m.mesh.patches().iter().zip(&pbcs).enumerate() {
            let set = |u: &mut [ScalarField; 3], v: V3, fixed: bool| {
                for (i, c) in u.iter_mut().enumerate() {
                    c.bcs[k] = if fixed { Bc::Fixed } else { Bc::ZeroGradient };
                    if fixed {
                        for f in patch.faces() {
                            c.boundary[f - ni] = v[i];
                        }
                    }
                }
            };
            match bc {
                PatchBc::Empty => {}
                PatchBc::Wall => {
                    set(&mut fc, [0.0; 3], true);
                    set(&mut fd, [0.0; 3], settings.dispersed_no_slip);
                }
                PatchBc::Slip | PatchBc::Degassing => {
                    set(&mut fc, [0.0; 3], false);
                    set(&mut fd, [0.0; 3], false);
                    // on a plane normal to x, y or z the velocity along the normal is zero, not of zero gradient: what comes up to
                    // the plane is slowed by its own friction, 2 ν ∂u_n/∂n on the plane
                    let sf = m.mesh.face_areas();
                    let axis = (0..3).find(|&a| patch.faces().all(|f| (sf[f][a].abs() / norm(sf[f]) - 1.0).abs() < 1e-6));
                    if let (PatchBc::Slip, Some(a)) = (bc, axis) {
                        for u in [&mut fc[a], &mut fd[a]] {
                            u.bcs[k] = Bc::Fixed;
                            for f in patch.faces() {
                                u.boundary[f - ni] = 0.0;
                            }
                        }
                    }
                }
                PatchBc::Inlet { uc, ud, alpha } => {
                    if !(0.0..=1.0).contains(alpha) {
                        return Err(format!("patch {}: the volume fraction coming in must be between 0 and 1", patch.name));
                    }
                    set(&mut fc, *uc, true);
                    set(&mut fd, *ud, true);
                }
                PatchBc::Outlet { pressure, .. } => {
                    set(&mut fc, [0.0; 3], false);
                    set(&mut fd, [0.0; 3], false);
                    for f in patch.faces() {
                        p.boundary[f - ni] = *pressure;
                    }
                    fixed_pressure = true;
                }
            }
        }
        for u in fc.iter_mut().chain(fd.iter_mut()) {
            u.update_boundary(&m, None);
        }
        // the walls the continuous phase sticks to, for wall lubrication
        let walls: Vec<usize> = (0..pbcs.len()).filter(|&k| pbcs[k] == PatchBc::Wall).collect();
        let (wall_y, wall_n) = if walls.is_empty() {
            (vec![f64::INFINITY; n], vec![[0.0; 3]; n])
        } else {
            let y = crate::turbulence::wall_distance(&m, &walls);
            let mut yf = ScalarField::uniform(&m, "wall distance", 0.0, Bc::ZeroGradient);
            for &k in &walls {
                yf.bcs[k] = Bc::Fixed;
            }
            yf.cells.clone_from(&y);
            yf.update_boundary(&m, None);
            let g = grad::least_squares(&m, &yf);
            let nrm = g.iter().map(|v| if norm(*v) > 0.0 { scale(*v, 1.0 / norm(*v)) } else { [0.0; 3] }).collect();
            (y, nrm)
        };
        let up = up_of(settings.gravity);
        let top = m.mesh.points().iter().map(|x| dot(*x, up)).fold(f64::NEG_INFINITY, f64::max);
        let sf = m.mesh.face_areas();
        let h_min = (0..ni).map(|f| dot(m.delta[f], sf[f]).abs() / norm(sf[f]).max(1e-300)).fold(f64::INFINITY, f64::min);
        let inlet_speed = pbcs
            .iter()
            .map(|b| match b {
                PatchBc::Inlet { uc, ud, .. } => norm(*uc).max(norm(*ud)),
                _ => 0.0,
            })
            .fold(0.0, f64::max);
        let start_speed = (0..n).map(|c| norm([fc[0].cells[c], fc[1].cells[c], fc[2].cells[c]])).fold(0.0, f64::max);
        let speed_hint = settings.pair.terminal().max(inlet_speed).max(start_speed).max(1e-3);
        let vol = m.mesh.cell_volumes();
        let dispersed0: f64 = alpha.iter().zip(vol).map(|(a, v)| a * v).sum();
        let continuous0: f64 = alpha.iter().zip(vol).map(|(a, v)| (1.0 - a) * v).sum();
        let mut s = TwoFluid {
            settings,
            bcs: pbcs,
            alpha,
            uc: fc,
            ud: fd,
            p,
            phi_c: vec![0.0; nf],
            phi_d: vec![0.0; nf],
            flux: vec![0.0; nf],
            gc: vec![0.0; nf],
            gd: vec![0.0; nf],
            level: vec![0.0; nf - ni],
            time: 0.0,
            turbulence,
            nu_bit: vec![0.0; n],
            drag: vec![[0.0; 3]; n],
            wall_y,
            wall_n,
            fixed_pressure,
            top,
            speed_hint,
            h_min,
            ledger: Ledger { dispersed0, continuous0, ..Default::default() },
            last: StepStats::default(),
            projected: false,
            thick_from: (0, f64::INFINITY),
            pop: None,
            heat: None,
            gas: None,
            m,
        };
        if let Some(ps) = s.settings.population.clone() {
            let mut pop = popbal::PopBal::new(ps, &s.alpha, s.m.mesh.patches().len());
            for (k, p) in s.m.mesh.patches().iter().enumerate() {
                if let Some((_, d)) = s.settings.inlet_diameters.iter().find(|(n, _)| *n == p.name) {
                    pop.inlet[k] = popbal::PopBal::share_of(&pop.x, *d);
                }
            }
            s.pop = Some(pop);
        }
        if let Some(h) = s.settings.heat.clone() {
            s.heat = Some(thermo::HeatState::new(h, n));
        }
        if let Some(g) = s.settings.gas {
            s.gas = Some(thermo::GasState::new(g, n));
        }
        s.start_fluxes();
        s.last.alpha_min = s.alpha.iter().copied().fold(f64::INFINITY, f64::min);
        s.last.alpha_max = s.alpha.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        Ok(s)
    }

    /// The face fluxes of the starting velocities (interpolated; the boundaries' own).
    fn start_fluxes(&mut self) {
        let (m, ni) = (&self.m, self.m.n_internal());
        let (own, nb, sf) = (m.mesh.owner(), m.mesh.neighbour(), m.mesh.face_areas());
        for f in 0..m.mesh.n_faces() {
            let face = |u: &[ScalarField; 3]| -> V3 {
                if f < ni {
                    let w = m.weight[f];
                    [0, 1, 2].map(|i| w * u[i].cells[own[f]] + (1.0 - w) * u[i].cells[nb[f]])
                } else {
                    [0, 1, 2].map(|i| u[i].boundary[f - ni])
                }
            };
            let (vc, vd) = (dot(face(&self.uc), sf[f]), dot(face(&self.ud), sf[f]));
            let (pc, pd) = if f < ni {
                (vc, vd)
            } else {
                match &self.bcs[m.face_patch[f - ni]] {
                    PatchBc::Inlet { .. } | PatchBc::Outlet { .. } => (vc, vd),
                    _ => (0.0, 0.0),
                }
            };
            self.phi_c[f] = pc;
            self.phi_d[f] = pd;
            let a = self.face_alpha(f);
            self.flux[f] = (1.0 - a) * pc + a * pd;
        }
    }

    /// The dispersed volume fraction on face `f` the pressure equation weights the phases with:
    /// linear between the cells, an inlet's own, upwind at outlets, the cell's at walls.
    fn face_alpha(&self, f: usize) -> f64 {
        let m = &self.m;
        let ni = m.n_internal();
        let own = m.mesh.owner();
        if f < ni {
            let w = m.weight[f];
            return w * self.alpha[own[f]] + (1.0 - w) * self.alpha[m.mesh.neighbour()[f]];
        }
        match &self.bcs[m.face_patch[f - ni]] {
            PatchBc::Inlet { alpha, .. } => *alpha,
            PatchBc::Outlet { alpha, .. } if self.flux[f] < 0.0 => *alpha,
            _ => self.alpha[own[f]],
        }
    }

    /// The dispersed phase's packing limit (1: none) and the width of the ramp below it over
    /// which its drift stops.
    fn packing(&self) -> (f64, f64) {
        let pk = self.settings.pair.packing.clamp(0.0, 1.0);
        (pk, fluidcraft_case::eulerian::PACKING_RAMP.min(0.5 * pk).max(1e-6))
    }

    /// The drift flux's limiter at the receiving cell's fraction `a`: 1, falling to 0 over the
    /// last ramp below the packing limit.
    fn stop(&self, a: f64) -> f64 {
        let (pk, ramp) = self.packing();
        if pk >= 1.0 {
            1.0
        } else {
            ((pk - a) / ramp).clamp(0.0, 1.0)
        }
    }

    /// The monotone drift flux α_D (1 − α_R) s(α_R) φ_r of a face whose relative flux is
    /// `phi_r` (out of the owner when positive) between the owner's fraction `ap` and the other
    /// side's `an`.
    fn drift(&self, ap: f64, an: f64, phi_r: f64) -> f64 {
        if phi_r >= 0.0 {
            ap * (1.0 - an) * self.stop(an) * phi_r
        } else {
            an * (1.0 - ap) * self.stop(ap) * phi_r
        }
    }

    /// Face diffusivity of the volume fraction from turbulent dispersion, m²/s (the drift flux
    /// is −D ∇α_d·S), from the cells' eddy viscosity `nut` and turbulent kinetic energy `k`.
    /// Public (and hidden) so that the tests of the device solver can compare it.
    #[doc(hidden)]
    pub fn dispersion_diffusivity(&self) -> Option<Vec<f64>> {
        let t = self.turbulence.as_ref()?;
        let pr = &self.settings.pair;
        let m = &self.m;
        let ni = m.n_internal();
        let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
        let cell: Vec<f64> = match pr.dispersion {
            TurbulentDispersion::None => return None,
            // the drift of Burns et al.'s force against the drag: (ν_t/σ)/α_c
            TurbulentDispersion::Burns { prandtl } => (0..m.n_cells()).map(|c| t.nut()[c] / prandtl / (1.0 - self.alpha[c]).max(TD_ALPHA_C_FLOOR)).collect(),
            // Lopez de Bertodano's: C ρ_c k / (K/α_d)
            TurbulentDispersion::LopezDeBertodano { coefficient } => {
                let k = t.k()?;
                (0..m.n_cells())
                    .map(|c| {
                        let ur = norm(sub(self.ud_at(c), self.uc_at(c)));
                        coefficient * pr.rho_c * k[c] / self.pair_at(c).drag_per_fraction(self.alpha[c], ur).max(1e-300)
                    })
                    .collect()
            }
        };
        Some((0..ni).map(|f| m.weight[f] * cell[own[f]] + (1.0 - m.weight[f]) * cell[nb[f]]).collect())
    }

    /// The cell that holds the pressure's level where no boundary does.
    fn held_cell(&self) -> usize {
        if self.gas.is_some() {
            self.top_cell()
        } else {
            0
        }
    }

    /// The cell highest against gravity (where the surface's pressure is held with expanding gas).
    fn top_cell(&self) -> usize {
        let up = up_of(self.settings.gravity);
        let cc = self.m.mesh.cell_centres();
        (0..cc.len()).max_by(|&a, &b| dot(cc[a], up).total_cmp(&dot(cc[b], up))).unwrap_or(0)
    }

    pub fn uc_at(&self, c: usize) -> V3 {
        [self.uc[0].cells[c], self.uc[1].cells[c], self.uc[2].cells[c]]
    }

    pub fn ud_at(&self, c: usize) -> V3 {
        [self.ud[0].cells[c], self.ud[1].cells[c], self.ud[2].cells[c]]
    }

    /// The pressure in each cell with the continuous phase's hydrostatic pressure put back,
    /// p + ρ_c g·(x − x_top), Pa.
    pub fn static_pressure(&self) -> Vec<f64> {
        let g = self.settings.gravity;
        let up = up_of(g);
        let rho = self.settings.pair.rho_c;
        let gn = norm(g);
        self.m.mesh.cell_centres().iter().zip(&self.p.cells).map(|(x, p)| p + rho * gn * (self.top - dot(*x, up))).collect()
    }

    /// Volume of each phase in the domain, m³ (dispersed, continuous).
    pub fn volumes(&self) -> (f64, f64) {
        let vol = self.m.mesh.cell_volumes();
        let d: f64 = self.alpha.iter().zip(vol).map(|(a, v)| a * v).sum();
        let c: f64 = self.alpha.iter().zip(vol).map(|(a, v)| (1.0 - a) * v).sum();
        (d, c)
    }

    /// The volume-averaged dispersed fraction (a bubble column's gas hold-up).
    pub fn holdup(&self) -> f64 {
        let (d, c) = self.volumes();
        d / (d + c).max(1e-300)
    }

    /// How far each phase's volume is from what the start and the boundary fluxes say, m³
    /// (dispersed, continuous): round-off.
    pub fn imbalance(&self) -> (f64, f64) {
        let (d, c) = self.volumes();
        let l = &self.ledger;
        let d_expect = l.dispersed0 + l.dispersed_in - l.dispersed_out + l.clipped;
        let c_expect = l.continuous0 + l.continuous_in - l.continuous_out + l.level_in - l.level_out - l.clipped;
        (d - d_expect, c - c_expect)
    }

    /// Largest Courant number of either phase's velocity at time step `dt`: ½ Σ_f |φ_k| Δt / V.
    pub fn courant(&self, dt: f64) -> f64 {
        let m = &self.m;
        let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
        let ni = m.n_internal();
        let n = m.n_cells();
        let (mut sc, mut sd) = (vec![0.0; n], vec![0.0; n]);
        for f in 0..m.mesh.n_faces() {
            if f >= ni && self.bcs[m.face_patch[f - ni]] == PatchBc::Empty {
                continue;
            }
            sc[own[f]] += self.phi_c[f].abs();
            sd[own[f]] += self.phi_d[f].abs();
            if f < ni {
                sc[nb[f]] += self.phi_c[f].abs();
                sd[nb[f]] += self.phi_d[f].abs();
            }
        }
        let vol = m.mesh.cell_volumes();
        (0..n).map(|c| 0.5 * sc[c].max(sd[c]) * dt / vol[c]).fold(0.0, f64::max)
    }

    /// The largest time step at the Courant number of the settings, from the flow, or before
    /// it moves from the speed it will reach (terminal slip, inlets). No step is longer than all the time before it, and the first
    /// one no longer than [`TwoFluid::first_step`].
    pub fn max_dt(&self) -> f64 {
        let c = self.courant(1.0);
        let hint = self.speed_hint / self.h_min.max(1e-300);
        let before = if self.time > 0.0 { self.time } else { self.first_step() };
        (self.settings.courant / c.max(hint).max(1e-300)).min(before)
    }

    /// The longest first step, s: in it what differs in weight from the fluid beside it falls or rises freely by no more than a fiftieth
    /// of the smallest cell. How fast the flow that this sets going will be, nothing tells yet: a cloud of bubbles in
    /// glycerol rises many times faster than the bubbles through the liquid. Public (and hidden) for the solver on the device.
    #[doc(hidden)]
    pub fn first_step(&self) -> f64 {
        let m = &self.m;
        let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
        let rho = |c: usize| (1.0 - self.alpha[c]) * self.settings.pair.rho_c + self.alpha[c] * self.pair_at(c).rho_d;
        let unlike = (0..m.n_internal()).map(|f| 2.0 * (rho(own[f]) - rho(nb[f])).abs() / (rho(own[f]) + rho(nb[f]))).fold(0.0, f64::max);
        (0.04 * self.h_min / (unlike * norm(self.settings.gravity))).sqrt()
    }

    /// What the solver on the device (`gpu::GpuTwoFluid`, cargo feature `gpu`) does not have, one entry in words
    /// per feature this case uses: empty when the case can run there. The device runs laminar flow or the k-ω SST
    /// model of the continuous phase (with the bubble-induced viscosity, the turbulent dispersion of Burns and of
    /// Lopez de Bertodano, and the continuous phase's eddy viscosity in the dispersed phase), with wall, slip,
    /// empty, inlet, pressure-outlet and degassing patches (and the ledger of what crosses them), one bubble or
    /// particle diameter at constant densities or the size classes of a population balance carried with the
    /// dispersed phase (up to [`GPU_POP_CLASSES_MAX`] of them, with the inlets' own class shares) and the Sauter
    /// mean diameter of each cell in the interphase forces, with the break-up and coalescence of its classes (Luo and
    /// Svendsen's or the constant break-up, Prince and Blanch's or the constant coalescence: up to
    /// [`GPU_POP_SOURCES_CLASSES_MAX`] classes), the heat between the phases ([`thermo`]: the temperatures of both
    /// phases with the five thermal conditions of the patches, the Ranz and Marshall or a constant Nusselt number),
    /// the dispersed gas that expands ([`thermo`]: its ideal-gas density from the pressure and its temperature, its mass carried with the
    /// dispersed flux, the dilatation and the compressibility in the pressure equation, the diameter that follows the density, with and
    /// without the population balance and the heat; with it the pressure's level is held in the cell highest against gravity),
    /// the five drag laws with the packing limit, the virtual
    /// mass, the lift force (none, constant or Tomiyama's) and Antal's wall lubrication, and it controls the time
    /// step ([`TwoFluid::max_dt`]). Everything else is named here, one entry for each: what the case has, and in brackets
    /// the setting that asks for it and what to put there. What stays on the CPU by design says so in the entry ("stays on the
    /// CPU: ..."): every turbulence model but the plain k-ω SST (the k-ε family, which bubble columns often use, Wilcox's k-ω, the
    /// detached- and large-eddy models), the curvature correction, the quadratic constitutive relation and the rough walls of the
    /// turbulence, and periodic faces or interfaces. The limits of what the device carries are named with the limit: of a
    /// population balance more classes than the device carries, and more than the kernels of its sources take where it has any; of the
    /// heat the thermal conditions that do not fit the case's patches or hold a number the device cannot take. The precision of
    /// the device's arithmetic (64-bit, 32-bit, or the mixed-precision pressure solve) is not a feature of the case but a
    /// choice made when the device solver is built, so it is never named here (heat between the phases, which the device
    /// does not run in 32-bit numbers, is refused by name by `GpuTwoFluid::new` when that precision is asked for).
    pub fn gpu_blockers(&self) -> Vec<String> {
        let mut v = self.population_blockers();
        v.extend(self.heat_blockers());
        if self.m.mesh.coupled().is_some() {
            v.push(
                "periodic faces or interfaces (stays on the CPU: the two-fluid solver on the GPU has no periodic pairs; remove the region's periodic pairs and interfaces)"
                    .to_string(),
            );
        }
        if let Some(t) = &self.turbulence {
            if t.model.model() != Model::KOmegaSst {
                v.push(format!(
                    "the turbulence model {} (stays on the CPU: the two-fluid solver on the GPU runs laminar flow and k-ω SST only; set the physics' turbulence to one of them)",
                    t.model.model().label()
                ));
            }
            if t.curvature.is_some() {
                v.push(
                    "the curvature correction of the turbulence model (stays on the CPU: k-ω SST runs on the GPU without it; remove the physics' curvature_correction)".to_string(),
                );
            }
            if t.qcr.is_some() {
                v.push(
                    "the quadratic constitutive relation (QCR) of the turbulence model (stays on the CPU: k-ω SST runs on the GPU without it; remove the physics' qcr)".to_string(),
                );
            }
            if t.wall.has_roughness() {
                v.push(
                    "rough walls (stays on the CPU: the wall treatment of the two-fluid solver on the GPU takes smooth walls only; remove the roughness of the boundaries)"
                        .to_string(),
                );
            }
        }
        v
    }

    /// What of the heat transfer between the phases the device does not have ([`TwoFluid::gpu_blockers`]): a table of thermal conditions that does
    /// not hold one for each patch of the case, and a condition of a kind the device does not know or with a number it cannot take (not finite; a
    /// negative heat transfer coefficient). The device has the five kinds there are ([`thermo::ThermalPatch`]); the `match` has no catch-all arm, so a
    /// kind added to the enum has to be decided here, and in the device's table of the patches, before the code compiles.
    fn heat_blockers(&self) -> Vec<String> {
        use thermo::ThermalPatch as Tp;
        let Some(hs) = self.heat.as_ref().map(|h| &h.s).or(self.settings.heat.as_ref()) else { return Vec::new() };
        let mut out: Vec<String> = Vec::new();
        if hs.patches.len() != self.bcs.len() {
            out.push(format!("thermal conditions for {} patches, the case has {} (HeatSettings::patches: one for each patch)", hs.patches.len(), self.bcs.len()));
        }
        let finite = |xs: &[f64]| xs.iter().all(|x| x.is_finite());
        for (k, th) in hs.patches.iter().enumerate() {
            let ok = match th {
                Tp::Adiabatic => true,
                Tp::Temperature(t) => finite(&[*t]),
                Tp::Flux(q) => finite(&[*q]),
                Tp::Convection { htc, ambient } => finite(&[*htc, *ambient]) && *htc >= 0.0,
                Tp::Inlet { tc, td } => finite(&[*tc, *td]),
            };
            if !ok {
                out.push(format!(
                    "a thermal condition of patch {k} that the device does not take ({th:?}; HeatSettings::patches: finite numbers, and a heat transfer coefficient of zero or more)"
                ));
            }
        }
        if !finite(&[hs.cp_c, hs.k_c, hs.cp_d, hs.prandtl_t]) || hs.cp_c <= 0.0 || hs.k_c <= 0.0 || hs.cp_d <= 0.0 || hs.prandtl_t <= 0.0 {
            out.push("heat properties that are not positive finite numbers (HeatSettings::cp_c, k_c, cp_d, prandtl_t)".to_string());
        }
        out
    }

    /// What of the population balance the device does not have ([`TwoFluid::gpu_blockers`]): more classes than it carries, and more than
    /// the break-up and coalescence kernels take where the population has one (the kernels of a cell keep the classes and their rates in
    /// private memory; the case file takes 2 to 40 classes, which is what they take).
    fn population_blockers(&self) -> Vec<String> {
        let mut out: Vec<String> = Vec::new();
        for ps in self.pop.iter().map(|p| &p.s).chain(self.settings.population.iter()) {
            let mut named = Vec::new();
            if ps.diameters.len() > GPU_POP_CLASSES_MAX {
                named.push(format!(
                    "a population balance of more than {GPU_POP_CLASSES_MAX} size classes (PopSettings::diameters: the device carries {GPU_POP_CLASSES_MAX} at most)"
                ));
            }
            let kernels = !matches!(ps.breakup, Breakup::None) || !matches!(ps.coalescence, Coalescence::None);
            if kernels && ps.diameters.len() > GPU_POP_SOURCES_CLASSES_MAX {
                named.push(format!(
                    "break-up or coalescence with more than {GPU_POP_SOURCES_CLASSES_MAX} size classes (PopSettings::diameters: the kernels on the device take {GPU_POP_SOURCES_CLASSES_MAX} at most; \
                     a population without a kernel carries {GPU_POP_CLASSES_MAX})"
                ));
            }
            for what in named {
                if !out.contains(&what) {
                    out.push(what);
                }
            }
        }
        out
    }

    /// One time step of `dt` s.
    pub fn step(&mut self, dt: f64) -> Result<StepStats, String> {
        if !(dt.is_finite() && dt > 0.0) {
            return Err(format!("the time step must be above zero, not {dt}"));
        }
        let mut st = StepStats::default();
        if !self.projected {
            // the starting velocities' fluxes need not balance (an inlet into a still column):
            // one correction makes them before the volume fractions move with them
            let now_c: [Vec<f64>; 3] = [0, 1, 2].map(|i| self.uc[i].cells.clone());
            let now_d: [Vec<f64>; 3] = [0, 1, 2].map(|i| self.ud[i].cells.clone());
            self.correct(dt, &now_c, &now_d, &mut st)?;
            self.projected = true;
            self.init_gas();
        }
        let thick = self.thick(dt);
        // (before the volume fractions move: with the ones the fluxes were made with)
        let mut off = thick.contains(&true).then(|| self.off_the_mean());
        let alpha_old = if self.gas.is_some() || self.heat.is_some() { self.alpha.clone() } else { vec![] };
        st.substeps = self.transport(dt);
        if self.gas.is_some() {
            self.gas_update(&alpha_old, dt);
            if let Some(pop) = self.pop.as_mut() {
                pop.renormalise(&self.alpha);
            }
        }
        if self.pop.is_some() {
            self.population_step(dt);
        }
        if self.heat.is_some() {
            self.heat_step(dt, &alpha_old);
        }
        let old_c: [Vec<f64>; 3] = [0, 1, 2].map(|i| self.uc[i].cells.clone());
        let old_d: [Vec<f64>; 3] = [0, 1, 2].map(|i| self.ud[i].cells.clone());
        if let Some(t) = self.turbulence.as_mut() {
            t.store_old();
        }
        for left in (0..self.settings.correctors.max(1)).rev() {
            let made = self.corrector(dt, &old_c, &old_d, &mut st, off.as_deref());
            match made {
                Some(made) if left == 0 => self.finish_friction(dt, &made, thick),
                Some(_) => off = Some(self.off_the_mean()),
                None => {}
            }
        }
        self.update_turbulence(dt);
        self.time += dt;
        st.courant = self.courant(dt);
        st.alpha_min = self.alpha.iter().copied().fold(f64::INFINITY, f64::min);
        st.alpha_max = self.alpha.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        let div = crate::ops::divergence(&self.m, &self.flux);
        let vol = self.m.mesh.cell_volumes();
        st.continuity = div.iter().zip(vol).map(|(d, v)| (d * dt / v).abs()).fold(0.0, f64::max);
        if let Some(c) = (0..self.m.n_cells()).find(|&c| !(self.p.cells[c].is_finite() && crate::sane(self.uc_at(c)) && crate::sane(self.ud_at(c)))) {
            return Err(format!("the Eulerian solution diverged in cell {c}"));
        }
        if let Some(c) = self.heat.as_ref().and_then(|h| (0..h.tc.len()).find(|&c| !(h.tc[c].is_finite() && h.td[c].is_finite()))) {
            return Err(format!("the temperature of the Eulerian solution diverged in cell {c}"));
        }
        self.last = st;
        Ok(st)
    }

    /// Move the volume fractions over `dt` with the face fluxes of the last step (explicit,
    /// conservative, sub-cycled); returns the number of sub-steps. Public (and hidden) so that
    /// the tests of the device solver can run this stage alone from a state.
    #[doc(hidden)]
    pub fn transport(&mut self, dt: f64) -> usize {
        let m = &self.m;
        let n = m.n_cells();
        let nf = m.mesh.n_faces();
        let ni = m.n_internal();
        let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
        let sf = m.mesh.face_areas();
        let vol = m.mesh.cell_volumes().to_vec();
        let diff = self.dispersion_diffusivity();
        let coef: Vec<f64> = (0..ni).map(|f| dot(sf[f], sf[f]) / diffusion_ds(m.delta[f], sf[f])).collect();
        // the sub-steps: Σ over a cell's faces of how fast each flux changes with its fractions
        let (pk, ramp) = self.packing();
        let near_packing = pk < 1.0 && self.alpha.iter().any(|&a| a > pk - 2.0 * ramp);
        let lip = if near_packing { 1.0 + 1.0 / ramp } else { 1.0 };
        let mut rate = vec![0.0; n];
        for f in 0..nf {
            let phi_r = self.phi_d[f] - self.phi_c[f];
            let mut r = self.flux[f].abs() + lip * phi_r.abs();
            if f < ni {
                if let Some(d) = &diff {
                    r += 2.0 * d[f] * coef[f];
                }
            } else {
                r = match &self.bcs[m.face_patch[f - ni]] {
                    PatchBc::Outlet { .. } => r,
                    PatchBc::Degassing => self.phi_d[f].max(0.0),
                    _ => 0.0,
                };
            }
            rate[own[f]] += r;
            if f < ni {
                rate[nb[f]] += r;
            }
        }
        let worst = (0..n).map(|c| rate[c] * dt / vol[c]).fold(0.0, f64::max);
        let steps = ((worst / SUBSTEP_COURANT).ceil() as usize).clamp(1, MAX_SUBSTEPS);
        let h = dt / steps as f64;
        let w = h / dt;
        self.gc.iter_mut().for_each(|x| *x = 0.0);
        self.gd.iter_mut().for_each(|x| *x = 0.0);
        let mut g = vec![0.0; nf];
        for _ in 0..steps {
            for f in 0..nf {
                let p = own[f];
                if f < ni {
                    let q = nb[f];
                    let (ap, aq) = (self.alpha[p], self.alpha[q]);
                    let up = if self.flux[f] >= 0.0 { ap } else { aq };
                    let mut gf = up * self.flux[f] + self.drift(ap, aq, self.phi_d[f] - self.phi_c[f]);
                    if let Some(d) = &diff {
                        // the drift of turbulent dispersion: down the gradient, at most what
                        // the donor cell has
                        gf -= d[f] * coef[f] * (aq - ap);
                    }
                    g[f] = gf;
                    continue;
                }
                let b = f - ni;
                let ap = self.alpha[p];
                let (gd, gc) = match &self.bcs[m.face_patch[b]] {
                    PatchBc::Inlet { alpha, .. } => (alpha * self.phi_d[f], (1.0 - alpha) * self.phi_c[f]),
                    PatchBc::Outlet { alpha, .. } => {
                        let up = if self.flux[f] >= 0.0 { ap } else { *alpha };
                        let gd = up * self.flux[f] + self.drift(ap, *alpha, self.phi_d[f] - self.phi_c[f]);
                        (gd, self.flux[f] - gd)
                    }
                    // the dispersed phase leaves with what the cell has now; the continuous
                    // phase makes up the face's volume flux of the pressure equation (the level
                    // flux), so the column's volume stays consistent
                    PatchBc::Degassing => {
                        let gd = ap * self.phi_d[f].max(0.0);
                        (gd, self.flux[f] - gd)
                    }
                    _ => (0.0, 0.0),
                };
                g[f] = gd;
                self.gc[f] += w * gc;
                let l = &mut self.ledger;
                if gd >= 0.0 {
                    l.dispersed_out += gd * h;
                } else {
                    l.dispersed_in -= gd * h;
                }
                if matches!(self.bcs[m.face_patch[b]], PatchBc::Degassing) {
                    if gc >= 0.0 {
                        l.level_out += gc * h;
                    } else {
                        l.level_in -= gc * h;
                    }
                } else if gc >= 0.0 {
                    l.continuous_out += gc * h;
                } else {
                    l.continuous_in -= gc * h;
                }
            }
            for (d, gf) in self.gd.iter_mut().zip(&g).take(nf) {
                *d += w * gf;
            }
            if let Some(pop) = self.pop.as_mut() {
                pop.advect(m, &self.alpha, &self.bcs, &g, h);
            }
            if let Some(gas) = self.gas.as_mut() {
                thermo::gas_advect(m, &self.bcs, gas, self.heat.as_ref(), &g, h);
            }
            let mut change = vec![0.0; n];
            for f in 0..nf {
                change[own[f]] -= g[f];
                if f < ni {
                    change[nb[f]] += g[f];
                }
            }
            for c in 0..n {
                let mut a = self.alpha[c] + h * change[c] / vol[c];
                // round-off past the bounds, booked
                if a < 0.0 {
                    self.ledger.clipped -= a * vol[c];
                    a = 0.0;
                } else if a > 1.0 {
                    self.ledger.clipped -= (a - 1.0) * vol[c];
                    a = 1.0;
                }
                self.alpha[c] = a;
            }
            if let Some(pop) = self.pop.as_mut() {
                pop.renormalise(&self.alpha);
            }
        }
        // the continuous phase's flux through the inside faces: the mixture's less the dispersed
        for f in 0..ni {
            self.gc[f] = self.flux[f] - self.gd[f];
        }
        steps
    }

    /// The face diffusivity α_k,f ν_eff,k,f of each phase's momentum (index by face). Public
    /// (and hidden) so that the tests of the device solver can compare it.
    #[doc(hidden)]
    pub fn viscous(&self, nu_c: &[f64], nu_d: &[f64]) -> (Vec<f64>, Vec<f64>) {
        let m = &self.m;
        let ni = m.n_internal();
        let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
        let nf = m.mesh.n_faces();
        let (mut gc, mut gd) = (vec![0.0; nf], vec![0.0; nf]);
        let pr = &self.settings.pair;
        for f in 0..nf {
            let a = self.face_alpha(f);
            if f < ni {
                let w = m.weight[f];
                let (p, q) = (own[f], nb[f]);
                gc[f] = (1.0 - a) * (w * nu_c[p] + (1.0 - w) * nu_c[q]);
                gd[f] = a * (w * nu_d[p] + (1.0 - w) * nu_d[q]);
            } else {
                let p = own[f];
                let wall = self.bcs[m.face_patch[f - ni]] == PatchBc::Wall;
                gc[f] = (1.0 - a)
                    * match (&self.turbulence, wall) {
                        (Some(t), true) => t.wall_nu(f - ni, pr.mu_c / pr.rho_c),
                        _ => nu_c[p],
                    };
                gd[f] = a * nu_d[p];
            }
        }
        (gc, gd)
    }

    /// One pressure correction: the momentum operators of both phases with the current
    /// velocities, the partial elimination of drag, the pressure equation, and the corrected
    /// fluxes and velocities. Public (and hidden) so that the tests of the device solver can
    /// run this stage alone from a state.
    #[doc(hidden)]
    pub fn correct(&mut self, dt: f64, old_c: &[Vec<f64>; 3], old_d: &[Vec<f64>; 3], st: &mut StepStats) -> Result<(), String> {
        self.corrector(dt, old_c, old_d, st, None);
        Ok(())
    }

    /// [`TwoFluid::correct`]. With `off`, in a step in which a phase is thick, it keeps the neighbours' share of what the fluxes
    /// were off the mean of the cells ([`TwoFluid::off_the_mean`]), and returns what the end of the step needs of it.
    fn corrector(&mut self, dt: f64, old_c: &[Vec<f64>; 3], old_d: &[Vec<f64>; 3], st: &mut StepStats, off: Option<&[[f64; 2]]>) -> Option<Made> {
        let before = off.map(|_| [&self.uc, &self.ud].map(|u| [0, 1, 2].map(|i: usize| u[i].cells.clone())));
        let m = &self.m;
        let n = m.n_cells();
        let nf = m.mesh.n_faces();
        let ni = m.n_internal();
        let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
        let sf = m.mesh.face_areas();
        let vol = m.mesh.cell_volumes();
        let pr0 = self.settings.pair;
        let (rc, rd0) = (pr0.rho_c, pr0.rho_d);
        let g = self.settings.gravity;
        // expanding gas has a density of its own in every cell
        let var_rho = self.gas.as_ref().is_some_and(|g| g.started);
        let ac: Vec<f64> = self.alpha.iter().map(|a| (1.0 - a).max(ALPHA_MIN)).collect();
        let ad: Vec<f64> = self.alpha.iter().map(|a| a.max(ALPHA_MIN)).collect();
        let guc: [Vec<V3>; 3] = [0, 1, 2].map(|i| grad::least_squares(m, &self.uc[i]));
        let gud: [Vec<V3>; 3] = [0, 1, 2].map(|i| grad::least_squares(m, &self.ud[i]));
        // the turbulence and bubble-induced eddy viscosities
        let nut: Vec<f64> = self.turbulence.as_ref().map_or_else(|| vec![0.0; n], |t| t.nut().to_vec());
        let nu_c0 = pr0.mu_c / rc;
        let mut nu_c = vec![0.0; n];
        let mut nu_d = vec![0.0; n];
        // drag and virtual mass of each cell: B_k (1/s) and the virtual-mass factor c_v,k
        let (mut bc, mut bd) = (vec![0.0; n], vec![0.0; n]);
        let (mut cvc, mut cvd) = (vec![0.0; n], vec![0.0; n]);
        // explicit forces per unit mass, m/s²
        let (mut fc, mut fdx) = (vec![[0.0; 3]; n], vec![[0.0; 3]; n]);
        for c in 0..n {
            let pr = self.pair_at(c);
            let rd = pr.rho_d;
            let (u_c, u_d) = (self.uc_at(c), self.ud_at(c));
            let ur = sub(u_d, u_c);
            let urm = norm(ur);
            let a = self.alpha[c];
            let kd = pr.drag_per_fraction(a, urm);
            bd[c] = kd / rd;
            bc[c] = kd * a / ac[c] / rc;
            // (the added mass of the bubbles or particles is liquid that goes with them: no more than there is)
            let vm = if a > 0.0 { pr.virtual_mass.min(ac[c] / a) } else { pr.virtual_mass };
            cvd[c] = vm * rc / rd;
            cvc[c] = vm * a / ac[c];
            self.drag[c] = scale(sub(u_c, u_d), kd * a);
            self.nu_bit[c] = self.settings.bit * a * pr.diameter * urm;
            nu_c[c] = nu_c0 + nut[c] + self.nu_bit[c];
            nu_d[c] = pr.mu_d / rd + if self.settings.dispersed_turbulent { nut[c] } else { 0.0 };
            let (mut f_c, mut f_d) = ([0.0; 3], [0.0; 3]);
            // virtual mass: the convective parts of the other phase's acceleration
            if pr.virtual_mass > 0.0 {
                let conv = |u: V3, gr: &[Vec<V3>; 3]| [0, 1, 2].map(|i| dot(u, gr[i][c]));
                f_d = add3(f_d, scale(conv(u_c, &guc), cvd[c]));
                f_c = add3(f_c, scale(conv(u_d, &gud), cvc[c]));
            }
            // lift: −C_L α_d ρ_c (u_d − u_c) × (∇ × u_c)
            let cl = pr.lift_coefficient(urm);
            if cl != 0.0 {
                let gu = |i: usize, j: usize| guc[i][c][j];
                let w = [gu(2, 1) - gu(1, 2), gu(0, 2) - gu(2, 0), gu(1, 0) - gu(0, 1)];
                let lift = cross(ur, w);
                f_d = add3(f_d, scale(lift, -cl * rc / rd));
                f_c = add3(f_c, scale(lift, cl * a / ac[c]));
            }
            // wall lubrication (Antal, Lahey & Flaherty 1991): away from no-slip walls
            if let WallLubrication::Antal { c1, c2 } = pr.lubrication {
                let y = self.wall_y[c];
                let nw = self.wall_n[c];
                let strength = (c1 + c2 * pr.diameter / y.max(1e-300)).max(0.0);
                if strength > 0.0 && y.is_finite() {
                    let par = sub(ur, scale(nw, dot(ur, nw)));
                    let fw = scale(nw, dot(par, par) / pr.diameter * strength);
                    f_d = add3(f_d, scale(fw, rc / rd));
                    f_c = add3(f_c, scale(fw, -a / ac[c]));
                }
            }
            fc[c] = f_c;
            fdx[c] = f_d;
        }
        let (gam_c, gam_d) = self.viscous(&nu_c, &nu_d);
        let coef: Vec<f64> = (0..nf).map(|f| dot(sf[f], sf[f]) / diffusion_ds(m.delta[f], sf[f])).collect();
        // the momentum operators: e (diagonal without the coupling), off-diagonals, and the
        // boundary sources of each component
        let opc = operator(self, &self.gc, &gam_c, &cvc, &ac, &self.uc, dt);
        let opd = operator(self, &self.gd, &gam_d, &cvd, &ad, &self.ud, dt);
        // H of each phase and component, then the partial elimination: the velocities the phases have where the
        // pressure carries the mixture (the weight gives them a slip there), and how the net force on it changes them
        let mut hbya_c = vec![[0.0; 3]; n];
        let mut hbya_d = vec![[0.0; 3]; n];
        let (mut dc, mut dd) = (vec![0.0; n], vec![0.0; n]);
        // the weight of the mixture beyond the continuous phase's, kg/m³
        let heavier: Vec<f64> = (0..n).map(|c| self.alpha[c] * if var_rho { self.pair_at(c).rho_d - rc } else { rd0 - rc }).collect();
        let hc = [0, 1, 2].map(|i| opc.h(m, &self.uc[i].cells, i));
        let hd = [0, 1, 2].map(|i| opd.h(m, &self.ud[i].cells, i));
        // how much of the other phase's velocity drag and added mass give a cell's equation, m³/s
        let tie = [(&bc, &cvc), (&bd, &cvd)].map(|(b, cv)| (0..n).map(|c| vol[c] * (b[c] + cv[c] / dt)).collect::<Vec<f64>>());
        for c in 0..n {
            let v = vol[c];
            let (b_c, b_d) = (tie[0][c], tie[1][c]);
            let (e_c, e_d) = (opc.e[c], opd.e[c]);
            let (a_c, a_d) = (e_c + b_c, e_d + b_d);
            let det = b_c * e_d + e_c * b_d + e_c * e_d;
            let rd = if var_rho { self.pair_at(c).rho_d } else { rd0 };
            dc[c] = v * (a_d / rc + b_c / rd) / det;
            dd[c] = v * (a_c / rd + b_d / rc) / det;
            // the slip: what the buoyancy (1 − ρ_c/ρ_d) g gives the phases, less D_k times the weight that is part of the
            // net force (written out, so that nothing cancels)
            let (al, spare) = (self.alpha[c], ac[c] - (1.0 - self.alpha[c]));
            let k = v * (1.0 - rc / rd) / det;
            let s_c = -k * (al * rd / rc * e_d + spare * b_c);
            let s_d = k * ((1.0 - al) * e_c - spare * b_c);
            for i in 0..3 {
                let h_c = hc[i][c] + v * ((1.0 + cvc[c]) * old_c[i][c] / dt - cvc[c] * old_d[i][c] / dt + fc[c][i]);
                let h_d = hd[i][c] + v * ((1.0 + cvd[c]) * old_d[i][c] / dt - cvd[c] * old_c[i][c] / dt + fdx[c][i]);
                hbya_c[c][i] = (a_d * h_c + b_c * h_d) / det + s_c * g[i];
                hbya_d[c][i] = (a_c * h_d + b_d * h_c) / det + s_d * g[i];
            }
        }
        // the predicted face fluxes and the pressure equation
        let lerp = |w: f64, a: f64, b: f64| w * a + (1.0 - w) * b;
        let mut star_c = vec![0.0; nf];
        let mut star_d = vec![0.0; nf];
        let mut df_c = vec![0.0; nf];
        let mut df_d = vec![0.0; nf];
        let alpha_f: Vec<f64> = (0..nf).map(|f| self.face_alpha(f)).collect();
        let kept = off.map(|off| self.neighbours_keep([&opc, &opd], &tie, &alpha_f, off));
        // what a cell's phases carry together, by its own fractions
        let mixed = |k: usize, c: f64, d: f64| (1.0 - self.alpha[k]) * c + self.alpha[k] * d;
        let mut a = LduMatrix::zeros(m);
        // the fixed fluxes of boundary faces that do not hold the pressure
        let mut fixed_flux = vec![0.0; nf - ni];
        // the dispersed phase's outflow through degassing faces, and the level flux to make the
        // continuity equation solvable without a pressure boundary
        let mut degas_out = 0.0;
        let mut boundary_in = 0.0;
        let mut level_weight = 0.0;
        for f in ni..nf {
            let b = f - ni;
            let p = own[f];
            match &self.bcs[m.face_patch[b]] {
                PatchBc::Inlet { uc, ud, alpha } => {
                    star_c[f] = dot(*uc, sf[f]);
                    star_d[f] = dot(*ud, sf[f]);
                    fixed_flux[b] = (1.0 - alpha) * star_c[f] + alpha * star_d[f];
                    boundary_in += fixed_flux[b];
                }
                PatchBc::Degassing => {
                    star_c[f] = 0.0;
                    star_d[f] = dot(self.ud_at(p), sf[f]).max(0.0);
                    degas_out += self.alpha[p] * star_d[f];
                    level_weight += (1.0 - self.alpha[p]) * norm(sf[f]);
                }
                _ => {}
            }
        }
        // spread the level flux over the degassing faces by the continuous phase's fraction
        let has_degassing = self.bcs.contains(&PatchBc::Degassing);
        let expansion: f64 = self.gas.as_ref().map_or(0.0, |g| (0..n).map(|c| g.dilatation[c] * vol[c]).sum());
        let level_total = if !self.fixed_pressure && has_degassing { expansion - (boundary_in + degas_out) } else { 0.0 };
        let total_area: f64 = (ni..nf).filter(|&f| self.bcs[m.face_patch[f - ni]] == PatchBc::Degassing).map(|f| norm(sf[f])).sum();
        for f in ni..nf {
            let b = f - ni;
            if self.bcs[m.face_patch[b]] == PatchBc::Degassing {
                let p = own[f];
                let share = if level_weight > 1e-12 * total_area { (1.0 - self.alpha[p]) * norm(sf[f]) / level_weight } else { norm(sf[f]) / total_area.max(1e-300) };
                self.level[b] = level_total * share;
                fixed_flux[b] = self.alpha[p] * star_d[f] + self.level[b];
            }
        }
        // The pressure difference across a face that carries the weight between its two sides. What the pressure's own
        // difference has beside it is the net force on the mixture, and that alone moves it: at rest it is zero on every face,
        // also where the fraction jumps, and so it is in the cells, whose net force is made of their faces'.
        let mut carried = vec![0.0; nf];
        for f in 0..nf {
            let p = own[f];
            if f < ni {
                let q = nb[f];
                let w = m.weight[f];
                carried[f] = lerp(w, heavier[p], heavier[q]) * dot(g, m.delta[f]);
                // The volume that goes through and the slip are interpolated between what the two cells have of each (not the
                // phases' velocities with the face's fraction: beside a bed the phase that is absent has a velocity too, the
                // one drag gives it, and it would count as volume).
                let through = |u: &dyn Fn(usize, usize) -> f64| dot([0, 1, 2].map(|i| lerp(w, u(p, i), u(q, i))), sf[f]);
                let [more, more_slip] = kept.as_ref().map_or([0.0; 2], |k| k[f]);
                let volume = through(&|k, i| mixed(k, hbya_c[k][i], hbya_d[k][i])) + more;
                let slip = through(&|k, i| hbya_d[k][i] - hbya_c[k][i]) + more_slip;
                let d = lerp(w, mixed(p, dc[p], dd[p]), mixed(q, dc[q], dd[q]));
                let d_slip = lerp(w, dd[p] - dc[p], dd[q] - dc[q]);
                let af = alpha_f[f];
                df_c[f] = d - af * d_slip;
                df_d[f] = d + (1.0 - af) * d_slip;
                star_c[f] = volume - af * slip + df_c[f] * coef[f] * carried[f];
                star_d[f] = volume + (1.0 - af) * slip + df_d[f] * coef[f] * carried[f];
                let gamma = d * coef[f];
                let phi = volume + gamma * carried[f];
                a.diag[p] += gamma;
                a.diag[q] += gamma;
                a.upper[f] -= gamma;
                a.lower[f] -= gamma;
                a.source[p] -= phi;
                a.source[q] += phi;
                continue;
            }
            let b = f - ni;
            carried[f] = heavier[p] * dot(g, m.delta[f]);
            match &self.bcs[m.face_patch[b]] {
                PatchBc::Outlet { pressure, .. } => {
                    df_c[f] = dc[p];
                    df_d[f] = dd[p];
                    let af = alpha_f[f];
                    let [more, more_slip] = kept.as_ref().map_or([0.0; 2], |k| k[f]);
                    star_c[f] = dot(hbya_c[p], sf[f]) + (more - af * more_slip) + df_c[f] * coef[f] * carried[f];
                    star_d[f] = dot(hbya_d[p], sf[f]) + (more + (1.0 - af) * more_slip) + df_d[f] * coef[f] * carried[f];
                    let gamma = ((1.0 - af) * df_c[f] + af * df_d[f]) * coef[f];
                    a.diag[p] += gamma;
                    a.source[p] += gamma * pressure - ((1.0 - af) * star_c[f] + af * star_d[f]);
                }
                PatchBc::Empty => {}
                _ => a.source[p] -= fixed_flux[b],
            }
        }
        if let Some(gas) = &self.gas {
            // the gas's expansion the liquid must make room for: ∇·Φ = S
            #[allow(clippy::needless_range_loop)]
            for c in 0..n {
                a.source[c] += gas.dilatation[c] * vol[c];
            }
            if gas.p_used.len() == n {
                // … and the gas's response to the correction's pressure change, implicitly
                #[allow(clippy::needless_range_loop)]
                for c in 0..n {
                    let k = gas.compress[c] * vol[c] / dt;
                    a.diag[c] += k;
                    a.source[c] += k * gas.p_used[c];
                }
            }
        }
        if !self.fixed_pressure {
            // hold the pressure's level in cell `held` where it is (with expanding gas the
            // pressure's level matters: the highest cell holds the surface's pressure)
            let held = self.held_cell();
            let level = if self.gas.is_some() { 0.0 } else { self.p.cells[held] };
            let d0 = a.diag[held];
            a.diag[held] += d0;
            a.source[held] += d0 * level;
        }
        let info = solve::pcg(&a, m, &mut self.p.cells, &PRESSURE);
        st.pressure_initial = info.initial_residual;
        st.pressure_final = info.final_residual;
        st.pressure_iterations = info.iterations;
        // corrected face fluxes
        for f in 0..nf {
            let p = own[f];
            if f < ni {
                let dp = (self.p.cells[nb[f]] - self.p.cells[p]) * coef[f];
                self.phi_c[f] = star_c[f] - df_c[f] * dp;
                self.phi_d[f] = star_d[f] - df_d[f] * dp;
            } else {
                let b = f - ni;
                match &self.bcs[m.face_patch[b]] {
                    PatchBc::Outlet { pressure, .. } => {
                        let dp = (pressure - self.p.cells[p]) * coef[f];
                        self.phi_c[f] = star_c[f] - df_c[f] * dp;
                        self.phi_d[f] = star_d[f] - df_d[f] * dp;
                    }
                    PatchBc::Inlet { .. } => {
                        self.phi_c[f] = star_c[f];
                        self.phi_d[f] = star_d[f];
                    }
                    PatchBc::Degassing => {
                        self.phi_c[f] = self.level[b] / (1.0 - self.alpha[p]).max(ALPHA_MIN);
                        self.phi_d[f] = star_d[f];
                    }
                    _ => {
                        self.phi_c[f] = 0.0;
                        self.phi_d[f] = 0.0;
                    }
                }
            }
            let af = alpha_f[f];
            self.flux[f] = if f >= ni && !matches!(self.bcs[m.face_patch[f - ni]], PatchBc::Outlet { .. }) {
                fixed_flux.get(f - ni).copied().unwrap_or(0.0)
            } else {
                (1.0 - af) * self.phi_c[f] + af * self.phi_d[f]
            };
        }
        // The pressure on the boundary faces, for the net force on the mixture in the cells beside them: at an inlet the one that
        // gives the cell's phases together the volume that comes in there; at a wall, a slip plane and a degassing surface the one
        // that leaves their volume's velocity towards the face as it was before the step.
        for f in ni..nf {
            let b = f - ni;
            let p = own[f];
            let volume = |u_c: V3, u_d: V3| dot([0, 1, 2].map(|i| mixed(p, u_c[i], u_d[i])), sf[f]);
            let giving = |v: f64| self.p.cells[p] + carried[f] + (volume(hbya_c[p], hbya_d[p]) - v) / (mixed(p, dc[p], dd[p]) * coef[f]);
            self.p.boundary[b] = match &self.bcs[m.face_patch[b]] {
                PatchBc::Outlet { pressure, .. } => *pressure,
                PatchBc::Empty => self.p.cells[p],
                PatchBc::Inlet { .. } => giving(fixed_flux[b]),
                _ => giving(volume([0, 1, 2].map(|i| old_c[i][p]), [0, 1, 2].map(|i| old_d[i][p]))),
            };
        }
        // the net force on the mixture in the cells, from what it is on their faces, and the velocities
        let net = grad::least_squares_with(m, &self.p, |f, dp| dp - carried[f]);
        for c in 0..n {
            for i in 0..3 {
                self.uc[i].cells[c] = hbya_c[c][i] - dc[c] * net[c][i];
                self.ud[i].cells[c] = hbya_d[c][i] - dd[c] * net[c][i];
            }
        }
        for u in self.uc.iter_mut().chain(self.ud.iter_mut()) {
            u.update_boundary(m, None);
        }
        before.zip(kept).map(|(before, kept)| {
            let rho = [vec![rc; n], (0..n).map(|c| if var_rho { self.pair_at(c).rho_d } else { rd0 }).collect()];
            Made { ops: [opc, opd], tie, alpha: [ac, ad], rho, answered: [dc, dd], before, alpha_f, kept }
        })
    }

    /// The continuous phase's turbulence, once per time step, on its velocity with the mixture's
    /// volume flux. Public (and hidden) so that the tests of the device solver can run this
    /// stage alone from a state.
    #[doc(hidden)]
    pub fn update_turbulence(&mut self, dt: f64) {
        let nu = self.settings.pair.mu_c / self.settings.pair.rho_c;
        if let Some(t) = self.turbulence.as_mut() {
            t.update(&self.m, &self.flux, &self.uc, nu, Some((dt, TimeScheme::Euler)), (None, None));
        }
    }
}

fn add3(a: V3, b: V3) -> V3 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

/// A phase's momentum operator per unit mass, every row divided by the phase's fraction: the
/// diagonal without the interphase coupling, the off-diagonal coefficients and the boundary
/// sources of each velocity component.
struct Operator {
    e: Vec<f64>,
    /// Coefficient of the neighbour's value in the owner's row, and of the owner's in the
    /// neighbour's (as on the left-hand side).
    upper: Vec<f64>,
    lower: Vec<f64>,
    src: [Vec<f64>; 3],
    /// How much of `e` each component has from planes that it does not feel (see [`operator_conditions`]), where there are any.
    spare: Option<[Vec<f64>; 3]>,
}

impl Operator {
    /// Σ (−a_N u_N) + boundary sources of component `i`: what the neighbours give a cell.
    fn h(&self, m: &FvMesh, u: &[f64], i: usize) -> Vec<f64> {
        let mut h = neighbours_give(m, self, u);
        h.iter_mut().zip(&self.src[i]).for_each(|(h, s)| *h += s);
        h
    }
}

/// Σ (−a_N u_N): what the values `u` of a cell's neighbours give it by the operator `op`.
fn neighbours_give(m: &FvMesh, op: &Operator, u: &[f64]) -> Vec<f64> {
    let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
    let mut h = vec![0.0; u.len()];
    for f in 0..m.n_internal() {
        h[own[f]] -= op.upper[f] * u[nb[f]];
        h[nb[f]] -= op.lower[f] * u[own[f]];
    }
    h
}

/// The conditions of a phase's momentum operator, one for its three components (they share a diagonal): a given value on every
/// patch where a component of the velocity `u` has one. On a slip plane that is the velocity along the normal; the others have
/// the value of the cell itself there, the latest one, and so feel nothing of the plane.
pub(crate) fn operator_conditions(u: &[ScalarField; 3]) -> Vec<Bc> {
    (0..u[0].bcs.len()).map(|k| if u.iter().any(|c| c.bcs[k] == Bc::Fixed) { Bc::Fixed } else { u[0].bcs[k].clone() }).collect()
}

/// The operator of one phase with phase volume fluxes `g`, face diffusivities `gamma` (α_k,f
/// ν_eff), virtual-mass factors `cv`, fractions `a` (not below [`ALPHA_MIN`]) and velocity `u`
/// (for its boundary values and conditions), at time step `dt`.
fn operator(s: &TwoFluid, g: &[f64], gamma: &[f64], cv: &[f64], a: &[f64], u: &[ScalarField; 3], dt: f64) -> Operator {
    let m = &s.m;
    let n = m.n_cells();
    let ni = m.n_internal();
    let nf = m.mesh.n_faces();
    let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
    let sf = m.mesh.face_areas();
    let vol = m.mesh.cell_volumes();
    let mut e: Vec<f64> = vol.iter().map(|v| v / dt).collect();
    let mut upper = vec![0.0; ni];
    let mut lower = vec![0.0; ni];
    let mut src = [vec![0.0; n], vec![0.0; n], vec![0.0; n]];
    let mut spare: Option<[Vec<f64>; 3]> = None;
    let conditions = operator_conditions(u);
    for f in 0..nf {
        let p = own[f];
        let k = dot(sf[f], sf[f]) / diffusion_ds(m.delta[f], sf[f]);
        if f < ni {
            let q = nb[f];
            let d = gamma[f] * k;
            // upwind convection in non-conservative form: only what flows in counts
            let (cp, cq) = if g[f] >= 0.0 { (0.0, g[f]) } else { (-g[f], 0.0) };
            let tp = ((1.0 + cv[p]) * cp + d) / a[p];
            let tq = ((1.0 + cv[q]) * cq + d) / a[q];
            e[p] += tp;
            e[q] += tq;
            upper[f] -= tp;
            lower[f] -= tq;
            continue;
        }
        let b = f - ni;
        if conditions[m.face_patch[b]] == Bc::Empty {
            continue;
        }
        let inflow = (-g[f]).max(0.0) * (1.0 + cv[p]);
        let fixed = conditions[m.face_patch[b]] == Bc::Fixed;
        let d = if fixed { gamma[f] * k } else { 0.0 };
        let t = (inflow + d) / a[p];
        e[p] += t;
        for (i, s) in src.iter_mut().enumerate() {
            s[p] += t * u[i].boundary[b];
        }
        if fixed && u.iter().any(|c| c.bcs[m.face_patch[b]] != Bc::Fixed) {
            let spare = spare.get_or_insert_with(|| [0, 1, 2].map(|_| vec![0.0; n]));
            for (s, c) in spare.iter_mut().zip(u) {
                if c.bcs[m.face_patch[b]] != Bc::Fixed {
                    s[p] += t;
                }
            }
        }
    }
    Operator { e, upper, lower, src, spare }
}
