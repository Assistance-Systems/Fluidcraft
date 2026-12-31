//! Steady incompressible flow with the SIMPLEC pressure–velocity coupling.
//!
//! Collocated variables (velocity and pressure in the cell centres). Face fluxes are formed
//! from the momentum equation's `H/a` with the Rhie–Chow idea: the pressure equation is built
//! on faces, so pressure and velocity cannot decouple into a checkerboard. SIMPLEC uses
//! `1/(a − Σ a_nb)` instead of `1/a` in the pressure equation, which lets pressure run without
//! under-relaxation.
//!
//! Pressure is kinematic (divided by density) and ν is the kinematic viscosity.
//!
//! One outer iteration:
//! 1. assemble and under-relax the momentum equation with the current face fluxes, solve for u;
//! 2. form `HbyA` and the face fluxes it implies;
//! 3. solve the pressure equation ∇·(rAt ∇p) = ∇·(HbyA) (with non-orthogonal correctors);
//! 4. correct the face fluxes (now exactly divergence free) and the cell velocities.
//!
//! Transient runs ([`Simple::start_transient`], then [`Simple::step`]) add ∂u/∂t (Euler or
//! BDF2) and repeat these outer iterations inside each time step until the step has converged
//! (PIMPLE, or "implicit unsteady" in STAR-CCM+ terms), so large time steps stay stable.

use crate::field::{Bc, ScalarField};
use crate::matrix::LduMatrix;
use crate::ops::{self, Convection};
use crate::solve::{self, Controls};
use crate::turbulence::{Inflow, Model, TurbBc, Turbulence, WallTreatment};
use crate::CellConstraint;
use crate::{grad, FvMesh, PatchKind, V3};
use fluidcraft_mesh::geom::dot;
use std::sync::Arc;

/// One wall face: its centre, the force on it and the pressure's part of that force.
pub type FaceForce = (V3, V3, V3);

/// The sources' forces that act through the faces (per unit volume over the reference density).
struct FaceForces {
    /// As the sources give them, in the cells.
    given: Vec<V3>,
    /// On every face, in the owner's frame.
    face: Vec<V3>,
    /// In the cells, reconstructed from the faces.
    cell: Vec<V3>,
}

// replacing the mesh of a running case (sliding interfaces)
mod remesh;
// outlets: flow splits, backflow, target flows
mod outlet;
pub use outlet::{OutletControls, OutletReport};

/// Boundary condition of a patch for the flow.
#[derive(Clone)]
pub enum FlowBc {
    /// Given velocity as a function of the face centre; zero-gradient pressure.
    Inlet(std::sync::Arc<dyn Fn(V3) -> V3 + Send + Sync>),
    /// No-slip wall moving with the given velocity (zero for a fixed wall).
    Wall(V3),
    /// Given pressure, zero-gradient velocity.
    Outlet(f64),
    /// Mirror plane or slip wall: no flow through it, no friction along it. Patches of kind
    /// `Symmetry` get it without being listed.
    Symmetry,
    /// Front and back of a 2D mesh.
    Empty,
    /// Outer boundary of an overset component mesh: zero gradient for velocity and pressure.
    /// The cells next to it are fringe cells that take their values from another mesh, so the
    /// boundary value itself does not enter the solution.
    Overset,
    /// No-slip wall that moves with the mesh ([`Simple::move_mesh`]): the wall velocity is the
    /// face centre's displacement over the time step (zero while the mesh is at rest).
    MovingWall,
    /// Total-pressure (stagnation) inlet: the face pressure is the total pressure p0 (over ρ,
    /// m²/s²) less the dynamic pressure of the velocity at the face, ½|u|², which has zero
    /// gradient: the flow takes the speed the pressure difference drives. The face value follows
    /// the velocity with under-relaxation ([`TOTAL_PRESSURE_RELAX`]) from one iteration to the
    /// next.
    TotalPressure(f64),
    /// A flow-split outlet: zero gradient for velocity and pressure, its face fluxes scaled so
    /// that it takes this fraction of the flow that comes in through the other boundaries
    /// ([`Simple::split_outflows`]).
    Outflow(f64),
}

/// Under-relaxation of a total-pressure inlet's face pressure.
pub const TOTAL_PRESSURE_RELAX: f64 = 0.3;

/// How long the surplus of the face fluxes lasts in a run in time where the mesh is good, as a share of the time the
/// flow takes through a cell (see [`Simple::old_share`]).
const SURPLUS_LIFE: f64 = 0.05;

/// The mismatch of a cell's pressure gradient and divergence ([`FvMesh::mismatch`]) from which on the surplus lasts for all of
/// that time.
const MISMATCHED: f64 = 0.3;

/// A face where one cell takes less than this share of the way between the two centres gives both its
/// cells a Green-Gauss pressure gradient ([`Simple::pressure_gradient`]).
const GREEN_GAUSS_BELOW: f64 = 0.1;

/// The life of the surplus in every cell (see [`Simple::old_share`]).
pub(crate) fn surplus_life(m: &FvMesh) -> Vec<f64> {
    m.mismatch().iter().map(|x| (x / MISMATCHED).clamp(SURPLUS_LIFE, 1.0)).collect()
}

impl FlowBc {
    pub fn inlet(f: impl Fn(V3) -> V3 + Send + Sync + 'static) -> FlowBc {
        FlowBc::Inlet(std::sync::Arc::new(f))
    }
}

#[derive(Clone, Copy, Debug)]
pub struct Settings {
    pub nu: f64,
    /// Momentum under-relaxation.
    pub alpha_u: f64,
    /// Pressure under-relaxation (SIMPLEC usually needs little or none).
    pub alpha_p: f64,
    pub non_orth_correctors: usize,
    pub convection: Convection,
    /// Whether the pressure's values on walls, inlets and symmetry planes follow every solve of its
    /// equation. The gradient that the next non-orthogonal pass and the new velocities take is
    /// fitted through them, and a value left from before the solve is off by the whole change of the
    /// pressure: over the 1 mm from an inlet to the cells behind it, or the 10 µm from a wall, that
    /// makes a gradient many times the real one. Where those cells are off orthogonal too, the
    /// passes then amplify the error instead of removing it (a pipe at 45° to the axes diverged,
    /// faster with more passes, and so did a time step of the air in the gap between two walls
    /// beside a wing). A converged run has the same values either way.
    ///
    /// On by default since 2026-12-25; off, the solver takes the steps it took before.
    pub fresh_boundary: bool,
    /// Green-Gauss pressure gradient in the cells on either side of a face where one of them takes under a tenth of the
    /// way between the centres (a crushed prism stack under a core cell: [`Simple::pressure_gradient`]). Off by default: it
    /// keeps a run with prism layers of a hundredth of a millimetre at sharp edges from breaking down, but it makes the
    /// force on smooth bodies with layers clearly wrong (a sphere's drag half of the right one).
    pub thin_layer_gradient: bool,
}

impl Default for Settings {
    fn default() -> Self {
        Settings { nu: 1e-3, alpha_u: 0.8, alpha_p: 1.0, non_orth_correctors: 1, convection: Convection::LinearUpwind, fresh_boundary: true, thin_layer_gradient: false }
    }
}

/// The controls of the linear solvers of the momentum and pressure equations: when each solve
/// ends (a residual 10 or 100 times lower, or the most iterations). The numerics' expert values
/// (`pressure_tolerance` and the rest) set them; the defaults are the ones the solver always had.
#[derive(Clone, Copy, Debug)]
pub struct LinearControls {
    pub momentum: Controls,
    pub pressure: Controls,
    /// The solves of the transported scalars (the temperature, the species): a residual 20 times lower or 300 iterations, as the
    /// solver always had them; a test that compares two solvers to round-off sets them tight.
    pub scalar: Controls,
}

impl Default for LinearControls {
    fn default() -> Self {
        use fluidcraft_case::numerics::{MOMENTUM_MAX_ITERATIONS, MOMENTUM_TOLERANCE, PRESSURE_MAX_ITERATIONS, PRESSURE_TOLERANCE};
        LinearControls {
            momentum: Controls { tolerance: 1e-12, rel_tol: MOMENTUM_TOLERANCE, max_iter: MOMENTUM_MAX_ITERATIONS },
            pressure: Controls { tolerance: 1e-12, rel_tol: PRESSURE_TOLERANCE, max_iter: PRESSURE_MAX_ITERATIONS },
            scalar: Controls { tolerance: 1e-14, rel_tol: 0.05, max_iter: 300 },
        }
    }
}

/// Residuals of one outer iteration, normalised as in [`LduMatrix::norm_factor`].
#[derive(Clone, Copy, Debug)]
pub struct Residuals {
    pub u: [f64; 3],
    pub p: f64,
    /// Σ |∇·u| V over the cells after the flux correction, relative to Σ |F| / 2.
    pub continuity: f64,
    /// k and ω (zero for laminar flow).
    pub turbulence: [f64; 2],
    /// Largest residual of the transported scalars (zero without any).
    pub scalars: f64,
}

impl Residuals {
    /// All equation residuals below `tol`.
    /// Whether every residual is a number (false once the flow has diverged to infinities or NaN).
    pub fn finite(&self) -> bool {
        self.u.iter().chain([&self.p, &self.continuity]).chain(&self.turbulence).chain([&self.scalars]).all(|r| r.is_finite())
    }

    pub fn below(&self, dims: usize, tol: f64) -> bool {
        self.u.iter().take(dims).all(|&x| x < tol) && self.p < tol && self.turbulence.iter().all(|&x| x < tol) && self.scalars < tol
    }
}

/// The equations a run leaves unsolved: their fields stay as they are while the others go on
/// (STAR-CCM+: Freeze Flow; Fluent: the equations switched off in the solution controls). The
/// default solves everything. The flow is the momentum and pressure equations; the energy is
/// the temperature and every other transported scalar and species.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Freeze {
    pub flow: bool,
    pub turbulence: bool,
    pub energy: bool,
}

pub struct Simple {
    pub m: FvMesh,
    pub u: [ScalarField; 3],
    pub p: ScalarField,
    /// Volume flux through every face, positive out of the owner.
    pub flux: Vec<f64>,
    pub settings: Settings,
    /// When the linear solves of the momentum and pressure equations end.
    pub linear: LinearControls,
    /// Velocity components to solve (z is skipped on 2D meshes).
    pub dims: usize,
    /// Cells held at values set from outside (overset fringe and hole cells), if any.
    pub constraint: Option<Arc<dyn CellConstraint>>,
    pressure_fixed: bool,
    /// Set by [`Simple::start_transient`]; `None` for steady runs.
    pub transient: Option<Transient>,
    /// The RANS model, once enabled with [`Simple::enable_turbulence`]; `None` for laminar
    /// flow.
    pub turbulence: Option<Turbulence>,
    /// Kind of each patch for the turbulence boundary conditions.
    pub(crate) kinds: Vec<TurbBc>,
    /// Boundary faces (index face − n_internal) of symmetry planes and slip walls: no flow
    /// through them, whatever the normal velocity component's condition.
    pub(crate) no_flux: Vec<bool>,
    /// Transported scalars (temperature, passive scalars, species), solved after the flow in
    /// every outer iteration ([`crate::scalar`]).
    pub scalars: Vec<crate::scalar::Transported>,
    /// Boussinesq buoyancy from the scalars, if switched on.
    pub buoyancy: Option<crate::scalar::Buoyancy>,
    /// Under-relaxation of the scalars in steady runs.
    pub scalar_relax: f64,
    /// Thermal radiation coupled to the temperature, if switched on ([`crate::radiation`]).
    pub radiation: Option<Box<crate::radiation::Coupled>>,
    /// Melting and solidification of the fluid, if switched on ([`crate::phase_change`]).
    pub phase_change: Option<Box<crate::phase_change::Coupled>>,
    /// Mesh motion, once [`Simple::move_mesh`] has been called.
    pub motion: Option<MeshMotionState>,
    /// Patches of kind [`FlowBc::MovingWall`].
    moving_walls: Vec<usize>,
    /// Patches of kind [`FlowBc::TotalPressure`] with their total pressure over ρ.
    total_pressure: Vec<(usize, f64)>,
    /// Limit the convection gradient (Barth–Jespersen) even on a good mesh: set for the first
    /// iterations of a steady run, while the flow settles from its starting field.
    pub limit_convection: bool,
    /// Forces on the flow inside cells (physics zones: porous media, propeller disks, rotating
    /// frames), added to the momentum equations every outer iteration ([`crate::sources`]).
    pub sources: Vec<Box<dyn crate::sources::MomentumSource>>,
    /// The summed flux of the sources' moving frames through the faces, subtracted from the
    /// convective flux like a moving mesh's flux; refreshed at the start of every iteration.
    frame_flux: Option<Vec<f64>>,
    /// The laminar viscosity of a non-Newtonian fluid, cell by cell ([`crate::viscosity`],
    /// set with [`Simple::set_non_newtonian`]); `None` for a Newtonian fluid, whose viscosity
    /// is `settings.nu`.
    pub laminar_viscosity: Option<crate::viscosity::LaminarViscosity>,
    /// Give the turbulence models the reference viscosity `settings.nu` everywhere, as they
    /// had before they took the cells' own ([`crate::local_viscosity`]), whatever varies the
    /// viscosity of the momentum equation. Off by default; for comparisons.
    pub turbulence_reference_viscosity: bool,
    /// The angular velocity of each boundary face's wall (index face − internal faces) for
    /// walls that turn as a rigid body ([`crate::mrf`]), zero elsewhere; None when none turns.
    /// Their viscous traction is taken relative to that motion (see [`Simple::force`]).
    pub wall_spin: Option<Vec<V3>>,
    /// Variable density at low Mach number ([`crate::density`]), once enabled with
    /// [`Simple::enable_variable_density`]; `None` keeps the density constant.
    pub density: Option<crate::density::VariableDensity>,
    /// The mixture model's dispersed phase ([`crate::mixture`]), with variable density; `None`
    /// for one fluid.
    pub mixture: Option<crate::mixture::DriftFlux>,
    /// Properties that follow the temperature and the composition ([`crate::properties`]);
    /// `None`: the constant ones.
    pub properties: Option<Box<crate::properties::Properties>>,
    /// Flow-split outlets, backflow prevention and target flows of the outlets.
    pub outlets: OutletControls,
    /// The equations left unsolved ([`Freeze`]); none by default.
    pub freeze: Freeze,
    /// Boundary values that follow time (a case table: Given as, Table (time); a function of the
    /// time); empty unless the case gives some. Each time step sets them for its end time.
    timed: TimedValues,
    /// The total pressure over the density at each boundary face, where it is not the same all over a
    /// patch of `total_pressure` ([`Simple::set_pressure`]); empty otherwise.
    total_pressure_at: Vec<f64>,
}

/// A velocity at the faces of a patch as a function of time and the face centre.
type TimedVelocity = Arc<dyn Fn(f64, V3) -> V3 + Send + Sync>;
/// A scalar's value at the faces of a patch as a function of time and the face centre.
type TimedScalar = Arc<dyn Fn(f64, V3) -> f64 + Send + Sync>;

/// The boundary values that follow time ([`Simple::follow_time`], [`Simple::follow_time_scalar`],
/// [`Simple::follow_time_flux`], [`Simple::follow_time_pressure`]).
#[derive(Clone, Default)]
struct TimedValues {
    velocities: Vec<(usize, TimedVelocity)>,
    scalars: Vec<(usize, usize, TimedScalar)>,
    fluxes: Vec<(usize, usize, TimedScalar)>,
    pressures: Vec<(usize, TimedScalar)>,
}

impl TimedValues {
    fn is_empty(&self) -> bool {
        self.velocities.is_empty() && self.scalars.is_empty() && self.fluxes.is_empty() && self.pressures.is_empty()
    }
}

/// Book-keeping of a moving mesh (ALE form): the convective flux is the flow flux minus the
/// mesh flux, and the time derivative uses the old cell volumes. The mesh flux comes from the
/// volumes the faces sweep, combined like the time scheme, so the space conservation law (GCL)
/// holds exactly: Σ_faces F_mesh = d V / d t as the scheme computes it. The flow flux stays the
/// absolute one, so continuity (Σ F = 0) and the pressure equation are unchanged.
#[derive(Clone, Debug)]
pub struct MeshMotionState {
    /// Points of the mesh as built: [`MeshUpdate`] transforms and displacements refer to them.
    pub reference: Vec<V3>,
    /// Volume flux of the mesh through every face this step, positive out of the owner.
    pub mesh_flux: Vec<f64>,
    /// Swept volumes of this and of the previous time step.
    swept: Option<Vec<f64>>,
    swept_old: Option<Vec<f64>>,
    /// Cell volumes at the previous two time levels.
    pub(crate) vol_old: Option<Vec<f64>>,
    pub(crate) vol_old_old: Option<Vec<f64>>,
}

/// State of a transient run (PIMPLE: SIMPLEC outer iterations inside each time step).
#[derive(Clone, Debug)]
pub struct Transient {
    pub dt: f64,
    pub scheme: ops::TimeScheme,
    pub time: f64,
    /// Face fluxes at the previous two time levels, for the transient Rhie–Chow correction.
    pub flux_old: Option<Vec<f64>>,
    pub flux_old_old: Option<Vec<f64>>,
}

/// Result of one time step.
#[derive(Clone, Copy, Debug)]
pub struct StepReport {
    pub time: f64,
    pub outer_iterations: usize,
    /// Residuals of the first and the last outer iteration of the step.
    pub first: Residuals,
    pub last: Residuals,
    /// Largest cell Courant number Σ|F| Δt / (2V).
    pub courant: f64,
}

impl Simple {
    /// Set up a case. `bcs` gives the condition for each patch by name; every non-empty patch
    /// needs one (`Empty` patches get it automatically).
    pub fn new(m: FvMesh, bcs: &[(&str, FlowBc)], settings: Settings) -> Result<Simple, String> {
        let mut u = [0, 1, 2].map(|i| ScalarField::uniform(&m, ["Ux", "Uy", "Uz"][i], 0.0, Bc::Fixed));
        let mut p = ScalarField::uniform(&m, "p", 0.0, Bc::ZeroGradient);
        let mut pressure_fixed = false;
        let mut kinds = vec![TurbBc::Empty; m.mesh.patches().len()];
        let mut moving_walls = Vec::new();
        let mut total_pressure = Vec::new();
        let mut outlets = OutletControls::default();
        let ni = m.n_internal();
        let mut no_flux = vec![false; m.mesh.n_faces() - ni];
        for (k, patch) in m.mesh.patches().iter().enumerate() {
            if patch.kind == PatchKind::Empty {
                continue;
            }
            let bc = match bcs.iter().find(|(n, _)| *n == patch.name) {
                Some((_, b)) => b.clone(),
                None if patch.kind == PatchKind::Symmetry => FlowBc::Symmetry,
                None => return Err(format!("no boundary condition for patch {}", patch.name)),
            };
            kinds[k] = match &bc {
                FlowBc::Wall(_) | FlowBc::MovingWall => TurbBc::Wall,
                FlowBc::Inlet(_) | FlowBc::TotalPressure(_) => TurbBc::Inlet(Inflow { k: 0.0, omega: 1.0 }),
                _ => TurbBc::ZeroGradient,
            };
            match bc {
                FlowBc::Inlet(f) => {
                    for fi in patch.faces() {
                        let v = f(m.mesh.face_centres()[fi]);
                        for i in 0..3 {
                            u[i].boundary[fi - ni] = v[i];
                        }
                    }
                }
                FlowBc::Wall(v) => {
                    for fi in patch.faces() {
                        for i in 0..3 {
                            u[i].boundary[fi - ni] = v[i];
                        }
                    }
                }
                FlowBc::Outflow(split) => {
                    // zero gradient for u and p; the fluxes follow the split
                    outlets.outflows.push(outlet::Split { patch: k, split });
                }
                FlowBc::Outlet(pv) => {
                    outlets.pressure_outlets.push(k);
                    for c in u.iter_mut() {
                        c.bcs[k] = Bc::ZeroGradient;
                    }
                    p.bcs[k] = Bc::Fixed;
                    for fi in patch.faces() {
                        p.boundary[fi - ni] = pv;
                    }
                    pressure_fixed = true;
                }
                FlowBc::TotalPressure(p0) => {
                    for c in u.iter_mut() {
                        c.bcs[k] = Bc::ZeroGradient;
                    }
                    p.bcs[k] = Bc::Fixed;
                    for fi in patch.faces() {
                        p.boundary[fi - ni] = p0;
                    }
                    total_pressure.push((k, p0));
                    pressure_fixed = true;
                }
                FlowBc::Overset => {
                    for c in u.iter_mut() {
                        c.bcs[k] = Bc::ZeroGradient;
                    }
                }
                FlowBc::Symmetry => {
                    // Segregated velocity components: exact for planes normal to a coordinate
                    // axis (normal component zero, the others with zero gradient). The plane is
                    // closed to flow through its face fluxes too.
                    for fi in patch.faces() {
                        no_flux[fi - ni] = true;
                    }
                    let sf = m.mesh.face_areas();
                    let axis = (0..3)
                        .find(|&a| {
                            patch
                                .faces()
                                .all(|f| (sf[f][a].abs() / fluidcraft_mesh::geom::norm(sf[f]) - 1.0).abs() < 1e-6)
                        })
                        .ok_or_else(|| {
                            format!(
                                "patch {}: symmetry and slip need a plane normal to x, y or z for now",
                                patch.name
                            )
                        })?;
                    for (i, c) in u.iter_mut().enumerate() {
                        // (zero on the plane, not zero gradient: the fluid that comes up to the plane is
                        // slowed by its own friction, 2 ν ∂u_n/∂n on the plane)
                        c.bcs[k] = if i == axis { Bc::Fixed } else { Bc::ZeroGradient };
                        if i == axis {
                            for fi in patch.faces() {
                                c.boundary[fi - ni] = 0.0;
                            }
                        }
                    }
                }
                FlowBc::MovingWall => moving_walls.push(k),
                FlowBc::Empty => return Err(format!("patch {} is not of kind empty", patch.name)),
            }
        }
        let dims = if m.mesh.patches().iter().any(|p| p.kind == PatchKind::Empty) {
            2
        } else {
            3
        };
        let mut s = Simple {
            flux: vec![0.0; m.mesh.n_faces()],
            m,
            u,
            p,
            settings,
            linear: LinearControls::default(),
            dims,
            constraint: None,
            pressure_fixed,
            transient: None,
            turbulence: None,
            kinds,
            no_flux,
            motion: None,
            moving_walls,
            total_pressure,
            limit_convection: false,
            scalars: Vec::new(),
            buoyancy: None,
            scalar_relax: 1.0,
            sources: Vec::new(),
            frame_flux: None,
            laminar_viscosity: None,
            turbulence_reference_viscosity: false,
            radiation: None,
            phase_change: None,
            wall_spin: None,
            density: None,
            mixture: None,
            properties: None,
            outlets,
            freeze: Freeze::default(),
            timed: TimedValues::default(),
            total_pressure_at: Vec::new(),
        };
        s.update_flux_from_u();
        Ok(s)
    }

    /// Whether the pressure has a fixed value somewhere (a pressure outlet); if not, its level is
    /// pinned in the first cell.
    pub fn pressure_is_fixed(&self) -> bool {
        self.pressure_fixed
    }

    /// What this case uses that the GPU solver ([`crate::gpu::GpuSimple`], cargo feature `gpu`)
    /// does not have yet; empty when the case runs on the device. The solver is the incompressible
    /// SIMPLEC iteration, steady or transient (Euler and BDF2 time stepping with outer iterations,
    /// [`Simple::start_transient`]), with these conditions: [`FlowBc::Inlet`],
    /// [`FlowBc::Wall`] (fixed or moving with a given velocity), [`FlowBc::Outlet`],
    /// [`FlowBc::Symmetry`], [`FlowBc::Empty`] and [`FlowBc::Overset`] (a zero-gradient boundary).
    /// Not on the device: [`FlowBc::MovingWall`], [`FlowBc::TotalPressure`], [`FlowBc::Outflow`]
    /// (flow splits), outlets that prevent backflow or aim at a flow, transported
    /// scalars and buoyancy, momentum sources other than the fixed pressure gradient of a periodic channel
    /// ([`crate::sources::MomentumSource::uniform_force`]), an overset constraint, a viscosity or other
    /// property that follows the temperature (the energy equation is not on the device; a non-Newtonian
    /// viscosity that follows the shear rate is, laminar and with the turbulence models listed next), variable density (the
    /// compressible gas of the pressure-based solver is the exception, below), the mixture model, radiation, phase change,
    /// moving meshes, frozen equations, boundary values that follow time ([`Simple::follow_time`]), spinning
    /// walls, rotational periodic pairs and non-conformal interfaces (translational periodic pairs are on the
    /// device). Turbulence: k-ω SST
    /// ([`Model::KOmegaSst`]) with any [`WallTreatment`], SST-DES, -DDES and -IDDES, Spalart–Allmaras
    /// ([`Model::SpalartAllmaras`]) and the realizable k-ε model ([`Model::RealizableKEpsilon`]), both without a non-Newtonian fluid, and the LES models WALE and Smagorinsky
    /// are on the device; the other models, the transition and SAS variants of SST, the dynamic Smagorinsky
    /// model, SA-DES, the curvature correction, QCR and rough walls are not
    /// ([`Turbulence::gpu_blockers`]).
    ///
    /// A compressible ideal gas (the pressure-based all-Mach solver, `allmach`) is on the device, steady or with Euler and BDF2 steps, with
    /// its temperature (values and zero gradients on the patches), laminar or with k-ω SST with any wall treatment; what it has besides (more than one
    /// species, other viscosity laws, gravity, other turbulence models and rough walls, heat given as a flux or as a convective or backflow
    /// condition) is named by `gas_gpu_blockers`.
    pub fn gpu_blockers(&self) -> Vec<String> {
        let mut v = Vec::new();
        let mut no = |cond: bool, what: &str| {
            if cond {
                v.push(what.to_string());
            }
        };
        no(self.settings.thin_layer_gradient, "the thin-layer pressure gradient (Green-Gauss at crushed prism stacks), which the device does not have yet");
        let names = |ks: &[usize]| -> String { ks.iter().map(|&k| self.m.mesh.patches()[k].name.clone()).collect::<Vec<_>>().join(", ") };
        // a compressible gas (the pressure-based all-Mach solver) is on the device with its temperature, and what it does not have is named below
        let gas = self.density.as_ref().is_some_and(|d| d.compressible.is_some());
        no(!self.moving_walls.is_empty(), &format!("FlowBc::MovingWall (patch {})", names(&self.moving_walls)));
        no(!self.total_pressure.is_empty(), &format!("FlowBc::TotalPressure (patch {})", names(&self.total_pressure.iter().map(|t| t.0).collect::<Vec<_>>())));
        no(!self.outlets.outflows.is_empty(), &format!("FlowBc::Outflow, a flow-split outlet (patch {})", names(&self.outlets.outflows.iter().map(|o| o.patch).collect::<Vec<_>>())));
        no(!self.outlets.prevent.is_empty(), &format!("an outlet that prevents backflow (patch {})", names(&self.outlets.prevent)));
        no(!self.outlets.targets.is_empty(), "an outlet with a target flow");
        no(!self.scalars.is_empty() && !gas, "transported scalars");
        no(self.buoyancy.is_some(), "buoyancy");
        // one reason for all of them: a street has a source for each of its trees
        let sources: Vec<&str> = self.sources.iter().filter(|s| s.uniform_force().is_none()).map(|s| s.name()).collect();
        let many = if sources.len() > 1 { "s" } else { "" };
        no(!sources.is_empty(), &format!("the momentum source{many} {} (the device has the fixed pressure gradient of a periodic channel only)", sources.join(", ")));
        if let Some(c) = self.m.mesh.coupled() {
            no(c.faces().iter().any(|f| !f.derived), "non-conformal mesh interfaces (only periodic pairs are on the device)");
            no(c.rotates(), "a rotational periodic pair (only translational pairs are on the device)");
        }
        no(self.constraint.is_some(), "an overset constraint");
        // a viscosity that follows the shear rate is on the device, laminar and with the turbulence models (which then take the
        // viscosity of each cell and wall face, as the host's do); only the diagnostic switch that holds the turbulence at the
        // reference viscosity is not
        no(
            self.laminar_viscosity.is_some() && self.turbulence.is_some() && self.turbulence_reference_viscosity,
            "a non-Newtonian fluid whose turbulence model is held at the reference viscosity (a diagnostic switch for tests: the device gives the model the fluid's own viscosity)",
        );
        no(self.properties.is_some(), "a viscosity or other property that follows the temperature (it needs the energy equation, which is not on the device)");
        no(self.density.is_some() && !gas, "variable density");
        no(self.mixture.is_some(), "the mixture model");
        no(self.radiation.is_some(), "radiation");
        no(self.phase_change.is_some(), "melting and solidification");
        no(self.motion.is_some(), "a moving mesh");
        no(self.frame_flux.is_some(), "a rotating frame");
        no(self.wall_spin.is_some(), "spinning walls");
        no(self.freeze.flow || self.freeze.turbulence || self.freeze.energy, "frozen equations");
        no(!self.timed.is_empty(), "boundary values that follow time");
        if gas {
            v.extend(self.gas_gpu_blockers());
        }
        // k-ω SST with its three wall treatments is on the device; anything else of the turbulence is named
        if let Some(t) = &self.turbulence {
            v.extend(t.gpu_blockers());
            // Spalart–Allmaras takes a molecular viscosity that varies from cell to cell on the CPU only
            if t.sa().is_some() && self.laminar_viscosity.is_some() {
                v.push("the turbulence model Spalart–Allmaras with a non-Newtonian fluid (k-ω SST takes one on the device)".to_string());
            }
            if t.rke().is_some() && self.laminar_viscosity.is_some() {
                v.push("the turbulence model realizable k-ε with a non-Newtonian fluid (k-ω SST takes one on the device)".to_string());
            }
        }
        v
    }

    /// What a compressible gas has that the device does not (the laminar gas of one species with the temperature's values and zero
    /// gradients is on the device; see `gpu::simple::gaspb`).
    fn gas_gpu_blockers(&self) -> Vec<String> {
        use crate::density::{Law, Temperature, ViscosityLaw};
        use fluidcraft_case::gas::Viscosity;
        let mut v = Vec::new();
        let Some(d) = self.density.as_ref() else { return v };
        let mut no = |cond: bool, what: &str| {
            if cond {
                v.push(what.to_string());
            }
        };
        match &d.law {
            Law::IdealGas { temperature: Temperature::Scalar(_), gases, .. } => no(gases.len() != 1 || gases.iter().any(|g| g.scalar.is_some()), "a gas of more than one species"),
            _ => no(true, "a density law other than one ideal gas whose temperature is solved"),
        }
        no(
            !matches!(d.viscosity, ViscosityLaw::Constant(_) | ViscosityLaw::Gas(Viscosity::Constant { .. } | Viscosity::Sutherland { .. } | Viscosity::PowerLaw { .. })),
            "a gas viscosity other than constant, Sutherland's law or the power law",
        );
        no(self.scalars.len() != 1, "transported scalars besides the gas's temperature");
        no(d.gravity.is_some(), "gravity in a compressible gas");
        no(d.euler || d.conserve_steps, "a density that steps in time by Euler's formula or keeps the mass of the last scalar solve");
        no(d.mass_source.iter().any(|&m| m != 0.0), "a mass source in the gas");
        if let Some(t) = &self.turbulence {
            use crate::turbulence::Model;
            no(t.model.model() != Model::KOmegaSst, "a turbulence model other than k-ω SST with the compressible gas (the device has k-ω SST and the laminar gas)");
            no(self.turbulence_reference_viscosity, "a turbulence model held at the reference viscosity with the compressible gas (a diagnostic switch for tests)");
        }
        no(self.sources.iter().any(|src| src.uniform_force().is_some()), "a uniform force in the compressible gas");
        for sc in &self.scalars {
            no(sc.flux_in.iter().any(|f| f.is_some()), "a given heat flux on the gas's temperature (values and zero gradients are on the device)");
            no(sc.robin.iter().any(|f| f.is_some()), "a convective heat transfer condition on the gas's temperature");
            no(sc.backflow.iter().any(|f| f.is_some()), "a backflow temperature on an outlet");
            no(sc.cell_source.is_some() || sc.zone_source.is_some() || sc.linear_source.is_some() || sc.solved_elsewhere || sc.first_order_time, "a temperature source set from outside, or a temperature that steps in time by Euler's formula");
        }
        v
    }

    /// The dynamic pressure over the density, ½|u|², of the flow into the domain at boundary face `f`.
    fn dynamic_inflow(&self, f: usize) -> f64 {
        let (ni, sf) = (self.m.n_internal(), self.m.mesh.face_areas());
        let u = [0, 1, 2].map(|i| self.u[i].boundary[f - ni]);
        // it counts for flow into the domain only: where it flows back out the face sees the
        // total pressure as its static pressure
        let into = -(u[0] * sf[f][0] + u[1] * sf[f][1] + u[2] * sf[f][2]);
        if into > 0.0 { 0.5 * (u[0] * u[0] + u[1] * u[1] + u[2] * u[2]) } else { 0.0 }
    }

    /// The face pressure of every total-pressure inlet from the velocity at its faces:
    /// p = p0 − ½|u|², under-relaxed.
    fn update_total_pressure(&mut self) {
        let ni = self.m.n_internal();
        for &(k, p0) in &self.total_pressure {
            for f in self.m.mesh.patches()[k].faces() {
                let p0 = self.total_pressure_at.get(f - ni).copied().unwrap_or(p0);
                let q = self.dynamic_inflow(f);
                let old = self.p.boundary[f - ni];
                self.p.boundary[f - ni] = old + TOTAL_PRESSURE_RELAX * (p0 - q - old);
            }
        }
    }

    /// Hold some cells at values set from outside (overset). The constraint refreshes them after
    /// every outer iteration; call this before iterating.
    pub fn set_constraint(&mut self, c: Arc<dyn CellConstraint>) {
        assert_eq!(c.frozen().len(), self.m.n_cells());
        self.constraint = Some(c);
        self.refresh_constrained();
        self.update_flux_from_u();
    }

    /// Add a force on the flow inside some cells (a physics zone); see [`crate::sources`].
    pub fn add_momentum_source(&mut self, source: Box<dyn crate::sources::MomentumSource>) {
        self.sources.push(source);
        self.frame_flux = crate::sources::frame_flux(&self.sources, &self.m);
    }

    /// Let the sources see the flow at the start of an outer iteration, refresh the frame flux,
    /// and return their explicit and implicit parts for each velocity component.
    fn prepare_sources(&mut self) -> Option<[(Vec<f64>, Vec<f64>); 3]> {
        if self.sources.is_empty() {
            return None;
        }
        let mut sources = std::mem::take(&mut self.sources);
        let time = self.transient.as_ref().map(|t| (t.dt, t.time + t.dt));
        let ctx = crate::sources::SourceContext {
            mesh: &self.m,
            u: &self.u,
            flux: &self.flux,
            nu: self.settings.nu,
            time,
        };
        for s in sources.iter_mut() {
            s.prepare(&ctx);
        }
        let terms = crate::sources::evaluate(&sources, &ctx);
        self.frame_flux = crate::sources::frame_flux(&sources, &self.m);
        self.sources = sources;
        terms
    }

    /// The sources' balanced force (cells, boundary faces) from the current velocities, or
    /// None; see [`crate::sources::MomentumSource::balanced_force`].
    fn balanced_force(&self) -> Option<(Vec<V3>, Vec<V3>)> {
        if self.sources.is_empty() {
            return None;
        }
        let ctx = crate::sources::SourceContext { mesh: &self.m, u: &self.u, flux: &self.flux, nu: self.settings.nu, time: None };
        crate::sources::balanced_force(&self.sources, &ctx)
    }

    /// Figures the sources report (thrust, torque, pressure drop), as (source, label, value,
    /// unit).
    pub fn source_report(&self) -> Vec<(String, String, f64, &'static str)> {
        let time = self.transient.as_ref().map(|t| (t.dt, t.time));
        let ctx = crate::sources::SourceContext {
            mesh: &self.m,
            u: &self.u,
            flux: &self.flux,
            nu: self.settings.nu,
            time,
        };
        self.sources
            .iter()
            .flat_map(|s| s.report(&ctx).into_iter().map(|(l, v, u)| (s.name().to_string(), l, v, u)))
            .collect()
    }

    /// Let the constraint refresh its cells in u and p.
    fn refresh_constrained(&mut self) {
        if let Some(c) = &self.constraint {
            for i in 0..self.dims {
                c.update(&mut self.u[i].cells);
            }
            c.update(&mut self.p.cells);
        }
    }

    /// Switch on k-ω SST with a resolved sublayer (low y+). Inlets get `k_in` and `omega_in`,
    /// the field starts from them too.
    pub fn enable_sst(&mut self, k_in: f64, omega_in: f64) {
        let inflow = Inflow { k: k_in, omega: omega_in };
        self.enable_turbulence(Model::KOmegaSst, WallTreatment::LowYPlus, inflow, &[])
            .expect("k-ω SST is built in");
    }

    /// Switch on a RANS model with a wall treatment. Inlets get `inflow` unless `per_inlet`
    /// names their patch with its own; the field starts from `inflow`.
    pub fn enable_turbulence(
        &mut self,
        model: Model,
        treatment: WallTreatment,
        inflow: Inflow,
        per_inlet: &[(&str, Inflow)],
    ) -> Result<(), String> {
        let patches = self.m.mesh.patches();
        let bcs: Vec<TurbBc> = self
            .kinds
            .iter()
            .zip(patches)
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
        self.turbulence = Some(Turbulence::new(&self.m, model, treatment, &bcs, inflow, self.settings.nu)?);
        Ok(())
    }

    /// Set the cell velocities (e.g. an initial guess) and recompute the face fluxes.
    pub fn set_velocity(&mut self, f: impl Fn(V3) -> V3) {
        for (c, x) in self.m.mesh.cell_centres().to_vec().into_iter().enumerate() {
            for (u, v) in self.u.iter_mut().zip(f(x)) {
                u.cells[c] = v;
            }
        }
        self.update_flux_from_u();
    }

    /// Make the current velocity field divergence free and tangent to the walls, keeping its
    /// boundary values: u ← u − ∇φ with ∇²φ = ∇·u, ∂φ/∂n = 0 where the velocity is fixed and
    /// φ = 0 where the pressure is (the potential-flow start of a steady run). A uniform start
    /// around a body puts all of its mismatch into the first pressure correction, which on
    /// thin wall cells gave pressures 60 times the stagnation pressure and velocities 100 times
    /// the free stream. The pressure is left alone.
    ///
    /// The cells of a crushed stack keep the wall's velocity ([`Simple::rest_crushed_cells`]).
    #[allow(clippy::needless_range_loop)]
    pub fn potential_start(&mut self) {
        let crushed = self.rest_crushed_cells();
        let m = &self.m;
        let n = m.mesh.n_cells();
        let flux0 = self.flux.clone();
        let div = ops::divergence(m, &flux0);
        let ones = ops::interpolate(m, &vec![1.0; n]);
        let mut phi = self.p.clone();
        phi.cells.iter_mut().for_each(|v| *v = 0.0);
        phi.boundary.iter_mut().for_each(|v| *v = 0.0);
        let ctl = Controls { tolerance: 1e-12, rel_tol: 1e-6, max_iter: 2000 };
        let mut corr = vec![0.0; m.mesh.n_faces()];
        for k in 0..=self.settings.non_orth_correctors.max(2) {
            phi.update_boundary(m, None);
            let g = grad::least_squares(m, &phi);
            let mut a = ops::laplacian(m, &ones, &phi, Some(&g));
            for (s, d) in a.source.iter_mut().zip(&div) {
                *s -= d;
            }
            if !self.pressure_fixed {
                a.diag[0] *= 2.0;
            }
            let before = phi.cells.clone();
            solve::pcg(&a, m, &mut phi.cells, &ctl);
            if k == self.settings.non_orth_correctors.max(2) {
                corr = ops::laplacian_flux_after(m, &ones, &phi, Some(&g), &before);
            }
        }
        // the boundary values of the last solution, not of the round before: a cell 10 µm high makes a
        // velocity of 2 m/s out of a difference of 1e-5 m²/s, and every cell on the wall of a car in
        // 30 m/s started at up to 13,000 m/s (2026-12-23)
        phi.update_boundary(m, None);
        let g = grad::least_squares(m, &phi);
        for i in 0..self.dims {
            for c in 0..n {
                self.u[i].cells[c] -= g[c][i];
            }
            for &(c, b) in &crushed {
                self.u[i].cells[c] = self.u[i].boundary[b];
            }
            self.u[i].update_boundary(m, None);
        }
        for f in 0..m.mesh.n_faces() {
            self.flux[f] = flux0[f] - corr[f];
        }
    }

    /// Start the cells of every stack crushed against a no-slip wall ([`ops::LOPSIDED`]) at the wall's
    /// velocity, as the bottom of the boundary layer they are in, and recompute the fluxes; the cells,
    /// each with the wall's boundary face. They are so thin that the part of the starting flow that
    /// points through a curved wall there, a hundredth of its speed, took 1000 m²/s² of pressure to stop
    /// in the first iteration, and that threw the cells above to hundreds of m/s.
    pub fn rest_crushed_cells(&mut self) -> Vec<(usize, usize)> {
        let crushed = self.crushed_cells();
        if !crushed.is_empty() {
            for &(c, b) in &crushed {
                self.u.iter_mut().for_each(|u| u.cells[c] = u.boundary[b]);
            }
            self.update_flux_from_u();
        }
        crushed
    }

    /// The cells between a no-slip wall and a lopsided face, each with the boundary face (index face −
    /// internal faces) of the wall under it. From the face the way goes through the thin cell to the
    /// face opposite and on until the wall; one that turns, or comes out in a thicker cell, was not in
    /// a stack.
    fn crushed_cells(&self) -> Vec<(usize, usize)> {
        let m = &self.m;
        let (own, nb, sf, ni) = (m.mesh.owner(), m.mesh.neighbour(), m.mesh.face_areas(), m.n_internal());
        let mut found = std::collections::BTreeMap::new();
        for &top in &m.lopsided {
            let mut cell = if m.weight[top] > 0.5 { own[top] } else { nb[top] };
            let (mut above, mut stack) = (top, vec![]);
            loop {
                stack.push(cell);
                // the cosine between the ways out of the cell through a face and through the one above
                let out = |f: usize| if own[f] == cell { sf[f] } else { sf[f].map(|s| -s) };
                let along = |f: usize| dot(out(f), out(above)) / (dot(sf[f], sf[f]) * dot(sf[above], sf[above])).sqrt();
                let others = m.mesh.cell_faces(cell).iter().copied().filter(|&f| f != above);
                let Some(below) = others.min_by(|&a, &b| along(a).total_cmp(&along(b))).filter(|&f| along(f) < -0.5) else { break };
                if below >= ni {
                    if self.kinds[m.face_patch[below - ni]] == TurbBc::Wall {
                        found.extend(stack.iter().map(|&c| (c, below - ni)));
                    }
                    break;
                }
                // the next cell, and its share of the way between the two centres
                let (next, share) = if own[below] == cell { (nb[below], m.weight[below]) } else { (own[below], 1.0 - m.weight[below]) };
                if share > 2.0 / 3.0 || stack.contains(&next) {
                    break;
                }
                (cell, above) = (next, below);
            }
        }
        found.into_iter().collect()
    }

    fn update_flux_from_u(&mut self) {
        for c in self.u.iter_mut() {
            c.update_boundary(&self.m, None);
        }
        let v: Vec<Vec<f64>> = (0..3).map(|i| self.u[i].cells.clone()).collect();
        self.flux = self.face_flux(&v);
    }

    /// Fluxes S_f · v_f of a cell vector field, using the velocity boundary values on fixed
    /// patches and the owner value (shifted like the velocity's extrapolation) elsewhere.
    /// Face values are interpolated with a gradient correction, so they are exact for linear
    /// fields even where the face centre is off the line between the two cell centres
    /// (skewed faces, e.g. on triangles).
    fn face_flux(&self, v: &[Vec<f64>]) -> Vec<f64> {
        let m = &self.m;
        let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
        let sf = m.mesh.face_areas();
        let fc = m.mesh.face_centres();
        let cc = m.mesh.cell_centres();
        let ni = m.n_internal();
        let comps: Vec<ScalarField> = (0..3)
            .map(|i| {
                let mut s = self.u[i].clone();
                for f in ni..m.mesh.n_faces() {
                    if !matches!(s.bc_of(m, f), Bc::Fixed | Bc::Empty) {
                        s.boundary[f - ni] += v[i][own[f]] - self.u[i].cells[own[f]];
                    }
                }
                s.cells = v[i].clone();
                s
            })
            .collect();
        let grads: Vec<Vec<V3>> = crate::periodic::component_gradients(m, &comps, self.dims);
        let no_flux = &self.no_flux;
        let (u0, dims) = (&self.u[0], self.dims);
        crate::team::map(m.mesh.n_faces(), crate::par::MIN_LEN, |f| {
            let vf: V3 = if f < ni {
                let (p, n) = (own[f], nb[f]);
                let w = m.weight[f];
                if m.mesh.coupled_face(f).is_some() {
                    // a periodic or interface face: the neighbour's value, extrapolated to
                    // the face as it sees it, turned into the owner's frame
                    return dot(crate::periodic::face_vector(m, f, v, &grads, dims), sf[f]);
                }
                let mut vf = [0.0; 3];
                for i in 0..dims {
                    let ep = dot(
                        grads[i][p],
                        [fc[f][0] - cc[p][0], fc[f][1] - cc[p][1], fc[f][2] - cc[p][2]],
                    );
                    let en = dot(
                        grads[i][n],
                        [fc[f][0] - cc[n][0], fc[f][1] - cc[n][1], fc[f][2] - cc[n][2]],
                    );
                    vf[i] = w * (v[i][p] + ep) + (1.0 - w) * (v[i][n] + en);
                }
                vf
            } else {
                if no_flux[f - ni] {
                    return 0.0;
                }
                match u0.bc_of(m, f) {
                    Bc::Empty => return 0.0,
                    _ => [comps[0].boundary[f - ni], comps[1].boundary[f - ni], comps[2].boundary[f - ni]],
                }
            };
            dot(vf, sf[f])
        })
    }

    /// The cells on the two sides of a face where one of them takes under [`GREEN_GAUSS_BELOW`] of the way between the centres: they
    /// take the Green-Gauss pressure gradient ([`Simple::pressure_gradient`]).
    fn green_gauss_cells(&self) -> Vec<usize> {
        let (own, nb) = (self.m.mesh.owner(), self.m.mesh.neighbour());
        let mut cells: Vec<usize> = (0..self.m.n_internal())
            .filter(|&f| self.m.weight[f] < GREEN_GAUSS_BELOW || self.m.weight[f] > 1.0 - GREEN_GAUSS_BELOW)
            .flat_map(|f| [own[f], nb[f]])
            .collect();
        cells.sort_unstable();
        cells.dedup();
        cells
    }

    /// Pressure gradient for the momentum equation: least squares. (The conservative
    /// skew-corrected Green–Gauss gradient diverged on triangles; see the notes in VALIDATION.md.)
    fn pressure_gradient(&self) -> Vec<V3> {
        let mut g = grad::least_squares(&self.m, &self.p);
        // At a face where one cell takes under a tenth of the way between the centres (the top of a crushed
        // stack under a core cell, [`ops::LOPSIDED`] and a little beyond) the least-squares gradient of the
        // pressure weights the thin cell by its distance, as any neighbour, though the face it shares with
        // the core cell is a hundredth of the core cell's section. A flux through the face moves the pressure
        // of the stack, the pressure moves the core cell's velocity through that gradient, and the velocity
        // moves the flux: the loop doubled the flux through the face at every outer iteration (a wing's
        // trailing edge from the third iteration, a car's roof edges; steady runs broke down at step 30 to
        // 60, 2026-12-31). The two cells' gradients come from the sum of the pressure on their faces instead,
        // where the thin cell counts by its face.
        let cells = if self.settings.thin_layer_gradient { self.green_gauss_cells() } else { Vec::new() };
        if !cells.is_empty() {
            let gg = grad::green_gauss(&self.m, &self.p);
            for c in cells {
                g[c] = gg[c];
            }
        }
        g
    }

    /// The sources' forces that act through the faces
    /// ([`crate::sources::MomentumSource::face_force`]), or None.
    fn face_force(&self) -> Option<FaceForces> {
        if self.sources.is_empty() {
            return None;
        }
        let ctx = crate::sources::SourceContext { mesh: &self.m, u: &self.u, flux: &self.flux, nu: self.settings.nu, time: None };
        let given = crate::sources::face_force(&self.sources, &ctx)?;
        let m = &self.m;
        let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
        let face: Vec<V3> = (0..m.mesh.n_faces())
            .map(|f| {
                if f < m.n_internal() {
                    // each cell's force over its own part of the line between the centres (not
                    // the linear interpolation), so the pressure drops along it by what the two
                    // cells hold
                    let (w, b) = (m.weight[f], m.from_neighbour(f, given[nb[f]]));
                    [0, 1, 2].map(|i| (1.0 - w) * given[own[f]][i] + w * b[i])
                } else {
                    given[own[f]]
                }
            })
            .collect();
        // the operator of the cells' pressure gradient (see `iterate`)
        let mut cell = self.density.as_ref().and_then(|d| d.rebuild_face_force(m, &self.p, &face)).unwrap_or_else(|| grad::least_squares_of_faces(m, &self.p, &face));
        // the cells whose pressure gradient is the Green-Gauss one hold the force of their own: what a pressure that
        // balances a uniform force has as gradient there
        let thin = if self.settings.thin_layer_gradient { self.green_gauss_cells() } else { Vec::new() };
        for c in thin {
            cell[c] = given[c];
        }
        Some(FaceForces { given, face, cell })
    }

    /// One SIMPLEC outer iteration.
    pub fn iterate(&mut self) -> Residuals {
        // a frozen flow keeps its velocity, pressure and fluxes: only what rides on it is solved
        if self.freeze.flow {
            let frozen: Option<Vec<bool>> = self.constraint.as_ref().map(|k| k.frozen().to_vec());
            return self.transport([0.0; 3], 0.0, frozen);
        }
        self.update_total_pressure();
        self.adjust_outlet_targets();
        let src = self.prepare_sources();
        // a non-Newtonian viscosity follows the latest velocity
        if let Some(v) = self.laminar_viscosity.as_mut() {
            v.update(&self.m, &self.u, self.wall_spin.as_deref());
        }
        // properties that follow the latest temperature and composition
        if let Some(mut p) = self.properties.take() {
            p.update(self);
            self.properties = Some(p);
        }
        let balanced = self.balanced_force();
        let face_force = self.face_force();
        let st = self.settings;
        let m = &self.m;
        let n = m.n_cells();
        let vol = m.mesh.cell_volumes().to_vec();
        let nu_f = match &self.turbulence {
            Some(t) => {
                // ν + ν_t on the faces: the model's own face values of ν_t where it has them, else
                // the cell values interpolated.
                let mut g = match t.model.face_nut(m, st.nu, t.local_nu.as_ref().map(|l| l.cells.as_slice())) {
                    Some(nut_f) => nut_f.iter().map(|v| st.nu + v).collect(),
                    None => ops::interpolate(m, &t.nut().iter().map(|v| st.nu + v).collect::<Vec<f64>>()),
                };
                // On no-slip walls the wall treatment gives the viscosity of the wall flux (ν
                // with a resolved sublayer, ν_t vanishes there).
                let ni = m.n_internal();
                for (k, patch) in m.mesh.patches().iter().enumerate() {
                    if self.kinds[k] == TurbBc::Wall {
                        for f in patch.faces() {
                            g[f] = t.wall_nu(f - ni, st.nu);
                        }
                    }
                }
                g
            }
            None => ops::uniform_gamma(m, st.nu),
        };
        let nu_f = match &self.laminar_viscosity {
            Some(v) => v.replace(nu_f, st.nu, self.turbulence.is_none()),
            None => nu_f,
        };
        let nu_f = match &self.properties {
            Some(p) => p.momentum_viscosity(nu_f, st.nu, self.turbulence.is_none(), self.density.is_some()),
            None => nu_f,
        };
        // variable density: (μ + ρ ν_t)/ρ_ref on the faces
        let nu_f = match &self.density {
            Some(d) => d.momentum_gamma(m, &nu_f, st.nu),
            None => nu_f,
        };
        let (ctl_u, ctl_p) = (self.linear.momentum, self.linear.pressure);

        // 1. Momentum predictor. The buoyancy force is part of H, so it reaches the face
        // fluxes through HbyA and the pressure equation balances it.
        let body = self.buoyancy.as_ref().map(|b| b.force(&self.scalars, n));
        // the turbulent stress beyond the eddy viscosity, if any: the quadratic constitutive
        // relation's (QCR), a Reynolds stress model's
        let qcr = self.turbulence.as_ref().and_then(|t| t.stress_force(m, &self.u, &self.kinds, self.density.as_ref().map(|d| d.cells.as_slice()), st.nu));
        let gp = self.pressure_gradient();
        // The relaxation puts 1 − α_u of the latest velocity into HbyA. A run in time carries it on the faces with the
        // latest fluxes, as it does the old velocities below (Majumdar 1988): this is what the fluxes have over
        // the interpolated velocity.
        let relaxed: Option<Vec<f64>> = (self.transient.is_some() && st.alpha_u < 1.0).then(|| {
            let fu = self.face_flux(&[0, 1, 2].map(|i| self.u[i].cells.clone()));
            (0..m.n_internal()).map(|f| (1.0 - st.alpha_u) * (self.flux[f] - fu[f])).collect()
        });
        let conv_flux = self.convective_flux().into_owned();
        // variable density: momentum is carried by the mass flux, and its continuity error is
        // taken out (see crate::density)
        let conv_flux = match &self.density {
            Some(d) => d.convective(&self.flux, &conv_flux),
            None => conv_flux,
        };
        let time = self.transient.as_ref().map(|t| (t.dt, t.scheme));
        let cont_err = self.density.as_ref().map(|d| d.continuity_error(m, &conv_flux, time, true));
        let vd_body = self.density.as_ref().and_then(|d| d.body_force());
        // the mixture model's drift stress, per unit ρ_ref (crate::mixture)
        let drift = self.mixture.as_ref().map(|x| x.drift_stress(m, &self.scalars));
        // variable density with gravity: pressure and buoyancy balanced on the faces
        let gp = match self.density.as_ref().and_then(|d| d.balanced_gradient(m, &self.p, &gp)) {
            Some(g) => g,
            None => gp,
        };
        let mut res_u = [0.0; 3];
        let mut mats: Vec<LduMatrix> = Vec::with_capacity(3);
        // a compressible gas: the viscous force that the dilatation adds (crate::allmach)
        let dilatation = if self.density.as_ref().is_some_and(|d| d.compressible.is_some()) { self.dilatation_stress(&self.velocity_gradients()) } else { None };
        // all three gradients in one pass, unless rotational periodic faces turn the velocities:
        // there a component's gradient reads the others, which this loop solves one by one
        let turns = m.mesh.coupled().is_some_and(|c| c.rotates());
        let mut gus = if turns { Default::default() } else { crate::periodic::velocity_gradients(m, &self.u) };
        for i in 0..3 {
            let gu = if turns { crate::periodic::velocity_gradient(m, &self.u, i) } else { std::mem::take(&mut gus[i]) };
            self.u[i].update_boundary(m, Some(&gu));
            // a component that is not solved (the third on a 2D mesh) needs no equation
            if i >= self.dims {
                continue;
            }
            // the convected face values use a cell-limited gradient: no new extrema on skewed
            // or stretched cells (prism layers); diffusion keeps the full gradient
            let gl = crate::periodic::convected_gradient(m, &self.u, i, &gu, st.convection, self.limit_convection);
            // detached-eddy simulation blends central and upwind with the model's weights
            let blend = self.turbulence.as_ref().and_then(|t| t.model.convection_blend()).filter(|_| st.convection == Convection::Hybrid);
            let mut a = match blend {
                Some(sigma) => ops::convection_hybrid(m, &conv_flux, &self.u[i], &gl, sigma),
                None => ops::convection(m, &conv_flux, &self.u[i], st.convection, Some(&gl)),
            };
            a.add(&ops::laplacian(m, &nu_f, &self.u[i], Some(&gu)));
            if let Some(st) = &dilatation {
                for c in 0..n {
                    a.source[c] += vol[c] * st[c][i];
                }
            }
            if let Some(b) = &body {
                for c in 0..n {
                    a.source[c] += vol[c] * b[c][i];
                }
            }
            if let Some(d) = &drift {
                for (s, dc) in a.source.iter_mut().zip(d).take(n) {
                    *s += dc[i];
                }
            }
            if let Some(q) = &qcr {
                for c in 0..n {
                    a.source[c] += vol[c] * q[c][i];
                }
            }
            // Momentum sources (physics zones): f = su − sp·u per unit mass.
            if let Some(terms) = &src {
                let (su, sp) = &terms[i];
                for c in 0..n {
                    a.source[c] += vol[c] * su[c];
                    a.diag[c] += vol[c] * sp[c];
                }
            }
            if let Some(ff) = &face_force {
                #[allow(clippy::needless_range_loop)]
                for c in 0..n {
                    a.source[c] += vol[c] * ff.cell[c][i];
                }
            }
            if let Some(v) = &self.laminar_viscosity {
                v.add_transpose(&mut a, i, &vol);
            }
            if let Some(p) = &self.properties {
                p.add_transpose(&mut a, i, &vol);
            }
            if let Some(t) = &self.transient {
                match &self.motion {
                    Some(mm) => a.add(&ops::ddt_moving(m, &self.u[i], t.dt, t.scheme, 1.0, mm.vol_old.as_deref(), mm.vol_old_old.as_deref())),
                    None => a.add(&ops::ddt(m, &self.u[i], t.dt, t.scheme, 1.0)),
                }
            }
            if let (Some(d), Some(e)) = (&self.density, &cont_err) {
                d.add_terms(m, &mut a, &self.u[i], time, e);
                // the sources are per unit mass: r f per unit volume over ρ_ref
                if let Some((su, sp)) = src.as_ref().map(|t| &t[i]) {
                    for c in 0..n {
                        a.source[c] += vol[c] * (d.cells[c] - 1.0) * su[c];
                        a.diag[c] += vol[c] * (d.cells[c] - 1.0) * sp[c];
                    }
                }
            }
            a.relax(m, &self.u[i].cells, st.alpha_u);
            crate::periodic::turn_coupling(m, &self.u, i, &mut a);
            crate::periodic::turn_explicit(m, &self.u, i, &mut a, &conv_flux, &nu_f, st.convection, blend, self.limit_convection);
            if i < self.dims {
                let mut b = a.clone();
                for c in 0..n {
                    b.source[c] -= vol[c] * gp[c][i];
                }
                res_u[i] = match self.constraint.as_ref().and_then(|k| k.solve(&b, m, &mut self.u[i].cells, &ctl_u)) {
                    Some(info) => info.initial_residual,
                    None => {
                        if let Some(k) = &self.constraint {
                            b.freeze(m, k.frozen(), &self.u[i].cells);
                        }
                        solve::bicgstab(&b, m, &mut self.u[i].cells, &ctl_u).initial_residual
                    }
                };
            }
            mats.push(a);
        }

        // 2. HbyA = H/a, and the SIMPLEC coefficient rAt = V / (a − Σ|a_nb|).
        let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
        let a0 = &mats[0];
        let mut h1 = vec![0.0; n];
        for f in 0..m.n_internal() {
            h1[own[f]] -= a0.upper[f];
            h1[nb[f]] -= a0.lower[f];
        }
        // The pressure equation takes one coefficient for all components, and beside a symmetry
        // plane or a slip wall their diagonals differ (only the component along the normal feels
        // the plane's friction). The coefficient is made with the largest, and what the others
        // have less of goes to the right-hand side with the latest velocity (as a porous medium
        // splits its resistance, `crate::porous`), so that all of them end in their own equation.
        // The SIMPLEC coefficient, how much a pressure moves the velocity, is made with the smallest.
        let (most, least): (Vec<f64>, Vec<f64>) = (0..n).map(|c| mats[1..].iter().fold((a0.diag[c], a0.diag[c]), |(hi, lo), a| (hi.max(a.diag[c]), lo.min(a.diag[c])))).unzip();
        let r_a: Vec<f64> = (0..n).map(|c| vol[c] / most[c]).collect();
        let r_at: Vec<f64> = (0..n).map(|c| vol[c] / (least[c] - h1[c]).max(1e-30 * least[c])).collect();
        let mut hbya: Vec<Vec<f64>> = vec![vec![0.0; n]; 3];
        for i in 0..self.dims {
            let a = &mats[i];
            let x = &self.u[i].cells;
            let mut h = a.source.clone();
            for f in 0..m.n_internal() {
                h[own[f]] -= a.upper[f] * x[nb[f]];
                h[nb[f]] -= a.lower[f] * x[own[f]];
            }
            for c in 0..n {
                hbya[i][c] = (h[c] + (most[c] - a.diag[c]) * x[c]) / most[c] - (r_a[c] - r_at[c]) * gp[c][i];
            }
        }
        // A balanced force (a rotating frame's) and a face force (the particles') reach the faces
        // like the pressure gradient, r_at_f·f_f below, not through HbyA; the velocities get
        // their cell values back in step 4.
        let through_faces: Option<(Vec<V3>, Vec<V3>)> = (balanced.is_some() || face_force.is_some()).then(|| {
            let ni = m.n_internal();
            let (mut cell, mut face) = match &balanced {
                Some((b, _)) => (
                    b.clone(),
                    (0..m.mesh.n_faces())
                        .map(|f| {
                            if f < ni {
                                let w = m.weight[f];
                                // (turned into the owner's frame across a rotational period, as its velocity is)
                                let bn = m.from_neighbour(f, b[nb[f]]);
                                [0, 1, 2].map(|i| w * b[own[f]][i] + (1.0 - w) * bn[i])
                            } else {
                                b[own[f]]
                            }
                        })
                        .collect(),
                ),
                None => (vec![[0.0; 3]; n], vec![[0.0; 3]; m.mesh.n_faces()]),
            };
            if let Some(ff) = &face_force {
                cell.iter_mut().zip(&ff.cell).for_each(|(a, b)| (0..3).for_each(|i| a[i] += b[i]));
                face.iter_mut().zip(&ff.face).for_each(|(a, b)| (0..3).for_each(|i| a[i] += b[i]));
            }
            (cell, face)
        });
        if let Some((b, _)) = &through_faces {
            for (i, h) in hbya.iter_mut().enumerate().take(self.dims) {
                for c in 0..n {
                    h[c] -= r_at[c] * b[c][i];
                }
            }
        }
        // the pressure equation's coefficient on the faces, which the forces there take too
        let r_at_f = pressure_coefficient(m, &r_at);
        // Boundary values of the new velocity, extrapolated with its gradient: the outlet fluxes
        // below shift HbyA by the same amount, which keeps them exact for linear fields.
        let gs = crate::periodic::velocity_gradients(m, &self.u);
        for (i, g) in gs.iter().enumerate().take(self.dims) {
            self.u[i].update_boundary(m, Some(g));
        }
        let mut flux_hbya = self.face_flux(&hbya);
        if let Some(b) = &body {
            body_along_the_way(m, &r_at, &r_at_f, b, &mut flux_hbya);
        }
        if let Some((_, bf)) = &through_faces {
            let (sf, ni) = (m.mesh.face_areas(), m.n_internal());
            for f in 0..m.mesh.n_faces() {
                if f < ni || (!self.no_flux[f - ni] && !matches!(self.u[0].bc_of(m, f), Bc::Fixed | Bc::Empty)) {
                    flux_hbya[f] += r_at_f[f] * dot(bf[f], sf[f]);
                }
            }
        }
        let r_old = self.old_share(&most);
        if let Some(t) = &self.transient {
            // Transient Rhie–Chow: the old-time part of HbyA, (V/Δt)/a · u_old, is carried on
            // faces with the old (divergence-free) fluxes instead of interpolated old velocities, and
            // so is the part the relaxation keeps of the latest. Without the first the converged
            // solution would depend on the time step, without the second on the relaxation.
            let (_, c1, c2) = ops::ddt_coefficients(t.scheme, self.u[0].old_old.is_some());
            let coef = ops::interpolate(m, &r_old.iter().map(|r| r / t.dt).collect::<Vec<f64>>());
            let levels = [(c1, &t.flux_old, 0), (-c2, &t.flux_old_old, 1)];
            for (c, flux_level, l) in levels {
                let Some(fl) = flux_level else { continue };
                if c == 0.0 {
                    continue;
                }
                let v: Vec<Vec<f64>> = (0..3)
                    .map(|i| {
                        if l == 0 {
                            self.u[i].old.clone()
                        } else {
                            self.u[i].old_old.clone()
                        }
                        .unwrap()
                    })
                    .collect();
                let fu = self.face_flux(&v);
                for f in 0..m.n_internal() {
                    flux_hbya[f] += c * coef[f] * (fl[f] - fu[f]);
                }
            }
        }
        if let Some(r) = &relaxed {
            flux_hbya.iter_mut().zip(r).for_each(|(f, r)| *f += r);
        }
        self.variable_density_face_terms(&r_old, &r_at_f, &mut flux_hbya);
        // flow-split outlets take their share of what comes in; outlets that prevent backflow
        // close the faces the flow would come in through
        self.split_outflows(&mut flux_hbya);
        let mut closed_faces = self.close_backflow(&mut flux_hbya, &r_at_f);
        // variable density: continuity of mass, ∇·(r_f HbyA) + ∂r/∂t − S_m
        let source = |flux: &[f64]| match &self.density {
            Some(d) => d.pressure_source(m, flux, time),
            None => ops::divergence(m, flux),
        };
        let mut div_hbya = source(&flux_hbya);
        if self.leave_a_way_out(&mut closed_faces, &mut flux_hbya, &div_hbya) {
            div_hbya = source(&flux_hbya);
        }
        self.outlets.close(m, &mut self.p, &closed_faces);

        // 3. Pressure equation.
        let r_at_f = match &self.density {
            Some(d) => d.pressure_coefficient(&r_at_f),
            None => r_at_f,
        };
        let p_old = self.p.cells.clone();
        let mut res_p = 0.0;
        let mut corr_flux = vec![0.0; m.mesh.n_faces()];
        // a compressible gas: the density's response to the pressure joins the equation, which
        // is then solved for the pressure linearised about the previous corrector's
        // (p_star, f_star of the last corrector are what the mass fluxes are corrected with)
        let compress = self.density.as_ref().is_some_and(|d| d.compressible.is_some());
        let (mut f_star, mut p_star) = (Vec::new(), Vec::new());
        // An orthogonal mesh keeps its second solve too: the correction is zero there, but the solve
        // takes the equation further, and the pressure of a closed domain settles to its level (one solve left it 1e-5 off).
        let passes = st.non_orth_correctors;
        // the pressure's boundary values from its cells and their gradient `g`, with what the body
        // forces add
        let on_boundary = |p: &mut ScalarField, g: &[V3]| {
            p.update_boundary(m, Some(g));
            if let Some(b) = &body {
                buoyant_pressure_boundary(m, p, b, &self.buoyancy.as_ref().unwrap().boundary_force(&self.scalars, m));
            }
            if let Some((b, bb)) = &balanced {
                buoyant_pressure_boundary(m, p, b, bb);
            }
            if let Some(ff) = &face_force {
                buoyant_pressure_boundary(m, p, &ff.given, &ff.face[m.n_internal()..]);
            }
            if let Some((b, bb)) = &vd_body {
                buoyant_pressure_boundary(m, p, b, bb);
            }
        };
        let mut gpk: Vec<V3> = vec![];
        for k in 0..=passes {
            if k > 0 && st.fresh_boundary {
                on_boundary(&mut self.p, &gpk);
            }
            gpk = grad::least_squares(m, &self.p);
            let mut a = ops::laplacian(m, &r_at_f, &self.p, Some(&gpk));
            for (s, d) in a.source.iter_mut().zip(&div_hbya) {
                *s -= d;
            }
            if let Some(d) = self.density.as_ref().filter(|d| d.compressible.is_some()) {
                let corr = ops::laplacian_flux(m, &r_at_f, &self.p, Some(&gpk));
                f_star = (0..m.mesh.n_faces()).map(|f| flux_hbya[f] - corr[f] / d.faces[f]).collect();
                p_star = self.p.cells.clone();
                d.add_compressibility(m, &mut a, &self.p, &f_star, time);
            }
            // (a transient compressible gas has its mass in the time term: no level to pin)
            if !self.pressure_fixed && !(compress && time.is_some()) {
                // Pin the level of p in the first solved cell.
                let c0 = self
                    .constraint
                    .as_ref()
                    .and_then(|k| k.frozen().iter().position(|f| !f))
                    .unwrap_or(0);
                a.source[c0] += a.diag[c0] * p_old[c0];
                a.diag[c0] *= 2.0;
            }
            // Pressure stays lagged at constrained cells even with implicit overset coupling:
            // implicit interpolation rows in the pressure equation drifted continuity on DFG.
            if let Some(k) = &self.constraint {
                a.freeze(m, k.frozen(), &self.p.cells);
            }
            // what the explicit part of the equation was made with
            let before = if k == passes { self.p.cells.clone() } else { Vec::new() };
            // the compressible gas's pressure equation is not symmetric
            let info = if compress { solve::bicgstab(&a, m, &mut self.p.cells, &ctl_p) } else { solve::pcg(&a, m, &mut self.p.cells, &ctl_p) };
            if k == 0 {
                res_p = info.initial_residual;
            }
            if k == passes {
                corr_flux = ops::laplacian_flux_after(m, &r_at_f, &self.p, Some(&gpk), &before);
            }
        }
        // 4. Corrected fluxes (divergence free), relaxed pressure, corrected velocities.
        for f in 0..m.mesh.n_faces() {
            self.flux[f] = flux_hbya[f] - corr_flux[f];
        }
        let ni = m.n_internal();
        for (f, closed) in self.no_flux.iter().enumerate() {
            if *closed {
                self.flux[ni + f] = 0.0;
            }
        }
        if compress {
            if let Some(d) = self.density.as_mut() {
                let extra = d.compressibility_correction(m, &self.p, &p_star, &f_star);
                d.set_fluxes_with(&flux_hbya, &corr_flux, Some(&extra), &self.no_flux, ni, &mut self.flux);
            }
        } else if let Some(d) = self.density.as_mut() {
            d.set_fluxes(&flux_hbya, &corr_flux, &self.no_flux, ni, &mut self.flux);
        }
        for (p, old) in self.p.cells.iter_mut().zip(&p_old) {
            *p = old + st.alpha_p * (*p - old);
        }
        if st.fresh_boundary {
            on_boundary(&mut self.p, &gpk);
        }
        let gp = grad::least_squares(m, &self.p);
        on_boundary(&mut self.p, &gp);
        let gp = self.pressure_gradient();
        let gp = match self.density.as_ref().and_then(|d| d.balanced_gradient(m, &self.p, &gp)) {
            Some(g) => g,
            None => gp,
        };
        let frozen: Option<Vec<bool>> = self.constraint.as_ref().map(|k| k.frozen().to_vec());
        for i in 0..self.dims {
            for c in 0..n {
                if frozen.as_ref().is_none_or(|fr| !fr[c]) {
                    self.u[i].cells[c] = hbya[i][c] - r_at[c] * gp[c][i];
                }
            }
        }
        if let Some((b, _)) = &through_faces {
            #[allow(clippy::needless_range_loop)]
            for i in 0..self.dims {
                for c in 0..n {
                    if frozen.as_ref().is_none_or(|fr| !fr[c]) {
                        self.u[i].cells[c] += r_at[c] * b[c][i];
                    }
                }
            }
        }
        // Lagged overset coupling: fringe cells take the new donor values.
        if self.constraint.is_some() {
            self.refresh_constrained();
            for i in 0..self.dims {
                let g = crate::periodic::velocity_gradient(&self.m, &self.u, i);
                self.u[i].update_boundary(&self.m, Some(&g));
            }
            let g = grad::least_squares(&self.m, &self.p);
            self.p.update_boundary(&self.m, Some(&g));
            if let Some(b) = &body {
                buoyant_pressure_boundary(&self.m, &mut self.p, b, &self.buoyancy.as_ref().unwrap().boundary_force(&self.scalars, &self.m));
            }
            if let Some((b, bb)) = &balanced {
                buoyant_pressure_boundary(&self.m, &mut self.p, b, bb);
            }
            if let Some(ff) = &face_force {
                buoyant_pressure_boundary(&self.m, &mut self.p, &ff.given, &ff.face[self.m.n_internal()..]);
            }
            if let Some((b, bb)) = &vd_body {
                buoyant_pressure_boundary(&self.m, &mut self.p, b, bb);
            }
        }
        self.transport(res_u, res_p, frozen)
    }

    /// Steps 5 to 7 of an outer iteration: the turbulence, the scalars and the density, with the
    /// fluxes and velocities as they are (`res_u` and `res_p` are the flow's residuals, zero for
    /// a frozen flow, `frozen` the cells held from outside). A frozen turbulence or energy is
    /// skipped and keeps its fields.
    fn transport(&mut self, res_u: [f64; 3], res_p: f64, frozen: Option<Vec<bool>>) -> Residuals {
        let st = self.settings;
        // A compressible gas: the density takes the new pressure (the mass fluxes were corrected
        // with it), and the energy equation gets the pressure work and the viscous heating.
        if self.density.as_ref().is_some_and(|d| d.compressible.is_some()) {
            if let Some(d) = self.density.as_mut() {
                d.set_pressure(&self.p);
                d.update(&self.m, &self.scalars, 1.0);
            }
            self.set_energy_source();
        }
        // 5. Turbulence, with the new fluxes and velocities.
        let mut res_t = [0.0; 2];
        let turb_flux = if self.turbulence.is_some() { self.convective_flux().into_owned() } else { vec![] };
        if !self.freeze.turbulence {
            // the molecular viscosity the models see follows the latest temperature, shear rate and density
            self.sync_turbulence_viscosity();
        }
        if let Some(t) = self.turbulence.as_mut().filter(|_| !self.freeze.turbulence) {
            let time = self.transient.as_ref().map(|tr| (tr.dt, tr.scheme));
            let gu = crate::periodic::velocity_gradients(&self.m, &self.u);
            for (u, g) in self.u.iter_mut().zip(&gu) {
                u.update_boundary(&self.m, Some(g));
            }
            let vols = match &self.motion {
                Some(mm) => (mm.vol_old.as_deref(), mm.vol_old_old.as_deref()),
                None => (None, None),
            };
            t.update(&self.m, &turb_flux, &self.u, st.nu, time, vols);
            res_t = t.residuals();
        }
        // 6. Scalars (temperature, species), with the new fluxes and eddy viscosity.
        let mut res_s = 0.0;
        if !self.scalars.is_empty() && !self.freeze.energy {
            let flux = self.convective_flux().into_owned();
            let flux = match &self.density {
                Some(d) => d.convective(&self.flux, &flux),
                None => flux,
            };
            res_s = self.solve_scalars(&flux, self.scalar_relax);
        }
        // 6b. The mixture model: the dispersed phase's volume fraction with the new fluxes, before
        // the density follows it (crate::mixture).
        if let Some(mut x) = self.mixture.take() {
            let conv = self.convective_flux().into_owned();
            res_s = res_s.max(x.advance(self, &conv));
            self.mixture = Some(x);
        }
        // 7. Variable density: the density follows the new temperature and composition.
        if let Some(d) = self.density.as_mut() {
            let alpha = if self.transient.is_some() { 1.0 } else { d.relax };
            if d.compressible.is_some() {
                d.set_pressure(&self.p);
            }
            d.update(&self.m, &self.scalars, alpha);
        }
        let m = &self.m;
        let div = ops::divergence(m, &self.flux);
        let total: f64 = self.flux.iter().map(|f| f.abs()).sum::<f64>() * 0.5 + 1e-300;
        // variable density: the imbalance of mass, against the mass flux
        let (div, total) = match &self.density {
            Some(d) => d.imbalance(m, &self.flux, self.transient.as_ref().map(|t| (t.dt, t.scheme))),
            None => (div, total),
        };
        let imbalance: f64 = div
            .iter()
            .enumerate()
            .filter(|(c, _)| frozen.as_ref().is_none_or(|fr| !fr[*c]))
            .map(|(_, d)| d.abs())
            .sum();
        Residuals {
            u: res_u,
            p: res_p,
            // a frozen flow is not solved: its fluxes are not corrected, so no imbalance is reported
            continuity: if self.freeze.flow { 0.0 } else { imbalance / total },
            turbulence: res_t,
            scalars: res_s,
        }
    }

    /// Switch to time-accurate stepping with step `dt`. The current fields are the initial
    /// condition (for example a converged steady solution, or a perturbed one).
    pub fn start_transient(&mut self, dt: f64, scheme: ops::TimeScheme) {
        self.transient = Some(Transient {
            dt,
            scheme,
            time: 0.0,
            flux_old: None,
            flux_old_old: None,
        });
    }

    /// Change the time step of a transient run. BDF2 assumes a constant step, so the next step
    /// falls back to Euler (the older time level is dropped).
    pub fn set_dt(&mut self, dt: f64) {
        let t = self.transient.as_mut().expect("call start_transient first");
        if t.dt != dt {
            t.dt = dt;
            t.flux_old = None;
            for c in self.u.iter_mut() {
                c.old = None;
            }
            for s in self.scalars.iter_mut() {
                s.field.old = None;
            }
            if let Some(d) = self.density.as_mut() {
                d.old = None;
                if d.compressible.is_some() {
                    self.p.old = None;
                }
            }
            if let Some(tb) = self.turbulence.as_mut() {
                tb.drop_old();
            }
        }
    }

    /// Let the velocity at the faces of inlet patch `patch` follow time: each time step sets it
    /// to `f(t, x)` at the step's end time `t`, with `x` the face centre (the first step's
    /// value is the one the patch was built with, `f(0, x)`).
    pub fn follow_time(&mut self, patch: &str, f: impl Fn(f64, V3) -> V3 + Send + Sync + 'static) -> Result<(), String> {
        let k = self.m.mesh.patches().iter().position(|p| p.name == patch).ok_or_else(|| format!("no patch {patch}"))?;
        self.timed.velocities.push((k, Arc::new(f)));
        Ok(())
    }

    /// Let the value of scalar `i` at the faces of patch `patch` (a fixed value there) follow
    /// time: each time step sets it to `f(t, x)`.
    pub fn follow_time_scalar(&mut self, i: usize, patch: &str, f: impl Fn(f64, V3) -> f64 + Send + Sync + 'static) -> Result<(), String> {
        let k = self.m.mesh.patches().iter().position(|p| p.name == patch).ok_or_else(|| format!("no patch {patch}"))?;
        if i >= self.scalars.len() {
            return Err(format!("no scalar {i}"));
        }
        self.timed.scalars.push((i, k, Arc::new(f)));
        Ok(())
    }

    /// Let the flux of scalar `i` into the fluid at the faces of patch `patch` (a given flux there,
    /// [`crate::scalar::ScalarBc::FluxProfile`]) follow time: each time step sets it to `f(t, x)`.
    pub fn follow_time_flux(&mut self, i: usize, patch: &str, f: impl Fn(f64, V3) -> f64 + Send + Sync + 'static) -> Result<(), String> {
        let k = self.m.mesh.patches().iter().position(|p| p.name == patch).ok_or_else(|| format!("no patch {patch}"))?;
        if self.scalars.get(i).is_none_or(|s| s.flux_at.is_none()) {
            return Err(format!("no scalar {i} with a flux given face by face on patch {patch}"));
        }
        self.timed.fluxes.push((i, k, Arc::new(f)));
        Ok(())
    }

    /// The kinematic pressure (over the density) at each face of outlet patch `patch`, or the total
    /// pressure at each face of a total-pressure one: `f(x)` at the face centre, in place of the one
    /// number the patch was built with.
    pub fn set_pressure(&mut self, patch: &str, f: impl Fn(V3) -> f64) -> Result<(), String> {
        let k = self.m.mesh.patches().iter().position(|p| p.name == patch).ok_or_else(|| format!("no patch {patch}"))?;
        if self.p.bcs[k] != Bc::Fixed {
            return Err(format!("patch {patch} has no given pressure"));
        }
        let (ni, faces) = (self.m.n_internal(), self.m.mesh.patches()[k].faces());
        let at: Vec<f64> = faces.clone().map(|fi| f(self.m.mesh.face_centres()[fi])).collect();
        let total = self.total_pressure.iter().any(|t| t.0 == k);
        if total && self.total_pressure_at.is_empty() {
            self.total_pressure_at = vec![0.0; self.p.boundary.len()];
            for &(k, p0) in &self.total_pressure {
                self.m.mesh.patches()[k].faces().for_each(|fi| self.total_pressure_at[fi - ni] = p0);
            }
        }
        for (fi, v) in faces.zip(at) {
            if total {
                // the static pressure at the face is what the speed there leaves of it
                self.total_pressure_at[fi - ni] = v;
                self.p.boundary[fi - ni] = v - self.dynamic_inflow(fi);
            } else if !self.outlets.set_outside(fi, v) {
                self.p.boundary[fi - ni] = v;
            }
        }
        Ok(())
    }

    /// Let the pressure of an outlet or the total pressure of an inlet ([`Simple::set_pressure`])
    /// follow time: each time step sets it to `f(t, x)`.
    pub fn follow_time_pressure(&mut self, patch: &str, f: impl Fn(f64, V3) -> f64 + Send + Sync + 'static) -> Result<(), String> {
        self.set_pressure(patch, |x| f(0.0, x))?;
        let k = self.m.mesh.patches().iter().position(|p| p.name == patch).ok_or_else(|| format!("no patch {patch}"))?;
        self.timed.pressures.push((k, Arc::new(f)));
        Ok(())
    }

    /// The boundary values that follow time, for time `t`: the velocity and its face flux at the
    /// inlets, the pressure at the outlets, the values and fluxes of the scalars at the walls.
    fn set_timed(&mut self, t: f64) {
        if self.timed.is_empty() {
            return;
        }
        let (ni, patches) = (self.m.n_internal(), self.m.mesh.patches().to_vec());
        let (fc, sf) = (self.m.mesh.face_centres().to_vec(), self.m.mesh.face_areas().to_vec());
        for (k, f) in self.timed.velocities.clone() {
            for fi in patches[k].faces() {
                let v = f(t, fc[fi]);
                for (u, vi) in self.u.iter_mut().zip(v) {
                    u.boundary[fi - ni] = vi;
                }
                self.flux[fi] = dot(v, sf[fi]);
            }
        }
        for (i, k, f) in self.timed.scalars.clone() {
            for fi in patches[k].faces() {
                self.scalars[i].field.boundary[fi - ni] = f(t, fc[fi]);
            }
        }
        for (i, k, f) in self.timed.fluxes.clone() {
            if let Some(at) = self.scalars[i].flux_at.as_mut() {
                for fi in patches[k].faces() {
                    at[fi - ni] = f(t, fc[fi]);
                }
            }
        }
        for (k, f) in self.timed.pressures.clone() {
            // (it had a pressure when it was told to follow time)
            let _ = self.set_pressure(&patches[k].name, |x| f(t, x));
        }
    }

    /// Start a time step: the current fields and fluxes become the old time level. Follow with
    /// [`Simple::iterate`] (one outer iteration each) and finish with [`Simple::end_step`].
    pub fn begin_step(&mut self) {
        let t = self.transient.as_mut().expect("call start_transient first");
        t.flux_old_old = t.flux_old.take();
        t.flux_old = Some(self.flux.clone());
        for c in self.u.iter_mut() {
            c.store_old();
        }
        for s in self.scalars.iter_mut() {
            s.field.store_old();
        }
        if let Some(d) = self.density.as_mut() {
            d.store_old();
            if d.compressible.is_some() {
                self.p.store_old();
            }
        }
        if let Some(t) = self.turbulence.as_mut() {
            t.store_old();
        }
        // the inlets and walls whose values follow a table: their values at the step's end
        if let Some(t) = self.transient.as_ref().map(|t| t.time + t.dt) {
            self.set_timed(t);
        }
        let vol = self.m.mesh.cell_volumes().to_vec();
        if let Some(mm) = &mut self.motion {
            mm.vol_old_old = mm.vol_old.replace(vol);
            mm.swept_old = Some(mm.swept.take().unwrap_or_else(|| vec![0.0; mm.mesh_flux.len()]));
            mm.mesh_flux.iter_mut().for_each(|f| *f = 0.0);
            for &k in &self.moving_walls {
                set_wall_velocity(&self.m, &mut self.u, k, None);
            }
        }
    }

    /// Give cells that a moving body uncovered (inside its solid until now, solved from now on)
    /// the mean of their face neighbours that have values (`known`), layer by layer, in every
    /// time level, so the time derivative sees no jump.
    pub fn fill_uncovered(&mut self, cells: &[usize], known: &[bool]) {
        if cells.is_empty() {
            return;
        }
        let mesh = &self.m.mesh;
        let (own, nb) = (mesh.owner(), mesh.neighbour());
        let ni = mesh.n_internal_faces();
        let nbrs_of: Vec<Vec<usize>> = cells
            .iter()
            .map(|&c| mesh.cell_faces(c).iter().filter(|&&f| f < ni).map(|&f| if own[f] == c { nb[f] } else { own[f] }).collect())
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
                for u in self.u.iter_mut() {
                    u.cells[*c] = mean(&u.cells);
                    if let Some(o) = u.old.as_mut() {
                        o[*c] = mean(o);
                    }
                    if let Some(o) = u.old_old.as_mut() {
                        o[*c] = mean(o);
                    }
                }
                self.p.cells[*c] = mean(&self.p.cells);
                for s in self.scalars.iter_mut() {
                    let f = &mut s.field;
                    f.cells[*c] = mean(&f.cells);
                    if let Some(o) = f.old.as_mut() {
                        o[*c] = mean(o);
                    }
                    if let Some(o) = f.old_old.as_mut() {
                        o[*c] = mean(o);
                    }
                }
            }
            for (c, _) in set {
                have[c] = true;
            }
            todo = next;
        }
    }

    /// Move the mesh to `points` (same topology) within the current time step: call it after
    /// [`Simple::begin_step`] and before the first [`Simple::iterate`] of the step. Books the
    /// swept volumes as mesh flux, recomputes the geometry and sets the velocity of
    /// [`FlowBc::MovingWall`] patches. Old fluxes are carried over to the new face positions.
    pub fn move_mesh(&mut self, points: Vec<V3>) {
        let t = self.transient.as_ref().expect("a moving mesh needs a transient run: call start_transient first");
        let (dt, scheme) = (t.dt, t.scheme);
        let m = &self.m;
        let nf = m.mesh.n_faces();
        if self.motion.is_none() {
            self.motion = Some(MeshMotionState {
                reference: m.mesh.points().to_vec(),
                mesh_flux: vec![0.0; nf],
                swept: None,
                swept_old: None,
                vol_old: Some(m.mesh.cell_volumes().to_vec()),
                vol_old_old: None,
            });
        }
        let old_points = m.mesh.points();
        let swept: Vec<f64> = (0..nf)
            .map(|f| {
                let face = m.mesh.face(f);
                let o: Vec<fluidcraft_motion::Vec3> = face.iter().map(|&i| v3(old_points[i])).collect();
                let n: Vec<fluidcraft_motion::Vec3> = face.iter().map(|&i| v3(points[i])).collect();
                fluidcraft_motion::swept_volume(&o, &n)
            })
            .collect();
        let fc_old = m.mesh.face_centres().to_vec();
        // Old fluxes minus the old velocities' fluxes (the transient Rhie–Chow correction) are
        // kept; only the velocities' part moves with the faces.
        let olds = self.old_flux_levels();
        let before: Vec<Option<Vec<f64>>> = olds.iter().map(|v| v.as_ref().map(|v| self.face_flux(v))).collect();
        self.m.set_points(points);
        let after: Vec<Option<Vec<f64>>> = olds.iter().map(|v| v.as_ref().map(|v| self.face_flux(v))).collect();
        let t = self.transient.as_mut().unwrap();
        for (level, (b, a)) in [&mut t.flux_old, &mut t.flux_old_old].into_iter().zip(before.into_iter().zip(after)) {
            if let (Some(fl), Some(b), Some(a)) = (level.as_mut(), b, a) {
                for f in 0..nf {
                    fl[f] += a[f] - b[f];
                }
            }
        }
        let bdf2 = scheme == ops::TimeScheme::Bdf2 && self.u[0].old_old.is_some();
        let mm = self.motion.as_mut().unwrap();
        let prev = mm.swept_old.as_deref();
        mm.mesh_flux = (0..nf)
            .map(|f| match (bdf2, prev) {
                (true, Some(p)) => (1.5 * swept[f] - 0.5 * p[f]) / dt,
                _ => swept[f] / dt,
            })
            .collect();
        mm.swept = Some(swept);
        let fc_new = self.m.mesh.face_centres().to_vec();
        let vel: Vec<V3> = fc_old.iter().zip(&fc_new).map(|(a, b)| [0, 1, 2].map(|i| (b[i] - a[i]) / dt)).collect();
        for &k in &self.moving_walls {
            set_wall_velocity(&self.m, &mut self.u, k, Some(&vel));
        }
    }

    /// Apply a motion contract update to the whole mesh: `Rigid` transforms the mesh as built,
    /// `Deform` displaces its points (both relative to the mesh as built, as
    /// `fluidcraft_motion::WholeDomainMotion` gives them). Only zone 0 exists in a single mesh.
    pub fn apply(&mut self, update: &fluidcraft_case::MeshUpdate) {
        use fluidcraft_case::MeshUpdate;
        let reference = match &self.motion {
            Some(mm) => mm.reference.clone(),
            None => self.m.mesh.points().to_vec(),
        };
        let points = match update {
            MeshUpdate::None => return,
            MeshUpdate::Rigid { transform, .. } => reference.iter().map(|p| transform.apply(*p)).collect(),
            MeshUpdate::Deform { displacement, .. } => reference.iter().zip(displacement).map(|(p, d)| [p[0] + d[0], p[1] + d[1], p[2] + d[2]]).collect(),
        };
        self.move_mesh(points);
    }

    /// Old velocity levels of the transient run (for carrying old fluxes with a moving mesh).
    fn old_flux_levels(&self) -> [Option<Vec<Vec<f64>>>; 2] {
        let t = self.transient.as_ref().unwrap();
        let lv = |old: bool| -> Option<Vec<Vec<f64>>> { (0..3).map(|i| if old { self.u[i].old.clone() } else { self.u[i].old_old.clone() }).collect() };
        [t.flux_old.as_ref().and(lv(true)), t.flux_old_old.as_ref().and(lv(false))]
    }

    /// Convective (relative) flux: the flow flux minus the mesh flux.
    pub(crate) fn convective_flux(&self) -> std::borrow::Cow<'_, [f64]> {
        if self.motion.is_none() && self.frame_flux.is_none() {
            return std::borrow::Cow::Borrowed(&self.flux);
        }
        let mut f = self.flux.clone();
        if let Some(mm) = &self.motion {
            f.iter_mut().zip(&mm.mesh_flux).for_each(|(a, b)| *a -= b);
        }
        // a rotating frame (MRF) carries momentum and scalars with the flux relative to it
        if let Some(ff) = &self.frame_flux {
            f.iter_mut().zip(ff).for_each(|(a, b)| *a -= b);
        }
        f.into()
    }

    /// Finish a time step; returns the new time.
    pub fn end_step(&mut self) -> f64 {
        let t = self.transient.as_mut().expect("call start_transient first");
        t.time += t.dt;
        t.time
    }

    /// Advance one time step: up to `max_outer` SIMPLEC iterations, stopping early when all
    /// initial residuals are below `tol`.
    pub fn step(&mut self, max_outer: usize, tol: f64) -> StepReport {
        self.begin_step();
        let mut first = None;
        let mut last = None;
        let mut outer = 0;
        for _ in 0..max_outer.max(1) {
            let r = self.iterate();
            outer += 1;
            first.get_or_insert(r);
            last = Some(r);
            // a flow that is no longer a number does not come back: no more outer iterations
            if r.below(self.dims, tol) || !r.finite() {
                break;
            }
        }
        let time = self.end_step();
        let dt = self.transient.as_ref().unwrap().dt;
        StepReport {
            time,
            outer_iterations: outer,
            first: first.unwrap(),
            last: last.unwrap(),
            courant: self.courant(dt),
        }
    }

    /// Largest cell Courant number for a time step `dt` with the current fluxes.
    pub fn courant(&self, dt: f64) -> f64 {
        self.courant_stats(dt).0
    }

    /// The largest and the mean (over the cells) Courant number for a time step of `dt`.
    pub fn courant_stats(&self, dt: f64) -> (f64, f64) {
        let m = &self.m;
        let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
        let mut s = vec![0.0; m.n_cells()];
        for f in 0..m.mesh.n_faces() {
            s[own[f]] += self.flux[f].abs();
            if f < m.n_internal() {
                s[nb[f]] += self.flux[f].abs();
            }
        }
        let vol = m.mesh.cell_volumes();
        let co = (0..m.n_cells()).map(|c| 0.5 * s[c] * dt / vol[c]);
        let (max, sum) = co.fold((0.0, 0.0), |(max, sum): (f64, f64), x| (max.max(x), sum + x));
        (max, sum / m.n_cells().max(1) as f64)
    }

    /// Iterate until all residuals fall below `tol` or `max_iter` is reached; returns the
    /// iteration count and the last residuals.
    pub fn solve(&mut self, tol: f64, max_iter: usize, mut log: impl FnMut(usize, &Residuals)) -> (usize, Residuals) {
        let mut r = Residuals {
            u: [1.0; 3],
            p: 1.0,
            continuity: 1.0,
            turbulence: [1.0; 2],
            scalars: 1.0,
        };
        for it in 1..=max_iter {
            r = self.iterate();
            log(it, &r);
            if r.below(self.dims, tol) || !r.finite() {
                return (it, r);
            }
        }
        (max_iter, r)
    }

    /// Switch on variable density at low Mach number ([`crate::density`]): the density follows
    /// the transported scalars from now on. Add the scalars first; the density starts from
    /// their current values, and the mass fluxes from the current volume fluxes.
    pub fn enable_variable_density(&mut self, mut d: crate::density::VariableDensity) -> Result<(), String> {
        let check = |i: usize| (i < self.scalars.len()).then_some(()).ok_or_else(|| format!("variable density: no scalar {i}"));
        match &d.law {
            crate::density::Law::IdealGas { temperature, gases, .. } => {
                if let crate::density::Temperature::Scalar(i) = temperature {
                    check(*i)?;
                }
                for g in gases {
                    if let Some(i) = g.scalar {
                        check(i)?;
                    }
                }
            }
            crate::density::Law::Polynomial { temperature, .. } => check(*temperature)?,
            crate::density::Law::Mixture { fraction, .. } => check(*fraction)?,
            crate::density::Law::Material { temperature, .. } => check(*temperature)?,
        }
        if self.motion.is_some() || self.constraint.is_some() {
            return Err("variable density does not work with a moving or overset mesh yet".into());
        }
        if !(d.rho_ref.is_finite() && d.rho_ref > 0.0) {
            return Err("variable density: the reference density must be above zero".into());
        }
        d.update(&self.m, &self.scalars, 1.0);
        if let Some(r) = d.cells.iter().find(|r| !(r.is_finite() && **r > 0.0)) {
            return Err(format!("variable density: the starting density ratio is {r}; check the temperatures and the composition"));
        }
        d.reset_mass_flux(&self.flux);
        self.density = Some(d);
        Ok(())
    }

    /// How much of the old levels' part of HbyA the faces carry with the old fluxes in a run in time, as `V/a` in every cell:
    /// `diag` is the diagonal of the relaxed momentum matrices (none in a steady run).
    ///
    /// The flux of a face has a surplus over the flux of the interpolated velocity: the pressure equation sees every difference
    /// between two cells, the cells' gradients only every other, and the surplus is what makes the pressure of
    /// neighbours one field (Rhie and Chow 1983). It also takes energy from eddies of a few cells, by as much as it is large.
    /// With all of `V/a_P` here it lasts for the time the flow takes through a cell, `V/a_t` with `a_t` the diagonal without
    /// the time term, as in a steady run: a vortex of 8 cells then loses 18 % of its energy in two turnovers.
    ///
    /// It must not go by the step either. Up to 0.13.0 the relaxation took a tenth of it away in every step, however short, and what
    /// goes away in a step is a force: a wing that starts at once in steps of 0.35 µs (k-ω SST) had a drag of −376 to −41 N in its
    /// first ten, where 16 N is right. The eddies lost less the shorter the step was, and more than they do now at ordinary ones:
    /// turbulence in a box had at a quarter of the step what it has now at the whole one (`tests/les_decaying_isotropic.rs`).
    ///
    /// So the surplus has a life of its own, [`SURPLUS_LIFE`] of the time the flow takes through the cell, whatever the step and
    /// the relaxation: `a_t` counts by one over it. In cells whose gradient does not answer their divergence
    /// ([`FvMesh::mismatch`]) noise can feed on what goes away, and there it lasts up to the whole time.
    fn old_share(&self, diag: &[f64]) -> Vec<f64> {
        let Some(t) = &self.transient else { return vec![] };
        let vol = self.m.mesh.cell_volumes();
        let alpha = self.settings.alpha_u;
        let coefficients = ops::ddt_coefficients(t.scheme, self.u[0].old_old.is_some());
        surplus_life(&self.m)
            .iter()
            .enumerate()
            .map(|(c, life)| {
                let inertia = coefficients.0 * self.density.as_ref().map_or(1.0, |d| d.time_densities(c, coefficients)[0]) * vol[c] / t.dt;
                let through = (alpha * diag[c] - inertia).max(0.0);
                alpha * vol[c] / (inertia + through / life)
            })
            .collect()
    }

    /// Variable density's share of the face fluxes of HbyA: the buoyancy on the faces
    /// ([`crate::density::VariableDensity::add_buoyancy_flux`]), and in a transient run the
    /// old time levels' share of HbyA, carried on the faces with the old fluxes (the transient
    /// Rhie–Chow correction in [`Simple::iterate`]), which has the old density in it. The
    /// correction there is for density one; this adds the rest, with (old density − 1). `r_old`: [`Simple::old_share`].
    fn variable_density_face_terms(&self, r_old: &[f64], r_at_f: &[f64], flux_hbya: &mut [f64]) {
        let Some(d) = &self.density else { return };
        d.add_buoyancy_flux(&self.m, r_at_f, &self.p, flux_hbya);
        let Some(t) = &self.transient else { return };
        let m = &self.m;
        let coefficients = ops::ddt_coefficients(t.scheme, self.u[0].old_old.is_some());
        let (_, c1, c2) = coefficients;
        let levels = [(c1, &t.flux_old, d.old.as_ref(), 0), (-c2, &t.flux_old_old, d.old_old.as_ref(), 1)];
        for (c, flux_level, r_level, l) in levels {
            let (Some(fl), Some(_)) = (flux_level, r_level) else { continue };
            if c == 0.0 {
                continue;
            }
            let v: Option<Vec<Vec<f64>>> = (0..3).map(|i| if l == 0 { self.u[i].old.clone() } else { self.u[i].old_old.clone() }).collect();
            let Some(v) = v else { continue };
            let coef = ops::interpolate(m, &r_old.iter().enumerate().map(|(k, r)| r * (d.time_densities(k, coefficients)[l + 1] - 1.0) / t.dt).collect::<Vec<f64>>());
            let fu = self.face_flux(&v);
            for f in 0..m.n_internal() {
                flux_hbya[f] += c * coef[f] * (fl[f] - fu[f]);
            }
        }
    }

    /// Force on the walls in `patches` (kinematic, i.e. per unit density): pressure plus
    /// viscous wall shear, F = Σ (p S_f + ν (u_P − u_w)_t / d_n · A_f). S_f points out of the
    /// fluid, into the body; the shear uses the tangential velocity difference between the wall
    /// and the owner cell centre at its wall-normal distance d_n.
    pub fn force(&self, patches: &[&str]) -> V3 {
        let mut total = [0.0; 3];
        for (_, f) in self.face_forces(patches) {
            for i in 0..3 {
                total[i] += f[i];
            }
        }
        total
    }

    /// Force on each boundary face of `patches`, with the face centre (for moments), as in
    /// [`Simple::force`].
    /// Wall shear stress over the (reference) density (m²/s², the tangential viscous traction the
    /// fluid puts on the wall) on every face of the no-slip wall patches, as (face, vector).
    pub fn wall_shear(&self) -> Vec<(usize, V3)> {
        let m = &self.m;
        let ni = m.n_internal();
        let sf = m.mesh.face_areas();
        let own = m.mesh.owner();
        let gu = crate::periodic::velocity_gradients(m, &self.u);
        let mut out = Vec::new();
        for (k, patch) in m.mesh.patches().iter().enumerate() {
            if self.kinds[k] != TurbBc::Wall {
                continue;
            }
            for f in patch.faces() {
                let s = sf[f];
                let area = dot(s, s).sqrt();
                let n = [s[0] / area, s[1] / area, s[2] / area];
                let c = own[f];
                let dn = dot(m.delta[f], n);
                let dt = [
                    m.delta[f][0] - dn * n[0],
                    m.delta[f][1] - dn * n[1],
                    m.delta[f][2] - dn * n[2],
                ];
                let du: V3 = [0, 1, 2].map(|i| self.u[i].cells[c] + dot(gu[i][c], dt) - self.u[i].boundary[f - ni]);
                let dun = dot(du, n);
                let nuw = self.wall_viscosity(f);
                let turning = self.wall_spin.as_ref().map_or([0.0; 3], |w| fluidcraft_mesh::geom::cross(w[f - ni], n));
                out.push((f, [0, 1, 2].map(|i| nuw * (du[i] - dun * n[i]) / dn + nuw * turning[i])));
            }
        }
        out
    }

    /// The faces of the no-slip walls.
    pub fn wall_faces(&self) -> Vec<usize> {
        self.m.mesh.patches().iter().zip(&self.kinds).filter(|(_, k)| **k == TurbBc::Wall).flat_map(|(p, _)| p.faces()).collect()
    }

    /// The viscosity of the momentum flux through wall face `f`, over ρ_ref as the momentum equation has it: the wall
    /// treatment's, with the wall's own viscosity where that varies and with the gas's density there
    /// ([`crate::density::VariableDensity::momentum_gamma`]), so that the force a report has is the one the flow feels.
    fn wall_viscosity(&self, f: usize) -> f64 {
        let (nu, b) = (self.settings.nu, f - self.m.n_internal());
        let nuw = self.turbulence.as_ref().map_or(nu, |t| t.wall_nu(b, nu));
        let nuw = self.laminar_viscosity.as_ref().map_or(nuw, |v| v.at_wall(f, nu, nuw));
        match &self.density {
            Some(d) => d.boundary[b] * (nuw - nu) + d.mu_boundary[b],
            None => self.properties.as_ref().map_or(nuw, |p| p.at_wall(f, nu, nuw)),
        }
    }

    pub fn face_forces(&self, patches: &[&str]) -> Vec<(V3, V3)> {
        self.patch_face_forces(patches)
            .into_iter()
            .flat_map(|(_, faces)| faces)
            .collect()
    }

    /// [`Simple::face_forces`] patch by patch: each of `patches` the mesh has, in the mesh's
    /// order, with the centres of its faces and the forces on them (kinematic: per unit
    /// density). The gradients are computed once for all of them.
    pub fn patch_face_forces(&self, patches: &[&str]) -> Vec<(String, Vec<(V3, V3)>)> {
        self.patch_face_force_split(patches).into_iter().map(|(n, faces)| (n, faces.into_iter().map(|(x, f, _)| (x, f)).collect())).collect()
    }

    /// [`Simple::patch_face_forces`] with the pressure's share of each face's force beside the
    /// total: (centre, total force, pressure force), kinematic. The shear is the difference.
    pub fn patch_face_force_split(&self, patches: &[&str]) -> Vec<(String, Vec<FaceForce>)> {
        let m = &self.m;
        let ni = m.n_internal();
        let sf = m.mesh.face_areas();
        let fc = m.mesh.face_centres();
        let own = m.mesh.owner();
        // Wall pressure for the force: extrapolated from the owner cell with the full gradient
        // (the boundary value used in the equations has zero normal gradient, which is only
        // first-order accurate on curved walls).
        let gp = grad::least_squares(m, &self.p);
        // Velocity gradients move the owner value to the point on the wall normal through the
        // face centre, so the shear is a true normal difference on skewed near-wall cells.
        let gu = crate::periodic::velocity_gradients(m, &self.u);
        let mut out = Vec::new();
        for patch in m.mesh.patches().iter().filter(|p| patches.contains(&p.name.as_str())) {
            let mut faces = Vec::with_capacity(patch.len);
            for f in patch.faces() {
                let s = sf[f];
                let area = dot(s, s).sqrt();
                let n = [s[0] / area, s[1] / area, s[2] / area];
                let c = own[f];
                let dn = dot(m.delta[f], n);
                let dt = [
                    m.delta[f][0] - dn * n[0],
                    m.delta[f][1] - dn * n[1],
                    m.delta[f][2] - dn * n[2],
                ];
                let du: V3 = [0, 1, 2].map(|i| self.u[i].cells[c] + dot(gu[i][c], dt) - self.u[i].boundary[f - ni]);
                let pb = self.p.cells[c] + dot(gp[c], m.delta[f]);
                // The whole velocity difference, as the momentum equation's wall flux has it. Its
                // normal part vanishes on a smooth wall (continuity), but on a stair-stepped
                // (castellated) wall it carries the shear of the real, tilted wall: dropping it
                // loses 25 % of the viscous drag of a castellated cylinder.
                // with a wall law the shear comes from the friction velocity (ν_w = u_τ² d / u_t)
                let nuw = self.wall_viscosity(f);
                let mut force = [0, 1, 2].map(|i| pb * s[i] + nuw * du[i] / dn * area);
                // A wall that turns as a rigid body (Ω): the shear stress is ν ∂(u − Ω × r)/∂n
                // (a rigid rotation has no strain), which adds ν A Ω × n to the difference with
                // the face's own velocity above (−ν u_θ/r on a rotating cylinder).
                if let Some(w) = &self.wall_spin {
                    let t = fluidcraft_mesh::geom::cross(w[f - ni], n);
                    (0..3).for_each(|i| force[i] += nuw * area * t[i]);
                }
                faces.push((fc[f], force, [0, 1, 2].map(|i| pb * s[i])));
            }
            out.push((patch.name.clone(), faces));
        }
        out
    }
}

/// The pressure equation's coefficient on the faces: `r_at` interpolated, as HbyA is.
///
/// Not at a [`ops::LOPSIDED`] face, where the interpolated value is that of the crushed cell, a
/// hundredth of what the way between the two centres has: a flux error through the face then took a
/// hundred times the pressure to correct, the whole stack under it kept that pressure, and its
/// gradient threw the core cell above to thousands of m/s. The two cells' shares of the way resist the
/// flow one after the other (each `share/r_at`), which gives the coefficient there.
pub(crate) fn pressure_coefficient(m: &FvMesh, r_at: &[f64]) -> Vec<f64> {
    let mut r_at_f = ops::interpolate(m, r_at);
    let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
    for &f in &m.lopsided {
        let w = m.weight[f];
        r_at_f[f] = 1.0 / ((1.0 - w) / r_at[own[f]] + w / r_at[nb[f]]);
    }
    r_at_f
}

/// What HbyA holds of a body force `b`, `r_at b` in the cells where the pressure stands against it, goes into its
/// flux `flux_hbya` at a [`ops::LOPSIDED`] face as that pressure does: with the coefficient `r_at_f` of the face
/// ([`pressure_coefficient`]) and the force along the way between the centres, made of the two cells' by their
/// shares of it, in place of `r_at b` interpolated. A fluid at rest then sends nothing through the face.
///
/// (The pressure gradient in HbyA is not carried like that, though a uniform one would then pass the face
/// exactly. Its flux and that of the velocity, which is interpolated by the distance to the face, no longer
/// belong together, and what they leave feeds the flow: noise in a closed box round the rear corner of a wing
/// tip grew by 28 % a step, and the force on the wing changed sign every step, 2026-12-25.)
fn body_along_the_way(m: &FvMesh, r_at: &[f64], r_at_f: &[f64], b: &[V3], flux_hbya: &mut [f64]) {
    let (own, nb, sf) = (m.mesh.owner(), m.mesh.neighbour(), m.mesh.face_areas());
    for &f in &m.lopsided {
        let (o, n, w, r) = (own[f], nb[f], m.weight[f], r_at_f[f]);
        let v = 1.0 - w;
        flux_hbya[f] += (r * v - w * r_at[o]) * dot(b[o], sf[f]) + (r * w - v * r_at[n]) * dot(m.from_neighbour(f, b[n]), sf[f]);
    }
}

/// With a body force the pressure is not flat at walls: hydrostatic balance needs
/// ∂p/∂n = b·n. Add that to the extrapolated boundary values of every patch whose pressure is
/// not given, so the pressure gradient in the cells next to them balances the body force (else
/// a stratified fluid at rest starts to move along the walls).
fn buoyant_pressure_boundary(m: &FvMesh, p: &mut ScalarField, body: &[V3], body_b: &[V3]) {
    let ni = m.n_internal();
    let own = m.mesh.owner();
    let sf = m.mesh.face_areas();
    for f in ni..m.mesh.n_faces() {
        if !matches!(p.bc_of(m, f), Bc::ZeroGradient) {
            continue;
        }
        let s = sf[f];
        let ss = dot(s, s);
        if ss <= 0.0 {
            continue;
        }
        // normal part of the owner-to-face vector, times b·n, with b the mean of the cell
        // and face values (exact for a linear body force)
        let b: V3 = [0, 1, 2].map(|i| 0.5 * (body[own[f]][i] + body_b[f - ni][i]));
        let dn_b = dot(m.delta[f], s) * dot(b, s) / ss;
        p.boundary[f - ni] += dn_b;
    }
}

fn v3(p: V3) -> fluidcraft_motion::Vec3 {
    fluidcraft_motion::v3(p[0], p[1], p[2])
}

/// Velocity of a moving-wall patch: the face displacement over the step, or zero.
fn set_wall_velocity(m: &FvMesh, u: &mut [ScalarField; 3], patch: usize, vel: Option<&[V3]>) {
    let ni = m.n_internal();
    for f in m.mesh.patches()[patch].faces() {
        for (i, c) in u.iter_mut().enumerate() {
            c.boundary[f - ni] = vel.map_or(0.0, |v| v[f][i]);
        }
    }
}
