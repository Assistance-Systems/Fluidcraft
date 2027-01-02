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
//! 2. form `HbyA` and the face fluxes it implies, in which each of the two cells beside a face counts by its share of the way between them (`coefficient.rs`);
//! 3. solve the pressure equation ∇·(rAt ∇p) = ∇·(HbyA) (with non-orthogonal correctors);
//! 4. correct the face fluxes (now exactly divergence free) and the cell velocities.
//!
//! The pressure pushes a cell through its faces ([`grad::through_faces`]). A force that the pressure stands against, the weight of warm air or that of a frame that
//! turns, is taken as what it asks the pressure to rise by, and goes the same way (`ways.rs`), so that a fluid at rest stays at rest. What the pressure has on a
//! wall, where nobody gives it, is found from the fluxes beside it (`walls.rs`). What goes on between light fluid and heavy goes by their mass ([`grad::jumps`]).
//!
//! Transient runs ([`Simple::start_transient`], then [`Simple::step`]) add ∂u/∂t (Euler or
//! BDF2) and repeat these outer iterations inside each time step until the step has converged
//! (PIMPLE, or "implicit unsteady" in STAR-CCM+ terms), so large time steps stay stable.

use crate::density::INFLOW_FOLLOWS;
use crate::field::{Bc, ScalarField};
use crate::grad::jumps::{less_steep, slopes_of_pressure, Jumps};
use crate::grad::walls::{leaning_cells, LeaningCells, Side};
use crate::matrix::LduMatrix;
use crate::ops::{self, Convection};
use crate::solve::{self, Controls};
use crate::turbulence::{Inflow, Model, TurbBc, Turbulence, WallTreatment};
use crate::CellConstraint;
use crate::{grad, FvMesh, PatchKind, V3};
use fluidcraft_mesh::geom::{dot, sub};
use std::sync::Arc;

/// One wall face: its centre, the force on it and the pressure's part of that force.
pub type FaceForce = (V3, V3, V3);

// replacing the mesh of a running case (sliding interfaces)
mod remesh;
// outlets: flow splits, backflow, target flows
mod outlet;
pub use outlet::{OutletControls, OutletReport};
// openings with a given pressure: what comes in through them
mod openings;
use openings::Opening;
pub use openings::TOTAL_PRESSURE_RELAX;
// forces that the pressure can hold up, such as the weight of warm and cold air
pub(crate) mod ways;
use ways::Ways;
// how far a steady run goes in an iteration where a force pushes the fluid
mod steady;
pub(crate) use steady::{hold_levels, BUOYANT_RELAX};
// the half of the turbulent stress that the Laplacian leaves out
mod stress;
#[cfg(feature = "gpu")]
pub(crate) use stress::Through;
// what HbyA is made of, for taking it to the faces of cells with few sides
pub(crate) mod parts;
use parts::{Hbya, Parts};
// how a narrow and a wide cell beside each other count in what goes through the face between them
pub(crate) mod coefficient;
use coefficient::{mean_by_mass, mean_by_way, owners_part, without_the_change};
/// Bodies in the flow that hold it back: filters, nets, plants.
mod resistance;
use resistance::{Held, Resistance};
/// A fluid whose density changes, in a box that nothing lets out.
mod sealed;
/// The pressure on walls and symmetry planes.
pub(crate) mod walls;
use walls::{BesideSides, ClosedSides};

/// Boundary condition of a patch for the flow.
#[derive(Clone)]
pub enum FlowBc {
    /// Given velocity as a function of the face centre; zero-gradient pressure.
    Inlet(std::sync::Arc<dyn Fn(V3) -> V3 + Send + Sync>),
    /// No-slip wall moving with the given velocity (zero for a fixed wall).
    Wall(V3),
    /// Given pressure (over ρ, m²/s²) where the fluid goes out, with zero-gradient velocity. Where it comes back in, that is
    /// the total pressure, as for [`FlowBc::TotalPressure`], and it comes in straight through the face.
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
    /// Total-pressure (stagnation) inlet: the pressure on a face is the total pressure p0 (over ρ,
    /// m²/s²) less the dynamic pressure of what comes in through it: the flow takes the speed the
    /// pressure difference drives. The fluid comes in straight through the face, or along the direction given
    /// ([`Simple::set_inflow_direction`]). The pressure follows the flow with under-relaxation
    /// ([`TOTAL_PRESSURE_RELAX`]) from one iteration to the next.
    TotalPressure(f64),
    /// A flow-split outlet: zero gradient for velocity and pressure, and one more speed out over the whole patch, the one
    /// with which it takes this fraction of the mass that has to leave: what the other boundaries and the sources bring in,
    /// less what is stored where the density changes ([`Simple::split_outflows`]). What comes back in through it was at rest outside.
    Outflow(f64),
}

/// How long the surplus of the face fluxes lasts in a run in time where the mesh is good, as a share of the time the
/// flow takes through a cell (see [`Simple::old_share`]).
const SURPLUS_LIFE: f64 = 0.05;

/// The mismatch of a cell's pressure gradient and divergence ([`FvMesh::mismatch`]) from which on the surplus lasts for all of
/// that time.
const MISMATCHED: f64 = 0.3;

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
}

impl Default for Settings {
    fn default() -> Self {
        Settings { nu: 1e-3, alpha_u: 0.8, alpha_p: 1.0, non_orth_correctors: 1, convection: Convection::LinearUpwind, fresh_boundary: true }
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
    /// The owner's share in what comes over every inner face, where a layer goes over a sharp edge through some of them ([`grad::edges::Edges::senders`]); else empty.
    senders: Vec<f64>,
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
    /// The patches with a given pressure ([`FlowBc::Outlet`], [`FlowBc::TotalPressure`]) and what it is ([`openings`]).
    openings: Vec<Opening>,
    /// Limit the convection gradient (Barth–Jespersen) even on a good mesh: set for the first
    /// iterations of a steady run, while the flow settles from its starting field. It is for the
    /// schemes that take the velocity out of a cell with the cell's slope (linear upwind, hybrid).
    /// Those that weigh the slope hold it back themselves ([`ops::velocity_shares`]).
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
    /// What the bodies that hold the flow back make the pressure rise by over every face, as far as the pressure has come to it
    /// ([`resistance`]): nothing at the start of a run. `None` for all of what the fluxes give.
    pub(crate) resisted: Option<Vec<f64>>,
    /// What the pressure on every face of the boundary has over the value from the cell beside ([`walls`]); zero where it is given.
    pub(crate) walls: Vec<f64>,
    /// The closed sides of the cells, made when they are asked for first, and again when the mesh has changed.
    closed_sides: Option<ClosedSides>,
    /// Boundary values that follow time (a case table: Given as, Table (time); a function of the
    /// time); empty unless the case gives some. Each time step sets them for its end time.
    timed: TimedValues,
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
    /// How the walls that move went in the step before, by the places of their faces on the boundary.
    walls: Vec<(usize, V3)>,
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
    pub fn new(mut m: FvMesh, bcs: &[(&str, FlowBc)], settings: Settings) -> Result<Simple, String> {
        let mut u = [0, 1, 2].map(|i| ScalarField::carried(&m, ["Ux", "Uy", "Uz"][i], 0.0, Bc::Fixed));
        let mut p = ScalarField::uniform(&m, "p", 0.0, Bc::ZeroGradient);
        let mut pressure_fixed = false;
        let mut kinds = vec![TurbBc::Empty; m.mesh.patches().len()];
        let mut moving_walls = Vec::new();
        let mut openings = Vec::new();
        let mut outlets = OutletControls::default();
        let ni = m.n_internal();
        let mut no_flux = vec![false; m.mesh.n_faces() - ni];
        let walls = vec![0.0; m.mesh.n_faces() - ni];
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
                    for c in u.iter_mut() {
                        c.bcs[k] = Bc::ZeroGradient;
                    }
                    outlets.outflows.push(outlet::Split { patch: k, split });
                }
                FlowBc::Outlet(pv) => {
                    openings.push(Opening::new(k, pv));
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
                    openings.push(Opening::new(k, p0));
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
        let sides = m.mesh.patches().iter().zip(&kinds).map(|(p, kind)| match kind {
            TurbBc::Wall => Side::Wall,
            TurbBc::Empty => Side::Empty,
            _ if p.faces().next().is_some_and(|f| no_flux[f - ni]) => Side::Closed,
            _ => Side::Open,
        });
        let sides = sides.collect();
        m.tell_sides(sides);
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
            senders: vec![],
            motion: None,
            moving_walls,
            openings,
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
            resisted: None,
            walls,
            closed_sides: None,
            timed: TimedValues::default(),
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
        let names = |ks: &[usize]| -> String { ks.iter().map(|&k| self.m.mesh.patches()[k].name.clone()).collect::<Vec<_>>().join(", ") };
        // a compressible gas (the pressure-based all-Mach solver) is on the device with its temperature, and what it does not have is named below
        let gas = self.density.as_ref().is_some_and(|d| d.compressible.is_some());
        no(!self.moving_walls.is_empty(), &format!("FlowBc::MovingWall (patch {})", names(&self.moving_walls)));
        let total_pressure: Vec<usize> = self.openings.iter().map(|o| o.patch).filter(|k| !self.outlets.pressure_outlets.contains(k)).collect();
        no(!total_pressure.is_empty(), &format!("FlowBc::TotalPressure (patch {})", names(&total_pressure)));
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
            let given = |inlet: bool| {
                let at = move |b: &usize| (sc.field.bcs[self.m.face_patch[*b]] == Bc::Fixed) == inlet;
                sc.backflow.iter().enumerate().filter(|(_, v)| v.is_some()).map(|(b, _)| b).filter(at)
            };
            no(given(false).next().is_some(), "a temperature given for what comes in through an outlet");
            no(given(true).any(|b| self.flux[self.m.n_internal() + b] > 0.0), "an inlet that lets the gas out in places");
            no(sc.cell_source.is_some() || sc.zone_source.is_some() || sc.linear_source.is_some() || sc.solved_elsewhere || sc.first_order_time, "a temperature source set from outside, or a temperature that steps in time by Euler's formula");
        }
        v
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
        if source.resists() && self.resisted.is_none() {
            self.resisted = Some(vec![0.0; self.m.mesh.n_faces()]);
        }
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
    /// Where nothing moves the fluid but openings with different pressures, it is the flow from the one to the other, with the
    /// speed that they give it and the pressure that goes with that (`openings.rs`). Returns whether that was so.
    ///
    /// The cells of a crushed stack keep the wall's velocity ([`Simple::rest_crushed_cells`]).
    #[allow(clippy::needless_range_loop)]
    pub fn potential_start(&mut self) -> bool {
        let crushed = self.rest_crushed_cells();
        let draught = self.draught();
        let m = &self.m;
        let n = m.mesh.n_cells();
        let flux0 = self.flux.clone();
        let div = ops::divergence(m, &flux0);
        let ones = ops::interpolate(m, &vec![1.0; n]);
        let mut phi = self.p.clone();
        phi.cells.iter_mut().for_each(|v| *v = 0.0);
        phi.boundary.iter_mut().for_each(|v| *v = 0.0);
        for (f, p) in draught.iter().flatten() {
            phi.boundary[f - m.n_internal()] = *p;
        }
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
        if let Some(outside) = &draught {
            self.draw(outside);
            self.u.iter_mut().for_each(|u| u.update_boundary(&self.m, None));
        }
        draught.is_some()
    }

    /// Start the cells of every stack crushed against a no-slip wall ([`ops::LOPSIDED`]) at the wall's
    /// velocity, as the bottom of the boundary layer they are in, and recompute the fluxes; the cells,
    /// each with the wall's boundary face. They are so thin that the part of the starting flow that
    /// points through a curved wall there, a hundredth of its speed, took 1000 m²/s² of pressure to stop
    /// in the first iteration, and that threw the cells above to hundreds of m/s. The turbulence near the
    /// walls starts as in a boundary layer then too ([`Turbulence::start_near_walls`]).
    pub fn rest_crushed_cells(&mut self) -> Vec<(usize, usize)> {
        let crushed = self.crushed_cells();
        if !crushed.is_empty() {
            for &(c, b) in &crushed {
                self.u.iter_mut().for_each(|u| u.cells[c] = u.boundary[b]);
            }
            self.update_flux_from_u();
            if let Some(t) = self.turbulence.as_mut() {
                t.start_near_walls();
            }
        }
        crushed
    }

    /// The cells between a no-slip wall and a lopsided face ([`FvMesh::crushed`]), each with the boundary
    /// face (index face − internal faces) of the wall under it.
    fn crushed_cells(&self) -> Vec<(usize, usize)> {
        let on_wall = |c: &&crate::CrushedCell| self.kinds[self.m.face_patch[c.under]] == TurbBc::Wall;
        self.m.crushed().cells.iter().filter(on_wall).map(|c| (c.cell, c.under)).collect()
    }

    fn update_flux_from_u(&mut self) {
        for c in self.u.iter_mut() {
            c.update_boundary(&self.m, None);
        }
        let v: Vec<Vec<f64>> = (0..3).map(|i| self.u[i].cells.clone()).collect();
        self.see_who_sends();
        self.flux = self.face_flux(&v);
        // (the first iteration after a velocity was set would carry nothing along otherwise)
        if let Some(d) = self.density.as_mut() {
            d.reset_mass_flux(&self.flux);
        }
    }

    /// See with the latest velocity from which side the stream comes over every sharp edge.
    pub(crate) fn see_who_sends(&mut self) {
        let mesh = self.motion.as_ref().map(|mm| &mm.mesh_flux);
        let sweeps = mesh.into_iter().chain(&self.frame_flux).cloned().reduce(|a, b| a.iter().zip(&b).map(|(a, b)| a + b).collect());
        self.senders = self.m.edges().map_or(vec![], |e| e.senders(&self.m, &self.u, sweeps.as_deref()));
    }

    /// Fluxes S_f · v_f of a cell vector field, using the velocity boundary values on fixed
    /// patches and the owner value (shifted like the velocity's extrapolation) elsewhere.
    /// Face values are interpolated with a gradient correction, so they are exact for linear
    /// fields even where the face centre is off the line between the two cell centres
    /// (skewed faces, e.g. on triangles).
    ///
    /// For its slopes the field has on every face of the boundary what the velocity has there over the cell. That is not the velocity
    /// on a wall itself: a wall that is pushed along had another speed when the old velocities were those of the fluid.
    fn face_flux(&self, v: &[Vec<f64>]) -> Vec<f64> {
        self.face_flux_with(v, None, None)
    }

    /// [`Simple::face_flux`] of HbyA, the velocity without the push of the pressure, with what it is made of.
    ///
    /// Without the pressure's push HbyA has the pressure's gradient in it instead, and a pressure that goes up and down from
    /// cell to cell is all in its slopes. On cells with six faces or more these do good: on the line between two centres
    /// they add the curvature, and the pressure smooths the flow the less for it. A tetrahedron or a prism has its
    /// centre far off the lines through its faces' middles, and there HbyA's own slopes hand the ups and downs of the pressure on
    /// from cell to cell and make them grow with every iteration. So on the faces of cells with fewer than six faces each part of HbyA
    /// goes with slopes that have none of it ([`Parts::slopes`]).
    ///
    /// So it does on the sides of the thin cells in a layer that bends (`grad::layers`). The centres beside such a cell are off its plane by
    /// many of its thicknesses: what the pressure changes across the layers makes slopes along them, one way in one iteration and the
    /// other way in the next. Two narrow cells at the front edge of a wing swapped their shares of what the wide cell beside them
    /// sends out, by 6 m/s in every iteration, for as long as the run went on. All slopes are made along the layer in these cells, and through
    /// their sides the way goes along it too. Where such a layer goes over a sharp edge each cell sends out and takes in by its own velocity (`grad::edges`).
    ///
    /// A velocity (no `hbya`) has its own slopes everywhere. On those faces they are held, as those of the parts are, in cells that overreach beside a much
    /// thinner one ([`FvMesh::kept_slopes`]).
    ///
    /// Beside a jump of the density both go without their slopes in a run in time ([`Jumps::steepness`]).
    ///
    /// `latest` is the velocity before the iteration, for one of a time level before: that of a wall then is taken to
    /// be as much less as that of the fluid beside it, and what the momentum equation has just made of it moves with the pressure from
    /// iteration to iteration.
    fn face_flux_with(&self, v: &[Vec<f64>], hbya: Option<&Hbya>, latest: Option<&[Vec<f64>; 3]>) -> Vec<f64> {
        let m = &self.m;
        let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
        let sf = m.mesh.face_areas();
        let fc = m.mesh.face_centres();
        let cc = m.mesh.cell_centres();
        let ni = m.n_internal();
        let mut comps: Vec<ScalarField> = (0..3)
            .map(|i| {
                let mut s = self.u[i].clone();
                for f in ni..m.mesh.n_faces() {
                    if !matches!(s.bc_of(m, f), Bc::Empty) {
                        let along = hbya.map_or(0.0, |h| h.across[f - ni] * sf[f][i]);
                        let now = latest.filter(|_| matches!(s.bc_of(m, f), Bc::Fixed)).map_or(&self.u[i].cells, |latest| &latest[i]);
                        s.boundary[f - ni] += v[i][own[f]] - now[own[f]] + along;
                    }
                }
                s.cells = v[i].clone();
                s
            })
            .collect();
        let mut grads = crate::periodic::component_gradients(m, &comps, self.dims);
        self.beside_walls(&comps, &mut grads);
        for (g, change) in grads.iter_mut().zip(hbya.iter().flat_map(|h| &h.evened)) {
            g.iter_mut().zip(change).for_each(|(g, d)| *g = [g[0] + d[0], g[1] + d[1], g[2] + d[2]]);
        }
        let parts = hbya.and_then(|h| h.parts.as_ref());
        let apart = m.has_few_sided_cells() || m.bent_layers().is_some();
        let mut held = (apart && (parts.is_some() || m.kept_slopes().is_some())).then(|| {
            let mut g = grads.clone();
            crate::periodic::slopes_to_faces(m, &comps, &mut g, self.dims, true);
            match parts {
                Some(p) => p.slopes(g, self.dims),
                None => g,
            }
        });
        crate::periodic::slopes_to_faces(m, &comps, &mut grads, self.dims, false);
        if let Some(steepness) = self.jumps().and_then(|j| j.steepness(m)) {
            grads.iter_mut().chain(held.iter_mut().flatten()).for_each(|g| *g = less_steep(g, &steepness));
        }
        // (the rest of HbyA, with its share of the slopes)
        let rest: Option<Vec<Vec<f64>>> = hbya.and_then(|h| h.held).map(|h| {
            let less = |v: f64, c: usize, i: usize| v - h.share[c] * h.velocity[c][i];
            for g in grads.iter_mut().take(self.dims) {
                g.iter_mut().zip(&h.share).for_each(|(g, s)| *g = g.map(|g| (1.0 - s) * g));
            }
            for (i, s) in comps.iter_mut().enumerate().take(self.dims) {
                for (b, &c) in own[ni..].iter().enumerate() {
                    if !matches!(s.bc_of(m, ni + b), Bc::Fixed | Bc::Empty) {
                        s.boundary[b] = less(s.cells[c], c, i) + (1.0 - h.share[c]) * (s.boundary[b] - s.cells[c]);
                    }
                }
            }
            v.iter().enumerate().map(|(i, v)| v.iter().enumerate().map(|(c, v)| less(*v, c, i)).collect()).collect()
        });
        let v = rest.as_deref().unwrap_or(v);
        let (no_flux, edges) = (&self.no_flux, m.edges());
        let (u0, dims) = (&self.u[0], self.dims);
        // (the flow through a side that takes a share of it all goes out as the velocity there says: no pressure pushes it through)
        let split: Vec<bool> = (0..m.mesh.patches().len()).map(|k| self.outlets.outflows.iter().any(|s| s.patch == k)).collect();
        crate::team::map(m.mesh.n_faces(), crate::par::MIN_LEN, |f| {
            let vf: V3 = if f < ni {
                let (p, n) = (own[f], nb[f]);
                let grads = match &held {
                    Some(g) if m.goes_by_parts(f, p) || m.goes_by_parts(f, n) => g,
                    _ => &grads,
                };
                let w = m.share_of_way(f);
                if m.mesh.coupled_face(f).is_some() {
                    // a periodic or interface face: the neighbour's value, extrapolated to
                    // the face as it sees it, turned into the owner's frame
                    return dot(crate::periodic::face_vector(m, f, v, grads, dims), sf[f]);
                }
                let (xp, xn) = (m.way(f, p, sub(fc[f], cc[p])), m.way(f, n, sub(fc[f], cc[n])));
                let (mut vp, mut vn) = ([0.0; 3], [0.0; 3]);
                for i in 0..dims {
                    (vp[i], vn[i]) = (v[i][p] + dot(grads[i][p], xp), v[i][n] + dot(grads[i][n], xn));
                }
                if edges.is_some_and(|e| e.goes_over(f)) {
                    return self.senders[f] * dot(vp, sf[f]) + (1.0 - self.senders[f]) * dot(vn, sf[f]);
                }
                std::array::from_fn(|i| w * vp[i] + (1.0 - w) * vn[i])
            } else {
                if no_flux[f - ni] {
                    return 0.0;
                }
                match u0.bc_of(m, f) {
                    Bc::Empty => return 0.0,
                    _ if split[m.face_patch[f - ni]] => [0, 1, 2].map(|i| self.u[i].boundary[f - ni]),
                    Bc::Fixed => [0, 1, 2].map(|i| self.u[i].boundary[f - ni]),
                    _ => [comps[0].boundary[f - ni], comps[1].boundary[f - ni], comps[2].boundary[f - ni]],
                }
            };
            dot(vf, sf[f])
        })
    }

    /// The cells on the no-slip walls whose slopes the walls must not make too steep ([`grad::walls`]): those whose sides lean over the wall, and
    /// all of them where the scheme takes the velocity to a cell's faces with its slope alone.
    pub(crate) fn leaning(&self) -> std::sync::Arc<LeaningCells> {
        leaning_cells(&self.m, self.m.sides(), grad::extrapolates(self.settings.convection))
    }

    /// Correct the slopes `g` of the velocity `u`, made for taking it to the faces, in the cells beside no-slip walls ([`Simple::leaning`]).
    fn beside_walls(&self, u: &[ScalarField], g: &mut [Vec<V3>]) {
        self.leaning().correct(u, g);
    }

    /// What the pressure leaves of the forces that it can hold up (`ways`), in the cells: its gradient there less what they ask
    /// of it. This is what moves the fluid. It goes through the faces ([`grad::through_faces`]), so that what the
    /// pressure does to one cell it takes from the next.
    pub(crate) fn net_gradient(&self, ways: Option<&Ways>) -> Vec<V3> {
        let m = &self.m;
        let mut rise = grad::rises(m, &self.p);
        if let Some(w) = ways {
            w.take_off_rises(&mut rise);
        }
        let jumps = self.jumps();
        let slope = slopes_of_pressure(m, walls::not_given(&self.p), &rise, &self.walls, jumps);
        let slope = grad::held_to_rises(m, &self.p, |c, f| jumps.map_or(rise[f], |j| j.most(m, c, f, rise[f])), slope);
        let mut push = grad::through_faces_of(m, &self.p, &rise, &slope, jumps);
        if let Some(edges) = m.edges() {
            edges.push_beside(m, &self.p, &rise, &slope, jumps, &self.senders, &mut push);
        }
        push
    }

    /// The densities of the cells, where what goes on between two of them has to go by these ([`jumps_of`]).
    fn jumps(&self) -> Option<Jumps<'_>> {
        jumps_of(&self.density, &self.transient)
    }

    /// The slopes of the pressure `p` in the cells, which holds up the forces `ways`: as the cells feel them where the density jumps in a run in time.
    fn pressure_slopes(&self, p: &ScalarField, ways: Option<&Ways>) -> Vec<V3> {
        let m = &self.m;
        let Some(jumps) = self.jumps().filter(|j| j.by_mass) else { return grad::least_squares(m, p) };
        let mut rise = grad::rises(m, p);
        if let Some(w) = ways {
            w.take_off_rises(&mut rise);
        }
        let mut slope = slopes_of_pressure(m, walls::not_given(p), &rise, &self.walls, Some(jumps));
        if let Some(w) = ways {
            w.put_on_slopes(&mut slope);
        }
        slope
    }

    /// The forces that the pressure can hold up ([`ways`]): the weight of fluid that is lighter or heavier than the
    /// rest, and the sources' that act through the faces ([`crate::sources::MomentumSource::face_force`]).
    /// None without any.
    fn ways(&self) -> Option<Ways> {
        self.held_up().map(|rise| Ways::new(&self.m, &self.p, rise))
    }

    /// What the parts of the sources' forces that the pressure stands against ([`crate::sources::MomentumSource::balanced_force`]) make it rise by over
    /// every face, per unit volume over the reference density. None without any.
    fn balanced_rises(&self) -> Option<Vec<f64>> {
        let m = &self.m;
        let ctx = crate::sources::SourceContext { mesh: m, u: &self.u, flux: &self.flux, nu: self.settings.nu, time: None };
        let mut all: Option<Vec<f64>> = None;
        for mut force in self.sources.iter().filter_map(|s| s.balanced_force(&ctx)) {
            if let Some(d) = &self.density {
                force.cells.iter_mut().zip(&d.cells).for_each(|(f, r)| *f = f.map(|x| r * x));
                force.boundary.iter_mut().zip(&d.boundary).for_each(|(f, r)| *f = f.map(|x| r * x));
            }
            let rises = ways::rises_inside(m, &force);
            match all.as_mut() {
                Some(a) => a.iter_mut().zip(&rises).for_each(|(a, r)| *a += r),
                None => all = Some(rises),
            }
        }
        all
    }

    /// What the forces of [`Simple::ways`] make the pressure rise by over every face.
    fn held_up(&self) -> Option<Vec<f64>> {
        let m = &self.m;
        let mut all: Option<Vec<f64>> = None;
        let mut add = |rise: Vec<f64>| match all.as_mut() {
            Some(a) => a.iter_mut().zip(&rise).for_each(|(a, r)| *a += r),
            None => all = Some(rise),
        };
        if let Some(b) = &self.buoyancy {
            add(ways::rises(m, &b.force(&self.scalars, m.n_cells()), Some(&b.boundary_force(&self.scalars, m)), |f| ways::even_share(m.weight[f])));
        }
        if let Some((cells, boundary)) = self.density.as_ref().and_then(|d| d.body_force()) {
            add(ways::rises(m, &cells, Some(&boundary), |f| ways::even_share(m.weight[f])));
        }
        if !self.sources.is_empty() {
            let ctx = crate::sources::SourceContext { mesh: m, u: &self.u, flux: &self.flux, nu: self.settings.nu, time: None };
            if let Some(cells) = crate::sources::face_force(&self.sources, &ctx) {
                add(ways::rises(m, &cells, None, |f| ways::own_share(m.weight[f])));
            }
            self.balanced_rises().into_iter().for_each(&mut add);
        }
        all
    }

    /// One SIMPLEC outer iteration.
    pub fn iterate(&mut self) -> Residuals {
        // a frozen flow keeps its velocity, pressure and fluxes: only what rides on it is solved
        if self.freeze.flow {
            let frozen: Option<Vec<bool>> = self.constraint.as_ref().map(|k| k.frozen().to_vec());
            return self.transport([0.0; 3], 0.0, frozen);
        }
        // (the first round of a step: the density is that of the step before)
        self.keep_the_mass();
        let inflows = self.breathe();
        self.adjust_outlet_targets();
        let mut src = self.prepare_sources();
        self.see_who_sends();
        if let (Some(terms), Some(rises)) = (src.as_mut(), self.balanced_rises()) {
            // these forces are whole in the cells: what the cells get of them once more, through the faces, goes off again (per unit mass, as they are)
            let through = ways::in_cells(&self.m, &self.p, &rises);
            let density = |c: usize| self.density.as_ref().map_or(1.0, |d| d.cells[c]);
            for (i, (su, _)) in terms.iter_mut().enumerate() {
                su.iter_mut().zip(&through).enumerate().for_each(|(c, (s, t))| *s -= t[i] / density(c));
            }
        }
        // a non-Newtonian viscosity follows the latest velocity
        if let Some(v) = self.laminar_viscosity.as_mut() {
            v.update(&self.m, &self.u, self.wall_spin.as_deref());
        }
        // properties that follow the latest temperature and composition
        if let Some(mut p) = self.properties.take() {
            p.update(self);
            self.properties = Some(p);
        }
        // the bodies that hold the flow back act through the faces with the weight and the like (`resistance`)
        let resistance = Resistance::of(self);
        if let (None, Some(met)) = (&resistance, self.resisted.as_mut()) {
            met.fill(0.0);
        }
        let held_up = self.held_up();
        self.push_on_given_sides();
        let before = self.beside_closed_sides();
        let st = self.settings;
        let m = &self.m;
        let jumps = jumps_of(&self.density, &self.transient);
        // beside a jump of the density the velocity goes to the faces without its slopes
        let steepness = jumps.and_then(|j| j.steepness(m));
        let less = |g: &[V3]| steepness.as_ref().map(|s| less_steep(g, s));
        let with = |more: Option<&[f64]>| match (&held_up, more) {
            (Some(a), Some(b)) => Some(a.iter().zip(b).map(|(a, b)| a + b).collect::<Vec<f64>>()),
            (a, b) => a.clone().or(b.map(|b| b.to_vec())),
        };
        // what they make the pressure fall by with the latest fluxes, and how much of that the pressure has come to
        let resists = resistance.as_ref().map(|r| r.rises(m, &r.flux, None));
        let resisted = resists.as_ref().map(|all| self.resisted.clone().unwrap_or_else(|| all.clone()));
        let ways = with(resisted.as_deref()).map(|rise| Ways::new(m, &self.p, rise));
        if ways.is_some() {
            // the weight follows the temperature, which has changed since the pressure's values on the walls were set
            let g = self.pressure_slopes(&self.p, ways.as_ref());
            pressure_on_boundary(m, &mut self.p, &g, ways.as_ref(), &self.walls, jumps);
        }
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
        let nut_f = self.eddy_viscosity_on_faces(&nu_f);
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

        // 1. Momentum predictor. The forces that the pressure can hold up are no part of its source: they go
        // with the pressure gradient, of which they leave little.
        // the turbulent stress beyond the eddy viscosity, if any: the quadratic constitutive
        // relation's (QCR), a Reynolds stress model's
        let qcr = self.turbulence.as_ref().and_then(|t| t.stress_force(m, &self.u, &self.kinds, self.density.as_ref().map(|d| d.cells.as_slice()), st.nu));
        let gp = self.net_gradient(ways.as_ref());
        // The relaxation puts 1 − α_u of the latest velocity into HbyA. A run in time carries it on the faces with the
        // latest fluxes, as it does the old velocities below (Majumdar 1988): this is what the fluxes have over
        // the interpolated velocity. In a body that resists the flow all of the momentum goes that way ([`resistance`]).
        let keeps = if self.transient.is_some() { 1.0 - st.alpha_u } else { 0.0 };
        let latest_u = [0, 1, 2].map(|i| self.u[i].cells.clone());
        let over: Option<Vec<f64>> = (keeps > 0.0 || resistance.is_some()).then(|| {
            let fu = self.face_flux(&latest_u);
            let flux = resistance.as_ref().map_or(&self.flux, |r| &r.flux);
            (0..m.n_internal()).map(|f| flux[f] - fu[f]).collect()
        });
        // variable density: momentum is carried by the mass flux, and its continuity error is
        // taken out (see crate::density)
        let conv_flux = self.carrying_flux();
        let time = self.transient.as_ref().map(|t| (t.dt, t.scheme));
        let cont_err = self.density.as_ref().map(|d| d.continuity_error(m, &conv_flux, time, true));
        // the mixture model's drift stress, per unit ρ_ref (crate::mixture)
        let drift = self.mixture.as_ref().map(|x| x.drift_stress(m, &self.scalars));
        // a steady run goes no further in an iteration than what pushes the fluid takes it across its cell
        let hold = self.hold(&gp, src.as_ref());
        // what each component's equation keeps of the latest velocity, as a part of its diagonal
        let mut kept: Vec<Vec<f64>> = Vec::with_capacity(3);
        let mut friction = self.no_friction();
        let mut res_u = [0.0; 3];
        let mut mats: Vec<LduMatrix> = Vec::with_capacity(3);
        // a compressible gas: the viscous force that the dilatation adds (crate::allmach)
        let dilatation = if self.density.as_ref().is_some_and(|d| d.compressible.is_some()) { self.dilatation_stress(&self.velocity_gradients()) } else { None };
        // all three gradients in one pass, unless rotational periodic faces turn the velocities:
        // there a component's gradient reads the others, which this loop solves one by one
        let turns = m.mesh.coupled().is_some_and(|c| c.rotates());
        let mut gus = if turns { Default::default() } else { crate::periodic::velocity_gradients(m, &self.u) };
        // the half of the turbulent stress that the Laplacian leaves out
        let transposed = nut_f.map(|nut| if turns { self.transposed_stress(&nut, &crate::periodic::velocity_gradients(m, &self.u)) } else { self.transposed_stress(&nut, &gus) });
        let leaning = self.leaning();
        let mut to_faces = if leaning.is_empty() || turns { None } else { Some(gus.clone()) };
        if let Some(g) = to_faces.as_mut() {
            leaning.correct(&self.u, g);
        }
        if !turns {
            // (the slopes that take the velocity to the faces, see `grad::walls`)
            for i in 0..3 {
                let g = to_faces.as_ref().map_or(&gus[i], |g| &g[i]);
                self.u[i].update_boundary(m, Some(less(g).as_ref().unwrap_or(g)));
            }
        }
        // the slopes of the latest velocity, with which what an iteration keeps of it goes to the faces (`Parts`)
        let latest = (m.has_few_sided_cells() || m.bent_layers().is_some()).then(|| {
            let mut g = match &to_faces {
                Some(g) => g.clone(),
                None if turns => {
                    let mut g = crate::periodic::velocity_gradients(m, &self.u);
                    leaning.correct(&self.u, &mut g);
                    g
                }
                None => gus.clone(),
            };
            crate::periodic::slopes_to_faces(m, &self.u, &mut g, self.dims, true);
            g
        });
        // a scheme that weighs the slopes against the change from cell to cell weighs the whole velocity, not each component by itself
        let shares = self.weighs_the_velocity().then(|| {
            let turned = turns.then(|| {
                let mut g = crate::periodic::velocity_gradients(m, &self.u);
                leaning.correct(&self.u, &mut g);
                g
            });
            // (none of them held back first: the scheme never goes beyond the value half way to the next cell, and holds the slopes back itself. Held back twice, 40 to
            // 80 cells of a mesh round a turned cross went up and down by more than 0.5 m/s in every iteration, in a wind of 30 m/s)
            let mut g = turned.as_ref().or(to_faces.as_ref()).unwrap_or(&gus).clone();
            crate::periodic::slopes_to_faces(m, &self.u, &mut g, self.dims, false);
            ops::velocity_shares(m, &conv_flux, &self.u, &g[..self.dims], st.convection)
        });
        // what comes over a sharp edge and passes the corner of the cells behind it
        let passing = m.edges().map(|e| (e, e.passing(m, &conv_flux, &self.u)));
        for i in 0..3 {
            let gu = if turns { crate::periodic::velocity_gradient(m, &self.u, i) } else { std::mem::take(&mut gus[i]) };
            if turns && !leaning.is_empty() {
                let mut g = crate::periodic::velocity_gradients(m, &self.u);
                leaning.correct(&self.u, &mut g);
                to_faces = Some(g);
            }
            let gf = to_faces.as_ref().map_or(&gu, |g| &g[i]);
            if turns {
                self.u[i].update_boundary(m, Some(less(gf).as_ref().unwrap_or(gf)));
            }
            // a component that is not solved (the third on a 2D mesh) needs no equation
            if i >= self.dims {
                continue;
            }
            // the convected face values use a cell-limited gradient: no new extrema on skewed
            // or stretched cells (prism layers); diffusion keeps the full gradient
            // detached-eddy simulation blends central and upwind with the model's weights
            let blend = self.turbulence.as_ref().and_then(|t| t.model.convection_blend()).filter(|_| st.convection == Convection::Hybrid);
            let gl = (blend.is_some() || shares.is_none()).then(|| crate::periodic::convected_gradient(m, &self.u, i, gf, st.convection, self.limit_convection));
            let gl = gl.as_deref().unwrap_or(&[]);
            let mut a = match (blend, &shares) {
                (Some(sigma), _) => ops::convection_hybrid(m, &conv_flux, &self.u[i], gl, sigma),
                (None, Some(shares)) => ops::convection_by_shares(m, &conv_flux, &self.u[i], shares),
                (None, None) => ops::convection(m, &conv_flux, &self.u[i], st.convection, Some(gl)),
            };
            if let Some((edges, passing)) = &passing {
                let beyond = |f: usize, up: usize| match (blend, &shares) {
                    (Some(sigma), _) => ops::beyond_upwind_hybrid(m, &self.u[i], gl, sigma, f, up),
                    (None, Some(shares)) => shares[f] * ops::linear_less_upwind(m, &self.u[i], f, up),
                    (None, None) => ops::beyond_upwind(m, &conv_flux, &self.u[i], st.convection, Some(gl), f, up),
                };
                edges.let_pass(m, &conv_flux, &self.u[i], i, passing, beyond, &mut a.source);
            }
            let mut rubs = ops::laplacian(m, &nu_f, &self.u[i], Some(&gu));
            a.add(&rubs);
            if turns {
                crate::periodic::turn_explicit(m, &self.u, i, &mut rubs, &conv_flux, &nu_f, crate::periodic::Carried::Upwind);
            }
            self.friction_of(i, &rubs, &mut friction);
            // what comes in through an opening brings its own velocity, not that of the fluid behind the face
            for (f, v) in inflows.iter().filter(|x| conv_flux[x.0] < 0.0) {
                a.source[m.mesh.owner()[*f]] -= conv_flux[*f] * (v[i] - self.u[i].boundary[f - m.n_internal()]);
            }
            if let Some(st) = &dilatation {
                for c in 0..n {
                    a.source[c] += vol[c] * st[c][i];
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
            if let Some(t) = &transposed {
                for (s, t) in a.source.iter_mut().zip(t) {
                    *s += t[i];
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
            kept.push(a.relax_held(m, &self.u[i].cells, st.alpha_u, hold.as_deref()));
            if let Some(r) = &resistance {
                r.hold(m, i, &mut a.diag, &mut a.source);
            }
            let carried = match (blend, &shares) {
                (None, Some(shares)) => crate::periodic::Carried::Shares(shares),
                _ => crate::periodic::Carried::Scheme { scheme: st.convection, blend, limit: self.limit_convection, to_faces: to_faces.as_ref() },
            };
            crate::periodic::turn_explicit(m, &self.u, i, &mut a, &conv_flux, &nu_f, carried);
            if i < self.dims {
                let mut b = a.clone();
                crate::periodic::turn_matrix(m, &self.u, i, &mut b);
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
            crate::periodic::turn_neighbours(m, &self.u, i, a, &mut h);
            for c in 0..n {
                hbya[i][c] = (h[c] + (most[c] - a.diag[c]) * x[c]) / most[c] - (r_a[c] - r_at[c]) * gp[c][i];
            }
        }
        // the pressure equation's coefficient on the faces, which the forces there take too, and how much of it is the owner's
        let by_mass = jumps.filter(|j| j.by_mass).map(|j| j.density);
        let by_way = mean_by_way(m, &r_at);
        let owners = owners_part(m, &r_at, &by_way);
        let mut r_at_f = match by_mass {
            Some(density) => mean_by_mass(m, &r_at, density),
            None => by_way.clone(),
        };
        // Boundary values of the new velocity, extrapolated with its gradient: the outlet fluxes
        // below shift HbyA by the same amount, which keeps them exact for linear fields.
        let mut gs = crate::periodic::velocity_gradients(m, &self.u);
        self.beside_walls(&self.u, &mut gs);
        for (i, g) in gs.iter().enumerate().take(self.dims) {
            self.u[i].update_boundary(m, Some(less(g).as_ref().unwrap_or(g)));
        }
        let inertia = self.inertia();
        let held = resistance.as_ref().map(|r| r.held(m, &most, keeps, inertia.as_deref()));
        let parts = latest.map(|latest| {
            crate::periodic::slopes_to_faces(m, &self.u, &mut gs, self.dims, true);
            // what comes in from outside brings its own velocity, as what comes from the neighbours does
            let mut brought = h1.clone();
            for f in m.n_internal()..m.mesh.n_faces() {
                brought[own[f]] += (-conv_flux[f]).max(0.0);
            }
            let mirrors = m.beside_mirrors();
            let share = |i: usize, c: usize| {
                let held = held.as_ref().map_or(0.0, |h| h.share[c]);
                let resists = most[c] * (1.0 - held) - kept[i][c] - inertia.as_ref().map_or(0.0, |t| t[c]) - brought[c];
                let apart = if mirrors.is_some_and(|b| b[c]) { parts::with_its_own(kept[i][c] / mats[i].diag[c]) } else { 0.0 };
                let (kept, resists) = (kept[i][c] / most[c], (resists / most[c]).max(0.0));
                [(1.0 - apart) * kept, resists + apart * kept, held]
            };
            let shares = (0..self.dims).map(|i| crate::team::map(n, crate::par::MIN_LEN, |c| share(i, c))).collect();
            Parts { given: std::mem::take(&mut gs), latest, shares }
        });
        let empty = self.u[0].bcs.iter().map(|b| *b == Bc::Empty).collect();
        let evened = match by_mass {
            // (what one and the same push gives both cells is r g, with r ρ the same in them)
            Some(density) => {
                let (r, g): (Vec<f64>, Vec<V3>) = density.iter().zip(&r_at).zip(&gp).map(|((d, r), g)| (r * d, g.map(|g| g / d))).unzip();
                without_the_change(m, &r, &g, empty)
            }
            None => without_the_change(m, &r_at, &gp, empty),
        };
        let made = Hbya { parts, held: held.as_ref(), across: self.across_given_sides(&r_at, &gp), evened };
        let mut flux_hbya = self.face_flux_with(&hbya, Some(&made), None);
        let ni = m.n_internal();
        // the faces that a force pushes the fluid through (also those that an outlet had closed the iteration before: what would go
        // through them says whether they open)
        let lets_through = |f: usize| f < ni || self.p.bcs[m.face_patch[f - ni]] == Bc::Fixed;
        // (of what the bodies ask for the part along the line between the two centres; the rest is in the pressure equation below)
        let push = match &resists {
            Some(r) => with(Some(r)).map(|rise| ops::straight_flux(m, &rise)),
            None => ways.as_ref().map(|w| w.flux(m, Some(&owners))),
        };
        if let Some(push) = push {
            for f in (0..m.mesh.n_faces()).filter(|f| lets_through(*f)) {
                flux_hbya[f] += r_at_f[f] * push[f];
            }
        }
        let r_old = self.old_share(&most);
        if let Some(t) = &self.transient {
            // Transient Rhie–Chow: the old-time part of HbyA, (V/Δt)/a · u_old, is carried on
            // faces with the old (divergence-free) fluxes instead of interpolated old velocities, and
            // so is the part the relaxation keeps of the latest. Without the first the converged
            // solution would depend on the time step, without the second on the relaxation.
            let (_, c1, c2) = ops::ddt_coefficients(t.scheme, self.u[0].old_old.is_some());
            let coef = mean_by_way(m, &r_old.iter().map(|r| r / t.dt).collect::<Vec<f64>>());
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
                let fu = self.face_flux_with(&v, None, Some(&latest_u));
                for f in 0..m.n_internal() {
                    flux_hbya[f] += c * coef[f] * (fl[f] - fu[f]);
                }
            }
        }
        if let Some(over) = &over {
            match &held {
                Some(held) => held.carry(m, keeps, over, &mut flux_hbya),
                None => flux_hbya.iter_mut().zip(over).for_each(|(f, o)| *f += keeps * o),
            }
        }
        self.variable_density_face_terms(&r_old, &latest_u, &mut flux_hbya);
        if let (Some(r), Some(held)) = (&resistance, &held) {
            r.with_the_new_flux(m, held, &mut flux_hbya, &mut r_at_f, lets_through);
        }
        if let (Some(jumps), Some(sides)) = (jumps.filter(|j| j.by_mass), self.closed_sides.as_mut()) {
            sides.count_what_follows(m, &walls::not_given(&self.p), Some(jumps));
        }
        let beside_sides = BesideSides { r_at: &r_at, kept: &kept, before: &before, friction: &friction, nu: &nu_f, carried: &conv_flux };
        if self.transient.is_some() && resistance.is_none() {
            // (with the pressure as it is)
            let velocity = |c: usize| std::array::from_fn(|i| hbya[i][c] - r_at[c] * gp[c][i]);
            let pushed = || ops::laplacian_flux_by(m, &r_at_f, &self.p, Some(&self.pressure_slopes(&self.p, ways.as_ref())), &self.p.cells, Some(&owners));
            for (b, more) in self.foresee_closed_sides(&beside_sides, velocity, pushed, steepness.as_deref(), &mut flux_hbya) {
                self.walls[b] += more;
                self.p.boundary[b] += more;
            }
        }
        // variable density: continuity of mass, ∇·(r_f HbyA) + ∂r/∂t − S_m
        let source = |flux: &[f64]| match &self.density {
            Some(d) => d.pressure_source(m, flux, time),
            None => ops::divergence(m, flux),
        };
        // flow-split outlets take their share of what comes in; outlets that prevent backflow
        // close the faces the flow would come in through
        self.split_outflows(&mut flux_hbya, source);
        let mut closed_faces = self.close_backflow(&mut flux_hbya, &r_at_f, ways.as_ref());
        let mut div_hbya = source(&flux_hbya);
        if self.leave_a_way_out(&mut closed_faces, &mut flux_hbya, &div_hbya) {
            div_hbya = source(&flux_hbya);
        }
        self.outlets.close(m, &mut self.p, &closed_faces);

        // 3. Pressure equation.
        // with bodies in the flow: the coefficient of the volume flux, and that flux without the slanted part of the pressure's push
        let straight = resistance.as_ref().map(|_| (r_at_f.clone(), flux_hbya.clone()));
        let r_at_f = match &self.density {
            Some(d) => d.pressure_coefficient(&r_at_f),
            None => r_at_f,
        };
        let p_old = self.p.cells.clone();
        let mut res_p = 0.0;
        let mut corr_flux = vec![0.0; m.mesh.n_faces()];
        // a compressible gas: the density's response to the pressure joins the equation, which
        // is then solved for the pressure linearised about the previous corrector's
        // The density stays what the pressure before the iteration (p_old) made it through all the correctors, so
        // that is what every one of them measures the change of pressure from. The mass fluxes are corrected with
        // f_star of the last.
        let compress = self.density.as_ref().is_some_and(|d| d.compressible.is_some());
        let pace = resistance.as_ref().filter(|_| compress).map(|r| r.without(&r_at));
        let mut f_star = Vec::new();
        // An orthogonal mesh keeps its second solve too: the correction is zero there, but the solve
        // takes the equation further, and the pressure of a closed domain settles to its level (one solve left it 1e-5 off).
        let passes = st.non_orth_correctors;
        let mut gpk: Vec<V3> = vec![];
        for k in 0..=passes {
            // what the bodies have got of the pressure with the fluxes of the pass before
            let met = match (&resistance, &resists) {
                (Some(r), Some(asked)) if k > 0 => {
                    let corr = ops::laplacian_flux(m, &r_at_f, &self.p, None);
                    let shut = |f: usize| f >= ni && self.no_flux[f - ni];
                    let density = |f: usize| self.density.as_ref().map_or(1.0, |d| d.faces[f]);
                    let flux: Vec<f64> = (0..flux_hbya.len()).map(|f| if shut(f) { 0.0 } else { flux_hbya[f] - corr[f] / density(f) }).collect();
                    with(Some(&r.met(asked, &flux))).map(|rise| Ways::new(m, &self.p, rise))
                }
                _ => None,
            };
            let met = met.as_ref().or(ways.as_ref());
            if k > 0 && st.fresh_boundary {
                pressure_on_boundary(m, &mut self.p, &gpk, met, &self.walls, jumps);
            }
            gpk = self.pressure_slopes(&self.p, met);
            // Where a body holds the flow back the pressure is many times what drives the flow. Its slopes and those of what the body
            // has got of it leave each other's difference, and go through the faces together ([`resistance::slanted`]).
            let slanted = match (&straight, met) {
                (Some((r_v, given)), Some(met)) => {
                    let aside = resistance::slanted(m, r_v, &self.p, &gpk, met, &owners);
                    flux_hbya = given.iter().zip(&aside).map(|(f, a)| f - a).collect();
                    div_hbya = source(&flux_hbya);
                    None
                }
                _ => Some(gpk.as_slice()),
            };
            let mut a = ops::laplacian_by(m, &r_at_f, &self.p, slanted, Some(&owners));
            for (s, d) in a.source.iter_mut().zip(&div_hbya) {
                *s -= d;
            }
            if let Some(d) = self.density.as_ref().filter(|d| d.compressible.is_some()) {
                let corr = ops::laplacian_flux_by(m, &r_at_f, &self.p, slanted, &self.p.cells, Some(&owners));
                f_star = (0..m.mesh.n_faces()).map(|f| flux_hbya[f] - corr[f] / d.faces[f]).collect();
                d.add_compressibility(m, &mut a, &self.p, &p_old, &f_star, time, pace.as_deref().unwrap_or(&r_at));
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
                corr_flux = ops::laplacian_flux_by(m, &r_at_f, &self.p, slanted, &before, Some(&owners));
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
        let mut pushed: Option<Vec<f64>> = None;
        if compress {
            if let Some(d) = self.density.as_mut() {
                let extra = d.compressibility_correction(m, &self.p, &p_old, &f_star);
                // the volume flux that the momentum gives, without what the pressure has done to the density
                let shut = |f: usize| f >= ni && self.no_flux[f - ni];
                pushed = resistance.is_some().then(|| (0..flux_hbya.len()).map(|f| if shut(f) { 0.0 } else { flux_hbya[f] - corr_flux[f] / d.faces[f] }).collect());
                d.set_fluxes_with(&flux_hbya, &corr_flux, Some(&extra), &self.no_flux, ni, &mut self.flux);
            }
        } else if let Some(d) = self.density.as_mut() {
            d.set_fluxes(&flux_hbya, &corr_flux, &self.no_flux, ni, &mut self.flux);
        }
        for (p, old) in self.p.cells.iter_mut().zip(&p_old) {
            *p = old + st.alpha_p * (*p - old);
        }
        // what the bodies in the flow ask of the pressure with the new fluxes, as far as the pressure has come to it
        let ways = match (&resistance, &held, resisted, &resists) {
            (Some(r), Some(held), Some(before), Some(asked)) => {
                let flux = pushed.as_deref().unwrap_or(&self.flux);
                let change = r.change(m, flux);
                for (i, h) in hbya.iter_mut().enumerate().take(self.dims) {
                    (0..n).for_each(|c| h[c] += held.share[c] * change[c][i]);
                }
                let now = r.met(asked, flux);
                let came: Vec<f64> = before.iter().zip(&now).map(|(b, n)| b + st.alpha_p * (n - b)).collect();
                let ways = with(Some(&came)).map(|rise| Ways::new(m, &self.p, rise));
                self.resisted = Some(came);
                ways
            }
            _ => ways,
        };
        let (walls, jumps) = (&self.walls, jumps_of(&self.density, &self.transient));
        let on_boundary = |p: &mut ScalarField, g: &[V3]| pressure_on_boundary(m, p, g, ways.as_ref(), walls, jumps);
        if st.fresh_boundary {
            on_boundary(&mut self.p, &gpk);
        }
        let gp = self.pressure_slopes(&self.p, ways.as_ref());
        on_boundary(&mut self.p, &gp);
        let gp = self.net_gradient(ways.as_ref());
        let frozen: Option<Vec<bool>> = self.constraint.as_ref().map(|k| k.frozen().to_vec());
        for i in 0..self.dims {
            for c in 0..n {
                if frozen.as_ref().is_none_or(|fr| !fr[c]) {
                    self.u[i].cells[c] = hbya[i][c] - r_at[c] * gp[c][i];
                }
            }
        }
        self.hold_at_closed_sides(&beside_sides);
        // Lagged overset coupling: fringe cells take the new donor values.
        if self.constraint.is_some() {
            self.refresh_constrained();
            let mut g = crate::periodic::velocity_gradients(&self.m, &self.u);
            self.beside_walls(&self.u, &mut g);
            for (u, g) in self.u.iter_mut().zip(&g).take(self.dims) {
                u.update_boundary(&self.m, Some(g));
            }
            let g = self.pressure_slopes(&self.p, ways.as_ref());
            pressure_on_boundary(&self.m, &mut self.p, &g, ways.as_ref(), &self.walls, jumps_of(&self.density, &self.transient));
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
        // What comes in waits for the second look at the density, step 7: once per iteration.
        if self.density.as_ref().is_some_and(|d| d.compressible.is_some()) {
            self.take_density(1.0, 0.0);
            self.set_energy_source();
        }
        // 5. Turbulence, with the new fluxes and velocities.
        let mut res_t = [0.0; 2];
        let turb_flux = if self.turbulence.is_some() { self.convective_flux().into_owned() } else { vec![] };
        if !self.freeze.turbulence {
            // the molecular viscosity the models see follows the latest temperature, shear rate and density
            self.sync_turbulence_viscosity();
        }
        let leaning = self.leaning();
        if let Some(t) = self.turbulence.as_mut().filter(|_| !self.freeze.turbulence) {
            let time = self.transient.as_ref().map(|tr| (tr.dt, tr.scheme));
            let mut g = crate::periodic::velocity_gradients(&self.m, &self.u);
            leaning.correct(&self.u, &mut g);
            for (c, g) in self.u.iter_mut().zip(&g) {
                c.update_boundary(&self.m, Some(g));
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
            res_s = self.solve_scalars(&self.carrying_flux(), self.scalar_relax);
        }
        // 6b. The mixture model: the dispersed phase's volume fraction with the new fluxes, before
        // the density follows it (crate::mixture).
        if let Some(mut x) = self.mixture.take() {
            let conv = self.convective_flux().into_owned();
            res_s = res_s.max(x.advance(self, &conv));
            self.mixture = Some(x);
        }
        // 7. Variable density: the density follows the new temperature and composition.
        let relax = self.density.as_ref().map_or(1.0, |d| d.relax);
        self.take_density(if self.transient.is_some() { 1.0 } else { relax }, INFLOW_FOLLOWS);
        // (in a closed box its level is that of the mass there)
        self.keep_the_mass();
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
            patches[k].faces().for_each(|fi| self.give_scalar(i, fi, f(t, fc[fi])));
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
            let (ni, patches) = (self.m.n_internal(), self.m.mesh.patches());
            mm.walls = self.moving_walls.iter().flat_map(|&k| patches[k].faces()).map(|f| (f - ni, std::array::from_fn(|i| self.u[i].boundary[f - ni]))).collect();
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
        self.walls_as_before();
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
                walls: vec![],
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
        self.see_who_sends();
        let after: Vec<Option<Vec<f64>>> = olds.iter().map(|v| v.as_ref().map(|v| self.face_flux(v))).collect();
        let t = self.transient.as_mut().unwrap();
        for (level, (b, a)) in [&mut t.flux_old, &mut t.flux_old_old].into_iter().zip(before.into_iter().zip(after)) {
            if let (Some(fl), Some(b), Some(a)) = (level.as_mut(), b, a) {
                for f in 0..nf {
                    fl[f] += a[f] - b[f];
                }
            }
        }
        let fc_new = self.m.mesh.face_centres().to_vec();
        let vel: Vec<V3> = fc_old.iter().zip(&fc_new).map(|(a, b)| [0, 1, 2].map(|i| (b[i] - a[i]) / dt)).collect();
        for &k in &self.moving_walls {
            set_wall_velocity(&self.m, &mut self.u, k, Some(&vel));
        }
        self.close_moving_walls();
    }

    /// Let nothing through the walls that move: along their normals they go as fast as what they sweep in this step says. The way of a face's middle says it only
    /// nearly where a wall turns. What that left over of the fluid in a closed box that turned went in or out through a single cell.
    pub fn close_moving_walls(&mut self) {
        let Some(mm) = &self.motion else { return };
        let (ni, patches, sf) = (self.m.n_internal(), self.m.mesh.patches(), self.m.mesh.face_areas());
        for f in self.moving_walls.iter().flat_map(|&k| patches[k].faces()) {
            let s = sf[f];
            let goes: V3 = std::array::from_fn(|i| self.u[i].boundary[f - ni]);
            let more = (mm.mesh_flux[f] - dot(goes, s)) / dot(s, s).max(f64::MIN_POSITIVE);
            self.u.iter_mut().zip(s).for_each(|(u, s)| u.boundary[f - ni] += more * s);
        }
    }

    /// The walls that move have the velocity of the step before again: the fluxes of that step have it in them, also on the faces that this one moves. What goes
    /// through a wall that turned is not nothing where the wall has turned on.
    fn walls_as_before(&mut self) {
        for (b, v) in self.motion.iter().flat_map(|mm| &mm.walls) {
            self.u.iter_mut().zip(v).for_each(|(u, v)| u.boundary[*b] = *v);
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

    /// Whether the momentum's scheme weighs the slope of the velocity against its change from cell to cell ([`ops::velocity_shares`]). The hybrid scheme does
    /// only where the turbulence model has no weights for it.
    pub(crate) fn weighs_the_velocity(&self) -> bool {
        let blends = self.settings.convection == Convection::Hybrid && self.turbulence.as_ref().is_some_and(|t| t.model.convection_blend().is_some());
        self.settings.convection.weighs() && !blends
    }

    /// The flux that carries momentum and the scalars: the convective one, of the mass (over ρ_ref) where the density
    /// varies.
    pub(crate) fn carrying_flux(&self) -> Vec<f64> {
        let flux = self.convective_flux().into_owned();
        match &self.density {
            Some(d) => d.convective(&self.flux, &flux),
            None => flux,
        }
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
        if let Some(i) = d.law.scalars().into_iter().find(|i| *i >= self.scalars.len()) {
            return Err(format!("variable density: no scalar {i}"));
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
        if d.gravity.is_some() {
            self.scalar_relax = self.scalar_relax.min(BUOYANT_RELAX);
        }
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
        if self.transient.is_none() {
            return vec![];
        }
        let vol = self.m.mesh.cell_volumes();
        let alpha = self.settings.alpha_u;
        let inertia = self.inertia().expect("a run in time has steps");
        surplus_life(&self.m)
            .iter()
            .enumerate()
            .map(|(c, life)| {
                let through = (alpha * diag[c] - inertia[c]).max(0.0);
                alpha * vol[c] / (inertia[c] + through / life)
            })
            .collect()
    }

    /// What a step in time has in the diagonal of every cell's momentum equation; `None` in a steady run.
    fn inertia(&self) -> Option<Vec<f64>> {
        let t = self.transient.as_ref()?;
        let vol = self.m.mesh.cell_volumes();
        let coefficients = ops::ddt_coefficients(t.scheme, self.u[0].old_old.is_some());
        let density = |c: usize| self.density.as_ref().map_or(1.0, |d| d.time_densities(c, coefficients)[0]);
        Some((0..vol.len()).map(|c| coefficients.0 * density(c) * vol[c] / t.dt).collect())
    }

    /// Variable density's share of the face fluxes of HbyA in a transient run: the old time levels' share
    /// of HbyA, carried on the faces with the old fluxes (the transient Rhie–Chow correction in
    /// [`Simple::iterate`]), which has the old density in it. The correction there is for density one;
    /// this adds the rest, with (old density − 1). `r_old`: [`Simple::old_share`].
    fn variable_density_face_terms(&self, r_old: &[f64], latest_u: &[Vec<f64>; 3], flux_hbya: &mut [f64]) {
        let Some(d) = &self.density else { return };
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
            let coef = mean_by_way(m, &r_old.iter().enumerate().map(|(k, r)| r * (d.time_densities(k, coefficients)[l + 1] - 1.0) / t.dt).collect::<Vec<f64>>());
            let fu = self.face_flux_with(&v, None, Some(latest_u));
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
        // Wall pressure for the force: extrapolated from the owner cell with the full gradient. (The value in the equations
        // is the one that turns the flow in the cell, `walls.rs`. Over a whole body the two add up to nearly the same.)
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

/// The pressure equation's coefficient on the faces of the free-surface solver ([`mean_by_way`] makes that of [`Simple`]): `r_at`
/// interpolated, as HbyA is.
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

/// The densities of the cells, where what goes on between two of them has to go by these ([`grad::jumps`]). Not in a fluid of one density, and not in
/// a gas whose density follows the pressure, which goes by the way alone, here as on the graphics card: it changes its density by little from one
/// cell to the next, and what that makes wrong goes with the square of it.
fn jumps_of<'a>(density: &'a Option<crate::density::VariableDensity>, time: &Option<Transient>) -> Option<Jumps<'a>> {
    let d = density.as_ref().filter(|d| d.compressible.is_none())?;
    Some(Jumps { density: &d.cells, by_mass: time.is_some() })
}

/// The values of the pressure `p` on the boundary's faces, from its cells and their gradient `g`, with what the forces that it
/// holds up make it rise by on the way there.
fn pressure_on_boundary(m: &FvMesh, p: &mut ScalarField, g: &[V3], ways: Option<&Ways>, walls: &[f64], jumps: Option<Jumps>) {
    p.update_boundary(m, Some(g));
    if let Some(w) = ways {
        w.on_walls(m, p, walls, jumps);
    }
    walls::put_on(m, p, walls);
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
