// SPDX-License-Identifier: AGPL-3.0-or-later
//! The density-based solver behind the shared [`Solver`] contract, so the run engine, Studio,
//! the MCP server, reports and checkpoints drive it like the other solvers.
//!
//! Steady runs: each step is one iteration with a local time step per cell, the step count is
//! the pseudo time, and the run's stopping criteria decide when the residual has fallen far
//! enough. Transient runs: each step advances the flow by the run's time step in physical time,
//! sub-cycled with the largest stable global time step of the explicit scheme (the time step
//! you set can be longer than that), time-accurate (SSP-RK3). The first
//! [`GasSolver::first_order`] iterations (steady) or Runge–Kutta steps (transient) run at first order (a transient start at high Mach
//! for [`first_order_start_time`] as well) and the
//! limiter takes over after them, so a run can start from a uniform free stream with a body in
//! it: the strongest transients come first and the first-order flux damps them.
//!
//! Fields for scenes: velocity, pressure (relative to the reference pressure, Pa), absolute
//! pressure, absolute total pressure, density, temperature, Mach number, total temperature, total
//! pressure (relative to the reference pressure, like the pressure) and a numerical schlieren
//! (|∇ρ|, kg/m⁴). Forces come from the pressure relative to the reference, so a half model on a
//! symmetry plane gets no force from the ambient pressure.
//!
//! The flow is inviscid (the Euler equations), laminar (Navier–Stokes, with the material's
//! viscosity and its Prandtl number) or turbulent (Navier–Stokes with the k-ω SST model of
//! [`super::turbulence`], wall-resolved). Viscous flow sticks to the walls: the forces add
//! friction, and the walls get the boundary fields "Wall shear stress", "Wall heat flux" (into
//! the gas) and "Wall temperature", and with the turbulence model "Wall y+".
//!
//! [`GasSolver::from_setup`] builds it from a case's setup, as the incompressible solver is
//! built: an ideal-gas physics, the region's boundaries and its free stream.

#![allow(clippy::result_large_err)]

use super::turbulence::Inflow;
use super::{Cons, Euler, FluxScheme, GasBc, Limiter, Prim, Viscous, WallHeat, WallLoad};
use crate::{FvMesh, PatchKind, V3};
use fluidcraft_case::checkpoint::{CheckpointError, Checkpointable, Reader, Writer};
use fluidcraft_case::field::{CellType, FieldInfo, FieldSource, MeshView, ZoneInfo};
use fluidcraft_case::gas;
use fluidcraft_case::issue::NodePath;
use fluidcraft_case::motion::{RigidBodyState, Transform};
use fluidcraft_case::setup::{Boundary, BoundaryKind, Energy, InletTurbulence, Phases, Setup, ThermalBc, Time, Turbulence};
use fluidcraft_case::solver::{
    BodyLoads, OuterInfo, ReportQuantity, ReportSpec, Residual, Sample, Solver, SolverError, StepInfo,
};
use fluidcraft_mesh::PolyMesh;
#[cfg(feature = "gpu")]
use super::GasError;
#[cfg(feature = "gpu")]
use crate::gpu::{GasFailure, GasSnapshot, GpuGas, Precision, WallData};
use std::borrow::Cow;
use std::sync::{Mutex, MutexGuard};

/// First-order iterations at the start of a run, unless set otherwise.
pub const FIRST_ORDER_START: usize = 200;

/// First-order Runge–Kutta steps at the start of a run in time: few, so the flow stays
/// time-accurate, enough to damp the start from a uniform stream around a body.
pub const FIRST_ORDER_START_TRANSIENT: usize = 10;

/// Flow-throughs of the domain (its largest extent over the free-stream speed) that a transient start runs at first order at
/// Mach 5 and above. Measured on a Mach 10 channel of 12 random shapes: 2 ms (about half a flow-through) held, 0.5 ms (an eighth)
/// failed right after the switch to second order at the corners.
pub const FIRST_ORDER_FLOW_THROUGHS: f64 = 0.5;

/// Physical time, s, that a transient start runs at first order for a free stream at `mach` in a domain of largest extent `length`
/// m at speed `speed` m/s: nothing up to Mach 2 (the ten steps are enough), the full [`FIRST_ORDER_FLOW_THROUGHS`] from Mach 5 and
/// a straight line between. A uniform start at Mach 10 diverges after about 100 second-order steps, at any CFL.
pub fn first_order_start_time(mach: f64, length: f64, speed: f64) -> f64 {
    if !(mach.is_finite() && length.is_finite() && speed.is_finite()) || speed <= 0.0 || length <= 0.0 {
        return 0.0;
    }
    FIRST_ORDER_FLOW_THROUGHS * ((mach - 2.0) / 3.0).clamp(0.0, 1.0) * length / speed
}

/// The density-based solver as a [`Solver`].
pub struct GasSolver {
    pub euler: Euler,
    /// Iterations at first order before the limiter of `limiter` takes over.
    pub first_order: usize,
    /// Physical time, s, that a transient run stays at first order at least (high Mach: see [`first_order_start_time`]); 0 for none.
    pub first_order_time: f64,
    /// The limiter for the rest of the run.
    pub limiter: Limiter,
    /// Absolute pressure that the "Pressure" field and the forces are relative to, Pa.
    pub reference_pressure: f64,
    region: String,
    /// Iterations done.
    steps: usize,
    /// Largest density residual so far, which normalises the reported one.
    largest: f64,
    last: Option<f64>,
    /// Wall patches (all walls: forces with no body).
    walls: Vec<String>,
    /// A run in time: steps advance the physical time by `dt` instead of iterating to a steady state.
    pub transient: bool,
    /// The time step of the current step of a run in time, s.
    dt: f64,
    /// Wall patches of each body, in the order of the case's bodies.
    bodies: Vec<Vec<String>>,
    /// What the readers see of the state: the fields of scenes and reports, the loads of the walls.
    view: Mutex<View>,
    /// The device side of a run on the GPU ([`GasSolver::use_gpu`]).
    #[cfg(feature = "gpu")]
    gpu: GpuLink,
}

/// What the readers see of the state: made from the host's copy of it after each step, or on the GPU, where the state stays on the
/// device, when a reader asks (the fields) and from a few numbers per wall face (the forces).
#[derive(Default)]
struct View {
    fields: Vec<(FieldInfo, Vec<f64>)>,
    /// Shear, heat flux and temperature on the no-slip wall faces in viscous flow, per boundary
    /// face (face less the internal faces); empty in inviscid flow.
    wall: Vec<Option<WallLoad>>,
    /// Boundary fields from `wall`, in the layout of [`FieldSource::boundary_values`].
    face_fields: Vec<(FieldInfo, Vec<f64>)>,
    /// The device has stepped since: the fields are made again from its state at the next read.
    #[cfg(feature = "gpu")]
    stale: bool,
    /// The pressure by each boundary face and the loads of the walls of the state on the device, read back for the forces (None: not
    /// read since the last step).
    #[cfg(feature = "gpu")]
    loads: Option<crate::gpu::WallData>,
}

/// The device side of a run on the GPU: the solver on the device keeps the state while the run goes, and the host's copy is made
/// from it when someone reads it (the fields, a restart file, the CPU taking over).
#[cfg(feature = "gpu")]
#[derive(Default)]
struct GpuLink {
    /// The solver on the device; None when the run is on the CPU.
    dev: Mutex<Option<crate::gpu::GpuGas>>,
    /// The adapter the run is on.
    adapter: String,
    /// Why the run is on the CPU when the GPU was asked for.
    not_used: Option<String>,
    /// Why the run went back to the CPU in the middle of it, until [`Solver::take_device_note`] takes it.
    fell_back: Option<String>,
    /// A read from the device failed (a reader cannot take the run to the CPU): the next step does, with this as the reason.
    problem: Mutex<Option<String>>,
    /// The state could not be read back from the device when the run went to the CPU: the run cannot go on from it.
    lost: Option<String>,
}

/// What the fields and the loads are made from: the primitive variables of the cells and, with the k-ω model, ρk, ρω and the eddy
/// viscosity.
type Turb<'a> = Option<(&'a [[f64; 2]], &'a [f64])>;

fn lock<T>(m: &Mutex<T>) -> MutexGuard<'_, T> {
    m.lock().unwrap_or_else(|e| e.into_inner())
}

fn info(name: &str, unit: &str, components: usize) -> FieldInfo {
    FieldInfo {
        name: name.into(),
        unit: unit.into(),
        components,
    }
}

fn err(message: impl Into<String>, hint: &str) -> SolverError {
    SolverError {
        hint: Some(hint.into()),
        ..SolverError::new(message)
    }
}

impl GasSolver {
    /// Wrap `euler` for region `region`. `walls` are its wall patches, `bodies` the wall patches
    /// of each body of the case.
    pub fn new(euler: Euler, region: &str, walls: Vec<String>, bodies: Vec<Vec<String>>) -> GasSolver {
        let limiter = euler.settings.limiter;
        let mut s = GasSolver {
            euler,
            first_order: FIRST_ORDER_START,
            first_order_time: 0.0,
            limiter,
            reference_pressure: 0.0,
            region: region.into(),
            steps: 0,
            transient: false,
            dt: 0.0,
            largest: 0.0,
            last: None,
            walls,
            bodies,
            view: Mutex::new(View::default()),
            #[cfg(feature = "gpu")]
            gpu: GpuLink::default(),
        };
        s.sync_from_host();
        s
    }

    /// Build the solver for region `region` of `setup` on `mesh`, whose patches are the case's
    /// surface names, as the incompressible solver is built. The region's physics must be an
    /// ideal gas, and the run starts from its free stream ([`Setup::free_stream`]) everywhere.
    ///
    /// The physics' flow is inviscid or laminar. Laminar flow takes its viscosity from the
    /// material (Sutherland's law when the material has it, else constant) and its heat
    /// conductivity from the viscosity at the material's Prandtl number.
    ///
    /// Boundaries: a free stream is that outside state, with the Riemann solver deciding what
    /// comes in and what leaves; an inlet is a free stream at its speed, the reference pressure
    /// and the physics' initial temperature; an outlet holds its pressure where the outflow is
    /// subsonic and takes everything from inside where it is supersonic. Symmetry planes and
    /// slip walls let the gas slide along them, and so do all walls in inviscid flow; in
    /// laminar flow a wall holds the gas (no slip) and takes its heat condition: a temperature,
    /// a heat flux into the gas, or none (adiabatic, also without a condition). A part's
    /// surface that no boundary names is a wall.
    pub fn from_setup(setup: &Setup, region: &str, mesh: PolyMesh, flux: FluxScheme) -> Result<GasSolver, SolverError> {
        let at = |message: String, node: &str, hint: &str| SolverError {
            node: Some(NodePath(node.into())),
            ..err(message, hint)
        };
        let reg = setup
            .regions
            .by_name(region)
            .ok_or_else(|| SolverError::new(format!("there is no region called {region}")))?;
        let node = format!("regions/{region}");
        let phys = setup.physics.by_name(&reg.physics).ok_or_else(|| {
            at(
                format!("region {region} uses physics {}, which does not exist", reg.physics),
                &node,
                "pick a physics for the region",
            )
        })?;
        let pnode = format!("physics/{}", phys.name);
        let gas = match setup.gas(phys) {
            Some(Ok(g)) => g,
            Some(Err(e)) => return Err(at(e, &pnode, "fix the gas of the physics")),
            None => {
                return Err(at(
                    format!("the density-based solver needs an ideal gas, and physics {} has constant density", phys.name),
                    &pnode,
                    "set the physics' equation of state to an ideal gas, or use the pressure-based solver for incompressible flow",
                ))
            }
        };
        let (viscous, sst) = match phys.turbulence {
            Turbulence::Inviscid => (None, false),
            Turbulence::Laminar | Turbulence::KOmegaSst => {
                let material = match &phys.phases {
                    Phases::Single { material } => setup.material(material),
                    Phases::FreeSurface { .. } => None,
                }
                .ok_or_else(|| at(format!("physics {} has no material for the gas", phys.name), &pnode, "pick the physics' material"))?;
                (
                    Some(Viscous {
                        mu: material.viscosity_law(),
                        prandtl: material.prandtl().unwrap_or(Viscous::AIR.prandtl),
                    }),
                    phys.turbulence == Turbulence::KOmegaSst,
                )
            }
            other => {
                return Err(at(
                    format!(
                        "the density-based solver runs inviscid, laminar or k-ω SST flow for now, and physics {} is {}",
                        phys.name,
                        other.label()
                    ),
                    &pnode,
                    "set the physics' flow to k-ω SST, laminar or inviscid, or use the pressure-based solver for the other turbulence models",
                ));
            }
        };
        let transient = phys.time == Time::Transient;
        let p_ref = phys.equation_of_state.reference_pressure();
        let t_init = phys
            .energy
            .as_ref()
            .map_or(Energy::STANDARD_TEMPERATURE, |e| e.initial_temperature);
        let free = setup.free_stream(reg).ok_or_else(|| {
            at(
                format!("region {region} has no free stream or inlet for the run to start from"),
                &format!("{node}/boundaries"),
                "add a free-stream boundary (Mach number, pressure and temperature) on the outer boundaries",
            )
        })?;
        let init = Prim {
            rho: free.density,
            u: free.velocity,
            p: free.pressure,
        };
        // the turbulence of the gas that comes in: kinematic viscosity at a pressure and temperature
        let nu_of = |p: f64, t: f64| viscous.map_or(f64::NAN, |v| v.mu.at(t) / gas.density(p, t));
        let mut inflows: Vec<(String, Inflow)> = Vec::new();
        // a part's surface that no boundary takes is a wall, as the case check says
        let part_surfaces: Vec<String> = setup
            .surfaces()
            .into_iter()
            .collect();
        let mut bcs: Vec<(String, GasBc)> = Vec::new();
        let mut walls = Vec::new();
        for patch in mesh.patches() {
            if patch.kind == PatchKind::Empty {
                continue;
            }
            let default_wall = part_surfaces
                .contains(&patch.name)
                .then(|| Boundary::default_wall(&patch.name));
            let b = reg
                .boundaries
                .iter()
                .find(|b| b.name == patch.name || b.surfaces.contains(&patch.name))
                .or(default_wall.as_ref())
                .ok_or_else(|| {
                    at(
                        format!("mesh surface {} has no boundary condition", patch.name),
                        &format!("{node}/boundaries"),
                        "add a boundary that lists this surface",
                    )
                })?;
            let bnode = format!("{node}/boundaries/{}", b.name);
            let direction = |d: [f64; 3]| {
                if d.iter().all(|c| *c == 0.0) {
                    Err(at(
                        format!("the flow direction of boundary {} is zero", b.name),
                        &bnode,
                        "give the boundary a flow direction",
                    ))
                } else {
                    Ok(d)
                }
            };
            let bc = match b.kind {
                BoundaryKind::FreeStream {
                    mach,
                    direction: d,
                    pressure,
                    temperature,
                } => {
                    if sst {
                        let speed = mach * gas.sound_speed(temperature);
                        let t = b.turbulence.clone().unwrap_or_else(|| InletTurbulence::auto(speed, nu_of(p_ref + pressure, temperature)));
                        let (k, omega) = t.k_omega(speed.abs().max(1e-6), nu_of(p_ref + pressure, temperature));
                        inflows.push((patch.name.clone(), Inflow { k, omega }));
                    }
                    GasBc::FreeStream(Prim::free_stream(&gas, mach, direction(d)?, p_ref + pressure, temperature))
                }
                BoundaryKind::Inlet { speed, direction: d, given } => {
                    // as warm as the inlet says, else as the start
                    let t_in = b.inflow_temperature().unwrap_or(t_init);
                    if !(t_in.is_finite() && t_in > 0.0) {
                        return Err(at(format!("the temperature of inlet {} must be above 0 K, and it is {t_in} K", b.name), &bnode, "give the inlet a temperature in kelvin"));
                    }
                    if sst {
                        let t = b.turbulence.clone().unwrap_or_else(|| InletTurbulence::auto(speed, nu_of(p_ref, t_in)));
                        let (k, omega) = t.k_omega(speed.abs().max(1e-6), nu_of(p_ref, t_in));
                        inflows.push((patch.name.clone(), Inflow { k, omega }));
                    }
                    GasBc::FreeStream(Prim::free_stream(
                        &gas,
                        speed / gas.sound_speed(t_in),
                        // given normal to the boundary: along the faces' mean normal into the domain
                        match given {
                            fluidcraft_case::setup::InletGiven::Normal => direction(crate::solver::inward_normals(&mesh, patch).1.unwrap_or([0.0; 3]))?,
                            _ => direction(d)?,
                        },
                        p_ref,
                        t_in,
                    ))
                }
                BoundaryKind::Outlet { pressure } => GasBc::PressureOutlet { p: p_ref + pressure },
                // flows in normal to the face at the Mach number the total pressure drives
                BoundaryKind::TotalPressureInlet { total_pressure, .. } => {
                    let t0 = b.inflow_temperature().unwrap_or(t_init);
                    if !(total_pressure.is_finite() && t0.is_finite() && t0 > 0.0 && p_ref + total_pressure > 0.0) {
                        return Err(at(
                            format!("the total pressure and temperature of boundary {} must give a positive absolute pressure and temperature", b.name),
                            &bnode,
                            "give the inlet a total pressure above minus the reference pressure, and a total temperature above 0 K",
                        ));
                    }
                    if sst {
                        // a speed to size the turbulence from: the Bernoulli speed of the pressure
                        let est = (2.0 * total_pressure.abs() / gas.density(p_ref, t0)).sqrt();
                        let t = b.turbulence.clone().unwrap_or_else(|| InletTurbulence::auto(est, nu_of(p_ref, t0)));
                        let (k, omega) = t.k_omega(est.max(1e-6), nu_of(p_ref, t0));
                        inflows.push((patch.name.clone(), Inflow { k, omega }));
                    }
                    GasBc::StagnationInlet { p0: p_ref + total_pressure, t0 }
                }
                BoundaryKind::MassFlowInlet { .. } | BoundaryKind::VolumeFlowInlet { .. } => {
                    return Err(at(
                        format!("boundary {}: a mass-flow or volume-flow inlet is not available in the density-based solver yet", b.name),
                        &bnode,
                        "use a total-pressure inlet or a velocity inlet in compressible flow",
                    ))
                }
                // a flow-split outlet: everything taken from inside (the density-based solver
                // does not scale it to a split)
                BoundaryKind::Outflow { .. } => GasBc::Outflow,
                BoundaryKind::Wall { slip } => {
                    walls.push(patch.name.clone());
                    if viscous.is_none() || slip {
                        GasBc::SlipWall
                    } else {
                        let heat = match b.thermal {
                            None | Some(ThermalBc::Adiabatic) => WallHeat::Adiabatic,
                            Some(ThermalBc::HeatFlux { value }) => WallHeat::HeatFlux(value),
                            Some(ThermalBc::Convection { .. }) => {
                                return Err(at(
                                    format!("wall {}: convection to the surroundings is not available in the density-based solver", b.name),
                                    &bnode,
                                    "give the wall a temperature, a heat flux or make it adiabatic",
                                ))
                            }
                            Some(ThermalBc::Temperature { value }) if value.is_finite() && value > 0.0 => WallHeat::Temperature(value),
                            Some(ThermalBc::Temperature { value }) => {
                                return Err(at(
                                    format!("the temperature of wall {} must be above 0 K, and it is {value} K", b.name),
                                    &bnode,
                                    "give the wall a temperature in kelvin, or make it adiabatic",
                                ))
                            }
                        };
                        // a sliding wall (a belt, a moving ground): its velocity along the patch, which is
                        // exact for a flat one; a turning wall is not modelled by this solver yet
                        let velocity = match &b.motion {
                            None => [0.0; 3],
                            Some(fluidcraft_case::rotation::WallMotion::Slides { velocity }) => {
                                let n = crate::solver::inward_normals(&mesh, patch).1.unwrap_or([0.0; 3]);
                                crate::mrf::tangential(*velocity, n)
                            }
                            Some(m) => {
                                return Err(at(
                                    format!("boundary {} {}, which the density-based solver does not do yet", b.name, m.describe()),
                                    &bnode,
                                    "remove the wall motion, or let the wall slide (wall motion: slides)",
                                ))
                            }
                        };
                        GasBc::Wall { velocity, heat }
                    }
                }
                BoundaryKind::Symmetry => GasBc::SlipWall,
                BoundaryKind::CalmSea { .. } | BoundaryKind::WaveInlet => {
                    return Err(at(
                        format!(
                            "boundary {}: calm-sea and wave inlet boundaries need the free-surface solver",
                            b.name
                        ),
                        &bnode,
                        "use a free stream or an outlet in compressible flow",
                    ))
                }
            };
            bcs.push((patch.name.clone(), bc));
        }
        let bodies = setup
            .bodies
            .iter()
            .map(|b| {
                mesh.patches()
                    .iter()
                    .filter(|p| b.surfaces.contains(&p.name))
                    .map(|p| p.name.clone())
                    .collect()
            })
            .collect();
        let refs: Vec<(&str, GasBc)> = bcs.iter().map(|(n, b)| (n.as_str(), *b)).collect();
        let (lo, hi) = mesh.bounds();
        let length = (0..3).map(|k| hi[k] - lo[k]).fold(0.0f64, f64::max);
        let mut euler = Euler::new(FvMesh::new(mesh), gas, &refs, init)
            .map_err(|e| at(e.to_string(), &node, "check the mesh patches"))?;
        euler.settings.flux = flux;
        euler.viscous = viscous;
        if sst {
            // the run starts from the physics' initial turbulence, else from the first inflow's,
            // else from the automatic values of the free stream (1 % intensity, ν_t/ν = 10)
            let speed = free.velocity.iter().map(|c| c * c).sum::<f64>().sqrt().max(1e-6);
            let nu_free = nu_of(free.pressure, free.temperature);
            let start = match phys.initial_turbulence {
                Some(t) => Inflow::from_intensity(speed, t.intensity, t.viscosity_ratio, nu_free),
                None => inflows
                    .first()
                    .map(|(_, i)| *i)
                    .unwrap_or_else(|| Inflow::from_intensity(speed, InletTurbulence::INTENSITY, InletTurbulence::VISCOSITY_RATIO, nu_free)),
            };
            let named: Vec<(&str, Inflow)> = inflows.iter().map(|(n, i)| (n.as_str(), *i)).collect();
            euler.enable_sst(start, &named).map_err(|e| at(e.to_string(), &pnode, "check the walls and the mesh patches"))?;
        }
        let mut s = GasSolver::new(euler, region, walls, bodies);
        s.reference_pressure = p_ref;
        if transient {
            s.transient = true;
            s.first_order = FIRST_ORDER_START_TRANSIENT;
            // the start from a uniform stream at high Mach: first order for part of a flow-through, by itself
            let speed = free.velocity.iter().map(|c| c * c).sum::<f64>().sqrt();
            let mach = speed / (gas.gamma * free.pressure / free.density).sqrt();
            s.first_order_time = first_order_start_time(mach, length, speed);
        }
        s.sync_from_host();
        Ok(s)
    }

    /// Iterations done.
    pub fn steps(&self) -> usize {
        self.steps
    }

    /// Recompute the fields scenes and reports read from the current state. On the GPU the state is on the device: the fields are made
    /// from it at the next read.
    pub fn sync_fields(&mut self) {
        #[cfg(feature = "gpu")]
        if self.gpu_active() {
            let mut v = lock(&self.view);
            v.stale = true;
            v.loads = None;
            return;
        }
        self.sync_from_host();
    }

    /// The fields from the host's copy of the state.
    fn sync_from_host(&mut self) {
        let w = self.euler.prims();
        let turb: Turb = self.euler.turbulence.as_ref().map(|s| (&s.q[..], &s.mu_t[..]));
        let made = self.derive(&w, turb);
        let v = self.view.get_mut().unwrap_or_else(|e| e.into_inner());
        v.fields = made.0;
        v.wall = made.1;
        v.face_fields = made.2;
        #[cfg(feature = "gpu")]
        {
            v.stale = false;
            v.loads = None;
        }
    }

    /// The fields of the state with the primitive variables `w` (and k, ω and the eddy viscosity in `turb`), the loads of its wall faces,
    /// and the boundary fields made from them.
    #[allow(clippy::type_complexity)]
    fn derive(&self, w: &[Prim], turb: Turb) -> (Vec<(FieldInfo, Vec<f64>)>, Vec<Option<WallLoad>>, Vec<(FieldInfo, Vec<f64>)>) {
        let gas = self.euler.gas;
        let n = w.len();
        let mut velocity = Vec::with_capacity(3 * n);
        let (mut p, mut rho, mut t, mut mach, mut t0, mut p0) = (
            Vec::with_capacity(n),
            Vec::with_capacity(n),
            Vec::with_capacity(n),
            Vec::with_capacity(n),
            Vec::with_capacity(n),
            Vec::with_capacity(n),
        );
        let mut p0_absolute = Vec::with_capacity(n);
        for c in w {
            velocity.extend_from_slice(&c.u);
            let m = c.mach(&gas);
            let temp = c.temperature(&gas);
            p.push(c.p - self.reference_pressure);
            rho.push(c.rho);
            t.push(temp);
            mach.push(m);
            t0.push(temp * gas::total_temperature_ratio(gas.gamma, m));
            // the total pressure is gauge like the pressure: both measured from the reference pressure
            let absolute_total = c.p * gas::total_pressure_ratio(gas.gamma, m);
            p0_absolute.push(absolute_total);
            p0.push(absolute_total - self.reference_pressure);
        }
        let absolute = w.iter().map(|c| c.p).collect();
        let mut fields = vec![
            (info("Velocity", "m/s", 3), velocity),
            (info("Pressure", "Pa", 1), p),
            (info("Absolute pressure", "Pa", 1), absolute),
            (info("Absolute total pressure", "Pa", 1), p0_absolute),
            (info("Density", "kg/m³", 1), rho),
            (info("Temperature", "K", 1), t),
            (info("Mach number", "", 1), mach),
            (info("Total temperature", "K", 1), t0),
            (info("Total pressure", "Pa", 1), p0),
            (info("Schlieren", "kg/m⁴", 1), self.euler.density_gradient_of(w)),
        ];
        // the mass that leaves through the boundary, for the reports there
        let mass = (info("Mass flux", "kg/s", 1), self.euler.boundary_mass_flux_of(w));
        if self.euler.viscous.is_none() {
            return (fields, Vec::new(), vec![mass]);
        }
        let wall = self.euler.boundary_loads_of(w);
        let nb = wall.len();
        let (mut shear, mut heat, mut temp) = (vec![f64::NAN; 3 * nb], vec![f64::NAN; nb], vec![f64::NAN; nb]);
        // y+ of the cells by the walls, ρ_w u_τ d / μ_w, with the turbulence model (d: the distance
        // of the cell centre from the wall, u_τ from the wall shear, ρ_w and μ_w at the wall's temperature)
        let turbulent = self.euler.turbulence.is_some();
        let mut yplus = vec![f64::NAN; if turbulent { nb } else { 0 }];
        // the same in the cells by the walls (the area-weighted mean of their wall faces), which
        // scenes draw on surfaces as they draw any cell field; NaN in the other cells
        let mesh = &self.euler.mesh;
        let (ni, own, sf) = (mesh.n_internal(), mesh.mesh.owner(), mesh.mesh.face_areas());
        let (fcs, ccs) = (mesh.mesh.face_centres(), mesh.mesh.cell_centres());
        let mut sums = vec![[0.0f64; 7]; n];
        for (b, l) in wall.iter().enumerate() {
            if let Some(l) = l {
                shear[3 * b..3 * b + 3].copy_from_slice(&l.shear);
                heat[b] = l.heat;
                temp[b] = l.temperature;
                let a = (0..3).map(|i| sf[ni + b][i] * sf[ni + b][i]).sum::<f64>().sqrt();
                let cell = own[ni + b];
                if let (true, Some(v)) = (turbulent, self.euler.viscous) {
                    let rho_w = gas.density(w[cell].p, l.temperature);
                    let tau = (0..3).map(|i| l.shear[i] * l.shear[i]).sum::<f64>().sqrt();
                    let d = (0..3).map(|i| (fcs[ni + b][i] - ccs[cell][i]) * sf[ni + b][i] / a).sum::<f64>().abs();
                    yplus[b] = rho_w * (tau / rho_w).sqrt() * d / v.mu.at(l.temperature);
                }
                let s = &mut sums[cell];
                let yp = if turbulent { yplus[b] } else { 0.0 };
                for (k, v) in [l.shear[0], l.shear[1], l.shear[2], l.heat, l.temperature, yp].into_iter().enumerate() {
                    s[k] += a * v;
                }
                s[6] += a;
            }
        }
        let mean = |k: usize| -> Vec<f64> { sums.iter().map(|s| if s[6] > 0.0 { s[k] / s[6] } else { f64::NAN }).collect() };
        let cell_shear: Vec<f64> = sums.iter().flat_map(|s| (0..3).map(move |k| if s[6] > 0.0 { s[k] / s[6] } else { f64::NAN })).collect();
        fields.extend([(info("Wall shear stress", "Pa", 3), cell_shear), (info("Wall heat flux", "W/m²", 1), mean(3)), (info("Wall temperature", "K", 1), mean(4))]);
        let mut face_fields = vec![mass, (info("Wall shear stress", "Pa", 3), shear), (info("Wall heat flux", "W/m²", 1), heat), (info("Wall temperature", "K", 1), temp)];
        if let (Some(v), Some(s), Some((q, mu_t))) = (self.euler.viscous, self.euler.turbulence.as_ref(), turb) {
            // k and ω as the step left them, the eddy viscosity as it was at the start of the step
            let k: Vec<f64> = (0..n).map(|c| q[c][0] / w[c].rho).collect();
            let omega: Vec<f64> = (0..n).map(|c| q[c][1] / w[c].rho).collect();
            let ratio: Vec<f64> = (0..n).map(|c| mu_t[c] / v.mu.at(w[c].temperature(&gas))).collect();
            fields.extend([
                (info("Turbulent kinetic energy", "m²/s²", 1), k),
                (info("Specific dissipation rate", "1/s", 1), omega),
                (info("Turbulent viscosity", "Pa·s", 1), mu_t.to_vec()),
                (info("Turbulent viscosity ratio", "", 1), ratio),
            ]);
            // with no wall the distance is the number that switches the wall terms off: not shown
            if s.distance.iter().all(|d| *d < 1e29) {
                fields.push((info("Wall distance", "m", 1), s.distance.clone()));
            }
            fields.push((info("Wall y+", "", 1), mean(5)));
            face_fields.push((info("Wall y+", "", 1), yplus));
        }
        (fields, wall, face_fields)
    }

    /// The view with the fields of the state as it is now: on the GPU made from the device's state first, when it has stepped since.
    fn fresh(&self) -> MutexGuard<'_, View> {
        let view = lock(&self.view);
        #[cfg(feature = "gpu")]
        let view = {
            let mut view = view;
            if view.stale {
                self.refresh(&mut view);
            }
            view
        };
        view
    }

    fn field_in<'a>(view: &'a View, name: &str) -> Option<(&'a FieldInfo, &'a [f64])> {
        view.fields.iter().find(|(i, _)| i.name == name).map(|(i, v)| (i, &v[..]))
    }

    fn residuals(&self) -> Vec<Residual> {
        match self.last {
            Some(r) => vec![Residual {
                field: "continuity".into(),
                value: if self.largest > 0.0 { r / self.largest } else { r },
            }],
            None => vec![],
        }
    }

    /// The patches a report on `body` acts on: the patch of that name, or all walls for None.
    fn patches_of(&self, body: &Option<String>) -> Vec<String> {
        match body {
            None => self.walls.clone(),
            Some(name) => vec![name.clone()],
        }
    }

    /// Force (from the pressure relative to the reference, and in viscous flow friction) and
    /// its moment about `origin` on `patches`, N and N·m.
    fn loads(&self, patches: &[String], origin: V3) -> (V3, V3) {
        let ni = self.euler.mesh.n_internal();
        let own = self.euler.mesh.mesh.owner();
        #[cfg(feature = "gpu")]
        if self.gpu_active() {
            // the pressure by each face and the walls' loads come from the device, one set per boundary face that carries flux
            let mut view = lock(&self.view);
            if view.loads.is_none() {
                view.loads = self.device_wall_data();
            }
            let Some(data) = view.loads.as_ref() else { return ([0.0; 3], [0.0; 3]) };
            return self.accumulate(
                patches,
                origin,
                |face| data.pressure(face - ni),
                |face| data.load(face - ni).map_or([0.0; 3], |l| l.shear),
            );
        }
        let view = lock(&self.view);
        self.accumulate(
            patches,
            origin,
            |face| self.euler.prim(own[face]).p,
            |face| view.wall.get(face - ni).copied().flatten().map_or([0.0; 3], |l| l.shear),
        )
    }

    /// The force and the moment about `origin` on the faces of `patches`, from the absolute pressure `pressure` and the shear stress
    /// `shear` of each face (by the face's number).
    fn accumulate(&self, patches: &[String], origin: V3, pressure: impl Fn(usize) -> f64, shear: impl Fn(usize) -> V3) -> (V3, V3) {
        let m = &self.euler.mesh.mesh;
        let (sf, fc) = (m.face_areas(), m.face_centres());
        let (mut f, mut mo) = ([0.0; 3], [0.0; 3]);
        for name in patches {
            let Some(patch) = m.patch(name) else { continue };
            for face in patch.faces() {
                let p = pressure(face) - self.reference_pressure;
                let a = (0..3).map(|i| sf[face][i] * sf[face][i]).sum::<f64>().sqrt();
                let shear = shear(face);
                let df: V3 = std::array::from_fn(|i| p * sf[face][i] + shear[i] * a);
                let r = [
                    fc[face][0] - origin[0],
                    fc[face][1] - origin[1],
                    fc[face][2] - origin[2],
                ];
                for i in 0..3 {
                    f[i] += df[i];
                }
                mo[0] += r[1] * df[2] - r[2] * df[1];
                mo[1] += r[2] * df[0] - r[0] * df[2];
                mo[2] += r[0] * df[1] - r[1] * df[0];
            }
        }
        (f, mo)
    }

    fn nearest_cell(&self, x: V3) -> usize {
        let cc = self.euler.mesh.mesh.cell_centres();
        let d2 = |c: &V3| (0..3).map(|i| (c[i] - x[i]).powi(2)).sum::<f64>();
        (0..cc.len())
            .min_by(|&a, &b| d2(&cc[a]).total_cmp(&d2(&cc[b])))
            .unwrap_or(0)
    }

    fn value_in(view: &View, field: &str, cell: usize, component: usize) -> Option<f64> {
        let (i, v) = GasSolver::field_in(view, field)?;
        let n = i.components.max(1);
        v.get(cell * n + component.min(n - 1)).copied()
    }

    /// Boundary field `name` and its values ([`FieldSource::boundary_values`] layout).
    fn face_field_in<'a>(view: &'a View, name: &str) -> Option<(&'a FieldInfo, &'a [f64])> {
        view.face_fields.iter().find(|(i, _)| i.name == name).map(|(i, v)| (i, &v[..]))
    }

    /// The first cell with a state that is not finite or not positive, as a solver error.
    fn check(&self) -> Result<(), SolverError> {
        let bad = self.euler.cons.iter().position(|c| {
            let w: Prim = super::to_prim(&self.euler.gas, c);
            !(w.rho > 0.0 && w.p > 0.0 && w.rho.is_finite() && w.p.is_finite())
        });
        match bad {
            None => Ok(()),
            Some(c) => Err(self.unphysical(c)),
        }
    }

    /// The error of a flow that became unphysical (negative density or pressure) in cell `c`.
    fn unphysical(&self, c: usize) -> SolverError {
        let mut e = SolverError {
            cell: Some((0, c)),
            position: Some(self.euler.mesh.mesh.cell_centres()[c]),
            ..err(
                format!("the flow became unphysical (negative density or pressure) after {} iterations", self.steps),
                "use the Rusanov flux under Solver (solver.set, flux rusanov), the most dissipative and robust, or refine the mesh where it failed",
            )
        };
        if self.euler.settings.flux != FluxScheme::Rusanov {
            e = e.with_fix("Use the Rusanov flux and run again", "solver.set", serde_json::json!({"method": {"method": "fv_density", "flux": "rusanov"}}));
        }
        e
    }
}

#[cfg(feature = "gpu")]
impl GasSolver {
    /// Run the flow on the GPU (cargo feature `gpu`): the steps go to the device, which keeps the state while the run goes; the host's
    /// copy is read back when someone needs it (the fields of a scene or a report, a restart file, the CPU taking over), and the
    /// forces on the walls come from a few numbers per wall face each step. The numbers are 64-bit. `Err` says in plain words why the
    /// run stays on the CPU: what [`GpuGas::blockers`] names, no adapter, an adapter without 64-bit floats in its shaders or a mesh
    /// that does not fit its memory; a software adapter (a CPU pretending to be a GPU) counts only with `software_ok`. Otherwise the
    /// adapter's name. Call it once the state is set up and before the first step (the state on the device is the host's at the time of the
    /// call; a restart file read later goes onto the device too).
    pub fn use_gpu(&mut self, software_ok: bool) -> Result<String, String> {
        let tried = (|| {
            let blockers = GpuGas::blockers(&self.euler);
            if !blockers.is_empty() {
                return Err(format!("the GPU solver does not have: {}", blockers.join("; ")));
            }
            let ctx = crate::gpu::context().map_err(|e| format!("no GPU found ({e})"))?;
            if !software_ok && ctx.adapter_name.contains("Cpu") {
                return Err(format!("only a software adapter was found ({})", ctx.adapter_name));
            }
            if !ctx.supports(Precision::F64) {
                return Err(format!("{} has no 64-bit floats in its shaders", ctx.adapter_name));
            }
            let dev = GpuGas::new(&self.euler, Precision::F64).map_err(|e| format!("the solver does not go onto {} ({e})", ctx.adapter_name))?;
            Ok((ctx.adapter_name.clone(), dev))
        })();
        match tried {
            Ok((name, dev)) => {
                self.gpu = GpuLink { dev: Mutex::new(Some(dev)), adapter: name.clone(), ..GpuLink::default() };
                self.sync_from_host();
                Ok(name)
            }
            Err(why) => {
                self.gpu = GpuLink { not_used: Some(why.clone()), ..GpuLink::default() };
                Err(why)
            }
        }
    }

    /// Whether the run is on the GPU now.
    pub fn gpu_active(&self) -> bool {
        lock(&self.gpu.dev).is_some()
    }

    /// Go on on the CPU from the state on the device (the run's device failed, or its owner says so): take the state to the host. The run
    /// cannot go on if that fails. `why` is what [`Solver::take_device_note`] and the device label say.
    pub fn gpu_fall_back(&mut self, why: String) {
        let dev = self.gpu.dev.get_mut().unwrap_or_else(|e| e.into_inner()).take();
        if let Some(dev) = dev {
            if let Err(e) = dev.download(&mut self.euler) {
                self.gpu.lost = Some(format!("{why}; {e}"));
            }
        }
        self.gpu.fell_back = Some(why.clone());
        self.gpu.not_used = Some(why);
        self.sync_from_host();
    }

    /// Take the run to the CPU when a reader saw the device fail; stop it when the state could not be read back.
    fn gpu_check(&mut self) -> Result<(), SolverError> {
        let problem = self.gpu.problem.get_mut().unwrap_or_else(|e| e.into_inner()).take();
        if let Some(why) = problem {
            self.gpu_fall_back(format!("the state could not be read from the GPU ({why})"));
        }
        match self.gpu.lost.take() {
            Some(why) => Err(err(format!("the GPU failed and its state could not be read back ({why})"), "start the run again from the last restart file, on the CPU (Solver > Numerics > Device)")),
            None => Ok(()),
        }
    }

    /// The fields made again at the next read.
    fn mark_stale(&mut self) {
        let v = self.view.get_mut().unwrap_or_else(|e| e.into_inner());
        v.stale = true;
        v.loads = None;
    }

    /// One iteration towards a steady state on the device: its residual, or None when the run is on the CPU (the device failed:
    /// the run went there).
    fn gpu_iterate(&mut self) -> Result<Option<f64>, SolverError> {
        let Some(dev) = self.gpu.dev.get_mut().unwrap_or_else(|e| e.into_inner()).as_mut() else { return Ok(None) };
        match dev.iterate(&mut self.euler) {
            Ok(r) => {
                self.mark_stale();
                Ok(Some(r))
            }
            Err(GasFailure::Diverged(GasError::Diverged { cell, .. })) => Err(self.unphysical(cell)),
            Err(GasFailure::Diverged(e)) => Err(err(e.to_string(), "check the boundaries and the mesh")),
            Err(GasFailure::Device(why)) => {
                self.gpu_fall_back(format!("an iteration failed on the GPU ({why})"));
                self.gpu_check()?;
                Ok(None)
            }
        }
    }

    /// One step in time on the device, not past `end`: true when it was taken, false when the run is on the CPU.
    fn gpu_step(&mut self, end: f64) -> Result<bool, SolverError> {
        let Some(dev) = self.gpu.dev.get_mut().unwrap_or_else(|e| e.into_inner()).as_mut() else { return Ok(false) };
        match dev.step(&mut self.euler, end) {
            Ok(_) => {
                self.mark_stale();
                Ok(true)
            }
            Err(GasFailure::Diverged(GasError::Diverged { cell, .. })) => Err(self.unphysical(cell)),
            Err(GasFailure::Diverged(e)) => Err(err(e.to_string(), "use a shorter time step or the Rusanov flux, and check the boundaries and the mesh")),
            Err(GasFailure::Device(why)) => {
                self.gpu_fall_back(format!("a time step failed on the GPU ({why})"));
                self.gpu_check()?;
                Ok(false)
            }
        }
    }

    /// The pressure by each boundary face and the loads of the walls of the state on the device.
    fn device_wall_data(&self) -> Option<WallData> {
        let mut dev = lock(&self.gpu.dev);
        let g = dev.as_mut()?;
        match g.wall_data(&self.euler) {
            Ok(d) => Some(d),
            Err(e) => {
                *lock(&self.gpu.problem) = Some(e);
                None
            }
        }
    }

    /// The state on the device, copied to the host; None on the CPU or when the read fails.
    fn device_state(&self) -> Option<GasSnapshot> {
        let dev = lock(&self.gpu.dev);
        let g = dev.as_ref()?;
        match g.snapshot() {
            Ok(s) => Some(s),
            Err(e) => {
                *lock(&self.gpu.problem) = Some(e);
                None
            }
        }
    }

    /// Make the fields of `view` from the device's state.
    fn refresh(&self, view: &mut View) {
        let snap = {
            let dev = lock(&self.gpu.dev);
            let Some(g) = dev.as_ref() else {
                view.stale = false;
                return;
            };
            g.snapshot()
        };
        match snap {
            Ok(s) => {
                let w = self.euler.prims_of(&s.cons);
                let turb: Turb = s.turbulence.as_ref().map(|(q, m)| (&q[..], &m[..]));
                let made = self.derive(&w, turb);
                view.fields = made.0;
                view.wall = made.1;
                view.face_fields = made.2;
                view.stale = false;
            }
            // the view stays as it was, and stale: the next read tries again
            Err(e) => *lock(&self.gpu.problem) = Some(e),
        }
    }
}

impl FieldSource for GasSolver {
    fn zones(&self) -> Vec<ZoneInfo> {
        vec![ZoneInfo {
            name: self.region.clone(),
            cells: self.euler.mesh.n_cells(),
        }]
    }
    fn names(&self, _: usize) -> Vec<FieldInfo> {
        lock(&self.view).fields.iter().map(|(i, _)| i.clone()).collect()
    }
    fn cell_values(&self, _: usize, name: &str) -> Option<Cow<'_, [f64]>> {
        let view = self.fresh();
        GasSolver::field_in(&view, name).map(|(_, v)| Cow::Owned(v.to_vec()))
    }
    fn boundary_names(&self, _: usize) -> Vec<FieldInfo> {
        lock(&self.view).face_fields.iter().map(|(i, _)| i.clone()).collect()
    }
    fn boundary_values(&self, _: usize, name: &str) -> Option<Cow<'_, [f64]>> {
        let view = self.fresh();
        GasSolver::face_field_in(&view, name).map(|(_, v)| Cow::Owned(v.to_vec()))
    }
    fn cell_mask(&self, _: usize) -> Cow<'_, [CellType]> {
        Cow::Owned(vec![CellType::Active; self.euler.mesh.n_cells()])
    }
    fn mesh_view(&self, _: usize) -> MeshView<'_> {
        MeshView::Poly {
            mesh: &self.euler.mesh.mesh,
            transform: Transform::default(),
        }
    }
}

impl Checkpointable for GasSolver {
    fn save(&self, w: &mut Writer) {
        w.u64("cells", self.euler.cons.len() as u64);
        w.u64("steps", self.steps as u64);
        w.f64("largest", self.largest);
        w.f64("time", self.euler.time);
        // the Runge-Kutta steps taken: a run in time takes several of them for each step of the run, and the first
        // ones are first order
        w.u64("rk_steps", self.euler.steps as u64);
        // on the GPU the state is the device's
        #[cfg(feature = "gpu")]
        let device = self.device_state();
        #[cfg(not(feature = "gpu"))]
        let device: Option<()> = None;
        #[cfg(feature = "gpu")]
        let (cons, turb): (&[Cons], Turb) = match (&device, &self.euler.turbulence) {
            (Some(d), t) => (&d.cons[..], t.as_ref().and(d.turbulence.as_ref().map(|(q, m)| (&q[..], &m[..])))),
            (None, t) => (&self.euler.cons[..], t.as_ref().map(|s| (&s.q[..], &s.mu_t[..]))),
        };
        #[cfg(not(feature = "gpu"))]
        let (cons, turb): (&[Cons], Turb) = {
            let _ = device;
            (&self.euler.cons[..], self.euler.turbulence.as_ref().map(|s| (&s.q[..], &s.mu_t[..])))
        };
        let flat: Vec<f64> = cons.iter().flatten().copied().collect();
        w.f64s("conserved", &flat);
        if let Some((q, mu_t)) = turb {
            let q: Vec<f64> = q.iter().flatten().copied().collect();
            w.f64s("turbulence", &q);
            // the eddy viscosity the next time step is sized with (that of the last step's start)
            w.f64s("turbulence_viscosity", mu_t);
        }
    }

    fn load(&mut self, r: &mut Reader) -> Result<(), CheckpointError> {
        let cells = r.u64("cells")? as usize;
        if cells != self.euler.cons.len() {
            return Err(CheckpointError::Mismatch(format!(
                "the restart has {cells} cells, the mesh {}",
                self.euler.cons.len()
            )));
        }
        let flat = r.f64s("conserved")?;
        if flat.len() != 5 * cells {
            return Err(CheckpointError::Mismatch(
                "the restart's conserved variables do not fit the mesh".into(),
            ));
        }
        for (c, v) in self.euler.cons.iter_mut().zip(flat.as_chunks::<5>().0) {
            c.copy_from_slice(v);
        }
        // a restart of a run without the turbulence model keeps the model's start values
        if self.euler.turbulence.is_some() && r.has("turbulence") {
            let q = r.f64s("turbulence")?;
            if q.len() != 2 * cells {
                return Err(CheckpointError::Mismatch("the restart's turbulence variables do not fit the mesh".into()));
            }
            if let Some(s) = self.euler.turbulence.as_mut() {
                for (c, v) in s.q.iter_mut().zip(q.as_chunks::<2>().0) {
                    c.copy_from_slice(v);
                }
            }
        }
        // the eddy viscosity sets the next time step: the file's, so the run goes on as it would have
        // (a file without it, or without the model's variables: the loaded state's own)
        if self.euler.turbulence.is_some() {
            let saved = if r.has("turbulence_viscosity") { r.f64s("turbulence_viscosity")? } else { Vec::new() };
            let fresh = if saved.len() == cells { None } else { self.euler.turbulence_outputs().map(|o| o.mu_t) };
            if let Some(s) = self.euler.turbulence.as_mut() {
                s.mu_t = fresh.unwrap_or(saved);
            }
        }
        self.steps = r.u64("steps")? as usize;
        // a steady run takes one iteration for each step; files from before the count was kept have the steps of the run
        self.euler.steps = if r.has("rk_steps") { r.u64("rk_steps")? as usize } else { self.steps };
        self.largest = r.f64("largest")?;
        // files written before runs in time have no time
        self.euler.time = if r.has("time") { r.f64("time")? } else { 0.0 };
        // the state on the device is the file's from here on
        #[cfg(feature = "gpu")]
        {
            let uploaded = lock(&self.gpu.dev).as_ref().map(|g| g.upload(&self.euler));
            if let Some(Err(e)) = uploaded {
                self.gpu_fall_back(format!("the restart's state could not be put on the GPU ({e})"));
            }
        }
        self.sync_fields();
        Ok(())
    }
}

impl Solver for GasSolver {
    fn name(&self) -> String {
        let flux = match self.euler.settings.flux {
            FluxScheme::Hllc => "HLLC",
            FluxScheme::Hlle => "HLLE",
            FluxScheme::Rusanov => "Rusanov",
            FluxScheme::AusmPlusUp => "AUSM+-up",
        };
        let flow = match (self.euler.viscous.is_some(), self.euler.turbulence.is_some()) {
            (false, _) => "Euler",
            (true, false) => "Navier–Stokes, laminar",
            (true, true) => "Navier–Stokes, k-ω SST",
        };
        let time = if self.transient { "transient" } else { "steady" };
        format!("Finite volume, density-based ({flow}, {flux} flux), {time}")
    }
    fn time(&self) -> f64 {
        if self.transient {
            self.euler.time
        } else {
            self.steps as f64
        }
    }
    fn max_dt(&self) -> Option<f64> {
        // the largest stable global time step of the explicit scheme
        #[cfg(feature = "gpu")]
        if self.transient {
            if let Some(g) = lock(&self.gpu.dev).as_mut() {
                return match g.min_time_step(&self.euler) {
                    Ok(dt) => Some(dt).filter(|d| d.is_finite() && *d > 0.0),
                    Err(e) => {
                        *lock(&self.gpu.problem) = Some(e);
                        None
                    }
                };
            }
        }
        self.transient.then(|| self.euler.local_time_steps().into_iter().fold(f64::INFINITY, f64::min)).filter(|d| d.is_finite() && *d > 0.0)
    }
    fn begin_step(&mut self, dt: f64) -> Result<(), SolverError> {
        self.dt = dt;
        Ok(())
    }
    fn outer_iter(&mut self, _bodies: &[RigidBodyState]) -> Result<OuterInfo, SolverError> {
        #[cfg(feature = "gpu")]
        self.gpu_check()?;
        if self.transient {
            // advance by the run's time step in sub-steps of the stable time step
            let end = self.euler.time + self.dt;
            while self.euler.time < end * (1.0 - 1e-12) - 1e-300 {
                self.euler.settings.limiter = if self.euler.steps < self.first_order || self.euler.time < self.first_order_time { Limiter::FirstOrder } else { self.limiter };
                #[cfg(feature = "gpu")]
                if self.gpu_step(end)? {
                    continue;
                }
                self.euler.step(end).map_err(|e| err(e.to_string(), "use a shorter time step or the Rusanov flux, and check the boundaries and the mesh"))?;
            }
            // on the device a step that leaves a cell unphysical has said so
            #[cfg(feature = "gpu")]
            let on_device = self.gpu_active();
            #[cfg(not(feature = "gpu"))]
            let on_device = false;
            if !on_device {
                self.check()?;
            }
            self.last = None;
            return Ok(OuterInfo { residuals: Vec::new(), converged: true });
        }
        self.euler.settings.limiter = if self.steps < self.first_order {
            Limiter::FirstOrder
        } else {
            self.limiter
        };
        #[cfg(feature = "gpu")]
        let on_device = self.gpu_iterate()?;
        #[cfg(not(feature = "gpu"))]
        let on_device: Option<f64> = None;
        let r = match on_device {
            Some(r) => r,
            None => {
                let r = self
                    .euler
                    .iterate()
                    .map_err(|e| err(e.to_string(), "check the boundaries and the mesh"))?;
                self.check()?;
                r
            }
        };
        // normalised by the largest so far, as in Euler::converge
        self.largest = self.largest.max(r);
        self.last = Some(r);
        Ok(OuterInfo {
            residuals: self.residuals(),
            converged: true,
        })
    }
    fn end_step(&mut self) -> Result<StepInfo, SolverError> {
        self.steps += 1;
        self.sync_fields();
        Ok(StepInfo {
            time: self.time(),
            cfl_flow: None,
            cfl_iface: None,
            residuals: self.residuals(),
            outer_iters: 1,
        })
    }
    fn fields(&self) -> &dyn FieldSource {
        self
    }
    fn sample(&self, reports: &[ReportSpec]) -> Vec<Sample> {
        let t = self.time();
        let vol = self.euler.mesh.mesh.cell_volumes();
        reports
            .iter()
            .filter_map(|r| {
                let (value, unit): (f64, String) = match &r.quantity {
                    ReportQuantity::SurfaceHeight { .. } => return None,
                    ReportQuantity::Force { body, direction } => {
                        let (f, _) = self.loads(&self.patches_of(body), [0.0; 3]);
                        let n = direction.iter().map(|d| d * d).sum::<f64>().sqrt().max(1e-300);
                        ((0..3).map(|i| f[i] * direction[i] / n).sum(), "N".into())
                    }
                    ReportQuantity::Moment { body, axis, origin } => {
                        let (_, m) = self.loads(&self.patches_of(body), *origin);
                        let n = axis.iter().map(|d| d * d).sum::<f64>().sqrt().max(1e-300);
                        ((0..3).map(|i| m[i] * axis[i] / n).sum(), "N·m".into())
                    }
                    ReportQuantity::FieldAt {
                        field,
                        point,
                        component,
                    } => {
                        let c = self.nearest_cell(*point);
                        let view = self.fresh();
                        (GasSolver::value_in(&view, field, c, *component)?, GasSolver::field_in(&view, field)?.0.unit.clone())
                    }
                    ReportQuantity::SurfaceAverage {
                        field,
                        surface,
                        component,
                    } => {
                        let m = &self.euler.mesh.mesh;
                        let patch = m.patch(surface)?;
                        let (sf, own) = (m.face_areas(), m.owner());
                        let ni = self.euler.mesh.n_internal();
                        let view = self.fresh();
                        // a wall field on its faces, any other field from the cells by them
                        let on_face = GasSolver::face_field_in(&view, field);
                        let (mut s, mut a) = (0.0, 0.0);
                        for face in patch.faces() {
                            let area = sf[face].iter().map(|x| x * x).sum::<f64>().sqrt();
                            let v = match on_face {
                                Some((i, v)) => {
                                    let n = i.components.max(1);
                                    v[(face - ni) * n + component.min(&(n - 1))]
                                }
                                None => GasSolver::value_in(&view, field, own[face], *component)?,
                            };
                            if v.is_finite() {
                                s += area * v;
                                a += area;
                            }
                        }
                        let unit = match on_face {
                            Some((i, _)) => i.unit.clone(),
                            None => GasSolver::field_in(&view, field)?.0.unit.clone(),
                        };
                        (s / a.max(1e-300), unit)
                    }
                    ReportQuantity::VolumeAverage { field, component, .. }
                    | ReportQuantity::VolumeIntegral { field, component, .. } => {
                        let view = self.fresh();
                        let (mut s, mut v) = (0.0, 0.0);
                        for (c, &dv) in vol.iter().enumerate() {
                            s += dv * GasSolver::value_in(&view, field, c, *component)?;
                            v += dv;
                        }
                        match r.quantity {
                            ReportQuantity::VolumeAverage { .. } => {
                                (s / v.max(1e-300), GasSolver::field_in(&view, field)?.0.unit.clone())
                            }
                            _ => (s, String::new()),
                        }
                    }
                };
                Some(Sample {
                    id: r.id.clone(),
                    t,
                    value,
                    unit,
                })
            })
            .collect()
    }
    fn body_loads(&self) -> Vec<BodyLoads> {
        self.bodies
            .iter()
            .map(|patches| {
                let (force, moment) = self.loads(patches, [0.0; 3]);
                BodyLoads { force, moment }
            })
            .collect()
    }
    #[cfg(feature = "gpu")]
    fn device_label(&self) -> Option<String> {
        if self.gpu_active() {
            Some(format!("GPU, {}, 64-bit numbers", self.gpu.adapter))
        } else {
            self.gpu.not_used.as_ref().map(|why| format!("CPU (GPU not used: {why})"))
        }
    }
    #[cfg(feature = "gpu")]
    fn take_device_note(&mut self) -> Option<String> {
        self.gpu.fell_back.take().map(|why| format!("the run goes on the CPU from here: {why}"))
    }
}
