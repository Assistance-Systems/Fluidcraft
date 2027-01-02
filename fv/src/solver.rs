// SPDX-License-Identifier: AGPL-3.0-or-later
//! The finite-volume solver behind the shared [`fluidcraft_case::Solver`] contract, so the run
//! engine, Studio, the MCP server, reports and checkpoints drive it like the LBM solver.
//!
//! Steady physics: each step is one SIMPLEC iteration (pseudo time counts iterations), and the
//! run engine's stopping criteria decide when the residuals are low enough. Transient physics:
//! each step is a PIMPLE time step with BDF2, the outer iterations of [`Solver::outer_iter`]
//! being the SIMPLEC iterations inside it.
//!
//! Boundaries are bound by name: a mesh patch takes the case boundary that lists it among its
//! surfaces (or has its name); a part's surface that no boundary takes is a no-slip wall, as
//! the case's check says. Slip walls and symmetry planes must be normal to a coordinate
//! axis for now. Pressures and forces are reported in Pa and N using the
//! material's density. Inlets bring the turbulence their boundary gives (automatic: 1 % and
//! ν_t/ν = 10).
//!
//! Fields for scenes: velocity and pressure; with a turbulence model also k, ω, ε, the
//! turbulent viscosity and its ratio, the wall distance and the y+ of wall cells; on wall faces
//! the wall shear stress and y+ ([`FieldSource::boundary_values`]). A non-Newtonian fluid adds
//! its viscosity and shear rate ([`crate::viscosity`]).
//!
//! Large-eddy and detached-eddy simulation ([`crate::scale_resolving`]) run transient with
//! low-dissipation convection of momentum, an automatic time step from the Courant number
//! ([`Solver::max_dt`]) and time statistics (mean velocity and pressure, RMS, resolved Reynolds
//! stresses; [`crate::stats`]), which any transient run can switch on.
//!
//! Solids that conduct heat (conjugate heat transfer, [`crate::cht`]) are solved after the
//! fluid in every outer iteration and are zones of their own after the fluid's, with their
//! temperature, and on their boundary faces the heat flux out of them and their temperature.

#![allow(clippy::result_large_err)]

use crate::simple::{FlowBc, Settings, Simple};
use crate::{FvMesh, V3};

/// An inlet whose turbulence comes from a table: its patch, the table's columns, the velocity
/// there and the peak speed.
type TurbulenceInlet = (String, fluidcraft_case::given::TurbulenceProfile, std::sync::Arc<dyn Fn(V3) -> V3 + Send + Sync>, f64);
use fluidcraft_case::given::{Second, Values};
use fluidcraft_case::checkpoint::{CheckpointError, Checkpointable, Reader, Writer};
use fluidcraft_case::field::{CellType, FieldInfo, FieldSource, MeshView, ZoneInfo};
use fluidcraft_case::motion::{RigidBodyState, Transform};
use fluidcraft_case::setup::{BoundaryKind, Initial, InletGiven, InletTurbulence, Phases, Setup, Time, Turbulence, WallTreatment};
use fluidcraft_case::solver::{
    BodyLoads, OuterInfo, ReportQuantity, ReportSpec, Residual, Sample, Solver, SolverError, StepInfo, SurfaceLoad,
};
use fluidcraft_case::NodePath;
use fluidcraft_mesh::{PatchKind, PolyMesh};
use std::borrow::Cow;

/// Steady iterations with the convection gradient limited on any mesh (see
/// [`Simple::limit_convection`](crate::simple::Simple::limit_convection)).
pub const LIMITED_START: usize = 60;

/// Outer iterations of a transient step stop when all residuals are below this, unless the run
/// sets another limit ([`Solver::set_inner_tolerance`]).
const STEP_TOLERANCE: f64 = 1e-5;

/// How a run convects momentum. With a turbulence model the wall cells hold the steep
/// near-wall profile, and in thinned prism layers on a curved wall the linear-upwind
/// extrapolation along a cell's long side multiplies the gradient's error from that profile:
/// the default sphere at Re 1.1e6 (first cell at y⁺ 30) diverged on its first unlimited steady
/// iteration and within five transient steps. The per-face TVD scheme keeps each face value
/// between the upwind and the linearly interpolated one and runs both; a cell-wise
/// Barth–Jespersen limit also runs, but closes the wake far too early (C_D 0.06 against 0.16 to
/// 0.18). On the backward-facing step it moves reattachment by 0.25 %
/// (validation/fv-backstep/README.md). It has one share for the whole velocity, made of slopes
/// that nothing has held back before it ([`crate::ops::velocity_shares`]). Laminar runs keep
/// linear upwind, with the gradient limited in the cells beside a bend that would carry the change
/// across a layer along it ([`FvMesh::overreaching`](crate::FvMesh::overreaching)).
fn momentum_convection(turbulent: bool) -> crate::ops::Convection {
    if turbulent {
        crate::ops::Convection::LimitedLinear
    } else {
        crate::ops::Convection::LinearUpwind
    }
}

pub struct FvSolver {
    pub flow: Simple,
    /// What the last restart did when the turbulence model had been changed since the file was written (words for the run's notes; empty otherwise).
    pub handover_notes: Vec<String>,
    region: String,
    /// The tree node of the region's physics ("physics/Fluid"), for the fixes of errors.
    physics_node: String,
    rho: f64,
    transient: bool,
    /// Steady: SIMPLEC iterations done. Transient: steps done.
    steps: usize,
    outer: usize,
    last: Option<crate::simple::Residuals>,
    /// Wall patches of each body, in the order of `setup.bodies`.
    body_patches: Vec<Vec<String>>,
    /// Centre of gravity of each body (from the case, then from the latest body states).
    body_cg: Vec<V3>,
    wall_patches: Vec<String>,
    velocity: Vec<f64>,
    pressure: Vec<f64>,
    /// Turbulence and wall fields of the cells, for [`FieldSource`].
    cell_fields: Vec<(FieldInfo, Vec<f64>)>,
    /// Fields on boundary faces (wall shear stress, wall y+).
    face_fields: Vec<(FieldInfo, Vec<f64>)>,
    /// Distance of each cell centre from the nearest no-slip wall, m.
    wall_distance: Vec<f64>,
    /// An overset body mesh that follows the bodies (see [`FvSolver::with_overset_motion`]).
    overset: Option<Box<dyn crate::constraint::BodyMeshMotion>>,
    /// ρ c_p of the fluid when the energy equation runs (heat fluxes in W/m² are ρ c_p times
    /// the kinematic ones), and the units of the passive scalars.
    heat: Heat,
    /// Time statistics of a transient run (LES and DES, or when switched on).
    pub stats: Option<crate::stats::TimeStatistics>,
    /// The automatic time step of an LES or DES (Courant number), for [`Solver::max_dt`].
    auto_dt: Option<f64>,
    /// The outer iterations of a transient step stop when the residuals are below this.
    step_tolerance: f64,
    /// Synthetic eddies of the inlets (LES and DES with synthetic inflow turbulence).
    inlet_eddies: Vec<InletEddies>,
    /// The mesh as it came when periodic pairs or interfaces were joined: what scenes draw
    /// ([`crate::periodic::DisplayMesh`]).
    display: Option<crate::periodic::DisplayMesh>,
    /// Rotating walls and frozen-rotor frames ([`crate::mrf`]).
    rotation: crate::mrf::Rotation,
    /// Solids that conduct heat with the fluid (conjugate heat transfer), and what building
    /// them noted.
    cht: Option<crate::cht::Cht>,
    solid_notes: Vec<String>,
    /// Boundary values that follow a function ([`crate::functions`]): why one has no value any
    /// more, and what each gives at the start.
    functions: crate::functions::Trouble,
    function_notes: Vec<String>,
    /// The gas mixture and variable density, if the physics has them ([`crate::species`]).
    gases: Option<crate::species::GasRun>,
    /// A rotating zone that turns as a sliding mesh ([`crate::interface::case`]).
    sliding: Option<crate::interface::case::SlidingZone>,
    /// Steady iterations that limit the convection gradient (the robust start).
    start_iterations: usize,
    /// The mesh is made of tetrahedra: the convection gradient stays limited for the whole run
    /// (see [`FvSolver::new`]).
    tetrahedral: bool,
    /// The time discretisation of a run in time: BDF2 unless the numerics ask for first order.
    time_scheme: crate::ops::TimeScheme,
    /// The solver's own numerics, as built: what a value you hand back returns to.
    own_numerics: Option<OwnNumerics>,
    /// The cells that limit a time step ([`crate::scale_resolving::away_from_walls`]), once asked for.
    limiting: std::sync::OnceLock<Vec<bool>>,
    /// An LES resolves the eddies in the thin cells at walls too: they count for its Courant number.
    les: bool,
    /// The physics' fires, if it has any ([`crate::fire`]).
    fire: Option<crate::fire::FireRun>,
    /// The reactions of the gas mixture, if it has any ([`crate::combustion`]).
    reactions: Option<crate::combustion::ReactionRun>,
    /// Age of air, humidity and comfort, if the physics asks for them ([`crate::ventilation`]).
    ventilation: Option<crate::ventilation::VentilationRun>,
    /// Mixing planes between blade rows ([`crate::mixing`]).
    mixing: Option<crate::mixing::case::MixingPlanes>,
    /// The liquid film on the walls, if the physics has one ([`crate::film`]).
    film: Option<crate::film::FilmLink>,
    /// Broadband noise sources, if the physics asks for them ([`crate::broadband`]).
    broadband: Option<crate::broadband::BroadbandRun>,
    /// The sun's heat on the walls, if the physics has a solar load ([`crate::solar`]).
    solar: Option<crate::solar::SolarRun>,
    /// The run on the GPU, when [`FvSolver::use_gpu`] asked for it.
    #[cfg(feature = "gpu")]
    gpu: GpuLink,
}

/// The device side of a run on the GPU ([`FvSolver::use_gpu`]): the solver of the flow
/// ([`crate::gpu::GpuSimple`]) is made at the first step (a run in time needs its time level
/// from the host first) and keeps the flow while the run goes; the host's copy is read back at
/// the end of every step, which is what scenes, reports, forces and restart files see.
#[cfg(feature = "gpu")]
#[derive(Default)]
struct GpuLink {
    /// What the run was asked for: the device and the arithmetic.
    wanted: Option<GpuWanted>,
    /// The operators and the uploaded mesh, while no solver is made on them.
    parked: Option<crate::gpu::FvDevice>,
    /// The solver on the device.
    dev: Option<crate::gpu::GpuSimple>,
    /// The device is ahead of the host's fields (an iteration ran since the last read-back).
    ahead: bool,
    /// Why the run went back to the CPU, until [`FvSolver::take_gpu_fallback`] takes it.
    fell_back: Option<String>,
    /// The adapter the flow runs on.
    adapter: String,
    /// Why the GPU was asked for and is not used (what the run says it runs on).
    not_used: Option<String>,
}

#[cfg(feature = "gpu")]
struct GpuWanted {
    mixed: bool,
}

/// The numerics a finite-volume solver was built with (the automatic ones).
#[derive(Clone, Copy, Debug)]
struct OwnNumerics {
    convection: crate::ops::Convection,
    alpha_u: f64,
    alpha_p: f64,
    non_orth_correctors: usize,
    scalar_relax: f64,
    turbulence: Option<f64>,
}

/// The synthetic eddies of one inlet ([`crate::sem`]): fluctuations added to its steady
/// velocity at every time step.
struct InletEddies {
    /// Index of the inlet's mesh patch.
    patch: usize,
    /// The steady inflow velocity, m/s.
    mean: V3,
    eddies: crate::sem::SyntheticEddies,
}

/// Synthetic eddies for the inlets `inlets` (patch name, steady velocity, turbulence intensity,
/// length scale): eddies of the inlet's length scale, but at least two of its faces across,
/// as a grid carries no smaller ones.
fn inlet_eddies(m: &FvMesh, inlets: &[(String, V3, f64, f64)]) -> Vec<InletEddies> {
    let (fc, fa) = (m.mesh.face_centres(), m.mesh.face_areas());
    let norm = |v: V3| (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
    inlets
        .iter()
        .filter_map(|(name, v, intensity, length)| {
            let patch = m.mesh.patches().iter().position(|p| &p.name == name)?;
            let faces = m.mesh.patches()[patch].faces();
            let centres: Vec<V3> = faces.clone().map(|f| fc[f]).collect();
            let face = faces.map(|f| norm(fa[f]).sqrt()).fold(0.0, f64::max);
            let speed = norm(*v);
            let direction = if speed > 0.0 { *v } else { [1.0, 0.0, 0.0] };
            let sigma = length.max(2.0 * face);
            let seed = 0x5EED_0000 + patch as u64;
            let eddies = crate::sem::SyntheticEddies::new(&centres, direction, speed, *intensity, sigma, seed);
            Some(InletEddies { patch, mean: *v, eddies })
        })
        .collect()
}

/// An inlet's velocity as a function of time and the face centre (a speed that follows a table).
type TimedVelocity = std::sync::Arc<dyn Fn(f64, V3) -> V3 + Send + Sync>;

/// What the solver needs to report heat and scalars in the case's units.
#[derive(Clone, Debug, Default)]
struct Heat {
    rho_cp: Option<f64>,
    units: Vec<(String, String)>,
}

/// A value or a flux that follows a function, as the scalar's condition at the start and, when it
/// changes in time, for every time step after ([`Simple::follow_time_scalar`],
/// [`Simple::follow_time_flux`]).
struct ScalarFunction {
    patch: String,
    of: crate::functions::OnPatch,
    /// What the case's value is divided by for the solver's (ρ c_p for a heat flux).
    per: f64,
    flux: bool,
}

impl ScalarFunction {
    fn at(&self) -> impl Fn(f64, V3) -> f64 + Send + Sync + 'static {
        let (of, per) = (self.of.clone(), self.per);
        move |t, x| of.at(t, x) / per
    }

    fn condition(&self) -> crate::scalar::ScalarBc {
        let f = self.at();
        let at = std::sync::Arc::new(move |x| f(0.0, x));
        if self.flux { crate::scalar::ScalarBc::FluxProfile(at) } else { crate::scalar::ScalarBc::Profile(at) }
    }

    /// Let scalar `i` of `flow` follow it in time, when it changes.
    fn follow(self, flow: &mut Simple, i: usize) -> Result<(), String> {
        if !self.of.in_time() {
            return Ok(());
        }
        let f = self.at();
        if self.flux { flow.follow_time_flux(i, &self.patch, f) } else { flow.follow_time_scalar(i, &self.patch, f) }
    }
}

/// Switch on the energy equation, the passive scalars and buoyancy of physics `phys`, with
/// the boundary conditions of `boundaries` (mesh patch, case boundary) of the region at `node`,
/// whose values may follow `functions`.
#[allow(clippy::too_many_arguments)]
fn add_heat_and_scalars(
    flow: &mut Simple,
    phys: &fluidcraft_case::setup::Continuum,
    mat: &fluidcraft_case::setup::Material,
    boundaries: &[(String, fluidcraft_case::setup::Boundary)],
    functions: &mut crate::functions::Functions,
    node: &str,
    pnode: &str,
) -> Result<Heat, SolverError> {
    use crate::scalar::{Buoyancy, BuoyancyTerm, ScalarBc, ScalarSpec};
    use fluidcraft_case::setup::ThermalBc;
    let mut heat = Heat::default();
    let mut terms = Vec::new();
    let needs_gravity = |what: &str| {
        err(
            format!("{what} needs gravity"),
            pnode,
            "switch gravity on in the physics, or switch the buoyancy off",
        )
    };
    let add = |flow: &mut Simple, spec: ScalarSpec| flow.add_scalar(spec).map_err(|e| err(e, pnode, "check the boundaries"));
    if let Some(e) = &phys.energy {
        let th = mat.thermal.ok_or_else(|| {
            err(
                format!("material {} has no heat properties (specific heat, conductivity, expansion)", mat.name),
                pnode,
                "give the material its heat properties, or use a built-in one (air, water, sea water)",
            )
        })?;
        let rho_cp = mat.density * th.specific_heat;
        let mut spec = ScalarSpec::temperature(mat.nu(), mat.prandtl().unwrap_or(0.71), e.initial_temperature);
        spec.turbulent_number = e.turbulent_prandtl;
        // walls whose temperature follows a case table in time
        let mut timed: Vec<(String, fluidcraft_case::given::TimeTable)> = Vec::new();
        let mut follow: Vec<ScalarFunction> = Vec::new();
        for (patch, b) in boundaries {
            // a symmetry plane is a mirror: no heat crosses it whatever is set (a slip wall is a
            // wall for heat: it takes a temperature or a flux, and is adiabatic without one)
            if matches!(b.kind, BoundaryKind::Symmetry) {
                continue;
            }
            // a temperature or a heat flux from a function of the position and the time
            let bnode = format!("{node}/boundaries/{}", b.name);
            if let Some(of) = functions.on(&flow.m.mesh, patch, b, "thermal.value", &bnode)? {
                let flux = matches!(b.thermal, Some(ThermalBc::HeatFlux { .. }));
                if b.thermal.is_some_and(|t| t.outside_resistance(b.thin_wall).is_some()) {
                    return Err(err(format!("boundary {}: a temperature behind a thin wall follows no function", b.name), &bnode, "take the thin wall off, or give the temperature as a number (boundary.function with expression null)"));
                }
                let least = of.range(&flow.m.mesh).0;
                if !flux && least <= 0.0 {
                    return Err(err(format!("boundary {}: its temperature function gives {least:.2} K somewhere at the start", b.name), &bnode, "temperatures are in kelvin and above zero: 20 °C is 293.15 K"));
                }
                let f = ScalarFunction { patch: patch.clone(), of, per: if flux { rho_cp } else { 1.0 }, flux };
                spec = spec.bc(patch, f.condition());
                follow.push(f);
                continue;
            }
            // a convection, or a temperature behind a thin wall: the resistances in series
            let bc = match b.heat_condition() {
                // a wall's temperature from a table of points over its surface, or in time
                Some(ThermalBc::Temperature { .. }) if b.thin_wall.is_none() && b.tables.temperature_profile.is_some() => {
                    let p = b.tables.temperature_profile.as_ref().expect("checked");
                    let (points, method) = (p.table.points().map_err(|e| err(e, pnode, "check the table of the wall's temperature (boundary.temperature_profile)"))?.clone(), p.method);
                    ScalarBc::Profile(std::sync::Arc::new(move |x| points.at(x, method)[0]))
                }
                Some(ThermalBc::Temperature { value }) if b.thin_wall.is_none() && b.tables.temperature.is_some() => {
                    let tt = b.tables.temperature.clone().expect("checked");
                    if !tt.is_baked() {
                        return Err(err(format!("boundary {}: its temperature follows table \"{}\", whose rows were not read", b.name, tt.name), pnode, "the table is read when the run starts from the case's tables (Tools > Tables)"));
                    }
                    let first = tt.at(0.0).unwrap_or(value);
                    timed.push((patch.clone(), tt));
                    ScalarBc::Value(first)
                }
                Some(t) if t.outside_resistance(b.thin_wall).is_some() => {
                    let (h, ambient) = t.outside_resistance(b.thin_wall).unwrap_or_default();
                    ScalarBc::Convection { h: h / rho_cp, ambient }
                }
                Some(ThermalBc::Convection { .. }) => continue,
                Some(ThermalBc::Temperature { value }) => ScalarBc::Value(value),
                Some(ThermalBc::HeatFlux { value }) => ScalarBc::Flux(value / rho_cp),
                Some(ThermalBc::Adiabatic) => ScalarBc::Flux(0.0),
                None => continue,
            };
            spec = spec.bc(patch, bc);
        }
        let i = add(flow, spec)?;
        for (patch, tt) in timed {
            flow.follow_time_scalar(i, &patch, move |t, _| tt.at(t).unwrap_or(0.0)).map_err(|e| err(e, pnode, "check the mesh patches"))?;
        }
        for f in follow {
            f.follow(flow, i).map_err(|e| err(e, pnode, "check the mesh patches"))?;
        }
        heat.rho_cp = Some(rho_cp);
        if e.buoyancy {
            if phys.gravity.is_none() {
                return Err(needs_gravity("buoyancy"));
            }
            terms.push(BuoyancyTerm { scalar: i, beta: th.expansion, reference: e.reference() });
        }
    }
    for ps in &phys.scalars {
        let mut spec = ScalarSpec::passive(&ps.name, ps.diffusivity, ps.initial);
        spec.turbulent_number = ps.turbulent_schmidt;
        if ps.fraction {
            spec.bounds = Some((0.0, 1.0));
        }
        let mut follow: Vec<ScalarFunction> = Vec::new();
        for (patch, b) in boundaries {
            // (a mirror passes no scalar; a slip wall is a wall for scalars, as for heat)
            if matches!(b.kind, BoundaryKind::Symmetry) {
                continue;
            }
            if let Some(c) = b.scalars.iter().find(|c| c.scalar == ps.name) {
                let bnode = format!("{node}/boundaries/{}", b.name);
                if let Some(of) = functions.on(&flow.m.mesh, patch, b, &fluidcraft_case::function::scalar_field(&c.scalar), &bnode)? {
                    let f = ScalarFunction { patch: patch.clone(), of, per: 1.0, flux: c.flux };
                    spec = spec.bc(patch, f.condition());
                    follow.push(f);
                    continue;
                }
                spec = spec.bc(patch, if c.flux { ScalarBc::Flux(c.value) } else { ScalarBc::Value(c.value) });
            }
        }
        let i = add(flow, spec)?;
        for f in follow {
            f.follow(flow, i).map_err(|e| err(e, pnode, "check the mesh patches"))?;
        }
        heat.units.push((ps.name.clone(), ps.unit.clone()));
        if let Some(beta) = ps.expansion {
            if phys.gravity.is_none() {
                return Err(needs_gravity(&format!("the buoyancy of scalar {}", ps.name)));
            }
            terms.push(BuoyancyTerm { scalar: i, beta, reference: ps.initial });
        }
    }
    if !terms.is_empty() {
        let gravity = phys.gravity.unwrap_or_default();
        flow.set_buoyancy(Buoyancy { gravity, terms }).map_err(|e| err(e, pnode, "check the physics"))?;
    }
    Ok(heat)
}

/// Add the forces of region `reg`'s physics zones (porous media, propeller disks, rotating
/// frames, vegetation) to `flow` as momentum sources ([`crate::sources`]), with what vegetation
/// does to the turbulence and the heat ([`crate::vegetation`]). `phys` is the region's physics.
fn add_zones(
    flow: &mut Simple,
    reg: &fluidcraft_case::setup::Region,
    node: &str,
    mat: &fluidcraft_case::setup::Material,
    phys: &fluidcraft_case::setup::Continuum,
) -> Result<(), SolverError> {
    use fluidcraft_case::zones::ZoneModel;
    let mut leaves = Vec::new();
    // the temperature the plants cool, if it is solved
    let heat = flow.scalar_index("T").zip(mat.thermal.map(|th| mat.density * th.specific_heat));
    for z in reg.zones.iter() {
        let znode = format!("{node}/zones/{}", z.name);
        if let Some(p) = z.problem() {
            return Err(err(p, &znode, "fix the zone's settings"));
        }
        // (a sliding zone's cells turn instead: crate::interface::case)
        if crate::interface::case::slides(z) {
            continue;
        }
        // plants, which cells they fill in part take in part
        if let ZoneModel::Vegetation(v) = &z.model {
            let l = crate::vegetation::Leaves::from_zone(z, v, &flow.m, fluidcraft_case::vegetation::up(phys.gravity)).map_err(|e| err(e, &znode, "move the zone into the flow"))?;
            leaves.push(if heat.is_some() { l } else { l.without_heat() });
            continue;
        }
        let cells = crate::sources::cells_in(&flow.m, &z.shape);
        if cells.is_empty() {
            return Err(err(
                format!("physics zone {} holds no cell centre", z.name),
                &znode,
                "make the zone larger or refine the mesh in it",
            ));
        }
        // each model builds its source from the zone, its cells, the mesh and the material
        let source: Result<Box<dyn crate::sources::MomentumSource>, SolverError> = match &z.model {
            ZoneModel::Porous(_) => crate::porous::zone_source(z, cells, &flow.m, reg, mat).map_err(|e| err(e, &znode, "fix the zone's settings")),
            ZoneModel::ActuatorDisk(d) if d.mode == fluidcraft_case::zones::DiskMode::BladeElement => crate::blade_element::BladeDisk::build(&z.name, &z.shape, d, &cells, &flow.m, Some(reg), mat.density)
                .map(|s| Box::new(s) as Box<dyn crate::sources::MomentumSource>)
                .map_err(|e| err(e.message, &znode, &e.hint)),
            ZoneModel::ActuatorDisk(d) => crate::actuator_disk::PropellerDisk::build(&z.name, &z.shape, d, &cells, &flow.m, Some(reg), mat.density)
                .map(|s| Box::new(s) as Box<dyn crate::sources::MomentumSource>)
                .map_err(|e| err(e.message, &znode, &e.hint)),
            ZoneModel::Rotating(r) => crate::mrf::zone_source(&flow.m, reg, z, r, cells)
                .map(|s| Box::new(s) as Box<dyn crate::sources::MomentumSource>)
                .map_err(|p| err(p.message, &znode, &p.hint)),
            ZoneModel::Net(_) => crate::porous::zone_source(z, cells, &flow.m, reg, mat).map_err(|e| err(e, &znode, "fix the net's settings")),
            ZoneModel::Fan(f) => crate::actuator_disk::FanZone::build(&z.name, &z.shape, f, &cells, &flow.m, mat.density)
                .map(|s| Box::new(s) as Box<dyn crate::sources::MomentumSource>)
                .map_err(|e| err(e.message, &znode, &e.hint)),
            ZoneModel::ActuatorLine(l) => crate::actuator_line::LineRotor::build(&z.name, &z.shape, l, &cells, &flow.m, Some(reg), mat.density)
                .map(|s| Box::new(s) as Box<dyn crate::sources::MomentumSource>)
                .map_err(|e| err(e.message, &znode, &e.hint)),
            ZoneModel::Vegetation(_) => unreachable!("built above"),
        };
        flow.add_momentum_source(source?);
    }
    let only_drag = crate::vegetation::join_turbulence(flow.turbulence.as_mut(), leaves.iter().map(crate::vegetation::Leaves::canopy).collect());
    for mut l in leaves {
        if let Some(why) = only_drag.as_ref().filter(|_| l.canopy().makes_turbulence()) {
            l.note(why);
        }
        if let Some((t, rho_cp)) = heat.filter(|_| l.cools()) {
            let n = flow.m.n_cells();
            l.cool(rho_cp, flow.scalars[t].zone_source.get_or_insert_with(|| vec![0.0; n]));
        }
        flow.add_momentum_source(Box::new(l));
    }
    Ok(())
}

pub(crate) fn err(message: impl Into<String>, node: &str, hint: &str) -> SolverError {
    SolverError {
        node: Some(NodePath(node.into())),
        hint: Some(hint.into()),
        ..SolverError::new(message)
    }
}

/// The temperature the fluid of physics `phys` starts at, K.
fn start_temperature(phys: &fluidcraft_case::setup::Continuum) -> f64 {
    phys.energy.as_ref().map_or(293.15, |e| e.initial_temperature)
}

/// The solids of `setup` coupled to the fluid's energy equation ([`crate::cht`]), meshed from
/// `solids`, with what building them noted; none without solids. They start at the starting
/// temperature of the physics `phys`.
fn conjugate(
    setup: &Setup,
    flow: &mut Simple,
    heat: &Heat,
    phys: &fluidcraft_case::setup::Continuum,
    solids: crate::cht::case::SolidMeshes,
    overset: bool,
    pnode: &str,
) -> Result<(Option<crate::cht::Cht>, Vec<String>), SolverError> {
    if setup.solids.is_empty() {
        return Ok((None, vec![]));
    }
    if overset {
        return Err(err(
            "conducting solids do not work on moving overset meshes yet",
            "solids",
            "remove the solids, or keep the body where it is",
        ));
    }
    let (Some(rho_cp), Some(t)) = (heat.rho_cp, flow.scalar_index("T")) else {
        return Err(err(
            "solids exchange heat with the fluid's energy equation, which is off",
            pnode,
            "switch the energy equation on (energy.set)",
        ));
    };
    let (meshes, mut notes) = crate::cht::case::mesh_solids(setup, solids, &flow.m.mesh).map_err(|e| {
        err(e, "solids", "check that the solid's part is closed, or give the solid a smaller cell size")
    })?;
    let (mut cht, more) = crate::cht::case::build(setup, flow, t, rho_cp, start_temperature(phys), phys.time == Time::Steady, meshes)
        .map_err(|e| err(e, "solids", "check the solid's surfaces and the walls they share with the fluid"))?;
    notes.extend(more);
    // each outer iteration takes the solids part of the way, as it does the fluid's equations
    for s in cht.solids.iter_mut() {
        s.controls.rel_tol = 0.01;
    }
    Ok((Some(cht), notes))
}

/// The way an inlet's flow comes in at a face, by the face's centre.
type InletAlong = std::sync::Arc<dyn Fn(V3) -> V3 + Send + Sync>;

/// The uniform speed (m/s) that carries the volume flow `q` (m³/s) in through `patch`, the unit
/// direction it flows in (none on a closed surface) and the way it flows at each face: along
/// `direction`, or normal to the face into the domain when none is given. An error when the
/// direction does not point into the domain.
pub fn flow_rate_inlet(
    mesh: &PolyMesh,
    patch: &fluidcraft_mesh::Patch,
    direction: Option<V3>,
    q: f64,
    name: &str,
    node: &str,
) -> Result<(f64, Option<V3>, InletAlong), SolverError> {
    let (e, along): (Option<V3>, InletAlong) = match direction {
        None => {
            let (normals, mean) = inward_normals(mesh, patch);
            let fallback = mean.unwrap_or([1.0, 0.0, 0.0]);
            (mean, std::sync::Arc::new(move |x: V3| normals.get(&x.map(f64::to_bits)).copied().unwrap_or(fallback)))
        }
        Some(d) => {
            let n = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
            if n.is_nan() || n <= 0.0 {
                return Err(err(format!("inlet {name}: the flow direction is zero"), node, "give the flow a direction, or let it come in normal to the boundary"));
            }
            let e = d.map(|c| c / n);
            (Some(e), std::sync::Arc::new(move |_| e))
        }
    };
    // what the faces pass for a unit speed: Σ (direction · inward area), m²
    let (areas, centres) = (mesh.face_areas(), mesh.face_centres());
    let seen: f64 = patch.faces().map(|f| -along(centres[f]).iter().zip(areas[f]).map(|(a, b)| a * b).sum::<f64>()).sum();
    if seen.is_nan() || seen <= 0.0 {
        return Err(err(
            format!("inlet {name}: its flow direction does not point into the domain, so it cannot carry a flow rate"),
            node,
            "give the inlet a direction into the domain, or let it come in normal to the boundary",
        ));
    }
    Ok((q / seen, e, along))
}

/// The unit normal into the domain of each face of `patch`, by the bits of its centre (where the
/// solver asks for a boundary value), and their mean weighted by area: the way an inlet given
/// normal to the boundary lets the flow in. The mean is `None` when the faces' areas cancel (a
/// closed surface).
pub fn inward_normals(mesh: &PolyMesh, patch: &fluidcraft_mesh::Patch) -> (std::collections::HashMap<[u64; 3], V3>, Option<V3>) {
    let (areas, centres) = (mesh.face_areas(), mesh.face_centres());
    let length = |a: V3| (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt();
    let (mut sum, mut total) = ([0.0; 3], 0.0);
    let mut normals = std::collections::HashMap::new();
    for f in patch.faces() {
        // a boundary face's area vector points out of the domain
        let a = areas[f];
        let n = length(a);
        if n > 0.0 {
            normals.insert(centres[f].map(f64::to_bits), a.map(|c| -c / n));
            sum = [0, 1, 2].map(|i| sum[i] - a[i]);
            total += n;
        }
    }
    let s = length(sum);
    (normals, (s > 1e-6 * total).then(|| sum.map(|c| c / s)))
}

impl FvSolver {
    /// What of this case the GPU solver ([`crate::gpu::GpuSimple`], cargo feature `gpu`) does not have, in plain words;
    /// empty when the flow runs on the device. A runner that offers the GPU asks this first and, when the list is not
    /// empty, runs the case on the CPU and says why. It is the blockers of the flow ([`Simple::gpu_blockers`]: the
    /// turbulence model, the periodic pairs and their drive, the boundary conditions, the sources) and the parts of the
    /// case that the solver runs on the host around the steps: synthetic inflow turbulence, solids that conduct heat,
    /// gas mixtures, a sliding zone, fires and reactions, a body mesh that follows the bodies. A free-surface case asks
    /// [`crate::vof::TwoPhase::gpu_blockers`].
    pub fn gpu_blockers(&self) -> Vec<String> {
        let mut v = self.flow.gpu_blockers();
        let mut no = |cond: bool, what: &str| {
            if cond {
                v.push(what.to_string());
            }
        };
        no(!self.inlet_eddies.is_empty(), "synthetic inflow turbulence at the inlets (the eddies are made on the host in every step)");
        no(self.cht.is_some(), "solids that conduct heat with the fluid");
        no(self.gases.is_some(), "a gas mixture");
        no(self.sliding.is_some(), "a sliding zone");
        no(self.fire.is_some() || self.reactions.is_some(), "fires or reactions");
        no(self.overset.is_some(), "a body mesh that follows the bodies");
        no(self.solar.is_some(), "a solar load on the walls");
        no(self.film.is_some(), "a liquid film on the walls");
        no(self.ventilation.is_some(), "age of air, humidity or comfort");
        no(self.mixing.is_some(), "mixing planes between blade rows");
        v
    }

    /// Run the flow on the GPU (cargo feature `gpu`): the steps' iterations go to the device and the host's copy of the
    /// fields is read back at the end of every step. `mixed` takes the pressure solve's multigrid cycle in 32-bit numbers
    /// (the numbers stay 64-bit; the CPU's mixed precision, [`crate::solve::Arith::Mixed`], is the same idea). `Err` says
    /// in plain words why this case stays on the CPU: what [`FvSolver::gpu_blockers`] names, no adapter, an adapter
    /// without 64-bit floats in its shaders, or a mesh that does not fit its memory; a software adapter (a CPU pretending
    /// to be a GPU) counts only with `software_ok`. Otherwise the adapter's name.
    #[cfg(feature = "gpu")]
    pub fn use_gpu(&mut self, mixed: bool, software_ok: bool) -> Result<String, String> {
        let tried = (|| {
            let blockers = self.gpu_blockers();
            if !blockers.is_empty() {
                return Err(format!("the GPU solver does not have: {}", blockers.join("; ")));
            }
            let ctx = crate::gpu::context().map_err(|e| format!("no GPU found ({e})"))?;
            if !software_ok && ctx.adapter_name.contains("Cpu") {
                return Err(format!("only a software adapter was found ({})", ctx.adapter_name));
            }
            if !ctx.supports(crate::gpu::Precision::F64) {
                return Err(format!("{} has no 64-bit floats in its shaders", ctx.adapter_name));
            }
            let dev = crate::gpu::FvDevice::new(&ctx, &self.flow.m, crate::gpu::Precision::F64).map_err(|e| format!("the mesh does not go onto {} ({e})", ctx.adapter_name))?;
            Ok((ctx.adapter_name.clone(), dev))
        })();
        match tried {
            Ok((name, dev)) => {
                self.gpu = GpuLink { wanted: Some(GpuWanted { mixed }), parked: Some(dev), adapter: name.clone(), ..GpuLink::default() };
                Ok(name)
            }
            Err(why) => {
                self.gpu = GpuLink { not_used: Some(why.clone()), ..GpuLink::default() };
                Err(why)
            }
        }
    }

    /// Whether the flow is iterated on the GPU now.
    #[cfg(feature = "gpu")]
    pub fn gpu_active(&self) -> bool {
        self.gpu.wanted.is_some()
    }

    /// Why the run went back to the CPU in the middle of the run, once.
    #[cfg(feature = "gpu")]
    pub fn take_gpu_fallback(&mut self) -> Option<String> {
        self.gpu.fell_back.take()
    }

    /// Make the device's solver from the host's fields if there is none yet.
    #[cfg(feature = "gpu")]
    fn gpu_ensure(&mut self) {
        if self.gpu.wanted.is_none() || self.gpu.dev.is_some() {
            return;
        }
        let Some(dev) = self.gpu.parked.take() else { return };
        let mixed = self.gpu.wanted.as_ref().is_some_and(|w| w.mixed);
        match crate::gpu::GpuSimple::from_device(dev, &self.flow) {
            Ok(mut g) => {
                g.options.pressure = crate::gpu::DeviceMethod::amg(mixed);
                self.gpu.dev = Some(g);
            }
            Err(e) => self.gpu_fall_back(format!("the solver could not be made on the GPU ({e})")),
        }
    }

    /// Go on on the CPU from the host's fields.
    #[cfg(feature = "gpu")]
    fn gpu_fall_back(&mut self, why: String) {
        self.gpu = GpuLink { fell_back: Some(why.clone()), not_used: Some(why), ..GpuLink::default() };
    }

    /// Read the device's fields back into the host's flow.
    #[cfg(feature = "gpu")]
    fn gpu_pull(&mut self) {
        if !self.gpu.ahead {
            return;
        }
        let Some(g) = self.gpu.dev.as_ref() else { return };
        match g.to_host(&mut self.flow) {
            Ok(()) => self.gpu.ahead = false,
            Err(e) => self.gpu_fall_back(format!("the fields could not be read back from the GPU ({e})")),
        }
    }

    /// Hand the device's operators back (they keep the uploaded mesh and the compiled kernels) so that its solver is made
    /// again from the host's fields at the next step: the numerics changed, or the host's fields did.
    #[cfg(feature = "gpu")]
    fn gpu_remake(&mut self) {
        self.gpu_pull();
        if let Some(g) = self.gpu.dev.take() {
            self.gpu.parked = Some(g.into_device());
        }
    }

    /// One outer iteration on the device, or None when the run is on the CPU.
    #[cfg(feature = "gpu")]
    fn gpu_iterate(&mut self) -> Option<crate::simple::Residuals> {
        self.gpu_ensure();
        let limit = self.flow.limit_convection;
        let g = self.gpu.dev.as_mut()?;
        g.limit_convection = limit;
        match g.try_iterate() {
            Ok(r) => {
                self.gpu.ahead = true;
                Some(r)
            }
            Err(e) => {
                // the device's fields of this step are lost: the host's are those of the last read-back
                self.gpu_fall_back(format!("an iteration failed on the GPU ({e})"));
                None
            }
        }
    }

    /// Build the solver for region `region` of `setup` on `mesh`, whose patch names are the
    /// case's surface names (or boundary names).
    pub fn new(setup: &Setup, region: &str, mesh: PolyMesh) -> Result<FvSolver, SolverError> {
        Self::build(setup, region, mesh, &[], Default::default())
    }

    /// Like [`FvSolver::new`], with the insides of the case's solid parts meshed from `solids`:
    /// the parts' own surfaces (the ones the automated mesh is made around) or meshes made
    /// already. [`FvSolver::new`] meshes them from the fluid mesh's faces on the parts.
    pub fn with_solids(
        setup: &Setup,
        region: &str,
        mesh: PolyMesh,
        solids: crate::cht::case::SolidMeshes,
    ) -> Result<FvSolver, SolverError> {
        Self::build(setup, region, mesh, &[], solids)
    }

    /// Like [`FvSolver::new`], on overset meshes whose body mesh follows the bodies of a
    /// transient run. `overset_patches` are the hand-over patches of the meshes (no case
    /// boundary), `constraint` the assembly as built and `motion` what moves it. The bodies'
    /// no-slip walls move with the mesh. At the first outer iteration of each step the body
    /// mesh is placed at the body states the run engine gives, the assembly is redone, the mesh
    /// moves (swept-volume fluxes), the cells the body uncovered are filled from their
    /// neighbours and the new interpolation takes over. Later outer iterations of the step keep
    /// that pose (loosely coupled: the single-phase solver has no start-of-step snapshot to
    /// redo the step from, unlike the free-surface run).
    pub fn new_overset(
        setup: &Setup,
        region: &str,
        mesh: PolyMesh,
        overset_patches: &[String],
        constraint: std::sync::Arc<dyn crate::CellConstraint>,
        motion: Box<dyn crate::constraint::BodyMeshMotion>,
    ) -> Result<FvSolver, SolverError> {
        let mut s = Self::build(setup, region, mesh, overset_patches, Default::default())?;
        if !s.transient {
            return Err(err(
                "a moving overset body needs a transient run",
                "physics",
                "set the physics to transient",
            ));
        }
        s.flow.set_constraint(constraint);
        s.overset = Some(motion);
        Ok(s)
    }

    fn build(
        setup: &Setup,
        region: &str,
        mesh: PolyMesh,
        overset_patches: &[String],
        solids: crate::cht::case::SolidMeshes,
    ) -> Result<FvSolver, SolverError> {
        let reg = setup
            .regions
            .by_name(region)
            .ok_or_else(|| SolverError::new(format!("there is no region called {region}")))?;
        let node = format!("regions/{region}");
        let phys = setup.physics.by_name(&reg.physics).ok_or_else(|| {
            err(
                format!("region {region} uses physics {}, which does not exist", reg.physics),
                &node,
                "pick a physics for the region",
            )
        })?;
        let pnode = format!("physics/{}", phys.name);
        let material = match &phys.phases {
            Phases::Single { material } => material.clone(),
            Phases::FreeSurface { .. } => {
                return Err(err(
                    "the finite-volume flow solver does not do free surfaces yet",
                    &pnode,
                    "use the two-phase (VOF) solver for free-surface cases",
                ))
            }
        };
        let mat = setup.material(&material).ok_or_else(|| {
            err(
                format!("unknown material {material}"),
                &pnode,
                "add the material or pick a built-in one",
            )
        })?;
        // the material as the case has it, with its laws, for the viscosity at an inlet
        let original_mat = mat.clone();
        // fires: their products join the mixture (None without fires: the physics as it is)
        let with_fires = fluidcraft_case::fire::with_products(phys).map_err(|e| err(e, &format!("{pnode}/fires"), "check the fires"))?;
        let gas_phys = with_fires.as_ref().unwrap_or(phys);
        // variable density: the surroundings' density and viscosity are the reference
        let mat = crate::species::reference_material(gas_phys, mat).map_err(|e| err(e, &pnode, "check the gases and the density model"))?;
        // properties that follow the temperature: their values at the reference temperature
        let mat = crate::properties::reference_material(gas_phys, mat);
        // an ideal gas: the compressible gas of the pressure-based solver, Mach 0 to about 0.8
        // (crate::allmach::case); its reference state replaces the material's density and viscosity
        let gas = crate::allmach::case::plan(setup, phys, &original_mat, reg, &pnode)?;
        let mat = match &gas {
            Some(g) => g.reference_material(mat),
            None => mat,
        };
        let model = match phys.turbulence {
            Turbulence::Laminar => None,
            Turbulence::KOmegaSst => Some(crate::turbulence::Model::KOmegaSst),
            Turbulence::KOmegaSstGamma => Some(crate::turbulence::Model::KOmegaSstGamma),
            Turbulence::KOmegaSstGammaReTheta => Some(crate::turbulence::Model::KOmegaSstGammaReTheta),
            Turbulence::SpalartAllmaras => Some(crate::turbulence::Model::SpalartAllmaras),
            Turbulence::RealizableKEpsilon => Some(crate::turbulence::Model::RealizableKEpsilon),
            Turbulence::KOmega => Some(crate::turbulence::Model::KOmega),
            // standard and RNG k-ε, with Kato–Launder production if the physics asks for it
            Turbulence::StandardKEpsilon => Some(crate::turbulence::Model::StandardKEpsilon { kato_launder: phys.kato_launder }),
            Turbulence::RngKEpsilon => Some(crate::turbulence::Model::RngKEpsilon { kato_launder: phys.kato_launder }),
            Turbulence::KOmegaSstSas if phys.time != Time::Transient => {
                return Err(err(
                    "SST-SAS resolves the eddies of unsteady regions in time and runs transient only",
                    &pnode,
                    "set the physics' time to transient, or choose k-ω SST for a steady run",
                ))
            }
            Turbulence::KOmegaSstSas => Some(crate::turbulence::Model::SstSas),
            // the Reynolds stress models: the explicit algebraic one and the transported stresses
            Turbulence::KOmegaEarsm => Some(crate::turbulence::Model::Earsm),
            Turbulence::SsgLrrRsm => Some(crate::turbulence::Model::SsgLrrRsm),
            // resolved to the wall (low y+ whatever the physics says, turbulence::Turbulence::new)
            Turbulence::EllipticBlendingKEpsilon => Some(crate::turbulence::Model::EllipticBlendingKEpsilon),
            Turbulence::Inviscid => {
                return Err(err(
                    "the pressure-based solver needs viscosity: inviscid flow runs on the density-based solver",
                    &pnode,
                    "choose laminar or a RANS model such as k-ω SST, or the density-based solver",
                ))
            }
            Turbulence::Les | Turbulence::Des if phys.time != Time::Transient => {
                return Err(err(
                    "LES and DES resolve the turbulent eddies in time and run transient only",
                    &pnode,
                    "set the physics' time to transient, or choose a RANS model for a steady run",
                ))
            }
            Turbulence::Les | Turbulence::Des => {
                let sr = phys.scale_resolving.clone().unwrap_or_default();
                crate::scale_resolving::model_of(phys.turbulence, &sr)
            }
        };
        let treatment = match phys.wall_treatment {
            WallTreatment::AllYPlus => crate::turbulence::WallTreatment::AllYPlus,
            WallTreatment::LowYPlus => crate::turbulence::WallTreatment::LowYPlus,
            WallTreatment::WallFunctions => crate::turbulence::WallTreatment::WallFunctions,
        };
        // LES resolves the sublayer where the mesh does and takes the wall law where it does not
        let treatment = match phys.turbulence {
            Turbulence::Les => crate::turbulence::WallTreatment::AllYPlus,
            _ => treatment,
        };
        let mut inlet_direction: Option<V3> = None;
        // the first inlet's direction, speed and patch: the flow a start from the inlets takes
        let mut first_inlet: Option<(V3, f64, String)> = None;
        let mut inlet_turbulence: Vec<(String, crate::turbulence::Inflow)> = Vec::new();
        // LES and DES with synthetic inflow turbulence: the uniform inlets (patch, velocity,
        // intensity, length scale) that get synthetic eddies
        let synthetic = phys.turbulence.is_scale_resolving()
            && phys.scale_resolving.as_ref().is_some_and(|s| s.synthetic_inflow);
        let mut sem_inlets: Vec<(String, V3, f64, f64)> = Vec::new();
        let mut wind_inlets: Vec<(String, fluidcraft_case::wind::WindProfile, f64)> = Vec::new();
        // inlets whose speed follows a case table in time, and inlets whose turbulence comes
        // from a table of points (the velocity there, to size the intensity by)
        let mut timed_inlets: Vec<(String, TimedVelocity)> = Vec::new();
        let mut turbulence_profiles: Vec<TurbulenceInlet> = Vec::new();
        let mut inlet_speed: f64 = 0.0;
        // the viscosity at each inlet, m²/s
        let mut inlet_nus: Vec<(String, f64)> = Vec::new();
        let rho = mat.density;
        // periodic pairs and mesh interfaces join their surfaces into internal faces (those
        // around a sliding zone again every time step)
        let (crate::periodic::RegionJoin { mesh, pairs, display, .. }, sliding) = crate::interface::case::join_region(reg, phys, &node, mesh, !overset_patches.is_empty())?;
        // mixing planes keep their sides: an outlet upstream, an inlet downstream
        let mixing_plan = crate::mixing::case::plan(reg, phys, &node, &mesh)?;
        let mut bcs: Vec<(String, FlowBc)> = Vec::new();
        let mut wall_patches = Vec::new();
        // the case boundary of every mesh patch, for heat and scalars
        let mut patch_boundary: Vec<(String, fluidcraft_case::setup::Boundary)> = Vec::new();
        // a part's surface or a side of the domain that no boundary takes is a no-slip wall, as
        // the case check says
        let part_surfaces: Vec<String> = setup.surfaces();
        // values that follow a function of the position and the time, and the walls an opening's
        // edge is measured along
        let sticks: std::collections::HashSet<String> = mesh
            .patches()
            .iter()
            .map(|p| &p.name)
            .filter(|n| match reg.boundaries.iter().find(|b| b.name == **n || b.surfaces.contains(n)) {
                Some(b) => matches!(b.kind, BoundaryKind::Wall { slip: false }),
                None => part_surfaces.contains(n),
            })
            .cloned()
            .collect();
        let sticks = |patch: &str| sticks.contains(patch);
        let mut functions = crate::functions::Functions::new(&sticks);
        let in_time = phys.time == Time::Transient;
        // pressures that follow one: patch, function and the density it is divided by
        let mut pressures: Vec<(String, crate::functions::OnPatch)> = Vec::new();
        for patch in mesh.patches() {
            if patch.kind == PatchKind::Empty {
                continue;
            }
            if overset_patches.contains(&patch.name) {
                bcs.push((patch.name.clone(), FlowBc::Overset));
                continue;
            }
            if let Some(bc) = mixing_plan.as_ref().and_then(|m| m.flow_bc(&patch.name)) {
                bcs.push((patch.name.clone(), bc));
                continue;
            }
            let on_body = setup.bodies.iter().any(|b| b.surfaces.contains(&patch.name));
            let default_wall = part_surfaces
                .contains(&patch.name)
                .then(|| fluidcraft_case::setup::Boundary::default_wall(&patch.name));
            let b = reg
                .boundaries
                .iter()
                .find(|b| b.name == patch.name || b.surfaces.contains(&patch.name))
                .or(default_wall.as_ref())
                .ok_or_else(|| {
                    err(
                        format!("mesh surface {} has no boundary condition", patch.name),
                        &format!("{node}/boundaries"),
                        "add a boundary that lists this surface",
                    )
                })?;
            let bnode = format!("{node}/boundaries/{}", b.name);
            // a gas: the boundaries that assume a constant density are refused with the way out
            if gas.is_some() {
                crate::allmach::case::check_boundary(b, &bnode)?;
            }
            patch_boundary.push((patch.name.clone(), b.clone()));
            // the viscosity of the fluid coming in at this boundary: where it differs from the
            // reference (a temperature law at the inlet's temperature, a non-Newtonian law at the
            // inlet's shear rate), the inlet's turbulence is sized by it
            let nu_in = {
                let sf = mesh.face_areas();
                let area: f64 = patch.faces().map(|f| fluidcraft_mesh::geom::norm(sf[f])).sum();
                let d = (4.0 * area / std::f64::consts::PI).sqrt();
                let (phys, original, reference, boundary) = (gas_phys, &original_mat, &mat, b);
                move |speed: f64| crate::local_viscosity::inlet_viscosity(phys, original, reference, boundary, speed, d)
            };
            let bc = match &b.kind {
                BoundaryKind::Inlet { speed, direction, given } => {
                    // a profile file gives the velocity at each face; its mean speed stands for
                    // the inlet's speed (turbulence, the start of the run)
                    let profile = match &b.profile {
                        Some(p) => {
                            let table = p
                                .points()
                                .map_err(|e| err(format!("inlet {}: {e}", b.name), &bnode, "fix or choose another profile file or table (boundary.profile), or remove it"))?;
                            Some((table, p.method))
                        }
                        None => None,
                    };
                    // so does the mean of a function at the start, and the number it is of when that
                    // is more (`sized`: the speed the turbulence and the time step go by)
                    let function = functions.on(&mesh, &patch.name, b, "speed", &bnode)?;
                    let sized = function.as_ref().map(|f| f.size(&mesh, *speed));
                    let speed = &match (&function, &profile) {
                        (Some(f), _) => f.mean(&mesh),
                        (None, Some((t, _))) => t.mean_speed(),
                        _ => *speed,
                    };
                    // the way the flow comes in at each face: the direction given, or given
                    // normal to the boundary, the face's own normal into the domain (`e`: their
                    // mean, none on a closed surface)
                    let (e, along): (Option<V3>, InletAlong) = if *given == InletGiven::Normal {
                        let (normals, mean) = inward_normals(&mesh, patch);
                        let fallback = mean.unwrap_or([1.0, 0.0, 0.0]);
                        (mean, std::sync::Arc::new(move |x: V3| normals.get(&x.map(f64::to_bits)).copied().unwrap_or(fallback)))
                    } else {
                        let n = (direction[0].powi(2) + direction[1].powi(2) + direction[2].powi(2)).sqrt();
                        if n == 0.0 {
                            return Err(err(
                                "the inlet direction is zero",
                                &bnode,
                                "give the inlet a flow direction, or let it come in normal to the boundary",
                            ));
                        }
                        let e = direction.map(|d| d / n);
                        (Some(e), std::sync::Arc::new(move |_| e))
                    };
                    if let Some(e) = e {
                        inlet_direction.get_or_insert(e);
                        first_inlet.get_or_insert((e, *speed, patch.name.clone()));
                    }
                    inlet_speed = inlet_speed.max(sized.unwrap_or(speed.abs()));
                    if let (Some(f), Some(u)) = (function, sized) {
                        let t = b.turbulence.clone().unwrap_or_else(|| InletTurbulence::auto(u, nu_in(u)));
                        let (k, omega) = t.k_omega(u.max(1e-6), nu_in(u));
                        inlet_nus.push((patch.name.clone(), nu_in(u)));
                        inlet_turbulence.push((patch.name.clone(), crate::turbulence::Inflow { k, omega }));
                        let changes = f.in_time() && in_time;
                        let f: TimedVelocity = std::sync::Arc::new(move |time, x| along(x).map(|d| d * f.at(time, x)));
                        if changes {
                            timed_inlets.push((patch.name.clone(), f.clone()));
                        }
                        FlowBc::inlet(move |x| f(0.0, x))
                    } else if let Some((table, method)) = profile {
                        let t = b.turbulence.clone().unwrap_or_else(|| InletTurbulence::auto(*speed, nu_in(*speed)));
                        let (k, omega) = t.k_omega(speed.abs().max(1e-6), nu_in(*speed));
                        inlet_nus.push((patch.name.clone(), nu_in(*speed)));
                        inlet_turbulence.push((patch.name.clone(), crate::turbulence::Inflow { k, omega }));
                        FlowBc::inlet(move |x| table.at(x, method))
                    } else if let Some(w) = b.wind {
                        if let Some(p) = w.problem() {
                            return Err(err(p, &bnode, "fix the wind profile (boundary.wind)"));
                        }
                        // an atmospheric boundary layer: the speed is the wind at the reference
                        // height above the ground, the bottom of the domain unless given
                        let floor = mesh.points().iter().map(|p| p[2]).fold(f64::INFINITY, f64::min);
                        let w = w.over(floor);
                        let u = *speed;
                        let z = w.reference_height + w.ground.unwrap_or(0.0);
                        inlet_turbulence.push((
                            patch.name.clone(),
                            crate::turbulence::Inflow { k: w.k(u), omega: w.omega(u, z) },
                        ));
                        wind_inlets.push((patch.name.clone(), w, u));
                        FlowBc::inlet(move |x| along(x).map(|d| d * w.speed(u, x[2])))
                    } else if let Some(tt) = b.tables.speed.as_ref() {
                        if !tt.is_baked() {
                            return Err(err(format!("inlet {}: its speed follows table \"{}\", whose rows were not read", b.name, tt.name), &bnode, "the table is read when the run starts from the case's tables (Tools > Tables)"));
                        }
                        // the speed follows a case table in time: the value at time 0 starts the
                        // run, each time step sets the value at its end; the turbulence and the
                        // time step are sized from the table's largest speed
                        let (now, peak) = (tt.at(0.0).unwrap_or(0.0), tt.rows().iter().map(|r| r[1]).fold(0.0, f64::max));
                        let t = b.turbulence.clone().unwrap_or_else(|| InletTurbulence::auto(peak, nu_in(peak)));
                        let (k, omega) = t.k_omega(peak.max(1e-6), nu_in(peak));
                        inlet_nus.push((patch.name.clone(), nu_in(peak)));
                        inlet_turbulence.push((patch.name.clone(), crate::turbulence::Inflow { k, omega }));
                        inlet_speed = inlet_speed.max(peak);
                        let tt = tt.clone();
                        let f: TimedVelocity = std::sync::Arc::new(move |time, x| along(x).map(|d| d * tt.at(time).unwrap_or(now)));
                        timed_inlets.push((patch.name.clone(), f.clone()));
                        FlowBc::inlet(move |x| f(0.0, x))
                    } else {
                        let t = b
                            .turbulence
                            .clone()
                            .unwrap_or_else(|| InletTurbulence::auto(*speed, nu_in(*speed)));
                        let (k, omega) = t.k_omega(speed.abs().max(1e-6), nu_in(*speed));
                        inlet_nus.push((patch.name.clone(), nu_in(*speed)));
                        inlet_turbulence.push((patch.name.clone(), crate::turbulence::Inflow { k, omega }));
                        if let (true, Some(e)) = (synthetic, e) {
                            sem_inlets.push((patch.name.clone(), e.map(|d| d * speed), t.intensity.value, t.length_scale.value));
                        }
                        let speed = *speed;
                        FlowBc::inlet(move |x| along(x).map(|d| d * speed))
                    }
                }
                BoundaryKind::MassFlowInlet { mass_flow_rate: q, direction } | BoundaryKind::VolumeFlowInlet { volume_flow_rate: q, direction } => {
                    // the flow rate over the density and the area the direction sees: one
                    // uniform velocity along the direction, or normal to each face
                    let volume = if matches!(b.kind, BoundaryKind::MassFlowInlet { .. }) { q / rho } else { *q };
                    // a flow rate that follows a function of the time: the speed there is for each
                    // unit of it, and the flow it starts with
                    let mass = matches!(b.kind, BoundaryKind::MassFlowInlet { .. });
                    let function = functions.on(&mesh, &patch.name, b, if mass { "mass_flow_rate" } else { "volume_flow_rate" }, &bnode)?;
                    let per_unit = match function.as_ref().map(|_| if mass { 1.0 / rho } else { 1.0 }) {
                        Some(unit) => Some(flow_rate_inlet(&mesh, patch, *direction, unit, &b.name, &bnode)?.0),
                        None => None,
                    };
                    let (speed, e, along) = flow_rate_inlet(&mesh, patch, *direction, volume, &b.name, &bnode)?;
                    let start = function.as_ref().zip(per_unit).map_or(speed, |(f, u)| u * f.mean(&mesh));
                    let speed = function.as_ref().zip(per_unit).map_or(speed, |(f, u)| u * f.size(&mesh, *q));
                    if let Some(e) = e {
                        inlet_direction.get_or_insert(e);
                        first_inlet.get_or_insert((e, start, patch.name.clone()));
                    }
                    inlet_speed = inlet_speed.max(speed);
                    let t = b.turbulence.clone().unwrap_or_else(|| InletTurbulence::auto(speed, nu_in(speed)));
                    let (k, omega) = t.k_omega(speed.max(1e-6), nu_in(speed));
                    inlet_nus.push((patch.name.clone(), nu_in(speed)));
                    inlet_turbulence.push((patch.name.clone(), crate::turbulence::Inflow { k, omega }));
                    if let Some((f, unit)) = function.zip(per_unit) {
                        let changes = f.in_time() && in_time;
                        let f: TimedVelocity = std::sync::Arc::new(move |time, x| along(x).map(|d| d * unit * f.at(time, x)));
                        if changes {
                            timed_inlets.push((patch.name.clone(), f.clone()));
                        }
                        FlowBc::inlet(move |x| f(0.0, x))
                    } else {
                        FlowBc::inlet(move |x| along(x).map(|d| d * speed))
                    }
                }
                BoundaryKind::TotalPressureInlet { total_pressure, direction, .. } => {
                    // a speed to size the turbulence from and to start the run at: the Bernoulli
                    // speed of the pressure, into the domain (the direction given, else the
                    // faces' mean normal); the run settles to the speed the whole flow allows
                    let function = functions.on(&mesh, &patch.name, b, "total_pressure", &bnode)?;
                    let total_pressure = &function.as_ref().map_or(*total_pressure, |f| f.size(&mesh, *total_pressure));
                    pressures.extend(function.map(|f| (patch.name.clone(), f)));
                    let est = (2.0 * total_pressure.abs() / rho).sqrt();
                    let e = direction.and_then(fluidcraft_case::setup::unit).or_else(|| inward_normals(&mesh, patch).1);
                    if let Some(e) = e.filter(|_| *total_pressure > 0.0) {
                        inlet_direction.get_or_insert(e);
                        first_inlet.get_or_insert((e, est, patch.name.clone()));
                    }
                    let t = b.turbulence.clone().unwrap_or_else(|| InletTurbulence::auto(est, nu_in(est)));
                    let (k, omega) = t.k_omega(est.max(1e-6), nu_in(est));
                    inlet_nus.push((patch.name.clone(), nu_in(est)));
                    inlet_turbulence.push((patch.name.clone(), crate::turbulence::Inflow { k, omega }));
                    FlowBc::TotalPressure(total_pressure / rho)
                }
                BoundaryKind::Outlet { pressure } => {
                    let function = functions.on(&mesh, &patch.name, b, "pressure", &bnode)?;
                    if function.is_some() && b.target_mass_flow.is_some() {
                        return Err(err(
                            format!("outlet {}: its pressure follows a function, and a target mass flow would change it", b.name),
                            &bnode,
                            "take the function off (boundary.function with expression null), or the target (boundary.target_mass_flow null)",
                        ));
                    }
                    pressures.extend(function.map(|f| (patch.name.clone(), f)));
                    FlowBc::Outlet(pressure / rho)
                }
                BoundaryKind::Wall { slip: false } => {
                    wall_patches.push(patch.name.clone());
                    if (on_body && !overset_patches.is_empty()) || sliding.as_ref().is_some_and(|s| s.moves(&patch.name)) {
                        FlowBc::MovingWall
                    } else {
                        FlowBc::Wall([0.0; 3])
                    }
                }
                BoundaryKind::Wall { slip: true } | BoundaryKind::Symmetry => FlowBc::Symmetry,
                BoundaryKind::CalmSea { .. } | BoundaryKind::WaveInlet => {
                    return Err(err(
                        format!("boundary {}: calm-sea and wave inlet boundaries need the free-surface solver", b.name),
                        &bnode,
                        "use an outlet for single-phase flow, or free-surface physics (water and air), which runs through fluidcraft_fv::vof::case::free_surface_run",
                    ))
                }
                BoundaryKind::FreeStream { .. } => {
                    return Err(err(
                        format!("boundary {}: a free stream needs the density-based solver for compressible flow", b.name),
                        &bnode,
                        "pick the density-based solver, or use an inlet and an outlet for incompressible flow",
                    ))
                }
                BoundaryKind::Outflow { split } => FlowBc::Outflow(*split),
            };
            // an inlet's turbulence from a table of points, sized by the velocity at each face
            if let (Some(tp), FlowBc::Inlet(f)) = (&b.tables.turbulence_profile, &bc) {
                turbulence_profiles.push((patch.name.clone(), tp.clone(), f.clone(), b.turbulence.as_ref().map_or(InletTurbulence::VISCOSITY_RATIO, |t| t.viscosity_ratio.value)));
            }
            bcs.push((patch.name.clone(), bc));
        }
        let body_patches = setup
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
        let body_cg = setup.bodies.iter().map(|b| b.cg).collect();
        let refs: Vec<(&str, FlowBc)> = bcs.iter().map(|(n, b)| (n.as_str(), b.clone())).collect();
        let settings = Settings {
            nu: mat.nu(),
            convection: model
                .and_then(crate::scale_resolving::convection)
                .unwrap_or_else(|| momentum_convection(model.is_some())),
            ..Default::default()
        };
        let mut flow =
            Simple::new(FvMesh::new(mesh), &refs, settings).map_err(|e| err(e, &node, "check the mesh patches"))?;
        // speeds that follow a case table: each time step sets them for its end
        for (patch, f) in timed_inlets {
            flow.follow_time(&patch, move |t, x| f(t, x)).map_err(|e| err(e, &node, "check the mesh patches"))?;
        }
        // pressures that follow a function, of the position alone or of the time too
        for (patch, f) in pressures {
            let set = if f.in_time() && in_time { flow.follow_time_pressure(&patch, move |t, x| f.at(t, x) / rho) } else { flow.set_pressure(&patch, |x| f.at(0.0, x) / rho) };
            set.map_err(|e| err(e, &node, "check the mesh patches"))?;
        }
        // what a pressure outlet does with backflow, and the mass flow it is adjusted to; the way in through a total-pressure
        // inlet
        for (patch, b) in &patch_boundary {
            if let BoundaryKind::TotalPressureInlet { direction: Some(d), .. } = b.kind {
                flow.set_inflow_direction(patch, d)
                    .map_err(|e| err(e, &format!("{node}/boundaries/{}", b.name), "give the direction the flow comes in along, or none for straight in"))?;
            }
            if matches!(b.kind, BoundaryKind::Outlet { .. } | BoundaryKind::Outflow { .. }) {
                flow.name_outlet(patch, &b.name);
            }
            if !matches!(b.kind, BoundaryKind::Outlet { .. }) {
                continue;
            }
            let bnode = format!("{node}/boundaries/{}", b.name);
            if b.backflow == fluidcraft_case::outlet::Backflow::Prevent {
                flow.prevent_backflow(patch).map_err(|e| err(e, &bnode, "check the mesh patches"))?;
            }
            if let Some(m) = b.target_mass_flow {
                flow.set_outlet_target(patch, m / rho).map_err(|e| err(e, &bnode, "give the target mass flow above zero (kg/s)"))?;
            }
        }
        // How the flow starts: the region's own start, else its physics'; the velocity at a point.
        let initial = reg.initial.as_ref().unwrap_or(&phys.initial);
        let start_node = if reg.initial.is_some() { node.clone() } else { pnode.clone() };
        let start_at: Box<dyn Fn(V3) -> V3> = match initial {
            Initial::Uniform { velocity } => {
                let v = *velocity;
                Box::new(move |_| v)
            }
            // the first inlet's flow everywhere: its speed along its direction (a wind profile's
            // speed at each height); at rest without an inlet, as the case check says
            Initial::FromInlets => match first_inlet.clone() {
                Some((e, u, name)) => match wind_inlets.iter().find(|(n, ..)| *n == name).map(|(_, w, _)| *w) {
                    Some(w) => Box::new(move |x: V3| e.map(|d| d * w.speed(u, x[2]))),
                    None => Box::new(move |_| e.map(|d| d * u)),
                },
                None => Box::new(|_| [0.0; 3]),
            },
            Initial::Field { velocity } => {
                let f = fluidcraft_case::initial::StartField::new(velocity).map_err(|e| err(e, &start_node, fluidcraft_case::initial::HINT))?;
                Box::new(move |x| f.at(x))
            }
            // one fluid has no level: it starts at rest, as the case check says (`physics.calm_water_single`)
            Initial::CalmWater { .. } => Box::new(|_| [0.0; 3]),
        };
        let start_speed = flow
            .m
            .mesh
            .cell_centres()
            .iter()
            .map(|x| start_at(*x))
            .map(|v| (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt())
            .filter(|s| s.is_finite())
            .fold(0.0, f64::max);
        if let Some(model) = model {
            // The field starts from the physics' initial turbulence, of the starting speed, or
            // else from the first inlet's (automatic: 1 % intensity and ν_t/ν = 10, typical for
            // wind tunnels and towing tanks); each inlet keeps its own.
            let start = match phys.initial_turbulence {
                Some(t) => crate::turbulence::Inflow::from_intensity(
                    if start_speed > 0.0 { start_speed } else { inlet_speed.max(1e-6) },
                    t.intensity,
                    t.viscosity_ratio,
                    mat.nu(),
                ),
                None => inlet_turbulence.first().map(|t| t.1).unwrap_or_else(|| {
                    crate::turbulence::Inflow::from_intensity(
                        inlet_speed.max(1e-6),
                        InletTurbulence::INTENSITY,
                        InletTurbulence::VISCOSITY_RATIO,
                        mat.nu(),
                    )
                }),
            };
            let per_inlet: Vec<(&str, crate::turbulence::Inflow)> =
                inlet_turbulence.iter().map(|(n, t)| (n.as_str(), *t)).collect();
            flow.enable_turbulence(model, treatment, start, &per_inlet)
                .map_err(|e| err(e, &pnode, "choose k-ω SST"))?;
            // an inlet whose fluid has another viscosity than the reference (a temperature law, a
            // non-Newtonian law): Spalart–Allmaras' ν̃ from its own ν_t/ν
            for (name, nu_in) in inlet_nus.iter().filter(|(_, v)| *v != mat.nu()) {
                let inflow = inlet_turbulence.iter().find(|(n, _)| n == name).map(|(_, t)| *t);
                if let (Some(k), Some(t), Some(inflow)) = (flow.m.mesh.patches().iter().position(|p| &p.name == name), flow.turbulence.as_mut(), inflow) {
                    t.set_inflow(&flow.m, k, *nu_in, &move |_| inflow);
                }
            }
            // a wind inlet's turbulence follows the height too
            for (name, w, u) in &wind_inlets {
                if let (Some(k), Some(t)) =
                    (flow.m.mesh.patches().iter().position(|p| &p.name == name), flow.turbulence.as_mut())
                {
                    let (w, u) = (*w, *u);
                    t.set_inflow(&flow.m, k, mat.nu(), &move |x| crate::turbulence::Inflow { k: w.k(u), omega: w.omega(u, x[2]) });
                }
            }
            // an inlet's turbulence from a table of points
            for (name, tp, vel, ratio) in &turbulence_profiles {
                if let (Some(k), Some(t)) = (flow.m.mesh.patches().iter().position(|p| &p.name == name), flow.turbulence.as_mut()) {
                    let (points, method, kind, nu) = (tp.table.points().map_err(|e| err(e, &pnode, "check the table of the inlet's turbulence"))?.clone(), tp.method, tp.kind(), mat.nu());
                    let (vel, ratio) = (vel.clone(), *ratio);
                    t.set_inflow(&flow.m, k, nu, &move |x| {
                        let v = points.at(x, method);
                        match kind {
                            Values::Intensity => {
                                let u = vel(x);
                                crate::turbulence::Inflow::from_intensity((u[0] * u[0] + u[1] * u[1] + u[2] * u[2]).sqrt().max(1e-6), v[0], ratio, nu)
                            }
                            Values::KAndSecond(Second::Epsilon) => crate::turbulence::Inflow { k: v[0].max(1e-30), omega: v[1] / (crate::turbulence::BETA_STAR * v[0].max(1e-30)) },
                            _ => crate::turbulence::Inflow { k: v[0].max(1e-30), omega: v[1] },
                        }
                    });
                }
            }
            // rough walls: the roughness of their boundaries
            crate::turbulence::rough::attach(&mut flow, &patch_boundary);
        }
        // LES and DES: the case's model constant and the flow's convective time scale
        let sr = phys.scale_resolving.clone().unwrap_or_default();
        let speed_ref = inlet_speed.max(start_speed);
        if let (Some(t), true) = (flow.turbulence.as_mut(), model.is_some_and(|m| m.scale_resolving())) {
            let tau = crate::scale_resolving::time_scale(&flow.m, &wall_patches, speed_ref);
            t.model.configure(&crate::turbulence::ScaleResolvingSettings {
                constant: sr.constant(),
                time_scale: Some(tau),
            });
        }
        // the walls a solid shares with the fluid hold the temperature the coupling sets
        crate::cht::case::fix_interface_walls(setup, start_temperature(phys), &mut patch_boundary);
        let heat = add_heat_and_scalars(&mut flow, phys, &mat, &patch_boundary, &mut functions, &node, &pnode)?;
        add_zones(&mut flow, reg, &node, &mat, phys)?;
        crate::radiation::case::attach(&mut flow, phys, &mat, &patch_boundary, &pnode)?;
        crate::phase_change::case::attach(&mut flow, phys, &mat, !overset_patches.is_empty(), &pnode)?;
        let (cht, solid_notes) = conjugate(
            setup,
            &mut flow,
            &heat,
            phys,
            solids,
            !overset_patches.is_empty(),
            &pnode,
        )?;
        // walls that turn get their velocities before the starting field is made
        let rotor = sliding.as_ref().map(|s| s.rotor());
        let rotation = crate::mrf::Rotation::build_with(&mut flow, reg, rotor.as_ref()).map_err(|p| err(p.message, &p.boundary.map_or(node.clone(), |b| format!("{node}/boundaries/{b}")), &p.hint))?;
        // the curvature correction of SST and SA, with the rotating zones' frames
        crate::turbulence::curvature::attach(&mut flow, phys.curvature_correction.as_ref(), &rotation.frames);
        // the quadratic constitutive relation (QCR) of SA and SST
        crate::turbulence::qcr::attach(&mut flow, phys.qcr.as_ref());
        let walls: Vec<usize> = flow
            .m
            .mesh
            .patches()
            .iter()
            .enumerate()
            .filter(|(_, p)| wall_patches.contains(&p.name))
            .map(|(i, _)| i)
            .collect();
        let wall_distance = match &flow.turbulence {
            Some(t) => t.y.clone(),
            None if walls.is_empty() => vec![],
            None => crate::turbulence::wall_distance(&flow.m, &walls),
        };
        let transient = phys.time == Time::Transient;
        let stats = (transient && sr.statistics_on(phys.turbulence.is_scale_resolving())).then(|| {
            let direction = inlet_direction.unwrap_or(match initial {
                Initial::Uniform { velocity } => *velocity,
                _ => [1.0, 0.0, 0.0],
            });
            let through = crate::scale_resolving::flow_through_time(&flow.m, direction, speed_ref);
            let start = crate::scale_resolving::statistics_start(&sr, through);
            let start = sliding.as_ref().map_or(start, |s| s.statistics_start(&sr, start));
            crate::stats::TimeStatistics::new(flow.m.n_cells(), start)
        });
        let auto_dt = model
            .and_then(|m| crate::scale_resolving::time_step(&flow.m, m, &wall_distance, speed_ref));
        // an actuator line's blade tips move at most a cell per step
        let auto_dt = flow.sources.iter().filter_map(|s| s.max_dt()).chain(auto_dt).reduce(f64::min);
        let inlet_eddies = if transient { inlet_eddies(&flow.m, &sem_inlets) } else { vec![] };
        // Momentum under-relaxation: a steady run takes one outer iteration per pseudo step and
        // needs it lower than SIMPLEC's usual 0.8 on 3D meshes around bluff bodies (the default
        // sphere's automated mesh diverged at 0.8 and at 0.7); a transient one converges within
        // each step.
        flow.settings.alpha_u = if transient { 0.9 } else { 0.6 };
        // Pressure passes: a run on a mesh of polyhedra (the dual of a tetrahedral mesh, or one
        // made by another mesher; more than 8 faces to a cell on average) takes no extra pass.
        // Its faces are warped and its wall cells thin next to tall ones, and with the second solve
        // of an iteration the explicit non-orthogonal correction outgrew the orthogonal part: the
        // Re 100 sphere diverged within 8 iterations on a mesh whose worst face was 57° off, and
        // started from uniform flow in time it diverged within 6 steps (at a step of 20 s and of
        // 5 s). One solve to an iteration, whose correction the outer iterations converge, holds in
        // both, and a steady run ends on the same answer with either.
        let per_cell = flow.m.faces_per_cell();
        if per_cell > 8.0 {
            flow.settings.non_orth_correctors = 0;
        }
        // Pressure relaxation: a steady run on a mesh of tetrahedra or polyhedra (fewer than 5 or
        // more than 8 faces to a cell; hexahedra have 6 to 7) takes 0.7 where SIMPLEC takes 1.0.
        // At 1.0 the iteration sits on the edge of stability there: the Re 100 sphere on a coarse
        // polyhedral mesh (36 thousand cells, worst face 61° off, one root-cell size of several
        // that run) diverged within 70 iterations, and on tetrahedra a disturbance from the
        // inlet grew to 32 times the free stream before it died away. At 0.9 and below both
        // converge, with the drag's path the same to four digits at 1.0, 0.8 and 0.5 where both
        // converge: the pressure follows the velocity, which the momentum relaxation sets the
        // pace of, so nothing is lost. (The trimmed mesh without prism layers diverges at 1.0
        // the same way and converges at 0.8; its automatic value is left as it was until the
        // steady validation cases have been run with the change.) A run in time keeps 1.0: its
        // time term holds the iteration.
        if !transient && !(5.0..=8.0).contains(&per_cell) {
            flow.settings.alpha_p = 0.7;
        }
        // Convection gradient: on a mesh of tetrahedra (4 faces to every cell) it stays limited
        // (Barth–Jespersen) for the whole run, steady or in time; on other meshes the limiter is
        // released after the robust start. Unlimited, a disturbance grew upstream of the Re 100
        // sphere at the edge of the refinement after about 300 iterations (3 U at 450, with the
        // drag falling 3 % and no sign of stopping), and in time after about 130 steps; limited,
        // the same sphere holds for 700 iterations and settles. The numerics' robust start
        // still sets the limiter's length for a steady run.
        let tetrahedral = per_cell < 5.0;
        crate::periodic::add_drivers(&mut flow, reg, &node, &pairs, rho)?;
        let mut mixing = match mixing_plan {
            Some(p) => Some(p.build(&flow, &wall_patches)?),
            None => None,
        };
        mixing.iter().flat_map(|m| &m.planes).for_each(|p| p.take_upstream(&mut flow));
        flow.set_velocity(&start_at);
        // a start given as expressions may have no value somewhere
        if let Some(c) = (0..flow.m.mesh.n_cells()).find(|&c| flow.u.iter().any(|u| !u.cells[c].is_finite())) {
            let x = flow.m.mesh.cell_centres()[c];
            return Err(err(
                format!("the starting velocity has no value at ({:.4}, {:.4}, {:.4}) m: a division by zero or a root of a negative number there", x[0], x[1], x[2]),
                &start_node,
                fluidcraft_case::initial::HINT,
            ));
        }
        // potential flow: automatic for a steady run (Start from, under Initial conditions)
        let has_pressure = if phys.flow_start() == fluidcraft_case::setup::FlowStart::PotentialFlow {
            flow.potential_start()
        } else {
            flow.rest_crushed_cells();
            false
        };
        // without a pressure to start at, that of the openings. (Not a gas in time: a vessel that fills starts at the reference pressure.)
        if !has_pressure && !(gas.is_some() && transient) {
            flow.start_at_the_openings();
        }
        // the pressure it starts at: gauge, Pa (the solver's is per unit density)
        if phys.initial_pressure != 0.0 {
            let p0 = phys.initial_pressure / rho;
            flow.p.cells.iter_mut().for_each(|p| *p = p0);
            flow.p.update_boundary(&flow.m, None);
        }
        // the mixing planes' first exchange, from the starting field
        if let Some(mp) = mixing.as_mut() {
            mp.start(&mut flow);
        }
        // a non-Newtonian fluid: the laminar viscosity follows the shear rate of the start
        if let Some(nn) = mat.non_newtonian {
            flow.set_non_newtonian(nn, mat.density);
        }
        let gases = crate::species::build(&mut flow, gas_phys, &mat, &patch_boundary, &pnode, !overset_patches.is_empty())?;
        let fire = crate::fire::build(&mut flow, gas_phys, &mat, &patch_boundary, &pnode)?;
        let reactions = crate::combustion::build(&mut flow, gas_phys, &mat, &patch_boundary, &pnode)?;
        crate::properties::build(&mut flow, gas_phys, &mat, reactions.is_some(), &pnode)?;
        // the compressible gas: its density from the pressure and the temperature
        if let Some(g) = &gas {
            crate::allmach::case::build(&mut flow, g, &pnode)?;
        }
        // the mixture model's dispersed phase, on variable density from its fraction
        crate::mixture::case::build(&mut flow, setup, phys, &mat, &patch_boundary, &pnode, !overset_patches.is_empty())?;
        // the variable density's face viscosity takes ν_t from ν + ν_t with a constant ν
        if phys.density.is_variable() && mat.non_newtonian.is_some() {
            return Err(err(
                format!("{} is a non-Newtonian fluid, and a density that varies is for Newtonian fluids", mat.name),
                &pnode,
                "set the density model to constant or Boussinesq, or pick a Newtonian material",
            ));
        }
        let heat = Heat { units: [heat.units, gases.as_ref().map(|g| g.units()).unwrap_or_default()].concat(), ..heat };
        // ventilation and indoor climate: the age of air and what comfort and humidity need
        let ventilation = crate::ventilation::build(&mut flow, phys, &patch_boundary, &wall_patches, &pnode)?;
        let heat = Heat { units: [heat.units, ventilation.as_ref().map(|v| v.units()).unwrap_or_default()].concat(), ..heat };
        // a liquid film on the walls, on the mesh the flow is solved on
        let film = crate::film::case::build(phys, &flow.m.mesh, &patch_boundary, &pnode)?;
        // its heat, evaporation and icing, coupled to the gas's temperature and vapour (not on
        // walls shared with a conducting solid)
        if let Some(f) = &film {
            let solid_faces: Vec<usize> = cht.iter().flat_map(|c| c.interfaces.iter().flat_map(|i| i.fluid_faces.iter().copied()).chain(c.thin_walls.iter().flat_map(|t| t.faces.iter().copied()))).collect();
            crate::film::case::couple(f, &mut flow, phys, &mat, &patch_boundary, heat.rho_cp, transient, &solid_faces, &pnode)?;
        }
        // broadband noise sources: worked out from the flow, which does not feel them
        let broadband = crate::broadband::BroadbandRun::build(setup, phys, rho);
        // the solar load: the sun on the walls, with the shadows of the model's own walls
        let solar = crate::solar::SolarRun::build(&flow, phys, &patch_boundary, heat.rho_cp, &pnode)?;
        let mut s = FvSolver {
            handover_notes: Vec::new(),
            flow,
            region: region.into(),
            physics_node: pnode.clone(),
            rho,
            transient,
            steps: 0,
            outer: 0,
            last: None,
            body_patches,
            body_cg,
            wall_patches,
            velocity: vec![],
            pressure: vec![],
            cell_fields: vec![],
            face_fields: vec![],
            wall_distance,
            overset: None,
            heat,
            stats,
            auto_dt,
            step_tolerance: STEP_TOLERANCE,
            inlet_eddies,
            display,
            rotation,
            cht,
            solid_notes,
            gases,
            sliding,
            start_iterations: if tetrahedral { usize::MAX } else { LIMITED_START },
            tetrahedral,
            time_scheme: crate::ops::TimeScheme::Bdf2,
            own_numerics: None,
            limiting: Default::default(),
            les: matches!(model, Some(crate::turbulence::Model::Les(_))),
            fire,
            reactions,
            ventilation,
            mixing,
            film,
            broadband,
            solar,
            functions: functions.trouble,
            function_notes: functions.notes,
            #[cfg(feature = "gpu")]
            gpu: GpuLink::default(),
        };
        s.sync_fields();
        Ok(s)
    }

    /// Move the inlets' synthetic eddies on by `dt` and give the inlet faces the velocity of
    /// the new time level: the steady inflow plus the eddies' fluctuations.
    #[allow(clippy::needless_range_loop)]
    fn synthetic_inflow(&mut self, dt: f64) {
        let ni = self.flow.m.n_internal();
        for e in self.inlet_eddies.iter_mut() {
            e.eddies.advance(dt);
            let faces = self.flow.m.mesh.patches()[e.patch].faces();
            for (f, du) in faces.zip(e.eddies.fluctuations()) {
                for i in 0..3 {
                    self.flow.u[i].boundary[f - ni] = e.mean[i] + du[i];
                }
            }
        }
    }

    /// The liquid film on the walls, if the physics has one: shared with the particle tracking,
    /// which puts the droplets into it, and settled at the end of a steady run
    /// ([`crate::film::FilmRun::settle`]).
    pub fn film(&self) -> Option<&crate::film::FilmLink> {
        self.film.as_ref()
    }

    /// The solids that conduct heat with the fluid, if the case has any.
    pub fn cht(&self) -> Option<&crate::cht::Cht> {
        self.cht.as_ref()
    }

    /// What building the solids noted: their meshes, faces that found no partner.
    pub fn solid_notes(&self) -> &[String] {
        &self.solid_notes
    }

    /// What the functions the boundaries' values follow give at the start.
    pub fn function_notes(&self) -> &[String] {
        &self.function_notes
    }

    /// The ventilation and comfort results, if the physics asks for them.
    pub fn ventilation(&self) -> Option<&crate::ventilation::VentilationRun> {
        self.ventilation.as_ref()
    }

    /// The solar load, if the physics has one.
    pub fn solar(&self) -> Option<&crate::solar::SolarRun> {
        self.solar.as_ref()
    }

    /// "Heat flow" (W into the fluid), "Wall heat flux" (W/m²) or "Wall temperature" (K) over
    /// surface `surface`: a boundary of the fluid, or a surface of a solid where it does not
    /// touch the fluid (heat out of the solid). None for other fields or without heat.
    fn wall_heat(&self, field: &str, surface: &str) -> Option<(f64, String)> {
        let rho_cp = self.heat.rho_cp?;
        let t = self.flow.scalar_index("T")?;
        let m = &self.flow.m;
        let (mut q, mut ta, mut a) = (0.0, 0.0, 0.0);
        if m.mesh.patch(surface).is_some() {
            let ni = m.n_internal();
            let sf = m.mesh.face_areas();
            for (f, qk) in self.flow.scalar_wall_flux(t, &[surface]) {
                let area = fluidcraft_mesh::geom::norm(sf[f]);
                q += qk * rho_cp * area;
                ta += self.flow.scalars[t].field.boundary[f - ni] * area;
                a += area;
            }
        } else {
            (q, ta, a) = self.cht.as_ref()?.surface_heat(surface)?;
        }
        match field {
            "Heat flow" => Some((q, "W".into())),
            "Wall heat flux" => Some((q / a.max(1e-300), "W/m²".into())),
            "Wall temperature" => Some((ta / a.max(1e-300), "K".into())),
            _ => None,
        }
    }

    /// The solid called `zone` and its average (or integral) temperature, K (K·m³).
    fn solid_temperature(&self, zone: &str, integral: bool) -> Option<(f64, String)> {
        let c = self.cht.as_ref()?;
        let s = &c.solids[c.solid_index(zone)?];
        let vol = s.m.mesh.cell_volumes();
        let sum: f64 = s.t.cells.iter().zip(vol).map(|(t, v)| t * v).sum();
        Some(if integral {
            (sum, "K·m³".into())
        } else {
            (sum / vol.iter().sum::<f64>().max(1e-300), "K".into())
        })
    }

    /// Copy velocity and pressure (Pa) for [`FieldSource`].
    pub fn sync_fields(&mut self) {
        let n = self.flow.m.n_cells();
        self.velocity = (0..n)
            .flat_map(|c| [0, 1, 2].map(|i| self.flow.u[i].cells[c]))
            .collect();
        self.pressure = self.flow.p.cells.iter().map(|p| p * self.rho).collect();
        let nu = self.flow.settings.nu;
        let rho = self.rho;
        let info = |name: &str, unit: &str, components: usize| FieldInfo {
            name: name.into(),
            unit: unit.into(),
            components,
        };
        let mut cells = vec![];
        if let Some(t) = &self.flow.turbulence {
            let tm = &t.model;
            if let Some(k) = tm.k() {
                cells.push((info("Turbulent kinetic energy", "m²/s²", 1), k.to_vec()));
            }
            if let Some(w) = tm.omega() {
                cells.push((info("Specific dissipation rate", "1/s", 1), w.into_owned()));
            }
            if let Some(e) = tm.epsilon() {
                cells.push((info("Turbulent dissipation rate", "m²/s³", 1), e.into_owned()));
            }
            if let Some(v) = tm.nu_tilde() {
                cells.push((info("Modified turbulent viscosity", "m²/s", 1), v.to_vec()));
            }
            if let Some(g) = tm.intermittency() {
                cells.push((info("Intermittency", "", 1), g.to_vec()));
            }
            cells.push((
                info("Turbulent viscosity", "Pa·s", 1),
                t.nut().iter().map(|v| v * rho).collect(),
            ));
            // (against the cell's own molecular viscosity where it varies)
            cells.push((
                info("Turbulent viscosity ratio", "", 1),
                t.nut().iter().enumerate().map(|(c, v)| v / t.local_nu.as_ref().map_or(nu, |l| l.cells[c])).collect(),
            ));
            for (name, unit, v) in tm.output_fields() {
                cells.push((info(name, unit, 1), v.into_owned()));
            }
            if let Some(c) = &t.curvature {
                cells.push((info("Curvature correction factor", "", 1), c.factor.clone()));
            }
        }
        // runs in time: the Courant number of the step in each cell (an LES or DES wants it at ½ to 1)
        if let Some(tr) = &self.flow.transient {
            let co = crate::scale_resolving::cell_courant(&self.flow.m, &self.flow.flux, tr.dt);
            cells.push((info("Courant number", "", 1), co));
        }
        if let Some(st) = &self.stats {
            for (name, unit, k, v) in st.fields(rho) {
                cells.push((info(name, unit, k), v));
            }
        }
        if let Some(v) = &self.flow.laminar_viscosity {
            cells.push((info("Viscosity", "Pa·s", 1), v.dynamic()));
            cells.push((info("Shear rate", "1/s", 1), v.shear_rate.clone()));
        }
        if !self.wall_distance.is_empty() {
            cells.push((info("Wall distance", "m", 1), self.wall_distance.clone()));
        }
        // how strongly porous zones and nets hold the flow back
        if let Some(r) = crate::porous::zone_resistance(&self.flow) {
            cells.push((info("Zone resistance", "1/s", 1), r));
        }
        if let Some(v) = self.rotation.relative_velocity(&self.flow) {
            cells.push((info("Relative velocity", "m/s", 3), v));
        }
        // the force of the physics zones that show theirs (propeller disks, fans)
        for (name, f) in crate::actuator_disk::force_fields(&self.flow, rho) {
            cells.push((info(name, "N/m³", 3), f));
        }
        let scalar_info = |s: &crate::scalar::Transported| match s.spec.kind {
            crate::scalar::ScalarKind::Temperature => info("Temperature", "K", 1),
            crate::scalar::ScalarKind::Passive => info(&s.spec.name, self.heat.units.iter().find(|u| u.0 == s.spec.name).map_or("", |u| &u.1), 1),
        };
        cells.extend(self.flow.scalars.iter().map(|s| (scalar_info(s), s.field.cells.clone())));
        if let Some(g) = &self.gases {
            cells.extend(g.fields(&self.flow));
        }
        crate::phase_change::case::fields(&self.flow, &mut cells);
        if let Some(f) = &self.fire {
            cells.extend(f.fields(&self.flow));
        }
        if let Some(rx) = &self.reactions {
            cells.extend(rx.fields(&self.flow));
        }
        cells.extend(crate::mixture::case::fields(&self.flow));
        cells.extend(crate::properties::fields(&self.flow));
        // a compressible gas: its density, absolute and total pressure, Mach number, total temperature
        cells.extend(crate::allmach::case::fields(&self.flow));
        // wall shear stress and y+ on the no-slip wall faces
        let ni = self.flow.m.n_internal();
        let nb = self.flow.m.mesh.n_faces() - ni;
        let shear = self.flow.wall_shear();
        // the gas's shear and pressure on the liquid film
        if let Some(f) = &self.film {
            crate::film::case::gas_loads(f, &self.flow, &shear, rho);
        }
        let mut faces = vec![];
        if !shear.is_empty() {
            let own = self.flow.m.mesh.owner();
            let sf = self.flow.m.mesh.face_areas();
            let mut tau = vec![f64::NAN; 3 * nb];
            let mut yplus = vec![f64::NAN; nb];
            let mut cell_yplus = vec![f64::NAN; n];
            // the wall shear in the wall cells (summed over the cell's wall faces), for fields made from it
            let mut cell_tau = vec![f64::NAN; 3 * n];
            // (what the turbulence model sees; a laminar run reports with the reference value, as before)
            let local_nu = self.flow.turbulence.as_ref().and_then(|t| t.local_nu.as_ref());
            for (f, t) in &shear {
                let b = f - ni;
                tau[3 * b..3 * b + 3].copy_from_slice(&t.map(|v| v * rho));
                let a = fluidcraft_mesh::geom::norm(sf[*f]);
                let d = (fluidcraft_mesh::geom::dot(self.flow.m.delta[*f], sf[*f]) / a).abs();
                // (a non-Newtonian fluid: the viscosity at the wall)
                let nu = self.flow.laminar_viscosity.as_ref().map_or(nu, |v| v.nu_face[*f]);
                // (a viscosity that varies: the wall face's, μ/ρ of a gas, whose u_τ² is τ/ρ with that density too)
                let (nu, r) = local_nu.map_or((nu, 1.0), |l| (l.boundary[b], self.flow.density.as_ref().map_or(1.0, |d| d.boundary[b])));
                let ut = (fluidcraft_mesh::geom::norm(*t) / r).sqrt();
                yplus[b] = d * ut / nu;
                let c = own[*f];
                for k in 0..3 {
                    let v = t[k] * rho;
                    cell_tau[3 * c + k] = if cell_tau[3 * c + k].is_nan() { v } else { cell_tau[3 * c + k] + v };
                }
                cell_yplus[c] = if cell_yplus[c].is_nan() {
                    yplus[b]
                } else {
                    cell_yplus[c].max(yplus[b])
                };
            }
            cells.push((info("Wall y+", "", 1), cell_yplus));
            cells.push((info("Wall shear stress", "Pa", 3), cell_tau));
            faces.push((info("Wall shear stress", "Pa", 3), tau));
            faces.push((info("Wall y+", "", 1), yplus));
            // a transition model's intermittency in the wall cells: below ½ where the boundary
            // layer is laminar
            if let Some(g) = self.flow.turbulence.as_ref().and_then(|t| t.model.intermittency()) {
                let mut wall = vec![f64::NAN; nb];
                for (f, _) in &shear {
                    wall[f - ni] = g[own[*f]];
                }
                faces.push((info("Intermittency", "", 1), wall));
            }
            // rough walls: the roughness Reynolds number k_s⁺ = k_s u_τ/ν
            if let Some(v) = self.flow.turbulence.as_ref().and_then(|t| t.wall.roughness_reynolds_faces(&self.flow.m, nu)) {
                faces.push((info("Roughness Reynolds number", "", 1), v));
            }
        }
        // heat flux into the fluid on the walls, W/m²
        if let (Some(rho_cp), Some(t)) = (self.heat.rho_cp, self.flow.scalar_index("T")) {
            let walls: Vec<&str> = self.wall_patches.iter().map(String::as_str).collect();
            let q = self.flow.scalar_wall_flux(t, &walls);
            if !q.is_empty() {
                let mut v = vec![f64::NAN; nb];
                for (f, qk) in q {
                    v[f - ni] = qk * rho_cp;
                }
                faces.push((info("Wall heat flux", "W/m²", 1), v));
                let tb = &self.flow.scalars[t].field.boundary;
                let mut tw = vec![f64::NAN; nb];
                for w in &walls {
                    if let Some(p) = self.flow.m.mesh.patch(w) {
                        for f in p.faces() {
                            tw[f - ni] = tb[f - ni];
                        }
                    }
                }
                faces.push((info("Wall temperature", "K", 1), tw));
            }
        }
        // thermal radiation: its fields, and its share of the wall heat flux and temperature
        if let (Some(r), Some(t)) = (&self.flow.radiation, self.flow.scalar("T")) {
            r.report(&self.flow.m, &t.cells, &mut cells, &mut faces);
        }
        // the temperature and what else the flow carries, on the boundary faces: what comes in and what leaves there (a wall
        // that balances its heat with radiation has its own temperature)
        let walls: Vec<f64> = faces.iter().find(|(i, _)| i.name == "Wall temperature").map(|(_, t)| t.clone()).unwrap_or_default();
        for s in &self.flow.scalars {
            let mut v = s.field.boundary.clone();
            if s.spec.kind == crate::scalar::ScalarKind::Temperature {
                v.iter_mut().zip(&walls).filter(|(_, w)| w.is_finite()).for_each(|(v, w)| *v = *w);
            }
            faces.push((scalar_info(s), v));
        }
        if let Some(d) = &self.flow.density {
            faces.push((info("Density", "kg/m³", 1), d.boundary.iter().map(|r| r * rho).collect()));
        }
        faces.extend(crate::allmach::case::face_fields(&self.flow));
        // ventilation: the local air change index, humidity, the walls' dew point margin (the
        // comfort fields wait until they are asked for)
        if let Some(v) = self.ventilation.as_mut() {
            v.refresh(&self.flow, &mut cells, &mut faces);
        }
        // broadband noise sources: Proudman's acoustic power, the walls' boundary-layer power
        if let Some(b) = &self.broadband {
            b.fields(&self.flow, &shear, &mut cells, &mut faces);
        }
        // the solar load: what each wall absorbs, and where the direct sun reaches
        if let Some(s) = &self.solar {
            s.fields(&self.flow, &mut cells, &mut faces);
        }
        // the bands of the mixing planes, on both sides of each
        if let Some(mp) = &self.mixing {
            cells.push((info("Mixing plane band", "", 1), mp.band_cells(&self.flow.m)));
            faces.push((info("Mixing plane band", "", 1), mp.band_field(&self.flow.m)));
        }
        // the flow on every boundary face, for reports on boundaries: the velocity, the pressure
        // (Pa), and the mass (kg/s) and the volume (m³/s) that leave the fluid through it
        let ub: Vec<f64> = (0..nb).flat_map(|b| [0, 1, 2].map(|i| self.flow.u[i].boundary.get(b).copied().unwrap_or(f64::NAN))).collect();
        faces.push((info("Velocity", "m/s", 3), ub));
        faces.push((info("Pressure", "Pa", 1), self.flow.p.boundary.iter().map(|p| p * rho).collect()));
        // (where the density varies, the mass is that of the fluid on the face)
        let mass = self.flow.density.as_ref().map_or(&self.flow.flux, |d| &d.mass_flux);
        faces.push((info("Mass flux", "kg/s", 1), mass.iter().skip(ni).map(|q| q * rho).collect()));
        faces.push((info("Volume flux", "m³/s", 1), self.flow.flux.iter().skip(ni).copied().collect()));
        self.cell_fields = cells;
        self.face_fields = faces;
    }

    fn patches_of(&self, body: &Option<String>, setup_order: Option<usize>) -> Vec<&str> {
        match (body, setup_order) {
            (_, Some(k)) => self
                .body_patches
                .get(k)
                .map(|v| v.iter().map(String::as_str).collect())
                .unwrap_or_default(),
            (Some(name), None) => self
                .flow
                .m
                .mesh
                .patches()
                .iter()
                .filter(|p| p.name == *name)
                .map(|p| p.name.as_str())
                .collect(),
            // the whole part: the walls of the parts. The tunnel's own no-slip walls (a road that
            // moves with the wind, a floor at rest) are not the part's, so the drag of a car does
            // not count the friction on the road; a case with no other wall (a channel, a plate
            // on the floor) takes them
            (None, None) => {
                let own: Vec<&str> = self.wall_patches.iter().map(String::as_str).filter(|p| !p.starts_with("domain/")).collect();
                if own.is_empty() {
                    self.wall_patches.iter().map(String::as_str).collect()
                } else {
                    own
                }
            }
        }
    }

    /// Force (N) and moment (N·m about `origin`) on the given patches.
    fn loads(&self, patches: &[&str], origin: V3) -> (V3, V3) {
        self.loads_of(&self.flow.patch_face_forces(patches), patches, origin)
    }

    /// [`FvSolver::loads`] from face forces computed before ([`Simple::patch_face_forces`] of
    /// these patches or more), so that reports on the same walls share their gradients.
    fn loads_of(&self, faces: &[(String, Vec<(V3, V3)>)], patches: &[&str], origin: V3) -> (V3, V3) {
        let (mut f, mut mo) = ([0.0; 3], [0.0; 3]);
        let on = faces.iter().filter(|(p, _)| patches.contains(&p.as_str()));
        for &(x, df) in on.flat_map(|(_, faces)| faces) {
            let df = df.map(|v| v * self.rho);
            let r = [x[0] - origin[0], x[1] - origin[1], x[2] - origin[2]];
            for i in 0..3 {
                f[i] += df[i];
            }
            mo[0] += r[1] * df[2] - r[2] * df[1];
            mo[1] += r[2] * df[0] - r[0] * df[2];
            mo[2] += r[0] * df[1] - r[1] * df[0];
        }
        (f, mo)
    }

    fn nearest_cell(&self, x: V3) -> usize {
        let cc = self.flow.m.mesh.cell_centres();
        (0..cc.len())
            .min_by(|&a, &b| {
                let d = |c: usize| (0..3).map(|i| (cc[c][i] - x[i]).powi(2)).sum::<f64>();
                d(a).total_cmp(&d(b))
            })
            .unwrap_or(0)
    }

    fn residuals(&self) -> Vec<Residual> {
        let Some(r) = self.last else { return vec![] };
        let names = ["Ux", "Uy", "Uz"];
        let mut v: Vec<Residual> = (0..self.flow.dims)
            .map(|i| Residual {
                field: names[i].into(),
                value: r.u[i],
            })
            .collect();
        v.push(Residual {
            field: "p".into(),
            value: r.p,
        });
        v.push(Residual {
            field: "continuity".into(),
            value: r.continuity,
        });
        // the turbulence model's equations, under its variables' names
        if let Some(t) = &self.flow.turbulence {
            v.extend(t.equation_residuals().into_iter().map(|(name, value)| Residual {
                field: name.into(),
                value,
            }));
        }
        for s in &self.flow.scalars {
            v.push(Residual {
                field: if s.spec.name == "T" { "energy".into() } else { s.spec.name.clone() },
                value: s.residual,
            });
        }
        if let Some(c) = &self.cht {
            v.extend(c.solids.iter().map(|s| Residual {
                field: format!("solid {}", s.name),
                value: s.residual,
            }));
        }
        v
    }

    /// The equation of the turbulence model that had no solution last, by its variable's name: its residual is no number, and its field
    /// stays as it was or falls to its floor while the flow goes on.
    fn unsolved_turbulence(&self) -> Option<String> {
        let t = self.flow.turbulence.as_ref()?;
        // the device's residuals of the first two come with those of the flow
        let last = self.last.map_or([0.0; 2], |r| r.turbulence);
        let own = t.equation_residuals();
        let k = own.iter().map(|r| r.1).zip(last.into_iter().chain(std::iter::repeat(0.0))).position(|(a, b)| !(a.is_finite() && b.is_finite()))?;
        Some(own[k].0.to_string())
    }

    /// An error once the run has diverged: a cell whose pressure is no number or whose velocity no flow can have ([`crate::sane`]), a
    /// temperature, a gas or another transported quantity that is no number, or a turbulence equation without a solution.
    fn check_diverged(&self) -> Result<(), SolverError> {
        let flow = &self.flow;
        let velocity = |c: usize| [0, 1, 2].map(|i| flow.u[i].cells[c]);
        // what diverged, the cell if one is known, and the under-relaxation that steadies it
        let (what, c, (label, field, now)) = if let Some(c) = (0..flow.m.n_cells()).find(|&c| !(flow.p.cells[c].is_finite() && crate::sane(velocity(c)))) {
            let speed = fluidcraft_mesh::geom::norm(velocity(c));
            let reached = if speed.is_finite() && !crate::sane(velocity(c)) { format!(": its speed reached {speed:.1e} m/s") } else { String::new() };
            (format!("the flow diverged{reached}"), Some(c), ("Momentum", "momentum_relaxation", Some(flow.settings.alpha_u)))
        } else if let Some((s, c)) = flow.scalars.iter().find_map(|s| s.field.cells.iter().position(|v| !v.is_finite()).map(|c| (s, c))) {
            let name = if s.spec.name == "T" { "temperature" } else { &s.spec.name };
            (format!("the {name} diverged"), Some(c), ("Energy", "energy_relaxation", Some(flow.scalar_relax)))
        } else if let Some(name) = self.unsolved_turbulence() {
            let now = flow.turbulence.as_ref().and_then(|t| t.model.relaxation());
            (format!("the turbulence diverged: the equation for {name} has no solution"), None, ("Turbulence", "turbulence_relaxation", now))
        } else {
            return Ok(());
        };
        let mut e = SolverError {
            node: Some(NodePath("solvers/solver".into())),
            cell: c.map(|c| (0, c)),
            position: c.map(|c| flow.m.mesh.cell_centres()[c]),
            hint: Some({
                let near = if c.is_some() { " near this point" } else { "" };
                if self.transient {
                    format!("set a shorter Time step on the physics ({}, value.set, field time_step), or check the mesh quality{near}", self.physics_node)
                } else {
                    let now = now.map(|v| format!(" (now {v})")).unwrap_or_default();
                    format!("lower {label} under-relaxation{now} under Solver > Numerics (value.set on solvers/solver, field {field}), or check the mesh quality{near}")
                }
            }),
            ..SolverError::new(what)
        };
        if self.transient {
            // half the time step the run was taking
            if let (Some(t), false) = (&flow.transient, self.physics_node.is_empty()) {
                let dt = fluidcraft_case::solver::two_digits(t.dt / 2.0);
                e = e.with_fix(
                    format!("Halve the time step to {dt} s and run again"),
                    "value.set",
                    serde_json::json!({"node": self.physics_node, "field": "time_step", "value": dt}),
                );
            }
        } else if let Some(now) = now {
            // half the under-relaxation, down to 0.1
            let lower = fluidcraft_case::solver::two_digits(now / 2.0).max(0.1);
            if lower < now {
                let title = format!("Lower the {} under-relaxation to {lower} and run again", label.to_lowercase());
                e = e.with_fix(title, "value.set", serde_json::json!({"node": "solvers/solver", "field": field, "value": lower}));
            }
        }
        Err(e)
    }

    /// Value of field `name` component `k` in cell `c` (SI units).
    fn cell_value(&self, name: &str, c: usize, k: usize) -> Option<f64> {
        match name {
            "Velocity" => Some(self.flow.u[k.min(2)].cells[c]),
            "Pressure" => Some(self.flow.p.cells[c] * self.rho),
            "Temperature" => self.flow.scalar("T").map(|t| t.cells[c]),
            "Liquid fraction" | "Solid fraction" => crate::phase_change::case::cell_value(&self.flow, name, c),
            _ if self.ventilation.as_ref().is_some_and(|v| v.lazy_unit(name).is_some()) => self.ventilation.as_ref()?.lazy(&self.flow, name)?.get(c).copied(),
            _ => self.flow.scalar(name).map(|t| t.cells[c]).or_else(|| {
                let (i, v) = self.cell_fields.iter().find(|(i, _)| i.name == name)?;
                v.get(c * i.components + k.min(i.components - 1)).copied()
            }),
        }
    }
}

impl Checkpointable for FvSolver {
    fn save(&self, w: &mut Writer) {
        w.u64("cells", self.flow.m.n_cells() as u64);
        w.u64("steps", self.steps as u64);
        let mut fields: Vec<(String, &crate::field::ScalarField)> = self
            .flow
            .u
            .iter()
            .enumerate()
            .map(|(i, u)| (format!("u{i}"), u))
            .collect();
        fields.push(("p".into(), &self.flow.p));
        for s in &self.flow.scalars {
            fields.push((format!("scalar.{}", s.spec.name), &s.field));
        }
        if let Some(t) = &self.flow.turbulence {
            for f in t.model.fields() {
                fields.push((f.name.clone(), f));
            }
            w.f64s("nut", t.nut());
            w.str("turbulence.layout", &t.layout());
            for (name, v) in t.model.state() {
                w.f64s(name, v);
            }
            t.save(w);
        }
        if let Some(v) = &self.flow.laminar_viscosity {
            w.f64s("viscosity", &v.nu);
            w.f64s("viscosity.faces", &v.nu_face);
            w.f64s("shear_rate", &v.shear_rate);
        }
        for (name, f) in fields {
            w.f64s(&name, &f.cells);
            w.f64s(&format!("{name}.boundary"), &f.boundary);
            if let Some(o) = &f.old {
                w.f64s(&format!("{name}.old"), o);
            }
            if let Some(o) = &f.old_old {
                w.f64s(&format!("{name}.old_old"), o);
            }
        }
        if let Some(c) = &self.cht {
            c.save(w);
        }
        w.f64s("flux", &self.flow.flux);
        if let Some(r) = &self.flow.resisted {
            w.f64s("resisted", r);
        }
        w.f64s("walls", &self.flow.walls);
        self.flow.outlets.save(w);
        self.flow.save_openings(w);
        if let Some(st) = &self.stats {
            st.save(w);
        }
        for e in &self.inlet_eddies {
            e.eddies.save(w, &format!("sem.{}", e.patch));
        }
        if let Some(r) = &self.flow.radiation {
            r.save(w);
        }
        // a density that varies has its own levels before, and a mass flux (the mixture model writes them itself)
        if let Some(d) = self.flow.density.as_ref().filter(|_| self.flow.mixture.is_none()) {
            d.save(w, "density");
        }
        if let Some(p) = &self.flow.phase_change {
            p.save(w);
        }
        for (k, s) in self.flow.sources.iter().enumerate() {
            s.save(w, &format!("source.{k}"));
        }
        if let Some(f) = &self.fire {
            f.save(w);
        }
        if let Some(rx) = &self.reactions {
            rx.save(&self.flow, w);
        }
        crate::mixture::case::save(&self.flow, w);
        if let Some(t) = &self.flow.transient {
            w.f64("time", t.time);
            w.f64("dt", t.dt);
            if let Some(f) = &t.flux_old {
                w.f64s("flux.old", f);
            }
            if let Some(f) = &t.flux_old_old {
                w.f64s("flux.old_old", f);
            }
        }
        if let Some(z) = &self.sliding {
            z.save(&self.flow, w);
        }
        if let Some(f) = &self.film {
            f.lock().save(w);
        }
    }

    fn load(&mut self, r: &mut Reader) -> Result<(), CheckpointError> {
        // the host's fields change under the device's solver: it is made again from them at the next step
        #[cfg(feature = "gpu")]
        self.gpu_remake();
        if r.u64("cells")? as usize != self.flow.m.n_cells() {
            return Err(CheckpointError::Mismatch("the checkpoint is for another mesh".into()));
        }
        // a sliding zone turns to where it stood first, so that the face data fit
        if let Some(z) = self.sliding.as_mut() {
            z.before_load(&mut self.flow, r)?;
        }
        self.steps = r.u64("steps")? as usize;
        let opt = |r: &Reader, name: &str| -> Result<Option<Vec<f64>>, CheckpointError> {
            if r.has(name) {
                r.f64s(name).map(Some)
            } else {
                Ok(None)
            }
        };
        for i in 0..4 {
            let name = if i < 3 { format!("u{i}") } else { "p".to_string() };
            let f = if i < 3 { &mut self.flow.u[i] } else { &mut self.flow.p };
            r.f64s_into(&name, &mut f.cells)?;
            r.f64s_into(&format!("{name}.boundary"), &mut f.boundary)?;
            f.old = opt(r, &format!("{name}.old"))?;
            f.old_old = opt(r, &format!("{name}.old_old"))?;
        }
        // (checkpoints from before a scalar was added start it from its initial value)
        for s in self.flow.scalars.iter_mut() {
            let name = format!("scalar.{}", s.spec.name);
            if r.has(&name) {
                let f = &mut s.field;
                r.f64s_into(&name, &mut f.cells)?;
                r.f64s_into(&format!("{name}.boundary"), &mut f.boundary)?;
                f.old = opt(r, &format!("{name}.old"))?;
                f.old_old = opt(r, &format!("{name}.old_old"))?;
            }
        }
        // the turbulence model of the restart file is the case's, or the case's was changed since
        // (stop, change the model, continue): then its fields are estimated from the file's
        let mut switched = false;
        let nu = self.flow.settings.nu;
        if let Some(t) = self.flow.turbulence.as_mut() {
            if t.same_layout(r) {
                for f in t.model.fields_mut() {
                    let name = f.name.clone();
                    r.f64s_into(&name, &mut f.cells)?;
                    r.f64s_into(&format!("{name}.boundary"), &mut f.boundary)?;
                    f.old = opt(r, &format!("{name}.old"))?;
                    f.old_old = opt(r, &format!("{name}.old_old"))?;
                }
                r.f64s_into("nut", t.model.nut_mut())?;
                // (checkpoints written before a model had this state start it afresh)
                for (name, v) in t.model.state_mut() {
                    if r.has(name) {
                        r.f64s_into(name, v)?;
                    }
                }
            } else {
                switched = true;
                self.handover_notes = t.hand_over(r, nu)?;
            }
        }
        if let Some(c) = self.cht.as_mut() {
            c.load(r)?;
        }
        r.f64s_into("flux", &mut self.flow.flux)?;
        // (without it, or from another mesh's faces: as if the pressure had come to all of what the fluxes give)
        self.flow.resisted = opt(r, "resisted")?.filter(|v| v.len() == self.flow.m.mesh.n_faces());
        let walls = self.flow.walls.len();
        self.flow.walls = opt(r, "walls")?.filter(|v| v.len() == walls).unwrap_or_else(|| vec![0.0; walls]);
        self.flow.outlets.load(&self.flow.m, &mut self.flow.p, r)?;
        self.flow.load_openings(r)?;
        if let Some(st) = self.stats.as_mut() {
            st.load(r)?;
        }
        for e in self.inlet_eddies.iter_mut() {
            e.eddies.load(r, &format!("sem.{}", e.patch))?;
        }
        if let Some(rad) = self.flow.radiation.as_mut() {
            rad.load(&self.flow.m, r)?;
        }
        crate::phase_change::case::load(&mut self.flow, r)?;
        for (k, s) in self.flow.sources.iter_mut().enumerate() {
            s.load(r, &format!("source.{k}"))?;
        }
        if r.has("time") {
            self.flow.start_transient(r.f64("dt")?, self.time_scheme);
            let t = self.flow.transient.as_mut().unwrap();
            t.time = r.f64("time")?;
            t.flux_old = opt(r, "flux.old")?;
            t.flux_old_old = opt(r, "flux.old_old")?;
        }
        // a non-Newtonian viscosity (a checkpoint without it starts it from the velocity)
        if let Some(v) = self.flow.laminar_viscosity.as_mut() {
            if r.has("viscosity") && r.has("viscosity.faces") {
                r.f64s_into("viscosity", &mut v.nu)?;
                r.f64s_into("viscosity.faces", &mut v.nu_face)?;
                if r.has("shear_rate") {
                    r.f64s_into("shear_rate", &mut v.shear_rate)?;
                }
            } else {
                v.update(&self.flow.m, &self.flow.u, self.flow.wall_spin.as_deref());
            }
        }
        if self.flow.mixture.is_none() {
            self.flow.load_density(r)?;
        }
        if let Some(z) = self.sliding.as_mut() {
            z.after_load(&mut self.flow, r, &mut self.display, &mut self.wall_distance)?;
        }
        if let Some(f) = self.fire.as_mut() {
            f.load(r)?;
        }
        if let Some(rx) = self.reactions.as_mut() {
            rx.load(&mut self.flow, r)?;
        }
        crate::mixture::case::load(&mut self.flow, r)?;
        if let Some(f) = &self.film {
            f.lock().load(r)?;
        }
        // the wall state of an older checkpoint, which has none, comes from the velocity
        let nu = self.flow.settings.nu;
        self.flow.sync_turbulence_viscosity();
        if let Some(t) = self.flow.turbulence.as_mut() {
            t.refresh_wall(&self.flow.m, &self.flow.u, nu);
            if !switched {
                t.load(r)?;
            }
        }
        self.sync_fields();
        Ok(())
    }
}

impl FieldSource for FvSolver {
    fn zones(&self) -> Vec<ZoneInfo> {
        let mut v = vec![ZoneInfo {
            name: self.region.clone(),
            cells: self.flow.m.n_cells(),
        }];
        // each solid that conducts heat is a zone of its own
        if let Some(c) = &self.cht {
            v.extend(c.solids.iter().map(|s| ZoneInfo { name: s.name.clone(), cells: s.m.n_cells() }));
        }
        v
    }
    fn names(&self, zone: usize) -> Vec<FieldInfo> {
        if zone > 0 {
            return vec![FieldInfo { name: "Temperature".into(), unit: "K".into(), components: 1 }];
        }
        let mut v = vec![
            FieldInfo {
                name: "Velocity".into(),
                unit: "m/s".into(),
                components: 3,
            },
            FieldInfo {
                name: "Pressure".into(),
                unit: "Pa".into(),
                components: 1,
            },
        ];
        v.extend(self.cell_fields.iter().map(|(i, _)| i.clone()));
        v.extend(self.ventilation.iter().flat_map(|w| w.lazy_names()));
        // the liquid film, in the cells next to its walls (as it is now)
        if let Some(f) = &self.film {
            v.extend(crate::film::case::field_infos(f));
        }
        v
    }
    fn cell_values(&self, zone: usize, name: &str) -> Option<Cow<'_, [f64]>> {
        if zone > 0 {
            let s = self.cht.as_ref()?.solids.get(zone - 1)?;
            return (name == "Temperature").then(|| Cow::Borrowed(&s.t.cells[..]));
        }
        // the old name of the viscosity ratio still reads
        let name = if name == "Eddy viscosity ratio" {
            "Turbulent viscosity ratio"
        } else {
            name
        };
        if let Some(v) = self.ventilation.as_ref().and_then(|v| v.lazy(&self.flow, name)) {
            return Some(Cow::Borrowed(v));
        }
        if let Some(v) = self.film.as_ref().and_then(|f| crate::film::case::cell_values(f, name, self.flow.m.mesh.owner(), self.flow.m.n_cells())) {
            return Some(Cow::Owned(v));
        }
        let v = match name {
            "Velocity" => &self.velocity,
            "Pressure" => &self.pressure,
            _ => &self.cell_fields.iter().find(|(i, _)| i.name == name)?.1,
        };
        (!v.is_empty()).then(|| Cow::Borrowed(&v[..]))
    }
    fn boundary_names(&self, zone: usize) -> Vec<FieldInfo> {
        if zone > 0 {
            return vec![
                FieldInfo { name: "Wall heat flux".into(), unit: "W/m²".into(), components: 1 },
                FieldInfo { name: "Wall temperature".into(), unit: "K".into(), components: 1 },
            ];
        }
        let mut v: Vec<FieldInfo> = self.face_fields.iter().map(|(i, _)| i.clone()).collect();
        if let Some(f) = &self.film {
            v.extend(crate::film::case::field_infos(f));
        }
        v
    }
    fn boundary_values(&self, zone: usize, name: &str) -> Option<Cow<'_, [f64]>> {
        if zone > 0 {
            // out of the solid (into the fluid on the surfaces they share)
            let (q, t) = self.cht.as_ref().filter(|c| zone <= c.solids.len())?.solid_wall_fields(zone - 1);
            return match name {
                "Wall heat flux" => Some(Cow::Owned(q)),
                "Wall temperature" => Some(Cow::Owned(t)),
                _ => None,
            };
        }
        // the liquid film's fields, as it is now
        let nb = self.flow.m.mesh.n_faces() - self.flow.m.n_internal();
        if let Some(v) = self.film.as_ref().and_then(|f| crate::film::case::field_values(f, name, nb)) {
            return Some(Cow::Owned(match &self.display {
                Some(d) => d.boundary_values(&v),
                None => v,
            }));
        }
        let v = self.face_fields.iter().find(|(i, _)| i.name == name).map(|(_, v)| &v[..])?;
        // (on the mesh scenes draw, when pairs or interfaces were joined)
        Some(match &self.display {
            Some(d) => Cow::Owned(d.boundary_values(v)),
            None => Cow::Borrowed(v),
        })
    }
    fn cell_mask(&self, zone: usize) -> Cow<'_, [CellType]> {
        if zone > 0 {
            let n = self.cht.as_ref().and_then(|c| c.solids.get(zone - 1)).map_or(0, |s| s.m.n_cells());
            return Cow::Owned(vec![CellType::Active; n]);
        }
        match &self.flow.constraint {
            Some(c) => Cow::Owned(c.cell_types()),
            None => Cow::Owned(vec![CellType::Active; self.flow.m.n_cells()]),
        }
    }
    fn mesh_view(&self, zone: usize) -> MeshView<'_> {
        let solid = self.cht.as_ref().and_then(|c| c.solids.get(zone.wrapping_sub(1)));
        MeshView::Poly {
            mesh: solid.map_or(self.display.as_ref().map_or(&self.flow.m.mesh, |d| &d.mesh), |s| &s.m.mesh),
            transform: Transform::default(),
        }
    }
}

impl Solver for FvSolver {
    fn name(&self) -> String {
        let model = match &self.flow.turbulence {
            Some(t) => t.model.model().label(),
            None => "laminar",
        };
        let name = if self.transient {
            format!("Finite volume, {model}, transient (PIMPLE)")
        } else {
            format!("Finite volume, {model}, steady (SIMPLEC)")
        };
        match &self.cht {
            Some(c) => format!("{name}, conjugate heat transfer ({} solids, {} thin walls)", c.solids.len(), c.thin_walls.len()),
            None => name,
        }
    }
    fn time(&self) -> f64 {
        match &self.flow.transient {
            Some(t) => t.time,
            None => self.steps as f64,
        }
    }
    fn take_load_notes(&mut self) -> Vec<String> {
        std::mem::take(&mut self.handover_notes)
    }
    fn max_dt(&self) -> Option<f64> {
        self.sliding.as_ref().map_or(self.auto_dt, |s| s.max_dt(self.auto_dt))
    }
    fn begin_step(&mut self, dt: f64) -> Result<(), SolverError> {
        self.outer = 0;
        if self.transient {
            if dt.is_nan() || dt <= 0.0 {
                return Err(err(
                    "the time step must be above zero",
                    "solvers/solver",
                    "set a time step",
                ));
            }
            match self.flow.transient {
                None => self.flow.start_transient(dt, self.time_scheme),
                Some(_) => self.flow.set_dt(dt),
            }
            // the device's solver is made before the host stores its old level: it stores its own
            #[cfg(feature = "gpu")]
            {
                self.gpu_ensure();
                if let Some(g) = self.gpu.dev.as_mut() {
                    if let Err(e) = g.set_dt(dt).and_then(|_| g.begin_step()) {
                        self.gpu_fall_back(format!("a time step could not be started on the GPU ({e})"));
                    }
                }
            }
            self.flow.begin_step();
            if let Some(why) = self.functions.lock().unwrap_or_else(|e| e.into_inner()).take() {
                return Err(err(why, &format!("regions/{}", self.region), "write a function that has a value all the time, e.g. max(1 - t / 1 s, 0) under a root (boundary.function)"));
            }
            if let Some(c) = self.cht.as_mut() {
                c.begin_step(dt, self.time_scheme);
            }
            if let Some(z) = self.sliding.as_mut() {
                z.advance(&mut self.flow, &mut self.display, &mut self.wall_distance)?;
            }
            if let Some(o) = self.overset.as_mut() {
                o.begin_step();
            }
            self.synthetic_inflow(dt);
            if let (Some(s), Some(t)) = (self.solar.as_mut(), &self.flow.transient) {
                s.at_time(&self.flow, t.time + dt);
            }
            if let (Some(g), Some(t)) = (&self.gases, &self.flow.transient) {
                let t0 = t.time;
                g.set_releases(&mut self.flow, t0, t0 + dt);
                if let Some(f) = self.fire.as_mut() {
                    f.set_sources(&mut self.flow, t0, t0 + dt);
                }
            }
            // the vapour the liquid film gave off over the last step
            if let Some(f) = &self.film {
                crate::film::case::vapour_to_gas(f, &mut self.flow, dt);
            }
        }
        Ok(())
    }
    fn outer_iter(&mut self, bodies: &[RigidBodyState]) -> Result<OuterInfo, SolverError> {
        for (cg, b) in self.body_cg.iter_mut().zip(bodies) {
            *cg = b.pos;
        }
        if let (Some(o), true, false) = (self.overset.as_mut(), self.outer == 0 && self.transient, bodies.is_empty()) {
            self.flow.constraint = None;
            let mv = o.update(bodies);
            self.flow.move_mesh(mv.points);
            self.flow.fill_uncovered(&mv.uncovered, &mv.known);
            self.flow.set_constraint(mv.constraint);
        }
        // a steady run starts with the convection gradient limited, until the flow has
        // settled from its starting field: unlimited from the first iteration, the default
        // sphere's prism layers diverge within two iterations, while released after
        // start_iterations (LIMITED_START unless set) it runs on to the more accurate solution with the full
        // gradient in all cells but the few that overreach (grad::for_convection)
        // (with a turbulence model the face values are bounded per face as well, see
        // momentum_convection)
        self.flow.limit_convection = if self.transient { self.tetrahedral } else { self.steps < self.start_iterations };
        // a fire's fuel comes in at the surroundings' temperature, against the latest one
        if let Some(f) = &self.fire {
            f.refresh(&mut self.flow);
        }
        if let Some(v) = &self.ventilation {
            v.update_source(&mut self.flow);
        }
        // the sun the walls absorb, on top of a fire's heat
        if let Some(s) = &self.solar {
            s.add_heat(&mut self.flow, self.fire.is_some());
        }
        // the mixing planes pass each side's averages to the other
        if let Some(mp) = self.mixing.as_mut() {
            mp.update(&mut self.flow);
        }
        // the reactions' sources from the latest state
        if let Some(rx) = self.reactions.as_mut() {
            rx.update(&mut self.flow, self.steps);
        }
        // the liquid film's surface temperature on its walls (runs in time with the film's heat on)
        if let Some(f) = &self.film {
            crate::film::case::to_gas(f, &mut self.flow);
        }
        #[cfg(feature = "gpu")]
        let on_device = self.gpu_iterate();
        #[cfg(not(feature = "gpu"))]
        let on_device: Option<crate::simple::Residuals> = None;
        let r = match on_device {
            Some(r) => r,
            None => self.flow.iterate(),
        };
        if let Some(rx) = self.reactions.as_mut() {
            rx.after_iteration(&self.flow);
        }
        // the solids with the fluid's new temperatures, then the fluid's shared walls from them
        // (a frozen energy leaves the solids' temperatures as they are too)
        let solid_residual = match self.cht.as_mut().filter(|_| !self.flow.freeze.energy) {
            Some(c) => {
                let res = c.solve_solids(&self.flow);
                c.to_fluid(&mut self.flow);
                res
            }
            None => 0.0,
        };
        self.outer += 1;
        self.last = Some(r);
        // the device's fields are on the device: a residual that is not a number brings them back for the error
        #[cfg(feature = "gpu")]
        if self.gpu.ahead && !r.finite() {
            self.gpu_pull();
        }
        #[cfg(feature = "gpu")]
        let device_ahead = self.gpu.ahead;
        #[cfg(not(feature = "gpu"))]
        let device_ahead = false;
        if !device_ahead {
            self.check_diverged()?;
        }
        // Steady: one iteration per pseudo step. Transient: until the step has converged.
        // the solids' temperatures too, when the run has conducting solids
        let converged = !self.transient || (r.below(self.flow.dims, self.step_tolerance) && solid_residual < self.step_tolerance);
        Ok(OuterInfo {
            residuals: self.residuals(),
            converged,
        })
    }
    fn end_step(&mut self) -> Result<StepInfo, SolverError> {
        #[cfg(feature = "gpu")]
        {
            // the host sees the fields of the step just made: read back, then the device's time moves on with the host's
            let unseen = self.gpu.ahead;
            self.gpu_pull();
            if unseen {
                self.check_diverged()?;
            }
            if self.transient {
                if let Some(g) = self.gpu.dev.as_mut() {
                    let _ = g.end_step();
                }
            }
        }
        self.steps += 1;
        let cfl = if self.transient {
            self.flow.end_step();
            if let (Some(st), Some(tr)) = (self.stats.as_mut(), self.flow.transient.as_ref()) {
                let u = &self.flow.u;
                let p = &self.flow.p.cells;
                st.add(tr.time, tr.dt, [&u[0].cells, &u[1].cells, &u[2].cells], p);
            }
            let dt = self.flow.transient.as_ref().unwrap().dt;
            Some(self.flow.courant(dt))
        } else {
            None
        };
        if let Some(f) = self.fire.as_mut() {
            f.end_step(&self.flow, self.flow.transient.as_ref().map_or(0.0, |t| t.dt));
        }
        if let Some(rx) = self.reactions.as_mut() {
            let dt = self.flow.transient.as_ref().map_or(0.0, |t| t.dt);
            rx.end_step(&mut self.flow, dt);
        }
        self.sync_fields();
        // the liquid film moves on by the time step, under the gas at its end
        if let (Some(f), Some(t)) = (&self.film, self.flow.transient.as_ref()) {
            f.lock().advance(t.dt);
        }
        Ok(StepInfo {
            time: self.time(),
            cfl_flow: cfl,
            cfl_iface: None,
            residuals: self.residuals(),
            outer_iters: self.outer,
        })
    }
    fn fields(&self) -> &dyn FieldSource {
        self
    }
    #[cfg(feature = "gpu")]
    fn device_label(&self) -> Option<String> {
        if self.gpu.wanted.is_some() {
            let mixed = self.gpu.wanted.as_ref().is_some_and(|w| w.mixed);
            Some(format!("GPU, {}, 64-bit numbers{}", self.gpu.adapter, if mixed { " (the pressure solve's multigrid cycle in 32-bit)" } else { "" }))
        } else {
            self.gpu.not_used.as_ref().map(|why| format!("CPU (GPU not used: {why})"))
        }
    }
    #[cfg(feature = "gpu")]
    fn take_device_note(&mut self) -> Option<String> {
        self.take_gpu_fallback().map(|why| format!("the run goes on the CPU from here: {why}"))
    }
    fn courant(&self, dt: f64) -> Option<(f64, f64)> {
        self.transient.then(|| self.flow.courant_stats(dt))
    }
    fn energy_spot(&self) -> Option<fluidcraft_case::solver::EnergySpot> {
        crate::sanity::excess(&self.flow).filter(|_| self.steps > 0)
    }
    fn limiting_courant(&self, dt: f64) -> Option<fluidcraft_case::solver::LimitingCourant> {
        let away = || self.limiting.get_or_init(|| crate::scale_resolving::limiting_cells(&self.flow.m.mesh, &self.flow.wall_faces(), self.les));
        self.transient.then(|| crate::scale_resolving::limiting_courant(&self.flow.m, &self.flow.flux, dt, away())).flatten()
    }
    fn courant_spot(&self, dt: f64) -> Option<fluidcraft_case::solver::CourantSpot> {
        let co = crate::scale_resolving::cell_courant(&self.flow.m, &self.flow.flux, dt);
        let spot = self.transient.then(|| fluidcraft_case::solver::CourantSpot::of(&co, self.flow.m.mesh.cell_centres(), None)).flatten()?;
        Some(fluidcraft_case::solver::CourantSpot { limiting: self.limiting_courant(dt), ..spot })
    }
    fn set_numerics(&mut self, n: &fluidcraft_case::numerics::FvNumerics) {
        // the device's solver has the relaxation, the schemes and the linear controls as they were made
        #[cfg(feature = "gpu")]
        self.gpu_remake();
        let st = &self.flow.settings;
        let turbulence = self.flow.turbulence.as_ref().and_then(|t| t.model.relaxation());
        let own = *self.own_numerics.get_or_insert(OwnNumerics {
            convection: st.convection,
            alpha_u: st.alpha_u,
            alpha_p: st.alpha_p,
            non_orth_correctors: st.non_orth_correctors,
            scalar_relax: self.flow.scalar_relax,
            turbulence,
        });
        use crate::ops::{Convection, TimeScheme};
        use fluidcraft_case::numerics::Order;
        let st = &mut self.flow.settings;
        // first order: upwind; second order is the solver's own scheme for the flow
        st.convection = if n.momentum_convection == Some(Order::First) { Convection::Upwind } else { own.convection };
        st.alpha_u = n.momentum_relaxation.unwrap_or(own.alpha_u);
        st.alpha_p = n.pressure_relaxation.unwrap_or(own.alpha_p);
        st.non_orth_correctors = n.mesh_correction_passes.unwrap_or(own.non_orth_correctors);
        self.flow.scalar_relax = n.energy_relaxation.unwrap_or(own.scalar_relax);
        if let (Some(t), Some(alpha)) = (self.flow.turbulence.as_mut(), n.turbulence_relaxation.or(own.turbulence)) {
            t.model.set_relaxation(alpha);
        }
        if let Some(t) = self.flow.turbulence.as_mut() {
            t.convection = if n.turbulence_convection == Some(Order::First) { Convection::Upwind } else { Convection::LimitedLinear };
        }
        self.start_iterations = n.start_iterations.unwrap_or(if self.tetrahedral { usize::MAX } else { LIMITED_START });
        // the expert settings of the linear solvers (their defaults are what the solver always used)
        let own = crate::simple::LinearControls::default();
        self.flow.linear.pressure.rel_tol = n.pressure_tolerance.unwrap_or(own.pressure.rel_tol);
        self.flow.linear.momentum.rel_tol = n.momentum_tolerance.unwrap_or(own.momentum.rel_tol);
        self.flow.linear.pressure.max_iter = n.pressure_max_iterations.unwrap_or(own.pressure.max_iter);
        self.flow.linear.momentum.max_iter = n.momentum_max_iterations.unwrap_or(own.momentum.max_iter);
        // the equations left unsolved, from the next iteration (an equation this run does not have
        // is not frozen)
        use fluidcraft_case::numerics::Equation;
        self.flow.freeze = crate::simple::Freeze {
            flow: n.is_frozen(Equation::Flow),
            turbulence: n.is_frozen(Equation::Turbulence) && self.flow.turbulence.is_some(),
            energy: n.is_frozen(Equation::Energy) && !self.flow.scalars.is_empty(),
        };
        // from the next time step (BDF2 takes first order itself until it has two old levels)
        self.time_scheme = if n.time_order == Some(Order::First) { TimeScheme::Euler } else { TimeScheme::Bdf2 };
        if let Some(t) = self.flow.transient.as_mut() {
            t.scheme = self.time_scheme;
        }
    }

    fn set_inner_tolerance(&mut self, tol: f64) {
        self.step_tolerance = tol;
    }
    fn sample(&self, reports: &[ReportSpec]) -> Vec<Sample> {
        let t = self.time();
        let unit_of = |field: &str| match field {
            "Velocity" => "m/s",
            "Pressure" => "Pa",
            "Temperature" => "K",
            _ => self
                .cell_fields
                .iter()
                .find(|(i, _)| i.name == field)
                .map(|(i, _)| i.unit.as_str())
                .or_else(|| self.ventilation.as_ref().and_then(|v| v.lazy_unit(field)))
                .unwrap_or(""),
        };
        let vol = self.flow.m.mesh.cell_volumes();
        // the face forces on every wall a force or moment report takes, computed once: the
        // gradients they need cost about as much as an iteration
        let mut walls: Vec<&str> = vec![];
        for r in reports {
            if let ReportQuantity::Force { body, .. } | ReportQuantity::Moment { body, .. } = &r.quantity {
                for p in self.patches_of(body, None) {
                    if !walls.contains(&p) {
                        walls.push(p);
                    }
                }
            }
        }
        let faces = if walls.is_empty() {
            vec![]
        } else {
            self.flow.patch_face_forces(&walls)
        };
        reports
            .iter()
            .filter_map(|r| {
                let (value, unit): (f64, String) = match &r.quantity {
                    ReportQuantity::SurfaceHeight { .. } => return None,
                    q if self.broadband.is_some() && crate::broadband::BroadbandRun::answers(q) => self.broadband.as_ref()?.sample(&self.flow, q)?,
                    q if self.solar.is_some() && crate::solar::SolarRun::answers(q) => self.solar.as_ref()?.sample(&self.flow, q)?,
                    ReportQuantity::Force { body, direction } => {
                        let (f, _) = self.loads_of(&faces, &self.patches_of(body, None), [0.0; 3]);
                        let n = (0..3)
                            .map(|i| direction[i] * direction[i])
                            .sum::<f64>()
                            .sqrt()
                            .max(1e-300);
                        ((0..3).map(|i| f[i] * direction[i] / n).sum(), "N".into())
                    }
                    ReportQuantity::Moment { body, axis, origin } => {
                        let (_, m) = self.loads_of(&faces, &self.patches_of(body, None), *origin);
                        let n = (0..3).map(|i| axis[i] * axis[i]).sum::<f64>().sqrt().max(1e-300);
                        ((0..3).map(|i| m[i] * axis[i] / n).sum(), "N·m".into())
                    }
                    ReportQuantity::FieldAt {
                        field,
                        point,
                        component,
                    } => {
                        let c = self.nearest_cell(*point);
                        (self.cell_value(field, c, *component)?, unit_of(field).into())
                    }
                    ReportQuantity::SurfaceAverage { field, surface, .. }
                        if matches!(field.as_str(), "Heat flow" | "Wall heat flux" | "Wall temperature") =>
                    {
                        self.wall_heat(field, surface)?
                    }
                    ReportQuantity::VolumeAverage { field, zone: Some(z), .. }
                    | ReportQuantity::VolumeIntegral { field, zone: Some(z), .. }
                        if field == "Temperature" && self.cht.as_ref().is_some_and(|c| c.solid_index(z).is_some()) =>
                    {
                        self.solid_temperature(z, matches!(r.quantity, ReportQuantity::VolumeIntegral { .. }))?
                    }
                    ReportQuantity::SurfaceAverage {
                        field,
                        surface,
                        component,
                    } => {
                        let m = &self.flow.m;
                        let patch = m.mesh.patches().iter().find(|p| p.name == *surface)?;
                        let ni = m.n_internal();
                        let sf = m.mesh.face_areas();
                        let (mut s, mut a) = (0.0, 0.0);
                        for f in patch.faces() {
                            let area = (0..3).map(|i| sf[f][i] * sf[f][i]).sum::<f64>().sqrt();
                            let v = match field.as_str() {
                                "Velocity" => self.flow.u[(*component).min(2)].boundary[f - ni],
                                "Pressure" => self.flow.p.boundary[f - ni] * self.rho,
                                _ => return None,
                            };
                            s += v * area;
                            a += area;
                        }
                        (s / a.max(1e-300), unit_of(field).into())
                    }
                    ReportQuantity::VolumeAverage { field, component, .. }
                    | ReportQuantity::VolumeIntegral { field, component, .. } => {
                        let mut s = 0.0;
                        for (c, v) in vol.iter().enumerate() {
                            s += self.cell_value(field, c, *component)? * v;
                        }
                        let total: f64 = vol.iter().sum();
                        if matches!(r.quantity, ReportQuantity::VolumeAverage { .. }) {
                            (s / total, unit_of(field).into())
                        } else {
                            let u = unit_of(field);
                            (s, if u.is_empty() { "m³".into() } else { format!("{u}·m³") })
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
    fn warnings(&self) -> Vec<String> {
        // the rotors' set-up warnings, then what the physics zones found (a coarse propeller
        // disk, a fan beyond its curve)
        let mut w = self.rotation.warnings.clone();
        w.extend(self.flow.sources.iter().flat_map(|s| s.warnings()));
        if let Some(mp) = &self.mixing {
            w.extend(mp.warnings());
        }
        w.extend(crate::mixture::case::warnings(&self.flow));
        if let Some(f) = &self.film {
            w.extend(f.lock().notes.iter().cloned());
        }
        // and a flow that cannot be, once there is one
        w.extend(self.energy_spot().map(|e| crate::sanity::note(&e)));
        w
    }
    fn report_lines(&self) -> Vec<String> {
        // what the physics zones report in SI units (a porous zone's pressure drop, a net's drag
        // and lift, a rotating zone's swirl, a propeller disk's thrust and advance ratio, a fan's
        // operating point), then the rotors' loads
        let mut lines = crate::porous::report_lines(&self.flow.source_report(), self.rho);
        lines.extend(self.rotation.summary(&self.flow, self.rho));
        if let Some(z) = &self.sliding {
            lines.extend(z.report_lines(&self.flow));
        }
        // the rotors' loading along their blades (blade-element disks, actuator lines)
        lines.extend(self.flow.sources.iter().flat_map(|s| s.table()));
        lines.extend(crate::phase_change::case::report_lines(&self.flow, self.rho));
        lines.extend(self.flow.turbulence.as_ref().and_then(|t| t.curvature.as_ref()).map(|c| c.summary()));
        if let Some(t) = &self.flow.turbulence {
            lines.extend(t.qcr.as_ref().map(|q| q.summary(&self.flow.m, &self.flow.u, t.nut())));
            lines.extend(t.model.summary());
        }
        if let Some(f) = &self.fire {
            lines.extend(f.report_lines(&self.flow));
        }
        if let Some(rx) = &self.reactions {
            lines.extend(rx.report_lines(&self.flow));
        }
        // ventilation and comfort: age, effectiveness, PMV and PPD, humidity, condensation
        lines.extend(self.ventilation.iter().flat_map(|v| v.report(&self.flow)));
        lines.extend(self.broadband.iter().flat_map(|b| b.report(&self.flow)));
        lines.extend(self.solar.iter().flat_map(|s| s.report(&self.flow)));
        if let Some(mp) = &self.mixing {
            lines.extend(mp.report_lines(&self.flow, self.rho));
        }
        lines.extend(crate::mixture::case::report_lines(&self.flow));
        // the liquid film on each wall, and where its liquid came from and went
        if let Some(f) = &self.film {
            lines.extend(f.lock().results(self.time()).lines());
        }
        // flow-split outlets, target flows and backflow at the outlets
        lines.extend(self.flow.outlet_lines(self.rho));
        // the solids: where their heat goes and how hot they are
        lines.extend(self.cht.iter().flat_map(|c| c.report_lines()));
        lines
    }
    fn body_loads(&self) -> Vec<BodyLoads> {
        (0..self.body_patches.len())
            .map(|k| {
                let (force, moment) = self.loads(&self.patches_of(&None, Some(k)), self.body_cg[k]);
                BodyLoads { force, moment }
            })
            .collect()
    }
    fn surface_loads(&self) -> Vec<SurfaceLoad> {
        let walls: Vec<&str> = self.wall_patches.iter().map(String::as_str).collect();
        self.flow
            .patch_face_force_split(&walls)
            .into_iter()
            .map(|(surface, faces)| {
                let (mut force, mut moment, mut pf, mut pm) = ([0.0; 3], [0.0; 3], [0.0; 3], [0.0; 3]);
                for (x, df, dp) in faces {
                    let (df, dp) = (df.map(|v| v * self.rho), dp.map(|v| v * self.rho));
                    for i in 0..3 {
                        force[i] += df[i];
                        pf[i] += dp[i];
                    }
                    moment[0] += x[1] * df[2] - x[2] * df[1];
                    moment[1] += x[2] * df[0] - x[0] * df[2];
                    moment[2] += x[0] * df[1] - x[1] * df[0];
                    pm[0] += x[1] * dp[2] - x[2] * dp[1];
                    pm[1] += x[2] * dp[0] - x[0] * dp[2];
                    pm[2] += x[0] * dp[1] - x[1] * dp[0];
                }
                SurfaceLoad { surface, force, moment, pressure_force: pf, pressure_moment: pm, split: true }
            })
            .collect()
    }
}
