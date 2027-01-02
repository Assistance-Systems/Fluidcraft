// SPDX-License-Identifier: AGPL-3.0-or-later
//! What the advisor knows about a case: a solver-neutral summary the command layer fills in
//! from the case, the part and the latest run. Everything is optional, so a rule only speaks
//! when it has what it needs.

use fluidcraft_case::setup::{BoundaryKind, Material, SeaMesh, Time, Turbulence, WallTreatment};
use serde::{Deserialize, Serialize};

/// The solver family the case runs on.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum SolverKind {
    /// Lattice Boltzmann on a uniform (or locally refined) lattice: transient, no turbulence
    /// model to pick, resolution set in cells across the part.
    #[default]
    Lbm,
    /// Finite-volume RANS (steady or transient).
    Fv,
}

/// The case and its latest run, as the advisor sees them.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Facts {
    pub solver: SolverKind,
    /// The free stream and the body (None until a part is loaded).
    pub flow: Option<Flow>,
    /// The passages, when the fluid is inside the parts (`flow` and `domain` are then None).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub passage: Option<fluidcraft_case::regime::Passage>,
    pub physics: Option<Physics>,
    /// The lattice Boltzmann grid, when that is the solver.
    pub lattice: Option<Lattice>,
    /// The finite-volume mesh, when that is the solver.
    pub fv_mesh: Option<FvMesh>,
    /// Measurements from the current generated mesh, when a check needs attention.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub mesh_quality: Option<crate::MeshQualityFacts>,
    /// The fluid domain around the body.
    pub domain: Option<DomainFacts>,
    /// Nothing blows in through the sides of the domain, and no body moves in it: what flows there is made by what is warm, light or
    /// heavy, or by a fan. There is no wake then that needs room, and no wind that a body could block.
    #[serde(default)]
    pub still_air: bool,
    /// The sea of a lifeboat drop or ship case, with its mesh plan.
    pub sea: Option<SeaFacts>,
    /// The first inlet's turbulence.
    pub inlet: Option<InletFacts>,
    pub time: TimeFacts,
    pub stopping: StoppingFacts,
    pub study: StudyFacts,
    /// The latest run, when it belongs to the setup as it is now.
    pub run: Option<RunFacts>,
    /// Waves on the free surface.
    #[serde(default)]
    pub waves: Option<WaveFacts>,
    /// Heat and passive scalars.
    #[serde(default)]
    pub heat: Option<HeatFacts>,
    /// The fastest flow the setup gives and the fluid it is in, for the Mach number.
    #[serde(default)]
    pub stream: Option<StreamFacts>,
    /// A non-Newtonian fluid in the physics the body is in.
    #[serde(default)]
    pub rheology: Option<RheologyFacts>,
    /// A large-eddy or detached-eddy simulation (or a transient run with time statistics) on
    /// the finite-volume solver.
    #[serde(default)]
    pub scale_resolving: Option<ScaleResolvingFacts>,
    /// Thermal radiation of the physics' heat, when heat is on.
    #[serde(default)]
    pub radiation: Option<RadiationFacts>,
    /// Periodic pairs and mesh interfaces of the region, when it has any.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub joins: Option<JoinFacts>,
    /// The porous zones and nets of the region.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub porous: Vec<crate::PorousFacts>,
    /// Trees and other vegetation of the region.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub vegetation: Vec<crate::VegetationFacts>,
    /// The wind over land or sea that comes into the region, and the case's study of the wind comfort in it.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub wind: Option<crate::WindFacts>,
    /// Rotating zones (frozen rotor) and the walls that turn.
    #[serde(default)]
    pub rotation: Option<crate::RotationFacts>,
    /// Solids that conduct heat with the fluid (conjugate heat transfer).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub solids: Vec<SolidFacts>,
    /// Pairs of solid parts that lie against each other and have no contact of their own, by name.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub touching: Vec<[String; 2]>,
    /// A structure coupled to the flow (FSI).
    #[serde(default)]
    pub fsi: Option<FsiFacts>,
    /// Lagrangian particles, when the physics has the particle model on.
    #[serde(default)]
    pub particles: Option<ParticleFacts>,
    /// Wall erosion and droplets of the particle model, when it has either.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub spray: Option<crate::SprayFacts>,
    /// The discrete element method of the particle model, when it is on.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub dem: Option<crate::DemFacts>,
    /// Far-field noise, when the case has it.
    #[serde(default)]
    pub acoustics: Option<AcousticFacts>,
    /// The propeller disks and fans of the first region.
    #[serde(default)]
    pub disks: Vec<DiskFacts>,
    /// Cavitation in the physics the body is in.
    #[serde(default)]
    pub cavitation: Option<CavitationFacts>,
    /// More fluids on the free surface of the physics the body is in.
    #[serde(default)]
    pub multiphase: Option<MultiphaseFacts>,
    /// Gas mixture and density model.
    #[serde(default)]
    pub species: Option<SpeciesFacts>,
    /// The rotors on their blade elements (blade-element disks, actuator lines) of the first
    /// region.
    #[serde(default)]
    pub blades: Vec<crate::BladeFacts>,
    /// A fluid that melts and solidifies, in the physics the body is in.
    #[serde(default)]
    pub phase_change: Option<crate::PhaseChangeFacts>,
    /// The parts' surfaces and the load reports on them.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub load_parts: Option<crate::LoadPartFacts>,
    /// Rough walls, the ground under a wind, and ship hulls.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub roughness: Option<crate::RoughnessFacts>,
    /// The curvature correction of the first region's physics, and what turns its flow.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub curvature: Option<crate::CurvatureFacts>,
    /// The Kato–Launder production and the quadratic constitutive relation of the first
    /// region's physics, and the corners its walls make along the flow.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub turbulence_options: Option<crate::TurbulenceOptionFacts>,
    /// The turbulence model that runs under the free surface of the first region's physics.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub free_surface_scale: Option<crate::FreeSurfaceScaleFacts>,
    /// The waves of the free-surface physics of the first region, and the liquid they run on.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub viscous_stress: Option<crate::ViscousStressFacts>,
    /// The ideal gas of the first region's physics on the pressure-based solver: its Mach number
    /// and temperature (None with a constant density, or on another solver).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub gas: Option<crate::GasFacts>,
    /// The fires of the physics the flow is in.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub fire: Option<crate::FireFacts>,
    /// The reactions of the gas mixture of the physics the flow is in.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub reactions: Option<crate::ReactionFacts>,
    /// Ventilation and comfort results of the physics the flow is in.
    #[serde(default)]
    pub ventilation: Option<crate::VentilationFacts>,
    /// The broadband noise sources of the physics the flow is in.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub broadband: Option<crate::BroadbandFacts>,
    /// The pressure solver, when the user picked DIC or AMG, and the cells of the mesh.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub pressure_solver: Option<crate::PressureSolverFacts>,
    /// The case is 2D: a mesh one cell thick with empty front and back.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub two_d: Option<crate::TwoDFacts>,
    /// The solar load of the physics the flow is in.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub solar: Option<crate::SolarFacts>,
    /// Mixing planes between blade rows, and what the latest run found at them.
    #[serde(default)]
    pub mixing: Option<crate::MixingFacts>,
    /// The mixture (drift-flux) model of the physics the body is in.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub mixture: Option<crate::MixtureFacts>,
    /// The material properties and the gases' transport of the physics the flow is in.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub properties: Option<crate::PropertyFacts>,
    /// The Eulerian multiphase (two-fluid) model of the physics the body is in.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub eulerian: Option<crate::EulerianFacts>,
    /// The physics zones of a free-surface region against the still water level.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub surface_zones: Vec<crate::SurfaceZoneFacts>,
    /// Surface tension of the free surface of the physics the body is in, on or off.
    #[serde(default)]
    pub surface_tension: Option<crate::SurfaceTensionFacts>,
    /// The mooring lines of each body that has some.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub mooring: Vec<crate::MooringFacts>,
    /// Evaporation and condensation at the free surface of the physics the body is in.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub evaporation: Option<crate::EvaporationFacts>,
    /// The liquid film on the walls of the physics the flow is in, and what its latest run gave.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub film: Option<crate::FilmFacts>,
    /// The Courant number of a transient finite-volume run before it runs: the speed, the
    /// smallest cells and the limits.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub courant: Option<crate::CourantPlanFacts>,
    /// A finished run whose setup is not the case's any more, so its checks are not made.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub stale_run: Option<StaleRun>,
}

/// A finished run that the case has moved on from: the checks of a run (residuals, settled
/// forces, wall y+) are of the setup it was made from.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct StaleRun {
    /// The run's number, as its folder and the list of saved runs have it.
    pub run: u64,
    /// What changed since it started, in words ("the mesh", "the setup").
    pub changed: Vec<String>,
}

/// An LES or DES, or a transient run that gathers time statistics, and what its latest run
/// shows.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct ScaleResolvingFacts {
    /// Physics name (tree node `physics/<name>`).
    pub physics: String,
    pub turbulence: Turbulence,
    /// The physics' LES and DES settings and time statistics.
    pub settings: fluidcraft_case::setup::ScaleResolving,
    /// One flow-through time of the domain (its length along the flow over the inflow speed),
    /// s, when the domain is known before the run.
    pub flow_through: Option<f64>,
    /// The simulated time the stopping criteria end the run at, s (None: not set by time).
    pub end_time: Option<f64>,
    /// Cell Courant numbers at the end of the latest run where the eddies are resolved (every
    /// cell of an LES, the LES region of a DES).
    pub courant: Option<CourantFacts>,
}

/// Cell Courant numbers (Δt times the flow through a cell's faces over twice its volume).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct CourantFacts {
    pub max: f64,
    /// Share of the cells above 1 (0–1).
    pub above_one: f64,
}

impl CourantFacts {
    /// Statistics of `values` (the cells where `keep` is true); None without finite values.
    pub fn of(values: &[f64], keep: impl Fn(usize) -> bool) -> Option<CourantFacts> {
        let (mut n, mut above, mut max) = (0usize, 0usize, 0.0f64);
        for (_, v) in values.iter().enumerate().filter(|(c, v)| v.is_finite() && keep(*c)) {
            n += 1;
            above += usize::from(*v > 1.0);
            max = max.max(*v);
        }
        (n > 0).then(|| CourantFacts { max, above_one: above as f64 / n as f64 })
    }
}

/// A non-Newtonian fluid: its viscosity law and the flow it is in.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct RheologyFacts {
    /// The material with its viscosity law (tree node `materials/<name>`).
    pub material: Material,
    /// The flow's speed, m/s, and its length, m (the body's length along the flow), when
    /// known.
    pub speed: f64,
    pub length: Option<f64>,
}

impl RheologyFacts {
    /// The viscosity (Pa·s) that Metzner & Reed (1955) put in the Reynolds number, at the
    /// nominal shear rate 8V/D with the length as D, and that Reynolds number; None without a
    /// speed and a length.
    pub fn metzner_reed(&self) -> Option<(f64, f64)> {
        let d = self.length?;
        let mu = self.material.non_newtonian?.metzner_reed_viscosity(self.speed, d)?;
        Some((mu, self.material.density * self.speed * d / mu))
    }
}

/// Periodic pairs and mesh interfaces of the region the flow is in.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct JoinFacts {
    /// Region name (tree node `regions/<name>`).
    pub region: String,
    /// Its periodic pairs, as set.
    pub pairs: Vec<fluidcraft_case::periodic::PeriodicPair>,
    /// Its mesh interfaces, by name.
    pub interfaces: Vec<String>,
    /// Something besides a pair's drive moves the fluid: a boundary it comes in or goes out
    /// through (inlet, outlet, free stream, open sea), a physics zone, buoyancy, a moving body.
    pub driven_otherwise: bool,
    /// The solver the case runs on, when it does not join pairs and interfaces (only the
    /// pressure-based finite-volume solver does, for single-phase flow).
    pub unjoined_by: Option<String>,
    /// A bulk velocity to hold when nothing drives the flow, m/s: the speed the physics starts
    /// from, else 1 m/s.
    pub speed: f64,
}

/// A structure coupled to the flow, and how its coupling went in the latest run.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct FsiFacts {
    /// The coupling as set (tree node `fsi/<name>`).
    pub coupling: fluidcraft_case::fsi::FsiCoupling,
    /// The physics it runs in (tree node `physics/<name>`) and whether that is transient.
    pub physics: String,
    pub transient: bool,
    /// The time step a transient run takes, s.
    pub dt: Option<f64>,
    /// The structure's lowest natural frequency, Hz, when the case gives it.
    pub frequency: Option<f64>,
    /// Mass of fluid the structure moves along over its own mass (estimate), when the model
    /// gives it.
    pub added_mass_ratio: Option<f64>,
    /// The latest run's coupling record.
    pub record: Option<FsiRecord>,
    /// The latest run stopped because morphing folded a cell.
    #[serde(default)]
    pub folded: bool,
}

/// A run's coupling record summed up.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct FsiRecord {
    /// Time steps (steady: exchanges) and those that stopped before the coupling converged.
    pub steps: usize,
    pub unconverged: usize,
    /// Smallest cell volume over its volume as built.
    pub min_volume_ratio: f64,
    /// Largest displacement of the monitor point, m.
    pub max_displacement: f64,
}

/// Lagrangian particles of the physics the body is in.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct ParticleFacts {
    /// Physics name (tree node `physics/<name>/particles`).
    pub physics: String,
    /// The particle model as set (for fixes that change one of its settings).
    pub model: fluidcraft_case::particles::ParticleModel,
    /// The flow is turbulent (a RANS model), so the random walk scatters the particles when it
    /// is on.
    pub turbulent: bool,
    pub injectors: Vec<InjectorFacts>,
    /// Mean volume fraction of the particles: the injectors' volume flow over the carrier's
    /// (inlet speed times the domain's cross-section). None when that is not known.
    pub volume_fraction: Option<f64>,
    /// The time step of a transient flow, s (None: steady, or not set).
    pub time_step: Option<f64>,
}

/// One particle injector.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct InjectorFacts {
    pub name: String,
    pub parcels: u32,
    /// Stokes relaxation time ρ_p d² / (18 μ) of its mean diameter, s.
    pub relaxation_time: f64,
    /// The largest particle Reynolds number to expect: at the settling speed, or at the slip
    /// between the injection speed and the flow.
    pub reynolds: f64,
}

/// Far-field noise of the case: what its time step, recording, cells and run length must
/// resolve.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct AcousticFacts {
    /// The physics the run uses (tree node `physics/<name>`), whether it runs through time and
    /// its time step, s.
    pub physics: String,
    pub transient: bool,
    pub dt: Option<f64>,
    /// Time steps between the record's samples.
    pub sample_every: u32,
    /// Highest frequency of interest, Hz.
    pub max_frequency: Option<f64>,
    /// Speed of sound of the far field, m/s.
    pub c0: f64,
    /// Curle's compact dipole rather than FW-H.
    pub curle: bool,
    /// The largest size of the body whose walls make the sound, m (for Curle's compactness).
    pub body: Option<f64>,
    /// How long the run goes on, s of simulated time (None: no limit in time), when the
    /// recording starts and how much of the receivers' record the spectra leave out, s.
    pub run_time: Option<f64>,
    pub start: f64,
    pub skip: f64,
    /// Blocks the spectra average over (Welch).
    pub blocks: u32,
    /// From the latest run's record: each source's name, whether it is permeable, and the
    /// largest and mean cell size at its panels, m.
    #[serde(default)]
    pub cells: Vec<(String, bool, f64, f64)>,
}

/// Cavitation: where the liquid boils because its pressure falls below its vapour pressure.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct CavitationFacts {
    /// Physics name (tree node `physics/<name>/cavitation`).
    pub physics: String,
    /// The settings as resolved: model, vapour pressure, reference pressure, speed and length.
    pub settings: fluidcraft_case::setup::Cavitation,
    /// The liquid's density, kg/m³.
    pub density: f64,
    /// Gravity's magnitude, m/s² (None: gravity off).
    pub g: Option<f64>,
    /// The part's height along gravity (along z with gravity off), m (None: no part loaded).
    pub height: Option<f64>,
    /// Refinement zones of the automated mesh (None: another kind of mesh).
    pub mesh_zones: Option<usize>,
}

impl CavitationFacts {
    /// The cavitation number σ = (p_ref − p_v) / (½ ρ_l U²); None while the speed or the
    /// vapour pressure is not known.
    pub fn sigma(&self) -> Option<f64> {
        self.settings.cavitation_number(self.density)
    }
}

/// More fluids on a free surface: the fluids and their densities, how thick each starts and the
/// cells across it.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct MultiphaseFacts {
    /// Physics name (tree node `physics/<name>/multiphase`).
    pub physics: String,
    /// Every fluid whose material is known, with its density in kg/m³: the liquid, the fluids
    /// in between, the gas.
    pub fluids: Vec<(String, f64)>,
    /// How thick each start region is along gravity (along z without it), m: (fluid, thickness).
    pub starts: Vec<(String, f64)>,
    /// The size of the cells along gravity, m (None: not known before meshing).
    pub cell: Option<f64>,
    /// Gravity's magnitude, m/s² (None: gravity off).
    pub g: Option<f64>,
}

/// The gas mixture and density model of the physics the flow is in.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct SpeciesFacts {
    /// Physics name (tree node `physics/<name>/species`).
    pub physics: String,
    /// The density model as set.
    pub density: fluidcraft_case::species::DensityModel,
    /// Gravity's magnitude, m/s² (None: gravity off).
    pub g: Option<f64>,
    /// The gas mixture as set (None: one fluid).
    pub mixture: Option<fluidcraft_case::species::Species>,
    /// The density of each gas that a boundary or release zone brings in, over the
    /// surroundings' (at the same temperature and pressure): above 1 a heavy gas, below 1 a
    /// light one.
    pub source_densities: Vec<(String, f64)>,
    /// A turbulence model runs, so the turbulent Schmidt number matters.
    pub turbulent: bool,
    pub transient: bool,
    pub releases: Vec<ReleaseFacts>,
}

/// One release zone.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct ReleaseFacts {
    pub name: String,
    /// The zone's smallest extent, m.
    pub size: f64,
    /// How long it releases, s (None: for good).
    pub duration: Option<f64>,
    /// The mesh's cell size there, m, when the mesh plan says (an automated mesh with a given
    /// base size).
    pub cell: Option<f64>,
}

/// Heat and passive scalars of the physics the body is in.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct HeatFacts {
    /// Physics name (tree node `physics/<name>/energy`).
    pub physics: String,
    /// The energy equation as set (None: no heat).
    pub energy: Option<fluidcraft_case::setup::Energy>,
    /// Gravity's magnitude, m/s² (None: gravity off).
    pub g: Option<f64>,
    /// The fluid's thermal expansion coefficient (1/K), kinematic viscosity and thermal
    /// diffusivity (m²/s), when known.
    pub beta: Option<f64>,
    pub nu: f64,
    pub alpha: Option<f64>,
    /// Lowest and highest temperature the boundaries and the start give, K.
    pub t_range: Option<(f64, f64)>,
    /// How much warmer than the fluid the solids that make heat get, K, estimated before a run. None without one, and where
    /// temperatures are given.
    #[serde(default)]
    pub made_warmer: Option<f64>,
    /// Where nothing blows around the parts and outlets let fluid back in: the region, and those outlets. What comes back in
    /// through one gets its speed for nothing, so that a stream of its own grows.
    #[serde(default)]
    pub let_in_for_nothing: Option<(String, Vec<String>)>,
    /// Walls with a temperature or heat flux of their own.
    pub heated_walls: Vec<(String, String)>,
    /// A length for the Rayleigh and Richardson numbers: the body's length, or the domain's
    /// height without a body, m.
    pub length: f64,
    /// Speed of the forced flow, m/s (0: none, buoyancy alone drives the flow).
    pub speed: f64,
    /// Passive scalars that no boundary or start value brings into the domain.
    pub scalars_without_source: Vec<String>,
    /// Every passive scalar of the physics, by name.
    #[serde(default)]
    pub scalars: Vec<String>,
    /// Nothing is warmer or colder than the rest, and nothing brings heat in or takes it out: the
    /// temperature stays as it starts.
    #[serde(default)]
    pub even: bool,
}

/// Thermal radiation of a physics with heat, and what it takes to judge whether it is needed
/// and set up well. The temperatures, the fluid's properties and the flow's speed are in
/// [`HeatFacts`].
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct RadiationFacts {
    /// Physics name (tree node `physics/<name>/energy`).
    pub physics: String,
    /// The radiation as set (None: off).
    pub radiation: Option<fluidcraft_case::radiation::Radiation>,
    /// The solver couples radiation to the temperature (the pressure-based finite-volume
    /// solver; not the density-based one or the lattice Boltzmann method).
    pub available: bool,
    /// The fluid is a gas (a liquid takes up thermal radiation within millimetres, so walls
    /// do not exchange it through the liquid).
    pub gas: bool,
    /// The fluid's heat conductivity, W/(m·K), when known.
    pub conductivity: Option<f64>,
    /// The fluid domain's mean beam length 3.6 V/A, m, when the case knows the domain's size
    /// (a mesh built around a part).
    pub beam_length: Option<f64>,
    /// Cells across the domain along its shortest side, when the case knows them.
    pub cells_across: Option<f64>,
    /// Walls held at a temperature or heated by a heat flux.
    pub walls: Vec<RadiatingWall>,
}

/// A wall that brings heat in or takes it out.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct RadiatingWall {
    /// Region and boundary (tree node `regions/<region>/<boundary>`).
    pub region: String,
    pub boundary: String,
    /// The temperature it is held at, K (None: a heat flux).
    pub temperature: Option<f64>,
    /// Its emissivity as set (None: not given, black).
    pub emissivity: Option<f64>,
}

/// A solid that conducts heat with the fluid (conjugate heat transfer).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct SolidFacts {
    /// Its name (tree node `solids/<name>`).
    pub name: String,
    /// A thin wall on fluid walls rather than the inside of a part.
    pub thin_wall: bool,
    /// Its material's density (kg/m³), specific heat (J/(kg·K)) and largest conductivity
    /// (W/(m·K)).
    pub density: f64,
    pub specific_heat: f64,
    pub conductivity: f64,
    /// Its conduction length, m: a part's volume over its surface area, a thin wall's thickness;
    /// None when not known.
    pub length: Option<f64>,
    /// The heat transfer coefficient the flow gives its surface, W/(m²·K), estimated from the
    /// forced flow over the body (None without one).
    pub h: Option<f64>,
    /// It exchanges heat with the fluid through at least one surface.
    pub coupled: bool,
    /// It has a mesh of its own and makes heat, and no report of the case is a temperature.
    #[serde(default)]
    pub unwatched: bool,
    /// Set where its fins stand across the stream and a quarter turn would let the stream in between them.
    #[serde(default)]
    pub across: Option<AcrossStream>,
    /// Set for a part that makes heat in a gas: it radiates some of it, and a run does not take that from a solid yet.
    #[serde(default)]
    pub radiating: Option<RadiatingSolid>,
}

/// What it takes to tell how much cooler a part would be if its run took away the heat it radiates.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct RadiatingSolid {
    /// The temperature of the gas it stands in, K.
    pub gas: f64,
    /// The heat that all solid parts make over the surface they have together, W/m².
    pub flux: f64,
    /// The share of that surface that sees past the parts, 0 to 1: fins mostly see each other.
    pub open: f64,
    /// It is the only solid part.
    pub alone: bool,
    /// The report that says how hot it gets.
    pub report: Option<String>,
}

/// A part whose fins stand across the stream, one behind another.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct AcrossStream {
    /// The part's name (tree node `parts/<name>`).
    pub part: String,
    /// How many fins the stream meets one behind another, on average over what it sees of the part.
    pub in_a_row: f64,
    /// The axis a quarter turn about which lets the stream in between them: 0 X, 1 Y, 2 Z.
    pub axis: usize,
    /// The part's placement after that turn, as the command `part.set` takes it. None for a part placed in a frame of
    /// its own.
    pub turned: Option<serde_json::Value>,
}

impl SolidFacts {
    /// Thermal diffusivity k / (ρ c_p), m²/s.
    pub fn diffusivity(&self) -> f64 {
        self.conductivity / (self.density * self.specific_heat).max(1e-300)
    }
}

/// The fastest flow the setup gives, and its fluid.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct StreamFacts {
    /// Physics name (tree node `physics/<name>`).
    pub physics: String,
    /// The fluid's name as the case shows it (the gas of a free surface).
    pub fluid: String,
    /// Fastest speed the setup gives the flow, m/s: the lattice Boltzmann tunnel's speed, or
    /// the fastest inlet of a finite-volume case, and inside the parts what goes through their
    /// narrowest opening (0: no inlet).
    pub speed: f64,
    /// The fluid's density, kg/m³.
    pub density: f64,
    /// The free stream's own Mach number, from its temperature, when the solver lets the gas
    /// compress (the density-based solver with an ideal gas); None when the density is constant.
    #[serde(default)]
    pub mach: Option<f64>,
    /// On the density-based solver: the boundaries on the domain's far sides (±y, ±z, apart
    /// from a floor the body stands on) that reflect waves, walls and symmetry planes, as
    /// (region, boundary).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub reflecting_sides: Vec<(String, String)>,
    /// The region's free stream as a boundary, to put on those sides.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub free_stream: Option<BoundaryKind>,
    /// On the density-based solver with laminar flow, when the gas's material has the same
    /// viscosity at every temperature: that material with Sutherland's law for air, for the
    /// fix to set.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub constant_viscosity: Option<Material>,
    /// On the density-based solver with laminar flow, a flux that smears the thermal boundary
    /// layer (HLLE or Rusanov), by its name.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub laminar_flux: Option<String>,
}

/// Waves on a free surface and what makes and absorbs them.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct WaveFacts {
    /// Physics name (tree node `physics/<name>/waves`).
    pub physics: String,
    /// The waves as set (regular or a spectrum).
    pub wave: fluidcraft_waves::WaveSpec,
    /// Water depth, m (None: not known yet, taken as deep).
    pub depth: Option<f64>,
    /// Gravity, m/s².
    pub g: f64,
    /// Cell size along the waves and up through the surface where they run, m.
    pub cell: Option<(f64, f64)>,
    /// The open boundaries of the region and their zones.
    pub zones: Vec<ZoneFacts>,
}

/// An open boundary next to waves.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct ZoneFacts {
    pub region: String,
    pub boundary: String,
    /// A wave inlet (the zone makes the waves) rather than an outflow end (it absorbs them).
    pub inlet: bool,
    /// Zone length, m (None: no zone).
    pub length: Option<f64>,
}

/// The free stream and the body in it.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Flow {
    /// Free-stream speed, m/s.
    pub speed: f64,
    /// Kinematic viscosity, m²/s.
    pub nu: f64,
    /// The body's length along the flow, m (sets the boundary layer's Reynolds number).
    pub length: f64,
    /// The body's largest size across the flow, m.
    pub frontal: f64,
    /// Frontal area the body blocks, m²: its projected area along the flow, the reference area of
    /// its coefficients (the bounding box seen from upstream, an upper bound, when the part
    /// cannot be read).
    pub frontal_area: f64,
}

impl Flow {
    /// Reynolds number on the body's length along the flow.
    pub fn re(&self) -> f64 {
        if self.nu > 0.0 {
            self.speed * self.length / self.nu
        } else {
            0.0
        }
    }

    /// A length scale for "body lengths": the larger of the length and the frontal size.
    pub fn body(&self) -> f64 {
        self.length.max(self.frontal)
    }
}

/// The physics of the region the body is in.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Physics {
    /// Its name (the tree node is `physics/<name>`).
    pub name: String,
    pub time: Time,
    pub turbulence: Turbulence,
    pub wall_treatment: WallTreatment,
    pub free_surface: bool,
    /// A body in it is free to move.
    pub moving_body: bool,
}

/// A lattice Boltzmann grid.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Lattice {
    /// Mesh name (tree node `meshes/<name>`).
    pub mesh: String,
    /// Cells across the part's largest frontal size on the finest level.
    pub cells_across: usize,
    /// Free length of the lattice's own tunnel towards −X, +X and the other sides, in frontal
    /// sizes; a domain you set is in [`Facts::domain`] instead.
    pub upstream: f64,
    pub downstream: f64,
    pub sides: f64,
    /// That tunnel's cross-section across the flow, m² (0 when it is not known).
    #[serde(default)]
    pub cross_section: f64,
    /// The body stands on its floor.
    #[serde(default)]
    pub on_ground: bool,
    /// The Reynolds number, when the grid cannot resolve it: the lattice then switches
    /// Smagorinsky LES on to stay stable and the forces are indicative only (the condition that
    /// `case.get` shows as `derived.les`, from `fluidcraft::preflight::Estimate`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub les_at_reynolds: Option<f64>,
    /// Its walls take the friction of the law of the wall then (`derived.wall_law` of `case.get`).
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub wall_law: bool,
}

/// Where a finite-volume mesh comes from.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum FvSource {
    /// A structured block of hexahedra: the box round the body, without the body.
    Block,
    /// A mesh file made elsewhere.
    File,
    /// FluidCraft's automated mesh: refined at the body, with prism layers.
    Automated,
}

/// A finite-volume mesh.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct FvMesh {
    /// Mesh name (tree node `meshes/<name>`).
    pub mesh: String,
    pub source: FvSource,
    /// A mesh that suits the finite-volume solver, to suggest instead (an automated one when
    /// the case has it).
    pub automated_alternative: Option<String>,
    /// The prism layers an automated mesh will put on the walls (None for other meshes).
    #[serde(default)]
    pub layers: Option<PlannedLayers>,
    /// Set where the cells of an automated mesh are too large for parts that are thin for their length.
    #[serde(default)]
    pub thin: Option<ThinParts>,
}

/// Parts that are thin for their length, with too few surface cells across.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct ThinParts {
    /// Their mean thickness, m: twice their volume over their surface.
    pub thickness: f64,
    /// How many surface cells lie across it.
    pub across: f64,
    /// The surface cell size that gives two or three, m.
    pub needs: f64,
    /// The mesh is a Draft's, whose next step has cells half as large.
    pub draft: bool,
    /// How far their surfaces face the flow, on average: 1 for a plate across it, 0.64 for a tube across it, next to
    /// nothing for a plate or a wing along it. None where that is not known, or where the parts turn or move in it.
    #[serde(default)]
    pub facing: Option<f64>,
}

impl ThinParts {
    /// The flow goes along them, as along a wing: it turns round their thin edges and then follows their sides. What faces
    /// it, as a sign or a tube across the wind, has its drag from the pressure on that side and the wake behind it.
    pub fn along_the_flow(&self) -> bool {
        self.facing.is_none_or(|f| f < 1.0 / 3.0)
    }
}

/// The prism layers an automated mesh plans at the walls, as its controls ask.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct PlannedLayers {
    /// No prism layers: the first cells at the walls are the surface cells.
    pub none: bool,
    /// The y+ the first layer is sized for, when you set it (None: FluidCraft sizes it for the
    /// wall treatment).
    pub y_plus: Option<f64>,
    /// The mesh control that sets it: `y_plus` or `first_layer` (a first layer thickness is
    /// turned into y+ with a flat plate's skin friction at the body length).
    pub set_by: Option<String>,
}

/// The fluid domain of a region: its free length towards each side of the parts, in body
/// lengths (the largest size of the parts' box), flow along +X.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct DomainFacts {
    /// Region name (tree node `regions/<name>`).
    pub region: String,
    pub x_min: f64,
    pub x_max: f64,
    pub y_min: f64,
    pub y_max: f64,
    /// 0: the body stands on the floor.
    pub z_min: f64,
    pub z_max: f64,
    /// The body length these are in, m.
    pub body: f64,
    /// Domain cross-section across the flow, m² (for how much of the flow's way the body fills).
    pub cross_section: f64,
    /// The body's box along X, the flow's way, Y and Z, m.
    #[serde(default)]
    pub size: [f64; 3],
}

/// A sea region's mesh plan.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct SeaFacts {
    /// Region name (tree node `regions/<name>/sea_mesh`).
    pub region: String,
    pub mesh: SeaMesh,
}

/// Turbulence of the incoming flow.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct InletFacts {
    pub region: String,
    pub boundary: String,
    /// u′/U (0.01 = 1 %); in a wind profile, at its reference height.
    pub intensity: f64,
    /// ν_t/ν.
    pub viscosity_ratio: f64,
    /// The inlet carries an atmospheric boundary layer (its turbulence follows the profile).
    #[serde(default)]
    pub wind: bool,
}

/// Time step and run length.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct TimeFacts {
    /// A transient time step set by the user, s (None: the solver chooses from the Courant
    /// limits).
    pub user_dt: Option<f64>,
    /// Run length of a transient run in flow-throughs (body or tunnel passes), when the
    /// stopping criteria set it.
    pub flow_throughs: Option<f64>,
    /// Restart files: every so many minutes of wall-clock time (0: not by time) and steps (0:
    /// not by steps); both 0 is off.
    #[serde(default)]
    pub autosave_minutes: f64,
    #[serde(default)]
    pub autosave_steps: u64,
    /// How long the run is expected to take, hours, when that can be estimated.
    #[serde(default)]
    pub expected_hours: Option<f64>,
}

/// The stopping criteria.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct StoppingFacts {
    /// Reports a convergence (asymptotic) criterion watches.
    pub watched: Vec<String>,
    /// A force or coefficient report to watch, with the `stopping.add` parameters that add a
    /// convergence criterion on it (built by the command layer, which knows the case types).
    pub suggest: Option<(String, serde_json::Value)>,
}

/// What is known of how far the result hangs on the mesh: from a study that varies the grid, or
/// from runs of the case that differ only in how fine their cells are.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct StudyFacts {
    /// The meshes of the study (0: none; 1: only that of the result).
    pub grids: usize,
    /// Three meshes gave the numerical uncertainty of the result, and it is small enough for a number
    /// to hand over.
    pub uncertainty: bool,
    /// How far a finer mesh may still move the main number ("12 %"), where the meshes tell.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub moves: Option<String>,
    /// The fidelities the case has not run at yet with this set-up, where it has a fidelity to pick.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub left: Vec<String>,
}

impl StudyFacts {
    /// What to do to learn the numerical uncertainty of a result that has none.
    pub fn next(&self) -> String {
        const WHY: &str = "three meshes tell how far the result hangs on the mesh";
        match (&self.left[..], self.grids) {
            ([one], _) => format!("run it at {one} too, with nothing else changed: {WHY}"),
            ([a, b], _) => format!("run it at {a} and at {b} too, with nothing else changed: {WHY}"),
            (_, 3..) => {
                let open = self
                    .moves
                    .as_ref()
                    .map_or_else(|| "the three meshes do not come closer to each other yet".to_string(), |by| format!("a finer mesh may still move the result by {by}"));
                format!("{open}: give the mesh a smaller base size and run it again")
            }
            (_, 2) => format!("run it on a third mesh, with cells about 1.4 times smaller or larger: {WHY}"),
            _ => format!("run it on two more meshes, each with cells about 1.4 times smaller, with nothing else changed: {WHY}"),
        }
    }
}

/// The latest run of the setup as it is now.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct RunFacts {
    /// It ended, by its criteria or stopped by the user, with a result to judge: the checks of a
    /// run (residuals, settled forces, a flow that never settles) read this.
    pub finished: bool,
    /// It was stopped too soon to judge its result (`finished` is false then): a flow that has
    /// only started swings and drifts whatever it settles to.
    #[serde(default)]
    pub stopped_early: bool,
    /// Why it failed, if it did.
    pub failed: Option<String>,
    /// A steady (iterative) run, not one through time.
    pub steady: bool,
    /// It ran at the Draft fidelity: a rough answer on a coarse mesh, whatever its checks say.
    #[serde(default)]
    pub draft: bool,
    /// Iterations or time steps done.
    pub steps: usize,
    /// The equation whose residual fell least, and by how many orders of magnitude from its
    /// largest value (steady runs).
    pub residual_drop: Option<(String, f64)>,
    /// How much each force or coefficient report still moves at the end.
    pub settled: Vec<Settling>,
    /// The first cells' y+ on the walls, once the flow has started.
    pub wall_y_plus: Option<YPlus>,
    /// Share of the wall the transition model found laminar (intermittency below 0.5), 0–1;
    /// None without the transition model.
    #[serde(default)]
    pub laminar_share: Option<f64>,
    /// A non-Newtonian fluid's viscosity at the end: the share of cells at its lowest and at
    /// its highest bound, 0–1 (None for a Newtonian fluid).
    #[serde(default)]
    pub viscosity_at_bounds: Option<(f64, f64)>,
    /// A yield-stress fluid at the end: the share of cells where the stress stays below the
    /// yield stress (unyielded), 0–1.
    #[serde(default)]
    pub unyielded_share: Option<f64>,
    /// A finite-volume run in time (no free surface) whose time steps end when their residuals
    /// are low enough: how many time steps took the most inner iterations they may, of how
    /// many.
    #[serde(default)]
    pub inner_at_max: Option<(usize, usize)>,
    /// A finite-volume run in time: how its Courant number went.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub courant: Option<crate::CourantRunFacts>,
    /// Where the flow it ended with holds more energy than it can: its answer is wrong.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub energy_spot: Option<fluidcraft_case::solver::EnergySpot>,
}

/// How many iterations the answer of a steady run has to stand still for, as the stopping criterion
/// that FluidCraft puts on it asks.
pub const STANDS_STILL: usize = 100;

/// How a run came to its end, which decides the stretch that says whether its values have settled.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Ended {
    /// A run in time, however it ended: its last fifth.
    InTime,
    /// A steady run that you ended, or its number of iterations, or the clock: its last fifth, but at
    /// least [`STANDS_STILL`] iterations, or the second half of a run of fewer than twice that (how it
    /// starts says nothing about how it ends). In a short run a value can move by under 1 % in the last
    /// fifth and be far from where it ends: the drag of a wing section stopped after 60 iterations is
    /// 28 % off.
    Cut,
    /// A steady run that a criterion on its solution ended: its last [`STANDS_STILL`] iterations, or
    /// its last fifth where that is less. It ended as soon as the answer had stood still for that long,
    /// so the last fifth of a long run has the end of its way there too, and would never let it have
    /// settled. A value that has only slowed down is still judged over the last fifth: one that would
    /// move by more than 1 % through another fifth of the run, at the pace it has.
    AtRest,
}

/// What `n` values of a run that `ended` so say of whether they have settled, `over` being what they
/// do over the last so many of them. None with fewer than 10 of them in the last fifth.
fn judged(n: usize, ended: Ended, over: impl Fn(usize) -> Option<Settling>) -> Option<Settling> {
    let fifth = n / 5;
    if fifth < 10 {
        return None;
    }
    let last = |n: usize| over(n).map(|s| Settling { over: (n != fifth).then_some(n), ..s });
    match ended {
        Ended::Cut => last(fifth.max(STANDS_STILL.min(n / 2))),
        Ended::AtRest if fifth > STANDS_STILL => {
            let rest = last(STANDS_STILL)?;
            let through_a_fifth = rest.drift * fifth as f64 / STANDS_STILL as f64;
            if through_a_fifth <= 0.01 {
                Some(rest)
            } else {
                last(fifth)
            }
        }
        Ended::InTime | Ended::AtRest => last(fifth),
    }
}

/// How much a report still moves at the end of a run.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Settling {
    pub report: String,
    /// Mean over the last window.
    pub mean: f64,
    /// (max − min) / |mean| over the last window (of the `scale`'s |mean| instead, when there is
    /// one).
    pub spread: f64,
    /// The slope over the last window, as the change it makes over the window relative to
    /// |mean| (still drifting when large; of the `scale`'s |mean| instead, when there is one).
    pub drift: f64,
    /// A force or moment whose own mean is about zero (the lift of a symmetric body) has its
    /// spread and drift relative to the case's largest load instead, since a movement of a
    /// thousandth of the drag is a large share of a mean of a millionth of it: the report that
    /// sets the scale and its |mean|. None when the spread and drift are relative to the mean.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub scale: Option<(String, f64)>,
    /// How large the load is beside the case's largest of its kind (0 to 1), when it is neither
    /// that one nor about zero: a side force of a twentieth of the drag that moves by a twentieth
    /// of itself moves the load by a four-hundredth. None for the drag, a result of its own
    /// however small it is beside the lift, and for a report that is no load on the whole part.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub of_largest: Option<f64>,
    /// How far a temperature has gone from the one the flow starts at, K, which its spread and
    /// drift are relative to: its zero is not where nothing happens, so 3 K of 328 K is less than
    /// 1 % although it may be a tenth of what a chip in the wind gets warmer. None for any other
    /// report.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub change: Option<f64>,
    /// How many of the last iterations it is judged over, where that is not the last fifth of the
    /// run ([`Ended`]).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub over: Option<usize>,
    /// For the force on the whole part in a steady run: the axis (0 to 2) along which the rest of that
    /// force is still on its way to another value, and how far it goes there, as a share of the whole
    /// force ([`rest_on_its_way`]). The flow is not at rest then, however still this force stands.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub rest: Option<(usize, f64)>,
}

/// The lift and the side force may move by this share of the whole force while the drag is called
/// settled: 4 times the 1 % that it may move itself, as the stopping criterion of a run has it.
pub const REST_STANDS: f64 = 0.04;

/// The axis (0 to 2) along which the force on the whole part is still on its way to another value at the
/// end of a steady run that `ended` so, by more than [`REST_STANDS`] of the whole force, and how far it
/// goes there. `force` has it at each step. None where it stands still, or swings about one value.
pub fn rest_on_its_way(force: &[(f64, [f64; 3])], ended: Ended) -> Option<(usize, f64)> {
    if ended == Ended::InTime {
        return None;
    }
    let last = &force[force.len() - force.len().min(STANDS_STILL)..];
    let mean = |i: usize| last.iter().map(|f| f.1[i]).sum::<f64>() / last.len() as f64;
    let size = (0..3).map(|i| mean(i).powi(2)).sum::<f64>().sqrt();
    let along = |i: usize| {
        let values: Vec<(f64, f64)> = force.iter().map(|(at, f)| (*at, f[i])).collect();
        let s = judged(values.len(), ended, |last| {
            let s = Settling::over_last(last, "", &values, None)?;
            let by = s.mean.abs() / size;
            Some(Settling { spread: s.spread * by, drift: s.drift * by, ..s })
        })?;
        (s.spread.is_finite() && s.spread > REST_STANDS && !s.swings()).then_some((i, s.spread))
    };
    (0..3).filter_map(along).max_by(|a, b| a.1.total_cmp(&b.1))
}

/// What a report's value does at the end of a run ([`Settling::trend`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "snake_case")]
pub enum Trend {
    /// It stays where it is: within 1 %.
    Settled,
    /// It swings about a mean that stays where it is.
    Swings,
    /// It is still on its way to another value.
    Changing,
}

/// A mean below this share of the case's largest load is about zero beside it: the report is
/// judged against the load (see [`Settling::of_scaled`]).
pub const ABOUT_ZERO_SHARE: f64 = 0.02;

/// The least a temperature's movement is a share of, K ([`temperature_change`]): moving by less than
/// a hundredth of it, 0.02 K, it has settled wherever it is.
pub const LEAST_CHANGE: f64 = 2.0;

/// What the movement of a temperature about `at` is a share of, K, in a flow that starts at `start`:
/// how far it has gone from there (it counts from absolute zero, which says nothing), or
/// [`LEAST_CHANGE`] when that is more, so that one that hardly changes settles too.
pub fn temperature_change(at: f64, start: f64) -> f64 {
    (at - start).abs().max(LEAST_CHANGE)
}

/// Wall y+ of the first cells, by the area of the wall they stand on.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct YPlus {
    /// The lowest and the highest, but for the hundredth of the wall at either end.
    pub min: f64,
    pub median: f64,
    pub max: f64,
    /// Share of the wall above / below the wall treatment's range (0–1).
    pub above: f64,
    pub below: f64,
}

impl YPlus {
    /// Statistics of `values` against the y+ range `(lo, hi)`, on pieces of wall as large as each other; None without finite values.
    pub fn of(values: &[f64], range: (f64, f64)) -> Option<YPlus> {
        YPlus::by_area(values.iter().map(|y| (*y, 1.0)), range)
    }

    /// Statistics of the y+ on pieces of wall, each with its area, against the range `(lo, hi)`. Where the layers of one wall
    /// stop against another that has none, each of them has a strip of that wall, thin and with a y+ of thousands: on a lorry
    /// they were 11 % of the pieces and 0.5 % of the wall.
    pub fn by_area(wall: impl IntoIterator<Item = (f64, f64)>, (lo, hi): (f64, f64)) -> Option<YPlus> {
        let mut wall: Vec<(f64, f64)> = wall.into_iter().filter(|(y, area)| y.is_finite() && *y > 0.0 && *area > 0.0).collect();
        wall.sort_by(|a, b| a.0.total_cmp(&b.0));
        let area: f64 = wall.iter().map(|w| w.1).sum();
        // the y+ where `share` of the wall has less
        let at = |share: f64| {
            let mut sum = 0.0;
            wall.iter().find(|w| {
                sum += w.1;
                sum > share * area
            })
        };
        let share = |of: &dyn Fn(f64) -> bool| wall.iter().filter(|w| of(w.0)).map(|w| w.1).sum::<f64>() / area;
        Some(YPlus { min: at(0.01)?.0, median: at(0.5)?.0, max: at(0.99)?.0, above: share(&|y| y > hi), below: share(&|y| y < lo) })
    }

    /// "0.05–46.71 over 98 % of the wall (median 2.64)".
    pub fn in_words(&self, digits: usize) -> String {
        format!("{:.digits$}–{:.digits$} over 98 % of the wall (median {:.digits$})", self.min, self.max, self.median)
    }
}

impl Settling {
    /// It goes to and fro about a mean that hardly drifts, by however little. A run cut short before it
    /// had [`STANDS_STILL`] iterations to be judged over cannot tell: how it starts looks like that too.
    pub fn sways(&self) -> bool {
        self.over.is_none_or(|n| n >= STANDS_STILL) && self.drift < 0.5 * self.spread
    }

    /// It sways by more than 5 %: in a steady run, the sign of a flow that never settles into one state.
    pub fn swings(&self) -> bool {
        self.spread > 0.05 && self.sways()
    }

    /// Where the value stands: a converged `steady` run ends flat, a run in time may swing as
    /// long as its mean stays. A force has not settled while the rest of it is on its way.
    pub fn trend(&self, steady: bool) -> Trend {
        match self.own_trend(steady) {
            Trend::Settled if self.rest.is_some() => Trend::Changing,
            own => own,
        }
    }

    /// [`Settling::trend`] of the value alone, whatever the rest of the force does.
    pub fn own_trend(&self, steady: bool) -> Trend {
        if self.spread <= 0.01 && self.drift <= 0.01 {
            Trend::Settled
        } else if if steady { self.swings() } else { self.drift <= 0.02 } {
            Trend::Swings
        } else {
            Trend::Changing
        }
    }

    /// How a report's values `(time or step, value)` settle at the end of a run that `ended` so. None
    /// with fewer than 10 values in the last fifth or a zero mean.
    pub fn of(report: &str, values: &[(f64, f64)], ended: Ended) -> Option<Settling> {
        Settling::of_scaled(report, values, ended, None)
    }

    /// [`Settling::of`] for a force or moment, given the case's largest load of its kind (the
    /// report that sets it and its |mean|; `None` for any other report). A mean below
    /// [`ABOUT_ZERO_SHARE`] of that load is about zero (the lift of a symmetric body: noise
    /// around nothing, which never settles against its own mean), so its spread and drift are
    /// taken against the load.
    pub fn of_scaled(report: &str, values: &[(f64, f64)], ended: Ended, load: Option<(&str, f64)>) -> Option<Settling> {
        judged(values.len(), ended, |last| Settling::over_last(last, report, values, load))
    }

    /// What `values` do over the `last` of them.
    fn over_last(last: usize, report: &str, values: &[(f64, f64)], load: Option<(&str, f64)>) -> Option<Settling> {
        let w = &values[values.len() - last..];
        let m = w.len() as f64;
        let mean = w.iter().map(|v| v.1).sum::<f64>() / m;
        if mean.abs() < 1e-30 {
            return None;
        }
        let (lo, hi) = w.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), v| (a.min(v.1), b.max(v.1)));
        // least-squares slope over the window
        let tm = w.iter().map(|v| v.0).sum::<f64>() / m;
        let (num, den) = w.iter().fold((0.0, 0.0), |(a, b), v| (a + (v.0 - tm) * (v.1 - mean), b + (v.0 - tm) * (v.0 - tm)));
        let slope = if den > 0.0 { num / den } else { 0.0 };
        let span = w[w.len() - 1].0 - w[0].0;
        let load = load.filter(|(_, l)| l.is_finite() && mean.abs() < ABOUT_ZERO_SHARE * l);
        let by = load.map_or(mean.abs(), |(_, l)| l);
        Some(Settling {
            report: report.to_string(),
            mean,
            spread: (hi - lo) / by,
            drift: (slope * span / by).abs(),
            scale: load.map(|(r, l)| (r.to_string(), l)),
            of_largest: None,
            change: None,
            over: None,
            rest: None,
        })
    }

    /// [`Settling::of`] for a temperature (K) in a flow that starts at `start`: its spread and drift
    /// are relative to how far it has gone from there ([`temperature_change`]).
    pub fn of_temperature(report: &str, values: &[(f64, f64)], ended: Ended, start: f64) -> Option<Settling> {
        judged(values.len(), ended, |last| {
            let s = Settling::over_last(last, report, values, None)?;
            let change = temperature_change(s.mean, start);
            let by = s.mean.abs() / change;
            Some(Settling { spread: s.spread * by, drift: s.drift * by, change: Some(change), ..s })
        })
    }

    /// What the rest of the force does while this one stands still, in words: "the force along Z moved by
    /// 7.1 % of the whole force".
    pub fn rest_in_words(&self) -> Option<String> {
        let (axis, moves) = self.rest?;
        Some(format!("the force along {} moved by {:.1} % of the whole force", ["X", "Y", "Z"][axis], 100.0 * moves))
    }

    /// A movement of `share` (its spread or drift) in words: "3.6 %", for a temperature "0.93 K".
    pub fn moves_by(&self, share: f64) -> String {
        self.change.map_or_else(|| format!("{:.1} %", 100.0 * share), |c| kelvin(share * c))
    }
}

/// What a value is judged over at the end of a run, in words, `over` being [`Settling::over`].
pub fn judged_over(over: Option<usize>) -> String {
    over.map_or_else(|| "the last fifth of the run".into(), |n| format!("the last {n} iterations"))
}

/// A step in temperature in words: "0.93 K", "3.1 K", "31 K".
pub fn kelvin(step: f64) -> String {
    degrees(step, "K")
}

/// A step of `step` `unit`s (K, °C, °F) in words: "0.93 °C", "3.1 °F".
pub fn degrees(step: f64, unit: &str) -> String {
    match step.abs() {
        d if d < 0.01 => format!("less than 0.01 {unit}"),
        d if d < 1.0 => format!("{d:.2} {unit}"),
        d if d < 10.0 => format!("{d:.1} {unit}"),
        d => format!("{d:.0} {unit}"),
    }
}

/// A propeller disk or fan, for the checks that need no mesh: the cells an automated mesh will
/// give it, its advance ratio at the speed the flow comes in, its loading. The solver checks the
/// mesh it gets when it builds the disk (cells, thickness, inlets and outlets nearby).
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct DiskFacts {
    /// Region and zone (tree node `regions/<region>/zones/<zone>`).
    pub region: String,
    pub zone: String,
    /// A fan (true) or a propeller disk.
    pub fan: bool,
    /// Radius, hub radius and thickness of its cylinder, m.
    pub radius: f64,
    pub hub: f64,
    pub thickness: f64,
    /// The automated mesh and the cell size it gives the disk: its base size, refined to the
    /// finest refinement zone that holds the disk's centre, m; or the lattice and the size of its
    /// cells there. None for other meshes.
    pub mesh: Option<(String, f64)>,
    /// The speed the flow comes in at (the inlet's or the free stream's), m/s, and the fluid's
    /// density, kg/m³.
    pub speed: f64,
    pub density: f64,
    /// A given thrust, N (None on the open-water curve, and for fans).
    pub thrust: Option<f64>,
    /// On the open-water curve: the rotation rate (rev/s) and the range of J the curve covers.
    pub rps: f64,
    pub j_range: Option<(f64, f64)>,
}
