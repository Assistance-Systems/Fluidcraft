// SPDX-License-Identifier: AGPL-3.0-or-later
//! The simulation tree of a case built from a setup (the free-fall lifeboat, or any case that is
//! not the plain wind tunnel), laid out the STAR-CCM+ way: Geometry > Parts, Materials, Physics
//! with each continuum and its models, Regions with their boundaries and sea mesh plan, Bodies
//! with their launch, Panels, Frames and FSI couplings. The meshes, solver, stopping criteria, reports,
//! plots and scenes below them are the same as for the wind tunnel.
//!
//! Every node has the tree path the case's issues and `value.list` use (`regions/Sea/Open sea`,
//! `bodies/Lifeboat/launch`, …), so its status dot and its automatic values are found by path.
//! Every change made here is a command of the command layer ([`Command::Exec`]): it can be
//! undone, and an agent can make the same change.

use crate::nodeactions::{new_menu, none, Slot};
use crate::tree::{leaf_with, status_color, status_of, Command, NodeId, TreeState};
use eframe::egui::{self, RichText};
use fluidcraft::case::{Case, CaseIssue, Kind, NodePath, Severity};
use fluidcraft_case::fsi::{BeamSpec, BeamSupport, ExternalSpec, FsiCoupling, ModalSpec, MountSpec, Structure, Transport};
use fluidcraft_case::setup::{Boundary, Phases, Region, Setup, SetupKind, ZoneShape};
use fluidcraft_case::zones::PhysicsZone;
// one list of boundary types and one way to start an object, for the tree, the properties and
// the command layer's `node.actions`
pub use fluidcraft_api::nodeactions::{boundary_kind as kind_json, boundary_type, new_launch, solid_for_part, BOUNDARY_TYPES};
use serde_json::{json, Value};

pub(crate) mod noise;

/// A node of the setup tree. Objects are named by name (and region, for a boundary), which
/// stays valid when other objects are added, renamed or deleted.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub enum SetupNode {
    Part(String),
    Material(String),
    Physics(String),
    /// One model of a physics continuum.
    Model(String, Model),
    Region(String),
    /// Region, boundary.
    Boundary(String, String),
    /// The wave damping next to a boundary: region, boundary.
    Damping(String, String),
    SeaMesh(String),
    Body(String),
    Launch(String),
    /// The mooring lines of a body.
    Mooring(String),
    Panels(String),
    Frame(String),
    /// A physics zone of a region (porous medium, propeller disk, rotating frame, trees):
    /// region, zone.
    Zone(String, String),
    /// A periodic pair of a region: region, pair.
    Periodic(String, String),
    /// A mesh interface of a region: region, interface.
    Interface(String, String),
    /// A solid that conducts heat (conjugate heat transfer).
    Solid(String),
    /// A structure coupled to the flow (fluid–structure interaction).
    Fsi(String),
    /// A particle injector.
    Injector(String),
    /// Far-field noise: how it is computed (`acoustics`), in either tree.
    Acoustics,
    /// A far-field noise source surface, by name.
    AcousticSource(String),
    /// A far-field noise receiver, by name.
    Receiver(String),
}

/// The models of a physics continuum, each a node under it.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Model {
    Phases,
    Time,
    Turbulence,
    Gravity,
    Initial,
    Waves,
    /// Heat (the energy equation, buoyancy) and passive scalars.
    Heat,
    /// Lagrangian particles (the particle model of the physics).
    Particles,
    /// Cavitation: the liquid boils where its pressure falls below its vapour pressure.
    Cavitation,
    /// More fluids between the liquid and the gas of a free surface (oil on water under air).
    Multiphase,
    /// The density model and the gas mixture, with its release zones.
    Gases,
    /// Reactions in the gas mixture: a mechanism, its rate model and ignition zones.
    Reactions,
    /// Fires: sources of heat and smoke with a heat release rate you give.
    Fires,
    /// Ventilation and comfort results: age of air, contaminant removal, thermal comfort,
    /// humidity and condensation.
    Ventilation,
    /// One dispersed phase the fluid carries with a slip of its own (the mixture model):
    /// bubbles, grains or drops, with their injections.
    Mixture,
    /// A dispersed phase with its own velocity and momentum (the two-fluid model): its phases
    /// and the forces between them.
    Eulerian,
    /// A thin liquid film on walls, fed at its edges and by droplets.
    Film,
    /// Broadband noise sources: Proudman's acoustic power of the turbulence and the walls'
    /// boundary-layer power, estimated from a steady RANS run.
    Broadband,
    /// The solar load: the sun from a date, a clock time and a place (or a direction), its
    /// light traced over the walls with their shadows, and the heat they absorb.
    Solar,
}

impl Model {
    pub const ALL: [Model; 19] = [
        Model::Phases,
        Model::Time,
        Model::Turbulence,
        Model::Gravity,
        Model::Heat,
        Model::Gases,
        Model::Reactions,
        Model::Mixture,
        Model::Eulerian,
        Model::Fires,
        Model::Initial,
        Model::Waves,
        Model::Particles,
        Model::Film,
        Model::Cavitation,
        Model::Multiphase,
        Model::Ventilation,
        Model::Broadband,
        Model::Solar,
    ];

    /// The last segment of its tree path.
    pub fn key(self) -> &'static str {
        match self {
            Model::Phases => "phases",
            Model::Time => "time",
            Model::Turbulence => "turbulence",
            Model::Gravity => "gravity",
            Model::Initial => "initial",
            Model::Waves => "waves",
            Model::Heat => "energy",
            Model::Particles => "particles",
            Model::Cavitation => "cavitation",
            Model::Multiphase => "multiphase",
            Model::Gases => "species",
            Model::Reactions => "reactions",
            Model::Fires => "fires",
            Model::Ventilation => "ventilation",
            Model::Mixture => "mixture",
            Model::Eulerian => "eulerian",
            Model::Film => "film",
            Model::Broadband => "broadband_noise",
            Model::Solar => "solar",
        }
    }

    pub fn from_key(k: &str) -> Option<Model> {
        // the density model sits beside the gases
        let k = if k == "density" { "species" } else { k };
        Model::ALL.into_iter().find(|m| m.key() == k)
    }

    pub fn label(self) -> &'static str {
        match self {
            Model::Phases => "Phases",
            Model::Time => "Time model",
            Model::Turbulence => "Turbulence",
            Model::Gravity => "Gravity",
            Model::Initial => "Initial conditions",
            Model::Waves => "Waves",
            Model::Heat => "Heat and scalars",
            Model::Particles => "Particles",
            Model::Cavitation => "Cavitation",
            Model::Multiphase => "More fluids",
            Model::Gases => "Gases and density",
            Model::Reactions => "Reactions",
            Model::Fires => "Fires",
            Model::Ventilation => "Ventilation and comfort",
            Model::Mixture => "Dispersed phase",
            Model::Eulerian => "Eulerian multiphase",
            Model::Film => "Liquid film",
            Model::Broadband => "Broadband noise sources",
            Model::Solar => "Solar load",
        }
    }

    /// The rules of the continuum's issues that are about this model.
    fn rules(self) -> &'static [&'static str] {
        match self {
            Model::Phases => &[
                "physics.material_unknown",
                "physics.compressible_gas_inactive",
                "physics.phases_order",
                "physics.phases_not_run",
                "physics.constant_density_not_run",
                // surface tension sits with the free surface's fluids
                "surface_tension.invalid",
                "surface_tension.one_fluid",
                "surface_tension.unknown",
                "surface_tension.multiphase",
                "bp.surface_tension.needed",
                "bp.surface_tension.negligible",
                "bp.surface_tension.cells",
                "physics.full_viscous_stress_unused",
                "bp.vof_viscous_damping.wave",
            ],
            Model::Time => &[
                "physics.needs_transient",
                "phase_change.needs_transient",
                "bp.phase_change.time_step",
                "bp.lee.time_step",
                "physics.time_steps_left_out",
                "physics.statistics_left_out",
            ],
            Model::Turbulence => &[
                "physics.scale_resolving",
                "physics.free_surface_turbulence",
                "physics.free_surface_overset_turbulence",
                "physics.vof_synthetic_inflow",
                "physics.vof_scale_resolving_mixture",
                "physics.interface_damping_unused",
                "physics.interface_damping_factor",
                "physics.free_surface_turbulence_unused",
                "physics.turbulence_left_out",
                "physics.wall_treatment_left_out",
                "physics.inviscid_not_run",
                "bp.phase_change.turbulence",
            ],
            Model::Gravity => &["physics.vof_gravity", "physics.gravity_left_out", "physics.gravity_no_effect"],
            Model::Initial => &[
                "physics.calm_water_single",
                "initial.field",
                "initial.no_inlet",
                "physics.starts_without_water",
                "physics.start_left_out",
                "physics.start_velocity_left_out",
                "eulerian.calm_water",
            ],
            Model::Waves => &["waves.no_free_surface", "waves.no_level", "waves.spectrum", "waves.depth"],
            Model::Heat => &[
                "energy.material",
                "energy.buoyancy_gravity",
                "energy.free_surface",
                "energy.temperature",
                "scalar.buoyancy_gravity",
                "scalar.left_out",
                "energy.turbulent_prandtl_left_out",
                "bp.heat.boussinesq",
                "bp.heat.buoyancy_off",
                "bp.heat.scalar_source",
                "radiation.settings",
                "radiation.s2s_participating",
                "radiation.density_based",
                "bp.radiation.needed",
                "bp.radiation.ignored_by_lbm",
                "bp.radiation.negligible",
                "bp.radiation.p1_optically_thin",
                "bp.radiation.ray_effect",
                "bp.radiation.false_scattering",
                "phase_change.needs_energy",
                "bp.phase_change.buoyancy",
                "lee.invalid",
                "lee.one_fluid",
                "lee.no_energy",
                "lee.unknown_saturation",
                "lee.unknown_latent_heat",
                "lee.gas_not_vapour",
                "lee.cavitation",
                "lee.multiphase",
                "bp.lee.coefficient",
            ],
            Model::Particles => &[
                "particles.settings",
                "particles.free_surface",
                "particles.density_based",
                "particles.left_out",
                "particles.no_injector",
                "particles.no_gravity",
                "bp.particles.volume_fraction",
                "bp.particles.time_step",
                "bp.particles.few_parcels",
                "bp.particles.stokes_drag",
                "dem.steady",
                "dem.droplets",
                "dem.erosion",
                "boundary.dem",
                "bp.dem.time_step",
                "bp.dem.substeps",
                "bp.dem.rolling",
                "bp.dem.coupling",
                "bp.dem.voidage",
                "bp.dem.overlap",
                "bp.dem.wall_passes",
                "bp.dem.cell_size",
                "boundary.erosion",
                "droplets.no_liquid",
                "evaporation.vapour_scalar",
                "evaporation.no_energy",
                "bp.erosion.impacts_per_face",
                "bp.erosion.near_wall_cells",
                "bp.erosion.dispersion",
                "bp.erosion.loading",
                "bp.droplets.breakup",
                "bp.droplets.breakup_time_step",
                "bp.droplets.exchange_time_step",
                "bp.evaporation.gas",
            ],
            Model::Cavitation => &[
                "cavitation.invalid",
                "cavitation.one_fluid",
                "cavitation.gas_not_vapour",
                "cavitation.vapour_pressure_unknown",
                "cavitation.reference_below_vapour",
                "cavitation.no_speed",
                "cavitation.waves",
                "cavitation.energy",
                "cavitation.calm_water",
                "vof.cavitation.no_outlet",
                "vof.cavitation.outlet_boils",
                "bp.cavitation.regime",
                "bp.cavitation.reference_pressure",
                "bp.cavitation.hydrostatics",
                "bp.cavitation.empirical_constants",
                "bp.cavitation.time_scales",
            ],
            Model::Multiphase => &[
                "multiphase.invalid",
                "multiphase.free_surface",
                "multiphase.empty",
                "multiphase.duplicate",
                "multiphase.material_unknown",
                "multiphase.order",
                "multiphase.start_material",
                "multiphase.start_none",
                "multiphase.cavitation",
                "multiphase.waves",
                "multiphase.energy",
                "vof.multiphase.thin",
                "bp.multiphase.interface_resolution",
                "bp.multiphase.density_ratio",
                "bp.multiphase.reduced_gravity",
            ],
            Model::Gases => &[
                "density.values",
                "density.free_surface",
                "density.two_models",
                "density.boussinesq_gravity",
                "density.boussinesq_unused",
                "species.free_surface",
                "species.mixture",
                "species.polynomial_density",
                "species.empty",
                "species.left_out",
                "bp.species.boussinesq_limit",
                "bp.species.buoyancy_off",
                "bp.species.gravity_off",
                "bp.species.schmidt",
                "bp.species.release_resolution",
                "bp.species.puff_steady",
                "bp.species.heavy_gas_ground",
                "bp.species.lattice_inertia",
            ],
            Model::Reactions => &[
                "reactions.settings",
                "reactions.carrier",
                "reactions.missing_gas",
                "reactions.air_carrier",
                "reactions.constant_cp",
                "reactions.free_surface",
                "reactions.compressible",
                "reactions.density",
                "reactions.edm_needs_turbulence",
                "reactions.no_ignition",
                "reactions.no_opening",
                "bp.reactions.edm_needs_turbulence",
                "bp.reactions.edm_ignition",
                "bp.reactions.finite_rate_turbulent",
                "bp.reactions.flame_resolution",
                "bp.reactions.radiation",
                "bp.reactions.ignored_by_lbm",
            ],
            Model::Fires => &[
                "fire.settings",
                "fire.names",
                "fire.burner_boundary",
                "fire.burner_kind",
                "fire.free_surface",
                "fire.compressible",
                "fire.density",
                "fire.gas",
                "fire.no_opening",
                "fire.radiation_lost",
                "bp.fire.resolution",
                "bp.fire.heat",
                "bp.fire.gravity",
                "bp.fire.radiation",
                "bp.fire.transient",
                "bp.fire.opening_pressure",
                "bp.fire.room",
                "bp.fire.still_air",
            ],
            Model::Ventilation => &[
                "ventilation.settings",
                "ventilation.free_surface",
                "ventilation.density_based",
                "ventilation.left_out",
                "ventilation.no_supply",
                "ventilation.contaminant",
                "ventilation.contaminant_unused",
                "ventilation.no_heat",
                "ventilation.zone_gravity",
                "comfort.needs_heat",
                "comfort.fixed_radiant",
                "bp.ventilation.ignored_by_lbm",
                "bp.ventilation.buoyancy",
                "bp.ventilation.occupied_zone",
                "bp.ventilation.age_developing",
                "bp.comfort.validity",
            ],
            Model::Broadband => &[
                "broadband.settings",
                "broadband.free_surface",
                "broadband.density_based",
                "broadband.left_out",
                "broadband.turbulence",
                "broadband.scale_resolving",
                "broadband.transient",
                "bp.broadband.ignored_by_lbm",
                "bp.broadband.ranking",
                "bp.broadband.converged",
                "bp.broadband.epsilon_model",
            ],
            Model::Solar => &[
                "solar.settings",
                "solar.north",
                "solar.free_surface",
                "solar.density_based",
                "solar.default_place",
                "solar.fixed_temperature",
                "bp.solar.ignored_by_lbm",
                "bp.solar.needs_energy",
                "bp.solar.sun_below_horizon",
                "bp.solar.north",
                "bp.solar.absorptivity",
            ],
            Model::Mixture => &[
                "mixture.settings",
                "mixture.free_surface",
                "mixture.material_unknown",
                "mixture.compressible",
                "mixture.density_model",
                "mixture.species",
                "mixture.energy",
                "mixture.fires",
                "mixture.mixing_plane",
                "mixture.no_slip",
                "mixture.injection_boundary",
                "bp.mixture.stokes_number",
                "bp.mixture.fraction_range",
                "bp.mixture.distorted_bubbles",
                "bp.mixture.degassing",
                "bp.mixture.transient_plume",
                "bp.mixture.gravity_off",
                "bp.mixture.solver",
            ],
            Model::Eulerian => &[
                "eulerian.settings",
                "eulerian.mixture",
                "eulerian.free_surface",
                "eulerian.steady",
                "eulerian.compressible",
                "eulerian.density_model",
                "eulerian.energy_buoyancy",
                "eulerian.energy_radiation",
                "eulerian.energy_properties",
                "eulerian.particles_thermal",
                "eulerian.heat_unused",
                "eulerian.population_laminar",
                "eulerian.species",
                "eulerian.particles",
                "eulerian.unsupported",
                "eulerian.turbulence",
                "eulerian.gravity_off",
                "eulerian.material_unknown",
                "eulerian.gas_in_gas",
                "eulerian.no_slip",
                "eulerian.no_degassing",
                "eulerian.no_way_out",
                "eulerian.non_newtonian",
                "eulerian.not_run",
                "phase_change.left_out",
                "bp.eulerian.solver",
                "bp.eulerian.deformed_drag",
                "bp.eulerian.lift_reversal",
                "bp.eulerian.turbulent_dispersion",
                "bp.eulerian.wall_lubrication",
                "bp.eulerian.virtual_mass",
                "bp.eulerian.bubble_induced_turbulence",
                "bp.eulerian.fraction_range",
                "bp.eulerian.bubbles_and_cells",
                "bp.eulerian.mixture_would_do",
                "bp.eulerian.crossing_trajectories",
                "bp.eulerian.single_size_bubbles",
                "bp.eulerian.gas_expansion",
                "bp.eulerian.coarse_classes",
            ],
            Model::Film => &[
                "film.settings",
                "film.free_surface",
                "film.walls",
                "film.no_gravity",
                "film.wall",
                "film.feed",
                "film.heat_settings",
                "film.heat_no_energy",
                "film.evaporation_vapour",
                "film.evaporation_no_species",
                "film.icing_liquid",
                "film.icing_no_freezing",
                "film.heat_steady",
                "bp.film.solver",
                "bp.film.splash",
                "bp.film.icing_no_water",
            ],
        }
    }
}

impl SetupNode {
    /// The tree path, as the case's issues and `value.list` name it.
    pub fn path(&self) -> String {
        let p = |a: &[&str]| NodePath::new(a).0;
        match self {
            SetupNode::Part(n) => p(&["geometry", n]),
            SetupNode::Material(n) => p(&["materials", n]),
            SetupNode::Physics(n) => p(&["physics", n]),
            SetupNode::Model(n, m) => p(&["physics", n, m.key()]),
            SetupNode::Region(n) => p(&["regions", n]),
            SetupNode::Boundary(r, b) => p(&["regions", r, b]),
            SetupNode::Damping(r, b) => p(&["regions", r, b, "damping"]),
            SetupNode::SeaMesh(r) => p(&["regions", r, "sea_mesh"]),
            SetupNode::Body(n) => p(&["bodies", n]),
            SetupNode::Launch(n) => p(&["bodies", n, "launch"]),
            SetupNode::Mooring(n) => p(&["bodies", n, "mooring"]),
            SetupNode::Panels(n) => p(&["panels", n]),
            SetupNode::Frame(n) => p(&["frames", n]),
            SetupNode::Zone(r, z) => p(&["regions", r, "zones", z]),
            SetupNode::Periodic(r, x) => p(&["regions", r, "periodic", x]),
            SetupNode::Interface(r, x) => p(&["regions", r, "interfaces", x]),
            SetupNode::Solid(n) => p(&["solids", n]),
            SetupNode::Fsi(n) => p(&["fsi", n]),
            SetupNode::Injector(n) => p(&["injectors", n]),
            SetupNode::Acoustics => p(&["acoustics"]),
            SetupNode::AcousticSource(n) => p(&["acoustics", "sources", n]),
            SetupNode::Receiver(n) => p(&["acoustics", "receivers", n]),
        }
    }

    pub fn label(&self) -> String {
        match self {
            SetupNode::Model(_, m) => m.label().into(),
            SetupNode::Damping(..) => "Wave damping".into(),
            SetupNode::SeaMesh(_) => "Sea mesh plan".into(),
            SetupNode::Launch(_) => "Launch".into(),
            SetupNode::Mooring(_) => "Mooring lines".into(),
            SetupNode::Acoustics => "Far-field noise".into(),
            SetupNode::AcousticSource(n) | SetupNode::Receiver(n) => n.clone(),
            SetupNode::Part(n)
            | SetupNode::Material(n)
            | SetupNode::Physics(n)
            | SetupNode::Region(n)
            | SetupNode::Boundary(_, n)
            | SetupNode::Body(n)
            | SetupNode::Panels(n)
            | SetupNode::Frame(n)
            | SetupNode::Zone(_, n)
            | SetupNode::Periodic(_, n)
            | SetupNode::Interface(_, n)
            | SetupNode::Solid(n)
            | SetupNode::Fsi(n)
            | SetupNode::Injector(n) => n.clone(),
        }
    }

    /// The glossary word that says what kind of thing the node is.
    pub fn word(&self, s: &Setup) -> &'static str {
        match self {
            SetupNode::Part(_) => "Part",
            SetupNode::Material(_) => "Material",
            SetupNode::Physics(_) => "Physics",
            SetupNode::Model(_, m) => m.label(),
            SetupNode::Region(_) => "Region",
            SetupNode::Boundary(r, b) => boundary(s, r, b).map_or("Boundary", |b| boundary_type(b).word),
            SetupNode::Damping(..) => "Wave damping",
            SetupNode::SeaMesh(_) => "Sea mesh plan",
            SetupNode::Body(_) => "Body",
            SetupNode::Launch(_) => "Launch",
            SetupNode::Mooring(_) => "Mooring line",
            SetupNode::Panels(_) => "Hull panels",
            SetupNode::Frame(_) => "Frame",
            SetupNode::Zone(..) => "Physics zone",
            SetupNode::Periodic(..) => "Periodic pair",
            SetupNode::Interface(..) => "Mesh interface",
            SetupNode::Solid(_) => "Solid",
            SetupNode::Fsi(_) => "FSI coupling",
            SetupNode::Injector(_) => "Injector",
            SetupNode::Acoustics => "Far-field noise",
            SetupNode::AcousticSource(_) => "Source surface",
            SetupNode::Receiver(_) => "Receiver",
        }
    }

    pub fn exists(&self, s: &Setup) -> bool {
        match self {
            SetupNode::Part(n) => s.parts.find(n).is_some(),
            SetupNode::Material(n) => materials(s).iter().any(|(m, _)| m == n),
            SetupNode::Physics(n) | SetupNode::Model(n, _) => s.physics.find(n).is_some(),
            SetupNode::Region(n) => s.regions.find(n).is_some(),
            SetupNode::Boundary(r, b) => boundary(s, r, b).is_some(),
            SetupNode::Damping(r, b) => boundary(s, r, b).is_some_and(|b| b.damping.is_some()),
            SetupNode::SeaMesh(r) => s.regions.by_name(r).is_some_and(|r| r.sea_mesh.is_some()),
            SetupNode::Body(n) => s.bodies.find(n).is_some(),
            SetupNode::Launch(n) => s.bodies.by_name(n).is_some_and(|b| b.launch.is_some()),
            SetupNode::Mooring(n) => s.bodies.by_name(n).is_some_and(|b| !b.mooring.is_empty()),
            SetupNode::Panels(n) => s.panels.find(n).is_some(),
            SetupNode::Frame(n) => s.frames.find(n).is_some(),
            SetupNode::Zone(r, z) => zone(s, r, z).is_some(),
            SetupNode::Periodic(r, x) => pair(s, r, x).is_some(),
            SetupNode::Interface(r, x) => interface(s, r, x).is_some(),
            SetupNode::Solid(n) => s.solids.find(n).is_some(),
            SetupNode::Fsi(n) => s.fsi.find(n).is_some(),
            SetupNode::Injector(n) => s.injectors.find(n).is_some(),
            SetupNode::Acoustics => s.acoustics.is_some(),
            SetupNode::AcousticSource(n) => s.acoustics.as_ref().is_some_and(|a| a.sources.iter().any(|x| &x.name == n)),
            SetupNode::Receiver(n) => s.acoustics.as_ref().is_some_and(|a| a.receivers.iter().any(|x| &x.name == n)),
        }
    }

    /// What `setup.rename` and `setup.delete` call the object: kind, name, region. `None` for
    /// nodes that are part of another object (a model, a launch), for built-in materials and
    /// for objects that are gone.
    pub fn object(&self, s: &Setup) -> Option<(SetupKind, String, Option<String>)> {
        if !self.exists(s) {
            return None;
        }
        Some(match self {
            SetupNode::Part(n) => (SetupKind::Part, n.clone(), None),
            SetupNode::Material(n) if s.materials.find(n).is_some() => (SetupKind::Material, n.clone(), None),
            SetupNode::Physics(n) => (SetupKind::Physics, n.clone(), None),
            SetupNode::Region(n) => (SetupKind::Region, n.clone(), None),
            SetupNode::Boundary(r, b) => (SetupKind::Boundary, b.clone(), Some(r.clone())),
            SetupNode::Body(n) => (SetupKind::Body, n.clone(), None),
            SetupNode::Panels(n) => (SetupKind::Panels, n.clone(), None),
            SetupNode::Frame(n) => (SetupKind::Frame, n.clone(), None),
            SetupNode::Zone(r, z) => (SetupKind::Zone, z.clone(), Some(r.clone())),
            SetupNode::Periodic(r, x) => (SetupKind::Periodic, x.clone(), Some(r.clone())),
            SetupNode::Interface(r, x) => (SetupKind::Interface, x.clone(), Some(r.clone())),
            SetupNode::Solid(n) => (SetupKind::Solid, n.clone(), None),
            SetupNode::Fsi(n) => (SetupKind::Fsi, n.clone(), None),
            SetupNode::Injector(n) => (SetupKind::Injector, n.clone(), None),
            _ => return None,
        })
    }

    /// The node at a tree path (an issue's, a `value.list` row's, a command result's), or the
    /// nearest one above it.
    pub fn from_path(s: &Setup, path: &str) -> Option<SetupNode> {
        let seg: Vec<&str> = path.split('/').filter(|x| !x.is_empty()).collect();
        let own = |x: &str| x.to_string();
        let n = match seg.as_slice() {
            ["geometry", p, ..] => SetupNode::Part(own(p)),
            ["materials", m, ..] => SetupNode::Material(own(m)),
            // the reactions live in the gas mixture but have a node of their own
            ["physics", c, "species", "reactions", ..] => SetupNode::Model(own(c), Model::Reactions),
            ["physics", c, m, ..] if Model::from_key(m).is_some() => SetupNode::Model(own(c), Model::from_key(m)?),
            ["physics", c, ..] => SetupNode::Physics(own(c)),
            ["regions", r, "sea_mesh", ..] if s.regions.by_name(r).is_some_and(|x| x.sea_mesh.is_some()) => SetupNode::SeaMesh(own(r)),
            ["regions", r, "zones", z, ..] if s.regions.by_name(r).is_some_and(|x| x.zones.find(z).is_some()) => SetupNode::Zone(own(r), own(z)),
            ["regions", r, "periodic", x, ..] if pair(s, r, x).is_some() => SetupNode::Periodic(own(r), own(x)),
            ["regions", r, "interfaces", x, ..] if interface(s, r, x).is_some() => SetupNode::Interface(own(r), own(x)),
            ["regions", r, b, "damping", ..] => SetupNode::Damping(own(r), own(b)),
            ["regions", r, b, ..] => SetupNode::Boundary(own(r), own(b)),
            ["regions", r] => SetupNode::Region(own(r)),
            ["bodies", b, "launch", ..] => SetupNode::Launch(own(b)),
            ["bodies", b, "mooring", ..] => SetupNode::Mooring(own(b)),
            ["bodies", b, ..] => SetupNode::Body(own(b)),
            ["panels", x, ..] => SetupNode::Panels(own(x)),
            ["frames", x, ..] => SetupNode::Frame(own(x)),
            ["solids", x, ..] => SetupNode::Solid(own(x)),
            // the solids' own issues (a free surface): the first solid
            ["solids"] => SetupNode::Solid(s.solids.get(0)?.name.clone()),
            ["fsi", x, ..] => SetupNode::Fsi(own(x)),
            ["injectors", x, ..] => SetupNode::Injector(own(x)),
            ["acoustics", "sources", x, ..] => SetupNode::AcousticSource(own(x)),
            ["acoustics", "receivers", x, ..] => SetupNode::Receiver(own(x)),
            ["acoustics", ..] => SetupNode::Acoustics,
            _ => return None,
        };
        if n.exists(s) {
            return Some(n);
        }
        // the nearest node above (a boundary's region, a launch's body)
        let up = NodePath::from(path).parent()?;
        SetupNode::from_path(s, &up.0)
    }
}

/// Boundary `b` of region `r`.
pub fn boundary<'a>(s: &'a Setup, r: &str, b: &str) -> Option<&'a Boundary> {
    s.regions.by_name(r)?.boundaries.by_name(b)
}

/// Physics zone `z` of region `r`.
pub fn zone<'a>(s: &'a Setup, r: &str, z: &str) -> Option<&'a fluidcraft_case::zones::PhysicsZone> {
    s.regions.by_name(r)?.zones.by_name(z)
}

/// Periodic pair `x` of region `r`.
pub fn pair<'a>(s: &'a Setup, r: &str, x: &str) -> Option<&'a fluidcraft_case::periodic::PeriodicPair> {
    s.regions.by_name(r)?.periodic.by_name(x)
}

/// Mesh interface `x` of region `r`.
pub fn interface<'a>(s: &'a Setup, r: &str, x: &str) -> Option<&'a fluidcraft_case::periodic::MeshInterface> {
    s.regions.by_name(r)?.interfaces.by_name(x)
}

/// `zone.add` templates for the "New zone" menu: (label, zone JSON) at `centre`, sized `size` (m).
/// Plants stand on the ground at `centre` in a size of their own ([`plant`] puts them in front of
/// the parts).
pub fn new_zones(centre: [f64; 3], size: f64) -> Vec<(&'static str, Value)> {
    let h = 0.5 * size;
    let cyl = json!({"type": "cylinder", "centre": centre, "axis": [1.0, 0.0, 0.0], "radius": h, "length": 0.1 * size});
    vec![
        (
            "Porous medium",
            json!({"name": "Porous zone", "shape": {"type": "box", "min": centre.map(|c| c - h), "max": centre.map(|c| c + h)},
                   "model": {"type": "porous", "viscous": [1e6, 1e6, 1e6], "inertial": [10.0, 10.0, 10.0]}}),
        ),
        ("Propeller disk", json!({"name": "Propeller", "shape": cyl, "model": {"type": "actuator_disk", "thrust": 100.0, "torque": 0.0, "hub_radius": 0.1 * h}})),
        (
            "Rotating frame",
            json!({"name": "Rotor", "shape": {"type": "cylinder", "centre": centre, "axis": [1.0, 0.0, 0.0], "radius": h, "length": 0.4 * size},
                   "model": {"type": "rotating", "rpm": 100.0}}),
        ),
        // a salmon net: 3 mm twine, 25 mm bar (Sn ≈ 0.23); a cage hangs with its axis up
        (
            "Net cage (fish farm)",
            json!({"name": "Net cage", "shape": {"type": "cylinder", "centre": centre, "axis": [0.0, 0.0, 1.0], "radius": h, "length": size},
                   "model": {"type": "net", "twine_diameter": 0.003, "bar_length": 0.025}}),
        ),
        (
            "Net panel",
            json!({"name": "Net panel", "shape": {"type": "box", "min": [centre[0] - 0.05 * size, centre[1] - h, centre[2] - h], "max": [centre[0] + 0.05 * size, centre[1] + h, centre[2] + h]},
                   "model": {"type": "net", "twine_diameter": 0.003, "bar_length": 0.025}}),
        ),
        // the fan's curve starts empty: its data sheet's numbers go in its table
        (
            "Fan",
            json!({"name": "Fan", "shape": {"type": "cylinder", "centre": centre, "axis": [1.0, 0.0, 0.0], "radius": h, "length": 0.1 * size},
                   "model": {"type": "fan", "curve": [], "hub_radius": 0.0}}),
        ),
        // an actuator line's blade starts empty: a published rotor or the blade's drawing fills it
        (
            "Actuator line (turning blades)",
            json!({"name": "Actuator line", "shape": {"type": "cylinder", "centre": centre, "axis": [1.0, 0.0, 0.0], "radius": h, "length": 0.1 * size},
                   "model": {"type": "actuator_line", "rpm": 100.0, "hub_radius": 0.05 * h, "blades": {"count": 3, "kind": "turbine"}}}),
        ),
        // a street tree: a crown 6 m wide and 7 m high on a trunk of 3 m, which the wind passes
        (
            "Tree",
            json!({"name": "Tree", "shape": {"type": "cylinder", "centre": [centre[0], centre[1], centre[2] + 6.5], "axis": [0.0, 0.0, 1.0], "radius": 3.0, "length": 7.0},
                   "model": {"type": "vegetation", "plant": "tree"}}),
        ),
        (
            "Hedge",
            json!({"name": "Hedge", "shape": {"type": "box", "min": [centre[0] - 0.5, centre[1] - 5.0, centre[2]], "max": [centre[0] + 0.5, centre[1] + 5.0, centre[2] + 2.0]},
                   "model": {"type": "vegetation", "plant": "hedge"}}),
        ),
        (
            "Forest or shelter belt",
            json!({"name": "Forest", "shape": {"type": "box", "min": [centre[0] - 25.0, centre[1] - 25.0, centre[2]], "max": [centre[0] + 25.0, centre[1] + 25.0, centre[2] + 20.0]},
                   "model": {"type": "vegetation", "plant": "deciduous_forest", "leaves": {"spread": "crown", "densest": 0.7}}}),
        ),
    ]
}

/// The materials the tree lists: the case's own, then the built-in ones its physics use.
/// `true` marks a built-in material.
pub fn materials(s: &Setup) -> Vec<(String, bool)> {
    let mut v: Vec<(String, bool)> = s.materials.iter().map(|m| (m.name.clone(), false)).collect();
    for c in s.physics.iter() {
        for m in phase_materials(&c.phases) {
            if !v.iter().any(|(n, _)| n == m) && fluidcraft_case::setup::material(m).is_some() {
                v.push((m.to_string(), true));
            }
        }
    }
    v
}

pub fn phase_materials(p: &Phases) -> Vec<&str> {
    match p {
        Phases::Single { material, .. } => vec![material.as_str()],
        Phases::FreeSurface { liquid, gas, .. } => vec![liquid.as_str(), gas.as_str()],
    }
}

/// True when the case is shown with the setup tree: anything but the wind tunnel as its
/// template makes it (one tunnel region, one single-phase physics, nothing that moves), which
/// keeps its own, simpler tree.
pub fn is_setup_case(case: &Case) -> bool {
    fluidcraft_api::setupedit::is_setup_case(&case.setup)
}

/// The mesh made elsewhere that the case runs on: its walls are the body, so it needs no part.
pub fn mesh_without_a_part(case: &Case) -> Option<&str> {
    use fluidcraft::case::{MeshKind, PolySource};
    let m = case.active_mesh().filter(|_| case.solver.method.is_fv())?;
    matches!(m.kind, MeshKind::Polyhedral { source: PolySource::File { .. } }).then_some(m.name.as_str())
}

/// Every node of the setup tree in tree order, with the folder it is in.
pub fn outline(s: &Setup) -> Vec<(SetupNode, &'static str)> {
    let mut v = vec![];
    for p in s.parts.iter() {
        v.push((SetupNode::Part(p.name.clone()), "Geometry"));
    }
    for (m, _) in materials(s) {
        v.push((SetupNode::Material(m), "Materials"));
    }
    for c in s.physics.iter() {
        v.push((SetupNode::Physics(c.name.clone()), "Physics"));
        for m in Model::ALL {
            v.push((SetupNode::Model(c.name.clone(), m), "Physics"));
        }
    }
    for r in s.regions.iter() {
        v.push((SetupNode::Region(r.name.clone()), "Regions"));
        for b in r.boundaries.iter() {
            v.push((SetupNode::Boundary(r.name.clone(), b.name.clone()), "Regions"));
            if b.damping.is_some() {
                v.push((SetupNode::Damping(r.name.clone(), b.name.clone()), "Regions"));
            }
        }
        if r.sea_mesh.is_some() {
            v.push((SetupNode::SeaMesh(r.name.clone()), "Regions"));
        }
        for z in r.zones.iter() {
            v.push((SetupNode::Zone(r.name.clone(), z.name.clone()), "Regions"));
        }
        for x in r.periodic.iter() {
            v.push((SetupNode::Periodic(r.name.clone(), x.name.clone()), "Regions"));
        }
        for x in r.interfaces.iter() {
            v.push((SetupNode::Interface(r.name.clone(), x.name.clone()), "Regions"));
        }
    }
    for x in s.solids.iter() {
        v.push((SetupNode::Solid(x.name.clone()), "Solids"));
    }
    for b in s.bodies.iter() {
        v.push((SetupNode::Body(b.name.clone()), "Bodies"));
        if b.launch.is_some() {
            v.push((SetupNode::Launch(b.name.clone()), "Bodies"));
        }
        if !b.mooring.is_empty() {
            v.push((SetupNode::Mooring(b.name.clone()), "Bodies"));
        }
    }
    for x in s.panels.iter() {
        v.push((SetupNode::Panels(x.name.clone()), "Panels"));
    }
    for x in s.frames.iter() {
        v.push((SetupNode::Frame(x.name.clone()), "Frames"));
    }
    for x in s.fsi.iter() {
        v.push((SetupNode::Fsi(x.name.clone()), "FSI"));
    }
    for x in s.injectors.iter() {
        v.push((SetupNode::Injector(x.name.clone()), "Injectors"));
    }
    v.extend(noise::outline(s));
    v
}

/// The issues shown at a setup node: those at its path or below it; a physics model shows only
/// its continuum's issues about that model.
pub fn issues_at<'a>(issues: &'a [CaseIssue], n: &SetupNode) -> Vec<&'a CaseIssue> {
    match n {
        SetupNode::Model(c, m) => {
            let at = NodePath::new(&["physics", c]);
            // at the continuum or below it (heat sits on its energy, waves on its waves)
            issues.iter().filter(|i| i.node.starts_with(&at) && m.rules().contains(&i.rule.as_str())).collect()
        }
        n => {
            let p = NodePath::from(n.path());
            issues.iter().filter(|i| i.node.starts_with(&p)).collect()
        }
    }
}

/// The tree node at a path, in whichever tree the case shows: an issue's node, a `value.list`
/// row's node or a command result's node. `None` when nothing is there.
pub fn node_of(case: &Case, path: &str) -> Option<NodeId> {
    let path = path.trim_matches('/');
    // a group folder
    if let Some((folder, g)) = fluidcraft_api::groups::parse(path) {
        return Some(NodeId::Group(folder, g)).filter(|n| n.exists(case));
    }
    let (head, rest) = path.split_once('/').unwrap_or((path, ""));
    let obj = |kind: Kind, exists: bool| (exists && !rest.is_empty()).then(|| NodeId::obj(kind, rest));
    match head {
        // a child of the solver: its time stepping, flow, turbulence or energy
        "solvers" | "solver" => {
            let part = rest.strip_prefix("solver/").unwrap_or(rest);
            return Some(fluidcraft_case::numerics::SolverPart::from_id(part).map(NodeId::SolverPart).filter(|n| n.exists(case)).unwrap_or(NodeId::Solver));
        }
        "meshes" => match (rest.split_once("/controls/"), rest.split_once("/zones/")) {
            // a surface control or a refinement zone of an automated mesh
            (Some((m, c)), _) => return Some(NodeId::MeshControl(m.into(), c.into())).filter(|n| n.exists(case)),
            (None, Some((m, z))) => return Some(NodeId::MeshZone(m.into(), z.into())).filter(|n| n.exists(case)),
            (None, None) => return obj(Kind::Mesh, case.meshes.find(rest).is_some()),
        },
        "stopping" if rest.is_empty() => return case.stopping.get(0).map(|c| NodeId::obj(Kind::Stop, &c.name)),
        "stopping" => return obj(Kind::Stop, case.stopping.find(rest).is_some()),
        "reports" => return obj(Kind::Report, case.reports.find(rest).is_some()),
        "plots" => return obj(Kind::Monitor, case.monitors.find(rest).is_some()),
        "scenes" => match rest.split_once("/displayers/") {
            Some((s, i)) => return i.parse().ok().map(|i| NodeId::Displayer(s.into(), i)).filter(|n| n.exists(case)),
            None => return obj(Kind::Scene, case.scenes.find(rest).is_some()),
        },
        "derived_parts" => return obj(Kind::DerivedPart, case.derived_parts.find(rest).is_some()),
        "field_functions" => return obj(Kind::FieldFunction, case.field_functions.find(rest).is_some()),
        "parameters" => return obj(Kind::Parameter, case.parameters.find(rest).is_some()),
        "tables" => return obj(Kind::Table, case.tables.find(rest).is_some()),
        _ => {}
    }
    // a surface of a part, in the Surfaces folder under it
    if let Some((part, surface)) = path.strip_prefix("geometry/parts/").and_then(|r| r.split_once("/surfaces/")) {
        let n = NodeId::PartSurface(part.to_string(), surface.to_string());
        if n.exists(case) {
            return Some(n);
        }
    }
    if let Some(name) = path.strip_prefix("geometry/parts/") {
        let n = NodeId::TunnelPart(name.to_string());
        if n.exists(case) {
            return Some(n);
        }
    }
    // a setup object, or the nearest one above it, in either tree: the wind tunnel's material,
    // physics, region, boundaries and far-field noise are the setup's; its part is the tunnel's
    let tunnel = !is_setup_case(case);
    let n = SetupNode::from_path(&case.setup, path).map(|n| match n {
        // a tunnel made of parts shows them as its parts, not as setup parts
        SetupNode::Part(p) if !case.tunnel.parts.is_empty() => NodeId::TunnelPart(p),
        SetupNode::Part(_) if tunnel => NodeId::Part,
        n => NodeId::Setup(n),
    });
    n.or_else(|| (tunnel && head == "geometry").then_some(NodeId::Part))
}

/// The node to show when nothing else is picked: the boat (the first body) of a setup case,
/// else its first part or region; the part of a wind tunnel. A wind tunnel made of parts shows
/// its first part in either tree. With the fluid inside the parts it is their region, which lists
/// the openings and says which one is the inlet.
pub fn home(case: &Case) -> NodeId {
    if let Some(r) = case.setup.regions.get(0).filter(|r| r.domain.is_inside()) {
        return NodeId::Setup(SetupNode::Region(r.name.clone()));
    }
    if !is_setup_case(case) {
        return tunnel_part(case);
    }
    let s = &case.setup;
    if let Some(b) = s.bodies.get(0) {
        return NodeId::Setup(SetupNode::Body(b.name.clone()));
    }
    if !case.tunnel.parts.is_empty() {
        return tunnel_part(case);
    }
    match s.parts.get(0).map(|p| SetupNode::Part(p.name.clone())).or_else(|| s.regions.get(0).map(|r| SetupNode::Region(r.name.clone()))) {
        Some(n) => NodeId::Setup(n),
        None => NodeId::Solver,
    }
}

/// The node of the case's part: the first part of a setup case, the wind tunnel's part (its
/// first part when it has several, also in the setup tree).
pub fn part_node(case: &Case) -> NodeId {
    match case.setup.parts.get(0) {
        _ if !case.tunnel.parts.is_empty() => tunnel_part(case),
        Some(p) if is_setup_case(case) => NodeId::Setup(SetupNode::Part(p.name.clone())),
        _ if is_setup_case(case) => home(case),
        _ => tunnel_part(case),
    }
}

/// The wind tunnel's first part, or its one STL part.
fn tunnel_part(case: &Case) -> NodeId {
    case.tunnel.parts.first().map_or(NodeId::Part, |p| NodeId::TunnelPart(p.name.clone()))
}

/// Folders in tree order, to find the first node that needs input.
const ORDER: [&str; 15] = ["geometry", "materials", "physics", "regions", "solids", "bodies", "panels", "frames", "fsi", "meshes", "solvers", "stopping", "reports", "plots", "scenes"];

/// The first tree node that needs input, for a case just made or opened: the first red node in
/// tree order, else the first yellow one, else the part when it is not loaded yet, else
/// [`home`].
pub fn first_input(case: &Case, has_part: bool) -> NodeId {
    let issues = case.issues();
    let rank = |i: &CaseIssue| ORDER.iter().position(|f| i.node.segments().next() == Some(*f)).unwrap_or(ORDER.len());
    for sev in [Severity::Error, Severity::Warning] {
        let mut v: Vec<&CaseIssue> = issues.iter().filter(|i| i.severity == sev).collect();
        v.sort_by_key(|i| rank(i));
        if let Some(n) = v.into_iter().find_map(|i| node_of(case, &i.node.0)) {
            return n;
        }
    }
    if !has_part {
        return part_node(case);
    }
    home(case)
}

/// Search entries for the command palette: (node, folder, extra words it is found by).
pub fn palette_nodes(case: &Case) -> Vec<(NodeId, &'static str, String)> {
    let s = &case.setup;
    outline(s)
        .into_iter()
        .map(|(n, folder)| {
            let word = n.word(s);
            let mut keys = word.to_lowercase();
            if let Some(t) = fluidcraft_api::glossary::lookup(word) {
                keys = format!("{keys} {} {} {}", t.also.join(" "), t.star_ccm, t.fluent).to_lowercase();
            }
            if let SetupNode::Boundary(r, b) = &n {
                if let Some(b) = boundary(s, r, b) {
                    keys.push(' ');
                    keys.push_str(&boundary_type(b).label.to_lowercase());
                }
            }
            (NodeId::Setup(n), folder, keys)
        })
        .collect()
}

// ------------------------------------------------------------------ drawing

struct Cx<'a, 'b> {
    case: &'a Case,
    st: &'a mut TreeState<'b>,
    out: &'a mut Vec<Command>,
}

/// The tree path of the folder drawn with id `salt`, for its menu.
fn folder_path(salt: &str) -> String {
    match salt.split_once('/') {
        Some(("boundaries", r)) => format!("regions/{r}/boundaries"),
        Some(("zones", r)) => format!("regions/{r}/zones"),
        Some(("joins", r)) => format!("regions/{r}/joins"),
        _ => match salt {
            "continua" => "physics",
            "parts" => "geometry",
            s => s,
        }
        .to_string(),
    }
}

/// A folder, coloured by the worst problem under the tree paths in `status`. Its menu is the
/// one every folder has (New, Paste, What is this?: see [`crate::nodeactions`]), with what
/// `menu` draws of its own.
fn folder<'a, 'b>(
    ui: &mut egui::Ui,
    cx: &mut Cx<'a, 'b>,
    salt: &str,
    status: &[&str],
    title: &str,
    body: impl FnOnce(&mut egui::Ui, &mut Cx<'a, 'b>),
    mut menu: impl FnMut(&mut egui::Ui, Slot, &mut Vec<Command>),
) {
    // the filter shows a folder that holds what it keeps
    if cx.st.filtering() && !status.iter().any(|p| cx.st.covers(p)) {
        return;
    }
    let mut t = RichText::new(title).strong();
    match status.iter().map(|p| status_of(cx.st.issues, p)).max().unwrap_or(Severity::Info) {
        Severity::Info => {}
        s => t = t.color(status_color(s)),
    }
    let r = cx.st.header(egui::CollapsingHeader::new(t).default_open(true), salt).show(ui, |ui| body(ui, cx));
    let (case, st, path) = (cx.case, crate::tree::state(cx.st), folder_path(salt));
    cx.st.header_drawn(&path, r.header_response.id);
    crate::dragdrop::target(&r.header_response, &path);
    // a double-click shows its objects in one table (a region's boundaries)
    if r.header_response.double_clicked() && fluidcraft_api::foldertable::has_table(case, &path) {
        cx.out.push(Command::Open(NodeId::Table(path.clone())));
    }
    if !cx.st.filtering() {
        crate::folds::seen(&salt, r.body_response.is_some());
    }
    // the folder of far-field noise, once it is on, offers what its node does
    let own = (path == "acoustics" && case.setup.acoustics.is_some()).then_some(NodeId::Setup(SetupNode::Acoustics));
    r.header_response.context_menu(|ui| {
        match &own {
            Some(n) => crate::nodeactions::menu(ui, case, n, st, cx.out, &mut menu),
            None => crate::nodeactions::folder_menu(ui, case, &path, st, cx.out, &mut menu),
        }
        crate::tree::fold_items(ui, cx.out);
    });
}

/// A node with children: the header is the node itself (click to select it, right-click for its
/// menu) and the triangle shows its children.
fn branch<'a, 'b>(
    ui: &mut egui::Ui,
    cx: &mut Cx<'a, 'b>,
    node: SetupNode,
    text: impl Into<RichText>,
    word: &str,
    children: impl FnOnce(&mut egui::Ui, &mut Cx<'a, 'b>),
    mut menu: impl FnMut(&mut egui::Ui, Slot, &mut Vec<Command>),
) {
    let path = node.path();
    let n = NodeId::Setup(node);
    if !cx.st.shows(&n) {
        return;
    }
    // with the filter on, open at first under an id of its own (see TreeState::header)
    let id = if cx.st.filtering() { ui.make_persistent_id(("setup node", &path, "filtered")) } else { ui.make_persistent_id(("setup node", &path)) };
    let mut resp = None;
    let state = egui::collapsing_header::CollapsingState::load_with_default_open(ui.ctx(), id, true);
    let open = state.is_open();
    state.show_header(ui, |ui| resp = leaf_with(ui, n.clone(), text.into(), Some(word), cx.st, cx.out)).body(|ui| children(ui, cx));
    cx.st.header_drawn(&path, id);
    cx.st.folds(&n, &path, open);
    if let Some(r) = resp {
        let (case, st) = (cx.case, crate::tree::state(cx.st));
        r.context_menu(|ui| crate::nodeactions::menu(ui, case, &n, st, cx.out, &mut menu));
    }
}

/// A node without children.
fn node(ui: &mut egui::Ui, cx: &mut Cx, node: SetupNode, text: impl Into<RichText>, word: &str, mut menu: impl FnMut(&mut egui::Ui, Slot, &mut Vec<Command>)) {
    let n = NodeId::Setup(node);
    if !cx.st.shows(&n) {
        return;
    }
    // indent like a branch's header, so leaves line up with nodes that have children
    ui.horizontal(|ui| {
        ui.add_space(ui.spacing().indent);
        if let Some(r) = leaf_with(ui, n.clone(), text.into(), Some(word), cx.st, cx.out) {
            let (case, st) = (cx.case, crate::tree::state(cx.st));
            r.context_menu(|ui| crate::nodeactions::menu(ui, case, &n, st, cx.out, &mut menu));
        }
    });
}

/// A menu whose own part is a note (none when empty), after the node's items.
fn note(text: &str) -> impl FnMut(&mut egui::Ui, Slot, &mut Vec<Command>) + '_ {
    move |ui, slot, _| {
        if matches!(slot, Slot::Extra) && !text.is_empty() {
            ui.weak(text);
        }
    }
}

/// A menu entry that runs a command.
fn exec(ui: &mut egui::Ui, text: &str, id: &str, params: Value, out: &mut Vec<Command>) {
    crate::tree::item(ui, text, Command::Exec(id.into(), params), out);
}

/// `setup.delete` of an object (the tree and the keys take the Delete of the node's menu).
#[cfg(test)]
pub fn delete_command(s: &Setup, n: &SetupNode) -> Option<Command> {
    if let Some(c) = noise::delete_command(s, n) {
        return Some(c);
    }
    let (kind, name, region) = n.object(s)?;
    let mut p = json!({"kind": kind, "name": name});
    if let Some(r) = region {
        p["region"] = json!(r);
    }
    Some(Command::Exec("setup.delete".into(), p))
}

/// `setup.rename` of an object.
pub fn rename_command(s: &Setup, n: &SetupNode, new_name: &str) -> Option<Command> {
    let (kind, name, region) = n.object(s)?;
    let mut p = json!({"kind": kind, "name": name, "new_name": new_name});
    if let Some(r) = region {
        p["region"] = json!(r);
    }
    Some(Command::Exec("setup.rename".into(), p))
}

/// The boundaries of region `r`: each with its type, and a menu to change the type, split it
/// into one boundary per surface, combine it with another, rename, duplicate or delete it
/// (STAR-CCM+: the boundary's Type, Split by Surface, Combine).
fn boundary_folder<'a, 'b>(ui: &mut egui::Ui, cx: &mut Cx<'a, 'b>, s: &Setup, r: &Region) {
    let rn = r.name.clone();
    // coloured by its boundaries only, not by the rest of the region
    let paths: Vec<String> = r.boundaries.iter().map(|b| SetupNode::Boundary(rn.clone(), b.name.clone()).path()).collect();
    let paths: Vec<&str> = paths.iter().map(String::as_str).collect();
    let new = |ui: &mut egui::Ui, out: &mut Vec<Command>| new_boundary_menu(ui, s, &r.name, out);
    folder(
        ui,
        cx,
        &format!("boundaries/{rn}"),
        &paths,
        "Boundaries",
        |ui, cx| {
            let folder = format!("regions/{rn}/boundaries");
            let entries = fluidcraft_api::groups::entries(cx.case, &folder);
            let case = cx.case;
            crate::groupui::grouped(ui, case, cx.st, cx.out, &folder, &entries, &|b| NodeId::Setup(SetupNode::Boundary(rn.clone(), b.to_string())), &mut |ui, st, out, name| {
                let Some(b) = r.boundaries.by_name(name) else { return };
                let mut cx = Cx { case, st, out };
                let cx = &mut cx;
                let bn = SetupNode::Boundary(rn.clone(), b.name.clone());
                let t = boundary_type(b);
                // one the mesh in use does not have, such as a side of the wind tunnel on an
                // imported mesh, does nothing now
                let text =
                    if case.on_mesh(b) { RichText::new(format!("{}  ({})", b.name, t.word.to_lowercase())) } else { RichText::new(format!("{}  (not used)", b.name)).weak() };
                if b.damping.is_some() {
                    let damping = SetupNode::Damping(rn.clone(), b.name.clone());
                    branch(ui, cx, bn, text, t.word, |ui, cx| node(ui, cx, damping, "Wave damping", "Wave damping", none), new_menu(new));
                } else {
                    node(ui, cx, bn, text, t.word, new_menu(new));
                }
            });
            if r.boundaries.is_empty() {
                ui.weak("  (none: every surface is a wall)");
            }
        },
        new_menu(new),
    );
}

/// "New boundary" entries for each type.
fn new_boundary_menu(ui: &mut egui::Ui, s: &Setup, region: &str, out: &mut Vec<Command>) {
    for t in BOUNDARY_TYPES.iter().filter(|t| t.key != "other") {
        if let Some(mut b) = kind_json(t.key, s, region) {
            b["name"] = json!(t.word);
            b["surfaces"] = json!([]);
            exec(ui, t.label, "boundary.add", json!({"region": region, "boundary": b}), out);
        }
    }
}

/// The "New zone" menu of a region: a porous medium, a propeller disk or a rotating frame, at
/// the origin and a metre across, to be placed in its properties; or a tree, a hedge or a forest
/// in front of the parts ([`plant`]).
fn new_zone_menu(ui: &mut egui::Ui, case: &Case, region: &str, out: &mut Vec<Command>) {
    let none = Default::default();
    let zones = case.setup.regions.by_name(region).map_or(&none, |r| &r.zones);
    let taken: Vec<String> = zones.iter().map(|z| z.name.clone()).collect();
    let parts = part_box(case);
    for (label, mut z) in new_zones([0.0; 3], 1.0) {
        if let (Some(b), "vegetation") = (parts, z["model"]["type"].as_str().unwrap_or_default()) {
            plant(&mut z, b, &zones.0);
        }
        let base = z["name"].as_str().unwrap_or("Zone").to_string();
        let mut name = base.clone();
        let mut n = 2;
        while taken.contains(&name) {
            name = format!("{base} {n}");
            n += 1;
        }
        z["name"] = json!(name);
        exec(ui, label, "zone.add", json!({"region": region, "zone": z}), out);
    }
}

/// The box of the parts the fluid flows around, m. Their triangles are read once and remembered.
fn part_box(case: &Case) -> Option<([f64; 3], [f64; 3])> {
    if case.fluid_inside() {
        return None;
    }
    let plain = case.plain_part();
    let g = fluidcraft::reference::part_geometry(&case.in_lab().tunnel_opts(), plain.as_ref().map(|(n, s)| (n.as_str(), s.as_slice()))).ok()?;
    Some((g.lo, g.hi))
}

/// Puts the plants of the new zone `z`, a template that stands at the origin, on the ground in
/// front of parts whose box is from `lo` to `hi`, half their own height away from them. Where
/// plants of `zones` stand already they go beside them, so that one click after another makes a
/// row across a wind along X.
fn plant(z: &mut Value, (lo, hi): ([f64; 3], [f64; 3]), zones: &[PhysicsZone]) {
    let Ok(mut shape) = serde_json::from_value::<ZoneShape>(z["shape"].clone()) else { return };
    let (a, b) = shape.bounds();
    let tenth = |v: f64| (v * 10.0).round() / 10.0;
    let (x, y) = (tenth(lo[0] - 0.5 * b[2] - b[0]), tenth(0.5 * (lo[1] + hi[1])));
    // a hedge goes on where the last one ends; crowns get a third of their width between them
    let step = (b[1] - a[1]) * if matches!(shape, ZoneShape::Box { .. } | ZoneShape::TurnedBox { .. }) { 1.0 } else { 4.0 / 3.0 };
    let at = |i: usize| [x, y + i.div_ceil(2) as f64 * if i % 2 == 0 { -step } else { step }, lo[2]];
    let taken = |d: [f64; 3]| {
        zones.iter().any(|o| {
            let (p, q) = o.shape.bounds();
            (0..3).all(|k| a[k] + d[k] < q[k] - 1e-6 && b[k] + d[k] > p[k] + 1e-6)
        })
    };
    // the middle first, then one place to each side, then two
    let d = (0..200).map(at).find(|d| !taken(*d)).unwrap_or(at(0));
    let moved = |c: [f64; 3]| [0, 1, 2].map(|k| c[k] + d[k]);
    match &mut shape {
        ZoneShape::Sphere { centre, .. } | ZoneShape::Cylinder { centre, .. } | ZoneShape::TurnedBox { centre, .. } => *centre = moved(*centre),
        ZoneShape::Box { min, max } => (*min, *max) = (moved(*min), moved(*max)),
    }
    z["shape"] = json!(shape);
}

/// The "New periodic pair or interface" menu of a region: a translational pair, a rotational
/// one about z, a mesh interface or a mixing plane, with their surfaces to pick in their
/// properties.
fn new_join_menu(ui: &mut egui::Ui, region: &str, out: &mut Vec<Command>) {
    let pair = |transform: Value| json!({"region": region, "pair": {"name": "Periodic pair", "side_a": [], "side_b": [], "transform": transform}});
    exec(ui, "Periodic pair, shifted (translation)", "periodic.add", pair(json!({"type": "translation"})), out);
    exec(ui, "Periodic pair, turned about z (rotation)", "periodic.add", pair(json!({"type": "rotation", "axis": [0.0, 0.0, 1.0]})), out);
    exec(ui, "Mesh interface (faces that do not match)", "interface.add", json!({"region": region, "interface": {"name": "Mesh interface", "side_a": [], "side_b": []}}), out);
    let mixing = json!({"name": "Mixing plane", "side_a": [], "side_b": [], "kind": {"type": "mixing_plane"}});
    exec(ui, "Mixing plane (between blade rows, steady)", "interface.add", json!({"region": region, "interface": mixing}), out);
}

/// How a periodic pair shows in the tree: its name, its kind and what drives it.
fn pair_text(p: &fluidcraft_case::periodic::PeriodicPair) -> String {
    use fluidcraft_case::periodic::FlowDrive;
    let how = if p.is_rotational() { "rotational" } else { "translational" };
    match p.drive {
        Some(FlowDrive::PressureDrop { per_metre }) => format!("{}  ({how}, drop {} Pa/m)", p.name, crate::setupprops::show_in(per_metre, "")),
        Some(d) => format!("{}  ({how}, holds {} {})", p.name, crate::setupprops::show_in(d.value().0, ""), d.value().1),
        None => format!("{}  ({how})", p.name),
    }
}

/// What a solid is, for its tree node: "inside of Chip, copper", "thin wall, 2 mm steel".
pub fn solid_text(x: &fluidcraft_case::solid::Solid) -> String {
    let m = x.material.to_lowercase();
    match &x.shape {
        fluidcraft_case::solid::SolidShape::Part { part } => format!("inside of {part}, {m}"),
        fluidcraft_case::solid::SolidShape::ThinWall { thickness, .. } => format!("thin wall, {} mm {m}", short(thickness * 1e3)),
    }
}

/// The solids to add (menu text, `solid.add` parameters): the inside of each part that is not
/// a solid yet, and a 2 mm steel thin wall on the first no-slip wall surface no solid has.
pub fn new_solids(s: &Setup) -> Vec<(String, Value)> {
    use fluidcraft_case::setup::BoundaryKind;
    let mut v: Vec<(String, Value)> = s.parts.iter().filter_map(|p| Some((format!("Inside of {}", p.name), solid_for_part(s, &p.name)?))).collect();
    let covered: Vec<String> = fluidcraft_case::solid::interface_surfaces(s).into_iter().map(|(_, f)| f).collect();
    let wall = s
        .regions
        .iter()
        .flat_map(|r| r.boundaries.iter())
        .filter(|b| matches!(b.kind, BoundaryKind::Wall { slip: false }))
        .flat_map(|b| b.surfaces.iter())
        .find(|f| !covered.contains(f));
    let surfaces: Vec<&String> = wall.into_iter().collect();
    let name = s.solids.unique_name("Thin wall");
    v.push((
        "Thin wall".into(),
        json!({"solid": {"name": name, "shape": {"type": "thin_wall", "surfaces": surfaces, "thickness": 0.002, "outside": {"type": "adiabatic"}}, "material": "Steel"}}),
    ));
    v
}

/// The kinds of structure an FSI coupling can have: (model, menu entry).
pub const FSI_MODELS: [(&str, &str); 5] = [
    ("beam", "Beam (flag, fin, cantilever)"),
    ("solid", "Solid (finite elements, large deflection)"),
    ("spring_mount", "Spring-mounted body (vortex-induced vibration)"),
    ("modal", "Modal model (modes of a beam or from a mode file)"),
    ("external", "External structural solver"),
];

/// A structure of kind `model` to start from: a steel strip 1 m long along x, 0.1 m wide and
/// 0.01 m thick, bending in y (a beam, or the modes of one); a 1 kg body on a 100 N/m spring
/// across the flow (y); an external solver that connects to FluidCraft at port 50211.
pub fn new_structure(model: &str) -> Option<Structure> {
    let (w, h) = (0.1, 0.01);
    let beam = BeamSpec {
        root: [0.0; 3],
        tip: [1.0, 0.0, 0.0],
        normal: [0.0, 1.0, 0.0],
        support: BeamSupport::Cantilever,
        elements: 20,
        youngs_modulus: 2.0e11,
        poisson_ratio: 0.3,
        density: 7850.0,
        area: w * h,
        second_moment: [w * h * h * h / 12.0, h * w * w * w / 12.0],
        torsion_constant: None,
        damping_ratio: 0.0,
    };
    Some(match model {
        "beam" => Structure::Beam(beam),
        // a flap 0.35 m long, 0.02 m thick and 0.05 m wide, clamped at x min: rubber-like (E = 1.4 MPa)
        "solid" => Structure::Solid(fluidcraft_case::fsi_solid::SolidSpec::new([0.0; 3], [0.35, 0.02, 0.05], [14, 2, 2], 1000.0, 1.4e6, 0.4)),
        "modal" => Structure::Modal(ModalSpec { file: None, beam: Some(beam), modes: 6, damping_ratio: 0.0 }),
        "spring_mount" => Structure::SpringMount(MountSpec { mass: 1.0, free: [false, true, false], stiffness: [0.0, 100.0, 0.0], damping: [0.0; 3] }),
        "external" => Structure::External(ExternalSpec { transport: Transport::Listen { address: "127.0.0.1:50211".into() }, timeout: 600.0 }),
        _ => return None,
    })
}

/// A new FSI coupling of a structure of kind `model` (see [`FSI_MODELS`]), on the surfaces of
/// the parts that no body and no other coupling has.
pub fn new_fsi(s: &Setup, model: &str) -> Option<Value> {
    let taken: Vec<&String> = s.bodies.iter().flat_map(|b| b.surfaces.iter()).chain(s.fsi.iter().flat_map(|c| c.surfaces.iter())).collect();
    let surfaces: Vec<String> = s.surfaces().into_iter().filter(|x| !x.starts_with("domain/") && !taken.contains(&x)).collect();
    let mut name = "Structure".to_string();
    for i in 2.. {
        if s.fsi.find(&name).is_none() {
            break;
        }
        name = format!("Structure {i}");
    }
    serde_json::to_value(FsiCoupling::new(&name, surfaces, new_structure(model)?)).ok()
}

/// "New FSI coupling" entries, one for each kind of structure.
pub(crate) fn new_fsi_menu(ui: &mut egui::Ui, s: &Setup, out: &mut Vec<Command>) {
    for (model, text) in FSI_MODELS {
        if let Some(c) = new_fsi(s, model) {
            exec(ui, text, "fsi.add", json!({ "fsi": c }), out);
        }
    }
}

/// The structure of an FSI coupling in a few words, for its tree node.
fn structure_word(st: &Structure) -> &'static str {
    match st {
        Structure::Beam(_) => "beam",
        Structure::Modal(_) => "modal model",
        Structure::SpringMount(_) => "spring-mounted body",
        Structure::External(_) => "external solver",
        Structure::Solid(_) => "solid (finite elements)",
    }
}

/// The Materials, Physics and Regions folders of the setup, in the setup tree and in the wind
/// tunnel's: the tunnel's fluid, physics and region are setup objects there too, with the same
/// nodes, menus and panels.
pub fn setup_folders(ui: &mut egui::Ui, case: &Case, st: &mut TreeState, out: &mut Vec<Command>) {
    setup_folders_in(ui, &mut Cx { case, st, out }, case);
}

/// "New physics": one fluid, or water and air with a free surface.
fn new_physics_menu(ui: &mut egui::Ui, out: &mut Vec<Command>) {
    let air = json!({"name": "Air flow", "phases": {"type": "single", "material": "Air"}, "time": "steady", "turbulence": "k_omega_sst", "gravity": null, "initial": {"type": "uniform", "velocity": [0.0, 0.0, 0.0]}});
    let sea = json!({"name": "Water and air", "phases": {"type": "free_surface", "liquid": "Water", "gas": "Air"}, "time": "transient", "turbulence": "k_omega_sst", "gravity": fluidcraft_case::setup::STANDARD_GRAVITY, "initial": {"type": "calm_water", "level": 0.0}});
    exec(ui, "One fluid (air)", "physics.add", json!({"physics": air}), out);
    exec(ui, "Free surface (water and air)", "physics.add", json!({"physics": sea}), out);
}

fn setup_folders_in(ui: &mut egui::Ui, cx: &mut Cx, case: &Case) {
    let s = &case.setup;
    folder(
        ui,
        cx,
        "materials",
        &["materials"],
        "Materials",
        |ui, cx| {
            for (m, builtin) in materials(s) {
                let text = if builtin { format!("{m}  (built-in)") } else { m.clone() };
                let about = if builtin { "A built-in material: change a value and the case gets its own copy." } else { "" };
                node(ui, cx, SetupNode::Material(m), text, "Material", note(about));
            }
        },
        crate::nodeactions::none,
    );

    folder(
        ui,
        cx,
        "continua",
        &["physics"],
        "Physics",
        |ui, cx| {
            for c in s.physics.iter() {
                // the models it runs: waves are a free surface's, so one fluid has none to show
                let fits = |m: &Model| (*m != Model::Waves || c.free_surface() || c.waves.is_some()) && (*m != Model::Film || !c.free_surface() || c.film.is_some());
                // a model that is off stays out of the tree (as in STAR-CCM+'s Models folder),
                // unless it is selected, has a problem or the filter looks for it; "+ Turn on a
                // model" lists them
                let name = c.name.clone();
                let keep = |m: Model| {
                    let n = NodeId::Setup(SetupNode::Model(name.clone(), m));
                    model_on(c, m) || cx.st.selected == &n || cx.st.filtering() || !issues_at(cx.st.issues, &SetupNode::Model(name.clone(), m)).is_empty()
                };
                let (models, off): (Vec<Model>, Vec<Model>) = Model::ALL.into_iter().filter(fits).partition(|m| keep(*m));
                let models: Vec<(Model, String)> = models.into_iter().map(|m| (m, model_row(case, c, m))).collect();
                branch(
                    ui,
                    cx,
                    SetupNode::Physics(c.name.clone()),
                    c.name.clone(),
                    "Physics",
                    |ui, cx| {
                        for (m, text) in models {
                            node(ui, cx, SetupNode::Model(name.clone(), m), text, m.label(), note("Change it in the properties below."));
                        }
                        turn_on_menu(ui, cx, &name, &off);
                    },
                    new_menu(new_physics_menu),
                );
            }
            if s.physics.is_empty() {
                ui.weak("  (none: right-click Physics to add one)");
            }
        },
        new_menu(new_physics_menu),
    );

    folder(
        ui,
        cx,
        "regions",
        &["regions"],
        "Regions",
        |ui, cx| {
            for r in s.regions.iter() {
                let rn = r.name.clone();
                let new_boundary = |ui: &mut egui::Ui, out: &mut Vec<Command>| new_boundary_menu(ui, s, &r.name, out);
                let new_zone = |ui: &mut egui::Ui, out: &mut Vec<Command>| new_zone_menu(ui, case, &r.name, out);
                let new_join = |ui: &mut egui::Ui, out: &mut Vec<Command>| new_join_menu(ui, &r.name, out);
                branch(
                    ui,
                    cx,
                    SetupNode::Region(r.name.clone()),
                    r.name.clone(),
                    "Region",
                    |ui, cx| {
                        boundary_folder(ui, cx, s, r);
                        let paths: Vec<String> = r.zones.iter().map(|z| SetupNode::Zone(rn.clone(), z.name.clone()).path()).collect();
                        let paths: Vec<&str> = paths.iter().map(String::as_str).collect();
                        if !r.zones.is_empty() {
                        folder(
                            ui,
                            cx,
                            &format!("zones/{rn}"),
                            &paths,
                            "Physics zones",
                            |ui, cx| {
                                for z in r.zones.iter() {
                                    let text = format!("{}  ({})", z.name, z.model.label().to_lowercase());
                                    node(ui, cx, SetupNode::Zone(rn.clone(), z.name.clone()), text, "Physics zone", new_menu(new_zone));
                                }
                                if r.zones.is_empty() {
                                    ui.weak("  (none: right-click to add a porous medium, propeller disk, rotating frame or tree)");
                                }
                            },
                            new_menu(new_zone),
                        );
                        }
                        let paths: Vec<String> = r
                            .periodic
                            .iter()
                            .map(|x| SetupNode::Periodic(rn.clone(), x.name.clone()).path())
                            .chain(r.interfaces.iter().map(|x| SetupNode::Interface(rn.clone(), x.name.clone()).path()))
                            .collect();
                        let paths: Vec<&str> = paths.iter().map(String::as_str).collect();
                        if !(r.periodic.is_empty() && r.interfaces.is_empty()) {
                        folder(
                            ui,
                            cx,
                            &format!("joins/{rn}"),
                            &paths,
                            "Periodic pairs and interfaces",
                            |ui, cx| {
                                for x in r.periodic.iter() {
                                    node(ui, cx, SetupNode::Periodic(rn.clone(), x.name.clone()), pair_text(x), "Periodic pair", new_menu(new_join));
                                }
                                for x in r.interfaces.iter() {
                                    let xn = SetupNode::Interface(rn.clone(), x.name.clone());
                                    let (kind, term) = if x.is_glued() { ("interface", "Mesh interface") } else { ("mixing plane", "Mixing plane") };
                                    node(ui, cx, xn, format!("{}  ({kind})", x.name), term, new_menu(new_join));
                                }
                                if r.periodic.is_empty() && r.interfaces.is_empty() {
                                    ui.weak("  (none: right-click to join two surfaces as a periodic pair or a mesh interface)");
                                }
                            },
                            new_menu(new_join),
                        );
                        }
                        if r.sea_mesh.is_some() {
                            let about = "How big the sea is and where its cells are fine; every size is automatic and can be set.";
                            node(ui, cx, SetupNode::SeaMesh(rn.clone()), "Sea mesh plan", "Sea mesh plan", note(about));
                        }
                    },
                    new_menu(new_boundary),
                );
            }
        },
        none,
    );
}

/// The setup's folders: Geometry, Materials, Physics, Regions, Solids, Bodies, Panels,
/// Frames, FSI.
pub fn folders(ui: &mut egui::Ui, case: &Case, st: &mut TreeState, out: &mut Vec<Command>) {
    let s = &case.setup;
    let busy = st.busy;
    let cx = &mut Cx { case, st, out };

    folder(
        ui,
        cx,
        "geometry",
        &["geometry"],
        "Geometry",
        |ui, cx| {
            folder(
                ui,
                cx,
                "parts",
                &["geometry"],
                "Parts",
                |ui, cx| {
                    // a wind tunnel made of parts: the tunnel's parts, as in the wind tunnel's tree
                    if !case.tunnel.parts.is_empty() {
                        crate::tree::tunnel_part_leaves(ui, case, cx.st, cx.out);
                        return;
                    }
                    for p in s.parts.iter() {
                        let surfaces = p.surfaces.clone();
                        branch(
                            ui,
                            cx,
                            SetupNode::Part(p.name.clone()),
                            p.name.clone(),
                            "Part",
                            |ui, _| {
                                for x in &surfaces {
                                    // dragged onto a boundary, the boundary takes it (crate::dragdrop)
                                    let r = ui.add(egui::Label::new(RichText::new(format!("     {x}")).weak()).sense(egui::Sense::drag()));
                                    crate::dragdrop::surface(&r, &p.name, x);
                                    r.on_hover_text("A surface of the part; boundaries and bodies name it part/surface. Drag it onto a boundary to put it there.");
                                }
                            },
                            none,
                        );
                    }
                    if s.parts.is_empty() {
                        ui.weak("  (none: right-click Parts, then Import part…)");
                    }
                },
                |ui, slot, out| crate::tree::geometry_menu(ui, case, busy, slot, out),
            );
        },
        |ui, slot, out| crate::tree::geometry_menu(ui, case, busy, slot, out),
    );

    setup_folders_in(ui, cx, case);

    let new_solid = |ui: &mut egui::Ui, out: &mut Vec<Command>| {
        for (text, p) in new_solids(s) {
            exec(ui, &text, "solid.add", p, out);
        }
    };
    // folders nobody uses yet stay out of the tree; "Add to the set-up" (add_menu) makes them
    if !s.solids.is_empty() {
    folder(
        ui,
        cx,
        "solids",
        &["solids"],
        "Solids",
        |ui, cx| {
            for x in s.solids.iter() {
                let text = format!("{}  ({})", x.name, solid_text(x));
                node(ui, cx, SetupNode::Solid(x.name.clone()), text, "Solid", new_menu(new_solid));
            }
            if s.solids.is_empty() {
                ui.weak("  (none: right-click Solids to make a part conduct heat)");
            }
        },
        new_menu(new_solid),
    );
    }

    if !s.bodies.is_empty() {
    folder(
        ui,
        cx,
        "bodies",
        &["bodies"],
        "Bodies",
        |ui, cx| {
            for b in s.bodies.iter() {
                let n = SetupNode::Body(b.name.clone());
                let text = format!("{}  ({})", b.name, if b.free() { "free to move" } else { "fixed" });
                let lines = b.mooring.len();
                if b.launch.is_some() || lines > 0 {
                    let (launch, mooring) = (SetupNode::Launch(b.name.clone()), SetupNode::Mooring(b.name.clone()));
                    let has_launch = b.launch.is_some();
                    let about = "The slide along the ramp and the fall, before the CFD starts.";
                    branch(
                        ui,
                        cx,
                        n,
                        text,
                        "Body",
                        |ui, cx| {
                            if has_launch {
                                node(ui, cx, launch, "Launch", "Launch", note(about));
                            }
                            if lines > 0 {
                                node(ui, cx, mooring, format!("Mooring lines  ({lines})"), "Mooring line", none);
                            }
                        },
                        none,
                    );
                } else {
                    node(ui, cx, n, text, "Body", none);
                }
            }
            if s.bodies.is_empty() {
                ui.weak("  (none: right-click Bodies to add one)");
            }
        },
        none,
    );
    }

    let simple = |cx: &mut Cx, ui: &mut egui::Ui, salt: &str, title: &str, word: &'static str, names: Vec<String>, make: &dyn Fn(&str) -> SetupNode, empty: &str| {
        folder(
            ui,
            cx,
            salt,
            &[salt],
            title,
            |ui, cx| {
                for x in &names {
                    node(ui, cx, make(x), x.clone(), word, none);
                }
                if names.is_empty() {
                    ui.weak(format!("  ({empty})"));
                }
            },
            none,
        );
    };
    let names = |v: Vec<String>| v;
    if !s.panels.is_empty() {
    simple(cx, ui, "panels", "Panels", "Hull panels", names(s.panels.iter().map(|x| x.name.clone()).collect()), &|x| SetupNode::Panels(x.into()), "none: right-click Panels to add a grid");
    }
    if !s.frames.is_empty() {
    simple(cx, ui, "frames", "Frames", "Frame", names(s.frames.iter().map(|x| x.name.clone()).collect()), &|x| SetupNode::Frame(x.into()), "none: right-click Frames to add one");
    }

    let new_fsi = |ui: &mut egui::Ui, out: &mut Vec<Command>| new_fsi_menu(ui, s, out);
    if !s.fsi.is_empty() {
    folder(
        ui,
        cx,
        "fsi",
        &["fsi"],
        "FSI",
        |ui, cx| {
            for c in s.fsi.iter() {
                let text = format!("{}  ({})", c.name, structure_word(&c.structure));
                node(ui, cx, SetupNode::Fsi(c.name.clone()), text, "FSI coupling", new_menu(new_fsi));
            }
            if s.fsi.is_empty() {
                ui.weak("  (none: right-click FSI to couple a structure to the flow)");
            }
        },
        new_menu(new_fsi),
    );
    }
    // particle injectors, once a physics has particles or there are some
    if !s.injectors.is_empty() || s.physics.iter().any(|c| c.particles.is_some()) {
        let names = names(s.injectors.iter().map(|x| x.name.clone()).collect());
        simple(cx, ui, "injectors", "Injectors", "Injector", names, &|x| SetupNode::Injector(x.into()), "none: right-click Injectors to add one");
    }
}

/// Why `case`'s solver takes no physics zones, or None when it does.
fn no_zones(case: &Case) -> Option<&'static str> {
    use fluidcraft::case::SolverMethod as M;
    match case.solver.method {
        M::FvDensity { .. } => Some("The density-based solver leaves trees, fans, porous media and other physics zones out. Pick the pressure-based finite-volume solver under Solvers first."),
        _ => None,
    }
}

/// "Add to the set-up": the folders the tree leaves out while they are empty (solids, bodies,
/// hull panels, frames, FSI couplings, far-field noise, a region's physics zones), each with its
/// New menu, so a case shows only what it uses and the rest is one click away. What the solver
/// leaves out is greyed, with the reason.
pub fn add_menu(ui: &mut egui::Ui, case: &Case, st: &mut TreeState, out: &mut Vec<Command>) {
    if st.filtering() {
        return;
    }
    let s = &case.setup;
    let setup = is_setup_case(case);
    let state = crate::nodeactions::state(st.busy, !s.parts.is_empty());
    let mut kinds: Vec<(&str, &str)> = vec![];
    if setup {
        for (empty, title, path) in [
            (s.solids.is_empty(), "Solids", "solids"),
            (s.bodies.is_empty(), "Bodies", "bodies"),
            (s.panels.is_empty(), "Panels", "panels"),
            (s.frames.is_empty(), "Frames", "frames"),
            (s.fsi.is_empty(), "FSI couplings", "fsi"),
        ] {
            if empty {
                kinds.push((title, path));
            }
        }
    }
    if s.acoustics.is_none() {
        kinds.push(("Far-field noise", "acoustics"));
    }
    let mut owned: Vec<(String, String)> = vec![];
    for r in s.regions.iter() {
        // a wind tunnel has them too: trees round a house, a filter, a fan
        if r.zones.is_empty() {
            owned.push((format!("Physics zones in {}", r.name), format!("regions/{}/zones", r.name)));
        }
        if setup && r.periodic.is_empty() && r.interfaces.is_empty() {
            owned.push((format!("Periodic pairs and interfaces in {}", r.name), format!("regions/{}/joins", r.name)));
        }
    }
    if case.monitors.iter().next().is_none() {
        owned.push(("Plots".into(), "plots".into()));
    }
    if case.field_functions.is_empty() {
        owned.push(("Field functions".into(), "field_functions".into()));
    }
    if case.derived_parts.is_empty() {
        owned.push(("Derived parts".into(), "derived_parts".into()));
    }
    if case.parameters.is_empty() {
        owned.push(("Parameters".into(), "parameters".into()));
    }
    if case.tables.is_empty() {
        owned.push(("Tables".into(), "tables".into()));
    }
    if kinds.is_empty() && owned.is_empty() {
        return;
    }
    ui.add_space(4.0);
    ui.menu_button("+ Add to the set-up", |ui| {
        ui.weak("Folders that are not in the tree until you use them.");
        for (title, path) in kinds {
            ui.menu_button(title, |ui| match path {
                "solids" => {
                    let mut m = new_menu(|ui, out| {
                        for (text, p) in new_solids(s) {
                            exec(ui, &text, "solid.add", p, out);
                        }
                    });
                    crate::nodeactions::folder_menu(ui, case, path, state, out, &mut m)
                }
                "fsi" => {
                    let mut m = new_menu(|ui, out| new_fsi_menu(ui, s, out));
                    crate::nodeactions::folder_menu(ui, case, path, state, out, &mut m)
                }
                "acoustics" => crate::nodeactions::folder_menu(ui, case, path, state, out, &mut noise::menus_for_add()),
                _ => crate::nodeactions::folder_menu(ui, case, path, state, out, &mut none),
            });
        }
        for (title, path) in &owned {
            let why = no_zones(case).filter(|_| path.ends_with("/zones"));
            if let Some(why) = why {
                ui.add_enabled(false, egui::Button::new(title)).on_disabled_hover_text(why);
                continue;
            }
            ui.menu_button(title, |ui| {
                // a region's zones and joins have choices of their own, drawn by the folder
                let region = path.split('/').nth(1).unwrap_or_default().to_string();
                let mut m = |ui: &mut egui::Ui, slot: Slot, out: &mut Vec<Command>| {
                    if let Slot::Menu(_) = slot {
                        if path.ends_with("/zones") {
                            new_zone_menu(ui, case, &region, out);
                        } else if path.ends_with("/joins") {
                            new_join_menu(ui, &region, out);
                        }
                    }
                };
                crate::nodeactions::folder_menu(ui, case, path, state, out, &mut m)
            });
        }
    });
}

/// What a physics model is set to, for its tree node: "Time model: transient".
/// Whether a physics runs model `m`: the models every physics has (phases, time, turbulence,
/// gravity, initial conditions, a free surface's waves) always, the others when they are on.
pub fn model_on(c: &fluidcraft_case::setup::Continuum, m: Model) -> bool {
    match m {
        Model::Phases | Model::Time | Model::Turbulence | Model::Gravity | Model::Initial => true,
        Model::Waves => c.free_surface() || c.waves.is_some(),
        _ => {
            let t = model_text(c, m);
            !(t.ends_with(": off") || t.ends_with(": none"))
        }
    }
}

/// The row under a physics' models that lists the models it does not run: a pick selects the
/// model, whose properties turn it on.
fn turn_on_menu(ui: &mut egui::Ui, cx: &mut Cx, physics: &str, off: &[Model]) {
    if off.is_empty() || cx.st.filtering() {
        return;
    }
    ui.horizontal(|ui| {
        ui.add_space(ui.spacing().indent * 2.0);
        let r = ui.menu_button(egui::RichText::new(format!("+ Turn on a model ({})", off.len())).weak(), |ui| {
            ui.weak("Models this physics does not run yet. Pick one to see it and turn it on in its properties.");
            for m in off {
                let n = NodeId::Setup(SetupNode::Model(physics.to_string(), *m));
                crate::tree::item(ui, m.label(), Command::Select(n), cx.out);
            }
        });
        r.response.on_hover_text("Heat, particles, gases, reactions, films and the other models that are off; they stay out of the tree until you use them");
    });
}

/// [`model_text`] in this case. The lattice Boltzmann solver has a time and a turbulence model of its own, whatever the physics has for the
/// finite volumes.
pub fn model_row(case: &Case, c: &fluidcraft_case::setup::Continuum, m: Model) -> String {
    match m {
        Model::Time if case.lattice_runs(&c.name) => "Time model: always in time (lattice)".into(),
        Model::Turbulence if case.lattice_runs(&c.name) => "Turbulence: large eddies, the lattice's own".into(),
        _ => model_text(c, m),
    }
}

pub fn model_text(c: &fluidcraft_case::setup::Continuum, m: Model) -> String {
    let word = |v: Value| v.as_str().map(choice_label).unwrap_or_default();
    match m {
        Model::Phases => match &c.phases {
            Phases::Single { material, .. } => format!("One fluid: {material}"),
            Phases::FreeSurface { liquid, gas, .. } => format!("Free surface: {liquid} and {gas}{}", if c.full_viscous_stress { ", full viscous stress" } else { "" }),
        },
        Model::Time => format!("Time model: {}", word(serde_json::to_value(c.time).unwrap_or_default()).to_lowercase()),
        Model::Turbulence => {
            let t = format!("Turbulence: {}", word(serde_json::to_value(c.turbulence).unwrap_or_default()));
            // LES and DES: the subgrid model, or the formulation and the RANS model under it
            let sr = c.scale_resolving.clone().unwrap_or_default();
            let t = match c.turbulence {
                fluidcraft_case::setup::Turbulence::Les => format!("{t}, {}", sr.subgrid.label()),
                fluidcraft_case::setup::Turbulence::Des => format!("Turbulence: {} on {}", sr.des.label(), sr.des_base.label()),
                _ => t,
            };
            // the options that are on: QCR's form ("QCR2000"), the Kato–Launder production
            let qcr = c.qcr.as_ref().map(|q| format!(", {}", q.variant.label().split(' ').next().unwrap_or("QCR")));
            format!("{t}{}{}", qcr.unwrap_or_default(), if c.kato_launder { ", Kato–Launder production" } else { "" })
        }
        Model::Gravity => format!("Gravity: {}", if c.gravity.is_some() { "on" } else { "off" }),
        Model::Initial => {
            let t = serde_json::to_value(&c.initial).unwrap_or_default();
            format!("Initial conditions: {}", word(t["type"].clone()).to_lowercase())
        }
        Model::Heat => {
            let mut parts = vec![];
            if let Some(e) = &c.energy {
                parts.push(if e.buoyancy { "heat with buoyancy".to_string() } else { "heat".to_string() });
                if let Some(r) = &e.radiation {
                    parts.push(format!("radiation ({})", r.model.label().to_lowercase()));
                }
                if c.evaporation.is_some() {
                    parts.push("evaporation and condensation".to_string());
                }
            }
            match c.scalars.len() {
                0 => {}
                1 => parts.push(format!("scalar {}", c.scalars[0].name)),
                n => parts.push(format!("{n} scalars")),
            }
            if parts.is_empty() {
                "Heat and scalars: off".into()
            } else {
                format!("Heat and scalars: {}", parts.join(", "))
            }
        }
        Model::Particles => match &c.particles {
            None => "Particles: off".into(),
            Some(m) => format!("Particles: {}", if m.coupling == fluidcraft_case::particles::Coupling::TwoWay { "two-way" } else { "one-way" }),
        },
        Model::Gases => {
            let mut parts = vec![];
            if let Some(sp) = &c.species {
                let carrier = fluidcraft_case::species::library_gas(&sp.carrier).map_or(sp.carrier.clone(), |g| g.formula.to_string());
                let gases: Vec<String> = sp.components.iter().map(|x| x.label()).collect();
                parts.push(if gases.is_empty() { format!("{carrier} only") } else { format!("{} in {carrier}", gases.join(", ")) });
                match sp.releases.len() {
                    0 => {}
                    1 => parts.push("1 release".into()),
                    n => parts.push(format!("{n} releases")),
                }
            }
            parts.push(
                match c.density {
                    fluidcraft_case::setup::DensityModel::Constant => "constant density",
                    fluidcraft_case::setup::DensityModel::Boussinesq => "Boussinesq",
                    fluidcraft_case::setup::DensityModel::IdealGas { .. } => "ideal gas",
                    fluidcraft_case::setup::DensityModel::Polynomial { .. } => "density from temperature",
                }
                .into(),
            );
            format!("Gases and density: {}", parts.join(", "))
        }
        Model::Reactions => match fluidcraft_case::combustion::of(c) {
            None => "Reactions: off".into(),
            Some(r) => {
                let what = fluidcraft_case::combustion::mechanism(&r.mechanism).map_or_else(|| format!("{} of your own", r.reactions.len()), |m| m.name.to_lowercase());
                format!("Reactions: {what}, {}", crate::setupprops::rate_label(r.rate.value).to_lowercase())
            }
        },
        Model::Fires => match c.fires.as_slice() {
            [] => "Fires: none".into(),
            [f] => format!("Fires: {}, {}", f.name, fluidcraft_case::fire::power(f.hrr.peak())),
            fs => format!("Fires: {}", fs.len()),
        },
        Model::Ventilation => match &c.ventilation {
            None => "Ventilation and comfort: off".into(),
            Some(v) => {
                let mut parts = vec![];
                if v.age_of_air {
                    parts.push("age of air".to_string());
                }
                if let Some(g) = &v.contaminant {
                    parts.push(format!("removal of {g}"));
                }
                if let Some(cf) = &v.comfort {
                    parts.push(format!("comfort at {}", cf.label()));
                }
                if c.energy.is_some() {
                    parts.push("humidity".into());
                }
                if parts.is_empty() {
                    parts.push("nothing to work out".into());
                }
                format!("Ventilation and comfort: {}", parts.join(", "))
            }
        },
        Model::Film => match c.film.as_ref().map(|f| f.walls.as_slice()) {
            None => "Liquid film: off".into(),
            Some([]) => "Liquid film: on no wall".into(),
            Some([w]) => format!("Liquid film: on {}", w.boundary),
            Some(ws) => format!("Liquid film: on {} walls", ws.len()),
        },
        Model::Broadband => match &c.broadband_noise {
            None => "Broadband noise sources: off".into(),
            Some(b) => format!("Broadband noise sources: {}", b.label()),
        },
        Model::Solar => match &c.solar {
            None => "Solar load: off".into(),
            Some(l) => format!("Solar load: {}", l.label()),
        },
        Model::Eulerian => match c.eulerian.as_ref().and_then(|e| e.phases.first()) {
            None => "Eulerian multiphase: off".into(),
            Some(d) => format!("Eulerian multiphase: {} of {} mm", d.material.label().to_lowercase(), (d.diameter * 1e6).round() / 1000.0),
        },
        Model::Mixture => match &c.mixture {
            None => "Dispersed phase: none".into(),
            Some(m) => {
                let mut t = format!("Dispersed phase: {} of {} mm", m.dispersed.label().to_lowercase(), (m.diameter * 1e6).round() / 1000.0);
                match m.injections.len() {
                    0 => {}
                    1 => t.push_str(", 1 injection"),
                    n => t.push_str(&format!(", {n} injections")),
                }
                t
            }
        },
        Model::Waves => match c.waves.as_ref().map(|w| &w.wave) {
            None => "Waves: none (calm water)".into(),
            Some(fluidcraft_waves::WaveSpec::Regular { height, period, theory, .. }) => {
                format!("Waves: regular, {} m, {} s ({})", short(*height), short(*period), theory.map_or("automatic theory", |t| t.label()))
            }
            Some(fluidcraft_waves::WaveSpec::Irregular(sp)) => {
                let name = match sp.spectrum {
                    fluidcraft_waves::Spectrum::Jonswap { .. } => "JONSWAP",
                    fluidcraft_waves::Spectrum::PiersonMoskowitz { .. } => "Pierson–Moskowitz",
                    fluidcraft_waves::Spectrum::Table { .. } => "tabulated spectrum",
                };
                format!("Waves: {name}, Hs {} m, Tp {} s", short(sp.spectrum.hs()), short(2.0 * std::f64::consts::PI / sp.spectrum.peak()))
            }
        },
        Model::Cavitation => match &c.cavitation {
            None => "Cavitation: off".into(),
            Some(cv) => format!("Cavitation: {}, reference pressure {} Pa", cv.model.label(), short(cv.reference_pressure)),
        },
        Model::Multiphase => match (&c.multiphase, &c.phases) {
            (None, _) => "More fluids: off".into(),
            (Some(mp), Phases::FreeSurface { liquid, gas, .. }) => format!("More fluids: {}", mp.all(liquid, gas).join(", ")),
            (Some(mp), Phases::Single { material }) => format!("More fluids: {material}, {}", mp.fluids.join(", ")),
        },
    }
}

/// A number with up to three significant decimals and no trailing zeros.
fn short(x: f64) -> String {
    let s = format!("{x:.3}");
    s.trim_end_matches('0').trim_end_matches('.').to_string()
}

/// The words for a setting's value as the case file writes it ("k_omega_sst" → "k-ω SST").
pub fn choice_label(v: &str) -> String {
    match v {
        "steady" => "Steady".into(),
        "transient" => "Transient".into(),
        "laminar" => "Laminar".into(),
        "k_omega_sst" => "k-ω SST".into(),
        "les" => "LES (large eddies)".into(),
        "uniform" => "Uniform velocity".into(),
        "calm_water" => "Calm water".into(),
        "from_inlets" => "From the inlets".into(),
        "field" => "Expressions of x, y, z".into(),
        "single" => "One fluid".into(),
        "free_surface" => "Free surface".into(),
        "draft" => "Draft".into(),
        "standard" => "Standard".into(),
        "final" => "Final".into(),
        "hand_off" => "Hand-off pose".into(),
        "drawn" => "As drawn".into(),
        "whole_domain" => "Whole domain".into(),
        "overset" => "Overset".into(),
        "constant_density" => "Constant (incompressible)".into(),
        "ideal_gas" => "Ideal gas (compressible)".into(),
        // turbulence models and wall treatments by their own labels ("Realizable k-ε (two-layer)")
        other if fluidcraft_case::setup::Turbulence::ALL.iter().any(|t| t.id() == other) => {
            fluidcraft_case::setup::Turbulence::ALL.iter().find(|t| t.id() == other).map(|t| t.label().to_string()).unwrap_or_default()
        }
        other if fluidcraft_case::setup::WallTreatment::ALL.iter().any(|w| w.id() == other) => {
            fluidcraft_case::setup::WallTreatment::ALL.iter().find(|w| w.id() == other).map(|w| w.label().to_string()).unwrap_or_default()
        }
        other => {
            let s = other.replace('_', " ");
            let mut c = s.chars();
            c.next().map(|f| f.to_uppercase().collect::<String>() + c.as_str()).unwrap_or_default()
        }
    }
}

/// Where the tree panel's divider is, as the share of the height the tree gets.
const SPLIT: &str = "tree and properties split";

/// The tree panel shows the tree above the properties of the selected node, with a divider the
/// user can drag between them (remembered between sessions). Returns the height for the tree and
/// the height there is for both.
pub fn split_height(ui: &mut egui::Ui) -> (f32, f32) {
    let total = ui.available_height();
    let share = ui.data_mut(|d| *d.get_persisted_mut_or(egui::Id::unique(SPLIT), 0.55_f32));
    let lo = 60.0_f32.min(total * 0.5);
    let hi = (total - 140.0).max(lo);
    ((total * share).clamp(lo, hi), total)
}

/// The divider between the tree and the properties; dragging it moves the split.
pub fn divider(ui: &mut egui::Ui, tree_height: f32, total: f32) {
    let (rect, r) = ui.allocate_exact_size(egui::vec2(ui.available_width(), 9.0), egui::Sense::drag());
    let active = r.hovered() || r.dragged();
    if active {
        ui.ctx().set_cursor_icon(egui::CursorIcon::ResizeVertical);
    }
    let v = ui.visuals();
    let stroke = if active { v.widgets.active.bg_stroke } else { v.widgets.noninteractive.bg_stroke };
    ui.painter().hline(rect.x_range(), rect.center().y, stroke);
    if r.dragged() && total > 0.0 {
        let share = ((tree_height + r.drag_delta().y) / total).clamp(0.1, 0.9);
        ui.data_mut(|d| d.insert_persisted(egui::Id::unique(SPLIT), share));
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use fluidcraft::model::TemplateInputs;
    use fluidcraft_case::provenance::Provenance;

    /// A lifeboat case as the template makes it (the hull file need not exist).
    pub fn lifeboat() -> Case {
        let t: TemplateInputs = serde_json::from_value(json!({"template": "free_fall_lifeboat", "hull": "hull.stl", "scale": 1.0, "mass": 14000.0, "cg": [4.0, 0.0, 1.2], "inertia": [2e4, 1e5, 1e5], "drop_height": 32.0, "ramp_angle": 0.61, "slide_length": 6.0, "hull_length": 8.0})).unwrap();
        Case::from_template(&t)
    }

    /// A case that the lattice runs shows the models that the lattice has, and those of the physics once the finite volumes run it.
    #[test]
    fn a_lattice_run_shows_its_own_time_and_turbulence() {
        let mut s = fluidcraft_api::Session::default();
        let mut rows = |method: Value| {
            fluidcraft_api::execute(&mut s, "solver.set", json!({"method": method})).unwrap();
            let c = &s.case.setup.physics.0[0];
            [Model::Time, Model::Turbulence].map(|m| model_row(&s.case, c, m))
        };
        assert_eq!(rows(json!({"method": "lbm", "collision": "trt"})), ["Time model: always in time (lattice)", "Turbulence: large eddies, the lattice's own"]);
        assert_eq!(rows(json!({"method": "fv_rans", "time": "steady", "turbulence": "k_omega_sst"})), ["Time model: steady", "Turbulence: k-ω SST"]);
    }

    /// One click after another on "Tree" in front of a house 12 m wide that stands at z = 2.
    #[test]
    fn new_plants_stand_in_front_of_the_part_in_a_row() {
        let house = ([-4.0, -5.0, 2.0], [4.0, 7.0, 9.0]);
        let row = |what: &str, n: usize| {
            let mut zones: Vec<PhysicsZone> = vec![];
            for i in 0..n {
                let mut z = new_zones([0.0; 3], 1.0).into_iter().find(|t| t.0 == what).unwrap().1;
                plant(&mut z, house, &zones);
                z["name"] = json!(format!("{what} {i}"));
                zones.push(serde_json::from_value(z).unwrap());
            }
            zones.iter().map(|z| z.shape.bounds()).collect::<Vec<_>>()
        };
        // a tree 10 m high stands 5 m in front of the house, its crown from 3 m above the ground
        let trees = row("Tree", 4);
        assert_eq!(trees[0], ([-15.0, -2.0, 5.0], [-9.0, 4.0, 12.0]));
        // the next ones to one side, to the other and beyond, with 2 m between the crowns
        assert_eq!(trees.iter().map(|t| t.0[1]).collect::<Vec<_>>(), [-2.0, 6.0, -10.0, 14.0]);
        // hedges go on where the last one ends
        let hedges = row("Hedge", 3);
        assert_eq!(hedges[0], ([-6.0, -4.0, 2.0], [-5.0, 6.0, 4.0]));
        assert_eq!(hedges.iter().map(|t| t.0[1]).collect::<Vec<_>>(), [-4.0, 6.0, -14.0]);
        assert_eq!(row("Forest or shelter belt", 1)[0], ([-64.0, -24.0, 2.0], [-14.0, 26.0, 22.0]));
    }

    #[test]
    fn the_wind_tunnel_keeps_its_tree_and_the_lifeboat_gets_the_setup_tree() {
        assert!(!is_setup_case(&Case::default()));
        assert!(is_setup_case(&lifeboat()));
        // a wind tunnel an agent gave a free surface is shown as the setup it now is
        let mut c = Case::default();
        c.setup.physics.0[0].phases = Phases::FreeSurface { liquid: "Water".into(), gas: "Air".into(), compressible_gas: false };
        c.setup.physics.0[0].gravity = Some(fluidcraft_case::setup::STANDARD_GRAVITY);
        assert!(is_setup_case(&c));
    }

    /// A wind tunnel with boundaries of your own keeps its tree, and shows them there with the
    /// others, as the setup has them.
    #[test]
    fn a_tunnel_with_boundaries_of_your_own_keeps_its_tree() {
        let mut c = Case::default();
        let mut own = c.setup.regions.0[0].boundaries.by_name("Part surface").unwrap().clone();
        (own.name, own.surfaces, own.provenance) = ("Hot".into(), vec![], Provenance::User);
        c.setup.regions.0[0].boundaries.add(own);
        c.setup.regions.0[0].boundaries.0[0].name = "Upstream".into();
        assert!(!is_setup_case(&c));
        let hot = NodeId::Setup(SetupNode::Boundary("Tunnel".into(), "Hot".into()));
        assert!(hot.exists(&c));
        assert_eq!(node_of(&c, "regions/Tunnel/Upstream"), Some(NodeId::Setup(SetupNode::Boundary("Tunnel".into(), "Upstream".into()))));
        let region = NodeId::Setup(SetupNode::Region("Tunnel".into()));
        assert_eq!(node_of(&c, "regions/Tunnel/Inlet"), Some(region.clone()), "a name that is gone: the region");
        assert!(region.exists(&c), "the region is a setup node in the wind tunnel's tree too");
        assert!(!NodeId::Setup(SetupNode::Part("Part".into())).exists(&c), "the part is the wind tunnel's own node");
        assert_eq!(node_of(&c, "geometry/Part"), Some(NodeId::Part));
    }

    /// A wind tunnel made of parts that is a case of the setup tree (one with gravity) still
    /// shows its parts as the tunnel's, edited with the parts commands.
    #[test]
    fn a_tunnel_made_of_parts_keeps_its_parts_in_the_setup_tree() {
        use fluidcraft::parts::{Part, PartSource, Placement};
        let mut c = Case::default();
        c.tunnel.parts = vec![Part { name: "Ball".into(), source: PartSource::Sphere { radius: 0.05 }, placement: Placement::default(), surface_ops: vec![], feature_angle: fluidcraft::parts::auto_feature_angle() }];
        c.sync_setup();
        c.setup.physics.0[0].gravity = Some(fluidcraft_case::setup::STANDARD_GRAVITY);
        assert!(is_setup_case(&c));
        let ball = NodeId::TunnelPart("Ball".into());
        assert!(ball.exists(&c));
        assert!(!NodeId::Setup(SetupNode::Part("Ball".into())).exists(&c), "not also as a setup part");
        assert_eq!(part_node(&c), ball);
        assert_eq!(home(&c), ball);
        // with the fluid inside it, the region that lists its openings
        let mut inside = c.clone();
        inside.setup.regions.0[0].domain = fluidcraft_case::setup::Domain::inside();
        assert_eq!((part_node(&inside), home(&inside)), (ball.clone(), NodeId::Setup(SetupNode::Region("Tunnel".into()))));
        assert_eq!(node_of(&c, "geometry/parts/Ball"), Some(ball.clone()));
        assert_eq!(node_of(&c, "geometry/Ball"), Some(ball), "the setup part's own path");
        // its surface, in the Surfaces folder under it
        let surface = NodeId::PartSurface("Ball".into(), "Surface".into());
        assert!(surface.exists(&c));
        assert_eq!(node_of(&c, "geometry/parts/Ball/surfaces/Surface"), Some(surface.clone()));
        assert_eq!(surface.path(), "geometry/parts/Ball/surfaces/Surface");
        assert!(!NodeId::PartSurface("Ball".into(), "Nope".into()).exists(&c));
        assert!(crate::treefilter::tree_nodes(&c, true).iter().any(|f| f.node == surface), "the search finds it");
    }

    #[test]
    fn lifeboat_tree_has_the_star_ccm_folders() {
        let c = lifeboat();
        let o = outline(&c.setup);
        let mut folders: Vec<&str> = o.iter().map(|(_, f)| *f).collect();
        folders.dedup();
        assert_eq!(folders, ["Geometry", "Materials", "Physics", "Regions", "Bodies", "Panels", "Frames"]);
        let paths: Vec<String> = o.iter().map(|(n, _)| n.path()).collect();
        for p in [
            "geometry/Hull",
            "materials/Sea water",
            "materials/Air",
            "physics/Water and air",
            "physics/Water and air/gravity",
            "regions/Sea",
            "regions/Sea/Hull",
            "regions/Sea/Open sea",
            "regions/Sea/Open sea/damping",
            "regions/Sea/sea_mesh",
            "bodies/Lifeboat",
            "bodies/Lifeboat/launch",
            "panels/Hull panels",
            "frames/Earth",
            "frames/Lifeboat",
        ] {
            assert!(paths.iter().any(|x| x == p), "{p} missing from {paths:?}");
        }
        // every node finds itself again by its path, and exists
        for (n, _) in &o {
            assert_eq!(SetupNode::from_path(&c.setup, &n.path()).as_ref(), Some(n), "{}", n.path());
            assert!(NodeId::Setup(n.clone()).exists(&c));
        }
        assert_eq!(boundary_type(boundary(&c.setup, "Sea", "Open sea").unwrap()).key, "calm_sea");
        assert_eq!(boundary_type(boundary(&c.setup, "Sea", "Sea floor").unwrap()).key, "slip_wall");
        assert!(!NodeId::Part.exists(&c), "the wind tunnel's part is not in a lifeboat's tree");
    }

    #[test]
    fn every_automatic_value_is_reachable_from_a_tree_node() {
        let c = lifeboat();
        let nodes: Vec<String> = outline(&c.setup).iter().map(|(n, _)| n.path()).collect();
        let rows = fluidcraft_api::values::list(&c.setup, false);
        let rows = rows["values"].as_array().unwrap();
        assert!(rows.len() >= 15, "{rows:?}");
        for r in rows {
            let p = r["node"].as_str().unwrap();
            assert!(nodes.iter().any(|n| n == p), "value {p}/{} has no tree node", r["field"]);
        }
    }

    #[test]
    fn every_issue_lands_on_a_node_of_the_tree() {
        let mut c = lifeboat();
        // break things all over the setup
        let s = &mut c.setup;
        s.physics.0[0].gravity = None;
        s.physics.0[0].time = fluidcraft_case::setup::Time::Steady;
        s.bodies.0[0].mass = 0.0;
        s.bodies.0[0].launch.as_mut().unwrap().ramp_angle = 2.0;
        s.panels.0[0].body = "Nobody".into();
        s.frames.0[1].z = [1.0, 0.0, 0.0];
        s.regions.0[0].boundaries.0[1].surfaces.push("Hull/surface".into());
        let issues = c.issues();
        assert!(issues.len() >= 8, "{issues:?}");
        for i in &issues {
            let n = node_of(&c, &i.node.0).unwrap_or_else(|| panic!("issue at {} ({}) has no node", i.node, i.rule));
            assert!(n.exists(&c), "{}", i.node);
            if i.severity != Severity::Info {
                assert!(crate::tree::issues_at(&issues, &n).iter().any(|x| x.message == i.message), "{} does not show at {n:?}", i.rule);
            }
        }
        // models show their continuum's issues about them, and only those
        let gravity = NodeId::Setup(SetupNode::Model("Water and air".into(), Model::Gravity));
        assert!(crate::tree::issues_at(&issues, &gravity).iter().all(|i| i.rule == "physics.vof_gravity"));
        assert!(!crate::tree::issues_at(&issues, &gravity).is_empty());
        let time = NodeId::Setup(SetupNode::Model("Water and air".into(), Model::Time));
        assert!(crate::tree::issues_at(&issues, &time).iter().all(|i| i.rule == "physics.needs_transient"));
    }

    #[test]
    fn wind_tunnel_nodes_have_the_paths_of_their_setup_objects() {
        let mut c = Case::default();
        // an inlet speed of zero is an error at the inlet's setup node; the fixed node shows it
        if let Some(b) = c.setup.regions.0[0].boundaries.0.iter_mut().find(|b| b.name == "Inlet") {
            let mut k = serde_json::to_value(&b.kind).unwrap();
            k["speed"] = json!(0.0);
            b.kind = serde_json::from_value(k).unwrap();
        }
        c.tunnel.speed = 0.0;
        let issues = c.issues();
        let i = issues.iter().find(|i| i.rule == "boundary.inlet_speed").expect("inlet speed issue");
        let inlet = NodeId::Setup(SetupNode::Boundary("Tunnel".into(), "Inlet".into()));
        assert_eq!(node_of(&c, &i.node.0), Some(inlet.clone()));
        assert!(inlet.exists(&c), "the tunnel's boundaries are in its tree");
        assert!(crate::tree::issues_at(&issues, &inlet).iter().any(|x| x.rule == "boundary.inlet_speed"));
        assert_eq!(node_of(&c, "regions/Tunnel/Inlet/turbulence"), Some(inlet));
        assert_eq!(node_of(&c, "physics/Fluid"), Some(NodeId::Setup(SetupNode::Physics("Fluid".into()))));
        assert_eq!(node_of(&c, "physics/Fluid/turbulence"), Some(NodeId::Setup(SetupNode::Model("Fluid".into(), Model::Turbulence))));
        assert_eq!(node_of(&c, "regions/Tunnel"), Some(NodeId::Setup(SetupNode::Region("Tunnel".into()))));
        assert_eq!(node_of(&c, "materials/Air"), Some(NodeId::Setup(SetupNode::Material("Air".into()))));
        assert_eq!(node_of(&c, "reports/Drag coefficient"), Some(NodeId::obj(Kind::Report, "Drag coefficient")));
        assert_eq!(node_of(&c, "solvers/solver"), Some(NodeId::Solver));
        // the solver's children exist only while the run uses their part
        let mut fv = c.clone();
        fv.solver.method = fluidcraft::case::SolverMethod::FvRans { time: fluidcraft::case::TimeScheme::Steady, turbulence: fluidcraft::case::RansModel::Laminar };
        let flow = NodeId::SolverPart(fluidcraft_case::numerics::SolverPart::Flow);
        assert_eq!(node_of(&fv, "solvers/solver/flow"), Some(flow.clone()));
        assert!(flow.exists(&fv) && !flow.exists(&c), "the lattice solver has no children");
        assert_eq!(node_of(&fv, "solvers/solver/energy"), Some(NodeId::Solver), "a run without heat has no energy part");
        assert_eq!(flow.path(), "solvers/solver/flow");
    }

    /// The command of a node's Duplicate, as its menu has it; None when it is greyed.
    fn duplicate(case: &Case, n: &SetupNode) -> Option<(String, Value)> {
        let list = crate::nodeactions::actions(case, &NodeId::Setup(n.clone()), Default::default());
        let a = crate::nodeactions::find(&list, crate::nodeactions::Role::Duplicate)?;
        a.enabled.then(|| (a.command.clone().unwrap(), a.params.clone().unwrap()))
    }

    #[test]
    fn new_objects_and_copies_are_commands_the_api_takes() {
        let mut s = fluidcraft_api::Session::default();
        s.case = lifeboat();
        let case = s.case.clone();
        let setup = &case.setup;
        let mut cmds: Vec<(String, Value)> = vec![];
        for (n, _) in outline(setup) {
            if let Some(c) = duplicate(&case, &n) {
                cmds.push(c);
            }
        }
        for t in BOUNDARY_TYPES.iter().filter(|t| t.key != "other") {
            let mut b = kind_json(t.key, setup, "Sea").unwrap();
            b["name"] = json!(t.word);
            b["surfaces"] = json!([]);
            cmds.push(("boundary.add".into(), json!({"region": "Sea", "boundary": b})));
            cmds.push(("boundary.type".into(), json!({"region": "Sea", "name": "Top", "type": t.key})));
        }
        cmds.push(("body.add".into(), json!({"body": fluidcraft_api::nodeactions::new_body(setup)})));
        let mut boat = serde_json::to_value(setup.bodies.get(0).unwrap()).unwrap();
        boat["launch"] = new_launch(setup);
        cmds.push(("body.set".into(), json!({"body": boat})));
        for (id, p) in cmds {
            let r = fluidcraft_api::execute(&mut s, &id, p.clone()).unwrap_or_else(|e| panic!("{id} {p}: {}", e.message));
            if let Some(node) = r.json["node"].as_str() {
                assert!(node_of(&s.case, node).is_some(), "{id} made {node}, which has no tree node");
            }
        }
        // rename and delete through the same commands
        let n = SetupNode::Frame("Nobody".into());
        assert!(rename_command(&s.case.setup, &n, "x").is_none(), "no such frame");
        let n = SetupNode::Boundary("Sea".into(), "Wall".into());
        let Some(Command::Exec(id, p)) = rename_command(&s.case.setup, &n, "Deck") else { panic!() };
        assert_eq!(fluidcraft_api::execute(&mut s, &id, p).unwrap().json["node"], "regions/Sea/Deck");
        let Some(Command::Exec(id, p)) = delete_command(&s.case.setup, &SetupNode::Boundary("Sea".into(), "Deck".into())) else { panic!() };
        fluidcraft_api::execute(&mut s, &id, p).unwrap();
        assert!(boundary(&s.case.setup, "Sea", "Deck").is_none());
        assert!(delete_command(&s.case.setup, &SetupNode::Material("Air".into())).is_none(), "a built-in material cannot be deleted");
    }

    #[test]
    fn fsi_couplings_are_tree_nodes_made_by_commands() {
        let mut s = fluidcraft_api::Session::default();
        s.case = lifeboat();
        for (model, _) in FSI_MODELS {
            let c = new_fsi(&s.case.setup, model).unwrap();
            let r = fluidcraft_api::execute(&mut s, "fsi.add", json!({ "fsi": c })).unwrap_or_else(|e| panic!("{model}: {}", e.message));
            let node = r.json["node"].as_str().unwrap();
            assert!(matches!(node_of(&s.case, node), Some(NodeId::Setup(SetupNode::Fsi(_)))), "{node}");
        }
        let fsi: Vec<SetupNode> = outline(&s.case.setup).into_iter().filter(|(_, f)| *f == "FSI").map(|(n, _)| n).collect();
        assert_eq!(fsi.iter().map(|n| n.label()).collect::<Vec<_>>(), ["Structure", "Structure 2", "Structure 3", "Structure 4", "Structure 5"]);
        for n in &fsi {
            assert_eq!(SetupNode::from_path(&s.case.setup, &n.path()).as_ref(), Some(n));
            assert_eq!(n.word(&s.case.setup), "FSI coupling");
            assert!(fluidcraft_api::glossary::lookup(n.word(&s.case.setup)).is_some());
        }
        // an issue of a coupling lands on its node (one coupling per case, for now)
        let issues = s.case.issues();
        let i = issues.iter().find(|i| i.rule == "fsi.one_only").expect("one coupling per case");
        assert_eq!(node_of(&s.case, &i.node.0), Some(NodeId::Setup(fsi[1].clone())));
        assert!(crate::tree::issues_at(&issues, &NodeId::Setup(fsi[1].clone())).iter().any(|x| x.rule == "fsi.one_only"));
        // duplicate, rename and delete through the command layer
        let (id, p) = duplicate(&s.case, &fsi[0]).unwrap();
        fluidcraft_api::execute(&mut s, &id, p).unwrap();
        assert!(s.case.setup.fsi.find("Structure copy").is_some());
        let Some(Command::Exec(id, p)) = rename_command(&s.case.setup, &fsi[0], "Flag") else { panic!() };
        assert_eq!(fluidcraft_api::execute(&mut s, &id, p).unwrap().json["node"], "fsi/Flag");
        let Some(Command::Exec(id, p)) = delete_command(&s.case.setup, &SetupNode::Fsi("Flag".into())) else { panic!() };
        fluidcraft_api::execute(&mut s, &id, p).unwrap();
        assert!(s.case.setup.fsi.find("Flag").is_none());
    }

    /// Trees, fans and porous media can be added wherever the solver takes them: in the finite volumes and on the lattice, whose
    /// case check names those that it leaves out.
    #[test]
    fn zones_are_offered_where_the_solver_takes_them() {
        use fluidcraft::case::SolverMethod as M;
        let mut c = Case::default();
        assert!(matches!(c.solver.method, M::Lbm { .. }));
        assert_eq!(no_zones(&c), None);
        c.solver.method = M::FvRans { time: Default::default(), turbulence: Default::default() };
        assert_eq!(no_zones(&c), None);
        c.solver.method = M::FvDensity { flux: Default::default(), time: Default::default() };
        assert!(no_zones(&c).unwrap().contains("density-based"));
    }

    /// A wind tunnel's part can be coupled to a structure: the case then shows the setup tree,
    /// and asks for the finite-volume solver if it runs the lattice Boltzmann one.
    #[test]
    fn a_wind_tunnel_with_an_fsi_coupling_gets_the_setup_tree_and_the_fv_solver() {
        let mut s = fluidcraft_api::Session::default();
        assert!(!is_setup_case(&s.case));
        let c = new_fsi(&s.case.setup, "beam").unwrap();
        assert!(!c["surfaces"].as_array().unwrap().is_empty(), "the part's surfaces: {c}");
        let r = fluidcraft_api::execute(&mut s, "fsi.add", json!({ "fsi": c })).unwrap();
        assert!(is_setup_case(&s.case));
        assert_eq!(node_of(&s.case, r.json["node"].as_str().unwrap()), Some(NodeId::Setup(SetupNode::Fsi("Structure".into()))));
        let lbm = matches!(s.case.solver.method, fluidcraft::case::SolverMethod::Lbm { .. });
        let issues = s.case.issues();
        let i = issues.iter().find(|i| i.rule == "fsi.solver");
        assert_eq!(i.is_some(), lbm, "{issues:?}");
        if let Some(fix) = i.and_then(|i| i.fix.clone()) {
            fluidcraft_api::execute(&mut s, &fix.command, fix.params).unwrap_or_else(|e| panic!("{}", e.message));
            assert!(!s.case.issues().iter().any(|i| i.rule == "fsi.solver"));
        }
    }

    #[test]
    fn palette_finds_setup_nodes_by_their_kind() {
        let c = lifeboat();
        let p = palette_nodes(&c);
        let find = |q: &str| p.iter().filter(|(n, _, k)| k.contains(q) || n.label().to_lowercase().contains(q)).map(|(n, ..)| n.clone()).collect::<Vec<_>>();
        assert!(find("calm sea").contains(&NodeId::Setup(SetupNode::Boundary("Sea".into(), "Open sea".into()))));
        assert!(find("dfbi").contains(&NodeId::Setup(SetupNode::Body("Lifeboat".into()))), "a STAR-CCM+ word finds the body");
        assert!(find("launch").contains(&NodeId::Setup(SetupNode::Launch("Lifeboat".into()))));
    }

    #[test]
    fn solids_have_a_folder_and_new_ones_are_commands_the_api_takes() {
        // a wind tunnel around a ball: its inside, then a thin wall, through the tree's own menu
        use fluidcraft::parts::{Part, PartSource, Placement};
        let mut s = fluidcraft_api::Session::default();
        s.case.tunnel.parts = vec![Part { name: "Ball".into(), source: PartSource::Sphere { radius: 0.05 }, placement: Placement::default(), surface_ops: vec![], feature_angle: fluidcraft::parts::auto_feature_angle() }];
        s.case.sync_setup();
        assert!(!is_setup_case(&s.case));
        let texts = |v: &[(String, Value)]| v.iter().map(|(t, _)| t.clone()).collect::<Vec<_>>();
        let new = new_solids(&s.case.setup);
        assert_eq!(texts(&new), ["Inside of Ball", "Thin wall"]);
        assert_eq!(solid_for_part(&s.case.setup, "Ball"), Some(new[0].1.clone()), "the part's own menu adds the same");
        for i in 0..2 {
            let p = new_solids(&s.case.setup)[0].1.clone();
            let r = fluidcraft_api::execute(&mut s, "solid.add", p.clone()).unwrap_or_else(|e| panic!("{p}: {}", e.message));
            let node = r.json["node"].as_str().unwrap().to_string();
            assert!(matches!(node_of(&s.case, &node), Some(NodeId::Setup(SetupNode::Solid(_)))), "{node}");
            if i == 0 {
                assert_eq!(texts(&new_solids(&s.case.setup)), ["Thin wall"], "the ball's inside is taken");
                assert!(solid_for_part(&s.case.setup, "Ball").is_none());
            }
        }
        let c = &s.case;
        assert!(is_setup_case(c), "a case with solids shows the setup tree");
        let o = outline(&c.setup);
        let solids: Vec<String> = o.iter().filter(|(_, f)| *f == "Solids").map(|(n, _)| n.path()).collect();
        assert_eq!(solids, ["solids/Ball", "solids/Thin wall"]);
        for (n, _) in &o {
            assert_eq!(SetupNode::from_path(&c.setup, &n.path()).as_ref(), Some(n), "{}", n.path());
        }
        assert_eq!(solid_text(c.setup.solids.by_name("Ball").unwrap()), "inside of Ball, aluminium");
        assert_eq!(solid_text(c.setup.solids.by_name("Thin wall").unwrap()), "thin wall, 2 mm steel");
        // every issue of a solid lands on a node, the folder's own too
        let issues = c.issues();
        assert!(issues.iter().any(|i| i.rule == "solid.needs_energy"), "{issues:?}");
        for i in issues.iter().filter(|i| i.node.0.starts_with("solids")) {
            assert!(node_of(c, &i.node.0).is_some(), "{} ({}) has no node", i.node, i.rule);
        }
        // duplicate, rename and delete are the setup commands; a copy covers nothing taken
        assert!(duplicate(c, &SetupNode::Solid("Ball".into())).is_none(), "no part is left");
        let n = SetupNode::Solid("Thin wall".into());
        let (id, p) = duplicate(c, &n).unwrap();
        fluidcraft_api::execute(&mut s, &id, p).unwrap();
        let copy = s.case.setup.solids.by_name("Thin wall copy").unwrap();
        assert!(matches!(&copy.shape, fluidcraft_case::solid::SolidShape::ThinWall { surfaces, .. } if surfaces.is_empty()));
        let Some(Command::Exec(id, p)) = rename_command(&s.case.setup, &n, "Skin") else { panic!() };
        assert_eq!(fluidcraft_api::execute(&mut s, &id, p).unwrap().json["node"], "solids/Skin");
        let Some(Command::Exec(id, p)) = delete_command(&s.case.setup, &SetupNode::Solid("Skin".into())) else { panic!() };
        fluidcraft_api::execute(&mut s, &id, p).unwrap();
        assert!(s.case.setup.solids.by_name("Skin").is_none());
    }
}
