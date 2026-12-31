// SPDX-License-Identifier: AGPL-3.0-or-later
//! The contracts every part of FluidCraft codes against.
//!
//! | Module | What it fixes |
//! |---|---|
//! | [`resolved`] | `Resolved<T>`: every automatic value says it is automatic, which rule made it and from which inputs, and can be overridden and locked |
//! | [`issue`] | `Issue{severity, node, message, fix}`: what `case.check` and every preflight rule return, with a one-click fix as a command |
//! | [`left_out`] | what the solver of a run does not do with its case: settings that stop the run at its start, and settings it leaves out |
//! | [`objects`] | `ObjectList<T>` of [`Named`] objects with unique names |
//! | [`acoustics`] | far-field noise: source surfaces (walls or permeable), receivers, the far field's medium, recording and spectrum settings |
//! | [`cavitation`] | cavitation of a physics: mass-transfer model, vapour pressure, reference pressure and speed, cavitation number |
//! | [`multiphase`] | more fluids on a free surface: the fluids between the liquid and the gas and where each starts |
//! | [`mixture`] | the mixture (drift-flux) model of a dispersed phase: bubbles, sediment, droplets or dust with a slip velocity; drag laws, hindered settling, injections, degassing boundaries |
//! | [`eulerian`] | Eulerian multiphase, the two-fluid model: a dispersed phase of bubbles, drops or particles with its own velocity and volume fraction; the interphase forces (drag, lift, virtual mass, turbulent dispersion, wall lubrication) picked from what the phases are; inlets per phase and degassing boundaries |
//! | [`surface_tension`] | surface tension of a free surface (coefficient of the liquid–gas pair, known pairs) and the dimensionless numbers that say when it matters; contact angles are on the wall boundaries |
//! | [`mooring`] | mooring lines and spring couplings of a moving body: catenary, spring and taut lines, their commands and checks |
//! | [`setup`] | the general run model: parts, physics, regions with boundaries, bodies; materials; dependency rules; templates (wind tunnel, free-fall lifeboat) |
//! | [`zones`] | physics zones of a region: porous media, propeller disks, rotating frames |
//! | [`blades`] | rotor blades for the blade-element disk and the actuator line: sections, polars, tip loss, published rotors |
//! | [`periodic`] | periodic pairs and mesh interfaces of a region: surfaces joined to each other instead of carrying a boundary |
//! | [`mixing`] | mixing planes: mesh interfaces between a rotating and a stationary blade row that pass circumferential averages in bands (steady rotor–stator runs) |
//! | [`porous`] | formulas of porous media and nets: Ergun's packed bed, the fit of measured pressure drops, net solidity, screen models |
//! | [`vegetation`] | trees, hedges and other plants in the wind: leaf area density and drag by plant, the leaves over the height, the turbulence plants make, the heat they take from the air |
//! | [`rotation`] | rotating walls (about an axis, or with a rotating zone) and how a rotating zone is solved (frozen rotor, sliding mesh) |
//! | [`fire`] | fires as heat and smoke sources: shape, heat release rate (constant, t-squared, table), fuel presets with their yields, the radiative fraction, the products' mass balance; fire-safety correlations (D*, flame height, McCaffrey's plume, visibility, FED, smoke layer height) |
//! | [`ventilation`] | ventilation and indoor climate: age of air, air change effectiveness, contaminant removal, thermal comfort (PMV, PPD, draught), humidity and the occupied zone; the comfort and moist-air equations in [`comfort`] |
//! | [`combustion`] | reacting flow: global reactions and their library mechanisms (Westbrook–Dryer methane and propane, hydrogen), rate models (finite rate, eddy dissipation, the slower of the two), ignition zones, temperature limits; NASA-polynomial thermodynamics, rate laws and the stirred reactor |
//! | [`properties`] | temperature-dependent material properties: Sutherland, power law, polynomial, table, constant Prandtl number, kinetic theory, NASA polynomials and reference correlations (air: Lemmon & Jacobsen; water and steam: IAPWS, Kell); the library's laws and gases; mixture-averaged transport of gas mixtures |
//! | [`species`] | gas mixtures: species transport, the density model of the pressure-based solver (constant, Boussinesq, variable at low Mach), the gas library and the mixture relations |
//! | [`outlet`] | what an outlet does with backflow, its target mass flow, and flow-split outlets (outflow) with their checks |
//! | [`roughness`] | rough walls: equivalent sand-grain height or the ground's roughness length, the roughness functions, hull roughness |
//! | [`curvature`] | the curvature correction of RANS models (SST-CC, SA-RC): on or off, its strength, the case checks |
//! | [`turbulence_options`] | options of the RANS models (the quadratic constitutive relation QCR, Kato–Launder production) and the checks of the standard and RNG k-ε models and SST-SAS |
//! | [`provenance`] | whether an object came from a template or was changed by the user |
//! | [`scale_resolving`] | LES subgrid model, DES formulation and base model, time statistics of transient runs |
//! | [`regime`] | laminar, transitional or turbulent: the automatic turbulence model and its reason, from the Reynolds number and the free-stream turbulence; the Mach number of a gas flow |
//! | [`phase_change`] | melting and solidification of a fluid material (enthalpy–porosity): solidus, liquidus, latent heat, mushy-zone constant |
//! | [`rheology`] | non-Newtonian viscosity laws (power law, Carreau, Cross, Herschel–Bulkley, Bingham, Casson) with their bounds and regularisation |
//! | [`units`] | unit-aware input ("12 kn", "15°", "3 mm") and display |
//! | [`given`] | boundary values that follow a case table: a speed or temperature in time (Given as: Table), spatial profiles of velocity, temperature and turbulence from a table's X, Y, Z and value columns |
//! | [`table`] | file tables: measurements read from a CSV file, kept with the case, and plotted against results |
//! | [`params`] | global parameters and expressions with units (`0.5 * ${U_inf}`), and bindings that make a number of the case follow one |
//! | [`checkpoint`] | `Checkpointable` with a versioned, named-section `Writer`/`Reader` |
//! | [`restart`] | restart files: atomic saves, keep the newest N, autosave timing, resume |
//! | [`solver`] | `Solver`: the outer-iteration API that LBM, FV and implicit body coupling share |
//! | [`field`] | `FieldSource`: how post-processing reads any solver's cell data |
//! | [`scene`] | `FieldScene`, `Displayer`, `FieldRef`, `FieldFunction`: what a scene draws, solver-neutral |
//! | [`motion`] | `RigidBodyState`, `MotionModel`, `MeshMotion`, `MeshUpdate` |
//! | [`overset`] | cell types, donor stencils and `OversetAssembly` |
//! | [`spatial`] | `SpatialIndex`: point location and inside/outside tests |
//! | [`comm`] | `Comm`: halo exchange and reductions; one rank until MPI arrives |
//! | [`particles`] | Lagrangian particles: the particle model, injectors, what boundaries do with particles, and the tracks and fates a run gives back |
//! | [`film`] | liquid films on walls: the film's liquid and walls, liquid fed at its edges, droplet impingement regimes (Bai and Gosman), and what a run's films hold |
//! | [`film_heat`] | heat, evaporation and icing of liquid wall films: the film's heat exchange, Chilton–Colburn evaporation, the Messinger balance with Myers's substrate and sea-spray brine, their checks, commands and results |
//! | [`dem`] | the discrete element method of the particle model: contact materials of particles and walls, the DEM time step, dry or fluid-coupled granular flow, and the contacts, energy and wall forces a run gives back |
//!
//! Streams implement these traits in their own crates. Changes go through the core stream (S1),
//! so all solvers, the Studio and the MCP server stay on one shape.

// Solver errors carry a location and a hint for the user; they are rare, so size does not matter.
#![allow(clippy::result_large_err)]

pub mod acoustics;
pub mod property_law;
pub mod blades;
pub mod boundary_values;
pub mod broadband;
pub mod solar;
pub mod cavitation;
pub mod checkpoint;
pub mod combustion;
pub mod comfort;
pub mod comm;
pub mod curvature;
pub mod free_surface_turbulence;
pub mod viscous_stress;
pub mod dem;
pub mod droplets;
pub mod erosion;
pub mod eulerian;
pub mod eulerian_pop;
pub mod evaporation;
pub mod film;
pub mod film_heat;
pub mod field;
pub mod fire;
pub mod fsi;
pub mod fsi_solid;
pub mod function;
pub mod gas;
pub mod initial;
pub mod issue;
pub mod left_out;
pub mod mixing;
pub mod mixture;
pub mod mooring;
pub mod motion;
pub mod multiphase;
pub mod numerics;
pub mod objects;
pub mod overset;
pub mod outlet;
pub mod particles;
pub mod periodic;
pub mod phase_change;
pub mod params;
pub mod plotstyle;
pub mod porous;
pub mod properties;
pub mod provenance;
pub mod radiation;
pub mod regime;
pub mod resolved;
pub mod rheology;
pub mod restart;
pub mod rotation;
pub mod room;
pub mod roughness;
pub mod results;
pub mod reynolds_stress;
pub mod scale_resolving;
pub mod scene;
pub mod setup;
pub mod solid;
pub mod solver;
pub mod spatial;
pub mod species;
pub mod surface_tension;
pub mod table;
pub mod thermal;
pub mod turbulence_options;
pub mod units;
pub mod vegetation;
pub mod ventilation;
pub mod water_level;
pub mod profile;
pub mod given;
pub mod gusts;
pub mod wind;
pub mod wind_comfort;
pub mod zones;

pub use checkpoint::{CheckpointError, Checkpointable, Reader, Writer};
pub use comm::{Comm, HaloPlan, SingleRank};
pub use field::{CellType, FieldInfo, FieldSource, MeshView, ZoneInfo};
pub use issue::{Fix, Issue, NodePath, Severity};
pub use motion::{MeshMotion, MeshUpdate, MotionModel, RigidBodyState, Transform};
pub use objects::{Named, ObjectList};
pub use overset::{DonorStencil, OversetAssembly};
pub use provenance::Provenance;
pub use resolved::{Input, Resolved, Source};
pub use solver::{BodyLoads, OuterInfo, ReportQuantity, ReportSpec, Residual, Sample, Solver, SolverError, StepInfo};
pub use spatial::SpatialIndex;
pub use units::{Dim, Quantity};

/// The version of these contracts. Bumped on any breaking change; checkpoints and journals
/// record it.
pub const CONTRACT_VERSION: u32 = 1;
