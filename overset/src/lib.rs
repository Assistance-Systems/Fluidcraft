// SPDX-License-Identifier: AGPL-3.0-or-later
//! Overset (chimera) meshes for the FluidCraft finite-volume solver.
//!
//! An overset case has a background mesh and one or more component meshes around bodies. The
//! meshes overlap; each cell is then one of
//!
//! * **active** – solved normally;
//! * **fringe** – near the edge of the region its mesh is responsible for; it takes its values
//!   by interpolation from a *donor* cell on another mesh;
//! * **hole** – inside a body, or covered by a mesh that resolves the region better; not solved;
//! * **orphan** – a fringe cell for which no donor was found (an error the user must fix).
//!
//! Modules:
//! * [`transform`] – rigid placement of a component mesh (rotation + translation)
//! * [`composite`] – the union of all component meshes, solved as one mesh
//! * [`contract`]  – the shared `OversetAssembly` contract: bodies move meshes, zone-local stencils
//! * [`clip`]      – exact overlap volume of two cells (for the coverage)
//! * [`assembly`]  – classification (hole cutting, fringe layers), donor search, interpolation
//!   weights, and the plain-language overlap check
//! * [`help`]      – glossary entries, field help and command-palette entries
//! * [`preview`]   – motion preview: the assembly along a body path, before any flow is run
//! * [`shapes`]    – body meshes for tests and examples (O-grid ring around a cylinder)
//! * [`issue`]     – findings of the overlap check, with a location and a fix
//!
//! The solver couples to the assembly through [`fluidcraft_fv::CellConstraint`]: fringe and
//! hole cells are frozen during each linear solve and refreshed by interpolation after each
//! outer iteration (lagged coupling, the first of the two steps in the roadmap's WP-FV-09).
//! The free-surface solver solves the pressure of all meshes as one, and only the velocities lag.
//!
//! The method follows the published descriptions of overset grid assembly: implicit hole
//! cutting by cell priority and overlap depth (Lee & Baeder 2003; Nakahashi, Togashi & Sharov
//! 2000), donor search by point location, and least-squares interpolation stencils that are
//! exact for linear fields.

pub mod assembly;
pub mod clip;
pub mod composite;
pub mod contract;
pub mod help;
pub mod issue;
pub mod moving;
pub mod preview;
pub mod shapes;
pub mod transform;

pub use assembly::{Assembly, CellKind, Coupling, DonorStencil, FreeSurfaceBand, Interpolation, Settings};
pub use composite::{rename_patches, Component, Composite};
pub use contract::Overset;
pub use issue::{Finding, Issue, Severity};
pub use moving::MovingOverset;
pub use transform::Rigid;
