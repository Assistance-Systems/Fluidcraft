// SPDX-License-Identifier: AGPL-3.0-or-later
//! # fluidcraft-fsi
//!
//! Fluid–structure interaction for FluidCraft: a structure carried by wall surfaces of the
//! flow, loaded by the fluid's pressure and friction, moving those surfaces and the mesh
//! around them. Partitioned: the flow solver and the structural solver each solve their own
//! equations and exchange loads and displacements at the wet surface.
//!
//! - [`structure`]: the [`StructuralSolver`] trait (loads in, displacements out, with the start
//!   of each step kept for sub-iterations) and the generalised-α time integrator.
//! - [`beam`], [`modal`], [`mount`]: the built-in structural models: an Euler–Bernoulli beam
//!   (flags, fins, cantilevers), a modal model (modes from a file or a beam) and a rigid body on
//!   springs and dampers (vortex-induced vibration).
//! - [`transfer`]: how points of the wet surface move with the structure, and the transpose
//!   that takes the fluid's face forces to the structure, conserving force and moment.
//! - [`morph`]: radial basis function mesh morphing with greedy point reduction and the
//!   cell-volume guard.
//! - [`coupling`]: explicit and implicit coupling, with constant relaxation, Aitken's Δ² method
//!   and IQN-ILS, and the coupling residual.
//! - [`protocol`]: the versioned exchange protocol an external structural solver (FieldCraft,
//!   CalculiX through an adapter) implements, and a reference client.
//! - [`flow`]: the coupled solver: the finite-volume flow solver with the structure, behind the
//!   shared solver contract, so runs from case files, Studio and the MCP server work alike.
//! - [`setup`]: builds the structural model from the case.

#![allow(clippy::needless_range_loop, clippy::too_many_arguments, clippy::type_complexity, clippy::result_large_err)]

pub mod beam;
pub mod coupling;
pub mod flow;
pub mod linalg;
pub mod modal;
pub mod morph;
pub mod mount;
pub mod protocol;
pub mod setup;
pub mod solid;
pub mod structure;
pub mod transfer;

pub use coupling::{Coupler, CouplerSettings};
pub use flow::FsiSolver;
pub use morph::Morpher;
pub use structure::{StructuralSolver, V3};
pub use transfer::Transfer;
