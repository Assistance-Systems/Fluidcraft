// SPDX-License-Identifier: AGPL-3.0-or-later
//! Free-surface flow with the volume-of-fluid (VOF) method.
//!
//! The phase fraction α is 1 in water and 0 in air; cells cut by the free surface hold a
//! value in between. α is carried with the flow by [`alpha::advance`], which keeps the
//! surface sharp (a compressive face-value scheme of the HRIC or CICSAM type) and keeps α
//! inside [0, 1] while conserving the water volume exactly (a flux limiter in the
//! flux-corrected-transport style of Zalesak).
//!
//! Sources (clean room, papers only):
//! * O. Ubbink, *Numerical prediction of two fluid systems with sharp interfaces*, PhD thesis,
//!   Imperial College London, 1997 (CICSAM, normalised-variable formulation on unstructured
//!   meshes).
//! * S. Muzaferija, M. Perić, P. Sames, T. Schellin, *A two-fluid Navier–Stokes solver to
//!   simulate water entry*, 22nd Symp. Naval Hydrodynamics, 1998 (HRIC).
//! * S. T. Zalesak, *Fully multidimensional flux-corrected transport algorithms for fluids*,
//!   J. Comput. Phys. 31, 1979 (flux limiter, slotted-disk test).
//! * W. J. Rider, D. B. Kothe, *Reconstructing volume tracking*, J. Comput. Phys. 141, 1998
//!   (single-vortex deformation test).
//! * H. Jasak, *Error analysis and estimation for the finite volume method with applications
//!   to fluid flows*, PhD thesis, Imperial College London, 1996 (virtual upwind–upwind value
//!   on unstructured meshes).

// Cell and face loops index several arrays at once; iterator chains would hide the stencil.
#![allow(clippy::needless_range_loop)]

pub mod alpha;
pub mod case;
pub mod cavitation;
pub mod heat;
pub mod help;
pub mod init;
pub mod inter;
pub mod laws;
pub mod lee;
pub mod multi;
pub mod rotation;
pub mod run;
pub mod scale;
pub mod scale_case;
pub mod sliding;
pub mod surface_tension;
pub mod waves;
pub mod zones;

pub use alpha::{advance, interface_courant, AlphaSettings, AlphaStats, InterfaceScheme};
pub use cavitation::{Cavitation, MassTransfer};
pub use inter::{DampingZone, FreeSurfaceBc, Phases, Snapshot, StepReport, TwoPhase};
pub use multi::{Fluid, Multiphase, Region};
pub use run::{auto_time_step, FreeSurfaceRun, TimeStepControl};
pub use waves::{ForcingTarget, ForcingZone, WaveProbe};
