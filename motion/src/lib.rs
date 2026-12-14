// SPDX-License-Identifier: AGPL-3.0-or-later
//! # fluidcraft-motion
//!
//! Everything in FluidCraft that moves, and everything specific to free-fall lifeboats, in pure
//! Rust with no mesh dependency:
//!
//! - [`body`]: the moving body object with its preflight checks (WP-MOT-01).
//! - [`sixdof`]: 6-DOF integrator and prescribed motion behind the [`MotionModel`] contract
//!   (WP-MOT-02).
//! - [`coupling`]: implicit fluid–body coupling with Aitken relaxation and the automatic
//!   explicit/implicit choice (WP-MOT-03).
//! - [`mesh_motion`]: whole-domain rigid motion (WP-MOT-04).
//! - [`launch`]: launch calculator ramp → tipping → free fall, hand-off to CFD (WP-MOT-05).
//! - [`series`], [`panels`]: uniform resampling and filtering with raw + filtered CSV
//!   (WP-REP-10), mesh-independent hull pressure panels (WP-REP-04).
//! - [`hydrostatics`]: mass check, floating equilibrium, GZ curve and self-righting (WP-VAL-14).
//! - [`mooring`]: mooring lines and spring couplings of a free body (quasi-static elastic
//!   catenary, springs, taut lines), their loads in the coupling loop and the offset curve.
//! - [`setup`]: conversions from the case setup (Body, Launch) and the motion preflight.
//! - [`glossary`]: plain-language glossary and field help for Studio and MCP.
//!
//! It implements the shared contracts of `fluidcraft-case` (S1), re-exported in [`contract`].

#![allow(rustdoc::broken_intra_doc_links)] // units in brackets, e.g. [m/s]
#![allow(clippy::needless_range_loop, clippy::should_implement_trait, clippy::type_complexity, clippy::neg_cmp_op_on_partial_ord, clippy::too_many_arguments)]

pub mod body;
pub mod contract;
pub mod coupling;
pub mod glossary;
pub mod hydrostatics;
pub mod launch;
pub mod math;
pub mod mesh_motion;
pub mod mooring;
pub mod panels;
pub mod series;
pub mod setup;
pub mod sixdof;
pub mod state;

pub use body::{BodySpec, Dofs, HullSurface, InertiaInput, InitialPose};
pub use contract::{BodyLoads, Checkpointable, Issue, MeshMotion, MeshUpdate, MotionModel, Resolved, RigidBodyState, Severity, Source, Transform};
pub use coupling::{choose_coupling, coupled_step, AitkenCoupler, CouplingMode, CouplingSettings, StepReport};
pub use launch::{HandOff, KeelLine, LaunchParams, LaunchPhase};
pub use math::{v3, Mat3, Quat, Vec3};
pub use mesh_motion::{frame_acceleration, gravity_in_body_frame, inverse_transform, swept_volume, WholeDomainMotion};
pub use sixdof::{MotionRow, Prescribed, PrescribedBody, SixDof, STANDARD_GRAVITY};
pub use state::{loads, Kinematics, NO_LOADS};
