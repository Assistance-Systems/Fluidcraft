// SPDX-License-Identifier: AGPL-3.0-or-later
//! Lagrangian particle tracking: droplets, dust, sand and bubbles carried by a computed flow.
//!
//! Each computed parcel stands for many real particles of one size. Parcels are released by
//! injectors ([`inject`]), moved by drag, gravity and buoyancy and the optional pressure-gradient,
//! virtual-mass and lift forces ([`physics`]), scattered by the turbulence with a random walk,
//! followed through the cells face to face ([`track`]) and sent on by the boundaries they reach
//! ([`cloud`]). The flow they move in is read from any solver's cell fields ([`flow`]).
//!
//! | Module | What it does |
//! |---|---|
//! | [`track`] | where a point is in the mesh and how it moves from cell to cell |
//! | [`physics`] | drag laws, forces, the exact velocity update over a step |
//! | [`flow`] | the carrier flow at a point: velocity, its gradient, turbulence |
//! | [`inject`] | start points, velocities and sizes of new parcels |
//! | [`cloud`] | the parcels of a case, their fates, tracks and coupling source |
//! | [`erosion`] | wall erosion by particle impacts (DNV, Oka, Finnie), Grant–Tabakoff rebound |
//! | [`droplet`] | droplet breakup (TAB, KH-RT), heating and evaporation |
//! | [`dem`] | the discrete element method: spheres that touch each other and the walls |
//! | [`impinge`] | droplets that reach a wall with a liquid film: deposition, Bai–Gosman regimes |
//! | [`rng`] | the random numbers (repeatable per parcel) |
//!
//! Sources (equations and concepts only): Macpherson, Nordin and Weller (2009), "Particle tracking
//! in unstructured, arbitrary polyhedral meshes for use in CFD and molecular dynamics", Commun.
//! Numer. Meth. Engng 25, 263–273; Maxey and Riley (1983), Phys. Fluids 26, 883–889; Gosman and
//! Ioannides (1983), J. Energy 7(6), 482–490; Crowe, Sharma and Stock (1977), J. Fluids Eng. 99,
//! 325–332; Crowe, Schwarzkopf, Sommerfeld and Tsuji (2012), "Multiphase Flows with Droplets and
//! Particles", 2nd ed., CRC Press.

pub mod cloud;
pub mod dem;
pub mod droplet;
pub mod erosion;
pub mod flow;
pub mod impinge;
pub mod inject;
pub mod physics;
mod restart;
pub mod rng;
pub mod track;

pub use cloud::{Cloud, CloudSetup, FilmHit, Parcel, PatchRule};
pub use flow::CarrierFlow;
pub use physics::{Fluid, Forces};
pub use track::{Move, Place, Tracker};
