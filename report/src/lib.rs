// SPDX-License-Identifier: AGPL-3.0-or-later
//! FluidCraft's reports and studies: what an engineer hands over after a run.
//!
//! * [`model`]  – the report as data: settings with their source (auto rule or user), goals,
//!   plots, figures, preflight findings and a QA stamp. Built by the command layer from a
//!   case and its run; this crate does not depend on the solver.
//! * [`html`]   – renders a [`model::Report`] to one self-contained HTML file (inline SVG plots
//!   and PNG scenes, light and dark, prints cleanly to PDF).
//! * [`plot`]   – the SVG line plots, thinned with min/max buckets so peaks survive.
//! * [`goals`]  – the convergence verdict of a goal history (traffic light with its rule).
//! * [`sections`] – hull pressure panels and numerical health (VOF mass error, CFL).
//! * [`resolution`] – cell size against Kolmogorov, Taylor and integral scales, y+ and δ.
//! * [`study`]  – parameter studies: design table (full factorial or one at a time), and the
//!   envelope over the results (worst variant per goal, governing variant).
//! * [`uncertainty`] – grid and time-step uncertainty of goals (GCI, Eça–Hoekstra safety factors).
//! * [`wind_comfort`] – the page of a study of the wind comfort round buildings, with its maps.
//! * [`stamp`]  – version, time and input hash for every report (QA-01).
//! * [`text`]   – the words of the report in English and Norwegian.

pub mod goals;
pub mod html;
pub mod model;
pub mod plot;
pub mod resolution;
pub mod sections;
pub mod stamp;
pub mod study;
pub mod text;
pub mod uncertainty;
pub mod wind_comfort;

pub use model::*;
