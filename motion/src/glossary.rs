// SPDX-License-Identifier: AGPL-3.0-or-later
//! Glossary entries and field help for the motion objects, for Studio (tooltips, glossary
//! panel, command palette) and the MCP server. Plain words first, the STAR-CCM+/Fluent name in
//! `synonyms` so experienced users find their way.

use serde::Serialize;

#[derive(Clone, Copy, Debug, Serialize)]
pub struct GlossaryEntry {
    pub term: &'static str,
    /// Norwegian UI word.
    pub term_nb: &'static str,
    pub explanation: &'static str,
    pub synonyms: &'static str,
}

pub const GLOSSARY: &[GlossaryEntry] = &[
    GlossaryEntry { term: "Moving body", term_nb: "Bevegelig legeme", explanation: "A solid object whose motion FluidCraft computes from the flow forces and gravity (or follows from a given path). Holds mass, centre of gravity, inertia, free motions and release time.", synonyms: "STAR-CCM+: DFBI body; Fluent: six-DOF zone" },
    GlossaryEntry { term: "6-DOF", term_nb: "6 frihetsgrader", explanation: "Six degrees of freedom: three translations (surge, sway, heave) and three rotations (roll, pitch, yaw). Each can be free or locked.", synonyms: "STAR-CCM+: 6-DOF body motion; Fluent: six DOF solver" },
    GlossaryEntry { term: "Centre of gravity", term_nb: "Tyngdepunkt (CG)", explanation: "The point where the body's weight acts. Moments and the body's position are taken about it.", synonyms: "COG, CG" },
    GlossaryEntry { term: "Inertia", term_nb: "Treghetsmoment", explanation: "How hard the body is to turn about each axis through the CG, in kg·m². Comes from the weight calculation, from radii of gyration (I = m·k²), or as an estimate from the hull.", synonyms: "Moment of inertia tensor, radii of gyration" },
    GlossaryEntry { term: "Added mass", term_nb: "Tilført masse", explanation: "Water that has to be accelerated together with the body. When it is comparable to the body's own mass (a lifeboat entering water), the flow and the motion must be iterated within each time step, which FluidCraft switches on automatically.", synonyms: "Hydrodynamic mass" },
    GlossaryEntry { term: "Implicit coupling", term_nb: "Implisitt kobling", explanation: "Within each time step, loads and motion are exchanged several times until they agree, with automatic (Aitken) relaxation. Needed for water entry.", synonyms: "STAR-CCM+: implicit DFBI; Fluent: implicit six-DOF update; strong coupling" },
    GlossaryEntry { term: "Whole-domain motion", term_nb: "Hele domenet beveger seg", explanation: "The complete mesh moves with the body as a solid block, so no cell is distorted. FluidCraft's default for one lifeboat in calm water.", synonyms: "STAR-CCM+: DFBI rotation and translation of the region; Fluent: rigid-body motion of the cell zone" },
    GlossaryEntry { term: "Prescribed motion", term_nb: "Foreskrevet bevegelse", explanation: "The body follows a given path (constant speed or a table), and the flow forces are only recorded. Used for the wedge at constant speed.", synonyms: "STAR-CCM+: motion specification; Fluent: profile / dynamic mesh with prescribed motion" },
    GlossaryEntry { term: "Release time", term_nb: "Slipptid", explanation: "The body is held still until this time, then moves freely.", synonyms: "STAR-CCM+: release time / ramp time" },
    GlossaryEntry { term: "Launch calculator", term_nb: "Utskytingskalkulator", explanation: "Computes how the lifeboat slides down the ramp, tips over its end and falls, and hands the CFD run its position, speed, pitch and pitch rate just above the water, so you never type an impact speed.", synonyms: "Launch phase / ramp phase simulation" },
    GlossaryEntry { term: "Pressure panel", term_nb: "Trykkpanel", explanation: "A patch of the hull over which the pressure is averaged, independent of the mesh, for structural design (peak, rise time).", synonyms: "Panel pressure, area-averaged slamming pressure" },
    GlossaryEntry { term: "Mass check", term_nb: "Massesjekk", explanation: "Before a drop run FluidCraft floats the boat in still water by hydrostatics and checks draft, trim, heel, stability and self-righting against the boat's data. A mismatch stops the run, because mass, CG or hull must then be wrong.", synonyms: "Hydrostatic check, floating position" },
    GlossaryEntry { term: "GM", term_nb: "Metasenterhøyde (GM)", explanation: "Initial stability: how far the metacentre lies above the CG. Positive GM means the boat returns upright from a small heel.", synonyms: "Metacentric height" },
    GlossaryEntry { term: "GZ curve", term_nb: "GZ-kurve (rettende arm)", explanation: "The righting lever at each heel angle. Positive pushes the boat back upright; an enclosed lifeboat must have positive GZ all the way to 180° (self-righting).", synonyms: "Righting lever curve, stability curve" },
];
