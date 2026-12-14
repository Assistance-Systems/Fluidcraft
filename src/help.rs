// SPDX-License-Identifier: AGPL-3.0-or-later
//! Glossary entries for the lattice Boltzmann solver and its run settings, for Studio
//! (tooltips, glossary panel, command palette) and the MCP server. Plain words first, the
//! STAR-CCM+/Fluent name in `synonyms`.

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
    GlossaryEntry {
        term: "Scene update",
        term_nb: "Oppdatering av scene",
        explanation: "How often a live picture is redrawn while the case runs: every N time steps, every N seconds of simulated time, or every N seconds on the clock. Only the plane shown is read back from the GPU, together with the forces, so even every step costs little.",
        synonyms: "STAR-CCM+: scene update trigger (iteration / time step / delta time); Fluent: animation frequency",
    },
    GlossaryEntry {
        term: "Residuals",
        term_nb: "Residualer",
        explanation: "How much the flow still changes from one time step to the next: the root-mean-square change of density (continuity) and of each velocity component (momentum) over the fluid cells, scaled so the first values are about 1. They fall by orders of magnitude as a steady flow settles; in unsteady flow (vortex shedding, turbulence) they level off, and the force plots tell more. Measured every 32 steps at about one step's cost.",
        synonyms: "STAR-CCM+/Fluent: Residuals plot (continuity, x/y/z-momentum)",
    },
    GlossaryEntry {
        term: "MLUPS",
        term_nb: "MLUPS",
        explanation: "Million lattice cell updates per second: how fast the lattice Boltzmann solver runs. Run time ≈ cells × steps / (MLUPS × 10⁶) seconds.",
        synonyms: "Solver throughput; cell updates per second",
    },
];
