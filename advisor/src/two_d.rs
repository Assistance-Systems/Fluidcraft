// SPDX-License-Identifier: AGPL-3.0-or-later
//! Rules for a 2D case: a mesh one cell thick with empty front and back (`bp.mesh.two_d_chord`,
//! `bp.physics.two_d_scale_resolving`, `bp.physics.two_d_unsteady`). Two dimensions exist only
//! in theory: the 2D case is a section of a long body, good for checking a profile against a
//! reference (a wing section, a cylinder at low Reynolds number), and each rule says where that
//! stops.

use crate::{Facts, SolverKind};
use fluidcraft_case::setup::{Time, Turbulence};
use fluidcraft_case::{Issue, NodePath};
use serde::{Deserialize, Serialize};

/// What the case says about being two-dimensional.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct TwoDFacts {
    /// How thick the mesh is along Z, m.
    pub thickness: f64,
    /// How far the body reaches along X, m; None when the walls are all as long as the domain.
    pub chord: Option<f64>,
    /// A coefficient report divides by the chord: it has no reference values of its own.
    pub chord_used: bool,
    /// Reynolds number on the chord, when the speed and the viscosity are known.
    pub reynolds: Option<f64>,
}

/// Above this Reynolds number the wake of a blunt body is three-dimensional (a cylinder's from
/// about 190), so a transient 2D run of one over-predicts its forces.
pub const WAKE_3D_FROM_RE: f64 = 190.0;

pub(crate) fn rules(f: &Facts, v: &mut Vec<Issue>) {
    let Some(x) = &f.two_d else { return };
    if f.solver != SolverKind::Fv {
        return;
    }
    let node = NodePath::new(&["meshes"]);
    if x.chord.is_none() && x.chord_used {
        v.push(
            Issue::warning(
                node,
                "this is a 2D mesh but no wall is shorter than half the domain, so FluidCraft cannot tell which wall is the body: coefficients divide by 1 m² and 1 m unless you set them"
                    .to_string(),
            )
            .rule("bp.mesh.two_d_chord")
            .hint("import the mesh again so each surface's reach is kept, or set the reference area on each coefficient report to chord × thickness"),
        );
    }
    let Some(p) = &f.physics else { return };
    if matches!(p.turbulence, Turbulence::Les | Turbulence::Des) {
        v.push(
            Issue::warning(
                NodePath::new(&["physics", p.name.as_str()]),
                "large-eddy and detached-eddy simulation resolve three-dimensional turbulence, and a 2D case has one cell along Z: the eddies cannot form and the result is not a turbulent flow".to_string(),
            )
            .rule("bp.physics.two_d_scale_resolving")
            .hint("use a RANS model (k-ω SST) in 2D, or a mesh with cells along Z"),
        );
    }
    if p.time == Time::Transient && x.reynolds.is_some_and(|re| re > WAKE_3D_FROM_RE) && !matches!(p.turbulence, Turbulence::Les | Turbulence::Des) {
        v.push(
            Issue::info(
                NodePath::new(&["physics", p.name.as_str()]),
                format!(
                    "a transient 2D run at Reynolds number {:.0}: behind a blunt body the real wake turns three-dimensional above about {WAKE_3D_FROM_RE:.0}, and the 2D wake sheds too regularly, so its drag and lift swing too far; a streamlined section at a small angle of attack has no such wake",
                    x.reynolds.unwrap_or(0.0)
                ),
            )
            .rule("bp.physics.two_d_unsteady")
            .hint("treat the result as the section's flow, not the whole body's; compare with a 2D reference or a 3D run"),
        );
    }
}
