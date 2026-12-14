// SPDX-License-Identifier: AGPL-3.0-or-later
//! The shared contracts from `fluidcraft-case` (stream S1) that this crate implements, plus
//! small helpers to build issues and auto values the motion way.

pub use fluidcraft_case::{
    BodyLoads, CheckpointError, Checkpointable, Fix, Input, Issue, MeshMotion, MeshUpdate, MotionModel, NodePath, Reader, Resolved, RigidBodyState, Severity, Source, Transform,
    Writer,
};

/// Issue with a stable rule id whose message ends with plain-language advice. Issue.fix is
/// reserved for executable commands (every fix must be a real command with valid parameters),
/// so advice that needs the user's own numbers goes into the message.
pub(crate) fn advise(severity: Severity, node: &str, rule: &str, message: impl Into<String>, advice: &str) -> Issue {
    Issue::new(severity, node, format!("{} {advice}", message.into())).rule(rule)
}
