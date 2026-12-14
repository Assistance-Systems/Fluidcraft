// SPDX-License-Identifier: AGPL-3.0-or-later
//! Problems found by the overlap check, in plain language, with a place and a fix.
//!
//! A [`Finding`] carries more than the shared [`Issue`] contract: a 3D location (so Studio can
//! point at the problem), the number of cells and the fix as a separate sentence.
//! [`Finding::to_issue`] turns it into an `Issue` for `case.check` (fix → hint, place → location).

pub use fluidcraft_case::{Issue, Severity};
use fluidcraft_mesh::V3;
use std::fmt;

#[derive(Clone, Debug, PartialEq)]
pub struct Finding {
    pub severity: Severity,
    /// Tree node the issue belongs to (e.g. `Overset/Cylinder`).
    pub node: String,
    /// What is wrong, in plain words.
    pub message: String,
    /// What to do about it.
    pub fix: String,
    /// Where (a representative point), if the problem has a place.
    pub location: Option<V3>,
    /// Number of cells affected.
    pub cells: usize,
    /// Stable id of the rule that found it, for help pages and tests.
    pub rule: &'static str,
}

impl Finding {
    /// The shared contract form: the fix becomes the issue's hint and the place its location.
    pub fn to_issue(&self) -> Issue {
        let mut i = Issue::new(self.severity, self.node.as_str(), self.message.clone()).rule(self.rule).hint(self.fix.clone());
        if let Some(p) = self.location {
            i = i.at(p);
        }
        i
    }
}

impl fmt::Display for Finding {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let s = match self.severity {
            Severity::Error => "error",
            Severity::Warning => "warning",
            Severity::Info => "info",
        };
        write!(f, "{s} [{}] {}: {}", self.rule, self.node, self.message)?;
        if let Some(p) = self.location {
            write!(f, " (near x = {:.4}, y = {:.4}, z = {:.4})", p[0], p[1], p[2])?;
        }
        write!(f, " Fix: {}", self.fix)
    }
}
