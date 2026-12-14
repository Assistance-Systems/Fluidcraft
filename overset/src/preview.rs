// SPDX-License-Identifier: AGPL-3.0-or-later
//! Motion preview: run the bodies along their path without any flow and check the overset
//! assembly at every sample, before a long run is started (WP-MOT-06).
//!
//! The answer is a list of plain-language findings that say *when* and *where* the meshes stop
//! fitting together (orphans when the body leaves the background, too little overlap near a
//! wall or the free surface), plus a per-sample table for a plot.

use crate::assembly::{CellKind, Counts};
use crate::contract::Overset;
use crate::issue::{Finding, Severity};
use fluidcraft_case::{OversetAssembly, RigidBodyState};
use fluidcraft_mesh::PolyMesh;

/// The assembly at one instant of the path.
#[derive(Clone, Debug)]
pub struct Sample {
    pub t: f64,
    pub counts: Vec<Counts>,
    pub overlap: usize,
    pub errors: usize,
    pub warnings: usize,
}

#[derive(Clone, Debug)]
pub struct MotionCheck {
    pub samples: Vec<Sample>,
    /// The first occurrence of each kind of problem, with its time in the message.
    pub findings: Vec<Finding>,
}

impl MotionCheck {
    /// True when no sample has an error.
    pub fn ok(&self) -> bool {
        self.samples.iter().all(|s| s.errors == 0)
    }
}

/// Classify at every `(t, body states)` of `path`, then put the bodies back where they were.
pub fn check_motion(o: &mut Overset, path: &[(f64, Vec<RigidBodyState>)]) -> MotionCheck {
    let meshes: Vec<PolyMesh> = o.composite.components.iter().map(|c| c.mesh.clone()).collect();
    let refs: Vec<&PolyMesh> = meshes.iter().collect();
    let saved: Vec<_> = o.composite.components.iter().map(|c| c.placement).collect();
    let mut samples = Vec::with_capacity(path.len());
    let mut findings: Vec<Finding> = Vec::new();
    for (t, states) in path {
        o.classify(&refs, states);
        let a = &o.assembly;
        let errors = a.issues.iter().filter(|i| i.severity == Severity::Error).count();
        let warnings = a.issues.iter().filter(|i| i.severity == Severity::Warning).count();
        for f in &a.issues {
            if !findings.iter().any(|g| g.rule == f.rule && g.node == f.node) {
                let mut g = f.clone();
                g.message = format!("At t = {t:.4} s: {}", g.message);
                findings.push(g);
            }
        }
        samples.push(Sample { t: *t, counts: a.counts.clone(), overlap: a.overlap.value, errors, warnings });
    }
    for (k, p) in saved.into_iter().enumerate() {
        o.composite.place(k, p);
    }
    o.assembly.assemble(&o.composite);
    o.refresh_stencils();
    MotionCheck { samples, findings }
}

/// Orphan count of a sample (all meshes).
pub fn orphans(s: &Sample) -> usize {
    s.counts.iter().map(|c| c[CellKind::Orphan as usize]).sum()
}
