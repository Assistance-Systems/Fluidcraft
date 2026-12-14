//! Where a mesher is, and asking it to stop: each stage reports the fraction of it done, and
//! checks between and inside its steps whether it was cancelled.

use crate::MeshError;
use std::sync::atomic::{AtomicBool, Ordering};

/// A stage of making a mesh, in the order they come.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Stage {
    /// Working out the sizes from the part and the settings.
    Plan,
    /// Reading a mesh file.
    Read,
    /// Splitting the cells where they must be finer (the octree).
    Refine,
    /// Moving the stepped wall onto the part's surface.
    Snap,
    /// Growing the prism layers off the walls.
    Layers,
    /// Checking the cells.
    Check,
}

impl Stage {
    /// The stage as it reads in "Meshing: snapping 60 %".
    pub fn word(self) -> &'static str {
        match self {
            Stage::Plan => "planning",
            Stage::Read => "reading",
            Stage::Refine => "refining",
            Stage::Snap => "snapping",
            Stage::Layers => "adding prism layers",
            Stage::Check => "checking",
        }
    }

    /// Its key in JSON: "snap".
    pub fn key(self) -> &'static str {
        match self {
            Stage::Plan => "plan",
            Stage::Read => "read",
            Stage::Refine => "refine",
            Stage::Snap => "snap",
            Stage::Layers => "layers",
            Stage::Check => "check",
        }
    }
}

/// Reports where a mesher is and tells it to stop. [`Progress::NONE`] does neither.
#[derive(Clone, Copy)]
pub struct Progress<'a> {
    report: Option<&'a (dyn Fn(Stage, f64) + Sync)>,
    cancel: Option<&'a AtomicBool>,
    /// About how many cells the mesh will have (0: not known), to tell how far refining is.
    expected: usize,
}

impl<'a> Progress<'a> {
    /// No reports, never cancelled.
    pub const NONE: Progress<'static> = Progress { report: None, cancel: None, expected: 0 };

    /// Report to `report` (the stage and the fraction of it done, 0 to 1); stop when `cancel`
    /// turns true.
    pub fn new(report: &'a (dyn Fn(Stage, f64) + Sync), cancel: &'a AtomicBool) -> Progress<'a> {
        Progress { report: Some(report), cancel: Some(cancel), expected: 0 }
    }

    /// The same, expecting about `cells` cells.
    pub fn expecting(self, cells: usize) -> Progress<'a> {
        Progress { expected: cells, ..self }
    }

    /// About how many cells the mesh will have (0: not known).
    pub fn expected(&self) -> usize {
        self.expected
    }

    /// The mesher is at `fraction` (0 to 1) of `stage`.
    pub fn at(&self, stage: Stage, fraction: f64) {
        if let Some(r) = self.report {
            r(stage, if fraction.is_nan() { 0.0 } else { fraction.clamp(0.0, 1.0) });
        }
    }

    /// True once the mesher was asked to stop.
    pub fn cancelled(&self) -> bool {
        self.cancel.is_some_and(|c| c.load(Ordering::Relaxed))
    }

    /// [`MeshError::Cancelled`] once the mesher was asked to stop.
    pub fn check(&self) -> Result<(), MeshError> {
        if self.cancelled() {
            Err(MeshError::Cancelled)
        } else {
            Ok(())
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::Mutex;

    #[test]
    fn reports_and_stops() {
        let seen = Mutex::new(vec![]);
        let report = |s: Stage, f: f64| seen.lock().unwrap().push((s, f));
        let cancel = AtomicBool::new(false);
        let p = Progress::new(&report, &cancel);
        p.at(Stage::Snap, 0.25);
        p.at(Stage::Layers, 7.0);
        assert!(p.check().is_ok());
        cancel.store(true, Ordering::Relaxed);
        assert!(matches!(p.check(), Err(MeshError::Cancelled)));
        assert_eq!(*seen.lock().unwrap(), [(Stage::Snap, 0.25), (Stage::Layers, 1.0)]);
        // no reports, never stopped
        Progress::NONE.at(Stage::Plan, 0.5);
        assert!(!Progress::NONE.cancelled());
        assert_eq!((Stage::Snap.word(), Stage::Layers.key()), ("snapping", "layers"));
    }
}
