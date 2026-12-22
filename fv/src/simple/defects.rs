// SPDX-License-Identifier: AGPL-3.0-or-later
//! Read-only observation of assembled equations for mesh experiments.
use super::{FvMesh, LduMatrix, Simple};

/// Signed, cell-integrated b - Ax on entry to each momentum solve and
/// the first pressure solve of a single outer iteration. These are
/// algebraic defects and depend on the iteration and time step.
/// Inactive momentum directions have empty vectors.
#[derive(Default)]
pub struct CellDefects {
    pub momentum: [Vec<f64>; 3],
    pub pressure: Vec<f64>,
    /// First pressure matrix, in the same cell order as the signed defects.
    pub pressure_diagonal: Vec<f64>,
    /// One entry for each pressure pass, in order. The first initial
    /// residual is the pressure component of the outer convergence check.
    pub pressure_solves: Vec<crate::solve::SolveInfo>,
    requested: bool,
    recording: bool,
    complete: bool,
}

impl Simple {
    /// Request one observation before calling iterate or the CPU outer
    /// iteration. Re-arm for each iteration of interest. Re-arming
    /// invalidates the old result even if a device skips the CPU path.
    pub fn request_cell_defects(&mut self) {
        let d = self.defects.get_or_insert_with(Default::default);
        d.complete = false;
        d.requested = true;
    }

    /// No result for frozen, moving, variable-density or constrained flow.
    pub fn cell_defects(&self) -> Option<&CellDefects> {
        self.defects.as_deref().filter(|d| d.complete)
    }

    /// Release the optional buffers after a pilot run.
    pub fn clear_cell_defects(&mut self) {
        self.defects = None;
    }
}

fn rows(dst: &mut Vec<f64>, a: &LduMatrix, m: &FvMesh, x: &[f64]) {
    dst.resize(x.len(), 0.);
    a.mul(m, x, dst);
    for (value, &source) in dst.iter_mut().zip(&a.source) {
        *value = source - *value;
    }
}

impl CellDefects {
    pub(super) fn invalidate(&mut self) {
        self.complete = false;
    }

    pub(super) fn begin(&mut self, supported: bool) {
        self.recording = std::mem::take(&mut self.requested) && supported;
        self.complete = false;
        if self.recording {
            self.pressure_solves.clear();
            for v in &mut self.momentum {
                v.clear();
            }
        }
    }

    pub(super) fn momentum(&mut self, i: usize, a: &LduMatrix, m: &FvMesh, x: &[f64]) {
        if self.recording {
            rows(&mut self.momentum[i], a, m, x);
        }
    }

    pub(super) fn pressure(&mut self, a: &LduMatrix, m: &FvMesh, x: &[f64]) {
        if self.recording {
            rows(&mut self.pressure, a, m, x);
            self.pressure_diagonal.clone_from(&a.diag);
            self.complete = true;
            self.recording = false;
        }
    }

    pub(super) fn pressure_solve(&mut self, info: crate::solve::SolveInfo) {
        // The first assembled pressure row set completes recording before
        // the linear solves return. begin() clears this flag each iteration.
        if self.complete {
            self.pressure_solves.push(info);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::simple::{FlowBc, Settings};
    use fluidcraft_mesh::block::BlockMesh;

    fn channel() -> Simple {
        let m = BlockMesh::new([6, 4, 3], [0.; 3], [3., 1., 1.]).build().unwrap();
        Simple::new(
            FvMesh::new(m),
            &[
                ("xmin", FlowBc::inlet(|_| [1., 0., 0.])),
                ("xmax", FlowBc::Outlet(0.)),
                ("ymin", FlowBc::Wall([0.; 3])),
                ("ymax", FlowBc::Wall([0.; 3])),
                ("zmin", FlowBc::Symmetry),
                ("zmax", FlowBc::Symmetry),
            ],
            Settings::default(),
        ).unwrap()
    }

    #[test]
    fn observation_keeps_the_same_solution_and_expires() {
        let (mut a, mut b) = (channel(), channel());
        for _ in 0..3 {
            b.request_cell_defects();
            assert!(b.cell_defects().is_none());
            let (x, y) = (a.iterate(), b.iterate());
            assert_eq!((x.u, x.p, x.continuity), (y.u, y.p, y.continuity));
            assert_eq!(a.p.cells, b.p.cells);
            assert_eq!(a.flux, b.flux);
            let d = b.cell_defects().unwrap();
            assert_eq!(d.pressure.len(), a.m.n_cells());
            assert_eq!(d.pressure_diagonal.len(), a.m.n_cells());
            assert!(d.pressure_diagonal.iter().all(|v| v.is_finite() && *v > 0.));
            assert_eq!(d.pressure_solves.len(), 1);
            assert_eq!(d.pressure_solves[0].initial_residual, y.p);
            assert!(d.pressure.iter().any(|r| r.abs() > 0.));
            for (i, u) in d.momentum.iter().enumerate() {
                assert_eq!(u.len(), a.m.n_cells());
                assert_eq!(a.u[i].cells, b.u[i].cells);
            }
        }
        b.start_transient(0.1, crate::ops::TimeScheme::Euler);
        assert!(b.cell_defects().is_none());
        b.begin_step();
        b.request_cell_defects();
        b.iterate();
        b.end_step();
        assert!(b.cell_defects().is_some());
        b.begin_step();
        b.end_step();
        assert!(b.cell_defects().is_none());
        b.freeze.flow = true;
        b.request_cell_defects();
        b.iterate();
        assert!(b.cell_defects().is_none());
        b.clear_cell_defects();
        assert!(b.defects.is_none());
    }
}
