// SPDX-License-Identifier: AGPL-3.0-or-later
//! A rigid body on springs and dampers, free to move in one to three directions: the classic
//! set-up of vortex-induced vibration (an elastically mounted cylinder, Khalak & Williamson
//! 1997, J. Fluids Struct. 11:973–982). Each free direction is an independent oscillator
//! m ẍ + c ẋ + k x = F (the fluid force along it); the whole wet surface moves with the body.
//! The mass is the structure's alone: the fluid's added mass comes from the flow. The body's
//! weight is taken to be held by the springs, so x is measured from that rest position.

use crate::structure::{LinearDynamics, StructuralSolver, DEFAULT_RHO_INF, V3};
use crate::transfer::{Mapping, Transfer};
use fluidcraft_case::checkpoint::{CheckpointError, Reader, Writer};
use fluidcraft_case::fsi::MountSpec;

pub struct SpringMount {
    /// The axes (0 = x, 1 = y, 2 = z) the body moves along, in the order of its unknowns.
    pub axes: Vec<usize>,
    pub dynamics: LinearDynamics,
    freqs: Vec<f64>,
}

impl SpringMount {
    pub fn new(spec: &MountSpec) -> Result<SpringMount, String> {
        if let Some(p) = (fluidcraft_case::fsi::Structure::SpringMount(spec.clone())).problem() {
            return Err(p);
        }
        let axes: Vec<usize> = (0..3).filter(|&i| spec.free[i]).collect();
        let n = axes.len();
        let mut m = vec![0.0; n * n];
        let mut c = vec![0.0; n * n];
        let mut k = vec![0.0; n * n];
        for (j, &a) in axes.iter().enumerate() {
            m[j * n + j] = spec.mass;
            c[j * n + j] = spec.damping[a];
            k[j * n + j] = spec.stiffness[a];
        }
        let freqs = axes.iter().map(|&a| (spec.stiffness[a] / spec.mass).sqrt() / (2.0 * std::f64::consts::PI)).collect();
        Ok(SpringMount { axes, dynamics: LinearDynamics::new(n, m, c, k, DEFAULT_RHO_INF), freqs })
    }
}

impl StructuralSolver for SpringMount {
    fn name(&self) -> String {
        let dirs: Vec<&str> = self.axes.iter().map(|&a| ["x", "y", "z"][a]).collect();
        format!("spring-mounted rigid body, free in {}", dirs.join(" and "))
    }
    fn dofs(&self) -> usize {
        self.axes.len()
    }
    fn transfer(&self, points: &[V3], _mapping: Mapping) -> Result<Transfer, String> {
        let row: Vec<(usize, V3)> = self
            .axes
            .iter()
            .enumerate()
            .map(|(j, &a)| {
                let mut e = [0.0; 3];
                e[a] = 1.0;
                (j, e)
            })
            .collect();
        Ok(Transfer { n_dof: self.axes.len(), rows: vec![row; points.len()] })
    }
    fn begin_step(&mut self, dt: Option<f64>) -> Result<(), String> {
        self.dynamics.begin_step(dt)
    }
    fn solve(&mut self, forces: &[f64]) -> Result<Vec<f64>, String> {
        self.dynamics.solve(forces)
    }
    fn end_step(&mut self) -> Result<(), String> {
        self.dynamics.end_step();
        Ok(())
    }
    fn displacement(&self) -> Vec<f64> {
        self.dynamics.d.clone()
    }
    fn frequencies(&self) -> Vec<f64> {
        let mut f = self.freqs.clone();
        f.sort_by(f64::total_cmp);
        f
    }
    fn save(&self, w: &mut Writer) {
        self.dynamics.save(w)
    }
    fn load(&mut self, r: &mut Reader) -> Result<(), CheckpointError> {
        self.dynamics.load(r)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn damped_free_decay_matches_the_oscillator() {
        // m = 2 kg, k = 200 N/m (ω = 10 rad/s), ζ = 0.05: released from rest at x = 0.01 m
        let (m, k, z): (f64, f64, f64) = (2.0, 200.0, 0.05);
        let w = (k / m).sqrt();
        let spec = MountSpec { mass: m, free: [false, true, false], stiffness: [0.0, k, 0.0], damping: [0.0, 2.0 * z * w * m, 0.0] };
        let mut s = SpringMount::new(&spec).unwrap();
        s.dynamics.set_state(vec![0.01], vec![0.0], vec![-k * 0.01 / m], vec![0.0]);
        let dt = 2.0 * std::f64::consts::PI / w / 200.0;
        let steps = 400; // two periods
        for _ in 0..steps {
            s.begin_step(Some(dt)).unwrap();
            s.solve(&[0.0]).unwrap();
            s.end_step().unwrap();
        }
        let t = dt * steps as f64;
        let wd = w * (1.0 - z * z).sqrt();
        let exact = 0.01 * (-z * w * t).exp() * ((wd * t).cos() + z * w / wd * (wd * t).sin());
        assert!((s.displacement()[0] - exact).abs() < 1e-3 * 0.01, "{} vs {exact}", s.displacement()[0]);
        // the whole surface moves with the body; the load is the total force along y
        let t = s.transfer(&[[1.0, 2.0, 3.0], [0.0, 0.0, 0.0]], Mapping::Rbf).unwrap();
        assert_eq!(t.displacements(&[0.5]), vec![[0.0, 0.5, 0.0]; 2]);
        assert_eq!(t.forces(&[[1.0, 2.0, 3.0], [0.0, -0.5, 9.0]]), vec![1.5]);
        assert!((s.frequencies()[0] - w / (2.0 * std::f64::consts::PI)).abs() < 1e-12);
    }
}
