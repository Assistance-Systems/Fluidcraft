// SPDX-License-Identifier: AGPL-3.0-or-later
//! The structural side of a coupling: the [`StructuralSolver`] trait every structural model
//! implements (the built-in beam, modal model and spring-mounted body, and an external FE
//! solver behind the exchange protocol), and the time integrator the built-in linear models
//! share.
//!
//! A structural solver works in its own generalised displacements `q` (the coupling unknowns):
//! beam node translations and rotations, modal amplitudes, the body's translations, or the
//! nodal displacements of an external FE model. It tells the coupling how a point of the wet
//! surface moves with them ([`StructuralSolver::transfer`]); the fluid's face forces go back to
//! it through the transpose of the same map, which is what makes the load transfer conserve
//! force, moment and work.
//!
//! Each time step: [`begin_step`](StructuralSolver::begin_step) once (it keeps the start of the
//! step as a checkpoint), [`solve`](StructuralSolver::solve) with the latest loads as often as
//! the coupling iterates (each solve starts again from the checkpoint), then
//! [`end_step`](StructuralSolver::end_step) to accept the last solve.

use crate::linalg::{matvec, Lu};
use crate::transfer::{Mapping, Transfer};
use fluidcraft_case::checkpoint::{CheckpointError, Reader, Writer};

pub type V3 = [f64; 3];

/// A structural model coupled to the flow.
pub trait StructuralSolver: Send {
    /// Plain name, e.g. "Euler–Bernoulli beam, 20 elements".
    fn name(&self) -> String;
    /// Number of generalised displacements.
    fn dofs(&self) -> usize;
    /// Metres per unit of each generalised displacement (1 for a translation, a length for a
    /// rotation or a mode shape's scale), so coupling residuals weigh them alike.
    fn dof_scale(&self) -> Vec<f64> {
        vec![1.0; self.dofs()]
    }
    /// How the points `points` (positions as built, m) move with the generalised
    /// displacements. `mapping` picks the interpolation for models known at nodes only.
    fn transfer(&self, points: &[V3], mapping: Mapping) -> Result<Transfer, String>;
    /// Start a time step of `dt` seconds (`None`: a static solve, for steady flow). Keeps the
    /// state at the start of the step.
    fn begin_step(&mut self, dt: Option<f64>) -> Result<(), String>;
    /// Solve the step for the generalised forces `forces` (the transpose of the transfer
    /// applied to the fluid's face forces), from the start of the step; returns the
    /// generalised displacements at the end of the step.
    fn solve(&mut self, forces: &[f64]) -> Result<Vec<f64>, String>;
    /// Accept the last solve: it becomes the start of the next step.
    fn end_step(&mut self) -> Result<(), String>;
    /// The generalised displacements of the accepted state.
    fn displacement(&self) -> Vec<f64>;
    /// Natural frequencies in Hz, lowest first, when the model knows them.
    fn frequencies(&self) -> Vec<f64> {
        vec![]
    }
    /// The point (as built, m) whose displacement is worth watching, e.g. a cantilever's tip,
    /// when the model knows one.
    fn monitor_point(&self) -> Option<V3> {
        None
    }
    /// Save the accepted state for a restart.
    fn save(&self, w: &mut Writer);
    fn load(&mut self, r: &mut Reader) -> Result<(), CheckpointError>;
    /// The run is over (an external solver is told to stop).
    fn finish(&mut self, _reason: &str) {}
}

/// Parameters of the generalised-α method (Chung & Hulbert 1993, J. Appl. Mech. 60:371–375)
/// from the spectral radius at infinite frequency ρ∞: 1 is the trapezoidal rule (Newmark's
/// average acceleration, no numerical damping, Newmark 1959, J. Eng. Mech. Div. ASCE 85);
/// lower values damp the highest, unresolved frequencies, which partitioned FSI likes.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct GenAlpha {
    pub alpha_m: f64,
    pub alpha_f: f64,
    pub beta: f64,
    pub gamma: f64,
}

impl GenAlpha {
    pub fn new(rho_inf: f64) -> GenAlpha {
        let r = rho_inf.clamp(0.0, 1.0);
        let alpha_m = (2.0 * r - 1.0) / (r + 1.0);
        let alpha_f = r / (r + 1.0);
        let gamma = 0.5 - alpha_m + alpha_f;
        let beta = 0.25 * (1.0 - alpha_m + alpha_f).powi(2);
        GenAlpha { alpha_m, alpha_f, beta, gamma }
    }
}

/// Default ρ∞ of the built-in models: a little numerical damping of the highest modes, second
/// order accurate, period error under 1 % at 20 steps per period.
pub const DEFAULT_RHO_INF: f64 = 0.9;

/// M ä + C v̇ + K d = F for small dense systems, integrated with the generalised-α method, or
/// solved statically (K d = F). Keeps the accepted state and a trial state, so a step can be
/// solved several times with new loads.
#[derive(Clone, Debug)]
pub struct LinearDynamics {
    pub n: usize,
    pub m: Vec<f64>,
    pub c: Vec<f64>,
    pub k: Vec<f64>,
    pub scheme: GenAlpha,
    /// Accepted state: displacement, velocity, acceleration and the load it was in balance with.
    pub d: Vec<f64>,
    pub v: Vec<f64>,
    pub a: Vec<f64>,
    pub f: Vec<f64>,
    /// Trial state of the current step.
    pub trial: Option<(Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>)>,
    dt: Option<f64>,
    /// Factorised effective matrix and the step it was made for (None: static).
    lu: Option<(Option<f64>, Lu)>,
}

impl LinearDynamics {
    pub fn new(n: usize, m: Vec<f64>, c: Vec<f64>, k: Vec<f64>, rho_inf: f64) -> LinearDynamics {
        LinearDynamics { n, m, c, k, scheme: GenAlpha::new(rho_inf), d: vec![0.0; n], v: vec![0.0; n], a: vec![0.0; n], f: vec![0.0; n], trial: None, dt: None, lu: None }
    }

    pub fn begin_step(&mut self, dt: Option<f64>) -> Result<(), String> {
        if let Some(h) = dt {
            if !(h.is_finite() && h > 0.0) {
                return Err(format!("the structure's time step must be above zero (got {h})"));
            }
        }
        self.dt = dt;
        self.trial = None;
        let fresh = match &self.lu {
            Some((made, _)) => *made != dt,
            None => true,
        };
        if fresh {
            let n = self.n;
            let mat: Vec<f64> = match dt {
                None => self.k.clone(),
                Some(h) => {
                    let s = self.scheme;
                    (0..n * n).map(|i| (1.0 - s.alpha_m) * self.m[i] + (1.0 - s.alpha_f) * s.gamma * h * self.c[i] + (1.0 - s.alpha_f) * s.beta * h * h * self.k[i]).collect()
                }
            };
            let lu = Lu::new(n, mat)
                .map_err(|e| format!("the structure cannot be solved: {e} (is it held in place? a free beam or a spring of zero stiffness has nothing to hold it)"))?;
            self.lu = Some((dt, lu));
        }
        Ok(())
    }

    /// Solve the step for load `f_new` (at the end of the step); returns the displacement.
    pub fn solve(&mut self, f_new: &[f64]) -> Result<Vec<f64>, String> {
        let n = self.n;
        let (_, lu) = self.lu.as_ref().ok_or("begin the step first")?;
        let out = match self.dt {
            None => {
                let d = lu.solve(f_new);
                (d, vec![0.0; n], vec![0.0; n], f_new.to_vec())
            }
            Some(h) => {
                let s = self.scheme;
                // predictors without the new acceleration
                let dh: Vec<f64> = (0..n).map(|i| self.d[i] + h * self.v[i] + h * h * (0.5 - s.beta) * self.a[i]).collect();
                let vh: Vec<f64> = (0..n).map(|i| self.v[i] + h * (1.0 - s.gamma) * self.a[i]).collect();
                let ma = matvec(n, &self.m, &self.a);
                let cv: Vec<f64> = matvec(n, &self.c, &(0..n).map(|i| (1.0 - s.alpha_f) * vh[i] + s.alpha_f * self.v[i]).collect::<Vec<f64>>());
                let kd: Vec<f64> = matvec(n, &self.k, &(0..n).map(|i| (1.0 - s.alpha_f) * dh[i] + s.alpha_f * self.d[i]).collect::<Vec<f64>>());
                let rhs: Vec<f64> = (0..n).map(|i| (1.0 - s.alpha_f) * f_new[i] + s.alpha_f * self.f[i] - s.alpha_m * ma[i] - cv[i] - kd[i]).collect();
                let a = lu.solve(&rhs);
                let d: Vec<f64> = (0..n).map(|i| dh[i] + s.beta * h * h * a[i]).collect();
                let v: Vec<f64> = (0..n).map(|i| vh[i] + s.gamma * h * a[i]).collect();
                (d, v, a, f_new.to_vec())
            }
        };
        if out.0.iter().any(|x| !x.is_finite()) {
            return Err("the structure's displacement is not a number: the loads diverged".into());
        }
        let d = out.0.clone();
        self.trial = Some(out);
        Ok(d)
    }

    pub fn end_step(&mut self) {
        if let Some((d, v, a, f)) = self.trial.take() {
            self.d = d;
            self.v = v;
            self.a = a;
            self.f = f;
        }
    }

    /// Start from rest at the displacement in balance with load `f` (statically), so a run
    /// that begins with the flow already loading the structure has no start-up shock.
    pub fn set_state(&mut self, d: Vec<f64>, v: Vec<f64>, a: Vec<f64>, f: Vec<f64>) {
        self.d = d;
        self.v = v;
        self.a = a;
        self.f = f;
    }

    pub fn save(&self, w: &mut Writer) {
        w.f64s("d", &self.d);
        w.f64s("v", &self.v);
        w.f64s("a", &self.a);
        w.f64s("f", &self.f);
    }

    pub fn load(&mut self, r: &mut Reader) -> Result<(), CheckpointError> {
        r.f64s_into("d", &mut self.d)?;
        r.f64s_into("v", &mut self.v)?;
        r.f64s_into("a", &mut self.a)?;
        r.f64s_into("f", &mut self.f)?;
        self.trial = None;
        Ok(())
    }
}

/// Natural frequencies (Hz) of K φ = ω² M φ, lowest first.
pub fn natural_frequencies(n: usize, k: &[f64], m: &[f64]) -> Vec<f64> {
    match crate::linalg::gen_eigen(n, k, m) {
        Ok((vals, _)) => vals.iter().map(|l| l.max(0.0).sqrt() / (2.0 * std::f64::consts::PI)).collect(),
        Err(_) => vec![],
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn trapezoidal_oscillator_keeps_its_amplitude_and_period() {
        // m = 1, k = (2π)²: period 1 s; released from d = 1
        let k = (2.0 * std::f64::consts::PI).powi(2);
        let mut s = LinearDynamics::new(1, vec![1.0], vec![0.0], vec![k], 1.0);
        s.set_state(vec![1.0], vec![0.0], vec![-k], vec![0.0]);
        let n = 50;
        for _ in 0..n {
            s.begin_step(Some(1.0 / n as f64)).unwrap();
            s.solve(&[0.0]).unwrap();
            s.end_step();
        }
        // after one period: back near 1 (period elongation of the trapezoidal rule ~0.3 % at 50
        // steps per period, Bathe 2014 Fig. 9.3)
        assert!((s.d[0] - 1.0).abs() < 0.01, "{}", s.d[0]);
        let energy = 0.5 * s.v[0] * s.v[0] + 0.5 * k * s.d[0] * s.d[0];
        assert!((energy - 0.5 * k).abs() < 1e-9 * k, "energy is conserved");
    }

    #[test]
    fn static_solve_and_repeat_from_checkpoint() {
        let mut s = LinearDynamics::new(1, vec![2.0], vec![0.0], vec![4.0], DEFAULT_RHO_INF);
        s.begin_step(None).unwrap();
        assert_eq!(s.solve(&[8.0]).unwrap(), vec![2.0]);
        s.begin_step(Some(0.1)).unwrap();
        let a = s.solve(&[1.0]).unwrap();
        let b = s.solve(&[1.0]).unwrap();
        assert_eq!(a, b, "each solve starts from the step's start");
    }
}
