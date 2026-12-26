// SPDX-License-Identifier: AGPL-3.0-or-later
//! Partitioned coupling of the flow and the structure within a time step.
//!
//! The coupling unknowns are the structure's generalised displacements x. One coupling
//! iteration solves the flow with the wet surface at x, takes the loads to the structure and
//! solves it: x̃ = S(F(x)). The residual r = x̃ − x measures how far loads and motion disagree.
//!
//! - **Explicit** ("loosely coupled", conventional serial staggered): one exchange per step,
//!   with the surface where it is predicted to be. Cheap, but when the structure is light
//!   compared with the fluid it moves (the added-mass effect) it is unstable whatever the time
//!   step (Causin, Gerbeau & Nobile 2005, Comput. Methods Appl. Mech. Engrg. 194:4506–4527;
//!   Förster, Wall & Ramm 2007, Comput. Methods Appl. Mech. Engrg. 196:1278–1293).
//! - **Implicit** ("strongly coupled"): iterate until ‖r‖ is below the tolerance, with
//!   - constant relaxation, x ← x + ω r;
//!   - Aitken's Δ² method, ω_k = −ω_{k−1} r_{k−1}ᵀ(r_k − r_{k−1}) / ‖r_k − r_{k−1}‖² (Irons &
//!     Tuck 1969, Int. J. Numer. Meth. Engng 1:275–277; Küttler & Wall 2008, Comput. Mech.
//!     43:61–72);
//!   - IQN-ILS, the interface quasi-Newton method with an inverse Jacobian from a least-squares
//!     model of the differences of earlier iterations (Degroote, Bathe & Vierendeels 2009,
//!     Computers & Structures 87:793–801): V c ≈ −r in least squares, then x ← x̃ + W c, with
//!     V and W the differences of the residuals and of the outputs, optionally kept from earlier
//!     time steps, and columns that add nothing new filtered out (Haelterman et al. 2016).
//!
//! The first iteration of a step starts from a prediction: linear extrapolation of the last
//! two converged steps.
//!
//! All norms weigh the unknowns by their length scale (metres per unit), so rotations and
//! modal amplitudes count like displacements.

use crate::linalg::{dot, least_squares};
use fluidcraft_case::checkpoint::{CheckpointError, Reader, Writer};
pub use fluidcraft_case::fsi::{Acceleration, CouplingScheme};

/// IQN-ILS drops a difference column whose part outside the span of the newer columns is
/// below this share of its length (the QR filter of Haelterman et al. 2016): nearly dependent
/// columns, typically old ones or ones made of the flow's convergence noise, otherwise make
/// the least-squares problem ill-posed and the update erratic.
pub const FILTER: f64 = 1e-2;

/// Settings of a [`Coupler`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CouplerSettings {
    pub scheme: CouplingScheme,
    pub acceleration: Acceleration,
    /// Relaxation of the first iteration (Aitken, IQN-ILS) or of all iterations (constant).
    pub relaxation: f64,
    /// Converged when the RMS residual is below this share of the RMS displacement.
    pub tolerance: f64,
    pub max_iterations: usize,
    /// IQN-ILS: earlier steps whose iterations are reused.
    pub reuse_steps: usize,
    /// Bounds for the Aitken factor.
    pub min_relaxation: f64,
    pub max_relaxation: f64,
    /// A displacement this small (RMS, m) counts as none, so a structure at rest converges.
    pub floor: f64,
}

impl Default for CouplerSettings {
    fn default() -> Self {
        CouplerSettings {
            scheme: CouplingScheme::Implicit,
            acceleration: Acceleration::IqnIls,
            relaxation: 0.5,
            tolerance: 1e-4,
            max_iterations: 20,
            reuse_steps: 0,
            min_relaxation: 1e-3,
            max_relaxation: 1.0,
            floor: 1e-9,
        }
    }
}

impl CouplerSettings {
    pub fn from_case(c: &fluidcraft_case::fsi::FsiCoupling) -> CouplerSettings {
        CouplerSettings {
            scheme: c.coupling,
            acceleration: c.acceleration,
            relaxation: c.relaxation,
            tolerance: c.tolerance,
            max_iterations: c.max_iterations,
            reuse_steps: c.reuse_steps,
            ..Default::default()
        }
    }
}

/// The coupling iteration of one structure.
#[derive(Clone, Debug)]
pub struct Coupler {
    pub settings: CouplerSettings,
    /// Metres per unit of each unknown.
    scale: Vec<f64>,
    /// Converged unknowns of the latest steps, oldest first (scaled).
    history: Vec<Vec<f64>>,
    /// The current input (scaled).
    x: Vec<f64>,
    pub iteration: usize,
    omega: f64,
    r_prev: Option<Vec<f64>>,
    xt_prev: Option<Vec<f64>>,
    /// IQN-ILS differences of this step (newest last) and of earlier steps (newest first).
    v: Vec<Vec<f64>>,
    w: Vec<Vec<f64>>,
    old: Vec<(Vec<Vec<f64>>, Vec<Vec<f64>>)>,
    /// RMS residual over RMS displacement of the latest iteration.
    pub residual: f64,
    pub converged: bool,
}

fn rms(a: &[f64]) -> f64 {
    (dot(a, a) / a.len().max(1) as f64).sqrt()
}

impl Coupler {
    /// A coupler for unknowns with these length scales (metres per unit).
    pub fn new(settings: CouplerSettings, scale: Vec<f64>) -> Coupler {
        let n = scale.len();
        Coupler {
            omega: settings.relaxation,
            settings,
            scale,
            history: vec![],
            x: vec![0.0; n],
            iteration: 0,
            r_prev: None,
            xt_prev: None,
            v: vec![],
            w: vec![],
            old: vec![],
            residual: f64::INFINITY,
            converged: false,
        }
    }

    fn to_scaled(&self, q: &[f64]) -> Vec<f64> {
        q.iter().zip(&self.scale).map(|(a, s)| a * s).collect()
    }

    fn unscaled(&self, y: &[f64]) -> Vec<f64> {
        y.iter().zip(&self.scale).map(|(a, s)| a / s).collect()
    }

    /// Where the structure will be at the end of the coming step: the last converged state,
    /// extrapolated linearly from the two before when `extrapolate`.
    pub fn predict(&self, extrapolate: bool) -> Vec<f64> {
        let n = self.scale.len();
        let y = match self.history.as_slice() {
            [] => vec![0.0; n],
            [.., a, b] if extrapolate => (0..n).map(|i| 2.0 * b[i] - a[i]).collect(),
            [.., b] => b.clone(),
        };
        self.unscaled(&y)
    }

    /// The structure starts at `q` (a restart, or a static start): it is the history.
    pub fn set_start(&mut self, q: &[f64]) {
        self.history = vec![self.to_scaled(q)];
    }

    /// Start a step's iterations from input `q0`.
    pub fn begin_step(&mut self, q0: &[f64]) {
        self.x = self.to_scaled(q0);
        self.iteration = 0;
        self.r_prev = None;
        self.xt_prev = None;
        self.v.clear();
        self.w.clear();
        self.converged = false;
        self.residual = f64::INFINITY;
        // Aitken: start from the last step's factor, at most the given one
        self.omega = match self.settings.acceleration {
            Acceleration::Aitken if self.history.len() > 1 => self.omega.clamp(self.settings.min_relaxation, self.settings.relaxation),
            _ => self.settings.relaxation,
        };
    }

    /// The input of the current iteration.
    pub fn input(&self) -> Vec<f64> {
        self.unscaled(&self.x)
    }

    /// The structure answered `qt` to the current input: book the residual and return the
    /// input of the next iteration. `converged` and `residual` say how far the step is.
    pub fn update(&mut self, qt: &[f64]) -> Vec<f64> {
        let s = self.settings;
        let xt = self.to_scaled(qt);
        let r: Vec<f64> = xt.iter().zip(&self.x).map(|(a, b)| a - b).collect();
        self.residual = rms(&r) / rms(&xt).max(s.floor);
        self.iteration += 1;
        self.converged = s.scheme == CouplingScheme::Explicit || self.residual <= s.tolerance;
        let next: Vec<f64> = match (s.scheme, s.acceleration) {
            (CouplingScheme::Explicit, _) => xt.clone(),
            (_, Acceleration::Constant) => self.relax(&r, s.relaxation),
            (_, Acceleration::Aitken) => {
                if let Some(rp) = &self.r_prev {
                    let d: Vec<f64> = r.iter().zip(rp).map(|(a, b)| a - b).collect();
                    let dd = dot(&d, &d);
                    if dd > 0.0 {
                        self.omega = (-self.omega * dot(rp, &d) / dd).clamp(s.min_relaxation, s.max_relaxation);
                    }
                }
                self.relax(&r, self.omega)
            }
            (_, Acceleration::IqnIls) => {
                if let (Some(rp), Some(xp)) = (&self.r_prev, &self.xt_prev) {
                    self.v.push(r.iter().zip(rp).map(|(a, b)| a - b).collect());
                    self.w.push(xt.iter().zip(xp).map(|(a, b)| a - b).collect());
                }
                // newest first: this step's columns, then earlier steps'
                let mut vc: Vec<Vec<f64>> = self.v.iter().rev().cloned().collect();
                let mut wc: Vec<Vec<f64>> = self.w.iter().rev().cloned().collect();
                for (ov, ow) in &self.old {
                    vc.extend(ov.iter().cloned());
                    wc.extend(ow.iter().cloned());
                }
                if vc.is_empty() {
                    self.relax(&r, s.relaxation)
                } else {
                    let minus_r: Vec<f64> = r.iter().map(|a| -a).collect();
                    let (c, kept) = least_squares(&vc, &minus_r, FILTER);
                    if !kept.iter().any(|k| *k) {
                        self.relax(&r, s.relaxation)
                    } else {
                        let mut nx = xt.clone();
                        for (j, wj) in wc.iter().enumerate() {
                            if kept[j] && c[j] != 0.0 {
                                for (a, b) in nx.iter_mut().zip(wj) {
                                    *a += c[j] * b;
                                }
                            }
                        }
                        nx
                    }
                }
            }
        };
        self.r_prev = Some(r);
        self.xt_prev = Some(xt);
        if !self.converged {
            self.x = next.clone();
        }
        self.unscaled(&next)
    }

    fn relax(&self, r: &[f64], omega: f64) -> Vec<f64> {
        self.x.iter().zip(r).map(|(a, b)| a + omega * b).collect()
    }

    /// Whether the step should stop iterating.
    pub fn done(&self) -> bool {
        self.converged || self.iteration >= self.settings.max_iterations
    }

    /// The step ended at `q` (the structure's accepted displacement).
    pub fn end_step(&mut self, q: &[f64]) {
        self.history.push(self.to_scaled(q));
        if self.history.len() > 3 {
            self.history.remove(0);
        }
        if self.settings.acceleration == Acceleration::IqnIls && self.settings.reuse_steps > 0 && !self.v.is_empty() {
            let v: Vec<Vec<f64>> = self.v.iter().rev().cloned().collect();
            let w: Vec<Vec<f64>> = self.w.iter().rev().cloned().collect();
            self.old.insert(0, (v, w));
            self.old.truncate(self.settings.reuse_steps);
        }
    }

    /// The Aitken factor now.
    pub fn relaxation(&self) -> f64 {
        self.omega
    }

    /// Write what the coming iterations go on from for a restart file. `midway`: also the round of iterations that is
    /// under way (a steady run is saved in the middle of one; a run in time between two).
    pub fn save(&self, w: &mut Writer, midway: bool) {
        w.f64("omega", self.omega);
        w.u64("history", self.history.len() as u64);
        for (i, h) in self.history.iter().enumerate() {
            w.f64s(&format!("history.{i}"), h);
        }
        w.u64("old", self.old.len() as u64);
        for (k, (v, x)) in self.old.iter().enumerate() {
            save_columns(w, &format!("old.{k}.v"), v);
            save_columns(w, &format!("old.{k}.w"), x);
        }
        if midway {
            w.u64("round.iteration", self.iteration as u64);
            w.f64("round.residual", self.residual);
            w.u64("round.converged", u64::from(self.converged));
            w.f64s("round.x", &self.x);
            for (name, x) in [("round.r", &self.r_prev), ("round.xt", &self.xt_prev)] {
                if let Some(x) = x {
                    w.f64s(name, x);
                }
            }
            save_columns(w, "round.v", &self.v);
            save_columns(w, "round.w", &self.w);
        }
    }

    /// Read what [`Coupler::save`] wrote. A file of version 0.13 or older has the history only: the
    /// iterations start afresh from it.
    pub fn load(&mut self, r: &mut Reader) -> Result<(), CheckpointError> {
        self.omega = r.f64("omega")?;
        let n = r.u64("history")? as usize;
        self.history = (0..n).map(|i| r.f64s(&format!("history.{i}"))).collect::<Result<_, _>>()?;
        let old = if r.has("old") { r.u64("old")? as usize } else { 0 };
        self.old = (0..old).map(|k| Ok((load_columns(r, &format!("old.{k}.v"))?, load_columns(r, &format!("old.{k}.w"))?))).collect::<Result<_, CheckpointError>>()?;
        if r.has("round.x") {
            self.iteration = r.u64("round.iteration")? as usize;
            self.residual = r.f64("round.residual")?;
            self.converged = r.u64("round.converged")? != 0;
            self.x = r.f64s("round.x")?;
            let optional = |name: &str| if r.has(name) { r.f64s(name).map(Some) } else { Ok(None) };
            (self.r_prev, self.xt_prev) = (optional("round.r")?, optional("round.xt")?);
            (self.v, self.w) = (load_columns(r, "round.v")?, load_columns(r, "round.w")?);
        }
        Ok(())
    }
}

fn save_columns(w: &mut Writer, name: &str, columns: &[Vec<f64>]) {
    w.u64(name, columns.len() as u64);
    for (i, c) in columns.iter().enumerate() {
        w.f64s(&format!("{name}.{i}"), c);
    }
}

fn load_columns(r: &Reader, name: &str) -> Result<Vec<Vec<f64>>, CheckpointError> {
    (0..r.u64(name)?).map(|i| r.f64s(&format!("{name}.{i}"))).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A toy linear coupled problem x̃ = A x + b, like a light structure in a dense fluid: A
    /// has an eigenvalue of −3 (the fixed-point iteration x ← x̃ diverges) and others close to
    /// zero and one.
    fn toy() -> (Vec<f64>, Vec<f64>, usize) {
        let n = 4;
        // A = Q diag(−3, −0.5, 0.6, 0.1) Qᵀ with a fixed orthogonal Q (a rotation in two planes)
        let (c1, s1, c2, s2) = (0.8f64, 0.6f64, 0.28f64, 0.96f64);
        let q = [c1, -s1, 0.0, 0.0, s1, c1, 0.0, 0.0, 0.0, 0.0, c2, -s2, 0.0, 0.0, s2, c2];
        let d = [-3.0, -0.5, 0.6, 0.1];
        let mut a = vec![0.0; n * n];
        for i in 0..n {
            for j in 0..n {
                a[i * n + j] = (0..n).map(|k| q[i * n + k] * d[k] * q[j * n + k]).sum();
            }
        }
        (a, vec![1.0, -2.0, 0.5, 3.0], n)
    }

    fn iterations(acc: Acceleration, omega: f64) -> (usize, Vec<f64>) {
        let (a, b, n) = toy();
        let s = CouplerSettings { acceleration: acc, relaxation: omega, tolerance: 1e-10, max_iterations: 500, ..Default::default() };
        let mut c = Coupler::new(s, vec![1.0; n]);
        c.begin_step(&vec![0.0; n]);
        let mut x = c.input();
        while !c.done() {
            let xt: Vec<f64> = (0..n).map(|i| (0..n).map(|j| a[i * n + j] * x[j]).sum::<f64>() + b[i]).collect();
            x = c.update(&xt);
        }
        assert!(c.converged, "{acc:?} did not converge: residual {}", c.residual);
        (c.iteration, x)
    }

    #[test]
    fn aitken_beats_fixed_relaxation_and_iqn_ils_is_fastest() {
        // the largest stable fixed factor is 2 / (1 + 3) = 0.5; a cautious user picks 0.2
        let (fixed, x) = iterations(Acceleration::Constant, 0.2);
        let (aitken, xa) = iterations(Acceleration::Aitken, 0.2);
        let (iqn, xi) = iterations(Acceleration::IqnIls, 0.2);
        assert!(aitken < fixed, "Aitken {aitken} vs fixed {fixed}");
        assert!(iqn <= aitken && iqn <= 7, "IQN-ILS {iqn} vs Aitken {aitken}");
        for i in 0..4 {
            assert!((x[i] - xa[i]).abs() < 1e-8 && (x[i] - xi[i]).abs() < 1e-8);
        }
    }

    #[test]
    fn explicit_converges_at_once_and_prediction_extrapolates() {
        let s = CouplerSettings { scheme: CouplingScheme::Explicit, ..Default::default() };
        let mut c = Coupler::new(s, vec![1.0, 2.0]);
        c.begin_step(&[0.0, 0.0]);
        let next = c.update(&[1.0, 1.0]);
        assert!(c.converged && c.done());
        assert_eq!(next, vec![1.0, 1.0]);
        c.end_step(&[1.0, 1.0]);
        c.end_step(&[2.0, 1.5]);
        assert_eq!(c.predict(true), vec![3.0, 2.0]);
        assert_eq!(c.predict(false), vec![2.0, 1.5]);
    }
}
