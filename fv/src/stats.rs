// SPDX-License-Identifier: AGPL-3.0-or-later
//! Time statistics of a transient run: the running mean of velocity and pressure and the
//! resolved fluctuations about it (RMS of each velocity component and of pressure, the resolved
//! Reynolds shear stresses and turbulent kinetic energy). What a large-eddy or detached-eddy
//! simulation is compared with measurements by, and the mean flow of any unsteady run (STAR-CCM+
//! "field mean" and "field variance" monitors, Fluent "data sampling for time statistics").
//!
//! Every time step after the start adds the fields with weight Δt, by the weighted form of
//! Welford's update (West 1979): with W the summed weight and δ = x − x̄ before the update,
//! W ← W + w, x̄ ← x̄ + (w/W) δ, M ← M + w δ (y − ȳ_new). M/W is then the time-weighted
//! covariance of x and y, exact in floating point for long runs where summing x² would lose
//! the small fluctuations against the large mean.
//!
//! D. H. D. West, "Updating mean and variance estimates: an improved method", Commun. ACM 22
//! (1979) 532–535; B. P. Welford, "Note on a method for calculating corrected sums of squares
//! and products", Technometrics 4 (1962) 419–420.
#![allow(clippy::needless_range_loop)]

use fluidcraft_case::checkpoint::{CheckpointError, Reader, Writer};

/// Index pairs of the six second moments of velocity, in the order kept.
pub const PAIRS: [(usize, usize); 6] = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)];

/// Running time statistics of velocity and (kinematic) pressure in every cell.
#[derive(Clone, Debug, PartialEq)]
pub struct TimeStatistics {
    /// Simulated time from which steps are averaged, s.
    pub start: f64,
    /// Time averaged so far (the summed weight), s.
    pub time: f64,
    /// Steps averaged so far.
    pub samples: u64,
    pub mean_u: [Vec<f64>; 3],
    pub mean_p: Vec<f64>,
    /// Weighted sums of the products of velocity fluctuations, in the order of [`PAIRS`].
    pub m2_u: [Vec<f64>; 6],
    /// Weighted sum of the squared pressure fluctuations.
    pub m2_p: Vec<f64>,
}

impl TimeStatistics {
    /// Statistics of `n` cells that start at time `start`.
    pub fn new(n: usize, start: f64) -> TimeStatistics {
        TimeStatistics {
            start,
            time: 0.0,
            samples: 0,
            mean_u: std::array::from_fn(|_| vec![0.0; n]),
            mean_p: vec![0.0; n],
            m2_u: std::array::from_fn(|_| vec![0.0; n]),
            m2_p: vec![0.0; n],
        }
    }

    /// Add the fields at the end of a step that ended at `time` and lasted `dt`. Steps that end
    /// before the start are skipped. `u` are the velocity components, `p` the pressure.
    pub fn add(&mut self, time: f64, dt: f64, u: [&[f64]; 3], p: &[f64]) {
        if !(dt > 0.0 && dt.is_finite()) || time < self.start - 1e-12 * self.start.abs().max(dt) {
            return;
        }
        let w_new = self.time + dt;
        let r = dt / w_new;
        let n = self.mean_p.len();
        for c in 0..n {
            let d: [f64; 3] = std::array::from_fn(|i| u[i][c] - self.mean_u[i][c]);
            for i in 0..3 {
                self.mean_u[i][c] += r * d[i];
            }
            for (k, &(i, j)) in PAIRS.iter().enumerate() {
                // w δ_i (u_j − ū_j,new) = w δ_i δ_j (1 − r)
                self.m2_u[k][c] += dt * d[i] * d[j] * (1.0 - r);
            }
            let dp = p[c] - self.mean_p[c];
            self.mean_p[c] += r * dp;
            self.m2_p[c] += dt * dp * dp * (1.0 - r);
        }
        self.time = w_new;
        self.samples += 1;
    }

    /// The covariance u_i′u_j′ (time-weighted) of pair `k` of [`PAIRS`] in cell `c`.
    pub fn covariance(&self, k: usize, c: usize) -> f64 {
        if self.time > 0.0 {
            self.m2_u[k][c] / self.time
        } else {
            0.0
        }
    }

    /// Fields for scenes as (name, unit, components, values), with pressures in Pa (`rho` the
    /// density, as the solver's pressure is kinematic). Empty before the first averaged step.
    pub fn fields(&self, rho: f64) -> Vec<(&'static str, &'static str, usize, Vec<f64>)> {
        if self.samples == 0 {
            return vec![];
        }
        let n = self.mean_p.len();
        let vec3 = |f: &dyn Fn(usize, usize) -> f64| -> Vec<f64> {
            (0..n).flat_map(|c| [0, 1, 2].map(|i| f(c, i))).collect()
        };
        let t = self.time;
        let mean_u = vec3(&|c, i| self.mean_u[i][c]);
        let rms_u = vec3(&|c, i| (self.m2_u[i][c] / t).max(0.0).sqrt());
        let shear = vec3(&|c, i| self.m2_u[3 + i][c] / t);
        let tke = (0..n)
            .map(|c| 0.5 * (0..3).map(|i| self.m2_u[i][c] / t).sum::<f64>())
            .collect();
        vec![
            ("Mean velocity", "m/s", 3, mean_u),
            (
                "Mean pressure",
                "Pa",
                1,
                self.mean_p.iter().map(|p| p * rho).collect(),
            ),
            ("Velocity RMS", "m/s", 3, rms_u),
            (
                "Reynolds shear stresses (u'v', u'w', v'w')",
                "m²/s²",
                3,
                shear,
            ),
            ("Resolved turbulent kinetic energy", "m²/s²", 1, tke),
            (
                "Pressure RMS",
                "Pa",
                1,
                self.m2_p
                    .iter()
                    .map(|m| (m / t).max(0.0).sqrt() * rho)
                    .collect(),
            ),
        ]
    }

    /// Write to a checkpoint.
    pub fn save(&self, w: &mut Writer) {
        w.f64("stats.start", self.start);
        w.f64("stats.time", self.time);
        w.u64("stats.samples", self.samples);
        for i in 0..3 {
            w.f64s(&format!("stats.mean_u{i}"), &self.mean_u[i]);
        }
        w.f64s("stats.mean_p", &self.mean_p);
        for k in 0..6 {
            w.f64s(&format!("stats.m2_u{k}"), &self.m2_u[k]);
        }
        w.f64s("stats.m2_p", &self.m2_p);
    }

    /// Read from a checkpoint, if it has statistics (older checkpoints start them afresh).
    pub fn load(&mut self, r: &Reader) -> Result<(), CheckpointError> {
        if !r.has("stats.time") {
            return Ok(());
        }
        self.start = r.f64("stats.start")?;
        self.time = r.f64("stats.time")?;
        self.samples = r.u64("stats.samples")?;
        for i in 0..3 {
            r.f64s_into(&format!("stats.mean_u{i}"), &mut self.mean_u[i])?;
        }
        r.f64s_into("stats.mean_p", &mut self.mean_p)?;
        for k in 0..6 {
            r.f64s_into(&format!("stats.m2_u{k}"), &mut self.m2_u[k])?;
        }
        r.f64s_into("stats.m2_p", &mut self.m2_p)?;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mean_and_variance_of_a_sine_with_uneven_steps() {
        // u = 2 + sin(t), v = cos(t), sampled with steps of two sizes over whole periods: the
        // means are 2 and 0, the variances ½, the covariance 0
        let mut s = TimeStatistics::new(1, 1.0);
        let mut t = 0.0;
        let mut k = 0;
        while t < 1.0 + 40.0 * std::f64::consts::PI - 1e-9 {
            let dt = if k % 2 == 0 { 0.01 } else { 0.02 };
            t += dt;
            k += 1;
            // the value over the step, as its midpoint
            let tm = t - 0.5 * dt;
            s.add(t, dt, [&[2.0 + tm.sin()], &[tm.cos()], &[0.0]], &[3.0]);
        }
        assert!(s.time > 125.0 && s.time < 126.0, "{}", s.time);
        assert!((s.mean_u[0][0] - 2.0).abs() < 2e-3, "{}", s.mean_u[0][0]);
        assert!(s.mean_u[1][0].abs() < 2e-3);
        assert!(
            (s.covariance(0, 0) - 0.5).abs() < 2e-3,
            "{}",
            s.covariance(0, 0)
        );
        assert!((s.covariance(1, 0) - 0.5).abs() < 2e-3);
        assert!(s.covariance(3, 0).abs() < 2e-3);
        assert!((s.mean_p[0] - 3.0).abs() < 1e-12 && s.m2_p[0].abs() < 1e-12);
        let f = s.fields(1000.0);
        let tke = &f
            .iter()
            .find(|x| x.0 == "Resolved turbulent kinetic energy")
            .unwrap()
            .3;
        assert!((tke[0] - 0.5).abs() < 2e-3);
        let mp = &f.iter().find(|x| x.0 == "Mean pressure").unwrap().3;
        assert!((mp[0] - 3000.0).abs() < 1e-9);
    }

    #[test]
    fn steps_before_the_start_do_not_count() {
        let mut s = TimeStatistics::new(2, 0.5);
        s.add(0.25, 0.25, [&[9.0, 9.0], &[0.0; 2], &[0.0; 2]], &[0.0; 2]);
        assert_eq!(s.samples, 0);
        assert!(s.fields(1.0).is_empty());
        s.add(0.5, 0.25, [&[1.0, 2.0], &[0.0; 2], &[0.0; 2]], &[0.0; 2]);
        s.add(0.75, 0.25, [&[3.0, 2.0], &[0.0; 2], &[0.0; 2]], &[0.0; 2]);
        assert_eq!(s.samples, 2);
        assert_eq!(s.mean_u[0], vec![2.0, 2.0]);
        assert!((s.covariance(0, 0) - 1.0).abs() < 1e-12 && s.covariance(0, 1) == 0.0);
    }
}
