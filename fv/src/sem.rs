// SPDX-License-Identifier: AGPL-3.0-or-later
//! Synthetic turbulence at inlets for LES and DES: the synthetic eddy method of Jarrin,
//! Benhamadouche, Laurence & Prosser (2006). A steady inflow carries no resolved eddies, so
//! an LES must grow its own turbulence downstream; the method adds velocity fluctuations with
//! a given intensity and size to the inlet velocity at every time step.
//!
//! Eddies fill a box around the inlet faces, as long as the inlet plus one eddy size σ on each
//! side (in a frame with one axis along the inflow). Each has a position x_k and a sign
//! ε_k^i = ±1 per velocity component. The fluctuation at a face centre x is
//!
//! u′_i(x) = u_rms / √N Σ_k ε_k^i f_σ(x − x_k),  f_σ(x) = √(V_B / σ³) Π_d f(x_d / σ),
//!
//! with N eddies in the box of volume V_B and the shape function f(r) = √(3/2) (1 − |r|) for
//! |r| < 1 (zero beyond), normalised so that ∫ f² dr = 1. With the eddies spread uniformly
//! over the box, ⟨f_σ²⟩ = 1 and the fluctuations have the variance u_rms² in each component
//! and no correlation between components: isotropic Reynolds stresses (u_rms = I U from the
//! inlet's turbulence intensity I). The eddies travel with the inflow; one that leaves the box
//! downstream comes back at its upstream end at a new random place across the inlet, with new
//! signs. N = V_B / σ³, so the eddies overlap as the method intends.
//!
//! The eddy size σ is the inlet's turbulence length scale, but at least two inlet cells: a
//! grid cannot carry smaller eddies.
//!
//! N. Jarrin, S. Benhamadouche, D. Laurence & R. Prosser, "A synthetic-eddy-method for
//! generating inflow conditions for large-eddy simulations", Int. J. Heat Fluid Flow 27 (2006)
//! 585–593.

use crate::V3;
use fluidcraft_case::checkpoint::{CheckpointError, Reader, Writer};

/// The most eddies one inlet gets (a large inlet with small eddies), for the cost per step.
pub const MAX_EDDIES: usize = 20_000;

/// Repeatable random numbers (SplitMix64).
#[derive(Clone, Debug, PartialEq)]
struct Random(u64);

impl Random {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    /// Uniform in [0, 1).
    fn uniform(&mut self) -> f64 {
        (self.next() >> 11) as f64 / (1u64 << 53) as f64
    }

    fn sign(&mut self) -> f64 {
        if self.next() & 1 == 0 {
            1.0
        } else {
            -1.0
        }
    }
}

/// The synthetic eddies of one inlet.
#[derive(Clone, Debug, PartialEq)]
pub struct SyntheticEddies {
    /// The inflow direction and two directions across it (orthonormal).
    frame: [V3; 3],
    /// The face centres in that frame.
    points: Vec<V3>,
    /// The box the eddies live in, in that frame.
    lo: V3,
    hi: V3,
    /// Eddy size, m.
    pub sigma: f64,
    /// RMS of each velocity component, m/s.
    pub u_rms: f64,
    /// Speed the eddies travel with along the inflow, m/s.
    speed: f64,
    /// Positions (in the frame) and signs of the eddies.
    x: Vec<V3>,
    eps: Vec<V3>,
    rng: Random,
}

fn dot(a: V3, b: V3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// Two unit vectors across `e` (unit), making a right-handed frame with it.
fn across(e: V3) -> [V3; 2] {
    let pick = if e[0].abs() < 0.9 {
        [1.0, 0.0, 0.0]
    } else {
        [0.0, 1.0, 0.0]
    };
    let d = dot(pick, e);
    let t = [pick[0] - d * e[0], pick[1] - d * e[1], pick[2] - d * e[2]];
    let n = dot(t, t).sqrt();
    let t1 = t.map(|v| v / n);
    let t2 = [
        e[1] * t1[2] - e[2] * t1[1],
        e[2] * t1[0] - e[0] * t1[2],
        e[0] * t1[1] - e[1] * t1[0],
    ];
    [t1, t2]
}

/// The shape function f(r) = √(3/2) (1 − |r|), |r| < 1.
fn shape(r: f64) -> f64 {
    let a = r.abs();
    if a < 1.0 {
        (1.5f64).sqrt() * (1.0 - a)
    } else {
        0.0
    }
}

impl SyntheticEddies {
    /// Eddies for the inlet faces with centres `centres`, inflow direction `direction`, speed
    /// `speed` (m/s), turbulence intensity `intensity` (u′/U) and eddy size `sigma` (m); `seed`
    /// makes the sequence repeatable.
    pub fn new(
        centres: &[V3],
        direction: V3,
        speed: f64,
        intensity: f64,
        sigma: f64,
        seed: u64,
    ) -> SyntheticEddies {
        let n = dot(direction, direction).sqrt().max(1e-300);
        let e = direction.map(|d| d / n);
        let [t1, t2] = across(e);
        let frame = [e, t1, t2];
        let points: Vec<V3> = centres.iter().map(|c| frame.map(|a| dot(*c, a))).collect();
        let sigma = sigma.max(1e-9);
        let mut lo = [f64::INFINITY; 3];
        let mut hi = [f64::NEG_INFINITY; 3];
        for p in &points {
            for d in 0..3 {
                lo[d] = lo[d].min(p[d] - sigma);
                hi[d] = hi[d].max(p[d] + sigma);
            }
        }
        if points.is_empty() {
            (lo, hi) = ([0.0; 3], [0.0; 3]);
        }
        let volume: f64 = (0..3).map(|d| hi[d] - lo[d]).product();
        let count = ((volume / sigma.powi(3)).round() as usize).clamp(1, MAX_EDDIES);
        let mut s = SyntheticEddies {
            frame,
            points,
            lo,
            hi,
            sigma,
            u_rms: intensity.abs() * speed.abs(),
            speed: speed.abs(),
            x: Vec::with_capacity(count),
            eps: Vec::with_capacity(count),
            rng: Random(seed),
        };
        for _ in 0..count {
            let x = [0, 1, 2].map(|d| s.lo[d] + s.rng.uniform() * (s.hi[d] - s.lo[d]));
            let eps = [0, 1, 2].map(|_| s.rng.sign());
            s.x.push(x);
            s.eps.push(eps);
        }
        s
    }

    /// Number of eddies.
    pub fn len(&self) -> usize {
        self.x.len()
    }

    pub fn is_empty(&self) -> bool {
        self.x.is_empty()
    }

    /// Move the eddies with the inflow for a time step `dt`; those that leave the box come back
    /// at its upstream end, at a new place across the inlet and with new signs.
    pub fn advance(&mut self, dt: f64) {
        let length = self.hi[0] - self.lo[0];
        if length <= 0.0 {
            return;
        }
        for k in 0..self.x.len() {
            let mut s = self.x[k][0] + self.speed * dt;
            if s > self.hi[0] {
                s = self.lo[0] + (s - self.hi[0]) % length;
                self.x[k][1] = self.lo[1] + self.rng.uniform() * (self.hi[1] - self.lo[1]);
                self.x[k][2] = self.lo[2] + self.rng.uniform() * (self.hi[2] - self.lo[2]);
                self.eps[k] = [0, 1, 2].map(|_| self.rng.sign());
            }
            self.x[k][0] = s;
        }
    }

    /// The velocity fluctuation at every inlet face (global components), m/s.
    pub fn fluctuations(&self) -> Vec<V3> {
        let volume: f64 = (0..3).map(|d| self.hi[d] - self.lo[d]).product();
        let n = self.x.len().max(1) as f64;
        let scale = self.u_rms / n.sqrt() * (volume / self.sigma.powi(3)).sqrt();
        let inv = 1.0 / self.sigma;
        self.points
            .iter()
            .map(|p| {
                let mut u = [0.0; 3];
                for (x, eps) in self.x.iter().zip(&self.eps) {
                    let r = [0, 1, 2].map(|d| (p[d] - x[d]) * inv);
                    if r.iter().any(|v| v.abs() >= 1.0) {
                        continue;
                    }
                    let f = shape(r[0]) * shape(r[1]) * shape(r[2]);
                    for i in 0..3 {
                        u[i] += eps[i] * f;
                    }
                }
                // the signs are per global component: isotropic stresses need no rotation
                u.map(|v| v * scale)
            })
            .collect()
    }

    /// Write the eddies to a checkpoint under `key`.
    pub fn save(&self, w: &mut Writer, key: &str) {
        let flat = |v: &[V3]| -> Vec<f64> { v.iter().flat_map(|x| *x).collect() };
        w.f64s(&format!("{key}.x"), &flat(&self.x));
        w.f64s(&format!("{key}.eps"), &flat(&self.eps));
        w.u64(&format!("{key}.rng"), self.rng.0);
    }

    /// Read the eddies from a checkpoint. One without them, or with another number of them (the
    /// inlet's eddy size changed), keeps the fresh ones.
    pub fn load(&mut self, r: &Reader, key: &str) -> Result<(), CheckpointError> {
        if !r.has(&format!("{key}.rng")) {
            return Ok(());
        }
        let x = r.f64s(&format!("{key}.x"))?;
        let eps = r.f64s(&format!("{key}.eps"))?;
        if x.len() != 3 * self.x.len() || eps.len() != x.len() {
            return Ok(());
        }
        for k in 0..self.x.len() {
            self.x[k] = [x[3 * k], x[3 * k + 1], x[3 * k + 2]];
            self.eps[k] = [eps[3 * k], eps[3 * k + 1], eps[3 * k + 2]];
        }
        self.rng.0 = r.u64(&format!("{key}.rng"))?;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fluctuations_have_the_intensity_and_no_correlation() {
        // an inlet of 5 × 5 face centres 0.1 apart in the plane x = 0, flow along +x at 2 m/s,
        // 5 % intensity (u_rms = 0.1 m/s), eddies of 0.2 m
        let centres: Vec<V3> = (0..25)
            .map(|i| [0.0, 0.1 * (i % 5) as f64, 0.1 * (i / 5) as f64])
            .collect();
        let mut s = SyntheticEddies::new(&centres, [1.0, 0.0, 0.0], 2.0, 0.05, 0.2, 7);
        assert!(s.len() > 10, "{}", s.len());
        let (mut sum, mut sq, mut cross, mut n) = ([0.0; 3], [0.0; 3], 0.0, 0.0);
        for _ in 0..4000 {
            s.advance(0.02);
            for u in s.fluctuations() {
                for i in 0..3 {
                    sum[i] += u[i];
                    sq[i] += u[i] * u[i];
                }
                cross += u[0] * u[1];
                n += 1.0;
            }
        }
        for i in 0..3 {
            let mean = sum[i] / n;
            let rms = (sq[i] / n - mean * mean).sqrt();
            assert!(mean.abs() < 0.01, "component {i}: mean {mean}");
            assert!((rms - 0.1).abs() < 0.01, "component {i}: rms {rms}");
        }
        assert!((cross / n).abs() < 0.1 * 0.01, "{}", cross / n);
        // the eddies stay in their box
        assert!(s
            .x
            .iter()
            .all(|x| (0..3).all(|d| x[d] >= s.lo[d] - 1e-12 && x[d] <= s.hi[d] + 1e-12)));
    }

    #[test]
    fn repeatable_and_in_any_direction() {
        let centres: Vec<V3> = (0..9)
            .map(|i| [0.1 * (i % 3) as f64, 0.1 * (i / 3) as f64, 1.0])
            .collect();
        let make = || {
            let mut s = SyntheticEddies::new(&centres, [0.0, 0.0, -3.0], 1.0, 0.1, 0.15, 3);
            s.advance(0.05);
            s
        };
        let (a, b) = (make(), make());
        assert_eq!(a, b);
        let f = a.fluctuations();
        assert!(f.iter().all(|u| u.iter().all(|v| v.is_finite())));
        assert!(f.iter().any(|u| u.iter().any(|v| v.abs() > 0.0)));
        // the frame is orthonormal
        for i in 0..3 {
            for j in 0..3 {
                let d = dot(a.frame[i], a.frame[j]);
                assert!((d - if i == j { 1.0 } else { 0.0 }).abs() < 1e-12);
            }
        }
    }

    #[test]
    fn checkpoint_round_trip() {
        let centres: Vec<V3> = (0..4).map(|i| [0.0, 0.1 * i as f64, 0.0]).collect();
        let mut a = SyntheticEddies::new(&centres, [1.0, 0.0, 0.0], 1.0, 0.05, 0.1, 11);
        a.advance(0.3);
        let mut w = Writer::new();
        a.save(&mut w, "sem.0");
        let bytes = w.finish();
        let mut b = SyntheticEddies::new(&centres, [1.0, 0.0, 0.0], 1.0, 0.05, 0.1, 11);
        b.load(&Reader::new(bytes.clone()).unwrap(), "sem.0")
            .unwrap();
        assert_eq!(a, b);
        a.advance(0.1);
        b.advance(0.1);
        assert_eq!(a.fluctuations(), b.fluctuations());
        // larger eddies (fewer of them) keep their fresh start
        let fresh = SyntheticEddies::new(&centres, [1.0, 0.0, 0.0], 1.0, 0.05, 0.3, 11);
        assert_ne!(fresh.len(), a.len());
        let mut c = fresh.clone();
        c.load(&Reader::new(bytes).unwrap(), "sem.0").unwrap();
        assert_eq!(c, fresh);
    }
}
