// SPDX-License-Identifier: AGPL-3.0-or-later
//! Wave theories for numerical wave tanks.
//!
//! A wave is described in its own frame: `x` along the direction it travels, `y` across it,
//! `z` up from the still water level (the sea bed at `z = -depth`). [`WaveField`] places it in a
//! simulation (still water level, up direction, heading, phase origin, ramp at the start).
//!
//! * Regular waves ([`regular`]): Airy (linear, 1st order), Stokes 2nd order, Stokes 5th order
//!   (Fenton 1985) and stream-function waves (the Fourier method of Rienecker & Fenton 1981,
//!   accurate to any height up to breaking and in shallow water). All of them come out as a
//!   [`RegularWave`]: a Fourier series for the surface and for the velocity potential, so the
//!   flow solver treats them alike.
//! * Irregular seas ([`irregular`]): Pierson–Moskowitz, JONSWAP or a tabulated spectrum, split
//!   into linear components with phases from a seed (repeatable) or focused into one crest at a
//!   given place and time (a NewWave-type focused wave), with optional directional spreading.
//! * [`choose`]: whether a wave can exist (breaking limit) and the simplest theory that is
//!   accurate enough, checked against the stream-function solution.
//!
//! Sources (clean room, papers and textbooks only):
//! * J. D. Fenton, *A fifth-order Stokes theory for steady waves*, J. Waterway Port Coastal
//!   Ocean Eng. 111(2), 1985 (coefficients, current criteria).
//! * M. M. Rienecker, J. D. Fenton, *A Fourier approximation method for steady water waves*,
//!   J. Fluid Mech. 104, 1981; J. D. Fenton, *The numerical solution of steady water wave
//!   problems*, Computers & Geosciences 14(3), 1988 (stream-function equations, height steps).
//! * R. G. Dean, R. A. Dalrymple, *Water wave mechanics for engineers and scientists*, World
//!   Scientific 1991 (linear and 2nd-order Stokes theory).
//! * DNV-RP-C205, *Environmental conditions and environmental loads* (Pierson–Moskowitz and
//!   JONSWAP spectra, peak enhancement from Tp/√Hs, cos-2s spreading, Wheeler stretching).
//! * K. Hasselmann et al., *Measurements of wind-wave growth and swell decay during the Joint
//!   North Sea Wave Project (JONSWAP)*, Dtsch. Hydrogr. Z. A8(12), 1973.
//! * J. D. Wheeler, *Method for calculating forces produced by irregular waves*, J. Petroleum
//!   Technology 22, 1970 (stretching).
//! * B. Le Méhauté, *An introduction to hydrodynamics and water waves*, Springer 1976, and
//!   J. H. Michell 1893 / R. Miche 1944 (breaking limit H/λ = 0.142 tanh kd).

pub mod choose;
pub mod field;
pub mod irregular;
pub mod regular;
pub mod stokes5;
pub mod stream;

pub use choose::{breaking_height, recommend, Recommendation};
pub use field::{Ramp, WaveField, WaveSpec};
pub use irregular::{Focus, IrregularSpec, IrregularWave, Spectrum, Spreading};
pub use regular::{CurrentCriterion, RegularWave, Theory};

/// Standard gravity, m/s² (every constructor takes g, so waves match the solver's gravity).
pub const G: f64 = 9.80665;

/// Velocity and surface of a wave at a point and time, in the wave's own frame
/// (x along the travel direction, y across, z up).
pub trait Wave: Send + Sync + std::fmt::Debug {
    /// Surface elevation above the still water level at horizontal position (x, y), time t.
    fn elevation(&self, x: f64, y: f64, t: f64) -> f64;
    /// Velocity at (x, y, z), time t. Above the surface the velocity of the surface point
    /// below is returned (the air there is carried along; a flow solver needs a value).
    fn velocity(&self, p: [f64; 3], t: f64) -> [f64; 3];
    /// Water depth (still water level to bed), m.
    fn depth(&self) -> f64;
    /// Typical wave length (the wave length of a regular wave, the peak wave length of a
    /// sea state), m: what meshes and damping zones are sized from.
    fn wave_length(&self) -> f64;
    /// Typical height (H of a regular wave, Hs of a sea state), m.
    fn height(&self) -> f64;
    /// Typical period (T of a regular wave, Tp of a sea state), s.
    fn period(&self) -> f64;
    /// Highest crest above the still water level, m (for the free-surface mesh band).
    fn crest(&self) -> f64;
    /// Deepest trough below the still water level, m (positive).
    fn trough(&self) -> f64;
}

/// `cosh(a)/cosh(b)` for a ≤ b without overflow in deep water.
pub(crate) fn cosh_ratio(a: f64, b: f64) -> f64 {
    ((a - b).exp() + (-a - b).exp()) / (1.0 + (-2.0 * b).exp())
}

/// `sinh(a)/cosh(b)` for a ≤ b without overflow in deep water.
pub(crate) fn sinh_ratio(a: f64, b: f64) -> f64 {
    ((a - b).exp() - (-a - b).exp()) / (1.0 + (-2.0 * b).exp())
}

/// Wave number of a linear wave of angular frequency `omega` (in a frame fixed to the bed)
/// in water of depth `d` on a current `u` along the wave, gravity `g`: ω = k u + √(g k tanh kd).
pub fn linear_wave_number(omega: f64, d: f64, u: f64, g: f64) -> f64 {
    // Start from deep water without current and do safeguarded Newton.
    let f = |k: f64| k * u + (g * k * (k * d).tanh()).sqrt() - omega;
    let mut k = omega * omega / g;
    // Shallow-water start is better when kd is small.
    if k * d < 0.5 {
        k = omega / (g * d).sqrt();
    }
    let (mut lo, mut hi) = (1e-12, f64::INFINITY);
    for _ in 0..200 {
        let v = f(k);
        if v.abs() < 1e-15 * omega.max(1e-30) {
            break;
        }
        if v > 0.0 {
            hi = k;
        } else {
            lo = k;
        }
        let h = 1e-7 * k;
        let dv = (f(k + h) - f(k - h)) / (2.0 * h);
        let mut kn = k - v / dv;
        if !(kn > lo && kn < hi) || !kn.is_finite() {
            kn = if hi.is_finite() { 0.5 * (lo + hi) } else { 2.0 * k };
        }
        k = kn;
    }
    k
}

/// Small deterministic random generator (SplitMix64), so a seed gives the same sea on every
/// machine and version.
#[derive(Clone, Debug)]
pub struct Rng(u64);

impl Rng {
    pub fn new(seed: u64) -> Rng {
        Rng(seed)
    }
    pub fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    /// Uniform in [0, 1).
    pub fn uniform(&mut self) -> f64 {
        (self.next_u64() >> 11) as f64 * (1.0 / (1u64 << 53) as f64)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn dispersion_limits() {
        // Deep water: ω² = g k.
        let k = linear_wave_number(1.0, 1000.0, 0.0, G);
        assert!((k - 1.0 / G).abs() < 1e-12);
        // Shallow water: ω = k √(g d).
        let k = linear_wave_number(0.01, 1.0, 0.0, G);
        assert!((k * (G).sqrt() / 0.01 - 1.0).abs() < 1e-4);
        // With a following current the waves get longer.
        let k0 = linear_wave_number(1.0, 20.0, 0.0, G);
        let k1 = linear_wave_number(1.0, 20.0, 1.0, G);
        assert!(k1 < k0);
        assert!((k1 * 1.0 + (G * k1 * (k1 * 20.0).tanh()).sqrt() - 1.0).abs() < 1e-12);
    }

    #[test]
    fn ratios_are_stable() {
        assert!((cosh_ratio(1.0, 2.0) - 1f64.cosh() / 2f64.cosh()).abs() < 1e-15);
        assert!((sinh_ratio(1.0, 2.0) - 1f64.sinh() / 2f64.cosh()).abs() < 1e-15);
        assert!(cosh_ratio(900.0, 1000.0).is_finite());
    }
}
