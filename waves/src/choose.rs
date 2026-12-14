// SPDX-License-Identifier: AGPL-3.0-or-later
//! Can the wave exist, and which theory describes it well enough?
//!
//! The breaking limit is Fenton's fit to the highest waves computed by Williams (1981), from
//! J. D. Fenton, *Nonlinear wave theories*, in *The Sea* vol. 9, 1990: it tends to Michell's
//! deep-water limit H/λ = 0.1412 and to the highest solitary wave H/d = 0.833 in shallow water.
//!
//! The theory is chosen by measurement instead of a chart: the stream-function solution is
//! exact (to its truncation), so each simpler theory is compared with it for the crest height,
//! the horizontal velocity under the crest and the wave length, and the simplest one within
//! the tolerance is recommended. That reproduces the familiar regions of Le Méhauté's chart
//! (linear for small steepness, Stokes in deep and intermediate water, stream function in
//! shallow water and near breaking) without reading boundaries off a figure.

use crate::regular::{CurrentCriterion, RegularWave, Theory};
use serde::{Deserialize, Serialize};

/// Highest wave for a given λ/d (both dimensionless with d), Fenton 1990.
pub(crate) fn breaking_height_dimless(k: f64) -> f64 {
    let l = 2.0 * std::f64::consts::PI / k;
    let num = 0.141063 * l + 0.0095721 * l * l + 0.0077829 * l.powi(3);
    let den = 1.0 + 0.0788340 * l + 0.0317567 * l * l + 0.0093407 * l.powi(3);
    num / den
}

/// Highest possible (breaking) wave in water of depth `depth` for wave length `wave_length`, m.
pub fn breaking_height(wave_length: f64, depth: f64) -> f64 {
    breaking_height_dimless(2.0 * std::f64::consts::PI * depth / wave_length) * depth
}

/// The recommended theory for a regular wave and the numbers behind it.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Recommendation {
    pub theory: Theory,
    /// Wave length (stream-function), m.
    pub wave_length: f64,
    /// kd: deep water above π, shallow below about 0.3.
    pub kd: f64,
    /// H/λ.
    pub steepness: f64,
    /// H / H_breaking.
    pub breaking_ratio: f64,
    /// Ursell number H λ² / d³ (above about 25 Stokes theory fails).
    pub ursell: f64,
    /// Largest relative difference from the stream-function wave, per theory
    /// (None: the theory gives no solution).
    pub errors: Vec<(Theory, Option<f64>)>,
    /// Plain-language reason.
    pub reason: String,
}

/// Largest relative difference between two waves in crest height, crest velocity and length.
pub fn difference(a: &RegularWave, reference: &RegularWave) -> f64 {
    use crate::Wave;
    let dc = (a.crest() - reference.crest()).abs() / reference.height;
    let dt = (a.trough() - reference.trough()).abs() / reference.height;
    let ua = a.velocity_at(0.0, a.crest()).0 - a.current_euler;
    let ur = reference.velocity_at(0.0, reference.crest()).0 - reference.current_euler;
    let du = (ua - ur).abs() / ur.abs().max(1e-12);
    let dl = (a.wave_length() - reference.wave_length()).abs() / reference.wave_length();
    dc.max(dt).max(du).max(dl)
}

/// Recommend a theory for a regular wave: the simplest whose crest, crest velocity and wave
/// length are within `tolerance` (e.g. 0.02) of the stream-function wave. Fails when the wave
/// would break.
pub fn recommend(height: f64, period: f64, depth: f64, current: CurrentCriterion, tolerance: f64, g: f64) -> Result<Recommendation, String> {
    let reference = RegularWave::with_gravity(Theory::StreamFunction, height, period, depth, current, g)?;
    let lambda = reference.wave_length();
    let kd = reference.k * depth;
    let hb = breaking_height(lambda, depth);
    let mut errors = Vec::new();
    let mut chosen = None;
    for th in [Theory::Airy, Theory::Stokes2, Theory::Stokes5] {
        let e = RegularWave::with_gravity(th, height, period, depth, current, g).ok().map(|w| difference(&w, &reference)).filter(|e| e.is_finite());
        if chosen.is_none() && e.is_some_and(|e| e <= tolerance) {
            chosen = Some(th);
        }
        errors.push((th, e));
    }
    errors.push((Theory::StreamFunction, Some(0.0)));
    let ursell = height * lambda * lambda / depth.powi(3);
    let theory = chosen.unwrap_or(Theory::StreamFunction);
    let pct = |th: Theory| errors.iter().find(|(t, _)| *t == th).and_then(|(_, e)| *e).map(|e| format!("{:.1} %", 100.0 * e)).unwrap_or("no solution".into());
    let reason = match theory {
        Theory::Airy => format!("small wave (H/λ = {:.4}): linear theory is within {} of the exact wave", height / lambda, pct(Theory::Airy)),
        Theory::Stokes2 => format!("moderately steep wave: linear theory is off by {}, Stokes 2nd order by {}", pct(Theory::Airy), pct(Theory::Stokes2)),
        Theory::Stokes5 => format!("steep wave: Stokes 2nd order is off by {}, Stokes 5th order by {}", pct(Theory::Stokes2), pct(Theory::Stokes5)),
        Theory::StreamFunction => {
            if ursell > 25.0 || kd < 0.5 {
                format!(
                    "shallow water (kd = {kd:.2}, Ursell number {ursell:.0}): Stokes theory fails (5th order off by {}), the stream-function wave is exact",
                    pct(Theory::Stokes5)
                )
            } else {
                format!("very steep wave ({:.0} % of the breaking height): Stokes 5th order is off by {}", 100.0 * height / hb, pct(Theory::Stokes5))
            }
        }
    };
    Ok(Recommendation { theory, wave_length: lambda, kd, steepness: height / lambda, breaking_ratio: height / hb, ursell, errors, reason })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn breaking_limits() {
        // Deep water: H/λ → 0.1411.
        assert!((breaking_height(1.0, 100.0) - 0.141063).abs() < 1e-3);
        // Very long wave: H/d → 0.833.
        assert!((breaking_height(1e6, 1.0) - 0.833).abs() < 2e-3);
    }
}
