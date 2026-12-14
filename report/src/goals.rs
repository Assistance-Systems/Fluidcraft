// SPDX-License-Identifier: AGPL-3.0-or-later
//! Statistics and the convergence verdict of one goal's history.
//!
//! The verdict uses the *drift of the mean*: the last `window` of the run is split in two
//! halves and their means compared. A signal that oscillates steadily (vortex shedding) has a
//! steady mean and passes; one that still creeps does not. The rule and its thresholds are
//! data ([`ConvergenceRule`]) and are printed next to every verdict, so nothing is hidden.

use crate::model::Light;
use serde::{Deserialize, Serialize};

/// When a goal counts as converged.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct ConvergenceRule {
    /// Fraction of the run, at the end, that the statistics are taken over.
    pub window: f64,
    /// Drift of the mean below this (fraction of |mean|) is green.
    pub green: f64,
    /// Below this is yellow; above is red.
    pub yellow: f64,
    /// Fewer samples in the window than this gives grey (not enough data).
    pub min_samples: usize,
    /// Fraction of the run at the start that the peak leaves out (start-up transient). Zero
    /// for transient cases where the start matters (a drop, an impact).
    pub skip: f64,
}

impl Default for ConvergenceRule {
    fn default() -> Self {
        ConvergenceRule { window: 0.25, green: 0.01, yellow: 0.05, min_samples: 8, skip: 0.1 }
    }
}

impl ConvergenceRule {
    /// The rule in plain words, for the report.
    pub fn describe(&self, nb: bool) -> String {
        let (w, g, y) = (self.window * 100.0, self.green * 100.0, self.yellow * 100.0);
        if nb {
            format!("auto: middelverdien i siste {w:.0} % av kjøringen, delt i to halvdeler; drift under {g} % er grønn, under {y} % gul. Toppen ser bort fra de første {:.0} % (oppstart).", self.skip * 100.0)
        } else {
            format!("auto: mean over the last {w:.0} % of the run, split in two halves; drift below {g} % is green, below {y} % yellow. The peak leaves out the first {:.0} % (start-up).", self.skip * 100.0)
        }
    }
}

/// What the report says about one goal.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct GoalStats {
    pub samples: usize,
    pub latest: Option<f64>,
    /// Mean over the window: the value to quote.
    pub mean: Option<f64>,
    /// Smallest and largest value over the window.
    pub min: Option<f64>,
    pub max: Option<f64>,
    /// Peak over the whole run (largest |value|, sign kept) and when it happened.
    pub peak: Option<f64>,
    pub peak_at: Option<f64>,
    /// |mean of 2nd half − mean of 1st half| of the window, over |mean|.
    pub drift: Option<f64>,
    pub light: Light,
    pub rule: ConvergenceRule,
}

impl GoalStats {
    /// Statistics of `y` sampled at `t` (same length).
    pub fn of(t: &[f64], y: &[f64], rule: ConvergenceRule) -> GoalStats {
        let n = y.len().min(t.len());
        let (t, y) = (&t[..n], &y[..n]);
        let mut s = GoalStats { samples: n, latest: y.last().copied(), mean: None, min: None, max: None, peak: None, peak_at: None, drift: None, light: Light::Grey, rule };
        if n == 0 {
            return s;
        }
        // the peak leaves out the start-up transient (the first `rule.skip` of the run)
        let t_from = t[0] + rule.skip * (t[n - 1] - t[0]);
        let ip = (0..n).filter(|&i| y[i].is_finite() && t[i] >= t_from).max_by(|&a, &b| y[a].abs().total_cmp(&y[b].abs()));
        if let Some(i) = ip {
            s.peak = Some(y[i]);
            s.peak_at = Some(t[i]);
        }
        let start = n - ((n as f64 * rule.window.clamp(0.0, 1.0)).round() as usize).clamp(1, n);
        let w = &y[start..];
        let mean = |v: &[f64]| v.iter().sum::<f64>() / v.len() as f64;
        let m = mean(w);
        s.mean = Some(m);
        s.min = w.iter().copied().reduce(f64::min);
        s.max = w.iter().copied().reduce(f64::max);
        if w.len() >= rule.min_samples.max(2) {
            let h = w.len() / 2;
            let (a, b) = (mean(&w[..h]), mean(&w[h..]));
            // scale: |mean|, or the window's amplitude for a goal that converges to zero
            let amp = s.max.unwrap() - s.min.unwrap();
            let scale = m.abs().max(0.5 * amp).max(1e-300);
            let d = (b - a).abs() / scale;
            s.drift = Some(d);
            s.light = if !d.is_finite() {
                Light::Red
            } else if d < rule.green {
                Light::Green
            } else if d < rule.yellow {
                Light::Yellow
            } else {
                Light::Red
            };
        }
        if !m.is_finite() {
            s.light = Light::Red;
        }
        s
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn ts(n: usize) -> Vec<f64> {
        (0..n).map(|i| i as f64 * 0.01).collect()
    }

    #[test]
    fn steady_oscillation_is_green() {
        let t = ts(4000);
        let y: Vec<f64> = t.iter().map(|t| 1.2 + 0.1 * (2.0 * std::f64::consts::PI * 3.0 * t).sin()).collect();
        let s = GoalStats::of(&t, &y, ConvergenceRule::default());
        assert_eq!(s.light, Light::Green, "{s:?}");
        assert!((s.mean.unwrap() - 1.2).abs() < 1e-3);
        assert!((s.peak.unwrap() - 1.3).abs() < 1e-3);
    }

    #[test]
    fn creeping_signal_is_red() {
        let t = ts(1000);
        let y: Vec<f64> = t.iter().map(|t| 1.0 + t).collect();
        assert_eq!(GoalStats::of(&t, &y, ConvergenceRule::default()).light, Light::Red);
    }

    #[test]
    fn short_history_is_grey() {
        let s = GoalStats::of(&[0.0, 1.0], &[1.0, 1.0], ConvergenceRule::default());
        assert_eq!(s.light, Light::Grey);
        assert_eq!(s.mean, Some(1.0));
    }

    #[test]
    fn nan_is_red() {
        let t = ts(100);
        let mut y = vec![1.0; 100];
        y[99] = f64::NAN;
        assert_eq!(GoalStats::of(&t, &y, ConvergenceRule::default()).light, Light::Red);
    }

    #[test]
    fn zero_mean_uses_amplitude() {
        let t = ts(2000);
        let y: Vec<f64> = t.iter().map(|t| 0.3 * (2.0 * std::f64::consts::PI * 2.0 * t).sin()).collect();
        assert_eq!(GoalStats::of(&t, &y, ConvergenceRule::default()).light, Light::Green);
    }
}
