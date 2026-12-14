// SPDX-License-Identifier: AGPL-3.0-or-later
//! WP-REP-10: time-series pipeline (Tidsserier).
//!
//! The CFD runs with an adaptive time step, but filtering needs a uniform
//! sample rate. [`resample`] interpolates onto a uniform grid with documented anti-aliasing;
//! [`butterworth`] is the low-pass filter (zero-phase when run forward and
//! backward, like SAE J211 practice); [`write_csv`] writes raw and filtered values with the filter
//! spec in the header so a reviewer can refilter the data.
//!
//! Butterworth design by the bilinear transform with frequency pre-warping, as second-order
//! sections (Oppenheim & Schafer, *Discrete-Time Signal Processing*, ch. 7).

use fluidcraft_case::Sample;
use serde::{Deserialize, Serialize};
use std::f64::consts::PI;

/// Low-pass filter description, stored with every filtered series.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct FilterSpec {
    /// Always "butterworth" for now.
    pub kind: String,
    /// Filter order (even; 2 per section). With `zero_phase` the effective order doubles.
    pub order: usize,
    /// −3 dB frequency of one pass [Hz].
    pub cutoff_hz: f64,
    /// Run forward and backward (no phase shift, no delay of the peak).
    pub zero_phase: bool,
    /// Where the spec comes from, e.g. "SAE J211 CFC 60" or "user".
    pub source: String,
}

impl FilterSpec {
    pub fn butterworth(order: usize, cutoff_hz: f64, zero_phase: bool, source: &str) -> FilterSpec {
        FilterSpec { kind: "butterworth".into(), order, cutoff_hz, zero_phase, source: source.into() }
    }
    pub fn describe(&self) -> String {
        format!(
            "{}-order Butterworth low-pass, cutoff {} Hz{} ({})",
            self.order,
            self.cutoff_hz,
            if self.zero_phase { ", run forward and backward (zero phase)" } else { "" },
            self.source
        )
    }
}

/// Samples at t0, t0 + dt, ...
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct UniformSeries {
    pub id: String,
    pub unit: String,
    pub t0: f64,
    pub dt: f64,
    pub values: Vec<f64>,
    /// How the series was made (resampling and filtering), for the CSV header and the report.
    pub history: Vec<String>,
}

impl UniformSeries {
    pub fn time(&self, i: usize) -> f64 {
        self.t0 + self.dt * i as f64
    }
    pub fn rate(&self) -> f64 {
        1.0 / self.dt
    }
    pub fn len(&self) -> usize {
        self.values.len()
    }
    pub fn is_empty(&self) -> bool {
        self.values.is_empty()
    }
    /// Linear interpolation at time t (clamped at the ends).
    pub fn at(&self, t: f64) -> f64 {
        if self.values.is_empty() {
            return f64::NAN;
        }
        let x = ((t - self.t0) / self.dt).clamp(0.0, (self.values.len() - 1) as f64);
        let i = (x.floor() as usize).min(self.values.len().saturating_sub(2));
        if self.values.len() == 1 {
            return self.values[0];
        }
        let s = x - i as f64;
        self.values[i] * (1.0 - s) + self.values[i + 1] * s
    }
    pub fn filtered(&self, spec: &FilterSpec) -> UniformSeries {
        let mut out = self.clone();
        out.values = butterworth(&self.values, self.rate(), spec);
        out.history.push(spec.describe());
        out
    }
    /// (index, value) of the largest |value|.
    pub fn peak_abs(&self) -> Option<(usize, f64)> {
        self.values.iter().copied().enumerate().max_by(|a, b| a.1.abs().total_cmp(&b.1.abs()))
    }
}

fn interp(ts: &[f64], vs: &[f64], t: f64) -> f64 {
    let i = ts.partition_point(|&x| x <= t).clamp(1, ts.len() - 1);
    let (t0, t1) = (ts[i - 1], ts[i]);
    if t1 == t0 {
        return vs[i];
    }
    let s = ((t - t0) / (t1 - t0)).clamp(0.0, 1.0);
    vs[i - 1] * (1.0 - s) + vs[i] * s
}

/// Resample (possibly non-uniform) samples of one quantity to rate `fs` [Hz].
///
/// With `antialias`, when the input is sampled faster than `fs`, the data are first linearly
/// interpolated onto a uniform grid at the input's mean rate (at least 4·fs), low-passed with a
/// zero-phase 4th-order Butterworth at 0.4·fs (below the new Nyquist frequency 0.5·fs), and
/// then sampled at `fs`. Without it the samples are interpolated linearly, which aliases any
/// content above fs/2.
pub fn resample(samples: &[Sample], fs: f64, antialias: bool) -> UniformSeries {
    let mut s: Vec<&Sample> = samples.iter().collect();
    s.sort_by(|a, b| a.t.total_cmp(&b.t));
    let (id, unit) = s.first().map(|x| (x.id.clone(), x.unit.clone())).unwrap_or_default();
    let ts: Vec<f64> = s.iter().map(|x| x.t).collect();
    let vs: Vec<f64> = s.iter().map(|x| x.value).collect();
    if ts.len() < 2 {
        return UniformSeries { id, unit, t0: ts.first().copied().unwrap_or(0.0), dt: 1.0 / fs, values: vs, history: vec!["fewer than two samples: not resampled".into()] };
    }
    let (t0, t1) = (ts[0], ts[ts.len() - 1]);
    let n = ((t1 - t0) * fs).floor() as usize + 1;
    let mean_rate = (ts.len() - 1) as f64 / (t1 - t0);
    let mut history = vec![];
    let values = if antialias && mean_rate > fs {
        let fine = mean_rate.max(4.0 * fs);
        let nf = ((t1 - t0) * fine).floor() as usize + 1;
        let fv: Vec<f64> = (0..nf).map(|i| interp(&ts, &vs, t0 + i as f64 / fine)).collect();
        let spec = FilterSpec::butterworth(4, 0.4 * fs, true, "anti-aliasing");
        let filtered = butterworth(&fv, fine, &spec);
        let fts: Vec<f64> = (0..nf).map(|i| t0 + i as f64 / fine).collect();
        history.push(format!("interpolated linearly to {fine:.1} Hz, then {}", spec.describe()));
        (0..n).map(|i| interp(&fts, &filtered, t0 + i as f64 / fs)).collect()
    } else {
        (0..n).map(|i| interp(&ts, &vs, t0 + i as f64 / fs)).collect()
    };
    history.push(format!("resampled from {} samples (mean {mean_rate:.1} Hz) to {fs} Hz by linear interpolation", ts.len()));
    UniformSeries { id, unit, t0, dt: 1.0 / fs, values, history }
}

/// One second-order section, direct form II transposed.
#[derive(Clone, Copy, Debug)]
struct Biquad {
    b: [f64; 3],
    a: [f64; 2],
}

impl Biquad {
    fn run(&self, x: &[f64]) -> Vec<f64> {
        // start in steady state for the first value, so a constant signal passes unchanged
        let x0 = x.first().copied().unwrap_or(0.0);
        let gain = (self.b[0] + self.b[1] + self.b[2]) / (1.0 + self.a[0] + self.a[1]);
        let y0 = x0 * gain;
        let mut z1 = y0 - self.b[0] * x0;
        let mut z2 = self.b[2] * x0 - self.a[1] * y0;
        x.iter()
            .map(|&xi| {
                let y = self.b[0] * xi + z1;
                z1 = self.b[1] * xi - self.a[0] * y + z2;
                z2 = self.b[2] * xi - self.a[1] * y;
                y
            })
            .collect()
    }
}

fn sections(order: usize, fs: f64, fc: f64) -> Vec<Biquad> {
    let k = (PI * fc / fs).tan(); // pre-warped analogue frequency (normalised)
    let nsec = (order / 2).max(1);
    (0..nsec)
        .map(|j| {
            // analogue Butterworth pole pair: s² + 2 sin(θ) s + 1, θ = π(2j+1)/(2n)
            let theta = PI * (2 * j + 1) as f64 / (2 * 2 * nsec) as f64;
            let q2 = 2.0 * theta.sin(); // = 1/Q
            let norm = 1.0 / (1.0 + q2 * k + k * k);
            let b0 = k * k * norm;
            Biquad { b: [b0, 2.0 * b0, b0], a: [2.0 * (k * k - 1.0) * norm, (1.0 - q2 * k + k * k) * norm] }
        })
        .collect()
}

/// Butterworth low-pass of `x` sampled at `fs` [Hz]. Zero-phase runs forward and backward
/// with the ends padded by odd reflection to keep the end values.
pub fn butterworth(x: &[f64], fs: f64, spec: &FilterSpec) -> Vec<f64> {
    if x.len() < 3 || spec.cutoff_hz >= 0.5 * fs {
        return x.to_vec();
    }
    let secs = sections(spec.order, fs, spec.cutoff_hz);
    let pass = |v: Vec<f64>| secs.iter().fold(v, |acc, s| s.run(&acc));
    if !spec.zero_phase {
        return pass(x.to_vec());
    }
    let pad = (3 * (spec.order.max(2)) * ((fs / spec.cutoff_hz).ceil() as usize)).min(x.len() - 1);
    let (first, last) = (x[0], x[x.len() - 1]);
    let mut ext = Vec::with_capacity(x.len() + 2 * pad);
    ext.extend((1..=pad).rev().map(|i| 2.0 * first - x[i]));
    ext.extend_from_slice(x);
    ext.extend((1..=pad).map(|i| 2.0 * last - x[x.len() - 1 - i]));
    let mut y = pass(ext);
    y.reverse();
    let mut y = pass(y);
    y.reverse();
    y[pad..pad + x.len()].to_vec()
}

/// CSV with the raw and filtered series side by side; the header lines start with `#` and
/// carry the units, the resampling history and the filter spec.
pub fn write_csv(raw: &UniformSeries, filtered: Option<&UniformSeries>) -> String {
    let mut s = format!("# quantity: {}\n# unit: {}\n# sample rate: {} Hz\n", raw.id, raw.unit, raw.rate());
    for h in &raw.history {
        s += &format!("# raw: {h}\n");
    }
    if let Some(f) = filtered {
        for h in f.history.iter().skip(raw.history.len()) {
            s += &format!("# filtered: {h}\n");
        }
    }
    s += if filtered.is_some() { "t,raw,filtered\n" } else { "t,raw\n" };
    for i in 0..raw.len() {
        s += &format!("{},{}", raw.time(i), raw.values[i]);
        if let Some(f) = filtered {
            s += &format!(",{}", f.values.get(i).copied().unwrap_or(f64::NAN));
        }
        s.push('\n');
    }
    s
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sine(f: f64, fs: f64, n: usize) -> Vec<f64> {
        (0..n).map(|i| (2.0 * PI * f * i as f64 / fs).sin()).collect()
    }

    fn amp(x: &[f64]) -> f64 {
        let m = x.len() / 4;
        x[m..x.len() - m].iter().fold(0.0f64, |a, v| a.max(v.abs()))
    }

    #[test]
    fn butterworth_response() {
        let fs = 10_000.0;
        let spec = FilterSpec::butterworth(4, 100.0, false, "test");
        // −3 dB at the cutoff for a single pass, flat well below, strong cut well above
        let at_fc = amp(&butterworth(&sine(100.0, fs, 20_000), fs, &spec));
        assert!((at_fc - std::f64::consts::FRAC_1_SQRT_2).abs() < 0.01, "{at_fc}");
        assert!((amp(&butterworth(&sine(5.0, fs, 40_000), fs, &spec)) - 1.0).abs() < 1e-3);
        assert!(amp(&butterworth(&sine(1000.0, fs, 20_000), fs, &spec)) < 2e-4);
        // a constant passes unchanged from the first sample
        let c = butterworth(&[3.0f64; 100], fs, &spec);
        assert!(c.iter().all(|v: &f64| (v - 3.0).abs() < 1e-12));
    }

    #[test]
    fn zero_phase_keeps_peak_time() {
        let fs = 5000.0;
        let n = 2000;
        let x: Vec<f64> = (0..n).map(|i| (-((i as f64 - 1000.0) / 40.0).powi(2)).exp()).collect();
        let y = butterworth(&x, fs, &FilterSpec::butterworth(4, 200.0, true, "test"));
        let peak = y.iter().enumerate().max_by(|a, b| a.1.total_cmp(b.1)).unwrap().0;
        assert_eq!(peak, 1000);
    }

    #[test]
    fn resample_uniform_and_antialias() {
        // adaptive steps: dense near t = 0.5
        let mut ts = vec![];
        let mut t: f64 = 0.0;
        while t < 1.0 {
            ts.push(t);
            t += if (t - 0.5).abs() < 0.1 { 1e-5 } else { 1e-4 };
        }
        let mk = |f: &dyn Fn(f64) -> f64| ts.iter().map(|&t| Sample { id: "a".into(), t, value: f(t), unit: "m/s2".into() }).collect::<Vec<_>>();
        // a slow signal passes through unchanged
        let slow = resample(&mk(&|t| (2.0 * PI * 3.0 * t).sin()), 1000.0, true);
        assert_eq!(slow.len(), 1000);
        let err = (0..slow.len()).map(|i| (slow.values[i] - (2.0 * PI * 3.0 * slow.time(i)).sin()).abs()).fold(0.0, f64::max);
        assert!(err < 1e-3, "{err}");
        // 2.3 kHz content would alias to 300 Hz at 1 kHz sampling; anti-aliasing removes it
        let fast = mk(&|t| (2.0 * PI * 2300.0 * t).sin());
        let a = resample(&fast, 1000.0, true);
        let b = resample(&fast, 1000.0, false);
        assert!(amp(&a.values) < 0.02, "{}", amp(&a.values)); // −34 dB against ≈ 0 dB aliased
        assert!(amp(&b.values) > 0.5);
        assert!(a.history[0].contains("Butterworth"));
        let csv = write_csv(&a, Some(&a.filtered(&FilterSpec::butterworth(4, 100.0, true, "user"))));
        assert!(csv.contains("# filtered: 4-order Butterworth") && csv.lines().any(|l| l == "t,raw,filtered"));
    }
}
