// SPDX-License-Identifier: AGPL-3.0-or-later
//! Irregular seas: a wave spectrum split into linear components.
//!
//! Each component i has amplitude a_i = √(2 S(ω_i) Δω), a direction θ_i and a phase φ_i:
//!
//! ```text
//! η = Σ a_i cos(k_i (x cos θ_i + y sin θ_i) − ω_i t + φ_i)
//! ```
//!
//! with k_i from the linear dispersion relation. The frequencies are spread over equal bands
//! with a random position inside each band, so the sea does not repeat after 2π/Δω. Phases
//! come from a seed (the same seed gives the same sea), or are chosen so every component has
//! a crest at one place and time (a focused wave, e.g. NewWave, for one extreme crest).
//! Directional spreading draws each component's direction from a cos-2s distribution
//! (one direction per frequency, so components never lock into standing patterns).
//!
//! The velocity under the surface uses Wheeler stretching: linear theory is evaluated at the
//! height z′ = (z − η) d / (d + η), so the velocity at the actual surface is the linear one at
//! the still water level (no blow-up under crests).

use crate::{linear_wave_number, Rng, Wave};
use serde::{Deserialize, Serialize};
use std::f64::consts::PI;

/// A wave spectrum S(ω) in m²·s/rad, ω in rad/s.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum Spectrum {
    /// Pierson–Moskowitz (fully developed sea), significant wave height `hs` (m) and peak
    /// period `tp` (s).
    PiersonMoskowitz { hs: f64, tp: f64 },
    /// JONSWAP (developing sea, North Sea). `gamma` is the peak enhancement factor; None
    /// takes DNV's value from Tp/√Hs (1 to 5, 3.3 for a typical North Sea storm).
    Jonswap {
        hs: f64,
        tp: f64,
        #[serde(default)]
        gamma: Option<f64>,
    },
    /// A tabulated spectrum: (ω in rad/s, S in m²·s/rad) pairs, ω increasing, linear between.
    Table { points: Vec<(f64, f64)> },
}

impl Spectrum {
    /// Peak enhancement of JONSWAP after DNV-RP-C205: 5 for Tp/√Hs ≤ 3.6, 1 for ≥ 5,
    /// exp(5.75 − 1.15 Tp/√Hs) between.
    pub fn dnv_gamma(hs: f64, tp: f64) -> f64 {
        let r = tp / hs.sqrt();
        if r <= 3.6 {
            5.0
        } else if r >= 5.0 {
            1.0
        } else {
            (5.75 - 1.15 * r).exp()
        }
    }

    /// Peak angular frequency, rad/s.
    pub fn peak(&self) -> f64 {
        match self {
            Spectrum::PiersonMoskowitz { tp, .. } | Spectrum::Jonswap { tp, .. } => 2.0 * PI / tp,
            Spectrum::Table { points } => points.iter().copied().max_by(|a, b| a.1.total_cmp(&b.1)).map(|p| p.0).unwrap_or(1.0),
        }
    }

    /// Significant wave height the spectrum was given for (Table: 4√m0).
    pub fn hs(&self) -> f64 {
        match self {
            Spectrum::PiersonMoskowitz { hs, .. } | Spectrum::Jonswap { hs, .. } => *hs,
            Spectrum::Table { .. } => 4.0 * self.m0(0.0, f64::INFINITY).sqrt(),
        }
    }

    /// S(ω).
    pub fn density(&self, w: f64) -> f64 {
        if w <= 0.0 {
            return 0.0;
        }
        let pm = |hs: f64, wp: f64| 5.0 / 16.0 * hs * hs * wp.powi(4) / w.powi(5) * (-1.25 * (wp / w).powi(4)).exp();
        match self {
            Spectrum::PiersonMoskowitz { hs, tp } => pm(*hs, 2.0 * PI / tp),
            Spectrum::Jonswap { hs, tp, gamma } => {
                let wp = 2.0 * PI / tp;
                let g = gamma.unwrap_or_else(|| Spectrum::dnv_gamma(*hs, *tp));
                let sigma = if w <= wp { 0.07 } else { 0.09 };
                let r = (-(w - wp).powi(2) / (2.0 * sigma * sigma * wp * wp)).exp();
                (1.0 - 0.287 * g.ln()) * pm(*hs, wp) * g.powf(r)
            }
            Spectrum::Table { points } => {
                if points.len() < 2 || w < points[0].0 || w > points[points.len() - 1].0 {
                    return 0.0;
                }
                let i = points.partition_point(|p| p.0 <= w).clamp(1, points.len() - 1);
                let (a, b) = (points[i - 1], points[i]);
                if b.0 <= a.0 {
                    return a.1;
                }
                a.1 + (b.1 - a.1) * (w - a.0) / (b.0 - a.0)
            }
        }
    }

    /// Zeroth moment ∫ S dω over [lo, hi] (Simpson on a fine grid).
    pub fn m0(&self, lo: f64, hi: f64) -> f64 {
        let (lo, hi) = match self {
            Spectrum::Table { points } if !points.is_empty() => (lo.max(points[0].0), hi.min(points[points.len() - 1].0)),
            _ => (lo.max(1e-3 * self.peak()), hi.min(20.0 * self.peak())),
        };
        if hi <= lo {
            return 0.0;
        }
        let n = 4000;
        let h = (hi - lo) / n as f64;
        let mut s = self.density(lo) + self.density(hi);
        for i in 1..n {
            s += self.density(lo + i as f64 * h) * if i % 2 == 1 { 4.0 } else { 2.0 };
        }
        s * h / 3.0
    }

    pub fn check(&self) -> Result<(), String> {
        match self {
            Spectrum::PiersonMoskowitz { hs, tp } | Spectrum::Jonswap { hs, tp, .. } => {
                if !(*hs > 0.0 && *tp > 0.0) {
                    return Err("the significant wave height and the peak period must be above zero".into());
                }
                if let Spectrum::Jonswap { gamma: Some(g), .. } = self {
                    if !(*g >= 1.0 && *g <= 10.0) {
                        return Err("the JONSWAP peak enhancement factor must be between 1 and 10 (3.3 is typical)".into());
                    }
                }
            }
            Spectrum::Table { points } => {
                if points.len() < 2 {
                    return Err("a tabulated spectrum needs at least two points".into());
                }
                if points.windows(2).any(|p| p[1].0 <= p[0].0) || points.iter().any(|p| p.0 < 0.0 || p.1 < 0.0) {
                    return Err("a tabulated spectrum needs increasing frequencies and no negative values".into());
                }
            }
        }
        Ok(())
    }
}

/// Directional spreading about the mean heading.
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "snake_case")]
pub enum Spreading {
    /// Long-crested: every component travels along the heading.
    #[default]
    None,
    /// D(θ) ∝ cos^{2s}(θ/2), |θ| < π. s ≈ 1–15 for wind sea, larger for swell.
    Cos2s { s: f64 },
}

impl Spreading {
    /// Draw a direction (rad, relative to the heading) for uniform u in [0, 1).
    fn sample(&self, u: f64) -> f64 {
        match *self {
            Spreading::None => 0.0,
            Spreading::Cos2s { s } => {
                // Inverse of the cumulative distribution on a table.
                let n = 2000;
                let d = |t: f64| (0.5 * t).cos().max(0.0).powf(2.0 * s);
                let ts: Vec<f64> = (0..=n).map(|i| -PI + 2.0 * PI * i as f64 / n as f64).collect();
                let mut cdf = vec![0.0; n + 1];
                for i in 1..=n {
                    cdf[i] = cdf[i - 1] + 0.5 * (d(ts[i]) + d(ts[i - 1])) * (ts[i] - ts[i - 1]);
                }
                let target = u * cdf[n];
                let i = cdf.partition_point(|&c| c < target).clamp(1, n);
                let f = (target - cdf[i - 1]) / (cdf[i] - cdf[i - 1]).max(1e-300);
                ts[i - 1] + f * (ts[i] - ts[i - 1])
            }
        }
    }
}

/// Where and when a focused wave has its crest.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Focus {
    /// Distance along the heading from the wave origin, m.
    pub x: f64,
    /// Time, s.
    pub t: f64,
    /// Crest height above still water, m. Some: amplitudes ∝ S(ω)Δω scaled to this crest
    /// (NewWave). None: the spectrum's own amplitudes.
    #[serde(default)]
    pub crest: Option<f64>,
}

/// How a spectrum is split into components.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct IrregularSpec {
    pub spectrum: Spectrum,
    /// Number of components (frequencies).
    #[serde(default = "default_components")]
    pub components: usize,
    /// Lowest and highest frequency as multiples of the peak frequency.
    #[serde(default = "default_range")]
    pub range: (f64, f64),
    /// Seed of the random phases and band positions.
    #[serde(default)]
    pub seed: u64,
    #[serde(default)]
    pub spreading: Spreading,
    #[serde(default)]
    pub focus: Option<Focus>,
    /// Uniform current along the heading, m/s (Doppler-shifts every component).
    #[serde(default)]
    pub current: f64,
}

fn default_components() -> usize {
    100
}
fn default_range() -> (f64, f64) {
    (0.5, 3.0)
}

impl IrregularSpec {
    pub fn new(spectrum: Spectrum) -> IrregularSpec {
        IrregularSpec { spectrum, components: default_components(), range: default_range(), seed: 0, spreading: Spreading::None, focus: None, current: 0.0 }
    }
}

/// One linear component.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Component {
    pub amplitude: f64,
    /// Absolute angular frequency (fixed frame), rad/s.
    pub omega: f64,
    /// Intrinsic angular frequency (frame moving with the current), rad/s.
    pub sigma: f64,
    pub k: f64,
    /// Direction relative to the heading, rad.
    pub direction: f64,
    pub phase: f64,
}

/// An irregular sea, ready to evaluate.
#[derive(Clone, Debug, PartialEq)]
pub struct IrregularWave {
    pub spec: IrregularSpec,
    pub depth: f64,
    /// Gravity, m/s².
    pub g: f64,
    pub components: Vec<Component>,
    /// Peak wave length, m.
    pub peak_length: f64,
}

impl IrregularWave {
    /// A sea of `spec` in water of depth `depth` at standard gravity.
    pub fn new(spec: IrregularSpec, depth: f64) -> Result<IrregularWave, String> {
        IrregularWave::with_gravity(spec, depth, crate::G)
    }

    /// As [`IrregularWave::new`] with gravity `g` (m/s²).
    pub fn with_gravity(spec: IrregularSpec, depth: f64, g: f64) -> Result<IrregularWave, String> {
        spec.spectrum.check()?;
        if depth.is_nan() || depth <= 0.0 {
            return Err("the water depth must be above zero".into());
        }
        if spec.components == 0 {
            return Err("an irregular sea needs at least one component".into());
        }
        let (lo, hi) = spec.range;
        if !(lo > 0.0 && hi > lo) {
            return Err("the frequency range must be 0 < low < high (as multiples of the peak frequency)".into());
        }
        let wp = spec.spectrum.peak();
        let (w0, w1) = (lo * wp, hi * wp);
        let n = spec.components;
        let dw = (w1 - w0) / n as f64;
        let mut rng = Rng::new(spec.seed);
        let mut comps = Vec::with_capacity(n);
        for i in 0..n {
            // Random position inside the band, except for a focused wave (any position works,
            // the band centre keeps the amplitudes smooth).
            let f = if spec.focus.is_some() { 0.5 } else { rng.uniform() };
            let sigma = w0 + (i as f64 + f) * dw;
            let dir = spec.spreading.sample(rng.uniform());
            let k = linear_wave_number(sigma, depth, 0.0, g);
            let omega = sigma + k * spec.current * dir.cos();
            let phase = 2.0 * PI * rng.uniform();
            comps.push(Component { amplitude: (2.0 * spec.spectrum.density(sigma) * dw).sqrt(), omega, sigma, k, direction: dir, phase });
        }
        // Parametric spectra: scale so the components carry the requested Hs (the band edges
        // and the discretisation lose a little energy).
        if !matches!(spec.spectrum, Spectrum::Table { .. }) {
            let m0: f64 = comps.iter().map(|c| 0.5 * c.amplitude * c.amplitude).sum();
            let target = (spec.spectrum.hs() / 4.0).powi(2);
            if m0 > 0.0 {
                let s = (target / m0).sqrt();
                for c in &mut comps {
                    c.amplitude *= s;
                }
            }
        }
        if let Some(focus) = spec.focus {
            if let Some(crest) = focus.crest {
                let sum: f64 = comps.iter().map(|c| c.amplitude * c.amplitude).sum();
                for c in &mut comps {
                    c.amplitude = crest * c.amplitude * c.amplitude / sum;
                }
            }
            for c in &mut comps {
                // Crest of every component at (x_f along the heading, t_f).
                c.phase = c.omega * focus.t - c.k * focus.x * c.direction.cos();
            }
        }
        let peak_length = 2.0 * PI / linear_wave_number(wp, depth, 0.0, g);
        Ok(IrregularWave { spec, depth, g, components: comps, peak_length })
    }

    fn arg(&self, c: &Component, x: f64, y: f64, t: f64) -> f64 {
        c.k * (x * c.direction.cos() + y * c.direction.sin()) - c.omega * t + c.phase
    }
}

impl Wave for IrregularWave {
    fn elevation(&self, x: f64, y: f64, t: f64) -> f64 {
        self.components.iter().map(|c| c.amplitude * self.arg(c, x, y, t).cos()).sum()
    }

    fn velocity(&self, p: [f64; 3], t: f64) -> [f64; 3] {
        let d = self.depth;
        let eta = self.elevation(p[0], p[1], t);
        let z = p[2].min(eta).max(-d);
        // Wheeler stretching.
        let zs = if d + eta > 1e-9 { (z - eta) * d / (d + eta) } else { 0.0 };
        let mut v = [self.spec.current, 0.0, 0.0];
        for c in &self.components {
            let a = self.arg(c, p[0], p[1], t);
            let kd = (c.k * d).min(30.0);
            let kz = c.k * (zs + d);
            // cosh(k(z+d))/sinh(kd) and sinh(k(z+d))/sinh(kd), overflow-safe.
            let th = kd.tanh();
            let ch = crate::cosh_ratio(kz.min(kd), kd) / th;
            let sh = crate::sinh_ratio(kz.min(kd), kd) / th;
            let uh = c.amplitude * c.sigma * ch * a.cos();
            v[0] += uh * c.direction.cos();
            v[1] += uh * c.direction.sin();
            v[2] += c.amplitude * c.sigma * sh * a.sin();
        }
        v
    }

    fn depth(&self) -> f64 {
        self.depth
    }
    fn wave_length(&self) -> f64 {
        self.peak_length
    }
    fn height(&self) -> f64 {
        self.spec.spectrum.hs()
    }
    fn period(&self) -> f64 {
        2.0 * PI / self.spec.spectrum.peak()
    }
    /// Focused wave: the sum of the amplitudes. Random sea: the expected largest crest in
    /// about 1000 waves, 1.2 Hs (Rayleigh crest distribution 0.25 Hs √(2 ln N) ≈ 0.93 Hs, with
    /// some margin for 2nd-order crest lift).
    fn crest(&self) -> f64 {
        match self.spec.focus {
            Some(_) => self.components.iter().map(|c| c.amplitude).sum(),
            None => 1.2 * self.height(),
        }
    }
    fn trough(&self) -> f64 {
        match self.spec.focus {
            Some(_) => self.components.iter().map(|c| c.amplitude).sum(),
            None => 0.95 * self.height(),
        }
    }
}

/// Deep-water peak wave length for a peak period, m.
pub fn deep_water_length(tp: f64, g: f64) -> f64 {
    g * tp * tp / (2.0 * PI)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn pierson_moskowitz_carries_hs() {
        let s = Spectrum::PiersonMoskowitz { hs: 4.0, tp: 10.0 };
        let m0 = s.m0(0.0, f64::INFINITY);
        assert!((4.0 * m0.sqrt() / 4.0 - 1.0).abs() < 1e-3, "Hs from m0: {}", 4.0 * m0.sqrt());
        // Peak at ωp.
        let wp = s.peak();
        assert!(s.density(wp) > s.density(0.95 * wp) && s.density(wp) > s.density(1.05 * wp));
    }

    #[test]
    fn jonswap_carries_hs_and_is_peaky() {
        let s = Spectrum::Jonswap { hs: 4.0, tp: 10.0, gamma: Some(3.3) };
        let hs = 4.0 * s.m0(0.0, f64::INFINITY).sqrt();
        // A_γ = 1 − 0.287 ln γ is an approximation (DNV: good to a few per cent).
        assert!((hs / 4.0 - 1.0).abs() < 0.03, "Hs {hs}");
        let pm = Spectrum::PiersonMoskowitz { hs: 4.0, tp: 10.0 };
        let wp = s.peak();
        assert!((s.density(wp) / pm.density(wp) - 3.3 * (1.0 - 0.287 * 3.3f64.ln())).abs() < 1e-12);
        assert_eq!(Spectrum::dnv_gamma(4.0, 6.0), 5.0);
        assert_eq!(Spectrum::dnv_gamma(1.0, 6.0), 1.0);
    }

    #[test]
    fn realisation_has_the_variance_and_repeats() {
        let spec = IrregularSpec { seed: 7, ..IrregularSpec::new(Spectrum::Jonswap { hs: 3.0, tp: 9.0, gamma: None }) };
        let w = IrregularWave::new(spec.clone(), 200.0).unwrap();
        let w2 = IrregularWave::new(spec, 200.0).unwrap();
        assert_eq!(w, w2);
        // Time series at a point: variance ≈ m0 = (Hs/4)².
        let n = 200_000;
        let dt = 0.1;
        let var = (0..n).map(|i| w.elevation(0.0, 0.0, i as f64 * dt).powi(2)).sum::<f64>() / n as f64;
        assert!((4.0 * var.sqrt() / 3.0 - 1.0).abs() < 0.03, "Hs from series {}", 4.0 * var.sqrt());
    }

    #[test]
    fn focused_wave_has_its_crest() {
        let spec = IrregularSpec { focus: Some(Focus { x: 50.0, t: 30.0, crest: Some(2.5) }), ..IrregularSpec::new(Spectrum::Jonswap { hs: 3.0, tp: 9.0, gamma: Some(3.3) }) };
        let w = IrregularWave::new(spec, 100.0).unwrap();
        assert!((w.elevation(50.0, 0.0, 30.0) - 2.5).abs() < 1e-9);
        assert!(w.elevation(50.0, 0.0, 10.0).abs() < 1.5);
    }

    #[test]
    fn spreading_spreads() {
        let spec = IrregularSpec { spreading: Spreading::Cos2s { s: 4.0 }, ..IrregularSpec::new(Spectrum::PiersonMoskowitz { hs: 2.0, tp: 8.0 }) };
        let w = IrregularWave::new(spec, 100.0).unwrap();
        let mean_sq: f64 = w.components.iter().map(|c| c.direction.powi(2)).sum::<f64>() / w.components.len() as f64;
        // cos-2s with s = 4: standard deviation about 2/√(s+1)… roughly 0.5–0.9 rad.
        assert!(mean_sq.sqrt() > 0.3 && mean_sq.sqrt() < 1.2, "rms direction {}", mean_sq.sqrt());
    }

    #[test]
    fn wheeler_surface_velocity_is_finite_under_crest() {
        let spec = IrregularSpec { focus: Some(Focus { x: 0.0, t: 0.0, crest: Some(3.0) }), ..IrregularSpec::new(Spectrum::PiersonMoskowitz { hs: 4.0, tp: 10.0 }) };
        let w = IrregularWave::new(spec, 50.0).unwrap();
        let v = w.velocity([0.0, 0.0, 3.0], 0.0);
        assert!(v[0].is_finite() && v[0] > 0.0 && v[0] < 10.0, "u at crest {}", v[0]);
    }
}
