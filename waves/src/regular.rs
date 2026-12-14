// SPDX-License-Identifier: AGPL-3.0-or-later
//! Regular (periodic, long-crested) waves.
//!
//! Every theory is reduced to the same form, with phase θ = k x − ω t:
//!
//! ```text
//! η(θ)    = Σ_j E_j cos jθ
//! u(θ, z) = ū + Σ_j B_j cosh(jk(z+d)) / cosh(jkd) cos jθ
//! w(θ, z) =     Σ_j B_j sinh(jk(z+d)) / cosh(jkd) sin jθ
//! ```
//!
//! where ū is the Eulerian mean current (the time mean of u at a point below the troughs).
//! That is exact for Airy and Stokes waves (truncated series) and for the stream-function
//! solution (whose velocity potential is such a series).

use crate::{cosh_ratio, linear_wave_number, sinh_ratio, stokes5, stream, Wave};
use serde::{Deserialize, Serialize};

/// Which theory describes a regular wave.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "snake_case")]
pub enum Theory {
    /// Linear (Airy, 1st order): small waves in any depth.
    Airy,
    /// Stokes 2nd order: moderately steep waves in deep and intermediate depth.
    Stokes2,
    /// Stokes 5th order (Fenton 1985): steep waves in deep and intermediate depth.
    Stokes5,
    /// Stream-function (Fourier) wave, solved numerically: any height up to breaking and any
    /// depth, including shallow water where Stokes theory fails.
    StreamFunction,
}

impl Theory {
    pub const ALL: [Theory; 4] = [Theory::Airy, Theory::Stokes2, Theory::Stokes5, Theory::StreamFunction];

    /// Plain name for the user interface.
    pub fn label(self) -> &'static str {
        match self {
            Theory::Airy => "Linear (Airy, 1st order)",
            Theory::Stokes2 => "Stokes 2nd order",
            Theory::Stokes5 => "Stokes 5th order",
            Theory::StreamFunction => "Stream function (Fourier)",
        }
    }
}

/// What the current value of a wave means. Waves carry water forward (Stokes drift), so "no
/// current" needs a definition.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "snake_case")]
pub enum CurrentCriterion {
    /// The time mean of the velocity at a fixed point below the troughs (m/s along the wave).
    /// 0 = no current at the sea bed, the waves still carry water forward near the surface.
    Eulerian(f64),
    /// The mean volume flux per unit width divided by the depth (m/s along the wave). 0 = no
    /// net transport of water, as in a closed wave flume; there is then a weak return current
    /// below the troughs. The default for numerical tanks, so a generating boundary does not
    /// fill the tank.
    MassTransport(f64),
}

impl Default for CurrentCriterion {
    fn default() -> Self {
        CurrentCriterion::MassTransport(0.0)
    }
}

/// A regular wave, ready to evaluate. Make one with [`RegularWave::new`].
#[derive(Clone, Debug, PartialEq)]
pub struct RegularWave {
    pub theory: Theory,
    /// Crest-to-trough height, m.
    pub height: f64,
    /// Period seen at a fixed point, s.
    pub period: f64,
    /// Depth, m.
    pub depth: f64,
    /// Gravity, m/s².
    pub g: f64,
    /// Wave number 2π/λ, 1/m.
    pub k: f64,
    /// Angular frequency 2π/T, rad/s.
    pub omega: f64,
    /// Eulerian mean current ū₁, m/s.
    pub current_euler: f64,
    /// Mass-transport velocity ū₂ (mean volume flux / depth), m/s.
    pub mass_transport: f64,
    /// Surface Fourier coefficients E_1.. (E_0 = 0), m.
    pub eta: Vec<f64>,
    /// Velocity coefficients B_1.., m/s.
    pub b: Vec<f64>,
}

impl RegularWave {
    /// A regular wave of height `height` and period `period` in water of depth `depth`, at
    /// standard gravity. Fails for a wave higher than the breaking limit or non-positive inputs.
    pub fn new(theory: Theory, height: f64, period: f64, depth: f64, current: CurrentCriterion) -> Result<RegularWave, String> {
        RegularWave::with_gravity(theory, height, period, depth, current, crate::G)
    }

    /// As [`RegularWave::new`] with gravity `g` (m/s²).
    pub fn with_gravity(theory: Theory, height: f64, period: f64, depth: f64, current: CurrentCriterion, g: f64) -> Result<RegularWave, String> {
        if !(height > 0.0 && period > 0.0 && depth > 0.0 && g > 0.0) || !height.is_finite() || !period.is_finite() || !depth.is_finite() {
            return Err("wave height, period and depth must be above zero".into());
        }
        let omega = 2.0 * std::f64::consts::PI / period;
        match theory {
            Theory::Airy | Theory::Stokes2 => Ok(stokes_low(theory, height, omega, depth, current, g)),
            Theory::Stokes5 => stokes5::solve(height, omega, depth, current, g),
            Theory::StreamFunction => stream::solve(height, omega, depth, current, None, g),
        }
    }

    /// Wave length 2π/k, m.
    pub fn wave_length(&self) -> f64 {
        2.0 * std::f64::consts::PI / self.k
    }

    /// Phase speed ω/k, m/s.
    pub fn celerity(&self) -> f64 {
        self.omega / self.k
    }

    /// Steepness H/λ.
    pub fn steepness(&self) -> f64 {
        self.height / self.wave_length()
    }

    /// Surface elevation at phase θ.
    pub fn eta_at(&self, theta: f64) -> f64 {
        self.eta.iter().enumerate().map(|(j, e)| e * ((j + 1) as f64 * theta).cos()).sum()
    }

    /// Horizontal (along the wave) and vertical velocity at phase θ and height z above the
    /// still water level; z is clamped to [−d, η(θ)].
    pub fn velocity_at(&self, theta: f64, z: f64) -> (f64, f64) {
        let z = z.min(self.eta_at(theta)).max(-self.depth);
        let (mut u, mut w) = (self.current_euler, 0.0);
        for (j, bj) in self.b.iter().enumerate() {
            let jf = (j + 1) as f64;
            let a = jf * self.k * (z + self.depth);
            let b = jf * self.k * self.depth;
            u += bj * cosh_ratio(a, b) * (jf * theta).cos();
            w += bj * sinh_ratio(a, b) * (jf * theta).sin();
        }
        (u, w)
    }

    /// Phase at (x, t).
    pub fn phase(&self, x: f64, t: f64) -> f64 {
        self.k * x - self.omega * t
    }
}

impl Wave for RegularWave {
    fn elevation(&self, x: f64, _y: f64, t: f64) -> f64 {
        self.eta_at(self.phase(x, t))
    }
    fn velocity(&self, p: [f64; 3], t: f64) -> [f64; 3] {
        let (u, w) = self.velocity_at(self.phase(p[0], t), p[2]);
        [u, 0.0, w]
    }
    fn depth(&self) -> f64 {
        self.depth
    }
    fn wave_length(&self) -> f64 {
        RegularWave::wave_length(self)
    }
    fn height(&self) -> f64 {
        self.height
    }
    fn period(&self) -> f64 {
        self.period
    }
    fn crest(&self) -> f64 {
        self.eta_at(0.0)
    }
    fn trough(&self) -> f64 {
        -self.eta_at(std::f64::consts::PI)
    }
}

/// Return current of a wave of steepness ε = kH/2 at 2nd order: ū₁ − ū₂ (Fenton 1985, D₂).
fn return_current_2(eps: f64, k: f64, d: f64, g: f64) -> f64 {
    let kd = (k * d).min(30.0);
    let d2 = -0.5 / kd.tanh().sqrt();
    (g / k).sqrt() * eps * eps * d2 / (k * d)
}

/// Airy and Stokes 2nd order (Dean & Dalrymple 1991). The dispersion relation is the linear
/// one, Doppler-shifted by the Eulerian current.
fn stokes_low(theory: Theory, height: f64, omega: f64, depth: f64, current: CurrentCriterion, g: f64) -> RegularWave {
    let a = 0.5 * height;
    // The Eulerian current depends on k for the mass-transport criterion: fixed-point
    // iteration converges in a few steps (the return current is a small correction).
    let mut ue = match current {
        CurrentCriterion::Eulerian(u) | CurrentCriterion::MassTransport(u) => u,
    };
    let mut k = linear_wave_number(omega, depth, ue, g);
    if let (Theory::Stokes2, CurrentCriterion::MassTransport(u2)) = (theory, current) {
        for _ in 0..50 {
            let ue_new = u2 + return_current_2(k * a, k, depth, g);
            let k_new = linear_wave_number(omega, depth, ue_new, g);
            let done = (k_new - k).abs() < 1e-14 * k;
            ue = ue_new;
            k = k_new;
            if done {
                break;
            }
        }
    }
    let kd = k * depth;
    let sigma = omega - k * ue; // intrinsic frequency
    let mut eta = vec![a];
    let mut b = vec![a * sigma / kd.min(30.0).tanh()];
    if theory == Theory::Stokes2 {
        let kdc = kd.min(30.0);
        let (sh, ch) = (kdc.sinh(), kdc.cosh());
        eta.push(k * a * a * ch * (2.0 + (2.0 * kdc).cosh()) / (4.0 * sh.powi(3)));
        // u₂ = ¾ k a² σ cosh 2k(z+d) / sinh⁴ kd: written against cosh 2kd.
        b.push(0.75 * k * a * a * sigma * (2.0 * kdc).cosh() / sh.powi(4));
    }
    let mass_transport = match (theory, current) {
        (_, CurrentCriterion::MassTransport(u2)) => u2,
        (Theory::Stokes2, CurrentCriterion::Eulerian(u1)) => u1 - return_current_2(k * a, k, depth, g),
        (_, CurrentCriterion::Eulerian(u1)) => u1,
    };
    RegularWave { theory, height, period: 2.0 * std::f64::consts::PI / omega, depth, g, k, omega, current_euler: ue, mass_transport, eta, b }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn airy_matches_textbook() {
        let w = RegularWave::new(Theory::Airy, 2.0, 8.0, 50.0, CurrentCriterion::Eulerian(0.0)).unwrap();
        let k = linear_wave_number(w.omega, 50.0, 0.0, crate::G);
        assert_eq!(w.k, k);
        assert!((w.crest() - 1.0).abs() < 1e-14 && (w.trough() - 1.0).abs() < 1e-14);
        // Orbital velocity at the surface: a ω coth kd.
        let (u, _) = w.velocity_at(0.0, 0.0);
        assert!((u - w.omega / (k * 50.0).tanh()).abs() < 1e-12);
        // Under the crest w = 0, a quarter period later u = 0.
        let (_, ww) = w.velocity_at(0.0, -3.0);
        assert!(ww.abs() < 1e-14);
    }

    #[test]
    fn stokes2_crest_higher_than_trough() {
        let w = RegularWave::new(Theory::Stokes2, 4.0, 8.0, 30.0, CurrentCriterion::Eulerian(0.0)).unwrap();
        assert!(w.crest() > 2.0 && w.trough() < 2.0);
        assert!((w.crest() + w.trough() - 4.0).abs() < 1e-12);
    }

    #[test]
    fn mass_transport_gives_return_current() {
        let w = RegularWave::new(Theory::Stokes2, 2.0, 6.0, 10.0, CurrentCriterion::MassTransport(0.0)).unwrap();
        assert!(w.current_euler < 0.0);
        assert_eq!(w.mass_transport, 0.0);
    }
}
