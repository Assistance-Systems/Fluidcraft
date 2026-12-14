// SPDX-License-Identifier: AGPL-3.0-or-later
//! Stokes 5th-order waves after J. D. Fenton, *A fifth-order Stokes theory for steady waves*,
//! J. Waterway Port Coastal Ocean Eng. 111(2), 1985.
//!
//! With ε = kH/2, S = sech 2kd and y the height above the bed:
//!
//! ```text
//! kη = ε cos θ + ε² B22 cos 2θ + ε³ B31 (cos θ − cos 3θ)
//!      + ε⁴ (B42 cos 2θ + B44 cos 4θ) + ε⁵ (−(B53 + B55) cos θ + B53 cos 3θ + B55 cos 5θ)
//! φ  = C0 √(g/k³) Σ_i Σ_j ε^i A_ij cosh(jky) sin jθ
//! c − ū₁ = √(g/k) (C0 + ε² C2 + ε⁴ C4)
//! ū₁ − ū₂ = √(g/k) (ε² D2 + ε⁴ D4) / kd
//! ```
//!
//! The coefficients are checked in the tests against the stream-function solution, which is
//! exact: the difference must fall as ε⁶ (an error in any coefficient would show as a lower
//! power).

use crate::regular::{CurrentCriterion, RegularWave, Theory};

/// Fenton's coefficients at relative depth kd.
#[derive(Clone, Copy, Debug)]
pub struct Coefficients {
    pub a: [[f64; 6]; 6],
    pub b22: f64,
    pub b31: f64,
    pub b42: f64,
    pub b44: f64,
    pub b53: f64,
    pub b55: f64,
    pub c0: f64,
    pub c2: f64,
    pub c4: f64,
    pub d2: f64,
    pub d4: f64,
}

/// Depth beyond which the coefficients no longer change (tanh 20 = 1 − 8·10⁻¹⁸); also keeps
/// cosh/sinh finite.
pub const DEEP_KD: f64 = 20.0;

pub fn coefficients(kd: f64) -> Coefficients {
    let kd = kd.min(DEEP_KD);
    let s = 1.0 / (2.0 * kd).cosh();
    let sh = kd.sinh();
    let th = kd.tanh();
    let cth = 1.0 / th;
    let om = 1.0 - s;
    let p = |c: &[f64]| c.iter().rev().fold(0.0, |acc, &x| acc * s + x);
    let f32s = 3.0 + 2.0 * s;
    let f4s = 4.0 + s;
    let mut a = [[0.0; 6]; 6];
    a[1][1] = 1.0 / sh;
    a[2][2] = 3.0 * s * s / (2.0 * om * om);
    a[3][1] = p(&[-4.0, -20.0, 10.0, -13.0]) / (8.0 * sh * om.powi(3));
    a[3][3] = p(&[0.0, 0.0, -2.0, 11.0]) / (8.0 * sh * om.powi(3));
    a[4][2] = p(&[0.0, 12.0, -14.0, -264.0, -45.0, -13.0]) / (24.0 * om.powi(5));
    a[4][4] = p(&[0.0, 0.0, 0.0, 10.0, -174.0, 291.0, 278.0]) / (48.0 * f32s * om.powi(5));
    a[5][1] = p(&[-1184.0, 32.0, 13232.0, 21712.0, 20940.0, 12554.0, -500.0, -3341.0, -670.0]) / (64.0 * sh * f32s * f4s * om.powi(6));
    a[5][3] = p(&[0.0, 4.0, 105.0, 198.0, -1376.0, -1302.0, -117.0, 58.0]) / (32.0 * sh * f32s * om.powi(6));
    a[5][5] = p(&[0.0, 0.0, 0.0, -6.0, 272.0, -1552.0, 852.0, 2029.0, 430.0]) / (64.0 * sh * f32s * f4s * om.powi(6));
    Coefficients {
        a,
        b22: cth * (1.0 + 2.0 * s) / (2.0 * om),
        b31: -3.0 * p(&[1.0, 3.0, 3.0, 2.0]) / (8.0 * om.powi(3)),
        b42: cth * p(&[6.0, -26.0, -182.0, -204.0, -25.0, 26.0]) / (6.0 * f32s * om.powi(4)),
        b44: cth * p(&[24.0, 92.0, 122.0, 66.0, 67.0, 34.0]) / (24.0 * f32s * om.powi(4)),
        b53: 9.0 * p(&[132.0, 17.0, -2216.0, -5897.0, -6292.0, -2687.0, 194.0, 467.0, 82.0]) / (128.0 * f32s * f4s * om.powi(6)),
        b55: 5.0 * p(&[300.0, 1579.0, 3176.0, 2949.0, 1188.0, 675.0, 1326.0, 827.0, 130.0]) / (384.0 * f32s * f4s * om.powi(6)),
        c0: th.sqrt(),
        c2: th.sqrt() * (2.0 + 7.0 * s * s) / (4.0 * om * om),
        c4: th.sqrt() * p(&[4.0, 32.0, -116.0, -400.0, -71.0, 146.0]) / (32.0 * om.powi(5)),
        d2: -0.5 * cth.sqrt(),
        d4: cth.sqrt() * p(&[2.0, 4.0, 1.0, 2.0]) / (8.0 * om.powi(3)),
    }
}

/// Eulerian current and phase speed residual for wave number k.
fn residual(k: f64, height: f64, omega: f64, depth: f64, current: CurrentCriterion, g: f64) -> (f64, f64) {
    let c = coefficients(k * depth);
    let eps = 0.5 * k * height;
    let e2 = eps * eps;
    let ue = match current {
        CurrentCriterion::Eulerian(u) => u,
        CurrentCriterion::MassTransport(u) => u + (g / k).sqrt() * (e2 * c.d2 + e2 * e2 * c.d4) / (k * depth),
    };
    let r = omega / k - ue - (g / k).sqrt() * (c.c0 + e2 * c.c2 + e2 * e2 * c.c4);
    (r, ue)
}

pub(crate) fn solve(height: f64, omega: f64, depth: f64, current: CurrentCriterion, g: f64) -> Result<RegularWave, String> {
    let u0 = match current {
        CurrentCriterion::Eulerian(u) | CurrentCriterion::MassTransport(u) => u,
    };
    let mut k = crate::linear_wave_number(omega, depth, u0, g);
    let mut converged = false;
    for _ in 0..100 {
        let (r, _) = residual(k, height, omega, depth, current, g);
        let h = 1e-7 * k;
        let dr = (residual(k + h, height, omega, depth, current, g).0 - residual(k - h, height, omega, depth, current, g).0) / (2.0 * h);
        let mut step = r / dr;
        // Keep k positive and the step moderate.
        if step.abs() > 0.3 * k {
            step = 0.3 * k * step.signum();
        }
        k -= step;
        if step.abs() < 1e-14 * k {
            converged = true;
            break;
        }
    }
    if !converged || !k.is_finite() {
        return Err("Stokes 5th order: no wave length found for this height, period and depth (too steep or too shallow; use the stream-function theory)".into());
    }
    let (_, ue) = residual(k, height, omega, depth, current, g);
    let c = coefficients(k * depth);
    let eps = 0.5 * k * height;
    let ue2 = ue - (g / k).sqrt() * (eps * eps * c.d2 + eps.powi(4) * c.d4) / (k * depth);
    let eta = vec![
        (eps + eps.powi(3) * c.b31 - eps.powi(5) * (c.b53 + c.b55)) / k,
        (eps.powi(2) * c.b22 + eps.powi(4) * c.b42) / k,
        (-eps.powi(3) * c.b31 + eps.powi(5) * c.b53) / k,
        eps.powi(4) * c.b44 / k,
        eps.powi(5) * c.b55 / k,
    ];
    // u = ∂φ/∂x = C0 √(g/k) Σ ε^i j A_ij cosh(jky) cos jθ; written against cosh(jkd).
    let kd = (k * depth).min(DEEP_KD);
    let scale = c.c0 * (g / k).sqrt();
    let b = (1..=5)
        .map(|j| {
            let sum: f64 = (1..=5).map(|i| eps.powi(i as i32) * c.a[i][j]).sum();
            scale * j as f64 * (j as f64 * kd).cosh() * sum
        })
        .collect();
    Ok(RegularWave { theory: Theory::Stokes5, height, period: 2.0 * std::f64::consts::PI / omega, depth, g, k, omega, current_euler: ue, mass_transport: ue2, eta, b })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn low_order_coefficients_match_stokes2() {
        // B22 is the 2nd-order Stokes surface coefficient; A11, A22 the potential.
        for kd in [0.5, 1.0, 2.0, 5.0] {
            let c = coefficients(kd);
            let (sh, ch) = (f64::sinh(kd), f64::cosh(kd));
            assert!((c.b22 - ch * (2.0 + (2.0 * kd).cosh()) / (4.0 * sh.powi(3))).abs() < 1e-12 * c.b22);
            assert!((c.a[2][2] - 3.0 / (8.0 * sh.powi(4))).abs() < 1e-12 * c.a[2][2]);
        }
        // Deep water limits: B31 = −3/8, C2 = 1/2.
        let c = coefficients(30.0);
        assert!((c.b31 + 0.375).abs() < 1e-12);
        assert!((c.c2 - 0.5).abs() < 1e-12);
    }
}
