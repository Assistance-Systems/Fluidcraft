// SPDX-License-Identifier: AGPL-3.0-or-later
//! Stream-function waves: the Fourier approximation method of M. M. Rienecker and
//! J. D. Fenton (J. Fluid Mech. 104, 1981), in the form of J. D. Fenton (Computers &
//! Geosciences 14(3), 1988).
//!
//! In a frame moving with the wave the flow is steady. With y the height above the bed,
//! X = x − ct, the stream function
//!
//! ```text
//! ψ(X, y) = B0 y + Σ_{j=1}^{N} B_j sinh(jky) / cosh(jkd) cos(jkX)
//! ```
//!
//! satisfies Laplace's equation and the bed condition exactly. The unknowns (k, the surface
//! heights η_m at N+1 points from crest to trough, B_0..B_N, the flux Q and the Bernoulli
//! constant R) follow from Newton's method on
//!
//! * the surface is a streamline: ψ(X_m, η_m) = −Q,
//! * the pressure on it is constant: ½ (U² + V²) + g η_m = R,
//! * the mean depth is d, the height is H,
//! * the period and current: c = ω/k with c + B0 = ū₁ (Eulerian) or c − Q/d = ū₂.
//!
//! The height is raised in steps from a linear wave, each step starting from the last
//! solution. Everything is made dimensionless with d and g.

use crate::regular::{CurrentCriterion, RegularWave, Theory};
use crate::{cosh_ratio, sinh_ratio};

struct Problem {
    n: usize,
    height: f64,
    omega: f64,
    current: CurrentCriterion,
}

impl Problem {
    fn size(&self) -> usize {
        2 * self.n + 5
    }
    fn i_eta(&self, m: usize) -> usize {
        1 + m
    }
    fn i_b(&self, j: usize) -> usize {
        self.n + 2 + j
    }
    fn i_q(&self) -> usize {
        2 * self.n + 3
    }
    fn i_r(&self) -> usize {
        2 * self.n + 4
    }

    fn residual(&self, z: &[f64], r: &mut [f64]) {
        let n = self.n;
        let k = z[0];
        let b0 = z[self.i_b(0)];
        let q = z[self.i_q()];
        let rr = z[self.i_r()];
        for m in 0..=n {
            let eta = z[self.i_eta(m)];
            let mut psi = b0 * eta;
            let (mut u, mut v) = (b0, 0.0);
            for j in 1..=n {
                let bj = z[self.i_b(j)];
                let jf = j as f64;
                let arg = jf * m as f64 * std::f64::consts::PI / n as f64;
                let (sh, ch) = (sinh_ratio(jf * k * eta, jf * k), cosh_ratio(jf * k * eta, jf * k));
                psi += bj * sh * arg.cos();
                u += jf * k * bj * ch * arg.cos();
                v += jf * k * bj * sh * arg.sin();
            }
            r[m] = psi + q;
            r[n + 1 + m] = 0.5 * (u * u + v * v) + eta - rr;
        }
        let mut mean = 0.5 * (z[self.i_eta(0)] + z[self.i_eta(n)]);
        for m in 1..n {
            mean += z[self.i_eta(m)];
        }
        r[2 * n + 2] = mean / n as f64 - 1.0;
        r[2 * n + 3] = z[self.i_eta(0)] - z[self.i_eta(n)] - self.height;
        let c = self.omega / k;
        r[2 * n + 4] = match self.current {
            CurrentCriterion::Eulerian(u1) => c + b0 - u1,
            CurrentCriterion::MassTransport(u2) => c - q - u2,
        };
    }

    /// Newton's method with a finite-difference Jacobian. Returns the final residual norm.
    fn newton(&self, z: &mut [f64]) -> f64 {
        let size = self.size();
        let mut r = vec![0.0; size];
        let mut r2 = vec![0.0; size];
        let mut jac = vec![0.0; size * size];
        let mut norm = f64::INFINITY;
        for _ in 0..40 {
            self.residual(z, &mut r);
            norm = r.iter().map(|x| x * x).sum::<f64>().sqrt();
            if norm < 1e-13 || !norm.is_finite() {
                break;
            }
            for c in 0..size {
                let h = 1e-7 * z[c].abs().max(1e-4);
                let keep = z[c];
                z[c] = keep + h;
                self.residual(z, &mut r2);
                z[c] = keep;
                for row in 0..size {
                    jac[row * size + c] = (r2[row] - r[row]) / h;
                }
            }
            let Some(dz) = lu_solve(&mut jac, &r, size) else {
                return f64::INFINITY;
            };
            // Damp the step if it would make k or the depth negative.
            let mut lambda = 1.0;
            while lambda > 1e-3 && (z[0] - lambda * dz[0] <= 0.0 || (0..=self.n).any(|m| z[self.i_eta(m)] - lambda * dz[self.i_eta(m)] <= 0.0)) {
                lambda *= 0.5;
            }
            for (zi, d) in z.iter_mut().zip(&dz) {
                *zi -= lambda * d;
            }
        }
        norm
    }
}

/// Gaussian elimination with partial pivoting; `a` is row-major and overwritten.
fn lu_solve(a: &mut [f64], b: &[f64], n: usize) -> Option<Vec<f64>> {
    let mut x = b.to_vec();
    for col in 0..n {
        let piv = (col..n).max_by(|&i, &j| a[i * n + col].abs().total_cmp(&a[j * n + col].abs()))?;
        if a[piv * n + col].abs() < 1e-300 {
            return None;
        }
        if piv != col {
            for c in 0..n {
                a.swap(piv * n + c, col * n + c);
            }
            x.swap(piv, col);
        }
        for row in col + 1..n {
            let f = a[row * n + col] / a[col * n + col];
            if f != 0.0 {
                for c in col..n {
                    a[row * n + c] -= f * a[col * n + c];
                }
                x[row] -= f * x[col];
            }
        }
    }
    for row in (0..n).rev() {
        let mut s = x[row];
        for c in row + 1..n {
            s -= a[row * n + c] * x[c];
        }
        x[row] = s / a[row * n + row];
    }
    Some(x)
}

/// Number of Fourier terms for a wave of height `h` relative to the breaking height and
/// relative depth kd: more terms for steep and shallow waves.
pub fn default_order(h_rel: f64, kd: f64) -> usize {
    let mut n = 12;
    if h_rel > 0.5 || kd < 1.0 {
        n = 20;
    }
    if h_rel > 0.8 || kd < 0.5 {
        n = 28;
    }
    if h_rel > 0.92 || kd < 0.3 {
        n = 36;
    }
    n
}

/// Solve for a stream-function wave. `order` = number of Fourier terms N (None: chosen from
/// the steepness and depth).
pub fn solve(height: f64, omega: f64, depth: f64, current: CurrentCriterion, order: Option<usize>, g: f64) -> Result<RegularWave, String> {
    if order.is_some() {
        return solve_n(height, omega, depth, current, order, g);
    }
    // Raise the number of terms until the last surface coefficient is negligible (the series
    // converges slowly for long waves in shallow water and for waves near breaking).
    let mut n = None;
    loop {
        let w = solve_n(height, omega, depth, current, n, g)?;
        let tail = w.eta.last().unwrap().abs() / w.eta[0].abs().max(1e-300);
        let len = w.eta.len();
        if tail < 1e-7 || len >= 64 {
            return Ok(w);
        }
        n = Some((len * 3 / 2).min(64));
    }
}

fn solve_n(height: f64, omega: f64, depth: f64, current: CurrentCriterion, order: Option<usize>, g: f64) -> Result<RegularWave, String> {
    let d = depth;
    let vel = (g * d).sqrt();
    let w = omega * (d / g).sqrt();
    let cur = match current {
        CurrentCriterion::Eulerian(u) => CurrentCriterion::Eulerian(u / vel),
        CurrentCriterion::MassTransport(u) => CurrentCriterion::MassTransport(u / vel),
    };
    let u0 = match cur {
        CurrentCriterion::Eulerian(u) | CurrentCriterion::MassTransport(u) => u,
    };
    let h = height / d;
    // Linear dispersion with g = 1, d = 1: ω = k ū + √(k tanh k).
    let k_lin = {
        let f = |k: f64| k * u0 + (k * k.tanh()).sqrt() - w;
        let mut k = (w * w).max(w);
        for _ in 0..200 {
            let v = f(k);
            let dv = (f(k * (1.0 + 1e-7)) - f(k * (1.0 - 1e-7))) / (2e-7 * k);
            let kn = k - v / dv;
            k = if kn > 0.0 { kn } else { 0.5 * k };
            if v.abs() < 1e-15 {
                break;
            }
        }
        k
    };
    let h_break = crate::choose::breaking_height_dimless(k_lin);
    let h_rel = h / h_break;
    if h_rel > 0.995 {
        return Err(format!("the wave breaks: H = {height:.3} m is above the highest possible wave ({:.3} m) for this period and depth", h_break * d));
    }
    let n = order.unwrap_or_else(|| default_order(h_rel, k_lin)).clamp(4, 64);
    let steps = 1 + (h_rel * 16.0).ceil() as usize;
    let mut z = vec![0.0; 2 * n + 5];
    let mut prev: Option<Vec<f64>> = None;
    let mut prev2: Option<Vec<f64>> = None;
    for s in 1..=steps {
        let hs = h * s as f64 / steps as f64;
        let p = Problem { n, height: hs, omega: w, current: cur };
        match (&prev, &prev2) {
            (Some(a), Some(b)) => {
                for i in 0..z.len() {
                    z[i] = 2.0 * a[i] - b[i];
                }
            }
            (Some(a), None) => z.copy_from_slice(a),
            _ => {
                let k = k_lin;
                let c_r = (k.tanh() / k).sqrt(); // intrinsic phase speed
                z[0] = k;
                for m in 0..=n {
                    z[p.i_eta(m)] = 1.0 + 0.5 * hs * (m as f64 * std::f64::consts::PI / n as f64).cos();
                }
                z[p.i_b(0)] = -c_r;
                z[p.i_b(1)] = 0.5 * hs * c_r / k.tanh() / k;
                // c − Q = ū₂ ≈ U  →  Q ≈ c − U.
                z[p.i_q()] = w / k - u0;
                z[p.i_b(0)] = u0 - w / k;
                z[p.i_r()] = 1.0 + 0.5 * c_r * c_r;
            }
        }
        let res = p.newton(&mut z);
        if res.is_nan() || res >= 1e-9 {
            // Retry from the last converged solution without extrapolation.
            if let Some(a) = &prev {
                z.copy_from_slice(a);
                let res2 = p.newton(&mut z);
                if res2.is_nan() || res2 >= 1e-9 {
                    return Err(format!("stream-function wave did not converge at {:.0} % of the height (residual {res2:.1e})", 100.0 * hs / h));
                }
            } else {
                return Err(format!("stream-function wave did not converge (residual {res:.1e})"));
            }
        }
        prev2 = prev.take();
        prev = Some(z.clone());
    }
    let p = Problem { n, height: h, omega: w, current: cur };
    let k = z[0];
    // Cosine coefficients of the surface from its N+1 values (trapezoidal rule, exact
    // interpolation at the points).
    let eta_m: Vec<f64> = (0..=n).map(|m| z[p.i_eta(m)]).collect();
    let mut eta = Vec::with_capacity(n);
    for j in 1..=n {
        let mut s = 0.0;
        for (m, e) in eta_m.iter().enumerate() {
            let wgt = if m == 0 || m == n { 0.5 } else { 1.0 };
            s += wgt * e * (j as f64 * m as f64 * std::f64::consts::PI / n as f64).cos();
        }
        let f = if j == n { 1.0 } else { 2.0 };
        eta.push(f * s / n as f64 * d);
    }
    let b: Vec<f64> = (1..=n).map(|j| j as f64 * k * z[p.i_b(j)] * vel).collect();
    let c = w / k;
    let ue = (c + z[p.i_b(0)]) * vel;
    let u2 = (c - z[p.i_q()]) * vel;
    Ok(RegularWave { theory: Theory::StreamFunction, height, period: 2.0 * std::f64::consts::PI / omega, depth, g, k: k / d, omega, current_euler: ue, mass_transport: u2, eta, b })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn small_wave_is_linear() {
        let (h, t, d) = (0.01, 6.0, 20.0);
        let w = solve(h, 2.0 * std::f64::consts::PI / t, d, CurrentCriterion::Eulerian(0.0), None, crate::G).unwrap();
        let k = crate::linear_wave_number(w.omega, d, 0.0, crate::G);
        assert!((w.k / k - 1.0).abs() < 1e-5, "k {} vs {}", w.k, k);
        assert!((w.eta[0] / (0.5 * h) - 1.0).abs() < 1e-3);
    }
}
