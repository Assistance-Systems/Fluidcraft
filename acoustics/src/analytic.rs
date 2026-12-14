// SPDX-License-Identifier: AGPL-3.0-or-later
//! Exact sound fields of point sources, for checking the far-field solvers against (code
//! verification) and for the validation cases' reference values: a monopole and a dipole at
//! rest, a monopole in a uniform stream, and monopoles and dipoles moving on a circle (the
//! rotating sources of Brentner & Farassat's checks of formulation 1A).
//!
//! All are solutions of the linear wave equation outside the source point, given by a velocity
//! potential φ: p' = −ρ₀ (∂φ/∂t + U·∇φ), u = U + ∇φ, ρ' = p'/c₀² (U the stream, zero in still
//! fluid). Their density, velocity and pressure on any surface round the source, fed to the
//! permeable FW-H formulation, must give back their own pressure outside it.
//!
//! * Monopole at rest of volume flow q(t): φ = −q(t − r/c)/(4π r) (Pierce, Acoustics, §4.3).
//! * Point force F(t) on the fluid (compact dipole): p' = 1/(4π) [ r̂·Ḟ/(c r) + r̂·F/r² ]_ret
//!   (Curle 1955; Pierce §4.4), with its velocity from the momentum equation.
//! * Monopole in a uniform stream U (Mach M along the stream): φ = −q(t − T)/(4π R_s) with
//!   R_s = √(x² + β²(y² + z²)) and T = (R_s − M x)/(c β²), β² = 1 − M², x along the stream
//!   (the convected Green's function, e.g. Garrick & Watkins 1953, NACA Report 1198).
//! * Monopole moving on a path s(τ): φ = −[ q(τ) / (4π r (1 − M_r)) ]_ret, the retarded time
//!   τ solving t − τ = |x − s(τ)|/c (the Liénard–Wiechert potential of acoustics; Dowling &
//!   Ffowcs Williams, Sound and Sources of Sound, §9). A rotating dipole is two such monopoles
//!   of opposite sign close together.
//!
//! Where a closed form of p' and u would be long (the moving and convected sources), they come
//! from central differences of φ; the step is small enough that this is exact to about 1e-7.

pub type V3 = [f64; 3];

fn dot(a: V3, b: V3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn sub(a: V3, b: V3) -> V3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
fn add(a: V3, b: V3) -> V3 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}
fn scale(a: V3, s: f64) -> V3 {
    [a[0] * s, a[1] * s, a[2] * s]
}
fn norm(a: V3) -> f64 {
    dot(a, a).sqrt()
}

/// An exact sound field.
pub trait Field: Sync {
    /// Acoustic pressure p' (Pa), fluid velocity u (m/s, the stream included) and density
    /// change ρ' (kg/m³) at `x` and time `t`.
    fn at(&self, x: V3, t: f64) -> (f64, V3, f64);
    /// The fluid far away: speed of sound, density, stream velocity.
    fn medium(&self) -> crate::fwh::Medium;
}

/// A monopole at rest in still fluid: volume flow q(t) = `q` sin(ω t) at `centre`.
#[derive(Clone, Copy, Debug)]
pub struct Monopole {
    pub centre: V3,
    /// Amplitude of the volume flow, m³/s.
    pub q: f64,
    /// Angular frequency, rad/s.
    pub omega: f64,
    pub c0: f64,
    pub rho0: f64,
}

impl Field for Monopole {
    fn at(&self, x: V3, t: f64) -> (f64, V3, f64) {
        let d = sub(x, self.centre);
        let r = norm(d);
        let tau = t - r / self.c0;
        let (s, c) = (self.omega * tau).sin_cos();
        let pi4 = 4.0 * std::f64::consts::PI;
        let p = self.rho0 * self.q * self.omega * c / (pi4 * r);
        let ur = self.q * self.omega * c / (pi4 * self.c0 * r) + self.q * s / (pi4 * r * r);
        (p, scale(d, ur / r), p / (self.c0 * self.c0))
    }
    fn medium(&self) -> crate::fwh::Medium {
        crate::fwh::Medium::still(self.c0, self.rho0)
    }
}

/// A point force F(t) = `force` sin(ω t) on still fluid at `centre`: a compact dipole.
#[derive(Clone, Copy, Debug)]
pub struct Dipole {
    pub centre: V3,
    /// Force amplitude and direction, N.
    pub force: V3,
    pub omega: f64,
    pub c0: f64,
    pub rho0: f64,
}

impl Dipole {
    /// F, Ḟ and G = ∫F dt at time τ.
    fn force_at(&self, tau: f64) -> (V3, V3, V3) {
        let (s, c) = (self.omega * tau).sin_cos();
        (scale(self.force, s), scale(self.force, self.omega * c), scale(self.force, -c / self.omega))
    }
}

impl Field for Dipole {
    fn at(&self, x: V3, t: f64) -> (f64, V3, f64) {
        let d = sub(x, self.centre);
        let r = norm(d);
        let rh = scale(d, 1.0 / r);
        let c = self.c0;
        let (f, fd, g) = self.force_at(t - r / c);
        let pi4 = 4.0 * std::f64::consts::PI;
        let p = (dot(rh, fd) / (c * r) + dot(rh, f) / (r * r)) / pi4;
        let (fr, fdr, gr) = (dot(f, rh), dot(fd, rh), dot(g, rh));
        let k = -1.0 / (pi4 * self.rho0);
        let u = [0, 1, 2].map(|i| k * (-fdr * rh[i] / (c * c * r) + (f[i] - 3.0 * fr * rh[i]) / (c * r * r) + (g[i] - 3.0 * gr * rh[i]) / (r * r * r)));
        (p, u, p / (c * c))
    }
    fn medium(&self) -> crate::fwh::Medium {
        crate::fwh::Medium::still(self.c0, self.rho0)
    }
}

/// A field given by its velocity potential φ(x, t) in a medium with a stream: p', u and ρ' by
/// central differences.
pub trait Potential: Sync {
    fn phi(&self, x: V3, t: f64) -> f64;
    fn stream(&self) -> crate::fwh::Medium;
    /// Steps of the differences in time (s) and space (m).
    fn steps(&self) -> (f64, f64);
}

impl<T: Potential> Field for T {
    fn at(&self, x: V3, t: f64) -> (f64, V3, f64) {
        let m = self.stream();
        let (ht, hx) = self.steps();
        let phi_t = (self.phi(x, t + ht) - self.phi(x, t - ht)) / (2.0 * ht);
        let grad: V3 = std::array::from_fn(|i| {
            let mut a = x;
            let mut b = x;
            a[i] += hx;
            b[i] -= hx;
            (self.phi(a, t) - self.phi(b, t)) / (2.0 * hx)
        });
        let p = -m.rho0 * (phi_t + dot(m.flow, grad));
        (p, add(m.flow, grad), p / (m.c0 * m.c0))
    }
    fn medium(&self) -> crate::fwh::Medium {
        self.stream()
    }
}

/// A monopole held at `centre` in a uniform stream (a wind tunnel): volume flow `q` sin(ω t).
#[derive(Clone, Copy, Debug)]
pub struct ConvectedMonopole {
    pub centre: V3,
    pub q: f64,
    pub omega: f64,
    pub c0: f64,
    pub rho0: f64,
    /// The stream's velocity, m/s (subsonic).
    pub flow: V3,
}

impl Potential for ConvectedMonopole {
    fn phi(&self, x: V3, t: f64) -> f64 {
        let d = sub(x, self.centre);
        let u = norm(self.flow);
        let (m, along) = if u > 0.0 { (u / self.c0, dot(d, scale(self.flow, 1.0 / u))) } else { (0.0, 0.0) };
        let b2 = 1.0 - m * m;
        let across2 = dot(d, d) - along * along;
        let rs = (along * along + b2 * across2).sqrt();
        let delay = (rs - m * along) / (self.c0 * b2);
        -self.q * (self.omega * (t - delay)).sin() / (4.0 * std::f64::consts::PI * rs)
    }
    fn stream(&self) -> crate::fwh::Medium {
        crate::fwh::Medium { c0: self.c0, rho0: self.rho0, flow: self.flow }
    }
    fn steps(&self) -> (f64, f64) {
        (1e-4 / self.omega, 1e-4 * self.c0 / self.omega)
    }
}

/// Monopoles moving on a circle round `axis` through `centre` at Ω rad/s, each with its own
/// starting angle and sign: one is a rotating monopole, two of opposite sign close together a
/// rotating dipole. Volume flow of each `sign · q` sin(ω t), in still fluid.
#[derive(Clone, Debug)]
pub struct Rotating {
    pub centre: V3,
    /// Unit axis; the circle lies in the plane normal to it.
    pub axis: V3,
    /// (circle radius m, starting angle rad, sign) of each monopole.
    pub sources: Vec<(f64, f64, f64)>,
    pub spin: f64,
    pub q: f64,
    pub omega: f64,
    pub c0: f64,
    pub rho0: f64,
}

impl Rotating {
    /// One monopole on a circle of `radius`.
    #[allow(clippy::too_many_arguments)]
    pub fn monopole(centre: V3, axis: V3, radius: f64, spin: f64, q: f64, omega: f64, c0: f64, rho0: f64) -> Rotating {
        Rotating { centre, axis, sources: vec![(radius, 0.0, 1.0)], spin, q, omega, c0, rho0 }
    }

    /// Two monopoles of opposite sign `gap` apart along the radius (a dipole along the radius,
    /// turning with the rotor), centred on a circle of `radius`.
    #[allow(clippy::too_many_arguments)]
    pub fn dipole(centre: V3, axis: V3, radius: f64, gap: f64, spin: f64, q: f64, omega: f64, c0: f64, rho0: f64) -> Rotating {
        Rotating { centre, axis, sources: vec![(radius + gap / 2.0, 0.0, 1.0), (radius - gap / 2.0, 0.0, -1.0)], spin, q, omega, c0, rho0 }
    }

    fn frame(&self) -> (V3, V3) {
        let a = self.axis;
        let t = if a[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
        let e1 = {
            let c = [t[1] * a[2] - t[2] * a[1], t[2] * a[0] - t[0] * a[2], t[0] * a[1] - t[1] * a[0]];
            scale(c, 1.0 / norm(c))
        };
        let e2 = [a[1] * e1[2] - a[2] * e1[1], a[2] * e1[0] - a[0] * e1[2], a[0] * e1[1] - a[1] * e1[0]];
        (e1, e2)
    }

    /// Where monopole (radius, angle) is at time τ, and its velocity.
    pub fn path(&self, radius: f64, angle: f64, tau: f64) -> (V3, V3) {
        let (e1, e2) = self.frame();
        let a = angle + self.spin * tau;
        let (s, c) = a.sin_cos();
        let pos = add(self.centre, add(scale(e1, radius * c), scale(e2, radius * s)));
        let vel = add(scale(e1, -radius * self.spin * s), scale(e2, radius * self.spin * c));
        (pos, vel)
    }
}

impl Potential for Rotating {
    fn phi(&self, x: V3, t: f64) -> f64 {
        let mut phi = 0.0;
        for &(radius, angle, sign) in &self.sources {
            // retarded time by Newton's method: g(τ) = t − τ − |x − s(τ)|/c = 0
            let mut tau = t - norm(sub(x, self.path(radius, angle, t).0)) / self.c0;
            for _ in 0..60 {
                let (s, v) = self.path(radius, angle, tau);
                let d = sub(x, s);
                let r = norm(d);
                let g = t - tau - r / self.c0;
                let dg = -1.0 + dot(scale(d, 1.0 / r), v) / self.c0;
                let step = g / dg;
                tau -= step;
                if step.abs() < 1e-15 * t.abs().max(1.0) {
                    break;
                }
            }
            let (s, v) = self.path(radius, angle, tau);
            let d = sub(x, s);
            let r = norm(d);
            let mr = dot(scale(d, 1.0 / r), v) / self.c0;
            phi -= sign * self.q * (self.omega * tau).sin() / (4.0 * std::f64::consts::PI * r * (1.0 - mr));
        }
        phi
    }
    fn stream(&self) -> crate::fwh::Medium {
        crate::fwh::Medium::still(self.c0, self.rho0)
    }
    fn steps(&self) -> (f64, f64) {
        let w = self.omega.max(self.spin.abs());
        (1e-4 / w, 1e-4 * self.c0 / w)
    }
}
