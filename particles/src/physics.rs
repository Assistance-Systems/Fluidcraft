// SPDX-License-Identifier: AGPL-3.0-or-later
//! The forces on a particle and how its velocity and position change over a step.
//!
//! A parcel of diameter d and density ρ_p in a fluid of density ρ_f and viscosity μ follows
//! (Maxey and Riley 1983, "Equation of motion for a small rigid sphere in a nonuniform flow",
//! Phys. Fluids 26, 883–889, without the Basset history force):
//!
//! ```text
//! (ρ_p + C_vm ρ_f) V dv/dt = (m_p/τ_d)(u − v)            drag
//!                          + (ρ_p − ρ_f) V g              gravity and buoyancy
//!                          + ρ_f V Du/Dt                  pressure gradient (optional)
//!                          + C_vm ρ_f V Du/Dt             virtual mass (optional, C_vm = ½)
//!                          + F_L                          Saffman lift (optional)
//! ```
//!
//! with the drag relaxation time τ_d = ρ_p d² / (18 μ f(Re)), f = C_D Re / 24 from the drag law
//! and Re = ρ_f |u − v| d / μ. The pressure-gradient term uses the fluid's acceleration Du/Dt =
//! ∂u/∂t + (u·∇)u, which holds the dynamic pressure gradient and the viscous stress; the
//! hydrostatic part of the pressure is the buoyancy term (the flow solver's pressure has no
//! hydrostatic part).
//!
//! Over a step h the fluid velocity u, the other accelerations a and the relaxation time τ are
//! frozen at the start of the step, and the equation is solved exactly:
//! v(h) = u + aτ + (v₀ − u − aτ) e^(−h/τ). This "analytic" update is stable for any step, so
//! small particles (τ ≪ h) need no tiny steps: they take the local fluid velocity plus their
//! settling velocity aτ (Crowe, Schwarzkopf, Sommerfeld and Tsuji 2012, "Multiphase Flows with
//! Droplets and Particles", 2nd ed., CRC Press).

use fluidcraft_case::particles::DragLaw;
use fluidcraft_mesh::geom::{add, cross, dot, norm, scale, sub, V3};

/// Coefficient of the virtual (added) mass of a sphere.
pub const C_VM: f64 = 0.5;

/// The carrier fluid's properties.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Fluid {
    /// kg/m³
    pub density: f64,
    /// Dynamic viscosity, Pa·s.
    pub viscosity: f64,
}

impl Fluid {
    /// Kinematic viscosity, m²/s.
    pub fn nu(&self) -> f64 {
        self.viscosity / self.density
    }
}

/// Which optional forces act.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Forces {
    pub drag: DragLaw,
    pub pressure_gradient: bool,
    pub virtual_mass: bool,
    pub saffman_lift: bool,
}

impl Default for Forces {
    fn default() -> Self {
        Forces { drag: DragLaw::SchillerNaumann, pressure_gradient: false, virtual_mass: false, saffman_lift: false }
    }
}

/// Particle Reynolds number ρ_f |u − v| d / μ.
pub fn reynolds(fluid: &Fluid, d: f64, slip: f64) -> f64 {
    fluid.density * slip.abs() * d / fluid.viscosity
}

/// Morsi and Alexander (1972), "An investigation of particle trajectories in two-phase flow
/// systems", J. Fluid Mech. 55(2), 193–208: C_D = a₁ + a₂/Re + a₃/Re² with (Re upper limit,
/// a₁, a₂, a₃) per range.
const MORSI_ALEXANDER: [(f64, f64, f64, f64); 8] = [
    (0.1, 0.0, 24.0, 0.0),
    (1.0, 3.690, 22.73, 0.0903),
    (10.0, 1.222, 29.1667, -3.8889),
    (100.0, 0.6167, 46.50, -116.67),
    (1000.0, 0.3644, 98.33, -2778.0),
    (5000.0, 0.357, 148.62, -47500.0),
    (10000.0, 0.46, -490.546, 578700.0),
    (f64::INFINITY, 0.5191, -1662.5, 5416700.0),
];

/// The drag factor f = C_D Re / 24: 1 in Stokes flow, larger as inertia grows.
pub fn drag_factor(law: DragLaw, re: f64) -> f64 {
    let re = re.max(0.0);
    match law {
        DragLaw::Stokes => 1.0,
        // Schiller and Naumann (1933), "Über die grundlegenden Berechnungen bei der
        // Schwerkraftaufbereitung", Z. Ver. Dtsch. Ing. 77, 318–320
        DragLaw::SchillerNaumann => {
            if re < 1000.0 {
                1.0 + 0.15 * re.powf(0.687)
            } else {
                0.44 * re / 24.0
            }
        }
        DragLaw::MorsiAlexander => {
            if re < 0.1 {
                return 1.0;
            }
            let (_, a1, a2, a3) = MORSI_ALEXANDER.iter().copied().find(|r| re < r.0).unwrap_or(MORSI_ALEXANDER[7]);
            (a1 + a2 / re + a3 / (re * re)) * re / 24.0
        }
    }
}

/// The drag coefficient C_D of a sphere at Reynolds number `re` (> 0).
pub fn drag_coefficient(law: DragLaw, re: f64) -> f64 {
    24.0 * drag_factor(law, re) / re.max(1e-300)
}

/// Drag relaxation time τ_d = ρ_p d² / (18 μ f), s: how long a particle takes to follow a
/// change of the flow.
pub fn relaxation_time(rho_p: f64, d: f64, mu: f64, f: f64) -> f64 {
    rho_p * d * d / (18.0 * mu * f.max(1e-12))
}

/// Saffman's lift on a sphere in shear flow (Saffman 1965, "The lift on a small sphere in a slow
/// shear flow", J. Fluid Mech. 22, 385–400; corrigendum 1968, J. Fluid Mech. 31, 624), for any
/// direction of the shear through the vorticity ω = ∇ × u:
/// F = 1.615 μ d² (ν |ω|)^(−½) (u − v) × ω, N. A particle lagging the flow moves towards the
/// faster fluid. Valid while Re_p ≪ (d² |ω| / ν)^½ ≪ 1.
pub fn saffman_lift(fluid: &Fluid, d: f64, slip: V3, vorticity: V3) -> V3 {
    let w = norm(vorticity);
    if !w.is_finite() || w <= 0.0 {
        return [0.0; 3];
    }
    let c = 1.615 * fluid.viscosity * d * d / (fluid.nu() * w).sqrt();
    scale(cross(slip, vorticity), c)
}

/// What the particle sees at the start of a step.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Surroundings {
    /// Fluid velocity at the particle, with the turbulent fluctuation of the random walk, m/s.
    pub u: V3,
    /// Mean fluid velocity (for the lift's slip velocity), m/s.
    pub u_mean: V3,
    /// The fluid's acceleration Du/Dt, m/s² (pressure gradient and virtual mass).
    pub dudt: V3,
    /// Vorticity of the mean flow, 1/s (lift).
    pub vorticity: V3,
    /// Gravity, m/s².
    pub gravity: V3,
}

/// The result of one step.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Step {
    /// Velocity at the end of the step.
    pub v: V3,
    /// Displacement over the step.
    pub dx: V3,
    /// Momentum the fluid gave the particle through drag and lift over the step, per kg of
    /// particle, m/s: the flow loses as much (two-way coupling).
    pub impulse: V3,
    /// Effective relaxation time τ (with the virtual mass), s.
    pub tau: f64,
    /// Particle Reynolds number at the start of the step.
    pub re: f64,
    /// Acceleration from the forces other than drag, per effective mass, m/s²: the particle
    /// drifts at aτ relative to the fluid when it has settled.
    pub a: V3,
}

/// Advance a particle of density `rho_p` and diameter `d` with velocity `v0` by `h` seconds
/// (exact for frozen surroundings, see the module notes).
pub fn advance(forces: &Forces, fluid: &Fluid, rho_p: f64, d: f64, v0: V3, s: &Surroundings, h: f64) -> Step {
    let ratio = fluid.density / rho_p;
    let c_vm = if forces.virtual_mass { C_VM } else { 0.0 };
    // effective mass per particle mass
    let mass = 1.0 + c_vm * ratio;
    let slip = sub(s.u, v0);
    let re = reynolds(fluid, d, norm(slip));
    let tau_d = relaxation_time(rho_p, d, fluid.viscosity, drag_factor(forces.drag, re));
    let tau = tau_d * mass;
    // forces other than drag, per particle mass
    let mut other = scale(s.gravity, 1.0 - ratio);
    if forces.pressure_gradient {
        other = add(other, scale(s.dudt, ratio));
    }
    if forces.virtual_mass {
        other = add(other, scale(s.dudt, c_vm * ratio));
    }
    let mut lift = [0.0; 3];
    if forces.saffman_lift {
        let m_p = rho_p * std::f64::consts::PI * d * d * d / 6.0;
        lift = scale(saffman_lift(fluid, d, sub(s.u_mean, v0), s.vorticity), 1.0 / m_p);
        other = add(other, lift);
    }
    let a = scale(other, 1.0 / mass);
    let v_inf = add(s.u, scale(a, tau));
    let x = h / tau;
    let (e, one_minus_e) = if x.is_finite() { ((-x).exp(), -(-x).exp_m1()) } else { (0.0, 1.0) };
    let d0 = sub(v0, v_inf);
    let v = add(v_inf, scale(d0, e));
    let dx = add(scale(v_inf, h), scale(d0, tau * one_minus_e));
    // drag impulse per particle mass: (1/τ_d) ∫(u − v) dt, with ∫(u − v) dt = −aτh − d₀τ(1 − e)
    let drag = scale(add(scale(a, -h), scale(d0, -one_minus_e)), mass);
    let impulse = add(drag, scale(lift, h));
    Step { v, dx, impulse, tau, re, a }
}

/// Settling (terminal) speed of a particle in still fluid under gravity `g` (m/s², magnitude),
/// m/s: drag balances gravity and buoyancy, (ρ_p − ρ_f) g V = 3π μ d f(Re) w. Positive when it
/// sinks, negative when it rises (a bubble).
pub fn terminal_speed(law: DragLaw, fluid: &Fluid, rho_p: f64, d: f64, g: f64) -> f64 {
    let stokes = (rho_p - fluid.density) * g * d * d / (18.0 * fluid.viscosity);
    let w_s = stokes.abs();
    if w_s == 0.0 || !w_s.is_finite() {
        return 0.0;
    }
    // w f(Re(w)) = w_s, increasing in w, with the root between 0 and w_s (f ≥ 1)
    let (mut lo, mut hi) = (0.0, w_s);
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if mid * drag_factor(law, reynolds(fluid, d, mid)) < w_s {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi) * stokes.signum()
}

/// Reflect velocity `v` off a wall with unit normal `n` (either side): the normal part reversed
/// and scaled by `e_n`, the tangential part scaled by `e_t`.
pub fn rebound(v: V3, n: V3, e_n: f64, e_t: f64) -> V3 {
    let vn = dot(v, n);
    let normal = scale(n, vn);
    let tangential = sub(v, normal);
    add(scale(tangential, e_t), scale(normal, -e_n))
}

#[cfg(test)]
mod tests {
    use super::*;

    const AIR: Fluid = Fluid { density: 1.2, viscosity: 1.8e-5 };
    const WATER: Fluid = Fluid { density: 998.0, viscosity: 1.0e-3 };

    #[test]
    fn drag_laws_agree_where_they_should() {
        for re in [1e-3, 0.05] {
            assert!((drag_factor(DragLaw::MorsiAlexander, re) - 1.0).abs() < 1e-12);
            assert!((drag_factor(DragLaw::SchillerNaumann, re) - 1.0).abs() < 0.02);
        }
        // the Morsi-Alexander pieces join up (within the table's rounding)
        for r in MORSI_ALEXANDER.iter().take(6) {
            let (a, b) = (drag_coefficient(DragLaw::MorsiAlexander, r.0 * (1.0 - 1e-9)), drag_coefficient(DragLaw::MorsiAlexander, r.0 * (1.0 + 1e-9)));
            assert!((a - b).abs() < 0.01 * a, "at Re {}: {a} and {b}", r.0);
        }
        // a sphere at Re 100: C_D about 1.09 (standard drag curve); both laws within 5 %
        for law in [DragLaw::SchillerNaumann, DragLaw::MorsiAlexander] {
            let cd = drag_coefficient(law, 100.0);
            assert!((cd - 1.09).abs() < 0.055, "{law:?}: {cd}");
        }
        assert!((drag_coefficient(DragLaw::SchillerNaumann, 2000.0) - 0.44).abs() < 1e-12);
    }

    #[test]
    fn stokes_settling_is_reached_exactly() {
        // a 20 µm water droplet in still air: Re ≪ 1, Stokes drag
        let (rho_p, d, g) = (998.0, 20e-6, 9.81);
        let w = (rho_p - AIR.density) * g * d * d / (18.0 * AIR.viscosity);
        let tau = relaxation_time(rho_p, d, AIR.viscosity, 1.0);
        let s = Surroundings { gravity: [0.0, 0.0, -g], ..Default::default() };
        let forces = Forces { drag: DragLaw::Stokes, ..Default::default() };
        // one big step and many small ones land on the same exact solution
        let big = advance(&forces, &AIR, rho_p, d, [0.0; 3], &s, 5.0 * tau);
        let mut v = [0.0; 3];
        let mut z = 0.0;
        for _ in 0..500 {
            let st = advance(&forces, &AIR, rho_p, d, v, &s, 0.01 * tau);
            v = st.v;
            z += st.dx[2];
        }
        let exact_v = -w * (1.0 - (-5.0f64).exp());
        let exact_z = -w * (5.0 * tau - tau * (1.0 - (-5.0f64).exp()));
        assert!((big.v[2] - exact_v).abs() < 1e-12 * w, "{} vs {exact_v}", big.v[2]);
        assert!((v[2] - exact_v).abs() < 1e-9 * w);
        assert!((big.dx[2] - exact_z).abs() < 1e-12 * w * tau && (z - exact_z).abs() < 1e-9 * w * tau);
        // stable for steps far longer than τ: the settling speed, no overshoot
        let huge = advance(&forces, &AIR, rho_p, d, [0.0; 3], &s, 1e6 * tau);
        assert!((huge.v[2] + w).abs() < 1e-12 * w);
        // and the terminal speed solver agrees
        assert!((terminal_speed(DragLaw::Stokes, &AIR, rho_p, d, g) - w).abs() < 1e-9 * w);
        // Schiller-Naumann is slower once Re grows: a 1 mm sand grain in water
        let ws = terminal_speed(DragLaw::SchillerNaumann, &WATER, 2650.0, 1e-3, g);
        let wst = (2650.0 - 998.0) * g * 1e-6 / (18.0 * 1e-3);
        let re = reynolds(&WATER, 1e-3, ws);
        assert!(ws < 0.5 * wst && (ws * drag_factor(DragLaw::SchillerNaumann, re) - wst).abs() < 1e-6 * wst, "{ws} {wst}");
    }

    #[test]
    fn relaxation_towards_a_uniform_flow() {
        // a particle at rest put into a uniform stream approaches it as 1 − e^(−t/τ)
        let (rho_p, d) = (2500.0, 50e-6);
        let tau = relaxation_time(rho_p, d, AIR.viscosity, 1.0);
        let s = Surroundings { u: [10.0, 0.0, 0.0], u_mean: [10.0, 0.0, 0.0], ..Default::default() };
        let st = advance(&Forces { drag: DragLaw::Stokes, ..Default::default() }, &AIR, rho_p, d, [0.0; 3], &s, tau);
        assert!((st.v[0] - 10.0 * (1.0 - (-1.0f64).exp())).abs() < 1e-12);
        // the drag impulse is the momentum the particle gained
        assert!((st.impulse[0] - st.v[0]).abs() < 1e-12);
        assert!((st.tau - tau).abs() < 1e-15);
    }

    #[test]
    fn bubbles_rise_with_virtual_mass() {
        // a 0.5 mm air bubble in water rises at (ρ_f − ρ_p) g d² / (18 μ f) / ... (drag-limited);
        // with the virtual mass it starts at about 2 g upwards
        let s = Surroundings { gravity: [0.0, 0.0, -9.81], ..Default::default() };
        let f = Forces { drag: DragLaw::SchillerNaumann, virtual_mass: true, pressure_gradient: true, saffman_lift: false };
        let st = advance(&f, &WATER, 1.2, 0.5e-3, [0.0; 3], &s, 1e-6);
        let acc = st.v[2] / 1e-6;
        assert!((acc - 2.0 * 9.81 * (1.0 - 1.2 / 998.0) / (1.0 + 1.2 / (0.5 * 998.0)) * (1.0 / (1.0 + 0.0))).abs() < 0.05 * 19.6, "{acc}");
        let w = terminal_speed(DragLaw::SchillerNaumann, &WATER, 1.2, 0.5e-3, 9.81);
        assert!(w < 0.0, "a bubble rises: {w}");
        let mut v = [0.0; 3];
        for _ in 0..2000 {
            v = advance(&f, &WATER, 1.2, 0.5e-3, v, &s, 1e-4).v;
        }
        assert!((v[2] + w).abs() < 1e-6 * w.abs(), "{} vs {}", v[2], -w);
    }

    #[test]
    fn saffman_lift_points_to_the_faster_fluid() {
        // shear u = (κ y, 0, 0): vorticity (0, 0, −κ); a particle lagging the flow (slip +x)
        // is pushed to +y
        let kappa = 100.0;
        let f = saffman_lift(&AIR, 1e-4, [0.1, 0.0, 0.0], [0.0, 0.0, -kappa]);
        assert!(f[1] > 0.0 && f[0].abs() < 1e-30 && f[2].abs() < 1e-30);
        let expect = 1.615 * AIR.viscosity * 1e-8 * 0.1 * (kappa / AIR.nu()).sqrt();
        assert!((f[1] - expect).abs() < 1e-12 * expect);
        assert_eq!(saffman_lift(&AIR, 1e-4, [0.1, 0.0, 0.0], [0.0; 3]), [0.0; 3]);
    }

    #[test]
    fn rebound_keeps_the_speed_when_elastic() {
        let v = [3.0, -4.0, 1.0];
        let n = [0.0, 1.0, 0.0];
        let r = rebound(v, n, 1.0, 1.0);
        assert_eq!(r, [3.0, 4.0, 1.0]);
        assert!((norm(r) - norm(v)).abs() < 1e-12);
        let r = rebound(v, [0.0, -1.0, 0.0], 0.5, 0.8);
        assert!((r[1] - 2.0).abs() < 1e-12 && (r[0] - 2.4).abs() < 1e-12);
    }
}
