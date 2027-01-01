// SPDX-License-Identifier: AGPL-3.0-or-later
//! The pressure-based solver for a compressible gas, Mach 0 to about 0.8 (step 1 of model 2).
//!
//! * a gas at rest stays at rest;
//! * heated flow in a constant-area duct (Rayleigh flow) follows the exact solution of the
//!   conservation laws (Shapiro, *The Dynamics and Thermodynamics of Compressible Fluid Flow*,
//!   1953, ch. 8): mass flux, momentum and total enthalpy, with the ideal gas;
//! * the first sound mode of a closed tube has the period 2L/c (Kinsler & Frey, *Fundamentals of
//!   Acoustics*, 4th ed., 2000, §9.2) and the isentropic ratio of pressure and temperature, and a
//!   sound mode decays at the classical (Stokes–Kirchhoff) absorption rate;
//! * Couette flow heats by friction as the exact parabola says;
//! * a converging nozzle follows the area–Mach relation of the isentropic flow;
//! * at a Mach number of a thousandth the gas is the incompressible fluid: the DFG benchmark 2D-1
//!   cylinder (Schäfer & Turek 1996) and the lid-driven cavity of Re 100 (Ghia et al. 1982) come out
//!   as the incompressible solver's, to a millionth;
//! * the laminar boundary layer on a flat plate at Mach 0.5 and 0.8 follows the compressible
//!   similarity solution (White, *Viscous Fluid Flow*, ch. 7), with Sutherland's viscosity.
//!
//! The energy equation is the one for the static temperature, with the pressure work and the friction
//! heating as sources. It is exact where the velocity profile is what the mesh represents (the
//! Couette parabola, the duct) and it leaves the wall temperature of a boundary layer 5 % short of
//! the friction heating on a mesh of 110 × 56 cells (3 % on 220 × 112: the error falls with the mesh;
//! the plate test). A shock needs the conservative form of the total energy (step 2 of the model).

use fluidcraft_case::species::{ideal_gas_density, library_gas, GasProperties};
use fluidcraft_fv::density::{Compressible, Gas, Law, Temperature, VariableDensity, ViscosityLaw};
use fluidcraft_fv::ops::TimeScheme;
use fluidcraft_fv::scalar::{ScalarBc, ScalarSpec};
use fluidcraft_fv::simple::{FlowBc, Settings, Simple};
use fluidcraft_fv::{grad, FvMesh};
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::PatchKind;
use std::sync::Arc;

const P0: f64 = 101_325.0;
const T0: f64 = 300.0;
const MU_AIR: f64 = 1.8e-5;

/// The viscosity of the tests.
fn mu() -> f64 {
    MU_AIR
}
const PRANDTL: f64 = 0.71;

fn air() -> GasProperties {
    library_gas("air").unwrap().properties
}

/// The gas's constants: specific gas constant R, specific heat c_p, ratio γ and the reference
/// density ρ_ref = P0/(R T0).
fn constants() -> (f64, f64, f64, f64) {
    let a = air();
    let r = a.gas_constant();
    let cp = a.specific_heat;
    (r, cp, cp / (cp - r), ideal_gas_density(P0, a.molar_mass, T0))
}

/// Switch the solver's gas on: ideal gas of air at P0 whose temperature is scalar `t`.
fn make_compressible(s: &mut Simple, t: usize) {
    make_compressible_with_viscosity(s, t, mu());
}

/// The same with the dynamic viscosity `mu` (Pa s) instead of air's.
fn make_compressible_with_viscosity(s: &mut Simple, t: usize, mu: f64) {
    make_gas(s, t, ViscosityLaw::Constant(mu));
}

/// The same with the viscosity law `viscosity`.
fn make_gas(s: &mut Simple, t: usize, viscosity: ViscosityLaw) {
    let (_, cp, _, rho_ref) = constants();
    let law = Law::IdealGas { pressure: P0, temperature: Temperature::Scalar(t), gases: vec![Gas { scalar: None, props: air() }] };
    let d = VariableDensity::new(&s.m, law, viscosity, rho_ref, None);
    s.enable_variable_density(d).unwrap();
    s.enable_compressible(Compressible::new(cp, PRANDTL)).unwrap();
}

fn settings() -> Settings {
    let (_, _, _, rho_ref) = constants();
    Settings { nu: mu() / rho_ref, alpha_u: 0.8, alpha_p: 1.0, ..Default::default() }
}

/// A one-dimensional duct 0 ≤ x ≤ `length` of `n` cells (one cell high, slip above and below),
/// with an inlet of speed `u_in` and temperature T0 and an outlet at the pressure P0, heated
/// uniformly at `heat` K/s (per unit of the reference density: the heat per unit volume is
/// ρ_ref c_p `heat`).
fn duct(n: usize, length: f64, u_in: f64, heat: f64) -> Simple {
    let mesh = BlockMesh::new_2d(n, 1, [0.0, 0.0], [length, 0.01], 0.01)
        .side(0, "inlet", PatchKind::Patch)
        .side(1, "outlet", PatchKind::Patch)
        .side(2, "bottom", PatchKind::Symmetry)
        .side(3, "top", PatchKind::Symmetry)
        .build()
        .unwrap();
    let bcs = [("inlet", FlowBc::inlet(move |_| [u_in, 0.0, 0.0])), ("outlet", FlowBc::Outlet(0.0)), ("bottom", FlowBc::Symmetry), ("top", FlowBc::Symmetry)];
    let mut s = Simple::new(FvMesh::new(mesh), &bcs, settings()).unwrap();
    s.set_velocity(|_| [u_in, 0.0, 0.0]);
    let (_, _, _, rho_ref) = constants();
    let mut spec = ScalarSpec::temperature(mu() / rho_ref, PRANDTL, T0).bc("inlet", ScalarBc::Value(T0));
    if heat != 0.0 {
        spec.source = Some(Arc::new(move |_| heat));
    }
    let t = s.add_scalar(spec).unwrap();
    make_compressible(&mut s, t);
    s
}

/// The exact Rayleigh flow of the duct above: mass flux G = ρu, momentum P + G u and total
/// enthalpy c_p T + u²/2 = c_p T_t(x) with T_t(x) = T_t(0) + q x/(G c_p) (q the heat per unit
/// volume). For the inlet pressure `p_in` it returns (u, T, P) at `x`; the speed is the
/// subsonic root of (γ + 1)/(2γ) u² − (P/G + u_in) u + R T_t = 0.
fn rayleigh(x: f64, p_in: f64, u_in: f64, heat: f64) -> (f64, f64, f64) {
    let (r, cp, gamma, rho_ref) = constants();
    let g = p_in * u_in / (r * T0);
    let q = rho_ref * cp * heat;
    let tt = T0 + u_in * u_in / (2.0 * cp) + q * x / (g * cp);
    let b = p_in / g + u_in;
    let a = (gamma + 1.0) / (2.0 * gamma);
    let u = (b - (b * b - 4.0 * a * r * tt).sqrt()) / (2.0 * a);
    let t = tt - u * u / (2.0 * cp);
    (u, t, g * r * t / u)
}

/// The inlet pressure for which the duct of `length` has P0 at its outlet.
fn rayleigh_inlet_pressure(length: f64, u_in: f64, heat: f64) -> f64 {
    let (mut lo, mut hi) = (0.7 * P0, 1.6 * P0);
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        // (a trial pressure too low to carry the heat gives no real speed: the duct would choke)
        let p_out = rayleigh(length, mid, u_in, heat).2;
        if p_out.is_nan() || p_out < P0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

#[test]
fn a_gas_at_rest_stays_at_rest() {
    let mut s = duct(20, 1.0, 0.0, 0.0);
    s.start_transient(1e-3, TimeScheme::Bdf2);
    for _ in 0..5 {
        s.step(5, 1e-12);
    }
    let umax = s.u[0].cells.iter().fold(0.0f64, |m, v| m.max(v.abs()));
    let pmax = s.p.cells.iter().fold(0.0f64, |m, v| m.max(v.abs()));
    let tdev = s.scalars[0].field.cells.iter().fold(0.0f64, |m, v| m.max((v - T0).abs()));
    println!("at rest: |u| {umax:.2e}, |p| {pmax:.2e}, |T - T0| {tdev:.2e}");
    assert!(umax < 1e-9 && pmax < 1e-6 && tdev < 1e-9);
}

/// The errors of a steady heated duct of `n` cells against the exact Rayleigh flow: the rms speed,
/// temperature and pressure errors (the temperature after the filter (1, 2, 1)/4 over the cells
/// that are not at an end, see below) in the fractions of the inlet speed, T0 and the pressure
/// drop, and the number of iterations.
///
/// The convection scheme of the scalars (limited linear) leaves an odd-even pattern in the
/// temperature of a flow with no diffusion at all, a constant ±0.6 K (a half of a percent of the
/// 70 K rise) that the variable-density solver of low Mach number has just the same (it does not
/// reach the speed, the density at the faces, or the pressure). The cells at the two ends take
/// the first-order boundary values (zero gradient pressure at the inlet, outflow at the outlet).
fn rayleigh_errors(n: usize, length: f64, u_in: f64, heat: f64) -> ([f64; 3], usize) {
    let p_in = rayleigh_inlet_pressure(length, u_in, heat);
    let rho_ref = constants().3;
    let mut s = duct(n, length, u_in, heat);
    let (it, res) = s.solve(1e-10, 4000, |_, _| {});
    assert!(res.u[0] < 1e-8 && res.p < 1e-8, "the duct of {n} cells at {u_in} m/s does not settle: {res:?}");
    let cc = s.m.mesh.cell_centres().to_vec();
    let temp = &s.scalars[0].field.cells;
    let (mut su, mut st, mut sp) = (0.0f64, 0.0f64, 0.0f64);
    for (c, x) in cc.iter().enumerate() {
        let (u, t, p) = rayleigh(x[0], p_in, u_in, heat);
        su += ((s.u[0].cells[c] - u) / u_in).powi(2);
        sp += (((P0 + rho_ref * s.p.cells[c]) - p) / (p_in - P0)).powi(2);
        if c > 0 && c + 1 < n {
            st += ((0.25 * temp[c - 1] + 0.5 * temp[c] + 0.25 * temp[c + 1] - t) / T0).powi(2);
        }
    }
    let d = s.density.as_ref().unwrap();
    let (g_max, g_min) = d.mass_flux[..s.m.n_internal()].iter().fold((f64::MIN, f64::MAX), |(a, b), &g| (a.max(g), b.min(g)));
    assert!((g_max - g_min) / g_max < 1e-9, "the mass flux changes along the duct");
    ([(su / n as f64).sqrt(), (st / (n - 2) as f64).sqrt(), (sp / n as f64).sqrt()], it)
}

/// Steady heated flow at Mach 0.29 at the inlet: the speed, the temperature and the pressure
/// follow the exact solution of the conservation laws, and the mass flux is the same through
/// every face.
#[test]
fn heated_duct_follows_the_exact_rayleigh_flow() {
    let (length, u_in, heat) = (1.0, 100.0, 7_400.0);
    let p_in = rayleigh_inlet_pressure(length, u_in, heat);
    let (u_out, t_out, _) = rayleigh(length, p_in, u_in, heat);
    println!("exact: inlet pressure {p_in:.1} Pa, outlet speed {u_out:.2} m/s, outlet temperature {t_out:.2} K");
    let mut errors = vec![];
    for n in [20usize, 40, 80] {
        let (e, it) = rayleigh_errors(n, length, u_in, heat);
        println!("{n:3} cells: {it} iterations; rms speed error {:.2e}, temperature {:.2e}, pressure {:.2e} of the drop", e[0], e[1], e[2]);
        errors.push(e);
    }
    // the cells at the two ends take first-order boundary values: the error falls to 0.4 per
    // refinement (measured 2.0e-3, 7.2e-4 and 2.6e-4 in the speed), and is below these limits at 80 cells
    assert!(errors[2][0] < 4e-4 && errors[2][1] < 5e-5 && errors[2][2] < 2.5e-3, "{errors:?}");
    for k in 0..3 {
        assert!(errors[2][k] < 0.2 * errors[0][k], "the error does not fall with the mesh: {errors:?}");
    }
}

/// The same duct at Mach 0.58 at the inlet, heated until the flow leaves at Mach 0.8: a steady
/// run settles only with the pressure's step in pseudo-time (the module [`fluidcraft_fv::density`]), and then
/// follows the exact solution just as well.
#[test]
fn heated_duct_at_high_subsonic_speed_follows_the_exact_rayleigh_flow() {
    let (r, _, gamma, _) = constants();
    let (length, u_in, heat) = (1.0, 200.0, 18_000.0);
    let p_in = rayleigh_inlet_pressure(length, u_in, heat);
    let (u_out, t_out, _) = rayleigh(length, p_in, u_in, heat);
    println!("exact: inlet pressure {p_in:.1} Pa, outlet speed {u_out:.2} m/s, outlet Mach {:.3}", u_out / (gamma * r * t_out).sqrt());
    assert!(u_out / (gamma * r * t_out).sqrt() > 0.79, "the duct is meant to leave at about Mach 0.8");
    let mut errors = vec![];
    for n in [20usize, 40, 80] {
        let (e, it) = rayleigh_errors(n, length, u_in, heat);
        println!("{n:3} cells: {it} iterations; rms speed error {:.2e}, temperature {:.2e}, pressure {:.2e} of the drop", e[0], e[1], e[2]);
        errors.push(e);
    }
    assert!(errors[2][0] < 1e-3 && errors[2][1] < 2e-4 && errors[2][2] < 1e-2, "{errors:?}");
    for k in 0..3 {
        assert!(errors[2][k] < 0.3 * errors[0][k], "the error does not fall with the mesh: {errors:?}");
    }
}

/// Couette flow of a gas between plates at the same temperature, the upper one moving at 300
/// m/s (Mach 0.87 of the wall speed over the sound speed of the wall temperature): constant
/// viscosity and conductivity give the speed U y/H and the temperature T_w + (Pr U²/(8 c_p))
/// 4 (y/H)(1 − y/H) (Brinkman number heating, White, *Viscous Fluid Flow*, 3rd ed., 2006,
/// §3-4.1), and the two plates carry away what the friction heats, μ U²/H per area.
#[test]
fn couette_flow_heats_by_friction_as_the_exact_solution() {
    let (_, cp, _, rho_ref) = constants();
    let (h, u_wall, nx, ny) = (0.002, 300.0, 4usize, 40usize);
    let rise = PRANDTL * u_wall * u_wall / (8.0 * cp);
    let t_exact = move |y: f64| T0 + 4.0 * rise * (y / h) * (1.0 - y / h);
    let mesh = BlockMesh::new_2d(nx, ny, [0.0, 0.0], [0.004, h], 0.001)
        .side(0, "inlet", PatchKind::Patch)
        .side(1, "outlet", PatchKind::Patch)
        .side(2, "bottom", PatchKind::Wall)
        .side(3, "top", PatchKind::Wall)
        .build()
        .unwrap();
    let bcs = [
        ("inlet", FlowBc::inlet(move |x| [u_wall * x[1] / h, 0.0, 0.0])),
        ("outlet", FlowBc::Outlet(0.0)),
        ("bottom", FlowBc::Wall([0.0; 3])),
        ("top", FlowBc::Wall([u_wall, 0.0, 0.0])),
    ];
    let mut s = Simple::new(FvMesh::new(mesh), &bcs, settings()).unwrap();
    s.set_velocity(|x| [u_wall * x[1] / h, 0.0, 0.0]);
    let spec = ScalarSpec::temperature(mu() / rho_ref, PRANDTL, T0)
        .bc("inlet", ScalarBc::Profile(Arc::new(move |x| t_exact(x[1]))))
        .bc("bottom", ScalarBc::Value(T0))
        .bc("top", ScalarBc::Value(T0));
    let t = s.add_scalar(spec).unwrap();
    make_compressible(&mut s, t);
    let (it, _) = s.solve(1e-11, 2000, |_, _| {});
    // the cells in the last column
    let cc = s.m.mesh.cell_centres().to_vec();
    let (mut et, mut eu) = (0.0f64, 0.0f64);
    for (c, x) in cc.iter().enumerate() {
        if x[0] > 0.003 {
            et = et.max((s.scalars[0].field.cells[c] - t_exact(x[1])).abs() / rise);
            eu = eu.max((s.u[0].cells[c] - u_wall * x[1] / h).abs() / u_wall);
        }
    }
    // the walls: the shear stress μ U / h and the heat μ U² / (2 h) that each takes away
    let (tau, q) = (mu() * u_wall / h, mu() * u_wall * u_wall / (2.0 * h));
    let shear = s.face_forces(&["bottom", "top"]);
    let heat = s.scalar_wall_flux(t, &["bottom", "top"]);
    let sf = s.m.mesh.face_areas().to_vec();
    let area = |f: usize| fluidcraft_mesh::geom::norm(sf[f]);
    let (mut worst_tau, mut worst_q) = (0.0f64, 0.0f64);
    for (c, f) in &shear {
        // (the force on the bottom wall drags it along, on the top one holds it back)
        let expected = if c[1] < 0.5 * h { tau } else { -tau };
        let face =
            s.m.mesh
                .patch(if c[1] < 0.5 * h { "bottom" } else { "top" })
                .unwrap()
                .faces()
                .min_by(|&a, &b| (s.m.mesh.face_centres()[a][0] - c[0]).abs().total_cmp(&(s.m.mesh.face_centres()[b][0] - c[0]).abs()))
                .unwrap();
        worst_tau = worst_tau.max((f[0] * rho_ref / area(face) / expected - 1.0).abs());
    }
    for (_, flux) in &heat {
        worst_q = worst_q.max((flux * rho_ref * cp / -q - 1.0).abs());
    }
    println!("Couette: {it} iterations; the temperature rise is {rise:.3} K at the centre; error {et:.2e} of it, speed error {eu:.2e}; the walls' shear is {worst_tau:.1e} and heat {worst_q:.1e} off");
    assert!(et < 8e-4 && eu < 1e-6, "temperature {et}, speed {eu}");
    // (the heat flux is the difference of the wall's and the first cell's temperature over half a cell, which is low by half a cell of the 40: 1.25 %)
    assert!(worst_tau < 1e-4 && worst_q < 0.02, "shear {worst_tau}, heat {worst_q}");
}

/// The first sound mode of a closed tube, p' = A cos(π x/L) with the isentropic temperature,
/// oscillates at f = c/(2L), c = √(γ R T0).
#[test]
fn closed_tube_rings_at_the_sound_speed() {
    let (r, _, gamma, rho_ref) = constants();
    let c = (gamma * r * T0).sqrt();
    let length = 1.0;
    let period = 2.0 * length / c;
    let n = 100;
    let mesh = BlockMesh::new_2d(n, 1, [0.0, 0.0], [length, 0.01], 0.01)
        .side(0, "left", PatchKind::Wall)
        .side(1, "right", PatchKind::Wall)
        .side(2, "bottom", PatchKind::Symmetry)
        .side(3, "top", PatchKind::Symmetry)
        .build()
        .unwrap();
    let bcs = [("left", FlowBc::Wall([0.0; 3])), ("right", FlowBc::Wall([0.0; 3])), ("bottom", FlowBc::Symmetry), ("top", FlowBc::Symmetry)];
    let mut s = Simple::new(FvMesh::new(mesh), &bcs, settings()).unwrap();
    // 0.1 % of the pressure
    let amp = 1e-3 * P0 / rho_ref;
    let t = s.add_scalar(ScalarSpec::temperature(mu() / rho_ref, PRANDTL, T0)).unwrap();
    s.set_scalar(t, |x| T0 * (1.0 + (gamma - 1.0) / gamma * rho_ref * amp * (std::f64::consts::PI * x[0] / length).cos() / P0));
    for (cell, x) in s.m.mesh.cell_centres().iter().enumerate() {
        s.p.cells[cell] = amp * (std::f64::consts::PI * x[0] / length).cos();
    }
    let gp = grad::least_squares(&s.m, &s.p);
    s.p.update_boundary(&s.m, Some(&gp));
    make_compressible(&mut s, t);
    let steps_per_period = 100;
    let dt = period / steps_per_period as f64;
    s.start_transient(dt, TimeScheme::Bdf2);
    let mut history = vec![s.p.cells[0] / amp];
    for _ in 0..(3 * steps_per_period) {
        s.step(20, 1e-10);
        history.push(s.p.cells[0] / amp);
    }
    // the times of the first three crossings of zero going down, up, down: half periods
    let mut crossings = vec![];
    for k in 1..history.len() {
        if history[k - 1].signum() != history[k].signum() {
            let f = history[k - 1] / (history[k - 1] - history[k]);
            crossings.push((k as f64 - 1.0 + f) * dt);
        }
    }
    println!("p at the wall / A: {:?}", history.iter().step_by(25).map(|v| (v * 1e4).round() / 1e4).collect::<Vec<_>>());
    println!("zero crossings at {crossings:?} s; the period is {period:.6e} s");
    assert!(crossings.len() >= 5, "{crossings:?}");
    let measured = 2.0 * (crossings[4] - crossings[0]) / 4.0;
    println!("measured period {measured:.6e} s ({:+.3} %)", 100.0 * (measured / period - 1.0));
    assert!((measured / period - 1.0).abs() < 0.01, "period {measured} against {period}");
}

/// The first sound mode of a closed tube of a viscous, heat-conducting gas decays at the rate of
/// classical absorption (Stokes 1845, Kirchhoff 1868; Kinsler & Frey, *Fundamentals of Acoustics*,
/// 4th ed., 2000, §8.2): p' ∝ exp(−Γ t) cos(c k t) cos(k x) with k = π/L and
///
/// Γ = k²/(2ρ) [4μ/3 + μ (γ − 1)/Pr],
///
/// the shear viscosity's share of 4/3 from the velocity gradient and the dilatation, the rest
/// from the conduction of the temperature wave (the bulk viscosity is zero). The tube is 1 cm long
/// and the viscosity 900 times air's, so that four periods lose a quarter of the amplitude. The
/// rate of the solver is within 0.03 % of the exact one; without the dilatation's share (1.56
/// in place of 1.90 in the bracket) it would be 18 % lower, and without conduction 30 %.
#[test]
fn a_sound_mode_decays_at_the_classical_absorption_rate() {
    let (r, _, gamma, rho_ref) = constants();
    let c = (gamma * r * T0).sqrt();
    let (length, mu_test) = (0.01, 0.0164);
    let (period, n) = (2.0 * length / c, 40);
    let mesh = BlockMesh::new_2d(n, 1, [0.0, 0.0], [length, 0.00025], 0.00025)
        .side(0, "left", PatchKind::Wall)
        .side(1, "right", PatchKind::Wall)
        .side(2, "bottom", PatchKind::Symmetry)
        .side(3, "top", PatchKind::Symmetry)
        .build()
        .unwrap();
    let bcs = [("left", FlowBc::Wall([0.0; 3])), ("right", FlowBc::Wall([0.0; 3])), ("bottom", FlowBc::Symmetry), ("top", FlowBc::Symmetry)];
    let mut s = Simple::new(FvMesh::new(mesh), &bcs, Settings { nu: mu_test / rho_ref, alpha_u: 0.8, alpha_p: 1.0, ..Default::default() }).unwrap();
    let amp = 1e-3 * P0 / rho_ref;
    let t = s.add_scalar(ScalarSpec::temperature(mu_test / rho_ref, PRANDTL, T0)).unwrap();
    let k = std::f64::consts::PI / length;
    s.set_scalar(t, |x| T0 * (1.0 + (gamma - 1.0) / gamma * rho_ref * amp * (k * x[0]).cos() / P0));
    for (cell, x) in s.m.mesh.cell_centres().iter().enumerate() {
        s.p.cells[cell] = amp * (k * x[0]).cos();
    }
    let gp = grad::least_squares(&s.m, &s.p);
    s.p.update_boundary(&s.m, Some(&gp));
    make_compressible_with_viscosity(&mut s, t, mu_test);
    let steps_per_period = 100;
    let dt = period / steps_per_period as f64;
    s.start_transient(dt, TimeScheme::Bdf2);
    let mut history = vec![s.p.cells[0] / amp];
    let (mut outer, mut worst) = (0usize, 0.0f64);
    let steps = 9 * steps_per_period / 2;
    for _ in 0..steps {
        let report = s.step(12, 1e-9);
        outer += report.outer_iterations;
        worst = worst.max(report.last.p).max(report.last.u[0]);
        history.push(s.p.cells[0] / amp);
    }
    println!("{:.1} outer iterations per step, the residuals at the end of a step at most {worst:.1e}", outer as f64 / steps as f64);
    // the extrema of the pressure at the wall, each with the parabola through its three samples
    let mut peaks: Vec<(f64, f64)> = vec![];
    for i in 1..history.len() - 1 {
        let (a, b, d) = (history[i - 1], history[i], history[i + 1]);
        if (b - a) * (d - b) < 0.0 {
            let shift = 0.5 * (a - d) / (a - 2.0 * b + d);
            peaks.push(((i as f64 + shift) * dt, (b - 0.25 * (a - d) * shift).abs()));
        }
    }
    assert!(peaks.len() >= 8, "{peaks:?}");
    // the slope of ln(amplitude) against time, by least squares
    let n_p = peaks.len() as f64;
    let (st, sl) = (peaks.iter().map(|p| p.0).sum::<f64>() / n_p, peaks.iter().map(|p| p.1.ln()).sum::<f64>() / n_p);
    let (mut stt, mut stl) = (0.0, 0.0);
    for (tk, ak) in &peaks {
        stt += (tk - st).powi(2);
        stl += (tk - st) * (ak.ln() - sl);
    }
    let gamma_measured = -stl / stt;
    let gamma_exact = k * k / (2.0 * rho_ref) * mu_test * (4.0 / 3.0 + (gamma - 1.0) / PRANDTL);
    println!(
        "{} extrema in four and a half periods; amplitude after the last one {:.4} of the first; decay rate {gamma_measured:.1} /s against the classical {gamma_exact:.1} /s ({:+.2} %)",
        peaks.len(),
        peaks[peaks.len() - 1].1 / peaks[0].1,
        100.0 * (gamma_measured / gamma_exact - 1.0)
    );
    assert!((gamma_measured / gamma_exact - 1.0).abs() < 0.01, "decay rate {gamma_measured} against {gamma_exact}");
}

/// A/A* of the isentropic flow of Mach `m` (Shapiro 1953, eq. 4.19).
fn area_ratio(m: f64, gamma: f64) -> f64 {
    let g = gamma;
    ((2.0 / (g + 1.0)) * (1.0 + 0.5 * (g - 1.0) * m * m)).powf((g + 1.0) / (2.0 * (g - 1.0))) / m
}

/// The subsonic Mach number with the area ratio `a` (A/A* ≥ 1).
fn subsonic_mach(a: f64, gamma: f64) -> f64 {
    let (mut lo, mut hi) = (1e-6, 1.0);
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if area_ratio(mid, gamma) > a {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

/// A converging nozzle between a flat axis (a symmetry plane) and a wall that rises from the base
/// line as b(x) = h_in ε sin²(π x/(2 L)) over the length `length`, so that the flow area falls
/// to 1 − ε of the inlet's. The inlet has the Mach number `m_in` at T0, and the outlet the static
/// pressure of the isentropic flow that has P0 at the inlet. The cells grow from the wall with
/// the ratio `grading`. Returns the solver and the flow height h(x) = h_in − b(x).
fn nozzle(nx: usize, ny: usize, grading: f64, m_in: f64, eps: f64, length: f64) -> (Simple, impl Fn(f64) -> f64) {
    let (r, _, gamma, rho_ref) = constants();
    let h_in = 0.2;
    let bump = move |x: f64| h_in * eps * (std::f64::consts::PI * x / (2.0 * length)).sin().powi(2);
    let mut mesh = BlockMesh::new_2d(nx, ny, [0.0, 0.0], [length, h_in], 0.05)
        .grading([1.0, grading, 1.0])
        .side(0, "inlet", PatchKind::Patch)
        .side(1, "outlet", PatchKind::Patch)
        .side(2, "wall", PatchKind::Wall)
        .side(3, "axis", PatchKind::Symmetry)
        .build()
        .unwrap();
    // the nodes keep their share of the height between the wall and the axis
    let pts = mesh.points().iter().map(|p| [p[0], bump(p[0]) + p[1] * (h_in - bump(p[0])) / h_in, p[2]]).collect::<Vec<_>>();
    mesh.set_points(pts);
    let u_in = m_in * (gamma * r * T0).sqrt();
    // the exit: the Mach number of its area ratio and the isentropic pressure ratio
    let a_star = 1.0 / area_ratio(m_in, gamma);
    let m_out = subsonic_mach((1.0 - eps) / a_star, gamma);
    let ratio = ((1.0 + 0.5 * (gamma - 1.0) * m_in * m_in) / (1.0 + 0.5 * (gamma - 1.0) * m_out * m_out)).powf(gamma / (gamma - 1.0));
    let p_out = (P0 * ratio - P0) / rho_ref;
    let bcs = [("inlet", FlowBc::inlet(move |_| [u_in, 0.0, 0.0])), ("outlet", FlowBc::Outlet(p_out)), ("wall", FlowBc::Wall([0.0; 3])), ("axis", FlowBc::Symmetry)];
    let mut s = Simple::new(FvMesh::new(mesh), &bcs, settings()).unwrap();
    s.set_velocity(|_| [u_in, 0.0, 0.0]);
    let t = s.add_scalar(ScalarSpec::temperature(mu() / rho_ref, PRANDTL, T0).bc("inlet", ScalarBc::Value(T0))).unwrap();
    make_compressible(&mut s, t);
    (s, move |x| h_in - bump(x))
}

/// The errors of the converging nozzle (inlet Mach 0.3, the area falling to 51 % of the inlet's, the
/// flow leaving at Mach 0.8) on `nx` by `ny` cells against the quasi-one-dimensional isentropic flow
/// of the area-Mach relation (Shapiro 1953, ch. 4), in the row of cells next to the axis (outside
/// the boundary layer) and in front of the outlet (x ≤ 0.95 L: the outlet's first-order boundary
/// treatment shows in the last cells, Mach error +1.1 % in the last cell on 80 cells): the largest
/// relative error of the Mach number, the largest error of the static temperature in kelvin, and
/// the largest change of the total pressure P (1 + (γ − 1) M²/2)^(γ/(γ−1)) from its value in the
/// first cell, relative to the pressure drop (the core of the flow is isentropic, so it stays
/// constant). The pressure drop of the whole nozzle is 3 % larger than the isentropic one, the
/// friction of the wall: it comes out at +2.8 % on 40 by 16 cells and +3.0 % on 80 by 24.
/// The momentum convection is first-order upwind: the second-order scheme limit-cycles in the
/// thinnest wall cells of this stretched mesh (the incompressible solver does so too at this speed
/// ratio).
fn nozzle_errors(nx: usize, ny: usize) -> ([f64; 3], usize) {
    let (r, _, gamma, rho_ref) = constants();
    let (m_in, eps, length) = (0.3, 0.49, 2.0);
    let (mut s, flow_height) = nozzle(nx, ny, 30.0, m_in, eps, length);
    s.settings.convection = fluidcraft_fv::ops::Convection::Upwind;
    let (it, res) = s.solve(1e-9, 2500, |_, _| {});
    assert!(res.u[0] < 1e-5 && res.u[1] < 2e-4 && res.p < 1e-5, "the nozzle of {nx} by {ny} cells does not settle: {res:?}");
    let a_star = 1.0 / area_ratio(m_in, gamma);
    let t_t = T0 * (1.0 + 0.5 * (gamma - 1.0) * m_in * m_in);
    let cc = s.m.mesh.cell_centres().to_vec();
    let total = |c: usize| {
        let t = s.scalars[0].field.cells[c];
        let mach = (s.u[0].cells[c].powi(2) + s.u[1].cells[c].powi(2)).sqrt() / (gamma * r * t).sqrt();
        (P0 + rho_ref * s.p.cells[c]) * (1.0 + 0.5 * (gamma - 1.0) * mach * mach).powf(gamma / (gamma - 1.0))
    };
    let (first, last) = (nx * (ny - 1), nx - 1 + nx * (ny - 1));
    let (pt0, drop) = (total(first), {
        let m_ex = |c: usize| subsonic_mach(flow_height(cc[c][0]) / 0.2 / a_star, gamma);
        let p = |m: f64| P0 * ((1.0 + 0.5 * (gamma - 1.0) * m_in * m_in) / (1.0 + 0.5 * (gamma - 1.0) * m * m)).powf(gamma / (gamma - 1.0));
        p(m_ex(first)) - p(m_ex(last))
    });
    let (mut em, mut et, mut ep) = (0.0f64, 0.0f64, 0.0f64);
    for i in 0..nx {
        let c = i + nx * (ny - 1);
        let t = s.scalars[0].field.cells[c];
        let mach = (s.u[0].cells[c].powi(2) + s.u[1].cells[c].powi(2)).sqrt() / (gamma * r * t).sqrt();
        let m_ex = subsonic_mach(flow_height(cc[c][0]) / 0.2 / a_star, gamma);
        let t_ex = t_t / (1.0 + 0.5 * (gamma - 1.0) * m_ex * m_ex);
        if cc[c][0] <= 0.95 * length {
            em = em.max((mach / m_ex - 1.0).abs());
            et = et.max((t - t_ex).abs());
            ep = ep.max((total(c) - pt0).abs() / drop);
        }
    }
    ([em, et, ep], it)
}

/// A converging nozzle, 2D with a boundary layer on its wall and the viscosity of air: in front of
/// the outlet the Mach number and the temperature follow the area-Mach relation, and the total
/// pressure of the core of the flow stays constant (the displacement of the boundary layer and
/// the slope of the wall keep it from being exact; measured 1.75 %, 1.49 K and 2.65 % of the
/// pressure drop on 40 by 16 cells, 0.42 %, 0.53 K and 1.15 % on 80 by 24).
#[test]
fn converging_nozzle_follows_the_area_mach_relation() {
    let (e, it) = nozzle_errors(40, 16);
    println!("nozzle 40 x 16: {it} iterations; Mach error {:.2} %, temperature {:.2} K, total pressure {:.2} % of the drop", 100.0 * e[0], e[1], 100.0 * e[2]);
    assert!(e[0] < 0.022 && e[1] < 1.8 && e[2] < 0.033, "{e:?}");
}

/// The same on 80 by 24 cells (25 s).
#[test]
#[ignore]
fn converging_nozzle_follows_the_area_mach_relation_on_the_fine_mesh() {
    let (e, it) = nozzle_errors(80, 24);
    println!("nozzle 80 x 24: {it} iterations; Mach error {:.2} %, temperature {:.2} K, total pressure {:.2} % of the drop", 100.0 * e[0], e[1], 100.0 * e[2]);
    assert!(e[0] < 0.006 && e[1] < 0.7 && e[2] < 0.015, "{e:?}");
}

// --- the Mach number towards zero: the benchmarks of the incompressible solver ----------------

fn data_path(in_repo: &str) -> std::path::PathBuf {
    let p = std::path::PathBuf::from(in_repo);
    if p.exists() {
        return p;
    }
    p.file_name().map(std::path::PathBuf::from).unwrap_or(p)
}

/// DFG benchmark 2D-1 (Schäfer & Turek 1996), the cylinder in a channel at Re = 20, on the coarse
/// mesh of the incompressible test (`simple.rs`, the validation case `fv-cylinder-2d1`): the
/// drag coefficient, the pressure difference between the points (0.15, 0.2) and (0.25, 0.2) and the
/// iterations of a run of the incompressible solver (`gas` false) or of the gas at the sound speed
/// of 300 K air, with the same kinematic viscosity 1e-3 m²/s (the Mach number of the inlet
/// profile's peak, 0.3 m/s, is 0.9e-3).
fn dfg_2d1(gas: bool) -> (f64, f64, usize) {
    let path = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/data/dfg_h010.msh");
    let thickness = 0.01;
    let mesh = fluidcraft_mesh::gmsh::read(&data_path(path), thickness).unwrap();
    let (um, h, d, nu) = (0.3, 0.41, 0.1, 1e-3);
    let bcs = [
        ("inlet", FlowBc::inlet(move |x| [4.0 * um * x[1] * (h - x[1]) / (h * h), 0.0, 0.0])),
        ("outlet", FlowBc::Outlet(0.0)),
        ("walls", FlowBc::Wall([0.0; 3])),
        ("cylinder", FlowBc::Wall([0.0; 3])),
    ];
    let mut s = Simple::new(FvMesh::new(mesh), &bcs, Settings { nu, ..Default::default() }).unwrap();
    if gas {
        let spec = ScalarSpec::temperature(nu, PRANDTL, T0).bc("inlet", ScalarBc::Value(T0));
        let t = s.add_scalar(spec).unwrap();
        make_compressible_with_viscosity(&mut s, t, nu * constants().3);
    }
    // (the temperature of the gas is uniform to a millionth of a kelvin and its residual settles at 6e-8
    // from the limiter's rounding noise: the flow and the pressure decide when it is done)
    let (mut it, mut r) = (0, None);
    while it < 2000 && !r.as_ref().is_some_and(|r: &fluidcraft_fv::simple::Residuals| r.u[0] < 1e-9 && r.u[1] < 1e-9 && r.p < 1e-9) {
        it += 1;
        r = Some(s.iterate());
    }
    assert!(it < 2000, "did not converge: {r:?}");
    let f = s.force(&["cylinder"]);
    let ubar = 2.0 * um / 3.0;
    let cd = 2.0 * f[0] / (ubar * ubar * d * thickness);
    let g = grad::least_squares(&s.m, &s.p);
    let cc = s.m.mesh.cell_centres();
    let probe = |x: [f64; 2]| {
        let c = (0..s.m.n_cells())
            .min_by(|&a, &b| {
                let dd = |c: usize| (cc[c][0] - x[0]).powi(2) + (cc[c][1] - x[1]).powi(2);
                dd(a).total_cmp(&dd(b))
            })
            .unwrap();
        s.p.cells[c] + g[c][0] * (x[0] - cc[c][0]) + g[c][1] * (x[1] - cc[c][1])
    };
    (cd, probe([0.15, 0.2]) - probe([0.25, 0.2]), it)
}

/// At a Mach number of 1e-3 the gas is the incompressible fluid: the cylinder of the DFG benchmark
/// 2D-1 has the drag and the pressure drop of the incompressible solver on the same mesh, and so
/// the published values (C_D 5.5795, Δp 0.11752 in kinematic units, to 0.5 % on this mesh).
#[test]
fn the_gas_at_a_mach_number_of_a_thousandth_is_the_incompressible_cylinder_flow() {
    let (cd0, dp0, it0) = dfg_2d1(false);
    let (cd, dp, it) = dfg_2d1(true);
    println!(
        "DFG 2D-1: incompressible {it0} iterations, C_D {cd0:.5}, dp {dp0:.6}; gas {it} iterations, C_D {cd:.5}, dp {dp:.6}; differences {:.1e} and {:.1e}",
        cd / cd0 - 1.0,
        dp / dp0 - 1.0
    );
    assert!((cd / cd0 - 1.0).abs() < 2e-4 && (dp / dp0 - 1.0).abs() < 2e-4, "C_D {cd} against {cd0}, dp {dp} against {dp0}");
    assert!((cd / 5.57953523384 - 1.0).abs() < 0.005 && (dp / 0.11752016697 - 1.0).abs() < 0.005, "C_D {cd}, dp {dp}");
}

/// What a run of the DFG benchmark 2D-2 has over the last third of its time: the peaks of the drag and lift coefficients, the
/// Strouhal number, the number of periods, and the mean number of outer iterations of a step.
struct Shedding {
    cd_max: f64,
    cl_max: f64,
    st: f64,
    periods: usize,
    outer: f64,
}

/// DFG benchmark 2D-2 (Schäfer & Turek 1996), the vortex street behind the cylinder at Re = 100, on the coarse mesh of the
/// incompressible test (`dfg.rs`, the validation case `fv-cylinder-2d2`): from rest to t = `t_end` s / `f`, BDF2 with steps of
/// 0.01 s / `f`, the peaks of the drag and lift coefficients and the Strouhal number over the last third of the run (as that
/// test). `f` scales the speed and the kinematic viscosity (the speed of the inlet profile's peak is 1.5 f m/s, the viscosity
/// 1e-3 f m²/s, and the time by 1/f): it is the same flow for the incompressible fluid and a flow at Mach number 0.0043 f at
/// the peak for the gas of 300 K air. The flow starts at once (`ramp` 0) or the inlet's speed rises from 0 to its value over
/// `ramp` s / `f` as (1 − cos(π t/ramp))/2. `gas` false: the incompressible solver (take f = 1).
fn dfg_2d2(gas: bool, f: f64, ramp: f64, t_end: f64) -> Shedding {
    let path = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/data/dfg_h010.msh");
    let thickness = 0.01;
    let mesh = fluidcraft_mesh::gmsh::read(&data_path(path), thickness).unwrap();
    let (um, h, d, nu) = (1.5 * f, 0.41, 0.1, 1e-3 * f);
    let profile = move |x: [f64; 3]| 4.0 * um * x[1] * (h - x[1]) / (h * h);
    let bcs = [
        ("inlet", FlowBc::inlet(move |x| [if ramp > 0.0 { 0.0 } else { profile(x) }, 0.0, 0.0])),
        ("outlet", FlowBc::Outlet(0.0)),
        ("walls", FlowBc::Wall([0.0; 3])),
        ("cylinder", FlowBc::Wall([0.0; 3])),
    ];
    let settings = Settings { nu, alpha_u: 0.9, alpha_p: 1.0, ..Default::default() };
    let mut s = Simple::new(FvMesh::new(mesh), &bcs, settings).unwrap();
    if ramp > 0.0 {
        let t_ramp = ramp / f;
        s.follow_time("inlet", move |t, x| [profile(x) * 0.5 * (1.0 - (std::f64::consts::PI * (t / t_ramp).min(1.0)).cos()), 0.0, 0.0]).unwrap();
    }
    if gas {
        let t = s.add_scalar(ScalarSpec::temperature(nu, PRANDTL, T0).bc("inlet", ScalarBc::Value(T0))).unwrap();
        make_compressible_with_viscosity(&mut s, t, nu * constants().3);
    }
    let (dt, t_end) = (0.01 / f, t_end / f);
    s.start_transient(dt, TimeScheme::Bdf2);
    let ubar = 2.0 * um / 3.0;
    let k = 2.0 / (ubar * ubar * d * thickness);
    let mut hist: Vec<(f64, f64, f64)> = Vec::new();
    let mut outer = 0usize;
    for _ in 0..(t_end / dt).round() as usize {
        let r = s.step(20, 1e-5);
        outer += r.outer_iterations;
        let force = s.force(&["cylinder"]);
        hist.push((r.time, k * force[0], k * force[1]));
    }
    let tail: Vec<&(f64, f64, f64)> = hist.iter().filter(|h| h.0 > t_end * 2.0 / 3.0).collect();
    let cd_max = tail.iter().map(|h| h.1).fold(f64::MIN, f64::max);
    let cl_max = tail.iter().map(|h| h.2).fold(f64::MIN, f64::max);
    let ups: Vec<f64> = tail.windows(2).filter(|w| w[0].2 < 0.0 && w[1].2 >= 0.0).map(|w| w[0].0 + (w[1].0 - w[0].0) * (-w[0].2) / (w[1].2 - w[0].2)).collect();
    assert!(ups.len() >= 5, "no settled shedding: {} upward lift crossings in the last third", ups.len());
    let period = (ups[ups.len() - 1] - ups[0]) / (ups.len() - 1) as f64;
    Shedding { cd_max, cl_max, st: d / (ubar * period), periods: ups.len() - 1, outer: outer as f64 / hist.len() as f64 }
}

/// A line of the comparison of two runs of the vortex street.
fn shedding_line(what: &str, a: &Shedding, reference: &Shedding, seconds: f64) {
    println!(
        "{what}: max C_D {:.4} ({:+.3} %), max C_L {:.4} ({:+.3} %), St {:.4} ({:+.3} %), {} periods, {:.1} outer iterations a step ({seconds:.0} s)",
        a.cd_max,
        100.0 * (a.cd_max / reference.cd_max - 1.0),
        a.cl_max,
        100.0 * (a.cl_max / reference.cl_max - 1.0),
        a.st,
        100.0 * (a.st / reference.st - 1.0),
        a.periods,
        a.outer
    );
}

/// At a Mach number of a few thousandths the gas sheds the vortex street of the incompressible fluid: the cylinder of the DFG
/// benchmark 2D-2, a transient run with a real mean flow (BDF2, the pressure work, the dilatation and the density's time
/// derivative all in), from rest to 8 s. The peaks of the two coefficients and the Strouhal number are those of the
/// incompressible solver to 1e-4, which are Schäfer & Turek's to 0.03 %, 3.5 % and 2.3 % on this mesh (`dfg.rs`).
#[test]
#[ignore = "about 6 minutes with --release: run with --release -- --ignored"]
fn the_gas_sheds_the_vortex_street_of_the_incompressible_cylinder_at_a_low_mach_number() {
    let t0 = std::time::Instant::now();
    let inc = dfg_2d2(false, 1.0, 0.0, 8.0);
    shedding_line("incompressible", &inc, &inc, t0.elapsed().as_secs_f64());
    let gas = dfg_2d2(true, 1.0, 0.0, 8.0);
    shedding_line("gas, Mach 0.0043 at the peak", &gas, &inc, t0.elapsed().as_secs_f64());
    assert!((gas.cd_max / inc.cd_max - 1.0).abs() < 1e-3 && (gas.cl_max / inc.cl_max - 1.0).abs() < 1e-3 && (gas.st / inc.st - 1.0).abs() < 1e-3);
    assert!((gas.cd_max / 3.2200 - 1.0).abs() < 0.01 && (gas.cl_max / 0.9859 - 1.0).abs() < 0.05 && (gas.st / 0.30188 - 1.0).abs() < 0.03);
    assert_eq!(gas.periods, inc.periods);
}

/// The same street at a Mach number of 0.06 and of 0.2 (0.09 and 0.3 at the peak of the inlet's profile), the inlet's speed
/// rising over 6 s of the incompressible flow's time (0.3 s and 0.09 s of the gas's, which is 8 times or more the time a sound
/// wave takes to cross the channel). A start at once, at this speed, sets the channel's sound waves ringing (a jump of the
/// inlet's speed by 70 m/s is a pressure wave of 30 kPa), which the inlet and outlet reflect and nothing damps in a run of
/// this length: the forces came out 37 % and 45 % high then. With the inlet's speed rising gently the gas keeps the shedding
/// at the incompressible fluid's frequency, and its forces differ from the incompressible fluid's by the compressibility,
/// which grows as the square of the Mach number with a part that grows as its fourth power (the speed of the channel's sound
/// waves does not matter: no resonance). There are no published values to compare with at these Mach numbers.
#[test]
#[ignore = "about 15 minutes with --release: run with --release -- --ignored"]
fn the_gas_sheds_a_vortex_street_at_a_mach_number_of_a_fifth() {
    let t0 = std::time::Instant::now();
    let inc = dfg_2d2(false, 1.0, 6.0, 14.0);
    shedding_line("incompressible, inlet ramped over 6 s", &inc, &inc, t0.elapsed().as_secs_f64());
    let slow = dfg_2d2(true, 20.0, 6.0, 14.0);
    shedding_line("gas, Mach 0.06 (0.09 at the peak), inlet ramped", &slow, &inc, t0.elapsed().as_secs_f64());
    let fast = dfg_2d2(true, 70.0, 6.0, 14.0);
    shedding_line("gas, Mach 0.2 (0.3 at the peak), inlet ramped", &fast, &inc, t0.elapsed().as_secs_f64());
    // the street is the same one: as many periods, at the frequency of the incompressible fluid's (0.13 % and 1.2 % off)
    assert!(slow.periods == inc.periods && fast.periods == inc.periods, "{} and {} periods against {}", slow.periods, fast.periods, inc.periods);
    assert!((slow.st / inc.st - 1.0).abs() < 0.005 && (fast.st / inc.st - 1.0).abs() < 0.02, "St {} and {} against {}", slow.st, fast.st, inc.st);
    // the forces rise by the compressibility (drag +0.87 % and +12.3 %, lift +1.6 % and +19.7 %): 14.2 and 12.0 times as much at 3.5
    // times the speed, where the square of the Mach number is 12.25. What the drag has over the square is the next term of the series.
    // At 10, 20, 40 and 70 times the incompressible flow's speed its peak rose by 0.214, 0.865, 3.598 and 12.296 %, and a M² + b M⁴ fits
    // all four to 0.02 points (0.214, 0.865, 3.609, 12.308), the fourth power being 18 % of the square at the last. So the drag's ratio
    // lies over the square's by up to a quarter; the lift's, where that term is small, within 15 % of it.
    let (cd_slow, cd_fast) = (slow.cd_max / inc.cd_max - 1.0, fast.cd_max / inc.cd_max - 1.0);
    let (cl_slow, cl_fast) = (slow.cl_max / inc.cl_max - 1.0, fast.cl_max / inc.cl_max - 1.0);
    assert!(cd_slow > 0.0 && cl_slow > 0.0 && cd_fast > 0.08 && cd_fast < 0.17 && cl_fast > 0.14 && cl_fast < 0.26, "drag {cd_slow} and {cd_fast}, lift {cl_slow} and {cl_fast}");
    let square = (70.0f64 / 20.0).powi(2);
    let (drag, lift) = (cd_fast / cd_slow / square, cl_fast / cl_slow / square);
    assert!((0.95..1.25).contains(&drag) && (lift - 1.0).abs() < 0.15, "the drag rises by {drag} and the lift by {lift} times the square of the Mach number");
}

/// The heights of Ghia, Ghia & Shin's (1982) Table I, the profile of u on the vertical centre
/// line of the lid-driven cavity.
const GHIA_HEIGHTS: [f64; 15] = [0.9766, 0.9688, 0.9609, 0.9531, 0.8516, 0.7344, 0.6172, 0.5, 0.4531, 0.2813, 0.1719, 0.1016, 0.0703, 0.0625, 0.0547];

/// Run `s` until the flow and the pressure have settled to `tol`, whatever the temperature's
/// residual does (see the cylinder above).
fn settle_flow(s: &mut Simple, tol: f64, max_iter: usize) -> usize {
    let mut it = 0;
    let mut r: Option<fluidcraft_fv::simple::Residuals> = None;
    while it < max_iter && !r.as_ref().is_some_and(|r| r.u[0] < tol && r.u[1] < tol && r.p < tol) {
        it += 1;
        r = Some(s.iterate());
    }
    assert!(it < max_iter, "did not settle: {r:?}");
    it
}

/// The lid-driven cavity at Re = 100 (ν = 0.01 m²/s, lid 1 m/s, side 1 m) on n × n cells, closed on
/// all sides: u on the centre line at the heights of Ghia et al., of the incompressible solver or of
/// the gas at 300 K and the same kinematic viscosity (the lid's Mach number is 0.003).
fn cavity_centreline(n: usize, gas: bool) -> Vec<f64> {
    let nu = 0.01;
    let mesh = BlockMesh::new_2d(n, n, [0.0, 0.0], [1.0, 1.0], 0.1)
        .side(0, "walls", PatchKind::Wall)
        .side(1, "walls", PatchKind::Wall)
        .side(2, "walls", PatchKind::Wall)
        .side(3, "lid", PatchKind::Wall)
        .build()
        .unwrap();
    let bcs = [("walls", FlowBc::Wall([0.0; 3])), ("lid", FlowBc::Wall([1.0, 0.0, 0.0]))];
    let mut s = Simple::new(FvMesh::new(mesh), &bcs, Settings { nu, alpha_u: 0.7, ..Default::default() }).unwrap();
    if gas {
        // (the walls hold T0: with insulated walls the friction heats the closed cavity for ever and there is no steady state)
        let spec = ScalarSpec::temperature(nu, PRANDTL, T0).bc("walls", ScalarBc::Value(T0)).bc("lid", ScalarBc::Value(T0));
        let t = s.add_scalar(spec).unwrap();
        make_compressible_with_viscosity(&mut s, t, nu * constants().3);
    }
    settle_flow(&mut s, 1e-9, 4000);
    let g = grad::least_squares(&s.m, &s.u[0]);
    let cc = s.m.mesh.cell_centres();
    GHIA_HEIGHTS
        .iter()
        .map(|&y| {
            let x = [0.5, y];
            let c = (0..s.m.n_cells())
                .min_by(|&a, &b| {
                    let d = |c: usize| (cc[c][0] - x[0]).powi(2) + (cc[c][1] - x[1]).powi(2);
                    d(a).total_cmp(&d(b))
                })
                .unwrap();
            s.u[0].cells[c] + g[c][0] * (x[0] - cc[c][0]) + g[c][1] * (x[1] - cc[c][1])
        })
        .collect()
}

/// A closed cavity, steady: the gas at a lid Mach number of 0.003 has the incompressible solver's
/// recirculating flow. The pressure level is the gas's own (the mass in the cavity), which the
/// iteration only keeps.
#[test]
fn the_gas_in_a_closed_cavity_at_low_mach_number_is_the_incompressible_flow() {
    let inc = cavity_centreline(32, false);
    let gas = cavity_centreline(32, true);
    let worst = inc.iter().zip(&gas).fold(0.0f64, |m, (a, b)| m.max((a - b).abs()));
    println!("cavity 32 x 32: largest difference of u on the centre line, gas against incompressible: {worst:.2e}");
    assert!(worst < 2e-6, "{worst}");
}

/// The compressible laminar boundary layer on an adiabatic flat plate with zero pressure gradient, from
/// the similarity equations in Howarth–Dorodnitsyn (Illingworth–Levy) variables (White, *Viscous Fluid
/// Flow*, 3rd ed., ch. 7):
///
/// (C f″)′ + f f″ = 0 and (C g′ / Pr)′ + f g′ + (γ − 1) M² C f″² = 0,
///
/// with f′ = u / U, g = T / T_e and the Chapman–Rubesin factor C = ρμ / (ρ_e μ_e), here (μ(T) / μ_e) / g at
/// constant pressure. The plate is adiabatic (g′(0) = 0). Returns c_f √Re_x = √2 C_w f″(0) and the wall's
/// (recovery) temperature ratio g(0). The same solution as the density-based solver's test of the plate at
/// Mach 2 (`tests/navier_stokes.rs`).
fn similarity(mach: f64, gamma: f64, prandtl: f64, mu: fluidcraft_case::gas::Viscosity, te: f64) -> (f64, f64) {
    let mue = mu.at(te);
    let c = |g: f64| mu.at(g * te) / mue / g;
    // y = [f, f', C f'', g, C g' / Pr]
    let rhs = |y: [f64; 5]| -> [f64; 5] {
        let cc = c(y[3]);
        let fpp = y[2] / cc;
        let gp = prandtl * y[4] / cc;
        [y[1], fpp, -y[0] * fpp, gp, -y[0] * gp - (gamma - 1.0) * mach * mach * cc * fpp * fpp]
    };
    let end = |s: [f64; 2]| -> [f64; 2] {
        let mut y = [0.0, 0.0, s[0], s[1], 0.0];
        let (h, n) = (0.005, 2000);
        for _ in 0..n {
            let k1 = rhs(y);
            let k2 = rhs(std::array::from_fn(|i| y[i] + 0.5 * h * k1[i]));
            let k3 = rhs(std::array::from_fn(|i| y[i] + 0.5 * h * k2[i]));
            let k4 = rhs(std::array::from_fn(|i| y[i] + h * k3[i]));
            y = std::array::from_fn(|i| y[i] + h / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]));
        }
        [y[1] - 1.0, y[3] - 1.0]
    };
    // Newton on the two unknown wall values, from the incompressible shear and a recovery factor of √Pr
    let mut s = [0.47, 1.0 + prandtl.sqrt() * 0.5 * (gamma - 1.0) * mach * mach];
    for _ in 0..50 {
        let r = end(s);
        if r[0].abs().max(r[1].abs()) < 1e-11 {
            break;
        }
        let d = 1e-7;
        let a = end([s[0] + d, s[1]]);
        let b = end([s[0], s[1] + d]);
        let j = [[(a[0] - r[0]) / d, (b[0] - r[0]) / d], [(a[1] - r[1]) / d, (b[1] - r[1]) / d]];
        let det = j[0][0] * j[1][1] - j[0][1] * j[1][0];
        s[0] -= (j[1][1] * r[0] - j[0][1] * r[1]) / det;
        s[1] -= (j[0][0] * r[1] - j[1][0] * r[0]) / det;
    }
    (2f64.sqrt() * s[0], s[1])
}

/// What a run of the plate has at the plate's wall faces and where it stopped.
struct Plate {
    /// (x / L, c_f √Re_x, wall temperature / free-stream temperature) at the plate's faces.
    wall: Vec<(f64, f64, f64)>,
    iterations: usize,
    residuals: fluidcraft_fv::simple::Residuals,
    /// How far c_f at the middle of the plate moved over the last 100 iterations, relative.
    drift: f64,
}

impl Plate {
    /// The mean of c_f √Re_x and of T_w / T_e over the middle of the plate, 0.2 L to 0.8 L (ahead of that the leading edge is
    /// too near for a boundary layer, behind it the outlet is).
    fn middle(&self) -> (f64, f64) {
        let mid: Vec<_> = self.wall.iter().filter(|w| w.0 > 0.2 && w.0 < 0.8).collect();
        let n = mid.len() as f64;
        (mid.iter().map(|w| w.1).sum::<f64>() / n, mid.iter().map(|w| w.2).sum::<f64>() / n)
    }
}

/// Air at 101 325 Pa and 300 K at Mach `mach` along an adiabatic flat plate (Sutherland's viscosity, Pr 0.71) of the length for
/// which the Reynolds number is 1e5; the plate starts 0.1 L behind the inlet (a slip wall ahead of it), the top is 0.3 L up and
/// lets the flow through at the free-stream pressure. `nx` by `ny` cells, the rows growing 1:`grading` from the plate up. With
/// `gas` false the same plate for the incompressible solver: the density and viscosity of the free stream. The run goes on until
/// the wall shear at the middle of the plate moves by less than 2e-5 in 100 iterations.
fn laminar_plate(mach: f64, nx: usize, ny: usize, grading: f64, gas: bool) -> Plate {
    let (r, cp, gamma, rho_ref) = constants();
    let visc = fluidcraft_case::gas::Viscosity::AIR;
    let mu_e = visc.at(T0);
    let u_e = mach * (gamma * r * T0).sqrt();
    let re_m = rho_ref * u_e / mu_e;
    let len = 1e5 / re_m;
    let mesh = BlockMesh::new_2d(nx, ny, [-0.1 * len, 0.0], [len, 0.3 * len], 0.01 * len)
        .side(0, "inlet", PatchKind::Patch)
        .side(1, "outlet", PatchKind::Patch)
        .side(2, "plate", PatchKind::Wall)
        .side(3, "top", PatchKind::Patch)
        .grading([1.0, grading, 1.0])
        .build()
        .unwrap()
        .split_patch("plate", "ahead", |c| c[0] < 0.0)
        .unwrap();
    let bcs = [
        ("inlet", FlowBc::inlet(move |_| [u_e, 0.0, 0.0])),
        ("outlet", FlowBc::Outlet(0.0)),
        ("top", FlowBc::Outlet(0.0)),
        ("ahead", FlowBc::Symmetry),
        ("plate", FlowBc::Wall([0.0; 3])),
    ];
    // (SIMPLEC with the pressure fully relaxed: with 0.7 and 0.3, which the incompressible plates take, the gas at Mach 0.5 settles to 1e-7 and at Mach 0.8 it does not)
    let settings = Settings { nu: mu_e / rho_ref, alpha_u: 0.9, alpha_p: 1.0, ..Default::default() };
    let mut s = Simple::new(FvMesh::new(mesh), &bcs, settings).unwrap();
    s.set_velocity(|_| [u_e, 0.0, 0.0]);
    let t = s.add_scalar(ScalarSpec::temperature(mu_e / rho_ref, PRANDTL, T0).bc("inlet", ScalarBc::Value(T0))).unwrap();
    if gas {
        make_gas(&mut s, t, ViscosityLaw::Gas(visc));
    }
    let _ = cp;
    let table = |s: &Simple| -> Vec<(f64, f64, f64)> {
        let patch = s.m.mesh.patch("plate").unwrap().clone();
        let sf = s.m.mesh.face_areas().to_vec();
        let own = s.m.mesh.owner().to_vec();
        let q = 0.5 * rho_ref * u_e * u_e;
        s.face_forces(&["plate"])
            .iter()
            .enumerate()
            .map(|(i, (c, f))| {
                let area = fluidcraft_mesh::geom::norm(sf[patch.start + i]);
                let x = c[0] / len;
                (x, f[0] * rho_ref / area / q * (1e5 * x).sqrt(), s.scalars[t].field.cells[own[patch.start + i]] / T0)
            })
            .collect()
    };
    let at_middle = |w: &[(f64, f64, f64)]| w.iter().min_by(|a, b| (a.0 - 0.5).abs().total_cmp(&(b.0 - 0.5).abs())).unwrap().1;
    let (mut iterations, mut residuals, mut drift) = (0, s.iterate(), 1.0);
    let mut last = at_middle(&table(&s));
    // (the vertical momentum's residual stays at 2e-4 whatever happens to the flow, and the temperature's near 5e-4 from the
    // limiter's switching in the free stream: the shear on the plate decides)
    while iterations < 3000 && !(iterations >= 400 && drift < 2e-5) {
        for _ in 0..100 {
            residuals = s.iterate();
        }
        iterations += 100;
        let now = at_middle(&table(&s));
        drift = (now / last - 1.0).abs();
        last = now;
    }
    Plate { wall: table(&s), iterations, residuals, drift }
}

/// The laminar boundary layer on an adiabatic flat plate at Mach 0.5 and 0.8 against the compressible similarity solution
/// (`similarity` above), with the run at Mach 0.05 for what the Navier–Stokes equations on this mesh add to the boundary-layer
/// theory at this Reynolds number and the leading edge: the skin friction is 1.6 % above the similarity solution there, and
/// the Mach number takes 0.35 % of it at 0.5 and 1.1 % at 0.8, as the solution says. The wall temperature of the gas falls
/// 5 % short of the friction heating (see the note on the energy equation at the top of the file).
#[test]
#[ignore = "about 3 minutes with --release: run with --release -- --ignored"]
fn laminar_plate_at_high_subsonic_speed_follows_the_compressible_similarity_solution() {
    let (_, _, gamma, _) = constants();
    let visc = fluidcraft_case::gas::Viscosity::AIR;
    let run = |mach: f64| {
        let t0 = std::time::Instant::now();
        let p = laminar_plate(mach, 110, 56, 40.0, true);
        let (cf, g) = p.middle();
        let (cf_exact, g_exact) = similarity(mach, gamma, PRANDTL, visc, T0);
        println!(
            "plate, Mach {mach}: {} iterations ({:.0} s), residuals u {:.1e} p {:.1e}, the shear moved {:.1e} in the last 100; c_f √Re_x {cf:.4} (similarity {cf_exact:.4}, {:+.2} %), T_w / T_e {g:.4} (similarity {g_exact:.4}, {:+.2} % of the rise)",
            p.iterations,
            t0.elapsed().as_secs_f64(),
            p.residuals.u[0],
            p.residuals.p,
            p.drift,
            100.0 * (cf / cf_exact - 1.0),
            100.0 * ((g - 1.0) / (g_exact - 1.0) - 1.0)
        );
        assert!(p.drift < 1e-4 && p.residuals.u[0] < 1e-5 && p.residuals.p < 1e-4, "Mach {mach} did not settle: {:?}, drift {}", p.residuals, p.drift);
        (cf, cf_exact, g, g_exact)
    };
    let slow = run(0.05);
    let a = run(0.5);
    let b = run(0.8);
    // what the Navier–Stokes solution adds to the boundary-layer theory: the same at every Mach number
    assert!((slow.0 / slow.1 - 1.0).abs() < 0.025, "c_f √Re_x at Mach 0.05 is {} against {}", slow.0, slow.1);
    for (mach, r) in [(0.5, a), (0.8, b)] {
        let effect = (r.0 / slow.0) / (r.1 / slow.1) - 1.0;
        let rise = (r.2 - 1.0) / (r.3 - 1.0);
        println!(
            "Mach {mach}: the Mach number's effect on c_f is {:+.2} % off the similarity solution's, the wall's temperature rise {:.1} % of its",
            100.0 * effect,
            100.0 * rise
        );
        assert!(effect.abs() < 0.003, "the Mach number's effect on c_f is {effect} off the similarity solution's");
        assert!((0.92..1.0).contains(&rise), "the wall's temperature rise is {rise} of the similarity solution's");
    }
}
