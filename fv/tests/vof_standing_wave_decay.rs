// SPDX-License-Identifier: AGPL-3.0-or-later
//! The viscous decay of a small standing wave on the interface of a viscous liquid and air in a
//! closed tank, with and without a scale-resolving turbulence model, against the exact decay rate
//! and frequency of the linear two-fluid problem (validation case `vof-standing-wave-viscous-decay`).
//!
//! **The exact answer.** A small wave e^{ikx + st} on the interface between two viscous fluids
//! (the liquid below, the gas above, both deep) has a complex growth rate s that is a root of a 4 × 4
//! determinant: a velocity potential and a vortical part in each fluid, continuity of the velocity,
//! of the shear stress and of the normal stress at the interface (Lamb, *Hydrodynamics*, 6th ed.,
//! 1932, §349 for a free surface; Chandrasekhar, *Hydrodynamic and Hydromagnetic Stability*, 1961,
//! §92 for two fluids; Prosperetti 1976, *Phys. Fluids* 19, 195 and 1981, *Phys. Fluids* 24, 1217
//! for the initial-value problem). The roots are found here by a complex secant iteration, and the
//! solver is checked against Lamb's closed form for a free surface and against the inviscid
//! two-fluid frequency before it is used.
//!
//! **The run.** The tank is as wide as one wavelength, closed with frictionless (slip) walls, which
//! the cosine mode satisfies exactly, so the wall layers of a no-slip tank do not enter. The wave
//! starts at rest with the amplitude a, a k = 0.1. The modal amplitude (the projection of the
//! column-integrated water volume on cos kx) is recorded at every step and a damped cosine
//! e^{−βt}(c₁ cos ωt + c₂ sin ωt) is fitted to it by least squares. β and ω are compared with
//! the exact ones. The same wave runs without a turbulence model (the baseline, which shows what the
//! discretisation costs) and with LES (WALE, Smagorinsky), SST-DES (DDES, IDDES), SST-SAS, the
//! interface damping, and SA-DES switched on: the flow is laminar (a Reynolds number of a few), so
//! the eddy viscosity must stay a small fraction of ν and the decay must stay that of the
//! baseline.
//!
//! **The viscous stress at the interface.** The baseline (the solver's default) takes the viscous force as
//! ∇·(μ ∇u) and leaves out ∇·(μ (∇u)ᵀ), which at the interface halves the normal viscous stress that
//! damps the wave: its decay rate is 37 % too low at 32 cells per wavelength. With `Settings::full_viscous_stress`
//! on (the case's `full_viscous_stress`, `fv/src/vof/inter/stress.rs`) the wave is run against the exact
//! values: −2.2 % in the decay rate and +0.17 % in the frequency at 32 cells (the quick test), −14.3 % and
//! −3.2 % at 64 (workstation), +31 % and +4.7 % at 16. The case stays *partial*: the error does not converge
//! from 16 to 64 cells: partly the solver's splitting of velocity and pressure, partly not understood; the agreement at 32 cells is helped by the
//! interface-capturing scheme's own damping (see the README of the case and `docs/models/free-surface-viscous-stress.md`).
#![allow(clippy::needless_range_loop)]

use fluidcraft_fv::turbulence::{des, les, Inflow, Model, WallTreatment};
use fluidcraft_fv::vof::inter::{Phases, Settings};
use fluidcraft_fv::vof::scale::ScaleSettings;
use fluidcraft_fv::vof::{FreeSurfaceBc, TwoPhase};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::BlockMesh;
use std::f64::consts::PI;
use std::ops::{Add, Div, Mul, Neg, Sub};

// ---------------------------------------------------------------------------------------------
// complex numbers and the dispersion relation
// ---------------------------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, PartialEq)]
struct C {
    re: f64,
    im: f64,
}

const I: C = C { re: 0.0, im: 1.0 };

impl C {
    fn new(re: f64, im: f64) -> C {
        C { re, im }
    }
    fn real(re: f64) -> C {
        C { re, im: 0.0 }
    }
    fn abs(self) -> f64 {
        self.re.hypot(self.im)
    }
    /// The principal square root (real part not negative).
    fn sqrt(self) -> C {
        let r = self.abs();
        let re = ((r + self.re) / 2.0).max(0.0).sqrt();
        let im = ((r - self.re) / 2.0).max(0.0).sqrt();
        C {
            re,
            im: if self.im < 0.0 { -im } else { im },
        }
    }
}

impl Add for C {
    type Output = C;
    fn add(self, o: C) -> C {
        C::new(self.re + o.re, self.im + o.im)
    }
}
impl Sub for C {
    type Output = C;
    fn sub(self, o: C) -> C {
        C::new(self.re - o.re, self.im - o.im)
    }
}
impl Mul for C {
    type Output = C;
    fn mul(self, o: C) -> C {
        C::new(self.re * o.re - self.im * o.im, self.re * o.im + self.im * o.re)
    }
}
impl Mul<f64> for C {
    type Output = C;
    fn mul(self, o: f64) -> C {
        C::new(self.re * o, self.im * o)
    }
}
impl Div for C {
    type Output = C;
    fn div(self, o: C) -> C {
        let d = o.re * o.re + o.im * o.im;
        C::new((self.re * o.re + self.im * o.im) / d, (self.im * o.re - self.re * o.im) / d)
    }
}
impl Neg for C {
    type Output = C;
    fn neg(self) -> C {
        C::new(-self.re, -self.im)
    }
}

/// The determinant of a 4 × 4 complex matrix (Gaussian elimination with partial pivoting).
fn det4(mut a: [[C; 4]; 4]) -> C {
    let mut det = C::real(1.0);
    for col in 0..4 {
        let piv = (col..4).max_by(|&i, &j| a[i][col].abs().partial_cmp(&a[j][col].abs()).unwrap()).unwrap();
        if a[piv][col].abs() == 0.0 {
            return C::real(0.0);
        }
        if piv != col {
            a.swap(piv, col);
            det = -det;
        }
        det = det * a[col][col];
        for row in col + 1..4 {
            let f = a[row][col] / a[col][col];
            let pivot_row = a[col];
            for (x, p) in a[row].iter_mut().zip(pivot_row.iter()).skip(col) {
                *x = *x - f * *p;
            }
        }
    }
    det
}

/// The two fluids of the problem (SI): the liquid below (1), the gas above (2), the wavenumber and
/// surface tension.
#[derive(Clone, Copy, Debug)]
struct Fluids {
    rho1: f64,
    mu1: f64,
    rho2: f64,
    mu2: f64,
    g: f64,
    k: f64,
    sigma: f64,
}

impl Fluids {
    /// The determinant whose roots in s are the growth rates of e^{ikx + st} (derived in the
    /// case's README; unknowns A₁, B₁, A₂, B₂ of the potentials φ₁ = A₁e^{kz},
    /// ψ₁ = B₁e^{m₁z} below and φ₂ = A₂e^{−kz}, ψ₂ = B₂e^{−m₂z} above, m_j² = k² + s ρ_j / μ_j).
    fn determinant(&self, s: C) -> C {
        let (k, r1, r2, m1, m2) = (self.k, self.rho1, self.rho2, self.mu1, self.mu2);
        let q1 = (C::real(k * k) + s * (r1 / m1)).sqrt();
        let q2 = (C::real(k * k) + s * (r2 / m2)).sqrt();
        let gk = (r1 - r2) * self.g + self.sigma * k * k;
        let ik = I * k;
        let rows = [
            // normal velocity continuous
            [C::real(k), -ik, C::real(k), ik],
            // tangential velocity continuous
            [ik, q1, -ik, q2],
            // shear stress continuous
            [
                I * (2.0 * m1 * k * k),
                (q1 * q1 + C::real(k * k)) * m1,
                I * (2.0 * m2 * k * k),
                -((q2 * q2 + C::real(k * k)) * m2),
            ],
            // normal stress continuous (the interface displacement is w/s)
            [
                C::real(gk * k) / s + s * r1 + C::real(2.0 * m1 * k * k),
                -(I * gk * k) / s - I * q1 * (2.0 * m1 * k),
                -(s * r2) - C::real(2.0 * m2 * k * k),
                -(I * q2 * (2.0 * m2 * k)),
            ],
        ];
        det4(rows)
    }

    /// The inviscid, deep-water frequency of the two-fluid wave, rad/s.
    fn omega_inviscid(&self) -> f64 {
        ((self.g * self.k * (self.rho1 - self.rho2) + self.sigma * self.k.powi(3)) / (self.rho1 + self.rho2)).sqrt()
    }
}

/// A root of `f` near `s0` by the secant iteration in the complex plane.
fn secant(f: impl Fn(C) -> C, s0: C) -> C {
    let (mut a, mut b) = (s0, s0 * (1.0 + 1e-3) + C::real(1e-3 * s0.abs()));
    let (mut fa, mut fb) = (f(a), f(b));
    for _ in 0..200 {
        if fb.abs() == 0.0 || (b - a).abs() <= 1e-14 * b.abs() {
            break;
        }
        let next = b - fb * (b - a) / (fb - fa);
        a = b;
        fa = fb;
        b = next;
        fb = f(b);
    }
    b
}

/// The root of the two-fluid determinant nearest `s0`.
fn root_from(f: &Fluids, s0: C) -> C {
    let s = secant(|s| f.determinant(s), s0);
    assert!(
        f.determinant(s).abs() < 1e-6 * f.determinant(s * 1.01).abs(),
        "the secant iteration did not settle: s = {s:?}"
    );
    s
}

/// The least damped gravity-wave root s = −β + iω (ω > 0) of the two-fluid problem, from the guess of the liquid's own
/// damping 2νk² and the inviscid frequency.
fn gravity_wave_root(f: &Fluids) -> C {
    root_from(f, C::new(-2.0 * f.mu1 / f.rho1 * f.k * f.k, f.omega_inviscid()))
}

/// Lamb's equation for a free surface (liquid of kinematic viscosity ν below, vacuum above):
/// (s + 2νk²)² + gk = 4ν²k³ √(k² + s/ν).
fn lamb(nu: f64, g: f64, k: f64, s: C) -> C {
    let t = s + C::real(2.0 * nu * k * k);
    t * t + C::real(g * k) - (C::real(k * k) + s * (1.0 / nu)).sqrt() * (4.0 * nu * nu * k.powi(3))
}

// ---------------------------------------------------------------------------------------------
// the case
// ---------------------------------------------------------------------------------------------

const G: f64 = 9.81;
const RHO1: f64 = 998.2;
const RHO2: f64 = 1.204;
const MU2: f64 = 1.813e-5;
/// The liquid's kinematic viscosity, m²/s (a silicone oil of 10 000 cSt): ε = νk²/ω₀ = 0.05.
const NU1: f64 = 0.01;
/// The wavelength, the width of the tank, m.
const LENGTH: f64 = 1.0;
/// Depth of the liquid and of the gas, m: more than half a wavelength each (the amplitude of a wave of length λ falls
/// as e^{−2πz/λ}, so at the floor 0.2 % for the gas and 2e-6 for the liquid).
const DEPTH1: f64 = 1.0;
const DEPTH2: f64 = 0.5;
/// The initial steepness a k.
const STEEPNESS: f64 = 0.1;

fn fluids() -> Fluids {
    Fluids {
        rho1: RHO1,
        mu1: RHO1 * NU1,
        rho2: RHO2,
        mu2: MU2,
        g: G,
        k: 2.0 * PI / LENGTH,
        sigma: 0.0,
    }
}

/// The exact decay rate β and frequency ω of the damped wave, 1/s and rad/s.
fn exact() -> (f64, f64) {
    let s = gravity_wave_root(&fluids());
    (-s.re, s.im)
}

/// A value of the case's reference.csv (the metric's row).
fn reference(metric: &str) -> f64 {
    let path = format!("{}/../validation/vof-standing-wave-viscous-decay/reference.csv", env!("CARGO_MANIFEST_DIR"));
    let text = std::fs::read_to_string(path).expect("the case's reference.csv");
    text.lines()
        .filter(|l| !l.starts_with('#') && !l.trim().is_empty())
        .skip(1)
        .find_map(|l| {
            let mut f = l.splitn(4, ',');
            let (_, m, v) = (f.next()?, f.next()?, f.next()?);
            (m == metric).then(|| v.parse().ok()).flatten()
        })
        .unwrap_or_else(|| panic!("no row {metric} in reference.csv"))
}

/// What a run records.
struct Run {
    /// Time and modal amplitude of the interface at each step.
    t: Vec<f64>,
    a: Vec<f64>,
    steps: usize,
    mass_error: f64,
    /// The largest mean and the largest cell value of ν_t/ν over the liquid cells, over the run (0 without a model).
    mean_nut: f64,
    max_nut: f64,
    /// The largest mean of ν_t/ν over the cells the interface cuts (0.01 < α < 0.99), over the run.
    interface_nut: f64,
    secs: f64,
}

/// Water, a viscous liquid in a tank of `n` cells per wavelength, `t_end` seconds, with `model` (and its settings) if given.
fn run(n: usize, model: Option<(Model, ScaleSettings)>, t_end: f64, max_dt: f64) -> Run {
    run_with(n, model, t_end, max_dt, &|_| {})
}

/// As [`run`], with the solver's settings changed by `tweak` (the default settings of a case otherwise).
fn run_with(n: usize, model: Option<(Model, ScaleSettings)>, t_end: f64, max_dt: f64, tweak: &dyn Fn(&mut Settings)) -> Run {
    let (nx, ny) = (n, ((DEPTH1 + DEPTH2) * n as f64 / LENGTH).round() as usize);
    let dx = LENGTH / n as f64;
    let mesh = BlockMesh::new_2d(nx, ny, [0.0, 0.0], [LENGTH, DEPTH1 + DEPTH2], dx)
        .side(0, "ends", fluidcraft_mesh::PatchKind::Wall)
        .side(1, "ends", fluidcraft_mesh::PatchKind::Wall)
        .side(2, "floor", fluidcraft_mesh::PatchKind::Wall)
        .side(3, "floor", fluidcraft_mesh::PatchKind::Wall)
        .build()
        .unwrap();
    let mut settings = Settings {
        phases: Phases {
            rho_water: RHO1,
            rho_air: RHO2,
            mu_water: RHO1 * NU1,
            mu_air: MU2,
        },
        gravity: [0.0, -G, 0.0],
        ..Default::default()
    };
    tweak(&mut settings);
    let mut s = TwoPhase::new(FvMesh::new(mesh), &[("ends", FreeSurfaceBc::Slip), ("floor", FreeSurfaceBc::Slip)], settings).unwrap();
    let k = 2.0 * PI / LENGTH;
    let amp = STEEPNESS / k;
    s.set_water(|x| x[1] < DEPTH1 + amp * (k * x[0]).cos());
    if let Some((m, sc)) = &model {
        // the free stream of the model: the wave's speed, a tiny intensity and eddy viscosity
        let speed = amp * fluids().omega_inviscid();
        s.enable_turbulence_with(*m, WallTreatment::AllYPlus, Inflow::from_intensity(speed, 0.01, 1e-3, NU1), &[], sc)
            .unwrap();
    }
    let cc = s.m.mesh.cell_centres().to_vec();
    let vol = s.m.mesh.cell_volumes().to_vec();
    let column: Vec<usize> = cc.iter().map(|c| ((c[0] / dx) as usize).min(nx - 1)).collect();
    let weight: Vec<f64> = (0..nx).map(|i| (k * (i as f64 + 0.5) * dx).cos()).collect();
    // the modal amplitude: (2/nx) Σ_i η_i cos(k x_i), η_i the column's water height above the still level
    let modal = |s: &TwoPhase| {
        let mut h = vec![0.0; nx];
        for c in 0..cc.len() {
            h[column[c]] += s.alpha.cells[c] * vol[c] / (dx * dx);
        }
        (0..nx).map(|i| (h[i] - DEPTH1) * weight[i]).sum::<f64>() * 2.0 / nx as f64
    };
    let (mut t, mut dt, mut steps) = (0.0, 1e-3_f64, 0usize);
    let (mut ts, mut aa) = (vec![0.0], vec![modal(&s)]);
    let (mut mean_nut, mut max_nut, mut interface_nut) = (0.0f64, 0.0f64, 0.0f64);
    let started = std::time::Instant::now();
    while t < t_end {
        dt = s.stable_dt(0.5, 0.25, (dt * 1.2).min(max_dt));
        s.step(dt);
        t += dt;
        steps += 1;
        ts.push(t);
        aa.push(modal(&s));
        if model.is_some() && steps % 5 == 0 {
            let nut = s.turbulence.as_ref().unwrap().nut();
            let liquid: Vec<usize> = (0..nut.len()).filter(|&c| s.alpha.cells[c] > 0.5).collect();
            mean_nut = mean_nut.max(liquid.iter().map(|&c| nut[c]).sum::<f64>() / liquid.len() as f64 / NU1);
            max_nut = max_nut.max(liquid.iter().map(|&c| nut[c]).fold(0.0, f64::max) / NU1);
            let cut: Vec<usize> = (0..nut.len()).filter(|&c| s.alpha.cells[c] > 0.01 && s.alpha.cells[c] < 0.99).collect();
            if !cut.is_empty() {
                interface_nut = interface_nut.max(cut.iter().map(|&c| nut[c]).sum::<f64>() / cut.len() as f64 / NU1);
            }
        }
    }
    for i in 0..2 {
        assert!(s.u[i].cells.iter().all(|v| v.is_finite()), "the velocity is not finite");
    }
    Run {
        t: ts,
        a: aa,
        steps,
        mass_error: s.mass_error(),
        mean_nut,
        max_nut,
        interface_nut,
        secs: started.elapsed().as_secs_f64(),
    }
}

// ---------------------------------------------------------------------------------------------
// the fit of a damped cosine
// ---------------------------------------------------------------------------------------------

/// For a given β and ω: the linear least squares for c₁, c₂ of e^{−βt}(c₁ cos ωt + c₂ sin ωt) over the samples at or after
/// `from`, and the sum of the squared residuals.
fn linear_fit(t: &[f64], a: &[f64], from: f64, beta: f64, omega: f64) -> ([f64; 2], f64) {
    let (mut s11, mut s12, mut s22, mut b1, mut b2) = (0.0, 0.0, 0.0, 0.0, 0.0);
    for (&ti, &ai) in t.iter().zip(a).filter(|(&ti, _)| ti >= from) {
        let e = (-beta * ti).exp();
        let (c, s) = ((omega * ti).cos() * e, (omega * ti).sin() * e);
        s11 += c * c;
        s12 += c * s;
        s22 += s * s;
        b1 += c * ai;
        b2 += s * ai;
    }
    let det = s11 * s22 - s12 * s12;
    let c = [(b1 * s22 - b2 * s12) / det, (s11 * b2 - s12 * b1) / det];
    let mut r = 0.0;
    for (&ti, &ai) in t.iter().zip(a).filter(|(&ti, _)| ti >= from) {
        let e = (-beta * ti).exp();
        let m = e * (c[0] * (omega * ti).cos() + c[1] * (omega * ti).sin());
        r += (ai - m).powi(2);
    }
    (c, r)
}

/// The decay rate and angular frequency of the damped cosine that fits the samples at or after `from` best, and the r.m.s.
/// residual over the initial amplitude, by Nelder and Mead's simplex in (β, ω) starting at the guess.
fn fit(t: &[f64], a: &[f64], from: f64, guess: (f64, f64)) -> (f64, f64, f64) {
    let f = |p: [f64; 2]| linear_fit(t, a, from, p[0], p[1]).1;
    let mut x = [[guess.0, guess.1], [guess.0 * 1.1, guess.1], [guess.0, guess.1 * 1.01]];
    let mut v = [f(x[0]), f(x[1]), f(x[2])];
    for _ in 0..400 {
        let mut idx = [0, 1, 2];
        idx.sort_by(|&i, &j| v[i].partial_cmp(&v[j]).unwrap());
        let (b, m, w) = (idx[0], idx[1], idx[2]);
        if (v[w] - v[b]).abs() <= 1e-16 * v[b].abs().max(1e-300) && (x[w][0] - x[b][0]).abs() < 1e-10 && (x[w][1] - x[b][1]).abs() < 1e-10 {
            break;
        }
        let c = [(x[b][0] + x[m][0]) / 2.0, (x[b][1] + x[m][1]) / 2.0];
        let refl = [2.0 * c[0] - x[w][0], 2.0 * c[1] - x[w][1]];
        let fr = f(refl);
        if fr < v[b] {
            let exp = [3.0 * c[0] - 2.0 * x[w][0], 3.0 * c[1] - 2.0 * x[w][1]];
            let fe = f(exp);
            if fe < fr {
                (x[w], v[w]) = (exp, fe);
            } else {
                (x[w], v[w]) = (refl, fr);
            }
        } else if fr < v[m] {
            (x[w], v[w]) = (refl, fr);
        } else {
            let con = [(c[0] + x[w][0]) / 2.0, (c[1] + x[w][1]) / 2.0];
            let fc = f(con);
            if fc < v[w] {
                (x[w], v[w]) = (con, fc);
            } else {
                for i in [m, w] {
                    x[i] = [(x[i][0] + x[b][0]) / 2.0, (x[i][1] + x[b][1]) / 2.0];
                    v[i] = f(x[i]);
                }
            }
        }
    }
    let best = (0..3).min_by(|&i, &j| v[i].partial_cmp(&v[j]).unwrap()).unwrap();
    let n = t.iter().filter(|&&ti| ti >= from).count() as f64;
    (x[best][0], x[best][1], (v[best] / n).sqrt() / a[0].abs())
}

/// The period between the up-crossings of zero by the first zero crossings after t₀ (a fit-free
/// estimate of 2π/ω: the exponential does not move the zeros of the cosine).
fn crossing_period(t: &[f64], a: &[f64]) -> f64 {
    let mut ups = vec![];
    for i in 1..t.len() {
        if a[i - 1] < 0.0 && a[i] >= 0.0 {
            ups.push(t[i - 1] + (t[i] - t[i - 1]) * (-a[i - 1]) / (a[i] - a[i - 1]));
        }
    }
    if ups.len() < 2 {
        return f64::NAN;
    }
    (ups[ups.len() - 1] - ups[0]) / (ups.len() - 1) as f64
}

// ---------------------------------------------------------------------------------------------
// tests
// ---------------------------------------------------------------------------------------------

#[test]
fn the_dispersion_relation_reproduces_lambs_free_surface_and_the_inviscid_waves() {
    // 1. Lamb's closed form for a free surface (the gas of density and viscosity 1e-12 of the liquid's)
    let f = Fluids {
        rho2: 1e-12 * RHO1,
        mu2: 1e-12 * RHO1 * NU1,
        ..fluids()
    };
    let s4 = gravity_wave_root(&f);
    let s2 = secant(|s| lamb(NU1, G, f.k, s), C::new(-2.0 * NU1 * f.k * f.k, (G * f.k).sqrt()));
    println!(
        "free surface, nu {NU1}: 4x4 determinant s = {:.9} + {:.9} i, Lamb's equation s = {:.9} + {:.9} i",
        s4.re, s4.im, s2.re, s2.im
    );
    assert!((s4 - s2).abs() < 1e-7 * s2.abs(), "{s4:?} against {s2:?}");
    // 2. the inviscid two-fluid wave: ω² = g k (ρ₁ − ρ₂) / (ρ₁ + ρ₂), and capillary-gravity waves
    for (nu, sigma) in [(1e-9, 0.0), (1e-9, 0.072)] {
        let f = Fluids {
            mu1: RHO1 * nu,
            mu2: 1e-9 * MU2,
            sigma,
            ..fluids()
        };
        let s = gravity_wave_root(&f);
        let w = f.omega_inviscid();
        println!("inviscid limit (sigma {sigma}): s = {:.3e} + {:.9} i, ω {w:.9}", s.re, s.im);
        assert!((s.im / w - 1.0).abs() < 1e-6 && s.re.abs() < 1e-6 * w, "{s:?} against {w}");
    }
    // 3. the gas above: its viscous layer takes the tangential velocity of the interface (U) to that of the gas's own
    // potential flow, which is −U (e^{−kz} against e^{kz}), a jump of 2U, so the decay of a wave in a thin-layer liquid
    // exceeds Lamb's free-surface value by 4 β_gas, β_gas = ρ₂ ω² √(2ν₂ω) / (4 ρ₁ g) (the Stokes layer's dissipation ¼ρ U² √(2νω)
    // over twice the wave's energy ¼ρ₁ g a²), to a few per cent at ε = 5e-5
    let nu = 1e-5;
    let f = Fluids { mu1: RHO1 * nu, ..fluids() };
    let s = gravity_wave_root(&f);
    let free = secant(|s| lamb(nu, G, f.k, s), C::new(-2.0 * nu * f.k * f.k, (G * f.k).sqrt()));
    let w = f.omega_inviscid();
    let gas = 4.0 * RHO2 * w * w * (2.0 * (MU2 / RHO2) * w).sqrt() / (4.0 * RHO1 * G);
    println!(
        "thin layers (nu {nu}): decay {:.6e}, free surface {:.6e}, difference {:.4e}, 4 beta_gas {gas:.4e}",
        -s.re,
        -free.re,
        free.re - s.re
    );
    assert!(((free.re - s.re) / gas - 1.0).abs() < 0.12, "{s:?} {free:?} {gas}");
    // 4. the mirror image: fluids swapped and gravity reversed (the heavy fluid above, pulled up) is the same problem
    let f = fluids();
    let s = gravity_wave_root(&f);
    let swapped = Fluids {
        rho1: f.rho2,
        mu1: f.mu2,
        rho2: f.rho1,
        mu2: f.mu1,
        g: -f.g,
        ..f
    };
    let t = root_from(&swapped, s);
    println!("mirror symmetry: s = {:.9} + {:.9} i and {:.9} + {:.9} i", s.re, s.im, t.re, t.im);
    assert!((s - t).abs() < 1e-9 * s.abs(), "{s:?} {t:?}");
    // 5. the case's numbers
    let (beta, omega) = exact();
    let w0 = fluids().omega_inviscid();
    println!(
        "the case (nu {NU1}, k {:.6}): decay rate {beta:.8} 1/s, angular frequency {omega:.8} rad/s (inviscid {w0:.8}), period {:.8} s, ε = νk²/ω₀ = {:.4}",
        fluids().k,
        2.0 * PI / omega,
        NU1 * fluids().k.powi(2) / w0
    );
    assert!(beta > 0.0 && omega > 0.0 && omega < w0);
    // the numbers of reference.csv are these (to the digits written there)
    for (metric, value) in [
        ("exact_decay_rate_1_per_s", beta),
        ("exact_angular_frequency_rad_per_s", omega),
        ("exact_period_s", 2.0 * PI / omega),
        ("inviscid_angular_frequency_rad_per_s", w0),
        ("epsilon_nu_k2_over_omega0", NU1 * fluids().k.powi(2) / w0),
    ] {
        let r = reference(metric);
        assert!((value / r - 1.0).abs() < 1e-6, "{metric}: {value} against reference.csv {r}");
    }
    let free = secant(|s| lamb(NU1, G, fluids().k, s), C::new(-2.0 * NU1 * fluids().k.powi(2), (G * fluids().k).sqrt()));
    assert!((-free.re / reference("free_surface_decay_rate_1_per_s") - 1.0).abs() < 1e-6 && (free.im / reference("free_surface_angular_frequency_rad_per_s") - 1.0).abs() < 1e-6);
}

#[test]
fn the_damped_cosine_fit_recovers_what_it_is_given() {
    let (beta, omega) = (0.79, 7.8);
    let t: Vec<f64> = (0..800).map(|i| i as f64 * 0.005).collect();
    let a: Vec<f64> = t.iter().map(|t| 0.0159 * (-beta * t).exp() * (omega * t + 0.1).cos()).collect();
    let (b, w, res) = fit(&t, &a, 0.0, (0.5, 7.5));
    assert!((b / beta - 1.0).abs() < 1e-6 && (w / omega - 1.0).abs() < 1e-6 && res < 1e-9, "{b} {w} {res}");
    assert!((crossing_period(&t, &a) / (2.0 * PI / omega) - 1.0).abs() < 1e-4);
}

/// What a run gives against the exact answer: the fitted decay rate and angular frequency, their errors, the r.m.s. residual of the fit over the
/// initial amplitude and the period from the zero crossings.
struct Fit {
    beta: f64,
    omega: f64,
    beta_error: f64,
    omega_error: f64,
    residual: f64,
}

/// The seconds a run lasts: about 4.5 periods, over which the amplitude falls to 5 % of its start.
const T_END: f64 = 3.7;

fn analyse(label: &str, r: &Run) -> Fit {
    let (beta, omega) = exact();
    let (b, w, res) = fit(&r.t, &r.a, 0.0, (beta, omega));
    let (b2, w2, _) = fit(&r.t, &r.a, 0.75, (beta, omega));
    let f = Fit {
        beta: b,
        omega: w,
        beta_error: b / beta - 1.0,
        omega_error: w / omega - 1.0,
        residual: res,
    };
    println!(
        "{label}: {} steps, {:.1} s; decay rate {b:.5} 1/s ({:+.2} %), ω {w:.5} rad/s ({:+.3} %), period from zero crossings {:.5} s (exact {:.5}); fit residual {:.2e} of a0; from t = 0.75 s: β {:+.2} %, ω {:+.3} %; \
         ν_t/ν: largest mean over the liquid {:.2e}, largest cell {:.2e}, largest mean over the interface cells {:.2e}; water volume error {:.1e}; final amplitude {:.2e} of the start",
        r.steps,
        r.secs,
        100.0 * f.beta_error,
        100.0 * f.omega_error,
        crossing_period(&r.t, &r.a),
        2.0 * PI / omega,
        res,
        100.0 * (b2 / beta - 1.0),
        100.0 * (w2 / omega - 1.0),
        r.mean_nut,
        r.max_nut,
        r.interface_nut,
        r.mass_error,
        r.a.last().unwrap() / r.a[0]
    );
    f
}

/// The baseline at three resolutions (a diagnostic: not asserted).
#[test]
#[ignore = "diagnostic, about 2 minutes"]
fn the_baseline_at_three_resolutions() {
    for n in [16, 32, 64] {
        let r = run(n, None, T_END, 0.005);
        analyse(&format!("no model, {n} cells per wavelength"), &r);
    }
}

// ---------------------------------------------------------------------------------------------
// the full viscous stress at the interface
// ---------------------------------------------------------------------------------------------

/// The option of the case, `Settings::full_viscous_stress`: the transposed part ∇·(μ (∇u)ᵀ) of the viscous stress at the interface.
fn with_full_stress(s: &mut Settings) {
    s.full_viscous_stress = true;
}

/// The same with the coupling of velocity and pressure converged inside each step (the momentum predictor and three outer
/// iterations), which the default PISO is not in a viscous liquid on a fine mesh (ν Δt/h² = 0.2 at 64 cells per wavelength and 5 ms).
fn with_full_stress_converged(s: &mut Settings) {
    s.full_viscous_stress = true;
    s.momentum_predictor = true;
    s.outer_iterations = 3;
}

/// Decay rate of the wave on 32 cells per wavelength, over the exact one: measured −2.2 % (the default off: −36.6 %).
const TOL_STRESS_DECAY_32: f64 = 0.05;
/// Angular frequency on 32 cells per wavelength, over the exact one: measured +0.17 % (off: +1.0 %).
const TOL_STRESS_FREQUENCY_32: f64 = 0.01;
/// Decay rate on 64 cells per wavelength with the default coupling: measured −14.3 % (−9.2 % with the coupling converged; off: −47.1 %).
/// The remaining error is partly the solver's (the splitting of velocity and pressure is not converged at ν Δt/h² = 0.2: −9.2 % converged, −9.9 % with
/// the time step halved too) and partly not understood: the interface-capturing scheme damps a wave of this steepness by about 14 % of the viscous
/// rate, so the stress alone would be about 23 % short (see the README of the case).
const TOL_STRESS_DECAY_64: f64 = 0.20;
/// Angular frequency on 64 cells per wavelength with the default coupling: measured −3.2 % (−0.10 % converged; off: −2.5 %).
const TOL_STRESS_FREQUENCY_64: f64 = 0.05;

/// The wave with the full viscous stress at the interface at three resolutions, the default coupling and the converged one, against the
/// baseline of [`the_baseline_at_three_resolutions`] (a diagnostic: not asserted).
///
/// `STANDING_WAVE_CELLS=16,32` picks the resolutions (default 16, 32, 64); `STANDING_WAVE_COUPLING=default` or `converged` picks one of the two
/// couplings (default both); `STANDING_WAVE_DT_MS=2.5` picks the largest time step in milliseconds (default 5).
#[test]
#[ignore = "diagnostic, about 15 minutes"]
fn the_full_viscous_stress_at_three_resolutions() {
    let cells: Vec<usize> = std::env::var("STANDING_WAVE_CELLS").map_or(vec![16, 32, 64], |v| v.split(',').map(|x| x.trim().parse().expect("a number of cells")).collect());
    let coupling = std::env::var("STANDING_WAVE_COUPLING").unwrap_or_default();
    let dt = std::env::var("STANDING_WAVE_DT_MS").map_or(0.005, |v| 1e-3 * v.trim().parse::<f64>().expect("a time step in milliseconds"));
    for n in cells {
        if coupling != "converged" {
            let r = run_with(n, None, T_END, dt, &with_full_stress);
            analyse(&format!("full viscous stress, {n} cells per wavelength"), &r);
        }
        if coupling != "default" {
            let r = run_with(n, None, T_END, dt, &with_full_stress_converged);
            analyse(&format!("full viscous stress, converged coupling, {n} cells per wavelength"), &r);
        }
    }
}

/// The quick run: with the full viscous stress at the interface the wave on 32 cells per wavelength decays at the exact rate and frequency to
/// within a few per cent (without it: 37 % too slowly), the interface keeps its volume and the fit of the damped cosine is as good as the baseline's.
#[test]
fn the_full_viscous_stress_gives_the_viscous_decay_of_the_wave_at_32_cells() {
    let r = run_with(32, None, T_END, 0.005, &with_full_stress);
    let f = analyse("full viscous stress, 32 cells per wavelength", &r);
    assert!(r.mass_error.abs() < 1e-10, "water volume error {}", r.mass_error);
    assert!(f.residual < TOL_FIT_RESIDUAL, "the damped cosine fits to {:.2e} of the initial amplitude only", f.residual);
    assert!(f.beta_error.abs() < TOL_STRESS_DECAY_32, "the decay rate is off by {:+.2} %", 100.0 * f.beta_error);
    assert!(f.omega_error.abs() < TOL_STRESS_FREQUENCY_32, "the frequency is off by {:+.3} %", 100.0 * f.omega_error);
}

/// The full run for a workstation: 64 cells per wavelength with the full viscous stress (about 5 minutes on 4 cores).
///
/// `cargo test --release -p fluidcraft-fv --test vof_standing_wave_decay full_viscous_stress_64 -- --ignored --nocapture`
#[test]
#[ignore = "workstation run: 64 cells per wavelength, about 5 minutes"]
fn full_viscous_stress_64_cells_per_wavelength() {
    let r = run_with(64, None, T_END, 0.005, &with_full_stress);
    let f = analyse("full viscous stress, 64 cells per wavelength", &r);
    assert!(r.mass_error.abs() < 1e-10, "water volume error {}", r.mass_error);
    assert!(f.beta_error.abs() < TOL_STRESS_DECAY_64, "the decay rate is off by {:+.2} %", 100.0 * f.beta_error);
    assert!(f.omega_error.abs() < TOL_STRESS_FREQUENCY_64, "the frequency is off by {:+.3} %", 100.0 * f.omega_error);
}

/// Where the viscosity is uniform the term is zero: with one viscosity for both fluids a run with the option on is the run without it, step for
/// step, to the round-off of the mixture's α μ + (1 − α) μ (which is not exactly μ).
#[test]
fn the_full_viscous_stress_is_zero_where_the_viscosity_is_uniform() {
    let same = |s: &mut Settings| {
        s.phases.mu_air = s.phases.mu_water;
    };
    let off = run_with(16, None, 0.2, 0.005, &same);
    let on = run_with(16, None, 0.2, 0.005, &|s: &mut Settings| {
        same(s);
        with_full_stress(s);
    });
    assert_eq!(off.t, on.t);
    let worst = off.a.iter().zip(&on.a).map(|(x, y)| (x - y).abs()).fold(0.0, f64::max);
    assert!(worst < 1e-12 * off.a[0].abs(), "the modal amplitude differs by {worst:.2e} with the option on and one viscosity");
}

/// The convective time scale of the hybrid convection of DES, 1 / (k a ω): the length λ/2π over the speed of the wave.
fn scale_settings(damping: Option<f64>) -> ScaleSettings {
    let speed = STEEPNESS / fluids().k * fluids().omega_inviscid();
    ScaleSettings {
        time_scale: Some(1.0 / (fluids().k * speed)),
        damping_factor: damping,
        ..Default::default()
    }
}

fn variants() -> Vec<(&'static str, Option<(Model, ScaleSettings)>)> {
    vec![
        ("no model", None),
        ("LES, WALE", Some((Model::Les(les::Subgrid::Wale), scale_settings(None)))),
        ("LES, Smagorinsky", Some((Model::Les(les::Subgrid::Smagorinsky), scale_settings(None)))),
        ("SST-DDES", Some((Model::SstDes(des::Variant::Ddes), scale_settings(None)))),
        ("SST-IDDES", Some((Model::SstDes(des::Variant::Iddes), scale_settings(None)))),
        ("SST-SAS", Some((Model::SstSas, scale_settings(None)))),
        ("SST-DDES, interface damping B = 10", Some((Model::SstDes(des::Variant::Ddes), scale_settings(Some(10.0))))),
        ("SA-DDES", Some((Model::SaDes(des::Variant::Ddes), scale_settings(None)))),
    ]
}

/// The bounds of the runs with a model (`tolerances.toml` has the reasons). The flow is laminar (Reynolds number of a few), so a model
/// must not change what the baseline does.
/// Decay rate over the baseline's: measured at most 0.04 % (32 cells per wavelength).
const TOL_COUPLING_DECAY: f64 = 0.01;
/// Frequency over the baseline's: measured at most 0.001 %.
const TOL_COUPLING_FREQUENCY: f64 = 0.002;
/// Mean of ν_t/ν over the liquid, over the run: measured at most 1.0e-3 (the free-stream value the k-ω models start from).
const TOL_NUT_MEAN: f64 = 0.01;
/// Largest cell value of ν_t/ν: measured at most 1.6e-3.
const TOL_NUT_CELL: f64 = 0.05;
/// ν_t at the interface with the damping on, over without it: measured 3e-5.
const TOL_DAMPING: f64 = 0.01;
/// R.m.s. residual of the damped-cosine fit over the initial amplitude (the wave is a damped cosine): measured 3e-3 at 32 cells per wavelength, 1e-3 at 64.
const TOL_FIT_RESIDUAL: f64 = 0.02;

fn run_all_models(n: usize) {
    let mut base: Option<Fit> = None;
    let mut interface: Vec<(&str, f64)> = vec![];
    println!("exact: decay rate {:.6} 1/s, angular frequency {:.6} rad/s", exact().0, exact().1);
    for (label, model) in variants() {
        let r = run(n, model, T_END, 0.005);
        let f = analyse(label, &r);
        assert!(r.mass_error.abs() < 1e-10, "{label}: water volume error {}", r.mass_error);
        assert!(
            f.residual < TOL_FIT_RESIDUAL,
            "{label}: the damped cosine fits to {:.2e} of the initial amplitude only",
            f.residual
        );
        assert!(
            r.mean_nut < TOL_NUT_MEAN && r.max_nut < TOL_NUT_CELL,
            "{label}: ν_t/ν reaches {:.2e} (mean) and {:.2e} (cell)",
            r.mean_nut,
            r.max_nut
        );
        interface.push((label, r.interface_nut));
        match &base {
            None => base = Some(f),
            Some(b) => {
                println!(
                    "    against the baseline: decay rate {:+.3} %, frequency {:+.4} %",
                    100.0 * (f.beta / b.beta - 1.0),
                    100.0 * (f.omega / b.omega - 1.0)
                );
                assert!(
                    (f.beta / b.beta - 1.0).abs() < TOL_COUPLING_DECAY,
                    "{label}: the decay rate moved by {:+.3} % from the baseline's",
                    100.0 * (f.beta / b.beta - 1.0)
                );
                assert!(
                    (f.omega / b.omega - 1.0).abs() < TOL_COUPLING_FREQUENCY,
                    "{label}: the frequency moved by {:+.4} % from the baseline's",
                    100.0 * (f.omega / b.omega - 1.0)
                );
            }
        }
    }
    // the damping of Egorov's source takes the eddy viscosity out of the cells the interface cuts
    let at = |name: &str| interface.iter().find(|(l, _)| *l == name).map(|(_, v)| *v).unwrap();
    let (plain, damped) = (at("SST-DDES"), at("SST-DDES, interface damping B = 10"));
    println!("ν_t/ν in the interface cells: {plain:.2e} without the damping, {damped:.2e} with it");
    assert!(plain > 0.0 && damped < TOL_DAMPING * plain, "{damped} against {plain}");
}

/// The quick run: every model on the same wave, 32 cells per wavelength, against the baseline (and, printed, the exact answer).
#[test]
fn every_scale_resolving_model_leaves_the_laminar_decay_of_the_baseline_alone() {
    run_all_models(32);
}

/// The full run for a workstation: 64 cells per wavelength, the same models and bounds (about 15 minutes on 4 cores).
///
/// `cargo test --release -p fluidcraft-fv --test vof_standing_wave_decay full_64 -- --ignored --nocapture`
#[test]
#[ignore = "workstation run: 64 cells per wavelength, about 15 minutes"]
fn full_64_cells_per_wavelength_every_scale_resolving_model_leaves_the_laminar_decay_alone() {
    run_all_models(64);
}
