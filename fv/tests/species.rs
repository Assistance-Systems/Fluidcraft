// SPDX-License-Identifier: AGPL-3.0-or-later
//! Species transport and variable density at low Mach number.
//!
//! * the constant-density path is unchanged, bit for bit (a fingerprint of the fields after a
//!   few steady and transient iterations with heat, Boussinesq buoyancy, a passive scalar and a
//!   turbulence model, taken before the variable-density code went in);
//! * helium and air mixing in a closed tube follow the exact erf solution in mole fractions,
//!   with the mass-average velocity that the changing density drives;
//! * mass and helium are conserved with variable density: what flows in minus what flows out
//!   is what the domain gains, step by step;
//! * a small helium plume stays between 0 and 1 in mass fraction and rises;
//! * a column of CO2 slumps and runs along the floor as a gravity current;
//! * gases through the case contract: a hydrogen leak through an inlet with a mass flow (steady
//!   and transient), and a release zone that puts in its mass and restarts exactly.

mod golden;

use fluidcraft_case::species::{ideal_gas_density, library_gas, mole_fractions, GasProperties};
use fluidcraft_fv::density::{Gas, Law, Temperature, VariableDensity, ViscosityLaw};
use fluidcraft_fv::ops::TimeScheme;
use fluidcraft_fv::scalar::{Buoyancy, BuoyancyTerm, ScalarBc, ScalarSpec};
use fluidcraft_fv::simple::{FlowBc, Settings, Simple};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::PatchKind;

/// A 2D channel 0 ≤ x ≤ 2, 0 ≤ y ≤ 0.5 with an inlet at x = 0, an outlet at x = 2 and walls
/// below and above.
fn channel(nx: usize, ny: usize, u: f64, nu: f64) -> Simple {
    let mesh = BlockMesh::new_2d(nx, ny, [0.0, 0.0], [2.0, 0.5], 0.1)
        .side(0, "inlet", PatchKind::Patch)
        .side(1, "outlet", PatchKind::Patch)
        .side(2, "bottom", PatchKind::Wall)
        .side(3, "top", PatchKind::Wall)
        .build()
        .unwrap();
    let bcs = [
        ("inlet", FlowBc::inlet(move |x| [u * 4.0 * x[1] * (0.5 - x[1]) / 0.25 + 0.1 * u, 0.0, 0.0])),
        ("outlet", FlowBc::Outlet(0.0)),
        ("bottom", FlowBc::Wall([0.0; 3])),
        ("top", FlowBc::Wall([0.0; 3])),
    ];
    let mut s = Simple::new(FvMesh::new(mesh), &bcs, Settings { nu, alpha_u: 0.7, ..Default::default() }).unwrap();
    s.set_velocity(|_| [u, 0.0, 0.0]);
    s
}

/// FNV-1a over the bits of every cell value, face flux and boundary value of the flow and the
/// scalars: any change in the last bit changes it.
fn fingerprint(s: &Simple) -> u64 {
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    let mut eat = |v: &[f64]| {
        for x in v {
            for b in x.to_bits().to_le_bytes() {
                h ^= b as u64;
                h = h.wrapping_mul(0x0000_0100_0000_01b3);
            }
        }
    };
    for c in &s.u {
        eat(&c.cells);
        eat(&c.boundary);
    }
    eat(&s.p.cells);
    eat(&s.p.boundary);
    eat(&s.flux);
    for t in &s.scalars {
        eat(&t.field.cells);
        eat(&t.field.boundary);
    }
    if let Some(t) = &s.turbulence {
        eat(t.nut());
    }
    h
}

/// Heat from the bottom wall with Boussinesq buoyancy, and a tracer from the inlet.
fn heated(s: &mut Simple) {
    let nu = s.settings.nu;
    let t = s.add_scalar(ScalarSpec::temperature(nu, 0.71, 0.0).bc("bottom", ScalarBc::Value(1.0)).bc("top", ScalarBc::Flux(0.0)).bc("inlet", ScalarBc::Value(0.0))).unwrap();
    s.add_scalar(ScalarSpec::passive("tracer", 2e-3, 0.0).bc("inlet", ScalarBc::Profile(std::sync::Arc::new(|x| x[1] * 2.0)))).unwrap();
    s.set_buoyancy(Buoyancy { gravity: [0.0, -9.81, 0.0], terms: vec![BuoyancyTerm { scalar: t, beta: 0.01, reference: 0.0 }] }).unwrap();
}

/// The fingerprints of today's constant-density path: steady laminar with heat, transient
/// laminar with heat (BDF2), and steady k-ω SST.
fn constant_density_fingerprints() -> [u64; 3] {
    let mut a = channel(16, 8, 0.2, 2e-3);
    heated(&mut a);
    a.scalar_relax = 0.9;
    for _ in 0..15 {
        a.iterate();
    }
    let mut b = channel(16, 8, 0.2, 2e-3);
    heated(&mut b);
    b.start_transient(0.05, fluidcraft_fv::ops::TimeScheme::Bdf2);
    for _ in 0..3 {
        b.step(4, 1e-8);
    }
    let mut c = channel(16, 8, 1.0, 1e-4);
    c.enable_sst(1e-4, 1.0);
    heated(&mut c);
    for _ in 0..10 {
        c.iterate();
    }
    [fingerprint(&a), fingerprint(&b), fingerprint(&c)]
}

/// The fingerprints of the code before variable density went in (computed with it, on the
/// reference machine's floating point, see `golden/mod.rs`; the linear solvers reduce in fixed
/// chunks, so they do not depend on the thread count), except the third, the k-ω SST run: SST
/// takes the cell mean of its ω sources next to walls since 2026-12-19, so it was taken again then
/// (it was 4053424130721984935). All three were taken again on 2026-12-24, when the temperature, the
/// gas shares and the other scalars were kept between what is round them (`ops::transport_bounded`):
/// they were 3625333771318689590, 7101580702390367102 and 6620717646235311423.
/// All three were taken again on 2026-12-25 (they were 1476453530241456058, 11031626750397356548 and
/// 14004978269496199458). The second, in time, when the face fluxes took in what the iterations of a
/// step hold back, and kept what they have over the interpolated velocity for a time that goes by
/// the flow and not by the step: its speeds moved by up to 3 %. In the other two every field is the
/// same within 2·10⁻¹⁴ of itself.
/// All three were taken again on 2027-01-01 (they were 13048861301014496636, 3727036287278185261 and
/// 11296706659029391538), when the pressure on a wall came to count what the fluid beside it does, a
/// steady run came to be held back by a time step of its own, and the turbulent stress got its
/// transposed half. Only the speed across the channel moved by more than 5 % of its largest value: by
/// up to 0.009 m/s in the first, 0.004 in the second and 0.03 in the third, where the largest is
/// 0.014 m/s now and was 0.030, of 0.2, 0.2 and 1 m/s along it. After sixty times as many steps the
/// three differ by as much.
const BEFORE: [u64; 3] = [1179702866685885672, 11929772784869682514, 17169245561953227175];

#[test]
fn constant_density_path_is_unchanged_bit_for_bit() {
    let now = constant_density_fingerprints();
    println!("fingerprints: {:#018x} {:#018x} {:#018x}", now[0], now[1], now[2]);
    golden::check("the constant-density results", now, BEFORE, constant_density_fingerprints);
}

const P0: f64 = 101_325.0;
const T0: f64 = 293.15;

fn gas(id: &str) -> GasProperties {
    library_gas(id).unwrap().properties
}

/// Helium (mass fraction in scalar `he`) in air at 101 325 Pa and 293.15 K, with the density of
/// air as the reference.
fn helium_in_air(s: &mut Simple, he: usize, gravity: Option<[f64; 3]>) {
    let law =
        Law::IdealGas { pressure: P0, temperature: Temperature::Constant(T0), gases: vec![Gas { scalar: Some(he), props: gas("he") }, Gas { scalar: None, props: gas("air") }] };
    let rho_air = ideal_gas_density(P0, gas("air").molar_mass, T0);
    let d = VariableDensity::new(&s.m, law, ViscosityLaw::Wilke, rho_air, gravity);
    s.enable_variable_density(d).unwrap();
}

/// erfc by Abramowitz & Stegun (1964), eq. 7.1.26: |error| < 1.5e-7.
fn erfc(x: f64) -> f64 {
    let z = x.abs();
    let t = 1.0 / (1.0 + 0.327_591_1 * z);
    let e = t * (0.254_829_592 + t * (-0.284_496_736 + t * (1.421_413_741 + t * (-1.453_152_027 + t * 1.061_405_429)))) * (-z * z).exp();
    if x >= 0.0 {
        e
    } else {
        2.0 - e
    }
}

/// A closed tube 0 ≤ x ≤ 1 of `n` cells: walls at both ends, slip above and below (one cell
/// high, so the flow is one-dimensional).
fn tube(n: usize) -> Simple {
    let mesh = BlockMesh::new_2d(n, 1, [0.0, 0.0], [1.0, 0.01], 0.01)
        .side(0, "left", PatchKind::Wall)
        .side(1, "right", PatchKind::Wall)
        .side(2, "bottom", PatchKind::Symmetry)
        .side(3, "top", PatchKind::Symmetry)
        .build()
        .unwrap();
    let bcs = [("left", FlowBc::Wall([0.0; 3])), ("right", FlowBc::Wall([0.0; 3])), ("bottom", FlowBc::Symmetry), ("top", FlowBc::Symmetry)];
    Simple::new(FvMesh::new(mesh), &bcs, Settings { nu: 1e-5, alpha_u: 0.9, ..Default::default() }).unwrap()
}

/// Helium (x < 0.5) and air (x > 0.5) in a closed tube mix by diffusion. At fixed pressure and
/// temperature the molar concentration c = p/(R T) is the same everywhere, so the molar-average
/// velocity is zero and the mole fraction obeys ∂X/∂t = D ∂²X/∂x² exactly: X = ½ erfc((x − ½) /
/// (2 √(D t))) (Bird, Stewart & Lightfoot, *Transport Phenomena*, 2nd ed., 2002, §17.7 and
/// §19.1). The solver works in mass fractions with the mass-average velocity, which is not
/// zero: v = −D (M_He − M_air)/M ∂X/∂x, the flow that carries the density change as the gases
/// mix. Both must come out.
#[test]
fn helium_air_interdiffusion_follows_the_erf_solution() {
    let d = 1e-3;
    let (t0, dt, steps) = (0.5, 0.02, 100);
    let (m_he, m_air) = (gas("he").molar_mass, gas("air").molar_mass);
    let exact = |x: f64, t: f64| 0.5 * erfc((x - 0.5) / (2.0 * (d * t).sqrt()));
    let slope = |x: f64, t: f64| -(-(x - 0.5).powi(2) / (4.0 * d * t)).exp() / (2.0 * (std::f64::consts::PI * d * t).sqrt());
    let mut s = tube(200);
    let he = s.add_scalar(ScalarSpec::passive("He", d, 0.0)).unwrap();
    // start from the exact solution at t0, in mass fractions
    s.set_scalar(he, |x| {
        let xh = exact(x[0], t0);
        xh * m_he / (xh * m_he + (1.0 - xh) * m_air)
    });
    helium_in_air(&mut s, he, None);
    s.start_transient(dt, TimeScheme::Bdf2);
    for _ in 0..steps {
        s.step(20, 1e-10);
    }
    let t = t0 + steps as f64 * dt;
    let cc = s.m.mesh.cell_centres().to_vec();
    let (mut err_x, mut err_v, mut v_max) = (0.0f64, 0.0f64, 0.0f64);
    for (c, x) in cc.iter().enumerate() {
        let y = s.scalars[he].field.cells[c];
        let xs = mole_fractions(&[y, 1.0 - y], &[m_he, m_air]);
        err_x = err_x.max((xs[0] - exact(x[0], t)).abs());
        let m = xs[0] * m_he + xs[1] * m_air;
        let v = -d * (m_he - m_air) / m * slope(x[0], t);
        err_v = err_v.max((s.u[0].cells[c] - v).abs());
        v_max = v_max.max(v.abs());
    }
    println!("mole fraction error {err_x:.2e}; velocity error {err_v:.2e} of {v_max:.2e} m/s");
    assert!(v_max > 5e-3);
    assert!(err_x < 3e-3, "mole fraction error {err_x}");
    assert!(err_v < 0.05 * v_max, "velocity error {err_v} of {v_max}");
}

/// The same mixing on 50 to 400 cells with the time step halved along with them: the L2 errors of the
/// mole fraction and of the velocity that the mixing drives fall with the square of both.
#[test]
fn helium_air_interdiffusion_converges_at_second_order() {
    let d = 1e-3;
    let t0 = 0.5;
    let (m_he, m_air) = (gas("he").molar_mass, gas("air").molar_mass);
    let exact = |x: f64, t: f64| 0.5 * erfc((x - 0.5) / (2.0 * (d * t).sqrt()));
    let slope = |x: f64, t: f64| -(-(x - 0.5).powi(2) / (4.0 * d * t)).exp() / (2.0 * (std::f64::consts::PI * d * t).sqrt());
    let mut e = [vec![], vec![]];
    for k in [1, 2, 4, 8] {
        let (n, steps) = (50 * k, 25 * k);
        let mut s = tube(n);
        let he = s.add_scalar(ScalarSpec::passive("He", d, 0.0)).unwrap();
        s.set_scalar(he, |x| {
            let xh = exact(x[0], t0);
            xh * m_he / (xh * m_he + (1.0 - xh) * m_air)
        });
        helium_in_air(&mut s, he, None);
        s.start_transient(2.0 / steps as f64, TimeScheme::Bdf2);
        for _ in 0..steps {
            s.step(30, 1e-11);
        }
        let mut sum = [0.0f64; 2];
        for (c, x) in s.m.mesh.cell_centres().iter().enumerate() {
            let y = s.scalars[he].field.cells[c];
            let xh = exact(x[0], t0 + 2.0);
            let m = xh * m_he + (1.0 - xh) * m_air;
            sum[0] += (mole_fractions(&[y, 1.0 - y], &[m_he, m_air])[0] - xh).powi(2);
            sum[1] += (s.u[0].cells[c] + d * (m_he - m_air) / m * slope(x[0], t0 + 2.0)).powi(2);
        }
        for (e, sum) in e.iter_mut().zip(sum) {
            e.push((sum / s.m.n_cells() as f64).sqrt());
        }
    }
    for (what, e) in ["mole fraction", "velocity, m/s"].into_iter().zip(&e) {
        let p: Vec<f64> = e.windows(2).map(|e| (e[0] / e[1]).log2()).collect();
        println!("{what}: L2 errors {}, orders {p:.2?}", e.iter().map(|e| format!("{e:.3e}")).collect::<Vec<_>>().join(", "));
        assert!(p[2] > 1.8, "{what}: {e:?}, orders {p:?}");
    }
}

/// The same tube with a tracer that does not change the density: the mass fraction itself
/// follows erfc, with no flow.
#[test]
fn tracer_diffusion_follows_the_erf_solution() {
    let d = 1e-3;
    let (t0, dt, steps) = (0.5, 0.02, 100);
    let exact = |x: f64, t: f64| 0.5 * erfc((x - 0.5) / (2.0 * (d * t).sqrt()));
    let mut s = tube(200);
    let y = s.add_scalar(ScalarSpec::passive("tracer", d, 0.0)).unwrap();
    s.set_scalar(y, |x| exact(x[0], t0));
    s.start_transient(dt, TimeScheme::Bdf2);
    for _ in 0..steps {
        s.step(2, 1e-10);
    }
    let t = t0 + steps as f64 * dt;
    let cc = s.m.mesh.cell_centres().to_vec();
    let err = cc.iter().enumerate().map(|(c, x)| (s.scalars[y].field.cells[c] - exact(x[0], t)).abs()).fold(0.0, f64::max);
    println!("mass fraction error {err:.2e}");
    assert!(err < 2e-3, "{err}");
}

/// Σ over the cells of r V (mass over ρ_ref) and of r Y V for scalar `i`.
fn contents(s: &Simple, i: usize) -> (f64, f64) {
    let d = s.density.as_ref().unwrap();
    let vol = s.m.mesh.cell_volumes();
    let y = &s.scalars[i].field.cells;
    (0..s.m.n_cells()).fold((0.0, 0.0), |(m, h), c| (m + d.cells[c] * vol[c], h + d.cells[c] * y[c] * vol[c]))
}

/// A channel fed with half helium by mass: in every time step the mass that the domain gains is
/// what flows in minus what flows out, for the mixture and for helium.
#[test]
fn variable_density_conserves_mass_and_species() {
    let mut s = channel(24, 8, 0.2, 2e-3);
    s.settings.alpha_u = 0.9;
    let he = s.add_scalar(ScalarSpec::passive("He", 7e-5, 0.0).bc("inlet", ScalarBc::Value(0.5))).unwrap();
    helium_in_air(&mut s, he, Some([0.0, -9.81, 0.0]));
    let dt = 0.05;
    s.start_transient(dt, TimeScheme::Euler);
    let ni = s.m.n_internal();
    let inlet: Vec<usize> = s.m.mesh.patch("inlet").unwrap().faces().collect();
    for step in 0..12 {
        let (m0, h0) = contents(&s, he);
        let r = s.step(40, 1e-9);
        let (m1, h1) = contents(&s, he);
        let d = s.density.as_ref().unwrap();
        let out: f64 = d.mass_flux[ni..].iter().sum();
        let inflow: f64 = -inlet.iter().map(|&f| d.mass_flux[f]).sum::<f64>();
        let he_out = s.scalar_outflow(he, &["inlet", "outlet", "bottom", "top"]);
        let mass = ((m1 - m0) / dt + out) / inflow;
        let helium = ((h1 - h0) / dt + he_out) / (0.5 * inflow);
        println!("step {step}: {} outer, mass imbalance {mass:.1e}, helium {helium:.1e} (of the inflow)", r.outer_iterations);
        assert!(mass.abs() < 1e-3, "step {step}: mass imbalance {mass}");
        assert!(helium.abs() < 2e-3, "step {step}: helium imbalance {helium}");
    }
    // the helium is in: the channel holds less mass than air alone would
    let (m, _) = contents(&s, he);
    assert!(m < 0.99 * s.m.mesh.cell_volumes().iter().sum::<f64>(), "{m}");
}

/// A 1 m × 1.5 m box with a 0.2 m slot in the floor that lets in helium at 10 cm/s, open at the
/// top: the helium stays between 0 and 1 in mass fraction, rises faster than it comes in, and
/// its centre of mass climbs.
#[test]
fn helium_plume_is_bounded_and_rises() {
    let mesh = BlockMesh::new_2d(20, 30, [0.0, 0.0], [1.0, 1.5], 0.1)
        .side(0, "left", PatchKind::Wall)
        .side(1, "right", PatchKind::Wall)
        .side(2, "floor", PatchKind::Patch)
        .side(3, "top", PatchKind::Patch)
        .build()
        .unwrap();
    let slot = |x: [f64; 3]| (x[0] - 0.5).abs() < 0.1;
    let bcs = [
        ("floor", FlowBc::inlet(move |x| if slot(x) { [0.0, 0.1, 0.0] } else { [0.0; 3] })),
        ("top", FlowBc::Outlet(0.0)),
        ("left", FlowBc::Wall([0.0; 3])),
        ("right", FlowBc::Wall([0.0; 3])),
    ];
    let mut s = Simple::new(FvMesh::new(mesh), &bcs, Settings { nu: 1.5e-5, alpha_u: 0.9, ..Default::default() }).unwrap();
    let he = s.add_scalar(ScalarSpec::passive("He", 7e-5, 0.0).bc("floor", ScalarBc::Profile(std::sync::Arc::new(move |x| if slot(x) { 1.0 } else { 0.0 })))).unwrap();
    s.scalars[he].spec.bounds = Some((0.0, 1.0));
    s.set_scalar_backflow(he, "top", 0.0).unwrap();
    helium_in_air(&mut s, he, Some([0.0, -9.81, 0.0]));
    s.start_transient(0.02, TimeScheme::Bdf2);
    let cc = s.m.mesh.cell_centres().to_vec();
    let vol = s.m.mesh.cell_volumes().to_vec();
    let centroid = |s: &Simple| {
        let (r, y) = (&s.density.as_ref().unwrap().cells, &s.scalars[he].field.cells);
        let (mut mh, mut z) = (0.0, 0.0);
        for c in 0..cc.len() {
            mh += r[c] * y[c] * vol[c];
            z += r[c] * y[c] * vol[c] * cc[c][1];
        }
        z / mh
    };
    let mut heights = vec![];
    for step in 1..=40 {
        s.step(10, 1e-8);
        let y = &s.scalars[he].field.cells;
        let (lo, hi) = y.iter().fold((f64::MAX, f64::MIN), |(a, b), v| (a.min(*v), b.max(*v)));
        assert!(lo >= -1e-12 && hi <= 1.0 + 1e-12, "step {step}: mass fraction from {lo} to {hi}");
        if step % 8 == 0 {
            heights.push(centroid(&s));
        }
    }
    let rise = s.u[1].cells.iter().fold(0.0f64, |a, v| a.max(*v));
    println!("helium centre of mass at {heights:?} m; fastest rise {rise:.3} m/s");
    assert!(heights.windows(2).all(|w| w[1] > w[0]), "{heights:?}");
    assert!(rise > 0.2, "{rise}");
}

/// A closed 2 m × 0.5 m box with a column of CO2 at its left end (x < 0.4 m) and air elsewhere:
/// the heavy gas slumps and runs along the floor as a gravity current (a lock exchange). Its
/// mass fraction stays between 0 and 1, it keeps its mass, its centre of mass sinks, and its
/// front runs along the floor at the speed of a gravity current, of the order of ½ √(g' H) with
/// g' = g (ρ_CO2 − ρ_air)/ρ_air ≈ 5 m/s² and H = 0.5 m, about 0.8 m/s (Benjamin 1968, J. Fluid
/// Mech. 31, 209–248; Britter & McQuaid 1988, HSE CRR 17/1988).
#[test]
fn carbon_dioxide_slumps_along_the_floor() {
    let mesh = BlockMesh::new_2d(40, 10, [0.0, 0.0], [2.0, 0.5], 0.1)
        .side(0, "left", PatchKind::Wall)
        .side(1, "right", PatchKind::Wall)
        .side(2, "floor", PatchKind::Wall)
        .side(3, "top", PatchKind::Wall)
        .build()
        .unwrap();
    let bcs = [("left", FlowBc::Wall([0.0; 3])), ("right", FlowBc::Wall([0.0; 3])), ("floor", FlowBc::Wall([0.0; 3])), ("top", FlowBc::Wall([0.0; 3]))];
    let mut s = Simple::new(FvMesh::new(mesh), &bcs, Settings { nu: 1.5e-5, alpha_u: 0.9, ..Default::default() }).unwrap();
    let co2 = s.add_scalar(ScalarSpec::passive("CO2", 1.6e-5, 0.0)).unwrap();
    s.scalars[co2].spec.bounds = Some((0.0, 1.0));
    s.set_scalar(co2, |x| if x[0] < 0.4 { 1.0 } else { 0.0 });
    let law =
        Law::IdealGas { pressure: P0, temperature: Temperature::Constant(T0), gases: vec![Gas { scalar: Some(co2), props: gas("co2") }, Gas { scalar: None, props: gas("air") }] };
    let rho_air = ideal_gas_density(P0, gas("air").molar_mass, T0);
    s.enable_variable_density(VariableDensity::new(&s.m, law, ViscosityLaw::Wilke, rho_air, Some([0.0, -9.81, 0.0]))).unwrap();
    s.start_transient(0.02, TimeScheme::Bdf2);
    let cc = s.m.mesh.cell_centres().to_vec();
    let vol = s.m.mesh.cell_volumes().to_vec();
    // the CO2's mass (over ρ_air) and its centre
    let cloud = |s: &Simple| {
        let (r, y) = (&s.density.as_ref().unwrap().cells, &s.scalars[co2].field.cells);
        let (mut m, mut x, mut z) = (0.0, 0.0, 0.0);
        for c in 0..cc.len() {
            let dm = r[c] * y[c] * vol[c];
            m += dm;
            x += dm * cc[c][0];
            z += dm * cc[c][1];
        }
        (m, x / m, z / m)
    };
    // the furthest cell along the floor with more than 10 % CO2
    let front = |s: &Simple| (0..cc.len()).filter(|&c| cc[c][1] < 0.05 && s.scalars[co2].field.cells[c] > 0.1).map(|c| cc[c][0]).fold(0.0, f64::max);
    let (m0, x0, z0) = cloud(&s);
    let mut heights = vec![z0];
    for step in 1..=30 {
        s.step(10, 1e-9);
        let y = &s.scalars[co2].field.cells;
        let (lo, hi) = y.iter().fold((f64::MAX, f64::MIN), |(a, b), v| (a.min(*v), b.max(*v)));
        assert!(lo >= -1e-12 && hi <= 1.0 + 1e-12, "step {step}: mass fraction from {lo} to {hi}");
        if step % 10 == 0 {
            heights.push(cloud(&s).2);
        }
    }
    let (m, x, _) = cloud(&s);
    let run = front(&s) - 0.4;
    println!("CO2 mass change {:.1e}; centre from x = {x0:.3} to {x:.3} m, heights {heights:?} m; front ran {run:.3} m in 0.6 s", m / m0 - 1.0);
    assert!((m / m0 - 1.0).abs() < 1e-4, "the CO2's mass changed by {}", m / m0 - 1.0);
    assert!(heights.windows(2).all(|w| w[1] < w[0]), "{heights:?}");
    assert!(x > x0 + 0.05, "the cloud spreads: {x0} → {x}");
    // ½ √(g' H) × 0.6 s ≈ 0.5 m; the front's cell and the start of the motion take some off
    assert!((0.2..0.9).contains(&run), "the front ran {run} m");
}

/// A 2 m × 0.5 m channel case (2D, 0.1 m thick) with 2 % hydrogen in air (by mass) coming in
/// through the inlet at `mass_flow` kg/s, `time` "steady" or "transient", the density an
/// ideal-gas mixture and gravity on.
fn hydrogen_case(time: &str, mass_flow: f64) -> (fluidcraft_case::setup::Setup, fluidcraft_mesh::PolyMesh) {
    let v = serde_json::json!({
        "physics": [{"name": "Gas", "phases": {"type": "single", "material": "Air"}, "time": time, "turbulence": "laminar",
                     "gravity": [0.0, -9.81, 0.0], "initial": {"type": "uniform", "velocity": [0.1, 0.0, 0.0]},
                     "density": {"type": "ideal_gas"}, "species": {"components": [{"gas": "hydrogen"}]}}],
        "regions": [{"name": "Channel", "physics": "Gas",
                     "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": [
                        {"name": "Leak", "surfaces": ["inlet"], "type": "inlet", "speed": 0.1, "direction": [1.0, 0.0, 0.0],
                         "species": [{"gas": "H2", "mass_fraction": 0.02}], "mass_flow": mass_flow},
                        {"name": "Outflow", "surfaces": ["outlet"], "type": "outlet", "pressure": 0.0},
                        {"name": "Walls", "surfaces": ["bottom", "top"], "type": "wall"}]}]
    });
    let setup: fluidcraft_case::setup::Setup = serde_json::from_value(v).unwrap();
    let mesh = BlockMesh::new_2d(24, 8, [0.0, 0.0], [2.0, 0.5], 0.1)
        .side(0, "inlet", PatchKind::Patch)
        .side(1, "outlet", PatchKind::Patch)
        .side(2, "bottom", PatchKind::Wall)
        .side(3, "top", PatchKind::Wall)
        .build()
        .unwrap();
    (setup, mesh)
}

/// The case contract end to end: the solver builds the hydrogen mass fraction, the ideal-gas
/// density and the mass-flow inlet from the case, runs, and reports the mole fraction, the
/// density, the fraction of the lower flammability limit and the flammable cloud's volume.
#[test]
fn hydrogen_leak_through_the_case_contract() {
    use fluidcraft_case::solver::{step_coupled, ReportQuantity, ReportSpec, Solver};
    let (setup, mesh) = hydrogen_case("transient", 0.005);
    let mut s = fluidcraft_fv::solver::FvSolver::new(&setup, "Channel", mesh).unwrap();
    for _ in 0..10 {
        step_coupled(&mut s, &mut [], 0.1, 20, 0.0).unwrap();
    }
    // the inlet carries 5 g/s at its own density (hydrogen-rich, lighter than air)
    let d = s.flow.density.as_ref().unwrap();
    let inlet: f64 = s.flow.m.mesh.patch("inlet").unwrap().faces().map(|f| -d.mass_flux[f] * d.rho_ref).sum();
    assert!((inlet - 0.005).abs() < 1e-9, "{inlet}");
    let fields = s.fields();
    let names: Vec<String> = fields.names(0).into_iter().map(|f| f.name).collect();
    for f in ["H2 mass fraction", "H2 mole fraction", "H2 concentration", "Density", "Viscosity", "Fraction of LFL", "Flammable cloud"] {
        assert!(names.iter().any(|n| n == f), "{f} missing from {names:?}");
    }
    let y = fields.cell_values(0, "H2 mass fraction").unwrap();
    assert!(y.iter().all(|v| (0.0..=0.02 + 1e-9).contains(v)), "mass fraction out of bounds");
    let rho = fields.cell_values(0, "Density").unwrap();
    let (lo, hi) = rho.iter().fold((f64::MAX, f64::MIN), |(a, b), v| (a.min(*v), b.max(*v)));
    // air at 15 °C, and 2 % hydrogen by mass (23 % by volume) where the leak has reached
    assert!((hi - 1.225).abs() < 0.01 && lo < 1.0, "density from {lo} to {hi}");
    let report = |id: &str, quantity| ReportSpec { id: id.into(), quantity };
    let r = s.sample(&[
        report("cloud", ReportQuantity::VolumeIntegral { field: "Flammable cloud".into(), zone: None, component: 0 }),
        report("lfl", ReportQuantity::FieldAt { field: "Fraction of LFL".into(), point: [0.05, 0.25, 0.05], component: 0 }),
    ]);
    println!("{r:?}");
    assert_eq!(r[0].unit, "m³");
    assert!(r[0].value > 0.002, "flammable cloud volume {}", r[0].value);
    assert!(r[1].value > 4.0, "fraction of LFL by the leak {}", r[1].value);
}

/// A steady run of a faster leak (about 1 m/s, so that buoyancy and inertia are of one size
/// and the flow has a steady state) settles: the density follows the composition under
/// relaxation, the residuals fall, and the mixture and the hydrogen leave as fast as they come.
#[test]
fn hydrogen_leak_steady_run_settles() {
    use fluidcraft_case::solver::step_coupled;
    let (setup, mesh) = hydrogen_case("steady", 0.05);
    let mut s = fluidcraft_fv::solver::FvSolver::new(&setup, "Channel", mesh).unwrap();
    let residual = |info: &fluidcraft_case::solver::StepInfo, f: &str| info.residuals.iter().find(|r| r.field == f).unwrap().value;
    let mut last = None;
    for _ in 0..150 {
        last = Some(step_coupled(&mut s, &mut [], 1.0, 1, 0.0).unwrap());
    }
    let last = last.unwrap();
    println!("residuals {:?}", last.residuals);
    for f in ["Ux", "Uy", "p", "H2 mass fraction"] {
        assert!(residual(&last, f) < 1e-4, "{f}: {}", residual(&last, f));
    }
    let y = &s.flow.scalars[s.flow.scalar_index("H2 mass fraction").unwrap()].field.cells;
    assert!(y.iter().all(|v| (0.0..=0.02 + 1e-9).contains(v)));
    let d = s.flow.density.as_ref().unwrap();
    let h = s.flow.scalar_index("H2 mass fraction").unwrap();
    let out: f64 = s.flow.m.mesh.patch("outlet").unwrap().faces().map(|f| d.mass_flux[f] * d.rho_ref).sum();
    let h_out = s.flow.scalar_outflow(h, &["outlet"]) * d.rho_ref;
    assert!((out / 0.05 - 1.0).abs() < 1e-5, "outflow {out}");
    assert!((h_out / 0.001 - 1.0).abs() < 1e-3, "hydrogen outflow {h_out}");
}

/// A release zone puts in exactly its mass (2 g/s for 0.32 s, before any reaches the vent), and
/// a checkpoint restart of a variable-density run continues exactly.
#[test]
fn release_zone_puts_in_its_mass_and_restarts_exactly() {
    use fluidcraft_case::checkpoint::{Reader, Writer};
    use fluidcraft_case::solver::step_coupled;
    let setup: fluidcraft_case::setup::Setup = serde_json::from_value(serde_json::json!({
        "physics": [{"name": "Gas", "phases": {"type": "single", "material": "Air"}, "time": "transient", "turbulence": "laminar",
                     "gravity": [0.0, -9.81, 0.0], "initial": {"type": "uniform", "velocity": [0.0, 0.0, 0.0]},
                     "density": {"type": "ideal_gas"},
                     "species": {"components": [{"gas": "CO2"}],
                                 "releases": [{"name": "Leak", "gas": "CO2", "mass_flow": 0.002,
                                               "shape": {"type": "box", "min": [0.9, 0.2, -1.0], "max": [1.1, 0.3, 1.0]}}]}}],
        "regions": [{"name": "Room", "physics": "Gas",
                     "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": [
                        {"name": "Vent", "surfaces": ["outlet"], "type": "outlet", "pressure": 0.0},
                        {"name": "Walls", "surfaces": ["inlet", "bottom", "top"], "type": "wall"}]}]
    }))
    .unwrap();
    let mesh = || {
        BlockMesh::new_2d(20, 5, [0.0, 0.0], [2.0, 0.5], 0.1)
            .side(0, "inlet", PatchKind::Wall)
            .side(1, "outlet", PatchKind::Patch)
            .side(2, "bottom", PatchKind::Wall)
            .side(3, "top", PatchKind::Wall)
            .build()
            .unwrap()
    };
    let make = || fluidcraft_fv::solver::FvSolver::new(&setup, "Room", mesh()).unwrap();
    let co2 = |s: &fluidcraft_fv::solver::FvSolver| {
        let (d, y) = (s.flow.density.as_ref().unwrap(), &s.flow.scalars[0].field.cells);
        let vol = s.flow.m.mesh.cell_volumes();
        (0..vol.len()).map(|c| d.cells[c] * d.rho_ref * y[c] * vol[c]).sum::<f64>()
    };
    let mut a = make();
    for _ in 0..4 {
        step_coupled(&mut a, &mut [], 0.08, 30, 0.0).unwrap();
    }
    // 0.32 s × 2 g/s
    let i = a.flow.scalar_index("CO2 mass fraction").unwrap();
    let out = a.flow.scalar_outflow(i, &["outlet"]).abs();
    println!("CO2 in the room {:.6e} kg, outflow {out:e}", co2(&a));
    assert!((co2(&a) / 6.4e-4 - 1.0).abs() < 1e-5, "{}", co2(&a));
    let mut w = Writer::new();
    w.object("fv", &a);
    let bytes = w.finish();
    let ia = step_coupled(&mut a, &mut [], 0.08, 30, 0.0).unwrap();
    let mut b = make();
    Reader::new(bytes).unwrap().object("fv", &mut b).unwrap();
    let ib = step_coupled(&mut b, &mut [], 0.08, 30, 0.0).unwrap();
    assert_eq!(ia.outer_iters, ib.outer_iters);
    let diff = |p: &[f64], q: &[f64]| p.iter().zip(q).map(|(x, y)| (x - y).abs()).fold(0.0, f64::max);
    assert!(diff(&a.flow.u[1].cells, &b.flow.u[1].cells) < 1e-12);
    assert!(diff(&a.flow.scalars[i].field.cells, &b.flow.scalars[i].field.cells) < 1e-12);
    assert!(diff(&a.flow.density.as_ref().unwrap().cells, &b.flow.density.as_ref().unwrap().cells) < 1e-12);
}
