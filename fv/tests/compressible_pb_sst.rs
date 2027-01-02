// SPDX-License-Identifier: AGPL-3.0-or-later
//! k-ω SST with the gas of the pressure-based solver (model 2, step 1): the zero-pressure-gradient
//! flat plate of the NASA Turbulence Modeling Resource (case 2DZP, 5 million per metre, adiabatic) at
//! Mach 0.2, where the Resource's compressible codes give the incompressible friction, and at Mach
//! 0.5 and 0.8, where van Driest's second theory gives the fall of the friction with the Mach number.
//!
//! The turbulence model's two equations are transported kinematically in this solver (k and ω per
//! unit mass, with the volume flux and the local molecular viscosity μ/ρ): no density sits in the
//! model's equations. The plates measure what that costs: against the TMR's value at Mach 0.2 and
//! against the correlation at Mach 0.5 and 0.8.
//!
//! The plates are `#[ignore]`d (a few minutes each with `--release`).

mod common;

use common::{percent, tmr_mesh_scaled, CF_TMR_SST_097, X_097};
use fluidcraft_case::species::{ideal_gas_density, library_gas, GasProperties};
use fluidcraft_fv::density::{Compressible, Gas, Law, Temperature, VariableDensity, ViscosityLaw};
use fluidcraft_fv::scalar::{ScalarBc, ScalarSpec};
use fluidcraft_fv::simple::{FlowBc, Settings, Simple};
use fluidcraft_fv::turbulence::{Inflow, Model, WallTreatment};
use fluidcraft_fv::FvMesh;

const P0: f64 = 101_325.0;
const T0: f64 = 300.0;
const PRANDTL: f64 = 0.71;
/// Recovery factor of van Driest's correlation.
const RECOVERY: f64 = 0.89;

fn air() -> GasProperties {
    library_gas("air").unwrap().properties
}

/// The gas's constants: R, c_p, γ and the reference density P0 / (R T0).
fn constants() -> (f64, f64, f64, f64) {
    let a = air();
    let r = a.gas_constant();
    let cp = a.specific_heat;
    (r, cp, cp / (cp - r), ideal_gas_density(P0, a.molar_mass, T0))
}

/// Van Driest II (the Resource's page of the compressible-flat-plate correlation, as in
/// `compressible_sst_plate.rs`): c_f = τ_w / (½ ρ_e U_e²) of the turbulent boundary layer at the
/// momentum-thickness Reynolds number `re_theta`, edge Mach number `mach` and a wall at `wall` times
/// the edge temperature, Sutherland's viscosity.
fn van_driest_ii(re_theta: f64, mach: f64, wall: f64) -> f64 {
    let (_, _, gamma, _) = constants();
    let t_aw = 1.0 + RECOVERY * (gamma - 1.0) / 2.0 * mach * mach;
    let a = (RECOVERY * (gamma - 1.0) / 2.0 * mach * mach / wall).sqrt();
    let b = t_aw / wall - 1.0;
    let (sa, sb) = ((2.0 * a * a - b) / (b * b + 4.0 * a * a).sqrt(), b / (b * b + 4.0 * a * a).sqrt());
    let f_c = if mach < 1e-9 { 1.0 } else { (t_aw - 1.0) / (sa.asin() + sb.asin()).powi(2) };
    let t_wall = wall * T0;
    // the viscosity ratio from Sutherland's law, 110.4 K
    let f_re = (T0 / t_wall).powf(1.5) * (t_wall + 110.4) / (T0 + 110.4);
    let l = (re_theta * f_re).log10();
    1.0 / (17.08 * l * l + 25.11 * l + 6.012) / f_c
}

/// What one run of the plate has along the plate's wall faces and where it stopped.
struct Plate {
    /// Per plate face, left to right: (x in the Resource's lengths, c_f, Re_θ, wall temperature over the free stream's, y⁺ of the first cell).
    wall: Vec<(f64, f64, f64, f64, f64)>,
    iterations: usize,
    seconds: f64,
    residuals: fluidcraft_fv::simple::Residuals,
}

impl Plate {
    /// c_f at x = 0.970084 of the Resource (linear between the plate's faces).
    fn cf_097(&self) -> f64 {
        let k = self.wall.iter().position(|w| w.0 > X_097).unwrap();
        let (a, b) = (self.wall[k - 1], self.wall[k]);
        a.1 + (b.1 - a.1) * (X_097 - a.0) / (b.0 - a.0)
    }
}

/// The plate of the Resource's layout (1/3 of a symmetry plane ahead of it, the plate from 0 to 2, the top at 1; lengths in the
/// Resource's units, which here are `scale` metres) in air at 300 K, `P0` and Mach `mach`, with the length for which the Reynolds
/// number of the free stream is 5 million per unit; the wall adiabatic, the top letting the flow through at the free-stream
/// pressure. k-ω SST with the Resource's free stream (k = 9·10⁻⁹ a², ω = 10⁻⁶ a² / ν), the resolved sublayer. `nx` by `ny`
/// cells, the first cell's centre at `y_plus` near x = 1. The run goes on, with the relaxation that the program takes in a steady run, until
/// c_f at x = 0.97 moves by less than 1e-5 in 200 iterations.
fn turbulent_plate(mach: f64, nx: usize, ny: usize, y_plus: f64, max_iter: usize) -> Plate {
    let (r, _, gamma, rho_ref) = constants();
    let visc = fluidcraft_case::gas::Viscosity::AIR;
    let mu_e = visc.at(T0);
    let a_e = (gamma * r * T0).sqrt();
    let u_e = mach * a_e;
    let scale = 5e6 * mu_e / (rho_ref * u_e);
    let nu_e = mu_e / rho_ref;
    let mesh = tmr_mesh_scaled(16, nx, ny, y_plus, scale);
    let bcs = [
        ("inlet", FlowBc::inlet(move |_| [u_e, 0.0, 0.0])),
        ("outlet", FlowBc::Outlet(0.0)),
        ("top", FlowBc::Outlet(0.0)),
        ("ahead", FlowBc::Symmetry),
        ("plate", FlowBc::Wall([0.0; 3])),
    ];
    let settings = Settings { nu: nu_e, alpha_u: 0.6, alpha_p: 1.0, ..Default::default() };
    let mut s = Simple::new(FvMesh::new(mesh), &bcs, settings).unwrap();
    s.set_velocity(|_| [u_e, 0.0, 0.0]);
    let far = Inflow { k: 9e-9 * a_e * a_e, omega: 1e-6 * a_e * a_e / nu_e };
    s.enable_turbulence(Model::KOmegaSst, WallTreatment::LowYPlus, far, &[]).unwrap();
    let t = s.add_scalar(ScalarSpec::temperature(nu_e, PRANDTL, T0).bc("inlet", ScalarBc::Value(T0))).unwrap();
    let (_, cp, _, rho_ref) = constants();
    let law = Law::IdealGas { pressure: P0, temperature: Temperature::Scalar(t), gases: vec![Gas { scalar: None, props: air() }] };
    let d = VariableDensity::new(&s.m, law, ViscosityLaw::Gas(visc), rho_ref, None);
    s.enable_variable_density(d).unwrap();
    s.enable_compressible(Compressible::new(cp, PRANDTL)).unwrap();

    let patch = s.m.mesh.patch("plate").unwrap().clone();
    let area = s.m.mesh.face_areas().to_vec();
    let own = s.m.mesh.owner().to_vec();
    let nxt = 16 + nx;
    let table = |s: &Simple| -> Vec<(f64, f64, f64, f64, f64)> {
        let cc = s.m.mesh.cell_centres();
        let rho = &s.density.as_ref().unwrap().cells;
        let forces = s.face_forces(&["plate"]);
        let mut rows: Vec<(f64, f64, f64, f64, f64)> = forces
            .iter()
            .enumerate()
            .map(|(i, (c, f))| {
                let face = patch.start + i;
                let a = fluidcraft_mesh::geom::norm(area[face]);
                let cf = f[0] / a / (0.5 * u_e * u_e);
                let cell = own[face];
                let col = cell % nxt;
                // momentum thickness of the column, to where the speed has reached 0.995 of the free stream's
                let mut theta = 0.0;
                let mut y_bottom = 0.0;
                for j in 0..ny {
                    let cj = col + nxt * j;
                    let y_top = 2.0 * cc[cj][1] - y_bottom;
                    let u = s.u[0].cells[cj];
                    let edge = j > 0 && u >= 0.995 * u_e;
                    let ratio = u / u_e;
                    if !edge {
                        theta += rho[cj] * ratio * (1.0 - ratio) * (y_top - y_bottom);
                    }
                    y_bottom = y_top;
                    if edge {
                        break;
                    }
                }
                let re_theta = rho_ref * u_e * theta / mu_e;
                let t_wall = s.scalars[t].field.cells[cell];
                // y⁺ of the first cell: ρ_w u_τ y / μ_w, u_τ = √(τ_w / ρ_w), τ_w = c_f ½ ρ_e U_e²
                let rho_w = rho[cell] * rho_ref;
                let tau = cf * 0.5 * rho_ref * u_e * u_e;
                let y_plus = rho_w * (tau / rho_w).sqrt() * (cc[cell][1] - c[1]).abs() / visc.at(t_wall);
                (c[0] / scale, cf, re_theta, t_wall / T0, y_plus)
            })
            .collect();
        rows.sort_by(|a, b| a.0.total_cmp(&b.0));
        rows
    };
    let probe = |w: &[(f64, f64, f64, f64, f64)]| -> f64 {
        let k = w.iter().position(|w| w.0 > X_097).unwrap();
        let (a, b) = (w[k - 1], w[k]);
        a.1 + (b.1 - a.1) * (X_097 - a.0) / (b.0 - a.0)
    };
    let started = std::time::Instant::now();
    let mut iterations = 0;
    let mut residuals = s.iterate();
    let mut last = probe(&table(&s));
    while iterations < max_iter {
        for _ in 0..200 {
            residuals = s.iterate();
        }
        iterations += 200;
        let now = probe(&table(&s));
        let drift = (now / last - 1.0).abs();
        println!(
            "  Mach {mach}: {iterations} iterations, residuals u {:.1e} p {:.1e} k,w {:.1e} {:.1e}, c_f at 0.97: {now:.6} (moved {drift:.1e})",
            residuals.u[0], residuals.p, residuals.turbulence[0], residuals.turbulence[1]
        );
        last = now;
        if iterations >= 1000 && drift < 1e-5 {
            break;
        }
    }
    Plate { wall: table(&s), iterations, seconds: started.elapsed().as_secs_f64(), residuals }
}

/// Prints a plate against the Resource's value (Mach 0.2) and against van Driest II, returns (c_f at 0.97, mean and worst difference
/// from van Driest II between Re_θ 5000 and 12 000 as fractions).
fn report(mach: f64, p: &Plate) -> (f64, f64, f64) {
    let cf = p.cf_097();
    println!(
        "Mach {mach}: {} iterations in {:.0} s, residuals u {:.1e} p {:.1e}; c_f at x = 0.97: {cf:.6} (TMR, incompressible {CF_TMR_SST_097:.6}: {:+.2} %)",
        p.iterations,
        p.seconds,
        p.residuals.u[0],
        p.residuals.p,
        percent(cf, CF_TMR_SST_097)
    );
    let mut diffs = vec![];
    for &(x, c, re, tw, yp) in p.wall.iter().filter(|w| (5000.0..12000.0).contains(&w.2)).step_by(6) {
        let vd = van_driest_ii(re, mach, tw);
        println!("  x {x:.3}: Re_theta {re:7.0}, c_f {c:.6}, van Driest II {vd:.6} ({:+.2} %), T_w/T_e {tw:.4}, y+ {yp:.2}", percent(c, vd));
        diffs.push(c / vd - 1.0);
    }
    let mean = diffs.iter().sum::<f64>() / diffs.len() as f64;
    let worst = diffs.iter().map(|d| d.abs()).fold(0.0, f64::max);
    println!("  against van Driest II between Re_theta 5000 and 12000: mean {:+.2} %, worst {:.2} %", 100.0 * mean, 100.0 * worst);
    (cf, mean, worst)
}

/// One plate of the Resource's layout (76 × 80 cells, the first cell at y⁺ about 1) at `mach`: runs it, prints it and returns what the
/// tests hold it to: (c_f at 0.97 over the Resource's value minus one, mean difference from van Driest II between Re_θ 5000 and
/// 12 000, the wall's temperature rise over what a recovery factor of 0.89 gives).
fn run(mach: f64) -> (f64, f64, f64) {
    let p = turbulent_plate(mach, 60, 80, 1.0, 4000);
    let (cf, mean, _) = report(mach, &p);
    let (_, _, gamma, _) = constants();
    let rise_expected = RECOVERY * (gamma - 1.0) / 2.0 * mach * mach;
    let mid = p.wall.iter().filter(|w| w.0 > 0.5 && w.0 < 1.5).map(|w| w.3 - 1.0).sum::<f64>() / p.wall.iter().filter(|w| w.0 > 0.5 && w.0 < 1.5).count() as f64;
    println!("  the wall's temperature rise over the free stream's: {mid:.5}, with a recovery factor of {RECOVERY} {rise_expected:.5} ({:.1} %)", 100.0 * mid / rise_expected);
    let y_plus: Vec<f64> = p.wall.iter().filter(|w| w.0 > 0.5).map(|w| w.4).collect();
    let (lo, hi) = (y_plus.iter().cloned().fold(f64::INFINITY, f64::min), y_plus.iter().cloned().fold(0.0, f64::max));
    println!("  y+ of the first cell from x = 0.5: {lo:.2} to {hi:.2}");
    assert!(p.residuals.u[0] < 1e-4 && p.residuals.p < 1e-3, "Mach {mach} did not settle: {:?}", p.residuals);
    assert!(lo > 0.7 && hi < 1.2, "y+ of the first cell {lo} to {hi}");
    (cf / CF_TMR_SST_097 - 1.0, mean, mid / rise_expected)
}

/// At Mach 0.8 the run comes to rest, here on coarse cells. In 0.14.0 the density at the inlet followed the pressure there at once and fed the sound that
/// went to and fro over the plate: the friction swung by 1 % for as long as the run went on.
#[test]
fn a_coarse_plate_at_mach_0_8_comes_to_rest() {
    let p = turbulent_plate(0.8, 30, 40, 1.0, 2000);
    let (cf, _, _) = report(0.8, &p);
    assert!(p.iterations < 2000 && p.residuals.u[0] < 1e-5 && p.residuals.p < 1e-3, "it does not settle: {:?}", p.residuals);
    assert!((cf / 0.002574 - 1.0).abs() < 0.01, "c_f at 0.97 is {cf}");
}

/// The plate at Mach 0.2 has the friction of the Resource's codes: c_f at x = 0.97 is 1.0 % below their value (the incompressible
/// solver is 0.4 % below on the same layout; the Mach number takes 0.4 % off the incompressible friction at this Mach number, and
/// the layout's open top, where the incompressible runs have a symmetry plane, a few tenths more). Against van Driest II the model
/// is 2.7 % below the correlation, its usual offset (2.4 % at Mach 2 in the density-based solver).
#[test]
#[ignore = "about 1 minute with --release: run with --release -- --ignored"]
fn the_turbulent_plate_at_mach_0_2_has_the_friction_of_the_resource() {
    let (against_tmr, vd, rise) = run(0.2);
    assert!(against_tmr.abs() < 0.015, "c_f at 0.97 is {:+.2} % off the Resource's", 100.0 * against_tmr);
    assert!((-0.032..-0.022).contains(&vd), "mean difference from van Driest II {vd}");
    assert!((0.95..1.0).contains(&rise), "wall temperature rise {rise} of what the recovery factor gives");
}

/// The plate at Mach 0.5: the friction has fallen with the Mach number as van Driest II says (the offset from the correlation is
/// the same as at Mach 0.2 to a tenth of a point: 2.8 % below).
#[test]
#[ignore = "about 1 minute with --release: run with --release -- --ignored"]
fn the_turbulent_plate_at_mach_0_5_follows_van_driest_ii() {
    let (_, vd, rise) = run(0.5);
    assert!((-0.033..-0.022).contains(&vd), "mean difference from van Driest II {vd}");
    assert!((0.95..1.0).contains(&rise), "wall temperature rise {rise} of what the recovery factor gives");
}

/// The plate at Mach 0.8, where the density across the layer falls by 11 % (the wall is 11 % warmer than the free stream) and
/// the turbulence model has no density in its equations: the friction is 3.1 % below van Driest II, 0.4 points further than at
/// Mach 0.2; that is the whole of what the kinematic form of the model costs here.
#[test]
#[ignore = "about 2 minutes with --release: run with --release -- --ignored"]
fn the_turbulent_plate_at_mach_0_8_follows_van_driest_ii() {
    let (_, vd, rise) = run(0.8);
    assert!((-0.036..-0.025).contains(&vd), "mean difference from van Driest II {vd}");
    assert!((0.95..1.0).contains(&rise), "wall temperature rise {rise} of what the recovery factor gives");
}
