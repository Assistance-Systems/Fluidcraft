// SPDX-License-Identifier: AGPL-3.0-or-later
//! The elliptic-blending k-ε model (Billard & Laurence 2012) on meshes that run in seconds:
//!
//! * fully developed plane channel flow at Re_τ = 395 and 590, the cases of the DNS of Moser,
//!   Kim & Mansour (1999), on one column of cells across the half channel: the skin friction
//!   against Dean's (1978) correlation of the measurements, which the DNS follows within a few
//!   per cent, and the intercept B of the log law u⁺ = ln(y⁺)/κ + B against 5.2 (κ = 0.41;
//!   Pope 2000);
//! * the zero-pressure-gradient flat plate of the NASA Turbulence Modeling Resource (TMR):
//!   C_f at x = 0.97 against TMR's SST value.
//!
//! The validation cases are validation/fv-channel-ebke and validation/fv-flat-plate-ebke.
//! `EBKE_PRINT=1` prints the channel's profiles (u⁺, k⁺, ε⁺, φ, α, ν_t/ν against y⁺);
//! `EBKE_CHANNEL=re_tau,ny,first_y_plus` runs that channel as well (in the Re_τ = 395 test).

mod common;

use common::*;
use fluidcraft_fv::field::{Bc, ScalarField};
use fluidcraft_fv::turbulence::{Inflow, Model, TurbBc, Turbulence, WallTreatment};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::PatchKind;

/// von Kármán's constant and the log-law intercept that fit the channel and boundary-layer
/// measurements and DNS (Pope 2000, Turbulent Flows, §7.1).
const KAPPA: f64 = 0.41;
const B: f64 = 5.2;

/// Dean's (1978) correlation of the skin friction of fully developed channel flow,
/// C_f = 0.073 Re_b^(−1/4), Re_b = 2 h U_b / ν.
fn dean(re_b: f64) -> f64 {
    0.073 * re_b.powf(-0.25)
}

/// A converged channel: wall units throughout (u_τ = 1, h = 1, ν = 1/Re_τ).
struct Channel {
    re_tau: f64,
    /// y⁺ of the cell centres from the wall to the centre line.
    y_plus: Vec<f64>,
    u_plus: Vec<f64>,
    k: Vec<f64>,
    eps: Vec<f64>,
    phi: Vec<f64>,
    alpha: Vec<f64>,
    nut: Vec<f64>,
    /// Bulk velocity U_b / u_τ.
    u_b: f64,
}

impl Channel {
    fn re_b(&self) -> f64 {
        2.0 * self.u_b * self.re_tau
    }

    fn cf(&self) -> f64 {
        2.0 / (self.u_b * self.u_b)
    }

    /// The intercept B of u⁺ = ln(y⁺)/κ + B, the mean over the log layer 50 ≤ y⁺ ≤ 0.3 Re_τ
    /// (κ = 0.41).
    fn intercept(&self) -> f64 {
        let b: Vec<f64> = (0..self.y_plus.len())
            .filter(|&i| self.y_plus[i] >= 50.0 && self.y_plus[i] <= 0.3 * self.re_tau)
            .map(|i| self.u_plus[i] - self.y_plus[i].ln() / KAPPA)
            .collect();
        b.iter().sum::<f64>() / b.len() as f64
    }
}

/// Cell sizes of `n` cells over `len` growing geometrically from `first`: the ratio last/first
/// (BlockMesh's grading).
fn grading(n: usize, len: f64, first: f64) -> f64 {
    let total = |q: f64| first * (q.powi(n as i32) - 1.0) / (q - 1.0);
    let (mut lo, mut hi) = (1.0 + 1e-12, 2.0f64);
    for _ in 0..200 {
        let q = 0.5 * (lo + hi);
        if total(q) < len {
            lo = q
        } else {
            hi = q
        }
    }
    (0.5 * (lo + hi)).powi(n as i32 - 1)
}

/// Fully developed flow in a plane channel at `re_tau`: the half channel 0 < y < h as one
/// column of `ny` cells (first cell `first_plus` wall units high), a wall at y = 0 and a
/// symmetry plane on the centre line. The flow is driven by the pressure gradient u_τ²/h; each
/// iteration updates the turbulence model once and then solves the momentum equation
/// d/dy[(ν + ν_t) dU/dy] = −u_τ²/h across the column exactly, until the bulk velocity settles
/// (at most `iterations`).
fn channel(re_tau: f64, ny: usize, first_plus: f64, iterations: usize) -> Channel {
    let h = 1.0;
    let nu = 1.0 / re_tau;
    let mesh = BlockMesh::new_2d(1, ny, [0.0, 0.0], [0.1, h], 0.1)
        .grading([1.0, grading(ny, h, first_plus * nu), 1.0])
        .side(0, "left", PatchKind::Patch)
        .side(1, "right", PatchKind::Patch)
        .side(2, "wall", PatchKind::Wall)
        .side(3, "centre", PatchKind::Symmetry)
        .build()
        .unwrap();
    let m = FvMesh::new(mesh);
    let n = m.n_cells();
    let cc = m.mesh.cell_centres().to_vec();
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|&a, &b| cc[a][1].total_cmp(&cc[b][1]));
    let y: Vec<f64> = order.iter().map(|&c| cc[c][1]).collect();
    // faces between the cells: the wall at 0, the centre line at h
    let mut yf = vec![0.0];
    for j in 0..ny - 1 {
        yf.push(0.5 * (y[j] + y[j + 1]));
    }
    yf.push(h);
    let bcs: Vec<TurbBc> = m
        .mesh
        .patches()
        .iter()
        .map(|p| match p.kind {
            PatchKind::Wall => TurbBc::Wall,
            PatchKind::Empty => TurbBc::Empty,
            _ => TurbBc::ZeroGradient,
        })
        .collect();
    // a start near the solution: Reichardt's profile, k = u_τ², ν_t = 30 ν
    let reichardt = |yp: f64| {
        (1.0 + KAPPA * yp).ln() / KAPPA
            + 7.8 * (1.0 - (-yp / 11.0).exp() - yp / 11.0 * (-yp / 3.0).exp())
    };
    let mut u: Vec<f64> = y.iter().map(|y| reichardt(y * re_tau)).collect();
    let start = Inflow {
        k: 1.0,
        omega: 1.0 / (30.0 * nu),
    };
    let model = Model::EllipticBlendingKEpsilon;
    let mut t = Turbulence::new(&m, model, WallTreatment::LowYPlus, &bcs, start, nu).unwrap();
    let mut vel = [0, 1, 2].map(|_| ScalarField::uniform(&m, "u", 0.0, Bc::Fixed));
    let flux = vec![0.0; m.mesh.n_faces()];
    let ni = m.n_internal();
    let own = m.mesh.owner().to_vec();
    let fc = m.mesh.face_centres().to_vec();
    let mut u_b_old = 0.0;
    for it in 0..iterations {
        // the velocity field: u(y) in the cells, 0 on the wall, the cell's value on the other
        // boundaries (zero gradient)
        for (j, &c) in order.iter().enumerate() {
            vel[0].cells[c] = u[j];
        }
        for f in ni..m.mesh.n_faces() {
            vel[0].boundary[f - ni] = if fc[f][1].abs() < 1e-12 {
                0.0
            } else {
                vel[0].cells[own[f]]
            };
        }
        t.update(&m, &flux, &vel, nu, None, (None, None));
        // momentum: −d/dy[(ν + ν_t) dU/dy] = 1 (u_τ = 1, h = 1), U = 0 on the wall, dU/dy = 0
        // on the centre line; ν_t linear between cell centres, 0 on the wall
        let nut: Vec<f64> = order.iter().map(|&c| t.nut()[c]).collect();
        let (mut a, mut b, mut c, mut d) =
            (vec![0.0; ny], vec![0.0; ny], vec![0.0; ny], vec![0.0; ny]);
        for j in 0..ny {
            d[j] = yf[j + 1] - yf[j];
            if j == 0 {
                b[j] += nu / y[0];
            } else {
                let w = (yf[j] - y[j - 1]) / (y[j] - y[j - 1]);
                let g = (nu + nut[j - 1] + w * (nut[j] - nut[j - 1])) / (y[j] - y[j - 1]);
                a[j] = -g;
                b[j] += g;
            }
            if j + 1 < ny {
                let w = (yf[j + 1] - y[j]) / (y[j + 1] - y[j]);
                let g = (nu + nut[j] + w * (nut[j + 1] - nut[j])) / (y[j + 1] - y[j]);
                c[j] = -g;
                b[j] += g;
            }
        }
        // Thomas
        for j in 1..ny {
            let r = a[j] / b[j - 1];
            b[j] -= r * c[j - 1];
            d[j] -= r * d[j - 1];
        }
        let mut new = vec![0.0; ny];
        new[ny - 1] = d[ny - 1] / b[ny - 1];
        for j in (0..ny - 1).rev() {
            new[j] = (d[j] - c[j] * new[j + 1]) / b[j];
        }
        u = new;
        let u_b: f64 = (0..ny).map(|j| u[j] * (yf[j + 1] - yf[j])).sum::<f64>() / h;
        if it > 50 && (u_b / u_b_old - 1.0).abs() < 1e-10 {
            break;
        }
        u_b_old = u_b;
    }
    let pick = |v: &[f64]| order.iter().map(|&c| v[c]).collect::<Vec<f64>>();
    let fields = t.model.fields();
    let u_b: f64 = (0..ny).map(|j| u[j] * (yf[j + 1] - yf[j])).sum::<f64>() / h;
    Channel {
        re_tau,
        y_plus: y.iter().map(|y| y * re_tau).collect(),
        u_plus: u,
        k: pick(&fields[0].cells),
        eps: pick(&fields[1].cells),
        phi: pick(&fields[2].cells),
        alpha: pick(&fields[3].cells),
        nut: pick(t.nut()),
        u_b,
    }
}

fn report(c: &Channel) {
    println!(
        "Re_τ {}: U_b⁺ {:.3}, Re_b {:.0}, C_f {:.5} (Dean {:.5}, {:+.2} %), B {:.3} ({:+.2} %), U_c⁺ {:.3}",
        c.re_tau,
        c.u_b,
        c.re_b(),
        c.cf(),
        dean(c.re_b()),
        percent(c.cf(), dean(c.re_b())),
        c.intercept(),
        percent(c.intercept(), B),
        c.u_plus.last().unwrap()
    );
    if std::env::var("EBKE_PRINT").is_ok() {
        println!("      y⁺       u⁺       k⁺        ε⁺       φ       α    ν_t/ν");
        let nu = 1.0 / c.re_tau;
        for j in 0..c.y_plus.len() {
            println!(
                "{:8.3} {:8.3} {:8.4} {:9.5} {:7.4} {:7.4} {:8.3}",
                c.y_plus[j],
                c.u_plus[j],
                c.k[j],
                c.eps[j] * nu,
                c.phi[j],
                c.alpha[j],
                c.nut[j] / nu
            );
        }
    }
}

/// The checks every channel passes: finite fields, the blending coefficient 0 at the wall and
/// 1 at the centre line, φ = v²/k from 0 at the wall to near its log-layer value 0.41.
fn check_fields(c: &Channel) {
    assert!(c
        .u_plus
        .iter()
        .chain(&c.k)
        .chain(&c.eps)
        .chain(&c.phi)
        .chain(&c.nut)
        .all(|v| v.is_finite() && *v >= 0.0));
    assert!(c.alpha[0] < 0.05 && *c.alpha.last().unwrap() > 0.99);
    assert!(c.phi[0] < 0.01);
    let phi_max = c.phi.iter().cloned().fold(0.0, f64::max);
    assert!(phi_max > 0.35 && phi_max < 0.6, "φ {phi_max}");
}

/// The channel at Re_τ = 395 (the DNS of Moser, Kim & Mansour 1999): the skin friction within
/// 3 % of Dean's correlation and the log-law intercept within 6 % of 5.2.
#[test]
fn channel_at_re_tau_395_meets_the_skin_friction_and_the_log_law() {
    if let Ok(v) = std::env::var("EBKE_CHANNEL") {
        let a: Vec<f64> = v.split(',').map(|s| s.trim().parse().unwrap()).collect();
        report(&channel(a[0], a[1] as usize, a[2], 20000));
    }
    let c = channel(395.0, 80, 0.5, 4000);
    report(&c);
    check_fields(&c);
    // measured: C_f +0.9 %, B 5.00 (−3.8 %); with 240 cells from y⁺ 0.2: +0.2 %, 5.07
    let cf = percent(c.cf(), dean(c.re_b()));
    assert!(cf.abs() < 3.0, "C_f {cf:+.2} % against Dean");
    let b = c.intercept();
    assert!((b / B - 1.0).abs() < 0.06, "B {b}");
}

/// The channel at Re_τ = 590 (Moser, Kim & Mansour 1999): C_f within 4 % of Dean's
/// correlation, the intercept within 10 % of 5.2.
#[test]
fn channel_at_re_tau_590() {
    let c = channel(590.0, 90, 0.5, 4000);
    report(&c);
    check_fields(&c);
    // measured: C_f +2.4 %, B 4.78 (−8.1 %); with 300 cells from y⁺ 0.2: +1.7 %, 4.84
    let cf = percent(c.cf(), dean(c.re_b()));
    assert!(cf.abs() < 4.0, "C_f {cf:+.2} % against Dean");
    let b = c.intercept();
    assert!((b / B - 1.0).abs() < 0.1, "B {b}");
}

/// 1 % turbulence intensity and ν_t/ν = 10 at U = 1.
fn one_percent() -> Inflow {
    Inflow::from_intensity(1.0, 0.01, 10.0, NU)
}

/// The TMR flat plate, (12 + 40) × 50 with the first cell at y⁺ ≈ 1 and 1 % free-stream
/// turbulence at ν_t/ν = 10: the boundary layer turns turbulent near the leading edge, and C_f
/// at x = 0.97 lies within 25 % of TMR's SST value (measured: +19.5 %, and +18.7 % on
/// (16 + 60) × 60; the model's skin friction rises above the measurements with the Reynolds
/// number, see the channels).
/// `EBKE_TMR_FREESTREAM=1` takes TMR's free stream for the k-ω models (ν_t/ν = 0.009) instead:
/// the boundary layer then stays laminar over the whole plate and the run stops at the check
/// that it is turbulent (the advisor's `bp.boundary.ebke_free_stream`). `EBKE_PLATE=nx_up,nx,ny`
/// takes another mesh.
#[test]
fn tmr_flat_plate_skin_friction() {
    let inflow = if std::env::var("EBKE_TMR_FREESTREAM").is_ok() {
        tmr_freestream()
    } else {
        one_percent()
    };
    let mesh: Vec<usize> = std::env::var("EBKE_PLATE")
        .map(|v| v.split(',').map(|s| s.trim().parse().unwrap()).collect())
        .unwrap_or_else(|_| vec![12, 40, 50]);
    let s = solve_plate(
        tmr_mesh(mesh[0], mesh[1], mesh[2], 1.0),
        Model::EllipticBlendingKEpsilon,
        WallTreatment::LowYPlus,
        inflow,
        1500,
    );
    let cf = cf_097(&s);
    let t = s.turbulence.as_ref().unwrap();
    let (lo, hi, mean) = t.wall.y_plus_summary(&s.m).unwrap();
    println!(
        "C_f(0.97) = {cf:.6} ({:+.2} % against TMR SST); wall y+ {lo:.2}..{hi:.2}, mean {mean:.2}",
        percent(cf, CF_TMR_SST_097)
    );
    let laminar = |x: f64| 0.664 / (x / NU).sqrt();
    for x in [0.02, 0.05, 0.1, 0.2, 0.5, 0.97, 1.5] {
        println!(
            "x {x}: C_f {:.6} ({:.1} × laminar)",
            cf_at(&s, x),
            cf_at(&s, x) / laminar(x)
        );
    }
    // turbulent at x = 0.97, falling downstream, within 25 % of SST
    assert!(cf > 5.0 * laminar(X_097), "C_f {cf}");
    assert!(cf_at(&s, 0.5) > cf && cf > cf_at(&s, 1.5));
    assert!((cf / CF_TMR_SST_097 - 1.0).abs() < 0.25, "C_f {cf}");
}
