// SPDX-License-Identifier: AGPL-3.0-or-later
//! The k-ω SST model of the density-based solver on the supersonic flat plates of the NASA
//! Turbulence Modeling Resource's case 2DZPH (zero-pressure-gradient flat plate at high Mach
//! number): air at 300 K and 15 million Reynolds number per metre, the plate fully turbulent,
//! at Mach 2 with the wall at 1.712 times the free-stream temperature (the recovery temperature,
//! an insulated plate to a good approximation) and at Mach 5 with walls at 2.725 and 5.45 times it.
//!
//! The references are the Resource's own: the skin friction of van Driest's second theory
//! (Kármán–Schoenherr's incompressible friction at a viscosity-weighted momentum-thickness
//! Reynolds number, divided by van Driest's compressibility factor F_c, recovery factor 0.89,
//! Sutherland's law) against Re_θ, and the results of the Resource's CFL3D with the standard SST in its
//! "Vm" form (vorticity in the production, the 2/3 ρ k terms of the momentum and energy equations left out,
//! as here; the Resource's files say `sstv`): skin friction against Re_θ from 5000 to 12 000 and
//! u⁺ = u / u_τ against y⁺ (u_τ = √(τ_w/ρ_w), y⁺ = ρ_w u_τ y / μ_w). This solver's model is the 2003 form
//! (strain rate in the production and the eddy viscosity, limiter 10 on both equations), which in a thin
//! shear layer comes to the same.
//!
//! The runs are long (the first cell is a few micrometres high and the scheme explicit): they are
//! `#[ignore]`d, `cargo test --release -p fluidcraft-fv --test compressible_sst_plate -- --ignored
//! --test-threads=1`. With `--features gpu` one more test runs the Mach 2 plate on the device as well and
//! holds it to the CPU's friction (the device's iterations are the same arithmetic, see `tests/gpu_gas.rs`).

use fluidcraft_case::gas::IdealGas;
use fluidcraft_fv::compressible::turbulence::Inflow;
use fluidcraft_fv::compressible::{Euler, GasBc, Limiter, Prim, Viscous, WallHeat};
use fluidcraft_fv::{FvMesh, PatchKind};
use fluidcraft_mesh::block::BlockMesh;

const AIR: IdealGas = IdealGas::AIR;
/// Free-stream temperature, K, and Reynolds number per metre, 1/m, of the Resource's case.
const T_INF: f64 = 300.0;
const RE_PER_METRE: f64 = 15e6;
/// Recovery factor of van Driest's correlation.
const RECOVERY: f64 = 0.89;

/// Where the iterations of a plate are made.
#[derive(Clone, Copy, PartialEq, Debug)]
enum Device {
    Cpu,
    /// The GPU, 64-bit numbers: needs `--features gpu` and an adapter with 64-bit floats.
    #[cfg(feature = "gpu")]
    Gpu,
}

/// The iterations of one run, made on the host or on the device. The host's copy of the state follows the
/// device's only at [`Stepper::sync`].
enum Stepper {
    Host,
    #[cfg(feature = "gpu")]
    Device(Box<fluidcraft_fv::gpu::GpuGas>),
}

impl Stepper {
    fn new(device: Device, _e: &Euler) -> Stepper {
        match device {
            Device::Cpu => Stepper::Host,
            #[cfg(feature = "gpu")]
            Device::Gpu => {
                let g = fluidcraft_fv::gpu::GpuGas::new(_e, fluidcraft_fv::gpu::Precision::F64).unwrap_or_else(|why| panic!("no device for the plate: {why}"));
                println!("  device: {}", g.adapter());
                Stepper::Device(Box::new(g))
            }
        }
    }

    /// One iteration; the density residual.
    fn iterate(&mut self, e: &mut Euler) -> f64 {
        match self {
            Stepper::Host => e.iterate().unwrap(),
            #[cfg(feature = "gpu")]
            Stepper::Device(g) => g.iterate(e).unwrap_or_else(|f| panic!("{f}")),
        }
    }

    /// Bring the device's state to the host's copy.
    #[cfg_attr(not(feature = "gpu"), allow(unused_variables))]
    fn sync(&mut self, e: &mut Euler) {
        match self {
            Stepper::Host => {}
            #[cfg(feature = "gpu")]
            Stepper::Device(g) => g.download(e).unwrap(),
        }
    }
}

/// Van Driest II: the skin friction coefficient c_f = τ_w / (½ ρ_∞ U_∞²) of the turbulent boundary
/// layer at the momentum-thickness Reynolds number `re_theta` (free-stream density, speed and
/// viscosity), Mach number `mach` and wall temperature `wall` times the free-stream temperature.
/// Written from the equations of the Resource's page: Schoenherr's
/// c_f = 1 / (17.08 (log Re)² + 25.11 log Re + 6.012) at Re_θ μ_∞/μ_w, divided by F_c.
fn van_driest_ii(re_theta: f64, mach: f64, wall: f64) -> f64 {
    let gamma = AIR.gamma;
    let t_aw = 1.0 + RECOVERY * (gamma - 1.0) / 2.0 * mach * mach;
    let a = (RECOVERY * (gamma - 1.0) / 2.0 * mach * mach / wall).sqrt();
    let b = t_aw / wall - 1.0;
    let (sa, sb) = ((2.0 * a * a - b) / (b * b + 4.0 * a * a).sqrt(), b / (b * b + 4.0 * a * a).sqrt());
    let f_c = (t_aw - 1.0) / (sa.asin() + sb.asin()).powi(2);
    let t_wall = wall * T_INF;
    // the viscosity ratio from Sutherland's law, 110.4 K
    let f_re = (T_INF / t_wall).powf(1.5) * (t_wall + 110.4) / (T_INF + 110.4);
    let l = (re_theta * f_re).log10();
    1.0 / (17.08 * l * l + 25.11 * l + 6.012) / f_c
}

/// One plate of the Resource and the grid it is run on.
struct Case {
    mach: f64,
    /// Wall temperature over the free stream's.
    wall: f64,
    /// Cells along the plate and across (the rows grow geometrically from the plate), height of the first
    /// row, m, height of the domain, m, length of the plate, m.
    nx: usize,
    ny: usize,
    first: f64,
    height: f64,
    length: f64,
    /// CFL3D with SST-Vm, the Resource's `highmach_cfl3d_cf_sstv.dat`: Re_θ and c_f at seven stations.
    cfl3d_cf: [(f64, f64); 7],
    /// The same code's `highmach_cfl3d_u+_sstv.dat`, read off (linearly in ln y⁺ between the two nearest
    /// points) at y⁺ = 10, 30, 100 and 300: u⁺ = u / u_τ.
    cfl3d_u: [(f64, f64); 4],
}

const MACH_2: Case = Case {
    mach: 2.0,
    wall: 1.712,
    nx: 160,
    ny: 60,
    first: 8e-6,
    height: 0.1,
    length: 1.0,
    cfl3d_cf: [
        (4993.767, 2.160073e-3),
        (5969.846, 2.092088e-3),
        (7025.920, 2.033102e-3),
        (8023.207, 1.987028e-3),
        (9970.265, 1.915489e-3),
        (12005.145, 1.857909e-3),
        (13064.857, 1.832757e-3),
    ],
    cfl3d_u: [(10.0, 8.262), (30.0, 12.620), (100.0, 16.068), (300.0, 18.827)],
};

/// The Mach 2 plate again with the first row a quarter of the height (2 µm, 80 rows): y⁺ of the first cell about 0.25.
const MACH_2_FINE: Case = Case { mach: 2.0, wall: 1.712, nx: 160, ny: 80, first: 2e-6, height: 0.1, length: 1.0, cfl3d_cf: MACH_2.cfl3d_cf, cfl3d_u: MACH_2.cfl3d_u };

const MACH_5_WARM: Case = Case {
    mach: 5.0,
    wall: 2.725,
    nx: 200,
    ny: 64,
    first: 1.8e-5,
    height: 0.2,
    length: 1.6,
    cfl3d_cf: [
        (5002.924, 1.394201e-3),
        (5998.168, 1.349031e-3),
        (7014.688, 1.311684e-3),
        (8051.554, 1.280062e-3),
        (9916.078, 1.234455e-3),
        (12051.374, 1.194011e-3),
        (13066.850, 1.177808e-3),
    ],
    cfl3d_u: [(10.0, 8.130), (30.0, 13.052), (100.0, 16.937), (300.0, 19.916)],
};

const MACH_5_HOT: Case = Case {
    mach: 5.0,
    wall: 5.45,
    nx: 200,
    ny: 64,
    first: 4.3e-5,
    height: 0.25,
    length: 2.0,
    cfl3d_cf: [
        (4979.207, 1.041418e-3),
        (5988.299, 1.006585e-3),
        (7048.667, 9.770864e-4),
        (8000.465, 9.548003e-4),
        (9989.852, 9.174140e-4),
        (11977.890, 8.880203e-4),
        (13030.877, 8.749496e-4),
    ],
    cfl3d_u: [(10.0, 8.318), (30.0, 12.597), (100.0, 15.668), (300.0, 18.022)],
};

/// What a plate run measured, per face of the plate from the leading edge on.
struct Plate {
    x: Vec<f64>,
    /// Skin friction coefficient on free-stream dynamic pressure.
    cf: Vec<f64>,
    /// Momentum-thickness Reynolds number of the boundary layer at the face, from the profile.
    re_theta: Vec<f64>,
    /// y⁺ of the first cell's centre.
    y_plus: Vec<f64>,
    /// u⁺ against y⁺ in the column of the face closest to Re_θ = 10 000.
    profile: Vec<(f64, f64)>,
    iterations: usize,
    residual_drop: f64,
    /// Wall-clock seconds of the iterations (the device's include bringing the state back for each look at the friction).
    seconds: f64,
}

/// A plate of `case`: 0.05 m of slip wall ahead of the leading edge, the free stream at the inlet and the top, supersonic
/// outflow behind, the wall held at its temperature. k and ω of the free stream as in the Resource (k = 9·10⁻⁹ a²,
/// ω = 10⁻⁶ a²/ν). Iterates in chunks of 2000 until the friction at three quarters of the plate has stopped
/// changing (below 2·10⁻⁴ in a chunk, after at least 10 000 iterations), at most `max_iter`.
fn run_plate(case: &Case, max_iter: usize, device: Device) -> Plate {
    let Case { mach, wall, nx, ny, first, height, length, .. } = *case;
    let lead = 0.05;
    let visc = Viscous::AIR;
    let speed = mach * AIR.sound_speed(T_INF);
    let rho = RE_PER_METRE * visc.mu.at(T_INF) / speed;
    let inf = Prim::free_stream(&AIR, mach, [1.0, 0.0, 0.0], AIR.pressure(rho, T_INF), T_INF);
    // the rows grow geometrically: the ratio of the last row to the first from the first row's height
    let sum = |q: f64| (0..ny).map(|j| q.powi(j as i32)).sum::<f64>();
    let (mut lo, mut hi) = (1.0f64, 2.0f64);
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if sum(mid) < height / first {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let thick = 0.01;
    let mesh = BlockMesh::new_2d(nx, ny, [-lead, 0.0], [length, height], thick)
        .side(0, "inlet", PatchKind::Patch)
        .side(1, "outlet", PatchKind::Patch)
        .side(2, "plate", PatchKind::Wall)
        .side(3, "top", PatchKind::Patch)
        .grading([1.0, lo.powi(ny as i32 - 1), 1.0])
        .build()
        .unwrap()
        .split_patch("plate", "ahead", |c| c[0] < 0.0)
        .unwrap();
    let mut e = Euler::new(
        FvMesh::new(mesh),
        AIR,
        &[
            ("inlet", GasBc::FreeStream(inf)),
            ("outlet", GasBc::Outflow),
            ("top", GasBc::FreeStream(inf)),
            ("ahead", GasBc::SlipWall),
            ("plate", GasBc::Wall { velocity: [0.0; 3], heat: WallHeat::Temperature(wall * T_INF) }),
        ],
        inf,
    )
    .unwrap();
    e.viscous = Some(visc);
    // the Resource's free stream: k = 9·10⁻⁹ a², ω = 10⁻⁶ a² / ν, a turbulent viscosity 0.009 times the molecular
    let a = AIR.sound_speed(T_INF);
    let far = Inflow { k: 9e-9 * a * a, omega: 1e-6 * a * a * rho / visc.mu.at(T_INF) };
    e.enable_sst(far, &[("inlet", far), ("top", far)]).unwrap();
    let q = 0.5 * rho * speed * speed;
    let vol = e.mesh.mesh.cell_volumes().to_vec();
    let dx = (length + lead) / nx as f64;
    let h_inf = AIR.cp() * T_INF + 0.5 * speed * speed;
    // the plate's faces, left to right; the cell column of each
    let patch = e.mesh.mesh.patch("plate").unwrap().clone();
    let fc = e.mesh.mesh.face_centres().to_vec();
    let face_x: Vec<f64> = patch.faces().map(|f| fc[f][0]).collect();
    let column = |x: f64| ((x + lead) / dx).floor().min(nx as f64 - 1.0) as usize;
    // the momentum-thickness Reynolds number from the profile, to the edge where the total enthalpy is the free
    // stream's again (a shock from the leading edge changes speed and pressure, not the total enthalpy)
    let re_theta = |e: &Euler, x: f64| -> f64 {
        let i = column(x);
        let top = (0..ny)
            .rev()
            .find(|&j| {
                let w = e.prim(i + nx * j);
                (AIR.cp() * w.temperature(&AIR) + 0.5 * (w.u[0] * w.u[0] + w.u[1] * w.u[1]) - h_inf).abs() > 1e-4 * h_inf
            })
            .unwrap_or(ny - 1);
        let theta: f64 = (0..=top)
            .map(|j| {
                let c = i + nx * j;
                let u = e.cons[c][1] / e.cons[c][0];
                e.cons[c][1] / (rho * speed) * (1.0 - u / speed) * vol[c] / (dx * thick)
            })
            .sum();
        rho * speed * theta / visc.mu.at(T_INF)
    };
    // three quarters of the plate
    let probe = patch.faces().enumerate().min_by(|a, b| (face_x[a.0] - 0.75 * length).abs().partial_cmp(&(face_x[b.0] - 0.75 * length).abs()).unwrap()).unwrap().0;
    let mut iterations = 0;
    let (mut first_res, mut last_res) = (0.0f64, 0.0);
    let mut before = f64::NAN;
    let mut stepper = Stepper::new(device, &e);
    let started = std::time::Instant::now();
    while iterations < max_iter {
        for _ in 0..2000 {
            e.settings.limiter = if iterations < 300 { Limiter::FirstOrder } else { Limiter::Venkatakrishnan };
            last_res = stepper.iterate(&mut e);
            first_res = first_res.max(last_res);
            iterations += 1;
        }
        stepper.sync(&mut e);
        let cf = e.wall_loads("plate").unwrap()[probe].shear[0] / q;
        println!("  {iterations} iterations: residual {last_res:.3e}, c_f at x = {:.2} m {cf:.6}", face_x[probe]);
        if iterations >= 10000 && ((cf - before) / cf).abs() < 2e-4 {
            break;
        }
        before = cf;
    }
    let seconds = started.elapsed().as_secs_f64();
    println!("  {iterations} iterations in {seconds:.1} s on the {device:?} ({:.2} ms each)", 1e3 * seconds / iterations as f64);
    let loads = e.wall_loads("plate").unwrap();
    let x = face_x.clone();
    let cf: Vec<f64> = loads.iter().map(|l| l.shear[0] / q).collect();
    let re: Vec<f64> = x.iter().map(|&xi| re_theta(&e, xi)).collect();
    // y⁺ of the first cell centre: ρ_w u_τ d / μ_w with u_τ = √(τ_w / ρ_w)
    let y_plus: Vec<f64> = patch
        .faces()
        .zip(&loads)
        .map(|(f, l)| {
            let c = e.mesh.mesh.owner()[f];
            let d = (fc[f][1] - e.mesh.mesh.cell_centres()[c][1]).abs();
            let rho_w = e.prim(c).rho * e.prim(c).temperature(&AIR) / l.temperature;
            rho_w * (l.shear[0] / rho_w).sqrt() * d / visc.mu.at(l.temperature)
        })
        .collect();
    // u⁺ against y⁺ where Re_θ is closest to 10 000 (none for a run cut short before the layer has grown)
    let at = (0..x.len()).filter(|&k| re[k] > 2000.0).min_by(|&a, &b| (re[a] - 1e4).abs().partial_cmp(&(re[b] - 1e4).abs()).unwrap());
    let profile: Vec<(f64, f64)> = match at {
        None => Vec::new(),
        Some(at) => {
            let i = column(x[at]);
            let (t_w, tau) = (loads[at].temperature, loads[at].shear[0]);
            let rho_w = e.prim(i).rho * e.prim(i).temperature(&AIR) / t_w;
            let u_tau = (tau / rho_w).sqrt();
            let nu_w = visc.mu.at(t_w) / rho_w;
            let cc = e.mesh.mesh.cell_centres().to_vec();
            println!("  profile at x = {:.3} m, Re_theta {:.0}, u_tau {u_tau:.2} m/s, wall density {rho_w:.4}", x[at], re[at]);
            (0..ny)
                .map(|j| {
                    let c = i + nx * j;
                    (cc[c][1] * u_tau / nu_w, e.prim(c).u[0] / u_tau)
                })
                .collect()
        }
    };
    Plate { x, cf, re_theta: re, y_plus, profile, iterations, residual_drop: last_res / first_res, seconds }
}

/// `y` at `x` by linear interpolation in the sorted `points`, None outside them.
fn interpolate(points: &[(f64, f64)], x: f64) -> Option<f64> {
    points.windows(2).find(|w| (w[0].0..=w[1].0).contains(&x)).map(|w| w[0].1 + (x - w[0].0) / (w[1].0 - w[0].0) * (w[1].1 - w[0].1))
}

/// What a plate measured against its references.
struct Errors {
    /// c_f over c_f of CFL3D minus one at its stations of Re_θ 4900 to 12 100: mean and worst magnitude.
    cfl3d: (f64, f64),
    /// The same against van Driest II.
    van_driest: (f64, f64),
    /// u⁺ over u⁺ of CFL3D minus one at y⁺ = 10, 30, 100, 300.
    u: Vec<f64>,
}

/// Prints the plate against both references and returns the differences.
fn compare(case: &Case, p: &Plate) -> Errors {
    // the faces from where the boundary layer has grown, with Re_θ rising
    let start = p.re_theta.iter().position(|&r| r > 2000.0).unwrap();
    let mine: Vec<(f64, f64)> = (start..p.x.len()).map(|k| (p.re_theta[k], p.cf[k])).collect();
    let max_re = mine.last().unwrap().0;
    println!(
        "  Re_theta of the plate up to {max_re:.0}, y+ of the first cell {:.2} to {:.2}",
        p.y_plus.iter().skip(start).cloned().fold(f64::INFINITY, f64::min),
        p.y_plus.iter().skip(start).cloned().fold(0.0, f64::max)
    );
    let (mut cfl, mut vd) = (Vec::new(), Vec::new());
    for &(re, reference) in case.cfl3d_cf.iter().filter(|(re, _)| (4900.0..12100.0).contains(re)) {
        let c = interpolate(&mine, re).unwrap_or_else(|| panic!("the plate does not reach Re_theta {re}: {max_re}"));
        let theory = van_driest_ii(re, case.mach, case.wall);
        println!(
            "  Re_theta {re:7.0}: c_f {c:.6}, CFL3D SST-Vm {reference:.6} ({:+.2} %), van Driest II {theory:.6} ({:+.2} %)",
            100.0 * (c / reference - 1.0),
            100.0 * (c / theory - 1.0)
        );
        cfl.push(c / reference - 1.0);
        vd.push(c / theory - 1.0);
    }
    let stats = |d: &[f64]| (d.iter().sum::<f64>() / d.len() as f64, d.iter().map(|v| v.abs()).fold(0.0, f64::max));
    let logged: Vec<(f64, f64)> = p.profile.iter().map(|&(y, u)| (y.ln(), u)).collect();
    let u: Vec<f64> = case
        .cfl3d_u
        .iter()
        .map(|&(y, reference)| {
            let mine = interpolate(&logged, y.ln()).unwrap_or_else(|| panic!("the profile does not reach y+ {y}"));
            println!("  y+ {y:5.0}: u+ {mine:.3}, CFL3D SST-Vm {reference:.3} ({:+.2} %)", 100.0 * (mine / reference - 1.0));
            mine / reference - 1.0
        })
        .collect();
    let (cfl, vd) = (stats(&cfl), stats(&vd));
    println!(
        "  {} iterations in {:.0} s (residual down {:.1} orders); c_f against CFL3D SST-Vm: mean {:+.2} %, worst {:.2} %; against van Driest II: mean {:+.2} %, worst {:.2} %",
        p.iterations,
        p.seconds,
        -p.residual_drop.log10(),
        100.0 * cfl.0,
        100.0 * cfl.1,
        100.0 * vd.0,
        100.0 * vd.1
    );
    Errors { cfl3d: cfl, van_driest: vd, u }
}

/// The differences the three plates are held to (measured on the grids above, see the case's README).
struct Limits {
    cfl3d_mean: f64,
    cfl3d_worst: f64,
    van_driest_worst: f64,
    u: f64,
}

fn check(name: &str, case: &Case, limits: Limits, max_iter: usize) {
    let p = run_plate(case, max_iter, Device::Cpu);
    let e = compare(case, &p);
    println!(
        "{name}: c_f against CFL3D {:+.2} % mean, {:.2} % worst; against van Driest II {:+.2} % mean, {:.2} % worst; u+ {:?} %",
        100.0 * e.cfl3d.0,
        100.0 * e.cfl3d.1,
        100.0 * e.van_driest.0,
        100.0 * e.van_driest.1,
        e.u.iter().map(|v| (1000.0 * v).round() / 10.0).collect::<Vec<_>>()
    );
    assert!(p.residual_drop < 1e-3, "the density residual fell only to {} of its largest", p.residual_drop);
    assert!(e.cfl3d.0.abs() < limits.cfl3d_mean && e.cfl3d.1 < limits.cfl3d_worst, "c_f against CFL3D: mean {:+.4}, worst {:.4}", e.cfl3d.0, e.cfl3d.1);
    assert!(e.van_driest.1 < limits.van_driest_worst, "c_f against van Driest II: worst {:.4}", e.van_driest.1);
    assert!(e.u.iter().all(|d| d.abs() < limits.u), "u+ against CFL3D: {:?}", e.u);
}

/// The van Driest II of this file reproduces the Resource's own file (`cf_vandriestII.dat`, which prints the
/// friction at Re_θ = 5000 and 10 000 for each of the four plates) to better than 1e-6 (relative).
#[test]
fn van_driest_ii_reproduces_the_resources_file() {
    let file = [
        (2.0, 1.712, 5000.0, 2.243106253e-3),
        (2.0, 1.712, 10000.0, 1.954528037e-3),
        (5.0, 1.090, 5000.0, 1.757439692e-3),
        (5.0, 1.090, 10000.0, 1.537954435e-3),
        (5.0, 2.725, 5000.0, 1.405996154e-3),
        (5.0, 2.725, 10000.0, 1.219878439e-3),
        (5.0, 5.450, 5000.0, 1.081782277e-3),
        (5.0, 5.450, 10000.0, 9.327215957e-4),
    ];
    for (mach, wall, re, cf) in file {
        let mine = van_driest_ii(re, mach, wall);
        println!("M {mach}, Tw/Tinf {wall}, Re_theta {re}: {mine:.9e} against the Resource's {cf:.9e} ({:+.4} %)", 100.0 * (mine / cf - 1.0));
        assert!((mine / cf - 1.0).abs() < 1e-6, "M {mach}, wall {wall}, Re_theta {re}: {mine} against {cf}");
    }
}

#[test]
#[ignore = "about 5 minutes on 4 cores with --release: run with --release -- --ignored"]
fn the_plate_at_mach_2_has_the_friction_of_cfl3d_and_van_driest_ii() {
    check("Mach 2, Tw/Tinf 1.712", &MACH_2, Limits { cfl3d_mean: 0.055, cfl3d_worst: 0.055, van_driest_worst: 0.09, u: 0.05 }, 60000);
}

#[test]
#[ignore = "about 9 minutes on 4 cores with --release: run with --release -- --ignored"]
fn the_plate_at_mach_2_with_a_fine_wall_mesh_comes_closer_to_cfl3d() {
    check("Mach 2, Tw/Tinf 1.712, y+ 0.25", &MACH_2_FINE, Limits { cfl3d_mean: 0.025, cfl3d_worst: 0.03, van_driest_worst: 0.06, u: 0.02 }, 100000);
}

#[test]
#[ignore = "about 5 minutes on 4 cores with --release: run with --release -- --ignored"]
fn the_warm_plate_at_mach_5_has_the_friction_of_cfl3d_and_van_driest_ii() {
    check("Mach 5, Tw/Tinf 2.725", &MACH_5_WARM, Limits { cfl3d_mean: 0.055, cfl3d_worst: 0.055, van_driest_worst: 0.065, u: 0.05 }, 100000);
}

#[test]
#[ignore = "about 4 minutes on 4 cores with --release: run with --release -- --ignored"]
fn the_insulated_plate_at_mach_5_has_the_friction_of_cfl3d_and_van_driest_ii() {
    check("Mach 5, Tw/Tinf 5.45", &MACH_5_HOT, Limits { cfl3d_mean: 0.06, cfl3d_worst: 0.065, van_driest_worst: 0.10, u: 0.05 }, 100000);
}

/// The Mach 2 plate run on the device and on the CPU: the same friction, Re_θ and iteration count (the two only differ
/// in the order sums are made in), and the time of each. `PLATE_MAX_ITERATIONS` (default 60000, the other test's) cuts the
/// runs short, for a trial on a software device (2000 iterations: 70 s on 4 cores and lavapipe).
#[cfg(feature = "gpu")]
#[test]
#[ignore = "needs a GPU with 64-bit floats; the CPU run it is compared with takes about 5 minutes on 4 cores: run with --release --features gpu -- --ignored"]
fn the_plate_at_mach_2_on_the_gpu_is_the_plate_of_the_cpu() {
    let max_iter = std::env::var("PLATE_MAX_ITERATIONS").ok().and_then(|v| v.parse().ok()).unwrap_or(60000);
    let cpu = run_plate(&MACH_2, max_iter, Device::Cpu);
    let gpu = run_plate(&MACH_2, max_iter, Device::Gpu);
    let worst = |a: &[f64], b: &[f64]| a.iter().zip(b).map(|(x, y)| (x - y).abs() / x.abs().max(y.abs()).max(1e-300)).fold(0.0, f64::max);
    let (d_cf, d_re, d_yp) = (worst(&cpu.cf, &gpu.cf), worst(&cpu.re_theta, &gpu.re_theta), worst(&cpu.y_plus, &gpu.y_plus));
    println!("Mach 2 plate, {} iterations: CPU {:.1} s, device {:.1} s ({:.1} times faster)", cpu.iterations, cpu.seconds, gpu.seconds, cpu.seconds / gpu.seconds);
    println!("  the largest relative difference of c_f {d_cf:.2e}, of Re_theta {d_re:.2e}, of y+ {d_yp:.2e}");
    assert_eq!(cpu.iterations, gpu.iterations, "the two runs stopped at different iterations");
    // 9e-15 after 2000 iterations on a software device; the limit leaves room for another driver's contraction of products
    assert!(d_cf < 1e-6 && d_re < 1e-6 && d_yp < 1e-6, "c_f {d_cf:e}, Re_theta {d_re:e}, y+ {d_yp:e}");
    if cpu.iterations >= 10000 {
        // and the references, as the CPU's run is held to them
        let e = compare(&MACH_2, &gpu);
        assert!(e.cfl3d.0.abs() < 0.055 && e.cfl3d.1 < 0.055, "c_f against CFL3D: mean {:+.4}, worst {:.4}", e.cfl3d.0, e.cfl3d.1);
        assert!(e.van_driest.1 < 0.09, "c_f against van Driest II: worst {:.4}", e.van_driest.1);
        assert!(e.u.iter().all(|d| d.abs() < 0.05), "u+ against CFL3D: {:?}", e.u);
    }
}
