// SPDX-License-Identifier: AGPL-3.0-or-later
//! LES of decaying homogeneous isotropic turbulence in a triply periodic box against the grid-
//! turbulence experiment of Comte-Bellot and Corrsin (1971) (validation case
//! `fv-les-decaying-isotropic`).
//!
//! **What is compared, and why this way.** The experiment measures the turbulence behind a grid of
//! mesh M = 5.08 cm in a stream of U0 = 10 m/s at three stations x/M = 42, 98 and 171. The
//! turbulence is nearly homogeneous across the stream and weak (u'/U0 about 2 %), so the decay in
//! x is the decay in time of homogeneous turbulence seen from a frame that moves with the mean
//! stream, t = x/U0 (the standard time-space mapping, an approximation of order u'/U0 plus the
//! departure of the grid turbulence from isotropy; the three-dimensional spectra of the paper are
//! themselves derived from one-dimensional ones under isotropy). The LES starts from a random
//! solenoidal field whose shell spectrum is the measured one at station 42 (random phases, fixed
//! seed, made divergence free by the solver's own projection, `Simple::potential_start`), runs
//! (98 − 42) M/U0 and (171 − 42) M/U0 seconds in a periodic box of 11 M, and is compared with the
//! measured spectra of the later stations *below the box's cut-off only*: the energy of the
//! resolved wavenumbers, the cumulative energy below chosen wavenumbers and the shell spectrum.
//!
//! * the quick run is 32³ cells with WALE and with Smagorinsky (C_s = 0.17, Lilly's value for
//!   isotropic turbulence), one time step of M/U0 per unit of tU0/M (so the stations are steps
//!   56 and 129 of the run);
//! * the full run (`--ignored`, a workstation) is 64³ cells: see
//!   `validation/fv-les-decaying-isotropic/README.md`.
//!
//! The small FFT, the spectral synthesis and the spectrum estimate are in this file (the workspace
//! has no FFT crate other than the 1-D one of the acoustics crate, which depends on nothing here).
#![allow(clippy::needless_range_loop)]

use fluidcraft_case::periodic::PeriodicPair;
use fluidcraft_case::scale_resolving::{ScaleResolving, Statistics, SubgridModel};
use fluidcraft_case::setup::{Setup, SetupEdit};
use fluidcraft_case::solver::{step_coupled, Solver};
use fluidcraft_fv::ops;
use fluidcraft_fv::solver::FvSolver;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::{PatchKind, PolyMesh};
use fluidcraft_waves::Rng;
use serde_json::json;
use std::f64::consts::PI;

/// Mesh of the grid, m.
const M: f64 = 0.0508;
/// Tunnel speed, m/s.
const U0: f64 = 10.0;
/// Kinematic viscosity of air, m²/s.
const NU: f64 = 1.5e-5;
/// The stations of the experiment, x/M = U0 t/M.
const STATIONS: [u32; 3] = [42, 98, 171];
/// Side of the periodic box, 11 M (the usual choice of LES studies of this experiment).
const BOX: f64 = 11.0 * M;
/// The seed of the initial phases.
const SEED: u64 = 0xC0FFEE1971;

// ---------------------------------------------------------------------------------------------
// FFT
// ---------------------------------------------------------------------------------------------

/// In-place radix-2 FFT, X_k = Σ_j x_j e^{−2πi jk/n}, n a power of two (Cooley and Tukey 1965).
fn fft1(re: &mut [f64], im: &mut [f64]) {
    let n = re.len();
    assert!(n.is_power_of_two() && im.len() == n, "the FFT length must be a power of two");
    let bits = n.trailing_zeros();
    if bits == 0 {
        return;
    }
    for i in 0..n {
        let j = i.reverse_bits() >> (usize::BITS - bits);
        if j > i {
            re.swap(i, j);
            im.swap(i, j);
        }
    }
    let mut len = 2;
    while len <= n {
        let half = len / 2;
        for k in 0..half {
            let (s, c) = (-2.0 * PI * k as f64 / len as f64).sin_cos();
            let mut i = k;
            while i < n {
                let j = i + half;
                let (xr, xi) = (re[j] * c - im[j] * s, re[j] * s + im[j] * c);
                re[j] = re[i] - xr;
                im[j] = im[i] - xi;
                re[i] += xr;
                im[i] += xi;
                i += len;
            }
        }
        len *= 2;
    }
}

/// The 3-D transform of an n³ array stored with x fastest (index i + n (j + n k)): the forward
/// Σ x e^{−i k·r}, or with `inverse` the unnormalised inverse Σ x e^{+i k·r}.
fn fft3(re: &mut [f64], im: &mut [f64], n: usize, inverse: bool) {
    if inverse {
        im.iter_mut().for_each(|v| *v = -*v);
    }
    let (mut lr, mut li) = (vec![0.0; n], vec![0.0; n]);
    for axis in 0..3 {
        let stride = n.pow(axis as u32);
        for p in 0..n * n {
            let base = match axis {
                0 => p * n,
                1 => (p % n) + n * n * (p / n),
                _ => p,
            };
            for t in 0..n {
                lr[t] = re[base + t * stride];
                li[t] = im[base + t * stride];
            }
            fft1(&mut lr, &mut li);
            for t in 0..n {
                re[base + t * stride] = lr[t];
                im[base + t * stride] = li[t];
            }
        }
    }
    if inverse {
        im.iter_mut().for_each(|v| *v = -*v);
    }
}

/// The integer wavenumber of FFT index `i` of `n`: 0, 1, …, n/2, −n/2 + 1, …, −1.
fn wave(i: usize, n: usize) -> i64 {
    if i <= n / 2 {
        i as i64
    } else {
        i as i64 - n as i64
    }
}

// ---------------------------------------------------------------------------------------------
// the experiment's spectra (reference.csv)
// ---------------------------------------------------------------------------------------------

/// The measured three-dimensional energy spectrum of one station: k in 1/m, E in m³/s², from the
/// rows `E_s<station>_k<k in 1/cm>` of the case's reference.csv (the table is in 1/cm and cm³/s²).
struct Table {
    k: Vec<f64>,
    e: Vec<f64>,
}

fn reference_rows() -> Vec<(String, f64)> {
    let path = format!("{}/../validation/fv-les-decaying-isotropic/reference.csv", env!("CARGO_MANIFEST_DIR"));
    let text = std::fs::read_to_string(path).expect("the case's reference.csv");
    text.lines()
        .filter(|l| !l.starts_with('#') && !l.trim().is_empty())
        .skip(1)
        .filter_map(|l| {
            let mut f = l.splitn(4, ',');
            let (_, m, v) = (f.next()?, f.next()?, f.next()?);
            Some((m.to_string(), v.parse().ok()?))
        })
        .collect()
}

fn table(station: u32) -> Table {
    let prefix = format!("E_s{station}_k");
    let mut rows: Vec<(f64, f64)> = reference_rows()
        .into_iter()
        .filter_map(|(m, v)| Some((m.strip_prefix(&prefix)?.parse::<f64>().ok()? * 100.0, v * 1e-6)))
        .collect();
    rows.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
    assert!(rows.len() >= 17, "station {station}: {} rows in reference.csv", rows.len());
    Table {
        k: rows.iter().map(|r| r.0).collect(),
        e: rows.iter().map(|r| r.1).collect(),
    }
}

fn measured_rms(station: u32) -> f64 {
    reference_rows()
        .into_iter()
        .find(|(m, _)| *m == format!("u_rms_s{station}"))
        .map(|r| r.1)
        .expect("u_rms in reference.csv")
}

impl Table {
    fn covers(&self, k: f64) -> bool {
        k >= self.k[0] && k <= *self.k.last().unwrap()
    }

    /// E(k): a power law between the nodes (straight in log-log), E ∝ k⁴ below the first node
    /// (Batchelor's low-wavenumber law, only used to start the field), zero above the last.
    fn e(&self, k: f64) -> f64 {
        if k < self.k[0] {
            return self.e[0] * (k / self.k[0]).powi(4);
        }
        for i in 0..self.k.len() - 1 {
            if k <= self.k[i + 1] {
                let p = (self.e[i + 1] / self.e[i]).ln() / (self.k[i + 1] / self.k[i]).ln();
                return self.e[i] * (k / self.k[i]).powf(p);
            }
        }
        0.0
    }

    /// ∫₀^kmax E dk with the same law between the nodes.
    fn energy_below(&self, kmax: f64) -> f64 {
        let (k1, e1) = (self.k[0], self.e[0]);
        let mut sum = if kmax < k1 { e1 * kmax.powi(5) / (5.0 * k1.powi(4)) } else { e1 * k1 / 5.0 };
        for i in 0..self.k.len() - 1 {
            let (ka, kb) = (self.k[i], self.k[i + 1]);
            if ka >= kmax {
                break;
            }
            let kk = kb.min(kmax);
            let p = (self.e[i + 1] / self.e[i]).ln() / (kb / ka).ln();
            sum += if (p + 1.0).abs() < 1e-9 {
                self.e[i] * ka * (kk / ka).ln()
            } else {
                self.e[i] * ka / (p + 1.0) * ((kk / ka).powf(p + 1.0) - 1.0)
            };
        }
        sum
    }
}

// ---------------------------------------------------------------------------------------------
// spectral synthesis and the spectrum estimate
// ---------------------------------------------------------------------------------------------

/// A random solenoidal velocity field on n³ cells with the shell spectrum `shell[j]` (the energy
/// ½ Σ |û|² of the modes whose |n| rounds to j, m²/s²; j = 1 … n/2 − 1, the rest zero): Gaussian
/// complex amplitudes projected perpendicular to k, so û·k = 0, conjugate-symmetric so the field is
/// real, then scaled shell by shell so that the shell energies are exactly the prescribed ones.
/// Modes with any component at the Nyquist wavenumber are left out.
fn synthesise(n: usize, shell: &[f64], seed: u64) -> [Vec<f64>; 3] {
    let nn = n * n * n;
    let mut hr = [vec![0.0; nn], vec![0.0; nn], vec![0.0; nn]];
    let mut hi = [vec![0.0; nn], vec![0.0; nn], vec![0.0; nn]];
    let jmax = n / 2 - 1;
    let idx = |a: i64, b: i64, c: i64| (a.rem_euclid(n as i64) as usize) + n * ((b.rem_euclid(n as i64) as usize) + n * (c.rem_euclid(n as i64) as usize));
    let mut rng = Rng::new(seed);
    let mut normal = || {
        let (u1, u2) = (1.0 - rng.uniform(), rng.uniform());
        let r = (-2.0 * u1.ln()).sqrt();
        (r * (2.0 * PI * u2).cos(), r * (2.0 * PI * u2).sin())
    };
    let mut energy = vec![0.0; jmax + 1];
    let h = n as i64 / 2;
    for kz in 0..n {
        for ky in 0..n {
            for kx in 0..n {
                let (a, b, c) = (wave(kx, n), wave(ky, n), wave(kz, n));
                // one mode of each pair ±n
                if !(c > 0 || (c == 0 && (b > 0 || (b == 0 && a > 0)))) || a.abs() >= h || b.abs() >= h || c.abs() >= h {
                    continue;
                }
                let kmag = ((a * a + b * b + c * c) as f64).sqrt();
                let j = kmag.round() as usize;
                if j == 0 || j > jmax {
                    continue;
                }
                let mut w = [(0.0, 0.0); 3];
                for wi in w.iter_mut() {
                    let (x, y) = normal();
                    let (z, t) = normal();
                    *wi = (x + 0.0 * z, y + 0.0 * t);
                }
                let kh = [a as f64 / kmag, b as f64 / kmag, c as f64 / kmag];
                let dot = (w[0].0 * kh[0] + w[1].0 * kh[1] + w[2].0 * kh[2], w[0].1 * kh[0] + w[1].1 * kh[1] + w[2].1 * kh[2]);
                for i in 0..3 {
                    let (vr, vi) = (w[i].0 - dot.0 * kh[i], w[i].1 - dot.1 * kh[i]);
                    hr[i][idx(a, b, c)] = vr;
                    hi[i][idx(a, b, c)] = vi;
                    hr[i][idx(-a, -b, -c)] = vr;
                    hi[i][idx(-a, -b, -c)] = -vi;
                    energy[j] += vr * vr + vi * vi;
                }
            }
        }
    }
    // the shell energy ½ Σ|û|² over both ±n modes is Σ|v|² over one of each pair: scale to the prescription
    for kz in 0..n {
        for ky in 0..n {
            for kx in 0..n {
                let (a, b, c) = (wave(kx, n), wave(ky, n), wave(kz, n));
                if a.abs() >= h || b.abs() >= h || c.abs() >= h {
                    continue;
                }
                let j = ((a * a + b * b + c * c) as f64).sqrt().round() as usize;
                if j == 0 || j > jmax {
                    continue;
                }
                let s = (shell[j] / energy[j]).sqrt();
                for i in 0..3 {
                    hr[i][idx(a, b, c)] *= s;
                    hi[i][idx(a, b, c)] *= s;
                }
            }
        }
    }
    let mut u = [vec![], vec![], vec![]];
    for i in 0..3 {
        fft3(&mut hr[i], &mut hi[i], n, true);
        let imag = hi[i].iter().fold(0.0f64, |m, v| m.max(v.abs()));
        let real = hr[i].iter().fold(0.0f64, |m, v| m.max(v.abs()));
        assert!(imag <= 1e-10 * real.max(1e-300), "the synthesised field is not real: {imag} against {real}");
        u[i] = std::mem::take(&mut hr[i]);
    }
    u
}

/// The energy ½ Σ|û|² of the modes of each shell j = round(|n|), j = 0 … ⌈√3 n/2⌉, of a field on n³
/// cells, û the DFT divided by n³ (so Σ over all shells is ½⟨u_i u_i⟩, Parseval). m²/s².
fn shells(u: [&[f64]; 3], n: usize) -> Vec<f64> {
    let nn = n * n * n;
    let jtop = ((3.0f64).sqrt() * n as f64 / 2.0).ceil() as usize + 1;
    let mut e = vec![0.0; jtop + 1];
    for comp in u {
        let (mut re, mut im) = (comp.to_vec(), vec![0.0; nn]);
        fft3(&mut re, &mut im, n, false);
        for kz in 0..n {
            for ky in 0..n {
                for kx in 0..n {
                    let (a, b, c) = (wave(kx, n), wave(ky, n), wave(kz, n));
                    let j = ((a * a + b * b + c * c) as f64).sqrt().round() as usize;
                    let i = kx + n * (ky + n * kz);
                    e[j] += 0.5 * (re[i] * re[i] + im[i] * im[i]) / (nn as f64 * nn as f64);
                }
            }
        }
    }
    e
}

// ---------------------------------------------------------------------------------------------
// the case
// ---------------------------------------------------------------------------------------------

fn box_mesh(n: usize) -> PolyMesh {
    BlockMesh::new([n, n, n], [0.0; 3], [BOX; 3])
        .side(0, "xmin", PatchKind::Patch)
        .side(1, "xmax", PatchKind::Patch)
        .side(2, "ymin", PatchKind::Patch)
        .side(3, "ymax", PatchKind::Patch)
        .side(4, "zmin", PatchKind::Patch)
        .side(5, "zmax", PatchKind::Patch)
        .build()
        .unwrap()
}

/// Air, ν = 1.5e-5 m²/s, LES with `model` (the model's constant `constant` if given), no time
/// statistics, periodic in all three directions.
fn setup(model: SubgridModel, constant: Option<f64>) -> Setup {
    let mut s: Setup = serde_json::from_value(json!({
        "materials": [{"name": "Air", "density": 1.2, "viscosity": 1.2 * NU}],
        "physics": [{"name": "Flow", "phases": {"type": "single", "material": "Air"}, "time": "transient", "turbulence": "les", "gravity": null,
                     "wall_treatment": "all_y_plus", "initial": {"type": "uniform", "velocity": [0.0, 0.0, 0.0]}}],
        "regions": [{"name": "Box", "physics": "Flow", "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0}, "boundaries": []}]
    }))
    .unwrap();
    let mut sr = ScaleResolving {
        subgrid: model,
        statistics: Statistics::Off,
        ..ScaleResolving::default()
    };
    sr.refresh();
    if let Some(c) = constant {
        sr.constant.set(c);
    }
    s.physics.0[0].scale_resolving = Some(sr);
    for (name, a, b) in [("X", "xmin", "xmax"), ("Y", "ymin", "ymax"), ("Z", "zmin", "zmax")] {
        s.apply(SetupEdit::AddPeriodic {
            region: "Box".into(),
            pair: PeriodicPair::translation(name, &[a], &[b]),
        })
        .unwrap();
    }
    s
}

/// The cell velocities as three n³ arrays in the order of the FFT (x fastest), from the cell centres.
fn gather(s: &FvSolver, n: usize) -> [Vec<f64>; 3] {
    let h = BOX / n as f64;
    let cc = s.flow.m.mesh.cell_centres();
    let mut out = [vec![0.0; n * n * n], vec![0.0; n * n * n], vec![0.0; n * n * n]];
    for (c, x) in cc.iter().enumerate() {
        let id = |v: f64| ((v / h - 0.5).round() as usize).min(n - 1);
        let i = id(x[0]) + n * (id(x[1]) + n * id(x[2]));
        for (d, o) in out.iter_mut().enumerate() {
            o[i] = s.flow.u[d].cells[c];
        }
    }
    out
}

/// What a run records at the stations: the shell energies, the mean eddy viscosity over ν, the
/// largest Courant number, and the energy ½⟨u²⟩ and the time per step.
struct Outcome {
    n: usize,
    /// Shell energies at the stations (after the projection at the start, then at 98 and 171).
    shells: [Vec<f64>; 3],
    nut_over_nu: [f64; 3],
    max_courant: f64,
    prescribed_energy: f64,
    secs_per_step: f64,
    /// The energy ½⟨u_i u_i⟩ every few steps: (step, energy).
    history: Vec<(usize, f64)>,
    divergence_before: f64,
    divergence_after: f64,
}

/// ½⟨u_iu_i⟩ over the shells that are resolved without doubt: j = 1 … n/2 − 1.
fn resolved_energy(shell: &[f64], n: usize) -> f64 {
    shell[1..n / 2].iter().sum()
}

/// One run: the grid, the subgrid model and its constant, the convection scheme of momentum, the
/// seed of the initial phases, the time step in units of M/U0 and a uniform velocity added to the
/// whole field.
#[derive(Clone, Copy)]
struct Variant {
    n: usize,
    model: SubgridModel,
    constant: Option<f64>,
    /// The bounded central scheme (upwind at every local extremum of the velocity) instead of the
    /// plain central differencing that an LES takes (a diagnostic).
    bounded: bool,
    seed: u64,
    dt_factor: f64,
    /// A uniform velocity along x added to the start, m/s: the turbulence is the same seen from
    /// a frame that moves, so the decay of its energy must not depend on it.
    shift: f64,
    /// Outer iterations per time step (3: the solver's choice for LES).
    outer: usize,
}

impl Variant {
    fn new(n: usize, model: SubgridModel, constant: Option<f64>) -> Variant {
        Variant {
            n,
            model,
            constant,
            bounded: false,
            seed: SEED,
            dt_factor: 1.0,
            shift: 0.0,
            outer: 3,
        }
    }
}

fn run(v: Variant, label: &str) -> Outcome {
    let Variant {
        n,
        model,
        constant,
        bounded,
        seed,
        dt_factor,
        shift,
        outer,
    } = v;
    let k0 = 2.0 * PI / BOX;
    let t42 = table(STATIONS[0]);
    let mut target = vec![0.0; n / 2];
    for (j, t) in target.iter_mut().enumerate().skip(1) {
        *t = t42.e(j as f64 * k0) * k0;
    }
    let field = synthesise(n, &target, seed);
    let mut s = FvSolver::new(&setup(model, constant), "Box", box_mesh(n)).unwrap_or_else(|e| panic!("{}", e.message));
    if bounded {
        s.flow.settings.convection = ops::Convection::BoundedCentral;
    }
    println!("{label}: {}", s.name());
    let h = BOX / n as f64;
    s.flow.set_velocity(|x| {
        let id = |v: f64| ((v / h - 0.5).round() as usize).min(n - 1);
        let i = id(x[0]) + n * (id(x[1]) + n * id(x[2]));
        [field[0][i] + shift, field[1][i], field[2][i]]
    });
    let rms_div = |s: &FvSolver| {
        let d = ops::divergence(&s.flow.m, &s.flow.flux);
        let vol = s.flow.m.mesh.cell_volumes();
        (d.iter().zip(vol).map(|(d, v)| (d / v).powi(2)).sum::<f64>() / d.len() as f64).sqrt()
    };
    let divergence_before = rms_div(&s);
    s.flow.potential_start();
    let divergence_after = rms_div(&s);
    let dt = M / U0 * dt_factor;
    // steps per M/U0, so the stations stay on whole steps
    let per = (1.0 / dt_factor).round() as usize;
    let mut sh: Vec<Vec<f64>> = vec![];
    let mut nut = [0.0; 3];
    let mut history = vec![];
    let mean_nut = |s: &FvSolver| {
        let v = s.flow.turbulence.as_ref().unwrap().nut();
        v.iter().sum::<f64>() / v.len() as f64 / NU
    };
    let u = gather(&s, n);
    sh.push(shells([&u[0], &u[1], &u[2]], n));
    history.push((0, sh[0].iter().sum()));
    let at = |st: u32| (st - STATIONS[0]) as usize * per;
    let last = at(STATIONS[2]);
    let (mut max_courant, started) = (0.0f64, std::time::Instant::now());
    for step in 1..=last {
        step_coupled(&mut s, &mut [], dt, outer, 0.0).unwrap_or_else(|e| panic!("step {step}: {}", e.message));
        if let Some((co, _)) = s.courant(dt) {
            max_courant = max_courant.max(co);
        }
        if step == at(STATIONS[1]) || step == at(STATIONS[2]) || step % (8 * per) == 0 {
            let u = gather(&s, n);
            let e = shells([&u[0], &u[1], &u[2]], n);
            history.push((step / per, e.iter().sum()));
            if step == at(STATIONS[1]) {
                sh.push(e);
                nut[1] = mean_nut(&s);
            } else if step == at(STATIONS[2]) {
                sh.push(e);
                nut[2] = mean_nut(&s);
            }
        }
        if step == 1 {
            nut[0] = mean_nut(&s);
        }
    }
    let secs_per_step = started.elapsed().as_secs_f64() / last as f64;
    for d in 0..3 {
        assert!(s.flow.u[d].cells.iter().all(|v| v.is_finite()), "{label}: the velocity is not finite");
    }
    let prescribed_energy = target.iter().sum();
    Outcome {
        n,
        shells: [sh[0].clone(), sh[1].clone(), sh[2].clone()],
        nut_over_nu: nut,
        max_courant,
        prescribed_energy,
        secs_per_step,
        history,
        divergence_before,
        divergence_after,
    }
}

/// What the comparison with the experiment found, per later station (98 and 171).
struct Comparison {
    /// Resolved LES energy over the measured energy below the same wavenumber.
    energy_ratio: [f64; 2],
    /// LES energy below k over the measured, at k = 0.5, 1.0 and the cut-off (1/cm), per station.
    cumulative: [[f64; 3]; 2],
    /// The largest |E_LES/E_exp − 1| of the shells j = 2 … n/4 (the energy-containing range), per station, and the same for the shells above.
    worst_low: [f64; 2],
    worst_high: [f64; 2],
    /// The decay of the resolved energy between the stations 98 and 171 over the measured decay of the energy below the same wavenumber.
    decay_ratio: f64,
}

fn compare(o: &Outcome, label: &str) -> Comparison {
    let k0 = 2.0 * PI / BOX;
    let jmax = o.n / 2 - 1;
    // the resolved shells end at (jmax + 1/2) k0
    let k_cut = (jmax as f64 + 0.5) * k0;
    println!(
        "--- {label}: {}³ cells, cut-off (j = {jmax} shells) at {:.2} 1/cm, {:.2} s per step, largest Courant number {:.2}",
        o.n,
        k_cut / 100.0,
        o.secs_per_step,
        o.max_courant
    );
    println!(
        "    energy ½<u²> prescribed {:.4e}, after the projection {:.4e} ({:+.2} %); rms divergence of the face flux {:.2e} before, {:.2e} 1/s after the projection; mean nu_t/nu {:.1} (step 1), {:.1} (98), {:.1} (171)",
        o.prescribed_energy,
        resolved_energy(&o.shells[0], o.n),
        100.0 * (resolved_energy(&o.shells[0], o.n) / o.prescribed_energy - 1.0),
        o.divergence_before,
        o.divergence_after,
        o.nut_over_nu[0],
        o.nut_over_nu[1],
        o.nut_over_nu[2]
    );
    let mut cmp = Comparison {
        energy_ratio: [0.0; 2],
        cumulative: [[0.0; 3]; 2],
        worst_low: [0.0; 2],
        worst_high: [0.0; 2],
        decay_ratio: 0.0,
    };
    let mut energies = [(0.0, 0.0); 2];
    for (s, &st) in STATIONS.iter().enumerate().skip(1) {
        let t = table(st);
        let e = &o.shells[s];
        let k_res = resolved_energy(e, o.n);
        let k_exp = t.energy_below(k_cut);
        cmp.energy_ratio[s - 1] = k_res / k_exp;
        energies[s - 1] = (k_res, k_exp);
        println!(
            "  station {st} (t = {:.3} s): resolved energy {:.4e} m²/s² against the measured {:.4e} below {:.2} 1/cm: ratio {:.3}; total measured {:.4e}",
            (st - STATIONS[0]) as f64 * M / U0,
            k_res,
            k_exp,
            k_cut / 100.0,
            k_res / k_exp,
            t.energy_below(1e9)
        );
        for (c, kc) in [0.5, 1.0, k_cut / 100.0].into_iter().enumerate() {
            // LES shells with k_j + k0/2 <= kc, against the measured below the upper edge of the last of them
            let jj = ((kc * 100.0 / k0 - 0.5).floor() as usize).min(jmax);
            let upper = (jj as f64 + 0.5) * k0;
            let les: f64 = e[1..=jj].iter().sum();
            let exp = t.energy_below(upper);
            cmp.cumulative[s - 1][c] = les / exp;
            println!(
                "      energy below {:.2} 1/cm (shells 1 … {jj}): LES {:.4e}, measured {:.4e}, ratio {:.3}",
                upper / 100.0,
                les,
                exp,
                les / exp
            );
        }
        println!("      shell spectrum E(k) in cm³/s² (LES | measured | ratio):");
        for (j, &shell) in e.iter().enumerate().take(jmax + 1).skip(2) {
            let k = j as f64 * k0;
            if !t.covers(k) {
                continue;
            }
            let (les, exp) = (shell / k0 * 1e6, t.e(k) * 1e6);
            let r = les / exp;
            if j as f64 <= 0.5 * (o.n / 2) as f64 {
                cmp.worst_low[s - 1] = cmp.worst_low[s - 1].max((r - 1.0).abs());
            } else {
                cmp.worst_high[s - 1] = cmp.worst_high[s - 1].max((r - 1.0).abs());
            }
            println!("        k = {:.3} 1/cm (j {j:2}): {les:9.3} | {exp:9.3} | {r:.3}", k / 100.0);
        }
        println!(
            "      worst shell error: {:.1} % for j <= n/4, {:.1} % above",
            100.0 * cmp.worst_low[s - 1],
            100.0 * cmp.worst_high[s - 1]
        );
    }
    cmp.decay_ratio = (energies[1].0 / energies[0].0) / (energies[1].1 / energies[0].1);
    println!(
        "    decay of the resolved energy from station 98 to 171: LES {:.4}, measured {:.4}, ratio {:.3}",
        energies[1].0 / energies[0].0,
        energies[1].1 / energies[0].1,
        cmp.decay_ratio
    );
    cmp
}

// ---------------------------------------------------------------------------------------------
// tests
// ---------------------------------------------------------------------------------------------

#[test]
fn initialiser_fft_matches_the_discrete_fourier_transform() {
    let n = 16;
    let mut rng = Rng::new(7);
    let (re0, im0): (Vec<f64>, Vec<f64>) = (0..n).map(|_| (rng.uniform() - 0.5, rng.uniform() - 0.5)).unzip();
    let (mut re, mut im) = (re0.clone(), im0.clone());
    fft1(&mut re, &mut im);
    for k in 0..n {
        let (mut sr, mut si) = (0.0, 0.0);
        for j in 0..n {
            let (s, c) = (-2.0 * PI * (j * k) as f64 / n as f64).sin_cos();
            sr += re0[j] * c - im0[j] * s;
            si += re0[j] * s + im0[j] * c;
        }
        assert!(
            (re[k] - sr).abs() < 1e-12 && (im[k] - si).abs() < 1e-12,
            "bin {k}: ({}, {}) against ({sr}, {si})",
            re[k],
            im[k]
        );
    }
    // the 3-D transform: inverse(forward(x)) = n³ x, and Parseval's theorem
    let n = 8;
    let nn = n * n * n;
    let x: Vec<f64> = (0..nn).map(|_| rng.uniform() - 0.5).collect();
    let (mut re, mut im) = (x.clone(), vec![0.0; nn]);
    fft3(&mut re, &mut im, n, false);
    let (sx, sk): (f64, f64) = (x.iter().map(|v| v * v).sum(), re.iter().zip(&im).map(|(a, b)| a * a + b * b).sum());
    assert!((sk / nn as f64 / sx - 1.0).abs() < 1e-12, "Parseval: {sk} / {nn} against {sx}");
    fft3(&mut re, &mut im, n, true);
    for i in 0..nn {
        assert!((re[i] / nn as f64 - x[i]).abs() < 1e-12 && (im[i] / nn as f64).abs() < 1e-12);
    }
    // a single plane wave lands in its own bin
    let x: Vec<f64> = (0..nn).map(|i| (2.0 * PI * (2 * (i % n) + 3 * ((i / n) % n)) as f64 / n as f64).cos()).collect();
    let (mut re, mut im) = (x, vec![0.0; nn]);
    fft3(&mut re, &mut im, n, false);
    let at = |a: usize, b: usize, c: usize| re[a + n * (b + n * c)] / nn as f64;
    assert!(
        (at(2, 3, 0) - 0.5).abs() < 1e-12 && (at(n - 2, n - 3, 0) - 0.5).abs() < 1e-12,
        "{} {}",
        at(2, 3, 0),
        at(n - 2, n - 3, 0)
    );
}

#[test]
fn initialiser_field_has_the_prescribed_shell_spectrum_and_no_divergence() {
    let n = 32;
    let k0 = 2.0 * PI / BOX;
    let t = table(42);
    let mut target = vec![0.0; n / 2];
    for (j, v) in target.iter_mut().enumerate().skip(1) {
        *v = t.e(j as f64 * k0) * k0;
    }
    let u = synthesise(n, &target, SEED);
    let e = shells([&u[0], &u[1], &u[2]], n);
    for j in 1..n / 2 {
        assert!((e[j] / target[j] - 1.0).abs() < 1e-10, "shell {j}: {} against {}", e[j], target[j]);
    }
    // nothing beyond the last shell
    assert!(e[n / 2..].iter().all(|v| *v < 1e-12 * target.iter().sum::<f64>()));
    // the spectral divergence is zero: Σ over modes of |k·û|² against |k||û|²
    let nn = n * n * n;
    let (mut dr, mut di) = ((0..3).map(|i| u[i].clone()).collect::<Vec<_>>(), vec![vec![0.0; nn]; 3]);
    for i in 0..3 {
        fft3(&mut dr[i], &mut di[i], n, false);
    }
    let (mut num, mut den) = (0.0f64, 0.0f64);
    for kz in 0..n {
        for ky in 0..n {
            for kx in 0..n {
                let (a, b, c) = (wave(kx, n) as f64, wave(ky, n) as f64, wave(kz, n) as f64);
                let i = kx + n * (ky + n * kz);
                let (r, m) = (a * dr[0][i] + b * dr[1][i] + c * dr[2][i], a * di[0][i] + b * di[1][i] + c * di[2][i]);
                num += r * r + m * m;
                den += (a * a + b * b + c * c) * (0..3).map(|d| dr[d][i].powi(2) + di[d][i].powi(2)).sum::<f64>();
            }
        }
    }
    assert!(num <= 1e-20 * den.max(1e-300), "the field is not solenoidal: {num} against {den}");
    // the same seed gives the same field, another seed another
    let again = synthesise(n, &target, SEED);
    assert_eq!(again[0], u[0]);
    assert_ne!(synthesise(n, &target, SEED + 1)[0], u[0]);
    // the random phases give isotropic, uncorrelated components: the component energies agree to a few per cent
    let ex: Vec<f64> = (0..3).map(|i| u[i].iter().map(|v| v * v).sum::<f64>() / nn as f64).collect();
    println!("component energies <u²>, <v²>, <w²>: {:.4e} {:.4e} {:.4e}", ex[0], ex[1], ex[2]);
    let mean = (ex[0] + ex[1] + ex[2]) / 3.0;
    assert!(ex.iter().all(|v| (v / mean - 1.0).abs() < 0.1), "{ex:?}");
}

#[test]
fn initialiser_table_integrates_to_the_measured_energy() {
    // 3/2 u'² of the measured r.m.s. against the integral of the tabulated spectrum, which stops at 20 1/cm
    // (and has no entry below 0.15 or 0.2 1/cm, where the k⁴ law of the start fills in): within a few per cent
    for st in STATIONS {
        let t = table(st);
        let integral = t.energy_below(1e9);
        let measured = 1.5 * measured_rms(st).powi(2);
        println!(
            "station {st}: integral of E {integral:.4e} m²/s², 3/2 u'² {measured:.4e} m²/s² ({:+.1} %)",
            100.0 * (integral / measured - 1.0)
        );
        assert!((integral / measured - 1.0).abs() < 0.08, "station {st}: {integral} against {measured}");
    }
    // the decay: the measured energy falls as a power law of x/M (the exponent of grid turbulence is about 1.3)
    let k = |st: u32| table(st).energy_below(1e9);
    let n1 = (k(42) / k(98)).ln() / (98.0f64 / 42.0).ln();
    let n2 = (k(98) / k(171)).ln() / (171.0f64 / 98.0).ln();
    println!("decay exponents of the tabulated energy: {n1:.2} (42 to 98), {n2:.2} (98 to 171)");
    assert!(n1 > 1.1 && n1 < 1.5 && n2 > 1.1 && n2 < 1.5, "{n1} {n2}");
}

/// The solver's own projection makes the face flux of the synthesised field divergence free
/// without touching its energy-containing scales.
#[test]
fn initialiser_solvers_projection_makes_the_start_divergence_free_and_keeps_the_large_scales() {
    let n = 16;
    let k0 = 2.0 * PI / BOX;
    let t = table(42);
    let mut target = vec![0.0; n / 2];
    for (j, v) in target.iter_mut().enumerate().skip(1) {
        *v = t.e(j as f64 * k0) * k0;
    }
    let field = synthesise(n, &target, SEED);
    let mut s = FvSolver::new(&setup(SubgridModel::Wale, None), "Box", box_mesh(n)).unwrap_or_else(|e| panic!("{}", e.message));
    let h = BOX / n as f64;
    s.flow.set_velocity(|x| {
        let id = |v: f64| ((v / h - 0.5).round() as usize).min(n - 1);
        let i = id(x[0]) + n * (id(x[1]) + n * id(x[2]));
        [field[0][i], field[1][i], field[2][i]]
    });
    let rms = |s: &FvSolver| {
        let d = ops::divergence(&s.flow.m, &s.flow.flux);
        let vol = s.flow.m.mesh.cell_volumes();
        (d.iter().zip(vol).map(|(d, v)| (d / v).powi(2)).sum::<f64>() / d.len() as f64).sqrt()
    };
    let before = rms(&s);
    let e0 = shells([&field[0], &field[1], &field[2]], n);
    s.flow.potential_start();
    let after = rms(&s);
    let u = gather(&s, n);
    let e1 = shells([&u[0], &u[1], &u[2]], n);
    println!(
        "rms divergence of the face flux {before:.3e} -> {after:.3e} 1/s; energy {:.4e} -> {:.4e}",
        e0.iter().sum::<f64>(),
        e1.iter().sum::<f64>()
    );
    for j in 1..n / 2 {
        println!("  shell {j}: {:.4e} -> {:.4e} ({:+.2} %)", e0[j], e1[j], 100.0 * (e1[j] / e0[j] - 1.0));
    }
    assert!(after < 1e-6 * before, "{before} -> {after}");
    // the energy-containing shells (up to a quarter of the cut-off) change by under 1 %
    for j in 1..=n / 8 {
        assert!((e1[j] / e0[j] - 1.0).abs() < 0.01, "shell {j}: {} -> {}", e0[j], e1[j]);
    }
}

/// The bounds of the quick run (`tolerances.toml` says where each comes from). Every one is above the
/// error that was measured (in the comment) by a margin, and none is below what the data support.
///
/// They were moved out on 2026-12-18, when LES took plain central differencing for the momentum (it had the bounded central
/// scheme, which drains the resolved eddies wherever a mean flow carries them: `les_translating_vortex.rs`, and a channel at
/// Re_tau 395 that ran 69 % too fast): on this quiescent box the bounded scheme's dissipation had been compensating for a subgrid
/// model that is too weak on 32³ cells, and plain central differencing, which dissipates nothing of its own, lets the energy
/// pile up at the cut-off and the large scales decay faster than measured. The values before, with the bounded scheme (still
/// measured by the `sensitivity` diagnostic): shells 1 … 3 within 5.0 %, shells 1 … 8 within 10.5 %, all shells within 13.6 %,
/// decay within 1.9 %, single shells within 44 %.
///
/// The bound of all resolved shells was moved out again on 2026-12-25, from 35 to 42 %. Up to 0.13.0 the coupling of pressure and
/// velocity took energy from the smallest eddies too, and more the longer the step was (`Simple::old_share`): WALE gave 1.289 times the
/// measured energy at station 98 with this step, 1.319 with half of it and 1.350 with a quarter. It gave 1.358, 1.371 and 1.379 after
/// that: what the shorter steps were going to, and with that more of the pile-up that the model leaves.
///
/// The bound of single shells was moved out on 2026-12-30, from 55 to 61 %. Up to 0.14.0 the solver left out the half of the subgrid
/// stress ν_t (∇u + ∇uᵀ) that is transposed. Where the fluid turns more than it stretches, the other half alone takes more energy than the
/// whole, and that is where WALE has most of its eddy viscosity: with all of the stress it takes less, and has 1.407 times the measured energy at
/// station 98. Smagorinsky's follows the stretching and takes more: it went from 1.241 to 1.225 times.
/// Energy of the shells 1 … 3 (k below 0.39 1/cm), LES over measured, at both stations: measured at most 31.9 % (WALE, station 171).
const TOL_LARGE_SCALES: f64 = 0.40;
/// Energy of the shells 1 … 8 (k below 0.96 1/cm, about three quarters of the resolved energy): measured at most 18.5 % (WALE, station 171).
const TOL_ENERGY_CONTAINING: f64 = 0.30;
/// Energy of all the resolved shells (k below the cut-off) at both stations: measured at most 40.7 % (WALE, station 98).
const TOL_RESOLVED: f64 = 0.42;
/// The decay of that energy from station 98 to 171, LES over measured: measured at most 14.1 % (WALE; the LES decays faster).
const TOL_DECAY: f64 = 0.25;
/// Any one shell with 2 ≤ j ≤ 8: measured at most 56.4 % (WALE: the shell 8 at station 98, 37.0 % for the shell 3 at 171).
const TOL_SHELL: f64 = 0.61;

fn assert_quick_bounds(c: &Comparison, label: &str) {
    for s in 0..2 {
        let st = STATIONS[s + 1];
        assert!(
            (c.cumulative[s][0] - 1.0).abs() < TOL_LARGE_SCALES,
            "{label}, station {st}: the energy of the shells 1 to 3 is {:.3} of the measured",
            c.cumulative[s][0]
        );
        assert!(
            (c.cumulative[s][1] - 1.0).abs() < TOL_ENERGY_CONTAINING,
            "{label}, station {st}: the energy of the shells 1 to 8 is {:.3} of the measured",
            c.cumulative[s][1]
        );
        assert!(
            (c.energy_ratio[s] - 1.0).abs() < TOL_RESOLVED,
            "{label}, station {st}: the resolved energy is {:.3} of the measured",
            c.energy_ratio[s]
        );
        assert!(
            c.worst_low[s] < TOL_SHELL,
            "{label}, station {st}: a shell of the energy-containing range is off by {:.1} %",
            100.0 * c.worst_low[s]
        );
    }
    assert!(
        (c.decay_ratio - 1.0).abs() < TOL_DECAY,
        "{label}: the decay from station 98 to 171 is {:.3} of the measured",
        c.decay_ratio
    );
}

fn print_history(o: &Outcome) {
    println!(
        "    decay of the resolved energy ½<u²> in m²/s² against U0 t/M - 42: {:?}",
        o.history.iter().map(|(s, e)| (*s, (e * 1e4).round() / 1e4)).collect::<Vec<_>>()
    );
}

/// The quick run: 32³ cells, WALE (C_w 0.325) and Smagorinsky (C_s 0.17), 129 steps of M/U0. Prints
/// the spectra and the decay; asserts the bounds above.
#[test]
fn quick_32_cubed_wale_and_smagorinsky_follow_the_decay_of_the_experiment() {
    for (model, constant, label) in [
        (SubgridModel::Wale, None, "WALE (C_w 0.325)"),
        (SubgridModel::Smagorinsky, Some(0.17), "Smagorinsky (C_s 0.17)"),
    ] {
        let o = run(Variant::new(32, model, constant), label);
        let c = compare(&o, label);
        print_history(&o);
        assert!(
            o.history.windows(2).all(|w| w[1].1 <= w[0].1 * (1.0 + 1e-6)),
            "{label}: the energy of decaying turbulence must not grow"
        );
        // the start: the prescribed energy, divergence free after the projection, and the model on
        assert!(
            (resolved_energy(&o.shells[0], 32) / o.prescribed_energy - 1.0).abs() < 0.02,
            "{label}: the projection changed the start energy"
        );
        assert!(
            o.divergence_after < 1e-6 * o.divergence_before,
            "{label}: {} -> {}",
            o.divergence_before,
            o.divergence_after
        );
        assert!(o.nut_over_nu[0] > 1.0 && o.nut_over_nu[0] < 100.0, "{label}: mean nu_t/nu {}", o.nut_over_nu[0]);
        assert!(o.max_courant < 0.6, "{label}: Courant number {}", o.max_courant);
        assert_quick_bounds(&c, label);
    }
}

/// The full run for a workstation: 64³ cells, time step M/(2 U0) (Courant number 0.4), the same two
/// models. About 2.8 s per step on 4 cores, 258 steps, so some 12 minutes a model. It prints what
/// the quick run prints; until it has been run and its bounds set (see `tolerances.toml`) it asserts
/// only that the fields stay finite, the energy does not grow, and the quick run's bounds on the
/// energy of the large scales, which a finer grid must not worsen.
///
/// `cargo test --release -p fluidcraft-fv --test les_decaying_isotropic full_64 -- --ignored --nocapture`
#[test]
#[ignore = "workstation run: 64³ cells, about 25 minutes"]
fn full_64_cubed_wale_and_smagorinsky_follow_the_decay_of_the_experiment() {
    for (model, constant, label) in [
        (SubgridModel::Wale, None, "WALE (C_w 0.325)"),
        (SubgridModel::Smagorinsky, Some(0.17), "Smagorinsky (C_s 0.17)"),
    ] {
        let mut v = Variant::new(64, model, constant);
        v.dt_factor = 0.5;
        let o = run(v, label);
        let c = compare(&o, label);
        print_history(&o);
        assert!(
            o.history.windows(2).all(|w| w[1].1 <= w[0].1 * (1.0 + 1e-6)),
            "{label}: the energy of decaying turbulence must not grow"
        );
        for s in 0..2 {
            assert!(
                (c.cumulative[s][0] - 1.0).abs() < TOL_LARGE_SCALES,
                "{label}, station {}: the energy of the shells 1 to 3 is {:.3} of the measured",
                STATIONS[s + 1],
                c.cumulative[s][0]
            );
        }
    }
}

/// What the quick run's error depends on (not asserted; about 15 minutes): the same case with another
/// seed, half the time step, Smagorinsky, no explicit model (Smagorinsky with C_s = 0.001: the
/// convection scheme alone), and the bounded central scheme that LES used before it took plain
/// central differencing, with each of the two models and with none.
///
/// `cargo test --release -p fluidcraft-fv --test les_decaying_isotropic sensitivity -- --ignored --nocapture`
#[test]
#[ignore = "diagnostic: 8 runs of the quick case, about 15 minutes"]
fn sensitivity_of_the_quick_run_to_seed_time_step_model_and_convection() {
    let wale = Variant::new(32, SubgridModel::Wale, None);
    let smag = Variant::new(32, SubgridModel::Smagorinsky, Some(0.17));
    let none = Variant::new(32, SubgridModel::Smagorinsky, Some(0.001));
    let variants = [
        ("WALE, seed 1", wale),
        ("WALE, seed 2", Variant { seed: SEED + 99, ..wale }),
        ("WALE, half the time step", Variant { dt_factor: 0.5, ..wale }),
        ("Smagorinsky (C_s 0.17)", smag),
        ("no explicit model (C_s 0.001: the scheme alone)", none),
        ("WALE, bounded central differencing", Variant { bounded: true, ..wale }),
        ("Smagorinsky, bounded central differencing", Variant { bounded: true, ..smag }),
        ("no explicit model, bounded central differencing", Variant { bounded: true, ..none }),
    ];
    println!("variant | resolved energy over measured at 98, 171 | shells 1-3 at 98, 171 | shells 1-8 at 98, 171 | decay 98 to 171");
    for (label, v) in variants {
        let o = run(v, label);
        let c = compare(&o, label);
        println!(
            "SENSITIVITY {label} | {:.3}, {:.3} | {:.3}, {:.3} | {:.3}, {:.3} | {:.3}",
            c.energy_ratio[0], c.energy_ratio[1], c.cumulative[0][0], c.cumulative[1][0], c.cumulative[0][1], c.cumulative[1][1], c.decay_ratio
        );
    }
}

/// The resolved energy (shells 1 to n/2 - 1) of a run that starts with the uniform velocity `shift`
/// added, over that of the same run at rest, at the stations 98 and 171.
fn shifted_over_rest(v: Variant, shift: f64, label: &str) -> [f64; 2] {
    let rest = run(Variant { shift: 0.0, ..v }, &format!("{label}, at rest"));
    let moving = run(Variant { shift, ..v }, &format!("{label}, shifted by {shift:.2} m/s"));
    let r = |s: usize| resolved_energy(&moving.shells[s], v.n) / resolved_energy(&rest.shells[s], v.n);
    println!("  {label}: energy of the moving frame over the one at rest at 98 and 171: {:.4}, {:.4} (largest Courant number {:.2})", r(1), r(2), moving.max_courant);
    for st in [1usize, 2] {
        let per_shell: Vec<String> = (1..v.n / 2).map(|j| format!("{:.2}", moving.shells[st][j] / rest.shells[st][j])).collect();
        println!("      shells 1 ... {} at station {}: moving over rest {}", v.n / 2 - 1, STATIONS[st], per_shell.join(" "));
    }
    [r(1), r(2)]
}

/// The same shift (ten times the measured r.m.s. fluctuation) for the bounded central scheme and
/// for plain central differencing, at 16³ and 32³, with and without the explicit model (not
/// asserted; about 15 minutes). Turbulence is the same seen from a frame that moves, so the energy
/// that is left must not depend on the shift. Neither scheme passes on this under-resolved start
/// (most of the energy sits at wavelengths of 3 to 6 cells): the bounded central scheme drains it
/// (the moving frame keeps 0.5 to 0.7 of what the one at rest keeps), plain central differencing
/// keeps too much of it (1.1 to 1.6 of it), by the dispersion of the scheme, which advects the
/// short waves at the wrong speed and so changes how they interact; none of that depends on the
/// time step or on the outer iterations. The exact test of the scheme, on a vortex of 8 cells per
/// wavelength, is `les_translating_vortex.rs`. The numbers are in the README of the case.
///
/// `cargo test --release -p fluidcraft-fv --test les_decaying_isotropic galilean_shift_of -- --ignored --nocapture`
#[test]
#[ignore = "diagnostic: 16 runs, about 15 minutes"]
fn galilean_shift_of_the_quick_run_for_both_schemes() {
    let shift = 10.0 * measured_rms(STATIONS[0]);
    println!("shift {shift:.3} m/s = 10 u'; rows: grid, scheme, model | moving over rest at 98, 171");
    for n in [16usize, 32] {
        for (model, constant, mlabel) in [(SubgridModel::Wale, None, "WALE"), (SubgridModel::Smagorinsky, Some(0.001), "no explicit model")] {
            for (bounded, slabel) in [(false, "central"), (true, "bounded central")] {
                let mut v = Variant::new(n, model, constant);
                v.dt_factor = 0.5;
                v.bounded = bounded;
                let r = shifted_over_rest(v, shift, &format!("{n}^3 {slabel} {mlabel}"));
                println!("GALILEAN {n}^3 | {slabel} | {mlabel} | {:.4}, {:.4}", r[0], r[1]);
            }
        }
    }
}

/// Where the difference between a moving frame and a frame at rest comes from, for plain central
/// differencing at 16³ (not asserted; about 6 minutes): the shifted over the resting energy for
/// three time steps and for 3 and 6 outer iterations.
///
/// `cargo test --release -p fluidcraft-fv --test les_decaying_isotropic galilean_time -- --ignored --nocapture`
#[test]
#[ignore = "diagnostic: 10 runs at 16³, about 6 minutes"]
fn galilean_shift_against_time_step_and_outer_iterations() {
    let shift = 10.0 * measured_rms(STATIONS[0]);
    println!("shift {shift:.3} m/s = 10 u'; rows: dt factor, outer iterations | moving over rest at 98, 171");
    for (dt_factor, outer) in [(0.5, 3usize), (0.25, 3), (0.125, 3), (0.5, 6), (0.25, 6)] {
        let mut v = Variant::new(16, SubgridModel::Wale, None);
        v.dt_factor = dt_factor;
        v.outer = outer;
        let r = shifted_over_rest(v, shift, &format!("16^3 central WALE dt x {dt_factor}, {outer} outer"));
        println!("GALILEAN-DT {dt_factor} | {outer} | {:.4}, {:.4}", r[0], r[1]);
    }
}
