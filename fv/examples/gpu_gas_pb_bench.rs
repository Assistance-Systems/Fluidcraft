// SPDX-License-Identifier: AGPL-3.0-or-later
//! Benchmark: SIMPLEC iterations (or time steps) of the pressure-based gas, laminar or with k-ω SST, on the CPU and on the GPU, on a
//! heated square duct of n × n × 4n hexahedral cells at Mach 0.3 (a uniform inlet, a pressure outlet, walls at 330 K, the gas
//! at 300 K, a viscosity fifty times air's so that the laminar flow is steady).
//!
//! ```text
//! WGPU_BACKEND=vulkan cargo run --release -p fluidcraft-fv --features gpu --example gpu_gas_pb_bench -- 16 24 32
//! ```
//!
//! Each argument `n` is a mesh of n × n × 4n cells. Options: `--iters N` (the iterations timed, 10; one more is run first to make
//! the pipelines), `--steps N` (time steps timed instead of steady iterations, each with `--outer M` outer iterations, 4, of
//! `--dt` seconds, 1e-4, BDF2), `--turb low|all|wf` (k-ω SST with the wall treatment low y+, all y+ or wall functions, with the
//! temperature's law of the wall where the treatment has one; no turbulence model by default), `--profile` (one more iteration or step of
//! the device with every phase waited for: where the time goes), `--watch` (the device's fields are fetched after every iteration or
//! step and their ranges printed, and the run stops at the first one with a number that is not finite, saying which field and where:
//! the times of such a run include the downloads), `--no-cpu`, `--no-f32`, `--no-f64`.
//! The solvers' linear solves are the production ones (a tenth of
//! the residual for the momentum and the temperature, a hundredth for the pressure) unless `--tight` takes them to 1e-10 (1e-5 in
//! 32 bits).
//!
//! Output, per mesh: one row for the CPU's iteration and one for each precision of the GPU: milliseconds per iteration (or step),
//! the first one's (pipelines), the residuals of the last (momentum, pressure, continuity, temperature) and the difference of the
//! device's fields (velocity, pressure, temperature, density) from the CPU's after the same iterations. On a software device
//! (lavapipe) the times mean nothing: the point there is that the answers agree.

use fluidcraft_case::species::{ideal_gas_density, library_gas};
use fluidcraft_fv::density::{Compressible, Gas, Law, Temperature, VariableDensity, ViscosityLaw};
use fluidcraft_fv::gpu::{GpuSimple, Precision};
use fluidcraft_fv::ops::TimeScheme;
use fluidcraft_fv::scalar::{ScalarBc, ScalarSpec};
use fluidcraft_fv::simple::{FlowBc, Settings, Simple};
use fluidcraft_fv::solve::Controls;
use fluidcraft_fv::turbulence::{self, Inflow, Model, WallTreatment};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::PatchKind;
use std::time::Instant;

const P0: f64 = 101_325.0;
const T0: f64 = 300.0;
const T_WALL: f64 = 330.0;
const MU: f64 = 9e-4;
const PRANDTL: f64 = 0.71;
/// The solves of k and omega under `--tight` (64-bit numbers; 32-bit ones take the device's own limits).
const TIGHT_TRANSPORT: Controls = Controls { tolerance: 1e-18, rel_tol: 0.0, max_iter: 4000 };

fn make(n: usize, turbulence: Option<WallTreatment>) -> Simple {
    let air = library_gas("air").unwrap().properties;
    let (r, cp) = (air.gas_constant(), air.specific_heat);
    let rho_ref = ideal_gas_density(P0, air.molar_mass, T0);
    let gamma = cp / (cp - r);
    let u_in = 0.3 * (gamma * r * T0).sqrt();
    let width = 0.02;
    let mesh = BlockMesh::new([4 * n, n, n], [0.0; 3], [4.0 * width, width, width])
        .side(0, "inlet", PatchKind::Patch)
        .side(1, "outlet", PatchKind::Patch)
        .side(2, "walls", PatchKind::Wall)
        .side(3, "walls", PatchKind::Wall)
        .side(4, "walls", PatchKind::Wall)
        .side(5, "walls", PatchKind::Wall)
        .build()
        .unwrap();
    let bcs = [("inlet", FlowBc::inlet(move |_| [u_in, 0.0, 0.0])), ("outlet", FlowBc::Outlet(0.0)), ("walls", FlowBc::Wall([0.0; 3]))];
    let mut s = Simple::new(FvMesh::new(mesh), &bcs, Settings { nu: MU / rho_ref, alpha_u: 0.8, alpha_p: 1.0, ..Default::default() }).unwrap();
    s.set_velocity(|_| [u_in, 0.0, 0.0]);
    if let Some(treatment) = turbulence {
        let k = 1.5 * (0.05 * u_in).powi(2);
        s.enable_turbulence(Model::KOmegaSst, treatment, Inflow { k, omega: k / (50.0 * MU / rho_ref) }, &[]).unwrap();
    }
    let spec = ScalarSpec::temperature(MU / rho_ref, PRANDTL, T0).bc("inlet", ScalarBc::Value(T0)).bc("walls", ScalarBc::Value(T_WALL));
    let t = s.add_scalar(spec).unwrap();
    let law = Law::IdealGas { pressure: P0, temperature: Temperature::Scalar(t), gases: vec![Gas { scalar: None, props: air }] };
    let d = VariableDensity::new(&s.m, law, ViscosityLaw::Constant(MU), rho_ref, None);
    s.enable_variable_density(d).unwrap();
    s.enable_compressible(Compressible::new(cp, PRANDTL)).unwrap();
    s
}

/// The largest difference of `a` from `b`, relative to the largest `b`; NaN if a number of `a` is not finite (`f64::max` alone would
/// pass it over and report an agreement).
fn maxdiff(a: &[f64], b: &[f64]) -> f64 {
    let scale = b.iter().map(|v| v.abs()).fold(1e-300, f64::max);
    a.iter().zip(b).map(|(x, y)| (x - y).abs()).fold(0.0, |m: f64, d| if m.is_nan() || d.is_nan() { f64::NAN } else { m.max(d) }) / scale
}

fn fail(e: String) -> ! {
    panic!("{e}")
}

/// The device's fields: the three velocity components, the pressure, the temperature, the density ratio and, with a turbulence model,
/// the eddy viscosity.
fn device_fields(g: &GpuSimple) -> Vec<(&'static str, Vec<f64>)> {
    let u = g.velocity().unwrap_or_else(|e| fail(e));
    let mut fields: Vec<(&'static str, Vec<f64>)> = ["u", "v", "w"].into_iter().zip(u).collect();
    fields.push(("p", g.pressure().unwrap_or_else(|e| fail(e))));
    fields.push(("T", g.temperature().unwrap_or_else(|e| fail(e))));
    fields.push(("density", g.density_ratio().unwrap_or_else(|e| fail(e))));
    if let Some(t) = &g.turb {
        fields.push(("eddy viscosity", t.eddy_viscosity().unwrap_or_else(|e| fail(e))));
    }
    fields
}

/// The cell i, j, k of cell `c` on the n x n x 4n mesh of the duct (x running fastest).
fn ijk(c: usize, n: usize) -> String {
    format!("{},{},{}", c % (4 * n), c / (4 * n) % n, c / (4 * n * n))
}

/// The range of a list of numbers.
fn range(v: &[f64]) -> String {
    let (lo, hi) = v.iter().filter(|x| x.is_finite()).fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), &x| (lo.min(x), hi.max(x)));
    format!("[{lo:.3e}, {hi:.3e}]")
}

/// The range of each field with the cells (i, j, k) of its smallest and largest value and, where numbers are not finite, how many and
/// where the first is, on the n x n x 4n mesh of the duct with x running fastest. The second is whether any field has such a number.
fn describe(fields: &[(&str, Vec<f64>)], n: usize) -> (String, bool) {
    let (mut text, mut bad) = (String::new(), false);
    for (name, v) in fields {
        let finite = || v.iter().enumerate().filter(|(_, x)| x.is_finite());
        let lo = finite().min_by(|a, b| a.1.total_cmp(b.1)).map(|(c, x)| (c, *x));
        let hi = finite().max_by(|a, b| a.1.total_cmp(b.1)).map(|(c, x)| (c, *x));
        if let (Some((cl, lo)), Some((ch, hi))) = (lo, hi) {
            text += &format!(" {name} [{lo:.3e} at ({}), {hi:.3e} at ({})]", ijk(cl, n), ijk(ch, n));
        }
        if let Some(c) = v.iter().position(|x| !x.is_finite()) {
            bad = true;
            text += &format!(" {name} NOT FINITE in {} cells, the first at ({})", v.iter().filter(|x| !x.is_finite()).count(), ijk(c, n));
        }
    }
    (text, bad)
}

fn main() {
    let mut sizes = Vec::new();
    let (mut iters, mut steps, mut outer, mut dt) = (10usize, 0usize, 4usize, 1e-4f64);
    let (mut cpu_on, mut f32_on, mut f64_on, mut tight) = (true, true, true, false);
    let mut turbulence = None;
    let (mut profile, mut watch) = (false, false);
    let v: Vec<String> = std::env::args().skip(1).collect();
    let mut i = 0;
    while i < v.len() {
        let val = |i: usize| v.get(i + 1).cloned().unwrap_or_default();
        match v[i].as_str() {
            "--iters" => {
                iters = val(i).parse().expect("--iters N");
                i += 1
            }
            "--steps" => {
                steps = val(i).parse().expect("--steps N");
                i += 1
            }
            "--outer" => {
                outer = val(i).parse().expect("--outer M");
                i += 1
            }
            "--dt" => {
                dt = val(i).parse().expect("--dt SECONDS");
                i += 1
            }
            "--turb" => {
                turbulence = Some(match val(i).as_str() {
                    "low" => WallTreatment::LowYPlus,
                    "all" => WallTreatment::AllYPlus,
                    "wf" => WallTreatment::WallFunctions,
                    other => panic!("--turb low, all or wf, not {other}"),
                });
                i += 1
            }
            "--tight" => tight = true,
            "--profile" => profile = true,
            "--watch" => watch = true,
            "--no-cpu" => cpu_on = false,
            "--no-f32" => f32_on = false,
            "--no-f64" => f64_on = false,
            n => sizes.push(n.parse::<usize>().unwrap_or_else(|_| panic!("a mesh size, not {n}"))),
        }
        i += 1;
    }
    if sizes.is_empty() {
        sizes = vec![16, 24];
    }
    let transient = steps > 0;
    let unit = if transient { "step" } else { "iteration" };
    println!("{} CPU threads", std::thread::available_parallelism().map(|n| n.get()).unwrap_or(1));
    for &n in &sizes {
        let cells = 4 * n * n * n;
        println!(
            "\nheated duct of {n} x {n} x {} = {cells} cells{}, {}",
            4 * n,
            turbulence.map_or(String::new(), |t| format!(" with k-omega SST ({t:?})")),
            if transient { format!("{steps} steps of {dt} s with {outer} outer iterations (BDF2)") } else { format!("{iters} iterations") }
        );
        let prepare = |p: Option<Precision>| {
            let mut s = make(n, turbulence);
            if transient {
                s.start_transient(dt, TimeScheme::Bdf2);
            }
            if tight {
                let c = if p == Some(Precision::F32) {
                    Controls { tolerance: 1e-5, rel_tol: 0.0, max_iter: 3000 }
                } else {
                    Controls { tolerance: 1e-10, rel_tol: 0.0, max_iter: 3000 }
                };
                s.linear.momentum = c;
                s.linear.pressure = c;
                s.linear.scalar = c;
            }
            s
        };
        let count = if transient { steps } else { iters };
        // the CPU
        let mut reference = prepare(None);
        let mut cpu_ms = f64::NAN;
        if cpu_on {
            let t = Instant::now();
            let mut first = 0.0;
            let mut last = None;
            let mut run = || {
                for k in 0..=count {
                    let t0 = Instant::now();
                    if transient {
                        last = Some(reference.step(outer, 0.0).last);
                    } else {
                        last = Some(reference.iterate());
                    }
                    if k == 0 {
                        first = t0.elapsed().as_secs_f64();
                    }
                }
            };
            // (with `--tight` the equations of k and omega are solved as tightly as the device's)
            if tight {
                turbulence::with_transport_controls(TIGHT_TRANSPORT, &mut run);
            } else {
                run();
            }
            cpu_ms = 1e3 * (t.elapsed().as_secs_f64() - first) / count as f64;
            let r = last.unwrap();
            println!(
                "  CPU        {cpu_ms:9.2} ms per {unit} (first {:.1} ms); residuals u {:.2e} p {:.2e} continuity {:.2e} T {:.2e}",
                1e3 * first,
                r.u[0],
                r.p,
                r.continuity,
                r.scalars
            );
        }
        let ctx = match fluidcraft_fv::gpu::context() {
            Ok(c) => c,
            Err(e) => {
                println!("  no GPU adapter: {e}");
                continue;
            }
        };
        println!("  device: {} (f64 {})", ctx.adapter_name, ctx.f64);
        for p in [Precision::F32, Precision::F64] {
            if (p == Precision::F32 && !f32_on) || (p == Precision::F64 && (!f64_on || !ctx.f64)) {
                continue;
            }
            let s = prepare(Some(p));
            let mut g = match GpuSimple::new(&ctx, &s, p) {
                Ok(g) => g,
                Err(e) => {
                    println!("  GPU {p:?}: {e}");
                    continue;
                }
            };
            if let (true, Some(t)) = (tight, g.turb.as_mut()) {
                t.controls = if p == Precision::F32 { Controls { tolerance: 1e-7, rel_tol: 0.0, max_iter: 400 } } else { TIGHT_TRANSPORT };
            }
            let t = Instant::now();
            let mut first = 0.0;
            let mut last = None;
            let mut t_prev = if watch { g.temperature().unwrap_or_else(|e| fail(e)) } else { Vec::new() };
            let mut failed = None;
            for k in 0..=count {
                let t0 = Instant::now();
                let made = if transient { g.step(outer, 0.0).map(|r| r.last) } else { g.try_iterate() };
                match made {
                    Ok(r) => last = Some(r),
                    Err(e) => {
                        failed = Some(format!("the {unit} {k} failed: {e}"));
                        break;
                    }
                }
                if k == 0 {
                    first = t0.elapsed().as_secs_f64();
                }
                if watch {
                    let r = last.as_ref().unwrap();
                    let fields = device_fields(&g);
                    let (text, bad) = describe(&fields, n);
                    println!("    {unit} {k}: residuals u {:.2e} p {:.2e} continuity {:.2e} T {:.2e};{text}", r.u[0], r.p, r.continuity, r.scalars);
                    let t_now = fields.iter().find(|(name, _)| *name == "T").map(|(_, v)| v.clone()).unwrap();
                    if !bad {
                        // the temperature's solve against the matrix it solved: the residual it left, and the one it started from
                        let a = g.temperature_matrix().unwrap_or_else(|e| fail(e));
                        let l1 = |v: Vec<f64>| v.iter().map(|x| x.abs()).sum::<f64>();
                        let (after, before) = (l1(a.residual(&reference.m, &t_now)), l1(a.residual(&reference.m, &t_prev)));
                        println!(
                            "      temperature equation: {:?}; residual of the solution {after:.3e}, of the start {before:.3e}, ratio {:.2e}; matrix diagonal {} upper {} lower {} source {}",
                            g.temperature_solve(),
                            after / before,
                            range(&a.diag),
                            range(&a.upper),
                            range(&a.lower),
                            range(&a.source)
                        );
                    }
                    t_prev = t_now;
                    if bad {
                        println!("    stopped at the first {unit} with a number that is not finite");
                        break;
                    }
                }
            }
            if let Some(why) = failed {
                println!("  GPU {p:?}   {why}");
                continue;
            }
            let ms = 1e3 * (t.elapsed().as_secs_f64() - first) / count as f64;
            let r = last.unwrap();
            let mut line = format!(
                "  GPU {p:?}   {ms:9.2} ms per {unit} (first {:.1} ms); residuals u {:.2e} p {:.2e} continuity {:.2e} T {:.2e}",
                1e3 * first,
                r.u[0],
                r.p,
                r.continuity,
                r.scalars
            );
            if !(r.u[0].is_finite() && r.p.is_finite() && r.continuity.is_finite() && r.scalars.is_finite()) {
                line += "; NOT FINITE, so no speed-up (--watch finds the first iteration with a number that is not finite)";
            } else if cpu_on {
                let u = g.velocity().unwrap();
                let du = maxdiff(&u[0], &reference.u[0].cells);
                let dp = maxdiff(&g.pressure().unwrap(), &reference.p.cells);
                let dt_ = maxdiff(&g.temperature().unwrap(), &reference.scalars[0].field.cells);
                let dr = maxdiff(&g.density_ratio().unwrap(), &reference.density.as_ref().unwrap().cells);
                line += &format!("; speed-up {:.1}x; fields differ from the CPU's: u {du:.1e} p {dp:.1e} T {dt_:.1e} density {dr:.1e}", cpu_ms / ms);
            }
            let falls = g.temperature_sweep_falls();
            if falls > 0 {
                line += &format!("; the temperature's BiCGStab lost the thread {falls} times (Jacobi sweeps took over)");
            }
            println!("{line}");
            if profile {
                // one more iteration (or step) with every phase waited for
                g.profile = true;
                if transient {
                    g.step(outer, 0.0).unwrap_or_else(|e| panic!("{e}"));
                } else {
                    g.iterate();
                }
                g.profile = false;
                let (ph, info) = (g.phase_times(), g.last_iteration());
                println!(
                    "    phases (ms, of the last {}): momentum matrices {:.2}, momentum solves {:.2}, HbyA {:.2}, pressure matrices {:.2}, pressure solves {:.2}, correction {:.2}, turbulence {:.2}; linear iterations momentum {:?} pressure {:?}",
                    if transient { "outer iteration" } else { "iteration" },
                    1e3 * ph.momentum_assembly,
                    1e3 * ph.momentum_solve,
                    1e3 * ph.coefficients,
                    1e3 * ph.pressure_assembly,
                    1e3 * ph.pressure_solve,
                    1e3 * ph.correction,
                    1e3 * ph.turbulence,
                    info.momentum_iterations,
                    &info.pressure_iterations[..info.pressure_solves]
                );
            }
        }
    }
}
