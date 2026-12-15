//! Benchmark: scalar transport (convection, diffusion and the time term, one BiCGStab solve per step)
//! on the CPU and on the GPU, on n³ hexahedral meshes.
//!
//! ```text
//! WGPU_BACKEND=vulkan cargo run --release -p fluidcraft-fv --features gpu --example gpu_transport_bench -- 16 24 32
//! ```
//!
//! Each argument `n` is a box of n³ hexahedra with slightly skewed inner points (so the non-orthogonal
//! correction and the limited-linear scheme have work to do), a pulse carried by a uniform flow and
//! diffused, solved from `--steps` (10) steps of 0.01. Options: `--steps N`, `--scheme
//! upwind|central|linear-upwind|limited|bounded` (limited linear), `--rel-tol R` (0.05, the CPU
//! scalar solve's; `0` with `--tol 1e-14` for tight solves), `--tol T`, `--reps R` (the repetitions of
//! each kernel in the per-kernel timing, 20), `--no-cpu`, `--no-f32`, `--no-f64`, `--no-kernels`.
//!
//! Output: the device and the CPU threads, then per mesh one row for the CPU's step and one for each
//! precision of the GPU: milliseconds per step (the mean of the steps after the first, which makes the
//! pipelines), the first step's, the solver's iterations per step, and the difference of the field after
//! the steps from the CPU's (relative to its largest entry; with the loose default solve this is the
//! solves' tolerance, not the operators' round-off: see `--tol`). The CPU's step is split into the
//! gradients and boundary values, the matrix and the solve; the GPU's into the same by submission (the
//! matrix part is one submission, the solve waits for the convergence scalars), and a table gives the time of every
//! kernel of a step (each run `--reps` times in one submission, so submission overhead is spread out).
//! On a software device (lavapipe) the times mean nothing: the point there is that the answers agree.

use fluidcraft_fv::field::{Bc, ScalarField};
use fluidcraft_fv::gpu::{self, FvDevice, Precision, Transport, TransportOptions};
use fluidcraft_fv::grad;
use fluidcraft_fv::ops::{self, Convection, TimeScheme};
use fluidcraft_fv::solve::{self, Controls};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::{BlockMesh, CellShape};
use std::collections::BTreeMap;
use std::time::Instant;

fn pulse(x: [f64; 3]) -> f64 {
    (-((x[0] - 0.3).powi(2) + (x[1] - 0.45).powi(2) + (x[2] - 0.5).powi(2)) / 0.02).exp()
}

fn pulse_field(m: &FvMesh) -> ScalarField {
    let mut phi = ScalarField::uniform(m, "phi", 0.0, Bc::ZeroGradient);
    let cc = m.mesh.cell_centres();
    phi.cells = (0..m.n_cells()).map(|c| pulse(cc[c])).collect();
    phi.set_patch(m, "xmin", |_| 0.0);
    let g = grad::least_squares(m, &phi);
    phi.update_boundary(m, Some(&g));
    phi
}

fn rel_diff(x: &[f64], y: &[f64]) -> f64 {
    let d = x.iter().zip(y).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
    d / y.iter().map(|v| v.abs()).fold(1e-300, f64::max)
}

/// One transient step on the CPU as the scalar solve does it; the seconds of the gradients and boundary
/// values, the matrix and the solve.
#[allow(clippy::too_many_arguments)]
fn cpu_step(m: &FvMesh, phi: &mut ScalarField, fx: &[f64], gm: &[f64], dt: f64, scheme: Convection, ctl: &Controls) -> (solve::SolveInfo, [f64; 3]) {
    let t0 = Instant::now();
    let g = grad::least_squares(m, phi);
    phi.update_boundary(m, Some(&g));
    phi.store_old();
    let g = grad::least_squares(m, phi);
    let gl = grad::cell_limited(m, phi, &g);
    let t1 = Instant::now();
    let mut a = ops::convection(m, fx, phi, scheme, Some(&gl));
    a.add(&ops::laplacian(m, gm, phi, Some(&g)));
    a.add(&ops::ddt(m, phi, dt, TimeScheme::Euler, 1.0));
    let t2 = Instant::now();
    let mut x = phi.cells.clone();
    let info = solve::bicgstab(&a, m, &mut x, ctl);
    phi.cells = x;
    let g = grad::least_squares(m, phi);
    phi.update_boundary(m, Some(&g));
    let t3 = Instant::now();
    (info, [(t1 - t0).as_secs_f64(), (t2 - t1).as_secs_f64(), (t3 - t2).as_secs_f64()])
}

fn main() {
    let mut sizes = Vec::new();
    let (mut steps, mut reps) = (10usize, 20usize);
    let (mut cpu_on, mut f32_on, mut f64_on, mut kernels_on) = (true, true, true, true);
    let mut scheme = Convection::LimitedLinear;
    let mut ctl = TransportOptions::default().controls;
    let v: Vec<String> = std::env::args().skip(1).collect();
    let mut i = 0;
    while i < v.len() {
        let val = |i: usize| v.get(i + 1).cloned().unwrap_or_default();
        match v[i].as_str() {
            "--steps" => {
                steps = val(i).parse().expect("--steps N");
                i += 1
            }
            "--reps" => {
                reps = val(i).parse().expect("--reps R");
                i += 1
            }
            "--tol" => {
                ctl.tolerance = val(i).parse().expect("--tol T");
                i += 1
            }
            "--rel-tol" => {
                ctl.rel_tol = val(i).parse().expect("--rel-tol R");
                i += 1
            }
            "--scheme" => {
                scheme = match val(i).as_str() {
                    "upwind" => Convection::Upwind,
                    "central" => Convection::Central,
                    "linear-upwind" => Convection::LinearUpwind,
                    "limited" => Convection::LimitedLinear,
                    "bounded" => Convection::BoundedCentral,
                    s => panic!("--scheme upwind|central|linear-upwind|limited|bounded, not {s}"),
                };
                i += 1
            }
            "--no-cpu" => cpu_on = false,
            "--no-f32" => f32_on = false,
            "--no-f64" => f64_on = false,
            "--no-kernels" => kernels_on = false,
            n => sizes.push(n.parse::<usize>().unwrap_or_else(|_| panic!("a box size, not {n}"))),
        }
        i += 1;
    }
    if sizes.is_empty() {
        sizes = vec![16, 24, 32];
    }
    let t = Instant::now();
    let ctx = match gpu::context() {
        Ok(c) => c,
        Err(e) => {
            println!("no GPU device ({e}); nothing to compare. Try WGPU_BACKEND=vulkan.");
            return;
        }
    };
    println!(
        "GPU: {} (f64 {}, max binding {} MiB, {} storage buffers per stage), opened in {:.2} s; CPU threads {}; {scheme:?}, {steps} steps of 0.01, solver tolerance {:e}, relative {}",
        ctx.adapter_name,
        ctx.f64,
        ctx.max_binding_bytes() >> 20,
        ctx.limits.max_storage_buffers_per_shader_stage,
        t.elapsed().as_secs_f64(),
        rayon::current_num_threads(),
        ctl.tolerance,
        ctl.rel_tol
    );
    let precisions: Vec<Precision> = [(Precision::F64, f64_on && ctx.f64), (Precision::F32, f32_on)].into_iter().filter(|(_, on)| *on).map(|(p, _)| p).collect();
    let dt = 0.01;
    println!("{:>9} {:>4}  {:<10} {:>9} {:>9} {:>9} {:>7} {:>10}   {}", "cells", "n", "engine", "ms/step", "1st ms", "setup s", "iters", "diff", "split per step (ms)");
    for &n in &sizes {
        let m = FvMesh::new(BlockMesh::new([n, n, n], [0.0; 3], [1.0, 1.0, 1.0]).shape(CellShape::Hex).distort(0.1).build().unwrap());
        let nc = m.n_cells();
        let fx = ops::flux_of(&m, |_| [1.0, 0.4, 0.1]);
        let gm = vec![2e-3; m.mesh.n_faces()];
        let mut reference: Option<Vec<f64>> = None;
        if cpu_on {
            let mut phi = pulse_field(&m);
            let mut times = Vec::new();
            let mut iters = 0;
            let mut parts = [0.0; 3];
            for s in 0..steps {
                let t = Instant::now();
                let (info, p) = cpu_step(&m, &mut phi, &fx, &gm, dt, scheme, &ctl);
                times.push(t.elapsed().as_secs_f64());
                iters += info.iterations;
                if s > 0 {
                    for k in 0..3 {
                        parts[k] += p[k];
                    }
                }
            }
            let rest = &times[1..];
            let mean = rest.iter().sum::<f64>() / rest.len().max(1) as f64;
            let k = rest.len().max(1) as f64;
            println!(
                "{nc:>9} {n:>4}  {:<10} {:>9.2} {:>9.2} {:>9} {:>7.1} {:>10}   gradients {:.2}, matrix {:.2}, solve {:.2}",
                "CPU",
                mean * 1e3,
                times[0] * 1e3,
                "-",
                iters as f64 / steps as f64,
                "-",
                parts[0] / k * 1e3,
                parts[1] / k * 1e3,
                parts[2] / k * 1e3
            );
            reference = Some(phi.cells.clone());
        }
        for &p in &precisions {
            let t = Instant::now();
            let setup = (|| -> Result<(FvDevice, Transport), String> {
                let d = FvDevice::new(&ctx, &m, p)?;
                let (fl, ga) = (d.face_scalar("flux")?, d.face_scalar("gamma")?);
                fl.upload(&fx)?;
                ga.upload(&gm)?;
                let phi = d.field_from(&pulse_field(&m))?;
                let tr = Transport::new(&d, phi, &fl, &ga, None, TransportOptions { scheme, controls: ctl, ..Default::default() })?;
                Ok((d, tr))
            })();
            let (mut d, mut tr) = match setup {
                Ok(x) => x,
                Err(e) => {
                    println!("{nc:>9} {n:>4}  {:<10} not run: {e}", format!("GPU {p:?}"));
                    continue;
                }
            };
            let setup_s = t.elapsed().as_secs_f64();
            let mut times = Vec::new();
            let mut iters = 0;
            for _ in 0..steps {
                let t = Instant::now();
                let info = tr.step(&mut d, dt).expect("step");
                // the step waited for the solver's scalars; the boundary update behind it is queued:
                // wait for it too, so that the step's time is the whole of it
                d.wait();
                times.push(t.elapsed().as_secs_f64());
                iters += info.iterations;
            }
            let rest = &times[1..];
            let mean = rest.iter().sum::<f64>() / rest.len().max(1) as f64;
            let diff = reference.as_ref().map(|r| rel_diff(&tr.phi.cells.download().unwrap(), r));
            // the split: the plans that run before the solve, timed one kernel at a time
            let parts: Vec<(&str, f64)> = tr.plans().iter().map(|(name, plan)| (*name, d.time_steps(plan, reps.min(3)).iter().map(|(_, t)| t).sum::<f64>())).collect();
            let split = parts.iter().map(|(k, t)| format!("{k} {:.2}", t * 1e3)).collect::<Vec<_>>().join(", ");
            println!(
                "{nc:>9} {n:>4}  {:<10} {:>9.2} {:>9.2} {:>9.2} {:>7.1} {:>10}   {split}, solve = the rest",
                format!("GPU {p:?}"),
                mean * 1e3,
                times[0] * 1e3,
                setup_s,
                iters as f64 / steps as f64,
                diff.map(|d| format!("{d:.2e}")).unwrap_or_else(|| "-".into())
            );
            if kernels_on {
                let mut by_kernel: BTreeMap<String, (f64, usize)> = BTreeMap::new();
                for (_, plan) in tr.plans() {
                    for (name, t) in d.time_steps(plan, reps) {
                        let e = by_kernel.entry(name).or_insert((0.0, 0));
                        e.0 += t;
                        e.1 += 1;
                    }
                }
                let total: f64 = by_kernel.values().map(|v| v.0).sum();
                println!("          kernels of a step, {p:?}, {nc} cells (each of {reps} runs in one submission; wall time):");
                let mut rows: Vec<_> = by_kernel.into_iter().collect();
                rows.sort_by(|a, b| b.1 .0.partial_cmp(&a.1 .0).unwrap());
                for (name, (t, k)) in rows {
                    println!("          {name:<16} {k:>2} x {:>9.3} ms total {:>9.3} ms  ({:.0} %)", t * 1e3 / k as f64, t * 1e3, 100.0 * t / total);
                }
                println!("          {:<16}      {:>9} total {:>9.3} ms", "all but the solve", "", total * 1e3);
            }
        }
    }
}
