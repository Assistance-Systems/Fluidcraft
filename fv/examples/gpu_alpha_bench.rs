//! Benchmark: the VOF phase-fraction transport ([`fluidcraft_fv::vof::alpha`]) on the CPU and on the GPU, on n³
//! hexahedral meshes.
//!
//! ```text
//! WGPU_BACKEND=vulkan cargo run --release -p fluidcraft-fv --features gpu --example gpu_alpha_bench -- 24 32 48
//! ```
//!
//! Each argument `n` is a box of n³ slightly skewed hexahedra with a sphere of water carried by a uniform flow
//! (divergence free on any mesh) through inflow and outflow patches, moved `--steps` (8) steps of a time step
//! that makes the flow Courant number `--courant` (0.8). Options: `--substeps N` (the sub-steps of each
//! step: 0 follows the Courant number, the CPU's `advance`; N > 1 is `advance_substeps`, default 4), `--scheme
//! upwind|hric|cicsam` (cicsam), `--no-limiter`, `--divergent` (the u·∇α form), `--reps R` (the repetitions of each kernel
//! in the per-kernel timing, 10), `--no-cpu`, `--no-f32`, `--no-f64`, `--no-kernels`.
//!
//! Output: the device and the CPU threads, then per mesh one row for the CPU's step and one for each
//! precision of the GPU: milliseconds per step (the mean of the steps after the first, which makes the pipelines
//! and the plans of the sub-steps), the first step's, the submissions, read-backs, dispatches and buffer writes per
//! step (the device's counts, [`fluidcraft_fv::gpu::stats`]), the sub-steps, and the difference of alpha after the steps
//! from the CPU's. Then a table of the time of every kernel of a step (each run `--reps` times in one submission,
//! from the state after the steps), and the time of a step when `--reps` of them are chained in one submission with
//! no read-back (what the device costs when a flow step has the transport in its own plan). On a software device
//! (lavapipe) the times mean nothing: the point there is that the answers agree and the counts are what they should be.

use fluidcraft_fv::field::{Bc, ScalarField};
use fluidcraft_fv::gpu::{self, FvDevice, GpuAlpha, Precision};
use fluidcraft_fv::ops;
use fluidcraft_fv::vof::alpha::{self, AlphaSettings, InterfaceScheme};
use fluidcraft_fv::vof::init;
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::{BlockMesh, CellShape};
use std::collections::BTreeMap;
use std::time::Instant;

fn start(m: &FvMesh) -> ScalarField {
    let mut a = ScalarField::uniform(m, "alpha", 0.0, Bc::ZeroGradient);
    init::fill(m, &mut a, 2, |x| ((x[0] - 0.3).powi(2) + (x[1] - 0.35).powi(2) + (x[2] - 0.4).powi(2)).sqrt() < 0.2);
    for p in ["xmin", "ymin", "zmin"] {
        a.set_patch(m, p, |_| 0.0);
    }
    a.update_boundary(m, None);
    a
}

fn rel_diff(x: &[f64], y: &[f64]) -> f64 {
    let d = x.iter().zip(y).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
    d / y.iter().map(|v| v.abs()).fold(1e-300, f64::max)
}

fn main() {
    let mut sizes = Vec::new();
    let (mut steps, mut reps, mut substeps, mut courant) = (8usize, 10usize, 4usize, 0.8f64);
    let (mut cpu_on, mut f32_on, mut f64_on, mut kernels_on, mut divergent, mut limiter) = (true, true, true, true, false, true);
    let mut scheme = InterfaceScheme::Cicsam;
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
            "--substeps" => {
                substeps = val(i).parse().expect("--substeps N");
                i += 1
            }
            "--courant" => {
                courant = val(i).parse().expect("--courant C");
                i += 1
            }
            "--scheme" => {
                scheme = match val(i).as_str() {
                    "upwind" => InterfaceScheme::Upwind,
                    "hric" => InterfaceScheme::Hric,
                    "cicsam" => InterfaceScheme::Cicsam,
                    s => panic!("--scheme upwind|hric|cicsam, not {s}"),
                };
                i += 1
            }
            "--no-limiter" => limiter = false,
            "--divergent" => divergent = true,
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
        "GPU: {} (f64 {}, max binding {} MiB, {} storage buffers per stage), opened in {:.2} s; CPU threads {}; {scheme:?}, limiter {limiter}, {}, {steps} steps of flow Courant number {courant}",
        ctx.adapter_name,
        ctx.f64,
        ctx.max_binding_bytes() >> 20,
        ctx.limits.max_storage_buffers_per_shader_stage,
        t.elapsed().as_secs_f64(),
        rayon::current_num_threads(),
        if divergent { "divergent form".to_string() } else if substeps > 1 { format!("{substeps} sub-steps each") } else { "sub-steps from the Courant number".to_string() },
    );
    let settings = AlphaSettings { scheme, limiter, ..Default::default() };
    let precisions: Vec<Precision> = [(Precision::F64, f64_on && ctx.f64), (Precision::F32, f32_on)].into_iter().filter(|(_, on)| *on).map(|(p, _)| p).collect();
    println!(
        "{:>9} {:>4}  {:<10} {:>9} {:>9} {:>9} {:>8} {:>6} {:>6} {:>7} {:>7} {:>10}",
        "cells", "n", "engine", "ms/step", "1st ms", "setup s", "substeps", "submit", "reads", "dispatch", "writes", "diff"
    );
    for &n in &sizes {
        let m = FvMesh::new(BlockMesh::new([n, n, n], [0.0; 3], [1.0, 1.0, 1.0]).shape(CellShape::Hex).distort(0.1).build().unwrap());
        let nc = m.n_cells();
        let fx = ops::flux_of(&m, |_| [1.0, 0.35, 0.2]);
        let co1 = alpha::cell_courant(&m, &fx, 1.0).into_iter().fold(0.0, f64::max);
        let dt = courant / co1;
        let a0 = start(&m);
        let mut reference: Option<Vec<f64>> = None;
        if cpu_on {
            let mut a = a0.clone();
            let mut times = Vec::new();
            let mut sub = 0;
            for _ in 0..steps {
                let t = Instant::now();
                let st = if divergent { alpha::advance_divergent(&m, &mut a, &fx, dt, &settings).1 } else { alpha::advance_substeps(&m, &mut a, &fx, dt, &settings, substeps).1 };
                times.push(t.elapsed().as_secs_f64());
                sub += st.sub_cycles;
            }
            let rest = &times[1..];
            let mean = rest.iter().sum::<f64>() / rest.len().max(1) as f64;
            println!("{nc:>9} {n:>4}  {:<10} {:>9.2} {:>9.2} {:>9} {:>8.1} {:>6} {:>6} {:>7} {:>7} {:>10}", "CPU", mean * 1e3, times[0] * 1e3, "-", sub as f64 / steps as f64, "-", "-", "-", "-", "-");
            reference = Some(a.cells.clone());
        }
        for &p in &precisions {
            let t = Instant::now();
            let setup = (|| -> Result<(FvDevice, GpuAlpha), String> {
                let d = FvDevice::new(&ctx, &m, p)?;
                let fl = d.face_scalar("flux")?;
                fl.upload(&fx)?;
                let ga = GpuAlpha::new(&d, d.field_from(&a0)?, &fl, settings)?;
                Ok((d, ga))
            })();
            let (d, mut ga) = match setup {
                Ok(x) => x,
                Err(e) => {
                    println!("{nc:>9} {n:>4}  {:<10} not run: {e}", format!("GPU {p:?}"));
                    continue;
                }
            };
            let setup_s = t.elapsed().as_secs_f64();
            let mut times = Vec::new();
            let (mut sub, mut counts) = (0, gpu::stats().since(gpu::stats()));
            for s in 0..steps {
                let before = gpu::stats();
                let t = Instant::now();
                let st = if divergent { ga.advance_divergent(&d, dt) } else { ga.advance_substeps(&d, dt, substeps) }.expect("step");
                times.push(t.elapsed().as_secs_f64());
                sub += st.sub_cycles;
                if s > 0 {
                    let g = gpu::stats().since(before);
                    counts = gpu::GpuStats {
                        submits: counts.submits + g.submits,
                        packets: counts.packets + g.packets,
                        readbacks: counts.readbacks + g.readbacks,
                        passes: counts.passes + g.passes,
                        dispatches: counts.dispatches + g.dispatches,
                        writes: counts.writes + g.writes,
                    };
                }
            }
            let rest = &times[1..];
            let k = rest.len().max(1) as f64;
            let mean = rest.iter().sum::<f64>() / k;
            let diff = reference.as_ref().map(|r| rel_diff(&ga.alpha.cells.download().unwrap(), r));
            println!(
                "{nc:>9} {n:>4}  {:<10} {:>9.2} {:>9.2} {:>9.2} {:>8.1} {:>6.1} {:>6.1} {:>7.1} {:>7.1} {:>10}",
                format!("GPU {p:?}"),
                mean * 1e3,
                times[0] * 1e3,
                setup_s,
                sub as f64 / steps as f64,
                counts.submits as f64 / k,
                counts.readbacks as f64 / k,
                counts.dispatches as f64 / k,
                counts.writes as f64 / k,
                diff.map(|d| format!("{d:.2e}")).unwrap_or_else(|| "-".into())
            );
            if !kernels_on {
                continue;
            }
            // the kernels of the last step, each timed on its own from the state after the steps
            let n_enc = ga.last_substeps(divergent);
            let plan = ga.plan_advance(&d, n_enc, divergent).expect("plan");
            let saved = (ga.alpha.cells.download().unwrap(), ga.alpha.boundary.download().unwrap());
            let restore = |ga: &GpuAlpha| {
                ga.alpha.cells.upload(&saved.0).unwrap();
                ga.alpha.boundary.upload(&saved.1).unwrap();
            };
            let mut by_kernel: BTreeMap<String, (f64, usize)> = BTreeMap::new();
            for s in &plan.steps {
                let mut one = gpu::Plan::new();
                one.push(s.clone());
                for (name, t) in d.time_steps(&one, reps) {
                    let e = by_kernel.entry(name).or_insert((0.0, 0));
                    e.0 += t;
                    e.1 += 1;
                }
                restore(&ga);
            }
            let total: f64 = by_kernel.values().map(|v| v.0).sum();
            println!("          kernels of a step of {n_enc} sub-steps, {p:?}, {nc} cells (each of {reps} runs in one submission; wall time):");
            let mut rows: Vec<_> = by_kernel.into_iter().collect();
            rows.sort_by(|a, b| b.1 .0.partial_cmp(&a.1 .0).unwrap());
            for (name, (t, k)) in rows {
                println!("          {name:<16} {k:>2} x {:>9.3} ms total {:>9.3} ms  ({:.0} %)", t * 1e3 / k as f64, t * 1e3, 100.0 * t / total);
            }
            println!("          {:<16}      {:>9} total {:>9.3} ms", "the step", "", total * 1e3);
            // chained: `reps` steps in one submission, no read-back (the flux and alpha are what the steps left)
            ga.write_control(dt, substeps, divergent);
            let mut enc = d.ctx.device.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("alpha-chain") });
            for _ in 0..reps.max(1) {
                d.encode(&mut enc, &plan.steps);
            }
            let t = Instant::now();
            d.ctx.submit(enc);
            d.wait();
            let chained = t.elapsed().as_secs_f64() / reps.max(1) as f64;
            println!("          chained: {:.3} ms per step with {} steps in one submission and one wait", chained * 1e3, reps.max(1));
            restore(&ga);
        }
    }
}
