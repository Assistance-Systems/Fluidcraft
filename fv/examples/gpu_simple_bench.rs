//! Benchmark: SIMPLEC iterations of a laminar incompressible flow on the CPU and on the GPU, on n³
//! hexahedral meshes.
//!
//! ```text
//! WGPU_BACKEND=vulkan cargo run --release -p fluidcraft-fv --features gpu --example gpu_simple_bench -- 16 24 32
//! ```
//!
//! Each argument `n` is a mesh of n³ cells. `--case cavity` (default) is the lid-driven cube at
//! Re 100; `--case channel` a duct four times as long as it is wide with a uniform inlet, walls and a
//! pressure outlet (Re 100 on the width). Options: `--iters N` (the iterations timed, 10; one more
//! is run first to make the pipelines and the AMG hierarchy), `--tight` (both solvers take every linear
//! solve to a normalised residual of 1e-10, 1e-5 in 32 bits, instead of the case's production controls
//! of a tenth for momentum and a hundredth for pressure), `--reps R` (repetitions of each kernel in the
//! per-kernel timing, 20), `--no-cpu`, `--no-f32`, `--no-f64`, `--no-kernels`, `--unfused` (the
//! solvers' programs without the fused Krylov kernels and the fused coarse part of the AMG cycle: the
//! dispatch counts of the unfused programs, for comparison; the answers are the same).
//!
//! Output: the device and the CPU threads, then per mesh one row for the CPU's iteration and one for each
//! precision of the GPU: milliseconds per iteration (the mean over the timed iterations), the first
//! iteration's (pipelines, hierarchy), the linear iterations of the last (momentum x, y, z / pressure
//! correctors), the continuity residual, and the difference of the fields after the iterations from the
//! CPU's. The device's iteration is split into its phases (each waited for, in one extra iteration), and a
//! table gives the time of every kernel of the iteration's plans (each run `--reps` times in one
//! submission so that the cost of a submission is spread out; the solves are the rest). On a software
//! device (lavapipe) the times mean nothing: the point there is that the answers agree.

use fluidcraft_fv::gpu::{self, GpuSimple, Precision};
use fluidcraft_fv::simple::{FlowBc, Settings, Simple};
use fluidcraft_fv::solve::{Controls, SymSolver};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::PatchKind;
use std::collections::BTreeMap;
use std::time::Instant;

#[derive(Clone, Copy, PartialEq)]
enum Case {
    Cavity,
    Channel,
}

fn make(case: Case, n: usize) -> Simple {
    match case {
        Case::Cavity => {
            let mesh = BlockMesh::new([n, n, n], [0.0; 3], [1.0; 3])
                .side(0, "walls", PatchKind::Wall)
                .side(1, "walls", PatchKind::Wall)
                .side(2, "walls", PatchKind::Wall)
                .side(3, "lid", PatchKind::Wall)
                .side(4, "walls", PatchKind::Wall)
                .side(5, "walls", PatchKind::Wall)
                .build()
                .unwrap();
            let bcs = [("walls", FlowBc::Wall([0.0; 3])), ("lid", FlowBc::Wall([1.0, 0.0, 0.0]))];
            Simple::new(FvMesh::new(mesh), &bcs, Settings { nu: 0.01, alpha_u: 0.7, ..Default::default() }).unwrap()
        }
        Case::Channel => {
            let mesh = BlockMesh::new([n, n, n], [0.0; 3], [4.0, 1.0, 1.0])
                .side(0, "inlet", PatchKind::Patch)
                .side(1, "outlet", PatchKind::Patch)
                .side(2, "walls", PatchKind::Wall)
                .side(3, "walls", PatchKind::Wall)
                .side(4, "walls", PatchKind::Wall)
                .side(5, "walls", PatchKind::Wall)
                .build()
                .unwrap();
            let bcs = [("inlet", FlowBc::inlet(|_| [1.0, 0.0, 0.0])), ("outlet", FlowBc::Outlet(0.0)), ("walls", FlowBc::Wall([0.0; 3]))];
            Simple::new(FvMesh::new(mesh), &bcs, Settings { nu: 0.01, alpha_u: 0.7, ..Default::default() }).unwrap()
        }
    }
}

fn maxdiff(a: &[f64], b: &[f64]) -> f64 {
    let scale = b.iter().map(|v| v.abs()).fold(1e-300, f64::max);
    a.iter().zip(b).map(|(x, y)| (x - y).abs()).fold(0.0, f64::max) / scale
}

fn main() {
    let mut sizes = Vec::new();
    let (mut iters, mut reps) = (10usize, 20usize);
    let (mut cpu_on, mut f32_on, mut f64_on, mut kernels_on, mut tight) = (true, true, true, true, false);
    let mut case = Case::Cavity;
    let mut unfused = false;
    let v: Vec<String> = std::env::args().skip(1).collect();
    let mut i = 0;
    while i < v.len() {
        let val = |i: usize| v.get(i + 1).cloned().unwrap_or_default();
        match v[i].as_str() {
            "--iters" => {
                iters = val(i).parse().expect("--iters N");
                i += 1
            }
            "--reps" => {
                reps = val(i).parse().expect("--reps R");
                i += 1
            }
            "--case" => {
                case = match val(i).as_str() {
                    "cavity" => Case::Cavity,
                    "channel" => Case::Channel,
                    s => panic!("--case cavity|channel, not {s}"),
                };
                i += 1
            }
            "--tight" => tight = true,
            "--no-cpu" => cpu_on = false,
            "--no-f32" => f32_on = false,
            "--no-f64" => f64_on = false,
            "--no-kernels" => kernels_on = false,
            "--unfused" => unfused = true,
            n => sizes.push(n.parse::<usize>().unwrap_or_else(|_| panic!("a mesh size, not {n}"))),
        }
        i += 1;
    }
    if sizes.is_empty() {
        sizes = vec![12, 16, 24];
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
        "GPU: {} (f64 {}, max binding {} MiB, {} storage buffers per stage), opened in {:.2} s; CPU threads {}; {} case, {iters} iterations timed after the first, linear solves {}",
        ctx.adapter_name,
        ctx.f64,
        ctx.max_binding_bytes() >> 20,
        ctx.limits.max_storage_buffers_per_shader_stage,
        t.elapsed().as_secs_f64(),
        rayon::current_num_threads(),
        if case == Case::Cavity { "cavity" } else { "channel" },
        if tight { "tight" } else { "with the production controls" }
    );
    let precisions: Vec<Precision> = [(Precision::F64, f64_on && ctx.f64), (Precision::F32, f32_on)].into_iter().filter(|(_, on)| *on).map(|(p, _)| p).collect();
    println!("{:>9} {:>4}  {:<10} {:>10} {:>10} {:>9} {:>14} {:>10} {:>10}   {}", "cells", "n", "engine", "ms/iter", "1st ms", "setup s", "linear iters", "continuity", "diff", "split per iteration (ms)");
    for &n in &sizes {
        let controls = |p: Option<Precision>| match (tight, p) {
            (false, _) => None,
            (true, Some(Precision::F32)) => Some(Controls { tolerance: 1e-5, rel_tol: 0.0, max_iter: 3000 }),
            (true, _) => Some(Controls { tolerance: 1e-10, rel_tol: 0.0, max_iter: 3000 }),
        };
        let mut reference: Option<(Vec<Vec<f64>>, Vec<f64>)> = None;
        let nc = n * n * n;
        if cpu_on {
            let mut s = make(case, n);
            if let Some(c) = controls(None) {
                s.linear.momentum = c;
                s.linear.pressure = c;
            }
            let mut times = Vec::new();
            let mut last = None;
            for _ in 0..=iters {
                let t = Instant::now();
                last = Some(fluidcraft_fv::solve::with_sym_solver(SymSolver::Auto, || s.iterate()));
                times.push(t.elapsed().as_secs_f64());
            }
            let rest = &times[1..];
            let mean = rest.iter().sum::<f64>() / rest.len().max(1) as f64;
            println!(
                "{nc:>9} {n:>4}  {:<10} {:>10.2} {:>10.2} {:>9} {:>14} {:>10.1e} {:>10}",
                "CPU",
                mean * 1e3,
                times[0] * 1e3,
                "-",
                "-",
                last.unwrap().continuity,
                "-"
            );
            reference = Some(((0..3).map(|i| s.u[i].cells.clone()).collect(), s.p.cells.clone()));
        }
        for &p in &precisions {
            let t = Instant::now();
            let mut s = make(case, n);
            if let Some(c) = controls(Some(p)) {
                s.linear.momentum = c;
                s.linear.pressure = c;
            }
            let mut g = match GpuSimple::new(&ctx, &s, p) {
                Ok(g) => g,
                Err(e) => {
                    println!("{nc:>9} {n:>4}  {:<10} not run: {e}", format!("GPU {p:?}"));
                    continue;
                }
            };
            if unfused {
                g.dev.set_fuse(gpu::Fuse { krylov: false, coarse_rows: 0 });
            }
            let setup = t.elapsed().as_secs_f64();
            let mut times = Vec::new();
            let mut last = None;
            let mut host = gpu::GpuStats::default();
            for k in 0..=iters {
                let before = gpu::stats();
                let t = Instant::now();
                let r = g.try_iterate().expect("iteration");
                times.push(t.elapsed().as_secs_f64());
                if k > 0 {
                    let d = gpu::stats().since(before);
                    host = gpu::GpuStats { submits: host.submits + d.submits, readbacks: host.readbacks + d.readbacks, passes: host.passes + d.passes, dispatches: host.dispatches + d.dispatches, writes: host.writes + d.writes };
                }
                last = Some(r);
            }
            let rest = &times[1..];
            let mean = rest.iter().sum::<f64>() / rest.len().max(1) as f64;
            let info = g.last_iteration();
            let diff = reference.as_ref().map(|(u, pr)| {
                let uu = g.velocity().unwrap();
                let du = (0..3).map(|i| maxdiff(&uu[i], &u[i])).fold(0.0, f64::max);
                let dp = maxdiff(&g.pressure().unwrap(), pr);
                format!("{:.1e}", du.max(dp))
            });
            // the phases, waited for, in one more iteration
            g.profile = true;
            g.iterate();
            let ph = g.phase_times();
            g.profile = false;
            let lin = format!("{:?}/{:?}", &info.momentum_iterations, &info.pressure_iterations[..info.pressure_solves]).replace(' ', "");
            println!(
                "{nc:>9} {n:>4}  {:<10} {:>10.2} {:>10.2} {:>9.2} {:>14} {:>10.1e} {:>10}   momentum matrices {:.2}, momentum solves {:.2}, HbyA {:.2}, pressure matrices {:.2}, pressure solves {:.2}, correction {:.2}",
                format!("GPU {p:?}"),
                mean * 1e3,
                times[0] * 1e3,
                setup,
                lin,
                last.unwrap().continuity,
                diff.unwrap_or_else(|| "-".into()),
                ph.momentum_assembly * 1e3,
                ph.momentum_solve * 1e3,
                ph.coefficients * 1e3,
                ph.pressure_assembly * 1e3,
                ph.pressure_solve * 1e3,
                ph.correction * 1e3
            );
            let per = |v: u64| v as f64 / iters.max(1) as f64;
            println!(
                "          host per iteration: {:.1} submits, {:.1} read-backs, {:.1} compute passes, {:.0} dispatches, {:.1} buffer writes",
                per(host.submits),
                per(host.readbacks),
                per(host.passes),
                per(host.dispatches),
                per(host.writes)
            );
            if let Some(w) = &g.dev.work {
                println!("          AMG: {} dispatches per CG iteration (cycle and CG)", w.damg_dispatches());
                let a = w.amg_times;
                println!(
                    "          last AMG solve: structure {:.2} ms, fill and set-up {:.2}, coarsest inverse {:.2}, iterations {:.2} ms",
                    a.setup * 1e3,
                    a.fill * 1e3,
                    a.inverse * 1e3,
                    a.solve * 1e3
                );
            }
            if kernels_on {
                let mut by_kernel: BTreeMap<String, (f64, usize)> = BTreeMap::new();
                for (_, plan) in g.plans() {
                    for (name, t) in g.dev.time_steps(&plan, reps) {
                        let e = by_kernel.entry(name).or_insert((0.0, 0));
                        e.0 += t;
                        e.1 += 1;
                    }
                }
                let total: f64 = by_kernel.values().map(|v| v.0).sum();
                println!("          kernels of an iteration, {p:?}, {nc} cells (each of {reps} runs in one submission; wall time; the pressure matrix of one corrector):");
                let mut rows: Vec<_> = by_kernel.into_iter().collect();
                rows.sort_by(|a, b| b.1 .0.partial_cmp(&a.1 .0).unwrap());
                for (name, (t, k)) in rows {
                    println!("          {name:<16} {k:>2} x {:>9.3} ms total {:>9.3} ms  ({:.0} %)", t * 1e3 / k as f64, t * 1e3, 100.0 * t / total);
                }
                println!("          {:<16}      {:>9} total {:>9.3} ms", "all but the solves", "", total * 1e3);
            }
        }
    }
}
