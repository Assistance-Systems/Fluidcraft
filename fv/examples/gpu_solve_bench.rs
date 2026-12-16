//! Benchmark: the CPU's DIC-PCG and AMG-PCG against the GPU's Jacobi-PCG and AMG-PCG (32- and 64-bit)
//! on a pressure-like Poisson equation on an n³ hexahedral mesh.
//!
//! ```text
//! WGPU_BACKEND=vulkan cargo run --release -p fluidcraft-fv --features gpu --example gpu_solve_bench -- 24 32 48
//! ```
//!
//! Each argument `n` is a box of n³ hexahedra, 4 × 4 × 1 in size (4:1 flat cells), with a coefficient
//! 1 in the lower half and `--jump` (1) in the upper half, zero-gradient walls, the level pinned in
//! cell 0, a smooth source of zero sum, solved from zero to a normalised residual of `--tol` (1e-8;
//! the 32-bit solves stop at 1e-6 at the latest, where 32-bit numbers stop converging).
//! Options: `--jump J`, `--tol T`, `--no-dic`, `--no-amg` (the CPU's AMG and the GPU's), `--no-jacobi`
//! (the GPU's Jacobi), `--no-f32`, `--no-f64`, `--cycle V|W|F` and `--max-coarse N` (the AMG settings
//! of the CPU's and the GPU's cycle), `--every N` (the most iterations between read-backs of the GPU's
//! convergence scalars), `--unfused` (the GPU's programs without the fused Krylov kernels and the
//! fused coarse part of the AMG cycle, to compare the dispatches an iteration; the answers are the same).
//!
//! One row per solver and mesh. The GPU rows are the solve with the mesh upload, workspace and pipelines
//! made ("1st"), and again with them kept ("reuse", the best of three). The CPU AMG's row is the second
//! solve, with the hierarchy kept. On the GPU's AMG rows the second line says where the reuse solve spent its
//! time: the CPU's hierarchy ("setup": is the aggregation still right; "fill": the Galerkin sums and
//! the coarsest factorisation for the new values; "inverse": the coarsest matrix's inverse for the
//! device) and the transfer of the values, against the device's iterations ("solve", which includes the
//! read-backs). On a software device (lavapipe) the times mean nothing: the point there is that the
//! iterations and the answers agree. The difference of the answers is against the CPU's DIC solution
//! (or the CPU's AMG when `--no-dic`), relative to its largest entry.

use fluidcraft_fv::field::{Bc, ScalarField};
use fluidcraft_fv::gpu::{self, Precision};
use fluidcraft_fv::ops;
use fluidcraft_fv::solve::{self, AmgSettings, Controls, Cycle, SymSolver};
use fluidcraft_fv::{FvMesh, LduMatrix};
use fluidcraft_mesh::block::{BlockMesh, CellShape};
use std::time::Instant;

fn main() {
    let mut sizes = Vec::new();
    let (mut jump, mut tol) = (1.0, 1e-8);
    let (mut dic, mut amg_on, mut jacobi, mut f32_on, mut f64_on, mut every) = (true, true, true, true, true, 0usize);
    let mut unfused = false;
    let mut settings = AmgSettings::default();
    let v: Vec<String> = std::env::args().skip(1).collect();
    let mut i = 0;
    while i < v.len() {
        let val = |i: usize| v.get(i + 1).cloned().unwrap_or_default();
        match v[i].as_str() {
            "--jump" => {
                jump = val(i).parse().expect("--jump J");
                i += 1
            }
            "--tol" => {
                tol = val(i).parse().expect("--tol T");
                i += 1
            }
            "--every" => {
                every = val(i).parse().expect("--every N");
                i += 1
            }
            "--max-coarse" => {
                settings.max_coarse = val(i).parse().expect("--max-coarse N");
                i += 1
            }
            "--cycle" => {
                settings.cycle = match val(i).as_str() {
                    "V" | "v" => Cycle::V,
                    "W" | "w" => Cycle::W,
                    "F" | "f" => Cycle::F,
                    c => panic!("--cycle V, W or F, not {c}"),
                };
                i += 1
            }
            "--unfused" => unfused = true,
            "--no-dic" => dic = false,
            "--no-amg" => amg_on = false,
            "--no-jacobi" => jacobi = false,
            "--no-f32" => f32_on = false,
            "--no-f64" => f64_on = false,
            n => sizes.push(n.parse::<usize>().unwrap_or_else(|_| panic!("a box size, not {n}"))),
        }
        i += 1;
    }
    if sizes.is_empty() {
        sizes = vec![16, 24, 32];
    }
    solve::set_amg_settings(settings);
    let t = Instant::now();
    let ctx = match gpu::context() {
        Ok(c) => c,
        Err(e) => {
            println!("no GPU device ({e}); nothing to compare. Try WGPU_BACKEND=vulkan.");
            return;
        }
    };
    println!(
        "GPU: {} (f64 {}, max binding {} MiB), opened in {:.2} s; CPU threads {}; tolerance {tol:e}, coefficient jump {jump}; AMG {:?} cycle, coarsest {} unknowns",
        ctx.adapter_name,
        ctx.f64,
        ctx.max_binding_bytes() >> 20,
        t.elapsed().as_secs_f64(),
        rayon::current_num_threads(),
        settings.cycle,
        settings.max_coarse
    );
    let f64_on = f64_on && ctx.f64;
    println!("{:>9} {:>4}  {:<16} {:>6} {:>9} {:>9} {:>10}", "cells", "n", "solver", "iters", "1st s", "reuse s", "diff");
    for &n in &sizes {
        let m = FvMesh::new(BlockMesh::new([n, n, n], [0.0; 3], [4.0, 4.0, 1.0]).shape(CellShape::Hex).build().unwrap());
        let a = problem(&m, jump);
        let nc = m.n_cells();
        let ctl = Controls { tolerance: tol, rel_tol: 0.0, max_iter: 20000 };
        let row = |name: &str, it: usize, first: f64, reuse: f64, diff: f64, converged: bool| {
            let flag = if converged { "" } else { "  NOT CONVERGED" };
            println!("{nc:>9} {n:>4}  {name:<16} {it:>6} {first:>9.3} {reuse:>9.3} {diff:>10.2e}{flag}");
        };
        let mut reference: Option<Vec<f64>> = None;
        if dic {
            let mut x = vec![0.0; nc];
            let t = Instant::now();
            let info = solve::with_sym_solver(SymSolver::Dic, || solve::pcg(&a, &m, &mut x, &ctl));
            row("CPU DIC", info.iterations, t.elapsed().as_secs_f64(), f64::NAN, 0.0, info.converged);
            reference = Some(x);
        }
        if amg_on {
            let mut x = vec![0.0; nc];
            let t = Instant::now();
            let first = solve::with_sym_solver(SymSolver::Amg, || solve::pcg(&a, &m, &mut x, &ctl)); // builds the hierarchy
            let t1 = t.elapsed().as_secs_f64();
            let mut x = vec![0.0; nc];
            let t = Instant::now();
            let info = solve::with_sym_solver(SymSolver::Amg, || solve::pcg(&a, &m, &mut x, &ctl));
            let diff = reference.as_ref().map_or(0.0, |r| rel_diff(&x, r));
            row("CPU AMG", info.iterations, t1, t.elapsed().as_secs_f64(), diff, first.converged && info.converged);
            if reference.is_none() {
                reference = Some(x);
            }
        }
        for (on, prec) in [(f64_on, Precision::F64), (f32_on, Precision::F32)] {
            if !on {
                continue;
            }
            let c = if prec == Precision::F32 { Controls { tolerance: tol.max(1e-6), ..ctl } } else { ctl };
            for amg in [false, true] {
                if (amg && !amg_on) || (!amg && !jacobi) {
                    continue;
                }
                let name = format!("GPU {} {}", if prec == Precision::F64 { "f64" } else { "f32" }, if amg { "AMG" } else { "Jacobi" });
                gpu::clear_cache();
                let solve_once = |x: &mut Vec<f64>| {
                    gpu::with_work(&m, prec, |w| {
                        if unfused {
                            w.set_fuse(gpu::Fuse { krylov: false, coarse_rows: 0 });
                        }
                        if every > 0 {
                            w.check_every = every;
                        }
                        if amg {
                            w.pcg_amg(&a, &m, x, &c, &settings)
                        } else {
                            w.pcg(&a, x, &c)
                        }
                    })
                    .unwrap_or_else(|e| panic!("GPU solve: {e}"))
                };
                let mut x1 = vec![0.0; nc];
                let t = Instant::now();
                let info = solve_once(&mut x1);
                let first = t.elapsed().as_secs_f64();
                let (mut best, mut times) = (f64::INFINITY, None);
                for _ in 0..3 {
                    let mut x = vec![0.0; nc];
                    let t = Instant::now();
                    solve_once(&mut x);
                    let s = t.elapsed().as_secs_f64();
                    if s < best {
                        best = s;
                        times = amg.then(|| gpu::with_work(&m, prec, |w| Ok(w.amg_times)).unwrap());
                    }
                }
                let diff = reference.as_ref().map_or(f64::NAN, |r| rel_diff(&x1, r));
                row(&name, info.iterations, first, best, diff, info.converged);
                if let Some(t) = times {
                    let (bytes, levels, disp) = gpu::with_work(&m, prec, |w| Ok((w.amg_bytes(), w.amg_chunks().len(), w.amg_dispatches()))).unwrap();
                    println!(
                        "{:>9} {:>4}  {:<16} setup {:.4}  fill {:.4}  inverse {:.4}  values {:.4}  device solve {:.4}  ({levels} levels, {disp} dispatches an iteration, hierarchy {} MiB on the device)",
                        "", "", "  last solve:", t.setup, t.fill, t.inverse, t.values, t.solve, bytes >> 20
                    );
                }
            }
        }
    }
}

fn rel_diff(x: &[f64], y: &[f64]) -> f64 {
    let d = x.iter().zip(y).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
    d / y.iter().map(|v| v.abs()).fold(1e-300, f64::max)
}

/// −∇·(Γ∇p) = s with zero-gradient walls, Γ = 1 below z = ½ and `jump` above, a source of zero
/// sum, the level pinned in cell 0.
fn problem(m: &FvMesh, jump: f64) -> LduMatrix {
    let phi = ScalarField::uniform(m, "p", 0.0, Bc::ZeroGradient);
    let cf = m.mesh.face_centres();
    let gamma: Vec<f64> = (0..cf.len()).map(|f| if cf[f][2] > 0.5 { jump } else { 1.0 }).collect();
    let mut a = ops::laplacian(m, &gamma, &phi, None);
    let cc = m.mesh.cell_centres();
    let vol = m.mesh.cell_volumes();
    let s: Vec<f64> = (0..m.n_cells()).map(|c| (3.0 * cc[c][0]).sin() * (2.0 * cc[c][1]).cos() * (cc[c][2] * 5.0).cos() * vol[c]).collect();
    let mean = s.iter().sum::<f64>() / s.len() as f64;
    for (b, v) in a.source.iter_mut().zip(&s) {
        *b += v - mean;
    }
    a.diag[0] *= 2.0;
    a
}
