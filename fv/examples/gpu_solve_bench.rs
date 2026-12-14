//! Benchmark: the CPU's DIC-PCG and AMG-PCG against the GPU's Jacobi-PCG (32- and 64-bit) on a
//! pressure-like Poisson equation on an n³ hexahedral mesh.
//!
//! ```text
//! WGPU_BACKEND=vulkan cargo run --release -p fluidcraft-fv --features gpu --example gpu_solve_bench -- 24 32 48
//! ```
//!
//! Each argument `n` is a box of n³ hexahedra, 4 × 4 × 1 in size (4:1 flat cells), with a coefficient
//! 1 in the lower half and `--jump` (1) in the upper half, zero-gradient walls, the level pinned in
//! cell 0, a smooth source of zero sum, solved from zero to a normalised residual of `--tol` (1e-8;
//! the 32-bit solve stops at 1e-6 at the latest, where 32-bit numbers stop converging).
//! Options: `--jump J`, `--tol T`, `--no-dic`, `--no-amg`, `--no-f32`, `--no-f64`, `--every N` (the
//! iterations between read-backs of the GPU's convergence scalars).
//!
//! The GPU columns are the solve with the mesh upload, workspace and pipelines made ("1st"), and
//! again with them kept ("reuse"). On a software device (lavapipe) the times mean nothing: the
//! point there is that the iterations and the answers agree. The difference of the answers is
//! against the CPU's DIC solution, relative to its largest entry.

use fluidcraft_fv::field::{Bc, ScalarField};
use fluidcraft_fv::gpu::{self, Precision};
use fluidcraft_fv::ops;
use fluidcraft_fv::solve::{self, Controls, SymSolver};
use fluidcraft_fv::{FvMesh, LduMatrix};
use fluidcraft_mesh::block::{BlockMesh, CellShape};
use std::time::Instant;

fn main() {
    let mut sizes = Vec::new();
    let (mut jump, mut tol) = (1.0, 1e-8);
    let (mut dic, mut amg_on, mut f32_on, mut f64_on, mut every) = (true, true, true, true, 0usize);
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
            "--no-dic" => dic = false,
            "--no-amg" => amg_on = false,
            "--no-f32" => f32_on = false,
            "--no-f64" => f64_on = false,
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
        "GPU: {} (f64 {}, max binding {} MiB), opened in {:.2} s; CPU threads {}; tolerance {tol:e}, coefficient jump {jump}",
        ctx.adapter_name,
        ctx.f64,
        ctx.max_binding_bytes() >> 20,
        t.elapsed().as_secs_f64(),
        rayon::current_num_threads()
    );
    let f64_on = f64_on && ctx.f64;
    println!(
        "{:>9} {:>4} | {:>10} {:>8} | {:>10} {:>8} | {:>10} {:>8} {:>8} {:>9} | {:>10} {:>8} {:>8} {:>9}",
        "cells", "n", "DIC iters", "DIC s", "AMG iters", "AMG s", "f64 iters", "1st s", "reuse s", "diff", "f32 iters", "1st s", "reuse s", "diff"
    );
    for &n in &sizes {
        let m = FvMesh::new(BlockMesh::new([n, n, n], [0.0; 3], [4.0, 4.0, 1.0]).shape(CellShape::Hex).build().unwrap());
        let a = problem(&m, jump);
        let nc = m.n_cells();
        let ctl = Controls { tolerance: tol, rel_tol: 0.0, max_iter: 20000 };
        let mut reference: Option<Vec<f64>> = None;
        let (mut di, mut dt) = (0, f64::NAN);
        if dic {
            let mut x = vec![0.0; nc];
            let t = Instant::now();
            let info = solve::with_sym_solver(SymSolver::Dic, || solve::pcg(&a, &m, &mut x, &ctl));
            (di, dt) = (info.iterations, t.elapsed().as_secs_f64());
            reference = Some(x);
        }
        let (mut ai, mut at) = (0, f64::NAN);
        if amg_on {
            let mut x = vec![0.0; nc];
            solve::with_sym_solver(SymSolver::Amg, || solve::pcg(&a, &m, &mut x, &ctl)); // builds the hierarchy
            let mut x = vec![0.0; nc];
            let t = Instant::now();
            let info = solve::with_sym_solver(SymSolver::Amg, || solve::pcg(&a, &m, &mut x, &ctl));
            (ai, at) = (info.iterations, t.elapsed().as_secs_f64());
            if reference.is_none() {
                reference = Some(x);
            }
        }
        let mut cols = Vec::new();
        for (on, prec) in [(f64_on, Precision::F64), (f32_on, Precision::F32)] {
            if !on {
                cols.push((0, f64::NAN, f64::NAN, f64::NAN));
                continue;
            }
            let c = if prec == Precision::F32 { Controls { tolerance: tol.max(1e-6), ..ctl } } else { ctl };
            gpu::clear_cache();
            let first = {
                let mut x = vec![0.0; nc];
                let t = Instant::now();
                let info = gpu::with_work(&m, prec, |w| {
                    if every > 0 {
                        w.check_every = every;
                    }
                    w.pcg(&a, &mut x, &c)
                })
                .unwrap_or_else(|e| panic!("GPU solve: {e}"));
                (info, t.elapsed().as_secs_f64(), x)
            };
            let mut best = f64::INFINITY;
            for _ in 0..3 {
                let mut x = vec![0.0; nc];
                let t = Instant::now();
                gpu::with_work(&m, prec, |w| w.pcg(&a, &mut x, &c)).unwrap();
                best = best.min(t.elapsed().as_secs_f64());
            }
            let diff = reference.as_ref().map_or(f64::NAN, |r| rel_diff(&first.2, r));
            if !first.0.converged {
                println!("  ({prec:?} did not converge: {:?})", first.0);
            }
            cols.push((first.0.iterations, first.1, best, diff));
        }
        println!(
            "{:>9} {:>4} | {:>10} {:>8.3} | {:>10} {:>8.3} | {:>10} {:>8.3} {:>8.3} {:>9.2e} | {:>10} {:>8.3} {:>8.3} {:>9.2e}",
            nc, n, di, dt, ai, at, cols[0].0, cols[0].1, cols[0].2, cols[0].3, cols[1].0, cols[1].1, cols[1].2, cols[1].3
        );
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
    let s: Vec<f64> = (0..m.n_cells())
        .map(|c| (3.0 * cc[c][0]).sin() * (2.0 * cc[c][1]).cos() * (cc[c][2] * 5.0).cos() * vol[c])
        .collect();
    let mean = s.iter().sum::<f64>() / s.len() as f64;
    for (b, v) in a.source.iter_mut().zip(&s) {
        *b += v - mean;
    }
    a.diag[0] *= 2.0;
    a
}
