//! Benchmark: DIC-PCG against AMG-PCG on a flat-celled box with a jump in the coefficient, the
//! kind of pressure equation of a free-surface run on a stretched mesh.
//!
//! ```text
//! cargo run --release -p fluidcraft-fv --example amg_bench -- 50 100 118
//! ```
//!
//! Each argument `n` is a box of n³ hexahedra, 4 × 4 × 1 in size (4:1 flat cells), with a
//! coefficient 1 in the lower half and `--jump` (1000) in the upper half, zero-gradient walls,
//! the level pinned in cell 0, a smooth source of zero sum, solved from zero to a normalised
//! residual of 1e-12. Options: `--jump J`, `--no-dic`, `--no-amg`, `--mixed`, `--cycle v|w|f`,
//! `--pre N`, `--post N`, `--theta T`, `--max-coarse N`.

use fluidcraft_fv::field::{Bc, ScalarField};
use fluidcraft_fv::ops;
use fluidcraft_fv::solve::{self, Arith, Controls, Cycle, SymSolver};
use fluidcraft_fv::{amg, FvMesh, LduMatrix};
use fluidcraft_mesh::block::{BlockMesh, CellShape};
use std::time::Instant;

fn main() {
    let mut sizes = Vec::new();
    let (mut jump, mut dic, mut amg_on, mut mixed) = (1000.0, true, true, false);
    let mut s = solve::amg_settings();
    let v: Vec<String> = std::env::args().skip(1).collect();
    let mut i = 0;
    while i < v.len() {
        let val = |i: usize| v.get(i + 1).cloned().unwrap_or_default();
        match v[i].as_str() {
            "--jump" => {
                jump = val(i).parse().expect("--jump J");
                i += 1
            }
            "--no-dic" => dic = false,
            "--no-amg" => amg_on = false,
            "--mixed" => mixed = true,
            "--kcycle" => s.k_cycle = true,
            "--cycle" => {
                s.cycle = match val(i).as_str() {
                    "v" => Cycle::V,
                    "w" => Cycle::W,
                    "f" => Cycle::F,
                    o => panic!("--cycle v|w|f, not {o}"),
                };
                i += 1
            }
            "--pre" => {
                s.pre_sweeps = val(i).parse().expect("--pre N");
                i += 1
            }
            "--post" => {
                s.post_sweeps = val(i).parse().expect("--post N");
                i += 1
            }
            "--theta" => {
                s.theta = val(i).parse().expect("--theta T");
                i += 1
            }
            "--max-coarse" => {
                s.max_coarse = val(i).parse().expect("--max-coarse N");
                i += 1
            }
            n => sizes.push(n.parse::<usize>().unwrap_or_else(|_| panic!("a box size, not {n}"))),
        }
        i += 1;
    }
    solve::set_amg_settings(s);
    if mixed {
        solve::set_arith(Arith::Mixed);
    }
    println!(
        "threads {}, jump {jump}, {}, cycle {:?} {}+{} sweeps",
        rayon::current_num_threads(),
        if mixed { "mixed precision" } else { "double precision" },
        s.cycle,
        s.pre_sweeps,
        s.post_sweeps
    );
    println!(
        "{:>9} {:>6} | {:>9} {:>9} | {:>9} {:>9} {:>9} {:>6} | speed-up",
        "cells", "n", "DIC iters", "DIC s", "AMG iters", "1st s", "reuse s", "levels"
    );
    for &n in &sizes {
        let m =
            FvMesh::new(BlockMesh::new([n, n, n], [0.0; 3], [4.0, 4.0, 1.0]).shape(CellShape::Hex).build().unwrap());
        let a = problem(&m, jump);
        let nc = m.n_cells();
        let ctl = Controls { tolerance: 1e-12, rel_tol: 0.0, max_iter: 20000 };
        let (mut di, mut dt) = (0, f64::NAN);
        if dic {
            let mut x = vec![0.0; nc];
            let t = Instant::now();
            let info = solve::with_sym_solver(SymSolver::Dic, || solve::pcg(&a, &m, &mut x, &ctl));
            (di, dt) = (info.iterations, t.elapsed().as_secs_f64());
        }
        let (mut ai, mut at, mut setup, mut levels) = (0, f64::NAN, f64::NAN, 0);
        if amg_on {
            amg::clear_cache();
            amg::take_stats();
            // the first solve builds the hierarchy (its time is the "1st" column); the second, with
            // the same mesh, only sums the coarse matrices again
            let mut x = vec![0.0; nc];
            let t = Instant::now();
            let info = solve::with_sym_solver(SymSolver::Amg, || solve::pcg(&a, &m, &mut x, &ctl));
            let first = t.elapsed().as_secs_f64();
            let st = amg::take_stats();
            if mixed {
                println!("    mixed: {:?}", solve::take_mixed_stats());
            }
            let mut x2 = vec![0.0; nc];
            let t = Instant::now();
            solve::with_sym_solver(SymSolver::Amg, || solve::pcg(&a, &m, &mut x2, &ctl));
            at = t.elapsed().as_secs_f64();
            setup = first;
            (ai, levels) = (info.iterations, st.levels);
            assert!(info.converged, "AMG-PCG did not converge");
        }
        println!(
            "{:>9} {:>6} | {:>9} {:>9.2} | {:>9} {:>9.2} {:>9.2} {:>6} | {:.1}x",
            nc,
            n,
            di,
            dt,
            ai,
            setup,
            at,
            levels,
            dt / setup
        );
    }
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
