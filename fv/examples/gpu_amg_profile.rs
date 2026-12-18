//! Per-kernel profile of the AMG-preconditioned CG iteration on the device: which of the 80 to 130 dispatches of an
//! iteration the time goes to, in the 64-bit solve, the mixed-precision solve (64-bit CG, 32-bit cycle) and the
//! 32-bit solve of a pressure-like equation.
//!
//! ```text
//! WGPU_BACKEND=vulkan cargo run --release -p fluidcraft-fv --features gpu --example gpu_amg_profile -- 120 --jump 800
//! ```
//!
//! The matrix is the one of `gpu_solve_bench`: −∇·(Γ∇p) = s on an n³ box of hexahedra, 4 × 4 × 1 in size (4:1 flat
//! cells), Γ = 1 in the lower half and `--jump` in the upper half (800 is the density ratio of a free surface), zero-gradient
//! walls, the level pinned in cell 0. With `--mesh kcs` it is the same equation on an octree mesh of a box in a tank
//! (hexahedra, polyhedra at the refinement jumps, two prism layers on the box), the cells of the KCS case in small:
//! `--base H` is the size of the coarsest cells in metres (0.2 is 10 000 cells, 0.05 about 700 000).
//!
//! For each precision variant the example solves the equation to `--tol` (1e-10) on a matrix on the device the way
//! `GpuTwoPhase` does (`FvDevice::solve` with `DeviceMethod::PcgAmg` or `PcgAmgMixed`, the V cycle with 128 unknowns on the
//! coarsest level: [`AmgSettings::gpu`]), prints the iterations and the time of the solve, and then the profile of one CG
//! iteration (`Work::profile_amg_iteration`; read the module `prof` for the method):
//!
//! * one row per kernel and level: dispatches per iteration, the time of one dispatch and of all of them, the model's
//!   bytes (the entries of the matrices and the vectors a kernel reads and writes once; the gathers of neighbours'
//!   values come from the cache) and the GB/s they make;
//! * the sum of the rows against the whole iteration replayed (the gap: what is not the kernels' own time when
//!   they are replayed alone, mostly the caches);
//! * an empty dispatch replayed, the floor of dispatch and barrier on this device, times the dispatches of an
//!   iteration: what an iteration costs if the kernels were free.
//!
//! Timing is on the GPU's clock (timestamp queries, one pair around each replayed pass) when the adapter has `TIMESTAMP_QUERY`,
//! else on the host's around submission and wait; `--host-clock` forces the second (the two should agree on a card that has both).
//! A dispatch is replayed `--reps` times in one pass and the time is the slope between `reps` and `3 reps` repetitions, the
//! whole iteration the slope between `--iters` and twice as many iterations, so the submission cancels. On a software device
//! (lavapipe) the times mean nothing; the rows, the dispatch counts, the bytes and the iterations do.
//!
//! Options: `--mesh box|kcs`, `--base H`, `--jump J`, `--tol T` (1e-10), `--cycle V|W|F`, `--max-coarse N`, `--pre N`, `--post N`,
//! `--smoother gs|cheb1|cheb2|cheb3|cheb4` (Gauss-Seidel, the default, or the Chebyshev polynomial of that degree), `--ratio R`
//! (the Chebyshev interval `[2/R, 2]`, default 6), `--no-fuse-prolong` (degree 1: the prolongation as its own dispatch), `--fuse-convert` (the mixed solve's conversion up, the copy of z and the two dot products of the flexible CG in one kernel),
//! `--fuse-rows N` (the coarse levels of at most N unknowns run as one dispatch; default 2048, 0 = none), `--no-f64` (skip the
//! 64-bit cycle), `--no-mixed`, `--f32` (add the 32-bit solve), `--reps R` (20), `--iters I` (5), `--reuse N` (the solves repeated with everything kept, 3), `--host-clock`, `--no-profile`
//! (the solves only).

use fluidcraft_fv::field::{Bc, ScalarField};
use fluidcraft_fv::gpu::{self, GpuContext, Precision, ProfileOptions};
use fluidcraft_fv::ops;
use fluidcraft_fv::solve::{AmgSettings, Controls, Cycle, Smoother};
use fluidcraft_fv::{FvMesh, LduMatrix};
use fluidcraft_mesh::block::{BlockMesh, CellShape};
use fluidcraft_mesh::layers::{add_layers, LayerSpec};
use fluidcraft_mesh::octree::{generate, FreeSurfaceBand, OctreeSpec, Surface};
use fluidcraft_mesh::V3;
use std::sync::Arc;
use std::time::Instant;

struct Args {
    sizes: Vec<usize>,
    kcs: bool,
    base: f64,
    jump: f64,
    tol: f64,
    settings: AmgSettings,
    /// The Chebyshev degree (0: Gauss-Seidel), the interval ratio, whether the prolongation is fused into the first step.
    degree: usize,
    ratio: f64,
    fuse_prolong: bool,
    fuse_rows: usize,
    /// Solves repeated with everything kept (the best one is reported).
    reuse: usize,
    f64_cycle: bool,
    mixed: bool,
    f32: bool,
    profile: bool,
    opts: ProfileOptions,
}

fn parse() -> Args {
    let mut a = Args {
        sizes: Vec::new(),
        kcs: false,
        base: 0.1,
        jump: 800.0,
        tol: 1e-10,
        settings: AmgSettings::gpu(),
        degree: 0,
        ratio: Smoother::DEFAULT_RATIO,
        fuse_prolong: true,
        fuse_rows: gpu::DEFAULT_FUSE_ROWS,
        reuse: 3,
        f64_cycle: true,
        mixed: true,
        f32: false,
        profile: true,
        opts: ProfileOptions::default(),
    };
    let v: Vec<String> = std::env::args().skip(1).collect();
    let mut i = 0;
    while i < v.len() {
        let val = |i: usize| v.get(i + 1).cloned().unwrap_or_default();
        match v[i].as_str() {
            "--mesh" => {
                a.kcs = match val(i).as_str() {
                    "box" => false,
                    "kcs" => true,
                    m => panic!("--mesh box or kcs, not {m}"),
                };
                i += 1
            }
            "--base" => {
                a.base = val(i).parse().expect("--base H");
                i += 1
            }
            "--jump" => {
                a.jump = val(i).parse().expect("--jump J");
                i += 1
            }
            "--tol" => {
                a.tol = val(i).parse().expect("--tol T");
                i += 1
            }
            "--cycle" => {
                a.settings.cycle = match val(i).as_str() {
                    "V" | "v" => Cycle::V,
                    "W" | "w" => Cycle::W,
                    "F" | "f" => Cycle::F,
                    c => panic!("--cycle V, W or F, not {c}"),
                };
                i += 1
            }
            "--max-coarse" => {
                a.settings.max_coarse = val(i).parse().expect("--max-coarse N");
                i += 1
            }
            "--pre" => {
                a.settings.pre_sweeps = val(i).parse().expect("--pre N");
                i += 1
            }
            "--post" => {
                a.settings.post_sweeps = val(i).parse().expect("--post N");
                i += 1
            }
            "--smoother" => {
                a.degree = match val(i).as_str() {
                    "gs" => 0,
                    d if d.starts_with("cheb") => d[4..].parse().expect("--smoother chebN"),
                    d => panic!("--smoother gs or chebN (N 1 to 4), not {d}"),
                };
                i += 1
            }
            "--ratio" => {
                a.ratio = val(i).parse().expect("--ratio R");
                i += 1
            }
            "--no-fuse-prolong" => a.fuse_prolong = false,
            "--fuse-convert" => a.settings.fuse_convert = true,
            "--fuse-rows" => {
                a.fuse_rows = val(i).parse().expect("--fuse-rows N");
                i += 1
            }
            "--reps" => {
                a.opts.reps = val(i).parse().expect("--reps R");
                i += 1
            }
            "--iters" => {
                a.opts.iterations = val(i).parse().expect("--iters I");
                i += 1
            }
            "--reuse" => {
                a.reuse = val(i).parse().expect("--reuse N");
                i += 1
            }
            "--host-clock" => a.opts.gpu_clock = false,
            "--no-f64" => a.f64_cycle = false,
            "--no-mixed" => a.mixed = false,
            "--f32" => a.f32 = true,
            "--no-profile" => a.profile = false,
            n => a.sizes.push(n.parse::<usize>().unwrap_or_else(|_| panic!("a box size, not {n}"))),
        }
        i += 1;
    }
    if a.sizes.is_empty() {
        a.sizes = vec![32];
    }
    if a.degree > 0 {
        a.settings.smoother = Smoother::Chebyshev { degree: a.degree, ratio: a.ratio, fuse_prolong: a.fuse_prolong };
    }
    a
}

fn main() {
    let a = parse();
    let t = Instant::now();
    let ctx = match GpuContext::new_profiling() {
        Ok(c) => Arc::new(c),
        Err(e) => {
            println!("no GPU device ({e}); nothing to profile. Try WGPU_BACKEND=vulkan.");
            return;
        }
    };
    println!(
        "GPU: {} (f64 {}, max binding {} MiB, timestamp queries {}), opened in {:.2} s; the clock of the profile is {}",
        ctx.adapter_name,
        ctx.f64,
        ctx.max_binding_bytes() >> 20,
        if ctx.timestamps { "on" } else { "not available" },
        t.elapsed().as_secs_f64(),
        if ctx.timestamps && a.opts.gpu_clock { "the GPU's" } else { "the host's" }
    );
    println!(
        "AMG: {:?} cycle, {} pre and {} post sweeps, coarsest level at most {} unknowns, coarse levels of at most {} unknowns fused into one dispatch; tolerance {:e}",
        a.settings.cycle, a.settings.pre_sweeps, a.settings.post_sweeps, a.settings.max_coarse, a.fuse_rows, a.tol
    );
    println!("smoother: {:?}; fused conversion of the mixed solve: {}", a.settings.smoother, a.settings.fuse_convert);
    let mut variants: Vec<(&str, Precision, bool)> = Vec::new();
    if ctx.f64 && a.f64_cycle {
        variants.push(("64-bit cycle", Precision::F64, false));
    }
    if ctx.f64 && a.mixed {
        variants.push(("mixed: 64-bit CG, 32-bit cycle", Precision::F64, true));
    }
    if a.f32 {
        variants.push(("32-bit", Precision::F32, false));
    }
    if variants.is_empty() {
        println!("nothing to run (no 64-bit floats on this device, or every variant switched off)");
        return;
    }
    let sizes = if a.kcs { vec![0] } else { a.sizes.clone() };
    for &n in &sizes {
        let (m, name) = if a.kcs {
            (FvMesh::new(kcs_mesh(a.base)), format!("KCS-like octree mesh with prism layers, base cells {} m", a.base))
        } else {
            (FvMesh::new(BlockMesh::new([n, n, n], [0.0; 3], [4.0, 4.0, 1.0]).shape(CellShape::Hex).build().unwrap()), format!("{n}^3 hexahedra"))
        };
        println!("\n=== {name}: {} cells, coefficient jump {} across z = 0.5 ===", m.n_cells(), a.jump);
        let mat = problem(&m, a.jump, 0.5);
        for &(label, prec, mixed) in &variants {
            run(&ctx, &m, &mat, label, prec, mixed, &a);
        }
    }
}

fn run(ctx: &Arc<GpuContext>, m: &FvMesh, a: &LduMatrix, label: &str, prec: Precision, mixed: bool, args: &Args) {
    let nc = m.n_cells();
    let tol = if prec == Precision::F32 { args.tol.max(1e-6) } else { args.tol };
    let c = Controls { tolerance: tol, rel_tol: 0.0, max_iter: 5000 };
    let method = if mixed { gpu::DeviceMethod::PcgAmgMixed(args.settings) } else { gpu::DeviceMethod::PcgAmg(args.settings) };
    let mut d = gpu::FvDevice::new(ctx, m, prec).unwrap_or_else(|e| panic!("device operators: {e}"));
    d.set_fuse(gpu::Fuse { krylov: true, coarse_rows: args.fuse_rows });
    let mat = d.matrix().unwrap();
    mat.upload(a).unwrap();
    let x = d.cell_scalar("x").unwrap();
    let zero = vec![0.0; nc];
    let run_once = |d: &mut gpu::FvDevice| {
        x.upload(&zero).unwrap();
        let before = gpu::stats();
        let t = Instant::now();
        let info = d.solve(&mat, &x, method, &c).unwrap_or_else(|e| panic!("GPU solve: {e}"));
        (info, t.elapsed().as_secs_f64(), gpu::stats().since(before))
    };
    let (info, first, first_cost) = run_once(&mut d);
    let (mut best, mut cost) = (first, first_cost);
    for _ in 0..args.reuse {
        let (_, s, k) = run_once(&mut d);
        if s < best {
            best = s;
            cost = k;
        }
    }
    let w = d.work.as_ref().unwrap();
    let times = w.amg_times;
    println!(
        "\n--- {label}: {} iterations{}, residual {:.2e}; solve {:.1} ms the first time, {:.1} ms with everything kept ({:.2} ms per iteration; set-up on the CPU {:.1} ms, fill and inverse {:.1} ms, device iterations {:.1} ms)",
        info.iterations,
        if info.converged { "" } else { "  NOT CONVERGED" },
        info.final_residual,
        first * 1e3,
        best * 1e3,
        best * 1e3 / info.iterations.max(1) as f64,
        times.setup * 1e3,
        (times.fill + times.inverse) * 1e3,
        times.solve * 1e3
    );
    println!("    host cost of that solve: {cost}");
    // what the solve is in all, for the comparison of variants (smoother, cycle, coarsest level): iterations times what an iteration
    // costs in dispatches and in the cycle's modelled bytes (the CG's own passes are the same for every variant of the cycle)
    let (dispatches, cycle_bytes) = if mixed { (w.mixed_dispatches(), w.mixed_cycle_bytes()) } else { (w.damg_dispatches(), w.damg_cycle_bytes()) };
    println!(
        "    in all: {} iterations x {} dispatches = {} dispatches; x {:.1} MiB of the cycle's model per iteration = {:.2} GiB",
        info.iterations,
        dispatches,
        info.iterations * dispatches,
        cycle_bytes as f64 / 1048576.0,
        info.iterations as f64 * cycle_bytes as f64 / 1073741824.0
    );
    if !args.profile {
        return;
    }
    match w.profile_amg_iteration(mixed, &args.opts) {
        Ok(p) => print!("{p}"),
        Err(e) => println!("    no profile: {e}"),
    }
}

/// −∇·(Γ∇p) = s with zero-gradient walls, Γ = 1 below z = `level` and `jump` above, a source of zero sum, the
/// level pinned in cell 0.
fn problem(m: &FvMesh, jump: f64, level: f64) -> LduMatrix {
    let phi = ScalarField::uniform(m, "p", 0.0, Bc::ZeroGradient);
    let cf = m.mesh.face_centres();
    let gamma: Vec<f64> = (0..cf.len()).map(|f| if cf[f][2] > level { jump } else { 1.0 }).collect();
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

/// The triangles of the box `lo..hi`, normals out.
fn box_triangles(lo: V3, hi: V3) -> Vec<[V3; 3]> {
    let c = |x: usize, y: usize, z: usize| [[lo[0], hi[0]][x], [lo[1], hi[1]][y], [lo[2], hi[2]][z]];
    let faces: [([V3; 4], V3); 6] = [
        ([c(0, 0, 0), c(0, 1, 0), c(0, 1, 1), c(0, 0, 1)], [-1.0, 0.0, 0.0]),
        ([c(1, 0, 0), c(1, 1, 0), c(1, 1, 1), c(1, 0, 1)], [1.0, 0.0, 0.0]),
        ([c(0, 0, 0), c(1, 0, 0), c(1, 0, 1), c(0, 0, 1)], [0.0, -1.0, 0.0]),
        ([c(0, 1, 0), c(1, 1, 0), c(1, 1, 1), c(0, 1, 1)], [0.0, 1.0, 0.0]),
        ([c(0, 0, 0), c(1, 0, 0), c(1, 1, 0), c(0, 1, 0)], [0.0, 0.0, -1.0]),
        ([c(0, 0, 1), c(1, 0, 1), c(1, 1, 1), c(0, 1, 1)], [0.0, 0.0, 1.0]),
    ];
    let mut t = Vec::new();
    for (q, out) in faces {
        let (a, b, d) = (q[0], q[1], q[3]);
        let n = [(b[1] - a[1]) * (d[2] - a[2]) - (b[2] - a[2]) * (d[1] - a[1]), (b[2] - a[2]) * (d[0] - a[0]) - (b[0] - a[0]) * (d[2] - a[2]), (b[0] - a[0]) * (d[1] - a[1]) - (b[1] - a[1]) * (d[0] - a[0])];
        let q = if n[0] * out[0] + n[1] * out[1] + n[2] * out[2] > 0.0 { q } else { [q[3], q[2], q[1], q[0]] };
        t.push([q[0], q[1], q[2]]);
        t.push([q[0], q[2], q[3]]);
    }
    t
}

/// A box (0.6 x 0.4 x 0.4 m) in a tank 2.4 x 0.8 x 0.8 m, refined at the box and in a band around the free surface at z = 0.5,
/// with two prism layers on the box: hexahedra, polyhedra at the refinement jumps and prisms, as the KCS case's mesh.
fn kcs_mesh(base: f64) -> fluidcraft_mesh::PolyMesh {
    let tris = box_triangles([0.8, 0.2, 0.2], [1.4, 0.6, 0.6]);
    let mut spec = OctreeSpec::new([0.0, 0.0, 0.0], [2.4, 0.8, 0.8], base);
    spec.buffer_layers = 1;
    spec.surfaces.push(Surface { name: "hull".into(), triangles: tris, size: Some(base / 2.0), remove_inside: true });
    spec.band = Some(FreeSurfaceBand { z: 0.5, half_thickness: base / 2.0, dz: base / 4.0, dx: base / 2.0, horizontal: None, wave_height: 0.0 });
    spec.band_flat_outside = true;
    let mesh = generate(&spec).expect("octree mesh").mesh;
    let layers = LayerSpec { patches: vec!["hull".into()], layers: 2, first: base / 25.0, ratio: 1.3, max_fraction: 0.5, max_lean_deg: 90.0, max_non_orthogonality: 89.0 };
    match add_layers(&mesh, &layers) {
        Ok((m, _)) => m,
        Err(e) => {
            println!("no prism layers ({e}): the octree mesh as it is");
            mesh
        }
    }
}
