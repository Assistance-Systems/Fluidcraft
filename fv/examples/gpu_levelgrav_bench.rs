//! Benchmark: the level gravity flux of the VOF step (`TwoPhase::level_gravity_flux`, with `cut_level` and
//! `init::group_level`) on the CPU and on the GPU ([`fluidcraft_fv::gpu::GpuLevelGravity`]), on n³ hexahedral meshes
//! with a wavy free surface.
//!
//! ```text
//! WGPU_BACKEND=vulkan cargo run --release -p fluidcraft-fv --features gpu --example gpu_levelgrav_bench -- 46 64 100
//! ```
//!
//! Each argument `n` is a box of n³ slightly skewed hexahedra (46³ is 100 000 cells, 100³ a million) with water below a
//! wave and a short ripple on it, so that about two layers of cells are cut. Options: `--reps R` (the repetitions of
//! each timing, 5), `--flat` (a level surface in place of the wave), `--tilted` (gravity 20° off the mesh's axis),
//! `--skew S` (the distortion of the interior points as a fraction of the cell size, 0.1), `--no-cpu`, `--no-f32`,
//! `--no-f64`, `--no-kernels`.
//!
//! Output: the device and the CPU threads, then per mesh one row for the CPU's flux and one for each precision of the
//! GPU: milliseconds per call (the mean of the repetitions after the first), the setup (the host's tables, once per
//! mesh), the cells that are cut, the device's counts per call of the helper (submissions, read-backs, dispatches), the
//! largest difference of the flux from the CPU's relative to its largest value, and the device memory of the tables.
//! Then a table of the time of the two kernels (each run `--reps` times in one submission), and the time of the flux
//! when `--reps` of them are chained in one submission with no read-back (what a flow step pays, in its own plan). On a
//! software device (lavapipe) the times mean nothing: the point there is that the answers agree and the counts are
//! what they should be.

use fluidcraft_fv::field::{Bc, ScalarField};
use fluidcraft_fv::gpu::{self, FvDevice, GpuLevelGravity, Precision};
use fluidcraft_fv::vof::inter::Settings;
use fluidcraft_fv::vof::{init, FreeSurfaceBc, TwoPhase};
use fluidcraft_fv::{FvMesh, V3};
use fluidcraft_mesh::block::{BlockMesh, CellShape};
use fluidcraft_mesh::geom::{dot, norm};
use fluidcraft_mesh::PatchKind;
use std::time::Instant;

fn rel_diff(x: &[f64], y: &[f64]) -> f64 {
    let d = x.iter().zip(y).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
    d / y.iter().map(|v| v.abs()).fold(1e-300, f64::max)
}

fn main() {
    let mut sizes = Vec::new();
    let (mut reps, mut skew) = (5usize, 0.1f64);
    let (mut cpu_on, mut f32_on, mut f64_on, mut kernels_on, mut flat, mut tilted) = (true, true, true, true, false, false);
    let v: Vec<String> = std::env::args().skip(1).collect();
    let mut i = 0;
    while i < v.len() {
        let val = |i: usize| v.get(i + 1).cloned().unwrap_or_default();
        match v[i].as_str() {
            "--reps" => {
                reps = val(i).parse().expect("--reps R");
                i += 1
            }
            "--skew" => {
                skew = val(i).parse().expect("--skew S");
                i += 1
            }
            "--flat" => flat = true,
            "--tilted" => tilted = true,
            "--no-cpu" => cpu_on = false,
            "--no-f32" => f32_on = false,
            "--no-f64" => f64_on = false,
            "--no-kernels" => kernels_on = false,
            n => sizes.push(n.parse::<usize>().unwrap_or_else(|_| panic!("a box size, not {n}"))),
        }
        i += 1;
    }
    if sizes.is_empty() {
        sizes = vec![24, 32, 46];
    }
    let reps = reps.max(2);
    let t = Instant::now();
    let ctx = match gpu::context() {
        Ok(c) => c,
        Err(e) => {
            println!("no GPU device ({e}); nothing to compare. Try WGPU_BACKEND=vulkan.");
            return;
        }
    };
    println!(
        "GPU: {} (f64 {}, max binding {} MiB), opened in {:.2} s; CPU threads {}; {} surface, gravity {}, {reps} repetitions",
        ctx.adapter_name,
        ctx.f64,
        ctx.max_binding_bytes() >> 20,
        t.elapsed().as_secs_f64(),
        rayon::current_num_threads(),
        if flat { "level" } else { "wavy" },
        if tilted { "20 degrees off the axis" } else { "along -y" },
    );
    let precisions: Vec<Precision> = [(Precision::F64, f64_on && ctx.f64), (Precision::F32, f32_on)].into_iter().filter(|(_, on)| *on).map(|(p, _)| p).collect();
    println!(
        "{:>9} {:>4}  {:<10} {:>9} {:>9} {:>8} {:>8} {:>6} {:>6} {:>7} {:>10} {:>9}",
        "cells", "n", "engine", "ms/call", "1st ms", "setup s", "cut", "submit", "reads", "dispatch", "diff", "MiB"
    );
    let gravity: V3 = if tilted { [9.81 * 0.342, -9.81 * 0.94, 0.0] } else { [0.0, -9.81, 0.0] };
    let up = [-gravity[0] / norm(gravity), -gravity[1] / norm(gravity), -gravity[2] / norm(gravity)];
    for &n in &sizes {
        let build = || FvMesh::new(BlockMesh::new([n, n, n], [0.0; 3], [1.0, 1.0, 1.0]).shape(CellShape::Hex).distort(skew).build().unwrap());
        let m = build();
        let nc = m.n_cells();
        let mut a = ScalarField::uniform(&m, "alpha", 0.0, Bc::ZeroGradient);
        if flat {
            init::fill_below_plane(&m, &mut a, up, dot(up, [0.5, 0.5, 0.5]) + 0.0173);
        } else {
            let (t1, t2) = ([up[1], -up[0], 0.0], [0.0, 0.0, 1.0]);
            init::fill(&m, &mut a, 2, |x| dot(x, up) < 0.5 + 0.07 * (6.0 * dot(x, t1)).sin() * (4.0 * dot(x, t2)).cos() + 0.01 * (40.0 * (x[0] + x[2])).sin());
        }
        let ph = fluidcraft_fv::vof::Phases::water_air();
        let rho: Vec<f64> = a.cells.iter().map(|&x| ph.rho(x)).collect();
        let r_auf: Vec<f64> = (0..m.mesh.n_faces()).map(|f| 1e-3 * (1.0 + 0.4 * (0.37 * f as f64).sin())).collect();
        let cut = a.cells.iter().filter(|&&x| x > 1e-10 && x < 1.0 - 1e-10).count();
        let mut reference: Option<Vec<f64>> = None;
        if cpu_on {
            let bcs: Vec<(String, FreeSurfaceBc)> = m.mesh.patches().iter().filter(|p| p.kind != PatchKind::Empty).map(|p| (p.name.clone(), FreeSurfaceBc::Wall([0.0; 3]))).collect();
            let refs: Vec<(&str, FreeSurfaceBc)> = bcs.iter().map(|(n, b)| (n.as_str(), b.clone())).collect();
            let mut tp = TwoPhase::new(build(), &refs, Settings { gravity, ..Default::default() }).unwrap();
            tp.alpha.cells = a.cells.clone();
            tp.rho = rho.clone();
            let mut times = Vec::new();
            let mut flux = Vec::new();
            for _ in 0..reps {
                let t = Instant::now();
                flux = tp.level_gravity_flux(&r_auf);
                times.push(t.elapsed().as_secs_f64());
            }
            let mean = times[1..].iter().sum::<f64>() / (reps - 1) as f64;
            println!("{nc:>9} {n:>4}  {:<10} {:>9.2} {:>9.2} {:>8} {cut:>8} {:>6} {:>6} {:>7} {:>10} {:>9}", "CPU", mean * 1e3, times[0] * 1e3, "-", "-", "-", "-", "-", "-");
            reference = Some(flux);
        }
        for &p in &precisions {
            let t = Instant::now();
            let setup = (|| -> Result<_, String> {
                let d = FvDevice::new(&ctx, &m, p)?;
                let lg = GpuLevelGravity::new(&d, &m, gravity, ph.rho_water, ph.rho_air)?;
                let alpha = d.field_from(&a)?;
                let rho_d = d.cell_scalar("rho")?;
                rho_d.upload(&rho)?;
                let r_d = d.face_scalar("rauf")?;
                r_d.upload(&r_auf)?;
                Ok((d, lg, alpha, rho_d, r_d))
            })();
            let (d, lg, alpha, rho_d, r_d) = match setup {
                Ok(x) => x,
                Err(e) => {
                    println!("{nc:>9} {n:>4}  {:<10} not run: {e}", format!("GPU {p:?}"));
                    continue;
                }
            };
            let setup_s = t.elapsed().as_secs_f64();
            let mut times = Vec::new();
            let mut counts = gpu::stats().since(gpu::stats());
            let mut last = Vec::new();
            for s in 0..reps {
                let before = gpu::stats();
                let t = Instant::now();
                last = lg.flux(&d, &alpha, &rho_d, &r_d).expect("flux");
                times.push(t.elapsed().as_secs_f64());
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
            let k = (reps - 1) as f64;
            let mean = times[1..].iter().sum::<f64>() / k;
            let diff = reference.as_ref().map(|r| rel_diff(&last, r));
            println!(
                "{nc:>9} {n:>4}  {:<10} {:>9.2} {:>9.2} {:>8.2} {cut:>8} {:>6.1} {:>6.1} {:>7.1} {:>10} {:>9.1}",
                format!("GPU {p:?}"),
                mean * 1e3,
                times[0] * 1e3,
                setup_s,
                counts.submits as f64 / k,
                counts.readbacks as f64 / k,
                counts.dispatches as f64 / k,
                diff.map(|d| format!("{d:.2e}")).unwrap_or_else(|| "-".into()),
                lg.bytes() as f64 / (1u64 << 20) as f64,
            );
            if !kernels_on {
                continue;
            }
            // the two kernels, each timed on its own
            let out = d.face_scalar("phig").expect("output");
            let plan = lg.steps(&d, &alpha, &rho_d, &r_d, &out).expect("steps");
            println!("          kernels of the flux, {p:?}, {nc} cells (each of {reps} runs in one submission; wall time):");
            let mut total = 0.0;
            for (name, t) in d.time_steps(&plan, reps) {
                println!("          {name:<12} {:>9.3} ms", t * 1e3);
                total += t;
            }
            println!("          {:<12} {:>9.3} ms", "the flux", total * 1e3);
            // chained: `reps` fluxes in one submission, no read-back (a flow step with the flux in its own plan)
            let mut enc = d.ctx.device.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("level-gravity-chain") });
            for _ in 0..reps {
                d.encode(&mut enc, &plan.steps);
            }
            let t = Instant::now();
            d.ctx.submit(enc);
            d.wait();
            let chained = t.elapsed().as_secs_f64() / reps as f64;
            println!("          chained: {:.3} ms per flux with {reps} in one submission and one wait", chained * 1e3);
        }
    }
}
