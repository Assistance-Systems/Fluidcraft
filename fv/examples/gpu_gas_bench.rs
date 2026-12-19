//! Benchmark: iterations of the density-based solver on the GPU and on the CPU, on the flat plate at Mach 2 (the case of
//! `tests/gpu_gas.rs`: 1.1 m long, 0.02 m high, the plate from x = 0, a free stream at the inlet and the top, graded towards the
//! wall), inviscid, laminar or with the k-ω SST model, in two dimensions (one cell across) or three (a strip 0.05 m wide with
//! symmetry planes at its sides).
//!
//! ```text
//! WGPU_BACKEND=vulkan cargo run --release -p fluidcraft-fv --features gpu --example gpu_gas_bench -- --model sst --grid 400x200,800x400
//! ```
//!
//! Options: `--model euler|laminar|sst` (sst; the inviscid flow comes in 3 degrees towards the floor, so that there is a shock to agree on), `--grid NXxNY[xNZ],...` (the cells of each run, 200x100: a third number makes the case
//! three-dimensional), `--steps N` (the device iterations timed, 100), `--warm N` (the first-order iterations the device makes
//! before them, 10), `--cpu-steps K` (the iterations the CPU makes for its row and for the comparison with the device after the same K
//! iterations, 6, half of them first order; 0: no CPU row), `--f32` (a row with 32-bit numbers too), `--no-contract` (leave out the row
//! of the solver contract).
//!
//! Output, for each grid: one row for the CPU (milliseconds per iteration, on all the threads rayon has unless `RAYON_NUM_THREADS` says
//! otherwise: the CPU solver is not faster with more threads on small grids, so compare with its best count), and for the device (64-bit numbers) the
//! iterations of the solver alone (each one reads back its residual, so it waits for the device), the same through the solver contract
//! of a run (`GasSolver`: the forces of the walls are taken after each iteration, as a run takes them) and the difference of the device's
//! state from the CPU's after the same K iterations. On a software device (lavapipe) the times mean nothing: the point there is that the
//! answers agree.

use fluidcraft_case::gas::{IdealGas, Viscosity};
use fluidcraft_case::solver::{ReportQuantity, ReportSpec, Solver};
use fluidcraft_fv::compressible::solver::GasSolver;
use fluidcraft_fv::compressible::turbulence::Inflow;
use fluidcraft_fv::compressible::{Euler, GasBc, Limiter, Prim, Viscous, WallHeat};
use fluidcraft_fv::gpu::{self, GpuGas, Precision};
use fluidcraft_fv::{FvMesh, PatchKind};
use fluidcraft_mesh::block::BlockMesh;
use std::time::Instant;

const AIR: IdealGas = IdealGas::AIR;

#[derive(Clone, Copy, PartialEq, Debug)]
enum Model {
    Euler,
    Laminar,
    Sst,
}

/// The plate on `n` cells (`n[2]` 1: two-dimensional).
fn plate(model: Model, n: [usize; 3]) -> Euler {
    let (mach, t, re, len) = (2.0, 300.0, 1e5, 1.0);
    let visc = Viscous { mu: Viscosity::AIR, prandtl: 0.72 };
    let speed = mach * AIR.sound_speed(t);
    let rho = re * visc.mu.at(t) / (speed * len);
    // inviscid flow along a slip floor would be the free stream and nothing else: tilt it 3 degrees towards the floor, which makes an
    // oblique shock from the inlet's corner for the two sides to agree on
    let dir = if model == Model::Euler { [3.0f64.to_radians().cos(), -3.0f64.to_radians().sin(), 0.0] } else { [1.0, 0.0, 0.0] };
    let inf = Prim::free_stream(&AIR, mach, dir, AIR.pressure(rho, t), t);
    let block = if n[2] <= 1 { BlockMesh::new_2d(n[0], n[1], [-0.1, 0.0], [len, 0.02], 0.01) } else { BlockMesh::new(n, [-0.1, 0.0, 0.0], [len, 0.02, 0.05]) };
    let mut block = block.side(0, "inlet", PatchKind::Patch).side(1, "outlet", PatchKind::Patch).side(2, "plate", PatchKind::Wall).side(3, "top", PatchKind::Patch);
    if n[2] > 1 {
        block = block.side(4, "sides", PatchKind::Symmetry).side(5, "sides", PatchKind::Symmetry);
    }
    let mesh = block.grading([1.0, 8.0, 1.0]).build().unwrap().split_patch("plate", "ahead", |c| c[0] < 0.0).unwrap();
    let heat = WallHeat::Temperature(1.5 * t);
    let mut e = Euler::new(
        FvMesh::new(mesh),
        AIR,
        &[
            ("inlet", GasBc::FreeStream(inf)),
            ("outlet", GasBc::Outflow),
            ("top", GasBc::FreeStream(inf)),
            ("ahead", GasBc::SlipWall),
            ("plate", GasBc::Wall { velocity: [0.0; 3], heat }),
        ],
        inf,
    )
    .unwrap();
    if model != Model::Euler {
        e.viscous = Some(visc);
    }
    if model == Model::Sst {
        let a = AIR.sound_speed(t);
        let far = Inflow { k: 9e-9 * a * a, omega: 1e-6 * a * a * rho / visc.mu.at(t) };
        e.enable_sst(far, &[("inlet", far), ("top", far)]).unwrap();
    }
    e
}

/// How far two states are apart: the largest difference of each conserved variable over the largest value of its kind (ρ, ρE, ρk and ρω
/// each; the three momentum components share theirs, so that a component that is zero or only round-off, as ρw in a plane flow or ρv in a
/// uniform stream along a slip wall, is not measured against nothing).
fn distance(a: &Euler, b: &Euler) -> f64 {
    let mut worst: f64 = 0.0;
    let big = |k: usize| a.cons.iter().map(|c| c[k].abs()).fold(0.0, f64::max).max(1e-300);
    let momentum = (1..4).map(big).fold(0.0, f64::max);
    for k in 0..5 {
        let scale = if (1..4).contains(&k) { momentum } else { big(k) };
        for (x, y) in a.cons.iter().zip(&b.cons) {
            worst = worst.max((x[k] - y[k]).abs() / scale);
        }
    }
    if let (Some(s), Some(t)) = (&a.turbulence, &b.turbulence) {
        for k in 0..2 {
            let big = s.q.iter().map(|q| q[k].abs()).fold(0.0, f64::max).max(1e-300);
            for (x, y) in s.q.iter().zip(&t.q) {
                worst = worst.max((x[k] - y[k]).abs() / big);
            }
        }
    }
    worst
}

fn parse_grid(s: &str) -> Vec<[usize; 3]> {
    s.split(',')
        .map(|g| {
            let v: Vec<usize> = g.split('x').map(|n| n.parse().unwrap_or_else(|_| panic!("bad grid {g}"))).collect();
            match v.len() {
                2 => [v[0], v[1], 1],
                3 => [v[0], v[1], v[2]],
                _ => panic!("a grid is NXxNY or NXxNYxNZ, not {g}"),
            }
        })
        .collect()
}

fn force_reports() -> Vec<ReportSpec> {
    let force = |id: &str, d: [f64; 3]| ReportSpec { id: id.into(), quantity: ReportQuantity::Force { body: None, direction: d } };
    vec![force("Fx", [1.0, 0.0, 0.0]), force("Fy", [0.0, 1.0, 0.0]), force("Fz", [0.0, 0.0, 1.0])]
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let get = |flag: &str| args.iter().position(|a| a == flag).and_then(|i| args.get(i + 1).cloned());
    let has = |flag: &str| args.iter().any(|a| a == flag);
    let model = match get("--model").as_deref() {
        Some("euler") => Model::Euler,
        Some("laminar") => Model::Laminar,
        None | Some("sst") => Model::Sst,
        Some(m) => panic!("--model euler, laminar or sst, not {m}"),
    };
    let grids = parse_grid(&get("--grid").unwrap_or_else(|| "200x100".into()));
    let steps: usize = get("--steps").map_or(100, |s| s.parse().unwrap());
    let warm: usize = get("--warm").map_or(10, |s| s.parse().unwrap());
    let cpu_steps: usize = get("--cpu-steps").map_or(6, |s| s.parse().unwrap());
    let ctx = match gpu::context() {
        Ok(c) => c,
        Err(e) => {
            println!("no GPU adapter: {e}");
            return;
        }
    };
    println!("device: {} (64-bit numbers {}), CPU threads: {}", ctx.adapter_name, ctx.f64, rayon::current_num_threads());
    let mut precisions = vec![];
    if ctx.f64 {
        precisions.push(Precision::F64);
    }
    if has("--f32") || !ctx.f64 {
        precisions.push(Precision::F32);
    }
    for n in grids {
        let probe = plate(model, n);
        let cells = probe.mesh.n_cells();
        println!("\n{model:?}, grid {}x{}x{} ({cells} cells)", n[0], n[1], n[2]);
        drop(probe);
        // the CPU's row, and the state the device must reach
        let mut cpu = plate(model, n);
        let mut cpu_time = f64::NAN;
        if cpu_steps > 0 {
            let mut second = 0.0;
            for k in 0..cpu_steps {
                cpu.settings.limiter = if k < cpu_steps / 2 { Limiter::FirstOrder } else { Limiter::Venkatakrishnan };
                let t = Instant::now();
                cpu.iterate().unwrap();
                if k >= cpu_steps / 2 {
                    second += t.elapsed().as_secs_f64();
                }
            }
            cpu_time = second / (cpu_steps - cpu_steps / 2) as f64;
            println!("  CPU: {:9.2} ms per iteration (second order, mean of {})", 1e3 * cpu_time, cpu_steps - cpu_steps / 2);
        }
        for prec in &precisions {
            let mut e = plate(model, n);
            let t0 = Instant::now();
            let mut g = match GpuGas::new(&e, *prec) {
                Ok(g) => g,
                Err(why) => {
                    println!("  GPU {prec:?}: not made: {why}");
                    continue;
                }
            };
            let setup = t0.elapsed().as_secs_f64();
            // the same first K iterations as the CPU's, for the comparison
            for k in 0..cpu_steps {
                e.settings.limiter = if k < cpu_steps / 2 { Limiter::FirstOrder } else { Limiter::Venkatakrishnan };
                g.iterate(&mut e).unwrap_or_else(|f| panic!("{f}"));
            }
            let mut agree = String::new();
            if cpu_steps > 0 {
                let mut host = plate(model, n);
                g.download(&mut host).unwrap();
                agree = format!(", {:.1e} from the CPU's state after {cpu_steps} iterations", distance(&cpu, &host));
            }
            // warm up (first order), then the timed second-order iterations
            e.settings.limiter = Limiter::FirstOrder;
            for _ in 0..warm {
                g.iterate(&mut e).unwrap_or_else(|f| panic!("{f}"));
            }
            e.settings.limiter = Limiter::Venkatakrishnan;
            g.iterate(&mut e).unwrap_or_else(|f| panic!("{f}"));
            let t = Instant::now();
            for _ in 0..steps {
                g.iterate(&mut e).unwrap_or_else(|f| panic!("{f}"));
            }
            let per = t.elapsed().as_secs_f64() / steps as f64;
            let speedup = if cpu_time.is_finite() { format!(", {:.1}x the CPU", cpu_time / per) } else { String::new() };
            println!("  GPU {prec:?}: {:9.3} ms per iteration, {:.1} M cell-iterations per second{speedup} (set-up {setup:.2} s){agree}", 1e3 * per, cells as f64 / per / 1e6);
        }
        // the solver contract of a run: begin, iterate, end, and the forces every iteration
        if !has("--no-contract") && ctx.f64 {
            let mut s = GasSolver::new(plate(model, n), "air", vec!["plate".into()], vec![]);
            s.first_order = warm + 1;
            match s.use_gpu(true) {
                Err(why) => println!("  GPU through the solver contract: not used: {why}"),
                Ok(_) => {
                    let specs = force_reports();
                    let one = |s: &mut GasSolver| {
                        s.begin_step(1.0).unwrap();
                        s.outer_iter(&[]).unwrap();
                        s.end_step().unwrap();
                        s.sample(&specs)
                    };
                    for _ in 0..warm + 2 {
                        one(&mut s);
                    }
                    let t = Instant::now();
                    let mut last = vec![];
                    for _ in 0..steps {
                        last = one(&mut s);
                    }
                    let per = t.elapsed().as_secs_f64() / steps as f64;
                    let speedup = if cpu_time.is_finite() { format!(", {:.1}x the CPU", cpu_time / per) } else { String::new() };
                    println!(
                        "  GPU through the solver contract, the forces after each iteration: {:9.3} ms per iteration{speedup}; Fx {:.4e} N, Fy {:.4e} N",
                        1e3 * per,
                        last[0].value,
                        last[1].value
                    );
                    // and what a restart file or a scene costs: the whole state back to the host
                    let t = Instant::now();
                    let names = s.fields().names(0).len();
                    let _ = s.fields().cell_values(0, "Pressure");
                    println!("  the fields of a scene ({names} of them) from the device: {:.3} s", t.elapsed().as_secs_f64());
                }
            }
        }
    }
}
