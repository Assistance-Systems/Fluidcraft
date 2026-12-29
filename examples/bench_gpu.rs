// SPDX-License-Identifier: AGPL-3.0-or-later
//! GPU throughput benchmark: a sphere in a 2n × n × n channel.
//!
//! cargo run --release --features gpu --example bench_gpu -- [n] [seconds]
//!
//! Prints MLUPS (million lattice cell updates per second) for
//!   1. the bare kernel, old memory layout (cell-major, AoS) and new (population-major, SoA),
//!      and in double precision where the GPU has 64-bit floats;
//!   2. a run loop like Studio's, the old way (wait for the GPU every chunk, read the whole
//!      field back every second for the pictures) and the new way (one chunk always queued,
//!      only the picture planes read back).
use fluidcraft::geometry::{Grid, Sphere};
use fluidcraft::gpu::GpuSolver;
use fluidcraft::solver::{Face, Obstacle, Setup, Solver};
use std::time::{Duration, Instant};

fn setup(n: usize, precision: fluidcraft::case::Precision) -> Setup {
    Setup {
        collision: Default::default(),
        grid: Grid::new([2 * n, n, n], [0.0; 3], 1.0),
        faces: [[Face::Velocity, Face::Pressure], [Face::Symmetry, Face::Velocity], [Face::Symmetry, Face::Velocity]],
        nu: 0.01,
        smagorinsky: None,
        obstacles: vec![Obstacle { shape: Box::new(Sphere { c: [n as f64 / 2.0, 0.0, 0.0], r: n as f64 / 8.0 }), measure: true }],
        velocity: Box::new(|_| [0.05, 0.0, 0.0]),
        ramp_steps: 0,
        incompressible: true,
        sponge: None,
        precision,
    }
}

fn kernel(cpu: &Solver, soa: bool) -> f64 {
    let mut g = GpuSolver::with_layout(cpu, soa).expect("GPU");
    g.step_n(20);
    let _ = g.take_force();
    let t = Instant::now();
    let mut steps = 0;
    while t.elapsed() < Duration::from_secs(3) {
        g.step_n(100);
        let _ = g.take_force();
        steps += 100;
    }
    cpu.grid.n() as f64 * steps as f64 / t.elapsed().as_secs_f64() / 1e6
}

/// A run loop like Studio's: chunks of about 100 ms, pictures once a second.
fn run_loop(cpu: &mut Solver, seconds: f64, new: bool) -> (f64, f64) {
    let mut g = GpuSolver::with_layout(cpu, new).expect("GPU");
    let n = cpu.grid.n();
    let (nx, ny, nz) = (cpu.grid.nx, cpu.grid.ny, cpu.grid.nz);
    let plane: Vec<u32> = (0..nx * ny).map(|c| (c + nx * ny * (nz / 2)) as u32).chain((0..nx * nz).map(|c| ((c % nx) + nx * (ny / 2 + ny * (c / nx))) as u32)).collect();
    g.step_n(20);
    let _ = g.take_force();
    let mut chunk = 10usize;
    let (start, mut last_pic, mut last) = (Instant::now(), Instant::now(), Instant::now());
    let (mut steps, mut pic_time) = (0usize, 0f64);
    while start.elapsed().as_secs_f64() < seconds {
        let k = if new {
            while g.in_flight() < 2 {
                // the pictures ride along with a chunk and come back with its forces
                let due = last_pic.elapsed() > Duration::from_secs(1);
                g.submit_picking(chunk, due.then_some(&plane[..]), true);
                if due {
                    last_pic = Instant::now();
                }
            }
            let c = g.collect().expect("chunk");
            if let Some((cells, pops)) = &c.picked {
                let t = Instant::now();
                fluidcraft::gpu::scatter(cpu, cells, pops);
                pic_time += t.elapsed().as_secs_f64();
            }
            c.steps
        } else {
            g.step_n(chunk);
            g.take_force().1
        };
        steps += k;
        let el = last.elapsed().as_secs_f64().max(1e-6);
        last = Instant::now();
        chunk = ((k as f64 * 0.1 / el).round() as usize).clamp(1, 5000);
        if !new && last_pic.elapsed() > Duration::from_secs(1) {
            let t = Instant::now();
            g.download(cpu);
            pic_time += t.elapsed().as_secs_f64();
            last_pic = Instant::now();
        }
    }
    let _ = g.take_force();
    (n as f64 * steps as f64 / start.elapsed().as_secs_f64() / 1e6, pic_time / start.elapsed().as_secs_f64())
}

fn main() {
    let n: usize = std::env::args().nth(1).and_then(|v| v.parse().ok()).unwrap_or(160);
    let seconds: f64 = std::env::args().nth(2).and_then(|v| v.parse().ok()).unwrap_or(15.0);
    let mut cpu = Solver::new(setup(n, fluidcraft::case::Precision::Single));
    let name = GpuSolver::new(&cpu).expect("GPU").adapter_name;
    println!("{name}\ngrid {} x {} x {} = {:.1} M cells (D3Q19 TRT)\n", 2 * n, n, n, cpu.grid.n() as f64 / 1e6);
    let aos = kernel(&cpu, false);
    let soa = kernel(&cpu, true);
    println!("kernel only, old layout (AoS):        {aos:8.0} MLUPS");
    println!("kernel only, new layout (SoA):        {soa:8.0} MLUPS  ({:+.0} %)", (soa / aos - 1.0) * 100.0);
    // double precision (64-bit populations), where the GPU computes in f64
    let cpu64 = Solver::new(setup(n, fluidcraft::case::Precision::Double));
    match GpuSolver::with_layout(&cpu64, true) {
        Ok(g) => {
            drop(g);
            let d = kernel(&cpu64, true);
            println!("kernel only, SoA, double precision:   {d:8.0} MLUPS  ({:.0} % of single)", d / soa * 100.0);
        }
        Err(e) => println!("double precision: {e}"),
    }
    drop(cpu64);
    let (old, old_pic) = run_loop(&mut cpu, seconds, false);
    println!("run loop, old (sync + full read-back): {old:8.0} MLUPS  (pictures cost {:.0} % of the time)", old_pic * 100.0);
    let (new, new_pic) = run_loop(&mut cpu, seconds, true);
    println!("run loop, new (queued + plane only):   {new:8.0} MLUPS  (pictures cost {:.0} % of the time)", new_pic * 100.0);
    println!("\nspeed-up of the run loop: {:.2}x", new / old);
}
