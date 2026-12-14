//! Runs the same small 3D cases on the CPU and the GPU and compares the results.
//! cargo run --release --features gpu --example gpu_check
use fluidcraft::geometry::{Cuboid, Grid, Sphere};
use fluidcraft::gpu::GpuSolver;
use fluidcraft::solver::{Collision, Face, Obstacle, Setup, Solver};

fn setup(les: bool, collision: Collision) -> Setup {
    let n = 10usize;
    let dx = 1.0 / n as f64;
    if !les {
        // laminar: quarter sphere, symmetry planes, velocity inlet and far field, pressure outlet
        Setup { collision,
            grid: Grid::new([80, 30, 30], [-3.0, 0.5 * dx, 0.5 * dx], dx),
            faces: [[Face::Velocity, Face::Pressure], [Face::Symmetry, Face::Velocity], [Face::Symmetry, Face::Velocity]],
            nu: 0.01,
            smagorinsky: None,
            obstacles: vec![Obstacle { shape: Box::new(Sphere { c: [0.0; 3], r: 0.5 }), measure: true }],
            velocity: Box::new(|_| [0.05, 0.0, 0.0]),
            ramp_steps: 50,
            incompressible: true,
            sponge: None,
            precision: Default::default(),
        }
    } else {
        // LES: square prism, periodic span, free-slip sides, sponge layer
        Setup { collision,
            grid: Grid::new([80, 40, 12], [-2.0 + 0.5 * dx, -2.0 + 0.5 * dx, 0.5 * dx], dx),
            faces: [[Face::Velocity, Face::Pressure], [Face::Symmetry, Face::Symmetry], [Face::Periodic, Face::Periodic]],
            nu: 1e-5,
            smagorinsky: Some(0.12),
            obstacles: vec![Obstacle {
                shape: Box::new(Cuboid { lo: [0.0, 0.0, f64::NEG_INFINITY], hi: [1.0, 1.0, f64::INFINITY] }),
                measure: true,
            }],
            velocity: Box::new(|_| [0.05, 0.0, 0.0]),
            ramp_steps: 50,
            incompressible: true,
            sponge: Some((8, 0.15)),
            precision: Default::default(),
        }
    }
}

fn main() {
    for (les, collision, soa) in [
        (false, Collision::Trt, true),
        (true, Collision::Trt, true),
        (false, Collision::Cumulant, true),
        (true, Collision::Cumulant, true),
        (false, Collision::Trt, false),
    ] {
        let steps = 400;
        let mut cpu = Solver::new(setup(les, collision));
        let mut gpu_host = Solver::new(setup(les, collision));
        let mut gpu = GpuSolver::with_layout(&gpu_host, soa).expect("GPU");
        let mut fc = [0f64; 3];
        for _ in 0..steps {
            cpu.step();
            for a in 0..3 {
                fc[a] += cpu.force[a];
            }
        }
        // in uneven chunks, so several are queued at once
        for k in [7, 93, 100, 200] {
            gpu.step_n(k);
        }
        let (mut fg, mut n, mut res) = ([0f64; 3], 0, None);
        while let Some(c) = gpu.collect() {
            for a in 0..3 {
                fg[a] += c.force[a];
            }
            n += c.steps;
            res = c.residual.or(res);
        }
        assert_eq!(n, steps);
        // residual of the last step: GPU (measured with the last chunk) against the CPU
        let (rc, rg) = (cpu.residuals(), res.expect("a residual with the last chunk"));
        // components at round-off level (z in a symmetric 2D-like flow) are compared to the largest
        let scale = rc.u.iter().fold(rc.rho, |m, v| m.max(*v));
        let rel = |a: f64, b: f64| (a - b).abs() / (a.abs() + 1e-3 * scale);
        let worst = rel(rc.rho, rg.rho).max((0..3).map(|k| rel(rc.u[k], rg.u[k])).fold(0.0, f64::max));
        println!("   residual last step: cpu rho {:.3e} u {:.3e}, gpu rho {:.3e} u {:.3e} (worst rel. diff {:.1e})", rc.rho, rc.u[0], rg.rho, rg.u[0], worst);
        assert!(worst < 0.05, "residuals differ: cpu {rc:?} gpu {rg:?}");
        // one plane read back on its own must match the full download
        let mut plane_host = Solver::new(setup(les, collision));
        let g = plane_host.grid;
        let plane: Vec<u32> = (0..g.nx * g.ny).map(|c| (c + g.nx * g.ny * (g.nz / 2)) as u32).collect();
        gpu.download_cells(&mut plane_host, &plane);
        gpu.download(&mut gpu_host);
        for &c in &plane {
            assert_eq!(plane_host.moments(c as usize), gpu_host.moments(c as usize), "plane read-back differs at cell {c}");
        }
        let (mut du, mut umax) = (0f32, 0f32);
        for i in 0..cpu.grid.n() {
            let (_, a) = cpu.moments(i);
            let (_, b) = gpu_host.moments(i);
            for k in 0..3 {
                du = du.max((a[k] - b[k]).abs());
                umax = umax.max(a[k].abs());
            }
        }
        println!(
            "{:?} {} {} on {}: {} steps, max |u_cpu - u_gpu| = {:.2e} (max |u| = {:.3}), mean drag cpu {:.6} gpu {:.6} (diff {:+.2e})",
            collision,
            if soa { "SoA" } else { "AoS" },
            if les { "LES + sponge + periodic" } else { "laminar + symmetry   " },
            gpu.adapter_name,
            steps,
            du,
            umax,
            fc[0] / steps as f64,
            fg[0] / steps as f64,
            (fg[0] - fc[0]) / fc[0]
        );
    }
}
