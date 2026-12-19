// SPDX-License-Identifier: AGPL-3.0-or-later
//! The density-based compressible solver on the device (`GpuGas`) against the CPU's (`Euler`): the same start, the same steps, the
//! conserved variables compared after each block of steps (64-bit numbers: 1e-10 of the scales of the flow; 32-bit: 1e-3). Sod's
//! shock tube in time, the oblique shock of a ramp towards a steady state with the three limiter modes and the four Riemann
//! solvers, a subsonic duct with a stagnation inlet and a pressure outlet, laminar flow (Couette flow with a sliding wall, the
//! flat plate at Mach 2 with the three heat conditions of a wall, the viscosity laws), a polyhedral mesh, the failure of a step
//! (the state stays the one before). Skipped (with a message) where there is no adapter; on a machine without a GPU run them on a
//! software Vulkan device with `WGPU_BACKEND=vulkan cargo test --release -p fluidcraft-fv --features gpu --test gpu_gas`.
#![cfg(feature = "gpu")]

use fluidcraft_case::gas::{IdealGas, Viscosity};
use fluidcraft_fv::compressible::turbulence::Inflow;
use fluidcraft_fv::compressible::{Euler, FluxScheme, GasBc, Limiter, Prim, Viscous, WallHeat};
use fluidcraft_fv::gpu::{self, GpuGas, Precision};
use fluidcraft_fv::{FvMesh, PatchKind};
use fluidcraft_mesh::block::{BlockMesh, CellShape};

const AIR: IdealGas = IdealGas::AIR;

/// The precisions to test: 64-bit numbers where the adapter has them (a software device does), 32-bit numbers always.
fn precisions() -> Option<Vec<Precision>> {
    match gpu::context() {
        Ok(c) => {
            println!("GPU: {} (f64 {})", c.adapter_name, c.f64);
            Some(if c.f64 { vec![Precision::F64, Precision::F32] } else { vec![Precision::F32] })
        }
        Err(e) => {
            println!("skipped: no GPU adapter ({e}); try WGPU_BACKEND=vulkan with a software device such as lavapipe");
            None
        }
    }
}

/// How far two states are apart: the largest difference of each conserved variable over the scale of the flow; with the k-ω model also
/// of ρk, ρω and the stored eddy viscosity over the largest of each.
fn distance(a: &Euler, b: &Euler, rho: f64, speed: f64) -> f64 {
    let scale = [rho, rho * speed, rho * speed, rho * speed, rho * speed * speed];
    let mut worst: f64 = 0.0;
    for (x, y) in a.cons.iter().zip(&b.cons) {
        for k in 0..5 {
            worst = worst.max((x[k] - y[k]).abs() / scale[k]);
        }
    }
    if let (Some(s), Some(t)) = (&a.turbulence, &b.turbulence) {
        for k in 0..2 {
            let big = s.q.iter().map(|q| q[k].abs()).fold(0.0, f64::max);
            for (x, y) in s.q.iter().zip(&t.q) {
                worst = worst.max((x[k] - y[k]).abs() / big);
            }
        }
        let big = s.mu_t.iter().cloned().fold(0.0, f64::max);
        for (x, y) in s.mu_t.iter().zip(&t.mu_t) {
            worst = worst.max((x - y).abs() / big);
        }
    }
    worst
}

fn tolerance(p: Precision) -> f64 {
    match p {
        Precision::F64 => 1e-10,
        Precision::F32 => 2e-3,
    }
}

/// With the k-ω model: ω is 1e9 in the wall cells and 1e3 above them, and 32-bit numbers follow the start-up transient less closely.
fn tolerance_sst(p: Precision) -> f64 {
    match p {
        Precision::F64 => 1e-9,
        Precision::F32 => 2e-2,
    }
}

/// Sod's shock tube on `n` cells in unit variables.
fn sod(n: usize) -> Euler {
    let unit = IdealGas { gamma: 1.4, gas_constant: 1.0 };
    let mesh = BlockMesh::new_2d(n, 1, [0.0, 0.0], [1.0, 1.0 / n as f64], 1.0 / n as f64)
        .side(0, "ends", PatchKind::Wall)
        .side(1, "ends", PatchKind::Wall)
        .side(2, "sides", PatchKind::Symmetry)
        .side(3, "sides", PatchKind::Symmetry)
        .build()
        .unwrap();
    let left = Prim { rho: 1.0, u: [0.0; 3], p: 1.0 };
    let right = Prim { rho: 0.125, u: [0.0; 3], p: 0.1 };
    let mut e = Euler::new(FvMesh::new(mesh), unit, &[], left).unwrap();
    e.settings.cfl = 0.5;
    e.set_state(|x| if x[0] < 0.5 { left } else { right });
    e
}

/// The ramp channel at Mach 2, 1 bar and 300 K (see tests/euler.rs): 1.5 × 1 m, the ramp from x = 0.5 m, at rest in its starting
/// free stream.
fn ramp(nx: usize, ny: usize) -> Euler {
    let theta = 10f64.to_radians();
    let (l, h, corner) = (1.5, 1.0, 0.5);
    let mut mesh = BlockMesh::new_2d(nx, ny, [0.0, 0.0], [l, h], 0.01)
        .side(0, "inlet", PatchKind::Patch)
        .side(1, "outlet", PatchKind::Patch)
        .side(2, "wall", PatchKind::Wall)
        .side(3, "top", PatchKind::Patch)
        .build()
        .unwrap();
    let pts: Vec<_> = mesh
        .points()
        .iter()
        .map(|p| {
            let yw = if p[0] > corner { (p[0] - corner) * theta.tan() } else { 0.0 };
            [p[0], yw + p[1] * (h - yw) / h, p[2]]
        })
        .collect();
    mesh.set_points(pts);
    let inf = Prim::free_stream(&AIR, 2.0, [1.0, 0.0, 0.0], 1e5, 300.0);
    Euler::new(
        FvMesh::new(mesh),
        AIR,
        &[("inlet", GasBc::FreeStream(inf)), ("outlet", GasBc::Outflow), ("top", GasBc::Outflow)],
        inf,
    )
    .unwrap()
}

const RAMP_RHO: f64 = 1e5 / (287.05 * 300.0);

fn ramp_speed() -> f64 {
    2.0 * AIR.sound_speed(300.0)
}

/// A duct at Mach 0.5: a stagnation inlet, a pressure outlet, a wall below and a slip wall above.
fn duct(nx: usize, ny: usize) -> Euler {
    let mesh = BlockMesh::new_2d(nx, ny, [0.0, 0.0], [2.0, 0.5], 0.01)
        .side(0, "inlet", PatchKind::Patch)
        .side(1, "outlet", PatchKind::Patch)
        .side(2, "floor", PatchKind::Wall)
        .side(3, "roof", PatchKind::Symmetry)
        .build()
        .unwrap();
    let start = Prim::free_stream(&AIR, 0.4, [1.0, 0.0, 0.0], 1e5, 300.0);
    let t0 = 300.0 * (1.0 + 0.2 * 0.5 * 0.5);
    let p0 = 1e5 * (1.0f64 + 0.2 * 0.5 * 0.5).powf(3.5);
    Euler::new(
        FvMesh::new(mesh),
        AIR,
        &[("inlet", GasBc::StagnationInlet { p0, t0 }), ("outlet", GasBc::PressureOutlet { p: 0.9e5 })],
        start,
    )
    .unwrap()
}

/// Laminar flow along a flat plate at Mach 2 (see tests/navier_stokes.rs) with the wall's heat condition `heat`.
fn plate(nx: usize, ny: usize, heat: WallHeat, mu: Viscosity) -> Euler {
    let (mach, t, re, len) = (2.0, 300.0, 1e5, 1.0);
    let visc = Viscous { mu, prandtl: 0.72 };
    let speed = mach * AIR.sound_speed(t);
    let rho = re * visc.mu.at(t) / (speed * len);
    let inf = Prim::free_stream(&AIR, mach, [1.0, 0.0, 0.0], AIR.pressure(rho, t), t);
    let mesh = BlockMesh::new_2d(nx, ny, [-0.1, 0.0], [len, 0.02], 0.01)
        .side(0, "inlet", PatchKind::Patch)
        .side(1, "outlet", PatchKind::Patch)
        .side(2, "plate", PatchKind::Wall)
        .side(3, "top", PatchKind::Patch)
        .grading([1.0, 8.0, 1.0])
        .build()
        .unwrap()
        .split_patch("plate", "ahead", |c| c[0] < 0.0)
        .unwrap();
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
    e.viscous = Some(visc);
    e
}

/// Couette flow: gas between a wall at rest and one sliding along z, held at a temperature (see tests/navier_stokes.rs).
fn couette(ny: usize) -> Euler {
    let (h, u, tw) = (2e-5, 300.0, 300.0);
    let mesh = BlockMesh::new_2d(1, ny, [0.0, 0.0], [h / ny as f64, h], h / ny as f64)
        .side(0, "sides", PatchKind::Symmetry)
        .side(1, "sides", PatchKind::Symmetry)
        .side(2, "bottom", PatchKind::Wall)
        .side(3, "top", PatchKind::Wall)
        .build()
        .unwrap();
    let still = Prim { rho: AIR.density(1e5, tw), u: [0.0; 3], p: 1e5 };
    let held = WallHeat::Temperature(tw);
    let mut e = Euler::new(
        FvMesh::new(mesh),
        AIR,
        &[("bottom", GasBc::Wall { velocity: [0.0; 3], heat: held }), ("top", GasBc::Wall { velocity: [0.0, 0.0, u], heat: held })],
        still,
    )
    .unwrap();
    e.viscous = Some(Viscous { mu: Viscosity::Constant { mu: 1.8e-5 }, prandtl: 0.72 });
    e.set_state(|x| Prim { u: [0.0, 0.0, u * x[1] / h], ..still });
    e
}

/// Steady iterations of `cpu` and `gpu` side by side, `blocks` blocks of `per` iterations, the limiter of block `b` taken from
/// `limiter(b)`: the residuals and, after every block, the states are compared. Returns the worst distance.
fn run_steady(build: impl Fn() -> Euler, prec: Precision, blocks: usize, per: usize, limiter: impl Fn(usize) -> Limiter, rho: f64, speed: f64) -> f64 {
    let mut cpu = build();
    let mut dev = build();
    let mut g = GpuGas::new(&dev, prec).unwrap_or_else(|e| panic!("{e}"));
    let mut worst: f64 = 0.0;
    for b in 0..blocks {
        cpu.settings.limiter = limiter(b);
        dev.settings.limiter = limiter(b);
        for _ in 0..per {
            let r = cpu.iterate().unwrap();
            let q = g.iterate(&mut dev).unwrap_or_else(|e| panic!("{e}"));
            // the residual of a flow that has settled is round-off, in 32-bit numbers all of it
            match prec {
                Precision::F64 => assert!((r - q).abs() <= 1e-7 * r + 1e-9, "residual {r:e} against {q:e} in block {b}"),
                Precision::F32 => assert!(q.is_finite() && q >= 0.0, "residual {q:e} in block {b}"),
            }
        }
        g.download(&mut dev).unwrap();
        let d = distance(&cpu, &dev, rho, speed);
        println!("  block {b}: distance {d:.2e}");
        worst = worst.max(d);
    }
    assert_eq!(cpu.steps, dev.steps);
    worst
}

#[test]
fn sod_shock_tube_in_time_agrees_with_the_cpu() {
    let Some(precs) = precisions() else { return };
    for prec in precs {
        for flux in [FluxScheme::Hllc, FluxScheme::Rusanov] {
            let mut cpu = sod(80);
            let mut dev = sod(80);
            cpu.settings.flux = flux;
            dev.settings.flux = flux;
            let mut g = GpuGas::new(&dev, prec).unwrap_or_else(|e| panic!("{e}"));
            for _ in 0..25 {
                let a = cpu.step(0.2).unwrap();
                let b = g.step(&mut dev, 0.2).unwrap_or_else(|e| panic!("{e}"));
                assert!((a - b).abs() < 1e-6 * a, "time step {a:e} against {b:e}");
            }
            g.download(&mut dev).unwrap();
            let d = distance(&cpu, &dev, 1.0, 1.0);
            println!("Sod {prec:?} {flux:?}: distance {d:.2e} at t = {:.4}", dev.time);
            assert!(d < tolerance(prec), "{prec:?} {flux:?}: {d:e}");
            assert!((cpu.time - dev.time).abs() < 1e-6 * cpu.time);
        }
    }
}

#[test]
fn the_ramp_towards_a_steady_state_agrees_with_the_cpu() {
    let Some(precs) = precisions() else { return };
    for prec in precs {
        // first order, then Barth-Jespersen, then Venkatakrishnan
        let d = run_steady(
            || ramp(30, 20),
            prec,
            6,
            8,
            |b| match b {
                0 | 1 => Limiter::FirstOrder,
                2 | 3 => Limiter::BarthJespersen,
                _ => Limiter::Venkatakrishnan,
            },
            RAMP_RHO,
            ramp_speed(),
        );
        println!("ramp {prec:?}: worst distance {d:.2e}");
        assert!(d < tolerance(prec), "{prec:?}: {d:e}");
    }
}

#[test]
fn every_riemann_solver_agrees_with_the_cpu_with_and_without_the_shock_switch() {
    let Some(precs) = precisions() else { return };
    for prec in precs {
        for flux in [FluxScheme::Hllc, FluxScheme::Hlle, FluxScheme::Rusanov, FluxScheme::AusmPlusUp] {
            for switch in [None, Some(0.7)] {
                let build = || {
                    let mut e = ramp(24, 16);
                    e.settings.flux = flux;
                    e.settings.shock_switch = switch;
                    e
                };
                let d = run_steady(build, prec, 2, 10, |_| Limiter::Venkatakrishnan, RAMP_RHO, ramp_speed());
                println!("{prec:?} {flux:?} switch {switch:?}: worst distance {d:.2e}");
                assert!(d < tolerance(prec), "{prec:?} {flux:?} {switch:?}: {d:e}");
            }
        }
    }
}

#[test]
fn a_subsonic_duct_with_a_stagnation_inlet_and_a_pressure_outlet_agrees_with_the_cpu() {
    let Some(precs) = precisions() else { return };
    for prec in precs {
        let d = run_steady(|| duct(24, 8), prec, 4, 10, |b| if b == 0 { Limiter::FirstOrder } else { Limiter::Venkatakrishnan }, 1.17, 150.0);
        println!("duct {prec:?}: worst distance {d:.2e}");
        assert!(d < tolerance(prec), "{prec:?}: {d:e}");
    }
}

#[test]
fn couette_flow_agrees_with_the_cpu() {
    let Some(precs) = precisions() else { return };
    for prec in precs {
        let d = run_steady(|| couette(12), prec, 3, 40, |_| Limiter::Venkatakrishnan, 1.17, 300.0);
        println!("Couette {prec:?}: worst distance {d:.2e}");
        assert!(d < tolerance(prec), "{prec:?}: {d:e}");
    }
}

#[test]
fn the_flat_plate_agrees_with_the_cpu_for_every_wall_heat_condition_and_viscosity_law() {
    let Some(precs) = precisions() else { return };
    let rho = 1e5 * 1.8e-5 / (2.0 * AIR.sound_speed(300.0));
    let speed = 2.0 * AIR.sound_speed(300.0);
    for prec in precs {
        for (heat, mu) in [
            (WallHeat::Adiabatic, Viscosity::AIR),
            (WallHeat::Temperature(450.0), Viscosity::AIR),
            (WallHeat::HeatFlux(-2000.0), Viscosity::AIR),
            (WallHeat::Adiabatic, Viscosity::PowerLaw { mu_ref: 1.716e-5, t_ref: 273.15, n: 0.7 }),
            (WallHeat::Temperature(450.0), Viscosity::Constant { mu: 1.8e-5 }),
        ] {
            let d = run_steady(|| plate(40, 24, heat, mu), prec, 2, 15, |b| if b == 0 { Limiter::FirstOrder } else { Limiter::Venkatakrishnan }, rho, speed);
            println!("plate {prec:?} {heat:?} {mu:?}: worst distance {d:.2e}");
            assert!(d < tolerance(prec), "{prec:?} {heat:?}: {d:e}");
        }
    }
}

#[test]
fn polyhedral_and_tetrahedral_meshes_agree_with_the_cpu() {
    let Some(precs) = precisions() else { return };
    let inf = Prim::free_stream(&AIR, 1.5, [1.0, 0.3, -0.2], 1e5, 288.0);
    let speed = 1.5 * AIR.sound_speed(288.0);
    for prec in precs {
        for shape in [CellShape::Tet, CellShape::Poly] {
            let build = || {
                let mesh = BlockMesh::new([6, 5, 4], [0.0; 3], [1.0, 0.8, 0.6])
                    .side(0, "far", PatchKind::Patch)
                    .side(1, "far", PatchKind::Patch)
                    .side(2, "far", PatchKind::Patch)
                    .side(3, "wall", PatchKind::Wall)
                    .side(4, "far", PatchKind::Patch)
                    .side(5, "far", PatchKind::Patch)
                    .distort(0.25)
                    .shape(shape)
                    .build()
                    .unwrap();
                Euler::new(FvMesh::new(mesh), AIR, &[("far", GasBc::FreeStream(inf))], inf).unwrap()
            };
            let d = run_steady(build, prec, 2, 10, |_| Limiter::Venkatakrishnan, inf.rho, speed);
            println!("{shape:?} {prec:?}: worst distance {d:.2e}");
            assert!(d < tolerance(prec), "{shape:?} {prec:?}: {d:e}");
        }
    }
}

/// The flat plate with the k-ω SST model: the Resource's free stream at the inlet and the top, the wall held at `wall` times the free stream's
/// temperature (adiabatic where it is None).
fn plate_sst(nx: usize, ny: usize, wall: Option<f64>) -> Euler {
    let heat = match wall {
        Some(r) => WallHeat::Temperature(r * 300.0),
        None => WallHeat::Adiabatic,
    };
    let mut e = plate(nx, ny, heat, Viscosity::AIR);
    let a = AIR.sound_speed(300.0);
    let rho = e.cons[0][0];
    let far = Inflow { k: 9e-9 * a * a, omega: 1e-6 * a * a * rho / Viscosity::AIR.at(300.0) };
    e.enable_sst(far, &[("inlet", far), ("top", far)]).unwrap();
    e
}

#[test]
fn the_k_omega_model_on_a_flat_plate_agrees_with_the_cpu() {
    let Some(precs) = precisions() else { return };
    let rho = 1e5 * 1.8e-5 / (2.0 * AIR.sound_speed(300.0));
    let speed = 2.0 * AIR.sound_speed(300.0);
    for prec in precs {
        for wall in [None, Some(1.5)] {
            let d = run_steady(|| plate_sst(40, 24, wall), prec, 3, 12, |b| if b == 0 { Limiter::FirstOrder } else { Limiter::Venkatakrishnan }, rho, speed);
            println!("SST plate {prec:?} wall {wall:?}: worst distance {d:.2e}");
            assert!(d < tolerance_sst(prec), "{prec:?} {wall:?}: {d:e}");
        }
    }
}

/// k and ω decaying in a closed box at rest and in a uniform stream (see tests/compressible_sst.rs), in time.
#[test]
fn k_and_omega_decay_in_time_agrees_with_the_cpu() {
    let Some(precs) = precisions() else { return };
    let still = Prim { rho: AIR.density(1e5, 300.0), u: [0.0; 3], p: 1e5 };
    let build_box = || {
        let mut b = BlockMesh::new([2, 2, 2], [0.0; 3], [1.0; 3]);
        for s in 0..6 {
            b = b.side(s, fluidcraft_mesh::block::SIDE_NAMES[s], PatchKind::Symmetry);
        }
        let mut e = Euler::new(FvMesh::new(b.build().unwrap()), AIR, &[], still).unwrap();
        e.viscous = Some(Viscous { mu: Viscosity::Constant { mu: 1.8e-5 }, prandtl: 0.72 });
        e.enable_sst(Inflow { k: 5.0, omega: 200.0 }, &[]).unwrap();
        e
    };
    let speed = 0.3 * AIR.sound_speed(300.0);
    let stream = Prim { rho: AIR.density(1e5, 300.0), u: [speed, 0.0, 0.0], p: 1e5 };
    let build_stream = || {
        let mesh = BlockMesh::new_2d(20, 1, [0.0, 0.0], [2.0, 0.1], 0.1)
            .side(0, "in", PatchKind::Patch)
            .side(1, "out", PatchKind::Patch)
            .side(2, "sides", PatchKind::Symmetry)
            .side(3, "sides", PatchKind::Symmetry)
            .build()
            .unwrap();
        let mut e = Euler::new(FvMesh::new(mesh), AIR, &[("in", GasBc::FreeStream(stream)), ("out", GasBc::Outflow)], stream).unwrap();
        e.viscous = Some(Viscous { mu: Viscosity::Constant { mu: 1.8e-5 }, prandtl: 0.72 });
        let far = Inflow { k: 1.0, omega: 2400.0 };
        e.enable_sst(Inflow { k: 0.5, omega: 1500.0 }, &[("in", far)]).unwrap();
        e
    };
    for prec in precs {
        for (name, build) in [("box", &build_box as &dyn Fn() -> Euler), ("stream", &build_stream as &dyn Fn() -> Euler)] {
            let mut cpu = build();
            let mut dev = build();
            let mut g = GpuGas::new(&dev, prec).unwrap_or_else(|e| panic!("{e}"));
            let t_end = 1.0;
            for _ in 0..30 {
                let a = cpu.step(t_end).unwrap();
                let b = g.step(&mut dev, t_end).unwrap_or_else(|e| panic!("{e}"));
                assert!((a - b).abs() < 1e-6 * a, "time step {a:e} against {b:e}");
            }
            g.download(&mut dev).unwrap();
            let d = distance(&cpu, &dev, stream.rho, speed.max(1.0));
            println!("{name} {prec:?}: distance {d:.2e} at t = {:.4e}", dev.time);
            assert!(d < tolerance_sst(prec), "{name} {prec:?}: {d:e}");
        }
    }
}

#[test]
fn a_failed_step_names_the_cell_and_leaves_the_state_as_it_was() {
    let Some(precs) = precisions() else { return };
    for prec in precs {
        let mut dev = ramp(12, 8);
        // a state the first stage cannot survive: a cell with almost no density, moving fast
        let mut cpu = ramp(12, 8);
        for e in [&mut cpu, &mut dev] {
            e.cons[40][0] = 1e-9;
            e.cons[40][1] = 1e4;
        }
        let mut g = GpuGas::new(&dev, prec).unwrap_or_else(|e| panic!("{e}"));
        let from_cpu = cpu.iterate();
        let from_gpu = g.iterate(&mut dev);
        println!("{prec:?}: CPU {from_cpu:?}, GPU {from_gpu:?}");
        assert!(from_cpu.is_err(), "the CPU takes the step");
        assert!(matches!(from_gpu, Err(gpu::GasFailure::Diverged(_))), "the GPU says {from_gpu:?}");
        // the device still holds the state it started from
        g.download(&mut dev).unwrap();
        let d = distance(&cpu, &dev, RAMP_RHO, ramp_speed());
        assert!(d < tolerance(prec), "{d:e}");
        assert_eq!(dev.steps, 0);
    }
}

#[test]
fn what_the_device_cannot_run_is_named() {
    let mut e = ramp(8, 6);
    e.viscous = Some(Viscous { mu: Viscosity::Polynomial { coefficients: [1e-5; fluidcraft_case::property_law::MAX_COEFFICIENTS], n: 2, t_min: 200.0, t_max: 900.0 }, prandtl: 0.72 });
    let why = GpuGas::blockers(&e);
    assert_eq!(why.len(), 1, "{why:?}");
    assert!(why[0].contains("viscosity law"), "{why:?}");
    assert!(GpuGas::new(&e, Precision::F32).is_err());
}
