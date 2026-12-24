// SPDX-License-Identifier: AGPL-3.0-or-later
//! The density-based compressible solver on the device (`GpuGas`) against the CPU's (`Euler`): the same start, the same steps, the
//! conserved variables compared after each block of steps (64-bit numbers: 1e-10 of the scales of the flow; 32-bit: 1e-3). Sod's
//! shock tube in time, the oblique shock of a ramp towards a steady state with the three limiter modes and the four Riemann
//! solvers, a subsonic duct with a stagnation inlet and a pressure outlet, laminar flow (Couette flow with a sliding wall, the
//! flat plate at Mach 2 with the three heat conditions of a wall, the viscosity laws), a polyhedral mesh, the failure of a step
//! (the state stays the one before). Skipped (with a message) where there is no adapter; on a machine without a GPU run them on a
//! software Vulkan device with `WGPU_BACKEND=vulkan cargo test --release -p fluidcraft-fv --features gpu --test gpu_gas`.
#![cfg(feature = "gpu")]

use fluidcraft_case::checkpoint::{Checkpointable, Reader, Writer};
use fluidcraft_case::gas::{IdealGas, Viscosity};
use fluidcraft_case::solver::{ReportQuantity, ReportSpec, Solver};
use fluidcraft_fv::compressible::solver::GasSolver;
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
    Euler::new(FvMesh::new(mesh), AIR, &[("inlet", GasBc::FreeStream(inf)), ("outlet", GasBc::Outflow), ("top", GasBc::Outflow)], inf).unwrap()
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
    Euler::new(FvMesh::new(mesh), AIR, &[("inlet", GasBc::StagnationInlet { p0, t0 }), ("outlet", GasBc::PressureOutlet { p: 0.9e5 })], start).unwrap()
}

/// Laminar flow along a flat plate at Mach 2 (see tests/navier_stokes.rs) with the wall's heat condition `heat`.
fn plate(nx: usize, ny: usize, heat: WallHeat, mu: Viscosity) -> Euler {
    plate_in([1.0, 0.0, 0.0], nx, ny, heat, mu)
}

/// [`plate`] in a stream along `direction`.
fn plate_in(direction: [f64; 3], nx: usize, ny: usize, heat: WallHeat, mu: Viscosity) -> Euler {
    let (mach, t, re, len) = (2.0, 300.0, 1e5, 1.0);
    let visc = Viscous { mu, prandtl: 0.72 };
    let speed = mach * AIR.sound_speed(t);
    let rho = re * visc.mu.at(t) / (speed * len);
    let inf = Prim::free_stream(&AIR, mach, direction, AIR.pressure(rho, t), t);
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
    let mut e =
        Euler::new(FvMesh::new(mesh), AIR, &[("bottom", GasBc::Wall { velocity: [0.0; 3], heat: held }), ("top", GasBc::Wall { velocity: [0.0, 0.0, u], heat: held })], still)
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
///
/// The stream comes down on the plate at a slope of 1 in 20, so that gas enters through the top. In a stream exactly along the plate the
/// flow through the top is zero but for round-off, and the sign of the round-off decides whether a face of the top has the k and ω of the
/// inflow or of its cell. No two machines agree on that: the CPU's own solver, its state changed in the last digit, has k of the top row
/// of cells 1e-6 off (density, velocity and energy 1e-14), and so had an RTX 4070 Ti. With the slope the CPU's k is within 1e-14 of
/// itself and its eddy viscosity within 5e-11, so the bounds of these tests need not be wider for it.
fn plate_sst(nx: usize, ny: usize, wall: Option<f64>) -> Euler {
    let heat = match wall {
        Some(r) => WallHeat::Temperature(r * 300.0),
        None => WallHeat::Adiabatic,
    };
    let mut e = plate_in([1.0, -0.05, 0.0], nx, ny, heat, Viscosity::AIR);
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

/// How far the loads the device gives for the current state are from the CPU's: the pressure of the cell by each boundary face, and on
/// the wall faces the shear stress, the heat flux and the temperature, each over the largest of its kind.
fn loads_distance(cpu: &Euler, w: &gpu::WallData) -> f64 {
    let ni = cpu.mesh.n_internal();
    let own = cpu.mesh.mesh.owner();
    let nb = cpu.mesh.mesh.n_faces() - ni;
    let loads = cpu.boundary_loads();
    // the device makes the loads for the faces that carry flux: all but the front and back faces of a 2D mesh
    let carries = |i: usize| cpu.mesh.boundary_kind(ni + i) != PatchKind::Empty;
    for i in 0..nb {
        assert_eq!(w.has(i), carries(i), "face {i}");
    }
    assert!((0..nb).any(carries));
    let big = |f: &dyn Fn(usize) -> f64| (0..nb).filter(|&i| carries(i)).map(|i| f(i).abs()).fold(0.0, f64::max).max(1e-300);
    let p_big = big(&|i| cpu.prim(own[ni + i]).p);
    let shear_big = big(&|i| loads[i].map_or(0.0, |l| l.shear.iter().map(|x| x * x).sum::<f64>().sqrt()));
    let heat_big = big(&|i| loads[i].map_or(0.0, |l| l.heat));
    let t_big = big(&|i| loads[i].map_or(0.0, |l| l.temperature));
    let mut worst: f64 = 0.0;
    for i in (0..nb).filter(|&i| carries(i)) {
        worst = worst.max((cpu.prim(own[ni + i]).p - w.pressure(i)).abs() / p_big);
        match (loads[i], w.load(i)) {
            (None, None) => {}
            (Some(a), Some(b)) => {
                for k in 0..3 {
                    worst = worst.max((a.shear[k] - b.shear[k]).abs() / shear_big);
                }
                worst = worst.max((a.heat - b.heat).abs() / heat_big);
                worst = worst.max((a.temperature - b.temperature).abs() / t_big);
            }
            (a, b) => panic!("face {i}: the CPU has a wall load {a:?}, the device {b:?}"),
        }
    }
    worst
}

#[test]
fn the_loads_on_the_walls_agree_with_the_cpu() {
    let Some(precs) = precisions() else { return };
    type Build = Box<dyn Fn() -> Euler>;
    let cases: Vec<(&str, Build)> = vec![
        // inviscid: the wall of the ramp has the temperature of the gas next to it and no shear
        ("ramp", Box::new(|| ramp(30, 20))),
        ("Couette flow, a wall that slides", Box::new(|| couette(12))),
        ("plate, adiabatic", Box::new(|| plate(40, 24, WallHeat::Adiabatic, Viscosity::AIR))),
        ("plate, held at 450 K", Box::new(|| plate(40, 24, WallHeat::Temperature(450.0), Viscosity::AIR))),
        ("plate, a heat flux", Box::new(|| plate(40, 24, WallHeat::HeatFlux(-2000.0), Viscosity::PowerLaw { mu_ref: 1.716e-5, t_ref: 273.15, n: 0.7 }))),
        ("plate with the k-omega model", Box::new(|| plate_sst(40, 24, Some(1.5)))),
    ];
    for prec in precs {
        for (name, build) in &cases {
            let mut cpu = build();
            let mut dev = build();
            let mut g = GpuGas::new(&dev, prec).unwrap_or_else(|e| panic!("{e}"));
            for n in 0..30 {
                cpu.settings.limiter = if n < 10 { Limiter::FirstOrder } else { Limiter::Venkatakrishnan };
                dev.settings.limiter = cpu.settings.limiter;
                cpu.iterate().unwrap();
                g.iterate(&mut dev).unwrap_or_else(|e| panic!("{e}"));
            }
            // the loads twice: the second time the plan is there already
            for _ in 0..2 {
                let w = g.wall_data(&dev).unwrap_or_else(|e| panic!("{e}"));
                let d = loads_distance(&cpu, &w);
                println!("loads, {name} {prec:?}: distance {d:.2e}");
                let tol = match prec {
                    Precision::F64 => 1e-9,
                    Precision::F32 => 2e-2,
                };
                assert!(d < tol, "{name} {prec:?}: {d:e}");
            }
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

// ---- through the solver contract (GasSolver) --------------------------------------------------------------------------------------------

/// A pair of solvers on the same case, the second on the GPU (None where there is no adapter with 64-bit floats).
fn solver_pair(build: impl Fn() -> Euler, walls: &[&str], transient: bool) -> Option<(GasSolver, GasSolver)> {
    match gpu::context() {
        Ok(c) if c.f64 => {}
        _ => {
            println!("skipped: no GPU adapter with 64-bit floats; try WGPU_BACKEND=vulkan with a software device such as lavapipe");
            return None;
        }
    }
    let make = || {
        let mut s = GasSolver::new(build(), "air", walls.iter().map(|w| w.to_string()).collect(), vec![walls.iter().map(|w| w.to_string()).collect()]);
        s.transient = transient;
        s.first_order = if transient { 4 } else { 8 };
        s
    };
    let cpu = make();
    let mut dev = make();
    let name = dev.use_gpu(true).unwrap_or_else(|e| panic!("the GPU is not used: {e}"));
    println!("on the GPU: {name}");
    assert!(dev.gpu_active());
    assert_eq!(dev.device_label().unwrap(), format!("GPU, {name}, 64-bit numbers"));
    assert!(cpu.device_label().is_none());
    Some((cpu, dev))
}

/// The largest difference of field `name` of the two solvers over the largest value (NaN where both have NaN: the cells away from a wall).
fn field_distance(a: &GasSolver, b: &GasSolver, name: &str) -> f64 {
    let x = a.fields().cell_values(0, name).unwrap_or_else(|| panic!("the CPU has no field {name}"));
    let y = b.fields().cell_values(0, name).unwrap_or_else(|| panic!("the GPU has no field {name}"));
    assert_eq!(x.len(), y.len(), "{name}");
    let big = x.iter().filter(|v| v.is_finite()).fold(0.0f64, |m, v| m.max(v.abs())).max(1e-300);
    let mut worst: f64 = 0.0;
    for (p, q) in x.iter().zip(y.iter()) {
        if p.is_nan() && q.is_nan() {
            continue;
        }
        worst = worst.max((p - q).abs() / big);
    }
    worst
}

fn face_field_distance(a: &GasSolver, b: &GasSolver, name: &str) -> f64 {
    let x = a.fields().boundary_values(0, name).unwrap_or_else(|| panic!("the CPU has no boundary field {name}"));
    let y = b.fields().boundary_values(0, name).unwrap_or_else(|| panic!("the GPU has no boundary field {name}"));
    let big = x.iter().filter(|v| v.is_finite()).fold(0.0f64, |m, v| m.max(v.abs())).max(1e-300);
    x.iter().zip(y.iter()).filter(|(p, q)| !(p.is_nan() && q.is_nan())).map(|(p, q)| (p - q).abs() / big).fold(0.0, f64::max)
}

fn force_reports() -> Vec<ReportSpec> {
    let force = |id: &str, d: [f64; 3]| ReportSpec { id: id.into(), quantity: ReportQuantity::Force { body: None, direction: d } };
    vec![
        force("Fx", [1.0, 0.0, 0.0]),
        force("Fy", [0.0, 1.0, 0.0]),
        ReportSpec { id: "Mz".into(), quantity: ReportQuantity::Moment { body: None, axis: [0.0, 0.0, 1.0], origin: [0.2, 0.1, 0.0] } },
    ]
}

/// What a run reads every step, side by side: the residual, the forces and moment of the report specs, the loads of the body.
fn compare_step(cpu: &GasSolver, dev: &GasSolver, step: usize, residual: Option<(f64, f64)>) {
    if let Some((r, q)) = residual {
        assert!((r - q).abs() <= 1e-7 * r + 1e-9, "step {step}: residual {r:e} against {q:e}");
    }
    let specs = force_reports();
    let (a, b) = (cpu.sample(&specs), dev.sample(&specs));
    assert_eq!(a.len(), b.len());
    let big = a.iter().map(|s| s.value.abs()).fold(0.0, f64::max).max(1e-300);
    for (x, y) in a.iter().zip(&b) {
        assert!((x.value - y.value).abs() <= 1e-9 * big, "step {step}: {} {:e} against {:e}", x.id, x.value, y.value);
    }
    let (la, lb) = (cpu.body_loads(), dev.body_loads());
    let big = la.iter().flat_map(|l| l.force).map(f64::abs).fold(0.0, f64::max).max(1e-300);
    for (x, y) in la.iter().zip(&lb) {
        for k in 0..3 {
            assert!((x.force[k] - y.force[k]).abs() <= 1e-9 * big, "step {step}: body force {:?} against {:?}", x.force, y.force);
        }
    }
}

const FIELDS: [&str; 10] =
    ["Velocity", "Pressure", "Absolute pressure", "Absolute total pressure", "Density", "Temperature", "Mach number", "Total temperature", "Total pressure", "Schlieren"];

#[test]
fn a_run_through_the_solver_contract_agrees_with_the_cpu() {
    for (name, walls, sst) in [("ramp", "wall", false), ("plate", "plate", false), ("plate with the k-omega model", "plate", true)] {
        let build = || match (name, sst) {
            ("ramp", _) => ramp(30, 20),
            (_, false) => plate(40, 24, WallHeat::Temperature(450.0), Viscosity::AIR),
            _ => plate_sst(40, 24, Some(1.5)),
        };
        let Some((mut cpu, mut dev)) = solver_pair(build, &[walls], false) else { return };
        for step in 0..40 {
            for s in [&mut cpu, &mut dev] {
                s.begin_step(1.0).unwrap();
            }
            let a = cpu.outer_iter(&[]).unwrap();
            let b = dev.outer_iter(&[]).unwrap();
            for s in [&mut cpu, &mut dev] {
                s.end_step().unwrap();
            }
            // the forces every step, as a run takes them: the device hands over only its wall faces' numbers
            compare_step(&cpu, &dev, step, Some((a.residuals[0].value, b.residuals[0].value)));
        }
        assert_eq!((cpu.time(), cpu.steps()), (dev.time(), dev.steps()));
        let mut worst: f64 = 0.0;
        let mut all: Vec<String> = cpu.fields().names(0).into_iter().map(|f| f.name).collect();
        for n in FIELDS {
            assert!(all.iter().any(|m| m == n), "no field {n}");
        }
        all.sort();
        assert_eq!(all, {
            let mut v: Vec<String> = dev.fields().names(0).into_iter().map(|f| f.name).collect();
            v.sort();
            v
        });
        for n in &all {
            let d = field_distance(&cpu, &dev, n);
            worst = worst.max(d);
            assert!(d < 1e-9, "{name}: field {n}: {d:e}");
        }
        for f in cpu.fields().boundary_names(0) {
            let d = face_field_distance(&cpu, &dev, &f.name);
            worst = worst.max(d);
            assert!(d < 1e-9, "{name}: boundary field {}: {d:e}", f.name);
        }
        println!("{name}: {} fields and the forces of 40 steps agree to {worst:.2e}", all.len());
    }
}

#[test]
fn a_run_in_time_through_the_solver_contract_agrees_with_the_cpu() {
    let Some((mut cpu, mut dev)) = solver_pair(|| sod(80), &[], true) else { return };
    // each step is longer than the stable step: the solvers take several
    let dt = 0.02;
    for step in 0..8 {
        let (ma, mb) = (cpu.max_dt().unwrap(), dev.max_dt().unwrap());
        assert!((ma - mb).abs() < 1e-9 * ma, "step {step}: the stable time step {ma:e} against {mb:e}");
        for s in [&mut cpu, &mut dev] {
            s.begin_step(dt).unwrap();
            s.outer_iter(&[]).unwrap();
            s.end_step().unwrap();
        }
        assert!((cpu.time() - dev.time()).abs() < 1e-9 * cpu.time().max(1e-30), "step {step}: {} against {}", cpu.time(), dev.time());
    }
    for n in FIELDS {
        let d = field_distance(&cpu, &dev, n);
        println!("Sod: {n}: {d:.2e}");
        assert!(d < 1e-9, "{n}: {d:e}");
    }
}

#[test]
fn a_restart_file_from_the_gpu_goes_on_on_either_device() {
    let Some((mut cpu, mut dev)) = solver_pair(|| plate_sst(40, 24, Some(1.5)), &["plate"], false) else { return };
    for s in [&mut cpu, &mut dev] {
        for _ in 0..25 {
            s.begin_step(1.0).unwrap();
            s.outer_iter(&[]).unwrap();
            s.end_step().unwrap();
        }
    }
    // what the device saves is what the CPU saves
    let (mut a, mut b) = (Writer::new(), Writer::new());
    cpu.save(&mut a);
    dev.save(&mut b);
    let (ra, rb) = (Reader::new(a.finish()).unwrap(), Reader::new(b.finish()).unwrap());
    let (ca, cb) = (ra.f64s("conserved").unwrap(), rb.f64s("conserved").unwrap());
    let big = ca.iter().fold(0.0f64, |m, v| m.max(v.abs()));
    let worst = ca.iter().zip(&cb).map(|(x, y)| (x - y).abs() / big).fold(0.0, f64::max);
    assert!(worst < 1e-9, "the saved state differs by {worst:e}");
    let (qa, qb) = (ra.f64s("turbulence").unwrap(), rb.f64s("turbulence").unwrap());
    let big = qa.iter().fold(0.0f64, |m, v| m.max(v.abs()));
    assert!(qa.iter().zip(&qb).all(|(x, y)| (x - y).abs() <= 1e-9 * big));
    // the device's file read by a solver on the CPU and by one on the GPU, which go on for 10 steps
    let mut w = Writer::new();
    dev.save(&mut w);
    let file = w.finish();
    let mut on_cpu = GasSolver::new(plate_sst(40, 24, Some(1.5)), "air", vec!["plate".into()], vec![]);
    on_cpu.first_order = 8;
    on_cpu.load(&mut Reader::new(file.clone()).unwrap()).unwrap();
    let mut on_gpu = GasSolver::new(plate_sst(40, 24, Some(1.5)), "air", vec!["plate".into()], vec![]);
    on_gpu.first_order = 8;
    on_gpu.use_gpu(true).unwrap();
    on_gpu.load(&mut Reader::new(file).unwrap()).unwrap();
    assert_eq!((on_cpu.steps(), on_cpu.time()), (dev.steps(), dev.time()));
    assert_eq!((on_gpu.steps(), on_gpu.time()), (dev.steps(), dev.time()));
    for _ in 0..10 {
        for s in [&mut on_cpu, &mut on_gpu] {
            s.begin_step(1.0).unwrap();
            s.outer_iter(&[]).unwrap();
            s.end_step().unwrap();
        }
    }
    for n in ["Velocity", "Pressure", "Temperature", "Turbulent kinetic energy", "Wall shear stress"] {
        let d = field_distance(&on_cpu, &on_gpu, n);
        assert!(d < 1e-8, "{n}: {d:e}");
    }
}

#[test]
fn a_run_that_leaves_the_gpu_goes_on_on_the_cpu_from_the_state_it_had() {
    let Some((mut cpu, mut dev)) = solver_pair(|| plate_sst(40, 24, Some(1.5)), &["plate"], false) else { return };
    for s in [&mut cpu, &mut dev] {
        for _ in 0..20 {
            s.begin_step(1.0).unwrap();
            s.outer_iter(&[]).unwrap();
            s.end_step().unwrap();
        }
    }
    dev.gpu_fall_back("a test took it off".into());
    assert!(!dev.gpu_active());
    assert_eq!(dev.take_device_note().unwrap(), "the run goes on the CPU from here: a test took it off");
    assert!(dev.take_device_note().is_none());
    assert_eq!(dev.device_label().unwrap(), "CPU (GPU not used: a test took it off)");
    for _ in 0..10 {
        for s in [&mut cpu, &mut dev] {
            s.begin_step(1.0).unwrap();
            s.outer_iter(&[]).unwrap();
            s.end_step().unwrap();
        }
    }
    for n in ["Velocity", "Pressure", "Temperature", "Turbulent kinetic energy", "Wall shear stress"] {
        let d = field_distance(&cpu, &dev, n);
        assert!(d < 1e-9, "{n}: {d:e}");
    }
    compare_step(&cpu, &dev, 30, None);
}

#[test]
fn an_unphysical_state_on_the_gpu_is_reported_as_on_the_cpu() {
    let build = || {
        let mut e = ramp(12, 8);
        e.cons[40][0] = 1e-9;
        e.cons[40][1] = 1e4;
        e
    };
    let Some((mut cpu, mut dev)) = solver_pair(build, &["wall"], false) else { return };
    let a = {
        cpu.begin_step(1.0).unwrap();
        cpu.outer_iter(&[]).unwrap_err()
    };
    let b = {
        dev.begin_step(1.0).unwrap();
        dev.outer_iter(&[]).unwrap_err()
    };
    println!("CPU: {a}\nGPU: {b}");
    assert!(b.cell.is_some() && b.position.is_some(), "{b:?}");
    assert!(b.message.contains("unphysical") || b.message.contains("negative") || b.message.contains("density"), "{b:?}");
    assert!(a.message.contains("unphysical") || a.message.contains("negative") || a.message.contains("density"), "{a:?}");
    // the state is the one the step started from
    assert_eq!(dev.steps(), 0);
}

#[test]
fn what_the_device_cannot_run_is_named() {
    let mut e = ramp(8, 6);
    e.viscous =
        Some(Viscous { mu: Viscosity::Polynomial { coefficients: [1e-5; fluidcraft_case::property_law::MAX_COEFFICIENTS], n: 2, t_min: 200.0, t_max: 900.0 }, prandtl: 0.72 });
    let why = GpuGas::blockers(&e);
    assert_eq!(why.len(), 1, "{why:?}");
    assert!(why[0].contains("viscosity law"), "{why:?}");
    assert!(GpuGas::new(&e, Precision::F32).is_err());
}
