// SPDX-License-Identifier: AGPL-3.0-or-later
//! The free-surface run engine path on the device: `FreeSurfaceRun::use_gpu` makes every step of the run (the Solver
//! contract's begin_step / outer_iter / end_step, as the run engine drives it) go to the device, with the host's fields
//! read back at the end of each step. Compared with the same case on the CPU, on the free-fall lifeboat template's sea (fixed
//! mesh) with a current through calm water; and the cases that stay on the CPU and say why. Skipped where there is no
//! adapter with 64-bit floats (use lavapipe: `WGPU_BACKEND=vulkan VK_ICD_FILENAMES=.../lvp_icd.json`).
#![cfg(feature = "gpu")]

use fluidcraft_case::setup::templates::{free_fall_lifeboat, Lifeboat};
use fluidcraft_case::solver::Solver;
use fluidcraft_fv::vof::case::free_surface_run;
use fluidcraft_fv::vof::FreeSurfaceRun;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::{PatchKind, PolyMesh};

fn sea_box(n: [usize; 3]) -> PolyMesh {
    BlockMesh::new(n, [-20.0, -20.0, -8.0], [20.0, 20.0, 8.0])
        .side(0, "domain/x-", PatchKind::Patch)
        .side(1, "domain/x+", PatchKind::Patch)
        .side(2, "domain/y-", PatchKind::Patch)
        .side(3, "domain/y+", PatchKind::Patch)
        .side(4, "domain/z-", PatchKind::Wall)
        .side(5, "domain/z+", PatchKind::Patch)
        .build()
        .unwrap()
}

/// The template's sea with the body fixed (no whole-domain motion) and a 0.5 m/s current along x.
fn fixed_sea() -> FreeSurfaceRun {
    let setup = free_fall_lifeboat(&Lifeboat {
        hull: "hull.stl".into(),
        scale: 1.0,
        mass: 14000.0,
        cg: [0.0, 0.0, 6.0],
        inertia: [2e4, 1e5, 1e5],
        drop_height: 20.0,
        ramp_angle: 35f64.to_radians(),
        slide_length: 6.0,
        water: "Sea water".into(),
        hull_length: None,
    });
    let (mut run, _) = free_surface_run(&setup, "Sea", sea_box([10, 10, 8])).unwrap();
    run.motion = None;
    run.solver.set_velocity(|x| [0.5, 0.0, 0.1 * (x[0] / 20.0)]);
    run
}

fn adapter() -> bool {
    match fluidcraft_fv::gpu::context() {
        Ok(c) => c.supports(fluidcraft_fv::gpu::Precision::F64),
        Err(_) => {
            println!("skipped: no GPU adapter with 64-bit floats");
            false
        }
    }
}

fn steps(run: &mut FreeSurfaceRun, n: usize) {
    for _ in 0..n {
        let dt = run.max_dt().unwrap();
        run.begin_step(dt).unwrap();
        run.outer_iter(&[]).unwrap();
        run.end_step().unwrap();
    }
}

fn worst(a: &[f64], b: &[f64]) -> f64 {
    let scale = a.iter().fold(0.0f64, |m, v| m.max(v.abs())).max(1e-12);
    a.iter().zip(b).map(|(x, y)| (x - y).abs()).fold(0.0, f64::max) / scale
}

#[test]
fn a_fixed_free_surface_run_on_the_device_follows_the_cpu() {
    if !adapter() {
        return;
    }
    let mut cpu = fixed_sea();
    let mut gpu = fixed_sea();
    assert!(cpu.device_label().is_none());
    let name = gpu.use_gpu(false, true).unwrap_or_else(|e| panic!("{e}"));
    assert!(gpu.device_label().unwrap().starts_with("GPU, "), "{name}");
    // the same time steps on both: the CPU's automatic one
    steps(&mut cpu, 8);
    steps(&mut gpu, 8);
    let (a, b) = (&cpu.solver, &gpu.solver);
    println!("time {} vs {}", a.time, b.time);
    assert!((a.time - b.time).abs() < 1e-9 * a.time.abs().max(1.0));
    for i in 0..3 {
        let w = worst(&a.u[i].cells, &b.u[i].cells);
        println!("u{i}: {w:.2e}");
        assert!(w < 1e-3, "u{i}: {w}");
    }
    let wa = worst(&a.alpha.cells, &b.alpha.cells);
    let wp = worst(&a.p_rgh.cells, &b.p_rgh.cells);
    println!("alpha {wa:.2e}, p_rgh {wp:.2e}, water {} vs {}", a.water_volume(), b.water_volume());
    assert!(wa < 1e-3 && wp < 1e-3, "alpha {wa}, p_rgh {wp}");
    assert!((a.water_volume() / b.water_volume() - 1.0).abs() < 1e-6);
    assert!(gpu.take_device_note().is_none());
}

#[test]
fn a_run_with_a_moving_body_stays_on_the_cpu_and_says_why() {
    if !adapter() {
        return;
    }
    // the template's own sea follows the free body: whole-domain motion
    let setup = free_fall_lifeboat(&Lifeboat {
        hull: "hull.stl".into(),
        scale: 1.0,
        mass: 14000.0,
        cg: [0.0, 0.0, 6.0],
        inertia: [2e4, 1e5, 1e5],
        drop_height: 20.0,
        ramp_angle: 35f64.to_radians(),
        slide_length: 6.0,
        water: "Sea water".into(),
        hull_length: None,
    });
    let (mut run, _) = free_surface_run(&setup, "Sea", sea_box([10, 10, 8])).unwrap();
    assert!(run.motion.is_some());
    let e = run.use_gpu(false, true).unwrap_err();
    assert!(e.contains("moves the whole mesh"), "{e}");
    let label = run.device_label().unwrap();
    assert!(label.starts_with("CPU (GPU not used: "), "{label}");
}
