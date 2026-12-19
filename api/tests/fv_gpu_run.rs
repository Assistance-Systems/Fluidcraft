// SPDX-License-Identifier: AGPL-3.0-or-later
//! A finite-volume RANS case runs on the GPU from the commands (`value.set` on the solver's `device`), gives what
//! the CPU gives, and says what it ran on; a case the GPU cannot take stays on the CPU and says why. A machine
//! without an adapter (with 64-bit floats) skips the runs on the device.

use fluidcraft_api::{execute, Session};
use serde_json::json;

/// A steady case around a ball in a block of cells, `model` turbulence, with probes, `steps` iterations.
fn ball(dir: &std::path::Path, model: &str, steps: u64, time: &str) -> Session {
    let _ = std::fs::remove_dir_all(dir);
    std::fs::create_dir_all(dir).unwrap();
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 2)).unwrap();
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    execute(&mut s, "case.set", json!({"speed": 5.0, "out": dir.join("out")})).unwrap();
    execute(&mut s, "mesh.add", json!({"mesh": {"name": "Block", "type": "polyhedral", "source": "block", "cells": [24, 12, 12]}})).unwrap();
    execute(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": time, "turbulence": model}})).unwrap();
    execute(&mut s, "solver.use_mesh", json!({"mesh": "Block"})).unwrap();
    execute(&mut s, "physics.set", json!({"name": "Fluid", "time": time, "turbulence": model})).unwrap();
    execute(&mut s, "boundary.set", json!({"region": "Tunnel", "name": "Tunnel sides", "kind": {"type": "wall", "slip": false}})).unwrap();
    execute(&mut s, "stopping.add", json!({"criterion": {"name": "Steps", "type": "steps", "steps": steps}})).unwrap();
    for (name, at, q) in [("Mid", [0.0, 0.0, 0.0], "velocity_x"), ("Near wall", [0.0, 0.0, 0.4], "velocity_x"), ("P", [0.2, 0.1, 0.0], "pressure")] {
        execute(&mut s, "report.add", json!({"report": {"name": name, "type": "probe", "at": at, "quantity": q}})).unwrap();
    }
    s
}

struct Ran {
    device: String,
    probes: Vec<f64>,
}

fn run(model: &str, device: Option<&str>, steps: u64) -> Ran {
    run_in(model, device, steps, "steady")
}

fn run_in(model: &str, device: Option<&str>, steps: u64, time: &str) -> Ran {
    let dir = std::env::temp_dir().join(format!("fluidcraft-fv-gpu-{model}-{}-{}", device.unwrap_or("auto"), std::process::id()));
    let mut s = ball(&dir, model, steps, time);
    if let Some(d) = device {
        let r = execute(&mut s, "value.set", json!({"node": "solvers/solver", "field": "device", "value": d})).unwrap().json;
        assert_eq!(r["value"], d, "{r}");
        assert_eq!(r["locked"], true, "{r}");
    }
    execute(&mut s, "run.start", json!({})).unwrap();
    let st = execute(&mut s, "run.status", json!({"wait_s": 600, "until_end": true})).unwrap().json;
    assert_eq!(st["state"], "finished", "{st}");
    let r = execute(&mut s, "report.get", json!({})).unwrap().json;
    let probes = ["Mid", "Near wall", "P"].iter().map(|n| r["reports"][*n]["latest"].as_f64().unwrap_or(f64::NAN)).collect();
    std::fs::remove_dir_all(&dir).ok();
    Ran { device: st["device"].as_str().unwrap().to_string(), probes }
}

/// Whether this machine has an adapter with 64-bit floats in its shaders (the device solver's numbers).
fn have_gpu() -> bool {
    match fluidcraft_fv::gpu::context() {
        Ok(c) => c.supports(fluidcraft_fv::gpu::Precision::F64),
        Err(_) => false,
    }
}

fn agree(cpu: &Ran, gpu: &Ran, rel: f64) {
    for (i, (a, b)) in cpu.probes.iter().zip(&gpu.probes).enumerate() {
        assert!(a.is_finite() && b.is_finite(), "probe {i}: cpu {a}, gpu {b}");
        let scale = cpu.probes.iter().fold(0.0f64, |m, v| m.max(v.abs())).max(1e-9);
        assert!((a - b).abs() <= rel * scale, "probe {i}: cpu {a}, gpu {b} (scale {scale})");
    }
}

#[test]
fn k_omega_sst_runs_on_the_gpu_and_agrees_with_the_cpu() {
    if !have_gpu() {
        eprintln!("skipped: no GPU adapter with 64-bit floats");
        return;
    }
    let cpu = run("k_omega_sst", Some("cpu"), 40);
    let gpu = run("k_omega_sst", Some("gpu"), 40);
    println!("cpu {:?} {:?}\ngpu {:?} {:?}", cpu.device, cpu.probes, gpu.device, gpu.probes);
    assert!(cpu.device.starts_with("CPU"), "{}", cpu.device);
    assert!(gpu.device.starts_with("GPU"), "{}", gpu.device);
    agree(&cpu, &gpu, 5e-3);
}

/// A run in time: the device takes the time levels from the host at its first step and keeps them (BDF2 from the second).
#[test]
fn a_transient_k_omega_sst_run_agrees_with_the_cpu() {
    if !have_gpu() {
        return;
    }
    let cpu = run_in("k_omega_sst", Some("cpu"), 8, "transient");
    let gpu = run_in("k_omega_sst", Some("gpu"), 8, "transient");
    println!("cpu {:?}\ngpu {:?}", cpu.probes, gpu.probes);
    assert!(gpu.device.starts_with("GPU"), "{}", gpu.device);
    agree(&cpu, &gpu, 5e-3);
}

#[test]
fn a_laminar_run_goes_to_the_gpu_too() {
    if !have_gpu() {
        return;
    }
    let cpu = run("laminar", Some("cpu"), 30);
    let gpu = run("laminar", Some("gpu"), 30);
    assert!(gpu.device.starts_with("GPU"), "{}", gpu.device);
    agree(&cpu, &gpu, 5e-3);
}

/// Spalart–Allmaras is on the device: the same run on both gives what the CPU gives (the probes agree to the linear solves'
/// tolerances), and the output says what each ran on.
#[test]
fn spalart_allmaras_runs_on_the_gpu_and_agrees_with_the_cpu() {
    if !have_gpu() {
        eprintln!("skipped: no GPU adapter with 64-bit floats");
        return;
    }
    let cpu = run("spalart_allmaras", Some("cpu"), 40);
    let gpu = run("spalart_allmaras", Some("gpu"), 40);
    println!("cpu {:?} {:?}\ngpu {:?} {:?}", cpu.device, cpu.probes, gpu.device, gpu.probes);
    assert!(cpu.device.starts_with("CPU"), "{}", cpu.device);
    assert!(gpu.device.starts_with("GPU"), "{}", gpu.device);
    agree(&cpu, &gpu, 1e-4);
}

/// The same in time: the device takes the time levels of ν̃ from the host at the first step and keeps them.
#[test]
fn a_transient_spalart_allmaras_run_agrees_with_the_cpu() {
    if !have_gpu() {
        return;
    }
    let cpu = run_in("spalart_allmaras", Some("cpu"), 8, "transient");
    let gpu = run_in("spalart_allmaras", Some("gpu"), 8, "transient");
    println!("cpu {:?}\ngpu {:?}", cpu.probes, gpu.probes);
    assert!(gpu.device.starts_with("GPU"), "{}", gpu.device);
    agree(&cpu, &gpu, 1e-4);
}

/// The realizable k-ε model is on the device: the same run on both gives what the CPU gives (the probes agree to the linear
/// solves' tolerances), and the output says what each ran on.
#[test]
fn realizable_k_epsilon_runs_on_the_gpu_and_agrees_with_the_cpu() {
    if !have_gpu() {
        eprintln!("skipped: no GPU adapter with 64-bit floats");
        return;
    }
    let cpu = run("realizable_k_epsilon", Some("cpu"), 40);
    let gpu = run("realizable_k_epsilon", Some("gpu"), 40);
    println!("cpu {:?} {:?}\ngpu {:?} {:?}", cpu.device, cpu.probes, gpu.device, gpu.probes);
    assert!(cpu.device.starts_with("CPU"), "{}", cpu.device);
    assert!(gpu.device.starts_with("GPU"), "{}", gpu.device);
    agree(&cpu, &gpu, 1e-4);
}

/// The same in time: the device takes the time levels of k and ε from the host at the first step and keeps them.
#[test]
fn a_transient_realizable_k_epsilon_run_agrees_with_the_cpu() {
    if !have_gpu() {
        return;
    }
    let cpu = run_in("realizable_k_epsilon", Some("cpu"), 8, "transient");
    let gpu = run_in("realizable_k_epsilon", Some("gpu"), 8, "transient");
    println!("cpu {:?}\ngpu {:?}", cpu.probes, gpu.probes);
    assert!(gpu.device.starts_with("GPU"), "{}", gpu.device);
    agree(&cpu, &gpu, 1e-4);
}

/// A model the GPU does not have (Wilcox's k-ω) runs on the CPU and the output says why.
#[test]
fn a_model_the_gpu_does_not_have_runs_on_the_cpu_and_says_so() {
    let r = run("k_omega", Some("gpu"), 5);
    if have_gpu() {
        assert!(r.device.starts_with("CPU (GPU not used: the GPU solver does not have:"), "{}", r.device);
        assert!(r.device.to_lowercase().contains("k-ω") || r.device.to_lowercase().contains("turbulence"), "{}", r.device);
    }
    assert!(r.device.starts_with("CPU"), "{}", r.device);
    assert!(r.probes.iter().all(|v| v.is_finite()));
}

/// Without a choice a small case stays on the CPU (the GPU's step costs more than the case needs).
#[test]
fn a_small_case_is_automatic_and_stays_on_the_cpu() {
    let r = run("k_omega_sst", None, 5);
    assert_eq!(r.device, "CPU, double precision");
}

#[test]
fn the_device_value_is_a_row_for_the_finite_volume_solver() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-fv-gpu-row-{}", std::process::id()));
    let mut s = ball(&dir, "k_omega_sst", 3, "steady");
    let row = fluidcraft_api::values::solver_rows(&s.case, false).into_iter().find(|r| r["field"] == "device").expect("a device row");
    assert_eq!((row["auto"].as_bool(), row["label"].as_str()), (Some(true), Some("Run on")), "{row}");
    assert!(row["choices"].as_array().unwrap().len() == 2, "{row}");
    let row = execute(&mut s, "value.set", json!({"node": "solvers/solver", "field": "device", "value": "cpu"})).unwrap().json;
    assert_eq!((row["value"].as_str(), row["auto"].as_bool()), (Some("cpu"), Some(false)), "{row}");
    let row = execute(&mut s, "value.reset", json!({"node": "solvers/solver", "field": "device"})).unwrap().json;
    assert_eq!(row["auto"], true, "{row}");
    assert!(execute(&mut s, "value.set", json!({"node": "solvers/solver", "field": "device", "value": "tpu"})).is_err());
    std::fs::remove_dir_all(&dir).ok();
}

/// A supersonic ball for the density-based solver (Mach 2, the tunnel's sides a free stream), `model` the flow (inviscid, laminar or
/// k-ω SST), with probes, `steps` iterations.
fn gas_ball(dir: &std::path::Path, model: &str, steps: u64) -> Session {
    let _ = std::fs::remove_dir_all(dir);
    std::fs::create_dir_all(dir).unwrap();
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 2)).unwrap();
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    execute(&mut s, "case.set", json!({"speed": 1.0, "out": dir.join("out")})).unwrap();
    execute(&mut s, "mesh.add", json!({"mesh": {"name": "Block", "type": "polyhedral", "source": "block", "cells": [12, 6, 6]}})).unwrap();
    execute(&mut s, "solver.set", json!({"method": {"method": "fv_density", "flux": "hllc"}})).unwrap();
    execute(&mut s, "solver.use_mesh", json!({"mesh": "Block"})).unwrap();
    execute(&mut s, "physics.set", json!({"name": "Fluid", "turbulence": model})).unwrap();
    let stream = json!({"type": "free_stream", "mach": 2.0, "direction": [1.0, 0.0, 0.0], "temperature": 288.15});
    execute(&mut s, "boundary.set", json!({"region": "Tunnel", "name": "Inlet", "kind": stream})).unwrap();
    execute(&mut s, "boundary.set", json!({"region": "Tunnel", "name": "Tunnel sides", "kind": stream})).unwrap();
    if model != "inviscid" {
        execute(&mut s, "boundary.thermal", json!({"region": "Tunnel", "name": "Part surface", "thermal": {"type": "temperature", "value": 300.0}})).unwrap();
    }
    execute(&mut s, "stopping.add", json!({"criterion": {"name": "Steps", "type": "steps", "steps": steps}})).unwrap();
    for (name, at, q) in [("Mid", [0.0, 0.0, 0.0], "velocity_x"), ("Ahead", [-0.8, 0.1, 0.0], "pressure"), ("Behind", [0.8, 0.1, 0.0], "pressure")] {
        execute(&mut s, "report.add", json!({"report": {"name": name, "type": "probe", "at": at, "quantity": q}})).unwrap();
    }
    s
}

/// The device the run says it ran on, its probes and its last row of forces.
struct GasRan {
    device: String,
    probes: Vec<f64>,
    forces: Vec<f64>,
}

fn run_gas(model: &str, device: Option<&str>, steps: u64) -> GasRan {
    let dir = std::env::temp_dir().join(format!("fluidcraft-gas-gpu-{model}-{}-{}", device.unwrap_or("auto"), std::process::id()));
    let mut s = gas_ball(&dir, model, steps);
    if let Some(d) = device {
        let r = execute(&mut s, "value.set", json!({"node": "solvers/solver", "field": "device", "value": d})).unwrap().json;
        assert_eq!(r["value"], d, "{r}");
    }
    execute(&mut s, "run.start", json!({})).unwrap();
    let st = execute(&mut s, "run.status", json!({"wait_s": 600, "until_end": true})).unwrap().json;
    assert_eq!(st["state"], "finished", "{st}");
    let r = execute(&mut s, "report.get", json!({})).unwrap().json;
    let probes = ["Mid", "Ahead", "Behind"].iter().map(|n| r["reports"][*n]["latest"].as_f64().unwrap_or(f64::NAN)).collect();
    let g = execute(&mut s, "results.get", json!({"samples": true})).unwrap().json;
    let rows = g["rows"].as_array().unwrap();
    let forces = rows.last().unwrap().as_array().unwrap().iter().take(7).map(|v| v.as_f64().unwrap()).collect();
    std::fs::remove_dir_all(&dir).ok();
    GasRan { device: st["device"].as_str().unwrap().to_string(), probes, forces }
}

fn agree_gas(cpu: &GasRan, gpu: &GasRan, rel: f64) {
    for (what, a, b) in [("probe", &cpu.probes, &gpu.probes), ("force", &cpu.forces, &gpu.forces)] {
        let scale = a.iter().fold(0.0f64, |m, v| m.max(v.abs())).max(1e-9);
        for (i, (x, y)) in a.iter().zip(b).enumerate() {
            assert!(x.is_finite() && y.is_finite(), "{what} {i}: cpu {x}, gpu {y}");
            assert!((x - y).abs() <= rel * scale, "{what} {i}: cpu {x}, gpu {y} (scale {scale})");
        }
    }
}

/// The density-based solver is on the device: inviscid, laminar and k-ω SST flow round a ball give what the CPU gives (the probes and
/// the forces of every step), and the output says what each ran on.
#[test]
fn the_density_based_solver_runs_on_the_gpu_and_agrees_with_the_cpu() {
    if !have_gpu() {
        eprintln!("skipped: no GPU adapter with 64-bit floats");
        return;
    }
    for model in ["inviscid", "laminar", "k_omega_sst"] {
        let cpu = run_gas(model, Some("cpu"), 30);
        let gpu = run_gas(model, Some("gpu"), 30);
        println!("{model}: cpu {:?} {:?} {:?}\n{model}: gpu {:?} {:?} {:?}", cpu.device, cpu.probes, cpu.forces, gpu.device, gpu.probes, gpu.forces);
        assert!(cpu.device.starts_with("CPU"), "{}", cpu.device);
        assert!(gpu.device.starts_with("GPU"), "{}", gpu.device);
        agree_gas(&cpu, &gpu, 1e-8);
    }
}

/// A small density-based case is automatic too: it stays on the CPU, and the device is a row of the solver as the pressure-based one's.
#[test]
fn the_density_based_solver_has_a_device_row_and_a_small_case_stays_on_the_cpu() {
    let r = run_gas("inviscid", None, 3);
    assert_eq!(r.device, "CPU, double precision");
    let dir = std::env::temp_dir().join(format!("fluidcraft-gas-gpu-row-{}", std::process::id()));
    let mut s = gas_ball(&dir, "inviscid", 3);
    let row = fluidcraft_api::values::solver_rows(&s.case, false).into_iter().find(|r| r["field"] == "device").expect("a device row");
    assert_eq!((row["auto"].as_bool(), row["label"].as_str()), (Some(true), Some("Run on")), "{row}");
    let row = execute(&mut s, "value.set", json!({"node": "solvers/solver", "field": "device", "value": "gpu"})).unwrap().json;
    assert_eq!((row["value"].as_str(), row["auto"].as_bool()), (Some("gpu"), Some(false)), "{row}");
    let row = execute(&mut s, "value.reset", json!({"node": "solvers/solver", "field": "device"})).unwrap().json;
    assert_eq!(row["auto"], true, "{row}");
    std::fs::remove_dir_all(&dir).ok();
}

/// A free-surface run with a body that moves the mesh (the lifeboat drop) is refused by the device: asked for the GPU, it runs on
/// the CPU and the run's device says why.
#[test]
fn a_free_fall_drop_asked_for_the_gpu_runs_on_the_cpu_and_says_why() {
    if !have_gpu() {
        return;
    }
    let dir = std::env::temp_dir().join(format!("fluidcraft-vof-gpu-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let hull = dir.join("hull.stl");
    fluidcraft::stl::write_stl(&hull, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 1)).unwrap();
    let mut s = Session::default();
    let inputs = json!({"template": "free_fall_lifeboat", "hull": hull, "scale": 1.0, "mass": 400.0, "cg": [0.0, 0.0, 0.0], "inertia": [50.0, 50.0, 50.0], "drop_height": 2.0, "ramp_angle": 0.61, "slide_length": 1.0});
    execute(&mut s, "template.apply", json!({"inputs": inputs})).unwrap();
    execute(&mut s, "case.set", json!({"out": dir.join("out")})).unwrap();
    execute(&mut s, "mesh.add", json!({"mesh": {"name": "Block", "type": "polyhedral", "source": "block", "cells": [6, 6, 6]}})).unwrap();
    execute(&mut s, "solver.use_mesh", json!({"mesh": "Block"})).unwrap();
    execute(&mut s, "stopping.add", json!({"criterion": {"name": "Two", "type": "steps", "steps": 2}})).unwrap();
    execute(&mut s, "value.set", json!({"node": "solvers/solver", "field": "device", "value": "gpu"})).unwrap();
    execute(&mut s, "run.start", json!({})).unwrap();
    let st = execute(&mut s, "run.status", json!({"wait_s": 300, "until_end": true})).unwrap().json;
    assert_eq!(st["state"], "finished", "{st}");
    let d = st["device"].as_str().unwrap();
    assert!(d.starts_with("CPU (GPU not used: ") && d.contains("moves the whole mesh"), "{d}");
    std::fs::remove_dir_all(&dir).ok();
}
