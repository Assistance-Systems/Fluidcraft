// SPDX-License-Identifier: AGPL-3.0-or-later
//! The default sphere on the finite-volume solver, end to end: the automated mesh (octree,
//! snapped wall, prism layers) and a steady run. Run before every merge and every Windows
//! build: `cargo test --release -p fluidcraft-api --test sphere_fv -- --nocapture`.
//!
//! * Re 100, laminar: the drag coefficient within 12 % of the literature's 1.09 (the domain's
//!   blockage and the coarse test mesh account for about 6 %).
//! * Re 6.7e5, k-ω SST (the Studio's default sphere): the run stays bounded. It diverged to
//!   C_D 1e77 within 20 iterations before the non-orthogonal correction and the convection
//!   gradient were limited and steady momentum relaxed to 0.6; on this coarser mesh it still
//!   diverged in the first iterations until steady runs started from potential flow.
//! * Re 1.1e6 (17.1 m/s), k-ω SST, past the limited start: the run stays bounded. With
//!   linear-upwind momentum it diverged on its first unlimited iteration.

use fluidcraft::case::{MeshKind, PolySource};
use fluidcraft_api::{execute, Session};
use fluidcraft_case::solver::Solver;
use serde_json::json;

/// The default sphere case at `speed`, its automated mesh coarsened to `base_size`.
fn sphere_inputs(speed: f64, model: &str, base_size: f64) -> (fluidcraft_case::setup::Setup, String, fluidcraft_mesh::PolyMesh) {
    let dir = std::env::temp_dir().join(format!("fluidcraft-sphere-fv-{}-{model}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 4)).unwrap();
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    execute(&mut s, "case.set", json!({"speed": speed, "out": dir.join("out")})).unwrap();
    execute(
        &mut s,
        "solver.set",
        json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": model}}),
    )
    .unwrap();
    execute(
        &mut s,
        "physics.set",
        json!({"name": "Fluid", "time": "steady", "turbulence": model}),
    )
    .unwrap();
    let name = s.case.solver.mesh.clone();
    for m in s.case.meshes.0.iter_mut().filter(|m| m.name == name) {
        if let MeshKind::Polyhedral {
            source: PolySource::Automated { base_size: b, .. },
        } = &mut m.kind
        {
            *b = base_size;
        }
    }
    let (_, auto) = fluidcraft_api::fv::automated_mesh(&s.case).unwrap();
    println!("{} cells: {:?}\n{:?}", auto.mesh.n_cells(), auto.quality, auto.layers);
    assert!(
        auto.layers.prism_cells > 0,
        "the wall has prism layers: {:?}",
        auto.layers
    );
    let mut case = s.case.clone();
    case.sync_setup();
    let region = case.setup.regions.get(0).unwrap().name.clone();
    (case.setup, region, auto.mesh)
}

fn sphere(speed: f64, model: &str, base_size: f64) -> (fluidcraft_fv::solver::FvSolver, usize) {
    let (setup, region, mesh) = sphere_inputs(speed, model, base_size);
    let n = mesh.n_cells();
    (fluidcraft_fv::solver::FvSolver::new(&setup, &region, mesh).unwrap(), n)
}

fn drag(solver: &fluidcraft_fv::solver::FvSolver, speed: f64) -> f64 {
    let f = solver.flow.force(&["Part/surface"]);
    2.0 * f[0] / (speed * speed * std::f64::consts::PI * 0.25)
}

#[test]
fn a_sphere_at_re_100_has_the_right_drag() {
    // Re = U d / ν = 100 in air (ν = 1.5e-5)
    let speed = 1.5e-3;
    let (mut solver, _) = sphere(speed, "laminar", 0.5);
    let mut history = Vec::new();
    for _ in 0..250 {
        solver.begin_step(1.0).unwrap();
        solver.outer_iter(&[]).unwrap();
        solver.end_step().unwrap();
        history.push(drag(&solver, speed));
    }
    let cd = *history.last().unwrap();
    let change = (cd - history[history.len() - 26]).abs() / cd;
    println!("Re 100: C_D {cd:.4} (literature 1.087), change over the last 25 iterations {change:.1e}");
    assert!(change < 2e-3, "converged: {history:?}");
    assert!((cd - 1.087).abs() < 0.12 * 1.087, "C_D {cd}");
}

#[test]
fn the_default_sphere_stays_bounded_with_sst() {
    let speed = 10.0;
    let (mut solver, _) = sphere(speed, "k_omega_sst", 0.5);
    for i in 0..60 {
        solver.begin_step(1.0).unwrap();
        solver.outer_iter(&[]).unwrap_or_else(|e| panic!("iteration {i}: {e}"));
        solver.end_step().unwrap();
        let cd = drag(&solver, speed);
        let umax = (0..solver.flow.u[0].cells.len())
            .map(|c| (0..3).map(|k| solver.flow.u[k].cells[c].powi(2)).sum::<f64>().sqrt())
            .fold(0.0f64, f64::max);
        let (pmin, pmax) = solver
            .flow
            .p
            .cells
            .iter()
            .fold((f64::MAX, f64::MIN), |(a, b), &v| (a.min(v), b.max(v)));
        println!("{i:3} C_D {cd:.4} |u|max {umax:.2} p {pmin:.1}..{pmax:.1}");
        assert!(cd.is_finite() && umax.is_finite(), "iteration {i}: C_D {cd}");
        // the first iterations still overshoot near the thin wall cells (|u| up to ~11 U)
        if i < 10 {
            assert!(umax < 20.0 * speed, "iteration {i}: |u| max {umax}");
            continue;
        }
        assert!(cd.abs() < 2.0, "iteration {i}: C_D {cd}");
        // potential flow peaks at 1.5 U on the sphere; the stagnation pressure is ½ U²
        assert!(umax < 2.5 * speed, "iteration {i}: |u| max {umax}");
        assert!(
            pmax < 0.6 * speed * speed && pmin > -2.0 * speed * speed,
            "iteration {i}: p {pmin}..{pmax}"
        );
    }
}

#[test]
fn the_sphere_at_17_m_s_stays_bounded_past_the_limited_start() {
    // Re 1.1e6: the automated mesh moves the first cell to y+ 30 and thins the layers where the
    // snapped wall cells are thin. With linear-upwind momentum this run diverged on the first
    // iteration after the limited start (|u| from 1.5 U to 7 U in thinned prism cells on the
    // front half, then tenfold per iteration); turbulent runs now convect momentum with the
    // per-face TVD scheme (fluidcraft_fv::solver, momentum_convection).
    let speed = 17.1;
    let (mut solver, _) = sphere(speed, "k_omega_sst", 0.5);
    let start = fluidcraft_fv::solver::LIMITED_START;
    for i in 0..start + 40 {
        solver.begin_step(1.0).unwrap();
        solver.outer_iter(&[]).unwrap_or_else(|e| panic!("iteration {i}: {e}"));
        solver.end_step().unwrap();
        let cd = drag(&solver, speed);
        let umax = (0..solver.flow.u[0].cells.len())
            .map(|c| (0..3).map(|k| solver.flow.u[k].cells[c].powi(2)).sum::<f64>().sqrt())
            .fold(0.0f64, f64::max);
        let (pmin, pmax) = solver
            .flow
            .p
            .cells
            .iter()
            .fold((f64::MAX, f64::MIN), |(a, b), &v| (a.min(v), b.max(v)));
        if i % 10 == 9 {
            println!(
                "{i:3} C_D {cd:.4} |u|max {:.2} U p {:.2}..{:.2} (½U²)",
                umax / speed,
                2.0 * pmin / (speed * speed),
                2.0 * pmax / (speed * speed)
            );
        }
        assert!(cd.is_finite() && umax.is_finite(), "iteration {i}: C_D {cd}");
        if i < 10 {
            continue;
        }
        assert!(cd.abs() < 2.0, "iteration {i}: C_D {cd}");
        assert!(umax < 2.5 * speed, "iteration {i}: |u| max {umax}");
        assert!(
            pmax < 0.6 * speed * speed && pmin > -2.0 * speed * speed,
            "iteration {i}: p {pmin}..{pmax}"
        );
    }
}

// Compare final flow and SST fields, and the force and speed histories. The checks
// run outside the timer. Scale each field independently, including near-zero fields.
fn dispatch_state(s: &fluidcraft_fv::solver::FvSolver, cd: Vec<f64>, speed: Vec<f64>) -> Vec<Vec<f64>> {
    let f = &s.flow;
    let mut state = vec![cd, speed, f.flux.clone()];
    let t = f.turbulence.as_ref().expect("expected SST");
    for v in f.u.iter().chain([&f.p]).chain(t.model.fields()) {
        state.push(v.cells.clone());
        state.push(v.boundary.clone());
    }
    state.push(t.nut().to_vec());
    state
}

fn dispatch_error(previous: &[Vec<f64>], current: &[Vec<f64>]) -> f64 {
    assert_eq!(previous.len(), current.len());
    let mut worst = 0.0_f64;
    for (a, b) in previous.iter().zip(current) {
        assert_eq!(a.len(), b.len());
        let mut scale = 1.0_f64;
        let mut delta = 0.0_f64;
        for (&x, &y) in a.iter().zip(b) {
            assert!(x.is_finite() && y.is_finite(), "non-finite dispatch comparison");
            scale = scale.max(x.abs());
            delta = delta.max((x - y).abs());
        }
        worst = worst.max(delta / scale);
    }
    worst
}

/// A/B on the same geometry, including the first iterations after the
/// forced startup limiter releases. A fixed-work stability test, not a
/// measurement of time to convergence.
#[test]
#[ignore = "explicit CPU or GPU run via scripts/test-cell-quality.sh --sphere"]
fn cell_quality_remediation_sphere() {
    use fluidcraft_case::numerics::FvNumerics;
    let gpu = std::env::var_os("FC_CQR_SPHERE_GPU").is_some();
    let speed = 17.1;
    let steps = fluidcraft_fv::solver::LIMITED_START + 40;
    // Mesh once. Each run owns the same geometry and starts with fresh solver fields.
    let (setup, region, mesh) = sphere_inputs(speed, "k_omega_sst", 0.5);
    let n = mesh.n_cells();
    let mut reference = None;
    let dispatch = gpu && std::env::var("FC_CQR_GPU_AB").as_deref() == Ok("1");
    let pressure = gpu && std::env::var("FC_CQR_GPU_PRESSURE").as_deref() == Ok("1");
    assert!(!(dispatch && pressure), "choose one GPU comparison");
    let compare = dispatch || pressure;
    // First run is the usual CQR-off case. All timed variants use CQR on.
    // Reverse the second pass to balance a linear drift in machine load.
    // All pressure variants use the same short blocks and grouped colours.
    // Compare reuse alone before varying the preconditioner with reuse on.
    let variants: &[&str] = if pressure {
        &["gs64", "reuse64", "cheb64", "gs_mixed", "cheb_mixed"]
    } else {
        &["reference", "short", "grouped", "both"]
    };
    let order = std::iter::once(0).chain(0..variants.len()).chain((0..variants.len()).rev());
    let mut samples = vec![Vec::<f64>::new(); variants.len()];
    let mut pressure_samples = samples.clone();
    let mut states: Vec<Option<Vec<Vec<f64>>>> = vec![None; variants.len()];
    let mut failures = vec![0usize; variants.len()];
    let mut screened = vec![true; variants.len()];
    let mut adapter = None;
    let mut worst = 0.0_f64;
    for (run, variant) in order.take(if compare { 1 + 2 * variants.len() } else { 2 }).enumerate() {
        let mixed = pressure && matches!(variant, 3 | 4);
        let reuse = pressure && variant != 0;
        let enabled = run != 0;
        let input = mesh.clone();
        let mut s = fluidcraft_fv::solver::FvSolver::new(&setup, &region, input).unwrap();
        let mesh = &s.flow.m.mesh;
        let geometry = (mesh.points().to_vec(), mesh.owner().to_vec(), mesh.neighbour().to_vec(), mesh.face_areas().to_vec());
        if let Some(previous) = &reference {
            assert!(previous == &geometry, "sphere mesh changed between runs");
        } else {
            reference = Some(geometry);
        }
        s.set_numerics(&FvNumerics { cell_quality_remediation: Some(enabled), ..Default::default() });
        assert_eq!(s.flow.cell_quality_remediation, enabled);
        if let Some(q) = s.flow.prepare_cell_quality().unwrap() {
            println!("{}", q.summary());
        }
        if gpu {
            let name = s.use_gpu(mixed, false).expect("sphere needs a hardware GPU supporting f64");
            assert_eq!(adapter.get_or_insert_with(|| name.clone()).as_str(), name.as_str(), "GPU changed");
            if run < 2 {
                println!("device: {name}");
            }
            if pressure {
                use fluidcraft_fv::solve::{AmgSettings, Smoother};
                s.set_gpu_dispatch_options(true, true).unwrap();
                let mut settings = AmgSettings::gpu();
                if matches!(variant, 2 | 4) {
                    settings.smoother = Smoother::chebyshev(1);
                }
                settings.fuse_convert = mixed;
                s.set_gpu_pressure_options(settings, reuse).unwrap();
            } else if dispatch {
                s.set_gpu_dispatch_options(variant & 1 != 0, variant & 2 != 0).unwrap();
            }
        }
        let mut elapsed = std::time::Duration::ZERO;
        let mut first_ten = std::time::Duration::ZERO;
        let mut warm_end = std::time::Duration::ZERO;
        let mut warm_reads = 0;
        let mut warm_dispatches = 0;
        let mut end_reads = 0;
        let mut phases = [0u64; 3];
        let (mut pressure_done, mut pressure_queued) = (0usize, 0usize);
        let mut pressure_seconds = 0.0;
        let mut reuses = 0;
        let mut pressure_reads = 0;
        let mut max_residual = 0.0_f64;
        let mut drag_history = Vec::new();
        let mut speed_history = Vec::new();
        let mut continuity = Vec::new();
        for i in 0..steps {
            let counters = fluidcraft_fv::gpu::stats();
            let start = std::time::Instant::now();
            s.begin_step(1.0).unwrap();
            s.outer_iter(&[]).unwrap_or_else(|e| panic!("step {i}: {e}"));
            let before_end = fluidcraft_fv::gpu::stats();
            let end = std::time::Instant::now();
            s.end_step().unwrap();
            let done = std::time::Instant::now();
            elapsed += done - start;
            if i < 10 {
                first_ten = elapsed;
            } else {
                warm_end += done - end;
                let work = fluidcraft_fv::gpu::stats().since(counters);
                warm_reads += work.readbacks;
                warm_dispatches += work.dispatches;
            }
            if gpu {
                assert!(s.gpu_active(), "unexpected fallback: {:?}", s.take_gpu_fallback());
                let phase = s.gpu_iteration_stats().expect("missing GPU iteration counters");
                if let Some(reason) = phase.pressure_fallback {
                    assert!(!compare, "AMG fallback at step {i}: {reason}");
                    if i == 0 {
                        println!("AMG fallback: {reason}");
                    }
                }
                if pressure && enabled {
                    assert_eq!(phase.mixed_dispatches > 0, mixed, "incorrect pressure precision at {i}");
                    failures[variant] += phase.pressure_failures;
                    max_residual = max_residual.max(phase.pressure_max_residual);
                }
                if i >= 10 {
                    pressure_seconds += phase.pressure_seconds;
                    reuses += phase.pressure_reuses;
                    pressure_reads += phase.pressure.readbacks;
                    phases[0] += phase.momentum.dispatches;
                    phases[1] += phase.pressure.dispatches;
                    phases[2] += phase.models.dispatches;
                    let used = phase.solves.pressure_iterations.iter().sum::<usize>();
                    assert!(phase.pressure_queued >= used, "incomplete pressure count at {i}");
                    pressure_done += used;
                    pressure_queued += phase.pressure_queued;
                }
                let transfer = fluidcraft_fv::gpu::stats().since(before_end);
                // This fixed SST mesh fits in one staging buffer. Count waits at
                // end_step separately from the linear solvers' convergence checks.
                assert_eq!((transfer.submits, transfer.readbacks), (1, 1), "step {i}: {transfer}");
                end_reads += transfer.readbacks;
            }
            let cd = drag(&s, speed);
            let u = &s.flow.u;
            let p = &s.flow.p.cells;
            let umax = (0..n).map(|c| u.iter().map(|v| v.cells[c].powi(2)).sum::<f64>().sqrt()).fold(0.0f64, f64::max);
            if compare && enabled {
                drag_history.push(cd);
                speed_history.push(umax);
            }
            assert!(cd.is_finite() && u.iter().all(|v| v.cells.iter().all(|x| x.is_finite())));
            assert!(p.iter().all(|x| x.is_finite()) && s.flow.flux.iter().all(|x| x.is_finite()));
            if i >= 10 {
                assert!(cd.abs() < 2.0 && umax < 2.5 * speed, "step {i}: C_D {cd}, max speed {umax}");
                assert!(p.iter().all(|&v| v < 0.6 * speed * speed && v > -2.0 * speed * speed), "pressure at step {i}");
            }
            if (i + 1) % 10 == 0 || i + 1 == steps {
                let div = fluidcraft_fv::ops::divergence(&s.flow.m, &s.flow.flux);
                let l1: f64 = div.iter().map(|d| d.abs()).sum();
                let max = div.iter().map(|d| d.abs()).fold(0.0f64, f64::max);
                if run < 2 {
                    println!("cqr={enabled} gpu={gpu} cells={n} step={} cd={cd:.7} max_speed={umax:.6} sum_abs_div={l1:.6e} max_abs_div={max:.6e} solver_s={:.3}", i + 1, elapsed.as_secs_f64());
                }
                if compare && enabled {
                    continuity.extend([l1, max]);
                }
            }
        }
        let warm = (steps - 10) as f64;
        let step_ms = (elapsed - first_ten).as_secs_f64() * 1000.0 / warm;
        if gpu {
            assert_eq!(phases.iter().sum::<u64>(), warm_dispatches, "unattributed sphere dispatches");
            println!(
                "phases run={run} variant={} momentum={:.1} pressure={:.1} sst={:.1} pressure_queued={:.2} pressure_used={:.2}",
                variants[variant], phases[0] as f64 / warm, phases[1] as f64 / warm, phases[2] as f64 / warm,
                pressure_queued as f64 / warm, pressure_done as f64 / warm,
            );
        }
        if compare && enabled {
            let mut state = dispatch_state(&s, drag_history, speed_history);
            state.push(continuity);
            let reference = states[0].as_ref().unwrap_or(&state);
            let err = dispatch_error(reference, &state);
            samples[variant].push(step_ms);
            if pressure {
                assert_eq!(reuses > 0, reuse, "unexpected reuse count for {}", variants[variant]);
                let ms = pressure_seconds * 1000.0 / warm;
                pressure_samples[variant].push(ms);
                let repeat = states[variant].as_ref().map_or(0.0, |first| dispatch_error(first, &state));
                worst = worst.max(repeat);
                // Reuse changes no arithmetic. A different preconditioner can
                // stop on a different iteration at the same linear tolerance.
                if variant <= 1 {
                    worst = worst.max(err);
                }
                let peak_delta = |k: usize| reference[k].iter().zip(&state[k])
                    .map(|(x, y)| (x - y).abs()).fold(0.0_f64, f64::max);
                let cd_delta = peak_delta(0);
                let speed_delta = peak_delta(1);
                let div_ratio = reference.last().unwrap().iter().zip(state.last().unwrap())
                    .map(|(x, y)| y / x.max(1e-15)).fold(0.0_f64, f64::max);
                // Exploratory physical screen only. The full field error is
                // reported separately. This is not a validation of accuracy.
                screened[variant] &= cd_delta <= 0.002 && speed_delta <= 0.01 * speed && div_ratio <= 1.25;
                println!(
                    "pressure run={run} variant={} warm_ms={step_ms:.3} pressure_ms={ms:.3} pressure_reads={:.2} reuse_per_step={:.2} failures_so_far={} max_residual={max_residual:.3e} cd_delta={cd_delta:.4e} speed_delta={speed_delta:.4e} div_ratio={div_ratio:.3} max_scaled_error={err:.3e} repeat_error={repeat:.3e}",
                    variants[variant], pressure_reads as f64 / warm, reuses as f64 / warm, failures[variant],
                );
            } else {
                worst = worst.max(err);
                println!(
                    "dispatch run={run} variant={} warm_ms={step_ms:.3} calls={:.1} reads={:.2} max_scaled_error={err:.3e}",
                    variants[variant], warm_dispatches as f64 / warm, warm_reads as f64 / warm,
                );
            }
            if states[variant].is_none() && (pressure || variant == 0) {
                states[variant] = Some(state);
            }
        }
        if run >= 2 {
            continue;
        }
        println!(
            "timing cqr={enabled} gpu={gpu} first_10_s={:.3} warm_step_ms={:.3} warm_end_step_ms={:.3} end_step_reads={end_reads} warm_reads_per_step={:.2} warm_dispatches_per_step={:.1}",
            first_ten.as_secs_f64(),
            step_ms,
            warm_end.as_secs_f64() * 1000.0 / warm,
            warm_reads as f64 / warm,
            warm_dispatches as f64 / warm,
        );
    }
    if compare {
        assert!(worst <= 1e-8, "same-method GPU results disagree by {worst:e}, discard timings");
        let mean = |v: &[f64]| (v[0] + v[1]) * 0.5;
        assert!(samples.iter().all(|v| v.len() == 2));
        let reference_ms = mean(&samples[0]);
        for (i, (label, v)) in variants.iter().zip(&samples).enumerate() {
            let ms = mean(v);
            if pressure {
                let p = mean(&pressure_samples[i]);
                let status = if failures[i] != 0 || failures[0] != 0 {
                    "unconverged"
                } else if i <= 1 {
                    "same_method"
                } else if screened[i] {
                    "preliminary"
                } else {
                    "review"
                };
                println!("pressure_summary variant={label} first_ms={:.3} second_ms={:.3} mean_ms={ms:.3} pressure_ms={p:.3} failures={} status={status}", v[0], v[1], failures[i]);
            } else {
                println!("dispatch_summary variant={label} first_ms={:.3} second_ms={:.3} mean_ms={ms:.3} speedup={:.4}", v[0], v[1], reference_ms / ms);
            }
        }
        if pressure {
            assert!(failures.iter().all(|&n| n == 0), "pressure solves missed tolerance, discard timings: {failures:?}");
            println!("pressure_checks passed runs=10 same_method_error={worst:.3e} (review changed methods separately)");
        } else {
            println!("dispatch_checks passed runs=8 max_scaled_error={worst:.3e}");
        }
    }
}
