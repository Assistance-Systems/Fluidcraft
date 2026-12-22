// SPDX-License-Identifier: AGPL-3.0-or-later
//! Paired SST time histories on the 1 m sphere from mesh_flow. Fixed physical dt,
//! potential-flow start and Euler startup followed by BDF2 on every grid.
//! A short run checks stability only. Neither a quiet force trace nor a small
//! difference between two grids establishes statistical or grid convergence.
#[path = "mesh_validation/hotspots.rs"]
mod hotspots;
mod mesh_validation;
#[path = "mesh_validation/feedback.rs"]
mod feedback;
#[path = "mesh_validation/pressure_probe.rs"]
mod pressure_probe;

use fluidcraft::case::{MeshKind, PolySource};
use fluidcraft_api::{execute, Session};
use fluidcraft_case::{
    setup::{FlowStart, Time},
    solver::Solver,
    Resolved,
};
use fluidcraft_fv::{
    auto_mesh::{generate, AutoMesh},
    solver::FvSolver,
};
use fluidcraft_mesh::{geom::norm, quality};
use serde_json::json;
use std::{
    env, fs,
    io::{BufWriter, Write},
    path::Path,
    time::Instant,
};

#[path = "mesh_validation/wall.rs"]
mod wall;
use wall::wall_stats;

const WALL: &str = "Part/surface";
const U: f64 = 17.1;

fn setting(name: &str, default: &str) -> String {
    env::var(name).unwrap_or_else(|_| default.into())
}

fn matrix() -> (Vec<f64>, Vec<String>) {
    let grids: Vec<f64> = setting("FC_MESH_GRIDS", "1,0.5,0.4")
        .split(',')
        .map(|v| v.trim().parse().unwrap())
        .collect();
    assert!(
        grids.iter().all(|h| h.is_finite() && *h > 0.0) && grids.windows(2).all(|p| p[0] > p[1]),
        "supply positive coarse-to-fine base sizes"
    );
    let modes: Vec<_> = setting("FC_MESH_MODES", "standard,adaptive")
        .split(',')
        .map(|s| s.trim().to_owned())
        .collect();
    for (i, m) in modes.iter().enumerate() {
        assert!(
            matches!(
                m.as_str(),
                "standard" | "adaptive" | "graded" | "sized" | "balanced" | "enhanced"
            ) && !modes[..i].contains(m)
        );
    }
    (grids, modes)
}

fn prepare(h: f64, mode: &str) -> Result<(Session, AutoMesh), String> {
    let (mut s, dir) = mesh_validation::case(U, "k_omega_sst");
    execute(
        &mut s,
        "solver.set",
        json!({"method":{"method":"fv_rans","time":"transient","turbulence":"k_omega_sst"}}),
    )
    .unwrap();
    execute(
        &mut s,
        "physics.set",
        json!({"name":"Fluid","time":"transient","turbulence":"k_omega_sst"}),
    )
    .unwrap();
    let name = s.case.solver.mesh.clone();
    for m in s.case.meshes.0.iter_mut().filter(|m| m.name == name) {
        if let MeshKind::Polyhedral {
            source: PolySource::Automated { base_size, .. },
        } = &mut m.kind
        {
            *base_size = h;
        }
    }
    let mut plan = fluidcraft_api::fv::automated_plan(&s.case).unwrap();
    fs::remove_file(dir.join("ball.stl")).unwrap();
    let _ = fs::remove_dir(dir);
    assert_eq!(plan.base_size.value, h);
    plan.controls.adaptive_quality = mode != "standard";
    s.case.sync_setup();
    let phys = s
        .case
        .setup
        .physics
        .0
        .iter_mut()
        .find(|p| p.name == "Fluid")
        .unwrap();
    assert_eq!(phys.time, Time::Transient);
    phys.start = Resolved::user(FlowStart::PotentialFlow);

    let start = Instant::now();
    let mut auto = generate(&plan)?;
    if matches!(mode, "balanced" | "enhanced") {
        let stats = fluidcraft_fv::auto_mesh::balance_core(&mut auto, &[WALL.into()], 5)?;
        if mode == "enhanced" {
            let budget = auto.mesh.n_cells() / 100;
            let changes =
                fluidcraft_fv::auto_mesh::improve_prisms(&mut auto, &[WALL.into()], budget)?;
            println!("outer prisms {changes:?}");
        }
        let after = auto.layers.handoff.ok_or("missing handoff")?;
        println!("balance {stats:?} handoff={after:?}");
        if after.below_target != 0 {
            return Err("unresolved prism-to-core transitions".into());
        }
    }
    if mode == "sized" {
        let stats = fluidcraft_fv::auto_mesh::refine_core(&mut auto, &[WALL.into()], 5)?;
        assert_eq!(auto.quality.cells, auto.mesh.n_cells());
        if stats.accepted == 0 {
            return Err("no acceptable local splits".into());
        }
        println!("refine {stats:?} handoff={:?}", auto.layers.handoff);
    }
    if mode == "graded" {
        let stats = fluidcraft_mesh::optimise::transition::handoff::grade(
            &mut auto.mesh,
            &[WALL.into()],
            &mut auto.layers,
            5,
        )
        .map_err(|e| e.to_string())?;
        if stats.moves == 0 {
            return Err("grading made no moves".into());
        }
    }
    if matches!(mode, "sized" | "graded") {
        println!("final {mode} handoff={:?}", auto.layers.handoff);
    }
    let mesh_s = start.elapsed().as_secs_f64();
    let q = quality::check(&auto.mesh);
    let audit = quality::audit::inspect(&auto.mesh);
    let jumps = audit.worst_jumps().count();
    println!("mesh {mode} h={h} cells={} mesh_s={mesh_s:.3} surface={} wake={} first={} target_y_plus={} prisms={} uncovered={} valid={} jumps={jumps} nonortho={} skew={}",
        auto.mesh.n_cells(), plan.surface_size.value, plan.wake_size.value, plan.first_layer.value, plan.y_plus.value, auto.layers.prism_cells, auto.layers.unlayered_faces,
        audit.valid(), q.max_non_orthogonality, q.max_skewness);
    let faces = auto.mesh.patch(WALL).map_or(0, |p| p.len);
    println!(
        "wall {mode} h={h} faces={faces} layers={}/{} thinned={} min_share={}",
        auto.layers.layers,
        plan.prism_layers.value,
        auto.layers.thinned_points,
        auto.layers.min_share
    );
    if !audit.valid()
        || auto.layers.prism_cells == 0
        || auto.layers.unlayered_faces != 0
        || faces == 0
        || auto.layers.layers != plan.prism_layers.value
        || auto.layers.prism_cells != faces * auto.layers.layers
    {
        return Err("invalid geometry or incomplete wall coverage".into());
    }
    if mode != "standard" && !(jumps == 0 && q.max_non_orthogonality < 60.0 && q.max_skewness < 0.5)
    {
        return Err("adaptive mesh outside quality targets".into());
    }
    Ok((s, auto))
}

#[test]
#[ignore = "screen candidate base sizes without running the solver"]
fn screen_transient_grids() {
    let (grids, modes) = matrix();
    let mut eligible = 0;
    for h in grids {
        let mut ok = true;
        for m in &modes {
            if let Err(e) = prepare(h, m) {
                println!("reject {m} h={h} {e}");
                ok = false;
            }
        }
        println!("screen h={h} eligible={ok}");
        eligible += usize::from(ok);
    }
    assert!(eligible > 0, "no eligible grids");
}

struct Window {
    dt_star: f64,
    warmup: usize,
    samples: usize,
    outer: usize,
}

#[derive(Debug)]
struct Forces {
    mean: f64,
    sigma: f64,
    mean_y: f64,
    mean_z: f64,
    transverse_rms: f64,
    drift: f64,
}

fn forces(v: &[[f64; 3]]) -> Forces {
    assert!(v.len() >= 2 && v.len() % 2 == 0);
    let avg = |a: &[[f64; 3]], i: usize| a.iter().map(|c| c[i]).sum::<f64>() / a.len() as f64;
    let mean = avg(v, 0);
    let (left, right) = v.split_at(v.len() / 2);
    Forces {
        mean,
        sigma: (v.iter().map(|c| (c[0] - mean).powi(2)).sum::<f64>() / v.len() as f64).sqrt(),
        mean_y: avg(v, 1),
        mean_z: avg(v, 2),
        transverse_rms: (v.iter().map(|c| c[1] * c[1] + c[2] * c[2]).sum::<f64>() / v.len() as f64)
            .sqrt(),
        drift: avg(right, 0) - avg(left, 0),
    }
}

#[test]
fn force_window_retains_both_lateral_components() {
    let a = forces(&[[1., 3., 4.], [3., -3., 4.]]);
    assert_eq!((a.mean, a.sigma, a.drift), (2., 1., 2.));
    assert_eq!((a.mean_y, a.mean_z, a.transverse_rms), (0., 4., 5.));
}

fn report(name: &str) -> Option<BufWriter<fs::File>> {
    env::var_os("FC_MESH_REPORT").map(|dir| {
        fs::create_dir_all(&dir).unwrap();
        BufWriter::new(fs::File::create(Path::new(&dir).join(name)).unwrap())
    })
}

fn solve(h: f64, mode: &str, w: &Window, summary: &mut Option<BufWriter<fs::File>>) -> f64 {
    let (s, auto) = prepare(h, mode).unwrap_or_else(|e| panic!("{mode} h={h} {e}"));
    let cells = auto.mesh.n_cells();
    let internal = auto.mesh.n_internal_faces();
    let region = &s.case.setup.regions.get(0).unwrap().name;
    let mut solver = FvSolver::new(&s.case.setup, region, auto.mesh).unwrap();
    let mut local = if setting("FC_MESH_HOTSPOTS", "0") == "1" {
        report(&format!("hotspots-{mode}-h{h}-dt{}.csv", w.dt_star))
            .map(|out| hotspots::Hotspots::new(&solver.flow, &auto.layers, out))
    } else {
        None
    };
    // Matched physical windows downstream of the 1 m sphere. Report
    // the sampled volume as cell-centre selection varies by grid.
    let probes = [1.0, 2.0].map(|x0| {
        let mesh = &solver.flow.m.mesh;
        let cells: Vec<_> = mesh
            .cell_centres()
            .iter()
            .enumerate()
            .filter_map(|(c, &[x, y, z])| {
                ((x - x0).abs() < 0.25 && y * y + z * z < 0.25 * 0.25)
                    .then_some((c, mesh.cell_volumes()[c]))
            })
            .collect();
        let volume: f64 = cells.iter().map(|p| p.1).sum();
        assert!(volume > 0.0, "unresolved wake window at {x0} diameters");
        println!(
            "probe {mode} h={h} x_D={x0} cells={} volume={volume}",
            cells.len()
        );
        (cells, volume)
    });
    let dt = w.dt_star / U;
    let mut csv = report(&format!("transient-{mode}-h{h}-dt{}.csv", w.dt_star));
    if let Some(out) = &mut csv {
        writeln!(out,"step,time_s,t_star,dt_s,sampled,outer,converged,cfl,cd,cy,cz,umax_over_U,pmin_over_q,pmax_over_q,continuity,max_equation_residual,relative_boundary_imbalance,wake_1D_ux_over_U,wake_2D_ux_over_U").unwrap();
    }
    let mut samples = Vec::with_capacity(w.samples);
    let (mut peak_cfl, mut peak_cont, mut peak_eq) = (0.0_f64, 0.0_f64, 0.0_f64);
    let mut peak_imbalance = 0.0_f64;
    let (mut capped, mut sampled_capped) = (0, 0);
    let start = Instant::now();
    let mut prev = 0.0;
    for step in 1..=w.warmup + w.samples {
        let sampled = step > w.warmup;
        solver.begin_step(dt).unwrap();
        let mut converged = false;
        for _ in 0..w.outer {
            let it = solver.outer_iter(&[]).unwrap();
            assert!(
                it.residuals
                    .iter()
                    .all(|r| r.value.is_finite() && r.value >= 0.0),
                "{mode} h={h} step={step} invalid residual"
            );
            converged = it.converged;
            if converged {
                break;
            }
        }
        let info = solver.end_step().unwrap();
        let t = info.time;
        let used_dt = t - prev;
        prev = t;
        assert!((used_dt / dt - 1.0).abs() < 1e-8 && (t / (step as f64 * dt) - 1.0).abs() < 1e-8);
        let cfl = info.cfl_flow.expect("transient flow");
        let cont = info
            .residuals
            .iter()
            .find(|r| r.field == "continuity")
            .unwrap()
            .value;
        let eq = info
            .residuals
            .iter()
            .filter(|r| r.field != "continuity")
            .map(|r| r.value)
            .fold(0.0, f64::max);
        assert!(cfl.is_finite() && cfl >= 0.0);
        peak_cfl = peak_cfl.max(cfl);
        if !converged {
            capped += 1;
        }
        let f = &solver.flow;
        if let Some(log) = &mut local {
            log.record(step, converged, f, used_dt);
        }
        let boundary = &f.flux[internal..];
        let throughput = 0.5 * boundary.iter().map(|x| x.abs()).sum::<f64>();
        let imbalance = boundary.iter().sum::<f64>().abs() / throughput;
        assert!(throughput > 0.0 && throughput.is_finite() && imbalance.is_finite());
        // As in mesh_flow, force is per unit density, reference area pi D^2 / 4.
        let q = 0.5 * U * U;
        let coeff = f
            .force(&[WALL])
            .map(|v| v / (q * std::f64::consts::PI * 0.25));
        let [cd, cy, cz] = coeff;
        let mut umax = 0.0_f64;
        let (mut pmin, mut pmax) = (f64::INFINITY, f64::NEG_INFINITY);
        for c in 0..cells {
            let u = norm([f.u[0].cells[c], f.u[1].cells[c], f.u[2].cells[c]]) / U;
            let p = f.p.cells[c] / q;
            assert!(
                u.is_finite() && p.is_finite(),
                "{mode} h={h} step={step} cell={c}"
            );
            umax = umax.max(u);
            pmin = pmin.min(p);
            pmax = pmax.max(p);
        }
        let [wake1, wake2] = probes.each_ref().map(|(cells, v)| {
            cells
                .iter()
                .map(|&(c, vol)| vol * f.u[0].cells[c])
                .sum::<f64>()
                / (*v * U)
        });
        assert!(wake1.is_finite() && wake2.is_finite());
        if let Some(out) = &mut csv {
            writeln!(out,"{step},{t},{},{used_dt},{sampled},{},{converged},{cfl},{cd},{cy},{cz},{umax},{pmin},{pmax},{cont},{eq},{imbalance},{wake1},{wake2}",t*U,info.outer_iters).unwrap();
        }
        assert!(
            coeff.iter().all(|v| v.is_finite()) && umax < 5.0 && cont < 0.01,
            "{mode} h={h} step={step} Umax/U={umax} continuity={cont} forces={coeff:?}"
        );
        if sampled {
            assert!(
                norm(coeff) < 5.0 && pmin > -20.0 && pmax < 20.0,
                "{mode} h={h} step={step} forces={coeff:?} p/q=[{pmin},{pmax}]"
            );
            samples.push(coeff);
            peak_cont = peak_cont.max(cont);
            peak_imbalance = peak_imbalance.max(imbalance);
            peak_eq = peak_eq.max(eq);
            if !converged {
                sampled_capped += 1;
            }
        }
        if step == w.warmup + w.samples {
            println!(
                "final {mode} h={h} wake={wake1},{wake2} wall_y_plus_min_p05_p50_p95_max_mean={:?}",
                wall_stats(&solver)
            );
        }
        if step == 1 || step % 50 == 0 {
            println!(
                "{mode} h={h} step={step} t*={} Cd={cd} CFL={cfl} elapsed={:.2}",
                t * U,
                start.elapsed().as_secs_f64()
            );
        }
    }
    if let Some(out) = &mut csv {
        out.flush().unwrap();
    }
    let elapsed = start.elapsed().as_secs_f64();
    let a = forces(&samples);
    let t0 = w.warmup as f64 * dt;
    let t1 = (w.warmup + w.samples) as f64 * dt;
    println!("result {mode} h={h} cells={cells} dt_s={dt} interval_s=({t0},{t1}] peak_CFL={peak_cfl} capped={capped} sampled_capped={sampled_capped}/{} sampled_peak_cont={peak_cont} sampled_peak_eq={peak_eq} sampled_peak_imbalance={peak_imbalance} {a:?} solve_s={elapsed:.3}",w.samples);
    if let Some(out) = summary {
        writeln!(out,"{mode},{h},{cells},{},{dt},{t0},{t1},{},{},{},{capped},{sampled_capped},{peak_cfl},{peak_cont},{peak_eq},{peak_imbalance},{},{},{},{},{},{},{elapsed}",w.dt_star,w.warmup,w.samples,w.outer,a.mean,a.sigma,a.mean_y,a.mean_z,a.transverse_rms,a.drift).unwrap();
        out.flush().unwrap();
    }
    assert!(a.mean > 0.0);
    if setting("FC_MESH_REQUIRE_CONVERGED", "0") == "1" {
        assert_eq!(
            capped, 0,
            "outer iteration cap reached without meeting the solver tolerance"
        );
    }
    a.mean
}

#[test]
#[ignore = "paired transient sphere study, use --ignored --exact transient_sphere --nocapture"]
fn transient_sphere() {
    let (grids, modes) = matrix();
    let w = Window {
        dt_star: setting("FC_MESH_DT_STAR", "0.02").parse().unwrap(),
        warmup: setting("FC_MESH_WARMUP", "20").parse().unwrap(),
        samples: setting("FC_MESH_SAMPLES", "40").parse().unwrap(),
        outer: setting("FC_MESH_OUTER", "20").parse().unwrap(),
    };
    assert!(
        w.dt_star.is_finite()
            && w.dt_star > 0.0
            && w.outer > 0
            && w.warmup > 0
            && w.samples >= 2
            && w.samples % 2 == 0
            && w.warmup.checked_add(w.samples).is_some()
    );
    let mut summary = report(&format!("transient-summary-dt{}.csv", w.dt_star));
    if let Some(out) = &mut summary {
        writeln!(out,"mode,h,cells,dt_star,dt_s,t_start_exclusive_s,t_end_s,warmup,samples,max_outer,capped,sampled_capped,peak_cfl,sampled_peak_continuity,sampled_peak_residual,sampled_peak_boundary_imbalance,mean_cd,sigma_cd,mean_cy,mean_cz,transverse_rms,cd_second_minus_first,solve_s").unwrap();
    }
    let mut prior = vec![None::<f64>; modes.len()];
    for h in grids {
        let mut base = None::<f64>;
        for (i, mode) in modes.iter().enumerate() {
            let mean = solve(h, mode, &w, &mut summary);
            if let Some(coarse) = prior[i] {
                println!(
                    "grid {mode} h={h} relative_mean_cd_change={:+.4}%",
                    100.0 * (mean / coarse - 1.0)
                );
            }
            if let Some(reference) = base {
                println!(
                    "pair {mode} vs {} h={h} relative_mean_cd_change={:+.4}%",
                    modes[0],
                    100.0 * (mean / reference - 1.0)
                );
            }
            prior[i] = Some(mean);
            base.get_or_insert(mean);
        }
    }
}
