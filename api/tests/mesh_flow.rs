// SPDX-License-Identifier: AGPL-3.0-or-later
//! Paired steady sphere comparisons. No solver settings are changed between meshes.
mod mesh_validation;

use fluidcraft_case::solver::Solver;
use fluidcraft_fv::{auto_mesh::generate, solver::FvSolver};
use fluidcraft_mesh::geom::norm;
use std::io::Write;
use std::time::Instant;

const WALL: &str = "Part/surface";

fn wall_stats(s: &FvSolver) -> [f64; 6] {
    let m = &s.flow.m.mesh;
    let y = s
        .fields()
        .boundary_values(0, "Wall y+")
        .expect("wall field");
    let mut pairs: Vec<_> = m
        .patch(WALL)
        .unwrap()
        .faces()
        .map(|f| {
            let value = y[f - m.n_internal_faces()];
            let area = norm(m.face_areas()[f]);
            assert!(value.is_finite() && value >= 0.0 && area > 0.0 && area.is_finite());
            (value, area)
        })
        .collect();
    pairs.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
    let area: f64 = pairs.iter().map(|p| p.1).sum();
    let quantile = |p: f64| {
        let mut sum = 0.0;
        pairs
            .iter()
            .find(|v| {
                sum += v.1;
                sum >= p * area
            })
            .unwrap()
            .0
    };
    [
        pairs[0].0,
        quantile(0.05),
        quantile(0.5),
        quantile(0.95),
        pairs.last().unwrap().0,
        pairs.iter().map(|(y, a)| y * a).sum::<f64>() / area,
    ]
}

fn solve(speed: f64, model: &str, n: usize, adaptive: bool, graded: bool) -> f64 {
    let (mut s, dir) = mesh_validation::case(speed, model);
    let mut plan = fluidcraft_api::fv::automated_plan(&s.case).unwrap();
    plan.controls.adaptive_quality = adaptive;
    let mut auto = generate(&plan).unwrap();
    if graded {
        assert!(adaptive);
        let walls = [String::from(WALL)];
        let stats = fluidcraft_mesh::optimise::transition::handoff::grade(
            &mut auto.mesh,
            &walls,
            &mut auto.layers,
            5,
        )
        .unwrap();
        assert!(stats.moves > 0);
        let q = fluidcraft_mesh::quality::check(&auto.mesh);
        assert!(q.max_non_orthogonality < 60.0 && q.max_skewness < 0.5);
    }
    let audit = fluidcraft_mesh::quality::audit::inspect(&auto.mesh);
    assert!(audit.valid() && auto.layers.unlayered_faces == 0 && auto.layers.prism_cells > 0);
    let mode = if graded {
        "graded"
    } else if adaptive {
        "adaptive"
    } else {
        "standard"
    };
    let cells = auto.mesh.n_cells();
    println!(
        "mesh {model} {mode} cells={cells} jumps={} first={} target_y_plus={} layers={:?}",
        audit.worst_jumps().count(),
        plan.first_layer.value,
        plan.y_plus.value,
        auto.layers
    );
    if model == "k_omega_sst" {
        assert_eq!(audit.worst_jumps().count(), if adaptive { 0 } else { 72 });
    }
    s.case.sync_setup();
    let region = &s.case.setup.regions.get(0).unwrap().name;
    let mut solver = FvSolver::new(&s.case.setup, region, auto.mesh).unwrap();
    std::fs::remove_file(dir.join("ball.stl")).unwrap();
    let _ = std::fs::remove_dir(dir);
    let mut csv = std::env::var_os("FC_MESH_REPORT").map(|dir| {
        std::io::BufWriter::new(
            std::fs::File::create(std::path::Path::new(&dir).join(format!("{model}-{mode}.csv")))
                .unwrap(),
        )
    });
    let mut history = Vec::with_capacity(n);
    let start = Instant::now();
    let mut names = Vec::new();
    let mut peaks = Vec::new();
    for step in 1..=n {
        solver.begin_step(1.0).unwrap();
        solver.outer_iter(&[]).unwrap();
        let info = solver.end_step().unwrap();
        let f = &solver.flow;
        let cd = 2.0 * f.force(&[WALL])[0] / (speed * speed * std::f64::consts::PI * 0.25);
        let mut umax = 0.0_f64;
        let (mut pmin, mut pmax) = (f64::INFINITY, f64::NEG_INFINITY);
        for c in 0..cells {
            let u = norm([f.u[0].cells[c], f.u[1].cells[c], f.u[2].cells[c]]);
            let p = f.p.cells[c];
            assert!(
                u.is_finite() && p.is_finite(),
                "{mode} step {step} cell {c}"
            );
            umax = umax.max(u);
            pmin = pmin.min(p);
            pmax = pmax.max(p);
        }
        assert!(cd.is_finite() && !info.residuals.is_empty());
        assert!(info
            .residuals
            .iter()
            .all(|r| r.value.is_finite() && r.value >= 0.0));
        if step == 1 {
            names = info.residuals.iter().map(|r| r.field.clone()).collect();
            peaks = vec![0.0_f64; names.len()];
            if let Some(out) = &mut csv {
                writeln!(
                    out,
                    "iteration,cd,umax_over_U,pmin_over_q,pmax_over_q,{}",
                    names.join(",")
                )
                .unwrap();
            }
        }
        assert!(info.residuals.iter().map(|r| &r.field).eq(names.iter()));
        for (r, p) in info.residuals.iter().zip(&mut peaks) {
            *p = p.max(r.value);
        }
        let q = 0.5 * speed * speed;
        if let Some(out) = &mut csv {
            write!(
                out,
                "{step},{cd},{},{},{}",
                umax / speed,
                pmin / q,
                pmax / q
            )
            .unwrap();
            for r in &info.residuals {
                write!(out, ",{}", r.value).unwrap();
            }
            writeln!(out).unwrap();
        }
        history.push(cd);
        if step % 50 == 0 || step == n || step == 10 {
            println!("{model} {mode} step={step} cd={cd:.8} umax/U={:.5} p/q=[{:.4},{:.4}] elapsed={:.2}",umax/speed,pmin/q,pmax/q,start.elapsed().as_secs_f64());
        }
        if step > 10 && model == "k_omega_sst" {
            assert!(
                cd.abs() < 2.0 && umax < 2.5 * speed && pmax < 1.2 * q && pmin > -4.0 * q,
                "{mode} flow left the sphere stability envelope on step {step}"
            );
        }
        if step == n {
            for (r, p) in info.residuals.iter().zip(&peaks) {
                println!(
                    "{mode} residual {} peak={:.5e} final={:.5e}",
                    r.field, p, r.value
                );
            }
        }
    }
    if let Some(out) = &mut csv {
        out.flush().unwrap();
    }
    let cd = history[n - 1];
    assert!(cd > 0.0);
    let drift = (cd - history[n - 26]).abs() / cd;
    let tail = &history[n - 25..];
    let mean = tail.iter().sum::<f64>() / 25.0;
    let span = (tail.iter().copied().fold(f64::NEG_INFINITY, f64::max)
        - tail.iter().copied().fold(f64::INFINITY, f64::min))
        / mean.abs();
    let f = &solver.flow;
    let div = fluidcraft_fv::ops::divergence(&f.m, &f.flux);
    let net = div.iter().sum::<f64>();
    let sum = div.iter().map(|v| v.abs()).sum::<f64>();
    assert!(net.is_finite() && sum.is_finite());
    println!("result {model} {mode} cells={cells} steps={n} cd={cd:.8} mean25={mean:.8} drift25={drift:.4e} span25={span:.4e} flux_net={net:.5e} flux_abs={sum:.5e}");
    if model == "k_omega_sst" {
        println!(
            "{mode} area weighted wall y+ [min p05 median p95 max mean] {:?}",
            wall_stats(&solver)
        );
    } else {
        assert!(drift < 2e-3 && (cd - 1.087).abs() < 0.12 * 1.087);
    }
    cd
}

fn compare(speed: f64, model: &str, steps: usize) {
    let standard = solve(speed, model, steps, false, false);
    let adaptive = solve(speed, model, steps, true, false);
    println!(
        "{model} relative Cd change {:+.4}%",
        100.0 * (adaptive / standard - 1.0)
    );
}

#[test]
#[ignore = "paired SST solve, use scripts/test-mesh-validation.sh"]
fn sst_sphere() {
    compare(17.1, "k_omega_sst", steps());
}

fn steps() -> usize {
    let n = std::env::var("FC_MESH_STEPS")
        .map(|s| s.parse::<usize>().unwrap())
        .unwrap_or(300);
    assert!(n >= fluidcraft_fv::solver::LIMITED_START + 40);
    n
}

#[test]
#[ignore = "experimental fixed-prism core grading, use --graded"]
fn graded_sphere() {
    solve(17.1, "k_omega_sst", steps(), true, true);
}

#[test]
#[ignore = "paired laminar reference, use scripts/test-mesh-validation.sh"]
fn laminar_sphere() {
    compare(1.5e-3, "laminar", 250);
}
