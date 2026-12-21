// SPDX-License-Identifier: AGPL-3.0-or-later
//! Paired, opt-in sphere experiment. No live solution is interpolated.
use super::{prepare, report, setting, AutoMesh, FvSolver, Session, Solver, U, WALL};
use fluidcraft_fv::auto_mesh::feedback::{Study, Target};
use std::io::{BufWriter, Write};
use std::fs::File;

struct Run {
    solver: FvSolver,
    stream: Option<BufWriter<File>>,
    step: usize,
    dt: f64,
    outer: usize,
    capped: usize,
}

#[derive(Default, Debug)]
struct Metrics {
    capped: usize,
    iterations: usize,
    max_defect: f64,
    max_continuity: f64,
    max_equation: f64,
    max_cfl: f64,
    drag_sum: f64,
    n: usize,
}

impl Metrics {
    fn improved_over(&self, base: &Self) -> bool {
        self.n > 0
            && self.n == base.n
            && base.capped == 0
            && self.capped == 0
            && self.iterations <= base.iterations
            && self.max_defect < 0.95 * base.max_defect
            && self.max_continuity <= (1.1 * base.max_continuity).max(1e-10)
            && self.max_equation <= (1.1 * base.max_equation).max(1e-12)
            && self.max_cfl <= 1.05 * base.max_cfl
            && (self.drag_sum - base.drag_sum).abs() / (self.n as f64) <= 0.005
    }
}

impl Run {
    fn new(s: &Session, mesh: &AutoMesh, tag: &str, dt: f64, outer: usize) -> Self {
        let region = &s.case.setup.regions.get(0).unwrap().name;
        let solver = FvSolver::new(&s.case.setup, region, mesh.mesh.clone()).unwrap();
        let mut stream = report(&format!("feedback-{tag}.csv"));
        if let Some(out) = &mut stream {
            writeln!(out, "step,time_s,outer,converged,largest_equation,residual,continuity,cfl,cd,validation,target_peak,target_cell,target_equation,residual_Ux,residual_Uy,residual_Uz,residual_p,residual_k,residual_omega").unwrap();
        }
        Self { solver, stream, step: 0, dt, outer, capped: 0 }
    }

    fn advance(&mut self, validation: Option<(&[Target], &mut Metrics)>) {
        self.step += 1;
        self.solver.begin_step(self.dt).unwrap();
        let mut converged = false;
        for _ in 0..self.outer {
            self.solver.flow.request_cell_defects();
            let it = self.solver.outer_iter(&[]).unwrap();
            assert!(it.residuals.iter().all(|r| r.value.is_finite() && r.value >= 0.));
            converged = it.converged;
            if converged {
                break;
            }
        }
        self.capped += usize::from(!converged);
        let info = self.solver.end_step().unwrap();
        assert!((info.time / self.dt - self.step as f64).abs() < 1e-7);
        let largest = info.residuals.iter().filter(|r| r.field != "continuity")
            .max_by(|a, b| a.value.total_cmp(&b.value)).unwrap();
        let cont = info.residuals.iter().find(|r| r.field == "continuity").unwrap().value;
        let flow = &self.solver.flow;
        let cd = flow.force(&[WALL])[0] / (0.5 * U * U * std::f64::consts::PI * 0.25);
        let cfl = info.cfl_flow.unwrap();
        assert!(cont.is_finite() && cont < 0.01 && cd.is_finite() && cd.abs() < 5.);
        assert!(cfl.is_finite() && cfl >= 0.);
        assert!(flow.p.cells.iter().all(|p| p.is_finite()));
        for i in 0..flow.m.n_cells() {
            let u = flow.u.each_ref().map(|u| u.cells[i]);
            assert!(fluidcraft_mesh::geom::norm(u) < 5. * U);
        }
        let mut peak = 0.0_f64;
        let mut worst = None;
        let check = validation.is_some();
        if let Some((targets, metrics)) = validation {
            let d = flow.cell_defects().expect("requires CPU observations");
            for t in targets {
                let c = t.cell;
                let value = match t.equation {
                    "p" => d.pressure[c],
                    "Ux" => d.momentum[0][c] / U,
                    "Uy" => d.momentum[1][c] / U,
                    "Uz" => d.momentum[2][c] / U,
                    _ => unreachable!(),
                };
                let scaled = value.abs() / (U * flow.m.mesh.cell_volumes()[c]);
                assert!(scaled.is_finite());
                if worst.is_none() || scaled > peak {
                    peak = scaled;
                    worst = Some((c, t.equation));
                }
            }
            metrics.max_defect = metrics.max_defect.max(peak);
            metrics.iterations += info.outer_iters;
            metrics.capped += usize::from(!converged);
            metrics.max_continuity = metrics.max_continuity.max(cont);
            metrics.max_equation = metrics.max_equation.max(largest.value);
            metrics.max_cfl = metrics.max_cfl.max(cfl);
            metrics.drag_sum += cd;
            metrics.n += 1;
        }
        if let Some(out) = &mut self.stream {
            write!(out, "{},{},{},{converged},{},{},{cont},{cfl},{cd},{check},{peak},",
                self.step, info.time, info.outer_iters, largest.field, largest.value).unwrap();
            if let Some((cell, field)) = worst {
                write!(out, "{cell},{field}").unwrap();
            } else {
                write!(out, ",").unwrap();
            }
            for field in ["Ux", "Uy", "Uz", "p", "k", "omega"] {
                write!(out, ",").unwrap();
                if let Some(r) = info.residuals.iter().find(|r| r.field == field) {
                    write!(out, "{}", r.value).unwrap();
                }
            }
            writeln!(out).unwrap();
            out.flush().unwrap();
        }
    }
}

impl Metrics {
    fn append(&mut self, window: &Self) {
        self.n += window.n;
        self.capped += window.capped;
        self.iterations += window.iterations;
        self.max_defect = self.max_defect.max(window.max_defect);
        self.max_continuity = self.max_continuity.max(window.max_continuity);
        self.max_equation = self.max_equation.max(window.max_equation);
        self.max_cfl = self.max_cfl.max(window.max_cfl);
        self.drag_sum += window.drag_sum;
    }
}

#[derive(Default)]
struct Comparison {
    reference: Metrics,
    candidate: Metrics,
    rejected: usize,
}

impl Comparison {
    fn record(&mut self, a: &Metrics, b: &Metrics) -> bool {
        let pass = b.improved_over(a);
        self.rejected += usize::from(!pass);
        self.reference.append(a);
        self.candidate.append(b);
        pass
    }

    fn accepts(&self, expected: usize, reference_capped: usize, candidate_capped: usize) -> bool {
        self.reference.n == expected
            && self.candidate.n == expected
            && reference_capped == 0
            && candidate_capped == 0
            && self.rejected == 0
            && self.candidate.improved_over(&self.reference)
    }
}

// Keep the last block at least as long as the pilot sample, even for a
// validation length that is not a multiple of the sample count.
fn next_window(left: usize, sample: usize) -> usize {
    if left / sample < 2 { left } else { sample }
}

fn compare_window(
    control: &mut Run,
    trial: &mut Run,
    targets: &[Target],
    count: usize,
    total: &mut Comparison,
    report: &mut Option<BufWriter<File>>,
) {
    assert_eq!(control.step, trial.step);
    assert_eq!(control.dt, trial.dt);
    let first = control.step + 1;
    let (mut a, mut b) = (Metrics::default(), Metrics::default());
    for _ in 0..count {
        control.advance(Some((targets, &mut a)));
        trial.advance(Some((targets, &mut b)));
    }
    let pass = total.record(&a, &b);
    let last = control.step;
    println!("dt={} steps={first}..={last} reference={a:?} trial={b:?} window_pass={pass}", control.dt);
    if let Some(out) = report {
        writeln!(out, "{},{first},{last},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{pass}",
            control.dt, a.max_defect, b.max_defect, a.iterations, b.iterations,
            a.max_equation, b.max_equation, a.max_continuity, b.max_continuity,
            a.max_cfl, b.max_cfl, a.drag_sum / a.n as f64, b.drag_sum / b.n as f64,
            a.capped, b.capped, control.capped, trial.capped).unwrap();
        out.flush().unwrap();
    }
}

fn verdict(control: &Run, trial: &Run, total: &Comparison, expected: usize) -> bool {
    let accept = total.accepts(expected, control.capped, trial.capped);
    println!(
        "dt={} reference={:?} trial={:?} reference_capped_all={} trial_capped_all={} rejected_windows={} aggregate_pass={} accept={accept}",
        control.dt, total.reference, total.candidate, control.capped, trial.capped,
        total.rejected, total.candidate.improved_over(&total.reference)
    );
    accept
}

#[test]
#[ignore = "two time steps and independent pilot and validation windows"]
fn paired_sphere() {
    let h: f64 = setting("FC_FEEDBACK_H", "0.5").parse().unwrap();
    let dt: f64 = setting("FC_MESH_DT_STAR", "0.01").parse::<f64>().unwrap() / U;
    let outer: usize = setting("FC_MESH_OUTER", "200").parse().unwrap();
    let warmup: usize = setting("FC_MESH_WARMUP", "2").parse().unwrap();
    let sample: usize = setting("FC_MESH_SAMPLES", "4").parse().unwrap();
    // Extend the independent window without changing the pilot or its ranking.
    let validation: usize = setting("FC_FEEDBACK_VALIDATION", &sample.to_string()).parse().unwrap();
    assert!(validation >= sample, "validation must cover at least the pilot sample count");
    let half_validation = validation.checked_mul(2).unwrap();
    let budget: usize = setting("FC_FEEDBACK_TARGETS", "32").parse().unwrap();
    assert!(h > 0. && h.is_finite() && dt.is_finite() && dt > 0. && outer > 0 && warmup > 0 && sample >= 3);
    let pilot = warmup.checked_add(sample).unwrap();
    let final_step = pilot.checked_add(validation).unwrap();
    let final_half_step = final_step.checked_mul(2).unwrap();
    println!("feedback h={h} dt={dt} outer={outer} warmup={warmup} sample={sample} budget={budget} validation={validation} final_steps={final_step}/{final_half_step}");
    let (session, mesh) = prepare(h, "adaptive").unwrap();
    let mut study = Study::new(&mesh, &[WALL.into()], 1., U).unwrap();
    let mut full = Run::new(&session, &mesh, "control", dt, outer);
    let mut half = Run::new(&session, &mesh, "control-half", dt / 2., outer);
    for step in 0..pilot {
        full.advance(None);
        half.advance(None);
        half.advance(None);
        if step >= warmup {
            study.observe(&full.solver.flow, &half.solver.flow).unwrap();
        }
    }
    let mut targets = study.targets();
    println!("persistent columns={} budget={budget}", targets.len());
    if let Some(mut out) = report("feedback-targets.csv") {
        writeln!(out, "rank,wall,cell,x,y,z,equation,hits,score,selected").unwrap();
        for (i,t) in targets.iter().enumerate() {
            let [x,y,z] = mesh.mesh.cell_centres()[t.cell];
            writeln!(out, "{},{},{},{x},{y},{z},{},{},{},{}", i + 1, t.wall, t.cell, t.equation, t.hits, t.score, i < budget).unwrap();
        }
        out.flush().unwrap();
    }
    let Some(candidate) = study.trial(budget, 5).unwrap() else {
        println!("Keep original mesh. No eligible improvement.");
        return;
    };
    targets.truncate(budget);
    assert_eq!(mesh.mesh.n_cells(), candidate.mesh.n_cells());
    assert_eq!(mesh.mesh.n_faces(), candidate.mesh.n_faces());
    assert!(candidate.layers.handoff.unwrap().below_target < mesh.layers.handoff.unwrap().below_target);
    println!("handoff {:?} -> {:?}", mesh.layers.handoff, candidate.layers.handoff);
    // Keep both time steps at matched endpoints. A complete pair of rows
    // survives even if the job is interrupted during a later window.
    let mut candidate_full = Run::new(&session, &candidate, "candidate", dt, outer);
    let mut candidate_half = Run::new(&session, &candidate, "candidate-half", dt / 2., outer);
    for _ in 0..full.step {
        candidate_full.advance(None);
        candidate_half.advance(None);
        candidate_half.advance(None);
    }
    let mut windows = report("feedback-windows.csv");
    if let Some(out) = &mut windows {
        writeln!(out, "dt_s,first,last,ref_peak,trial_peak,ref_outer,trial_outer,ref_residual,trial_residual,ref_continuity,trial_continuity,ref_cfl,trial_cfl,ref_cd,trial_cd,ref_capped,trial_capped,ref_capped_all,trial_capped_all,window_pass").unwrap();
        out.flush().unwrap();
    }
    let (mut coarse, mut fine) = (Comparison::default(), Comparison::default());
    let mut left = validation;
    while left > 0 {
        let count = next_window(left, sample);
        compare_window(&mut full, &mut candidate_full, &targets, count, &mut coarse, &mut windows);
        compare_window(&mut half, &mut candidate_half, &targets, 2 * count, &mut fine, &mut windows);
        assert_eq!(half.step, 2 * full.step);
        left -= count;
    }
    assert_eq!((full.step, half.step), (final_step, final_half_step));
    let a = verdict(&full, &candidate_full, &coarse, validation);
    let b = verdict(&half, &candidate_half, &fine, half_validation);
    println!("recommend candidate={}", a && b);
}

#[test]
fn a_smaller_local_defect_alone_is_insufficient() {
    let mut base = Metrics { n: 4, iterations: 20, max_defect: 1., ..Default::default() };
    let mut trial = Metrics { n: 4, iterations: 20, max_defect: 0.8, ..Default::default() };
    assert!(trial.improved_over(&base));
    base.capped = 1;
    assert!(!trial.improved_over(&base));
    base.capped = 0;
    trial.capped = 1;
    assert!(!trial.improved_over(&base));
    trial.capped = 0;
    trial.drag_sum = 0.1;
    assert!(!trial.improved_over(&base));
    trial.drag_sum = 0.;
    trial.iterations += 1;
    assert!(!trial.improved_over(&base));
}

#[test]
fn an_early_peak_cannot_hide_a_later_regression() {
    let sample = |peak| Metrics { n: 4, iterations: 20, max_defect: peak, ..Default::default() };
    let mut result = Comparison::default();
    assert!(result.record(&sample(10.), &sample(7.)));
    assert!(!result.accepts(8, 0, 0)); // Truncated after the first window.
    assert!(result.accepts(4, 0, 0));
    assert!(!result.accepts(4, 1, 0)); // Reference pilot failed.
    assert!(!result.accepts(4, 0, 1)); // Candidate replay failed.
    assert!(!result.record(&sample(1.), &sample(1.1)));
    assert!(result.candidate.improved_over(&result.reference));
    assert!(!result.accepts(8, 0, 0));
}

#[test]
fn aligned_windows_count_every_step_once() {
    for (validation, expected) in [(4, vec![4]), (8, vec![4, 4]), (14, vec![4, 4, 6])] {
        let mut left = validation;
        let mut lengths = Vec::new();
        let mut result = Comparison::default();
        while left > 0 {
            let n = next_window(left, 4);
            lengths.push(n);
            let a = Metrics { n, iterations: n * 2, max_defect: 1., ..Default::default() };
            let b = Metrics { n, iterations: n, max_defect: 0.8, ..Default::default() };
            assert!(result.record(&a, &b));
            left -= n;
        }
        assert_eq!(lengths, expected);
        assert_eq!(result.reference.iterations, validation * 2);
        assert!(result.accepts(validation, 0, 0));
    }
}
