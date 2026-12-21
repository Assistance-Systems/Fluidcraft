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
            writeln!(out, "step,time_s,outer,converged,largest_equation,residual,continuity,cfl,cd,validation,target_peak").unwrap();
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
                peak = peak.max(scaled);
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
            writeln!(out, "{},{},{},{converged},{},{},{cont},{cfl},{cd},{check},{peak}",
                self.step, info.time, info.outer_iters, largest.field, largest.value).unwrap();
            out.flush().unwrap();
        }
    }
}

fn compare(
    mut control: Run,
    mut trial: Run,
    targets: &[Target],
    count: usize,
) -> bool {
    // Replay from the same potential-flow start. Only subsequent steps
    // count as evidence for accepting a mesh change.
    for _ in 0..control.step {
        trial.advance(None);
    }
    let (mut a, mut b) = (Metrics::default(), Metrics::default());
    for _ in 0..count {
        control.advance(Some((targets, &mut a)));
        trial.advance(Some((targets, &mut b)));
    }
    // Include startup and pilot steps, which are outside the metrics window.
    let accept = control.capped == 0 && trial.capped == 0 && b.improved_over(&a);
    println!(
        "dt={} reference={a:?} trial={b:?} reference_capped_all={} trial_capped_all={} accept={accept}",
        control.dt, control.capped, trial.capped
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
    let (session, mesh) = prepare(h, "adaptive").unwrap();
    let mut study = Study::new(&mesh, &[WALL.into()], 1., U).unwrap();
    let mut full = Run::new(&session, &mesh, "control", dt, outer);
    let mut half = Run::new(&session, &mesh, "control-half", dt / 2., outer);
    for step in 0..warmup.checked_add(sample).unwrap() {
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
    let a = compare(full, Run::new(&session, &candidate, "candidate", dt, outer), &targets, validation);
    let b = compare(half, Run::new(&session, &candidate, "candidate-half", dt / 2., outer), &targets, half_validation);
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
