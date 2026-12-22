// SPDX-License-Identifier: AGPL-3.0-or-later
//! Replay the fixed eight-wall sphere case from mesh-feedback.md.
//! Each run starts from potential flow. No field transfer between meshes.
use super::{prepare, report, setting, FvSolver, Solver, U, WALL};
use fluidcraft_fv::grad::conditioning;
use fluidcraft_mesh::{
    optimise::transition::handoff::{balance_selected, profile},
    PolyMesh,
};
use std::collections::VecDeque;
use std::io::Write;

// Wall and observed cell on the pinned 61,612-cell grid. The first four
// observations were pressure, the rest Uz. Here we study pressure everywhere.
const TARGETS: [(usize, usize); 8] = [
    (203161, 24357),
    (203081, 23297),
    (204081, 38415),
    (204161, 39267),
    (202329, 10933),
    (202323, 10850),
    (204921, 51433),
    (204915, 51367),
];
const WATCH: usize = TARGETS[0].1;

fn distances(a: &PolyMesh, b: &PolyMesh) -> Vec<usize> {
    assert_eq!(a.owner(), b.owner());
    assert_eq!(a.neighbour(), b.neighbour());
    let mut hops = vec![usize::MAX; a.n_cells()];
    let mut queue = VecDeque::new();
    for (c, h) in hops.iter_mut().enumerate() {
        if a.cell_face_points(c).any(|p| a.points()[p] != b.points()[p]) {
            *h = 0;
            queue.push_back(c);
        }
    }
    assert!(!queue.is_empty());
    while let Some(c) = queue.pop_front() {
        for &f in a.cell_faces(c) {
            let Some(&n) = a.neighbour().get(f) else { continue };
            let owner = a.owner()[f];
            let next = if owner == c { n } else { owner };
            if hops[next] == usize::MAX {
                hops[next] = hops[c] + 1;
                queue.push_back(next);
            }
        }
    }
    hops
}

fn cosine(a: &[f64], b: &[f64]) -> f64 {
    if a.is_empty() {
        return 0.;
    }
    assert_eq!(a.len(), b.len());
    let (mut aa, mut bb, mut ab) = (0., 0., 0.);
    for (&x, &y) in a.iter().zip(b) {
        aa += x * x;
        bb += y * y;
        ab += x * y;
    }
    if aa == 0. || bb == 0. {
        0.
    } else {
        ab / (aa.sqrt() * bb.sqrt())
    }
}

#[test]
fn sign_reversal_is_distinct_from_decay() {
    assert_eq!(cosine(&[], &[1.]), 0.);
    assert!(cosine(&[1., -2.], &[-1., 2.]) < -0.999);
    assert!(cosine(&[1., -2.], &[0.1, -0.2]) > 0.999);
}

// A nearly reversed pressure defect can be normal during rapid decay.
// Require three consecutive near-reversals at nearly constant strength.
// Only the next pressure update is damped. A fresh step starts unarmed.
#[derive(Default)]
struct Cycle {
    last: f64,
    repeats: usize,
    armed: bool,
}

impl Cycle {
    fn observe(&mut self, residual: f64, similarity: f64) {
        let steady = self.last > 0. && (0.95..=1.05).contains(&(residual / self.last));
        if similarity <= -0.99 && steady {
            self.repeats += 1;
        } else {
            self.repeats = 0;
        }
        self.last = residual;
        self.armed = self.repeats >= 3;
    }

    fn take(&mut self) -> bool {
        if self.armed {
            *self = Self::default();
            return true;
        }
        false
    }
}

#[test]
fn cycle_needs_repetition_and_slow_decay() {
    let mut cycle = Cycle::default();
    for p in [1., 0.5, 0.2, 0.1, 0.05] {
        cycle.observe(p, -1.);
        assert!(!cycle.take());
    }
    for c in [-1., -1., 0.1, -1., -1.] {
        cycle.observe(0.05, c);
        assert!(!cycle.take());
    }
    cycle.observe(0.05, -1.);
    assert!(cycle.take());
    assert!(!cycle.take());
}

#[test]
#[ignore = "fixed sphere pressure replay through step 21"]
fn sphere() {
    let mode = setting("FC_PROBE_MODE", "trial");
    let end: usize = setting("FC_PROBE_END", "22").parse().unwrap();
    let half = setting("FC_PROBE_HALF", "0") == "1";
    let guarded = matches!(mode.as_str(), "guard" | "guard-reference");
    let reference = matches!(mode.as_str(), "reference" | "guard-reference");
    assert!(end >= 21);
    assert!(!half || guarded || matches!(mode.as_str(), "reference" | "trial"));
    assert!(matches!(
        mode.as_str(),
        "reference" | "trial" | "tight" | "relax" | "single" | "extra" | "guard" | "guard-reference"
    ));
    let (session, base) = prepare(0.5, "adaptive").unwrap();
    assert_eq!(base.mesh.n_cells(), 61612);
    let walls = [WALL.to_owned()];
    let mut mask = vec![false; base.mesh.n_faces()];
    let columns = profile::examine(&base.mesh, &walls, &base.layers).unwrap();
    for (wall, cell) in TARGETS {
        let col = columns.iter().find(|x| x.wall == wall).unwrap();
        assert!(col.cells.contains(&cell) || col.core == cell);
        mask[wall] = true;
    }
    let mut trial = base.clone();
    let moves = balance_selected(&mut trial.mesh, &walls, &mut trial.layers, 5, &mask).unwrap();
    assert_eq!(trial.layers.handoff.unwrap().below_target, 1316);
    let hops = distances(&base.mesh, &trial.mesh);
    let mesh = if reference { &base } else { &trial };
    let region = &session.case.setup.regions.get(0).unwrap().name;
    let mut solver = FvSolver::new(&session.case.setup, region, mesh.mesh.clone()).unwrap();
    let cond = conditioning::reciprocal(&solver.flow.m, &solver.flow.p);
    let defaults = solver.flow.settings;
    let linear = solver.flow.linear;
    println!(
        "mode={mode} moved_points={} touched_cells={} alpha={} passes={} rel_tol={}",
        moves.moves,
        hops.iter().filter(|&&v| v == 0).count(),
        defaults.alpha_p,
        defaults.non_orth_correctors + 1,
        linear.pressure.rel_tol
    );
    for col in profile::examine(&mesh.mesh, &walls, &mesh.layers).unwrap() {
        if let Some(&(_, c)) = TARGETS.iter().find(|x| x.0 == col.wall) {
            println!(
                "wall={} cell={c} hops={} core={} core_hops={} ratio={} conditioning={}",
                col.wall, hops[c], col.core, hops[col.core], col.ratio, cond[c]
            );
        }
    }
    let mut history = report("pressure-steps.csv").unwrap();
    let mut trace = report("pressure-outer.csv").unwrap();
    let mut passes = report("pressure-passes.csv").unwrap();
    writeln!(
        history,
        "step,outer,converged,p,continuity,cfl,cd,linear_iterations,linear_failures,damped_updates"
    )
    .unwrap();
    writeln!(trace, "step,outer,p,l1,cosine,raw_cell,raw_max,raw_hops,scaled_cell,scaled_max,scaled_hops,touched_share,ring_share,watch_defect,watch_share,watch_diagonal,watch_dp,alpha_p").unwrap();
    writeln!(passes, "step,outer,pass,iterations,initial,final,converged").unwrap();
    for step in 1..=end {
        solver.begin_step(0.01 / U / if half { 2. } else { 1. }).unwrap();
        solver.flow.settings = defaults;
        solver.flow.linear = linear;
        // Vary exactly one control on the failing step. The next step
        // reverts to the original settings, including the same tolerance.
        if step == 21 {
            match mode.as_str() {
                "tight" => solver.flow.linear.pressure.rel_tol *= 0.1,
                "relax" => solver.flow.settings.alpha_p = 0.8,
                "single" => solver.flow.settings.non_orth_correctors = 0,
                "extra" => solver.flow.settings.non_orth_correctors += 1,
                _ => {}
            }
        }
        let mut previous = Vec::new();
        let mut cycle = Cycle::default();
        let mut damped_updates = 0;
        let (mut work, mut failures) = (0, 0);
        let mut converged = false;
        for outer in 1..=200 {
            let damp = guarded && outer < 200 && cycle.take();
            if guarded {
                solver.flow.settings.alpha_p = if damp { 0.8 } else { defaults.alpha_p };
                damped_updates += usize::from(damp);
            }
            let before = solver.flow.p.cells[WATCH];
            solver.flow.request_cell_defects();
            let it = solver.outer_iter(&[]).unwrap();
            let flow = &solver.flow;
            let d = flow.cell_defects().unwrap();
            let p = d.pressure_solves[0].initial_residual;
            assert!(p.is_finite());
            for (k, info) in d.pressure_solves.iter().enumerate() {
                work += info.iterations;
                failures += usize::from(!info.converged);
                if step >= 18 {
                    writeln!(
                        passes,
                        "{step},{outer},{k},{},{},{},{}",
                        info.iterations, info.initial_residual, info.final_residual, info.converged
                    )
                    .unwrap();
                }
            }
            let r = &d.pressure;
            let similarity = cosine(&previous, r);
            if guarded && !damp && !it.converged && p >= 1e-5 {
                cycle.observe(p, similarity);
            } else {
                cycle = Cycle::default();
            }
            if step >= 18 {
                let (mut l1, mut touched, mut ring) = (0., 0., 0.);
                let (mut raw, mut scaled) = ((0, 0.), (0, 0.));
                for (c, &e) in r.iter().enumerate() {
                    let v = e.abs();
                    let q = v / (U * mesh.mesh.cell_volumes()[c]);
                    assert!(q.is_finite());
                    l1 += v;
                    if hops[c] == 0 {
                        touched += v;
                    }
                    if hops[c] <= 1 {
                        ring += v;
                    }
                    if v > raw.1 {
                        raw = (c, v);
                    }
                    if q > scaled.1 {
                        scaled = (c, q);
                    }
                }
                let denom = l1.max(f64::MIN_POSITIVE);
                writeln!(
                    trace,
                    "{step},{outer},{p},{l1},{},{},{},{},{},{},{},{},{},{},{},{},{},{}",
                    similarity,
                    raw.0,
                    raw.1,
                    hops[raw.0],
                    scaled.0,
                    scaled.1,
                    hops[scaled.0],
                    touched / denom,
                    ring / denom,
                    r[WATCH],
                    r[WATCH].abs() / denom,
                    d.pressure_diagonal[WATCH],
                    flow.p.cells[WATCH] - before,
                    flow.settings.alpha_p
                )
                .unwrap();
            }
            previous.clone_from(r);
            // The one-off damping step cannot itself terminate the solve.
            converged = it.converged && !damp;
            if converged {
                break;
            }
        }
        let info = solver.end_step().unwrap();
        let value = |name: &str| info.residuals.iter().find(|r| r.field == name).unwrap().value;
        let cd = solver.flow.force(&[WALL])[0] / (0.5 * U * U * std::f64::consts::PI * 0.25);
        writeln!(
            history,
            "{step},{},{converged},{},{},{},{cd},{work},{failures},{damped_updates}",
            info.outer_iters,
            value("p"),
            value("continuity"),
            info.cfl_flow.unwrap()
        )
        .unwrap();
        history.flush().unwrap();
        trace.flush().unwrap();
        passes.flush().unwrap();
    }
}
