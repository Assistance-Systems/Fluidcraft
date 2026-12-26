// SPDX-License-Identifier: AGPL-3.0-or-later
//! The wind tunnel with and without grid refinement: sphere of diameter 1, Re = 100.
//! cargo run --release --example tunnel_refine_check -- [cells_across] [flow_throughs] [levels]
//! Env: DYN=vorticity|gradient (boxes follow the flow), THR (threshold), WAKE (start wake), TRACE,
//! DOUBLE (double precision), CUMULANT (that collision).
use fluidcraft::geometry::TriMesh;
use fluidcraft::refine::Criterion;
use fluidcraft::solver::Collision;
use fluidcraft::stl;
use fluidcraft::tunnel::{RefineMode, RefineOpts, TunnelCase, TunnelOpts};
use std::time::Instant;

fn main() {
    let arg = |i: usize, d: f64| std::env::args().nth(i).and_then(|v| v.parse().ok()).unwrap_or(d);
    let (cells, ft, max_levels) = (arg(1, 16.0) as usize, arg(2, 1.5), arg(3, 2.0) as usize);
    let tris = stl::icosphere([0.0; 3], 0.5, 4);
    let first = arg(4, 0.0) as usize;
    for levels in first..=max_levels {
        let refine = levels > 0;
        let env = |k: &str| std::env::var(k).ok();
        let mut refinement = RefineOpts { mode: if refine { RefineMode::Fixed } else { RefineMode::Off }, levels, ..Default::default() };
        if let Some(w) = env("WAKE").and_then(|v| v.parse().ok()) {
            refinement.wake = w;
        }
        if let Some(d) = env("DYN") {
            refinement.dynamic = true;
            refinement.criterion = if d == "gradient" { Criterion::VelocityGradient } else { Criterion::Vorticity };
            if let Some(t) = env("THR").and_then(|v| v.parse().ok()) {
                refinement.threshold = t;
            }
        }
        let precision = if env("DOUBLE").is_some() { fluidcraft::case::Precision::Double } else { fluidcraft::case::Precision::Single };
        let collision = if env("CUMULANT").is_some() { Collision::Cumulant } else { Collision::Trt };
        let o = TunnelOpts { cells, speed: 1.0, nu: 0.01, flow_throughs: ft, refinement, precision, collision, ..Default::default() };
        let t = Instant::now();
        let mut c = TunnelCase::new(TriMesh::new(tris.clone()), &o, false).unwrap();
        println!("{}", c.summary());
        let mut cds = vec![];
        let mut shown = 0;
        while !c.done() {
            let s = c.advance(50);
            if std::env::var("TRACE").is_ok() {
                println!("  step {} C_D {:.4}", s.step, s.cd);
            }
            cds.push(s.cd);
            for line in c.regrid_lines(shown) {
                println!("  {line}");
            }
            shown = c.regrids.len();
        }
        let tail = &cds[cds.len() * 4 / 5..];
        let cd = tail.iter().sum::<f64>() / tail.len() as f64;
        println!("{}", c.summary());
        if std::env::var("BOXES").is_ok() {
            for (l, lv) in c.sim.levels_cached().levels.iter().enumerate() {
                let (lo, hi) = fluidcraft::refine::grid_bounds(&lv.solver.grid);
                println!("  level {l}: {:?} .. {:?}", lo.map(|v| (v * 100.0).round() / 100.0), hi.map(|v| (v * 100.0).round() / 100.0));
            }
        }
        println!("=> {} C_D = {cd:.4}, {:.1} s\n", if refine { "refined" } else { "uniform" }, t.elapsed().as_secs_f64());
    }
}
