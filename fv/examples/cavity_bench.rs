//! Lid-driven cavity speed benchmark: steady SIMPLEC on an n × n quadrilateral mesh (or an
//! n × n × n box) to a residual limit, timed.
//!     cargo run --release -p fluidcraft-fv --example cavity_bench -- [n] [re] [tol] [max_iter]
//! Environment: POOL=k runs in a pool of k threads (the main thread inside it); PSOLVER=dic|amg
//! forces the pressure solver; PASSES=k sets the extra pressure passes; DIM=3 takes the 3D box.
//! Prints iterations, wall time and time per iteration.

use fluidcraft_fv::simple::{FlowBc, Settings, Simple};
use fluidcraft_fv::solve::{self, SymSolver};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::PatchKind;
use std::time::Instant;

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let n: usize = a.get(1).map_or(64, |s| s.parse().unwrap());
    let re: f64 = a.get(2).map_or(1000.0, |s| s.parse().unwrap());
    let tol: f64 = a.get(3).map_or(1e-8, |s| s.parse().unwrap());
    let max_it: usize = a.get(4).map_or(5000, |s| s.parse().unwrap());
    let env = |k: &str| std::env::var(k).ok();
    let block = if env("DIM").as_deref() == Some("3") {
        BlockMesh::new([n, n, n], [0.0; 3], [1.0; 3]).side(4, "walls", PatchKind::Wall).side(5, "walls", PatchKind::Wall)
    } else {
        BlockMesh::new_2d(n, n, [0.0, 0.0], [1.0, 1.0], 0.1)
    };
    let mesh = block
        .side(0, "walls", PatchKind::Wall)
        .side(1, "walls", PatchKind::Wall)
        .side(2, "walls", PatchKind::Wall)
        .side(3, "lid", PatchKind::Wall)
        .build()
        .unwrap();
    let bcs = [("walls", FlowBc::Wall([0.0; 3])), ("lid", FlowBc::Wall([1.0, 0.0, 0.0]))];
    let mut settings = Settings { nu: 1.0 / re, alpha_u: 0.7, ..Default::default() };
    if let Some(k) = env("PASSES").and_then(|v| v.parse().ok()) {
        settings.non_orth_correctors = k;
    }
    let mut s = Simple::new(FvMesh::new(mesh), &bcs, settings).unwrap();
    let forced = match env("PSOLVER").as_deref() {
        Some("amg") => Some(SymSolver::Amg),
        Some("dic") => Some(SymSolver::Dic),
        _ => None,
    };
    let mut run = || {
        // the pressure solver is a setting of the thread that solves
        if let Some(f) = forced {
            solve::set_sym_solver(f);
        }
        if env("KCYCLE").is_some() {
            let mut a = solve::amg_settings();
            a.k_cycle = true;
            if env("KCYCLE").as_deref() == Some("v") { a.cycle = fluidcraft_fv::solve::Cycle::V; }
            solve::set_amg_settings(a);
        }
        println!("{} cells, threads {}", s.m.n_cells(), rayon::current_num_threads());
        let t = Instant::now();
        let (it, r) = s.solve(tol, max_it, |_, _| {});
        (it, r, t.elapsed().as_secs_f64())
    };
    let (it, r, secs) = match env("POOL").and_then(|v| v.parse::<usize>().ok()) {
        Some(k) => rayon::ThreadPoolBuilder::new().num_threads(k).build().unwrap().install(run),
        None => run(),
    };
    println!("p solves {} p its {}", solve::PSOLVES.load(std::sync::atomic::Ordering::Relaxed), solve::PIT.load(std::sync::atomic::Ordering::Relaxed));
    println!("{it} iterations, {secs:.2} s, {:.2} ms/iteration, {r:?}", 1e3 * secs / it.max(1) as f64);
}
