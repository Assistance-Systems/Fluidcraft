//! DFG benchmark 2D-2 (Schäfer & Turek 1996): periodic vortex shedding behind a cylinder at
//! Re = 100, with the transient (PIMPLE) solver. Mesh from `scripts/dfg_mesh.py`.
//!     cargo run --release -p fluidcraft-fv --example dfg2d2 -- dfg.msh [dt] [t_end] [forces.csv]
//! Prints max C_D, max C_L and the Strouhal number over the last third of the run.

use fluidcraft_fv::ops::TimeScheme;
use fluidcraft_fv::simple::{FlowBc, Settings, Simple};
use fluidcraft_fv::{FvMesh, V3};
use std::io::Write;
use std::time::Instant;

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let path = args.get(1).expect("usage: dfg2d2 <mesh.msh> [dt] [t_end] [forces.csv]");
    let dt: f64 = args.get(2).map_or(0.005, |s| s.parse().unwrap());
    let t_end: f64 = args.get(3).map_or(8.0, |s| s.parse().unwrap());
    let thickness = 0.01;
    let mesh = fluidcraft_mesh::gmsh::read(std::path::Path::new(path), thickness).expect("mesh");
    let (um, h, d, nu) = (1.5, 0.41, 0.1, 1e-3);
    let bcs = [
        (
            "inlet",
            FlowBc::inlet(move |x: V3| [4.0 * um * x[1] * (h - x[1]) / (h * h), 0.0, 0.0]),
        ),
        ("outlet", FlowBc::Outlet(0.0)),
        ("walls", FlowBc::Wall([0.0; 3])),
        ("cylinder", FlowBc::Wall([0.0; 3])),
    ];
    let q = fluidcraft_mesh::quality::check(&mesh);
    if q.n_severely_non_orthogonal > 0 || q.n_negative_volumes > 0 {
        println!(
            "warning: the mesh has {} faces more than 70° off orthogonal (worst {:.0}°) and {} cells of zero or negative volume: make it again (another size h) for a clean run",
            q.n_severely_non_orthogonal, q.max_non_orthogonality, q.n_negative_volumes
        );
    }
    let m = FvMesh::new(mesh);
    println!("{} cells, dt {dt}, until t = {t_end}", m.n_cells());
    let settings = Settings {
        nu,
        alpha_u: 0.9,
        alpha_p: 1.0,
        ..Default::default()
    };
    let mut s = Simple::new(m, &bcs, settings).unwrap();
    s.start_transient(dt, TimeScheme::Bdf2);
    let ubar = 2.0 * um / 3.0;
    let k = 2.0 / (ubar * ubar * d * thickness);
    let mut hist: Vec<(f64, f64, f64)> = Vec::new();
    let clock = Instant::now();
    let steps = (t_end / dt).round() as usize;
    let mut outer_total = 0;
    for n in 1..=steps {
        let r = s.step(20, 1e-5);
        outer_total += r.outer_iterations;
        let f = s.force(&["cylinder"]);
        hist.push((r.time, k * f[0], k * f[1]));
        if n % 100 == 0 || std::env::var_os("EVERY").is_some() {
            eprintln!(
                "t {:.3}: C_D {:.4} C_L {:+.4}, {} outer, Co {:.2}, residuals {:.1e} -> {:.1e}",
                r.time,
                k * f[0],
                k * f[1],
                r.outer_iterations,
                r.courant,
                r.first.p,
                r.last.p
            );
        }
    }
    let secs = clock.elapsed().as_secs_f64();
    if let Some(out) = args.get(4) {
        let mut w = std::fs::File::create(out).unwrap();
        writeln!(w, "t,cd,cl").unwrap();
        for (t, cd, cl) in &hist {
            writeln!(w, "{t},{cd},{cl}").unwrap();
        }
    }
    let tail: Vec<&(f64, f64, f64)> = hist.iter().filter(|h| h.0 > t_end * 2.0 / 3.0).collect();
    let cd_max = tail.iter().map(|h| h.1).fold(f64::MIN, f64::max);
    let cl_max = tail.iter().map(|h| h.2).fold(f64::MIN, f64::max);
    // Period from upward zero crossings of C_L (linear interpolation in time).
    let mut ups = Vec::new();
    for w in tail.windows(2) {
        if w[0].2 < 0.0 && w[1].2 >= 0.0 {
            ups.push(w[0].0 + (w[1].0 - w[0].0) * (-w[0].2) / (w[1].2 - w[0].2));
        }
    }
    let st = if ups.len() >= 2 {
        let period = (ups[ups.len() - 1] - ups[0]) / (ups.len() - 1) as f64;
        d / (ubar * period)
    } else {
        f64::NAN
    };
    println!("{steps} steps, {outer_total} outer iterations, {secs:.0} s");
    println!("max C_D {cd_max:.4} (Schäfer & Turek 3.22-3.24)");
    println!("max C_L {cl_max:.4} (0.99-1.01)");
    println!(
        "St      {st:.4} (0.295-0.305), from {} periods",
        ups.len().saturating_sub(1)
    );
}
