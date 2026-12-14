//! DFG benchmark 2D-1 (Schäfer & Turek 1996): steady flow past a cylinder at Re = 20.
//! Mesh from `scripts/dfg_mesh.py`. Prints C_D, C_L and Δp against the reference values.
//!     cargo run --release -p fluidcraft-fv --example dfg -- dfg.msh

use fluidcraft_fv::simple::{FlowBc, Settings, Simple};
use fluidcraft_fv::{grad, FvMesh, V3};
use std::time::Instant;

const CD_REF: f64 = 5.57953523384;
const CL_REF: f64 = 0.010618948146;
const DP_REF: f64 = 0.11752016697;

fn main() {
    let path = std::env::args().nth(1).expect("usage: dfg <mesh.msh>");
    let thickness = 0.01;
    let mesh = fluidcraft_mesh::gmsh::read(std::path::Path::new(&path), thickness).expect("mesh");
    let (um, h, d, nu) = (0.3, 0.41, 0.1, 1e-3);
    let bcs = [
        (
            "inlet",
            FlowBc::inlet(move |x: V3| [4.0 * um * x[1] * (h - x[1]) / (h * h), 0.0, 0.0]),
        ),
        ("outlet", FlowBc::Outlet(0.0)),
        ("walls", FlowBc::Wall([0.0; 3])),
        ("cylinder", FlowBc::Wall([0.0; 3])),
    ];
    let m = FvMesh::new(mesh);
    println!("{} cells", m.n_cells());
    let mut s = Simple::new(
        m,
        &bcs,
        Settings {
            nu,
            alpha_u: 0.8,
            ..Default::default()
        },
    )
    .unwrap();
    let t = Instant::now();
    let (it, r) = s.solve(1e-8, 5000, |it, r| {
        if it % 200 == 0 {
            eprintln!("{it}: {r:?}");
        }
    });
    let secs = t.elapsed().as_secs_f64();
    let f = s.force(&["cylinder"]);
    let ubar = 2.0 * um / 3.0;
    let k = 2.0 / (ubar * ubar * d * thickness);
    let (cd, cl) = (k * f[0], k * f[1]);
    let g = grad::least_squares(&s.m, &s.p);
    let cc = s.m.mesh.cell_centres();
    let probe = |x: V3| {
        let c = (0..s.m.n_cells())
            .min_by(|&a, &b| {
                let dd = |c: usize| (cc[c][0] - x[0]).powi(2) + (cc[c][1] - x[1]).powi(2);
                dd(a).total_cmp(&dd(b))
            })
            .unwrap();
        s.p.cells[c] + g[c][0] * (x[0] - cc[c][0]) + g[c][1] * (x[1] - cc[c][1])
    };
    let dp = probe([0.15, 0.2, 0.0]) - probe([0.25, 0.2, 0.0]);
    println!("{it} iterations in {secs:.1} s, residuals {r:?}");
    println!("C_D {cd:.4} (ref {CD_REF:.4}, {:+.2} %)", 100.0 * (cd / CD_REF - 1.0));
    println!("C_L {cl:.5} (ref {CL_REF:.5}, {:+.1} %)", 100.0 * (cl / CL_REF - 1.0));
    println!("dp  {dp:.5} (ref {DP_REF:.5}, {:+.2} %)", 100.0 * (dp / DP_REF - 1.0));
}
