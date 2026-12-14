//! DFG benchmark 2D-2 (Schäfer & Turek 1996): periodic vortex shedding behind a cylinder at
//! Re = 100 with the transient solver (BDF2, SIMPLEC outer iterations in every step), on the
//! coarse checked-in mesh (`scripts/dfg_mesh.py 0.01`: 2 808 quadrilaterals, 31 cells round the
//! cylinder). Finer meshes run with `cargo run --release -p fluidcraft-fv --example dfg2d2`; see
//! VALIDATION.md. Run with `cargo test --release -p fluidcraft-fv --test dfg -- --ignored`.

use fluidcraft_fv::ops::TimeScheme;
use fluidcraft_fv::simple::{FlowBc, Settings, Simple};
use fluidcraft_fv::FvMesh;

/// Schäfer & Turek (1996), Table 4, with the FEATFLOW finest-level values
/// (`validation/fv-cylinder-2d2/reference.csv`).
const CD_MAX: f64 = 3.2200;
const CL_MAX: f64 = 0.9859;
const STROUHAL: f64 = 0.30188;

#[test]
#[ignore = "800 time steps: run with --release -- --ignored"]
fn dfg_2d2_vortex_shedding_on_the_coarse_mesh() {
    let path = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/data/dfg_h010.msh");
    let thickness = 0.01;
    let mesh = fluidcraft_mesh::gmsh::read(&data_path(path), thickness).unwrap();
    let (um, h, d) = (1.5, 0.41, 0.1);
    let bcs = [
        ("inlet", FlowBc::inlet(move |x| [4.0 * um * x[1] * (h - x[1]) / (h * h), 0.0, 0.0])),
        ("outlet", FlowBc::Outlet(0.0)),
        ("walls", FlowBc::Wall([0.0; 3])),
        ("cylinder", FlowBc::Wall([0.0; 3])),
    ];
    let settings = Settings { nu: 1e-3, alpha_u: 0.9, alpha_p: 1.0, ..Default::default() };
    let mut s = Simple::new(FvMesh::new(mesh), &bcs, settings).unwrap();
    // from rest to t = 8 s, as the finer meshes in VALIDATION.md: the shedding has settled
    // after about 4 s
    let (dt, t_end) = (0.01, 8.0);
    s.start_transient(dt, TimeScheme::Bdf2);
    let ubar = 2.0 * um / 3.0;
    let k = 2.0 / (ubar * ubar * d * thickness);
    let mut hist: Vec<(f64, f64, f64)> = Vec::new();
    for _ in 0..(t_end / dt).round() as usize {
        let r = s.step(20, 1e-5);
        let f = s.force(&["cylinder"]);
        hist.push((r.time, k * f[0], k * f[1]));
    }
    // the last third of the run: the peaks, and the period from the upward zero crossings of
    // the lift (interpolated in time)
    let tail: Vec<&(f64, f64, f64)> = hist.iter().filter(|h| h.0 > t_end * 2.0 / 3.0).collect();
    let cd_max = tail.iter().map(|h| h.1).fold(f64::MIN, f64::max);
    let cl_max = tail.iter().map(|h| h.2).fold(f64::MIN, f64::max);
    let ups: Vec<f64> = tail.windows(2).filter(|w| w[0].2 < 0.0 && w[1].2 >= 0.0).map(|w| w[0].0 + (w[1].0 - w[0].0) * (-w[0].2) / (w[1].2 - w[0].2)).collect();
    assert!(ups.len() >= 5, "no settled shedding: {} upward lift crossings in the last third", ups.len());
    let period = (ups[ups.len() - 1] - ups[0]) / (ups.len() - 1) as f64;
    let st = d / (ubar * period);
    let err = |v: f64, r: f64| 100.0 * (v / r - 1.0);
    println!(
        "DFG 2D-2 coarse: max C_D {cd_max:.4} ({:+.2} %), max C_L {cl_max:.4} ({:+.2} %), St {st:.4} ({:+.2} %), {} periods",
        err(cd_max, CD_MAX),
        err(cl_max, CL_MAX),
        err(st, STROUHAL),
        ups.len() - 1
    );
    // D/10 at the cylinder and about 33 steps a period (measured 2026-12-03: max C_D +0.03 %,
    // max C_L −3.5 %, St −2.3 %); the finer meshes bring the lift and the Strouhal number up
    // towards the reference (VALIDATION.md)
    assert!(err(cd_max, CD_MAX).abs() < 1.0, "max C_D {cd_max}");
    assert!(err(cl_max, CL_MAX).abs() < 5.0, "max C_L {cl_max}");
    assert!(err(st, STROUHAL).abs() < 3.0, "Strouhal {st}");
}

/// A data file of the repository, or the file of the same name in the working folder when the
/// repository is not there (the test run from the Windows package's reference cases).
fn data_path(in_repo: &str) -> std::path::PathBuf {
    let p = std::path::PathBuf::from(in_repo);
    if p.exists() {
        return p;
    }
    p.file_name().map(std::path::PathBuf::from).unwrap_or(p)
}
