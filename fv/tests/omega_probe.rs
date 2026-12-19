//! THROWAWAY probe (not committed): k-omega SST on TMR's flat plate with the mesh set from the
//! environment, c_f at x = 0.97 and the profile of the column nearest to it.
//!
//! OMEGA_ROWS (80), OMEGA_YPLUS (1.0), OMEGA_NX (60), OMEGA_IT (4000), OMEGA_OUT (csv path).

mod common;

use common::*;
use fluidcraft_fv::turbulence::{Model, WallTreatment};

fn env_f(name: &str, default: f64) -> f64 {
    std::env::var(name).ok().and_then(|v| v.parse().ok()).unwrap_or(default)
}

#[test]
#[ignore]
fn probe_plate() {
    let rows = env_f("OMEGA_ROWS", 80.0) as usize;
    let yp = env_f("OMEGA_YPLUS", 1.0);
    let nx = env_f("OMEGA_NX", 60.0) as usize;
    let it = env_f("OMEGA_IT", 4000.0) as usize;
    let t0 = std::time::Instant::now();
    let s = solve_plate(tmr_mesh(16, nx, rows, yp), Model::KOmegaSst, WallTreatment::LowYPlus, tmr_freestream(), it);
    let cf = cf_097(&s);
    println!("PROBE rows {rows} nx {nx} y+ {yp}: C_f {cf:.6} ({:+.2} % against TMR) in {:.0} s", percent(cf, CF_TMR_SST_097), t0.elapsed().as_secs_f64());
    if let Ok(path) = std::env::var("OMEGA_OUT") {
        let t = s.turbulence.as_ref().unwrap();
        let centres = s.m.mesh.cell_centres();
        // the column nearest to x = 0.97
        let mut best = f64::MAX;
        let mut xc = 0.0;
        for c in centres {
            if (c[0] - X_097).abs() < best && c[1] < 1e-3 {
                best = (c[0] - X_097).abs();
                xc = c[0];
            }
        }
        let utau = (0.5 * cf).sqrt();
        let k = t.k().unwrap();
        let w = t.omega().unwrap();
        let nut = t.nut();
        let mut rows_out: Vec<(f64, f64, f64, f64, f64, f64)> = vec![];
        for (c, p) in centres.iter().enumerate() {
            if (p[0] - xc).abs() < 1e-12 {
                let y = t.y[c];
                rows_out.push((
                    y * utau / NU,
                    s.u[0].cells[c] / utau,
                    k[c] / (utau * utau),
                    w[c] * NU / (utau * utau),
                    nut[c] / NU,
                    y,
                ));
            }
        }
        rows_out.sort_by(|a, b| a.0.total_cmp(&b.0));
        let mut text = String::from("yplus,uplus,kplus,omegaplus,nut_over_nu,y\n");
        for r in rows_out.iter().take(60) {
            text += &format!("{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e}\n", r.0, r.1, r.2, r.3, r.4, r.5);
        }
        std::fs::write(&path, text).unwrap();
    }
}
