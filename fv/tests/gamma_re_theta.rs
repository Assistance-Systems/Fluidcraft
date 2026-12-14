// SPDX-License-Identifier: AGPL-3.0-or-later
//! k-ω SST with the γ-Re_θ transition model of Langtry & Menter (2009) on the ERCOFTAC T3A
//! and T3B flat plates (Roach & Brierley 1992), on small meshes that run in seconds: the
//! boundary layer starts laminar, turns turbulent near where the experiment does, and earlier
//! at the higher free-stream turbulence of T3B. The free stream is set at an inlet a little
//! ahead of the leading edge (a symmetry plane between) and decays on its way, as in the AIAA
//! transition workshop's set-up of the cases. The full validation is in
//! validation/fv-t3a-gamma-retheta and validation/fv-t3b-gamma-retheta.
//!
//! `T3_MESH=nx,ny` changes the mesh (columns along the plate, rows), `T3_ITERATIONS=n` the
//! iterations, `T3_PRINT=1` prints C_f along the plate.

mod common;

use common::graded;
use fluidcraft_fv::simple::{FlowBc, Settings, Simple};
use fluidcraft_fv::turbulence::{Inflow, Model, WallTreatment};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::hex_faces;
use fluidcraft_mesh::build::{build, PatchSpec};
use fluidcraft_mesh::{PatchKind, PolyMesh};

/// A plate case: free stream `u` (m/s), viscosity `nu`, inlet turbulence intensity `tu` and
/// eddy-viscosity ratio `ratio`, the inlet `x_in` ahead of the leading edge, plate `length`.
#[derive(Clone, Copy, Debug)]
struct Plate {
    name: &'static str,
    u: f64,
    nu: f64,
    tu: f64,
    ratio: f64,
    x_in: f64,
    length: f64,
}

/// T3A as in the AIAA transition workshop (Langtry & Menter 2009): 5.4 m/s, 3.5 % and
/// ν_t/ν = 11.9 at an inlet 0.04 m ahead of the plate (3.3 % at the leading edge in the
/// experiment), as the γ model's T3A test.
const T3A: Plate = Plate {
    name: "T3A",
    u: 5.4,
    nu: 1.5e-5,
    tu: 0.035,
    ratio: 11.9,
    x_in: 0.04,
    length: 1.2,
};

/// T3B: 9.4 m/s, 6.5 % and ν_t/ν = 100 at an inlet 0.04 m ahead of the plate, which decays to
/// about the measured intensity along the plate (6 % at the leading edge, 3.7 % at 0.5 m).
const T3B: Plate = Plate {
    name: "T3B",
    u: 9.4,
    nu: 1.5e-5,
    tu: 0.065,
    ratio: 100.0,
    x_in: 0.04,
    length: 0.6,
};

/// The plate with `nx` columns along it from 2 mm at the leading edge, 8 ahead of it, and `ny`
/// rows up to 0.3 m from 20 µm (y+ below 1 on the turbulent part).
fn mesh(p: &Plate, nx: usize, ny: usize) -> PolyMesh {
    let ys = graded(ny, 0.3, 2e-5);
    let up = graded(8, p.x_in, 2e-3);
    let along = graded(nx, p.length, 2e-3);
    let mut xs: Vec<f64> = up.iter().rev().map(|v| -v).collect();
    xs.extend(along.iter().skip(1));
    let nxt = xs.len() - 1;
    let pid = |i: usize, j: usize, k: usize| i + (nxt + 1) * (j + (ny + 1) * k);
    let mut pts = vec![];
    for z in [0.0, 0.01] {
        for y in &ys {
            for x in &xs {
                pts.push([*x, *y, z]);
            }
        }
    }
    let mut cells = vec![];
    for j in 0..ny {
        for i in 0..nxt {
            let c = [
                pid(i, j, 0),
                pid(i + 1, j, 0),
                pid(i + 1, j + 1, 0),
                pid(i, j + 1, 0),
                pid(i, j, 1),
                pid(i + 1, j, 1),
                pid(i + 1, j + 1, 1),
                pid(i, j + 1, 1),
            ];
            cells.push(hex_faces(&c));
        }
    }
    let specs = vec![
        PatchSpec::new("inlet", PatchKind::Patch),
        PatchSpec::new("outlet", PatchKind::Patch),
        PatchSpec::new("plate", PatchKind::Wall),
        PatchSpec::new("ahead", PatchKind::Symmetry),
        PatchSpec::new("top", PatchKind::Symmetry),
        PatchSpec::new("frontAndBack", PatchKind::Empty),
    ];
    let (x0, x1) = (xs[0], xs[nxt]);
    build(pts, &cells, &specs, |_, q| {
        let all = |f: &dyn Fn(&[f64; 3]) -> bool| q.iter().all(f);
        if all(&|v| v[2].abs() < 1e-12) || all(&|v| (v[2] - 0.01).abs() < 1e-12) {
            5
        } else if all(&|v| (v[0] - x0).abs() < 1e-12) {
            0
        } else if all(&|v| (v[0] - x1).abs() < 1e-12) {
            1
        } else if all(&|v| v[1].abs() < 1e-14) {
            if q.iter().map(|v| v[0]).sum::<f64>() > 0.0 {
                2
            } else {
                3
            }
        } else {
            4
        }
    })
    .unwrap()
}

/// Run the plate with `model` for at most `iterations` (`T3_MESH` and `T3_ITERATIONS` override
/// the mesh and the iterations).
fn solve(p: &Plate, model: Model, nx: usize, ny: usize, iterations: usize) -> Simple {
    let env: Vec<usize> = std::env::var("T3_MESH")
        .ok()
        .map(|v| v.split(',').filter_map(|x| x.trim().parse().ok()).collect())
        .unwrap_or_default();
    let (nx, ny) = if env.len() == 2 {
        (env[0], env[1])
    } else {
        (nx, ny)
    };
    let iterations = std::env::var("T3_ITERATIONS")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(iterations);
    let u = p.u;
    let bcs = [
        ("inlet", FlowBc::inlet(move |_| [u, 0.0, 0.0])),
        ("outlet", FlowBc::Outlet(0.0)),
        ("plate", FlowBc::Wall([0.0; 3])),
    ];
    let settings = Settings {
        nu: p.nu,
        alpha_u: 0.7,
        alpha_p: 0.3,
        ..Default::default()
    };
    let mut s = Simple::new(FvMesh::new(mesh(p, nx, ny)), &bcs, settings).unwrap();
    s.set_velocity(|_| [u, 0.0, 0.0]);
    let inflow = Inflow::from_intensity(u, p.tu, p.ratio, p.nu);
    s.enable_turbulence(model, WallTreatment::LowYPlus, inflow, &[])
        .unwrap();
    // T3_LOG=n prints the residuals every n iterations
    let every: usize = std::env::var("T3_LOG")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(0);
    let (it, r) = s.solve(1e-7, iterations, |i, r| {
        if every > 0 && i % every == 0 {
            println!(
                "{i}: u {:.1e} p {:.1e} k {:.1e} ω {:.1e}",
                r.u[0], r.p, r.turbulence[0], r.turbulence[1]
            );
        }
    });
    println!(
        "{} {} on {nx} × {ny}: {it} iterations, u {:.1e} p {:.1e} k {:.1e} ω {:.1e}",
        p.name,
        model.label(),
        r.u[0],
        r.p,
        r.turbulence[0],
        r.turbulence[1]
    );
    s
}

/// (Re_x, C_f) of the plate's wall faces past Re_x = 2e4 (clear of the leading edge).
fn cf_by_re(s: &Simple, p: &Plate) -> Vec<(f64, f64)> {
    let faces = s.face_forces(&["plate"]);
    let plate = s.m.mesh.patch("plate").unwrap();
    let sf = s.m.mesh.face_areas();
    let q = 0.5 * p.u * p.u;
    let mut v: Vec<(f64, f64)> = faces
        .iter()
        .enumerate()
        .map(|(i, (c, f))| {
            let cf = f[0] / fluidcraft_mesh::geom::norm(sf[plate.start + i]) / q;
            (p.u * c[0] / p.nu, cf)
        })
        .filter(|q| q.0 > 2e4)
        .collect();
    v.sort_by(|a, b| a.0.total_cmp(&b.0));
    v
}

/// Blasius: C_f = 0.664 / √Re_x.
fn blasius(re_x: f64) -> f64 {
    0.664 / re_x.sqrt()
}

/// Turbulent flat plate from the leading edge: C_f = 0.0592 Re_x^(−1/5) (Schlichting).
fn turbulent(re_x: f64) -> f64 {
    0.0592 * re_x.powf(-0.2)
}

/// Where transition starts and ends: the start at the least C_f, the end where C_f then first
/// reaches 90 % of the turbulent law; NaN for both when C_f never rises 10 % above its least
/// value (the boundary layer stays laminar). The same definition as the γ model's T3 tests
/// (fv/tests/transition.rs) and the measured values below.
fn transition(cf: &[(f64, f64)]) -> (f64, f64) {
    let end = cf.iter().find(|q| q.1 > 0.9 * turbulent(q.0)).map(|q| q.0);
    let laminar = cf.iter().filter(|q| end.is_none_or(|e| q.0 <= e));
    let Some(&(start, min)) = laminar.min_by(|a, b| a.1.total_cmp(&b.1)) else {
        return (f64::NAN, f64::NAN);
    };
    if !cf.iter().any(|q| q.0 > start && q.1 > 1.1 * min) {
        return (f64::NAN, f64::NAN);
    }
    (start, end.unwrap_or(f64::NAN))
}

/// The measured transition (ERCOFTAC case 020) as cited in reference.csv of
/// validation/fv-t3a-gamma-retheta and fv-t3b-gamma-retheta, found there as [`transition`] finds
/// it in a run: (Re_x of the station with the least C_f, Re_x of the first station after it at
/// 90 % of the turbulent law).
fn measured_transition(case: &str) -> (f64, f64) {
    let text = match case {
        "T3A" => include_str!("../../validation/fv-t3a-gamma-retheta/reference.csv"),
        _ => include_str!("../../validation/fv-t3b-gamma-retheta/reference.csv"),
    };
    let value = |metric: &str| {
        text.lines()
            .map(|l| l.split(',').map(str::trim).collect::<Vec<_>>())
            .find(|c| c.len() > 2 && c[0] == case && c[1] == metric)
            .unwrap_or_else(|| panic!("reference.csv has no {metric} for {case}"))[2]
            .parse()
            .unwrap()
    };
    (value("transition_start_re_x"), value("transition_end_re_x"))
}

/// With `T3_PROFILE=x1,x2,…` (m), print the boundary layer across the plate at each x: y, u/U,
/// γ, γ_eff, R̃e_θt, ν_t/ν and R_T = k/(νω), every other cell up to 3 Blasius thicknesses.
fn profiles(s: &Simple, p: &Plate) {
    let Ok(list) = std::env::var("T3_PROFILE") else {
        return;
    };
    let t = s.turbulence.as_ref().unwrap();
    let lm = t.sst().and_then(|m| m.re_theta.as_ref()).unwrap();
    let cc = s.m.mesh.cell_centres();
    let (k, w, nut) = (t.k().unwrap(), t.omega().unwrap(), t.nut());
    for x in list.split(',').filter_map(|v| v.trim().parse::<f64>().ok()) {
        let near = (0..cc.len())
            .min_by(|&a, &b| (cc[a][0] - x).abs().total_cmp(&(cc[b][0] - x).abs()))
            .unwrap();
        let mut col: Vec<usize> = (0..cc.len())
            .filter(|&c| (cc[c][0] - cc[near][0]).abs() < 1e-9)
            .collect();
        col.sort_by(|&a, &b| cc[a][1].total_cmp(&cc[b][1]));
        let re = p.u * cc[near][0] / p.nu;
        let delta = 5.0 * cc[near][0] / re.sqrt();
        println!(
            "{} at x {:.3} (Re_x {re:.3e}), Blasius δ {:.2} mm",
            p.name,
            cc[near][0],
            1e3 * delta
        );
        println!("      y mm     u/U      γ  γ_eff   Re_θt     νt/ν      R_T");
        for (i, &c) in col.iter().enumerate() {
            let y = cc[c][1];
            if y > 3.0 * delta {
                break;
            }
            if i % 2 != 0 {
                continue;
            }
            println!(
                "{:9.4} {:7.4} {:6.3} {:6.3} {:7.1} {:8.3} {:8.3}",
                1e3 * y,
                s.u[0].cells[c] / p.u,
                lm.gamma.cells[c],
                lm.gamma_eff[c],
                lm.re_theta.cells[c],
                nut[c] / p.nu,
                k[c] / (p.nu * w[c])
            );
        }
    }
}

/// Run `p` and return where its boundary layer turns turbulent, printing C_f along the plate
/// against Blasius and the turbulent law with `T3_PRINT`.
fn run(p: &Plate, nx: usize, ny: usize, iterations: usize) -> (f64, f64, Vec<(f64, f64)>) {
    let s = solve(p, Model::KOmegaSstGammaReTheta, nx, ny, iterations);
    let cf = cf_by_re(&s, p);
    if std::env::var("T3_PRINT").is_ok() {
        for (re, c) in &cf {
            println!(
                "{} Re_x {re:9.3e}  C_f {c:.5}  Blasius {:.5}  turbulent {:.5}",
                p.name,
                blasius(*re),
                turbulent(*re)
            );
        }
    }
    let t = s.turbulence.as_ref().unwrap();
    assert!(t.nut().iter().all(|v| v.is_finite() && *v >= 0.0));
    profiles(&s, p);
    let (start, end) = transition(&cf);
    let (m_start, m_end) = measured_transition(p.name);
    println!(
        "{}: transition from Re_x {start:.3e} to {end:.3e}; measured {m_start:.3e} to {m_end:.3e}",
        p.name
    );
    (start, end, cf)
}

/// The first Re_x past which C_f reaches 90 % of the turbulent law (NaN if it never does).
fn turbulent_from(cf: &[(f64, f64)]) -> f64 {
    cf.iter()
        .find(|q| q.1 > 0.9 * turbulent(q.0))
        .map_or(f64::NAN, |q| q.0)
}

/// T3A, 3 % free-stream turbulence at the leading edge: bypass transition between Re_x of about
/// 1.35e5 (least C_f) and 2.7e5 (turbulent) in the experiment. On the small mesh the run turns
/// turbulent within 20 % of both (measured: −1 % and +7 %), lies 10–20 % above Blasius before
/// (free-stream turbulence raises the laminar friction; the experiment is 3–9 % above it) and
/// within 10 % of the turbulent law after (measured: −5 %).
#[test]
fn t3a_turns_turbulent_near_the_measured_onset() {
    let p = T3A;
    let (start, end, cf) = run(&p, 30, 30, 400);
    let (m_start, m_end) = measured_transition("T3A");
    assert!(
        start.is_finite() && end.is_finite(),
        "no transition: {start} {end}"
    );
    assert!(
        (start / m_start - 1.0).abs() < 0.2,
        "start {start:.3e}, measured {m_start:.3e}"
    );
    assert!(
        (end / m_end - 1.0).abs() < 0.2,
        "end {end:.3e}, measured {m_end:.3e}"
    );
    for (re, c) in cf {
        if re < 0.75 * m_start {
            let d = c / blasius(re) - 1.0;
            assert!(
                d > 0.0 && d < 0.25,
                "laminar at Re_x {re:.3e}: C_f {c:.5}, {:+.1} % on Blasius",
                100.0 * d
            );
        }
        if re > 1.2 * m_end {
            let d = c / turbulent(re) - 1.0;
            assert!(
                d.abs() < 0.1,
                "turbulent at Re_x {re:.3e}: C_f {c:.5}, {:+.1} % on the law",
                100.0 * d
            );
        }
    }
}

/// T3B, 6 % free-stream turbulence at the leading edge: transition between Re_x of about 6e4
/// (least C_f) and 1.25e5 (turbulent) in the experiment, ahead of where T3A's starts. The run
/// turns turbulent from the leading edge on (the model's onset, Re_θc of about 95, lies near
/// Re_x = 2e4 at this intensity, and the outer part of the young boundary layer carries the
/// free stream's eddy viscosity), not at once: C_f near Re_x = 2e4 is well below the turbulent
/// law (measured: 76 % of it), and reaches 90 % of it within 35 % of where the experiment does
/// (measured: −18 %) and before T3A's transition starts.
#[test]
fn t3b_turns_turbulent_ahead_of_t3a() {
    let p = T3B;
    let (_, _, cf) = run(&p, 24, 24, 400);
    let (_, m_end) = measured_transition("T3B");
    let (a_start, _) = measured_transition("T3A");
    let (re0, c0) = cf[0];
    assert!(
        c0 < 0.85 * turbulent(re0),
        "turbulent at the leading edge: C_f {c0:.5} at Re_x {re0:.3e}"
    );
    let end = turbulent_from(&cf);
    println!("T3B: 90 % of the turbulent law from Re_x {end:.3e}, measured {m_end:.3e}");
    assert!(
        (end / m_end - 1.0).abs() < 0.35,
        "turbulent from {end:.3e}, measured {m_end:.3e}"
    );
    assert!(
        end < a_start,
        "T3B turbulent from {end:.3e}, after T3A's start {a_start:.3e}"
    );
    for (re, c) in cf {
        if re > 1.3 * m_end {
            let d = c / turbulent(re) - 1.0;
            assert!(
                d.abs() < 0.1,
                "turbulent at Re_x {re:.3e}: C_f {c:.5}, {:+.1} % on the law",
                100.0 * d
            );
        }
    }
}
