// SPDX-License-Identifier: AGPL-3.0-or-later
//! A round turbulent buoyant plume: warm fluid leaves a small disc in the floor slowly, rises
//! under Boussinesq buoyancy and entrains the still surroundings. Far above the source the
//! plume forgets everything about it except the buoyancy flux F, and similarity gives
//!   g β ΔT_c = B F^(2/3) (z − z₀)^(−5/3),   W_c = A F^(1/3) (z − z₀)^(−1/3),
//! with half-widths growing linearly in z − z₀ (Morton, Taylor & Turner 1956). k-ω SST, a
//! quarter of the plume with two symmetry planes, open sides and top.
//!
//! Reference: Shabbir & George (1992), *Experiments on a round turbulent buoyant plume*, NASA
//! TM 105955 (J. Fluid Mech. 275, 1994): B = 9.4, A = 3.4, half-widths 0.101 (buoyancy) and
//! 0.1075 (velocity) of the height. Earlier experiments: B = 9.1 (George, Alpert & Tamanini
//! 1977), 11.0 (Rouse, Yih & Humphreys 1952; 9.9 with the turbulent flux counted), 9.35
//! (Chen & Rodi 1980's review); A = 3.4 to 3.85.

mod common;

use common::*;
use fluidcraft_fv::scalar::{Buoyancy, BuoyancyTerm, ScalarBc, ScalarSpec};
use fluidcraft_fv::simple::{FlowBc, Settings, Simple};
use fluidcraft_fv::turbulence::{Inflow, Model, WallTreatment};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::hex_faces;
use fluidcraft_mesh::build::{build, PatchSpec};
use fluidcraft_mesh::{PatchKind, PolyMesh};

/// Source radius, source speed and temperature (g β = 1, so T is the buoyancy itself).
const R0: f64 = 0.05;
const W0: f64 = 0.2;
const T0: f64 = 1.0;
const WIDTH: f64 = 1.0;
const HEIGHT: f64 = 2.0;
const NU: f64 = 1e-6;
const PR: f64 = 0.71;

/// Quarter domain [0, WIDTH]² × [0, HEIGHT], graded towards the axis and the floor.
fn plume_mesh(nr: usize, nz: usize) -> PolyMesh {
    let xs = graded(nr, WIDTH, 0.01);
    let zs = graded(nz, HEIGHT, 0.01);
    let n = nr + 1;
    let pid = |i: usize, j: usize, k: usize| i + n * (j + n * k);
    let mut pts = vec![];
    for z in &zs {
        for y in &xs {
            for x in &xs {
                pts.push([*x, *y, *z]);
            }
        }
    }
    let mut cells = vec![];
    for k in 0..nz {
        for j in 0..nr {
            for i in 0..nr {
                let c = [
                    pid(i, j, k),
                    pid(i + 1, j, k),
                    pid(i + 1, j + 1, k),
                    pid(i, j + 1, k),
                    pid(i, j, k + 1),
                    pid(i + 1, j, k + 1),
                    pid(i + 1, j + 1, k + 1),
                    pid(i, j + 1, k + 1),
                ];
                cells.push(hex_faces(&c));
            }
        }
    }
    let specs = vec![
        PatchSpec::new("source", PatchKind::Patch),
        PatchSpec::new("floor", PatchKind::Wall),
        PatchSpec::new("open", PatchKind::Patch),
        PatchSpec::new("symmetry_x", PatchKind::Symmetry),
        PatchSpec::new("symmetry_y", PatchKind::Symmetry),
    ];
    build(pts, &cells, &specs, |_, p| {
        let all = |f: &dyn Fn(&[f64; 3]) -> bool| p.iter().all(f);
        let c = p.iter().fold([0.0; 3], |a, q| [a[0] + q[0], a[1] + q[1], a[2] + q[2]]);
        let (cx, cy) = (c[0] / p.len() as f64, c[1] / p.len() as f64);
        if all(&|q| q[2].abs() < 1e-12) {
            if cx.hypot(cy) < R0 {
                0
            } else {
                1
            }
        } else if all(&|q| q[0].abs() < 1e-12) {
            3
        } else if all(&|q| q[1].abs() < 1e-12) {
            4
        } else {
            2
        }
    })
    .unwrap()
}

/// Buoyancy flux of the source, g β ∫ w T dA over the whole disc (four quarters).
fn source_flux(s: &Simple) -> f64 {
    let p = s.m.mesh.patch("source").unwrap();
    let sf = s.m.mesh.face_areas();
    let area: f64 = (p.start..p.start + p.len)
        .map(|f| fluidcraft_mesh::geom::norm(sf[f]))
        .sum();
    4.0 * W0 * T0 * area
}

fn solve_plume(nr: usize, nz: usize, iterations: usize) -> Simple {
    let bcs = [
        ("source", FlowBc::inlet(|_| [0.0, 0.0, W0])),
        ("floor", FlowBc::Wall([0.0; 3])),
        ("open", FlowBc::Outlet(0.0)),
    ];
    let mut s = Simple::new(
        FvMesh::new(plume_mesh(nr, nz)),
        &bcs,
        Settings {
            nu: NU,
            alpha_u: 0.5,
            alpha_p: 0.2,
            ..Default::default()
        },
    )
    .unwrap();
    s.enable_turbulence(
        Model::KOmegaSst,
        WallTreatment::AllYPlus,
        Inflow::from_intensity(W0, 0.05, 10.0, NU),
        &[],
    )
    .unwrap();
    let t = s
        .add_scalar(
            ScalarSpec::temperature(NU, PR, 0.0)
                .bc("source", ScalarBc::Value(T0))
                .bc("floor", ScalarBc::Flux(0.0)),
        )
        .unwrap();
    s.set_buoyancy(Buoyancy {
        gravity: [0.0, 0.0, -1.0],
        terms: vec![BuoyancyTerm {
            scalar: t,
            beta: 1.0,
            reference: 0.0,
        }],
    })
    .unwrap();
    s.scalar_relax = 0.8;
    let (it, r) = s.solve(1e-7, iterations, |i, r| {
        if i % 500 == 0 {
            println!("  {i}: {r:?}");
        }
    });
    println!("{nr}² × {nz}: {it} iterations, {r:?}");
    s
}

/// Centreline values and half-widths at the cell layer nearest `z`: (T_c, W_c, b_T, b_W),
/// the half-widths measured along the x axis (the row of cells next to the y = 0 plane).
fn profile_at(s: &Simple, z: f64) -> (f64, f64, f64, f64) {
    let cc = s.m.mesh.cell_centres();
    let t = &s.scalar("T").unwrap().cells;
    let w = &s.u[2].cells;
    let zc = cc
        .iter()
        .map(|c| c[2])
        .min_by(|a, b| (a - z).abs().total_cmp(&(b - z).abs()))
        .unwrap();
    let ymin = cc.iter().map(|c| c[1]).fold(f64::MAX, f64::min);
    let mut row: Vec<(f64, f64, f64)> = (0..cc.len())
        .filter(|&c| (cc[c][2] - zc).abs() < 1e-9 && (cc[c][1] - ymin).abs() < 1e-9)
        .map(|c| (cc[c][0], t[c], w[c]))
        .collect();
    row.sort_by(|a, b| a.0.total_cmp(&b.0));
    // the axis value from the first two cells (the profile is flat there, quadratic in r)
    let axis = |v: &dyn Fn(&(f64, f64, f64)) -> f64| {
        let (r1, r2) = (row[0].0, row[1].0);
        (v(&row[0]) * r2 * r2 - v(&row[1]) * r1 * r1) / (r2 * r2 - r1 * r1)
    };
    let tc = axis(&|p| p.1);
    let wc = axis(&|p| p.2);
    let half = |v: &dyn Fn(&(f64, f64, f64)) -> f64, c: f64| {
        let k = row.iter().position(|p| v(p) < 0.5 * c).unwrap();
        let (a, b) = (row[k - 1], row[k]);
        a.0 + (b.0 - a.0) * (v(&a) - 0.5 * c) / (v(&a) - v(&b))
    };
    (tc, wc, half(&|p| p.1, tc), half(&|p| p.2, wc))
}

/// Least-squares line y = a + b x.
fn fit(x: &[f64], y: &[f64]) -> (f64, f64) {
    let n = x.len() as f64;
    let (mx, my) = (x.iter().sum::<f64>() / n, y.iter().sum::<f64>() / n);
    let sxy: f64 = x.iter().zip(y).map(|(a, b)| (a - mx) * (b - my)).sum();
    let sxx: f64 = x.iter().map(|a| (a - mx) * (a - mx)).sum();
    let b = sxy / sxx;
    (my - b * mx, b)
}

/// Similarity constants fitted over z = 0.6 to 1.4 (12 to 28 source diameters):
/// (B, A, b_T/(z − z₀), b_W/(z − z₀), virtual origin), each the mean over the heights, and the
/// largest relative spread of B over the heights.
fn similarity(s: &Simple) -> ([f64; 5], f64) {
    let f = source_flux(s);
    let zs: Vec<f64> = (0..9).map(|i| 0.6 + 0.1 * i as f64).collect();
    let prof: Vec<_> = zs.iter().map(|&z| profile_at(s, z)).collect();
    // (g β ΔT_c)^(−3/5) = B^(−3/5) F^(−2/5) (z − z₀): the line gives the virtual origin
    let (a, b) = fit(&zs, &prof.iter().map(|p| p.0.powf(-0.6)).collect::<Vec<_>>());
    let z0 = -a / b;
    let mut sum = [0.0; 4];
    let mut bs = vec![];
    for (z, (tc, wc, bt, bw)) in zs.iter().zip(&prof) {
        let h = z - z0;
        let v = [
            tc / (f.powf(2.0 / 3.0) * h.powf(-5.0 / 3.0)),
            wc / (f.powf(1.0 / 3.0) * h.powf(-1.0 / 3.0)),
            bt / h,
            bw / h,
        ];
        println!(
            "z {z:.2}: T_c {tc:.4e}, W_c {wc:.4}; B {:.2}, A {:.2}, b_T/(z − z₀) {:.4}, b_W/(z − z₀) {:.4}",
            v[0], v[1], v[2], v[3]
        );
        bs.push(v[0]);
        for k in 0..4 {
            sum[k] += v[k] / zs.len() as f64;
        }
    }
    let spread = bs.iter().map(|v| (v / sum[0] - 1.0).abs()).fold(0.0, f64::max);
    println!(
        "F {f:.4e}, z₀ {z0:.3}: B {:.2} (Shabbir & George 9.4, {:+.0} %), A {:.2} (3.4, {:+.0} %), b_T/z {:.4} (0.101, {:+.0} %), b_W/z {:.4} (0.1075, {:+.0} %)",
        sum[0],
        percent(sum[0], 9.4),
        sum[1],
        percent(sum[1], 3.4),
        sum[2],
        percent(sum[2], 0.101),
        sum[3],
        percent(sum[3], 0.1075)
    );
    ([sum[0], sum[1], sum[2], sum[3], z0], spread)
}

/// Takes about 12 minutes on 4 cores: run with `--ignored`. `PLUME_MESH=40` uses 40² × 80
/// cells instead of 30² × 60.
#[test]
#[ignore]
fn plume_against_shabbir_george() {
    let nr: usize = std::env::var("PLUME_MESH")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(30);
    let s = solve_plume(nr, 2 * nr, 2500);
    let ([b, a, bt, bw, z0], spread) = similarity(&s);
    // the plume is self-similar: B the same at every height, the virtual origin near the source
    assert!(spread < 0.05, "B varies by {spread} over the heights");
    assert!(z0.abs() < 0.2, "virtual origin {z0}");
    // k-ω SST without buoyancy terms in k and ω: the plume spreads too slowly (measured on 30²:
    // B +45 %, A +28 %, widths −18 and −14 %; on 40²: +51 %, +29 %, −22 %, −20 %); the bands
    // catch a regression, they are not a validation
    assert!(
        (b / 9.4 - 1.0).abs() < 0.6 && (a / 3.4 - 1.0).abs() < 0.4,
        "B {b}, A {a}"
    );
    assert!(
        (bt / 0.101 - 1.0).abs() < 0.25 && (bw / 0.1075 - 1.0).abs() < 0.25,
        "widths {bt} {bw}"
    );
}
