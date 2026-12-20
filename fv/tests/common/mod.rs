// SPDX-License-Identifier: AGPL-3.0-or-later
//! Shared set-up of the turbulence tests: the NASA Turbulence Modeling Resource (TMR)
//! zero-pressure-gradient flat plate at Re = 5 million per unit length, run incompressible
//! (U = 1, ν = 2e-7), its meshes and the skin friction. Each model's test file uses
//! [`solve_plate`] with its own model, wall treatment and TMR free stream.
#![allow(dead_code)]

pub mod backstep;
pub mod cavity;

use fluidcraft_fv::simple::{FlowBc, Settings, Simple};
use fluidcraft_fv::turbulence::{Inflow, Model, WallTreatment};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::{hex_faces, BlockMesh};
use fluidcraft_mesh::build::{build, PatchSpec};
use fluidcraft_mesh::{PatchKind, PolyMesh};

/// TMR incompressible SST at x = 0.97 on the finest grid (FUN3D, 545 × 385; SC/Tetra gives
/// 0.0027212 and GHOST 0.0027109 on the same grid).
pub const CF_TMR_SST_097: f64 = 2.717_360_621e-3;
pub const NU: f64 = 2e-7;
/// Where TMR reports C_f.
pub const X_097: f64 = 0.970084;

/// TMR's free stream at M = 0.2 for the k-ω models: k = 9e-9 a², ω = 1e-6 a²/ν with
/// a = U / 0.2 (ν_t/ν = 0.009).
pub fn tmr_freestream() -> Inflow {
    let a2 = (1.0 / 0.2f64).powi(2);
    Inflow { k: 9e-9 * a2, omega: 1e-6 * a2 / NU }
}

/// Skin friction at `x` (interpolated between the plate's wall faces).
pub fn cf_at(s: &Simple, x: f64) -> f64 {
    let faces = s.face_forces(&["plate"]);
    let plate = s.m.mesh.patch("plate").unwrap();
    let sf = s.m.mesh.face_areas();
    let mut v: Vec<(f64, f64)> = faces
        .iter()
        .enumerate()
        .map(|(i, (c, f))| (c[0], f[0] / fluidcraft_mesh::geom::norm(sf[plate.start + i]) / 0.5))
        .collect();
    v.sort_by(|a, b| a.0.total_cmp(&b.0));
    let k = v.iter().position(|p| p.0 > x).unwrap();
    let (a, b) = (v[k - 1], v[k]);
    a.1 + (b.1 - a.1) * (x - a.0) / (b.0 - a.0)
}

/// Skin friction at x = 0.97.
pub fn cf_097(s: &Simple) -> f64 {
    cf_at(s, X_097)
}

/// Relative difference in percent.
pub fn percent(v: f64, reference: f64) -> f64 {
    100.0 * (v / reference - 1.0)
}

/// Solve the plate with `model`, `treatment` and the free stream `inflow` until converged
/// (at most `iterations`), and check that the boundary layer turned turbulent.
pub fn solve_plate(mesh: PolyMesh, model: Model, treatment: WallTreatment, inflow: Inflow, iterations: usize) -> Simple {
    let u = 1.0;
    let bcs = [
        ("inlet", FlowBc::inlet(move |_| [u, 0.0, 0.0])),
        ("outlet", FlowBc::Outlet(0.0)),
        ("plate", FlowBc::Wall([0.0; 3])),
    ];
    let mut s = Simple::new(
        FvMesh::new(mesh),
        &bcs,
        Settings {
            nu: NU,
            alpha_u: 0.7,
            alpha_p: 0.3,
            ..Default::default()
        },
    )
    .unwrap();
    s.set_velocity(|_| [u, 0.0, 0.0]);
    s.enable_turbulence(model, treatment, inflow, &[]).unwrap();
    let (it, r) = s.solve(1e-7, iterations, |_, _| {});
    println!("{} {treatment:?}: {it} iterations, {r:?}", model.label());
    assert!(r.u[0] < 1e-6 && r.p < 1e-5, "not converged: {r:?}");
    let t = s.turbulence.as_ref().unwrap();
    assert!(t.nut().iter().all(|v| v.is_finite() && *v >= 0.0));
    assert!(
        t.nut().iter().cloned().fold(0.0, f64::max) / NU > 100.0,
        "the boundary layer is turbulent"
    );
    s
}

/// k-ω SST with a resolved sublayer and TMR's free stream.
pub fn solve(mesh: PolyMesh, iterations: usize) -> Simple {
    solve_plate(mesh, Model::KOmegaSst, WallTreatment::LowYPlus, tmr_freestream(), iterations)
}

/// The plate from the inlet: `nx` × `ny` on 2 × 1, graded to y+ ≈ 1 at x = 1 for 60 × 80.
pub fn block_plate(nx: usize, ny: usize) -> PolyMesh {
    BlockMesh::new_2d(nx, ny, [0.0, 0.0], [2.0, 1.0], 0.01)
        .grading([10.0, 1.0e4, 1.0])
        .side(0, "inlet", PatchKind::Patch)
        .side(1, "outlet", PatchKind::Patch)
        .side(2, "plate", PatchKind::Wall)
        .side(3, "top", PatchKind::Symmetry)
        .build()
        .unwrap()
}

/// `n` cell sizes growing geometrically from `first` to cover `len`; the points from 0.
pub fn graded(n: usize, len: f64, first: f64) -> Vec<f64> {
    let total = |q: f64| first * (q.powi(n as i32) - 1.0) / (q - 1.0);
    let (mut lo, mut hi) = (1.0 + 1e-12, 2.0f64);
    while total(hi) < len {
        hi *= 2.0;
    }
    for _ in 0..200 {
        let q = 0.5 * (lo + hi);
        if total(q) < len {
            lo = q
        } else {
            hi = q
        }
    }
    let q = 0.5 * (lo + hi);
    let mut x = vec![0.0];
    let mut s = first;
    for _ in 0..n {
        x.push(x.last().unwrap() + s);
        s *= q;
    }
    let scale = len / x.last().unwrap();
    x.iter().map(|v| v * scale).collect()
}

/// TMR's layout: 1/3 of symmetry plane ahead of the plate (`nx_up` columns), the plate from 0
/// to 2 (`nx` columns), top at 1 (`ny` rows), first cell centre at `y_plus` near x = 1.
pub fn tmr_mesh(nx_up: usize, nx: usize, ny: usize, y_plus: f64) -> PolyMesh {
    tmr_mesh_scaled(nx_up, nx, ny, y_plus, 1.0)
}

/// [`tmr_mesh`] with every length `scale` times TMR's: the same mesh for a flow in SI units (the
/// gas's plates, where `scale` is the length at which the Reynolds number is 5 million).
pub fn tmr_mesh_scaled(nx_up: usize, nx: usize, ny: usize, y_plus: f64, scale: f64) -> PolyMesh {
    let ys = graded(ny, 1.0, 2.0 * y_plus * NU / 0.0369);
    let up = graded(nx_up, 1.0 / 3.0, 2e-3);
    let down = graded(nx, 2.0, 2e-3);
    let mut xs: Vec<f64> = up.iter().rev().map(|v| -v).collect();
    xs.extend(down.iter().skip(1));
    let nxt = xs.len() - 1;
    let pid = |i: usize, j: usize, k: usize| i + (nxt + 1) * (j + (ny + 1) * k);
    let mut pts = vec![];
    for z in [0.0, 0.01] {
        for y in &ys {
            for x in &xs {
                pts.push([*x * scale, *y * scale, z * scale]);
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
    let (x0, x1) = (xs[0] * scale, xs[nxt] * scale);
    build(pts, &cells, &specs, |_, p| {
        let all = |f: &dyn Fn(&[f64; 3]) -> bool| p.iter().all(f);
        if all(&|q| q[2].abs() < 1e-12) || all(&|q| (q[2] - 0.01 * scale).abs() < 1e-12) {
            5
        } else if all(&|q| (q[0] - x0).abs() < 1e-12) {
            0
        } else if all(&|q| (q[0] - x1).abs() < 1e-12) {
            1
        } else if all(&|q| q[1].abs() < 1e-14) {
            if p.iter().map(|q| q[0]).sum::<f64>() > 0.0 {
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
