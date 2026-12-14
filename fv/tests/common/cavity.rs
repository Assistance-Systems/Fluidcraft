// SPDX-License-Identifier: AGPL-3.0-or-later
//! The differentially heated square cavity of de Vahl Davis (1983): air (Pr = 0.71) in a
//! closed square box, the left wall hot, the right wall cold, top and bottom adiabatic,
//! gravity downwards, Rayleigh number 10³ to 10⁶. Run without dimensions: L = 1, ΔT = 1,
//! g β = 1, so ν = √(Pr/Ra) and α = ν/Pr; velocities are reported in units of α/L, as the
//! benchmark gives them.

use fluidcraft_fv::grad;
use fluidcraft_fv::scalar::{Buoyancy, BuoyancyTerm, ScalarBc, ScalarSpec};
use fluidcraft_fv::simple::{FlowBc, Settings, Simple};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::{BlockMesh, CellShape};
use fluidcraft_mesh::PatchKind;

/// de Vahl Davis (1983) benchmark solution (Int. J. Numer. Meth. Fluids 3, 249–264, Table
/// "benchmark solution"): mean Nusselt number of the hot wall, the largest horizontal velocity
/// on the vertical mid-plane and the largest vertical velocity on the horizontal mid-plane
/// (units of α/L), and where they occur.
pub struct Benchmark {
    pub ra: f64,
    pub nu_mean: f64,
    pub u_max: f64,
    pub y_u_max: f64,
    pub v_max: f64,
    pub x_v_max: f64,
    /// Largest and smallest local Nusselt number on the hot wall.
    pub nu_max: f64,
    pub nu_min: f64,
}

pub const DE_VAHL_DAVIS: [Benchmark; 4] = [
    Benchmark {
        ra: 1e3,
        nu_mean: 1.118,
        u_max: 3.649,
        y_u_max: 0.813,
        v_max: 3.697,
        x_v_max: 0.178,
        nu_max: 1.505,
        nu_min: 0.692,
    },
    Benchmark {
        ra: 1e4,
        nu_mean: 2.243,
        u_max: 16.178,
        y_u_max: 0.823,
        v_max: 19.617,
        x_v_max: 0.119,
        nu_max: 3.528,
        nu_min: 0.586,
    },
    Benchmark {
        ra: 1e5,
        nu_mean: 4.519,
        u_max: 34.73,
        y_u_max: 0.855,
        v_max: 68.59,
        x_v_max: 0.066,
        nu_max: 7.717,
        nu_min: 0.729,
    },
    Benchmark {
        ra: 1e6,
        nu_mean: 8.800,
        u_max: 64.63,
        y_u_max: 0.850,
        v_max: 219.36,
        x_v_max: 0.0379,
        nu_max: 17.925,
        nu_min: 0.989,
    },
];

pub struct CavityResult {
    pub ra: f64,
    pub n: usize,
    pub iterations: usize,
    pub nu_mean: f64,
    pub nu_max: f64,
    pub nu_min: f64,
    pub u_max: f64,
    pub y_u_max: f64,
    pub v_max: f64,
    pub x_v_max: f64,
    /// Mean Nusselt number of the cold wall (equal to the hot wall's once converged).
    pub nu_cold: f64,
}

pub const PR: f64 = 0.71;

/// Cluster points towards both ends of [0, 1] with a tanh stretching of strength `s`
/// (0 = uniform).
pub fn stretch(x: f64, s: f64) -> f64 {
    if s <= 0.0 {
        return x;
    }
    0.5 * (1.0 + (s * (2.0 * x - 1.0)).tanh() / s.tanh())
}

/// Solve the cavity at Rayleigh number `ra` on an `n` × `n` mesh of `shape` cells, uniform
/// for Ra ≤ 10⁴ and clustered towards the walls above.
pub fn cavity(ra: f64, n: usize, shape: CellShape) -> CavityResult {
    cavity_stretched(ra, n, shape, if ra > 2e4 { 1.2 } else { 0.0 })
}

pub fn cavity_stretched(ra: f64, n: usize, shape: CellShape, s: f64) -> CavityResult {
    let mut mesh = BlockMesh::new_2d(n, n, [0.0, 0.0], [1.0, 1.0], 0.1)
        .shape(shape)
        .side(0, "hot", PatchKind::Wall)
        .side(1, "cold", PatchKind::Wall)
        .side(2, "adiabatic", PatchKind::Wall)
        .side(3, "adiabatic", PatchKind::Wall)
        .build()
        .unwrap();
    let pts = mesh
        .points()
        .iter()
        .map(|p| [stretch(p[0], s), stretch(p[1], s), p[2]])
        .collect();
    mesh.set_points(pts);
    let nu = (PR / ra).sqrt();
    let alpha = nu / PR;
    let walls = [
        ("hot", FlowBc::Wall([0.0; 3])),
        ("cold", FlowBc::Wall([0.0; 3])),
        ("adiabatic", FlowBc::Wall([0.0; 3])),
    ];
    let mut sim = Simple::new(
        FvMesh::new(mesh),
        &walls,
        Settings {
            nu,
            alpha_u: 0.7,
            ..Default::default()
        },
    )
    .unwrap();
    let t = sim
        .add_scalar(
            ScalarSpec::temperature(nu, PR, 0.5)
                .bc("hot", ScalarBc::Value(1.0))
                .bc("cold", ScalarBc::Value(0.0))
                .bc("adiabatic", ScalarBc::Flux(0.0)),
        )
        .unwrap();
    sim.set_buoyancy(Buoyancy {
        gravity: [0.0, -1.0, 0.0],
        terms: vec![BuoyancyTerm {
            scalar: t,
            beta: 1.0,
            reference: 0.5,
        }],
    })
    .unwrap();
    sim.scalar_relax = 0.9;
    let (iterations, r) = sim.solve(1e-7, 6000, |_, _| {});
    assert!(iterations < 6000, "Ra {ra:e}, n {n}: did not converge: {r:?}");
    measure(&sim, ra, n, iterations, alpha)
}

fn measure(sim: &Simple, ra: f64, n: usize, iterations: usize, alpha: f64) -> CavityResult {
    let m = &sim.m;
    let sf = m.mesh.face_areas();
    let fc = m.mesh.face_centres();
    let wall_nu = |patch: &str| -> Vec<(f64, f64, f64)> {
        sim.scalar_wall_flux(0, &[patch])
            .into_iter()
            .map(|(f, q)| (fc[f][1], q / alpha, fluidcraft_mesh::geom::norm(sf[f])))
            .collect()
    };
    let hot = wall_nu("hot");
    let area: f64 = hot.iter().map(|h| h.2).sum();
    let nu_mean = hot.iter().map(|h| h.1 * h.2).sum::<f64>() / area;
    let nu_max = hot.iter().map(|h| h.1).fold(f64::MIN, f64::max);
    let nu_min = hot.iter().map(|h| h.1).fold(f64::MAX, f64::min);
    let cold = wall_nu("cold");
    let nu_cold = -cold.iter().map(|h| h.1 * h.2).sum::<f64>() / cold.iter().map(|h| h.2).sum::<f64>();
    let cc = m.mesh.cell_centres();
    let gu = grad::least_squares(m, &sim.u[0]);
    let gv = grad::least_squares(m, &sim.u[1]);
    // value of a velocity component at a point, from the nearest cell and its gradient
    let at = |i: usize, x: [f64; 2]| -> f64 {
        let c = (0..m.n_cells())
            .min_by(|&a, &b| {
                let d = |c: usize| (cc[c][0] - x[0]).powi(2) + (cc[c][1] - x[1]).powi(2);
                d(a).total_cmp(&d(b))
            })
            .unwrap();
        let g = if i == 0 { &gu } else { &gv };
        sim.u[i].cells[c] + g[c][0] * (x[0] - cc[c][0]) + g[c][1] * (x[1] - cc[c][1])
    };
    let samples = 1000;
    let (mut u_max, mut y_u_max) = (f64::MIN, 0.0);
    let (mut v_max, mut x_v_max) = (f64::MIN, 0.0);
    for k in 0..=samples {
        let s = k as f64 / samples as f64;
        let u = at(0, [0.5, s]) / alpha;
        if u > u_max {
            (u_max, y_u_max) = (u, s);
        }
        let v = at(1, [s, 0.5]) / alpha;
        if v > v_max {
            (v_max, x_v_max) = (v, s);
        }
    }
    CavityResult {
        ra,
        n,
        iterations,
        nu_mean,
        nu_max,
        nu_min,
        u_max,
        y_u_max,
        v_max,
        x_v_max,
        nu_cold,
    }
}
