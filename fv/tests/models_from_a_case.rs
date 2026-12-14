// SPDX-License-Identifier: AGPL-3.0-or-later
//! The γ-Re_θ transition model (Langtry & Menter 2009) and the elliptic-blending k-ε model
//! (Billard & Laurence 2012) through the solver contract, from a case, on a tiny channel with
//! walls: the case's names (`k_omega_sst_gamma_re_theta`, `elliptic_blending_k_epsilon`) build
//! the models, the runs stay finite and show the models' own fields, and the elliptic-blending
//! model runs resolved to the wall whatever wall treatment the physics asks for.

use fluidcraft_case::setup::Setup;
use fluidcraft_case::solver::{step_coupled, Solver};
use fluidcraft_case::FieldSource;
use fluidcraft_fv::solver::FvSolver;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::PatchKind;
use serde_json::{json, Value};

/// A channel 2 × 0.5 × 0.5 m of 10 × 6 × 4 cells: inflow at x = 0, walls at y = 0 and 0.5,
/// symmetry planes at z = 0 and 0.5.
fn mesh() -> fluidcraft_mesh::PolyMesh {
    BlockMesh::new([10, 6, 4], [0.0; 3], [2.0, 0.5, 0.5])
        .side(0, "inlet", PatchKind::Patch)
        .side(1, "outlet", PatchKind::Patch)
        .side(2, "walls", PatchKind::Wall)
        .side(3, "walls", PatchKind::Wall)
        .side(4, "sides", PatchKind::Symmetry)
        .side(5, "sides", PatchKind::Symmetry)
        .build()
        .unwrap()
}

/// The channel's steady setup with `turbulence`; `extra` is merged into the physics.
fn setup(turbulence: &str, extra: Value) -> Setup {
    let mut physics = json!({"name": "Flow", "phases": {"type": "single", "material": "Air"}, "time": "steady",
                             "turbulence": turbulence, "gravity": null,
                             "initial": {"type": "uniform", "velocity": [1.0, 0.0, 0.0]}});
    if let Value::Object(e) = extra {
        for (k, v) in e {
            physics[k] = v;
        }
    }
    serde_json::from_value(json!({
        "materials": [{"name": "Air", "density": 1.2, "viscosity": 1.8e-5}],
        "physics": [physics],
        "regions": [{"name": "Channel", "physics": "Flow",
                     "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": [
                        {"name": "Inflow", "surfaces": ["inlet"], "type": "inlet", "speed": 1.0, "direction": [1.0, 0.0, 0.0]},
                        {"name": "Outflow", "surfaces": ["outlet"], "type": "outlet", "pressure": 0.0},
                        {"name": "Walls", "surfaces": ["walls"], "type": "wall"},
                        {"name": "Sides", "surfaces": ["sides"], "type": "symmetry"}]}]
    }))
    .unwrap()
}

/// `n` steady iterations of the channel with `turbulence` (and `extra` in the physics).
fn steady(turbulence: &str, extra: Value, n: usize) -> FvSolver {
    let mut s = FvSolver::new(&setup(turbulence, extra), "Channel", mesh()).unwrap();
    for _ in 0..n {
        step_coupled(&mut s, &mut [], 1.0, 1, 0.0).unwrap();
    }
    s
}

/// FNV-1a over the bits of every cell value, face flux and boundary value of the flow and of
/// the eddy viscosity.
fn fingerprint(s: &FvSolver) -> u64 {
    let f = &s.flow;
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    let mut eat = |v: &[f64]| {
        for x in v {
            for b in x.to_bits().to_le_bytes() {
                h ^= b as u64;
                h = h.wrapping_mul(0x0000_0100_0000_01b3);
            }
        }
    };
    for c in &f.u {
        eat(&c.cells);
        eat(&c.boundary);
    }
    eat(&f.p.cells);
    eat(&f.p.boundary);
    eat(&f.flux);
    if let Some(t) = &f.turbulence {
        eat(t.nut());
    }
    h
}

/// Velocity, pressure and eddy viscosity finite, the eddy viscosity non-negative and somewhere
/// positive; the fields `names` among the run's fields, each finite.
fn check(s: &FvSolver, what: &str, names: &[&str]) {
    for u in &s.flow.u {
        assert!(
            u.cells.iter().all(|v| v.is_finite()),
            "{what}: velocity"
        );
    }
    assert!(
        s.flow.p.cells.iter().all(|v| v.is_finite()),
        "{what}: pressure"
    );
    let nut = s.flow.turbulence.as_ref().unwrap().nut();
    assert!(
        nut.iter().all(|v| v.is_finite() && *v >= 0.0),
        "{what}: eddy viscosity"
    );
    assert!(nut.iter().any(|v| *v > 0.0), "{what}: no eddy viscosity");
    let have: Vec<String> = s.names(0).into_iter().map(|f| f.name).collect();
    for n in names {
        assert!(have.iter().any(|x| x == n), "{what}: {n} in {have:?}");
        let v = s.cell_values(0, n).unwrap();
        assert!(v.iter().all(|v| v.is_finite()), "{what}: {n}");
    }
}

#[test]
fn the_elliptic_blending_model_runs_from_a_case() {
    let s = steady("elliptic_blending_k_epsilon", json!({}), 15);
    assert!(s.name().contains("Elliptic-blending k-ε"), "{}", s.name());
    check(
        &s,
        "elliptic blending",
        &[
            "Turbulent kinetic energy",
            "Turbulent dissipation rate",
            "Turbulent viscosity ratio",
            "Reduced wall-normal stress",
            "Elliptic blending factor",
        ],
    );
    let phi = s.cell_values(0, "Reduced wall-normal stress").unwrap();
    assert!(phi.iter().all(|v| (0.0..=2.0).contains(v)), "φ");
    let alpha = s.cell_values(0, "Elliptic blending factor").unwrap();
    assert!(alpha.iter().all(|v| (0.0..=1.0).contains(v)), "α");
    let eps = s.cell_values(0, "Turbulent dissipation rate").unwrap();
    assert!(eps.iter().all(|v| *v > 0.0), "ε");
    // resolved to the wall whatever the physics asks for: wall functions run as low y+
    for wt in ["low_y_plus", "wall_functions"] {
        let other = steady(
            "elliptic_blending_k_epsilon",
            json!({"wall_treatment": wt}),
            15,
        );
        assert_eq!(fingerprint(&s), fingerprint(&other), "{wt}");
    }
}

#[test]
fn the_gamma_re_theta_model_runs_from_a_case() {
    let s = steady(
        "k_omega_sst_gamma_re_theta",
        json!({"wall_treatment": "low_y_plus"}),
        15,
    );
    assert!(s.name().contains("γ-Re_θ"), "{}", s.name());
    check(
        &s,
        "γ-Re_θ",
        &[
            "Turbulent kinetic energy",
            "Turbulent viscosity ratio",
            "Intermittency",
            "Transition onset Reynolds number",
            "Effective intermittency",
        ],
    );
    let gamma = s.cell_values(0, "Intermittency").unwrap();
    assert!(gamma.iter().all(|v| (0.0..=1.0).contains(v)), "γ");
    let re_theta = s
        .cell_values(0, "Transition onset Reynolds number")
        .unwrap();
    assert!(re_theta.iter().all(|v| *v >= 20.0), "Re_θt");
    // not the plain SST run
    let sst = steady("k_omega_sst", json!({"wall_treatment": "low_y_plus"}), 15);
    assert_ne!(fingerprint(&s), fingerprint(&sst));
}
