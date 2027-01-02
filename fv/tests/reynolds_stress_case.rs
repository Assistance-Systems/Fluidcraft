// SPDX-License-Identifier: AGPL-3.0-or-later
//! The explicit algebraic Reynolds stress model (EARSM, Hellsten 2005) and the Reynolds stress
//! transport model (SSG/LRR-ω, Eisfeld, Rumsey & Togiti 2016) through the solver contract, on
//! the tiny walled channel of `turbulence_zoo_case.rs`:
//!
//! * runs of the models that were there before are unchanged, bit for bit: the fingerprints of
//!   the models added with the turbulence "zoo" (standard and RNG k-ε, SST-SAS, QCR on SST),
//!   taken on the integration tree a1bbd9e before these two models went in (the zoo's own test
//!   covers the older ones);
//! * both models build from the case by their names, run steady with every wall treatment and
//!   transient, stay finite and realizable, give their fields to scenes (k, ω and the six
//!   stresses) and a line to the run's report;
//! * in a straight square duct, where a linear eddy-viscosity model gives no secondary flow at
//!   all, both drive the corner vortices of Prandtl's second kind, into the corners along their
//!   bisectors, as the quadratic constitutive relation does in `turbulence_zoo_case.rs`.

mod golden;

use fluidcraft_case::scale_resolving::ScaleResolving;
use fluidcraft_case::setup::Setup;
use fluidcraft_case::solver::{step_coupled, Solver};
use fluidcraft_case::FieldSource;
use fluidcraft_fv::solver::FvSolver;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::PatchKind;
use serde_json::{json, Value};

/// A channel 2 × 0.5 × 0.5 m of 10 × 6 × 4 cells: inflow at x = 0, walls at y = 0 and 0.5,
/// symmetry planes at z = 0 and 0.5 (the zoo's channel).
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

/// The channel's setup with `turbulence` and `time`; `extra` is merged into the physics.
fn setup(turbulence: &str, time: &str, extra: Value) -> Setup {
    let mut physics = json!({"name": "Flow", "phases": {"type": "single", "material": "Air"}, "time": time,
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

fn solver(turbulence: &str, time: &str, extra: Value) -> FvSolver {
    FvSolver::new(&setup(turbulence, time, extra), "Channel", mesh()).unwrap()
}

/// A repeatable disturbance of the velocity, so that a transient run has eddies to resolve.
fn disturb(s: &mut FvSolver) {
    let cc = s.flow.m.mesh.cell_centres();
    for (c, x) in cc.iter().enumerate() {
        let (a, b) = (
            std::f64::consts::TAU * x[0],
            std::f64::consts::TAU * 2.0 * x[2],
        );
        s.flow.u[1].cells[c] += 0.2 * a.sin() * b.cos();
        s.flow.u[2].cells[c] += 0.2 * a.cos() * b.sin();
    }
}

/// `n` steady iterations.
fn steady(mut s: FvSolver, n: usize) -> FvSolver {
    for _ in 0..n {
        step_coupled(&mut s, &mut [], 1.0, 1, 0.0).unwrap();
    }
    s
}

/// `n` steps of `dt` (8 outer iterations each) from a disturbed start.
fn transient(mut s: FvSolver, n: usize, dt: f64) -> FvSolver {
    disturb(&mut s);
    for _ in 0..n {
        step_coupled(&mut s, &mut [], dt, 8, 0.0).unwrap();
    }
    s
}

/// FNV-1a over the bits of every cell value, face flux and boundary value of the flow and of
/// the eddy viscosity: any change in the last bit changes it.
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
        for v in t.model.fields() {
            eat(&v.cells);
        }
    }
    h
}

/// Fingerprints of the models the zoo added: standard and RNG k-ε (all y+ and, for the
/// standard model, Kato–Launder production), k-ω SST with QCR2000, and two transient steps of
/// SST-SAS.
fn zoo_fingerprints() -> Vec<u64> {
    let mut v = Vec::new();
    for (t, extra) in [
        ("standard_k_epsilon", json!({})),
        (
            "standard_k_epsilon",
            json!({"kato_launder": true, "wall_treatment": "wall_functions"}),
        ),
        ("rng_k_epsilon", json!({})),
        ("k_omega_sst", json!({"qcr": {"variant": "qcr2000"}})),
        ("spalart_allmaras", json!({"qcr": {"variant": "qcr2013"}})),
    ] {
        v.push(fingerprint(&steady(solver(t, "steady", extra), 12)));
    }
    let mut sr = ScaleResolving::default();
    sr.statistics_start.set(0.0);
    let extra = json!({ "scale_resolving": serde_json::to_value(&sr).unwrap() });
    v.push(fingerprint(&transient(
        solver("k_omega_sst_sas", "transient", extra),
        2,
        0.1,
    )));
    v
}

/// Taken on the integration tree (a1bbd9e) before the EARSM and the Reynolds stress model went
/// in, on the reference machine's floating point (see `golden/mod.rs`), except the fourth and the sixth (the
/// k-ω SST runs: with QCR2000 and the SAS model): SST takes the cell mean of its ω sources next to walls
/// since 2026-12-19, so those two were taken again then (they were 0xcaa0_1f43_393b_e1cf and
/// 0xab87_501c_f52e_c310); the other four kept their fingerprints. The first three, the standard and
/// the RNG k-ε model, were taken again on 2026-12-23, when their ε equation took the k just solved (they
/// were 0x1350_fa7a_9801_871a, 0xff2f_0f13_eecb_be82 and 0x3853_0d0c_0e78_3316), and when their eddy
/// viscosity got a bound where the strain is strong (0x8cd0_5d3b_7f81_a6af, 0x2b70_2211_e2fa_ab0e and
/// 0x49e7_8f7b_0a94_556f).
/// All six were taken again on 2026-12-25, when a symmetry plane and a slip wall got a speed of exactly
/// zero across them (they were 0xd3eb_38a0_7f36_3a4c, 0x629d_6ab8_23a5_9a38, 0x8ffd_d841_9f36_5a8c,
/// 0x7e0b_df51_3044_6aa6, 0x9fb4_976a_791c_d214 and 0x19b8_c0de_04e9_a8b1). In the five steady runs only
/// the speed across the channel moved by more than 2·10⁻⁵ of itself, and it was 10⁻⁵ m/s at most. The
/// SAS run had let 0.1 m/s through the planes.
/// All six were taken again on 2027-01-01 (they were 0x3e66_8da1_89b4_17f2, 0xffbd_8510_964a_2499,
/// 0x32b0_0d41_e180_8aaa, 0x8d5b_1536_232a_b608, 0xc66_45a6_3ca1_a187 and 0xdf30_44da_aaa2_eb4b), when
/// the pressure on a wall came to count what the fluid beside it does, a steady run came to be held
/// back by a time step of its own, the turbulent stress got its transposed half, and the scheme that
/// limits the velocity came to do so with one share for all of it. By how much is told in
/// `local_viscosity_unchanged.rs`, which has the same channel. QCR2013 on Spalart–Allmaras, the fifth,
/// pushed air across this straight channel at 0.052 m/s, and does so at 0.018 now.
const ZOO_BEFORE: [u64; 6] = [0x6c96_7e01_2ff6_13ad, 0xae0e_df5c_dde5_0788, 0x2510_a9ff_92e6_bbf0, 0xad97_6ba1_c2dd_dc36, 0x3bbc_f534_86eb_d3c9, 0xc9d6_a55b_3f67_1aa7];

#[test]
fn the_models_that_were_there_are_unchanged() {
    let f = zoo_fingerprints();
    println!("fingerprints {:#x?}", f);
    golden::check("the models that were there", f, ZOO_BEFORE.to_vec(), zoo_fingerprints);
}

fn finite(s: &FvSolver, what: &str) {
    for u in &s.flow.u {
        assert!(u.cells.iter().all(|v| v.is_finite()), "{what}: velocity");
    }
    assert!(
        s.flow.p.cells.iter().all(|v| v.is_finite()),
        "{what}: pressure"
    );
    let t = s.flow.turbulence.as_ref().unwrap();
    assert!(
        t.nut().iter().all(|v| v.is_finite() && *v >= 0.0),
        "{what}: eddy viscosity"
    );
    assert!(
        t.nut().iter().any(|v| *v > 0.0),
        "{what}: no eddy viscosity"
    );
    for f in t.model.fields() {
        assert!(f.cells.iter().all(|v| v.is_finite()), "{what}: {}", f.name);
    }
}

/// The six stresses of a run's scene fields in every cell, R[c][i][j].
fn stresses(s: &FvSolver) -> Vec<[[f64; 3]; 3]> {
    let names = ["xx", "yy", "zz", "xy", "xz", "yz"].map(|c| format!("Reynolds stress {c}"));
    let v: Vec<Vec<f64>> = names
        .iter()
        .map(|n| {
            s.cell_values(0, n)
                .unwrap_or_else(|| panic!("{n}"))
                .into_owned()
        })
        .collect();
    let pairs = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)];
    (0..v[0].len())
        .map(|c| {
            let mut r = [[0.0; 3]; 3];
            for (q, &(i, j)) in pairs.iter().enumerate() {
                r[i][j] = v[q][c];
                r[j][i] = v[q][c];
            }
            r
        })
        .collect()
}

#[test]
fn the_reynolds_stress_models_run_from_a_case() {
    for (t, label, vars) in [
        ("k_omega_earsm", "EARSM", &["k", "omega"][..]),
        (
            "ssg_lrr_rsm",
            "SSG/LRR-ω",
            &["Rxx", "Ryy", "Rzz", "Rxy", "Rxz", "Ryz", "omega"][..],
        ),
    ] {
        for wt in ["all_y_plus", "low_y_plus", "wall_functions"] {
            let s = steady(solver(t, "steady", json!({"wall_treatment": wt})), 15);
            let what = format!("{t} {wt}");
            assert!(s.name().contains(label), "{what}: {}", s.name());
            finite(&s, &what);
            let tm = &s.flow.turbulence.as_ref().unwrap().model;
            let names: Vec<&str> = tm
                .equation_residuals()
                .into_iter()
                .map(|(n, _)| n)
                .collect();
            assert_eq!(names, vars, "{what}");
            let fields: Vec<String> = s.names(0).into_iter().map(|f| f.name).collect();
            for n in [
                "Turbulent kinetic energy",
                "Specific dissipation rate",
                "Reynolds stress xx",
                "Reynolds stress xy",
                "Turbulent viscosity ratio",
            ] {
                assert!(fields.iter().any(|x| x == n), "{what}: {n} in {fields:?}");
            }
            // the stresses are realizable: positive normal stresses, shear stresses within
            // their bounds, and their trace is 2k
            let k = s.cell_values(0, "Turbulent kinetic energy").unwrap();
            for (c, r) in stresses(&s).iter().enumerate() {
                for i in 0..3 {
                    assert!(r[i][i] >= 0.0, "{what} cell {c}: {r:?}");
                    for j in 0..3 {
                        assert!(
                            r[i][j].abs() <= (r[i][i] * r[j][j]).sqrt() * (1.0 + 1e-9) + 1e-30,
                            "{what} cell {c}: {r:?}"
                        );
                    }
                }
                let tr = r[0][0] + r[1][1] + r[2][2];
                assert!(
                    (tr - 2.0 * k[c]).abs() <= 1e-9 * (1.0 + tr),
                    "{what} cell {c}: {tr} vs 2k {}",
                    2.0 * k[c]
                );
            }
            let lines = s.report_lines();
            assert!(
                lines
                    .iter()
                    .any(|l| l.contains(label) && l.contains("anisotropy")),
                "{what}: {lines:?}"
            );
        }
        // transient, a few steps
        let s = transient(solver(t, "transient", json!({})), 2, 0.05);
        finite(&s, &format!("{t} transient"));
    }
}

/// A square duct 1 m × 1 m in cross-section and 0.25 m long, 2 × 16 × 16 cells, its patches
/// named as the wind-tunnel domain's sides: the ends join in a periodic pair, the sides are
/// no-slip walls (the duct of `turbulence_zoo_case.rs`).
fn duct_mesh() -> fluidcraft_mesh::PolyMesh {
    BlockMesh::new([2, 16, 16], [0.0; 3], [0.25, 1.0, 1.0])
        .side(0, "domain/x-", PatchKind::Patch)
        .side(1, "domain/x+", PatchKind::Patch)
        .side(2, "domain/y-", PatchKind::Wall)
        .side(3, "domain/y+", PatchKind::Wall)
        .side(4, "domain/z-", PatchKind::Wall)
        .side(5, "domain/z+", PatchKind::Wall)
        .build()
        .unwrap()
}

/// Fully developed turbulent flow through the square duct at a bulk Reynolds number of 10⁴
/// (1 m/s, ν = 10⁻⁴ m²/s, held by the pair's mass-flow drive), steady, with `turbulence`.
fn duct(turbulence: fluidcraft_case::setup::Turbulence) -> FvSolver {
    use fluidcraft_case::periodic::{FlowDrive, PeriodicPair};
    use fluidcraft_case::setup::{
        material, templates::wind_tunnel, BoundaryKind, Initial, Material, SetupEdit, SetupKind,
        Time,
    };
    let fluid = Material {
        name: "Fluid".into(),
        density: 1.0,
        viscosity: 1e-4,
        provenance: fluidcraft_case::Provenance::User,
        ..material("Water").unwrap()
    };
    let mut s = wind_tunnel("none.stl".into(), 1.0, 1.0, fluid);
    let c = &mut s.physics.0[0];
    c.turbulence = turbulence;
    c.time = Time::Steady;
    c.initial = Initial::Uniform {
        velocity: [1.0, 0.0, 0.0],
    };
    for b in ["Inlet", "Outlet"] {
        s.apply(SetupEdit::Delete {
            kind: SetupKind::Boundary,
            name: b.into(),
            region: Some("Tunnel".into()),
        })
        .unwrap();
    }
    let sides = ["domain/y-", "domain/y+", "domain/z-", "domain/z+"]
        .map(String::from)
        .to_vec();
    s.apply(SetupEdit::SetBoundary {
        region: "Tunnel".into(),
        name: "Tunnel sides".into(),
        kind: Some(BoundaryKind::Wall { slip: false }),
        surfaces: Some(sides),
        damping: None,
    })
    .unwrap();
    let mut pair = PeriodicPair::translation("Duct", &["domain/x-"], &["domain/x+"]);
    pair.drive = Some(FlowDrive::MassFlow { mass_flow: 1.0 });
    s.apply(SetupEdit::AddPeriodic {
        region: "Tunnel".into(),
        pair,
    })
    .unwrap();
    let mut f = FvSolver::new(&s, "Tunnel", duct_mesh()).unwrap();
    // start turbulent: 5 % intensity, ν_t/ν = 100 (without an inlet the start is nearly laminar)
    let k = 1.5 * 0.05f64.powi(2);
    let t = f.flow.turbulence.as_mut().unwrap();
    for field in t.model.fields_mut() {
        let v = match field.name.as_str() {
            "k" => k,
            "Rxx" | "Ryy" | "Rzz" => 2.0 / 3.0 * k,
            "Rxy" | "Rxz" | "Ryz" => 0.0,
            _ => k / (100.0 * 1e-4),
        };
        field.cells.iter_mut().for_each(|x| *x = v);
    }
    f
}

/// The largest secondary (cross-section) speed √(v² + w²), and (v, w) in the cell nearest to
/// (y, z) = (0.16, 0.16), on the bisector of the corner at the origin.
fn secondary(s: &FvSolver) -> (f64, [f64; 2]) {
    let u = &s.flow.u;
    let cc = s.flow.m.mesh.cell_centres();
    let largest = (0..cc.len())
        .map(|c| u[1].cells[c].hypot(u[2].cells[c]))
        .fold(0.0, f64::max);
    let near = (0..cc.len())
        .min_by(|&a, &b| {
            let d = |c: usize| (cc[c][1] - 0.16).hypot(cc[c][2] - 0.16) + (cc[c][0] - 0.0625).abs();
            d(a).total_cmp(&d(b))
        })
        .unwrap();
    (largest, [u[1].cells[near], u[2].cells[near]])
}

/// The largest difference between v at (y, z) and w at the mirror image (z, y): the duct is
/// symmetric about its corner bisectors, and so must be the flow.
fn mirror_asymmetry(s: &FvSolver) -> f64 {
    let u = &s.flow.u;
    let cc = s.flow.m.mesh.cell_centres();
    let same = |a: f64, b: f64| (a - b).abs() < 1e-9;
    (0..cc.len())
        .map(|a| {
            let b = (0..cc.len())
                .find(|&b| same(cc[b][0], cc[a][0]) && same(cc[b][1], cc[a][2]) && same(cc[b][2], cc[a][1]))
                .unwrap();
            (u[1].cells[a] - u[2].cells[b]).abs()
        })
        .fold(0.0, f64::max)
}

/// Prandtl's secondary flow of the second kind: a linear eddy-viscosity model (k-ω SST) gives
/// none in a straight square duct; the EARSM's and the Reynolds stress model's normal stresses
/// differ, which drives the eight corner vortices that carry fluid from the core into the
/// corners along their bisectors (the direction of the DNS of Gavrilakis 1992 and Huser &
/// Biringen 1993, of the order of 1 % of the bulk velocity; validation cases
/// fv-earsm-square-duct and fv-rsm-square-duct compare with it), mirror-symmetric about the
/// bisectors (the corner cells, on two walls, take both walls' shear).
#[test]
fn the_reynolds_stress_models_drive_the_corner_vortices_of_a_square_duct() {
    use fluidcraft_case::setup::Turbulence;
    let run = |t: Turbulence, iterations: usize| {
        let s = steady(duct(t), iterations);
        let (largest, corner) = secondary(&s);
        let asymmetry = mirror_asymmetry(&s);
        println!(
            "{t}: largest secondary speed {largest:.3e} m/s, (v, w) near the corner {corner:?}, mirror asymmetry {asymmetry:.1e} m/s"
        );
        finite(&s, &format!("duct {t}"));
        assert!(asymmetry < 1e-9, "{t}: not symmetric about the bisectors: {asymmetry}");
        (largest, corner)
    };
    let (none, _) = run(Turbulence::KOmegaSst, 200);
    assert!(none < 1e-8, "a linear model has no secondary flow: {none}");
    for (t, iterations) in [(Turbulence::KOmegaEarsm, 600), (Turbulence::SsgLrrRsm, 600)] {
        let (largest, corner) = run(t, iterations);
        assert!(largest > 2e-3, "{t}: corner vortices {largest}");
        assert!(
            corner[0] < 0.0 && corner[1] < 0.0,
            "{t}: into the corner along its bisector: {corner:?}"
        );
    }
}
