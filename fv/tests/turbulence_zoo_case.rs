// SPDX-License-Identifier: AGPL-3.0-or-later
//! The turbulence models added with the "zoo" (standard and RNG k-ε, SST-SAS, the quadratic
//! constitutive relation and Kato–Launder production) through the solver contract, on a tiny
//! channel with walls:
//!
//! * runs of the models that were there before are unchanged, bit for bit (fingerprints taken
//!   on the integration tree c8b3cb3 before the zoo went in), also with the new options set on a
//!   model that does not take them;
//! * the k-ε models build from the case, with Kato–Launder production when asked, and stay
//!   finite;
//! * SST-SAS runs transient with the automatic time step and shows its source and length scale;
//!   steady it is a plain error with a fix;
//! * QCR on SST changes the flow and says so in the run's report.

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

fn solver(turbulence: &str, time: &str, extra: Value) -> FvSolver {
    FvSolver::new(&setup(turbulence, time, extra), "Channel", mesh()).unwrap()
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

/// Fingerprints of the models that were there before: steady SST, SST with γ transition, SA,
/// realizable k-ε (all y+ and wall functions), Wilcox's k-ω, and two transient steps of SST-DDES
/// and of LES.
fn fingerprints(extra: &Value) -> Vec<u64> {
    let mut v = Vec::new();
    for t in [
        "k_omega_sst",
        "k_omega_sst_gamma",
        "spalart_allmaras",
        "realizable_k_epsilon",
        "k_omega",
    ] {
        v.push(fingerprint(&steady(solver(t, "steady", extra.clone()), 12)));
    }
    let mut wf = extra.clone();
    wf["wall_treatment"] = json!("wall_functions");
    v.push(fingerprint(&steady(
        solver("realizable_k_epsilon", "steady", wf),
        12,
    )));
    for t in ["des", "les"] {
        v.push(fingerprint(&transient(
            solver(t, "transient", extra.clone()),
            2,
            0.1,
        )));
    }
    v
}

/// Taken on the integration tree (c8b3cb3) before the new models and options went in, on the
/// reference machine's floating point (see `golden/mod.rs`), except the last, the LES run, and the one before it, the DES run: LES took
/// plain central differencing for the momentum on 2026-12-18 (it had the bounded central scheme), and so did the central part of the
/// DES blend, so those two were taken again then (they were 0x602a_011a_eb18_4632 and 0xef3e_2e89_1215_bca3); the other six kept their
/// fingerprints. SST takes the cell mean of its ω sources next to walls since 2026-12-19, so the three runs with it (k-ω SST, SST-γ and
/// the DES run: the first, the second and the seventh) were taken again then (they were 0xcf9d_e8ca_c971_b8cb, 0x250d_f79f_354b_5aa5
/// and 0x1ba9_85e2_f434_8ff8); the other five kept theirs.
/// All eight were taken again on 2026-12-25, when a symmetry plane and a slip wall got a speed of exactly zero across them (they were
/// 0x44e6_e7b7_f7af_9719, 0x6800_dded_4ba8_bad1, 0xd290_3ea1_b1bf_c33e, 0xcd99_0b7f_c88f_2802, 0x466a_4dfa_6799_7ed5,
/// 0xd632_8a4c_870f_5a34, 0xc35d_d824_3e83_2b78 and 0xcce4_9834_e767_fdac). In the six steady runs only the speed across the channel
/// moved by more than 4·10⁻⁵ of itself, and it was 2·10⁻⁶ m/s at most. The LES and the DES run had let 0.1 m/s through the planes.
/// All eight were taken again on 2027-01-01 (they were 0x6736_9749_93af_b5ff, 0x9e5a_d48d_a423_f7cf, 0xb09f_4f78_d98e_c5e4,
/// 0x5066_83ca_db4b_8678, 0x4dd9_bc17_60e0_b8d3, 0x60d3_fd3f_9bea_c6fb, 0xd1de_3c2d_026e_f8b5 and 0x6896_f4c4_5888_ac26), when the pressure
/// on a wall came to count what the fluid beside it does, a steady run came to be held back by a time step of its own, the turbulent stress
/// got its transposed half, and the scheme that limits the velocity came to do so with one share for all of it. By how much is told in
/// `local_viscosity_unchanged.rs`, which has the same channel.
const BEFORE: [u64; 8] = [
    0x1e87_8d3d_bef3_b324,
    0x2395_62bd_b296_c6ce,
    0x6fdf_7f5f_4188_05fd,
    0xfb48_8543_fb37_fd25,
    0xd83e_9832_fd69_ee08,
    0xa474_7e50_04ce_fc99,
    0x8b70_2b4e_655a_e609,
    0xdf53_5b75_bc47_7061,
];

#[test]
fn the_models_that_were_there_are_unchanged() {
    let f = fingerprints(&json!({}));
    println!("fingerprints {:#x?}", f);
    golden::check("the models that were there", f, BEFORE.to_vec(), || fingerprints(&json!({})));
}

#[test]
fn options_a_model_does_not_take_change_nothing() {
    // Kato–Launder on SST, SA, realizable k-ε, k-ω and the scale-resolving models; QCR on
    // realizable k-ε, k-ω and LES (on SST, SA and DES it acts, see below): the realizable,
    // k-ω and LES fingerprints stay
    let plain = golden::baseline(BEFORE.to_vec(), || fingerprints(&json!({})));
    let f = fingerprints(&json!({"kato_launder": true, "qcr": {"variant": "qcr2000"}}));
    for i in [3, 4, 5, 7] {
        assert_eq!(f[i], plain[i], "run {i}");
    }
    let g = fingerprints(&json!({"kato_launder": true}));
    assert_eq!(g, plain);
}

fn finite(s: &FvSolver, what: &str) {
    for u in &s.flow.u {
        assert!(u.cells.iter().all(|v| v.is_finite()), "{what}: velocity");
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
}

#[test]
fn the_k_epsilon_models_run_from_a_case() {
    for (t, kl, label) in [
        ("standard_k_epsilon", false, "Standard k-ε (two-layer)"),
        (
            "standard_k_epsilon",
            true,
            "Standard k-ε (two-layer), Kato–Launder production",
        ),
        ("rng_k_epsilon", false, "RNG k-ε (two-layer)"),
        (
            "rng_k_epsilon",
            true,
            "RNG k-ε (two-layer), Kato–Launder production",
        ),
    ] {
        for wt in ["all_y_plus", "wall_functions"] {
            let s = steady(
                solver(
                    t,
                    "steady",
                    json!({"kato_launder": kl, "wall_treatment": wt}),
                ),
                15,
            );
            let what = format!("{t} {wt} KL {kl}");
            assert!(s.name().contains(label), "{what}: {}", s.name());
            finite(&s, &what);
            let names: Vec<String> = s.names(0).into_iter().map(|f| f.name).collect();
            for n in [
                "Turbulent kinetic energy",
                "Turbulent dissipation rate",
                "Turbulent viscosity ratio",
            ] {
                assert!(names.iter().any(|x| x == n), "{what}: {n} in {names:?}");
            }
            let eps = s.cell_values(0, "Turbulent dissipation rate").unwrap();
            assert!(eps.iter().all(|v| v.is_finite() && *v > 0.0), "{what}");
        }
    }
    // Kato–Launder changes the run where the flow is strained without turning
    let a = fingerprint(&steady(
        solver("standard_k_epsilon", "steady", json!({})),
        15,
    ));
    let b = fingerprint(&steady(
        solver(
            "standard_k_epsilon",
            "steady",
            json!({"kato_launder": true}),
        ),
        15,
    ));
    assert_ne!(a, b);
}

#[test]
fn sst_sas_runs_transient_and_shows_its_source() {
    let mut sr = ScaleResolving::default();
    sr.statistics_start.set(0.0);
    let extra = json!({ "scale_resolving": serde_json::to_value(&sr).unwrap() });
    let s = solver("k_omega_sst_sas", "transient", extra);
    assert!(s.name().contains("SST-SAS"), "{}", s.name());
    // Courant 1 at 1 m/s in cells of V^(1/3) = 0.128 m, as for DES
    let dt = s.max_dt().expect("an automatic time step");
    assert!(dt > 0.1 && dt < 0.14, "{dt}");
    let s = transient(s, 3, dt);
    finite(&s, "SST-SAS");
    let names: Vec<String> = s.names(0).into_iter().map(|f| f.name).collect();
    for n in [
        "SAS source",
        "von Kármán length scale",
        "Courant number",
        "Mean velocity",
        "Specific dissipation rate",
    ] {
        assert!(names.iter().any(|x| x == n), "{n} in {names:?}");
    }
    let q = s.cell_values(0, "SAS source").unwrap();
    assert!(q.iter().all(|v| v.is_finite() && *v >= 0.0));
    let l = s.cell_values(0, "von Kármán length scale").unwrap();
    assert!(l.iter().all(|v| v.is_finite() && *v > 0.0));
    assert_eq!(s.stats.as_ref().unwrap().samples, 3);
}

#[test]
fn steady_sst_sas_is_a_plain_error() {
    let e = FvSolver::new(
        &setup("k_omega_sst_sas", "steady", json!({})),
        "Channel",
        mesh(),
    )
    .err()
    .unwrap();
    assert!(
        e.message.contains("transient") && e.message.contains("SAS") && e.hint.is_some(),
        "{e}"
    );
}

#[test]
fn qcr_changes_the_flow_of_sst_and_sa_and_says_so() {
    for (i, t) in [(0, "k_omega_sst"), (2, "spalart_allmaras")] {
        let plain = golden::baseline(BEFORE[i], || fingerprint(&steady(solver(t, "steady", json!({})), 12)));
        for variant in ["qcr2000", "qcr2013", "qcr2013_v"] {
            let s = steady(
                solver(t, "steady", json!({"qcr": {"variant": variant}})),
                12,
            );
            finite(&s, t);
            assert_ne!(fingerprint(&s), plain, "{t} {variant}");
            let lines = s.report_lines();
            let line = lines
                .iter()
                .find(|l| l.contains("quadratic constitutive relation"))
                .unwrap_or_else(|| panic!("{t}: {lines:?}"));
            assert!(line.contains("C_cr1 = 0.3"), "{line}");
            assert_eq!(line.contains("isotropic"), variant != "qcr2000", "{line}");
        }
    }
}

/// A square duct 1 m × 1 m in cross-section and 0.25 m long, 2 × 16 × 16 cells, its patches
/// named as the wind-tunnel domain's sides: the ends join in a periodic pair, the sides are
/// no-slip walls.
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
/// (1 m/s, ν = 10⁻⁴ m²/s, held by the pair's mass-flow drive), k-ω SST, steady.
fn duct(qcr: Option<&str>) -> FvSolver {
    use fluidcraft_case::periodic::{FlowDrive, PeriodicPair};
    use fluidcraft_case::setup::{
        material, templates::wind_tunnel, BoundaryKind, Initial, Material, SetupEdit, SetupKind,
        Time, Turbulence,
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
    c.turbulence = Turbulence::KOmegaSst;
    c.time = Time::Steady;
    c.initial = Initial::Uniform {
        velocity: [1.0, 0.0, 0.0],
    };
    c.qcr = qcr.map(|v| serde_json::from_value(json!({ "variant": v })).unwrap());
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
    let t = f.flow.turbulence.as_mut().unwrap();
    for field in t.model.fields_mut() {
        let v = match field.name.as_str() {
            "k" => 1.5 * 0.05f64.powi(2),
            _ => 1.5 * 0.05f64.powi(2) / (100.0 * 1e-4),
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

/// Prandtl's secondary flow of the second kind: in a straight square duct a linear eddy-viscosity
/// model gives none at all, while the quadratic constitutive relation, which makes the normal
/// stresses differ, drives the eight corner vortices that carry fluid from the core into the
/// corners along their bisectors (the direction of the DNS of Gavrilakis 1992 and Huser & Biringen
/// 1993, of the order of 1 % of the bulk velocity).
#[test]
fn qcr_drives_the_corner_vortices_of_a_square_duct() {
    let run = |qcr: Option<&str>, iterations: usize| {
        let s = steady(duct(qcr), iterations);
        let (largest, corner) = secondary(&s);
        println!("QCR {qcr:?}: largest secondary speed {largest:.3e} m/s, (v, w) near the corner {corner:?}");
        finite(&s, "duct");
        (largest, corner)
    };
    let (none, _) = run(None, 200);
    assert!(none < 1e-8, "a linear model has no secondary flow: {none}");
    let (largest, corner) = run(Some("qcr2000"), 600);
    assert!(largest > 2e-3, "QCR's corner vortices: {largest}");
    assert!(
        corner[0] < 0.0 && corner[1] < 0.0,
        "into the corner along its bisector: {corner:?}"
    );
}
