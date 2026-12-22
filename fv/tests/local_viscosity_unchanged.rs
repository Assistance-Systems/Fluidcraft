// SPDX-License-Identifier: AGPL-3.0-or-later
//! The turbulence models take the molecular viscosity cell by cell and wall face by wall face
//! ([`fluidcraft_fv::turbulence::LocalNu`]). Runs where nothing varies the viscosity are
//! unchanged by that, bit for bit: a fingerprint of a few iterations (steady) or steps
//! (transient) of every family of model on a tiny channel with walls, taken with the code
//! before the per-cell viscosity went in (deeb3d0). Then the checks that the viscosity does
//! reach the models when it varies (see `local_viscosity.rs` for the physics).

use fluidcraft_case::setup::Setup;
use fluidcraft_case::solver::step_coupled;
use fluidcraft_case::FieldSource;
use fluidcraft_fv::solver::FvSolver;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::PatchKind;
use serde_json::{json, Value};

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

fn setup(turbulence: &str, time: &str, extra: &Value, rough: bool) -> Setup {
    let mut physics = json!({"name": "Flow", "phases": {"type": "single", "material": "Air"}, "time": time,
                             "turbulence": turbulence, "gravity": null,
                             "initial": {"type": "uniform", "velocity": [1.0, 0.0, 0.0]}});
    if let Value::Object(e) = extra {
        for (k, v) in e {
            physics[k] = v.clone();
        }
    }
    let mut walls = json!({"name": "Walls", "surfaces": ["walls"], "type": "wall"});
    if rough {
        walls["roughness"] = json!({"type": "sand_grain", "height": 2e-3});
    }
    serde_json::from_value(json!({
        "materials": [{"name": "Air", "density": 1.2, "viscosity": 1.8e-5}],
        "physics": [physics],
        "regions": [{"name": "Channel", "physics": "Flow",
                     "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": [
                        {"name": "Inflow", "surfaces": ["inlet"], "type": "inlet", "speed": 1.0, "direction": [1.0, 0.0, 0.0]},
                        {"name": "Outflow", "surfaces": ["outlet"], "type": "outlet", "pressure": 0.0},
                        walls,
                        {"name": "Sides", "surfaces": ["sides"], "type": "symmetry"}]}]
    }))
    .unwrap()
}

fn disturb(s: &mut FvSolver) {
    let cc = s.flow.m.mesh.cell_centres();
    for (c, x) in cc.iter().enumerate() {
        let (a, b) = (std::f64::consts::TAU * x[0], std::f64::consts::TAU * 2.0 * x[2]);
        s.flow.u[1].cells[c] += 0.2 * a.sin() * b.cos();
        s.flow.u[2].cells[c] += 0.2 * a.cos() * b.sin();
    }
}

/// The boundary-face fields the solver shows for surface reports.
const REPORT_FACE_FIELDS: [&str; 3] = ["Velocity", "Pressure", "Mass flux"];

/// FNV-1a over the bits of every field the solver shows (less the report fields added since
/// these fingerprints were taken, which the solver works out from the same state) and of the
/// flow's own arrays.
fn fingerprint(s: &FvSolver) -> u64 {
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    let mut eat = |v: &[f64]| {
        for x in v {
            for b in x.to_bits().to_le_bytes() {
                h ^= b as u64;
                h = h.wrapping_mul(0x0000_0100_0000_01b3);
            }
        }
    };
    for info in s.names(0).into_iter().filter(|i| i.name != "Courant number" && i.name != "Wall shear stress") {
        eat(&s.cell_values(0, &info.name).unwrap());
    }
    for info in s.boundary_names(0).into_iter().filter(|i| !REPORT_FACE_FIELDS.contains(&i.name.as_str())) {
        eat(&s.boundary_values(0, &info.name).unwrap());
    }
    let f = &s.flow;
    for c in &f.u {
        eat(&c.cells);
        eat(&c.boundary);
    }
    eat(&f.p.cells);
    eat(&f.flux);
    if let Some(t) = &f.turbulence {
        eat(t.nut());
        for v in t.model.fields() {
            eat(&v.cells);
            eat(&v.boundary);
        }
    }
    h
}

/// (label, turbulence, transient, extra physics, rough walls)
type Run = (&'static str, &'static str, bool, Value, bool);

fn runs() -> Vec<Run> {
    let none = || json!({});
    vec![
        ("sst", "k_omega_sst", false, none(), false),
        ("sst wall functions", "k_omega_sst", false, json!({"wall_treatment": "wall_functions"}), false),
        ("sst gamma", "k_omega_sst_gamma", false, none(), false),
        ("sst gamma-re-theta", "k_omega_sst_gamma_re_theta", false, none(), false),
        ("sst curvature", "k_omega_sst", false, json!({"curvature_correction": {}}), false),
        ("sst qcr", "k_omega_sst", false, json!({"qcr": {}}), false),
        ("sst rough", "k_omega_sst", false, none(), true),
        ("sa", "spalart_allmaras", false, none(), false),
        ("sa wall functions", "spalart_allmaras", false, json!({"wall_treatment": "wall_functions"}), false),
        ("sa curvature", "spalart_allmaras", false, json!({"curvature_correction": {}}), false),
        ("sa rough", "spalart_allmaras", false, none(), true),
        ("realizable", "realizable_k_epsilon", false, json!({"wall_treatment": "all_y_plus"}), false),
        ("realizable wall functions", "realizable_k_epsilon", false, json!({"wall_treatment": "wall_functions"}), false),
        ("standard", "standard_k_epsilon", false, json!({"wall_treatment": "all_y_plus"}), false),
        ("rng", "rng_k_epsilon", false, json!({"wall_treatment": "wall_functions"}), false),
        ("k-omega", "k_omega", false, none(), false),
        ("earsm", "k_omega_earsm", false, none(), false),
        ("rsm", "ssg_lrr_rsm", false, none(), false),
        ("elliptic blending", "elliptic_blending_k_epsilon", false, none(), false),
        ("sas", "k_omega_sst_sas", true, none(), false),
        ("les wale", "les", true, none(), false),
        ("les smagorinsky", "les", true, json!({"scale_resolving": {"subgrid": "smagorinsky"}}), false),
        ("les dynamic", "les", true, json!({"scale_resolving": {"subgrid": "dynamic_smagorinsky"}}), false),
        ("sst ddes", "des", true, none(), false),
        ("sst iddes", "des", true, json!({"scale_resolving": {"des": "iddes"}}), false),
        ("sa ddes", "des", true, json!({"scale_resolving": {"des_base": "spalart_allmaras"}}), false),
        ("laminar", "laminar", false, none(), false),
    ]
}

fn run_one(r: &Run) -> u64 {
    let (label, turb, transient, extra, rough) = r;
    let mut s = FvSolver::new(&setup(turb, if *transient { "transient" } else { "steady" }, extra, *rough), "Channel", mesh()).unwrap_or_else(|e| panic!("{label}: {e:?}"));
    if *transient {
        disturb(&mut s);
        for _ in 0..2 {
            step_coupled(&mut s, &mut [], 0.1, 8, 0.0).unwrap();
        }
    } else {
        for _ in 0..12 {
            step_coupled(&mut s, &mut [], 1.0, 1, 0.0).unwrap();
        }
    }
    fingerprint(&s)
}

/// On Linux x86-64 with glibc the fingerprints are exact; elsewhere other maths libraries round
/// exp, ln, powf, sin and cos differently in the last bit, and two runs must agree.
const REFERENCE_PLATFORM: bool = cfg!(all(target_os = "linux", target_env = "gnu", target_arch = "x86_64"));

/// Taken with the code before the per-cell viscosity went in (deeb3d0), in the order of `runs`, except the three LES runs ("les wale",
/// "les smagorinsky", "les dynamic") and the three DES runs ("sst ddes", "sst iddes", "sa ddes"): LES took plain central differencing for
/// the momentum on 2026-12-18 (it had the bounded central scheme), and so did the central part of the DES blend, so their fingerprints were
/// taken again then (the LES ones were 0xc2d8126e293f63f7, 0xd9d7c1c2243a042c and 0x4b5182b8210d6e78, the DES ones 0x9c7012b50d92584e,
/// 0x45dd368b7f667b0a and 0xd4bd9c39e916cd8b); every other run, SAS and the steady ones among them, kept its fingerprint then. On 2026-12-19
/// the runs with k-ω SST (the first seven, SAS, and the SST-DDES and -IDDES runs) were taken again, when SST took the cell mean of its
/// ω sources next to walls (the first seven were 0xee4cc7736ccf1433, 0xeeec88e1d52cb1b, 0xdfff6bf3eace9016, 0x87668b0e7d3f1182,
/// 0x6e72f549f9d804ee, 0x40fdfaad676d84a7 and 0x659741afff14960d, SAS 0x7ed9d17825937862, the DES runs 0x599b5b78f2ab0177 and
/// 0x29eaacb7fd035da2); the runs with Spalart–Allmaras, the k-ε models, Wilcox's k-ω, EARSM, the Reynolds stress model, LES and laminar
/// flow kept theirs.
const BEFORE: [u64; 27] = [
    0x6dd88a95fe6dee15,
    0xfb4e9ad2aa97c6e9,
    0xc74ad9def9fa0335,
    0x1f26bb856672b35a,
    0x6b559d8b517d5016,
    0xa4900ef98a802a97,
    0xfc66bd244c551654,
    0x54c857fccd6f8de9,
    0x54c857fccd6f8de9,
    0x687030c076f9d643,
    0xd5de4bfb3dab82a1,
    0x8937b23a25746641,
    0xbe481b8ccc94e862,
    0x5fdfc72534f9b674,
    0x7a223261f2c4b237,
    0x8ecf83273f20608b,
    0x4c128625fe9f6df1,
    0x6eed606bcb02678c,
    0x8ca3ddefcbbe3d85,
    0x8c122de1dcfd0f5,
    0xaaf15c0eb0e2a09b,
    0x3d8c1b4870cf5c30,
    0xb750dc5664bd400d,
    0x4bab31fc4eb99397,
    0xf84c8faed94d5930,
    0x743746bead5a8611,
    0xac8328c6a07f4f5f,
];

#[test]
fn runs_with_a_constant_viscosity_are_unchanged_bit_for_bit() {
    let all = runs();
    let now: Vec<u64> = all.iter().map(run_one).collect();
    println!("fingerprints: {now:#x?}");
    if REFERENCE_PLATFORM {
        for (i, r) in all.iter().enumerate() {
            assert_eq!(now[i], BEFORE[i], "{} changed", r.0);
        }
    } else {
        let again: Vec<u64> = all.iter().map(run_one).collect();
        assert_eq!(now, again, "the runs do not repeat");
    }
}
