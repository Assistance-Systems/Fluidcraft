// SPDX-License-Identifier: AGPL-3.0-or-later
//! The finite-element solid in a coupled run, through the solver contract (the panel of
//! `coupled.rs` as a solid block: 20 × 2 quadratic elements, plane strain), and a fingerprint
//! test that runs with the beam, the modal model and the spring mount are unchanged.

use fluidcraft_case::checkpoint::{Checkpointable, Reader, Writer};
use fluidcraft_case::setup::Setup;
use fluidcraft_case::solver::{step_coupled, Solver};
use fluidcraft_fsi::flow::RESIDUAL;
use fluidcraft_fsi::FsiSolver;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::PatchKind;
use serde_json::json;
use std::path::Path;

fn mesh() -> fluidcraft_mesh::PolyMesh {
    BlockMesh::new_2d(20, 10, [0.0, 0.0], [1.0, 0.5], 0.05)
        .side(0, "domain/x-", PatchKind::Patch)
        .side(1, "domain/x+", PatchKind::Patch)
        .side(2, "Panel/surface", PatchKind::Wall)
        .side(3, "domain/y+", PatchKind::Wall)
        .build()
        .unwrap()
}

fn beam_structure() -> serde_json::Value {
    json!({"model": "beam", "root": [0.0, 0.0, 0.0], "tip": [1.0, 0.0, 0.0], "normal": [0.0, 1.0, 0.0],
           "support": "clamped_clamped", "elements": 10, "youngs_modulus": 1.0e6, "density": 1000.0,
           "area": 0.05 * 0.04, "second_moment": [0.05 * 0.04f64.powi(3) / 12.0, 0.04 * 0.05f64.powi(3) / 12.0]})
}

/// The channel of `coupled.rs`: a liquid (ρ = 1000, μ = 1) at 0.1 m/s over a floor panel.
fn setup(time: &str, structure: serde_json::Value, extra: serde_json::Value) -> Setup {
    let mut fsi = json!({"name": "Panel", "surfaces": ["Panel/surface"], "structure": structure});
    for (k, v) in extra.as_object().unwrap() {
        fsi[k] = v.clone();
    }
    serde_json::from_value(json!({
        "materials": [{"name": "Syrup", "density": 1000.0, "viscosity": 1.0}],
        "parts": [{"name": "Panel", "file": "panel.stl", "scale": 1.0, "surfaces": ["surface"]}],
        "physics": [{"name": "Flow", "phases": {"type": "single", "material": "Syrup"}, "time": time,
                     "turbulence": "laminar", "gravity": null, "initial": {"type": "uniform", "velocity": [0.1, 0.0, 0.0]}}],
        "regions": [{"name": "Channel", "physics": "Flow",
                     "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": [
                        {"name": "Inflow", "surfaces": ["domain/x-"], "type": "inlet", "speed": 0.1, "direction": [1.0, 0.0, 0.0]},
                        {"name": "Outflow", "surfaces": ["domain/x+"], "type": "outlet", "pressure": 0.0},
                        {"name": "Lid", "surfaces": ["domain/y+"], "type": "wall"},
                        {"name": "Panel", "surfaces": ["Panel/surface"], "type": "wall"}]}],
        "fsi": [fsi]
    }))
    .unwrap()
}

fn solid_structure() -> serde_json::Value {
    json!({"model": "solid", "corner": [0.0, -0.04, 0.0], "size": [1.0, 0.04, 0.05], "divisions": [20, 2, 1],
           "clamped": ["x_min", "x_max"], "plane_strain": "z", "density": 1000.0, "youngs_modulus": 1.0e6, "poisson_ratio": 0.4})
}

fn build(s: &Setup) -> FsiSolver {
    fluidcraft_fsi::setup::build(s, "Channel", mesh(), Path::new(".")).unwrap()
}

fn step(s: &mut FsiSolver, dt: f64) -> fluidcraft_case::solver::StepInfo {
    let n = s.max_outer();
    step_coupled(s, &mut [], dt, n, 0.0).unwrap()
}

#[test]
fn a_solid_panel_in_a_channel_converges_and_restarts() {
    let st = setup("transient", solid_structure(), json!({}));
    assert!(fluidcraft_case::fsi::issues(&st).iter().all(|i| !i.is_error()), "{:?}", fluidcraft_case::fsi::issues(&st));
    let mut a = build(&st);
    assert!(a.name().contains("Solid (finite elements)") && a.name().contains("IQN-ILS"), "{}", a.name());
    for _ in 0..3 {
        let info = step(&mut a, 0.02);
        let r = info.residuals.iter().find(|r| r.field == RESIDUAL).expect("the coupling residual is reported");
        assert!(r.value.is_finite());
    }
    let d = a.monitor_displacement();
    println!("{} | mid-span {d:?} | {}", a.name(), a.stats.describe());
    // the liquid's pressure pushes the floor out of the channel, a little (a plane-strain slab
    // 0.04 m thick is stiffer than the beam of the same section: about 1.2 × E)
    assert!(d[1] < -1e-7 && d[1] > -0.01 && d.iter().all(|x| x.is_finite()), "{d:?}");
    assert_eq!(a.stats.unconverged, 0, "{}", a.stats.describe());
    assert!(a.volume_ratio > 0.5);
    // a restart continues
    let mut w = Writer::new();
    a.save(&mut w);
    let mut b = build(&st);
    b.load(&mut Reader::new(w.finish()).unwrap()).unwrap();
    assert_eq!(b.monitor_displacement(), a.monitor_displacement());
    step(&mut a, 0.02);
    step(&mut b, 0.02);
    let (da, db) = (a.monitor_displacement()[1], b.monitor_displacement()[1]);
    assert!((da - db).abs() < 1e-2 * da.abs(), "{da} vs {db}");
}

#[test]
fn a_steady_solid_panel_settles() {
    let mut st = setup("steady", solid_structure(), json!({"flow_iterations": 5}));
    st.resolve();
    let mut s = build(&st);
    let mut last = f64::INFINITY;
    for _ in 0..60 {
        let info = step_coupled(&mut s, &mut [], 1.0, 1, 0.0).unwrap();
        last = info.residuals.iter().find(|r| r.field == RESIDUAL).unwrap().value;
    }
    let d = s.monitor_displacement();
    println!("steady solid mid-span {d:?}, residual {last:e} | {}", s.stats.describe());
    assert!(d[1] < 0.0 && d[1] > -0.01 && d[1].is_finite(), "{d:?}");
    assert!(last < 0.1, "{last}");
}

/// The same flow over the same panel, once as the finite-element solid (plane strain, E = 1 MPa,
/// nu = 0.4) and once as the Euler-Bernoulli beam with the plane-strain modulus E / (1 - nu^2): the
/// steady mid-span deflections must agree to the thickness-to-length ratio's order (the slab is
/// 0.04 m thick over 1 m: Timoshenko's shear term alone is 2.6 % of the bending deflection).
#[test]
fn a_solid_panel_deflects_like_the_beam_of_its_plane_strain_modulus_in_the_same_flow() {
    let settle = |mut st: Setup| {
        st.resolve();
        let mut s = build(&st);
        let mut last = f64::INFINITY;
        for _ in 0..90 {
            let info = step_coupled(&mut s, &mut [], 1.0, 1, 0.0).unwrap();
            last = info.residuals.iter().find(|r| r.field == RESIDUAL).unwrap().value;
        }
        (s.monitor_displacement()[1], last)
    };
    let (ds, rs) = settle(setup("steady", solid_structure(), json!({"flow_iterations": 5})));
    let mut beam = beam_structure();
    beam["youngs_modulus"] = json!(1.0e6 / (1.0 - 0.4 * 0.4));
    let (db, rb) = settle(setup("steady", beam, json!({"flow_iterations": 5})));
    println!("steady mid-span deflection: solid {ds:.5e} m (coupling residual {rs:.1e}), beam {db:.5e} m ({rb:.1e}), solid / beam - 1 = {:+.2} %", 100.0 * (ds / db - 1.0));
    assert!(ds < 0.0 && db < 0.0 && rs < 0.1 && rb < 0.1);
    assert!((ds / db - 1.0).abs() < 0.02, "{ds} vs {db}");
}

#[test]
fn a_solid_that_does_not_reach_the_wet_surface_is_refused_with_a_fix() {
    let mut sp = solid_structure();
    sp["corner"] = json!([0.0, -0.04, 0.5]);
    let e = fluidcraft_fsi::setup::build(&setup("transient", sp, json!({})), "Channel", mesh(), Path::new(".")).err().unwrap();
    assert!(e.message.contains("outside the solid's block"), "{e}");
    assert_eq!(e.node.unwrap().0, "fsi/Panel");
}

/// FNV-1a of every field's bits, without the cell fields "Courant number" and "Wall shear
/// stress" and the boundary fields "Velocity", "Pressure" and "Mass flux" that main shows for
/// reports now (the same filter as the other fingerprint tests).
fn fingerprint(s: &FsiSolver) -> u64 {
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    let mut eat = |v: &[f64]| {
        for x in v {
            for b in x.to_bits().to_le_bytes() {
                h ^= b as u64;
                h = h.wrapping_mul(0x0000_0100_0000_01b3);
            }
        }
    };
    let f = s.fields();
    for info in f.names(0).into_iter().filter(|i| i.name != "Courant number" && i.name != "Wall shear stress") {
        eat(&f.cell_values(0, &info.name).unwrap());
    }
    for info in f.boundary_names(0).into_iter().filter(|i| !["Velocity", "Pressure", "Mass flux"].contains(&i.name.as_str())) {
        eat(&f.boundary_values(0, &info.name).unwrap());
    }
    eat(&s.monitor_displacement());
    h
}

fn run(structure: serde_json::Value, extra: serde_json::Value) -> u64 {
    let mut s = build(&setup("transient", structure, extra));
    for _ in 0..3 {
        step(&mut s, 0.02);
    }
    fingerprint(&s)
}

fn fingerprints() -> [u64; 3] {
    let modal = json!({"model": "modal", "modes": 4, "beam": {
        "root": [0.0, 0.0, 0.0], "tip": [1.0, 0.0, 0.0], "normal": [0.0, 1.0, 0.0],
        "support": "clamped_clamped", "elements": 10, "youngs_modulus": 1.0e6, "density": 1000.0,
        "area": 0.05 * 0.04, "second_moment": [0.05 * 0.04f64.powi(3) / 12.0, 0.04 * 0.05f64.powi(3) / 12.0]}});
    let spring = json!({"model": "spring_mount", "mass": 50.0, "free": [false, true, false], "stiffness": [0.0, 1.0e4, 0.0], "damping": [0.0, 20.0, 0.0]});
    [run(beam_structure(), json!({})), run(modal, json!({})), run(spring, json!({}))]
}

/// The fingerprints of the beam, the modal model and the spring mount in the channel, taken on
/// Linux x86-64 with glibc's maths library (the branch's changes to the FSI crate are additions: a new
/// structural model and its wiring, so the beam, modal and spring paths are byte for byte those of 590aace).
const WITHOUT_SOLID: [u64; 3] = [926569264962532894, 8803846079676197458, 4438131714329940346];

/// Whether this is the platform the stored fingerprints were taken on (other platforms' maths
/// libraries round exp, ln, powf, sin and cos differently in the last bit).
const REFERENCE_PLATFORM: bool = cfg!(all(target_os = "linux", target_env = "gnu", target_arch = "x86_64"));

/// FSI runs with the beam, the modal model and the spring mount give the same results as
/// before the solid, bit for bit. Elsewhere than on the reference platform they give the same
/// results twice.
#[test]
fn runs_with_the_beam_the_modal_model_and_the_spring_are_unchanged_bit_for_bit() {
    let now = fingerprints();
    println!("fingerprints: {now:?}");
    if REFERENCE_PLATFORM {
        assert_eq!(now, WITHOUT_SOLID, "FSI runs without the solid changed");
    } else {
        assert_eq!(now, fingerprints(), "FSI runs do not repeat");
    }
}
