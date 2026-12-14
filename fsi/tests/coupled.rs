// SPDX-License-Identifier: AGPL-3.0-or-later
//! Tiny coupled runs through the solver contract: a flexible panel (a clamped–clamped beam)
//! forming the floor of a 2D channel of viscous liquid. The liquid is much heavier than the
//! panel (strong added mass), so explicit coupling would be unstable; the implicit coupling
//! with Aitken relaxation converges every step. Seconds on 200 cells.

use fluidcraft_case::checkpoint::{Checkpointable, Reader, Writer};
use fluidcraft_case::setup::Setup;
use fluidcraft_case::solver::{step_coupled, Solver};
use fluidcraft_fsi::flow::{read_record, DISPLACEMENT_FIELD, RESIDUAL};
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

/// The channel: 0.1 m/s of a liquid with ρ = 1000 kg/m³, μ = 1 Pa·s (Re = 50 on the height);
/// the floor is a steel-strip-like panel 1 m long, 0.04 m thick, as deep as the mesh (0.05 m).
fn setup(time: &str, coupling: serde_json::Value) -> Setup {
    let mut fsi = json!({
        "name": "Panel", "surfaces": ["Panel/surface"],
        "structure": {"model": "beam", "root": [0.0, 0.0, 0.0], "tip": [1.0, 0.0, 0.0], "normal": [0.0, 1.0, 0.0],
                      "support": "clamped_clamped", "elements": 10, "youngs_modulus": 1.0e6, "density": 1000.0,
                      "area": 0.05 * 0.04, "second_moment": [0.05 * 0.04f64.powi(3) / 12.0, 0.04 * 0.05f64.powi(3) / 12.0]}
    });
    for (k, v) in coupling.as_object().unwrap() {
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

fn solver(time: &str, coupling: serde_json::Value) -> FsiSolver {
    fluidcraft_fsi::setup::build(&setup(time, coupling), "Channel", mesh(), Path::new(".")).unwrap()
}

fn step(s: &mut FsiSolver, dt: f64) -> fluidcraft_case::solver::StepInfo {
    let n = s.max_outer();
    step_coupled(s, &mut [], dt, n, 0.0).unwrap()
}

#[test]
fn implicit_panel_in_a_channel_stays_finite_and_converges() {
    // the default: implicit, IQN-ILS
    let mut s = solver("transient", json!({}));
    assert!(s.name().contains("with FSI") && s.name().contains("IQN-ILS"), "{}", s.name());
    let csv = Path::new(env!("CARGO_TARGET_TMPDIR")).join("fsi_panel.csv");
    s.record_to(&csv).unwrap();
    for _ in 0..4 {
        let info = step(&mut s, 0.02);
        let r = info.residuals.iter().find(|r| r.field == RESIDUAL).expect("the coupling residual is reported");
        assert!(r.value.is_finite());
        assert!(info.outer_iters >= 1);
    }
    let d = s.monitor_displacement();
    println!("{} | mid-span {d:?} | force {:?} | {}", s.name(), s.force, s.stats.describe());
    assert!(d.iter().all(|x| x.is_finite()));
    // the liquid's pressure pushes the floor out of the channel, a little
    assert!(d[1] < -1e-6 && d[1] > -0.01, "{d:?}");
    assert_eq!(s.stats.steps, 4);
    assert_eq!(s.stats.unconverged, 0, "{}", s.stats.describe());
    assert!(s.volume_ratio > 0.5 && s.volume_ratio <= 1.0 + 1e-9);
    // the mesh moved with the panel, and the field shows it
    let disp = s.fields().cell_values(0, DISPLACEMENT_FIELD).unwrap();
    assert!(disp.iter().all(|x| x.is_finite()) && disp.iter().any(|x| x.abs() > 1e-9));
    let v = s.fields().cell_values(0, "Velocity").unwrap();
    assert!(v.iter().all(|x| x.is_finite()));
    let rec = read_record(&csv).unwrap();
    assert_eq!(rec.steps, 4);
    assert!((rec.max_displacement - s.stats.max_displacement).abs() < 1e-6 * s.stats.max_displacement);
}

#[test]
fn a_restart_continues_the_coupled_run() {
    let mut a = solver("transient", json!({"reuse_steps": 2}));
    for _ in 0..2 {
        step(&mut a, 0.02);
    }
    let mut w = Writer::new();
    a.save(&mut w);
    let mut b = solver("transient", json!({"reuse_steps": 2}));
    b.load(&mut Reader::new(w.finish()).unwrap()).unwrap();
    assert_eq!(b.time(), a.time());
    assert_eq!(b.monitor_displacement(), a.monitor_displacement());
    let (pa, pb) = (a.fv.flow.m.mesh.points().to_vec(), b.fv.flow.m.mesh.points().to_vec());
    assert_eq!(pa, pb, "the mesh is restored where the structure left it");
    step(&mut a, 0.02);
    step(&mut b, 0.02);
    let (da, db) = (a.monitor_displacement()[1], b.monitor_displacement()[1]);
    println!("continued {da:e}, restarted {db:e}");
    // the same to the coupling tolerance (the reused iterations and the mesh flux of the step
    // before are not in the restart file)
    assert!((da - db).abs() < 1e-2 * da.abs(), "{da} vs {db}");
    assert_eq!(a.stats.unconverged + b.stats.unconverged, 0);
}

#[test]
fn aitken_and_explicit_coupling_stay_finite() {
    // Aitken needs many iterations with this much added mass, but stays bounded
    let mut s = solver("transient", json!({"acceleration": "aitken", "max_iterations": 8}));
    for _ in 0..2 {
        step(&mut s, 0.02);
    }
    assert!(s.monitor_displacement().iter().all(|x| x.is_finite() && x.abs() < 1e-3));
    // explicit coupling of a panel ten times stiffer and heavier (steel-like): one exchange a step
    let mut st = setup("transient", json!({"coupling": "explicit"}));
    if let fluidcraft_case::fsi::Structure::Beam(b) = &mut st.fsi.0[0].structure {
        b.density = 8000.0;
        b.youngs_modulus = 2.0e11;
    }
    let mut s = fluidcraft_fsi::setup::build(&st, "Channel", mesh(), Path::new(".")).unwrap();
    assert_eq!(s.max_outer(), 1);
    for _ in 0..3 {
        let info = step(&mut s, 0.02);
        assert_eq!(info.outer_iters, 1);
    }
    let d = s.monitor_displacement();
    assert!(d.iter().all(|x| x.is_finite()) && d[1] < 0.0 && d[1] > -1e-6, "{d:?}");
}

#[test]
fn spring_mounted_and_modal_panels_stay_finite() {
    // the floor as a rigid panel on a spring, free to move across the flow only: the set-up of
    // vortex-induced vibration (2 Hz, about 25 steps per period)
    let mount = json!({"structure": {"model": "spring_mount", "mass": 50.0, "free": [false, true, false],
                                     "stiffness": [0.0, 1.0e4, 0.0], "damping": [0.0, 20.0, 0.0]}});
    let mut s = solver("transient", mount);
    assert!(s.name().contains("spring-mounted rigid body, free in y"), "{}", s.name());
    for _ in 0..3 {
        step(&mut s, 0.02);
    }
    let d = s.monitor_displacement();
    println!("spring mount {d:?} | {}", s.stats.describe());
    assert!(d[0] == 0.0 && d[2] == 0.0, "it moves across the flow only: {d:?}");
    assert!(d[1].is_finite() && d[1] != 0.0 && d[1].abs() < 1e-3, "{d:?}");
    assert_eq!(s.stats.unconverged, 0, "{}", s.stats.describe());
    // the panel's four lowest modes instead of the beam itself
    let modal = json!({"structure": {"model": "modal", "modes": 4, "beam": {
        "root": [0.0, 0.0, 0.0], "tip": [1.0, 0.0, 0.0], "normal": [0.0, 1.0, 0.0],
        "support": "clamped_clamped", "elements": 10, "youngs_modulus": 1.0e6, "density": 1000.0,
        "area": 0.05 * 0.04, "second_moment": [0.05 * 0.04f64.powi(3) / 12.0, 0.04 * 0.05f64.powi(3) / 12.0]}}});
    let mut m = solver("transient", modal);
    assert!(m.name().contains("modal model, 4 modes"), "{}", m.name());
    for _ in 0..3 {
        step(&mut m, 0.02);
    }
    let dm = m.monitor_displacement();
    println!("modal {dm:?} | {}", m.stats.describe());
    assert!(dm.iter().all(|x| x.is_finite()) && dm[1] < 0.0 && dm[1] > -0.01, "{dm:?}");
}

#[test]
fn steady_panel_settles_under_the_static_load() {
    let mut s = solver("steady", json!({"flow_iterations": 5}));
    let mut last = f64::INFINITY;
    for _ in 0..90 {
        let info = step_coupled(&mut s, &mut [], 1.0, 1, 0.0).unwrap();
        last = info.residuals.iter().find(|r| r.field == RESIDUAL).unwrap().value;
    }
    let d = s.monitor_displacement();
    println!("steady mid-span {d:?}, coupling residual {last:e} | {}", s.stats.describe());
    assert!(s.stats.steps >= 10, "the structure was solved every 5 iterations after 25");
    assert!(d[1] < 0.0 && d[1] > -0.01 && d[1].is_finite(), "{d:?}");
    assert!(last < 0.1, "the coupling settles: {last}");
}

#[test]
fn a_bad_surface_is_refused_with_the_case_check() {
    let mut st = setup("transient", json!({}));
    st.fsi.0[0].surfaces = vec!["Panel/nothing".into()];
    let e = fluidcraft_fsi::setup::build(&st, "Channel", mesh(), Path::new(".")).err().unwrap();
    assert!(e.message.contains("Panel/nothing"), "{e}");
    assert_eq!(e.node.unwrap().0, "fsi/Panel");
}
