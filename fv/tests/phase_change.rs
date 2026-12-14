// SPDX-License-Identifier: AGPL-3.0-or-later
//! Melting from the case through the finite-volume solver: gallium in a small side-heated
//! cavity (the set-up of Gau & Viskanta 1986, J. Heat Transfer 108, 174–181, on a coarse mesh
//! and for a few seconds only). The liquid and solid fractions reach the scenes, the run says
//! how much melted, a restart continues exactly, and a steady run is refused. Tin in the square
//! cavity of case 2 of the comparison exercise of Bertrand et al. (1999, Int. J. Thermal Sci.
//! 38, 5–26) starts to melt at its hot wall.

use fluidcraft_case::checkpoint::{Reader, Writer};
use fluidcraft_case::phase_change::gallium;
use fluidcraft_case::setup::{Energy, Setup, SetupEdit, ThermalBc};
use fluidcraft_case::solver::{step_coupled, Solver};
use fluidcraft_fv::solver::FvSolver;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::PatchKind;
use serde_json::json;

/// The cavity of Gau & Viskanta: 88.9 mm wide, 63.5 mm high, on 10 × 8 cells.
fn mesh() -> fluidcraft_mesh::PolyMesh {
    BlockMesh::new_2d(10, 8, [0.0, 0.0], [0.0889, 0.0635], 0.01)
        .side(0, "hot", PatchKind::Wall)
        .side(1, "cold", PatchKind::Wall)
        .side(2, "bottom", PatchKind::Wall)
        .side(3, "top", PatchKind::Wall)
        .build()
        .unwrap()
}

/// Solid gallium at 28.3 °C, the left wall at 38 °C and the right one at 28.3 °C.
fn setup(time: &str) -> Setup {
    let mut s: Setup = serde_json::from_value(json!({
        "materials": [gallium()],
        "physics": [{"name": "Melt", "phases": {"type": "single", "material": "Gallium"}, "time": time,
                     "turbulence": "laminar", "gravity": [0.0, -9.81, 0.0], "initial": {"type": "uniform", "velocity": [0.0, 0.0, 0.0]}}],
        "regions": [{"name": "Cavity", "physics": "Melt",
                     "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": [
                        {"name": "Hot wall", "surfaces": ["hot"], "type": "wall"},
                        {"name": "Cold wall", "surfaces": ["cold"], "type": "wall"},
                        {"name": "Insulated walls", "surfaces": ["bottom", "top"], "type": "wall"}]}]
    }))
    .unwrap();
    let mut e = Energy::at(301.45);
    e.buoyancy = true;
    e.reference_temperature = Some(302.78);
    s.apply(SetupEdit::SetEnergy {
        physics: "Melt".into(),
        energy: Some(e),
    })
    .unwrap();
    for (name, t) in [("Hot wall", 311.15), ("Cold wall", 301.45)] {
        s.apply(SetupEdit::SetBoundaryThermal {
            region: "Cavity".into(),
            name: name.into(),
            thermal: Some(ThermalBc::Temperature { value: t }),
        })
        .unwrap();
    }
    s
}

#[test]
fn gallium_melts_from_the_hot_wall_and_reports_it() {
    let s = setup("transient");
    assert!(
        s.issues()
            .iter()
            .all(|i| !i.rule.starts_with("phase_change")),
        "{:?}",
        s.issues()
    );
    let mut a = FvSolver::new(&s, "Cavity", mesh()).unwrap();
    let fraction = |a: &FvSolver, name: &str| a.fields().cell_values(0, name).unwrap().to_vec();
    assert!(
        fraction(&a, "Liquid fraction").iter().all(|&b| b == 0.0),
        "solid at the start"
    );
    for _ in 0..3 {
        step_coupled(&mut a, &mut [], 2.0, 20, 0.0).unwrap();
    }
    let names: Vec<String> = a.fields().names(0).into_iter().map(|f| f.name).collect();
    assert!(
        names.contains(&"Liquid fraction".to_string())
            && names.contains(&"Solid fraction".to_string()),
        "{names:?}"
    );
    let (liquid, solid) = (
        fraction(&a, "Liquid fraction"),
        fraction(&a, "Solid fraction"),
    );
    assert!(liquid
        .iter()
        .zip(&solid)
        .all(|(l, s)| (0.0..=1.0).contains(l) && (l + s - 1.0).abs() < 1e-12));
    // the column of cells on the hot wall melts first; the cold side stays solid
    let cc = a.flow.m.mesh.cell_centres();
    let hot: f64 = (0..cc.len())
        .filter(|&c| cc[c][0] < 0.009)
        .map(|c| liquid[c])
        .sum();
    let cold: f64 = (0..cc.len())
        .filter(|&c| cc[c][0] > 0.08)
        .map(|c| liquid[c])
        .sum();
    assert!(hot > 0.5 && cold == 0.0, "hot side {hot}, cold side {cold}");
    let lines = a.report_lines();
    assert!(
        lines.iter().any(|l| l.contains("liquid volume"))
            && lines.iter().any(|l| l.contains("melted")),
        "{lines:?}"
    );

    // saved after three steps and continued: the same as never stopping
    let mut w = Writer::new();
    w.object("fv", &a);
    let bytes = w.finish();
    step_coupled(&mut a, &mut [], 2.0, 20, 0.0).unwrap();
    let mut b = FvSolver::new(&s, "Cavity", mesh()).unwrap();
    Reader::new(bytes).unwrap().object("fv", &mut b).unwrap();
    step_coupled(&mut b, &mut [], 2.0, 20, 0.0).unwrap();
    assert_eq!(
        fraction(&a, "Liquid fraction"),
        fraction(&b, "Liquid fraction")
    );
    assert_eq!(fraction(&a, "Temperature"), fraction(&b, "Temperature"));
    assert_eq!(fraction(&a, "Velocity"), fraction(&b, "Velocity"));
}

#[test]
fn a_steady_run_is_refused_with_a_hint() {
    let s = setup("steady");
    assert!(s
        .issues()
        .iter()
        .any(|i| i.rule == "phase_change.needs_transient"));
    let e = FvSolver::new(&s, "Cavity", mesh())
        .err()
        .expect("a steady phase change must not run");
    assert!(e.message.contains("transient"), "{}", e.message);
}

/// Tin as Alexiades, Hannoun & Mai (2003, Electron. J. Differ. Equ. Conf. 10, 55–69, Table 1)
/// give it for case 2 of Bertrand et al. (1999): density 7500 kg/m³, kinematic viscosity
/// 8 × 10⁻⁷ m²/s, specific heat 200 J/(kg·K), conductivity 60 W/(m·K), expansion
/// 2.67 × 10⁻⁴ 1/K, melting point 505 K, latent heat 6 × 10⁴ J/kg.
fn tin() -> serde_json::Value {
    json!({"name": "Tin", "density": 7500.0, "viscosity": 7500.0 * 8e-7,
           "thermal": {"specific_heat": 200.0, "conductivity": 60.0, "expansion": 2.67e-4},
           "phase_change": {"solidus": 505.0, "liquidus": 505.0, "latent_heat": 6e4}})
}

#[test]
fn tin_starts_to_melt_in_the_comparison_cavity() {
    // the 0.1 m square on 10 × 10 cells: solid at the melting point, the left wall 3 K above
    // it, the right one at it, top and bottom insulated, g = 10 m/s² (Ra = 2.5e5, Pr = 0.02,
    // Ste = 0.01)
    let mesh = BlockMesh::new_2d(10, 10, [0.0, 0.0], [0.1, 0.1], 0.01)
        .side(0, "hot", PatchKind::Wall)
        .side(1, "cold", PatchKind::Wall)
        .side(2, "bottom", PatchKind::Wall)
        .side(3, "top", PatchKind::Wall)
        .build()
        .unwrap();
    let mut s: Setup = serde_json::from_value(json!({
        "materials": [tin()],
        "physics": [{"name": "Melt", "phases": {"type": "single", "material": "Tin"}, "time": "transient",
                     "turbulence": "laminar", "gravity": [0.0, -10.0, 0.0], "initial": {"type": "uniform", "velocity": [0.0, 0.0, 0.0]}}],
        "regions": [{"name": "Cavity", "physics": "Melt",
                     "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": [
                        {"name": "Hot wall", "surfaces": ["hot"], "type": "wall"},
                        {"name": "Cold wall", "surfaces": ["cold"], "type": "wall"},
                        {"name": "Insulated walls", "surfaces": ["bottom", "top"], "type": "wall"}]}]
    }))
    .unwrap();
    let mut e = Energy::at(505.0);
    e.buoyancy = true;
    e.reference_temperature = Some(505.0);
    s.apply(SetupEdit::SetEnergy {
        physics: "Melt".into(),
        energy: Some(e),
    })
    .unwrap();
    for (name, t) in [("Hot wall", 508.0), ("Cold wall", 505.0)] {
        s.apply(SetupEdit::SetBoundaryThermal {
            region: "Cavity".into(),
            name: name.into(),
            thermal: Some(ThermalBc::Temperature { value: t }),
        })
        .unwrap();
    }
    assert!(
        s.issues()
            .iter()
            .all(|i| !i.rule.starts_with("phase_change")),
        "{:?}",
        s.issues()
    );
    let mut a = FvSolver::new(&s, "Cavity", mesh).unwrap();
    for _ in 0..5 {
        step_coupled(&mut a, &mut [], 1.0, 20, 0.0).unwrap();
    }
    let liquid = a
        .fields()
        .cell_values(0, "Liquid fraction")
        .unwrap()
        .to_vec();
    let cc = a.flow.m.mesh.cell_centres();
    let (hot, rest): (Vec<usize>, Vec<usize>) = (0..cc.len()).partition(|&c| cc[c][0] < 0.01);
    // the hot column melts 0.4 mm in 5 s: the wall's flux follows the temperature difference
    // over half a cell, k ΔT / (Δx/2), while the front is inside the first cell (Neumann's
    // front, 2 mm, needs finer cells)
    let melted: f64 = hot.iter().map(|&c| liquid[c]).sum::<f64>() / hot.len() as f64 * 0.01;
    assert!(
        (melted / 4e-4 - 1.0).abs() < 0.05,
        "the column at the hot wall starts to melt: {melted} m"
    );
    // the solid stays at its melting point: the next column takes a trace of heat from the
    // melting one, the rest round-off
    assert!(
        rest.iter().all(|&c| liquid[c] < 1e-5),
        "the rest stays solid: {liquid:?}"
    );
    let lines = a.report_lines();
    assert!(lines.iter().any(|l| l.contains("melted")), "{lines:?}");
}

#[test]
fn a_slab_melts_as_neumann_says() {
    // one-dimensional melting (the Stefan problem) through the case: a slab 1 m long on 50
    // cells, solid at its melting point 300 K, its left face held at 310 K from t = 0. With
    // α = k/(ρc) = 1 m²/s and Ste = c ΔT/L = 0.1 the front is at s = 2λ√(αt), λ = 0.2200163
    // (Neumann's solution, Carslaw & Jaeger 1959, §11.2)
    let mesh = BlockMesh::new_2d(50, 1, [0.0, 0.0], [1.0, 0.05], 0.05)
        .side(0, "hot", PatchKind::Wall)
        .side(1, "far", PatchKind::Wall)
        .side(2, "bottom", PatchKind::Wall)
        .side(3, "top", PatchKind::Wall)
        .build()
        .unwrap();
    let mut s: Setup = serde_json::from_value(json!({
        "materials": [{"name": "Slab", "density": 1000.0, "viscosity": 1.0,
                       "thermal": {"specific_heat": 1000.0, "conductivity": 1e6, "expansion": 1e-4},
                       "phase_change": {"solidus": 300.0, "liquidus": 300.0, "latent_heat": 1e5}}],
        "physics": [{"name": "Melt", "phases": {"type": "single", "material": "Slab"}, "time": "transient",
                     "turbulence": "laminar", "initial": {"type": "uniform", "velocity": [0.0, 0.0, 0.0]}}],
        "regions": [{"name": "Slab", "physics": "Melt",
                     "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": [
                        {"name": "Hot face", "surfaces": ["hot"], "type": "wall"},
                        {"name": "Other faces", "surfaces": ["far", "bottom", "top"], "type": "wall"}]}]
    }))
    .unwrap();
    s.apply(SetupEdit::SetEnergy {
        physics: "Melt".into(),
        energy: Some(Energy::at(300.0)),
    })
    .unwrap();
    s.apply(SetupEdit::SetBoundaryThermal {
        region: "Slab".into(),
        name: "Hot face".into(),
        thermal: Some(ThermalBc::Temperature { value: 310.0 }),
    })
    .unwrap();
    let mut a = FvSolver::new(&s, "Slab", mesh).unwrap();
    let lambda = 0.2200163;
    let vol = a.flow.m.mesh.cell_volumes().to_vec();
    for k in 1..=128 {
        step_coupled(&mut a, &mut [], 0.01, 20, 0.0).unwrap();
        if k % 32 == 0 {
            let liquid = a
                .fields()
                .cell_values(0, "Liquid fraction")
                .unwrap()
                .to_vec();
            let front = liquid.iter().zip(&vol).map(|(b, v)| b * v).sum::<f64>() / (0.05 * 0.05);
            let exact = 2.0 * lambda * (0.01 * k as f64).sqrt();
            assert!(
                (front / exact - 1.0).abs() < 0.01,
                "t = {} s: front {front:.4} m, Neumann {exact:.4} m",
                0.01 * k as f64
            );
        }
    }
}
