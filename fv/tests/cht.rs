// SPDX-License-Identifier: AGPL-3.0-or-later
//! Conjugate heat transfer through the solver contract: a case whose part is a solid that
//! conducts heat, set up with the case's commands, built and run like any other case, against
//! the exact composite-slab result (Incropera & DeWitt, *Fundamentals of Heat and Mass
//! Transfer*, §3.1: plane walls in series with convection, q = ΔT / Σ R).

use fluidcraft_case::checkpoint::{Reader, Writer};
use fluidcraft_case::field::field_range;
use fluidcraft_case::setup::{Energy, Setup, SetupEdit, ThermalBc};
use fluidcraft_case::solid::{HeatSource, Solid, SolidBc, SolidProperties};
use fluidcraft_case::solver::{step_coupled, ReportQuantity, ReportSpec, Solver};
use fluidcraft_fv::cht::case::SolidMeshes;
use fluidcraft_fv::solver::FvSolver;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::{PatchKind, V3};
use serde_json::json;

/// Fluid gap and solid block, m; their cross-section.
const L_FLUID: f64 = 0.1;
const L_SOLID: f64 = 0.05;
const WIDTH: f64 = 0.06;
const DEPTH: f64 = 0.04;
const AREA: f64 = WIDTH * DEPTH;
/// The block's conductivity, W/(m·K), and the convection behind it.
const K_SOLID: f64 = 5.0;
const H_BACK: f64 = 50.0;

/// Still fluid (k = 1 W/(m·K), ρ c_p = 1000 J/(m³·K), Pr = 1) in a 0.1 m gap held at 400 K on
/// one side; the other side is part "Block", a solid 0.05 m thick (k = 5) cooled at its back by
/// h = 50 W/(m²·K) to 290 K and insulated on its sides.
fn setup(time: &str) -> Setup {
    let mut s: Setup = serde_json::from_value(json!({
        "materials": [{"name": "Still fluid", "density": 1000.0, "viscosity": 1.0,
                       "thermal": {"specific_heat": 1.0, "conductivity": 1.0, "expansion": 3e-3}}],
        "physics": [{"name": "Still", "phases": {"type": "single", "material": "Still fluid"}, "time": time,
                     "turbulence": "laminar", "gravity": null, "initial": {"type": "uniform", "velocity": [0.0, 0.0, 0.0]}}],
        "regions": [{"name": "Gap", "physics": "Still",
                     "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": [
                        {"name": "Hot", "surfaces": ["hot"], "type": "wall"},
                        {"name": "Sides", "surfaces": ["sides"], "type": "wall"}]}],
        "parts": [{"name": "Block", "file": "block.stl", "scale": 1.0, "surfaces": ["surface", "back", "sides"]}]
    }))
    .unwrap();
    let edits = [
        SetupEdit::SetEnergy {
            physics: "Still".into(),
            energy: Some(Energy::at(300.0)),
        },
        SetupEdit::SetBoundaryThermal {
            region: "Gap".into(),
            name: "Hot".into(),
            thermal: Some(ThermalBc::Temperature { value: 400.0 }),
        },
        SetupEdit::AddSolid {
            solid: Solid::part("Block", "Block", "Copper"),
        },
        SetupEdit::SetSolidMaterial {
            name: "Block".into(),
            material: "Test solid".into(),
            properties: Some(SolidProperties::new(2000.0, 1000.0, K_SOLID)),
        },
        SetupEdit::SetSolidBoundary {
            name: "Block".into(),
            surfaces: vec!["Block/back".into()],
            condition: Some(SolidBc::Convection {
                coefficient: H_BACK,
                ambient: 290.0,
            }),
        },
        SetupEdit::SetSolidBoundary {
            name: "Block".into(),
            surfaces: vec!["Block/sides".into()],
            condition: Some(SolidBc::Adiabatic),
        },
    ];
    for e in edits {
        s.apply(e).unwrap();
    }
    let errors: Vec<String> = s
        .issues()
        .iter()
        .filter(|i| i.rule.starts_with("solid"))
        .map(|i| format!("{}: {}", i.rule, i.message))
        .collect();
    assert!(errors.is_empty(), "{errors:?}");
    s
}

/// The gap's mesh: 10 × 3 × 2 cells, the block's surface "Block/surface" at x = 0.1.
fn fluid_mesh() -> fluidcraft_mesh::PolyMesh {
    let mut b = BlockMesh::new([10, 3, 2], [0.0; 3], [L_FLUID, WIDTH, DEPTH])
        .side(0, "hot", PatchKind::Wall)
        .side(1, "Block/surface", PatchKind::Wall);
    for k in 2..6 {
        b = b.side(k, "sides", PatchKind::Wall);
    }
    b.build().unwrap()
}

/// The block's surfaces as triangles, by name, as the automated mesh is made from.
fn block_surfaces() -> Vec<(String, Vec<[V3; 3]>)> {
    let (lo, hi) = ([L_FLUID, 0.0, 0.0], [L_FLUID + L_SOLID, WIDTH, DEPTH]);
    let p = |i: usize| {
        [
            if i & 1 == 0 { lo[0] } else { hi[0] },
            if i & 2 == 0 { lo[1] } else { hi[1] },
            if i & 4 == 0 { lo[2] } else { hi[2] },
        ]
    };
    let quad = |q: [usize; 4]| [[p(q[0]), p(q[1]), p(q[2])], [p(q[0]), p(q[2]), p(q[3])]];
    let sides: Vec<[V3; 3]> = [[0, 1, 5, 4], [2, 6, 7, 3], [0, 2, 3, 1], [4, 5, 7, 6]]
        .into_iter()
        .flat_map(quad)
        .collect();
    vec![
        ("Block/surface".into(), quad([0, 4, 6, 2]).to_vec()),
        ("Block/back".into(), quad([1, 3, 7, 5]).to_vec()),
        ("Block/sides".into(), sides),
    ]
}

/// The block's own mesh, 7 × 2 × 3 cells.
fn solid_mesh() -> fluidcraft_mesh::PolyMesh {
    let mut b = BlockMesh::new(
        [7, 2, 3],
        [L_FLUID, 0.0, 0.0],
        [L_FLUID + L_SOLID, WIDTH, DEPTH],
    )
    .side(0, "Block/surface", PatchKind::Wall)
    .side(1, "Block/back", PatchKind::Wall);
    for k in 2..6 {
        b = b.side(k, "Block/sides", PatchKind::Wall);
    }
    b.build().unwrap()
}

fn report(s: &FvSolver, quantity: ReportQuantity) -> (f64, String) {
    let r = s.sample(&[ReportSpec {
        id: "r".into(),
        quantity,
    }]);
    (r[0].value, r[0].unit.clone())
}

fn on(field: &str, surface: &str) -> ReportQuantity {
    ReportQuantity::SurfaceAverage {
        field: field.into(),
        surface: surface.into(),
        component: 0,
    }
}

#[test]
fn a_solid_part_meshed_from_its_surface_conducts_the_exact_heat() {
    let mut s = FvSolver::with_solids(
        &setup("steady"),
        "Gap",
        fluid_mesh(),
        SolidMeshes::Surfaces(block_surfaces()),
    )
    .unwrap();
    assert!(s.name().contains("conjugate heat transfer"), "{}", s.name());
    assert!(
        s.solid_notes()
            .iter()
            .any(|n| n.contains("conduction mesh")),
        "{:?}",
        s.solid_notes()
    );
    for _ in 0..500 {
        step_coupled(&mut s, &mut [], 1.0, 1, 0.0).unwrap();
    }
    let q = (400.0 - 290.0) / (L_FLUID / 1.0 + L_SOLID / K_SOLID + 1.0 / H_BACK);
    let t_interface = 400.0 - q * L_FLUID;
    let t_back = 290.0 + q / H_BACK;
    // the heat from the fluid into the block, and out of the block at its back
    let (into_fluid, unit) = report(&s, on("Heat flow", "Block/surface"));
    assert_eq!(unit, "W");
    assert!(
        (into_fluid + q * AREA).abs() < 1e-6 * q * AREA,
        "{into_fluid} against {}",
        -q * AREA
    );
    let (out_back, _) = report(&s, on("Heat flow", "Block/back"));
    assert!((out_back - q * AREA).abs() < 1e-6 * q * AREA, "{out_back}");
    let (tw, unit) = report(&s, on("Wall temperature", "Block/surface"));
    assert_eq!(unit, "K");
    assert!(
        (tw - t_interface).abs() < 1e-5,
        "{tw} against {t_interface}"
    );
    // the solid is a zone of its own with its temperature, linear from the interface to the back
    let fs = s.fields();
    let zones = fs.zones();
    assert_eq!(zones.len(), 2);
    assert_eq!(zones[1].name, "Block");
    let (lo, hi) = field_range(fs, 1, "Temperature").unwrap();
    assert!(lo > t_back - 1e-6 && hi < t_interface + 1e-6, "{lo} {hi}");
    let (mean, unit) = report(
        &s,
        ReportQuantity::VolumeAverage {
            field: "Temperature".into(),
            zone: Some("Block".into()),
            component: 0,
        },
    );
    assert_eq!(unit, "K");
    assert!((mean - 0.5 * (t_interface + t_back)).abs() < 1e-5, "{mean}");
    let flux = fs.boundary_values(1, "Wall heat flux").unwrap();
    assert!(
        flux.iter()
            .filter(|v| v.is_finite())
            .any(|v| (v - q).abs() < 1e-4 * q),
        "the back lets q out"
    );
    assert!(s.cht().unwrap().solids[0].residual < 1e-6);
}

#[test]
fn a_heated_solid_restarts_exactly_from_a_checkpoint() {
    // 20 W made in the block, time stepping: the restart continues the solid as well
    let mut st = setup("transient");
    st.apply(SetupEdit::SetSolidHeatSource {
        name: "Block".into(),
        heat_source: Some(HeatSource::Total { value: 20.0 }),
    })
    .unwrap();
    let make = || {
        FvSolver::with_solids(
            &st,
            "Gap",
            fluid_mesh(),
            SolidMeshes::Ready(vec![("Block".into(), solid_mesh())]),
        )
        .unwrap()
    };
    let mut a = make();
    for _ in 0..3 {
        step_coupled(&mut a, &mut [], 2.0, 20, 0.0).unwrap();
    }
    let mut w = Writer::new();
    w.object("fv", &a);
    let bytes = w.finish();
    step_coupled(&mut a, &mut [], 2.0, 20, 0.0).unwrap();
    let mut b = make();
    Reader::new(bytes).unwrap().object("fv", &mut b).unwrap();
    step_coupled(&mut b, &mut [], 2.0, 20, 0.0).unwrap();
    let (ta, tb) = (
        &a.cht().unwrap().solids[0].t.cells,
        &b.cht().unwrap().solids[0].t.cells,
    );
    let diff = ta
        .iter()
        .zip(tb)
        .map(|(x, y)| (x - y).abs())
        .fold(0.0, f64::max);
    assert!(diff < 1e-9, "the solid continues exactly: {diff}");
    // the block warms: it makes heat faster than it loses it at first
    assert!(ta.iter().all(|t| *t > 300.0));
    assert!(a.cht().unwrap().solids[0].heat_generated() > 19.999);
}

#[test]
fn a_small_block_cools_at_the_lumped_rate() {
    // the block alone, 400 K at the start, every surface cooled by h = 10 W/(m²·K) to 300 K, a
    // good conductor (k = 400): Bi = h (V/A) / k ≈ 2e-4, so T − T∞ = (T₀ − T∞) exp(−t/τ) with
    // τ = ρ c_p V / (h A) (Incropera & DeWitt, §5.1–5.2, lumped capacitance)
    let (h, k, rho_cp) = (10.0, 400.0, 2000.0 * 1000.0);
    let mut st = setup("transient");
    st.apply(SetupEdit::SetSolidMaterial {
        name: "Block".into(),
        material: "Test solid".into(),
        properties: Some(SolidProperties::new(2000.0, 1000.0, k)),
    })
    .unwrap();
    st.apply(SetupEdit::SetSolidBoundary {
        name: "Block".into(),
        surfaces: vec![
            "Block/surface".into(),
            "Block/back".into(),
            "Block/sides".into(),
        ],
        condition: Some(SolidBc::Convection {
            coefficient: h,
            ambient: 300.0,
        }),
    })
    .unwrap();
    st.solids.0[0].initial_temperature = Some(400.0);
    let mut s = FvSolver::with_solids(
        &st,
        "Gap",
        fluid_mesh(),
        SolidMeshes::Ready(vec![("Block".into(), solid_mesh())]),
    )
    .unwrap();
    let volume = L_SOLID * WIDTH * DEPTH;
    let area = 2.0 * (L_SOLID * WIDTH + WIDTH * DEPTH + L_SOLID * DEPTH);
    let tau = rho_cp * volume / (h * area);
    let mean = |s: &FvSolver| {
        report(
            s,
            ReportQuantity::VolumeAverage {
                field: "Temperature".into(),
                zone: Some("Block".into()),
                component: 0,
            },
        )
        .0
    };
    let dt = tau / 50.0;
    for _ in 0..50 {
        step_coupled(&mut s, &mut [], dt, 5, 0.0).unwrap();
    }
    // after τ the excess is 1/e of the start
    let exact = 300.0 + 100.0 * (-1.0f64).exp();
    let got = mean(&s);
    assert!((got - exact).abs() < 0.1, "{got} against {exact}");
    // the decay rate over one more step
    step_coupled(&mut s, &mut [], dt, 5, 0.0).unwrap();
    let rate = ((got - 300.0) / (mean(&s) - 300.0)).ln() / dt;
    assert!(
        (rate * tau - 1.0).abs() < 5e-3,
        "rate {rate} against {}",
        1.0 / tau
    );
    // it touches the fluid nowhere: no heat crosses
    assert!(s.cht().unwrap().interfaces.is_empty());
}

/// Laminar flow at 0.2 m/s (ν = α = 1e-5 m²/s, Pr = 1, Re_L = 2000) along a plate 0.1 m long
/// and 2 mm thick (k = 0.05 W/(m·K)) held at 350 K underneath, the inflow at 300 K: the
/// arrangement of Luikov's conjugate flat plate (Luikov 1974), one cell thick.
fn plate_setup() -> Setup {
    let mut s: Setup = serde_json::from_value(json!({
        "materials": [{"name": "Test air", "density": 1.0, "viscosity": 1e-5,
                       "thermal": {"specific_heat": 1000.0, "conductivity": 0.01, "expansion": 3e-3}}],
        "physics": [{"name": "Flow", "phases": {"type": "single", "material": "Test air"}, "time": "steady",
                     "turbulence": "laminar", "gravity": null, "initial": {"type": "uniform", "velocity": [0.2, 0.0, 0.0]}}],
        "regions": [{"name": "Channel", "physics": "Flow",
                     "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": [
                        {"name": "Inflow", "surfaces": ["inlet"], "type": "inlet", "speed": 0.2, "direction": [1.0, 0.0, 0.0]},
                        {"name": "Outflow", "surfaces": ["outlet"], "type": "outlet", "pressure": 0.0},
                        {"name": "Top", "surfaces": ["top"], "type": "wall", "slip": true}]}],
        "parts": [{"name": "Plate", "file": "plate.stl", "scale": 1.0, "surfaces": ["surface", "bottom", "ends"]}]
    }))
    .unwrap();
    let edits = [
        SetupEdit::SetEnergy {
            physics: "Flow".into(),
            energy: Some(Energy::at(300.0)),
        },
        SetupEdit::AddSolid {
            solid: Solid::part("Plate", "Plate", "Test solid"),
        },
        SetupEdit::SetSolidMaterial {
            name: "Plate".into(),
            material: "Test solid".into(),
            properties: Some(SolidProperties::new(100.0, 1000.0, 0.05)),
        },
        SetupEdit::SetSolidBoundary {
            name: "Plate".into(),
            surfaces: vec!["Plate/bottom".into()],
            condition: Some(SolidBc::Temperature { value: 350.0 }),
        },
        SetupEdit::SetSolidBoundary {
            name: "Plate".into(),
            surfaces: vec!["Plate/ends".into()],
            condition: Some(SolidBc::Adiabatic),
        },
    ];
    for e in edits {
        s.apply(e).unwrap();
    }
    s
}

#[test]
fn a_plate_heated_from_below_warms_a_laminar_flow_along_it() {
    let (l, h, b, d) = (0.1, 0.04, 0.002, 0.005);
    let flow = BlockMesh::new([24, 10, 1], [0.0; 3], [l, h, d])
        .side(0, "inlet", PatchKind::Patch)
        .side(1, "outlet", PatchKind::Patch)
        .side(2, "Plate/surface", PatchKind::Wall)
        .side(3, "top", PatchKind::Wall)
        .side(4, "frontback", PatchKind::Empty)
        .side(5, "frontback", PatchKind::Empty)
        .build()
        .unwrap();
    let plate = BlockMesh::new([24, 2, 1], [0.0, -b, 0.0], [l, 0.0, d])
        .side(0, "Plate/ends", PatchKind::Wall)
        .side(1, "Plate/ends", PatchKind::Wall)
        .side(2, "Plate/bottom", PatchKind::Wall)
        .side(3, "Plate/surface", PatchKind::Wall)
        .side(4, "frontback", PatchKind::Empty)
        .side(5, "frontback", PatchKind::Empty)
        .build()
        .unwrap();
    let mut s = FvSolver::with_solids(
        &plate_setup(),
        "Channel",
        flow,
        SolidMeshes::Ready(vec![("Plate".into(), plate)]),
    )
    .unwrap();
    for _ in 0..250 {
        step_coupled(&mut s, &mut [], 1.0, 1, 0.0).unwrap();
    }
    // what enters the plate underneath crosses into the flow
    let (into_fluid, _) = report(&s, on("Heat flow", "Plate/surface"));
    let (bottom, _) = report(&s, on("Heat flow", "Plate/bottom"));
    assert!(into_fluid > 0.0, "{into_fluid}");
    assert!(
        (into_fluid + bottom).abs() < 1e-4 * into_fluid,
        "{into_fluid} in, {bottom} at the bottom"
    );
    // the boundary layer takes most heat near the leading edge, where it is thinnest: the
    // interface is coolest there and warms along the plate (Luikov's conjugate effect)
    let cht = s.cht().unwrap();
    let solid = &cht.solids[0];
    let ni = solid.m.n_internal();
    let centres = solid.m.mesh.face_centres();
    let mut along: Vec<(f64, f64)> = solid
        .m
        .mesh
        .patch("Plate/surface")
        .unwrap()
        .faces()
        .map(|f| (centres[f][0], solid.t.boundary[f - ni]))
        .collect();
    along.sort_by(|a, b| a.0.total_cmp(&b.0));
    assert!(
        along.iter().all(|(_, t)| *t > 300.0 && *t < 350.0),
        "{along:?}"
    );
    let (first, last) = (along[0].1, along[along.len() - 1].1);
    assert!(
        first + 2.0 < last,
        "{first} at the leading edge, {last} at the end"
    );
    let (mean, _) = report(&s, on("Wall temperature", "Plate/surface"));
    assert!(first < mean && mean < last, "{mean}");
    // the heat against the mean over a flat plate at the interface's mean temperature (Incropera
    // & DeWitt, Eq. 7.30: Nu = 0.664 Re^½ Pr^⅓), within the channel's confinement and the
    // coarse mesh (it comes out 14 % above)
    let h_plate = 0.664 * (0.2 * l / 1e-5f64).sqrt() * 0.01 / l;
    let estimate = h_plate * (mean - 300.0) * l * d;
    assert!(
        (into_fluid / estimate - 1.0).abs() < 0.35,
        "{into_fluid} W against {estimate} W"
    );
    assert!(solid.residual < 1e-5, "{}", solid.residual);
}

#[test]
fn solids_without_the_energy_equation_or_a_closed_part_are_plain_errors() {
    let mut st = setup("steady");
    st.apply(SetupEdit::SetEnergy {
        physics: "Still".into(),
        energy: None,
    })
    .unwrap();
    let e = FvSolver::with_solids(
        &st,
        "Gap",
        fluid_mesh(),
        SolidMeshes::Ready(vec![("Block".into(), solid_mesh())]),
    )
    .err()
    .unwrap();
    assert!(e.message.contains("energy"), "{e}");
    // the fluid mesh holds only one side of the block: its inside cannot be meshed from it
    assert!(FvSolver::new(&setup("steady"), "Gap", fluid_mesh()).is_err());
}

#[test]
fn a_case_without_solids_runs_as_before() {
    let mut st = setup("steady");
    st.apply(SetupEdit::Delete {
        kind: fluidcraft_case::setup::SetupKind::Solid,
        name: "Block".into(),
        region: None,
    })
    .unwrap();
    let s = FvSolver::new(&st, "Gap", fluid_mesh()).unwrap();
    assert!(s.cht().is_none());
    assert_eq!(s.fields().zones().len(), 1);
    assert!(!s.name().contains("conjugate"));
}
