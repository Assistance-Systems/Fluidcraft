// SPDX-License-Identifier: AGPL-3.0-or-later
//! Three immiscible fluids on the VOF solver (smoke tests; the validation cases are in
//! `validation/vof-three-layer-column` and `validation/vof-three-phase-dam-break`).
//!
//! * A closed column of water under oil under air at rest must stay at rest, with the exact
//!   hydrostatic pressure of the three layers, p(y) = p_top + ∫ ρ g dz: with the layers on cell
//!   faces, and with them cutting cells (the pressure is then exact in every cell the layers do
//!   not cut, since a cut cell carries the weight of exactly what it holds).
//! * A dam break of a water column and an oil column side by side in air: the fractions must
//!   sum to one to round-off at every step, and every fluid's volume must be kept while they
//!   fall and spread.
//!
//! `cargo test -p fluidcraft-fv --test vof_multiphase -- --nocapture` prints the numbers.

use fluidcraft_fv::vof::inter::Settings;
use fluidcraft_fv::vof::{Fluid, FreeSurfaceBc, Multiphase, Region, TwoPhase};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::PatchKind;

const G: f64 = 9.81;
const UP: [f64; 3] = [0.0, 1.0, 0.0];

/// Water, a light oil and air (densities and viscosities at about 20 °C).
fn fluids() -> Vec<Fluid> {
    vec![
        Fluid {
            name: "Water".into(),
            rho: 998.2,
            mu: 1.002e-3,
        },
        Fluid {
            name: "Oil".into(),
            rho: 850.0,
            mu: 0.03,
        },
        Fluid {
            name: "Air".into(),
            rho: 1.204,
            mu: 1.813e-5,
        },
    ]
}

/// A closed 2D box of `w` × `h` m and `nx` × `ny` cells, gravity down y, holding the three
/// fluids (all air until they are placed).
fn closed_box(nx: usize, ny: usize, w: f64, h: f64) -> TwoPhase {
    let mesh = BlockMesh::new_2d(nx, ny, [0.0, 0.0], [w, h], w / nx as f64)
        .side(0, "walls", PatchKind::Wall)
        .side(1, "walls", PatchKind::Wall)
        .side(2, "walls", PatchKind::Wall)
        .side(3, "walls", PatchKind::Wall)
        .build()
        .unwrap();
    let bcs = [("walls", FreeSurfaceBc::Wall([0.0; 3]))];
    let settings = Settings {
        gravity: [0.0, -G, 0.0],
        // the level-surface gravity term knows two fluids only
        level_gravity: false,
        ..Settings::default()
    };
    let mut s = TwoPhase::new(FvMesh::new(mesh), &bcs, settings).unwrap();
    let mp = Multiphase::new(&s.m, &s.alpha, fluids()).unwrap();
    s.settings.phases = mp.phases();
    s.multiphase = Some(mp);
    s
}

/// The weight of the column above height `y` per unit area, ∫_y^h ρ g dz, for water below
/// `water`, oil up to `oil` and air above, in a box of height `h`.
fn weight(y: f64, water: f64, oil: f64, h: f64) -> f64 {
    let f = fluids();
    let layer = |lo: f64, hi: f64, rho: f64| (hi.min(h) - lo.max(y)).max(0.0) * rho * G;
    layer(f64::NEG_INFINITY, water, f[0].rho)
        + layer(water, oil, f[1].rho)
        + layer(oil, h, f[2].rho)
}

/// Water up to `water` m, oil up to `oil` m and air above, at rest, for `steps` steps of 10 ms:
/// returns the largest speed and the largest pressure error of the cells the layers do not cut.
fn column(water: f64, oil: f64, steps: usize) -> (f64, f64) {
    let (h, ny) = (1.0, 20);
    let mut s = closed_box(2, ny, 0.1, h);
    let mp = s.multiphase.as_mut().unwrap();
    mp.place(
        &s.m,
        0,
        &Region::Layer {
            up: UP,
            from: -1.0,
            to: water,
        },
    );
    mp.place(
        &s.m,
        1,
        &Region::Layer {
            up: UP,
            from: water,
            to: oil,
        },
    );
    s.start_multiphase();
    let volumes = s.multiphase.as_ref().unwrap().volumes(&s.m);
    for _ in 0..steps {
        s.step(0.01);
        let mp = s.multiphase.as_ref().unwrap();
        assert!(mp.sum_error() < 1e-14, "Σβ − 1 = {}", mp.sum_error());
    }
    let mp = s.multiphase.as_ref().unwrap();
    for (v, v0) in mp.volumes(&s.m).iter().zip(&volumes) {
        assert!((v - v0).abs() < 1e-12, "{v} {v0}");
    }
    let speed = (0..s.m.n_cells())
        .map(|c| (0..3).map(|i| s.u[i].cells[c].powi(2)).sum::<f64>().sqrt())
        .fold(0.0, f64::max);
    // the pressure against the exact hydrostatic profile, with the top cell (air) as the datum
    let p = s.pressure();
    let cc = s.m.mesh.cell_centres();
    let top = (0..s.m.n_cells())
        .max_by(|&a, &b| cc[a][1].total_cmp(&cc[b][1]))
        .unwrap();
    let dy = h / ny as f64;
    let cut = |y: f64| {
        [water, oil]
            .iter()
            .any(|l| (y - l).abs() < 0.5 * dy - 1e-12)
    };
    let worst = (0..s.m.n_cells())
        .filter(|&c| !cut(cc[c][1]))
        .map(|c| {
            let exact = weight(cc[c][1], water, oil, h) - weight(cc[top][1], water, oil, h);
            (p[c] - p[top] - exact).abs()
        })
        .fold(0.0, f64::max);
    println!("layers at {water} and {oil} m: largest speed {speed:.3e} m/s, pressure error {worst:.3e} Pa");
    (speed, worst)
}

#[test]
fn three_layer_column_on_cell_faces_stays_at_rest_with_hydrostatic_pressure() {
    let (speed, worst) = column(0.3, 0.6, 20);
    assert!(speed < 1e-8, "{speed}");
    // ρ g h of the column is about 5.5 kPa
    assert!(worst < 1e-6, "{worst}");
}

#[test]
fn three_layer_column_cutting_cells_stays_at_rest_with_hydrostatic_pressure() {
    let (speed, worst) = column(0.33, 0.62, 20);
    assert!(speed < 1e-8, "{speed}");
    assert!(worst < 1e-6, "{worst}");
}

#[test]
fn three_fluid_dam_break_keeps_every_fluid_and_the_fractions_sum_to_one() {
    // a water column and an oil column side by side against the left wall, air elsewhere
    let (w, h) = (0.6, 0.4);
    let mut s = closed_box(24, 16, w, h);
    let mp = s.multiphase.as_mut().unwrap();
    mp.place(
        &s.m,
        0,
        &Region::Box {
            min: [0.0, 0.0, -1.0],
            max: [0.15, 0.3, 1.0],
        },
    );
    mp.place(
        &s.m,
        1,
        &Region::Box {
            min: [0.15, 0.0, -1.0],
            max: [0.3, 0.3, 1.0],
        },
    );
    s.start_multiphase();
    let domain = w * h * (w / 24.0);
    let mut worst_sum: f64 = 0.0;
    for _ in 0..60 {
        let r = s.step(2e-3);
        assert!(
            r.alpha.min >= -1e-12 && r.alpha.max <= 1.0 + 1e-12,
            "{:?}",
            r.alpha
        );
        let mp = s.multiphase.as_ref().unwrap();
        worst_sum = worst_sum.max(mp.sum_error());
        assert!(mp
            .fractions
            .iter()
            .all(|f| f.cells.iter().all(|&b| (-1e-12..=1.0 + 1e-12).contains(&b))));
    }
    let mp = s.multiphase.as_ref().unwrap();
    let errors = mp.volume_errors(&s.m);
    // the fastest liquid (the air the liquids push away can be faster)
    let air = &mp.fractions[2].cells;
    let speed = (0..s.m.n_cells())
        .filter(|&c| air[c] < 0.5)
        .map(|c| (0..3).map(|i| s.u[i].cells[c].powi(2)).sum::<f64>().sqrt())
        .fold(0.0, f64::max);
    let sci = |v: &[f64]| {
        v.iter()
            .map(|x| format!("{x:.1e}"))
            .collect::<Vec<_>>()
            .join(", ")
    };
    println!(
        "Σβ − 1 at most {worst_sum:.1e}; volume errors {}, scaled back {} m³; liquid speed {speed:.3} m/s",
        sci(&errors),
        sci(&mp.clipped)
    );
    assert!(worst_sum < 1e-14, "{worst_sum}");
    // the liquids are kept exactly but for what overlapping fractions gave back (booked), and
    // that is round-off and the pressure solver's tolerance
    for k in 0..2 {
        assert!(
            (errors[k] + mp.clipped[k] / domain).abs() < 1e-12,
            "{k}: {errors:?} {:?}",
            mp.clipped
        );
        assert!(errors[k].abs() < 1e-6, "{k}: {errors:?}");
    }
    assert!(errors[2].abs() < 1e-6, "{errors:?}");
    // they fell: after 0.12 s the liquids move at about g t ≈ 1 m/s
    assert!(speed > 0.3 && speed < 3.0, "{speed}");
}

/// Three layers as a case: the wind tunnel template with water, oil added with the command
/// layer's edit, calm water to 0.3 m and an oil layer to 0.6 m in a box closed by the
/// template's slip tunnel sides; built by the free-surface case builder and run through the
/// `Solver` interface the run engine uses.
#[test]
fn three_layers_build_from_the_setup_and_stay_at_rest() {
    use fluidcraft_case::setup::templates::wind_tunnel;
    use fluidcraft_case::setup::{material, Material, Multiphase as CaseMultiphase, SetupEdit};
    use fluidcraft_case::setup::{Phases as CasePhases, STANDARD_GRAVITY};
    use fluidcraft_case::{Severity, Solver};
    use fluidcraft_fv::vof::case::{check, free_surface_run};
    use serde_json::json;

    let mut setup = wind_tunnel("tank.stl".into(), 1.0, 1.0, material("Water").unwrap());
    let oil = Material {
        name: "Oil".into(),
        density: 850.0,
        viscosity: 0.03,
        thermal: None,
        sutherland: None,
        vapour_pressure: None,
        non_newtonian: None,
        phase_change: None,
        laws: Default::default(),
        provenance: Default::default(),
    };
    setup
        .apply(SetupEdit::AddMaterial { material: oil })
        .unwrap();
    setup
        .apply(SetupEdit::SetMultiphase {
            physics: "Fluid".into(),
            multiphase: Some(CaseMultiphase::layer("Oil", 0.3, 0.6)),
            liquid: None,
            gas: None,
        })
        .unwrap();
    let edit = json!({"command": "physics.set", "name": "Fluid", "turbulence": "laminar",
        "initial": {"type": "calm_water", "level": 0.3}});
    setup.apply(serde_json::from_value(edit).unwrap()).unwrap();
    let phys = setup.physics.by_name("Fluid").unwrap();
    assert!(
        matches!(&phys.phases, CasePhases::FreeSurface { liquid, gas, .. } if liquid == "Water" && gas == "Air")
    );
    assert_eq!(
        phys.gravity,
        Some(STANDARD_GRAVITY),
        "a free surface brings gravity"
    );
    let rules: Vec<String> = setup.issues().into_iter().map(|i| i.rule).collect();
    assert!(
        !rules.iter().any(|r| r.starts_with("multiphase.")),
        "{rules:?}"
    );

    // a 0.4 m × 1 m tank, 2D in x and z, with the template's tunnel sides all round
    let mesh = BlockMesh::new([4, 1, 20], [0.0, 0.0, 0.0], [0.4, 0.1, 1.0])
        .side(0, "domain/y-", PatchKind::Patch)
        .side(1, "domain/y+", PatchKind::Patch)
        .side(2, "front", PatchKind::Empty)
        .side(3, "back", PatchKind::Empty)
        .side(4, "domain/z-", PatchKind::Patch)
        .side(5, "domain/z+", PatchKind::Patch)
        .build()
        .unwrap();
    let (mut run, names) = free_surface_run(&setup, "Tunnel", mesh).unwrap();
    assert!(run.name().contains("3 fluids"), "{}", run.name());
    let s = &run.solver;
    assert!(!s.level_gravity());
    let v = s.multiphase.as_ref().unwrap().volumes(&s.m);
    let want = [0.012, 0.012, 0.016];
    assert!((0..3).all(|k| (v[k] - want[k]).abs() < 1e-12), "{v:?}");
    let errors: Vec<String> = check(&run, &names)
        .into_iter()
        .filter(|i| i.severity == Severity::Error)
        .map(|i| i.rule)
        .collect();
    assert!(errors.is_empty(), "{errors:?}");
    let fields: Vec<String> = run.fields().names(0).into_iter().map(|f| f.name).collect();
    for f in [
        "Volume fraction of Water",
        "Volume fraction of Oil",
        "Volume fraction of Air",
    ] {
        assert!(fields.iter().any(|n| n == f), "{f} in {fields:?}");
    }
    let mut oil_error = f64::NAN;
    for _ in 0..10 {
        run.begin_step(0.01).unwrap();
        run.outer_iter(&[]).unwrap();
        let info = run.end_step().unwrap();
        oil_error = info
            .residuals
            .iter()
            .find(|r| r.field == "oil volume error")
            .unwrap()
            .value;
    }
    let s = &run.solver;
    let speed = (0..s.m.n_cells())
        .map(|c| (0..3).map(|i| s.u[i].cells[c].powi(2)).sum::<f64>().sqrt())
        .fold(0.0, f64::max);
    println!(
        "case tank: {}; largest speed {speed:.2e} m/s, oil volume error {oil_error:.1e}",
        run.name()
    );
    assert!(speed < 1e-8, "{speed}");
    assert!(oil_error < 1e-12, "{oil_error}");
    // the liquid surface: everything but the air
    let liquid = run.fields().cell_values(0, "Water fraction").unwrap();
    let air = run
        .fields()
        .cell_values(0, "Volume fraction of Air")
        .unwrap();
    assert!(liquid
        .iter()
        .zip(air.iter())
        .all(|(l, a)| (l + a - 1.0).abs() < 1e-15));
}
