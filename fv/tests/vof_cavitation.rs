// SPDX-License-Identifier: AGPL-3.0-or-later
//! Cavitation in the VOF solver (smoke tests; the validation cases are in
//! `validation/cavitation-*`).
//!
//! A small 2D venturi: water comes in at 4 m/s, the throat halves the channel, and the outlet is
//! at an absolute pressure low enough that the throat falls below the vapour pressure (the
//! cavitation number of the outlet against the throat speed is about 0.6). Vapour must form at
//! the throat, nowhere upstream, the liquid fraction must stay inside [0, 1], and the flow must
//! stay finite. With a high outlet pressure nothing may cavitate.
//!
//! `cargo test -p fluidcraft-fv --test vof_cavitation -- --nocapture` prints the numbers.

use fluidcraft_fv::ops::TimeScheme;
use fluidcraft_fv::vof::inter::Settings;
use fluidcraft_fv::vof::{Cavitation, FreeSurfaceBc, MassTransfer, Phases, TwoPhase};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::PatchKind;
use std::f64::consts::PI;

/// Channel height (half a symmetric venturi: the bottom is the symmetry plane).
const H: f64 = 0.05;
/// Inflow speed, m/s.
const U: f64 = 4.0;
/// Vapour pressure of water at 20 °C, Pa.
const PV: f64 = 2339.0;

/// Height of the channel at x: H, narrowing smoothly to H/2 at the throat (x = 0.25 m).
fn height(x: f64) -> f64 {
    if (0.15..=0.35).contains(&x) {
        H * (1.0 - 0.5 * (PI * (x - 0.15) / 0.2).sin().powi(2))
    } else {
        H
    }
}

/// The venturi with the outlet at absolute pressure `outlet`, filled with water and the
/// potential-flow velocity.
fn venturi(model: MassTransfer, outlet: f64) -> TwoPhase {
    let (nx, ny) = (40, 6);
    let len = 0.5;
    let mut mesh = BlockMesh::new_2d(nx, ny, [0.0, 0.0], [len, H], len / nx as f64)
        .side(0, "inlet", PatchKind::Patch)
        .side(1, "outlet", PatchKind::Patch)
        .side(2, "axis", PatchKind::Symmetry)
        .side(3, "wall", PatchKind::Wall)
        .build()
        .unwrap();
    let pts = mesh
        .points()
        .iter()
        .map(|p| [p[0], p[1] * height(p[0]) / H, p[2]])
        .collect();
    mesh.set_points(pts);
    let bcs = [
        (
            "inlet",
            FreeSurfaceBc::Inlet {
                velocity: [U, 0.0, 0.0],
                alpha: 1.0,
            },
        ),
        // gauge 0 at the outlet: the absolute pressure there is the reference pressure
        ("outlet", FreeSurfaceBc::Atmosphere(0.0)),
        ("axis", FreeSurfaceBc::Slip),
        ("wall", FreeSurfaceBc::Wall([0.0; 3])),
    ];
    let settings = Settings {
        // water and its vapour at 20 °C
        phases: Phases {
            rho_water: 998.2,
            rho_air: 0.0173,
            mu_water: 1.002e-3,
            mu_air: 9.73e-6,
        },
        gravity: [0.0; 3],
        time_scheme: TimeScheme::Euler,
        ..Settings::default()
    };
    let mut s = TwoPhase::new(FvMesh::new(mesh), &bcs, settings).unwrap();
    s.liquid_outside = true;
    s.cavitation = Some(Cavitation::new(model, PV, outlet, U, H, s.m.n_cells()));
    s.set_water(|_| true);
    s.set_velocity(|x| [U * H / height(x[0]), 0.0, 0.0]);
    s
}

struct Outcome {
    vapour: f64,
    vapour_upstream: f64,
    min_alpha: f64,
    max_alpha: f64,
    max_speed: f64,
    min_pressure: f64,
    /// Liquid volume error of the volume monitor, m³, and the part of it booked by keeping α
    /// inside [0, 1].
    volume_error: f64,
    clipped: f64,
}

fn run(model: MassTransfer, outlet: f64, steps: usize) -> Outcome {
    let mut s = venturi(model, outlet);
    let (mut min_alpha, mut max_alpha, mut max_speed) = (1.0f64, 0.0f64, 0.0f64);
    for _ in 0..steps {
        let dt = s.stable_dt(0.5, 0.5, 2e-4);
        let r = s.step(dt);
        min_alpha = min_alpha.min(r.alpha.min);
        max_alpha = max_alpha.max(r.alpha.max);
        max_speed = max_speed.max(r.max_speed);
        assert!(
            r.max_speed.is_finite(),
            "the flow blew up at t = {}",
            r.time
        );
    }
    let cc = s.m.mesh.cell_centres();
    let vol = s.m.mesh.cell_volumes();
    let vapour_upstream: f64 = (0..s.m.n_cells())
        .filter(|&c| cc[c][0] < 0.12)
        .map(|c| (1.0 - s.alpha.cells[c]) * vol[c])
        .sum();
    let cav = s.cavitation.as_ref().unwrap();
    let p_abs: Vec<f64> = s
        .pressure()
        .iter()
        .map(|p| p + cav.reference_pressure)
        .collect();
    let out = Outcome {
        vapour: Cavitation::vapour_volume(&s.m, &s.alpha.cells),
        vapour_upstream,
        min_alpha,
        max_alpha,
        max_speed,
        min_pressure: p_abs.iter().cloned().fold(f64::INFINITY, f64::min),
        volume_error: s.mass_error() * s.mass_monitor().0,
        clipped: cav.clipped,
    };
    println!(
        "{model:?}, outlet {outlet} Pa: vapour {:.3e} m³ ({:.2e} upstream), α in [{:.3e}, {:.6}], max |u| {:.2} m/s, min p {:.0} Pa, liquid volume error {:.2e} m³, clipped {:.2e} m³",
        out.vapour, out.vapour_upstream, out.min_alpha, out.max_alpha, out.max_speed, out.min_pressure, out.volume_error, out.clipped
    );
    out
}

#[test]
fn a_venturi_cavitates_at_the_throat_and_stays_bounded() {
    // ½ ρ U_throat² = ½ 998.2 · 8² ≈ 32 kPa: an outlet at 20 kPa absolute (σ ≈ 0.55 at the
    // throat speed) takes the throat far below the vapour pressure
    for model in [
        MassTransfer::schnerr_sauer(),
        MassTransfer::zwart(),
        MassTransfer::kunz(),
        MassTransfer::merkle(),
    ] {
        let o = run(model, 20e3, 60);
        // the volume of one throat cell is about 3e-6 m³ (per 12.5 mm of depth)
        assert!(
            o.vapour > 1e-7,
            "{model:?}: no vapour formed ({})",
            o.vapour
        );
        assert!(
            o.vapour_upstream < 1e-3 * o.vapour,
            "{model:?}: vapour upstream of the throat"
        );
        assert!(
            o.min_alpha >= -1e-9 && o.max_alpha <= 1.0 + 1e-9,
            "{model:?}: α out of bounds"
        );
        assert!(o.max_speed < 50.0, "{model:?}: speed {}", o.max_speed);
        assert!(
            o.min_pressure > -1e5,
            "{model:?}: pressure {}",
            o.min_pressure
        );
        // the liquid is conserved but for what keeping α inside [0, 1] booked, and that is a
        // small share of the vapour
        assert!(
            (o.volume_error - o.clipped).abs() < 1e-12,
            "{model:?}: liquid volume error {} m³",
            o.volume_error
        );
        assert!(
            o.clipped.abs() < 0.25 * o.vapour,
            "{model:?}: clipped {} m³",
            o.clipped
        );
    }
}

#[test]
fn a_venturi_at_high_pressure_does_not_cavitate() {
    // 200 kPa at the outlet: the throat stays well above the vapour pressure
    let o = run(MassTransfer::schnerr_sauer(), 200e3, 30);
    assert!(
        o.min_pressure > PV,
        "the throat fell to {} Pa",
        o.min_pressure
    );
    assert!(o.vapour < 1e-12, "vapour formed: {}", o.vapour);
    assert!(
        o.volume_error.abs() < 1e-15,
        "liquid volume error {} m³",
        o.volume_error
    );
}

/// The venturi as a case: the wind tunnel template with water, cavitation switched on with the
/// command layer's edit, built by the free-surface case builder and run through the `Solver`
/// interface the run engine uses.
#[test]
fn a_cavitating_case_builds_from_the_setup_and_reports_its_cavity() {
    use fluidcraft_case::setup::templates::wind_tunnel;
    use fluidcraft_case::setup::{
        material, Cavitation as CaseCavitation, Phases as CasePhases, SetupEdit, Turbulence,
    };
    use fluidcraft_case::{ReportQuantity, ReportSpec, Severity, Solver};
    use fluidcraft_fv::vof::case::{check, free_surface_run};

    let mut setup = wind_tunnel("venturi.stl".into(), 1.0, U, material("Water").unwrap());
    let cav = CaseCavitation {
        reference_pressure: 20e3,
        ..CaseCavitation::default()
    };
    let done = setup
        .apply(SetupEdit::SetCavitation {
            physics: "Fluid".into(),
            cavitation: Some(cav),
        })
        .unwrap();
    assert!(
        done.changes.iter().any(|c| c.field == "phases"),
        "{:?}",
        done.changes
    );
    // the wind tunnel template is LES, which the free-surface solver does not run (the case
    // check `physics.free_surface_turbulence` says so): the venturi takes k-ω SST
    setup
        .apply(SetupEdit::SetPhysics {
            name: "Fluid".into(),
            time: None,
            turbulence: Some(Turbulence::KOmegaSst),
            wall_treatment: None,
            gravity: None,
            gravity_off: false,
            phases: None,
            initial: None,
            equation_of_state: None,
            reference_pressure: None,
        })
        .unwrap();
    let phys = setup.physics.by_name("Fluid").unwrap();
    assert!(matches!(&phys.phases, CasePhases::FreeSurface { gas, .. } if gas == "Water vapour"));
    assert!(
        phys.gravity.is_none(),
        "cavitation does not force gravity on"
    );
    let cv = phys.cavitation.as_ref().unwrap();
    assert_eq!(
        (cv.vapour_pressure.value, cv.reference_speed.value),
        (2339.2, U)
    );
    let case_issues: Vec<String> = setup
        .issues()
        .into_iter()
        .filter(|i| i.severity == Severity::Error)
        .map(|i| i.rule)
        .collect();
    assert!(
        !case_issues
            .iter()
            .any(|r| r.starts_with("cavitation.") || r == "physics.vof_gravity" || r == "physics.free_surface_turbulence"),
        "{case_issues:?}"
    );

    // the venturi with the template's surface names: the curved side is the part's surface
    let (nx, ny, len) = (40, 6, 0.5);
    let mut mesh = BlockMesh::new_2d(nx, ny, [0.0, 0.0], [len, H], len / nx as f64)
        .side(0, "domain/x-", PatchKind::Patch)
        .side(1, "domain/x+", PatchKind::Patch)
        .side(2, "domain/y-", PatchKind::Patch)
        .side(3, "Part/surface", PatchKind::Wall)
        .build()
        .unwrap();
    let pts = mesh
        .points()
        .iter()
        .map(|p| [p[0], p[1] * height(p[0]) / H, p[2]])
        .collect();
    mesh.set_points(pts);
    let (mut run, names) = free_surface_run(&setup, "Tunnel", mesh).unwrap();
    let note = names.cavitation_note.clone().unwrap();
    // σ = (20000 − 2339.2) / (½ 998.2 · 4²), at the inlet speed (0.55 at the throat's 8 m/s)
    assert!(note.contains("σ = 2.212"), "{note}");
    assert!(
        run.name().contains("cavitation") && run.name().contains("σ = 2.212"),
        "{}",
        run.name()
    );
    assert!(
        run.solver.alpha.cells.iter().all(|&a| a == 1.0),
        "starts full of liquid"
    );
    // the physics' k-ω SST runs in the cavitating mixture
    assert!(run.solver.turbulence.is_some() && names.turbulence_note.is_none());
    assert!(run.name().contains("k-ω SST"), "{}", run.name());
    let errors: Vec<String> = check(&run, &names)
        .into_iter()
        .filter(|i| i.severity == Severity::Error)
        .map(|i| i.rule)
        .collect();
    assert!(errors.is_empty(), "{errors:?}");
    let field_names: Vec<String> = run.fields().names(0).into_iter().map(|f| f.name).collect();
    for f in ["Vapour fraction", "Mass transfer rate", "Absolute pressure", "Turbulent viscosity"] {
        assert!(field_names.iter().any(|n| n == f), "{f} in {field_names:?}");
    }
    let mut cavity = 0.0;
    for _ in 0..40 {
        let dt = run.max_dt().unwrap().min(2e-4);
        run.begin_step(dt).unwrap();
        run.outer_iter(&[]).unwrap();
        let info = run.end_step().unwrap();
        cavity = info
            .residuals
            .iter()
            .find(|r| r.field == "vapour volume")
            .unwrap()
            .value;
    }
    let spec = ReportSpec {
        id: "cavity".into(),
        quantity: ReportQuantity::VolumeIntegral {
            field: "Vapour fraction".into(),
            zone: None,
            component: 0,
        },
    };
    let sample = run.sample(&[spec]).pop().unwrap();
    println!(
        "case venturi: {note}; cavity {cavity:.3e} m³ after {:.4} s",
        run.time()
    );
    assert_eq!(sample.unit, "m³");
    assert!((sample.value - cavity).abs() <= 1e-12 * cavity.max(1e-30));
    assert!(cavity > 1e-7, "no cavity: {cavity}");
    let p_abs = run.fields().cell_values(0, "Absolute pressure").unwrap();
    let min = p_abs.iter().cloned().fold(f64::INFINITY, f64::min);
    assert!(
        min > 2000.0 && min < 2400.0,
        "the cavity holds the vapour pressure: {min}"
    );
}
