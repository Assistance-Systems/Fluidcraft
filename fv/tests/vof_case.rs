// SPDX-License-Identifier: AGPL-3.0-or-later
//! The free-surface solver built from a case: the free-fall lifeboat template's sea (open sea
//! with damping on the sides, slip sea floor, open top, calm water at z = 0) on a plain box
//! mesh, and the preflight fixes pointing at the case's nodes and commands.

use fluidcraft_case::setup::templates::{free_fall_lifeboat, Lifeboat};
use fluidcraft_case::setup::{Part, Setup, Turbulence};
use fluidcraft_case::solver::Solver;
use fluidcraft_fv::vof::case::{check, free_surface_run};
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::{PatchKind, PolyMesh};

fn template() -> Setup {
    free_fall_lifeboat(&Lifeboat {
        hull: "hull.stl".into(),
        scale: 1.0,
        mass: 14000.0,
        cg: [0.0, 0.0, 6.0],
        inertia: [2e4, 1e5, 1e5],
        drop_height: 20.0,
        ramp_angle: 35f64.to_radians(),
        slide_length: 6.0,
        water: "Sea water".into(),
        hull_length: None,
    })
}

/// A 40 m × 40 m × 16 m box (z from −8 to 8) with the template's domain surface names.
fn sea_box(n: [usize; 3]) -> PolyMesh {
    BlockMesh::new(n, [-20.0, -20.0, -8.0], [20.0, 20.0, 8.0])
        .side(0, "domain/x-", PatchKind::Patch)
        .side(1, "domain/x+", PatchKind::Patch)
        .side(2, "domain/y-", PatchKind::Patch)
        .side(3, "domain/y+", PatchKind::Patch)
        .side(4, "domain/z-", PatchKind::Wall)
        .side(5, "domain/z+", PatchKind::Patch)
        .build()
        .unwrap()
}

#[test]
fn lifeboat_template_sea_starts_calm() {
    let setup = template();
    let (mut run, names) = free_surface_run(&setup, "Sea", sea_box([20, 20, 16])).unwrap();
    let s = &run.solver;
    // Calm water to z = 0: half the box.
    let v = s.water_volume();
    assert!((v / (40.0 * 40.0 * 8.0) - 1.0).abs() < 1e-12, "water volume {v}");
    assert_eq!(s.damping_zones.len(), 4, "one damping zone per open side");
    assert_eq!(names.calm_level, Some(0.0));
    assert!((s.settings.phases.rho_water - 1025.0).abs() < 30.0, "sea water");
    let mut umax: f64 = 0.0;
    for _ in 0..20 {
        umax = umax.max(run.solver.step(0.02).max_speed);
    }
    println!(
        "template sea on a 20 x 20 x 16 box: max |u| over 0.4 s {umax:.2e} m/s, water volume error {:.1e}",
        run.solver.mass_error()
    );
    assert!(umax < 1e-3, "calm sea moves at {umax} m/s");
    assert!(run.solver.mass_error().abs() < 1e-9);
    // The whole-domain motion follows the free body.
    assert!(run.motion.is_some());
    // The template's turbulence model is k-ω SST, but this sea has no no-slip wall (the floor is
    // slip, the hull is not meshed): there is no wall distance to measure, so the run stays
    // laminar and says so.
    assert_eq!(setup.physics.get(0).unwrap().turbulence, Turbulence::KOmegaSst);
    assert!(run.solver.turbulence.is_none() && !run.solver.has_wall());
    let note = names.turbulence_note.as_deref().expect("a note says why the run is laminar");
    assert!(note.contains("k-ω SST") && note.contains("laminar") && note.contains("no-slip wall"), "{note}");
    assert!(!run.name().contains("SST"), "{}", run.name());
}

/// The boat falls towards calm water and takes the whole sea region along with it (the automatic
/// choice). The sea has to stand still until the hull reaches it. The sea floor went with the boat
/// and drew the sea down at the boat's speed, so the hull met water that already ran away from it,
/// and the loads came out four to nine times too small in the impact and three times too high after it.
#[test]
fn the_sea_stands_still_while_the_boat_falls_towards_it() {
    use fluidcraft_case::motion::RigidBodyState;
    let setup = template();
    let (mut run, names) = free_surface_run(&setup, "Sea", sea_box([20, 20, 16])).unwrap();
    let (dt, velocity, start) = (0.01, [5.0, 0.0, -6.0], setup.bodies.get(0).unwrap().cg);
    let (mut fastest, mut deepest) = (0.0f64, 0.0f64);
    for k in 1..=20 {
        run.begin_step(dt).unwrap();
        let t = k as f64 * dt;
        let boat = RigidBodyState { pos: [0, 1, 2].map(|i| start[i] + velocity[i] * t), vel: velocity, ..Default::default() };
        for _ in 0..2 {
            run.outer_iter(&[boat]).unwrap();
        }
        run.end_step().unwrap();
        let s = &run.solver;
        for c in (0..s.m.n_cells()).filter(|&c| s.alpha.cells[c] > 0.5) {
            fastest = fastest.max((0..3).map(|i| s.u[i].cells[c].powi(2)).sum::<f64>().sqrt());
        }
        deepest = s.m.mesh.points().iter().map(|p| p[2]).fold(f64::INFINITY, f64::min);
    }
    println!("boat falling at 6 m/s for 0.2 s: the mesh's floor went from -8 to {deepest:.2} m, the water moves at {fastest:.2e} m/s at most");
    assert!((deepest + 9.2).abs() < 1e-9, "the mesh goes with the boat: {deepest}");
    // (11 m/s with a floor that goes with the boat; the little that is left comes from the air, whose open top does)
    assert!(fastest < 0.05, "the falling boat moves the sea at {fastest} m/s before it is there");
    // the preflight has nothing to say about the floor: no wave leaves there
    let issues = check(&run, &names);
    assert!(issues.iter().all(|i| !i.node.0.contains("Sea floor") && !i.node.0.contains("domain/z-")), "{issues:?}");
}

#[test]
fn preflight_fixes_point_at_the_case() {
    // Template damping (one 9.8 m wavelength) on 2 m cells: about 5 cells, too short.
    let setup = template();
    let (run, names) = free_surface_run(&setup, "Sea", sea_box([20, 20, 8])).unwrap();
    let issues = check(&run, &names);
    let short = issues
        .iter()
        .find(|i| i.rule == "vof.damping.too_short")
        .expect("too-short zone");
    assert_eq!(short.node.0, "regions/Sea/Open sea/damping");
    let fix = short.fix.as_ref().unwrap();
    assert_eq!(fix.command, "value.reset");
    assert_eq!(fix.params["field"], "length");
    // Without damping: the open sides reflect waves; the fix switches it on.
    let mut setup = template();
    let r = setup.regions.0.iter_mut().find(|r| r.name == "Sea").unwrap();
    for b in r.boundaries.0.iter_mut() {
        b.damping = None;
    }
    let (run, names) = free_surface_run(&setup, "Sea", sea_box([20, 20, 8])).unwrap();
    let issues = check(&run, &names);
    let open = issues
        .iter()
        .find(|i| i.rule == "vof.outlet.no_damping")
        .expect("no damping");
    assert_eq!(
        issues.iter().filter(|i| i.rule == "vof.outlet.no_damping").count(),
        1,
        "one warning per boundary"
    );
    assert_eq!(open.node.0, "regions/Sea/Open sea");
    let fix = open.fix.as_ref().unwrap();
    assert_eq!(fix.command, "boundary.set");
    assert_eq!(fix.params["name"], "Open sea");
    assert_eq!(fix.params["damping"], true);
    for i in &issues {
        println!("{:?} {} [{}] {}", i.severity, i.node.0, i.rule, i.message);
    }
}

/// The lifeboat sea with regular waves coming in from x−: a wave inlet with a forcing zone,
/// absorbing zones on the other open sides sized from the wave length, and the domain starting
/// with the waves in it.
#[test]
fn sea_with_waves_from_the_case() {
    use fluidcraft_case::setup::{Boundary, BoundaryKind, SetupEdit, Waves};
    let mut setup = template();
    setup
        .apply(SetupEdit::SetWaves {
            physics: setup.physics.get(0).unwrap().name.clone(),
            waves: Some(Waves::regular(1.0, 6.0)),
        })
        .unwrap();
    setup
        .apply(SetupEdit::SetBoundary {
            region: "Sea".into(),
            name: "Open sea".into(),
            kind: None,
            surfaces: Some(vec!["domain/x+".into(), "domain/y-".into(), "domain/y+".into()]),
            damping: Some(true),
        })
        .unwrap();
    let mut inlet = Boundary {
        name: "Waves in".into(),
        group: None,
        surfaces: vec!["domain/x-".into()],
        kind: BoundaryKind::WaveInlet,
        damping: None,
        turbulence: None,
        thermal: None,
        scalars: vec![],
        wind: None,
        profile: None,
        functions: vec![],
        tables: Default::default(),
        radiation: None,
        solar: None,
        motion: None,
        particles: None,
        species: vec![],
        mass_flow: None,
        roughness: None,
        earlier: vec![],
        dispersed: None,
        contact_angle: None,
        water_level: None,
        eulerian: None,
        backflow: Default::default(),
        target_mass_flow: None,
        thin_wall: None,
        provenance: Default::default(),
        direction_frame: None,
    };
    inlet.damping = Some(fluidcraft_case::setup::Damping::auto());
    setup
        .apply(SetupEdit::AddBoundary {
            region: "Sea".into(),
            boundary: inlet,
        })
        .unwrap();
    setup.refresh_auto();
    assert!(
        setup.issues().iter().all(|i| !i.rule.starts_with("waves.")),
        "{:?}",
        setup.issues()
    );
    // Zones follow the wave: λ ≈ 46 m at 8 m depth for T = 6 s... the box here is 8 m deep.
    let r = setup.regions.by_name("Sea").unwrap();
    let zone = |b: &str| r.boundaries.by_name(b).unwrap().damping.as_ref().unwrap().length.value;
    let lambda = setup
        .physics
        .get(0)
        .unwrap()
        .waves
        .as_ref()
        .unwrap()
        .wave_length(r.sea_mesh.as_ref().map(|m| m.domain_depth.value), 9.80665);
    assert!((zone("Waves in") / lambda - 1.0).abs() < 1e-9 && (zone("Open sea") / lambda - 2.0).abs() < 1e-9);
    let (mut run, names) = free_surface_run(&setup, "Sea", sea_box([40, 4, 32])).unwrap();
    assert_eq!(run.solver.forcing_zones.len(), 4, "a forcing zone per open side");
    assert!(run.solver.damping_zones.is_empty());
    let w = names.waves.clone().expect("waves");
    println!(
        "waves from the case: {}",
        names.wave_note.as_deref().unwrap_or("theory set by the user")
    );
    // The domain starts with the waves: a crest at the origin (x = 0).
    let probe = fluidcraft_fv::vof::WaveProbe::new(&run.solver.m, [0.5, 0.0, 0.0], [0.0, 0.0, 1.0]).unwrap();
    let h0 = probe.surface(&run.solver);
    assert!(
        (h0 - w.surface([0.5, 0.0, 0.0], 0.0)).abs() < 0.1,
        "surface at the origin {h0}"
    );
    for _ in 0..10 {
        let dt = run.solver.stable_dt(0.5, 0.25, 0.02);
        run.solver.step(dt);
    }
    assert!(
        run.solver.mass_error().abs() < 1e-9,
        "volume balance {}",
        run.solver.mass_error()
    );
}

/// The lifeboat sea with a pier footing for its floor; `wall` adds a boundary on the footing (a
/// no-slip wall, or a slip one), without it the footing is a part's surface no boundary takes.
fn pier_sea(wall: Option<bool>) -> Setup {
    let mut setup = template();
    setup.parts.0.push(Part {
        name: "Pier".into(),
        file: "pier.stl".into(),
        scale: 1.0,
        surfaces: vec!["Footing".into()],
        provenance: Default::default(),
    });
    if let Some(slip) = wall {
        let r = setup.regions.0.iter_mut().find(|r| r.name == "Sea").unwrap();
        r.boundaries.0.push(
            serde_json::from_value(serde_json::json!(
                {"name": "Pier", "surfaces": ["Pier/Footing"], "type": "wall", "slip": slip}
            ))
            .unwrap(),
        );
    }
    setup
}

/// A 40 m × 40 m × 16 m box with the pier footing for its floor.
fn pier_mesh(n: [usize; 3]) -> PolyMesh {
    BlockMesh::new(n, [-20.0, -20.0, -8.0], [20.0, 20.0, 8.0])
        .side(0, "domain/x-", PatchKind::Patch)
        .side(1, "domain/x+", PatchKind::Patch)
        .side(2, "domain/y-", PatchKind::Patch)
        .side(3, "domain/y+", PatchKind::Patch)
        .side(4, "Pier/Footing", PatchKind::Wall)
        .side(5, "domain/z+", PatchKind::Patch)
        .build()
        .unwrap()
}

/// A part's surface that no boundary takes is a no-slip wall, as the case check says (rule
/// `boundary.default_wall`): the same as a wall boundary on it, and not a slip wall. The solver
/// used to stop: "mesh surface Pier/Footing has no boundary condition".
#[test]
fn a_part_surface_no_boundary_takes_is_a_no_slip_wall() {
    let sea = pier_sea;
    let issues = sea(None).issues();
    assert!(
        issues
            .iter()
            .any(|i| i.rule == "boundary.default_wall" && i.message.contains("Pier/Footing")),
        "{issues:?}"
    );
    let mesh = pier_mesh([10, 10, 8]);
    // a current along the footing for a few steps: the velocity next to it tells the walls apart
    let flow = |setup: Setup| -> Vec<f64> {
        let (mut run, names) = free_surface_run(&setup, "Sea", mesh.clone()).unwrap();
        let footing = names.boundary_of_patch.iter().find(|(p, _)| p == "Pier/Footing").unwrap();
        let named = setup.regions.by_name("Sea").unwrap().boundaries.by_name("Pier").is_some();
        assert_eq!(footing.1, if named { "Pier" } else { "Pier/Footing" });
        run.solver.set_velocity(|_| [1.0, 0.0, 0.0]);
        for _ in 0..3 {
            run.solver.step(0.05);
        }
        run.solver.u[0].cells.clone()
    };
    let bare = flow(sea(None));
    let no_slip = flow(sea(Some(false)));
    let slip = flow(sea(Some(true)));
    let diff = |a: &[f64], b: &[f64]| a.iter().zip(b).map(|(x, y)| (x - y).abs()).fold(0.0, f64::max);
    assert!(diff(&bare, &no_slip) < 1e-12, "{}", diff(&bare, &no_slip));
    // the wall's friction slows the current next to it; a slip wall would not (about 3e-4 m/s
    // after three steps on these 4 m cells, far above round-off)
    assert!(diff(&bare, &slip) > 1e-6, "{}", diff(&bare, &slip));
}

/// The template's turbulence model, k-ω SST, runs in the free-surface solver built from the case
/// when the mesh has a no-slip wall: the run has its eddy viscosity and k, its y+ on the wall and
/// its name says so. (It used to be built laminar whatever the physics said.)
#[test]
fn k_omega_sst_from_the_case_runs_in_the_free_surface_solver() {
    let setup = pier_sea(None);
    let physics = setup.physics.get(0).unwrap();
    assert_eq!(physics.turbulence, Turbulence::KOmegaSst);
    let nu = setup.material("Sea water").map(|m| m.viscosity / m.density).unwrap();
    let (mut run, names) = free_surface_run(&setup, "Sea", pier_mesh([10, 10, 8])).unwrap();
    assert_eq!(names.turbulence_note, None);
    assert!(run.solver.has_wall());
    assert!(run.solver.turbulence.is_some(), "the physics says k-ω SST, the run must have it");
    assert!(run.name().contains("k-ω SST"), "{}", run.name());
    // a current along the footing for a few steps
    run.solver.set_velocity(|_| [1.0, 0.0, 0.0]);
    for _ in 0..5 {
        run.solver.step(0.05);
    }
    let fields: Vec<String> = run.fields().names(0).into_iter().map(|f| f.name).collect();
    for f in ["Turbulent viscosity", "Turbulent kinetic energy", "Wall y+"] {
        assert!(fields.iter().any(|n| n == f), "{f} missing from {fields:?}");
    }
    let nut = run.fields().cell_values(0, "Turbulent viscosity").unwrap();
    let ratio_max = nut.iter().copied().fold(0.0, f64::max) / nu;
    let k = run.fields().cell_values(0, "Turbulent kinetic energy").unwrap();
    println!("k-ω SST from the case: max ν_t/ν {ratio_max:.2}, max k {:.3e} m²/s²", k.iter().copied().fold(0.0, f64::max));
    assert!(nut.iter().chain(k.iter()).all(|v| v.is_finite() && *v >= 0.0), "ν_t and k must stay finite and not negative");
    assert!(ratio_max > 1.0 && ratio_max < 1e4, "max ν_t/ν {ratio_max}");
    // the wall's y+ is a boundary field: on the footing and nowhere else
    assert!(run.fields().boundary_names(0).iter().any(|f| f.name == "Wall y+"));
    let y = run.fields().boundary_values(0, "Wall y+").unwrap();
    let footing = run.solver.m.mesh.patch("Pier/Footing").unwrap();
    let ni = run.solver.m.n_internal();
    assert!(footing.faces().all(|f| y[f - ni].is_finite() && y[f - ni] > 0.0), "{y:?}");
    assert_eq!(y.iter().filter(|v| v.is_finite()).count(), footing.len);
    // and a cell field: in the cells that own a footing face, the largest y+ of those faces,
    // and NaN in every other cell
    let info = run.fields().names(0).into_iter().find(|f| f.name == "Wall y+").expect("the cell field is listed");
    assert_eq!((info.unit.as_str(), info.components), ("", 1));
    let cell_y = run.fields().cell_values(0, "Wall y+").unwrap();
    assert_eq!(cell_y.len(), run.solver.m.n_cells());
    let own = run.solver.m.mesh.owner();
    let mut owners: Vec<usize> = footing.faces().map(|f| own[f]).collect();
    owners.sort_unstable();
    owners.dedup();
    assert_eq!(cell_y.iter().filter(|v| v.is_finite()).count(), owners.len());
    for &c in &owners {
        let largest = footing.faces().filter(|&f| own[f] == c).map(|f| y[f - ni]).fold(f64::NAN, f64::max);
        assert!(cell_y[c] > 0.0 && cell_y[c] == largest, "cell {c}: y+ {} against the largest of its footing faces {largest}", cell_y[c]);
    }
    // the wall's momentum flux has the wall law's viscosity (more than the fluid's)
    let t = run.solver.turbulence.as_ref().unwrap();
    assert!(footing.faces().all(|f| t.wall_nu(f - ni, nu) >= nu));
    // laminar physics (explicit) has none of it
    let mut laminar = pier_sea(None);
    laminar.physics.0[0].turbulence = Turbulence::Laminar;
    let (run, names) = free_surface_run(&laminar, "Sea", pier_mesh([10, 10, 8])).unwrap();
    assert!(run.solver.turbulence.is_none() && names.turbulence_note.is_none());
    assert!(run.fields().names(0).iter().all(|f| f.name != "Turbulent viscosity" && f.name != "Wall y+"));
    assert!(run.fields().boundary_names(0).iter().all(|f| f.name != "Wall y+"));
    assert!(run.fields().cell_values(0, "Wall y+").is_none());
    assert!(!run.name().contains("SST"), "{}", run.name());
}

/// A calm sea over a no-slip floor with k-ω SST stays calm, and the eddy viscosity stays of the
/// size of the start's (ν_t/ν = 10) where nothing produces turbulence.
#[test]
fn a_calm_sea_with_k_omega_sst_stays_calm_with_a_bounded_eddy_viscosity() {
    let setup = pier_sea(None);
    let nu = setup.material("Sea water").map(|m| m.viscosity / m.density).unwrap();
    let (mut run, _) = free_surface_run(&setup, "Sea", pier_mesh([20, 20, 16])).unwrap();
    assert!(run.solver.turbulence.is_some());
    let mut umax: f64 = 0.0;
    for _ in 0..20 {
        umax = umax.max(run.solver.step(0.02).max_speed);
    }
    let t = run.solver.turbulence.as_ref().unwrap();
    let ratio = t.nut().iter().copied().fold(0.0, f64::max) / nu;
    println!("calm sea with k-ω SST: max |u| {umax:.2e} m/s, max ν_t/ν {ratio:.3}, volume error {:.1e}", run.solver.mass_error());
    assert!(umax < 1e-3, "calm sea moves at {umax} m/s");
    assert!(run.solver.mass_error().abs() < 1e-9);
    assert!(t.nut().iter().all(|v| v.is_finite()) && ratio < 100.0, "max ν_t/ν {ratio}");
}

/// The template's sea without the boat, as a stream of 2 m/s along X: it comes in at x−, water up to `level` and air above (water over the
/// whole side without one), and leaves over the calm sea at x+ through its damping zone.
fn stream_sea(level: Option<f64>) -> Setup {
    use fluidcraft_case::setup::{Boundary, BoundaryKind, SetupEdit};
    let mut setup = template();
    setup.bodies.0.clear();
    let edit = SetupEdit::SetBoundary { region: "Sea".into(), name: "Open sea".into(), kind: None, surfaces: Some(vec!["domain/x+".into()]), damping: Some(true) };
    setup.apply(edit).unwrap();
    let inlet = Boundary { name: "Inflow".into(), kind: BoundaryKind::inlet(2.0, [1.0, 0.0, 0.0]), ..Boundary::default_wall("domain/x-") };
    let sides = Boundary { name: "Sides".into(), surfaces: vec!["domain/y-".into(), "domain/y+".into()], kind: BoundaryKind::Symmetry, ..Boundary::default_wall("") };
    for boundary in [inlet, sides] {
        setup.apply(SetupEdit::AddBoundary { region: "Sea".into(), boundary }).unwrap();
    }
    setup.apply(SetupEdit::SetWaterLevel { region: "Sea".into(), name: "Inflow".into(), level }).unwrap();
    setup
}

/// A stream passes the damping zone in front of the side it leaves through. Damping pulled it to rest there, and the water piled up before
/// the zone: a towing tank filled up while it ran.
#[test]
fn a_stream_with_a_level_keeps_its_water_and_its_speed() {
    let (mut run, _) = free_surface_run(&stream_sea(Some(0.0)), "Sea", sea_box([40, 2, 16])).unwrap();
    assert_eq!(run.solver.damping_target(), [2.0, 0.0, 0.0]);
    let sail = |run: &mut fluidcraft_fv::vof::run::FreeSurfaceRun| {
        let start = run.solver.water_volume();
        for _ in 0..200 {
            run.solver.step(0.1);
        }
        let s = &run.solver;
        let speeds: Vec<f64> = (0..s.m.n_cells()).filter(|&c| s.alpha.cells[c] > 0.9).map(|c| s.u[0].cells[c]).collect();
        let (lo, hi) = speeds.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), &u| (lo.min(u), hi.max(u)));
        (s.water_volume() / start - 1.0, lo, hi)
    };
    // one passage of the 40 m
    let (gained, lo, hi) = sail(&mut run);
    println!("stream of 2 m/s for 20 s: water volume {:+.2e}, the water runs at {lo:.4} to {hi:.4} m/s", gained);
    assert!(gained.abs() < 1e-3 && lo > 1.98 && hi < 2.02, "{gained} {lo} {hi}");
    // what the zone did to it when it pulled to rest
    let (mut run, _) = free_surface_run(&stream_sea(Some(0.0)), "Sea", sea_box([40, 2, 16])).unwrap();
    run.solver.set_damping_target([0.0; 3]);
    let (gained, lo, _) = sail(&mut run);
    println!("pulled to rest in the zone: water volume {:+.2e}, slowest water {lo:.4} m/s", gained);
    assert!(gained > 0.02 || lo < 1.0, "{gained} {lo}");
}

/// Only an inlet that fills the cross-section makes a stream: one that pours down, or stands still, leaves the damping zones as they were,
/// and the water starts at rest.
#[test]
fn an_inlet_that_pours_down_is_no_stream() {
    use fluidcraft_case::setup::{BoundaryKind, SetupEdit};
    for (kind, stream) in
        [(BoundaryKind::inlet(2.0, [1.0, 0.0, 0.2]), true), (BoundaryKind::inlet(2.0, [0.2, 0.0, -1.0]), false), (BoundaryKind::inlet(0.0, [1.0, 0.0, 0.0]), false)]
    {
        let mut setup = stream_sea(Some(0.0));
        setup.apply(SetupEdit::SetBoundary { region: "Sea".into(), name: "Inflow".into(), kind: Some(kind.clone()), surfaces: None, damping: None }).unwrap();
        let (run, _) = free_surface_run(&setup, "Sea", sea_box([20, 2, 16])).unwrap();
        let s = &run.solver;
        assert_eq!(s.damping_target() != [0.0; 3], stream, "{kind:?}");
        let fastest = (0..s.m.n_cells()).map(|c| s.u[0].cells[c].abs()).fold(0.0, f64::max);
        assert_eq!(fastest > 1.0, stream, "{kind:?}: {fastest}");
    }
}
