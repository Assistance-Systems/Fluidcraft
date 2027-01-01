// SPDX-License-Identifier: AGPL-3.0-or-later
//! Free-surface flow (VOF, `TwoPhase`) on overset meshes: the water line crosses a rotated
//! overset patch.

use fluidcraft_fv::vof::inter::{FreeSurfaceBc, Settings as VofSettings, TwoPhase};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::PatchKind;
use fluidcraft_overset::{Assembly, Component, Composite, FreeSurfaceBand, Rigid, Settings};
use std::sync::Arc;

fn tank_with_patch(n: usize, angle: f64) -> (TwoPhase, Arc<Assembly>) {
    let (c, a) = tank_assembly(n, 10, angle, Settings::default());
    let bcs = [("walls", FreeSurfaceBc::Wall([0.0; 3])), ("atmosphere", FreeSurfaceBc::Atmosphere(0.0)), ("overset", FreeSurfaceBc::Overset)];
    let s = TwoPhase::new(FvMesh::new(c.mesh.clone()), &bcs, VofSettings::default()).unwrap();
    (s, Arc::new(a))
}

/// Unit tank with n² background cells and an m² patch of side 0.4 around (0.5, 0.45).
fn tank_assembly(n: usize, m: usize, angle: f64, settings: Settings) -> (Composite, Assembly) {
    let h = 1.0 / n as f64;
    let bg = BlockMesh::new_2d(n, n, [0.0, 0.0], [1.0, 1.0], h)
        .side(0, "walls", PatchKind::Wall)
        .side(1, "walls", PatchKind::Wall)
        .side(2, "walls", PatchKind::Wall)
        .side(3, "atmosphere", PatchKind::Patch)
        .build()
        .unwrap();
    let mut patch = BlockMesh::new_2d(m, m, [-0.2, -0.2], [0.2, 0.2], h);
    for s in 0..4 {
        patch = patch.side(s, "overset", PatchKind::Patch);
    }
    let place = Rigid::rotation([0.0, 0.0, 1.0], angle, [0.0; 3]).then(&Rigid::translation([0.5, 0.45, 0.0]));
    let c = Composite::new(vec![Component::background("Tank", bg), Component::body("Patch", patch.build().unwrap(), &["overset"], &[]).placed(place)]).unwrap();
    let a = Assembly::new(&c, settings);
    assert_eq!(a.n_errors(), 0, "{:?}", a.issues);
    (c, a)
}

/// Waterline preflight: a background twice as coarse as the patch at the surface, and a patch
/// that reaches only a little past the cut-out, are both reported with a place and a fix.
#[test]
fn waterline_preflight() {
    let band = FreeSurfaceBand::new([0.0, 1.0, 0.0], 0.5, 0.1);
    let rules = |n: usize, m: usize| {
        let (_, a) = tank_assembly(n, m, 0.3, Settings { free_surface: Some(band), ..Default::default() });
        for i in &a.issues {
            println!("n {n}, m {m}: [{}] {} -> {} at {:?}", i.rule, i.message, i.fix, i.location);
        }
        a.issues
    };
    // Matching cells (0.042 vs 0.040): quiet.
    assert!(!rules(24, 10).iter().any(|i| i.rule.starts_with("overset.surface")));
    // Background twice as coarse at the surface.
    let coarse = rules(12, 10);
    let w = coarse.iter().find(|i| i.rule == "overset.surface_size_ratio").expect("size ratio at the waterline");
    let at = w.location.unwrap();
    assert!((at[1] - 0.5).abs() <= 0.1, "{at:?}");
    assert!(w.fix.contains("band around the water surface"));
    // A fine patch (40 cells across) on the 24² background: sizes 4.2 apart and the hand-overs
    // fewer than 4 patch cells apart.
    let fine = rules(24, 40);
    assert!(fine.iter().any(|i| i.rule == "overset.surface_overlap"), "{fine:?}");
    assert!(fine.iter().any(|i| i.rule == "overset.surface_size_ratio"), "{fine:?}");
}

/// The sea mesh plan's own cells (hull L/150, band L/80) pass the waterline size check.
#[test]
fn sea_mesh_plan_passes_the_waterline_size_check() {
    use fluidcraft_case::setup::{MeshLevel, SeaMesh};
    let sea = SeaMesh::new(8.0, 20.0, false, MeshLevel::Standard);
    let band = FreeSurfaceBand::from_sea_mesh(&sea, 0.0);
    let planned = sea.band_cell.value / sea.hull_cell.value;
    assert!(band.max_size_ratio > planned, "{} vs {planned}", band.max_size_ratio);
    assert!((band.half_width - sea.band.value).abs() < 1e-12);
    assert_eq!(band.up, [0.0, 0.0, 1.0]);
}

struct Run {
    umax: f64,
    umax_water: f64,
    mass_error: f64,
    v0: f64,
}

/// Still water at `level` in a tank with a rotated patch around (0.5, 0.45); 50 steps.
fn still_water(n: usize, angle: f64, level: f64) -> Run {
    let (mut s, a) = tank_with_patch(n, angle);
    s.set_constraint(a.clone());
    s.set_calm_water(level);
    let v0 = s.water_volume();
    let (mut umax, mut umax_water) = (0.0f64, 0.0f64);
    let solved = |c: usize| a.kinds[c] == fluidcraft_overset::CellKind::Active;
    for _ in 0..50 {
        let r = s.step(0.01);
        assert!(r.continuity < 1e-3 || r.max_speed < 1e-6, "{r:?}");
        let sp = |c: usize| (0..2).map(|i| s.u[i].cells[c].powi(2)).sum::<f64>().sqrt();
        umax = umax.max((0..s.m.n_cells()).filter(|&c| solved(c)).map(sp).fold(0.0, f64::max));
        umax_water = umax_water.max((0..s.m.n_cells()).filter(|&c| solved(c) && s.alpha.cells[c] > 0.5).map(sp).fold(0.0, f64::max));
    }
    let r = Run { umax, umax_water, mass_error: s.mass_error(), v0 };
    println!("n {n}, angle {angle}, level {level}: max |u| = {:.2e} m/s (water {:.2e}), mass error {:.2e}, water volume {:.4e}", r.umax, r.umax_water, r.mass_error, r.v0);
    r
}

/// A patch under still water, and one in the air above it: both stay at rest, and the water
/// volume (each point counted once) is right and holds.
#[test]
fn still_water_with_a_submerged_or_dry_patch() {
    let n = 24;
    for angle in [0.0, 0.4] {
        for level in [0.9, 0.1] {
            let r = still_water(n, angle, level);
            assert!(r.umax < 1e-6, "spurious currents {}", r.umax);
            assert!(r.mass_error.abs() < 1e-10, "mass error {}", r.mass_error);
            // Counted once: the tank holds level × 1 × thickness of water (up to the cut cells).
            assert!((r.v0 - level / n as f64).abs() < 0.01 * r.v0, "water volume {} vs {}", r.v0, level / n as f64);
        }
    }
}

/// The free surface running through the hand-over, on aligned cells and with the patch rotated
/// by 0.4 rad (the surface cuts the patch cells obliquely, as on a pitched hull zone). With the
/// level gravity term the receptors take α from the local water plane and p_rgh − Φ(l) from
/// their donors, so still water stays still at any cell angle (with the water spread over its cell
/// the rotated case had 1.4 m/s of air currents, like a single rotated mesh).
#[test]
fn still_water_surface_through_the_patch() {
    for (n, angle) in [(24, 0.0), (48, 0.0), (24, 0.4)] {
        let r = still_water(n, angle, 0.5);
        assert!(r.umax < 1e-6, "spurious currents {}", r.umax);
        assert!(r.umax_water < 1e-8, "spurious currents in the water {}", r.umax_water);
        assert!(r.mass_error.abs() < 1e-10, "mass error {}", r.mass_error);
    }
}

/// Drive a free-surface run with an overset body mesh through the solver interface (as the run
/// engine does): body 0 moves along x at `speed`, `outer` outer iterations per step.
/// Returns (max |u|, mass error, cells that changed kind, water put back by the mass correction
/// relative to the water volume).
fn moving_run(composite: Composite, level: f64, velocity: [f64; 3], steps: usize, outer: usize) -> (f64, f64, usize, f64) {
    use fluidcraft_case::solver::Solver;
    use fluidcraft_case::RigidBodyState;
    use fluidcraft_fv::vof::run::{FreeSurfaceRun, TimeStepControl};
    use fluidcraft_overset::MovingOverset;
    let bcs =
        [("walls", FreeSurfaceBc::Wall([0.0; 3])), ("atmosphere", FreeSurfaceBc::Atmosphere(0.0)), ("overset", FreeSurfaceBc::Overset), ("wall", FreeSurfaceBc::Wall([0.0; 3]))];
    let names: Vec<&str> = composite.mesh.patches().iter().map(|p| p.name.as_str()).collect();
    let bcs: Vec<(&str, FreeSurfaceBc)> = bcs.into_iter().filter(|(n, _)| names.contains(n)).collect();
    let mut s = TwoPhase::new(FvMesh::new(composite.mesh.clone()), &bcs, VofSettings::default()).unwrap();
    let ov = MovingOverset::new(composite, Settings::default());
    s.set_constraint(ov.assembly.clone());
    s.set_calm_water(level);
    let kinds0 = ov.assembly.kinds.clone();
    let mut run = FreeSurfaceRun::new(s, TimeStepControl::default()).with_overset_motion(Box::new(ov), RigidBodyState::default(), vec!["wall".into()]);
    let dt = 0.01;
    let mut umax = 0.0f64;
    for k in 1..=steps {
        run.begin_step(dt).unwrap();
        let body = RigidBodyState { pos: velocity.map(|v| v * k as f64 * dt), vel: velocity, ..Default::default() };
        for _ in 0..outer {
            run.outer_iter(&[body]).unwrap();
        }
        run.end_step().unwrap();
        umax = umax.max(run.last.max_speed);
    }
    let changed = run.solver.constraint.as_ref().map(|c| c.frozen().iter().zip(&kinds0).filter(|(f, k)| **f != (**k != fluidcraft_overset::CellKind::Active)).count()).unwrap_or(0);
    let put = run.solver.overset_volume_correction / run.solver.water_volume();
    (umax, run.solver.mass_error(), changed, put)
}

/// A patch of fluid mesh sliding through still water (its motion is invisible to the
/// physics): the water stays still, through the solver interface with two outer iterations
/// per step (redo from the start-of-step state each time).
#[test]
fn sliding_patch_in_still_water() {
    let (c, _) = tank_assembly(24, 16, 0.0, Settings::default());
    let (umax, mass, changed, put) = moving_run(c, 0.5, [0.2, 0.0, 0.0], 25, 2);
    println!("sliding patch: max |u| = {umax:.2e} m/s, mass error {mass:.2e} (correction {put:.1e}), {changed} cells changed kind");
    assert!(changed > 0, "the patch did not move");
    assert!(umax < 2e-2, "spurious currents {umax}");
    // The hand-over moves through the surface every step; with the exact coverage and the
    // conservative hand-over the water is kept (it swung by ±2e-3 with sampled coverage).
    assert!(mass.abs() < 1e-8, "mass error {mass}");
}

/// The same patch sinking through the surface: its cut cells move up and down the hydrostatic
/// line, and the surface moves through them every step. A cell keeps the pressure of its own
/// side of the surface when it moves (p_rgh holds the mixture density), and the α step keeps p,
/// so the hand-over reads pressures that belong to the new heights and densities. Before that
/// the air beside the patch reached 34 m/s (4 m/s at 2 mm/s).
#[test]
fn patch_sinking_through_the_surface() {
    for (speed, limit) in [(0.002, 1e-4), (0.2, 5e-2)] {
        let (c, _) = tank_assembly(24, 16, 0.0, Settings::default());
        let (umax, mass, changed, put) = moving_run(c, 0.5, [0.0, -speed, 0.0], 25, 2);
        println!("sinking patch at {speed} m/s: max |u| = {umax:.2e} m/s, mass error {mass:.2e} (correction {put:.1e}), {changed} cells changed kind");
        assert!(umax < limit, "spurious currents {umax} at {speed} m/s");
        assert!(mass.abs() < 1e-8, "mass error {mass}");
        assert!(put.abs() < 1e-4, "hand-over correction {put}");
    }
}

/// A cylinder under water in a tank, with a body mesh that overlaps the background by a few
/// cells (the preflight finds nothing to warn about).
fn cylinder_tank() -> Composite {
    let h = 1.0 / 40.0;
    let bg = BlockMesh::new_2d(40, 40, [0.0, 0.0], [1.0, 1.0], h)
        .side(0, "walls", PatchKind::Wall)
        .side(1, "walls", PatchKind::Wall)
        .side(2, "walls", PatchKind::Wall)
        .side(3, "atmosphere", PatchKind::Patch)
        .build()
        .unwrap();
    let ring = fluidcraft_overset::shapes::ring_2d(0.05, 0.2, 48, 10, 4.0, h).unwrap();
    let c =
        Composite::new(vec![Component::background("Tank", bg), Component::body("Cylinder", ring, &["overset"], &["wall"]).placed(Rigid::translation([0.35, 0.3, 0.0]))]).unwrap();
    let a = fluidcraft_overset::Assembly::new(&c, Settings::default());
    assert!(a.issues.is_empty(), "{:?}", a.issues.iter().map(|f| &f.message).collect::<Vec<_>>());
    c
}

/// The cylinder at rest: the cells inside the solid are held, the water stays still.
#[test]
fn submerged_cylinder_at_rest() {
    let (umax, mass, _, _) = moving_run(cylinder_tank(), 0.65, [0.0; 3], 20, 1);
    println!("cylinder at rest: max |u| = {umax:.2e} m/s, mass error {mass:.2e}");
    assert!(umax < 1e-2, "spurious currents {umax}");
    assert!(mass.abs() < 1e-10, "mass error {mass}");
}

/// The cylinder towed through the tank from rest at 0.3 m/s: the body mesh moves, background
/// cells come out of the cylinder and are filled, the start (the wall fluxes jump) does not
/// throw α out of [0, 1], the run stays stable and keeps the water. Potential flow past a
/// cylinder peaks at twice the towing speed.
#[test]
fn towed_submerged_cylinder() {
    let (umax, mass, changed, put) = moving_run(cylinder_tank(), 0.65, [0.3, 0.0, 0.0], 30, 2);
    println!("towed cylinder: max |u| = {umax:.2e} m/s, mass error {mass:.2e} (correction {put:.1e}), {changed} cells changed kind");
    assert!(changed > 0);
    assert!(umax.is_finite() && umax < 0.9, "{umax}");
    // Without a conservative hand-over the water drained into it (−0.6 % in 30 steps, the
    // surface sank). Now: kept. The surface correction takes out 2e-4 of the volume: water that
    // shows as α slightly above 1 in the deep water next to the moving hand-over.
    assert!(mass.abs() < 1e-10, "mass error {mass}");
    assert!(put.abs() < 1e-3, "correction {put}");
}

/// Viewers and colour scales see what each cell is: the solver's cell mask follows the
/// assembly (cut-out cells are not drawn, interpolated ones are).
#[test]
fn cell_mask_shows_the_overset_kinds() {
    use fluidcraft_case::field::{CellType, FieldSource};
    let c = cylinder_tank();
    let a = Arc::new(Assembly::new(&c, Settings::default()));
    let bcs =
        [("walls", FreeSurfaceBc::Wall([0.0; 3])), ("atmosphere", FreeSurfaceBc::Atmosphere(0.0)), ("overset", FreeSurfaceBc::Overset), ("wall", FreeSurfaceBc::Wall([0.0; 3]))];
    let mut s = TwoPhase::new(FvMesh::new(c.mesh.clone()), &bcs, VofSettings::default()).unwrap();
    s.set_constraint(a.clone());
    let mask = s.cell_mask(0);
    assert_eq!(mask.len(), a.kinds.len());
    assert!(mask.contains(&CellType::Hole) && mask.contains(&CellType::Fringe) && mask.contains(&CellType::Active));
    assert!(mask.iter().zip(&a.kinds).all(|(m, k)| *m == fluidcraft_overset::contract::cell_type(*k)));
}
