// SPDX-License-Identifier: AGPL-3.0-or-later
//! The force on a body that gains speed under water, by both ways of moving the mesh: the body's own mesh over a
//! fixed background (overset), and the whole mesh with the body.
//!
//! A cylinder deep in still water is pushed down with a steady acceleration a. The water it sets in motion pushes
//! back with its added mass times a, the same in every step however long the steps are. In potential flow that is
//! ρπR² a (b² − R²)/(b² + R²) per metre, with still water at the radius b (H. Lamb, Hydrodynamics, art. 68).

use fluidcraft_case::solver::Solver;
use fluidcraft_case::RigidBodyState;
use fluidcraft_fv::vof::inter::Settings as VofSettings;
use fluidcraft_fv::vof::{FreeSurfaceBc, FreeSurfaceRun, TimeStepControl, TwoPhase};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::PatchKind;
use fluidcraft_overset::{shapes, Component, Composite, MovingOverset, Settings};
use std::f64::consts::PI;

const R: f64 = 0.05;
/// Outer radius of the cylinder's own mesh, and the distance to the still water round it all.
const R_BODY: f64 = 0.2;
const R_FAR: f64 = 0.6;
const THICKNESS: f64 = 0.01;
/// The water's surface, m above the cylinder: far outside the mesh.
const LEVEL: f64 = 10.0;
const ACC: f64 = 10.0;

/// 32 cells round the cylinder, the first half as high as it is long, each layer 10 % higher than the last.
fn ring(outer: f64) -> (fluidcraft_mesh::PolyMesh, f64) {
    let first = PI * R / 32.0;
    let (mut r, mut dr, mut n) = (R, first, 0);
    while r < outer {
        r += dr;
        dr *= 1.1;
        n += 1;
    }
    (shapes::ring_2d(R, outer, 32, n, dr / 1.1 / first, THICKNESS).unwrap(), dr / 1.1)
}

fn cylinder(overset: bool) -> FreeSurfaceRun {
    let settings = VofSettings { gravity: [0.0, -9.81, 0.0], ..VofSettings::default() };
    let far = FreeSurfaceBc::HydrostaticOutlet { pressure: 0.0, level: LEVEL };
    let wall = FreeSurfaceBc::Wall([0.0; 3]);
    let start = RigidBodyState::default();
    let control = TimeStepControl::default();
    if !overset {
        let mut s = TwoPhase::new(FvMesh::new(ring(R_FAR).0), &[("overset", far), ("wall", wall)], settings).unwrap();
        s.set_calm_water(LEVEL);
        return FreeSurfaceRun::new(s, control).with_whole_domain_motion(start, vec!["wall".into()]);
    }
    let (body, last) = ring(R_BODY);
    let n = (2.0 * R_FAR / last).round() as usize;
    let mut tank = BlockMesh::new_2d(n, n, [-R_FAR; 2], [R_FAR; 2], THICKNESS);
    for side in 0..4 {
        tank = tank.side(side, "far", PatchKind::Patch);
    }
    let parts = vec![Component::background("Tank", tank.build().unwrap()), Component::body("Cylinder", body, &["overset"], &["wall"])];
    let ov = MovingOverset::new(Composite::new(parts).unwrap(), Settings::default());
    let bcs = [("far", far), ("overset", FreeSurfaceBc::Overset), ("wall", wall)];
    let mut s = TwoPhase::new(FvMesh::new(ov.composite.mesh.clone()), &bcs, settings).unwrap();
    s.set_constraint(ov.assembly.clone());
    s.set_calm_water(LEVEL);
    FreeSurfaceRun::new(s, control).with_overset_motion(Box::new(ov), start, vec!["wall".into()])
}

/// The water's push on the cylinder per metre after each of the steps `dts`, less its buoyancy at rest.
fn pushed(overset: bool, dts: &[f64]) -> Vec<f64> {
    let mut run = cylinder(overset);
    let rho = run.solver.settings.phases.rho_water;
    let mut t = 0.0;
    dts.iter()
        .map(|&dt| {
            t += dt;
            let state = RigidBodyState { pos: [0.0, -0.5 * ACC * t * t, 0.0], vel: [0.0, -ACC * t, 0.0], acc: [0.0, -ACC, 0.0], ..RigidBodyState::default() };
            run.begin_step(dt).unwrap();
            run.outer_iter(&[state]).unwrap();
            let force = run.body_loads()[0].force[1] / THICKNESS;
            run.end_step().unwrap();
            force - rho * 9.81 * PI * R * R
        })
        .collect()
}

/// The overset mesh gave −32 N/m where 77 is right: its fluxes were made to fit the walls' new speed before the
/// step, so the momentum never saw the water gain speed. And by both motions the force jumped when a step was
/// shorter than the last (from 76 to 435 N/m, then to −117), since the walls had the mean speed over the step, not
/// the speed at its end.
#[test]
fn a_pushed_cylinder_feels_the_water_it_sets_in_motion() {
    let right = 998.2 * PI * R * R * ACC * (R_FAR * R_FAR - R * R) / (R_FAR * R_FAR + R * R);
    let even = [1e-3; 12];
    let uneven = [1.0, 1.0, 1.0, 1.0, 0.5, 0.5, 0.5, 0.6, 0.72, 0.86, 1.0, 1.0, 0.1, 0.12, 0.14, 0.17].map(|ms| 1e-3 * ms);
    for overset in [false, true] {
        for steps in [&even[..], &uneven[..]] {
            let force = pushed(overset, steps);
            println!("overset {overset}, {} steps, right {right:.1} N/m: {force:.1?}", steps.len());
            for f in force {
                assert!((f / right - 1.0).abs() < 0.08, "overset {overset}: {f:.1} N/m where {right:.1} is right");
            }
        }
    }
}
