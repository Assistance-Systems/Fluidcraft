// SPDX-License-Identifier: AGPL-3.0-or-later
//! Restart of a free-surface run with a moving overset body mesh: the cylinder towed through a
//! tank, saved part way, continued from the file, gives the same numbers bit for bit as the run
//! that never stopped (the assembly is redone for the saved pose on load).

use fluidcraft_case::solver::Solver;
use fluidcraft_case::{Checkpointable, Reader, RigidBodyState, Writer};
use fluidcraft_fv::vof::inter::{FreeSurfaceBc, Settings as VofSettings, TwoPhase};
use fluidcraft_fv::vof::run::{FreeSurfaceRun, TimeStepControl};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::PatchKind;
use fluidcraft_overset::{Component, Composite, MovingOverset, Rigid, Settings};

fn cylinder_tank() -> Composite {
    let h = 1.0 / 32.0;
    let bg = BlockMesh::new_2d(32, 32, [0.0, 0.0], [1.0, 1.0], h)
        .side(0, "walls", PatchKind::Wall)
        .side(1, "walls", PatchKind::Wall)
        .side(2, "walls", PatchKind::Wall)
        .side(3, "atmosphere", PatchKind::Patch)
        .build()
        .unwrap();
    let ring = fluidcraft_overset::shapes::ring_2d(0.05, 0.2, 40, 8, 4.0, h).unwrap();
    Composite::new(vec![
        Component::background("Tank", bg),
        Component::body("Cylinder", ring, &["overset"], &["wall"]).placed(Rigid::translation([0.35, 0.4, 0.0])),
    ])
    .unwrap()
}

fn towed() -> FreeSurfaceRun {
    let c = cylinder_tank();
    let bcs = [
        ("walls", FreeSurfaceBc::Wall([0.0; 3])),
        ("atmosphere", FreeSurfaceBc::Atmosphere(0.0)),
        ("overset", FreeSurfaceBc::Overset),
        ("wall", FreeSurfaceBc::Wall([0.0; 3])),
    ];
    let mut s = TwoPhase::new(FvMesh::new(c.mesh.clone()), &bcs, VofSettings::default()).unwrap();
    let ov = MovingOverset::new(c, Settings::default());
    s.set_constraint(ov.assembly.clone());
    // the surface just above the cylinder, so it is disturbed
    s.set_calm_water(0.65);
    FreeSurfaceRun::new(s, TimeStepControl::default()).with_overset_motion(
        Box::new(ov),
        RigidBodyState::default(),
        vec!["wall".into()],
    )
}

const DT: f64 = 0.01;
const SPEED: f64 = 0.3;

fn step(run: &mut FreeSurfaceRun, k: usize) {
    run.begin_step(DT).unwrap();
    let body = RigidBodyState { pos: [SPEED * k as f64 * DT, 0.0, 0.0], vel: [SPEED, 0.0, 0.0], ..Default::default() };
    for _ in 0..2 {
        run.outer_iter(&[body]).unwrap();
    }
    run.end_step().unwrap();
}

fn state(run: &FreeSurfaceRun) -> Vec<f64> {
    let s = &run.solver;
    let mut v = vec![s.time, s.mass_error(), s.overset_volume_correction];
    v.extend(&s.alpha.cells);
    v.extend(&s.p_rgh.cells);
    for u in &s.u {
        v.extend(&u.cells);
    }
    v.extend(&s.flux);
    v.extend(s.m.mesh.points().iter().flatten());
    v
}

#[test]
fn a_towed_overset_body_continues_bit_for_bit_from_its_restart_file() {
    let mut a = towed();
    for k in 1..=8 {
        step(&mut a, k);
    }
    let mut w = Writer::new();
    a.save(&mut w);
    let bytes = w.finish();
    let kinds = a.solver.constraint.as_ref().unwrap().cell_types();
    for k in 9..=16 {
        step(&mut a, k);
    }
    let mut b = towed();
    b.load(&mut Reader::new(bytes).unwrap()).unwrap();
    // the body mesh is back where it was, with the same holes and fringe
    let kb = b.solver.constraint.as_ref().unwrap().cell_types();
    let nd = kb.iter().zip(&kinds).filter(|(x, y)| x != y).count();
    assert!(nd == 0, "overset cell kinds after the restart: {nd} differ; body {:?}", b.body_pose());
    for k in 9..=16 {
        step(&mut b, k);
    }
    let (sa, sb) = (state(&a), state(&b));
    let diff = sa.iter().zip(&sb).position(|(x, y)| x.to_bits() != y.to_bits());
    assert!(diff.is_none(), "first difference at {diff:?}: {:?}", diff.map(|i| (sa[i], sb[i])));
}
