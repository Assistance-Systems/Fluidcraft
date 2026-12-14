// SPDX-License-Identifier: AGPL-3.0-or-later
//! The shared OversetAssembly contract: bodies move component meshes; zone-local stencils;
//! checkpoints restore the assembly.

use fluidcraft_case::motion::quat_axis_angle;
use fluidcraft_case::{CellType, Checkpointable, OversetAssembly, Reader, RigidBodyState, Writer};
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_overset::{shapes, Component, Composite, Overset, Settings};

fn case() -> Overset {
    let bg = BlockMesh::new_2d(64, 64, [-2.0, -2.0], [2.0, 2.0], 0.1).build().unwrap();
    let ring = shapes::ring_2d(0.25, 0.9, 96, 16, 2.0, 0.1).unwrap();
    let c = Composite::new(vec![Component::background("Background", bg), Component::body("Cylinder", ring, &["overset"], &["wall"])]).unwrap();
    Overset::new(c, Settings::default(), vec![None, Some(0)])
}

#[test]
fn bodies_move_meshes_and_stencils_are_zone_local() {
    let mut o = case();
    let meshes: Vec<_> = o.composite.components.iter().map(|c| c.mesh.clone()).collect();
    let refs: Vec<&_> = meshes.iter().collect();
    let state = RigidBodyState { pos: [0.4, -0.3, 0.0], quat: quat_axis_angle([0.0, 0.0, 1.0], 0.7), ..Default::default() };
    let types = o.classify(&refs, &[state]);
    assert_eq!(types.len(), 2);
    assert_eq!(types[0].len(), 64 * 64);
    // The hole follows the body.
    let cc = o.composite.mesh.cell_centres();
    for (l, t) in types[0].iter().enumerate() {
        let x = cc[l];
        if ((x[0] - 0.4).powi(2) + (x[1] + 0.3).powi(2)).sqrt() < 0.25 {
            assert_eq!(*t, CellType::Hole);
        }
    }
    assert!(types[1].contains(&CellType::Fringe));
    for s in o.stencils() {
        s.check().unwrap();
        assert_ne!(s.zone, s.donor_zone);
        assert!(s.acceptor < types[s.zone].len());
        assert!(s.donors.iter().all(|d| d.0 < types[s.donor_zone].len()));
    }
    // The wall moved with the body: a ring point at angle 0 sits at pos + R (0.25, 0).
    let p0 = o.composite.mesh.points()[o.composite.parts[1].points.start];
    let (s, c) = 0.7f64.sin_cos();
    assert!((p0[0] - (0.4 + 0.25 * c)).abs() < 1e-12 && (p0[1] - (-0.3 + 0.25 * s)).abs() < 1e-12, "{p0:?}");

    // Checkpoint round trip into a fresh case restores the same classification.
    let mut w = Writer::new();
    o.save(&mut w);
    let mut fresh = case();
    fresh.load(&mut Reader::new(w.finish()).unwrap()).unwrap();
    assert_eq!(fresh.assembly.kinds, o.assembly.kinds);
    assert_eq!(fresh.stencils(), o.stencils());
}
