// SPDX-License-Identifier: AGPL-3.0-or-later
//! Frozen equations: the energy converged on a frozen flow. The frozen flow keeps its velocity,
//! pressure and fluxes bit for bit while the temperature goes on; a frozen energy keeps its
//! temperature while the flow goes on; nothing frozen is the solver as it always was.

use fluidcraft_fv::scalar::{ScalarBc, ScalarSpec};
use fluidcraft_fv::simple::{FlowBc, Freeze, Settings, Simple};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::{BlockMesh, CellShape};
use fluidcraft_mesh::PatchKind;

/// A 2D channel with air coming in at 1 m/s and a hot lower wall.
fn channel() -> Simple {
    let mesh = BlockMesh::new_2d(20, 6, [0.0, 0.0], [1.0, 0.2], 0.1)
        .shape(CellShape::Hex)
        .side(0, "inlet", PatchKind::Patch)
        .side(1, "outlet", PatchKind::Patch)
        .side(2, "hot", PatchKind::Wall)
        .side(3, "top", PatchKind::Symmetry)
        .build()
        .unwrap();
    let bcs = [("inlet", FlowBc::inlet(|_| [1.0, 0.0, 0.0])), ("outlet", FlowBc::Outlet(0.0)), ("hot", FlowBc::Wall([0.0; 3]))];
    let mut s = Simple::new(FvMesh::new(mesh), &bcs, Settings { nu: 1e-2, ..Default::default() }).unwrap();
    s.set_velocity(|_| [1.0, 0.0, 0.0]);
    s.add_scalar(ScalarSpec::temperature(1e-2, 1.0, 300.0).bc("inlet", ScalarBc::Value(300.0)).bc("hot", ScalarBc::Value(350.0))).unwrap();
    s
}

fn bits(v: &[f64]) -> Vec<u64> {
    v.iter().map(|x| x.to_bits()).collect()
}

#[test]
fn a_frozen_flow_keeps_its_velocity_and_pressure_while_the_temperature_goes_on() {
    let mut s = channel();
    for _ in 0..15 {
        s.iterate();
    }
    let (u, v, p, flux) = (bits(&s.u[0].cells), bits(&s.u[1].cells), bits(&s.p.cells), bits(&s.flux));
    let t0 = bits(&s.scalars[0].field.cells);
    s.freeze = Freeze { flow: true, ..Default::default() };
    let mut last = None;
    for _ in 0..30 {
        last = Some(s.iterate());
        assert_eq!((bits(&s.u[0].cells), bits(&s.u[1].cells), bits(&s.p.cells), bits(&s.flux)), (u.clone(), v.clone(), p.clone(), flux.clone()));
    }
    assert_ne!(bits(&s.scalars[0].field.cells), t0, "the temperature went on");
    // the flow's residuals are not reported, the temperature's is
    let r = last.unwrap();
    assert_eq!((r.u, r.p, r.continuity), ([0.0; 3], 0.0, 0.0));
    assert!(r.scalars > 0.0);
    // unfrozen again: the flow moves on
    s.freeze = Freeze::default();
    s.iterate();
    assert_ne!(bits(&s.p.cells), p);
}

#[test]
fn a_frozen_energy_keeps_its_temperature_while_the_flow_goes_on() {
    let mut s = channel();
    for _ in 0..5 {
        s.iterate();
    }
    let t = bits(&s.scalars[0].field.cells);
    let u = bits(&s.u[0].cells);
    s.freeze = Freeze { energy: true, ..Default::default() };
    for _ in 0..10 {
        let r = s.iterate();
        assert_eq!(r.scalars, 0.0);
        assert_eq!(bits(&s.scalars[0].field.cells), t);
    }
    assert_ne!(bits(&s.u[0].cells), u, "the flow went on");
}

#[test]
fn nothing_frozen_is_the_solver_as_it_was() {
    let (mut a, mut b) = (channel(), channel());
    b.freeze = Freeze::default();
    for _ in 0..10 {
        a.iterate();
        b.iterate();
    }
    assert_eq!((bits(&a.u[0].cells), bits(&a.p.cells), bits(&a.scalars[0].field.cells)), (bits(&b.u[0].cells), bits(&b.p.cells), bits(&b.scalars[0].field.cells)));
}
