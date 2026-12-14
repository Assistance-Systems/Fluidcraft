//! Moving meshes on PIMPLE (WP-FV-08): the space conservation law (GCL), rigid whole-domain
//! motion through the motion contract, and a moving wall.

use fluidcraft_case::{MeshUpdate, RigidBodyState, Transform};
use fluidcraft_fv::ops::TimeScheme;
use fluidcraft_fv::simple::{FlowBc, Settings, Simple};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::{PatchKind, PolyMesh};
use std::f64::consts::PI;

const U: [f64; 3] = [1.0, 0.3, 0.0];

fn box_mesh(n: usize) -> PolyMesh {
    BlockMesh::new_2d(n, n, [0.0, 0.0], [1.0, 1.0], 0.1)
        .distort(0.2)
        .side(0, "inlet", PatchKind::Patch)
        .side(1, "outlet", PatchKind::Patch)
        .side(2, "inlet", PatchKind::Patch)
        .side(3, "inlet", PatchKind::Patch)
        .build()
        .unwrap()
}

fn uniform_flow(mesh: PolyMesh) -> Simple {
    let bcs = [("inlet", FlowBc::inlet(|_| U)), ("outlet", FlowBc::Outlet(0.0))];
    let mut s = Simple::new(FvMesh::new(mesh), &bcs, Settings { nu: 0.01, ..Default::default() }).unwrap();
    s.set_velocity(|_| U);
    s
}

fn max_error(s: &Simple) -> f64 {
    (0..s.m.n_cells()).map(|c| (0..2).map(|i| (s.u[i].cells[c] - U[i]).abs()).fold(0.0, f64::max)).fold(0.0, f64::max)
}

/// Interior points wobble, the boundary stays: a uniform flow must stay uniform. This fails
/// unless the mesh flux and the old volumes in ∂/∂t agree (the GCL).
fn free_stream_on_deforming_mesh(scheme: TimeScheme) -> f64 {
    let mut s = uniform_flow(box_mesh(16));
    let dt = 0.02;
    s.start_transient(dt, scheme);
    let reference = s.m.mesh.points().to_vec();
    let mut worst = 0.0f64;
    for k in 1..=15 {
        s.begin_step();
        let t = k as f64 * dt;
        let amp = 0.04 * (2.0 * PI * t / 0.2).sin();
        let displacement: Vec<[f64; 3]> =
            reference.iter().map(|p| [amp * (PI * p[0]).sin() * (PI * p[1]).sin(), 0.5 * amp * (2.0 * PI * p[0]).sin() * (PI * p[1]).sin(), 0.0]).collect();
        s.apply(&MeshUpdate::Deform { zone: 0, displacement });
        for _ in 0..20 {
            s.iterate();
        }
        s.end_step();
        worst = worst.max(max_error(&s));
    }
    let vol: f64 = s.m.mesh.cell_volumes().iter().sum();
    assert!((vol - 0.1).abs() < 1e-12, "the box keeps its volume: {vol}");
    worst
}

#[test]
fn gcl_free_stream_euler() {
    let e = free_stream_on_deforming_mesh(TimeScheme::Euler);
    println!("Euler: max |u − U| = {e:.2e}");
    assert!(e < 1e-8, "{e}");
}

#[test]
fn gcl_free_stream_bdf2() {
    let e = free_stream_on_deforming_mesh(TimeScheme::Bdf2);
    println!("BDF2: max |u − U| = {e:.2e}");
    assert!(e < 1e-8, "{e}");
}

/// The whole domain turns and translates as one rigid body through the motion contract; a
/// uniform flow (given on the moving boundary) stays uniform.
#[test]
fn rigid_whole_domain_motion_keeps_free_stream() {
    let mut s = uniform_flow(box_mesh(12));
    let dt = 0.05;
    s.start_transient(dt, TimeScheme::Bdf2);
    let reference = RigidBodyState::default();
    let v0 = s.m.mesh.cell_volumes().to_vec();
    for k in 1..=10 {
        s.begin_step();
        let t = k as f64 * dt;
        let angle = 0.3 * t;
        let pose = RigidBodyState { pos: [0.5 * t, -0.2 * t, 0.0], quat: [(angle / 2.0).cos(), 0.0, 0.0, (angle / 2.0).sin()], ..Default::default() };
        s.apply(&MeshUpdate::Rigid { zone: 0, transform: Transform::between(&reference, &pose) });
        for _ in 0..20 {
            s.iterate();
        }
        s.end_step();
    }
    let e = max_error(&s);
    println!("rigid motion: max |u − U| = {e:.2e}");
    assert!(e < 1e-8, "{e}");
    let dv = s.m.mesh.cell_volumes().iter().zip(&v0).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
    assert!(dv < 1e-14, "rigid motion keeps the cell volumes: {dv}");
    let mf = s.motion.as_ref().unwrap();
    let net: f64 = mf.mesh_flux.iter().zip(s.m.mesh.owner()).filter(|(_, &o)| o == 0).map(|(f, _)| *f).sum();
    assert!(net.abs() < 1e-12, "{net}");
}

/// A piston: the left wall moves right at speed V and the mesh is squeezed with it. The fluid
/// must move at V everywhere and leave through the outlet at V.
#[test]
fn piston_moving_wall() {
    let (n, v) = (20, 0.5);
    let mesh = BlockMesh::new_2d(n, 4, [0.0, 0.0], [1.0, 0.2], 0.1)
        .side(0, "piston", PatchKind::Wall)
        .side(1, "outlet", PatchKind::Patch)
        .side(2, "slip", PatchKind::Patch)
        .side(3, "slip", PatchKind::Patch)
        .build()
        .unwrap();
    let bcs = [("piston", FlowBc::MovingWall), ("outlet", FlowBc::Outlet(0.0)), ("slip", FlowBc::inlet(move |_| [v, 0.0, 0.0]))];
    let mut s = Simple::new(FvMesh::new(mesh), &bcs, Settings { nu: 0.01, ..Default::default() }).unwrap();
    // Start from rest: the first step must push the whole column (the outlet flux jumps to V·A).
    let dt = 0.02;
    s.start_transient(dt, TimeScheme::Bdf2);
    let reference = s.m.mesh.points().to_vec();
    for k in 1..=40 {
        s.begin_step();
        let xp = v * k as f64 * dt;
        let displacement: Vec<[f64; 3]> = reference.iter().map(|p| [xp * (1.0 - p[0]), 0.0, 0.0]).collect();
        s.apply(&MeshUpdate::Deform { zone: 0, displacement });
        let mut r = None;
        for _ in 0..15 {
            r = Some(s.iterate());
        }
        s.end_step();
        let r = r.unwrap();
        assert!(r.continuity < 1e-9, "{r:?}");
        let out = s.m.mesh.patches().iter().find(|p| p.name == "outlet").unwrap().faces();
        let q: f64 = out.map(|f| s.flux[f]).sum();
        assert!((q - v * 0.2 * 0.1).abs() < 1e-9 * v, "step {k}: outlet flux {q}");
    }
    // The impulsive start leaves a cell-velocity mode that decays by about 0.6 per step (the
    // transient Rhie–Chow term remembers the start from rest); the face fluxes are exact.
    let e = (0..s.m.n_cells()).map(|c| (s.u[0].cells[c] - v).abs().max(s.u[1].cells[c].abs())).fold(0.0, f64::max);
    println!("piston from rest after 40 steps: max |u − V| = {e:.2e}");
    assert!(e < 1e-7, "{e}");
    let vol: f64 = s.m.mesh.cell_volumes().iter().sum();
    assert!((vol - 0.02 * (1.0 - v * 0.8)).abs() < 1e-12, "{vol}");
}
