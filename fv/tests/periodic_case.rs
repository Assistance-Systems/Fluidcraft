// SPDX-License-Identifier: AGPL-3.0-or-later
//! Periodic pairs and mesh interfaces set up in a case and run through the finite-volume
//! solver ([`FvSolver`]), on small meshes whose patches are named as the case's surfaces.
//!
//! * A channel closed by a periodic pair, its mass flow held by the pair's drive: the bulk
//!   velocity comes out as asked and the pressure drop is the plane Poiseuille one, 12 μ U / H²
//!   (e.g. White, Viscous Fluid Flow, 3rd ed., sec. 3-3); scenes see the mesh as it came, the
//!   joined sides still boundaries.
//! * A pair whose sides do not match: the error names the pair.
//! * Uniform flow through two blocks whose faces do not match at the interface between them:
//!   it crosses unchanged.

use fluidcraft_case::field::MeshView;
use fluidcraft_case::periodic::{FlowDrive, MeshInterface, PeriodicPair};
use fluidcraft_case::setup::{material, templates::wind_tunnel, BoundaryKind, Initial, Material, Part, Setup, SetupEdit, SetupKind, Time, Turbulence};
use fluidcraft_case::solver::Solver;
use fluidcraft_case::Provenance;
use fluidcraft_fv::solver::FvSolver;
use fluidcraft_mesh::block::{hex_faces, BlockMesh};
use fluidcraft_mesh::build::{build, PatchSpec};
use fluidcraft_mesh::{PatchKind, PolyMesh};

/// The wind tunnel template made into a laminar, steady case of a fluid with density `rho` and
/// kinematic viscosity `nu`, with only its side walls (on `walls`, no-slip or slip) left.
fn case(rho: f64, nu: f64, walls: &[&str], slip: bool) -> Setup {
    let fluid = Material { name: "Oil".into(), density: rho, viscosity: rho * nu, provenance: Provenance::User, ..material("Water").unwrap() };
    let mut s = wind_tunnel("none.stl".into(), 1.0, 1.0, fluid);
    let c = &mut s.physics.0[0];
    c.turbulence = Turbulence::Laminar;
    c.time = Time::Steady;
    c.initial = Initial::Uniform { velocity: [0.0; 3] };
    // (the template's part stays, for the case check; the meshes here do not have it)
    for b in ["Inlet", "Outlet"] {
        s.apply(SetupEdit::Delete { kind: SetupKind::Boundary, name: b.into(), region: Some("Tunnel".into()) }).unwrap();
    }
    let surfaces = Some(walls.iter().map(|w| w.to_string()).collect());
    s.apply(SetupEdit::SetBoundary { region: "Tunnel".into(), name: "Tunnel sides".into(), kind: Some(BoundaryKind::Wall { slip }), surfaces, damping: None }).unwrap();
    // the domain's other sides (which these meshes do not have) as symmetry planes, so that the
    // case check finds every side in a boundary
    let rest: Vec<String> = ["domain/y-", "domain/y+", "domain/z-", "domain/z+"].into_iter().filter(|d| !walls.contains(d)).map(String::from).collect();
    if !rest.is_empty() {
        let b = fluidcraft_case::setup::Boundary { surfaces: rest, kind: BoundaryKind::Symmetry, ..fluidcraft_case::setup::Boundary::default_wall("Other sides") };
        s.apply(SetupEdit::AddBoundary { region: "Tunnel".into(), boundary: b }).unwrap();
    }
    s
}

/// A 2D channel of length 1 and height 1, its patches named as the domain's sides.
fn channel(nx: usize, ny: usize) -> PolyMesh {
    BlockMesh::new_2d(nx, ny, [0.0, 0.0], [1.0, 1.0], 0.1)
        .side(0, "domain/x-", PatchKind::Patch)
        .side(1, "domain/x+", PatchKind::Patch)
        .side(2, "domain/y-", PatchKind::Wall)
        .side(3, "domain/y+", PatchKind::Wall)
        .build()
        .unwrap()
}

/// Steady iterations until `done` says so (given the solver and the residual of the x
/// velocity), at most `max`; returns how many.
fn run(s: &mut FvSolver, max: usize, done: impl Fn(&FvSolver, f64) -> bool) -> usize {
    for it in 1..=max {
        s.begin_step(1.0).unwrap();
        let r = s.outer_iter(&[]).unwrap();
        s.end_step().unwrap();
        let ux = r.residuals.iter().find(|r| r.field == "Ux").unwrap().value;
        if done(s, ux) {
            return it;
        }
    }
    panic!("not done in {max} iterations");
}

fn report(s: &FvSolver, label: &str) -> f64 {
    s.flow.source_report().iter().find(|r| r.1.starts_with(label)).map(|r| r.2).unwrap()
}

#[test]
fn a_driven_periodic_channel_runs_from_the_case() {
    let (rho, nu) = (800.0, 0.01);
    let mut setup = case(rho, nu, &["domain/y-", "domain/y+"], false);
    let mut pair = PeriodicPair::translation("Channel", &["domain/x-"], &["domain/x+"]);
    // 1 m/s through the 1 m × 0.1 m cross-section
    pair.drive = Some(FlowDrive::MassFlow { mass_flow: rho * 0.1 });
    setup.apply(SetupEdit::AddPeriodic { region: "Tunnel".into(), pair }).unwrap();
    assert!(setup.issues().iter().all(|i| !i.is_error()), "{:?}", setup.issues());
    let mesh = channel(3, 16);
    let (faces, boundary) = (mesh.n_faces(), mesh.n_faces() - mesh.n_internal_faces());
    let mut s = FvSolver::new(&setup, "Tunnel", mesh).unwrap();
    let it = run(&mut s, 3000, |s, ux| (report(s, "bulk velocity") - 1.0).abs() < 1e-9 && ux < 1e-9);
    // the pressure drop of plane Poiseuille flow, 12 μ U / H², to second order in the cell height
    let drop = -report(&s, "pressure gradient");
    let exact = 12.0 * rho * nu;
    assert!((drop / exact - 1.0).abs() < 0.01, "pressure drop {drop} Pa/m against {exact} after {it} iterations");
    // scenes draw the mesh as it came: the joined sides are boundaries there, with no wall values
    let fields = s.fields();
    let MeshView::Poly { mesh, .. } = fields.mesh_view(0) else { panic!("a polyhedral mesh") };
    assert_eq!((mesh.n_faces(), mesh.n_faces() - mesh.n_internal_faces()), (faces, boundary));
    let tau = fields.boundary_values(0, "Wall shear stress").unwrap();
    assert_eq!(tau.len(), 3 * boundary);
    let walls = mesh.patches().iter().filter(|p| p.name.starts_with("domain/y")).flat_map(|p| p.faces()).collect::<Vec<_>>();
    let ends = mesh.patches().iter().filter(|p| p.name.starts_with("domain/x")).flat_map(|p| p.faces()).collect::<Vec<_>>();
    let ni = mesh.n_internal_faces();
    assert!(walls.iter().all(|f| tau[3 * (f - ni)].is_finite()) && ends.iter().all(|f| tau[3 * (f - ni)].is_nan()));
    // the wall shear stress balances the pressure drop: 2 τ = H dp/dx
    let mean_tau = walls.iter().map(|f| tau[3 * (f - ni)].abs()).sum::<f64>() / walls.len() as f64;
    assert!((2.0 * mean_tau / drop - 1.0).abs() < 0.05, "wall shear {mean_tau} Pa against the drop {drop} Pa/m");
}

#[test]
fn a_pair_that_does_not_match_is_named_in_the_error() {
    let mut setup = case(1.0, 0.01, &["domain/y-"], false);
    setup.apply(SetupEdit::AddPeriodic { region: "Tunnel".into(), pair: PeriodicPair::translation("Crooked", &["domain/x-"], &["domain/y+"]) }).unwrap();
    let e = FvSolver::new(&setup, "Tunnel", channel(3, 5)).err().expect("the sides do not match");
    assert_eq!(e.node.unwrap().0, "regions/Tunnel/periodic/Crooked");
    assert!(e.message.starts_with("periodic pair Crooked:"), "{}", e.message);
    assert!(e.hint.unwrap().contains("mesh the two sides alike"));
}

/// Two blocks, 1 × 1 × 0.5 m each, along x, with different cells (4 × 3 × 2 and 3 × 5 × 3):
/// their common face at x = 1 is surface "Left/joint" on one side and "Right/joint" on the
/// other. The ends are the domain's x sides, the rest "Box/y" and "Box/z" (slip walls must
/// be normal to one axis each).
fn blocks() -> PolyMesh {
    let mut points = Vec::new();
    let mut cells: Vec<Vec<Vec<usize>>> = Vec::new();
    for (n, x0) in [([4usize, 3usize, 2usize], 0.0), ([3, 5, 3], 1.0)] {
        let base = points.len();
        let id = |i: usize, j: usize, k: usize| base + i + (n[0] + 1) * (j + (n[1] + 1) * k);
        for k in 0..=n[2] {
            for j in 0..=n[1] {
                for i in 0..=n[0] {
                    points.push([x0 + i as f64 / n[0] as f64, j as f64 / n[1] as f64, 0.5 * k as f64 / n[2] as f64]);
                }
            }
        }
        for k in 0..n[2] {
            for j in 0..n[1] {
                for i in 0..n[0] {
                    let c =
                        [id(i, j, k), id(i + 1, j, k), id(i + 1, j + 1, k), id(i, j + 1, k), id(i, j, k + 1), id(i + 1, j, k + 1), id(i + 1, j + 1, k + 1), id(i, j + 1, k + 1)];
                    cells.push(hex_faces(&c));
                }
            }
        }
    }
    let first = 5 * 4 * 3;
    let specs = [
        PatchSpec::new("Box/y", PatchKind::Wall),
        PatchSpec::new("Left/joint", PatchKind::Patch),
        PatchSpec::new("Right/joint", PatchKind::Patch),
        PatchSpec::new("domain/x-", PatchKind::Patch),
        PatchSpec::new("domain/x+", PatchKind::Patch),
        PatchSpec::new("Box/z", PatchKind::Wall),
    ];
    build(points, &cells, &specs, |f, p| {
        let on = |v: f64| p.iter().all(|q| (q[0] - v).abs() < 1e-12);
        if on(1.0) && f[0] < first {
            1
        } else if on(1.0) {
            2
        } else if on(0.0) {
            3
        } else if on(2.0) {
            4
        } else if p.iter().all(|q| q[1] == p[0][1]) {
            0
        } else {
            5
        }
    })
    .unwrap()
}

#[test]
fn uniform_flow_crosses_a_case_interface_unchanged() {
    let mut setup = case(1.0, 0.01, &["Box/y", "Box/z"], true);
    for (p, surfaces) in [("Box", ["y", "z"].as_slice()), ("Left", &["joint"]), ("Right", &["joint"])] {
        let surfaces = surfaces.iter().map(|s| s.to_string()).collect();
        setup.parts.add(Part { name: p.into(), file: format!("{p}.stl").into(), scale: 1.0, surfaces, provenance: Provenance::User });
    }
    let inlet = BoundaryKind::inlet(1.0, [1.0, 0.0, 0.0]);
    let add = |s: &mut Setup, name: &str, surface: &str, kind: BoundaryKind| {
        let b = fluidcraft_case::setup::Boundary { surfaces: vec![surface.into()], kind, ..fluidcraft_case::setup::Boundary::default_wall(name) };
        s.apply(SetupEdit::AddBoundary { region: "Tunnel".into(), boundary: b }).unwrap();
    };
    add(&mut setup, "In", "domain/x-", inlet);
    add(&mut setup, "Out", "domain/x+", BoundaryKind::Outlet { pressure: 0.0 });
    setup.apply(SetupEdit::AddInterface { region: "Tunnel".into(), interface: MeshInterface::new("Joint", &["Left/joint"], &["Right/joint"]) }).unwrap();
    assert!(setup.issues().iter().all(|i| !i.is_error()), "{:?}", setup.issues());
    let mut s = FvSolver::new(&setup, "Tunnel", blocks()).unwrap();
    // (the normalised residuals of a uniform flow compare round-off with round-off and do not
    // fall: watch the velocity itself)
    let stray = |s: &FvSolver| {
        let u = &s.flow.u;
        (0..s.flow.m.n_cells()).map(|c| (u[0].cells[c] - 1.0).abs().max(u[1].cells[c].abs()).max(u[2].cells[c].abs())).fold(0.0, f64::max)
    };
    run(&mut s, 400, |s, _| stray(s) < 1e-12);
    // all that comes in goes out: 1 m/s through 1 m × 0.5 m
    let m = &s.flow.m.mesh;
    let flow_at = |name: &str| m.patch(name).unwrap().faces().map(|f| s.flow.flux[f]).sum::<f64>();
    assert!((flow_at("domain/x-") + 0.5).abs() < 1e-12 && (flow_at("domain/x+") - 0.5).abs() < 1e-12);
}
