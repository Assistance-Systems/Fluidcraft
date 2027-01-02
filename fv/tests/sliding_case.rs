// SPDX-License-Identifier: AGPL-3.0-or-later
//! A rotating zone set up in a case as a sliding mesh and run through the solver contract
//! ([`FvSolver`], `fluidcraft_fv::interface::case`), on small meshes:
//!
//! * circular Couette flow between a turning inner cylinder (R₁ = 1, Ω = 1 rad/s) and a resting
//!   outer one (R₂ = 2), the inner half of the gap meshed on its own and turning with the
//!   cylinder: the exact profile u_θ = A r + B / r is steady in the resting frame and stays
//!   while the mesh turns underneath it, and the torque on the cylinder is the exact one,
//!   T = −4π μ Ω R₁² R₂² / (R₂² − R₁²) per unit length (Batchelor 1967, ch. 4); the rotor
//!   summary reports it, scenes draw the rotor where it stands;
//! * flow along an annular duct whose downstream half turns: what comes in leaves, and all of
//!   it crosses the sliding interface, every step (Rai 1986);
//! * a restart: a run stopped and continued from its checkpoint goes on bit for bit;
//! * a frozen rotor and a sliding mesh on the same axisymmetric case agree, the sliding run
//!   starting from the frozen-rotor result as the advisor suggests.

use fluidcraft_case::checkpoint::{Checkpointable, Reader, Writer};
use fluidcraft_case::field::MeshView;
use fluidcraft_case::setup::Setup;
use fluidcraft_case::solver::{step_coupled, ReportQuantity, ReportSpec, Solver};
use fluidcraft_fv::solver::FvSolver;
use fluidcraft_mesh::block::hex_faces;
use fluidcraft_mesh::build::{build, PatchSpec};
use fluidcraft_mesh::{PatchKind, PolyMesh};
use serde_json::json;
use std::f64::consts::PI;

const R1: f64 = 1.0;
const RM: f64 = 1.5;
const R2: f64 = 2.0;
const DEPTH: f64 = 0.1;
const RHO: f64 = 1000.0;
/// μ, Pa·s: ν = 0.1 m²/s.
const MU: f64 = 100.0;
/// Ω, rad/s.
const OMEGA: f64 = 1.0;

fn rpm() -> f64 {
    OMEGA * 30.0 / PI
}

/// Two rings about z, one cell deep: r from R₁ to R_m in `n1` × `t1` cells (across × round),
/// the rotor, and from R_m to R₂ in `n2` × `t2` cells, the stator, touching at R_m without
/// sharing points. Patches: inner (r = R₁), rotor_out and stator_in (r = R_m), outer (r = R₂)
/// and frontAndBack.
fn rings(n1: usize, t1: usize, n2: usize, t2: usize) -> PolyMesh {
    let mut points = Vec::new();
    let mut cells = Vec::new();
    let mut first_outer = 0;
    for (k, (nr, nt, r0, r1)) in [(n1, t1, R1, RM), (n2, t2, RM, R2)].into_iter().enumerate() {
        let base = points.len();
        if k == 1 {
            first_outer = base;
        }
        let id = |i: usize, j: usize, z: usize| base + i + (nr + 1) * (j % nt + nt * z);
        for z in 0..2 {
            for j in 0..nt {
                for i in 0..=nr {
                    let (r, t) = (r0 + (r1 - r0) * i as f64 / nr as f64, 2.0 * PI * j as f64 / nt as f64);
                    points.push([r * t.cos(), r * t.sin(), DEPTH * z as f64]);
                }
            }
        }
        for j in 0..nt {
            for i in 0..nr {
                let c = [id(i, j, 0), id(i + 1, j, 0), id(i + 1, j + 1, 0), id(i, j + 1, 0), id(i, j, 1), id(i + 1, j, 1), id(i + 1, j + 1, 1), id(i, j + 1, 1)];
                cells.push(hex_faces(&c));
            }
        }
    }
    let specs = [
        PatchSpec::new("inner", PatchKind::Wall),
        PatchSpec::new("rotor_out", PatchKind::Patch),
        PatchSpec::new("stator_in", PatchKind::Patch),
        PatchSpec::new("outer", PatchKind::Wall),
        PatchSpec::new("frontAndBack", PatchKind::Empty),
    ];
    build(points, &cells, &specs, |f, p| {
        let r = |q: &[f64; 3]| (q[0] * q[0] + q[1] * q[1]).sqrt();
        let at = |v: f64| p.iter().all(|q| (r(q) - v).abs() < 1e-9);
        if p.iter().all(|q| q[2] == p[0][2]) {
            4
        } else if at(R1) {
            0
        } else if at(R2) {
            3
        } else if f[0] < first_outer {
            1
        } else {
            2
        }
    })
    .unwrap()
}

/// The fluid in the gap, laminar, `time` steady or transient, with the zone "Rotor zone"
/// (a cylinder of radius R_m about z) solved as `mode`, the inner wall turning with it and the
/// interface "Slide" between the rotor's and the stator's rings.
fn couette_case(time: &str, mode: &str) -> Setup {
    serde_json::from_value(json!({
        "materials": [{"name": "Oil", "density": RHO, "viscosity": MU}],
        "physics": [{"name": "Flow", "phases": {"type": "single", "material": "Oil"}, "time": time,
                     "turbulence": "laminar", "gravity": null, "initial": {"type": "uniform", "velocity": [0.0, 0.0, 0.0]}}],
        "regions": [{"name": "Gap", "physics": "Flow",
                     "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": [
                        {"name": "Rotor", "surfaces": ["inner"], "type": "wall", "motion": {"type": "with_zone", "zone": "Rotor zone"}},
                        {"name": "Casing", "surfaces": ["outer"], "type": "wall"}],
                     "interfaces": [{"name": "Slide", "side_a": ["rotor_out"], "side_b": ["stator_in"]}],
                     "zones": [{"name": "Rotor zone", "shape": {"type": "cylinder", "centre": [0.0, 0.0, 0.05], "axis": [0.0, 0.0, 1.0], "radius": RM, "length": 1.0},
                                "model": {"type": "rotating", "rpm": rpm(), "mode": mode}}]}]
    }))
    .unwrap()
}

/// The exact circular Couette flow at `x`.
fn exact(x: [f64; 3]) -> [f64; 3] {
    let d = R2 * R2 - R1 * R1;
    let (a, b) = (-OMEGA * R1 * R1 / d, OMEGA * R1 * R1 * R2 * R2 / d);
    let r = (x[0] * x[0] + x[1] * x[1]).sqrt();
    let ut = a * r + b / r;
    [-ut * x[1] / r, ut * x[0] / r, 0.0]
}

/// Torque of the fluid on the inner cylinder (report on surface "inner" about z), N·m.
fn torque(s: &FvSolver) -> f64 {
    let report = ReportSpec { id: "Torque".into(), quantity: ReportQuantity::Moment { body: Some("inner".into()), axis: [0.0, 0.0, 1.0], origin: [0.0; 3] } };
    s.sample(&[report])[0].value
}

/// The exact torque on the inner cylinder, N·m.
fn exact_torque() -> f64 {
    -4.0 * PI * MU * OMEGA * R1 * R1 * R2 * R2 / (R2 * R2 - R1 * R1) * DEPTH
}

/// The largest difference of the cell velocities from `want` (by cell centre), m/s.
fn velocity_error(s: &FvSolver, want: impl Fn(usize, [f64; 3]) -> [f64; 3]) -> f64 {
    let cc = s.flow.m.mesh.cell_centres();
    (0..s.flow.m.n_cells())
        .map(|c| {
            let w = want(c, cc[c]);
            (0..3).map(|i| (s.flow.u[i].cells[c] - w[i]).abs()).fold(0.0, f64::max)
        })
        .fold(0.0, f64::max)
}

/// Net flux out of every cell, relative to the flux through its faces: the largest.
fn imbalance(s: &FvSolver) -> f64 {
    let m = &s.flow.m;
    let flux = &s.flow.flux;
    let (own, nb, ni) = (m.mesh.owner(), m.mesh.neighbour(), m.n_internal());
    let (mut net, mut through) = (vec![0.0; m.n_cells()], vec![0.0; m.n_cells()]);
    for f in 0..m.mesh.n_faces() {
        net[own[f]] += flux[f];
        through[own[f]] += flux[f].abs();
        if f < ni {
            net[nb[f]] -= flux[f];
            through[nb[f]] += flux[f].abs();
        }
    }
    (0..m.n_cells()).map(|c| net[c].abs() / through[c].max(1e-300)).fold(0.0, f64::max)
}

#[test]
fn couette_flow_stays_exact_while_the_rotor_zone_slides_and_its_torque_is_reported() {
    let mut s = FvSolver::new(&couette_case("transient", "sliding_mesh"), "Gap", rings(4, 96, 4, 80)).unwrap();
    assert!(s.warnings().is_empty(), "{:?}", s.warnings());
    // the automatic time step turns the rotor by 1°
    let dt = s.max_dt().unwrap();
    assert!((dt - (PI / 180.0) / OMEGA).abs() < 1e-12, "{dt}");
    s.flow.set_velocity(exact);
    let steps = 12;
    let dt = 0.05;
    for step in 0..steps {
        step_coupled(&mut s, &mut [], dt, 40, 0.0).unwrap();
        let worst = imbalance(&s);
        assert!(worst < 1e-7, "step {step}: a cell's net flux is {worst} of its through-flow");
        // the space conservation law: the cells keep their volumes, so their faces sweep nothing
        let mm = s.flow.motion.as_ref().expect("the mesh moves");
        let (own, nb, ni) = (s.flow.m.mesh.owner(), s.flow.m.mesh.neighbour(), s.flow.m.n_internal());
        let mut swept = vec![0.0; s.flow.m.n_cells()];
        for (f, q) in mm.mesh_flux.iter().enumerate() {
            swept[own[f]] += q;
            if f < ni {
                swept[nb[f]] -= q;
            }
        }
        let vol = s.flow.m.mesh.cell_volumes();
        let gcl = (0..swept.len()).map(|c| swept[c].abs() * dt / vol[c]).fold(0.0, f64::max);
        assert!(gcl < 1e-12, "step {step}: a cell's faces sweep {gcl} of its volume");
    }
    // the zone turned by 0.6 rad; the flow stayed (the mesh's own error is about 0.006 of the
    // wall speed ΩR₁ = 1 m/s here)
    let error = velocity_error(&s, |_, x| exact(x));
    assert!(error < 0.01, "largest velocity error {error} m/s");
    let ratio = torque(&s) / exact_torque();
    assert!((ratio - 1.0).abs() < 0.02, "torque {} N·m against {} N·m", torque(&s), exact_torque());
    // the rotor summary has the zone's torque, and the zone how far it turned
    let lines = s.report_lines();
    let rotor = lines.iter().find(|l| l.starts_with("rotating zone Rotor zone")).unwrap_or_else(|| panic!("{lines:?}"));
    assert!(rotor.contains("torque"), "{rotor}");
    assert!(lines.iter().any(|l| l.starts_with("sliding zone Rotor zone: turned 34.4°")), "{lines:?}");
    assert!(lines.iter().any(|l| l.starts_with("sliding interface Slide")), "{lines:?}");
    // the relative velocity is u − Ω × r on the rotor's cells: the fluid at the wall turns with it
    let rel = s.fields().cell_values(0, "Relative velocity").expect("a relative velocity");
    let cc = s.flow.m.mesh.cell_centres();
    let c = (0..cc.len()).min_by(|&a, &b| cc[a][0].hypot(cc[a][1]).total_cmp(&cc[b][0].hypot(cc[b][1]))).unwrap();
    let r = cc[c][0].hypot(cc[c][1]);
    let w = (-cc[c][1] * rel[3 * c] + cc[c][0] * rel[3 * c + 1]) / r;
    let e = exact(cc[c]);
    let want = (-cc[c][1] * e[0] + cc[c][0] * e[1]) / r - OMEGA * r;
    assert!((w - want).abs() < 0.02, "relative swirl {w} m/s next to the rotor, {want} m/s exact");
    // scenes draw the mesh as it came with the rotor turned to where it stands: the same cells
    let MeshView::Poly { mesh, .. } = s.fields().mesh_view(0) else { panic!("a polyhedral mesh") };
    assert_eq!(mesh.n_cells(), s.flow.m.n_cells());
    let off = mesh.cell_centres().iter().zip(cc).map(|(a, b)| (0..3).map(|i| (a[i] - b[i]).abs()).fold(0.0, f64::max)).fold(0.0, f64::max);
    assert!(off < 1e-9, "the drawn cells are {off} m off the solved ones");
    // the boundary values on the drawn mesh: the interfaces are no boundary there (NaN)
    let tau = s.fields().boundary_values(0, "Wall shear stress").expect("wall shear stress");
    assert_eq!(tau.len(), 3 * (mesh.n_faces() - mesh.n_internal_faces()));
}

/// The gap of [`rings`] `nz` cells long along z (z from 0 to 0.5), 2 cells across each ring, 3D:
/// the rotor's ring (`t1` cells round) and the stator's (`t2`), touching at r = R_m. Patches:
/// hub (r = R₁), rotor_out and stator_in (r = R_m), casing (r = R₂), rotor_inlet and rotor_end
/// (the rotor's ends, z = 0 and 0.5), stator_start and outlet (the stator's).
fn stack(t1: usize, t2: usize, nz: usize) -> PolyMesh {
    let (nr, len) = (2, 0.5);
    let mut points = Vec::new();
    let mut cells = Vec::new();
    let mut first_outer = 0;
    for (k, (nt, r0, r1)) in [(t1, R1, RM), (t2, RM, R2)].into_iter().enumerate() {
        let base = points.len();
        if k == 1 {
            first_outer = base;
        }
        let id = |i: usize, j: usize, z: usize| base + i + (nr + 1) * (j % nt + nt * z);
        for z in 0..=nz {
            for j in 0..nt {
                for i in 0..=nr {
                    let (r, t) = (r0 + (r1 - r0) * i as f64 / nr as f64, 2.0 * PI * j as f64 / nt as f64);
                    points.push([r * t.cos(), r * t.sin(), len * z as f64 / nz as f64]);
                }
            }
        }
        for z in 0..nz {
            for j in 0..nt {
                for i in 0..nr {
                    let c =
                        [id(i, j, z), id(i + 1, j, z), id(i + 1, j + 1, z), id(i, j + 1, z), id(i, j, z + 1), id(i + 1, j, z + 1), id(i + 1, j + 1, z + 1), id(i, j + 1, z + 1)];
                    cells.push(hex_faces(&c));
                }
            }
        }
    }
    let names = ["hub", "rotor_out", "stator_in", "casing", "rotor_inlet", "rotor_end", "stator_start", "outlet"];
    let specs: Vec<PatchSpec> = names
        .iter()
        .map(|&n| PatchSpec::new(n, if n.ends_with("_out") || n.ends_with("_in") || n.contains("inlet") || n == "outlet" { PatchKind::Patch } else { PatchKind::Wall }))
        .collect();
    build(points, &cells, &specs, |f, p| {
        let r = |q: &[f64; 3]| (q[0] * q[0] + q[1] * q[1]).sqrt();
        let at = |v: f64| p.iter().all(|q| (r(q) - v).abs() < 1e-9);
        let rotor = f[0] < first_outer;
        let end = |z: f64| p.iter().all(|q| (q[2] - z).abs() < 1e-12);
        match (rotor, end(0.0), end(len)) {
            (true, true, _) => 4,
            (true, _, true) => 5,
            (false, true, _) => 6,
            (false, _, true) => 7,
            _ if at(R1) => 0,
            _ if at(R2) => 3,
            (true, ..) => 1,
            (false, ..) => 2,
        }
    })
    .unwrap()
}

#[test]
fn all_the_flow_crosses_the_sliding_interface_every_step() {
    // fluid comes in at the rotor's end, crosses the sliding interface outwards and leaves at
    // the stator's other end
    let case: Setup = serde_json::from_value(json!({
        "materials": [{"name": "Oil", "density": RHO, "viscosity": MU}],
        "physics": [{"name": "Flow", "phases": {"type": "single", "material": "Oil"}, "time": "transient",
                     "turbulence": "laminar", "gravity": null, "initial": {"type": "uniform", "velocity": [0.0, 0.0, 0.0]}}],
        "regions": [{"name": "Gap", "physics": "Flow",
                     "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": [
                        {"name": "Inlet", "surfaces": ["rotor_inlet"], "type": "inlet", "speed": 1.0, "direction": [0.0, 0.0, 1.0]},
                        {"name": "Outlet", "surfaces": ["outlet"], "type": "outlet", "pressure": 0.0},
                        {"name": "Hub", "surfaces": ["hub"], "type": "wall", "motion": {"type": "with_zone", "zone": "Rotor zone"}},
                        {"name": "Rotor end", "surfaces": ["rotor_end"], "type": "wall"},
                        {"name": "Casing", "surfaces": ["casing", "stator_start"], "type": "wall"}],
                     "interfaces": [{"name": "Slide", "side_a": ["rotor_out"], "side_b": ["stator_in"]}],
                     "zones": [{"name": "Rotor zone", "shape": {"type": "cylinder", "centre": [0.0, 0.0, 0.25], "axis": [0.0, 0.0, 1.0], "radius": RM, "length": 1.0},
                                "model": {"type": "rotating", "rpm": 30.0, "mode": "sliding_mesh"}}]}]
    }))
    .unwrap();
    let mut s = FvSolver::new(&case, "Gap", stack(40, 32, 3)).unwrap();
    assert!(s.warnings().is_empty(), "{:?}", s.warnings());
    let dt = 4.0 * s.max_dt().unwrap();
    let flux_of = |s: &FvSolver, patch: &str| s.flow.m.mesh.patch(patch).unwrap().faces().map(|f| s.flow.flux[f]).sum::<f64>();
    // (the area of the inlet's polygons, a little less than π (R_m² − R₁²))
    let want: f64 = s.flow.m.mesh.patch("rotor_inlet").unwrap().faces().map(|f| s.flow.m.mesh.face_areas()[f][2].abs()).sum();
    for step in 0..5 {
        step_coupled(&mut s, &mut [], dt, 30, 0.0).unwrap();
        let (q_in, q_out) = (-flux_of(&s, "rotor_inlet"), flux_of(&s, "outlet"));
        // what crosses r = R_m (the interface's pieces) outwards
        let m = &s.flow.m.mesh;
        let (fc, sf) = (m.face_centres(), m.face_areas());
        let across: f64 = (0..m.n_internal_faces())
            .filter(|&f| (fc[f][0].hypot(fc[f][1]) - RM).abs() < 0.01)
            .map(|f| s.flow.flux[f] * (sf[f][0] * fc[f][0] + sf[f][1] * fc[f][1]).signum())
            .sum();
        assert!((q_in - want).abs() < 1e-9 * want, "step {step}: {q_in} m³/s in, {want} wanted");
        assert!((q_out - q_in).abs() < 1e-6 * q_in, "step {step}: {q_out} m³/s out of {q_in}");
        assert!((across - q_in).abs() < 1e-6 * q_in, "step {step}: {across} m³/s across the interface of {q_in}");
        let worst = imbalance(&s);
        assert!(worst < 1e-6, "step {step}: a cell's net flux is {worst} of its through-flow");
    }
    // the hub swirls the fluid the way it turns
    let cc = s.flow.m.mesh.cell_centres();
    let swirl: f64 = (0..cc.len()).map(|c| -cc[c][1] * s.flow.u[0].cells[c] + cc[c][0] * s.flow.u[1].cells[c]).sum();
    assert!(swirl > 0.0, "angular momentum {swirl}");
}

fn checkpoint(s: &FvSolver) -> Reader {
    let mut w = Writer::new();
    s.save(&mut w);
    Reader::new(w.finish()).unwrap()
}

#[test]
fn a_restarted_sliding_run_goes_on_bit_for_bit() {
    let case = couette_case("transient", "sliding_mesh");
    let mesh = rings(3, 40, 3, 32);
    let dt = 0.1;
    let run = |s: &mut FvSolver, n: usize| {
        for _ in 0..n {
            step_coupled(s, &mut [], dt, 8, 0.0).unwrap();
        }
    };
    // the rotor starts from rest: the flow develops
    let mut a = FvSolver::new(&case, "Gap", mesh.clone()).unwrap();
    run(&mut a, 3);
    let mut r = checkpoint(&a);
    run(&mut a, 3);
    let mut b = FvSolver::new(&case, "Gap", mesh).unwrap();
    b.load(&mut r).unwrap();
    run(&mut b, 3);
    assert_eq!(a.time().to_bits(), b.time().to_bits());
    assert_eq!(a.flow.m.mesh.n_faces(), b.flow.m.mesh.n_faces());
    let bits = |v: &[f64]| v.iter().map(|x| x.to_bits()).collect::<Vec<u64>>();
    for i in 0..3 {
        assert_eq!(bits(&a.flow.u[i].cells), bits(&b.flow.u[i].cells), "velocity component {i}");
    }
    assert_eq!(bits(&a.flow.p.cells), bits(&b.flow.p.cells), "pressure");
    assert_eq!(bits(&a.flow.flux), bits(&b.flow.flux), "face fluxes");
    let pts = |s: &FvSolver| s.flow.m.mesh.points().iter().flat_map(|p| p.map(f64::to_bits)).collect::<Vec<u64>>();
    assert_eq!(pts(&a), pts(&b), "the rotor stands where it stood");
    assert_eq!(torque(&a).to_bits(), torque(&b).to_bits());
}

#[test]
fn a_sliding_run_started_from_a_frozen_rotor_agrees_with_it() {
    let mesh = rings(4, 96, 4, 80);
    // the steady frozen rotor on the same mesh and interface
    let mut frozen = FvSolver::new(&couette_case("steady", "frozen_rotor"), "Gap", mesh.clone()).unwrap();
    for _ in 0..250 {
        step_coupled(&mut frozen, &mut [], 1.0, 1, 0.0).unwrap();
    }
    let frozen_error = velocity_error(&frozen, |_, x| exact(x));
    assert!(frozen_error < 0.03, "frozen rotor: largest velocity error {frozen_error} m/s");
    // (u_r, u_θ) of every cell: the rotor's cells move round, their radii stay
    let polar = |s: &FvSolver, c: usize| {
        let x = s.flow.m.mesh.cell_centres()[c];
        let r = x[0].hypot(x[1]);
        let (ux, uy) = (s.flow.u[0].cells[c], s.flow.u[1].cells[c]);
        [(x[0] * ux + x[1] * uy) / r, (-x[1] * ux + x[0] * uy) / r]
    };
    let u: Vec<[f64; 2]> = (0..frozen.flow.m.n_cells()).map(|c| polar(&frozen, c)).collect();
    let frozen_torque = torque(&frozen);
    // the sliding mesh starts from it (a checkpoint without the zone's angle) and keeps it
    let mut sliding = FvSolver::new(&couette_case("transient", "sliding_mesh"), "Gap", mesh).unwrap();
    sliding.load(&mut checkpoint(&frozen)).unwrap();
    let dt = sliding.max_dt().unwrap();
    for _ in 0..10 {
        step_coupled(&mut sliding, &mut [], dt, 40, 0.0).unwrap();
    }
    let diff = (0..u.len()).map(|c| (0..2).map(|i| (polar(&sliding, c)[i] - u[c][i]).abs()).fold(0.0, f64::max)).fold(0.0, f64::max);
    // the two discretisations differ by about the mesh's own error
    assert!(diff < 0.005, "the sliding mesh moved {diff} m/s from the frozen rotor's flow");
    let ratio = torque(&sliding) / frozen_torque;
    assert!((ratio - 1.0).abs() < 0.02, "torque {} N·m against {frozen_torque} N·m of the frozen rotor", torque(&sliding));
}

/// Both rotor motions take the same mesh, also where the seam between the rotor's part and the stator's is a coarse polygon, divided
/// otherwise on its two sides: a sliding run starts from a frozen rotor's.
#[test]
fn a_frozen_rotor_takes_the_coarse_seam_that_a_sliding_one_takes() {
    let mesh = rings(3, 20, 3, 14);
    for (time, mode) in [("transient", "sliding_mesh"), ("steady", "frozen_rotor")] {
        let s = FvSolver::new(&couette_case(time, mode), "Gap", mesh.clone()).unwrap_or_else(|e| panic!("{mode}: {}", e.message));
        // the pieces of the seam stand for both sides' faces in full: every cell is as large as it was
        let worst = s.flow.m.mesh.cell_volumes().iter().zip(mesh.cell_volumes()).map(|(a, b)| (a / b - 1.0).abs()).fold(0.0, f64::max);
        assert!(worst < 1e-12, "{mode}: a cell's volume changed by {worst:e} of it");
    }
}

#[test]
fn a_sliding_zone_without_an_interface_around_it_is_refused_with_the_fix() {
    let mut case = couette_case("transient", "sliding_mesh");
    case.regions.0[0].interfaces.0.clear();
    case.regions.0[0].boundaries.0[1].surfaces.extend(["rotor_out".to_string(), "stator_in".to_string()]);
    let e = FvSolver::new(&case, "Gap", rings(2, 24, 2, 20)).err().expect("refused");
    assert!(e.message.contains("interface"), "{}", e.message);
    assert!(e.hint.as_deref().is_some_and(|h| h.contains("interface.add") && h.contains("frozen rotor")), "{:?}", e.hint);
    // steady physics: the zone cannot turn
    let e = FvSolver::new(&couette_case("steady", "sliding_mesh"), "Gap", rings(2, 24, 2, 20)).err().expect("refused");
    assert!(e.message.contains("steady"), "{}", e.message);
    assert!(e.hint.as_deref().is_some_and(|h| h.contains("transient")), "{:?}", e.hint);
    // a wall at rest on the rotor's cells that is no surface of revolution would move through
    // the fluid: here the rotor's own cylinder told to stand still is fine, being one
    let mut case = couette_case("transient", "sliding_mesh");
    case.regions.0[0].boundaries.0[0].motion = None;
    let s = FvSolver::new(&case, "Gap", rings(2, 24, 2, 20)).expect("a cylinder at rest in the zone slides along itself");
    assert!(s.report_lines().iter().all(|l| !l.starts_with("rotating zone")), "{:?}", s.report_lines());
}
