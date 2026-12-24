// SPDX-License-Identifier: AGPL-3.0-or-later
//! The same crown of a tree, and the same fan, in the lattice Boltzmann wind tunnel and in the finite volumes:
//! two methods that have only the zones' laws in common (`fluidcraft_case::zones`) must give the same flow. It
//! is laminar and steady, in a channel with sides that no air passes, on cells of the same size.
//!
//! The cells are coarse, so each solver is some per cent off. With cells half as large the two come together:
//! the fan's flow from 2.6 % apart to 0.2 %, the wind furthest behind the crown from 5.7 % of the stream to 2.0 %
//! (validation/lbm-zones-disks).

use fluidcraft::geometry::TriMesh;
use fluidcraft::solver::Face;
use fluidcraft::tunnel::{TunnelCase, TunnelFaces, TunnelOpts};
use fluidcraft_case::setup::{Domain, DomainUnit, FluidSide};
use fluidcraft_case::zones::{PhysicsZone, ZoneModel};
use fluidcraft_fv::actuator_disk::FanZone;
use fluidcraft_fv::simple::{FlowBc, Settings, Simple};
use fluidcraft_fv::sources::cells_in;
use fluidcraft_fv::vegetation::Leaves;
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::PatchKind;
use serde_json::json;
use std::sync::Mutex;

/// The stream (m/s), the air's density (kg/m³) and a viscosity (m²/s) that keeps the flow behind the zone steady.
const U: f64 = 2.0;
const RHO: f64 = 1.2;
const NU: f64 = 1.5e-3;
/// Cells (m), the channel's inlet and outlet and half of its width (m), and places behind the zone (cells' centres).
const DX: f64 = 0.01;
const ENDS: [f64; 2] = [-0.15, 0.33];
const HALF: f64 = 0.115;
const BEHIND: [f64; 3] = [0.055, 0.105, 0.205];

/// Of `zone` in one of the solvers: its figures by name, and the speed along the channel's middle at `BEHIND`, m/s.
type Flow = (Vec<(String, f64)>, [f64; 3]);

/// The wind tunnel is made around a part: a ball of 4 cm far downstream, in a corner.
fn lattice(zone: &PhysicsZone) -> Flow {
    let mesh = TriMesh::new(fluidcraft::stl::icosphere([0.27, 0.085, 0.085], 0.02, 2));
    let (lo, hi) = mesh.aabb();
    // (the outermost cells of the lattice are the inlet, the outlet and the mirrors)
    let side = HALF + 0.5 * DX;
    let domain = Domain {
        x_min: lo[0] - ENDS[0],
        x_max: ENDS[1] - hi[0],
        y_min: lo[1] + side,
        y_max: side - hi[1],
        z_min: lo[2] + side,
        z_max: side - hi[2],
        unit: DomainUnit::Metres,
        automatic: false,
        fluid: FluidSide::Around,
    };
    let faces = TunnelFaces { kinds: [[Face::Velocity, Face::Pressure], [Face::Symmetry; 2], [Face::Symmetry; 2]], ..TunnelFaces::legacy(U) };
    let o = TunnelOpts { speed: U, rho: RHO, nu: NU, cells: 4, domain: Some(domain), faces: Some(faces), zones: vec![zone.clone()], flow_throughs: 2.0, ..Default::default() };
    let mut c = TunnelCase::new(mesh, &o, false).unwrap();
    assert!(c.dims == [49, 25, 25] && !c.les, "{:?}, eddy viscosity {}", c.dims, c.les);
    while !c.done() {
        c.advance(250);
    }
    let figures = c.zones().figures().into_iter().map(|(_, (label, value, _))| (label, value)).collect();
    let speed = c.dx / c.dt;
    let s = c.sim.state();
    (figures, BEHIND.map(|x| s.sample_moments([x, 0.0, 0.0]).1[0] * speed))
}

fn finite_volumes(zone: &PhysicsZone) -> Flow {
    let n = ((2.0 * HALF) / DX).round() as usize;
    let mesh = BlockMesh::new([((ENDS[1] - ENDS[0]) / DX).round() as usize, n, n], [ENDS[0], -HALF, -HALF], [ENDS[1], HALF, HALF])
        .side(0, "inlet", PatchKind::Patch)
        .side(1, "outlet", PatchKind::Patch)
        .side(2, "left", PatchKind::Symmetry)
        .side(3, "right", PatchKind::Symmetry)
        .side(4, "below", PatchKind::Symmetry)
        .side(5, "above", PatchKind::Symmetry)
        .build()
        .unwrap();
    let bcs = [("inlet", FlowBc::inlet(|_| [U, 0.0, 0.0])), ("outlet", FlowBc::Outlet(0.0))];
    let mut s = Simple::new(FvMesh::new(mesh), &bcs, Settings { nu: NU, alpha_u: 0.8, alpha_p: 0.3, ..Default::default() }).unwrap();
    s.set_velocity(|_| [U, 0.0, 0.0]);
    match &zone.model {
        ZoneModel::Vegetation(v) => s.add_momentum_source(Box::new(Leaves::from_zone(zone, v, &s.m, [0.0, 0.0, 1.0]).unwrap())),
        ZoneModel::Fan(f) => {
            let fan = FanZone::build(&zone.name, &zone.shape, f, &cells_in(&s.m, &zone.shape), &s.m, RHO).unwrap();
            s.add_momentum_source(Box::new(fan));
        }
        m => panic!("{m:?}"),
    }
    let (iterations, r) = s.solve(1e-3, 600, |_, _| {});
    assert!(r.finite() && iterations < 600, "{iterations} iterations: {r:?}");
    // (forces come over the density)
    let figures = s.source_report().into_iter().map(|(_, label, value, unit)| (label, if unit == "m⁴/s²" { RHO * value } else { value })).collect();
    let centres = s.m.mesh.cell_centres();
    let at = |x: f64| centres.iter().position(|c| (c[0] - x).abs() < 1e-9 && c[1].abs() < 1e-9 && c[2].abs() < 1e-9).unwrap();
    (figures, BEHIND.map(|x| s.u[0].cells[at(x)]))
}

/// Run `zone` in both, and hold each of `figures` to `within` and the speed behind the zone to `behind` of the stream.
fn compare(zone: serde_json::Value, figures: &[(&str, f64)], behind: f64) {
    // one at a time: the finite volumes' threads wait for each other, and two runs at once take twice as long
    static ONE: Mutex<()> = Mutex::new(());
    let _one = ONE.lock().unwrap_or_else(|e| e.into_inner());
    let zone: PhysicsZone = serde_json::from_value(zone).unwrap();
    let (a, b) = std::thread::scope(|t| {
        let a = t.spawn(|| lattice(&zone));
        (a.join().unwrap(), finite_volumes(&zone))
    });
    println!("lattice {a:?}\nfinite volumes {b:?}");
    for (label, within) in figures {
        let of = |f: &Flow| f.0.iter().find(|(l, _)| l == label).unwrap_or_else(|| panic!("no {label} in {:?}", f.0)).1;
        assert!((of(&a) / of(&b) - 1.0).abs() < *within, "{label}: {} on the lattice, {} in the finite volumes", of(&a), of(&b));
    }
    for ((x, a), b) in BEHIND.iter().zip(a.1).zip(b.1) {
        assert!((a - b).abs() < behind * U, "{x} m behind: {a} m/s on the lattice, {b} in the finite volumes");
    }
}

/// A round crown, six cells across, that would take twice the dynamic pressure from the air through its middle: some
/// of it goes round.
#[test]
fn a_crown_takes_as_much_of_the_wind_in_both() {
    let crown = json!({"name": "Crown", "shape": {"type": "sphere", "centre": [0, 0, 0], "radius": 0.03}, "model": {"type": "vegetation", "leaf_area_density": 160.0, "drag": 0.2}});
    compare(crown, &[("force x", 0.01), ("mean speed among the leaves", 0.01)], 0.065);
}

/// A fan with a falling curve, eight cells across.
#[test]
fn a_fan_moves_as_much_air_in_both() {
    let fan = json!({"name": "Fan", "shape": {"type": "cylinder", "centre": [0, 0, 0], "axis": [1, 0, 0], "radius": 0.04, "length": 0.03},
        "model": {"type": "fan", "curve": [{"flow": 0.0, "pressure_rise": 7.2}, {"flow": 0.018, "pressure_rise": 0.0}]}});
    compare(fan, &[("Volume flow", 0.03), ("Pressure rise", 0.06)], 0.04);
}
