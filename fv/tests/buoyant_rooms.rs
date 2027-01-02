// SPDX-License-Identifier: AGPL-3.0-or-later
//! Closed rooms and tanks whose fluid is moved by its own weight, on every shape of cell: they come to rest where the layers lie still,
//! never rush on the way, and lose the heat that they get (`simple::steady`, `simple::ways`).

use fluidcraft_fv::ops::TimeScheme;
use fluidcraft_fv::scalar::{Buoyancy, BuoyancyTerm, ScalarBc, ScalarSpec};
use fluidcraft_fv::simple::{FlowBc, Settings, Simple};
use fluidcraft_fv::{FvMesh, V3};
use fluidcraft_mesh::block::{BlockMesh, CellShape};
use fluidcraft_mesh::geom::norm;
use fluidcraft_mesh::PatchKind;

const SHAPES: [CellShape; 4] = [CellShape::Hex, CellShape::Prism, CellShape::Tet, CellShape::Poly];
const WALLS: [&str; 6] = ["west", "east", "south", "north", "floor", "roof"];
const G: V3 = [0.0, 0.0, -9.80665];

/// A closed box of cells of `shape`, at rest, with what the walls do to the temperature, which starts at `start`: the solver's own
/// settings for such cells (`FvSolver::new`), and the fluid lighter by `beta` for each kelvin.
fn closed(shape: CellShape, n: [usize; 3], size: V3, [nu, pr, beta]: [f64; 3], start: f64, walls: &[(&str, ScalarBc)]) -> Simple {
    let mut b = BlockMesh::new(n, [0.0; 3], size).shape(shape);
    for (i, name) in WALLS.into_iter().enumerate() {
        b = b.side(i, name, PatchKind::Wall);
    }
    let (alpha_p, non_orth_correctors) = match shape {
        CellShape::Tet => (0.7, 1),
        CellShape::Poly => (0.7, 0),
        _ => (1.0, 1),
    };
    let settings = Settings { nu, alpha_u: 0.6, alpha_p, non_orth_correctors, ..Default::default() };
    let mut s = Simple::new(FvMesh::new(b.build().unwrap()), &WALLS.map(|p| (p, FlowBc::Wall([0.0; 3]))), settings).unwrap();
    s.limit_convection = shape == CellShape::Tet;
    let t = walls.iter().fold(ScalarSpec::temperature(nu, pr, start), |t, (p, bc)| t.bc(p, bc.clone()));
    let t = s.add_scalar(t).unwrap();
    s.set_buoyancy(Buoyancy { gravity: G, terms: vec![BuoyancyTerm { scalar: t, beta, reference: start }] }).unwrap();
    s
}

const AIR: [f64; 3] = [1.5e-5, 0.71, 1.0 / 293.15];

fn fastest(s: &Simple) -> f64 {
    let speed = |c: usize| (0..3).map(|i| s.u[i].cells[c].powi(2)).sum::<f64>().sqrt();
    // (`f64::max` passes over a value that is not a number)
    (0..s.m.n_cells()).map(speed).inspect(|v| assert!(v.is_finite(), "{v} m/s")).fold(0.0, f64::max)
}

/// What comes in through the walls `patches`, over ρ c_p, K m³/s.
fn heat_in(s: &Simple, patches: &[&str]) -> f64 {
    s.scalar_wall_flux(0, patches).iter().map(|(f, q)| q * norm(s.m.mesh.face_areas()[*f])).sum()
}

/// Air that is cold at the floor and warm under the roof lies still, and the heat goes through it as through a solid. Up to 0.14.0 the air
/// of this room went at up to 83 m/s on hexahedra and 626 m/s on tetrahedra. (On slanted cells a circulation is left for a while that hardly
/// carries any heat.)
#[test]
fn a_room_warm_above_comes_to_rest() {
    for shape in SHAPES {
        let walls = [("floor", ScalarBc::Value(288.15)), ("roof", ScalarBc::Value(298.15))];
        let mut s = closed(shape, [8, 8, 6], [4.0, 4.0, 2.5], AIR, 293.15, &walls);
        let mut most = 0.0f64;
        for _ in 0..250 {
            s.iterate();
            most = most.max(fastest(&s));
        }
        let still = AIR[0] / AIR[1] * 10.0 / 2.5 * 16.0;
        let (up, down) = (heat_in(&s, &["roof"]) / still, -heat_in(&s, &["floor"]) / still);
        let (moves, off) = if matches!(shape, CellShape::Hex | CellShape::Prism) { (1e-5, 1e-3) } else { (0.06, 0.1) };
        assert!(most < 0.3 && fastest(&s) < moves, "{shape:?}: {most} m/s on the way, {} at the end", fastest(&s));
        assert!((up - 1.0).abs() < off && (down - 1.0).abs() < off, "{shape:?}: {up} of the heat of still air goes in and {down} out");
    }
}

/// In time too: warm air under the roof and cold air at the floor, with a border between them that is thinner than a cell, stay where
/// they are. Up to 0.14.0 such air went at 0.09 m/s after 4 s on hexahedra and at 0.14 m/s on tetrahedra, faster and faster.
#[test]
fn layered_air_lies_still_in_time() {
    for shape in SHAPES {
        let walls = [("floor", ScalarBc::Value(288.15)), ("roof", ScalarBc::Value(298.15))];
        let mut s = closed(shape, [8, 8, 6], [4.0, 4.0, 2.5], AIR, 293.15, &walls);
        s.set_scalar(0, |x| 293.15 + 5.0 * ((x[2] - 1.25) / 0.4).tanh());
        s.start_transient(0.1, TimeScheme::Bdf2);
        for step in 1..=40 {
            s.step(20, 1e-4);
            assert!(fastest(&s) < 2e-5, "{shape:?}: {} m/s in step {step}", fastest(&s));
        }
    }
}

/// A floor warmer than the air stirs the room, at no more than some tenths of a metre a second.
#[test]
fn a_room_with_a_warm_floor_does_not_rush() {
    for shape in SHAPES {
        let walls = [("floor", ScalarBc::Value(298.15)), ("roof", ScalarBc::Value(288.15))];
        let mut s = closed(shape, [6, 6, 5], [4.0, 4.0, 2.5], AIR, 293.15, &walls);
        let mut most = 0.0f64;
        for _ in 0..120 {
            s.iterate();
            most = most.max(fastest(&s));
        }
        // (all of its weight over the whole height would give it √(2 g β ΔT H) = 1.3 m/s)
        assert!((0.02..0.6).contains(&most), "{shape:?}: {most} m/s");
    }
}

/// A tank of water with a heater of 500 W in one side, which it loses through the others: from the first iterations on it loses what it
/// gets, though its temperature has 13 K to go, and it stirs slowly. (On slanted cells the values on the walls and the slopes beside them hang
/// on each other: in the first iterations they are half a per cent from agreeing.)
#[test]
fn a_heated_tank_loses_what_it_gets() {
    let rho_cp = 998.0 * 4182.0;
    for shape in SHAPES {
        let cold = |p: &'static str| (p, ScalarBc::Convection { h: 10.0 / rho_cp, ambient: 293.15 });
        let walls = [("west", ScalarBc::Flux(500.0 / 1.5 / rho_cp)), cold("east"), cold("south"), cold("north"), cold("floor"), cold("roof")];
        let mut s = closed(shape, [6, 6, 8], [1.0, 1.0, 1.5], [1e-6, 7.0, 3.8e-4], 313.15, &walls);
        let mut most = 0.0f64;
        for it in 1..=80 {
            s.iterate();
            most = most.max(fastest(&s));
            let out = -rho_cp * heat_in(&s, &WALLS[1..]);
            assert!((out - 500.0).abs() < if it < 5 { 3.0 } else { 1.0 }, "{shape:?}: {out} W go out in iteration {it}");
        }
        assert!(most < 0.5, "{shape:?}: {most} m/s");
    }
}

/// Air as warm all over as its walls comes to rest under its own weight, also where that is not the one that counts as none, and stays
/// as warm as it is.
#[test]
fn a_room_without_differences_stays_still() {
    for shape in SHAPES {
        let mut s = closed(shape, [5, 5, 4], [4.0, 4.0, 2.5], AIR, 293.15, &WALLS.map(|p| (p, ScalarBc::Value(303.15))));
        s.set_scalar(0, |_| 303.15);
        let mut most = 0.0f64;
        for _ in 0..100 {
            s.iterate();
            most = most.max(fastest(&s));
        }
        assert!(most < 0.5 && fastest(&s) < 2e-3, "{shape:?}: {most} m/s on the way, {} at the end", fastest(&s));
        assert!(s.scalars[0].field.cells.iter().all(|t| (t - 303.15).abs() < 1e-9), "{shape:?}: the temperature has changed");
    }
}
