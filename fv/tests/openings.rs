// SPDX-License-Identifier: AGPL-3.0-or-later
//! Openings with a given pressure (`simple::openings`): what comes in through a pressure outlet or a total-pressure inlet was at
//! rest outside, so its speed is paid by the pressure and no flow feeds itself; and what it brings along.

use fluidcraft_fv::ops::TimeScheme;
use fluidcraft_fv::scalar::{Buoyancy, BuoyancyTerm, ScalarBc, ScalarSpec};
use fluidcraft_fv::simple::{FlowBc, Settings, Simple};
use fluidcraft_fv::turbulence::{Inflow, Model, WallTreatment};
use fluidcraft_fv::{FvMesh, V3};
use fluidcraft_mesh::block::{hex_faces, BlockMesh, CellShape};
use fluidcraft_mesh::build::{build, PatchSpec};
use fluidcraft_mesh::geom::norm;
use fluidcraft_mesh::{PatchKind, PolyMesh};

const SHAPES: [CellShape; 4] = [CellShape::Hex, CellShape::Prism, CellShape::Tet, CellShape::Poly];

/// The settings that a case gets on a mesh of these cells (`FvSolver::new`).
fn settings(shape: CellShape, nu: f64) -> Settings {
    let (alpha_p, non_orth_correctors) = match shape {
        CellShape::Tet => (0.7, 1),
        CellShape::Poly => (0.7, 0),
        _ => (1.0, 1),
    };
    Settings { nu, alpha_u: 0.6, alpha_p, non_orth_correctors, ..Default::default() }
}

/// A box of cells of `shape` with the openings `open` by the number of their side (x−, x+, y−, y+, z−, z+); the fluid slips along the
/// other sides.
fn boxed(shape: CellShape, n: [usize; 3], size: V3, open: &[(usize, &str, FlowBc)], nu: f64) -> Simple {
    let slips = ["slip0", "slip1", "slip2", "slip3", "slip4", "slip5"];
    let mut b = BlockMesh::new(n, [0.0; 3], size).shape(shape);
    let mut bcs = Vec::new();
    for (i, slip) in slips.into_iter().enumerate() {
        let (name, kind, bc) = match open.iter().find(|o| o.0 == i) {
            Some((_, name, bc)) => (*name, PatchKind::Patch, bc.clone()),
            None => (slip, PatchKind::Symmetry, FlowBc::Symmetry),
        };
        b = b.side(i, name, kind);
        bcs.push((name, bc));
    }
    let mut s = Simple::new(FvMesh::new(b.build().unwrap()), &bcs, settings(shape, nu)).unwrap();
    s.limit_convection = shape == CellShape::Tet;
    s
}

fn speed(s: &Simple, c: usize) -> f64 {
    (0..s.dims).map(|i| s.u[i].cells[c].powi(2)).sum::<f64>().sqrt()
}

fn fastest(s: &Simple) -> f64 {
    // (`f64::max` passes over a value that is not a number)
    (0..s.m.n_cells()).map(|c| speed(s, c)).inspect(|v| assert!(v.is_finite(), "{v} m/s")).fold(0.0, f64::max)
}

/// What goes out through `patch`, m³/s.
fn flow_out(s: &Simple, patch: &str) -> f64 {
    s.m.mesh.patches().iter().find(|p| p.name == patch).unwrap().faces().map(|f| s.flux[f]).sum()
}

/// The total pressure over the density on every face of `patch` that the fluid comes in through, at a slope of `slope` to it, m²/s².
fn total_pressure(s: &Simple, patch: &str, slope: f64) -> Vec<f64> {
    let faces = s.m.mesh.patches().iter().find(|p| p.name == patch).unwrap().faces();
    let through = |f: usize| s.flux[f] / norm(s.m.mesh.face_areas()[f]);
    faces.filter(|f| s.flux[*f] < 0.0).map(|f| s.p.boundary[f - s.m.n_internal()] + 0.5 * through(f).powi(2) * (1.0 + slope * slope)).collect()
}

/// The points of a line in `n` pieces from `from` to `to`, each longer than the one before it by the factor `growth`.
fn line(from: f64, to: f64, n: usize, growth: f64) -> Vec<f64> {
    let whole: f64 = (0..n).map(|i| growth.powi(i as i32)).sum();
    let mut at = 0.0;
    (0..=n)
        .map(|i| {
            let x = from + (to - from) * at / whole;
            at += growth.powi(i as i32);
            x
        })
        .collect()
}

/// One layer of cells between the lines `x` and `y`, its boundary faces on the patches `specs` that `which` picks by their middle.
fn plane(x: &[f64], y: &[f64], specs: &[PatchSpec], which: impl Fn(V3) -> usize) -> PolyMesh {
    let id = |i: usize, j: usize, k: usize| (k * y.len() + j) * x.len() + i;
    let points = (0..2).flat_map(|k| y.iter().flat_map(move |y| x.iter().map(move |x| [*x, *y, 0.05 * k as f64]))).collect();
    let cell =
        |i: usize, j: usize| hex_faces(&[id(i, j, 0), id(i + 1, j, 0), id(i + 1, j + 1, 0), id(i, j + 1, 0), id(i, j, 1), id(i + 1, j, 1), id(i + 1, j + 1, 1), id(i, j + 1, 1)]);
    let cells: Vec<_> = (0..y.len() - 1).flat_map(|j| (0..x.len() - 1).map(move |i| (i, j))).map(|(i, j)| cell(i, j)).collect();
    let mean = |p: &[V3]| [0, 1, 2].map(|a| p.iter().map(|q| q[a]).sum::<f64>() / p.len() as f64);
    build(points, &cells, specs, |_, p| which(mean(p))).unwrap()
}

/// A plane jet of 10 m/s, 0.2 m wide, that blows down through a lid into a room 4 m wide and 3 m high: one half of it. The room is open
/// to the side, at a total pressure of zero, and in its floor, which lets nothing back in. Each cell is `grows[0]` times as wide as the
/// one before it, away from the jet, and `grows[1]` times as high, down from the lid.
fn jet(grows: [f64; 2], alpha_u: f64) -> Simple {
    let mut x = line(0.0, 0.1, 6, 1.0);
    x.extend_from_slice(&line(0.1, 2.0, 8, grows[0])[1..]);
    let y: Vec<f64> = line(0.0, -3.0, 8, grows[1]).into_iter().rev().collect();
    let specs = [
        ("jet", PatchKind::Patch),
        ("lid", PatchKind::Symmetry),
        ("side", PatchKind::Patch),
        ("floor", PatchKind::Patch),
        ("middle", PatchKind::Symmetry),
        ("ends", PatchKind::Empty),
    ]
    .map(|(n, k)| PatchSpec::new(n, k));
    let which = |p: V3| {
        let at = |a: usize, v: f64| (p[a] - v).abs() < 1e-9;
        match () {
            _ if at(2, 0.0) || at(2, 0.05) => 5,
            _ if at(0, 0.0) => 4,
            _ if at(0, 2.0) => 2,
            _ if at(1, -3.0) => 3,
            _ if p[0] < 0.1 => 0,
            _ => 1,
        }
    };
    let bcs = [
        ("jet", FlowBc::inlet(|_| [0.0, -10.0, 0.0])),
        ("lid", FlowBc::Symmetry),
        ("side", FlowBc::TotalPressure(0.0)),
        ("floor", FlowBc::Outlet(0.0)),
        ("middle", FlowBc::Symmetry),
    ];
    let mut s = Simple::new(FvMesh::new(plane(&x, &y, &specs, which)), &bcs, Settings { alpha_u, ..settings(CellShape::Hex, 1.5e-5) }).unwrap();
    s.prevent_backflow("floor").unwrap();
    s.set_velocity(|_| [0.0, -0.1, 0.0]);
    let inflow = Inflow::from_intensity(10.0, 0.01, 10.0, 1.5e-5);
    s.enable_turbulence(Model::KOmegaSst, WallTreatment::AllYPlus, inflow, &[]).unwrap();
    s
}

/// The jet, 0.05 m³/s, draws more than that in through the side, and gives it speed there out of the pressure.
fn draws_the_room_along(s: &Simple) {
    let drawn = -flow_out(s, "side");
    assert!((0.05..0.08).contains(&drawn) && (flow_out(s, "floor") - drawn - 0.05).abs() < 1e-4, "{drawn} m³/s");
    let paid = total_pressure(s, "side", 0.0);
    assert!(paid.iter().all(|p| p.abs() < 1e-3), "{paid:?} m²/s²");
}

/// In the corner of the lid and the side the air ran along the open side ever faster: 43 m/s after 50 iterations, 2700 after 100 and a
/// million after 176. The pressure there followed the speed along the opening as if the air had got it on its way in.
#[test]
fn a_jet_along_a_total_pressure_inlet_does_not_feed_itself() {
    let mut s = jet([1.6, 1.6], 0.6);
    for it in 1..=250 {
        s.iterate();
        // (the jet takes 34 iterations to get all the way down to the floor)
        assert!(it < 35 || fastest(&s) < 10.5, "iteration {it}: {} m/s", fastest(&s));
    }
    draws_the_room_along(&s);
}

/// The same jet on cells that grow faster and faster away from it: it comes to rest on all of them and draws about as much along (0.056
/// m³/s on fine cells). In 0.14.0 the air went at 63 to 296 m/s after 200 iterations on three of the six.
///
/// The cells beside the jet are down to 0.6 mm wide and 0.18 m high, and end on the lid. The jet drags them along through their sides
/// whatever comes in through their bottom, so the lid must not hold them back at half of that (`simple::walls`).
#[test]
fn a_jet_beside_still_air_comes_to_rest_on_stretched_cells() {
    for (grows, alpha_u) in [([1.2, 1.2], 0.6), ([1.6, 1.6], 0.8), ([2.2, 1.2], 0.6), ([2.6, 1.2], 0.8), ([3.0, 1.2], 0.6), ([3.0, 1.6], 0.8)] {
        let mut s = jet(grows, alpha_u);
        for _ in 0..799 {
            s.iterate();
        }
        let was = s.u.clone();
        s.iterate();
        let change = (0..s.m.n_cells()).flat_map(|c| [0, 1].map(|i| (s.u[i].cells[c] - was[i].cells[c]).abs())).fold(0.0, f64::max);
        println!("{grows:?}, relaxation {alpha_u}: {:.2} m/s, {change:.1e} m/s more an iteration, {:.4} m³/s drawn in", fastest(&s), -flow_out(&s, "side"));
        assert!(change < 1e-3 && fastest(&s) < 10.5, "{grows:?}, relaxation {alpha_u}: {change} m/s more an iteration, {} m/s", fastest(&s));
        draws_the_room_along(&s);
    }
}

/// A jet that turns blows up into a room that is open on its five other sides, and draws the air round it along. That air was at rest outside, so it comes in
/// without a turn, and what little the room turns stands still. In 0.14.0 it came in as the cell beside the opening went, and brought the jet's turn back
/// with it: on these cells the room was lost after a hundred iterations, and on boxes it never came to rest.
#[test]
fn a_jet_that_turns_does_not_set_the_room_spinning() {
    let mut b = BlockMesh::new([7; 3], [-0.5, -0.5, 0.0], [0.5, 0.5, 1.0]).shape(CellShape::Tet);
    for (i, name) in ["x0", "x1", "y0", "y1", "floor", "top"].into_iter().enumerate() {
        b = b.side(i, name, PatchKind::Patch);
    }
    let mesh = b.build().unwrap().split_patch("floor", "jet", |x| x[0].hypot(x[1]) < 0.2).unwrap();
    let mut bcs = vec![("floor", FlowBc::Symmetry), ("jet", FlowBc::inlet(|x| [-25.0 * x[1], 25.0 * x[0], 5.0]))];
    bcs.extend(["x0", "x1", "y0", "y1", "top"].map(|open| (open, FlowBc::Outlet(0.0))));
    let mut s = Simple::new(FvMesh::new(mesh), &bcs, settings(CellShape::Tet, 1e-2)).unwrap();
    s.limit_convection = true;
    s.potential_start();
    // how fast the air turns round the jet's axis outside it
    let turns = |s: &Simple| {
        let (x, vol) = (s.m.mesh.cell_centres(), s.m.mesh.cell_volumes());
        let far = (0..s.m.n_cells()).filter(|c| x[*c][0].hypot(x[*c][1]) > 0.35);
        let sums = far.fold((0.0, 0.0), |(sum, v), c| {
            let round = (x[c][0] * s.u[1].cells[c] - x[c][1] * s.u[0].cells[c]) / x[c][0].hypot(x[c][1]);
            (sum + vol[c] * round, v + vol[c])
        });
        sums.0 / sums.1
    };
    let mut before = 0.0;
    for it in 1..=160 {
        s.iterate();
        if it == 120 {
            before = turns(&s);
        }
    }
    let after = turns(&s);
    assert!((0.0..0.3).contains(&after) && (after - before).abs() < 2e-3, "the air outside the jet turns at {before} and then {after} m/s");
    // nothing goes faster than the jet, 5 m/s up and as much round
    assert!(fastest(&s) < 7.1, "{} m/s", fastest(&s));
}

/// Air between two pressures gets the speed that Bernoulli gives it, whether the opening that it comes in through is called an
/// outlet or a total-pressure inlet, and on any shape of cell. With the pressure kept at an outlet where the air came in, it got 6.4
/// m/s for the 4.1 that the pressure makes.
#[test]
fn a_draught_between_two_openings_goes_at_bernoullis_speed() {
    let head = 10.0 / 1.2;
    let exact = f64::sqrt(2.0 * head);
    for shape in SHAPES {
        for first in [FlowBc::Outlet(head), FlowBc::TotalPressure(head)] {
            let mut s = boxed(shape, [16, 4, 4], [2.0, 0.5, 0.5], &[(0, "front", first.clone()), (1, "back", FlowBc::Outlet(0.0))], 1.5e-5);
            s.set_velocity(|_| [0.5, 0.0, 0.0]);
            for _ in 0..200 {
                s.iterate();
            }
            let (into, out) = (-flow_out(&s, "front") / 0.25, flow_out(&s, "back") / 0.25);
            assert!((into - out).abs() < 1e-3 * exact, "{shape:?}: {into} m/s in, {out} out");
            assert!((out - exact).abs() < 0.01 * exact, "{shape:?}: {out} m/s for {exact}");
            assert!(fastest(&s) < 1.03 * exact, "{shape:?}: {} m/s in a cell", fastest(&s));
        }
    }
}

/// The potential start of such a draught has that speed from the first. From rest nothing flows through the cells that would hold the
/// air back: it got to 38 m/s in the second iteration on tetrahedra, and still had 13 m/s after 200.
#[test]
fn a_draught_starts_with_the_speed_that_its_pressures_make() {
    let head = 10.0 / 1.2;
    let exact = f64::sqrt(2.0 * head);
    for shape in SHAPES {
        let mut s = boxed(shape, [16, 4, 4], [2.0, 0.5, 0.5], &[(0, "front", FlowBc::Outlet(head)), (1, "back", FlowBc::Outlet(0.0))], 1.5e-5);
        s.potential_start();
        let start = flow_out(&s, "back") / 0.25;
        assert!((start - exact).abs() < 0.01 * exact, "{shape:?}: starts at {start} m/s for {exact}");
        for it in 1..=30 {
            s.iterate();
            assert!(fastest(&s) < 1.5 * exact, "{shape:?}: {} m/s in iteration {it}", fastest(&s));
        }
        let end = flow_out(&s, "back") / 0.25;
        assert!((end - exact).abs() < 0.08 * exact, "{shape:?}: {end} m/s after 30 iterations for {exact}");
    }
}

/// A pressure that all the openings have in common moves nothing, not in the first iterations either: a duct with 5000 Pa at its outlet
/// goes as one with 0 Pa. From cells at 0 Pa air came back in there, on tetrahedra for 40 iterations.
#[test]
fn the_level_of_the_pressure_changes_nothing() {
    for shape in SHAPES {
        let duct = |p: f64| {
            let mut s = boxed(shape, [12, 3, 3], [2.0, 0.5, 0.5], &[(0, "front", FlowBc::inlet(|x| [4.0 * (0.5 + x[1]), 0.0, 0.0])), (1, "back", FlowBc::Outlet(p))], 1.5e-5);
            s.set_velocity(|_| [4.0, 0.0, 0.0]);
            s.potential_start();
            s.start_at_the_openings();
            s
        };
        let level = 5000.0 / 1.2;
        let (mut low, mut high) = (duct(0.0), duct(level));
        for it in 1..=20 {
            low.iterate();
            high.iterate();
            for c in 0..low.m.n_cells() {
                let (du, dp) = ((0..3).map(|i| (low.u[i].cells[c] - high.u[i].cells[c]).abs()).fold(0.0, f64::max), high.p.cells[c] - low.p.cells[c] - level);
                assert!(du < 1e-6 && dp.abs() < 1e-6, "{shape:?}, iteration {it}: {du} m/s and {dp} m²/s² apart in cell {c}");
            }
        }
    }
}

/// The direction given at a total-pressure inlet is the way that the fluid comes in, not only that of the start.
#[test]
fn a_total_pressure_inlet_takes_its_direction() {
    let head = 0.5;
    let run = |along: Option<V3>| {
        let open = [(0, "front", FlowBc::TotalPressure(head)), (1, "back", FlowBc::Outlet(0.0)), (2, "low", FlowBc::Outlet(0.0)), (3, "high", FlowBc::Outlet(0.0))];
        let mut s = boxed(CellShape::Hex, [12, 6, 2], [1.0, 1.0, 0.1], &open, 1e-4);
        if let Some(d) = along {
            s.set_inflow_direction("front", d).unwrap();
        }
        s.set_velocity(|_| [0.5, 0.0, 0.0]);
        for _ in 0..150 {
            s.iterate();
        }
        s
    };
    for (along, slope) in [(None, 0.0), (Some([2.0, 1.0, 0.0]), 0.5), (Some([3.0, -1.0, 0.0]), -1.0 / 3.0)] {
        let s = run(along);
        // the whole speed is paid by the pressure, not only what goes through the face
        let p = total_pressure(&s, "front", slope);
        assert!(p.len() == 12 && p.iter().all(|p| (p - head).abs() < 1e-6), "{along:?}: {p:?} m²/s²");
        // and the cells inside take over most of the slope
        for c in s.m.mesh.patches()[0].faces().map(|f| s.m.mesh.owner()[f]) {
            let (u, v) = (s.u[0].cells[c], s.u[1].cells[c]);
            assert!(u > 0.7 && (v / u - slope).abs() < 0.07, "{along:?}: {u} and {v} m/s");
        }
        // the slanted stream leaves through the side that it is aimed at
        let (low, high) = (flow_out(&s, "low"), flow_out(&s, "high"));
        assert!((high - low) * slope > 0.0 || (slope == 0.0 && (high - low).abs() < 1e-6), "{along:?}: {low} and {high} m³/s");
    }
    // and only an opening with a pressure can have one
    let mut s = run(None);
    assert!(s.set_inflow_direction("slip4", [1.0, 0.0, 0.0]).is_err());
    assert!(s.set_inflow_direction("front", [0.0; 3]).is_err());
}

/// A straight chimney of warm air draws in what its height and warmth give it, √(2 g β ΔT H), and no more. With the pressure held where the
/// air comes in it drew in more and more on slanted cells.
#[test]
fn a_chimney_draws_what_its_warmth_gives() {
    let (g, beta, dt, height) = (9.80665, 1.0 / 293.15, 20.0, 2.0);
    let exact = f64::sqrt(2.0 * g * beta * dt * height);
    for shape in SHAPES {
        let mut s = boxed(shape, [3, 3, 16], [0.4, 0.4, height], &[(4, "floor", FlowBc::Outlet(0.0)), (5, "top", FlowBc::Outlet(0.0))], 1.5e-5);
        // the air is as warm as this all the way up: what comes in too, so that only the outside is cold
        let t = s.add_scalar(ScalarSpec::temperature(1.5e-5, 0.71, 293.15 + dt)).unwrap();
        s.set_buoyancy(Buoyancy { gravity: [0.0, 0.0, -g], terms: vec![BuoyancyTerm { scalar: t, beta, reference: 293.15 }] }).unwrap();
        s.set_velocity(|_| [0.0, 0.0, 0.1]);
        for _ in 0..250 {
            s.iterate();
            assert!(fastest(&s) < 1.2 * exact, "{shape:?}: {} m/s", fastest(&s));
        }
        let up = flow_out(&s, "top") / 0.16;
        assert!((up - exact).abs() < 0.02 * exact, "{shape:?}: {up} m/s for {exact}");
        assert!(s.scalars[t].field.cells.iter().all(|t| (t - 293.15 - dt).abs() < 1e-3), "{shape:?}: what came in was not as warm as the air that it came to");
    }
}

/// What leaves takes its own value along, whatever the opening says that comes in has; and what comes in without a given value is as
/// the cell that it comes into.
#[test]
fn a_value_given_at_an_opening_is_that_of_what_comes_in() {
    for shape in [CellShape::Hex, CellShape::Tet] {
        let duct = |front: FlowBc, back: f64| boxed(shape, [10, 3, 3], [1.0, 0.3, 0.3], &[(0, "front", front), (1, "back", FlowBc::Outlet(back))], 1e-3);
        let mut s = duct(FlowBc::inlet(|_| [1.0, 0.0, 0.0]), 0.0);
        s.set_velocity(|_| [1.0, 0.0, 0.0]);
        let warm = s.add_scalar(ScalarSpec::temperature(1e-3, 0.71, 300.0).bc("front", ScalarBc::Value(300.0))).unwrap();
        s.set_scalar_backflow(warm, "back", 600.0).unwrap();
        for _ in 0..40 {
            s.iterate();
        }
        let t = &s.scalars[warm].field;
        assert!(t.cells.iter().chain(&t.boundary).all(|t| (t - 300.0).abs() < 1e-6), "{shape:?}: the outlet's 600 K got in against the stream");
        // turned round, the same outlet is where it comes in
        let mut s = duct(FlowBc::Outlet(0.0), 0.5);
        s.set_velocity(|_| [-1.0, 0.0, 0.0]);
        let given = s.add_scalar(ScalarSpec::temperature(1e-3, 0.71, 300.0)).unwrap();
        s.set_scalar_backflow(given, "back", 600.0).unwrap();
        let free = s.add_scalar(ScalarSpec::passive("smoke", 1e-3, 300.0)).unwrap();
        s.set_scalar(free, |x| 300.0 + 50.0 * x[0]);
        for _ in 0..80 {
            s.iterate();
        }
        assert!(flow_out(&s, "back") < 0.0);
        assert!(s.scalars[given].field.cells.iter().all(|t| (t - 600.0).abs() < 1.0), "{shape:?}: 600 K comes in");
        let t = &s.scalars[free].field;
        assert!(t.cells.iter().chain(&t.boundary).all(|t| (299.9..=350.1).contains(t)), "{shape:?}: what came in was warmer or colder than anything there");
    }
}

/// A velocity inlet that draws the fluid out, as one whose speed follows time does half of the time: what leaves there has the fluid's
/// own temperature, and the one that is given for what comes in does not reach the cells. And when it turns, that one comes in.
#[test]
fn what_leaves_through_an_inlet_keeps_its_own_value() {
    for shape in SHAPES {
        let mut s = boxed(shape, [10, 3, 3], [1.0, 0.3, 0.3], &[(0, "front", FlowBc::inlet(|_| [-1.0, 0.0, 0.0])), (1, "back", FlowBc::Outlet(0.0))], 1e-2);
        s.set_velocity(|_| [-1.0, 0.0, 0.0]);
        let warm = s.add_scalar(ScalarSpec::temperature(1e-2, 0.71, 350.0).bc("front", ScalarBc::Value(300.0))).unwrap();
        s.set_scalar_backflow(warm, "back", 350.0).unwrap();
        for _ in 0..40 {
            s.iterate();
        }
        let t = &s.scalars[warm].field;
        assert!(t.cells.iter().chain(&t.boundary).all(|t| (t - 350.0).abs() < 1e-6), "{shape:?}: the inlet's 300 K got in against the stream");
        // the stream turns, and in five times the while that it takes to go through the duct all of it is the inlet's
        s.follow_time("front", |t, _| [(4.0 * t - 1.0).min(1.0), 0.0, 0.0]).unwrap();
        s.start_transient(0.05, TimeScheme::Bdf2);
        for _ in 0..120 {
            s.step(10, 1e-6);
        }
        let t = &s.scalars[warm].field;
        assert!(t.cells.iter().chain(&t.boundary).all(|t| (t - 300.0).abs() < 0.5), "{shape:?}: some of the old air is left");
    }
}
