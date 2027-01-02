// SPDX-License-Identifier: AGPL-3.0-or-later
//! An even stream through a body that holds it back (a filter, a heat exchanger, a thin net) keeps its speed in every cell, and
//! the pressure falls by what the body takes, on cells of every shape and however tight the body is.
//!
//! In 0.14.0 the body pushed on each cell alone. In a filter six cells thick that takes 100 times ρU² over a cell, the speed in the cells
//! at its two sides was 44 % off on boxes and 4.9 times the stream's on prisms, and the pressure fell by 12 and 10 % too little.

use fluidcraft_case::species::library_gas;
use fluidcraft_fv::density::{Compressible, Gas, Law, Temperature, VariableDensity, ViscosityLaw};
use fluidcraft_fv::ops::TimeScheme;
use fluidcraft_fv::porous::PorousSource;
use fluidcraft_fv::scalar::{ScalarBc, ScalarSpec};
use fluidcraft_fv::simple::{FlowBc, Settings, Simple};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::{BlockMesh, CellShape};
use fluidcraft_mesh::PatchKind;
use std::cell::RefCell;

/// The speed of the stream, m/s, the height of a cell, m, and the fluid's kinematic viscosity, m²/s.
const SPEED: f64 = 4.0;
const HEIGHT: f64 = 0.05;
const NU: f64 = 1.5e-5;
/// Cells along the stream and across it.
const CELLS: [usize; 3] = [12, 4, 4];

/// Numbers between -1 and 1, the same ones every time.
fn numbers(mut seed: u64) -> impl FnMut() -> f64 {
    move || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        (seed >> 33) as f64 / (1u64 << 30) as f64 - 1.0
    }
}

/// Where the body stands in the duct.
#[derive(Clone, Copy, Debug)]
enum Place {
    /// All of the duct.
    Everywhere,
    /// The middle half of it.
    Middle,
    /// One layer of cells in the middle.
    Layer,
}

/// The stream, the body and the cells of a run.
#[derive(Clone, Copy, Debug)]
struct Case {
    shape: CellShape,
    /// The cells' length over their height, and how far their corners are moved, in cells.
    long: f64,
    uneven: f64,
    place: Place,
    /// How many times ρU² the body takes from the pressure over the length of a cell, and how much of that grows as the square of the speed.
    tight: f64,
    square: f64,
    /// How many times as much the body holds back what goes across its own axis, and that axis' angle with the duct, degrees. A body that is turned
    /// fills the whole duct, and the stream leaves the duct as even as it comes in.
    across: f64,
    turned: f64,
    /// A gas that can be compressed.
    gas: bool,
    /// The Courant number of a run in time.
    courant: Option<f64>,
}

const FILTER: Case = Case { shape: CellShape::Hex, long: 1.0, uneven: 0.0, place: Place::Middle, tight: 10.0, square: 0.0, across: 1.0, turned: 0.0, gas: false, courant: None };

/// The stream after `turns` iterations (or steps in time) from a start with a thousandth of noise: how far the cell that is farthest off is from
/// the stream, as a share of its speed (of the mass it carries, in a gas), the fall of the pressure along the duct over what the body takes, and
/// how far the gas is from as warm as it came in, K. The numerics are the ones the program picks for the shape of the cells (`FvSolver::new`).
fn through(case: Case, turns: usize) -> (f64, f64, f64) {
    let length = case.long * HEIGHT;
    let size = [length * CELLS[0] as f64, HEIGHT * CELLS[1] as f64, HEIGHT * CELLS[2] as f64];
    let mut block = BlockMesh::new(CELLS, [0.0; 3], size).shape(case.shape).side(0, "in", PatchKind::Patch).side(1, "out", PatchKind::Patch);
    for (k, side) in ["left", "right", "low", "high"].into_iter().enumerate() {
        block = block.side(k + 2, side, PatchKind::Symmetry);
    }
    let m = FvMesh::new(if case.uneven > 0.0 { block.distort(case.uneven) } else { block }.build().unwrap());
    let faces = m.faces_per_cell();
    let in_time = case.courant.is_some();
    let settings = Settings {
        nu: NU,
        alpha_u: if in_time { 0.9 } else { 0.6 },
        alpha_p: if in_time || (5.0..=8.0).contains(&faces) { 1.0 } else { 0.7 },
        non_orth_correctors: (faces <= 8.0) as usize,
        ..Default::default()
    };
    let out = if case.turned == 0.0 { FlowBc::Outlet(0.0) } else { FlowBc::inlet(|_| [SPEED, 0.0, 0.0]) };
    let bcs = [("in", FlowBc::inlet(|_| [SPEED, 0.0, 0.0])), ("out", out)];
    let mut s = Simple::new(m, &bcs, settings).unwrap();
    s.limit_convection = faces < 5.0;

    let inside = |x: f64| match case.place {
        Place::Everywhere => true,
        Place::Middle => (x / size[0] - 0.5).abs() < 0.25,
        Place::Layer => (x / length) as usize == CELLS[0] / 2,
    };
    let body: Vec<usize> = (0..s.m.n_cells()).filter(|&c| inside(s.m.mesh.cell_centres()[c][0])).collect();
    let volume: f64 = body.iter().map(|&c| s.m.mesh.cell_volumes()[c]).sum();
    let rate = case.tight * SPEED / length;
    let along = |k: f64| [k, case.across * k, case.across * k];
    let (sin, cos) = case.turned.to_radians().sin_cos();
    let (viscous, inertial) = (along(rate * (1.0 - case.square) / NU), along(2.0 * rate * case.square / SPEED));
    let n = s.m.n_cells();
    s.add_momentum_source(Box::new(PorousSource::new("body", body, n, [[cos, sin, 0.0], [-sin, cos, 0.0], [0.0, 0.0, 1.0]], viscous, inertial)));

    if case.gas {
        let air = library_gas("air").unwrap().properties;
        let t = s.add_scalar(ScalarSpec::temperature(NU, 0.71, 300.0).bc("in", ScalarBc::Value(300.0))).unwrap();
        let law = Law::IdealGas { pressure: 101_325.0, temperature: Temperature::Scalar(t), gases: vec![Gas { scalar: None, props: air }] };
        let rho = 101_325.0 / (air.gas_constant() * 300.0);
        s.enable_variable_density(VariableDensity::new(&s.m, law, ViscosityLaw::Constant(NU * rho), rho, None)).unwrap();
        s.enable_compressible(Compressible::new(air.specific_heat, 0.71)).unwrap();
    }

    let noise = RefCell::new(numbers(12345));
    let some = |share: f64| share * SPEED * (*noise.borrow_mut())();
    s.set_velocity(|_| [SPEED + some(1e-3), some(1e-3), some(1e-3)]);
    if let Some(courant) = case.courant {
        s.start_transient(courant * length.min(HEIGHT) / SPEED, TimeScheme::Bdf2);
    }
    for _ in 0..turns {
        if in_time {
            s.step(10, 1e-6);
        } else {
            s.iterate();
        }
    }
    let farthest = |off: &dyn Fn(usize) -> f64| (0..n).map(off).fold(0.0, |worst, x| if x.is_finite() { f64::max(worst, x) } else { f64::INFINITY });
    let (ni, way_in) = (s.m.n_internal(), s.m.mesh.patch("in").unwrap().clone());
    // how dense the fluid is, over what it is at the duct's end
    let coming = s.density.as_ref().map_or(1.0, |d| d.boundary[way_in.start - ni]);
    let dense = |c: usize| s.density.as_ref().map_or(1.0, |d| d.cells[c] / coming);
    let off = farthest(&|c| (0..3).map(|i| (dense(c) * s.u[i].cells[c] - if i == 0 { SPEED } else { 0.0 }).powi(2)).sum::<f64>().sqrt() / SPEED);
    let ends = way_in.faces().chain(s.m.mesh.patch("out").unwrap().faces());
    let push: f64 = ends.map(|f| -s.m.mesh.face_areas()[f][0] * s.p.boundary[f - ni]).sum();
    // what the body takes from the stream along the duct
    let takes = rate * (cos * cos + case.across * sin * sin) * SPEED * coming * volume;
    let cooled = s.scalar_index("T").map_or(0.0, |t| farthest(&|c| (s.scalars[t].field.cells[c] - 300.0).abs()));
    (off, push / takes, cooled)
}

/// Fails where the stream is more than `off` of its speed from even after `turns`, or the pressure falls by more than `fall` too much or too little.
fn stays_even(case: Case, turns: usize, off: f64, fall: f64) {
    let (worst, drop, cooled) = through(case, turns);
    println!("{case:?}: the speed is {worst:.1e} off, the pressure falls by {drop:.6} of what the body takes, the gas is {cooled:.1e} K off");
    assert!(worst < off, "{case:?}: the speed is {worst:.1e} off in a cell");
    assert!((drop - 1.0).abs() < fall, "{case:?}: the pressure falls by {drop} of what the body takes");
    assert!(cooled < 0.1, "{case:?}: the gas is {cooled} K colder or warmer than what comes in");
}

const SHAPES: [CellShape; 3] = [CellShape::Hex, CellShape::Prism, CellShape::Tet];

#[test]
fn a_filter_in_a_duct_leaves_the_stream_even_and_takes_its_pressure() {
    for shape in SHAPES {
        for (tight, square) in [(1.0, 0.0), (1000.0, 0.0), (100.0, 1.0)] {
            stays_even(Case { shape, tight, square, ..FILTER }, 200, 1e-5, 1e-5);
        }
    }
}

#[test]
fn a_net_one_cell_thick_leaves_the_stream_even() {
    for shape in SHAPES {
        stays_even(Case { shape, place: Place::Layer, tight: 30.0, square: 1.0, ..FILTER }, 200, 1e-5, 1e-5);
    }
}

#[test]
fn uneven_cells_in_a_body_do_not_disturb_the_stream() {
    for shape in [CellShape::Hex, CellShape::Prism, CellShape::Tet, CellShape::Poly] {
        stays_even(Case { shape, uneven: 0.2, place: Place::Everywhere, tight: 100.0, square: 0.5, ..FILTER }, 200, 1e-6, 1e-6);
    }
}

/// The sides of short and long prisms and tetrahedra lean far from the way between the cells, so much of the pressure's push goes aslant.
#[test]
fn short_and_long_cells_hold_in_a_tight_body() {
    for shape in [CellShape::Prism, CellShape::Tet] {
        for (long, off) in [(0.25, 1e-4), (4.0, 1e-5), (10.0, 2e-3)] {
            stays_even(Case { shape, long, tight: 300.0, ..FILTER }, 100, off, off);
        }
    }
}

/// What goes across a honeycomb dies slowly on prisms and tetrahedra: a tenth of the noise at the start is left after 200 iterations.
#[test]
fn a_honeycomb_that_holds_back_what_goes_across_takes_its_own_along_the_duct() {
    for shape in SHAPES {
        stays_even(Case { shape, tight: 10.0, across: 100.0, ..FILTER }, 200, 2e-4, 1e-5);
    }
}

/// The body pushes the stream aside, and the pressure on the duct's walls answers.
#[test]
fn a_honeycomb_askew_in_a_duct_leaves_the_stream_even() {
    for shape in SHAPES {
        stays_even(Case { shape, place: Place::Everywhere, tight: 1.0, across: 100.0, turned: 30.0, ..FILTER }, 200, 1e-4, 1e-4);
    }
}

#[test]
fn a_filter_leaves_the_stream_even_in_a_run_in_time() {
    for shape in SHAPES {
        stays_even(Case { shape, tight: 100.0, square: 0.5, courant: Some(1.0), ..FILTER }, 40, 1e-4, 1e-4);
    }
}

/// In the tighter filter the gas loses a third of its pressure, and leaves half as fast again as it came. It loses a twelfth of its density over
/// the filter's last cell, and the density on the faces at the filter's two sides is the mean of the cells', though its slope jumps there: hence
/// the wider limits.
#[test]
fn a_gas_leaves_a_filter_as_warm_as_it_came() {
    for shape in SHAPES {
        for (tight, off) in [(30.0, 2e-3), (300.0, 3e-2)] {
            stays_even(Case { shape, tight, gas: true, ..FILTER }, 400, off, 1e-3);
        }
    }
}
