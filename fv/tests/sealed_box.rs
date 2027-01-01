// SPDX-License-Identifier: AGPL-3.0-or-later
//! Boxes that nothing lets out, with a fluid in them whose density follows its temperature or its composition: what the fluid
//! would take more room by raises the pressure in all of the box, and makes no flow (`simple::sealed`).

use fluidcraft_case::species::{ideal_gas_density, library_gas};
use fluidcraft_fv::density::{Gas, Law, Temperature, VariableDensity, ViscosityLaw};
use fluidcraft_fv::ops::TimeScheme;
use fluidcraft_fv::scalar::ScalarSpec;
use fluidcraft_fv::simple::{FlowBc, Settings, Simple};
use fluidcraft_fv::{FvMesh, V3};
use fluidcraft_mesh::block::{BlockMesh, CellShape};
use fluidcraft_mesh::PatchKind;

const SHAPES: [CellShape; 4] = [CellShape::Hex, CellShape::Prism, CellShape::Tet, CellShape::Poly];
const SIDES: [&str; 6] = ["west", "east", "south", "north", "floor", "roof"];
const P: f64 = 101_325.0;

fn air() -> fluidcraft_case::species::GasProperties {
    library_gas("air").unwrap().properties
}

fn speed(s: &Simple, c: usize) -> f64 {
    (0..3).map(|i| s.u[i].cells[c].powi(2)).sum::<f64>().sqrt()
}

/// The largest speed in the cells.
fn fastest(s: &Simple) -> f64 {
    // (`f64::max` passes over a value that is not a number)
    (0..s.m.n_cells()).map(|c| speed(s, c)).inspect(|v| assert!(v.is_finite(), "{v} m/s")).fold(0.0, f64::max)
}

/// What there is in the box, over the reference density, m³.
fn mass(s: &Simple) -> f64 {
    s.density.as_ref().unwrap().cells.iter().zip(s.m.mesh.cell_volumes()).map(|(r, v)| r * v).sum()
}

/// A fluid that is warmed by `rise` K/s everywhere, at rest under its weight in a closed box of 1 m with crooked cells.
fn warmed(shape: CellShape, law: Law, rho: f64, nu: f64, rise: f64) -> Simple {
    let mut b = BlockMesh::new([6, 6, 6], [0.0; 3], [1.0; 3]).shape(shape).distort(0.15);
    for (i, name) in SIDES.into_iter().enumerate() {
        b = b.side(i, name, PatchKind::Wall);
    }
    let settings = Settings { nu, alpha_u: 0.9, non_orth_correctors: 1, ..Default::default() };
    let mut s = Simple::new(FvMesh::new(b.build().unwrap()), &SIDES.map(|p| (p, FlowBc::Wall([0.0; 3]))), settings).unwrap();
    let mut t = ScalarSpec::temperature(nu, 0.71, 293.15);
    t.source = Some(std::sync::Arc::new(move |_| rise));
    s.add_scalar(t).unwrap();
    let d = VariableDensity::new(&s.m, law, ViscosityLaw::Constant(rho * nu), rho, Some([0.0, 0.0, -9.81]));
    s.enable_variable_density(d).unwrap();
    s
}

/// What is warmed evenly has the same density everywhere, and lies still. Up to 0.14.0 as much of it as the warmth made too much went out
/// through the one cell where the level of the pressure is held: the air went at 2 to 10 mm/s there, and the water at 0.02 to 0.08 mm/s.
#[test]
fn a_fluid_that_is_warmed_evenly_in_a_closed_box_lies_still() {
    let gas = Law::IdealGas { pressure: P, temperature: Temperature::Scalar(0), gases: vec![Gas { scalar: None, props: air() }] };
    // (water between 20 and 30 °C, near enough)
    let water = Law::Polynomial { temperature: 0, coefficients: vec![762.0, 1.9, -3.7e-3] };
    for (name, law, rho, nu, rise) in [("air", gas, ideal_gas_density(P, air().molar_mass, 293.15), 1.5e-5, 0.1), ("water", water, 1001.0, 1e-6, 0.01)] {
        for shape in SHAPES {
            let mut s = warmed(shape, law.clone(), rho, nu, rise);
            let before = mass(&s);
            s.start_transient(0.5, TimeScheme::Bdf2);
            for _ in 0..10 {
                s.step(5, 1e-9);
            }
            let warm = s.scalars[0].field.cells.iter().fold(0.0f64, |a, t| a.max((t - 293.15 - 5.0 * rise).abs()));
            let (moves, more) = (fastest(&s), mass(&s) / before - 1.0);
            println!("{name}, {shape:?}: {moves:.2e} m/s, the mass {more:+.2e}, the temperature off by {warm:.1e} K");
            assert!(moves < 1e-6 && more.abs() < 1e-10 && warm < 1e-5, "{name}, {shape:?}: {moves} m/s, {more} more mass, {warm} K off");
        }
    }
}

/// Helium let go beside air in a closed box of 0.2 m, of `n` by `n` cells: how fast it goes at the most after 0.03 s in steps with `rounds` rounds,
/// and how fast in the corner behind it.
fn helium(n: usize, steps: usize, rounds: usize) -> (f64, f64) {
    let mut b = BlockMesh::new_2d(n, n, [0.0; 2], [0.2; 2], 0.01);
    for (i, name) in SIDES[..4].iter().enumerate() {
        b = b.side(i, name, PatchKind::Wall);
    }
    let settings = Settings { nu: 1.5e-5, alpha_u: 0.7, ..Default::default() };
    let mut s = Simple::new(FvMesh::new(b.build().unwrap()), &[0, 1, 2, 3].map(|i| (SIDES[i], FlowBc::Wall([0.0; 3]))), settings).unwrap();
    let he = s.add_scalar(ScalarSpec::passive("He", 7e-5, 0.0)).unwrap();
    s.set_scalar(he, |x| if x[1] < 0.05 && x[0] < 0.1 { 1.0 } else { 0.0 });
    let gases = vec![Gas { scalar: Some(he), props: library_gas("he").unwrap().properties }, Gas { scalar: None, props: air() }];
    let law = Law::IdealGas { pressure: P, temperature: Temperature::Constant(293.15), gases };
    let d = VariableDensity::new(&s.m, law, ViscosityLaw::Wilke, ideal_gas_density(P, air().molar_mass, 293.15), Some([0.0, -9.81, 0.0]));
    s.enable_variable_density(d).unwrap();
    let before = mass(&s);
    s.start_transient(0.03 / steps as f64, TimeScheme::Bdf2);
    for _ in 0..steps {
        s.step(rounds, 1e-9);
    }
    // the corner that the helium lies in, 0.1 m from where it meets the air on the floor
    let corner = (0..n * n).filter(|&c| s.m.mesh.cell_centres()[c][..2].iter().all(|x| *x < 0.025)).map(|c| speed(&s, c)).fold(0.0, f64::max);
    let more = mass(&s) / before - 1.0;
    println!("{n} x {n} cells, {rounds} rounds: {:.4} m/s, in the corner {corner:.4} m/s, the mass {more:+.1e}", fastest(&s));
    assert!(more.abs() < 1e-10, "{n} x {n} cells: {more} more mass");
    (fastest(&s), corner)
}

/// The helium goes out along the floor under the air, and in the corner behind it hardly anything moves. Up to 0.14.0 a jet stood in that corner,
/// with 5 rounds in a step of 2.3 m/s on 8 by 8 cells and 5.8 m/s on 16 by 16, and with 20 rounds of 0.49 and 0.40 m/s on 16 and 32.
#[test]
fn helium_in_a_closed_box_goes_out_along_the_floor() {
    for (n, steps, rounds, [least, most]) in [(8, 3, 5, [0.1, 0.3]), (16, 6, 5, [0.2, 0.4]), (16, 6, 20, [0.2, 0.4]), (32, 12, 20, [0.3, 0.45])] {
        let (along, corner) = helium(n, steps, rounds);
        assert!(along > least && along < most && corner < 0.03, "{n} x {n} cells, {rounds} rounds: {along} m/s, {corner} m/s in the corner");
    }
}

/// A duct that is closed at its end, with slip along its sides: air that is blown in at 1 m/s goes slower and slower along it and is pressed
/// together everywhere by the same. (It comes in with the density that it has outside, and goes a little slower as soon as it is in.) Up to
/// 0.14.0 all of it went out again through one cell at the inlet, and the air went at 2 to 8 m/s there.
#[test]
fn a_duct_that_is_filled_takes_all_that_comes_in() {
    for shape in SHAPES {
        let mut b = BlockMesh::new([12, 3, 3], [0.0; 3], [2.0, 0.5, 0.5]).shape(shape);
        for (i, name) in SIDES.into_iter().enumerate() {
            b = b.side(i, name, if i == 0 { PatchKind::Patch } else { PatchKind::Symmetry });
        }
        let inflow = FlowBc::inlet(|_: V3| [1.0, 0.0, 0.0]);
        let sides = SIDES.map(|p| (p, if p == "west" { inflow.clone() } else { FlowBc::Symmetry }));
        let settings = Settings { nu: 1.5e-5, alpha_u: 0.9, non_orth_correctors: 1, ..Default::default() };
        let mut s = Simple::new(FvMesh::new(b.build().unwrap()), &sides, settings).unwrap();
        s.add_scalar(ScalarSpec::temperature(1.5e-5, 0.71, 293.15)).unwrap();
        let rho = ideal_gas_density(P, air().molar_mass, 293.15);
        let law = Law::IdealGas { pressure: P, temperature: Temperature::Scalar(0), gases: vec![Gas { scalar: None, props: air() }] };
        s.enable_variable_density(VariableDensity::new(&s.m, law, ViscosityLaw::Constant(1.8e-5), rho, None)).unwrap();
        s.set_velocity(|x| [1.0 - x[0] / 2.0, 0.0, 0.0]);
        let (before, steps, dt) = (mass(&s), 20, 0.01);
        s.start_transient(dt, TimeScheme::Bdf2);
        for _ in 0..steps {
            s.step(6, 1e-10);
        }
        let d = s.density.as_ref().unwrap();
        let more = mass(&s) / (before + 0.25 * steps as f64 * dt) - 1.0;
        let even = d.cells.iter().fold([f64::MAX, 0.0f64], |[lo, hi], r| [lo.min(*r), hi.max(*r)]);
        let off = |c: usize| (0..3).map(|i| (d.cells[c] * s.u[i].cells[c] - if i == 0 { 1.0 - s.m.mesh.cell_centres()[c][0] / 2.0 } else { 0.0 }).powi(2)).sum::<f64>().sqrt();
        let worst = (0..s.m.n_cells()).map(off).fold(0.0, f64::max);
        println!("{shape:?}: {more:+.1e} more mass than came in, the density {:.6} to {:.6}, what goes along off by {worst:.2e} at the most", even[0], even[1]);
        assert!(more.abs() < 1e-10 && even[1] / even[0] - 1.0 < 1e-6 && worst < 0.25, "{shape:?}: {more} more mass, a density of {even:?}, {worst} off");
    }
}
