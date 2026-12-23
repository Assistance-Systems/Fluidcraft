// SPDX-License-Identifier: AGPL-3.0-or-later
//! Prism layers crushed against the wall: where the mesher finds no room for them, a stack of cells
//! a micrometre high stays under core cells of ordinary size. The flow must be that of the mesh
//! without the stack, whatever its thickness.
//!
//! Before 2026-12-23 it was not: a car in 30 m/s on the default mesh started at 13,000 m/s and
//! diverged within five iterations, and so did the channel here with layers of 0.1 mm and thinner.
//! See [`fluidcraft_fv::ops::LOPSIDED`] and `Simple::potential_start`.

#[path = "common/crushed.rs"]
mod crushed;

use crushed::{fastest, Stack, CELLS};
use fluidcraft_case::species::{ideal_gas_density, library_gas};
use fluidcraft_fv::density::{Gas, Law, Temperature, VariableDensity, ViscosityLaw};
use fluidcraft_fv::ops;
use fluidcraft_fv::scalar::{ScalarBc, ScalarSpec};
use fluidcraft_fv::simple::{FlowBc, Settings, Simple};
use fluidcraft_fv::solve::Controls;

/// The flow after 200 iterations: the force on the floor, with the largest residual of the last one.
fn settled(stack: Stack) -> ([f64; 3], f64) {
    let mut s = stack.channel();
    // the inlet's fastest is 1.5 m/s, and the bump narrows the channel to 80 %
    let start = fastest(&s);
    assert!(start < 2.2, "{stack:?}: starts at {start} m/s");
    let mut left = 0.0;
    for i in 1..=200 {
        let r = s.iterate();
        let speed = fastest(&s);
        assert!(speed < 1.8, "{stack:?}: {speed} m/s after {i} iterations");
        left = r.u[0].max(r.u[1]);
    }
    (s.force(&["floor"]), left)
}

/// The largest difference between two forces, over the size of the second.
fn off(a: [f64; 3], b: [f64; 3]) -> f64 {
    let size = |v: [f64; 3]| v.iter().map(|x| x * x).sum::<f64>().sqrt();
    size([0, 1, 2].map(|i| a[i] - b[i])) / size(b)
}

#[test]
fn a_crushed_stack_does_not_change_the_flow_whatever_its_thickness() {
    let shape = |layer| Stack { layer, lean: 0.0, bump: 0.2, pushed: 0.0 };
    let (without, left) = settled(shape(None));
    assert!(left < 1e-9, "{left}");
    for layer in [1e-3, 1e-4, 1e-5, 1e-6, 1e-7] {
        assert_eq!(shape(Some(layer)).mesh().lopsided.len(), CELLS[0]);
        let (force, left) = settled(shape(Some(layer)));
        let change = off(force, without);
        println!("layers of {layer} m: force on the floor {force:?}, {:.2} % from the one without them, residual {left:.1e}", 100.0 * change);
        assert!(left < 1e-9, "layers of {layer} m: residual {left}");
        assert!(change < 0.02, "layers of {layer} m: {force:?}, {without:?} without them");
    }
}

/// Stacks that lean along the wall under a core of pushed points, up to faces more than 70 degrees off
/// orthogonal, where the corrections are limited: the force does not depend on how thin the layers are.
/// (It is a few per cent from the one without them, as the pressure on the wall is then taken from
/// core cells of 8 cm in another way.)
#[test]
fn a_leaning_stack_under_a_rough_core_settles_too() {
    let mut rough = 0;
    for (lean, pushed) in [(0.5, 0.2), (1.0, 0.3)] {
        let shape = |layer| Stack { layer, lean, bump: 0.2, pushed };
        let (without, _) = settled(shape(None));
        let mut thicker = None;
        for layer in [1e-4, 1e-5, 1e-6] {
            let (force, left) = settled(shape(Some(layer)));
            println!(
                "layers of {layer} m leaning {lean}, core pushed {pushed}: force {force:?}, {:.2} % from the one without them, residual {left:.1e}",
                100.0 * off(force, without)
            );
            assert!(left < 1e-6, "{:?}: residual {left}", shape(Some(layer)));
            assert!(off(force, without) < 0.08, "{:?}: {force:?}, {without:?} without the layers", shape(Some(layer)));
            let thicker = thicker.replace(force).unwrap_or(force);
            assert!(off(force, thicker) < 2e-3, "{:?}: {force:?}, {thicker:?} with thicker layers", shape(Some(layer)));
        }
        rough += shape(Some(1e-6)).mesh().poor as usize;
    }
    assert!(rough > 0, "no mesh had faces far off orthogonal");
}

/// What a pressure solve leaves goes out of every cell as it came in, at faces far off orthogonal too:
/// the fluxes have the correction the equation was solved with.
#[test]
fn the_flow_closes_in_every_cell_of_a_rough_mesh() {
    for (layer, pushed) in [(None, 0.45), (Some(1e-5), 0.3)] {
        let mut s = Stack { layer, lean: 1.0, bump: 0.2, pushed }.channel();
        assert!(s.m.poor, "layers of {layer:?} m: no face far off orthogonal");
        s.linear.pressure = Controls { tolerance: 1e-16, rel_tol: 1e-12, max_iter: 10_000 };
        for i in 1..=5 {
            s.iterate();
            let inflow: f64 = s.m.mesh.patches().iter().filter(|p| p.name == "inlet").flat_map(|p| p.faces()).map(|f| -s.flux[f]).sum();
            let open = ops::divergence(&s.m, &s.flux).iter().fold(0.0f64, |a, d| a.max(d.abs())) / inflow;
            println!("layers of {layer:?} m, iteration {i}: at most {open:.1e} of the inflow is lost or made in a cell");
            assert!(open < 1e-9, "layers of {layer:?} m, iteration {i}: {open} of the inflow is lost or made in a cell");
        }
    }
}

/// Air of 300 K that walls of 400 K heat stays between the two, before the flow has settled too, when
/// the pressure equation is not yet solved in the thinnest cells and the flow does not close there.
#[test]
fn heated_air_stays_between_the_inflow_and_the_walls_while_the_flow_settles() {
    for (layer, pushed) in [(None, 0.45), (Some(1e-5), 0.3)] {
        let mut s = Stack { layer, lean: 1.0, bump: 0.2, pushed }.channel();
        assert!(s.m.poor, "layers of {layer:?} m: no face far off orthogonal");
        s.linear.pressure = Controls { tolerance: 1e-16, rel_tol: 0.5, max_iter: 3 };
        let spec = ScalarSpec::temperature(0.01, 0.7, 300.0).bc("inlet", ScalarBc::Value(300.0));
        let t = s.add_scalar(spec.bc("floor", ScalarBc::Value(400.0)).bc("roof", ScalarBc::Value(400.0))).unwrap();
        for i in 1..=30 {
            s.iterate();
            let (low, high) = s.scalars[t].field.cells.iter().fold((f64::MAX, f64::MIN), |(l, h), &v| (l.min(v), h.max(v)));
            println!("layers of {layer:?} m, iteration {i}: {low} to {high} K");
            assert!(low > 299.0 && high < 403.0, "layers of {layer:?} m, iteration {i}: {low} to {high} K");
        }
    }
}

/// Air in a closed box, warmer above: the buoyancy reaches the face over the stack with the coefficient
/// the pressure has there, so the air comes to rest.
#[test]
fn layered_air_over_a_crushed_stack_comes_to_rest() {
    for layer in [1e-3, 1e-5, 1e-6] {
        let m = Stack { layer: Some(layer), lean: 0.0, bump: 0.0, pushed: 0.0 }.mesh();
        let walls = ["inlet", "outlet", "floor", "roof"].map(|p| (p, FlowBc::Wall([0.0; 3])));
        let nu = 0.01;
        let mut s = Simple::new(m, &walls, Settings { nu, alpha_u: 0.7, fresh_boundary: true, ..Settings::default() }).unwrap();
        let warmer_above = |x: [f64; 3]| 300.0 + 30.0 * x[1];
        let ends = [("floor", 300.0), ("roof", 330.0)];
        let t = ends.iter().fold(ScalarSpec::temperature(nu, 0.7, 300.0), |t, &(p, v)| t.bc(p, ScalarBc::Value(v)));
        let t = s.add_scalar(t).unwrap();
        let centres = s.m.mesh.cell_centres().to_vec();
        s.scalars[t].field.cells.iter_mut().zip(&centres).for_each(|(v, x)| *v = warmer_above(*x));
        let air = library_gas("air").unwrap().properties;
        let rho = ideal_gas_density(101_325.0, air.molar_mass, 300.0);
        let law = Law::IdealGas { pressure: 101_325.0, temperature: Temperature::Scalar(t), gases: vec![Gas { scalar: None, props: air }] };
        s.enable_variable_density(VariableDensity::new(&s.m, law, ViscosityLaw::Constant(nu * rho), rho, Some([0.0, -9.81, 0.0]))).unwrap();
        let mut fast = vec![];
        for _ in 0..200 {
            s.iterate();
            fast.push(fastest(&s));
        }
        println!("layers of {layer} m: {:.1e} m/s after the first iteration, {:.1e} m/s after the last", fast[0], fast[199]);
        assert!(fast[199] < 1e-9, "layers of {layer} m: {} m/s in air at rest", fast[199]);
    }
}
