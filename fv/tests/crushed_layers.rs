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
use fluidcraft_fv::ops::TimeScheme;
use fluidcraft_fv::scalar::{ScalarBc, ScalarSpec};
use fluidcraft_fv::simple::{FlowBc, Settings, Simple};
use fluidcraft_fv::solve::Controls;
use fluidcraft_fv::turbulence::{Inflow, Model, WallTreatment};
use fluidcraft_fv::{grad, ops, FvMesh};
use fluidcraft_mesh::block::{BlockMesh, CellShape};

/// The flow after 200 iterations: the force on the floor, with the largest residual of the last one.
fn settled(stack: Stack) -> ([f64; 3], f64) {
    settled_with(stack, false)
}

/// [`settled`] with or without the thin-layer pressure gradient.
fn settled_with(stack: Stack, thin_layer_gradient: bool) -> ([f64; 3], f64) {
    let mut s = stack.channel();
    s.settings.thin_layer_gradient = thin_layer_gradient;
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

/// With the thin-layer pressure gradient on (Green-Gauss where the stack meets the core cell), the force is within 3 % of the
/// one without layers whatever their thickness; it is a setting because it moves the force a little more than the default does.
#[test]
fn the_thin_layer_gradient_keeps_a_crushed_stack_from_changing_the_flow() {
    let shape = |layer| Stack { layer, lean: 0.0, bump: 0.2, pushed: 0.0 };
    let (without, _) = settled(shape(None));
    for layer in [1e-3, 1e-5, 1e-7] {
        let (force, left) = settled_with(shape(Some(layer)), true);
        let change = off(force, without);
        println!("thin-layer gradient, layers of {layer} m: {:.2} % from the one without them, residual {left:.1e}", 100.0 * change);
        assert!(left < 1e-9 && change < 0.03, "layers of {layer} m: {force:?}, {without:?} without them, residual {left}");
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

/// Where a stack of crushed layers ends at another wall, the velocity changes by 3·10⁵ 1/s across the
/// layers and the middle of a cell is not level with the middle of its wall face. The friction reported
/// there is still what the wall takes from the momentum equation, and the wall law goes by a speed the
/// air next to the wall has (`FvMesh::delta`).
#[test]
fn the_friction_where_a_crushed_stack_ends_is_that_of_the_flow() {
    let (layer, nu) = (1e-5, 1.5e-5);
    let m = Stack { layer: Some(layer), lean: 0.0, bump: 0.0, pushed: 0.55 }.on_a_slope(0.2);
    assert!(m.poor, "no face far off orthogonal");
    let names = ["inlet", "outlet", "floor", "roof"];
    let mut s = Simple::new(m, &names.map(|p| (p, FlowBc::Wall([0.0; 3]))), Settings { nu, ..Settings::default() }).unwrap();
    s.enable_turbulence(Model::KOmegaSst, WallTreatment::AllYPlus, Inflow::from_intensity(10.0, 0.05, 10.0, nu), &[]).unwrap();
    // the layers slide over each other, and the core goes with the uppermost
    s.set_velocity(|[x, y, _]| [6.0, 8.0, 0.0].map(|u| u * ((y - 0.2 * x) / (3.0 * layer)).min(1.0)));
    let size = |v: [f64; 3]| v.iter().map(|x| x * x).sum::<f64>().sqrt();
    let grad_u = [0, 1, 2].map(|i| grad::least_squares(&s.m, &s.u[i]));
    let wall = &mut s.turbulence.as_mut().unwrap().wall;
    wall.update(&s.m, &s.u, &grad_u, nu, None);
    for (w, speed) in wall.faces.iter().zip(&wall.u_t) {
        let beside = size([0, 1, 2].map(|i| s.u[i].cells[w.cell]));
        assert!(*speed <= 2.0 * beside, "wall face {}: {speed} m/s along the wall, {beside} m/s in the cell beside it", w.face);
    }

    let ni = s.m.n_internal();
    let mut gamma = vec![0.0; s.m.mesh.n_faces()];
    gamma[ni..].iter_mut().enumerate().for_each(|(b, g)| *g = s.turbulence.as_ref().unwrap().wall_nu(b, nu));
    let taken = [0, 1, 2].map(|i| ops::laplacian_flux(&s.m, &gamma, &s.u[i], Some(&grad_u[i])));
    let forces = s.patch_face_force_split(&names).into_iter().flat_map(|(_, faces)| faces);
    for ((f, shear), (_, force, pressure)) in s.wall_shear().into_iter().zip(forces) {
        let (area, taken) = (s.m.mesh.face_areas()[f], [0, 1, 2].map(|i| -taken[i][f]));
        let inwards = (0..3).map(|i| taken[i] * area[i]).sum::<f64>() / size(area).powi(2);
        let along = [0, 1, 2].map(|i| taken[i] - inwards * area[i]);
        for (what, a, b) in [("force", [0, 1, 2].map(|i| force[i] - pressure[i]), taken), ("shear", shear.map(|t| t * size(area)), along)] {
            assert!(size([0, 1, 2].map(|i| a[i] - b[i])) <= 1e-9 * size(taken), "wall face {f}: the {what} {a:?} is reported, the wall takes {b:?}");
        }
    }
}

/// The heat such a wall lets out is that of the air beside it too. It was that of air at 21,000 K, with
/// 300 to 400 K in the box.
#[test]
fn the_heat_lost_where_a_crushed_stack_ends_is_that_of_the_air_beside_it() {
    let (layer, nu, h) = (1e-5, 1.5e-5, 1e-6);
    let m = Stack { layer: Some(layer), lean: 0.0, bump: 0.0, pushed: 0.55 }.on_a_slope(0.2);
    let walls = ["inlet", "outlet", "floor", "roof"].map(|p| (p, FlowBc::Wall([0.0; 3])));
    let mut s = Simple::new(m, &walls, Settings { nu, ..Settings::default() }).unwrap();
    // so well insulated that the air's side of the wall counts for nothing
    let outside = |t: ScalarSpec, p: &'static str| t.bc(p, ScalarBc::Convection { h, ambient: 300.0 });
    let t = s.add_scalar(["inlet", "outlet"].into_iter().fold(ScalarSpec::temperature(nu, 0.7, 300.0), outside)).unwrap();
    // 400 K on the floor, 300 K over the layers
    s.set_scalar(t, |[x, y, _]| 400.0 - 100.0 * ((y - 0.2 * x) / (3.0 * layer)).min(1.0));
    for (f, q) in s.scalar_wall_flux(t, &["inlet", "outlet"]) {
        // the core cell over the layers carries its own gradient to the wall, and that may overshoot
        let seen = 300.0 - q / h;
        assert!((250.0..450.0).contains(&seen), "wall face {f}: loses the heat of air at {seen} K, the box has 300 to 400 K");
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
        let mut s = Simple::new(m, &walls, Settings { nu, alpha_u: 0.7, ..Settings::default() }).unwrap();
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

/// How badly a cell's pressure gradient answers its divergence, by which the surplus of the face fluxes lasts in a run
/// in time (`Simple::old_share`): not at all where the mesh is even, by a known number where its cells grow, a little on other shapes,
/// and by much where a crushed stack meets the core.
#[test]
fn the_gradient_answers_the_divergence_but_where_a_crushed_stack_meets_the_core() {
    let least_middle_most = |m: &FvMesh| {
        let mut x = m.mismatch().to_vec();
        x.sort_by(f64::total_cmp);
        [x[0], x[x.len() / 2], x[x.len() - 1]]
    };
    let block = |shape| BlockMesh::new([8; 3], [0.0; 3], [1.0; 3]).shape(shape);
    let of = |b: BlockMesh| least_middle_most(&FvMesh::new(b.build().unwrap()));
    assert!(of(block(CellShape::Hex))[2] < 1e-12);
    for r in [1.2f64, 2.0] {
        // seven steps from the first of eight cells to the last
        let most = of(block(CellShape::Hex).grading([1.0, 1.0, r.powi(7)]))[2];
        let exact = 0.5 * ((3.0 * (1.0 + r + 1.0 / r)).sqrt() - 3.0);
        println!("cells growing by {r}: {most:.5}, exact {exact:.5}");
        assert!((most - exact).abs() < 1e-3 * exact, "cells growing by {r}: {most}, exact {exact}");
    }
    for (shape, middle) in [(CellShape::Prism, 0.061), (CellShape::Tet, 0.186), (CellShape::Poly, 0.140)] {
        let x = of(block(shape));
        println!("{shape:?}: {x:.3?}");
        assert!((x[1] - middle).abs() < 0.002 && x[2] < 0.2, "{shape:?}: {x:?}");
    }
    let stack = |layer, pushed| least_middle_most(&Stack { layer, lean: 1.0, bump: 0.2, pushed }.mesh());
    assert!(stack(None, 0.0)[2] < 0.02 && stack(None, 0.3)[2] < 0.2);
    for layer in [1e-2, 1e-3, 1e-5] {
        let x = stack(Some(layer), 0.0);
        println!("layers of {layer} m: {x:.3?}");
        assert!(x[1] < 0.01 && x[2] > 0.5, "layers of {layer} m: {x:?}");
    }
}

/// Noise in a closed box, in time: nothing feeds it, so it must not grow, however small or large the time step.
/// With layers of 0.1 mm or thinner it did, by itself, and beyond every bound within a few steps. The force on a wing
/// in 10 m/s changed sign from step to step in the same way: its layers are bent round the tip.
///
/// Three things fed it: the pressure gradient of a cell carried to a lopsided face by other shares than its velocity,
/// the part of the velocity that the relaxation keeps carried without its flux, and walls whose pressure was one solve
/// behind the cells beside them.
#[test]
fn noise_in_a_closed_box_does_not_grow() {
    for (layer, lean, pushed) in [(1e-4, 0.0, 0.0), (1e-5, 0.0, 0.0), (1e-4, 1.0, 0.3), (1e-5, 1.0, 0.45)] {
        for dt in [3e-7, 1e-5, 1e-3] {
            let stack = Stack { layer: Some(layer), lean, bump: 0.2, pushed };
            let mut s = stack.noisy_box();
            s.start_transient(dt, TimeScheme::Bdf2);
            let energy = |s: &Simple| (0..s.m.n_cells()).map(|c| s.m.mesh.cell_volumes()[c] * s.u.iter().map(|u| u.cells[c].powi(2)).sum::<f64>()).sum::<f64>();
            // the first step makes of the noise a flow that closes in every cell
            s.step(10, 1e-6);
            let first = energy(&s);
            let mut most = first;
            for step in 2..=60 {
                s.step(10, 1e-6);
                most = energy(&s).max(most);
                assert!(most <= 1.02 * first, "{stack:?}, steps of {dt} s: the energy of the noise is {:.3} times the first step's after {step}", most / first);
            }
            println!(
                "{stack:?}, steps of {dt:.0e} s: the energy is at most {:.4} of the first step's and {:.4} at the end, the fastest cell has {:.1} mm/s",
                most / first,
                energy(&s) / first,
                1e3 * fastest(&s)
            );
        }
    }
}

/// A time step over such layers converges, however much it is relaxed, and to the same flow. (Not to the last digit: how
/// strongly the pressure is smoothed over the faces goes by the relaxation in SIMPLEC, and noise shows that most.)
#[test]
fn a_time_step_over_crushed_layers_converges_whatever_the_relaxation() {
    let after = |alpha_u: f64, most: usize| {
        let mut s = Stack { layer: Some(1e-3), lean: 0.5, bump: 0.2, pushed: 0.2 }.noisy_box();
        s.settings.alpha_u = alpha_u;
        s.linear.momentum = Controls { tolerance: 1e-14, rel_tol: 0.0, max_iter: 1000 };
        s.linear.pressure = Controls { tolerance: 1e-14, rel_tol: 0.0, max_iter: 10_000 };
        s.start_transient(1e-3, TimeScheme::Bdf2);
        for _ in 0..3 {
            let r = s.step(most, 1e-11);
            println!("relaxed by {alpha_u}: {} iterations, {:?}", r.outer_iterations, r.last);
            assert!(r.last.below(s.dims, 1e-11), "relaxed by {alpha_u}: {:?} after {most} iterations", r.last);
        }
        s
    };
    let (a, b) = (after(0.9, 20), after(0.5, 50));
    let speed = |s: &Simple| (0..s.m.n_cells()).map(|c| s.u.iter().map(|u| u.cells[c].powi(2)).sum::<f64>()).sum::<f64>().sqrt();
    let change = (0..a.m.n_cells()).flat_map(|c| [0, 1].map(|i| (a.u[i].cells[c] - b.u[i].cells[c]).powi(2))).sum::<f64>().sqrt();
    println!("the velocities differ by {:.2} %", 100.0 * change / speed(&a));
    assert!(change < 0.02 * speed(&a), "the velocities differ by {:.2} %", 100.0 * change / speed(&a));
}
