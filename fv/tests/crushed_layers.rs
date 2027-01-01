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

use crushed::{fastest, Stack, CELLS, LAYERS};
use fluidcraft_case::species::{ideal_gas_density, library_gas};
use fluidcraft_fv::density::{Gas, Law, Temperature, VariableDensity, ViscosityLaw};
use fluidcraft_fv::ops::TimeScheme;
use fluidcraft_fv::scalar::{ScalarBc, ScalarSpec};
use fluidcraft_fv::simple::{FlowBc, Settings, Simple};
use fluidcraft_fv::solve::Controls;
use fluidcraft_fv::turbulence::{Inflow, Model, WallTreatment};
use fluidcraft_fv::{grad, ops, Bc, FvMesh, ScalarField};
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

/// The cells of the stack, each with the wall under it and the faces it has in the stack. A stack that has room
/// has none of these.
#[test]
fn the_cells_of_a_crushed_stack_are_found() {
    let shape = |layer| Stack { layer: Some(layer), lean: 0.5, bump: 0.2, pushed: 0.0 };
    let mut m = shape(1e-4).mesh();
    let (own, ni) = (m.mesh.owner().to_vec(), m.n_internal());
    let c = m.crushed();
    assert_eq!(c.cells.len(), CELLS[0] * LAYERS);
    let floor = m.mesh.patches().iter().find(|p| p.name == "floor").unwrap().faces();
    for k in &c.cells {
        let faces = m.mesh.cell_faces(k.cell);
        assert!(faces.contains(&k.above) && faces.contains(&k.below) && floor.contains(&(k.under + ni)), "{k:?}");
        // straight over the wall face, which is a stack's width from the next one
        let (cell, wall) = (m.mesh.cell_centres()[k.cell], m.mesh.face_centres()[k.under + ni]);
        assert!((cell[0] - wall[0]).abs() < 1e-3, "{k:?}: at {cell:?} over the wall at {wall:?}");
        assert_eq!(own[k.under + ni] == k.cell, k.below == k.under + ni, "{k:?}: the lowest one is on the wall");
    }
    assert!(shape(0.02).mesh().crushed().cells.is_empty(), "layers of 2 cm have room");
    // a mesh whose points move has them found again
    let room = shape(0.02).mesh().mesh.points().to_vec();
    m.set_points(room);
    assert!(m.crushed().cells.is_empty());
}

/// A cell on the wall that is thin along it is in the stack that goes that way, on the side of a small step in
/// the wall, and no layer on the wall under it. Taken for one, the faces between the layers of its own stack counted as
/// the sides of a layer, and a wing with fine cells round its nose was lost with 570 m/s through them.
#[test]
fn a_cell_that_is_thin_along_the_wall_is_no_layer_on_it() {
    // a column 0.1 mm wide between two of 1 m, over a lowest row 10 mm high under cells of 2 m
    let mut m = FvMesh::new(BlockMesh::new_2d(3, 2, [0.0, 0.0], [3.0, 2.0], 0.1).build().unwrap());
    let points = m.mesh.points().iter().map(|&[x, y, z]| {
        let x = [0.0, 1.0, 1.0001, 2.0][x.round() as usize];
        [x, if y == 1.0 { 0.01 } else { y }, z]
    });
    let points = points.collect();
    m.set_points(points);
    assert_eq!(m.crushed().cells.iter().map(|k| k.cell).collect::<Vec<_>>(), [0, 2]);
}

/// What a field does across the layers says nothing about its slope along the wall, where the wall folds
/// too: there the centre of the next cell lies a hundred times a layer's height out of the layer's plane. A
/// fold of 53 degrees gave the pressure a slope along the wall of a quarter of the one across the layers, which is
/// 10⁶ m/s² in a strong wind.
#[test]
fn a_change_across_crushed_layers_is_no_slope_along_the_wall() {
    let layer = 1e-4;
    let m = Stack { layer: Some(layer), lean: 0.0, bump: 0.0, pushed: 0.0 }.over_a_ridge(0.25);
    let (cells, ni) = (m.crushed().cells.clone(), m.n_internal());
    assert_eq!(cells.len(), CELLS[0] * LAYERS);
    let normal = |k: &fluidcraft_fv::CrushedCell| {
        let s = m.mesh.face_areas()[k.under + ni].map(|x| -x);
        s.map(|x| x / s.iter().map(|x| x * x).sum::<f64>().sqrt())
    };
    let dot = |a: [f64; 3], b: [f64; 3]| (0..3).map(|i| a[i] * b[i]).sum::<f64>();
    // the number of layers under a cell
    let level = |c: usize| {
        let mut k = cells.iter().find(|k| k.cell == c)?;
        let mut under = 0.0;
        while k.below < ni {
            let next = m.mesh.owner()[k.below] + m.mesh.neighbour()[k.below] - k.cell;
            (k, under) = (cells.iter().find(|k| k.cell == next)?, under + 1.0);
        }
        Some(under)
    };
    // 100 m²/s² more in every layer from half of that below the first one on, and what the uppermost has over them
    let mut p = ScalarField::uniform(&m, "p", 300.0, Bc::ZeroGradient);
    for c in 0..m.n_cells() {
        p.cells[c] = level(c).map_or(300.0, |k| 100.0 * k);
    }
    p.update_boundary(&m, None);
    cells.iter().for_each(|k| p.boundary[k.under] = -50.0);
    let g = grad::least_squares(&m, &p);
    for k in &cells {
        let across = dot(g[k.cell], normal(k));
        let along = [0, 1, 2].map(|i| g[k.cell][i] - across * normal(k)[i]);
        let along = dot(along, along).sqrt();
        assert!(across > 0.1 * 100.0 / layer, "{k:?}: {across} m/s² across the layer");
        // (the way to the cell over the stack is not quite the one across it)
        assert!(along < 0.02 * across, "{k:?}: {along} m/s² along the wall of a pressure that changes across the layers only ({across} m/s²)");
    }

    // and one that rises along the wall has the slope it has, at the folds as well
    let rise = |x: f64| x + (1.25f64.sqrt() - 1.0) * (x - 1.0).clamp(0.0, 1.0);
    for c in 0..m.n_cells() {
        p.cells[c] = rise(m.mesh.cell_centres()[c][0]);
    }
    p.update_boundary(&m, None);
    let g = grad::least_squares(&m, &p);
    for k in &cells {
        let x = m.mesh.cell_centres()[k.cell][0];
        // (the zero gradient on the inlet and the outlet is felt in the cells beside them)
        if (0.2..2.8).contains(&x) {
            let along = (dot(g[k.cell], g[k.cell]) - dot(g[k.cell], normal(k)).powi(2)).sqrt();
            assert!((along - 1.0).abs() < 0.1, "{k:?} at {x} m: a slope of {along} along the wall, 1 is right");
        }
    }
}

/// A wind over a ridge with crushed layers on it, stacks that lean and stacks that do not. The air beside the
/// thin cells at the folds came through their sides at a hundred times its speed, and from there
/// the run was lost within 60 iterations: a house that met the wind with a corner of its roof did the same.
#[test]
fn a_wind_over_a_ridge_with_crushed_layers_settles() {
    let run = |layer, lean| {
        let mut s = Stack { layer, lean, bump: 0.0, pushed: 0.0 }.in_the_wind(Model::KOmegaSst);
        let (mut top, mut left) = (fastest(&s), 0.0);
        for i in 1..=200 {
            let r = s.iterate();
            top = fastest(&s).max(top);
            assert!(top < 20.0, "layers of {layer:?} m leaning {lean}: {top} m/s after {i} iterations in a wind of 10 m/s");
            left = r.u[0].max(r.u[1]);
        }
        (s.force(&["floor"])[0], top, left)
    };
    let (without, ..) = run(None, 0.0);
    for lean in [-0.5, 0.0, 0.5] {
        let (drag, top, left) = run(Some(1e-4), lean);
        println!("layers of 0.1 mm leaning {lean}: at most {top:.1} m/s, drag {drag:.3} ({without:.3} without them), residual {left:.1e}");
        assert!(left < 1e-6, "leaning {lean}: residual {left}");
        assert!((drag / without - 1.0).abs() < 0.15, "leaning {lean}: drag {drag}, {without} without the layers");
    }
}

/// Water past the square edge of a 2.7 mm plate, in the 260 cells round it of a mesh the program made. The wall it
/// snapped ends at the edge in a strip 0.17 mm high, with a crushed stack on it under one large cell whose centre lies far
/// beside the strip. With least-squares slopes in the stack the low pressure on the strip drove the water of 0.6 m/s on to
/// 2.7 m/s, and with the neighbours laid into the plane of the layers it fell by an eighth from one iteration to the
/// next and the water went at hundreds of metres a second.
#[test]
fn water_past_the_square_edge_of_a_plate_keeps_its_speed() {
    let edge = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/plate_edge");
    let m = FvMesh::new(fluidcraft_mesh::foam::read(&edge).unwrap());
    assert!(m.crushed().cells.len() > 20, "{} cells in crushed stacks", m.crushed().cells.len());
    let (stream, nu) = ([0.6, 0.0, 0.0], 1e-6);
    let bcs = [("plate", FlowBc::Wall([0.0; 3])), ("stream", FlowBc::inlet(move |_| stream)), ("outlet", FlowBc::Outlet(0.0))];
    let mut s = Simple::new(m, &bcs, Settings { nu, alpha_u: 0.6, ..Settings::default() }).unwrap();
    s.enable_turbulence(Model::KOmegaSst, WallTreatment::AllYPlus, Inflow::from_intensity(0.6, 0.05, 10.0, nu), &[]).unwrap();
    s.set_velocity(|_| stream);
    s.potential_start();
    let speeds = (0..60).map(|_| {
        s.iterate();
        fastest(&s)
    });
    let speeds: Vec<f64> = speeds.collect();
    println!("{speeds:.2?} m/s");
    assert!(speeds.iter().all(|u| *u < 2.6) && speeds[59] < 1.8, "{speeds:.2?} m/s in water of 0.6 m/s");
}

/// On a mesh with crushed layers the turbulence starts with eddies that have room beside the wall, in the
/// quantities of every model; on any other it starts as it comes in.
#[test]
fn the_turbulence_starts_with_eddies_that_have_room_over_crushed_layers() {
    let room = |y: f64, k: f64| 0.41 * y * 0.09f64.powf(0.25) * k.sqrt();
    let models =
        [Model::KOmegaSst, Model::KOmega, Model::SpalartAllmaras, Model::RealizableKEpsilon, Model::StandardKEpsilon { kato_launder: false }, Model::Earsm, Model::SsgLrrRsm];
    for model in models {
        let start = |layer| Stack { layer, lean: 0.0, bump: 0.0, pushed: 0.0 }.in_the_wind(model);
        let s = start(Some(1e-4));
        let t = s.turbulence.as_ref().unwrap();
        let far = t.nut().iter().fold(0.0f64, |a, &v| a.max(v));
        let mut small = 0;
        for (c, (&nut, &y)) in t.nut().iter().zip(&t.y).enumerate() {
            let k = t.k().map_or(1.0, |k| k[c]);
            assert!(nut > 0.0 && nut <= room(y, k) * (1.0 + 1e-9), "{model:?}, cell {c}: an eddy viscosity of {nut} m²/s {y} m from the wall, there is room for {}", room(y, k));
            // what the model solves goes with it
            if let Some(omega) = t.omega() {
                assert!((omega[c] * nut / k - omega[0] * t.nut()[0] / t.k().unwrap()[0]).abs() < 1e-6, "{model:?}, cell {c}: ω {}, k {k}, eddy viscosity {nut}", omega[c]);
            }
            small += (nut < 0.01 * far) as usize;
        }
        assert!(small >= CELLS[0] * LAYERS, "{model:?}: {small} cells with small eddies");
        let s = start(None);
        let nut = s.turbulence.as_ref().unwrap().nut();
        assert!(nut.iter().all(|v| *v == nut[0]), "{model:?}: without crushed layers the start is what comes in");
    }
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
