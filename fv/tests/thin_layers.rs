// SPDX-License-Identifier: AGPL-3.0-or-later
//! Thin wall layers over a bend in the wall: a layer's cell must not carry the steep change across the layers
//! along the wall to the cells beside it. A laminar run in time on the default mesh of a car, a wing, a cube
//! or a slanted plate was lost in its first time step, a run with a free surface over a slanted plate
//! after 22.

#[path = "common/thin_layers.rs"]
mod thin_layers;

use fluidcraft_fv::ops::{Convection, TimeScheme};
use fluidcraft_fv::vof::inter;
use fluidcraft_fv::{grad, Bc, ScalarField};
use thin_layers::{air, fastest, mesh, stream};

#[test]
fn air_in_time_over_a_ridge_with_thin_layers_keeps_its_speed() {
    let mut s = air();
    s.start_transient(0.02, TimeScheme::Bdf2);
    let mut top = 0.0;
    for step in 1..=40 {
        s.step(20, 1e-6);
        top = fastest(&s.u).max(top);
        // The ridge takes a quarter of the channel's height: 1.33 m/s over it, and more past its sharp top, where a flow without
        // friction has no end to its speed. Cells a quarter of the size have 3.2 m/s there after one step, and a mean of 1.9 m/s over
        // the cell that has the 2.36 m/s here. (It was 1.9 m/s here as well, and the limit 2.2, until the cells beside a sharp edge
        // kept the speed of the stream that goes over it.)
        assert!(top < 2.6, "{top} m/s after {step} time steps in a stream of 1 m/s");
    }
    println!("at most {top:.2} m/s");
}

#[test]
fn water_over_a_ridge_with_thin_layers_keeps_its_speed() {
    let mut s = stream(inter::Settings::default());
    let mut top = 0.0;
    for step in 1..=40 {
        s.step(0.02);
        top = fastest(&s.u).max(top);
        assert!(top < 2.0, "{top} m/s after {step} time steps in a stream of 0.5 m/s");
    }
    println!("at most {top:.2} m/s");
}

/// Only cells beside a bend have other slopes than the least squares, and of those that overreach the thin ones have slopes of their
/// own while the others are limited, for the convection that carries a cell's value on. On a straight mesh, however thin its layers,
/// everything stays as it was.
#[test]
fn a_straight_mesh_keeps_its_gradients_and_only_cells_at_a_bend_have_others() {
    for first in [1e-3, 1e-7] {
        let m = mesh(first, false);
        assert!(m.overreaching().is_none(), "layers from {first} m on a flat floor");
        assert!((0..m.n_cells()).all(|c| !m.in_bent_layer(c)), "layers from {first} m on a flat floor");
    }
    let mut m = mesh(1e-3, true);
    assert!(!m.poor);
    let over = m.overreaching().expect("cells beside the bends").to_vec();
    let many = over.iter().filter(|o| **o).count();
    let bent = (0..m.n_cells()).filter(|c| m.in_bent_layer(*c)).count();
    println!("{many} of {} cells overreach, {bent} are thin and beside a bend", over.len());
    assert!((4..60).contains(&many), "{many} of {} cells", over.len());
    assert!((4..60).contains(&bent), "{bent} of {} cells", over.len());

    // a boundary layer's profile
    let mut phi = ScalarField::uniform(&m, "u", 0.0, Bc::Fixed);
    let floor = |x: f64| 0.25 * (1.0 - (x - 1.5).abs() / 0.5).max(0.0);
    for (v, x) in phi.cells.iter_mut().zip(m.mesh.cell_centres()) {
        *v = 1.0 - (-(x[1] - floor(x[0])) / 5e-3).exp();
    }
    let g = grad::least_squares(&m, &phi);
    let bounded = grad::barth_jespersen(&m, &phi, &g);
    let own = grad::unlimited_for_convection(&m, &phi, &g).expect("cells beside the bends");
    for scheme in [Convection::Upwind, Convection::Central, Convection::BoundedCentral, Convection::LimitedLinear, Convection::LinearUpwind, Convection::Hybrid] {
        let used = grad::for_convection(&m, &phi, &g, scheme);
        let extrapolates = matches!(scheme, Convection::LinearUpwind | Convection::Hybrid);
        let expected = |c: usize| {
            if m.in_bent_layer(c) {
                own[c]
            } else if extrapolates && over[c] {
                bounded[c]
            } else {
                g[c]
            }
        };
        assert!((0..m.n_cells()).all(|c| used[c] == expected(c)), "{scheme:?}");
        let other = (0..m.n_cells()).filter(|&c| used[c] != g[c]).count();
        assert!((4..100).contains(&other), "{scheme:?}: {other} cells have another slope");
    }
    let all = grad::limited_for_convection(&m, &phi, &g);
    assert!((0..m.n_cells()).all(|c| all[c] == if m.in_bent_layer(c) { own[c] } else { bounded[c] }));
    // a mesh whose points move has them found again
    let flat = mesh(1e-3, false).mesh.points().to_vec();
    m.set_points(flat);
    assert!(m.overreaching().is_none() && (0..m.n_cells()).all(|c| !m.in_bent_layer(c)));
}
