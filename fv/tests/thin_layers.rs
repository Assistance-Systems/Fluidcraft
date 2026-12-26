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
        // the ridge takes a quarter of the channel's height: 1.33 m/s over it, and more past its edge
        assert!(top < 2.2, "{top} m/s after {step} time steps in a stream of 1 m/s");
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

/// Only cells beside a bend are limited, and only for the convection that carries a cell's value on: on a straight
/// mesh, however thin its layers, and for the other schemes everything stays as it was.
#[test]
fn a_straight_mesh_and_the_other_schemes_keep_their_gradients() {
    for first in [1e-3, 1e-7] {
        assert!(mesh(first, false).overreaching().is_none(), "layers from {first} m on a flat floor");
    }
    let mut m = mesh(1e-3, true);
    assert!(!m.poor);
    let over = m.overreaching().expect("cells beside the bends").to_vec();
    let many = over.iter().filter(|o| **o).count();
    println!("{many} of {} cells", over.len());
    assert!((4..60).contains(&many), "{many} of {} cells", over.len());

    // a boundary layer's profile
    let mut phi = ScalarField::uniform(&m, "u", 0.0, Bc::Fixed);
    let floor = |x: f64| 0.25 * (1.0 - (x - 1.5).abs() / 0.5).max(0.0);
    for (v, x) in phi.cells.iter_mut().zip(m.mesh.cell_centres()) {
        *v = 1.0 - (-(x[1] - floor(x[0])) / 5e-3).exp();
    }
    let g = grad::least_squares(&m, &phi);
    for scheme in [Convection::Upwind, Convection::Central, Convection::BoundedCentral, Convection::LimitedLinear] {
        assert!(grad::for_convection(&m, &phi, &g, scheme) == g, "{scheme:?}");
    }
    let bounded = grad::barth_jespersen(&m, &phi, &g);
    for scheme in [Convection::LinearUpwind, Convection::Hybrid] {
        let used = grad::for_convection(&m, &phi, &g, scheme);
        assert!((0..m.n_cells()).all(|c| used[c] == if over[c] { bounded[c] } else { g[c] }), "{scheme:?}");
        let less = (0..m.n_cells()).filter(|&c| used[c] != g[c]).count();
        assert!(less > 0, "{scheme:?}: no cell was limited");
    }
    // a mesh whose points move has them found again
    let flat = mesh(1e-3, false).mesh.points().to_vec();
    m.set_points(flat);
    assert!(m.overreaching().is_none());
}
