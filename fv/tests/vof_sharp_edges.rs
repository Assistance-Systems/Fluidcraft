// SPDX-License-Identifier: AGPL-3.0-or-later
//! Water that shoots past the sharp edge of a wall leaves the wall behind it dry, on meshes with layers of thin cells that fan out round the
//! edge, as the mesher makes them: behind the square stern of a hull, and on top of a box that a dam break runs into.
//!
//! `cargo test -p fluidcraft-fv --release --test vof_sharp_edges -- --nocapture`

#[path = "common/box_in_a_tank.rs"]
mod box_in_a_tank;
#[path = "common/stern.rs"]
mod stern;

use fluidcraft_fv::vof::inter::Settings;
use fluidcraft_fv::vof::TwoPhase;

/// Run to `end` and average what `of` says from `from` on.
fn mean(s: &mut TwoPhase, from: f64, end: f64, of: impl Fn(&TwoPhase) -> f64) -> f64 {
    let (mut dt, mut sum, mut time) = (1e-4f64, 0.0, 0.0);
    while s.time < end {
        dt = s.stable_dt(0.5, 0.25, (1.2 * dt).min(1e-3));
        s.settings.alpha_substeps = s.auto_alpha_substeps(dt, 0.25, 8);
        s.step(dt);
        if s.time > from {
            sum += dt * of(s);
            time += dt;
        }
    }
    sum / time
}

/// The stream leaves the bottom of the hull at the edge and goes on as it came, and the stern stands in the air, however thin the cells on the hull
/// are. (Held to the walls behind the edge the stream was drawn up the stern, and in one velocity with the air in the thin cells there it sucked the
/// air down after it.)
#[test]
fn a_square_stern_runs_dry() {
    for first in [4e-3, 2e-3, 1e-3] {
        let mut s = stern::in_a_stream(first, Settings::default());
        let lowest = mean(&mut s, 0.3, 0.6, stern::lowest_on_the_stern) / (0.5 * 998.2 * stern::SPEED.powi(2));
        println!("cells of {:.0} mm on the hull: the lowest pressure on the stern is {lowest:.4} times that of the stream", 1e3 * first);
        assert!(lowest > -0.04, "cells of {:.0} mm: the stern is sucked at by {:.3} of the stream's pressure", 1e3 * first, -lowest);
    }
}

/// The water that shoots up the front of the box goes over its top. In the experiment the sensors there show nothing from 0.4 to 1.0 s. (0.14.0 sucked
/// it down with 1.1 kPa.)
#[test]
fn water_that_shoots_up_the_front_of_a_box_leaves_its_top_dry() {
    let mut s = box_in_a_tank::with_layers(0.25 * box_in_a_tank::HEIGHT, 4e-3);
    let top = mean(&mut s, 0.44, 0.58, box_in_a_tank::pressure_on_the_top);
    println!("the pressure on the top of the box behind its front edge: {top:.0} Pa");
    assert!(top.abs() < 400.0, "{top:.0} Pa on the top of the box");
}
