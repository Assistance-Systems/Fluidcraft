// SPDX-License-Identifier: AGPL-3.0-or-later
//! A trace of air deep in the water, or of water high in the air, sets nothing in motion. The transport of
//! the volume fraction leaves such traces, down to the last digits of a number. On skewed cells, as in the
//! wall layers of a slanted part, one of 1e-10 gave a cell beside it the whole weight of water in air as a
//! force, and still water began to swirl with several centimetres a second.

#[path = "common/thin_layers.rs"]
mod thin_layers;

use fluidcraft_fv::vof::inter::Settings;
use fluidcraft_fv::vof::{FreeSurfaceBc, TwoPhase};
use fluidcraft_mesh::geom::dot;
use thin_layers::{fastest, mesh};

/// A closed tank over the ridge with its thin layers, 1 m high, with calm water up to `level` and the air over it.
fn tank(level: f64) -> TwoPhase {
    let wall = FreeSurfaceBc::Wall([0.0; 3]);
    let bcs = [("inlet", wall.clone()), ("outlet", wall.clone()), ("floor", wall), ("roof", FreeSurfaceBc::Atmosphere(0.0))];
    let mut s = TwoPhase::new(mesh(1e-3, true), &bcs, Settings::default()).unwrap();
    s.set_calm_water(level);
    s
}

/// The largest difference in potential that the gravity flux has over a face, as a height of water in air, m.
fn largest_step(s: &TwoPhase) -> f64 {
    let ph = s.settings.phases;
    let sf = s.m.mesh.face_areas();
    let flux = s.level_gravity_flux(&vec![1.0; s.m.mesh.n_faces()]);
    let step = |f: usize| flux[f].abs() * dot(s.m.delta[f], sf[f]) / dot(sf[f], sf[f]);
    (0..s.m.n_internal()).map(step).fold(0.0, f64::max) / ((ph.rho_water - ph.rho_air) * dot(s.settings.gravity, s.settings.gravity).sqrt())
}

#[test]
fn a_trace_of_the_other_fluid_has_only_its_own_weight() {
    for (full, level) in [("water", 2.0), ("air", -1.0)] {
        let mut s = tank(level);
        assert_eq!(largest_step(&s), 0.0);
        for trace in [1e-9, 1e-6, 1e-3] {
            let mut worst = 0.0f64;
            for c in 0..s.m.n_cells() {
                let pure = (s.alpha.cells[c], s.rho[c]);
                s.alpha.cells[c] = if level > 0.0 { 1.0 - trace } else { trace };
                s.rho[c] = s.settings.phases.rho(s.alpha.cells[c]);
                worst = worst.max(largest_step(&s));
                (s.alpha.cells[c], s.rho[c]) = pure;
            }
            println!("a trace of {trace:e} in {full}: {worst:.2e} m of water");
            // the trace itself weighs its share of at most 1 m
            assert!(worst <= 1.01 * trace, "a trace of {trace:e} in {full} gives a force like {worst} m of water");
        }
    }
}

#[test]
fn still_water_with_traces_stays_still() {
    // over the ridge, and through the layers on its slopes
    for level in [0.8, 0.12] {
        for trace in [0.0, 1e-9, 1e-5] {
            let mut s = tank(level);
            for c in 0..s.m.n_cells() {
                // more in some cells than in others, and none in every third
                let part = trace * [0.0, 0.3, 1.0][c % 3];
                s.alpha.cells[c] = s.alpha.cells[c].clamp(part, 1.0 - part);
            }
            let mut top = 0.0f64;
            for _ in 0..100 {
                s.step(5e-3);
                top = top.max(fastest(&s.u));
            }
            println!("water {level} m deep, traces of {trace:e}: at most {top:.2e} m/s");
            // no faster than air with a trace of water in it would fall in half a second, 0.5 g (ρ_w − ρ_a)/ρ_a times the trace
            assert!(top < 1e-6 + 4e3 * trace, "water {level} m deep with traces of {trace:e} moves with {top} m/s");
        }
    }
}
