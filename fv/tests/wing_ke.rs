// SPDX-License-Identifier: AGPL-3.0-or-later
//! A wing on its automated mesh with the standard and the RNG k-ε model: until 2026-12-23 single
//! cells, where the convection had taken ε far below that of the cells round them, had an eddy
//! viscosity without a limit, fed a cloud of turbulence, and the drag never came to rest.

use fluidcraft_case::setup::{Domain, Setup};
use fluidcraft_case::solver::Solver;
use fluidcraft_fv::auto_mesh::{generate, plan, Flow};
use fluidcraft_fv::solver::FvSolver;
use serde_json::json;

type V3 = [f64; 3];

/// A wing of 1 m chord and 1 m span at an angle of attack of 8 degrees: NACA 0012, with `n` pieces
/// from its nose to its tail on either side.
fn wing(n: usize) -> Vec<[V3; 3]> {
    let half = |x: f64| 0.6 * (0.2969 * x.sqrt() - 0.126 * x - 0.3516 * x * x + 0.2843 * x.powi(3) - 0.1036 * x.powi(4));
    let x = |i: usize| 0.5 * (1.0 - (std::f64::consts::PI * i as f64 / n as f64).cos());
    // round the section: the upper side from the nose to the tail, and the lower one back
    let mut ring: Vec<[f64; 2]> = (0..=n).map(|i| [x(i), half(x(i))]).collect();
    ring.extend((1..n).rev().map(|i| [x(i), -half(x(i))]));
    let (s, c) = 8f64.to_radians().sin_cos();
    let at = |k: usize, y: f64| {
        let [x, z] = ring[k % ring.len()];
        [x * c + z * s, y, z * c - x * s]
    };
    let skin = (0..ring.len()).flat_map(|k| {
        let [a, b, c, d] = [at(k, -0.5), at(k + 1, -0.5), at(k + 1, 0.5), at(k, 0.5)];
        [[a, b, c], [a, c, d]]
    });
    let ends = (1..ring.len() - 1).flat_map(|k| [[at(0, -0.5), at(k + 1, -0.5), at(k, -0.5)], [at(0, 0.5), at(k, 0.5), at(k + 1, 0.5)]]);
    skin.chain(ends).collect()
}

#[test]
fn the_drag_of_a_wing_comes_to_rest_with_standard_and_rng_k_epsilon() {
    let parts = vec![("Wing/surface".to_string(), wing(40))];
    let flow = Flow { speed: 30.0, nu: 1.46e-5, y_plus: 1.0, resolve_wall: false, inviscid: false };
    let mesh = generate(&plan(&parts, &Domain::automatic(), 1.0, 5, flow).unwrap()).unwrap().mesh;
    println!("{} cells", mesh.n_cells());
    for model in ["standard_k_epsilon", "rng_k_epsilon"] {
        let setup: Setup = serde_json::from_value(json!({
            "materials": [{"name": "Air", "density": 1.225, "viscosity": 1.789e-5}],
            "physics": [{"name": "Air", "phases": {"type": "single", "material": "Air"}, "time": "steady",
                         "turbulence": model, "wall_treatment": "all_y_plus", "gravity": null,
                         "initial": {"type": "uniform", "velocity": [10.0, 0.0, 0.0]}}],
            "regions": [{"name": "Tunnel", "physics": "Air", "domain": Domain::automatic(),
                         "boundaries": [
                {"name": "Wind", "surfaces": ["domain/x-"], "type": "inlet", "speed": 30.0, "direction": [1.0, 0.0, 0.0]},
                {"name": "Out", "surfaces": ["domain/x+"], "type": "outlet", "pressure": 0.0},
                {"name": "Sides", "surfaces": ["domain/y-", "domain/y+", "domain/z-", "domain/z+"], "type": "wall", "slip": true},
                {"name": "Wing", "surfaces": ["Wing/surface"], "type": "wall"}]}]
        }))
        .unwrap();
        let mut run = FvSolver::new(&setup, "Tunnel", mesh.clone()).unwrap();
        let (mut least, mut most, mut thickest) = (f64::INFINITY, 0.0f64, 0.0f64);
        for it in 1..=30 {
            run.begin_step(1.0).unwrap();
            run.outer_iter(&[]).unwrap();
            run.end_step().unwrap();
            // the coefficient on 1 m², and the largest eddy viscosity over that of the air
            let drag = run.flow.force(&["Wing/surface"])[0] / (0.5 * 30.0 * 30.0);
            let nut = run.flow.turbulence.as_ref().unwrap().model.nut().iter().fold(0.0f64, |a, b| a.max(*b)) / 1.46e-5;
            if it % 5 == 0 {
                println!("  {model}, iteration {it}: drag coefficient {drag:.4}, eddy viscosity up to {nut:.1e} times that of the air");
            }
            if it >= 10 {
                (least, most) = (least.min(drag), most.max(drag));
            }
            thickest = thickest.max(nut);
        }
        // before, up to 1.41 with the standard model and 0.47 with RNG where 0.066 is right, and an
        // eddy viscosity of 8·10⁶ and 5·10⁶ times that of the air
        assert!(most < 1.15 * least, "{model}: the drag coefficient went between {least} and {most}");
        assert!(thickest < 1e4, "{model}: an eddy viscosity of {thickest:.1e} times that of the air");
    }
}
