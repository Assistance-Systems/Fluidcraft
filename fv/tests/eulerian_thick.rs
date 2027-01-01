// SPDX-License-Identifier: AGPL-3.0-or-later
//! Bubbles, drops and particles in thick liquids with the two-fluid solver, at the time steps a user's run takes. The
//! pressure correctors bring friction one cell further each, so in a liquid like glycerol most of it came many steps
//! late, and the first step was a quarter of a second long: a cloud of bubbles rose 35 % too short a way in its first
//! second. See `fv/src/eulerian/friction.rs`.
//!
//! The right numbers are this solver's own with steps of 0.5 and 1 ms, too short to leave out much friction. The code from
//! before the correction gives the same with them.

use fluidcraft_case::setup::Setup;
use fluidcraft_case::solver::{step_coupled, Solver};
use fluidcraft_fv::eulerian::case::{eulerian_run, EulerianRun};
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::PatchKind;
use serde_json::{json, Value};

/// A thick liquid in a box 0.1 m wide and 0.2 m high under a surface that lets gas out, with a cloud of another phase in it
/// between 30 % and 70 % of the width.
struct Cloud {
    /// The liquid: kg/m³ and Pa·s.
    density: f64,
    viscosity: f64,
    /// What the cloud is of, how much of it there is where it starts, and between which heights, m.
    of: Value,
    diameter: f64,
    share: f64,
    from: [f64; 2],
    /// The last cell across and up over the first.
    grade: [f64; 2],
    slippery: bool,
}

impl Cloud {
    /// Bubbles of 4 mm on the floor of a box of glycerol.
    fn glycerol() -> Cloud {
        let of = json!({"type": "bubbles", "gas": "air"});
        Cloud { density: 1260.0, viscosity: 1.4, of, diameter: 0.004, share: 0.2, from: [-1.0, 0.06], grade: [1.0, 1.0], slippery: false }
    }

    fn start(&self) -> EulerianRun {
        let [low, high] = self.from;
        let start = json!([{"region": {"type": "box", "min": [0.03, low, -1.0], "max": [0.07, high, 1.0]}, "fraction": self.share}]);
        let s: Setup = serde_json::from_value(json!({
            "materials": [{"name": "Liquid", "density": self.density, "viscosity": self.viscosity}, {"name": "Oil", "density": 900.0, "viscosity": 1.4}],
            "physics": [{"name": "Liquid", "phases": {"type": "single", "material": "Liquid"}, "time": "transient", "turbulence": "laminar",
                         "gravity": [0.0, -9.80665, 0.0], "initial": {"type": "uniform", "velocity": [0.0, 0.0, 0.0]},
                         "eulerian": {"phases": [{"name": "Cloud", "material": self.of, "diameter": self.diameter, "start": start}]}}],
            "regions": [{"name": "Box", "physics": "Liquid",
                         "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                         "boundaries": [{"name": "Walls", "surfaces": ["left", "right", "floor"], "type": "wall", "slip": self.slippery},
                                        {"name": "Surface", "surfaces": ["top"], "type": "wall", "slip": true, "eulerian": {"type": "degassing"}}]}]
        }))
        .unwrap();
        let mesh = BlockMesh::new_2d(20, 40, [0.0; 2], [0.1, 0.2], 0.01)
            .grading([self.grade[0], self.grade[1], 1.0])
            .side(0, "left", PatchKind::Wall)
            .side(1, "right", PatchKind::Wall)
            .side(2, "floor", PatchKind::Wall)
            .side(3, "top", PatchKind::Wall)
            .build()
            .unwrap();
        eulerian_run(&s, "Box", mesh).unwrap().0
    }

    /// Lets the cloud go and looks at how high its middle is after `times`, s: how far it has moved must be within `within` of
    /// what `right` has, m, and the fastest the liquid gets at most a tenth above `fastest`, m/s.
    fn moves(&self, name: &str, times: [f64; 3], right: [f64; 3], within: f64, fastest: f64) {
        let mut run = self.start();
        let started = middle(&run);
        let (mut t, mut steps, mut top) = (0.0, 0, 0.0f64);
        let heights = times.map(|end| {
            while t < end - 1e-9 {
                let dt = run.max_dt().unwrap().min(LONGEST).min(end - t);
                step_coupled(&mut run, &mut [], dt, 1, 0.0).unwrap();
                t += dt;
                steps += 1;
                let u = &run.solver.uc;
                let speed = |c: usize| (0..3).map(|i| u[i].cells[c].powi(2)).sum::<f64>().sqrt();
                // (a speed that is not a number counts as the highest)
                top = (0..run.solver.alpha.len()).map(speed).fold(top, |a, b| if b <= a { a } else { b });
            }
            middle(&run)
        });
        println!("{name}: from {:.2} to {:.2?} mm in {steps} steps, right {:.2?}, at most {top:.4} m/s", 1e3 * started, heights.map(|h| 1e3 * h), right.map(|h| 1e3 * h));
        for (h, r) in heights.iter().zip(right) {
            assert!(((h - started) / (r - started) - 1.0).abs() < within, "{name}: {h} m where {r} is right");
        }
        assert!(top < 1.1 * fastest, "{name}: {top} m/s where {fastest} is right");
    }
}

/// The longest step, s, so that none waits long for the next look.
const LONGEST: f64 = 0.25;

/// How high the middle of the cloud is, m.
fn middle(run: &EulerianRun) -> f64 {
    let s = &run.solver;
    let (vol, x) = (s.m.mesh.cell_volumes(), s.m.mesh.cell_centres());
    let (all, high) = (0..s.alpha.len()).fold((0.0, 0.0), |(a, h), c| (a + s.alpha[c] * vol[c], h + s.alpha[c] * vol[c] * x[c][1]));
    high / all
}

#[test]
fn bubbles_rise_through_glycerol_as_fast_as_they_should() {
    Cloud::glycerol().moves("bubbles in glycerol", [0.25, 0.5, 1.0], [0.04122, 0.05513, 0.07862], 0.1, 0.1116);
    // and on cells that are thin beside the walls
    let thin = Cloud { grade: [20.0, 30.0], ..Cloud::glycerol() };
    thin.moves("on thin cells", [0.25, 0.5, 1.0], [0.04101, 0.05452, 0.07703], 0.1, 0.1061);
}

/// A step is here up to 900 times as long as friction needs across a cell, and far longer where the cells are thin.
#[test]
fn bubbles_rise_through_a_liquid_seventy_times_as_thick_as_fast_as_they_should() {
    let tar = Cloud { viscosity: 100.0, ..Cloud::glycerol() };
    tar.moves("bubbles in tar", [1.0, 2.0, 4.0], [0.03093, 0.03187, 0.03376], 0.05, 0.0017);
    let thin = Cloud { viscosity: 100.0, grade: [100.0, 200.0], ..Cloud::glycerol() };
    thin.moves("on thin cells", [1.0, 2.0, 4.0], [0.03003, 0.03092, 0.03270], 0.05, 0.0016);
    let slippery = Cloud { slippery: true, ..thin };
    slippery.moves("between slippery walls", [1.0, 2.0, 4.0], [0.03074, 0.03235, 0.03559], 0.05, 0.0028);
}

/// The friction in both liquids has to be brought to its end. (The cloud is 2 mm late all the way: it moves with the velocities of the
/// step before.)
#[test]
fn oil_rises_through_a_liquid_as_thick_as_fast_as_it_should() {
    let oil = Cloud { of: json!({"type": "material", "material": "Oil"}), share: 0.5, from: [0.02, 0.1], ..Cloud::glycerol() };
    oil.moves("oil in glycerol", [0.25, 0.5, 1.0], [0.06967, 0.08162, 0.09967], 0.22, 0.0930);
}

#[test]
fn sand_sinks_through_glycerol_as_fast_as_it_should() {
    let sand = Cloud { of: json!({"type": "particles", "name": "Sand", "density": 2650.0}), diameter: 0.001, share: 0.3, from: [0.1, 1.0], ..Cloud::glycerol() };
    sand.moves("sand in glycerol", [0.25, 0.5, 1.0], [0.13132, 0.10960, 0.07901], 0.12, 0.2087);
}

/// A still liquid with a few bubbles in it stays still under an outlet in cells ninety times as high as they are wide, with steps a thousand times
/// as long as friction takes across them: what little it moves by at the start dies out.
#[test]
fn noise_dies_out_under_an_outlet_in_narrow_cells() {
    let start = json!([{"region": {"type": "box", "min": [-1.0, -1.0, -1.0], "max": [1.0, 1.0, 1.0]}, "fraction": 0.05}]);
    let s: Setup = serde_json::from_value(json!({
        "materials": [{"name": "Liquid", "density": 1000.0, "viscosity": 1.0}],
        "physics": [{"name": "Liquid", "phases": {"type": "single", "material": "Liquid"}, "time": "transient", "turbulence": "laminar",
                     "gravity": [0.0, 0.0, 0.0], "initial": {"type": "uniform", "velocity": [0.0, 0.0, 0.0]},
                     "eulerian": {"phases": [{"name": "Cloud", "material": {"type": "bubbles", "gas": "air"}, "diameter": 0.004, "start": start}]}}],
        "regions": [{"name": "Box", "physics": "Liquid",
                     "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": [{"name": "Walls", "surfaces": ["left", "right"], "type": "wall", "slip": true},
                                    {"name": "Floor", "surfaces": ["floor"], "type": "wall"},
                                    {"name": "Surface", "surfaces": ["top"], "type": "outlet", "pressure": 0.0}]}]
    }))
    .unwrap();
    let mesh = BlockMesh::new_2d(120, 5, [0.0; 2], [0.012, 0.045], 0.01);
    let mesh = mesh.side(0, "left", PatchKind::Wall).side(1, "right", PatchKind::Wall).side(2, "floor", PatchKind::Wall).side(3, "top", PatchKind::Patch).build().unwrap();
    let mut run = eulerian_run(&s, "Box", mesh).unwrap().0;
    let s = &mut run.solver;
    for i in 0..2 {
        for c in 0..s.alpha.len() {
            s.uc[i].cells[c] = 1e-9 * ((7919 * c + 4729 * i) % 1009) as f64 / 1009.0 - 5e-10;
            s.ud[i].cells[c] = s.uc[i].cells[c];
        }
    }
    for _ in 0..24 {
        s.step(0.01).unwrap();
    }
    let fastest = (0..s.alpha.len()).map(|c| s.uc[0].cells[c].hypot(s.uc[1].cells[c])).fold(0.0, |a, b| if b <= a { a } else { b });
    println!("under an outlet: at most {fastest:.1e} m/s after 24 steps");
    assert!(fastest < 1e-10, "{fastest} m/s");
}
