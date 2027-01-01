// SPDX-License-Identifier: AGPL-3.0-or-later
//! Turbulent flow in a channel that turns about its span (validation case `fv-rotating-channel`): the friction on its two walls, against
//! the direct simulations of G. Brethouwer, "Statistics and structure of spanwise rotating turbulent channel flow at moderate Reynolds
//! numbers", J. Fluid Mech. 828 (2017), 424-458, <https://arxiv.org/pdf/1612.00254>.
//!
//! On the wall where the frame turns the way the shear does (the stable one) the turbulence dies away, on the other it grows. A model
//! with a scalar eddy viscosity cannot feel a turning frame: k-ω SST has to give both walls the friction of the channel at rest. The
//! curvature correction (SST-CC) is there to tell them apart.
//!
//! Half the channel's height is 1 m and the mean velocity in it 1 m/s. It is bent round the axis with a radius of 1000 m, so large that
//! the bend is nothing beside the turning. The absolute velocity, which the rotating zones solve for, is then the same in every slice,
//! and one slice of two cells between rotational periodic sides holds the flow.
//!
//! Tests that take more than a few seconds are `#[ignore]`d:
//! `cargo test --release -p fluidcraft-fv --test rotating_channel -- --ignored --nocapture`.

#[path = "common/blade.rs"]
#[allow(dead_code)]
mod blade;
#[path = "common/turned.rs"]
#[allow(dead_code)]
mod turned;

use blade::numbers;
use fluidcraft_case::rotation::Spin;
use fluidcraft_case::setup::Setup;
use fluidcraft_case::solver::{step_coupled, Solver};
use fluidcraft_fv::solver::FvSolver;
use fluidcraft_fv::sources::{MomentumSource, SourceContext};
use fluidcraft_mesh::PatchKind;
use serde_json::json;
use std::sync::{Arc, Mutex};
use turned::{stretch, wedge};

const RADIUS: f64 = 1000.0;
/// The Reynolds number of the mean velocity and half the height.
const RE: f64 = 20_000.0;

/// What the walls take up, as friction Reynolds numbers.
#[derive(Clone, Copy, Debug, Default)]
struct Walls {
    unstable: f64,
    stable: f64,
    /// The mean velocity in the channel, which the drive holds at 1 m/s.
    mean: f64,
}

impl Walls {
    /// The largest change from `before`, as a share.
    fn moved(&self, before: &Walls) -> f64 {
        [(self.unstable, before.unstable), (self.stable, before.stable)].iter().map(|(a, b)| (a / b - 1.0).abs()).fold(0.0, f64::max)
    }
}

/// The force round the axis that holds the mean velocity: what the walls take up, and more or less while the mean is off.
struct Drive {
    frame: Spin,
    force: f64,
    walls: Arc<Mutex<Walls>>,
}

/// The direction round the axis at `x`.
fn round(x: [f64; 3]) -> [f64; 3] {
    let r = x[0].hypot(x[1]);
    [-x[1] / r, x[0] / r, 0.0]
}

/// The velocity `u` at `x` along the channel, as seen from it.
fn along(frame: &Spin, x: [f64; 3], u: [f64; 3]) -> f64 {
    let (e, w) = (round(x), frame.velocity(x));
    (0..3).map(|i| (u[i] - w[i]) * e[i]).sum()
}

impl MomentumSource for Drive {
    fn name(&self) -> &str {
        "Drive"
    }

    fn prepare(&mut self, ctx: &SourceContext) {
        let m = &ctx.mesh.mesh;
        let (centres, volumes, owner) = (m.cell_centres(), m.cell_volumes(), m.owner());
        let speed = |c: usize| along(&self.frame, centres[c], [0, 1, 2].map(|i| ctx.u[i].cells[c]));
        let mean = (0..m.n_cells()).map(|c| speed(c) * volumes[c]).sum::<f64>() / m.volume();
        // the shear stress over the density on each wall, from the cells beside it, whose centres lie half a wall unit away
        let [stable, unstable] = ["inner", "outer"].map(|wall| {
            let faces = m.patch(wall).expect("the wall").faces();
            let n = faces.len() as f64;
            let shear = |f: usize| {
                let (x, c) = (m.face_centres()[f], centres[owner[f]]);
                speed(owner[f]) / RE / (x[0].hypot(x[1]) - c[0].hypot(c[1])).abs()
            };
            faces.map(shear).sum::<f64>() / n
        });
        self.force = 0.5 * (stable + unstable) + 0.05 * (1.0 - mean);
        let friction = |tau: f64| tau.max(0.0).sqrt() * RE;
        *self.walls.lock().unwrap() = Walls { unstable: friction(unstable), stable: friction(stable), mean };
    }

    fn add(&self, ctx: &SourceContext, i: usize, su: &mut [f64], _sp: &mut [f64]) {
        for (s, x) in su.iter_mut().zip(ctx.mesh.mesh.cell_centres()) {
            *s += self.force * round(*x)[i];
        }
    }
}

/// A turbulence model, with or without the curvature correction.
type Closure = (&'static str, bool);
const SST: Closure = ("k_omega_sst", false);
const SST_CC: Closure = ("k_omega_sst", true);

/// Runs the channel at the rotation number `ro` = 2 Ω h / U with `across` cells from wall to wall, until the friction on the walls moves
/// by less than 0.1 % in 500 iterations, `most` at the longest. Gives the walls and the slope of the velocity in the middle.
fn run(ro: f64, (model, corrected): Closure, across: usize, most: usize) -> (Walls, f64) {
    // the first cells are one wall unit high where the friction is highest
    let first = 1.0 / 1200.0;
    let radii = stretch(RADIUS - 1.0, RADIUS + 1.0, across, first, first);
    let (cells, length) = (2, 0.1);
    let angle = cells as f64 * length / RADIUS;
    let names = [("inner", PatchKind::Wall), ("outer", PatchKind::Wall), ("sides", PatchKind::Empty)];
    let mesh = wedge(&radii, &[0.0, length], cells, angle, |_, _| false, &names, |radius, _, along_r| if along_r { usize::from(radius > RADIUS) } else { 2 });

    let axis = [0.0, 0.0, 1.0];
    let frame = Spin { origin: [0.0; 3], axis, omega: 0.5 * ro };
    let wall = |name: &str| json!({"name": name, "surfaces": [name], "type": "wall", "motion": {"type": "with_zone", "zone": "Frame"}});
    let setup: Setup = serde_json::from_value(json!({
        "materials": [{"name": "Fluid", "density": 1.0, "viscosity": 1.0 / RE}],
        "physics": [{"name": "Flow", "phases": {"type": "single", "material": "Fluid"}, "time": "steady", "gravity": null,
            "turbulence": model, "curvature_correction": corrected.then(|| json!({})),
            "initial": {"type": "uniform", "velocity": [0.0, 0.0, 0.0]}, "initial_turbulence": {"intensity": 0.05, "viscosity_ratio": 20.0}}],
        "regions": [{"name": "Channel", "physics": "Flow",
            "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
            "boundaries": [wall("inner"), wall("outer")],
            "periodic": [{"name": "Slice", "side_a": ["side_a"], "side_b": ["side_b"], "transform": {"type": "rotation", "axis": axis, "angle": angle.to_degrees()}}],
            "zones": [{"name": "Frame", "model": {"type": "rotating", "rpm": frame.omega * 30.0 / std::f64::consts::PI},
                "shape": {"type": "cylinder", "centre": [0.0, 0.0, 0.0], "axis": axis, "radius": 2.0 * RADIUS, "length": 1.0}}]}]
    }))
    .expect("the case");
    let mut solver = FvSolver::new(&setup, "Channel", mesh).unwrap_or_else(|e| panic!("{}", e.message));
    // it starts with a turbulent channel's profile
    solver.flow.set_velocity(|x| {
        let (e, w) = (round(x), frame.velocity(x));
        let u = 8.0 / 7.0 * (1.0 - (x[0].hypot(x[1]) - RADIUS).abs()).max(0.0).powf(1.0 / 7.0);
        [0, 1, 2].map(|i| w[i] + u * e[i])
    });
    solver.set_numerics(&serde_json::from_value(json!({"momentum_relaxation": 0.9, "turbulence_relaxation": 0.8})).unwrap());
    let walls = Arc::new(Mutex::new(Walls::default()));
    solver.flow.add_momentum_source(Box::new(Drive { frame, force: 0.0, walls: walls.clone() }));

    let (mut before, mut iterations) = (Walls::default(), 0);
    while iterations < most {
        for _ in 0..500 {
            iterations += 1;
            step_coupled(&mut solver, &mut [], 1.0, 1, 0.0).unwrap_or_else(|e| panic!("iteration {iterations}: {}", e.message));
        }
        let now = *walls.lock().unwrap();
        let still = now.moved(&before) < 1e-3 && (now.mean - 1.0).abs() < 2e-3;
        before = now;
        if still {
            break;
        }
    }

    // a straight line through the middle fifth
    let m = &solver.flow.m.mesh;
    let middle: Vec<[f64; 2]> = (0..m.n_cells())
        .map(|c| (m.cell_centres()[c], [0, 1, 2].map(|i| solver.flow.u[i].cells[c])))
        .map(|(x, u)| [x[0].hypot(x[1]) - RADIUS, along(&frame, x, u)])
        .filter(|p| p[0].abs() < 0.2)
        .collect();
    let mean = |i: usize| middle.iter().map(|p| p[i]).sum::<f64>() / middle.len() as f64;
    let (y, u) = (mean(0), mean(1));
    let slope = middle.iter().map(|p| (p[0] - y) * (p[1] - u)).sum::<f64>() / middle.iter().map(|p| (p[0] - y).powi(2)).sum::<f64>();
    let name = format!("{model}{}", if corrected { " with the curvature correction" } else { "" });
    let Walls { unstable, stable, mean } = before;
    println!("2Ωh/U {ro:<4} {across:3} cells across, {name}: friction Re {unstable:.0} and {stable:.0}, slope {slope:+.3}; mean {mean:.4}, {iterations} iterations");
    (before, slope)
}

/// The friction Reynolds numbers of the direct simulations at the rotation number `ro`: the unstable and the stable wall.
fn simulated(ro: f64) -> [f64; 2] {
    let table = numbers::<3>(include_str!("../../validation/fv-rotating-channel/friction.csv"));
    let row = table.iter().find(|r| r[0] == ro).expect("a simulated rotation number");
    [row[1], row[2]]
}

/// Runs the channel and gives how far the friction velocities of the unstable and the stable wall are from the simulated ones, in per cent.
fn compared(ro: f64, closure: Closure, across: usize, most: usize) -> [f64; 2] {
    let (walls, _) = run(ro, closure, across, most);
    let want = simulated(ro);
    let off = [100.0 * (walls.unstable / want[0] - 1.0), 100.0 * (walls.stable / want[1] - 1.0)];
    println!("    direct simulation {:.0} and {:.0}: {:+.1} and {:+.1} % off", want[0], want[1], off[0], off[1]);
    off
}

/// No wall may be further off than `limit` per cent.
fn within(ro: f64, off: [f64; 2], limit: f64) {
    assert!(off.iter().all(|o| o.abs() < limit), "2Ωh/U {ro}: the friction is {:+.1} and {:+.1} % off, more than {limit} %", off[0], off[1]);
}

/// The turbulent stress is the whole of ν_t (∇u + (∇u)ᵀ): with the first half alone the fluid's own turning would count as shear, and
/// the two walls got 940 and 1119 here.
#[test]
fn a_scalar_eddy_viscosity_does_not_feel_the_turning_frame() {
    let [(rest, _), (turning, slope)] = [0.0, 0.45].map(|ro| run(ro, SST, 100, 6000));
    assert!(turning.moved(&rest) < 0.005, "at rest {rest:.1?}, turning {turning:.1?}");
    assert!(slope.abs() < 0.005, "the velocity in the middle has the slope {slope:.4}");
}

#[test]
fn the_curvature_correction_tells_the_two_walls_apart() {
    let ro = 0.45;
    within(ro, compared(ro, SST_CC, 100, 6000), 8.0);
}

/// Over the rates of the simulations. At the two highest the stable wall is nearly laminar.
#[test]
#[ignore = "minutes: six rotation numbers on 200 cells across (standard tier)"]
fn the_friction_over_the_rotation_numbers() {
    for (ro, limit) in [(0.0, 3.0), (0.15, 8.0), (0.45, 8.0), (0.65, 8.0), (0.9, 15.0), (1.2, 20.0)] {
        within(ro, compared(ro, SST_CC, 200, 12_000), limit);
    }
}

/// In the middle of a turning channel the fluid's absolute vorticity is nearly zero: the velocity has the slope 2Ω.
#[test]
#[ignore = "a minute: three grids (standard tier)"]
fn the_friction_does_not_hang_on_the_grid() {
    let ro = 0.45;
    let [_, (medium, _), (fine, slope)] = [50, 100, 200].map(|across| run(ro, SST_CC, across, 12_000));
    assert!(fine.moved(&medium) < 0.01, "100 cells across {medium:.1?}, 200 cells {fine:.1?}");
    assert!((slope / ro + 1.0).abs() < 0.03, "the slope in the middle is {slope:.4}");
}

/// What the other models make of a turning frame, for the table in the case's README.
#[test]
#[ignore = "minutes: three models at three rotation numbers (full tier)"]
fn other_models_in_the_turning_channel() {
    for closure in [("spalart_allmaras", false), ("spalart_allmaras", true), ("k_omega_earsm", false)] {
        for ro in [0.0, 0.15, 0.45] {
            compared(ro, closure, 100, 12_000);
        }
    }
}
