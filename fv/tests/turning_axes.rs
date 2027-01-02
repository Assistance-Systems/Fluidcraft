// SPDX-License-Identifier: AGPL-3.0-or-later
//! The axes of a case are a choice that the flow knows nothing of: a mesh and its flow, turned together, give the same flow, turned.
//!
//! Up to 0.14.0 that held for laminar flow alone. In turbulent flow the momentum goes from cell to cell with a scheme that weighs the
//! slope of the upwind cell against the change to the next one, and it did so for each component of the velocity by itself. Where a stream
//! turns, the component along it is at its largest, and there the scheme fell back to upwind. So a stream that turns lost momentum at
//! every face, a share of 1 − cos θ of it where the velocities of the two cells are θ apart, and more in some directions than in others.
//! Now one share holds for the whole velocity ([`fluidcraft_fv::ops::velocity_shares`]).

use fluidcraft_case::setup::Setup;
use fluidcraft_case::solver::{step_coupled, ReportQuantity, ReportSpec, Solver};
use fluidcraft_fv::ops::Convection;
use fluidcraft_fv::solver::FvSolver;
use fluidcraft_mesh::block::hex_faces;
use fluidcraft_mesh::build::{build, PatchSpec};
use fluidcraft_mesh::{PatchKind, PolyMesh};
use serde_json::{json, Value};
use std::f64::consts::PI;

#[path = "common/turned.rs"]
#[allow(dead_code)]
mod turned;

type V3 = [f64; 3];

/// `v` turned through `angle` about the unit vector `axis`.
fn turn(v: V3, axis: V3, angle: f64) -> V3 {
    let (s, c) = angle.sin_cos();
    let along = (0..3).map(|i| axis[i] * v[i]).sum::<f64>();
    let across = |i: usize| axis[(i + 1) % 3] * v[(i + 2) % 3] - axis[(i + 2) % 3] * v[(i + 1) % 3];
    [0, 1, 2].map(|i| c * v[i] + s * across(i) + (1.0 - c) * along * axis[i])
}

const Z: V3 = [0.0, 0.0, 1.0];

/// One layer of `nt` cells round and one row for each step of the radii `r`. The patches: the inner circle, the first and the other
/// half of the outer one, and the two ends.
fn ring(r: &[f64], nt: usize, names: [(&str, PatchKind); 4]) -> PolyMesh {
    let nr = r.len() - 1;
    let id = |i: usize, j: usize, k: usize| i + (nr + 1) * (j % nt + nt * k);
    let mut points = vec![];
    for z in [0.0, 0.3] {
        for t in (0..nt).map(|j| 2.0 * PI * j as f64 / nt as f64) {
            points.extend(r.iter().map(|r| [r * t.cos(), r * t.sin(), z]));
        }
    }
    let corners = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)];
    let cells: Vec<_> = (0..nt * nr).map(|c| hex_faces(&corners.map(|(a, b, k)| id(c % nr + a, c / nr + b, k)))).collect();
    build(points, &cells, &names.map(|(name, kind)| PatchSpec::new(name, kind)), |face, p| {
        let all = |on: usize| face.iter().all(|p| p % (nr + 1) == on);
        match (all(0), all(nr)) {
            (true, _) => 0,
            (_, true) if p.iter().map(|q| q[0]).sum::<f64>() < 0.0 => 1,
            (_, true) => 2,
            _ => 3,
        }
    })
    .unwrap()
}

/// The solver on `mesh` with all that has a direction turned through `angle` about `axis`: the mesh here, the rest as `boundaries` says.
fn solver(mut mesh: PolyMesh, (axis, angle): (V3, f64), physics: Value, boundaries: Value, periodic: Value, viscosity: f64) -> FvSolver {
    mesh.set_points(mesh.points().iter().map(|p| turn(*p, axis, angle)).collect());
    let mut flow = json!({"name": "Flow", "phases": {"type": "single", "material": "Air"}, "gravity": null});
    flow.as_object_mut().unwrap().extend(physics.as_object().unwrap().clone());
    let mut setup: Setup = serde_json::from_value(json!({
        "materials": [{"name": "Air", "density": 1.0, "viscosity": viscosity}],
        "physics": [flow],
        "regions": [{"name": "Room", "physics": "Flow", "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": boundaries, "periodic": periodic}]
    }))
    .unwrap();
    setup.resolve();
    FvSolver::new(&setup, "Room", mesh).unwrap_or_else(|e| panic!("{}", e.message))
}

fn patch(name: &str, kind: Value) -> Value {
    let mut p = kind;
    p["name"] = json!(name);
    p["surfaces"] = json!([name]);
    p
}

/// A wall that turns about the z axis with one radian a second.
fn turning_wall() -> Value {
    json!({"type": "wall", "motion": {"type": "rotating", "rpm": 30.0 / PI, "origin": [0.0, 0.0, 0.0], "axis": Z}})
}

/// The largest difference between the velocities of `a` and those of `b`, whose axes are turned.
fn apart(a: &FvSolver, b: &FvSolver, (axis, angle): (V3, f64)) -> f64 {
    let at = |s: &FvSolver, c: usize| [0, 1, 2].map(|i| s.flow.u[i].cells[c]);
    (0..a.flow.u[0].cells.len())
        .map(|c| {
            let (u, v) = (at(a, c), turn(at(b, c), axis, -angle));
            (0..3).map(|i| (u[i] - v[i]).powi(2)).sum::<f64>().sqrt()
        })
        .fold(0.0, f64::max)
}

/// A stream past a cylinder that turns, in time, with the axes as they are and turned through 30 degrees. With a share for each component of the velocity
/// the two flows were 9 % of the stream's speed apart with k-ω SST.
#[test]
fn a_stream_past_a_cylinder_is_the_same_whichever_way_the_axes_point() {
    let r: Vec<f64> = (0..=24).map(|i| 20f64.powf((i as f64 / 24.0).powf(1.4))).collect();
    let names = [("cylinder", PatchKind::Wall), ("in", PatchKind::Patch), ("out", PatchKind::Patch), ("ends", PatchKind::Symmetry)];
    for (model, curved, limit) in
        [("k_omega_sst", true, 2e-5), ("spalart_allmaras", false, 2e-5), ("realizable_k_epsilon", false, 2e-5), ("k_omega_sst_sas", false, 2e-5), ("ssg_lrr_rsm", false, 2e-4)]
    {
        let run = |angle: f64| {
            let stream = turn([1.0, 0.0, 0.0], Z, angle);
            let physics = json!({"time": "transient", "turbulence": model, "curvature_correction": if curved { json!({}) } else { json!(null) },
                "initial": {"type": "uniform", "velocity": stream}});
            let boundaries = json!([
                patch("cylinder", turning_wall()),
                patch("in", json!({"type": "inlet", "speed": 1.0, "direction": stream})),
                patch("out", json!({"type": "outlet", "pressure": 0.0})),
                patch("ends", json!({"type": "symmetry"}))
            ]);
            let mut s = solver(ring(&r, 48, names), (Z, angle), physics, boundaries, json!([]), 1e-5);
            for _ in 0..8 {
                step_coupled(&mut s, &mut [], 0.05, 3, 0.0).unwrap();
            }
            s
        };
        let off = apart(&run(0.0), &run(PI / 6.0), (Z, PI / 6.0));
        println!("{model}: the velocities are {off:.1e} apart");
        assert!(off < limit, "{model}: the velocities are {off:.1e} of the stream's speed apart");
    }
}

/// Air in a closed box whose lid drags it round, in boxes that stand askew and in tetrahedra, with all three axes turned. On tetrahedra the slopes that the
/// scheme weighs were held back first, for each component of the velocity by itself.
#[test]
fn air_in_a_box_is_the_same_with_all_three_axes_turned() {
    let n = 8;
    let id = |i: usize, j: usize, k: usize| i + (n + 1) * (j + (n + 1) * k);
    let mut points = vec![];
    for k in 0..=n {
        for j in 0..=n {
            points.extend((0..=n).map(|i| {
                let [x, y, z] = [i, j, k].map(|i| i as f64 / n as f64);
                let bend = 0.05 * (PI * x).sin() * (PI * y).sin() * (PI * z).sin();
                [x + bend, y - bend, z + 2.0 * bend]
            }));
        }
    }
    let corners = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)];
    let box_of = |c: usize| corners.map(|(a, b, k)| id(c % n + a, c / n % n + b, c / (n * n) + k));
    let boxes: Vec<_> = (0..n * n * n).map(|c| hex_faces(&box_of(c))).collect();
    // six round the diagonal of each box
    let six = |p: [usize; 8]| [1, 2, 3, 7, 4, 5, 1].windows(2).map(|w| [p[0], p[w[0]], p[w[1]], p[6]]).collect::<Vec<_>>();
    let sides = |[a, b, c, d]: [usize; 4]| vec![vec![a, b, c], vec![a, c, d], vec![a, d, b], vec![b, d, c]];
    let tetrahedra: Vec<_> = (0..n * n * n).flat_map(|c| six(box_of(c))).map(sides).collect();
    let axes = ([1.0f64, 2.0, 3.0].map(|x| x / 14f64.sqrt()), 0.7);
    for (shape, cells) in [("boxes", boxes), ("tetrahedra", tetrahedra)] {
        let specs = [PatchSpec::new("lid", PatchKind::Wall), PatchSpec::new("walls", PatchKind::Wall)];
        let mesh = build(points.clone(), &cells, &specs, |_, p| usize::from(p.iter().any(|q| q[2] < 1.0 - 1e-9))).unwrap();
        let run = |(axis, angle): (V3, f64)| {
            let lid = turn([0.8, 0.6, 0.0], axis, angle);
            let boundaries = json!([patch("lid", json!({"type": "wall", "motion": {"type": "slides", "velocity": lid}})), patch("walls", json!({"type": "wall"}))]);
            let mut s = solver(
                mesh.clone(),
                (axis, angle),
                json!({"time": "transient", "turbulence": "k_omega_sst", "initial": {"type": "uniform", "velocity": [0.0, 0.0, 0.0]}}),
                boundaries,
                json!([]),
                1e-4,
            );
            for _ in 0..20 {
                step_coupled(&mut s, &mut [], 0.1, 3, 0.0).unwrap();
            }
            s
        };
        let off = apart(&run((axes.0, 0.0)), &run(axes), axes);
        println!("{shape}: the velocities are {off:.1e} apart");
        assert!(off < 1e-5, "{shape}: the velocities are {off:.1e} of the lid's speed apart");
    }
}

/// Oil in circles between a shaft that turns and its casing, Re = 100 by the gap, with the scheme that turbulent flow has, on 48 cells round: the torque on the
/// shaft and that on the casing are both that of the exact solution, and the same however the cells lie to the axes. (With a share for each component of the
/// velocity they were 1.7 and 2.6 % off.)
#[test]
fn oil_that_turns_between_a_shaft_and_its_casing_keeps_its_momentum() {
    let names = [("shaft", PatchKind::Wall), ("casing", PatchKind::Wall), ("casing_too", PatchKind::Wall), ("ends", PatchKind::Empty)];
    let r: Vec<f64> = (0..=16).map(|i| 1.0 + i as f64 / 16.0).collect();
    let exact = 4.0 * PI / 100.0 * 4.0 / 3.0 * 0.3;
    let nt = 48;
    let run = |angle: f64| {
        let speed = "(4/3 / ((x / 1 m)^2 + (y / 1 m)^2) - 1/3)";
        let physics = json!({"time": "transient", "turbulence": "laminar",
            "initial": {"type": "field", "velocity": [format!("-{speed} * (y / 1 m)"), format!("{speed} * (x / 1 m)"), "0"]}});
        let boundaries = json!([
            patch("shaft", turning_wall()),
            patch("casing", json!({"type": "wall"})),
            patch("casing_too", json!({"type": "wall"})),
            patch("ends", json!({"type": "symmetry"}))
        ]);
        let mut s = solver(ring(&r, nt, names), (Z, angle), physics, boundaries, json!([]), 0.01);
        s.flow.settings.convection = Convection::LimitedLinear;
        for _ in 0..200 {
            step_coupled(&mut s, &mut [], 0.5, 4, 0.0).unwrap();
        }
        let of = |body: &str| ReportSpec { id: body.into(), quantity: ReportQuantity::Moment { body: Some(body.into()), axis: Z, origin: [0.0; 3] } };
        let t = s.sample(&[of("shaft"), of("casing"), of("casing_too")]);
        [-t[0].value / exact, (t[1].value + t[2].value) / exact]
    };
    let (a, b) = (run(0.0), run(PI / 2.0 / nt as f64));
    println!("shaft {:+.2} % and {:+.2} %, casing {:+.2} % and {:+.2} % off", 100.0 * (a[0] - 1.0), 100.0 * (b[0] - 1.0), 100.0 * (a[1] - 1.0), 100.0 * (b[1] - 1.0));
    for i in 0..2 {
        assert!((a[i] - 1.0).abs() < 0.01 && (b[i] - 1.0).abs() < 0.01, "the torques are {a:?} and {b:?} of the exact one");
        assert!((a[i] - b[i]).abs() < 1e-3, "the torques are {a:?} and {b:?} of the exact one");
    }
}

/// A slice of the still air round a cylinder that has begun to turn: the friction on it does not hang on where the slice is cut. (With a share for each
/// component of the velocity it was 3 % more in a slice along the axes than in one at 45 degrees to them.)
#[test]
fn a_slice_of_the_air_round_a_cylinder_is_the_same_wherever_it_is_cut() {
    let mut r = vec![1.0];
    while r[r.len() - 1] < 20.0 {
        r.push(r[r.len() - 1] + 1e-3 * 1.25f64.powi(r.len() as i32 - 1));
    }
    let slice = 9.0 * PI / 180.0;
    let names = [("cylinder", PatchKind::Wall), ("room", PatchKind::Wall), ("ends", PatchKind::Symmetry)];
    let run = |angle: f64| {
        let mesh = turned::wedge(&r, &[0.0, 0.1], 2, slice, |_, _| false, &names, |radius, _, along| if !along { 2 } else { usize::from(radius > 5.0) });
        let still = "0.001 / ((x / 1 m)^2 + (y / 1 m)^2)";
        let physics = json!({"time": "transient", "turbulence": "k_omega_sst", "curvature_correction": {},
            "initial": {"type": "field", "velocity": [format!("-{still} * (y / 1 m)"), format!("{still} * (x / 1 m)"), "0"]},
            "initial_turbulence": {"intensity": 0.05, "viscosity_ratio": 10.0}});
        let boundaries = json!([patch("cylinder", turning_wall()), patch("room", json!({"type": "wall"})), patch("ends", json!({"type": "symmetry"}))]);
        let pair = json!([{"name": "Cut", "side_a": ["side_a"], "side_b": ["side_b"], "transform": {"type": "rotation", "axis": Z}}]);
        let mut s = solver(mesh, (Z, angle), physics, boundaries, pair, 1e-5);
        for _ in 0..100 {
            step_coupled(&mut s, &mut [], 2.0, 3, 0.0).unwrap();
        }
        let t = s.sample(&[ReportSpec { id: "friction".into(), quantity: ReportQuantity::Moment { body: Some("cylinder".into()), axis: Z, origin: [0.0; 3] } }]);
        -t[0].value / (0.5 * slice * 0.1)
    };
    let (a, b) = (run(0.0), run(0.25 * PI));
    println!("friction coefficient {a:.6} from 0 degrees and {b:.6} from 45");
    assert!((a / b - 1.0).abs() < 1e-3, "the friction is {a} from 0 degrees and {b} from 45");
}
