// SPDX-License-Identifier: AGPL-3.0-or-later
//! A propeller in still air (a drone in hover): thrust, torque and power of a blade given as a
//! table, for checking against measured propellers and for improving a blade.
//!
//! `cargo run --release -p fluidcraft-fv --example propeller -- case.json [start.ckpt]`
//!
//! The case is `{"blade": {...}, "mesh": {...}, "rpm": 5000, "iterations": 800, "save": "run",
//! "export": "run.vtu"}`; with `"stl": "blades.stl"` it only writes the blades' surface
//! (see [`mesh::Blade`] and [`mesh::Fineness`]). One blade's sector is solved, joined to itself
//! by a rotational periodic pair, in a frame that turns with the blade. `start` is the `.ckpt`
//! another run saved on a mesh of the same fineness. The last line is the result as JSON:
//! C_T = T/(ρn²D⁴), C_P = P/(ρn³D⁵) and the figure of merit, the power an ideal rotor of the same
//! size needs for that thrust over the power it takes (C_T^1.5 √(2/π) / C_P).
//!
//! `baseline.json` is the DA4002 9x4.76 of the UIUC propeller database (Deters, Ananda and Selig,
//! AIAA 2014-2151; its measured chord and twist), `best.json` the best of 25 shapes at the same
//! diameter and thrust. On 217,000 cells the baseline's C_T is 4.8 % and its C_P 2.2 % below the
//! wind tunnel's; `best.json` gives 10.5 % more thrust per watt (11.9 % on 617,000 cells).
//! The search was over pitch, twist, chord, taper, camber and thickness; the best shape sits on the
//! limits set for chord, taper and thickness, and its strength is not checked.
//! The wake settles slowly: compare blades from the same start and after the same iterations.
mod mesh;

use fluidcraft_case::checkpoint::{Checkpointable, Reader, Writer};
use fluidcraft_case::setup::Setup;
use fluidcraft_case::solver::{step_coupled, ReportQuantity, ReportSpec, Solver};
use fluidcraft_fv::solver::FvSolver;
use fluidcraft_mesh::vtk::{write_vtu, CellField};
use serde_json::{json, Value};
use std::f64::consts::PI;

const RHO: f64 = 1.225;
const MU: f64 = 1.81e-5;

fn setup(case: &Value, b: &mesh::Blade, rpm: f64) -> Setup {
    let r = b.radius;
    let turns = json!({"type": "with_zone", "zone": "Rotor"});
    // a lid above and air coming in from the sides: with an open top and a bottom that lets air
    // back in, the still air far away starts to stream past the rotor and shifts its thrust
    let s = json!({
        "materials": [{"name": "Air", "density": RHO, "viscosity": MU}],
        "physics": [{"name": "Flow", "phases": {"type": "single", "material": "Air"}, "time": "steady",
                     "turbulence": case["turbulence"].as_str().unwrap_or("k_omega_sst"), "gravity": null,
                     "initial": {"type": "uniform", "velocity": [0.0, 0.0, -0.5]}}],
        "regions": [{"name": "Air", "physics": "Flow",
                     "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": [
                        {"name": "blade", "surfaces": ["blade"], "type": "wall", "motion": turns},
                        {"name": "hub", "surfaces": ["hub"], "type": "wall", "motion": turns},
                        {"name": "top", "surfaces": ["top"], "type": "wall", "slip": true},
                        {"name": "outer", "surfaces": ["outer"], "type": "total_pressure_inlet", "total_pressure": 0.0},
                        {"name": "bottom", "surfaces": ["bottom"], "type": "outlet", "pressure": 0.0, "backflow": "prevent"}],
                     "periodic": [{"name": "Pitch", "side_a": ["side_a"], "side_b": ["side_b"],
                                   "transform": {"type": "rotation", "axis": [0.0, 0.0, 1.0], "angle": 360.0 / b.blades as f64}}],
                     "zones": [{"name": "Rotor", "shape": {"type": "cylinder", "centre": [0.0, 0.0, 0.0], "axis": [0.0, 0.0, 1.0],
                                                           "radius": 6.0 * r, "length": 20.0 * r},
                                "model": {"type": "rotating", "rpm": rpm}}]}]
    });
    serde_json::from_value(s).expect("the case")
}

/// Start from the flow round another blade on a mesh of the same cells. The blade's own velocity
/// belongs to its shape, so it stays, and the face fluxes are made again from the velocities.
fn start(s: &mut FvSolver, path: &str) {
    let (blade, inner) = (
        s.flow.m.mesh.patches()[0].faces(),
        s.flow.m.mesh.n_internal_faces(),
    );
    let own: Vec<Vec<f64>> = s
        .flow
        .u
        .iter()
        .map(|u| blade.clone().map(|f| u.boundary[f - inner]).collect())
        .collect();
    let mut r = Reader::new(std::fs::read(path).expect("the start file")).expect("a checkpoint");
    s.load(&mut r)
        .expect("a run on a mesh of the same fineness");
    for (u, own) in s.flow.u.iter_mut().zip(own) {
        blade
            .clone()
            .zip(own)
            .for_each(|(f, v)| u.boundary[f - inner] = v);
    }
    s.flow.flux_from_velocity();
}

/// The blades' surface (open at the hub) as ASCII STL, in mm.
fn write_stl(path: &str, m: &fluidcraft_mesh::PolyMesh, blades: usize) -> std::io::Result<()> {
    let mut o = String::from("solid propeller\n");
    for k in 0..blades {
        let (s, c) = (2.0 * PI * k as f64 / blades as f64).sin_cos();
        for f in m.patches()[0].faces() {
            let p: Vec<[f64; 3]> = m
                .face(f)
                .iter()
                .map(|&i| m.points()[i])
                .map(|p| [c * p[0] - s * p[1], s * p[0] + c * p[1], p[2]].map(|x| 1000.0 * x))
                .collect();
            for i in 1..p.len() - 1 {
                // the mesh's faces point into the blade
                o += "facet normal 0 0 0\nouter loop\n";
                [p[0], p[i + 1], p[i]]
                    .iter()
                    .for_each(|q| o += &format!("vertex {:.6} {:.6} {:.6}\n", q[0], q[1], q[2]));
                o += "endloop\nendfacet\n";
            }
        }
    }
    std::fs::write(path, o + "endsolid propeller\n")
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let case: Value =
        serde_json::from_str(&std::fs::read_to_string(&args[0]).expect("the case file"))
            .expect("JSON");
    let b: mesh::Blade = serde_json::from_value(case["blade"].clone()).expect("blade");
    let f_mesh: mesh::Fineness = serde_json::from_value(case["mesh"].clone()).expect("mesh");
    let rpm = case["rpm"].as_f64().expect("rpm");
    let m = mesh::sector(&b, &f_mesh);
    let cells = m.n_cells();
    if let Some(p) = case["stl"].as_str() {
        write_stl(p, &m, b.blades).expect("writing the blades");
        return;
    }
    assert!(
        m.cell_volumes().iter().all(|&v| v > 0.0),
        "the mesh has folded cells"
    );
    let mut s = FvSolver::new(&setup(&case, &b, rpm), "Air", m)
        .unwrap_or_else(|e| panic!("{}: {:?}", e.message, e.hint));
    s.warnings().iter().for_each(|w| eprintln!("warning: {w}"));
    if let Some(n) = case.get("numerics") {
        s.set_numerics(&serde_json::from_value(n.clone()).expect("numerics"));
    }
    if let Some(p) = args.get(1) {
        start(&mut s, p);
    }
    let n = rpm / 60.0;
    let d = 2.0 * b.radius;
    let reports = [
        ReportSpec {
            id: "T".into(),
            quantity: ReportQuantity::Force {
                body: Some("blade".into()),
                direction: [0.0, 0.0, 1.0],
            },
        },
        ReportSpec {
            id: "Q".into(),
            quantity: ReportQuantity::Moment {
                body: Some("blade".into()),
                axis: [0.0, 0.0, 1.0],
                origin: [0.0; 3],
            },
        },
    ];
    let most = case["iterations"].as_u64().unwrap_or(800) as usize;
    let window = case["average"].as_u64().unwrap_or(100) as usize;
    let least = case["least"].as_u64().unwrap_or(300) as usize;
    let clock = std::time::Instant::now();
    let mut past: Vec<[f64; 2]> = vec![];
    let mut mean = [0.0; 2];
    for it in 1..=most {
        step_coupled(&mut s, &mut [], 1.0, 1, 0.0)
            .unwrap_or_else(|e| panic!("iteration {it}: {}", e.message));
        let v = s.sample(&reports);
        let (t, q) = (v[0].value * b.blades as f64, -v[1].value * b.blades as f64);
        past.push([
            t / (RHO * n * n * d.powi(4)),
            2.0 * PI * q / (RHO * n * n * d.powi(5)),
        ]);
        // the mean of the last iterations, and how far it moved from the ones before (the wake of
        // a rotor in still air wanders slowly, so the mean needs a long stretch)
        let win = window.min(it);
        let avg = |a: usize, b: usize| {
            [0, 1].map(|c| past[a..b].iter().map(|p| p[c]).sum::<f64>() / (b - a) as f64)
        };
        mean = avg(it - win, it);
        if it % 50 == 0 {
            let now = past[it - 1];
            eprintln!(
                "{it} CT {:.5} CP {:.5} mean {:.5} {:.5} ({:.2} s/it)",
                now[0],
                now[1],
                mean[0],
                mean[1],
                clock.elapsed().as_secs_f64() / it as f64
            );
            if it >= least.max(2 * window) {
                let before = avg(it - 2 * window, it - window);
                if (0..2).all(|c| (mean[c] / before[c] - 1.0).abs() < 1e-3) {
                    break;
                }
            }
        }
    }
    let fm = mean[0].max(0.0).powf(1.5) * (2.0 / PI).sqrt() / mean[1];
    let thrust = mean[0] * RHO * n * n * d.powi(4);
    let power = mean[1] * RHO * n.powi(3) * d.powi(5);
    if let Some(p) = case["save"].as_str() {
        let mut w = Writer::new();
        s.save(&mut w);
        std::fs::write(format!("{p}.ckpt"), w.finish()).expect("saving the run");
    }
    if let Some(p) = case["export"].as_str() {
        let f = &s.flow;
        let u: Vec<[f64; 3]> = (0..cells)
            .map(|c| [0, 1, 2].map(|a| f.u[a].cells[c]))
            .collect();
        let pressure: Vec<f64> = f.p.cells.iter().map(|p| p * RHO).collect();
        let fields = [
            CellField::Vector("Velocity", &u),
            CellField::Scalar("Pressure", &pressure),
        ];
        write_vtu(std::path::Path::new(p), &mesh::sector(&b, &f_mesh), &fields)
            .expect("writing the fields");
    }
    println!(
        "{}",
        json!({"ct": mean[0], "cp": mean[1], "fm": fm, "thrust": thrust, "power": power, "rpm": rpm, "cells": cells, "iterations": past.len(), "seconds": clock.elapsed().as_secs_f64()})
    );
}
