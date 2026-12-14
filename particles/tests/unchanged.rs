// SPDX-License-Identifier: AGPL-3.0-or-later
//! Runs that use none of erosion, breakup or evaporation give exactly what they gave before
//! those models came: the numbers below were taken from the tracking before the models were
//! added (commit e49d493), and must stay bit for bit. They are compared where the maths library
//! gives the reference machine's bits, and elsewhere the runs are checked to repeat (see
//! `fv/tests/golden/mod.rs`).
//! `cargo test -p fluidcraft-particles --test unchanged`.

#[path = "../../fv/tests/golden/mod.rs"]
mod golden;

use fluidcraft_case::particles::{Coupling, Injector, InjectorShape, ParticleBc, ParticleModel, SizeDistribution};
use fluidcraft_mesh::block::{BlockMesh, CellShape};
use fluidcraft_particles::{CarrierFlow, Cloud, CloudSetup, Fluid, PatchRule};
use std::sync::Arc;

/// A spray into a turbulent box flow with rebounding walls, a sticky floor and an outlet, two-way
/// coupled, steady and transient: a checksum of the tracks, fates and coupling source.
fn checksums() -> (u64, u64) {
    let mesh = Arc::new(BlockMesh::new([4, 3, 3], [0.0; 3], [0.4, 0.3, 0.3]).shape(CellShape::Tet).distort(0.15).build().unwrap());
    let air = Fluid { density: 1.2, viscosity: 1.8e-5 };
    let u: Vec<[f64; 3]> = mesh.cell_centres().iter().map(|c| [2.0 + c[1], 0.3 * c[2], -0.1]).collect();
    let n = mesh.n_cells();
    let flow = CarrierFlow::new(&mesh, u, &vec![false; mesh.patches().len()], air, [0.0, 0.0, -9.81]).with_turbulence(vec![0.05; n], vec![0.2; n]);
    let model = ParticleModel { coupling: Coupling::TwoWay, saffman_lift: true, ..ParticleModel::default() };
    let inj = Injector {
        shape: InjectorShape::Cone { position: [0.05, 0.15, 0.15], direction: [1.0, 0.2, 0.1], half_angle: 0.3, speed: 4.0, radius: 0.01 },
        diameter: SizeDistribution::RosinRammler { size: 60e-6, spread: 3.0, min: 0.0, max: 0.0 },
        parcels: 60,
        mass_flow: 0.01,
        ..Injector::point("Spray", [0.0; 3], 1e-4, 1500.0)
    };
    let patches = mesh
        .patches()
        .iter()
        .map(|p| {
            let bc = match p.name.as_str() {
                "xmax" => ParticleBc::Escape,
                "zmin" => ParticleBc::Stick,
                _ => ParticleBc::Rebound { normal: 0.8, tangential: 0.9 },
            };
            Some(PatchRule { boundary: p.name.clone(), bc })
        })
        .collect();
    let mut cloud = Cloud::new(mesh.clone(), CloudSetup { model, injectors: vec![inj], injector_patches: vec![vec![]], patches });
    let sum = |cloud: &Cloud, r: &fluidcraft_case::particles::ParticleResults| -> u64 {
        let mut h: u64 = 0;
        let mut mix = |x: f64| h = h.rotate_left(7) ^ x.to_bits();
        for t in &r.tracks {
            for p in &t.points {
                p.iter().for_each(|v| mix(f64::from(*v)));
            }
            t.speed.iter().for_each(|v| mix(f64::from(*v)));
            mix(t.diameter);
        }
        for b in &r.fates.boundaries {
            mix(b.escaped.mass);
            mix(b.stuck.mass);
            mix(b.escaped.mean_time);
            mix(b.rebounds as f64);
        }
        mix(r.fates.in_flow.mass);
        for p in &r.parcels {
            p.position.iter().for_each(|v| mix(f64::from(*v)));
        }
        for s in &cloud.source {
            s.iter().for_each(|v| mix(*v));
        }
        h
    };
    cloud.track_steady(&flow);
    let steady = sum(&cloud, &cloud.results(0.0, Some(&flow), (2.0, 0.4)));
    let mut tr = Cloud::new(mesh.clone(), cloud.setup().clone());
    for k in 0..5 {
        tr.release(&flow, k as f64 * 0.02, Some(0.02));
        tr.advance(&flow, 0.02);
    }
    let transient = sum(&tr, &tr.results(0.1, Some(&flow), (2.0, 0.4)));
    (steady, transient)
}

#[test]
fn runs_without_the_new_models_are_unchanged() {
    let (steady, transient) = checksums();
    println!("checksums: {steady:#x} {transient:#x}");
    golden::check("runs without the new models", (steady, transient), (STEADY, TRANSIENT), checksums);
}

/// The steady and the transient checksum, taken with the tracking before the models were
/// added (e49d493), on the reference machine's floating point (see `fv/tests/golden/mod.rs`).
const STEADY: u64 = 0x436e_e539_77bd_3a46;
const TRANSIENT: u64 = 0x3243_5180_f132_5c31;
