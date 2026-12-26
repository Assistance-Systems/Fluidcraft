// SPDX-License-Identifier: AGPL-3.0-or-later
//! The mean wind at many points in a lattice Boltzmann run (`TunnelCase::measure_wind`), against point probes at
//! the same places: round a block on the ground in a wind over a town.
use fluidcraft::case::{ProbeQuantity, ProbeSpec, MAX_PROBES};
use fluidcraft::geometry::{TriMesh, V3};
use fluidcraft::solver::{Collision, Face};
use fluidcraft::tunnel::{Planes, RefineMode, RefineOpts, Sample, TunnelCase, TunnelFaces, TunnelOpts};
use fluidcraft_case::setup::{Domain, DomainUnit, FluidSide};
use fluidcraft_case::wind::WindProfile;
use std::sync::Arc;

/// Wind at 10 m, m/s.
const WIND: f64 = 8.0;

/// The twelve triangles of a box from `lo` to `hi`, outwards.
fn block(lo: V3, hi: V3) -> TriMesh {
    let v = |i: usize| [0, 1, 2].map(|a| if i & (1 << a) == 0 { lo[a] } else { hi[a] });
    let quads = [[0, 2, 3, 1], [4, 5, 7, 6], [0, 1, 5, 4], [2, 6, 7, 3], [0, 4, 6, 2], [1, 3, 7, 5]];
    TriMesh::new(quads.iter().flat_map(|q| [[v(q[0]), v(q[1]), v(q[2])], [v(q[0]), v(q[2]), v(q[3])]]).collect())
}

/// How far the block is off the ground, m: finer grids stay clear of it.
fn lift(refined: bool) -> f64 {
    if refined { 12.0 } else { 0.0 }
}

/// A block 4 m wide and deep and 6 m high in a wind over a town, with cells of 1 m, or 0.5 m near it on two grids.
fn town(refined: bool, gpu: bool) -> TunnelCase {
    let up = lift(refined);
    let wind = WindProfile { reference_height: 10.0, roughness_length: 0.5, ground: None, gusts: None };
    let mut faces = TunnelFaces::legacy(WIND);
    faces.kinds = [[Face::Velocity, Face::Pressure], [Face::Symmetry; 2], [Face::Wall, Face::Symmetry]];
    (faces.wind[0][0], faces.free_wind) = (Some(wind), Some(wind));
    let domain = Domain { x_min: 12.0, x_max: 20.0, y_min: 10.0, y_max: 10.0, z_min: up, z_max: 14.0, unit: DomainUnit::Metres, automatic: false, fluid: FluidSide::Around };
    let refinement = if refined { RefineOpts { mode: RefineMode::Fixed, levels: 2, ..Default::default() } } else { RefineOpts::default() };
    let cells = if refined { 12 } else { 6 };
    let o = TunnelOpts { cells, speed: WIND, flow_throughs: 2.0, collision: Collision::Cumulant, domain: Some(domain), faces: Some(faces), refinement, ..Default::default() };
    TunnelCase::new(block([-2.0, -2.0, up], [2.0, 2.0, up + 6.0]), &o, gpu).unwrap()
}

/// Run it `k` steps at a time with two chunks under way, as the application does.
fn run(c: &mut TunnelCase, k: usize) -> Vec<(usize, Sample)> {
    let (mut all, mut from) = (vec![], 0);
    loop {
        while c.in_flight() < 2 && c.submit(k, Planes::default()) > 0 {}
        let Some((s, _, _)) = c.collect(1) else { return all };
        all.push((s.step - from, s.clone()));
        from = s.step;
    }
}

/// Points a head's height above the foot of the block: before it, beside it, in its lee, close to its wall, off to one
/// side, within it and outside the tunnel.
fn points(refined: bool) -> Vec<V3> {
    let places = [[-9.0, 0.3], [0.4, 4.1], [5.2, -0.6], [2.6, 0.0], [11.3, 7.7], [0.0, 0.0], [90.0, 0.0]];
    places.iter().map(|p| [p[0], p[1], lift(refined) + 1.75]).collect()
}

/// The mean of the probes at the points over the samples from `from` on.
fn by_probes(samples: &[(usize, Sample)], probes: &[ProbeSpec], from: usize) -> Vec<f64> {
    let steps: usize = samples[from..].iter().map(|s| s.0).sum();
    probes.iter().map(|p| samples[from..].iter().map(|(n, s)| *n as f64 * s.probe(p.key())).sum::<f64>() / steps as f64).collect()
}

#[test]
fn the_mean_wind_at_a_point_is_what_a_probe_there_reads() {
    for refined in [false, true] {
        let mut c = town(refined, false);
        assert_eq!(c.levels(), if refined { 2 } else { 1 });
        let points = points(refined);
        let probes: Vec<ProbeSpec> = points[..5].iter().map(|at| ProbeSpec { at: *at, quantity: ProbeQuantity::Speed }).collect();
        assert!(probes.len() <= MAX_PROBES);
        c.set_probes(probes.clone());
        assert_eq!(c.mean_wind(0.5), None);
        c.measure_wind(Arc::new(points.clone()));
        assert_eq!(c.mean_wind(0.5), None, "nothing has run yet");
        let k = c.total_steps.div_ceil(40);
        let samples = run(&mut c, k);
        let m = c.mean_wind(0.5).unwrap();
        assert!(samples.len() >= 38 && samples.len() <= 40 && (m.samples as i64 - 20).abs() <= 1, "{} of {}", m.samples, samples.len());
        for (i, want) in by_probes(&samples, &probes, samples.len() - m.samples).into_iter().enumerate() {
            assert!((m.speed[i] as f64 - want).abs() < 1e-5 * WIND, "at {:?}: {} m/s, the probe {want}", points[i], m.speed[i]);
        }
        // no wind in the block or outside the tunnel
        assert!(m.speed[5].is_nan() && m.speed[6].is_nan(), "{:?}", m.speed);
        // before the block the wind of the profile, faster past its corner than there, a lee behind it
        let free = WindProfile { reference_height: 10.0, roughness_length: 0.5, ground: Some(0.0), gusts: None }.speed(WIND, points[0][2]);
        let u = &m.speed;
        assert!((u[0] as f64 / free - 1.0).abs() < 0.35, "{} m/s before the block, {free} in the profile", u[0]);
        assert!(u[1] > 1.15 * u[0] && u[3] < 0.6 * u[0], "{u:?}");
        assert!(m.drift.unwrap() < 0.25, "{:?}", m.drift);
    }
}

/// The graphics card brings back the cells round the points: the same mean wind.
#[cfg(feature = "gpu")]
#[test]
fn the_graphics_card_measures_the_same_wind() {
    for refined in [false, true] {
        let [cpu, card] = [false, true].map(|gpu| {
            let mut c = town(refined, gpu);
            c.measure_wind(Arc::new(points(refined)));
            c.total_steps = 200;
            // one chunk at a time: on the processor two under way would both show the flow after the second
            while c.submit(10, Planes::default()) > 0 {
                c.collect(1).unwrap();
            }
            c.mean_wind(0.5).unwrap()
        });
        assert_eq!(cpu.samples, card.samples);
        for (i, (a, b)) in cpu.speed.iter().zip(&card.speed).enumerate() {
            assert!((a.is_nan() && b.is_nan()) || (a - b).abs() < 2e-4 * WIND as f32, "at {:?}: {a} and {b} m/s", points(refined)[i]);
        }
    }
}
