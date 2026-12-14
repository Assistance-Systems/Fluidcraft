// SPDX-License-Identifier: AGPL-3.0-or-later
//! The full run of validation case `dem-hopper-discharge`: a flat-bottomed square silo drains
//! through circular orifices of four diameters and the mass flow rate is compared with
//! Beverloo's correlation, W = C ρ_b √g (D − k d)^(5/2) (Beverloo, Leniger and van de Velde
//! 1961, Chem. Eng. Sci. 15, 260–269), with C = 0.58 (Nedderman, as quoted by Madrid, Darias
//! and Pugnaloni 2017, arXiv:1611.05277) and k = 1.4 (the typical value they quote), and with
//! the band 0.55 < C < 0.65, 1 < k < 2 (Mankoc et al. 2007, arXiv:0707.4550).
//! `cargo test --release -p fluidcraft-particles --test dem_silo -- --ignored --nocapture`
//! (tens of thousands of spheres: minutes on eight threads).

use fluidcraft_case::dem::rayleigh_time;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::geom::{norm, V3};
use fluidcraft_mesh::PolyMesh;
use fluidcraft_particles::dem::contact::Material;
use fluidcraft_particles::dem::{Engine, Fate, Particle, Side};
use fluidcraft_particles::Tracker;
use std::sync::Arc;
use std::time::Instant;

const PI: f64 = std::f64::consts::PI;
const G: f64 = 9.81;
/// Mean sphere diameter, m (uniformly within 10 % of it, so the silo does not crystallise).
const D: f64 = 0.01;
const RHO: f64 = 2500.0;
/// Side of the silo's square cross-section and its height, m.
const SIDE: f64 = 40.0 * D;
const HEIGHT: f64 = 55.0 * D;
/// Soft glass: the glass preset's restitution and frictions with a Young's modulus of 10 MPa,
/// so the time step is long; the price is overlaps of up to a tenth of a radius (printed).
const YOUNG: f64 = 1e7;
const POISSON: f64 = 0.25;
/// Orifice diameters, in mean sphere diameters.
const ORIFICES: [f64; 4] = [6.0, 8.0, 10.0, 12.0];
/// The discharge is measured from `T0` to `T1` seconds after the orifice opens.
const T0: f64 = 0.4;
const T1: f64 = 1.4;
const C_CENTRAL: f64 = 0.58;
const K_CENTRAL: f64 = 1.4;

fn beverloo(c: f64, k: f64, rho_b: f64, diameter: f64) -> f64 {
    c * rho_b * G.sqrt() * (diameter - k * D).powf(2.5)
}

/// A deterministic generator (xorshift64*) for the spheres' sizes and places.
struct Random(u64);

impl Random {
    fn next(&mut self) -> f64 {
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        (self.0.wrapping_mul(0x2545_f491_4f6c_dd1d) >> 11) as f64 / (1u64 << 53) as f64
    }
}

/// The silo, its floor split into a central disc of three diameters' radius and rings around it,
/// one per orifice: opening the patches up to ring `i` gives an orifice of `ORIFICES[i]`.
fn silo() -> Arc<PolyMesh> {
    let n = (SIDE / (0.5 * D)).round() as usize;
    let mut mesh = BlockMesh::new([n, n, 1], [0.0; 3], [SIDE, SIDE, HEIGHT]).build().unwrap();
    for (i, o) in ORIFICES.iter().enumerate() {
        let radius = 0.5 * o * D;
        mesh = mesh.split_patch("zmin", &format!("Ring{i}"), |c| ((c[0] - 0.5 * SIDE).powi(2) + (c[1] - 0.5 * SIDE).powi(2)).sqrt() < radius).unwrap();
    }
    Arc::new(mesh)
}

/// Walls everywhere but the top and the first `open` rings of the floor.
fn engine(mesh: &PolyMesh, open: usize, material: Material) -> Engine {
    let sides = mesh
        .patches()
        .iter()
        .map(|p| {
            let ring = (0..open).any(|i| p.name == format!("Ring{i}"));
            if p.name == "zmax" || ring {
                Side::Open
            } else {
                Side::Wall(0)
            }
        })
        .collect();
    let mut e = Engine::new(mesh, sides, vec![material], vec![material]);
    e.gravity = [0.0, 0.0, -G];
    e
}

#[test]
#[ignore = "the full silo case: tens of thousands of spheres, minutes of run time"]
fn silo_discharge_follows_beverloo() {
    let start = Instant::now();
    let material = Material { young: YOUNG, poisson: POISSON, restitution: 0.9, friction: 0.3, rolling: 0.01 };
    let mesh = silo();
    let tracker = Tracker::new(mesh.clone());
    // the time step: a fifth of the Rayleigh time of the smallest sphere
    let h = 0.2 * rayleigh_time(0.45 * D, RHO, YOUNG / (2.0 * (1.0 + POISSON)), POISSON);

    // the spheres on a jittered lattice of 35 x 35 x 45, then settled with the floor closed
    let mut rng = Random(0x5eed_2026_1211_0001);
    let mut e = engine(&mesh, 0, material);
    let (per, layers, spacing) = (35usize, 45usize, 1.12 * D);
    let first = 0.5 * (SIDE - (per - 1) as f64 * spacing);
    for k in 0..layers {
        for j in 0..per {
            for i in 0..per {
                let d = D * (0.9 + 0.2 * rng.next());
                let mut jitter = || 0.01 * D * (rng.next() - 0.5);
                let x: V3 = [first + i as f64 * spacing + jitter(), first + j as f64 * spacing + jitter(), 0.6 * D + k as f64 * spacing + jitter()];
                let v: V3 = [10.0 * jitter(), 10.0 * jitter(), 0.0];
                let m = RHO * PI * d * d * d / 6.0;
                e.add(Particle { id: e.particles.len() as u64, injector: 0, material: 0, x, v, w: [0.0; 3], r: 0.5 * d, m, rho: RHO, place: tracker.locate(x).unwrap(), age: 0.0 });
            }
        }
    }
    let spheres = e.particles.len();
    println!("DEM silo: {spheres} spheres, d = {D} m +-10 %, silo {SIDE} x {SIDE} m, E = {YOUNG:e} Pa, time step {h:.3e} s");
    let mut t = 0.0;
    let mut report = 0.1;
    while t < 0.7 {
        e.step(&tracker, h, None, false);
        t += h;
        if t >= report {
            let fastest = e.particles.iter().map(|p| norm(p.v)).fold(0.0, f64::max);
            let top = e.particles.iter().map(|p| p.x[2]).fold(0.0, f64::max);
            println!(
                "DEM silo: settling t = {t:.2} s, kinetic energy {:.3e} J, fastest {fastest:.3} m/s, top {:.1} d, {:.0} s elapsed",
                e.kinetic_energy().0,
                top / D,
                start.elapsed().as_secs_f64()
            );
            report += 0.1;
        }
    }
    assert_eq!(e.particles.len(), spheres, "spheres left the closed silo");
    assert_eq!(e.counters.passes, 0, "spheres passed a wall while settling");
    // the bulk density of the grains at rest, in a box in the middle of the silo
    let (lo, hi) = ([10.0 * D, 10.0 * D, 2.0 * D], [30.0 * D, 30.0 * D, 22.0 * D]);
    let inside = |p: &&Particle| (0..3).all(|a| p.x[a] >= lo[a] && p.x[a] < hi[a]);
    let solid: f64 = e.particles.iter().filter(inside).map(|p| p.volume()).sum();
    let solids = solid / (0..3).map(|a| hi[a] - lo[a]).product::<f64>();
    let rho_b = RHO * solids;
    println!("DEM silo: settled bed, solids fraction {solids:.4}, bulk density {rho_b:.1} kg/m3, largest overlap {:.4} radii", e.counters.max_overlap);
    let settled: Vec<Particle> = e.particles.clone();

    let mut rates = vec![];
    for (i, o) in ORIFICES.iter().enumerate() {
        let mut e = engine(&mesh, i + 1, material);
        for p in &settled {
            e.add(Particle { v: [0.0; 3], w: [0.0; 3], age: 0.0, ..p.clone() });
        }
        // the orifice's area from its faces
        let area: f64 = mesh.patches().iter().filter(|p| (0..=i).any(|k| p.name == format!("Ring{k}"))).flat_map(|p| p.faces()).map(|f| norm(mesh.face_areas()[f])).sum();
        let d_eff = (4.0 * area / PI).sqrt();
        let (mut t, mut out, mut count) = (0.0, 0.0, 0u64);
        // the mass out at T0, half way and T1
        let marks = [T0, 0.5 * (T0 + T1), T1];
        let mut at = vec![];
        let mut report = 0.2;
        while at.len() < marks.len() {
            for (p, fate) in e.step(&tracker, h, None, false) {
                assert!(matches!(fate, Fate::Escaped(_)), "{fate:?}");
                out += p.m;
                count += 1;
            }
            t += h;
            if t >= marks[at.len()] {
                at.push((t, out));
            }
            if t >= report {
                println!("DEM silo: D = {o} d, t = {t:.2} s, {count} spheres out, {out:.2} kg, {:.0} s elapsed", start.elapsed().as_secs_f64());
                report += 0.2;
            }
        }
        let rate = |a: usize, b: usize| (at[b].1 - at[a].1) / (at[b].0 - at[a].0);
        let w = rate(0, 2);
        let central = beverloo(C_CENTRAL, K_CENTRAL, rho_b, d_eff);
        let (low, high) = (beverloo(0.55, 2.0, rho_b, d_eff), beverloo(0.65, 1.0, rho_b, d_eff));
        println!(
            "DEM silo result: D = {o} d (open area {area:.5e} m2, D_eff = {:.3} d): W = {w:.4} kg/s (halves {:.4}, {:.4}), Beverloo {central:.4} kg/s ({:+.1} %), band {low:.4} to {high:.4}, wall passes {}, largest overlap {:.4} radii, {} spheres left",
            d_eff / D,
            rate(0, 1),
            rate(1, 2),
            100.0 * (w / central - 1.0),
            e.counters.passes,
            e.counters.max_overlap,
            e.particles.len()
        );
        assert_eq!(e.counters.passes, 0, "spheres passed a wall");
        assert!(w > low && w < high, "the rate at {o} d is outside the band: {w} kg/s, {low} to {high}");
        rates.push((d_eff, w));
    }

    // fit C and k: W^(2/5) = (C rho_b sqrt(g))^(2/5) (D - k d) is a straight line in D
    let n = rates.len() as f64;
    let x: Vec<f64> = rates.iter().map(|r| r.0 / D).collect();
    let y: Vec<f64> = rates.iter().map(|r| r.1.powf(0.4)).collect();
    let (mx, my) = (x.iter().sum::<f64>() / n, y.iter().sum::<f64>() / n);
    let slope = x.iter().zip(&y).map(|(a, b)| (a - mx) * (b - my)).sum::<f64>() / x.iter().map(|a| (a - mx) * (a - mx)).sum::<f64>();
    let k = mx - my / slope;
    let c = (slope / D).powf(2.5) / (rho_b * G.sqrt());
    println!("DEM silo fit: C = {c:.3}, k = {k:.2} (Beverloo: C = {C_CENTRAL}, k = {K_CENTRAL}; band 0.55 to 0.65 and 1 to 2); {:.0} s elapsed", start.elapsed().as_secs_f64());
    assert!(rates.windows(2).all(|r| r[1].1 > r[0].1), "the rate grows with the orifice: {rates:?}");
    assert!((0.55..=0.65).contains(&c) && (1.0..=2.0).contains(&k), "the fit is outside the band: C = {c}, k = {k}");
}
