// SPDX-License-Identifier: AGPL-3.0-or-later
//! Tests of the DEM against analytic results: Hertz's elastic impact (Chung and Ooi 2011,
//! "Benchmark tests for verifying discrete element modelling codes at particle impact level",
//! Granular Matter 13, 643–656, Tests 1 and 2), the restitution of damped impacts, oblique
//! impact in the sliding regime (Maw, Barber and Fawcett 1976, "The oblique impact of elastic
//! spheres", Wear 38, 101–114), a sphere rolling to rest against rolling resistance, a column
//! settling onto its floor, and the momentum the drag exchanges with the fluid.

use super::contact::{hertz_contact_time, hertz_max_force, hertz_max_overlap, Law, Material};
use super::run::felice_exponent;
use super::*;
use crate::cloud::{Cloud, CloudSetup, PatchRule};
use crate::flow::CarrierFlow;
use crate::physics::Fluid;
use crate::track::Tracker;
use fluidcraft_case::dem::{Dem, DemMaterial};
use fluidcraft_case::particles::{Coupling, Injector, InjectorShape, ParticleBc, ParticleModel, SizeDistribution};
use fluidcraft_mesh::block::BlockMesh;
use std::sync::Arc;

const PI: f64 = std::f64::consts::PI;

fn material(young: f64, poisson: f64, restitution: f64, friction: f64, rolling: f64) -> Material {
    Material { young, poisson, restitution, friction, rolling }
}

/// A box mesh of 2 × 2 × 2 cells from `lo` to `hi` whose sides are `side(name)`, and the engine
/// on it with particle materials `mats` and wall materials `walls`.
fn engine(lo: V3, hi: V3, side: impl Fn(&str) -> Side, mats: Vec<Material>, walls: Vec<Material>) -> (Tracker, Engine) {
    let mesh = Arc::new(BlockMesh::new([2, 2, 2], lo, hi).build().unwrap());
    let sides = mesh.patches().iter().map(|p| side(&p.name)).collect();
    let e = Engine::new(&mesh, sides, mats, walls);
    (Tracker::new(mesh), e)
}

fn sphere(t: &Tracker, id: u64, x: V3, v: V3, r: f64, rho: f64) -> Particle {
    let m = rho * 4.0 / 3.0 * PI * r * r * r;
    Particle { id, injector: 0, material: 0, x, v, w: [0.0; 3], r, m, rho, place: t.locate(x).expect("inside the mesh"), age: 0.0 }
}

fn close(a: f64, b: f64, rel: f64) -> bool {
    (a - b).abs() <= rel * b.abs()
}

/// Chung and Ooi (2011), Test 1: two identical spheres (R = 10 mm) meet head on at 10 m/s each,
/// elastically. Contact duration, largest overlap and largest force against Hertz's theory, as
/// the benchmark tabulates them, for glass and limestone.
#[test]
fn chung_ooi_test_1_head_on() {
    // (E, ν, ρ, contact duration s, largest overlap m, largest force N)
    for (young, poisson, rho, t_c, delta, f_max) in [(48e9, 0.20, 2800.0, 40.34e-6, 274.11e-6, 10696.9), (20e9, 0.25, 2500.0, 54.20e-6, 368.30e-6, 7108.1)] {
        let r: f64 = 0.01;
        let m = material(young, poisson, 1.0, 0.35, 0.0);
        // the formulas give the benchmark's numbers
        let law = Law::between(&m, &m, false);
        let mass = rho * 4.0 / 3.0 * PI * r.powi(3);
        let (me, re) = (0.5 * mass, 0.5 * r);
        assert!(close(hertz_contact_time(me, re, law.e_star, 20.0), t_c, 1e-3));
        assert!(close(hertz_max_overlap(me, re, law.e_star, 20.0), delta, 1e-3));
        assert!(close(hertz_max_force(me, re, law.e_star, 20.0), f_max, 1e-3));
        // and so does the DEM
        let (t, mut e) = engine([0.0; 3], [1.0; 3], |_| Side::Open, vec![m], vec![m]);
        let gap = 1e-5;
        e.add(sphere(&t, 0, [0.5 - r - gap, 0.5, 0.5], [10.0, 0.0, 0.0], r, rho));
        e.add(sphere(&t, 1, [0.5 + r + gap, 0.5, 0.5], [-10.0, 0.0, 0.0], r, rho));
        let h = t_c / 4000.0;
        let (mut steps_in, mut force, mut seen) = (0u32, 0.0f64, false);
        for _ in 0..20_000 {
            let v0 = e.particles[0].v[0];
            e.step(&t, h, None, false);
            force = force.max(mass * (e.particles[0].v[0] - v0).abs() / h);
            if e.counters.contacts > 0 {
                steps_in += 1;
                seen = true;
            } else if seen {
                break;
            }
        }
        let duration = f64::from(steps_in) * h;
        assert!(close(duration, t_c, 2e-3), "contact duration {duration} vs {t_c}");
        assert!(close(e.counters.max_overlap * r, delta, 2e-3), "overlap {} vs {delta}", e.counters.max_overlap * r);
        assert!(close(force, f_max, 2e-3), "force {force} vs {f_max}");
        // elastic: they leave as fast as they came
        assert!(close(e.particles[0].v[0], -10.0, 1e-3) && close(e.particles[1].v[0], 10.0, 1e-3), "{:?}", e.particles[0].v);
    }
}

/// Chung and Ooi (2011), Test 2: a sphere (R = 0.1 m) hits a rigid plane at 0.2 m/s,
/// elastically, over the corner where four wall faces (sixteen triangles) meet: one contact,
/// with Hertz's duration, overlap and force.
#[test]
fn chung_ooi_test_2_sphere_on_a_plane() {
    for (young, poisson, rho, t_c, delta, f_max) in [(70e9, 0.30, 2699.0, 731.59e-6, 49.72e-6, 11370.8), (40e9, 0.35, 1800.0, 766.99e-6, 52.12e-6, 7232.0)] {
        let r = 0.1;
        let m = material(young, poisson, 1.0, 0.0, 0.0);
        let rigid = material(1e30, 0.3, 1.0, 0.0, 0.0);
        let (t, mut e) = engine(
            [0.0; 3],
            [1.0; 3],
            |n| {
                if n == "zmin" {
                    Side::Wall(0)
                } else {
                    Side::Open
                }
            },
            vec![m],
            vec![rigid],
        );
        e.add(sphere(&t, 0, [0.5, 0.5, r + 1e-6], [0.0, 0.0, -0.2], r, rho));
        let mass = e.particles[0].m;
        let h = t_c / 4000.0;
        let (mut steps_in, mut force, mut seen) = (0u32, 0.0f64, false);
        for _ in 0..20_000 {
            let v0 = e.particles[0].v[2];
            e.step(&t, h, None, false);
            force = force.max(mass * (e.particles[0].v[2] - v0).abs() / h);
            assert!(e.counters.wall_contacts <= 1, "one contact, however the floor is cut");
            if e.counters.wall_contacts > 0 {
                steps_in += 1;
                seen = true;
            } else if seen {
                break;
            }
        }
        let duration = f64::from(steps_in) * h;
        assert!(close(duration, t_c, 2e-3), "contact duration {duration} vs {t_c}");
        assert!(close(e.counters.max_overlap * r, delta, 2e-3), "overlap {} vs {delta}", e.counters.max_overlap * r);
        assert!(close(force, f_max, 2e-3), "force {force} vs {f_max}");
        assert!(close(e.particles[0].v[2], 0.2, 1e-3), "{:?}", e.particles[0].v);
        // the floor felt the impulse 2 m v
        let floor = t.mesh().patches().iter().position(|p| p.name == "zmin").unwrap();
        assert!(close(-e.counters.wall_impulse[floor][2], 2.0 * mass * 0.2, 2e-3), "{:?}", e.counters.wall_impulse[floor]);
    }
}

/// Head-on impacts of damped spheres rebound with the restitution of their materials, pair
/// and wall alike, whatever the speed (Tsuji's damping).
#[test]
fn normal_impact_restitution() {
    let (r, rho) = (0.005, 2500.0);
    for e_n in [0.9, 0.5] {
        for speed in [0.2, 2.0] {
            let m = material(1e8, 0.25, e_n, 0.3, 0.0);
            let wall = material(2e11, 0.3, e_n, 0.3, 0.0);
            let (t, mut e) = engine(
                [0.0; 3],
                [0.1; 3],
                |n| {
                    if n == "zmin" {
                        Side::Wall(0)
                    } else {
                        Side::Open
                    }
                },
                vec![m],
                vec![wall],
            );
            // two spheres head on, and one dropped on the floor
            e.add(sphere(&t, 0, [0.05 - r - 1e-6, 0.03, 0.05], [speed, 0.0, 0.0], r, rho));
            e.add(sphere(&t, 1, [0.05 + r + 1e-6, 0.03, 0.05], [-speed, 0.0, 0.0], r, rho));
            e.add(sphere(&t, 2, [0.05, 0.07, r + 1e-6], [0.0, 0.0, -speed], r, rho));
            let law = Law::between(&m, &m, false);
            let mass = e.particles[0].m;
            let h = hertz_contact_time(0.5 * mass, 0.5 * r, law.e_star, 2.0 * speed) / 2000.0;
            for _ in 0..20_000 {
                e.step(&t, h, None, false);
                if e.particles[0].v[0] < 0.0 && e.particles[2].v[2] > 0.0 && e.counters.contacts == 0 && e.counters.wall_contacts == 0 {
                    break;
                }
            }
            let pair = (e.particles[1].v[0] - e.particles[0].v[0]) / (2.0 * speed);
            let floor = e.particles[2].v[2] / speed;
            println!("DEM restitution {e_n} at {speed} m/s: pair {pair:.5} ({:+.3} %), wall {floor:.5} ({:+.3} %)", 100.0 * (pair / e_n - 1.0), 100.0 * (floor / e_n - 1.0));
            assert!(close(pair, e_n, 3e-3), "pair: {pair} for {e_n} at {speed} m/s");
            assert!(close(floor, e_n, 3e-3), "wall: {floor} for {e_n} at {speed} m/s");
        }
    }
}

/// Oblique impact on a wall where the sphere slides all through the contact (Maw, Barber and
/// Fawcett 1976, the regime of large incidence, which Chung and Ooi 2011 also test): the
/// tangential impulse is μ times the normal one, so the sphere loses Δv_t = μ (1 + e) V_n and
/// spins up to ω R = μ (1 + e) V_n / (2/5).
#[test]
fn oblique_impact_sliding() {
    let (r, rho, mu, e_n, vn) = (0.005, 2500.0, 0.3, 0.8, 1.0);
    for vt in [3.0, 5.0] {
        // stiff, so the lever arm r − δ/2 is r to well within the tolerance
        let m = material(7e10, 0.25, e_n, mu, 0.0);
        let (t, mut e) = engine(
            [0.0; 3],
            [0.1; 3],
            |n| {
                if n == "zmin" {
                    Side::Wall(0)
                } else {
                    Side::Open
                }
            },
            vec![m],
            vec![m],
        );
        e.add(sphere(&t, 0, [0.03, 0.05, r + 1e-6], [vt, 0.0, -vn], r, rho));
        let law = Law::between(&m, &m, true);
        let h = hertz_contact_time(e.particles[0].m, r, law.e_star, vn) / 2000.0;
        let mut seen = false;
        for _ in 0..20_000 {
            e.step(&t, h, None, false);
            if e.counters.wall_contacts > 0 {
                seen = true;
            } else if seen {
                break;
            }
        }
        let p = &e.particles[0];
        let impulse = mu * (1.0 + e_n) * vn;
        println!(
            "DEM oblique sliding at {vt} m/s: rebound {:.5} ({:+.3} %), tangential speed lost {:.5} ({:+.3} %), spin {:.5} ({:+.3} %)",
            p.v[2],
            100.0 * (p.v[2] / (e_n * vn) - 1.0),
            vt - p.v[0],
            100.0 * ((vt - p.v[0]) / impulse - 1.0),
            p.w[1] * r,
            100.0 * (p.w[1] * r / (impulse / 0.4) - 1.0)
        );
        assert!(close(p.v[2], e_n * vn, 3e-3), "rebound {:?}", p.v);
        assert!(close(vt - p.v[0], impulse, 5e-3), "Δv_t {} vs {impulse}", vt - p.v[0]);
        assert!(close(p.w[1] * r, impulse / 0.4, 5e-3), "ω R {} vs {}", p.w[1] * r, impulse / 0.4);
        // still sliding at the end: the contact point moves on
        assert!(p.v[0] - p.w[1] * r > 0.0);
    }
}

/// A sphere rolling on a floor against rolling resistance μ_r (Ai et al. 2011, model A)
/// slows down at (5/7) μ_r g and stops after 7 v₀² / (10 μ_r g).
#[test]
fn rolling_to_rest() {
    let (r, rho, g, mu_r, v0) = (0.005, 2500.0, 9.81, 0.1, 0.1);
    let m = material(1e7, 0.25, 0.5, 0.5, mu_r);
    let (t, mut e) = engine(
        [0.0; 3],
        [0.1, 0.05, 0.05],
        |n| {
            if n == "zmin" {
                Side::Wall(0)
            } else {
                Side::Open
            }
        },
        vec![m],
        vec![m],
    );
    e.gravity = [0.0, 0.0, -g];
    // resting at its static overlap, rolling without slip
    let law = Law::between(&m, &m, true);
    let mut p = sphere(&t, 0, [0.02, 0.025, r], [0.0; 3], r, rho);
    let sag = (p.m * g / law.hertz(r)).powf(2.0 / 3.0);
    p.x[2] = r - sag;
    p.v = [v0, 0.0, 0.0];
    p.w = [0.0, v0 / r, 0.0];
    e.add(p);
    let h = 0.2 * fluidcraft_case::dem::rayleigh_time(r, rho, m.shear_modulus(), m.poisson);
    let x0 = e.particles[0].x[0];
    let mut time = 0.0;
    while e.particles[0].v[0] > 1e-4 && time < 1.0 {
        e.step(&t, h, None, false);
        time += h;
    }
    let a = 5.0 / 7.0 * mu_r * g;
    let (stop, distance) = (v0 / a, 0.5 * v0 * v0 / a);
    assert!(close(time, stop, 0.02), "stopped after {time} s, not {stop}");
    assert!(close(e.particles[0].x[0] - x0, distance, 0.02), "rolled {} m, not {distance}", e.particles[0].x[0] - x0);
    // it rolled, not slid: the contact point kept still
    let q = &e.particles[0];
    assert!((q.v[0] - q.w[1] * r).abs() < 2e-3 * v0, "{:?} {:?}", q.v, q.w);
}

/// The sides: spheres leave through open boundaries, stay on sticky walls, and bounce off a
/// mirror as off their mirror image: with the material's restitution, without spin.
#[test]
fn open_sticky_and_mirror_sides() {
    let r = 0.005;
    let m = material(1e8, 0.25, 0.5, 0.5, 0.0);
    let side = |n: &str| match n {
        "xmax" => Side::Open,
        "zmin" => Side::Sticky(0),
        "ymin" => Side::Mirror,
        _ => Side::Wall(0),
    };
    let (t, mut e) = engine([0.0; 3], [0.1; 3], side, vec![m], vec![m]);
    e.add(sphere(&t, 0, [0.09, 0.05, 0.05], [2.0, 0.0, 0.0], r, 2500.0));
    e.add(sphere(&t, 1, [0.05, 0.05, 0.006], [0.0, 0.0, -1.0], r, 2500.0));
    e.add(sphere(&t, 2, [0.03, 0.0062, 0.07], [0.0, -1.0, 0.0], r, 2500.0));
    let mut gone = vec![];
    for _ in 0..4000 {
        gone.extend(e.step(&t, 2e-6, None, false).into_iter().map(|(p, f)| (p.id, f)));
    }
    let patch = |n: &str| t.mesh().patches().iter().position(|p| p.name == n).unwrap();
    gone.sort_by_key(|g| g.0);
    assert_eq!(gone, vec![(0, Fate::Escaped(patch("xmax"))), (1, Fate::Stuck(patch("zmin")))]);
    let p = &e.particles[0];
    assert!(p.id == 2 && close(p.v[1], 0.5, 1e-2) && p.v[0].abs() < 1e-12 && norm(p.w) < 1e-9, "{:?} {:?}", p.v, p.w);
}

fn soft(young: f64) -> DemMaterial {
    DemMaterial { name: "soft".into(), young, poisson: 0.25, restitution: 0.5, friction: 0.5, rolling: 0.0 }
}

fn dem_cloud(mesh: Arc<fluidcraft_mesh::PolyMesh>, dem: Dem, coupling: Coupling, injectors: Vec<Injector>) -> Cloud {
    let patches = mesh.patches().iter().map(|p| Some(PatchRule { boundary: p.name.clone(), bc: ParticleBc::ELASTIC })).collect();
    let n = injectors.len();
    let model = ParticleModel { dem: Some(dem), coupling, dispersion: false, ..ParticleModel::default() };
    Cloud::new(mesh, CloudSetup { model, injectors, injector_patches: vec![vec![]; n], patches })
}

fn still(mesh: &fluidcraft_mesh::PolyMesh, u: V3, fluid: Fluid, g: V3) -> CarrierFlow {
    CarrierFlow::new(mesh, vec![u; mesh.n_cells()], &vec![true; mesh.patches().len()], fluid, g)
}

const AIR: Fluid = Fluid { density: 1.2, viscosity: 1.8e-5 };

/// A column of spheres dropped into a box: their kinetic energy grows as they fall and dies
/// away as they settle, and then the walls carry their weight (summed over the floor and,
/// through friction, the sides).
#[test]
fn column_settles_and_the_walls_carry_its_weight() {
    let mesh = Arc::new(BlockMesh::new([2, 2, 5], [0.0; 3], [0.05, 0.05, 0.25]).build().unwrap());
    let dem = Dem { particles: soft(5e6), wall: soft(5e6), dry: true, ..Dem::default() };
    let fill = Injector { parcels: 60, shape: InjectorShape::Fill { min: [0.0; 3], max: [0.05, 0.05, 0.2], settle: false }, ..Injector::point("Bed", [0.0; 3], 0.01, 2500.0) };
    let mut c = dem_cloud(mesh.clone(), dem, Coupling::OneWay, vec![fill]);
    let g = 9.81;
    let flow = still(&mesh, [0.0; 3], AIR, [0.0, 0.0, -g]);
    let dt = 0.01;
    c.release(&flow, 0.0, Some(dt));
    let d = c.dem.as_ref().unwrap();
    assert_eq!(d.engine.particles.len(), 60);
    let weight: f64 = d.engine.particles.iter().map(|p| p.m * g).sum();
    let mut energy = vec![];
    for k in 0..80 {
        c.release(&flow, k as f64 * dt, Some(dt));
        c.advance(&flow, dt);
        energy.push(c.dem.as_ref().unwrap().engine.kinetic_energy().0);
    }
    let peak = energy.iter().copied().fold(0.0, f64::max);
    let last = *energy.last().unwrap();
    assert!(peak > 0.0 && last < 1e-4 * peak, "kinetic energy {last} J after a peak of {peak} J");
    let r = c.results(0.8, Some(&flow), (1.0, 1.0));
    let dr = r.dem.as_ref().unwrap();
    assert_eq!(dr.particles, 60);
    let fz: f64 = dr.walls.iter().map(|w| w.force[2]).sum();
    assert!(close(-fz, weight, 0.01), "the walls carry {} N of a weight of {weight} N: {:?}", -fz, dr.walls);
    let floor = dr.walls.iter().find(|w| w.boundary == "zmin").unwrap();
    assert!(floor.contacts > 0 && -floor.force[2] > 0.5 * weight, "{floor:?}");
    assert!(dr.coordination > 1.0 && dr.max_overlap < 0.05 && dr.wall_passes == 0, "{dr:?}");
    assert!(r.parcels.len() == 60 && r.tracks.len() == 60 && r.fates.injected.parcels == 60);
    // the history: one row per flow step, and a column per wall
    let csv = c.dem.as_ref().unwrap().csv();
    assert_eq!(csv.lines().count(), 81);
    assert!(csv.lines().next().unwrap().contains("zmin Fz [N]"));
}

/// Random sequential insertion fills a box without overlaps; a box asked for more than fits
/// takes what it can and says so; settling packs the bed.
#[test]
fn filling_a_box() {
    let mesh = Arc::new(BlockMesh::new([2, 2, 2], [0.0; 3], [0.1; 3]).build().unwrap());
    // rolling friction, or the spheres on the floor roll on for ever
    let rough = DemMaterial { rolling: 0.05, ..soft(1e7) };
    let dem = Dem { particles: rough.clone(), wall: rough, dry: true, ..Dem::default() };
    let (lo, hi) = ([0.02, 0.02, 0.0], [0.08, 0.08, 0.06]);
    let fill = Injector {
        parcels: 300,
        diameter: SizeDistribution::Uniform { min: 0.004, max: 0.006 },
        shape: InjectorShape::Fill { min: lo, max: hi, settle: true },
        ..Injector::point("Bed", [0.0; 3], 0.005, 2500.0)
    };
    let mut c = dem_cloud(mesh.clone(), dem.clone(), Coupling::OneWay, vec![fill]);
    let flow = still(&mesh, [0.0; 3], AIR, [0.0, 0.0, -9.81]);
    c.release(&flow, 0.0, Some(0.01));
    let ps = &c.dem.as_ref().unwrap().engine.particles;
    assert_eq!(ps.len(), 300);
    assert!(c.notes.iter().any(|n| n.contains("settled into a packed bed")), "{:?}", c.notes);
    // settled: nothing overlaps much, everything lies low
    for (i, p) in ps.iter().enumerate() {
        assert!(p.x[2] < 0.06 && norm(p.v) < 0.05, "{:?} {:?}", p.x, p.v);
        for q in &ps[i + 1..] {
            assert!(norm(sub(p.x, q.x)) > 0.95 * (p.r + q.r));
        }
    }
    // a box asked for half its volume: random insertion stops short
    let small = Injector { parcels: 200, shape: InjectorShape::Fill { min: [0.0; 3], max: [0.012; 3], settle: false }, ..Injector::point("Dense", [0.0; 3], 0.002, 2500.0) };
    let mesh = Arc::new(BlockMesh::new([1, 1, 1], [0.0; 3], [0.012; 3]).build().unwrap());
    let mut c = dem_cloud(mesh.clone(), dem, Coupling::OneWay, vec![small]);
    c.release(&still(&mesh, [0.0; 3], AIR, [0.0; 3]), 0.0, Some(0.01));
    let ps = &c.dem.as_ref().unwrap().engine.particles;
    assert!(ps.len() > 60 && ps.len() < 200, "{}", ps.len());
    for (i, p) in ps.iter().enumerate() {
        assert!((0..3).all(|a| p.x[a] >= p.r - 1e-12 && p.x[a] <= 0.012 - p.r + 1e-12));
        for q in &ps[i + 1..] {
            assert!(norm(sub(p.x, q.x)) >= p.r + q.r);
        }
    }
    assert!(c.notes.iter().any(|n| n.contains("no room for the rest")), "{:?}", c.notes);
}

/// Settling a filled box loses no sphere through an opening under it (a silo's orifice): the run
/// starts with all of them, and they leave while it runs.
#[test]
fn settling_loses_no_sphere_through_an_opening() {
    let mesh = Arc::new(BlockMesh::new([2, 2, 2], [0.0; 3], [0.1; 3]).build().unwrap());
    let rough = DemMaterial { rolling: 0.05, ..soft(1e7) };
    let dem = Dem { particles: rough.clone(), wall: rough, dry: true, ..Dem::default() };
    let fill = Injector {
        parcels: 60,
        diameter: SizeDistribution::Uniform { min: 0.004, max: 0.006 },
        shape: InjectorShape::Fill { min: [0.02, 0.02, 0.0], max: [0.08, 0.08, 0.06], settle: true },
        ..Injector::point("Bed", [0.0; 3], 0.005, 2500.0)
    };
    // the floor is open
    let patches =
        mesh.patches().iter().map(|p| Some(PatchRule { boundary: p.name.clone(), bc: if p.name == "zmin" { ParticleBc::Escape } else { ParticleBc::ELASTIC } })).collect();
    let model = ParticleModel { dem: Some(dem), dispersion: false, ..ParticleModel::default() };
    let mut c = Cloud::new(mesh.clone(), CloudSetup { model, injectors: vec![fill], injector_patches: vec![vec![]], patches });
    let flow = still(&mesh, [0.0; 3], AIR, [0.0, 0.0, -9.81]);
    let dt = 0.01;
    c.release(&flow, 0.0, Some(dt));
    assert_eq!(c.dem.as_ref().unwrap().engine.particles.len(), 60, "{:?}", c.notes);
    for k in 0..30 {
        c.release(&flow, k as f64 * dt, Some(dt));
        c.advance(&flow, dt);
    }
    let left = c.dem.as_ref().unwrap().engine.particles.len();
    assert!(left < 30, "the floor is open once the run starts: {left} of 60 are left");
}

/// Two-way coupling: whatever the spheres gain from the drag, the fluid loses, cell by cell
/// summed (the contacts between spheres cancel in pairs).
#[test]
fn two_way_coupling_conserves_momentum() {
    let mesh = Arc::new(BlockMesh::new([3, 3, 3], [0.0; 3], [1.0; 3]).build().unwrap());
    let water = Fluid { density: 1000.0, viscosity: 1e-3 };
    let dem = Dem { particles: soft(1e7), wall: soft(1e7), ..Dem::default() };
    let fill = Injector {
        parcels: 150,
        diameter: SizeDistribution::Uniform { min: 0.002, max: 0.006 },
        shape: InjectorShape::Fill { min: [0.4; 3], max: [0.45; 3], settle: false },
        ..Injector::point("Bed", [0.0; 3], 0.004, 2500.0)
    };
    let mut c = dem_cloud(mesh.clone(), dem, Coupling::TwoWay, vec![fill]);
    let flow = still(&mesh, [0.3, 0.1, 0.0], water, [0.0; 3]);
    let dt = 2e-3;
    c.release(&flow, 0.0, Some(dt));
    let before: V3 = c.dem.as_ref().unwrap().engine.particles.iter().fold([0.0; 3], |s, p| add(s, scale(p.v, p.m)));
    let mut fluid = [0.0; 3];
    for k in 0..5 {
        c.release(&flow, k as f64 * dt, Some(dt));
        c.advance(&flow, dt);
        for (s, v) in c.source.iter().zip(mesh.cell_volumes()) {
            fluid = add(fluid, scale(*s, v * dt));
        }
    }
    let d = c.dem.as_ref().unwrap();
    assert_eq!(d.engine.particles.len(), 150);
    let after: V3 = d.engine.particles.iter().fold([0.0; 3], |s, p| add(s, scale(p.v, p.m)));
    let gained = sub(after, before);
    assert!(gained[0] > 0.0 && gained[1] > 0.0, "{gained:?}");
    assert!(norm(add(gained, fluid)) < 1e-9 * norm(gained), "spheres {gained:?}, fluid {fluid:?}");
}

/// A point injector releases spheres at its mass flow, one sphere at a time.
#[test]
fn mass_flow_injection() {
    let mesh = Arc::new(BlockMesh::new([2, 2, 2], [0.0; 3], [1.0; 3]).build().unwrap());
    let (d, rho) = (0.001, 2500.0);
    let m = rho * PI * d * d * d / 6.0;
    let inj = Injector { mass_flow: 100.0 * m, ..Injector::point("Jet", [0.5; 3], d, rho) };
    let inj = Injector { shape: InjectorShape::Point { position: [0.5; 3], velocity: [1.0, 0.0, 0.0] }, ..inj };
    let dem = Dem { particles: soft(1e7), wall: soft(1e7), time_step: 1e-4, ..Dem::default() };
    let mut c = dem_cloud(mesh.clone(), dem, Coupling::OneWay, vec![inj]);
    let flow = still(&mesh, [0.0; 3], AIR, [0.0; 3]);
    for k in 0..10 {
        c.release(&flow, k as f64 * 0.01, Some(0.01));
        c.advance(&flow, 0.01);
    }
    let n = c.dem.as_ref().unwrap().engine.particles.len();
    assert!((9..=10).contains(&n), "{n} spheres after 0.1 s at 100 per second");
    assert_eq!(c.fates.injected.parcels as usize, n);
    let r = c.results(0.1, Some(&flow), (1.0, 1.0));
    assert_eq!(r.dem.unwrap().waiting, 0);
    assert!(r.parcels.iter().all(|p| p.count == 1.0 && p.position[0] > 0.5));
}

#[test]
fn di_felice_exponent() {
    assert!((felice_exponent(10f64.powf(1.5)) - 3.05).abs() < 1e-12);
    assert!((felice_exponent(1e-6) - 3.7).abs() < 1e-9);
    assert!((felice_exponent(1e6) - 3.7).abs() < 1e-3);
}
