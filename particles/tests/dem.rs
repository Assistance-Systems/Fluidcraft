// SPDX-License-Identifier: AGPL-3.0-or-later
//! Quick checks of the DEM, the quick runs of the validation cases `dem-chung-ooi-benchmarks`,
//! `dem-angle-of-repose`, `dem-hopper-discharge` and `dem-fluidised-bed`: elastic impacts
//! against Hertz's theory, a fill that settles into a heap, a silo that drains through its
//! orifice, and a bed that floats on the drag of an upward flow.
//! `cargo test -p fluidcraft-particles --test dem`.

use fluidcraft_case::dem::{Dem, DemMaterial};
use fluidcraft_case::particles::{Coupling, Injector, InjectorShape, ParticleBc, ParticleModel};
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::geom::{norm, V3};
use fluidcraft_mesh::PolyMesh;
use fluidcraft_particles::dem::contact::{hertz_contact_time, hertz_max_force, hertz_max_overlap, Law, Material};
use fluidcraft_particles::dem::{Engine, Particle, Side};
use fluidcraft_particles::{CarrierFlow, Cloud, CloudSetup, Fluid, PatchRule, Tracker};
use std::sync::Arc;

const PI: f64 = std::f64::consts::PI;
const AIR: Fluid = Fluid { density: 1.2, viscosity: 1.8e-5 };

fn close(a: f64, b: f64, rel: f64) -> bool {
    (a - b).abs() <= rel * b.abs()
}

/// A material for the DEM: a soft one, so the tests take long steps.
fn soft(young: f64, restitution: f64, friction: f64, rolling: f64) -> DemMaterial {
    DemMaterial { name: "Test".into(), young, poisson: 0.25, restitution, friction, rolling }
}

/// A cloud with the DEM on `mesh`, every patch a wall the spheres rebound from unless `open`
/// says it lets them out.
fn dem_cloud(mesh: &Arc<PolyMesh>, dem: Dem, coupling: Coupling, injectors: Vec<Injector>, open: &[&str]) -> Cloud {
    let rule = |name: &str| if open.contains(&name) { ParticleBc::Escape } else { ParticleBc::ELASTIC };
    let patches = mesh.patches().iter().map(|p| Some(PatchRule { boundary: p.name.clone(), bc: rule(&p.name) })).collect();
    let n = injectors.len();
    let model = ParticleModel { dem: Some(dem), coupling, dispersion: false, ..ParticleModel::default() };
    Cloud::new(mesh.clone(), CloudSetup { model, injectors, injector_patches: vec![vec![]; n], patches })
}

fn uniform(mesh: &PolyMesh, u: V3, fluid: Fluid, g: V3) -> CarrierFlow {
    CarrierFlow::new(mesh, vec![u; mesh.n_cells()], &vec![true; mesh.patches().len()], fluid, g)
}

/// Chung and Ooi (2011), Tests 1 and 2: two glass (or limestone) spheres meeting head on at
/// 10 m/s each, and an aluminium (or magnesium) alloy sphere hitting a rigid plane at 0.2 m/s,
/// elastically: contact duration, largest overlap and largest force against Hertz's theory (the
/// benchmark's values).
#[test]
fn elastic_impacts_follow_hertz() {
    // (radius, impact speed of each, on a plane, E, ν, ρ, duration s, overlap m, force N)
    let cases = [
        ("test1-glass", 0.01, 10.0, false, 48e9, 0.2, 2800.0, 40.34e-6, 274.11e-6, 10696.9),
        ("test1-limestone", 0.01, 10.0, false, 20e9, 0.25, 2500.0, 54.20e-6, 368.30e-6, 7108.1),
        ("test2-aluminium", 0.1, 0.2, true, 70e9, 0.3, 2699.0, 731.59e-6, 49.72e-6, 11370.8),
        ("test2-magnesium", 0.1, 0.2, true, 40e9, 0.35, 1800.0, 766.99e-6, 52.12e-6, 7232.0),
    ];
    for (name, r, speed, plane, young, poisson, rho, t_c, delta, f_max) in cases {
        let m = Material { young, poisson, restitution: 1.0, friction: 0.0, rolling: 0.0 };
        let rigid = Material { young: 1e30, ..m };
        let mass = rho * 4.0 / 3.0 * PI * r * r * r;
        // the theory: two spheres meet at twice the speed, with half the mass and radius
        let (m_eff, r_eff, v, e_star) =
            if plane { (mass, r, speed, Law::between(&m, &rigid, true).e_star) } else { (0.5 * mass, 0.5 * r, 2.0 * speed, Law::between(&m, &m, false).e_star) };
        assert!(close(hertz_contact_time(m_eff, r_eff, e_star, v), t_c, 1e-3));
        assert!(close(hertz_max_overlap(m_eff, r_eff, e_star, v), delta, 1e-3));
        assert!(close(hertz_max_force(m_eff, r_eff, e_star, v), f_max, 1e-3));
        // the DEM, in a 1 m box (the floor a wall for the plane)
        let mesh = Arc::new(BlockMesh::new([2, 2, 2], [0.0; 3], [1.0; 3]).build().unwrap());
        let sides = mesh.patches().iter().map(|p| if plane && p.name == "zmin" { Side::Wall(0) } else { Side::Open }).collect();
        let mut e = Engine::new(&mesh, sides, vec![m], vec![rigid]);
        let t = Tracker::new(mesh);
        let sphere = |x: V3, v: V3| Particle { id: 0, injector: 0, material: 0, x, v, w: [0.0; 3], r, m: mass, rho, place: t.locate(x).unwrap(), age: 0.0 };
        if plane {
            e.add(sphere([0.5, 0.5, r + 1e-6], [0.0, 0.0, -speed]));
        } else {
            e.add(sphere([0.5 - r - 1e-6, 0.5, 0.5], [speed, 0.0, 0.0]));
            e.add(Particle { id: 1, ..sphere([0.5 + r + 1e-6, 0.5, 0.5], [-speed, 0.0, 0.0]) });
        }
        let axis = if plane { 2 } else { 0 };
        let h = t_c / 2000.0;
        let (mut steps, mut force, mut seen) = (0u32, 0.0f64, false);
        for _ in 0..10_000 {
            let v0 = e.particles[0].v[axis];
            e.step(&t, h, None, false);
            force = force.max(mass * (e.particles[0].v[axis] - v0).abs() / h);
            if e.counters.contacts + e.counters.wall_contacts > 0 {
                steps += 1;
                seen = true;
            } else if seen {
                break;
            }
        }
        // the DEM against Hertz's formulas, evaluated for these inputs
        let exact = (hertz_contact_time(m_eff, r_eff, e_star, v), hertz_max_overlap(m_eff, r_eff, e_star, v), hertz_max_force(m_eff, r_eff, e_star, v));
        let (duration, overlap, rebound) = (f64::from(steps) * h, e.counters.max_overlap * r, e.particles[0].v[axis].abs());
        let off = |a: f64, b: f64| 100.0 * (a / b - 1.0);
        println!(
            "DEM {name}: duration {duration:.5e} s (Hertz {:.5e}, {:+.3} %), overlap {overlap:.5e} m ({:.5e}, {:+.3} %), force {force:.5e} N ({:.5e}, {:+.3} %), rebound {rebound:.6} m/s ({speed}, {:+.3} %)",
            exact.0,
            off(duration, exact.0),
            exact.1,
            off(overlap, exact.1),
            exact.2,
            off(force, exact.2),
            off(rebound, speed)
        );
        assert!(close(f64::from(steps) * h, t_c, 2e-3), "contact duration {} s, not {t_c} s", f64::from(steps) * h);
        assert!(close(e.counters.max_overlap * r, delta, 3e-3), "overlap {} m, not {delta} m", e.counters.max_overlap * r);
        assert!(close(force, f_max, 3e-3), "force {force} N, not {f_max} N");
        // elastic: it leaves as fast as it came
        assert!(close(e.particles[0].v[axis].abs(), speed, 1e-3), "{:?}", e.particles[0].v);
    }
}

/// Spheres filled loosely into a low box over the middle of a wide floor settle into a heap:
/// rough spheres (sliding and rolling friction) come to rest piled higher in the middle than at
/// the rim, more than one layer deep.
#[test]
fn a_fill_settles_into_a_heap() {
    let mesh = Arc::new(BlockMesh::new([4, 4, 2], [0.0; 3], [0.2, 0.2, 0.15]).build().unwrap());
    let rough = soft(1e7, 0.3, 0.5, 0.1);
    let dem = Dem { particles: rough.clone(), wall: rough, dry: true, ..Dem::default() };
    let (d, r) = (0.008, 0.004);
    let fill =
        Injector { parcels: 120, shape: InjectorShape::Fill { min: [0.07, 0.07, 0.0], max: [0.13, 0.13, 0.05], settle: true }, ..Injector::point("Heap", [0.0; 3], d, 2500.0) };
    let mut c = dem_cloud(&mesh, dem, Coupling::OneWay, vec![fill], &[]);
    c.release(&uniform(&mesh, [0.0; 3], AIR, [0.0, 0.0, -9.81]), 0.0, Some(0.01));
    assert!(c.notes.iter().any(|n| n.contains("settled into a packed bed")), "{:?}", c.notes);
    let ps = &c.dem.as_ref().unwrap().engine.particles;
    assert_eq!(ps.len(), 120);
    assert!(ps.iter().all(|p| norm(p.v) == 0.0));
    // more than one layer, and higher in the middle than further out
    let top = ps.iter().map(|p| p.x[2]).fold(0.0, f64::max);
    assert!(top > 3.0 * r, "the highest sphere's centre is {top} m up: a single layer");
    let from_axis = |p: &&Particle| ((p.x[0] - 0.1).powi(2) + (p.x[1] - 0.1).powi(2)).sqrt();
    let mean_z = |near: bool| {
        let z: Vec<f64> = ps.iter().filter(|p| (from_axis(p) < 0.02) == near).map(|p| p.x[2]).collect();
        z.iter().sum::<f64>() / z.len().max(1) as f64
    };
    assert!(mean_z(true) > mean_z(false) + 0.25 * r, "middle {} m, rim {} m", mean_z(true), mean_z(false));
    assert!(ps.iter().filter(|p| p.x[2] > 1.5 * r).count() >= 10, "hardly any sphere above the first layer");
    // the heap spread beyond the box it fell from
    let outside = ps.iter().filter(|p| (p.x[0] - 0.1).abs().max((p.x[1] - 0.1).abs()) > 0.03).count();
    println!(
        "DEM heap: highest centre {:.2} mm, mean height {:.2} mm within 20 mm of the axis and {:.2} mm further out, {} above the first layer, {outside} outside the box",
        1e3 * top,
        1e3 * mean_z(true),
        1e3 * mean_z(false),
        ps.iter().filter(|p| p.x[2] > 1.5 * r).count()
    );
    assert!(outside >= 10, "only {outside} spheres left the box they fell from");
}

/// A flat-bottomed 2D silo with an orifice of eight sphere diameters in the middle of its
/// floor: the spheres fall, pack and flow out through the orifice, and through nothing else,
/// without jamming (a jam needs orifices of only a few diameters).
#[test]
fn a_silo_drains_through_its_orifice() {
    let d = 0.005;
    let mesh = BlockMesh::new_2d(8, 12, [0.0, 0.0], [0.08, 0.12], d).build().unwrap();
    // the orifice: the floor's faces from x = 0.02 to 0.06 m
    let mesh = Arc::new(mesh.split_patch("ymin", "Orifice", |c| (c[0] - 0.04).abs() < 0.02).unwrap());
    assert_eq!(mesh.patch("Orifice").unwrap().len, 4);
    let grain = soft(1e7, 0.5, 0.5, 0.05);
    let dem = Dem { particles: grain.clone(), wall: grain, dry: true, ..Dem::default() };
    let fill = Injector { parcels: 120, shape: InjectorShape::Fill { min: [0.0; 3], max: [0.08, 0.12, d], settle: false }, ..Injector::point("Grain", [0.0; 3], d, 2500.0) };
    let mut c = dem_cloud(&mesh, dem, Coupling::OneWay, vec![fill], &["Orifice"]);
    let flow = uniform(&mesh, [0.0; 3], AIR, [0.0, -9.81, 0.0]);
    let dt = 0.01;
    let mut left = vec![];
    for k in 0..40 {
        c.release(&flow, f64::from(k) * dt, Some(dt));
        c.advance(&flow, dt);
        left.push(c.fates.boundaries.iter().map(|b| b.escaped.parcels).sum::<u64>());
    }
    assert_eq!(c.fates.injected.parcels, 120);
    let r = c.results(0.4, Some(&flow), (1.0, 1.0));
    let through = r.fates.boundaries.iter().find(|b| b.boundary == "Orifice").map_or(0, |b| b.escaped.parcels);
    println!("DEM silo 2D: {through} of 120 through the orifice in 0.4 s; out after each 0.05 s: {:?}", left.iter().skip(4).step_by(5).collect::<Vec<_>>());
    assert_eq!(through, *left.last().unwrap(), "they leave through the orifice only: {:?}", r.fates.boundaries);
    // (those on the floor beside the orifice stay: the dead zones of a flat-bottomed silo)
    assert!(through > 95, "only {through} of 120 left in 0.4 s");
    assert!(r.fates.lost == 0 && r.dem.as_ref().unwrap().wall_passes == 0);
    // the flow out did not stop half way: spheres left in each tenth of a second until the
    // silo was nearly empty
    for w in left.windows(10).step_by(10) {
        assert!(w[9] > w[0] || w[0] > 100, "{left:?}");
    }
}

/// Glass beads in a viscous liquid that flows up through them, two-way coupled. At a third of
/// their settling speed the bed floats: the drag carries its weight (less buoyancy) and the
/// walls carry nothing, as in a fluidised bed. At a hundredth of the speed at which a packed
/// bed lifts it stays put, and the walls carry what the drag does not.
#[test]
fn a_bed_floats_on_the_drag_of_an_upward_flow() {
    let mesh = Arc::new(BlockMesh::new([1, 1, 10], [0.0; 3], [0.008, 0.008, 0.08]).build().unwrap());
    let liquid = Fluid { density: 1000.0, viscosity: 0.1 };
    let (d, rho, n, g) = (0.002, 2500.0, 60, 9.81);
    // the settling speed of one bead (Stokes; Re about 0.6): 33 mm/s
    let settling = (rho - liquid.density) * g * d * d / (18.0 * liquid.viscosity);
    let weight = f64::from(n) * (rho - liquid.density) * PI * d * d * d / 6.0 * g;
    // the mean force of the flow on the beads and of the beads on the walls over the last
    // 0.1 s of 0.3 s, upwards, N
    let run = |u: f64, height: f64, settle: bool| -> (f64, f64) {
        let bead = soft(2e6, 0.5, 0.3, 0.0);
        let dem = Dem { particles: bead.clone(), wall: bead, ..Dem::default() };
        let fill = Injector { parcels: n, shape: InjectorShape::Fill { min: [0.0; 3], max: [0.008, 0.008, height], settle }, ..Injector::point("Bed", [0.0; 3], d, rho) };
        let mut c = dem_cloud(&mesh, dem, Coupling::TwoWay, vec![fill], &[]);
        let flow = uniform(&mesh, [0.0, 0.0, u], liquid, [0.0, 0.0, -g]);
        let dt = 0.005;
        let (mut drag, mut walls) = (0.0, 0.0);
        for k in 0..60 {
            c.release(&flow, f64::from(k) * dt, Some(dt));
            c.advance(&flow, dt);
            if k >= 40 {
                // the force the liquid gives the beads is what it loses, cell by cell
                drag -= c.source.iter().zip(mesh.cell_volumes()).map(|(s, v)| s[2] * v).sum::<f64>() / 20.0;
                let r = c.results(f64::from(k + 1) * dt, Some(&flow), (1.0, 1.0));
                walls -= r.dem.as_ref().unwrap().walls.iter().map(|w| w.force[2]).sum::<f64>() / 20.0;
            }
        }
        assert_eq!(c.dem.as_ref().unwrap().engine.particles.len(), n as usize);
        println!("DEM bed at {u:.3e} m/s: drag {:.4} and walls {:.4} of the buoyant weight, together {:.4}", drag / weight, walls / weight, (drag + walls) / weight);
        (drag, walls)
    };
    // loosely filled (a quarter solids, about where it floats) and floating
    let (drag, walls) = run(settling / 3.0, 0.016, false);
    assert!(close(drag, weight, 0.1), "the drag carries {drag} N of {weight} N");
    assert!(walls.abs() < 0.1 * weight, "the walls carry {walls} N of {weight} N");
    // settled into a packed bed, which a flow of about 1 mm/s would lift
    let (drag, walls) = run(settling / 3000.0, 0.03, true);
    assert!(drag > 0.0 && drag < 0.2 * weight, "the drag carries {drag} N of {weight} N");
    assert!(close(drag + walls, weight, 0.05), "the drag ({drag} N) and the walls ({walls} N) carry {} N of {weight} N", drag + walls);
}
