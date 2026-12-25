// SPDX-License-Identifier: AGPL-3.0-or-later
//! Particles that are written into a restart file and read back go on as if the run had never stopped, bit for
//! bit: where they are and how fast, their random numbers, what they have worn off the walls, the spheres' contacts.
//! `cargo test -p fluidcraft-particles --test restart`.

use fluidcraft_case::checkpoint::{Reader, Writer};
use fluidcraft_case::dem::{Dem, DemMaterial};
use fluidcraft_case::droplets::{Breakup, BreakupModel, Evaporation, Liquid};
use fluidcraft_case::erosion::{ErosionLaw, Restitution, WallMaterial};
use fluidcraft_case::film::Impingement;
use fluidcraft_case::particles::{Coupling, Injector, InjectorShape, ParticleBc, ParticleModel, SizeDistribution};
use fluidcraft_mesh::block::{BlockMesh, CellShape};
use fluidcraft_mesh::PolyMesh;
use fluidcraft_particles::erosion::WallWear;
use fluidcraft_particles::{CarrierFlow, Cloud, CloudSetup, Fluid, PatchRule};
use std::sync::Arc;

const AIR: Fluid = Fluid { density: 1.2, viscosity: 1.8e-5 };
const DT: f64 = 2e-3;

/// A duct 0.4 m long of cells that are no boxes.
fn duct() -> Arc<PolyMesh> {
    Arc::new(BlockMesh::new([8, 4, 4], [0.0; 3], [0.4, 0.1, 0.1]).shape(CellShape::Poly).distort(0.2).build().unwrap())
}

/// A turbulent stream along the duct at up to `speed`, fastest at half its height, that has picked up speed since
/// the last time step.
fn stream(mesh: &PolyMesh, speed: f64) -> CarrierFlow {
    let u: Vec<[f64; 3]> = mesh.cell_centres().iter().map(|x| [speed * x[2] * (0.1 - x[2]) / 0.0025, 0.05 * speed * (30.0 * x[0]).sin(), 0.0]).collect();
    let before: Vec<[f64; 3]> = u.iter().map(|u| u.map(|v| 0.99 * v)).collect();
    let n = mesh.n_cells();
    CarrierFlow::new(mesh, u, &vec![false; mesh.patches().len()], AIR, [0.0, 0.0, -9.81])
        .with_turbulence(vec![0.01 * speed * speed; n], vec![0.2 * speed.powi(3); n])
        .with_previous(&before, DT)
}

fn cloud(mesh: &Arc<PolyMesh>, model: ParticleModel, injectors: Vec<Injector>, bc: impl Fn(&str) -> ParticleBc) -> Cloud {
    let patches = mesh.patches().iter().map(|p| Some(PatchRule { boundary: p.name.clone(), bc: bc(&p.name) })).collect();
    let n = injectors.len();
    Cloud::new(mesh.clone(), CloudSetup { model, injectors, injector_patches: vec![vec![]; n], patches })
}

/// The ends let the particles out, the floor is `floor` and the rest a wall they bounce off.
fn ends_open(floor: ParticleBc) -> impl Fn(&str) -> ParticleBc {
    move |n| match n {
        "xmin" | "xmax" => ParticleBc::Escape,
        "zmin" => floor,
        _ => ParticleBc::Rebound { normal: 0.7, tangential: 0.9 },
    }
}

fn spray(name: &str, x: f64, speed: f64, d: f64, parcels: u32) -> Injector {
    Injector {
        shape: InjectorShape::Cone { position: [x, 0.05, 0.06], direction: [1.0, 0.0, -0.3], half_angle: 0.4, speed, radius: 0.002 },
        diameter: SizeDistribution::RosinRammler { size: d, spread: 3.0, min: 0.0, max: 0.0 },
        parcels,
        mass_flow: 0.01,
        ..Injector::point(name, [0.0; 3], d, 1000.0)
    }
}

/// Sand and dust in the stream, which they slow down; the sand wears the walls.
fn dust(mesh: &Arc<PolyMesh>) -> Cloud {
    let model = ParticleModel { coupling: Coupling::TwoWay, pressure_gradient: true, virtual_mass: true, saffman_lift: true, tracks_kept: 30, ..Default::default() };
    let sand = Injector { stop: 5.0 * DT, ..spray("Sand", 0.05, 20.0, 200e-6, 20) };
    let mut c = cloud(mesh, model, vec![sand, spray("Dust", 0.1, 2.0, 20e-6, 10)], ends_open(ParticleBc::Rebound { normal: 0.6, tangential: 0.8 }));
    let material = WallMaterial::preset("stainless_steel_316").unwrap();
    let wear = |p: &str| (!p.starts_with('x')).then(|| WallWear { law: ErosionLaw::Dnv, material: material.clone(), oka_k: 65.0, finnie_share: 0.5 });
    c.set_wear(mesh.patches().iter().map(|p| wear(&p.name)).collect(), Restitution::GrantTabakoff, "test".into());
    c
}

/// Water that breaks up, dries in hot air and splashes off a wet floor.
fn water(mesh: &Arc<PolyMesh>, model: BreakupModel) -> Cloud {
    let evaporation = Some(Evaporation { gas_temperature: 400.0, ..Default::default() });
    let model = ParticleModel { breakup: Some(Breakup { model, ..Default::default() }), evaporation, impingement: Some(Impingement::default()), ..Default::default() };
    let drops = Injector { liquid: Some(Liquid::water()), ..spray("Water", 0.02, 60.0, 300e-6, 15) };
    cloud(mesh, model, vec![drops], ends_open(ParticleBc::Film))
}

/// Spheres that lie in a heap, touch and roll while more fall on them, in a stream that carries some away.
fn spheres(mesh: &Arc<PolyMesh>) -> Cloud {
    let soft = DemMaterial { name: "Soft".into(), young: 1e6, poisson: 0.25, restitution: 0.5, friction: 0.5, rolling: 0.05 };
    let model = ParticleModel {
        coupling: Coupling::TwoWay,
        dem: Some(Dem { particles: soft.clone(), wall: soft, ..Dem::default() }),
        dispersion: false,
        tracks_kept: 20,
        ..Default::default()
    };
    let heap =
        Injector { parcels: 100, shape: InjectorShape::Fill { min: [0.1, 0.02, 0.0], max: [0.14, 0.08, 0.07], settle: true }, ..Injector::point("Heap", [0.0; 3], 0.009, 200.0) };
    let falling = Injector {
        shape: InjectorShape::Point { position: [0.12, 0.05, 0.09], velocity: [1.0, 0.0, -2.0] },
        diameter: SizeDistribution::RosinRammler { size: 0.005, spread: 4.0, min: 0.003, max: 0.007 },
        mass_flow: 0.004,
        ..Injector::point("Falling", [0.0; 3], 0.005, 200.0)
    };
    cloud(mesh, model, vec![heap, falling], ends_open(ParticleBc::ELASTIC))
}

/// One time step: step `k` of the run.
fn step(c: &mut Cloud, flow: &CarrierFlow, k: usize) {
    c.release(flow, k as f64 * DT, Some(DT));
    // the floor is wet where a film would be
    let m = c.tracker.mesh();
    let ni = m.n_internal_faces();
    let floor = m.patch("zmin").unwrap().faces();
    let wet = (ni..m.n_faces()).map(|f| floor.contains(&f) && f % 2 == 0).collect();
    c.set_wet(wet);
    c.advance(flow, DT);
}

/// All that a run gets from the cloud, to the last digit.
fn all(c: &Cloud, flow: &CarrierFlow) -> String {
    let results = c.results(1.0, Some(flow), (10.0, 0.1));
    format!("{results:?} {:?} {:?} {:?} {:?} {:?}", c.source, c.vapour, c.heat, c.film_hits, c.dem.as_ref().map(|d| d.csv()))
}

fn saved(c: &Cloud) -> Reader {
    let mut w = Writer::new();
    c.save(&mut w);
    Reader::new(w.finish()).unwrap()
}

#[test]
fn particles_go_on_as_if_the_run_had_not_stopped() {
    let mesh = duct();
    // what it is, the speed of the air, and how the cloud starts
    type Kind<'a> = (&'a str, f64, Box<dyn Fn() -> Cloud + 'a>);
    let kinds: [Kind; 4] = [
        ("sand that wears the walls", 10.0, Box::new(|| dust(&mesh))),
        ("drops that burst", 40.0, Box::new(|| water(&mesh, BreakupModel::Tab))),
        ("drops that are stripped", 10.0, Box::new(|| water(&mesh, BreakupModel::KhRt))),
        ("spheres that touch", 5.0, Box::new(|| spheres(&mesh))),
    ];
    for (name, speed, build) in &kinds {
        let flow = stream(&mesh, *speed);
        let (stop, end) = (8, 14);
        let mut whole = build();
        (0..end).for_each(|k| step(&mut whole, &flow, k));
        let mut first = build();
        (0..stop).for_each(|k| step(&mut first, &flow, k));
        let r = first.results(0.0, Some(&flow), (10.0, 0.1));
        // something of everything has happened by then
        let worn = r.erosion.as_ref().map(|e| e.boundaries.iter().map(|b| b.impacts).sum::<u64>());
        let drops = r.droplets.as_ref().map(|d| (d.breakups, d.children, r.fates.evaporated.mass > 0.0, r.fates.impacts.is_some()));
        let touching = r.dem.as_ref().map(|d| (d.contacts, d.wall_contacts));
        println!("{name}: {} in the flow at the stop, {}; impacts {worn:?}, drops {drops:?}, contacts {touching:?}", r.parcels.len(), r.fates.summary());
        assert!(
            r.parcels.len() > 10 && !r.tracks.is_empty() && worn != Some(0) && drops.is_none_or(|d| d.0 > 0 && d.2 && d.3) && touching.is_none_or(|t| t.0 > 10 && t.1 > 10),
            "{name}: nothing to see here"
        );
        let mut second = build();
        assert_eq!(second.load(&mut saved(&first)).unwrap(), None, "{name}");
        (stop..end).for_each(|k| step(&mut second, &flow, k));
        assert!(all(&whole, &flow) == all(&second, &flow), "{name}: the run that was stopped went on otherwise");
        // before, a run that went on had lost its particles
        let mut empty = build();
        (stop..end).for_each(|k| step(&mut empty, &flow, k));
        assert!(all(&whole, &flow) != all(&empty, &flow), "{name}: nothing to see here");
    }
}

/// Between the stop and the start one injector goes, another comes and the third moves in the list.
#[test]
fn particles_follow_their_injector_by_its_name() {
    let mesh = duct();
    let flow = stream(&mesh, 5.0);
    let mut c = dust(&mesh);
    (0..3).for_each(|k| step(&mut c, &flow, k));
    let of = |c: &Cloud, name: &str| {
        let k = c.setup().injectors.iter().position(|i| i.name == name).unwrap() as u32;
        c.parcels.iter().filter(|p| p.injector == k).map(|p| p.id).collect::<Vec<_>>()
    };
    let (sand, dusty) = (of(&c, "Sand"), of(&c, "Dust"));
    let mut now = cloud(&mesh, c.setup().model.clone(), vec![spray("Pepper", 0.1, 1.0, 50e-6, 5), spray("Dust", 0.1, 2.0, 20e-6, 10)], ends_open(ParticleBc::Stick));
    let note = now.load(&mut saved(&c)).unwrap().unwrap();
    assert_eq!(note, format!("{} particles in the restart file are of injectors that the case no longer has, and were left out", sand.len()));
    assert!(!sand.is_empty() && of(&now, "Dust") == dusty && of(&now, "Pepper").is_empty());
    assert!(now.results(0.0, None, (1.0, 1.0)).tracks.iter().all(|t| t.injector == 1));
    step(&mut now, &flow, 3);

    let mut c = spheres(&mesh);
    (0..3).for_each(|k| step(&mut c, &flow, k));
    let mut injectors = c.setup().injectors.clone();
    let count = |c: &Cloud, k: u32| c.dem.as_ref().unwrap().engine.particles.iter().filter(|p| p.injector == k).count();
    let (heap, falling) = (count(&c, 0), count(&c, 1));
    injectors.reverse();
    let mut now = cloud(&mesh, c.setup().model.clone(), injectors, ends_open(ParticleBc::ELASTIC));
    assert_eq!(now.load(&mut saved(&c)).unwrap(), None);
    assert!(falling > 0 && (count(&now, 1), count(&now, 0)) == (heap, falling));
    // the box is not filled a second time
    step(&mut now, &flow, 3);
    assert_eq!(count(&now, 1), heap);
}

#[test]
fn a_file_without_the_particles_says_so() {
    let mesh = duct();
    let flow = stream(&mesh, 5.0);
    let mut c = dust(&mesh);
    step(&mut c, &flow, 0);
    // a file from before the particles were kept
    let mut now = dust(&mesh);
    let old = now.load(&mut Reader::new(Writer::new().finish()).unwrap()).unwrap().unwrap();
    assert!(old.contains("no particles in flight"), "{old}");
    // the spheres of a run that no longer lets them touch
    let mut touching = spheres(&mesh);
    step(&mut touching, &flow, 0);
    let other = now.load(&mut saved(&touching)).unwrap().unwrap();
    assert!(other.contains("switched on or off"), "{other}");
    // a mesh that is not theirs
    let small = Arc::new(BlockMesh::new([2, 2, 2], [0.0; 3], [0.4, 0.1, 0.1]).build().unwrap());
    let wrong = dust(&small).load(&mut saved(&c)).unwrap_err().to_string();
    assert!(wrong.contains("another mesh"), "{wrong}");
    assert!(now.parcels.is_empty());
}
