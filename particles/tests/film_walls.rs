// SPDX-License-Identifier: AGPL-3.0-or-later
//! Droplets sprayed onto a wall with a liquid film (wall condition Film): every droplet that
//! reaches the plate hands its liquid to the film, so the liquid the film gets is the droplets'
//! mass, steady and in time; with the Bai–Gosman regimes the film gets what does not splash off.
//! `cargo test -p fluidcraft-particles --profile fast --test film_walls`.

use fluidcraft_case::droplets::Liquid;
use fluidcraft_case::film::Impingement;
use fluidcraft_case::particles::{Injector, InjectorShape, ParticleBc, ParticleModel, SizeDistribution};
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_particles::{CarrierFlow, Cloud, CloudSetup, Fluid, PatchRule};
use std::sync::Arc;

/// A spray of water droplets straight down onto the floor of a box of still air: the floor is a
/// film wall, the sides let the droplets out.
fn spray(speed: f64, impingement: Option<Impingement>) -> (Cloud, CarrierFlow) {
    let mesh = Arc::new(BlockMesh::new([4, 4, 4], [0.0; 3], [0.2, 0.2, 0.2]).build().unwrap());
    let air = Fluid { density: 1.2, viscosity: 1.8e-5 };
    let flow = CarrierFlow::new(&mesh, vec![[0.0; 3]; mesh.n_cells()], &vec![false; mesh.patches().len()], air, [0.0, 0.0, -9.81]);
    let model = ParticleModel { dispersion: false, impingement, ..ParticleModel::default() };
    let inj = Injector {
        shape: InjectorShape::Cone { position: [0.1, 0.1, 0.15], direction: [0.0, 0.0, -1.0], half_angle: 0.2, speed, radius: 0.005 },
        diameter: SizeDistribution::RosinRammler { size: 100e-6, spread: 3.0, min: 0.0, max: 0.0 },
        parcels: 200,
        mass_flow: 0.01,
        liquid: Some(Liquid::water()),
        ..Injector::point("Spray", [0.0; 3], 1e-4, 998.2)
    };
    let patches = mesh
        .patches()
        .iter()
        .map(|p| {
            let bc = if p.name == "zmin" { ParticleBc::Film } else { ParticleBc::Escape };
            Some(PatchRule { boundary: p.name.clone(), bc })
        })
        .collect();
    (Cloud::new(mesh, CloudSetup { model, injectors: vec![inj], injector_patches: vec![vec![]], patches }), flow)
}

fn film_mass(c: &Cloud) -> f64 {
    c.film_hits.iter().map(|h| h.mass).sum()
}

#[test]
fn deposited_liquid_is_the_droplets_mass() {
    // steady: every parcel's mass flow ends in the film
    let (mut c, flow) = spray(5.0, None);
    c.track_steady(&flow);
    let r = c.results(0.0, Some(&flow), (5.0, 0.2));
    let floor = r.fates.boundaries.iter().find(|b| b.boundary == "zmin").expect("the floor's fates");
    assert!((floor.film.mass - 0.01).abs() < 1e-12, "{:?}", r.fates);
    assert!((film_mass(&c) - floor.film.mass).abs() < 1e-15);
    assert!(r.fates.impacts.is_none());
    // the hits are on floor faces, and carry the droplets' downward momentum
    let mesh = c.tracker.mesh();
    let floor_patch = mesh.patch("zmin").unwrap();
    for h in &c.film_hits {
        assert!(floor_patch.faces().contains(&(h.face as usize)));
        assert!(h.momentum[2] < 0.0);
        assert!(h.temperature > 0.0);
    }
    assert!(r.fates.summary().contains("into liquid films"), "{}", r.fates.summary());
    // in time: what reached the film over the steps is the mass that ended there
    let (mut t, flow) = spray(5.0, None);
    let mut total = 0.0;
    for k in 0..40 {
        t.release(&flow, k as f64 * 0.005, Some(0.005));
        t.advance(&flow, 0.005);
        total += film_mass(&t);
    }
    let r = t.results(0.2, Some(&flow), (5.0, 0.2));
    let floor = r.fates.boundaries.iter().find(|b| b.boundary == "zmin").unwrap();
    assert!(floor.film.mass > 0.0, "{:?}", r.fates);
    assert!((total - floor.film.mass).abs() <= 1e-12 * total);
}

#[test]
fn splashing_droplets_give_the_film_what_stays() {
    // 100 µm droplets at 30 m/s: We ≈ 1200, above the dry splash threshold ≈ 520
    let (mut c, flow) = spray(30.0, Some(Impingement::default()));
    c.track_steady(&flow);
    let r = c.results(0.0, Some(&flow), (30.0, 0.2));
    let i = r.fates.impacts.clone().expect("the regimes counted");
    assert!(i.splash > 0, "{i:?}");
    // the film gets what did not splash off; the splashed droplets leave through the sides or
    // land again; the fates account for all of it
    assert!((film_mass(&c) - i.film_mass).abs() <= 1e-12 * film_mass(&c));
    assert!(i.splashed_mass > 0.0);
    let floor = r.fates.boundaries.iter().find(|b| b.boundary == "zmin").unwrap();
    assert!((floor.film.mass - film_mass(&c)).abs() <= 1e-12 * film_mass(&c));
    let escaped: f64 = r.fates.boundaries.iter().map(|b| b.escaped.mass).sum();
    assert!((floor.film.mass + escaped + r.fates.in_flow.mass - 0.01).abs() < 1e-12, "{:?}", r.fates);
    // slow droplets on a dry wall stick (adhesion)
    let (mut c, flow) = spray(2.0, Some(Impingement::default()));
    c.track_steady(&flow);
    let i = c.results(0.0, Some(&flow), (2.0, 0.2)).fates.impacts.unwrap();
    assert!(i.adhesion > 0 && i.splash == 0 && i.rebound == 0, "{i:?}");
}
