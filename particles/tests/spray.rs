// SPDX-License-Identifier: AGPL-3.0-or-later
//! Quick checks of wall erosion, droplet breakup and evaporation in a cloud, on small meshes,
//! and of single droplets (the quick runs of the validation cases `erosion-elbow-sand`,
//! `droplet-evaporation-single` and `droplet-breakup-regimes`).
//! `cargo test -p fluidcraft-particles --test spray`.

use fluidcraft_case::droplets::{Breakup, BreakupModel, Evaporation, Liquid};
use fluidcraft_case::erosion::{ErosionLaw, Restitution, WallMaterial};
use fluidcraft_case::particles::{Injector, InjectorShape, ParticleBc, ParticleModel, ParticleResults};
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::PolyMesh;
use fluidcraft_particles::erosion::WallWear;
use fluidcraft_particles::{CarrierFlow, Cloud, CloudSetup, Fluid, PatchRule};
use std::sync::Arc;

const AIR: Fluid = Fluid { density: 1.2, viscosity: 1.8e-5 };

fn cloud(mesh: &Arc<PolyMesh>, model: ParticleModel, injectors: Vec<Injector>, bc: impl Fn(&str) -> ParticleBc) -> Cloud {
    let patches = mesh.patches().iter().map(|p| Some(PatchRule { boundary: p.name.clone(), bc: bc(&p.name) })).collect();
    let n = injectors.len();
    Cloud::new(mesh.clone(), CloudSetup { model, injectors, injector_patches: vec![vec![]; n], patches })
}

fn uniform(mesh: &PolyMesh, u: [f64; 3], g: [f64; 3]) -> CarrierFlow {
    CarrierFlow::new(mesh, vec![u; mesh.n_cells()], &vec![false; mesh.patches().len()], AIR, g)
}

fn one(x: [f64; 3], v: [f64; 3], d: f64, rho: f64) -> Injector {
    Injector { shape: InjectorShape::Point { position: x, velocity: v }, parcels: 1, mass_flow: 0.01, ..Injector::point("Sand", x, d, rho) }
}

fn wear(mesh: &PolyMesh, law: ErosionLaw, on: &[&str]) -> Vec<Option<WallWear>> {
    let material = WallMaterial::preset("stainless_steel_316").unwrap();
    mesh.patches().iter().map(|p| on.contains(&p.name.as_str()).then(|| WallWear { law, material: material.clone(), oka_k: 65.0, finnie_share: 0.5 })).collect()
}

/// One sand grain hits the floor head on and at 30°: the floor loses the erosion ratio of each
/// law at the impact speed and angle times the mass flow, and the face's rate and thinning
/// follow from its area and the wall's density.
#[test]
fn single_impacts_erode_as_the_laws_say() {
    let mesh = Arc::new(BlockMesh::new([2, 2, 2], [0.0; 3], [0.1; 3]).build().unwrap());
    let still = uniform(&mesh, [0.0; 3], [0.0; 3]);
    let (u, d) = (20.0, 300e-6);
    for law in [ErosionLaw::Dnv, ErosionLaw::Oka, ErosionLaw::Finnie] {
        for deg in [30.0f64, 90.0] {
            let a = deg.to_radians();
            let inj = one([0.02, 0.05, 0.02], [u * a.cos(), 0.0, -u * a.sin()], d, 2650.0);
            let mut c = cloud(&mesh, ParticleModel { dispersion: false, ..Default::default() }, vec![inj], |n| if n == "zmin" { ParticleBc::Stick } else { ParticleBc::Escape });
            let w = wear(&mesh, law, &["zmin"]);
            let ww = w.iter().flatten().next().unwrap().clone();
            c.set_wear(w, Restitution::Boundary, "test".into());
            c.track_steady(&still);
            let r = c.results(0.0, Some(&still), (u, 0.1));
            let e = r.erosion.as_ref().unwrap();
            let b = e.boundaries.iter().find(|b| b.boundary == "zmin").unwrap_or_else(|| panic!("{law:?} {deg}: {e:?}"));
            assert_eq!(b.impacts, 1);
            assert!((b.mean_angle - deg).abs() < 1e-6, "{}", b.mean_angle);
            // drag slows it by a few per cent on the way
            assert!(b.mean_speed < u && b.mean_speed > 0.95 * u, "{}", b.mean_speed);
            let want = ww.ratio(b.mean_speed, a, d) * 0.01;
            assert!((b.mass_rate - want).abs() <= 1e-9 * want.max(1e-30), "{law:?} {deg}: {} vs {want}", b.mass_rate);
            let f = &b.faces[0];
            let area = 0.05 * 0.05;
            assert!((f.rate - want / area).abs() <= 1e-9 * (want / area).max(1e-30));
            assert!((f.thinning - f.rate / 7990.0 * 1000.0 * 3.155_76e7).abs() <= 1e-9 * f.thinning.max(1e-30));
            if law == ErosionLaw::Finnie && deg == 90.0 {
                assert!(b.mass_rate.abs() < 1e-20);
            } else {
                assert!(b.mass_rate > 0.0);
            }
        }
    }
}

/// A spray along the axis of a square duct erodes its four walls alike.
#[test]
fn erosion_map_of_a_symmetric_spray_is_symmetric() {
    let mesh = Arc::new(BlockMesh::new([8, 4, 4], [0.0; 3], [0.8, 0.2, 0.2]).build().unwrap());
    let flow = uniform(&mesh, [5.0, 0.0, 0.0], [0.0; 3]);
    let inj = Injector {
        shape: InjectorShape::Cone { position: [0.05, 0.1, 0.1], direction: [1.0, 0.0, 0.0], half_angle: 0.35, speed: 10.0, radius: 0.0 },
        parcels: 4000,
        mass_flow: 0.1,
        ..Injector::point("Sand", [0.0; 3], 100e-6, 2650.0)
    };
    let mut c = cloud(&mesh, ParticleModel { dispersion: false, ..Default::default() }, vec![inj], |n| if n.starts_with('x') { ParticleBc::Escape } else { ParticleBc::ELASTIC });
    let walls = ["ymin", "ymax", "zmin", "zmax"];
    c.set_wear(wear(&mesh, ErosionLaw::Dnv, &walls), Restitution::GrantTabakoff, "test".into());
    c.track_steady(&flow);
    let r = c.results(0.0, Some(&flow), (5.0, 0.2));
    let e = r.erosion.unwrap();
    let rates: Vec<f64> = walls.iter().map(|w| e.boundaries.iter().find(|b| b.boundary == *w).map_or(0.0, |b| b.mass_rate)).collect();
    let mean = rates.iter().sum::<f64>() / 4.0;
    assert!(mean > 0.0);
    for (w, r) in walls.iter().zip(&rates) {
        assert!((r / mean - 1.0).abs() < 0.1, "{w}: {r} vs {mean} ({rates:?})");
    }
    // where along the duct: the erosion's centre on each wall at the same distance
    let centre = |w: &str| {
        let b = e.boundaries.iter().find(|b| b.boundary == w).unwrap();
        let fc = mesh.face_centres();
        b.faces.iter().map(|f| f.rate * fc[f.face as usize][0]).sum::<f64>() / b.faces.iter().map(|f| f.rate).sum::<f64>()
    };
    let x0 = centre("ymin");
    for w in walls {
        assert!((centre(w) - x0).abs() < 0.03, "{w}: {} vs {x0}", centre(w));
    }
}

fn water_spray(speed: f64, d: f64, parcels: u32) -> Injector {
    Injector {
        shape: InjectorShape::Cone { position: [0.01, 0.05, 0.05], direction: [1.0, 0.0, 0.0], half_angle: 0.05, speed, radius: 0.0 },
        parcels,
        mass_flow: 0.002,
        liquid: Some(Liquid::water()),
        ..Injector::point("Water", [0.0; 3], d, 998.0)
    }
}

/// Mass in, mass out: injected = escaped + stuck + still in the flow + evaporated.
fn balance(r: &ParticleResults) -> f64 {
    let f = &r.fates;
    let out: f64 = f.boundaries.iter().map(|b| b.escaped.mass + b.stuck.mass).sum::<f64>() + f.in_flow.mass + f.evaporated.mass;
    (out - f.injected.mass) / f.injected.mass
}

/// KH-RT: fast water drops are stripped and shattered into smaller ones; child parcels carry the
/// stripped mass, and the mass of the spray is kept exactly.
#[test]
fn kh_rt_children_keep_the_mass() {
    let mesh = Arc::new(BlockMesh::new([8, 2, 2], [0.0; 3], [0.4, 0.1, 0.1]).build().unwrap());
    let still = uniform(&mesh, [0.0; 3], [0.0; 3]);
    let model = ParticleModel { dispersion: false, breakup: Some(Breakup { model: BreakupModel::KhRt, ..Default::default() }), ..Default::default() };
    let mut c = cloud(&mesh, model, vec![water_spray(120.0, 200e-6, 50)], |_| ParticleBc::Escape);
    c.track_steady(&still);
    let r = c.results(0.0, Some(&still), (120.0, 0.4));
    let dr = r.droplets.as_ref().unwrap();
    assert!(dr.breakups > 0 && dr.children > 0, "{dr:?}");
    assert!(dr.final_d32 < 0.5 * dr.injected_d32, "{} {}", dr.final_d32, dr.injected_d32);
    assert!(balance(&r).abs() < 1e-12, "{}", balance(&r));
    // the parcel limit holds: at most ten parcels per one released
    let ended = r.fates.boundaries.iter().map(|b| b.escaped.parcels + b.stuck.parcels).sum::<u64>() + r.fates.in_flow.parcels;
    assert!(ended <= 500 && ended > 50, "{ended}");
    assert!(r.tracks.iter().all(|t| t.weber.len() == t.points.len() && !t.weber.is_empty()));
}

/// TAB: 1 mm water drops break up in a 35 m/s stream (We 20), not in a 10 m/s one (We 1.6).
#[test]
fn tab_breaks_drops_above_the_critical_weber_number() {
    let mesh = Arc::new(BlockMesh::new([8, 2, 2], [0.0; 3], [0.4, 0.1, 0.1]).build().unwrap());
    let model = ParticleModel { dispersion: false, breakup: Some(Breakup::default()), ..Default::default() };
    let breakups = |u: f64| {
        let flow = uniform(&mesh, [u, 0.0, 0.0], [0.0; 3]);
        let mut c = cloud(&mesh, model.clone(), vec![water_spray(0.0, 1e-3, 20)], |_| ParticleBc::Escape);
        c.track_steady(&flow);
        let r = c.results(0.0, Some(&flow), (u, 0.4));
        assert!(balance(&r).abs() < 1e-12);
        r.droplets.unwrap().breakups
    };
    assert_eq!(breakups(10.0), 0);
    assert!(breakups(35.0) >= 20);
}

/// An evaporating drop in hot dry air: it vanishes, all its mass goes into the cells as vapour,
/// it cools the gas, and its track records its shrinking diameter and its temperature.
#[test]
fn evaporated_mass_goes_into_the_cells() {
    let mesh = Arc::new(BlockMesh::new([2, 2, 2], [0.0; 3], [0.1; 3]).build().unwrap());
    let still = uniform(&mesh, [0.0; 3], [0.0, 0.0, -9.81]);
    let model = ParticleModel { dispersion: false, evaporation: Some(Evaporation { gas_temperature: 400.0, ..Default::default() }), ..Default::default() };
    let inj = Injector { liquid: Some(Liquid::water()), mass_flow: 1e-6, ..one([0.05, 0.05, 0.08], [0.0; 3], 20e-6, 998.0) };
    let mut c = cloud(&mesh, model, vec![inj], |_| ParticleBc::Stick);
    c.track_steady(&still);
    let r = c.results(0.0, Some(&still), (1.0, 0.1));
    assert_eq!(r.fates.evaporated.parcels, 1, "{:?}", r.fates);
    assert!((r.fates.evaporated.mass / 1e-6 - 1.0).abs() < 1e-9, "{}", r.fates.evaporated.mass);
    assert!(balance(&r).abs() < 1e-9);
    let vol = mesh.cell_volumes();
    let vapour: f64 = c.vapour.iter().zip(vol.iter()).map(|(s, v)| s * v).sum();
    assert!((vapour / 1e-6 - 1.0).abs() < 1e-9, "{vapour}");
    let heat: f64 = c.heat.iter().zip(vol.iter()).map(|(s, v)| s * v).sum();
    // the gas gives the latent heat (and the warming) of the water: about 2.4 kJ per gram
    assert!(heat > 2.0e6 * 1e-6 && heat < 3.0e6 * 1e-6, "{heat}");
    let t = &r.tracks[0];
    assert!(!t.temperature.is_empty() && t.diameters.len() == t.points.len());
    assert!(t.fate == "evaporated", "{}", t.fate);
    let dr = r.droplets.unwrap();
    assert!((dr.evaporated / 1e-6 - 1.0).abs() < 1e-9);
    assert!(!dr.vapour.is_empty());
}

/// A single water droplet (validation case `droplet-evaporation-single`): in still, dry air at
/// 500 K, once warmed to its equilibrium temperature, its d² falls linearly at the rate
/// K = 8 ρ_g D ln(1 + B_M) / ρ_l of the d² law; in air at 20 °C and 50 % humidity, with the
/// Lewis number 1, it settles at the wet-bulb temperature, 13.7 °C (Stull 2011, Eq. 1).
#[test]
fn a_water_droplet_follows_the_d2_law_and_settles_at_the_wet_bulb_temperature() {
    use fluidcraft_case::droplets::vapour_mass_fraction;
    use fluidcraft_particles::droplet::{boiling_point, Film, GasField};
    // a droplet of diameter d0 at 20 °C, at rest: its diameter and temperature after `warm`
    // seconds and after a further 0.2 s
    let film = |w: &Liquid, gas: &GasField, t_gas: f64, y_gas: f64, d0: f64, warm: f64| -> (f64, f64, f64, f64) {
        let f = Film { liquid: w, rho_l: 998.0, rho_g: AIR.density, mu_g: AIR.viscosity, gas, t_gas, y_gas, t_boil: boiling_point(w, gas.pressure), film: true };
        let (mut d, mut t) = (d0, 293.15);
        f.advance(&mut d, &mut t, 0.0, warm);
        let (d1, t1) = (d, t);
        f.advance(&mut d, &mut t, 0.0, 0.2);
        (d1, t1, d, t)
    };
    let w = Liquid::water();
    let hot = GasField::air(500.0, 0.0);
    let (d1, t1, d2, t2) = film(&w, &hot, 500.0, 0.0, 200e-6, 0.7);
    let slope = (d1 * d1 - d2 * d2) / 0.2;
    assert!((t2 - t1).abs() < 0.02, "{t1} {t2}");
    let ys = vapour_mass_fraction(w.vapour_pressure.at(t2), hot.pressure, w.molar_mass, hot.molar_mass);
    let k = 8.0 * AIR.density * w.diffusivity_at(t2 + (500.0 - t2) / 3.0, hot.pressure) * (1.0 + ys / (1.0 - ys)).ln() / 998.0;
    println!("d2 law: slope {slope:.4e} m²/s, formula {k:.4e} m²/s, droplet at {:.2} °C", t2 - 273.15);
    assert!((slope / k - 1.0).abs() < 0.01, "{slope} vs {k}");

    let mut w = Liquid::water();
    let room = GasField::air(293.15, 0.5);
    // Le = k / (ρ c_p D) = 1 at the film temperature
    w.diffusivity = room.conductivity / (AIR.density * room.specific_heat) / (290.0f64 / 298.15).powf(1.75);
    let (_, y) = room.at(0, &w);
    // 50 µm: heating time about 0.03 s, so 0.5 s settles it
    let (_, _, _, t) = film(&w, &room, 293.15, y, 50e-6, 0.3);
    println!("wet bulb: {:.2} °C (psychrometric 13.7 °C)", t - 273.15);
    assert!((t - 273.15 - 13.7).abs() < 0.5, "{t}");
}

/// Breakup sets in at the critical Weber number (validation case `droplet-breakup-regimes`):
/// a 1 mm water drop suddenly in a gas stream, TAB from rest, only oscillates at We = 10 and
/// breaks within its first oscillation at We = 14 (TAB's critical value is 12, as Pilch and
/// Erdman's at low Ohnesorge numbers); KH-RT strips small droplets off a 200 µm drop at
/// 150 m/s (We ≈ 74, the stripping regime).
#[test]
fn breakup_starts_at_the_critical_weber_number() {
    use fluidcraft_particles::droplet::{kh_rt_step, tab_step};
    let w = Liquid::water();
    let d = 1e-3;
    let speed = |we: f64| (we * w.surface_tension / (AIR.density * d)).sqrt();
    let period = 2.0 * std::f64::consts::PI / (8.0 * w.surface_tension / (998.0 * (0.5 * d).powi(3))).sqrt();
    let h = period / 200.0;
    let breaks = |we: f64, steps: usize| {
        let (mut y, mut yd) = (0.0, 0.0);
        (0..steps).find(|_| tab_step(&mut y, &mut yd, d, speed(we), h, AIR.density, &w, 998.0).is_some())
    };
    assert_eq!(breaks(10.0, 2000), None);
    let k = breaks(14.0, 2000).expect("breaks at We 14");
    assert!(k < 200, "{k}");
    let mut rt = 0.0;
    let s = kh_rt_step(200e-6, 150.0, 0.0, 1e-5, &mut rt, AIR.density, 998.0, &w, 40.0, 0.1);
    let child = s.child.expect("strips at We 74");
    assert!(child < s.d && s.d < 200e-6, "{s:?}");
}
