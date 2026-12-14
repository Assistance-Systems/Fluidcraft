// SPDX-License-Identifier: AGPL-3.0-or-later
//! The film's heat, evaporation and icing against exact solutions and hand calculations: steady
//! conduction through a film on a heated wall, Chilton–Colburn evaporation, the Messinger
//! freezing fraction (with Myers's substrate and sea spray), rime ice that is the water that
//! landed; the film's mass, salt and heat budgets closed to round-off.

use super::heat::{Gas, HeatSettings, Icing, WallHeat};
use super::*;
use fluidcraft_case::film_heat::{self as fh, IceProperties, IcingPoint};
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::{PatchKind, PolyMesh};

const SIDES: [&str; 4] = ["xmin", "xmax", "ymin", "ymax"];

fn film_on(mesh: &PolyMesh, open: [bool; 4]) -> FilmMesh {
    let marks: Vec<Option<u16>> = mesh.patches().iter().map(|p| (p.name == "plate").then_some(0)).collect();
    let beyond: Vec<Beyond> = mesh
        .patches()
        .iter()
        .map(|p| match SIDES.iter().position(|s| *s == p.name) {
            Some(k) if open[k] => Beyond::Open(k as u16),
            _ => Beyond::Closed,
        })
        .collect();
    FilmMesh::new(mesh, &marks, vec!["plate".into()], &beyond, SIDES.iter().map(|s| s.to_string()).collect())
}

/// A plate of `nx` × `ny` cells over [0, 0.2] × [0, 0.1], open where `open` says.
fn plate(nx: usize, ny: usize, open: [bool; 4]) -> FilmMesh {
    let mesh = BlockMesh::new([nx, ny, 1], [0.0, 0.0, 0.0], [0.2, 0.1, 0.01]).side(4, "plate", PatchKind::Wall).build().unwrap();
    film_on(&mesh, open)
}

/// A water film (specific heat 4218 J/(kg K), Myers's) on `mesh` under `gravity`, with its heat
/// on: `wall` under it, the gas `gas` over every cell.
fn heated(mesh: FilmMesh, gravity: V3, wall: WallHeat, gas: Gas, evaporation: bool, icing: Option<Icing>) -> FilmRun {
    let liquid = FilmLiquid { temperature: 283.15, ..FilmLiquid::water() };
    let mut run = FilmRun::new(mesh, liquid, gravity);
    let mut s = HeatSettings::water(1);
    s.liquid.specific_heat = 4218.0;
    s.liquid.temperature = 283.15;
    s.evaporation = evaporation;
    s.icing = icing;
    s.walls = vec![wall];
    run.attach_heat(s);
    let th = run.thermal.as_mut().unwrap();
    th.gas_t.iter_mut().for_each(|t| *t = gas.t);
    th.htc.iter_mut().for_each(|h| *h = gas.h);
    th.mass_transfer.iter_mut().for_each(|h| *h = gas.hm);
    th.vapour.iter_mut().for_each(|v| *v = gas.vapour);
    run
}

fn fresh_icing() -> Icing {
    Icing { ice: IceProperties::default(), salinity: 0.0, entrapment: fh::BRINE_ENTRAPMENT, duration: fh::ICING_DURATION }
}

/// The film's heat now less what its budget says it should hold, J.
fn heat_imbalance(run: &FilmRun) -> f64 {
    let b = &run.thermal.as_ref().unwrap().budget;
    run.stored_heat() - (b.initial + b.brought - b.left + b.wall + b.gas - b.vapour - b.ice)
}

/// Liquid in the film less what its budget says, kg.
fn mass_imbalance(run: &FilmRun) -> f64 {
    let b = &run.thermal.as_ref().unwrap().budget;
    run.mass() - (run.budget.expected() - b.evaporated - b.frozen)
}

#[test]
fn heated_wall_film_conducts_its_steady_heat_exactly() {
    // a still film 1 mm thick on a wall at 330 K under gas at 290 K, h_g = 25 W/(m² K):
    // q = (T_w − T_g) / (h/k + 1/h_g) = 40 / (1e-3/0.6 + 0.04) W/m², the film's middle at
    // T_w − q h/(2k), its surface at T_g + q/h_g
    let gas = Gas { t: 290.0, h: 25.0, hm: 0.0, vapour: 0.0 };
    let mut run = heated(plate(2, 2, [false; 4]), [0.0; 3], WallHeat::Temperature(330.0), gas, false, None);
    let h = 1e-3;
    run.set_thickness(|_| h);
    let e0 = run.stored_heat();
    // long steps of the implicit scheme land on the steady state: each takes the distance to it
    // down by m c_w / (m c_w + G Δt) (3e-5 here)
    for _ in 0..5 {
        assert_eq!(run.advance(1e5), 1, "a still film takes the step at once");
    }
    let k = 0.6;
    let q = 40.0 / (h / k + 1.0 / 25.0);
    let t = run.temperature();
    let ts = run.thermal.as_ref().unwrap().surface.clone();
    for c in 0..run.n_cells() {
        assert!((t[c] - (330.0 - q * h / (2.0 * k))).abs() < 1e-9, "film {} K", t[c]);
        assert!((ts[c] - (290.0 + q / 25.0)).abs() < 1e-9, "surface {} K", ts[c]);
    }
    // its heat budget closes to round-off
    assert!(heat_imbalance(&run).abs() < 1e-12 * e0, "{}", heat_imbalance(&run));
    // at steady state the wall gives what the gas takes: the next step's flows are q A
    let b0 = run.thermal.as_ref().unwrap().budget.clone();
    run.advance(10.0);
    let b = &run.thermal.as_ref().unwrap().budget;
    let area = run.mesh.total_area();
    assert!(((b.wall - b0.wall) / 10.0 - q * area).abs() < 1e-9 * q * area, "{}", (b.wall - b0.wall) / 10.0);
    assert!(((b.gas - b0.gas) / 10.0 + q * area).abs() < 1e-9 * q * area);
    // a flux wall passes its flux, an adiabatic one none: the film then takes the gas's
    // temperature
    let mut adiabatic = heated(plate(1, 1, [false; 4]), [0.0; 3], WallHeat::Adiabatic, gas, false, None);
    adiabatic.set_thickness(|_| h);
    for _ in 0..5 {
        adiabatic.advance(1e5);
    }
    assert!((adiabatic.temperature()[0] - 290.0).abs() < 1e-9);
    let mut flux = heated(plate(1, 1, [false; 4]), [0.0; 3], WallHeat::Flux(500.0), gas, false, None);
    flux.set_thickness(|_| h);
    for _ in 0..5 {
        flux.advance(1e5);
    }
    assert!((flux.thermal.as_ref().unwrap().surface[0] - (290.0 + 500.0 / 25.0)).abs() < 1e-9);
}

#[test]
fn film_evaporates_at_the_chilton_colburn_rate() {
    // a film 1 mm thick on a wall at 300 K evaporating into dry air at 300 K: h_g = 20 W/(m² K),
    // h_m = h_g / (ρ c_p Le^(2/3)) (air: ρ c_p = 1.2 · 1005, Le = 0.87)
    let hm = fh::mass_transfer_coefficient(20.0, 1.2 * 1005.0, 0.87);
    let gas = Gas { t: 300.0, h: 20.0, hm, vapour: 0.0 };
    let mut run = heated(plate(2, 1, [false; 4]), [0.0; 3], WallHeat::Temperature(300.0), gas, true, None);
    run.set_thickness(|_| 1e-3);
    let m0 = run.mass();
    let area = run.mesh.total_area();
    let liquid = run.thermal.as_ref().unwrap().settings.liquid.clone();
    let mut last = (0.0, 0.0);
    for _ in 0..40 {
        let m = run.mass();
        run.advance(5.0);
        let ts = run.thermal.as_ref().unwrap().surface[0];
        last = ((m - run.mass()) / (5.0 * area), hm * fh::vapour_density(fh::liquid_vapour_pressure(&liquid, ts, 0.0), ts, liquid.molar_mass));
    }
    // the film loses ṁ″ = h_m ρ_v,s(T_s) (dry air), but for the linearisation of ρ_v,s about the
    // last step's surface temperature, which moves as the film thins
    assert!((last.0 - last.1).abs() < 1e-7 * last.1, "{last:?}");
    // the latent heat cools it below the wall: the wall feeds it
    let th = run.thermal.as_ref().unwrap();
    assert!(th.surface[0] < 300.0 && th.budget.wall > 0.0);
    // its mass and heat budgets close to round-off
    assert!((th.budget.evaporated - (m0 - run.mass())).abs() < 1e-12 * m0);
    assert!(mass_imbalance(&run).abs() < 1e-12 * m0, "{}", mass_imbalance(&run));
    assert!(heat_imbalance(&run).abs() < 1e-11 * th.budget.initial, "{}", heat_imbalance(&run));
    // the field shows the rate
    assert!((th.evaporation_rate[0] - last.0).abs() < 1e-6 * last.0);
}

#[test]
fn dried_film_stops_evaporating() {
    // 10 µm on a hot wall in dry air: it dries out, then nothing more leaves
    let gas = Gas { t: 300.0, h: 30.0, hm: 0.03, vapour: 0.0 };
    let mut run = heated(plate(1, 1, [false; 4]), [0.0; 3], WallHeat::Temperature(350.0), gas, true, None);
    run.set_thickness(|_| 1e-5);
    let m0 = run.mass();
    for _ in 0..20 {
        run.advance(1.0);
    }
    assert_eq!(run.mass(), 0.0);
    let th = run.thermal.as_ref().unwrap();
    assert!((th.budget.evaporated - m0).abs() < 1e-15, "{} {m0}", th.budget.evaporated);
    assert_eq!(th.evaporation_rate[0], 0.0, "a dry wall does not evaporate");
    // the dry wall's surface is the wall's temperature
    assert_eq!(th.surface[0], 350.0);
    assert!(heat_imbalance(&run).abs() < 1e-9 * th.budget.initial.abs().max(1.0), "{}", heat_imbalance(&run));
}

/// The hand calculation of [`fluidcraft_case::film_heat::messinger`]'s test: water at −10 °C
/// landing at 0.01 kg/(m² s) and 15 m/s in air at −10 °C, h = 50 W/(m² K).
fn icing_point() -> IcingPoint {
    IcingPoint {
        water: 0.01,
        water_temperature: 263.15,
        water_speed: 15.0,
        air_temperature: 263.15,
        kinetic_heating: 0.0,
        htc: 50.0,
        mass_transfer: 0.0,
        vapour_density: 0.0,
        substrate: None,
        liquid: fluidcraft_case::droplets::Liquid { specific_heat: 4218.0, ..fluidcraft_case::droplets::Liquid::water() },
        salinity: 0.0,
        brine_entrapment: fh::BRINE_ENTRAPMENT,
        ice: IceProperties::default(),
    }
}

/// Droplets of `p` landing head on, all over the plate (steady rates: kg/s, momentum N, K).
fn rain(run: &mut FilmRun, p: &IcingPoint) {
    let hits: Vec<(usize, f64, V3, f64)> = (0..run.n_cells())
        .map(|c| {
            let m = p.water * run.mesh.area[c];
            (c, m, [0.0, 0.0, -m * p.water_speed], p.water_temperature)
        })
        .collect();
    run.set_rates(&hits);
}

#[test]
fn glaze_freezes_the_messinger_fraction() {
    let p = icing_point();
    let by_hand = fh::messinger(&p);
    assert_eq!(by_hand.regime, fh::IceRegime::Glaze);
    // a plate tilted so that the water that does not freeze runs off its open lower edge
    let gas = Gas { t: p.air_temperature, h: p.htc, hm: 0.0, vapour: 0.0 };
    let theta = 0.3f64;
    let g = [9.81 * theta.sin(), 0.0, -9.81 * theta.cos()];
    let mut run = heated(plate(3, 1, [false, true, false, false]), g, WallHeat::Adiabatic, gas, false, Some(fresh_icing()));
    run.liquid.temperature = 263.15;
    rain(&mut run, &p);
    for _ in 0..10 {
        run.advance(0.2);
    }
    let th = run.thermal.as_ref().unwrap();
    // the first cell takes only the droplets: it freezes Messinger's share of them
    let n = th.freezing_fraction[0];
    assert!((n - by_hand.freezing_fraction).abs() < 1e-9, "{n} {}", by_hand.freezing_fraction);
    assert!((th.ice_rate[0] - by_hand.ice_rate).abs() < 1e-9 * by_hand.ice_rate);
    // the water stays at the freezing point, the ice is glaze
    assert!((run.temperature()[0] - 273.15).abs() < 1e-9);
    assert!(!th.rime[0] && th.ice[0] > 0.0);
    // the cells below take the runback too: they freeze less of what reaches them
    assert!(th.freezing_fraction[2] < n);
    assert!(mass_imbalance(&run).abs() < 1e-12 * run.budget.deposited, "{}", mass_imbalance(&run));
    assert!(heat_imbalance(&run).abs() < 1e-11 * th.budget.brought, "{}", heat_imbalance(&run));
    // the ice is the glaze density's thickness
    assert!((th.thickness[0] * fh::GLAZE_DENSITY - th.ice[0]).abs() < 1e-12);
}

#[test]
fn glaze_with_evaporation_and_myers_substrate_matches_messinger() {
    // in a steady run the ice keeps its starting thickness for the conduction: 2 cm on a wall at
    // −5 °C, and the film evaporates into air saturated at −10 °C
    let rho_v = |t: f64| fh::vapour_density(fh::liquid_vapour_pressure(&fluidcraft_case::droplets::Liquid::water(), t, 0.0), t, fh::WATER_MOLAR_MASS);
    let b0 = 2e-2;
    let p = IcingPoint { mass_transfer: 0.04, vapour_density: rho_v(263.15), substrate: Some((fh::ICE_CONDUCTIVITY / b0, 268.15)), ..icing_point() };
    let by_hand = fh::messinger(&p);
    assert_eq!(by_hand.regime, fh::IceRegime::Glaze, "{by_hand:?}");
    let gas = Gas { t: p.air_temperature, h: p.htc, hm: p.mass_transfer, vapour: p.vapour_density };
    let theta = 0.3f64;
    let g = [9.81 * theta.sin(), 0.0, -9.81 * theta.cos()];
    let mut run = heated(plate(1, 1, [false, true, false, false]), g, WallHeat::Temperature(268.15), gas, true, Some(fresh_icing()));
    run.liquid.temperature = 263.15;
    run.set_initial_ice(0, b0);
    rain(&mut run, &p);
    run.settle_steps = 400_000;
    assert!(run.settle(), "{:?}", run.notes);
    let th = run.thermal.as_ref().unwrap();
    assert!((th.freezing_fraction[0] - by_hand.freezing_fraction).abs() < 1e-9, "{} {}", th.freezing_fraction[0], by_hand.freezing_fraction);
    assert!((th.evaporation_rate[0] - by_hand.evaporation_rate).abs() < 1e-9 * by_hand.evaporation_rate.abs().max(1e-12));
    // after the icing's hour at the settled rate
    let grown = by_hand.ice_rate * fh::ICING_DURATION;
    assert!((th.ice[0] - (b0 * fh::GLAZE_DENSITY + grown)).abs() < 1e-6 * grown, "{}", th.ice[0]);
    let r = run.results(0.0);
    let h = r.heat.unwrap();
    // the settled budget closes to the settling's tolerance (the film's heat relative to 0 K
    // changes as little as its liquid does)
    assert!(h.steady && h.imbalance().abs() < 1e-4 * h.brought, "{h:?}");
}

#[test]
fn rime_ice_is_the_water_that_landed() {
    // at −40 °C all of the water freezes where it lands (no evaporation: none sublimates)
    let p = IcingPoint { air_temperature: 233.15, water_temperature: 233.15, water: 0.002, ..icing_point() };
    let by_hand = fh::messinger(&p);
    assert_eq!(by_hand.regime, fh::IceRegime::Rime);
    let gas = Gas { t: p.air_temperature, h: p.htc, hm: 0.0, vapour: 0.0 };
    let mut run = heated(plate(2, 2, [true; 4]), [0.0, 0.0, -9.81], WallHeat::Adiabatic, gas, false, Some(fresh_icing()));
    run.liquid.temperature = 233.15;
    rain(&mut run, &p);
    for _ in 0..20 {
        run.advance(0.5);
    }
    let th = run.thermal.as_ref().unwrap();
    let ice: f64 = (0..run.n_cells()).map(|c| th.ice[c] * run.mesh.area[c]).sum();
    assert_eq!(run.mass(), 0.0, "no water stays");
    assert!((ice - run.budget.deposited).abs() < 1e-12 * ice, "{ice} {}", run.budget.deposited);
    for c in 0..run.n_cells() {
        assert!(th.rime[c] && th.freezing_fraction[c] == 1.0);
        assert!((th.surface[c] - by_hand.surface_temperature).abs() < 1e-6, "{} {}", th.surface[c], by_hand.surface_temperature);
        assert!((th.thickness[c] * fh::RIME_DENSITY - th.ice[c]).abs() < 1e-12);
    }
    assert!(heat_imbalance(&run).abs() < 1e-11 * th.budget.brought, "{}", heat_imbalance(&run));
}

#[test]
fn sea_spray_freezes_lower_and_keeps_its_salt() {
    let p = IcingPoint { salinity: fh::SEA_SALINITY, ..icing_point() };
    let by_hand = fh::messinger(&p);
    let gas = Gas { t: p.air_temperature, h: p.htc, hm: 0.0, vapour: 0.0 };
    // a closed plate: the brine stays on it
    let mut run = heated(plate(2, 1, [false; 4]), [0.0, 0.0, -9.81], WallHeat::Adiabatic, gas, false, Some(Icing { salinity: fh::SEA_SALINITY, ..fresh_icing() }));
    run.liquid.temperature = 263.15;
    rain(&mut run, &p);
    run.advance(0.05);
    let th = run.thermal.as_ref().unwrap();
    // at first the brine is the spray's: the first steps freeze about Messinger's share at the
    // sea water's freezing point
    assert!(th.freezing_fraction[0] > 0.5 * by_hand.freezing_fraction && th.freezing_fraction[0] < 1.0, "{}", th.freezing_fraction[0]);
    for _ in 0..40 {
        run.advance(0.5);
    }
    let th = run.thermal.as_ref().unwrap();
    // the brine left grows saltier and freezes lower
    let t = run.temperature()[0];
    assert!(t < fh::freezing_point(273.15, fh::SEA_SALINITY), "{t}");
    // the salt that came is in the brine and the ice
    let salt: f64 = th.salt.iter().sum::<f64>() + th.ice_salt.iter().sum::<f64>();
    let came = run.budget.deposited * fh::SEA_SALINITY / 1000.0;
    assert!((salt - came).abs() < 1e-12 * came, "{salt} {came}");
    assert!(mass_imbalance(&run).abs() < 1e-12 * run.budget.deposited);
    assert!(heat_imbalance(&run).abs() < 1e-11 * th.budget.brought);
}

#[test]
fn warm_wall_melts_the_ice() {
    // 1 mm of ice on a wall at 280 K under air at 275 K: it melts, and the water runs off
    let gas = Gas { t: 275.0, h: 20.0, hm: 0.0, vapour: 0.0 };
    let mut run = heated(plate(1, 1, [false; 4]), [0.0, 0.0, -9.81], WallHeat::Temperature(280.0), gas, false, Some(fresh_icing()));
    run.set_initial_ice(0, 1e-3);
    let ice0 = run.thermal.as_ref().unwrap().ice[0];
    for _ in 0..50 {
        run.advance(10.0);
    }
    let th = run.thermal.as_ref().unwrap();
    assert!(th.ice[0] < ice0, "{} {ice0}", th.ice[0]);
    assert!(run.mass() > 0.0);
    assert!((run.mass() + th.ice[0] * run.mesh.area[0] - ice0 * run.mesh.area[0]).abs() < 1e-12 * ice0);
    assert!(heat_imbalance(&run).abs() < 1e-9 * th.budget.wall.abs().max(1.0), "{}", heat_imbalance(&run));
}

#[test]
fn checkpoint_keeps_the_ice() {
    let p = icing_point();
    let gas = Gas { t: p.air_temperature, h: p.htc, hm: 0.0, vapour: 0.0 };
    let mut run = heated(plate(2, 1, [false; 4]), [0.0, 0.0, -9.81], WallHeat::Adiabatic, gas, false, Some(fresh_icing()));
    rain(&mut run, &p);
    run.advance(1.0);
    let mut w = Writer::new();
    run.save(&mut w);
    let mut again = heated(plate(2, 1, [false; 4]), [0.0, 0.0, -9.81], WallHeat::Adiabatic, gas, false, Some(fresh_icing()));
    let mut r = Reader::new(w.finish()).unwrap();
    again.load(&mut r).unwrap();
    let (a, b) = (run.thermal.as_ref().unwrap(), again.thermal.as_ref().unwrap());
    assert_eq!(a.ice, b.ice);
    assert_eq!(a.thickness, b.thickness);
    assert_eq!(a.budget, b.budget);
}
