// SPDX-License-Identifier: AGPL-3.0-or-later
//! The liquid film's heat, evaporation and icing on a plate against exact solutions and hand
//! calculations ([`fluidcraft_fv::film::heat`]), the quick runs of the validation cases
//! `film-heated-wall`, `film-evaporation-plate`, `film-icing-messinger` and
//! `film-sea-spray-icing-vessel`: conduction through the film in series with the gas, the
//! Chilton–Colburn evaporation rate, the Messinger freezing fraction (glaze) and surface
//! temperature (rime), and sea spray freezing below fresh water's freezing point while keeping
//! its salt. The gas over the film is given (its temperature, heat transfer coefficient and
//! vapour), so each answer is known exactly.

use fluidcraft_case::droplets::Liquid;
use fluidcraft_case::film_heat::{self as fh, IceProperties, IcingPoint};
use fluidcraft_fv::film::heat::{HeatSettings, Icing, WallHeat};
use fluidcraft_fv::film::{Beyond, FilmLiquid, FilmMesh, FilmRun};
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::PatchKind;

const SIDES: [&str; 4] = ["xmin", "xmax", "ymin", "ymax"];

/// A plate of `nx` × 1 faces over [0, 0.2] × [0, 0.1] m, open at x = 0.2 m when `open`.
fn plate(nx: usize, open: bool) -> FilmMesh {
    let mesh = BlockMesh::new([nx, 1, 1], [0.0; 3], [0.2, 0.1, 0.01]).side(4, "plate", PatchKind::Wall).build().unwrap();
    let marks: Vec<Option<u16>> = mesh.patches().iter().map(|p| (p.name == "plate").then_some(0)).collect();
    let beyond: Vec<Beyond> = mesh.patches().iter().map(|p| if open && p.name == "xmax" { Beyond::Open(1) } else { Beyond::Closed }).collect();
    FilmMesh::new(&mesh, &marks, vec!["plate".into()], &beyond, SIDES.iter().map(|s| s.to_string()).collect())
}

/// The gas over the film: temperature K, heat transfer coefficient W/(m² K), mass transfer
/// coefficient m/s, vapour density kg/m³.
#[derive(Clone, Copy)]
struct Gas {
    t: f64,
    h: f64,
    hm: f64,
    vapour: f64,
}

/// A water film (specific heat 4218 J/(kg K), Myers's) at `t0` K on `mesh` under `gravity`
/// with its heat on: `wall` under it, `gas` over every face.
fn film(mesh: FilmMesh, gravity: [f64; 3], t0: f64, wall: WallHeat, gas: Gas, evaporation: bool, icing: Option<Icing>) -> FilmRun {
    let mut run = FilmRun::new(mesh, FilmLiquid { temperature: t0, ..FilmLiquid::water() }, gravity);
    let mut s = HeatSettings::water(1);
    s.liquid.specific_heat = 4218.0;
    s.liquid.temperature = t0;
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

/// The film's heat now less what its budget says it should hold, J.
fn heat_imbalance(run: &FilmRun) -> f64 {
    let b = &run.thermal.as_ref().unwrap().budget;
    run.stored_heat() - (b.initial + b.brought - b.left + b.wall + b.gas - b.vapour - b.ice)
}

fn icing(salinity: f64) -> Icing {
    Icing { ice: IceProperties::default(), salinity, entrapment: fh::BRINE_ENTRAPMENT, duration: fh::ICING_DURATION }
}

/// Water 0.01 kg/(m² s) at −10 °C landing at 15 m/s in air at −10 °C, h_g = 50 W/(m² K).
fn icing_point(salinity: f64) -> IcingPoint {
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
        liquid: Liquid { specific_heat: 4218.0, ..Liquid::water() },
        salinity,
        brine_entrapment: fh::BRINE_ENTRAPMENT,
        ice: IceProperties::default(),
    }
}

/// The droplets of `p` landing head on all over the film (steady rates).
fn rain(run: &mut FilmRun, p: &IcingPoint) {
    let hits: Vec<(usize, f64, [f64; 3], f64)> = (0..run.n_cells())
        .map(|c| {
            let m = p.water * run.mesh.area[c];
            (c, m, [0.0, 0.0, -m * p.water_speed], p.water_temperature)
        })
        .collect();
    run.set_rates(&hits);
}

#[test]
fn heated_wall_film_conducts_in_series_with_the_gas() {
    // 1 mm of still water on a wall held at 330 K under gas at 290 K, h_g = 25 W/(m² K), k =
    // 0.6 W/(m K): q = 40 / (h/k + 1/h_g) = 960 W/m², the film's middle at T_w − q h/(2k) =
    // 329.2 K, its surface at T_g + q/h_g = 328.4 K
    let gas = Gas { t: 290.0, h: 25.0, hm: 0.0, vapour: 0.0 };
    let mut run = film(plate(2, false), [0.0; 3], 283.15, WallHeat::Temperature(330.0), gas, false, None);
    run.set_thickness(|_| 1e-3);
    let e0 = run.stored_heat();
    for _ in 0..5 {
        run.advance(1e5);
    }
    let q: f64 = 40.0 / (1e-3 / 0.6 + 1.0 / 25.0);
    assert!((q - 960.0).abs() < 1e-9);
    let th = run.thermal.as_ref().unwrap();
    for (t, ts) in run.temperature().iter().zip(&th.surface) {
        assert!((t - 329.2).abs() < 1e-9, "film {t} K");
        assert!((ts - 328.4).abs() < 1e-9, "surface {ts} K");
    }
    assert!(heat_imbalance(&run).abs() < 1e-12 * e0, "{}", heat_imbalance(&run));
    // what the wall gives over a step at steady state is q A, and the gas takes it
    let w0 = run.thermal.as_ref().unwrap().budget.wall;
    run.advance(10.0);
    let qa = (run.thermal.as_ref().unwrap().budget.wall - w0) / 10.0;
    assert!((qa - 960.0 * run.mesh.total_area()).abs() < 1e-9 * qa, "{qa}");
}

#[test]
fn film_evaporates_at_the_chilton_colburn_rate() {
    // a film on a wall at 300 K under dry air at 300 K, h_g = 20 W/(m² K): h_m = h_g/(ρ c_p
    // Le^(2/3)) with ρ c_p = 1.2 · 1005 J/(m³ K), Le = 0.87; ṁ″ = h_m ρ_v,s(T_s)
    let hm = fh::mass_transfer_coefficient(20.0, 1.2 * 1005.0, 0.87);
    let gas = Gas { t: 300.0, h: 20.0, hm, vapour: 0.0 };
    let mut run = film(plate(2, false), [0.0; 3], 300.0, WallHeat::Temperature(300.0), gas, true, None);
    run.set_thickness(|_| 1e-3);
    let (m0, area) = (run.mass(), run.mesh.total_area());
    let water = Liquid::water();
    let mut rates = (0.0, 0.0);
    for _ in 0..40 {
        let m = run.mass();
        run.advance(5.0);
        let ts = run.thermal.as_ref().unwrap().surface[0];
        rates = ((m - run.mass()) / (5.0 * area), hm * fh::vapour_density(fh::liquid_vapour_pressure(&water, ts, 0.0), ts, water.molar_mass));
    }
    assert!((rates.0 - rates.1).abs() < 1e-7 * rates.1, "{rates:?}");
    // the latent heat cools the film below the wall and the air
    let th = run.thermal.as_ref().unwrap();
    assert!(th.surface[0] < 300.0 && th.budget.wall > 0.0 && th.budget.gas > 0.0);
    // the mass that left is the vapour, the heat it took is in the budget
    assert!((m0 - run.mass() - th.budget.evaporated).abs() < 1e-12 * m0);
    assert!(heat_imbalance(&run).abs() < 1e-11 * run.stored_heat());
}

#[test]
fn messinger_freezing_fraction_and_rime_surface_temperature() {
    // glaze: a plate tilted so the water that does not freeze runs off its open edge; its first
    // face takes only the droplets and freezes Messinger's share of them, at the freezing point
    let p = icing_point(0.0);
    let by_hand = fh::messinger(&p);
    assert_eq!(by_hand.regime, fh::IceRegime::Glaze);
    // n = (h (T_m − T_a) + ṁ c_w (T_m − T_d) − ṁ V²/2) / (ṁ L_f) by hand
    let n = (50.0 * 10.0 + 0.01 * 4218.0 * 10.0 - 0.01 * 15.0 * 15.0 / 2.0) / (0.01 * fh::FUSION_HEAT);
    assert!((by_hand.freezing_fraction - n).abs() < 1e-12, "{} {n}", by_hand.freezing_fraction);
    let gas = Gas { t: 263.15, h: 50.0, hm: 0.0, vapour: 0.0 };
    let tilt = 0.3f64;
    let g = [9.81 * tilt.sin(), 0.0, -9.81 * tilt.cos()];
    let mut run = film(plate(3, true), g, 263.15, WallHeat::Adiabatic, gas, false, Some(icing(0.0)));
    rain(&mut run, &p);
    for _ in 0..10 {
        run.advance(0.2);
    }
    let th = run.thermal.as_ref().unwrap();
    assert!((th.freezing_fraction[0] - n).abs() < 1e-9, "{} {n}", th.freezing_fraction[0]);
    assert!((run.temperature()[0] - 273.15).abs() < 1e-9);
    assert!(!th.rime[0] && (th.thickness[0] * fh::GLAZE_DENSITY - th.ice[0]).abs() < 1e-12);
    // further down the runback arrives too: less of what reaches a face freezes there
    assert!(th.freezing_fraction[2] < th.freezing_fraction[0]);
    assert!(heat_imbalance(&run).abs() < 1e-11 * th.budget.brought);

    // rime: at −40 °C with less water all of it freezes where it lands, its surface below the
    // freezing point at Messinger's balance with the ice's sensible heat
    let p = IcingPoint { air_temperature: 233.15, water_temperature: 233.15, water: 0.002, ..icing_point(0.0) };
    let by_hand = fh::messinger(&p);
    assert_eq!(by_hand.regime, fh::IceRegime::Rime);
    let gas = Gas { t: 233.15, ..gas };
    let mut run = film(plate(2, true), [0.0, 0.0, -9.81], 233.15, WallHeat::Adiabatic, gas, false, Some(icing(0.0)));
    rain(&mut run, &p);
    for _ in 0..20 {
        run.advance(0.5);
    }
    let th = run.thermal.as_ref().unwrap();
    assert_eq!(run.mass(), 0.0, "no water stays");
    let ice: f64 = (0..run.n_cells()).map(|c| th.ice[c] * run.mesh.area[c]).sum();
    assert!((ice - run.budget.deposited).abs() < 1e-12 * ice, "rime ice is the water that landed");
    for c in 0..run.n_cells() {
        assert!(th.rime[c] && th.freezing_fraction[c] == 1.0);
        assert!((th.surface[c] - by_hand.surface_temperature).abs() < 1e-6, "{} {}", th.surface[c], by_hand.surface_temperature);
    }
}

/// Myers's (2001) example of ice on an aircraft, the numbers of his Table 1, in air at `ta` K:
/// 90 m/s, 1 g/m³ of water of which 0.55 lands, h = 500 W/(m² K), the wall held at the air's
/// temperature. The film runs in steps of `dt` s until water first stays on the ice, or for
/// `end` s: the time (s) and the ice's thickness (m) then.
///
/// He lets evaporation take heat but no water, and draws the vapour pressure as a straight line:
/// 11 m/s · 27.03 Pa/K · (T − T_a) W/m², which is heat the air takes. `takes_water`: the
/// program's own evaporation instead, with the transfer coefficient that takes as much heat at
/// the freezing point; the water that evaporates is then not there to freeze.
fn glaze_in_myers_example(ta: f64, dt: f64, end: f64, takes_water: bool) -> Option<(f64, f64)> {
    let (speed, htc, evaporation) = (90.0, 500.0, 11.0 * 27.03);
    let p = IcingPoint { water: 0.55 * 1e-3 * speed, water_temperature: ta, water_speed: speed, ..icing_point(0.0) };
    let water = Liquid::water();
    let vapour = |t: f64| fh::vapour_density(fh::liquid_vapour_pressure(&water, t, 0.0), t, water.molar_mass);
    let hm = evaporation * (273.15 - ta) / (fh::latent_heat(&water, 273.15) * (vapour(273.15) - vapour(ta)));
    let gas = if takes_water { Gas { t: ta, h: htc, hm, vapour: vapour(ta) } } else { Gas { t: ta, h: htc + evaporation, hm: 0.0, vapour: 0.0 } };
    let mut run = film(plate(2, true), [0.0, 0.0, -9.81], ta, WallHeat::Temperature(ta), gas, takes_water, Some(icing(0.0)));
    // what the air heats itself where it is stopped, c_a = 1014 J/(kg K); he gives no recovery
    // factor, so a turbulent boundary layer's
    let kinetic = htc * fh::kinetic_heating(speed, 1014.0, fh::recovery_factor(0.71, true));
    run.thermal.as_mut().unwrap().recovery = kinetic / gas.h;
    rain(&mut run, &p);
    for i in 1..=(end / dt).round() as usize {
        run.advance(dt);
        let th = run.thermal.as_ref().unwrap();
        if !th.rime[0] {
            return Some((i as f64 * dt, th.thickness[0]));
        }
    }
    None
}

#[test]
fn rime_turns_to_glaze_when_myers_says() {
    // Myers's text: 45.86 s and 2.58 mm in air at 263.15 K, 7.95 s and 0.45 mm at 270 K
    for (ta, dt, time, thickness) in [(263.15, 0.1, 45.86, 2.58e-3), (270.0, 0.02, 7.95, 0.45e-3)] {
        let (t, b) = glaze_in_myers_example(ta, dt, 100.0, false).unwrap();
        println!("air at {ta} K: glaze after {t:.2} s on {:.3} mm of ice (Myers: {time} s, {:.2} mm)", 1e3 * b, 1e3 * thickness);
        assert!((t / time - 1.0).abs() < 0.01 && (b / thickness - 1.0).abs() < 0.01, "{t} s, {b} m");
        // the water that evaporates cannot freeze: with less of it the ice can be thicker
        let (tw, bw) = glaze_in_myers_example(ta, dt, 100.0, true).unwrap();
        println!("  and with the water that evaporates gone: {tw:.2} s, {:.3} mm", 1e3 * bw);
        assert!(tw >= t && tw < 1.07 * time && bw >= b && bw < 1.05 * thickness, "{tw} s, {bw} m");
    }
    // and none at all in air colder than 254.76 K, however thick the ice
    let warm = glaze_in_myers_example(255.0, 1.0, 7200.0, false).unwrap();
    println!("air at 255 K: glaze after {:.0} s on {:.0} mm of ice", warm.0, 1e3 * warm.1);
    assert!(glaze_in_myers_example(254.5, 1.0, 7200.0, false).is_none());
}

#[test]
fn sea_spray_freezes_below_fresh_water_and_keeps_its_salt() {
    // sea water of 35 g/kg on a closed plate: the brine stays and grows saltier as ice forms
    let p = icing_point(fh::SEA_SALINITY);
    let gas = Gas { t: 263.15, h: 50.0, hm: 0.0, vapour: 0.0 };
    let mut run = film(plate(2, false), [0.0, 0.0, -9.81], 263.15, WallHeat::Adiabatic, gas, false, Some(icing(fh::SEA_SALINITY)));
    rain(&mut run, &p);
    for _ in 0..40 {
        run.advance(0.5);
    }
    let th = run.thermal.as_ref().unwrap();
    // the sea water's freezing point is 1.92 K below fresh water's (UNESCO 1983); the brine
    // left on the plate is saltier still, and freezes lower
    let sea = fh::freezing_point(273.15, fh::SEA_SALINITY);
    assert!((273.15 - sea - 1.9223).abs() < 1e-3, "{sea}");
    let t = run.temperature()[0];
    assert!(t < sea, "{t}");
    assert!(th.ice[0] > 0.0);
    // the salt that came is in the brine and in the ice
    let salt: f64 = th.salt.iter().sum::<f64>() + th.ice_salt.iter().sum::<f64>();
    let came = run.budget.deposited * fh::SEA_SALINITY / 1000.0;
    assert!((salt - came).abs() < 1e-12 * came, "{salt} {came}");
    assert!(heat_imbalance(&run).abs() < 1e-11 * th.budget.brought);
}
