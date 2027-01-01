// SPDX-License-Identifier: AGPL-3.0-or-later
//! A case that solves the heat of its flow though nothing in it is warmer or colder than the rest, for `bp.heat.nothing_warmer`.

use fluidcraft::case::Case;
use fluidcraft_case::setup::{Boundary, Continuum, EquationOfState, Phases, Region, ThermalBc};
use fluidcraft_case::solid::{Solid, SolidBc};
use fluidcraft_case::zones::ZoneModel;

/// Whether all of `r`, the case's only region, stays at the temperature its physics `p` starts with: no boundary, solid or model
/// brings heat in or takes it out, and none has another temperature. False where that is not certain.
pub(super) fn stays_even(c: &Case, p: &Continuum, r: &Region) -> bool {
    let Some(start) = p.energy.as_ref().filter(|e| e.radiation.is_none()).map(|e| e.initial_temperature) else { return false };
    let same = |t: f64| (t - start).abs() < 1e-6;
    let boundary = |b: &Boundary| {
        b.functions.is_empty()
            && match b.heat_condition() {
                None | Some(ThermalBc::Adiabatic) => true,
                Some(ThermalBc::Temperature { value } | ThermalBc::Convection { ambient: value, .. }) => same(value),
                Some(ThermalBc::HeatFlux { value }) => value == 0.0,
            }
    };
    let condition = |b: SolidBc| match b {
        SolidBc::Adiabatic => true,
        SolidBc::Temperature { value } | SolidBc::Convection { ambient: value, .. } => same(value),
        SolidBc::HeatFlux { value } => value == 0.0,
    };
    let solid = |x: &Solid| !x.makes_heat() && x.initial_temperature.is_none_or(same) && x.boundaries.iter().map(|b| b.condition).chain(x.outside).all(condition);
    // a temperature or a heat that follows a table or a parameter is meant to be another one
    let given = |f: &str| ["thermal", "temperature", "heat", "ambient"].iter().any(|k| f.contains(k));
    // what takes up or gives off heat in the flow itself (leaves cool the air)
    let models = [
        matches!(p.phases, Phases::FreeSurface { .. }),
        p.equation_of_state != EquationOfState::ConstantDensity,
        p.species.is_some(),
        !p.fires.is_empty(),
        p.solar.is_some(),
        p.evaporation.is_some(),
        p.particles.is_some(),
        p.cavitation.is_some(),
        p.multiphase.is_some(),
        p.mixture.is_some(),
        p.ventilation.is_some(),
        r.zones.iter().any(|z| matches!(z.model, ZoneModel::Vegetation(_))),
    ];
    c.setup.regions.len() == 1 && !models.contains(&true) && !c.bindings.iter().any(|b| given(&b.field)) && r.boundaries.iter().all(boundary) && c.setup.solids.iter().all(solid)
}

#[cfg(test)]
mod tests {
    use super::*;
    use fluidcraft_case::radiation::{Radiation, RadiationModel};
    use fluidcraft_case::setup::Energy;
    use fluidcraft_case::solid::HeatSource;

    /// A change of the case, for a list of them.
    type Change = fn(&mut Case);

    /// Heat changes nothing where all has one temperature, whatever it is set by, and does as soon as one of them is another.
    #[test]
    fn a_case_with_one_temperature_stays_at_it() {
        let case = |change: Change| {
            let mut c = Case::default();
            c.setup.physics.0[0].energy = Some(Energy::at(293.15));
            change(&mut c);
            c
        };
        let even = |change: Change| {
            let c = case(change);
            let (p, r) = (c.setup.physics.get(0).unwrap(), c.setup.regions.get(0).unwrap());
            stays_even(&c, p, r)
        };
        fn wall(c: &mut Case, t: ThermalBc) {
            let b = &mut c.setup.regions.0[0].boundaries;
            let i = b.find("Part surface").unwrap();
            b.get_mut(i).unwrap().thermal = Some(t);
        }
        fn block(c: &mut Case, change: fn(&mut Solid)) {
            let mut s = Solid::part("Block", "Part", "Copper");
            change(&mut s);
            c.setup.solids.add(s);
        }
        let same: [(&str, Change); 6] = [
            ("nothing set", |_| {}),
            ("a wall at the same temperature", |c| wall(c, ThermalBc::Temperature { value: 293.15 })),
            ("a wall that gives no heat", |c| wall(c, ThermalBc::HeatFlux { value: 0.0 })),
            ("air outside the wall at the same temperature", |c| wall(c, ThermalBc::Convection { htc: 10.0, ambient: 293.15 })),
            ("a solid without heat", |c| block(c, |_| {})),
            ("gravity on warmer air, where there is none", |c| c.setup.physics.0[0].energy.as_mut().unwrap().buoyancy = true),
        ];
        for (what, change) in same {
            assert!(even(change), "{what}");
        }
        let other: [(&str, Change); 9] = [
            ("no heat is solved", |c| c.setup.physics.0[0].energy = None),
            ("a warm wall", |c| wall(c, ThermalBc::Temperature { value: 303.15 })),
            ("a wall that gives heat", |c| wall(c, ThermalBc::HeatFlux { value: 100.0 })),
            ("warm air outside the wall", |c| wall(c, ThermalBc::Convection { htc: 10.0, ambient: 303.15 })),
            ("a solid that makes heat", |c| block(c, |s| s.heat_source = Some(HeatSource::Total { value: 5.0 }))),
            ("a solid that starts warm", |c| block(c, |s| s.initial_temperature = Some(350.0))),
            ("a solid with a cold outside", |c| block(c, |s| s.outside = Some(SolidBc::Temperature { value: 273.15 }))),
            ("radiation", |c| c.setup.physics.0[0].energy.as_mut().unwrap().radiation = Some(Radiation::new(RadiationModel::DiscreteOrdinates))),
            ("a gas that warms as it is pressed together", |c| c.setup.physics.0[0].equation_of_state = EquationOfState::air()),
        ];
        for (what, change) in other {
            assert!(!even(change), "{what}");
        }
    }
}
