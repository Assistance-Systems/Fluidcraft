// SPDX-License-Identifier: AGPL-3.0-or-later
//! Ventilation and comfort commands. A physics' settings are changed with the setup commands
//! `ventilation.set`, `comfort.set` and `occupied_zone.set`; a partial `ventilation` or
//! `comfort` object changes what it gives and keeps the rest ([`merged`]). `comfort.presets`
//! lists the activities, clothing, defaults and limits the settings are chosen from, and
//! `comfort.evaluate` works out PMV, PPD and the draught rate for one set of conditions without
//! a run (ISO 7730:2005, with the formulas of [`fluidcraft_case::comfort`]).

use crate::commands::{cmd, ApiError, CommandSpec, NoParams, Output};
use crate::session::Session;
use fluidcraft_case::comfort::{self, range, ComfortInput};
use fluidcraft_case::units::{self, In};
use fluidcraft_case::ventilation::{Comfort, OccupiedZone, Ventilation, ACTIVITIES, CLOTHING};
use schemars::JsonSchema;
use serde::Deserialize;
use serde_json::{json, Value};

fn bad(m: impl Into<String>) -> ApiError {
    ApiError {
        code: "bad_params",
        message: m.into(),
    }
}

pub fn commands() -> Vec<CommandSpec> {
    vec![
        cmd(
            "comfort.presets",
            true,
            "The activities (metabolic rate, met; ISO 7730:2005 Table B.1) and clothing (insulation, clo; ASHRAE 55) that comfort.set offers, the defaults of the ventilation and comfort settings, the ranges within which ISO 7730 says PMV and the draught rate hold, and its comfort categories A, B and C.",
            presets,
        ),
        cmd(
            "comfort.evaluate",
            true,
            "Work out the predicted mean vote (PMV), the predicted percentage dissatisfied (PPD), the draught rate, the operative temperature and the dew point for one set of conditions (ISO 7730:2005), without a run: to check a design point or a value seen in a run. Temperatures in °C, as ISO 7730 gives them. Says which comfort category the point meets and which inputs lie outside the ranges the formulas hold in.",
            evaluate,
        ),
    ]
}

/// `ventilation.set` and `comfort.set` change the settings they are given and keep the rest,
/// as `acoustics.set` does: the partial object is laid over the physics' current settings when
/// it has some. A choice given with its `type` (`occupied_zone`, `radiant_temperature`)
/// replaces the old one whole; `null` switches a part off. Other commands pass unchanged.
pub(crate) fn merged(s: &Session, id: &str, mut v: Value) -> Value {
    let key = match id {
        "ventilation.set" => "ventilation",
        "comfort.set" => "comfort",
        _ => return v,
    };
    let Some(c) = v
        .get("physics")
        .and_then(Value::as_str)
        .and_then(|n| s.case.setup.physics.by_name(n))
    else {
        return v;
    };
    let old = match key {
        "ventilation" => c
            .ventilation
            .as_ref()
            .and_then(|x| serde_json::to_value(x).ok()),
        _ => c
            .ventilation
            .as_ref()
            .and_then(|x| x.comfort.as_ref())
            .and_then(|x| serde_json::to_value(x).ok()),
    };
    let Some(mut base) = old else { return v };
    if let Some(new) = v.get_mut(key).filter(|x| x.is_object()) {
        merge(&mut base, std::mem::take(new));
        *new = base;
    }
    v
}

fn merge(base: &mut Value, patch: Value) {
    match (base, patch) {
        // a choice given with its type is taken whole
        (Value::Object(b), Value::Object(p)) if !p.contains_key("type") => {
            for (k, x) in p {
                match b.get_mut(&k) {
                    Some(old) if old.is_object() && x.is_object() => merge(old, x),
                    _ => {
                        b.insert(k, x);
                    }
                }
            }
        }
        (b, p) => *b = p,
    }
}

/// ISO 7730:2005 Annex A, Table A.1: the categories of the thermal environment, with the
/// largest |PMV|, PPD (%) and draught rate (%) of each. EN 16798-1 uses the same PMV and PPD
/// limits for its categories I, II and III.
pub const CATEGORIES: [(&str, f64, f64, f64); 3] = [
    ("A", 0.2, 6.0, 10.0),
    ("B", 0.5, 10.0, 20.0),
    ("C", 0.7, 15.0, 30.0),
];

fn presets(_: &mut Session, _: NoParams) -> Result<Output, ApiError> {
    let r = |(lo, hi): (f64, f64)| json!([lo, hi]);
    Ok(json!({
        "activities": ACTIVITIES.iter().map(|a| json!({"id": a.id, "label": a.label, "metabolic_rate": a.met})).collect::<Vec<_>>(),
        "activities_source": "ISO 7730:2005, Annex B, Table B.1 (1 met = 58.2 W/m²)",
        "clothing": CLOTHING.iter().map(|c| json!({"id": c.id, "label": c.label, "clothing": c.clo})).collect::<Vec<_>>(),
        "clothing_source": "ANSI/ASHRAE Standard 55: typical indoor clothing, 0.5 clo in summer and 1.0 clo in winter (1 clo = 0.155 m²·K/W)",
        "defaults": {
            "ventilation": serde_json::to_value(Ventilation::default()).unwrap_or(Value::Null),
            "comfort": serde_json::to_value(Comfort::default()).unwrap_or(Value::Null),
            "turbulence_intensity": comfort::DEFAULT_TURBULENCE_INTENSITY,
            "occupied_zone_room": serde_json::to_value(OccupiedZone::room()).unwrap_or(Value::Null),
            "occupied_zone_seated_height": OccupiedZone::SEATED_HEIGHT,
        },
        "valid_ranges": {
            "source": "ISO 7730:2005, section 4: PMV is recommended within these ranges and for PMV between −2 and +2",
            "metabolic_rate": r(range::MET),
            "clothing": r(range::CLO),
            "air_temperature": r(range::AIR_TEMPERATURE),
            "radiant_temperature": r(range::RADIANT_TEMPERATURE),
            "air_speed": r(range::AIR_SPEED),
            "vapour_pressure": r(range::VAPOUR_PRESSURE),
            "pmv": r(range::PMV),
            "draught_air_temperature": r(range::DRAUGHT_TEMPERATURE),
            "draught_air_speed_below": range::DRAUGHT_SPEED,
            "draught_turbulence_intensity": r(range::DRAUGHT_TURBULENCE),
            "units": {"metabolic_rate": "met", "clothing": "clo", "temperatures": "°C", "air_speed": "m/s", "vapour_pressure": "Pa", "turbulence_intensity": "%"},
        },
        "categories": CATEGORIES.iter().map(|(c, pmv, ppd, dr)| json!({"category": c, "pmv_within": pmv, "ppd_below": ppd, "draught_rate_below": dr})).collect::<Vec<_>>(),
        "categories_source": "ISO 7730:2005, Annex A, Table A.1",
    })
    .into())
}

fn default_speed() -> f64 {
    0.1
}
fn default_humidity() -> f64 {
    Ventilation::RELATIVE_HUMIDITY
}
fn default_met() -> f64 {
    Comfort::METABOLIC_RATE
}
fn default_clo() -> f64 {
    Comfort::CLOTHING
}
fn default_tu() -> f64 {
    comfort::DEFAULT_TURBULENCE_INTENSITY
}

/// One set of conditions for [`evaluate`], in ISO 7730's units.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Conditions {
    /// Air temperature, °C.
    pub air_temperature: f64,
    /// Mean radiant temperature, °C (default: the air temperature).
    #[serde(default)]
    pub radiant_temperature: Option<f64>,
    /// Mean air speed at the person, m/s (default 0.1: still room air, as in ASHRAE 55's
    /// comfort-zone examples).
    #[serde(default = "default_speed")]
    pub air_speed: f64,
    /// Relative humidity, % (default 50).
    #[serde(default = "default_humidity")]
    pub relative_humidity: f64,
    /// Metabolic rate, met (default 1.2: seated office work).
    #[serde(default = "default_met")]
    pub metabolic_rate: f64,
    /// Clothing insulation, clo (default 1.0: winter indoor clothing).
    #[serde(default = "default_clo")]
    pub clothing: f64,
    /// Effective mechanical power, met (default 0, as for almost every activity).
    #[serde(default)]
    pub external_work: f64,
    /// Turbulence intensity of the air for the draught rate, % (default 40, ISO 7730's value
    /// where it is not known).
    #[serde(default = "default_tu")]
    pub turbulence_intensity: f64,
}

fn evaluate(_: &mut Session, p: Conditions) -> Result<Output, ApiError> {
    let tr = p.radiant_temperature.unwrap_or(p.air_temperature);
    for (name, t) in [
        ("air_temperature", p.air_temperature),
        ("radiant_temperature", tr),
    ] {
        if !t.is_finite() {
            return Err(bad(format!("{name} must be a number, °C")));
        }
        if t > 150.0 {
            return Err(bad(format!(
                "{name} is in °C, as ISO 7730 gives it: {t} looks like kelvin; give {:.2}",
                t - comfort::ZERO_CELSIUS
            )));
        }
        if t < -60.0 {
            return Err(bad(format!(
                "{name} {t} °C is colder than any room: give it in °C"
            )));
        }
    }
    let checks = [
        ("air_speed", p.air_speed, 0.0, 10.0, "m/s"),
        ("relative_humidity", p.relative_humidity, 0.0, 100.0, "%"),
        ("metabolic_rate", p.metabolic_rate, 0.1, 10.0, "met"),
        ("clothing", p.clothing, 0.0, 5.0, "clo"),
        ("external_work", p.external_work, 0.0, 10.0, "met"),
        (
            "turbulence_intensity",
            p.turbulence_intensity,
            0.0,
            100.0,
            "%",
        ),
    ];
    for (name, x, lo, hi, unit) in checks {
        if !(x.is_finite() && x >= lo && x <= hi) {
            return Err(bad(format!("{name} must be between {lo} and {hi} {unit}")));
        }
    }
    if p.external_work >= p.metabolic_rate {
        return Err(bad("external_work must be less than the metabolic rate: it is the part of it that goes into mechanical work"));
    }
    let pv = comfort::vapour_pressure(p.relative_humidity, p.air_temperature);
    let input = ComfortInput {
        air_temperature: p.air_temperature,
        radiant_temperature: tr,
        air_speed: p.air_speed,
        vapour_pressure: pv,
        metabolic_rate: p.metabolic_rate,
        external_work: p.external_work,
        clothing: p.clothing,
    };
    let pmv = comfort::pmv(&input);
    let ppd = comfort::ppd(pmv);
    let dr = comfort::draught_rate(p.air_temperature, p.air_speed, p.turbulence_intensity);
    let category = CATEGORIES
        .iter()
        .find(|(_, m, _, d)| pmv.abs() < *m && dr < *d)
        .map(|c| c.0);
    let mut outside = vec![];
    let mut out = |what: &str, x: f64, (lo, hi): (f64, f64), unit: &str| {
        if x < lo || x > hi {
            outside.push(format!(
                "{what} {x:.3} {unit} is outside {lo} to {hi} {unit}"
            ));
        }
    };
    out("metabolic rate", p.metabolic_rate, range::MET, "met");
    out("clothing", p.clothing, range::CLO, "clo");
    out(
        "air temperature",
        p.air_temperature,
        range::AIR_TEMPERATURE,
        "°C",
    );
    out(
        "mean radiant temperature",
        tr,
        range::RADIANT_TEMPERATURE,
        "°C",
    );
    out("air speed", p.air_speed, range::AIR_SPEED, "m/s");
    out("vapour pressure", pv, range::VAPOUR_PRESSURE, "Pa");
    out("PMV", pmv, range::PMV, "");
    let mut draught = vec![];
    if !(range::DRAUGHT_TEMPERATURE.0..=range::DRAUGHT_TEMPERATURE.1).contains(&p.air_temperature) {
        draught.push(format!(
            "air temperature {} is outside {}",
            In(p.air_temperature, "°C"),
            units::range(range::DRAUGHT_TEMPERATURE.0, "to", range::DRAUGHT_TEMPERATURE.1, "°C", |x| x.to_string())
        ));
    }
    if p.air_speed >= range::DRAUGHT_SPEED {
        draught.push(format!("air speed {} is not below {}", In(p.air_speed, "m/s"), In(range::DRAUGHT_SPEED, "m/s")));
    }
    if !(range::DRAUGHT_TURBULENCE.0..=range::DRAUGHT_TURBULENCE.1)
        .contains(&p.turbulence_intensity)
    {
        draught.push(format!(
            "turbulence intensity {} % is outside {} to {} %",
            p.turbulence_intensity,
            range::DRAUGHT_TURBULENCE.0,
            range::DRAUGHT_TURBULENCE.1
        ));
    }
    Ok(json!({
        "pmv": pmv,
        "ppd": ppd,
        "draught_rate": dr,
        "operative_temperature": comfort::operative_temperature(p.air_temperature, tr, p.air_speed),
        "vapour_pressure": pv,
        "dew_point": comfort::dew_point(pv),
        "category": category,
        "outside_pmv_range": outside,
        "outside_draught_range": draught,
        "units": {"pmv": "", "ppd": "%", "draught_rate": "%", "operative_temperature": "°C", "vapour_pressure": "Pa", "dew_point": "°C"},
        "source": "ISO 7730:2005 (Fanger 1970; draught rate after Fanger et al. 1988); operative temperature weights of ASHRAE 55; saturation pressure of Alduchov & Eskridge 1996",
    })
    .into())
}

/// The cell fields a finite-volume run of physics `p` adds for its ventilation and comfort
/// results (name, unit, kind), as the solver names them: what scenes can pick before a run.
pub fn planned_fields(
    p: &fluidcraft_case::setup::Continuum,
) -> Vec<(&'static str, &'static str, fluidcraft_post::FieldKind)> {
    use fluidcraft_fv::ventilation::{AGE, COMFORT_FIELDS};
    let s = fluidcraft_post::FieldKind::Scalar;
    let Some(v) = p.ventilation.as_ref().filter(|_| !p.free_surface()) else {
        return vec![];
    };
    let mut out = vec![];
    if v.age_of_air {
        out.extend([(AGE, "s", s), ("Local air change index", "", s)]);
    }
    let species = p.species.as_ref();
    if v.contaminant
        .as_ref()
        .is_some_and(|g| species.is_some_and(|sp| sp.component(g).is_some()))
    {
        out.push(("Local air quality index", "", s));
    }
    if p.energy.is_some() {
        out.push(("Relative humidity", "%", s));
        if species.is_some_and(|sp| sp.components.iter().any(|x| x.is("h2o"))) {
            out.extend([("Dew point", "K", s), ("Humidity ratio", "kg/kg", s)]);
        }
        if v.comfort.is_some() {
            out.extend(COMFORT_FIELDS.iter().map(|(n, u)| (*n, *u, s)));
        }
    }
    out
}

/// What the advisor needs about the ventilation results of physics `p` (None when they are
/// off): the settings, heat and gravity, the walls that heat or cool the room (in `region`) and
/// the starting temperature. The age at the end of the latest run is [`age_at_end`]'s.
pub(crate) fn advice_facts(
    p: &fluidcraft_case::setup::Continuum,
    region: Option<&fluidcraft_case::setup::Region>,
) -> Option<fluidcraft_advisor::VentilationFacts> {
    use fluidcraft_case::setup::{BoundaryKind, ThermalBc};
    let settings = p.ventilation.clone()?;
    let heated_walls = region
        .map(|r| {
            r.boundaries
                .iter()
                .filter(|b| matches!(b.kind, BoundaryKind::Wall { .. }))
                .filter(|b| {
                    matches!(b.thermal, Some(ThermalBc::Temperature { .. }))
                        || matches!(b.thermal, Some(ThermalBc::HeatFlux { value }) if value != 0.0)
                })
                .map(|b| (r.name.clone(), b.name.clone()))
                .collect()
        })
        .unwrap_or_default();
    Some(fluidcraft_advisor::VentilationFacts {
        physics: p.name.clone(),
        settings,
        energy: p.energy.is_some(),
        buoyancy: p.energy.as_ref().is_some_and(|e| e.buoyancy),
        gravity: p.gravity.is_some(),
        start_temperature: p.energy.as_ref().map(|e| e.initial_temperature),
        heated_walls,
        transient: p.time == fluidcraft_case::setup::Time::Transient,
        age_at_end: None,
    })
}

/// The simulated time of a run's snapshot and the volume-mean age of air in it, s (None
/// without the age or before any time has passed).
pub(crate) fn age_at_end(f: &crate::fields::FieldSet) -> Option<(f64, f64)> {
    let (mut sum, mut volume) = (0.0, 0.0);
    for z in &f.zones {
        let Some(age) = z.field(fluidcraft_fv::ventilation::AGE) else {
            continue;
        };
        let cells = match &z.mesh {
            crate::fields::ZoneMesh::Poly(m) if m.n_cells() == age.values.len() => {
                m.cell_volumes().to_vec()
            }
            _ => vec![1.0; age.values.len()],
        };
        for (a, w) in age.values.iter().zip(cells) {
            if a.is_finite() && w > 0.0 {
                sum += a * w;
                volume += w;
            }
        }
    }
    (volume > 0.0 && f.time > 0.0).then(|| (f.time, sum / volume))
}

#[cfg(test)]
mod tests {
    use crate::commands::execute;
    use crate::session::Session;
    use serde_json::json;
    use std::sync::Arc;

    /// Partial settings change what they give and keep the rest; a zone given with its type is
    /// taken whole; null switches the results off.
    #[test]
    fn ventilation_settings_through_the_commands() {
        let mut s = Session::new(Arc::new(|| {}));
        let phys = s.case.setup.physics.0[0].name.clone();
        let vent = |s: &Session| {
            s.case
                .setup
                .physics
                .by_name(&phys)
                .unwrap()
                .ventilation
                .clone()
        };
        execute(
            &mut s,
            "comfort.set",
            json!({"physics": phys, "comfort": {"metabolic_rate": 1.6}}),
        )
        .unwrap();
        // without heat the case check says how to switch it on
        let issues = execute(
            &mut s,
            "comfort.set",
            json!({"physics": phys, "comfort": {"clothing": 0.5}}),
        )
        .unwrap();
        assert!(
            issues.json.to_string().contains("comfort.needs_heat"),
            "{}",
            issues.json
        );
        let c = vent(&s).unwrap().comfort.unwrap();
        assert_eq!((c.metabolic_rate, c.clothing), (1.6, 0.5));
        // the advisor sees them
        let f = s.advice_facts().ventilation.unwrap();
        assert_eq!(
            (
                f.physics.as_str(),
                f.energy,
                f.settings.comfort.map(|c| c.clothing)
            ),
            (phys.as_str(), false, Some(0.5))
        );
        execute(
            &mut s,
            "occupied_zone.set",
            json!({"physics": phys, "zone": {"type": "room", "height": 1.1, "clearance": 0.5}}),
        )
        .unwrap();
        execute(&mut s, "ventilation.set", json!({"physics": phys, "ventilation": {"relative_humidity": 40.0, "occupied_zone": {"clearance": 1.0}}})).unwrap();
        let v = vent(&s).unwrap();
        assert_eq!(v.relative_humidity, 40.0);
        assert_eq!(
            v.occupied_zone,
            fluidcraft_case::ventilation::OccupiedZone::Room {
                height: 1.1,
                clearance: 1.0
            }
        );
        assert_eq!(
            v.comfort.as_ref().unwrap().metabolic_rate,
            1.6,
            "comfort kept"
        );
        execute(&mut s, "ventilation.set", json!({"physics": phys, "ventilation": {"occupied_zone": {"type": "whole_region"}, "comfort": null}})).unwrap();
        let v = vent(&s).unwrap();
        assert_eq!(
            (v.occupied_zone, v.comfort.is_none(), v.relative_humidity),
            (
                fluidcraft_case::ventilation::OccupiedZone::WholeRegion,
                true,
                40.0
            )
        );
        // a whole object's nulls switch its parts off (as the case check's fixes send them)
        execute(
            &mut s,
            "ventilation.set",
            json!({"physics": phys, "ventilation": {"contaminant": "CO2"}}),
        )
        .unwrap();
        let whole = fluidcraft_case::ventilation::Ventilation {
            contaminant: None,
            ..vent(&s).unwrap()
        };
        execute(
            &mut s,
            "ventilation.set",
            json!({"physics": phys, "ventilation": whole}),
        )
        .unwrap();
        assert!(vent(&s).unwrap().contaminant.is_none());
        // a wrong value is refused with what to give
        let e = execute(
            &mut s,
            "ventilation.set",
            json!({"physics": phys, "ventilation": {"relative_humidity": 140.0}}),
        )
        .unwrap_err();
        assert!(e.message.contains("between 0 and 100"), "{}", e.message);
        execute(
            &mut s,
            "ventilation.set",
            json!({"physics": phys, "ventilation": null}),
        )
        .unwrap();
        assert!(vent(&s).is_none());
        // scenes can pick the results before a finite-volume run
        let fv =
            json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "k_omega_sst"}});
        execute(&mut s, "solver.set", fv).unwrap();
        let heat = json!({"physics": phys, "energy": {"initial_temperature": 293.15}});
        execute(&mut s, "energy.set", heat).unwrap();
        execute(
            &mut s,
            "comfort.set",
            json!({"physics": phys, "comfort": {}}),
        )
        .unwrap();
        let names: Vec<&str> = crate::scenes::planned_fields(&s.case)
            .into_iter()
            .map(|(n, _, _)| n)
            .collect();
        for f in [
            "Age of air",
            "Local air change index",
            "Relative humidity",
            "PMV",
            "PPD",
            "Draught rate",
            "Mean radiant temperature",
            "Operative temperature",
        ] {
            assert!(names.contains(&f), "{f} missing from {names:?}");
        }
        assert!(
            !names.contains(&"Dew point"),
            "no water vapour among the gases"
        );
    }

    #[test]
    fn comfort_presets_and_one_point() {
        let mut s = Session::new(Arc::new(|| {}));
        let p = execute(&mut s, "comfort.presets", json!({})).unwrap().json;
        assert_eq!(p["activities"].as_array().unwrap().len(), 5);
        assert_eq!(p["defaults"]["comfort"]["metabolic_rate"], 1.2);
        assert_eq!(p["categories"][1]["ppd_below"], 10.0);
        // ASHRAE 55-2017 Addendum d, Appendix B: 19.6 °C, 86 %, 0.1 m/s, 1.1 met, 1 clo: PMV −0.5
        let r = execute(
            &mut s,
            "comfort.evaluate",
            json!({"air_temperature": 19.6, "relative_humidity": 86.0, "metabolic_rate": 1.1}),
        )
        .unwrap()
        .json;
        assert!((r["pmv"].as_f64().unwrap() + 0.5).abs() < 0.08, "{r}");
        assert!((r["ppd"].as_f64().unwrap() - 10.0).abs() < 1.6, "{r}");
        // the draught rate of 22 °C, 0.2 m/s and 40 %, worked by hand: 22.578 %
        let r = execute(
            &mut s,
            "comfort.evaluate",
            json!({"air_temperature": 22.0, "air_speed": 0.2}),
        )
        .unwrap()
        .json;
        assert!(
            (r["draught_rate"].as_f64().unwrap() - 22.578).abs() < 1e-3,
            "{r}"
        );
        assert!((r["operative_temperature"].as_f64().unwrap() - 22.0).abs() < 1e-12);
        // near neutral, but the draught rate is above B's 20 %
        assert!(r["pmv"].as_f64().unwrap().abs() < 0.5, "{r}");
        assert_eq!(r["category"], "C");
        // kelvin is caught with the value to give
        let e = execute(
            &mut s,
            "comfort.evaluate",
            json!({"air_temperature": 295.15}),
        )
        .unwrap_err();
        assert!(e.message.contains("give 22.00"), "{}", e.message);
        let r = execute(
            &mut s,
            "comfort.evaluate",
            json!({"air_temperature": 33.0, "metabolic_rate": 4.5}),
        )
        .unwrap()
        .json;
        assert_eq!(r["outside_pmv_range"].as_array().unwrap().len(), 3, "{r}");
    }
}
