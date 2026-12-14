// SPDX-License-Identifier: AGPL-3.0-or-later
//! Solar load commands. A physics' solar load is switched on, changed and off with the setup
//! command `solar.set`, and a wall's solar absorptivity and transmissivity set with
//! `boundary.solar`; a partial object changes what it gives and keeps the rest, and a `city`
//! puts the sun over that city ([`merged`]). `solar.position` is the solar calculator: where the
//! sun is and how strong it shines at a moment and place, without a run; `solar.cities` lists
//! the cities ([`fluidcraft_case::solar`] has the formulas and their sources).

use crate::commands::{cmd, ApiError, CommandSpec, Output};
use crate::session::Session;
use fluidcraft_case::setup::{BoundaryKind, Continuum, Region};
use fluidcraft_case::solar::{
    clock, find_city, sun_at, sun_times, SolarLoad, SunPosition, CITIES, DEFAULT_NORTH,
};
use fluidcraft_fv::solar::{FLUX, SUNLIT};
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
            "solar.position",
            true,
            "The solar calculator, without a run: where the sun is (elevation above the horizon and azimuth from north towards east, in degrees, with the direction towards it in the model's axes), the day's solar noon, sunrise and sunset in local clock time, and how strong it shines (direct normal, diffuse horizontal and global horizontal irradiance, W/m², from the ASHRAE clear sky or the values given). From a physics' solar load (physics), changed by a partial solar object as for solar.set, or a city from solar.cities; seconds moves the clock on, as a transient run does.",
            position,
        ),
        cmd(
            "solar.cities",
            true,
            "The cities a solar load's place can be picked from (solar.set or solar.position with city): name, latitude (° north), longitude (° east) and the hours the standard time is ahead of UTC (add one for summer time).",
            cities,
        ),
    ]
}

/// Lay a partial object over a whole one: objects key by key (an object with another `type`
/// replaces the old one), anything else replaced.
fn overlay(base: &mut Value, new: Value) {
    match (base, new) {
        (Value::Object(b), Value::Object(n)) => {
            let other_type = matches!((b.get("type"), n.get("type")), (Some(x), Some(y)) if x != y);
            if other_type {
                *b = n;
                return;
            }
            for (k, x) in n {
                match b.get_mut(&k) {
                    Some(old) => overlay(old, x),
                    None => {
                        b.insert(k, x);
                    }
                }
            }
        }
        (b, n) => *b = n,
    }
}

/// Put the sun over `city`: its latitude, longitude and time zone, keeping the date and clock
/// time (those of the default sun for a sun given as a direction).
fn place(solar: &mut Value, city: &str) -> Result<(), String> {
    let c = find_city(city)
        .ok_or_else(|| format!("no city named \"{city}\": solar.cities lists them"))?;
    let sun = solar
        .as_object_mut()
        .ok_or("the solar load must be an object")?
        .entry("sun")
        .or_insert_with(|| json!(SunPosition::default()));
    if sun.get("type").and_then(Value::as_str) != Some("calendar") {
        *sun = json!(SunPosition::default());
    }
    overlay(
        sun,
        json!({"latitude": c.latitude, "longitude": c.longitude, "utc_offset": c.utc_offset, "city": c.name}),
    );
    Ok(())
}

/// The physics' solar load as JSON, or the defaults.
fn current(s: &Session, physics: Option<&str>) -> Value {
    physics
        .and_then(|n| s.case.setup.physics.by_name(n))
        .and_then(|c| c.solar.as_ref())
        .and_then(|l| serde_json::to_value(l).ok())
        .unwrap_or_else(|| json!(SolarLoad::default()))
}

/// `solar.set` changes the settings it is given and keeps the rest (the physics' current ones,
/// or the defaults), nested objects too, and `city` puts the sun over a city; `null` switches
/// the solar load off. `boundary.solar` keeps what it is not given of the wall's values, and
/// a transmissivity alone lowers the absorptivity to what is left of 1. Other commands pass
/// unchanged.
pub(crate) fn merged(s: &Session, id: &str, mut v: Value) -> Value {
    match id {
        "solar.set" => {
            let city = v.as_object_mut().and_then(|o| o.remove("city"));
            if v.get("solar").is_some_and(Value::is_null) {
                return v;
            }
            let mut base = current(s, v.get("physics").and_then(Value::as_str));
            if let Some(new) = v.get_mut("solar").map(std::mem::take) {
                // a latitude or longitude given without a city is a place of one's own: the
                // city it was picked from goes
                let own = new.get("sun").is_some_and(|x| {
                    (x.get("latitude").is_some() || x.get("longitude").is_some())
                        && x.get("city").is_none()
                });
                if let Some(sun) = base
                    .get_mut("sun")
                    .and_then(Value::as_object_mut)
                    .filter(|_| own)
                {
                    sun.remove("city");
                }
                overlay(&mut base, new);
            }
            if let Some(c) = city.as_ref().and_then(Value::as_str) {
                if let Err(e) = place(&mut base, c) {
                    // an unknown city reaches the user as the command's error
                    base = Value::String(e);
                }
            }
            v["solar"] = base;
            v
        }
        "boundary.solar" => {
            let Some(new) = v
                .get_mut("solar")
                .filter(|x| x.is_object())
                .map(std::mem::take)
            else {
                return v;
            };
            let gave_alpha = new.get("absorptivity").is_some();
            let old = v
                .get("region")
                .and_then(Value::as_str)
                .and_then(|r| s.case.setup.regions.by_name(r))
                .zip(v.get("name").and_then(Value::as_str))
                .and_then(|(r, n)| r.boundaries.by_name(n))
                .and_then(|b| b.solar)
                .unwrap_or_default();
            let mut base = json!(old);
            overlay(&mut base, new);
            let tau = base["transmissivity"].as_f64().unwrap_or(0.0);
            if !gave_alpha && base["absorptivity"].as_f64().is_some_and(|a| a + tau > 1.0) {
                base["absorptivity"] = json!(((1.0 - tau) * 1e9).round() / 1e9);
            }
            v["solar"] = base;
            v
        }
        _ => v,
    }
}

/// A moment and place for [`position`].
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Position {
    /// The physics whose solar load to start from (the defaults when absent).
    #[serde(default)]
    pub physics: Option<String>,
    /// Settings laid over it, as for solar.set (a partial solar object: sun, irradiance,
    /// sunshine, north, up, …).
    #[serde(default)]
    pub solar: Option<Value>,
    /// A city from solar.cities to put the sun over (its latitude, longitude and time zone).
    #[serde(default)]
    pub city: Option<String>,
    /// Seconds after the clock time set, as a transient run's sun moves on.
    #[serde(default)]
    pub seconds: Option<f64>,
}

fn position(s: &mut Session, p: Position) -> Result<Output, ApiError> {
    let mut v = current(s, p.physics.as_deref());
    if let Some(new) = p.solar {
        overlay(&mut v, new);
    }
    if let Some(c) = &p.city {
        place(&mut v, c).map_err(bad)?;
    }
    let load: SolarLoad = serde_json::from_value(v).map_err(|e| bad(format!("solar: {e}")))?;
    if let Some(e) = load.problem() {
        return Err(bad(e));
    }
    let up = match p
        .physics
        .as_deref()
        .and_then(|n| s.case.setup.physics.by_name(n))
    {
        Some(c) => load.up_for(c).value,
        None => load.up.unwrap_or([0.0, 0.0, 1.0]),
    };
    let seconds = p.seconds.unwrap_or(0.0);
    if !seconds.is_finite() {
        return Err(bad("seconds must be a number"));
    }
    let st = load.state(up, seconds).map_err(bad)?;
    let ghi = st.direct_normal * st.elevation.to_radians().sin().max(0.0) + st.diffuse_horizontal;
    let mut out = json!({
        "elevation": st.elevation,
        "zenith": 90.0 - st.elevation,
        "azimuth": st.azimuth,
        "towards_sun": st.towards,
        "up": up,
        "north": load.north,
        "direct_normal": st.direct_normal,
        "diffuse_horizontal": st.diffuse_horizontal,
        "global_horizontal": ghi,
        "irradiance_from": st.source,
        "units": {"angles": "degrees (azimuth from north towards east)", "irradiance": "W/m²"},
    });
    if let Some(w) = &st.when {
        out["when"] = json!(w);
    }
    if let SunPosition::Calendar {
        year,
        month,
        day,
        hour,
        utc_offset,
        latitude,
        longitude,
        ..
    } = load.sun
    {
        let later = if load.follow_run_time {
            seconds / 3600.0
        } else {
            0.0
        };
        let at = sun_at(
            year,
            month,
            day,
            hour + later,
            utc_offset,
            latitude,
            longitude,
        );
        out["declination"] = json!(at.declination);
        out["hour_angle"] = json!(at.hour_angle);
        out["equation_of_time_min"] = json!(at.equation_of_time);
        out["day_of_year"] = json!(at.day_of_year);
        let (noon, times) = sun_times(year, month, day, utc_offset, latitude, longitude);
        out["solar_noon"] = json!(clock(noon));
        match times {
            Some((rise, set)) => {
                out["sunrise"] = json!(clock(rise));
                out["sunset"] = json!(clock(set));
                out["day_length_h"] = json!(set - rise);
            }
            None => {
                let polar = if at.declination * latitude > 0.0 {
                    "the sun does not set that day (polar day)"
                } else {
                    "the sun does not rise that day (polar night)"
                };
                out["note"] = json!(polar);
            }
        }
        out["formula"] = json!("the Astronomical Almanac's low-precision solar position (Michalsky 1988), with refraction (Sæmundsson 1986)");
    }
    if st.elevation <= 0.0 {
        out["note"] = json!("the sun is below the horizon: no direct sun");
    }
    Ok(out.into())
}

/// No parameters.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct NoParams {}

fn cities(_: &mut Session, _: NoParams) -> Result<Output, ApiError> {
    Ok(json!({"cities": CITIES, "note": "utc_offset is standard (winter) time: add an hour for summer time"}).into())
}

/// The fields a run of physics `p` has from its solar load.
pub fn planned_fields(
    p: &Continuum,
) -> Vec<(&'static str, &'static str, fluidcraft_post::FieldKind)> {
    let s = fluidcraft_post::FieldKind::Scalar;
    if p.solar.is_none() || p.free_surface() || !p.equation_of_state.is_constant_density() {
        return vec![];
    }
    vec![(FLUX, "W/m²", s), (SUNLIT, "", s)]
}

/// What the advisor needs about the solar load of physics `p` in `region` (None when it has
/// none).
pub(crate) fn advice_facts(
    p: &Continuum,
    region: Option<&Region>,
) -> Option<fluidcraft_advisor::SolarFacts> {
    let load = p.solar.as_ref()?;
    let up = load.up_for(p).value;
    let st = load.state(up, 0.0).ok();
    let sun_times = match load.sun {
        SunPosition::Calendar {
            year,
            month,
            day,
            utc_offset,
            latitude,
            longitude,
            ..
        } => sun_times(year, month, day, utc_offset, latitude, longitude)
            .1
            .map(|(a, b)| (clock(a), clock(b))),
        SunPosition::Direction { .. } => None,
    };
    let black_walls = region
        .map(|r| {
            r.boundaries
                .iter()
                .filter(|b| {
                    matches!(b.kind, BoundaryKind::Wall { slip: false }) && b.solar.is_none()
                })
                .map(|b| b.name.clone())
                .collect()
        })
        .unwrap_or_default();
    Some(fluidcraft_advisor::SolarFacts {
        physics: p.name.clone(),
        energy: p.energy.is_some(),
        elevation: st.as_ref().map(|s| s.elevation),
        azimuth: st.as_ref().map(|s| s.azimuth),
        when: st.and_then(|s| s.when),
        sun_times,
        calendar: matches!(load.sun, SunPosition::Calendar { .. }),
        default_north: load.north == DEFAULT_NORTH,
        black_walls,
        transient: p.time == fluidcraft_case::setup::Time::Transient,
    })
}

#[cfg(test)]
mod tests {
    use crate::commands::execute;
    use crate::session::Session;
    use serde_json::json;
    use std::sync::Arc;

    /// The advice and the case's findings on a solar load come with fixes that work as they
    /// are: the lattice Boltzmann method leaves it out, the energy equation it needs, the walls
    /// left black, north along up.
    #[test]
    fn advice_and_checks_with_fixes_that_work() {
        let mut s = Session::new(Arc::new(|| {}));
        let p = s.case.setup.physics.0[0].name.clone();
        let advice = |s: &mut Session| execute(s, "advice.list", json!({})).unwrap().json;
        let find = |a: &serde_json::Value, rule: &str| {
            a["advice"]
                .as_array()
                .unwrap()
                .iter()
                .find(|i| i["rule"] == rule)
                .cloned()
        };
        let fix = |s: &mut Session, i: &serde_json::Value| {
            let f = &i["fix"];
            execute(s, f["command"].as_str().unwrap(), f["params"].clone())
                .unwrap_or_else(|e| panic!("fix of {}: {}", i["rule"], e.message));
        };
        // the new case runs the lattice Boltzmann method, which leaves the sun out
        assert!(matches!(
            s.case.solver.method,
            fluidcraft::case::SolverMethod::Lbm { .. }
        ));
        execute(&mut s, "solar.set", json!({"physics": p, "city": "Oslo"})).unwrap();
        let a = advice(&mut s);
        let i = find(&a, "bp.solar.ignored_by_lbm").unwrap_or_else(|| panic!("{a}"));
        fix(&mut s, &i);
        assert!(find(&advice(&mut s), "bp.solar.ignored_by_lbm").is_none());
        let a = advice(&mut s);
        let i = find(&a, "bp.solar.needs_energy").unwrap_or_else(|| panic!("{a}"));
        fix(&mut s, &i);
        let a = advice(&mut s);
        assert!(find(&a, "bp.solar.needs_energy").is_none(), "{a}");
        assert!(find(&a, "bp.solar.north").is_some(), "{a}");
        // the part's surface is a no-slip wall left black
        let i = find(&a, "bp.solar.absorptivity").unwrap_or_else(|| panic!("{a}"));
        assert!(
            i["message"].as_str().unwrap().contains("Part surface"),
            "{i}"
        );
        execute(
            &mut s,
            "boundary.solar",
            json!({"region": "Tunnel", "name": "Part surface", "solar": {"absorptivity": 0.3}}),
        )
        .unwrap();
        assert!(find(&advice(&mut s), "bp.solar.absorptivity").is_none());
        // north along up is an error of the check, whose fix makes +Y north
        execute(
            &mut s,
            "solar.set",
            json!({"physics": p, "solar": {"north": [0.0, 0.0, 1.0], "up": [0.0, 0.0, 1.0]}}),
        )
        .unwrap();
        let check = execute(&mut s, "case.check", json!({})).unwrap().json;
        let i = check["issues"]
            .as_array()
            .unwrap()
            .iter()
            .find(|i| i["rule"] == "solar.north")
            .cloned()
            .unwrap_or_else(|| panic!("{check}"));
        assert_eq!(i["severity"], "error");
        fix(&mut s, &i);
        let check = execute(&mut s, "case.check", json!({})).unwrap().json;
        assert!(
            !check["issues"]
                .as_array()
                .unwrap()
                .iter()
                .any(|i| i["rule"] == "solar.north"),
            "{check}"
        );
    }

    #[test]
    fn the_solar_calculator_without_a_run() {
        let mut s = Session::new(Arc::new(|| {}));
        // NREL's example: Golden, 17 October 2003, 12:30:30 local time (UTC−7)
        let v = execute(
            &mut s,
            "solar.position",
            json!({"city": "Golden", "solar": {"sun": {"type": "calendar", "year": 2003, "month": 10, "day": 17, "hour": 12.508333333, "utc_offset": -7.0, "latitude": 0.0, "longitude": 0.0}}}),
        )
        .unwrap()
        .json;
        assert!(
            (v["zenith"].as_f64().unwrap() - 50.11162).abs() < 0.02,
            "{v}"
        );
        assert!(
            (v["azimuth"].as_f64().unwrap() - 194.34024).abs() < 0.02,
            "{v}"
        );
        assert!(v["sunrise"].as_str().unwrap().starts_with("06:1"), "{v}");
        assert!(v["direct_normal"].as_f64().unwrap() > 0.0);
        // the sun towards the south-south-west, in the model with +Y north and +Z up
        let d = v["towards_sun"]
            .as_array()
            .unwrap()
            .iter()
            .map(|x| x.as_f64().unwrap())
            .collect::<Vec<_>>();
        assert!(d[1] < 0.0 && d[0] < 0.0 && d[2] > 0.0, "{d:?}");
        // midnight in Oslo: below the horizon
        let v = execute(
            &mut s,
            "solar.position",
            json!({"city": "Oslo", "solar": {"sun": {"hour": 0.5}}}),
        )
        .unwrap()
        .json;
        assert!(
            v["elevation"].as_f64().unwrap() < 0.0
                && v["note"].as_str().unwrap().contains("below the horizon"),
            "{v}"
        );
        assert!(execute(&mut s, "solar.position", json!({"city": "Atlantis"})).is_err());
        let c = execute(&mut s, "solar.cities", json!({})).unwrap().json;
        assert!(c["cities"]
            .as_array()
            .unwrap()
            .iter()
            .any(|c| c["name"] == "Oslo"));
    }

    #[test]
    fn settings_through_the_commands() {
        let mut s = Session::new(Arc::new(|| {}));
        let p = s.case.setup.physics.0[0].name.clone();
        // a city and a partial sun: the rest are the defaults
        execute(
            &mut s,
            "solar.set",
            json!({"physics": p, "solar": {"sun": {"hour": 15.0}}, "city": "Oslo"}),
        )
        .unwrap();
        let l = s
            .case
            .setup
            .physics
            .by_name(&p)
            .unwrap()
            .solar
            .clone()
            .unwrap();
        match &l.sun {
            fluidcraft_case::solar::SunPosition::Calendar {
                hour,
                latitude,
                city,
                month,
                ..
            } => {
                assert_eq!(
                    (*hour, *latitude, city.as_deref(), *month),
                    (15.0, 59.913, Some("Oslo"), 7)
                );
            }
            other => panic!("{other:?}"),
        }
        // a partial change keeps the rest
        execute(
            &mut s,
            "solar.set",
            json!({"physics": p, "solar": {"sunshine": 0.5}}),
        )
        .unwrap();
        let city = |s: &Session| match &s.case.setup.physics.by_name(&p).unwrap().solar {
            Some(fluidcraft_case::solar::SolarLoad {
                sun: fluidcraft_case::solar::SunPosition::Calendar { city, .. },
                ..
            }) => city.clone(),
            _ => None,
        };
        assert_eq!(city(&s).as_deref(), Some("Oslo"));
        // a latitude of one's own is no longer Oslo's
        execute(
            &mut s,
            "solar.set",
            json!({"physics": p, "solar": {"sun": {"latitude": 60.0}}}),
        )
        .unwrap();
        assert_eq!(city(&s), None);
        execute(&mut s, "solar.set", json!({"physics": p, "city": "Oslo"})).unwrap();
        let l = s
            .case
            .setup
            .physics
            .by_name(&p)
            .unwrap()
            .solar
            .clone()
            .unwrap();
        assert_eq!(l.sunshine, 0.5);
        assert!(
            matches!(l.sun, fluidcraft_case::solar::SunPosition::Calendar { hour, .. } if hour == 15.0)
        );
        // a direction replaces the calendar
        execute(&mut s, "solar.set", json!({"physics": p, "solar": {"sun": {"type": "direction", "towards_sun": [0.0, -1.0, 1.0]}}})).unwrap();
        let l = s
            .case
            .setup
            .physics
            .by_name(&p)
            .unwrap()
            .solar
            .clone()
            .unwrap();
        assert!(matches!(
            l.sun,
            fluidcraft_case::solar::SunPosition::Direction { .. }
        ));
        let e = execute(
            &mut s,
            "solar.set",
            json!({"physics": p, "city": "Atlantis"}),
        )
        .unwrap_err();
        assert!(e.message.contains("no city named"), "{}", e.message);
        // a wall's glazing: the transmissivity alone leaves the absorptivity what is left
        let r = s.case.setup.regions.get(0).unwrap().clone();
        if let Some(w) = r.boundaries.iter().find(|b| {
            matches!(
                b.kind,
                fluidcraft_case::setup::BoundaryKind::Wall { slip: false }
            )
        }) {
            execute(
                &mut s,
                "boundary.solar",
                json!({"region": r.name, "name": w.name, "solar": {"transmissivity": 0.8}}),
            )
            .unwrap();
            let b = s
                .case
                .setup
                .regions
                .get(0)
                .unwrap()
                .boundaries
                .by_name(&w.name)
                .unwrap()
                .solar
                .unwrap();
            assert!(
                (b.absorptivity - 0.2).abs() < 1e-9 && b.transmissivity == 0.8,
                "{b:?}"
            );
        }
        execute(&mut s, "solar.set", json!({"physics": p, "solar": null})).unwrap();
        assert!(s.case.setup.physics.by_name(&p).unwrap().solar.is_none());
    }
}
