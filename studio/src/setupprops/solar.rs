// SPDX-License-Identifier: AGPL-3.0-or-later
//! Properties of a physics' solar load ("Solar load"): where the sun is (a city or a place,
//! the date and the local clock time with its offset from UTC, or a direction you give), how
//! strong it shines (the ASHRAE clear sky with its optical depths and the sunshine factor, or
//! the irradiance you give), the model's north, the ground's reflectance, shadows, and whether
//! the sun moves on with a transient run's time; with the sun's position and sunshine at the
//! time set. Each change is a `solar.set` command with the whole settings. A wall's solar
//! absorptivity and transmissivity are rows of its boundary (`boundary.solar`).

use super::{text, Panel};
use eframe::egui;
use fluidcraft_case::setup::{Boundary, BoundaryKind, Continuum};
use fluidcraft_case::solar::{
    clock, find_city, sun_times, utc_label, ClearSkyModel, Irradiance, SolarLoad, SunPosition,
    SurfaceSolar, CITIES,
};
use fluidcraft_case::units::Dim;
use serde_json::{json, Value};

/// Whether `key` of a physics' panel belongs to the solar load panel.
pub(super) fn is_key(key: &str) -> bool {
    key == "solar" || key.starts_with("solar.")
}

/// "2026-07-21" as a date, if it is one.
fn date(t: &str) -> Option<(i32, u32, u32)> {
    let mut it = t.trim().split('-');
    let y = it.next()?.trim().parse().ok()?;
    let m = it.next()?.trim().parse().ok()?;
    let d = it.next()?.trim().parse().ok()?;
    (it.next().is_none()
        && (1..=12).contains(&m)
        && d >= 1
        && d <= fluidcraft_case::solar::days_in_month(y, m))
    .then_some((y, m, d))
}

/// "13:30" (or "13.5") as hours, if it is a clock time.
fn hours(t: &str) -> Option<f64> {
    let t = t.trim();
    let h = match t.split_once(':') {
        Some((h, m)) => h.trim().parse::<f64>().ok()? + m.trim().parse::<f64>().ok()? / 60.0,
        None => t.parse().ok()?,
    };
    (0.0..=24.0).contains(&h).then_some(h)
}

/// The command for a change of the solar panel of physics `c`: `solar` (on/off),
/// `solar.city` (a city's name), `solar.sun` (calendar or direction), `solar.date`
/// (YYYY-MM-DD), `solar.time` (hh:mm), `solar.utc_offset`, `solar.latitude`,
/// `solar.longitude`, `solar.towards_sun`, `solar.irradiance` (clear_sky or fixed),
/// `solar.model`, `solar.tau_b`, `solar.tau_d`, `solar.sunshine`, `solar.direct_normal`,
/// `solar.diffuse_horizontal`, `solar.north`, `solar.ground_reflectance`, `solar.shading` and
/// `solar.follow_run_time`.
pub(super) fn edit(c: &Continuum, key: &str, new: Value) -> Option<(&'static str, Value)> {
    let set = |l: Option<SolarLoad>| {
        // the whole settings, with what is unset said to be (the command keeps what it is not
        // given): a place of one's own has no city, and up is automatic
        let mut v = json!(l);
        if let Some(o) = v.as_object_mut() {
            o.entry("up").or_insert(Value::Null);
            if let Some(sun) = o
                .get_mut("sun")
                .and_then(Value::as_object_mut)
                .filter(|x| x.get("type").and_then(Value::as_str) == Some("calendar"))
            {
                sun.entry("city").or_insert(Value::Null);
            }
        }
        Some(("solar.set", json!({"physics": c.name, "solar": v})))
    };
    if key == "solar" {
        return set(new.as_bool()?.then(|| c.solar.clone().unwrap_or_default()));
    }
    let mut l = c.solar.clone().unwrap_or_default();
    let k = key.strip_prefix("solar.")?;
    // the parts of a sun from the calendar
    let calendar = |l: &mut SolarLoad| {
        if !matches!(l.sun, SunPosition::Calendar { .. }) {
            l.sun = SunPosition::default();
        }
    };
    match k {
        "city" => {
            let city = find_city(new.as_str()?)?;
            calendar(&mut l);
            if let SunPosition::Calendar {
                latitude,
                longitude,
                utc_offset,
                city: name,
                ..
            } = &mut l.sun
            {
                *latitude = city.latitude;
                *longitude = city.longitude;
                *utc_offset = city.utc_offset;
                *name = Some(city.name.to_string());
            }
        }
        "sun" => match new.as_str()? {
            "calendar" => calendar(&mut l),
            "direction" => {
                let towards = l
                    .state(l.up.unwrap_or([0.0, 0.0, 1.0]), 0.0)
                    .map(|s| s.towards)
                    .unwrap_or([0.0, -1.0, 1.0]);
                l.sun = SunPosition::Direction {
                    towards_sun: towards,
                };
            }
            _ => return None,
        },
        "towards_sun" => {
            l.sun = SunPosition::Direction {
                towards_sun: serde_json::from_value(new).ok()?,
            }
        }
        "date" | "time" | "utc_offset" | "latitude" | "longitude" => {
            calendar(&mut l);
            let SunPosition::Calendar {
                year,
                month,
                day,
                hour,
                utc_offset,
                latitude,
                longitude,
                city,
            } = &mut l.sun
            else {
                return None;
            };
            match k {
                "date" => (*year, *month, *day) = date(new.as_str()?)?,
                "time" => *hour = hours(new.as_str()?)?,
                "utc_offset" => *utc_offset = new.as_f64()?,
                "latitude" => {
                    *latitude = new.as_f64()?;
                    *city = None;
                }
                _ => {
                    *longitude = new.as_f64()?;
                    *city = None;
                }
            }
        }
        "irradiance" => {
            l.irradiance = match new.as_str()? {
                "clear_sky" => Irradiance::default(),
                "fixed" => Irradiance::Fixed {
                    direct_normal: 800.0,
                    diffuse_horizontal: 100.0,
                },
                _ => return None,
            }
        }
        "model" | "tau_b" | "tau_d" => {
            if !matches!(l.irradiance, Irradiance::ClearSky { .. }) {
                l.irradiance = Irradiance::default();
            }
            let Irradiance::ClearSky {
                model,
                tau_b,
                tau_d,
            } = &mut l.irradiance
            else {
                return None;
            };
            match k {
                "model" => *model = serde_json::from_value(new).ok()?,
                "tau_b" => *tau_b = new.as_f64()?,
                _ => *tau_d = new.as_f64()?,
            }
        }
        "direct_normal" | "diffuse_horizontal" => {
            let Irradiance::Fixed {
                direct_normal,
                diffuse_horizontal,
            } = &mut l.irradiance
            else {
                return None;
            };
            if k == "direct_normal" {
                *direct_normal = new.as_f64()?;
            } else {
                *diffuse_horizontal = new.as_f64()?;
            }
        }
        "sunshine" => l.sunshine = new.as_f64()?,
        "north" => l.north = serde_json::from_value(new).ok()?,
        "ground_reflectance" => l.ground_reflectance = new.as_f64()?,
        "shading" => l.shading = new.as_bool()?,
        "follow_run_time" => l.follow_run_time = new.as_bool()?,
        _ => return None,
    }
    set(Some(l))
}

/// The command for a change of a wall's solar rows (`key` without its `solar.`):
/// `absorptivity` and `transmissivity` (null: back to 1 and 0), and `black` (both back: the
/// wall absorbs all the sun and lets none through); a transmissivity leaves the absorptivity at
/// most what is left of 1.
pub(super) fn boundary_edit(
    region: &str,
    name: &str,
    b: &Boundary,
    key: &str,
    new: Value,
) -> Option<(&'static str, Value)> {
    let mut x = b.solar.unwrap_or_default();
    match key {
        "absorptivity" => x.absorptivity = new.as_f64().unwrap_or(1.0),
        "transmissivity" => {
            x.transmissivity = new.as_f64().unwrap_or(0.0);
            x.absorptivity = x
                .absorptivity
                .min(((1.0 - x.transmissivity) * 1e9).round() / 1e9)
                .max(0.0);
        }
        "black" => x = SurfaceSolar::default(),
        _ => return None,
    }
    let x = (x != SurfaceSolar::default()).then_some(x);
    Some((
        "boundary.solar",
        json!({"region": region, "name": name, "solar": x}),
    ))
}

const MONTHS: [&str; 12] = [
    "Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec",
];

/// A compass point for an azimuth, degrees from north towards east.
fn compass_point(a: f64) -> &'static str {
    const P: [&str; 8] = ["N", "NE", "E", "SE", "S", "SW", "W", "NW"];
    P[(((a.rem_euclid(360.0) + 22.5) / 45.0) as usize) % 8]
}

impl Panel<'_> {
    /// The solar load of physics `c`.
    pub(super) fn solar(&mut self, ui: &mut egui::Ui, c: &Continuum) {
        let on = c.solar.is_some();
        let why = if on {
            None
        } else if c.free_surface() {
            Some("the two-phase (VOF) solver does not apply solar loads yet")
        } else {
            None
        };
        self.check(ui, "solar", "Solar load", on, why);
        let Some(l) = &c.solar else { return };
        let o = |v: &str, l: &str| (v.to_string(), l.to_string(), None);
        let calendar = matches!(l.sun, SunPosition::Calendar { .. });
        self.pick(
            ui,
            "solar.sun",
            "   Sun",
            if calendar { "calendar" } else { "direction" },
            &[
                o("calendar", "From the date, time and place"),
                o("direction", "A direction I give"),
            ],
        );
        match &l.sun {
            SunPosition::Calendar {
                year,
                month,
                day,
                hour,
                utc_offset,
                latitude,
                longitude,
                city,
            } => {
                let mut cities: Vec<(String, String, Option<String>)> =
                    CITIES.iter().map(|x| o(x.name, x.name)).collect();
                let current = city.clone().unwrap_or_default();
                if city.is_none() {
                    cities.insert(0, o("", "(a place of my own)"));
                }
                self.pick(ui, "solar.city", "      City", &current, &cities);
                self.num(
                    ui,
                    "solar.latitude",
                    "      Latitude, ° north",
                    *latitude,
                    "",
                    Dim::NONE,
                );
                self.num(
                    ui,
                    "solar.longitude",
                    "      Longitude, ° east",
                    *longitude,
                    "",
                    Dim::NONE,
                );
                let shown = format!("{year:04}-{month:02}-{day:02}");
                self.text_row(ui, "solar.date", "      Date", &shown, "YYYY-MM-DD");
                self.text_row(
                    ui,
                    "solar.time",
                    "      Local clock time",
                    &clock(*hour),
                    "hh:mm",
                );
                self.num(
                    ui,
                    "solar.utc_offset",
                    &format!("      Hours ahead of UTC ({})", utc_label(*utc_offset)),
                    *utc_offset,
                    "",
                    Dim::NONE,
                );
                if let (noon, Some((rise, set))) =
                    sun_times(*year, *month, *day, *utc_offset, *latitude, *longitude)
                {
                    text(
                        ui,
                        "      Sunrise, noon, sunset",
                        egui::RichText::new(format!(
                            "{} · {} · {} on {day} {}",
                            clock(rise),
                            clock(noon),
                            clock(set),
                            MONTHS[(*month as usize).clamp(1, 12) - 1]
                        ))
                        .weak(),
                    );
                }
            }
            SunPosition::Direction { towards_sun } => {
                self.vec3(
                    ui,
                    "solar.towards_sun",
                    "      Towards the sun",
                    *towards_sun,
                    "",
                    Dim::NONE,
                );
            }
        }
        let clear = matches!(l.irradiance, Irradiance::ClearSky { .. });
        self.pick(
            ui,
            "solar.irradiance",
            "   Sunshine from",
            if clear { "clear_sky" } else { "fixed" },
            &[
                o("clear_sky", "Clear sky (ASHRAE)"),
                o("fixed", "Values I give"),
            ],
        );
        match l.irradiance {
            Irradiance::ClearSky {
                model,
                tau_b,
                tau_d,
            } => {
                let m = if model == ClearSkyModel::Ashrae2013 {
                    "ashrae2013"
                } else {
                    "ashrae2009"
                };
                self.pick(
                    ui,
                    "solar.model",
                    "      Clear-sky model",
                    m,
                    &[
                        o("ashrae2013", "ASHRAE 2013 (2017, 2021)"),
                        o("ashrae2009", "ASHRAE 2009"),
                    ],
                );
                self.num(
                    ui,
                    "solar.tau_b",
                    "      Beam optical depth τ_b",
                    tau_b,
                    "",
                    Dim::NONE,
                );
                self.num(
                    ui,
                    "solar.tau_d",
                    "      Diffuse optical depth τ_d",
                    tau_d,
                    "",
                    Dim::NONE,
                );
                self.num(
                    ui,
                    "solar.sunshine",
                    "      Sunshine factor",
                    l.sunshine,
                    "",
                    Dim::NONE,
                );
            }
            Irradiance::Fixed {
                direct_normal,
                diffuse_horizontal,
            } => {
                self.num(
                    ui,
                    "solar.direct_normal",
                    "      Direct normal irradiance",
                    direct_normal,
                    "W/m²",
                    Dim::NONE,
                );
                self.num(
                    ui,
                    "solar.diffuse_horizontal",
                    "      Diffuse horizontal irradiance",
                    diffuse_horizontal,
                    "W/m²",
                    Dim::NONE,
                );
            }
        }
        self.vec3(
            ui,
            "solar.north",
            "   North in the model",
            l.north,
            "",
            Dim::NONE,
        );
        let up = l.up_for(c);
        let how = if up.is_auto() {
            "against gravity, or +Z"
        } else {
            "given"
        };
        text(
            ui,
            "   Zenith in the model",
            egui::RichText::new(format!(
                "[{:.3}, {:.3}, {:.3}] ({how})",
                up.value[0], up.value[1], up.value[2]
            ))
            .weak(),
        );
        self.num(
            ui,
            "solar.ground_reflectance",
            "   Ground reflectance",
            l.ground_reflectance,
            "",
            Dim::NONE,
        );
        self.check(
            ui,
            "solar.shading",
            "   Shadows of the model's walls",
            l.shading,
            None,
        );
        if c.time == fluidcraft_case::setup::Time::Transient && calendar {
            self.check(
                ui,
                "solar.follow_run_time",
                "   The sun moves with the run's time",
                l.follow_run_time,
                None,
            );
        }
        match l.state(up.value, 0.0) {
            Ok(st) => {
                let where_ = if st.elevation > 0.0 {
                    format!(
                        "{:.1}° elevation, azimuth {:.0}° ({})",
                        st.elevation,
                        st.azimuth,
                        compass_point(st.azimuth)
                    )
                } else {
                    format!("{:.1}° below the horizon", -st.elevation)
                };
                text(ui, "   The sun now", egui::RichText::new(where_).weak());
                text(
                    ui,
                    "   Sunshine now",
                    egui::RichText::new(format!(
                        "direct {:.0} W/m², diffuse {:.0} W/m²",
                        st.direct_normal, st.diffuse_horizontal
                    ))
                    .weak(),
                );
            }
            Err(e) => text(
                ui,
                "   The sun now",
                egui::RichText::new(e).color(crate::preflight::ERR),
            ),
        }
        let heat = if c.energy.is_some() {
            "warms the air next to the walls"
        } else {
            "switch heat on for it to warm anything"
        };
        text(
            ui,
            "   Fields",
            egui::RichText::new(format!("Solar heat flux, Sunlit ({heat})")).weak(),
        );
    }

    /// A no-slip wall's solar absorptivity and transmissivity, when its physics has a solar load
    /// (or the wall has them).
    pub(super) fn boundary_solar(&mut self, ui: &mut egui::Ui, region: &str, b: &Boundary) {
        let s = self.s;
        let sun = s
            .regions
            .by_name(region)
            .and_then(|r| s.physics.by_name(&r.physics))
            .is_some_and(|c| c.solar.is_some());
        if !(sun && matches!(b.kind, BoundaryKind::Wall { slip: false })) && b.solar.is_none() {
            return;
        }
        for (key, label, value, hint) in [
            (
                "solar.absorptivity",
                "Solar absorptivity",
                b.solar.map(|x| x.absorptivity),
                "1 (black)",
            ),
            (
                "solar.transmissivity",
                "Solar transmissivity",
                b.solar.map(|x| x.transmissivity),
                "0 (opaque)",
            ),
        ] {
            crate::app::field(ui, label).on_hover_text(
                fluidcraft_api::glossary::lookup(label)
                    .map(fluidcraft_api::glossary::tooltip)
                    .unwrap_or_default(),
            );
            crate::app::in_row(ui, |ui| {
                if let Some(v) = self.num_box(ui, key, label, value, "", Dim::NONE, 90.0, hint) {
                    self.change(key, json!(v));
                }
                if b.solar.is_some()
                    && key == "solar.absorptivity"
                    && ui
                        .small_button("Black")
                        .on_hover_text("Absorb all the sun and let none through (the default)")
                        .clicked()
                {
                    self.change("solar.black", Value::Null);
                }
            });
            ui.end_row();
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::setupprops::{edit_for, show};
    use crate::setuptree::{Model, SetupNode};

    /// A wind tunnel on the finite-volume method, with heat: the part's surface is a no-slip
    /// wall.
    fn session() -> (fluidcraft_api::Session, String) {
        let mut session = fluidcraft_api::Session::default();
        let t: fluidcraft::model::TemplateInputs =
            serde_json::from_value(json!({"template": "wind_tunnel", "speed": 2.0})).unwrap();
        session.case = fluidcraft::case::Case::from_template(&t);
        let p = session.case.setup.physics.get(0).unwrap().name.clone();
        fluidcraft_api::execute(
            &mut session,
            "energy.set",
            json!({"physics": p, "energy": {"initial_temperature": 293.15}}),
        )
        .unwrap();
        (session, p)
    }

    #[test]
    fn solar_settings_are_commands_the_api_takes() {
        let (mut session, p) = session();
        let node = SetupNode::Model(p.clone(), Model::Solar);
        let wall = SetupNode::Boundary("Tunnel".into(), "Part surface".into());
        let steps: Vec<(&SetupNode, &str, Value)> = vec![
            (&node, "solar", json!(true)),
            (&node, "solar.city", json!("Bergen")),
            (&node, "solar.date", json!("2026-06-21")),
            (&node, "solar.time", json!("13:30")),
            (&node, "solar.utc_offset", json!(2.0)),
            (&node, "solar.latitude", json!(60.0)),
            (&node, "solar.model", json!("ashrae2009")),
            (&node, "solar.tau_b", json!(0.4)),
            (&node, "solar.tau_d", json!(2.2)),
            (&node, "solar.sunshine", json!(0.8)),
            (&node, "solar.north", json!([1.0, 0.0, 0.0])),
            (&node, "solar.ground_reflectance", json!(0.3)),
            (&node, "solar.irradiance", json!("fixed")),
            (&node, "solar.direct_normal", json!(700.0)),
            (&node, "solar.diffuse_horizontal", json!(90.0)),
            (&node, "solar.sun", json!("direction")),
            (&node, "solar.towards_sun", json!([0.0, -1.0, 1.0])),
            (&node, "solar.longitude", json!(10.0)),
            (&node, "solar.shading", json!(false)),
            (&wall, "solar.absorptivity", json!(0.6)),
            (&wall, "solar.transmissivity", json!(0.8)),
            (&wall, "solar.black", Value::Null),
            (&node, "solar", json!(false)),
        ];
        for (n, key, v) in steps {
            let before = session.case.setup.clone();
            let (id, params) = edit_for(&session.case.setup, n, key, v.clone())
                .unwrap_or_else(|| panic!("no setting {key}"));
            fluidcraft_api::execute(&mut session, id, params.clone())
                .unwrap_or_else(|e| panic!("{key} = {v}: {id} {params}: {}", e.message));
            assert_ne!(session.case.setup, before, "{key} = {v} changed nothing");
            let c = session.case.setup.physics.by_name(&p).unwrap();
            let b = session
                .case
                .setup
                .regions
                .by_name("Tunnel")
                .unwrap()
                .boundaries
                .by_name("Part surface")
                .unwrap();
            match key {
                "solar.city" => assert!(
                    matches!(&c.solar.as_ref().unwrap().sun, SunPosition::Calendar { city: Some(x), utc_offset, .. } if x == "Bergen" && *utc_offset == 1.0)
                ),
                "solar.time" => assert!(
                    matches!(c.solar.as_ref().unwrap().sun, SunPosition::Calendar { hour, month: 6, day: 21, .. } if hour == 13.5)
                ),
                // a place of one's own is no longer the city's
                "solar.latitude" => assert!(
                    matches!(&c.solar.as_ref().unwrap().sun, SunPosition::Calendar { city: None, latitude, .. } if *latitude == 60.0)
                ),
                "solar.sunshine" => assert_eq!(
                    c.solar.as_ref().unwrap().irradiance,
                    Irradiance::ClearSky {
                        model: ClearSkyModel::Ashrae2009,
                        tau_b: 0.4,
                        tau_d: 2.2
                    }
                ),
                "solar.diffuse_horizontal" => assert_eq!(
                    c.solar.as_ref().unwrap().irradiance,
                    Irradiance::Fixed {
                        direct_normal: 700.0,
                        diffuse_horizontal: 90.0
                    }
                ),
                // the direction starts where the sun stood
                "solar.sun" => assert!(
                    matches!(c.solar.as_ref().unwrap().sun, SunPosition::Direction { towards_sun } if towards_sun[2] > 0.5)
                ),
                // a calendar part brings the calendar back
                "solar.longitude" => assert!(
                    matches!(c.solar.as_ref().unwrap().sun, SunPosition::Calendar { longitude, .. } if longitude == 10.0)
                ),
                "solar.absorptivity" => assert_eq!(
                    b.solar,
                    Some(SurfaceSolar {
                        absorptivity: 0.6,
                        transmissivity: 0.0
                    })
                ),
                // glazing: what it lets through it does not absorb
                "solar.transmissivity" => {
                    let x = b.solar.unwrap();
                    assert!(
                        (x.absorptivity - 0.2).abs() < 1e-12 && x.transmissivity == 0.8,
                        "{x:?}"
                    );
                }
                "solar.black" => assert_eq!(b.solar, None),
                _ => {}
            }
        }
        assert!(session
            .case
            .setup
            .physics
            .by_name(&p)
            .unwrap()
            .solar
            .is_none());
        // no such city, date or clock time
        let s = &session.case.setup;
        assert!(edit_for(s, &node, "solar.city", json!("Atlantis")).is_none());
        assert!(edit_for(s, &node, "solar.date", json!("2026-13-01")).is_none());
        assert!(edit_for(s, &node, "solar.time", json!("half past one")).is_none());
        assert!(edit_for(s, &node, "solar.colour", json!(1)).is_none());
    }

    #[test]
    fn the_solar_panel_draws_each_value_once() {
        let (mut session, p) = session();
        for (id, params) in [
            ("solar.set", json!({"physics": p, "city": "Oslo"})),
            (
                "boundary.solar",
                json!({"region": "Tunnel", "name": "Part surface", "solar": {"absorptivity": 0.3, "transmissivity": 0.6}}),
            ),
        ] {
            fluidcraft_api::execute(&mut session, id, params).unwrap();
        }
        crate::setupprops::tests::nothing_is_cut_off(&session.case);
        let ctx = egui::Context::default();
        let input = || egui::RawInput {
            screen_rect: Some(egui::Rect::from_min_size(
                egui::Pos2::ZERO,
                egui::vec2(340.0, 3000.0),
            )),
            ..Default::default()
        };
        let fixed = json!({"physics": p, "solar": {"sun": {"type": "direction", "towards_sun": [0.0, -1.0, 1.0]}, "irradiance": {"type": "fixed", "direct_normal": 800.0, "diffuse_horizontal": 100.0}}});
        for round in 0..2 {
            if round == 1 {
                fluidcraft_api::execute(&mut session, "solar.set", fixed.clone()).unwrap();
            }
            for n in [
                SetupNode::Model(p.clone(), Model::Solar),
                SetupNode::Boundary("Tunnel".into(), "Part surface".into()),
            ] {
                for _ in 0..2 {
                    let mut asked = None;
                    let mut out = ctx.run_ui(input(), |ui| {
                        asked = Some(show(ui, &session.case, None, &n))
                    });
                    let shapes = std::mem::take(&mut out.shapes);
                    out.drop_without_applying_deltas();
                    let mut text = vec![];
                    fn walk(s: &egui::Shape, out: &mut Vec<String>) {
                        match s {
                            egui::Shape::Text(t) => out.push(t.galley.text().to_string()),
                            egui::Shape::Vec(v) => v.iter().for_each(|s| walk(s, out)),
                            _ => {}
                        }
                    }
                    shapes.iter().for_each(|c| walk(&c.shape, &mut text));
                    assert!(
                        !text.iter().any(|t| t.contains("widget ID")),
                        "{}: two widgets share an id",
                        n.path()
                    );
                    let asked = asked.unwrap();
                    assert!(
                        asked.commands.is_empty() && asked.errors.is_empty(),
                        "{}: drawing asked for something: {:?}",
                        n.path(),
                        asked.errors
                    );
                    let has = |w: &str| text.iter().any(|t| t.contains(w));
                    match (&n, round) {
                        (SetupNode::Model(..), 0) => assert!(
                            has("Oslo")
                                && has("Sunrise, noon, sunset")
                                && has("Beam optical depth"),
                            "{text:?}"
                        ),
                        (SetupNode::Model(..), _) => assert!(
                            has("Towards the sun")
                                && has("Direct normal irradiance")
                                && !has("Sunrise"),
                            "{text:?}"
                        ),
                        _ => assert!(
                            has("Solar absorptivity") && has("Solar transmissivity"),
                            "{text:?}"
                        ),
                    }
                }
            }
        }
    }

    #[test]
    fn solar_labels_have_glossary_entries() {
        for l in [
            "Solar load",
            "Solar absorptivity",
            "Solar transmissivity",
            "Sunshine factor",
            "Ground reflectance",
            "Direct normal irradiance",
            "Diffuse horizontal irradiance",
            "Solar heat flux",
            "Sunlit",
        ] {
            assert!(
                fluidcraft_api::glossary::lookup(l).is_some(),
                "\"{l}\" has no glossary entry"
            );
        }
        assert_eq!(Model::Solar.label(), "Solar load");
        assert_eq!(Model::from_key("solar"), Some(Model::Solar));
    }

    #[test]
    fn dates_and_clock_times() {
        assert_eq!(date("2026-07-21"), Some((2026, 7, 21)));
        assert_eq!(date("2026-02-30"), None);
        assert_eq!(hours("13:30"), Some(13.5));
        assert_eq!(hours("9"), Some(9.0));
        assert_eq!(hours("25:00"), None);
        assert_eq!(compass_point(181.0), "S");
        assert_eq!(compass_point(350.0), "N");
    }
}
