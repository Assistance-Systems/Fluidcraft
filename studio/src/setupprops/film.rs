// SPDX-License-Identifier: AGPL-3.0-or-later
//! Properties of a physics' liquid film on walls, and of the film at a boundary: on the physics
//! (and its Liquid film node) the film on or off, its walls and feeds, its liquid (density,
//! viscosity, surface tension and, with heat, its temperature and boiling point), its Courant
//! number and the steps a steady run takes to settle it; on a no-slip wall the Liquid film tick
//! and the film's thickness at the start; on another boundary beside a film the liquid fed into
//! the film over the edges they share. Each change is a `film.set` or `boundary.film` command.
//! With heat on in the physics the film's heat exchange, evaporation and icing have rows of
//! their own (`film.heat`, `film.evaporation`, `film.icing`), and an iced wall the ice on it at
//! the start.

use super::{text, Panel};
use eframe::egui;
use fluidcraft_case::film::{FilmFeed, LiquidFilm};
use fluidcraft_case::film_heat::{self as fh, FilmEvaporation, FilmHeat, SALINITY_LIMIT};
use fluidcraft_case::setup::{Boundary, BoundaryKind, Continuum, Setup, Time};
use fluidcraft_case::units::{Dim, In};
use serde_json::{json, Value};

/// Whether `key` of a physics' or a boundary's panel belongs to the film's rows.
pub(super) fn is_key(key: &str) -> bool {
    key == "film" || key.starts_with("film.")
}

/// The `film.set` command for a change of the film rows of physics `c`: `film` (on/off),
/// `film.density` (kg/m³), `film.viscosity` (Pa s), `film.surface_tension` (N/m),
/// `film.temperature` and `film.boiling_point` (K), `film.courant` and `film.settle_steps`.
pub(super) fn edit(c: &Continuum, key: &str, new: Value) -> Option<(&'static str, Value)> {
    let physics = c.name.as_str();
    if ["film.heat", "film.evaporation", "film.icing"].iter().any(|k| key.starts_with(k)) {
        return heat_edit(c, key, &new);
    }
    if key == "film" {
        let f = new.as_bool()?.then(|| c.film.clone().unwrap_or_default());
        return Some(("film.set", json!({"physics": physics, "film": f})));
    }
    let mut f = c.film.clone()?;
    let x = new.as_f64().filter(|x| x.is_finite())?;
    match key.strip_prefix("film.")? {
        "density" => f.density = x,
        "viscosity" => f.liquid.viscosity = x,
        "surface_tension" => f.liquid.surface_tension = x,
        "temperature" => f.liquid.temperature = x,
        "boiling_point" => f.liquid.boiling_point = x,
        "courant" => f.courant = x.max(0.0),
        "settle_steps" => f.settle_steps = x.round().clamp(0.0, f64::from(u32::MAX)) as u32,
        _ => return None,
    }
    Some(("film.set", json!({"physics": physics, "film": f})))
}

/// The command for a change of the heat, evaporation and icing rows of the film of physics `c`:
/// `film.heat`, `film.evaporation` and `film.icing` (on/off) are the commands of the same
/// names, and so are their settings: `film.heat.conductivity` (W/(m K)),
/// `film.evaporation.humidity` (a share; null: automatic), `film.icing.salinity` (g/kg),
/// `film.icing.airspeed` (m/s; null: the fastest inlet's), `film.icing.duration` (s) and
/// `film.icing.brine_entrapment` (a share).
fn heat_edit(c: &Continuum, key: &str, new: &Value) -> Option<(&'static str, Value)> {
    let f = c.film.as_ref()?;
    let physics = c.name.as_str();
    let num = new.as_f64().filter(|x| x.is_finite());
    let on = new.as_bool();
    match key {
        "film.heat" => Some(("film.heat", json!({"physics": physics, "heat": on?.then(|| f.heat.clone().unwrap_or_default())}))),
        "film.heat.conductivity" => Some(("film.heat", json!({"physics": physics, "heat": FilmHeat { conductivity: num? }}))),
        "film.evaporation" => Some(("film.evaporation", json!({"physics": physics, "evaporation": on?.then(|| f.evaporation.clone().unwrap_or_default())}))),
        "film.evaporation.humidity" => {
            let e = FilmEvaporation { relative_humidity: num.map(|x| x.clamp(0.0, 1.0)) };
            Some(("film.evaporation", json!({"physics": physics, "evaporation": e})))
        }
        "film.icing" => Some(("film.icing", json!({"physics": physics, "icing": on?.then(|| f.icing.clone().unwrap_or_default())}))),
        _ => {
            let mut i = f.icing.clone()?;
            match key.strip_prefix("film.icing.")? {
                "salinity" => i.salinity = num?.clamp(0.0, SALINITY_LIMIT),
                "airspeed" => i.airspeed = num.map(|x| x.max(0.0)),
                "duration" => i.duration = num?.max(0.0),
                "brine_entrapment" => i.brine_entrapment = num?.clamp(0.0, 0.99),
                _ => return None,
            }
            Some(("film.icing", json!({"physics": physics, "icing": i})))
        }
    }
}

/// The command for a change of the film rows of boundary `name` of `region`: `film` (the Liquid
/// film tick), `film.initial_thickness` and `film.initial_ice` (m) are `boundary.film`;
/// `film.feed` (kg/s; null or 0: none) is a `film.set` of the region's physics with the feed at
/// this boundary changed.
pub(super) fn boundary_edit(s: &Setup, region: &str, name: &str, key: &str, new: Value) -> Option<(&'static str, Value)> {
    let r = s.regions.by_name(region)?;
    let c = s.physics.by_name(&r.physics)?;
    match key {
        "film" => {
            let wall = new.as_bool()?.then(|| c.film.as_ref().and_then(|f| f.wall(name)).cloned().unwrap_or_default());
            Some(("boundary.film", json!({"region": region, "name": name, "film": wall})))
        }
        "film.initial_thickness" => {
            let mut w = c.film.as_ref()?.wall(name)?.clone();
            w.initial_thickness = new.as_f64().filter(|x| x.is_finite())?.max(0.0);
            Some(("boundary.film", json!({"region": region, "name": name, "film": w})))
        }
        "film.initial_ice" => {
            let mut w = c.film.as_ref()?.wall(name)?.clone();
            w.initial_ice = new.as_f64().filter(|x| x.is_finite())?.max(0.0);
            Some(("boundary.film", json!({"region": region, "name": name, "film": w})))
        }
        "film.feed" => {
            let mut f = c.film.clone()?;
            f.feeds.retain(|x| x.boundary != name);
            if let Some(m) = new.as_f64().filter(|x| x.is_finite() && *x > 0.0) {
                f.feeds.push(FilmFeed { boundary: name.into(), mass_flow: m });
            }
            Some(("film.set", json!({"physics": c.name, "film": f})))
        }
        _ => None,
    }
}

impl Panel<'_> {
    /// The liquid film of physics `c`: on the physics node and on its Liquid film node.
    pub(super) fn film(&mut self, ui: &mut egui::Ui, c: &Continuum) {
        let why_not = (c.film.is_none() && c.free_surface()).then_some("liquid films are solved with single-phase flow, not with a free surface");
        self.check(ui, "film", "Liquid film", c.film.is_some(), why_not);
        let Some(f) = &c.film else { return };
        let walls: Vec<&str> = f.walls.iter().map(|w| w.boundary.as_str()).collect();
        let on = if walls.is_empty() { "no wall yet: tick Liquid film on the walls it runs on".to_string() } else { walls.join(", ") };
        text(ui, "On the walls", on);
        if !f.feeds.is_empty() {
            let feeds: Vec<String> = f.feeds.iter().map(|x| format!("{} ({:.3e} kg/s)", x.boundary, x.mass_flow)).collect();
            text(ui, "Fed in at", feeds.join(", "));
        }
        self.num(ui, "film.density", "Liquid density", f.density, "kg/m³", Dim::DENSITY);
        self.num(ui, "film.viscosity", "Liquid viscosity", f.liquid.viscosity, "Pa·s", Dim::DYNAMIC_VISCOSITY);
        self.num(ui, "film.surface_tension", "Surface tension", f.liquid.surface_tension, "N/m", Dim::FORCE_PER_LENGTH);
        if c.energy.is_some() {
            self.num(ui, "film.temperature", "Liquid temperature", f.liquid.temperature, "°C", Dim::TEMPERATURE);
            self.num(ui, "film.boiling_point", "Boiling point", f.liquid.boiling_point, "°C", Dim::TEMPERATURE);
        }
        self.film_heat(ui, c, f);
        self.num(ui, "film.courant", "Film Courant number", f.courant_value(), "", Dim::NONE);
        if c.time == Time::Steady {
            self.num(ui, "film.settle_steps", "Most steps to settle a steady film", f64::from(f.settle_limit()), "", Dim::NONE);
        }
        if let Some(p) = f.problem() {
            text(ui, "", egui::RichText::new(p).color(crate::preflight::ERR));
        }
    }

    /// The heat exchange, evaporation and icing of film `f` of physics `c`: each needs heat (the
    /// energy equation) on in the physics, and evaporation and icing keep the film's heat on.
    fn film_heat(&mut self, ui: &mut egui::Ui, c: &Continuum, f: &LiquidFilm) {
        let no_energy = c.energy.is_none().then_some("the film's heat, evaporation and icing need heat (the energy equation) on in the physics");
        let heat_why = if f.evaporation.is_some() || f.icing.is_some() {
            Some("evaporation and icing keep the film's heat on: switch them off first")
        } else {
            no_energy.filter(|_| f.heat.is_none())
        };
        self.check(ui, "film.heat", "Film heat", fh::thermal(f), heat_why);
        if fh::thermal(f) {
            self.num(ui, "film.heat.conductivity", "Liquid thermal conductivity", fh::heat_of(f).conductivity, "W/(m·K)", Dim::CONDUCTIVITY);
        }
        self.check(ui, "film.evaporation", "Film evaporation", f.evaporation.is_some(), no_energy.filter(|_| f.evaporation.is_none()));
        if let Some(e) = &f.evaporation {
            if fh::gas_has_vapour(c) {
                text(ui, "Humidity of the air over the film", "the gas's own water vapour");
            } else {
                let (auto, _) = FilmEvaporation::default().humidity(f.icing.is_some());
                let hint = format!("auto: {:.0} %", 100.0 * auto);
                self.optional_num(ui, "film.evaporation.humidity", "Humidity of the air over the film", e.relative_humidity, "%", Dim::NONE, &hint, "Use the automatic humidity");
            }
        }
        self.check(ui, "film.icing", "Film icing", f.icing.is_some(), no_energy.filter(|_| f.icing.is_none()));
        if let Some(i) = &f.icing {
            self.num_in_unit(ui, "film.icing.salinity", "Salinity of the water", i.salinity, "g/kg", Dim::NONE);
            if i.salinity > 0.0 {
                self.num(ui, "film.icing.brine_entrapment", "Brine trapped in the ice", i.entrapment_value(), "%", Dim::NONE);
            }
            let hint = format!("auto: {:.1}, the fastest inlet", In(fh::fastest_inlet(self.s, c), "m/s"));
            self.optional_num(ui, "film.icing.airspeed", "Airspeed for kinetic heating", i.airspeed, "m/s", Dim::VELOCITY, &hint, "Use the fastest inlet's speed");
            if c.time == Time::Steady {
                self.num(ui, "film.icing.duration", "Icing time of a steady run", i.duration_value(), "min", Dim::TIME);
            }
        }
    }

    /// The liquid film at boundary `b` of `region`: on a no-slip wall the Liquid film tick and,
    /// ticked, the film's thickness (and with icing the ice's) at the start; on a boundary beside
    /// a film that is not one of its walls, the liquid fed into the film over the edges they
    /// share.
    pub(super) fn boundary_film(&mut self, ui: &mut egui::Ui, region: &str, b: &Boundary) {
        let s = self.s;
        let Some(c) = s.regions.by_name(region).and_then(|r| s.physics.by_name(&r.physics)) else {
            return;
        };
        if c.free_surface() && c.film.is_none() {
            return;
        }
        let film = c.film.as_ref();
        let wall = film.and_then(|f| f.wall(&b.name));
        if matches!(b.kind, BoundaryKind::Wall { slip: false }) || wall.is_some() {
            self.check(ui, "film", "Liquid film", wall.is_some(), None);
            if let Some(w) = wall {
                self.num(ui, "film.initial_thickness", "Film thickness at the start", w.initial_thickness, "mm", Dim::LENGTH);
                if film.is_some_and(|f| f.icing.is_some()) || w.initial_ice > 0.0 {
                    self.num(ui, "film.initial_ice", "Ice thickness at the start", w.initial_ice, "mm", Dim::LENGTH);
                }
                return;
            }
        }
        let Some(f) = film.filter(|f| !f.walls.is_empty()) else {
            return;
        };
        let fed = f.feeds.iter().find(|x| x.boundary == b.name).map(|x| x.mass_flow);
        self.optional_num(ui, "film.feed", "Liquid fed into the film here", fed, "kg/s", Dim::MASS_FLOW, "none", "Feed no liquid into the film here");
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use fluidcraft_case::setup::SetupEdit;

    /// The wind tunnel with its first wall as the film's.
    fn setup() -> (Setup, String, String, String) {
        let air = fluidcraft_case::setup::material("Air").unwrap();
        let s = fluidcraft_case::setup::templates::wind_tunnel("part.stl".into(), 1.0, 10.0, air);
        let r = s.regions.0[0].name.clone();
        let wall = s.regions.0[0].boundaries.iter().find(|b| matches!(b.kind, BoundaryKind::Wall { slip: false })).unwrap().name.clone();
        let inlet = s.regions.0[0].boundaries.iter().find(|b| matches!(b.kind, BoundaryKind::Inlet { .. })).unwrap().name.clone();
        (s, r, wall, inlet)
    }

    fn apply(s: &mut Setup, f: impl FnOnce(&Setup) -> Option<(&'static str, Value)>) {
        let (id, mut p) = f(s).expect("a command");
        p["command"] = json!(id);
        let e: SetupEdit = serde_json::from_value(p).unwrap_or_else(|e| panic!("{id}: {e}"));
        s.apply(e).unwrap();
    }

    #[test]
    fn film_rows_become_commands_the_setup_takes() {
        let (mut s, r, wall, inlet) = setup();
        // the tick on a wall gives the physics a water film on it
        apply(&mut s, |s| boundary_edit(s, &r, &wall, "film", json!(true)));
        let f = s.physics.0[0].film.clone().expect("a film");
        assert_eq!(f.walls.len(), 1);
        assert_eq!(f.walls[0].boundary, wall);
        apply(&mut s, |s| boundary_edit(s, &r, &wall, "film.initial_thickness", json!(1e-4)));
        assert_eq!(s.physics.0[0].film.as_ref().unwrap().walls[0].initial_thickness, 1e-4);
        // liquid fed in at the inlet beside it, then taken away again
        apply(&mut s, |s| boundary_edit(s, &r, &inlet, "film.feed", json!(0.01)));
        assert_eq!(s.physics.0[0].film.as_ref().unwrap().feeds, vec![FilmFeed { boundary: inlet.clone(), mass_flow: 0.01 }]);
        apply(&mut s, |s| boundary_edit(s, &r, &inlet, "film.feed", Value::Null));
        assert!(s.physics.0[0].film.as_ref().unwrap().feeds.is_empty());
        // the physics' rows
        let c = s.physics.0[0].name.clone();
        apply(&mut s, |s| edit(s.physics.by_name(&c).unwrap(), "film.viscosity", json!(2e-3)));
        apply(&mut s, |s| edit(s.physics.by_name(&c).unwrap(), "film.courant", json!(0.3)));
        apply(&mut s, |s| edit(s.physics.by_name(&c).unwrap(), "film.settle_steps", json!(5000.4)));
        let f = s.physics.0[0].film.clone().unwrap();
        assert!(f.liquid.viscosity == 2e-3 && f.courant == 0.3 && f.settle_steps == 5000);
        assert!(edit(s.physics.by_name(&c).unwrap(), "film.nonsense", json!(1.0)).is_none());
        // the tick off takes the wall out; the physics' tick off takes the film away
        apply(&mut s, |s| boundary_edit(s, &r, &wall, "film", json!(false)));
        assert!(s.physics.0[0].film.as_ref().unwrap().walls.is_empty());
        apply(&mut s, |s| edit(s.physics.by_name(&c).unwrap(), "film", json!(false)));
        assert!(s.physics.0[0].film.is_none());
        // a film wall must be a no-slip wall: the command says no for the inlet
        let (id, mut p) = boundary_edit(&s, &r, &inlet, "film", json!(true)).unwrap();
        p["command"] = json!(id);
        let e: SetupEdit = serde_json::from_value(p).unwrap();
        assert!(s.apply(e).is_err());
    }

    #[test]
    fn film_heat_rows_become_commands_the_setup_takes() {
        let (mut s, r, wall, _) = setup();
        apply(&mut s, |s| boundary_edit(s, &r, &wall, "film", json!(true)));
        let c = s.physics.0[0].name.clone();
        let film = |s: &Setup| s.physics.0[0].film.clone().unwrap();
        // the film's heat, with the liquid's conductivity
        apply(&mut s, |s| edit(s.physics.by_name(&c).unwrap(), "film.heat", json!(true)));
        apply(&mut s, |s| edit(s.physics.by_name(&c).unwrap(), "film.heat.conductivity", json!(0.55)));
        assert_eq!(film(&s).heat, Some(FilmHeat { conductivity: 0.55 }));
        // evaporation with a humidity, then the automatic one again
        apply(&mut s, |s| edit(s.physics.by_name(&c).unwrap(), "film.evaporation", json!(true)));
        apply(&mut s, |s| edit(s.physics.by_name(&c).unwrap(), "film.evaporation.humidity", json!(0.3)));
        assert_eq!(film(&s).evaporation.unwrap().relative_humidity, Some(0.3));
        apply(&mut s, |s| edit(s.physics.by_name(&c).unwrap(), "film.evaporation.humidity", Value::Null));
        assert_eq!(film(&s).evaporation.unwrap().relative_humidity, None);
        // sea spray icing for half an hour at 20 m/s, with ice on the wall at the start
        apply(&mut s, |s| edit(s.physics.by_name(&c).unwrap(), "film.icing", json!(true)));
        apply(&mut s, |s| edit(s.physics.by_name(&c).unwrap(), "film.icing.salinity", json!(35.0)));
        apply(&mut s, |s| edit(s.physics.by_name(&c).unwrap(), "film.icing.airspeed", json!(20.0)));
        apply(&mut s, |s| edit(s.physics.by_name(&c).unwrap(), "film.icing.duration", json!(1800.0)));
        apply(&mut s, |s| edit(s.physics.by_name(&c).unwrap(), "film.icing.brine_entrapment", json!(0.25)));
        let i = film(&s).icing.unwrap();
        assert!(i.salinity == 35.0 && i.airspeed == Some(20.0) && i.duration == 1800.0 && i.brine_entrapment == 0.25);
        apply(&mut s, |s| boundary_edit(s, &r, &wall, "film.initial_ice", json!(2e-3)));
        assert_eq!(film(&s).walls[0].initial_ice, 2e-3);
        // and off again, one by one
        for k in ["film.icing", "film.evaporation", "film.heat"] {
            apply(&mut s, |s| edit(s.physics.by_name(&c).unwrap(), k, json!(false)));
        }
        let f = film(&s);
        assert!(f.heat.is_none() && f.evaporation.is_none() && f.icing.is_none());
        // a setting of icing that is off is no command
        assert!(edit(s.physics.by_name(&c).unwrap(), "film.icing.salinity", json!(35.0)).is_none());
    }
}
