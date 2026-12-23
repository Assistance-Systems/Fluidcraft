// SPDX-License-Identifier: AGPL-3.0-or-later
//! Properties of a physics' gases and density model, and of the gases at a boundary: the
//! density model (constant, Boussinesq, or variable as an ideal-gas mixture at low Mach number),
//! the mixture (carrier gas, the other gases with their diffusivities, the turbulent Schmidt
//! number), the zones that release gas, and a boundary's mass fractions and mass flow. Each
//! change is a `density.set`, `species.*`, `release.*`, `boundary.species` or
//! `boundary.mass_flow` command.

use super::{text, Panel, SET};
use crate::quantity::sig6;
use eframe::egui;
use fluidcraft_case::properties::{Diffusion, MixtureTransport};
use fluidcraft_case::setup::{Boundary, BoundaryKind, Component, Continuum, DensityModel, ReleaseZone, Species, ZoneShape};
use fluidcraft_case::species::{library_gas, LIBRARY};
use fluidcraft_case::units::Dim;
use serde_json::{json, Value};

/// kg/s.
const MASS_FLOW: Dim = Dim::MASS_FLOW;

/// The fields of a release, as the last part of its keys (`release.<name>.<field>`).
const RELEASE_FIELDS: [&str; 12] =
    ["remove", "gas", "mass_flow", "start", "duration", "shape.type", "shape.centre", "shape.radius", "shape.min", "shape.max", "shape.axis", "shape.length"];

/// The mixture's transport (`species.transport`: "off", "mixture_averaged", "lewis",
/// "schmidt" or "constant"; `species.transport.lewis`, `.schmidt`, `.enthalpy_flux`) as a
/// `species.transport` command.
fn transport_edit(physics: &str, now: Option<MixtureTransport>, key: &str, new: Value) -> Option<(&'static str, Value)> {
    let t = match key {
        "transport" => match new.as_str()? {
            "off" => None,
            id => {
                let diffusion = match id {
                    "mixture_averaged" => Diffusion::MixtureAveraged,
                    "lewis" => Diffusion::Lewis { lewis: 1.0 },
                    "schmidt" => Diffusion::Schmidt { schmidt: 0.7 },
                    "constant" => Diffusion::Constant,
                    _ => return None,
                };
                Some(MixtureTransport { diffusion, ..now.unwrap_or_default() })
            }
        },
        "transport.lewis" => Some(MixtureTransport { diffusion: Diffusion::Lewis { lewis: new.as_f64()? }, ..now? }),
        "transport.schmidt" => Some(MixtureTransport { diffusion: Diffusion::Schmidt { schmidt: new.as_f64()? }, ..now? }),
        "transport.enthalpy_flux" => Some(MixtureTransport { enthalpy_flux: new.as_bool()?, ..now? }),
        _ => return None,
    };
    Some(("species.transport", json!({"physics": physics, "transport": t})))
}

/// The fields of a gas of the mixture (`species.<gas>.<field>`).
const GAS_FIELDS: [&str; 4] = ["remove", "initial", "diffusivity.reset", "diffusivity"];

/// `k` split into the name in front and the field at its end, `<name>.<field>`, for one of
/// `fields` (names may hold dots, fields are known).
fn split<'a>(k: &'a str, fields: &[&'static str]) -> Option<(&'a str, &'static str)> {
    fields.iter().find_map(|f| Some((k.strip_suffix(f)?.strip_suffix('.')?, *f)))
}

/// Whether `key` of a physics' panel belongs to the gas panel.
pub(super) fn is_gas_key(key: &str) -> bool {
    key == "density" || key == "species" || ["density.", "species.", "release."].iter().any(|p| key.starts_with(p))
}

/// The command for a change of the gas panel of physics `c`: `density` (constant, boussinesq,
/// ideal_gas, polynomial when it is one already), `density.reference_pressure`, `species`
/// (on/off), `species.carrier`, `species.turbulent_schmidt`, `species.add` (a gas's name),
/// `species.<gas>.remove`, `species.<gas>.initial`, `species.<gas>.diffusivity` (a value of
/// your own) and `species.<gas>.diffusivity.reset` (automatic again), `release.add`,
/// `release.<name>.remove` and `release.<name>.<field>` (gas, mass_flow, start, duration with 0
/// for "to the end", shape.type, shape.<field>).
pub(super) fn gases_edit(c: &Continuum, key: &str, new: Value) -> Option<(&'static str, Value)> {
    let physics = c.name.as_str();
    match key {
        "density" => {
            let d = match new.as_str()? {
                "constant" => DensityModel::Constant,
                "boussinesq" => DensityModel::Boussinesq,
                "ideal_gas" if matches!(c.density, DensityModel::IdealGas { .. }) => c.density.clone(),
                "ideal_gas" => DensityModel::ideal_gas(),
                "polynomial" if matches!(c.density, DensityModel::Polynomial { .. }) => c.density.clone(),
                _ => return None,
            };
            return Some(("density.set", json!({"physics": physics, "density": d})));
        }
        "density.reference_pressure" => {
            let DensityModel::IdealGas { .. } = c.density else { return None };
            return Some(("density.set", json!({"physics": physics, "density": DensityModel::IdealGas { reference_pressure: new.as_f64()? }})));
        }
        "species" => {
            let sp = new.as_bool()?.then(|| Species::in_air(&[]));
            return Some(("species.set", json!({"physics": physics, "species": sp})));
        }
        _ => {}
    }
    let sp = c.species.as_ref()?;
    let set = |s: Species| Some(("species.set", json!({"physics": physics, "species": s})));
    if let Some(k) = key.strip_prefix("species.") {
        match k {
            "carrier" => {
                let mut s = sp.clone();
                s.carrier = new.as_str()?.to_string();
                s.carrier_properties = None;
                return set(s);
            }
            "turbulent_schmidt" => {
                let mut s = sp.clone();
                s.turbulent_schmidt = new.as_f64()?;
                return set(s);
            }
            "add" => return Some(("species.add", json!({"physics": physics, "component": Component::of(new.as_str()?)}))),
            k if k == "transport" || k.starts_with("transport.") => return transport_edit(&physics, sp.transport, k, new),
            _ => {}
        }
        let (gas, field) = split(k, &GAS_FIELDS)?;
        let comp = sp.component(gas)?;
        if field == "remove" {
            return Some(("species.remove", json!({"physics": physics, "gas": comp.gas})));
        }
        let mut j = serde_json::to_value(comp).ok()?;
        match field {
            "initial" => j["initial"] = new,
            // a bare number is a value of the user's
            "diffusivity" => j["diffusivity"] = json!(new.as_f64()?),
            _ => j["diffusivity"] = serde_json::to_value(Component::of(&comp.gas).diffusivity).ok()?,
        }
        return Some(("species.add", json!({"physics": physics, "component": j})));
    }
    let k = key.strip_prefix("release.")?;
    if k == "add" {
        let gas = sp.components.first()?.gas.clone();
        let name = (1..).map(|i| if i == 1 { "Release".to_string() } else { format!("Release {i}") }).find(|n| !sp.releases.iter().any(|r| &r.name == n))?;
        let r = ReleaseZone { name, gas, mass_flow: 0.01, shape: ZoneShape::Sphere { centre: [0.0; 3], radius: 0.25 }, start: 0.0, duration: None };
        return Some(("release.set", json!({"physics": physics, "release": r})));
    }
    let (name, field) = split(k, &RELEASE_FIELDS)?;
    let r = sp.releases.iter().find(|r| r.name == name)?;
    if field == "remove" {
        return Some(("release.remove", json!({"physics": physics, "name": name})));
    }
    let mut j = serde_json::to_value(r).ok()?;
    match field {
        "shape.type" => j["shape"] = serde_json::to_value(super::zones::reshaped(&r.shape, new.as_str()?)?).ok()?,
        "duration" => j["duration"] = if new.as_f64().is_some_and(|v| v > 0.0) { new } else { Value::Null },
        f => match f.strip_prefix("shape.") {
            Some(s) => {
                j["shape"].get(s)?;
                j["shape"][s] = new;
            }
            None => j[f] = new,
        },
    }
    Some(("release.set", json!({"physics": physics, "release": j})))
}

/// The command for a change of a boundary's gas rows: `mass_flow` (kg/s; null or 0: the speed
/// again) and `species.<gas>` (its mass fraction; null: the default).
pub(super) fn boundary_edit(region: &str, name: &str, key: &str, new: Value) -> Option<(&'static str, Value)> {
    if key == "mass_flow" {
        let m = new.as_f64().filter(|v| *v > 0.0);
        return Some(("boundary.mass_flow", json!({"region": region, "name": name, "mass_flow": m})));
    }
    let gas = key.strip_prefix("species.")?;
    Some(("boundary.species", json!({"region": region, "name": name, "gas": gas, "mass_fraction": new.as_f64()})))
}

/// The library gases as drop-down options, leaving out `skip`.
fn library_options(skip: &dyn Fn(&str) -> bool) -> Vec<(String, String, Option<String>)> {
    LIBRARY.iter().filter(|g| !skip(g.id)).map(|g| (g.id.to_string(), format!("{} ({})", g.name, g.formula), None)).collect()
}

impl Panel<'_> {
    /// The density model and the gas mixture of physics `c`, with its release zones.
    pub(super) fn gases(&mut self, ui: &mut egui::Ui, c: &Continuum) {
        let vof = c.free_surface().then(|| "a free surface keeps each fluid's own density".to_string());
        let mut models: Vec<(String, String, Option<String>)> = [DensityModel::Constant, DensityModel::Boussinesq, DensityModel::ideal_gas()]
            .iter()
            .map(|m| (m.id().to_string(), m.label().to_string(), if m.is_constant() { None } else { vof.clone() }))
            .collect();
        if let DensityModel::Polynomial { coefficients } = &c.density {
            models.push(("polynomial".into(), c.density.label().into(), None));
            self.pick(ui, "density", "Density model", "polynomial", &models);
            let terms: Vec<String> = coefficients.iter().enumerate().map(|(i, a)| format!("{a} T^{i}")).collect();
            text(ui, "   ρ (kg/m³, T in K)", terms.join(" + "));
        } else {
            self.pick(ui, "density", "Density model", c.density.id(), &models);
        }
        if let DensityModel::IdealGas { reference_pressure } = c.density {
            self.num(ui, "density.reference_pressure", "Reference pressure", reference_pressure, "Pa", Dim::PRESSURE);
        }
        let no = c.free_surface().then_some("gas mixtures are not available with a free surface yet");
        self.check(ui, "species", "Gas mixture", c.species.is_some(), if c.species.is_some() { None } else { no });
        let Some(sp) = &c.species else { return };
        let carrier = library_gas(&sp.carrier).map_or(sp.carrier.as_str(), |g| g.id);
        let mut carriers = library_options(&|id| sp.components.iter().any(|x| x.is(id)));
        if library_gas(&sp.carrier).is_none() {
            carriers.push((sp.carrier.clone(), sp.carrier.clone(), None));
        }
        self.pick(ui, "species.carrier", "Carrier gas", carrier, &carriers);
        if c.turbulence.is_rans() {
            self.num(ui, "species.turbulent_schmidt", "Turbulent Schmidt number", sp.turbulent_schmidt, "", Dim::NONE);
        }
        self.transport(ui, sp.transport);
        for comp in &sp.components {
            crate::app::field(ui, &format!("Gas {}", comp.label()));
            if ui.small_button("Remove").on_hover_text("Remove the gas, with its boundary conditions and releases").clicked() {
                self.change(&format!("species.{}.remove", comp.gas), Value::Null);
            }
            ui.end_row();
            let k = |f: &str| format!("species.{}.{f}", comp.gas);
            self.num(ui, &k("initial"), "   Starting mass fraction", comp.initial, "kg/kg", Dim::NONE);
            self.diffusivity(ui, &k("diffusivity"), comp);
        }
        crate::app::field(ui, "Gases");
        let options = library_options(&|id| library_gas(&sp.carrier).is_some_and(|g| g.id == id) || sp.components.iter().any(|x| x.is(id)));
        if let Some(g) = self.combo(ui, "species.add", "add a gas", &options, 170.0) {
            self.change("species.add", json!(g));
        }
        ui.end_row();
        let gases: Vec<(String, String, Option<String>)> = sp.components.iter().map(|x| (x.gas.clone(), x.label(), None)).collect();
        for r in &sp.releases {
            self.release(ui, r, &gases);
        }
        crate::app::field(ui, "Releases");
        let why = sp.components.is_empty().then_some("add the gas that is released first");
        let r = ui.add_enabled(why.is_none(), egui::Button::new("Add a release")).on_hover_text("A volume that releases gas at a mass flow (a leak, a vent, a puff)");
        if let Some(w) = why {
            r.clone().on_disabled_hover_text(w);
        }
        if r.clicked() {
            self.change("release.add", Value::Null);
        }
        ui.end_row();
    }

    /// The mixture's transport: the gases' own properties at the local temperature and
    /// composition (STAR-CCM+ "Mixture-averaged" diffusion with kinetic-theory properties,
    /// Fluent's "mixing-law" viscosity and "kinetic-theory" mass diffusivity), or the constant
    /// ones.
    fn transport(&mut self, ui: &mut egui::Ui, t: Option<MixtureTransport>) {
        // the options explain themselves from the glossary (their labels are its terms)
        let options: Vec<(String, String, Option<String>)> = std::iter::once(("off".to_string(), "Constant".to_string(), None))
            .chain(
                [Diffusion::MixtureAveraged, Diffusion::Lewis { lewis: 1.0 }, Diffusion::Schmidt { schmidt: 0.7 }, Diffusion::Constant]
                    .iter()
                    .map(|d| (d.id().to_string(), d.label().to_string(), None)),
            )
            .collect();
        self.pick(ui, "species.transport", "Mixture transport", t.map_or("off", |t| t.diffusion.id()), &options);
        let Some(t) = t else { return };
        match t.diffusion {
            Diffusion::Lewis { lewis } => self.num(ui, "species.transport.lewis", "   Lewis number", lewis, "", Dim::NONE),
            Diffusion::Schmidt { schmidt } => self.num(ui, "species.transport.schmidt", "   Molecular Schmidt number", schmidt, "", Dim::NONE),
            _ => {}
        }
        self.check(ui, "species.transport.enthalpy_flux", "   Enthalpy flux of diffusion", t.enthalpy_flux, None);
    }

    /// The diffusivity of a gas: automatic (Fuller's correlation) or the user's, with a Reset.
    fn diffusivity(&mut self, ui: &mut egui::Ui, key: &str, comp: &Component) {
        let label = "   Diffusivity";
        let d = &comp.diffusivity;
        crate::app::field(ui, label);
        crate::app::in_row(ui, |ui| {
            if let Some(v) = self.num_box(ui, key, label, Some(d.value), "m²/s", Dim::KINEMATIC_VISCOSITY, 90.0, "") {
                self.change(key, json!(v));
            }
            ui.weak("m²/s");
            let explain = d.explain("diffusivity");
            if d.is_auto() && !d.locked {
                ui.weak("Auto").on_hover_text(explain);
            } else {
                ui.colored_label(SET, "set by you").on_hover_text(explain);
                if ui.small_button("Reset").on_hover_text("Hand it back to FluidCraft: Fuller's correlation").clicked() {
                    self.change(&format!("{key}.reset"), Value::Null);
                }
            }
        });
        ui.end_row();
    }

    /// One release zone: its gas, mass flow, timing and shape.
    fn release(&mut self, ui: &mut egui::Ui, r: &ReleaseZone, gases: &[(String, String, Option<String>)]) {
        crate::app::field(ui, &format!("Release \"{}\"", r.name));
        if ui.small_button("Remove").clicked() {
            self.change(&format!("release.{}.remove", r.name), Value::Null);
        }
        ui.end_row();
        let k = |f: &str| format!("release.{}.{f}", r.name);
        let gas = gases.iter().find(|g| g.0.eq_ignore_ascii_case(&r.gas)).map_or(r.gas.clone(), |g| g.0.clone());
        self.pick(ui, &k("gas"), "   Gas released", &gas, gases);
        self.num(ui, &k("mass_flow"), "   Mass flow", r.mass_flow, "kg/s", MASS_FLOW);
        self.num(ui, &k("start"), "   Starts at", r.start, "s", Dim::TIME);
        self.num(ui, &k("duration"), "   Lasts (0: to the end)", r.duration.unwrap_or(0.0), "s", Dim::TIME);
        let shapes = [("sphere", "Sphere"), ("box", "Box"), ("cylinder", "Cylinder")].map(|(v, l)| (v.to_string(), l.to_string(), None));
        self.pick(ui, &k("shape.type"), "   Shape", super::zones::shape_id(&r.shape), &shapes);
        match r.shape {
            ZoneShape::Sphere { centre, radius } => {
                self.vec3(ui, &k("shape.centre"), "   Centre", centre, "m", Dim::LENGTH);
                self.num(ui, &k("shape.radius"), "   Radius", radius, "m", Dim::LENGTH);
            }
            ZoneShape::Box { min, max } => {
                self.vec3(ui, &k("shape.min"), "   From corner", min, "m", Dim::LENGTH);
                self.vec3(ui, &k("shape.max"), "   To corner", max, "m", Dim::LENGTH);
            }
            ZoneShape::Cylinder { centre, axis, radius, length } => {
                self.vec3(ui, &k("shape.centre"), "   Centre", centre, "m", Dim::LENGTH);
                self.vec3(ui, &k("shape.axis"), "   Axis direction", axis, "", Dim::NONE);
                self.num(ui, &k("shape.radius"), "   Radius", radius, "m", Dim::LENGTH);
                self.num(ui, &k("shape.length"), "   Length along the axis", length, "m", Dim::LENGTH);
            }
        }
    }

    /// The gases at a boundary of region `region`, when its physics has a mixture, and the mass
    /// flow of an inlet.
    pub(super) fn boundary_gases(&mut self, ui: &mut egui::Ui, region: &str, b: &Boundary) {
        let s = self.s;
        let Some(c) = s.regions.by_name(region).and_then(|r| s.physics.by_name(&r.physics)) else { return };
        let inlet = matches!(b.kind, BoundaryKind::Inlet { .. });
        if inlet && !c.free_surface() {
            // "Mass flow" alone is the periodic pairs' flow drive in the glossary
            let label = "Inlet mass flow";
            crate::app::field(ui, label);
            crate::app::in_row(ui, |ui| {
                if let Some(v) = self.num_box(ui, "mass_flow", label, b.mass_flow, "kg/s", MASS_FLOW, 90.0, "none: the speed above") {
                    self.change("mass_flow", json!(v));
                }
                ui.weak("kg/s");
                if b.mass_flow.is_some() && ui.small_button("Use the speed").on_hover_text("The inlet brings the speed above again").clicked() {
                    self.change("mass_flow", Value::Null);
                }
            });
            ui.end_row();
        }
        let Some(sp) = &c.species else { return };
        let outlet = matches!(b.kind, BoundaryKind::Outlet { .. });
        for comp in &sp.components {
            let label = format!("{} mass fraction", comp.label());
            let key = format!("species.{}", comp.gas);
            let cond = b.species.iter().find(|x| comp.is(&x.gas)).map(|x| x.mass_fraction);
            let hint = if inlet {
                format!("{} (start value)", sig6(comp.initial))
            } else if outlet {
                format!("{} for backflow", sig6(comp.initial))
            } else {
                "none: no gas passes".to_string()
            };
            crate::app::field(ui, &label);
            crate::app::in_row(ui, |ui| {
                if let Some(v) = self.num_box(ui, &key, &label, cond, "kg/kg", Dim::NONE, 90.0, &hint) {
                    self.change(&key, json!(v));
                }
                ui.weak("kg/kg");
                if cond.is_some() && ui.small_button("Default").clicked() {
                    self.change(&key, Value::Null);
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

    /// A wind tunnel whose air carries hydrogen in through its inlet, with a release zone.
    fn session() -> fluidcraft_api::Session {
        let mut session = fluidcraft_api::Session::default();
        let t: fluidcraft::model::TemplateInputs = serde_json::from_value(json!({"template": "wind_tunnel", "speed": 2.0})).unwrap();
        session.case = fluidcraft::case::Case::from_template(&t);
        session
    }

    fn physics(session: &fluidcraft_api::Session) -> String {
        session.case.setup.physics.get(0).unwrap().name.clone()
    }

    #[test]
    fn gas_settings_are_commands_the_api_takes() {
        let mut session = session();
        let p = physics(&session);
        let gases = SetupNode::Model(p.clone(), Model::Gases);
        let inlet = session.case.setup.regions.get(0).unwrap().boundaries.iter().find(|b| matches!(b.kind, BoundaryKind::Inlet { .. })).unwrap().name.clone();
        let region = session.case.setup.regions.get(0).unwrap().name.clone();
        let bnode = SetupNode::Boundary(region.clone(), inlet.clone());
        let steps: Vec<(&SetupNode, &str, Value)> = vec![
            (&gases, "density", json!("ideal_gas")),
            (&gases, "density.reference_pressure", json!(90000.0)),
            (&gases, "species", json!(true)),
            (&gases, "species.add", json!("h2")),
            (&gases, "species.add", json!("co2")),
            (&gases, "species.h2.initial", json!(0.001)),
            (&gases, "species.h2.diffusivity", json!(7.5e-5)),
            (&gases, "species.h2.diffusivity.reset", Value::Null),
            (&gases, "species.turbulent_schmidt", json!(0.5)),
            (&gases, "species.carrier", json!("n2")),
            (&gases, "species.transport", json!("mixture_averaged")),
            (&gases, "species.transport", json!("lewis")),
            (&gases, "species.transport.lewis", json!(0.3)),
            (&gases, "species.transport.enthalpy_flux", json!(false)),
            (&gases, "species.transport", json!("off")),
            (&gases, "release.add", Value::Null),
            (&gases, "release.Release.mass_flow", json!(0.02)),
            (&gases, "release.Release.gas", json!("co2")),
            (&gases, "release.Release.duration", json!(5.0)),
            (&gases, "release.Release.shape.type", json!("box")),
            (&gases, "release.Release.shape.max", json!([1.0, 1.0, 1.0])),
            (&bnode, "species.h2", json!(1.0)),
            (&bnode, "mass_flow", json!(0.005)),
            (&bnode, "mass_flow", Value::Null),
            (&bnode, "species.h2", Value::Null),
            (&gases, "release.Release.remove", Value::Null),
            (&gases, "species.co2.remove", Value::Null),
            (&gases, "density", json!("boussinesq")),
            (&gases, "species", json!(false)),
        ];
        for (n, key, v) in steps {
            let before = session.case.setup.clone();
            let (id, params) = edit_for(&session.case.setup, n, key, v.clone()).unwrap_or_else(|| panic!("{} has no setting {key}", n.path()));
            fluidcraft_api::execute(&mut session, id, params.clone()).unwrap_or_else(|e| panic!("{key} = {v}: {id} {params}: {}", e.message));
            assert_ne!(session.case.setup, before, "{key} = {v} changed nothing");
            // what the change made
            let c = session.case.setup.physics.by_name(&p).unwrap();
            match key {
                "density.reference_pressure" => assert_eq!(c.density, DensityModel::IdealGas { reference_pressure: 90000.0 }),
                "species.h2.diffusivity" => assert!(!c.species.as_ref().unwrap().components[0].diffusivity.is_auto()),
                "species.h2.diffusivity.reset" => {
                    let d = &c.species.as_ref().unwrap().components[0].diffusivity;
                    assert!(d.is_auto() && d.value > 1e-5, "Fuller's value again: {d:?}");
                }
                "release.Release.shape.type" => assert!(matches!(c.species.as_ref().unwrap().releases[0].shape, ZoneShape::Box { .. })),
                _ => {}
            }
        }
        let c = session.case.setup.physics.by_name(&p).unwrap();
        assert_eq!(c.density, DensityModel::Boussinesq);
        assert!(c.species.is_none());
    }

    #[test]
    fn the_gas_panels_draw_each_value_once() {
        let mut session = session();
        let p = physics(&session);
        let region = session.case.setup.regions.get(0).unwrap().name.clone();
        for (id, params) in [
            ("density.set", json!({"physics": p, "density": {"type": "ideal_gas"}})),
            ("species.add", json!({"physics": p, "component": {"gas": "H2"}})),
            ("species.add", json!({"physics": p, "component": {"gas": "propane", "initial": 0.01}})),
            (
                "release.set",
                json!({"physics": p, "release": {"name": "Leak.1", "gas": "H2", "mass_flow": 0.01, "shape": {"type": "cylinder", "centre": [0.0, 0.0, 0.0], "axis": [0.0, 0.0, 1.0], "radius": 0.1, "length": 0.2}}}),
            ),
        ] {
            fluidcraft_api::execute(&mut session, id, params).unwrap();
        }
        crate::setupprops::tests::nothing_is_cut_off(&session.case);
        let ctx = egui::Context::default();
        let input = || egui::RawInput { screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(340.0, 3000.0))), ..Default::default() };
        let mut nodes = vec![SetupNode::Model(p.clone(), Model::Gases), SetupNode::Physics(p.clone())];
        nodes.extend(session.case.setup.regions.get(0).unwrap().boundaries.iter().map(|b| SetupNode::Boundary(region.clone(), b.name.clone())));
        for n in &nodes {
            for _ in 0..2 {
                let mut asked = None;
                let mut out = ctx.run_ui(input(), |ui| asked = Some(show(ui, &session.case, None, n)));
                // egui paints a warning when two widgets share an id
                let shapes = std::mem::take(&mut out.shapes);
                out.drop_without_applying_deltas();
                let clash = shapes.iter().any(|c| match &c.shape {
                    egui::Shape::Text(t) => t.galley.text().contains("widget ID"),
                    egui::Shape::Vec(v) => v.iter().any(|s| matches!(s, egui::Shape::Text(t) if t.galley.text().contains("widget ID"))),
                    _ => false,
                });
                assert!(!clash, "{}: two widgets share an id", n.path());
                let asked = asked.unwrap();
                assert!(asked.commands.is_empty() && asked.errors.is_empty(), "{}: drawing asked for something", n.path());
            }
        }
        // a release whose name holds a dot still finds its fields
        let c = session.case.setup.physics.by_name(&p).unwrap();
        let (id, j) = gases_edit(c, "release.Leak.1.start", json!(2.0)).unwrap();
        assert_eq!(id, "release.set");
        assert_eq!(j["release"]["start"], 2.0);
    }
}
