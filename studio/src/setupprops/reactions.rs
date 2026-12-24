// SPDX-License-Identifier: AGPL-3.0-or-later
//! Properties of a physics' reactions: the mechanism (a library one, or reactions of your own)
//! with each reaction's balanced equation, rate and heat, how fast they go (the rate model,
//! automatic from the turbulence model until you pick one), the eddy-dissipation constants,
//! the cut-off temperature and the temperature limits, and the ignition zones that light the
//! mixture. Each change is a `reactions.preset`, `reactions.rate`, `reactions.set`,
//! `reactions.ignition` or `reactions.ignition_remove` command.

use super::{text, Panel, SET};
use eframe::egui;
use fluidcraft_case::combustion::thermo::thermo;
use fluidcraft_case::combustion::{self as cc, Ignition, RateModel, Reaction, Reactions, MECHANISMS};
use fluidcraft_case::setup::{Continuum, Time, ZoneShape};
use fluidcraft_case::units::Dim;
use serde_json::{json, Value};

/// The fields of an ignition zone, as the last part of its keys (`reactions.ignition.<name>.<field>`).
const IGNITION_FIELDS: [&str; 12] =
    ["remove", "temperature", "start", "duration", "iterations", "shape.type", "shape.centre", "shape.radius", "shape.min", "shape.max", "shape.axis", "shape.length"];

/// The rate model's name as the panel and the glossary give it.
pub(crate) fn rate_label(m: RateModel) -> &'static str {
    match m {
        RateModel::FiniteRate => "Finite rate",
        RateModel::EddyDissipation => "Eddy dissipation",
        RateModel::FiniteRateEddyDissipation => "Finite rate / eddy dissipation",
    }
}

/// Whether `key` of a physics' panel belongs to the reactions panel.
pub(super) fn is_key(key: &str) -> bool {
    key == "reactions" || key.starts_with("reactions.")
}

/// `k` split into the ignition zone's name and the field at its end (names may hold dots).
fn split(k: &str) -> Option<(&str, &'static str)> {
    IGNITION_FIELDS.iter().find_map(|f| Some((k.strip_suffix(f)?.strip_suffix('.')?, *f)))
}

/// The heat reaction `r` releases, J per mol of reaction (from the heats of formation at
/// 298.15 K), and per kg of its first reactant.
fn heat_of_reaction(r: &Reaction) -> Option<(f64, f64)> {
    let st = r.stoichiometry().ok()?;
    let h = |side: &[(String, f64)]| side.iter().map(|(g, n)| Some(n * thermo(g)?.heat_of_formation())).sum::<Option<f64>>();
    let q = h(&st.reactants)? - h(&st.products)?;
    let (fuel, n) = st.reactants.first()?;
    Some((q, q / (n * thermo(fuel)?.molar_mass())))
}

/// The command for a change of the reactions panel of physics `c`: `reactions` (on: the
/// library's one-step methane; off), `reactions.mechanism` (a library id: the rate model you
/// chose stays), `reactions.rate` (an id) and `reactions.rate.reset` (automatic again),
/// `reactions.eddy_dissipation.a` and `.b`, `reactions.cutoff_temperature` (K; 0 or null: none),
/// `reactions.temperature_limits.min` and `.max` (K), `reactions.ignition.add`, and for ignition
/// zone `<name>` `reactions.ignition.<name>.remove`, `.temperature` (K), `.start`, `.duration`
/// (s), `.iterations`, `.shape.type` (sphere, box, cylinder) and `.shape.<field>`.
pub(super) fn edit(c: &Continuum, key: &str, new: Value) -> Option<(&'static str, Value)> {
    let physics = c.name.as_str();
    if key == "reactions" {
        return Some(match new.as_bool()? {
            true => ("reactions.preset", json!({"physics": physics, "mechanism": "methane_1step"})),
            false => ("reactions.set", json!({"physics": physics, "reactions": null})),
        });
    }
    let r = cc::of(c)?;
    let set = |r: Reactions| Some(("reactions.set", json!({"physics": physics, "reactions": r})));
    let k = key.strip_prefix("reactions.")?;
    match k {
        // the rate model you chose stays with a new mechanism
        "mechanism" => return Some(("reactions.preset", json!({"physics": physics, "mechanism": new.as_str()?, "rate": r.rate.locked.then_some(r.rate.value)}))),
        "rate" => return Some(("reactions.rate", json!({"physics": physics, "rate": RateModel::parse(new.as_str()?)?}))),
        "rate.reset" => return Some(("reactions.rate", json!({"physics": physics, "rate": null}))),
        "eddy_dissipation.a" | "eddy_dissipation.b" => {
            let mut r = r.clone();
            let v = new.as_f64()?;
            match k.ends_with(".a") {
                true => r.eddy_dissipation.a = v,
                false => r.eddy_dissipation.b = v,
            }
            return set(r);
        }
        "cutoff_temperature" => {
            let mut r = r.clone();
            r.cutoff_temperature = new.as_f64().filter(|t| *t > 0.0);
            return set(r);
        }
        "temperature_limits.min" | "temperature_limits.max" => {
            let mut r = r.clone();
            r.temperature_limits[usize::from(k.ends_with("max"))] = new.as_f64()?;
            return set(r);
        }
        "ignition.add" => {
            let name = (1..).map(|i| if i == 1 { "Ignition".to_string() } else { format!("Ignition {i}") }).find(|n| !r.ignition.iter().any(|z| &z.name == n))?;
            let z = Ignition::new(&name, ZoneShape::Sphere { centre: [0.0; 3], radius: 0.05 });
            return Some(("reactions.ignition", json!({"physics": physics, "ignition": z})));
        }
        _ => {}
    }
    let (name, field) = split(k.strip_prefix("ignition.")?)?;
    let z = r.ignition.iter().find(|z| z.name == name)?;
    if field == "remove" {
        return Some(("reactions.ignition_remove", json!({"physics": physics, "name": name})));
    }
    let mut j = serde_json::to_value(z).ok()?;
    match field {
        "shape.type" => j["shape"] = serde_json::to_value(super::zones::reshaped(&z.shape, new.as_str()?)?).ok()?,
        "iterations" => j["iterations"] = json!(new.as_f64()?.round().max(1.0) as usize),
        f => match f.strip_prefix("shape.") {
            Some(s) => {
                j["shape"].get(s)?;
                j["shape"][s] = new;
            }
            None => j[f] = new,
        },
    }
    Some(("reactions.ignition", json!({"physics": physics, "ignition": j})))
}

impl Panel<'_> {
    /// The reactions of physics `c`.
    pub(super) fn reactions(&mut self, ui: &mut egui::Ui, c: &Continuum) {
        let r = cc::of(c);
        let why = c.free_surface().then_some("reactions run in a gas: this physics has a free surface");
        self.check(ui, "reactions", "Reactions", r.is_some(), if r.is_some() { None } else { why });
        let Some(r) = r else { return };
        let mut mechanisms: Vec<(String, String, Option<String>)> = MECHANISMS.iter().map(|m| (m.id.to_string(), m.name.to_string(), None)).collect();
        if cc::mechanism(&r.mechanism).is_none() {
            mechanisms.push((r.mechanism.clone(), "Your own".into(), None));
        }
        self.pick(ui, "reactions.mechanism", "Mechanism", &r.mechanism, &mechanisms);
        if let Some(m) = cc::mechanism(&r.mechanism) {
            // the short citation; the note and the full source on hover
            crate::app::field(ui, "   Source");
            ui.weak(m.source.split(',').next().unwrap_or(m.source)).on_hover_text(format!("{}\n\n{}", m.note, m.source));
            ui.end_row();
        }
        for (i, x) in r.reactions.iter().enumerate() {
            let label = if r.reactions.len() == 1 { "   Reaction".to_string() } else { format!("   Reaction {}", i + 1) };
            let arrow = if x.reverse.is_some() { " (both ways)" } else { "" };
            text(ui, &label, format!("{}{arrow}", x.balanced()));
            let a = &x.rate;
            let rate = format!("A = {:.3e}, b = {}, E = {:.1} kJ/mol", a.pre_exponential, a.temperature_exponent, a.activation_energy / 1e3);
            crate::app::field(ui, "      Arrhenius rate");
            ui.label(rate).on_hover_text("k = A T^b exp(−E/RT) in SI units (m³, mol, s), times the concentrations to their orders");
            ui.end_row();
            if let Some((per_mol, per_kg)) = heat_of_reaction(x) {
                text(ui, "      Heat released", format!("{:.0} kJ/mol, {:.1} MJ/kg of fuel", per_mol / 1e3, per_kg / 1e6));
            }
        }
        self.rate_model(ui, c, r);
        if r.rate.value.uses_turbulence() {
            self.num(ui, "reactions.eddy_dissipation.a", "   Eddy dissipation A", r.eddy_dissipation.a, "", Dim::NONE);
            self.num(ui, "reactions.eddy_dissipation.b", "   Eddy dissipation B", r.eddy_dissipation.b, "", Dim::NONE);
        }
        if r.rate.value.uses_kinetics() {
            self.num(ui, "reactions.cutoff_temperature", "Cut-off temperature (0: none)", r.cutoff_temperature.unwrap_or(0.0), "K", Dim::TEMPERATURE);
        }
        self.num(ui, "reactions.temperature_limits.min", "Temperature limits, lowest", r.temperature_limits[0], "K", Dim::TEMPERATURE);
        self.num(ui, "reactions.temperature_limits.max", "Temperature limits, highest", r.temperature_limits[1], "K", Dim::TEMPERATURE);
        let transient = c.time == Time::Transient;
        for z in &r.ignition {
            self.ignition(ui, z, transient);
        }
        crate::app::field(ui, "Ignition zones");
        let b = ui.button("Add an ignition zone").on_hover_text("A zone held hot for a while to light the mixture where fuel meets air (a spark, a pilot)");
        if b.clicked() {
            self.change("reactions.ignition.add", Value::Null);
        }
        ui.end_row();
    }

    /// The rate model: automatic from the turbulence model until you pick one (then "set by
    /// you", with a Reset).
    fn rate_model(&mut self, ui: &mut egui::Ui, c: &Continuum, r: &Reactions) {
        let k_eps = cc::has_k_epsilon(c.turbulence);
        let options: Vec<(String, String, Option<String>)> = RateModel::ALL
            .iter()
            .map(|m| (m.id().to_string(), rate_label(*m).to_string(), (m.uses_turbulence() && !k_eps).then(|| "needs the k and ε of a k-ε or k-ω model".to_string())))
            .collect();
        crate::app::field(ui, "Rate model");
        crate::app::in_row(ui, |ui| {
            if let Some(v) = self.combo(ui, "reactions.rate", r.rate.value.id(), &options, 200.0) {
                self.change("reactions.rate", json!(v));
            }
            let explain = r.rate.explain("rate model");
            if r.rate.is_auto() && !r.rate.locked {
                ui.weak("Auto").on_hover_text(explain);
            } else {
                ui.colored_label(SET, "set by you").on_hover_text(explain);
                if ui.small_button("Reset").on_hover_text("Back to the automatic choice for the turbulence model").clicked() {
                    self.change("reactions.rate.reset", Value::Null);
                }
            }
        });
        ui.end_row();
    }

    /// One ignition zone: its temperature, how long it holds and its shape.
    fn ignition(&mut self, ui: &mut egui::Ui, z: &Ignition, transient: bool) {
        crate::app::field(ui, &format!("Ignition zone \"{}\"", z.name));
        if ui.small_button("Remove").clicked() {
            self.change(&format!("reactions.ignition.{}.remove", z.name), Value::Null);
        }
        ui.end_row();
        let k = |f: &str| format!("reactions.ignition.{}.{f}", z.name);
        self.num(ui, &k("temperature"), "   Held at", z.temperature, "K", Dim::TEMPERATURE);
        if transient {
            self.num(ui, &k("start"), "   Starts at", z.start, "s", Dim::TIME);
            self.num(ui, &k("duration"), "   Holds for", z.duration, "s", Dim::TIME);
        } else {
            self.num(ui, &k("iterations"), "   Holds for (iterations)", z.iterations as f64, "", Dim::NONE);
        }
        let shapes = [("sphere", "Ball"), ("box", "Box"), ("cylinder", "Cylinder")].map(|(v, l)| (v.to_string(), l.to_string(), None));
        self.pick(ui, &k("shape.type"), "   Shape", super::zones::shape_id(&z.shape), &shapes);
        match z.shape {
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
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::setupprops::{edit_for, show};
    use crate::setuptree::{Model, SetupNode};

    /// A wind tunnel of air in which to burn methane.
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
    fn reaction_settings_are_commands_the_api_takes() {
        let mut session = session();
        let p = physics(&session);
        let node = SetupNode::Model(p.clone(), Model::Reactions);
        let steps: Vec<(&str, Value)> = vec![
            ("reactions", json!(true)),
            ("reactions.mechanism", json!("methane_2step")),
            ("reactions.rate", json!("finite_rate")),
            ("reactions.mechanism", json!("propane_1step")),
            ("reactions.rate.reset", Value::Null),
            ("reactions.cutoff_temperature", json!(500.0)),
            ("reactions.cutoff_temperature", json!(0.0)),
            ("reactions.temperature_limits.max", json!(3500.0)),
            ("reactions.temperature_limits.min", json!(250.0)),
            ("reactions.ignition.add", Value::Null),
            ("reactions.ignition.add", Value::Null),
            ("reactions.ignition.Ignition.temperature", json!(2000.0)),
            ("reactions.ignition.Ignition.iterations", json!(50.0)),
            ("reactions.ignition.Ignition.duration", json!(0.05)),
            ("reactions.ignition.Ignition.shape.radius", json!(0.1)),
            ("reactions.ignition.Ignition.shape.type", json!("box")),
            ("reactions.ignition.Ignition.shape.max", json!([0.2, 0.2, 0.2])),
            ("reactions.ignition.Ignition 2.remove", Value::Null),
            ("turbulence", json!("realizable_k_epsilon")),
            ("reactions.eddy_dissipation.a", json!(3.0)),
            ("reactions.rate", json!("eddy_dissipation")),
            ("reactions.eddy_dissipation.b", json!(0.4)),
            ("reactions", json!(false)),
        ];
        for (key, v) in steps {
            let before = session.case.setup.clone();
            let n = if key == "turbulence" { SetupNode::Physics(p.clone()) } else { node.clone() };
            let (id, params) = edit_for(&session.case.setup, &n, key, v.clone()).unwrap_or_else(|| panic!("no setting {key}"));
            fluidcraft_api::execute(&mut session, id, params.clone()).unwrap_or_else(|e| panic!("{key} = {v}: {id} {params}: {}", e.message));
            assert_ne!(session.case.setup, before, "{key} = {v} changed nothing");
            let c = session.case.setup.physics.by_name(&p).unwrap();
            let Some(r) = cc::of(c) else {
                assert_eq!(key, "reactions");
                continue;
            };
            match key {
                // heat and an ideal-gas density come on with the reactions; air becomes
                // nitrogen with the air's oxygen
                "reactions" => {
                    assert!(c.energy.is_some() && c.density.is_variable());
                    let sp = c.species.as_ref().unwrap();
                    assert!(sp.carrier == "n2" && sp.component("o2").is_some() && sp.component("ch4").is_some());
                }
                "reactions.rate" if v == "finite_rate" => assert!(r.rate.locked && r.rate.value == RateModel::FiniteRate),
                // the rate model you chose stays with a new mechanism
                "reactions.mechanism" if v == "propane_1step" => assert!(r.rate.locked && c.species.as_ref().unwrap().component("c3h8").is_some()),
                "reactions.rate.reset" => assert!(!r.rate.locked),
                "reactions.cutoff_temperature" if v == 0.0 => assert!(r.cutoff_temperature.is_none()),
                "reactions.ignition.Ignition.iterations" => assert_eq!(r.ignition[0].iterations, 50),
                "reactions.ignition.Ignition.shape.type" => assert!(matches!(r.ignition[0].shape, ZoneShape::Box { .. })),
                // k-ε makes the automatic rate the slower of the two
                "turbulence" => assert_eq!(r.rate.value, RateModel::FiniteRateEddyDissipation),
                "reactions.eddy_dissipation.b" => assert_eq!((r.eddy_dissipation.a, r.eddy_dissipation.b), (3.0, 0.4)),
                _ => {}
            }
        }
        assert!(cc::of(session.case.setup.physics.by_name(&p).unwrap()).is_none());
    }

    #[test]
    fn the_reactions_panel_draws_each_value_once() {
        let mut session = session();
        let p = physics(&session);
        fluidcraft_api::execute(&mut session, "reactions.preset", json!({"physics": p, "mechanism": "methane_2step"})).unwrap();
        for z in ["Spark", "Pilot.1"] {
            fluidcraft_api::execute(
                &mut session,
                "reactions.ignition",
                json!({"physics": p, "ignition": {"name": z, "shape": {"type": "box", "min": [0.0, 0.0, 0.0], "max": [0.1, 0.1, 0.1]}}}),
            )
            .unwrap();
        }
        crate::setupprops::tests::nothing_is_cut_off(&session.case);
        let ctx = egui::Context::default();
        let input = || egui::RawInput { screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(340.0, 3000.0))), ..Default::default() };
        for turbulence in ["laminar", "realizable_k_epsilon"] {
            let (id, params) = edit_for(&session.case.setup, &SetupNode::Physics(p.clone()), "turbulence", json!(turbulence)).unwrap();
            fluidcraft_api::execute(&mut session, id, params).unwrap();
            for n in [SetupNode::Model(p.clone(), Model::Reactions), SetupNode::Physics(p.clone())] {
                for _ in 0..2 {
                    let mut asked = None;
                    let mut out = ctx.run_ui(input(), |ui| asked = Some(show(ui, &session.case, None, &n)));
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
        }
        // a zone whose name holds a dot still finds its fields
        let c = session.case.setup.physics.by_name(&p).unwrap();
        let (id, j) = edit(c, "reactions.ignition.Pilot.1.temperature", json!(2100.0)).unwrap();
        assert_eq!((id, j["ignition"]["temperature"].as_f64()), ("reactions.ignition", Some(2100.0)));
        // the tree finds the reactions' issues and values under their own node
        let at = SetupNode::from_path(&session.case.setup, &format!("physics/{p}/species/reactions/ignition/Spark"));
        assert_eq!(at, Some(SetupNode::Model(p.clone(), Model::Reactions)));
        // one step of methane releases its lower heating value, 50 MJ/kg (802 kJ/mol)
        let one = &cc::preset("methane_1step").unwrap().reactions[0];
        let (per_mol, per_kg) = heat_of_reaction(one).unwrap();
        assert!((per_mol / 802.3e3 - 1.0).abs() < 2e-3 && (per_kg / 50.0e6 - 1.0).abs() < 5e-3, "{per_mol} {per_kg}");
        // the rate models are named as the glossary has them
        for m in RateModel::ALL {
            assert_eq!(fluidcraft_api::glossary::lookup(rate_label(m)).unwrap().term, rate_label(m));
        }
        assert!(fluidcraft_api::glossary::lookup(Model::Reactions.label()).is_some());
    }
}
