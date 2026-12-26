// SPDX-License-Identifier: AGPL-3.0-or-later
//! Right-click a physics > Models…: every model group of the physics on one page, with the
//! chosen model, the other choices greyed with their reasons, and the groups FluidCraft chose
//! automatically marked "auto" (STAR-CCM+: Physics Model Selection; Fluent: Models). The choices
//! are those of `Case::physics_choices` (`physics.choices`), and picking one is `physics.set`.

use crate::setuptree::choice_label;
use eframe::egui::{self, RichText};
use fluidcraft::case::Case;
use fluidcraft_case::setup::Continuum;
use serde_json::{json, Value};

/// One choice of a group.
#[derive(Clone, Debug, PartialEq)]
pub struct Opt {
    pub value: String,
    pub label: String,
    pub chosen: bool,
    /// Why it cannot be picked now.
    pub why_not: Option<String>,
}

/// A model group: its choices, whether the choice is automatic, and whether the window can set it.
#[derive(Clone, Debug, PartialEq)]
pub struct Group {
    pub field: &'static str,
    pub title: &'static str,
    pub auto: bool,
    /// The window picks it with `physics.set`; the others are changed in the physics' panel.
    pub pickable: bool,
    pub opts: Vec<Opt>,
}

/// The groups of the physics `c` of `case`, in the order of its panel.
pub fn groups(case: &Case, c: &Continuum) -> Vec<Group> {
    let choices = case.physics_choices(c);
    let time = serde_json::to_value(c.time).ok().and_then(|v| v.as_str().map(str::to_string)).unwrap_or_default();
    let phases = if c.mixture.is_some() { "mixture" } else if c.free_surface() { "free_surface" } else { "single" };
    let gravity = if c.gravity.is_some() { "on" } else { "off" };
    let mut v = vec![
        ("phases", "Phases", phases.to_string(), false, false),
        ("time", "Time", time, false, true),
        ("turbulence", "Turbulence", c.turbulence.id().to_string(), c.turbulence_choice.as_ref().is_some_and(|r| r.is_auto()), true),
    ];
    if c.turbulence.uses_wall_treatment() || case.lattice_runs(&c.name) {
        v.push(("wall_treatment", "Wall treatment", c.wall_treatment.id().to_string(), false, true));
    }
    v.push(("gravity", "Gravity", gravity.to_string(), false, true));
    v.push(("equation_of_state", "Density", c.equation_of_state.id().to_string(), false, false));
    v.into_iter()
        .map(|(field, title, now, auto, pickable)| {
            let mut opts: Vec<Opt> = choices
                .iter()
                .filter(|x| x.field == field)
                .map(|x| Opt { value: x.value.clone(), label: choice_label(&x.value), chosen: x.value == now, why_not: x.why_not.clone() })
                .collect();
            // a choice the picker does not list (the mixture model) is still the chosen one
            if !opts.iter().any(|o| o.chosen) {
                opts.push(Opt { value: now.clone(), label: if now == "mixture" { "Mixture (dispersed phase)".into() } else { choice_label(&now) }, chosen: true, why_not: None });
            }
            Group { field, title, auto, pickable, opts }
        })
        .collect()
}

/// The `physics.set` parameter a pick of `value` in group `field` is: its key and value.
pub fn pick(field: &str, value: &str) -> Option<(&'static str, Value)> {
    Some(match (field, value) {
        ("time", v) => ("time", json!(v)),
        ("turbulence", v) => ("turbulence", json!(v)),
        ("wall_treatment", v) => ("wall_treatment", json!(v)),
        ("gravity", "on") => ("gravity", json!(fluidcraft_case::setup::STANDARD_GRAVITY)),
        ("gravity", "off") => ("gravity_off", json!(true)),
        _ => return None,
    })
}

#[derive(Default)]
pub struct ModelsWindow {
    physics: Option<String>,
}

impl ModelsWindow {
    pub fn open_for(&mut self, physics: &str) {
        self.physics = Some(physics.to_string());
    }

    /// Draw the window; a pick comes back as the physics, the `physics.set` key and its value.
    pub fn show(&mut self, ctx: &egui::Context, case: &Case) -> Option<(String, &'static str, Value)> {
        let name = self.physics.clone()?;
        let Some(c) = case.setup.physics.by_name(&name) else {
            self.physics = None;
            return None;
        };
        let mut asked = None;
        let mut open = true;
        crate::modal::window(ctx, format!("Models: {name}")).open(&mut open).default_width(460.0).show(ctx, |ui| {
            ui.weak("The chosen model of each group; the others greyed with the reason. \"auto\": FluidCraft chose it from the flow (set it to make it yours).");
            ui.add_space(4.0);
            for g in groups(case, c) {
                ui.horizontal(|ui| {
                    ui.strong(g.title);
                    if g.auto {
                        ui.label(RichText::new("auto").small().weak()).on_hover_text("Chosen by FluidCraft; picking a model makes it yours");
                    }
                    if !g.pickable {
                        ui.weak("(change it in the physics' properties)");
                    }
                });
                ui.indent(g.field, |ui| {
                    for o in &g.opts {
                        let can = g.pickable && o.why_not.is_none();
                        let r = ui.add_enabled(can || o.chosen, egui::Button::selectable(o.chosen, &o.label));
                        let r = match &o.why_not {
                            Some(why) => r.on_disabled_hover_text(why),
                            None => r,
                        };
                        if r.clicked() && !o.chosen && can {
                            asked = pick(g.field, &o.value).map(|(k, v)| (name.clone(), k, v));
                        }
                        if let Some(why) = &o.why_not {
                            ui.weak(why);
                        }
                    }
                });
                ui.add_space(4.0);
            }
        });
        if !open {
            self.physics = None;
        }
        asked
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use fluidcraft_case::setup::Turbulence;

    fn physics() -> (Case, Continuum) {
        let case = fluidcraft_api::Session::default().case.clone();
        let c = case.setup.physics.get(0).cloned().expect("a new case has a physics");
        (case, c)
    }

    #[test]
    fn every_group_names_its_chosen_model_and_greys_the_rest_with_reasons() {
        let (case, mut c) = physics();
        c.turbulence = Turbulence::Les;
        let g = groups(&case, &c);
        let titles: Vec<&str> = g.iter().map(|x| x.title).collect();
        assert!(titles.starts_with(&["Phases", "Time", "Turbulence"]), "{titles:?}");
        for x in &g {
            assert_eq!(x.opts.iter().filter(|o| o.chosen).count(), 1, "{}: one chosen", x.title);
        }
        let time = g.iter().find(|x| x.field == "time").unwrap();
        // LES runs in time: the steady choice is greyed with the reason
        let steady = time.opts.iter().find(|o| o.value == "steady").unwrap();
        assert!(steady.why_not.as_deref().is_some_and(|w| w.contains("LES")), "{steady:?}");
        assert!(g.iter().find(|x| x.field == "turbulence").unwrap().opts.iter().any(|o| o.chosen && o.value == Turbulence::Les.id()));
        // phases are changed in the panel, time is picked here
        assert!(!g[0].pickable && time.pickable);
    }

    /// A lattice's walls can take the law of the wall, so its physics has the choice though it has no turbulence model.
    #[test]
    fn a_lattice_case_has_the_wall_treatment_to_pick_from() {
        let (mut case, c) = physics();
        assert!(!c.turbulence.uses_wall_treatment(), "{:?}", c.turbulence);
        let walls = |case: &Case| groups(case, &c).into_iter().find(|x| x.field == "wall_treatment");
        case.solver.method = fluidcraft::case::SolverMethod::Lbm { collision: Default::default(), gpu: false };
        let g = walls(&case).expect("the lattice has it");
        assert!(g.pickable && g.opts.len() == 3 && g.opts.iter().all(|o| o.why_not.is_none()), "{g:?}");
        case.solver.method = fluidcraft::case::SolverMethod::FvRans { time: Default::default(), turbulence: Default::default() };
        assert!(walls(&case).is_none(), "laminar in the finite volumes");
    }

    #[test]
    fn an_automatic_turbulence_choice_is_marked_and_picks_are_physics_set_parameters() {
        let (case, mut c) = physics();
        c.turbulence_choice = Some(fluidcraft_case::Resolved::auto(Turbulence::Laminar, "rule", "formula", vec![]));
        assert!(groups(&case, &c).iter().find(|x| x.field == "turbulence").unwrap().auto);
        c.turbulence_choice = Some(fluidcraft_case::Resolved::user(Turbulence::Laminar));
        assert!(!groups(&case, &c).iter().find(|x| x.field == "turbulence").unwrap().auto);
        assert_eq!(pick("time", "transient"), Some(("time", json!("transient"))));
        assert_eq!(pick("gravity", "off"), Some(("gravity_off", json!(true))));
        assert_eq!(pick("gravity", "on").map(|p| p.0), Some("gravity"));
        assert_eq!(pick("phases", "single"), None);
    }
}
