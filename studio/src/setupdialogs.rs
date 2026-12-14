// SPDX-License-Identifier: AGPL-3.0-or-later
//! Dialogs that the setup tree's right-click menus open, for an edit that needs more than one
//! click: Copy conditions to... (the boundaries that get one boundary's conditions) and Assign
//! to region... (the parts that go to a region, and how their boundaries are made).
//!
//! A dialog changes the case only through one command of the command layer, which the app runs
//! when OK is pressed, so what it does is one undo step, is journaled, and an agent makes it
//! the same way.

use eframe::egui::{self, RichText};
use fluidcraft::case::Case;
use serde_json::{json, Value};

/// A dialog to open, as a menu asks for it.
#[derive(Clone, Debug, PartialEq)]
pub enum Open {
    /// Copy conditions to...: boundary `from` of `region` gives its conditions to the boundaries
    /// picked (`boundary.copy_conditions`).
    CopyConditions { region: String, from: String },
    /// Assign to region...: the parts picked to start with (none: pick them in the dialog)
    /// go to a region (`parts.assign`).
    AssignParts { parts: Vec<String> },
    /// Add from library...: search the material library and add a material (`material.library.add`).
    MaterialLibrary,
    /// New group… / Rename group…: asks for the group's name, then runs `command` (`object.group`
    /// or `setup.group`) with `params` and the name as `group`.
    GroupName { command: String, params: Value },
}

/// The dialog that entry `a` of a node's menu (the node-actions list: `studio` key
/// `copy_conditions` or `assign_parts`) opens for `node` (none: a folder's menu): a boundary's
/// Copy conditions to…, a part's Assign to region… with that part picked, a folder's with none.
pub fn open_for(a: &crate::nodeactions::NodeAction, node: Option<&crate::tree::NodeId>) -> Option<Open> {
    use crate::{setuptree::SetupNode, tree::NodeId};
    match (a.studio?, node) {
        ("copy_conditions", Some(NodeId::Setup(SetupNode::Boundary(region, from)))) => Some(Open::CopyConditions { region: region.clone(), from: from.clone() }),
        ("material_library", _) => Some(Open::MaterialLibrary),
        ("group_name", _) => Some(Open::GroupName { command: a.command.clone()?, params: a.params.clone()? }),
        ("assign_parts", _) => {
            let parts = a.params.as_ref().and_then(|p| p["parts"].as_array()).map(|v| v.iter().filter_map(|x| x.as_str().map(str::to_string)).collect()).unwrap_or_default();
            Some(Open::AssignParts { parts })
        }
        _ => None,
    }
}

/// The dialog open now, with what has been picked in it.
enum Dialog {
    CopyConditions { region: String, from: String, picked: Vec<String> },
    AssignParts(Assign),
    /// The search words typed so far.
    MaterialLibrary(String),
    GroupName { command: String, params: Value, name: String, focus: bool },
}

/// What the Assign to region... dialog has picked: the parts, the region (`None`: a new one,
/// named `name`) and one boundary for all surfaces (`one`) or one for each.
#[derive(Debug, Default)]
struct Assign {
    picked: Vec<String>,
    to: Option<String>,
    name: String,
    one: bool,
}

#[derive(Default)]
pub struct Dialogs {
    open: Option<Dialog>,
}

impl Dialogs {
    /// Open dialog `o` on the case as it is.
    pub fn open(&mut self, o: Open, case: &Case) {
        self.open = Some(match o {
            Open::CopyConditions { region, from } => Dialog::CopyConditions { region, from, picked: vec![] },
            Open::MaterialLibrary => Dialog::MaterialLibrary(String::new()),
            Open::GroupName { command, params } => {
                let name = params["group"].as_str().unwrap_or_default().to_string();
                Dialog::GroupName { command, params, name, focus: true }
            }
            Open::AssignParts { parts } => Dialog::AssignParts(Assign { picked: parts, to: None, name: case.setup.regions.unique_name("Region"), one: false }),
        });
    }

    /// Draw the dialog that is open, if any. Returns the command OK makes (id, parameters).
    pub fn show(&mut self, ctx: &egui::Context, case: &Case) -> Option<(String, Value)> {
        let d = self.open.as_mut()?;
        let (run, close) = match d {
            Dialog::CopyConditions { region, from, picked } => copy_conditions(ctx, case, region, from, picked),
            Dialog::AssignParts(a) => assign_parts(ctx, case, a),
            Dialog::MaterialLibrary(search) => material_library(ctx, case, search),
            Dialog::GroupName { command, params, name, focus } => group_name(ctx, command, params, name, focus),
        };
        if close || run.is_some() {
            self.open = None;
        }
        run
    }
}

/// Copy conditions to...: a box for each other boundary of the region. Returns the command to
/// run, and whether the dialog closes. It closes by itself when the boundary is gone (an undo).
fn copy_conditions(ctx: &egui::Context, case: &Case, region: &str, from: &str, picked: &mut Vec<String>) -> (Option<(String, Value)>, bool) {
    let Some(r) = case.setup.regions.by_name(region) else { return (None, true) };
    let Some(src) = r.boundaries.by_name(from) else { return (None, true) };
    let others: Vec<_> = r.boundaries.iter().filter(|b| b.name != from).collect();
    picked.retain(|n| others.iter().any(|b| b.name == *n));
    let (mut run, mut cancel) = (None, false);
    let m = egui::Modal::new(egui::Id::unique("copy conditions dialog")).show(ctx, |ui| {
        ui.set_width(440.0);
        ui.label(RichText::new("Copy conditions").size(18.0).strong());
        ui.add_space(4.0);
        let ty = crate::setuptree::boundary_type(src).word.to_lowercase();
        ui.label(format!(
            "The boundaries you pick get the conditions of \"{from}\" ({ty}): its type and values, inlet turbulence, heat, scalars, wind profile, wave damping, wall roughness and motion. They keep their names and surfaces, and one Undo takes it all back."
        ));
        ui.add_space(6.0);
        if others.is_empty() {
            ui.weak("The region has no other boundary.");
        } else {
            ui.horizontal(|ui| {
                ui.label(format!("To the boundaries of region \"{region}\":"));
                if ui.small_button("All").clicked() {
                    *picked = others.iter().map(|b| b.name.clone()).collect();
                }
                if ui.small_button("None").clicked() {
                    picked.clear();
                }
            });
            egui::ScrollArea::vertical().max_height(300.0).show(ui, |ui| {
                for b in &others {
                    let mut on = picked.contains(&b.name);
                    let ty = crate::setuptree::boundary_type(b).word.to_lowercase();
                    let r = ui.checkbox(&mut on, format!("{}  ({ty})", b.name));
                    let r = if b.surfaces.is_empty() { r } else { r.on_hover_text(format!("Surfaces: {}", b.surfaces.join(", "))) };
                    if r.changed() {
                        if on {
                            picked.push(b.name.clone());
                        } else {
                            picked.retain(|n| *n != b.name);
                        }
                    }
                }
            });
        }
        ui.add_space(8.0);
        ui.separator();
        ui.horizontal(|ui| {
            let n = picked.len();
            let text = match n {
                0 => "Copy".to_string(),
                1 => "Copy to 1 boundary".to_string(),
                _ => format!("Copy to {n} boundaries"),
            };
            if ui.add_enabled(n > 0, egui::Button::new(RichText::new(text).strong())).clicked() {
                // in the order the tree lists them
                let to: Vec<&str> = others.iter().filter(|b| picked.contains(&b.name)).map(|b| b.name.as_str()).collect();
                run = Some(("boundary.copy_conditions".to_string(), json!({"region": region, "from": from, "to": to})));
            }
            if ui.button("Cancel").clicked() {
                cancel = true;
            }
        });
    });
    (run, cancel || m.should_close())
}

/// Add from library...: a search box over the material library (name, state and source), a row
/// for each material with its values at their temperature and its source on hover, and Add (or,
/// for one of your own, Delete). Returns the command to run, and whether the dialog closes.
fn material_library(ctx: &egui::Context, case: &Case, search: &mut String) -> (Option<(String, Value)>, bool) {
    let (mut run, mut cancel) = (None, false);
    let m = egui::Modal::new(egui::Id::unique("material library dialog")).show(ctx, |ui| {
        ui.set_width(560.0);
        ui.label(RichText::new("Add a material from the library").size(18.0).strong());
        ui.add_space(4.0);
        ui.label("Fluids with the temperature and source of their values, the built-in materials and your own saved materials. Add copies one into the case, where you can change its values.");
        ui.add_space(6.0);
        ui.horizontal(|ui| {
            crate::app::field(ui, "Search");
            let r = ui.add(egui::TextEdit::singleline(search).desired_width(260.0).hint_text("air, water, 20, oil, glycerol, R134a"));
            r.request_focus();
        });
        ui.add_space(4.0);
        match fluidcraft_api::matlib::search(Some(search.as_str())) {
            Err(e) => {
                ui.colored_label(crate::preflight::WARN, e);
            }
            Ok(found) if found.is_empty() => {
                ui.weak("No material matches.");
            }
            Ok(found) => {
                egui::ScrollArea::vertical().id_salt("material library").max_height(320.0).show(ui, |ui| {
                    for e in &found {
                        let m = &e.material;
                        ui.horizontal(|ui| {
                            let in_case = case.setup.materials.find(&m.name).is_some();
                            let add = ui.add_enabled(!in_case, egui::Button::new("Add"));
                            let add = if in_case { add.on_disabled_hover_text("The case has a material of this name already: rename it first, or add this one under another name with material.library.add") } else { add };
                            if add.clicked() {
                                run = Some(("material.library.add".to_string(), json!({"name": m.name})));
                            }
                            let at = e.temperature_k.map(|t| format!(" at {:.0} °C", t - 273.15)).unwrap_or_default();
                            let tag = if e.origin == "user" { " (yours)" } else { "" };
                            ui.label(RichText::new(format!("{}{tag}", m.name)).strong()).on_hover_text(&e.source);
                            ui.weak(format!("{}{at}: {:.4} kg/m³, {:.3e} Pa·s", e.state, m.density, m.viscosity));
                            if e.origin == "user" && ui.small_button("Delete").on_hover_text("Delete from your library").clicked() {
                                run = Some(("material.library.delete".to_string(), json!({"name": m.name})));
                            }
                        });
                    }
                });
            }
        }
        ui.add_space(8.0);
        ui.separator();
        if ui.button("Close").clicked() {
            cancel = true;
        }
    });
    (run, cancel || m.should_close())
}

/// New group… and Rename group…: the name of the group. Returns the command to run, and whether the
/// dialog closes.
fn group_name(ctx: &egui::Context, command: &str, params: &Value, name: &mut String, focus: &mut bool) -> (Option<(String, Value)>, bool) {
    let (mut run, mut cancel) = (None, false);
    let m = egui::Modal::new(egui::Id::unique("group name dialog")).show(ctx, |ui| {
        ui.set_width(340.0);
        ui.label(RichText::new("Group").size(18.0).strong());
        ui.add_space(4.0);
        ui.label("A group is a sub-folder of the tree's folder. It only organises the tree; names, paths and runs stay as they are.");
        ui.add_space(6.0);
        let r = ui.add(egui::TextEdit::singleline(name).desired_width(f32::INFINITY));
        if std::mem::take(focus) {
            r.request_focus();
        }
        let enter = r.lost_focus() && ui.input(|i| i.key_pressed(egui::Key::Enter));
        let bad = name.trim().is_empty() || name.contains('/');
        if name.contains('/') {
            ui.weak("A group name cannot contain /");
        }
        ui.add_space(8.0);
        ui.separator();
        ui.horizontal(|ui| {
            if (ui.add_enabled(!bad, egui::Button::new(RichText::new("OK").strong())).clicked() || (enter && !bad)) && !bad {
                let mut p = params.clone();
                p["group"] = json!(name.trim());
                run = Some((command.to_string(), p));
            }
            if ui.button("Cancel").clicked() {
                cancel = true;
            }
        });
    });
    (run, cancel || m.should_close())
}

/// Assign to region...: the parts picked go to an existing region or a new one, with a
/// boundary for each surface or one for all. Returns the command to run, and whether the dialog
/// closes.
fn assign_parts(ctx: &egui::Context, case: &Case, a: &mut Assign) -> (Option<(String, Value)>, bool) {
    let s = &case.setup;
    if s.parts.is_empty() {
        return (None, true);
    }
    a.picked.retain(|n| s.parts.find(n).is_some());
    if a.to.as_ref().is_some_and(|r| s.regions.find(r).is_none()) {
        a.to = None;
    }
    let (mut run, mut cancel) = (None, false);
    let m = egui::Modal::new(egui::Id::unique("assign parts dialog")).show(ctx, |ui| {
        ui.set_width(460.0);
        ui.label(RichText::new("Assign parts to a region").size(18.0).strong());
        ui.add_space(4.0);
        ui.label("The surfaces of the parts you pick leave the boundaries they are in and become boundaries of the region. Each new boundary keeps the conditions its surfaces had, else it is a no-slip wall; a boundary left with no surface goes. One Undo takes it all back.");
        ui.add_space(6.0);
        ui.horizontal(|ui| {
            crate::app::field(ui, "Parts");
            if ui.small_button("All").clicked() {
                a.picked = s.parts.iter().map(|p| p.name.clone()).collect();
            }
            if ui.small_button("None").clicked() {
                a.picked.clear();
            }
        });
        egui::ScrollArea::vertical().id_salt("assign parts").max_height(220.0).show(ui, |ui| {
            for p in s.parts.iter() {
                let mut on = a.picked.contains(&p.name);
                let mut regions: Vec<String> = s.regions.iter().filter(|r| s.parts_in(&r.name).contains(&p.name)).map(|r| r.name.clone()).collect();
                if regions.is_empty() {
                    regions.push("no region".into());
                }
                let r = ui.checkbox(&mut on, format!("{}  (in {})", p.name, regions.join(", "))).on_hover_text(format!("Surfaces: {}", p.surfaces.join(", ")));
                if r.changed() {
                    if on {
                        a.picked.push(p.name.clone());
                    } else {
                        a.picked.retain(|n| *n != p.name);
                    }
                }
            }
        });
        ui.add_space(6.0);
        egui::Grid::new("assign parts to").num_columns(2).spacing([10.0, 6.0]).show(ui, |ui| {
            crate::app::field(ui, "Region");
            ui.vertical(|ui| {
                ui.horizontal(|ui| {
                    ui.radio_value(&mut a.to, None, "New region");
                    ui.add_enabled(a.to.is_none(), egui::TextEdit::singleline(&mut a.name).desired_width(160.0));
                });
                if !s.regions.is_empty() {
                    ui.horizontal(|ui| {
                        if ui.radio(a.to.is_some(), "Existing region").clicked() && a.to.is_none() {
                            a.to = s.regions.get(0).map(|r| r.name.clone());
                        }
                        let shown = a.to.clone().unwrap_or_else(|| s.regions.get(0).map(|r| r.name.clone()).unwrap_or_default());
                        egui::ComboBox::from_id_salt("assign parts region").selected_text(shown).show_ui(ui, |ui| {
                            for r in s.regions.iter() {
                                ui.selectable_value(&mut a.to, Some(r.name.clone()), &r.name);
                            }
                        });
                    });
                }
            });
            ui.end_row();
            crate::app::field(ui, "Boundaries");
            ui.vertical(|ui| {
                ui.radio_value(&mut a.one, false, "One boundary for each surface");
                ui.radio_value(&mut a.one, true, "One boundary for all surfaces");
            });
            ui.end_row();
        });
        let problem = match &a.to {
            None if a.name.trim().is_empty() => Some("Name the new region.".to_string()),
            None if s.regions.find(a.name.trim()).is_some() => Some(format!("There is a region named \"{}\" already: pick it as an existing region.", a.name.trim())),
            _ => None,
        };
        if let Some(p) = &problem {
            ui.colored_label(crate::preflight::WARN, p);
        }
        ui.add_space(8.0);
        ui.separator();
        ui.horizontal(|ui| {
            let n = a.picked.len();
            let text = match n {
                0 => "Assign".to_string(),
                1 => "Assign 1 part".to_string(),
                _ => format!("Assign {n} parts"),
            };
            if ui.add_enabled(n > 0 && problem.is_none(), egui::Button::new(RichText::new(text).strong())).clicked() {
                // in the order the tree lists them
                let parts: Vec<&str> = s.parts.iter().filter(|p| a.picked.contains(&p.name)).map(|p| p.name.as_str()).collect();
                let region = a.to.clone().unwrap_or_else(|| a.name.trim().to_string());
                let boundaries = if a.one { "one" } else { "per_surface" };
                run = Some(("parts.assign".to_string(), json!({"parts": parts, "region": region, "boundaries": boundaries})));
            }
            if ui.button("Cancel").clicked() {
                cancel = true;
            }
        });
    });
    (run, cancel || m.should_close())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The dialog closes by itself when the boundary it copies from is gone.
    #[test]
    fn copy_conditions_closes_when_its_boundary_is_gone() {
        let case = Case::default();
        let mut d = Dialogs::default();
        d.open(Open::CopyConditions { region: "Tunnel".into(), from: "No such boundary".into() }, &case);
        let ctx = egui::Context::default();
        let mut run = Some(("x".to_string(), Value::Null));
        ctx.run_ui(Default::default(), |ui| run = d.show(ui.ctx(), &case)).drop_without_applying_deltas();
        assert!(run.is_none() && d.open.is_none());
        // with a boundary there, it stays open until OK or Cancel
        d.open(Open::CopyConditions { region: "Tunnel".into(), from: "Outlet".into() }, &case);
        ctx.run_ui(Default::default(), |ui| run = d.show(ui.ctx(), &case)).drop_without_applying_deltas();
        assert!(run.is_none() && d.open.is_some());
    }

    /// The menus' entries open the dialogs: a boundary's Copy conditions to…, a part's Assign to
    /// region… with the part picked, the Regions folder's with none; New region adds one at once.
    #[test]
    fn menu_entries_open_the_dialogs() {
        use crate::nodeactions::{actions, folder_actions, State};
        use crate::{setuptree::SetupNode, tree::NodeId};
        let mut s = fluidcraft_api::Session::default();
        fluidcraft_api::execute(&mut s, "region.add", serde_json::json!({"name": "Inner"})).unwrap();
        let case = &s.case;
        let entry = |list: &[crate::nodeactions::NodeAction], label: &str| list.iter().find(|a| a.label == label).cloned().unwrap_or_else(|| panic!("no {label}"));
        let outlet = NodeId::Setup(SetupNode::Boundary("Tunnel".into(), "Outlet".into()));
        let copy = entry(&actions(case, &outlet, State::default()), "Copy conditions to…");
        assert!(matches!(crate::nodeactions::commands(Some(&outlet), &copy).as_slice(), [crate::tree::Command::Dialog(Open::CopyConditions { region, from })] if region == "Tunnel" && from == "Outlet"));
        let part = case.setup.parts.get(0).unwrap().name.clone();
        let node = NodeId::Setup(SetupNode::Part(part.clone()));
        let assign = entry(&actions(case, &node, State::default()), "Assign to region…");
        assert!(matches!(crate::nodeactions::commands(Some(&node), &assign).as_slice(), [crate::tree::Command::Dialog(Open::AssignParts { parts })] if *parts == [part.clone()]));
        let regions = folder_actions(case, "regions", State::default());
        let assign = entry(&regions, "Assign parts to a region…");
        assert!(matches!(crate::nodeactions::commands(None, &assign).as_slice(), [crate::tree::Command::Dialog(Open::AssignParts { parts })] if parts.is_empty()));
        let new = entry(&regions, "New region");
        assert!(matches!(crate::nodeactions::commands(None, &new).as_slice(), [crate::tree::Command::Exec(id, p)] if id == "region.add" && p["name"] == "Region"));
        // greyed while a run goes, with the reason
        let busy = State { busy: true, ..State::default() };
        assert!(!entry(&actions(case, &outlet, busy), "Copy conditions to…").enabled);
    }

    /// Assign to region... starts with the parts the menu gave and a new region named so that
    /// no region has the name.
    #[test]
    fn assign_parts_starts_with_a_new_region_of_a_free_name() {
        let mut case = Case::default();
        case.setup.regions.0[0].name = "Region".into();
        let mut d = Dialogs::default();
        d.open(Open::AssignParts { parts: vec!["Part".into()] }, &case);
        let Some(Dialog::AssignParts(a)) = &d.open else { panic!("not open") };
        assert_eq!((a.picked.as_slice(), a.to.as_ref(), a.name.as_str(), a.one), (&["Part".to_string()][..], None, "Region 2", false));
        let ctx = egui::Context::default();
        let mut run = None;
        ctx.run_ui(Default::default(), |ui| run = d.show(ui.ctx(), &case)).drop_without_applying_deltas();
        assert!(run.is_none() && d.open.is_some(), "open until OK or Cancel");
    }
}
