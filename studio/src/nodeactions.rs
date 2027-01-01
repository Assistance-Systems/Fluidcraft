// SPDX-License-Identifier: AGPL-3.0-or-later
//! One right-click contract for every node of both trees. What a node can do comes from one
//! list ([`fluidcraft_api::nodeactions`], which `node.actions` gives agents), in the same order
//! in every menu: the default action (Open or Edit, bold), New …, Rename (F2), Duplicate
//! (Ctrl+D), Copy (Ctrl+C), Paste (Ctrl+V), Delete (Del), what is special to the node, and What
//! is this?. The tree's menus, the search (Ctrl+K) and the keys all take it, so they cannot
//! disagree. What a node cannot do stays in its menu, greyed, with the reason on hover; a key
//! that asks for it says the reason in the status bar.

use crate::setuptree::SetupNode;
use crate::tree::{Command, NodeId};
use eframe::egui::{self, RichText};
use fluidcraft::case::{Case, Edit, Kind};
pub use fluidcraft_api::nodeactions::{find, NodeAction, Role, State, LOCKED};
use serde_json::{json, Value};

/// The menu of `node`, in order (empty for a node that is not in the tree).
pub fn actions(case: &Case, node: &NodeId, st: State) -> Vec<NodeAction> {
    grey_paste_values(case, fluidcraft_api::nodeactions::actions(case, &node.path(), st).unwrap_or_default())
}

/// The clip Studio last put on the clipboard with Copy: Paste values is greyed, with the reason,
/// for an object it does not fit. What another program copied is not known until it is pasted.
static LAST_CLIP: std::sync::Mutex<Option<String>> = std::sync::Mutex::new(None);

/// Remember the clip a Copy put on the clipboard (`None`: forget it).
pub fn remember_clip(text: Option<String>) {
    if let Ok(mut c) = LAST_CLIP.lock() {
        *c = text;
    }
}

/// Grey the Paste values entry of `list` when the clip last copied does not fit its objects.
fn grey_paste_values(case: &Case, mut list: Vec<NodeAction>) -> Vec<NodeAction> {
    let clip = LAST_CLIP.lock().ok().and_then(|c| c.clone());
    if let (Some(clip), Some(a)) = (clip, list.iter_mut().find(|a| a.role == Role::PasteValues && a.enabled)) {
        let onto: Vec<String> = a.params.as_ref().and_then(|p| p["onto"].as_array()).into_iter().flatten().filter_map(|x| x.as_str().map(str::to_string)).collect();
        if let Some(why) = onto.iter().find_map(|p| fluidcraft_api::clipboard::values_fit(case, &clip, p).err()) {
            a.enabled = false;
            a.why_not = Some(why);
        }
    }
    list
}

/// The menu of the folder at `path` ("reports", "regions/Tunnel/boundaries").
pub fn folder_actions(case: &Case, path: &str, st: State) -> Vec<NodeAction> {
    fluidcraft_api::nodeactions::actions(case, path, st).unwrap_or_default()
}

/// The tree's command for a command of the command layer: an [`Edit`] of the case's object tree
/// where it is one (Studio then keeps its tabs and selection in step), else the command itself.
pub fn to_command(id: &str, params: &Value) -> Command {
    let mut j = params.clone();
    if let Some(o) = j.as_object_mut() {
        o.insert("command".into(), json!(id));
    }
    match serde_json::from_value::<Edit>(j) {
        Ok(e) => Command::Edit(e),
        Err(_) => Command::Exec(id.into(), params.clone()),
    }
}

/// What the tree does for entry `a` of the menu of `node` (of a folder: `None`); nothing for a
/// menu of choices.
pub fn commands(node: Option<&NodeId>, a: &NodeAction) -> Vec<Command> {
    let params = a.params.clone().unwrap_or(Value::Null);
    let at = |f: &dyn Fn(&NodeId) -> Command| node.map(f).into_iter().collect::<Vec<_>>();
    match a.studio {
        Some("edit" | "split_by_angle") => at(&|n| Command::Select(n.clone())),
        Some("open") => at(&|n| Command::Open(n.clone())),
        Some("rename") => at(&|n| Command::StartRename(n.clone())),
        // several nodes selected together name their paths
        Some("copy") => match params["paths"].as_array() {
            Some(p) => vec![Command::Copy(p.iter().filter_map(|x| x.as_str().map(str::to_string)).collect())],
            None => at(&|n| Command::Copy(vec![n.path()])),
        },
        Some("render_in_blender") => at(&|n| Command::RenderInBlender(n.label())),
        // Show in scene > New scene or a scene: the command, then the scene opened
        Some("show_in_scene") => a.command.iter().map(|id| Command::ShowInScene(id.clone(), params.clone())).collect(),
        Some("extract_table") => at(&|n| Command::ExtractTable(n.label())),
        Some("export_table") => at(&|n| Command::ExportTable(n.label())),
        Some("paste") => vec![Command::Paste(params)],
        Some("paste_values") => vec![Command::PasteValues],
        Some("explain") => vec![Command::Explain(params["term"].as_str().unwrap_or_default().to_string())],
        Some("import_stl") => vec![Command::ImportStl],
        Some("import_table") => vec![Command::ImportTable],
        // a mesh is checked on a thread of its own, its panel showing the answer
        Some("check_mesh") => params["mesh"].as_str().map(|m| vec![Command::CheckMesh(m.into())]).unwrap_or_default(),
        // a save dialog asks where; the mesh is written through mesh.export
        Some("export_mesh") => params["mesh"].as_str().map(|m| vec![Command::ExportMesh(m.into(), params["format"] == "openfoam")]).unwrap_or_default(),
        // the setup tree's dialogs: Copy conditions to…, Assign to region…
        Some("copy_conditions" | "assign_parts" | "material_library" | "group_name") => crate::setupdialogs::open_for(a, node).map(Command::Dialog).into_iter().collect(),
        Some("models") => params["name"].as_str().map(|n| vec![Command::Models(n.into())]).unwrap_or_default(),
        Some("study_part") => params["target"].as_str().map(|t| vec![Command::StudyPart(t.into())]).unwrap_or_default(),
        // a folder's objects in one table, as a tab
        Some("table") => params["path"].as_str().map(|p| vec![Command::Open(NodeId::Table(p.into()))]).unwrap_or_default(),
        // a new parameter is named at once, in the tree
        Some("new_parameter") => {
            let name = params["name"].as_str().unwrap_or_default().to_string();
            vec![Command::Exec("parameter.add".into(), params), Command::StartRename(NodeId::obj(Kind::Parameter, &name))]
        }
        Some(_) => vec![],
        None => match &a.command {
            Some(id) => vec![to_command(id, &params)],
            None => vec![],
        },
    }
}

/// What a menu draws itself in the list's order.
pub enum Slot<'a> {
    /// The choices of an entry Studio builds (New …, Couple to a structure (FSI)).
    Menu(&'a NodeAction),
    /// Items of its own after the node's kind items (a mesh's Generate mesh, Export mesh, …;
    /// a folder's Create HTML report…).
    Extra,
}

/// What a menu draws itself: see [`Slot`].
pub type Custom<'a> = dyn FnMut(&mut egui::Ui, Slot, &mut Vec<Command>) + 'a;

/// Nothing of its own.
pub fn none(_: &mut egui::Ui, _: Slot, _: &mut Vec<Command>) {}

/// Only the choices of its New … entry, drawn by `f`.
pub fn new_menu<'a>(mut f: impl FnMut(&mut egui::Ui, &mut Vec<Command>) + 'a) -> impl FnMut(&mut egui::Ui, Slot, &mut Vec<Command>) + 'a {
    move |ui, slot, out| {
        if let Slot::Menu(_) = slot {
            f(ui, out)
        }
    }
}

/// The context menu of `node`; of the selection, when `node` is one of several nodes selected
/// together ([`crate::selection`]).
pub fn menu(ui: &mut egui::Ui, case: &Case, node: &NodeId, st: State, out: &mut Vec<Command>, custom: &mut Custom) {
    match crate::selection::with(node) {
        Some(nodes) => {
            let paths: Vec<String> = nodes.iter().map(NodeId::path).collect();
            ui.weak(fluidcraft_api::selection::word(case, &paths));
            draw(ui, None, &selection_actions(case, &nodes, st), out, &mut none);
        }
        None => draw(ui, Some(node), &actions(case, node, st), out, custom),
    }
}

/// What comes first in the menu of `node` where its surface `surface` was clicked in a view: what that surface is, to change it
/// and no other surface of its boundary. Then whose menu the rest is. Nothing where the boundary has that surface alone.
pub fn surface_first(ui: &mut egui::Ui, case: &Case, node: &NodeId, surface: &str, st: State, out: &mut Vec<Command>) {
    let NodeId::Setup(SetupNode::Boundary(r, b)) = node else { return };
    let Some(one) = fluidcraft_api::nodeactions::surface_type(case, r, b, surface, st) else { return };
    draw(ui, Some(node), &[one], out, &mut none);
    ui.separator();
    let n = case.setup.regions.by_name(r).and_then(|r| r.boundaries.by_name(b)).map_or(0, |b| b.surfaces.len());
    ui.weak(format!("{b}, with its {n} surfaces"));
}

/// The menu of several nodes selected together: what applies to all of them.
pub fn selection_actions(case: &Case, nodes: &[NodeId], st: State) -> Vec<NodeAction> {
    let paths: Vec<String> = nodes.iter().map(NodeId::path).collect();
    grey_paste_values(case, fluidcraft_api::nodeactions::actions_of(case, &paths, st).unwrap_or_default())
}

/// The context menu of the folder at `path`: New, Paste, its own items and What is this?.
pub fn folder_menu(ui: &mut egui::Ui, case: &Case, path: &str, st: State, out: &mut Vec<Command>, custom: &mut Custom) {
    draw(ui, None, &folder_actions(case, path, st), out, custom);
}

/// The group of a role, for the separators between them.
fn group(r: Role) -> u8 {
    match r {
        Role::Default => 0,
        Role::New => 1,
        Role::Rename | Role::Duplicate | Role::Copy | Role::Paste | Role::PasteValues | Role::Delete => 2,
        Role::Kind => 3,
        Role::Help => 4,
    }
}

/// Draw `list` as a menu, in its order, with a separator between its groups.
pub fn draw(ui: &mut egui::Ui, node: Option<&NodeId>, list: &[NodeAction], out: &mut Vec<Command>, custom: &mut Custom) {
    if list.iter().any(|a| a.why_not.as_deref() == Some(LOCKED)) {
        crate::tree::locked_note(ui, true);
    }
    let mut last = None;
    let mut extra_done = false;
    for a in list {
        let g = group(a.role);
        if a.role == Role::Help && !extra_done {
            // what the menu draws of its own goes with the node's kind items
            extra_done = true;
            let apart = last.is_some_and(|l| l != 3);
            if apart {
                ui.separator();
            }
            let y = ui.cursor().min.y;
            custom(ui, Slot::Extra, out);
            if ui.cursor().min.y > y {
                last = Some(3);
            } else if apart {
                // nothing of its own: the separator drawn is the one before What is this?
                last = Some(g);
            }
        }
        if last.is_some_and(|l| l != g) {
            ui.separator();
        }
        last = Some(g);
        entry(ui, node, a, out, custom);
    }
}

/// One entry: a button with its key, or a submenu of choices; greyed with the reason when it
/// cannot be done.
fn entry(ui: &mut egui::Ui, node: Option<&NodeId>, a: &NodeAction, out: &mut Vec<Command>, custom: &mut Custom) {
    let text = if a.role == Role::Default { RichText::new(&a.label).strong() } else { RichText::new(&a.label) };
    let explain = |r: egui::Response| {
        let r = match &a.hint {
            Some(h) => r.on_hover_text(h),
            None => r,
        };
        match &a.why_not {
            Some(w) => r.on_disabled_hover_text(w),
            None => r,
        }
    };
    if !a.items.is_empty() || a.studio == Some("menu") {
        let r = ui.add_enabled_ui(a.enabled, |ui| {
            ui.menu_button(text, |ui| {
                if a.items.is_empty() {
                    custom(ui, Slot::Menu(a), out);
                }
                for i in &a.items {
                    choice(ui, node, a.multiple, i, out);
                }
            })
        });
        explain(r.response);
        return;
    }
    let mut b = egui::Button::new(text);
    // its key as the keymap has it (⌘ on a Mac), where the entry names one
    if let Some(d) = a.shortcut.and(crate::keys::of_role(a.role)) {
        b = b.shortcut_text(crate::keys::text(ui.ctx(), d));
    }
    if explain(ui.add_enabled(a.enabled, b)).clicked() {
        out.extend(commands(node, a));
    }
}

/// A choice of a submenu: a checkbox of a list switched on and off one by one, else a pick of one.
fn choice(ui: &mut egui::Ui, node: Option<&NodeId>, multiple: bool, i: &NodeAction, out: &mut Vec<Command>) {
    let on = i.checked == Some(true);
    let r = if multiple {
        let mut v = on;
        ui.add_enabled(i.enabled, egui::Checkbox::new(&mut v, &i.label))
    } else {
        ui.add_enabled(i.enabled, egui::Button::selectable(on, &i.label))
    };
    let r = match (&i.why_not, &i.hint) {
        (Some(w), _) => r.on_disabled_hover_text(w),
        (None, Some(h)) => r.on_hover_text(h),
        (None, None) => r,
    };
    // picking the current choice again changes nothing
    if r.clicked() && (multiple || !on) {
        out.extend(commands(node, i));
    }
}

/// The state the list depends on, from the tree's.
pub fn state(busy: bool, has_part: bool) -> State {
    State { busy, has_part, pass_time: crate::tree::pass_time() }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The texts of a menu as it is painted.
    fn painted(list: &[NodeAction]) -> Vec<String> {
        painted_by(|ui, cmds| draw(ui, Some(&NodeId::Solver), list, cmds, &mut none))
    }

    /// The texts of what `menu` paints, which asks for nothing by itself.
    fn painted_by(menu: impl Fn(&mut egui::Ui, &mut Vec<Command>)) -> Vec<String> {
        fn walk(s: &egui::Shape, out: &mut Vec<String>) {
            match s {
                egui::Shape::Text(t) => out.push(t.galley.text().to_string()),
                egui::Shape::Vec(v) => v.iter().for_each(|s| walk(s, out)),
                _ => {}
            }
        }
        let ctx = egui::Context::default();
        let mut text = vec![];
        for _ in 0..2 {
            let input = egui::RawInput { screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(400.0, 800.0))), ..Default::default() };
            let mut out = ctx.run_ui(input, |ui| {
                let mut cmds = vec![];
                menu(ui, &mut cmds);
                assert!(cmds.is_empty());
            });
            text.clear();
            std::mem::take(&mut out.shapes).iter().for_each(|c| walk(&c.shape, &mut text));
            out.drop_without_applying_deltas();
        }
        text
    }

    /// A surface clicked in a view comes first in the menu, and then whose menu the rest is. A boundary with one surface has
    /// only its own.
    #[test]
    fn the_menu_of_a_clicked_surface_begins_with_it() {
        let case = Case::default();
        let menu = |b: &str, surface: &str| {
            let node = NodeId::Setup(SetupNode::Boundary("Tunnel".into(), b.into()));
            painted_by(|ui, cmds| surface_first(ui, &case, &node, surface, State::default(), cmds))
        };
        let text = menu("Tunnel sides", "domain/z-");
        assert!(text.iter().any(|t| t.contains("Type of \u{201c}\u{2212}Z\u{201d}")) && text.iter().any(|t| t == "Tunnel sides, with its 4 surfaces"), "{text:?}");
        assert_eq!(menu("Inlet", "domain/x-"), Vec::<String>::new());
    }

    /// Every menu has the same order, with the keys beside the entries; what a node cannot do
    /// is there too.
    #[test]
    fn a_menu_shows_the_list_in_order_with_its_keys() {
        let mut s = fluidcraft_api::Session::default();
        fluidcraft_api::execute(&mut s, "physics.set", json!({"name": "Fluid", "phases": {"type": "single", "material": "Water"}})).unwrap();
        let water = actions(&s.case, &NodeId::Setup(crate::setuptree::SetupNode::Material("Water".into())), State::default());
        let t = painted(&water);
        let at = |x: &str| t.iter().position(|s| s == x).unwrap_or_else(|| panic!("{x} not in {t:?}"));
        assert!(at("Edit") < at("New material") && at("New material") < at("Rename") && at("Rename") < at("Duplicate"), "{t:?}");
        assert!(at("Duplicate") < at("Copy") && at("Copy") < at("Paste") && at("Paste") < at("Delete") && at("Delete") < at("What is this?"), "{t:?}");
        let ctrl = if cfg!(target_os = "macos") { "Cmd" } else { "Ctrl" };
        for k in ["F2", "Ctrl+D", "Ctrl+C", "Ctrl+V", "Del", "F1"] {
            at(&k.replace("Ctrl", ctrl));
        }
        // a built-in material cannot be renamed: the entry is there, greyed, saying why
        let rename = find(&water, Role::Rename).unwrap();
        assert_eq!(rename.why_not.as_deref(), Some("Built-in material: duplicate it to change it"));
    }

    /// The tree's commands for the entries: an Edit where the command is one, so Studio keeps its
    /// tabs in step, the command itself otherwise.
    #[test]
    fn entries_become_the_trees_commands() {
        let case = Case::default();
        let report = NodeId::obj(Kind::Report, "Drag force");
        let list = actions(&case, &report, State::default());
        let of = |r: Role| commands(Some(&report), find(&list, r).unwrap());
        assert!(matches!(of(Role::Delete).as_slice(), [Command::Edit(Edit::Delete { .. })]));
        assert!(matches!(of(Role::Rename).as_slice(), [Command::StartRename(n)] if *n == report));
        assert!(matches!(of(Role::Copy).as_slice(), [Command::Copy(p)] if p == &vec!["reports/Drag force".to_string()]));
        assert!(matches!(of(Role::Help).as_slice(), [Command::Explain(w)] if w == "Report"));
        let inlet = NodeId::Setup(crate::setuptree::SetupNode::Boundary("Tunnel".into(), "Inlet".into()));
        let list = actions(&case, &inlet, State::default());
        assert!(matches!(commands(Some(&inlet), find(&list, Role::Delete).unwrap()).as_slice(), [Command::Exec(id, _)] if id == "setup.delete"));
        assert!(matches!(commands(Some(&inlet), find(&list, Role::Paste).unwrap()).as_slice(), [Command::Paste(p)] if p["region"] == "Tunnel"));
    }

    /// Paste values is greyed, with the reason, for an object the last Copy does not fit.
    #[test]
    fn paste_values_is_greyed_for_another_kind_than_the_clip() {
        let mut s = fluidcraft_api::Session::default();
        let clip = fluidcraft_api::execute(&mut s, "clipboard.copy", json!({"paths": ["reports/Drag force"]})).unwrap().json["clip"].as_str().unwrap().to_string();
        remember_clip(Some(clip));
        let report = actions(&s.case, &NodeId::obj(Kind::Report, "Lift force"), State::default());
        let inlet = actions(&s.case, &NodeId::Setup(crate::setuptree::SetupNode::Boundary("Tunnel".into(), "Inlet".into())), State::default());
        remember_clip(None);
        let (r, b) = (find(&report, Role::PasteValues).unwrap(), find(&inlet, Role::PasteValues).unwrap());
        assert!(r.enabled && r.why_not.is_none());
        assert!(!b.enabled && b.why_not.as_deref().is_some_and(|w| w.contains("report") && w.contains("boundary")), "{:?}", b.why_not);
        assert!(matches!(commands(None, r).as_slice(), [Command::PasteValues]));
    }

    /// Show in scene: New scene adds a field scene of its own, a field scene's name a displayer
    /// there; Studio then opens the scene.
    #[test]
    fn show_in_scene_adds_a_scene_or_a_displayer_and_opens_it() {
        let mut case = Case::default();
        case.scenes.add(fluidcraft::case::Scene::new("Flow", fluidcraft::case::SceneKind::Field(Default::default())));
        let wall = NodeId::Setup(crate::setuptree::SetupNode::Boundary("Tunnel".into(), "Part surface".into()));
        let list = actions(&case, &wall, State::default());
        let show = list.iter().find(|a| a.label == "Show in scene").expect("Show in scene");
        let labels: Vec<&str> = show.items.iter().map(|i| i.label.as_str()).collect();
        assert_eq!(labels, ["New scene", "Flow"], "the velocity-plane scenes take no displayers");
        assert!(matches!(commands(Some(&wall), &show.items[0]).as_slice(), [Command::ShowInScene(id, p)] if id == "scene.add" && p["scene"]["name"] == "Part surface"));
        assert!(matches!(commands(Some(&wall), &show.items[1]).as_slice(), [Command::ShowInScene(id, p)] if id == "scene.add_displayer" && p["scene"] == "Flow"));
    }
}
