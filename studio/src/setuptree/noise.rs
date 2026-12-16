// SPDX-License-Identifier: AGPL-3.0-or-later
//! The Far-field noise folder of the simulation tree, in the wind tunnel's tree and the setup tree
//! alike: how the noise is computed (FW-H or Curle), its source surfaces and its receivers. In
//! STAR-CCM+ these are the "Ffowcs Williams-Hawkings" model with its surfaces and "Receivers";
//! in Fluent "Acoustics" with its "Sources" and "Receivers". Every change is a command of the
//! command layer (`acoustics.*`), so it can be undone and an agent can make the same change.

use super::{exec, folder, node, Cx, SetupNode};
use crate::nodeactions::Slot;
use crate::tree::{Command, NodeId, TreeState};
use eframe::egui;
use fluidcraft::case::Case;
use fluidcraft_case::acoustics::{AcousticMethod, ReceiverShape, SourceShape};
use fluidcraft_case::setup::Setup;
use serde_json::json;

/// Its folder in the tree: the nodes it shows ([`super::outline`]).
const FOLDER: &str = "Far-field noise";

/// The far-field noise nodes in tree order, with their folder.
pub fn outline(s: &Setup) -> Vec<(SetupNode, &'static str)> {
    let Some(a) = &s.acoustics else { return vec![] };
    let mut v = vec![(SetupNode::Acoustics, FOLDER)];
    v.extend(a.sources.iter().map(|x| (SetupNode::AcousticSource(x.name.clone()), FOLDER)));
    v.extend(a.receivers.iter().map(|x| (SetupNode::Receiver(x.name.clone()), FOLDER)));
    v
}

/// Removing a source surface or a receiver (`acoustics.source` / `acoustics.receiver` with
/// none); None for other nodes.
#[cfg(test)]
pub fn delete_command(s: &Setup, n: &SetupNode) -> Option<Command> {
    if !n.exists(s) {
        return None;
    }
    match n {
        SetupNode::AcousticSource(x) => Some(Command::Exec("acoustics.source".into(), json!({"name": x, "source": null}))),
        SetupNode::Receiver(x) => Some(Command::Exec("acoustics.receiver".into(), json!({"name": x, "receiver": null}))),
        _ => None,
    }
}

/// What a source surface is, in a few words.
pub fn source_text(shape: &SourceShape) -> &'static str {
    match shape {
        SourceShape::Walls { .. } => "walls",
        SourceShape::Sphere { .. } => "permeable sphere",
        SourceShape::Cylinder { .. } => "permeable cylinder",
        SourceShape::Box { .. } => "permeable box",
    }
}

/// What a receiver is, in a few words: "arc of 36".
pub fn receiver_text(shape: &ReceiverShape) -> String {
    let n = shape.points().len();
    match shape {
        ReceiverShape::Point { .. } => "one microphone".into(),
        ReceiverShape::Line { .. } => format!("line of {n}"),
        ReceiverShape::Arc { .. } => format!("arc of {n}"),
        ReceiverShape::Sphere { .. } => format!("sphere of {n}"),
    }
}

/// What the noise menus draw themselves: the set-ups to switch it on with, placed round the part,
/// and the source surfaces and receivers to add (`acoustics.around_part`).
fn menus(ui: &mut egui::Ui, slot: Slot, out: &mut Vec<Command>) {
    match slot {
        Slot::Menu(a) if a.label == "New source surface" => {
            exec(ui, "The part's walls", "acoustics.around_part", json!({"source": "walls"}), out);
            exec(ui, "Permeable cylinder round the part and its wake", "acoustics.around_part", json!({"source": "permeable"}), out);
        }
        Slot::Menu(a) if a.label == "New receiver" => {
            exec(ui, "Directivity arc (36 microphones)", "acoustics.around_part", json!({"receiver": "arc"}), out);
            exec(ui, "Sphere of microphones (100)", "acoustics.around_part", json!({"receiver": "sphere"}), out);
            exec(ui, "One microphone above the part", "acoustics.around_part", json!({"receiver": "point"}), out);
        }
        Slot::Menu(_) => {
            let around = |source: &str, method: &str| json!({"source": source, "receiver": "arc", "method": method});
            exec(ui, "FW-H on the part's walls", "acoustics.around_part", around("walls", "fwh"), out);
            exec(ui, "FW-H on a permeable surface round the part and its wake", "acoustics.around_part", around("permeable", "fwh"), out);
            exec(ui, "Curle: the part's force, for a part much smaller than the wavelength", "acoustics.around_part", around("walls", "curle"), out);
        }
        Slot::Extra => {}
    }
}

/// The choices of the New entry of the off folder, for the "Add to the set-up" menu.
pub(crate) fn menus_for_add() -> impl FnMut(&mut egui::Ui, Slot, &mut Vec<Command>) {
    menus
}

/// The menu of far-field noise once it is on: [`menus`], and its far field and spectra.
fn on_menu(ui: &mut egui::Ui, slot: Slot, out: &mut Vec<Command>) {
    match slot {
        // the far field is computed in the background from its panel, also while the run goes on
        Slot::Extra => crate::tree::item(ui, "Far field and spectra…", Command::Select(NodeId::Setup(SetupNode::Acoustics)), out),
        slot => menus(ui, slot, out),
    }
}

/// The Far-field noise folder.
pub(crate) fn folder_ui(ui: &mut egui::Ui, case: &Case, st: &mut TreeState, out: &mut Vec<Command>) {
    let a = case.setup.acoustics.as_ref();
    // off: not in the tree; "Add to the set-up" switches it on
    if a.is_none() {
        return;
    }
    let cx = &mut Cx { case, st, out };
    folder(
        ui,
        cx,
        "acoustics",
        &["acoustics"],
        FOLDER,
        |ui, cx| {
            let Some(a) = a else { return };
            let method = match a.method {
                AcousticMethod::Fwh => "FW-H",
                AcousticMethod::Curle => "Curle",
            };
            let text = match a.max_frequency {
                Some(f) => format!("{method}, up to {f} Hz"),
                None => method.to_string(),
            };
            node(ui, cx, SetupNode::Acoustics, text, "Far-field noise", on_menu);
            let sources: Vec<(String, &'static str)> = a.sources.iter().map(|x| (x.name.clone(), source_text(&x.shape))).collect();
            let paths: Vec<String> = sources.iter().map(|(n, _)| SetupNode::AcousticSource(n.clone()).path()).collect();
            let paths: Vec<&str> = paths.iter().map(String::as_str).collect();
            folder(
                ui,
                cx,
                "acoustics/sources",
                &paths,
                "Source surfaces",
                |ui, cx| {
                    for (name, what) in &sources {
                        node(ui, cx, SetupNode::AcousticSource(name.clone()), format!("{name}  ({what})"), "Source surface", menus);
                    }
                    if sources.is_empty() {
                        ui.weak("  (none: right-click to add the part's walls)");
                    }
                },
                menus,
            );
            let receivers: Vec<(String, String)> = a.receivers.iter().map(|x| (x.name.clone(), receiver_text(&x.shape))).collect();
            let paths: Vec<String> = receivers.iter().map(|(n, _)| SetupNode::Receiver(n.clone()).path()).collect();
            let paths: Vec<&str> = paths.iter().map(String::as_str).collect();
            folder(
                ui,
                cx,
                "acoustics/receivers",
                &paths,
                "Receivers",
                |ui, cx| {
                    for (name, what) in &receivers {
                        node(ui, cx, SetupNode::Receiver(name.clone()), format!("{name}  ({what})"), "Receiver", menus);
                    }
                    if receivers.is_empty() {
                        ui.weak("  (none: right-click to add microphones)");
                    }
                },
                menus,
            );
        },
        move |ui, slot, out| if a.is_some() { on_menu(ui, slot, out) } else { menus(ui, slot, out) },
    );
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::tree::NodeId;
    use fluidcraft_api::{execute, Session};

    /// Far-field noise shows in the wind tunnel's tree too: its nodes exist there, issues find
    /// them by path, and a source or receiver is deleted by its command.
    #[test]
    fn far_field_noise_is_in_the_wind_tunnel_tree() {
        let mut s = Session::default();
        assert!(!super::super::is_setup_case(&s.case), "the default case is the wind tunnel");
        assert!(outline(&s.case.setup).is_empty());
        execute(&mut s, "acoustics.source", json!({"name": "Walls", "source": {"type": "walls", "surfaces": ["Part/*"]}})).unwrap();
        execute(&mut s, "acoustics.receiver", json!({"name": "Mic", "receiver": {"type": "point", "position": [0.0, 0.0, 10.0]}})).unwrap();
        assert!(!super::super::is_setup_case(&s.case), "far-field noise keeps the wind tunnel");
        let c = &s.case;
        for (n, folder) in outline(&c.setup) {
            assert_eq!(folder, FOLDER);
            assert!(NodeId::Setup(n.clone()).exists(c), "{}", n.path());
            assert_eq!(super::super::node_of(c, &n.path()), Some(NodeId::Setup(n.clone())), "{}", n.path());
        }
        assert_eq!(super::super::node_of(c, "acoustics/sources/Gone"), Some(NodeId::Setup(SetupNode::Acoustics)), "the nearest node above");
        assert_eq!(SetupNode::from_path(&c.setup, "acoustics/receivers/Mic"), Some(SetupNode::Receiver("Mic".into())));
        assert_eq!(
            (source_text(&c.setup.acoustics.as_ref().unwrap().sources[0].shape), receiver_text(&c.setup.acoustics.as_ref().unwrap().receivers[0].shape)),
            ("walls", "one microphone".to_string())
        );
        for n in [SetupNode::AcousticSource("Walls".into()), SetupNode::Receiver("Mic".into())] {
            let Some(Command::Exec(id, p)) = super::super::delete_command(&s.case.setup, &n) else { panic!("{}", n.path()) };
            execute(&mut s, &id, p).unwrap();
            assert!(!n.exists(&s.case.setup), "{}", n.path());
        }
        assert!(super::super::delete_command(&s.case.setup, &SetupNode::Acoustics).is_none());
    }
}
