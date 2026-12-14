// SPDX-License-Identifier: AGPL-3.0-or-later
//! Groups in the tree's folders: a sub-folder per group, drawn before the objects that are in no
//! group, and the properties of a group folder. What a group's menu offers comes from the
//! node-actions list like every other node's ([`fluidcraft_api::groups`] says what a group is).

use crate::tree::{state, Command, NodeId, TreeState};
use eframe::egui::{self, RichText};
use fluidcraft::case::Case;
use fluidcraft_api::groups;

/// Draw the objects of tree folder `folder` (`entries`: name and group, in the folder's order):
/// a sub-folder for each group, then the objects in none. `node` is the tree node of an object
/// by name; `draw` draws one object. A group shows while the filter keeps one of its objects.
pub fn grouped(
    ui: &mut egui::Ui,
    case: &Case,
    st: &mut TreeState,
    out: &mut Vec<Command>,
    folder: &str,
    entries: &[(String, Option<String>)],
    node: &dyn Fn(&str) -> NodeId,
    draw: &mut dyn FnMut(&mut egui::Ui, &mut TreeState, &mut Vec<Command>, &str),
) {
    let mut names: Vec<&str> = vec![];
    for g in entries.iter().filter_map(|(_, g)| g.as_deref()) {
        if !names.contains(&g) {
            names.push(g);
        }
    }
    for g in names {
        let members: Vec<&str> = entries.iter().filter(|(_, x)| x.as_deref() == Some(g)).map(|(n, _)| n.as_str()).collect();
        if st.filtering() && !members.iter().any(|m| st.shows(&node(m))) {
            continue;
        }
        let path = groups::path(folder, g);
        let r = st
            .header(egui::CollapsingHeader::new(RichText::new(g).strong()).default_open(true), &path)
            .show(ui, |ui| {
                for m in &members {
                    draw(ui, st, out, m);
                }
            });
        st.header_drawn(&path, r.header_response.id);
        let stt = state(st);
        let hover = format!("Group \"{g}\": {} in this folder. It only organises the tree.", if members.len() == 1 { "1 object".to_string() } else { format!("{} objects", members.len()) });
        r.header_response.on_hover_text(hover).context_menu(|ui| crate::nodeactions::folder_menu(ui, case, &path, stt, out, &mut crate::nodeactions::none));
    }
    for (n, _) in entries.iter().filter(|(_, g)| g.is_none()) {
        draw(ui, st, out, n);
    }
}

/// The properties of a group folder: what it holds, with a click to select each.
pub fn props(ui: &mut egui::Ui, case: &Case, folder: &str, group: &str) -> Option<NodeId> {
    ui.label("A group: a sub-folder of its folder. It only organises the tree; names, paths and runs are as they were. Right-click it to rename it or take everything out of it.");
    ui.add_space(4.0);
    let mut picked = None;
    for n in groups::members(case, folder, group) {
        let node = match (groups::kind_of(folder), groups::region_of(folder)) {
            (Some(k), _) => NodeId::obj(k, &n),
            (None, Some(r)) => NodeId::Setup(crate::setuptree::SetupNode::Boundary(r.to_string(), n.clone())),
            _ => continue,
        };
        if ui.link(&n).clicked() {
            picked = Some(node);
        }
    }
    picked
}
