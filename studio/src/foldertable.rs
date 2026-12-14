// SPDX-License-Identifier: AGPL-3.0-or-later
//! A folder's objects in one table, as a tab of the work area ([`fluidcraft_api::foldertable`]):
//! the boundaries of a region, the reports, the stopping criteria or the meshes, a row per object
//! and a column per main setting. A folder's Show as table opens it (a double-click on the
//! Boundaries, Stopping criteria or Meshes folder too). Numbers are typed as in the properties
//! panel, with their units; a column copied from a spreadsheet is pasted with Ctrl+V into the
//! cell it starts at, the rows below taking the rest, as one undo step. A click on a column's
//! title sorts by it (again: the other way), a double-click on a name selects the object, and
//! Copy as CSV puts the table on the clipboard for a spreadsheet.

use crate::quantity::{Num, Typed};
use crate::tree::NodeId;
use eframe::egui;
use fluidcraft_api::Session;
use fluidcraft_case::units::Dim;
use serde_json::{json, Value};

/// What the table asks for.
#[derive(Debug, PartialEq)]
pub enum Act {
    /// Select this node (a double-click on its name).
    Select(NodeId),
    /// Run these commands as one step, with these words.
    Run(Vec<Value>, String),
    /// Say this in the status bar.
    Note(String),
}

/// How the table is shown: the column it is sorted by (0: the names) and the other way round,
/// and the cell a pasted column starts at (row path, column).
#[derive(Clone, Debug, Default)]
struct View {
    sort: Option<(usize, bool)>,
    at: Option<(String, usize)>,
}

/// The value a cell sorts by: its number, else its text.
fn order(a: &Value, b: &Value) -> std::cmp::Ordering {
    match (a["value"].as_f64(), b["value"].as_f64()) {
        (Some(x), Some(y)) => x.total_cmp(&y),
        _ => a["text"].as_str().unwrap_or_default().to_lowercase().cmp(&b["text"].as_str().unwrap_or_default().to_lowercase()),
    }
}

/// The rows of `t` in the order of `sort`.
fn sorted(t: &Value, sort: Option<(usize, bool)>) -> Vec<Value> {
    let mut rows: Vec<Value> = t["rows"].as_array().cloned().unwrap_or_default();
    if let Some((col, back)) = sort {
        rows.sort_by(|a, b| {
            let o = if col == 0 { order(&json!({"text": a["name"]}), &json!({"text": b["name"]})) } else { order(&a["cells"][col - 1], &b["cells"][col - 1]) };
            if back {
                o.reverse()
            } else {
                o
            }
        });
    }
    rows
}

/// A value typed or pasted for a cell like `cell`: a switch for a switch, else a number in the
/// cell's unit (or with a unit of its own).
fn read(cell: &Value, text: &str) -> Result<Value, String> {
    let t = text.trim();
    if cell["value"].is_boolean() {
        return match t.to_lowercase().as_str() {
            "on" | "true" | "yes" | "1" => Ok(json!(true)),
            "off" | "false" | "no" | "0" => Ok(json!(false)),
            _ => Err(format!("\"{t}\" is not on or off")),
        };
    }
    let unit = cell["unit"].as_str().unwrap_or_default();
    let dim = crate::quantity::kind_of(unit, Dim::NONE);
    // a plain number is in the cell's unit, which is the SI one
    if let Ok(x) = t.replace(',', ".").parse::<f64>() {
        return Ok(json!(x));
    }
    fluidcraft_case::units::Quantity::parse_as(t, dim).map(|v| json!(v)).map_err(|_| format!("\"{t}\" is not a number"))
}

/// The commands that paste `text` (a value per line, the first value of each line when it has
/// several, tab-separated) into column `col` from row `from` down, as the rows are shown.
fn paste(case: &fluidcraft::case::Case, rows: &[Value], from: &str, col: usize, text: &str) -> Result<(Vec<Value>, usize), String> {
    let start = rows.iter().position(|r| r["path"] == from).ok_or("the row is gone")?;
    let values: Vec<&str> = text.lines().map(|l| l.split('\t').next().unwrap_or_default()).filter(|l| !l.trim().is_empty()).collect();
    let mut steps = vec![];
    for (i, v) in values.iter().enumerate() {
        let Some(row) = rows.get(start + i) else { break };
        let cell = &row["cells"][col - 1];
        let name = row["name"].as_str().unwrap_or_default();
        let Some(edit) = cell["edit"].as_str() else { return Err(format!("\"{name}\" has no such setting to paste into")) };
        let value = read(cell, v).map_err(|e| format!("\"{name}\": {e}"))?;
        steps.extend(fluidcraft_api::foldertable::set(case, row["path"].as_str().unwrap_or_default(), edit, &value).map_err(|e| format!("\"{name}\": {e}"))?);
    }
    Ok((steps, values.len().min(rows.len() - start)))
}

/// The table of folder `folder` (a tab of the work area); what it asks for, if anything.
/// `running`: a run is going, so only stopping criteria can change.
pub fn show(ui: &mut egui::Ui, s: &Session, folder: &str, selected: &NodeId, running: bool) -> Option<Act> {
    let t = match fluidcraft_api::foldertable::table(s, folder) {
        Ok(t) => t,
        Err(e) => {
            ui.centered_and_justified(|ui| ui.weak(e));
            return None;
        }
    };
    let id = egui::Id::unique(("folder table", folder));
    let mut view: View = ui.data(|d| d.get_temp(id)).unwrap_or_default();
    let mut act = None;
    let columns: Vec<String> = t["columns"].as_array().into_iter().flatten().map(|c| c["title"].as_str().unwrap_or_default().to_string()).collect();
    let rows = sorted(&t, view.sort);
    let can_change = !running || folder == "stopping";
    ui.horizontal(|ui| {
        if ui.button("Copy as CSV").on_hover_text("The table as comma-separated values, for a spreadsheet").clicked() {
            ui.ctx().copy_text(fluidcraft_api::foldertable::csv(&t));
            act = Some(Act::Note(format!("copied the table of {} row{}", rows.len(), if rows.len() == 1 { "" } else { "s" })));
        }
        ui.separator();
        ui.weak(if can_change {
            "Click a title to sort. Type a number in its cell, or paste a column from a spreadsheet (Ctrl+V) into the cell it starts at. Double-click a name to select it."
        } else {
            "Stop the run to change the set-up; the table shows it as it is."
        });
    });
    ui.separator();
    if rows.is_empty() {
        ui.centered_and_justified(|ui| ui.weak("The folder is empty."));
        return act;
    }
    // a column pasted (several lines) goes into the cell picked last and the rows below it
    let pasted = ui.input_mut(|i| {
        let at = i.events.iter().position(|e| matches!(e, egui::Event::Paste(p) if p.trim_end().contains(['\n', '\t'])))?;
        match i.events.remove(at) {
            egui::Event::Paste(p) => Some(p),
            _ => None,
        }
    });
    if let (Some(text), true) = (pasted, can_change) {
        act = Some(match &view.at {
            Some((row, col)) => match paste(&s.case, &rows, row, *col, &text) {
                Ok((steps, _)) if steps.is_empty() => Act::Note("They have those values already".into()),
                Ok((steps, n)) => Act::Run(steps, format!("paste {n} values into {}", columns[col - 1].to_lowercase())),
                Err(e) => Act::Note(format!("nothing pasted: {e}")),
            },
            None => Act::Note("Click the cell the column starts at, then paste".into()),
        });
    }
    egui::ScrollArea::both().auto_shrink([false, false]).show(ui, |ui| {
        egui::Grid::new(("folder table grid", folder)).striped(true).num_columns(columns.len() + 1).spacing([18.0, 4.0]).show(ui, |ui| {
            for (i, title) in std::iter::once("Name").chain(columns.iter().map(String::as_str)).enumerate() {
                let mark = match view.sort {
                    Some((c, false)) if c == i => " \u{2191}",
                    Some((c, true)) if c == i => " \u{2193}",
                    _ => "",
                };
                let r = ui.add(egui::Button::new(egui::RichText::new(format!("{title}{mark}")).strong()).frame(false)).on_hover_text("Sort by this column; click again for the other way");
                if r.clicked() {
                    view.sort = match view.sort {
                        Some((c, back)) if c == i => Some((i, !back)),
                        _ => Some((i, false)),
                    };
                }
            }
            ui.end_row();
            for row in &rows {
                let path = row["path"].as_str().unwrap_or_default().to_string();
                let node = crate::setuptree::node_of(&s.case, &path);
                let name = row["name"].as_str().unwrap_or_default();
                let r = ui.selectable_label(node.as_ref() == Some(selected), name).on_hover_text("Double-click to select it");
                if r.double_clicked() {
                    if let Some(n) = node.clone() {
                        act = Some(Act::Select(n));
                    }
                }
                for (c, cell) in row["cells"].as_array().into_iter().flatten().enumerate() {
                    let col = c + 1;
                    let text = cell["text"].as_str().unwrap_or_default();
                    let Some(edit) = cell["edit"].as_str().filter(|_| can_change) else {
                        ui.label(text);
                        continue;
                    };
                    let typed = if let Some(on) = cell["value"].as_bool() {
                        let mut v = on;
                        let r = ui.checkbox(&mut v, "");
                        if r.clicked() {
                            view.at = Some((path.clone(), col));
                        }
                        (v != on).then(|| json!(v))
                    } else {
                        let unit = cell["unit"].as_str().unwrap_or_default();
                        let x = cell["value"].as_f64();
                        let o = Num::new(id.with((&path, col)), x, unit, Dim::NONE).width(80.0).show(ui);
                        if o.editing {
                            view.at = Some((path.clone(), col));
                        }
                        match o.typed {
                            Some(Typed::Value(v)) => Some(json!(v)),
                            _ => None,
                        }
                    };
                    if let Some(v) = typed {
                        let what = format!("set {} of \"{name}\" to {}", columns[c].to_lowercase(), v);
                        act = Some(match fluidcraft_api::foldertable::set(&s.case, &path, edit, &v) {
                            Ok(steps) if steps.is_empty() => continue,
                            Ok(steps) => Act::Run(steps, what),
                            Err(e) => Act::Note(format!("\"{name}\": {e}")),
                        });
                    }
                }
                ui.end_row();
            }
        });
    });
    ui.data_mut(|d| d.insert_temp(id, view));
    act
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_column_pasted_sets_the_rows_from_the_cell_down_as_one_step() {
        let mut s = Session::default();
        for (n, steps) in [("A", 100), ("B", 200), ("C", 300)] {
            fluidcraft_api::execute(&mut s, "stopping.add", json!({"criterion": {"name": n, "type": "steps", "steps": steps}})).unwrap();
        }
        let t = fluidcraft_api::foldertable::table(&s, "stopping").unwrap();
        let rows = sorted(&t, None);
        let col = t["columns"].as_array().unwrap().iter().position(|c| c["title"] == "Limit").unwrap() + 1;
        let (steps, n) = paste(&s.case, &rows, "stopping/B", col, "250\n350\n").unwrap();
        assert_eq!(n, 2);
        fluidcraft_api::execute(&mut s, "case.batch", json!({"commands": steps, "label": "paste"})).unwrap();
        let limit = |s: &Session, n: &str| serde_json::to_value(s.case.stopping.by_name(n).unwrap()).unwrap()["steps"].clone();
        assert_eq!((limit(&s, "A"), limit(&s, "B"), limit(&s, "C")), (json!(100), json!(250), json!(350)));
        // a word where a number goes: nothing is pasted, and the row says why
        let e = paste(&s.case, &rows, "stopping/B", col, "250\nlots\n").unwrap_err();
        assert!(e.contains("\"C\"") && e.contains("not a number"), "{e}");
        // sorted by the limit, the other way: the largest first
        let back = sorted(&fluidcraft_api::foldertable::table(&s, "stopping").unwrap(), Some((col, true)));
        assert_eq!(back[0]["name"], "C");
    }

    #[test]
    fn switches_and_numbers_are_read_with_their_units() {
        assert_eq!(read(&json!({"value": true}), "off"), Ok(json!(false)));
        assert_eq!(read(&json!({"value": 1.0, "unit": "m/s"}), "36 km/h"), Ok(json!(10.0)));
        assert_eq!(read(&json!({"value": 1.0, "unit": "m/s"}), "12"), Ok(json!(12.0)));
        assert!(read(&json!({"value": 1.0, "unit": "steps"}), "many").is_err());
    }
}
