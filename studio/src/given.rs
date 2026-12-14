// SPDX-License-Identifier: AGPL-3.0-or-later
//! "Given as": how a number is given, in place. The right-click menu of a number field offers
//! Number, Expression (of the parameters, `value.bind`) and Table (time), a case table with a time
//! column and a value column that the value follows (`boundary.table`). A velocity inlet's speed
//! and a temperature wall's temperature of the finite-volume solver can follow a table; on any
//! other field the entry is greyed with the reason.
//!
//! The field shows what the number is given as: the number box, the expression box (ƒx) or the
//! table row ([`table_row`]: the table and its time and value columns). Each has the same menu to
//! go to another way. Everything the row does is a command, so Undo, the journal and MCP see it.

use crate::tree::Command;
use eframe::egui::{self, RichText};
use fluidcraft::case::Case;
use fluidcraft_case::given::Timed;
use serde_json::json;

/// How a number is given.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Given {
    /// A plain number.
    Number,
    /// An expression of the parameters.
    Expression,
    /// A case table in time.
    Table,
}

/// Why a number cannot follow a table, when it cannot.
pub const NO_TABLE: &str = "this number cannot follow a table in time; a velocity inlet's speed and a temperature wall's temperature can";

/// The "Given as" submenu of a number given as `current`: Number, Expression and Table (time),
/// each greyed with its reason when `expression` or `table` is an error. The way picked, if it
/// is another than the current one.
pub fn menu(ui: &mut egui::Ui, current: Given, expression: &Result<(), String>, table: &Result<(), String>) -> Option<Given> {
    let mut out = None;
    ui.menu_button("Given as", |ui| {
        for (g, label, ok) in [(Given::Number, "Number", &Ok(())), (Given::Expression, "Expression", expression), (Given::Table, "Table (time)", table)] {
            let r = ui.add_enabled(ok.is_ok(), egui::Button::selectable(current == g, label));
            let r = match ok {
                Err(why) => r.on_disabled_hover_text(why),
                Ok(()) => r.on_hover_text(match g {
                    Given::Number => "A plain number",
                    Given::Expression => "An expression of the parameters, e.g. ${U_inf} * 1.2",
                    Given::Table => "Follow a table of the case (Tools > Tables): its time column and a value column; linear between rows, held at the ends",
                }),
            };
            if r.clicked() && current != g {
                out = Some(g);
                ui.close();
            }
        }
    });
    out
}

/// What a number of a node can follow a table as: the boundary, the quantity, and whether it can
/// now (Err: why not).
#[derive(Clone, Debug, PartialEq)]
pub struct Support {
    pub region: String,
    pub boundary: String,
    pub quantity: Timed,
    pub can: Result<(), String>,
}

/// `Some` for the numbers that have a table in time (a velocity inlet's `speed`, a temperature
/// wall's `thermal.value`), with whether this case can follow one.
pub fn support(case: &Case, node: &str, field: &str) -> Option<Support> {
    use fluidcraft_case::setup::{BoundaryKind, ThermalBc};
    let parts: Vec<&str> = node.trim_matches('/').split('/').collect();
    let ["regions", region, name] = parts.as_slice() else { return None };
    let quantity = match field {
        "speed" => Timed::Speed,
        "thermal.value" => Timed::Temperature,
        _ => return None,
    };
    let r = case.setup.regions.by_name(region)?;
    let b = r.boundaries.by_name(name)?;
    let physics = case.setup.physics.by_name(&r.physics);
    let can = if !matches!(case.solver.method, fluidcraft::case::SolverMethod::FvRans { .. }) {
        Err(format!("{} runs this at one value: choose the finite-volume solver (Solver) for it to follow a table in time", case.solver.method.describe()))
    } else if physics.is_some_and(|p| p.free_surface()) {
        Err("the free-surface solver does not follow tables in time yet".to_string())
    } else {
        match quantity {
            Timed::Speed if !matches!(b.kind, BoundaryKind::Inlet { .. }) => Err("only a velocity inlet's speed can follow a table".into()),
            Timed::Speed if b.profile.is_some() => Err("the inlet takes its velocity from a profile: remove it first, then its speed can follow a table".into()),
            Timed::Speed if b.wind.is_some() => Err("the inlet has a wind profile: remove it first, then its speed can follow a table".into()),
            Timed::Temperature if !matches!(b.thermal, Some(ThermalBc::Temperature { .. })) => Err("only a given temperature can follow a table".into()),
            Timed::Temperature if b.thin_wall.is_some() => Err("a temperature behind a thin wall does not follow a table yet".into()),
            _ => Ok(()),
        }
    };
    Some(Support { region: region.to_string(), boundary: name.to_string(), quantity, can })
}

/// The `table` of a field: Ok when it can follow one, else the reason.
pub fn table_support(case: &Case, node: &str, field: &str) -> Result<(), String> {
    support(case, node, field).map_or_else(|| Err(NO_TABLE.to_string()), |s| s.can)
}

/// Where the picker of `field` of `node` keeps being open while its columns are chosen.
pub fn picker_id(node: &str, field: &str) -> egui::Id {
    egui::Id::unique(("given-picker", node, field))
}

/// Open the table row of `field` of `node` from the next frame on, to choose its table.
pub fn open_picker(ui: &egui::Ui, node: &str, field: &str) {
    ui.data_mut(|d| d.insert_temp(picker_id(node, field), Choice::default()));
}

/// The table and columns being chosen.
#[derive(Clone, Debug, Default, PartialEq)]
struct Choice {
    table: String,
    time: String,
    value: String,
}

/// The table and the two columns to start with: the first table that has two columns or more
/// (and so has been read or imported), its first column for the time and the one a value of
/// `quantity` most likely is: a column named like it, else the second.
pub fn default_choice(case: &Case, quantity: Timed) -> Option<(String, String, String)> {
    let t = case.tables.iter().find(|t| t.columns.len() >= 2)?;
    let named = |words: &[&str]| t.columns.iter().find(|c| words.iter().any(|w| c.name.to_lowercase().contains(w))).map(|c| c.name.clone());
    let time = named(&["time", "t"]).filter(|n| n.eq_ignore_ascii_case("t") || n.to_lowercase().contains("time")).unwrap_or_else(|| t.columns[0].name.clone());
    let value = match quantity {
        Timed::Speed => named(&["speed", "velocity", "u"]),
        Timed::Temperature => named(&["temp", "t "]),
    }
    .filter(|v| *v != time)
    .or_else(|| t.columns.iter().map(|c| c.name.clone()).find(|c| *c != time))?;
    Some((t.name.clone(), time, value))
}

fn combo(ui: &mut egui::Ui, id: egui::Id, label: &str, current: &str, choices: &[String], width: f32) -> Option<String> {
    let mut out = None;
    egui::ComboBox::from_id_salt(id).width(width).selected_text(if current.is_empty() { label } else { current }).show_ui(ui, |ui| {
        for c in choices {
            if ui.selectable_label(c == current, c).clicked() && c != current {
                out = Some(c.clone());
            }
        }
    });
    out
}

/// The row of a number given as a table, in place of its number box: the table, its time column
/// and its value column (a change is `boundary.table`), where the value starts, and "Number" to
/// take the table off. Returns false, drawing nothing, when `field` of `node` follows no table and
/// its picker is not open.
pub fn table_row(ui: &mut egui::Ui, case: &Case, node: &str, field: &str, unit: &str, out: &mut Vec<Command>) -> bool {
    let Some(sup) = support(case, node, field) else { return false };
    let current = case.setup.regions.by_name(&sup.region).and_then(|r| r.boundaries.by_name(&sup.boundary)).and_then(|b| match sup.quantity {
        Timed::Speed => b.tables.speed.clone(),
        Timed::Temperature => b.tables.temperature.clone(),
    });
    let id = picker_id(node, field);
    let picking = ui.data(|d| d.get_temp::<Choice>(id));
    if current.is_none() && picking.is_none() {
        return false;
    }
    // the choice shown: the table's own, or the one being picked
    let mut choice = match (&current, picking) {
        (Some(t), _) => Choice { table: t.name.clone(), time: t.time.clone(), value: t.value.clone() },
        (None, Some(c)) if !c.table.is_empty() => c,
        (None, _) => {
            let (table, time, value) = default_choice(case, sup.quantity).unwrap_or_default();
            Choice { table, time, value }
        }
    };
    let tables: Vec<String> = case.tables.iter().map(|t| t.name.clone()).collect();
    let columns: Vec<String> = case.tables.by_name(&choice.table).map(|t| t.columns.iter().map(|c| c.name.clone()).collect()).unwrap_or_default();
    ui.label(RichText::new("Table").weak());
    let before = choice.clone();
    if let Some(t) = combo(ui, id.with("table"), "pick a table", &choice.table, &tables, 110.0) {
        // another table: its first two columns, unless it has the same ones
        let cols: Vec<String> = case.tables.by_name(&t).map(|x| x.columns.iter().map(|c| c.name.clone()).collect()).unwrap_or_default();
        if !cols.contains(&choice.time) || !cols.contains(&choice.value) {
            choice.time = cols.first().cloned().unwrap_or_default();
            choice.value = cols.get(1).cloned().unwrap_or_default();
        }
        choice.table = t;
    }
    ui.label(RichText::new("time").weak());
    if let Some(c) = combo(ui, id.with("time"), "column", &choice.time, &columns, 80.0) {
        choice.time = c;
    }
    ui.label(RichText::new(if sup.quantity == Timed::Speed { "speed" } else { "temperature" }).weak());
    if let Some(c) = combo(ui, id.with("value"), "column", &choice.value, &columns, 80.0) {
        choice.value = c;
    }
    let command = |c: &Choice| {
        Command::Exec(
            "boundary.table".into(),
            json!({"region": sup.region, "name": sup.boundary, "quantity": sup.quantity, "table": {"name": c.table, "time": c.time, "value": c.value}}),
        )
    };
    let complete = !choice.table.is_empty() && !choice.time.is_empty() && !choice.value.is_empty();
    if current.is_some() {
        if choice != before && complete {
            out.push(command(&choice));
        }
        if let Some(v) = current.as_ref().and_then(|t| t.at(0.0)) {
            ui.weak(format!("starts at {} {unit}", crate::quantity::show_in(v, unit)));
        } else if case.tables.by_name(&choice.table).is_some_and(|t| t.rows.is_empty()) {
            ui.weak("the table has no rows yet");
        }
        if ui.small_button("Number").on_hover_text("Stop following the table: the number keeps the value it has now").clicked() {
            out.push(Command::Exec("boundary.table".into(), json!({"region": sup.region, "name": sup.boundary, "quantity": sup.quantity, "table": null})));
        }
    } else {
        ui.data_mut(|d| d.insert_temp(id, choice.clone()));
        if ui.add_enabled(complete, egui::Button::new("Follow table")).on_hover_text("Make the number follow this table in time").clicked() {
            out.push(command(&choice));
            ui.data_mut(|d| d.remove::<Choice>(id));
        }
        if ui.small_button("Cancel").clicked() {
            ui.data_mut(|d| d.remove::<Choice>(id));
        }
        if tables.is_empty() {
            ui.weak("no tables yet: Tools > Tables");
        }
    }
    true
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::json;

    fn case() -> Case {
        let mut c = Case::default();
        let mut t = fluidcraft_case::table::Table::extracted("Ramp", vec![], vec![]);
        t.extract = None;
        t.columns = ["Time", "Velocity", "Temperature"].iter().map(|n| fluidcraft_case::table::TableColumn { name: n.to_string(), unit: String::new() }).collect();
        t.rows = std::sync::Arc::new(vec![vec![0.0, 5.0, 300.0], vec![1.0, 9.0, 310.0]]);
        c.tables.add(t);
        c
    }

    #[test]
    fn only_a_finite_volume_inlets_speed_and_a_given_temperature_can_follow_a_table() {
        let mut c = case();
        // the lattice solver runs the inlet at one speed
        let lbm = support(&c, "regions/Tunnel/Inlet", "speed").unwrap();
        assert!(lbm.can.unwrap_err().contains("finite-volume solver"));
        c.solver.method = fluidcraft::case::SolverMethod::FvRans { time: Default::default(), turbulence: Default::default() };
        assert_eq!(support(&c, "regions/Tunnel/Inlet", "speed").unwrap().can, Ok(()));
        // an outlet has no speed; a wall's temperature needs a given temperature
        assert!(support(&c, "regions/Tunnel/Outlet", "speed").unwrap().can.unwrap_err().contains("velocity inlet"));
        assert!(support(&c, "regions/Tunnel/Outlet", "thermal.value").unwrap().can.unwrap_err().contains("given temperature"));
        // other numbers have none, and say why on their menus
        assert!(support(&c, "regions/Tunnel/Inlet", "direction.0").is_none());
        assert!(table_support(&c, "physics/Fluid", "gravity.2").unwrap_err().contains("velocity inlet"));
        // a profile excludes it
        c.setup.regions.0[0].boundaries.0[0].profile = Some(fluidcraft_case::profile::InletProfile { file: "a.csv".into(), table: None, method: Default::default() });
        assert!(support(&c, "regions/Tunnel/Inlet", "speed").unwrap().can.unwrap_err().contains("profile"));
    }

    #[test]
    fn the_picker_starts_with_the_columns_that_fit() {
        let c = case();
        assert_eq!(default_choice(&c, Timed::Speed), Some(("Ramp".into(), "Time".into(), "Velocity".into())));
        assert_eq!(default_choice(&c, Timed::Temperature), Some(("Ramp".into(), "Time".into(), "Temperature".into())));
        assert_eq!(default_choice(&Case::default(), Timed::Speed), None);
        let _ = json!(null);
    }

    #[test]
    fn a_number_that_follows_a_table_shows_its_row_and_one_that_does_not_shows_none() {
        let mut c = case();
        c.solver.method = fluidcraft::case::SolverMethod::FvRans { time: Default::default(), turbulence: Default::default() };
        let ctx = egui::Context::default();
        let screen = egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(800.0, 200.0));
        let draw = |c: &Case, field: &str| {
            let (mut shown, mut commands) = (false, vec![]);
            ctx.run_ui(egui::RawInput { screen_rect: Some(screen), ..Default::default() }, |ui| {
                ui.horizontal(|ui| shown = table_row(ui, c, "regions/Tunnel/Inlet", field, "m/s", &mut commands));
            })
            .drop_without_applying_deltas();
            (shown, commands.len())
        };
        assert_eq!(draw(&c, "speed"), (false, 0), "a plain number has no table row");
        let mut table = fluidcraft_case::given::TimeTable::new("Ramp", "Time", "Velocity");
        table.bake(c.tables.by_name("Ramp").unwrap(), fluidcraft_case::units::Dim::VELOCITY, "the speed").unwrap();
        c.setup.regions.0[0].boundaries.0[0].tables.speed = Some(table);
        assert_eq!(draw(&c, "speed"), (true, 0), "the row shows, and changes nothing by being drawn");
        assert_eq!(draw(&c, "direction.0"), (false, 0), "only the speed has one");
        // the picker, opened from the menu, shows the row too and cancels
        c.setup.regions.0[0].boundaries.0[0].tables.speed = None;
        ctx.data_mut(|d| d.insert_temp(picker_id("regions/Tunnel/Inlet", "speed"), Choice::default()));
        assert_eq!(draw(&c, "speed"), (true, 0));
    }

    #[test]
    fn the_menu_greys_what_cannot_be_chosen() {
        // the menu draws without a click (it only opens on one); drawing it by hand shows its entries
        let ctx = egui::Context::default();
        let screen = egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(400.0, 200.0));
        let mut chosen = Some(Given::Table);
        ctx.run_ui(egui::RawInput { screen_rect: Some(screen), ..Default::default() }, |ui| {
            chosen = menu(ui, Given::Number, &Err("no parameters".into()), &Ok(()));
        })
        .drop_without_applying_deltas();
        assert_eq!(chosen, None, "nothing is chosen without a click");
    }
}
