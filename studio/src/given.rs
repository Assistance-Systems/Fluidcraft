// SPDX-License-Identifier: AGPL-3.0-or-later
//! "Given as": how a number is given, in place. The right-click menu of a number field offers
//! Number, Expression (of the parameters, `value.bind`), Function (of the position and the time,
//! `boundary.function`) and Table (time), a case table with a time column and a value column that the
//! value follows (`boundary.table`). The numbers of an inlet or an outlet and a wall's temperature or
//! heat flux of the finite-volume solver can follow a function, a velocity inlet's speed and a
//! temperature wall's temperature a table; on any other field the entry is greyed with the reason.
//!
//! The field shows what the number is given as: the number box, the expression box (ƒx) or the
//! table row ([`table_row`]: the table and its time and value columns). A function has a row of its own
//! under the number ([`function_row`]), which stays: the function has it as `value`. Each has the same
//! menu to go to another way. Everything the rows do is a command, so Undo, the journal and MCP see it.

use crate::tree::Command;
use eframe::egui::{self, RichText};
use fluidcraft::case::Case;
use fluidcraft_case::function::{Over, Use, EXAMPLES, VARIABLES};
use fluidcraft_case::given::Timed;
use fluidcraft_case::units::Dim;
use serde_json::json;

/// How a number is given.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Given {
    /// A plain number.
    Number,
    /// An expression of the parameters.
    Expression,
    /// A function of the position and the time.
    Function,
    /// A case table in time.
    Table,
}

/// The ways a number can be given beside as a number, each with the reason when it cannot.
#[derive(Clone, Debug, PartialEq)]
pub struct Ways {
    pub expression: Result<(), String>,
    pub function: Result<(), String>,
    pub table: Result<(), String>,
}

/// Why a number cannot follow a table, when it cannot.
pub const NO_TABLE: &str = "this number cannot follow a table in time; a velocity inlet's speed and a temperature wall's temperature can";

/// Why a number cannot follow a function of the position and the time, when it cannot.
pub const NO_FUNCTION: &str = "this number cannot follow a function; an inlet's speed, flow rate or total pressure, an outlet's pressure and a boundary's temperature, heat flux or scalar can";

/// The "Given as" submenu of a number given as `current`: Number, Expression, Function and Table
/// (time), each greyed with its reason when it is an error in `ways`. The way picked, if it is
/// another than the current one.
pub fn menu(ui: &mut egui::Ui, current: Given, ways: &Ways) -> Option<Given> {
    let mut out = None;
    ui.menu_button("Given as", |ui| {
        for (g, label, ok) in [
            (Given::Number, "Number", &Ok(())),
            (Given::Expression, "Expression", &ways.expression),
            (Given::Function, "Function (x, y, z, t)", &ways.function),
            (Given::Table, "Table (time)", &ways.table),
        ] {
            let r = ui.add_enabled(ok.is_ok(), egui::Button::selectable(current == g, label));
            let r = match ok {
                Err(why) => r.on_disabled_hover_text(why),
                Ok(()) => r.on_hover_text(match g {
                    Given::Number => "A plain number",
                    Given::Expression => "An expression of the parameters, e.g. ${U_inf} * 1.2",
                    Given::Function => "Different over the surface or in time, e.g. 2 * value * (1 - (2 * radius / width)^2): the number stays, as value",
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

/// Boundary `node` of the case (`regions/<region>/<boundary>`), with its region.
fn boundary_at<'a>(case: &'a Case, node: &str) -> Option<(&'a fluidcraft_case::setup::Region, &'a fluidcraft_case::setup::Boundary)> {
    let mut parts = node.trim_matches('/').split('/');
    let ("regions", region, name, None) = (parts.next()?, parts.next()?, parts.next()?, parts.next()) else { return None };
    let r = case.setup.regions.by_name(region)?;
    Some((r, r.boundaries.by_name(name)?))
}

/// The numbers of `node` that take a function of the position and the time.
pub fn function_fields(case: &Case, node: &str) -> Vec<String> {
    boundary_at(case, node).map(|(_, b)| b.function_fields()).unwrap_or_default()
}

/// Whether `field` of `node` can follow a function of the position and the time, or why not.
pub fn function_support(case: &Case, node: &str, field: &str) -> Result<(), String> {
    match boundary_at(case, node).filter(|(_, b)| b.takes_function(field).is_some()) {
        Some((r, b)) => case.no_function(r, b, field).map_or(Ok(()), |(why, hint)| Err(format!("{why}. {hint}"))),
        None => Err(NO_FUNCTION.to_string()),
    }
}

/// Whether `field` of `node` follows a function.
pub fn follows_function(case: &Case, node: &str, field: &str) -> bool {
    boundary_at(case, node).is_some_and(|(_, b)| b.function_of(field).is_some())
}

/// The command that gives `field` of `node` the function `expression`, or takes it off (`None`).
pub fn set_function(node: &str, field: &str, expression: Option<&str>) -> Command {
    let mut parts = node.trim_matches('/').split('/').skip(1);
    let (region, name) = (parts.next().unwrap_or_default(), parts.next().unwrap_or_default());
    Command::Exec("boundary.function".into(), json!({"region": region, "name": name, "field": field, "expression": expression}))
}

/// The function being typed in a row, and whether the row is to have the keyboard.
#[derive(Clone, Default)]
struct Draft {
    text: String,
    focus: bool,
}

fn function_id(node: &str, field: &str) -> egui::Id {
    egui::Id::unique(("given-function", node, field))
}

/// Open the function's row under `field` of `node` from the next frame on, to write one.
pub fn open_function(ui: &egui::Ui, node: &str, field: &str) {
    ui.data_mut(|d| d.insert_temp(function_id(node, field), Draft { text: String::new(), focus: true }));
}

/// The [`EXAMPLES`] that fit a number of kind `dim` that may change over `over`.
fn examples(field: &str, dim: Dim, over: Over) -> impl Iterator<Item = (&'static str, &'static str)> {
    let speed = field == "speed";
    EXAMPLES
        .iter()
        .filter(move |(_, _, of)| match of {
            Use::Speed => speed,
            Use::Place => over == Over::Surface,
            Use::Time => true,
            Use::Warmth => dim == Dim::TEMPERATURE,
        })
        .map(|(what, f, _)| (*what, *f))
}

/// What a function can have in it, one to a line.
fn variables() -> String {
    let lines: Vec<String> = VARIABLES.iter().map(|(n, _, what)| format!("{n}: {what}")).collect();
    format!("Functions of\n{}\nand the case's parameters, with units (2 m/s), a choice (t < 1 s ? value : 0 * value), sin, cos, exp, sqrt, min, max, abs", lines.join("\n"))
}

/// The row of the function that `field` of `node` follows (Given as: Function), under the number's
/// own, with examples to start from; or of one being written. Returns false, drawing nothing, when
/// there is neither.
pub fn function_row(ui: &mut egui::Ui, case: &Case, node: &str, field: &str, out: &mut Vec<Command>) -> bool {
    let Some((_, b)) = boundary_at(case, node) else { return false };
    let Some((dim, _, over)) = b.takes_function(field) else { return false };
    let id = function_id(node, field);
    let now = b.function_of(field).map(|f| f.expression.as_str());
    let saved = ui.data(|d| d.get_temp::<Draft>(id));
    if now.is_none() && saved.is_none() {
        return false;
    }
    let mut d = saved.clone().unwrap_or_else(|| Draft { text: now.unwrap_or_default().to_string(), focus: false });
    let values = case.parameter_values();
    let check = |text: &str| (!text.trim().is_empty()).then(|| b.check_function(field, text, &values));
    ui.label(RichText::new("as a function").weak()).on_hover_text(variables());
    ui.vertical(|ui| {
        let red = matches!(check(&d.text), Some(Err(_)));
        let mut te = egui::TextEdit::singleline(&mut d.text).id(id.with("text")).desired_width(250.0).hint_text("of x, y, z, t, radius, edge, width, value");
        if red {
            te = te.text_color(crate::preflight::ERR);
        }
        let r = crate::app::in_row(ui, |ui| {
            let r = crate::expr_input::complete(ui, id.with("text"), te, &values, None).on_hover_text(variables());
            // pressed: the box loses the keyboard on the same frame, which must not set it first
            let x = ui.add(egui::Button::new(RichText::new("×").small()).frame(false)).on_hover_text("Take the function off: the number holds all over the surface, all the time");
            if x.clicked() || x.is_pointer_button_down_on() {
                ui.data_mut(|m| m.remove::<Draft>(id));
                if now.is_some() && x.clicked() {
                    out.push(set_function(node, field, None));
                }
                return None;
            }
            Some(r)
        });
        let Some(r) = r.inner else { return };
        if d.focus {
            r.request_focus();
            d.focus = false;
        }
        let text = d.text.trim().to_string();
        let held = check(&text);
        if let Some(Err(e)) = &held {
            ui.add(egui::Label::new(RichText::new(e).small().color(crate::preflight::ERR)).wrap());
        }
        crate::app::in_row(ui, |ui| {
            ui.menu_button("Examples", |ui| {
                for (what, f) in examples(field, dim, over) {
                    if ui.button(what).on_hover_text(f).clicked() {
                        ui.data_mut(|m| m.remove::<Draft>(id));
                        out.push(set_function(node, field, Some(f)));
                        ui.close();
                    }
                }
            });
            if let Some(Ok(f)) = &held {
                ui.weak(match (f.in_place(), f.in_time()) {
                    (true, true) => "changes over the surface and in time",
                    (true, false) => "changes over the surface",
                    (false, true) => "changes in time",
                    (false, false) => "the same everywhere, all the time",
                });
            }
        });
        if r.has_focus() {
            ui.data_mut(|m| m.insert_temp(id, d));
        } else if r.lost_focus() {
            ui.data_mut(|m| m.remove::<Draft>(id));
            if ui.input(|i| i.key_pressed(egui::Key::Escape)) || now == Some(text.as_str()) {
                return;
            }
            match held {
                Some(Ok(_)) => out.push(set_function(node, field, Some(&text))),
                // kept, in red, to be put right or taken off with ×
                Some(Err(_)) => {
                    ui.data_mut(|m| m.insert_temp(id, d));
                }
                None if now.is_some() => out.push(set_function(node, field, None)),
                None => {}
            }
        } else if saved.is_some() {
            ui.data_mut(|m| m.insert_temp(id, d));
        }
    });
    true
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
    fn a_boundarys_numbers_can_follow_a_function_in_the_pressure_based_solver() {
        let mut c = case();
        let can = |c: &Case, node: &str, field: &str| function_support(c, node, field);
        assert!(can(&c, "regions/Tunnel/Inlet", "speed").unwrap_err().contains("lattice Boltzmann"), "one speed for the lattice's inlet");
        c.solver.method = fluidcraft::case::SolverMethod::FvRans { time: Default::default(), turbulence: Default::default() };
        assert_eq!(can(&c, "regions/Tunnel/Inlet", "speed"), Ok(()));
        assert_eq!(can(&c, "regions/Tunnel/Outlet", "pressure"), Ok(()));
        for (node, field) in [("regions/Tunnel/Inlet", "direction.0"), ("regions/Tunnel/Outlet", "thermal.value"), ("physics/Fluid", "gravity.2"), ("regions/Tunnel", "domain.x_min")] {
            assert_eq!(can(&c, node, field), Err(NO_FUNCTION.to_string()), "{node} {field}");
        }
        assert_eq!(function_fields(&c, "regions/Tunnel/Inlet"), ["speed"]);
        // a warmer spot is for temperatures, a developed profile for speeds
        let what = |field: &str, dim: Dim, over: Over| examples(field, dim, over).map(|(what, _)| what).collect::<Vec<_>>().join("; ");
        let (speed, heat, rate) = (what("speed", Dim::VELOCITY, Over::Surface), what("thermal.value", Dim::TEMPERATURE, Over::Surface), what("mass_flow_rate", Dim::MASS_FLOW, Over::TimeOnly));
        assert!(speed.contains("round pipe") && !speed.contains("warmer"), "{speed}");
        assert!(heat.contains("warmer") && !heat.contains("round pipe"), "{heat}");
        assert!(rate.contains("Pulsating") && !rate.contains("along X"), "a flow rate is one number for the whole surface: {rate}");
    }

    #[test]
    fn a_function_is_written_put_right_and_taken_off_in_its_row() {
        let mut c = case();
        c.solver.method = fluidcraft::case::SolverMethod::FvRans { time: Default::default(), turbulence: Default::default() };
        const INLET: &str = "regions/Tunnel/Inlet";
        let ctx = egui::Context::default();
        let screen = egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(800.0, 200.0));
        // one frame of the row for each list of events: whether it shows, and what it asks for
        let draw = |c: &Case, frames: &[Vec<egui::Event>], open: bool| {
            let (mut shown, mut asked) = (false, vec![]);
            for (i, events) in frames.iter().enumerate() {
                ctx.run_ui(egui::RawInput { screen_rect: Some(screen), events: events.clone(), focused: true, ..Default::default() }, |ui| {
                    if open && i == 0 {
                        open_function(ui, INLET, "speed");
                    }
                    ui.horizontal(|ui| shown = function_row(ui, c, INLET, "speed", &mut asked));
                })
                .drop_without_applying_deltas();
            }
            let asked: Vec<_> = asked
                .into_iter()
                .map(|a| match a {
                    Command::Exec(id, p) => (id, p["field"].as_str().unwrap().to_string(), p["expression"].as_str().map(str::to_string)),
                    _ => panic!("another command than boundary.function"),
                })
                .collect();
            (shown, asked)
        };
        let key = |key| egui::Event::Key { key, physical_key: None, pressed: true, repeat: false, modifiers: Default::default() };
        let text = |t: &str| egui::Event::Text(t.to_string());
        let set = |f: Option<&str>| vec![("boundary.function".to_string(), "speed".to_string(), f.map(str::to_string))];

        assert_eq!(draw(&c, &[vec![]], false), (false, vec![]), "a plain number has no such row");
        assert_eq!(draw(&c, &[vec![], vec![]], true), (true, vec![]), "it opens empty, and changes nothing by being drawn");
        // units that make no speed: the row keeps the text and asks for nothing
        assert_eq!(draw(&c, &[vec![text("value * z")], vec![key(egui::Key::Enter)], vec![]], false), (true, vec![]));
        // put right, it is set
        let click = |c: &Case| {
            let at = egui::pos2(200.0, 10.0);
            let button = |pressed| egui::Event::PointerButton { pos: at, button: egui::PointerButton::Primary, pressed, modifiers: Default::default() };
            draw(c, &[vec![egui::Event::PointerMoved(at)], vec![button(true)], vec![button(false)], vec![key(egui::Key::End)]], false)
        };
        assert_eq!(click(&c).1, vec![]);
        assert_eq!(draw(&c, &[vec![text(" / 2 m")], vec![key(egui::Key::Enter)], vec![]], false).1, set(Some("value * z / 2 m")));
        // a function of the case shows, and one emptied is taken off
        let v = c.parameter_values();
        c.setup.regions.0[0].boundaries.0[0].set_function("speed", Some("value * z / 2 m"));
        assert!(c.setup.regions.0[0].boundaries.0[0].check_function("speed", "value * z / 2 m", &v).is_ok() && follows_function(&c, INLET, "speed"));
        assert_eq!(draw(&c, &[vec![], vec![]], false), (true, vec![]));
        assert_eq!(click(&c).1, vec![]);
        let all = egui::Event::Key { key: egui::Key::A, physical_key: None, pressed: true, repeat: false, modifiers: egui::Modifiers::COMMAND };
        assert_eq!(draw(&c, &[vec![all], vec![key(egui::Key::Backspace)], vec![key(egui::Key::Enter)], vec![]], false).1, set(None));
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
            chosen = menu(ui, Given::Number, &Ways { expression: Err("no parameters".into()), function: Err(NO_FUNCTION.into()), table: Ok(()) });
        })
        .drop_without_applying_deltas();
        assert_eq!(chosen, None, "nothing is chosen without a click");
    }
}
