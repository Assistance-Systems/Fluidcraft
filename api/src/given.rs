// SPDX-License-Identifier: AGPL-3.0-or-later
//! "Given as: Table" in the command layer: a velocity inlet's speed or a temperature wall's
//! temperature that follows a case table in time (`boundary.table`), and a velocity, temperature
//! or turbulence profile read from a case table (`boundary.profile`,
//! `boundary.temperature_profile`, `boundary.turbulence_profile`; see [`fluidcraft_case::given`]).
//!
//! The tables of the case live outside the setup, so the commands are checked here against them:
//! a table, column or row that is not there is refused with the reason before the setup changes.
//! `boundary.set` and `boundary.thermal` also take the table in place of the number
//! (`{"speed": {"table": {"name": "Ramp", "time": "t", "value": "U"}}}`): the number then is the
//! table's value at time 0 and the table is set as `boundary.table` does, in the same undo step.
//! A number that follows an expression and a table exclude each other: giving one takes the
//! other off.
//!
//! "Given as: Function" (`boundary.function`, [`fluidcraft_case::function`]) is checked here with the
//! case's parameters. It keeps its number, which may follow an expression.

use crate::commands::ApiError;
use crate::session::Session;
use fluidcraft_case::given::{TimeTable, Timed, Values};
use fluidcraft_case::setup::SetupEdit;
use serde_json::Value;

fn bad(m: impl Into<String>) -> ApiError {
    ApiError { code: "bad_params", message: m.into() }
}

/// `t` read from the case's table of that name, as a value of `quantity`; refused with the reason.
fn baked(s: &Session, mut t: TimeTable, quantity: Timed) -> Result<TimeTable, ApiError> {
    if let Some(p) = t.problem() {
        return Err(bad(p));
    }
    let table = s.case.tables.by_name(&t.name).ok_or_else(|| bad(format!("there is no table \"{}\" in the case: add one in Tools > Tables (table.import, or table.add for an extracted table)", t.name)))?;
    t.bake(table, quantity.dim(), &format!("the {}", quantity.label())).map_err(bad)?;
    quantity.check_rows(&t).map_err(bad)?;
    Ok(t)
}

/// Take the expression off the number `field` of boundary `name` of `region` (a table now gives it).
fn unbind(s: &mut Session, region: &str, name: &str, quantity: Timed) {
    let node = format!("regions/{region}/{name}");
    let field = if quantity == Timed::Speed { "speed" } else { "thermal.value" };
    let main = s.case.tunnel_inlet() == Some((region, name)) && quantity == Timed::Speed;
    let (node, field) = if main { ("tunnel".to_string(), "speed".to_string()) } else { (node, field.to_string()) };
    s.case.bindings.retain(|b| !b.is_at(&node, &field));
}

/// Take the table off a number that now follows an expression (`value.bind`).
pub(crate) fn expression_replaces_table(s: &mut Session, node: &str, field: &str) {
    let target = if node == "tunnel" && field == "speed" {
        s.case.tunnel_inlet().map(|(r, b)| (r.to_string(), b.to_string(), Timed::Speed))
    } else {
        let parts: Vec<&str> = node.split('/').collect();
        match (parts.as_slice(), field) {
            (["regions", r, b], "speed") => Some((r.to_string(), b.to_string(), Timed::Speed)),
            (["regions", r, b], "thermal.value") => Some((r.to_string(), b.to_string(), Timed::Temperature)),
            _ => None,
        }
    };
    let Some((r, b, q)) = target else { return };
    let boundary = s.case.setup.regions.find(&r).and_then(|i| s.case.setup.regions.get_mut(i)).and_then(|r| r.boundaries.find(&b).and_then(|j| r.boundaries.get_mut(j)));
    if let Some(bd) = boundary {
        match q {
            Timed::Speed => bd.tables.speed = None,
            Timed::Temperature => bd.tables.temperature = None,
        }
    }
}

/// What to say of `expression` that the number `field` of `node` cannot follow and that holds as a
/// function of the position and the time.
pub(crate) fn as_function(s: &Session, node: &str, field: &str, expression: &str) -> Option<String> {
    let parts: Vec<&str> = node.split('/').collect();
    let (r, b) = match parts.as_slice() {
        ["tunnel"] => s.case.tunnel_inlet()?,
        ["regions", r, b] => (*r, *b),
        _ => return None,
    };
    let of = s.case.setup.regions.by_name(r)?.boundaries.by_name(b)?;
    of.check_function(field, expression, &s.case.parameter_values()).ok()?;
    Some(format!("; as a function of the position and the time it holds: boundary.function {{\"region\": \"{r}\", \"name\": \"{b}\", \"field\": \"{field}\", \"expression\": \"{expression}\"}}"))
}

/// `boundary.set` and `boundary.thermal` with a table in place of the number: the number is
/// the table's value at time 0, and the edit that sets the table follows the command's own.
pub(crate) fn split(s: &mut Session, id: &str, v: &mut Value) -> Result<Option<SetupEdit>, ApiError> {
    let (path, quantity) = match id {
        "boundary.set" => ("/kind/speed", Timed::Speed),
        "boundary.thermal" => ("/thermal/value", Timed::Temperature),
        _ => return Ok(None),
    };
    let Some(given) = v.pointer(path).filter(|g| g.is_object()).cloned() else { return Ok(None) };
    if let Some(e) = crate::names::unknown_in("boundary.table", "table", &given["table"]) {
        return Err(bad(format!("{id}: a value given as a table: {e}")));
    }
    let t: TimeTable = serde_json::from_value(given.get("table").cloned().unwrap_or(Value::Null))
        .map_err(|e| bad(format!("{id}: a value given as a table is {{\"table\": {{\"name\": ..., \"time\": ..., \"value\": ...}}}}: {e}")))?;
    if let Some(p) = t.problem() {
        return Err(bad(format!("{id}: {p}")));
    }
    let t = baked(s, t, quantity)?;
    let (region, name) = (v["region"].as_str().unwrap_or_default().to_string(), v["name"].as_str().unwrap_or_default().to_string());
    let first = t.at(0.0).ok_or_else(|| bad("the table has no rows"))?;
    if let Some(slot) = v.pointer_mut(path) {
        *slot = serde_json::json!(first);
    }
    unbind(s, &region, &name, quantity);
    Ok(Some(SetupEdit::SetBoundaryTable { region, name, quantity, table: Some(t) }))
}

/// The edits that read a case table: its table, columns and rows checked against the case's
/// tables, the table of a time value read, and an expression on the number taken off.
pub(crate) fn check(s: &mut Session, e: &mut SetupEdit) -> Result<(), ApiError> {
    match e {
        SetupEdit::SetBoundaryTable { region, name, quantity, table: Some(t) } => {
            *t = baked(s, t.clone(), *quantity)?;
            let (region, name, quantity) = (region.clone(), name.clone(), *quantity);
            unbind(s, &region, &name, quantity);
        }
        // (a boundary or a number that is not there is refused with the edit)
        SetupEdit::SetBoundaryFunction { region, name, field, expression: Some(e) } => {
            let b = s.case.setup.regions.by_name(region).and_then(|r| r.boundaries.by_name(name));
            if let Some(b) = b.filter(|b| b.takes_function(field).is_some()) {
                b.check_function(field, e, &s.case.parameter_values()).map_err(bad)?;
            }
        }
        SetupEdit::SetBoundaryProfile { profile: Some(p), .. } => {
            if let Some(c) = p.table.as_mut() {
                if let Some(m) = c.problem(&[3], "a velocity") {
                    return Err(bad(m));
                }
                if !p.file.as_os_str().is_empty() {
                    return Err(bad("a profile reads a file or a table, not both: leave out the file, or the table"));
                }
                let table = s.case.tables.by_name(&c.name).ok_or_else(|| bad(format!("there is no table \"{}\" in the case: add one in Tools > Tables", c.name)))?;
                c.bake(table, Values::Velocity).map_err(bad)?;
            }
        }
        SetupEdit::SetBoundaryTemperatureProfile { profile: Some(p), .. } => {
            if let Some(m) = p.table.problem(&[1], "a temperature") {
                return Err(bad(m));
            }
            let table = s.case.tables.by_name(&p.table.name).ok_or_else(|| bad(format!("there is no table \"{}\" in the case: add one in Tools > Tables", p.table.name)))?;
            p.table.bake(table, Values::Temperature).map_err(bad)?;
        }
        SetupEdit::SetBoundaryTurbulenceProfile { profile: Some(p), .. } => {
            if let Some(m) = p.table.problem(&[1, 2], "turbulence") {
                return Err(bad(m));
            }
            let table = s.case.tables.by_name(&p.table.name).ok_or_else(|| bad(format!("there is no table \"{}\" in the case: add one in Tools > Tables", p.table.name)))?;
            let kind: Values = p.kind();
            p.table.bake(table, kind).map_err(bad)?;
        }
        _ => {}
    }
    Ok(())
}
