//! A folder's objects in one table: a row per object, a column per main setting of its kind.
//! Boundaries of a region: type, surfaces, speed, pressure, temperature; reports: kind,
//! surfaces, direction, latest value; stopping criteria: on, what it watches, its limit;
//! meshes: kind, its size setting, cells, the solver's. Studio shows it as a tab (a folder's
//! Show as table), where numbers are typed as in the properties panel and a column can be
//! pasted; agents read it with `folder.table {path}`.
//!
//! A cell is `{"text"}`, what it shows, with `"value"` (a number, a switch or a word) when it
//! has one, `"unit"` for a number and `"edit"` when it can be set in the table: the setting's
//! JSON pointer in the object (as [`crate::selection::shared`] names them), or "enabled" for a
//! stopping criterion's switch. [`set`] gives the commands that set a cell.

use crate::nodeactions::{boundary_type, Target};
use crate::Session;
use fluidcraft::case::{Case, Kind, MeshKind, PolySource, ReportKind, StopKind};
use serde_json::{json, Value};

/// Whether the folder at tree path `path` has a table.
pub fn has_table(case: &Case, path: &str) -> bool {
    columns(case, path.trim_matches('/')).is_some()
}

/// The columns of the table of folder `path`: (key, title).
fn columns(case: &Case, path: &str) -> Option<Vec<(&'static str, &'static str)>> {
    Some(match path {
        "reports" => vec![("kind", "Kind"), ("surfaces", "Surfaces"), ("direction", "Direction"), ("value", "Latest value")],
        "stopping" => vec![("enabled", "On"), ("watches", "Watches"), ("limit", "Limit")],
        "meshes" => vec![("kind", "Kind"), ("size", "Size"), ("cells", "Cells"), ("solver", "Solver's")],
        _ => {
            let r = path.strip_prefix("regions/")?.strip_suffix("/boundaries")?;
            case.setup.regions.by_name(r)?;
            vec![("type", "Type"), ("surfaces", "Surfaces"), ("speed", "Speed"), ("pressure", "Pressure"), ("temperature", "Temperature")]
        }
    })
}

/// A cell that only shows `text`.
fn text(t: impl Into<String>) -> Value {
    json!({ "text": t.into() })
}

/// A number cell, set in the table at JSON pointer `edit` when given.
fn number(v: f64, unit: &str, edit: Option<&str>) -> Value {
    let shown = crate::labels::num(v);
    let mut c = json!({"text": if unit.is_empty() { shown } else { format!("{shown} {unit}") }, "value": v, "unit": unit});
    if let Some(e) = edit {
        c["edit"] = json!(e);
    }
    c
}

/// An empty cell: the object has no such setting.
fn none() -> Value {
    text("")
}

/// A direction in words: "+X" along an axis, else its three numbers.
fn direction(d: [f64; 3]) -> String {
    let n = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
    for (i, axis) in ["X", "Y", "Z"].iter().enumerate() {
        if n > 0.0 && (d[i].abs() - n).abs() <= 1e-9 * n {
            return format!("{}{axis}", if d[i] > 0.0 { "+" } else { "\u{2212}" });
        }
    }
    format!("({}, {}, {})", crate::labels::num(d[0]), crate::labels::num(d[1]), crate::labels::num(d[2]))
}

/// A kind's serde tag in words: "force_coefficient" is "Force coefficient".
fn tag_words(j: &Value) -> String {
    let t = j["type"].as_str().unwrap_or_default().replace('_', " ");
    let mut c = t.chars();
    c.next().map(|f| f.to_uppercase().chain(c).collect()).unwrap_or_default()
}

/// The table of the folder at tree path `path`: {"folder", "columns": [{"key", "title"}], "rows":
/// [{"path", "name", "cells": [...]}]}, a cell per column.
pub fn table(s: &Session, path: &str) -> Result<Value, String> {
    let case = &s.case;
    let path = path.trim_matches('/');
    let cols = columns(case, path).ok_or_else(|| format!("\"{path}\" has no table: the folders that have one are reports, stopping, meshes and regions/<region>/boundaries"))?;
    let mut rows = vec![];
    match path {
        "reports" => {
            let latest = crate::report_table::table(s);
            for r in case.reports.iter() {
                let j = serde_json::to_value(r).unwrap_or_default();
                let dir = match &r.kind {
                    ReportKind::Force { direction: d } | ReportKind::ForceCoefficient { direction: d, .. } => text(direction(*d)),
                    ReportKind::Moment { axis, .. } | ReportKind::MomentCoefficient { axis, .. } => text(format!("about {}", direction(*axis))),
                    ReportKind::FrontalArea { normal } => text(direction(*normal)),
                    _ => none(),
                };
                let surfaces = if r.surfaces.is_empty() { "the whole part".to_string() } else { r.surfaces.join(", ") };
                let value = match latest.iter().find(|x| x.name == r.name).and_then(|x| x.latest.map(|v| (v, x.unit.clone()))) {
                    Some((v, unit)) => number(v, &unit, None),
                    None => none(),
                };
                rows.push(json!({"path": format!("reports/{}", r.name), "name": r.name, "cells": [text(tag_words(&j)), text(surfaces), dir, value]}));
            }
        }
        "stopping" => {
            for c in case.stopping.iter() {
                let on = json!({"text": if c.enabled { "on" } else { "off" }, "value": c.enabled, "edit": "enabled"});
                let watches = c.kind.report().map(|r| format!("\"{r}\"")).unwrap_or_else(|| {
                    match &c.kind {
                        StopKind::PhysicalTime { .. } => "simulated time",
                        StopKind::FlowThroughs { .. } => "flow-throughs",
                        StopKind::Steps { .. } => "steps",
                        StopKind::WallTime { .. } => "run time",
                        StopKind::Residual { .. } => "residuals",
                        StopKind::MaxInnerIterations { .. } => "inner iterations",
                        StopKind::InnerResiduals { .. } => "inner residuals",
                        _ => "",
                    }
                    .to_string()
                });
                let limit = match &c.kind {
                    StopKind::PhysicalTime { seconds } | StopKind::WallTime { seconds } => number(*seconds, "s", Some("/seconds")),
                    StopKind::FlowThroughs { passes } => number(*passes, "flow-throughs", Some("/passes")),
                    StopKind::Steps { steps } => number(*steps as f64, "steps", Some("/steps")),
                    StopKind::Residual { below, .. } | StopKind::InnerResiduals { below } | StopKind::StandardDeviation { below, .. } | StopKind::RelativeChange { below, .. } => number(*below, "", Some("/below")),
                    StopKind::Asymptotic { tolerance, .. } => number(*tolerance, "", Some("/tolerance")),
                    StopKind::ReportLimit { value, .. } => number(*value, "", Some("/value")),
                    StopKind::MaxInnerIterations { iterations } => number(*iterations as f64, "iterations", Some("/iterations")),
                };
                rows.push(json!({"path": format!("stopping/{}", c.name), "name": c.name, "cells": [on, text(watches), limit]}));
            }
        }
        "meshes" => {
            for m in case.meshes.iter() {
                let size = match &m.kind {
                    MeshKind::Lattice { cells } => number(*cells as f64, "cells across the part", Some("/cells")),
                    MeshKind::Polyhedral { source: PolySource::Block { cells } } => text(format!("{} \u{d7} {} \u{d7} {} cells", cells[0], cells[1], cells[2])),
                    MeshKind::Polyhedral { source: PolySource::Automated { base_size, .. } } if *base_size > 0.0 => number(*base_size, "m", Some("/base_size")),
                    MeshKind::Polyhedral { source: PolySource::Automated { .. } } => text("sizes automatic"),
                    MeshKind::Polyhedral { source: PolySource::File { path, .. } } => text(path.display().to_string()),
                };
                let cells = m.generated.as_ref().map_or_else(none, |g| json!({"text": g.cells.to_string(), "value": g.cells}));
                let used = case.solver.mesh == m.name;
                rows.push(json!({"path": format!("meshes/{}", m.name), "name": m.name, "cells": [text(m.kind.describe()), size, cells, json!({"text": if used { "yes" } else { "" }, "value": used})]}));
            }
        }
        _ => {
            let r = path.strip_prefix("regions/").and_then(|x| x.strip_suffix("/boundaries")).and_then(|r| case.setup.regions.by_name(r)).ok_or("no such region")?;
            for b in r.boundaries.iter() {
                let j = serde_json::to_value(&b.kind).unwrap_or_default();
                let at = |k: &str, unit: &str| j[k].as_f64().map_or_else(none, |v| number(v, unit, Some(&format!("/{k}"))));
                let surfaces: Vec<String> = b.surfaces.iter().map(|x| if x.starts_with("domain/") { fluidcraft_case::setup::surface_label(x) } else { x.clone() }).collect();
                let temperature = match (j["temperature"].as_f64(), &b.thermal) {
                    (Some(t), _) => number(t, "K", Some("/temperature")),
                    (None, Some(fluidcraft_case::thermal::ThermalBc::Temperature { value })) => number(*value, "K", Some("/thermal/value")),
                    _ => none(),
                };
                rows.push(json!({"path": format!("regions/{}/{}", r.name, b.name), "name": b.name, "cells": [text(boundary_type(b).word), text(surfaces.join(", ")), at("speed", "m/s"), at("pressure", "Pa"), temperature]}));
            }
        }
    }
    let columns: Vec<Value> = cols.iter().map(|(k, t)| json!({"key": k, "title": t})).collect();
    Ok(json!({"folder": path, "columns": columns, "rows": rows}))
}

/// The commands that set the cell of row `row` (the object's tree path) whose `edit` is `edit`
/// to `value`, for `case.batch` ([{"command", "params"}]); empty when it has the value already.
pub fn set(case: &Case, row: &str, edit: &str, value: &Value) -> Result<Vec<Value>, String> {
    if edit == "enabled" {
        let Some(Target::Case(Kind::Stop, name)) = crate::nodeactions::target(case, row) else { return Err(format!("\"{row}\" is not a stopping criterion")) };
        let on = value.as_bool().ok_or("on or off is true or false")?;
        let now = case.stopping.by_name(&name).is_some_and(|c| c.enabled);
        return Ok(if now == on { vec![] } else { vec![json!({"command": "stopping.enable", "params": {"name": name, "enabled": on}})] });
    }
    if !edit.starts_with('/') {
        return Err(format!("\"{edit}\" is not a setting of the table"));
    }
    // counts are whole numbers
    let value = match (edit, value.as_f64()) {
        ("/steps" | "/iterations" | "/cells", Some(x)) if x.fract() == 0.0 && x >= 0.0 => json!(x as u64),
        ("/steps" | "/iterations" | "/cells", Some(_)) => return Err("give a whole number".into()),
        _ => value.clone(),
    };
    crate::selection::set(case, &[row.to_string()], edit, &value)
}

/// The table as comma-separated values, a header line and a line per row, with the text each
/// cell shows (units included); for a spreadsheet.
pub fn csv(t: &Value) -> String {
    let field = |s: &str| if s.contains([',', '"', '\n']) { format!("\"{}\"", s.replace('"', "\"\"")) } else { s.to_string() };
    let mut out = String::new();
    let head: Vec<String> = std::iter::once("Name".to_string()).chain(t["columns"].as_array().into_iter().flatten().map(|c| c["title"].as_str().unwrap_or_default().to_string())).collect();
    out.push_str(&head.iter().map(|h| field(h)).collect::<Vec<_>>().join(","));
    out.push('\n');
    for r in t["rows"].as_array().into_iter().flatten() {
        let line: Vec<String> = std::iter::once(r["name"].as_str().unwrap_or_default().to_string()).chain(r["cells"].as_array().into_iter().flatten().map(|c| c["text"].as_str().unwrap_or_default().to_string())).collect();
        out.push_str(&line.iter().map(|x| field(x)).collect::<Vec<_>>().join(","));
        out.push('\n');
    }
    out
}
