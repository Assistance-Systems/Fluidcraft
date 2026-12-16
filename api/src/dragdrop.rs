//! Drag and drop in Studio's tree: what dropping nodes onto a node does, as one command (one
//! undo step and one journal entry, as a menu entry's), or why they cannot be dropped there.
//!
//! - reports onto a plot: the plot shows them too (`monitor.set_reports`); onto the Plots
//!   folder: a new plot of them (`monitor.add`);
//! - reports onto the Stopping criteria folder (or one of its criteria): Stop when converged on
//!   each (`stopping.add`);
//! - tables onto a plot: their measurements beside its reports, each column against the first
//!   (`monitor.table_series`);
//! - a part, or a surface of a part, onto a boundary: the boundary takes its surfaces, from
//!   whichever boundary of the region had them (`boundary.set`), since a surface has one
//!   boundary in a region;
//! - an object onto another of its folder: it takes that one's place (`object.move`).
//!
//! Several nodes go as one `case.batch` step when they need several commands.
//!
//! Nodes are named by their tree paths (`reports/Drag coefficient`, `regions/Tunnel/Inlet`); a
//! surface of a part, which the setup tree lists under its part, by `geometry/<part>/<surface>`.

use crate::nodeactions::{target, State, Target, LOCKED};
use fluidcraft::case::{converged_default, Case, Kind, StopCriterion, StopKind, XAxis};
use serde_json::{json, Value};

/// What a drop does: the command it runs, and what that does in words, for the hint beside the
/// pointer.
#[derive(Clone, Debug, PartialEq)]
pub struct Drop {
    pub command: String,
    pub params: Value,
    /// "Show \"Drag coefficient\" in the plot \"Forces\"".
    pub words: String,
}

/// What can be dragged.
#[derive(Clone, Debug, PartialEq)]
enum Item {
    /// An object of the case's lists.
    Obj(Kind, String),
    /// Surfaces of a part, as boundaries name them ("Hull/deck"): a part's, or one of them.
    Surfaces(Vec<String>),
}

/// The draggable thing at tree path `path`.
fn item(case: &Case, path: &str) -> Option<Item> {
    let path = path.trim_matches('/');
    let seg: Vec<&str> = path.split('/').collect();
    let surfaces = |part: &str| -> Option<Vec<String>> {
        let p = case.setup.parts.by_name(part)?;
        Some(p.surfaces.iter().map(|s| format!("{part}/{s}")).collect())
    };
    match seg.as_slice() {
        ["geometry", "parts", p] if case.tunnel.parts.iter().any(|x| x.name == *p) => surfaces(p).filter(|v| !v.is_empty()).map(Item::Surfaces),
        ["geometry", p] => surfaces(p).filter(|v| !v.is_empty()).map(Item::Surfaces),
        ["geometry", p, s] => case.setup.parts.by_name(p).filter(|x| x.surfaces.iter().any(|y| y == s)).map(|_| Item::Surfaces(vec![format!("{p}/{s}")])),
        _ => match target(case, path)? {
            Target::Case(k, n) => Some(Item::Obj(k, n)),
            _ => None,
        },
    }
}

/// Whether the node at tree path `path` can be dragged: an object of the case's lists, a part
/// or a surface of one.
pub fn draggable(case: &Case, path: &str) -> bool {
    item(case, path).is_some()
}

/// What dropping the nodes at tree paths `dragged` onto the node or folder at `onto` does.
/// `None` when there is nothing to say: nothing there can be dragged, or `onto` is one of them.
/// `Some(Err(why))` when they cannot be dropped there: why, and where they can go.
pub fn plan(case: &Case, dragged: &[String], onto: &str, st: State) -> Option<Result<Drop, String>> {
    let onto = onto.trim_matches('/');
    if dragged.iter().any(|d| d.trim_matches('/') == onto) {
        return None;
    }
    let items: Vec<Item> = dragged.iter().map(|d| item(case, d)).collect::<Option<_>>()?;
    let first = items.first()?.clone();
    Some(match first {
        Item::Surfaces(_) => {
            if !items.iter().all(|i| matches!(i, Item::Surfaces(_))) {
                return Some(Err("Drag nodes of one kind: parts and surfaces go onto a boundary, objects of the case onto their own".into()));
            }
            let mut all: Vec<String> = vec![];
            for s in items.iter().flat_map(|i| match i {
                Item::Surfaces(v) => v.clone(),
                Item::Obj(..) => vec![],
            }) {
                if !all.contains(&s) {
                    all.push(s);
                }
            }
            surfaces_onto(case, &all, onto, st)
        }
        Item::Obj(kind, _) => {
            let names: Vec<String> = items
                .iter()
                .filter_map(|i| match i {
                    Item::Obj(k, n) if *k == kind => Some(n.clone()),
                    _ => None,
                })
                .collect();
            if names.len() != items.len() {
                return Some(Err("Drag nodes of one kind".into()));
            }
            objects_onto(case, kind, &names, onto, st)
        }
    })
}

/// "\"Drag coefficient\"" for one name, "3 reports" for more.
fn what(kind: Kind, names: &[String]) -> String {
    match names {
        [one] => format!("\"{one}\""),
        _ => crate::selection::noun(&Target::Case(kind, String::new()), names.len()),
    }
}

/// Objects of one kind dropped on `onto`: reports onto a plot, the Plots folder or the Stopping
/// criteria; one object onto another of its folder.
fn objects_onto(case: &Case, kind: Kind, names: &[String], onto: &str, st: State) -> Result<Drop, String> {
    let (head, rest) = onto.split_once('/').unwrap_or((onto, ""));
    let them = what(kind, names);
    if kind == Kind::Report {
        let run = case.solver.method.run_kind();
        match (head, rest) {
            ("plots", "") => {
                let name = match names {
                    [one] => format!("{one} monitor"),
                    _ => "Reports monitor".to_string(),
                };
                let x_axis = serde_json::to_value(XAxis::of_run(run)).unwrap_or_default();
                return Ok(Drop {
                    command: "monitor.add".into(),
                    params: json!({"monitor": {"name": name, "reports": names, "x_axis": x_axis, "residuals": false}}),
                    words: format!("A new plot of {them}"),
                });
            }
            ("plots", m) => {
                let Some(plot) = case.monitors.by_name(m) else { return Err(format!("There is no plot \"{m}\"")) };
                if plot.residuals {
                    return Err(format!("\"{m}\" plots the residuals, not reports: drop {them} onto a plot of reports, or onto the Plots folder for a new one"));
                }
                let new: Vec<&String> = names.iter().filter(|n| !plot.reports.contains(n)).collect();
                if new.is_empty() {
                    return Err(format!("The plot \"{m}\" shows {} already", if names.len() == 1 { them.as_str() } else { "them" }));
                }
                let mut reports = plot.reports.clone();
                reports.extend(new.iter().map(|n| n.to_string()));
                return Ok(Drop { command: "monitor.set_reports".into(), params: json!({"name": m, "reports": reports}), words: format!("Show {them} in the plot \"{m}\"") });
            }
            ("stopping", _) => {
                let watched = |n: &str| case.stopping.iter().find(|c| matches!(&c.kind, StopKind::Asymptotic { report, .. } if report == n)).map(|c| c.name.clone());
                let new: Vec<&String> = names.iter().filter(|n| watched(n).is_none()).collect();
                let steps: Vec<Value> = new.iter().map(|n| json!({"command": "stopping.add", "params": {"criterion": StopCriterion::new(converged_default(n, run, st.pass_time))}})).collect();
                let words = match new.as_slice() {
                    [one] => format!("Stop the run when \"{one}\" converges"),
                    _ => format!("Stop the run when each of {} converges", what(kind, &new.iter().map(|n| n.to_string()).collect::<Vec<_>>())),
                };
                return match steps.as_slice() {
                    [] => match names {
                        [one] => Err(format!("A Stop when converged watches \"{one}\" already (\"{}\")", watched(one).unwrap_or_default())),
                        _ => Err("Each of them has a Stop when converged already".into()),
                    },
                    [one] => Ok(Drop { command: "stopping.add".into(), params: one["params"].clone(), words }),
                    _ => Ok(Drop { command: "case.batch".into(), params: json!({"commands": steps, "label": crate::nodeactions::lower_first(&words)}), words }),
                };
            }
            _ => {}
        }
    }
    // tables onto a plot: their measurements beside its reports, each column against the first
    if let (Kind::Table, "plots", m) = (kind, head, rest) {
        if m.is_empty() {
            return Err(format!("Drop {them} onto a plot of reports: the measurements are drawn beside them"));
        }
        let Some(plot) = case.monitors.by_name(m) else { return Err(format!("There is no plot \"{m}\"")) };
        if plot.residuals {
            return Err(format!("\"{m}\" plots the residuals: drop {them} onto a plot of reports"));
        }
        if let Some(x) = names.iter().filter_map(|n| case.tables.by_name(n)).find(|t| t.extract.is_some()) {
            return Err(format!("\"{}\" is extracted from the solution and keeps no rows to plot: plots draw tables read from a file (Import CSV)", x.name));
        }
        let steps: Vec<Value> = names
            .iter()
            .filter_map(|n| case.tables.by_name(n))
            .flat_map(|t| {
                let drawn = |y: &str| plot.tables.iter().any(|x| x.table == t.name && x.y == y);
                t.columns.iter().skip(1).filter(move |c| !drawn(&c.name)).map(|c| json!({"command": "monitor.table_series", "params": {"name": m, "table": t.name, "y": c.name}}))
            })
            .collect();
        let words = format!("Show the measurements of {them} in the plot \"{m}\"");
        return match steps.as_slice() {
            [] => Err(format!("The plot \"{m}\" shows every column of {them} already (a table needs two columns to plot)")),
            [one] => Ok(Drop { command: "monitor.table_series".into(), params: one["params"].clone(), words }),
            _ => Ok(Drop { command: "case.batch".into(), params: json!({"commands": steps, "label": crate::nodeactions::lower_first(&words)}), words }),
        };
    }
    // derived parts onto a field scene: a displayer of them there; onto the Scenes folder: a
    // new scene that shows them (as STAR-CCM+ takes a part into a scene)
    if kind == Kind::DerivedPart && head == "scenes" {
        let items: Vec<String> = names.iter().map(|n| format!("derived_parts/{n}")).collect();
        if rest.is_empty() {
            return match crate::scenes::scene_showing(case, &items) {
                Ok(scene) => Ok(Drop { command: "scene.add".into(), params: json!({ "scene": scene }), words: format!("A new scene that shows {them}") }),
                Err(e) => Err(e.to_string()),
            };
        }
        let Some(sc) = case.scenes.by_name(rest) else { return Err(format!("There is no scene \"{rest}\"")) };
        if !matches!(sc.kind, fluidcraft::case::SceneKind::Field(_)) {
            return Err(format!("\"{rest}\" is not a field scene: drop {them} onto a field scene, or onto the Scenes folder for a new one"));
        }
        return Ok(Drop { command: "scene.add_displayer".into(), params: json!({"scene": rest, "parts": items}), words: format!("Show {them} in the scene \"{rest}\"") });
    }
    let folder = folder_of(kind);
    let one = crate::selection::noun(&Target::Case(kind, String::new()), 1);
    let elsewhere = if kind == Kind::Table {
        "Drop a table onto a plot to draw its measurements there, or onto another table to move it there".to_string()
    } else if kind == Kind::Report {
        "Drop a report onto a plot to show it there, onto the Plots folder for a new plot, onto the Stopping criteria to stop the run when it converges, or onto another report to move it there".to_string()
    } else {
        format!("Drop a {one} onto another {one} to move it there")
    };
    if head != folder || rest.is_empty() {
        return Err(elsewhere);
    }
    let [name] = names else { return Err("Move one node at a time: drag one of them onto another".into()) };
    if st.busy && matches!(kind, Kind::Mesh | Kind::Parameter) {
        return Err(LOCKED.into());
    }
    let index = |n: &str| (0..case.len(kind)).find(|&i| case.name_of(kind, i) == Some(n));
    let (Some(i), Some(j)) = (index(name), index(rest)) else { return Err(elsewhere) };
    let by = j as isize - i as isize;
    let words = if by > 0 { format!("Move \"{name}\" after \"{rest}\"") } else { format!("Move \"{name}\" before \"{rest}\"") };
    Ok(Drop { command: "object.move".into(), params: json!({"kind": kind, "name": name, "by": by}), words })
}

/// The tree's folder of objects of `kind`.
fn folder_of(kind: Kind) -> &'static str {
    match kind {
        Kind::Mesh => "meshes",
        Kind::Stop => "stopping",
        Kind::Report => "reports",
        Kind::Monitor => "plots",
        Kind::Scene => "scenes",
        Kind::FieldFunction => "field_functions",
        Kind::DerivedPart => "derived_parts",
        Kind::Parameter => "parameters",
        Kind::Table => "tables",
    }
}

/// Surfaces of parts dropped onto `onto`, a boundary: it takes them, and the other boundaries
/// of its region that had them let them go.
fn surfaces_onto(case: &Case, surfaces: &[String], onto: &str, st: State) -> Result<Drop, String> {
    let them = match surfaces {
        [one] => format!("\"{one}\""),
        _ => format!("{} surfaces", surfaces.len()),
    };
    let elsewhere = || format!("Drop {them} onto a boundary: the boundary takes it, as a boundary's Surfaces do");
    let seg: Vec<&str> = onto.split('/').collect();
    let ["regions", region, boundary] = seg.as_slice() else { return Err(elsewhere()) };
    let Some(r) = case.setup.regions.by_name(region) else { return Err(elsewhere()) };
    let Some(b) = r.boundaries.by_name(boundary) else { return Err(elsewhere()) };
    if st.busy {
        return Err(LOCKED.into());
    }
    let new: Vec<&String> = surfaces.iter().filter(|s| !b.surfaces.contains(s)).collect();
    if new.is_empty() {
        return Err(format!("The boundary \"{boundary}\" has {} already", if surfaces.len() == 1 { them.as_str() } else { "them" }));
    }
    // A surface sits in one region only: another region's boundary keeps it.
    for other in case.setup.regions.iter().filter(|o| o.name != *region) {
        for ob in other.boundaries.iter() {
            if let Some(s) = ob.surfaces.iter().find(|s| new.contains(s)) {
                return Err(format!(
                    "\"{s}\" is already in the boundary \"{}\" of the region \"{}\"; take it out there first, a surface belongs to one region",
                    ob.name, other.name
                ));
            }
        }
    }
    let mut steps = vec![];
    let mut from = vec![];
    for o in r.boundaries.iter().filter(|o| o.name != *boundary && o.surfaces.iter().any(|s| new.contains(&s))) {
        let keep: Vec<&String> = o.surfaces.iter().filter(|s| !new.contains(s)).collect();
        steps.push(json!({"command": "boundary.set", "params": {"region": region, "name": o.name, "surfaces": keep}}));
        from.push(format!("\"{}\"", o.name));
    }
    let mut all = b.surfaces.clone();
    all.extend(new.iter().map(|s| s.to_string()));
    let set = json!({"region": region, "name": boundary, "surfaces": all});
    let mut words = format!("Put {them} on the boundary \"{boundary}\"");
    if !from.is_empty() {
        words.push_str(&format!(", taking {} from {}", if new.len() == 1 { "it" } else { "them" }, from.join(" and ")));
    }
    if steps.is_empty() {
        return Ok(Drop { command: "boundary.set".into(), params: set, words });
    }
    steps.push(json!({"command": "boundary.set", "params": set}));
    Ok(Drop { command: "case.batch".into(), params: json!({"commands": steps, "label": crate::nodeactions::lower_first(&words)}), words })
}
