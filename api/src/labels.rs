// SPDX-License-Identifier: AGPL-3.0-or-later
//! Plain words for what a change did, so Undo says what it takes back: "delete report "Drag"",
//! "set inlet speed to 30 m/s", "rename boundary "Inlet" to "Front"". Every undo point gets one
//! (Studio's toolbar, Edit menu and output window show it; `case.undo`, `case.redo` and
//! `journal.get` return it). A command's label comes from its id and parameters; a change made
//! outside the commands (a field in Studio's properties) is told from what differs. When neither
//! says more, the command's summary does.

use crate::recovery::Change;
use fluidcraft::case::Case;
use serde_json::Value;

/// The label of command `id` (with its `summary`) run with `params`; `out` is its result when it
/// worked (the name an added object got).
pub fn command(id: &str, summary: &str, params: &Value, out: Option<&Value>) -> String {
    known(id, params, out).or_else(|| generic(id, params, out)).unwrap_or_else(|| from_summary(summary, params))
}

/// What changed from `before` to `after` when no command says (a GUI field edit): "set steps of
/// stopping criterion "Max steps" to 3000", "switch stopping criterion "Steps" off", "change 3
/// settings".
pub fn change(before: &Case, after: &Case) -> String {
    let mut changes: Vec<Change> = crate::recovery::diff(before, after).into_iter().filter(|c| !hidden(&c.path)).collect();
    // the setup follows the wind tunnel's settings (its inlet takes the tunnel's speed): what was
    // changed is the tunnel's, not what followed it
    if changes.iter().any(|c| !c.path.starts_with("setup/")) {
        changes.retain(|c| !c.path.starts_with("setup/"));
    }
    match changes.as_slice() {
        [] => "change a setting".into(),
        [one] => describe(one),
        many => {
            let owners: Vec<String> = many.iter().map(|c| owner(&c.path).0).collect();
            if owners.iter().all(|o| *o == owners[0]) && !owners[0].is_empty() {
                format!("change {} ({} settings)", owners[0], many.len())
            } else {
                format!("change {} settings", many.len())
            }
        }
    }
}

/// Bookkeeping fields of the case file that follow other settings: not what a person changed.
fn hidden(path: &str) -> bool {
    ["template_inputs", "inlet_synced", "answer_synced", "reports_synced", "directions_synced"].iter().any(|k| path.starts_with(k)) || path == "fluidcraft_case"
}

// ------------------------------------------------------------------------------- commands

fn s<'a>(p: &'a Value, k: &str) -> Option<&'a str> {
    p.get(k).and_then(Value::as_str)
}

fn quoted(name: &str) -> String {
    format!("\"{name}\"")
}

/// The file name of a path, for "open case "wing.fluidcraft.toml"".
fn file_name(p: &str) -> String {
    std::path::Path::new(p).file_name().map(|f| f.to_string_lossy().into_owned()).unwrap_or_else(|| p.to_string())
}

/// The word for a kind of object, as the tree names it (`object.*` and `setup.*` kinds).
fn kind_word(kind: &str) -> Option<&'static str> {
    Some(match kind {
        "mesh" => "mesh",
        "stop" => "stopping criterion",
        "report" => "report",
        "monitor" => "plot",
        "scene" => "scene",
        "field_function" => "field function",
        "derived_part" => "derived part",
        "parameter" => "parameter",
        "table" => "table",
        "material" => "material",
        "part" => "part",
        "physics" => "physics",
        "region" => "region",
        "boundary" => "boundary",
        "body" => "body",
        "panels" => "panel grid",
        "frame" => "frame",
        "zone" => "zone",
        "periodic" => "periodic pair",
        "interface" => "mesh interface",
        "solid" => "solid",
        "fsi" => "FSI coupling",
        "injector" => "injector",
        _ => return None,
    })
}

/// The word for what the commands of a group (`report.add` → "report") act on.
fn noun(group: &str) -> Option<&'static str> {
    Some(match group {
        "stopping" => "stopping criterion",
        "parts" => "part",
        "release" => "release zone",
        "scalar" => "passive scalar",
        "species" => "gas",
        "acoustics" => "far-field noise",
        "waves" => "waves",
        "energy" => "heat",
        "radiation" => "radiation",
        "cavitation" => "cavitation",
        "evaporation" => "evaporation and condensation",
        "multiphase" => "more fluids",
        "scale_resolving" => "scale-resolving settings",
        "density" => "density model",
        "particles" => "particles",
        "sea" => "sea mesh plan",
        "plot" => "plot",
        g => return kind_word(g),
    })
}

/// object.patch: "set passes of stopping criterion "Flow-throughs" to 3", "switch stopping criterion
/// "Steps" off", or "change report "Drag" (3 settings)".
fn patch_label(p: &Value) -> Option<String> {
    let what = object(p)?;
    let (path, value) = match (s(p, "path"), p.get("value"), p.get("changes").and_then(Value::as_array)) {
        (Some(path), Some(v), _) => (path, v),
        (_, _, Some(list)) if list.len() == 1 => (list[0].get("path")?.as_str()?, list[0].get("value")?),
        (_, _, Some(list)) => return Some(format!("change {what} ({} settings)", list.len())),
        _ => return None,
    };
    let field = path.rsplit('/').find(|t| t.parse::<usize>().is_err() && !t.is_empty()).unwrap_or("setting").replace('_', " ");
    if field == "enabled" {
        if let Some(on) = value.as_bool() {
            return Some(format!("switch {what} {}", if on { "on" } else { "off" }));
        }
    }
    let shown = match value {
        Value::Number(n) => num(n.as_f64()?),
        Value::String(t) => t.clone(),
        Value::Bool(b) => (if *b { "on" } else { "off" }).into(),
        Value::Null => return Some(format!("set {field} of {what} back to its default")),
        _ => return Some(format!("change {field} of {what}")),
    };
    Some(format!("set {field} of {what} to {shown}"))
}

/// "report "Drag"" from a `kind` and a `name` parameter.
fn object(p: &Value) -> Option<String> {
    let kind = kind_word(s(p, "kind")?)?;
    Some(format!("{kind} {}", quoted(s(p, "name")?)))
}

/// The name of what a command acts on: the name its result gives an added object, else its
/// `name` parameter, else the name inside its one object parameter (`{"report": {"name": …}}`).
fn name_of(p: &Value, out: Option<&Value>) -> Option<String> {
    if let Some(n) = out.and_then(|o| o.pointer("/touched/name")).and_then(Value::as_str).filter(|n| !n.is_empty()) {
        return Some(n.to_string());
    }
    if let Some(n) = s(p, "name") {
        return Some(n.to_string());
    }
    p.as_object()?.values().find_map(|v| v.get("name").and_then(Value::as_str)).map(str::to_string)
}

/// A number short enough to read: 30, 0.25, 1.5e-5.
pub fn num(v: f64) -> String {
    if v == 0.0 || !v.is_finite() {
        return format!("{v}");
    }
    let a = v.abs();
    if !(1e-3..1e6).contains(&a) {
        let t = format!("{v:.3e}");
        // 1.500e-5 → 1.5e-5
        return match t.split_once('e') {
            Some((m, e)) => format!("{}e{e}", m.trim_end_matches('0').trim_end_matches('.')),
            None => t,
        };
    }
    let digits = (4 - 1 - a.log10().floor() as i32).max(0) as usize;
    let t = format!("{v:.digits$}");
    if t.contains('.') {
        t.trim_end_matches('0').trim_end_matches('.').to_string()
    } else {
        t
    }
}

/// A value as typed or stored: a number, a word, or "a new value" for anything bigger.
fn value_text(v: &Value) -> String {
    match v {
        Value::Number(n) => n.as_f64().map(num).unwrap_or_else(|| n.to_string()),
        Value::String(t) => t.clone(),
        Value::Bool(true) => "on".into(),
        Value::Bool(false) => "off".into(),
        Value::Array(a) if a.len() <= 3 && a.iter().all(Value::is_number) => {
            format!("({})", a.iter().map(value_text).collect::<Vec<_>>().join(", "))
        }
        _ => "a new value".into(),
    }
}

/// "speed" → "speed", "initial.velocity.0" → "initial velocity X", "y_plus" → "y+".
pub(crate) fn field_words(field: &str) -> String {
    let parts: Vec<String> = field
        .split('.')
        .map(|w| match w {
            "0" => "X".to_string(),
            "1" => "Y".to_string(),
            "2" => "Z".to_string(),
            "y_plus" => "y+".to_string(),
            "nu" => "kinematic viscosity".to_string(),
            "rho" => "density".to_string(),
            "init" => "start".to_string(),
            w => w.replace('_', " "),
        })
        .collect();
    parts.join(" ")
}

/// What number `field` of `node` is called where its type says so and its name does not
/// ([`Case::number_by_type`](fluidcraft::case::Case::number_by_type)): "heat flux", "temperature at the outside".
pub(crate) fn words_by_type(case: &fluidcraft::case::Case, node: &str, field: &str) -> Option<String> {
    let (_, words) = case.number_by_type(node, field)?;
    Some(if field.starts_with("outside.") { format!("{words} at the outside") } else { words.to_string() })
}

/// The last name of a tree path: "regions/Tunnel/Inlet" → "Inlet".
fn node_name(node: &str) -> String {
    node.rsplit('/').next().unwrap_or(node).to_string()
}

/// A tree node in words: "the solver" (its numerics and Step count), else its name quoted.
fn node_words(node: &str) -> String {
    if crate::values::is_solver_node(node) {
        "the solver".into()
    } else {
        quoted(&node_name(node))
    }
}

/// Labels of the commands people use most, written out.
fn known(id: &str, p: &Value, out: Option<&Value>) -> Option<String> {
    Some(match id {
        // several commands as one step: its own words, else the first's and how many more
        "case.batch" => match s(p, "label") {
            Some(l) => l.to_string(),
            None => {
                let steps = p.get("commands")?.as_array()?;
                let first = steps.first()?;
                let id = first.get("command")?.as_str()?;
                let summary = crate::commands::find(id).map(|c| c.summary.clone()).unwrap_or_default();
                let words = command(id, &summary, first.get("params").unwrap_or(&Value::Null), None);
                match steps.len() {
                    1 => words,
                    n => format!("{words} and {} more", n - 1),
                }
            }
        },
        "clipboard.paste" => match out?.get("pasted")?.as_array()?.as_slice() {
            [one] => format!("paste {} {}", noun(one["kind"].as_str()?).unwrap_or("object"), quoted(one["name"].as_str()?)),
            many => format!("paste {} objects", many.len()),
        },
        "object.delete" | "setup.delete" => format!("delete {}", object(p)?),
        // Show in scene: "show "Hull" in scene "Pressure""
        "scene.add_displayer" => format!("show {} in scene {}", quoted(out?.get("displayer")?.as_str()?), quoted(s(p, "scene")?)),
        "object.rename" | "setup.rename" => format!("rename {} to {}", object(p)?, quoted(s(p, "new_name")?)),
        "object.duplicate" | "setup.duplicate" => match out.and_then(|o| o.pointer("/touched/name").or(o.get("name"))).and_then(Value::as_str) {
            Some(n) => format!("duplicate {} as {}", object(p)?, quoted(n)),
            None => format!("duplicate {}", object(p)?),
        },
        "object.move" | "setup.move" => {
            let by = p.get("by").and_then(Value::as_i64).unwrap_or(1);
            let places = if by.abs() == 1 { "one place".to_string() } else { format!("{} places", by.abs()) };
            format!("move {} {places} {} in its list", object(p)?, if by > 0 { "later" } else { "earlier" })
        }
        "object.set" => format!("change {}", object(p)?),
        "object.patch" => patch_label(p)?,
        "case.import_settings" => {
            let file = std::path::Path::new(s(p, "path")?).file_name()?.to_string_lossy().to_string();
            let n = out?.get("imported")?.as_u64()?;
            format!("import settings of {n} {} from {}", if n == 1 { "object" } else { "objects" }, quoted(&file))
        }
        "clipboard.paste_values" => {
            let clip = crate::clipboard::from_text(s(p, "clip")?)?;
            let onto: Vec<String> = p.get("onto")?.as_array()?.iter().filter_map(|x| x.as_str().map(str::to_string)).collect();
            let what = match onto.as_slice() {
                [one] => quoted(one.rsplit('/').next().unwrap_or(one)),
                many => format!("{} objects", many.len()),
            };
            format!("paste values of {} onto {what}", crate::clipboard::describe(&clip))
        }
        "case.take" => format!("take {} from case {}", quoted(s(p, "change")?), quoted(&file_name(s(p, "path")?))),
        "object.group" | "setup.group" => {
            let names: Vec<&str> = p.get("names")?.as_array()?.iter().filter_map(Value::as_str).collect();
            let what = match names.as_slice() {
                [one] => quoted(one),
                many => format!("{} objects", many.len()),
            };
            match s(p, "group").filter(|g| !g.trim().is_empty()) {
                Some(g) => format!("move {what} to group {}", quoted(g.trim())),
                None => format!("take {what} out of its group"),
            }
        }
        "parts.rename" => format!("rename part {} to {}", quoted(s(p, "name")?), quoted(s(p, "new_name")?)),
        "parts.delete" => format!("delete part {}", quoted(s(p, "name")?)),
        "parts.set" => format!("change part {}", quoted(s(p, "name")?)),
        "part.set" => format!("place part {}", quoted(s(p, "name")?)),
        "part.surface.rename" => format!("rename surface {}/{} to {}", s(p, "part")?, s(p, "from")?, quoted(s(p, "to")?)),
        "part.surface.split" => format!("split surface {}/{}", s(p, "part")?, s(p, "surface")?),
        "part.surface.combine" => format!("combine surfaces of part {} into {}", quoted(s(p, "part")?), quoted(s(p, "into")?)),
        "part.surface.close_openings" => match p.get("remove").and_then(Value::as_bool) {
            Some(true) => format!("take the lids off part {}", quoted(s(p, "part")?)),
            _ => format!("close the openings of part {}", quoted(s(p, "part")?)),
        },
        "part.feature_angle" => format!("change the feature angle of part {}", quoted(s(p, "part")?)),
        "initial.set" => format!("change the initial conditions of physics {}", quoted(s(p, "physics")?)),
        "region.initial" => match p.get("initial").filter(|v| !v.is_null()) {
            Some(_) => format!("give region {} initial conditions of its own", quoted(s(p, "region")?)),
            None => format!("start region {} as its physics", quoted(s(p, "region")?)),
        },
        "parts.add" => match out.and_then(|o| o.pointer("/part/name").or_else(|| o.get("name"))).and_then(Value::as_str).or_else(|| s(p, "name")) {
            Some(n) => format!("add part {}", quoted(n)),
            None => "add a part".into(),
        },
        "solver.set" => match out.and_then(|o| o.pointer("/touched/name")).and_then(Value::as_str) {
            Some(n) => format!("switch the solver to {n}"),
            None => "switch the solver".into(),
        },
        "solver.use_mesh" => format!("use mesh {} for the solver", quoted(s(p, "mesh")?)),
        "stopping.enable" => {
            let on = p.get("enabled").and_then(Value::as_bool).unwrap_or(true);
            format!("switch stopping criterion {} {}", quoted(s(p, "name")?), if on { "on" } else { "off" })
        }
        "stopping.enable_all" => {
            let on = p.get("enabled").and_then(Value::as_bool).unwrap_or(true);
            format!("switch every stopping criterion {}", if on { "on" } else { "off" })
        }
        "monitor.set_reports" => format!("set the reports of plot {}", quoted(s(p, "name")?)),
        "monitor.normalisation" => {
            let n: fluidcraft::case::Normalisation = serde_json::from_value(p.get("normalisation")?.clone()).ok()?;
            format!("set the normalisation of plot {} to {}", quoted(s(p, "name")?), n.label())
        }
        "advice.accept" => format!("accept the deviation from {}", s(p, "rule")?),
        "advice.revoke" => format!("take back the accepted deviation from {}", s(p, "rule")?),
        "mesh.make" => match s(p, "mesh") {
            Some(m) => format!("generate mesh {}", quoted(m)),
            None => "generate the solver's mesh".into(),
        },
        "mesh.clear" => match s(p, "mesh") {
            Some(m) => format!("clear the generated mesh of {}", quoted(m)),
            None => "clear the solver's generated mesh".into(),
        },
        "mesh.control.add" => match name_of(p, out) {
            Some(n) => format!("add surface control {}", quoted(&n)),
            None => "add a surface control".into(),
        },
        "mesh.control.set" => match s(p, "rename") {
            Some(new) => format!("rename surface control {} to {}", quoted(s(p, "name")?), quoted(new)),
            None => format!("change surface control {}", quoted(s(p, "name")?)),
        },
        "mesh.control.delete" => format!("delete surface control {}", quoted(s(p, "name")?)),
        "case.set" => case_set(p)?,
        "case.still_air" => "let the air stand still".into(),
        "case.level" => format!("set the fidelity to {}", upper_first(s(p, "level")?)),
        "case.new" => "start a new case".into(),
        "case.open" => format!("open case {}", quoted(&file_name(s(p, "path")?))),
        "case.save" => match s(p, "path") {
            Some(path) => format!("save the case as {}", quoted(&file_name(path))),
            None => "save the case".into(),
        },
        "template.apply" => match p.pointer("/inputs/template").and_then(Value::as_str) {
            Some(t) => format!("start a new case from the template {}", t.replace('_', " ")),
            None => "start a new case from a template".into(),
        },
        "geometry.import" => match (s(p, "path"), p.get("files").and_then(Value::as_array).map(Vec::as_slice)) {
            (Some(f), _) => format!("import part {}", quoted(&file_name(f))),
            (None, Some([one])) => format!("import {}", quoted(&file_name(one.get("path")?.as_str()?))),
            (None, Some(files)) => format!("import {} files", files.len()),
            (None, None) => return None,
        },
        "geometry.import_buildings" => format!("import the buildings of {}", quoted(&file_name(s(p, "path")?))),
        "recovery.open" => "restore the recovered work".into(),
        "version.restore" => format!("restore version {}", quoted(s(p, "name")?)),
        "value.set" => {
            let v = p.get("value").map(value_text)?;
            format!("set {} of {} to {v}", field_words(s(p, "field")?), node_words(s(p, "node")?))
        }
        "value.reset" => format!("make {} of {} automatic", field_words(s(p, "field")?), node_words(s(p, "node")?)),
        "value.bind" => format!("make {} of {} follow {}", field_words(s(p, "field")?), node_words(s(p, "node")?), s(p, "expression")?),
        "value.unbind" => format!("stop {} of {} following its expression", field_words(s(p, "field")?), node_words(s(p, "node")?)),
        "solid.contact" => {
            let both = p.get("solids")?.as_array()?;
            let (a, b) = (quoted(both.first()?.as_str()?), quoted(both.get(1)?.as_str()?));
            match p.get("contact").filter(|c| !c.is_null()) {
                Some(_) => format!("set the contact between solids {a} and {b}"),
                None => format!("make solids {a} and {b} one piece where they touch"),
            }
        }
        "solid.outside" => format!("change the outside condition of solid {}", quoted(s(p, "name")?)),
        "boundary.function" => {
            let field = s(p, "field")?;
            let what = match field.strip_prefix("scalars.").and_then(|f| f.strip_suffix(".value")) {
                Some(scalar) => quoted(scalar),
                None if field == "thermal.value" => "the heat condition".into(),
                None => field_words(field),
            };
            let of = format!("{what} of {}", quoted(s(p, "name")?));
            match s(p, "expression") {
                // (a long one would fill the Edit menu)
                Some(f) if f.chars().count() <= 40 => format!("make {of} follow {f}"),
                Some(_) => format!("make {of} follow a function"),
                None => format!("stop {of} following its function"),
            }
        }
        "table.import" => format!("import table {}", quoted(&s(p, "name").map(str::to_string).unwrap_or_else(|| file_name(s(p, "path").unwrap_or_default())))),
        "table.reload" => format!("read table {} again", quoted(s(p, "name")?)),
        "table.set_unit" => format!("set the unit of {} in table {}", quoted(s(p, "column")?), quoted(s(p, "name")?)),
        "monitor.table_series" => match p.get("remove").and_then(Value::as_bool) {
            Some(true) => format!("take table {} out of plot {}", quoted(s(p, "table")?), quoted(s(p, "name")?)),
            _ => format!("draw table {} in plot {}", quoted(s(p, "table")?), quoted(s(p, "name")?)),
        },
        "parameter.add" => format!("add parameter {} = {}", quoted(s(p, "name")?), s(p, "value")?),
        "parameter.set" => match s(p, "value") {
            Some(v) => format!("set parameter {} to {v}", quoted(s(p, "name")?)),
            None => format!("change parameter {}", quoted(s(p, "name")?)),
        },
        "species.set" => format!("change the gas mixture of physics {}", quoted(s(p, "physics")?)),
        "eulerian.set" => match p.get("eulerian") {
            Some(Value::Null) | None => format!("switch the Eulerian multiphase model of physics {} off", quoted(s(p, "physics")?)),
            Some(_) => format!("change the Eulerian multiphase model of physics {}", quoted(s(p, "physics")?)),
        },
        "eulerian.phase" => format!("change phase {} of physics {}", quoted(p.get("phase")?.get("name")?.as_str()?), quoted(s(p, "physics")?)),
        "eulerian.interaction" => format!("change how phase {} interacts with the continuous phase in physics {}", quoted(s(p, "phase")?), quoted(s(p, "physics")?)),
        "eulerian.population" => match p.get("population") {
            Some(Value::Null) | None => format!("switch the bubble-size population balance of physics {} off", quoted(s(p, "physics")?)),
            Some(_) => format!("change the bubble-size population balance of physics {}", quoted(s(p, "physics")?)),
        },
        "eulerian.heat" => format!("change the heat transfer between the phases of physics {}", quoted(s(p, "physics")?)),
        "eulerian.expansion" => format!("{} gas expansion in physics {}", if p.get("enabled").and_then(Value::as_bool).unwrap_or(false) { "switch on" } else { "switch off" }, quoted(s(p, "physics")?)),
        "boundary.eulerian" => format!("change the phase conditions of boundary {}", quoted(s(p, "name")?)),
        "acoustics.source" => format!("change noise source {}", quoted(s(p, "name")?)),
        "acoustics.receiver" => format!("change receiver {}", quoted(s(p, "name")?)),
        "boundary.split" => format!("split boundary {} by surface", quoted(s(p, "name")?)),
        "boundary.type" => {
            let t = fluidcraft_case::setup::BoundaryType::from_id(s(p, "type")?)?;
            // one surface of the boundary, or all of it
            let what = match p.get("surface").and_then(Value::as_str) {
                Some(one) => format!("surface {}", quoted(&fluidcraft_case::setup::surface_label(one))),
                None => format!("boundary {}", quoted(s(p, "name")?)),
            };
            format!("make {what} a{} {}", if matches!(t.words().chars().next(), Some('a' | 'e' | 'i' | 'o' | 'u')) { "n" } else { "" }, t.words())
        }
        "region.open" => format!("open all sides of region {}", quoted(s(p, "region")?)),
        "boundary.merge" => {
            let names: Vec<String> = p.get("names")?.as_array()?.iter().filter_map(Value::as_str).map(quoted).collect();
            format!("combine boundaries {}", names.join(", "))
        }
        "parts.assign" => {
            let names: Vec<String> = p.get("parts")?.as_array()?.iter().filter_map(Value::as_str).map(quoted).collect();
            format!("assign part{} {} to region {}", if names.len() == 1 { "" } else { "s" }, names.join(", "), quoted(s(p, "region")?.trim()))
        }
        "boundary.copy_conditions" | "boundary.copy" => {
            let n = p.get("to").and_then(Value::as_array).map_or(0, Vec::len);
            format!("copy the conditions of boundary {} to {n} boundar{}", quoted(s(p, "from")?), if n == 1 { "y" } else { "ies" })
        }
        _ => return None,
    })
}

pub(crate) fn upper_first(t: &str) -> String {
    let mut c = t.chars();
    c.next().map(|f| f.to_uppercase().chain(c).collect()).unwrap_or_default()
}

/// A new value that the case has in `unit`, in the unit the person prefers for its kind: "30 m/s", "108 km/h".
fn in_unit(v: &Value, unit: &str) -> String {
    v.as_f64().map_or_else(|| value_text(v), |v| crate::changes::with_unit(v, unit))
}

/// `case.set`: each field it was given, "set inlet speed to 30 m/s, density to 998 kg/m³".
fn case_set(p: &Value) -> Option<String> {
    let o = p.as_object()?;
    let mut parts = vec![];
    for (k, v) in o {
        let n = || v.as_f64().map(num).unwrap_or_else(|| value_text(v));
        parts.push(match k.as_str() {
            "speed" => format!("inlet speed to {}", in_unit(v, "m/s")),
            "wind_from" => format!("the wind to come from {}", v.as_f64().map_or_else(n, crate::site::bearing)),
            "angle_of_attack" => format!("angle of attack to {}°", n()),
            "nu" => format!("kinematic viscosity to {}", in_unit(v, "m²/s")),
            "rho" => format!("density to {}", in_unit(v, "kg/m³")),
            "unit" => format!("the part's unit to {}", value_text(v)),
            "scale" => format!("the part's scale to {}", n()),
            "fluid" => format!("the fluid to {}", value_text(v)),
            "cells" => format!("cells across the part to {}", n()),
            "collision" => format!("the accuracy model to {}", value_text(v)),
            "device" => format!("the device to {}", value_text(v).to_uppercase()),
            "flow_throughs" => format!("flow-throughs to {}", n()),
            "init" => "the initial conditions".into(),
            "refinement" => "the lattice refinement".into(),
            "out" => format!("the output folder to {}", quoted(&value_text(v))),
            k => k.replace('_', " "),
        });
    }
    (!parts.is_empty()).then(|| format!("set {}", parts.join(", ")))
}

/// `<group>.<verb>` commands of a known group: "add zone "Fan"", "change physics "Water"",
/// "change the heat of boundary "Wall"".
fn generic(id: &str, p: &Value, out: Option<&Value>) -> Option<String> {
    let (group, verb) = id.rsplit_once('.')?;
    let group = group.rsplit('.').next().unwrap_or(group);
    let what = noun(group)?;
    let name = name_of(p, out);
    let physics = s(p, "physics");
    // a setting of a physics ("waves.set"): "change waves of physics "Water""
    let of_physics = |v: &str| match (physics, &name) {
        (Some(ph), None) if what != "physics" => Some(format!("{v} {what} of physics {}", quoted(ph))),
        _ => None,
    };
    let named = |v: &str| match &name {
        Some(n) => format!("{v} {what} {}", quoted(n)),
        None => format!("{v} {what}"),
    };
    Some(match verb {
        "add" => of_physics("add").unwrap_or_else(|| named("add")),
        "set" => of_physics("change").unwrap_or_else(|| named("change")),
        "remove" => named("remove"),
        "delete" => named("delete"),
        // an aspect of an object: "boundary.thermal" → "change the heat condition of boundary "Wall""
        aspect => {
            let a = match aspect {
                "thermal" => "heat condition",
                "thin_wall" => "thin wall",
                "radiation" => "radiation condition",
                "wind" => "wind profile",
                "table" => "value that follows a table",
                "temperature_profile" => "temperature profile from a table",
                "turbulence_profile" => "turbulence profile from a table",
                "profile" => "velocity profile",
                "motion" => "wall motion",
                "scalar" => "scalar value",
                "species" => "gas mass fraction",
                "mass_flow" => "mass flow",
                "particles" => "particle condition",
                "material" => "material",
                "heat_source" => "heat source",
                "boundary" => "surface conditions",
                "non_newtonian" => "viscosity law",
                "theory" => "wave theory",
                "source" => "noise source",
                "receiver" => "receiver",
                _ => return None,
            };
            // whose it is: the object named, a material, or a physics
            let owner = match (s(p, "name"), s(p, "material"), physics) {
                (Some(n), _, _) => Some((what, n)),
                (None, Some(m), _) => Some(("material", m)),
                (None, None, Some(ph)) => Some(("physics", ph)),
                _ => None,
            };
            match owner {
                Some((kind, n)) => format!("change the {a} of {kind} {}", quoted(n)),
                None => format!("change the {a}"),
            }
        }
    })
}

/// The first sentence of the summary, without what is in brackets, as a label; with the name the
/// command acts on when it has one.
fn from_summary(summary: &str, p: &Value) -> String {
    let first = summary.split(". ").next().unwrap_or(summary).trim_end_matches('.').replace('`', "");
    let mut t = String::new();
    let mut depth = 0;
    for c in first.chars() {
        match c {
            '(' => depth += 1,
            ')' => depth -= 1,
            c if depth == 0 => t.push(c),
            _ => {}
        }
    }
    let t: String = t.split_whitespace().collect::<Vec<_>>().join(" ").replace(" ,", ",").replace(" :", ":");
    // the main clause: what follows a colon or "e.g." only says more
    let t = [": ", "; ", ", e.g", " e.g"].iter().fold(t.as_str(), |t, cut| t.split(cut).next().unwrap_or(t));
    let t = t.trim_end_matches([':', ',', ';']).trim();
    let mut c = t.chars();
    let mut label: String = c.next().map(|f| f.to_lowercase().chain(c).collect()).unwrap_or_else(|| "change the case".into());
    if label.chars().count() > 80 {
        label = label.chars().take(77).collect::<String>().trim_end().to_string() + "…";
    }
    match name_of(p, None) {
        Some(n) => format!("{label}: {}", quoted(&n)),
        None => label,
    }
}

// ------------------------------------------------------------------------------- field edits

/// The object a diff path is in, in words ("stopping criterion "Max steps"", "wind tunnel"), and
/// the rest of the path (its field).
fn owner(path: &str) -> (String, String) {
    let parts: Vec<&str> = path.split('/').collect();
    let list = |kind: &str| match parts.get(1) {
        Some(n) => (format!("{kind} {}", quoted(n)), parts.get(2..).map(|r| r.join("/")).unwrap_or_default()),
        None => (kind.to_string(), String::new()),
    };
    match parts.first().copied().unwrap_or("") {
        "tunnel" => ("the wind tunnel".into(), parts[1..].join("/")),
        "solver" => ("the solver".into(), parts[1..].join("/")),
        "meshes" => list("mesh"),
        "stopping" => list("stopping criterion"),
        "reports" => list("report"),
        "monitors" | "plots" => list("plot"),
        "scenes" => list("scene"),
        "field_functions" => list("field function"),
        "derived_parts" => list("derived part"),
        "parameters" => list("parameter"),
        "tables" => list("table"),
        "setup" => {
            // setup/<list>/<name>/… or setup/regions/<region>/boundaries/<name>/…
            let named: Vec<usize> = (1..parts.len()).filter(|i| parts[i - 1].ends_with('s') && !parts[*i].chars().all(|c| c.is_ascii_digit())).collect();
            match named.last() {
                Some(&i) => {
                    let kind = match parts[i - 1] {
                        "boundaries" => "boundary",
                        "regions" => "region",
                        "materials" => "material",
                        "parts" => "part",
                        "bodies" => "body",
                        "zones" => "zone",
                        "solids" => "solid",
                        "injectors" => "injector",
                        "physics" => "physics",
                        other => other.trim_end_matches('s'),
                    };
                    (format!("{kind} {}", quoted(parts[i])), parts[i + 1..].join("/"))
                }
                None => ("the setup".into(), parts[1..].join("/")),
            }
        }
        other => (other.replace('_', " "), parts[1..].join("/")),
    }
}

/// One changed setting in words.
fn describe(c: &Change) -> String {
    let (owner, field) = owner(&c.path);
    let parts: Vec<&str> = c.path.split('/').collect();
    match c.kind {
        "added" if field.is_empty() => format!("add {owner}"),
        "removed" if field.is_empty() => format!("delete {owner}"),
        _ => {
            let words = if field.is_empty() { String::new() } else { field_words(&field.replace('/', ".")) };
            let new = |v: &Value| match (parts.first().copied(), field.as_str()) {
                (Some("tunnel"), "speed") => in_unit(v, "m/s"),
                (Some("tunnel"), "nu") => in_unit(v, "m²/s"),
                (Some("tunnel"), "rho") => in_unit(v, "kg/m³"),
                _ => value_text(v),
            };
            let words = match (parts.first().copied(), field.as_str()) {
                (Some("tunnel"), "speed") => "inlet speed".to_string(),
                _ => words,
            };
            match (&c.to, words.is_empty()) {
                (Some(Value::Bool(on)), false) if field == "enabled" => format!("switch {owner} {}", if *on { "on" } else { "off" }),
                (Some(v), false) if !matches!(v, Value::Object(_)) && value_text(v) != "a new value" => {
                    if owner == "the wind tunnel" {
                        format!("set {words} to {}", new(v))
                    } else {
                        format!("set {words} of {owner} to {}", new(v))
                    }
                }
                (_, false) => format!("change {words} of {owner}"),
                _ => format!("change {owner}"),
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::json;

    fn label(id: &str, p: Value) -> String {
        let summary = crate::find(id).map(|c| c.summary.clone()).unwrap_or_default();
        command(id, &summary, &p, None)
    }

    #[test]
    fn object_edits_say_what_and_which() {
        assert_eq!(label("object.delete", json!({"kind": "report", "name": "Drag"})), "delete report \"Drag\"");
        assert_eq!(label("object.rename", json!({"kind": "stop", "name": "Steps", "new_name": "Max steps"})), "rename stopping criterion \"Steps\" to \"Max steps\"");
        assert_eq!(label("setup.delete", json!({"kind": "boundary", "name": "Inlet", "region": "Tunnel"})), "delete boundary \"Inlet\"");
        assert_eq!(label("object.move", json!({"kind": "monitor", "name": "Cd", "by": -1})), "move plot \"Cd\" one place earlier in its list");
        assert_eq!(label("object.move", json!({"kind": "report", "name": "Cd", "by": 3})), "move report \"Cd\" 3 places later in its list");
        let out = json!({"touched": {"kind": "report", "index": 2, "name": "Drag 2"}});
        assert_eq!(command("object.duplicate", "", &json!({"kind": "report", "name": "Drag"}), Some(&out)), "duplicate report \"Drag\" as \"Drag 2\"");
        // an added object is named as the case named it (made unique)
        assert_eq!(command("report.add", "", &json!({"report": {"name": "Drag"}}), Some(&out)), "add report \"Drag 2\"");
        assert_eq!(label("stopping.add", json!({"criterion": {"name": "Steps", "type": "steps", "steps": 10}})), "add stopping criterion \"Steps\"");
        let shown = json!({"displayer": "Hull 2"});
        assert_eq!(command("scene.add_displayer", "", &json!({"scene": "Flow", "parts": ["regions/Fluid/Hull"]}), Some(&shown)), "show \"Hull 2\" in scene \"Flow\"");
    }

    #[test]
    fn settings_say_their_new_value_with_its_unit() {
        assert_eq!(label("case.set", json!({"speed": 30.0})), "set inlet speed to 30 m/s");
        assert_eq!(label("case.set", json!({"fluid": "water"})), "set the fluid to water");
        assert_eq!(label("value.set", json!({"node": "regions/Tunnel/Inlet", "field": "speed", "value": "12 kn"})), "set speed of \"Inlet\" to 12 kn");
        assert_eq!(label("value.reset", json!({"node": "meshes/Mesh", "field": "base_size"})), "make base size of \"Mesh\" automatic");
        assert_eq!(label("parameter.set", json!({"name": "U_inf", "value": "36 km/h"})), "set parameter \"U_inf\" to 36 km/h");
        assert_eq!(label("stopping.enable", json!({"name": "Steps", "enabled": false})), "switch stopping criterion \"Steps\" off");
        assert_eq!(label("stopping.enable_all", json!({"enabled": false})), "switch every stopping criterion off");
        assert_eq!(label("monitor.normalisation", json!({"name": "Residuals", "normalisation": "first_5"})), "set the normalisation of plot \"Residuals\" to First 5 iterations");
        assert_eq!(label("value.set", json!({"node": "solvers/solver", "field": "momentum_relaxation", "value": 0.5})), "set momentum relaxation of the solver to 0.5");
        assert_eq!(label("value.reset", json!({"node": "solvers/solver", "field": "step_size"})), "make step size of the solver automatic");
    }

    #[test]
    fn setup_commands_get_a_label_from_their_group() {
        assert_eq!(label("boundary.set", json!({"region": "Tunnel", "name": "Inlet", "kind": {"type": "wall"}})), "change boundary \"Inlet\"");
        assert_eq!(label("energy.set", json!({"physics": "Air", "energy": null})), "change heat of physics \"Air\"");
        assert_eq!(label("boundary.thermal", json!({"region": "Tunnel", "name": "Wall", "thermal": null})), "change the heat condition of boundary \"Wall\"");
        assert_eq!(label("zone.add", json!({"region": "Tunnel", "zone": {"name": "Fan"}})), "add zone \"Fan\"");
        assert_eq!(label("boundary.merge", json!({"region": "Tunnel", "names": ["A", "B"]})), "combine boundaries \"A\", \"B\"");
        let function = |field: &str, f: Value| label("boundary.function", json!({"region": "Tunnel", "name": "Inlet", "field": field, "expression": f}));
        assert_eq!(function("speed", json!("value * min(t / 1 s, 1)")), "make speed of \"Inlet\" follow value * min(t / 1 s, 1)");
        assert_eq!(function("thermal.value", json!("value + 20 K * exp(-(radius / 5 cm)^2) * min(t / 1 s, 1)")), "make the heat condition of \"Inlet\" follow a function");
        assert_eq!(function("scalars.Smoke.value", Value::Null), "stop \"Smoke\" of \"Inlet\" following its function");
        let contact = |c: Value| label("solid.contact", json!({"solids": ["Chip", "Board"], "contact": c}));
        assert_eq!(contact(json!({"type": "resistance", "value": 1e-4})), "set the contact between solids \"Chip\" and \"Board\"");
        assert_eq!(contact(Value::Null), "make solids \"Chip\" and \"Board\" one piece where they touch");
        assert_eq!(label("solid.outside", json!({"name": "Chip", "condition": null})), "change the outside condition of solid \"Chip\"");
        assert_eq!(label("waves.theory", json!({"physics": "Water", "theory": null})), "change the wave theory of physics \"Water\"");
        assert_eq!(label("material.non_newtonian", json!({"material": "Blood", "non_newtonian": null})), "change the viscosity law of material \"Blood\"");
        assert_eq!(label("plot.add", json!({"type": "xy", "name": "Wake profile"})), "add plot \"Wake profile\"");
    }

    #[test]
    fn other_commands_fall_back_to_their_summary() {
        assert_eq!(label("run.autosave", json!({"every_minutes": 30})), "how often runs save restart files");
        assert_eq!(label("version.save", json!({"name": "v1"})), "keep the case as it is now as a named version, with an optional note: \"v1\"");
        // every command that changes the case has a label of plain words
        for c in crate::registry().iter().filter(|c| !c.read_only) {
            let l = command(c.id, &c.summary, &json!({}), None);
            assert!(!l.is_empty() && !l.contains('`') && l.chars().count() <= 90, "{}: {l}", c.id);
        }
    }

    #[test]
    fn a_field_edit_is_told_from_what_changed() {
        let a = Case::default();
        let mut b = a.clone();
        b.tunnel.speed = 30.0;
        assert_eq!(change(&a, &b), "set inlet speed to 30 m/s");
        // in the unit the person prefers
        let metric = fluidcraft_case::units::Preferred::preset("SI (mm, km/h, °C, kN)").unwrap();
        fluidcraft_case::units::preferring(metric, || {
            assert_eq!(change(&a, &b), "set inlet speed to 108 km/h");
            assert_eq!(label("case.set", json!({"speed": 30.0, "rho": 998.0})), "set density to 998 kg/m³, inlet speed to 108 km/h");
        });
        let mut c = a.clone();
        let name = c.stopping.get(0).unwrap().name.clone();
        c.stopping.0[0].enabled = false;
        assert_eq!(change(&a, &c), format!("switch stopping criterion \"{name}\" off"));
        assert_eq!(change(&a, &a), "change a setting");
    }

    #[test]
    fn eulerian_changes_have_plain_labels() {
        assert_eq!(label("eulerian.set", json!({"physics": "Water", "eulerian": null})), "switch the Eulerian multiphase model of physics \"Water\" off");
        assert_eq!(label("eulerian.set", json!({"physics": "Water", "eulerian": {}})), "change the Eulerian multiphase model of physics \"Water\"");
        assert_eq!(label("eulerian.phase", json!({"physics": "Water", "phase": {"name": "Air"}})), "change phase \"Air\" of physics \"Water\"");
        assert_eq!(
            label("eulerian.interaction", json!({"physics": "Water", "phase": "Air", "interaction": {}})),
            "change how phase \"Air\" interacts with the continuous phase in physics \"Water\""
        );
        assert_eq!(label("boundary.eulerian", json!({"region": "Column", "name": "Sparger", "eulerian": null})), "change the phase conditions of boundary \"Sparger\"");
    }

    #[test]
    fn numbers_are_short() {
        assert_eq!(num(30.0), "30");
        assert_eq!(num(0.25), "0.25");
        assert_eq!(num(1.5e-5), "1.5e-5");
        assert_eq!(num(30.123456), "30.12");
        assert_eq!(num(998.0), "998");
    }
}
