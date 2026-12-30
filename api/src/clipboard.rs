// SPDX-License-Identifier: AGPL-3.0-or-later
//! Copy and paste of the simulation tree's objects. A clip is plain text: the line
//! `fluidcraft-clip/1`, then a JSON array of `{"kind", "object"}` (and the region a boundary or
//! zone came from). Studio puts it on the system clipboard, so it pastes into another Studio
//! window or case, a text file or an agent's chat, and back.
//!
//! `clipboard.paste` adds every object with its own `.add` command, all as one step that one
//! undo takes back. What an object refers to and the case it goes into lacks (a surface, a
//! report, a mesh, a body) is left out, and the result lists what was left out and why.

use crate::commands::{bad, run_inside, ApiError, Output};
use crate::Session;
use fluidcraft::case::Case;
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use serde_json::{json, Value};

/// The first line of every clip.
pub const HEADER: &str = "fluidcraft-clip/1";

/// One object of a clip.
#[derive(Serialize, Deserialize, Clone, Debug, PartialEq)]
pub struct Item {
    /// What it is: the word of its `.add` command (report, boundary, …).
    pub kind: String,
    /// The object as the case file and its `.add` command write it.
    pub object: Value,
    /// The region a boundary, zone, periodic pair or interface came from.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub region: Option<String>,
}

/// A clip as text, for the clipboard.
pub fn to_text(items: &[Item]) -> String {
    format!("{HEADER}\n{}", serde_json::to_string_pretty(items).unwrap_or_default())
}

/// The objects of a clip; `None` when the text is not one.
pub fn from_text(text: &str) -> Option<Vec<Item>> {
    let rest = text.trim_start().strip_prefix(HEADER)?;
    serde_json::from_str(rest.trim()).ok()
}

/// The clip item of the node at tree `path`, or why it cannot be copied.
pub fn item(case: &Case, path: &str) -> Result<Item, String> {
    let path = path.trim_matches('/');
    let list = crate::nodeactions::actions(case, path, Default::default()).ok_or_else(|| format!("no tree node at \"{path}\""))?;
    let copy = crate::nodeactions::find(&list, crate::nodeactions::Role::Copy).ok_or_else(|| format!("\"{path}\" is a folder: copy its objects"))?;
    if let Some(why) = &copy.why_not {
        return Err(why.clone());
    }
    let s = &case.setup;
    let seg: Vec<&str> = path.split('/').collect();
    let it = |kind: &str, object: Value| Item { kind: kind.into(), object, region: None };
    let val = |x: Option<Value>| x.ok_or_else(|| format!("nothing to copy at \"{path}\""));
    let to = |x: &dyn Fn() -> Option<Value>| val(x());
    let mut item = match seg.as_slice() {
        ["meshes", n] => {
            let mut j = to(&|| serde_json::to_value(case.meshes.by_name(n)?).ok())?;
            // the mesh it made stays with its case: the copy is generated anew
            j.as_object_mut().map(|o| o.remove("generated"));
            it("mesh", j)
        }
        ["stopping", n] => it("stopping", to(&|| serde_json::to_value(case.stopping.by_name(n)?).ok())?),
        ["reports", n] => it("report", to(&|| serde_json::to_value(case.reports.by_name(n)?).ok())?),
        ["plots", n] => it("monitor", to(&|| serde_json::to_value(case.monitors.by_name(n)?).ok())?),
        ["scenes", n] => it("scene", to(&|| serde_json::to_value(case.scenes.by_name(n)?).ok())?),
        ["derived_parts", n] => it("derived_part", to(&|| serde_json::to_value(case.derived_parts.by_name(n)?).ok())?),
        ["field_functions", n] => it("field_function", to(&|| serde_json::to_value(case.field_functions.by_name(n)?).ok())?),
        ["parameters", n] => it("parameter", to(&|| serde_json::to_value(case.parameters.by_name(n)?).ok())?),
        ["tables", n] => it("table", to(&|| serde_json::to_value(case.tables.by_name(n)?).ok())?),
        ["geometry", "parts", p] => it("part", to(&|| serde_json::to_value(case.tunnel.parts.iter().find(|x| x.name == *p)?).ok())?),
        ["materials", m] => it("material", to(&|| serde_json::to_value(s.material(m)?).ok())?),
        ["physics", c] => it("physics", to(&|| serde_json::to_value(s.physics.by_name(c)?).ok())?),
        ["regions", r, "zones", z] => Item { region: Some(r.to_string()), ..it("zone", to(&|| serde_json::to_value(s.regions.by_name(r)?.zones.by_name(z)?).ok())?) },
        ["regions", r, "periodic", x] => Item { region: Some(r.to_string()), ..it("periodic", to(&|| serde_json::to_value(s.regions.by_name(r)?.periodic.by_name(x)?).ok())?) },
        ["regions", r, "interfaces", x] => Item { region: Some(r.to_string()), ..it("interface", to(&|| serde_json::to_value(s.regions.by_name(r)?.interfaces.by_name(x)?).ok())?) },
        ["regions", r, b] => Item { region: Some(r.to_string()), ..it("boundary", to(&|| serde_json::to_value(s.regions.by_name(r)?.boundaries.by_name(b)?).ok())?) },
        ["bodies", b] => it("body", to(&|| serde_json::to_value(s.bodies.by_name(b)?).ok())?),
        ["panels", x] => it("panels", to(&|| serde_json::to_value(s.panels.by_name(x)?).ok())?),
        ["frames", x] => it("frame", to(&|| serde_json::to_value(s.frames.by_name(x)?).ok())?),
        ["solids", x] => it("solid", to(&|| serde_json::to_value(s.solids.by_name(x)?).ok())?),
        ["fsi", x] => it("fsi", to(&|| serde_json::to_value(s.fsi.by_name(x)?).ok())?),
        ["injectors", x] => it("injector", to(&|| serde_json::to_value(s.injectors.by_name(x)?).ok())?),
        _ => return Err(format!("\"{path}\" cannot be copied")),
    };
    // where a template's value came from belongs to the case it is in
    item.object.as_object_mut().map(|o| o.remove("provenance"));
    Ok(item)
}

/// How each kind of object is added: its `.add` command and the parameter that takes it.
fn adder(kind: &str) -> Option<(&'static str, &'static str)> {
    Some(match kind {
        "mesh" => ("mesh.add", "mesh"),
        "stopping" => ("stopping.add", "criterion"),
        "report" => ("report.add", "report"),
        "monitor" => ("monitor.add", "monitor"),
        "scene" => ("scene.add", "scene"),
        "derived_part" => ("derived_part.add", "part"),
        "field_function" => ("field_function.add", "function"),
        "table" => ("table.add", "table"),
        "material" => ("material.add", "material"),
        "physics" => ("physics.add", "physics"),
        "boundary" => ("boundary.add", "boundary"),
        "zone" => ("zone.add", "zone"),
        "periodic" => ("periodic.add", "pair"),
        "interface" => ("interface.add", "interface"),
        "body" => ("body.add", "body"),
        "panels" => ("panels.add", "panels"),
        "frame" => ("frame.add", "frame"),
        "solid" => ("solid.add", "solid"),
        "fsi" => ("fsi.add", "fsi"),
        "injector" => ("injector.add", "injector"),
        // a part and a parameter take their fields as parameters of their own
        "part" => ("parts.add", ""),
        "parameter" => ("parameter.add", ""),
        _ => return None,
    })
}

/// What was left out of a pasted object: what, and why.
#[derive(Serialize, Clone, Debug, PartialEq)]
pub struct Dropped {
    pub object: String,
    pub what: String,
    pub why: String,
}

/// Leave out of `list` (a JSON array of names at `key` of `j`) what `keep` refuses, noting each.
fn keep_names(j: &mut Value, key: &str, object: &str, dropped: &mut Vec<Dropped>, keep: &dyn Fn(&str) -> Result<(), String>, word: &str) {
    let Some(list) = j.get_mut(key).and_then(Value::as_array_mut) else { return };
    list.retain(|v| {
        let n = v.as_str().unwrap_or_default();
        match keep(n) {
            Ok(()) => true,
            Err(why) => {
                dropped.push(Dropped { object: object.into(), what: format!("{word} \"{n}\""), why });
                false
            }
        }
    });
}

/// The `.add` parameters for `item` in case `case` (boundaries and zones into `region`), with
/// what it refers to and the case lacks left out; Err when the object cannot go in at all.
pub(crate) fn prepare(case: &Case, item: &Item, region: Option<&str>, dropped: &mut Vec<Dropped>) -> Result<(&'static str, Value), String> {
    let (id, key) = adder(&item.kind).ok_or_else(|| format!("FluidCraft does not know how to paste a \"{}\"", item.kind))?;
    let s = &case.setup;
    let mut j = item.object.clone();
    let name = j["name"].as_str().unwrap_or("object").to_string();
    let surfaces = s.named_surfaces();
    let surface_ok = |x: &str| if surfaces.iter().any(|f| f == x) { Ok(()) } else { Err("this case has no such surface".into()) };
    let reports_ok = |x: &str| if case.reports.find(x).is_some() { Ok(()) } else { Err("this case has no such report".into()) };
    // where a boundary, zone, pair or interface goes: the region asked for, else its own, else the first
    let region_of = || -> Result<String, String> {
        let r = region.or(item.region.as_deref()).filter(|r| s.regions.find(r).is_some()).or(s.regions.get(0).map(|r| r.name.as_str()));
        r.map(str::to_string).ok_or_else(|| "the case has no region".to_string())
    };
    let body_ok = |j: &Value| -> Result<(), String> {
        match j["body"].as_str() {
            Some(b) if s.bodies.find(b).is_none() => Err(format!("its body \"{b}\" is not in this case")),
            _ => Ok(()),
        }
    };
    let params = match item.kind.as_str() {
        "part" => {
            if let Some(n) = j["name"].as_str() {
                j["name"] = json!(fluidcraft::parts::unique_name(&case.tunnel.parts, n));
            }
            return Ok((id, j));
        }
        "parameter" => {
            let n = case.parameters.unique_name(&name);
            return Ok((id, json!({"name": n, "value": j["expression"], "description": j.get("description").cloned().unwrap_or(Value::Null)})));
        }
        // a mesh read back says "automatic" with 0, which mesh.add takes as none
        "mesh" => {
            fluidcraft::case::leave_out_automatic_layers(&mut j);
            json!({ key: j })
        }
        "stopping" => {
            if let Some(r) = j["report"].as_str() {
                if case.reports.find(r).is_none() {
                    return Err(format!("its report \"{r}\" is not in this case"));
                }
            }
            json!({ key: j })
        }
        "monitor" => {
            keep_names(&mut j, "reports", &name, dropped, &reports_ok, "report");
            // an XY plot keeps the line probes, derived parts and boundaries this case has
            if let Some(xy) = j.get_mut("xy").filter(|x| x.is_object()) {
                let surfaces = case.report_surfaces();
                let part_ok = |x: &str| if case.is_report_part(x, &surfaces) { Ok(()) } else { Err("this case has no such line probe, derived part or boundary".into()) };
                keep_names(xy, "parts", &name, dropped, &part_ok, "part");
            }
            json!({ key: j })
        }
        // a surface statistic or pressure drop keeps the boundaries and derived parts this case
        // has; a statistic or an expression of reports it lacks cannot go in (report.add says why)
        "report" if matches!(j["type"].as_str(), Some("surface" | "pressure_drop")) => {
            let surfaces = case.report_surfaces();
            let part_ok = |x: &str| if case.is_report_part(x, &surfaces) { Ok(()) } else { Err("this case has no such boundary, derived part or mesh surface".into()) };
            for k in ["parts", "from", "to"] {
                keep_names(&mut j, k, &name, dropped, &part_ok, "part");
            }
            json!({ key: j })
        }
        "scene" => {
            if let Some(m) = j.pointer("/kind/mesh").or(j.get("mesh")).and_then(Value::as_str) {
                if case.meshes.find(m).is_none() {
                    return Err(format!("its mesh \"{m}\" is not in this case"));
                }
            }
            json!({ key: j })
        }
        "boundary" | "periodic" | "interface" => {
            let r = region_of()?;
            // a surface belongs to one boundary (one pair or interface) of the region
            let reg = s.regions.by_name(&r);
            let taken = |x: &str| -> Result<(), String> {
                surface_ok(x)?;
                let reg = reg.ok_or("no region")?;
                let owner = match item.kind.as_str() {
                    "boundary" => reg.boundaries.iter().find(|b| b.surfaces.iter().any(|f| f == x)).map(|b| format!("the boundary \"{}\"", b.name)),
                    _ => reg.periodic.iter().map(|p| (&p.name, &p.side_a, &p.side_b)).chain(reg.interfaces.iter().map(|p| (&p.name, &p.side_a, &p.side_b))).find(|(_, a, b)| a.iter().chain(b.iter()).any(|f| f == x)).map(|(n, ..)| format!("\"{n}\"")),
                };
                match owner {
                    Some(o) => Err(format!("it belongs to {o}")),
                    None => Ok(()),
                }
            };
            for k in ["surfaces", "side_a", "side_b"] {
                keep_names(&mut j, k, &name, dropped, &taken, "surface");
            }
            json!({ "region": r, key: j })
        }
        "zone" => json!({ "region": region_of()?, key: j }),
        "body" | "fsi" => {
            keep_names(&mut j, "surfaces", &name, dropped, &surface_ok, "surface");
            json!({ key: j })
        }
        "panels" => {
            body_ok(&j)?;
            keep_names(&mut j, "surfaces", &name, dropped, &surface_ok, "surface");
            json!({ key: j })
        }
        "frame" => {
            if let Err(why) = body_ok(&j) {
                dropped.push(Dropped { object: name.clone(), what: format!("body \"{}\"", j["body"].as_str().unwrap_or_default()), why });
                j["body"] = Value::Null;
            }
            json!({ key: j })
        }
        "solid" => {
            if let Some(p) = j.pointer("/shape/part").and_then(Value::as_str) {
                if s.parts.find(p).is_none() {
                    return Err(format!("its part \"{p}\" is not in this case"));
                }
            }
            if let Some(shape) = j.get_mut("shape") {
                keep_names(shape, "surfaces", &name, dropped, &surface_ok, "surface");
            }
            json!({ key: j })
        }
        _ => json!({ key: j }),
    };
    Ok((id, params))
}

/// Paste `items` into the session's case: each with its `.add` command (the caller makes it one
/// undo step). Returns what was pasted, what was left out of it and what could not go in.
pub fn paste(s: &mut Session, items: &[Item], region: Option<&str>) -> Value {
    let (mut pasted, mut dropped, mut skipped) = (vec![], vec![], vec![]);
    for item in items {
        let name = item.object["name"].as_str().unwrap_or_default().to_string();
        let mut gone = vec![];
        let r = prepare(&s.case, item, region, &mut gone).and_then(|(id, p)| run_inside(s, id, p).map_err(|e| e.message));
        match r {
            Ok(out) => {
                let node = out.json["node"].as_str().map(str::to_string).or_else(|| node_of(&out.json, &item.kind));
                pasted.push(json!({"kind": item.kind, "name": node.as_deref().map(|n| n.rsplit('/').next().unwrap_or(n)).unwrap_or(&name), "node": node}));
                dropped.extend(gone);
            }
            Err(why) => skipped.push(json!({"kind": item.kind, "name": name, "why": why})),
        }
    }
    json!({"pasted": pasted, "dropped": dropped, "skipped": skipped, "issues": crate::commands::issues(s)})
}

/// The tree path of an object a case `.add` command made, from its `touched`.
fn node_of(out: &Value, kind: &str) -> Option<String> {
    let name = out.pointer("/touched/name").and_then(Value::as_str).or(out["name"].as_str())?;
    let folder = match kind {
        "mesh" => "meshes",
        "stopping" => "stopping",
        "report" => "reports",
        "monitor" => "plots",
        "scene" => "scenes",
        "derived_part" => "derived_parts",
        "field_function" => "field_functions",
        "parameter" => "parameters",
        "table" => "tables",
        "part" => "geometry/parts",
        _ => return None,
    };
    Some(format!("{folder}/{name}"))
}

// -------------------------------------------------------------------------------- commands

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct CopyParams {
    /// The tree paths of the objects to copy, as node.actions and case.check name them
    /// ("reports/Drag force", "regions/Tunnel/Inlet").
    pub paths: Vec<String>,
}

pub fn copy_command(s: &mut Session, p: CopyParams) -> Result<Output, ApiError> {
    let (mut items, mut skipped) = (vec![], vec![]);
    for path in &p.paths {
        match item(&s.case, path) {
            Ok(i) => items.push(i),
            Err(why) => skipped.push(json!({"path": path, "why": why})),
        }
    }
    if items.is_empty() {
        let why = skipped.first().and_then(|x| x["why"].as_str()).unwrap_or("give the paths of the objects to copy").to_string();
        return Err(bad(format!("nothing to copy: {why}")));
    }
    let objects: Vec<Value> = items.iter().map(|i| json!({"kind": i.kind, "name": i.object["name"]})).collect();
    Ok(json!({"clip": to_text(&items), "objects": objects, "skipped": skipped}).into())
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct PasteParams {
    /// The clip clipboard.copy made (Studio's Copy puts the same text on the clipboard).
    pub clip: String,
    /// The region that boundaries, zones, periodic pairs and interfaces go into; left out, each
    /// goes into the region of its name, else the first region.
    #[serde(default)]
    pub region: Option<String>,
}

pub fn paste_command(s: &mut Session, p: PasteParams) -> Result<Output, ApiError> {
    let items = from_text(&p.clip).ok_or_else(|| bad(format!("this is not a FluidCraft clip: it starts with the line {HEADER}, as clipboard.copy and Studio's Copy make it")))?;
    if items.is_empty() {
        return Err(bad("the clip is empty"));
    }
    let mut r = paste(s, &items, p.region.as_deref());
    if s.running() && !live(&items) {
        r["note"] = json!("a run is going: what is not a stopping criterion, report, plot, scene, derived part, field function or table applies to the next run");
    }
    if r["pasted"].as_array().is_none_or(|v| v.is_empty()) {
        let why: Vec<String> = r["skipped"].as_array().into_iter().flatten().map(|x| format!("{} \"{}\": {}", x["kind"].as_str().unwrap_or(""), x["name"].as_str().unwrap_or(""), x["why"].as_str().unwrap_or(""))).collect();
        return Err(bad(format!("nothing pasted: {}", why.join("; "))));
    }
    Ok(r.into())
}

// ------------------------------------------------------------------------------ paste values

/// What a clip's settings leave alone when pasted onto another object: its name and group, the
/// mesh it made, where it came from, and what it refers to (surfaces, parts, reports, the body or
/// mesh it belongs to): the object keeps its own.
const KEEP: [&str; 20] = [
    "name", "group", "generated", "provenance", "surfaces", "parts", "from", "to", "side_a", "side_b", "body", "region", "mesh", "also", "reports", "report", "of", "at_part", "tables", "earlier",
];

/// `clip`'s settings laid over `target`'s: every setting of the clip, except those of [`KEEP`],
/// which stay what the target has (at any depth). A setting the clip lacks (an optional one that
/// is off) is off in the result.
pub(crate) fn merged(clip: &Value, target: &Value) -> Value {
    match (clip, target) {
        (Value::Object(c), Value::Object(t)) => {
            let mut out = serde_json::Map::new();
            for (k, v) in c {
                if KEEP.contains(&k.as_str()) {
                    if let Some(own) = t.get(k) {
                        out.insert(k.clone(), own.clone());
                    }
                } else {
                    out.insert(k.clone(), t.get(k).map_or_else(|| v.clone(), |own| merged(v, own)));
                }
            }
            for k in KEEP {
                if let (Some(own), false) = (t.get(k), out.contains_key(k)) {
                    out.insert(k.to_string(), own.clone());
                }
            }
            Value::Object(out)
        }
        (c, _) => c.clone(),
    }
}

/// The kind of object a clip word is, for the case's lists.
pub(crate) fn case_kind(word: &str) -> Option<fluidcraft::case::Kind> {
    use fluidcraft::case::Kind;
    Some(match word {
        "mesh" => Kind::Mesh,
        "stopping" => Kind::Stop,
        "report" => Kind::Report,
        "monitor" => Kind::Monitor,
        "scene" => Kind::Scene,
        "derived_part" => Kind::DerivedPart,
        "field_function" => Kind::FieldFunction,
        "table" => Kind::Table,
        "parameter" => Kind::Parameter,
        _ => return None,
    })
}

/// Whether Paste values has an object of this clip word to paste onto: the case's objects, boundaries,
/// physics zones, bodies and frames.
pub fn takes_values(kind: &str) -> bool {
    case_kind(kind).is_some() || matches!(kind, "boundary" | "zone" | "body" | "frame")
}

/// Why the clip `text` cannot be pasted as values onto the object at `path`, or `Ok` when it can:
/// it is of another kind, or the object takes no pasted values.
pub fn values_fit(case: &Case, text: &str, path: &str) -> Result<(), String> {
    let items = from_text(text).ok_or("the clipboard holds no FluidCraft objects (copy one with Ctrl+C first)")?;
    let [clip] = items.as_slice() else { return Err(format!("the clipboard holds {} objects: copy one object to paste its values", items.len())) };
    let onto = item(case, path)?;
    if !takes_values(&onto.kind) {
        return Err(format!("values cannot be pasted onto a {}", word(&onto.kind)));
    }
    if clip.kind != onto.kind {
        return Err(format!("the clipboard holds a {}, and this is a {}: values go onto an object of the same kind", word(&clip.kind), word(&onto.kind)));
    }
    Ok(())
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct PasteValuesParams {
    /// The clip clipboard.copy made, holding one object (Studio's Copy puts the same text on the
    /// clipboard).
    pub clip: String,
    /// The tree paths of the objects that get its settings, as node.actions and case.check name
    /// them: all of the same kind as the clip.
    pub onto: Vec<String>,
}

/// Give the objects at `p.onto` every setting of the clip's object but its name and what it
/// refers to (surfaces, parts, reports, the body or mesh it belongs to), as one step.
pub fn paste_values_command(s: &mut Session, p: PasteValuesParams) -> Result<Output, ApiError> {
    use crate::nodeactions::{target, Target};
    use fluidcraft_case::setup::SetupKind;
    if p.onto.is_empty() {
        return Err(bad("give the paths of the objects to paste the values onto (`onto`)"));
    }
    for path in &p.onto {
        values_fit(&s.case, &p.clip, path).map_err(bad)?;
    }
    let clip = from_text(&p.clip).and_then(|v| v.into_iter().next()).ok_or_else(|| bad("the clip is empty"))?;
    if s.running() && !live(std::slice::from_ref(&clip)) {
        return Err(crate::commands::state_error(format!("a run is going: values of a {} are pasted when it stops", word(&clip.kind))));
    }
    let (mut changed, mut unchanged) = (vec![], vec![]);
    // boundaries of one region take the clip's boundary as the source of Copy conditions
    let mut boundaries: Vec<(String, String, String)> = vec![];
    let mut steps: Vec<(String, Value)> = vec![];
    for path in &p.onto {
        let t = target(&s.case, path).ok_or_else(|| bad(format!("no tree node at \"{path}\"")))?;
        match &t {
            Target::Case(k, n) => {
                let own = item(&s.case, path).map_err(bad)?.object;
                let new = merged(&clip.object, &own);
                if new == own {
                    unchanged.push(path.clone());
                    continue;
                }
                steps.push(("object.set".to_string(), json!({"kind": k, "name": n, "object": new})));
                changed.push(path.clone());
            }
            Target::Setup(SetupKind::Boundary, n, Some(r)) => {
                boundaries.push((path.clone(), r.clone(), n.clone()));
            }
            Target::Setup(..) => {
                let old = crate::selection::settings(&s.case, &t).ok_or_else(|| bad(format!("values cannot be pasted onto \"{path}\"")))?;
                let new = merged(&clip.object, &old);
                if new == old {
                    unchanged.push(path.clone());
                    continue;
                }
                let cmds = crate::selection::commands(&t, &old, new);
                for c in cmds {
                    steps.push((c["command"].as_str().unwrap_or_default().to_string(), c["params"].clone()));
                }
                changed.push(path.clone());
            }
            Target::Other(_) => return Err(bad(format!("values cannot be pasted onto \"{path}\""))),
        }
    }
    for (id, params) in steps {
        run_inside(s, &id, params)?;
    }
    if !boundaries.is_empty() {
        let src: fluidcraft_case::setup::Boundary = serde_json::from_value(clip.object.clone()).map_err(|e| bad(format!("the clip's boundary: {e}")))?;
        for (path, region, name) in &boundaries {
            copy_conditions(s, &src, region, name).map_err(bad)?;
            changed.push(path.clone());
        }
    }
    Ok(json!({"pasted_onto": changed, "unchanged": unchanged, "kept": "name, surfaces and other references", "issues": crate::commands::issues(s)}).into())
}

/// Give boundary `name` of `region` the conditions of `src` (a boundary of the clip), as Copy
/// conditions does for a boundary of the case: its name and surfaces stay.
fn copy_conditions(s: &mut Session, src: &fluidcraft_case::setup::Boundary, region: &str, name: &str) -> Result<(), String> {
    use fluidcraft_case::setup::SetupEdit;
    let setup = &mut s.case.setup;
    let r = setup.regions.find(region).ok_or_else(|| format!("no region named \"{region}\""))?;
    // the clip's boundary is put in the region for the copy, and taken out again
    let mut from = src.clone();
    from.name = setup.regions.get(r).map(|x| x.boundaries.unique_name("Pasted conditions")).unwrap_or_default();
    from.surfaces = vec![];
    from.group = None;
    let temp = from.name.clone();
    setup.apply(SetupEdit::AddBoundary { region: region.into(), boundary: from })?;
    let done = setup.apply(SetupEdit::CopyBoundary { region: region.into(), from: temp.clone(), to: vec![name.into()] });
    if let Some(reg) = setup.regions.find(region).and_then(|i| setup.regions.get_mut(i)) {
        if let Some(i) = reg.boundaries.find(&temp) {
            reg.boundaries.remove(i);
        }
    }
    done.map(|_| ())
}

/// Whether a running case takes every object of the clip as it goes (stopping criteria, reports,
/// plots, scenes, derived parts and field functions); the rest is set-up for the next run.
pub fn live(items: &[Item]) -> bool {
    items.iter().all(|i| matches!(i.kind.as_str(), "stopping" | "report" | "monitor" | "scene" | "derived_part" | "field_function" | "table"))
}

/// The object kinds a clip holds, for a person: "report \"Drag force\"" or "3 objects".
pub fn describe(items: &[Item]) -> String {
    match items {
        [one] => format!("{} \"{}\"", word(&one.kind), one.object["name"].as_str().unwrap_or_default()),
        many => format!("{} objects", many.len()),
    }
}

fn word(kind: &str) -> &str {
    match kind {
        "stopping" => "stopping criterion",
        "monitor" => "plot",
        "derived_part" => "derived part",
        "field_function" => "field function",
        "periodic" => "periodic pair",
        "interface" => "mesh interface",
        "panels" => "panel grid",
        "fsi" => "FSI coupling",
        k => k,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_clip_is_text_that_reads_back() {
        let items = vec![Item { kind: "report".into(), object: json!({"name": "Drag"}), region: None }];
        let t = to_text(&items);
        assert!(t.starts_with("fluidcraft-clip/1\n"), "{t}");
        assert_eq!(from_text(&t), Some(items.clone()));
        // a clip pasted into a chat may come back with spaces around it
        assert_eq!(from_text(&format!("  {t}\n\n")), Some(items.clone()));
        assert_eq!(from_text("[{\"kind\": \"report\"}]"), None);
        assert_eq!(describe(&[Item { kind: "stopping".into(), object: json!({"name": "Steps"}), region: None }]), "stopping criterion \"Steps\"");
        // a running case takes reports as it goes; a boundary is set-up for the next run
        assert!(live(&items));
        assert!(!live(&[Item { kind: "boundary".into(), object: json!({"name": "Inlet"}), region: Some("Tunnel".into()) }]));
    }
}
