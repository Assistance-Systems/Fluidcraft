// SPDX-License-Identifier: AGPL-3.0-or-later
//! Several nodes of the tree selected together: what they are ("3 boundaries"), the settings
//! they share with each one's value, and the commands that give a setting one value in all of
//! them, which run as one step (`case.batch`). Their menu is
//! [`crate::nodeactions::actions_of`].
//!
//! The settings are read from each object as JSON, as the command that sets it whole takes it:
//! `object.set` for the objects of the case's lists (stopping criteria, reports, plots, …),
//! `boundary.set`, `boundary.thermal` and `boundary.solar` (a no-slip wall's solar absorptivity
//! and transmissivity) for boundaries, `zone.set`, `body.set` and `frame.set`. A
//! setting is shared when every object has it: a number, a switch, a word, or one component of a
//! vector (X, Y or Z).

use crate::nodeactions::{target, Target};
use fluidcraft::case::{Case, Kind};
use fluidcraft_case::setup::{BoundaryKind, SetupKind};
use serde::Serialize;
use serde_json::{json, Value};

/// A setting the selected objects share.
#[derive(Clone, Debug, Serialize, PartialEq)]
pub struct Field {
    /// Where it is in each object's settings: a JSON pointer such as "/velocity/0" (the X
    /// component of the velocity) or "/thermal/temperature".
    pub key: String,
    /// Its name ("velocity", "temperature"), for its label.
    pub field: String,
    /// The component of a vector: 0, 1, 2 for X, Y, Z.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub component: Option<usize>,
    /// Each object's value, in the selection's order.
    pub values: Vec<Value>,
}

impl Field {
    /// The value they all have, when they agree.
    pub fn same(&self) -> Option<&Value> {
        let first = self.values.first()?;
        self.values.iter().all(|v| v == first).then_some(first)
    }

    /// How many different values they have.
    pub fn distinct(&self) -> usize {
        let mut seen: Vec<&Value> = vec![];
        for v in &self.values {
            if !seen.contains(&v) {
                seen.push(v);
            }
        }
        seen.len()
    }
}

/// The word for `n` objects like `t`: "boundary", "3 boundaries".
pub(crate) fn noun(t: &Target, n: usize) -> String {
    let (one, many) = match t {
        Target::Case(k, _) => match k {
            Kind::Mesh => ("mesh", "meshes"),
            Kind::Stop => ("stopping criterion", "stopping criteria"),
            Kind::Report => ("report", "reports"),
            Kind::Monitor => ("plot", "plots"),
            Kind::Scene => ("scene", "scenes"),
            Kind::FieldFunction => ("field function", "field functions"),
            Kind::DerivedPart => ("derived part", "derived parts"),
            Kind::Parameter => ("parameter", "parameters"),
            Kind::Table => ("table", "tables"),
        },
        Target::Setup(k, ..) => match k {
            SetupKind::Material => ("material", "materials"),
            SetupKind::Part => ("part", "parts"),
            SetupKind::Physics => ("physics", "physics"),
            SetupKind::Region => ("region", "regions"),
            SetupKind::Boundary => ("boundary", "boundaries"),
            SetupKind::Body => ("body", "bodies"),
            SetupKind::Panels => ("panel grid", "panel grids"),
            SetupKind::Frame => ("frame", "frames"),
            SetupKind::Zone => ("physics zone", "physics zones"),
            SetupKind::Periodic => ("periodic pair", "periodic pairs"),
            SetupKind::Interface => ("mesh interface", "mesh interfaces"),
            SetupKind::Solid => ("solid", "solids"),
            SetupKind::Fsi => ("FSI coupling", "FSI couplings"),
            SetupKind::Injector => ("injector", "injectors"),
        },
        Target::Other(w) => {
            let w = w.to_lowercase();
            return match n {
                1 => w,
                // a mesh's own objects, which are not in the case's lists
                _ if w == "surface control" || w == "refinement zone" => format!("{n} {w}s"),
                _ => format!("{n} {w} nodes"),
            };
        }
    };
    if n == 1 {
        one.into()
    } else {
        format!("{n} {many}")
    }
}

/// Whether two objects are of one kind (two boundaries, two reports).
fn same_kind(a: &Target, b: &Target) -> bool {
    match (a, b) {
        (Target::Case(x, _), Target::Case(y, _)) => x == y,
        (Target::Setup(x, ..), Target::Setup(y, ..)) => x == y,
        (Target::Other(x), Target::Other(y)) => x == y,
        _ => false,
    }
}

/// What `paths` name, counted: "3 boundaries", "2 reports", "4 objects" when they are of
/// several kinds; one node's kind ("boundary") for one path.
pub fn word(case: &Case, paths: &[String]) -> String {
    let t: Vec<Target> = paths.iter().filter_map(|p| target(case, p)).collect();
    match t.first() {
        Some(first) if t.iter().all(|x| same_kind(first, x)) => noun(first, t.len()),
        Some(_) => format!("{} objects", t.len()),
        None => "nothing".into(),
    }
}

/// The settings of the object `t` as JSON, as the command that sets it whole takes them back;
/// `None` for what is not set whole.
pub(crate) fn settings(case: &Case, t: &Target) -> Option<Value> {
    let s = &case.setup;
    let j = match t {
        Target::Case(k, n) => {
            let c = case;
            match k {
                Kind::Mesh => serde_json::to_value(c.meshes.by_name(n)?),
                Kind::Stop => serde_json::to_value(c.stopping.by_name(n)?),
                Kind::Report => serde_json::to_value(c.reports.by_name(n)?),
                Kind::Monitor => serde_json::to_value(c.monitors.by_name(n)?),
                Kind::Scene => serde_json::to_value(c.scenes.by_name(n)?),
                Kind::FieldFunction => serde_json::to_value(c.field_functions.by_name(n)?),
                Kind::DerivedPart => serde_json::to_value(c.derived_parts.by_name(n)?),
                Kind::Table => serde_json::to_value(c.tables.by_name(n)?),
                Kind::Parameter => return None,
            }
        }
        Target::Setup(SetupKind::Boundary, n, Some(r)) => {
            let region = s.regions.by_name(r)?;
            let b = region.boundaries.by_name(n)?;
            let mut j = serde_json::to_value(&b.kind).ok()?;
            if let Some(t) = &b.thermal {
                j["thermal"] = serde_json::to_value(t).ok()?;
            }
            // a no-slip wall's solar absorptivity and transmissivity, where the wall's own panel
            // shows them: its physics has a solar load, or the wall has them set
            let sun = s.physics.by_name(&region.physics).is_some_and(|c| c.solar.is_some());
            if b.solar.is_some() || (sun && matches!(b.kind, BoundaryKind::Wall { slip: false })) {
                j["solar"] = serde_json::to_value(b.solar.unwrap_or_default()).ok()?;
            }
            Ok(j)
        }
        Target::Setup(SetupKind::Zone, n, Some(r)) => serde_json::to_value(s.regions.by_name(r)?.zones.by_name(n)?),
        Target::Setup(SetupKind::Body, n, _) => serde_json::to_value(s.bodies.by_name(n)?),
        Target::Setup(SetupKind::Frame, n, _) => serde_json::to_value(s.frames.by_name(n)?),
        _ => return None,
    };
    j.ok()
}

/// The commands that give object `t` the settings `new` (it has `old`): [{"command", "params"}].
pub(crate) fn commands(t: &Target, old: &Value, new: Value) -> Vec<Value> {
    let step = |c: &str, p: Value| json!({"command": c, "params": p});
    match t {
        Target::Case(k, n) => vec![step("object.set", json!({"kind": k, "name": n, "object": new}))],
        Target::Setup(SetupKind::Boundary, n, Some(r)) => {
            let mut v = vec![];
            let (mut kind, mut was) = (new.clone(), old.clone());
            let take = |j: &mut Value, k: &str| j.as_object_mut().and_then(|o| o.remove(k));
            let (thermal, had_thermal) = (take(&mut kind, "thermal"), take(&mut was, "thermal"));
            let (solar, had_solar) = (take(&mut kind, "solar"), take(&mut was, "solar"));
            if kind != was {
                v.push(step("boundary.set", json!({"region": r, "name": n, "kind": kind})));
            }
            if thermal != had_thermal {
                v.push(step("boundary.thermal", json!({"region": r, "name": n, "thermal": thermal})));
            }
            // only what changed: boundary.solar keeps the rest, and a transmissivity given alone
            // leaves the absorptivity at most what is left of 1, as the wall's own panel does
            if let Some(Value::Object(new)) = solar.filter(|x| Some(x) != had_solar.as_ref()) {
                let changed: serde_json::Map<String, Value> = new.into_iter().filter(|(k, x)| had_solar.as_ref().and_then(|h| h.get(k)) != Some(x)).collect();
                v.push(step("boundary.solar", json!({"region": r, "name": n, "solar": changed})));
            }
            v
        }
        Target::Setup(SetupKind::Zone, _, Some(r)) => vec![step("zone.set", json!({"region": r, "zone": new}))],
        Target::Setup(SetupKind::Body, ..) => vec![step("body.set", json!({ "body": new }))],
        Target::Setup(SetupKind::Frame, ..) => vec![step("frame.set", json!({ "frame": new }))],
        _ => vec![],
    }
}

/// A setting of an object: its JSON pointer, its name, the component of a vector, its value.
type Leaf = (String, String, Option<usize>, Value);

/// The settings of `j` a selection can share, in its order: (JSON pointer, name, component,
/// value). Names and the tags that say what kind of thing it is ("type") are not among them;
/// lists are not, except a vector's three numbers. A "value" is named by what it is the value
/// of (a boundary's thermal "temperature" or "heat_flux"), so that two objects share it only
/// when it means the same in both; a wall's solar settings are "solar_absorptivity" and
/// "solar_transmissivity".
fn leaves(j: &Value) -> Vec<Leaf> {
    fn walk(v: &Value, at: &str, name: &str, out: &mut Vec<Leaf>) {
        match v {
            Value::Object(m) => {
                let kind = m.get("type").and_then(Value::as_str);
                for (k, x) in m {
                    if k == "name" || k == "type" {
                        continue;
                    }
                    let n = match (k.as_str(), kind) {
                        ("value", Some(t)) => t.to_string(),
                        // a wall's "solar absorptivity", as its own panel and the glossary say
                        _ if name == "solar" => format!("solar_{k}"),
                        _ => k.clone(),
                    };
                    walk(x, &format!("{at}/{}", k.replace('~', "~0").replace('/', "~1")), &n, out);
                }
            }
            Value::Array(a) if a.len() == 3 && a.iter().all(Value::is_number) => {
                for (i, x) in a.iter().enumerate() {
                    out.push((format!("{at}/{i}"), name.to_string(), Some(i), x.clone()));
                }
            }
            Value::Number(_) | Value::Bool(_) | Value::String(_) => out.push((at.to_string(), name.to_string(), None, v.clone())),
            _ => {}
        }
    }
    let mut out = vec![];
    walk(j, "", "", &mut out);
    out
}

/// Whether two values are of one sort: numbers, switches or words.
fn same_sort(a: &Value, b: &Value) -> bool {
    matches!((a, b), (Value::Number(_), Value::Number(_)) | (Value::Bool(_), Value::Bool(_)) | (Value::String(_), Value::String(_)))
}

/// The objects at `paths`, with their settings, when they are of one kind that is set whole.
fn objects(case: &Case, paths: &[String]) -> Result<Vec<(Target, Value)>, String> {
    let t: Vec<Target> = paths.iter().map(|p| target(case, p).ok_or_else(|| format!("no tree node at \"{p}\""))).collect::<Result<_, _>>()?;
    let first = t.first().ok_or("nothing is selected")?;
    if !t.iter().all(|x| same_kind(first, x)) {
        return Err("they are of several kinds: select objects of one kind to set what they share".into());
    }
    t.into_iter()
        .map(|x| match settings(case, &x) {
            Some(j) => Ok((x, j)),
            None => Err(format!("the settings of {} are set one at a time", noun(&x, 2).trim_start_matches(|c: char| c.is_ascii_digit() || c == ' '))),
        })
        .collect()
}

/// The settings the objects at `paths` share (all of one kind: boundaries, physics zones,
/// bodies, frames, or objects of one of the case's lists), with each one's value; else
/// why there are none to set together.
pub fn shared(case: &Case, paths: &[String]) -> Result<Vec<Field>, String> {
    let objs = objects(case, paths)?;
    let all: Vec<Vec<Leaf>> = objs.iter().map(|(_, j)| leaves(j)).collect();
    let mut out = vec![];
    for (key, field, component, v) in &all[0] {
        let values: Option<Vec<Value>> = all.iter().map(|l| l.iter().find(|(k, f, ..)| k == key && f == field).map(|(.., x)| x.clone()).filter(|x| same_sort(x, v))).collect();
        if let Some(values) = values {
            out.push(Field { key: key.clone(), field: field.clone(), component: *component, values });
        }
    }
    Ok(out)
}

/// The commands that give the setting at `key` (a JSON pointer from [`shared`]) the value
/// `value` in every object at `paths` that does not have it yet, for `case.batch`:
/// [{"command", "params"}].
pub fn set(case: &Case, paths: &[String], key: &str, value: &Value) -> Result<Vec<Value>, String> {
    let mut steps = vec![];
    for (t, old) in objects(case, paths)? {
        let mut new = old.clone();
        let slot = new.pointer_mut(key).ok_or_else(|| format!("not every one of them has {key}"))?;
        if slot == value {
            continue;
        }
        *slot = value.clone();
        steps.extend(commands(&t, &old, new));
    }
    Ok(steps)
}

/// What `case.batch` calls setting `field` to `value` in the objects at `paths`: "set velocity
/// of 3 boundaries to 12".
pub fn label(case: &Case, paths: &[String], field: &str, value: &Value) -> String {
    let v = match value {
        Value::String(s) => s.clone(),
        v => v.to_string(),
    };
    format!("set {} of {} to {v}", field.replace('_', " "), word(case, paths))
}
